//! The nearest point on a surface.
//!
//! A foot point is where the displacement from the surface to a target is
//! perpendicular to both tangents. It is found by Newton from a seed, and
//! the seed is what decides which foot: a closed form, a branch and bound
//! over a B-spline patch's spans, a grid over any other surface, a stored
//! copy of either for many targets, or a caller's own guess.

mod spans;

use crate::{Surface, SurfaceGeometry, SurfaceJet};
use ogeom_core::{OgeomResult, Tolerances};
use ogeom_math::Point;
use spans::SpanBoxes;

/// Where a point projects onto a surface.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SurfaceProjection {
    /// The parameters of the nearest point found.
    pub parameters: (f64, f64),
    /// The nearest point.
    pub point: Point,
    /// The distance to it.
    pub distance: f64,
}

/// The nearest point on a surface to `target`.
///
/// A seed, then Newton on the two conditions that define a foot point: the
/// displacement from the surface to the target is perpendicular to both
/// tangents. An elementary or swept surface seeds in closed form or along
/// its profile. A B-spline patch seeds by branch and bound over its knot
/// spans, to within a hundredth of the confusion of the nearest point of
/// the whole patch, and ignores `samples`. Any other surface seeds from a grid of `samples`
/// per direction: the distance to a surface is generally multi-modal, and
/// the grid sets how fine a basin it can tell apart.
///
/// Where two feet of a B-spline patch are equally near to within a
/// hundredth of the confusion, either is a right answer, and the one
/// returned is fixed by the patch and the target: the one at the smaller
/// `u`, then `v`, among the points the search seeds Newton from.
///
/// # Errors
///
/// [`OgeomError::Domain`](ogeom_core::OgeomError::Domain) if the surface cannot be
/// evaluated over its own domain.
pub fn project_on_surface(
    surface: &SurfaceGeometry,
    target: Point,
    samples: usize,
    tol: Tolerances,
) -> OgeomResult<SurfaceProjection> {
    // An elementary surface has its nearest point in closed form, and a
    // swept one through its profile: where that foot lies inside the
    // surface's window, the grid below would find the same basin by a
    // thousand evaluations.
    if let Some(found) = closed_form(
        surface,
        target,
        Profile::of(surface, samples, tol).as_ref(),
        tol,
    ) {
        return Ok(found);
    }
    if let Some(boxes) = span_boxes(surface) {
        return boxes.project(surface, target, tol);
    }
    grid_projection(surface, target, samples, tol)
}

/// The span boxes of a B-spline patch whose hull bounds it; `None` for any
/// other surface.
fn span_boxes(surface: &SurfaceGeometry) -> Option<SpanBoxes> {
    match surface {
        SurfaceGeometry::BSpline(spline) => SpanBoxes::of(spline),
        _ => None,
    }
}

/// The nearest point from the seed grid alone.
fn grid_projection(
    surface: &SurfaceGeometry,
    target: Point,
    samples: usize,
    tol: Tolerances,
) -> OgeomResult<SurfaceProjection> {
    let (us, vs) = seed_lines(surface, samples);
    let mut scan = Scan::default();
    for &u in &us {
        let mut row = Row::with_capacity(vs.len());
        for &v in &vs {
            let d = surface
                .point_at(u, v, tol)
                .map_or(f64::INFINITY, |p| p.square_distance(target));
            row.push((u, v, d));
        }
        scan.push_row(row);
    }

    scan.finish().refine(surface, target, tol)
}

/// The nearest point where a closed form or a profile scan finds it
/// inside the surface's window, polished by [`refine_foot`]; `None` for any
/// other surface, a foot outside the window, or a polish that fails.
///
/// `profile` is [`Profile::of`] the same surface.
fn closed_form(
    surface: &SurfaceGeometry,
    target: Point,
    profile: Option<&Profile>,
    tol: Tolerances,
) -> Option<SurfaceProjection> {
    if let Some(profile) = profile {
        return profile.project(surface, target, tol);
    }
    let seed = closed_form_foot(surface, target, surface.domain(), tol)?;
    refine_foot(surface, target, seed, tol).ok()
}

/// The parameters of an elementary surface's nearest point where they lie
/// in `window`: a plane's orthogonal foot, a cylinder's, cone's or torus's
/// for a point off the axis, a sphere's for a point off its centre. A
/// trimmed surface asks its basis, an angle shifted by whole turns into the
/// trim. `None` for any other surface, or a foot outside the window.
fn closed_form_foot(
    surface: &SurfaceGeometry,
    target: Point,
    window: ((f64, f64), (f64, f64)),
    tol: Tolerances,
) -> Option<(f64, f64)> {
    use ogeom_math::elementary;
    let (u, v) = match surface {
        SurfaceGeometry::Plane(p) => elementary::plane_parameters(&p.plane(), target),
        SurfaceGeometry::Cylinder(c) => {
            elementary::cylinder_parameters(&c.cylinder(), target, tol).ok()?
        }
        SurfaceGeometry::Cone(c) => elementary::cone_parameters(&c.cone(), target, tol).ok()?,
        SurfaceGeometry::Sphere(s) => {
            elementary::sphere_parameters(&s.sphere(), target, tol).ok()?
        }
        SurfaceGeometry::Torus(t) => elementary::torus_parameters(&t.torus(), target, tol).ok()?,
        SurfaceGeometry::Trimmed(t) => return closed_form_foot(t.basis(), target, window, tol),
        _ => return None,
    };
    let ((ua, ub), (va, vb)) = surface.domain();
    let u = into_window(u, window.0, surface.is_periodic_u().then_some(ub - ua))?;
    let v = into_window(v, window.1, surface.is_periodic_v().then_some(vb - va))?;
    Some((u, v))
}

/// `t` in `[from, to]`, shifted by whole periods where the direction has
/// one; `None` where no shift lands inside.
fn into_window(t: f64, (from, to): (f64, f64), period: Option<f64>) -> Option<f64> {
    if t >= from && t <= to {
        return Some(t);
    }
    let period = period.filter(|p| *p > 0.0)?;
    let shifted = ((from - t) / period).ceil().mul_add(period, t);
    (shifted >= from && shifted <= to).then_some(shifted)
}

/// A profile scan: per sample, its square distance across the sweep and
/// the seed it gives where the sweep coordinate is inside the window.
type ProfileScan = smallvec::SmallVec<[(f64, Option<(f64, f64)>); 64]>;

/// How a swept surface reduces to its profile.
#[derive(Debug, Clone, Copy)]
enum Sweep {
    /// An extrusion along a unit direction: `u` runs along the profile,
    /// `v` is the distance swept.
    Extrusion(ogeom_math::Vector),
    /// A revolution about an axis: `u` is the angle, `v` runs along the
    /// profile.
    Revolution(ogeom_math::Axis),
}

/// A swept surface's profile, sampled once for a one-dimensional foot scan.
///
/// The distance from a target to an extrusion's line through a profile
/// point is the distance across the sweep direction, and to a
/// revolution's circle through a profile point the distance in the
/// half-plane through the axis: each is the least over the sweep
/// coordinate, which then follows in closed form. So a scan along the
/// profile alone finds the basins the whole grid would, from one surface
/// line of samples instead of a grid of them.
#[derive(Debug, Clone)]
struct Profile {
    sweep: Sweep,
    /// The sweep coordinate of the sampled line: the window's first.
    at: f64,
    /// `(profile parameter, point on the line)` per sample, `None` where
    /// the surface would not evaluate.
    samples: Vec<(f64, Option<Point>)>,
}

impl Profile {
    /// The profile of an extrusion or a revolution, plain or trimmed,
    /// sampled as [`seed_lines`] seeds its profile direction; `None` for any
    /// other surface.
    fn of(surface: &SurfaceGeometry, samples: usize, tol: Tolerances) -> Option<Self> {
        let basis = match surface {
            SurfaceGeometry::Trimmed(t) => t.basis(),
            other => other,
        };
        let sweep = match basis {
            SurfaceGeometry::Extrusion(e) => Sweep::Extrusion(e.direction().vector()),
            SurfaceGeometry::Revolution(r) => Sweep::Revolution(r.axis()),
            _ => return None,
        };
        let (us, vs) = seed_lines(surface, samples);
        let ((ua, _), (va, _)) = surface.domain();
        let (at, along) = match sweep {
            Sweep::Extrusion(_) => (va, us),
            Sweep::Revolution(_) => (ua, vs),
        };
        let samples = along
            .into_iter()
            .map(|t| {
                let point = match sweep {
                    Sweep::Extrusion(_) => surface.point_at(t, at, tol),
                    Sweep::Revolution(_) => surface.point_at(at, t, tol),
                };
                (t, point.ok())
            })
            .collect();
        Some(Self { sweep, at, samples })
    }

    /// A sample's square distance to `target` across the sweep, and the
    /// surface parameters of the nearest point on its sweep line or circle;
    /// `None` for a target on a revolution's axis, where every angle is
    /// as near.
    fn reduce(
        &self,
        t: f64,
        point: Point,
        target: Point,
        tol: Tolerances,
    ) -> Option<(f64, (f64, f64))> {
        match self.sweep {
            Sweep::Extrusion(d) => {
                let gap = point - target;
                let along = gap.dot(d);
                let across = gap - d * along;
                Some((across.dot(across), (t, self.at - along)))
            }
            Sweep::Revolution(axis) => {
                let d = axis.direction.vector();
                let split = |p: Point| {
                    let off = p - axis.location;
                    let height = off.dot(d);
                    (off - d * height, height)
                };
                let (to, height_to) = split(target);
                let (from, height_from) = split(point);
                let (ring_to, ring_from) = (to.magnitude(), from.magnitude());
                if ring_to <= tol.confusion() {
                    return None;
                }
                let turn = from.cross(to).dot(d).atan2(from.dot(to));
                let gap = (ring_to - ring_from).hypot(height_to - height_from);
                Some((gap * gap, (self.at + turn, t)))
            }
        }
    }

    /// The nearest point, from every basin of the profile scan whose sweep
    /// coordinate lies in the window, nearest first; `None` where the
    /// nearest basin's lies outside it, or nothing evaluates.
    fn project(
        &self,
        surface: &SurfaceGeometry,
        target: Point,
        tol: Tolerances,
    ) -> Option<SurfaceProjection> {
        let ((ua, ub), (va, vb)) = surface.domain();
        let (sweep_window, period) = match self.sweep {
            Sweep::Extrusion(_) => ((va, vb), surface.is_periodic_v().then_some(vb - va)),
            Sweep::Revolution(_) => ((ua, ub), surface.is_periodic_u().then_some(ub - ua)),
        };
        let mut scan = ProfileScan::with_capacity(self.samples.len());
        for &(t, point) in &self.samples {
            let (d, seed) = match point {
                Some(point) => {
                    let (d, (u, v)) = self.reduce(t, point, target, tol)?;
                    // The sweep coordinate inside the window, or no seed.
                    let seed = match self.sweep {
                        Sweep::Extrusion(_) => into_window(v, sweep_window, period).map(|v| (u, v)),
                        Sweep::Revolution(_) => {
                            into_window(u, sweep_window, period).map(|u| (u, v))
                        }
                    };
                    (d, seed)
                }
                None => (f64::INFINITY, None),
            };
            scan.push((d, seed));
        }
        // The nearest sample decides: where its foot across the sweep is
        // outside the window, the nearest point is on the window's border,
        // and the grid finds it.
        let nearest = scan
            .iter()
            .filter(|s| s.0.is_finite())
            .min_by(|a, b| a.0.total_cmp(&b.0))?;
        nearest.1?;
        let mut starts = Starts::default();
        for (i, &(d, seed)) in scan.iter().enumerate() {
            let Some(at) = seed else { continue };
            let lo = i.saturating_sub(1);
            let hi = (i + 1).min(scan.len() - 1);
            if scan[lo..=hi].iter().any(|c| c.0 < d) {
                continue;
            }
            starts.offer((i, 0), at, d);
        }
        starts.refine(surface, target, tol).ok()
    }
}

/// One row of a seed scan: `(u, v, square distance)` per cell, a gap where
/// the surface would not evaluate.
type Row = smallvec::SmallVec<[(f64, f64, f64); 64]>;

/// A seed scan that keeps the grid's local minima, row by row.
///
/// Three rows are enough to know whether a cell of the middle one beats
/// its eight neighbours, so the scan never holds the grid: a projection
/// onto a thread flank seeds thousands of cells, and a caller projecting
/// every sample of an edge would pay that grid each time.
#[derive(Debug, Default)]
struct Scan {
    before: Option<Row>,
    last: Option<Row>,
    rows: usize,
    starts: Starts,
}

impl Scan {
    /// Take the next row; the previous row's minima are now decidable.
    fn push_row(&mut self, row: Row) {
        if let Some(last) = self.last.take() {
            self.starts
                .minima(self.rows - 1, self.before.as_ref(), &last, Some(&row));
            self.before = Some(last);
        }
        self.last = Some(row);
        self.rows += 1;
    }

    /// The last row's minima, then the picks.
    fn finish(mut self) -> Starts {
        if let Some(last) = self.last.take() {
            self.starts
                .minima(self.rows - 1, self.before.as_ref(), &last, None);
        }
        self.starts
    }
}

/// The few best basins of a grid scan.
///
/// The nearest seed is not always in the right basin. A helical flank
/// stacks its turns a pitch apart, and where the pitch is shorter than the
/// chord between neighbouring seeds, a seed on the turn above sits nearer
/// the target than the seed a half-span along the right turn; Newton then
/// converges faithfully on the wrong turn. So a scan keeps a handful of
/// candidates, one per basin (a cell that beats its eight neighbours),
/// and the refinement runs from each, nearest first, until one lands.
#[derive(Debug, Default, Clone, Copy)]
struct Starts {
    /// Nearest first.
    picks: [Option<Pick>; 4],
}

/// One basin of a seed scan.
#[derive(Debug, Clone, Copy)]
struct Pick {
    /// The grid cell the seed came from.
    cell: (usize, usize),
    /// The seed's parameters.
    at: (f64, f64),
    /// The seed's square distance to the target.
    d: f64,
}

impl Starts {
    /// Offer every cell of `row` (the grid's row `r`) that is no farther
    /// than any of its neighbours in the three rows around it.
    fn minima(&mut self, r: usize, before: Option<&Row>, row: &Row, after: Option<&Row>) {
        for (j, &(u, v, d)) in row.iter().enumerate() {
            if !d.is_finite() {
                continue;
            }
            let lo = j.saturating_sub(1);
            let hi = (j + 1).min(row.len() - 1);
            let beaten = |cells: &Row| cells[lo..=hi].iter().any(|c| c.2 < d);
            if beaten(row) || before.is_some_and(beaten) || after.is_some_and(beaten) {
                continue;
            }
            self.offer((r, j), (u, v), d);
        }
    }

    /// Consider a seed; it displaces an adjacent pick it beats, or the
    /// worst pick when it is nearer, and otherwise fills a free slot.
    fn offer(&mut self, cell: (usize, usize), at: (f64, f64), d: f64) {
        if !d.is_finite() {
            return;
        }
        let pick = Pick { cell, at, d };
        let adjacent = |a: (usize, usize)| a.0.abs_diff(cell.0) <= 1 && a.1.abs_diff(cell.1) <= 1;
        if let Some(slot) = self
            .picks
            .iter()
            .position(|p| p.is_some_and(|p| adjacent(p.cell)))
        {
            if self.picks[slot].is_some_and(|p| d < p.d) {
                self.picks[slot] = Some(pick);
                self.settle();
            }
            return;
        }
        if let Some(slot) = self.picks.iter().position(Option::is_none) {
            self.picks[slot] = Some(pick);
            self.settle();
        } else if self.picks[3].is_some_and(|p| d < p.d) {
            self.picks[3] = Some(pick);
            self.settle();
        }
    }

    /// Nearest first; a tie keeps the earlier pick.
    fn settle(&mut self) {
        self.picks.sort_by(|a, b| match (a, b) {
            (Some(a), Some(b)) => a.d.total_cmp(&b.d),
            (Some(_), None) => std::cmp::Ordering::Less,
            (None, Some(_)) => std::cmp::Ordering::Greater,
            (None, None) => std::cmp::Ordering::Equal,
        });
    }

    /// Newton from each pick, nearest first, keeping the closest foot; a
    /// foot within confusion ends the search, since nothing beats it.
    fn refine(
        self,
        surface: &SurfaceGeometry,
        target: Point,
        tol: Tolerances,
    ) -> OgeomResult<SurfaceProjection> {
        let ((ua, _), (va, _)) = surface.domain();
        let mut best: Option<SurfaceProjection> = None;
        for pick in self.picks.iter().flatten() {
            let found = refine_foot(surface, target, pick.at, tol)?;
            let better = best.as_ref().is_none_or(|b| found.distance < b.distance);
            if better {
                let done = found.distance <= tol.confusion();
                best = Some(found);
                if done {
                    break;
                }
            }
        }
        match best {
            Some(found) => Ok(found),
            None => refine_foot(surface, target, (ua, va), tol),
        }
    }
}

/// Where to seed a projection in each direction.
///
/// A fitted surface can carry hundreds of knot spans in one direction (a
/// thread flank swept hundreds of turns down a lead screw), and a
/// grid of sixteen or ninety-six seeds lands turns away from the nearest
/// point, where Newton converges faithfully onto the wrong flank. So a
/// patch is seeded *by its spans*, never by its domain: every span gets its
/// share of the caller's budget, one seed at the least, and a span a
/// thousand times wider than its neighbour gets no more for being wide.
/// Everything else has a domain that means what it says, and is seeded
/// evenly across it.
fn seed_lines(surface: &SurfaceGeometry, samples: usize) -> (Vec<f64>, Vec<f64>) {
    const CAP: usize = 4096;
    let base = samples.max(4);
    let ((ua, ub), (va, vb)) = surface.domain();
    let SurfaceGeometry::BSpline(spline) = surface else {
        return (spread(ua, ub, base), spread(va, vb, base));
    };
    // A patch's knots are where its shape is, and a file's knots are its
    // own business: an imported patch may put every knot but the first
    // inside the last small fraction of its domain, with its face in a
    // fraction of that. A grid spread evenly over the domain puts one seed
    // in the whole region the face lives in, and a projection seeded a
    // knot span away lands wherever Newton takes it, well off an edge that
    // sits on the surface. So the seeds follow the spans: each one gets
    // its share, however wide the file made it.
    (
        per_span(&breaks(spline.u_knots()), base, CAP),
        per_span(&breaks(spline.v_knots()), base, CAP),
    )
}

/// `count + 1` parameters evenly across `[from, to]`.
fn spread(from: f64, to: f64, count: usize) -> Vec<f64> {
    #[allow(clippy::cast_precision_loss)]
    (0..=count)
        .map(|i| from + (to - from) * (i as f64 / count as f64))
        .collect()
}

/// A knot vector's distinct values, without their multiplicities.
fn breaks(knots: &ogeom_math::KnotVector) -> Vec<f64> {
    knots.distinct().into_iter().map(|(at, _)| at).collect()
}

/// The budget shared out over the knot spans, ends included, once each.
fn per_span(knots: &[f64], budget: usize, cap: usize) -> Vec<f64> {
    let spans = knots.len().saturating_sub(1);
    if spans == 0 {
        return knots.to_vec();
    }
    let each = (budget / spans).min(cap / spans).max(1);
    let mut out = Vec::with_capacity(spans * each + 1);
    for pair in knots.windows(2) {
        out.extend(spread(pair[0], pair[1], each).into_iter().take(each));
    }
    out.push(knots[knots.len() - 1]);
    out
}

/// A surface's seeding structure, built once and asked many times.
///
/// [`project_on_surface`] builds the same seeding structure for every
/// call: a B-spline patch's span boxes, or a grid of surface points
/// for a surface with no closed form. A caller projecting *many* targets
/// onto *one* surface builds it once, and each projection reduces to the
/// search plus the Newton polish: the same seeds, the same refinement, the
/// same answer to the bit.
#[derive(Debug, Clone)]
pub struct SurfaceSeeds {
    /// `(parameters, point)` per cell, row by row; a gap where the surface
    /// would not evaluate. Empty where span boxes answer.
    rows: Vec<Vec<(f64, f64, Option<Point>)>>,
    /// A B-spline patch's span boxes, which answer in place of the grid.
    spans: Option<SpanBoxes>,
    /// A swept surface's profile scan, which answers in place of the grid.
    profile: Option<Profile>,
}

impl SurfaceSeeds {
    /// The seeds of a B-spline patch whose span boxes answer its
    /// projections; `None` for any other surface, or a patch whose net
    /// gives no boxes (a weight not positive, a point not finite).
    ///
    /// They read no tolerance, so they serve projections at any.
    #[must_use]
    pub fn spans_of(surface: &SurfaceGeometry) -> Option<Self> {
        Some(Self {
            rows: Vec::new(),
            spans: Some(span_boxes(surface)?),
            profile: None,
        })
    }

    /// Build the seeding structure `project_on_surface` would use, once.
    ///
    /// # Errors
    ///
    /// Never for a well-formed surface; evaluation failures leave gaps in
    /// the grid exactly as the per-call version tolerates them.
    pub fn over(surface: &SurfaceGeometry, samples: usize, tol: Tolerances) -> OgeomResult<Self> {
        let profile = Profile::of(surface, samples, tol);
        if let Some(spans) = span_boxes(surface) {
            return Ok(Self {
                rows: Vec::new(),
                spans: Some(spans),
                profile,
            });
        }
        let (us, vs) = seed_lines(surface, samples);
        let mut rows = Vec::with_capacity(us.len());
        for &u in &us {
            let mut row = Vec::with_capacity(vs.len());
            for &v in &vs {
                row.push((u, v, surface.point_at(u, v, tol).ok()));
            }
            rows.push(row);
        }
        Ok(Self {
            rows,
            spans: None,
            profile,
        })
    }

    /// Whether every point of `surface` lies farther than `distance` from
    /// `target`, as a B-spline patch's span boxes prove; `false` where they
    /// do not, or for a surface without them. `surface` is the one these
    /// seeds were built over.
    ///
    /// Where it is `true`, [`SurfaceSeeds::project`] and
    /// [`project_on_surface`] at `tol` answer a foot farther than
    /// `distance` too, and do not fail: the foot they report is a point the
    /// surface evaluates to.
    #[must_use]
    pub fn farther_than(
        &self,
        surface: &SurfaceGeometry,
        target: Point,
        distance: f64,
        tol: Tolerances,
    ) -> bool {
        match (&self.spans, surface) {
            (Some(spans), SurfaceGeometry::BSpline(spline)) => {
                spans.farther_than(spline, target, distance, 0, tol)
            }
            _ => false,
        }
    }

    /// [`SurfaceSeeds::farther_than`], where the control points of a knot
    /// span prove nothing, halving its Bezier patch until each piece's
    /// control points prove it, a corner (a point of the patch) stands
    /// within `distance`, a piece is within the parametric tolerance, or
    /// it has halved `halving` times, in which three it is `false`.
    #[must_use]
    pub fn farther_than_halving(
        &self,
        surface: &SurfaceGeometry,
        target: Point,
        distance: f64,
        halving: usize,
        tol: Tolerances,
    ) -> bool {
        match (&self.spans, surface) {
            (Some(spans), SurfaceGeometry::BSpline(spline)) => {
                spans.farther_than(spline, target, distance, halving, tol)
            }
            _ => false,
        }
    }

    /// How far `target` stands from a B-spline patch at most, proven: its
    /// distance from the point the patch evaluates to at the foot
    /// [`SurfaceSeeds::project`] finds, held to the domain, and how far
    /// rounding may set that point off the patch (the slack
    /// [`SurfaceSeeds::farther_than`] reads the span boxes with). `None`
    /// for a surface without span boxes, or where the patch does not
    /// evaluate there. `surface` is the one these seeds were built over:
    /// against another patch the slack is not that patch's, and the bound
    /// does not hold.
    #[must_use]
    pub fn distance_bound(
        &self,
        surface: &SurfaceGeometry,
        target: Point,
        tol: Tolerances,
    ) -> Option<f64> {
        let (Some(spans), SurfaceGeometry::BSpline(_)) = (&self.spans, surface) else {
            return None;
        };
        let foot = spans.project(surface, target, tol).ok()?;
        // Held to the domain, the point is one of the patch's wherever the
        // search stopped.
        let ((ua, ub), (va, vb)) = surface.domain();
        let (u, v) = (
            foot.parameters.0.clamp(ua, ub),
            foot.parameters.1.clamp(va, vb),
        );
        let at = surface.point_at(u, v, tol).ok()?;
        let off = target.distance(at) + spans.slack();
        off.is_finite().then_some(off)
    }

    /// Project `target`, seeded from the stored structure, bit-identical to
    /// [`project_on_surface`] at the same sample count.
    ///
    /// # Errors
    ///
    /// As [`project_on_surface`].
    pub fn project(
        &self,
        surface: &SurfaceGeometry,
        target: Point,
        tol: Tolerances,
    ) -> OgeomResult<SurfaceProjection> {
        // The same closed form [`project_on_surface`] takes first, so the
        // two answer alike to the bit.
        if let Some(found) = closed_form(surface, target, self.profile.as_ref(), tol) {
            return Ok(found);
        }
        if let Some(spans) = &self.spans {
            return spans.project(surface, target, tol);
        }
        let mut scan = Scan::default();
        for row in &self.rows {
            scan.push_row(
                row.iter()
                    .map(|&(u, v, p)| {
                        (u, v, p.map_or(f64::INFINITY, |p| p.square_distance(target)))
                    })
                    .collect(),
            );
        }
        scan.finish().refine(surface, target, tol)
    }
}

/// The nearest point on a surface to `target`, starting from a guess.
///
/// [`project_on_surface`] brackets with a grid before refining. A caller
/// walking *along* something (the samples of a curve being projected into a
/// chart) already has a far better guess than any grid: where the previous
/// sample landed. Neighbouring samples of a curve are neighbouring points of
/// the surface, so the refinement starts inside the right basin and converges
/// in a few steps, and the grid's hundreds of evaluations per sample are not
/// spent at all.
///
/// The guess is load-bearing: this converges on the foot point nearest it, not
/// on the globally nearest one. A caller that cannot vouch for its guess
/// should check the reported distance and fall back to
/// [`project_on_surface`], which is what the exchange readers do.
///
/// # Errors
///
/// As [`project_on_surface`].
pub fn project_on_surface_from(
    surface: &SurfaceGeometry,
    target: Point,
    guess: (f64, f64),
    tol: Tolerances,
) -> OgeomResult<SurfaceProjection> {
    refine_foot(surface, target, guess, tol)
}

/// Newton on the foot-point conditions from a starting parameter pair.
///
/// The iteration is box-constrained: the parameters never leave the
/// surface's domain. A periodic direction wraps; a bounded one clamps, and a
/// coordinate held against its bound by the step is pinned there while the
/// other one keeps solving on its own. Without that, every edge that runs
/// along a face's boundary (the outer helix of a thread flank sits exactly
/// on the flank's `u` bound) pushes the unconstrained foot a hair outside
/// the domain, and a solver that then rejects the whole answer hands back
/// its seed, turns away from the true foot.
///
/// The line search damps on the distance itself, which is the quantity a
/// projection minimises, so an iterate that stops improving is the answer
/// rather than a failure.
fn refine_foot(
    surface: &SurfaceGeometry,
    target: Point,
    start: (f64, f64),
    tol: Tolerances,
) -> OgeomResult<SurfaceProjection> {
    let ((ua, ub), (va, vb)) = surface.domain();
    let periodic = (surface.is_periodic_u(), surface.is_periodic_v());
    let inside = |t: f64, a: f64, b: f64, wraps: bool| -> f64 {
        if wraps {
            a + (t - a).rem_euclid(b - a)
        } else {
            t.clamp(a, b)
        }
    };
    let square_distance = |u: f64, v: f64| -> f64 {
        surface
            .point_at(u, v, tol)
            .map_or(f64::INFINITY, |p| p.square_distance(target))
    };

    let mut x = (
        inside(start.0, ua, ub, periodic.0),
        inside(start.1, va, vb, periodic.1),
    );
    let mut best = (x.0, x.1, square_distance(x.0, x.1));

    // An offset steps down its metric (Gauss-Newton) while that descends,
    // and takes the full step only to finish where it stalls: near its
    // basis's centres of curvature an offset's curvature turns fast, and
    // the full step from a seed there can settle on a farther foot than
    // the metric's from the same seed.
    let offset = is_offset(surface);
    let mut metric_first = offset;
    let mut rounds = 0;
    loop {
        if rounds == 60 {
            if !metric_first {
                break;
            }
            metric_first = false;
            rounds = 0;
        }
        rounds += 1;
        // One evaluation, not three. Every value here comes from the same
        // jet, so they are consistent with each other, which is what a
        // Newton step needs. A step down the metric reads no second
        // derivative, and a surface with none at the point (an offset of an
        // offset with no analytic spelling) steps by Gauss-Newton on its
        // first: the curvature terms drop out of the Jacobian, which still
        // descends and converges to the same foot, only more slowly.
        let first = || {
            surface
                .point_d1_at(x.0, x.1, tol)
                .ok()
                .map(|(point, du, dv)| SurfaceJet {
                    point,
                    du,
                    dv,
                    d2u: ogeom_math::Vector::ZERO,
                    duv: ogeom_math::Vector::ZERO,
                    d2v: ogeom_math::Vector::ZERO,
                })
        };
        // An offset's second derivative costs several of its points, so it
        // is read only once the first show the foot is not yet found.
        let jet = if metric_first || offset {
            first()
        } else {
            surface.jet_at(x.0, x.1, tol).ok().or_else(first)
        };
        let Some(jet) = jet else {
            break;
        };
        let SurfaceJet {
            point: p,
            du,
            dv,
            d2u,
            duv,
            d2v,
        } = jet;
        let gap = p - target;
        // The foot point conditions: (S - target) . Su = 0 and (S - target) . Sv = 0.
        let r = [gap.dot(du), gap.dot(dv)];

        // A bounded coordinate sitting on its bound with the residual pushing
        // it further out is pinned: its condition cannot be met inside the
        // domain, and it drops out of the system.
        let pinned = |t: f64, a: f64, b: f64, wraps: bool, push: f64| -> bool {
            !wraps && ((t <= a && push < 0.0) || (t >= b && push > 0.0))
        };
        // The residual is the gradient of the half square distance, so the
        // descent pushes against it.
        let pin_u = pinned(x.0, ua, ub, periodic.0, -r[0]);
        let pin_v = pinned(x.1, va, vb, periodic.1, -r[1]);

        let free_norm = match (pin_u, pin_v) {
            (true, true) => 0.0,
            (true, false) => r[1].abs(),
            (false, true) => r[0].abs(),
            (false, false) => r[0].hypot(r[1]),
        };
        // The residual is the gap times a derivative, so it shrinks with the
        // chart's own speed: round a ring a sixth of a millimetre in radius,
        // a residual under the confusion still leaves the foot several times
        // the confusion along the surface. The gap's own tangential part, a
        // length, must be under it as well.
        let along = |r: f64, d: ogeom_math::Vector| -> f64 {
            let speed = d.magnitude();
            if speed > f64::MIN_POSITIVE {
                (r / speed).abs()
            } else {
                0.0
            }
        };
        let free_gap = match (pin_u, pin_v) {
            (true, true) => 0.0,
            (true, false) => along(r[1], dv),
            (false, true) => along(r[0], du),
            (false, false) => {
                // Read along each tangent alone, the gap's part in a skewed
                // chart reads short by up to the root of one less the
                // cosine between them (0.71 in a fan's sector beside its
                // pole, at a sixth of a turn): its part in the tangent
                // plane is held as well.
                let each = along(r[0], du).hypot(along(r[1], dv));
                let normal = du.cross(dv);
                let size = normal.square_magnitude();
                if size > f64::MIN_POSITIVE {
                    each.max((gap - normal * (gap.dot(normal) / size)).magnitude())
                } else {
                    each
                }
            }
        };
        if free_norm <= tol.confusion() && free_gap <= tol.confusion() {
            break;
        }

        if pin_u && pin_v {
            break;
        }
        let (d2u, duv, d2v) = if offset && !metric_first {
            surface.d2_at(x.0, x.1, tol).unwrap_or((d2u, duv, d2v))
        } else {
            (d2u, duv, d2v)
        };
        let j = [
            [du.dot(du) + gap.dot(d2u), du.dot(dv) + gap.dot(duv)],
            [du.dot(dv) + gap.dot(duv), dv.dot(dv) + gap.dot(d2v)],
        ];
        // The step solves the system on the free coordinates: Newton's full
        // one, and on an offset, where that cannot descend, Gauss-Newton's.
        // On the axis of a surface of revolution the full system is
        // singular (the gap along the normal cancels the speed round the
        // axis), and near the axis its step can climb; Gauss-Newton's
        // matrix is the chart's metric, which is not singular wherever the
        // chart is regular, and its step always points down the distance.
        // Where the chart is not regular either (a ball's pole, where `Su`
        // vanishes), the step is the gradient's over the metric's trace,
        // which points down too. Any other surface stops where the full
        // step cannot descend.
        let solve = |m: [[f64; 2]; 2]| -> Option<[f64; 2]> {
            let delta = match (pin_u, pin_v) {
                (true, false) => (m[1][1].abs() > f64::EPSILON).then(|| [0.0, r[1] / m[1][1]]),
                (false, true) => (m[0][0].abs() > f64::EPSILON).then(|| [r[0] / m[0][0], 0.0]),
                _ => solve_2x2(m, r),
            };
            delta.filter(|d| d[0].is_finite() && d[1].is_finite())
        };
        // Damping: halve until the distance actually falls. Each candidate is
        // put back inside the domain first, so a step aimed past a bound
        // becomes a step to it.
        let descend_from = |from: (f64, f64), delta: [f64; 2]| -> Option<((f64, f64), f64)> {
            let mut scale = 1.0;
            for _ in 0..30 {
                let candidate = (
                    inside(delta[0].mul_add(-scale, from.0), ua, ub, periodic.0),
                    inside(delta[1].mul_add(-scale, from.1), va, vb, periodic.1),
                );
                let d = square_distance(candidate.0, candidate.1);
                if d < best.2 {
                    return Some((candidate, d));
                }
                scale *= 0.5;
            }
            None
        };
        let descend = |delta: [f64; 2]| descend_from(x, delta);
        let gauss = [[du.dot(du), du.dot(dv)], [du.dot(dv), dv.dot(dv)]];
        let gradient = || {
            let trace = du.dot(du) + dv.dot(dv);
            let free = |pinned: bool, r: f64| if pinned { 0.0 } else { r / trace };
            let delta = [free(pin_u, r[0]), free(pin_v, r[1])];
            (trace > f64::MIN_POSITIVE && delta.iter().all(|d| d.is_finite())).then_some(delta)
        };
        // At a pole of the chart one tangent vanishes and every point of the
        // pole's row is the same point, so no step above can choose which
        // way to leave it: the gap's descent along the other tangent is
        // read on eight rows across the pole, and the step leaves it down
        // whichever descends furthest.
        let leave_pole = || -> Option<((f64, f64), f64)> {
            let (round_u, (a, b), wraps) = if du.magnitude() <= 1e-9 * dv.magnitude() {
                (true, (ua, ub), periodic.0)
            } else if dv.magnitude() <= 1e-9 * du.magnitude() {
                (false, (va, vb), periodic.1)
            } else {
                return None;
            };
            if !(b - a).is_finite() {
                return None;
            }
            let mut found: Option<((f64, f64), f64)> = None;
            let rows = if wraps { 8 } else { 9 };
            for k in 0..rows {
                let t = (b - a).mul_add(f64::from(k) / 8.0, a);
                let from = if round_u { (t, x.1) } else { (x.0, t) };
                let Ok((point, su, sv)) = surface.point_d1_at(from.0, from.1, tol) else {
                    continue;
                };
                let tangent = if round_u { sv } else { su };
                let speed = tangent.square_magnitude();
                if speed <= f64::MIN_POSITIVE {
                    continue;
                }
                let along = (point - target).dot(tangent) / speed;
                let delta = if round_u { [0.0, along] } else { [along, 0.0] };
                if let Some(left) = descend_from(from, delta)
                    && found.is_none_or(|f| left.1 < f.1)
                {
                    found = Some(left);
                }
            }
            found
        };
        let stepped = if metric_first {
            solve(gauss).and_then(descend)
        } else if !offset {
            solve(j).and_then(descend)
        } else {
            solve(j)
                .and_then(descend)
                // A surface read without its curvature has the two the same.
                .or_else(|| {
                    (gauss != j)
                        .then(|| solve(gauss).and_then(descend))
                        .flatten()
                })
                .or_else(|| gradient().and_then(descend))
                .or_else(leave_pole)
        };
        let Some((next, d)) = stepped else {
            if metric_first {
                metric_first = false;
                rounds = 0;
                continue;
            }
            break;
        };
        let step = (next.0 - x.0).hypot(next.1 - x.1);
        x = next;
        best = (x.0, x.1, d);
        if step <= tol.parametric() {
            if metric_first {
                metric_first = false;
                rounds = 0;
                continue;
            }
            break;
        }
    }

    let point = surface.point_at(best.0, best.1, tol)?;
    Ok(SurfaceProjection {
        parameters: (best.0, best.1),
        point,
        distance: point.distance(target),
    })
}

/// Whether the surface is an offset, or a trim of one, whose foot
/// [`refine_foot`] steps down the metric first and past the full step.
fn is_offset(surface: &SurfaceGeometry) -> bool {
    match surface {
        SurfaceGeometry::Offset(_) => true,
        SurfaceGeometry::Trimmed(t) => is_offset(t.basis()),
        _ => false,
    }
}

/// `j * d = r` for a two-by-two system, `None` when it is singular.
fn solve_2x2(j: [[f64; 2]; 2], r: [f64; 2]) -> Option<[f64; 2]> {
    let (row0, row1, rhs0, rhs1) = if j[0][0].abs() >= j[1][0].abs() {
        (j[0], j[1], r[0], r[1])
    } else {
        (j[1], j[0], r[1], r[0])
    };
    if row0[0].abs() <= f64::EPSILON * (row1[0].abs() + row0[1].abs()).max(1.0) {
        return None;
    }
    let factor = row1[0] / row0[0];
    let denom = factor.mul_add(-row0[1], row1[1]);
    if denom.abs() <= f64::EPSILON * row0[1].abs().max(1.0) {
        return None;
    }
    let d1 = factor.mul_add(-rhs0, rhs1) / denom;
    let d0 = d1.mul_add(-row0[1], rhs0) / row0[0];
    Some([d0, d1])
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use crate::{CylinderSurface, OffsetSurface};
    use ogeom_math::{Cylinder, Frame};

    const T: Tolerances = Tolerances::millimetres();

    /// A point set off an offset drum along its normal projects
    /// back to the parameters it was set off from, at the distance it was
    /// set off by, wherever it lies between the seeds.
    #[test]
    fn a_point_off_an_offset_drum_projects_to_its_foot() {
        let basis: SurfaceGeometry =
            CylinderSurface::new(Cylinder::new(Frame::WORLD, 1.5, T).unwrap(), (-0.5, 5.5))
                .unwrap()
                .into();
        let offset = SurfaceGeometry::Offset(Box::new(OffsetSurface::new(basis, 0.5).unwrap()));
        for (u, v) in [(0.1, 5.0), (1.3, 0.37), (3.0, 2.2), (5.9, 4.91)] {
            let on = offset.point_at(u, v, T).unwrap();
            let target = Point::new(on.x * 1.15, on.y * 1.15, on.z);
            let found = project_on_surface(&offset, target, 24, T).unwrap();
            assert!(
                found.point.distance(on) < T.confusion(),
                "({u}, {v}) projected to {:?}",
                found.parameters
            );
            assert!((found.distance - 0.3).abs() < 1e-9, "{}", found.distance);
        }
    }

    /// The closed forms and the profile scan answer at least as near as the
    /// grid they replace, on every surface they cover: a cone (both nappes
    /// in reach), a spindle torus, a trimmed drum whose window starts past a
    /// whole turn, an extrusion of a skew spline, a full and a partial
    /// revolution of a spline. Targets are spread over a box around each,
    /// off the axis and on it; each answer is a foot whatever the path, and
    /// a stored grid answers to the bit as the per-call projection does.
    #[test]
    fn closed_forms_are_no_farther_than_the_grid() {
        use crate::{
            ConeSurface, Curve, ExtrusionSurface, RevolutionSurface, TorusSurface, TrimmedSurface,
            curve::BSplineCurve,
        };
        use ogeom_math::{Axis, Cone, Direction, KnotVector, Torus};
        let tilted = Frame::new(
            Point::new(0.3, -0.2, 0.1),
            Direction::from_coords(0.2, 0.1, 1.0, T).unwrap(),
            Direction::from_coords(1.0, 0.0, 0.0, T).unwrap(),
            T,
        )
        .unwrap();
        let spline = Curve::BSpline(
            BSplineCurve::new(
                KnotVector::clamped_uniform(3, 6).unwrap(),
                vec![
                    Point::new(1.0, 0.0, -1.0),
                    Point::new(1.6, 0.4, -0.5),
                    Point::new(0.7, -0.3, 0.0),
                    Point::new(1.9, 0.2, 0.4),
                    Point::new(1.2, 0.5, 0.9),
                    Point::new(0.5, 0.1, 1.4),
                ],
                T,
            )
            .unwrap(),
        );
        let skew = Direction::from_coords(0.1, 0.3, 1.0, T).unwrap();
        let z = Axis::new(
            Point::ORIGIN,
            Direction::from_coords(0.0, 0.0, 1.0, T).unwrap(),
        );
        let drum: SurfaceGeometry =
            CylinderSurface::new(Cylinder::new(tilted, 1.0, T).unwrap(), (-1.0, 1.0))
                .unwrap()
                .into();
        let surfaces: Vec<SurfaceGeometry> = vec![
            ConeSurface::new(Cone::new(tilted, 0.4, 0.5, T).unwrap(), (-2.0, 1.5))
                .unwrap()
                .into(),
            TorusSurface::new(Torus::new(tilted, 1.0, 1.3, T).unwrap()).into(),
            SurfaceGeometry::Trimmed(Box::new(
                TrimmedSurface::new(drum, (7.0, 9.5), (-0.8, 0.6), T).unwrap(),
            )),
            SurfaceGeometry::Extrusion(Box::new(
                ExtrusionSurface::over(spline.clone(), skew, (-1.0, 1.5)).unwrap(),
            )),
            SurfaceGeometry::Revolution(Box::new(
                RevolutionSurface::new(spline.clone(), z, core::f64::consts::TAU).unwrap(),
            )),
            SurfaceGeometry::Revolution(Box::new(RevolutionSurface::new(spline, z, 2.0).unwrap())),
        ];
        for surface in &surfaces {
            let mut closed = 0;
            let seeds = SurfaceSeeds::over(surface, 24, T).unwrap();
            for i in 0..7 {
                for j in 0..7 {
                    for k in 0..5 {
                        let target = Point::new(
                            f64::from(i).mul_add(0.55, -1.6),
                            f64::from(j).mul_add(0.5, -1.4),
                            f64::from(k).mul_add(0.7, -1.3),
                        );
                        let found = project_on_surface(surface, target, 24, T).unwrap();
                        let profile = Profile::of(surface, 24, T);
                        if closed_form(surface, target, profile.as_ref(), T).is_some() {
                            closed += 1;
                        }
                        let grid = grid_projection(surface, target, 24, T).unwrap();
                        assert!(
                            found.distance <= grid.distance + 1e-9,
                            "{:?} at {target:?}: {} against the grid's {}",
                            surface.kind(),
                            found.distance,
                            grid.distance
                        );
                        assert_eq!(seeds.project(surface, target, T).unwrap(), found);
                    }
                }
            }
            assert!(closed > 0, "{:?} never took a closed form", surface.kind());
        }
    }

    /// A bicubic patch lying in a plane turned off every axis, its net
    /// wavy within the plane and its weights uneven, and a point set off
    /// the patch's middle along the plane's normal: the patch is nowhere
    /// nearer the point than that, and at its foot exactly that far. The
    /// halved control points prove the point farther than nine tenths of
    /// that and never farther than eleven tenths, at a micron near the
    /// origin; a million off on every axis the rounding its control points
    /// are read with proves nothing at a micron, and a millimetre off is
    /// still proven.
    #[test]
    fn halved_control_points_prove_a_point_off_a_turned_flat_patch() {
        let n = ogeom_math::Vector::new(1.0, 2.0, 3.0)
            .normalized(T)
            .unwrap();
        let e1 = ogeom_math::Vector::new(2.0, -1.0, 0.0)
            .normalized(T)
            .unwrap();
        let e2 = n.cross(e1);
        for (origin, off, proven) in [
            (Point::new(0.3, -0.2, 0.1), 1e-6, true),
            (Point::new(1e6, 1e6, 1e6), 1e-6, false),
            (Point::new(1e6, 1e6, 1e6), 1.0, true),
        ] {
            let surface = patch((3, 3), None, (5, 5), |s, t| {
                let (a, b) = (s + 0.05 * (7.0 * t).sin(), t + 0.05 * (5.0 * s).cos());
                (origin + e1 * a + e2 * b, 1.0 + 0.3 * s * t)
            });
            let foot = surface.point_at(0.5, 0.5, T).unwrap();
            let target = foot + n * off;
            let spans = SurfaceSeeds::spans_of(&surface).unwrap();
            assert_eq!(
                spans.farther_than_halving(&surface, target, 0.9 * off, 256, T),
                proven,
                "{off} off at {origin:?}"
            );
            assert!(
                !spans.farther_than_halving(&surface, target, 1.1 * off, 256, T),
                "{off} off at {origin:?}"
            );
        }
    }

    /// The turned flat patch above and a point set off its middle along
    /// the plane's normal, which stands exactly that far from the patch:
    /// the bound read off the patch is never nearer than that, and near
    /// the origin no farther than that and a hundredth of a micron; a million
    /// off on every axis the rounding the patch is read with bounds it
    /// only to a millimetre.
    #[test]
    fn a_point_off_a_turned_flat_patch_is_within_its_offset_and_the_rounding() {
        let n = ogeom_math::Vector::new(1.0, 2.0, 3.0)
            .normalized(T)
            .unwrap();
        let e1 = ogeom_math::Vector::new(2.0, -1.0, 0.0)
            .normalized(T)
            .unwrap();
        let e2 = n.cross(e1);
        for (origin, off, beyond) in [
            (Point::new(0.3, -0.2, 0.1), 1e-6, 1e-8),
            (Point::new(0.3, -0.2, 0.1), 1e-3, 1e-8),
            (Point::new(1e6, 1e6, 1e6), 1e-6, 1e-2),
        ] {
            let surface = patch((3, 3), None, (5, 5), |s, t| {
                let (a, b) = (s + 0.05 * (7.0 * t).sin(), t + 0.05 * (5.0 * s).cos());
                (origin + e1 * a + e2 * b, 1.0 + 0.3 * s * t)
            });
            let foot = surface.point_at(0.5, 0.5, T).unwrap();
            let target = foot + n * off;
            let within = SurfaceSeeds::spans_of(&surface)
                .unwrap()
                .distance_bound(&surface, target, T)
                .unwrap();
            assert!(
                within >= off && within <= off + beyond,
                "{off} off at {origin:?}: within {within:e}"
            );
        }
    }

    /// A B-spline patch from a net of `nu` by `nv` points, each with a
    /// weight; uniform clamped knots unless `knots` gives its own.
    fn patch(
        degree: (usize, usize),
        knots: Option<(Vec<f64>, Vec<f64>)>,
        (nu, nv): (usize, usize),
        at: impl Fn(f64, f64) -> (Point, f64),
    ) -> SurfaceGeometry {
        use ogeom_math::{ControlGrid, KnotVector, Weighted};
        let (ku, kv) = match knots {
            Some((u, v)) => (
                KnotVector::new(u, degree.0).unwrap(),
                KnotVector::new(v, degree.1).unwrap(),
            ),
            None => (
                KnotVector::clamped_uniform(degree.0, nu).unwrap(),
                KnotVector::clamped_uniform(degree.1, nv).unwrap(),
            ),
        };
        #[allow(clippy::cast_precision_loss)]
        let net = (0..nu)
            .flat_map(|i| {
                (0..nv).map(move |j| (i as f64 / (nu - 1) as f64, j as f64 / (nv - 1) as f64))
            })
            .map(|(s, t)| {
                let (p, w) = at(s, t);
                Weighted::new(p, w, T).unwrap()
            })
            .collect();
        crate::BSplineSurface::rational(ku, kv, ControlGrid::new(net, nu, nv).unwrap())
            .unwrap()
            .into()
    }

    /// The nearest point by brute force: the nearest of a dense grid of
    /// surface points, `per` per span and direction, polished by Newton.
    fn brute_force(surface: &SurfaceGeometry, target: Point, per: usize) -> SurfaceProjection {
        let SurfaceGeometry::BSpline(spline) = surface else {
            unreachable!()
        };
        let lines = |k: &ogeom_math::KnotVector| -> Vec<f64> {
            let (a, b) = k.domain();
            let breaks: Vec<f64> = breaks(k)
                .into_iter()
                .filter(|x| *x >= a && *x <= b)
                .collect();
            let mut out: Vec<f64> = breaks
                .windows(2)
                .flat_map(|w| spread(w[0], w[1], per).into_iter().take(per))
                .collect();
            out.push(breaks[breaks.len() - 1]);
            out
        };
        let (us, vs) = (lines(spline.u_knots()), lines(spline.v_knots()));
        let mut best = (f64::INFINITY, (0.0, 0.0));
        for &u in &us {
            for &v in &vs {
                let d = surface.point_at(u, v, T).unwrap().distance(target);
                if d < best.0 {
                    best = (d, (u, v));
                }
            }
        }
        let polished = refine_foot(surface, target, best.1, T).unwrap();
        assert!(polished.distance <= best.0);
        polished
    }

    /// The branch and bound over a B-spline patch's spans finds the
    /// nearest point of the whole patch: never farther than a dense grid
    /// polished by Newton, on a finely knotted wavy patch, one with its
    /// knots crowded into a sliver of the domain, a rational patch with
    /// unclamped knots, a patch with an edge collapsed to a pole, a closed
    /// patch with targets beside its seam and beyond its open edges, and a
    /// patch whose two bumps stand equally near a target between them.
    /// Every foot is a point on the surface at its own parameters, and a
    /// stored set of span boxes answers as the per-call projection does, to the
    /// bit.
    #[test]
    fn a_spline_foot_is_the_nearest_point_of_the_whole_patch() {
        let wavy = patch((3, 3), None, (43, 43), |s, t| {
            let (x, y) = (20.0 * s, 20.0 * t);
            (
                Point::new(x, y, 0.8 * (0.7 * x).sin() * (0.45 * y).cos()),
                1.0,
            )
        });
        // Every knot but the ends inside the last thirtieth of `u`.
        let mut crowded_u = vec![0.0; 4];
        crowded_u.extend((1..20).map(|k| 0.97 + 0.03 * f64::from(k) / 20.0));
        crowded_u.extend([1.0; 4]);
        let crowded = patch(
            (3, 3),
            Some((crowded_u, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0])),
            (23, 4),
            |s, t| {
                let (x, y) = (10.0 * s, 4.0 * t);
                (Point::new(x, y, (1.3 * x).sin() + 0.2 * y * y), 1.0)
            },
        );
        let unclamped = patch(
            (2, 3),
            Some((
                (0..12).map(f64::from).collect(),
                (0..13).map(|k| 0.5 * f64::from(k)).collect(),
            )),
            (9, 9),
            |s, t| {
                let (x, y) = (6.0 * s, 6.0 * t);
                let w = 0.6 + 1.2 * (s * t + 0.3 * (5.0 * s).sin().abs());
                (Point::new(x, y, (x - 3.0) * (y - 3.0) / 4.0), w)
            },
        );
        let pole = patch((3, 2), None, (8, 9), |s, t| {
            let (angle, r) = (std::f64::consts::PI * 1.5 * t, 3.0 * s);
            (
                Point::new(r * angle.cos(), r * angle.sin(), 2.0 - 2.0 * s),
                1.0,
            )
        });
        let seam = patch((3, 3), None, (13, 6), |s, t| {
            let angle = std::f64::consts::TAU * s;
            let r = 2.0 + 0.3 * (3.0 * angle).sin();
            (Point::new(r * angle.cos(), r * angle.sin(), 4.0 * t), 1.0)
        });
        let bumps = patch((3, 3), None, (21, 9), |s, t| {
            let bump = |c: f64| (-((s - c) * (s - c)) / 0.004).exp();
            (Point::new(s, 0.4 * t, 0.3 * (bump(0.3) + bump(0.7))), 1.0)
        });
        let targets = |lo: Point, hi: Point| -> Vec<Point> {
            (0..27)
                .map(|k| {
                    let f = |n: i32| f64::from((k / n) % 3) / 2.0;
                    Point::new(
                        lo.x + (hi.x - lo.x) * f(1),
                        lo.y + (hi.y - lo.y) * f(3),
                        lo.z + (hi.z - lo.z) * f(9),
                    )
                })
                .collect()
        };
        let cases: Vec<(&str, SurfaceGeometry, Vec<Point>)> = vec![
            (
                "wavy",
                wavy,
                targets(Point::new(-3.0, -2.0, -4.0), Point::new(23.0, 22.0, 4.0)),
            ),
            (
                "crowded",
                crowded,
                targets(Point::new(-1.0, -1.0, -2.0), Point::new(11.0, 5.0, 3.0)),
            ),
            (
                "unclamped",
                unclamped,
                targets(Point::new(-1.0, -1.0, -3.0), Point::new(7.0, 7.0, 3.0)),
            ),
            (
                "pole",
                pole,
                targets(Point::new(-3.5, -3.5, -1.0), Point::new(3.5, 3.5, 3.0)),
            ),
            (
                "seam",
                seam,
                [
                    targets(Point::new(1.0, -0.4, -1.0), Point::new(3.0, 0.4, 5.0)),
                    targets(Point::new(-3.0, -3.0, 1.0), Point::new(3.0, 3.0, 3.0)),
                ]
                .concat(),
            ),
            (
                "bumps",
                bumps,
                targets(Point::new(0.4, -0.2, 0.5), Point::new(0.6, 0.6, 1.5)),
            ),
        ];
        for (name, surface, targets) in &cases {
            let seeds = SurfaceSeeds::over(surface, 16, T).unwrap();
            for &target in targets {
                let found = project_on_surface(surface, target, 16, T).unwrap();
                let reference = brute_force(surface, target, 8);
                assert!(
                    found.distance <= reference.distance + T.confusion(),
                    "{name} at {target:?}: {} at {:?}, the brute force {} at {:?}",
                    found.distance,
                    found.parameters,
                    reference.distance,
                    reference.parameters
                );
                let (u, v) = found.parameters;
                let on = surface.point_at(u, v, T).unwrap();
                assert!(on.distance(found.point) < 1e-12, "{name} at {target:?}");
                assert_eq!(seeds.project(surface, target, T).unwrap(), found, "{name}");
            }
        }
    }

    /// Two feet equally near: the target stands over the middle of a patch
    /// symmetric about `u = 1/2`, between two equal bumps. Either foot is
    /// right; the one returned is the same on every call and from a stored
    /// set of span boxes, and it is on one bump or the other.
    #[test]
    fn a_tie_between_two_feet_resolves_the_same_way_every_time() {
        let bumps = patch((3, 3), None, (21, 9), |s, t| {
            let bump = |c: f64| (-((s - c) * (s - c)) / 0.004).exp();
            (Point::new(s, 0.4 * t, 0.3 * (bump(0.3) + bump(0.7))), 1.0)
        });
        let target = Point::new(0.5, 0.2, 0.9);
        let first = project_on_surface(&bumps, target, 16, T).unwrap();
        let reference = brute_force(&bumps, target, 8);
        assert!(first.distance <= reference.distance + T.confusion());
        let u = first.parameters.0;
        assert!((u - 0.5).abs() > 0.1, "landed between the bumps at {u}");
        let seeds = SurfaceSeeds::over(&bumps, 16, T).unwrap();
        for _ in 0..3 {
            assert_eq!(project_on_surface(&bumps, target, 16, T).unwrap(), first);
            assert_eq!(seeds.project(&bumps, target, T).unwrap(), first);
        }
    }

    /// A foot seeded beside a point on a thin drum lands on the point.
    ///
    /// Round a drum a sixth of a millimetre in radius, a radian of the chart
    /// is a sixth of a millimetre of the surface, and the residual (the gap
    /// times the chart's speed) is under the confusion while the foot still
    /// stands three confusions off along the surface. The seed is that
    /// close; the foot must not stay there.
    #[test]
    fn a_foot_on_a_thin_drum_converges_along_the_surface() {
        let drum: SurfaceGeometry =
            CylinderSurface::new(Cylinder::new(Frame::WORLD, 0.16, T).unwrap(), (-1.0, 1.0))
                .unwrap()
                .into();
        for (u, v) in [(0.5, 0.0), (3.0, 0.4), (6.0, -0.7)] {
            let target = drum.point_at(u, v, T).unwrap();
            let found = project_on_surface_from(&drum, target, (u + 2e-6, v), T).unwrap();
            assert!(
                found.distance <= T.confusion(),
                "({u}, {v}) stopped {:.2e} off at {:?}",
                found.distance,
                found.parameters
            );
        }
    }

    /// A foot in a skewed chart is found on the surface: a flat bilinear
    /// patch a millimetre across whose parameter directions stand a twelfth
    /// of a turn apart, a point on it sought from a guess twice the
    /// confusion off it, square in the plane to the bisector of the two
    /// directions. Read along each direction alone, that gap shows at under
    /// two fifths of its length, under the confusion.
    #[test]
    fn a_foot_in_a_skewed_chart_is_found_on_the_surface() {
        let turn = 30f64.to_radians();
        let (a, b) = (
            ogeom_math::Vector::new(1.0, 0.0, 0.0),
            ogeom_math::Vector::new(turn.cos(), turn.sin(), 0.0),
        );
        let flat = patch((1, 1), None, (2, 2), |s, t| {
            (Point::ORIGIN + a * s + b * t, 1.0)
        });
        let (u, v) = (0.4, 0.3);
        let target = flat.point_at(u, v, T).unwrap();
        let half = (turn / 2.0).sin_cos();
        let off = ogeom_math::Vector::new(-half.0, half.1, 0.0) * (2.0 * T.confusion());
        let det = a.x * b.y - a.y * b.x;
        let guess = (
            u + (off.x * b.y - off.y * b.x) / det,
            v + (a.x * off.y - a.y * off.x) / det,
        );
        let start = flat.point_at(guess.0, guess.1, T).unwrap();
        assert!(start.distance(target) > 1.5 * T.confusion());
        let found = project_on_surface_from(&flat, target, guess, T).unwrap();
        assert!(
            found.distance <= T.confusion(),
            "stopped {:.2e} off at {:?}",
            found.distance,
            found.parameters
        );
    }

    /// What the span boxes say is farther than a distance is: every point
    /// of a dense grid of the patch, and the foot projection finds, lies
    /// past it; and a point on the patch is never farther than anything.
    #[test]
    fn a_patch_its_span_boxes_hold_farther_than_a_distance_is_that_far_everywhere() {
        use crate::Surface as _;
        let mut state = 0x9e37_79b9_7f4a_7c15_u64;
        let mut unit = move || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            #[allow(clippy::cast_precision_loss)]
            let x = (state >> 11) as f64 / (1_u64 << 53) as f64;
            x
        };
        let (mut held, mut open) = (0, 0);
        for case in 0..24_usize {
            let degree = (1 + case % 6, 1 + (case / 6) % 3);
            let (nu, nv) = (degree.0 + 1 + case % 9, degree.1 + 1 + case % 4);
            let (a, b) = (unit() * 6.0, unit() * 4.0);
            let surface = patch(degree, None, (nu, nv), |s, t| {
                let weight = 0.3 + 2.7 * (0.5 + 0.5 * (a * s + b * t).sin());
                let point = Point::new(
                    20.0 * s,
                    8.0 * t + (a * s).cos(),
                    3.0 * (b * t).sin() * (a * s).sin(),
                );
                (point, weight)
            });
            let seeds = SurfaceSeeds::over(&surface, 16, T).unwrap();
            let ((ua, ub), (va, vb)) = surface.domain();
            let grid: Vec<Point> = (0..=120)
                .flat_map(|i| (0..=40).map(move |j| (i, j)))
                .map(|(i, j)| {
                    let (s, t) = (f64::from(i) / 120.0, f64::from(j) / 40.0);
                    surface
                        .point_at(ua + (ub - ua) * s, va + (vb - va) * t, T)
                        .unwrap()
                })
                .collect();
            for _ in 0..40 {
                let target = Point::new(
                    unit().mul_add(26.0, -3.0),
                    unit().mul_add(14.0, -3.0),
                    unit().mul_add(10.0, -5.0),
                );
                let distance = unit() * 2.0;
                if !seeds.farther_than(&surface, target, distance, T) {
                    open += 1;
                    continue;
                }
                held += 1;
                let nearest = grid
                    .iter()
                    .map(|p| p.distance(target))
                    .fold(f64::INFINITY, f64::min);
                assert!(
                    nearest > distance,
                    "case {case}: a grid point {nearest} off"
                );
                let foot = project_on_surface(&surface, target, 32, T).unwrap();
                assert!(
                    foot.distance > distance,
                    "case {case}: the foot {} off",
                    foot.distance
                );
            }
            for p in grid.iter().step_by(97) {
                assert!(
                    !seeds.farther_than(&surface, *p, 0.0, T),
                    "case {case}: {p:?}"
                );
            }
        }
        assert!(held > 100 && open > 100, "{held} held, {open} open");
    }

    /// A rational patch whose weights are all within the confusion of
    /// zero does not evaluate, and its projection fails: its span boxes
    /// hold nothing farther than anything, so a point asked against it
    /// fails as it did, where it is far from the patch too. Weights just
    /// clear of the confusion evaluate, and what the boxes hold farther
    /// is.
    #[test]
    fn span_boxes_hold_nothing_farther_on_a_patch_too_light_to_evaluate() {
        use ogeom_math::{ControlGrid, KnotVector, Weighted};
        let light = |least: f64| -> SurfaceGeometry {
            let (nu, nv) = (5, 3);
            #[allow(clippy::cast_precision_loss)]
            let net = (0..nu)
                .flat_map(|i| (0..nv).map(move |j| (i as f64, j as f64)))
                .map(|(i, j)| {
                    let weight = least * (1.0 + 0.4 * ((i + j) % 3.0));
                    let point = Point::new(i, j, (i * j).sin());
                    Weighted {
                        scaled: ogeom_math::bspline::Blend::scale(point, weight),
                        weight,
                    }
                })
                .collect();
            crate::BSplineSurface::rational(
                KnotVector::clamped_uniform(2, nu).unwrap(),
                KnotVector::clamped_uniform(2, nv).unwrap(),
                ControlGrid::new(net, nu, nv).unwrap(),
            )
            .unwrap()
            .into()
        };
        let far = Point::new(40.0, -30.0, 25.0);
        let near = Point::new(2.0, 1.0, 3.0);
        let tiny = light(T.confusion() * 0.5);
        assert!(project_on_surface(&tiny, far, 32, T).is_err());
        let seeds = SurfaceSeeds::spans_of(&tiny).unwrap();
        assert!(seeds.project(&tiny, far, T).is_err());
        assert!(!seeds.farther_than(&tiny, far, 1.0, T));
        let clear = light(T.confusion() * 2.0);
        let seeds = SurfaceSeeds::spans_of(&clear).unwrap();
        for target in [far, near] {
            let foot = project_on_surface(&clear, target, 32, T).unwrap();
            assert_eq!(seeds.project(&clear, target, T).unwrap(), foot);
            if seeds.farther_than(&clear, target, 1.0, T) {
                assert!(foot.distance > 1.0);
            }
        }
        assert!(seeds.farther_than(&clear, far, 1.0, T));
    }
}
