//! Parallel sections between two rails. A direct similarity in a plane is
//! linear in both images of its reference chord, including when it turns.
//! The two rails can therefore carry the section in their own spline basis.

use std::collections::BinaryHeap;

use ogeom_algo::sweep::roles;
use ogeom_math::Interval;

use super::bounded::{self, Bounded, Grid, Point4};

use super::*;

mod certify;
mod input;

/// Sweep a closed planar edge or wire into a solid between two open rails.
///
/// The rails start in the section plane. Their starts are reference points,
/// not necessarily vertices: a centre and a rim point work as well as two
/// opposite corners. At each equal fraction of their exact B-spline parameters
/// (not arc length), the section moves, turns and scales uniformly in a
/// parallel plane so those points follow the rails. Each rail is one edge
/// or a one-edge wire. Both must have the same weights after normalizing,
/// raising and refining to common knots. The walls are exact, one per edge.
/// For an open profile and a moving section plane see [`make_sweep_two_rails`].
///
/// The profile and rails generate the solid. Each profile edge generates its
/// wall and end images, each vertex its path, and the profile both caps.
/// A rail starting at a profile vertex also generates that vertex's path.
///
/// # Errors
///
/// Construction if a curve has no exact clamped spline form, the profile
/// has no certified plane or signed area, a rail starts off that plane,
/// the plane's normal is too loosely fixed by the profile's poles to place
/// the rails at their distance or to fix their heights, matching the
/// rails' knots would move one past confusion, the rails have different
/// heights or do not advance strictly in control order, or the control
/// nets do not prove a simple skin with resolved width and profile chords.
/// Also if any wall pole, with the inputs' coordinate rounding, the
/// rounding of reading each curve and the normal's freedom carried through
/// every operation, is not certified within confusion of its exact
/// construction ("the two-rail profile normal is underdetermined at the
/// rails" where the normal's freedom dominates the bound, "the two-rail
/// walls lose modelling precision against their exact construction"
/// otherwise), a curve as read is not within confusion of its input or has
/// two distinct knots that round to one, or a pole falls outside the
/// modelling range. A spline edge's input is its stored curve trimmed to
/// the edge, a non-spline edge's its computed B-spline form, and a
/// placement's the edge's composed transform.
pub fn make_sweep_two_rails_solid(
    model: &mut Model,
    profile: &Shape,
    rail_a: &Shape,
    rail_b: &Shape,
    tol: Tolerances,
) -> OgeomResult<Built> {
    let mut section = read_section(model, profile, "two-rail profile", tol)?;
    if !section.closed {
        ogeom_bail!(Construction, "a two-rail solid needs a closed profile");
    }
    // Fresh spline rows keep even conics at their exact rational pace on
    // the wall and on the cap. No fitted map back to an angular parameter.
    let mut inputs = Vec::with_capacity(section.edges.len());
    for edge in &mut section.edges {
        edge.edge = None;
        let Some(source) = &edge.source else {
            ogeom_bail!(Construction, "a two-rail profile edge lacks its source");
        };
        let read = input::read(model, source, tol)?;
        require_clamped(&read.curve)?;
        inputs.push(Input {
            knot_gap: input::knot_gap(&read),
            poles: read.poles,
        });
        edge.curve = read.curve;
    }
    let ([a, b], moved) = paired_rails(model, rail_a, rail_b, tol)?;
    let poles = exact_poles(&section, &inputs);
    let fit = profile_plane(&poles, tol)?;
    let starts = [&a, &b].map(|c| c.control_points()[0].point());
    let joint_round = place_starts(&poles, &fit, starts, tol)?;
    let (rows, min_scale) = rail_rows(&a, &b, &fit, joint_round, tol)?;
    let plane = fit.plane;
    require_separation(&section, plane, min_scale, tol)?;
    let first = &rows[0];
    let last = &rows[rows.len() - 1];
    let (
        certify::Walls {
            surfaces: walls,
            caps,
        },
        _,
    ) = certify::walls(&section, &inputs, &a, &b, moved, &fit, tol)?;
    let mut surfaces = Vec::with_capacity(section.edges.len());
    let mut far = Section {
        edges: Vec::with_capacity(section.edges.len()),
        closed: true,
    };
    for (edge, wall) in section.edges.iter_mut().zip(walls) {
        edge.curve = wall.iso_v_curve(0.0, tol)?;
        far.edges.push(SectionEdge {
            edge: None,
            curve: wall.iso_v_curve(1.0, tol)?,
            paced: true,
            source: None,
        });
        surfaces.push(vec![wall]);
    }
    // This also proves the section itself simple, including a one-edge seam.
    match clear::meeting(&surfaces, true, tol)? {
        None => {}
        Some(clear::Meeting::Crossing(p)) => {
            ogeom_bail!(Construction, "the two-rail skin crosses itself at {p:?}")
        }
        Some(clear::Meeting::Unsure(p, gap)) => ogeom_bail!(
            Construction,
            "the two-rail skin is not proved clear near {p:?} at a gap of {gap:e}"
        ),
        Some(clear::Meeting::Unjoined(p)) => {
            ogeom_bail!(
                Construction,
                "the two-rail walls part at a joint near {p:?}"
            )
        }
    }
    // Certify the actual bottom row, including projection onto the plane.
    let (normal, _) = oriented_normal(&section, plane.normal(), min_scale, tol)?;
    let sections = [section, far];
    let SheetFaces {
        mut faces,
        borders,
        rails,
    } = sheet_faces(model, &sections, &surfaces, &[(0, 1)], false, false, tol)?;
    let [Some(bottom), Some(top)] = borders.as_slice() else {
        ogeom_bail!(Construction, "the two-rail skin lacks an end row");
    };
    // The wire turns positively about the plane normal. Its wall chart
    // (along the wire, then along the rails) faces out for positive travel.
    let forward = (last.origin - first.origin).dot(normal.vector()) > 0.0;
    let mut history = History::new();
    for (i, wall) in faces.iter_mut().enumerate() {
        if !forward {
            *wall = wall.reversed();
        }
        let Some(edge) = &sections[0].edges[i].source else {
            ogeom_bail!(Construction, "a two-rail wall lacks its profile edge");
        };
        let Some((vertex, _)) = edge_vertices(model, edge)? else {
            ogeom_bail!(Construction, "a two-rail profile edge has no vertices");
        };
        model.set_derived(wall, std::slice::from_ref(edge), roles::SWEEP_SIDE)?;
        for image in [&*wall, &bottom[i].0, &top[i].0] {
            history.generate(edge, image.clone());
        }
        let path = &rails[0][i].0;
        model.set_derived(path, std::slice::from_ref(&vertex), roles::SWEEP_RAIL)?;
        history.generate(&vertex, path.clone());
        let p = sections[0].edges[i].curve.control_points()[0].point();
        for (rail, start) in [(rail_a, first.origin), (rail_b, first.origin + first.x)] {
            // A vertex and a rail start name one point at modelling resolution.
            if p.distance(start) <= tol.confusion() {
                history.generate(rail, path.clone());
            }
        }
    }
    // Each cap passes through the origin its row was built from, which
    // `certify` credits with the row's distance from the cap.
    for (row, origin, reverse, role) in [
        (bottom, caps[0], forward, roles::SWEEP_BOTTOM),
        (top, caps[1], !forward, roles::SWEEP_TOP),
    ] {
        let surface = PlaneSurface::new(Plane::through(origin, normal));
        let rim = row.iter().map(|(edge, _)| edge.clone()).collect();
        let cap = make_face_with_pcurves(model, surface.into(), &[rim], tol)?.shape;
        let cap = if reverse { cap.reversed() } else { cap };
        model.set_derived(&cap, std::slice::from_ref(profile), role)?;
        history.generate(profile, cap.clone());
        faces.push(cap);
    }
    let shell = make_shell(model, &faces)?.shape;
    let shape = ogeom_algo::make_solid(model, &[shell])?.shape;
    // make_solid orients shells; it does not validate the edge representations.
    let diagnosis = ogeom_algo::check(model, &shape, tol)?;
    if !diagnosis.is_valid() {
        ogeom_bail!(
            Construction,
            "invalid two-rail solid: {:?}",
            diagnosis.problems
        );
    }
    for input in [profile, rail_a, rail_b] {
        history.generate(input, shape.clone());
    }
    Ok(Built { shape, history })
}

fn require_clamped(curve: &BSplineCurve) -> OgeomResult<()> {
    if !curve.knots().is_clamped() {
        ogeom_bail!(Construction, "a two-rail solid needs clamped splines");
    }
    Ok(())
}

/// Names a profile whose poles leave its normal too loose to say whether
/// distant rail points lie in the planes it sets.
const UNDERDETERMINED: &str = "the two-rail profile normal is underdetermined at the rails";

/// The profile's plane, fixed by its poles alone, and how firmly they fix it.
struct ProfilePlane {
    /// Through the pole `p` of the triangle `p`, `q`, `r` fixing the normal.
    plane: Plane,
    /// `p`, `q` and `r`.
    poles: [Point; 3],
    /// In-plane unit axes from `p`, `u` along `q - p`.
    u: Vector,
    w: Vector,
    /// `q - p` and `r - p` along `u` and `w`.
    q: [f64; 2],
    r: [f64; 2],
    /// The distance of `r` from the line `p q`, at most the length `p q`.
    height: f64,
    /// Bounds, at every pole as computed, its distance from this plane
    /// plus its distance from any plane the exact input's poles lie in.
    spread: f64,
}

impl ProfilePlane {
    /// How far a plane the exact poles lie in can lie from
    /// this one at `origin + d`, or how much its offset can change
    /// along `d` when `from_pole` is false. The two signed distances
    /// differ by an affine function bounded by `spread` at `p`, `q` and `r`.
    /// Its value at a point is at most `spread` times the sum of the point's
    /// absolute barycentric coordinates, and its change along `d` is at
    /// most twice `spread` times the absolute coordinates of `d`.
    fn ambiguity(&self, d: Vector, from_pole: bool) -> f64 {
        let n = self.plane.normal().vector();
        let (x, y) = (d.dot(self.u), d.dot(self.w));
        let ([qx, qy], [rx, ry]) = (self.q, self.r);
        let det = qx * ry - qy * rx;
        let a = (x * ry - y * rx) / det;
        let b = (qx * y - qy * x) / det;
        // Each projection rounds by a few ulps of its vector's length and
        // `det` by a few of `|q|²`, against `det` near `|q| height`.
        let base = qx.abs() + qy.abs();
        let slack = 32.0
            * f64::EPSILON
            * (1.0 + (d.magnitude() + base * (a.abs() + b.abs())) / self.height);
        // The difference's gradient is within `8 spread / height` of the
        // plane, and its normal part is second order in that angle.
        let angle = 8.0 * self.spread / self.height;
        let across = d.dot(n).abs() * angle * angle;
        let weights = if from_pole {
            (1.0 - a - b).abs() + a.abs() + b.abs()
        } else {
            2.0 * (a.abs() + b.abs())
        };
        self.spread * (weights + slack) + across
    }
}

/// The bounds a profile edge was read with (see [`input`]).
struct Input {
    /// Per pole, on its stored homogeneous coordinates.
    poles: Vec<[f64; 4]>,
    /// How far its stored knots move the curve of its exact poles.
    knot_gap: f64,
}

/// Every profile pole as the quotient of its stored homogeneous
/// coordinates, with a bound per coordinate on how far the exact input's
/// pole can lie from it.
///
/// The bounds enclose every admissible real numerator and weight, so the
/// quotient's bound covers each admissible real pole: the reader's rounding
/// and the division's own included. Reading a pole as `w.point()` instead
/// would round twice more than half an ulp credits.
fn exact_poles(section: &Section, inputs: &[Input]) -> Vec<(Point, [f64; 3])> {
    section
        .edges
        .iter()
        .zip(inputs)
        .flat_map(|(edge, input)| edge.curve.control_points().iter().zip(&input.poles))
        .map(|(w, e)| {
            let s = w.scaled.to_array();
            let weight = Bounded::within(w.weight, e[3]);
            let q: [Bounded; 3] = core::array::from_fn(|c| Bounded::within(s[c], e[c]).div(weight));
            (Point::new(q[0].v, q[1].v, q[2].v), q.map(Bounded::bound))
        })
        .collect()
}

/// The plane of the profile's poles. Rail starts never set it: a far start
/// would tilt it by an angle no pole witnesses.
fn profile_plane(poles: &[(Point, [f64; 3])], tol: Tolerances) -> OgeomResult<ProfilePlane> {
    let points: Vec<_> = poles.iter().map(|p| p.0).collect();
    let round = roundoff(points.iter().copied(), tol)?;
    let fit = fitted_plane(&points, tol)?;
    let n = fit.plane.normal().vector();
    let origin = fit.plane.origin();
    let (mut residual, mut rounded, mut inexact) = (0.0_f64, 0.0_f64, 0.0_f64);
    for &(x, e) in poles {
        if fit.plane.distance_to(x) > round {
            ogeom_bail!(Construction, "the two-rail profile is not planar");
        }
        let distance = bounded_dot(x, origin, n);
        let off = distance.v.abs() + distance.bound();
        let across = e[0] * n.x.abs() + e[1] * n.y.abs() + e[2] * n.z.abs();
        if !(off.is_finite() && across.is_finite()) {
            ogeom_bail!(Construction, "the two-rail profile is not planar");
        }
        residual = residual.max(off);
        // Three subnormal steps cover the sum's own rounding near zero.
        rounded = rounded.max(across * (1.0 + 4.0 * f64::EPSILON) + 3.0 * f64::from_bits(1));
        inexact = inexact.max(bounded::norm_up(e));
    }
    // A plane the exact poles lie in has its normal within the angle
    // `8 spread / height` of this one, so a pole's offset across it differs
    // from `rounded` by at most `inexact` times that angle. The residual is
    // read against `n`, unit to within 4 ulps.
    let feedback = (8.0 * inexact / fit.height).next_up();
    if feedback.is_nan() || feedback >= 0.5 {
        ogeom_bail!(Construction, "{UNDERDETERMINED}");
    }
    let spread = 1.01 * (residual * (1.0 + 8.0 * f64::EPSILON) + rounded) / (1.0 - feedback);
    Ok(ProfilePlane { spread, ..fit })
}

/// The unit roundoff, `2^-53`.
const UNIT: f64 = f64::EPSILON / 2.0;

/// `(a - b) · n` with a bound on its rounding, the subtraction included.
fn bounded_dot(a: Point, b: Point, n: Vector) -> Bounded {
    let [a, b] = [a, b].map(|p| p.to_array().map(Bounded::exact));
    let along = |i: usize, k: f64| a[i].sub(b[i]).mul(Bounded::exact(k));
    along(0, n.x).add(along(1, n.y)).add(along(2, n.z))
}

/// A plane through a diameter of the points and the greatest altitude
/// over it, which avoids dividing by a short (or stationary) first
/// tangent. Each altitude is measured from the nearer end of the
/// diameter with the unit base projected out before any cross product,
/// so rounding scales with that distance, never with the diameter's
/// square.
fn fitted_plane(points: &[Point], tol: Tolerances) -> OgeomResult<ProfilePlane> {
    let (mut p, mut q) = (points[0], points[0]);
    for (i, &a) in points.iter().enumerate() {
        for &b in &points[i + 1..] {
            if (b - a).square_magnitude() > (q - p).square_magnitude() {
                (p, q) = (a, b);
            }
        }
    }
    let base = (q - p).magnitude();
    if base > tol.confusion() {
        let u = (q - p) / base;
        let (mut v, mut r) = (Vector::ZERO, p);
        for &x in points {
            let d = if (x - p).square_magnitude() <= (x - q).square_magnitude() {
                x - p
            } else {
                x - q
            };
            let h = d - u * d.dot(u);
            if h.square_magnitude() > v.square_magnitude() {
                (v, r) = (h, x);
            }
        }
        let height = v.magnitude();
        if height > tol.confusion() {
            let w = v / height;
            let normal = Direction::new(u.cross(w), tol)?;
            let local = |x: Point| [(x - p).dot(u), (x - p).dot(w)];
            return Ok(ProfilePlane {
                plane: Plane::through(p, normal),
                poles: [p, q, r],
                u,
                w,
                q: local(q),
                r: local(r),
                height,
                spread: 0.0,
            });
        }
    }
    ogeom_bail!(Construction, "the two-rail profile has no width")
}

/// Check that both rail starts lie in the profile plane, to the rounding
/// of their coordinates and the normal's freedom at their distance, and
/// that projecting the profile onto the first rail's section plane moves
/// no pole past confusion. Returns the joint coordinate rounding.
fn place_starts(
    exact: &[(Point, [f64; 3])],
    fit: &ProfilePlane,
    starts: [Point; 2],
    tol: Tolerances,
) -> OgeomResult<f64> {
    let poles = || exact.iter().map(|p| p.0);
    let round = roundoff(poles().chain(starts), tol)?;
    let n = fit.plane.normal().vector();
    let origin = fit.plane.origin();
    for s in starts {
        let d = s - origin;
        let slack = round + fit.ambiguity(d, true);
        if d.dot(n).abs() > slack {
            ogeom_bail!(Construction, "both rails must start in the profile plane");
        }
        if slack > tol.confusion() {
            ogeom_bail!(Construction, "{UNDERDETERMINED}");
        }
    }
    for pole in poles() {
        // `n` is unit to within 4 ulps.
        let shift = bounded_dot(pole, starts[0], n);
        let shift = (shift.v.abs() + shift.bound()) * (1.0 + 8.0 * f64::EPSILON);
        if !shift.is_finite() || shift > tol.confusion() {
            ogeom_bail!(
                Construction,
                "projecting the profile onto the first rail's section plane moves it past confusion"
            );
        }
    }
    Ok(round)
}

fn enclosure(x: Bounded) -> OgeomResult<Interval> {
    let error = x.bound();
    if !error.is_finite() {
        ogeom_bail!(Construction, "two-rail signed area lost precision");
    }
    Ok(Interval::new(
        (x.v - error).next_down(),
        (x.v + error).next_up(),
    ))
}

/// The direction about which the profile turns positively, with the
/// halvings spent resolving its signed area.
fn oriented_normal(
    section: &Section,
    normal: Direction,
    scale: f64,
    tol: Tolerances,
) -> OgeomResult<(Direction, usize)> {
    // A one-edge loop has no distinct vertex pair. Demand resolvable
    // area even at the narrowest section (area scales quadratically).
    let floor = (tol.confusion() / scale).powi(2);
    match area_sign(section, normal, floor)? {
        (Some(true), splits) => Ok((normal, splits)),
        (Some(false), splits) => Ok((-normal, splits)),
        (None, _) => ogeom_bail!(
            Construction,
            "the two-rail profile has no resolved signed area"
        ),
    }
}

/// Outward-rounded bounds on a sum whose terms come and go.
struct Sum {
    lo: f64,
    hi: f64,
}

impl Sum {
    fn add(&mut self, t: &Interval) {
        self.lo = (self.lo + t.lo()).next_down();
        self.hi = (self.hi + t.hi()).next_up();
    }

    /// Each bound stays a bound on the remaining exact terms' bounds.
    fn remove(&mut self, t: &Interval) {
        self.lo = (self.lo - t.lo()).next_down();
        self.hi = (self.hi - t.hi()).next_up();
    }
}

/// A rational Bezier piece still open to halving, keyed by its term's width.
struct Live {
    piece: Grid,
    depth: u32,
    term: Interval,
}

impl PartialEq for Live {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other).is_eq()
    }
}

impl Eq for Live {}

impl PartialOrd for Live {
    fn partial_cmp(&self, other: &Self) -> Option<core::cmp::Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Live {
    fn cmp(&self, other: &Self) -> core::cmp::Ordering {
        self.term.width().total_cmp(&other.term.width())
    }
}

/// Whether twice the signed area about `normal` exceeds `floor`
/// (`Some(true)`), falls below `-floor` (`Some(false)`) or stays
/// unresolved, and how many halvings that took.
///
/// Twice the signed area is the integral of n · (P × P'). With P=A/W
/// the W' term cancels. On a degree-p Bezier span, the pair i < j in
/// A × A' contributes (j-i) B_i B_j / (t(1-t)) times the pole cross
/// product. This basis factor is nonnegative; integrate it exactly as a
/// degree 2p-2 Bernstein polynomial, bounding 1/W² by the weight hull,
/// and halve rational pieces while that bound leaves the sign open.
fn area_sign(
    section: &Section,
    normal: Direction,
    floor: f64,
) -> OgeomResult<(Option<bool>, usize)> {
    let n = normal.vector();
    // Measure from a pole of the profile: the rounding of each cross
    // product grows with the square of the distance from the origin.
    let origin = section.edges[0].curve.control_points()[0]
        .point()
        .to_array();
    let local = |w: &Weighted<Point>| -> Point4 {
        let weight = Bounded::exact(w.weight);
        let a = w.scaled.to_array();
        let [x, y, z] = core::array::from_fn(|i| {
            Bounded::exact(a[i]).sub(weight.mul(Bounded::exact(origin[i])))
        });
        [x, y, z, weight]
    };
    let det = |a: Point4, b: Point4| {
        let minor = |i: usize, j: usize| a[i].mul(b[j]).sub(a[j].mul(b[i]));
        minor(1, 2)
            .mul(Bounded::exact(n.x))
            .add(minor(2, 0).mul(Bounded::exact(n.y)))
            .add(minor(0, 1).mul(Bounded::exact(n.z)))
    };
    let chord = |a: Point4, b: Point4| enclosure(det(a, b).div(a[3].mul(b[3])));
    let term = |piece: &Grid| -> OgeomResult<Interval> {
        let p = piece.len() - 1;
        let (mut lo, mut hi) = (f64::INFINITY, 0.0_f64);
        for row in piece {
            let w = enclosure(row[0][3])?;
            lo = lo.min(w.lo());
            hi = hi.max(w.hi());
        }
        let weights = Interval::new(lo, hi).square();
        let mut sum = Interval::point(0.0);
        for (i, a) in piece.iter().enumerate() {
            for (j, b) in piece.iter().enumerate().skip(i + 1) {
                let factor = bounded::choose(p, i)
                    .mul(bounded::choose(p, j))
                    .mul(Bounded::count(j - i))
                    .div(bounded::choose(2 * p - 2, i + j - 1).mul(Bounded::count(2 * p - 1)));
                let term = enclosure(det(a[0], b[0]).mul(factor))?
                    .checked_div(&weights)
                    .ok_or_else(|| {
                        ogeom_err!(Construction, "two-rail signed area has uncertain weights")
                    })?;
                sum = sum.add(&term);
            }
        }
        Ok(sum)
    };
    let mut total = Sum { lo: 0.0, hi: 0.0 };
    let mut live = BinaryHeap::new();
    for (k, edge) in section.edges.iter().enumerate() {
        let cp = edge.curve.control_points();
        let next = &section.edges[(k + 1) % section.edges.len()];
        // Close any admitted sub-confusion gaps by their straight chords.
        total.add(&chord(
            local(&cp[cp.len() - 1]),
            local(&next.curve.control_points()[0]),
        )?);
        if edge.curve.degree() == 1 {
            for pair in cp.windows(2) {
                total.add(&chord(local(&pair[0]), local(&pair[1]))?);
            }
            continue;
        }
        // Equal pole weights give a polynomial curve: its weight hull is
        // exact and halving cannot narrow its term.
        let varies = cp.iter().any(|w| w.weight != cp[0].weight);
        let knots = edge.curve.knots();
        let grid = cp.iter().map(|w| vec![local(w)]).collect();
        for piece in bounded::pieces(knots, grid, &bounded::breaks(knots, knots)) {
            let t = term(&piece)?;
            total.add(&t);
            if varies {
                live.push(Live {
                    piece,
                    depth: 0,
                    term: t,
                });
            }
        }
    }
    let mut splits = 0;
    loop {
        if total.lo > floor {
            return Ok((Some(true), splits));
        }
        if total.hi < -floor {
            return Ok((Some(false), splits));
        }
        // The integrand is parameterization invariant, so the exact
        // halves of a piece sum to its exact term. Halving narrows the
        // weight hull, which is what leaves a thin rational sector
        // unresolved. Halve the widest term first. A half at MAX_DEPTH
        // stays in the sum but is never halved again, and MAX_SPLITS
        // bounds the work overall, so M halvings cost O(M log M).
        if splits == MAX_SPLITS {
            return Ok((None, splits));
        }
        let Some(widest) = live.pop() else {
            return Ok((None, splits));
        };
        splits += 1;
        total.remove(&widest.term);
        let (low, high) = bounded::halved(&widest.piece);
        for piece in [low, high] {
            let t = term(&piece)?;
            total.add(&t);
            if widest.depth + 1 < MAX_DEPTH {
                live.push(Live {
                    piece,
                    depth: widest.depth + 1,
                    term: t,
                });
            }
        }
    }
}

/// Halvings of one rational piece while resolving the profile's signed
/// area: at most `2^MAX_DEPTH` subpieces per Bezier piece.
const MAX_DEPTH: u32 = 10;

/// Halvings over the whole profile while resolving its signed area.
const MAX_SPLITS: usize = 512;

fn require_separation(
    section: &Section,
    plane: Plane,
    scale: f64,
    tol: Tolerances,
) -> OgeomResult<()> {
    let start = |e: &SectionEdge| e.curve.control_points()[0].point();
    let resolved =
        |d: Vector| plane.normal().vector().cross(d).magnitude() * scale > tol.confusion();
    for (i, edge) in section.edges.iter().enumerate() {
        let cp = edge.curve.control_points();
        // Adjacent vertices bound edge length by its projected chord. Also
        // check non-neighbours and the actual end before any joint gap.
        if section.edges.len() > 1 && !resolved(cp[cp.len() - 1].point() - start(edge))
            || section.edges[..i]
                .iter()
                .any(|other| !resolved(start(other) - start(edge)))
        {
            ogeom_bail!(Construction, "the swept profile collapses within confusion");
        }
        // A vertex may approach the interior of a nonincident segment
        // more closely than either endpoint. Curved walls are separated
        // by the patch-hull proof in clear::meeting.
        if cp.len() == 2 {
            let a = start(edge);
            let d = cp[1].point() - a;
            for (j, other) in section.edges.iter().enumerate() {
                if j == i || j == (i + 1) % section.edges.len() {
                    continue;
                }
                let v = start(other) - a;
                let t = v.dot(d) / d.square_magnitude();
                if (0.0..=1.0).contains(&t) && !resolved(v - d * t) {
                    ogeom_bail!(
                        Construction,
                        "a swept vertex approaches another edge within confusion"
                    );
                }
            }
        }
    }
    Ok(())
}

fn roundoff(points: impl Iterator<Item = Point>, tol: Tolerances) -> OgeomResult<f64> {
    let mut size = 0.0_f64;
    for p in points {
        let length = (p - Point::ORIGIN).magnitude();
        if !length.is_finite() {
            ogeom_bail!(Construction, "a two-rail control point is not finite");
        }
        size = size.max(length);
    }
    // Allow 64 ulps of coordinate scale for dehomogenizing, forming and
    // normalizing two cross products and projecting. Never widen confusion.
    let round = 64.0 * f64::EPSILON * size;
    if round > tol.confusion() {
        ogeom_bail!(
            Construction,
            "two-rail coordinates lose modelling precision"
        );
    }
    Ok(round)
}

// Normalization and reversal each round a subtraction and a scaling.
// Use four unit-domain ulps for knots and four relative epsilons for
// weights (two divisions and rounding of proportional inputs).
const PACE_ROUND: f64 = 4.0 * f64::EPSILON;

/// The rails on one knot vector, and a bound on how far each lies from
/// its exact input as a curve: read, then paired.
fn paired_rails(
    model: &Model,
    a: &Shape,
    b: &Shape,
    tol: Tolerances,
) -> OgeomResult<([BSplineCurve; 2], [f64; 2])> {
    let rail = |shape| -> OgeomResult<(BSplineCurve, f64)> {
        let read = read_section(model, shape, "rail", tol)?;
        if read.closed || read.edges.len() != 1 {
            ogeom_bail!(Construction, "a solid's rail must be one open edge");
        }
        let Some(source) = &read.edges[0].source else {
            ogeom_bail!(Construction, "a rail edge lacks its source");
        };
        let read = input::read(model, source, tol)?;
        require_clamped(&read.curve)?;
        let off = input::deviation(&read);
        Ok((read.curve, off))
    };
    let ((first, off_a), (second, off_b)) = (rail(a)?, rail(b)?);
    // Each rail, as read, lies within `off` of its exact input at every
    // parameter: the walls carry that as a moved rail.
    let read = [off_a, off_b];
    if !read.iter().all(|&g| certify::is_within(g, tol)) {
        ogeom_bail!(
            Construction,
            "a rail loses its exact input to rounding past confusion"
        );
    }
    let pair = [first, second];
    if pair[0].knots() == pair[1].knots() {
        return Ok((pair, read));
    }
    // Never collapse a short span on either rail. Only corresponding
    // knots on different rails can differ by reparameterization noise.
    for c in &pair {
        if c.knots()
            .knots()
            .windows(2)
            .any(|w| w[0] < w[1] && w[1] - w[0] <= KNOT_SAME)
        {
            ogeom_bail!(
                Construction,
                "two distinct rail knots are too close to match"
            );
        }
    }
    let mut knots: Vec<_> = pair
        .iter()
        .flat_map(|c| c.knots().knots())
        .copied()
        .collect();
    knots.sort_unstable_by(f64::total_cmp);
    if knots
        .windows(2)
        .any(|w| w[1] - w[0] > PACE_ROUND && w[1] - w[0] <= KNOT_SAME)
    {
        ogeom_bail!(
            Construction,
            "two distinct rail knots are too close to match"
        );
    }
    let paired: [BSplineCurve; 2] = matched_knots(&pair, "rails", tol)?
        .into_iter()
        .map(|(curve, _)| curve)
        .collect::<Vec<_>>()
        .try_into()
        .map_err(|_| ogeom_err!(Construction, "the two rails could not be paired"))?;
    // The walls measure every section from the first rail points, so
    // pairing must keep them as they are.
    let moved = [0, 1].map(|i| (bounded::gap(&pair[i], &paired[i]) + read[i]).next_up());
    let kept = (0..2).all(|i| pair[i].control_points()[0] == paired[i].control_points()[0]);
    if !kept || !moved.iter().all(|&g| certify::is_within(g, tol)) {
        ogeom_bail!(
            Construction,
            "matching the rails' knots moves a rail past confusion"
        );
    }
    Ok((paired, moved))
}

struct Row {
    origin: Point,
    x: Vector,
}

/// Equal weights make each chord a convex combination of control chords.
/// Strictly ordered heights stay strictly ordered under positive rational
/// B-spline blending (knot insertion preserves order, then each Bezier span
/// has increasing heights). Distinct sections therefore cannot meet.
fn rail_rows(
    a: &BSplineCurve,
    b: &BSplineCurve,
    fit: &ProfilePlane,
    start_round: f64,
    tol: Tolerances,
) -> OgeomResult<(Vec<Row>, f64)> {
    let (ac, bc) = (a.control_points(), b.control_points());
    let round = roundoff(ac.iter().chain(bc).map(|w| w.point()), tol)?;
    // The starts were placed at the scale of the profile and rail starts;
    // a chord's rise carries that rounding as well as its own.
    let joint_round = start_round.max(round);
    let n = fit.plane.normal().vector();
    let mut rows = Vec::with_capacity(ac.len());
    for (p, q) in ac.iter().zip(bc) {
        if (p.weight - q.weight).abs() > PACE_ROUND * p.weight.max(q.weight) {
            ogeom_bail!(Construction, "the two rails need equal spline weights");
        }
        // A pre-filter only: `certify` reads the rails again in bounded
        // arithmetic. Between homogeneous points of one weight a short
        // chord far out loses nothing to dehomogenizing first.
        let chord = if p.weight == q.weight {
            (q.scaled - p.scaled) / p.weight
        } else {
            q.point() - p.point()
        };
        let rise = chord.dot(n);
        // A pre-filter naming the failure: `certify` bounds the rise.
        if rise.abs() > joint_round + fit.ambiguity(chord, false) {
            ogeom_bail!(
                Construction,
                "the rail chord leaves the parallel section plane"
            );
        }
        let x = chord - n * rise;
        rows.push(Row {
            origin: p.point(),
            x,
        });
    }
    // A row's height is read against the stored normal, but any plane the
    // exact poles lie in may set it. Their difference must stay
    // within confusion for every row and every control step.
    let rise_slack = |d: Vector| -> OgeomResult<f64> {
        let slack = joint_round + fit.ambiguity(d, false);
        if slack.is_nan() || slack > tol.confusion() {
            ogeom_bail!(Construction, "{UNDERDETERMINED}");
        }
        Ok(slack)
    };
    for row in &rows[1..] {
        rise_slack(row.origin - rows[0].origin)?;
    }
    let span = rows[rows.len() - 1].origin - rows[0].origin;
    let sign = span.dot(n).signum();
    // Require resolvable advance per control interval, including at the
    // caps, under every such normal.
    for pair in rows.windows(2) {
        let step = pair[1].origin - pair[0].origin;
        if step.dot(n) * sign <= tol.confusion() + rise_slack(step)? {
            ogeom_bail!(Construction, "the rail heights do not advance strictly");
        }
    }
    // A separating direction for all active control chords bounds the
    // whole span away from zero width by at least a confusion.
    let degree = a.degree();
    let knots = a.knots().knots();
    let mut width = f64::INFINITY;
    for (i, span) in rows.windows(degree + 1).enumerate() {
        if knots[i + degree] == knots[i + degree + 1] {
            continue;
        }
        // Bisect directions, not lengths: even a much longer last chord
        // must not push the axis past perpendicular to the first one.
        let (u, v) = (span[0].x, span[degree].x);
        if u.magnitude().min(v.magnitude()) <= tol.confusion() {
            ogeom_bail!(
                Construction,
                "the rails are not proved to keep positive width"
            );
        }
        let axis = u / u.magnitude() + v / v.magnitude();
        let length = axis.magnitude();
        if length <= tol.angular() {
            ogeom_bail!(
                Construction,
                "the rails are not proved to keep positive width"
            );
        }
        let unit = axis / length;
        for row in span {
            width = width.min(row.x.dot(unit));
        }
        if width <= tol.confusion() {
            ogeom_bail!(
                Construction,
                "the rails are not proved to keep positive width"
            );
        }
    }
    let min_scale = width / rows[0].x.magnitude();
    Ok((rows, min_scale))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, reason = "test code")]

    use super::*;

    const T: Tolerances = Tolerances::millimetres();

    /// A lens of two quarter circles of radius `radius` about the origin,
    /// clockwise about z, each arc a quadratic with middle weight `middle`.
    fn lens(radius: f64, middle: f64) -> Section {
        let c = radius * core::f64::consts::FRAC_1_SQRT_2;
        let arc = |from: f64, apex: f64| {
            let poles = [(from, 0.0, 1.0), (0.0, apex, middle), (-from, 0.0, 1.0)]
                .map(|(x, y, w)| Weighted::new(Point::new(x, y, 0.0), w, T).unwrap());
            SectionEdge {
                edge: None,
                curve: BSplineCurve::rational(
                    KnotVector::clamped_uniform(2, 3).unwrap(),
                    poles.to_vec(),
                )
                .unwrap(),
                paced: true,
                source: None,
            }
        };
        Section {
            edges: vec![arc(-c, c), arc(c, -c)],
            closed: true,
        }
    }

    fn line(a: Point, b: Point) -> BSplineCurve {
        let poles = [a, b].map(|p| Weighted::new(p, 1.0, T).unwrap());
        BSplineCurve::rational(KnotVector::clamped_uniform(1, 2).unwrap(), poles.to_vec()).unwrap()
    }

    /// Bounds for poles read as stored: half an ulp of each coordinate.
    fn as_stored(section: &Section) -> Vec<Input> {
        let half = |v: f64| (v.abs() * UNIT).next_up() + f64::from_bits(1);
        section
            .edges
            .iter()
            .map(|e| Input {
                poles: e
                    .curve
                    .control_points()
                    .iter()
                    .map(|w| {
                        let s = w.scaled.to_array();
                        [half(s[0]), half(s[1]), half(s[2]), 0.0]
                    })
                    .collect(),
                knot_gap: 0.0,
            })
            .collect()
    }

    #[test]
    fn a_small_lens_between_far_rails_resolves_without_halving() {
        let section = lens(1e-3, core::f64::consts::FRAC_1_SQRT_2);
        let poles = exact_poles(&section, &as_stored(&section));
        let fit = profile_plane(&poles, T).unwrap();
        let [a, b] = [-1e5, 1e5].map(|x| {
            let p = Point::new(x, 0.0, 0.0);
            line(p, p + Vector::Z)
        });
        let starts = [&a, &b].map(|c| c.control_points()[0].point());
        let round = place_starts(&poles, &fit, starts, T).unwrap();
        let (_, scale) = rail_rows(&a, &b, &fit, round, T).unwrap();
        let (normal, splits) = oriented_normal(&section, fit.plane.normal(), scale, T).unwrap();
        // Measured from the lens's first pole, each arc has one nonzero pole
        // pair, its sign the clockwise turn's, which the weight hull cannot
        // change. No piece needs halving.
        assert_eq!(splits, 0);
        assert!(normal.vector().dot(Vector::Z) < 0.0);
    }

    #[test]
    fn a_bounded_dot_covers_the_rounding_of_its_subtraction() {
        use num_rational::BigRational;
        let exact = |x: f64| BigRational::from_float(x).unwrap_or_default();
        // A fixed linear congruential stream of fractions in [-1, 1).
        let mut state = 0x9e37_79b9_7f4a_7c15_u64;
        let mut next = || {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            #[allow(clippy::cast_precision_loss)]
            let unit = (state >> 11) as f64 / (1u64 << 53) as f64;
            2.0 * unit - 1.0
        };
        let check = |a: Point, b: Point, n: Vector| {
            let got = bounded_dot(a, b, n);
            let truth = (0..3)
                .map(|i| (exact(a.to_array()[i]) - exact(b.to_array()[i])) * exact(n.to_array()[i]))
                .fold(exact(0.0), |s, x| s + x);
            let error = exact(got.v) - truth;
            let bound = exact(got.bound());
            assert!(
                -bound.clone() <= error && error <= bound,
                "{a:?} {b:?} {n:?}"
            );
        };
        // Both differences round by nearly half an ulp of 2^22, adding
        // along `n`, while the products cancel to 1/7: their own rounding
        // falls short of the subtractions'.
        check(
            Point::new(4_194_308., 4_194_307., 0.),
            Point::new(4.656_608_432_185_294e-10, -4.656_608_432_185_294e-10, 0.),
            Vector::new(1. / 7., -1. / 7., 0.),
        );
        let mut rounded = false;
        for _ in 0..2000 {
            // Far poles against near rail starts: the difference rounds.
            let a = Point::new(5e6 * next(), 5e6 * next(), 5e6 * next());
            let b = Point::new(next(), next(), next());
            let n = Vector::new(next(), next(), next());
            check(a, b, n);
            rounded |= (0..3).any(|i| {
                let d = a.to_array()[i] - b.to_array()[i];
                exact(d) != exact(a.to_array()[i]) - exact(b.to_array()[i])
            });
        }
        assert!(rounded, "no subtraction rounded");
    }

    #[test]
    fn a_pole_bound_covers_every_real_pole_its_coordinates_admit() {
        use num_rational::BigRational;
        let exact = |x: f64| BigRational::from_float(x).unwrap();
        let c = 4_194_304.5;
        // Weights at which `scaled * (1 / w)` lands an ulp from `c` either
        // way, and a weight carried with a bound of its own.
        let poles = [
            (Point::new(0.0, 0.0, c), 1.300_000_009_000_006_8, 0.0),
            (Point::new(1.0, 0.0, c), 3.100_000_022_000_031, 0.0),
            (Point::new(0.5, 0.05, c), 1.0, 0.0),
            (Point::new(-7.3e5, 2.1e-3, 1.0 / 3.0), 0.003_7, 2e-18),
        ];
        let control = poles
            .iter()
            .map(|&(p, w, _)| Weighted::new(p, w, T).unwrap())
            .collect::<Vec<_>>();
        let curve =
            BSplineCurve::rational(KnotVector::clamped_uniform(1, 4).unwrap(), control).unwrap();
        let section = Section {
            edges: vec![SectionEdge {
                edge: None,
                curve,
                paced: true,
                source: None,
            }],
            closed: false,
        };
        let mut inputs = as_stored(&section);
        for (e, &(_, _, de)) in inputs[0].poles.iter_mut().zip(&poles) {
            e[3] = de;
        }
        let read = exact_poles(&section, &inputs);
        let cp = section.edges[0].curve.control_points();
        let mut old_misses = false;
        for ((w, e), (point, bound)) in cp.iter().zip(&inputs[0].poles).zip(&read) {
            let s = w.scaled.to_array();
            let (p, old) = (point.to_array(), w.point().to_array());
            for k in 0..3 {
                // The quotient is monotone in its numerator and in its
                // weight, so its extremes over the admissible box lie at
                // the box's corners.
                for (ds, dw) in [(-1., -1.), (-1., 1.), (1., -1.), (1., 1.)] {
                    let real =
                        (exact(s[k]) + exact(ds * e[k])) / (exact(w.weight) + exact(dw * e[3]));
                    let off = exact(p[k]) - real.clone();
                    let b = exact(bound[k]);
                    assert!(-b.clone() <= off && off <= b, "{w:?} coordinate {k}");
                    // The old credit: half an ulp of the point as read.
                    let half = exact((old[k].abs() * UNIT).next_up() + f64::from_bits(1));
                    let miss = exact(old[k]) - real;
                    old_misses |= miss > half.clone() || miss < -half;
                }
            }
        }
        assert!(
            old_misses,
            "half an ulp of `w.point()` covered every real pole"
        );
    }

    #[test]
    fn polynomial_pieces_are_never_halved() {
        // Two parabolic segments, 2R²/3 in all, far below a unit floor.
        let (sign, splits) = area_sign(&lens(1e-3, 1.0), Direction::Z, 1.0).unwrap();
        assert_eq!((sign, splits), (None, 0));
    }

    #[test]
    fn halving_stops_at_the_global_cap() {
        // Each of the two rational pieces could be halved 2^MAX_DEPTH - 1
        // times, over 2000 in all, before reaching its depth.
        let section = lens(1e-3, core::f64::consts::FRAC_1_SQRT_2);
        let (sign, splits) = area_sign(&section, Direction::Z, 1.0).unwrap();
        assert_eq!((sign, splits), (None, MAX_SPLITS));
    }
}
