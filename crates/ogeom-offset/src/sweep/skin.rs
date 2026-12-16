//! The skin: a surface fitted through rows of section samples, and what is built on it.

use super::*;

/// What a skin is fitted to: its rows of samples, and the geometry they
/// sample where the builder knows it.
pub(super) struct Skin<'a> {
    /// `rows[j][i]` runs along row `j`: once round a section without the
    /// closing point where `round`, across an open strip otherwise.
    pub(super) rows: Vec<Vec<Point>>,
    /// Whether each row runs once round, its end its start.
    pub(super) round: bool,
    /// Whether bare rows sit across the skin by chord length (sections a
    /// caller spaced) rather than centripetally.
    pub(super) by_spacing: bool,
    /// The geometry the rows sample, if known: `point(u, v)` with `u` along
    /// the rows over the sampling's `u` range (once round where `round`, its
    /// end the start again) and `v` across them, and where the fit starts
    /// sampling it.
    pub(super) traced: Option<Traced<'a>>,
    /// The section's exact form carried along the skin, where every row is
    /// that form moved: the fit is then made in its control points.
    pub(super) carried: Option<Carried<'a>>,
}

/// A section in exact rational form carried along a skin: every row is the
/// section's curve with its control points moved, its knots and weights
/// kept. Each control point's path across the skin is fitted, and the
/// surface spoken through those paths with the section's knots and weights
/// along the rows. A similarity carries a rational curve to the curve of its
/// moved control points, and the rows' basis functions are positive and sum
/// to one, so the surface stands off the carried section by at most the
/// widest miss of any path; the paths keep their end points, so the end
/// rows are the given sections exactly.
pub(super) struct Carried<'a> {
    /// The first row: the section's exact form.
    pub(super) curve: ogeom_geom::BSplineCurve,
    /// Control point `i` of the row at `v` across the skin.
    pub(super) control: Box<dyn Fn(usize, f64) -> OgeomResult<Point> + 'a>,
    /// Where the fit starts sampling the paths across the skin, the first
    /// and the last its ends.
    pub(super) vs: Vec<f64>,
    /// Whether the section closes on its first control point, which its
    /// last then repeats.
    pub(super) closed: bool,
}

impl Carried<'_> {
    /// The skin's surface through the fitted paths, with the widest miss of
    /// any path between the samples as well as at them.
    fn fit(
        &self,
        tolerance: f64,
        tol: Tolerances,
    ) -> OgeomResult<ogeom_geom::fit::Fitted<ogeom_geom::BSplineSurface>> {
        let control = self.curve.control_points();
        let n = control.len();
        let mut paths: Vec<ogeom_geom::BSplineCurve> = Vec::with_capacity(n);
        let mut error = 0.0_f64;
        for i in 0..n {
            if self.closed && i + 1 == n {
                paths.push(paths[0].clone());
                continue;
            }
            let fitted = ogeom_geom::fit::fit_curve_sampled(
                |v| (self.control)(i, v),
                &self.vs,
                false,
                3,
                tolerance,
                tol,
            )?;
            error = error.max(fitted.error);
            paths.push(fitted.curve);
        }
        let paths = crate::sheet::made_compatible(&paths, tol)?;
        let (v0, v1) = (self.vs[0], self.vs[self.vs.len() - 1]);
        let mut net = Vec::with_capacity(n * paths[0].control_points().len());
        for (i, path) in paths.iter().enumerate() {
            let points: Vec<Point> = path.control_points().iter().map(|w| w.point()).collect();
            let last = points.len() - 1;
            // The ends pinned to the given rows, each move stated in the
            // error: moving one control point moves the path by no more.
            let i = if self.closed && i + 1 == n { 0 } else { i };
            let ends = ((self.control)(i, v0)?, (self.control)(i, v1)?);
            error = error
                .max(points[0].distance(ends.0))
                .max(points[last].distance(ends.1));
            let weight = control[i].weight;
            for (j, p) in points.iter().enumerate() {
                let p = match j {
                    0 => ends.0,
                    j if j == last => ends.1,
                    _ => *p,
                };
                net.push(ogeom_math::Weighted::new(p, weight, tol)?);
            }
        }
        let grid = ogeom_math::ControlGrid::new(net, n, paths[0].control_points().len())?;
        let surface = ogeom_geom::BSplineSurface::rational(
            self.curve.knots().clone(),
            paths[0].knots().clone(),
            grid,
        )?;
        Ok(ogeom_geom::fit::Fitted {
            curve: surface,
            error,
            met: error <= tolerance,
        })
    }
}

/// The geometry a skin traces and where its fit starts sampling it.
pub(super) struct Traced<'a> {
    pub(super) point: Box<dyn Fn(f64, f64) -> OgeomResult<Point> + 'a>,
    pub(super) sampling: ogeom_geom::fit::Sampling,
}

/// One section a skin passes through: a closed loop read by arc length,
/// or the point a skin narrows to.
#[derive(Clone)]
pub(super) enum Section {
    Loop(ArcLoop),
    Point(Point),
    /// A loop moved halfway toward a point, every point of it.
    Halfway(ArcLoop, Point),
}

impl Section {
    /// The point a fraction `f` of the way round.
    pub(super) fn at(&self, f: f64) -> Point {
        match self {
            Self::Loop(arc) => arc.at(f),
            Self::Point(p) => *p,
            Self::Halfway(arc, to) => {
                Point::from_vector((arc.at(f).to_vector() + to.to_vector()) * 0.5)
            }
        }
    }
}

/// The samples a skin's sections take round: an even fraction apart, from
/// each section's own start.
pub(super) const AROUND_SECTION: usize = 48;

/// `n + 1` even fractions of one, from naught to one.
pub(super) fn fractions(n: usize) -> Vec<f64> {
    (0..=n)
        .map(|i| {
            #[allow(clippy::cast_precision_loss, reason = "a small count")]
            let f = i as f64 / n as f64;
            f
        })
        .collect()
}

impl<'a> Skin<'a> {
    /// A skin over bare rows, each once round: fitted through them,
    /// measured at them.
    fn rows(rows: Vec<Vec<Point>>) -> Self {
        Self {
            rows,
            round: true,
            by_spacing: false,
            traced: None,
            carried: None,
        }
    }

    /// A skin whose every column is a function of its parameter along the
    /// rows: `column(u)` is the column of points at `u`, one per row,
    /// sampled at `us` to start with and checked and refined between them.
    /// Across the rows the samples are all there is of the skin: the rows
    /// sit there at the parameters [`ogeom_geom::fit::grid_parameters`]
    /// gives them, by chord length where `by_spacing`, centripetally
    /// otherwise. Where `round`, the last of `us` is the first again; where
    /// `closed_v`, the rows loop and the first row closes it.
    pub(super) fn columns(
        column: impl Fn(f64) -> OgeomResult<Vec<Point>> + 'a,
        us: Vec<f64>,
        round: bool,
        by_spacing: bool,
        closed_v: bool,
    ) -> OgeomResult<Self> {
        let sampled: Vec<Vec<Point>> = us[..us.len() - usize::from(round)]
            .iter()
            .map(|u| column(*u))
            .collect::<OgeomResult<_>>()?;
        let count = sampled[0].len();
        let rows: Vec<Vec<Point>> = (0..count)
            .map(|j| sampled.iter().map(|c| c[j]).collect())
            .collect();
        let mut grid: Vec<Vec<Point>> = rows
            .iter()
            .map(|r| {
                let mut r = r.clone();
                if round {
                    r.push(r[0]);
                }
                r
            })
            .collect();
        if closed_v {
            grid.push(grid[0].clone());
        }
        let bare = Self {
            rows: rows.clone(),
            round,
            by_spacing,
            traced: None,
            carried: None,
        };
        let (_, vs) = ogeom_geom::fit::grid_parameters(&grid, (false, by_spacing))?;
        if vs.windows(2).any(|w| w[1] <= w[0]) {
            // Rows that coincide have no order across the skin; the bare
            // rows decide what the fit makes of them.
            return Ok(bare);
        }
        let row_vs = vs.clone();
        let (u0, u1) = (us[0], us[us.len() - 1]);
        let held: std::cell::RefCell<ogeom_core::FastMap<u64, Vec<Point>>> =
            std::cell::RefCell::default();
        let point = move |u: f64, v: f64| -> OgeomResult<Point> {
            let Some(j) = row_vs.iter().position(|w| w.to_bits() == v.to_bits()) else {
                ogeom_bail!(Construction, "a skin is known across only at its rows");
            };
            // The end of the way round is its start, to the bit, so the
            // seam closes exactly.
            let u = if round && u >= u1 { u0 } else { u };
            if let Some(c) = held.borrow().get(&u.to_bits()) {
                return Ok(c[j % count]);
            }
            let c = column(u)?;
            if c.len() != count {
                ogeom_bail!(Construction, "a skin's column changed its length");
            }
            let p = c[j % count];
            held.borrow_mut().insert(u.to_bits(), c);
            Ok(p)
        };
        Ok(Self {
            traced: Some(Traced {
                point: Box::new(point),
                sampling: ogeom_geom::fit::Sampling {
                    us,
                    vs,
                    between: (true, false),
                    closed_v,
                    most: 512,
                },
            }),
            ..bare
        })
    }

    /// A skin known everywhere: `point(u, s)` with `u` along the rows and
    /// `s` a station index across them, a whole number at a station and a
    /// fraction between two. It is sampled at `us` and at every station
    /// from `stations.0` to `stations.1` to start with, and checked and
    /// refined between them both ways. Across, the skin's parameter runs
    /// from naught to one over the stations, evenly. Where `round`, the
    /// last of `us` is the first again.
    pub(super) fn swept(
        point: impl Fn(f64, f64) -> OgeomResult<Point> + 'a,
        us: Vec<f64>,
        stations: (usize, usize),
        round: bool,
    ) -> OgeomResult<Self> {
        let (u0, u1) = (us[0], us[us.len() - 1]);
        #[allow(clippy::cast_precision_loss, reason = "station counts")]
        let (first, steps) = (stations.0 as f64, (stations.1 - stations.0) as f64);
        if steps < 1.0 {
            ogeom_bail!(Construction, "a swept skin needs two stations");
        }
        let vs: Vec<f64> = (stations.0..=stations.1)
            .map(|i| {
                #[allow(clippy::cast_precision_loss, reason = "station counts")]
                let step = (i - stations.0) as f64;
                step / steps
            })
            .collect();
        // The end of the way round is its start, to the bit, so the seam
        // closes exactly; a station is its whole index, to the bit.
        let point = move |u: f64, v: f64| -> OgeomResult<Point> {
            let s = first + v * steps;
            let whole = s.round();
            let s = if (s - whole).abs() <= 1e-9 { whole } else { s };
            point(if round && u >= u1 { u0 } else { u }, s)
        };
        let rows: Vec<Vec<Point>> = vs
            .iter()
            .map(|v| {
                us[..us.len() - usize::from(round)]
                    .iter()
                    .map(|u| point(*u, *v))
                    .collect::<OgeomResult<Vec<Point>>>()
            })
            .collect::<OgeomResult<_>>()?;
        Ok(Self {
            rows,
            round,
            by_spacing: false,
            traced: Some(Traced {
                point: Box::new(point),
                sampling: ogeom_geom::fit::Sampling {
                    us,
                    vs,
                    between: (true, true),
                    closed_v: false,
                    most: 512,
                },
            }),
            carried: None,
        })
    }

    /// A skin through `sections`, each sampled at [`AROUND_SECTION`] even
    /// fractions of its length to start with (see [`Self::columns`]).
    pub(super) fn sections(sections: Vec<Section>, closed: bool) -> OgeomResult<Self> {
        Self::columns(
            move |u| Ok(sections.iter().map(|s| s.at(u)).collect()),
            fractions(AROUND_SECTION),
            true,
            false,
            closed,
        )
    }

    /// The parameter across the skin each row sits at in its fitted
    /// surface (open across).
    pub(super) fn row_parameters(&self) -> OgeomResult<Vec<f64>> {
        if let Some(traced) = &self.traced {
            return Ok(traced.sampling.vs.clone());
        }
        let grid: Vec<Vec<Point>> = self
            .rows
            .iter()
            .map(|row| {
                let mut r = row.clone();
                if self.round {
                    r.push(row[0]);
                }
                r
            })
            .collect();
        Ok(ogeom_geom::fit::grid_parameters(&grid, (false, self.by_spacing))?.1)
    }

    /// The skin's fitted surface: where `round`, closed the way round (each
    /// row's end its start, so the row fits' pinned ends make the two
    /// border control columns equal); where `closed_v`, smoothly across the
    /// loop of its rows.
    fn fit(
        &self,
        closed_v: bool,
        tolerance: f64,
        tol: Tolerances,
    ) -> OgeomResult<ogeom_geom::fit::Fitted<ogeom_geom::BSplineSurface>> {
        // A carried section's paths that cannot be fitted alike, or miss,
        // leave the skin fitted as if nothing were carried.
        if let Some(carried) = &self.carried
            && !closed_v
            && let Ok(fitted) = carried.fit(tolerance, tol)
            && fitted.met
        {
            return Ok(fitted);
        }
        match &self.traced {
            None => {
                let mut grid: Vec<Vec<Point>> = self
                    .rows
                    .iter()
                    .map(|row| {
                        let mut r = row.clone();
                        if self.round {
                            r.push(row[0]);
                        }
                        r
                    })
                    .collect();
                if closed_v {
                    grid.push(grid[0].clone());
                    ogeom_geom::fit::fit_surface_grid_closed_v(&grid, 3, tolerance, tol)
                } else if self.by_spacing {
                    ogeom_geom::fit::fit_surface_grid_sections(&grid, 3, tolerance, tol)
                } else {
                    ogeom_geom::fit::fit_surface_grid(&grid, 3, tolerance, tol)
                }
            }
            Some(traced) => {
                let mut sampling = traced.sampling.clone();
                sampling.closed_v = closed_v;
                // The sampled fit states the error it reads densely along
                // the skin's rows; a skin that strays over the tolerance
                // all the same is refitted to a tighter target.
                const TIGHTER: usize = 3;
                let mut target = tolerance;
                let mut best: Option<ogeom_geom::fit::Fitted<ogeom_geom::BSplineSurface>> = None;
                for round in 0..=TIGHTER {
                    let fit = ogeom_geom::fit::fit_surface_sampled(
                        |u, v| (traced.point)(u, v),
                        &sampling,
                        3,
                        target,
                        tol,
                    );
                    // A tighter fit that cannot be made leaves the best so
                    // far standing, its error stated as read.
                    let mut fitted = match fit {
                        Ok(fitted) => fitted,
                        Err(e) if round == 0 => return Err(e),
                        Err(_) => break,
                    };
                    fitted.met = fitted.error <= tolerance;
                    let strays = !fitted.met;
                    let error = fitted.error;
                    if best.as_ref().is_none_or(|b| error < b.error) {
                        best = Some(fitted);
                    }
                    if !strays {
                        break;
                    }
                    target *= 0.9 * tolerance / error;
                }
                best.ok_or_else(|| {
                    ogeom_core::ogeom_err!(Construction, "the skin could not be fitted")
                })
            }
        }
    }
}

/// A closed polyline read by arc length.
#[derive(Clone)]
pub(super) struct ArcLoop {
    pub(super) dense: Vec<Point>,
    /// The length run to each point of `dense`.
    pub(super) lengths: Vec<f64>,
    /// The length round, the closing chord included.
    pub(super) total: f64,
}

impl ArcLoop {
    pub(super) fn new(dense: Vec<Point>) -> Self {
        let mut lengths = Vec::with_capacity(dense.len());
        lengths.push(0.0);
        for w in dense.windows(2) {
            let last = lengths[lengths.len() - 1];
            lengths.push(last + w[0].distance(w[1]));
        }
        let total = lengths[lengths.len() - 1] + dense[dense.len() - 1].distance(dense[0]);
        Self {
            dense,
            lengths,
            total,
        }
    }

    /// The point a fraction `f` of the length round from the first point;
    /// a whole turn is the first point again.
    pub(super) fn at(&self, f: f64) -> Point {
        let f = if (0.0..1.0).contains(&f) { f } else { 0.0 };
        let target = self.total * f;
        let n = self.dense.len();
        let cursor = self.lengths[1..]
            .partition_point(|l| *l < target)
            .min(n - 1);
        let (a, b) = (self.dense[cursor], self.dense[(cursor + 1) % n]);
        let la = self.lengths[cursor];
        let lb = if cursor + 1 < n {
            self.lengths[cursor + 1]
        } else {
            self.total
        };
        let t = if lb > la {
            (target - la) / (lb - la)
        } else {
            0.0
        };
        a + (b - a) * t.clamp(0.0, 1.0)
    }

    /// The loop's vector area: normal to a flat loop, as long as the area
    /// it encloses, and pointing the way it winds round by the right hand.
    fn winding(&self) -> Vector {
        let o = self.dense[0];
        let mut sum = Vector::new(0.0, 0.0, 0.0);
        for w in self.dense[1..].windows(2) {
            sum += (w[0] - o).cross(w[1] - o);
        }
        sum * 0.5
    }

    /// The same loop walked the other way round, from the point of it that
    /// rows up best with `with`: the least sum of squared distances between
    /// the two loops' points at even fractions of the way round.
    fn reversed_against(&self, with: &Self) -> Self {
        let mut back = self.dense.clone();
        back[1..].reverse();
        let marks = fractions(AROUND_SECTION);
        let theirs: Vec<Point> = marks.iter().map(|&f| with.at(f)).collect();
        let starts = back.len();
        let step = (starts / (4 * AROUND_SECTION)).max(1);
        let mut best = (f64::INFINITY, 0);
        for start in (0..starts).step_by(step) {
            let mut turned = back.clone();
            turned.rotate_left(start);
            let turned = Self::new(turned);
            let cost: f64 = marks
                .iter()
                .zip(&theirs)
                .map(|(&f, p)| {
                    let d = turned.at(f) - *p;
                    d.dot(d)
                })
                .sum();
            if cost < best.0 {
                best = (cost, start);
            }
        }
        back.rotate_left(best.1);
        Self::new(back)
    }
}

/// Each section after the first turned to wind round the way the one
/// before it does, where it winds the other way.
///
/// The skin joins the sections' points at equal fractions of the way
/// round, so two sections wound opposite ways (two sketches drawn facing
/// each other) join each point to one across the loop: the wall passes
/// through itself and the solid has no inside. Such a section is walked
/// backwards instead, from its point that rows up best with the section
/// before it. Sections standing at right angles to each other have no
/// way round in common and are left as they are.
pub(super) fn wound_alike(loops: &mut [Section]) {
    for i in 1..loops.len() {
        let (before, after) = loops.split_at_mut(i);
        let (Section::Loop(prev), Section::Loop(this)) = (&before[i - 1], &mut after[0]) else {
            continue;
        };
        let (a, b) = (prev.winding(), this.winding());
        if a.dot(b) < -1e-6 * a.magnitude() * b.magnitude() {
            *this = this.reversed_against(prev);
        }
    }
}

/// A skinned wall and the pieces a caller needs to close it: the rings at
/// both ends, their exact border curves off the control net, and the chart's
/// `u` window the ring pcurves span.
pub(super) struct SkinnedWall {
    pub(super) face: Shape,
    pub(super) ring0: Shape,
    pub(super) ring1: Shape,
    curve0: ogeom_geom::Curve,
    curve1: ogeom_geom::Curve,
    u_dom: (f64, f64),
}

/// The wall of a skin over a grid of section samples, closed the way round.
///
/// The wall is the skin's fitted surface ([`Skin::fit`]), with each row's
/// first sample repeated at its end: the row fits pin their ends, so the two
/// border control columns are *equal* and the seam closes exactly, not
/// within tolerance. The border iso-curves come straight off the control
/// net (the v-borders are the fitted sections, planar whenever the
/// sections are, which is what lets the caps be planes), and every pcurve
/// is an iso line in the fitted chart, same-parameter by construction.
pub(super) fn skinned_wall(
    model: &mut Model,
    skin: &Skin<'_>,
    shared: (Option<&Shape>, Option<&Shape>),
    tolerance: f64,
    tol: Tolerances,
) -> OgeomResult<SkinnedWall> {
    use ogeom_geom::Surface as _;
    let rows = &skin.rows;
    let fitted = skin.fit(false, tolerance, tol)?;
    if !fitted.met {
        ogeom_bail!(
            NotDone,
            "the skin reached {} against a target of {tolerance}",
            fitted.error
        );
    }
    let surface = fitted.curve;
    let (u_knots, v_knots) = (surface.u_knots().clone(), surface.v_knots().clone());
    let (k, l, net) = {
        let grid = surface.grid();
        (grid.u_count(), grid.v_count(), grid.points().to_vec())
    };
    let point_at = |i: usize, j: usize| net[i * l + j];
    let (u_dom, v_dom) = surface.domain();

    // Border curves straight off the net, weights and all: v-borders are
    // the end sections, the u-border is the seam.
    let border_v = |j: usize| -> OgeomResult<ogeom_geom::Curve> {
        let control: Vec<_> = (0..k).map(|i| point_at(i, j)).collect();
        Ok(ogeom_geom::Curve::BSpline(
            ogeom_geom::BSplineCurve::rational(u_knots.clone(), control)?,
        ))
    };
    let seam_curve = {
        let control: Vec<_> = (0..l).map(|j| point_at(0, j)).collect();
        ogeom_geom::Curve::BSpline(ogeom_geom::BSplineCurve::rational(
            v_knots.clone(),
            control,
        )?)
    };

    let surface_geo: SurfaceGeometry = surface.into();
    let surface_id = model.geometry_mut().add_surface(surface_geo.clone());

    // An end ring the neighbouring wall already built is adopted, not
    // refitted (see `adopt_border`).
    let slack = fitted.error + tol.confusion();
    let ring_of = |model: &mut Model,
                   j: usize,
                   given: Option<&Shape>|
     -> OgeomResult<(Shape, ogeom_geom::Curve)> {
        match given {
            Some(edge) => {
                adopt_border(model, edge, &surface_geo, slack, tol)?;
                Ok((edge.clone(), spine_curve_of(model, edge)?.0))
            }
            None => {
                let curve = border_v(j)?;
                Ok((make_edge(model, curve.clone(), u_dom, tol)?.shape, curve))
            }
        }
    };
    let (ring0, curve0) = ring_of(model, 0, shared.0)?;
    let (ring1, curve1) = ring_of(model, l - 1, shared.1)?;
    let anchor0 = ogeom_algo::edge_vertices(model, &ring0)?
        .map(|(a, _)| a)
        .ok_or_else(|| ogeom_core::ogeom_err!(Construction, "a skinned ring has no vertex"))?;
    let anchor1 = ogeom_algo::edge_vertices(model, &ring1)?
        .map(|(a, _)| a)
        .ok_or_else(|| ogeom_core::ogeom_err!(Construction, "a skinned ring has no vertex"))?;
    let seam = make_edge_between(model, seam_curve, v_dom, &anchor0, &anchor1, tol)?.shape;

    // Pcurves: rows for the rings, both columns for the seam.
    let row_line = |v: f64| -> OgeomResult<ogeom_geom::PlanarCurve> {
        Ok(Line2d::over(
            ogeom_math::Axis2::new(Point2::new(0.0, v), ogeom_math::Direction2::X),
            u_dom.0 - 1.0,
            u_dom.1 + 1.0,
        )?
        .into())
    };
    let column_line = |u: f64| -> OgeomResult<ogeom_geom::PlanarCurve> {
        Ok(Line2d::over(
            ogeom_math::Axis2::new(Point2::new(u, 0.0), ogeom_math::Direction2::Y),
            v_dom.0 - 1.0,
            v_dom.1 + 1.0,
        )?
        .into())
    };
    ogeom_algo::attach_pcurve(
        model,
        &ring0,
        row_line(v_dom.0)?,
        surface_id,
        ogeom_topo::Location::identity(),
        u_dom,
    )?;
    ogeom_algo::attach_pcurve(
        model,
        &ring1,
        row_line(v_dom.1)?,
        surface_id,
        ogeom_topo::Location::identity(),
        u_dom,
    )?;
    ogeom_algo::attach_seam(
        model,
        &seam,
        column_line(u_dom.0)?,
        column_line(u_dom.1)?,
        surface_id,
        ogeom_topo::Location::identity(),
        v_dom,
    )?;

    let wall = {
        let wire = ogeom_algo::make_wire(
            model,
            &[
                ring0.clone(),
                seam.clone(),
                ring1.reversed(),
                seam.reversed(),
            ],
            tol,
        )?
        .shape;
        let face =
            ogeom_algo::make_face_on(model, surface_id, std::slice::from_ref(&wire), tol)?.shape;
        // Outward by measurement at the middle of the skin: away from the
        // centre of the section the point lies on. The centre of the whole
        // skin will not do: along a bent spine it lies inside the bend,
        // on the far side of the inner wall.
        let mid_u = f64::midpoint(u_dom.0, u_dom.1);
        let mid_v = f64::midpoint(v_dom.0, v_dom.1);
        let s_mid = surface_geo.point_at(mid_u, mid_v, tol)?;
        let (du, dv) = surface_geo.d1_at(mid_u, mid_v, tol)?;
        if du.cross(dv).dot(s_mid - section_centre(rows, s_mid)) >= 0.0 {
            face
        } else {
            face.reversed()
        }
    };
    Ok(SkinnedWall {
        face: wall,
        ring0,
        ring1,
        curve0,
        curve1,
        u_dom,
    })
}

/// The centre of the section (row) passing nearest `at`: the mean of its
/// points.
fn section_centre(rows: &[Vec<Point>], at: Point) -> Point {
    let nearest = rows.iter().filter(|row| !row.is_empty()).min_by(|a, b| {
        let d = |row: &Vec<Point>| {
            row.iter()
                .map(|p| p.distance(at))
                .fold(f64::INFINITY, f64::min)
        };
        d(a).total_cmp(&d(b))
    });
    let Some(row) = nearest else {
        return at;
    };
    let sum = row
        .iter()
        .fold(Vector::new(0.0, 0.0, 0.0), |acc, p| acc + p.to_vector());
    #[allow(clippy::cast_precision_loss)]
    Point::from_vector(sum / row.len() as f64)
}

/// A strip closed the *long* way: open across its own width, a smooth loop
/// along the sweep: one face of a faceted ring, [`skinned_wall`]'s
/// construction with the chart's roles swapped and the loop made C1 by
/// [`ogeom_geom::fit::fit_surface_grid_closed_v`]. The rails are the two
/// closed border loops; the seam is one station's column, used twice.
pub(super) fn skinned_ring_strip(
    model: &mut Model,
    skin: &Skin<'_>,
    outward_hint: Point,
    shared: [Option<&Shape>; 2],
    tolerance: f64,
    tol: Tolerances,
) -> OgeomResult<(Shape, Shape, Shape)> {
    use ogeom_geom::Surface as _;
    // The loop: first row repeated at the end, as the closed fit demands.
    let fitted = skin.fit(true, tolerance, tol)?;
    if !fitted.met {
        ogeom_bail!(
            NotDone,
            "the ring strip reached {} against a target of {tolerance}",
            fitted.error
        );
    }
    let surface = fitted.curve;
    let (u_knots, v_knots) = (surface.u_knots().clone(), surface.v_knots().clone());
    let (k, l, net) = {
        let grid = surface.grid();
        let net: Vec<Point> = grid.points().iter().map(|w| (*w).point()).collect();
        (grid.u_count(), grid.v_count(), net)
    };
    let point_at = |i: usize, j: usize| -> Point { net[i * l + j] };
    let (u_dom, v_dom) = surface.domain();

    // The chart's roles, straight: `u` runs across the strip (open), `v`
    // around the loop (closed). The rails are v-curves (the closed border
    // loops at the two u-borders), and the seam is the u-row at the loop's
    // join, bounding the chart twice as every seam does.
    let rail_curve = |i: usize| -> OgeomResult<ogeom_geom::Curve> {
        let control: Vec<Point> = (0..l).map(|j| point_at(i, j)).collect();
        Ok(ogeom_geom::Curve::BSpline(ogeom_geom::BSplineCurve::new(
            v_knots.clone(),
            control,
            tol,
        )?))
    };
    let seam_curve = {
        let control: Vec<Point> = (0..k).map(|i| point_at(i, 0)).collect();
        ogeom_geom::Curve::BSpline(ogeom_geom::BSplineCurve::new(
            u_knots.clone(),
            control,
            tol,
        )?)
    };
    let surface_geo: SurfaceGeometry = surface.into();
    let surface_id = model.geometry_mut().add_surface(surface_geo.clone());

    // A corner loop shared with the neighbouring strip is one edge for
    // both: the neighbour built it from its own fit, and this strip's
    // border is another fit of the same loop, so the edge widens to how
    // far it honestly sits from this surface. Two independent fits of one
    // loop can disagree by more than either fit's own error (the sew refuses
    // that gap under a frame that turns fast), and one edge cannot disagree
    // with itself.
    let slack = fitted.error + tol.confusion();
    let rail_of = |model: &mut Model, i: usize, given: Option<&Shape>| -> OgeomResult<Shape> {
        let Some(edge) = given else {
            let edge = make_edge(model, rail_curve(i)?, v_dom, tol)?.shape;
            model.widen(&edge, ogeom_core::Tolerance::new_in(slack, tol)?)?;
            return Ok(edge);
        };
        let (curve, range) = spine_curve_of(model, edge)?;
        let mut off: f64 = 0.0;
        for step in 0..=32 {
            #[allow(clippy::cast_precision_loss)]
            let t = range.0 + (range.1 - range.0) * (step as f64) / 32.0;
            let p = curve.point_at(t, tol)?;
            off = off.max(ogeom_algo::project_on_surface(&surface_geo, p, 16, tol)?.distance);
        }
        model.widen(edge, ogeom_core::Tolerance::new_in(off + slack, tol)?)?;
        if let Some((a, b)) = ogeom_algo::edge_vertices(model, edge)? {
            for v in [&a, &b] {
                model.widen(v, ogeom_core::Tolerance::new_in(off + slack, tol)?)?;
            }
        }
        Ok(edge.clone())
    };
    let rail0 = rail_of(model, 0, shared[0])?;
    let rail1 = rail_of(model, k - 1, shared[1])?;
    let anchor0 = ogeom_algo::edge_vertices(model, &rail0)?
        .map(|(a, _)| a)
        .ok_or_else(|| ogeom_core::ogeom_err!(Construction, "a strip rail has no vertex"))?;
    let anchor1 = ogeom_algo::edge_vertices(model, &rail1)?
        .map(|(a, _)| a)
        .ok_or_else(|| ogeom_core::ogeom_err!(Construction, "a strip rail has no vertex"))?;
    let seam = make_edge_between(model, seam_curve, u_dom, &anchor0, &anchor1, tol)?.shape;

    let row_line = |v: f64| -> OgeomResult<ogeom_geom::PlanarCurve> {
        Ok(Line2d::over(
            ogeom_math::Axis2::new(Point2::new(0.0, v), ogeom_math::Direction2::X),
            u_dom.0 - 1.0,
            u_dom.1 + 1.0,
        )?
        .into())
    };
    let column_line = |u: f64| -> OgeomResult<ogeom_geom::PlanarCurve> {
        Ok(Line2d::over(
            ogeom_math::Axis2::new(Point2::new(u, 0.0), ogeom_math::Direction2::Y),
            v_dom.0 - 1.0,
            v_dom.1 + 1.0,
        )?
        .into())
    };
    ogeom_algo::attach_pcurve(
        model,
        &rail0,
        column_line(u_dom.0)?,
        surface_id,
        ogeom_topo::Location::identity(),
        v_dom,
    )?;
    ogeom_algo::attach_pcurve(
        model,
        &rail1,
        column_line(u_dom.1)?,
        surface_id,
        ogeom_topo::Location::identity(),
        v_dom,
    )?;
    ogeom_algo::attach_seam(
        model,
        &seam,
        row_line(v_dom.0)?,
        row_line(v_dom.1)?,
        surface_id,
        ogeom_topo::Location::identity(),
        u_dom,
    )?;
    let wire = ogeom_algo::make_wire(
        model,
        &[
            rail0.clone(),
            seam.clone(),
            rail1.reversed(),
            seam.reversed(),
        ],
        tol,
    )?
    .shape;
    let face = ogeom_algo::make_face_on(model, surface_id, std::slice::from_ref(&wire), tol)?.shape;
    let mid_u = f64::midpoint(u_dom.0, u_dom.1);
    let mid_v = f64::midpoint(v_dom.0, v_dom.1);
    let s_mid = surface_geo.point_at(mid_u, mid_v, tol)?;
    let (du, dv) = surface_geo.d1_at(mid_u, mid_v, tol)?;
    let face = if du.cross(dv).dot(s_mid - outward_hint) >= 0.0 {
        face
    } else {
        face.reversed()
    };
    Ok((face, rail0, rail1))
}

/// Every edge of `built` that none of `given` holds widened to what its
/// pcurves measure along it. A skin's error is measured where its fit
/// sampled it, and a border two skins share is fitted on one and read on
/// the other at samples; the edges state what they measure between those
/// too. The given shapes' own edges are the caller's, and are left as they
/// were.
pub(super) fn state_new_gaps(
    model: &mut Model,
    given: &[Shape],
    built: &Shape,
    tol: Tolerances,
) -> OgeomResult<()> {
    let mut held = ogeom_core::FastSet::default();
    for shape in given {
        for edge in ogeom_topo::explore_unique(model, shape, ShapeType::Edge)? {
            held.insert(edge.node());
        }
    }
    let made: Vec<Shape> = ogeom_topo::explore_unique(model, built, ShapeType::Edge)?
        .into_iter()
        .filter(|e| !held.contains(&e.node()))
        .collect();
    ogeom_algo::state_pcurve_gaps_of(model, &made, tol)
}

/// A border edge the neighbouring skin built from its own fit, adopted by
/// this skin: the edge widens to how far it honestly sits from `surface`
/// plus this fit's own slack, its vertices with it. Two independent fits of
/// one row can disagree by more than either fit's own error, and one edge
/// cannot disagree with itself.
fn adopt_border(
    model: &mut Model,
    edge: &Shape,
    surface: &SurfaceGeometry,
    slack: f64,
    tol: Tolerances,
) -> OgeomResult<()> {
    let (curve, range) = spine_curve_of(model, edge)?;
    let mut off: f64 = 0.0;
    for step in 0..=32 {
        #[allow(clippy::cast_precision_loss)]
        let t = range.0 + (range.1 - range.0) * (step as f64) / 32.0;
        let p = curve.point_at(t, tol)?;
        off = off.max(ogeom_algo::project_on_surface(surface, p, 16, tol)?.distance);
    }
    model.widen(edge, ogeom_core::Tolerance::new_in(off + slack, tol)?)?;
    if let Some((a, b)) = ogeom_algo::edge_vertices(model, edge)? {
        for v in [&a, &b] {
            model.widen(v, ogeom_core::Tolerance::new_in(off + slack, tol)?)?;
        }
    }
    Ok(())
}

/// An adopted border's image on a surface it was not fitted on: the
/// border's own points, each read off the surface at its nearest point,
/// fitted at the border's own parameters so the image is same-parameter
/// with it. Returned with the parameter range it spans and how far the
/// surface at the image stands from the border, measured between the
/// samples as well as at them.
fn adopted_image(
    model: &Model,
    edge: &Shape,
    surface: &SurfaceGeometry,
    tol: Tolerances,
) -> OgeomResult<(ogeom_geom::PlanarCurve, (f64, f64), f64)> {
    const SAMPLES: u32 = 64;
    let (curve, range) = spine_curve_of(model, edge)?;
    let mut params = Vec::with_capacity(SAMPLES as usize + 1);
    let mut image = Vec::with_capacity(SAMPLES as usize + 1);
    let mut guess: Option<(f64, f64)> = None;
    for step in 0..=SAMPLES {
        let t = range.0 + (range.1 - range.0) * f64::from(step) / f64::from(SAMPLES);
        let p = curve.point_at(t, tol)?;
        let foot = match guess {
            Some(g) => ogeom_algo::project_on_surface_from(surface, p, g, tol)?,
            None => ogeom_algo::project_on_surface(surface, p, 16, tol)?,
        };
        guess = Some(foot.parameters);
        params.push(t);
        image.push(Point2::new(foot.parameters.0, foot.parameters.1));
    }
    use ogeom_geom::Surface as _;
    let fitted = ogeom_geom::fit::fit_points_2d_at(&params, &image, 3, tol.confusion(), tol)?;
    // A border's feet lie on the chart's edge, and the fit through them
    // wanders across it between them. Its control points are held to the
    // chart where it does not wrap, and the curve, inside their hull, with
    // them: the surface is read only where it is defined. Moving a control
    // point moves the curve by no more, and the standoff is measured after.
    let ((u0, u1), (v0, v1)) = surface.domain();
    let (wraps_u, wraps_v) = (surface.is_periodic_u(), surface.is_periodic_v());
    let held: Vec<ogeom_math::Weighted<Point2>> = fitted
        .curve
        .control_points()
        .iter()
        .map(|w| {
            let p = w.point();
            ogeom_math::Weighted::new(
                Point2::new(
                    if wraps_u { p.x } else { p.x.clamp(u0, u1) },
                    if wraps_v { p.y } else { p.y.clamp(v0, v1) },
                ),
                w.weight,
                tol,
            )
        })
        .collect::<OgeomResult<_>>()?;
    let image = ogeom_geom::BSpline2d::rational(fitted.curve.knots().clone(), held)?;
    let mut off = 0.0_f64;
    for step in 0..=SAMPLES * 4 {
        let t = range.0 + (range.1 - range.0) * f64::from(step) / f64::from(SAMPLES * 4);
        let at = ogeom_geom::Curve2d::point_at(&image, t, tol)?;
        off = off.max(
            surface
                .point_at(at.x, at.y, tol)?
                .distance(curve.point_at(t, tol)?),
        );
    }
    Ok((image.into(), range, off))
}

/// A solid skinned over a grid of section samples: [`skinned_wall`] with a
/// planar cap over each end ring.
/// How a skinned solid's end is closed.
#[derive(Debug, Clone, Copy)]
pub(super) enum EndCap {
    /// The section is planar: a plane face, its normal pointing out.
    Plane(Vector),
    /// The section is not: a patch skinned from the ring down to a point
    /// inside it, sharing the wall's ring edge.
    Skinned,
    /// The solid closes on a point past the section: the cone from the ring
    /// to it, every ruling straight, sharing the wall's ring edge.
    Apex(Point),
}

pub(super) fn skinned_solid(
    model: &mut Model,
    skin: &Skin<'_>,
    caps: (EndCap, EndCap),
    tolerance: f64,
    tol: Tolerances,
) -> OgeomResult<Built> {
    let wall = skinned_wall(model, skin, (None, None), tolerance, tol)?;
    let rows = &skin.rows;
    let u_dom = wall.u_dom;

    let cap = |model: &mut Model,
               ring: &Shape,
               curve: ogeom_geom::Curve,
               outward: Vector|
     -> OgeomResult<Shape> {
        let at = curve.point_at(u_dom.0, tol)?;
        let plane = Plane::through(at, Direction::new(outward, tol)?);
        let mut reach = 1.0_f64;
        for t in 0..8 {
            let p = curve.point_at(u_dom.0 + (u_dom.1 - u_dom.0) * f64::from(t) / 8.0, tol)?;
            reach = reach.max(p.distance(at) * 2.0);
        }
        let cap_surface: SurfaceGeometry =
            PlaneSurface::over(plane, (-reach, reach), (-reach, reach))?.into();
        let walked = walked_about(model, std::slice::from_ref(ring), outward, true, tol)?;
        let wire = ogeom_algo::make_wire(model, &walked, tol)?.shape;
        let face =
            ogeom_algo::make_face(model, cap_surface.clone(), std::slice::from_ref(&wire), tol)?
                .shape;
        let id = {
            let Some(node) = model.node(&face) else {
                ogeom_bail!(Dangling, "the cap just built is not in this model");
            };
            let ogeom_topo::NodeData::Face(data) = node.data() else {
                ogeom_bail!(Construction, "the cap holds no face data");
            };
            data.surface
        };
        let Some(pcurve) = ogeom_intersect::exact_pcurve_of(&curve, &cap_surface, tol) else {
            ogeom_bail!(Construction, "a cap edge has no closed-form pcurve");
        };
        ogeom_algo::attach_pcurve(
            model,
            ring,
            pcurve,
            id,
            ogeom_topo::Location::identity(),
            u_dom,
        )?;
        Ok(face)
    };
    let close = |model: &mut Model,
                 end: EndCap,
                 ring: &Shape,
                 curve: &ogeom_geom::Curve,
                 row: &[Point],
                 last: bool| {
        match end {
            EndCap::Plane(outward) => cap(model, ring, curve.clone(), outward),
            EndCap::Skinned | EndCap::Apex(_) => {
                // The cone from the section to the point its rows collapse
                // to (the section's own centroid, which a closed section
                // winds round, or the apex the loft closes on): the ring, a
                // row halfway in, and the point. Every column is straight,
                // so no row of it turns over on the way to the point.
                let apex = match end {
                    EndCap::Apex(apex) => apex,
                    _ => centroid_of(std::slice::from_ref(&row.to_vec())),
                };
                let patch = match &skin.traced {
                    // Known between the samples where the skin knows its
                    // end section there, and checked there too.
                    Some(traced) => {
                        let vs = &traced.sampling.vs;
                        let at = if last { vs[vs.len() - 1] } else { vs[0] };
                        Skin::swept(
                            move |f, s| {
                                let p = (traced.point)(f, at)?;
                                Ok(apex + (p - apex) * (1.0 - s * 0.5))
                            },
                            traced.sampling.us.clone(),
                            (0, 2),
                            skin.round,
                        )?
                    }
                    None => {
                        let half: Vec<Point> = row
                            .iter()
                            .map(|p| Point::from_vector((p.to_vector() + apex.to_vector()) * 0.5))
                            .collect();
                        Skin::rows(vec![row.to_vec(), half, vec![apex; row.len()]])
                    }
                };
                // Inside the solid behind a cap: the middle of the next
                // section in. A cone to an apex has the ring's own middle
                // behind it (see `apex_patch`).
                let inside = match end {
                    EndCap::Apex(_) => None,
                    _ => {
                        let next = if last {
                            &rows[rows.len() - 2]
                        } else {
                            &rows[1]
                        };
                        Some(centroid_of(std::slice::from_ref(next)))
                    }
                };
                let Some((face, _)) =
                    apex_patch(model, &patch, Some(ring), inside, None, tolerance, tol)?
                else {
                    ogeom_bail!(Construction, "a cone over a section was refused");
                };
                Ok(face)
            }
        }
    };
    let cap0 = close(model, caps.0, &wall.ring0, &wall.curve0, &rows[0], false)?;
    let cap1 = close(
        model,
        caps.1,
        &wall.ring1,
        &wall.curve1,
        &rows[rows.len() - 1],
        true,
    )?;

    let faces = [wall.face, cap0, cap1];
    let sewn = sew(model, &faces, tol)?;
    if sewn.shells.len() != 1 || !ogeom_algo::is_shell_closed(model, &sewn.shells[0])? {
        ogeom_bail!(Construction, "the skinned solid did not close");
    }
    make_solid(model, std::slice::from_ref(&sewn.shells[0]))
}

/// A patch skinned from a ring down to a point: [`skinned_wall`]'s
/// construction with the top ring replaced by the apex: a degenerate
/// edge on one vertex, bounding the chart's whole top row the way a cone's
/// apex bounds a countersink. The ring edge is adopted from `shared`
/// where a neighbour already built it, and the face is turned to point
/// away from `inside` where given (a point within the solid behind the
/// patch), from the section it passes through otherwise. Returns the face
/// and its ring edge.
fn apex_patch(
    model: &mut Model,
    skin: &Skin<'_>,
    shared: Option<&Shape>,
    inside: Option<Point>,
    unfolded_from: Option<f64>,
    tolerance: f64,
    tol: Tolerances,
) -> OgeomResult<Option<(Shape, Shape)>> {
    use ogeom_geom::Surface as _;
    let rows = &skin.rows;
    let fitted = skin.fit(false, tolerance, tol)?;
    if !fitted.met {
        ogeom_bail!(
            NotDone,
            "the skin reached {} against a target of {tolerance}",
            fitted.error
        );
    }
    let surface = fitted.curve;
    let (u_knots, v_knots) = (surface.u_knots().clone(), surface.v_knots().clone());
    let (k, l, net) = {
        let grid = surface.grid();
        let net: Vec<Point> = grid.points().iter().map(|w| (*w).point()).collect();
        (grid.u_count(), grid.v_count(), net)
    };
    let point_at = |i: usize, j: usize| -> Point { net[i * l + j] };
    let (u_dom, v_dom) = surface.domain();
    let apex = rows[rows.len() - 1][0];
    let surface_geo: SurfaceGeometry = surface.into();
    // The face points away from `behind` when the cone it spans from there,
    // the integral of (p - behind) . (du x dv) over the whole chart, holds
    // positive volume: the whole patch votes, where a normal read at one
    // point says only which way the patch faces there. Without a point
    // inside, behind is the ring's middle: the fan from it to the ring adds
    // nothing to the integral (every fan triangle contains it), so this is
    // the signed volume the patch closes with that fan, a planar ring's
    // cap.
    let behind = inside.unwrap_or_else(|| centroid_of(std::slice::from_ref(&rows[0])));
    let spans = |knots: &ogeom_math::KnotVector| -> Vec<(f64, f64)> {
        let breaks: Vec<f64> = knots.distinct().into_iter().map(|(t, _)| t).collect();
        breaks.windows(2).map(|w| (w[0], w[1])).collect()
    };
    let mut held = 0.0;
    for (u0, u1) in spans(&u_knots) {
        for (v0, v1) in spans(&v_knots) {
            for (u, wu) in ogeom_math::integrate::gauss_legendre_rule(u0, u1) {
                for (v, wv) in ogeom_math::integrate::gauss_legendre_rule(v0, v1) {
                    let p = surface_geo.point_at(u, v, tol)?;
                    let (du, dv) = surface_geo.d1_at(u, v, tol)?;
                    held += wu * wv * du.cross(dv).dot(p - behind);
                }
            }
        }
    }
    if let Some(v_from) = unfolded_from {
        let from = centroid_of(std::slice::from_ref(&rows[rows.len() - 2]));
        let u_count = (spans(&u_knots).len() * 4).max(256);
        if folds_toward(
            &surface_geo,
            (u_dom, (v_from, v_dom.1)),
            (from, apex),
            held,
            u_count,
            tol,
        )? {
            return Ok(None);
        }
    }

    let ring_curve = {
        let control: Vec<Point> = (0..k).map(|i| point_at(i, 0)).collect();
        ogeom_geom::Curve::BSpline(ogeom_geom::BSplineCurve::new(
            u_knots.clone(),
            control,
            tol,
        )?)
    };
    let seam_curve = {
        let control: Vec<Point> = (0..l).map(|j| point_at(0, j)).collect();
        ogeom_geom::Curve::BSpline(ogeom_geom::BSplineCurve::new(
            v_knots.clone(),
            control,
            tol,
        )?)
    };
    let surface_id = model.geometry_mut().add_surface(surface_geo.clone());

    // The ring a neighbour built is adopted, not refitted (see `adopt_border`).
    let ring0 = match shared {
        Some(edge) => {
            adopt_border(
                model,
                edge,
                &surface_geo,
                fitted.error + tol.confusion(),
                tol,
            )?;
            edge.clone()
        }
        None => make_edge(model, ring_curve.clone(), u_dom, tol)?.shape,
    };
    let anchor0 = ogeom_algo::edge_vertices(model, &ring0)?
        .map(|(a, _)| a)
        .ok_or_else(|| ogeom_core::ogeom_err!(Construction, "a skinned ring has no vertex"))?;
    let apex_vertex = model.add_vertex(VertexData::new_in(apex, tol));
    let apex_edge = {
        let mut data = EdgeData::new_in(tol);
        data.degenerate = true;
        model.add_edge(data, &[apex_vertex.clone(), apex_vertex.clone()])?
    };
    let seam = make_edge_between(model, seam_curve, v_dom, &anchor0, &apex_vertex, tol)?.shape;

    let row_line = |v: f64| -> OgeomResult<ogeom_geom::PlanarCurve> {
        Ok(Line2d::over(
            ogeom_math::Axis2::new(Point2::new(0.0, v), ogeom_math::Direction2::X),
            u_dom.0 - 1.0,
            u_dom.1 + 1.0,
        )?
        .into())
    };
    let column_line = |u: f64| -> OgeomResult<ogeom_geom::PlanarCurve> {
        Ok(Line2d::over(
            ogeom_math::Axis2::new(Point2::new(u, 0.0), ogeom_math::Direction2::Y),
            v_dom.0 - 1.0,
            v_dom.1 + 1.0,
        )?
        .into())
    };
    ogeom_algo::attach_pcurve(
        model,
        &ring0,
        row_line(v_dom.0)?,
        surface_id,
        ogeom_topo::Location::identity(),
        u_dom,
    )?;
    // The apex bounds the chart's whole top row while covering no distance:
    // the degenerate edge carries the row's pcurve, exactly as a cone's apex
    // does after the reader synthesises it.
    ogeom_algo::attach_pcurve(
        model,
        &apex_edge,
        row_line(v_dom.1)?,
        surface_id,
        ogeom_topo::Location::identity(),
        u_dom,
    )?;
    ogeom_algo::attach_seam(
        model,
        &seam,
        column_line(u_dom.0)?,
        column_line(u_dom.1)?,
        surface_id,
        ogeom_topo::Location::identity(),
        v_dom,
    )?;

    let wire = ogeom_algo::make_wire(
        model,
        &[
            ring0.clone(),
            seam.clone(),
            apex_edge.reversed(),
            seam.reversed(),
        ],
        tol,
    )?
    .shape;
    let face = ogeom_algo::make_face_on(model, surface_id, std::slice::from_ref(&wire), tol)?.shape;
    let face = if held >= 0.0 { face } else { face.reversed() };
    Ok(Some((face, ring0)))
}

/// Whether `surface` folds between the row at `v` naught of `chart` and the
/// point its last row collapses to, `ends.1`. Read about the line from the
/// section's middle `ends.0` to that point, the stretch is unfolded where
/// it is a graph over the angle round that line and the height along it:
/// the map from the chart to (angle, height) keeps one orientation (its
/// Jacobian is the normal's part away from the line, over the radius, so
/// du x dv leans away from the line on the side `outward` says faces out),
/// every column climbs toward the point, and every row goes once round the
/// line the same way. Measured at `u_count` columns, on rows evenly up the
/// stretch and then halving the way in to the point, where the rows shrink
/// to the shape of the surface's tangent cone.
fn folds_toward(
    surface: &SurfaceGeometry,
    chart: ((f64, f64), (f64, f64)),
    ends: (Point, Point),
    outward: f64,
    u_count: usize,
    tol: Tolerances,
) -> OgeomResult<bool> {
    use ogeom_geom::Surface as _;
    /// Rows evenly up the stretch.
    const EVEN: u32 = 48;
    /// Rows halving the way to the point after the even ones.
    const CLOSING: i32 = 12;
    let ((u0, u1), (v0, v1)) = chart;
    let (from, to) = ends;
    let along = to - from;
    let length = along.magnitude();
    if length <= tol.confusion() {
        return Ok(true);
    }
    let axis = along / length;
    let outward = outward.signum();
    let mut vs: Vec<f64> = (0..EVEN)
        .map(|k| v0 + (v1 - v0) * f64::from(k) / f64::from(EVEN))
        .collect();
    vs.extend((1..=CLOSING).map(|k| v1 - (v1 - v0) / f64::from(EVEN) * 0.5_f64.powi(k)));
    #[allow(clippy::cast_precision_loss, reason = "a sample count")]
    let us: Vec<f64> = (0..u_count)
        .map(|i| u0 + (u1 - u0) * i as f64 / u_count as f64)
        .collect();
    let mut heights: Vec<f64> = vec![f64::NEG_INFINITY; us.len()];
    let mut sense = 0.0;
    for &v in &vs {
        let mut turned = 0.0;
        let mut first: Option<Vector> = None;
        let mut previous: Option<Vector> = None;
        for (i, &u) in us.iter().enumerate() {
            let p = surface.point_at(u, v, tol)?;
            let (du, dv) = surface.d1_at(u, v, tol)?;
            let off = p - from;
            let height = off.dot(axis);
            let radial = off - axis * height;
            if radial.magnitude() <= tol.confusion()
                || height <= heights[i]
                || du.cross(dv).dot(radial) * outward <= 0.0
            {
                return Ok(true);
            }
            heights[i] = height;
            if let Some(last) = previous {
                turned += last.cross(radial).dot(axis).atan2(last.dot(radial));
            }
            first.get_or_insert(radial);
            previous = Some(radial);
        }
        if let (Some(last), Some(start)) = (previous, first) {
            turned += last.cross(start).dot(axis).atan2(last.dot(start));
        }
        let round = turned / core::f64::consts::TAU;
        if (round.abs() - 1.0).abs() > 0.5 || round * sense < 0.0 {
            return Ok(true);
        }
        sense = round;
    }
    Ok(false)
}

/// The mean of every point in every row.
fn centroid_of(rows: &[Vec<Point>]) -> Point {
    let mut c = Vector::new(0.0, 0.0, 0.0);
    let mut n = 0.0;
    for row in rows {
        for p in row {
            c += p.to_vector();
            n += 1.0;
        }
    }
    Point::from_vector(c / n)
}

/// A solid skinned down to a point: [`apex_patch`] for the wall, and one
/// cap at the open end; the apex end closes by construction.
pub(super) fn skinned_solid_to_apex(
    model: &mut Model,
    skin: &Skin<'_>,
    cap_outward: Vector,
    unfolded_from: Option<f64>,
    tolerance: f64,
    tol: Tolerances,
) -> OgeomResult<Option<Built>> {
    use ogeom_geom::Curve3d as _;
    let Some((wall, ring0)) = apex_patch(model, skin, None, None, unfolded_from, tolerance, tol)?
    else {
        return Ok(None);
    };
    let (ring_curve, u_dom) = {
        let (curve, range) = spine_curve_of(model, &ring0)?;
        (curve, range)
    };

    // One cap, on the open end; the machinery is skinned_solid's, inlined
    // for the single ring.
    let cap = {
        let at = ring_curve.point_at(u_dom.0, tol)?;
        let plane = Plane::through(at, Direction::new(cap_outward, tol)?);
        let mut reach = 1.0_f64;
        for t in 0..8 {
            let p = ring_curve.point_at(u_dom.0 + (u_dom.1 - u_dom.0) * f64::from(t) / 8.0, tol)?;
            reach = reach.max(p.distance(at) * 2.0);
        }
        let cap_surface: SurfaceGeometry =
            PlaneSurface::over(plane, (-reach, reach), (-reach, reach))?.into();
        let walked = walked_about(model, std::slice::from_ref(&ring0), cap_outward, true, tol)?;
        let wire = ogeom_algo::make_wire(model, &walked, tol)?.shape;
        let face =
            ogeom_algo::make_face(model, cap_surface.clone(), std::slice::from_ref(&wire), tol)?
                .shape;
        let id = {
            let Some(node) = model.node(&face) else {
                ogeom_bail!(Dangling, "the cap just built is not in this model");
            };
            let ogeom_topo::NodeData::Face(data) = node.data() else {
                ogeom_bail!(Construction, "the cap holds no face data");
            };
            data.surface
        };
        let Some(pcurve) = ogeom_intersect::exact_pcurve_of(&ring_curve, &cap_surface, tol) else {
            ogeom_bail!(Construction, "a cap edge has no closed-form pcurve");
        };
        ogeom_algo::attach_pcurve(
            model,
            &ring0,
            pcurve,
            id,
            ogeom_topo::Location::identity(),
            u_dom,
        )?;
        face
    };

    let faces = [wall, cap];
    let sewn = sew(model, &faces, tol)?;
    if sewn.shells.len() != 1 || !ogeom_algo::is_shell_closed(model, &sewn.shells[0])? {
        ogeom_bail!(Construction, "the skinned apex solid did not close");
    }
    make_solid(model, std::slice::from_ref(&sewn.shells[0])).map(Some)
}

/// A solid skinned over a grid of sections that loops back on itself: the
/// wall is one face closed in both chart directions, no caps at all.
///
/// The `u` seam closes the way every skin's does (pinned row ends), and
/// the `v` loop closes through [`ogeom_geom::fit::fit_surface_grid_closed_v`],
/// C1 across the join. All four boundary traversals are two seam edges used
/// twice, anchored at one shared vertex, exactly as a torus bounds itself.
pub(super) fn closed_skinned_solid(
    model: &mut Model,
    skin: &Skin<'_>,
    tolerance: f64,
    tol: Tolerances,
) -> OgeomResult<Built> {
    let shell = closed_skinned_shell(model, skin, tolerance, tol)?;
    make_solid(model, std::slice::from_ref(&shell))
}

/// The closed skin as a shell, for callers assembling solids with voids;
/// a holed profile's ring is one outer shell and one per tunnel.
pub(super) fn closed_skinned_shell(
    model: &mut Model,
    skin: &Skin<'_>,
    tolerance: f64,
    tol: Tolerances,
) -> OgeomResult<Shape> {
    use ogeom_geom::Surface as _;
    let rows = &skin.rows;
    let fitted = skin.fit(true, tolerance, tol)?;
    if !fitted.met {
        ogeom_bail!(
            NotDone,
            "the closed skin reached {} against a target of {tolerance}",
            fitted.error
        );
    }
    let surface = fitted.curve;
    let (u_knots, v_knots) = (surface.u_knots().clone(), surface.v_knots().clone());
    let (k, l, net) = {
        let grid = surface.grid();
        let net: Vec<Point> = grid.points().iter().map(|w| (*w).point()).collect();
        (grid.u_count(), grid.v_count(), net)
    };
    let point_at = |i: usize, j: usize| -> Point { net[i * l + j] };
    let (u_dom, v_dom) = surface.domain();

    // Both seams straight off the net: the u-run at v's join, and the v-run
    // at u's.
    let along_u = {
        let control: Vec<Point> = (0..k).map(|i| point_at(i, 0)).collect();
        ogeom_geom::Curve::BSpline(ogeom_geom::BSplineCurve::new(u_knots, control, tol)?)
    };
    let along_v = {
        let control: Vec<Point> = (0..l).map(|j| point_at(0, j)).collect();
        ogeom_geom::Curve::BSpline(ogeom_geom::BSplineCurve::new(v_knots, control, tol)?)
    };
    let surface_geo: SurfaceGeometry = surface.into();
    let surface_id = model.geometry_mut().add_surface(surface_geo.clone());

    let u_edge = make_edge(model, along_u, u_dom, tol)?.shape;
    let Some((corner, _)) = ogeom_algo::edge_vertices(model, &u_edge)? else {
        ogeom_bail!(Construction, "the closed skin's seam has no vertex");
    };
    let v_edge = make_edge_between(model, along_v, v_dom, &corner, &corner, tol)?.shape;

    let row_line = |v: f64| -> OgeomResult<ogeom_geom::PlanarCurve> {
        Ok(Line2d::over(
            ogeom_math::Axis2::new(Point2::new(0.0, v), ogeom_math::Direction2::X),
            u_dom.0 - 1.0,
            u_dom.1 + 1.0,
        )?
        .into())
    };
    let column_line = |u: f64| -> OgeomResult<ogeom_geom::PlanarCurve> {
        Ok(Line2d::over(
            ogeom_math::Axis2::new(Point2::new(u, 0.0), ogeom_math::Direction2::Y),
            v_dom.0 - 1.0,
            v_dom.1 + 1.0,
        )?
        .into())
    };
    // The u-run is a seam in v (the same curve at both rows), and the
    // v-run a seam in u.
    ogeom_algo::attach_seam(
        model,
        &u_edge,
        row_line(v_dom.0)?,
        row_line(v_dom.1)?,
        surface_id,
        ogeom_topo::Location::identity(),
        u_dom,
    )?;
    ogeom_algo::attach_seam(
        model,
        &v_edge,
        column_line(u_dom.1)?,
        column_line(u_dom.0)?,
        surface_id,
        ogeom_topo::Location::identity(),
        v_dom,
    )?;

    let wire = ogeom_algo::make_wire(
        model,
        &[
            u_edge.clone(),
            v_edge.clone(),
            u_edge.reversed(),
            v_edge.reversed(),
        ],
        tol,
    )?
    .shape;
    let face = ogeom_algo::make_face_on(model, surface_id, std::slice::from_ref(&wire), tol)?.shape;
    // Away from the centre of the section the point lies on; a closed
    // skin's centre as a whole sits in its hole.
    let mid_u = f64::midpoint(u_dom.0, u_dom.1);
    let mid_v = f64::midpoint(v_dom.0, v_dom.1);
    let s_mid = surface_geo.point_at(mid_u, mid_v, tol)?;
    let (du, dv) = surface_geo.d1_at(mid_u, mid_v, tol)?;
    let face = if du.cross(dv).dot(s_mid - section_centre(rows, s_mid)) >= 0.0 {
        face
    } else {
        face.reversed()
    };

    let sewn = sew(model, std::slice::from_ref(&face), tol)?;
    if sewn.shells.len() != 1 || !ogeom_algo::is_shell_closed(model, &sewn.shells[0])? {
        ogeom_bail!(Construction, "the closed skin did not close");
    }
    Ok(sewn.shells[0].clone())
}

/// A skinned strip: one open patch of a sweep, with its border edges.
///
/// The wall of a *faceted* profile cannot be one closed skin (a fit cannot
/// speak a corner), so each profile edge sweeps its own strip, cornered at
/// the caller's shared vertices, and the strips weld along their rails by
/// the tolerance the fit honestly carries.
pub(super) struct SkinnedStrip {
    pub(super) face: Shape,
    /// The border along the first station, from `corners.0` to `corners.1`.
    pub(super) bottom: Shape,
    /// The border along the last station, from `corners.2` to `corners.3`.
    pub(super) top: Shape,
    /// The rail along the profile edge's start, from `corners.0` to `corners.2`.
    pub(super) rail0: Shape,
    /// The rail along the profile edge's end, from `corners.1` to `corners.3`.
    pub(super) rail1: Shape,
    /// The surface fitted for the strip and the error it holds to; `None`
    /// where the strip is a plane.
    pub(super) fitted: Option<(ogeom_geom::BSplineSurface, f64)>,
}

/// Skin an open grid of samples (stations by profile-edge samples) into
/// one strip. `corners` are the caller's vertices at (first station, edge
/// start), (first, end), (last, start), (last, end), shared with the
/// neighbouring strips so the wires chain. `shared` are borders a
/// neighbouring strip already built (bottom, top, start rail, end rail),
/// adopted as they are (see `adopt_border`).
#[allow(clippy::too_many_arguments, reason = "one strip, spelled out")]
pub(super) fn skinned_strip(
    model: &mut Model,
    skin: &Skin<'_>,
    corners: (&Shape, &Shape, &Shape, &Shape),
    shared: [Option<&Shape>; 4],
    outward_hint: Point,
    hole: bool,
    tolerance: f64,
    tol: Tolerances,
) -> OgeomResult<SkinnedStrip> {
    let rows = &skin.rows;
    // A strip whose every row lies in one plane (a straight profile edge
    // down a straight run, a flat face of the profile along a planar
    // spine) is that plane, exactly: a coplanar neighbour then melts with
    // it on the one surface two fits of it would never agree on.
    if let Some(plane) = plane_of_rows(rows, tol) {
        return planar_strip(
            model,
            skin,
            plane,
            corners,
            shared,
            outward_hint,
            hole,
            tolerance,
            tol,
        );
    }
    // Sections a caller placed follow their own spacing across the skin;
    // stations a sweep placed keep the fit's centripetal assignment, or
    // their index where the sweep is known between them.
    let fitted = skin.fit(false, tolerance, tol)?;
    if !fitted.met {
        ogeom_bail!(
            NotDone,
            "the strip reached {} against a target of {tolerance}",
            fitted.error
        );
    }
    let error = fitted.error.max(tol.confusion());
    let surface = fitted.curve;
    let mut strip = strip_on_surface(
        model,
        surface.clone(),
        error,
        corners,
        shared,
        outward_hint,
        hole,
        tol,
    )?;
    strip.fitted = Some((surface, error));
    Ok(strip)
}

/// The surface [`skinned_strip`] would fit `skin` to, and the error it
/// holds to: `None` where the skin's rows lie in one plane (the strip is
/// that plane, not a fit) or the fit misses `tolerance`.
pub(super) fn fitted_patch(
    skin: &Skin<'_>,
    tolerance: f64,
    tol: Tolerances,
) -> OgeomResult<Option<(ogeom_geom::BSplineSurface, f64)>> {
    if plane_of_rows(&skin.rows, tol).is_some() {
        return Ok(None);
    }
    let fitted = skin.fit(false, tolerance, tol)?;
    Ok(fitted
        .met
        .then(|| (fitted.curve, fitted.error.max(tol.confusion()))))
}

/// `surface` cut across `u` at each of `breaks` (rising, inside its `u`
/// domain), one piece per gap, each piece's `u` mapped onto `[0, 1]`. The
/// cuts are knot insertions made one after another along `u`, so each
/// piece is `surface` over its gap exactly, and two neighbouring pieces'
/// border rows are the one row their cut made, the same to the bit.
pub(super) fn pieces_of_patch(
    surface: &ogeom_geom::BSplineSurface,
    breaks: &[f64],
    tol: Tolerances,
) -> OgeomResult<Vec<ogeom_geom::BSplineSurface>> {
    let grid = surface.grid();
    let (nu, nv) = (grid.u_count(), grid.v_count());
    // Each column's pieces, in order along `u`.
    let mut columns: Vec<Vec<ogeom_geom::BSplineCurve>> = Vec::with_capacity(nv);
    for j in 0..nv {
        let column = (0..nu).map(|i| grid.points()[i * nv + j]).collect();
        let mut rest = ogeom_geom::BSplineCurve::rational(surface.u_knots().clone(), column)?;
        let mut parts = Vec::with_capacity(breaks.len() + 1);
        for &at in breaks {
            let (before, after) = rest.split_at(at, tol)?;
            parts.push(before);
            rest = after;
        }
        parts.push(rest);
        columns.push(parts);
    }
    (0..=breaks.len())
        .map(|k| {
            let knots = columns[0][k].knots();
            let mu = knots.control_point_count();
            let net = (0..mu)
                .flat_map(|i| {
                    columns
                        .iter()
                        .map(move |parts| parts[k].control_points()[i])
                })
                .collect();
            ogeom_geom::BSplineSurface::rational(
                knots.reparameterized(0.0, 1.0)?,
                surface.v_knots().clone(),
                ogeom_math::ControlGrid::new(net, mu, nv)?,
            )
        })
        .collect()
}

/// `surface` run the other way along `u`: the same points, its `u` mirrored
/// within its domain.
pub(super) fn reversed_in_u(
    surface: &ogeom_geom::BSplineSurface,
) -> OgeomResult<ogeom_geom::BSplineSurface> {
    let grid = surface.grid();
    let (nu, nv) = (grid.u_count(), grid.v_count());
    let rows = (0..nu)
        .rev()
        .flat_map(|i| grid.points()[i * nv..(i + 1) * nv].iter().copied())
        .collect();
    ogeom_geom::BSplineSurface::rational(
        surface.u_knots().reversed(),
        surface.v_knots().clone(),
        ogeom_math::ControlGrid::new(rows, nu, nv)?,
    )
}

/// A strip on a surface already fitted to within `error` (see
/// [`skinned_strip`]): its borders the surface's own rows and columns, or
/// those of `shared` a neighbouring strip built, adopted.
#[allow(clippy::too_many_arguments, reason = "one strip, spelled out")]
pub(super) fn strip_on_surface(
    model: &mut Model,
    surface: ogeom_geom::BSplineSurface,
    error: f64,
    corners: (&Shape, &Shape, &Shape, &Shape),
    shared: [Option<&Shape>; 4],
    outward_hint: Point,
    hole: bool,
    tol: Tolerances,
) -> OgeomResult<SkinnedStrip> {
    use ogeom_geom::Surface as _;
    let (u_knots, v_knots) = (surface.u_knots().clone(), surface.v_knots().clone());
    let (k, l, net) = {
        let grid = surface.grid();
        let net: Vec<Point> = grid.points().iter().map(|w| (*w).point()).collect();
        (grid.u_count(), grid.v_count(), net)
    };
    let point_at = |i: usize, j: usize| -> Point { net[i * l + j] };
    let (u_dom, v_dom) = surface.domain();

    let u_curve = |j: usize| -> OgeomResult<ogeom_geom::Curve> {
        let control: Vec<Point> = (0..k).map(|i| point_at(i, j)).collect();
        Ok(ogeom_geom::Curve::BSpline(ogeom_geom::BSplineCurve::new(
            u_knots.clone(),
            control,
            tol,
        )?))
    };
    let v_curve = |i: usize| -> OgeomResult<ogeom_geom::Curve> {
        let control: Vec<Point> = (0..l).map(|j| point_at(i, j)).collect();
        Ok(ogeom_geom::Curve::BSpline(ogeom_geom::BSplineCurve::new(
            v_knots.clone(),
            control,
            tol,
        )?))
    };
    let surface_geo: SurfaceGeometry = surface.into();
    let surface_id = model.geometry_mut().add_surface(surface_geo.clone());

    let (c00, c10, c01, c11) = corners;
    // A border the neighbouring strip already built is adopted, not
    // refitted (see `adopt_border`).
    let border = |model: &mut Model,
                  given: Option<&Shape>,
                  curve: ogeom_geom::Curve,
                  range: (f64, f64),
                  from: &Shape,
                  to: &Shape|
     -> OgeomResult<Shape> {
        match given {
            Some(edge) => {
                adopt_border(model, edge, &surface_geo, error + tol.confusion(), tol)?;
                Ok(edge.clone())
            }
            None => Ok(make_edge_between(model, curve, range, from, to, tol)?.shape),
        }
    };
    let bottom = border(model, shared[0], u_curve(0)?, u_dom, c00, c10)?;
    let top = border(model, shared[1], u_curve(l - 1)?, u_dom, c01, c11)?;
    let rail0 = border(model, shared[2], v_curve(0)?, v_dom, c00, c01)?;
    let rail1 = border(model, shared[3], v_curve(k - 1)?, v_dom, c10, c11)?;

    let row_line = |v: f64| -> OgeomResult<ogeom_geom::PlanarCurve> {
        Ok(Line2d::over(
            ogeom_math::Axis2::new(Point2::new(0.0, v), ogeom_math::Direction2::X),
            u_dom.0 - 1.0,
            u_dom.1 + 1.0,
        )?
        .into())
    };
    let column_line = |u: f64| -> OgeomResult<ogeom_geom::PlanarCurve> {
        Ok(Line2d::over(
            ogeom_math::Axis2::new(Point2::new(u, 0.0), ogeom_math::Direction2::Y),
            v_dom.0 - 1.0,
            v_dom.1 + 1.0,
        )?
        .into())
    };
    // A border this strip fitted runs along its own row or column, and its
    // image is that straight line. One adopted from the neighbour was fitted
    // at the neighbour's pace along the sweep, which is not this strip's:
    // its image here is read off this surface point by point.
    for (edge, given, straight, span) in [
        (&bottom, shared[0].is_some(), row_line(v_dom.0)?, u_dom),
        (&top, shared[1].is_some(), row_line(v_dom.1)?, u_dom),
        (&rail0, shared[2].is_some(), column_line(u_dom.0)?, v_dom),
        (&rail1, shared[3].is_some(), column_line(u_dom.1)?, v_dom),
    ] {
        let (image, range) = if given {
            let (image, range, off) = adopted_image(model, edge, &surface_geo, tol)?;
            // The image stands off the border by what it was measured at;
            // the edge and its ends carry that.
            if off > tol.confusion() {
                let held = ogeom_core::Tolerance::new_in(off, tol)?;
                model.widen(edge, held)?;
                if let Some((a, b)) = ogeom_algo::edge_vertices(model, edge)? {
                    for v in [&a, &b] {
                        model.widen(v, held)?;
                    }
                }
            }
            (image, range)
        } else {
            (straight, span)
        };
        ogeom_algo::attach_pcurve(
            model,
            edge,
            image,
            surface_id,
            ogeom_topo::Location::identity(),
            range,
        )?;
    }
    // The rails carry the fit's honest budget: the neighbouring strip fitted
    // the same transported corners independently, and the weld between them
    // is only as tight as both fits.
    for edge in [&bottom, &top, &rail0, &rail1] {
        model.widen(edge, ogeom_core::Tolerance::new_in(error, tol)?)?;
    }

    let wire = ogeom_algo::make_wire(
        model,
        &[
            bottom.clone(),
            rail1.clone(),
            top.reversed(),
            rail0.reversed(),
        ],
        tol,
    )?
    .shape;
    let face = ogeom_algo::make_face_on(model, surface_id, std::slice::from_ref(&wire), tol)?.shape;
    let mid_u = f64::midpoint(u_dom.0, u_dom.1);
    let mid_v = f64::midpoint(v_dom.0, v_dom.1);
    let s_mid = surface_geo.point_at(mid_u, mid_v, tol)?;
    let (du, dv) = surface_geo.d1_at(mid_u, mid_v, tol)?;
    let natural_out = du.cross(dv).dot(s_mid - outward_hint) >= 0.0;
    let face = if natural_out == !hole {
        face
    } else {
        face.reversed()
    };
    Ok(SkinnedStrip {
        face,
        bottom,
        top,
        rail0,
        rail1,
        fitted: None,
    })
}

/// The plane every point of the rows lies in, if there is one.
fn plane_of_rows(rows: &[Vec<Point>], tol: Tolerances) -> Option<Plane> {
    let first = rows.first()?;
    let last = rows.last()?;
    let origin = *first.first()?;
    let across = *first.last()? - origin;
    let along = *last.first()? - origin;
    let normal = across.cross(along);
    if normal.magnitude() <= tol.confusion() * across.magnitude().max(along.magnitude()) {
        return None;
    }
    let normal = Direction::new(normal, tol).ok()?;
    let plane = Plane::through(origin, normal);
    rows.iter()
        .flatten()
        .all(|p| plane.distance_to(*p) <= tol.confusion())
        .then_some(plane)
}

/// A border of a strip: the row or the column of the skin at an index.
#[derive(Clone, Copy)]
enum Side {
    Row(usize),
    Column(usize),
}

/// A strip on its own exact plane: the borders fitted through the rows and
/// the end columns, the face on the plane.
#[allow(clippy::too_many_arguments, reason = "one construction, all its data")]
fn planar_strip(
    model: &mut Model,
    skin: &Skin<'_>,
    plane: Plane,
    corners: (&Shape, &Shape, &Shape, &Shape),
    shared: [Option<&Shape>; 4],
    outward_hint: Point,
    hole: bool,
    tolerance: f64,
    tol: Tolerances,
) -> OgeomResult<SkinnedStrip> {
    let rows = &skin.rows;
    // Splines, as every swept border is: the caps and the neighbouring
    // strips read them so, and a spline through collinear points is the
    // straight segment itself. A row or a column whose geometry the skin
    // knows is fitted to it, measured between its samples too.
    let through = |points: &[Point], side: Side| -> OgeomResult<ogeom_geom::Curve> {
        let fitted = match (&skin.traced, side) {
            (Some(traced), Side::Row(j)) => {
                let v = traced.sampling.vs[j];
                ogeom_geom::fit::fit_curve_sampled(
                    |u| (traced.point)(u, v),
                    &traced.sampling.us,
                    false,
                    3,
                    tolerance * 0.5,
                    tol,
                )?
            }
            (Some(traced), Side::Column(i)) if traced.sampling.between.1 => {
                let u = traced.sampling.us[i];
                ogeom_geom::fit::fit_curve_sampled(
                    |v| (traced.point)(u, v),
                    &traced.sampling.vs,
                    false,
                    3,
                    tolerance * 0.5,
                    tol,
                )?
            }
            _ => ogeom_geom::fit::fit_points(points, 3, tolerance * 0.5, tol)?,
        };
        if !fitted.met {
            ogeom_bail!(
                NotDone,
                "a planar strip's border reached {} against a target of {tolerance}",
                fitted.error
            );
        }
        Ok(ogeom_geom::Curve::BSpline(fitted.curve))
    };
    let column = |i: usize| -> Vec<Point> { rows.iter().map(|row| row[i]).collect() };
    let last = rows[0].len() - 1;
    let (c00, c10, c01, c11) = corners;
    let border = |model: &mut Model,
                  given: Option<&Shape>,
                  points: Vec<Point>,
                  side: Side,
                  from: &Shape,
                  to: &Shape|
     -> OgeomResult<Shape> {
        if let Some(edge) = given {
            return Ok(edge.clone());
        }
        let curve = through(&points, side)?;
        let domain = curve.domain();
        Ok(make_edge_between(model, curve, domain, from, to, tol)?.shape)
    };
    let bottom = border(model, shared[0], rows[0].clone(), Side::Row(0), c00, c10)?;
    let top_row = rows.len() - 1;
    let top = border(
        model,
        shared[1],
        rows[top_row].clone(),
        Side::Row(top_row),
        c01,
        c11,
    )?;
    let rail0 = border(model, shared[2], column(0), Side::Column(0), c00, c01)?;
    let rail1 = border(model, shared[3], column(last), Side::Column(last), c10, c11)?;

    // The loop runs across, up, back and down: counter-clockwise about the
    // normal it turns about, read from the whole border sampled in that
    // order. The first row's chord and the first column's are no guide: on
    // a strip starting from a corner's join row they can lie along one line.
    let border: Vec<Point> = rows[0]
        .iter()
        .copied()
        .chain(rows.iter().skip(1).map(|row| row[last]))
        .chain(rows[top_row].iter().rev().skip(1).copied())
        .chain(
            rows.iter()
                .rev()
                .skip(1)
                .take(top_row.saturating_sub(1))
                .map(|row| row[0]),
        )
        .collect();
    let turn = (0..border.len())
        .map(|i| (border[i] - border[0]).cross(border[(i + 1) % border.len()] - border[0]))
        .fold(Vector::new(0.0, 0.0, 0.0), |sum, v| sum + v);
    let normal = if turn.dot(plane.normal().vector()) >= 0.0 {
        plane.normal()
    } else {
        plane.normal().reversed()
    };
    let wound = Plane::through(plane.origin(), normal);
    let reach = rows
        .iter()
        .flatten()
        .map(|p| p.distance(plane.origin()))
        .fold(1.0_f64, f64::max)
        * 2.0;
    let surface: SurfaceGeometry =
        PlaneSurface::over(wound, (-reach, reach), (-reach, reach))?.into();
    let face = ogeom_algo::make_face_with_pcurves(
        model,
        surface.clone(),
        &[vec![
            bottom.clone(),
            rail1.clone(),
            top.reversed(),
            rail0.reversed(),
        ]],
        tol,
    )?
    .shape;
    let mid = rows[rows.len() / 2][last / 2];
    let natural_out = normal.vector().dot(mid - outward_hint) >= 0.0;
    let face = if natural_out == !hole {
        face
    } else {
        face.reversed()
    };
    Ok(SkinnedStrip {
        face,
        bottom,
        top,
        rail0,
        rail1,
        fitted: None,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use ogeom_geom::Surface as _;
    use ogeom_math::{ControlGrid, KnotVector, Weighted};

    /// A rational patch, cubic across `u` with knots inside, quadratic
    /// along `v`, its net and weights uneven.
    fn patch(tol: Tolerances) -> OgeomResult<ogeom_geom::BSplineSurface> {
        let (nu, nv) = (7_u32, 4_u32);
        let net = (0..nu)
            .flat_map(|i| {
                (0..nv).map(move |j| {
                    let (x, y) = (f64::from(i), f64::from(j));
                    let point = Point::new(x, y, (0.7 * x).sin() * (1.3 * y).cos() + 0.1 * x * y);
                    Weighted::new(point, 1.0 + 0.3 * (x + 2.0 * y).sin().abs(), tol)
                })
            })
            .collect::<OgeomResult<Vec<_>>>()?;
        let (nu, nv) = (nu as usize, nv as usize);
        ogeom_geom::BSplineSurface::rational(
            KnotVector::clamped_uniform(3, nu)?,
            KnotVector::clamped_uniform(2, nv)?,
            ControlGrid::new(net, nu, nv)?,
        )
    }

    #[test]
    fn pieces_of_a_patch_are_it_over_their_gaps_and_share_their_borders_exactly() -> OgeomResult<()>
    {
        let tol = Tolerances::millimetres();
        let surface = patch(tol)?;
        // A break at one of the patch's own knots (0.5) and two between.
        let ends = [0.0, 0.23, 0.5, 0.61, 1.0];
        let pieces = pieces_of_patch(&surface, &ends[1..4], tol)?;
        assert_eq!(pieces.len(), 4);
        let at = |n: u32| (0..=n).map(move |k| f64::from(k) / f64::from(n));
        for (k, piece) in pieces.iter().enumerate() {
            assert_eq!(piece.u_knots().domain(), (0.0, 1.0));
            let (lo, hi) = (ends[k], ends[k + 1]);
            let back = reversed_in_u(piece)?;
            for a in at(16) {
                for v in at(6) {
                    let want = surface.point_at(lo + a * (hi - lo), v, tol)?;
                    let got = piece.point_at(a, v, tol)?;
                    assert!(got.distance(want) <= 1e-12, "piece {k} at ({a}, {v})");
                    let turned = back.point_at(1.0 - a, v, tol)?;
                    assert!(turned.distance(want) <= 1e-12, "reversed {k} at ({a}, {v})");
                }
            }
        }
        // Neighbours' border rows are the same control points to the bit,
        // the middle pieces' far borders included.
        for pair in pieces.windows(2) {
            let (left, right) = (pair[0].grid(), pair[1].grid());
            let nv = left.v_count();
            let last = &left.points()[(left.u_count() - 1) * nv..];
            assert_eq!(last, &right.points()[..nv]);
        }
        Ok(())
    }
}
