//! Mass properties of a trimmed face, integrated in its own chart.
//!
//! A face is a region of its surface's `(u, v)` chart bounded by its
//! pcurves. Green's theorem turns the integral over that region into one
//! round its boundary:
//!
//! ```text
//! ∬ f du dv = ∮ F dv,   F(u, v) = ∫ f(s, v) ds from u_ref to u
//! ```
//!
//! so each quadrature node on a boundary loop carries an inner integral
//! along `u` from a fixed `u_ref` to the node (on a plane, from a line
//! through the face; see [`Base`]). Every sample of that inner
//! integral is a point of the surface with its `n dA` and a weight, which
//! is what the mass accumulators take: the region is never meshed and its
//! boundary is the exact pcurves, whatever surface and whatever trim.
//!
//! The surfaces taken are those whose integrands are trigonometric
//! polynomials or polynomials in the chart: the analytic ones, and lines
//! and conics swept or revolved. Panels break at a pcurve's knots and at
//! every quarter turn, where the ten-point Gauss rule integrates such an
//! integrand to rounding. A short boundary panel on an analytic surface
//! takes as few points as its error bound allows, and the inner integrals
//! there, exact on quarter turns, are summed once. Every other boundary
//! panel takes the ten-point Gauss and twenty-one-point Kronrod pair, along
//! it and, where the inner rule is not exact, across, and only the panels
//! whose two estimates miss are halved, along or across (Piessens et al.,
//! QUADPACK, 1983), until what the panels miss in all is below a part in a
//! million million of what the caller sums: a volume's flux integrands of
//! the volume and its moments, an area's also `|n dA|`. Near a fold of a
//! spline surface `|n|` dips almost to nothing between two nodes of an
//! inner panel, and no uniform split takes `|n dA|` there quickly: an
//! area's inner panel across such a dip is graded towards its bottom
//! instead.
//!
//! A loop may wrap a chart that closes, a band's rim running a whole turn
//! round, or step whole periods between pieces where the trim crosses the
//! join. Unrolled, the loop is continuous; a piece moved `n` periods along
//! `u` moves its inner integrals by `n` turns of the integrand, which the
//! integral up a chart column a period past `u_ref` gives, from the
//! chart's foot to where the step is taken. Between a band's two rims
//! those columns are the seam the band has no edge for. Where the chart
//! closes across the band too (a torus), the rims bound two strips, and the
//! face is the one its edges' senses name, whichever period each rim's
//! pcurve is stated in: the strip between the rims as stated is moved by
//! whole cells of the chart onto it, each cell a column a period wide up a
//! whole period. A loop wrapping the chart along both directions is not
//! taken. The surface's knot lines repeat every period, and panels break
//! at the copies too.
//!
//! A pcurve that lifts off its edge's own curve by more than a confusion
//! distance, while its neighbour across the edge runs along the curve,
//! would leave a slit in the boundary the divergence theorem closes over.
//! The strip between the lifted pcurve and the curve is integrated with
//! the face as a ruled surface, and a volume closes the strips' ends onto
//! the curves' ends at each corner, so the faces still close; an area
//! counts a strip as surface the face lacks, or takes it away where it
//! lies back over the face.

use core::f64::consts::FRAC_1_SQRT_2;
use std::sync::OnceLock;

use ogeom_core::{OgeomResult, Tolerances};
use ogeom_geom::{
    Curve, Curve2d as _, Curve3d as _, PlanarCurve, Surface as _, SurfaceGeometry,
    Transformable as _,
};
use ogeom_math::{Point, Point2, Vector, Vector2, gauss_kronrod_21_rule, gauss_legendre_rule};
use ogeom_topo::{EdgeRepr, Model, NodeData, Orientation, Shape};

/// One pcurve piece of a boundary loop, walked from `t0` to `t1` and moved
/// by `shift` in the chart: a whole number of periods where the walk
/// crossed a periodic surface's join.
#[derive(Clone)]
struct Segment {
    edge: Shape,
    curve: PlanarCurve,
    t0: f64,
    t1: f64,
    shift: Vector2,
    /// Whether the pcurve is read with its coordinates exchanged, on a
    /// chart read transposed (see [`transposed_chart`]).
    swapped: bool,
    /// The edge's own curve where the pcurve lifts off it by more than the
    /// edge states, for the strip between the two.
    ribbon: Option<Ribbon>,
}

/// An edge's curve, placed, which a piece's lifted pcurve runs beside
/// instead of along. The face's neighbour across the edge is bounded by the
/// curve, so the strip between the lifted pcurve and the curve is
/// integrated with the face as a ruled surface, each ruling from a point of
/// the lifted pcurve to its nearest point on the curve. The face, its
/// strips and its neighbours' then close: what is left open is a gap no
/// wider than the strip at each end of it.
#[derive(Clone)]
struct Ribbon {
    curve: Curve,
    range: (f64, f64),
    /// The curve's parameter at the piece's start and end, the guesses the
    /// nearest points are sought from.
    ends: (f64, f64),
    /// How far the piece was found to stand off the curve at most.
    reach: f64,
    /// How far a nearest point may lie before it is taken for a wrong one.
    limit: f64,
    /// Whether an area counts the strip: where the neighbour across the
    /// edge is bounded by another curve than the piece, a curve with a
    /// closed form it stands off by more than a hundred confusion
    /// distances or any curve past what the edge states. A fitted curve's
    /// own pieces within its tolerance bound the face as they lie, and the
    /// strip, standing up from the surface as much as lying in it, is
    /// counted by the volume alone, which needs it closed.
    area: bool,
    /// The curve's parameter nearest the lifted piece at [`FEET`] even
    /// shares of the piece and its ends, each sought from the last, so a
    /// nearest point is sought from where the strip's feet run and does
    /// not jump to another stretch of the curve passing as near.
    feet: Vec<f64>,
    /// The piece's parameters where the feet cross one of the curve's
    /// knots or come to rest at one of its ends: there the strip's
    /// integrand changes piece, and the panels break.
    breaks: Vec<f64>,
    /// The strip's lobes in walking order, each as the piece's parameter
    /// where it ends and whether it lies back over the face, which then
    /// counts its area already: an area takes such a lobe away, and adds
    /// one lying out past the face's edge or standing up from it. A lobe
    /// ends where the piece crosses the curve and the rulings turn round,
    /// or where their feet come to rest at an end of the curve; the last
    /// ends with the piece. Read for an area only, the first time one is
    /// asked; a volume takes the strip's `n dA` the same way either side.
    lobes: OnceLock<Vec<(f64, bool)>>,
}

/// How many even steps along a piece its strip's feet are traced at.
const FEET: u32 = 64;

impl Ribbon {
    /// Where to seek the nearest point from at `share` of the piece: read
    /// off the traced feet.
    fn guess(&self, share: f64) -> f64 {
        let last = self.feet.len().saturating_sub(1);
        if last == 0 {
            return self.ends.0 + (self.ends.1 - self.ends.0) * share;
        }
        let x = share.clamp(0.0, 1.0) * f64::from(FEET);
        // `x` lies in `[0, FEET]`, so its floor is a valid index.
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let k = (x.floor() as usize).min(last - 1);
        #[allow(clippy::cast_precision_loss)]
        let f = x - k as f64;
        self.feet[k] + (self.feet[k + 1] - self.feet[k]) * f
    }

    /// The curve's parameter nearest `at`, by Newton's method from `guess`,
    /// held to the curve's range.
    fn foot(&self, at: Point, guess: f64, tol: Tolerances) -> OgeomResult<f64> {
        foot_on(&self.curve, self.range, at, guess, tol)
    }

    /// Traces [`Ribbon::feet`] along a piece, each foot sought from the
    /// last ones carried on, or from the curve's nearest sample where that
    /// lands further than twice `seen`, the widest gap sampled so far; and
    /// finds [`Ribbon::breaks`]. Returns how far the piece stands off the
    /// curve at most, or `None` where it stands further than `widest`.
    fn trace(
        &mut self,
        placed: &SurfaceGeometry,
        segment: &Segment,
        seen: f64,
        widest: f64,
        tol: Tolerances,
    ) -> OgeomResult<Option<f64>> {
        let lifted = |share: f64| -> OgeomResult<Point> {
            let t = segment.t0 + (segment.t1 - segment.t0) * share;
            let (at, _) = segment.at(t, tol)?;
            let at = into_domain(placed, at);
            placed.point_at(at.x, at.y, tol)
        };
        let off = |tau: f64, point: Point| -> OgeomResult<f64> {
            Ok(self.curve.point_at(tau, tol)?.distance(point))
        };
        let mut feet: Vec<f64> = Vec::with_capacity(FEET as usize + 1);
        let mut points = Vec::with_capacity(FEET as usize + 1);
        let mut reach: f64 = 0.0;
        for k in 0..=FEET {
            let point = lifted(f64::from(k) / f64::from(FEET))?;
            let guess = match feet.as_slice() {
                [] => self.ends.0,
                [one] => *one,
                [.., a, b] => 2.0 * b - a,
            };
            let mut tau = self.foot(point, guess, tol)?;
            let mut gap = off(tau, point)?;
            if gap > 2.0 * seen.max(reach) {
                let (from, _) = nearest_on(&self.curve, self.range, point, tol)?;
                tau = self.foot(point, from, tol)?;
                gap = off(tau, point)?;
            }
            if gap > widest {
                return Ok(None);
            }
            reach = reach.max(gap);
            feet.push(tau);
            points.push(point);
        }
        // Where the feet pass a knot `kappa` of the curve, or leave or come
        // to rest at an end of its range: the piece's point there lies on
        // the plane through the curve's point at `kappa` square to it.
        let (lo, hi) = (
            self.range.0.min(self.range.1),
            self.range.0.max(self.range.1),
        );
        let mut marks = spline_knots(&self.curve).unwrap_or_default();
        marks.retain(|k| *k > lo && *k < hi);
        marks.extend([lo, hi]);
        let mut breaks = Vec::new();
        for kappa in marks {
            let d = self.curve.derivatives_at(kappa, 1, tol)?;
            let (base, tangent) = (Point::ORIGIN + d[0], d[1]);
            let side = |tau: f64| {
                if tau == kappa {
                    0.0
                } else {
                    (tau - kappa).signum()
                }
            };
            for k in 0..FEET as usize {
                if side(feet[k]) == side(feet[k + 1]) {
                    continue;
                }
                let plane = |point: Point| (point - base).dot(tangent);
                #[allow(clippy::cast_precision_loss)]
                let (mut a, mut b) = (k as f64 / f64::from(FEET), (k + 1) as f64 / f64::from(FEET));
                let (mut fa, mut fb) = (plane(points[k]), plane(points[k + 1]));
                if fa * fb > 0.0 {
                    continue;
                }
                // Regula falsi, the end held twice in a row halved.
                let mut held = 0i8;
                for _ in 0..60 {
                    if fa == fb || b - a <= 1e-15 {
                        break;
                    }
                    let c = (a * fb - b * fa) / (fb - fa);
                    let fc = plane(lifted(c)?);
                    if fc == 0.0 {
                        (a, b) = (c, c);
                        break;
                    }
                    if fc * fa < 0.0 {
                        (b, fb) = (c, fc);
                        if held == -1 {
                            fa *= 0.5;
                        }
                        held = -1;
                    } else {
                        (a, fa) = (c, fc);
                        if held == 1 {
                            fb *= 0.5;
                        }
                        held = 1;
                    }
                }
                breaks.push(segment.t0 + (segment.t1 - segment.t0) * f64::midpoint(a, b));
            }
        }
        self.feet = feet;
        self.breaks = breaks;
        Ok(Some(reach))
    }

    /// The point of the curve nearest `at`, the curve's tangent there, how
    /// fast that point moves along the curve as `at` moves by `moving`, and
    /// whether it is held at an end of the edge's range, where it stands
    /// still. `guess` starts the search.
    fn nearest(
        &self,
        at: Point,
        moving: Vector,
        guess: f64,
        tol: Tolerances,
    ) -> OgeomResult<(Point, Vector, f64, bool)> {
        let (lo, hi) = (
            self.range.0.min(self.range.1),
            self.range.0.max(self.range.1),
        );
        let tau = self.foot(at, guess, tol)?;
        let d = self.curve.derivatives_at(tau, 2, tol)?;
        let point = Point::ORIGIN + d[0];
        if point.distance(at) > self.limit {
            ogeom_core::ogeom_bail!(
                NotDone,
                "a boundary point found no nearest point on its edge's curve"
            );
        }
        let slope = d[1].dot(d[1]) + (point - at).dot(d[2]);
        let held = tau <= lo || tau >= hi;
        // Differentiating `(C(tau) - at) . C'(tau) = 0` along the piece.
        let rate = if held || slope <= 0.0 {
            0.0
        } else {
            moving.dot(d[1]) / slope
        };
        Ok((point, d[1], rate, held))
    }
}

/// The parameter of `curve` over `range` nearest `at`, by Newton's method
/// from `guess`, held to the range.
fn foot_on(
    curve: &Curve,
    range: (f64, f64),
    at: Point,
    guess: f64,
    tol: Tolerances,
) -> OgeomResult<f64> {
    let (lo, hi) = (range.0.min(range.1), range.0.max(range.1));
    let mut tau = guess.clamp(lo, hi);
    for _ in 0..30 {
        let d = curve.derivatives_at(tau, 2, tol)?;
        let off = (Point::ORIGIN + d[0]) - at;
        let slope = d[1].dot(d[1]) + off.dot(d[2]);
        if slope <= 0.0 {
            break;
        }
        let next = (tau - off.dot(d[1]) / slope).clamp(lo, hi);
        let moved = (next - tau).abs();
        tau = next;
        if moved <= 1e-15 * (1.0 + tau.abs()) {
            break;
        }
    }
    Ok(tau)
}

impl Segment {
    fn at(&self, t: f64, tol: Tolerances) -> OgeomResult<(Point2, Vector2)> {
        let d = self.curve.derivatives_at(t, 1, tol)?;
        let (at, along) = if self.swapped {
            (swap(d[0]), swap(d[1]))
        } else {
            (d[0], d[1])
        };
        Ok((Point2::ORIGIN + at + self.shift, along))
    }
}

/// A face as its surface and the closed chart loops that bound it, each
/// with the sign that makes its enclosed region count positive for the
/// face's outer boundary and negative for a hole.
#[derive(Clone)]
pub(crate) struct ChartFace {
    /// The surface placed as the face is less the placement's scale, which
    /// `split` applies to every sample.
    surface: SurfaceGeometry,
    split: Split,
    loops: Vec<(Vec<Segment>, f64)>,
    /// The face's orientation: `-1` where it uses its surface reversed.
    sign: f64,
    /// Where the inner integrals start.
    base: Base,
    /// Whether the chart is read transposed (see [`transposed_chart`]):
    /// its `u` is a spline's parameter with few knot lines, not an angle,
    /// and an inner integral is cut at those lines only.
    swapped: bool,
    /// The chart's size, for weighing a miss against it.
    scale: f64,
    /// What the surface's evaluation adds to its point beside the point
    /// itself: its frame's distance from the origin and its radii (see
    /// [`reach_of_surface`]).
    reach: f64,
    /// The surface's own knot lines in `u` and in `v`, where panels break:
    /// read once, not once per inner integral.
    knot_lines: (Vec<f64>, Vec<f64>),
    /// What the chart closes over in each direction, or zero: the knot
    /// lines repeat every period.
    periods: Vector2,
    /// Whether the face is a band whose region the edges' senses chose
    /// between two (see [`regions_of`]).
    sensed: bool,
    /// The straight chart steps closing each junction where one piece ends
    /// short of where the next begins, as their start, their step and their
    /// loop's sign. A fitted pcurve may end anywhere within its edge's
    /// tolerance of the vertex, and an open loop's integral depends on
    /// where the inner integrals start: a step of `dv` costs the strip from
    /// the start across, the chart's whole width on a face wrapping round its
    /// axis. Closed by these steps, every loop measures the region it
    /// bounds wherever they start.
    bridges: Vec<(Point2, Vector2, f64)>,
    /// Where a piece with a strip meets the next, the polygon closing the
    /// strips' ends onto the curves' ends (see [`corner`]), and the sign
    /// its loop counts with.
    corners: Vec<(Vec<Point>, f64)>,
}

/// A face's chart loops, or `None` where they cannot be had exactly: a
/// surface whose integrand is not a trigonometric polynomial, an edge
/// without a pcurve on the face or whose pcurve strays from it further than
/// [`BESIDE`] allows, or a loop whose pieces do not meet.
pub(crate) fn chart_face(model: &Model, face: &Shape, tol: Tolerances) -> Option<ChartFace> {
    loops_of(model, face, tol).ok().flatten()
}

/// Whether a surface's integrands are trigonometric polynomials in its
/// chart, or polynomials: the analytic surfaces, and a line or conic swept
/// or revolved. A spline's are neither, and a rule that integrates them to
/// rounding costs more than the mesh.
fn integrable(surface: &SurfaceGeometry) -> bool {
    fn conic(curve: &Curve) -> bool {
        match curve {
            Curve::Line(_)
            | Curve::Circle(_)
            | Curve::Ellipse(_)
            | Curve::Hyperbola(_)
            | Curve::Parabola(_) => true,
            Curve::Trimmed(trimmed) => conic(trimmed.basis()),
            _ => false,
        }
    }
    match surface {
        SurfaceGeometry::Plane(_)
        | SurfaceGeometry::Cylinder(_)
        | SurfaceGeometry::Cone(_)
        | SurfaceGeometry::Sphere(_)
        | SurfaceGeometry::Torus(_) => true,
        // A spline, and a spline curve swept or revolved, is a polynomial
        // (or rational) piece by knot span: taken with the panels broken
        // at its knots.
        SurfaceGeometry::BSpline(_) => true,
        SurfaceGeometry::Extrusion(e) => conic(e.curve()) || spline_knots(e.curve()).is_some(),
        SurfaceGeometry::Revolution(r) => conic(r.curve()) || spline_knots(r.curve()).is_some(),
        _ => false,
    }
}

/// A spline curve's distinct knots, through a trim.
fn spline_knots(curve: &Curve) -> Option<Vec<f64>> {
    match curve {
        Curve::BSpline(b) => Some(b.knots().distinct().into_iter().map(|(k, _)| k).collect()),
        Curve::Trimmed(t) => spline_knots(t.basis()),
        _ => None,
    }
}

/// Where a surface's integrand changes piece: its knot lines in `u` and
/// in `v`.
fn knot_lines(surface: &SurfaceGeometry) -> (Vec<f64>, Vec<f64>) {
    let distinct = |k: &ogeom_math::KnotVector| -> Vec<f64> {
        k.distinct().into_iter().map(|(x, _)| x).collect()
    };
    match surface {
        SurfaceGeometry::BSpline(b) => (distinct(b.u_knots()), distinct(b.v_knots())),
        SurfaceGeometry::Extrusion(e) => (spline_knots(e.curve()).unwrap_or_default(), Vec::new()),
        SurfaceGeometry::Revolution(r) => (Vec::new(), spline_knots(r.curve()).unwrap_or_default()),
        _ => (Vec::new(), Vec::new()),
    }
}

/// `v` with its two coordinates exchanged.
const fn swap(v: Vector2) -> Vector2 {
    Vector2::new(v.y, v.x)
}

/// How many knot lines along `u` a spline's chart must have before it is
/// read transposed.
const TRANSPOSE_LINES: usize = 16;

/// How many times its knot lines along `v` those along `u` must outnumber
/// before a spline's chart is read transposed.
const TRANSPOSE_RATIO: usize = 2;

/// `surface` with `u` and `v` exchanged, the same points at the same
/// parameters, where its knot lines along `u` far outnumber those along
/// `v`; `None` otherwise. An inner integral runs along `u` and is cut at
/// every knot line it crosses, and the boundary's panels break at every
/// knot line too, so a face crossing `m` lines along `u` costs about `m`
/// squared inner panels read as it stands and `m` times the lines along
/// `v` read transposed.
///
/// A spline patch is transposed as it is. A spline profile swept along a
/// line is first written as the patch it is, of degree one along the
/// sweep, its two rows of poles at the ends of `rows`, the stretch of the
/// sweep the face takes (see [`transposed_stretch`]). The patch stands for
/// the sweep moved back along itself by `from`: each pole of a row is the
/// profile's pole plus the direction times the row's parameter less
/// `from`. With `from` the face's own `v`, and the face carried forward by
/// as much, every pole is of the profile's size plus a step no longer than
/// the face's stretch padded, whatever the face's distance along the
/// sweep, and so are the derivatives made of them. Written at the ends of
/// a reader's window, a thousand million along, each pole would hold the
/// profile only to its rounding there; and written where the face stands
/// a long way along, the profile's derivative would round to that
/// distance.
fn transposed_chart(
    surface: &SurfaceGeometry,
    rows: (f64, f64),
    from: f64,
) -> Option<SurfaceGeometry> {
    if !transposes(surface) {
        return None;
    }
    match surface {
        SurfaceGeometry::BSpline(patch) => ogeom_geom::BSplineSurface::rational(
            patch.v_knots().clone(),
            patch.u_knots().clone(),
            patch.grid().transposed(),
        )
        .ok()
        .map(SurfaceGeometry::BSpline),
        SurfaceGeometry::Extrusion(extrusion) => {
            let Curve::BSpline(profile) = extrusion.curve() else {
                return None;
            };
            if profile.is_periodic() {
                return None;
            }
            let (e0, e1) = rows;
            if e0 >= e1 || e0.is_nan() || e1.is_nan() || !from.is_finite() {
                return None;
            }
            let d = extrusion.direction().vector();
            let mut net = Vec::with_capacity(2 * profile.control_points().len());
            for e in [e0, e1] {
                net.extend(
                    profile
                        .control_points()
                        .iter()
                        .map(|c| ogeom_math::Weighted {
                            scaled: c.scaled + d * (c.weight * (e - from)),
                            weight: c.weight,
                        }),
                );
            }
            let grid = ogeom_math::ControlGrid::new(net, 2, profile.control_points().len()).ok()?;
            let across = ogeom_math::KnotVector::new(vec![e0, e0, e1, e1], 1).ok()?;
            ogeom_geom::BSplineSurface::rational(across, profile.knots().clone(), grid)
                .ok()
                .map(SurfaceGeometry::BSpline)
        }
        _ => None,
    }
}

/// Whether `surface`'s knot lines along `u` far outnumber those along `v`
/// (see [`transposed_chart`]).
fn transposes(surface: &SurfaceGeometry) -> bool {
    let (u, v) = knot_lines(surface);
    u.len() >= TRANSPOSE_LINES && u.len() > TRANSPOSE_RATIO * v.len().max(2)
}

/// The least and greatest of the coordinate `pick` reads of `curve` over
/// `range`, or a span holding them: a line's ends, a conic's centre less
/// and plus its greatest radius, a spline's control hull, a trig curve's
/// affine part's ends over the raw parameters `range` reads (reversed
/// where the curve is) widened by its amplitude. `None` for a curve none
/// of these bounds.
fn extent(
    curve: &PlanarCurve,
    range: (f64, f64),
    pick: fn(Vector2) -> f64,
    tol: Tolerances,
) -> Option<(f64, f64)> {
    let straight = |c: &PlanarCurve| match c {
        PlanarCurve::Line(_) => true,
        PlanarCurve::Trimmed(t) => matches!(t.basis(), PlanarCurve::Line(_)),
        _ => false,
    };
    let around = |centre: Point2, r: f64| {
        let y = pick(centre.to_vector());
        Some((y - r, y + r))
    };
    match curve {
        c if straight(c) => {
            let a = pick(c.derivatives_at(range.0, 0, tol).ok()?[0]);
            let b = pick(c.derivatives_at(range.1, 0, tol).ok()?[0]);
            Some((a.min(b), a.max(b)))
        }
        PlanarCurve::Circle(c) => around(c.circle().centre(), c.circle().radius()),
        PlanarCurve::Ellipse(e) => around(e.ellipse().centre(), e.ellipse().major_radius()),
        PlanarCurve::BSpline(b) => {
            b.control_points()
                .iter()
                .try_fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), c| {
                    let y = pick(c.scaled.to_vector()) / c.weight;
                    (c.weight > 0.0).then_some((lo.min(y), hi.max(y)))
                })
        }
        PlanarCurve::Trimmed(t) => extent(t.basis(), t.basis().domain(), pick, tol),
        PlanarCurve::Offset(o) => {
            let (lo, hi) = extent(o.basis(), o.basis().domain(), pick, tol)?;
            let r = o.distance().abs();
            Some((lo - r, hi + r))
        }
        PlanarCurve::Trig(t) => {
            // A reversed trig curve reads its raw parts at `d0 + d1 - u`.
            let (d0, d1) = t.domain();
            let (a, b) = if t.is_reversed() {
                (d0 + d1 - range.1, d0 + d1 - range.0)
            } else {
                range
            };
            let affine = |s: f64| pick(t.constant().to_vector()) + pick(t.linear()) * s;
            let (lo, hi) = (affine(a).min(affine(b)), affine(a).max(affine(b)));
            let r = pick(t.cosine()).abs() + pick(t.sine()).abs();
            Some((lo - r, hi + r))
        }
        _ => None,
    }
    .filter(|(lo, hi)| lo.is_finite() && hi.is_finite())
}

/// The chart box a face's pcurves stay inside (see [`extent`]), and its
/// edges' greatest tolerance; `None` where a pcurve cannot be bounded.
fn chart_box(
    model: &Model,
    face: &Shape,
    surface: ogeom_topo::SurfaceId,
    tol: Tolerances,
) -> OgeomResult<Option<(Point2, Point2, f64)>> {
    let (mut lo, mut hi, mut slack) = (
        Point2::new(f64::INFINITY, f64::INFINITY),
        Point2::new(f64::NEG_INFINITY, f64::NEG_INFINITY),
        0.0_f64,
    );
    for wire in model.ordered_children_of(face)? {
        for edge in model.ordered_children_of(&wire)? {
            let Some(data) = model.node(&edge).and_then(|n| n.data().as_edge()) else {
                return Ok(None);
            };
            let (ids, range) = match data.pcurve_for(surface, edge.location()) {
                Some(EdgeRepr::PCurve { curve, range, .. }) => (vec![*curve], *range),
                Some(EdgeRepr::Seam {
                    forward,
                    reversed,
                    range,
                    ..
                }) => (vec![*forward, *reversed], *range),
                _ => return Ok(None),
            };
            slack = slack.max(data.tolerance.get());
            for id in ids {
                let Some(curve) = model.geometry().pcurve(id) else {
                    return Ok(None);
                };
                let (Some(x), Some(y)) = (
                    extent(curve, range, |p| p.x, tol),
                    extent(curve, range, |p| p.y, tol),
                ) else {
                    return Ok(None);
                };
                lo = Point2::new(lo.x.min(x.0), lo.y.min(y.0));
                hi = Point2::new(hi.x.max(x.1), hi.y.max(y.1));
            }
        }
    }
    Ok((lo.x <= hi.x && lo.y <= hi.y).then_some((lo, hi, slack)))
}

/// How many times its own extent a face may stand from zero along the
/// parameter a transposed chart integrates across before the chart is not
/// transposed, unless the chart as it stands integrates across a parameter
/// standing as far.
const TRANSPOSE_REACH: f64 = 64.0;

/// How many times the size of its profile a swept patch's rows may stand
/// apart along the sweep: the poles of each row carry the profile and the
/// row's distance, so the derivative across the profile rounds to `eps`
/// times that distance.
const TRANSPOSE_SLENDER: f64 = 1024.0;

/// The size of the box holding a swept spline's own poles; `None` for any
/// other surface.
fn profile_size(surface: &SurfaceGeometry) -> Option<f64> {
    let SurfaceGeometry::Extrusion(sweep) = surface else {
        return None;
    };
    let ogeom_geom::Curve::BSpline(profile) = sweep.curve() else {
        return None;
    };
    let poles: Vec<Point> = profile
        .control_points()
        .iter()
        .map(|c| Point::from_vector(c.scaled.to_vector() / c.weight))
        .collect();
    Some(ogeom_math::Aabb::of_points(&poles).diagonal())
}

/// Where a face inside the chart box `lo`, `hi` with edges of tolerance up
/// to `slack` is read on a transposed chart: `Some` of the stretch along
/// `v` a swept spline's patch is written over, `None` where the chart is
/// read as it stands.
///
/// An inner integral runs from a reference to each point of the boundary,
/// and its length is the difference of their parameters, each rounded to
/// its own size: a face standing far from zero along the parameter the
/// inner integrals run along is integrated to `eps` times its distance
/// over its extent. Transposed, they run along what was `v`, so a chart is
/// transposed only where `v` stands no further from zero, against the
/// face's extent along it, than `u` does, or than [`TRANSPOSE_REACH`]
/// extents. The stretch is the face's along `v`, padded each way by its
/// width and twice the edges' greatest tolerance, so that every parameter
/// the chart reads (a pcurve's point, an edge's foot on the surface, a
/// sample between them) lies inside. A sweep, its `profile` the size
/// [`profile_size`] gives, is transposed only where its stretch is at most
/// [`TRANSPOSE_SLENDER`] times that.
fn transposed_stretch(
    lo: Point2,
    hi: Point2,
    slack: f64,
    profile: Option<f64>,
) -> Option<(f64, f64)> {
    let reach = |a: f64, b: f64| a.abs().max(b.abs()) / (b - a);
    let (across, along) = (reach(lo.x, hi.x), reach(lo.y, hi.y));
    let pad = (hi.y - lo.y) + 2.0 * slack;
    let rows = (lo.y - pad, hi.y + pad);
    let slender = profile.is_some_and(|size| rows.1 - rows.0 > TRANSPOSE_SLENDER * size);
    (lo.y < hi.y && along <= across.max(TRANSPOSE_REACH) && pad.is_finite() && !slender)
        .then_some(rows)
}

/// The sizes an analytic surface's evaluation sums beside its point: its
/// frame's origin and its radii, each standing to its own rounding. A
/// spline's point is a convex sum of its poles near the face, which the
/// point's own size stands for, and so is a curve swept or revolved.
fn reach_of_surface(surface: &SurfaceGeometry) -> f64 {
    let at = |p: Point| p.to_vector().magnitude();
    match surface {
        SurfaceGeometry::Plane(s) => at(s.plane().frame().origin()),
        SurfaceGeometry::Cylinder(s) => at(s.cylinder().frame().origin()) + s.cylinder().radius(),
        SurfaceGeometry::Cone(s) => at(s.cone().frame().origin()) + s.cone().reference_radius(),
        SurfaceGeometry::Sphere(s) => at(s.sphere().centre()) + s.sphere().radius(),
        SurfaceGeometry::Torus(s) => {
            let torus = s.torus();
            at(torus.centre()) + torus.major_radius() + torus.minor_radius()
        }
        _ => 0.0,
    }
}

fn loops_of(model: &Model, face: &Shape, tol: Tolerances) -> OgeomResult<Option<ChartFace>> {
    let Some(NodeData::Face(data)) = model.node(face).map(|n| n.data()) else {
        return Ok(None);
    };
    let Some(surface) = model.geometry().surface(data.surface) else {
        return Ok(None);
    };
    if !integrable(surface) {
        return Ok(None);
    }
    let Some(walked) = walked(model, face, true, true, tol)? else {
        return Ok(None);
    };
    // The placed chart, which is the surface's, or its transposed.
    let (u0, u1) = walked.placed.domain().0;
    let u_ref = if walked.placed.is_periodic_u() {
        walked.lo.x
    } else {
        walked.lo.x.clamp(u0, u1)
    };
    let base = base_of(&walked.placed, &walked.loops, u_ref, tol)?;
    let knot_lines = knot_lines(&walked.placed);
    let Walked {
        placed,
        swapped,
        split,
        loops,
        wholes,
        periods,
        turns,
        cells,
        sensed,
        lo,
        scale,
    } = walked;
    let mut bridges = Vec::new();
    // The columns up the chart a turn or a cell asks for, which run as far
    // as a whole period, where a junction's step spans only what the
    // junction leaves open.
    let mut columns = Vec::new();
    for (((segments, region), turns), whole) in loops.iter().zip(&turns).zip(&wholes) {
        for (k, segment) in segments.iter().enumerate() {
            let next = &segments[(k + 1) % segments.len()];
            let (end, _) = segment.at(segment.t1, tol)?;
            let (start, _) = next.at(next.t0, tol)?;
            // A loop wrapping a closed chart closes whole periods from
            // where it began; only what is left over is a step.
            let step = start - end - whole[k];
            if step.y != 0.0 {
                bridges.push((end, step, *region));
            }
        }
        // Unrolled, a junction stepping `n` periods along `u` at `v` moves
        // every piece after it `n` periods over, which moves its inner
        // integrals by `n` whole turns of the integrand along `u`: summed
        // over the pieces, `n` turns integrated up `v` from `lo.y` to the
        // junction. That is the integral up a chart column a period past
        // `u_ref`, where the inner integral is the whole turn, `n` times.
        // A band's two rims wrap opposite ways, and their columns together
        // run from one rim to the other: the seam the band has no edge for.
        for &(v, n) in turns {
            if v != lo.y {
                columns.push((
                    Point2::new(u_ref + periods.x, lo.y),
                    Vector2::new(0.0, v - lo.y),
                    region * n,
                ));
            }
        }
    }
    // A band's strip whole cells of the chart past its rims as they stand
    // (see [`regions_of`]): the integrand's own cell, a column a period
    // wide up a whole period from the chart's foot, that many times.
    if cells != 0.0 {
        columns.push((
            Point2::new(u_ref + periods.x, lo.y),
            Vector2::new(0.0, periods.y),
            cells,
        ));
    }
    bridges.extend(panels_of_bridges(
        &placed,
        &columns,
        &knot_lines.1,
        periods.y,
    )?);
    let sign = split.handedness()
        * if (face.orientation() == Orientation::Reversed) != swapped {
            -1.0
        } else {
            1.0
        };
    let mut corners = Vec::new();
    for ((segments, region), whole) in loops.iter().zip(&wholes) {
        for (k, segment) in segments.iter().enumerate() {
            let next = &segments[(k + 1) % segments.len()];
            if let Some(polygon) = corner(&placed, segment, next, whole[k], tol) {
                corners.push((polygon, sign * region));
            }
        }
    }
    Ok(Some(ChartFace {
        reach: reach_of_surface(&placed),
        knot_lines,
        periods,
        sensed,
        bridges,
        corners,
        surface: placed,
        loops,
        sign,
        base,
        swapped,
        scale,
        split,
    }))
}

/// The line of the chart the inner integrals start from: `u = u_ref +
/// slope (v - v_ref)`.
///
/// Green's theorem holds for any such start, `F(u, v)` being the integral
/// along `u` from the line to `(u, v)`, whose derivative in `u` is the
/// integrand wherever the line stands. What the start changes is how much
/// chart the inner integrals sweep: a long face lying across the chart's
/// axes, a strip `L` long and `w` wide at an angle, sweeps strips up to
/// `L` long from a fixed `u`, some `L^2` of chart that cancels down to the
/// face's `L w`, and each sample's rounding, `eps L` in a chart of size
/// `L`, comes back amplified by `L / w` in the sum. Started from the
/// face's own long direction, the strips are as wide as the face.
///
/// Only a plane leans its start: its integrand is a polynomial in the
/// chart, and so is `F` started from a line, of the same degree. On any
/// other surface the start stands at a fixed `u`, where a closed chart's
/// whole turns are counted from.
#[derive(Clone, Copy)]
struct Base {
    u_ref: f64,
    slope: f64,
    v_ref: f64,
}

impl Base {
    /// The start of the inner integral at `v`.
    fn at(&self, v: f64) -> f64 {
        if self.slope == 0.0 {
            self.u_ref
        } else {
            self.u_ref + self.slope * (v - self.v_ref)
        }
    }
}

/// Where the inner integrals of a face bounded by `loops` start: at
/// `u_ref`, or on a plane along the line through the face's boundary that
/// `u` follows best over `v` (the least-squares fit of `u` on `v`, each
/// stretch weighted by how far it climbs in `v`), kept inside the chart's
/// box, where that line sweeps less than half the chart a fixed start
/// does. Either start is exact; the one sweeping less rounds less.
fn base_of(
    placed: &SurfaceGeometry,
    loops: &[(Vec<Segment>, f64)],
    u_ref: f64,
    tol: Tolerances,
) -> OgeomResult<Base> {
    let fixed = Base {
        u_ref,
        slope: 0.0,
        v_ref: 0.0,
    };
    if !matches!(placed, SurfaceGeometry::Plane(_)) {
        return Ok(fixed);
    }
    // Each stretch between points eight to a piece, as its middle and how
    // far it climbs in `v`.
    let mut stretches = Vec::new();
    let (mut lo, mut hi) = (
        Point2::new(f64::INFINITY, f64::INFINITY),
        Point2::new(f64::NEG_INFINITY, f64::NEG_INFINITY),
    );
    for segment in loops.iter().flat_map(|(segments, _)| segments) {
        let mut last: Option<Point2> = None;
        for k in 0..=8 {
            let t = segment.t0 + (segment.t1 - segment.t0) * f64::from(k) / 8.0;
            let (p, _) = segment.at(t, tol)?;
            lo = Point2::new(lo.x.min(p.x), lo.y.min(p.y));
            hi = Point2::new(hi.x.max(p.x), hi.y.max(p.y));
            if let Some(q) = last.replace(p) {
                stretches.push((
                    Point2::new(f64::midpoint(p.x, q.x), f64::midpoint(p.y, q.y)),
                    (p.y - q.y).abs(),
                ));
            }
        }
    }
    let weight: f64 = stretches.iter().map(|(_, w)| w).sum();
    if weight <= 0.0 || !weight.is_finite() {
        return Ok(fixed);
    }
    let mean =
        |f: &dyn Fn(Point2) -> f64| stretches.iter().map(|&(p, w)| f(p) * w).sum::<f64>() / weight;
    let (u_mean, v_mean) = (mean(&|p| p.x), mean(&|p| p.y));
    let spread = mean(&|p| (p.y - v_mean) * (p.y - v_mean));
    if spread <= 0.0 || spread.is_nan() {
        return Ok(fixed);
    }
    let mut slope = mean(&|p| (p.x - u_mean) * (p.y - v_mean)) / spread;
    // Kept inside the box over its height, where the chart's size bounds
    // the integrand (see [`ChartFace::outer_order`]).
    for end in [lo.y, hi.y] {
        let climb = end - v_mean;
        if climb != 0.0 {
            let (a, b) = ((lo.x - u_mean) / climb, (hi.x - u_mean) / climb);
            slope = slope.clamp(a.min(b), a.max(b));
        }
    }
    if !slope.is_finite() || slope == 0.0 {
        return Ok(fixed);
    }
    let leaning = Base {
        u_ref: u_mean,
        slope,
        v_ref: v_mean,
    };
    let swept = |base: &Base| -> f64 {
        stretches
            .iter()
            .map(|&(p, w)| (p.x - base.at(p.y)).abs() * w)
            .sum()
    };
    Ok(if swept(&leaning) < 0.5 * swept(&fixed) {
        leaning
    } else {
        fixed
    })
}

/// `bridges`, each a column straight up the chart from its start with its
/// weight, cut where its integrand changes piece: at every quarter turn
/// across `v` where `v` may be an angle (see [`quarter_turns`]), and where
/// it crosses one of the surface's knot lines across `v`, `v_lines`, or
/// their copies every `v_period` where the chart closes. On a plane, a
/// cylinder, a cone and an extrusion `v` is a length the integrand is a
/// polynomial of low degree in, which one ten-point panel takes exactly at
/// any height. The ten-point rule integrates each cut to rounding where it
/// does a boundary piece's panel.
fn panels_of_bridges(
    placed: &SurfaceGeometry,
    bridges: &[(Point2, Vector2, f64)],
    v_lines: &[f64],
    v_period: f64,
) -> OgeomResult<Vec<(Point2, Vector2, f64)>> {
    let mut out = Vec::with_capacity(bridges.len());
    for &(start, step, weight) in bridges {
        let mut cuts = vec![0.0, 1.0];
        if !matches!(
            placed,
            SurfaceGeometry::Plane(_)
                | SurfaceGeometry::Cylinder(_)
                | SurfaceGeometry::Cone(_)
                | SurfaceGeometry::Extrusion(_)
        ) {
            let pieces = quarter_turns(step.y, v_period)?;
            cuts.extend((1..pieces).map(|k| f64::from(k) / f64::from(pieces)));
        }
        let (a, b) = (start.y.min(start.y + step.y), start.y.max(start.y + step.y));
        cuts.extend(
            lines_between(v_lines, v_period, a, b)?
                .into_iter()
                .map(|line| (line - start.y) / step.y),
        );
        cuts.sort_by(f64::total_cmp);
        cuts.dedup();
        for pair in cuts.windows(2) {
            out.push((start + step * pair[0], step * (pair[1] - pair[0]), weight));
        }
    }
    Ok(out)
}

/// The polygon closing a face's boundary where `segment` meets `next`,
/// across the whole periods `whole` the junction is closed over, and
/// either has a strip, or `None` where neither has one.
///
/// Walked as the face's boundary runs, the strips end in rulings from the
/// lifted pieces' ends to their feet on the curves, and the face's own
/// boundary steps from one lifted end to the other; the neighbours across
/// the two edges end on the curves' own ends instead. The polygon runs
/// from the first strip's last foot along its curve to the curve's end, on
/// to the next curve's start and along it to the next strip's first foot,
/// then back up that ruling, across the step and down the first ruling.
/// Integrated with the face it leaves the face ending on the curves' ends,
/// as its neighbours do. A piece without a strip lies along its curve and
/// stands for it, its lifted end for the curve's end.
fn corner(
    placed: &SurfaceGeometry,
    segment: &Segment,
    next: &Segment,
    whole: Vector2,
    tol: Tolerances,
) -> Option<Vec<Point>> {
    const PIECES: u32 = 4;
    if segment.ribbon.is_none() && next.ribbon.is_none() {
        return None;
    }
    let lift = |at: Point2| -> Option<Point> {
        let at = into_domain(placed, at);
        placed.point_at(at.x, at.y, tol).ok()
    };
    let (end, _) = segment.at(segment.t1, tol).ok()?;
    let (start, _) = next.at(next.t0, tol).ok()?;
    let (last, first) = (lift(end)?, lift(start)?);
    let along = |ribbon: &Ribbon, from: f64, to: f64| -> Option<Vec<Point>> {
        (0..=PIECES)
            .map(|j| {
                let tau = from + (to - from) * f64::from(j) / f64::from(PIECES);
                ribbon.curve.point_at(tau, tol).ok()
            })
            .collect()
    };
    let mut polygon = Vec::new();
    match &segment.ribbon {
        Some(ribbon) => {
            let foot = ribbon.foot(last, ribbon.guess(1.0), tol).ok()?;
            polygon.extend(along(ribbon, foot, ribbon.ends.1)?);
        }
        None => polygon.push(last),
    }
    if let Some(ribbon) = &next.ribbon {
        let foot = ribbon.foot(first, ribbon.guess(0.0), tol).ok()?;
        polygon.extend(along(ribbon, ribbon.ends.0, foot)?);
    }
    polygon.push(first);
    // Back across the step from the next piece's start to this one's end.
    let step = start - end - whole;
    for j in 1..PIECES {
        polygon.push(lift(end + step * (1.0 - f64::from(j) / f64::from(PIECES)))?);
    }
    if segment.ribbon.is_some() {
        polygon.push(last);
    }
    Some(polygon)
}

/// A piece's strip split into lobes where the piece crosses its edge's
/// curve (see [`Ribbon::lobes`]), and where its rulings' feet come to rest
/// at an end of the curve. A lobe lies back over the face where its
/// rulings, read at a few points, run on the whole within half a right
/// angle of straight into the face. Each lobe is one answer and its ends
/// break the panels, so the strip's area is smooth across every panel and
/// every node of a panel counts it the same way.
fn lobes(
    placed: &SurfaceGeometry,
    segment: &Segment,
    ribbon: &Ribbon,
    region: f64,
    tol: Tolerances,
) -> Vec<(f64, bool)> {
    // The face lies to the left of the walk in the chart where the region
    // counts positive.
    let turn = region * (segment.t1 - segment.t0).signum();
    // The ruling at `t`, the unit direction into the face there, and
    // whether the ruling's foot is held at an end of the curve.
    let ruling = |t: f64| -> Option<(Vector, Vector, bool)> {
        let (at, d) = segment.at(t, tol).ok()?;
        let at = into_domain(placed, at);
        let (point, du, dv) = placed.point_d1_at(at.x, at.y, tol).ok()?;
        let share = if segment.t1 == segment.t0 {
            0.0
        } else {
            (t - segment.t0) / (segment.t1 - segment.t0)
        };
        let guess = ribbon.guess(share);
        let (target, _, _, held) = ribbon
            .nearest(point, du * d.x + dv * d.y, guess, tol)
            .ok()?;
        let inward = (dv * d.x - du * d.y) * turn;
        let length = inward.magnitude();
        (length > 0.0).then(|| (target - point, inward / length, held))
    };
    const SAMPLES: u32 = 32;
    let at = |k: u32| segment.t0 + (segment.t1 - segment.t0) * f64::from(k) / f64::from(SAMPLES);
    let mut ends = Vec::new();
    // The last sample read: where, its ruling, and whether its foot was held.
    let mut last: Option<(f64, Vector, bool)> = None;
    for k in 0..=SAMPLES {
        let Some((across, _, held)) = ruling(at(k)) else {
            continue;
        };
        if let Some((from, before, was_held)) = last {
            let turned = across.dot(before) < 0.0;
            if turned || held != was_held {
                // Where the rulings shrink to nothing and turn round, or
                // where the foot comes to rest, by bisection.
                let changed = |x: &(Vector, Vector, bool)| {
                    if turned {
                        x.0.dot(before) < 0.0
                    } else {
                        x.2 != was_held
                    }
                };
                let (mut lo, mut hi) = (from, at(k));
                for _ in 0..50 {
                    let mid = f64::midpoint(lo, hi);
                    match ruling(mid) {
                        Some(x) if !changed(&x) => lo = mid,
                        Some(_) => hi = mid,
                        None => break,
                    }
                }
                let end = f64::midpoint(lo, hi);
                if end != segment.t0 && end != segment.t1 {
                    ends.push(end);
                }
            }
        }
        let before = match last {
            Some((_, before, _)) if across.magnitude() == 0.0 => before,
            _ => across,
        };
        last = Some((at(k), before, held));
    }
    ends.push(segment.t1);
    let mut start = segment.t0;
    let mut out = Vec::with_capacity(ends.len());
    for end in ends {
        let (mut into, mut width) = (0.0, 0.0);
        for k in 1..=5 {
            if let Some((across, inward, _)) = ruling(start + (end - start) * f64::from(k) / 6.0) {
                into += across.dot(inward);
                width += across.magnitude();
            }
        }
        out.push((end, into > FRAC_1_SQRT_2 * width));
        start = end;
    }
    out
}

/// A face's placement taken apart as `p -> magnify * rigid(p)`: a rigid
/// motion, possibly reflecting, then a uniform scale about the origin.
///
/// The pcurves are the unplaced surface's, and a placed surface keeps its
/// chart under a rigid motion but not under a scale, which stretches a
/// length parameter (a plane's, a cylinder's height) under them. So a face
/// is walked and integrated on its surface placed by `rigid`, and each
/// sample is carried into the world by `magnify`: a point by the factor, an
/// `n dA` by its square.
///
/// A face may further be integrated with its surface and curves moved by
/// `-origin`, a point of the face (see [`Split::about`]), and each point
/// carried back by `origin` before the scale.
#[derive(Clone, Copy)]
pub(crate) struct Split {
    rigid: ogeom_math::Transform,
    magnify: f64,
    /// `-1` where the placement reflects: the placed chart's own normal
    /// then points against the face's.
    handedness: f64,
    origin: Vector,
}

impl Split {
    /// `placement` taken apart, or `None` for one with no usable scale.
    pub(crate) fn of(placement: &ogeom_math::Transform) -> Option<Self> {
        let scale = placement.scale_factor();
        let magnify = scale.abs();
        if !magnify.is_finite() || magnify == 0.0 {
            return None;
        }
        let handedness = if placement.preserves_handedness() {
            1.0
        } else {
            -1.0
        };
        let rigid = if scale == 1.0 {
            *placement
        } else {
            ogeom_math::Transform::from_parts(
                placement.linear() * scale.signum(),
                1.0,
                placement.translation_vector() * (1.0 / magnify),
                1e-9,
            )
            .ok()?
        };
        Some(Self {
            rigid,
            magnify,
            handedness,
            origin: Vector::ZERO,
        })
    }

    /// The same split, with what is placed by it moved further by
    /// `-origin`, a point of the rigidly placed face.
    ///
    /// A point stands to rounding of its own size, `eps |p|`, and so do the
    /// differences of points a surface's derivatives are made of: placed a
    /// hundred thousand from the origin, a face a unit across is sampled to
    /// a part in `5e10` of its size, and a spline's derivative over a short
    /// knot span to less. Moved to a point of its own, a pole near the face
    /// moves exactly (Sterbenz: `a - b` is exact where `b / 2 <= a <= 2 b`),
    /// so the face is integrated as stated, at its own size.
    fn about(self, origin: Point) -> Self {
        Self {
            origin: origin.to_vector(),
            ..self
        }
    }

    /// What a surface or curve placed by [`Split::rigid`] or
    /// [`Split::unscaled`] is moved by next.
    fn shift(&self) -> Option<ogeom_math::Transform> {
        (self.origin != Vector::ZERO).then(|| ogeom_math::Transform::translation(-self.origin))
    }

    /// The face's placement less its scale.
    pub(crate) const fn rigid(&self) -> &ogeom_math::Transform {
        &self.rigid
    }

    /// `1`, or `-1` where the placement reflects.
    pub(crate) const fn handedness(&self) -> f64 {
        self.handedness
    }

    /// Another placement under the same scale with it taken out: where a
    /// curve of the face's own boundary stands against the surface placed
    /// by [`Split::rigid`].
    fn unscaled(&self, placement: &ogeom_math::Transform) -> OgeomResult<ogeom_math::Transform> {
        if self.magnify == 1.0 {
            return Ok(*placement);
        }
        ogeom_math::Transform::from_parts(
            placement.linear(),
            placement.scale_factor() / self.magnify,
            placement.translation_vector() * (1.0 / self.magnify),
            1e-9,
        )
    }

    /// A point of the rigidly placed face carried into the world.
    pub(crate) fn point(&self, p: Point) -> Point {
        let p = p + self.origin;
        if self.magnify == 1.0 {
            return p;
        }
        Point::from_vector(p.to_vector() * self.magnify)
    }

    /// A world point carried back beside the rigidly placed face.
    pub(crate) fn unpoint(&self, p: Point) -> Point {
        let p = if self.magnify == 1.0 {
            p
        } else {
            Point::from_vector(p.to_vector() * (1.0 / self.magnify))
        };
        p - self.origin
    }

    /// `p - reference`, two points beside the rigidly placed face, carried
    /// into the world: the world's own difference, without the rounding of
    /// carrying each point there first.
    pub(crate) fn arm(&self, p: Point, reference: Point) -> Vector {
        (p - reference) * self.magnify
    }

    /// An `n dA` of the rigidly placed face carried into the world.
    pub(crate) fn area(&self, n_da: Vector) -> Vector {
        n_da * (self.magnify * self.magnify)
    }
}

/// Whether a pcurve of the face may stand off its edge's curve by more than
/// a confusion distance, as [`lifted_off`] bounds it, or its edge names a
/// curve not in the model: the region its pcurves bound is then not the
/// face's to rounding. Only the chart loops, which close the strip between
/// a pcurve and its curve or turn the face away, take such a face.
pub(crate) fn runs_wide_of_an_edge(
    model: &Model,
    face: &Shape,
    tol: Tolerances,
) -> OgeomResult<bool> {
    let Some(NodeData::Face(data)) = model.node(face).map(|n| n.data()) else {
        return Ok(false);
    };
    let Some(surface) = model.geometry().surface(data.surface) else {
        return Ok(false);
    };
    let mut placed = None;
    for wire in model.ordered_children_of(face)? {
        for edge in model.ordered_children_of(&wire)? {
            let Some(edge_data) = model.node(&edge).and_then(|n| n.data().as_edge()) else {
                continue;
            };
            let (ids, range) = match edge_data.pcurve_for(data.surface, edge.location()) {
                Some(EdgeRepr::PCurve { curve, range, .. }) => (vec![*curve], *range),
                Some(EdgeRepr::Seam {
                    forward,
                    reversed,
                    range,
                    ..
                }) => (vec![*forward, *reversed], *range),
                _ => continue,
            };
            if placed.is_none() {
                let Some(split) = Split::of(&face.transform(model.datums())?) else {
                    return Ok(false);
                };
                placed = Some((surface.clone().transformed(split.rigid(), tol)?, split));
            }
            let Some((placed, split)) = placed.as_ref() else {
                continue;
            };
            let Some(found) = placed_curve(model, &edge, split, tol)? else {
                continue;
            };
            let Some((curve, curve_range)) = found else {
                return Ok(true);
            };
            for id in ids {
                let Some(pcurve) = model.geometry().pcurve(id) else {
                    return Ok(true);
                };
                let segment = Segment {
                    edge: edge.clone(),
                    curve: pcurve.clone(),
                    t0: range.0,
                    t1: range.1,
                    shift: Vector2::new(0.0, 0.0),
                    swapped: false,
                    ribbon: None,
                };
                // Read against what the edge states, as the chart walk
                // reads it, which then finds it remembered.
                let reach = (tol.confusion() * 100.0).max(edge_data.tolerance.get());
                if lifted_off(&curve, curve_range, placed, &segment, reach, tol)?.widest
                    > tol.confusion()
                {
                    return Ok(true);
                }
            }
        }
    }
    Ok(false)
}

/// A face's boundary walked into closed chart loops.
struct Walked {
    /// The surface, placed as the face is less the placement's scale.
    placed: SurfaceGeometry,
    /// Whether the chart is read transposed (see [`transposed_chart`]).
    swapped: bool,
    /// The face's placement taken apart.
    split: Split,
    /// Each loop, with the sign that turns it round its region: `1` where
    /// the face lies to the left of the walk, `-1` where to the right.
    loops: Vec<(Vec<Segment>, f64)>,
    /// Each loop's junctions, from each piece to the next, as the whole
    /// periods the junction is closed across: what is left is its step.
    wholes: Vec<Vec<Vector2>>,
    /// What the chart closes over in each direction, or zero: a whole turn
    /// of an angle, a patch's span where it closes on itself.
    periods: Vector2,
    /// Each loop's junctions that step whole periods along `u`: the `v`
    /// the step is taken at, and how many periods it steps, signed.
    turns: Vec<Vec<(f64, f64)>>,
    /// How many whole cells of the chart the face's region takes beyond
    /// its loops as they stand (see [`regions_of`]).
    cells: f64,
    /// Whether the edges' senses chose the face's region between two.
    sensed: bool,
    /// The chart's lower corner and its size.
    lo: Point2,
    scale: f64,
}

/// Points along a face's boundary, each with its edge and the chart
/// direction the face lies in from there, read off the walked loops'
/// windings. `None` where the boundary cannot be walked into closed loops.
pub(crate) fn material_sides(
    model: &Model,
    face: &Shape,
    tol: Tolerances,
) -> Option<Vec<(Shape, Point2, Vector2)>> {
    let walked = walked(model, face, false, false, tol).ok()??;
    let lines = knot_lines(&walked.placed);
    let mut out = Vec::new();
    for (segments, region) in &walked.loops {
        for segment in segments {
            let mut breaks = knot_breaks(segment, &lines, walked.periods, tol).ok()?;
            breaks.sort_by(f64::total_cmp);
            breaks.dedup();
            for k in 1..=4 {
                let t = segment.t0 + (segment.t1 - segment.t0) * f64::from(k) / 5.0;
                let t = off_breaks(t, &breaks, (segment.t1 - segment.t0).abs());
                let (at, d) = segment.at(t, tol).ok()?;
                let heading = if segment.t1 < segment.t0 { -d } else { d };
                out.push((segment.edge.clone(), at, heading.perpendicular() * *region));
            }
        }
    }
    Some(out)
}

/// Where a boundary piece changes piece: its own ends, its pcurve's knots
/// and where it crosses the surface's knot lines `knot_lines`, repeated
/// every period of `periods` where the chart closes, unsorted.
fn knot_breaks(
    segment: &Segment,
    knot_lines: &(Vec<f64>, Vec<f64>),
    periods: Vector2,
    tol: Tolerances,
) -> OgeomResult<Vec<f64>> {
    let (t0, t1) = (segment.t0, segment.t1);
    let mut breaks = vec![t0, t1];
    let (lo, hi) = (t0.min(t1), t0.max(t1));
    let knots = match &segment.curve {
        PlanarCurve::BSpline(spline) => spline
            .knots()
            .distinct()
            .into_iter()
            .map(|(k, _)| k)
            .collect(),
        _ => Vec::new(),
    };
    breaks.extend(knots.into_iter().filter(|k| *k > lo && *k < hi));
    // Where the piece crosses the surface's own knot lines, found on a
    // sampling and settled by bisection.
    if !knot_lines.0.is_empty() || !knot_lines.1.is_empty() {
        const N: usize = 32;
        let mut samples = Vec::with_capacity(N + 1);
        let (mut lo, mut hi) = (
            Point2::new(f64::INFINITY, f64::INFINITY),
            Point2::new(f64::NEG_INFINITY, f64::NEG_INFINITY),
        );
        for k in 0..=N {
            #[allow(clippy::cast_precision_loss)]
            let t = t0 + (t1 - t0) * k as f64 / N as f64;
            let (p, _) = segment.at(t, tol)?;
            lo = Point2::new(lo.x.min(p.x), lo.y.min(p.y));
            hi = Point2::new(hi.x.max(p.x), hi.y.max(p.y));
            samples.push((t, p));
        }
        // The lines the samples reach, a hair past them either way so that
        // a line through a sample is still crossed.
        let pad = |a: f64, b: f64| (b - a).abs().max(1.0) * 1e-12;
        let u_knots = lines_between(
            &knot_lines.0,
            periods.x,
            lo.x - pad(lo.x, hi.x),
            hi.x + pad(lo.x, hi.x),
        )?;
        let v_knots = lines_between(
            &knot_lines.1,
            periods.y,
            lo.y - pad(lo.y, hi.y),
            hi.y + pad(lo.y, hi.y),
        )?;
        let mut prev: Option<(f64, Point2)> = None;
        for (t, p) in samples {
            if let Some((tp, pp)) = prev {
                for (lines, read) in [(&u_knots, 0usize), (&v_knots, 1usize)] {
                    let coord = |q: Point2| if read == 0 { q.x } else { q.y };
                    for line in lines.iter() {
                        let (a, b) = (coord(pp) - line, coord(p) - line);
                        if a * b >= 0.0 {
                            continue;
                        }
                        let (mut lo_t, mut hi_t, mut f_lo) = (tp, t, a);
                        for _ in 0..60 {
                            let mid = 0.5 * (lo_t + hi_t);
                            let f = coord(segment.at(mid, tol)?.0) - line;
                            if f.signum() == f_lo.signum() {
                                (lo_t, f_lo) = (mid, f);
                            } else {
                                hi_t = mid;
                            }
                        }
                        breaks.push(0.5 * (lo_t + hi_t));
                    }
                }
            }
            prev = Some((t, p));
        }
    }
    Ok(breaks)
}

/// `t`, or where it stands on or next to one of the sorted `breaks` of a
/// piece `length` long, the middle of the span between breaks that holds
/// it: at a kink the curve and its surface have two headings, and the
/// side a station reads would be an accident of rounding.
fn off_breaks(t: f64, breaks: &[f64], length: f64) -> f64 {
    let near = length * 1e-3;
    let at = breaks.partition_point(|&b| b <= t);
    let (Some(&below), Some(&above)) = (breaks.get(at.wrapping_sub(1)), breaks.get(at)) else {
        return t;
    };
    if t - below < near || above - t < near {
        f64::midpoint(below, above)
    } else {
        t
    }
}

/// A face's wires walked into chart pieces, one entry per wire in the
/// face's order, `None` for a wire that cannot be walked: an edge without
/// a pcurve on the face, and where `strict`, a pcurve straying from its
/// edge. With the chart's extent over the wires walked.
struct Walks {
    placed: SurfaceGeometry,
    /// The face's surface transposed, unplaced, where its chart is read so
    /// (see [`transposed_chart`]).
    transposed: Option<SurfaceGeometry>,
    split: Split,
    /// What the chart repeats over in each direction, or zero.
    period: Vector2,
    /// What the chart closes over in each direction, or zero: a whole turn
    /// of an angle, a patch's span where it closes on itself.
    periods: Vector2,
    loops: Vec<Option<Vec<Segment>>>,
    lo: Point2,
    scale: f64,
}

/// The point of `placed` where `face`'s first edge's pcurve starts, and
/// that start in the chart, or `None` where it cannot be read.
fn face_point(
    model: &Model,
    face: &Shape,
    surface: ogeom_topo::SurfaceId,
    placed: &SurfaceGeometry,
    tol: Tolerances,
) -> Option<(Point, Point2)> {
    let wire = model.ordered_children_of(face).ok()?.into_iter().next()?;
    let edge = model.ordered_children_of(&wire).ok()?.into_iter().next()?;
    let data = model.node(&edge)?.data().as_edge()?;
    let (id, t) = match data.pcurve_for(surface, edge.location())? {
        EdgeRepr::PCurve { curve, range, .. } => (*curve, range.0),
        EdgeRepr::Seam { forward, range, .. } => (*forward, range.0),
        _ => return None,
    };
    let at = Point2::ORIGIN
        + model
            .geometry()
            .pcurve(id)?
            .derivatives_at(t, 0, tol)
            .ok()?[0];
    let on = into_domain(placed, at);
    Some((placed.point_at(on.x, on.y, tol).ok()?, at))
}

/// The point a face's surface is moved to (see [`Split::about`]): `at`,
/// the face's own point at `chart`; but on a curve swept along a line, or
/// a surface offset from one, the swept curve's own point at the same
/// `u`. The sweep's parameter carries the face's distance along the sweep
/// exactly and its derivative along the sweep is the direction itself,
/// where moving the curve's poles the face's distance along rounds each
/// pole, and so the derivative across, by `eps` times that distance. Moved
/// to its own point, the curve rounds to its own size, as it stands
/// unmoved to its distance from the origin.
pub(crate) fn about_point(
    placed: &SurfaceGeometry,
    at: Point,
    chart: Point2,
    tol: Tolerances,
) -> Point {
    let swept = match placed {
        SurfaceGeometry::Extrusion(sweep) => Some(sweep),
        SurfaceGeometry::Offset(offset) => match offset.basis() {
            SurfaceGeometry::Extrusion(sweep) => Some(sweep),
            _ => None,
        },
        _ => None,
    };
    swept
        .and_then(|sweep| {
            let u = into_domain(placed, chart).x;
            sweep.curve().point_at(u, tol).ok()
        })
        .unwrap_or(at)
}

/// [`Walks`] of `face`, or `None` where its surface or placement cannot be
/// read, or no wire walks. Where `transpose`, a spline chart with many
/// more knot lines along `u` than along `v` is read transposed, its
/// pcurves with their coordinates exchanged.
fn walks(
    model: &Model,
    face: &Shape,
    strict: bool,
    transpose: bool,
    tol: Tolerances,
) -> OgeomResult<Option<Walks>> {
    let Some(NodeData::Face(data)) = model.node(face).map(|n| n.data()) else {
        return Ok(None);
    };
    let Some(stored) = model.geometry().surface(data.surface) else {
        return Ok(None);
    };
    // The pcurves are the unplaced surface's, which a rigid placement
    // keeps the chart of; the scale is applied to the samples.
    let Some(split) = Split::of(&face.transform(model.datums())?) else {
        return Ok(None);
    };
    let placed = stored.clone().transformed(split.rigid(), tol)?;
    // Moved to a point of the face's own (see [`Split::about`]).
    let start = face_point(model, face, data.surface, &placed, tol);
    let (placed, split) = match start {
        Some((at, chart)) => {
            let split = split.about(about_point(&placed, at, chart, tol));
            match split.shift() {
                Some(shift) => (placed.transformed(&shift, tol)?, split),
                None => (placed, split),
            }
        }
        None => (placed, split),
    };
    // Transposed once placed and moved, so that a sweep's rows are
    // written beside the face (see [`transposed_chart`]); unplaced too,
    // for what is read against the model's own points. Only where the
    // face's pcurves can be bounded, and stand near enough to zero along
    // `v` (see [`transposed_stretch`]).
    let rows = if transpose && start.is_some() && transposes(stored) {
        chart_box(model, face, data.surface, tol)?
            .and_then(|(lo, hi, slack)| transposed_stretch(lo, hi, slack, profile_size(stored)))
    } else {
        None
    };
    // A sweep's patch is written moved back along the sweep by the face's
    // own `v`, and the face carried forward by as much (see
    // [`transposed_chart`]); unplaced, it stands where the sweep does.
    let (from, along) = match (&placed, start) {
        (SurfaceGeometry::Extrusion(sweep), Some((_, chart))) => {
            (chart.y, sweep.direction().vector() * chart.y)
        }
        _ => (0.0, Vector::ZERO),
    };
    let (placed, transposed, split) = match rows.and_then(|rows| {
        transposed_chart(&placed, rows, from).zip(transposed_chart(stored, rows, 0.0))
    }) {
        Some((placed, transposed)) => {
            let split = split.about(Point::from_vector(split.origin + along));
            (placed, Some(transposed), split)
        }
        None => (placed, None, split),
    };
    let swapped = transposed.is_some();
    let surface = transposed.as_ref().unwrap_or(stored);
    let ((u0, u1), (v0, v1)) = surface.domain();
    let period = Vector2::new(
        if surface.is_periodic_u() {
            u1 - u0
        } else {
            0.0
        },
        if surface.is_periodic_v() {
            v1 - v0
        } else {
            0.0
        },
    );
    let periods = closure_periods(surface, tol);

    let mut loops = Vec::new();
    for wire in model.ordered_children_of(face)? {
        loops.push(walk(
            model,
            data.surface,
            &placed,
            &split,
            &wire,
            period,
            (strict, swapped),
            tol,
        )?);
    }

    // The chart's extent, from a few points of every piece.
    let (mut lo, mut hi) = (
        Point2::new(f64::INFINITY, f64::INFINITY),
        Point2::new(f64::NEG_INFINITY, f64::NEG_INFINITY),
    );
    for segments in loops.iter().flatten() {
        for segment in segments {
            for k in 0..=4 {
                let t = segment.t0 + (segment.t1 - segment.t0) * f64::from(k) / 4.0;
                let (p, _) = segment.at(t, tol)?;
                lo = Point2::new(lo.x.min(p.x), lo.y.min(p.y));
                hi = Point2::new(hi.x.max(p.x), hi.y.max(p.y));
            }
        }
    }
    let scale = (hi.x - lo.x).max(hi.y - lo.y);
    if !scale.is_finite() || scale <= 0.0 {
        return Ok(None);
    }
    Ok(Some(Walks {
        placed,
        transposed,
        split,
        period,
        periods,
        loops,
        lo,
        scale,
    }))
}

/// How each junction of `segments`, a loop of `face` walked on `placed`,
/// closes, from each piece to the next: the whole periods it is closed
/// across, and whether it closes only across them, the loop wrapping a
/// chart that closes there. `None` where a junction closes neither as its
/// ends stand nor whole periods over.
///
/// A junction closes to `reach` of the chart, or to what the two edges
/// meeting there own: fitted sections each miss their junction by up to
/// their stated tolerance, possibly opposite ways, and the vertex there
/// holds both ends within its tolerance, so they may stand its diameter
/// apart. The chart reads that slack through the surface's stretch there.
/// Where a junction closes as its ends stand (a stretch of chart that stays
/// at one vertex, such as a step along a sphere's pole), it is closed
/// there, less any whole period `period` of a repeating chart, which names
/// the same points. Where it closes only a whole number of the periods
/// `periods` over, on a chart that closes, the loop wraps the chart there.
#[allow(clippy::too_many_arguments)]
fn read_junctions(
    model: &Model,
    face: &Shape,
    surface: &SurfaceGeometry,
    placed: &SurfaceGeometry,
    segments: &[Segment],
    (period, periods): (Vector2, Vector2),
    reach: f64,
    tol: Tolerances,
) -> OgeomResult<Option<Vec<(Vector2, bool)>>> {
    let owned = |edge: &Shape| {
        let own = model
            .node(edge)
            .and_then(|n| n.data().as_edge())
            .map_or(0.0, |d| d.tolerance.get());
        let ends = crate::edge_vertices(model, edge)
            .ok()
            .flatten()
            .map_or(0.0, |(a, b)| {
                [a, b]
                    .iter()
                    .filter_map(|v| model.node(v).and_then(|n| n.data().as_vertex()))
                    .map(|d| d.tolerance.get())
                    .fold(0.0, f64::max)
            });
        (own, ends)
    };
    let mut read = Vec::with_capacity(segments.len());
    for (k, segment) in segments.iter().enumerate() {
        let next = &segments[(k + 1) % segments.len()];
        let (end, _) = segment.at(segment.t1, tol)?;
        let (start, _) = next.at(next.t0, tol)?;
        let (a, b) = (owned(&segment.edge), owned(&next.edge));
        let slack = (a.0 + b.0).max(2.0 * a.1).max(2.0 * b.1);
        let stretch = placed.d1_at(end.x, end.y, tol).map_or(1.0, |(du, dv)| {
            du.magnitude().min(dv.magnitude()).max(tol.confusion())
        });
        let closes = |start: Point2| -> OgeomResult<bool> {
            Ok(end.distance(start) <= reach + slack / stretch
                || within_one_vertex(
                    model,
                    face,
                    surface,
                    (&segment.edge, &next.edge),
                    (end, start),
                    tol,
                )?)
        };
        let gap = start - end;
        if closes(start)? {
            read.push((fold(gap, period), false));
            continue;
        }
        let turn = fold(gap, periods);
        if turn == Vector2::new(0.0, 0.0) || !closes(start - turn)? {
            return Ok(None);
        }
        read.push((turn, true));
    }
    Ok(Some(read))
}

/// How much a loop may miss closing, against the chart's size.
fn reach_of(scale: f64, tol: Tolerances) -> f64 {
    scale * 1e-6 + tol.parametric()
}

/// Whether each of `face`'s wires, in the face's order, wraps a chart that
/// closes, as [`walked`] reads its junctions: `Some(true)` where one of
/// them closes only whole periods over, `Some(false)` where every one
/// closes as its ends stand, `None` where the wire cannot be walked or a
/// junction closes neither way.
pub(crate) fn wire_wraps(
    model: &Model,
    face: &Shape,
    tol: Tolerances,
) -> OgeomResult<Vec<Option<bool>>> {
    let Some(surface) = model
        .node(face)
        .and_then(|n| n.data().as_face())
        .and_then(|data| model.geometry().surface(data.surface))
    else {
        return Ok(Vec::new());
    };
    let Some(walks) = walks(model, face, false, false, tol)? else {
        return Ok(Vec::new());
    };
    let reach = reach_of(walks.scale, tol);
    let mut out = Vec::with_capacity(walks.loops.len());
    for segments in &walks.loops {
        let Some(segments) = segments else {
            out.push(None);
            continue;
        };
        let read = read_junctions(
            model,
            face,
            surface,
            &walks.placed,
            segments,
            (walks.period, walks.periods),
            reach,
            tol,
        )?;
        out.push(read.map(|read| read.iter().any(|&(_, wraps)| wraps)));
    }
    Ok(out)
}

/// A face's loops in its chart, or `None` where they cannot be had: an
/// edge without a pcurve on the face, or a loop whose pieces do not meet;
/// and where `strict`, a pcurve straying from its edge. Where `transpose`,
/// read on a chart transposed as [`walks`] reads it.
fn walked(
    model: &Model,
    face: &Shape,
    strict: bool,
    transpose: bool,
    tol: Tolerances,
) -> OgeomResult<Option<Walked>> {
    let Some(surface) = model
        .node(face)
        .and_then(|n| n.data().as_face())
        .and_then(|data| model.geometry().surface(data.surface))
    else {
        return Ok(None);
    };
    let Some(Walks {
        placed,
        transposed,
        split,
        period,
        periods,
        loops,
        lo,
        scale,
    }) = walks(model, face, strict, transpose, tol)?
    else {
        return Ok(None);
    };
    let swapped = transposed.is_some();
    let surface = transposed.as_ref().unwrap_or(surface);
    let Some(loops) = loops.into_iter().collect::<Option<Vec<_>>>() else {
        return Ok(None);
    };
    if loops.is_empty() {
        return Ok(None);
    }

    // Each loop must close, piece to piece, to a millionth of the chart, or
    // to what its edges own (see [`read_junctions`]).
    let reach = reach_of(scale, tol);
    let mut wholes = Vec::with_capacity(loops.len());
    let mut wraps = Vec::with_capacity(loops.len());
    for segments in &loops {
        let Some(read) = read_junctions(
            model,
            face,
            surface,
            &placed,
            segments,
            (period, periods),
            reach,
            tol,
        )?
        else {
            return Ok(None);
        };
        let (whole, wrap): (Vec<Vector2>, Vec<bool>) = read.into_iter().unzip();
        // A loop wrapping the chart along both `u` and `v`, at one junction
        // or at several, is refused. Unrolled along `u`, each piece moved
        // whole periods along `u` moves its inner integrals by whole turns
        // of the integrand, read below from the chart's foot to where the
        // turn is taken; a turn along `v` there stands whole periods
        // further up than the junction says, by a whole cell of the chart
        // for each, which a band winding once each way, between two
        // curves `v = u + c`, would count.
        let along = |pick: fn(&Vector2) -> f64| {
            whole
                .iter()
                .zip(&wrap)
                .any(|(w, &wraps)| wraps && pick(w) != 0.0)
        };
        if along(|w| w.x) && along(|w| w.y) {
            return Ok(None);
        }
        wholes.push(whole);
        wraps.push(wrap);
    }

    // Which loop is the boundary and which the holes (see [`regions_of`]),
    // from each loop's chart area signed as it is walked. A spline is
    // integrated knot span by knot span: one rule across a closed spline of
    // many spans can miss its area entirely and give the wrong winding.
    let mut areas = Vec::with_capacity(loops.len());
    let mut turns = Vec::with_capacity(loops.len());
    let mut windings = Vec::with_capacity(loops.len());
    for ((segments, whole), wrap) in loops.iter().zip(&wholes).zip(&wraps) {
        let mut area = 0.0;
        let mut stepped = Vec::new();
        let mut winding = Vector2::new(0.0, 0.0);
        for segment in segments {
            let (lo, hi) = (segment.t0.min(segment.t1), segment.t0.max(segment.t1));
            let mut breaks = vec![segment.t0, segment.t1];
            if let PlanarCurve::BSpline(spline) = &segment.curve {
                breaks.extend(
                    spline
                        .knots()
                        .distinct()
                        .into_iter()
                        .map(|(k, _)| k)
                        .filter(|k| *k > lo && *k < hi),
                );
            }
            breaks.sort_by(f64::total_cmp);
            if segment.t1 < segment.t0 {
                breaks.reverse();
            }
            for pair in breaks.windows(2) {
                for (t, w) in gauss_legendre_rule(pair[0], pair[1]) {
                    let (p, d) = segment.at(t, tol)?;
                    area += p.x * d.y * w;
                }
            }
        }
        // Closed as the integrand closes it: each junction's step, less
        // any whole period it is closed across. The pieces alone are an
        // open path, whose `x dy` hangs on where the chart's origin lies by
        // the junctions' gaps times their distance from it, which on a
        // narrow face far from the origin is more than the face's own
        // area, and turns its winding. A junction wrapping `n` whole
        // periods along `u` at `v` leaves out the strip of chart from
        // `lo.y` up to `v` that many periods wide, which the seams it
        // stands for close: in the chart unrolled the loop is continuous,
        // and each piece moved by whole periods to be so moves its `x dy`
        // by the period times its rise. A loop wrapping along `v` alone
        // moves no `x dy`: its pieces keep their `x`, and the integrand
        // repeats along `v`.
        for (k, segment) in segments.iter().enumerate() {
            let next = &segments[(k + 1) % segments.len()];
            let (end, _) = segment.at(segment.t1, tol)?;
            let (start, _) = next.at(next.t0, tol)?;
            let step = start - end - whole[k];
            area += step.x.mul_add(0.5, end.x) * step.y;
            if !wrap[k] {
                continue;
            }
            if whole[k].x != 0.0 {
                area += whole[k].x * (start.y - lo.y);
                stepped.push((start.y, (whole[k].x / periods.x).round()));
            }
            winding += whole[k];
        }
        areas.push(area);
        turns.push(stepped);
        windings.push(winding);
    }
    // A transposed chart's normal is the surface's turned over.
    let flip = if (face.orientation() == Orientation::Reversed) != swapped {
        -1.0
    } else {
        1.0
    };
    let Some(Regions {
        signs,
        cells,
        sensed,
    }) = regions_of(&areas, &windings, periods, flip)
    else {
        return Ok(None);
    };
    let loops = loops.into_iter().zip(signs).collect();
    Ok(Some(Walked {
        placed,
        swapped,
        split,
        loops,
        wholes,
        periods,
        turns,
        cells,
        sensed,
        lo,
        scale,
    }))
}

/// What [`regions_of`] reads off a face's loops.
struct Regions {
    /// The sign that turns each loop round its region.
    signs: Vec<f64>,
    /// How many whole cells of the chart the face's region takes beyond
    /// its loops as they stand.
    cells: f64,
    /// Whether the edges' senses chose the region between two.
    sensed: bool,
}

/// How much of a chart cell a band's strip must leave either side of it
/// for the strip to be told from nothing and from the whole cell.
const BAND_MARGIN: f64 = 1e-9;

/// Each loop's sign round its region, from each loop's chart area signed
/// as it is walked and the whole periods it winds the chart by, the
/// chart's periods `periods`, and `flip`, `-1` where the face uses its
/// surface reversed; `None` where the loops bound no one region the chart
/// can say.
///
/// Where no loop winds, the boundary encloses the most chart, whichever
/// way each was wound, and its winding says which side of the walk the
/// face lies on; every other loop is a hole. Where loops wind, each winds
/// once round along the same direction, and the face is the band, or the
/// bands, between them; every loop that does not wind is a hole in it.
///
/// On a chart that does not close across the band (a cylinder's along its
/// axis), two rims bound one strip, and the band is it: both rims are
/// turned alike so that the strip counts positive, as the face's mesh
/// pairs them. On a chart that closes across the band as well (a torus),
/// two rims cut the chart into two strips, and the face is the one its
/// edges' senses name: to the left of its walk where the face uses its
/// surface forward, to the right where reversed, the walk running the other
/// way then too. Moving one rim whole periods across the band moves the
/// strip between the rims by whole cells of the chart, and the walked
/// area of the strip with it; the strip the senses name is the one whose
/// area, signed by `flip`, lies strictly between nothing and one cell.
/// `cells` says how many cells that is from the rims as they stand, as the
/// integrand's own cells are added to them. A strip within [`BAND_MARGIN`]
/// of a cell of nothing or of the whole is refused: its rims cannot be
/// told apart.
///
/// More rims than two, on a chart that does not close across them, bound
/// several bands: each rim's walked area, signed by its sense, grows with
/// how far across it stands, so the areas order the rims, and the face is
/// taken only where the senses name the strips between alternate pairs,
/// the first rim's side the one past it.
///
/// A loop winding along both `u` and `v`, more than once round, or rims
/// whose windings do not cancel, bound none; nor do more than two rims on
/// a chart that closes across them.
fn regions_of(areas: &[f64], windings: &[Vector2], periods: Vector2, flip: f64) -> Option<Regions> {
    let winds = |k: usize| windings[k].x != 0.0 || windings[k].y != 0.0;
    let hole = |k: usize| -areas[k].signum();
    let wound: Vec<usize> = (0..areas.len()).filter(|&k| winds(k)).collect();
    if wound.is_empty() {
        let outer = (0..areas.len()).max_by(|a, b| areas[*a].abs().total_cmp(&areas[*b].abs()))?;
        return Some(Regions {
            signs: (0..areas.len())
                .map(|k| {
                    if k == outer {
                        areas[k].signum()
                    } else {
                        hole(k)
                    }
                })
                .collect(),
            cells: 0.0,
            sensed: false,
        });
    }
    // Each winding loop once round, all along the one direction, with its
    // sense: `1` where it runs against `u` (a loop winding along `u`) or
    // along `v` (winding along `v`), so that its walked area grows with
    // how far across the band it stands.
    let once = |w: f64, p: f64| if p > 0.0 { (w / p).round() } else { 0.0 };
    let mut along_u = None;
    let mut senses = Vec::with_capacity(wound.len());
    for &k in &wound {
        let (on_u, sense) = match (
            once(windings[k].x, periods.x),
            once(windings[k].y, periods.y),
        ) {
            (n, 0.0) if n.abs() == 1.0 => (true, n),
            (0.0, n) if n.abs() == 1.0 => (false, -n),
            _ => return None,
        };
        if along_u.is_some_and(|held| held != on_u) {
            return None;
        }
        along_u = Some(on_u);
        senses.push(sense);
    }
    if senses.iter().sum::<f64>() != 0.0 {
        return None;
    }
    let across = if along_u == Some(true) {
        periods.y
    } else {
        periods.x
    };
    let (turn, cells, sensed) = if let [a, b] = wound[..] {
        let strip = areas[a] + areas[b];
        if !strip.is_finite() {
            return None;
        }
        if across > 0.0 {
            let share = flip * strip / (periods.x * periods.y);
            let cells = -share.floor();
            let left = share + cells;
            if !(BAND_MARGIN..=1.0 - BAND_MARGIN).contains(&left) {
                return None;
            }
            (flip, cells, true)
        } else {
            if strip == 0.0 {
                return None;
            }
            (strip.signum(), 0.0, false)
        }
    } else {
        // Several bands on a chart that does not close across them: the
        // rims, disjoint and each winding once, stand one past another
        // across the band, in the order of their walked areas signed by
        // their senses, and the face is the strips between alternate
        // pairs, each the face's side of both its rims.
        if across > 0.0 {
            return None;
        }
        let mut order: Vec<(f64, f64)> = wound
            .iter()
            .zip(&senses)
            .map(|(&k, &sense)| (areas[k] * sense, flip * sense))
            .collect();
        if order.iter().any(|(at, _)| !at.is_finite()) {
            return None;
        }
        order.sort_by(|a, b| a.0.total_cmp(&b.0));
        let alternate = order
            .iter()
            .enumerate()
            .all(|(k, &(_, sense))| sense == if k % 2 == 0 { -1.0 } else { 1.0 });
        if !alternate || order.windows(2).any(|w| w[0].0 >= w[1].0) {
            return None;
        }
        (flip, 0.0, false)
    };
    Some(Regions {
        signs: (0..areas.len())
            .map(|k| if winds(k) { turn } else { hole(k) })
            .collect(),
        cells,
        sensed,
    })
}

/// What `surface`'s chart closes over in each direction, or zero where it
/// does not: a whole turn of an angle, a patch's span where it closes on
/// itself, as the ring walk wraps it.
fn closure_periods(surface: &SurfaceGeometry, tol: Tolerances) -> Vector2 {
    let (u, v) = ogeom_mesh::chart_periods(surface, tol);
    Vector2::new(u.unwrap_or(0.0), v.unwrap_or(0.0))
}

/// How many periods [`lines_between`] reads a knot line across at most,
/// and an inner integral or a bridge runs across at most.
const MAX_TURNS: f64 = 4096.0;

/// How many panels a stretch of `span` along a chart coordinate takes, one
/// at least, each no wider than a quarter turn where the coordinate is an
/// angle. Where the chart closes along it, over `period`, a stretch of more
/// than [`MAX_TURNS`] turns is an error. Where it does not (`period` zero)
/// an angle spans one turn at most, and a longer stretch is a length, cut
/// into 64.
fn quarter_turns(span: f64, period: f64) -> OgeomResult<u32> {
    let mut quarters = (span.abs() / QUARTER).ceil();
    if period <= 0.0 {
        quarters = quarters.min(64.0);
    }
    if quarters.is_nan() || quarters > 4.0 * MAX_TURNS {
        ogeom_core::ogeom_bail!(
            NotDone,
            "an integral reaching over more than {MAX_TURNS} periods of its chart"
        );
    }
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    Ok(quarters.max(1.0) as u32)
}

/// Each of `lines` strictly between `lo` and `hi`, and where `period` is
/// positive each copy of one a whole number of periods over: a chart that
/// closes repeats its knot lines every period, and a trim running past the
/// join meets the copies. An error where that reads more than
/// [`MAX_TURNS`] periods.
pub(crate) fn lines_between(lines: &[f64], period: f64, lo: f64, hi: f64) -> OgeomResult<Vec<f64>> {
    if period.is_nan() || period <= 0.0 {
        return Ok(lines
            .iter()
            .copied()
            .filter(|k| *k > lo && *k < hi)
            .collect());
    }
    let turns = (hi - lo) / period;
    if turns.is_nan() || turns > MAX_TURNS {
        ogeom_core::ogeom_bail!(
            NotDone,
            "a trim reaching over more than {MAX_TURNS} periods of its chart"
        );
    }
    let mut out = Vec::new();
    for &k in lines {
        let first = ((lo - k) / period).floor();
        let last = ((hi - k) / period).ceil();
        let mut m = first;
        while m <= last {
            let at = m.mul_add(period, k);
            if at > lo && at < hi {
                out.push(at);
            }
            m += 1.0;
        }
    }
    Ok(out)
}

/// Whether a joint's two chart ends, `ends`, are the one vertex the two
/// edges share, where the chart stretches past what the vertex's radius
/// reads as there: each end lies within the vertex's radius (its own and
/// the looser edge's) on the surface, and so does the straight stretch of
/// chart between them, read as an edge is at seventeen points. The curves a
/// file closes on one vertex can stop either side of it, each within the
/// radius, and on a cylinder narrower than the radius they stand a quarter
/// turn apart in the chart. Nothing of the face between them leaves the
/// vertex, and the stretch closes the loop there.
fn within_one_vertex(
    model: &Model,
    face: &Shape,
    surface: &SurfaceGeometry,
    (one, other): (&Shape, &Shape),
    (end, start): (Point2, Point2),
    tol: Tolerances,
) -> OgeomResult<bool> {
    let (Some((a0, a1)), Some((b0, b1))) = (
        crate::edge_vertices(model, one)?,
        crate::edge_vertices(model, other)?,
    ) else {
        return Ok(false);
    };
    let edge_tolerance = |e: &Shape| {
        model
            .node(e)
            .and_then(|n| n.data().as_edge())
            .map_or(0.0, |d| d.tolerance.get())
    };
    let placement = face.transform(model.datums())?;
    // Two edges may share both their vertices (a sliver of two rulings and
    // an arc closing on one of them): each shared one is asked.
    for shared in [a0, a1]
        .into_iter()
        .filter(|a| a.node() == b0.node() || a.node() == b1.node())
    {
        let Some(vertex) = model.node(&shared).and_then(|n| n.data().as_vertex()) else {
            continue;
        };
        let at = shared.transform(model.datums())?.apply(vertex.point);
        let within = vertex.tolerance.get() + edge_tolerance(one).max(edge_tolerance(other));
        let mut inside = true;
        for k in 0..=16 {
            let t = f64::from(k) / 16.0;
            let p = Point2::new(end.x + (start.x - end.x) * t, end.y + (start.y - end.y) * t);
            inside &= surface
                .point_at(p.x, p.y, tol)
                .is_ok_and(|on| placement.apply(on).distance(at) <= within);
            if !inside {
                break;
            }
        }
        if inside {
            return Ok(true);
        }
    }
    Ok(false)
}

/// A wire's pcurve pieces in walking order, or `None` where one is missing.
///
/// A seam bounds its face twice, once down each side of the chart; which
/// side an occurrence takes is the one continuing the point already walked
/// to, so the walk starts off a seam where it can. A piece that starts a
/// whole period from where the last one ended is moved by that period.
#[allow(clippy::too_many_arguments)]
fn walk(
    model: &Model,
    surface: ogeom_topo::SurfaceId,
    placed: &SurfaceGeometry,
    split: &Split,
    wire: &Shape,
    period: Vector2,
    (strict, swapped): (bool, bool),
    tol: Tolerances,
) -> OgeomResult<Option<Vec<Segment>>> {
    let flags = (strict, swapped);
    // The periods the chart closes over, whether or not it repeats.
    let ((u0, u1), (v0, v1)) = placed.domain();
    let closure = Vector2::new(
        if period.x > 0.0 || placed.is_closed_u(tol) {
            u1 - u0
        } else {
            0.0
        },
        if period.y > 0.0 || placed.is_closed_v(tol) {
            v1 - v0
        } else {
            0.0
        },
    );
    if closure == period {
        return walk_folding(model, surface, placed, split, wire, period, flags, tol);
    }
    // On a chart that closes without repeating, a file may state a piece
    // whole periods off the window, or a seam's far side whole periods
    // further than the one it stands from its near side: the same points.
    // The loop is walked folding every piece by whole periods onto it, as
    // on a chart that repeats, and then moved whole periods onto the
    // window; it is read so where every piece then lies on a stretch the
    // window covers, and as stated otherwise.
    let Some(mut segments) =
        walk_folding(model, surface, placed, split, wire, closure, flags, tol)?
    else {
        return walk_folding(model, surface, placed, split, wire, period, flags, tol);
    };
    let mut lo = Point2::new(f64::INFINITY, f64::INFINITY);
    for sg in &segments {
        for t in [sg.t0, sg.t1] {
            let p = sg.at(t, tol)?.0;
            lo = Point2::new(lo.x.min(p.x), lo.y.min(p.y));
        }
    }
    let slack = tol.parametric();
    let by = fold(
        Vector2::new(
            if period.x == 0.0 {
                u0 - lo.x + slack
            } else {
                0.0
            },
            if period.y == 0.0 {
                v0 - lo.y + slack
            } else {
                0.0
            },
        ),
        closure,
    );
    let mut home = true;
    for sg in &mut segments {
        sg.shift += by;
        for k in 0..=4 {
            let t = sg.t0 + (sg.t1 - sg.t0) * f64::from(k) / 4.0;
            let p = sg.at(t, tol)?.0;
            home &= (period.x > 0.0 || (p.x >= u0 - slack && p.x <= u1 + slack))
                && (period.y > 0.0 || (p.y >= v0 - slack && p.y <= v1 + slack));
        }
    }
    if home {
        return Ok(Some(segments));
    }
    walk_folding(model, surface, placed, split, wire, period, flags, tol)
}

/// [`walk`] folding each piece by whole multiples of `period` onto the
/// point walked to.
#[allow(clippy::too_many_arguments)]
fn walk_folding(
    model: &Model,
    surface: ogeom_topo::SurfaceId,
    placed: &SurfaceGeometry,
    split: &Split,
    wire: &Shape,
    period: Vector2,
    (strict, swapped): (bool, bool),
    tol: Tolerances,
) -> OgeomResult<Option<Vec<Segment>>> {
    let mut edges = model.ordered_children_of(wire)?;
    let is_seam = |e: &Shape| {
        model
            .node(e)
            .and_then(|n| n.data().as_edge())
            .and_then(|d| d.pcurve_for(surface, e.location()))
            .is_some_and(|r| matches!(r, EdgeRepr::Seam { .. }))
    };
    if let Some(start) = edges.iter().position(|e| !is_seam(e)) {
        edges.rotate_left(start);
    }
    let mut segments: Vec<Segment> = Vec::with_capacity(edges.len());
    let mut last: Option<Point2> = None;
    for edge in &edges {
        let Some(repr) = model
            .node(edge)
            .and_then(|n| n.data().as_edge())
            .and_then(|d| d.pcurve_for(surface, edge.location()))
        else {
            return Ok(None);
        };
        let reversed = edge.orientation() == Orientation::Reversed;
        let (ids, range) = match repr {
            EdgeRepr::PCurve { curve, range, .. } => (vec![*curve], *range),
            EdgeRepr::Seam {
                forward,
                reversed: back,
                range,
                ..
            } => {
                let preferred = if reversed {
                    [*back, *forward]
                } else {
                    [*forward, *back]
                };
                (preferred.to_vec(), *range)
            }
            _ => return Ok(None),
        };
        let (t0, t1) = if reversed { (range.1, range.0) } else { range };
        // Of the candidate sides, the one whose start lies nearest the walk,
        // after folding by whole periods.
        let mut best: Option<(f64, Segment)> = None;
        for id in ids {
            let Some(curve) = model.geometry().pcurve(id) else {
                return Ok(None);
            };
            let start = curve.derivatives_at(t0, 0, tol)?[0];
            let start = Point2::ORIGIN + if swapped { swap(start) } else { start };
            let shift = match last {
                Some(at) => fold(at - start, period),
                None => Vector2::new(0.0, 0.0),
            };
            let miss = last.map_or(0.0, |at| (start + shift).distance(at));
            if best.as_ref().is_none_or(|(held, _)| miss < *held) {
                best = Some((
                    miss,
                    Segment {
                        edge: edge.clone(),
                        curve: curve.clone(),
                        t0,
                        t1,
                        shift,
                        swapped,
                        ribbon: None,
                    },
                ));
            }
        }
        let Some((_, mut segment)) = best else {
            return Ok(None);
        };
        if strict {
            match fit_to_edge(model, edge, placed, split, &segment, tol)? {
                Fit::Along => {}
                Fit::Beside(ribbon) => segment.ribbon = Some(*ribbon),
                Fit::Off => return Ok(None),
            }
        }
        last = Some(segment.at(segment.t1, tol)?.0);
        segments.push(segment);
    }
    if segments.is_empty() {
        return Ok(None);
    }
    Ok(Some(segments))
}

/// How far, in confusion distances, a piece's lifted pcurve on a curve
/// with a closed form may run beside the curve past what the edge states,
/// and still be integrated with the strip between them: a thousandth of a
/// millimetre at millimetre tolerances. The strip's rulings are straight,
/// and a ruled strip of width `w` departs from any smooth surface through
/// both its sides by about `w^2` times the curvature, so what it leaves
/// out of a volume goes as `w^3`.
const BESIDE: f64 = 1e4;

/// How a piece's lifted pcurve lies against its edge's own curve.
enum Fit {
    /// Along it, to a confusion distance; or the edge has no curve of its
    /// own (a pole) to stray from; or further than [`BESIDE`] confusion
    /// distances but within the edge's stated tolerance, which then owns
    /// the gap.
    Along,
    /// Beside it, further than a confusion distance but within the edge's
    /// stated tolerance, or on a curve with a closed form within [`BESIDE`]
    /// confusion distances: a fitted section, or a curve whose edge took a
    /// curve close by for its own, or a chord standing for an arc. The
    /// strip between is integrated with the face.
    Beside(Box<Ribbon>),
    /// Further: the region the pcurve bounds is not the face's, and the
    /// face is left to the mesh, which takes its boundary from the edge.
    Off,
}

/// An edge's own curve and its range, or `None` where the edge names a
/// curve not in the model.
type PlacedCurve = Option<(Curve, (f64, f64))>;

/// An edge's own curve placed as `split` leaves its face's surface, with
/// its range carried across: `None` for an edge with no curve, and
/// `Some(None)` for one naming a curve not in the model.
fn placed_curve(
    model: &Model,
    edge: &Shape,
    split: &Split,
    tol: Tolerances,
) -> OgeomResult<Option<PlacedCurve>> {
    let Some(EdgeRepr::Curve3d { curve, range, .. }) = model
        .node(edge)
        .and_then(|n| n.data().as_edge())
        .and_then(|d| d.curve3d())
    else {
        return Ok(None);
    };
    let Some(stored) = model.geometry().curve(*curve) else {
        return Ok(Some(None));
    };
    // The edge's placement may scale against the face's, which rescales a
    // length parameter: its range is carried across with the curve.
    let mut curve = stored
        .clone()
        .transformed(&split.unscaled(&edge.transform(model.datums())?)?, tol)?;
    if let Some(shift) = split.shift() {
        curve = curve.transformed(&shift, tol)?;
    }
    let (from, to) = (stored.domain(), curve.domain());
    let range = (
        ogeom_geom::carried(range.0, from, to),
        ogeom_geom::carried(range.1, from, to),
    );
    Ok(Some(Some((curve, range))))
}

/// How a piece's pcurve, lifted through the surface, lies against its
/// edge's own curve, as [`lifted_off`] bounds the distance between them.
fn fit_to_edge(
    model: &Model,
    edge: &Shape,
    placed: &SurfaceGeometry,
    split: &Split,
    segment: &Segment,
    tol: Tolerances,
) -> OgeomResult<Fit> {
    let Some(found) = placed_curve(model, edge, split, tol)? else {
        return Ok(Fit::Along);
    };
    let Some((curve, range)) = found else {
        return Ok(Fit::Off);
    };
    let range = &range;
    let stated = model
        .node(edge)
        .and_then(|n| n.data().as_edge())
        .map_or(0.0, |d| d.tolerance.get());
    let reach = (tol.confusion() * 100.0).max(stated);
    let lifted = |t: f64| -> OgeomResult<Point> {
        let (at, _) = segment.at(t, tol)?;
        let at = into_domain(placed, at);
        placed.point_at(at.x, at.y, tol)
    };
    // Bounded, not sampled: a narrow lobe of either curve between samples
    // would read as the two agreeing.
    let gap = lifted_off(&curve, *range, placed, segment, reach, tol)?;
    let seen = gap.widest;
    if seen <= tol.confusion() {
        return Ok(Fit::Along);
    }
    // The bound is sharp to a quarter of a confusion distance about
    // `reach`, and an edge stating the gap it was measured at states it to
    // about as much. A piece standing further off than the edge states
    // over a short stretch (a swing round a pole, a fit measured at
    // samples) moves the region it bounds by no more than the strip
    // between it and the curve, which averaging within `reach` keeps
    // within what the edge states for its length.
    let within_stated = seen <= reach + tol.confusion() || gap.mean <= reach + tol.confusion();
    // A curve with a closed form carries no fit error of its own, so a
    // pcurve standing off it past what the edge states is another curve's
    // description beside it: two edges a little apart taken for one. The
    // strip is integrated there all the same, to [`BESIDE`]. Within the
    // stated tolerance the strip is the face's to close however wide it
    // is: an edge taking a straight chord or an arc for a curved section
    // states the chord's sag, its neighbour across the edge is bounded by
    // the chord, and so is a fitted curve's neighbour by the fit.
    let exact = matches!(
        curve,
        Curve::Line(_)
            | Curve::Circle(_)
            | Curve::Ellipse(_)
            | Curve::Hyperbola(_)
            | Curve::Parabola(_)
    );
    if !within_stated && !exact {
        return Ok(Fit::Off);
    }
    let widest_strip = if within_stated {
        (tol.confusion() * BESIDE).max(stated).max(seen)
    } else {
        tol.confusion() * BESIDE
    };
    if seen > widest_strip + tol.confusion() {
        return Ok(Fit::Off);
    }
    // Which way the curve runs along the piece: the reading that keeps
    // the piece's points nearer the curve's at the same share of the way,
    // the quarter points included so a closed curve is told apart too.
    let mut ahead = 0.0;
    let mut behind = 0.0;
    for k in 0..=4 {
        let share = f64::from(k) / 4.0;
        let at = lifted(segment.t0 + (segment.t1 - segment.t0) * share)?;
        ahead += at.distance(curve.point_at(range.0 + (range.1 - range.0) * share, tol)?);
        behind += at.distance(curve.point_at(range.1 + (range.0 - range.1) * share, tol)?);
    }
    let ends = if ahead <= behind {
        *range
    } else {
        (range.1, range.0)
    };
    let mut ribbon = Ribbon {
        area: !within_stated || (exact && seen > tol.confusion() * 100.0),
        curve,
        range: *range,
        ends,
        reach: 0.0,
        limit: widest_strip,
        feet: Vec::new(),
        breaks: Vec::new(),
        lobes: OnceLock::new(),
    };
    // Beside the curve all the way, ends included.
    let Some(widest) = ribbon.trace(placed, segment, seen, widest_strip, tol)? else {
        return Ok(if within_stated { Fit::Along } else { Fit::Off });
    };
    ribbon.reach = widest;
    ribbon.limit = (4.0 * widest).max(widest_strip);
    Ok(Fit::Beside(Box::new(ribbon)))
}

/// How far a piece's pcurve, lifted through `placed`, may stand off its
/// edge's `curve` over `range`: a bound on the distance between the two
/// over the whole piece, not a reading at some points of it. Sharp to a
/// quarter of a confusion distance where the two agree to one, or where it
/// nears `reach`; elsewhere it may stand wider, though not past `reach`
/// unless the gap does.
///
/// A line, a circle or an ellipse against a line, a circle, an ellipse or
/// an iso line of an analytic surface is bounded in closed form
/// ([`closed_gap`](crate::pcurve_gap::closed_gap)). Any other pair is
/// bounded between samples by
/// [`widest_refined`](crate::pcurve_gap::widest_refined), each span cut at
/// every knot of either curve and every knot line of either surface it
/// crosses, so no span holds a change of piece: the gap between the points
/// the same share of the way along each. Where that stands past a
/// confusion distance the two may run at different paces, and each is
/// also bounded against the nearest point of the other found from there;
/// the narrower bound stands. The curve is read only over the stretch
/// between the feet of the piece's ends, since an edge's curve and pcurve
/// may each end anywhere within their vertex's tolerance. Where the bound
/// passes `reach`, the strip between the two averaged over their lengths
/// is bounded too (see [`Gap`]).
///
/// Found once for each piece while [`remembering_fits`] runs.
fn lifted_off(
    curve: &Curve,
    range: (f64, f64),
    placed: &SurfaceGeometry,
    segment: &Segment,
    reach: f64,
    tol: Tolerances,
) -> OgeomResult<Gap> {
    let key = (
        (segment.edge.node(), segment.edge.location().clone()),
        segment.curve.clone(),
        reach.to_bits(),
    );
    let held = FITS.with(|fits| {
        fits.borrow().as_ref().and_then(|fits| {
            fits.iter()
                .find(|(edge, curve, reach, _)| (edge, curve, reach) == (&key.0, &key.1, &key.2))
                .map(|(.., gap)| *gap)
        })
    });
    if let Some(gap) = held {
        return Ok(gap);
    }
    let gap = bound_lifted_off(curve, range, placed, segment, reach, tol)?;
    FITS.with(|fits| {
        if let Some(fits) = fits.borrow_mut().as_mut() {
            fits.push((key.0, key.1, key.2, gap));
        }
    });
    Ok(gap)
}

/// How far a piece's lifted pcurve stands off its edge's curve.
#[derive(Clone, Copy, Debug)]
struct Gap {
    /// A bound on the distance over the whole piece.
    widest: f64,
    /// Where `widest` passes the reach it was read against, a bound on the
    /// strip between the two averaged over their lengths, read each way
    /// round and the wider kept; otherwise `widest`.
    mean: f64,
}

/// [`lifted_off`], found afresh.
fn bound_lifted_off(
    curve: &Curve,
    range: (f64, f64),
    placed: &SurfaceGeometry,
    segment: &Segment,
    reach: f64,
    tol: Tolerances,
) -> OgeomResult<Gap> {
    let (lo, hi) = (segment.t0.min(segment.t1), segment.t0.max(segment.t1));
    if !segment.swapped
        && let Some((gap, margin)) = crate::pcurve_gap::closed_gap(
            (curve, range),
            (&segment.curve, (lo, hi)),
            placed,
            reach,
            tol,
        )
    {
        return Ok(Gap {
            widest: gap + margin,
            mean: gap + margin,
        });
    }
    // A point the surface refuses leaves the bound unfound, not its span
    // bounded by the samples beside it.
    let lift = |t: f64| -> OgeomResult<(Point, Vector)> {
        #[cfg(test)]
        READINGS.with(|n| n.set(n.get() + 1));
        let (at, along) = segment.at(t, tol)?;
        let at = into_domain(placed, at);
        let (du, dv) = placed.d1_at(at.x, at.y, tol)?;
        Ok((
            placed.point_at(at.x, at.y, tol)?,
            du * along.x + dv * along.y,
        ))
    };
    let on_curve = |f: f64| range.0 + (range.1 - range.0) * f;
    let on_piece = |f: f64| lo + (hi - lo) * f;
    let direct = |f: f64| -> OgeomResult<Option<Vector>> {
        let (point, _) = lift(on_piece(f))?;
        Ok(Some(point - curve.point_at(on_curve(f), tol)?))
    };
    // Each way round, from every point of one to a point of the other: the
    // point found by Newton's method from the same share of the way along,
    // or from the same share the other way round where that stands nearer.
    // Any point of the other bounds the distance to it from above.
    let (clo, chi) = (range.0.min(range.1), range.0.max(range.1));
    let onto_curve = |f: f64| -> OgeomResult<Option<Vector>> {
        let (point, _) = lift(on_piece(f))?;
        let (ahead, behind) = (on_curve(f), on_curve(1.0 - f));
        let guess = if curve.point_at(ahead, tol)?.distance(point)
            <= curve.point_at(behind, tol)?.distance(point)
        {
            ahead
        } else {
            behind
        };
        let tau = foot_on(curve, (clo, chi), point, guess, tol)?;
        Ok(Some(point - curve.point_at(tau, tol)?))
    };
    let mut breaks = curve_breaks_within(curve, range, &segment.edge, tol)?;
    breaks.extend(crate::pcurve_gap::pcurve_breaks(&segment.curve, (lo, hi)));
    let lines = knot_lines(placed);
    if hi > lo && !(lines.0.is_empty() && lines.1.is_empty()) {
        let periods = closure_periods(placed, tol);
        for t in knot_breaks(segment, &lines, periods, tol)? {
            breaks.push((t - lo) / (hi - lo));
        }
    }
    // The points every span of the refinement starts from: a sample past a
    // confusion distance among them shows the two do not agree to one, and
    // spares the finest refinement.
    let mut cuts: Vec<f64> = (0..=SPANS_AT_FIRST)
        .map(|k| f64::from(k) / f64::from(SPANS_AT_FIRST))
        .chain(breaks.iter().copied().filter(|f| *f > 0.0 && *f < 1.0))
        .collect();
    cuts.sort_by(f64::total_cmp);
    cuts.dedup();
    let settle = tol.confusion() * 0.25;
    // The lifted cuts, read once, bracket a search where Newton's method
    // stalls.
    let lifted_cuts = std::cell::OnceCell::new();
    // The stretch of the curve the piece runs beside: an edge's curve and
    // pcurve may each end anywhere within their vertex's tolerance, so the
    // curve may run on past the piece's end. Each end of the curve's range
    // is moved to the foot, found from there, of the piece's end nearest
    // it; a closed curve's ends stay where both of the piece's ends are.
    let covered = std::cell::OnceCell::new();
    let on_covered = |f: f64| -> OgeomResult<f64> {
        let [a, b] = match covered.get() {
            Some(held) => *held,
            None => {
                let (start, end) = (lift(lo)?.0, lift(hi)?.0);
                let mut found = [range.0, range.1];
                for at in &mut found {
                    let ours = curve.point_at(*at, tol)?;
                    let nearer = if start.distance(ours) <= end.distance(ours) {
                        start
                    } else {
                        end
                    };
                    *at = foot_on(curve, (clo, chi), nearer, *at, tol)?;
                }
                *covered.get_or_init(|| found)
            }
        };
        Ok(a + (b - a) * f)
    };
    let onto_piece = |f: f64| -> OgeomResult<Option<Vector>> {
        let target = curve.point_at(on_covered(f)?, tol)?;
        let (ahead, behind) = (lift(on_piece(f))?.0, lift(on_piece(1.0 - f))?.0);
        let mut t = if ahead.distance(target) <= behind.distance(target) {
            on_piece(f)
        } else {
            on_piece(1.0 - f)
        };
        // Gauss-Newton on the offset square to the lifted piece, each step
        // kept only where it comes nearer.
        let (mut point, mut along) = lift(t)?;
        for _ in 0..30 {
            let speed = along.dot(along);
            if speed <= 0.0 {
                break;
            }
            let next = (t - (point - target).dot(along) / speed).clamp(lo, hi);
            let (p, d) = lift(next)?;
            if p.distance(target) >= point.distance(target) {
                break;
            }
            (t, point, along) = (next, p, d);
        }
        let offset = point - target;
        let square = offset.dot(along).abs() <= 1e-6 * offset.magnitude() * along.magnitude()
            && along.magnitude() > 0.0;
        if offset.magnitude() <= settle || square {
            return Ok(Some(-offset));
        }
        // Stalled short of a foot, as where the lift's speed vanishes (a
        // pcurve ending where its surface's chart pinches): a golden-section
        // search between the lifted cuts either side of the nearest one.
        // Any point of the piece bounds the distance from above, so the
        // search only sharpens it.
        let cuts_lifted: &Vec<(f64, Point)> = match lifted_cuts.get() {
            Some(held) => held,
            None => {
                let mut held = Vec::with_capacity(cuts.len());
                for &c in &cuts {
                    held.push((on_piece(c), lift(on_piece(c))?.0));
                }
                lifted_cuts.get_or_init(|| held)
            }
        };
        let Some(nearest) = (0..cuts_lifted.len()).min_by(|&a, &b| {
            cuts_lifted[a]
                .1
                .distance(target)
                .total_cmp(&cuts_lifted[b].1.distance(target))
        }) else {
            return Ok(Some(-offset));
        };
        let mut best = point;
        if cuts_lifted[nearest].1.distance(target) < best.distance(target) {
            best = cuts_lifted[nearest].1;
        }
        let (mut a, mut b) = (
            cuts_lifted[nearest.saturating_sub(1)].0,
            cuts_lifted[(nearest + 1).min(cuts_lifted.len() - 1)].0,
        );
        let ratio = (5.0_f64.sqrt() - 1.0) / 2.0;
        for _ in 0..60 {
            let (c, d) = (b - (b - a) * ratio, a + (b - a) * ratio);
            let (pc, pd) = (lift(c)?.0, lift(d)?.0);
            for p in [pc, pd] {
                if p.distance(target) < best.distance(target) {
                    best = p;
                }
            }
            if pc.distance(target) < pd.distance(target) {
                b = d;
            } else {
                a = c;
            }
        }
        Ok(Some(target - best))
    };
    let widest_sample = |read: &dyn Fn(f64) -> OgeomResult<Option<Vector>>| -> OgeomResult<f64> {
        let mut widest: f64 = 0.0;
        for &f in &cuts {
            if let Some(g) = read(f)? {
                widest = widest.max(g.magnitude());
            }
        }
        Ok(widest)
    };
    let wide = (hi - lo).abs().max((range.1 - range.0).abs());
    let finest = tol.parametric() / wide.max(tol.parametric());
    // Whether the two agree to a confusion distance, each span refined
    // until it is bounded within half of one or bends by less than a
    // quarter; and otherwise, how far apart they stand at most, each span
    // refined until it is bounded within `reach` or bends as little: the
    // bound is then as sharp as a quarter of a confusion distance where it
    // passes `reach`, and no sharper than it needs elsewhere.
    let bounded = |read: &dyn Fn(f64) -> OgeomResult<Option<Vector>>| -> OgeomResult<f64> {
        let sampled = widest_sample(read)?;
        if sampled <= tol.confusion() {
            let along = crate::pcurve_gap::widest_refined(
                &read,
                &breaks,
                tol.confusion() * 0.5,
                settle,
                finest,
            )?;
            if along <= tol.confusion() {
                return Ok(along);
            }
        }
        crate::pcurve_gap::widest_refined(&read, &breaks, reach, settle, finest)
    };
    let within = |widest: f64| Gap {
        widest,
        mean: widest,
    };
    let off = bounded(&direct)?;
    if off <= tol.confusion() {
        return Ok(within(off));
    }
    // Past a confusion distance the two may only run at different paces,
    // and the nearest points say how far apart they lie: read where the
    // same shares stand past `reach`, or where the nearest points sample
    // as agreeing to a confusion distance.
    if off <= reach + tol.confusion() && widest_sample(&onto_curve)? > tol.confusion() {
        return Ok(within(off));
    }
    let one_way = bounded(&onto_curve)?;
    let widest = if one_way >= off {
        off
    } else {
        off.min(one_way.max(bounded(&onto_piece)?))
    };
    if widest <= reach + tol.confusion() {
        return Ok(within(widest));
    }
    // The strip between the two averaged over its length, each way round:
    // each span bounded as `widest_refined` bounds it and weighed by its
    // chords, refined until its middle bends within an eighth of `reach`
    // off its chord.
    let from_piece = |f: f64| -> OgeomResult<Option<(Vector, Point)>> {
        let Some(gap) = onto_curve(f)? else {
            return Ok(None);
        };
        Ok(Some((gap, lift(on_piece(f))?.0)))
    };
    let from_curve = |f: f64| -> OgeomResult<Option<(Vector, Point)>> {
        let Some(gap) = onto_piece(f)? else {
            return Ok(None);
        };
        Ok(Some((gap, curve.point_at(on_covered(f)?, tol)?)))
    };
    let piece_mean = mean_refined(&from_piece, &cuts, reach * 0.125, finest)?;
    let curve_mean = mean_refined(&from_curve, &cuts, reach * 0.125, finest)?;
    Ok(Gap {
        widest,
        mean: piece_mean.max(curve_mean),
    })
}

/// The mean of `|gap(f)|` over `[0, 1]`, weighed by the length of the path
/// `gap` also gives the points of, bounded from above: each span between
/// `cuts` is bounded as [`widest_refined`](crate::pcurve_gap::widest_refined)
/// bounds it (its widest sample and how far its middle bends off the chord)
/// and weighed by the two chords through its middle, and halved until that
/// bend is within `settle` or the span is narrower than `finest`. A sample
/// that cannot be had leaves the mean unbounded.
fn mean_refined(
    gap: &dyn Fn(f64) -> OgeomResult<Option<(Vector, Point)>>,
    cuts: &[f64],
    settle: f64,
    finest: f64,
) -> OgeomResult<f64> {
    let mut at = Vec::with_capacity(cuts.len());
    for &f in cuts {
        let Some(found) = gap(f)? else {
            return Ok(f64::INFINITY);
        };
        at.push((f, found));
    }
    let mut spans: Vec<_> = at.windows(2).map(|w| (w[0], w[1])).collect();
    let (mut strip, mut length) = (0.0, 0.0);
    let mut widest: f64 = 0.0;
    while let Some(((a, (va, pa)), (b, (vb, pb)))) = spans.pop() {
        let middle = f64::midpoint(a, b);
        let Some((vm, pm)) = gap(middle)? else {
            return Ok(f64::INFINITY);
        };
        let bent = (vm - (va + vb) * 0.5).magnitude();
        if bent <= settle || b - a <= finest {
            let bound = va.magnitude().max(vm.magnitude()).max(vb.magnitude()) + bent;
            let long = pa.distance(pm) + pm.distance(pb);
            strip += bound * long;
            length += long;
            widest = widest.max(bound);
        } else {
            spans.push(((a, (va, pa)), (middle, (vm, pm))));
            spans.push(((middle, (vm, pm)), (b, (vb, pb))));
        }
    }
    Ok(if length > 0.0 { strip / length } else { widest })
}

/// A bound [`lifted_off`] found: the piece's edge occurrence, its pcurve,
/// the reach it was read against, and the bound.
type Remembered = (
    (ogeom_topo::TShapeId, ogeom_topo::Location),
    PlanarCurve,
    u64,
    Gap,
);

std::thread_local! {
    /// The bounds found while [`remembering_fits`] runs on this thread.
    static FITS: std::cell::RefCell<Option<Vec<Remembered>>> =
        const { std::cell::RefCell::new(None) };
}

/// Runs `f` with every bound [`lifted_off`] finds on this thread kept for
/// the rest of it: the closed forms' gate on a face and the face's chart
/// walk then bound each of its pieces once.
pub(crate) fn remembering_fits<R>(f: impl FnOnce() -> R) -> R {
    struct Restore(Option<Vec<Remembered>>);
    impl Drop for Restore {
        fn drop(&mut self) {
            let held = self.0.take();
            FITS.with(|fits| *fits.borrow_mut() = held);
        }
    }
    let _restore = Restore(FITS.with(|fits| fits.replace(Some(Vec::new()))));
    f()
}

#[cfg(test)]
std::thread_local! {
    /// The points [`bound_lifted_off`] has lifted on this thread.
    static READINGS: core::cell::Cell<usize> = const { core::cell::Cell::new(0) };
}

/// The spans [`widest_refined`](crate::pcurve_gap::widest_refined) cuts a
/// stretch into before any break.
const SPANS_AT_FIRST: u32 = 32;

/// Where `curve`'s smoothness may drop inside `range`, as fractions of the
/// way along it: a spline's knots, a trimmed spline's, and a curve drawn on
/// a surface's, its pcurve's knots and where that crosses the surface's
/// knot lines.
fn curve_breaks_within(
    curve: &Curve,
    range: (f64, f64),
    edge: &Shape,
    tol: Tolerances,
) -> OgeomResult<Vec<f64>> {
    Ok(match curve {
        Curve::BSpline(_) => crate::pcurve_gap::curve_breaks(curve, range),
        Curve::Trimmed(trimmed) => {
            // Within its domain, the basis's parameter, or mirrored across
            // the domain: the same shares of the basis's stretch.
            let (a, b) = trimmed.domain();
            let basis = if trimmed.is_reversed() {
                (a + b - range.0, a + b - range.1)
            } else {
                range
            };
            curve_breaks_within(trimmed.basis(), basis, edge, tol)?
        }
        Curve::OnSurface(on) => {
            let mut breaks = crate::pcurve_gap::pcurve_breaks(on.pcurve(), range);
            let lines = knot_lines(on.surface());
            if range.1 != range.0 && !(lines.0.is_empty() && lines.1.is_empty()) {
                let drawn = Segment {
                    edge: edge.clone(),
                    curve: on.pcurve().clone(),
                    t0: range.0,
                    t1: range.1,
                    shift: Vector2::new(0.0, 0.0),
                    swapped: false,
                    ribbon: None,
                };
                let periods = closure_periods(on.surface(), tol);
                for t in knot_breaks(&drawn, &lines, periods, tol)? {
                    breaks.push((t - range.0) / (range.1 - range.0));
                }
            }
            breaks
        }
        _ => Vec::new(),
    })
}

/// A chart point brought into the surface's domain where a pcurve fitted
/// along its border strays past it by rounding, a millionth of the span or
/// less; any further is left for the evaluation to refuse.
pub(crate) fn into_domain(surface: &SurfaceGeometry, at: Point2) -> Point2 {
    let ((u0, u1), (v0, v1)) = surface.domain();
    let onto = |x: f64, lo: f64, hi: f64, periodic: bool| {
        let slack = (hi - lo) * 1e-6;
        if periodic || !(lo..=hi).contains(&x) && (x < lo - slack || x > hi + slack) {
            x
        } else {
            x.clamp(lo, hi)
        }
    };
    Point2::new(
        onto(at.x, u0, u1, surface.is_periodic_u()),
        onto(at.y, v0, v1, surface.is_periodic_v()),
    )
}

/// The parameter of `curve` over `range` nearest `target`, and how far it
/// lies: the nearest of a sampling, settled by golden section.
fn nearest_on(
    curve: &Curve,
    range: (f64, f64),
    target: Point,
    tol: Tolerances,
) -> OgeomResult<(f64, f64)> {
    const SAMPLES: u32 = 32;
    let at = |t: f64| -> OgeomResult<f64> { Ok(curve.point_at(t, tol)?.distance(target)) };
    let step = (range.1 - range.0) / f64::from(SAMPLES);
    let mut best = (range.0, at(range.0)?);
    for k in 1..=SAMPLES {
        let t = range.0 + step * f64::from(k);
        let d = at(t)?;
        if d < best.1 {
            best = (t, d);
        }
    }
    let (mut a, mut b) = (
        (best.0 - step).max(range.0.min(range.1)),
        (best.0 + step).min(range.0.max(range.1)),
    );
    let ratio = (5.0_f64.sqrt() - 1.0) / 2.0;
    for _ in 0..60 {
        let (c, d) = (b - (b - a) * ratio, a + (b - a) * ratio);
        if at(c)? < at(d)? {
            b = d;
        } else {
            a = c;
        }
    }
    let middle = f64::midpoint(a, b);
    let settled = at(middle)?;
    Ok(if settled < best.1 {
        (middle, settled)
    } else {
        best
    })
}

/// The whole number of periods nearest to `gap`, along each periodic
/// direction.
fn fold(gap: Vector2, period: Vector2) -> Vector2 {
    let along = |g: f64, p: f64| if p > 0.0 { (g / p).round() * p } else { 0.0 };
    Vector2::new(along(gap.x, period.x), along(gap.y, period.y))
}

/// The most times a panel's inner panels are halved, and the panels a face
/// may evaluate in all against those it starts from, as `2^DOUBLINGS`,
/// before the face is left to the mesh.
const DOUBLINGS: u32 = 5;

/// The most times a panel is halved: down to where a kink inside it costs
/// a rounding.
const HALVINGS: u32 = 40;

/// The most samples one integral of a face takes before the face is left
/// to the mesh. The samples are counted before they are evaluated: the
/// first reading of all the panels, read off each panel's middle, and
/// then each inner panel as it is read, so no face spends more. A face
/// whose inner integrals cross many knot lines of its surface along `u`,
/// with a boundary crossing as many, takes their square: a band crossing
/// every span both ways of a patch of 300 by 150 knot lines takes `8e7`,
/// some twelve seconds, and of 400 by 200, `1.4e8`.
const WORK: usize = 1 << 28;

/// The samples one integral of a face has taken, against [`WORK`].
#[derive(Default)]
struct Work {
    taken: std::cell::Cell<usize>,
}

impl Work {
    /// Takes `samples` more, or refuses where that passes [`WORK`].
    fn take(&self, samples: usize) -> OgeomResult<()> {
        let taken = self.taken.get().saturating_add(samples);
        self.taken.set(taken);
        if taken > WORK {
            ogeom_core::ogeom_bail!(
                NotDone,
                "a face's integral needing more than {WORK} samples"
            );
        }
        Ok(())
    }
}

#[cfg(feature = "test-hooks")]
std::thread_local! {
    static CHART_SAMPLES: std::cell::Cell<Option<usize>> = const { std::cell::Cell::new(None) };
}

/// Run `f` and count the samples the chart integrals it runs on this
/// thread take, refused ones included: a measure of their work that,
/// unlike their time, does not move with the machine. Present only with
/// the `test-hooks` feature.
#[cfg(feature = "test-hooks")]
pub fn chart_samples_counted<R>(f: impl FnOnce() -> R) -> (R, usize) {
    struct Restore(Option<usize>);
    impl Drop for Restore {
        fn drop(&mut self) {
            CHART_SAMPLES.set(self.0);
        }
    }
    let restore = Restore(CHART_SAMPLES.replace(Some(0)));
    let out = f();
    let counted = CHART_SAMPLES.get().unwrap_or_default();
    drop(restore);
    (out, counted)
}

/// What the panels may miss in all, relative to the size of what they
/// integrate.
const AGREE: f64 = 1e-12;

/// What the panels' estimates may miss by in all through rounding alone,
/// relative to the sum of their samples' magnitudes.
const ROUNDING: f64 = 64.0 * f64::EPSILON;

/// A quarter turn: the widest panel on an angular parameter, over which a
/// trigonometric polynomial integrates to rounding under the ten-point
/// rule.
const QUARTER: f64 = core::f64::consts::FRAC_PI_2;

/// The boundary rules a short panel may take, by their number of points.
const ORDERS: [usize; 5] = [3, 4, 5, 6, 7];

/// The Gauss-Legendre rules of [`ORDERS`] on `[-1, 1]`: nodes and weights.
const RULES: [(&[f64], &[f64]); 5] = [
    (
        &[-0.7745966692414834, 0.0, 0.7745966692414834],
        &[0.5555555555555557, 0.8888888888888888, 0.5555555555555557],
    ),
    (
        &[
            -0.8611363115940526,
            -0.33998104358485626,
            0.33998104358485626,
            0.8611363115940526,
        ],
        &[
            0.34785484513745357,
            0.6521451548625464,
            0.6521451548625464,
            0.34785484513745357,
        ],
    ),
    (
        &[
            -0.906179845938664,
            -0.5384693101056831,
            0.0,
            0.5384693101056831,
            0.906179845938664,
        ],
        &[
            0.23692688505618928,
            0.4786286704993663,
            0.5688888888888887,
            0.4786286704993663,
            0.23692688505618928,
        ],
    ),
    (
        &[
            -0.9324695142031519,
            -0.6612093864662645,
            -0.2386191860831969,
            0.2386191860831969,
            0.6612093864662645,
            0.9324695142031519,
        ],
        &[
            0.17132449237917027,
            0.3607615730481387,
            0.46791393457269104,
            0.46791393457269104,
            0.3607615730481387,
            0.17132449237917027,
        ],
    ),
    (
        &[
            -0.9491079123427586,
            -0.7415311855993945,
            -0.4058451513773972,
            0.0,
            0.4058451513773972,
            0.7415311855993945,
            0.9491079123427586,
        ],
        &[
            0.12948496616886973,
            0.27970539148927687,
            0.3818300505051187,
            0.4179591836734693,
            0.3818300505051187,
            0.27970539148927687,
            0.12948496616886973,
        ],
    ),
];

/// The highest frequency taken for a boundary integrand in an angle: the
/// second moments' on a sphere or a torus, a cubic in the point times the
/// `n dA`.
const FREQUENCY: f64 = 6.0;

/// What a boundary panel's rule may miss by, against the panel's own size:
/// below what ten points over a quarter turn are bounded by.
const PANEL_MISS: f64 = 1e-16;

/// The `order`-point Gauss-Legendre rule on `[a, b]`: one of [`ORDERS`],
/// or ten points.
fn rule(order: usize, a: f64, b: f64) -> Vec<(f64, f64)> {
    let (half, middle) = ((b - a) * 0.5, f64::midpoint(a, b));
    match ORDERS.iter().position(|&n| n == order) {
        Some(i) => {
            let (nodes, weights) = RULES[i];
            nodes
                .iter()
                .zip(weights)
                .map(|(x, w)| (middle + half * x, w * half))
                .collect()
        }
        None => gauss_legendre_rule(a, b).to_vec(),
    }
}

/// One sample of a face's integral: the surface point, its outward
/// `Su x Sv`, and the quadrature weight.
type Sample = (Point, Vector, f64);

/// What a face is integrated for, which says which measures a panel's
/// estimates must agree on before it is taken.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum Measure {
    /// The area and its moments: the estimates agree on `|n dA|`, `n dA`
    /// and the flux of the point.
    Area,
    /// The volume and its moments, which integrate `n dA` times a
    /// polynomial in the point: the estimates agree on `n dA` and on the
    /// flux integrands of the volume, its first moments and its second,
    /// never on `|n dA|`. Near a fold of the surface `|n|` almost vanishes
    /// and its square root converges slowly, which says nothing about a
    /// volume.
    Volume,
}

/// The measures a panel's estimates are compared by: `|n dA|` (an area's
/// only), `n dA`, the flux of the point, and a volume's first and second
/// moment integrands.
const PROXIES: usize = 17;
type Proxy = [f64; PROXIES];

/// The [`PROXIES`] measures at one sample, for `measure`, and the farthest
/// a volume's sample has been from `reference` (squared).
struct Proxies {
    measure: Measure,
    reference: Point,
    /// The chart's size, which the flux is taken against.
    size: f64,
    reach: f64,
}

impl Proxies {
    fn at(&mut self, p: Point, n: Vector) -> Proxy {
        if self.measure == Measure::Volume {
            let e = p - self.reference;
            self.reach = self.reach.max(e.dot(e));
        }
        self.row(p, n)
    }

    /// The [`PROXIES`] measures at one sample.
    fn row(&self, p: Point, n: Vector) -> Proxy {
        let mut row = [0.0; PROXIES];
        let e = p - self.reference;
        let flux = e.dot(n) / self.size;
        match self.measure {
            Measure::Area => {
                row[..5].copy_from_slice(&[n.magnitude(), n.x, n.y, n.z, flux]);
            }
            Measure::Volume => {
                row[1..5].copy_from_slice(&[n.x, n.y, n.z, flux]);
                // The first and second moments' fields (see `mass`): the
                // point's moment times the flux of the point.
                let q = [e.x, e.y, e.z];
                for i in 0..3 {
                    row[5 + i] = q[i] * flux;
                    for j in 0..3 {
                        row[8 + 3 * i + j] = q[i] * q[j] * flux;
                    }
                }
            }
        }
        row
    }
}

/// How far a sample's point and its `n` may stand from their exact values
/// through rounding alone: a bound in length, and in `n`'s own units.
///
/// A coordinate is stated to `eps` of its size, and a sum of terms to
/// `eps` of the terms' sizes: a surface's point carries `eps` of its own
/// size and of what its evaluation sums beside it (see
/// [`reach_of_surface`]), and its chart parameters `eps` of theirs, which
/// moves the point by `eps (|Su| |u| + |Sv| |v|)`. On a face spanning a
/// hair of a chart whose parameters are of order one, that last is a
/// sizable share of the face: parameters near `pi` on a ball of radius
/// ten carry `7e-15`, a part in `1e10` of a face `1e-4` across. A strip's
/// ruling is the difference of two such points, its `n` that ruling
/// crossed with the strip's sweep, so the ruling's rounding is all of the
/// `n`'s that matters however narrow the strip.
///
/// An inner sample's weight is a share of its panel's length, whose ends
/// are chart parameters stated to `eps` of their own size: a panel from
/// `a` to `b` is `eps (|a| + |b|)` off at most, which a short panel far out
/// in its chart, as from a start leaning along the face (see [`Base`]),
/// feels as a share of itself, `weight`.
#[derive(Clone, Copy, Default)]
struct Slack {
    point: f64,
    normal: f64,
    weight: f64,
}

impl Slack {
    /// A surface's point `p` at `(u, v)`, with derivatives `du` and `dv`,
    /// on a surface whose evaluation also sums `reach`.
    fn of_surface(p: Point, (u, v): (f64, f64), du: Vector, dv: Vector, reach: f64) -> f64 {
        f64::EPSILON
            * (p.to_vector().magnitude()
                + reach
                + du.magnitude() * u.abs()
                + dv.magnitude() * v.abs())
    }
}

impl Proxies {
    /// How far the [`PROXIES`] measures at a sample may stand from their
    /// exact values, its point and `n` standing within `slack`: each
    /// measure's first-order change, `e` being the point less the
    /// reference.
    fn slack(&self, p: Point, n: Vector, slack: Slack) -> Proxy {
        let mut row = [0.0; PROXIES];
        let values = self.row(p, n);
        let e = p - self.reference;
        let (dp, dn) = (slack.point, slack.normal);
        let flux = (e.magnitude() * dn + n.magnitude() * dp) / self.size;
        match self.measure {
            Measure::Area => row[..5].copy_from_slice(&[dn, dn, dn, dn, flux]),
            Measure::Volume => {
                row[1..5].copy_from_slice(&[dn, dn, dn, flux]);
                // `q_i (q . n)` moves by `|q_i|` times the flux's slack and
                // by `|q . n| dp`; `q_i q_j (q . n)` likewise.
                let q = [e.x.abs(), e.y.abs(), e.z.abs()];
                let along = e.dot(n).abs() / self.size;
                for i in 0..3 {
                    row[5 + i] = q[i] * flux + along * dp;
                    for j in 0..3 {
                        row[8 + 3 * i + j] = q[i] * q[j] * flux + (q[i] + q[j]) * along * dp;
                    }
                }
            }
        }
        for (x, value) in row.iter_mut().zip(values) {
            *x += value.abs() * slack.weight;
        }
        row
    }
}

/// `sum += row * w`, for each measure.
fn add_scaled(sum: &mut Proxy, row: &Proxy, w: f64) {
    for (s, x) in sum.iter_mut().zip(row) {
        *s += x * w;
    }
}

/// `sum += |row * w|`, for each measure: what a sum's rounding is in
/// proportion to.
fn add_magnitude(sum: &mut Proxy, row: &Proxy, w: f64) {
    for (s, x) in sum.iter_mut().zip(row) {
        *s += (x * w).abs();
    }
}

/// A piece of a face's boundary integral whose panels are refined each on
/// its own.
enum Piece<'a> {
    /// The strip beside a lifted piece (see [`Ribbon`]): the seven-point
    /// Kronrod rule along the piece, against the three-point Gauss rule on
    /// the same nodes.
    Strip {
        segment: &'a Segment,
        ribbon: &'a Ribbon,
        lobes: &'a [(f64, bool)],
        region: f64,
    },
    /// A boundary piece with no error bound on its rule, or on a surface
    /// whose inner integrals are not taken to rounding: the twenty-one-point
    /// Kronrod rule along it, against the ten-point Gauss rule.
    Boundary { segment: &'a Segment, region: f64 },
    /// A bridge (see `ChartFace::bridges`) on a surface whose inner
    /// integrals are not taken to rounding: the ten-point rule along it, as
    /// straight a step as the chart has, and only its inner panels refined.
    Bridge {
        start: Point2,
        step: Vector2,
        region: f64,
    },
}

/// One panel of a [`Piece`], as its estimates left it. Three sums are
/// read on its nodes: `KG`, the Kronrod rule along the panel over the
/// inner Gauss sums; `GG`, the Gauss rule along over the same; and `GK`,
/// the Gauss rule along over the inner Kronrod sums. The panel takes
/// `KG + GK - GG`, the Kronrod sum along it with the inner Kronrod rule's
/// correction carried at the Gauss nodes. `|KG - GG|` measures what the
/// rule along the panel misses, and `|GK - GG|` what the inner rule does
/// (zero where that is exact).
struct Panel {
    piece: usize,
    a: f64,
    b: f64,
    /// How many times the panel was halved from the piece's own panel.
    depth: u32,
    /// How many times its inner panels were halved.
    level: u32,
    value: Proxy,
    along: Proxy,
    across: Proxy,
    /// The sum of its samples' magnitudes, which its rounding is in
    /// proportion to.
    magnitude: Proxy,
    /// How far `along` and `across` may stand off through their samples'
    /// rounding (see [`Slack`]): each sample's [`Proxies::slack`] times
    /// the size of its weight in the two estimates; zero in a pass that
    /// does not read it.
    slack: Proxy,
}

/// The seven-point Kronrod rule extending the three-point Gauss rule on
/// `[-1, 1]`: the nodes it adds, and its weights at those and at the Gauss
/// nodes, positive halves, centre first.
const KRONROD7_NODES: [f64; 2] = [0.434_243_749_346_802_56, 0.960_491_268_708_020_3];
const KRONROD7_WEIGHTS: [f64; 2] = [0.401_397_414_775_962_2, 0.104_656_226_026_467_27];
const KRONROD7_AT_GAUSS: [f64; 2] = [0.450_916_538_658_474_14, 0.268_488_089_868_333_44];

/// The three-point Gauss and seven-point Kronrod pair on `[a, b]`: each
/// node with its Kronrod weight and its Gauss weight, zero at the nodes
/// Kronrod adds. The Kronrod rule is exact to degree ten.
fn kronrod_7(a: f64, b: f64) -> [(f64, f64, f64); 7] {
    let (half, middle) = ((b - a) * 0.5, f64::midpoint(a, b));
    let (gauss, gauss_weights) = RULES[0];
    let mut rule = [(0.0, 0.0, 0.0); 7];
    // The Gauss nodes run from -1 to 1, centre in the middle.
    for (i, (x, w)) in gauss.iter().zip(gauss_weights).enumerate() {
        let k = KRONROD7_AT_GAUSS[i.abs_diff(1)];
        rule[i] = (middle + half * x, k * half, w * half);
    }
    for (i, (x, w)) in KRONROD7_NODES.iter().zip(KRONROD7_WEIGHTS).enumerate() {
        rule[3 + 2 * i] = (middle - half * x, w * half, 0.0);
        rule[4 + 2 * i] = (middle + half * x, w * half, 0.0);
    }
    rule
}

impl ChartFace {
    /// Whether the face is a band whose region its edges' senses chose
    /// between the two its rims bound (see [`regions_of`]).
    pub(crate) const fn sensed(&self) -> bool {
        self.sensed
    }

    /// A point of the face's surface, to take moments from.
    pub(crate) fn anchor(&self, tol: Tolerances) -> OgeomResult<Point> {
        let segment = &self.loops[0].0[0];
        let (at, _) = segment.at(segment.t0, tol)?;
        let at = into_domain(&self.surface, at);
        Ok(self.split.point(self.surface.point_at(at.x, at.y, tol)?))
    }

    /// The face's integral summed into an accumulator from `fresh`: every
    /// sample is handed to `contribute` as the surface point less
    /// `reference`, in the world, its `n dA`
    /// with the weight's magnitude folded in, and the weight's sign (an area
    /// takes `|n dA|` times that sign, a volume the product). The samples
    /// whose rule takes the integrand to rounding are summed once; every
    /// other panel is refined on its own (see [`Panel`]) until what the
    /// panels still miss is below [`AGREE`] of what they sum, and the
    /// panels taken are summed then; `None` where they cannot get there.
    pub(crate) fn integrate<A: Clone>(
        &self,
        measure: Measure,
        reference: Point,
        tol: Tolerances,
        fresh: impl Fn() -> A,
        contribute: impl Fn(&mut A, Vector, Vector, f64),
        merge: impl Fn(&mut A, &A),
    ) -> Option<A> {
        self.adapt(measure, reference, tol, fresh, contribute, merge)
            .ok()
            .flatten()
    }

    /// [`ChartFace::integrate`], with a failed evaluation, or one past
    /// [`WORK`] samples, as an error.
    fn adapt<A: Clone>(
        &self,
        measure: Measure,
        reference: Point,
        tol: Tolerances,
        fresh: impl Fn() -> A,
        contribute: impl Fn(&mut A, Vector, Vector, f64),
        merge: impl Fn(&mut A, &A),
    ) -> OgeomResult<Option<A>> {
        let work = Work::default();
        let sum = self.adapt_with(measure, reference, tol, fresh, contribute, merge, &work);
        #[cfg(feature = "test-hooks")]
        CHART_SAMPLES.with(|counted| {
            if let Some(so_far) = counted.get() {
                counted.set(Some(so_far + work.taken.get()));
            }
        });
        sum
    }

    /// [`ChartFace::adapt`], its samples taken from `work`.
    ///
    /// The estimates are first read as they come. Only where they stall
    /// are the panels taken then read again with each estimate less what
    /// its samples' rounding may leave in it (see [`Slack`]), which costs a
    /// sum of its own at every sample, and refined on from there.
    #[allow(clippy::too_many_arguments)]
    fn adapt_with<A: Clone>(
        &self,
        measure: Measure,
        reference: Point,
        tol: Tolerances,
        fresh: impl Fn() -> A,
        contribute: impl Fn(&mut A, Vector, Vector, f64),
        merge: impl Fn(&mut A, &A),
        work: &Work,
    ) -> OgeomResult<Option<A>> {
        let mut less_rounding = false;
        // The face is integrated where its surface stands less the
        // placement's scale, and each sample carried into the world.
        let reference = self.split.unpoint(reference);
        let contribute = |sum: &mut A, p: Point, n_da: Vector, sign: f64| {
            contribute(
                sum,
                self.split.arm(p, reference),
                self.split.area(n_da),
                sign,
            );
        };
        let analytic = self.analytic();
        let exact_inner = self.exact_inner(measure);
        // An area's inner panel across which `|n|` dips is graded towards
        // the dip (see [`fold_in`]); an analytic surface's has none.
        let grade = measure == Measure::Area && !analytic;
        let mut proxies = Proxies {
            measure,
            reference,
            size: self.scale.max(1.0),
            reach: 0.0,
        };
        let mut sum = fresh();
        let mut exact = [0.0; PROXIES];
        let mut rounding = [0.0; PROXIES];
        let mut keep = |proxies: &mut Proxies, (p, n, w): Sample| {
            let row = proxies.at(p, n);
            add_scaled(&mut exact, &row, w);
            add_magnitude(&mut rounding, &row, w);
            contribute(&mut sum, p, n * w.abs(), w.signum());
        };
        let mut pieces = Vec::new();
        let mut panels: Vec<(usize, f64, f64)> = Vec::new();
        for (segments, region) in &self.loops {
            let region = *region;
            for segment in segments {
                if let Some(ribbon) = segment
                    .ribbon
                    .as_ref()
                    .filter(|r| measure == Measure::Volume || r.area)
                {
                    let lobes: &[(f64, bool)] = match measure {
                        Measure::Area => ribbon
                            .lobes
                            .get_or_init(|| lobes(&self.surface, segment, ribbon, region, tol)),
                        Measure::Volume => &[],
                    };
                    let mut breaks = self.outer_breaks(segment, tol)?;
                    breaks.extend(ribbon.breaks.iter().copied());
                    breaks.extend(lobes.iter().map(|(end, _)| *end));
                    breaks.sort_by(f64::total_cmp);
                    if segment.t1 < segment.t0 {
                        breaks.reverse();
                    }
                    breaks.dedup();
                    pieces.push(Piece::Strip {
                        segment,
                        ribbon,
                        lobes,
                        region,
                    });
                    panels.extend(breaks.windows(2).map(|w| (pieces.len() - 1, w[0], w[1])));
                }
                // A straight piece along which `v` does not move adds
                // nothing.
                if let PlanarCurve::Line(_) = segment.curve {
                    let (_, d) = segment.at(segment.t0, tol)?;
                    if d.y.abs() <= 1e-14 * d.x.abs() {
                        continue;
                    }
                }
                let breaks = self.outer_breaks(segment, tol)?;
                let mut boundary = None;
                for pair in breaks.windows(2) {
                    let bound = self.outer_order(segment, pair[0], pair[1], tol)?;
                    if let Some(order) = bound.filter(|_| analytic) {
                        for (t, wt) in rule(order, pair[0], pair[1]) {
                            let (at, d) = segment.at(t, tol)?;
                            let outer = region * wt * d.y;
                            self.inner(
                                at,
                                0,
                                (false, false, false),
                                (work, tol),
                                &mut |p, n, wg, _, _| {
                                    keep(&mut proxies, (p, n, outer * wg));
                                },
                            )?;
                        }
                        continue;
                    }
                    let piece = *boundary.get_or_insert_with(|| {
                        pieces.push(Piece::Boundary { segment, region });
                        pieces.len() - 1
                    });
                    panels.push((piece, pair[0], pair[1]));
                }
            }
        }
        // The corners close a volume; an area has nothing to close.
        if measure == Measure::Volume {
            for (polygon, turn) in &self.corners {
                // A fan of triangles from the first corner, each
                // integrated on its unit square collapsed onto it.
                let hub = polygon[0];
                for k in 1..polygon.len() {
                    let (a, b) = (polygon[k], polygon[(k + 1) % polygon.len()]);
                    let n = (a - hub).cross(b - a) * *turn;
                    for (x, wx) in rule(3, 0.0, 1.0) {
                        for (y, wy) in rule(3, 0.0, 1.0) {
                            let p = hub + (a - hub) * x + (b - a) * (x * y);
                            keep(&mut proxies, (p, n * x, wx * wy));
                        }
                    }
                }
            }
        }
        for &(start, step, region) in &self.bridges {
            if exact_inner {
                for (t, wt) in gauss_legendre_rule(0.0, 1.0) {
                    let outer = region * wt * step.y;
                    self.inner(
                        start + step * t,
                        0,
                        (false, false, false),
                        (work, tol),
                        &mut |p, n, wg, _, _| {
                            keep(&mut proxies, (p, n, outer * wg));
                        },
                    )?;
                }
            } else {
                pieces.push(Piece::Bridge {
                    start,
                    step,
                    region,
                });
                panels.push((pieces.len() - 1, 0.0, 1.0));
            }
        }
        // Each panel's samples are summed on their own, and the sums of the
        // panels taken added to the face's at the end.
        let evaluate =
            |proxies: &mut Proxies, key: (usize, f64, f64), fineness, less_rounding: bool| {
                let mut sums = fresh();
                let panel = self.panel(
                    &pieces[key.0],
                    key,
                    fineness,
                    (exact_inner, grade, less_rounding),
                    proxies,
                    &mut |p, n, w| contribute(&mut sums, p, n * w.abs(), w.signum()),
                    (work, tol),
                )?;
                OgeomResult::Ok((panel, sums))
            };
        // What the panels' first reading takes, read off each panel's
        // middle: a face past [`WORK`] samples is left to the mesh before
        // any of it is read.
        let mut first = 0_usize;
        for &(piece, a, b) in &panels {
            let (at, samples) = match pieces[piece] {
                // Twenty-one nodes along, ten of them reading the inner
                // Kronrod rule as well.
                Piece::Boundary { segment, .. } => (segment.at(f64::midpoint(a, b), tol)?.0, 320),
                Piece::Bridge { start, step, .. } => (start + step * 0.5, 210),
                Piece::Strip { .. } => {
                    first += 21;
                    continue;
                }
            };
            let cuts = self.inner_cuts(into_domain(&self.surface, at), 0)?;
            first = first.saturating_add(samples * cuts.len().saturating_sub(1));
        }
        if first > WORK {
            return Ok(None);
        }
        let mut panels = panels
            .into_iter()
            .map(|key| evaluate(&mut proxies, key, (0, 0), false))
            .collect::<OgeomResult<Vec<_>>>()?;
        // The moments are weighed against the volume by the face's reach
        // from the reference, as the first panels found it: once for the
        // first, twice for the second.
        let mut budget = panels.len() << DOUBLINGS;
        let reach = proxies.reach.sqrt();
        let weigh = |mut proxy: Proxy| {
            if reach > 0.0 {
                for x in &mut proxy[5..8] {
                    *x /= reach;
                }
                for x in &mut proxy[8..] {
                    *x /= reach * reach;
                }
            }
            proxy
        };
        loop {
            let (mut total, mut magnitude) = (exact, rounding);
            let mut miss = [0.0; PROXIES];
            for (panel, _) in &panels {
                add_scaled(&mut total, &panel.value, 1.0);
                add_scaled(&mut magnitude, &panel.magnitude, 1.0);
                add_scaled(&mut miss, &panel.along, 1.0);
                add_scaled(&mut miss, &panel.across, 1.0);
                add_scaled(&mut miss, &panel.slack, -1.0);
            }
            // What the estimates miss past what their samples' rounding
            // alone may leave in them (see [`Slack`]), summed over the
            // panels before the slack is taken off: one panel's miss may
            // so stand under another's unused slack. Taken off panel by
            // panel, faces this settles at deflection zero, whose
            // rounding the slack bounds only summed, stall again and are
            // left to the mesh.
            for x in &mut miss {
                *x = x.max(0.0);
            }
            let size: f64 = weigh(total).iter().map(|x| x.abs()).sum();
            // Below what the sums' own rounding may leave, no estimate
            // tells a miss from noise.
            let noise = ROUNDING * weigh(magnitude).iter().sum::<f64>();
            let (measure_at, worst) =
                weigh(miss)
                    .into_iter()
                    .enumerate()
                    .fold(
                        (0, 0.0),
                        |best, (k, x)| if x > best.1 { (k, x) } else { best },
                    );
            if worst <= (AGREE * size).max(noise) || size == 0.0 {
                break;
            }
            // Each refinement costs a panel's worth: a cancelled watch is
            // honoured between them, and the caller's own checkpoint then
            // reports it.
            if ogeom_core::progress::checkpoint().is_err() {
                return Ok(None);
            }
            // The panel that misses most on the measure missed most, refined
            // along or across, whichever it misses more by, while the budget
            // and the panel's own limits allow.
            let refine = (0..panels.len())
                .max_by(|&i, &j| {
                    let miss = |k: usize| {
                        let panel = &panels[k].0;
                        panel.along[measure_at] + panel.across[measure_at] - panel.slack[measure_at]
                    };
                    miss(i).total_cmp(&miss(j))
                })
                .filter(|_| budget >= 2)
                .map(|at| {
                    let panel = &panels[at].0;
                    (at, panel.across[measure_at] > panel.along[measure_at])
                })
                .filter(|&(at, across)| {
                    let panel = &panels[at].0;
                    if across {
                        panel.level < DOUBLINGS
                    } else {
                        panel.depth < HALVINGS
                            && !matches!(pieces[panel.piece], Piece::Bridge { .. })
                    }
                });
            // Stalled: the panels taken are read again less their rounding,
            // once, and refined on with what budget is left.
            let Some((at, across)) = refine else {
                if less_rounding {
                    return Ok(None);
                }
                less_rounding = true;
                for slot in &mut panels {
                    let panel = &slot.0;
                    let key = (panel.piece, panel.a, panel.b);
                    *slot = evaluate(&mut proxies, key, (panel.depth, panel.level), true)?;
                }
                continue;
            };
            budget -= 2;
            let panel = &panels[at].0;
            let (piece, a, b) = (panel.piece, panel.a, panel.b);
            let (depth, level) = (panel.depth, panel.level);
            if across {
                panels[at] = evaluate(
                    &mut proxies,
                    (piece, a, b),
                    (depth, level + 1),
                    less_rounding,
                )?;
            } else {
                let middle = f64::midpoint(a, b);
                let first = evaluate(
                    &mut proxies,
                    (piece, a, middle),
                    (depth + 1, level),
                    less_rounding,
                )?;
                let second = evaluate(
                    &mut proxies,
                    (piece, middle, b),
                    (depth + 1, level),
                    less_rounding,
                )?;
                panels[at] = first;
                panels.insert(at + 1, second);
            }
        }
        for (_, sums) in &panels {
            merge(&mut sum, sums);
        }
        Ok(Some(sum))
    }

    /// The panel of `piece` from `a` to `b`, halved `depth` times from the
    /// piece's own panel and with its inner panels halved `level` times:
    /// its samples handed to `sink` weighted as the panel takes them, and
    /// its estimates (see [`Panel`]), their rounding with `rounding` only.
    #[allow(clippy::too_many_arguments)]
    fn panel(
        &self,
        piece: &Piece<'_>,
        (at, a, b): (usize, f64, f64),
        (depth, level): (u32, u32),
        (exact_inner, grade, rounding): (bool, bool, bool),
        proxies: &mut Proxies,
        sink: &mut dyn FnMut(Point, Vector, f64),
        (work, tol): (&Work, Tolerances),
    ) -> OgeomResult<Panel> {
        let [mut value, mut along, mut across, mut magnitude, mut slack] = [[0.0; PROXIES]; 5];
        // What one node along the panel adds, from its inner sums under the
        // Gauss rule across and the Kronrod rule, weighted by the Kronrod
        // and Gauss weights along.
        let mut node = |gauss: &Proxy, kronrod: &Proxy, wk: f64, wg: f64| {
            for k in 0..PROXIES {
                let correction = wg * (kronrod[k] - gauss[k]);
                value[k] += wk * gauss[k] + correction;
                along[k] += (wk - wg) * gauss[k];
                across[k] += correction;
            }
        };
        match *piece {
            Piece::Strip {
                segment,
                ribbon,
                lobes,
                region,
            } => {
                // A strip is as wide as the piece stands off its curve, a
                // sliver of the face's own integral, and its Kronrod rule
                // takes it far closer than the face is asked to agree.
                for (t, wk, wg) in kronrod_7(a, b) {
                    // The three points along its ruling.
                    work.take(3)?;
                    let mut gauss = [0.0; PROXIES];
                    self.strip(
                        segment,
                        ribbon,
                        lobes,
                        t,
                        region * wk,
                        rounding,
                        tol,
                        &mut |(p, n, w), off| {
                            let row = proxies.at(p, n);
                            add_scaled(&mut gauss, &row, w);
                            add_magnitude(&mut magnitude, &row, w);
                            // Its share of `along`, the one estimate a
                            // strip makes.
                            if rounding {
                                add_scaled(
                                    &mut slack,
                                    &proxies.slack(p, n, off),
                                    (w * (1.0 - wg / wk)).abs(),
                                );
                            }
                            sink(p, n, w);
                        },
                    )?;
                    node(&gauss, &gauss, 1.0, wg / wk);
                }
            }
            Piece::Boundary { segment, region } => {
                for (t, wk, wg) in gauss_kronrod_21_rule(a, b) {
                    let (at, d) = segment.at(t, tol)?;
                    let outer = region * d.y;
                    if outer == 0.0 {
                        continue;
                    }
                    // The inner Kronrod rule is read at the Gauss nodes
                    // along the panel only.
                    let read = !exact_inner && wg != 0.0;
                    let mut gauss = [0.0; PROXIES];
                    let mut kronrod = [0.0; PROXIES];
                    self.inner(
                        at,
                        level,
                        (grade, read, rounding),
                        (work, tol),
                        &mut |p, n, ig, ik, off| {
                            let row = proxies.at(p, n);
                            add_scaled(&mut gauss, &row, ig);
                            if rounding {
                                // Its shares of `along` and of `across`.
                                let share = (wk - wg).abs() * ig.abs()
                                    + if read {
                                        wg.abs() * (ik - ig).abs()
                                    } else {
                                        0.0
                                    };
                                add_scaled(
                                    &mut slack,
                                    &proxies.slack(p, n, off),
                                    outer.abs() * share,
                                );
                            }
                            let mut taken = wk * ig;
                            if read {
                                add_scaled(&mut kronrod, &row, ik);
                                taken += wg * (ik - ig);
                            }
                            if taken != 0.0 {
                                add_magnitude(&mut magnitude, &row, outer * taken);
                                sink(p, n, outer * taken);
                            }
                        },
                    )?;
                    node(
                        &gauss,
                        if read { &kronrod } else { &gauss },
                        outer * wk,
                        outer * wg,
                    );
                }
            }
            Piece::Bridge {
                start,
                step,
                region,
            } => {
                for (t, wt) in gauss_legendre_rule(0.0, 1.0) {
                    let outer = region * wt * step.y;
                    let mut gauss = [0.0; PROXIES];
                    let mut kronrod = [0.0; PROXIES];
                    self.inner(
                        start + step * t,
                        level,
                        (grade, true, rounding),
                        (work, tol),
                        &mut |p, n, ig, ik, off| {
                            let row = proxies.at(p, n);
                            add_scaled(&mut gauss, &row, ig);
                            add_scaled(&mut kronrod, &row, ik);
                            // Its share of `across`, the one estimate a
                            // bridge makes.
                            if rounding {
                                add_scaled(
                                    &mut slack,
                                    &proxies.slack(p, n, off),
                                    (outer * (ik - ig)).abs(),
                                );
                            }
                            add_magnitude(&mut magnitude, &row, outer * ik);
                            sink(p, n, outer * ik);
                        },
                    )?;
                    node(&gauss, &kronrod, outer, outer);
                }
            }
        }
        for x in along.iter_mut().chain(&mut across) {
            *x = x.abs();
        }
        Ok(Panel {
            piece: at,
            a,
            b,
            depth,
            level,
            value,
            along,
            across,
            magnitude,
            slack,
        })
    }

    /// Whether the surface is one whose inner integrals a quarter-turn
    /// panel takes to rounding.
    fn analytic(&self) -> bool {
        matches!(
            self.surface,
            SurfaceGeometry::Plane(_)
                | SurfaceGeometry::Cylinder(_)
                | SurfaceGeometry::Cone(_)
                | SurfaceGeometry::Sphere(_)
                | SurfaceGeometry::Torus(_)
        )
    }

    /// Whether the ten-point rule on the inner panels takes what `measure`
    /// sums to rounding, so that only the boundary's panels are refined:
    /// on an analytic surface, and for a volume on a polynomial patch of
    /// degree four or less in `u`. Along `u` within a knot span such a
    /// patch's point is a polynomial of degree `p` and its `n dA` one of
    /// degree `2p - 1`, so a volume's integrands, the cube of the point
    /// times `n dA` at most, are of degree `5p - 1`, at most nineteen. An
    /// area's `|n dA|` is no polynomial.
    fn exact_inner(&self, measure: Measure) -> bool {
        match &self.surface {
            SurfaceGeometry::BSpline(patch) => {
                measure == Measure::Volume && !patch.is_rational() && patch.u_knots().degree() <= 4
            }
            _ => self.analytic(),
        }
    }

    /// The rulings of a piece's strip at `t`, its samples weighted by
    /// `outer`: the boundary weight at `t`, signed as the walk runs. The
    /// face's boundary runs the lifted pcurve one way; the strip, to close
    /// on it, runs it the other, so its `n dA` is `-sign` times the
    /// ruling's sweep along the walk crossed with the ruling. Where
    /// `rounding` asks for it, each sample comes with its rounding (see
    /// [`Slack`]); zero otherwise.
    #[allow(clippy::too_many_arguments)]
    fn strip(
        &self,
        segment: &Segment,
        ribbon: &Ribbon,
        lobes: &[(f64, bool)],
        t: f64,
        outer: f64,
        rounding: bool,
        tol: Tolerances,
        sink: &mut dyn FnMut(Sample, Slack),
    ) -> OgeomResult<()> {
        let (at, d) = segment.at(t, tol)?;
        let at = into_domain(&self.surface, at);
        let (point, du, dv) = self.surface.point_d1_at(at.x, at.y, tol)?;
        let off_point = if rounding {
            Slack::of_surface(point, (at.x, at.y), du, dv, self.reach)
        } else {
            0.0
        };
        let moving = du * d.x + dv * d.y;
        let share = if segment.t1 == segment.t0 {
            0.0
        } else {
            (t - segment.t0) / (segment.t1 - segment.t0)
        };
        let guess = ribbon.guess(share);
        let (target, tangent, rate, _) = ribbon.nearest(point, moving, guess, tol)?;
        let across = target - point;
        // The foot stands to its own size and to its parameter's rounding,
        // which is no more than the range's ends'.
        let off_across = if rounding {
            off_point
                + f64::EPSILON
                    * (target.to_vector().magnitude()
                        + tangent.magnitude() * ribbon.range.0.abs().max(ribbon.range.1.abs()))
        } else {
            0.0
        };
        let ahead = (segment.t1 - segment.t0).signum();
        let over = lobes
            .iter()
            .find(|(end, _)| (end - t) * ahead >= 0.0)
            .is_some_and(|(_, over)| *over);
        for (s, ws) in rule(3, 0.0, 1.0) {
            let sweep = moving * (1.0 - s) + tangent * (rate * s);
            let (n, w) = (sweep.cross(across), -self.sign * outer * ws);
            let off = Slack {
                point: off_point + off_across * s,
                normal: sweep.magnitude() * off_across,
                weight: 0.0,
            };
            // The weight's sign is the area's (see [`Ribbon::lobes`]); the
            // product `n w`, which a volume takes, is the strip's own
            // either way.
            if (w < 0.0) == over {
                sink((point + across * s, n, w), off);
            } else {
                sink((point + across * s, -n, -w), off);
            }
        }
        Ok(())
    }

    /// Where a boundary piece's panels break: its own ends, its knots, and
    /// every quarter turn it makes in an angular chart.
    fn outer_breaks(&self, segment: &Segment, tol: Tolerances) -> OgeomResult<Vec<f64>> {
        let (t0, t1) = (segment.t0, segment.t1);
        let mut breaks = knot_breaks(segment, &self.knot_lines, self.periods, tol)?;
        // How far the piece reaches across the chart, in quarter turns of
        // whichever parameters are angles.
        let mut pieces = match segment.curve {
            PlanarCurve::Line(_) => 1.0,
            _ => ((t1 - t0).abs() / QUARTER).ceil(),
        };
        if !matches!(self.surface, SurfaceGeometry::Plane(_)) {
            let (mut u, mut v) = (
                (f64::INFINITY, f64::NEG_INFINITY),
                (f64::INFINITY, f64::NEG_INFINITY),
            );
            for k in 0..=8 {
                let t = t0 + (t1 - t0) * f64::from(k) / 8.0;
                let (p, _) = segment.at(t, tol)?;
                u = (u.0.min(p.x), u.1.max(p.x));
                v = (v.0.min(p.y), v.1.max(p.y));
            }
            pieces = pieces
                .max(((u.1 - u.0) / QUARTER).ceil())
                .max(((v.1 - v.0) / QUARTER).ceil());
        }
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let pieces = pieces.clamp(1.0, 64.0) as u32;
        for k in 1..pieces {
            breaks.push(t0 + (t1 - t0) * f64::from(k) / f64::from(pieces));
        }
        breaks.sort_by(f64::total_cmp);
        if t1 < t0 {
            breaks.reverse();
        }
        breaks.dedup();
        Ok(breaks)
    }

    /// How many Gauss points a boundary panel from `a` to `b` takes: the
    /// fewest whose error bound is below [`PANEL_MISS`] of the panel's own
    /// size, or `None` where no bound holds and the panel takes ten.
    ///
    /// The integrand along a panel is a trigonometric polynomial of the
    /// chart point, of frequency at most [`FREQUENCY`] in an angle (a
    /// polynomial in a length, whose chart size stands in for a radian),
    /// times the pcurve's `v` speed. On a polynomial piece of degree three
    /// or less, written `c(s) = c0 + A1 s + A2 s^2 + A3 s^3` over the panel
    /// as `s` runs over `[-1, 1]`, the integrand is analytic in the
    /// Bernstein ellipse of every `rho`, bounded there through the bounds
    /// of `|Im c|` and `|c'|`, and the `n`-point rule misses by at most
    /// `64/15 M rho^(2 - 2n) / (rho^2 - 1)`. Any other piece, or a surface
    /// whose integrand is of another kind, has no bound.
    fn outer_order(
        &self,
        segment: &Segment,
        a: f64,
        b: f64,
        tol: Tolerances,
    ) -> OgeomResult<Option<usize>> {
        // On a plane the integrands are polynomials in the chart, a cubic
        // in the point times a constant `n dA` at most, and the inner
        // integral from a line (see [`Base`]) is one of degree four: along
        // a straight piece, one of degree four in `t` times a constant
        // speed, which the three-point rule takes exactly.
        if matches!(self.surface, SurfaceGeometry::Plane(_))
            && matches!(segment.curve, PlanarCurve::Line(_))
        {
            return Ok(Some(ORDERS[0]));
        }
        let cubic = match &segment.curve {
            PlanarCurve::Line(_) => true,
            PlanarCurve::BSpline(spline) => !spline.is_rational() && spline.knots().degree() <= 3,
            _ => false,
        };
        let length = 1.0 / self.scale.max(f64::MIN_POSITIVE);
        let (wu, wv) = match self.surface {
            SurfaceGeometry::Sphere(_) | SurfaceGeometry::Torus(_) => (1.0, 1.0),
            SurfaceGeometry::Cylinder(_) | SurfaceGeometry::Cone(_) => (1.0, length),
            SurfaceGeometry::Plane(_) => (length, length),
            _ => return Ok(None),
        };
        if !cubic {
            return Ok(None);
        }
        // The cubic's coefficients from its points at s = -1, -1/3, 1/3, 1.
        let (middle, half) = (f64::midpoint(a, b), (b - a) * 0.5);
        let mut y = [Point2::ORIGIN; 4];
        for (slot, s) in y.iter_mut().zip([-1.0, -1.0 / 3.0, 1.0 / 3.0, 1.0]) {
            *slot = segment.at(middle + half * s, tol)?.0;
        }
        let odd = (y[3] - y[0]) * 0.5;
        let odd_inner = (y[2] - y[1]) * 0.5;
        let a3 = (odd - odd_inner * 3.0) * (9.0 / 8.0);
        let a1 = odd - a3;
        let a2 = ((y[0].to_vector() + y[3].to_vector()) - (y[1].to_vector() + y[2].to_vector()))
            * (9.0 / 16.0);
        let size = a1.y.abs() + a2.y.abs() + a3.y.abs();
        if size == 0.0 {
            return Ok(Some(ORDERS[0]));
        }
        // A start leaning across the chart (see [`Base`]) moves with `v`
        // along `u`.
        let wv = wv + self.base.slope.abs() * wu;
        let reach = |c: Vector2| c.x.abs() * wu + c.y.abs() * wv;
        let (r1, r2, r3) = (reach(a1), reach(a2), reach(a3));
        let mut best = [f64::INFINITY; ORDERS.len()];
        for k in 0..48 {
            let rho = 1.05 * 1.25_f64.powi(k);
            let (big, small) = (0.5 * (rho + 1.0 / rho), 0.5 * (rho - 1.0 / rho));
            // |Im c| on the ellipse, and |dv/ds| there against the panel's
            // own size.
            let im = r1 * small
                + r2 * 2.0 * big * small
                + r3 * (3.0 * big * big + small * small) * small;
            let exponent = FREQUENCY * im;
            if exponent > 600.0 {
                break;
            }
            let speed = (a1.y.abs() + 2.0 * big * a2.y.abs() + 3.0 * big * big * a3.y.abs()) / size;
            let common = 64.0 / 15.0 * exponent.exp() * speed * rho * rho / (rho * rho - 1.0);
            for (slot, &n) in best.iter_mut().zip(&ORDERS) {
                #[allow(clippy::cast_possible_truncation, clippy::cast_possible_wrap)]
                let miss = common * rho.powi(-2 * n as i32);
                *slot = slot.min(miss);
            }
        }
        Ok(ORDERS
            .iter()
            .zip(best)
            .find(|&(_, miss)| miss <= PANEL_MISS)
            .map(|(&n, _)| n))
    }

    /// Where the inner integral from its start (see [`Base`]) to `at`, a
    /// point in the surface's domain, is cut, in order: into panels no
    /// wider than a quarter turn, each halved `level` times, and at the
    /// surface's knot lines. Empty where the integral is empty.
    fn inner_cuts(&self, at: Point2, level: u32) -> OgeomResult<Vec<f64>> {
        let (ua, ub) = (self.base.at(at.y), at.x);
        if ua == ub {
            return Ok(Vec::new());
        }
        let pieces = if self.swapped || matches!(self.surface, SurfaceGeometry::Plane(_)) {
            1
        } else {
            quarter_turns(ub - ua, self.periods.x)?
        } << level;
        let (lo, hi) = (ua.min(ub), ua.max(ub));
        let mut cuts: Vec<f64> = (0..=pieces)
            .map(|k| ua + (ub - ua) * f64::from(k) / f64::from(pieces))
            .collect();
        cuts.extend(lines_between(&self.knot_lines.0, self.periods.x, lo, hi)?);
        cuts.sort_by(f64::total_cmp);
        if ub < ua {
            cuts.reverse();
        }
        cuts.dedup();
        Ok(cuts)
    }

    /// The inner integral from its start to the boundary point `at`, along
    /// `u` at its `v`, on the panels [`ChartFace::inner_cuts`] cuts it
    /// into. Each sample is handed to `sink` with its weights under the
    /// ten-point Gauss rule (zero at a node the Kronrod rule adds) and,
    /// where `kronrod` asks for them, the twenty-one-point Kronrod rule.
    /// Where `grade` asks for it, a panel across which `|n|` dips is graded
    /// towards the dip (see [`fold_in`]), both rules then taken on the
    /// graded panels. Where `rounding` asks for it, each sample comes with
    /// its rounding (see [`Slack`]); zero otherwise. The samples are taken
    /// from `work` before they are read.
    fn inner(
        &self,
        at: Point2,
        level: u32,
        (grade, kronrod, rounding): (bool, bool, bool),
        (work, tol): (&Work, Tolerances),
        sink: &mut dyn FnMut(Point, Vector, f64, f64, Slack),
    ) -> OgeomResult<()> {
        let at = into_domain(&self.surface, at);
        let cuts = self.inner_cuts(at, level)?;
        if cuts.is_empty() {
            return Ok(());
        }
        let nodes = if kronrod { 21 } else { 10 };
        work.take((cuts.len() - 1) * nodes)?;
        let isoline = Isoline::of(&self.surface, at.y, tol);
        let point = |u: f64| -> OgeomResult<(Point, Vector, Slack)> {
            let (p, du, dv) = match isoline.as_ref().and_then(|line| line.at(u, tol)) {
                Some(found) => found,
                None => self.surface.point_d1_at(u, at.y, tol)?,
            };
            let off = Slack {
                point: if rounding {
                    Slack::of_surface(p, (u, at.y), du, dv, self.reach)
                } else {
                    0.0
                },
                normal: 0.0,
                weight: 0.0,
            };
            Ok((p, du.cross(dv) * self.sign, off))
        };
        // The Kronrod nodes of a panel whose Gauss nodes were taken.
        let rest = |rule: &[(f64, f64, f64); 21],
                    sink: &mut dyn FnMut(Point, Vector, f64, f64, Slack)|
         -> OgeomResult<()> {
            for &(u, wk, _) in &rule[10..] {
                let (p, n, off) = point(u)?;
                sink(p, n, 0.0, wk, off);
            }
            Ok(())
        };
        let mut found = [(Point::ORIGIN, Vector::ZERO, Slack::default()); 10];
        // The share of the whole integral its two ends may put it off by.
        // Every cut between them is shared by the panels either side, so
        // its rounding goes from one to the other.
        let (first, last) = (cuts[0], cuts[cuts.len() - 1]);
        let weight = if rounding {
            f64::EPSILON * (first.abs() + last.abs()) / (last - first).abs()
        } else {
            0.0
        };
        let weighed = |off: Slack| Slack { weight, ..off };
        for pair in cuts.windows(2) {
            let (a, b) = (pair[0], pair[1]);
            let rule = gauss_kronrod_21_rule(a, b);
            for (slot, &(u, _, _)) in found.iter_mut().zip(&rule[..10]) {
                *slot = point(u)?;
            }
            // Near its bottom a dip of `|n|` runs up both sides in
            // proportion to the distance, so a dip anywhere on the panel,
            // or just past its end, brings some node below half the
            // largest; a panel whose nodes all stand above that has none.
            let fold = if grade {
                let (least, most) =
                    found
                        .iter()
                        .fold((f64::INFINITY, 0.0_f64), |(l, m), (_, n, _)| {
                            let q = n.dot(*n);
                            (l.min(q), m.max(q))
                        });
                if least < 0.25 * most {
                    fold_in(&found.map(|(_, n, _)| n))
                } else {
                    None
                }
            } else {
                None
            };
            if let Some((x, levels)) = fold {
                let fold = f64::midpoint(a, b) + (b - a) * 0.5 * x;
                let graded = graded(a, fold, b, levels);
                work.take(graded.len() * nodes)?;
                for (from, to) in graded {
                    let rule = gauss_kronrod_21_rule(from, to);
                    for &(u, wk, wg) in &rule[..10] {
                        let (p, n, off) = point(u)?;
                        sink(p, n, wg, wk, weighed(off));
                    }
                    if kronrod {
                        rest(&rule, &mut |p, n, wg, wk, off| {
                            sink(p, n, wg, wk, weighed(off));
                        })?;
                    }
                }
                continue;
            }
            for (&(_, wk, wg), &(p, n, off)) in rule[..10].iter().zip(&found) {
                sink(p, n, wg, wk, weighed(off));
            }
            if kronrod {
                rest(&rule, &mut |p, n, wg, wk, off| {
                    sink(p, n, wg, wk, weighed(off));
                })?;
            }
        }
        Ok(())
    }
}

/// How small `|n|` may grow across an inner panel, against its largest
/// at the panel's nodes, before the panel is graded towards the fold.
const DIP: f64 = 0.25;

/// The ten-point rule's Legendre transform on `[-1, 1]`: row `k` carries
/// each node's share of the `k`-th Legendre coefficient of the values
/// there, exact for a polynomial of degree nine or less.
fn legendre_transform() -> &'static [[f64; 10]; 10] {
    static TABLE: std::sync::OnceLock<[[f64; 10]; 10]> = std::sync::OnceLock::new();
    TABLE.get_or_init(|| {
        let mut table = [[0.0; 10]; 10];
        for (i, (x, w)) in gauss_legendre_rule(-1.0, 1.0).into_iter().enumerate() {
            let (mut before, mut p) = (0.0, 1.0);
            for (k, row) in table.iter_mut().enumerate() {
                #[allow(clippy::cast_precision_loss)]
                let k = k as f64;
                row[i] = (2.0 * k + 1.0) * 0.5 * w * p;
                let next = ((2.0 * k + 1.0) * x * p - k * before) / (k + 1.0);
                (before, p) = (p, next);
            }
        }
        table
    })
}

/// The Legendre series `c` at `x` in `[-1, 1]`.
fn legendre_at(c: &[Vector; 10], x: f64) -> Vector {
    let (mut before, mut p) = (0.0, 1.0);
    let mut sum = Vector::ZERO;
    for (k, ck) in c.iter().enumerate() {
        sum += *ck * p;
        #[allow(clippy::cast_precision_loss)]
        let k = k as f64;
        let next = ((2.0 * k + 1.0) * x * p - k * before) / (k + 1.0);
        (before, p) = (p, next);
    }
    sum
}

/// Where along an inner panel `|n|` nearly vanishes, from `n` at the
/// panel's ten Gauss nodes: the place in `[-1, 1]` and how many times the
/// panel is halved towards it to resolve the dip. `None` where `|n|` stays
/// above [`DIP`] of its largest at the nodes, or vanishes only at the
/// panel's end.
///
/// Along `u` at a fixed `v` a polynomial patch's `n` is a polynomial of
/// degree `2p - 1` within a knot span, which the nodes' Legendre series
/// gives exactly up to degree five in `u`. Near a fold `|n|` dips to a sliver
/// the nodes can step over, and `sqrt(|n|^2)` there converges slowly under
/// any uniform split; the series finds the dip, and panels halving towards
/// it down to its width take it to rounding.
fn fold_in(normals: &[Vector; 10]) -> Option<(f64, u32)> {
    let largest = normals.iter().map(|n| n.magnitude()).fold(0.0, f64::max);
    if largest == 0.0 {
        return None;
    }
    let table = legendre_transform();
    let mut c = [Vector::ZERO; 10];
    for (ck, row) in c.iter_mut().zip(table) {
        for (n, share) in normals.iter().zip(row) {
            *ck += *n * *share;
        }
    }
    // `|n|` stays at least the mean's length less every other term's,
    // each Legendre polynomial at most one in size.
    let rest: f64 = c[1..].iter().map(|ck| ck.magnitude()).sum();
    if c[0].magnitude() - rest > DIP * largest {
        return None;
    }
    let squared = |x: f64| {
        let n = legendre_at(&c, x);
        n.dot(n)
    };
    const SAMPLES: u32 = 32;
    let step = 2.0 / f64::from(SAMPLES);
    let (mut best, mut low) = (-1.0, squared(-1.0));
    for k in 1..=SAMPLES {
        let x = -1.0 + step * f64::from(k);
        let q = squared(x);
        if q < low {
            (best, low) = (x, q);
        }
    }
    let (mut a, mut b) = ((best - step).max(-1.0), (best + step).min(1.0));
    let ratio = (5.0_f64.sqrt() - 1.0) / 2.0;
    for _ in 0..50 {
        let (c1, c2) = (b - (b - a) * ratio, a + (b - a) * ratio);
        if squared(c1) < squared(c2) {
            b = c2;
        } else {
            a = c1;
        }
    }
    let x = f64::midpoint(a, b);
    let low = squared(x);
    if low.sqrt() > DIP * largest {
        return None;
    }
    // The dip's width from `|n|^2 = m^2 + q (x - x*)^2` about its bottom.
    let h = 1e-3;
    let bend: f64 = ((squared(x + h) + squared(x - h) - 2.0 * low) / (h * h) * 0.5).max(0.0);
    let width: f64 = if bend > 0.0 { (low / bend).sqrt() } else { 0.0 };
    // Each side of the bottom, `|n|` runs as `sqrt(t^2 + w^2)` in the
    // distance `t`, which the rule takes to within about `w^2` of the
    // panel's own integral: a dip narrower than [`NARROW`] needs only the
    // cut at its bottom, and none at the panel's end (a pole on its edge).
    if width < NARROW {
        return (x.abs() < 1.0 - 1e-6).then_some((x, 0));
    }
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let levels = ((2.0 / width).log2().ceil() + 2.0) as u32;
    Some((x, levels))
}

/// How narrow a dip of `|n|`, against the panel's half-width, is taken
/// without grading towards it.
const NARROW: f64 = 1e-6;

/// The panels from `a` to `b` halving towards `fold` between them, `levels`
/// on each side, in order.
fn graded(a: f64, fold: f64, b: f64, levels: u32) -> Vec<(f64, f64)> {
    let mut panels = Vec::with_capacity(2 * levels as usize + 2);
    if fold != a {
        let mut from = a;
        for k in 1..=levels {
            let to = fold + (a - fold) * 0.5_f64.powi(k.cast_signed());
            panels.push((from, to));
            from = to;
        }
        panels.push((from, fold));
    }
    if fold != b {
        let mut from = fold;
        for k in (1..=levels).rev() {
            let to = fold + (b - fold) * 0.5_f64.powi(k.cast_signed());
            panels.push((from, to));
            from = to;
        }
        panels.push((from, b));
    }
    panels
}

/// A spline patch read along one `v`: its control net summed across `v`
/// once, into the control points of the row at `v` and of its `v`
/// derivative, with their weights where the patch is rational. Every sample
/// of an inner integral shares that `v`, so a sample costs one row's worth
/// of basis functions instead of the grid's.
struct Isoline<'a> {
    knots: &'a ogeom_math::KnotVector,
    row: Vec<Point>,
    across: Vec<Vector>,
    /// The weights of `row` and of `across` on a rational patch, whose rows
    /// then hold weighted points.
    weights: Option<(Vec<f64>, Vec<f64>)>,
    /// The least weight a point may have; below it the general evaluation
    /// is left to refuse the point.
    confusion: f64,
}

impl<'a> Isoline<'a> {
    fn of(surface: &'a SurfaceGeometry, v: f64, tol: Tolerances) -> Option<Self> {
        let SurfaceGeometry::BSpline(patch) = surface else {
            return None;
        };
        let rational = patch.is_rational();
        let v_knots = patch.v_knots();
        let span = v_knots.span(v, tol).ok()?;
        let q = v_knots.degree();
        let basis = v_knots.basis_derivatives(span, v, 1);
        let grid = patch.grid();
        let mut row = Vec::with_capacity(grid.u_count());
        let mut across = Vec::with_capacity(grid.u_count());
        let (mut row_w, mut across_w) = (Vec::new(), Vec::new());
        for i in 0..grid.u_count() {
            let (mut p, mut d) = (Vector::ZERO, Vector::ZERO);
            let (mut pw, mut dw) = (0.0, 0.0);
            for k in 0..=q {
                let control = grid.get(i, span - q + k)?;
                let c = control.scaled.to_vector();
                p += c * basis[0][k];
                d += c * basis[1][k];
                pw += control.weight * basis[0][k];
                dw += control.weight * basis[1][k];
            }
            row.push(Point::ORIGIN + p);
            across.push(d);
            if rational {
                row_w.push(pw);
                across_w.push(dw);
            }
        }
        Some(Self {
            knots: patch.u_knots(),
            row,
            across,
            weights: rational.then_some((row_w, across_w)),
            confusion: tol.confusion(),
        })
    }

    /// The point, `du` and `dv` at `u`; `None` off the knots' domain, or
    /// where a rational patch's weight vanishes.
    #[inline(always)]
    fn at(&self, u: f64, tol: Tolerances) -> Option<(Point, Vector, Vector)> {
        let span = self.knots.span(u, tol).ok()?;
        let p = self.knots.degree();
        let basis = self.knots.basis_derivatives(span, u, 1);
        let (mut point, mut du, mut dv) = (Vector::ZERO, Vector::ZERO, Vector::ZERO);
        for k in 0..=p {
            let c = self.row[span - p + k].to_vector();
            point += c * basis[0][k];
            du += c * basis[1][k];
            dv += self.across[span - p + k] * basis[0][k];
        }
        let Some((row_w, across_w)) = &self.weights else {
            return Some((Point::ORIGIN + point, du, dv));
        };
        // The weighted point and its derivatives divided through by the
        // weight: `S = A / w`, `S_u = (A_u - w_u S) / w`, and so in `v`.
        let (mut w, mut wu, mut wv) = (0.0, 0.0, 0.0);
        for k in 0..=p {
            w += row_w[span - p + k] * basis[0][k];
            wu += row_w[span - p + k] * basis[1][k];
            wv += across_w[span - p + k] * basis[0][k];
        }
        if w.abs() <= self.confusion {
            return None;
        }
        let point = point / w;
        Some((
            Point::ORIGIN + point,
            (du - point * wu) / w,
            (dv - point * wv) / w,
        ))
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, reason = "test code")]
mod tests {
    use super::*;

    const T: Tolerances = Tolerances::millimetres();

    /// How many points [`bound_lifted_off`] lifts while `f` runs.
    fn readings<R>(f: impl FnOnce() -> R) -> (R, usize) {
        let before = READINGS.with(core::cell::Cell::get);
        let out = f();
        (out, READINGS.with(core::cell::Cell::get) - before)
    }

    /// Every pcurve of a box, a drum, a cone, a ball and a torus, placed
    /// off the origin and tilted, is bounded in closed form: the chart
    /// rectangles and discs of ordinary solids are taken without lifting a
    /// point of any pcurve.
    #[test]
    fn the_primitives_pcurves_are_bounded_without_lifting_a_point() {
        use crate::primitive::{make_box, make_cone, make_cylinder, make_sphere, make_torus};
        use ogeom_math::{Direction, Frame};
        let mut model = Model::new();
        let tilt = Direction::new(Vector::new(0.0, 0.6, 0.8), T).unwrap();
        let frame = Frame::new(Point::new(12.5, -7.25, 3.0), tilt, Direction::X, T).unwrap();
        let solids = [
            make_box(&mut model, frame, (3.0, 4.0, 5.0), T)
                .unwrap()
                .shape,
            make_cylinder(&mut model, frame, 2.0, 5.0, T).unwrap().shape,
            make_cone(&mut model, frame, 3.0, 1.0, 4.0, T)
                .unwrap()
                .shape,
            make_sphere(&mut model, frame, 2.5, T).unwrap().shape,
            make_torus(&mut model, frame, 4.0, 1.5, T).unwrap().shape,
        ];
        for solid in &solids {
            for face in
                ogeom_topo::explore_unique(&model, solid, ogeom_topo::ShapeType::Face).unwrap()
            {
                let (wide, lifted) = readings(|| runs_wide_of_an_edge(&model, &face, T).unwrap());
                assert!(!wide);
                assert_eq!(lifted, 0);
            }
        }
    }

    /// A cubic spline pcurve on a plane, against its own image on the plane
    /// as the edge's curve: the two agree to rounding, and the bound is had
    /// from one reading of the points the refinement starts from, each knot
    /// among them, and one more of those points and the middles of the
    /// spans between them: no span is halved.
    #[test]
    fn a_pcurve_on_its_own_image_is_bounded_in_one_pass() {
        use ogeom_geom::{BSpline2d, CurveOnSurface, PlaneSurface};
        use ogeom_math::{KnotVector, Plane};
        let knots = KnotVector::new(
            vec![0.0, 0.0, 0.0, 0.0, 0.3, 0.55, 0.8, 1.0, 1.0, 1.0, 1.0],
            3,
        )
        .unwrap();
        let poles = [
            (0.0, 0.0),
            (1.0, 2.0),
            (2.0, -1.0),
            (3.0, 3.0),
            (4.0, 0.0),
            (5.0, 1.0),
            (6.0, 0.0),
        ];
        let pcurve: PlanarCurve = BSpline2d::new(
            knots,
            poles.iter().map(|&(x, y)| Point2::new(x, y)).collect(),
            T,
        )
        .unwrap()
        .into();
        let plane: SurfaceGeometry = PlaneSurface::new(Plane::XY).into();
        let curve = Curve::OnSurface(Box::new(CurveOnSurface::new(pcurve.clone(), plane.clone())));
        let mut model = Model::new();
        let edge = model.add_vertex(ogeom_topo::VertexData::new(Point::ORIGIN));
        let segment = Segment {
            edge,
            curve: pcurve,
            t0: 0.0,
            t1: 1.0,
            shift: Vector2::new(0.0, 0.0),
            swapped: false,
            ribbon: None,
        };
        let (off, lifted) = readings(|| {
            bound_lifted_off(&curve, (0.0, 1.0), &plane, &segment, 1e-5, T)
                .unwrap()
                .widest
        });
        assert!(off <= 1e-12, "{off:e}");
        // 33 points and the 3 knots, then the same 36 points and the middles
        // of their 35 spans.
        assert_eq!(lifted, 36 + 36 + 35);
    }

    /// Each short rule integrates every polynomial of degree below twice
    /// its points exactly, on a panel away from the origin.
    #[test]
    fn the_short_rules_are_exact_to_their_degree() {
        let (a, b) = (0.75, 2.0);
        for n in ORDERS {
            let points = rule(n, a, b);
            assert_eq!(points.len(), n);
            for degree in 0..2 * n {
                #[allow(clippy::cast_possible_truncation, clippy::cast_possible_wrap)]
                let k = degree as i32;
                let exact = (b.powi(k + 1) - a.powi(k + 1)) / f64::from(k + 1);
                let sum: f64 = points.iter().map(|&(x, w)| w * x.powi(k)).sum();
                assert!(
                    (sum - exact).abs() <= 1e-14 * exact.abs(),
                    "{n} points, degree {degree}: {sum} against {exact}"
                );
            }
        }
    }

    /// The strip's pair: its Gauss half is the three-point rule, the
    /// Kronrod sum is exact to degree ten and the Gauss sum to five and no
    /// further, on a panel with an end at the origin.
    #[test]
    fn the_strip_pair_is_exact_to_its_degrees() {
        let (a, b) = (0.0, 2.0);
        let pair = kronrod_7(a, b);
        for (&(x, _, wg), (y, w)) in pair.iter().zip(rule(3, a, b)) {
            assert_eq!((x, wg), (y, w));
        }
        for k in 0..=10 {
            let exact = (b.powi(k + 1) - a.powi(k + 1)) / f64::from(k + 1);
            let kronrod: f64 = pair.iter().map(|&(x, wk, _)| wk * x.powi(k)).sum();
            let gauss: f64 = pair.iter().map(|&(x, _, wg)| wg * x.powi(k)).sum();
            let miss = |sum: f64| ((sum - exact) / exact).abs();
            assert!(miss(kronrod) < 1e-14, "Kronrod, degree {k}");
            assert_eq!(miss(gauss) < 1e-14, k <= 5, "Gauss, degree {k}");
        }
    }

    /// A normal that nearly vanishes between two of a panel's nodes, as
    /// across a fold: `n = (x - b, e, 0)`, so `|n| = sqrt((x - b)^2 + e^2)`
    /// with a closed-form integral. The dip is found, and the panels graded
    /// towards it integrate `|n|` to rounding where the plain rule misses
    /// by orders of magnitude more. A normal vanishing at the panel's end
    /// (a pole on its edge) is left to the plain rule.
    #[test]
    fn a_dip_of_the_normal_between_nodes_is_graded_to_rounding() {
        let (bottom, e) = (0.3, 1e-4);
        let normal = |x: f64| Vector::new(x - bottom, e, 0.0);
        let primitive = |t: f64| 0.5 * (t * t.hypot(e) + e * e * (t / e).asinh());
        let exact = primitive(1.0 - bottom) - primitive(-1.0 - bottom);
        let rule = gauss_legendre_rule(-1.0, 1.0);
        let normals = rule.map(|(x, _)| normal(x));
        let plain: f64 = rule.iter().map(|&(x, w)| normal(x).magnitude() * w).sum();
        let Some((x, levels)) = fold_in(&normals) else {
            panic!("the dip is not found");
        };
        // The bottom is found on the nodes' Legendre series, which carries
        // this linear normal exactly.
        assert!((x - bottom).abs() < 1e-9, "dip found at {x}");
        let graded: f64 = graded(-1.0, x, 1.0, levels)
            .into_iter()
            .flat_map(|(a, b)| gauss_legendre_rule(a, b))
            .map(|(u, w)| normal(u).magnitude() * w)
            .sum();
        // Rounding over a few hundred samples of an integral of about one.
        assert!(
            (graded - exact).abs() < 1e-13,
            "graded {graded} against {exact}"
        );
        assert!(
            (plain - exact).abs() > 1e-6,
            "plain {plain} against {exact}"
        );

        let pole = rule.map(|(x, _)| Vector::new(x + 1.0, 0.0, 0.0));
        assert!(fold_in(&pole).is_none(), "a pole on the panel's end");
    }
}
