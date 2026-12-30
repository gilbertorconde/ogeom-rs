//! Bounding volumes and projection.
//!
//! # Bounds must contain what they claim to
//!
//! A bounding box in a kernel is always a *rejection* test. Too large costs
//! time; too small silently drops a real intersection, and nothing downstream
//! can tell it happened. So every bound here is derived from a property that
//! guarantees containment, never from sampling:
//!
//! - a line's bound is its endpoints, which is exact;
//! - a spline's is its control points, which is guaranteed by the convex hull
//!   property: the curve never leaves the hull of its control polygon;
//! - an analytic curve or surface's is computed from its own definition;
//! - a *trimmed* piece falls back to the bound of the whole, which is loose but
//!   never wrong;
//! - a curve on a surface is its surface's bound over the stretch of the chart
//!   its chart curve covers.
//!
//! Each holds the points the kernel *evaluates*, not only the exact ones:
//! where evaluation rounds, the bound is widened by a margin proved from the
//! operations the evaluation takes, counted in each function's docs. Where a
//! rule is monotone in the parameters the evaluation rounds the same way (a
//! line, a plane's corners, a sweep along a direction), it needs none.
//!
//! Sampling a curve at a few parameters and taking the extremes is the obvious
//! alternative and is not sound: the curve bulges between the samples, and the
//! amount it bulges is exactly what a bound is supposed to capture.

use ogeom_core::{OgeomResult, Tolerances, ogeom_bail};
use ogeom_geom::{
    Curve, Curve2d, Curve3d, PlanarCurve, Surface, SurfaceGeometry, curve::LINE_EXTENT,
};
use ogeom_math::{Aabb, Direction, Frame, Point, Point2, Vector, solve};
use ogeom_topo::{EdgeRepr, Model, NodeData, Orientation, Shape, ShapeType, explore_unique};

/// A guaranteed bound for a space curve.
///
/// Loose for a trimmed curve, which reports the bound of the whole rather than
/// of the piece: never wrong. [`curve_bounds_over`] bounds the piece.
///
/// # Errors
///
/// [`OgeomError::Domain`](ogeom_core::OgeomError::Domain) if the curve cannot be
/// evaluated at its own domain ends.
pub fn curve_bounds(curve: &Curve, tol: Tolerances) -> OgeomResult<Aabb> {
    Ok(match curve {
        // Exact: a segment is the hull of its ends.
        Curve::Line(_) => Aabb::of_corners(curve.start(tol)?, curve.end(tol)?),

        // A conic's extremes are its centre displaced by the radii along each
        // frame axis, which bounds the whole conic whatever arc is in use.
        Curve::Circle(c) => {
            let circle = c.circle();
            rounded(frame_bounds(
                circle.centre(),
                circle.frame(),
                (circle.radius(), circle.radius(), 0.0),
            ))
        }
        Curve::Ellipse(e) => {
            let ellipse = e.ellipse();
            rounded(frame_bounds(
                ellipse.centre(),
                ellipse.frame(),
                (ellipse.major_radius(), ellipse.minor_radius(), 0.0),
            ))
        }

        Curve::Helix(h) => helix_bounds(h, h.domain()),

        // An offset never strays farther than its distance from the basis.
        Curve::Offset(o) => offset_reach(&curve_bounds(o.basis(), tol)?, o.distance()),

        // A surface curve is its surface read along its chart curve.
        Curve::OnSurface(c) => on_surface_reach(c, curve.domain(), tol)?,

        // A hyperbola and a parabola are unbounded, so only the trimmed extent
        // has a bound at all: the stretch over the whole domain.
        Curve::Hyperbola(_) | Curve::Parabola(_) => curve_bounds_over(curve, curve.domain(), tol)?,

        // The convex hull property: a B-spline never leaves the hull of its
        // control polygon.
        Curve::BSpline(s) => whole_hull(s),

        Curve::Trimmed(t) => curve_bounds(t.basis(), tol)?,
    })
}

/// A guaranteed bound for the part of a curve an edge actually uses.
///
/// [`curve_bounds`] answers for the whole curve, which is the right answer
/// to a different question: a line's carrier runs to the ends of the
/// world, and an imported edge sits on a stretch of it a few millimetres
/// long. Each kind is bounded over the range in closed form:
///
/// - a segment by its two ends;
/// - a stretch of a circle, an ellipse, a parabola or a hyperbola branch,
///   along each world axis, by its ends and every point inside the range
///   where its coordinate along that axis stands still;
/// - a helix by its cylinder over the rise the range spans;
/// - a B-spline by the control hull of its piece over the range;
/// - an offset by its basis's bound over the range grown by the distance;
/// - a trim by its basis over the range carried through the trim, which a
///   reversed trim mirrors across its domain, layer by layer;
/// - a curve on a surface by its surface over the window of its chart its
///   chart curve takes over the range.
///
/// A periodic spline keeps its whole hull. The parameters the curve has
/// are those of its domain, where it does not repeat, so the range is cut
/// to that.
///
/// # Errors
///
/// [`OgeomError::Domain`](ogeom_core::OgeomError::Domain) if the range is not
/// finite or misses the domain of a curve that does not repeat; whatever
/// the curve reports when asked for a point.
pub fn curve_bounds_over(curve: &Curve, range: (f64, f64), tol: Tolerances) -> OgeomResult<Aabb> {
    let mut curve = curve;
    let mut range = held(curve, range, tol)?;
    loop {
        return Ok(match curve {
            Curve::Trimmed(t) => {
                // A trim evaluates its basis at `a + b - u` when reversed,
                // rounded the same way here: rounding keeps the map
                // monotone, so every parameter it takes inside the range
                // lands inside the mapped one.
                if t.is_reversed() {
                    let (a, b) = t.domain();
                    range = (a + b - range.1, a + b - range.0);
                }
                curve = t.basis();
                range = held(curve, range, tol)?;
                continue;
            }
            // Each coordinate is a rounded affine function of the parameter,
            // which rounding keeps monotone, so every point evaluated inside
            // the range lies between the two at its ends, axis by axis.
            Curve::Line(_) => {
                Aabb::of_corners(curve.point_at(range.0, tol)?, curve.point_at(range.1, tol)?)
            }
            Curve::Circle(c) => {
                let circle = c.circle();
                arc_reach(
                    circle.centre(),
                    circle.frame(),
                    (circle.radius(), circle.radius()),
                    angles(c.is_reversed(), range),
                )
            }
            Curve::Ellipse(e) => {
                let ellipse = e.ellipse();
                arc_reach(
                    ellipse.centre(),
                    ellipse.frame(),
                    (ellipse.major_radius(), ellipse.minor_radius()),
                    angles(e.is_reversed(), range),
                )
            }
            Curve::Parabola(p) => {
                parabola_reach(&p.parabola(), mirrored(p.domain(), p.is_reversed(), range))
            }
            Curve::Hyperbola(h) => {
                hyperbola_reach(&h.hyperbola(), mirrored(h.domain(), h.is_reversed(), range))
            }
            Curve::Helix(h) => helix_bounds(h, mirrored(h.domain(), h.is_reversed(), range)),
            Curve::BSpline(s) => spline_reach(s, range, tol),
            Curve::Offset(o) => {
                offset_reach(&curve_bounds_over(o.basis(), range, tol)?, o.distance())
            }
            Curve::OnSurface(c) => on_surface_reach(c, range, tol)?,
        });
    }
}

/// Relative rounding a closed-form coordinate below, or the kernel's own
/// evaluation of the same point, can carry: each sums at most four terms,
/// each the product of at most three rounded factors (a sine, a cosine or
/// a hyperbolic function within an ulp or two of its value), so it is off
/// by under eight roundings of the sum of the terms' magnitudes. Twice that
/// holds both.
const ROUNDING: f64 = 16.0 * f64::EPSILON;

/// `range` in order, and cut to the domain of a curve that does not
/// repeat: past it the curve has no points, its evaluation clamping a
/// parameter just outside and refusing one farther out.
fn held(curve: &Curve, (lo, hi): (f64, f64), tol: Tolerances) -> OgeomResult<(f64, f64)> {
    let (lo, hi) = if lo <= hi { (lo, hi) } else { (hi, lo) };
    if !lo.is_finite() || !hi.is_finite() {
        ogeom_bail!(Domain, "curve range [{lo}, {hi}] is not finite");
    }
    if curve.is_periodic() {
        return Ok((lo, hi));
    }
    let (a, b) = curve.domain();
    // The slack a curve's own evaluation accepts past its domain.
    let slack = tol
        .parametric()
        .max(a.abs().max(b.abs()) * 4.0 * f64::EPSILON);
    if lo > b + slack || hi < a - slack {
        ogeom_bail!(
            Domain,
            "curve range [{lo}, {hi}] misses the curve's domain [{a}, {b}]"
        );
    }
    Ok((lo.clamp(a, b), hi.clamp(a, b)))
}

/// The parameters a conic's own reversal evaluates over `range`: mirrored
/// across its domain, the same expression its evaluation rounds.
fn mirrored((a, b): (f64, f64), reversed: bool, range: (f64, f64)) -> (f64, f64) {
    if reversed {
        (a + b - range.1, a + b - range.0)
    } else {
        range
    }
}

/// The angles a circle or an ellipse evaluates over `range`: negated when it
/// runs backwards.
fn angles(reversed: bool, range: (f64, f64)) -> (f64, f64) {
    if reversed {
        (-range.1, -range.0)
    } else {
        range
    }
}

/// The box whose least and greatest along each world axis `extent` gives,
/// with the scale of the terms they were summed from, each widened by
/// [`ROUNDING`] of its scale. A side that cannot be computed (a stretch
/// reaching past what `f64` holds) is left unbounded, never `NaN`.
fn per_axis(mut extent: impl FnMut(usize) -> (f64, f64, f64)) -> Aabb {
    let (mut low, mut high) = ([0.0; 3], [0.0; 3]);
    for axis in 0..3 {
        let (least, most, scale) = extent(axis);
        let margin = ROUNDING * scale;
        let (least, most) = (least - margin, most + margin);
        low[axis] = if least.is_nan() {
            f64::NEG_INFINITY
        } else {
            least
        };
        high[axis] = if most.is_nan() { f64::INFINITY } else { most };
    }
    Aabb::of_corners(Point::from_array(low), Point::from_array(high))
}

/// The least and greatest of two values.
fn ordered(p: f64, q: f64) -> (f64, f64) {
    (p.min(q), p.max(q))
}

/// The largest magnitude of any coordinate of a box: the scale its corners'
/// rounding is relative to.
fn magnitude(bound: &Aabb) -> f64 {
    match (bound.low(), bound.high()) {
        (Some(low), Some(high)) => low
            .to_array()
            .into_iter()
            .chain(high.to_array())
            .fold(0.0, |m, x| m.max(x.abs())),
        _ => 0.0,
    }
}

/// A box symmetric about a point, widened by [`ROUNDING`]: its largest
/// coordinate along an axis is the sum of the magnitudes of the terms a
/// point's coordinate there is summed from.
fn rounded(bound: Aabb) -> Aabb {
    bound.expanded(ROUNDING * magnitude(&bound))
}

/// The box of an offset from its basis's: an offset point is its basis
/// point moved `distance` along a unit direction, which rounds to within a
/// few ulps of each.
fn offset_reach(basis: &Aabb, distance: f64) -> Aabb {
    let d = distance.abs();
    basis.expanded(ROUNDING.mul_add(d + magnitude(basis), d))
}

/// A stretch of a circle or an ellipse over the angles `(lo, hi)`.
///
/// Along a world axis the conic's coordinate is `c + a cos t + b sin t`,
/// `a` and `b` the radii times the frame axes' parts along it, which is
/// `c + s cos(t - t0)` with `s = hypot(a, b)` and `t0 = atan2(b, a)`. So it
/// is greatest, `c + s`, at `t0` and least, `c - s`, half a turn on, and
/// between them it only rises or falls: a stretch reaches either extreme
/// it sweeps past, and its ends otherwise.
///
/// An angle is rounded where the curve wraps it into its first turn,
/// mirrors it through a trim or reduces it inside a sine, each moving the
/// coordinate by at most its speed, `|a| + |b|`, times an ulp of the
/// largest angle; the scale counts that too.
fn arc_reach(centre: Point, frame: Frame, (rx, ry): (f64, f64), (lo, hi): (f64, f64)) -> Aabb {
    use core::f64::consts::{PI, TAU};
    let (c, x, y) = (
        centre.to_array(),
        frame.x().vector().to_array(),
        frame.y().vector().to_array(),
    );
    let turns = lo.abs().max(hi.abs()).max(TAU);
    per_axis(|k| {
        let (a, b) = (rx * x[k], ry * y[k]);
        let swing = a.hypot(b);
        let scale = (a.abs() + b.abs()).mul_add(1.0 + turns, c[k].abs());
        if hi - lo >= TAU {
            return (c[k] - swing, c[k] + swing, scale);
        }
        let at = |t: f64| {
            let (sin, cos) = t.sin_cos();
            a.mul_add(cos, b.mul_add(sin, c[k]))
        };
        let (mut least, mut most) = ordered(at(lo), at(hi));
        let top = b.atan2(a);
        // Into the turn that starts at the stretch's own start.
        let swept = |angle: f64| lo + (angle - lo).rem_euclid(TAU) <= hi;
        if swept(top) {
            most = c[k] + swing;
        }
        if swept(top + PI) {
            least = c[k] - swing;
        }
        (least, most, scale)
    })
}

/// A stretch of a parabola over its parameters `(lo, hi)`.
///
/// Along a world axis the parabola's coordinate is `c + a t^2 + b t`, `a`
/// the frame's `x` part along it over four times the focal length and `b`
/// its `y` part: a quadratic, standing still only at `t = -b / 2a`, where
/// it is `c - b^2 / 4a`. A stretch reaches that where it holds it, and its
/// ends otherwise.
fn parabola_reach(parabola: &ogeom_math::Parabola, (lo, hi): (f64, f64)) -> Aabb {
    let frame = parabola.frame();
    let (c, x, y) = (
        parabola.apex().to_array(),
        frame.x().vector().to_array(),
        frame.y().vector().to_array(),
    );
    let opening = 1.0 / (4.0 * parabola.focal());
    let reach = lo.abs().max(hi.abs());
    per_axis(|k| {
        let (a, b) = (x[k] * opening, y[k]);
        let at = |t: f64| (a * t).mul_add(t, b.mul_add(t, c[k]));
        let (mut least, mut most) = ordered(at(lo), at(hi));
        if a != 0.0 {
            let still = -b / (2.0 * a);
            if still > lo && still < hi {
                let vertex = c[k] - b * b / (4.0 * a);
                least = least.min(vertex);
                most = most.max(vertex);
            }
        }
        let scale = (a.abs() * reach).mul_add(reach, b.abs().mul_add(reach, c[k].abs()));
        (least, most, scale)
    })
}

/// A stretch of a hyperbola's branch over its parameters `(lo, hi)`.
///
/// Along a world axis the branch's coordinate is `c + a cosh t + b sinh t`,
/// `a` and `b` the radii times the frame axes' parts along it. Its slope
/// `a sinh t + b cosh t` vanishes only where `tanh t = -b / a`, which has a
/// root where `|b| < |a|`, and there the coordinate is
/// `c + sign(a) sqrt(a^2 - b^2)`. A stretch reaches that where it holds
/// it, and its ends otherwise.
///
/// The ends are read as `c + p e^t + q e^-t`, `p = (a + b) / 2` and
/// `q = (a - b) / 2`, a term with no coefficient left out: far out along
/// the branch one exponential overflows, and never both, so an end there
/// is infinite and never `NaN`.
fn hyperbola_reach(hyperbola: &ogeom_math::Hyperbola, (lo, hi): (f64, f64)) -> Aabb {
    let frame = hyperbola.frame();
    let (c, x, y) = (
        hyperbola.centre().to_array(),
        frame.x().vector().to_array(),
        frame.y().vector().to_array(),
    );
    let (major, minor) = (hyperbola.major_radius(), hyperbola.minor_radius());
    let far = lo.abs().max(hi.abs()).cosh();
    per_axis(|k| {
        let (a, b) = (major * x[k], minor * y[k]);
        let grown = |w: f64, t: f64| if w == 0.0 { 0.0 } else { w * t.exp() };
        let (p, q) = ((a + b) / 2.0, (a - b) / 2.0);
        let at = |t: f64| c[k] + grown(p, t) + grown(q, -t);
        let (mut least, mut most) = ordered(at(lo), at(hi));
        if b.abs() < a.abs() {
            let still = (-b / a).atanh();
            if still > lo && still < hi {
                let depth = ((a.abs() - b.abs()) * (a.abs() + b.abs())).sqrt();
                let vertex = depth.copysign(a) + c[k];
                least = least.min(vertex);
                most = most.max(vertex);
            }
        }
        let swing = a.abs() + b.abs();
        let scale = if swing == 0.0 {
            c[k].abs()
        } else {
            swing.mul_add(far, c[k].abs())
        };
        (least, most, scale)
    })
}

/// A helix over its raw angles `(a, b)`.
///
/// A helix never leaves its cylinder, and its rise over the angle interval
/// is linear, so the cylinder's box over that rise contains it, tight along
/// the axis and whole-circle-loose across, the same convention the circle
/// uses. A taper moves the radius linearly too, so the larger of its two
/// ends' radii holds the whole.
fn helix_bounds(h: &ogeom_geom::HelixCurve, (a, b): (f64, f64)) -> Aabb {
    let rise = h.pitch() / core::f64::consts::TAU;
    let slope = h.taper() / core::f64::consts::TAU;
    let reach = slope
        .mul_add(a, h.radius())
        .abs()
        .max(slope.mul_add(b, h.radius()).abs());
    let mid = h.frame().origin() + h.frame().z().vector() * (rise * f64::midpoint(a, b));
    let bound = frame_bounds(
        mid,
        *h.frame(),
        (reach, reach, (rise * (b - a) / 2.0).abs()),
    );
    // The scale of the terms a point is summed from, not of the box: a
    // rise can carry a far origin back near zero, and a taper a wide radius.
    let far = a.abs().max(b.abs());
    let origin = h
        .frame()
        .origin()
        .to_array()
        .into_iter()
        .fold(0.0_f64, |m, x| m.max(x.abs()));
    let radius = slope.abs().mul_add(far, h.radius().abs());
    let scale = rise.abs().mul_add(far, 2.0_f64.mul_add(radius, origin));
    bound.expanded(ROUNDING * scale)
}

/// The box of a spline's control points: by the convex hull property the
/// spline never leaves it.
fn control_hull(control: &[ogeom_math::Weighted<Point>]) -> Aabb {
    control.iter().map(|w| w.point()).collect()
}

/// The hull of all a spline's control points, widened by what evaluating a
/// point rounds: a blend of equal coordinates need not give them back.
///
/// A point is a sum of the control points weighted by parts no less than
/// nought, over the sum of the same weighted parts. However the parts are
/// rounded, that is a point of the hull but for the rounding of the products
/// and the sums, a few ulps of the largest coordinate for each degree.
fn whole_hull(spline: &ogeom_geom::BSplineCurve) -> Aabb {
    let hull = control_hull(spline.control_points());
    hull.expanded(blend_rounding(spline, &hull))
}

/// What the products and sums of a spline's blends round, twice over: eight
/// ulps of the largest coordinate of its control points for each of `2p + 1`
/// blends.
fn blend_rounding(spline: &ogeom_geom::BSplineCurve, hull: &Aabb) -> f64 {
    blends_rounding(spline.degree(), magnitude(hull))
}

/// A B-spline over `(lo, hi)`: the control hull of its piece there.
///
/// The piece is cut out exactly (knot insertion keeps the curve's points
/// and its parameters), so its own hull holds the stretch but for rounding.
/// A range too short to cut is widened to one that can be, which holds it,
/// and a cut that refuses, or a periodic spline, keeps the whole hull.
///
/// The curve evaluates its own knots' parts and the cut blends others, so
/// here a part's rounding shows. Over the `p` levels of an evaluation and
/// the at most `2p` of the cut, a part off by under two ulps moves the
/// projected point by that times `(w_a + w_b) / w` of the two weights it
/// blends over the point's own, no more than twice the ratio `r` of the
/// greatest weight to the least, and times the two points' distance, no
/// more than twice the largest coordinate `m`: under `24 p r m` ulps in
/// all, and the products and sums under `5 p m` more. The margin is
/// `(32 p + 16) r m` ulps. The stretch lies in the whole hull too.
fn spline_reach(spline: &ogeom_geom::BSplineCurve, (lo, hi): (f64, f64), tol: Tolerances) -> Aabb {
    let whole = whole_hull(spline);
    let (a, b) = spline.domain();
    if spline.is_periodic() || (lo <= a && hi >= b) {
        return whole;
    }
    let cut = 2.0 * tol.parametric();
    let (lo, hi) = if hi - lo > cut {
        (lo, hi)
    } else {
        let middle = f64::midpoint(lo, hi);
        ((middle - cut).max(a), (middle + cut).min(b))
    };
    let Ok(piece) = spline.segment((lo, hi), tol) else {
        return whole;
    };
    let (least, most) = spline
        .control_points()
        .iter()
        .fold((f64::INFINITY, 0.0_f64), |(least, most), w| {
            (least.min(w.weight), most.max(w.weight))
        });
    let rounding = 2.0 * blend_rounding(spline, &whole) * (most / least);
    control_hull(piece.control_points())
        .expanded(rounding)
        .intersection(&whole)
}

/// A guaranteed bound for every point a surface evaluates to over its own
/// domain: [`surface_bounds_over`] its domain.
///
/// # Errors
///
/// As [`surface_bounds_over`]: a plane whose domain runs to the ends of the
/// world has no finite bound.
pub fn surface_bounds(surface: &SurfaceGeometry, tol: Tolerances) -> OgeomResult<Aabb> {
    surface_bounds_over(surface, surface.domain(), tol)
}

/// A guaranteed bound for every point a surface evaluates to over the
/// window `(u, v)` of its chart, each a `(least, greatest)` range.
///
/// Evaluation brings a parameter into the domain first: along a direction
/// that repeats it wraps it, and along any other it clamps one within the
/// parametric confusion of the domain and otherwise wraps it into the
/// domain or refuses it. So along a direction that does not repeat the
/// window is cut to the domain where it stays that near it and is the
/// whole domain otherwise. A plane is evaluated
/// anywhere and takes the window as it stands. Each kind is then bounded
/// in closed form:
///
/// - a plane by its window's four corners;
/// - a drum or a cone, along each world axis, by its two rings at the
///   window's heights;
/// - a sphere or a torus by its centre and its reach along each world
///   axis;
/// - a patch by the control hull of its piece over the window;
/// - a revolution by its generatrix's bound over the window's `v` turned
///   about the axis;
/// - an extrusion by its curve's bound over the window's `u` swept to both
///   ends of its `v`;
/// - an offset by its basis's bound grown by the distance;
/// - a trim by its basis over the window cut to the trim.
///
/// Each is widened by what evaluating a point rounds, stated beside it, so
/// a point the surface evaluates to lies inside however it rounds.
///
/// # Errors
///
/// [`OgeomError::Domain`](ogeom_core::OgeomError::Domain) if the window is
/// not finite, or for a plane, runs to [`LINE_EXTENT`] along `u`, as an
/// untrimmed plane's does: it has no finite bound until trimmed. Whatever
/// the surface's curves report when asked for a point.
pub fn surface_bounds_over(
    surface: &SurfaceGeometry,
    (u, v): Window,
    tol: Tolerances,
) -> OgeomResult<Aabb> {
    let window = (ordered(u.0, u.1), ordered(v.0, v.1));
    if ![window.0.0, window.0.1, window.1.0, window.1.1]
        .iter()
        .all(|x| x.is_finite())
    {
        ogeom_bail!(Domain, "surface window {window:?} is not finite");
    }
    let (u, v) = match surface {
        SurfaceGeometry::Plane(_) => window,
        _ => evaluated_window(surface, window, tol),
    };
    Ok(match surface {
        // Each coordinate is `o + x u + y v` rounded step by step, which
        // rounding keeps monotone in `u` and in `v`, so the evaluated
        // corners bound every point evaluated inside the window, exactly.
        SurfaceGeometry::Plane(p) => {
            if u.0 <= -LINE_EXTENT || u.1 >= LINE_EXTENT {
                ogeom_bail!(
                    Domain,
                    "an unbounded plane has no finite bound; trim it before asking"
                );
            }
            let mut out = Aabb::EMPTY;
            for (a, b) in [(u.0, v.0), (u.0, v.1), (u.1, v.0), (u.1, v.1)] {
                out = out.with_point(p.point_at(a, b, tol)?);
            }
            out
        }
        SurfaceGeometry::Cylinder(c) => {
            let cylinder = c.cylinder();
            ring_reach(cylinder.frame(), v, (cylinder.radius(), cylinder.radius()))
        }
        SurfaceGeometry::Cone(c) => {
            let cone = c.cone();
            ring_reach(cone.frame(), v, (cone.radius_at(v.0), cone.radius_at(v.1)))
        }
        SurfaceGeometry::Sphere(s) => sphere_reach(&s.sphere()),
        SurfaceGeometry::Torus(t) => torus_reach(&t.torus()),
        SurfaceGeometry::BSpline(s) => patch_reach(s, (u, v), tol),
        SurfaceGeometry::Revolution(r) => revolution_reach(r, v, tol)?,
        // Each coordinate is the curve's plus the direction's part times
        // `v`, both rounded, which rounding keeps monotone in each: the
        // curve's bound moved to either end of the window, rounded as the
        // surface rounds it, holds every point exactly.
        SurfaceGeometry::Extrusion(e) => {
            let base = curve_bounds_over(e.curve(), u, tol)?;
            let at =
                |s: f64| base.transformed(&ogeom_math::Transform::translation(e.direction() * s));
            at(v.0).union(&at(v.1))
        }
        SurfaceGeometry::Offset(o) => {
            offset_reach(&surface_bounds_over(o.basis(), (u, v), tol)?, o.distance())
        }
        SurfaceGeometry::Trimmed(t) => surface_bounds_over(t.basis(), (u, v), tol)?,
    })
}

/// The window a surface's evaluation reads `(u, v)` over, along each
/// direction that does not repeat: cut to the domain where it stays
/// within the parametric confusion of it, where evaluation clamps, and
/// the whole domain otherwise, where it wraps or refuses. A direction that
/// repeats keeps the window; every bound above is the same over any turn
/// of it, or reads the curve that repeats with it.
fn evaluated_window(surface: &SurfaceGeometry, (u, v): Window, tol: Tolerances) -> Window {
    let (du, dv) = surface.domain();
    let slack = tol.parametric();
    let held = |(lo, hi): (f64, f64), (a, b): (f64, f64), repeats: bool| {
        if repeats {
            (lo, hi)
        } else if lo >= a - slack && hi <= b + slack {
            (lo.clamp(a, b), hi.clamp(a, b))
        } else {
            (a, b)
        }
    };
    (
        held(u, du, surface.is_periodic_u()),
        held(v, dv, surface.is_periodic_v()),
    )
}

/// A drum or a cone about `frame`'s `z` between the heights `(h0, h1)`,
/// of signed radii `(r0, r1)` there.
///
/// Along a world axis a point's coordinate is `o + r(h) (x cos u + y sin
/// u) + z h`, `x`, `y`, `z` the frame axes' parts along it. The bracket
/// reaches `hypot(x, y)` at some angle and never more, and the radius is
/// linear in `h`, so the coordinate's greatest, `o + z h + |r(h)| hypot(x,
/// y)`, is convex in `h` and its least concave: both are at the window's
/// ends.
///
/// Evaluation sums four terms, each the product of at most three rounded
/// factors (a sine or a cosine within an ulp, the radius at the height one
/// rounding off the line it lies on), so it is off by under eight
/// roundings of the sum of the terms' magnitudes, the scale here; the
/// margin is twice that, [`ROUNDING`].
///
/// Two kinds of axis need no margin. Along one the frame's `x` and `y`
/// have no part in, the coordinate is `o + z h` rounded the same way at
/// every angle, monotone in `h`: the same sum at the two heights bounds it
/// exactly. Along one only `x` or only `y` has a part `p` in, the
/// coordinate is `o` plus `p (r(h) cos u)` or its sine, the other terms
/// exact zeros: each rounded factor is no larger than exactly, the radius
/// at a height no larger than at an end (a fused step, monotone in `h`),
/// so `o` plus or minus `|p|` times the greater radius, rounded the same
/// way, bounds it exactly.
fn ring_reach(frame: Frame, (h0, h1): (f64, f64), (r0, r1): (f64, f64)) -> Aabb {
    let (o, x, y, z) = (
        frame.origin().to_array(),
        frame.x().vector().to_array(),
        frame.y().vector().to_array(),
        frame.z().vector().to_array(),
    );
    let (r0, r1) = (r0.abs(), r1.abs());
    let (rise, radius) = (h0.abs().max(h1.abs()), r0.max(r1));
    per_axis(|k| {
        if x[k] == 0.0 && y[k] == 0.0 {
            let (least, most) = ordered(o[k] + z[k] * h0, o[k] + z[k] * h1);
            return (least, most, 0.0);
        }
        if z[k] == 0.0 && (x[k] == 0.0 || y[k] == 0.0) {
            let reach = (x[k] + y[k]).abs() * radius;
            return (o[k] - reach, o[k] + reach, 0.0);
        }
        let swing = x[k].hypot(y[k]);
        let (c0, c1) = (z[k].mul_add(h0, o[k]), z[k].mul_add(h1, o[k]));
        let least = r0.mul_add(-swing, c0).min(r1.mul_add(-swing, c1));
        let most = r0.mul_add(swing, c0).max(r1.mul_add(swing, c1));
        let scale = radius.mul_add(
            x[k].abs() + y[k].abs(),
            z[k].abs().mul_add(rise, o[k].abs()),
        );
        (least, most, scale)
    })
}

/// A sphere: along a world axis a point's coordinate is the centre's plus
/// `r` times the frame axes' parts along it dotted with a unit vector,
/// which the length of those parts bounds (Cauchy-Schwarz), whatever the
/// frame.
///
/// Evaluation sums four terms, each the product of at most four rounded
/// factors, two of them sines or cosines within an ulp: under eight
/// roundings of the terms' magnitudes, and the margin twice that. Along an
/// axis only one frame axis has a part `p` in, the coordinate is the
/// centre's plus one product of factors each rounded no larger than
/// exactly, the other terms exact zeros: the centre's plus or minus
/// `|p| r`, rounded the same way, bounds it with no margin.
fn sphere_reach(sphere: &ogeom_math::Sphere) -> Aabb {
    let frame = sphere.frame();
    let (c, x, y, z) = (
        sphere.centre().to_array(),
        frame.x().vector().to_array(),
        frame.y().vector().to_array(),
        frame.z().vector().to_array(),
    );
    let r = sphere.radius();
    per_axis(|k| {
        if [x[k], y[k], z[k]].iter().filter(|p| **p != 0.0).count() <= 1 {
            let reach = (x[k] + y[k] + z[k]).abs() * r;
            return (c[k] - reach, c[k] + reach, 0.0);
        }
        let reach = r * x[k].hypot(y[k]).hypot(z[k]);
        let scale = r.mul_add(x[k].abs() + y[k].abs() + z[k].abs(), c[k].abs());
        (c[k] - reach, c[k] + reach, scale)
    })
}

/// A torus of major radius `R` and minor `r`: along a world axis a point's
/// coordinate is the centre's plus `(R + r cos v) w + r z sin v`, `w` the
/// frame's `x cos u + y sin u` part, no larger than `s = hypot(x, y)`. With
/// `R` no less than nought, `|R + r cos v| s + r z sin v` is at most
/// `R s + r hypot(s, z)` (Cauchy-Schwarz in `v`), on either branch of the
/// absolute value.
///
/// Evaluation sums three terms, each the product of at most three rounded
/// factors, the ring's radius one fused rounding off and the bracket two:
/// under eight roundings of the terms' magnitudes, and the margin twice
/// that. Along an axis only `z`, or only `x` or only `y`, has a part `p`
/// in, the coordinate is the centre's plus one product of factors each
/// rounded no larger than exactly (the ring's radius no larger than `R +
/// r` rounded), the other terms exact zeros: the centre's plus or minus
/// `|p| r`, or `|p| (R + r)`, rounded the same way, bounds it with no
/// margin.
fn torus_reach(torus: &ogeom_math::Torus) -> Aabb {
    let frame = torus.frame();
    let (c, x, y, z) = (
        torus.centre().to_array(),
        frame.x().vector().to_array(),
        frame.y().vector().to_array(),
        frame.z().vector().to_array(),
    );
    let (major, minor) = (torus.major_radius().abs(), torus.minor_radius().abs());
    per_axis(|k| {
        if x[k] == 0.0 && y[k] == 0.0 {
            let reach = z[k].abs() * minor;
            return (c[k] - reach, c[k] + reach, 0.0);
        }
        if z[k] == 0.0 && (x[k] == 0.0 || y[k] == 0.0) {
            let reach = (x[k] + y[k]).abs() * (major + minor);
            return (c[k] - reach, c[k] + reach, 0.0);
        }
        let side = x[k].hypot(y[k]);
        let reach = major.mul_add(side, minor * side.hypot(z[k]));
        let scale = (major + minor).mul_add(
            x[k].abs() + y[k].abs(),
            minor.mul_add(z[k].abs(), c[k].abs()),
        );
        (c[k] - reach, c[k] + reach, scale)
    })
}

/// What the products and sums of a blend over `levels` levels of a
/// spline's knots round, twice over: eight ulps of `reach`, the largest
/// coordinate of the points blended, for each of `2 levels + 1` blends.
fn blends_rounding(levels: usize, reach: f64) -> f64 {
    #[allow(clippy::cast_precision_loss)]
    let blends = 2.0 * levels as f64 + 1.0;
    8.0 * f64::EPSILON * blends * reach
}

/// A patch over the window `(u, v)`: the control hull of its piece there.
///
/// A point of a patch is a sum of its control points weighted by the
/// products of a `u` part and a `v` part, each no less than nought however
/// it rounds, over the sum of the same weighted products: a point of the
/// hull but for the rounding of the products and the sums, as on a curve
/// ([`whole_hull`]), over the `p + q` levels of the two directions. So the
/// whole hull, widened by [`blends_rounding`] over `p + q` levels, holds
/// every point.
///
/// A window inside the domain cuts the patch down to it, along `u` and
/// then along `v` ([`spline_hull_over`]), knot insertion keeping its
/// points and parameters. The cut blends other knots' parts than the
/// evaluation does, so, as for a curve's piece ([`spline_reach`]), over the
/// `p + q` levels of an evaluation and the at most `2 (p + q)` of the cuts
/// a part's rounding moves a point by under twice the ratio of the
/// greatest weight to the least times twice the largest coordinate: the
/// piece's hull is widened by twice the whole hull's margin times that
/// ratio, and kept within the whole hull.
fn patch_reach(spline: &ogeom_geom::BSplineSurface, (u, v): Window, tol: Tolerances) -> Aabb {
    let grid = spline.grid();
    let net = control_hull(grid.points());
    let levels = spline.u_knots().degree() + spline.v_knots().degree();
    let margin = blends_rounding(levels, magnitude(&net));
    let whole = net.expanded(margin);
    let ((ua, ub), (va, vb)) = spline.domain();
    if u.0 <= ua && u.1 >= ub && v.0 <= va && v.1 >= vb {
        return whole;
    }
    let (least, most) = grid
        .points()
        .iter()
        .fold((f64::INFINITY, 0.0_f64), |(least, most), w| {
            (least.min(w.weight), most.max(w.weight))
        });
    spline_hull_over(spline, u, v, tol)
        .expanded(2.0 * margin * (most / least))
        .intersection(&whole)
}

/// A surface of revolution over its generatrix's parameters `v`, turned
/// through every angle.
///
/// Every point lies on a circle about the axis through a point of the
/// generatrix's bound, no farther from the axis than that bound's farthest
/// corner (distance to a line is convex), and at a height along it between
/// the corners' (projection is linear).
///
/// A point is the generatrix's turned by a rotation whose entries are each
/// within four ulps of the exact ones (a sine or a cosine within an ulp and
/// at most three roundings of terms below one), applied as the matrix times
/// the point plus a translation that is the axis point less the matrix
/// times it. That is off the exact turn by under eighteen ulps of `m + a`,
/// `m` the largest coordinate of the point and `a` of the axis point, and
/// the distance and the projection here round by under ten more: the
/// margin, [`ROUNDING`] of twice `m + a`, holds both.
fn revolution_reach(
    r: &ogeom_geom::RevolutionSurface,
    v: (f64, f64),
    tol: Tolerances,
) -> OgeomResult<Aabb> {
    let curve = curve_bounds_over(r.curve(), v, tol)?;
    // A generatrix bounded past what `f64` holds (a branch over a domain as
    // long as a format's stand-in for an unbounded one) leaves the surface
    // unbounded on every side: the distances and projections below would
    // read its corners as `NaN`.
    if !curve
        .corners()
        .iter()
        .all(|c| c.to_array().iter().all(|x| x.is_finite()))
    {
        let everywhere = Vector::splat(f64::INFINITY);
        return Ok(Aabb::of_corners(
            Point::ORIGIN - everywhere,
            Point::ORIGIN + everywhere,
        ));
    }
    let axis = r.axis();
    let mut reach: f64 = 0.0;
    let mut along = Aabb::EMPTY;
    for corner in curve.corners() {
        reach = reach.max(axis.distance_to(corner));
        along = along.with_point(axis.project(corner));
    }
    let radial = Vector::splat(reach);
    let turned = along.union(&Aabb::of_corners(
        along.low().unwrap_or(axis.location) - radial,
        along.high().unwrap_or(axis.location) + radial,
    ));
    let pivot = magnitude(&Aabb::of_point(axis.location));
    Ok(turned.expanded(ROUNDING * 2.0 * (magnitude(&curve) + pivot)))
}

/// A curve on a surface over `range` of its chart curve: its surface's
/// bound over the window of the chart its chart curve's points take there
/// ([`chart_reach`]), which holds every parameter the surface is asked at
/// however the chart curve rounds. Where that window reaches past what
/// `f64` holds, the surface's whole bound.
///
/// # Errors
///
/// As [`chart_reach`] and [`surface_bounds_over`].
fn on_surface_reach(
    c: &ogeom_geom::CurveOnSurface,
    range: (f64, f64),
    tol: Tolerances,
) -> OgeomResult<Aabb> {
    let (lo, hi) = chart_reach(c.pcurve(), range, tol)?;
    if [lo.x, lo.y, hi.x, hi.y].iter().all(|x| x.is_finite()) {
        surface_bounds_over(c.surface(), ((lo.x, hi.x), (lo.y, hi.y)), tol)
    } else {
        surface_bounds(c.surface(), tol)
    }
}

/// A chart curve's bound over `range`, before rounding: its least and
/// greatest along each chart axis, and the margin evaluating a point
/// along each axis takes, twice over, from [`ROUNDING`] of the scale of
/// the terms a coordinate is summed from.
struct ChartReach {
    lo: [f64; 2],
    hi: [f64; 2],
    margin: [f64; 2],
}

impl ChartReach {
    /// Along each axis `extent` gives the least, the greatest and the
    /// scale of the terms.
    fn per_axis(mut extent: impl FnMut(usize) -> (f64, f64, f64)) -> Self {
        let (mut lo, mut hi, mut margin) = ([0.0; 2], [0.0; 2], [0.0; 2]);
        for k in 0..2 {
            let (least, most, scale) = extent(k);
            (lo[k], hi[k], margin[k]) = (least, most, ROUNDING * scale);
        }
        Self { lo, hi, margin }
    }

    /// The box widened by its margin; a side that cannot be computed is
    /// left unbounded, never `NaN`.
    fn rounded(&self) -> (Point2, Point2) {
        let side = |x: f64, far: f64| if x.is_nan() { far } else { x };
        (
            Point2::new(
                side(self.lo[0] - self.margin[0], f64::NEG_INFINITY),
                side(self.lo[1] - self.margin[1], f64::NEG_INFINITY),
            ),
            Point2::new(
                side(self.hi[0] + self.margin[0], f64::INFINITY),
                side(self.hi[1] + self.margin[1], f64::INFINITY),
            ),
        )
    }
}

/// A guaranteed bound, as its low and high corners, for every point a
/// chart curve evaluates to over `range` of its parameter, and for the
/// exact curve there.
///
/// # Errors
///
/// As [`chart_parts`].
fn chart_reach(
    curve: &PlanarCurve,
    range: (f64, f64),
    tol: Tolerances,
) -> OgeomResult<(Point2, Point2)> {
    Ok(chart_parts(curve, range, tol)?.rounded())
}

/// [`chart_reach`] before its margin, kind by kind. A chart curve's
/// evaluation clamps a parameter to its domain, or wraps one round a
/// circle or an ellipse, so the range is cut to the domain first:
///
/// - a segment by its two ends, each coordinate `o + d t` rounded, which
///   rounding keeps monotone;
/// - a circle or an ellipse, along each axis, by its centre and
///   `hypot(a, b)`, `a` and `b` the radii times the frame axes' parts;
/// - a hyperbola's branch over the parameters `t` it takes by its centre
///   and `(|a| + |b|) cosh t` at the larger `|t|`, the most `a cosh t +
///   b sinh t` can be;
/// - a spline by its control hull ([`whole_hull`]'s argument);
/// - a trigonometric trace `c + d t + a cos t + b sin t` by its ends and
///   twice its swing `|a| + |b|`: its straight part runs between where it
///   stands at the ends, each within the swing of the curve there, and the
///   curve stands within the swing of it;
/// - a trim by its basis over the range carried through it, mirrored
///   across its domain when it runs backwards, as it evaluates;
/// - an offset by its basis grown by the distance.
///
/// Every coordinate is summed from at most four terms of at most three
/// rounded factors (a sine, a cosine or a hyperbolic function within an
/// ulp or two): off by under eight roundings of the terms' magnitudes, the
/// scale each margin is [`ROUNDING`] of.
///
/// # Errors
///
/// [`OgeomError::Domain`](ogeom_core::OgeomError::Domain) if the range is
/// not finite; whatever the curve reports when asked for a point.
fn chart_parts(curve: &PlanarCurve, range: (f64, f64), tol: Tolerances) -> OgeomResult<ChartReach> {
    use ogeom_geom::Curve2d as _;
    let (lo, hi) = ordered(range.0, range.1);
    if !lo.is_finite() || !hi.is_finite() {
        ogeom_bail!(Domain, "chart curve range [{lo}, {hi}] is not finite");
    }
    let (a, b) = curve.domain();
    let (lo, hi) = if curve.is_periodic() {
        (lo, hi)
    } else {
        (lo.clamp(a, b), hi.clamp(a, b))
    };
    // The parameters a curve that runs backwards over its domain evaluates.
    let mirrored = |reversed: bool| {
        if reversed {
            (a + b - hi, a + b - lo)
        } else {
            (lo, hi)
        }
    };
    let ellipse = |centre: Point2, frame: ogeom_math::Frame2, (rx, ry): (f64, f64)| {
        let (c, x, y) = (centre.to_array(), frame.x().vector(), frame.y().vector());
        let (x, y) = ([x.x, x.y], [y.x, y.y]);
        ChartReach::per_axis(|k| {
            let (p, q) = (rx * x[k], ry * y[k]);
            let swing = p.hypot(q);
            (c[k] - swing, c[k] + swing, p.abs() + q.abs() + c[k].abs())
        })
    };
    Ok(match curve {
        PlanarCurve::Line(l) => {
            let (p, q) = (curve.point_at(lo, tol)?, curve.point_at(hi, tol)?);
            let axis = l.axis();
            let (o, d) = (axis.location, axis.direction.vector());
            let far = lo.abs().max(hi.abs());
            let (o, d, p, q) = ([o.x, o.y], [d.x, d.y], [p.x, p.y], [q.x, q.y]);
            ChartReach::per_axis(|k| {
                let (least, most) = ordered(p[k], q[k]);
                (least, most, d[k].abs().mul_add(far, o[k].abs()))
            })
        }
        PlanarCurve::Circle(c) => {
            let circle = c.circle();
            ellipse(
                circle.centre(),
                circle.frame(),
                (circle.radius(), circle.radius()),
            )
        }
        PlanarCurve::Ellipse(e) => {
            let shape = e.ellipse();
            ellipse(
                shape.centre(),
                shape.frame(),
                (shape.major_radius(), shape.minor_radius()),
            )
        }
        PlanarCurve::Hyperbola(h) => {
            let branch = h.hyperbola();
            let (t0, t1) = mirrored(h.is_reversed());
            let far = t0.abs().max(t1.abs()).cosh();
            let (c, x, y) = (
                branch.centre().to_array(),
                branch.frame().x().vector(),
                branch.frame().y().vector(),
            );
            let (x, y) = ([x.x, x.y], [y.x, y.y]);
            let (major, minor) = (branch.major_radius(), branch.minor_radius());
            ChartReach::per_axis(|k| {
                let swing = (major * x[k]).abs() + (minor * y[k]).abs();
                let reach = if swing == 0.0 { 0.0 } else { swing * far };
                (c[k] - reach, c[k] + reach, reach + c[k].abs())
            })
        }
        PlanarCurve::BSpline(s) => {
            let (mut least, mut most) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
            for w in s.control_points() {
                let p = w.point();
                for (k, x) in [p.x, p.y].into_iter().enumerate() {
                    least[k] = least[k].min(x);
                    most[k] = most[k].max(x);
                }
            }
            let reach = least
                .iter()
                .chain(&most)
                .fold(0.0_f64, |m, x| m.max(x.abs()));
            let margin = blends_rounding(s.knots().degree(), reach);
            ChartReach {
                lo: least,
                hi: most,
                margin: [margin; 2],
            }
        }
        PlanarCurve::Trig(t) => {
            let (t0, t1) = mirrored(t.is_reversed());
            let (p, q) = (curve.point_at(lo, tol)?, curve.point_at(hi, tol)?);
            let far = t0.abs().max(t1.abs());
            let (c, d, a, b) = (t.constant(), t.linear(), t.cosine(), t.sine());
            let (c, d, a, b) = ([c.x, c.y], [d.x, d.y], [a.x, a.y], [b.x, b.y]);
            let (p, q) = ([p.x, p.y], [q.x, q.y]);
            ChartReach::per_axis(|k| {
                let swing = 2.0 * (a[k].abs() + b[k].abs());
                let (least, most) = ordered(p[k], q[k]);
                let scale = d[k]
                    .abs()
                    .mul_add(far, c[k].abs() + a[k].abs() + b[k].abs());
                (least - swing, most + swing, scale)
            })
        }
        PlanarCurve::Trimmed(t) => chart_parts(t.basis(), mirrored(t.is_reversed()), tol)?,
        // A point is its basis's moved the distance along a unit normal,
        // which rounds to within a few ulps of each.
        PlanarCurve::Offset(o) => {
            let basis = chart_parts(o.basis(), (lo, hi), tol)?;
            let d = o.distance().abs();
            let reach = basis
                .lo
                .iter()
                .chain(&basis.hi)
                .fold(0.0_f64, |m, x| m.max(x.abs()));
            ChartReach {
                lo: basis.lo.map(|x| x - d),
                hi: basis.hi.map(|x| x + d),
                margin: basis.margin.map(|m| ROUNDING.mul_add(d + reach, m)),
            }
        }
    })
}

/// The box of a point displaced by `(x, y, z)` extents along a frame's axes.
///
/// Every axis of the result gets the sum of the absolute contributions from all
/// three frame directions, which is what makes it a bound rather than an
/// estimate: a tilted frame's extent projects onto every world axis at once.
fn frame_bounds(centre: Point, frame: ogeom_math::Frame, extent: (f64, f64, f64)) -> Aabb {
    let (ex, ey, ez) = extent;
    let reach = |axis: fn(&Vector) -> f64| {
        (frame.x().vector().pipe(axis) * ex).abs()
            + (frame.y().vector().pipe(axis) * ey).abs()
            + (frame.z().vector().pipe(axis) * ez).abs()
    };
    let r = Vector::new(reach(|v| v.x), reach(|v| v.y), reach(|v| v.z));
    Aabb::of_corners(centre - r, centre + r)
}

/// A tiny helper so the reach computation above reads as one expression.
trait Pipe {
    fn pipe<R>(&self, f: impl FnOnce(&Self) -> R) -> R;
}

impl Pipe for Vector {
    fn pipe<R>(&self, f: impl FnOnce(&Self) -> R) -> R {
        f(self)
    }
}

/// A guaranteed bound for a shape, including everything below it.
///
/// Vertices contribute their point widened by their own tolerance, since a
/// vertex genuinely occupies that much space. Edges and faces contribute the
/// bound of their geometry, likewise widened.
///
/// # Errors
///
/// [`OgeomError::Dangling`](ogeom_core::OgeomError::Dangling) if any handle fails to
/// resolve, and whatever the geometry's own bound reports.
pub fn shape_bounds(model: &Model, shape: &Shape, tol: Tolerances) -> OgeomResult<Aabb> {
    // Shared sub-shapes are bounded once per call: in a closed solid every
    // edge is reached from two faces and every vertex from several edges.
    let mut seen = ogeom_core::FastMap::default();
    bounds_within(model, shape, tol, &mut seen)
}

/// [`shape_bounds`], remembering what it has bounded, by node and placement.
fn bounds_within(
    model: &Model,
    shape: &Shape,
    tol: Tolerances,
    seen: &mut ogeom_core::FastMap<(ogeom_topo::TShapeId, ogeom_topo::Location), Aabb>,
) -> OgeomResult<Aabb> {
    let key = (shape.node(), shape.location().clone());
    if let Some(known) = seen.get(&key) {
        return Ok(*known);
    }
    let Some(node) = model.node(shape) else {
        ogeom_bail!(Dangling, "shape refers to a node not in this model");
    };
    let placement = shape.transform(model.datums())?;

    // Heights along one world axis a face reaches inside itself, where all
    // else about the points there is already bounded ([`patch_bulge`]).
    let mut reaches: Vec<(usize, f64)> = Vec::new();
    // A face whose bound is read off its boundary, with the surface and
    // placement its points' rounding is read from ([`face_rounding`]).
    let mut rounds = None;
    let own = match node.data() {
        NodeData::Vertex(v) => Aabb::of_point(placement.apply(v.point)).expanded(v.tolerance.get()),
        NodeData::Edge(e) => {
            let mut out = Aabb::EMPTY;
            for repr in &e.representations {
                if let ogeom_topo::EdgeRepr::Curve3d {
                    curve,
                    range,
                    location,
                } = repr
                    && let Some(geometry) = model.geometry().curve(*curve)
                {
                    // Over the range the edge uses, not the curve's whole
                    // carrier: an imported edge sits on a few millimetres of
                    // a line that runs to the ends of the world. The curve
                    // stands where its own location puts it in the edge.
                    let at = placement * location.composed(model.datums())?;
                    out = out.union(&curve_bounds_over(geometry, *range, tol)?.transformed(&at));
                }
            }
            out
        }
        NodeData::Face(f) => {
            // A face's boundary is bounded by the wires below it, so what
            // the face itself has to add is only where its surface bulges
            // past that boundary: a dome past its equator. A trimmed face
            // whose carrier runs to the ends of the world must not bring
            // the carrier: an imported plane's window spans kilometres, and
            // a cylinder's height domain more, and either would drown every
            // consumer that asks a body how big it is.
            //
            // A face with no boundary at all (a whole sphere, a natural
            // face) has nothing below it and keeps its surface's bound.
            // The surface stands where the face's own location puts it.
            let carrier = placement * f.location.composed(model.datums())?;
            match model.geometry().surface(f.surface) {
                Some(surface) if !model.children_of(shape)?.is_empty() => {
                    let (own, levels) =
                        patch_bulge(model, shape, surface, f.surface, &carrier, tol)?;
                    reaches = levels;
                    rounds = Some((surface, carrier));
                    own
                }
                Some(surface) => surface_bounds(surface, tol)
                    .unwrap_or(Aabb::EMPTY)
                    .transformed(&carrier),
                None => Aabb::EMPTY,
            }
        }
        NodeData::Container => Aabb::EMPTY,
    };
    // The bound holds each shape's own geometry widened by its own
    // tolerance, a face's surface running up to its edges' curves. So a
    // face's tolerance widens its boundary too: a plane's own bound is
    // empty, and widening that alone would widen nothing. A sub-shape's
    // bound already holds the band of its own tolerance about its geometry,
    // so it is widened only by what this shape's tolerance adds past the
    // least such band.
    let widened_by = match node.data() {
        NodeData::Edge(e) => e.tolerance.get(),
        NodeData::Face(f) => f.tolerance.get(),
        NodeData::Vertex(_) | NodeData::Container => 0.0,
    };

    let mut held = Aabb::EMPTY;
    let mut least = f64::INFINITY;
    for child in model.children_of(shape)? {
        held = held.union(&bounds_within(model, &child, tol, seen)?);
        if widened_by > 0.0 || rounds.is_some() {
            least = least.min(carried(model, &child)?);
        }
    }
    // A face's points round off the exact face its boundary and bulges
    // bound, and the boundary's least band holds that much of it already.
    let rounding = rounds.map_or([0.0; 3], |(surface, carrier)| {
        face_rounding(surface, &carrier, &held)
    });
    let own = grown(own.expanded(widened_by), rounding);
    let mut out = own.union(&grown(
        held,
        rounding.map(|r| (widened_by + r - least).max(0.0)),
    ));
    for (axis, level) in reaches {
        out = match reaching(out, axis, level, widened_by + rounding[axis]) {
            Some(stretched) => stretched,
            // Nothing else bounded to stretch: the carrier's whole bound.
            None => match node.data() {
                NodeData::Face(f) => model
                    .geometry()
                    .surface(f.surface)
                    .and_then(|surface| surface_bounds(surface, tol).ok())
                    .unwrap_or(Aabb::EMPTY)
                    .transformed(&(placement * f.location.composed(model.datums())?))
                    .expanded(widened_by),
                _ => out,
            },
        };
    }
    seen.insert(key, out);
    Ok(out)
}

/// The least tolerance band [`bounds_within`] holds about the geometry of
/// every point of `shape`: a vertex's, an edge's or a face's own tolerance,
/// and for a wire or any other container the least of what it holds.
fn carried(model: &Model, shape: &Shape) -> OgeomResult<f64> {
    let Some(node) = model.node(shape) else {
        ogeom_bail!(Dangling, "shape refers to a node not in this model");
    };
    Ok(match node.data() {
        NodeData::Vertex(v) => v.tolerance.get(),
        NodeData::Edge(e) => e.tolerance.get(),
        NodeData::Face(f) => f.tolerance.get(),
        NodeData::Container => {
            let mut least = f64::INFINITY;
            for child in model.children_of(shape)? {
                least = least.min(carried(model, &child)?);
            }
            least
        }
    })
}

/// `bound` stretched along world axis `axis` to hold `level`, widened by
/// `by`; `None` where `bound` is empty and has no other extent to keep.
fn reaching(bound: Aabb, axis: usize, level: f64, by: f64) -> Option<Aabb> {
    let (low, high) = (bound.low()?, bound.high()?);
    let (mut low, mut high) = (low.to_array(), high.to_array());
    low[axis] = low[axis].min(level - by);
    high[axis] = high[axis].max(level + by);
    Some(Aabb::of_corners(
        Point::from_array(low),
        Point::from_array(high),
    ))
}

/// Where a face's surface reaches past the boundary that trims it, placed
/// by `placement`, and the heights along one world axis it reaches as a
/// whole parallel (see below).
///
/// A flat or ruled patch reaches nowhere: every one of its points lies on a
/// straight line between two points of its own boundary, so the boundary's
/// bound holds it and this adds nothing. A cone face that may hold its
/// apex adds the apex: the rulings of a cap over it run from the rim to
/// the apex, not to the rim again. A sphere's or a torus's does (a
/// sphere zone's apex is a bulge between its rims, past the hull of every
/// vertex it has), and for those the bulge is where the surface reaches its
/// own extreme along each world axis, when that point lies inside the face.
/// What evaluating those faces' points rounds past this is
/// [`face_rounding`].
///
/// An extrusion is ruled too, where [`swept_rounding`] bounds what its
/// points round; of another curve, it is bounded as a patch is. A patch is
/// bounded by its surface's bound over the chart window its trim stays in
/// ([`surface_bounds_over`]). Anything else keeps its surface's whole
/// bound: a revolution's carrier is the only bound there is for it.
fn patch_bulge(
    model: &Model,
    face: &Shape,
    surface: &SurfaceGeometry,
    surface_id: ogeom_topo::SurfaceId,
    placement: &ogeom_math::Transform,
    tol: Tolerances,
) -> OgeomResult<(Aabb, Vec<(usize, f64)>)> {
    use ogeom_geom::Surface as _;
    let carried = |local: Aabb| Ok((local.transformed(placement), Vec::new()));
    // A cone's point closes no ruling between two boundary points: a cap
    // over the apex holds a point its boundary's hull may leave out.
    if let Some(cone) = cone_of(surface)
        && may_hold_apex(model, face, surface_id, &cone, tol)?
    {
        return Ok((Aabb::of_point(placement.apply(cone.apex())), Vec::new()));
    }
    let ruled = match surface {
        SurfaceGeometry::Extrusion(e) => swept_rounding(e, [0.0; 3]).is_some(),
        other => flat_or_drum(other),
    };
    if ruled {
        // Flat, or ruled along a straight generator: the boundary says all.
        return Ok((Aabb::EMPTY, Vec::new()));
    }
    let frame = match surface {
        SurfaceGeometry::Sphere(s) => s.sphere().frame(),
        SurfaceGeometry::Torus(t) => t.torus().frame(),
        // A patch's whole net is honest and can still be useless. A patch
        // with one enormous knot span beside the spans that hold the shape
        // carries its face in the small spans, and the whole net bounds it
        // at the size of the enormous one, which is what a viewer frames a
        // scene to, so the part draws as a speck. The trim says which part
        // of the net can matter.
        SurfaceGeometry::BSpline(_) | SurfaceGeometry::Extrusion(_) => {
            let Some(window) = chart_window(model, face, surface_id, surface, false, tol)? else {
                return carried(surface_bounds(surface, tol).unwrap_or(Aabb::EMPTY));
            };
            return carried(
                surface_bounds_over(surface, window, tol)
                    .or_else(|_| surface_bounds(surface, tol))
                    .unwrap_or(Aabb::EMPTY),
            );
        }
        _ => return carried(surface_bounds(surface, tol).unwrap_or(Aabb::EMPTY)),
    };
    let Some(((ua, ub), (va, vb))) = chart_window(model, face, surface_id, surface, false, tol)?
    else {
        return carried(surface_bounds(surface, tol).unwrap_or(Aabb::EMPTY));
    };
    // Both surfaces read the same way: a ring about the frame's z of
    // radius `R + r cos v` (`R` the torus's major radius, none for a
    // sphere), lifted along z by `r sin v`. Along a direction whose parts
    // on the frame's axes are `a`, `b`, `c`, with `s = hypot(a, b)`,
    // `u0 = atan2(b, a)` and `v0 = atan2(c, s)`, the height is
    // `(R + r cos v) s cos(u - u0) + r c sin v`. Its chart gradient
    // vanishes where `sin(u - u0) = 0` and then `v` turns toward or away
    // from the direction: `(u0, v0)`, `(u0, v0 + pi)`, `(u0 + pi, pi - v0)`
    // and `(u0 + pi, -v0)`. It vanishes nowhere else but where the ring's
    // radius is nothing (a spindle torus's apexes), and there the Hessian
    // `[[0, h_uv], [h_uv, h_vv]]` has `h_uv = -(r sin v) s sin(u - u0)`,
    // so off those four longitudes it is a saddle. A face's highest point
    // along the direction is on its boundary or at one of these four, so
    // every one of them inside the face is kept: those along the opposite
    // direction are the same four. On a sphere the third and fourth are
    // the first and second over again (`R = 0`), and the second leaves
    // the latitudes' range.
    //
    // Along the frame's z itself the longitude is free: the extremes are
    // the parallels `v = +-pi/2`, a pole on a sphere and a whole ring on a
    // torus. A world axis reads in the surface's own chart along the
    // matching row of the placement's linear part.
    let (x, y, z) = (frame.x().vector(), frame.y().vector(), frame.z().vector());
    let linear = placement.linear();
    let half = core::f64::consts::PI;
    let torus = matches!(surface, SurfaceGeometry::Torus(_));
    let periods = (
        surface.is_periodic_u().then_some(core::f64::consts::TAU),
        surface.is_periodic_v().then_some(core::f64::consts::TAU),
    );
    let slack = tol.parametric();
    let mut trim = Trim::Unread;
    let mut out = Aabb::EMPTY;
    let mut levels = Vec::new();
    for axis in 0..3 {
        let row = linear.row(axis)?;
        let (a, b, c) = (x.dot(row), y.dot(row), z.dot(row));
        let sideways = a.hypot(b);
        let along_axis = sideways <= f64::EPSILON * row.magnitude();
        let (u0, v0) = (b.atan2(a), c.atan2(sideways));
        let candidates: &[(f64, f64)] = if along_axis {
            &[(0.0, 0.5 * half), (0.0, -0.5 * half)]
        } else if torus {
            &[
                (u0, v0),
                (u0, v0 + half),
                (u0 + half, half - v0),
                (u0 + half, -v0),
            ]
        } else {
            &[(u0, v0), (u0 + half, -v0)]
        };
        for &(u, v) in candidates {
            // Along the axis the parallel's longitude is free: any turn
            // the window holds.
            let in_u = along_axis || copies_within(u, (ua, ub), periods.0, slack).is_some();
            if !in_u || copies_within(v, (va, vb), periods.1, slack).is_none() {
                continue;
            }
            let at = placement.apply(surface.point_at(u, v, tol)?);
            if along_axis && torus {
                // A whole parallel, square to this world axis, so at one
                // height along it. The face's points on it lie within the
                // face's reach along the other two axes, which its boundary
                // and its extremes along them bound: only the height is
                // new. Kept wherever the window reaches it: the face can
                // hold it at any longitude.
                levels.push((axis, at.to_array()[axis]));
                continue;
            }
            // A sphere's pole is one point at every longitude, kept
            // wherever the window reaches it.
            if !along_axis && trim.leaves_out(model, face, surface, Point2::new(u, v), tol)? {
                continue;
            }
            out = out.with_point(at);
        }
    }
    Ok((out, levels))
}

/// The cone `surface` lies on, itself or as the basis of a trim, which
/// shares its chart.
pub(crate) fn cone_of(surface: &SurfaceGeometry) -> Option<ogeom_math::Cone> {
    match surface {
        SurfaceGeometry::Cone(c) => Some(c.cone()),
        SurfaceGeometry::Trimmed(t) => cone_of(t.basis()),
        _ => None,
    }
}

/// Whether `face`, whose pcurves lie on `surface_id` over the chart of
/// `cone`, may hold the cone's apex away from its boundary.
///
/// Without its apex a cone is an annulus on each side of it, and a region
/// of an annulus that keeps off its hole has a boundary that turns round
/// the axis, all told, no times at all: a band's two rims turn opposite
/// ways. A cap closing over the apex is bounded by its rim alone, which
/// turns once. So the chart angle the face's edges run through, each in its
/// direction in the face and summed on each side of the apex, is near a
/// whole turn on one side wherever the face holds the apex inside it, and
/// near nothing where it does not. A face whose boundary reaches the apex
/// has it on that boundary, which bounds it either way. An edge with no
/// pcurve there, or one that cannot be read, says nothing, and the face may
/// hold the apex.
pub(crate) fn may_hold_apex(
    model: &Model,
    face: &Shape,
    surface_id: ogeom_topo::SurfaceId,
    cone: &ogeom_math::Cone,
    tol: Tolerances,
) -> OgeomResult<bool> {
    let mut turns = [0.0_f64; 2];
    for wire in model.children_of(face)? {
        for edge in model.children_of(&wire)? {
            let Some(data) = model.node(&edge).and_then(|n| n.data().as_edge()) else {
                return Ok(true);
            };
            let reversed = edge.orientation() == Orientation::Reversed;
            let (id, range) = match data.pcurve_for(surface_id, edge.location()) {
                Some(EdgeRepr::PCurve { curve, range, .. }) => (*curve, *range),
                Some(EdgeRepr::Seam {
                    forward,
                    reversed: other,
                    range,
                    ..
                }) => (if reversed { *other } else { *forward }, *range),
                _ => return Ok(true),
            };
            let Some(curve) = model.geometry().pcurve(id) else {
                return Ok(true);
            };
            let (Ok(a), Ok(b)) = (curve.point_at(range.0, tol), curve.point_at(range.1, tol))
            else {
                return Ok(true);
            };
            let run = if reversed { a.x - b.x } else { b.x - a.x };
            let side = usize::from(cone.radius_at(a.y) < 0.0);
            turns[side] += run;
        }
    }
    // A closed boundary turns a whole number of times; half a turn is far
    // wider than the rounding of the sum. A sum that is not a number says
    // nothing.
    Ok(turns
        .iter()
        .any(|t| t.is_nan() || t.abs() >= core::f64::consts::PI))
}

/// Whether a face on `surface` lies in the hull of its boundary: a plane,
/// a drum or a cone, or a trim of one, which shares its chart. A cone face
/// does only where it keeps off the apex ([`may_hold_apex`]).
fn flat_or_drum(surface: &SurfaceGeometry) -> bool {
    match surface {
        SurfaceGeometry::Plane(_) | SurfaceGeometry::Cylinder(_) | SurfaceGeometry::Cone(_) => true,
        SurfaceGeometry::Trimmed(t) => flat_or_drum(t.basis()),
        _ => false,
    }
}

/// `bound` grown along each world axis by its own amount.
fn grown(bound: Aabb, by: [f64; 3]) -> Aabb {
    let (Some(low), Some(high)) = (bound.low(), bound.high()) else {
        return bound;
    };
    let by = Vector::from_array(by);
    Aabb::of_corners(low - by, high + by)
}

/// What evaluating a point of a face rounds, along each world axis, past
/// the bound of the exact face [`bounds_within`] builds from its boundary
/// and [`patch_bulge`]'s bulges, for a face on a plane, a drum, a cone, a
/// trim of one, a sphere or a torus; nought on any other surface, whose
/// own bound holds every point it evaluates to. An extrusion's is
/// [`swept_rounding`]'s.
///
/// Along a local axis a point's coordinate is the frame origin's plus
/// terms each a frame axis's part times a radius or a parameter, rounded
/// as [`surface_bounds_over`] counts: under eight roundings of the sum of
/// the terms' magnitudes. A plane's parameters, a drum's or a cone's
/// height and its radius at a point are each no more than the point's
/// distance from the origin along the frame axis it goes with
/// ([`parameter_reach`]), over the face's reach in its own frame
/// ([`local_reach`]); a sphere's and a torus's terms are their radii. The
/// margin is [`ROUNDING`] of that sum: twice an evaluation's rounding, as
/// an exact extreme is read through an evaluated point. An axis no frame
/// axis has a part in is the origin's coordinate, exactly.
///
/// Carried into the world by `carrier` ([`placed_rounding`]).
fn face_rounding(
    surface: &SurfaceGeometry,
    carrier: &ogeom_math::Transform,
    held: &Aabb,
) -> [f64; 3] {
    let surface = match surface {
        SurfaceGeometry::Trimmed(t) if flat_or_drum(t.basis()) => t.basis(),
        other => other,
    };
    let reach = local_reach(carrier, held);
    if let SurfaceGeometry::Extrusion(e) = surface {
        return swept_rounding(e, reach)
            .map_or([0.0; 3], |local| placed_rounding(carrier, local, reach));
    }
    let parts = |frame: Frame| {
        (
            frame.origin().to_array(),
            frame.x().vector().to_array(),
            frame.y().vector().to_array(),
            frame.z().vector().to_array(),
        )
    };
    let scale: [f64; 3] = match surface {
        SurfaceGeometry::Plane(p) => {
            let (o, x, y, _) = parts(p.plane().frame());
            let (u, v) = (parameter_reach(x, o, reach), parameter_reach(y, o, reach));
            core::array::from_fn(|k| {
                if x[k] == 0.0 && y[k] == 0.0 {
                    0.0
                } else {
                    x[k].abs().mul_add(u, y[k].abs().mul_add(v, o[k].abs()))
                }
            })
        }
        SurfaceGeometry::Cylinder(c) => {
            let cylinder = c.cylinder();
            let (o, x, y, z) = parts(cylinder.frame());
            let h = parameter_reach(z, o, reach);
            core::array::from_fn(|k| {
                cylinder
                    .radius()
                    .mul_add(x[k].abs() + y[k].abs(), z[k].abs().mul_add(h, o[k].abs()))
            })
        }
        SurfaceGeometry::Cone(c) => {
            let cone = c.cone();
            let (o, x, y, z) = parts(cone.frame());
            let h = parameter_reach(z, o, reach);
            let radius = cone.radius_at(h).abs().max(cone.radius_at(-h).abs());
            core::array::from_fn(|k| {
                radius.mul_add(x[k].abs() + y[k].abs(), z[k].abs().mul_add(h, o[k].abs()))
            })
        }
        SurfaceGeometry::Sphere(s) => {
            let sphere = s.sphere();
            let (_, x, y, z) = parts(sphere.frame());
            let c = sphere.centre().to_array();
            core::array::from_fn(|k| {
                sphere
                    .radius()
                    .mul_add(x[k].abs() + y[k].abs() + z[k].abs(), c[k].abs())
            })
        }
        SurfaceGeometry::Torus(t) => {
            let torus = t.torus();
            let (_, x, y, z) = parts(torus.frame());
            let c = torus.centre().to_array();
            let (major, minor) = (torus.major_radius().abs(), torus.minor_radius().abs());
            core::array::from_fn(|k| {
                (major + minor).mul_add(
                    x[k].abs() + y[k].abs(),
                    minor.mul_add(z[k].abs(), c[k].abs()),
                )
            })
        }
        _ => return [0.0; 3],
    };
    placed_rounding(carrier, scale.map(|s| ROUNDING * s), reach)
}

/// What evaluating a point of a face on the extrusion `e` rounds, along
/// each of its own axes, past the exact face, for a face reaching `reach`
/// there; `None` where the curve is not a line, a circle, an ellipse, a
/// spline or a trim of one, or is a line along the sweep.
///
/// A point is the curve's at `u` plus the direction times `v`, its two
/// last steps rounding by two roundings of the sum of the two terms'
/// magnitudes. The curve's own point rounds as its kind does:
///
/// - a line's, `o + d u`, by two roundings of `|o| + |d u|`. A point less
///   `o` is `d u + w v`, `w` the sweep, so with `c = d . w`, `u` and `v`
///   are each at most its length over `1 - |c|` (solve the two dot
///   products), its length at most the sum of the face's reach and `|o|`
///   over the axes;
/// - a circle's or an ellipse's, the centre plus the radii times a cosine
///   and a sine, by under eight roundings of `|c| + a |x| + b |y|` along
///   an axis, each such sum `s` bounding the curve's coordinate;
/// - a spline's by [`blends_rounding`] of its control points' largest
///   coordinate `m`, which bounds the curve's coordinates;
/// - a trim's as its basis's, at its basis's parameters.
///
/// Off a line, `v` is the distance from the curve's point to the face's,
/// at most the sum of the face's reach and the curve's bound over the
/// axes. Each rounding counted is under eight roundings of its sum, and
/// [`ROUNDING`] of it holds twice that.
fn swept_rounding(e: &ogeom_geom::ExtrusionSurface, reach: [f64; 3]) -> Option<[f64; 3]> {
    let w = e.direction().vector().to_array();
    let mut curve = e.curve();
    while let Curve::Trimmed(t) = curve {
        curve = t.basis();
    }
    let ring = |c: Point, frame: Frame, (a, b): (f64, f64)| -> Vec<f64> {
        let (c, x, y) = (
            c.to_array(),
            frame.x().vector().to_array(),
            frame.y().vector().to_array(),
        );
        let s: [f64; 3] = core::array::from_fn(|k| {
            a.abs()
                .mul_add(x[k].abs(), b.abs().mul_add(y[k].abs(), c[k].abs()))
        });
        let far = (0..3).fold(0.0, |sum, j| sum + reach[j] + s[j]);
        (0..3)
            .map(|k| ROUNDING * w[k].abs().mul_add(far, s[k]))
            .collect()
    };
    let local: Vec<f64> = match curve {
        Curve::Line(l) => {
            let axis = l.axis();
            let (o, d) = (axis.location.to_array(), axis.direction.vector().to_array());
            let c = (0..3).fold(0.0, |sum, k| d[k].mul_add(w[k], sum)).abs();
            if c >= 1.0 {
                return None;
            }
            let far = (0..3).fold(0.0, |sum, j| sum + reach[j] + o[j].abs()) / (1.0 - c);
            (0..3)
                .map(|k| ROUNDING * (d[k].abs() + w[k].abs()).mul_add(far, o[k].abs()))
                .collect()
        }
        Curve::Circle(c) => {
            let circle = c.circle();
            ring(
                circle.centre(),
                circle.frame(),
                (circle.radius(), circle.radius()),
            )
        }
        Curve::Ellipse(e) => {
            let ellipse = e.ellipse();
            ring(
                ellipse.centre(),
                ellipse.frame(),
                (ellipse.major_radius(), ellipse.minor_radius()),
            )
        }
        Curve::BSpline(s) => {
            let m = s.control_points().iter().fold(0.0_f64, |m, p| {
                p.point().to_array().iter().fold(m, |m, x| m.max(x.abs()))
            });
            let own = blends_rounding(s.knots().degree(), m);
            let far = (0..3).fold(0.0, |sum, j| sum + reach[j] + m);
            (0..3)
                .map(|k| ROUNDING.mul_add(w[k].abs().mul_add(far, m), own))
                .collect()
        }
        _ => return None,
    };
    let local: [f64; 3] = local.try_into().ok()?;
    local.iter().all(|x| x.is_finite()).then_some(local)
}

/// The most a parameter running along the frame axis whose parts are
/// `axis` can be at a point of a face: the point's distance from the
/// origin `o` along it, no more than the sum of `|axis_j| (reach_j +
/// |o_j|)` over the local axes.
fn parameter_reach(axis: [f64; 3], o: [f64; 3], reach: [f64; 3]) -> f64 {
    (0..3).fold(0.0, |sum, j| {
        axis[j].abs().mul_add(reach[j] + o[j].abs(), sum)
    })
}

/// The linear part and the scale `carrier` applies a point with, as
/// [`ogeom_math::Transform::apply`] reads them per kind.
fn applied_parts(carrier: &ogeom_math::Transform) -> ([[f64; 3]; 3], f64) {
    use ogeom_math::TransformKind as K;
    let identity = ogeom_math::Matrix3::IDENTITY.rows;
    match carrier.kind() {
        K::Identity | K::Translation => (identity, 1.0),
        K::PointMirror | K::Scale => (identity, carrier.scale_factor()),
        K::Rotation | K::PlaneMirror => (carrier.linear().rows, 1.0),
        _ => (carrier.linear().rows, carrier.scale_factor()),
    }
}

/// The most each local coordinate of a point of the world box `held` can
/// be in the frame `carrier` places from. A point is `s M p + t` with `M`
/// orthonormal, so `p` is `M^T (w - t) / s`, each coordinate no more than
/// the sum of `|M_kj| (|w_k| + |t_k|)` over the world axes, over `|s|`.
fn local_reach(carrier: &ogeom_math::Transform, held: &Aabb) -> [f64; 3] {
    let (Some(low), Some(high)) = (held.low(), held.high()) else {
        return [0.0; 3];
    };
    let (low, high) = (low.to_array(), high.to_array());
    let world: [f64; 3] = core::array::from_fn(|k| low[k].abs().max(high[k].abs()));
    if carrier.kind() == ogeom_math::TransformKind::Identity {
        return world;
    }
    let (rows, scale) = applied_parts(carrier);
    let t = carrier.translation_vector().to_array();
    core::array::from_fn(|j| {
        (0..3).fold(0.0, |sum, k| {
            rows[k][j].abs().mul_add(world[k] + t[k].abs(), sum)
        }) / scale.abs()
    })
}

/// Local margins `local` carried into the world by `carrier`, about a face
/// reaching `reach` in its own frame: each world axis takes the local
/// margins times the most the linear part moves along it, plus what
/// applying the placement rounds, under three roundings of the moved
/// coordinates' and the translation's magnitudes, held twice over by
/// [`ROUNDING`] of them.
fn placed_rounding(carrier: &ogeom_math::Transform, local: [f64; 3], reach: [f64; 3]) -> [f64; 3] {
    if carrier.kind() == ogeom_math::TransformKind::Identity {
        return local;
    }
    let (rows, scale) = applied_parts(carrier);
    let t = carrier.translation_vector().to_array();
    let scale = scale.abs();
    core::array::from_fn(|k| {
        let (moved, far) = (0..3).fold((0.0, 0.0), |(moved, far), j| {
            let part = rows[k][j].abs() * scale;
            (part.mul_add(local[j], moved), part.mul_add(reach[j], far))
        });
        ROUNDING.mul_add(far + t[k].abs(), moved)
    })
}

/// The first copy `x + k period` within `[lo - slack, hi + slack]`, every
/// whole `k`, or `x` itself where there is no period; `None` where no
/// copy falls there.
fn copies_within(x: f64, (lo, hi): (f64, f64), period: Option<f64>, slack: f64) -> Option<f64> {
    let (lo, hi) = (lo - slack, hi + slack);
    let Some(period) = period else {
        return (x >= lo && x <= hi).then_some(x);
    };
    let first = ((lo - x) / period).ceil().mul_add(period, x);
    (first.is_finite() && first <= hi).then_some(first)
}

/// What [`patch_bulge`] reads of a face's trim to leave out an extreme:
/// read once, the first time an extreme asks.
enum Trim {
    Unread,
    /// The face covers its whole surface: every edge is a seam of it or
    /// a pole. Nothing is left out.
    Whole,
    /// The wires as closed chart paths ([`crate::trim_winding`]), `None`
    /// where they are not: then nothing is left out.
    Loops(Option<crate::trim_winding::ChartLoops>),
}

impl Trim {
    /// Whether the chart point `at` of `face` is proved to lie outside its
    /// trim, a whole period over, by more than the face's and its edges'
    /// tolerance read in the chart there: the wires' winding number about
    /// it, from certified hulls of their pcurves, is nothing. Read at the
    /// very parameters, never a point projected back.
    fn leaves_out(
        &mut self,
        model: &Model,
        face: &Shape,
        surface: &SurfaceGeometry,
        at: Point2,
        tol: Tolerances,
    ) -> OgeomResult<bool> {
        let Some(NodeData::Face(data)) = model.node(face).map(|n| n.data()) else {
            ogeom_bail!(Dangling, "face is not in this model");
        };
        if matches!(self, Self::Unread) {
            *self = if covers_its_surface(model, face)? {
                Self::Whole
            } else {
                Self::Loops(crate::trim_winding::ChartLoops::of(
                    model,
                    face,
                    data.surface,
                    surface,
                    tol,
                )?)
            };
        }
        let Self::Loops(Some(loops)) = self else {
            return Ok(false);
        };
        let reach = tol
            .confusion()
            .max(data.tolerance.get())
            .max(loops.edge_tolerance);
        let margin = tol.parametric()
            + crate::classify::parametric_band(surface, (at.x, at.y), reach, tol).radius();
        Ok(loops.leaves_out(model, at, margin, tol))
    }
}

/// Whether every edge of `face` is a seam of it or a pole: the face of a
/// whole sphere or a whole torus, its trim no cut at all.
fn covers_its_surface(model: &Model, face: &Shape) -> OgeomResult<bool> {
    let Some(NodeData::Face(data)) = model.node(face).map(|n| n.data()) else {
        ogeom_bail!(Dangling, "face is not in this model");
    };
    for wire in model.children_of(face)? {
        for edge in model.children_of(&wire)? {
            let Some(edge_data) = model.node(&edge).and_then(|n| n.data().as_edge()) else {
                ogeom_bail!(Dangling, "edge is not in this model");
            };
            let seam = matches!(
                edge_data.pcurve_for(data.surface, edge.location()),
                Some(EdgeRepr::Seam { .. })
            );
            if !seam && !edge_data.degenerate {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// A patch's control hull over one rectangle of its chart.
///
/// The convex-hull property is *local*, but taking the control points whose
/// support merely overlaps the rectangle is not enough: a control point
/// that shapes a small span also shapes the enormous span beside it, and
/// sits as far from the surface as that span reaches. The patch is cut down
/// to the rectangle instead (knots raised to full multiplicity at each
/// edge, which is what makes the control points either side independent),
/// and the piece that remains carries its own net, tight around the only
/// part of the surface the trim can reach.
///
/// A cut that cannot be made (an edge already at the domain's own end, or a
/// multiplicity already full) leaves the piece the other cut makes, and a
/// rectangle reaching past the domain leaves that direction whole, bounded
/// by its whole net.
fn spline_hull_over(
    spline: &ogeom_geom::BSplineSurface,
    u: (f64, f64),
    v: (f64, f64),
    tol: Tolerances,
) -> Aabb {
    let grid = spline.grid();
    // One polygon along `u` per `v` column, cut down; then the same net
    // read the other way and cut along `v`.
    let columns: Vec<Vec<ogeom_math::Weighted<Point>>> = (0..grid.v_count())
        .map(|j| (0..grid.u_count()).filter_map(|i| grid.get(i, j)).collect())
        .collect();
    let columns = cut_to(spline.u_knots(), columns, u, tol);
    let Some(width) = columns.first().map(Vec::len) else {
        return Aabb::EMPTY;
    };
    let rows: Vec<Vec<ogeom_math::Weighted<Point>>> = (0..width)
        .map(|i| columns.iter().map(|column| column[i]).collect())
        .collect();
    let rows = cut_to(spline.v_knots(), rows, v, tol);
    Aabb::of_points(
        &rows
            .iter()
            .flat_map(|row| row.iter().map(|w| w.point()))
            .collect::<Vec<_>>(),
    )
}

/// Cut every control polygon of one direction down to `[a, b]`, together.
///
/// The polygons share a knot vector, so they are cut with the same value at
/// the same multiplicity and come out the same length; a cut that refuses
/// leaves all of them as they were.
fn cut_to(
    knots: &ogeom_math::KnotVector,
    polygons: Vec<Vec<ogeom_math::Weighted<Point>>>,
    (a, b): (f64, f64),
    tol: Tolerances,
) -> Vec<Vec<ogeom_math::Weighted<Point>>> {
    // A window reaching past the domain (a closed patch's trim crossing
    // its seam, read on the far side) holds parts of the patch from both
    // ends of it: the direction is left whole. Inside the domain, a cut
    // that refuses at one end still leaves the other's piece holding the
    // window.
    let (first, last) = knots.domain();
    let slack = tol.parametric();
    if !(a >= first - slack && b <= last + slack) {
        return polygons;
    }
    let mut knots = knots.clone();
    let mut polygons = polygons;
    for (at, keep_right) in [(a, true), (b, false)] {
        let mut cut = Vec::with_capacity(polygons.len());
        let mut cut_knots = None;
        for polygon in &polygons {
            let Ok((left, right)) = ogeom_math::bspline::split(&knots, polygon, at, tol) else {
                cut.clear();
                break;
            };
            let (half_knots, points) = if keep_right { right } else { left };
            cut_knots = Some(half_knots);
            cut.push(points);
        }
        if let Some(half_knots) = cut_knots.filter(|_| cut.len() == polygons.len()) {
            knots = half_knots;
            polygons = cut;
        }
    }
    polygons
}

/// A `(u, v)` window of a surface's chart, as its two parameter ranges.
type Window = ((f64, f64), (f64, f64));

/// A window of a face's chart its trim stays inside, as `(u, v)` ranges:
/// the union of a guaranteed bound of each pcurve of its boundary, both
/// images of a seam, holding the points each evaluates to too
/// ([`chart_reach`]); `ranged`, a spline's bound is also cut to the piece
/// its edge runs over ([`chart_parts_over`]). Across a band whose rims
/// wind round a chart closing both ways, the band's own strip instead
/// ([`wound_strip`]), widened by the most any pcurve's evaluation rounds
/// across it. `None` where an edge has no pcurve on the face's surface,
/// where a bound reaches past what `f64` holds, or where wires wind round
/// the chart other than as one band's two rims.
fn chart_window(
    model: &Model,
    face: &Shape,
    surface_id: ogeom_topo::SurfaceId,
    surface: &SurfaceGeometry,
    ranged: bool,
    tol: Tolerances,
) -> OgeomResult<Option<Window>> {
    let mut window: Option<(Point2, Point2)> = None;
    let mut rounds = [0.0_f64; 2];
    let mut take = |id: ogeom_topo::PCurveId, range: (f64, f64)| -> OgeomResult<bool> {
        let Some(pcurve) = model.geometry().pcurve(id) else {
            return Ok(false);
        };
        if !(range.0.is_finite() && range.1.is_finite()) {
            return Ok(false);
        }
        let parts = chart_parts(pcurve, range, tol)?;
        rounds = [
            rounds[0].max(parts.margin[0]),
            rounds[1].max(parts.margin[1]),
        ];
        let (mut lo, mut hi) = parts.rounded();
        if ranged && let Some((l, h)) = chart_parts_over(pcurve, range, tol)? {
            // Two bounds of the same points: their overlap holds them.
            lo = Point2::new(lo.x.max(l.x), lo.y.max(l.y));
            hi = Point2::new(hi.x.min(h.x), hi.y.min(h.y));
        }
        window = Some(match window {
            None => (lo, hi),
            Some((a, b)) => (
                Point2::new(a.x.min(lo.x), a.y.min(lo.y)),
                Point2::new(b.x.max(hi.x), b.y.max(hi.y)),
            ),
        });
        Ok(true)
    };
    for wire in model.children_of(face)? {
        for edge in model.children_of(&wire)? {
            let Some(repr) = model
                .node(&edge)
                .and_then(|n| n.data().as_edge())
                .and_then(|d| d.pcurve_for(surface_id, edge.location()))
            else {
                return Ok(None);
            };
            let read = match repr {
                EdgeRepr::PCurve { curve, range, .. } => take(*curve, *range)?,
                EdgeRepr::Seam {
                    forward,
                    reversed,
                    range,
                    ..
                } => take(*forward, *range)? && take(*reversed, *range)?,
                _ => false,
            };
            if !read {
                return Ok(None);
            }
        }
    }
    let Some(window) = window.and_then(|(lo, hi)| {
        [lo.x, lo.y, hi.x, hi.y]
            .iter()
            .all(|c| c.is_finite())
            .then_some(((lo.x, hi.x), (lo.y, hi.y)))
    }) else {
        return Ok(None);
    };
    // A strip's ends are a rim's bound moved by whole periods, each one
    // rounding of its own size off.
    let widened = |(lo, hi): (f64, f64), by: f64| {
        let off = ROUNDING.mul_add(lo.abs().max(hi.abs()), by);
        (lo - off, hi + off)
    };
    Ok(match wound_strip(model, face, surface_id, surface, tol)? {
        Strip::Stated => Some(window),
        Strip::Across(0, range) => Some((widened(range, rounds[0]), window.1)),
        Strip::Across(_, range) => Some((window.0, widened(range, rounds[1]))),
        Strip::Whole => None,
    })
}

/// The analytic surface a face on an offset surface stands on: the
/// offset's spelling over its own window
/// ([`ogeom_geom::OffsetSurface::analytic`]) where it has one, and else
/// its spelling over the part of the window the face covers
/// ([`ogeom_geom::OffsetSurface::analytic_over`]). That part is read off
/// a guaranteed bound of the face's pcurves on its surface where every
/// edge has one; where there is no such bound, or it reaches both nappes
/// of a cone, an offset of a cone or of a trim of one is read off the
/// face's loops in space ([`offset_spelling_by_loops`]).
///
/// `offset` is the face's surface placed as the face is, by the transform
/// its occurrence carries: the loops are read in that placement, and the
/// chart window, read off the pcurves on the stored surface, is carried
/// onto the placed surface's chart, which a scaling rescales. `None` where
/// neither spells it.
///
/// # Errors
///
/// As the spelling and the bounds.
pub fn offset_spelling_on_face(
    model: &Model,
    face: &Shape,
    offset: &ogeom_geom::OffsetSurface,
    tol: Tolerances,
) -> OgeomResult<Option<SurfaceGeometry>> {
    if let Some(spelled) = offset.analytic(tol)? {
        return Ok(Some(spelled));
    }
    if let Some((_, v)) = face_chart_window(model, face, tol)?
        && let Some(stored) = model
            .node(face)
            .and_then(|n| n.data().as_face())
            .and_then(|f| model.geometry().surface(f.surface))
    {
        use ogeom_geom::Surface as _;
        let (from, to) = (stored.domain().1, offset.domain().1);
        let (a, b) = (
            ogeom_geom::carried(v.0, from, to),
            ogeom_geom::carried(v.1, from, to),
        );
        if let Some(spelled) = offset.analytic_over((a.min(b), a.max(b)), tol)? {
            return Ok(Some(spelled));
        }
    }
    let mut loops = Vec::new();
    for wire in explore_unique(model, face, ShapeType::Wire)? {
        loops.push(explore_unique(model, &wire, ShapeType::Edge)?);
    }
    offset_spelling_by_loops(model, &loops, offset, tol)
}

/// A window of a face's chart its trim stays inside, as its `(u, v)`
/// ranges: the union of a guaranteed bound of each pcurve of its boundary
/// on the face's surface over the stretch its edge runs over, both images
/// of a seam, and across a band whose rims wind round a chart closing both
/// ways the band's own strip. `None` where an edge has no pcurve there or
/// one that is not bounded so, or where wires wind round the chart other
/// than as one band's two rims.
///
/// # Errors
///
/// As the bounds.
pub fn face_chart_window(
    model: &Model,
    face: &Shape,
    tol: Tolerances,
) -> OgeomResult<Option<Window>> {
    let Some(surface_id) = model
        .node(face)
        .and_then(|n| n.data().as_face())
        .map(|f| f.surface)
    else {
        return Ok(None);
    };
    let Some(stored) = model.geometry().surface(surface_id) else {
        return Ok(None);
    };
    chart_window(model, face, surface_id, stored, true, tol)
}

/// The analytic surface an offset of a cone, or of a trim of one, equals
/// over the nappe a face stands on, read off the face's boundary in space;
/// the offset's spelling over its own window where it has one. For a face
/// whose edges have no pcurves yet, as while a file is read, or whose
/// pcurves' bound leaves the nappe open. `loops` holds each loop of the
/// face: its edges, or the vertex of a loop of one vertex.
///
/// On the nappe `σ` (`1` where the cone's signed radius `tan α (v - v₀)`
/// is positive, `v₀` the apex's height, `-1` past the apex) the basis's
/// unit normal is `s (cos α e - sin α z)` with `s = hand σ`, so the
/// offset's point over height `v` stands at height `v - s d sin α` and
/// signed distance `tan α (v - v₀) + s d cos α` from the axis: on the cone
/// `K_σ` of half-angle `α` about the axis whose apex stands at
/// `v₀ - s d / sin α`. The two nappes' cones have their apexes
/// `2 |d| / |sin α|` apart and meet in one circle, at the basis's apex
/// height. `σ`'s offset is the part of `K_σ` over the heights `z` with
/// `z + s d sin α` on `σ`.
///
/// An element of the boundary, an edge or a vertex, is found off `K_σ`
/// where none of its points is within its tolerance of `K_σ`, and off
/// `σ`'s offset where it is off `K_σ` or its heights all stand, by that
/// tolerance, beyond that offset's. Both are read off guaranteed bounds of
/// the whole element in the cone's frame, its heights and its distances
/// `ρ` from the axis, never off sampled points: a point within `t` of
/// `K_σ` has `|ρ cos α - |z - apex| |sin α|| <= t`, its distance from the
/// two generators in its meridian, and interval arithmetic on the
/// element's heights and distances bounds that over the whole element. A
/// segment's distances are read from its ends and its point nearest the
/// axis over its range carried into the frame, to the rounding the slack
/// holds; a circle's lie within its radius times its tilt off the axis
/// less its centre's distance from it and its radius plus that distance;
/// any other curve's are its box's. A tolerance is the element's own,
/// stretched by a scaled occurrence.
///
/// The offset tears along the basis's apex row: from the two nappes it
/// tends to two different circles there, neither of them on it. A loop of
/// a face runs on the face's chart without a break, so it lies on one
/// nappe's offset, and one element of it found off the other's offset
/// puts the whole loop on that one. A loop is placed on `σ` where an
/// element is found off the other nappe's offset and none off `K_σ`; each
/// loop must be placed on one nappe, all on the same `σ`. Then the face, a
/// region of the chart whose boundary is on `σ`'s side of the apex row, is
/// on `σ`'s side too, and stands on `K_σ`. A loop's points may reach past
/// `σ`'s offset along `K_σ`, as a loop of one vertex at the apex of `K_σ`
/// does where the offset grows away from the axis and stops on a circle of
/// radius `|d| cos α` short of that apex: the face is read on `K_σ`
/// continued there. The face's heights over the basis are its boundary's
/// moved by `s d sin α`: a cone's height has no extreme on it but the
/// apex. An offset of an offset, or of anything but a cone or its trim, is
/// `None` here unless it spells over its own window.
///
/// `offset` and the loops are read in one placement. `None` where a loop
/// is placed on neither nappe or on both, as one along the circle where the
/// two nappes' cones meet, where loops are placed on different nappes,
/// where a loop is empty, or where an edge of length has no curve in space;
/// and where the spelling refuses, as where the nappe's cone would have a
/// negative reference radius
/// ([`ogeom_geom::OffsetSurface::analytic_over`]).
///
/// # Errors
///
/// As the spelling and the bounds.
pub fn offset_spelling_by_loops(
    model: &Model,
    loops: &[Vec<Shape>],
    offset: &ogeom_geom::OffsetSurface,
    tol: Tolerances,
) -> OgeomResult<Option<SurfaceGeometry>> {
    if let Some(spelled) = offset.analytic(tol)? {
        return Ok(Some(spelled));
    }
    let cone = match offset.basis() {
        SurfaceGeometry::Cone(c) => c.cone(),
        SurfaceGeometry::Trimmed(t) => match t.basis() {
            SurfaceGeometry::Cone(c) => c.cone(),
            _ => return Ok(None),
        },
        _ => return Ok(None),
    };
    let frame = cone.frame();
    let mut reaches = Vec::with_capacity(loops.len());
    let mut loose = 0.0_f64;
    for bounds in loops {
        let mut each = Vec::with_capacity(bounds.len());
        for bound in bounds {
            let Some(reach) = bound_reach(model, bound, &frame, tol)? else {
                return Ok(None);
            };
            loose = loose.max(reach.loose);
            each.push(reach);
        }
        if each.is_empty() {
            return Ok(None);
        }
        reaches.push(each);
    }
    let hand = match frame.handedness() {
        ogeom_math::Handedness::Right => 1.0,
        ogeom_math::Handedness::Left => -1.0,
    };
    let d = offset.distance();
    let (sin, cos) = cone.half_angle().sin_cos();
    let tan = sin / cos;
    let apex = -cone.reference_radius() / tan;
    // How far a height over the basis stands into the nappe, past its apex.
    let into = |nappe: f64, v: f64| nappe * tan.signum() * (v - apex);
    // The height a point of the nappe's offset stands below its basis's.
    let shift = |nappe: f64| hand * nappe * d * sin;
    // The height of the apex of the cone the nappe's offset lies on.
    let tip = |nappe: f64| apex - hand * nappe * d / sin;
    let carried = 64.0 * f64::EPSILON * (apex.abs() + (d / sin).abs());
    // Whether no point of the element is within its tolerance of the
    // nappe's offset, and whether none is of the cone that offset lies on.
    let off = |nappe: f64, r: &Reach| {
        let slack = loose.mul_add(2.0, 64.0 * f64::EPSILON * r.size) + carried;
        let s = shift(nappe);
        let beyond = into(nappe, r.low - slack + s).max(into(nappe, r.high + slack + s)) < 0.0;
        let a = tip(nappe);
        let farthest = (r.low - a).abs().max((r.high - a).abs());
        let nearest = (r.low - a).max(a - r.high).max(0.0);
        let (sin, cos) = (sin.abs(), cos.abs());
        let least = r.near.mul_add(cos, -(farthest * sin));
        let most = r.far.mul_add(cos, -(nearest * sin));
        let off_cone = least > slack || most < -slack;
        (beyond || off_cone, off_cone)
    };
    let placed_on = |nappe: f64, each: &[Reach]| {
        each.iter().any(|r| off(-nappe, r).0) && !each.iter().any(|r| off(nappe, r).1)
    };
    let mut placed = None;
    for each in &reaches {
        let nappe = match (placed_on(1.0, each), placed_on(-1.0, each)) {
            (true, false) => 1.0,
            (false, true) => -1.0,
            _ => return Ok(None),
        };
        if placed.is_some_and(|p| p != nappe) {
            return Ok(None);
        }
        placed = Some(nappe);
    }
    let Some(nappe) = placed else {
        return Ok(None);
    };
    let (low, high) = reaches
        .iter()
        .flatten()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), r| {
            (lo.min(r.low), hi.max(r.high))
        });
    let s = shift(nappe);
    let onto = |v: f64| if into(nappe, v) < 0.0 { apex } else { v };
    // The spelling reads only the nappe off the extent, and heights all
    // short of the nappe land on the apex, which names neither: the
    // height one unit of radius into the nappe names it.
    let inside = apex + nappe / tan;
    let (a, b) = (onto(low + s), onto(high + s));
    offset.analytic_over((a.min(inside), b.max(inside)), tol)
}

/// What an element of a face's boundary, an edge or a vertex, reaches in a
/// frame: the least and greatest of its heights along `z` and of its
/// distances from the `z` axis, the largest tolerance it and its vertices
/// carry, and the largest magnitude it reaches there, which the rounding of
/// carrying it into the frame scales with.
#[derive(Clone, Copy)]
struct Reach {
    low: f64,
    high: f64,
    near: f64,
    far: f64,
    loose: f64,
    size: f64,
}

impl Reach {
    /// Nothing reached yet, rounded to the frame's own placement.
    fn of_frame(frame: &Frame) -> Self {
        Self {
            low: f64::INFINITY,
            high: f64::NEG_INFINITY,
            near: f64::INFINITY,
            far: f64::NEG_INFINITY,
            loose: 0.0,
            size: frame.origin().to_vector().magnitude(),
        }
    }

    /// Also reaching the point `at` of the frame.
    fn take(&mut self, at: Point) {
        let rho = at.x.hypot(at.y);
        self.low = self.low.min(at.z);
        self.high = self.high.max(at.z);
        self.near = self.near.min(rho);
        self.far = self.far.max(rho);
        self.size = self.size.max(at.to_vector().magnitude());
    }
}

/// The distances from the `z` axis a curve given in that axis's frame
/// reaches over `range`, where they are read closer than its box: a
/// segment's exactly, from its ends and its point nearest the axis, and a
/// circle's from its radius `R`, its normal's part `n_z` along the axis
/// and its centre's distance `c` from it. The circle's points stand off its
/// centre by vectors of length `R` whose part across the axis is at least
/// `R |n_z|` long, so they lie between `R |n_z| - c` and `R + c` from the
/// axis. A trim is read through its basis. `None` for any other curve.
fn axis_distances(
    curve: &Curve,
    range: (f64, f64),
    tol: Tolerances,
) -> OgeomResult<Option<(f64, f64)>> {
    Ok(match curve {
        Curve::Line(_) => {
            let (p, q) = (curve.point_at(range.0, tol)?, curve.point_at(range.1, tol)?);
            let (px, py, ax, ay) = (p.x, p.y, q.x - p.x, q.y - p.y);
            let length = ax.mul_add(ax, ay * ay);
            let t = if length > 0.0 {
                (-(px.mul_add(ax, py * ay)) / length).clamp(0.0, 1.0)
            } else {
                0.0
            };
            let near = ax.mul_add(t, px).hypot(ay.mul_add(t, py));
            Some((near, px.hypot(py).max(q.x.hypot(q.y))))
        }
        Curve::Circle(c) => {
            let circle = c.circle();
            let centre = circle.centre();
            let off = centre.x.hypot(centre.y);
            let tilt = circle.frame().z().vector().z.abs().min(1.0);
            let radius = circle.radius();
            Some((radius.mul_add(tilt, -off).max(0.0), radius + off))
        }
        Curve::Trimmed(t) => {
            let (a, b) = t.domain();
            let range = if t.is_reversed() {
                (a + b - range.1, a + b - range.0)
            } else {
                range
            };
            axis_distances(t.basis(), range, tol)?
        }
        _ => None,
    })
}

/// What an edge or a vertex reaches in `frame` ([`Reach`]). Each edge's
/// curve is carried into `frame` before it is bounded, a world box turned
/// into a tilted frame reaching past it, with its range carried with it
/// where the occurrence's scaling rescales its parameter: a segment by its
/// ends, rounding being monotone in the parameter, a trim through its
/// basis, any other curve by its whole guaranteed bound; its distances
/// from the axis are read as [`axis_distances`] reads them, and else off
/// that bound. Its vertices are reached too. A tolerance is stretched by
/// the occurrence's scale where that is above one. `None` where the shape
/// is neither, or an edge of length has no curve in space.
fn bound_reach(
    model: &Model,
    bound: &Shape,
    frame: &Frame,
    tol: Tolerances,
) -> OgeomResult<Option<Reach>> {
    fn reach(curve: &Curve, range: (f64, f64), tol: Tolerances) -> OgeomResult<Aabb> {
        Ok(match curve {
            Curve::Line(_) => {
                Aabb::of_corners(curve.point_at(range.0, tol)?, curve.point_at(range.1, tol)?)
            }
            Curve::Trimmed(t) => {
                let (a, b) = t.domain();
                let range = if t.is_reversed() {
                    (a + b - range.1, a + b - range.0)
                } else {
                    range
                };
                reach(t.basis(), range, tol)?
            }
            _ => curve_bounds(curve, tol)?,
        })
    }
    // A tolerance is a length in the shape's own space, which a scaled
    // occurrence stretches.
    let stretched =
        |t: f64, placement: &ogeom_math::Transform| t * placement.scale_factor().abs().max(1.0);
    let mut out = Reach::of_frame(frame);
    let take_vertex = |out: &mut Reach, vertex: &Shape| -> OgeomResult<bool> {
        let Some(v) = model.node(vertex).and_then(|n| n.data().as_vertex()) else {
            return Ok(false);
        };
        let placement = vertex.transform(model.datums())?;
        out.take(frame.to_local(placement.apply(v.point)));
        out.loose = out.loose.max(stretched(v.tolerance.get(), &placement));
        Ok(true)
    };
    if model
        .node(bound)
        .is_some_and(|n| n.data().as_vertex().is_some())
    {
        return Ok(take_vertex(&mut out, bound)?.then_some(out));
    }
    let Some(data) = model.node(bound).and_then(|n| n.data().as_edge()) else {
        return Ok(None);
    };
    let into = ogeom_math::Transform::to_frame(frame);
    let placement = bound.transform(model.datums())?;
    out.loose = stretched(data.tolerance.get(), &placement);
    let mut drawn = false;
    for repr in &data.representations {
        if let EdgeRepr::Curve3d {
            curve,
            range,
            location,
        } = repr
            && let Some(geometry) = model.geometry().curve(*curve)
        {
            let at = into * placement * location.composed(model.datums())?;
            let carried = ogeom_geom::Transformable::transformed(geometry, &at, tol)?;
            // A scaling rescales a curve's parameter where it is a length.
            let (from, to) = (geometry.domain(), carried.domain());
            let range = (
                ogeom_geom::carried(range.0, from, to),
                ogeom_geom::carried(range.1, from, to),
            );
            let held = reach(&carried, range, tol)?;
            let (Some(lo), Some(hi)) = (held.low(), held.high()) else {
                return Ok(None);
            };
            let (near, far) = match axis_distances(&carried, range, tol)? {
                Some(distances) => distances,
                None => {
                    let across = |lo: f64, hi: f64| {
                        if lo > 0.0 {
                            lo
                        } else if hi < 0.0 {
                            -hi
                        } else {
                            0.0
                        }
                    };
                    (
                        across(lo.x, hi.x).hypot(across(lo.y, hi.y)),
                        lo.x.abs().max(hi.x.abs()).hypot(lo.y.abs().max(hi.y.abs())),
                    )
                }
            };
            out.low = out.low.min(lo.z);
            out.high = out.high.max(hi.z);
            out.near = out.near.min(near);
            out.far = out.far.max(far);
            out.size = out
                .size
                .max(lo.to_vector().magnitude())
                .max(hi.to_vector().magnitude());
            drawn = true;
        }
    }
    if !drawn && !data.degenerate {
        return Ok(None);
    }
    for vertex in model.children_of(bound)? {
        if !take_vertex(&mut out, &vertex)? {
            return Ok(None);
        }
    }
    Ok((out.low.is_finite() && out.high.is_finite()).then_some(out))
}

/// The least and greatest heights along `frame`'s `z` that `edges` and
/// their vertices reach, and the slack about them: twice the largest of
/// `loose` and their tolerances, and the rounding of carrying them into
/// `frame`. Each edge's curve is carried into `frame` before it is
/// bounded: a segment by its ends, a trim through its basis, any other
/// curve by its whole guaranteed bound. `None` where there is no edge, or
/// an edge of length has no curve in space.
///
/// # Errors
///
/// As the bounds.
pub fn axial_heights(
    model: &Model,
    edges: &[Shape],
    frame: &Frame,
    loose: f64,
    tol: Tolerances,
) -> OgeomResult<Option<(f64, f64, f64)>> {
    if edges.is_empty() {
        return Ok(None);
    }
    let mut all = Reach::of_frame(frame);
    all.loose = loose;
    for edge in edges {
        if model.node(edge).and_then(|n| n.data().as_edge()).is_none() {
            return Ok(None);
        }
        let Some(r) = bound_reach(model, edge, frame, tol)? else {
            return Ok(None);
        };
        all.low = all.low.min(r.low);
        all.high = all.high.max(r.high);
        all.loose = all.loose.max(r.loose);
        all.size = all.size.max(r.size);
    }
    if !(all.low.is_finite() && all.high.is_finite()) {
        return Ok(None);
    }
    Ok(Some((
        all.low,
        all.high,
        all.loose.mul_add(2.0, 64.0 * f64::EPSILON * all.size),
    )))
}

/// How the wires of a face bound it across the direction they wind round,
/// on a chart that closes both ways.
enum Strip {
    /// No wire winds, the chart does not close both ways, or a wire's walk
    /// cannot be read: the pcurves' own bound holds the face.
    Stated,
    /// The face's strip across its two rims, along chart direction `0`
    /// (`u`) or `1` (`v`).
    Across(usize, (f64, f64)),
    /// Wires wind round the chart, but not as one band's two rims.
    Whole,
}

/// The strip a band's two rims bound across them, where they wind round a
/// chart that closes across them too.
///
/// There the pcurves' bound can be the wrong strip: a rim stated a period
/// over, or a band that is the complement of the strip its rims' pcurves
/// span, lies outside it. A rim winding along `u` has the face on its left
/// in the chart (`+v`) or, the face reversed, its right; so one rim is the
/// floor the band stands on and the other its ceiling. The ceiling stands
/// over the floor everywhere and under the floor's next copy, so its true
/// extent across lies in `(floor low, floor high + period)`: every copy of
/// its bound meeting that is a candidate, and the strip runs from the
/// floor's low to the highest candidate's high.
fn wound_strip(
    model: &Model,
    face: &Shape,
    surface_id: ogeom_topo::SurfaceId,
    surface: &SurfaceGeometry,
    tol: Tolerances,
) -> OgeomResult<Strip> {
    let (Some(pu), Some(pv)) = ogeom_mesh::chart_periods(surface, tol) else {
        return Ok(Strip::Stated);
    };
    let periods = [pu, pv];
    let flip = if face.orientation() == Orientation::Reversed {
        -1.0
    } else {
        1.0
    };
    // (direction wound along, floor (+1) or ceiling (-1), extent across)
    let mut rims: Vec<(usize, f64, (f64, f64))> = Vec::new();
    for wire in model.children_of(face)? {
        let Some((moved, lo, hi)) = walked(model, &wire, surface_id, periods, tol)? else {
            return Ok(Strip::Stated);
        };
        let turns = [moved.x / pu, moved.y / pv];
        let whole = turns.map(f64::round);
        // A wire closes within a small part of a period, or it is not a
        // walk this reads.
        if (0..2).any(|k| {
            let off = (turns[k] - whole[k]).abs();
            off.is_nan() || off > 0.25
        }) {
            return Ok(Strip::Stated);
        }
        match (whole[0] != 0.0, whole[1] != 0.0) {
            (false, false) => {}
            (true, false) if whole[0].abs() == 1.0 => {
                rims.push((0, whole[0] * flip, (lo.y, hi.y)));
            }
            // Travel along `+v` has `-u` on its left.
            (false, true) if whole[1].abs() == 1.0 => {
                rims.push((1, -whole[1] * flip, (lo.x, hi.x)));
            }
            _ => return Ok(Strip::Whole),
        }
    }
    let [(along, a, first), (other, b, second)] = rims[..] else {
        return Ok(if rims.is_empty() {
            Strip::Stated
        } else {
            Strip::Whole
        });
    };
    if along != other || a == b {
        return Ok(Strip::Whole);
    }
    let ((fl, fh), (cl, ch)) = if a > 0.0 {
        (first, second)
    } else {
        (second, first)
    };
    let period = periods[1 - along];
    // Copies `n` of the ceiling's bound meeting `(fl, fh + period)`.
    let highest = ((fh + period - cl) / period).ceil() - 1.0;
    let lowest = ((fl - ch) / period).floor() + 1.0;
    if !(highest.is_finite() && lowest <= highest) {
        return Ok(Strip::Whole);
    }
    Ok(Strip::Across(1 - along, (fl, highest.mul_add(period, ch))))
}

/// A wire's walk through its pcurves on `surface_id`, each one moved by the
/// whole periods that continue the walk from the one before: how far the
/// walk ends from where it starts, and a guaranteed bound of it. `None`
/// where an edge has no pcurve there or one that is not bounded so.
fn walked(
    model: &Model,
    wire: &Shape,
    surface_id: ogeom_topo::SurfaceId,
    periods: [f64; 2],
    tol: Tolerances,
) -> OgeomResult<Option<(ogeom_math::Vector2, Point2, Point2)>> {
    use ogeom_geom::Curve2d as _;
    use ogeom_math::Vector2;
    let whole = |d: Vector2| {
        Vector2::new(
            (d.x / periods[0]).round() * periods[0],
            (d.y / periods[1]).round() * periods[1],
        )
    };
    let mut ends: Option<(Point2, Point2)> = None;
    let (mut lo, mut hi) = (
        Point2::new(f64::INFINITY, f64::INFINITY),
        Point2::new(f64::NEG_INFINITY, f64::NEG_INFINITY),
    );
    for edge in model.ordered_children_of(wire)? {
        let Some(repr) = model
            .node(&edge)
            .and_then(|n| n.data().as_edge())
            .and_then(|d| d.pcurve_for(surface_id, edge.location()))
        else {
            return Ok(None);
        };
        let (sides, range) = match repr {
            EdgeRepr::PCurve { curve, range, .. } => ([Some(*curve), None], *range),
            EdgeRepr::Seam {
                forward,
                reversed,
                range,
                ..
            } => ([Some(*forward), Some(*reversed)], *range),
            _ => return Ok(None),
        };
        let (from, to) = if edge.orientation() == Orientation::Reversed {
            (range.1, range.0)
        } else {
            range
        };
        // A seam's side is the one whose start lies nearest the walk's end.
        let mut best: Option<(f64, &ogeom_geom::PlanarCurve, Vector2, Point2, Point2)> = None;
        for id in sides.into_iter().flatten() {
            let Some(curve) = model.geometry().pcurve(id) else {
                return Ok(None);
            };
            let (a, b) = (curve.point_at(from, tol)?, curve.point_at(to, tol)?);
            let shift = ends.map_or(Vector2::new(0.0, 0.0), |(_, end)| whole(end - a));
            let gap = ends.map_or(0.0, |(_, end)| (end - (a + shift)).magnitude());
            if best.is_none_or(|(g, ..)| gap < g) {
                best = Some((gap, curve, shift, a + shift, b + shift));
            }
        }
        let Some((_, curve, shift, a, b)) = best else {
            return Ok(None);
        };
        let Some((l, h)) = planar_bounds(curve, range, tol)? else {
            return Ok(None);
        };
        lo = Point2::new(lo.x.min(l.x + shift.x), lo.y.min(l.y + shift.y));
        hi = Point2::new(hi.x.max(h.x + shift.x), hi.y.max(h.y + shift.y));
        ends = Some((ends.map_or(a, |(start, _)| start), b));
    }
    Ok(ends.map(|(start, end)| (end - start, lo, hi)))
}

/// A guaranteed bound, as its low and high corners, of `curve` over
/// `range` of its own parameter: a segment by its ends, a conic by its
/// centre and its largest radius, a spline by its control points, a
/// trigonometric trace by its ends and its swing, a trim by its basis
/// over the range read there, an offset by its basis widened by its
/// distance. `None` for a hyperbola.
fn planar_bounds(
    curve: &ogeom_geom::PlanarCurve,
    range: (f64, f64),
    tol: Tolerances,
) -> OgeomResult<Option<(Point2, Point2)>> {
    use ogeom_geom::{Curve2d as _, PlanarCurve};
    let ends = || -> OgeomResult<(Point2, Point2)> {
        let (a, b) = (curve.point_at(range.0, tol)?, curve.point_at(range.1, tol)?);
        Ok((
            Point2::new(a.x.min(b.x), a.y.min(b.y)),
            Point2::new(a.x.max(b.x), a.y.max(b.y)),
        ))
    };
    let around = |centre: Point2, reach: f64| {
        (
            Point2::new(centre.x - reach, centre.y - reach),
            Point2::new(centre.x + reach, centre.y + reach),
        )
    };
    Ok(match curve {
        PlanarCurve::Line(_) => Some(ends()?),
        PlanarCurve::Circle(c) => Some(around(c.circle().centre(), c.circle().radius())),
        PlanarCurve::Ellipse(e) => {
            let ellipse = e.ellipse();
            let reach = ellipse.major_radius().max(ellipse.minor_radius());
            Some(around(ellipse.centre(), reach))
        }
        PlanarCurve::Hyperbola(_) => None,
        PlanarCurve::BSpline(b) => {
            let mut lo = Point2::new(f64::INFINITY, f64::INFINITY);
            let mut hi = Point2::new(f64::NEG_INFINITY, f64::NEG_INFINITY);
            for w in b.control_points() {
                let p = w.point();
                lo = Point2::new(lo.x.min(p.x), lo.y.min(p.y));
                hi = Point2::new(hi.x.max(p.x), hi.y.max(p.y));
            }
            Some((lo, hi))
        }
        // `c + d t + a cos t + b sin t`: its straight part runs between
        // where it stands at the ends, each within the swing `|a| + |b|`
        // of the curve there, and the curve stands within that swing of it.
        PlanarCurve::Trig(t) => {
            let (lo, hi) = ends()?;
            let swing =
                |k: fn(ogeom_math::Vector2) -> f64| 2.0 * (k(t.cosine()).abs() + k(t.sine()).abs());
            let (sx, sy) = (swing(|v| v.x), swing(|v| v.y));
            Some((
                Point2::new(lo.x - sx, lo.y - sy),
                Point2::new(hi.x + sx, hi.y + sy),
            ))
        }
        // A trim runs on its basis's parameter, mirrored across its own
        // domain where it runs backwards.
        PlanarCurve::Trimmed(t) => {
            let (a, b) = curve.domain();
            let on_basis = if t.is_reversed() {
                (a + b - range.1, a + b - range.0)
            } else {
                range
            };
            planar_bounds(t.basis(), on_basis, tol)?
        }
        // An offset runs on its basis's own parameter.
        PlanarCurve::Offset(o) => match o.basis() {
            // A line's offset is a line: its own ends.
            PlanarCurve::Line(_) => Some(ends()?),
            basis => planar_bounds(basis, range, tol)?.map(|(lo, hi)| {
                let d = o.distance().abs();
                (
                    Point2::new(lo.x - d, lo.y - d),
                    Point2::new(hi.x + d, hi.y + d),
                )
            }),
        },
    })
}

/// A bound, as [`chart_reach`]'s, of a chart curve over `range` that cuts
/// a spline to the piece the range covers: the piece's control hull,
/// widened by what the cut and the evaluation round, as a space curve's
/// ([`spline_reach`]) in the plane the chart lies in. A trim reads its
/// basis over the range carried through it, and an offset its basis's
/// bound grown by the distance and the rounding of the move, as
/// [`chart_parts`] reads them. `None` for a curve holding no spline, which
/// [`chart_reach`] bounds as closely.
///
/// # Errors
///
/// As [`chart_parts`].
fn chart_parts_over(
    curve: &PlanarCurve,
    range: (f64, f64),
    tol: Tolerances,
) -> OgeomResult<Option<(Point2, Point2)>> {
    use ogeom_geom::Curve2d as _;
    let (lo, hi) = ordered(range.0, range.1);
    if !lo.is_finite() || !hi.is_finite() {
        ogeom_bail!(Domain, "chart curve range [{lo}, {hi}] is not finite");
    }
    let (a, b) = curve.domain();
    let (lo, hi) = if curve.is_periodic() {
        (lo, hi)
    } else {
        (lo.clamp(a, b), hi.clamp(a, b))
    };
    Ok(match curve {
        PlanarCurve::BSpline(s) => {
            let lifted = s
                .control_points()
                .iter()
                .map(|w| ogeom_math::Weighted {
                    scaled: Point::new(w.scaled.x, w.scaled.y, 0.0),
                    weight: w.weight,
                })
                .collect();
            let lifted = ogeom_geom::BSplineCurve::rational(s.knots().clone(), lifted)?;
            let held = spline_reach(&lifted, (lo, hi), tol);
            held.low()
                .zip(held.high())
                .map(|(l, h)| (Point2::new(l.x, l.y), Point2::new(h.x, h.y)))
        }
        PlanarCurve::Trimmed(t) => {
            let on_basis = if t.is_reversed() {
                (a + b - hi, a + b - lo)
            } else {
                (lo, hi)
            };
            chart_parts_over(t.basis(), on_basis, tol)?
        }
        PlanarCurve::Offset(o) => chart_parts_over(o.basis(), (lo, hi), tol)?.map(|(l, h)| {
            let d = o.distance().abs();
            let reach = [l.x, l.y, h.x, h.y]
                .iter()
                .fold(0.0_f64, |m, x| m.max(x.abs()));
            let grow = ROUNDING.mul_add(d + reach, d);
            (
                Point2::new(l.x - grow, l.y - grow),
                Point2::new(h.x + grow, h.y + grow),
            )
        }),
        _ => None,
    })
}

/// A bound for a shape built only from its vertices.
///
/// Tighter than [`shape_bounds`] for a solid whose faces sit on unbounded
/// surfaces, and *not* a guarantee: a curved edge bulges past its own
/// endpoints. Use it for a quick estimate, never for a rejection test.
///
/// # Errors
///
/// As [`shape_bounds`].
pub fn vertex_bounds(model: &Model, shape: &Shape, tol: Tolerances) -> OgeomResult<Aabb> {
    let mut out = Aabb::EMPTY;
    for vertex in explore_unique(model, shape, ShapeType::Vertex)? {
        let Some(node) = model.node(&vertex) else {
            ogeom_bail!(Dangling, "vertex is not in this model");
        };
        if let Some(data) = node.data().as_vertex() {
            let placed = vertex.transform(model.datums())?.apply(data.point);
            out = out.with_point(placed);
        }
    }
    Ok(out.expanded(tol.confusion()))
}

/// A box that has been turned to fit what it bounds.
///
/// An axis-aligned box around a long thin rod lying diagonally is mostly empty;
/// this one is not. The cost is that testing a point against it is a transform
/// and then a comparison, rather than six comparisons, so [`Aabb`] stays the
/// default and this is for when the emptiness matters, which is broad-phase
/// rejection and anything that quotes a shape's real extent.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Obb {
    /// The centre, and the axes the half-extents are measured along.
    pub frame: Frame,
    /// Half the size along the frame's `x`, `y` and `z`.
    pub half_extent: Vector,
}

impl Obb {
    /// The eight corners, in the same order [`Aabb::corners`] uses.
    #[must_use]
    pub fn corners(&self) -> Vec<Point> {
        let (x, y, z) = (
            self.frame.x().vector() * self.half_extent.x,
            self.frame.y().vector() * self.half_extent.y,
            self.frame.z().vector() * self.half_extent.z,
        );
        let mut out = Vec::with_capacity(8);
        for k in [-1.0_f64, 1.0] {
            for j in [-1.0_f64, 1.0] {
                for i in [-1.0_f64, 1.0] {
                    out.push(self.frame.origin() + x * i + y * j + z * k);
                }
            }
        }
        out
    }

    /// The volume it encloses.
    #[must_use]
    pub fn volume(&self) -> f64 {
        8.0 * self.half_extent.x * self.half_extent.y * self.half_extent.z
    }

    /// Whether a point is inside, measured in the box's own frame.
    #[must_use]
    pub fn contains(&self, p: Point) -> bool {
        let local = self.frame.to_local(p);
        local.x.abs() <= self.half_extent.x
            && local.y.abs() <= self.half_extent.y
            && local.z.abs() <= self.half_extent.z
    }

    /// The axis-aligned box that contains this one.
    #[must_use]
    pub fn to_aabb(&self) -> Aabb {
        Aabb::of_points(&self.corners())
    }
}

/// An oriented bound for a shape, from the spread of its geometry.
///
/// The axes come from the covariance of sampled points (the directions the
/// shape is most and least spread along), and the extents are then measured
/// along those axes, so the box is tight even though the fit is not exact.
///
/// **Not a guarantee, unlike [`shape_bounds`].** It is built from samples, so a
/// curved face can bulge a little past it. Widen it before using it to reject
/// anything.
///
/// # Errors
///
/// [`OgeomError::Dangling`](ogeom_core::OgeomError::Dangling) if a handle fails to
/// resolve; [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if the
/// shape has no geometry to bound.
pub fn oriented_bounds(
    model: &Model,
    shape: &Shape,
    deflection: ogeom_mesh::Deflection,
    tol: Tolerances,
) -> OgeomResult<Obb> {
    let mut points = Vec::new();
    // The tessellation, where there is one to build: it follows the shape's
    // real extent, where the vertices alone would miss the bulge of a cylinder.
    if let Ok(mesh) = ogeom_mesh::triangulate(model, shape, deflection, tol) {
        points.extend(mesh.positions.iter().copied());
    }
    for vertex in explore_unique(model, shape, ShapeType::Vertex)? {
        if let Some(data) = model.node(&vertex).and_then(|n| n.data().as_vertex()) {
            points.push(vertex.transform(model.datums())?.apply(data.point));
        }
    }
    if points.is_empty() {
        ogeom_bail!(Construction, "the shape has no geometry to bound");
    }

    let frame = spread_frame(&points, tol);
    let mut low = Vector::new(f64::MAX, f64::MAX, f64::MAX);
    let mut high = Vector::new(f64::MIN, f64::MIN, f64::MIN);
    for p in &points {
        let local = frame.to_local(*p);
        low = Vector::new(low.x.min(local.x), low.y.min(local.y), low.z.min(local.z));
        high = Vector::new(
            high.x.max(local.x),
            high.y.max(local.y),
            high.z.max(local.z),
        );
    }
    // The covariance frame is centred on the mean, which is not the middle of
    // the extent: a shape with more detail at one end pulls it. Recentring is
    // what makes the half-extents symmetric and the box actually tight.
    let middle = (low + high) * 0.5;
    let centre = frame.to_world(Point::ORIGIN + middle);
    Ok(Obb {
        frame: frame.with_origin(centre),
        half_extent: (high - low) * 0.5,
    })
}

/// The direction a face presents, in space: a unit vector, under any
/// placement.
///
/// Sampled at the mean of its boundary in parameter space, which for a planar
/// profile is exact everywhere and for a curved one is representative: a
/// profile whose normal turns past perpendicular to the sweep somewhere across
/// its own extent sweeps into a solid that passes through itself, and one
/// sample is enough to decide which side the material lands on in every case
/// this can build. A face with no boundary at all covers its whole surface, so
/// the middle of the domain is the point to ask about.
pub fn face_normal(model: &Model, face: &Shape, tol: Tolerances) -> OgeomResult<(Point, Vector)> {
    let Some(node) = model.node(face) else {
        ogeom_bail!(Dangling, "face is not in this model");
    };
    let Some(data) = node.data().as_face() else {
        ogeom_bail!(Construction, "face node holds no face data");
    };
    let Some(surface) = model.geometry().surface(data.surface) else {
        ogeom_bail!(Dangling, "face refers to a surface not in this model");
    };

    let mut sum = (0.0, 0.0);
    let mut count = 0_u32;
    // The outer wire is the first, and it alone bounds the region; a hole would
    // only pull the sample towards a point the face does not cover.
    for edge in match model.children_of(face)?.first() {
        Some(outer) => model.children_of(outer)?,
        None => Vec::new(),
    } {
        let Some(edge_data) = model.node(&edge).and_then(|n| n.data().as_edge()) else {
            continue;
        };
        let (id, range) = match edge_data.pcurve_for(data.surface, edge.location()) {
            Some(EdgeRepr::PCurve { curve, range, .. }) => (*curve, *range),
            Some(EdgeRepr::Seam { forward, range, .. }) => (*forward, *range),
            _ => continue,
        };
        let Some(pcurve) = model.geometry().pcurve(id) else {
            ogeom_bail!(Dangling, "pcurve is not in this model");
        };
        for at in [range.0, f64::midpoint(range.0, range.1), range.1] {
            let p = pcurve.point_at(at, tol)?;
            sum = (sum.0 + p.x, sum.1 + p.y);
            count += 1;
        }
    }

    let ((ua, ub), (va, vb)) = surface.domain();
    // A face with no trims on its surface is read at its outer wire's own
    // middle, found on the surface; the middle of an unbounded plane's
    // chart is its origin, which may be anywhere relative to the face.
    let wire_middle = if count == 0 {
        let mut points: Vec<Point> = Vec::new();
        if let Some(outer) = model.children_of(face)?.first() {
            for edge in model.children_of(outer)? {
                let Some(edge_data) = model.node(&edge).and_then(|n| n.data().as_edge()) else {
                    continue;
                };
                let Some(EdgeRepr::Curve3d { curve, range, .. }) = edge_data.curve3d() else {
                    continue;
                };
                let Some(geometry) = model.geometry().curve(*curve) else {
                    continue;
                };
                for k in 0..4 {
                    let t = range.0 + (range.1 - range.0) * f64::from(k) / 4.0;
                    points.push(geometry.point_at(t, tol)?);
                }
            }
        }
        if points.is_empty() {
            None
        } else {
            #[allow(clippy::cast_precision_loss)]
            let n = points.len() as f64;
            let sum = points
                .iter()
                .fold(Vector::new(0.0, 0.0, 0.0), |acc, p| acc + p.to_vector());
            let centre = Point::from_vector(sum / n);
            project_on_surface(surface, centre, 16, tol)
                .ok()
                .map(|found| found.parameters)
        }
    } else {
        None
    };
    let (u, v) = if let Some(uv) = wire_middle {
        uv
    } else if count == 0 {
        (f64::midpoint(ua, ub), f64::midpoint(va, vb))
    } else {
        let n = f64::from(count);
        (sum.0 / n, sum.1 / n)
    };
    let normal = surface.normal_at(u, v, tol)?;
    let point = surface.point_at(u, v, tol)?;

    let placement = face.transform(model.datums())?;
    // A placement scales vectors by its factor; the direction is the
    // placed normal over that, and is left as placed where it scales by one.
    let size = placement.scale_factor().abs();
    let placed = placement.apply_vector(normal.vector());
    let placed = if size == 1.0 { placed } else { placed / size };
    Ok((
        placement.apply(point),
        if face.orientation() == Orientation::Reversed {
            -placed
        } else {
            placed
        },
    ))
}

/// A deflection expressed as a fraction of a shape's own size.
///
/// "A thousandth of the part" survives the part being modelled in metres rather
/// than millimetres, and being scaled after it was drawn; an absolute chord
/// does not. [`Deflection::relative`](ogeom_mesh::Deflection::relative) does the
/// arithmetic once a size is known; this is what finds the size, which is the
/// part a caller should not have to get right.
///
/// The measure is the bounding box's *diagonal*, not its longest side: a thin
/// plate and a cube of the same longest side are not equally demanding, and the
/// diagonal is the one that notices.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if `fraction` is
/// not finite and positive, or the shape has nothing a deflection would
/// describe.
pub fn relative_deflection(
    model: &Model,
    shape: &Shape,
    fraction: f64,
    tol: Tolerances,
) -> OgeomResult<ogeom_mesh::Deflection> {
    // A deflection says how closely a polyline should follow a curve, or a
    // triangle a surface. A shape with neither has nothing for it to be about,
    // and it is not enough to look at the size, because a lone vertex *does*
    // have a bound: its own tolerance. A fraction of that is a chord of about
    // 1e-10, which is not a small answer, it is a meaningless one.
    if explore_unique(model, shape, ShapeType::Edge)?.is_empty()
        && explore_unique(model, shape, ShapeType::Face)?.is_empty()
    {
        ogeom_bail!(
            Construction,
            "the shape has no edges or faces, so there is nothing a deflection \
             would describe"
        );
    }
    let diagonal = shape_bounds(model, shape, tol)?.diagonal();
    if !diagonal.is_finite() || diagonal <= tol.confusion() {
        ogeom_bail!(
            Construction,
            "the shape has no extent for a deflection to be a fraction of"
        );
    }
    ogeom_mesh::Deflection::relative(diagonal, fraction)
}

/// A frame whose axes are the directions a point set is most spread along.
///
/// The eigenvectors of the covariance, largest spread first. Falls back to the
/// world frame when the points are too few or too degenerate to say: a fit
/// that cannot decide should return something usable rather than fail, since
/// the caller then measures extents along whatever axes it gets and still
/// bounds the shape.
fn spread_frame(points: &[Point], tol: Tolerances) -> Frame {
    let Some((centroid, axes)) = covariance_axes(points) else {
        return Frame::WORLD.with_origin(points.first().copied().unwrap_or(Point::ORIGIN));
    };
    // `Frame::new` takes the primary direction as `z` and a *reference* for
    // `x`, so the most-spread axis goes in the second slot: the frame's `x` is
    // the direction the shape is longest along, which is what a caller reading
    // `half_extent.x` will expect, and its `z` is the flattest.
    let [most, _, least] = axes;
    Frame::new(centroid, least, most, tol)
        .or_else(|_| Frame::new(centroid, least, Direction::X, tol))
        .or_else(|_| Frame::new(centroid, least, Direction::Y, tol))
        .unwrap_or_else(|_| Frame::WORLD.with_origin(centroid))
}

/// The plane that best fits a point set: its centroid, and the normal to it.
///
/// The eigenvector of the covariance with the *smallest* eigenvalue: the
/// direction the points vary along least. `None` when there is nothing to fit.
///
/// Fitting says nothing about whether the points are actually planar. Every set
/// of three or more points has a best-fit plane, including a set that is
/// nowhere near one, so a caller has to measure the residual and decide.
pub(crate) fn least_squares_plane(points: &[Point], tol: Tolerances) -> Option<(Point, Direction)> {
    let (centroid, axes) = covariance_axes(points)?;
    let _ = tol;
    Some((centroid, axes[2]))
}

/// The centroid of a point set and its covariance eigenvectors, most spread
/// first.
fn covariance_axes(points: &[Point]) -> Option<(Point, [Direction; 3])> {
    if points.len() < 3 {
        return None;
    }
    #[allow(clippy::cast_precision_loss)]
    let n = points.len() as f64;
    let mut sum = Vector::ZERO;
    for p in points {
        sum += p.to_vector();
    }
    let centroid = Point::ORIGIN + sum * (1.0 / n);

    let mut c = nalgebra::Matrix3::<f64>::zeros();
    for p in points {
        let d = *p - centroid;
        let v = nalgebra::Vector3::new(d.x, d.y, d.z);
        c += v * v.transpose();
    }
    c /= n;

    // Symmetric by construction, so the eigenvalues are real and the
    // eigenvectors orthogonal.
    let eigen = nalgebra::SymmetricEigen::new(c);
    let mut order: Vec<usize> = (0..3).collect();
    order.sort_by(|a, b| {
        eigen.eigenvalues[*b]
            .partial_cmp(&eigen.eigenvalues[*a])
            .unwrap_or(core::cmp::Ordering::Equal)
    });

    let mut axes = Vec::with_capacity(3);
    for i in order {
        let column = eigen.eigenvectors.column(i);
        axes.push(
            Direction::from_coords(column[0], column[1], column[2], Tolerances::millimetres())
                .ok()?,
        );
    }
    Some((centroid, [axes[0], axes[1], axes[2]]))
}

/// Where a point projects onto a curve, and how far away it is.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Projection {
    /// The parameter of the nearest point found.
    pub parameter: f64,
    /// The nearest point.
    pub point: Point,
    /// The distance to it.
    pub distance: f64,
}

/// The nearest point on a curve to `target`.
///
/// Samples the domain to bracket the minimum, then refines. The sampling is not
/// decoration: the distance function along a curve is generally multi-modal
/// (a point inside a circle is equidistant from every part of it, and a point
/// near a spline's inflection has two competing minima), so starting a local
/// method from one guess finds whichever basin it happens to land in. The
/// sample count sets how fine a feature can be resolved, and is stated rather
/// than hidden.
///
/// # Errors
///
/// [`OgeomError::Domain`](ogeom_core::OgeomError::Domain) if the curve cannot be
/// evaluated over its own domain.
pub fn project_on_curve(
    curve: &Curve,
    target: Point,
    samples: usize,
    tol: Tolerances,
) -> OgeomResult<Projection> {
    let (a, b) = curve.domain();
    let steps = samples.max(8);

    let distance_at = |u: f64| -> f64 {
        curve
            .point_at(u, tol)
            .map_or(f64::INFINITY, |p| p.square_distance(target))
    };

    // A line's parameter is a length, so the refinement stops at a length
    // in the model's unit; other parameters are angles or knot units.
    let step = if matches!(curve, Curve::Line(_)) {
        tol.parametric_length()
    } else {
        tol.parametric()
    };

    // Coarse scan, then every local minimum of it refined, not only the
    // best sample's bracket: the nearest sample and the nearest point need
    // not share a bracket. A short stretch of a long fitted curve, seen
    // from its own middle, puts the three samples nearest to it (the
    // stretch's two ends and the curve's far end, if the curve closes) at
    // the same distance to within rounding, and the one that wins by a
    // hair may bracket nothing. The samples are cheap; the brackets that
    // dip are few.
    #[allow(clippy::cast_precision_loss)]
    let at = |i: usize| a + (b - a) * (i as f64 / steps as f64);
    let scanned: Vec<f64> = (0..=steps).map(|i| distance_at(at(i))).collect();
    let mut best = (a, scanned[0]);
    for i in 0..=steps {
        let dips = (i == 0 || scanned[i] <= scanned[i - 1])
            && (i == steps || scanned[i] <= scanned[i + 1]);
        if !dips {
            continue;
        }
        let (lo, hi) = (at(i.saturating_sub(1)), at((i + 1).min(steps)));
        let mut candidate = (at(i), scanned[i]);
        if hi > lo {
            let refined = solve::minimize(
                distance_at,
                lo,
                hi,
                solve::Criteria {
                    residual: 0.0,
                    step,
                    max_iterations: 100,
                },
            )?;
            // The refinement may land marginally worse than the sample if
            // the bracket was already at the boundary; keep whichever is
            // actually nearer rather than trusting the method.
            let d = distance_at(refined.value);
            if d <= candidate.1 {
                candidate = (refined.value, d);
            }
        }
        if candidate.1 < best.1 {
            best = candidate;
        }
    }
    let parameter = best.0;

    let point = curve.point_at(parameter, tol)?;
    Ok(Projection {
        parameter,
        point,
        distance: point.distance(target),
    })
}

pub use ogeom_geom::project::{
    SurfaceProjection, SurfaceSeeds, project_on_surface, project_on_surface_from,
};

/// The nearest point on a planar curve to a point in the same parameter space.
///
/// # Errors
///
/// As [`project_on_curve`].
pub fn project_on_planar_curve(
    curve: &PlanarCurve,
    target: Point2,
    samples: usize,
    tol: Tolerances,
) -> OgeomResult<(f64, Point2, f64)> {
    use ogeom_geom::Curve2d;

    let (a, b) = curve.domain();
    let steps = samples.max(8);
    let distance_at = |u: f64| -> f64 {
        curve
            .point_at(u, tol)
            .map_or(f64::INFINITY, |p| p.square_distance(target))
    };

    let mut best = (a, distance_at(a));
    for i in 1..=steps {
        #[allow(clippy::cast_precision_loss)]
        let u = a + (b - a) * (i as f64 / steps as f64);
        let d = distance_at(u);
        if d < best.1 {
            best = (u, d);
        }
    }

    #[allow(clippy::cast_precision_loss)]
    let width = (b - a) / steps as f64;
    let (lo, hi) = ((best.0 - width).max(a), (best.0 + width).min(b));
    let parameter = if hi > lo {
        let refined = solve::minimize(
            distance_at,
            lo,
            hi,
            solve::Criteria {
                residual: 0.0,
                step: tol.parametric(),
                max_iterations: 100,
            },
        )?;
        if distance_at(refined.value) <= best.1 {
            refined.value
        } else {
            best.0
        }
    } else {
        best.0
    };

    let point = curve.point_at(parameter, tol)?;
    Ok((parameter, point, point.distance(target)))
}

/// A surface's parameterization window widened until it holds every one of
/// `points`.
///
/// A surface's extent is a *window*, not a trim. Anything built on the surface
/// (a face, a pcurve, a projection) has to evaluate inside it, and a window
/// clamped tight around whatever was measured last will refuse the boundary of
/// the very region it was measured from. That failure is unhelpfully quiet: it
/// arrives as a domain error from an evaluation deep inside triangulation,
/// having overshot by a part in ten million.
///
/// Widening is therefore a step to take *before* building on a surface whose
/// window came from samples, and it changes nothing about the geometry: the
/// carrier is untouched and only the window moves. The margin is proportional
/// to the span measured, plus a floor in confusion tolerances, so widening is
/// not itself a tolerance question.
///
/// Only the *bounded* directions can be widened, and only they need to be: a
/// periodic direction already covers its whole turn. A surface with no bounded
/// direction (a sphere, a torus) comes back as it went in, and so does one
/// given no points.
///
/// # Errors
///
/// [`OgeomError::Domain`](ogeom_core::OgeomError::Domain) if a point is not
/// finite or cannot be projected onto a B-spline patch, or the widened window
/// is not a valid range.
pub fn widened_to_hold(
    surface: &SurfaceGeometry,
    points: &[Point],
    tol: Tolerances,
) -> OgeomResult<SurfaceGeometry> {
    use ogeom_geom::SurfaceGeometry as S;
    use ogeom_geom::{ConeSurface, CylinderSurface, PlaneSurface};
    if points.is_empty() {
        return Ok(surface.clone());
    }
    // Where each point stands on the unbounded carrier. Projecting onto the
    // surface would clamp to the very window being widened, so a point past
    // it would read as standing on its edge.
    let carrier = |p: Point| -> OgeomResult<(f64, f64)> {
        Ok(match surface {
            S::Plane(plane) => ogeom_math::elementary::plane_parameters(&plane.plane(), p),
            S::Cylinder(c) => (0.0, c.cylinder().frame().to_local(p).z),
            S::Cone(c) => carrier_height_on_cone(&c.cone(), p, tol)?,
            _ => (0.0, 0.0),
        })
    };
    let (mut u0, mut u1) = (f64::INFINITY, f64::NEG_INFINITY);
    let (mut v0, mut v1) = (f64::INFINITY, f64::NEG_INFINITY);
    for p in points {
        let (u, v) = carrier(*p)?;
        u0 = u0.min(u);
        u1 = u1.max(u);
        v0 = v0.min(v);
        v1 = v1.max(v);
    }
    if !u0.is_finite() || !u1.is_finite() || !v0.is_finite() || !v1.is_finite() {
        ogeom_core::ogeom_bail!(Domain, "a point to hold is not finite");
    }
    // A margin proportional to what was measured, so widening is not itself
    // a tolerance question.
    let margin = |lo: f64, hi: f64| (hi - lo).mul_add(0.05, tol.confusion() * 1e3);
    let ((du0, du1), (dv0, dv1)) = surface.domain();
    Ok(match surface {
        S::Plane(p) => {
            let (mu, mv) = (margin(u0, u1), margin(v0, v1));
            PlaneSurface::over(
                p.plane(),
                (du0.min(u0 - mu), du1.max(u1 + mu)),
                (dv0.min(v0 - mv), dv1.max(v1 + mv)),
            )?
            .into()
        }
        S::Cylinder(c) => {
            let m = margin(v0, v1);
            CylinderSurface::new(c.cylinder(), (dv0.min(v0 - m), dv1.max(v1 + m)))?.into()
        }
        S::Cone(c) => {
            let m = margin(v0, v1);
            ConeSurface::new(c.cone(), (dv0.min(v0 - m), dv1.max(v1 + m)))?.into()
        }
        // A patch has no carrier past its net: it is *continued*, side by
        // side, by as far as a point stands off the side its projection
        // clamped to, and a margin over that.
        S::BSpline(patch) => {
            let mut need = [0.0_f64; 4]; // u low, u high, v low, v high
            let slack = tol.parametric().max(1e-9);
            for p in points {
                let projected = project_on_surface(surface, *p, 16, tol)?;
                if projected.distance <= tol.confusion() {
                    continue;
                }
                let (u, v) = projected.parameters;
                let sides = [
                    u <= du0 + slack,
                    u >= du1 - slack,
                    v <= dv0 + slack,
                    v >= dv1 - slack,
                ];
                for (side, at) in sides.into_iter().enumerate() {
                    if at {
                        need[side] = need[side].max(projected.distance);
                    }
                }
            }
            let mut longer = patch.clone();
            for (side, distance) in need.into_iter().enumerate() {
                if distance <= 0.0 {
                    continue;
                }
                let (along_u, at_end) = (side < 2, side % 2 == 1);
                let length = distance.mul_add(1.5, tol.confusion() * 1e3);
                longer = longer.extended(along_u, at_end, length, 2, tol)?;
            }
            S::BSpline(longer)
        }
        other => other.clone(),
    })
}

/// `(0, v)` for the foot of `p` on a cone's unbounded carrier; the angle
/// is not needed, since only the height is widened. A point on the axis
/// has its foot at the same height on every side.
fn carrier_height_on_cone(
    cone: &ogeom_math::Cone,
    p: Point,
    tol: Tolerances,
) -> OgeomResult<(f64, f64)> {
    let local = cone.frame().to_local(p);
    if local.x.hypot(local.y) > tol.confusion() {
        let (_, v) = ogeom_math::elementary::cone_parameters(cone, p, tol)?;
        return Ok((0.0, v));
    }
    let slope = cone.half_angle().tan();
    let foot = slope.mul_add(-cone.reference_radius(), local.z) / slope.mul_add(slope, 1.0);
    // Past the apex the near nappe is the far one: the foot is the apex.
    let apex = -cone.reference_radius() / slope;
    let on_own_side = slope.mul_add(foot, cone.reference_radius()) >= 0.0;
    Ok((0.0, if on_own_side { foot } else { apex }))
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use crate::make_box;
    use approx::assert_relative_eq;
    use ogeom_geom::{
        BSplineCurve, CircleCurve, CylinderSurface, LineCurve, PlaneSurface, Reversible as _,
        SphereSurface, TorusSurface, TrimmedCurve,
    };
    use ogeom_math::{Circle, Cylinder, Direction, Frame, KnotVector, Plane, Sphere, Torus};

    const T: Tolerances = Tolerances::millimetres();

    #[test]
    fn a_guessed_foot_lands_where_the_grid_lands() {
        // The warm start is only sound where the guess is already in the right
        // basin, which is the case it exists for: walking along a curve, each
        // sample near the last. Held to the grid's own answer along such a
        // walk, over a curved surface where the two could disagree.
        let sphere = SurfaceGeometry::Sphere(SphereSurface::new(
            Sphere::new(Frame::WORLD, 5.0, T).unwrap(),
        ));
        let mut guess = (0.4, 0.1);
        for i in 0..40 {
            let t = f64::from(i) * 0.04;
            // A path across the chart, lifted onto the sphere and nudged off
            // it, so the projection has real work to do.
            let (u, v) = (0.4 + t, 0.1 + t * 0.5);
            let on = sphere.point_at(u, v, T).unwrap();
            let target = on + (on - Point::ORIGIN) * 0.01;

            let gridded = project_on_surface(&sphere, target, 24, T).unwrap();
            let guessed = project_on_surface_from(&sphere, target, guess, T).unwrap();

            assert!(
                guessed.distance <= gridded.distance + T.confusion(),
                "step {i}: the guessed foot is farther than the gridded one"
            );
            assert!(
                guessed.point.distance(gridded.point) < 1e-6,
                "step {i}: the two feet are different points"
            );
            guess = guessed.parameters;
        }
    }

    #[test]
    fn a_guess_in_the_wrong_basin_reports_its_distance_honestly() {
        // The other half of the contract: a bad guess is not silently wrong,
        // it comes back with a distance the caller can reject on, which is
        // exactly what the exchange readers do before keeping it.
        let cylinder = SurfaceGeometry::Cylinder(
            CylinderSurface::new(Cylinder::new(Frame::WORLD, 2.0, T).unwrap(), (-5.0, 5.0))
                .unwrap(),
        );
        let target = Point::new(2.0, 0.0, 1.0);
        let opposite =
            project_on_surface_from(&cylinder, target, (core::f64::consts::PI, 1.0), T).unwrap();
        assert!(
            opposite.distance > 1.0 || opposite.point.distance(target) < 1e-6,
            "a guess on the far side either finds the point or says how far it is"
        );
    }

    /// A curve sampled densely: the ground truth a bound must contain.
    fn dense_points(curve: &Curve, n: usize) -> Vec<Point> {
        let (a, b) = curve.domain();
        (0..=n)
            .map(|i| {
                #[allow(clippy::cast_precision_loss)]
                let u = a + (b - a) * (i as f64 / n as f64);
                curve.point_at(u, T).unwrap()
            })
            .collect()
    }

    #[test]
    fn a_line_bounds_exactly_to_its_endpoints() {
        let curve: Curve = LineCurve::segment(Point::ORIGIN, Point::new(3.0, 4.0, 0.0), T)
            .unwrap()
            .into();
        let b = curve_bounds(&curve, T).unwrap();
        assert_eq!(b.low(), Some(Point::ORIGIN));
        assert_eq!(b.high(), Some(Point::new(3.0, 4.0, 0.0)));
    }

    #[test]
    fn every_curves_bound_contains_the_curve() {
        // The one property that matters. Checked against dense sampling, which
        // is fine as a *test* oracle even though it is not sound as an
        // implementation.
        let spline_control = vec![
            Point::new(0.0, 0.0, 0.0),
            Point::new(1.0, 5.0, 0.0),
            Point::new(3.0, -4.0, 2.0),
            Point::new(5.0, 2.0, -1.0),
            Point::new(6.0, 0.0, 0.0),
        ];
        let tilted = Frame::new(
            Point::new(1.0, -2.0, 3.0),
            Direction::from_coords(1.0, 2.0, 3.0, T).unwrap(),
            Direction::X,
            T,
        )
        .unwrap();

        let curves: Vec<Curve> = vec![
            LineCurve::segment(Point::ORIGIN, Point::new(3.0, 4.0, 0.0), T)
                .unwrap()
                .into(),
            CircleCurve::new(Circle::new(tilted, 2.0, T).unwrap()).into(),
            ogeom_geom::EllipseCurve::new(ogeom_math::Ellipse::new(tilted, 5.0, 3.0, T).unwrap())
                .into(),
            ogeom_geom::HyperbolaCurve::new(
                ogeom_math::Hyperbola::new(tilted, 3.0, 4.0, T).unwrap(),
                1.5,
            )
            .unwrap()
            .into(),
            ogeom_geom::ParabolaCurve::new(ogeom_math::Parabola::new(tilted, 2.0, T).unwrap(), 4.0)
                .unwrap()
                .into(),
            BSplineCurve::new(
                KnotVector::clamped_uniform(3, spline_control.len()).unwrap(),
                spline_control,
                T,
            )
            .unwrap()
            .into(),
        ];

        for curve in curves {
            let bound = curve_bounds(&curve, T).unwrap().with_tolerance(T);
            for p in dense_points(&curve, 400) {
                assert!(
                    bound.contains(p),
                    "{:?} escaped its bound at {p:?}: {bound}",
                    curve.kind()
                );
            }
        }
    }

    #[test]
    fn an_arc_on_a_tilted_frame_stays_inside_its_bound() {
        // A frame turned against the world axes reaches its extremes along
        // them between its own quarter angles. Arcs of every start and
        // length, against dense samples of the arc itself.
        let tilted = Frame::new(
            Point::new(1.0, -2.0, 3.0),
            Direction::from_coords(1.0, 2.0, 3.0, T).unwrap(),
            Direction::X,
            T,
        )
        .unwrap();
        let level = Frame::new(
            Point::ORIGIN,
            -Direction::Z,
            Direction::from_coords(-1.0, 1.0, 0.0, T).unwrap(),
            T,
        )
        .unwrap();
        let mut curves: Vec<Curve> = Vec::new();
        for frame in [tilted, level] {
            curves.push(CircleCurve::new(Circle::new(frame, 10.0, T).unwrap()).into());
            curves.push(
                ogeom_geom::EllipseCurve::new(
                    ogeom_math::Ellipse::new(frame, 5.0, 3.0, T).unwrap(),
                )
                .into(),
            );
        }
        let turn = core::f64::consts::TAU;
        for curve in &curves {
            for start in 0..16 {
                for length in 1..8 {
                    let lo = turn * (f64::from(start) / 8.0 - 1.0);
                    let hi = lo + turn * f64::from(length) / 8.0;
                    let bound = curve_bounds_over(curve, (lo, hi), T)
                        .unwrap()
                        .with_tolerance(T);
                    for i in 0..=200 {
                        let t = lo + (hi - lo) * f64::from(i) / 200.0;
                        let p = curve.point_at(t, T).unwrap();
                        assert!(
                            bound.contains(p),
                            "{:?} over ({lo}, {hi}) escaped its bound at {p:?}: {bound}",
                            curve.kind()
                        );
                    }
                }
            }
        }
    }

    /// A stretch of a hyperbola's branch or a parabola, on a tilted frame
    /// and on the world's: every stretch, across the vertex and off it,
    /// stays inside its bound, and one along which both world coordinates
    /// only grow is bounded by its own ends. The whole curve's bound
    /// stood for every stretch, reaching from the vertex to the domain's
    /// ends whatever stretch an edge used.
    #[test]
    fn a_stretch_of_a_hyperbola_or_parabola_is_bounded_by_itself() {
        let tilted = Frame::new(
            Point::new(1.0, -2.0, 3.0),
            Direction::from_coords(1.0, 2.0, 3.0, T).unwrap(),
            Direction::X,
            T,
        )
        .unwrap();
        let curves = |frame: Frame| -> Vec<Curve> {
            vec![
                ogeom_geom::HyperbolaCurve::new(
                    ogeom_math::Hyperbola::new(frame, 3.0, 4.0, T).unwrap(),
                    2.0,
                )
                .unwrap()
                .into(),
                ogeom_geom::ParabolaCurve::new(
                    ogeom_math::Parabola::new(frame, 2.0, T).unwrap(),
                    4.0,
                )
                .unwrap()
                .into(),
            ]
        };
        for curve in curves(tilted).iter().chain(&curves(Frame::WORLD)) {
            // Fractions of the half domain, which is symmetric about the
            // vertex.
            let (_, end) = curve.domain();
            for (lo, hi) in [
                (0.1, 0.4),
                (-0.3, 0.2),
                (-0.9, -0.85),
                (-1.0, 1.0),
                (0.6, 0.6),
            ] {
                let (lo, hi) = (lo * end, hi * end);
                let bound = curve_bounds_over(curve, (lo, hi), T)
                    .unwrap()
                    .with_tolerance(T);
                for i in 0..=200 {
                    let t = lo + (hi - lo) * f64::from(i) / 200.0;
                    let p = curve.point_at(t, T).unwrap();
                    assert!(
                        bound.contains(p),
                        "{:?} over ({lo}, {hi}) escaped its bound at {p:?}: {bound}",
                        curve.kind()
                    );
                }
            }
        }
        // On the world's frame both coordinates grow along the stretch past
        // the vertex, so its ends are its extremes.
        for curve in curves(Frame::WORLD) {
            let (_, end) = curve.domain();
            let (lo, hi) = (0.1 * end, 0.4 * end);
            let ends = Aabb::of_corners(
                curve.point_at(lo, T).unwrap(),
                curve.point_at(hi, T).unwrap(),
            );
            let bound = curve_bounds_over(&curve, (lo, hi), T).unwrap();
            let (Some(p), Some(q), Some(r), Some(s)) =
                (bound.low(), bound.high(), ends.low(), ends.high())
            else {
                panic!("{:?}: an empty bound", curve.kind());
            };
            assert!(
                p.distance(r) < 1e-12 && q.distance(s) < 1e-12,
                "{:?}: {bound} against its ends' {ends}",
                curve.kind()
            );
        }
    }

    #[test]
    fn a_splines_bound_is_its_control_hull_and_that_is_a_guarantee() {
        // Sampling would miss the bulge between samples; the convex hull
        // property does not, because the curve provably never leaves the hull.
        let control = vec![
            Point::new(0.0, 0.0, 0.0),
            Point::new(1.0, 10.0, 0.0),
            Point::new(2.0, 10.0, 0.0),
            Point::new(3.0, 0.0, 0.0),
        ];
        let curve: Curve = BSplineCurve::new(
            KnotVector::clamped_uniform(3, control.len()).unwrap(),
            control,
            T,
        )
        .unwrap()
        .into();

        let bound = curve_bounds(&curve, T).unwrap();
        // The hull's box, and no more than rounding past it.
        assert_tight(bound, Point::ORIGIN, Point::new(3.0, 10.0, 0.0), 1e-12);
        for p in dense_points(&curve, 200) {
            assert!(bound.contains(p));
        }
        // And the curve really does stay well inside; the bound is loose, in
        // the safe direction.
        let peak = dense_points(&curve, 200)
            .iter()
            .fold(0.0_f64, |m, p| m.max(p.y));
        assert!(peak < 10.0, "the curve should not reach its control points");
    }

    #[test]
    fn a_trimmed_curve_reports_the_bound_of_the_whole() {
        // Loose but never wrong; `curve_bounds_over` bounds the piece.
        let circle: Curve = CircleCurve::new(Circle::new(Frame::WORLD, 2.0, T).unwrap()).into();
        let quarter: Curve = TrimmedCurve::new(circle.clone(), 0.0, 1.5, T)
            .unwrap()
            .into();

        let whole = curve_bounds(&circle, T).unwrap();
        let part = curve_bounds(&quarter, T).unwrap();
        assert_eq!(part, whole);
        for p in dense_points(&quarter, 200) {
            assert!(part.contains(p));
        }
    }

    /// `bound` holds the box from `low` to `high` and reaches past it by
    /// no more than `slack` on any side.
    fn assert_tight(bound: Aabb, low: Point, high: Point, slack: f64) {
        let (Some(p), Some(q)) = (bound.low(), bound.high()) else {
            panic!("an empty bound");
        };
        for k in 0..3 {
            let (p, q) = (p.to_array()[k], q.to_array()[k]);
            let (lo, hi) = (low.to_array()[k], high.to_array()[k]);
            assert!(
                p <= lo && p >= lo - slack && q >= hi && q <= hi + slack,
                "axis {k}: [{p}, {q}] against [{lo}, {hi}]"
            );
        }
    }

    /// The line from the origin to `(100, 0, 0)`, parameterized by length.
    fn hundred_along_x() -> Curve {
        LineCurve::segment(Point::ORIGIN, Point::new(100.0, 0.0, 0.0), T)
            .unwrap()
            .into()
    }

    /// A reversed trim of a line evaluates its basis at `100 - u`, so its
    /// first tenth lies on the line's last.
    #[test]
    fn a_reversed_trim_of_a_line_is_bounded_where_its_points_are() {
        let reversed =
            Curve::from(TrimmedCurve::new(hundred_along_x(), 0.0, 100.0, T).unwrap()).reversed();
        let bound = curve_bounds_over(&reversed, (0.0, 10.0), T).unwrap();
        assert_tight(
            bound,
            Point::new(90.0, 0.0, 0.0),
            Point::new(100.0, 0.0, 0.0),
            1e-9,
        );
    }

    /// A reversed trim of the circle about `(50, 0, 0)` of radius 40 over
    /// its upper half evaluates the circle at `pi - u`: its first eighth of
    /// a turn runs from angle `3 pi / 4` to `pi`, where `x = 50 + 40 cos`
    /// and `y = 40 sin` both only fall.
    #[test]
    fn a_reversed_trim_of_an_arc_is_bounded_where_its_points_are() {
        use core::f64::consts::{FRAC_PI_4, PI};
        let circle: Curve = CircleCurve::new(
            Circle::new(
                Frame::WORLD.with_origin(Point::new(50.0, 0.0, 0.0)),
                40.0,
                T,
            )
            .unwrap(),
        )
        .into();
        let reversed = Curve::from(TrimmedCurve::new(circle, 0.0, PI, T).unwrap()).reversed();
        let bound = curve_bounds_over(&reversed, (0.0, FRAC_PI_4), T).unwrap();
        let diagonal = 20.0 * 2.0_f64.sqrt();
        assert_tight(
            bound,
            Point::new(10.0, 0.0, 0.0),
            Point::new(50.0 - diagonal, diagonal, 0.0),
            1e-9,
        );
    }

    /// The parabola `x = -5000 + t^2 / 4`, `y = t` over `[-10, 100]` has
    /// its vertex at `t = 0`, and neither its ends nor its domain's middle
    /// is there. A stretch that starts at the vertex, too short for its
    /// end tangents to turn apart, holds it too.
    #[test]
    fn a_parabolas_vertex_is_inside_its_bound() {
        let apex = Point::new(-5000.0, 0.0, 0.0);
        let curve: Curve = ogeom_geom::ParabolaCurve::over(
            ogeom_math::Parabola::new(Frame::WORLD.with_origin(apex), 1.0, T).unwrap(),
            -10.0,
            100.0,
        )
        .unwrap()
        .into();
        assert_tight(
            curve_bounds(&curve, T).unwrap(),
            Point::new(-5000.0, -10.0, 0.0),
            Point::new(-2500.0, 100.0, 0.0),
            1e-9,
        );
        assert_tight(
            curve_bounds_over(&curve, (0.0, 1e-13), T).unwrap(),
            apex,
            Point::new(-5000.0, 1e-13, 0.0),
            1e-9,
        );
    }

    /// The branch `x = 3 cosh t`, `y = 4 sinh t` over `[-1, 2]` has its
    /// vertex `(3, 0)` at `t = 0`, nearer one end than the other.
    #[test]
    fn a_hyperbolas_vertex_is_inside_its_bound() {
        let curve: Curve = ogeom_geom::HyperbolaCurve::over(
            ogeom_math::Hyperbola::new(Frame::WORLD, 3.0, 4.0, T).unwrap(),
            -1.0,
            2.0,
        )
        .unwrap()
        .into();
        assert_tight(
            curve_bounds(&curve, T).unwrap(),
            Point::new(3.0, -4.0 * 1.0_f64.sinh(), 0.0),
            Point::new(3.0 * 2.0_f64.cosh(), 4.0 * 2.0_f64.sinh(), 0.0),
            1e-9,
        );
        assert_tight(
            curve_bounds_over(&curve, (-1e-13, 1e-13), T).unwrap(),
            Point::new(3.0, -4e-13, 0.0),
            Point::new(3.0, 4e-13, 0.0),
            1e-9,
        );
    }

    /// A branch over a domain far past where `cosh` overflows has infinite
    /// far ends: its bound reaches to infinity along every axis it grows
    /// along, holds every point that is finite, and is never `NaN`, and nor
    /// is the bound of a surface turned from it.
    #[test]
    fn a_branch_past_what_f64_holds_is_bounded_without_nan() {
        let tilted = Frame::new(
            Point::new(1.0, -2.0, 3.0),
            Direction::from_coords(1.0, 2.0, 3.0, T).unwrap(),
            Direction::X,
            T,
        )
        .unwrap();
        let curve: Curve = ogeom_geom::HyperbolaCurve::new(
            ogeom_math::Hyperbola::new(tilted, 3.0, 4.0, T).unwrap(),
            1e6,
        )
        .unwrap()
        .into();
        let bound = curve_bounds(&curve, T).unwrap();
        let (Some(low), Some(high)) = (bound.low(), bound.high()) else {
            panic!("an empty bound");
        };
        assert!(
            low.to_array()
                .into_iter()
                .chain(high.to_array())
                .all(|x| !x.is_nan()),
            "{bound}"
        );
        for i in -50..=50 {
            let p = curve.point_at(f64::from(i) / 10.0, T).unwrap();
            assert!(bound.contains(p), "{p:?} escaped {bound}");
        }
        let axis = ogeom_math::Axis::new(Point::ORIGIN, Direction::Z);
        let turned = SurfaceGeometry::Revolution(Box::new(
            ogeom_geom::RevolutionSurface::new(curve, axis, core::f64::consts::TAU).unwrap(),
        ));
        let swept = surface_bounds(&turned, T).unwrap();
        let (Some(low), Some(high)) = (swept.low(), swept.high()) else {
            panic!("an empty bound");
        };
        assert!(
            low.to_array()
                .into_iter()
                .chain(high.to_array())
                .all(|x| !x.is_nan()),
            "{swept}"
        );
    }

    /// A reversed trim of a reversed trim: the inner over `[10, 90]` takes
    /// the line at `100 - s`, the outer over `[20, 60]` takes the inner at
    /// `s = 80 - u`, so the outer's `u` lands at `x = 20 + u`.
    #[test]
    fn a_nested_reversed_trim_is_bounded_where_its_points_are() {
        let inner =
            Curve::from(TrimmedCurve::new(hundred_along_x(), 10.0, 90.0, T).unwrap()).reversed();
        let outer = Curve::from(TrimmedCurve::new(inner, 20.0, 60.0, T).unwrap()).reversed();
        let bound = curve_bounds_over(&outer, (20.0, 30.0), T).unwrap();
        assert_tight(
            bound,
            Point::new(40.0, 0.0, 0.0),
            Point::new(50.0, 0.0, 0.0),
            1e-9,
        );
    }

    /// An offset by 5 of the reversed trim of the line along `x`, square
    /// to `z`: the trim runs along `-x`, so the offset stands at `y = 5`,
    /// its points `(100 - u, 5, 0)`. The bound is the basis's grown by 5.
    #[test]
    fn an_offset_of_a_reversed_trim_is_bounded_where_its_points_are() {
        let reversed =
            Curve::from(TrimmedCurve::new(hundred_along_x(), 0.0, 100.0, T).unwrap()).reversed();
        let offset = Curve::Offset(Box::new(
            ogeom_geom::OffsetCurve::new(reversed, 5.0, Direction::Z).unwrap(),
        ));
        let bound = curve_bounds_over(&offset, (0.0, 10.0), T).unwrap();
        assert_tight(
            bound,
            Point::new(85.0, -5.0, -5.0),
            Point::new(105.0, 5.0, 5.0),
            1e-9,
        );
        for i in 0..=10 {
            let u = f64::from(i);
            assert!(bound.contains(Point::new(100.0 - u, 5.0, 0.0)), "u = {u}");
        }
    }

    /// The cubic `x = t`, `y = t^3` over `[0, 1]`, asked for `[1/4, 3/4]`:
    /// both coordinates only grow, and so do the control points of its
    /// piece there, so the piece's hull is the box of its ends exactly,
    /// where the whole curve's hull reaches from 0 to 1.
    #[test]
    fn a_stretch_of_a_spline_is_bounded_by_its_own_piece() {
        let control = vec![
            Point::new(0.0, 0.0, 0.0),
            Point::new(1.0 / 3.0, 0.0, 0.0),
            Point::new(2.0 / 3.0, 0.0, 0.0),
            Point::new(1.0, 1.0, 0.0),
        ];
        let curve: Curve = BSplineCurve::new(
            KnotVector::clamped_uniform(3, control.len()).unwrap(),
            control,
            T,
        )
        .unwrap()
        .into();
        let bound = curve_bounds_over(&curve, (0.25, 0.75), T).unwrap();
        assert_tight(
            bound,
            Point::new(0.25, 1.0 / 64.0, 0.0),
            Point::new(0.75, 27.0 / 64.0, 0.0),
            1e-12,
        );
    }

    /// A helix from `x = 1e7` whose rise along `-x` brings it back to the
    /// origin: its points there round by an ulp of `1e7`, far more than any
    /// coordinate of the box.
    #[test]
    fn a_helix_brought_back_to_the_origin_is_inside_its_bound() {
        let frame = Frame::new(
            Point::new(1e7, 0.0, 0.0),
            Direction::from_coords(-1.0, 0.0, 0.0, T).unwrap(),
            Direction::Y,
            T,
        )
        .unwrap();
        let range = (32919.50739866017, 32919.50839866017);
        let curve: Curve =
            ogeom_geom::HelixCurve::over(frame, 1.0, 1908.6510715635168, range.0, range.1)
                .unwrap()
                .into();
        let start = curve.point_at(range.0, T).unwrap();
        let whole = curve_bounds(&curve, T).unwrap();
        let over = curve_bounds_over(&curve, range, T).unwrap();
        assert!(whole.contains(start), "{start:?} escaped {whole}");
        assert!(over.contains(start), "{start:?} escaped {over}");
    }

    /// A spline whose control points all have `x = 1e7` evaluates a hair off
    /// that plane: blending equal numbers need not give them back.
    #[test]
    fn a_splines_rounded_points_are_inside_its_whole_hull() {
        let control: Vec<_> = (0..6)
            .map(|i| Point::new(1e7, f64::from(i), f64::from(i * i)))
            .collect();
        let curve: Curve = BSplineCurve::new(
            KnotVector::clamped_uniform(3, control.len()).unwrap(),
            control,
            T,
        )
        .unwrap()
        .into();
        let whole = curve_bounds(&curve, T).unwrap();
        let over = curve_bounds_over(&curve, curve.domain(), T).unwrap();
        let mut rounded_off = false;
        for i in 0..=3000 {
            let p = curve.point_at(f64::from(i) / 3000.0, T).unwrap();
            rounded_off |= p.x != 1e7;
            assert!(whole.contains(p), "{p:?} escaped {whole}");
            assert!(over.contains(p), "{p:?} escaped {over}");
        }
        assert!(rounded_off, "no point rounded off the plane");
    }

    /// A straight rational segment weighted 1000 to 1, cut near its light
    /// end: the cut blends other knots' parts than the evaluation, and an
    /// ulp of a part there moves the point by a thousand.
    #[test]
    fn a_heavily_weighted_splines_piece_holds_its_own_end() {
        let control = vec![
            ogeom_math::Weighted {
                scaled: Point::new(
                    161.930_091_311_162_33,
                    -860.902_183_079_644_4,
                    259.298_881_861_752_1,
                ),
                weight: 1000.0,
            },
            ogeom_math::Weighted {
                scaled: Point::new(
                    -984.714_278_927_767_6,
                    698.626_920_864_681_8,
                    -395.267_554_342_839_6,
                ),
                weight: 1.0,
            },
        ];
        let knots = KnotVector::new(vec![0.0, 0.0, 3.7, 3.7], 1).unwrap();
        let curve: Curve = BSplineCurve::rational(knots, control).unwrap().into();
        let range = (3.199_075, 3.699_075);
        let bound = curve_bounds_over(&curve, range, T).unwrap();
        for u in [range.0, 3.45, range.1] {
            let p = curve.point_at(u, T).unwrap();
            assert!(bound.contains(p), "{p:?} at {u} escaped {bound}");
        }
        // The stretch, not the whole segment.
        let whole = curve_bounds(&curve, T).unwrap();
        assert!(bound.size().x < 0.9 * whole.size().x, "{bound} of {whole}");
    }

    #[test]
    fn every_surfaces_bound_contains_the_surface() {
        let tilted = Frame::new(
            Point::new(1.0, -2.0, 3.0),
            Direction::from_coords(1.0, 2.0, 3.0, T).unwrap(),
            Direction::X,
            T,
        )
        .unwrap();
        let surfaces: Vec<SurfaceGeometry> = vec![
            PlaneSurface::over(Plane::new(tilted), (-5.0, 5.0), (-3.0, 3.0))
                .unwrap()
                .into(),
            CylinderSurface::new(Cylinder::new(tilted, 2.0, T).unwrap(), (-4.0, 4.0))
                .unwrap()
                .into(),
            ogeom_geom::ConeSurface::new(
                ogeom_math::Cone::new(tilted, 3.0, 0.6, T).unwrap(),
                (-1.0, 5.0),
            )
            .unwrap()
            .into(),
            SphereSurface::new(Sphere::new(tilted, 4.0, T).unwrap()).into(),
            TorusSurface::new(Torus::new(tilted, 5.0, 2.0, T).unwrap()).into(),
        ];

        for surface in surfaces {
            let bound = surface_bounds(&surface, T).unwrap().with_tolerance(T);
            let ((ua, ub), (va, vb)) = surface.domain();
            for i in 0..=40 {
                for j in 0..=40 {
                    let u = ua + (ub - ua) * (f64::from(i) / 40.0);
                    let v = va + (vb - va) * (f64::from(j) / 40.0);
                    let p = surface.point_at(u, v, T).unwrap();
                    assert!(
                        bound.contains(p),
                        "{:?} escaped its bound at ({u}, {v}) -> {p:?}: {bound}",
                        surface.kind()
                    );
                }
            }
        }
    }

    #[test]
    fn a_spheres_bound_is_exact() {
        let s: SurfaceGeometry =
            SphereSurface::new(Sphere::centred(Point::new(1.0, 2.0, 3.0), 4.0, T).unwrap()).into();
        let b = surface_bounds(&s, T).unwrap();
        assert_eq!(b.low(), Some(Point::new(-3.0, -2.0, -1.0)));
        assert_eq!(b.high(), Some(Point::new(5.0, 6.0, 7.0)));
    }

    #[test]
    fn an_unbounded_plane_is_refused_rather_than_bounded_wrongly() {
        // Reporting the enormous default extent as a bound would make every
        // rejection test involving it useless, and silently.
        let s: SurfaceGeometry = PlaneSurface::new(Plane::new(Frame::WORLD)).into();
        assert!(surface_bounds(&s, T).is_err());
    }

    #[test]
    fn a_shapes_bound_contains_every_vertex_it_holds() {
        let mut model = Model::new();
        let built = make_box(&mut model, Frame::WORLD, (2.0, 3.0, 4.0), T).unwrap();
        let bound = shape_bounds(&model, &built.shape, T).unwrap();

        for vertex in explore_unique(&model, &built.shape, ShapeType::Vertex).unwrap() {
            let p = model
                .node(&vertex)
                .unwrap()
                .data()
                .as_vertex()
                .unwrap()
                .point;
            assert!(bound.contains(p), "vertex {p:?} escaped {bound}");
        }
    }

    #[test]
    fn a_planar_faces_tolerance_widens_its_bound_past_its_edges() {
        // A plane's own bound is empty, so the face's band can only come
        // from widening its boundary: a face of the box at z = 4 with a
        // tolerance of 0.01 holds points up to z = 4.01, past the band its
        // edges and vertices carry.
        let mut model = Model::new();
        let built = make_box(&mut model, Frame::WORLD, (2.0, 3.0, 4.0), T).unwrap();
        let top = explore_unique(&model, &built.shape, ShapeType::Face)
            .unwrap()
            .into_iter()
            .find(|f| {
                let b = shape_bounds(&model, f, T).unwrap();
                b.low().unwrap().z > 3.9
            })
            .unwrap();
        let wide = ogeom_core::Tolerance::new(0.01).unwrap();
        model.node_mut(&top).unwrap().data_mut().widen(wide);
        let face = shape_bounds(&model, &top, T).unwrap();
        let whole = shape_bounds(&model, &built.shape, T).unwrap();
        for bound in [face, whole] {
            assert!(bound.high().unwrap().z >= 4.01, "{bound}");
            assert!(bound.high().unwrap().x >= 2.01, "{bound}");
        }
        // The faces beside it keep their own bands.
        assert!(whole.low().unwrap().z > -0.01, "{whole}");
    }

    #[test]
    fn the_vertex_bound_of_a_box_is_tight_and_the_full_bound_contains_it() {
        // A box's faces sit on planes trimmed to the box, so the two agree
        // closely here, but the vertex bound is documented as an estimate, and
        // the full bound is the one that guarantees containment.
        let mut model = Model::new();
        let built = make_box(&mut model, Frame::WORLD, (2.0, 3.0, 4.0), T).unwrap();

        let tight = vertex_bounds(&model, &built.shape, T).unwrap();
        assert_relative_eq!(tight.size().x, 2.0, epsilon = 1e-6);
        assert_relative_eq!(tight.size().y, 3.0, epsilon = 1e-6);
        assert_relative_eq!(tight.size().z, 4.0, epsilon = 1e-6);

        let full = shape_bounds(&model, &built.shape, T).unwrap();
        assert!(full.contains_box(&tight));
    }

    #[test]
    fn a_placed_shapes_bound_moves_with_it() {
        let mut model = Model::new();
        let built = make_box(&mut model, Frame::WORLD, (1.0, 1.0, 1.0), T).unwrap();
        let here = vertex_bounds(&model, &built.shape, T).unwrap();

        let moved = model.placed(
            &built.shape,
            ogeom_math::Transform::translation(Vector::new(10.0, 0.0, 0.0)),
        );
        let there = vertex_bounds(&model, &moved, T).unwrap();

        assert_relative_eq!(
            there.centre().unwrap().x - here.centre().unwrap().x,
            10.0,
            epsilon = 1e-9
        );
        assert_relative_eq!(there.size().x, here.size().x, epsilon = 1e-9);
    }

    #[test]
    fn projecting_onto_a_line_lands_on_the_foot_of_the_perpendicular() {
        let curve: Curve = LineCurve::segment(Point::ORIGIN, Point::new(10.0, 0.0, 0.0), T)
            .unwrap()
            .into();
        let p = project_on_curve(&curve, Point::new(3.0, 4.0, 0.0), 32, T).unwrap();
        assert_relative_eq!(p.parameter, 3.0, epsilon = 1e-6);
        assert!(p.point.is_equal(Point::new(3.0, 0.0, 0.0), T));
        assert_relative_eq!(p.distance, 4.0, epsilon = 1e-9);
    }

    /// A patch has no carrier past its net; widened to hold a point past
    /// one side, it is continued that way (and only that way) until the
    /// point projects onto it.
    #[test]
    fn a_patch_widened_to_hold_a_point_is_continued_to_it() {
        let cylinder = Cylinder::new(Frame::WORLD, 5.0, T).unwrap();
        let wall: SurfaceGeometry =
            SurfaceGeometry::Cylinder(CylinderSurface::new(cylinder, (0.0, 10.0)).unwrap())
                .to_bspline(T)
                .unwrap()
                .into();
        let past = Point::new(0.0, 5.0, 12.0);
        let short = project_on_surface(&wall, past, 16, T).unwrap();
        assert!(short.distance > 1.0, "the point stands off the patch's top");
        let longer = widened_to_hold(&wall, &[past], T).unwrap();
        let ((ua, ub), (va, vb)) = longer.domain();
        let ((wa, wb), (wva, wvb)) = wall.domain();
        assert!((ua - wa).abs() < 1e-12 && (ub - wb).abs() < 1e-12 && (va - wva).abs() < 1e-12);
        assert!(vb > wvb, "the top grew: {vb} over {wvb}");
        let held = project_on_surface(&longer, past, 16, T).unwrap();
        assert!(
            held.distance < 1e-6,
            "and holds the point: {}",
            held.distance
        );
    }

    #[test]
    fn a_window_widened_to_hold_a_point_holds_it_with_room_to_spare() {
        // The failure this exists to stop: a window clamped exactly to what was
        // measured refuses the boundary of the region it was measured from,
        // by a part in ten million, as a domain error from deep inside
        // whatever was being built on it.
        let cylinder = Cylinder::new(Frame::WORLD, 5.0, T).unwrap();
        let tight: SurfaceGeometry = CylinderSurface::new(cylinder, (0.0, 10.0)).unwrap().into();
        let just_past = Point::new(5.0, 0.0, 10.0 + 1e-6);
        assert!(
            tight.domain().1.1 < just_past.z,
            "the point is outside the tight window, which is the premise"
        );

        let wide = widened_to_hold(&tight, &[just_past], T).unwrap();
        let (_, (v0, v1)) = wide.domain();
        assert!(
            v1 > just_past.z && v0 <= 0.0,
            "the window holds the point and gives nothing back: ({v0}, {v1})"
        );
        // One point spans nothing, so the window grows past it by the floor
        // alone (a thousand confusions): a window ending exactly on the point
        // would refuse it again at the next rounding.
        assert_relative_eq!(v1 - just_past.z, T.confusion() * 1e3, epsilon = 1e-12);
        assert!(
            v1 - just_past.z > 0.0,
            "and it clears the point: {}",
            v1 - just_past.z
        );

        // The carrier is untouched. Widening a window is not a change of shape.
        let SurfaceGeometry::Cylinder(c) = &wide else {
            panic!("still a cylinder");
        };
        assert_relative_eq!(c.cylinder().radius(), 5.0, epsilon = 1e-15);
    }

    /// Points far past a tight window are measured on the unbounded
    /// carrier, not clamped to the window being widened: the widened
    /// window holds each of them, for every elementary kind.
    #[test]
    fn a_window_widened_to_hold_far_points_holds_them() {
        use ogeom_geom::ConeSurface;
        use ogeom_math::Cone;
        let far = [Point::new(5.0, 0.0, -4.0), Point::new(0.0, 5.0, 16.0)];
        let cylinder: SurfaceGeometry =
            CylinderSurface::new(Cylinder::new(Frame::WORLD, 5.0, T).unwrap(), (0.0, 10.0))
                .unwrap()
                .into();
        let wide = widened_to_hold(&cylinder, &far, T).unwrap();
        let (_, (v0, v1)) = wide.domain();
        assert!(v0 < -4.0 && v1 > 16.0, "({v0}, {v1})");

        let plane: SurfaceGeometry =
            PlaneSurface::over(Plane::new(Frame::WORLD), (0.0, 1.0), (0.0, 1.0))
                .unwrap()
                .into();
        let corners = [Point::new(-3.0, 7.0, 0.0), Point::new(9.0, -2.0, 0.0)];
        let ((u0, u1), (v0, v1)) = widened_to_hold(&plane, &corners, T).unwrap().domain();
        assert!(u0 < -3.0 && u1 > 9.0 && v0 < -2.0 && v1 > 7.0);

        // Half angle 45 degrees, radius 1 at height 0: radius `1 + v`.
        let cone = Cone::new(Frame::WORLD, 1.0, core::f64::consts::FRAC_PI_4, T).unwrap();
        let cone: SurfaceGeometry = ConeSurface::new(cone, (0.0, 1.0)).unwrap().into();
        let on = [Point::new(4.0, 0.0, 3.0), Point::new(0.5, 0.0, -0.5)];
        let (_, (v0, v1)) = widened_to_hold(&cone, &on, T).unwrap().domain();
        assert!(v0 < -0.5 && v1 > 3.0, "({v0}, {v1})");
    }

    #[test]
    fn a_surface_with_no_bounded_direction_comes_back_unchanged() {
        // A sphere is periodic one way and bounded by its own poles the other:
        // there is no window to widen, and inventing one would put chart space
        // past the pole where the parameterization means nothing.
        let sphere: SurfaceGeometry =
            SphereSurface::new(Sphere::new(Frame::WORLD, 4.0, T).unwrap()).into();
        let widened = widened_to_hold(&sphere, &[Point::new(4.0, 0.0, 0.0)], T).unwrap();
        assert_eq!(sphere.domain(), widened.domain());

        // And no points is no information, so nothing moves either.
        let cylinder: SurfaceGeometry =
            CylinderSurface::new(Cylinder::new(Frame::WORLD, 2.0, T).unwrap(), (1.0, 3.0))
                .unwrap()
                .into();
        assert_eq!(
            cylinder.domain(),
            widened_to_hold(&cylinder, &[], T).unwrap().domain()
        );
    }

    #[test]
    fn projecting_past_the_end_of_a_segment_clamps_to_the_end() {
        let curve: Curve = LineCurve::segment(Point::ORIGIN, Point::new(10.0, 0.0, 0.0), T)
            .unwrap()
            .into();
        let p = project_on_curve(&curve, Point::new(50.0, 0.0, 0.0), 32, T).unwrap();
        assert_relative_eq!(p.parameter, 10.0, epsilon = 1e-6);
        assert_relative_eq!(p.distance, 40.0, epsilon = 1e-6);
    }

    #[test]
    fn projecting_onto_a_circle_finds_the_nearest_of_many_minima() {
        // The reason for the coarse scan: from outside the circle's plane there
        // is one minimum, but a local method started at the wrong parameter
        // converges to the far side just as happily.
        let circle: Curve = CircleCurve::new(Circle::new(Frame::WORLD, 5.0, T).unwrap()).into();
        for angle in [0.1_f64, 1.0, 2.5, 4.0, 6.0] {
            let outside = Point::new(8.0 * angle.cos(), 8.0 * angle.sin(), 0.0);
            let p = project_on_curve(&circle, outside, 64, T).unwrap();
            assert_relative_eq!(p.distance, 3.0, epsilon = 1e-6);
            assert_relative_eq!(p.point.to_vector().magnitude(), 5.0, epsilon = 1e-9);
        }
    }

    #[test]
    fn projecting_onto_a_plane_gives_the_perpendicular_foot() {
        let plane: SurfaceGeometry =
            PlaneSurface::over(Plane::new(Frame::WORLD), (-10.0, 10.0), (-10.0, 10.0))
                .unwrap()
                .into();
        let p = project_on_surface(&plane, Point::new(2.0, 3.0, 7.0), 8, T).unwrap();
        assert!(p.point.is_equal(Point::new(2.0, 3.0, 0.0), T));
        assert_relative_eq!(p.distance, 7.0, epsilon = 1e-9);
    }

    #[test]
    fn projecting_onto_a_sphere_lands_on_the_radial_line() {
        let sphere = Sphere::centred(Point::new(1.0, 1.0, 1.0), 3.0, T).unwrap();
        let surface: SurfaceGeometry = SphereSurface::new(sphere).into();
        for target in [
            Point::new(10.0, 1.0, 1.0),
            Point::new(1.0, 1.0, 9.0),
            Point::new(-4.0, -2.0, 0.0),
        ] {
            let p = project_on_surface(&surface, target, 16, T).unwrap();
            // The foot point is on the sphere, and on the line from the centre.
            assert_relative_eq!(sphere.centre().distance(p.point), 3.0, max_relative = 1e-7);
            assert_relative_eq!(
                p.distance,
                (sphere.centre().distance(target) - 3.0).abs(),
                max_relative = 1e-6
            );
        }
    }

    #[test]
    fn projecting_onto_a_cylinder_is_radial() {
        let cylinder = Cylinder::new(Frame::WORLD, 2.0, T).unwrap();
        let surface: SurfaceGeometry = CylinderSurface::new(cylinder, (-5.0, 5.0)).unwrap().into();
        let p = project_on_surface(&surface, Point::new(6.0, 0.0, 1.0), 16, T).unwrap();
        assert_relative_eq!(p.distance, 4.0, max_relative = 1e-6);
        assert_relative_eq!(p.point.z, 1.0, epsilon = 1e-6);
        assert_relative_eq!(p.point.x.hypot(p.point.y), 2.0, max_relative = 1e-7);
    }

    #[test]
    fn shared_seeds_project_to_the_bit_where_the_per_call_grid_lands() {
        // The contract SurfaceSeeds sells: same seeds, same Newton, same
        // answer to the bit, while the grid is evaluated once instead of
        // once per target. A cylinder exercises the periodic axis and the
        // straight one together.
        let cylinder = Cylinder::new(Frame::WORLD, 2.0, T).unwrap();
        let surface: SurfaceGeometry = CylinderSurface::new(cylinder, (-5.0, 5.0)).unwrap().into();
        let seeds = SurfaceSeeds::over(&surface, 16, T).unwrap();
        for target in [
            Point::new(6.0, 0.0, 1.0),
            Point::new(-1.0, 3.0, -4.5),
            Point::new(0.5, -0.5, 0.0),
            Point::new(2.0, 0.0, 5.0),
        ] {
            let gridded = project_on_surface(&surface, target, 16, T).unwrap();
            let seeded = seeds.project(&surface, target, T).unwrap();
            assert_eq!(seeded.parameters, gridded.parameters);
            assert_eq!(seeded.point, gridded.point);
            assert_eq!(seeded.distance, gridded.distance);
        }
    }

    #[test]
    fn projection_of_a_point_already_on_the_geometry_returns_zero_distance() {
        let curve: Curve = CircleCurve::new(Circle::new(Frame::WORLD, 3.0, T).unwrap()).into();
        let on = curve.point_at(1.2, T).unwrap();
        let p = project_on_curve(&curve, on, 64, T).unwrap();
        assert!(p.distance < 1e-7, "distance was {}", p.distance);
    }

    #[test]
    fn projecting_onto_a_planar_curve_works_in_parameter_space() {
        let curve: PlanarCurve =
            ogeom_geom::Line2d::segment(Point2::ORIGIN, Point2::new(10.0, 0.0), T)
                .unwrap()
                .into();
        let (u, point, distance) =
            project_on_planar_curve(&curve, Point2::new(3.0, 4.0), 32, T).unwrap();
        assert_relative_eq!(u, 3.0, epsilon = 1e-6);
        assert!(point.is_equal(Point2::new(3.0, 0.0), T));
        assert_relative_eq!(distance, 4.0, epsilon = 1e-9);
    }

    /// A patch is bounded by the part of it the trim can reach.
    ///
    /// A patch whose `u` knots run (-80, 0, 1) has one enormous span beside
    /// the span that holds the shape. Its face lives in the last unit, and
    /// the whole net bounds it a metre across, which is what a viewer
    /// frames a scene to, so the part draws as a speck.
    ///
    /// The control points are not near the surface they shape here: the one
    /// at `u = -80` is a metre away, and it shapes the span next to the
    /// trim as well as its own. Only cutting the patch down separates them.
    #[test]
    fn a_patch_is_bounded_by_the_piece_its_trim_can_reach() {
        use ogeom_geom::BSplineSurface;
        use ogeom_math::ControlGrid;
        let far = Point::new(0.0, -1000.0, 0.0);
        let grid = ControlGrid::new(
            vec![
                far,
                Point::new(0.0, -1000.0, 1.0),
                Point::new(0.0, 0.0, 0.0),
                Point::new(0.0, 0.0, 1.0),
                Point::new(1.0, 0.0, 0.0),
                Point::new(1.0, 0.0, 1.0),
            ],
            3,
            2,
        )
        .unwrap();
        let patch = BSplineSurface::new(
            KnotVector::new(vec![-80.0, -80.0, 0.0, 1.0, 1.0], 1).unwrap(),
            KnotVector::new(vec![0.0, 0.0, 1.0, 1.0], 1).unwrap(),
            &grid,
            T,
        )
        .unwrap();

        // The whole net is honest and says nothing: a metre of bound on a
        // patch whose last span is a millimetre across.
        let whole = surface_bounds(&SurfaceGeometry::BSpline(patch.clone()), T).unwrap();
        assert!(whole.low().unwrap().y < -999.0, "the net reaches a metre");

        // Cut to the span the trim occupies, the far column is not in it.
        let over = spline_hull_over(&patch, (0.0, 1.0), (0.0, 1.0), T);
        let (low, high) = (over.low().unwrap(), over.high().unwrap());
        assert_relative_eq!(low.y, 0.0, epsilon = 1e-12);
        assert_relative_eq!(low.x, 0.0, epsilon = 1e-12);
        assert_relative_eq!(high.x, 1.0, epsilon = 1e-12);
        assert_relative_eq!(high.z, 1.0, epsilon = 1e-12);

        // A rectangle that does reach into the far span keeps it: the
        // cut narrows the bound, it does not pretend the patch is smaller.
        let across = spline_hull_over(&patch, (-40.0, 1.0), (0.0, 1.0), T);
        assert!(across.low().unwrap().y < -400.0, "half of it is still far");
    }

    /// A cubic patch of 9 by 9 control points, flat but for one tall point
    /// whose basis along `u` lives on `[0.9416, 0.9499]`, trimmed by a
    /// circle of radius 0.45 about the chart's middle whose parameter starts
    /// a sixteenth of a half turn round. The bump stands inside the circle's
    /// reach (0.95) and wholly past what the trim reads at evenly spaced
    /// stations from that start (0.5 + 0.45 cos(pi/16) < 0.9414), and its
    /// top, at `(0.9455, 0.5)`, 0.4455 from the centre, stands taller than
    /// the rim beside it: the face's bound holds it.
    #[test]
    fn a_patch_trimmed_by_a_turned_circle_is_bounded_to_the_circles_reach() {
        use ogeom_geom::{BSplineSurface, Circle2d, Surface as _};
        use ogeom_math::{Circle2, ControlGrid, Direction2, Frame2, Point2};
        let n = 9;
        let mut points = Vec::with_capacity(n * n);
        for i in 0..n {
            for j in 0..n {
                let z = if (i, j) == (4, 4) { 1000.0 } else { 0.0 };
                #[allow(clippy::cast_precision_loss)]
                points.push(Point::new(i as f64, j as f64, z));
            }
        }
        let grid = ControlGrid::new(points, n, n).unwrap();
        let mut u = vec![0.0; 4];
        u.extend([0.9416, 0.943, 0.9445, 0.946, 0.9499]);
        u.extend([1.0; 4]);
        let patch = BSplineSurface::new(
            KnotVector::new(u, 3).unwrap(),
            KnotVector::clamped_uniform(3, n).unwrap(),
            &grid,
            T,
        )
        .unwrap();
        let surface = SurfaceGeometry::BSpline(patch);
        let start = core::f64::consts::PI / 16.0;
        let frame = Frame2::new(
            Point2::new(0.5, 0.5),
            Direction2::from_coords(start.cos(), start.sin(), T).unwrap(),
        );
        let circle = Circle2::new(frame, 0.45, T).unwrap();

        let mut model = Model::new();
        // The edge in space: the trim lifted at many stations, a polyline
        // through points of the face's own boundary.
        let stations = 256;
        let mut lifted = Vec::with_capacity(stations + 1);
        for k in 0..=stations {
            #[allow(clippy::cast_precision_loss)]
            let t = core::f64::consts::TAU * k as f64 / stations as f64;
            let at = ogeom_geom::Curve2d::point_at(&Circle2d::new(circle), t, T).unwrap();
            lifted.push(surface.point_at(at.x, at.y, T).unwrap());
        }
        let polyline = ogeom_geom::BSplineCurve::new(
            KnotVector::clamped_uniform(1, stations + 1).unwrap(),
            lifted.clone(),
            T,
        )
        .unwrap();
        let curve = model.geometry_mut().add_curve(Curve::BSpline(polyline));
        let surface_id = model.geometry_mut().add_surface(surface.clone());
        let pcurve = model
            .geometry_mut()
            .add_pcurve(Circle2d::new(circle).into());
        let vertex = model.add_vertex(ogeom_topo::VertexData::new_in(lifted[0], T));
        let mut data = ogeom_topo::EdgeData::on_curve_in(
            curve,
            ogeom_topo::Location::identity(),
            (0.0, 1.0),
            T,
        );
        data.add(ogeom_topo::EdgeRepr::PCurve {
            curve: pcurve,
            surface: surface_id,
            location: ogeom_topo::Location::identity(),
            range: (0.0, core::f64::consts::TAU),
        });
        let edge = model.add_edge(data, &[vertex.clone(), vertex]).unwrap();
        let wire = crate::make_wire(&mut model, &[edge], T).unwrap().shape;
        let face = crate::make_face_on(&mut model, surface_id, &[wire], T)
            .unwrap()
            .shape;

        let (apex_u, apex_v) = (0.9455, 0.5);
        assert!(Point2::new(apex_u, apex_v).distance(circle.centre()) < circle.radius());
        let apex = surface.point_at(apex_u, apex_v, T).unwrap();
        let bound = shape_bounds(&model, &face, T).unwrap();
        assert!(
            bound.contains(apex),
            "the bound {bound:?} misses the face's point {apex:?}"
        );
    }

    /// A face on `surface` trimmed by the chart polygon `corners`: each
    /// side a straight pcurve, and its edge in space the side lifted by
    /// `lift` at 64 stations as a polyline. A chord between two points of
    /// a side stays within the side's reach along every axis, so the
    /// boundary holds no more than the side does.
    fn chart_polygon_face(
        model: &mut Model,
        surface: SurfaceGeometry,
        corners: &[ogeom_math::Point2],
        lift: &dyn Fn(ogeom_math::Point2) -> Point,
    ) -> Shape {
        use ogeom_geom::Line2d;
        let surface_id = model.geometry_mut().add_surface(surface);
        let vertices: Vec<Shape> = corners
            .iter()
            .map(|c| model.add_vertex(ogeom_topo::VertexData::new_in(lift(*c), T)))
            .collect();
        let stations = 64;
        let mut edges = Vec::with_capacity(corners.len());
        for k in 0..corners.len() {
            let (a, b) = (corners[k], corners[(k + 1) % corners.len()]);
            let lifted: Vec<Point> = (0..=stations)
                .map(|i| {
                    #[allow(clippy::cast_precision_loss)]
                    let t = i as f64 / stations as f64;
                    lift(a + (b - a) * t)
                })
                .collect();
            let polyline = BSplineCurve::new(
                KnotVector::clamped_uniform(1, stations + 1).unwrap(),
                lifted,
                T,
            )
            .unwrap();
            let curve = model.geometry_mut().add_curve(Curve::BSpline(polyline));
            let side = Line2d::segment(a, b, T).unwrap();
            let length = a.distance(b);
            let pcurve = model.geometry_mut().add_pcurve(side.into());
            let mut data = ogeom_topo::EdgeData::on_curve_in(
                curve,
                ogeom_topo::Location::identity(),
                (0.0, 1.0),
                T,
            );
            data.add(ogeom_topo::EdgeRepr::PCurve {
                curve: pcurve,
                surface: surface_id,
                location: ogeom_topo::Location::identity(),
                range: (0.0, length),
            });
            let ends = [
                vertices[k].clone(),
                vertices[(k + 1) % corners.len()].clone(),
            ];
            edges.push(model.add_edge(data, &ends).unwrap());
        }
        let wire = crate::make_wire(model, &edges, T).unwrap().shape;
        crate::make_face_on(model, surface_id, &[wire], T)
            .unwrap()
            .shape
    }

    /// A triangular face so far out that its tolerance is below an ulp of
    /// its coordinates, its long side along a line of the chart where the
    /// surface's `z` is constant: the points the surface evaluates to along
    /// that side all have one exact `z`, and round to either side of the
    /// side's own evaluated ends. Its bound must hold them, being within
    /// the face's tolerance of the face. On a tilted plane, and on the
    /// same plane swept from a line.
    #[test]
    fn a_face_too_far_out_for_its_tolerance_holds_the_points_its_surface_evaluates_to() {
        let far = 3e12;
        let frame = Frame::new(
            Point::new(far, -0.7 * far, 0.3 * far),
            Direction::from_coords(1.0, 2.0, 3.0, T).unwrap(),
            Direction::from_coords(3.0, 0.0, -1.0, T).unwrap(),
            T,
        )
        .unwrap();
        let plane: SurfaceGeometry = PlaneSurface::new(Plane::new(frame)).into();
        let line: Curve =
            ogeom_geom::LineCurve::new(ogeom_math::Axis::new(frame.origin(), frame.x())).into();
        let swept: SurfaceGeometry = SurfaceGeometry::Extrusion(Box::new(
            ogeom_geom::ExtrusionSurface::over(line, frame.y(), (-10.0, 10.0)).unwrap(),
        ));
        for surface in [plane, swept] {
            let lift = |c: Point2| surface.point_at(c.x, c.y, T).unwrap();
            // Along `(y_z, -x_z)` in the chart the surface's `z` is constant.
            let (xz, yz) = (frame.x().vector().z, frame.y().vector().z);
            let level = ogeom_math::Vector2::new(yz, -xz) * (3.0 / xz.hypot(yz));
            let (a, b) = (Point2::new(0.0, 0.0), Point2::new(2.0, 0.0));
            let c = b + level;
            let mut model = Model::new();
            let wire = crate::make_polygon(&mut model, &[lift(a), lift(b), lift(c)], true, T)
                .unwrap()
                .shape;
            let face = crate::make_face(&mut model, surface.clone(), &[wire], T)
                .unwrap()
                .shape;
            let bound = shape_bounds(&model, &face, T).unwrap();
            for i in 0..=1000 {
                let p = lift(b + level * (f64::from(i) / 1000.0));
                assert!(
                    bound.contains(p),
                    "{:?}: {p:?} escaped {bound}",
                    surface.kind()
                );
            }
        }
    }

    /// The torus of major radius `major` and minor radius `minor` about
    /// the world's z.
    fn world_torus(major: f64, minor: f64) -> SurfaceGeometry {
        TorusSurface::new(Torus::new(Frame::WORLD, major, minor, T).unwrap()).into()
    }

    /// The chart rectangle `[u0, u1] x [v0, v1]`, counterclockwise.
    fn chart_rectangle(u: (f64, f64), v: (f64, f64)) -> Vec<ogeom_math::Point2> {
        use ogeom_math::Point2;
        vec![
            Point2::new(u.0, v.0),
            Point2::new(u.1, v.0),
            Point2::new(u.1, v.1),
            Point2::new(u.0, v.1),
        ]
    }

    /// A spindle torus (minor radius 5 past major radius 2) trimmed to
    /// its inner patch `[pi - 0.5, pi + 0.5]^2`. There the ring's radius
    /// `2 + 5 cos v` is negative, and `x = (2 + 5 cos v) cos u` is 3 at
    /// `(pi, pi)`: the patch's largest `x`, a maximum inside it, where its
    /// boundary reaches only `3 cos 0.5 < 2.64` (sides `u = pi +- 0.5`)
    /// and `5 cos 0.5 - 2 < 2.39` (sides `v = pi +- 0.5`).
    #[test]
    fn a_spindle_toruss_inner_patch_holds_its_inner_maximum() {
        use ogeom_geom::Surface as _;
        use std::f64::consts::PI;
        let surface = world_torus(2.0, 5.0);
        let mut model = Model::new();
        let lifted = surface.clone();
        let face = chart_polygon_face(
            &mut model,
            surface.clone(),
            &chart_rectangle((PI - 0.5, PI + 0.5), (PI - 0.5, PI + 0.5)),
            &|p| lifted.point_at(p.x, p.y, T).unwrap(),
        );
        let apex = surface.point_at(PI, PI, T).unwrap();
        assert_relative_eq!(apex.x, 3.0, epsilon = 1e-12);
        let bound = shape_bounds(&model, &face, T).unwrap();
        assert!(bound.high().unwrap().x >= 3.0, "{bound}");
    }

    /// A closed patch of degree 1 along `u` on `[0, 1]`, its last column
    /// its first, trimmed across the seam to `u` in `[-0.3, 0.2]`: the
    /// chart window wraps to `[0.7, 1]` and `[0, 0.2]`. Its middle row
    /// dips to `y = -20` at `u = 0.75`, a point of the face, while its
    /// boundary reaches only `y = -16` (the side `u = -0.3`, read at 0.7).
    #[test]
    fn a_closed_patch_trimmed_across_its_seam_holds_the_wrapped_side() {
        use ogeom_geom::{BSplineSurface, Surface as _};
        use ogeom_math::{ControlGrid, Point2};
        // Columns at u = 0, 0.25, 0.5, 0.75, 1; rows at z = 0, 1, 2.
        let column = |x: f64, middle_y: f64| {
            [
                Point::new(x, 0.0, 0.0),
                Point::new(x, middle_y, 1.0),
                Point::new(x, 0.0, 2.0),
            ]
        };
        let mut points = Vec::new();
        for (x, y) in [
            (0.0, 0.0),
            (10.0, 0.0),
            (20.0, 0.0),
            (10.0, -20.0),
            (0.0, 0.0),
        ] {
            points.extend(column(x, y));
        }
        let grid = ControlGrid::new(points, 5, 3).unwrap();
        let patch = BSplineSurface::new(
            KnotVector::new(vec![0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0], 1).unwrap(),
            KnotVector::new(vec![0.0, 0.0, 0.5, 1.0, 1.0], 1).unwrap(),
            &grid,
            T,
        )
        .unwrap();
        let surface = SurfaceGeometry::BSpline(patch);
        let mut model = Model::new();
        let lifted = surface.clone();
        let face = chart_polygon_face(
            &mut model,
            surface.clone(),
            &chart_rectangle((-0.3, 0.2), (0.0, 1.0)),
            &|p: Point2| lifted.point_at(p.x.rem_euclid(1.0), p.y, T).unwrap(),
        );
        let dip = surface.point_at(0.75, 0.5, T).unwrap();
        assert_relative_eq!(dip.y, -20.0, epsilon = 1e-12);
        let bound = shape_bounds(&model, &face, T).unwrap();
        assert!(bound.low().unwrap().y <= -20.0, "{bound}");
    }

    /// A torus of radii 10 and 3 trimmed to `u` in `[-0.5, 0.5]` and `v`
    /// two turns over, `[4 pi - 0.5, 4 pi + 0.5]`: the outer equator's
    /// point `(13, 0, 0)` at `(0, 4 pi)` is the patch's largest `x`, where
    /// its boundary reaches `10 + 3 cos 0.5 < 12.64`.
    #[test]
    fn a_torus_patch_two_turns_over_holds_its_extreme() {
        use ogeom_geom::Surface as _;
        use std::f64::consts::PI;
        let surface = world_torus(10.0, 3.0);
        let mut model = Model::new();
        let lifted = surface.clone();
        let face = chart_polygon_face(
            &mut model,
            surface,
            &chart_rectangle((-0.5, 0.5), (4.0 * PI - 0.5, 4.0 * PI + 0.5)),
            &|p| lifted.point_at(p.x, p.y, T).unwrap(),
        );
        let bound = shape_bounds(&model, &face, T).unwrap();
        assert!(bound.high().unwrap().x >= 13.0, "{bound}");
    }

    /// A torus of radii 10 and 3 trimmed by the chart triangle `(-0.2, 2)`,
    /// `(2, -0.2)`, `(2 pi + 0.5, 2 pi + 0.5)`. The point `(13, 0, 0)`, the
    /// face's largest `x`, is `(0, 0)` in the chart, outside the triangle
    /// (`u + v = 0` is below its side `u + v = 1.8`), and `(2 pi, 2 pi)`, a
    /// turn over in both directions at once, inside it; no copy a turn over
    /// in one direction alone is.
    #[test]
    fn a_torus_triangle_a_turn_over_both_ways_holds_its_centre() {
        use ogeom_geom::Surface as _;
        use ogeom_math::Point2;
        use std::f64::consts::TAU;
        let surface = world_torus(10.0, 3.0);
        let corners: Vec<Point2> = [(-0.2, 2.0), (2.0, -0.2), (TAU + 0.5, TAU + 0.5)]
            .iter()
            .map(|(u, v)| Point2::new(*u, *v))
            .collect();
        let mut model = Model::new();
        let lifted = surface.clone();
        let face = chart_polygon_face(&mut model, surface, &corners, &|p| {
            lifted.point_at(p.x, p.y, T).unwrap()
        });
        let centre = Point::new(13.0, 0.0, 0.0);
        let at = crate::classify_on_face(
            &model,
            &face,
            centre,
            ogeom_mesh::Deflection::for_tolerances(T),
            T,
        )
        .unwrap();
        assert_eq!(at, crate::Containment::In);
        let bound = shape_bounds(&model, &face, T).unwrap();
        assert!(bound.high().unwrap().x >= 13.0, "{bound}");
    }

    /// A sphere of radius 10 trimmed to the chart rectangle `u` in
    /// `[0.2, 0.8]`, `v` in `[-0.3, 0.3]`, whose side `u = 0.2` carries a
    /// lobe out to `u = -0.3` over `v` in `[-0.15, 0.15]`, run through in
    /// a fiftieth of the side's parameter. The lobe holds `(0, 0)`, the
    /// point `(10, 0, 0)` and the face's largest `x`; a boundary drawn by
    /// checking each chord at a few parameters steps over the lobe.
    #[test]
    fn a_lobe_run_through_quickly_keeps_the_extreme_it_holds() {
        use ogeom_geom::{BSpline2d, Surface as _};
        use ogeom_math::Point2;
        let surface: SurfaceGeometry =
            SphereSurface::new(Sphere::new(Frame::WORLD, 10.0, T).unwrap()).into();
        let mut model = Model::new();
        let surface_id = model.geometry_mut().add_surface(surface.clone());
        let lift = |p: Point2| surface.point_at(p.x, p.y, T).unwrap();
        // A chart path through `points` at `params`, the same polyline of
        // degree 1 in the chart and, lifted, in space.
        let polyline = |model: &mut Model, points: &[Point2], params: &[f64], ends: [&Shape; 2]| {
            let mut knots = vec![params[0]];
            knots.extend_from_slice(params);
            knots.push(params[params.len() - 1]);
            let knots = KnotVector::new(knots, 1).unwrap();
            let lifted: Vec<Point> = points.iter().map(|p| lift(*p)).collect();
            let curve = BSplineCurve::new(knots.clone(), lifted, T).unwrap();
            let curve = model.geometry_mut().add_curve(Curve::BSpline(curve));
            let trace = BSpline2d::new(knots, points.to_vec(), T).unwrap();
            let pcurve = model.geometry_mut().add_pcurve(trace.into());
            let range = (params[0], params[params.len() - 1]);
            let mut data = ogeom_topo::EdgeData::on_curve_in(
                curve,
                ogeom_topo::Location::identity(),
                range,
                T,
            );
            data.add(ogeom_topo::EdgeRepr::PCurve {
                curve: pcurve,
                surface: surface_id,
                location: ogeom_topo::Location::identity(),
                range,
            });
            model
                .add_edge(data, &[ends[0].clone(), ends[1].clone()])
                .unwrap()
        };
        // `steps` even steps from `a` to `b`, at parameters `t0` to `t1`.
        let run = |a: Point2, b: Point2, steps: u32, (t0, t1): (f64, f64)| -> Vec<(Point2, f64)> {
            (0..=steps)
                .map(|i| {
                    let f = f64::from(i) / f64::from(steps);
                    (a + (b - a) * f, t0 + (t1 - t0) * f)
                })
                .collect()
        };
        let p = Point2::new;
        let corners = [p(0.2, -0.3), p(0.8, -0.3), p(0.8, 0.3), p(0.2, 0.3)];
        let vertices: Vec<Shape> = corners
            .iter()
            .map(|c| model.add_vertex(ogeom_topo::VertexData::new_in(lift(*c), T)))
            .collect();
        let mut edges = Vec::new();
        for k in 0..3 {
            let path = run(corners[k], corners[k + 1], 60, (0.0, 1.0));
            let (points, params): (Vec<Point2>, Vec<f64>) = path.into_iter().unzip();
            edges.push(polyline(
                &mut model,
                &points,
                &params,
                [&vertices[k], &vertices[k + 1]],
            ));
        }
        // Down the side `u = 0.2`, out along `v = 0.15` to `u = -0.3`, down
        // to `v = -0.15`, back, and on down; the lobe takes `t` in
        // `[0.6, 0.62]`, split by length.
        let (t0, t1) = (0.6, 0.62);
        let (k1, k2) = (t0 + (t1 - t0) * 0.5 / 1.3, t0 + (t1 - t0) * 0.8 / 1.3);
        let mut path = run(p(0.2, 0.3), p(0.2, 0.15), 30, (0.0, t0));
        for leg in [
            run(p(0.2, 0.15), p(-0.3, 0.15), 60, (t0, k1)),
            run(p(-0.3, 0.15), p(-0.3, -0.15), 30, (k1, k2)),
            run(p(-0.3, -0.15), p(0.2, -0.15), 60, (k2, t1)),
            run(p(0.2, -0.15), p(0.2, -0.3), 30, (t1, 1.0)),
        ] {
            path.extend_from_slice(&leg[1..]);
        }
        let (points, params): (Vec<Point2>, Vec<f64>) = path.into_iter().unzip();
        edges.push(polyline(
            &mut model,
            &points,
            &params,
            [&vertices[3], &vertices[0]],
        ));
        let wire = crate::make_wire(&mut model, &edges, T).unwrap().shape;
        let face = crate::make_face_on(&mut model, surface_id, &[wire], T)
            .unwrap()
            .shape;
        let bound = shape_bounds(&model, &face, T).unwrap();
        assert!(bound.high().unwrap().x >= 10.0, "{bound}");
    }

    /// A sphere of radius 10 trimmed by the chart triangle `(-0.5, -0.4)`,
    /// `(0.4, 0.5)`, `(-0.5, 0.5)`, whose window holds `(0, 0)`, the
    /// sphere's largest `x`, below its long side `v = u + 0.1`. The face
    /// reaches `x = 10 cos(u) cos(u + 0.1)` along that side at most, a
    /// little under 9.98 at `u = -0.05`: the bound leaves the sphere's
    /// extreme out, proved from the sides themselves.
    #[test]
    fn a_sphere_extreme_outside_the_trim_is_left_out() {
        use ogeom_geom::Surface as _;
        use ogeom_math::Point2;
        let surface: SurfaceGeometry =
            SphereSurface::new(Sphere::new(Frame::WORLD, 10.0, T).unwrap()).into();
        let corners = [
            Point2::new(-0.5, -0.4),
            Point2::new(0.4, 0.5),
            Point2::new(-0.5, 0.5),
        ];
        let mut model = Model::new();
        let lifted = surface.clone();
        let face = chart_polygon_face(&mut model, surface, &corners, &|p| {
            lifted.point_at(p.x, p.y, T).unwrap()
        });
        let reach = 10.0 * 0.05_f64.cos().powi(2);
        let bound = shape_bounds(&model, &face, T).unwrap();
        let high = bound.high().unwrap().x;
        assert!(high >= reach - 1e-9 && high < reach + 1e-3, "{bound}");
    }

    /// A trim running backwards along an offset of the straight trace
    /// `(t, 0)` on `[0, 10]`, offset 1 to its left: its own parameter `s`
    /// stands at basis parameter `10 - s`, so over its first unit it runs
    /// at `x` in `[9, 10]`. Its bound holds its points there, read at its
    /// own parameter.
    #[test]
    fn a_reversed_trim_of_an_offset_is_bounded_where_it_runs() {
        use ogeom_geom::{Curve2d as _, Offset2d, PlanarCurve, Reversible as _, Trig2d, Trimmed2d};
        use ogeom_math::{Point2, Vector2};
        let trace = Trig2d::new(
            Point2::new(0.0, 0.0),
            Vector2::new(1.0, 0.0),
            Vector2::ZERO,
            Vector2::ZERO,
            (0.0, 10.0),
        )
        .unwrap();
        let offset = Offset2d::new(PlanarCurve::Trig(trace), 1.0).unwrap();
        let trim: PlanarCurve = Trimmed2d::new(PlanarCurve::Offset(Box::new(offset)), 0.0, 10.0, T)
            .unwrap()
            .into();
        let backwards = trim.reversed();
        let (lo, hi) = planar_bounds(&backwards, (0.0, 1.0), T).unwrap().unwrap();
        for s in [0.0, 0.5, 1.0] {
            let p = backwards.point_at(s, T).unwrap();
            assert!(
                p.x >= lo.x && p.x <= hi.x && p.y >= lo.y && p.y <= hi.y,
                "{p:?} outside {lo:?}..{hi:?}"
            );
        }
    }

    /// An edge whose curve is placed by its own location, and a face whose
    /// surface is: each is bounded where it stands, a translation of 100
    /// along x away from where the stored geometry lies.
    #[test]
    fn a_located_curve_or_surface_is_bounded_where_it_is_placed() {
        use ogeom_math::Transform;
        let mut model = Model::new();
        let shift = model.add_datum(Transform::translation(Vector::new(100.0, 0.0, 0.0)));
        let moved = ogeom_topo::Location::of(shift);
        let line = LineCurve::segment(Point::ORIGIN, Point::new(1.0, 0.0, 0.0), T).unwrap();
        let curve = model.geometry_mut().add_curve(Curve::Line(line));
        // No vertices: the bound is the curve's alone.
        let data = ogeom_topo::EdgeData::on_curve_in(curve, moved.clone(), (0.0, 1.0), T);
        let bare = model.add_edge(data, &[]).unwrap();
        let bound = shape_bounds(&model, &bare, T).unwrap();
        assert!(bound.low().unwrap().x >= 99.0, "{bound}");
        assert!(bound.high().unwrap().x >= 101.0, "{bound}");

        let sphere: SurfaceGeometry =
            SphereSurface::new(Sphere::new(Frame::WORLD, 2.0, T).unwrap()).into();
        let id = model.geometry_mut().add_surface(sphere);
        let face = model
            .add_face(ogeom_topo::FaceData::natural_in(id, moved, T), &[])
            .unwrap();
        let bound = shape_bounds(&model, &face, T).unwrap();
        assert!(bound.low().unwrap().x >= 97.9, "{bound}");
        assert!(bound.high().unwrap().x >= 102.0, "{bound}");
    }

    /// A thread flank: a cubic strip from radius 3 to 4, swept `turns`
    /// times round the axis at 1.5 mm per turn, one control column per
    /// radian. The stack of turns sits a pitch apart, closer than the
    /// chord between neighbouring columns.
    fn helical_flank(turns: usize) -> SurfaceGeometry {
        use ogeom_geom::BSplineSurface;
        use ogeom_math::ControlGrid;
        let columns = turns * 7;
        let mut points = Vec::with_capacity(4 * columns);
        for i in 0..4 {
            let r = 3.0 + f64::from(i) / 3.0;
            for j in 0..columns {
                #[allow(clippy::cast_precision_loss)]
                let a = j as f64;
                points.push(Point::new(
                    r * a.cos(),
                    r * a.sin(),
                    a * 1.5 / std::f64::consts::TAU,
                ));
            }
        }
        let grid = ControlGrid::new(points, 4, columns).unwrap();
        let u_knots = KnotVector::clamped_uniform(3, 4).unwrap();
        let v_knots = KnotVector::clamped_uniform(3, columns).unwrap();
        SurfaceGeometry::BSpline(BSplineSurface::new(u_knots, v_knots, &grid, T).unwrap())
    }

    #[test]
    fn a_point_on_a_long_flanks_outer_helix_projects_to_its_own_turn() {
        use ogeom_geom::Surface as _;
        let flank = helical_flank(200);
        let ((_, ub), (va, vb)) = flank.domain();
        // Along the outer bound, well inside the stack of turns, and again
        // at the flank's end where the foot has nowhere to run past.
        for v in [va + (vb - va) * 0.617, vb - 0.4] {
            let on = flank.point_at(ub, v, T).unwrap();
            let foot = project_on_surface(&flank, on, 24, T).unwrap();
            assert!(foot.distance < 1e-9, "at v={v}: {} off", foot.distance);
            assert_relative_eq!(foot.parameters.0, ub, epsilon = 1e-9);
            assert_relative_eq!(foot.parameters.1, v, epsilon = 1e-6);
            let seeded = SurfaceSeeds::over(&flank, 24, T).unwrap();
            let again = seeded.project(&flank, on, T).unwrap();
            assert_eq!(again.parameters, foot.parameters);
        }
    }

    #[test]
    fn a_point_past_a_bound_lands_on_the_bound_not_on_its_seed() {
        use ogeom_geom::Surface as _;
        let flank = helical_flank(3);
        let ((_, ub), (va, vb)) = flank.domain();
        let v = va + (vb - va) * 0.37;
        let jet = flank.jet_at(ub, v, T).unwrap();
        // A hair outside the outer bound: the unconstrained foot leaves the
        // domain, the constrained one is the bound point itself.
        let target = jet.point + jet.du.normalized(T).unwrap() * 0.01;
        let foot = project_on_surface(&flank, target, 24, T).unwrap();
        assert_relative_eq!(foot.parameters.0, ub, epsilon = 1e-12);
        assert_relative_eq!(foot.parameters.1, v, epsilon = 1e-5);
        assert!(foot.distance < 0.0101, "{} off", foot.distance);
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod oriented_bound_tests {
    use super::*;
    use crate::{make_box, make_cylinder};
    use approx::assert_relative_eq;
    use ogeom_math::Transform;

    const T: Tolerances = Tolerances::millimetres();

    fn fine() -> ogeom_mesh::Deflection {
        ogeom_mesh::Deflection {
            chord: 0.01,
            ..ogeom_mesh::Deflection::default()
        }
    }

    #[test]
    fn an_oriented_box_around_a_box_is_that_box() {
        let mut model = Model::new();
        let size = (2.0, 5.0, 1.0);
        let built = make_box(&mut model, Frame::WORLD, size, T).unwrap();
        let obb = oriented_bounds(&model, &built.shape, fine(), T).unwrap();

        assert_relative_eq!(obb.volume(), size.0 * size.1 * size.2, epsilon = 1e-9);
        assert!(
            obb.frame.origin().distance(Point::new(1.0, 2.5, 0.5)) < 1e-9,
            "got {:?}",
            obb.frame.origin()
        );
        // The half-extents are the box's, in some order: the axes come from the
        // spread, which does not know or care which one the test calls x.
        let mut found = [obb.half_extent.x, obb.half_extent.y, obb.half_extent.z];
        found.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let mut want = [size.0 / 2.0, size.1 / 2.0, size.2 / 2.0];
        want.sort_by(|a, b| a.partial_cmp(b).unwrap());
        for (a, b) in found.iter().zip(&want) {
            assert_relative_eq!(a, b, epsilon = 1e-9);
        }
    }

    #[test]
    fn turning_a_box_turns_its_oriented_bound_with_it_and_not_its_volume() {
        // The whole point. An axis-aligned box around a rotated box grows; an
        // oriented one does not, and that difference is what makes it worth the
        // transform at every containment test.
        let mut model = Model::new();
        let built = make_box(&mut model, Frame::WORLD, (1.0, 6.0, 1.0), T).unwrap();
        let turned = crate::transformed(
            &mut model,
            &built.shape,
            Transform::rotation(
                ogeom_math::Axis::new(Point::ORIGIN, Direction::Z),
                std::f64::consts::FRAC_PI_4,
            ),
        )
        .unwrap()
        .shape;

        let obb = oriented_bounds(&model, &turned, fine(), T).unwrap();
        let aabb = shape_bounds(&model, &turned, T).unwrap();
        assert_relative_eq!(obb.volume(), 6.0, max_relative = 1e-6);
        assert!(
            aabb.volume() > obb.volume() * 1.5,
            "an axis-aligned box around a diagonal bar should be much emptier: \
             {} against {}",
            aabb.volume(),
            obb.volume()
        );
        for corner in obb.corners() {
            assert!(obb.contains(corner) || obb.to_aabb().contains(corner));
        }
    }

    #[test]
    fn a_cylinders_oriented_bound_follows_its_axis() {
        let mut model = Model::new();
        let (radius, height) = (0.5_f64, 8.0);
        let built = make_cylinder(&mut model, Frame::WORLD, radius, height, T).unwrap();
        let obb = oriented_bounds(&model, &built.shape, fine(), T).unwrap();

        // The long axis is the cylinder's own, and it is the first the spread
        // reports.
        assert!(
            obb.frame
                .x()
                .vector()
                .cross(Direction::Z.vector())
                .magnitude()
                < 1e-6,
            "the most-spread axis should be the cylinder's, got {:?}",
            obb.frame.x()
        );
        assert_relative_eq!(obb.half_extent.x, height / 2.0, max_relative = 1e-6);
    }

    #[test]
    fn a_shape_with_nothing_to_bound_says_so() {
        let mut model = Model::new();
        let vertex = model.add_point(Point::ORIGIN);
        // One point has a bound but no spread; it must not claim a frame it
        // cannot justify, and it must not fail either.
        assert!(oriented_bounds(&model, &vertex, fine(), T).is_ok());
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod deflection_tests {
    use super::*;
    use crate::make_box;
    use approx::assert_relative_eq;

    const T: Tolerances = Tolerances::millimetres();

    #[test]
    fn a_relative_deflection_follows_the_shape_it_is_for() {
        // The property that makes it worth having: the same fraction gives the
        // same *number of segments* whatever units the part was drawn in, and
        // an absolute chord does not.
        let mut model = Model::new();
        let small = make_box(&mut model, Frame::WORLD, (1.0, 1.0, 1.0), T)
            .unwrap()
            .shape;
        let large = make_box(&mut model, Frame::WORLD, (1000.0, 1000.0, 1000.0), T)
            .unwrap()
            .shape;

        let a = relative_deflection(&model, &small, 1e-3, T).unwrap();
        let b = relative_deflection(&model, &large, 1e-3, T).unwrap();
        // Not exactly a thousand: `shape_bounds` is a *guaranteed* bound, so it
        // includes each entity's tolerance, and that padding is a larger share
        // of a one-unit box than of a thousand-unit one. Which is the right
        // behaviour: the padding is really there.
        assert_relative_eq!(b.chord / a.chord, 1000.0, max_relative = 1e-3);
        assert_relative_eq!(a.chord, 3.0_f64.sqrt() * 1e-3, max_relative = 1e-3);
    }

    #[test]
    fn a_shape_with_no_extent_has_no_fraction_of_itself() {
        // A lone vertex *does* have a bound (its own tolerance), so the guard
        // cannot be about size. It is about whether there is a curve or a
        // surface for a deflection to describe.
        let mut model = Model::new();
        let vertex = model.add_point(Point::ORIGIN);
        let err = relative_deflection(&model, &vertex, 1e-3, T).unwrap_err();
        assert!(
            err.to_string().contains("no edges or faces"),
            "unexpected message: {err}"
        );

        let solid = make_box(&mut model, Frame::WORLD, (1.0, 1.0, 1.0), T)
            .unwrap()
            .shape;
        assert!(relative_deflection(&model, &solid, 0.0, T).is_err());
        assert!(relative_deflection(&model, &solid, -1.0, T).is_err());
        assert!(relative_deflection(&model, &solid, f64::NAN, T).is_err());
    }

    #[test]
    fn a_planar_face_is_bounded_by_its_wires_not_its_carrier() {
        // An imported plane declares a carrier window of kilometres; the
        // face on it spans a hand's width, and its bound must say so.
        let mut model = Model::new();
        let block = crate::make_box(
            &mut model,
            ogeom_math::Frame::WORLD,
            (8.0, 6.0, 4.0),
            Tolerances::millimetres(),
        )
        .unwrap();
        let bound = shape_bounds(&model, &block.shape, Tolerances::millimetres()).unwrap();
        let (Some(lo), Some(hi)) = (bound.low(), bound.high()) else {
            panic!("the box has a bound");
        };
        assert!(
            lo.distance(ogeom_math::Point::new(0.0, 0.0, 0.0)) < 1e-3,
            "{lo:?}"
        );
        assert!(
            hi.distance(ogeom_math::Point::new(8.0, 6.0, 4.0)) < 1e-3,
            "{hi:?}"
        );
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod surface_bound_tests {
    use super::*;
    use core::f64::consts::{PI, TAU};
    use ogeom_geom::Reversible as _;
    use ogeom_geom::{
        BSpline2d, BSplineSurface, Circle2d, ConeSurface, CurveOnSurface, CylinderSurface,
        Ellipse2d, ExtrusionSurface, Hyperbola2d, Line2d, LineCurve, Offset2d, OffsetSurface,
        PlaneSurface, RevolutionSurface, SphereSurface, TorusSurface, Trig2d, Trimmed2d,
        TrimmedSurface,
    };
    use ogeom_math::{
        Axis, Circle2, Cone, ControlGrid, Cylinder, Direction2, Ellipse2, Frame2, Hyperbola2,
        KnotVector, Plane, Sphere, Torus, Vector2, Weighted,
    };

    const T: Tolerances = Tolerances::millimetres();

    /// Whether every point `surface` evaluates to near each `(u, v)` of
    /// `at` (offsets of a few hundred ulps of the angle about it) lies in
    /// `bound`: the first that does not, if any.
    fn escaping(surface: &SurfaceGeometry, at: &[(f64, f64)], bound: &Aabb) -> Option<Point> {
        for &(u0, v0) in at {
            for i in -30..=30 {
                for j in -30..=30 {
                    let (u, v) = (u0 + f64::from(i) * 1e-11, v0 + f64::from(j) * 1e-11);
                    if let Ok(p) = surface.point_at(u, v, T)
                        && !bound.contains(p)
                    {
                        return Some(p);
                    }
                }
            }
        }
        None
    }

    /// The angles about a frame's `z` where a world axis's coordinate on a
    /// ring about it is greatest and least: `atan2(y, x)` of the frame
    /// axes' parts along it, and half a turn on.
    fn ring_extremes(frame: Frame) -> Vec<f64> {
        let mut out = Vec::new();
        for axis in [Vector::X, Vector::Y, Vector::Z] {
            let (a, b) = (frame.x().vector().dot(axis), frame.y().vector().dot(axis));
            let top = b.atan2(a);
            out.extend([top, top + PI]);
        }
        out
    }

    /// The latitudes where a world axis's coordinate on a sphere about
    /// `frame` is greatest and least, beside [`ring_extremes`].
    fn sphere_extremes(frame: Frame) -> Vec<(f64, f64)> {
        let mut out = Vec::new();
        for axis in [Vector::X, Vector::Y, Vector::Z] {
            let (a, b, c) = (
                frame.x().vector().dot(axis),
                frame.y().vector().dot(axis),
                frame.z().vector().dot(axis),
            );
            let (top, rise) = (b.atan2(a), c.atan2(a.hypot(b)));
            out.extend([(top, rise), (top + PI, -rise)]);
        }
        out
    }

    /// The frames below sit far from the origin and are tilted, so that a
    /// coordinate is summed from terms in another order than its exact box
    /// is: the points a surface evaluates to at its closed-form extremes
    /// round past that box by an ulp.
    const FAR: Point = Point::new(1e7, -3e7, 7e6);

    fn tilted(x: f64, y: f64, z: f64) -> Frame {
        Frame::about(FAR, Direction::from_coords(x, y, z, T).unwrap())
    }

    /// The `(u, v)` pairs at each of `heights` at the ring's extremes.
    fn ring_corners(frame: Frame, heights: [f64; 2]) -> Vec<(f64, f64)> {
        ring_extremes(frame)
            .into_iter()
            .flat_map(|u| heights.map(|v| (u, v)))
            .collect()
    }

    fn far_sphere() -> (SurfaceGeometry, Frame) {
        let frame = tilted(1.0, 2.0, 3.0);
        let sphere = Sphere::new(frame, 1.3, T).unwrap();
        (SurfaceGeometry::Sphere(SphereSurface::new(sphere)), frame)
    }

    #[test]
    fn a_sphere_far_out_holds_the_points_it_evaluates_to() {
        let (sphere, frame) = far_sphere();
        let bound = surface_bounds(&sphere, T).unwrap();
        assert_eq!(escaping(&sphere, &sphere_extremes(frame), &bound), None);
    }

    #[test]
    fn a_cone_far_out_holds_the_points_it_evaluates_to() {
        let frame = tilted(0.0, 3.0, 4.0);
        let cone = SurfaceGeometry::Cone(
            ConeSurface::new(Cone::new(frame, 1.3, 0.4, T).unwrap(), (-2.0, 3.0)).unwrap(),
        );
        let bound = surface_bounds(&cone, T).unwrap();
        assert_eq!(
            escaping(&cone, &ring_corners(frame, [-2.0, 3.0]), &bound),
            None
        );
    }

    /// A drum just past `2^24` on two axes, where a sum's last bit depends
    /// on the order of its terms.
    #[test]
    fn a_drum_far_out_holds_the_points_it_evaluates_to() {
        let frame = Frame::new(
            Point::new(1e7, 16_777_216.822_765, -16_777_216.780_005),
            Direction::from_coords(0.0, 0.6, 0.8, T).unwrap(),
            Direction::X,
            T,
        )
        .unwrap();
        let drum = SurfaceGeometry::Cylinder(
            CylinderSurface::new(Cylinder::new(frame, 1.3, T).unwrap(), (-2.3, 3.7)).unwrap(),
        );
        let bound = surface_bounds(&drum, T).unwrap();
        assert_eq!(
            escaping(&drum, &ring_corners(frame, [-2.3, 3.7]), &bound),
            None
        );
    }

    /// A torus far out, at the parameters where each coordinate is at its
    /// extreme. The torus's former box held these too, being loose by its
    /// minor radius wherever it was not exact; this guards the exact reach
    /// (`R s + r hypot(s, z)`) that replaced it.
    #[test]
    fn a_torus_far_out_holds_the_points_it_evaluates_to() {
        let frame = tilted(1.0, 2.0, 3.0);
        let torus =
            SurfaceGeometry::Torus(TorusSurface::new(Torus::new(frame, 2.1, 0.7, T).unwrap()));
        let bound = surface_bounds(&torus, T).unwrap();
        let mut at = Vec::new();
        for axis in [Vector::X, Vector::Y, Vector::Z] {
            let (a, b, c) = (
                frame.x().vector().dot(axis),
                frame.y().vector().dot(axis),
                frame.z().vector().dot(axis),
            );
            let (top, rise) = (b.atan2(a), c.atan2(a.hypot(b)));
            at.extend([
                (top, rise),
                (top + PI, PI - rise),
                (top, rise + PI),
                (top + PI, -rise),
            ]);
        }
        assert_eq!(escaping(&torus, &at, &bound), None);
    }

    /// A bicubic patch whose control points all have `x = 1e7`, over its
    /// whole domain and over a window: the exact patch lies in that plane,
    /// and blending equal numbers need not give them back.
    fn holds_its_rounded_points(patch: BSplineSurface) {
        let patch = SurfaceGeometry::BSpline(patch);
        let whole = surface_bounds(&patch, T).unwrap();
        let window = ((0.2, 0.7), (0.1, 0.45));
        let over = surface_bounds_over(&patch, window, T).unwrap();
        let mut rounded_off = false;
        for i in 0..=120 {
            for j in 0..=120 {
                let (u, v) = (f64::from(i) / 120.0, f64::from(j) / 120.0);
                let p = patch.point_at(u, v, T).unwrap();
                rounded_off |= p.x != 1e7;
                assert!(whole.contains(p), "{p:?} escaped {whole}");
                let inside =
                    u >= window.0.0 && u <= window.0.1 && v >= window.1.0 && v <= window.1.1;
                assert!(!inside || over.contains(p), "{p:?} escaped {over}");
            }
        }
        assert!(rounded_off, "no point rounded off the plane");
    }

    fn far_poles() -> Vec<Point> {
        (0..16)
            .map(|k| {
                let (i, j) = (f64::from(k / 4), f64::from(k % 4));
                Point::new(1e7, i * 1.7 - j * 0.3, i * j * 0.9 + j)
            })
            .collect()
    }

    #[test]
    fn a_patch_whose_poles_share_a_far_coordinate_holds_its_rounded_points() {
        let knots = || KnotVector::clamped_uniform(3, 4).unwrap();
        let grid = ControlGrid::new(far_poles(), 4, 4).unwrap();
        holds_its_rounded_points(BSplineSurface::new(knots(), knots(), &grid, T).unwrap());
    }

    #[test]
    fn a_rational_patch_whose_poles_share_a_far_coordinate_holds_its_rounded_points() {
        let knots = || KnotVector::clamped_uniform(3, 4).unwrap();
        let weighted = far_poles()
            .into_iter()
            .zip([0.5, 1.25, 2.0, 2.75, 3.5].into_iter().cycle())
            .map(|(p, w)| Weighted::new(p, w, T).unwrap())
            .collect();
        let grid = ControlGrid::new(weighted, 4, 4).unwrap();
        holds_its_rounded_points(BSplineSurface::rational(knots(), knots(), grid).unwrap());
    }

    /// A segment from `(1.3, 0.2, -1)` to `(2.1, 0.7, 3)` about `FAR`.
    fn far_segment() -> Curve {
        let at = |x: f64, y: f64, z: f64| Point::new(FAR.x + x, FAR.y + y, FAR.z + z);
        LineCurve::segment(at(1.3, 0.2, -1.0), at(2.1, 0.7, 3.0), T)
            .unwrap()
            .into()
    }

    /// The segment turned about a vertical axis far out, at the turns where
    /// each end is at its extreme along `x` or `y`: the rotation rounds.
    #[test]
    fn a_revolution_far_out_holds_the_points_it_evaluates_to() {
        let segment = far_segment();
        let (a, b) = segment.domain();
        let axis = Axis::new(FAR, Direction::Z);
        let turned = SurfaceGeometry::Revolution(Box::new(
            RevolutionSurface::new(segment.clone(), axis, TAU).unwrap(),
        ));
        let bound = surface_bounds(&turned, T).unwrap();
        let mut at = Vec::new();
        for v in [a, b] {
            let p = segment.point_at(v, T).unwrap();
            let base = (p.y - FAR.y).atan2(p.x - FAR.x);
            for quarter in 0..4 {
                at.push(((f64::from(quarter) * 0.5 * PI - base).rem_euclid(TAU), v));
            }
        }
        assert_eq!(escaping(&turned, &at, &bound), None);
    }

    /// The far sphere offset outwards: its basis's points round.
    #[test]
    fn an_offset_far_out_holds_the_points_it_evaluates_to() {
        let (sphere, frame) = far_sphere();
        let offset = SurfaceGeometry::Offset(Box::new(OffsetSurface::new(sphere, 0.45).unwrap()));
        let bound = surface_bounds(&offset, T).unwrap();
        assert_eq!(escaping(&offset, &sphere_extremes(frame), &bound), None);
    }

    /// The segment swept along a tilted direction, at its corners. A sweep
    /// adds the same rounded step to a curve and to the curve's bound, so
    /// the former box already held it; this guards the window it is now
    /// asked over.
    #[test]
    fn an_extrusion_far_out_holds_the_points_it_evaluates_to() {
        let segment = far_segment();
        let (a, b) = segment.domain();
        let direction = Direction::from_coords(1.0, 2.0, 2.0, T).unwrap();
        let swept = SurfaceGeometry::Extrusion(Box::new(
            ExtrusionSurface::over(segment, direction, (-1.5, 2.5)).unwrap(),
        ));
        let bound = surface_bounds(&swept, T).unwrap();
        let corners = [(a, -1.5), (a, 2.5), (b, -1.5), (b, 2.5)];
        assert_eq!(escaping(&swept, &corners, &bound), None);
    }

    /// The box of `points`, grown by `by`.
    fn around(points: &[Point], by: f64) -> Aabb {
        Aabb::of_points(points).expanded(by)
    }

    /// Whether `bound` holds every point `curve` evaluates to at 400 steps
    /// over `range` and lies within `within`.
    fn holds_and_within(curve: &Curve, range: (f64, f64), within: &Aabb, name: &str) {
        let bound = curve_bounds_over(curve, range, T).unwrap_or_else(|e| panic!("{name}: {e}"));
        for i in 0..=400 {
            let t = range.0 + (range.1 - range.0) * f64::from(i) / 400.0;
            let p = curve.point_at(t, T).unwrap();
            assert!(bound.contains(p), "{name}: {p:?} escaped {bound}");
        }
        let (Some(low), Some(high)) = (bound.low(), bound.high()) else {
            panic!("{name}: an empty bound");
        };
        assert!(
            within.contains(low) && within.contains(high),
            "{name}: {bound} is not within {within}"
        );
    }

    /// A curve of every kind of chart curve on a plane that runs to the
    /// ends of the world is bounded by its own stretch of the plane: the
    /// plane is `z = 0` with its chart the world's `x` and `y`, so the
    /// stretch's box is the chart curve's, worked out here in closed form.
    #[test]
    fn a_curve_of_each_chart_kind_on_an_unbounded_plane_is_bounded_by_its_stretch() {
        let plane = SurfaceGeometry::Plane(PlaneSurface::new(Plane::new(Frame::WORLD)));
        let on = |chart: PlanarCurve| -> Curve {
            Curve::OnSurface(Box::new(CurveOnSurface::new(chart, plane.clone())))
        };
        let flat = |lo: (f64, f64), hi: (f64, f64)| {
            around(
                &[Point::new(lo.0, lo.1, 0.0), Point::new(hi.0, hi.1, 0.0)],
                1e-9,
            )
        };
        let segment: PlanarCurve = Line2d::segment(Point2::new(1.0, 2.0), Point2::new(3.0, 5.0), T)
            .unwrap()
            .into();
        let length = 13.0_f64.sqrt();
        holds_and_within(
            &on(segment.clone()),
            (0.0, length),
            &flat((1.0, 2.0), (3.0, 5.0)),
            "line",
        );

        let centred = Frame2::new(Point2::new(4.0, -1.0), Direction2::X);
        let circle: PlanarCurve = Circle2d::new(Circle2::new(centred, 2.0, T).unwrap()).into();
        holds_and_within(
            &on(circle),
            (0.0, TAU),
            &flat((2.0, -3.0), (6.0, 1.0)),
            "circle",
        );

        let ellipse: PlanarCurve =
            Ellipse2d::new(Ellipse2::new(centred, 3.0, 1.5, T).unwrap()).into();
        holds_and_within(
            &on(ellipse),
            (0.0, TAU),
            &flat((1.0, -2.5), (7.0, 0.5)),
            "ellipse",
        );

        // `(4 + 2 cosh t, -1 + sinh t)` over `t` in `[-1, 1]`: within each
        // axis's amplitude times `cosh 1` of the centre.
        let hyperbola: PlanarCurve =
            Hyperbola2d::over(Hyperbola2::new(centred, 2.0, 1.0, T).unwrap(), -1.0, 1.0)
                .unwrap()
                .into();
        let c1 = 1.0_f64.cosh();
        holds_and_within(
            &on(hyperbola),
            (-1.0, 1.0),
            &flat((4.0 - 2.0 * c1, -1.0 - c1), (4.0 + 2.0 * c1, -1.0 + c1)),
            "hyperbola",
        );

        let control = vec![
            Point2::new(0.0, 0.0),
            Point2::new(1.0, 3.0),
            Point2::new(2.0, -1.0),
            Point2::new(3.0, 0.5),
        ];
        let spline: PlanarCurve =
            BSpline2d::new(KnotVector::clamped_uniform(3, 4).unwrap(), control, T)
                .unwrap()
                .into();
        holds_and_within(
            &on(spline),
            (0.0, 1.0),
            &flat((0.0, -1.0), (3.0, 3.0)),
            "spline",
        );

        // The middle of the segment, run backwards.
        let trimmed = PlanarCurve::Trimmed(Box::new(
            Trimmed2d::new(segment.clone(), 0.25 * length, 0.75 * length, T).unwrap(),
        ))
        .reversed();
        holds_and_within(
            &on(trimmed),
            (0.25 * length, 0.75 * length),
            &flat((1.5, 2.75), (2.5, 4.25)),
            "trimmed",
        );

        // The segment moved one along its left normal: within its box grown
        // by one.
        let offset = PlanarCurve::Offset(Box::new(Offset2d::new(segment, 1.0).unwrap()));
        holds_and_within(
            &on(offset),
            (0.0, length),
            &flat((0.0, 1.0), (4.0, 6.0)),
            "offset",
        );

        // `(1 + t / 2 + cos t, 2 - sin t)` over `[0, pi]`: its ends are
        // `(2, 2)` and `(pi / 2, 2)`, and the waves move it at most twice
        // their amplitudes from either.
        let trig = PlanarCurve::Trig(
            Trig2d::new(
                Point2::new(1.0, 2.0),
                Vector2::new(0.5, 0.0),
                Vector2::new(1.0, 0.0),
                Vector2::new(0.0, -1.0),
                (0.0, PI),
            )
            .unwrap(),
        );
        holds_and_within(
            &on(trig),
            (0.0, PI),
            &flat((0.5 * PI - 2.0, 0.0), (4.0, 4.0)),
            "trig",
        );
    }

    /// A short stretch of a curve on a surface of each kind is bounded by
    /// its own part of the surface, not the surface's whole bound: a line
    /// of its chart over `[0, 1]` in the height, or the parameter, a
    /// surface reaches thousands along. A sphere and a torus keep their
    /// whole bound, which is small.
    #[test]
    fn a_curve_on_each_kind_of_surface_is_bounded_by_its_stretch() {
        let chart = |from: (f64, f64), to: (f64, f64)| -> PlanarCurve {
            Line2d::segment(Point2::new(from.0, from.1), Point2::new(to.0, to.1), T)
                .unwrap()
                .into()
        };
        let bounded = |surface: SurfaceGeometry, line: PlanarCurve, within: Aabb, name: &str| {
            use ogeom_geom::Curve2d as _;
            let range = line.domain();
            let curve = Curve::OnSurface(Box::new(CurveOnSurface::new(line, surface)));
            holds_and_within(&curve, range, &within, name);
        };
        let ring = |r: f64, (h0, h1): (f64, f64)| {
            around(&[Point::new(-r, -r, h0), Point::new(r, r, h1)], 1e-9)
        };

        let plane = SurfaceGeometry::Plane(PlaneSurface::new(Plane::new(Frame::WORLD)));
        bounded(
            plane.clone(),
            chart((0.0, 0.0), (1.0, 1.0)),
            around(&[Point::ORIGIN, Point::new(1.0, 1.0, 0.0)], 1e-9),
            "plane",
        );
        let drum = SurfaceGeometry::Cylinder(
            CylinderSurface::new(Cylinder::new(Frame::WORLD, 2.0, T).unwrap(), (-1e3, 1e3))
                .unwrap(),
        );
        bounded(
            drum,
            chart((0.1, 0.0), (0.2, 1.0)),
            ring(2.0, (0.0, 1.0)),
            "drum",
        );
        let cone = SurfaceGeometry::Cone(
            ConeSurface::new(Cone::new(Frame::WORLD, 2.0, 0.3, T).unwrap(), (-1e3, 1e3)).unwrap(),
        );
        let top = 2.0 + 0.3_f64.tan();
        bounded(
            cone,
            chart((0.1, 0.0), (0.2, 1.0)),
            ring(top, (0.0, 1.0)),
            "cone",
        );
        let sphere = SurfaceGeometry::Sphere(SphereSurface::new(
            Sphere::new(Frame::WORLD, 2.0, T).unwrap(),
        ));
        bounded(
            sphere,
            chart((0.1, 0.0), (0.2, 0.5)),
            ring(2.0, (-2.0, 2.0)),
            "sphere",
        );
        let torus = SurfaceGeometry::Torus(TorusSurface::new(
            Torus::new(Frame::WORLD, 3.0, 1.0, T).unwrap(),
        ));
        bounded(
            torus,
            chart((0.1, 0.0), (0.2, 0.5)),
            ring(4.0, (-1.0, 1.0)),
            "torus",
        );

        // `(u, v) -> (1000 u, 1000 v, 0)`, bilinear.
        let corners = vec![
            Point::new(0.0, 0.0, 0.0),
            Point::new(0.0, 1e3, 0.0),
            Point::new(1e3, 0.0, 0.0),
            Point::new(1e3, 1e3, 0.0),
        ];
        let patch = SurfaceGeometry::BSpline(
            BSplineSurface::new(
                KnotVector::clamped_uniform(1, 2).unwrap(),
                KnotVector::clamped_uniform(1, 2).unwrap(),
                &ControlGrid::new(corners, 2, 2).unwrap(),
                T,
            )
            .unwrap(),
        );
        bounded(
            patch,
            chart((0.0, 0.0), (0.001, 0.001)),
            around(&[Point::ORIGIN, Point::new(1.0, 1.0, 0.0)], 1e-9),
            "patch",
        );

        let rod: Curve =
            LineCurve::segment(Point::new(2.0, 0.0, 0.0), Point::new(2.0, 0.0, 1e3), T)
                .unwrap()
                .into();
        let turned = SurfaceGeometry::Revolution(Box::new(
            RevolutionSurface::new(rod.clone(), Axis::new(Point::ORIGIN, Direction::Z), TAU)
                .unwrap(),
        ));
        // A turn is bounded by its stretch of the axis grown by its reach
        // on every side.
        bounded(
            turned,
            chart((0.1, 0.0), (0.2, 1.0)),
            ring(2.0, (-2.0, 3.0)),
            "revolution",
        );

        let floor: Curve = LineCurve::segment(Point::ORIGIN, Point::new(1e3, 0.0, 0.0), T)
            .unwrap()
            .into();
        let swept = SurfaceGeometry::Extrusion(Box::new(
            ExtrusionSurface::over(floor, Direction::Z, (0.0, 1e3)).unwrap(),
        ));
        bounded(
            swept,
            chart((0.0, 0.0), (1.0, 1.0)),
            around(&[Point::ORIGIN, Point::new(1.0, 0.0, 1.0)], 1e-9),
            "extrusion",
        );

        let lifted =
            SurfaceGeometry::Offset(Box::new(OffsetSurface::new(plane.clone(), 0.5).unwrap()));
        bounded(
            lifted,
            chart((0.0, 0.0), (1.0, 1.0)),
            // Its basis's stretch grown by the distance on every side.
            around(
                &[Point::new(-0.5, -0.5, -0.5), Point::new(1.5, 1.5, 0.5)],
                1e-9,
            ),
            "offset",
        );

        let trimmed = SurfaceGeometry::Trimmed(Box::new(
            TrimmedSurface::new(plane, (-1e3, 1e3), (-1e3, 1e3), T).unwrap(),
        ));
        bounded(
            trimmed,
            chart((0.0, 0.0), (1.0, 1.0)),
            around(&[Point::ORIGIN, Point::new(1.0, 1.0, 0.0)], 1e-9),
            "trimmed",
        );
    }
}
