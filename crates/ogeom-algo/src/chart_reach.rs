//! How far a pcurve reaches along one chart direction, decided from the
//! curve's form rather than from points along it.
//!
//! Every analytic kind is `p + q·t + a·cos t + b·sin t` in each coordinate
//! (a hyperbola with `cosh` and `sinh`), whose extremes over an interval
//! stand at its ends or where its derivative vanishes, and those roots are
//! closed-form. A B-spline lies in the hull of its control points, so a
//! piece whose hull keeps inside a bound keeps inside it; a piece whose
//! hull does not is split until it does or a point of the curve itself
//! stands past the bound.

use core::f64::consts::TAU;
use ogeom_core::Tolerances;
use ogeom_geom::{Curve2d as _, PlanarCurve};
use ogeom_math::{Point2, Weighted, bspline};

/// Whether a pcurve keeps within a bound along a chart direction.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Reach {
    /// It keeps within the bound everywhere over the range.
    Within,
    /// A point of the curve stands at this coordinate, past the bound.
    Past(f64),
    /// The form gives no bound (an offset curve).
    Unknown,
}

/// Whether `pcurve` over `range` keeps its `u` (or `v`, where `along_u` is
/// false) within `[lo, hi]`.
pub(crate) fn chart_reach(
    pcurve: &PlanarCurve,
    range: (f64, f64),
    along_u: bool,
    (lo, hi): (f64, f64),
    tol: Tolerances,
) -> Reach {
    let range = (range.0.min(range.1), range.0.max(range.1));
    if let PlanarCurve::BSpline(spline) = pcurve {
        let control = spline.control_points();
        let (a, b) = spline.knots().domain();
        let range = (range.0.max(a), range.1.min(b));
        let low = spline_past(spline.knots(), control, range, along_u, -1.0, -lo, tol);
        let high = spline_past(spline.knots(), control, range, along_u, 1.0, hi, tol);
        return match (low, high) {
            (Some(Some(past)), _) | (_, Some(Some(past))) => Reach::Past(past),
            (Some(None), Some(None)) => Reach::Within,
            _ => Reach::Unknown,
        };
    }
    let Some((min, max)) = extremes(pcurve, range, along_u) else {
        return Reach::Unknown;
    };
    if min < lo {
        Reach::Past(min)
    } else if max > hi {
        Reach::Past(max)
    } else {
        Reach::Within
    }
}

/// The least and greatest coordinate an analytic pcurve takes over `range`.
fn extremes(pcurve: &PlanarCurve, range: (f64, f64), along_u: bool) -> Option<(f64, f64)> {
    let of = |v: Point2| if along_u { v.x } else { v.y };
    let ofv = |v: ogeom_math::Vector2| if along_u { v.x } else { v.y };
    let flip = |reversed: bool, (r0, r1): (f64, f64), (d0, d1): (f64, f64)| {
        if reversed {
            (d0 + d1 - r1, d0 + d1 - r0)
        } else {
            (r0, r1)
        }
    };
    let negated = |reversed: bool, (r0, r1): (f64, f64)| {
        if reversed { (-r1, -r0) } else { (r0, r1) }
    };
    match pcurve {
        PlanarCurve::Line(line) => {
            let axis = line.axis();
            let (p, q) = (of(axis.location), ofv(axis.direction.vector()));
            Some(wave(p, q, 0.0, 0.0, range))
        }
        PlanarCurve::Circle(circle) => {
            let (c, frame) = (circle.circle(), circle.circle().frame());
            let r = c.radius();
            Some(wave(
                of(c.centre()),
                0.0,
                r * ofv(frame.x().vector()),
                r * ofv(frame.y().vector()),
                negated(circle.is_reversed(), range),
            ))
        }
        PlanarCurve::Ellipse(ellipse) => {
            let (e, frame) = (ellipse.ellipse(), ellipse.ellipse().frame());
            Some(wave(
                of(e.centre()),
                0.0,
                e.major_radius() * ofv(frame.x().vector()),
                e.minor_radius() * ofv(frame.y().vector()),
                negated(ellipse.is_reversed(), range),
            ))
        }
        PlanarCurve::Trig(trig) => Some(wave(
            of(trig.constant()),
            ofv(trig.linear()),
            ofv(trig.cosine()),
            ofv(trig.sine()),
            flip(trig.is_reversed(), range, trig.domain()),
        )),
        PlanarCurve::Hyperbola(curve) => {
            let (h, frame) = (curve.hyperbola(), curve.hyperbola().frame());
            Some(swing(
                of(h.centre()),
                h.major_radius() * ofv(frame.x().vector()),
                h.minor_radius() * ofv(frame.y().vector()),
                flip(curve.is_reversed(), range, curve.domain()),
            ))
        }
        PlanarCurve::Trimmed(trimmed) => extremes(
            trimmed.basis(),
            flip(trimmed.is_reversed(), range, trimmed.domain()),
            along_u,
        ),
        PlanarCurve::BSpline(_) | PlanarCurve::Offset(_) => None,
    }
}

/// Least and greatest of `p + q·t + a·cos t + b·sin t` over `[t0, t1]`.
///
/// Its derivative `q + r·cos(t + φ)`, with `r = |(a, b)|` and
/// `φ = atan2(a, b)`, vanishes where `cos(t + φ) = -q/r`: at most two roots
/// a turn. Over more turns than are worth listing, the enclosure of the
/// line `p + q·t` widened by `r` holds it.
fn wave(p: f64, q: f64, a: f64, b: f64, (t0, t1): (f64, f64)) -> (f64, f64) {
    let at = |t: f64| {
        let (sin, cos) = t.sin_cos();
        b.mul_add(sin, a.mul_add(cos, q.mul_add(t, p)))
    };
    let (mut lo, mut hi) = (at(t0).min(at(t1)), at(t0).max(at(t1)));
    let r = a.hypot(b);
    if r == 0.0 || q.abs() > r {
        return (lo, hi);
    }
    if t1 - t0 > 64.0 * TAU {
        let ends = (q.mul_add(t0, p), q.mul_add(t1, p));
        return (ends.0.min(ends.1) - r, ends.0.max(ends.1) + r);
    }
    let phi = a.atan2(b);
    let turn = (-q / r).clamp(-1.0, 1.0).acos();
    for root in [turn - phi, -turn - phi] {
        let mut t = root + ((t0 - root) / TAU).ceil() * TAU;
        while t <= t1 {
            let value = at(t);
            lo = lo.min(value);
            hi = hi.max(value);
            t += TAU;
        }
    }
    (lo, hi)
}

/// Least and greatest of `p + a·cosh t + b·sinh t` over `[t0, t1]`: at
/// the ends, or where `tanh t = -b/a`.
fn swing(p: f64, a: f64, b: f64, (t0, t1): (f64, f64)) -> (f64, f64) {
    let at = |t: f64| b.mul_add(t.sinh(), a.mul_add(t.cosh(), p));
    let (mut lo, mut hi) = (at(t0).min(at(t1)), at(t0).max(at(t1)));
    if b.abs() < a.abs() {
        let t = (-b / a).atanh();
        if (t0..=t1).contains(&t) {
            lo = lo.min(at(t));
            hi = hi.max(at(t));
        }
    }
    (lo, hi)
}

/// Splits allowed below a whole spline's range. Each halves a piece, and
/// the hull closes on its piece as the square of the piece's length.
const SPLITS: u32 = 40;

/// Whether `sign` times a spline's coordinate passes `bound` over `range`:
/// `Some(None)` where it never does, `Some(Some(c))` with the coordinate
/// `c` past the bound, and `None` where the spline cannot be split or
/// evaluated.
///
/// A piece whose hull keeps inside the bound is inside. Every other piece
/// is split until its hull does or one of its ends, a point of the curve,
/// does not; a piece still undecided after [`SPLITS`] counts by its hull,
/// as past.
fn spline_past(
    knots: &ogeom_math::KnotVector,
    control: &[Weighted<Point2>],
    range: (f64, f64),
    along_u: bool,
    sign: f64,
    bound: f64,
    tol: Tolerances,
) -> Option<Option<f64>> {
    let of = |w: &Weighted<Point2>| {
        let p = w.point();
        sign * if along_u { p.x } else { p.y }
    };
    let hull = |control: &[Weighted<Point2>]| control.iter().map(of).fold(f64::MIN, f64::max);
    if hull(control) <= bound {
        return Some(None);
    }
    let (a, b) = knots.domain();
    let eps = tol.parametric();
    let mut piece = (knots.clone(), control.to_vec());
    if range.0 > a + eps {
        piece = bspline::split(&piece.0, &piece.1, range.0, tol).ok()?.1;
    }
    if range.1 < b - eps {
        piece = bspline::split(&piece.0, &piece.1, range.1, tol).ok()?.0;
    }
    let mut pending = vec![(piece, 0_u32)];
    let mut worst: Option<f64> = None;
    while let Some(((knots, control), depth)) = pending.pop() {
        let top = hull(&control);
        if top <= bound {
            continue;
        }
        let (s, e) = knots.domain();
        let mut ends = f64::MIN;
        for t in [s, e] {
            let p = bspline::evaluate_rational(&knots, &control, t, tol).ok()?;
            ends = ends.max(sign * if along_u { p.x } else { p.y });
        }
        if ends > bound {
            return Some(Some(sign * ends));
        }
        if depth >= SPLITS || e - s <= 2.0 * eps {
            worst = Some(worst.map_or(top, |w: f64| w.max(top)));
            continue;
        }
        let (left, right) = bspline::split(&knots, &control, 0.5 * (s + e), tol).ok()?;
        pending.push((left, depth + 1));
        pending.push((right, depth + 1));
    }
    Some(worst.map(|w| sign * w))
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use ogeom_geom::{BSpline2d, Circle2d, Line2d, Reversible as _, Trimmed2d};
    use ogeom_math::{Circle2, Frame2, KnotVector};

    const T: Tolerances = Tolerances::millimetres();

    /// A unit circle about the origin reaches exactly `±1` in each
    /// coordinate over a whole turn, and over the quarter `[0, π/2]` its
    /// `u` runs from `0` to `1`: the extremes stand where the derivative
    /// vanishes, not where a sample happened to fall.
    #[test]
    fn a_circle_reaches_its_extremes_exactly() {
        let circle: PlanarCurve =
            Circle2d::new(Circle2::new(Frame2::WORLD, 1.0, T).unwrap()).into();
        let turn = (0.0, TAU);
        let (lo, hi) = extremes(&circle, turn, true).unwrap();
        assert!((lo + 1.0).abs() < 1e-15 && (hi - 1.0).abs() < 1e-15);
        let quarter = (0.0, core::f64::consts::FRAC_PI_2);
        let (lo, hi) = extremes(&circle, quarter, true).unwrap();
        assert!(lo.abs() < 1e-15 && (hi - 1.0).abs() < 1e-15, "({lo}, {hi})");
        let Reach::Past(top) = chart_reach(&circle, turn, false, (-1.0, 1.0 - 1e-12), T) else {
            panic!("the circle passes 1 - 1e-12");
        };
        assert!((top - 1.0).abs() < 1e-15, "{top}");
        // Reversed through a trim, the quarter is walked the other way.
        let trimmed: PlanarCurve = PlanarCurve::from(
            Trimmed2d::new(circle, 0.0, core::f64::consts::FRAC_PI_2, T).unwrap(),
        )
        .reversed();
        let (lo, hi) = extremes(&trimmed, quarter, false).unwrap();
        assert!(lo.abs() < 1e-15 && (hi - 1.0).abs() < 1e-15, "({lo}, {hi})");
    }

    /// A parabola `v = 4·t·(1 - t)` as a quadratic Bézier peaks at exactly
    /// `1` at `t = 1/2`, while its middle control point stands at `2`: the
    /// hull alone would refuse a bound the curve keeps, and the split
    /// pieces close on the peak.
    #[test]
    fn a_spline_is_held_to_its_curve_not_its_hull() {
        let knots = KnotVector::new(vec![0., 0., 0., 1., 1., 1.], 2).unwrap();
        let control = vec![
            Point2::new(0.0, 0.0),
            Point2::new(0.5, 2.0),
            Point2::new(1.0, 0.0),
        ];
        let arch: PlanarCurve = BSpline2d::new(knots, control, T).unwrap().into();
        let bound = (0.0, 1.0 + T.parametric());
        assert_eq!(
            chart_reach(&arch, (0.0, 1.0), false, bound, T),
            Reach::Within
        );
        let Reach::Past(past) = chart_reach(&arch, (0.0, 1.0), false, (0.0, 0.99), T) else {
            panic!("the arch passes 0.99");
        };
        assert!(past > 0.99 && past <= 1.0, "{past}");
        // Restricted to its rising half it never passes 1 either way.
        assert_eq!(
            chart_reach(&arch, (0.0, 0.25), false, (0.0, 0.75 + 1e-12), T),
            Reach::Within
        );
    }

    #[test]
    fn a_line_reaches_its_ends() {
        let line: PlanarCurve = Line2d::segment(Point2::new(0.0, 0.0), Point2::new(0.0, 6.0), T)
            .unwrap()
            .into();
        assert_eq!(
            chart_reach(&line, (0.0, 6.0), false, (0.0, 5.0), T),
            Reach::Past(6.0)
        );
        assert_eq!(
            chart_reach(&line, (0.0, 6.0), false, (0.0, 6.0), T),
            Reach::Within
        );
    }
}
