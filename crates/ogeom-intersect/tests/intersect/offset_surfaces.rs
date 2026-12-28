//! Offset surfaces and curves in the intersector: an offset of an analytic
//! surface meets another surface in the closed form that surface would,
//! and a curve drawn on an offset of a free-form surface, or an offset of
//! an offset curve, is crossed where it crosses and missed where it
//! misses, settled with first derivatives where it carries no second.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_core::Tolerances;
use ogeom_geom::{
    BSpline2d, BSplineCurve, BSplineSurface, CircleCurve, Curve, Curve3d as _, CurveOnSurface,
    CylinderSurface, LineCurve, OffsetCurve, OffsetSurface, PlanarCurve, PlaneSurface,
    Surface as _, SurfaceGeometry, TrimmedCurve,
};
use ogeom_intersect::{
    CurveCurveOptions, IntersectOptions, SurfaceIntersection, intersect_curves, intersect_surfaces,
};
use ogeom_math::{
    Axis, Circle, ControlGrid, Cylinder, Direction, Frame, KnotVector, Plane, Point, Point2,
    Vector, Weighted,
};

const T: Tolerances = Tolerances::millimetres();

fn offset(basis: SurfaceGeometry, d: f64) -> SurfaceGeometry {
    SurfaceGeometry::Offset(Box::new(OffsetSurface::new(basis, d).unwrap()))
}

#[test]
fn an_offset_drum_meets_a_plane_through_its_axis_in_exact_rulings() {
    // The offset by 1 of the drum of radius 5 is the drum of radius 6: the
    // plane through its axis at angle 0.75 meets it in the two rulings at
    // angles 0.75 and 0.75 plus a half turn, exactly, each with its
    // chart's own straight image.
    let drum: SurfaceGeometry =
        CylinderSurface::new(Cylinder::new(Frame::WORLD, 5.0, T).unwrap(), (-50.0, 50.0))
            .unwrap()
            .into();
    let surface = offset(drum, 1.0);
    let turn: f64 = 0.75;
    let normal = Direction::new(Vector::new(-turn.sin(), turn.cos(), 0.0), T).unwrap();
    let plane: SurfaceGeometry = PlaneSurface::new(Plane::through(Point::ORIGIN, normal)).into();
    for (a, b, on_offset_first) in [(&surface, &plane, true), (&plane, &surface, false)] {
        let SurfaceIntersection::Along(sections) =
            intersect_surfaces(a, b, IntersectOptions::default(), T).unwrap()
        else {
            panic!("the drum and the plane meet along its rulings")
        };
        assert_eq!(sections.len(), 2);
        for section in &sections {
            assert!(section.exact, "a closed form");
            assert!(section.tolerance == 0.0);
            let on = if on_offset_first {
                &section.on_a
            } else {
                &section.on_b
            };
            let on = on
                .as_ref()
                .expect("the ruling's image on the offset's chart");
            let (lo, hi) = ogeom_geom::Curve3d::domain(&section.curve);
            for t in [lo, f64::midpoint(lo, hi), hi] {
                let p = ogeom_geom::Curve3d::point_at(&section.curve, t, T).unwrap();
                assert!((p.x.hypot(p.y) - 6.0).abs() < 1e-12, "{p:?}");
                let at = ogeom_geom::Curve2d::point_at(on, t, T).unwrap();
                let lifted = surface.point_at(at.x, at.y, T).unwrap();
                assert!(lifted.distance(p) < 1e-12);
            }
        }
    }
}

/// A quarter of a drum of `radius` about the world `z` axis from height 0
/// to 3, as a rational patch: the quadratic arc in `u`, a line in `v`.
fn quarter_drum(radius: f64) -> SurfaceGeometry {
    let half = core::f64::consts::FRAC_1_SQRT_2;
    let arc = [(1.0, 0.0, 1.0), (1.0, 1.0, half), (0.0, 1.0, 1.0)];
    let mut poles = Vec::new();
    for (x, y, w) in arc {
        for z in [0.0, 3.0] {
            poles.push(Weighted::new(Point::new(x * radius, y * radius, z), w, T).unwrap());
        }
    }
    let grid = ControlGrid::new(poles, 3, 2).unwrap();
    let u = KnotVector::new(vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0], 2).unwrap();
    let v = KnotVector::new(vec![0.0, 0.0, 1.0, 1.0], 1).unwrap();
    BSplineSurface::rational(u, v, grid).unwrap().into()
}

/// The chart's row at height `v` across `surface`, drawn on it.
fn row_on(surface: &SurfaceGeometry, v: f64) -> Curve {
    let knots = KnotVector::new(vec![0.0, 0.0, 1.0, 1.0], 1).unwrap();
    let row: PlanarCurve = BSpline2d::new(knots, vec![Point2::new(0.0, v), Point2::new(1.0, v)], T)
        .unwrap()
        .into();
    Curve::OnSurface(Box::new(CurveOnSurface::new(row, surface.clone())))
}

/// The ruling of the drum of radius 6 at angle 0.6, from height -1 to 4.
fn ruling() -> Curve {
    let (sin, cos) = 0.6f64.sin_cos();
    LineCurve::over(
        Axis::new(Point::new(6.0 * cos, 6.0 * sin, 0.0), Direction::Z),
        -1.0,
        4.0,
    )
    .unwrap()
    .into()
}

#[test]
fn a_curve_on_an_offset_patch_is_crossed_where_it_crosses() {
    // The offset by 1 of a rational quarter drum of radius 5 is the quarter
    // drum of radius 6: its chart row at height 0.5 is the arc at z = 1.5,
    // which the ruling at angle 0.6 crosses at (6 cos 0.6, 6 sin 0.6, 1.5).
    let row = row_on(&offset(quarter_drum(5.0), 1.0), 0.5);
    for (a, b) in [(&ruling(), &row), (&row, &ruling())] {
        let found = intersect_curves(a, b, CurveCurveOptions::default(), T).unwrap();
        assert_eq!(found.crossings.len(), 1, "{found:?}");
        let (sin, cos) = 0.6f64.sin_cos();
        let want = Point::new(6.0 * cos, 6.0 * sin, 1.5);
        assert!(found.crossings[0].point.distance(want) < 1e-7);
    }
}

/// The vertical line at angle 0.6 and distance `radius` from the world
/// `z`, from height -1 to 4.
fn vertical_at(radius: f64) -> Curve {
    let (sin, cos) = 0.6f64.sin_cos();
    LineCurve::over(
        Axis::new(Point::new(radius * cos, radius * sin, 0.0), Direction::Z),
        -1.0,
        4.0,
    )
    .unwrap()
    .into()
}

#[test]
fn a_curve_on_an_offset_of_an_offset_patch_is_crossed_or_missed_with_first_derivatives() {
    // The offset by 1 of the offset by 1 of the rational quarter drum of
    // radius 4 is the quarter drum of radius 6, its chart's row at 0.5 the
    // arc at z = 1.5: the vertical at angle 0.6 and radius 6 crosses it at
    // (6 cos 0.6, 6 sin 0.6, 1.5), and those at radius 6.05 and 6.3 pass
    // it by 0.05 and 0.3. No second derivative carries the polish there.
    let row = row_on(&offset(offset(quarter_drum(4.0), 1.0), 1.0), 0.5);
    let (sin, cos) = 0.6f64.sin_cos();
    for (radius, crossings) in [(6.0, 1), (6.05, 0), (6.3, 0)] {
        let line = vertical_at(radius);
        for (a, b) in [(&line, &row), (&row, &line)] {
            let found = intersect_curves(a, b, CurveCurveOptions::default(), T)
                .unwrap_or_else(|e| panic!("at radius {radius}: {e}"));
            assert_eq!(
                found.crossings.len(),
                crossings,
                "at radius {radius}: {found:?}"
            );
            for c in &found.crossings {
                let want = Point::new(6.0 * cos, 6.0 * sin, 1.5);
                assert!(c.point.distance(want) < 1e-7, "{c:?}");
            }
        }
    }
}

#[test]
fn an_offset_of_an_offset_circle_is_crossed_touched_or_missed_as_its_closed_form_says() {
    // The circle of radius 5 offset by 1 twice in its plane is the circle
    // of radius 7. The vertical line `x = 7 + dx` crosses it at
    // `y = ±√(49 - (7 + dx)²)` for `dx < 0`, touches it at (7, 0) for
    // `dx = 0`, and misses it by `dx` for `dx > 0`. A line just inside
    // meets it twice either side of a pair of points where the gap is
    // stationary between them; a line just outside, beyond the gap, has
    // its closest approach there. The twice offset circle has no second
    // derivative: each seed is settled with first derivatives.
    let circle: Curve = CircleCurve::new(Circle::new(Frame::WORLD, 5.0, T).unwrap()).into();
    let once = Curve::Offset(Box::new(
        OffsetCurve::new(circle, 1.0, Direction::Z).unwrap(),
    ));
    let twice = Curve::Offset(Box::new(OffsetCurve::new(once, 1.0, Direction::Z).unwrap()));
    let options = CurveCurveOptions::default();
    for dx in [-1e-3, -1e-6, 0.0, 2e-7, 1e-5, 0.05, 0.5] {
        let x: f64 = 7.0 + dx;
        let line: Curve = LineCurve::over(
            Axis::new(Point::new(x, -10.0, 0.0), Direction::Y),
            0.0,
            20.0,
        )
        .unwrap()
        .into();
        for (a, b) in [(&twice, &line), (&line, &twice)] {
            let found =
                intersect_curves(a, b, options, T).unwrap_or_else(|e| panic!("at dx {dx:e}: {e}"));
            let mut ys: Vec<f64> = found.crossings.iter().map(|c| c.point.y).collect();
            ys.sort_by(f64::total_cmp);
            if dx < 0.0 {
                let y = x.mul_add(-x, 49.0).sqrt();
                assert_eq!(ys.len(), 2, "at dx {dx:e}: {found:?}");
                for (got, want) in ys.iter().zip([-y, y]) {
                    // A crossing this shallow is placed to the gap over
                    // the slope the line meets the circle at.
                    let slack = options.gap * 7.0 / y;
                    assert!(
                        (got - want).abs() <= slack,
                        "at dx {dx:e}: {got} for {want}"
                    );
                }
            } else if dx == 0.0 {
                // One contact, its point within its stated reach of (7, 0).
                assert_eq!(ys.len(), 1, "at dx {dx:e}: {found:?}");
                let c = found.crossings[0];
                assert!(
                    c.point.distance(Point::new(7.0, 0.0, 0.0)) <= c.reach.max(1e-7),
                    "{c:?}"
                );
            } else {
                assert!(ys.is_empty(), "at dx {dx:e}: {found:?}");
            }
        }
    }
}

#[test]
fn an_offset_of_an_offset_circle_large_or_far_out_is_crossed_or_missed_as_its_closed_form_says() {
    // The circle of radius `5 s` offset by `s` twice is the circle of
    // radius `r = 7 s`. A line square to the radius at angle `a`, `r + dx`
    // from the centre, crosses it `√(r² - (r + dx)²)` either side of that
    // radius for `dx < 0` and misses it by `dx` for `dx > 0`. Far out or
    // large, the points' rounding passes any absolute stationarity bound,
    // and a miss just beyond the gap was refused as never settling. At
    // `1e8` the most rounding the points can carry passes the gap itself.
    let options = CurveCurveOptions::default();
    let far = Point::new(1.234_567e6, -0.765_432_1e6, 0.3e6);
    let farther = Point::new(0.8e8, -0.5e8, 0.3e8);
    let cases: [(Point, f64, f64, &[f64]); 6] = [
        (Point::ORIGIN, 1e3, 0.0, &[-1e-4, 1.1e-7, 2e-7, 1e-6]),
        (Point::ORIGIN, 1e3, 0.6, &[-1e-4, 2e-7, 1e-6, 1e-3]),
        (far, 1.0, 0.0, &[-1e-4, 1e-3]),
        (farther, 0.1, 0.0, &[-1e-6, 1e-3]),
        (farther, 1.0, 0.6, &[-1e-6, 1e-3]),
        (Point::ORIGIN, 1.0, 0.6, &[-1e-6, 2e-7, 1e-3]),
    ];
    for (centre, s, angle, shifts) in cases {
        let frame = Frame::new(centre, Direction::Z, Direction::X, T).unwrap();
        let circle: Curve = CircleCurve::new(Circle::new(frame, 5.0 * s, T).unwrap()).into();
        let once = Curve::Offset(Box::new(OffsetCurve::new(circle, s, Direction::Z).unwrap()));
        let twice = Curve::Offset(Box::new(OffsetCurve::new(once, s, Direction::Z).unwrap()));
        let r = 7.0 * s;
        let (sin, cos) = f64::sin_cos(angle);
        let radial = Vector::new(cos, sin, 0.0);
        let along = Vector::new(-sin, cos, 0.0);
        for &dx in shifts {
            let foot = centre + radial * (r + dx);
            let line: Curve = LineCurve::over(
                Axis::new(foot - along * (2.0 * r), Direction::new(along, T).unwrap()),
                0.0,
                4.0 * r,
            )
            .unwrap()
            .into();
            for (a, b) in [(&twice, &line), (&line, &twice)] {
                let label = format!("radius {r}, centre {centre:?}, angle {angle}, dx {dx:e}");
                let found =
                    intersect_curves(a, b, options, T).unwrap_or_else(|e| panic!("{label}: {e}"));
                assert!(found.overlaps.is_empty(), "{label}: {found:?}");
                if dx > 0.0 {
                    assert!(found.crossings.is_empty(), "{label}: {found:?}");
                    continue;
                }
                let y = (r + dx).mul_add(-(r + dx), r * r).sqrt();
                let mut offs: Vec<f64> = found
                    .crossings
                    .iter()
                    .map(|c| (c.point - foot).dot(along))
                    .collect();
                offs.sort_by(f64::total_cmp);
                assert_eq!(offs.len(), 2, "{label}: {found:?}");
                // A crossing this shallow is placed to the gap over the
                // slope the line meets the circle at.
                let slack = 4.0 * options.gap * r / y;
                for (got, want) in offs.iter().zip([-y, y]) {
                    assert!((got - want).abs() <= slack, "{label}: {got} for {want}");
                }
            }
        }
    }
    // A line inside the offset of an offset circle of radius 7000 by less
    // than the gap stays within the gap of it between its two crossings,
    // which are one contact in either order, astride the circle's seam
    // too.
    let base: Curve = CircleCurve::new(Circle::new(Frame::WORLD, 5000.0, T).unwrap()).into();
    let once = Curve::Offset(Box::new(
        OffsetCurve::new(base, 1000.0, Direction::Z).unwrap(),
    ));
    let circle = Curve::Offset(Box::new(
        OffsetCurve::new(once, 1000.0, Direction::Z).unwrap(),
    ));
    let x: f64 = 7000.0 - 5e-8;
    let line: Curve = LineCurve::over(
        Axis::new(Point::new(x, -100.0, 0.0), Direction::Y),
        0.0,
        200.0,
    )
    .unwrap()
    .into();
    let y = x.mul_add(-x, 7000.0 * 7000.0).sqrt();
    for (a, b) in [(&circle, &line), (&line, &circle)] {
        let found = intersect_curves(a, b, options, T).unwrap();
        let [contact] = found.crossings.as_slice() else {
            panic!("a contact within the gap: {found:?}");
        };
        for want in [Point::new(x, -y, 0.0), Point::new(x, y, 0.0)] {
            assert!(contact.point.distance(want) <= contact.reach, "{contact:?}");
        }
    }
    // A radial segment starting `1e-6` outside the circle of radius 7, its
    // start the stationary pair, at the end of its domain.
    let circle: Curve = CircleCurve::new(Circle::new(Frame::WORLD, 5.0, T).unwrap()).into();
    let once = Curve::Offset(Box::new(
        OffsetCurve::new(circle, 1.0, Direction::Z).unwrap(),
    ));
    let twice = Curve::Offset(Box::new(OffsetCurve::new(once, 1.0, Direction::Z).unwrap()));
    let (sin, cos) = f64::sin_cos(0.6);
    let radial = Direction::new(Vector::new(cos, sin, 0.0), T).unwrap();
    let start = Point::ORIGIN + radial.vector() * (7.0 + 1e-6);
    let segment: Curve = LineCurve::over(Axis::new(start, radial), 0.0, 3.0)
        .unwrap()
        .into();
    for (a, b) in [(&twice, &segment), (&segment, &twice)] {
        let found = intersect_curves(a, b, options, T).unwrap();
        assert!(
            found.crossings.is_empty() && found.overlaps.is_empty(),
            "{found:?}"
        );
    }
}

/// The distance from `p` to the segment from `a` to `b`, all in the plane
/// `z = 0`.
fn to_segment(p: Point, (a, b): (Point, Point)) -> f64 {
    let along = b - a;
    let f = ((p - a).dot(along) / along.dot(along)).clamp(0.0, 1.0);
    p.distance(a + along * f)
}

/// The distance between the segment `(a, b)` and the arc of radius `r`
/// about the origin from angle `0` to `1`, in the plane `z = 0`, or zero
/// where they cross. Apart, the least distance is at an end of one, or at
/// the arc's point square to the segment's line through the centre where
/// its foot falls inside the segment.
fn segment_to_arc(segment: (Point, Point), r: f64) -> f64 {
    let (a, b) = segment;
    let w = (b - a).normalized(T).unwrap();
    let on_arc = |phi: f64| (0.0..=1.0).contains(&phi.rem_euclid(std::f64::consts::TAU));
    let at = |phi: f64| Point::new(r * phi.cos(), r * phi.sin(), 0.0);
    // `|a + λ w|² = r²`: the segment's crossings of the whole circle.
    let from = a - Point::ORIGIN;
    let (half, c) = (from.dot(w), from.dot(from) - r * r);
    let disc = half.mul_add(half, -c);
    let length = a.distance(b);
    if disc >= 0.0 {
        for lambda in [-half - disc.sqrt(), -half + disc.sqrt()] {
            let q = a + w * lambda;
            if (0.0..=length).contains(&lambda) && on_arc(q.y.atan2(q.x)) {
                return 0.0;
            }
        }
    }
    let to_arc = |p: Point| {
        let phi = p.y.atan2(p.x);
        if on_arc(phi) {
            ((p - Point::ORIGIN).magnitude() - r).abs()
        } else {
            p.distance(at(0.0)).min(p.distance(at(1.0)))
        }
    };
    let mut least = to_arc(a)
        .min(to_arc(b))
        .min(to_segment(at(0.0), segment))
        .min(to_segment(at(1.0), segment));
    let normal = Vector::new(-w.y, w.x, 0.0);
    for phi in [normal.y.atan2(normal.x), (-normal.y).atan2(-normal.x)] {
        let q = at(phi);
        let lambda = (q - a).dot(w);
        if on_arc(phi) && (0.0..=length).contains(&lambda) {
            least = least.min((q - a).dot(normal).abs());
        }
    }
    least
}

#[test]
fn a_line_just_past_an_end_of_a_curve_with_no_second_derivative_is_missed() {
    // The arc of radius `5 s` from angle 0 to 1, offset by `s` twice, is
    // the arc of radius `7 s`. A nested offset has no second derivative,
    // so its crossings are settled with first derivatives. The straight
    // cubic from `(0, 1.1 s)` to `(0, 8.1 s)` with even controls, offset
    // by `s`, is the segment beside it. A segment of length `2 s` through
    // the point `δ s` past an end, turned by an angle from the curve's
    // normal there, misses the curve where its exact distance from it
    // passes the gap: the nearest pair holds the curve's parameter at its
    // end while the segment's moves. A radial segment crossing the arc `ε`
    // inside an end crosses it there.
    let options = CurveCurveOptions::default();
    let mut misses = 0;
    for s in [1e-3, 1.0, 1e3] {
        let circle: Curve = CircleCurve::new(Circle::new(Frame::WORLD, 5.0 * s, T).unwrap()).into();
        let arc: Curve = TrimmedCurve::new(circle, 0.0, 1.0, T).unwrap().into();
        let once = Curve::Offset(Box::new(OffsetCurve::new(arc, s, Direction::Z).unwrap()));
        let nested = Curve::Offset(Box::new(OffsetCurve::new(once, s, Direction::Z).unwrap()));
        let knots = KnotVector::new(vec![0., 0., 0., 0., 1., 1., 1., 1.], 3).unwrap();
        let controls = (0..4)
            .map(|i| Point::new(0.0, (7.0 * s).mul_add(f64::from(i) / 3.0, 1.1 * s), 0.0))
            .collect();
        let cubic: Curve = BSplineCurve::new(knots, controls, T).unwrap().into();
        let straight = Curve::Offset(Box::new(OffsetCurve::new(cubic, s, Direction::Z).unwrap()));
        let r = 7.0 * s;
        let (p0, p1) = (
            straight.point_at(0.0, T).unwrap(),
            straight.point_at(1.0, T).unwrap(),
        );
        // Each curve's ends, with the outward tangent and the normal there.
        let e = |phi: f64| Vector::new(phi.cos(), phi.sin(), 0.0);
        let side = Vector::new(1.0, 0.0, 0.0);
        let cases: [(&Curve, bool, Point, Vector, Vector); 4] = [
            (
                &nested,
                true,
                Point::ORIGIN + e(0.0) * r,
                -e(0.5 * std::f64::consts::PI),
                e(0.0),
            ),
            (
                &nested,
                true,
                Point::ORIGIN + e(1.0) * r,
                e(1.0 + 0.5 * std::f64::consts::PI),
                e(1.0),
            ),
            (&straight, false, p0, -Vector::new(0.0, 1.0, 0.0), side),
            (&straight, false, p1, Vector::new(0.0, 1.0, 0.0), side),
        ];
        for (curve, is_arc, end, out, normal) in cases {
            for delta in [1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1] {
                for tilt in [0.0_f64, 0.5, 1.2] {
                    let through = end + out * (delta * s);
                    let (sin, cos) = tilt.sin_cos();
                    let w = normal * cos + out * sin;
                    let (from, to) = (through - w * s, through + w * s);
                    let line: Curve = LineCurve::over(
                        Axis::new(from, Direction::new(w, T).unwrap()),
                        0.0,
                        2.0 * s,
                    )
                    .unwrap()
                    .into();
                    let apart = if is_arc {
                        segment_to_arc((from, to), r)
                    } else {
                        // Two segments apart in the plane are nearest at an end of one.
                        to_segment(p0, (from, to))
                            .min(to_segment(p1, (from, to)))
                            .min(to_segment(from, (p0, p1)))
                            .min(to_segment(to, (p0, p1)))
                    };
                    // Within twice the gap no answer is told from the other.
                    if apart <= 2.0 * options.gap {
                        continue;
                    }
                    for (a, b) in [(curve, &line), (&line, curve)] {
                        let label =
                            format!("s {s:e}, end {end:?}, past by {delta:e} s, tilt {tilt}");
                        let found = intersect_curves(a, b, options, T)
                            .unwrap_or_else(|why| panic!("{label}: {why}"));
                        assert!(
                            found.crossings.is_empty() && found.overlaps.is_empty(),
                            "{label}: {found:?}"
                        );
                        misses += 1;
                    }
                }
            }
        }
        // Crossings `ε` inside either end of the arc.
        for (end, inward) in [(0.0, 1.0), (1.0, -1.0)] {
            for epsilon in [1e-6, 1e-4 * s] {
                let phi = end + inward * epsilon / r;
                let line: Curve = LineCurve::over(
                    Axis::new(
                        Point::ORIGIN + e(phi) * (r - s),
                        Direction::new(e(phi), T).unwrap(),
                    ),
                    0.0,
                    2.0 * s,
                )
                .unwrap()
                .into();
                for (a, b) in [(&nested, &line), (&line, &nested)] {
                    let label = format!("s {s:e}, {epsilon:e} inside end {end}");
                    let found = intersect_curves(a, b, options, T)
                        .unwrap_or_else(|why| panic!("{label}: {why}"));
                    let [crossing] = found.crossings.as_slice() else {
                        panic!("{label}: {found:?}");
                    };
                    // The radial meets the arc square, so the crossing is
                    // placed to the gap.
                    let want = Point::ORIGIN + e(phi) * r;
                    assert!(
                        crossing.point.distance(want) <= options.gap + 1e-15 * r,
                        "{label}: {crossing:?}"
                    );
                }
            }
        }
    }
    assert!(misses > 300, "{misses} misses read");
}
