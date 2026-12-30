use super::*;
use crate::{BSpline2d, Circle2d, Line2d, Offset2d};
use ogeom_math::{Circle2, KnotVector};

const T: Tolerances = Tolerances::millimetres();

fn lobed() -> PlanarCurve {
    let p = Point2::new;
    let points = vec![
        p(0.2, 0.3),
        p(0.2, 0.15),
        p(-0.3, 0.15),
        p(-0.3, -0.15),
        p(0.2, -0.15),
        p(0.2, -0.3),
    ];
    let knots = vec![0.0, 0.0, 0.6, 0.606, 0.613, 0.62, 1.0, 1.0];
    BSpline2d::new(KnotVector::new(knots, 1).unwrap(), points, T)
        .unwrap()
        .into()
}

/// A span over the lobe of a degree-1 spline reaches the lobe's tip,
/// half a unit off the chord, though the span's middle and quarters
/// lie on the chord.
#[test]
fn a_lobe_between_a_spans_samples_is_beyond_its_chord() {
    let curve = lobed();
    for t in [0.625, 0.75, 0.875] {
        let q = curve.point_at(t, T).unwrap();
        assert!((q.x - 0.2).abs() < 1e-12, "the quarters stand on the chord");
    }
    assert_eq!(
        planar_within(&curve, (0.5, 1.0), ChartScales::Fixed([1.0, 1.0]), 0.49, T),
        Verdict::Beyond
    );
    // The tip is 0.5 from the chord x = 0.2, so a target past it holds.
    assert_eq!(
        planar_within(&curve, (0.5, 1.0), ChartScales::Fixed([1.0, 1.0]), 0.51, T),
        Verdict::Within
    );
    assert_eq!(planar_break(&curve, (0.5, 1.0)), Some(0.62));
    // Between two knots the piece is its chord.
    assert_eq!(
        planar_within(
            &curve,
            (0.606, 0.613),
            ChartScales::Fixed([1.0, 1.0]),
            1e-12,
            T
        ),
        Verdict::Within
    );
}

/// A circle's bound is its sagitta `r (1 - cos(theta / 2))`, to within
/// what the trapezoid's corners add.
#[test]
fn a_circle_arc_is_bounded_by_its_sagitta() {
    let circle: PlanarCurve =
        Circle2d::new(Circle2::centred(Point2::ORIGIN, 2.0, T).unwrap()).into();
    let theta: f64 = 0.4;
    let sag = 2.0 * (1.0 - (theta / 2.0).cos());
    assert_eq!(
        planar_within(
            &circle,
            (1.0, 1.0 + theta),
            ChartScales::Fixed([1.0, 1.0]),
            sag * 1.0001,
            T
        ),
        Verdict::Within
    );
    assert_eq!(
        planar_within(
            &circle,
            (1.0, 1.0 + theta),
            ChartScales::Fixed([1.0, 1.0]),
            sag * 0.999,
            T
        ),
        Verdict::Beyond
    );
    // Read at two scales the arc is an ellipse's, held by its
    // trapezoid: no farther than the larger scale's sagitta, no nearer
    // than the smaller's.
    assert_eq!(
        planar_within(
            &circle,
            (1.0, 1.0 + theta),
            ChartScales::Fixed([1.0, 1.5]),
            sag * 1.5001,
            T
        ),
        Verdict::Within
    );
    assert_eq!(
        planar_within(
            &circle,
            (1.0, 1.0 + theta),
            ChartScales::Fixed([1.0, 1.5]),
            sag * 0.999,
            T
        ),
        Verdict::Beyond
    );
}

/// An offset of a line is a line, and an offset of a degree-1 spline is
/// its pieces moved along their normals, each straight between its
/// knots.
#[test]
fn offsets_of_lines_and_straight_pieces_are_their_chords() {
    let line: PlanarCurve = Line2d::segment(Point2::ORIGIN, Point2::new(1.0, 0.0), T)
        .unwrap()
        .into();
    let shifted = PlanarCurve::Offset(Box::new(Offset2d::new(line, 0.3).unwrap()));
    assert_eq!(
        planar_within(
            &shifted,
            (0.0, 1.0),
            ChartScales::Fixed([1.0, 1.0]),
            1e-12,
            T
        ),
        Verdict::Within
    );
    let curve = lobed();
    let shifted = PlanarCurve::Offset(Box::new(Offset2d::new(curve, 0.01).unwrap()));
    assert_eq!(
        planar_within(
            &shifted,
            (0.607, 0.612),
            ChartScales::Fixed([1.0, 1.0]),
            1e-9,
            T
        ),
        Verdict::Within
    );
    assert_eq!(
        planar_within(&shifted, (0.5, 1.0), ChartScales::Fixed([1.0, 1.0]), 0.4, T),
        Verdict::Beyond
    );
}

/// The farthest a dense reading of `curve` over each span of `parameters`
/// stands from the span's chord: the oracle the hulls are checked against.
fn densest_off(curve: &PlanarCurve, parameters: &[f64]) -> f64 {
    let mut worst = 0.0_f64;
    for pair in parameters.windows(2) {
        let (a, b) = (pair[0], pair[1]);
        let (pa, pb) = (curve.point_at(a, T).unwrap(), curve.point_at(b, T).unwrap());
        let chord = Chord {
            a: p2(pa),
            b: p2(pb),
            scale: [1.0, 1.0],
        };
        for i in 1..200 {
            let t = a + (b - a) * f64::from(i) / 200.0;
            worst = worst.max(chord.distance(p2(curve.point_at(t, T).unwrap())));
        }
    }
    worst
}

/// [`densest_off`] for a curve in space.
fn densest_off_in_space(curve: &Curve, parameters: &[f64]) -> f64 {
    let mut worst = 0.0_f64;
    for pair in parameters.windows(2) {
        let (a, b) = (pair[0], pair[1]);
        let (pa, pb) = (curve.point_at(a, T).unwrap(), curve.point_at(b, T).unwrap());
        let chord = Chord {
            a: p3(pa),
            b: p3(pb),
            scale: [1.0; 3],
        };
        for i in 1..200 {
            let t = a + (b - a) * f64::from(i) / 200.0;
            worst = worst.max(chord.distance(p3(curve.point_at(t, T).unwrap())));
        }
    }
    worst
}

fn quarters((a, b): (f64, f64)) -> Vec<f64> {
    (0..=4).map(|i| a + (b - a) * f64::from(i) / 4.0).collect()
}

/// Offsets whose basis is a conic, a rational spline or a trig trace are
/// held: every span is split until its hull keeps within the target, and
/// no point of the curve between the samples then stands past it.
#[test]
fn offsets_of_conics_rational_splines_and_trig_traces_are_held_by_their_hulls() {
    use crate::{Ellipse2d, Hyperbola2d, Trig2d, Trimmed2d};
    use ogeom_math::{Ellipse2, Frame2, Hyperbola2, Vector2, Weighted};
    let pi = core::f64::consts::PI;
    let ellipse: PlanarCurve =
        Ellipse2d::new(Ellipse2::new(Frame2::WORLD, 3.0, 1.0, T).unwrap()).into();
    let hyperbola: PlanarCurve = Hyperbola2d::over(
        Hyperbola2::new(Frame2::WORLD, 2.0, 0.7, T).unwrap(),
        -1.5,
        1.5,
    )
    .unwrap()
    .into();
    let circle: PlanarCurve =
        Circle2d::new(Circle2::centred(Point2::new(1.0, -2.0), 1.0, T).unwrap()).into();
    let arc: PlanarCurve = BSpline2d::rational(
        KnotVector::new(vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0], 2).unwrap(),
        [(1.0, 0.0, 1.0), (1.0, 1.0, 0.3), (0.0, 1.0, 1.0)]
            .iter()
            .map(|&(x, y, w)| Weighted::new(Point2::new(x, y), w, T).unwrap())
            .collect(),
    )
    .unwrap()
    .into();
    let trig: PlanarCurve = Trig2d::new(
        Point2::new(0.5, 0.0),
        Vector2::new(0.2, 0.1),
        Vector2::new(2.0, 0.0),
        Vector2::new(0.0, 0.7),
        (0.0, 4.0),
    )
    .map(PlanarCurve::Trig)
    .unwrap();
    let reversed: PlanarCurve = {
        use crate::Reversible as _;
        PlanarCurve::from(Trimmed2d::new(ellipse.clone(), 0.3, 2.5, T).unwrap()).reversed()
    };
    let offset = |basis: &PlanarCurve, d: f64| -> PlanarCurve {
        PlanarCurve::Offset(Box::new(Offset2d::new(basis.clone(), d).unwrap()))
    };
    for (name, curve, range) in [
        ("ellipse out", offset(&ellipse, 0.5), (0.0, pi)),
        ("ellipse in", offset(&ellipse, -0.4), (0.0, pi)),
        ("hyperbola", offset(&hyperbola, 0.3), (-1.5, 1.5)),
        ("circle past its centre", offset(&circle, -2.5), (0.0, 5.0)),
        ("rational arc", offset(&arc, 0.2), (0.0, 1.0)),
        ("trig trace", offset(&trig, 0.1), (0.0, 4.0)),
        ("reversed trim", offset(&reversed, 0.25), reversed.domain()),
    ] {
        let target = 1e-3;
        let mut parameters = quarters(range);
        assert!(
            hold_chart_spans(&curve, &mut parameters, [1.0, 1.0], target, 4096, T),
            "{name}: not held"
        );
        let worst = densest_off(&curve, &parameters);
        assert!(worst <= target, "{name}: a point {worst} off its chord");
    }
}

/// The offset of an ellipse in space, along the normals the reference
/// direction turns its tangents to, is held as in the plane.
#[test]
fn an_offset_of_an_ellipse_in_space_is_held_by_its_hull() {
    use crate::{EllipseCurve, OffsetCurve};
    use ogeom_math::{Direction, Ellipse, Frame};
    let ellipse: Curve = EllipseCurve::new(Ellipse::new(Frame::WORLD, 3.0, 1.0, T).unwrap()).into();
    for (d, reference) in [
        (0.5, Direction::Z),
        (-0.4, Direction::Z),
        (
            0.3,
            Direction::new(ogeom_math::Vector::new(0.3, -0.2, 1.0), T).unwrap(),
        ),
    ] {
        let curve = Curve::Offset(Box::new(
            OffsetCurve::new(ellipse.clone(), d, reference).unwrap(),
        ));
        let mut parameters = quarters((0.0, core::f64::consts::PI));
        assert!(
            hold_curve_spans(&curve, &mut parameters, 1e-3, 4096, T),
            "{d}: not held"
        );
        let worst = densest_off_in_space(&curve, &parameters);
        assert!(worst <= 1e-3, "{d}: a point {worst} off its chord");
    }
}

/// A range that leaves a spline's knots by less than its evaluation
/// clamps is read as clamped, at either end, through a trim and on a
/// periodic spline in space; one past that has no hull.
#[test]
fn a_range_past_the_knots_by_rounding_is_held_as_evaluation_clamps_it() {
    use crate::{BSplineCurve, Trimmed2d};
    use ogeom_math::Point;
    let control = [(0.2, 0.3), (0.1, 0.1), (0.1, -0.1), (0.2, -0.3)];
    let knots = KnotVector::new(vec![0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0], 2).unwrap();
    let spline: PlanarCurve = BSpline2d::new(
        knots.clone(),
        control.iter().map(|&(x, y)| Point2::new(x, y)).collect(),
        T,
    )
    .unwrap()
    .into();
    let spline3: Curve = BSplineCurve::new(
        knots,
        control
            .iter()
            .map(|&(x, y)| Point::new(x, y, 0.0))
            .collect(),
        T,
    )
    .unwrap()
    .into();
    let ring: Vec<Point> = (0..6)
        .map(|i| {
            let a = core::f64::consts::TAU * f64::from(i) / 6.0;
            Point::new(a.cos(), a.sin(), 0.0)
        })
        .collect();
    let periodic: Curve = BSplineCurve::periodic(&ring, 3, T).unwrap().into();
    let (lo, hi) = periodic.domain();
    for over in [1e-11, 5e-10] {
        for range in [(-over, 1.0), (0.0, 1.0 + over)] {
            let fixed = ChartScales::Fixed([1.0, 1.0]);
            assert_eq!(
                planar_within(&spline, range, fixed, 1.0, T),
                Verdict::Within,
                "{range:?}"
            );
            let trimmed: PlanarCurve = Trimmed2d::new(spline.clone(), range.0, range.1, T)
                .unwrap()
                .into();
            assert_eq!(
                planar_within(&trimmed, range, fixed, 1.0, T),
                Verdict::Within,
                "trim {range:?}"
            );
            assert_eq!(
                space_within(&spline3, range, 1.0, T),
                Verdict::Within,
                "space {range:?}"
            );
            assert!(curve_hull(&spline3, range, T).is_some(), "hull {range:?}");
        }
        for range in [(lo - over, hi), (lo, hi + over)] {
            assert_eq!(
                space_within(&periodic, range, 10.0, T),
                Verdict::Within,
                "periodic {range:?}"
            );
        }
    }
    let fixed = ChartScales::Fixed([1.0, 1.0]);
    assert_eq!(
        planar_within(&spline, (0.0, 1.0 + 1e-3), fixed, 1.0, T),
        Verdict::Unknown
    );
}

/// A periodic spline evaluates a period over past its knots, so a range
/// running past them, or round more than once, is held by the hulls of
/// its share of each period, and a chord far off the ring is found so.
#[test]
fn a_range_round_a_periodic_spline_past_its_knots_is_held() {
    use crate::BSplineCurve;
    use ogeom_math::Point;
    let ring: Vec<Point> = (0..6)
        .map(|i| {
            let a = core::f64::consts::TAU * f64::from(i) / 6.0;
            Point::new(a.cos(), a.sin(), 0.1 * f64::from(i % 2))
        })
        .collect();
    let periodic: Curve = BSplineCurve::periodic(&ring, 3, T).unwrap().into();
    let (lo, hi) = periodic.domain();
    let period = hi - lo;
    for range in [
        (hi - 0.3 * period, hi + 0.4 * period),
        (lo - 1.5 * period, lo + 0.2 * period),
    ] {
        let hull = curve_hull(&periodic, range, T).unwrap_or_else(|| panic!("{range:?}"));
        let (mut low, mut high) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        for q in &hull {
            for (k, x) in [q.x, q.y, q.z].into_iter().enumerate() {
                low[k] = low[k].min(x);
                high[k] = high[k].max(x);
            }
        }
        for i in 0..=400 {
            let t = range.0 + (range.1 - range.0) * f64::from(i) / 400.0;
            let p = periodic.point_at(t, T).unwrap();
            for (k, x) in [p.x, p.y, p.z].into_iter().enumerate() {
                assert!(
                    x >= low[k] - 1e-12 && x <= high[k] + 1e-12,
                    "{range:?} at {t}"
                );
            }
        }
        assert_eq!(
            space_within(&periodic, range, 1e-3, T),
            Verdict::Beyond,
            "{range:?}"
        );
    }
}

/// The bound on each tangent's length over a chart box is no less than
/// the length anywhere a dense grid reads it there, on each kind of
/// surface with a bound.
#[test]
fn tangent_scales_hold_every_tangent_over_the_box() {
    use crate::{
        BSplineCurve, BSplineSurface, ConeSurface, EllipseCurve, ExtrusionSurface, OffsetSurface,
        RevolutionSurface, SphereSurface, Surface as _, TorusSurface,
    };
    use ogeom_math::{
        Axis, Cone, ControlGrid, Direction, Ellipse, Frame, Point, Sphere, Torus, Weighted,
    };
    let k = |knots: Vec<f64>, p: usize| KnotVector::new(knots, p).unwrap();
    // The plane z = 0, its chart ten times faster below u = 0.19.
    let stretched: SurfaceGeometry = BSplineSurface::new(
        k(vec![0.0, 0.0, 0.19, 1.0, 1.0], 1),
        k(vec![-1.0, -1.0, 1.0, 1.0], 1),
        &ControlGrid::new(
            vec![
                Point::new(-1.71, -1.0, 0.0),
                Point::new(-1.71, 1.0, 0.0),
                Point::new(0.19, -1.0, 0.0),
                Point::new(0.19, 1.0, 0.0),
                Point::new(1.0, -1.0, 0.0),
                Point::new(1.0, 1.0, 0.0),
            ],
            3,
            2,
        )
        .unwrap(),
        T,
    )
    .unwrap()
    .into();
    let weighted: SurfaceGeometry = BSplineSurface::rational(
        k(vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0], 2),
        k(vec![0.0, 0.0, 1.0, 1.0], 1),
        ControlGrid::new(
            [
                (0.0, 0.0, 0.0, 1.0),
                (0.0, 1.0, 0.2, 1.0),
                (1.0, 0.0, 0.5, 0.4),
                (1.0, 1.0, 0.0, 2.5),
                (2.0, 0.0, 0.1, 1.0),
                (2.0, 1.0, -0.3, 1.0),
            ]
            .iter()
            .map(|&(x, y, z, w)| Weighted::new(Point::new(x, y, z), w, T).unwrap())
            .collect(),
            3,
            2,
        )
        .unwrap(),
    )
    .unwrap()
    .into();
    let profile: Curve = BSplineCurve::new(
        k(vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0], 2),
        vec![
            Point::new(1.0, 0.0, 0.0),
            Point::new(3.0, 0.0, 1.0),
            Point::new(0.5, 0.0, 2.0),
        ],
        T,
    )
    .unwrap()
    .into();
    let axis = Axis {
        location: Point::ORIGIN,
        direction: Direction::Z,
    };
    let ellipse: Curve = EllipseCurve::new(Ellipse::new(Frame::WORLD, 3.0, 1.0, T).unwrap()).into();
    let ball: SurfaceGeometry =
        SphereSurface::new(Sphere::new(Frame::WORLD, 2.0, T).unwrap()).into();
    // A curve across the stretched patch, through its fast part, as the
    // profile of a sweep: its speed is the patch's there.
    let on_patch = || -> Curve {
        Curve::OnSurface(Box::new(crate::CurveOnSurface::new(
            PlanarCurve::Line(
                crate::Line2d::segment(Point2::new(0.02, -0.9), Point2::new(0.95, 0.8), T).unwrap(),
            ),
            stretched.clone(),
        )))
    };
    let swept_length = Point2::new(0.02, -0.9).distance(Point2::new(0.95, 0.8));
    let surfaces: Vec<(&str, SurfaceGeometry, (Point2, Point2))> = vec![
        (
            "stretched",
            stretched.clone(),
            (Point2::new(0.1, -0.5), Point2::new(0.3, 0.5)),
        ),
        (
            "rational",
            weighted.clone(),
            (Point2::new(0.2, 0.1), Point2::new(0.9, 0.7)),
        ),
        (
            "ball",
            ball.clone(),
            (Point2::new(-1.0, -0.4), Point2::new(2.0, 1.2)),
        ),
        (
            "torus",
            TorusSurface::new(Torus::new(Frame::WORLD, 3.0, 1.0, T).unwrap()).into(),
            (Point2::new(0.5, 2.0), Point2::new(1.5, 4.0)),
        ),
        (
            "cone",
            ConeSurface::new(Cone::new(Frame::WORLD, 2.0, 0.3, T).unwrap(), (-3.0, 3.0))
                .unwrap()
                .into(),
            (Point2::new(0.0, -2.0), Point2::new(1.0, 1.0)),
        ),
        (
            "revolution",
            RevolutionSurface::new(profile, axis, core::f64::consts::TAU)
                .unwrap()
                .into(),
            (Point2::new(0.3, 0.1), Point2::new(1.0, 0.9)),
        ),
        (
            "extrusion",
            ExtrusionSurface::new(
                ellipse,
                Direction::new(ogeom_math::Vector::new(0.2, 0.0, 1.0), T).unwrap(),
                2.0,
            )
            .unwrap()
            .into(),
            (Point2::new(0.5, 0.0), Point2::new(2.0, 1.5)),
        ),
        (
            "revolution of a surface curve",
            RevolutionSurface::new(
                on_patch(),
                Axis {
                    location: Point::new(0.0, 3.0, 0.0),
                    direction: Direction::X,
                },
                2.0,
            )
            .unwrap()
            .into(),
            (Point2::new(0.2, 0.0), Point2::new(1.5, swept_length)),
        ),
        (
            "extrusion of a surface curve",
            ExtrusionSurface::new(on_patch(), Direction::Z, 2.0)
                .unwrap()
                .into(),
            (Point2::new(0.0, 0.0), Point2::new(swept_length, 1.5)),
        ),
        (
            "offset ball",
            SurfaceGeometry::Offset(Box::new(OffsetSurface::new(ball, 0.3).unwrap())),
            (Point2::new(-1.0, -0.4), Point2::new(2.0, 1.2)),
        ),
        (
            "offset rational",
            SurfaceGeometry::Offset(Box::new(OffsetSurface::new(weighted, 0.2).unwrap())),
            (Point2::new(0.4, 0.3), Point2::new(0.45, 0.35)),
        ),
    ];
    for (name, surface, (lo, hi)) in surfaces {
        let bound = tangent_scales(&surface, (lo, hi), 1.0, T)
            .unwrap_or_else(|| panic!("{name}: no bound"));
        let mut most = [0.0_f64; 2];
        for i in 0..=24 {
            for j in 0..=24 {
                let u = lo.x + (hi.x - lo.x) * f64::from(i) / 24.0;
                let v = lo.y + (hi.y - lo.y) * f64::from(j) / 24.0;
                let (du, dv) = surface.d1_at(u, v, T).unwrap();
                most = [most[0].max(du.magnitude()), most[1].max(dv.magnitude())];
            }
        }
        assert!(
            most[0] <= bound[0] && most[1] <= bound[1],
            "{name}: {most:?} past {bound:?}"
        );
    }
    let bound = tangent_scales(
        &stretched,
        (Point2::new(0.1, -0.5), Point2::new(0.3, 0.5)),
        1.0,
        T,
    )
    .unwrap();
    assert!(bound[0] >= 10.0, "the stretched chart's bound {bound:?}");
}

/// A cubic patch over `[0, 1]^2` with knots at the quarters, its poles
/// raised unevenly so that its second derivatives are large.
fn knotted_patch() -> SurfaceGeometry {
    use crate::BSplineSurface;
    use ogeom_math::ControlGrid;
    let knots = KnotVector::new(
        vec![0.0, 0.0, 0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0, 1.0, 1.0],
        3,
    )
    .unwrap();
    let mut poles = Vec::new();
    for i in 0..7 {
        for j in 0..7 {
            let (u, v) = (f64::from(i) / 6.0, f64::from(j) / 6.0);
            let z = 0.6 * (3.0 * u).sin() * (2.0 * v).cos() + 0.2 * f64::from((i * j) % 3);
            poles.push(Point::new(4.0 * u, 4.0 * v, z));
        }
    }
    let grid = ControlGrid::new(poles, 7, 7).unwrap();
    BSplineSurface::new(knots.clone(), knots, &grid, T)
        .unwrap()
        .into()
}

/// A box that ends a rounding past a knot is bounded near one that ends
/// just short of it: the tangent lengths are continuous across the knot,
/// and the bound past it reads the next span's net over a millionth of
/// the domain, so within twice. Read over the sliver past the knot on its
/// own, a span of one rounding, the patch's tangent lengths came out
/// thousands of times too long, and the offset's not at all.
#[test]
fn a_box_a_rounding_past_a_knot_is_bounded_as_one_short_of_it() {
    use crate::OffsetSurface;
    let patch = knotted_patch();
    let offset = SurfaceGeometry::Offset(Box::new(OffsetSurface::new(patch.clone(), 0.5).unwrap()));
    let knot = 0.75_f64;
    let past = knot + knot * f64::EPSILON;
    assert!(past > knot);
    for surface in [&patch, &offset] {
        let read = |hi: f64| {
            tangent_scales(
                surface,
                (Point2::new(0.1, 0.7498), Point2::new(0.1, hi)),
                1.0,
                T,
            )
            .unwrap()
        };
        let (over, short) = (read(past), read(knot - 1e-9));
        for k in 0..2 {
            assert!(
                over[k] < 2.0 * short[k],
                "scales {over:?} over the knot against {short:?} short of it"
            );
        }
    }
}

/// A box that ends inside a knot span shorter than a millionth of the
/// domain, past a corner of the patch, is bounded by that span's own
/// polynomial. The patch's third and fourth rows stand 0.3 apart over the
/// span's width `d`, so it leaves the corner at `3 * 0.3 / d`; the span
/// before the corner runs at 6.
#[test]
fn a_box_ending_in_a_short_span_past_a_corner_is_bounded_by_that_span() {
    use crate::BSplineSurface;
    use ogeom_math::ControlGrid;
    let row = [
        (0.0, 0.0),
        (1.0, 0.0),
        (2.0, 0.0),
        (3.0, 0.0),
        (3.0, 0.3),
        (3.5, 1.0),
        (3.5, 2.0),
        (3.5, 3.0),
    ];
    let poles: Vec<Point> = [0.0, 1.0]
        .iter()
        .flat_map(|z| row.iter().map(|(x, y)| Point::new(*x, *y, *z)))
        .collect();
    for d in [1e-7, 4e-7, 1e-5] {
        let v = vec![
            0.0,
            0.0,
            0.0,
            0.0,
            0.5,
            0.5,
            0.5,
            0.5 + d,
            1.0,
            1.0,
            1.0,
            1.0,
        ];
        let patch: SurfaceGeometry = BSplineSurface::new(
            KnotVector::new(vec![0.0, 0.0, 1.0, 1.0], 1).unwrap(),
            KnotVector::new(v, 3).unwrap(),
            &ControlGrid::new(poles.clone(), 2, 8).unwrap(),
            T,
        )
        .unwrap()
        .into();
        for (lo, hi) in [(0.3, 0.5 + d / 2.0), (0.5 + d / 100.0, 0.7)] {
            let scales =
                tangent_scales(&patch, (Point2::new(0.2, lo), Point2::new(0.8, hi)), 1.0, T)
                    .unwrap();
            // A hundredth of the span in, the speed is within a tenth.
            assert!(
                scales[1] >= 0.9 * 0.9 / d,
                "d {d:e} box {lo}..{hi}: {scales:?} against {:e}",
                0.9 / d
            );
        }
    }
}

/// A polyline swept along z folds along the rulings over its corners and
/// nowhere else; a smooth quadratic profile through the same points does
/// not fold at all.
#[test]
fn a_swept_polyline_creases_along_its_corners_rulings_only() {
    let points = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (2.0, 1.0)]
        .map(|(x, y)| Point::new(x, y, 0.0))
        .to_vec();
    let corners = KnotVector::new(vec![0.0, 0.0, 0.25, 0.5, 1.0, 1.0], 1).unwrap();
    let smooth = KnotVector::new(vec![0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0], 2).unwrap();
    let swept = |knots: KnotVector| -> SurfaceGeometry {
        let profile: Curve = crate::BSplineCurve::new(knots, points.clone(), T)
            .unwrap()
            .into();
        crate::ExtrusionSurface::over(profile, ogeom_math::Direction::Z, (0.0, 1.0))
            .unwrap()
            .into()
    };
    let folded = swept(corners);
    let reach = (1e-9, 1e-9);
    assert!(near_crease(&folded, (0.25, 0.5), reach));
    assert!(near_crease(&folded, (0.5 + 5e-10, 0.3), reach));
    assert!(!near_crease(&folded, (0.25 + 1e-6, 0.5), reach));
    assert!(!near_crease(&folded, (0.75, 0.5), reach));
    assert!(!near_crease(&swept(smooth), (0.5, 0.5), reach));
}
