//! An offset surface's derivatives are those of the surface it equals:
//! where the offset of a basis is, chart for chart, another surface the
//! vocabulary names, the two agree in point, first and second derivatives
//! at every parameter.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_core::{OgeomError, Tolerances};
use ogeom_geom::{
    BSplineSurface, CircleCurve, Curve, CylinderSurface, ExtrusionSurface, OffsetSurface,
    PlaneSurface, RevolutionSurface, Surface, SurfaceGeometry, TorusSurface, TrimmedSurface,
};
use ogeom_math::{
    Axis, Circle, ControlGrid, Cylinder, Direction, Frame, KnotVector, Plane, Point, Torus, Vector,
    Weighted,
};

const T: Tolerances = Tolerances::millimetres();
const PI: f64 = core::f64::consts::PI;

fn offset(basis: SurfaceGeometry, d: f64) -> SurfaceGeometry {
    SurfaceGeometry::Offset(Box::new(OffsetSurface::new(basis, d).unwrap()))
}

/// `offset` and `twin` agree in point and in first and second derivatives
/// at each of `at`.
fn same_jet(name: &str, offset: &SurfaceGeometry, twin: &SurfaceGeometry, at: &[(f64, f64)]) {
    for &(u, v) in at {
        let close = |a: Vector, b: Vector, what: &str| {
            let off = (a - b).magnitude();
            assert!(off < 1e-9, "{name} {what} at ({u}, {v}): {off:e}");
        };
        close(
            offset.point_at(u, v, T).unwrap().to_vector(),
            twin.point_at(u, v, T).unwrap().to_vector(),
            "point",
        );
        let (a, b) = offset.d1_at(u, v, T).unwrap();
        let (x, y) = twin.d1_at(u, v, T).unwrap();
        close(a, x, "d/du");
        close(b, y, "d/dv");
        let (a, b, c) = offset.d2_at(u, v, T).unwrap();
        let (x, y, z) = twin.d2_at(u, v, T).unwrap();
        close(a, x, "d2/du2");
        close(b, y, "d2/dudv");
        close(c, z, "d2/dv2");
    }
}

/// `offset` and `twin` agree in point and first derivatives at each of
/// `at`, and `offset`'s second derivative is refused by name: an offset of
/// an offset with no spelling, whose second derivative would need its
/// basis's fourth.
fn same_first(name: &str, offset: &SurfaceGeometry, twin: &SurfaceGeometry, at: &[(f64, f64)]) {
    for &(u, v) in at {
        let close = |a: Vector, b: Vector, what: &str| {
            let off = (a - b).magnitude();
            assert!(off < 1e-9, "{name} {what} at ({u}, {v}): {off:e}");
        };
        close(
            offset.point_at(u, v, T).unwrap().to_vector(),
            twin.point_at(u, v, T).unwrap().to_vector(),
            "point",
        );
        let (a, b) = offset.d1_at(u, v, T).unwrap();
        let (x, y) = twin.d1_at(u, v, T).unwrap();
        close(a, x, "d/du");
        close(b, y, "d/dv");
        match offset.d2_at(u, v, T) {
            Err(OgeomError::Construction(why)) => {
                assert!(why.to_string().contains("fourth"), "{name}: {why}");
            }
            other => panic!("{name}: {other:?}"),
        }
    }
}

/// A frame at `origin`, tilted off the world axes.
fn tilted(origin: Point) -> Frame {
    let z = Direction::new(Vector::new(0.3, -0.2, 1.0), T).unwrap();
    Frame::new(origin, z, Direction::X, T).unwrap()
}

/// The same frame with its `y` turned over: left-handed, so a cylinder,
/// ball or ring about it faces its axis.
fn mirrored(frame: Frame) -> Frame {
    Frame::from_axes(
        frame.origin(),
        frame.x(),
        Direction::new(-frame.y().vector(), T).unwrap(),
        frame.z(),
        T,
    )
    .unwrap()
}

const AT: [(f64, f64); 4] = [(0.3, 0.4), (1.7, -0.9), (3.9, 0.2), (5.6, 1.1)];

#[test]
fn an_offset_of_an_analytic_surface_has_its_twin_s_derivatives() {
    let frame = tilted(Point::new(1.0, -2.0, 0.5));
    let cases: Vec<(&str, SurfaceGeometry, f64)> = vec![
        (
            "plane",
            PlaneSurface::over(Plane::new(frame), (-5.0, 5.0), (-5.0, 5.0))
                .unwrap()
                .into(),
            1.5,
        ),
        (
            "drum, grown",
            CylinderSurface::new(Cylinder::new(frame, 2.0, T).unwrap(), (-3.0, 3.0))
                .unwrap()
                .into(),
            0.5,
        ),
        (
            "drum, shrunk",
            CylinderSurface::new(Cylinder::new(frame, 2.0, T).unwrap(), (-3.0, 3.0))
                .unwrap()
                .into(),
            -0.5,
        ),
        (
            "drum facing its axis",
            CylinderSurface::new(Cylinder::new(mirrored(frame), 2.0, T).unwrap(), (-3.0, 3.0))
                .unwrap()
                .into(),
            0.5,
        ),
        (
            "cone",
            ogeom_geom::ConeSurface::new(
                ogeom_math::Cone::new(frame, 2.0, 0.3, T).unwrap(),
                (-3.0, 3.0),
            )
            .unwrap()
            .into(),
            0.25,
        ),
        (
            "ball",
            ogeom_geom::SphereSurface::new(ogeom_math::Sphere::new(frame, 2.0, T).unwrap()).into(),
            -0.5,
        ),
        (
            "ball facing its centre",
            ogeom_geom::SphereSurface::new(
                ogeom_math::Sphere::new(mirrored(frame), 2.0, T).unwrap(),
            )
            .into(),
            0.5,
        ),
        (
            "ring",
            TorusSurface::new(Torus::new(frame, 5.0, 1.0, T).unwrap()).into(),
            0.5,
        ),
        (
            "ring facing its tube's circle",
            TorusSurface::new(Torus::new(mirrored(frame), 5.0, 1.0, T).unwrap()).into(),
            0.5,
        ),
    ];
    for (name, basis, d) in cases {
        let generic = offset(basis, d);
        let SurfaceGeometry::Offset(o) = &generic else {
            unreachable!()
        };
        let twin = o.analytic(T).unwrap().expect("an analytic basis");
        same_jet(name, &generic, &twin, &AT);
    }
}

/// A circle of `radius` about the world `z` axis, in the plane `z = 0`.
fn round(radius: f64) -> Curve {
    CircleCurve::new(Circle::new(Frame::WORLD, radius, T).unwrap()).into()
}

#[test]
fn an_offset_of_a_swept_surface_is_the_sweep_of_the_offset_profile() {
    // An extruded circle, its normal the circle's outward radius: the
    // offset is the larger circle extruded, angle for angle.
    let basis = ExtrusionSurface::over(round(2.0), Direction::Z, (-3.0, 3.0)).unwrap();
    let twin = ExtrusionSurface::over(round(2.5), Direction::Z, (-3.0, 3.0)).unwrap();
    let at: Vec<(f64, f64)> = AT.iter().map(|&(u, v)| (u, v * 2.0)).collect();
    same_jet(
        "extruded circle",
        &offset(basis.into(), 0.5),
        &twin.into(),
        &at,
    );
    // A circle in a plane through the axis, revolved: the offset is the
    // concentric circle revolved.
    let profile_frame =
        Frame::new(Point::new(5.0, 0.0, 0.0), Direction::Y, Direction::X, T).unwrap();
    let profile =
        |r: f64| -> Curve { CircleCurve::new(Circle::new(profile_frame, r, T).unwrap()).into() };
    let axis = Axis::new(Point::ORIGIN, Direction::Z);
    let basis: SurfaceGeometry = RevolutionSurface::over(profile(1.0), axis, (0.0, 6.0))
        .unwrap()
        .into();
    let generic = offset(basis, 0.25);
    let SurfaceGeometry::Offset(o) = &generic else {
        unreachable!()
    };
    let twin = o.analytic(T).unwrap().expect("a revolved circle");
    same_jet("revolved circle", &generic, &twin, &AT);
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

#[test]
fn an_offset_of_a_rational_drum_patch_is_the_larger_patch() {
    // The arc's points are its radius times one curve of the parameter, so
    // stepping out along the radius by d scales them to the radius plus d.
    let at = [(0.1, 0.2), (0.45, 0.5), (0.8, 0.9)];
    same_jet(
        "rational quarter drum",
        &offset(quarter_drum(5.0), 1.0),
        &quarter_drum(6.0),
        &at,
    );
}

#[test]
fn an_offset_of_a_trimmed_or_offset_drum_is_the_larger_drum() {
    let drum = |r: f64| -> SurfaceGeometry {
        CylinderSurface::new(Cylinder::new(Frame::WORLD, r, T).unwrap(), (-3.0, 3.0))
            .unwrap()
            .into()
    };
    let trimmed: SurfaceGeometry = TrimmedSurface::new(drum(2.0), (0.0, 6.0), (-3.0, 3.0), T)
        .unwrap()
        .into();
    same_jet("trimmed drum", &offset(trimmed, 0.5), &drum(2.5), &AT);
    same_jet(
        "offset of an offset drum",
        &offset(offset(drum(2.0), 0.5), 0.5),
        &drum(3.0),
        &AT,
    );
}

/// The cone of reference radius `radius` and half-angle 0.3 about `frame`,
/// over the chart heights `window`.
fn cone_over(frame: Frame, radius: f64, window: (f64, f64)) -> SurfaceGeometry {
    ogeom_geom::ConeSurface::new(
        ogeom_math::Cone::new(frame, radius, 0.3, T).unwrap(),
        window,
    )
    .unwrap()
    .into()
}

/// `frame` moved `by` along its own `z`.
fn raised(frame: Frame, by: f64) -> Frame {
    frame.with_origin(frame.origin() + frame.z().vector() * by)
}

/// Chart points over `u` from 0.3 to 6 and over `v`, clear of the window's
/// ends.
fn chart_points(v: (f64, f64)) -> Vec<(f64, f64)> {
    let mut at = Vec::new();
    for i in 0..4 {
        for j in 0..5 {
            let u = 0.3 + 1.9 * f64::from(i);
            let v = v.0 + (v.1 - v.0) * (0.1 + 0.2 * f64::from(j));
            at.push((u, v));
        }
    }
    at
}

#[test]
fn an_offset_past_a_cone_s_apex_is_the_cone_its_far_nappe_makes() {
    // Past the apex at height -2 / tan 0.3 the radius `2 + v tan 0.3` runs
    // negative and `Su x Sv` turns over with it: the offset by `d` grows
    // the far nappe away from the axis, so its chart's radius is
    // `2 - d cos 0.3` with the frame raised by `d sin 0.3`, where the
    // near nappe's would be `2 + d cos 0.3` lowered by `d sin 0.3`.
    let (sin, cos) = 0.3f64.sin_cos();
    let window = (-20.0, -10.0);
    let at = chart_points(window);
    for frame in [Frame::WORLD, tilted(Point::new(1.0, -2.0, 0.5))] {
        for d in [0.5, -0.5, 1.0] {
            let far = cone_over(frame, 2.0, window);
            let twin = cone_over(raised(frame, d * sin), d.mul_add(-cos, 2.0), window);
            let generic = offset(far.clone(), d);
            same_jet("far nappe", &generic, &twin, &at);
            let SurfaceGeometry::Offset(o) = &generic else {
                unreachable!()
            };
            let spelled = o
                .analytic(T)
                .unwrap()
                .expect("a window wholly past the apex");
            same_jet("far nappe's spelling", &spelled, &twin, &at);
            // An offset of the offset, read through its spelling.
            let half = offset(offset(far, d / 2.0), d / 2.0);
            same_jet("far nappe offset twice", &half, &twin, &at);
        }
    }
    // On a left-handed frame `Su x Sv` turns over again: the far nappe
    // shrinks towards the axis.
    let left = mirrored(Frame::WORLD);
    let twin = cone_over(raised(left, -0.5 * sin), 0.5f64.mul_add(cos, 2.0), window);
    same_jet(
        "far nappe, left-handed",
        &offset(offset(cone_over(left, 2.0, window), 0.25), 0.25),
        &twin,
        &at,
    );
}

#[test]
fn a_cone_s_window_ending_within_rounding_of_its_apex_keeps_its_nappe_s_spelling() {
    // The cone of radius 2 and half-angle 0.3 has its apex at height
    // `-2 / tan 0.3`. A window end past the apex by less than the confusion
    // along the surface is at the apex: the offset is the near nappe's
    // grown cone, or the far nappe's, and on the sliver past the apex it
    // is that cone too. Past by a millimetre the window holds both nappes
    // and the offset has no spelling.
    let (sin, cos) = 0.3f64.sin_cos();
    let apex = -2.0 / 0.3f64.tan();
    let d = 0.5;
    let near = cone_over(
        raised(Frame::WORLD, -d * sin),
        d.mul_add(cos, 2.0),
        (apex, 0.0),
    );
    let far = cone_over(
        raised(Frame::WORLD, d * sin),
        d.mul_add(-cos, 2.0),
        (-20.0, apex),
    );
    for past in [0.0, 1e-13, 1e-11, 1e-9, 1e-8] {
        for (name, window, twin, sliver) in [
            ("near", (apex - past, 0.0), &near, apex - past / 2.0),
            ("far", (-20.0, apex + past), &far, apex + past / 2.0),
        ] {
            let generic = offset(cone_over(Frame::WORLD, 2.0, window), d);
            let SurfaceGeometry::Offset(o) = &generic else {
                unreachable!()
            };
            let spelled = o
                .analytic(T)
                .unwrap()
                .unwrap_or_else(|| panic!("{name} nappe past the apex by {past:e}: no spelling"));
            let mut at = chart_points((window.0.max(-20.0), window.1.min(0.0)));
            at.retain(|&(_, v)| (v - apex).abs() > 1.0);
            same_jet(name, &spelled, twin, &at);
            same_jet(name, &generic, twin, &at);
            for u in [0.4, 2.5] {
                let got = generic.point_at(u, sliver, T).unwrap();
                let want = twin.point_at(u, apex, T).unwrap();
                let off = (got - want).magnitude();
                assert!(off < 1e-9, "{name} nappe's sliver at {u}: {off:e}");
            }
        }
    }
    for window in [(apex - 1e-3, 0.0), (-20.0, apex + 1e-3)] {
        let SurfaceGeometry::Offset(o) = offset(cone_over(Frame::WORLD, 2.0, window), d) else {
            unreachable!()
        };
        assert!(o.analytic(T).unwrap().is_none(), "{window:?}: a spelling");
    }
}

#[test]
fn an_offset_of_a_cone_over_both_nappes_is_spelled_over_a_face_s_extent() {
    // A cone read from a file spans a hundred thousand each side of its
    // reference circle. Over the whole window the offset has no spelling;
    // over the heights a face covers, on one nappe, it is that nappe's
    // grown cone, and over heights that reach both it is none.
    let (sin, cos) = 0.3f64.sin_cos();
    let apex = -2.0 / 0.3f64.tan();
    let wide = (-1e5, 1e5);
    for frame in [Frame::WORLD, tilted(Point::new(1.0, -2.0, 0.5))] {
        for d in [0.5, -0.5] {
            let SurfaceGeometry::Offset(o) = offset(cone_over(frame, 2.0, wide), d) else {
                unreachable!()
            };
            assert!(
                o.analytic(T).unwrap().is_none(),
                "a spelling over both nappes"
            );
            let near = cone_over(raised(frame, -d * sin), d.mul_add(cos, 2.0), wide);
            let far = cone_over(raised(frame, d * sin), d.mul_add(-cos, 2.0), wide);
            for (name, extent, twin) in [
                ("near", (0.0, 3.0), &near),
                ("near, from the apex", (apex, 3.0), &near),
                ("far", (-20.0, -10.0), &far),
                ("far, to the apex", (-20.0, apex), &far),
            ] {
                let spelled = o
                    .analytic_over(extent, T)
                    .unwrap()
                    .unwrap_or_else(|| panic!("{name}: no spelling"));
                let mut at = chart_points(extent);
                at.retain(|&(_, v)| (v - apex).abs() > 1.0);
                same_jet(name, &spelled, twin, &at);
            }
            for extent in [(-20.0, 3.0), (apex - 1e-3, 3.0)] {
                assert!(
                    o.analytic_over(extent, T).unwrap().is_none(),
                    "{extent:?}: a spelling over both nappes"
                );
            }
        }
    }
}

/// The torus of radii `major` and `minor` about the world `z`.
fn ring(major: f64, minor: f64) -> SurfaceGeometry {
    TorusSurface::new(Torus::new(Frame::WORLD, major, minor, T).unwrap()).into()
}

/// A circle of `radius` centred `from_axis` along `x` from the world `z`,
/// in the plane `y = 0`, revolved a full turn about `z`: its chart is the
/// torus of radii `from_axis` and `radius`.
fn revolved_circle(from_axis: f64, radius: f64) -> SurfaceGeometry {
    let frame = Frame::new(
        Point::new(from_axis, 0.0, 0.0),
        Direction::new(-Vector::Y, T).unwrap(),
        Direction::X,
        T,
    )
    .unwrap();
    let profile: Curve = CircleCurve::new(Circle::new(frame, radius, T).unwrap()).into();
    RevolutionSurface::over(profile, Axis::new(Point::ORIGIN, Direction::Z), (0.0, 6.0))
        .unwrap()
        .into()
}

#[test]
fn an_offset_whose_basis_s_normal_turns_over_has_no_spelling_and_is_the_offset_each_side() {
    let (sin, cos) = 0.3f64.sin_cos();
    let apex = -2.0 / 0.3f64.tan();
    // A cone's window passing its apex: each nappe's points offset as that
    // nappe's cone does, and no one cone is the offset at both.
    let span = cone_over(Frame::WORLD, 2.0, (-20.0, 5.0));
    let near = |d: f64| {
        cone_over(
            raised(Frame::WORLD, -d * sin),
            d.mul_add(cos, 2.0),
            (-20.0, 5.0),
        )
    };
    let far = |d: f64| {
        cone_over(
            raised(Frame::WORLD, d * sin),
            d.mul_add(-cos, 2.0),
            (-20.0, 5.0),
        )
    };
    let at_near: Vec<(f64, f64)> = chart_points((apex + 0.5, 5.0));
    let at_far: Vec<(f64, f64)> = chart_points((-20.0, apex - 0.5));
    // A spindle ring of radii 1.5 and 2 and a circle of radius 2 centred 1
    // from the axis, revolved: where the tube's distance from the axis
    // `R + r cos v` runs negative the normal turns towards the tube's
    // circle, and the tube there shrinks.
    let crossing = (2.0f64 / 3.0).acos();
    let at_out = chart_points((-crossing + 0.2, crossing - 0.2));
    let at_in = chart_points((PI - 0.5, PI + 0.5));
    // The basis, the surface its offset is on each side, and the chart
    // points of each side.
    type Twin<'a> = Box<dyn Fn(f64) -> SurfaceGeometry + 'a>;
    type Case<'a> = (
        &'a str,
        SurfaceGeometry,
        Twin<'a>,
        Twin<'a>,
        &'a [(f64, f64)],
        &'a [(f64, f64)],
    );
    let cases: Vec<Case<'_>> = vec![
        (
            "cone past its apex",
            span,
            Box::new(near),
            Box::new(far),
            &at_near,
            &at_far,
        ),
        (
            "spindle ring",
            ring(1.5, 2.0),
            Box::new(|d| ring(1.5, 2.0 + d)),
            Box::new(|d| ring(1.5, 2.0 - d)),
            &at_out,
            &at_in,
        ),
    ];
    for (name, basis, grown, shrunk, at_grown, at_shrunk) in cases {
        let once = offset(basis.clone(), 0.3);
        let SurfaceGeometry::Offset(o) = &once else {
            unreachable!()
        };
        assert!(o.analytic(T).unwrap().is_none(), "{name}: a spelling");
        same_jet(name, &once, &grown(0.3), at_grown);
        same_jet(name, &once, &shrunk(0.3), at_shrunk);
        let twice = offset(offset(basis, 0.3), 0.3);
        same_first(name, &twice, &grown(0.6), at_grown);
        same_first(name, &twice, &shrunk(0.6), at_shrunk);
    }
    // The revolved circle, on its own chart: the circles of radii 2.3 and
    // 1.7 about the same centre, revolved.
    let crossing = 0.5f64.acos() * 2.0;
    let at_out = chart_points((0.3, crossing - 0.3));
    let at_in = chart_points((PI - 0.4, PI + 0.4));
    let basis = revolved_circle(1.0, 2.0);
    let once = offset(basis.clone(), 0.3);
    let SurfaceGeometry::Offset(o) = &once else {
        unreachable!()
    };
    assert!(
        o.analytic(T).unwrap().is_none(),
        "revolved circle: a spelling"
    );
    same_jet(
        "revolved circle",
        &once,
        &revolved_circle(1.0, 2.3),
        &at_out,
    );
    same_jet("revolved circle", &once, &revolved_circle(1.0, 1.7), &at_in);
    let twice = offset(offset(basis, 0.15), 0.15);
    same_first(
        "revolved circle",
        &twice,
        &revolved_circle(1.0, 2.3),
        &at_out,
    );
    same_first(
        "revolved circle",
        &twice,
        &revolved_circle(1.0, 1.7),
        &at_in,
    );
}

#[test]
fn a_horn_ring_s_offset_is_the_ring_grown() {
    // The tube touches the axis at `v = pi` and keeps to one side of it:
    // its offset is the ring with the tube grown, read at every parameter
    // but that one point, where the basis has no normal.
    let generic = offset(ring(2.0, 2.0), 0.3);
    let SurfaceGeometry::Offset(o) = &generic else {
        unreachable!()
    };
    let twin = o.analytic(T).unwrap().expect("a ring off its axis");
    same_jet(
        "horn ring",
        &generic,
        &ring(2.0, 2.3),
        &chart_points((0.3, 2.8)),
    );
    same_jet(
        "horn ring's spelling",
        &twin,
        &ring(2.0, 2.3),
        &chart_points((0.3, 6.0)),
    );
}

/// `got` against `want`, to a billionth of `want`'s scale.
fn same_second(name: &str, got: (Vector, Vector, Vector), want: (Vector, Vector, Vector)) {
    let scale = want
        .0
        .magnitude()
        .max(want.1.magnitude())
        .max(want.2.magnitude());
    for (a, b) in [(got.0, want.0), (got.1, want.1), (got.2, want.2)] {
        let off = (a - b).magnitude();
        assert!(
            off <= 1e-9 * scale,
            "{name}: {off:e} off a scale of {scale}"
        );
    }
}

#[test]
fn an_offset_s_second_derivative_near_a_pole_is_its_twin_s_or_refused_by_name() {
    // `Su x Sv` shortens to nothing at a ball's pole, and the second
    // derivative's two divisions by its length lose every digit near one:
    // given only where its rounding is bounded small, else read off the
    // spelling. The offset by 0.6 of the ball of radius 2 is the ball of
    // radius 2.6.
    let frame = tilted(Point::new(1.0, -2.0, 0.5));
    let ball = |r: f64| -> SurfaceGeometry {
        ogeom_geom::SphereSurface::new(ogeom_math::Sphere::new(frame, r, T).unwrap()).into()
    };
    let generic = offset(ball(2.0), 0.6);
    for e in [1e-2, 1e-4, 1e-6, 1e-8, 1e-10, 0.0] {
        let v = core::f64::consts::FRAC_PI_2 - e;
        same_second(
            &format!("ball at {e:e} from its pole"),
            generic.d2_at(0.7, v, T).unwrap(),
            ball(2.6).d2_at(0.7, v, T).unwrap(),
        );
    }
    // A line from the axis revolved about it is a cone with no spelling:
    // near its apex the second derivative is the revolved line's moved by
    // the distance along its normal, or refused by name.
    let z = Axis::new(Point::ORIGIN, Direction::Z);
    let (sin, cos) = 0.3f64.sin_cos();
    let ruling = |from: Point| -> Curve {
        ogeom_geom::LineCurve::over(
            Axis::new(from, Direction::new(Vector::new(sin, 0.0, cos), T).unwrap()),
            0.0,
            5.0,
        )
        .unwrap()
        .into()
    };
    let basis: SurfaceGeometry = RevolutionSurface::over(ruling(Point::ORIGIN), z, (0.0, 6.0))
        .unwrap()
        .into();
    // `Su x Sv` at `u = 0` is `(z × r x) × (sin, 0, cos)`, which leads
    // along `(cos, 0, -sin)`: the line moved that way by the distance.
    let moved: SurfaceGeometry = RevolutionSurface::over(
        ruling(Point::new(0.5 * cos, 0.0, -0.5 * sin)),
        z,
        (0.0, 6.0),
    )
    .unwrap()
    .into();
    let generic = offset(basis, 0.5);
    let mut refused = 0;
    for e in [1e-1, 1e-3, 1e-5, 1e-7, 1e-9] {
        match generic.d2_at(0.7, e, T) {
            Ok(got) => same_second(
                &format!("revolved line at {e:e} from its apex"),
                got,
                moved.d2_at(0.7, e, T).unwrap(),
            ),
            Err(OgeomError::Construction(why)) => {
                assert!(why.to_string().contains("rounding bound"), "{why}");
                refused += 1;
            }
            Err(other) => panic!("{other}"),
        }
    }
    assert!(refused > 0, "no refusal near the apex");
    assert!(
        generic.d2_at(0.7, 1e-1, T).is_ok(),
        "refused clear of the apex"
    );
}

#[test]
fn an_offset_curve_s_second_derivative_where_its_direction_is_short_is_exact_or_refused() {
    // A circle whose tangent runs along the reference at angle 0: with the
    // reference the frame's `y`, `B' x y` is `-3 sin t (x × y)`, so the
    // offset direction is the circle's normal either side, turned over
    // across 0, each side is the circle moved along it, and its second
    // derivative is the circle's.
    let frame = Frame::new(
        Point::new(0.3, -0.2, 0.5),
        Direction::new(Vector::new(0.2, 1.0, -0.4), T).unwrap(),
        Direction::new(Vector::new(1.0, 0.0, 0.5), T).unwrap(),
        T,
    )
    .unwrap();
    let circle: Curve = CircleCurve::new(Circle::new(frame, 3.0, T).unwrap()).into();
    let generic = Curve::Offset(Box::new(
        ogeom_geom::OffsetCurve::new(circle.clone(), 0.5, frame.y()).unwrap(),
    ));
    let mut refused = 0;
    for e in [1e-1, 1e-3, 1e-5, 1e-7, 1e-9] {
        let want = ogeom_geom::Curve3d::derivatives_at(&circle, e, 2, T).unwrap()[2];
        match ogeom_geom::Curve3d::derivatives_at(&generic, e, 2, T) {
            Ok(got) => {
                let off = (got[2] - want).magnitude();
                assert!(off <= 1e-9 * want.magnitude(), "at {e:e}: {off:e}");
            }
            Err(OgeomError::Construction(why)) => {
                let why = why.to_string();
                assert!(
                    why.contains("rounding bound") || why.contains("runs along the reference"),
                    "{why}"
                );
                refused += 1;
            }
            Err(other) => panic!("{other}"),
        }
    }
    assert!(refused > 0, "no refusal where the direction shortens");
}

#[test]
fn an_offset_of_a_trim_is_the_trim_of_its_basis_s_offset_over_the_trim_s_window() {
    // A cone whose window passes its apex, trimmed to the heights from the
    // apex up: over the trim the normal keeps to the near nappe's side, so
    // the offset by 0.5 is the near nappe's grown cone over those heights,
    // read on the apex's row too, where the basis has no normal.
    let (sin, cos) = 0.3f64.sin_cos();
    let apex = -2.0 / 0.3f64.tan();
    let window = ((0.0, 2.0 * PI), (apex, 1.0));
    let trimmed: SurfaceGeometry = TrimmedSurface::new(
        cone_over(Frame::WORLD, 2.0, (-20.0, 5.0)),
        window.0,
        window.1,
        T,
    )
    .unwrap()
    .into();
    let generic = offset(trimmed, 0.5);
    let grown = cone_over(
        raised(Frame::WORLD, -0.5 * sin),
        0.5f64.mul_add(cos, 2.0),
        window.1,
    );
    let twin: SurfaceGeometry = TrimmedSurface::new(grown, window.0, window.1, T)
        .unwrap()
        .into();
    let mut at = chart_points(window.1);
    at.extend([(0.4, apex), (2.5, apex)]);
    same_jet("trimmed cone", &generic, &twin, &at);
    let SurfaceGeometry::Offset(o) = &generic else {
        unreachable!()
    };
    let spelled = o.analytic(T).unwrap().expect("a trim on the near nappe");
    same_jet("trimmed cone's spelling", &spelled, &twin, &at);
}

/// The rational octant of the ball of radius `r` about `centre`, its pole
/// at `v = 1`.
fn octant(centre: Point, r: f64) -> SurfaceGeometry {
    let s = 0.5f64.sqrt();
    let turn = [(1.0, 0.0, 1.0), (1.0, 1.0, s), (0.0, 1.0, 1.0)];
    let mut poles = Vec::new();
    for (x, y, wi) in turn {
        for (out, z, wj) in turn {
            let at = centre + Vector::new(r * out * x, r * out * y, r * z);
            poles.push(Weighted::new(at, wi * wj, T).unwrap());
        }
    }
    let knots = KnotVector::new(vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0], 2).unwrap();
    BSplineSurface::rational(knots.clone(), knots, ControlGrid::new(poles, 3, 3).unwrap())
        .unwrap()
        .into()
}

/// Whether an evaluation was refused for its rounding bound.
fn refused_by_bound(why: &OgeomError) -> bool {
    matches!(why, OgeomError::Construction(m) if m.to_string().contains("rounding bound"))
}

#[test]
fn an_offset_of_a_spline_far_out_is_its_twin_s_to_the_budget_or_refused_by_name() {
    // The offset by 0.3 of the exact octant of the unit ball is the octant
    // of the ball of radius 1.3, whose derivatives do not depend on where it
    // stands. A million out, the spline's partials are summed over its
    // controls taken relative to one of them, and the rounding bound must
    // read them as summed; towards the pole the normal's two divisions
    // magnify any rounding past the result, and the bound refuses there.
    let far = Point::new(1.141_592_6e6, -0.718_281_8e6, 0.577_215_6e6);
    let twin = octant(Point::ORIGIN, 1.3);
    let mut refused = 0;
    for (centre, at) in [
        (far, [(0.37, 0.99), (0.37, 1.0 - 1e-4), (0.37, 1.0 - 1e-6)]),
        (Point::ORIGIN, [(0.37, 0.5), (0.6, 0.2), (0.37, 0.9)]),
    ] {
        let generic = offset(octant(centre, 1.0), 0.3);
        for (u, v) in at {
            let want = twin.d2_at(u, v, T).unwrap();
            let scale = want
                .0
                .magnitude()
                .max(want.1.magnitude())
                .max(want.2.magnitude());
            match generic.d2_at(u, v, T) {
                Ok(got) => {
                    for (g, w) in [(got.0, want.0), (got.1, want.1), (got.2, want.2)] {
                        let off = (g - w).magnitude() / scale;
                        assert!(off <= 1e-8, "about {centre:?} at ({u}, {v}): {off:e}");
                    }
                }
                Err(why) if refused_by_bound(&why) && centre == far => refused += 1,
                Err(why) => panic!("about {centre:?} at ({u}, {v}): {why}"),
            }
        }
    }
    assert!(refused > 0, "no refusal a million out near the pole");
}

#[test]
fn an_offset_of_a_spline_curve_far_out_is_its_basis_s_moved_to_the_budget_or_refused() {
    use ogeom_geom::{BSpline2d, BSplineCurve, Curve2d as _, Curve3d as _, Offset2d, OffsetCurve};
    use ogeom_math::Point2;
    // A straight cubic from rest at `t = 0` (its first two control points
    // equal), `B = c + a f(t)` with `f` the cubic through 0, 0, 0.7 and 1.
    // Its offset is it moved square to `a`, so the offset's second
    // derivative is `6 a (0.7 (1 - t) - 0.4 t)` wherever it stands.
    let knots = KnotVector::new(vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0], 3).unwrap();
    let a = Vector::new(0.6, 0.8, 0.0) * 1.37;
    let second = |t: f64| 6.0 * 0.7f64.mul_add(1.0 - t, -0.4 * t);
    let mut refused = 0;
    for (c, at) in [
        (
            Vector::new(1.141_592_6e6, -0.718_281_8e6, 0.577_215_6e6),
            [0.3, 1e-1, 1e-2],
        ),
        (Vector::ZERO, [0.6, 0.3, 1e-1]),
    ] {
        let fs = [0.0, 0.0, 0.7, 1.0];
        let space: Vec<Point> = fs.iter().map(|&f| Point::ORIGIN + c + a * f).collect();
        let basis: Curve = BSplineCurve::new(knots.clone(), space, T).unwrap().into();
        let moved = OffsetCurve::new(basis, 0.5, Direction::Z).unwrap();
        let chart: Vec<Point2> = fs
            .iter()
            .map(|&f| Point2::new(a.x.mul_add(f, c.x), a.y.mul_add(f, c.y)))
            .collect();
        let flat =
            Offset2d::new(BSpline2d::new(knots.clone(), chart, T).unwrap().into(), 0.5).unwrap();
        for t in at {
            let want = a * second(t);
            let off_by = |got: Vector| (got - want).magnitude() / want.magnitude();
            for got in [
                moved.derivatives_at(t, 2, T).map(|d| d[2]),
                flat.derivatives_at(t, 2, T)
                    .map(|d| Vector::new(d[2].x, d[2].y, 0.0)),
            ] {
                match got {
                    Ok(got) => assert!(off_by(got) <= 1e-8, "from {c:?} at {t}: {:e}", off_by(got)),
                    Err(why) if refused_by_bound(&why) && c != Vector::ZERO => refused += 1,
                    Err(why) => panic!("from {c:?} at {t}: {why}"),
                }
            }
        }
    }
    assert!(refused > 0, "no refusal a million out");
}

#[test]
fn an_offset_of_a_flat_or_straight_spline_has_its_zero_second_derivative() {
    use ogeom_geom::{BSpline2d, BSplineCurve, Curve2d as _, Curve3d as _, Offset2d, OffsetCurve};
    use ogeom_math::Point2;
    // Control points evenly spaced along straight lines make a spline
    // whose points move at a constant rate: the bicubic patch 10 across in
    // a tilted plane, the cubic 10 long in space and in a chart. Each
    // offset is its basis moved square to it, so its second derivatives
    // are zero, which leaves nothing of their own size to measure rounding
    // against; the bound reads them against the basis's speed instead.
    let knots = KnotVector::new(vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0], 3).unwrap();
    let frame = tilted(Point::new(3.0, -1.0, 2.0));
    let (x, y) = (frame.x().vector(), frame.y().vector());
    let mut poles = Vec::new();
    for i in 0..4 {
        for j in 0..4 {
            let at =
                frame.origin() + x * (10.0 * f64::from(i) / 3.0) + y * (10.0 * f64::from(j) / 3.0);
            poles.push(at);
        }
    }
    let patch: SurfaceGeometry = BSplineSurface::new(
        knots.clone(),
        knots.clone(),
        &ControlGrid::new(poles, 4, 4).unwrap(),
        T,
    )
    .unwrap()
    .into();
    let flat = offset(patch, 0.5);
    let line: Vec<Point> = (0..4)
        .map(|i| frame.origin() + x * (10.0 * f64::from(i) / 3.0))
        .collect();
    let moved = OffsetCurve::new(
        BSplineCurve::new(knots.clone(), line, T).unwrap().into(),
        0.5,
        frame.z(),
    )
    .unwrap();
    let chart: Vec<Point2> = (0..4)
        .map(|i| {
            Point2::new(
                3.0 + 6.0 * f64::from(i) / 3.0,
                -1.0 + 8.0 * f64::from(i) / 3.0,
            )
        })
        .collect();
    let drawn = Offset2d::new(BSpline2d::new(knots, chart, T).unwrap().into(), 0.5).unwrap();
    for t in [0.0, 0.2, 0.5, 0.9, 1.0] {
        let (uu, uv, vv) = flat
            .d2_at(t, 1.0 - t, T)
            .unwrap_or_else(|e| panic!("patch at {t}: {e}"));
        for second in [uu, uv, vv] {
            assert!(second.magnitude() < 1e-11, "patch at {t}: {second:?}");
        }
        let d = moved
            .derivatives_at(t, 2, T)
            .unwrap_or_else(|e| panic!("curve at {t}: {e}"));
        assert!(d[2].magnitude() < 1e-11, "curve at {t}: {:?}", d[2]);
        let d = drawn
            .derivatives_at(t, 2, T)
            .unwrap_or_else(|e| panic!("chart curve at {t}: {e}"));
        assert!(
            d[2].x.hypot(d[2].y) < 1e-11,
            "chart curve at {t}: {:?}",
            d[2]
        );
    }
}
