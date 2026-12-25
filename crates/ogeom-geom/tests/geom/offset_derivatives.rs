//! An offset surface's derivatives are those of the surface it equals:
//! where the offset of a basis is, chart for chart, another surface the
//! vocabulary names, the two agree in point, first and second derivatives
//! at every parameter.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_core::Tolerances;
use ogeom_geom::{
    BSplineSurface, CircleCurve, Curve, CylinderSurface, ExtrusionSurface, OffsetSurface,
    PlaneSurface, RevolutionSurface, Surface, SurfaceGeometry, TorusSurface, TrimmedSurface,
};
use ogeom_math::{
    Axis, Circle, ControlGrid, Cylinder, Direction, Frame, KnotVector, Plane, Point, Torus, Vector,
    Weighted,
};

const T: Tolerances = Tolerances::millimetres();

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
