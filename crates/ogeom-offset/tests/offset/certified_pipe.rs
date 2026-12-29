//! Closed forms for the motion of a marked corner, not just the centre
//! of a section (which would be insensitive to all the frame laws).
#![allow(clippy::unwrap_used, reason = "test fixtures and construction results")]

use ogeom_algo::{
    check, make_edge, make_edge_between, make_face_with_pcurves, make_natural_face, make_polygon,
    make_vertex, make_wire, placed_edge_curve, volume_properties,
};
use ogeom_core::{OgeomError, Tolerances};
use ogeom_geom::{
    BSpline2d, BSplineCurve, CircleCurve, Curve, Curve2d as _, Curve3d as _, CurveOnSurface,
    CylinderSurface, HelixCurve, LineCurve, PlaneSurface, Reversible as _, SurfaceGeometry,
    TrimmedCurve,
};
use ogeom_math::{
    Axis, Circle, Cylinder, Direction, Frame, KnotVector, Plane, Point, Point2, Vector,
};
use ogeom_offset::{
    CertifiedPipe, PipeLaw, SpineLaw, make_pipe_shell_certified, make_pipe_shell_law,
};
use ogeom_topo::{
    EdgeRepr, FaceData, Filter, Location, Model, Orientation, Shape, ShapeType, explore,
};
use std::f64::consts::{FRAC_PI_2, PI, TAU};

const T: Tolerances = Tolerances::millimetres();
// Ten nanometres on millimetre-size sections, well clear of vertex confusion.
const FIT: f64 = 1e-5;

fn edge(m: &mut Model, c: Curve) -> Shape {
    let d = c.domain();
    make_edge(m, c, d, T).unwrap().shape
}

fn flag(m: &mut Model, at: Point, x: Vector, y: Vector) -> Shape {
    make_polygon(
        m,
        &[at + x * 0.4, at + x * 0.4 + y * 0.2, at + y * 0.2, at],
        true,
        T,
    )
    .unwrap()
    .shape
}

fn rail(m: &Model, shape: &Shape, at: Point, end: Point) -> Curve {
    let diagnosis = check(m, shape, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    sheet_rail(m, shape, at, end)
}

/// The edge from `at` to `end`, of a sheet that bounds no volume.
fn sheet_rail(m: &Model, shape: &Shape, at: Point, end: Point) -> Curve {
    explore(m, shape, Filter::OfType(ShapeType::Edge))
        .unwrap()
        .into_iter()
        .filter_map(|e| placed_edge_curve(m, &e, T).unwrap())
        .find(|(c, (a, b))| {
            c.point_at(*a, T).unwrap().distance(at) <= FIT
                && c.point_at(*b, T).unwrap().distance(end) <= FIT
        })
        .unwrap()
        .0
}

fn cylinder() -> SurfaceGeometry {
    CylinderSurface::new(Cylinder::new(Frame::WORLD, 5.0, T).unwrap(), (0.0, 12.0))
        .unwrap()
        .into()
}

#[test]
fn cylinder_normal_carries_a_radial_corner_on_a_coaxial_helix() {
    let mut m = Model::new();
    let spine = edge(
        &mut m,
        HelixCurve::new(Frame::WORLD, 5.0, TAU, 1.25)
            .unwrap()
            .into(),
    );
    let s = cylinder();
    let face = make_natural_face(&mut m, s.clone()).unwrap().shape;
    let profile = flag(
        &mut m,
        Point::new(5.0, 0.0, 0.0),
        Vector::X,
        Vector::new(0.0, 1.0, -5.0) / 26.0_f64.sqrt(),
    );
    let exact = |u: f64| {
        let a = 1.25 * TAU * u;
        Point::new(5.4 * a.cos(), 5.4 * a.sin(), a)
    };
    for law in [PipeLaw::SurfaceNormal(&s), PipeLaw::FaceNormal(&face)] {
        let built = make_pipe_shell_law(&mut m, &profile, &spine, law, FIT, T).unwrap();
        let c = rail(&m, &built.shape, exact(0.0), exact(1.0));
        for u in [0.13, 0.47, 0.85] {
            assert!(c.point_at(u, T).unwrap().distance(exact(u)) <= FIT);
        }
    }
}

#[test]
fn a_variable_pitch_chart_trace_keeps_its_radial_axis_when_walked_backwards() {
    let mut m = Model::new();
    let support = cylinder();
    // u(t) = t, v(t) = t². At the far end the downhill tangent is
    // -(5 azimuth + 2 Z), so 2 azimuth - 5 Z is square to it.
    let uv = BSpline2d::new(
        KnotVector::new(vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0], 2).unwrap(),
        vec![
            Point2::new(0.0, 0.0),
            Point2::new(0.5, 0.0),
            Point2::new(1.0, 1.0),
        ],
        T,
    )
    .unwrap();
    let c = CurveOnSurface::new(uv.into(), support.clone());
    let spine = edge(&mut m, Curve::OnSurface(Box::new(c))).reversed();
    let (s, c) = 1.0_f64.sin_cos();
    let profile = flag(
        &mut m,
        Point::new(5.0 * c, 5.0 * s, 1.0),
        Vector::new(c, s, 0.0),
        Vector::new(-2.0 * s, 2.0 * c, -5.0) / 29.0_f64.sqrt(),
    );
    let pipe = make_pipe_shell_certified(
        &mut m,
        &profile,
        &spine,
        &PipeLaw::SurfaceNormal(&support),
        &SpineLaw::Linear(0.0),
        FIT,
        T,
    )
    .unwrap();
    let exact = |t: f64| Point::new(5.4 * t.cos(), 5.4 * t.sin(), t * t);
    let path = rail(&m, &pipe.built.shape, exact(1.0), exact(0.0));
    assert!(pipe.error <= FIT);
    assert!(path.point_at(0.7, T).unwrap().distance(exact(0.3)) <= pipe.error);
}

fn quadratic(m: &mut Model, p: [Point; 3]) -> Shape {
    let k = KnotVector::new(vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0], 2).unwrap();
    edge(m, BSplineCurve::new(k, p.to_vec(), T).unwrap().into())
}

#[test]
fn fixed_binormal_and_planar_transport_follow_the_normal_of_a_parabola() {
    let mut m = Model::new();
    let spine = quadratic(
        &mut m,
        [
            Point::ORIGIN,
            Point::new(3.0, 0.0, 0.0),
            Point::new(6.0, 3.0, 0.0),
        ],
    );
    let profile = flag(&mut m, Point::ORIGIN, Vector::Y, Vector::Z);
    // C(u)=(6u,3u²,0). Its left unit normal has zero spin about C'.
    let exact = |u: f64| {
        Point::new(6.0 * u, 3.0 * u * u, 0.0) + Vector::new(-u, 1.0, 0.0) * (0.4 / u.hypot(1.0))
    };
    let plane = PlaneSurface::new(Plane::new(Frame::WORLD)).into();
    for law in [
        PipeLaw::SurfaceNormal(&plane),
        PipeLaw::Binormal(Direction::Z),
        PipeLaw::RotationMinimizing,
    ] {
        let pipe = make_pipe_shell_certified(
            &mut m,
            &profile,
            &spine,
            &law,
            &SpineLaw::Linear(0.0),
            FIT,
            T,
        )
        .unwrap();
        assert!(pipe.error <= FIT);
        let c = rail(&m, &pipe.built.shape, exact(0.0), exact(1.0));
        for u in [0.17, 0.5, 0.67] {
            assert!(c.point_at(u, T).unwrap().distance(exact(u)) <= pipe.error);
        }
    }
}

#[test]
fn twist_adds_to_the_closed_form_rotation_minimizing_helix_angle() {
    let mut m = Model::new();
    let spine = edge(
        &mut m,
        HelixCurve::new(Frame::WORLD, 5.0, TAU, 0.5).unwrap().into(),
    );
    let profile = flag(
        &mut m,
        Point::new(5.0, 0.0, 0.0),
        Vector::X,
        Vector::new(0.0, 1.0, -5.0) / 26.0_f64.sqrt(),
    );
    for (law, mid, end) in [
        (SpineLaw::Linear(PI), FRAC_PI_2, PI),
        (
            SpineLaw::Through(vec![(0.5, 0.25), (1.0, -0.5)]),
            0.25,
            -0.5,
        ),
    ] {
        let pipe = make_pipe_shell_certified(
            &mut m,
            &profile,
            &spine,
            &PipeLaw::RotationMinimizing,
            &law,
            FIT,
            T,
        )
        .unwrap();
        // Integrated torsion of (5 cos a, 5 sin a, a) is a/sqrt(26).
        let exact = |a: f64, turn: f64| {
            let (s, c) = a.sin_cos();
            let (sin, cos) = (turn - a / 26.0_f64.sqrt()).sin_cos();
            Point::new(5.0 * c, 5.0 * s, a)
                + Vector::new(c, s, 0.0) * (0.4 * cos)
                + Vector::new(-s, c, -5.0) * (0.4 * sin / 26.0_f64.sqrt())
        };
        let c = rail(&m, &pipe.built.shape, exact(0.0, 0.0), exact(PI, end));
        assert!(pipe.error <= FIT);
        assert!(c.point_at(0.5, T).unwrap().distance(exact(FRAC_PI_2, mid)) <= pipe.error);
    }
}

fn disc(m: &mut Model, f: Frame, r: f64) -> Shape {
    let rim = edge(m, CircleCurve::new(Circle::new(f, r, T).unwrap()).into());
    make_face_with_pcurves(m, PlaneSurface::new(Plane::new(f)).into(), &[vec![rim]], T)
        .unwrap()
        .shape
}

#[test]
fn cylinder_normal_closes_a_full_circle_as_an_exact_torus() {
    let mut m = Model::new();
    let circle = CircleCurve::new(Circle::new(Frame::WORLD, 5.0, T).unwrap());
    let spine = edge(&mut m, circle.into());
    let f = Frame::new(Point::new(5.0, 0.0, 0.0), Direction::Y, Direction::X, T).unwrap();
    let profile = disc(&mut m, f, 0.5);
    let pipe = make_pipe_shell_certified(
        &mut m,
        &profile,
        &spine,
        &PipeLaw::SurfaceNormal(&cylinder()),
        &SpineLaw::Linear(0.0),
        FIT,
        T,
    )
    .unwrap();
    // Exact: only the disc's own rim, closed to a few ulps of its radius.
    assert!(pipe.error <= 4.0 * f64::EPSILON * 0.5, "{}", pipe.error);
    let diagnosis = check(&m, &pipe.built.shape, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    let volume = volume_properties(&m, &pipe.built.shape, ogeom_mesh::Deflection::default(), T)
        .unwrap()
        .mass;
    let exact = TAU * 5.0 * PI * 0.5_f64.powi(2);
    // Area times centroid travel. Only quadrature roundoff on analytic walls.
    assert!(
        (volume - exact).abs() < 1e-10 * exact,
        "{volume} != {exact}"
    );
}

#[test]
fn a_twisted_disc_still_revolves_exactly_and_obeys_pappus() {
    let mut m = Model::new();
    let arc = CircleCurve::new(Circle::new(Frame::WORLD, 5.0, T).unwrap());
    let spine = make_edge(&mut m, arc.into(), (0.0, FRAC_PI_2), T)
        .unwrap()
        .shape;
    let f = Frame::new(Point::new(5.0, 0.0, 0.0), Direction::Y, Direction::X, T).unwrap();
    let profile = disc(&mut m, f, 0.5);
    let pipe = make_pipe_shell_certified(
        &mut m,
        &profile,
        &spine,
        &PipeLaw::Binormal(Direction::Z),
        &SpineLaw::Linear(1.7),
        FIT,
        T,
    )
    .unwrap();
    assert!(pipe.error <= 4.0 * f64::EPSILON * 0.5, "{}", pipe.error);
    let volume = volume_properties(&m, &pipe.built.shape, ogeom_mesh::Deflection::default(), T)
        .unwrap()
        .mass;
    let exact = PI * 0.25 * 5.0 * FRAC_PI_2;
    // Analytic torus segment: allow only accumulated quadrature roundoff.
    assert!(
        (volume - exact).abs() < 1e-10 * exact,
        "{volume} != {exact}"
    );
}

#[test]
fn a_fitted_disc_follows_the_parabola_arc_length() {
    let mut m = Model::new();
    let spine = quadratic(
        &mut m,
        [
            Point::ORIGIN,
            Point::new(3.0, 0.0, 0.0),
            Point::new(6.0, 3.0, 0.0),
        ],
    );
    let f = Frame::new(Point::ORIGIN, Direction::X, Direction::Y, T).unwrap();
    let profile = disc(&mut m, f, 0.5);
    let pipe = make_pipe_shell_certified(
        &mut m,
        &profile,
        &spine,
        &PipeLaw::Binormal(Direction::Z),
        &SpineLaw::Linear(0.0),
        FIT,
        T,
    )
    .unwrap();
    let diagnosis = check(&m, &pipe.built.shape, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    let volume = volume_properties(&m, &pipe.built.shape, ogeom_mesh::Deflection::default(), T)
        .unwrap()
        .mass;
    let length = 3.0 * (2.0_f64.sqrt() + 1.0_f64.asinh());
    // A tube with the radius displaced both ways by FIT brackets the
    // volume, with the same ends. Allow a second such band for integration.
    assert!(
        (volume - PI * 0.25 * length).abs() < 2.0 * TAU * length * FIT,
        "{volume}"
    );
}

#[test]
fn rejects_interior_singularities_departure_and_overlapping_turns_by_name() {
    let mut m = Model::new();
    let flag = flag(&mut m, Point::ORIGIN, Vector::Y, Vector::Z);
    let spine = quadratic(
        &mut m,
        [
            Point::ORIGIN,
            Point::new(3.0, 0.0, 0.0),
            Point::new(6.0, 3.0, 0.0),
        ],
    );
    // Parallel only at share 0.371 of the parameter interval, not at a knot.
    let b = Direction::new(Vector::new(1.0, 0.371, 0.0), T).unwrap();
    let err = make_pipe_shell_certified(
        &mut m,
        &flag,
        &spine,
        &PipeLaw::Binormal(b),
        &SpineLaw::Linear(0.0),
        FIT,
        T,
    )
    .unwrap_err();
    assert!(
        matches!(err, OgeomError::Construction(_))
            && err.to_string().contains("parallel to binormal"),
        "{err}"
    );
    let plane = PlaneSurface::new(Plane::new(Frame::WORLD)).into();
    let off = quadratic(
        &mut m,
        [
            Point::ORIGIN,
            Point::new(3.0, 0.0, 1.0),
            Point::new(6.0, 0.0, 0.0),
        ],
    );
    let err = make_pipe_shell_law(&mut m, &flag, &off, PipeLaw::SurfaceNormal(&plane), FIT, T)
        .unwrap_err();
    assert!(
        matches!(err, OgeomError::Construction(_))
            && err.to_string().contains("leaves the support"),
        "{err}"
    );
    let helix = edge(
        &mut m,
        HelixCurve::new(Frame::WORLD, 5.0, 0.2, 2.0).unwrap().into(),
    );
    let f = Frame::new(
        Point::new(5.0, 0.0, 0.0),
        Direction::new(Vector::new(0.0, 5.0, 0.2 / TAU), T).unwrap(),
        Direction::X,
        T,
    )
    .unwrap();
    let profile = disc(&mut m, f, 0.5);
    let err = make_pipe_shell_law(
        &mut m,
        &profile,
        &helix,
        PipeLaw::SurfaceNormal(&cylinder()),
        FIT,
        T,
    )
    .unwrap_err();
    assert!(
        matches!(err, OgeomError::Construction(_)) && err.to_string().contains("self-intersection"),
        "{err}"
    );
}

fn volume(m: &Model, shape: &Shape) -> f64 {
    let diagnosis = check(m, shape, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    volume_properties(m, shape, ogeom_mesh::Deflection::default(), T)
        .unwrap()
        .mass
}

fn line(m: &mut Model, length: f64) -> Shape {
    let axis = Axis::new(Point::ORIGIN, Direction::X);
    make_edge(m, LineCurve::new(axis).into(), (0.0, length), T)
        .unwrap()
        .shape
}

fn parabola(m: &mut Model) -> Shape {
    quadratic(
        m,
        [
            Point::ORIGIN,
            Point::new(3.0, 0.0, 0.0),
            Point::new(6.0, 3.0, 0.0),
        ],
    )
}

/// The parabola (6u, 3u², 0) on [0, 1].
fn parabola_length() -> f64 {
    3.0 * (2.0_f64.sqrt() + 1.0_f64.asinh())
}

/// A square of half side `h` about `(0, c)` in the plane x = 0, anticlockwise
/// about +X when `ccw`.
fn square(m: &mut Model, c: f64, h: f64, ccw: bool) -> Vec<Shape> {
    let at = |y: f64, z: f64| Point::new(0.0, y, c + z);
    let mut corners = vec![at(-h, -h), at(h, -h), at(h, h), at(-h, h)];
    if !ccw {
        corners.reverse();
    }
    let w = make_polygon(m, &corners, true, T).unwrap().shape;
    m.ordered_children_of(&w).unwrap()
}

fn holed(m: &mut Model, rings: &[Vec<Shape>]) -> OgeomResult<Shape> {
    let f = Frame::new(Point::ORIGIN, Direction::X, Direction::Y, T).unwrap();
    Ok(make_face_with_pcurves(m, PlaneSurface::new(Plane::new(f)).into(), rings, T)?.shape)
}

type OgeomResult<V> = Result<V, OgeomError>;

fn certified(
    m: &mut Model,
    profile: &Shape,
    spine: &Shape,
    law: &PipeLaw<'_>,
    twist: f64,
    tolerance: f64,
) -> OgeomResult<CertifiedPipe> {
    make_pipe_shell_certified(
        m,
        profile,
        spine,
        law,
        &SpineLaw::Linear(twist),
        tolerance,
        T,
    )
}

#[test]
fn a_reversed_holed_profile_sweeps_the_forward_solid() {
    let mut m = Model::new();
    let outer = square(&mut m, 0.0, 1.0, true);
    let hole = square(&mut m, 0.0, 0.3, false);
    let face = holed(&mut m, &[outer, hole]).unwrap();
    let area = 4.0 - 0.36;
    let perimeter = 8.0 + 2.4;
    let plane: SurfaceGeometry = PlaneSurface::new(Plane::new(Frame::WORLD)).into();
    let bend = parabola(&mut m);
    let straight = line(&mut m, 5.0);
    // The section is centred on the spine, so Pappus gives area times
    // length for the plane bend as well as for the screw (Cavalieri).
    for (spine, law, twist, length) in [
        (
            &bend,
            PipeLaw::SurfaceNormal(&plane),
            0.0,
            parabola_length(),
        ),
        (&straight, PipeLaw::RotationMinimizing, 1.0, 5.0),
        (&straight, PipeLaw::RotationMinimizing, 0.0, 5.0),
    ] {
        let exact = area * length;
        let mut volumes = Vec::new();
        for profile in [face.clone(), face.reversed()] {
            let pipe = certified(&mut m, &profile, spine, &law, twist, FIT).unwrap();
            assert!(pipe.error <= FIT);
            let v = volume(&m, &pipe.built.shape);
            // Walls within the error of the exact ones, ends within it too.
            let band = 2.0 * (perimeter * length + area) * pipe.error;
            assert!((v - exact).abs() <= band + 1e-10 * exact, "{v} != {exact}");
            volumes.push(v);
        }
        assert!(
            (volumes[0] - volumes[1]).abs() <= 1e-10 * exact,
            "{volumes:?}"
        );
    }
}

/// Each edge's pcurve on `face`, walked the way the wire walks it.
fn walked(m: &Model, face: &Shape) -> Vec<(Point2, Point2)> {
    let surface = m.node(face).unwrap().data().as_face().unwrap().surface;
    let mut out = Vec::new();
    for wire in m.children_of(face).unwrap() {
        for e in m.ordered_children_of(&wire).unwrap() {
            let data = m.node(&e).unwrap().data().as_edge().unwrap();
            let back = e.orientation() == Orientation::Reversed;
            let (curve, range) = match data.pcurve_for(surface, e.location()).unwrap() {
                EdgeRepr::PCurve { curve, range, .. } => (*curve, *range),
                EdgeRepr::Seam {
                    forward,
                    reversed,
                    range,
                    ..
                } => (if back { *reversed } else { *forward }, *range),
                other => panic!("{other:?}"),
            };
            let c = m.geometry().pcurve(curve).unwrap();
            let (a, b) = (
                c.point_at(range.0, T).unwrap(),
                c.point_at(range.1, T).unwrap(),
            );
            out.push(if back { (b, a) } else { (a, b) });
        }
    }
    out
}

#[test]
fn a_fitted_ring_wall_walks_its_seam_on_both_sides() {
    let mut m = Model::new();
    let plane: SurfaceGeometry = PlaneSurface::new(Plane::new(Frame::WORLD)).into();
    let spine = parabola(&mut m);
    let f = Frame::new(Point::ORIGIN, Direction::X, Direction::Y, T).unwrap();
    let profile = disc(&mut m, f, 0.5);
    let pipe = certified(
        &mut m,
        &profile,
        &spine,
        &PipeLaw::SurfaceNormal(&plane),
        0.0,
        FIT,
    )
    .unwrap();
    volume(&m, &pipe.built.shape);
    let walls: Vec<_> = explore(&m, &pipe.built.shape, Filter::OfType(ShapeType::Face))
        .unwrap()
        .into_iter()
        .filter(|f| {
            let id = m.node(f).unwrap().data().as_face().unwrap().surface;
            matches!(m.geometry().surface(id), Some(SurfaceGeometry::BSpline(_)))
        })
        .collect();
    assert_eq!(walls.len(), 1);
    let walk = walked(&m, &walls[0]);
    assert_eq!(walk.len(), 4);
    // Rows and columns of the chart: the joins are exact.
    for (i, &(_, end)) in walk.iter().enumerate() {
        let next = walk[(i + 1) % walk.len()].0;
        assert!((end - next).magnitude() <= 1e-12, "{walk:?}");
    }
}

#[test]
fn the_start_plane_offset_counts_against_the_tolerance() {
    let mut m = Model::new();
    let straight = line(&mut m, 5.0);
    let bend = parabola(&mut m);
    let rmf = PipeLaw::RotationMinimizing;
    // Off the start plane by 5e-8 along the spine, inside vertex confusion.
    let shifted = flag(&mut m, Point::new(5e-8, 0.0, 0.0), Vector::Y, Vector::Z);
    for (spine, tolerance) in [(&straight, 1e-9), (&bend, 1e-8)] {
        let err = certified(&mut m, &shifted, spine, &rmf, 0.0, tolerance).unwrap_err();
        assert!(
            matches!(err, OgeomError::Construction(_)) && err.to_string().contains("start plane"),
            "{err}"
        );
    }
    let pipe = certified(&mut m, &shifted, &straight, &rmf, 0.0, FIT).unwrap();
    assert!(pipe.error >= 5e-8 * (1.0 - 1e-6) && pipe.error <= FIT);
    // Tilted by 1e-7 rad: the far corner stands 4e-8 off the plane. A line
    // and a parabola both fit it and report that much.
    let theta = 1e-7_f64;
    let tilted = flag(
        &mut m,
        Point::ORIGIN,
        Vector::new(theta.sin(), theta.cos(), 0.0),
        Vector::Z,
    );
    for spine in [&straight, &bend] {
        let pipe = certified(&mut m, &tilted, spine, &rmf, 0.0, 1e-4).unwrap();
        assert!(pipe.error >= 0.4 * theta.sin() * (1.0 - 1e-6) && pipe.error <= 1e-4);
        volume(&m, &pipe.built.shape);
    }
}

#[test]
fn rejects_holes_that_cross_or_leave_the_outer_ring() {
    let mut m = Model::new();
    let spine = parabola(&mut m);
    let plane: SurfaceGeometry = PlaneSurface::new(Plane::new(Frame::WORLD)).into();
    let law = PipeLaw::SurfaceNormal(&plane);
    let outer = square(&mut m, 0.0, 0.5, true);
    // Across the top side, wholly above it, two holes crossing and two nested.
    let crossing = square(&mut m, 0.5, 0.2, false);
    let outside = square(&mut m, 0.9, 0.2, false);
    let left = square(&mut m, 0.0, 0.2, false);
    let overlapping = square(&mut m, 0.1, 0.2, false);
    let big = square(&mut m, 0.0, 0.3, false);
    let small = square(&mut m, 0.0, 0.1, false);
    for (rings, says) in [
        (vec![outer.clone(), crossing], "touch or cross"),
        (vec![outer.clone(), outside], "outside its outer ring"),
        (vec![outer.clone(), left, overlapping], "touch or cross"),
        (
            vec![outer, big, small],
            "holes of the sweep profile overlap",
        ),
    ] {
        let face = holed(&mut m, &rings).unwrap();
        let err = certified(&mut m, &face, &spine, &law, 0.0, FIT).unwrap_err();
        assert!(
            matches!(err, OgeomError::Construction(_)) && err.to_string().contains(says),
            "{err}"
        );
    }
}

#[test]
fn rejects_trims_that_do_not_bound_the_spine() {
    let mut m = Model::new();
    let spine = parabola(&mut m);
    let profile = flag(&mut m, Point::ORIGIN, Vector::Y, Vector::Z);
    let plane = m
        .geometry_mut()
        .add_surface(PlaneSurface::new(Plane::new(Frame::WORLD)).into());
    let rectangle = |m: &mut Model, closed: bool| {
        let mut corners = vec![
            Point::new(-1.0, 4.0, 0.0),
            Point::new(-1.0, -1.0, 0.0),
            Point::new(7.0, -1.0, 0.0),
            Point::new(7.0, 4.0, 0.0),
        ];
        if !closed {
            // Three sides, the top one missing; the spine ends at y = 3.
            corners[0].y = 1.0;
            corners[3].y = 1.0;
        }
        let wire = make_polygon(m, &corners, closed, T).unwrap().shape;
        m.add_face(FaceData::new(plane, Location::identity()), &[wire])
            .unwrap()
    };
    let closed = rectangle(&mut m, true);
    for face in [closed.clone(), closed.reversed()] {
        certified(
            &mut m,
            &profile,
            &spine,
            &PipeLaw::FaceNormal(&face),
            0.0,
            FIT,
        )
        .unwrap();
    }
    let open = rectangle(&mut m, false);
    let err = certified(
        &mut m,
        &profile,
        &spine,
        &PipeLaw::FaceNormal(&open),
        0.0,
        FIT,
    )
    .unwrap_err();
    assert!(
        matches!(err, OgeomError::Construction(_)) && err.to_string().contains("closed boundary"),
        "{err}"
    );

    let helix = edge(
        &mut m,
        HelixCurve::new(Frame::WORLD, 5.0, TAU, 1.25)
            .unwrap()
            .into(),
    );
    let profile = flag(
        &mut m,
        Point::new(5.0, 0.0, 0.0),
        Vector::X,
        Vector::new(0.0, 1.0, -5.0) / 26.0_f64.sqrt(),
    );
    let surface = m.geometry_mut().add_surface(cylinder());
    let ends = [0.0, 12.0].map(|h| make_vertex(&mut m, Point::new(5.0, 0.0, h)).shape);
    let seam = make_edge_between(
        &mut m,
        LineCurve::new(Axis::new(Point::new(5.0, 0.0, 0.0), Direction::Z)).into(),
        (0.0, 12.0),
        &ends[0],
        &ends[1],
        T,
    )
    .unwrap()
    .shape;
    // Rims through the seam's ends: radius 5 about the axis, or radius 1
    // about a point 4 from it.
    let band = |m: &mut Model, r: f64| {
        let rims: Vec<_> = [0.0, 12.0]
            .into_iter()
            .zip(&ends)
            .map(|(h, v)| {
                let f =
                    Frame::new(Point::new(5.0 - r, 0.0, h), Direction::Z, Direction::X, T).unwrap();
                let c = CircleCurve::new(Circle::new(f, r, T).unwrap());
                make_edge_between(m, c.into(), (0.0, TAU), v, v, T)
                    .unwrap()
                    .shape
            })
            .collect();
        let walk = [
            rims[0].clone(),
            seam.clone(),
            rims[1].reversed(),
            seam.reversed(),
        ];
        let wire = make_wire(m, &walk, T).unwrap().shape;
        m.add_face(FaceData::new(surface, Location::identity()), &[wire])
            .unwrap()
    };
    let whole = band(&mut m, 5.0);
    certified(
        &mut m,
        &profile,
        &helix,
        &PipeLaw::FaceNormal(&whole),
        0.0,
        FIT,
    )
    .unwrap();
    let narrow = band(&mut m, 1.0);
    let err = certified(
        &mut m,
        &profile,
        &helix,
        &PipeLaw::FaceNormal(&narrow),
        0.0,
        FIT,
    )
    .unwrap_err();
    assert!(
        matches!(err, OgeomError::Construction(_)) && err.to_string().contains("rim"),
        "{err}"
    );
}

#[test]
fn a_looser_tolerance_never_refuses_what_a_tighter_one_builds() {
    let mut m = Model::new();
    let plane: SurfaceGeometry = PlaneSurface::new(Plane::new(Frame::WORLD)).into();
    let support = cylinder();
    let straight = line(&mut m, 10.0);
    let helix = edge(
        &mut m,
        HelixCurve::new(Frame::WORLD, 5.0, TAU, 1.25)
            .unwrap()
            .into(),
    );
    // Turns through 135 degrees with a least radius of curvature near 1.77.
    let u = quadratic(
        &mut m,
        [
            Point::ORIGIN,
            Point::new(5.0, 0.0, 0.0),
            Point::new(0.0, 10.0, 0.0),
        ],
    );
    let flat = flag(&mut m, Point::ORIGIN, Vector::Y, Vector::Z);
    let radial = flag(
        &mut m,
        Point::new(5.0, 0.0, 0.0),
        Vector::X,
        Vector::new(0.0, 1.0, -5.0) / 26.0_f64.sqrt(),
    );
    for (spine, profile, law, twist) in [
        (&straight, &flat, PipeLaw::RotationMinimizing, PI),
        (&helix, &radial, PipeLaw::SurfaceNormal(&support), 0.0),
        (&u, &flat, PipeLaw::SurfaceNormal(&plane), 0.0),
    ] {
        for tolerance in [1e-5, 1e-2, 0.5, 2.0] {
            let pipe = certified(&mut m, profile, spine, &law, twist, tolerance).unwrap();
            assert!(pipe.error <= tolerance);
            volume(&m, &pipe.built.shape);
        }
    }
}

#[test]
fn a_trimmed_line_spine_stays_an_exact_prism() {
    let mut m = Model::new();
    let basis = LineCurve::new(Axis::new(Point::ORIGIN, Direction::X));
    let trimmed = Curve::Trimmed(Box::new(
        TrimmedCurve::new(basis.into(), 0.0, 5.0, T).unwrap(),
    ));
    // The same segment walked backwards by a mirrored trim.
    let mirrored = trimmed.reversed();
    let rmf = PipeLaw::RotationMinimizing;
    for (curve, at) in [
        (trimmed, Point::ORIGIN),
        (mirrored, Point::new(5.0, 0.0, 0.0)),
    ] {
        let spine = make_edge(&mut m, curve, (0.0, 5.0), T).unwrap().shape;
        let profile = flag(&mut m, at, Vector::Y, Vector::Z);
        let pipe = certified(&mut m, &profile, &spine, &rmf, 0.0, FIT).unwrap();
        assert_eq!(pipe.error, 0.0);
        let v = volume(&m, &pipe.built.shape);
        assert!((v - 0.4).abs() <= 1e-12, "{v}");
    }
}

/// A face on `plane` bounded by `corners` and `holes`, whose closing side
/// runs `gap` past the first corner, or stops short of it when negative:
/// an end off its vertex within confusion, which a valid face allows.
fn gapped(m: &mut Model, plane: Frame, corners: &[Point], gap: f64, holes: &[Vec<Shape>]) -> Shape {
    let v: Vec<_> = corners.iter().map(|&p| make_vertex(m, p).shape).collect();
    let n = corners.len();
    let mut ring = Vec::with_capacity(n);
    for i in 0..n {
        let (a, b) = (corners[i], corners[(i + 1) % n]);
        let over = if i + 1 == n { gap } else { 0.0 };
        let end = b + (b - a) * (over / a.distance(b));
        let side = LineCurve::segment(a, end, T).unwrap();
        let range = (0.0, a.distance(end));
        ring.push(
            make_edge_between(m, side.into(), range, &v[i], &v[(i + 1) % n], T)
                .unwrap()
                .shape,
        );
    }
    let mut rings = vec![ring];
    rings.extend_from_slice(holes);
    let face = make_face_with_pcurves(m, PlaneSurface::new(Plane::new(plane)).into(), &rings, T)
        .unwrap()
        .shape;
    let diagnosis = check(m, &face, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    face
}

#[test]
fn a_ring_closed_within_confusion_far_from_the_spine_keeps_its_winding() {
    let mut m = Model::new();
    let yz = Frame::new(Point::ORIGIN, Direction::X, Direction::Y, T).unwrap();
    let gap = 8e-8;
    // A 5 micron square a metre off the spine: a gap times that lever arm
    // outweighs the square's area unless the ring is closed first.
    let (y0, s) = (1000.0, 0.005);
    let far = gapped(
        &mut m,
        yz,
        &[
            Point::new(0.0, y0, 0.0),
            Point::new(0.0, y0 + s, 0.0),
            Point::new(0.0, y0 + s, s),
            Point::new(0.0, y0, s),
        ],
        gap,
        &[],
    );
    let straight = line(&mut m, 10.0);
    let rmf = PipeLaw::RotationMinimizing;
    let pipe = certified(&mut m, &far, &straight, &rmf, 1e-3, 1e-3).unwrap();
    // Every section square to a straight spine is the same square
    // (Cavalieri), within the fit's band on the walls and both ends.
    let exact = s * s * 10.0;
    let band = 2.0 * (4.0 * s * 10.0 + s * s) * pipe.error;
    let v = volume(&m, &pipe.built.shape);
    assert!((v - exact).abs() <= band, "{v} != {exact}");

    // The ray from the hole's first corner runs through the gap the outer
    // ring leaves short of its own first corner, so an open ring misses
    // that crossing.
    let hole = make_polygon(
        &mut m,
        &[
            Point::new(0.0, -4e-8, 1.0),
            Point::new(0.0, 2.0, 1.0),
            Point::new(0.0, 2.0, 3.0),
            Point::new(0.0, -4e-8, 3.0),
        ],
        true,
        T,
    )
    .unwrap()
    .shape;
    let hole = m.ordered_children_of(&hole).unwrap();
    // The outer ring runs clockwise about `x`, the hole counterclockwise: on
    // a plane facing `-x` each runs as its role asks.
    let zy = Frame::new(
        Point::ORIGIN,
        Direction::new(Vector::new(-1.0, 0.0, 0.0), T).unwrap(),
        Direction::Y,
        T,
    )
    .unwrap();
    let holed = gapped(
        &mut m,
        zy,
        &[
            Point::new(0.0, 0.0, 4.0),
            Point::new(0.0, 4.0, 4.0),
            Point::new(0.0, 4.0, 0.0),
            Point::new(0.0, -1.0, 0.0),
            Point::new(0.0, -1.0, 4.0),
        ],
        -gap,
        &[hole],
    );
    let straight = line(&mut m, 5.0);
    let area = 20.0 - 2.0 * (2.0 + 4e-8);
    for twist in [0.0, 0.5] {
        let pipe = certified(&mut m, &holed, &straight, &rmf, twist, FIT).unwrap();
        let exact = area * 5.0;
        // The gap moves the outer side by at most its length.
        let band = 2.0 * (18.0 * 5.0 + area) * pipe.error + gap * 5.0 * 5.0;
        let v = volume(&m, &pipe.built.shape);
        assert!((v - exact).abs() <= band, "{v} != {exact}");
    }
}

#[test]
fn a_support_trim_closed_within_confusion_or_on_nested_trims_still_bounds() {
    let mut m = Model::new();
    let (x0, s) = (1000.0, 0.005);
    let support = gapped(
        &mut m,
        Frame::WORLD,
        &[
            Point::new(x0, 0.0, 0.0),
            Point::new(x0 + s, 0.0, 0.0),
            Point::new(x0 + s, s, 0.0),
            Point::new(x0, s, 0.0),
        ],
        8e-8,
        &[],
    );
    let spine = make_edge(
        &mut m,
        LineCurve::new(Axis::new(Point::new(x0 + 0.001, 0.0025, 0.0), Direction::X)).into(),
        (0.0, 0.003),
        T,
    )
    .unwrap()
    .shape;
    let profile = flag(
        &mut m,
        Point::new(x0 + 0.001, 0.002, 0.0),
        Vector::Y * 0.0025,
        Vector::Z * 0.005,
    );
    let pipe = certified(
        &mut m,
        &profile,
        &spine,
        &PipeLaw::FaceNormal(&support),
        0.0,
        FIT,
    )
    .unwrap();
    assert_eq!(pipe.error, 0.0);
    // A prism: the flag's 1e-3 square times the spine's length.
    let exact = 1e-6 * 0.003;
    let v = volume(&m, &pipe.built.shape);
    assert!((v - exact).abs() <= 1e-9 * exact, "{v} != {exact}");

    // One side a trim of a trim of its line.
    let plane = m
        .geometry_mut()
        .add_surface(PlaneSurface::new(Plane::new(Frame::WORLD)).into());
    let corners = [
        Point::new(-1.0, -1.0, 0.0),
        Point::new(7.0, -1.0, 0.0),
        Point::new(7.0, 4.0, 0.0),
        Point::new(-1.0, 4.0, 0.0),
    ];
    let v: Vec<_> = corners
        .iter()
        .map(|&p| make_vertex(&mut m, p).shape)
        .collect();
    let basis = LineCurve::new(Axis::new(corners[0], Direction::X)).into();
    let once = Curve::Trimmed(Box::new(TrimmedCurve::new(basis, -1.0, 10.0, T).unwrap()));
    let twice = Curve::Trimmed(Box::new(TrimmedCurve::new(once, 0.0, 8.0, T).unwrap()));
    let mut sides = vec![
        make_edge_between(&mut m, twice, (0.0, 8.0), &v[0], &v[1], T)
            .unwrap()
            .shape,
    ];
    for i in 1..4 {
        let (a, b) = (corners[i], corners[(i + 1) % 4]);
        let side = LineCurve::segment(a, b, T).unwrap();
        sides.push(
            make_edge_between(
                &mut m,
                side.into(),
                (0.0, a.distance(b)),
                &v[i],
                &v[(i + 1) % 4],
                T,
            )
            .unwrap()
            .shape,
        );
    }
    let wire = make_wire(&mut m, &sides, T).unwrap().shape;
    let face = m
        .add_face(FaceData::new(plane, Location::identity()), &[wire])
        .unwrap();
    let spine = parabola(&mut m);
    let profile = flag(&mut m, Point::ORIGIN, Vector::Y, Vector::Z);
    let pipe = certified(
        &mut m,
        &profile,
        &spine,
        &PipeLaw::FaceNormal(&face),
        0.0,
        FIT,
    )
    .unwrap();
    assert!(pipe.error <= FIT);
}

#[test]
fn rejects_profiles_whose_trace_on_the_start_plane_degenerates() {
    let mut m = Model::new();
    let spine = parabola(&mut m);
    let plane: SurfaceGeometry = PlaneSurface::new(Plane::new(Frame::WORLD)).into();
    let law = PipeLaw::SurfaceNormal(&plane);
    // Each first side runs 1.6e-7 along the spine's start tangent, so it is
    // longer than confusion yet has no length on the start plane; the fold
    // runs out along y and back over itself there.
    let flat = |x: f64, y: f64, z: f64| Point::new(x, y, z);
    for (corners, closed) in [
        (
            vec![
                flat(-8e-8, 0.0, 0.0),
                flat(8e-8, 0.0, 0.0),
                flat(8e-8, 0.4, 0.0),
            ],
            false,
        ),
        (
            vec![
                flat(-8e-8, 0.0, 0.0),
                flat(8e-8, 1.0, 0.0),
                flat(8e-8, 0.5, 0.0),
            ],
            false,
        ),
        (
            vec![
                flat(-8e-8, 0.0, 0.0),
                flat(8e-8, 0.0, 0.0),
                flat(8e-8, 1.0, 0.0),
                flat(8e-8, 1.0, 1.0),
                flat(-8e-8, 0.0, 1.0),
            ],
            true,
        ),
    ] {
        let profile = make_polygon(&mut m, &corners, closed, T).unwrap().shape;
        let err = certified(&mut m, &profile, &spine, &law, 0.0, FIT).unwrap_err();
        assert!(
            matches!(err, OgeomError::Construction(_))
                && err.to_string().contains("self-intersection"),
            "{err}"
        );
    }
}

#[test]
fn an_open_profile_tilted_within_confusion_is_fitted_not_refused() {
    let mut m = Model::new();
    let rmf = PipeLaw::RotationMinimizing;
    let tilt = 1e-7_f64;
    // The far corner of each profile stands 0.4 tilt off the start plane.
    let straight = line(&mut m, 5.0);
    let quarter = make_edge(
        &mut m,
        CircleCurve::new(Circle::new(Frame::WORLD, 4.0, T).unwrap()).into(),
        (0.0, FRAC_PI_2),
        T,
    )
    .unwrap()
    .shape;
    let on_line = make_polygon(
        &mut m,
        &[
            Point::ORIGIN,
            Point::new(0.4 * tilt, 0.4, 0.0),
            Point::new(0.4 * tilt, 0.4, 0.2),
        ],
        false,
        T,
    )
    .unwrap()
    .shape;
    let on_arc = make_polygon(
        &mut m,
        &[
            Point::new(4.0, 0.0, 0.0),
            Point::new(4.4, 0.4 * tilt, 0.0),
            Point::new(4.4, 0.4 * tilt, 0.2),
        ],
        false,
        T,
    )
    .unwrap()
    .shape;
    let tolerance = 1e-4;
    let pipe = certified(&mut m, &on_line, &straight, &rmf, 0.0, tolerance).unwrap();
    assert!(pipe.error >= 0.4 * tilt * (1.0 - 1e-6) && pipe.error <= tolerance);
    let corner = Point::new(0.4 * tilt, 0.4, 0.2);
    let path = sheet_rail(&m, &pipe.built.shape, corner, corner + Vector::X * 5.0);
    for u in [0.2, 0.5, 0.9] {
        let p = path.point_at(u, T).unwrap();
        assert!(p.distance(Point::new(p.x, 0.4, 0.2)) <= pipe.error);
    }
    let pipe = certified(&mut m, &on_arc, &quarter, &rmf, 0.0, tolerance).unwrap();
    assert!(pipe.error >= 0.4 * tilt * (1.0 - 1e-6) && pipe.error <= tolerance);
    // A quarter turn about Z carries the corner from +X to +Y.
    let corner = Point::new(4.4, 0.4 * tilt, 0.2);
    let end = Point::new(-0.4 * tilt, 4.4, 0.2);
    let path = sheet_rail(&m, &pipe.built.shape, corner, end);
    for u in [0.2, 0.5, 0.9] {
        let p = path.point_at(u, T).unwrap();
        let off = (p.x.hypot(p.y) - 4.4).hypot(p.z - 0.2);
        assert!(off <= pipe.error + 1e-12, "{off}");
    }
}

#[test]
fn nested_trims_keep_their_exact_forms() {
    let mut m = Model::new();
    let basis = LineCurve::new(Axis::new(Point::ORIGIN, Direction::X)).into();
    let once = Curve::Trimmed(Box::new(TrimmedCurve::new(basis, 0.0, 10.0, T).unwrap()));
    let twice = Curve::Trimmed(Box::new(TrimmedCurve::new(once, 1.0, 6.0, T).unwrap()));
    let spine = make_edge(&mut m, twice, (1.0, 6.0), T).unwrap().shape;
    let rmf = PipeLaw::RotationMinimizing;
    let at = Point::new(1.0, 0.0, 0.0);
    let closed = flag(&mut m, at, Vector::Y, Vector::Z);
    let pipe = certified(&mut m, &closed, &spine, &rmf, 0.0, FIT).unwrap();
    assert_eq!(pipe.error, 0.0);
    let v = volume(&m, &pipe.built.shape);
    assert!((v - 0.4).abs() <= 1e-12, "{v}");
    let open = make_polygon(
        &mut m,
        &[at, at + Vector::Y * 0.4, at + Vector::new(0.0, 0.4, 0.2)],
        false,
        T,
    )
    .unwrap()
    .shape;
    let pipe = certified(&mut m, &open, &spine, &rmf, 0.0, FIT).unwrap();
    assert_eq!(pipe.error, 0.0);
    for face in explore(&m, &pipe.built.shape, Filter::OfType(ShapeType::Face)).unwrap() {
        let id = m.node(&face).unwrap().data().as_face().unwrap().surface;
        assert!(matches!(
            m.geometry().surface(id),
            Some(SurfaceGeometry::Plane(_))
        ));
    }

    // A whole circle under two trims is still a round ring.
    let f = Frame::new(Point::ORIGIN, Direction::X, Direction::Y, T).unwrap();
    let circle: Curve = CircleCurve::new(Circle::new(f, 0.5, T).unwrap()).into();
    let once = Curve::Trimmed(Box::new(TrimmedCurve::new(circle, 0.0, TAU, T).unwrap()));
    let twice = Curve::Trimmed(Box::new(TrimmedCurve::new(once, 0.0, TAU, T).unwrap()));
    let rim = make_edge(&mut m, twice, (0.0, TAU), T).unwrap().shape;
    let disc = make_face_with_pcurves(
        &mut m,
        PlaneSurface::new(Plane::new(f)).into(),
        &[vec![rim]],
        T,
    )
    .unwrap()
    .shape;
    let bend = parabola(&mut m);
    let pipe = certified(
        &mut m,
        &disc,
        &bend,
        &PipeLaw::Binormal(Direction::Z),
        0.0,
        FIT,
    )
    .unwrap();
    let v = volume(&m, &pipe.built.shape);
    // As for the plain disc: Pappus, within a band of the fit each way.
    let length = parabola_length();
    assert!(
        (v - PI * 0.25 * length).abs() < 2.0 * TAU * length * FIT,
        "{v}"
    );
}

#[test]
fn rejects_cylinder_trims_that_break_or_wind_one_way() {
    let mut m = Model::new();
    let helix = edge(
        &mut m,
        HelixCurve::new(Frame::WORLD, 5.0, TAU, 1.25)
            .unwrap()
            .into(),
    );
    let profile = flag(
        &mut m,
        Point::new(5.0, 0.0, 0.0),
        Vector::X,
        Vector::new(0.0, 1.0, -5.0) / 26.0_f64.sqrt(),
    );
    let surface = m.geometry_mut().add_surface(cylinder());
    let ends = [0.0, 12.0].map(|h| make_vertex(&mut m, Point::new(5.0, 0.0, h)).shape);
    let seam = make_edge_between(
        &mut m,
        LineCurve::new(Axis::new(Point::new(5.0, 0.0, 0.0), Direction::Z)).into(),
        (0.0, 12.0),
        &ends[0],
        &ends[1],
        T,
    )
    .unwrap()
    .shape;
    let rims: Vec<_> = [0.0, 12.0]
        .into_iter()
        .zip(&ends)
        .map(|(h, v)| {
            let f = Frame::new(Point::new(0.0, 0.0, h), Direction::Z, Direction::X, T).unwrap();
            let c = CircleCurve::new(Circle::new(f, 5.0, T).unwrap());
            make_edge_between(&mut m, c.into(), (0.0, TAU), v, v, T)
                .unwrap()
                .shape
        })
        .collect();
    let band = |m: &mut Model, walk: &[Shape]| {
        let wire = m.add_wire(walk).unwrap();
        m.add_face(FaceData::new(surface, Location::identity()), &[wire])
            .unwrap()
    };
    // Up the seam, then round the bottom rim it has left.
    let broken = band(
        &mut m,
        &[
            seam.clone(),
            rims[0].clone(),
            rims[1].clone(),
            seam.reversed(),
        ],
    );
    let one_way = band(
        &mut m,
        &[
            rims[0].clone(),
            seam.clone(),
            rims[1].clone(),
            seam.reversed(),
        ],
    );
    for face in [broken, one_way] {
        let err = certified(
            &mut m,
            &profile,
            &helix,
            &PipeLaw::FaceNormal(&face),
            0.0,
            FIT,
        )
        .unwrap_err();
        assert!(
            matches!(err, OgeomError::Construction(_))
                && err.to_string().contains("cannot certify"),
            "{err}"
        );
    }
    let whole = band(
        &mut m,
        &[
            rims[0].clone(),
            seam.clone(),
            rims[1].reversed(),
            seam.reversed(),
        ],
    );
    certified(
        &mut m,
        &profile,
        &helix,
        &PipeLaw::FaceNormal(&whole),
        0.0,
        FIT,
    )
    .unwrap();
}

fn says(err: &OgeomError, text: &str) {
    assert!(
        matches!(err, OgeomError::Construction(_)) && err.to_string().contains(text),
        "{err}"
    );
}

#[test]
fn closing_a_gap_in_the_profile_counts_against_the_tolerance() {
    let mut m = Model::new();
    let yz = Frame::new(Point::ORIGIN, Direction::X, Direction::Y, T).unwrap();
    let rmf = PipeLaw::RotationMinimizing;
    let gap = 8e-8;
    // The closing side runs on to (0, 0, -gap), past the first corner.
    let square = gapped(
        &mut m,
        yz,
        &[
            Point::ORIGIN,
            Point::new(0.0, 1.0, 0.0),
            Point::new(0.0, 1.0, 1.0),
            Point::new(0.0, 0.0, 1.0),
        ],
        gap,
        &[],
    );
    let straight = line(&mut m, 5.0);
    let err = certified(&mut m, &square, &straight, &rmf, 0.5, 1e-9).unwrap_err();
    says(&err, "closing the profile's gaps");
    let pipe = certified(&mut m, &square, &straight, &rmf, 0.5, FIT).unwrap();
    assert!(
        pipe.error >= gap * (1.0 - 1e-6) && pipe.error <= FIT,
        "{}",
        pipe.error
    );
    // Every section square to a straight spine is the unit square turned
    // about it (Cavalieri), within the band on the walls and both ends.
    let v = volume(&m, &pipe.built.shape);
    let band = 2.0 * (4.0 * 5.0 + 1.0) * pipe.error;
    assert!((v - 5.0).abs() <= band, "{v}");

    // Two sides of an open wire meeting within confusion, not exactly.
    let corners = [
        Point::ORIGIN,
        Point::new(0.0, 1.0, 0.0),
        Point::new(0.0, 1.0, 1.0),
    ];
    let v: Vec<_> = corners
        .iter()
        .map(|&p| make_vertex(&mut m, p).shape)
        .collect();
    let off = Point::new(0.0, 1.0, gap);
    let sides = [(corners[0], corners[1]), (off, corners[2])];
    let edges: Vec<_> = sides
        .iter()
        .enumerate()
        .map(|(i, &(a, b))| {
            let side = LineCurve::segment(a, b, T).unwrap();
            make_edge_between(
                &mut m,
                side.into(),
                (0.0, a.distance(b)),
                &v[i],
                &v[i + 1],
                T,
            )
            .unwrap()
            .shape
        })
        .collect();
    // Each side's end lies within its shared vertex's tolerance.
    for e in &edges {
        let diagnosis = check(&m, e, T).unwrap();
        assert!(diagnosis.is_valid(), "{diagnosis}");
    }
    let open = make_wire(&mut m, &edges, T).unwrap().shape;
    let err = certified(&mut m, &open, &straight, &rmf, 0.5, 1e-9).unwrap_err();
    says(&err, "closing the profile's gaps");
    let pipe = certified(&mut m, &open, &straight, &rmf, 0.5, FIT).unwrap();
    assert!(
        pipe.error >= gap * (1.0 - 1e-6) && pipe.error <= FIT,
        "{}",
        pipe.error
    );

    // A circle of radius 1e5 short of a whole turn by 5e-13 radians: its
    // ends lie 5e-8 apart, within confusion.
    let centre = Frame::new(Point::new(0.0, 1.0, 0.0), Direction::X, Direction::Y, T).unwrap();
    let circle: Curve = CircleCurve::new(Circle::new(centre, 1e5, T).unwrap()).into();
    let start = make_vertex(&mut m, circle.point_at(0.0, T).unwrap()).shape;
    let rim = make_edge_between(&mut m, circle, (0.0, TAU - 5e-13), &start, &start, T)
        .unwrap()
        .shape;
    let disc = make_face_with_pcurves(
        &mut m,
        PlaneSurface::new(Plane::new(centre)).into(),
        &[vec![rim]],
        T,
    )
    .unwrap()
    .shape;
    assert!(check(&m, &disc, T).unwrap().is_valid());
    let long = line(&mut m, 10.0);
    let err = certified(&mut m, &disc, &long, &rmf, 1e-6, 1e-8).unwrap_err();
    says(&err, "closing the profile's gaps");
}

#[test]
fn a_spine_past_a_sharp_corner_of_its_support_is_refused() {
    let mut m = Model::new();
    let plane = m
        .geometry_mut()
        .add_surface(PlaneSurface::new(Plane::new(Frame::WORLD)).into());
    // A sliver whose tip at the origin turns through 2e-7 radians: sides
    // padded by confusion would meet about half a millimetre past it.
    let wire = make_polygon(
        &mut m,
        &[
            Point::ORIGIN,
            Point::new(10000.0, -0.001, 0.0),
            Point::new(10000.0, 0.001, 0.0),
        ],
        true,
        T,
    )
    .unwrap()
    .shape;
    let support = m
        .add_face(FaceData::new(plane, Location::identity()), &[wire])
        .unwrap();
    let law = PipeLaw::FaceNormal(&support);
    let square = |m: &mut Model, x: f64| {
        make_polygon(
            m,
            &[
                Point::new(x, -0.01, 0.0),
                Point::new(x, 0.01, 0.0),
                Point::new(x, 0.01, 0.02),
                Point::new(x, -0.01, 0.02),
            ],
            true,
            T,
        )
        .unwrap()
        .shape
    };
    // From 0.9 to 0.5 short of the tip.
    let outside = make_edge(
        &mut m,
        LineCurve::new(Axis::new(Point::new(-0.9, 0.0, 0.0), Direction::X)).into(),
        (0.0, 0.4),
        T,
    )
    .unwrap()
    .shape;
    let profile = square(&mut m, -0.9);
    let err = certified(&mut m, &profile, &outside, &law, 0.0, 1e-4).unwrap_err();
    says(&err, "cannot certify that the spine stays inside");
    // Down the middle from a millimetre past the tip, the sliver is
    // already wider than confusion on both sides: an exact prism.
    let inside = make_edge(
        &mut m,
        LineCurve::new(Axis::new(Point::new(1.0, 0.0, 0.0), Direction::X)).into(),
        (0.0, 5000.0),
        T,
    )
    .unwrap()
    .shape;
    let profile = square(&mut m, 1.0);
    let pipe = certified(&mut m, &profile, &inside, &law, 0.0, 1e-4).unwrap();
    assert_eq!(pipe.error, 0.0);
    let v = volume(&m, &pipe.built.shape);
    let exact = 0.02 * 0.02 * 5000.0;
    assert!((v - exact).abs() <= 1e-9 * exact, "{v} != {exact}");
}

#[test]
fn a_support_smaller_than_confusion_squared_in_area_units_still_bounds() {
    let mut m = Model::new();
    // Twice its area is 8e-8 square millimetres, under confusion's 1e-7 in
    // millimetres yet far above its square.
    let s = 2e-4;
    let support = gapped(
        &mut m,
        Frame::WORLD,
        &[
            Point::ORIGIN,
            Point::new(s, 0.0, 0.0),
            Point::new(s, s, 0.0),
            Point::new(0.0, s, 0.0),
        ],
        0.0,
        &[],
    );
    let spine = make_edge(
        &mut m,
        LineCurve::new(Axis::new(Point::new(5e-5, 1e-4, 0.0), Direction::X)).into(),
        (0.0, 1e-4),
        T,
    )
    .unwrap()
    .shape;
    let a = 2e-5;
    let profile = make_polygon(
        &mut m,
        &[
            Point::new(5e-5, 1e-4, 0.0),
            Point::new(5e-5, 1e-4 + a, 0.0),
            Point::new(5e-5, 1e-4 + a, a),
            Point::new(5e-5, 1e-4, a),
        ],
        true,
        T,
    )
    .unwrap()
    .shape;
    let pipe = certified(
        &mut m,
        &profile,
        &spine,
        &PipeLaw::FaceNormal(&support),
        0.0,
        1e-6,
    )
    .unwrap();
    assert_eq!(pipe.error, 0.0);
    let v = volume(&m, &pipe.built.shape);
    let exact = a * a * 1e-4;
    assert!((v - exact).abs() <= 1e-9 * exact, "{v} != {exact}");
}
