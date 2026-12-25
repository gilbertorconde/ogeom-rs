//! Faces whose trim runs across the join of a patch that closes on itself
//! without repeating: a drum, a cone and a ring converted to splines. The
//! patch's knot lines repeat every period of its chart, and a trim past the
//! join meets the copies there.
//!
//! Each face is a chart rectangle, whose area, centre and moments have
//! closed forms read off the patch's own points at the rectangle's sides,
//! and agrees with its twin a whole period over or at a congruent window
//! inside the patch.
#![allow(clippy::unwrap_used, reason = "test code")]

use std::f64::consts::{PI, TAU};

use ogeom_algo::{MassProperties, surface_properties, volume_properties};
use ogeom_core::{Tolerance, Tolerances};
use ogeom_geom::{
    BSpline2d, CircleCurve, ConeSurface, Curve, CurveOnSurface, CylinderSurface, PlanarCurve,
    RevolutionSurface, Surface as _, SurfaceGeometry, Transformable as _,
};
use ogeom_math::{
    Axis, Circle, Cone, Cylinder, Direction, Frame, KnotVector, Point, Point2, Transform2, Vector2,
};
use ogeom_mesh::Deflection;
use ogeom_topo::{EdgeData, EdgeRepr, Location, Model, Shape, ShapeType, VertexData};

const T: Tolerances = Tolerances::millimetres();

fn fine() -> Deflection {
    Deflection {
        chord: 1e-3,
        ..Deflection::default()
    }
}

/// The chart line from `a` to `b` over `[0, 1]`.
fn line(a: Point2, b: Point2) -> PlanarCurve {
    BSpline2d::new(
        KnotVector::new(vec![0.0, 0.0, 1.0, 1.0], 1).unwrap(),
        vec![a, b],
        T,
    )
    .unwrap()
    .into()
}

/// The face of `surface` bounded by the chart rectangle `[u0, u1] x [v0,
/// v1]` walked anticlockwise, each side an edge whose curve is its chart
/// line on the surface.
fn rectangle(
    m: &mut Model,
    surface: &SurfaceGeometry,
    (u0, u1): (f64, f64),
    (v0, v1): (f64, f64),
) -> Shape {
    let p = Point2::new;
    let corners = [p(u0, v0), p(u1, v0), p(u1, v1), p(u0, v1)];
    let id = m.geometry_mut().add_surface(surface.clone());
    let vertices: Vec<Shape> = corners
        .iter()
        .map(|c| m.add_vertex(VertexData::new(surface.point_at(c.x, c.y, T).unwrap())))
        .collect();
    let mut edges = Vec::new();
    for k in 0..4 {
        let chart = line(corners[k], corners[(k + 1) % 4]);
        let curve = Curve::OnSurface(Box::new(CurveOnSurface::new(
            chart.clone(),
            surface.clone(),
        )));
        let mut data = EdgeData::new();
        data.tolerance = Tolerance::new(1e-7).unwrap();
        let curve = m.geometry_mut().add_curve(curve);
        let pcurve = m.geometry_mut().add_pcurve(chart);
        data.representations.push(EdgeRepr::Curve3d {
            curve,
            location: Location::identity(),
            range: (0.0, 1.0),
        });
        data.representations.push(EdgeRepr::PCurve {
            curve: pcurve,
            surface: id,
            location: Location::identity(),
            range: (0.0, 1.0),
        });
        let ends = [vertices[k].clone(), vertices[(k + 1) % 4].clone()];
        edges.push(m.add_edge(data, &ends).unwrap());
    }
    let wire = ogeom_algo::make_wire(m, &edges, T).unwrap().shape;
    ogeom_algo::make_face_on(m, id, &[wire], T).unwrap().shape
}

/// The angle about the world's `z` of the patch's point at `(u, v)`.
fn angle(surface: &SurfaceGeometry, u: f64, v: f64) -> f64 {
    let p = surface.point_at(u, v, T).unwrap();
    p.y.atan2(p.x)
}

/// The turn from angle `a` on to angle `b`, anticlockwise, within one
/// turn plus `extra` whole turns.
fn turn_between(a: f64, b: f64, extra: f64) -> f64 {
    (b - a).rem_euclid(TAU) + TAU * extra
}

fn drum() -> SurfaceGeometry {
    let drum: SurfaceGeometry =
        CylinderSurface::new(Cylinder::new(Frame::WORLD, 2.0, T).unwrap(), (0.0, 5.0))
            .unwrap()
            .into();
    drum.to_bspline(T).unwrap().into()
}

/// The area, centre and inertia about the centre of the piece of the
/// drum of radius `r` between the angles `a` and `a + span` and the
/// heights `z0` and `z1`, from the integrals of `1`, `x`, `y`, `z` and
/// their products over it.
fn drum_piece(r: f64, a: f64, span: f64, (z0, z1): (f64, f64)) -> MassProperties {
    let b = a + span;
    let h = z1 - z0;
    let area = r * span * h;
    let (sx, sy) = (
        r * r * h * (b.sin() - a.sin()),
        r * r * h * (a.cos() - b.cos()),
    );
    let sz = r * span * (z1 * z1 - z0 * z0) / 2.0;
    let r3h = r * r * r * h;
    let xx = r3h * (span / 2.0 + ((2.0 * b).sin() - (2.0 * a).sin()) / 4.0);
    let yy = r3h * (span / 2.0 - ((2.0 * b).sin() - (2.0 * a).sin()) / 4.0);
    let xy = r3h * (b.sin().powi(2) - a.sin().powi(2)) / 2.0;
    let zz = r * span * (z1.powi(3) - z0.powi(3)) / 3.0;
    let z2 = (z1 * z1 - z0 * z0) / 2.0;
    let xz = r * r * (b.sin() - a.sin()) * z2;
    let yz = r * r * (a.cos() - b.cos()) * z2;
    let c = [sx / area, sy / area, sz / area];
    let second = [[xx, xy, xz], [xy, yy, yz], [xz, yz, zz]];
    let trace = xx + yy + zz;
    let squared: f64 = c.iter().map(|x| x * x).sum();
    let mut inertia = ogeom_math::Matrix3::ZERO;
    for i in 0..3 {
        for j in 0..3 {
            let delta = if i == j { 1.0 } else { 0.0 };
            let about_origin = trace * delta - second[i][j];
            inertia.rows[i][j] = about_origin - area * (squared * delta - c[i] * c[j]);
        }
    }
    MassProperties {
        mass: area,
        centre: Point::new(c[0], c[1], c[2]),
        inertia,
        deflection: 0.0,
    }
}

fn agree(label: &str, got: &MassProperties, want: &MassProperties) {
    assert!(
        (got.mass - want.mass).abs() <= 1e-10 * want.mass,
        "{label}: {} against {}",
        got.mass,
        want.mass
    );
    assert!(
        got.centre.distance(want.centre) <= 1e-10,
        "{label}: centre {:?} against {:?}",
        got.centre,
        want.centre
    );
    let scale = (0..3)
        .map(|i| want.inertia.rows[i][i].abs())
        .fold(0.0, f64::max);
    for i in 0..3 {
        for j in 0..3 {
            assert!(
                (got.inertia.rows[i][j] - want.inertia.rows[i][j]).abs() <= 1e-9 * scale,
                "{label}: inertia {i}{j} {} against {}",
                got.inertia.rows[i][j],
                want.inertia.rows[i][j]
            );
        }
    }
}

/// A drum of radius 2 converted to a spline patch closes round its axis
/// over `u` in [0, 1], a knot at every quarter. A chart rectangle 0.6 wide
/// across the join at `u` = 1 (or 0, or 2) runs past the knot a quarter
/// beyond it, a whole period over the one at 0.25 or 0.75: integrated as
/// though the patch were smooth there, its area came out four parts in ten
/// thousand short.
#[test]
fn a_rectangle_across_a_spline_drums_join_has_the_area_and_moments_of_its_piece() {
    let patch = drum();
    assert!(!patch.is_periodic_u() && patch.is_closed_u(T));
    let (v0, v1) = (0.2, 0.8);
    let heights = (5.0 * v0, 5.0 * v1);
    for (u0, u1) in [
        (0.7, 1.3),
        (-0.3, 0.3),
        (1.7, 2.3),
        (0.2, 0.8),
        (0.95, 1.65),
    ] {
        let mut m = Model::new();
        let face = rectangle(&mut m, &patch, (u0, u1), (v0, v1));
        let a = angle(&patch, u0, 0.5);
        let span = turn_between(a, angle(&patch, u1, 0.5), 0.0);
        let want = drum_piece(2.0, a, span, heights);
        let got = surface_properties(&m, &face, fine(), T).unwrap();
        assert_eq!(got.deflection, 0.0, "[{u0}, {u1}] was left to the mesh");
        agree(&format!("[{u0}, {u1}]"), &got, &want);
    }
}

/// A cone converted to a spline patch, radius 2 at its base and opening
/// at 0.3 rad, and a chart rectangle across its join in `u` against its
/// twin inside the patch, and against the closed form of a piece of a
/// frustum: the turn it spans times the mean radius times the slant.
#[test]
fn a_rectangle_across_a_spline_cones_join_has_the_area_of_its_piece() {
    let slope = 0.3_f64;
    let cone: SurfaceGeometry =
        ConeSurface::new(Cone::new(Frame::WORLD, 2.0, slope, T).unwrap(), (0.0, 3.0))
            .unwrap()
            .into();
    let patch: SurfaceGeometry = cone.to_bspline(T).unwrap().into();
    assert!(!patch.is_periodic_u() && patch.is_closed_u(T));
    let (v0, v1) = (0.2, 0.8);
    let z = |v: f64| patch.point_at(0.0, v, T).unwrap().z;
    let (z0, z1) = (z(v0), z(v1));
    let (r0, r1) = (2.0 + z0 * slope.tan(), 2.0 + z1 * slope.tan());
    let slant = (z1 - z0).hypot(r1 - r0);
    for (u0, u1) in [(0.7, 1.3), (-0.3, 0.3), (0.2, 0.8)] {
        let mut m = Model::new();
        let face = rectangle(&mut m, &patch, (u0, u1), (v0, v1));
        let span = turn_between(angle(&patch, u0, 0.5), angle(&patch, u1, 0.5), 0.0);
        let want = span * (r0 + r1) / 2.0 * slant;
        let got = surface_properties(&m, &face, fine(), T).unwrap();
        assert_eq!(got.deflection, 0.0, "[{u0}, {u1}] was left to the mesh");
        assert!(
            (got.mass - want).abs() <= 1e-10 * want,
            "[{u0}, {u1}]: {} against {want}",
            got.mass
        );
    }
}

/// A ring revolved from a circle of radius 1 about an axis 3 away, the
/// circle a spline that closes on itself without repeating, so the ring's
/// chart closes in `v` across the circle's join. A chart rectangle across
/// that join, its area `r du (R dφ + r (sin φ1 - sin φ0))` over the turn
/// `φ` round the circle it spans, read off the circle's own points.
#[test]
fn a_rectangle_across_a_revolved_closed_profiles_join_has_the_area_of_its_piece() {
    let (big, small) = (3.0, 1.0);
    let frame = Frame::new(Point::new(big, 0.0, 0.0), Direction::Y, Direction::X, T).unwrap();
    let profile: Curve = CircleCurve::new(Circle::new(frame, small, T).unwrap()).into();
    let profile: Curve = profile.to_bspline(T).unwrap().into();
    let axis = Axis {
        location: Point::ORIGIN,
        direction: Direction::Z,
    };
    let ring: SurfaceGeometry = RevolutionSurface::new(profile, axis, TAU).unwrap().into();
    assert!(!ring.is_periodic_v() && ring.is_closed_v(T));
    // The turn round the profile circle at the point `v` of it, from the
    // circle's outermost point, counted the way `v` runs: the radius from
    // the axis there is `R + r cos` of it whichever way that is.
    let toward = |v: f64| {
        let p = ring.point_at(0.0, v, T).unwrap();
        p.z.atan2(p.x - big)
    };
    let sense = (toward(0.01) - toward(0.0)).signum();
    let phi = |v: f64| sense * toward(v);
    let (u0, u1) = (0.4, 1.9);
    for (v0, v1) in [(0.7, 1.3), (-0.3, 0.3), (0.2, 0.8)] {
        let mut m = Model::new();
        let face = rectangle(&mut m, &ring, (u0, u1), (v0, v1));
        let (p0, span) = (phi(v0), turn_between(phi(v0), phi(v1), 0.0));
        let p1 = p0 + span;
        let want = small * (u1 - u0) * (big * span + small * (p1.sin() - p0.sin()));
        let got = surface_properties(&m, &face, fine(), T).unwrap();
        assert_eq!(got.deflection, 0.0, "[{v0}, {v1}] was left to the mesh");
        assert!(
            (got.mass - want).abs() <= 1e-10 * want,
            "[{v0}, {v1}]: {} against {want}",
            got.mass
        );
    }
}

/// A drum of radius 2 and height 5 converted to splines, its wall's patch
/// turned a half turn about the axis and its pcurves moved back half the
/// patch's span to stand where they stood: the wall's trim then runs from
/// `u` = -0.5 to 0.5, across the patch's join and past the knot a quarter
/// beyond it. Its volume, centre and inertia are a drum's.
#[test]
fn a_spline_drum_whose_wall_runs_across_its_join_has_a_drums_volume() {
    let (r, h) = (2.0, 5.0);
    let mut m = Model::new();
    let drum = ogeom_algo::make_cylinder(&mut m, Frame::WORLD, r, h, T)
        .unwrap()
        .shape;
    let drum = ogeom_algo::to_nurbs(&mut m, &drum, T).unwrap().shape;
    let mut walls = 0;
    for face in ogeom_topo::explore_unique(&m, &drum, ShapeType::Face).unwrap() {
        let id = m.node(&face).unwrap().data().as_face().unwrap().surface;
        let patch = m.geometry().surface(id).unwrap().clone();
        if !patch.is_closed_u(T) {
            continue;
        }
        walls += 1;
        let axis = Axis {
            location: Point::ORIGIN,
            direction: Direction::Z,
        };
        let turned = patch
            .transformed(&ogeom_math::Transform::rotation(axis, PI), T)
            .unwrap();
        for (u, v) in [(0.1, 0.3), (0.6, 0.6), (0.85, 0.2)] {
            let moved = turned.point_at(u, v, T).unwrap();
            assert!(moved.distance(patch.point_at(u + 0.5, v, T).unwrap()) < 1e-12);
        }
        *m.geometry_mut().surface_mut(id).unwrap() = turned;
        let back = Transform2::translation(Vector2::new(-0.5, 0.0));
        for edge in ogeom_topo::explore_unique(&m, &face, ShapeType::Edge).unwrap() {
            let repr = m.node(&edge).unwrap().data().as_edge().unwrap();
            let curves = match repr.pcurve_for(id, edge.location()).cloned() {
                Some(EdgeRepr::Seam {
                    forward, reversed, ..
                }) => vec![forward, reversed],
                Some(EdgeRepr::PCurve { curve, .. }) => vec![curve],
                _ => continue,
            };
            for curve in curves {
                let moved = m
                    .geometry()
                    .pcurve(curve)
                    .unwrap()
                    .transformed(&back, T)
                    .unwrap();
                *m.geometry_mut().pcurve_mut(curve).unwrap() = moved;
            }
        }
    }
    assert_eq!(walls, 1);
    assert!(ogeom_algo::check(&m, &drum, T).unwrap().is_valid());
    let got = volume_properties(&m, &drum, fine(), T).unwrap();
    assert_eq!(got.deflection, 0.0, "the drum was left to the mesh");
    let volume = PI * r * r * h;
    let mut inertia = ogeom_math::Matrix3::ZERO;
    let ixx = volume * (3.0 * r * r + h * h) / 12.0;
    inertia.rows[0][0] = ixx;
    inertia.rows[1][1] = ixx;
    inertia.rows[2][2] = volume * r * r / 2.0;
    let want = MassProperties {
        mass: volume,
        centre: Point::new(0.0, 0.0, h / 2.0),
        inertia,
        deflection: 0.0,
    };
    agree("the turned drum", &got, &want);
}
