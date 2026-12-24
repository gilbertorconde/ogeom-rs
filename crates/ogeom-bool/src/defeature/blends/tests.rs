//! Analytic certificates for candidate shells and corner constraints.
#![allow(clippy::unwrap_used, reason = "test code")]

use super::*;
use core::f64::consts::PI;
use ogeom_algo::{make_edge, make_natural_face};
use ogeom_geom::{CylinderSurface, PlaneSurface, Reversible};
use ogeom_math::{Cylinder, Direction, Frame, Plane, Vector};

const T: Tolerances = Tolerances::millimetres();

#[test]
fn clearance_of_reversed_semicircles() {
    // The vertical sides x = +/-1 are tangent at the ends. Only the
    // interior of the lower semicircle can cross the wall y = -1/2.
    let mut m = Model::new();
    let a = Point::new(1., 0., 0.);
    let b = Point::new(-1., 0., 0.);
    let points = [b, Point::new(-1., -0.5, 0.), Point::new(1., -0.5, 0.), a];
    let wire = ogeom_algo::make_polygon(&mut m, &points, false, T)
        .unwrap()
        .shape;
    let mut edges = m.ordered_children_of(&wire).unwrap();
    let (_, start) = edge_ends(&m, &edges[2]).unwrap();
    let (end, _) = edge_ends(&m, &edges[0]).unwrap();
    let arc = Curve::Circle(CircleCurve::new(Circle::new(Frame::WORLD, 1., T).unwrap()));
    edges.push(
        make_edge_between(&mut m, arc, (0., PI), &start, &end, T)
            .unwrap()
            .shape,
    );
    let base =
        make_face_with_pcurves(&mut m, PlaneSurface::new(Plane::XY).into(), &[edges], T).unwrap();
    let prism = ogeom_algo::make_prism(&mut m, &base.shape, Vector::new(0., 0., 2.), T).unwrap();
    // The certificate keys by node after placements have been baked.
    let prism = baked_where_placed(&mut m, &prism.shape, T).unwrap();
    let shell = m.children_of(&prism.shape).unwrap().remove(0);
    for (normal, crosses) in [(Direction::Z, true), (-Direction::Z, false)] {
        let mut change = ogeom_algo::Reshape::new();
        for edge in explore_unique(&m, &shell, ShapeType::Edge).unwrap() {
            let (Curve::Circle(c), range) = geometry(&m, &edge, T).unwrap() else {
                continue;
            };
            let frame = Frame::new(c.circle().centre(), normal, Direction::X, T).unwrap();
            let arc =
                Curve::Circle(CircleCurve::new(Circle::new(frame, 1., T).unwrap())).reversed();
            let (from, to) = edge_ends(&m, &edge.oriented(Orientation::Forward)).unwrap();
            let new = make_edge_between(&mut m, arc, range, &from, &to, T).unwrap();
            change.replace_at(&edge, new.shape);
        }
        let candidate = change.apply(&mut m, &shell).unwrap();
        let result = clearance::certify(&m, &candidate.shape, T);
        if crosses {
            let err = result.unwrap_err();
            assert!(
                err.to_string().contains("cross or cover another face"),
                "{err}"
            );
        } else {
            result.unwrap();
        }
    }
}

#[test]
fn circular_junction_requires_incidence_and_all_supports() {
    let mut m = Model::new();
    let circle = CircleCurve::new(Circle::new(Frame::WORLD, 1., T).unwrap());
    let wall = make_edge(&mut m, circle.into(), (0., PI), T).unwrap().shape;
    let (start, _) = edge_ends(&m, &wall).unwrap();
    let other = m.add_point(Point::new(0., 1., 0.));
    let rails = |side| {
        [
            Rail {
                edge: wall.clone(),
                side,
            },
            Rail {
                edge: wall.clone(),
                side: 1,
            },
        ]
    };
    let mut bands = [
        Band {
            rails: rails(0),
            crease: circle.into(),
        },
        Band {
            rails: rails(2),
            crease: LineCurve::over(Axis::new(Point::ORIGIN, Direction::Y), 0., 1.)
                .unwrap()
                .into(),
        },
    ];
    let mut face = |surface: SurfaceGeometry| Face {
        shape: make_natural_face(&mut m, surface.clone()).unwrap().shape,
        surface,
    };
    let cylinder = Cylinder::new(Frame::WORLD, 1., T).unwrap();
    let tangent = |x| PlaneSurface::new(Plane::through(Point::new(x, 0., 0.), Direction::X));
    let mut kept = [
        face(CylinderSurface::new(cylinder, (0., 1.)).unwrap().into()),
        face(PlaneSurface::new(Plane::XY).into()),
        face(tangent(1.).into()),
    ];
    let err = junction(&m, &[other], &[0, 1], &[0], &bands, &kept, T).unwrap_err();
    assert!(err.to_string().contains("no wall rail endpoint"), "{err}");
    let group = [start];
    let err = junction(&m, &group, &[0, 1, 2], &[0, 1], &bands, &kept, T).unwrap_err();
    assert!(err.to_string().contains("off a recovered crease"), "{err}");
    let p = Point::new(1., 0., 0.);
    bands[1].crease = LineCurve::over(Axis::new(p, Direction::Y), 0., 1.)
        .unwrap()
        .into();
    kept[2].surface = tangent(2.).into();
    let err = junction(&m, &group, &[0, 1, 2], &[0, 1], &bands, &kept, T).unwrap_err();
    assert!(err.to_string().contains("off a side plane"), "{err}");
}

#[test]
fn nearly_parallel_sides_are_refused_as_such() {
    let mut m = Model::new();
    let tilted = |turn: f64| {
        let normal = Direction::new(Vector::new(0., -turn.sin(), turn.cos()), T).unwrap();
        Plane::through(Point::ORIGIN, normal)
    };
    let mut face = |plane: Plane| {
        let surface: SurfaceGeometry = PlaneSurface::new(plane).into();
        Face {
            shape: make_natural_face(&mut m, surface.clone()).unwrap().shape,
            surface,
        }
    };
    // Within the angular tolerance the planes are one: no single edge.
    let err = intersection(&face(Plane::XY), &face(tilted(1e-13)), T).unwrap_err();
    assert!(err.to_string().contains("too nearly parallel"), "{err}");
    let near = Point::new(1e5, 1e5, 0.);
    let err = meet(Plane::XY, tilted(1e-13), near, T).err().unwrap();
    assert!(err.to_string().contains("too nearly parallel"), "{err}");
    // Past it they cross, but a microradian apart a hundred metres out the
    // planes' stored rounding alone spans more than the confusion distance.
    let err = meet(Plane::XY, tilted(1e-6), near, T).err().unwrap();
    assert!(err.to_string().contains("too near tangent"), "{err}");
    let crease = meet(Plane::XY, tilted(1e-6), Point::new(0., 1., 0.), T).unwrap();
    assert!(crease.axis.location.distance(Point::ORIGIN) <= T.confusion());
    assert!(crease.axis.direction.is_parallel(Direction::X, T));
}
