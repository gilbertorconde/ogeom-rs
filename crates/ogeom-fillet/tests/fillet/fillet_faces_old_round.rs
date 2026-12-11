//! `fillet_faces` asked for a ball no larger than the round already
//! between the two faces: the ball touches the faces' surfaces only on the
//! strip that round took off them, so no ball of it rolls on the faces, and
//! the refusal says so by name, whichever check met it first.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_core::Tolerances;
use ogeom_geom::SurfaceKind;
use ogeom_math::{Frame, Point, Vector};
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

const NAMED: &str = "no larger than the round already on this crease";

fn kind(m: &Model, face: &Shape) -> SurfaceKind {
    use ogeom_geom::Surface as _;
    let data = m.node(face).unwrap().data().as_face().unwrap();
    m.geometry().surface(data.surface).unwrap().kind()
}

/// The face of `want` holding the point `at`, a point of its surface.
fn face_at(m: &Model, solid: &Shape, want: SurfaceKind, at: Point) -> Shape {
    let found: Vec<Shape> = explore_unique(m, solid, ShapeType::Face)
        .unwrap()
        .into_iter()
        .filter(|f| kind(m, f) == want)
        .filter(|f| on_face(m, f, at))
        .collect();
    let [face] = found.as_slice() else {
        panic!("{} faces of {want:?} at {at:?}", found.len());
    };
    face.clone()
}

fn on_face(m: &Model, face: &Shape, at: Point) -> bool {
    ogeom_algo::classify_on_face(m, face, at, ogeom_mesh::Deflection::default(), T).unwrap()
        == ogeom_algo::Containment::In
}

/// The edges `a` and `b` share.
fn shared(m: &Model, a: &Shape, b: &Shape) -> Vec<Shape> {
    let of_b = explore_unique(m, b, ShapeType::Edge).unwrap();
    explore_unique(m, a, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| of_b.iter().any(|o| o.is_same(e)))
        .collect()
}

/// A 4 mm cube with a 2 by 2 notch taken off along its top `x = 4` edge,
/// the notch's inner crease (floor `z = 2`, wall `x = 2`) rounded 0.5:
/// the floor and the wall after it. The ball `fillet_faces` rolls in
/// front of both stands in the notch.
fn rounded_notch(m: &mut Model) -> (Shape, Shape) {
    let cube = ogeom_algo::make_box(m, Frame::WORLD, (4.0, 4.0, 4.0), T)
        .unwrap()
        .shape;
    let cutter = ogeom_algo::make_box(
        m,
        Frame::new(
            Point::new(2.0, -1.0, 2.0),
            ogeom_math::Direction::Z,
            ogeom_math::Direction::X,
            T,
        )
        .unwrap(),
        (3.0, 6.0, 3.0),
        T,
    )
    .unwrap()
    .shape;
    let notched = ogeom_bool::cut(m, &cube, &cutter, T).unwrap().shape;
    let floor = face_at(m, &notched, SurfaceKind::Plane, Point::new(3.0, 2.0, 2.0));
    let wall = face_at(m, &notched, SurfaceKind::Plane, Point::new(2.0, 2.0, 3.0));
    let rounded = ogeom_fillet::BlendRequest::new()
        .round(shared(m, &floor, &wall), 0.5)
        .build(m, &notched, T)
        .unwrap()
        .shape;
    (
        face_at(m, &rounded, SurfaceKind::Plane, Point::new(3.5, 2.0, 2.0)),
        face_at(m, &rounded, SurfaceKind::Plane, Point::new(2.0, 2.0, 3.5)),
    )
}

/// Two planes square to each other: a ball of radius `r` in front of both
/// touches each the radius from the crease, so one a hair narrower than
/// the 0.5 round touches the floor and the wall where the round took them
/// off, and is refused by name.
#[test]
fn a_ball_a_hair_narrower_than_a_round_between_two_planes_is_refused_by_name() {
    let mut m = Model::new();
    let (floor, wall) = rounded_notch(&mut m);
    let r = 0.4995;
    // The ball's closed-form contacts lie off the faces.
    assert!(!on_face(&m, &floor, Point::new(2.0 + r, 2.0, 2.0)));
    assert!(!on_face(&m, &wall, Point::new(2.0, 2.0, 2.0 + r)));
    for trim in [false, true] {
        let refused = ogeom_fillet::fillet_faces(&mut m, &floor, &wall, r, trim, T).unwrap_err();
        assert!(refused.to_string().contains(NAMED), "{refused}");
    }
}

/// A ball much smaller than the round misses the faces as plainly, and is
/// refused under the same name.
#[test]
fn a_ball_well_inside_a_round_between_two_planes_is_refused_by_name() {
    let mut m = Model::new();
    let (floor, wall) = rounded_notch(&mut m);
    assert!(!on_face(&m, &floor, Point::new(2.2, 2.0, 2.0)));
    let refused = ogeom_fillet::fillet_faces(&mut m, &floor, &wall, 0.2, false, T).unwrap_err();
    assert!(refused.to_string().contains(NAMED), "{refused}");
}

/// A ball larger than the round touches both faces the radius from the
/// crease and is built: its round's contact edges lie the radius from the
/// crease along each face.
#[test]
fn a_ball_wider_than_a_round_between_two_planes_still_builds() {
    let mut m = Model::new();
    let (floor, wall) = rounded_notch(&mut m);
    let r = 0.8;
    let built = ogeom_fillet::fillet_faces(&mut m, &floor, &wall, r, false, T).unwrap();
    let mut seen = 0;
    for edge in explore_unique(&m, &built.shape, ShapeType::Edge).unwrap() {
        let ends: Vec<Point> = explore_unique(&m, &edge, ShapeType::Vertex)
            .unwrap()
            .iter()
            .map(|v| m.node(v).unwrap().data().as_vertex().unwrap().point)
            .collect();
        let [p, q] = ends.as_slice() else {
            continue;
        };
        // A contact edge runs along y; the round's ends cross it.
        if (*q - *p).dot(Vector::new(0.0, 1.0, 0.0)).abs() < 1.0 {
            continue;
        }
        let on_floor = (p.z - 2.0).abs() < 1e-7 && (p.x - (2.0 + r)).abs() < 1e-7;
        let on_wall = (p.x - 2.0).abs() < 1e-7 && (p.z - (2.0 + r)).abs() < 1e-7;
        assert!(on_floor || on_wall, "contact edge at {p:?}");
        seen += 1;
    }
    assert_eq!(seen, 2);
}

/// A cube's convex edge rounded 0.5: no ball stands in front of both the
/// top and the side whatever its size, so a narrower ball is refused for
/// that, not under the old round's name.
#[test]
fn a_ball_on_the_back_of_a_convex_round_is_not_blamed_on_it() {
    let mut m = Model::new();
    let cube = ogeom_algo::make_box(&mut m, Frame::WORLD, (4.0, 4.0, 4.0), T)
        .unwrap()
        .shape;
    let top = face_at(&m, &cube, SurfaceKind::Plane, Point::new(2.0, 2.0, 4.0));
    let side = face_at(&m, &cube, SurfaceKind::Plane, Point::new(4.0, 2.0, 2.0));
    let rounded = ogeom_fillet::BlendRequest::new()
        .round(shared(&m, &top, &side), 0.5)
        .build(&mut m, &cube, T)
        .unwrap()
        .shape;
    let top = face_at(&m, &rounded, SurfaceKind::Plane, Point::new(1.0, 2.0, 4.0));
    let side = face_at(&m, &rounded, SurfaceKind::Plane, Point::new(4.0, 2.0, 1.0));
    let refused = ogeom_fillet::fillet_faces(&mut m, &top, &side, 0.4995, false, T).unwrap_err();
    assert!(!refused.to_string().contains(NAMED), "{refused}");
}

/// A post standing on a plate, the crease between the plate's top and the
/// post's wall rounded 0.4, then the two faces rounded by a ball a
/// thousandth narrower: the curved pair's refusal is named the same way.
#[test]
fn a_ball_a_hair_narrower_than_a_round_at_a_post_s_foot_is_refused_by_name() {
    let mut m = Model::new();
    let plate = ogeom_algo::make_box(
        &mut m,
        Frame::new(
            Point::new(-5.0, -5.0, 0.0),
            ogeom_math::Direction::Z,
            ogeom_math::Direction::X,
            T,
        )
        .unwrap(),
        (10.0, 10.0, 2.0),
        T,
    )
    .unwrap()
    .shape;
    let post = ogeom_algo::make_cylinder(
        &mut m,
        Frame::about(Point::new(0.0, 0.0, 1.0), ogeom_math::Direction::Z),
        1.5,
        4.0,
        T,
    )
    .unwrap()
    .shape;
    let sharp = ogeom_bool::fuse(&mut m, &plate, &post, T).unwrap().shape;
    let wall = face_at(&m, &sharp, SurfaceKind::Cylinder, Point::new(0.9, 1.2, 4.0));
    let top = face_at(&m, &sharp, SurfaceKind::Plane, Point::new(4.0, 0.0, 2.0));
    let rounded = ogeom_fillet::BlendRequest::new()
        .round(shared(&m, &wall, &top), 0.4)
        .build(&mut m, &sharp, T)
        .unwrap()
        .shape;
    let wall = face_at(
        &m,
        &rounded,
        SurfaceKind::Cylinder,
        Point::new(0.9, 1.2, 4.0),
    );
    let top = face_at(&m, &rounded, SurfaceKind::Plane, Point::new(4.0, 0.0, 2.0));
    // The ball's contact on the top, the radius out from where its foot
    // leaves the wall, lies where the round took the top off.
    assert!(!on_face(&m, &top, Point::new(1.5 + 0.3996, 0.0, 2.0)));
    let refused = ogeom_fillet::fillet_faces(&mut m, &wall, &top, 0.3996, false, T).unwrap_err();
    assert!(refused.to_string().contains(NAMED), "{refused}");
}
