//! Shelling with walls of their own thickness on chosen faces, against the
//! cavity each face's own wall leaves: the solid's faces each moved in (or
//! out) by their wall's thickness.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use crate::walks;

use ogeom::algo::{check, face_normal, make_box, make_cylinder, volume_properties};
use ogeom::core::Tolerances;
use ogeom::math::{Frame, Point, Transform, Vector};
use ogeom::mesh::Deflection;
use ogeom::offset::{Join, make_thick_solid_varying, make_thick_solid_with};
use ogeom::topo::{Location, Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();
const PI: f64 = core::f64::consts::PI;

fn volume(model: &Model, shape: &Shape) -> f64 {
    let p = volume_properties(model, shape, Deflection::default(), T).unwrap();
    assert!(p.deflection == 0.0, "measured from a mesh");
    p.mass
}

/// The one face whose middle and outward normal pass `pick`.
fn face_where(model: &Model, shape: &Shape, pick: impl Fn(Point, Vector) -> bool) -> Shape {
    let found: Vec<Shape> = explore_unique(model, shape, ShapeType::Face)
        .unwrap()
        .into_iter()
        .filter(|f| {
            let (p, n) = face_normal(model, f, T).unwrap();
            pick(p, n)
        })
        .collect();
    assert_eq!(found.len(), 1, "one face picked");
    found[0].clone()
}

/// A valid solid, walked once each way, of volume `want`.
fn sound(model: &Model, shape: &Shape, want: f64, at: &str) {
    let diagnosis = check(model, shape, T).unwrap();
    assert!(diagnosis.is_valid(), "{at}: {diagnosis}");
    assert_eq!(walks::edges_walked_one_way(model, shape), 0, "{at}");
    let v = volume(model, shape);
    assert!((v - want).abs() < want * 1e-9, "{at}: {v} against {want}");
}

fn has_vertex(model: &Model, shape: &Shape, at: Point) -> bool {
    explore_unique(model, shape, ShapeType::Vertex)
        .unwrap()
        .iter()
        .any(|v| {
            let p = model.node(v).unwrap().data().as_vertex().unwrap().point;
            p.distance(at) < 1e-9
        })
}

/// A box 20 x 10 x 10 with its top, its +x side and its floor.
fn open_box(model: &mut Model) -> (Shape, Shape, Shape, Shape) {
    let solid = make_box(model, Frame::WORLD, (20.0, 10.0, 10.0), T)
        .unwrap()
        .shape;
    let top = face_where(model, &solid, |_, n| n.z > 0.5);
    let side = face_where(model, &solid, |_, n| n.x > 0.5);
    let floor = face_where(model, &solid, |_, n| n.z < -0.5);
    (solid, top, side, floor)
}

/// A box open at the top, walls 1 thick but its +x side 3, and then its
/// floor 2 as well: the cavity is the box with each face moved in by its
/// own wall, `(20 - 1 - 3) x (10 - 2) x (10 - floor)`, and its corner by the
/// thick side is where the three moved planes meet, x = 17, y = 1 and
/// z = floor.
#[test]
fn a_thick_wall_meets_a_thin_wall_and_the_floor_at_their_planes_corner() {
    for floor_wall in [None, Some(2.0)] {
        let mut model = Model::new();
        let (solid, top, side, floor) = open_box(&mut model);
        let mut overrides = vec![(side.clone(), 3.0)];
        if let Some(wall) = floor_wall {
            overrides.push((floor, wall));
        }
        let built = make_thick_solid_varying(
            &mut model,
            &solid,
            std::slice::from_ref(&top),
            1.0,
            &overrides,
            Join::Intersection,
            T,
        )
        .unwrap();
        let z = floor_wall.unwrap_or(1.0);
        let at = format!("floor {floor_wall:?}");
        sound(&model, &built.shape, 2000.0 - 16.0 * 8.0 * (10.0 - z), &at);
        for y in [1.0, 9.0] {
            assert!(
                has_vertex(&model, &built.shape, Point::new(17.0, y, z)),
                "{at}"
            );
        }
        assert!(built.history.is_deleted(&top), "{at}: the opening");
        assert!(
            built.history.modified(&side).iter().any(|f| {
                let (p, n) = face_normal(&model, f, T).unwrap();
                (p.x - 17.0).abs() < 1e-9 && n.x < -0.5
            }),
            "{at}: the thick side's inner wall"
        );
        assert!(
            built.history.modified(&side).iter().any(|f| {
                let (p, n) = face_normal(&model, f, T).unwrap();
                (p.x - 20.0).abs() < 1e-9 && n.x > 0.5
            }),
            "{at}: the thick side's outer wall"
        );
    }
}

/// A cup turned from a drum r = 5, h = 10, open at the top: its bottom 3
/// thick under walls of 1, `pi (r^2 h - (r - 1)^2 (h - 3))`, and its wall 2
/// thick over a bottom of 1, `pi (r^2 h - (r - 2)^2 (h - 1))`.
#[test]
fn a_cup_with_a_thick_bottom_or_wall_measures_its_closed_form() {
    for thick_bottom in [true, false] {
        let mut model = Model::new();
        let solid = make_cylinder(&mut model, Frame::WORLD, 5.0, 10.0, T)
            .unwrap()
            .shape;
        let top = face_where(&model, &solid, |_, n| n.z > 0.5);
        let bottom = face_where(&model, &solid, |_, n| n.z < -0.5);
        let wall = face_where(&model, &solid, |_, n| n.z.abs() < 0.5);
        let (face, own, want) = if thick_bottom {
            (bottom, 3.0, PI * (250.0 - 16.0 * 7.0))
        } else {
            (wall, 2.0, PI * (250.0 - 9.0 * 9.0))
        };
        let built = make_thick_solid_varying(
            &mut model,
            &solid,
            &[top],
            1.0,
            &[(face, own)],
            Join::Intersection,
            T,
        )
        .unwrap();
        sound(
            &model,
            &built.shape,
            want,
            &format!("thick bottom {thick_bottom}"),
        );
    }
}

/// Walls built round the outside, 1 thick but 2 on the +x side, the top
/// open: the box grown to x -1..22, y -1..11, z -1..10, less the box.
#[test]
fn outward_walls_with_one_thicker_side_measure_the_grown_box_less_the_solid() {
    let mut model = Model::new();
    let (solid, top, side, _) = open_box(&mut model);
    let built = make_thick_solid_varying(
        &mut model,
        &solid,
        &[top],
        -1.0,
        &[(side, 2.0)],
        Join::Intersection,
        T,
    )
    .unwrap();
    sound(&model, &built.shape, 23.0 * 12.0 * 11.0 - 2000.0, "outward");
    assert!(has_vertex(
        &model,
        &built.shape,
        Point::new(22.0, -1.0, -1.0)
    ));
}

/// An override equal to the default is none: the same solid as
/// `make_thick_solid_with`, face for face and to the last bit of volume.
#[test]
fn an_override_equal_to_the_default_is_the_plain_shell() {
    let measure = |varying: bool| {
        let mut model = Model::new();
        let (solid, top, side, _) = open_box(&mut model);
        let built = if varying {
            make_thick_solid_varying(
                &mut model,
                &solid,
                &[top],
                1.0,
                &[(side, 1.0)],
                Join::Intersection,
                T,
            )
        } else {
            make_thick_solid_with(&mut model, &solid, &[top], 1.0, Join::Intersection, T)
        }
        .unwrap();
        let faces = explore_unique(&model, &built.shape, ShapeType::Face)
            .unwrap()
            .len();
        (volume(&model, &built.shape), faces)
    };
    let (plain, varying) = (measure(false), measure(true));
    assert_eq!(plain.1, varying.1);
    assert!(
        plain.0.to_bits() == varying.0.to_bits(),
        "{plain:?} against {varying:?}"
    );
}

/// What is not a varying shell is refused by name: an override that is
/// not a positive length, on a removed face or a face of another solid,
/// given twice, or asked with the arc join.
#[test]
fn a_varying_shell_refuses_what_it_does_not_build_by_name() {
    let mut model = Model::new();
    let (solid, top, side, floor) = open_box(&mut model);
    let (other, ..) = open_box(&mut model);
    let foreign = face_where(&model, &other, |_, n| n.x > 0.5);
    let foreign_top = face_where(&model, &other, |_, n| n.z > 0.5);
    let refused = |model: &mut Model, overrides: &[(Shape, f64)], join: Join| {
        make_thick_solid_varying(
            model,
            &solid,
            std::slice::from_ref(&top),
            1.0,
            overrides,
            join,
            T,
        )
        .unwrap_err()
        .to_string()
    };
    for wall in [0.0, -2.0, f64::NAN, f64::INFINITY] {
        let err = refused(&mut model, &[(side.clone(), wall)], Join::Intersection);
        assert!(err.contains("is not a thickness"), "{wall}: {err}");
    }
    let err = refused(&mut model, &[(top.clone(), 2.0)], Join::Intersection);
    assert!(err.contains("is removed"), "{err}");
    let err = refused(&mut model, &[(foreign, 2.0)], Join::Intersection);
    assert!(err.contains("not a face of the solid"), "{err}");
    let err = refused(
        &mut model,
        &[(side.clone(), 2.0), (side.clone(), 3.0)],
        Join::Intersection,
    );
    assert!(err.contains("twice"), "{err}");
    let err = refused(&mut model, &[(floor, 2.0)], Join::Arc);
    assert!(err.contains("the arc join"), "{err}");
    let err = make_thick_solid_varying(
        &mut model,
        &solid,
        &[foreign_top],
        1.0,
        &[(side.clone(), 2.0)],
        Join::Intersection,
        T,
    )
    .unwrap_err()
    .to_string();
    assert!(
        err.contains("removed face is not a face of the solid"),
        "{err}"
    );
}

/// A side wall so thick its moved face reaches or passes the opposite
/// wall's leaves the cavity no room: refused, not built inside out.
#[test]
fn walls_that_leave_the_cavity_no_room_are_refused_by_name() {
    for wall in [19.0, 19.5, 25.0] {
        let mut model = Model::new();
        let (solid, top, side, _) = open_box(&mut model);
        let err = make_thick_solid_varying(
            &mut model,
            &solid,
            &[top],
            1.0,
            &[(side, wall)],
            Join::Intersection,
            T,
        )
        .unwrap_err()
        .to_string();
        assert!(err.contains("collapses"), "{wall}: {err}");
    }
}

/// A box 20 x 20 x 10 with a blind pocket 10 x 10 down to z = 5, opened at
/// its -y side, walls 1 and the pocket's floor `floor` thick. The solid left
/// inside is the box moved in, 18 x 19 x 8, less the pocket moved out,
/// 12 x 12 from z = 5 - floor up to the moved top at z = 9. Once the moved
/// floor reaches the moved bottom at z = 1 the walls cross: refused by name.
#[test]
fn a_pocket_floor_thick_enough_to_cross_the_bottom_is_refused() {
    for floor_wall in [3.5, 4.0, 4.5, 6.0] {
        let mut model = Model::new();
        let block = make_box(&mut model, Frame::WORLD, (20.0, 20.0, 10.0), T)
            .unwrap()
            .shape;
        let pocket_frame = Frame::new(
            Point::new(5.0, 5.0, 5.0),
            ogeom::math::Direction::Z,
            ogeom::math::Direction::X,
            T,
        )
        .unwrap();
        let pocket = make_box(&mut model, pocket_frame, (10.0, 10.0, 6.0), T)
            .unwrap()
            .shape;
        let solid = ogeom::boolean::cut(&mut model, &block, &pocket, T)
            .unwrap()
            .shape;
        let front = face_where(&model, &solid, |p, n| n.y < -0.5 && p.y.abs() < 1e-9);
        let floor = face_where(&model, &solid, |p, n| n.z > 0.5 && (p.z - 5.0).abs() < 1e-9);
        let built = make_thick_solid_varying(
            &mut model,
            &solid,
            &[front],
            1.0,
            &[(floor, floor_wall)],
            Join::Intersection,
            T,
        );
        if floor_wall < 4.0 {
            let built = built.unwrap();
            let cavity = 18.0 * 19.0 * 8.0 - 144.0 * (4.0 + floor_wall);
            sound(&model, &built.shape, 3500.0 - cavity, "pocket");
        } else {
            let err = built.unwrap_err().to_string();
            let want = if floor_wall == 4.0 {
                "the walls of different thickness run into each other"
            } else {
                "the offset runs the solid's faces through each other"
            };
            assert!(err.contains(want), "{floor_wall}: {err}");
        }
    }
}

/// A thin chamfer, 0.5 across the edge between the +x side and the floor,
/// under walls of 0.2: its short edges run from the side down to the floor.
/// With the side's wall 3 the moved side passes the chamfer's foot, the
/// chamfer's short edges would run the other way, and the shell is refused
/// by name rather than built with its faces crossed.
#[test]
fn a_thin_chamfer_beside_a_thick_wall_is_refused_by_name() {
    let mut model = Model::new();
    let (solid, _, _, _) = open_box(&mut model);
    let edge = explore_unique(&model, &solid, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .find(|e| {
            let vs = explore_unique(&model, e, ShapeType::Vertex).unwrap();
            vs.iter().all(|v| {
                let p = model.node(v).unwrap().data().as_vertex().unwrap().point;
                (p.x - 20.0).abs() < 1e-9 && p.z.abs() < 1e-9
            })
        })
        .unwrap();
    let solid = ogeom::fillet::BlendRequest::new()
        .chamfer([edge], 0.5)
        .build(&mut model, &solid, T)
        .unwrap()
        .shape;
    let top = face_where(&model, &solid, |_, n| n.z > 0.99);
    let side = face_where(&model, &solid, |_, n| n.x > 0.99);
    let plain = make_thick_solid_varying(
        &mut model,
        &solid,
        std::slice::from_ref(&top),
        0.2,
        &[],
        Join::Intersection,
        T,
    );
    assert!(plain.is_ok(), "{:?}", plain.err());
    let err = make_thick_solid_varying(
        &mut model,
        &solid,
        std::slice::from_ref(&top),
        0.2,
        &[(side.clone(), 3.0)],
        Join::Intersection,
        T,
    )
    .unwrap_err()
    .to_string();
    assert!(err.contains("end for end"), "{err}");
    let err = make_thick_solid_varying(
        &mut model,
        &solid,
        std::slice::from_ref(&top),
        0.2,
        &[(side.clone(), 0.3 + 0.2 * std::f64::consts::SQRT_2)],
        Join::Intersection,
        T,
    )
    .unwrap_err()
    .to_string();
    assert!(err.contains("collapses an edge"), "{err}");
}

/// A box with its +x, -y vertical edge rounded: the round is tangent to the
/// +x side. Walls of different thickness on the two are refused by name;
/// so is a varying shell whose opening is the round, tangent to its
/// neighbours.
#[test]
fn walls_of_different_thickness_across_a_smooth_edge_are_refused_by_name() {
    let mut model = Model::new();
    let (solid, _, _, _) = open_box(&mut model);
    let edge = explore_unique(&model, &solid, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .find(|e| {
            let vs = explore_unique(&model, e, ShapeType::Vertex).unwrap();
            vs.iter().all(|v| {
                let p = model.node(v).unwrap().data().as_vertex().unwrap().point;
                (p.x - 20.0).abs() < 1e-9 && p.y.abs() < 1e-9
            })
        })
        .unwrap();
    let solid = ogeom::fillet::BlendRequest::new()
        .round([edge], 2.0)
        .build(&mut model, &solid, T)
        .unwrap()
        .shape;
    let top = face_where(&model, &solid, |_, n| n.z > 0.99);
    let floor = face_where(&model, &solid, |_, n| n.z < -0.99);
    let side = face_where(&model, &solid, |_, n| n.x > 0.99);
    let round = explore_unique(&model, &solid, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| {
            let (_, n) = face_normal(&model, f, T).unwrap();
            n.x > 0.1 && n.x < 0.99 && n.y < -0.1
        })
        .unwrap();
    let err = make_thick_solid_varying(
        &mut model,
        &solid,
        std::slice::from_ref(&top),
        1.0,
        &[(side, 3.0)],
        Join::Intersection,
        T,
    )
    .unwrap_err()
    .to_string();
    assert!(err.contains("meeting tangentially"), "{err}");
    let err = make_thick_solid_varying(
        &mut model,
        &solid,
        &[round],
        1.0,
        &[(floor, 2.0)],
        Join::Intersection,
        T,
    )
    .unwrap_err()
    .to_string();
    assert!(err.contains("tangent neighbour"), "{err}");
}

/// Walls of one thickness on a round and the wall it is tangent to, the
/// floor 2: the box 20 x 10 x 10 with its +x, -y vertical edge rounded to 2,
/// open at the top. The cavity is 18 x 8 with its corner rounded to 1, from
/// z = 2 up: the shell is `10 (196 + pi) - 8 (143 + pi / 4) = 816 + 8 pi`.
#[test]
fn equal_walls_across_a_smooth_edge_build_beside_a_thicker_floor() {
    let mut model = Model::new();
    let (solid, _, _, _) = open_box(&mut model);
    let edge = explore_unique(&model, &solid, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .find(|e| {
            let vs = explore_unique(&model, e, ShapeType::Vertex).unwrap();
            vs.iter().all(|v| {
                let p = model.node(v).unwrap().data().as_vertex().unwrap().point;
                (p.x - 20.0).abs() < 1e-9 && p.y.abs() < 1e-9
            })
        })
        .unwrap();
    let solid = ogeom::fillet::BlendRequest::new()
        .round([edge], 2.0)
        .build(&mut model, &solid, T)
        .unwrap()
        .shape;
    let top = face_where(&model, &solid, |_, n| n.z > 0.99);
    let floor = face_where(&model, &solid, |_, n| n.z < -0.99);
    let built = make_thick_solid_varying(
        &mut model,
        &solid,
        &[top],
        1.0,
        &[(floor, 2.0)],
        Join::Intersection,
        T,
    )
    .unwrap();
    sound(&model, &built.shape, 816.0 + 8.0 * PI, "round");
}

/// On a placed solid, where walls differ, a removed face of another solid
/// is named as such.
#[test]
fn a_placed_solid_names_a_foreign_removed_face() {
    let mut model = Model::new();
    let (solid, _, side, _) = open_box(&mut model);
    let datum = model.add_datum(Transform::translation(Vector::new(5.0, -3.0, 2.0)));
    let solid = solid.located(Location::of(datum));
    let side = side.located(Location::of(datum));
    let (_, other_top, _, _) = open_box(&mut model);
    let err = make_thick_solid_varying(
        &mut model,
        &solid,
        &[other_top],
        1.0,
        &[(side, 2.0)],
        Join::Intersection,
        T,
    )
    .unwrap_err()
    .to_string();
    assert!(
        err.contains("a removed face is not a face of the solid"),
        "{err}"
    );
}
