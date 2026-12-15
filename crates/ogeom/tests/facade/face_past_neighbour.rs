//! A face offset or moved past its neighbours: the solid less (or joined
//! with) the slab the face sweeps, each case measured against its closed
//! form.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use crate::walks;
use ogeom::algo::{check, face_normal, make_box, make_cylinder, volume_properties};
use ogeom::core::Tolerances;
use ogeom::math::{Direction, Frame, Point, Transform, Vector};
use ogeom::mesh::Deflection;
use ogeom::offset::{move_faces, offset_faces};
use ogeom::topo::{Model, Shape, ShapeType, explore_unique};
use std::f64::consts::PI;

const T: Tolerances = Tolerances::millimetres();

fn at(x: f64, y: f64, z: f64) -> Frame {
    Frame::new(Point::new(x, y, z), Direction::Z, Direction::X, T).unwrap()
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

/// A valid solid, one shell, each edge walked once each way, of volume
/// `want` integrated exactly.
fn sound(model: &Model, shape: &Shape, want: f64, at: &str) {
    let diagnosis = check(model, shape, T).unwrap();
    assert!(diagnosis.is_valid(), "{at}: {diagnosis}");
    assert_eq!(
        explore_unique(model, shape, ShapeType::Shell)
            .unwrap()
            .len(),
        1,
        "{at}"
    );
    assert_eq!(walks::edges_walked_one_way(model, shape), 0, "{at}");
    let p = volume_properties(model, shape, Deflection::default(), T).unwrap();
    assert!(p.deflection == 0.0, "{at}: measured from a mesh");
    assert!(
        (p.mass - want).abs() < want * 1e-9,
        "{at}: {} against {want}",
        p.mass
    );
}

fn faces(model: &Model, shape: &Shape) -> usize {
    explore_unique(model, shape, ShapeType::Face).unwrap().len()
}

/// The one image `face` has in `built`'s history, and its middle and normal.
fn image(model: &Model, built: &ogeom::algo::Built, face: &Shape) -> (Point, Vector) {
    let images = built.history.modified(face);
    assert_eq!(images.len(), 1, "one image");
    face_normal(model, &images[0], T).unwrap()
}

/// A block 20 x 20 x 10 with a boss 10 x 10 x 3 on the middle of its top,
/// and the boss's top: 4300 in all.
fn bossed(model: &mut Model) -> (Shape, Shape) {
    let block = make_box(model, at(0.0, 0.0, 0.0), (20.0, 20.0, 10.0), T)
        .unwrap()
        .shape;
    let boss = make_box(model, at(5.0, 5.0, 10.0), (10.0, 10.0, 3.0), T)
        .unwrap()
        .shape;
    let solid = ogeom::boolean::fuse(model, &block, &boss, T).unwrap().shape;
    let top = face_where(model, &solid, |p, n| {
        n.z > 0.99 && (p.z - 13.0).abs() < 1e-9
    });
    (solid, top)
}

/// The boss top pushed down by `d`. Down 3 it is flush: the block alone,
/// 4000, its top in two faces, the moved top its own face at z = 10 in the
/// block's top (seven faces). Down 5 the boss is a pocket 2 deep, 4300
/// less the slab 100 x 5 = 3800, the top its floor at z = 8. Down 12 the
/// slab lies wholly in the solid: 4300 - 1200 = 3100. Down 14 the pocket
/// runs through the block: 4300 - 300 - 1000 = 3000, the top gone.
#[test]
fn a_boss_top_pushed_down_past_the_base_is_the_solid_less_its_slab() {
    for (d, want, floor) in [
        (-3.0, 4000.0, Some(10.0)),
        (-5.0, 3800.0, Some(8.0)),
        (-12.0, 3100.0, Some(1.0)),
        (-14.0, 3000.0, None),
    ] {
        let mut model = Model::new();
        let (solid, top) = bossed(&mut model);
        let built = offset_faces(&mut model, &solid, std::slice::from_ref(&top), d, T).unwrap();
        let label = format!("down {}", -d);
        sound(&model, &built.shape, want, &label);
        match floor {
            Some(z) => {
                let (p, n) = image(&model, &built, &top);
                assert!((p.z - z).abs() < 1e-9 && n.z > 0.99, "{label}: {p:?} {n:?}");
            }
            None => assert!(built.history.is_deleted(&top), "{label}: the top is gone"),
        }
        if d == -3.0 {
            assert_eq!(
                faces(&model, &built.shape),
                7,
                "{label}: the moved top kept"
            );
        }
    }
}

/// A pocket 10 x 10 x 4 in the block's top, its floor pushed up: by 4 the
/// pocket fills, the block alone at 4000, the moved floor its own face in
/// the top (seven faces); by 6 the floor stands 2 above the top, a boss: 4000 + 200.
#[test]
fn a_pocket_floor_pushed_up_past_the_top_becomes_a_boss() {
    for (d, want) in [(4.0, 4000.0), (6.0, 4200.0)] {
        let mut model = Model::new();
        let block = make_box(&mut model, at(0.0, 0.0, 0.0), (20.0, 20.0, 10.0), T)
            .unwrap()
            .shape;
        let pocket = make_box(&mut model, at(5.0, 5.0, 6.0), (10.0, 10.0, 5.0), T)
            .unwrap()
            .shape;
        let solid = ogeom::boolean::cut(&mut model, &block, &pocket, T)
            .unwrap()
            .shape;
        let floor = face_where(&model, &solid, |p, n| {
            n.z > 0.99 && (p.z - 6.0).abs() < 1e-9
        });
        let built = offset_faces(&mut model, &solid, std::slice::from_ref(&floor), d, T).unwrap();
        let label = format!("up {d}");
        sound(&model, &built.shape, want, &label);
        if d == 4.0 {
            assert_eq!(
                faces(&model, &built.shape),
                7,
                "{label}: the moved floor kept"
            );
        }
        let (p, n) = image(&model, &built, &floor);
        assert!(
            (p.z - (6.0 + d)).abs() < 1e-9 && n.z > 0.99,
            "{label}: {p:?}"
        );
    }
}

/// A round boss, radius 3 and 3 high, its top pushed down 5: a round
/// pocket 2 deep, 4000 - 18 pi, the top its floor at z = 8.
#[test]
fn a_round_boss_pushed_past_the_base_is_a_round_pocket() {
    let mut model = Model::new();
    let block = make_box(&mut model, at(0.0, 0.0, 0.0), (20.0, 20.0, 10.0), T)
        .unwrap()
        .shape;
    let boss = make_cylinder(&mut model, at(10.0, 10.0, 10.0), 3.0, 3.0, T)
        .unwrap()
        .shape;
    let solid = ogeom::boolean::fuse(&mut model, &block, &boss, T)
        .unwrap()
        .shape;
    let top = face_where(&model, &solid, |p, n| {
        n.z > 0.99 && (p.z - 13.0).abs() < 1e-9
    });
    let built = offset_faces(&mut model, &solid, std::slice::from_ref(&top), -5.0, T).unwrap();
    sound(&model, &built.shape, 4000.0 - 18.0 * PI, "round");
    let (p, n) = image(&model, &built, &top);
    assert!((p.z - 8.0).abs() < 1e-9 && n.z > 0.99, "{p:?}");
}

/// A box 20 x 10 x 10 with a chamfer 1 across the edge under its +x side,
/// the side pushed in: by 1 the chamfer shrinks away exactly, the box 19
/// long at 1900 with six faces. By 2 the chamfer is passed whole, the
/// floor beyond it holding the move: the box 18 long, 1800.
#[test]
fn a_side_pushed_to_a_chamfers_far_edge_and_past_it_leaves_a_plain_box() {
    for (d, want) in [(-1.0, 1900.0), (-2.0, 1800.0)] {
        let mut model = Model::new();
        let block = make_box(&mut model, at(0.0, 0.0, 0.0), (20.0, 10.0, 10.0), T)
            .unwrap()
            .shape;
        let edge = explore_unique(&model, &block, ShapeType::Edge)
            .unwrap()
            .into_iter()
            .find(|e| {
                explore_unique(&model, e, ShapeType::Vertex)
                    .unwrap()
                    .iter()
                    .all(|v| {
                        let p = model.node(v).unwrap().data().as_vertex().unwrap().point;
                        (p.x - 20.0).abs() < 1e-9 && p.z.abs() < 1e-9
                    })
            })
            .unwrap();
        let solid = ogeom::fillet::BlendRequest::new()
            .chamfer([edge], 1.0)
            .build(&mut model, &block, T)
            .unwrap()
            .shape;
        let side = face_where(&model, &solid, |_, n| n.x > 0.99);
        let moved = offset_faces(&mut model, &solid, std::slice::from_ref(&side), d, T);
        let label = format!("in {}", -d);
        let built = moved.unwrap();
        sound(&model, &built.shape, want, &label);
        assert_eq!(faces(&model, &built.shape), 6, "{label}");
        let (p, n) = image(&model, &built, &side);
        assert!(
            (p.x - (20.0 + d)).abs() < 1e-9 && n.x > 0.99,
            "{label}: {p:?}"
        );
    }
}

/// A translation moves a plane as far as its part along the normal does:
/// the boss top moved by (1, 2, -5) is the top pushed down 5, 3800.
#[test]
fn a_boss_top_translated_past_the_base_is_its_offset_along_the_normal() {
    let mut model = Model::new();
    let (solid, top) = bossed(&mut model);
    let by = Transform::translation(Vector::new(1.0, 2.0, -5.0));
    let built = move_faces(&mut model, &solid, std::slice::from_ref(&top), &by, T).unwrap();
    sound(&model, &built.shape, 3800.0, "translated");
}

/// A move the one-for-one rebuild builds is built as it was: the round
/// boss's top pushed down 2 keeps a boss 1 high, 4000 + 9 pi, its top
/// modified into the one face at z = 11.
#[test]
fn a_move_within_the_neighbours_is_built_as_before() {
    let mut model = Model::new();
    let block = make_box(&mut model, at(0.0, 0.0, 0.0), (20.0, 20.0, 10.0), T)
        .unwrap()
        .shape;
    let boss = make_cylinder(&mut model, at(10.0, 10.0, 10.0), 3.0, 3.0, T)
        .unwrap()
        .shape;
    let solid = ogeom::boolean::fuse(&mut model, &block, &boss, T)
        .unwrap()
        .shape;
    let top = face_where(&model, &solid, |p, n| {
        n.z > 0.99 && (p.z - 13.0).abs() < 1e-9
    });
    let built = offset_faces(&mut model, &solid, std::slice::from_ref(&top), -2.0, T).unwrap();
    sound(&model, &built.shape, 4000.0 + 9.0 * PI, "within");
    assert_eq!(faces(&model, &built.shape), faces(&model, &solid));
    let (p, n) = image(&model, &built, &top);
    assert!((p.z - 11.0).abs() < 1e-9 && n.z > 0.99, "{p:?}");
}

/// A move past the neighbours that no exact slab builds, or whose result
/// is no single solid, is refused by name.
#[test]
fn moves_past_the_neighbours_that_are_not_built_are_refused_by_name() {
    // Swept through the whole solid.
    let mut model = Model::new();
    let block = make_box(&mut model, at(0.0, 0.0, 0.0), (20.0, 10.0, 10.0), T)
        .unwrap()
        .shape;
    let side = face_where(&model, &block, |_, n| n.x > 0.99);
    let err = offset_faces(&mut model, &block, &[side], -25.0, T)
        .unwrap_err()
        .to_string();
    assert!(err.contains("leave nothing"), "{err}");

    // A side swept past the whole footprint of a boss leaves it floating.
    let mut model = Model::new();
    let block = make_box(&mut model, at(0.0, 0.0, 0.0), (20.0, 10.0, 10.0), T)
        .unwrap()
        .shape;
    let boss = make_box(&mut model, at(16.0, 2.0, 10.0), (3.0, 3.0, 3.0), T)
        .unwrap()
        .shape;
    let solid = ogeom::boolean::fuse(&mut model, &block, &boss, T)
        .unwrap()
        .shape;
    let side = face_where(&model, &solid, |p, n| {
        n.x > 0.99 && (p.x - 20.0).abs() < 1e-9
    });
    let err = offset_faces(&mut model, &solid, &[side], -5.0, T)
        .unwrap_err()
        .to_string();
    assert!(err.contains("cut the solid apart"), "{err}");

    // The boss top and the block's bottom translated down together: the
    // top moves into the solid, the bottom out of it.
    let mut model = Model::new();
    let (solid, top) = bossed(&mut model);
    let bottom = face_where(&model, &solid, |_, n| n.z < -0.99);
    let by = Transform::translation(Vector::new(0.0, 0.0, -5.0));
    let err = move_faces(&mut model, &solid, &[top, bottom], &by, T)
        .unwrap_err()
        .to_string();
    assert!(err.contains("both into and out of"), "{err}");

    // A side pushed past a round whose axis runs across the move: no slab
    // is exact (the round neither holds the move nor is a plane), and the
    // rebuild's own refusal stands.
    let mut model = Model::new();
    let block = make_box(&mut model, at(0.0, 0.0, 0.0), (20.0, 10.0, 10.0), T)
        .unwrap()
        .shape;
    let edge = explore_unique(&model, &block, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .find(|e| {
            explore_unique(&model, e, ShapeType::Vertex)
                .unwrap()
                .iter()
                .all(|v| {
                    let p = model.node(v).unwrap().data().as_vertex().unwrap().point;
                    (p.x - 20.0).abs() < 1e-9 && (p.z - 10.0).abs() < 1e-9
                })
        })
        .unwrap();
    let solid = ogeom::fillet::BlendRequest::new()
        .round([edge], 2.0)
        .build(&mut model, &block, T)
        .unwrap()
        .shape;
    let side = face_where(&model, &solid, |_, n| n.x > 0.99);
    let err = offset_faces(&mut model, &solid, &[side], -5.0, T)
        .unwrap_err()
        .to_string();
    assert!(err.contains("two tangent faces"), "{err}");
}

/// The round boss's top and its wall moved together: down its axis the
/// wall stands still and the top is pushed down 5, 4000 - 18 pi. Moved
/// sideways as well, the wall would move: no slab is exact, and the
/// rebuild's refusal stands rather than the sideways part being dropped.
#[test]
fn a_curved_face_moves_past_its_neighbours_only_along_its_surface() {
    for (by, want) in [
        (Vector::new(0.0, 0.0, -5.0), Some(4000.0 - 18.0 * PI)),
        (Vector::new(0.0, 1.0, -5.0), None),
    ] {
        let mut model = Model::new();
        let block = make_box(&mut model, at(0.0, 0.0, 0.0), (20.0, 20.0, 10.0), T)
            .unwrap()
            .shape;
        let boss = make_cylinder(&mut model, at(10.0, 10.0, 10.0), 3.0, 3.0, T)
            .unwrap()
            .shape;
        let solid = ogeom::boolean::fuse(&mut model, &block, &boss, T)
            .unwrap()
            .shape;
        let top = face_where(&model, &solid, |p, n| {
            n.z > 0.99 && (p.z - 13.0).abs() < 1e-9
        });
        let wall = face_where(&model, &solid, |_, n| {
            n.z.abs() < 0.5 && (n.x.abs() < 0.99 && n.y.abs() < 0.99)
        });
        let moved = move_faces(
            &mut model,
            &solid,
            &[top, wall],
            &Transform::translation(by),
            T,
        );
        match want {
            Some(want) => sound(&model, &moved.unwrap().shape, want, "along the axis"),
            None => {
                let err = moved.unwrap_err().to_string();
                assert!(err.contains("no longer meet along the edge"), "{err}");
            }
        }
    }
}

/// A box 20 x 10 x 10 with a chamfer 1 across the edge over its +x side
/// and a boss 2 x 2 x 2 on its top from x = 16.5, the side pushed in 2:
/// the chamfer is passed whole, and the slab behind it would notch the
/// boss standing over x = 18: refused by name.
#[test]
fn a_side_pushed_past_a_top_chamfer_beside_a_boss_is_refused() {
    let mut model = Model::new();
    let block = make_box(&mut model, at(0.0, 0.0, 0.0), (20.0, 10.0, 10.0), T)
        .unwrap()
        .shape;
    let edge = explore_unique(&model, &block, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .find(|e| {
            explore_unique(&model, e, ShapeType::Vertex)
                .unwrap()
                .iter()
                .all(|v| {
                    let p = model.node(v).unwrap().data().as_vertex().unwrap().point;
                    (p.x - 20.0).abs() < 1e-9 && (p.z - 10.0).abs() < 1e-9
                })
        })
        .unwrap();
    let chamfered = ogeom::fillet::BlendRequest::new()
        .chamfer([edge], 1.0)
        .build(&mut model, &block, T)
        .unwrap()
        .shape;
    let boss = make_box(&mut model, at(16.5, 4.0, 10.0), (2.0, 2.0, 2.0), T)
        .unwrap()
        .shape;
    let solid = ogeom::boolean::fuse(&mut model, &chamfered, &boss, T)
        .unwrap()
        .shape;
    let side = face_where(&model, &solid, |p, n| {
        n.x > 0.99 && (p.x - 20.0).abs() < 1e-9
    });
    let err = offset_faces(&mut model, &solid, std::slice::from_ref(&side), -2.0, T)
        .unwrap_err()
        .to_string();
    assert!(err.contains("would stand as a face of the result"), "{err}");
}

/// A bar 10 deep on the profile `xz` in the plane y = 0, its +x side the
/// face at x = 20 between the first two points' heights.
fn bar(model: &mut Model, xz: &[(f64, f64)]) -> Shape {
    let corners: Vec<Point> = xz.iter().map(|&(x, z)| Point::new(x, 0.0, z)).collect();
    let wire = ogeom::algo::make_polygon(model, &corners, true, T)
        .unwrap()
        .shape;
    let profile = ogeom::algo::make_face(
        model,
        ogeom::geom::PlaneSurface::new(ogeom::math::Plane::new(
            Frame::new(Point::ORIGIN, Direction::Y, Direction::X, T).unwrap(),
        ))
        .into(),
        &[wire],
        T,
    )
    .unwrap()
    .shape;
    let bar = ogeom::algo::make_prism(model, &profile, Vector::new(0.0, 10.0, 0.0), T)
        .unwrap()
        .shape;
    if volume_properties(model, &bar, Deflection::default(), T)
        .unwrap()
        .mass
        < 0.0
    {
        bar.reversed()
    } else {
        bar
    }
}

/// A bar on the profile (0, 0) (20, 0) (20, 9) (19, 8) (0, 8): a lip over
/// its +x side leaning back to the top, 160.5 x 10 = 1605. The side pushed
/// in 2 passes the lip's face whole, and the lip faces against the move:
/// the space beyond it would be swept. Refused by name rather than left a
/// sliver.
#[test]
fn a_side_pushed_past_a_dovetail_lip_is_refused() {
    let mut model = Model::new();
    let corners = [
        Point::new(0.0, 0.0, 0.0),
        Point::new(20.0, 0.0, 0.0),
        Point::new(20.0, 0.0, 9.0),
        Point::new(19.0, 0.0, 8.0),
        Point::new(0.0, 0.0, 8.0),
    ];
    let wire = ogeom::algo::make_polygon(&mut model, &corners, true, T)
        .unwrap()
        .shape;
    let profile = ogeom::algo::make_face(
        &mut model,
        ogeom::geom::PlaneSurface::new(ogeom::math::Plane::new(
            Frame::new(Point::ORIGIN, Direction::Y, Direction::X, T).unwrap(),
        ))
        .into(),
        &[wire],
        T,
    )
    .unwrap()
    .shape;
    let bar = ogeom::algo::make_prism(&mut model, &profile, Vector::new(0.0, 10.0, 0.0), T)
        .unwrap()
        .shape;
    let bar = if volume_properties(&model, &bar, Deflection::default(), T)
        .unwrap()
        .mass
        < 0.0
    {
        bar.reversed()
    } else {
        bar
    };
    sound(&model, &bar, 1605.0, "the bar");
    let side = face_where(&model, &bar, |p, n| n.x > 0.99 && (p.x - 20.0).abs() < 1e-9);
    let err = offset_faces(&mut model, &bar, &[side], -2.0, T)
        .unwrap_err()
        .to_string();
    assert!(err.contains("faces against it"), "{err}");
}

/// A box 20 x 10 x 10 cut back to x = 18 over y 0 .. 5, a chamfer 1 under
/// its +x side over y 5 .. 10 only. That side pushed in 2 passes the
/// chamfer whole, the floor, the back and the step's wall beyond it all
/// holding the move: the box 18 long, 1800, the step gone.
#[test]
fn a_side_pushed_past_a_chamfer_beside_a_step_meets_the_step() {
    let mut model = Model::new();
    let block = make_box(&mut model, at(0.0, 0.0, 0.0), (20.0, 10.0, 10.0), T)
        .unwrap()
        .shape;
    let notch = make_box(&mut model, at(18.0, -1.0, -1.0), (3.0, 6.0, 12.0), T)
        .unwrap()
        .shape;
    let stepped = ogeom::boolean::cut(&mut model, &block, &notch, T)
        .unwrap()
        .shape;
    let edge = explore_unique(&model, &stepped, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .find(|e| {
            explore_unique(&model, e, ShapeType::Vertex)
                .unwrap()
                .iter()
                .all(|v| {
                    let p = model.node(v).unwrap().data().as_vertex().unwrap().point;
                    (p.x - 20.0).abs() < 1e-9 && p.z.abs() < 1e-9
                })
        })
        .unwrap();
    let solid = ogeom::fillet::BlendRequest::new()
        .chamfer([edge], 1.0)
        .build(&mut model, &stepped, T)
        .unwrap()
        .shape;
    let side = face_where(&model, &solid, |p, n| {
        n.x > 0.99 && (p.x - 20.0).abs() < 1e-9
    });
    let built = offset_faces(&mut model, &solid, &[side], -2.0, T).unwrap();
    sound(&model, &built.shape, 1800.0, "in 2");
}

/// The wedge under the line x - z = 19, from `y` over `long`: cut from a
/// box 20 long, a chamfer 1 under its +x end.
fn wedge_under(model: &mut Model, y: f64, long: f64) -> Shape {
    let corners = [
        Point::new(19.0, y, 0.0),
        Point::new(21.0, y, 2.0),
        Point::new(21.0, y, -2.0),
    ];
    let wire = ogeom::algo::make_polygon(model, &corners, true, T)
        .unwrap()
        .shape;
    let face = ogeom::algo::make_face(
        model,
        ogeom::geom::PlaneSurface::new(ogeom::math::Plane::new(
            Frame::new(Point::new(0.0, y, 0.0), Direction::Y, Direction::X, T).unwrap(),
        ))
        .into(),
        &[wire],
        T,
    )
    .unwrap()
    .shape;
    let prism = ogeom::algo::make_prism(model, &face, Vector::new(0.0, long, 0.0), T)
        .unwrap()
        .shape;
    if volume_properties(model, &prism, Deflection::default(), T)
        .unwrap()
        .mass
        < 0.0
    {
        prism.reversed()
    } else {
        prism
    }
}

/// A box 20 x 10 x 10 with a chamfer 1 under its +x side over y 0 .. 5
/// only, ending on a triangle at y = 5: 2000 - 0.5 x 5 = 1997.5. The side
/// pushed in 2 passes the chamfer whole and the triangle with it: the box
/// 18 long, 1800, with six faces.
#[test]
fn a_side_pushed_past_a_chamfer_along_part_of_its_edge_leaves_a_plain_box() {
    let mut model = Model::new();
    let block = make_box(&mut model, at(0.0, 0.0, 0.0), (20.0, 10.0, 10.0), T)
        .unwrap()
        .shape;
    let wedge = wedge_under(&mut model, -1.0, 6.0);
    let solid = ogeom::boolean::cut(&mut model, &block, &wedge, T)
        .unwrap()
        .shape;
    sound(&model, &solid, 1997.5, "chamfered over part");
    let side = face_where(&model, &solid, |p, n| {
        n.x > 0.99 && (p.x - 20.0).abs() < 1e-9
    });
    let built = offset_faces(&mut model, &solid, std::slice::from_ref(&side), -2.0, T).unwrap();
    sound(&model, &built.shape, 1800.0, "in 2");
    assert_eq!(faces(&model, &built.shape), 6);
    let (p, n) = image(&model, &built, &side);
    assert!((p.x - 18.0).abs() < 1e-9 && n.x > 0.99, "{p:?}");
}

/// A side split in two on one plane, a chamfer 1 under both halves: two
/// boxes 20 x 5 x 10 side by side, fused, less the wedge under the line
/// x - z = 19 across both, 2000 - 0.5 x 10 = 1995. One half pushed in 2
/// would leave the other where it stands, on the plane the move starts
/// from: it is not passed, and the move is refused rather than taking the
/// other half with it.
#[test]
fn a_half_of_a_split_side_pushed_past_its_chamfer_is_refused() {
    let mut model = Model::new();
    let near = make_box(&mut model, at(0.0, 0.0, 0.0), (20.0, 5.0, 10.0), T)
        .unwrap()
        .shape;
    let far = make_box(&mut model, at(0.0, 5.0, 0.0), (20.0, 5.0, 10.0), T)
        .unwrap()
        .shape;
    let block = ogeom::boolean::fuse(&mut model, &near, &far, T)
        .unwrap()
        .shape;
    let wedge = wedge_under(&mut model, -1.0, 12.0);
    let solid = ogeom::boolean::cut(&mut model, &block, &wedge, T)
        .unwrap()
        .shape;
    sound(&model, &solid, 1995.0, "chamfered");
    let half = face_where(&model, &solid, |p, n| {
        n.x > 0.99 && (p.x - 20.0).abs() < 1e-9 && p.y < 5.0
    });
    let err = offset_faces(&mut model, &solid, &[half], -2.0, T)
        .unwrap_err()
        .to_string();
    assert!(err.contains("passes a neighbour"), "{err}");
}

/// A bar on the profile (0, 0) (20, 0) (20, 8) (30, 18) (5, 18) (5, 20)
/// (0, 20): a lip leaning out over its +x side, 420 x 10 = 4200. The side
/// pushed in 15 runs the lip's plane down past the floor, and the lip
/// stands behind the side's own plane: it is not passed, and no column is
/// swept behind it to take the overhang the move does not sweep. The run
/// on lip crosses the side's outline, and the move is refused by name.
#[test]
fn a_side_pushed_in_under_a_lip_leaning_out_is_refused() {
    let mut model = Model::new();
    let bar = bar(
        &mut model,
        &[
            (0.0, 0.0),
            (20.0, 0.0),
            (20.0, 8.0),
            (30.0, 18.0),
            (5.0, 18.0),
            (5.0, 20.0),
            (0.0, 20.0),
        ],
    );
    sound(&model, &bar, 4200.0, "the bar");
    let side = face_where(&model, &bar, |p, n| n.x > 0.99 && (p.x - 20.0).abs() < 1e-9);
    let err = offset_faces(&mut model, &bar, &[side], -15.0, T)
        .unwrap_err()
        .to_string();
    assert!(err.contains("outline crosses itself"), "{err}");
}

/// A block 20 x 10 x 10 with a ridge on its top, 4 wide at its foot and 2
/// at its crown, 2 high, running its whole depth. The crown pushed down 4
/// passes the ridge's walls whole, and the block's top beyond them does
/// not hold the move: refused by name.
#[test]
fn a_crown_pushed_past_its_drafted_walls_into_the_block_is_refused() {
    let mut model = Model::new();
    let block = make_box(&mut model, at(0.0, 0.0, 0.0), (20.0, 10.0, 10.0), T)
        .unwrap()
        .shape;
    let ridge = bar(
        &mut model,
        &[(8.0, 10.0), (12.0, 10.0), (11.0, 12.0), (9.0, 12.0)],
    );
    let solid = ogeom::boolean::fuse(&mut model, &block, &ridge, T)
        .unwrap()
        .shape;
    sound(&model, &solid, 2060.0, "ridged");
    let crown = face_where(&model, &solid, |p, n| {
        n.z > 0.99 && (p.z - 12.0).abs() < 1e-9
    });
    let err = offset_faces(&mut model, &solid, &[crown], -4.0, T)
        .unwrap_err()
        .to_string();
    assert!(err.contains("a face beyond it does not hold"), "{err}");
}

/// A C open to +x: a floor 20 x 10 x 8, a back 5 wide up to z = 18 and an
/// arm from x = 5 to 20 over z = 12 .. 20, 1600 + 500 + 1200 = 3300.
fn c_shape(model: &mut Model) -> Shape {
    let floor = make_box(model, at(0.0, 0.0, 0.0), (20.0, 10.0, 8.0), T)
        .unwrap()
        .shape;
    let back = make_box(model, at(0.0, 0.0, 8.0), (5.0, 10.0, 10.0), T)
        .unwrap()
        .shape;
    let arm = make_box(model, at(5.0, 0.0, 12.0), (15.0, 10.0, 8.0), T)
        .unwrap()
        .shape;
    let c = ogeom::boolean::fuse(model, &floor, &back, T).unwrap().shape;
    ogeom::boolean::fuse(model, &c, &arm, T).unwrap().shape
}

/// The arm's underside pushed down closes the gap 4 high when it meets the
/// floor, 3300 + 15 x 10 x 4 = 3900; pushed past it, it would run into
/// the floor and is refused. The arm's top pushed down 14 would cross the
/// gap into the floor, and is refused too.
#[test]
fn a_face_swept_across_a_gap_is_refused_by_name() {
    let mut model = Model::new();
    let c = c_shape(&mut model);
    sound(&model, &c, 3300.0, "the C");
    let under = face_where(&model, &c, |p, n| n.z < -0.99 && (p.z - 12.0).abs() < 1e-9);
    let built = offset_faces(&mut model, &c, std::slice::from_ref(&under), 4.0, T).unwrap();
    sound(&model, &built.shape, 3900.0, "closed");

    let err = offset_faces(&mut model, &c, std::slice::from_ref(&under), 6.0, T)
        .unwrap_err()
        .to_string();
    assert!(err.contains("runs into the rest"), "{err}");

    let top = face_where(&model, &c, |p, n| n.z > 0.99 && (p.z - 20.0).abs() < 1e-9);
    let err = offset_faces(&mut model, &c, &[top], -14.0, T)
        .unwrap_err()
        .to_string();
    assert!(err.contains("cross a gap"), "{err}");
}

/// The C closed into an O by a post 4 wide at its open end: the arm's top
/// pushed down 14 would still cross the gap, now a hole, into the floor.
#[test]
fn a_face_swept_across_a_hole_is_refused_by_name() {
    let mut model = Model::new();
    let c = c_shape(&mut model);
    let post = make_box(&mut model, at(16.0, 0.0, 8.0), (4.0, 10.0, 4.0), T)
        .unwrap()
        .shape;
    let o = ogeom::boolean::fuse(&mut model, &c, &post, T)
        .unwrap()
        .shape;
    sound(&model, &o, 3460.0, "the O");
    let top = face_where(&model, &o, |p, n| n.z > 0.99 && (p.z - 20.0).abs() < 1e-9);
    let err = offset_faces(&mut model, &o, &[top], -14.0, T)
        .unwrap_err()
        .to_string();
    assert!(err.contains("cross a gap"), "{err}");
}

/// A block 20 x 20 x 20 with a pocket 5 x 10 x 4 cut into its +x side at
/// z = 8 .. 12: its top pushed down 15 dips into the pocket and out again
/// into material, and is refused by name.
#[test]
fn a_face_swept_through_a_side_pocket_is_refused_by_name() {
    let mut model = Model::new();
    let block = make_box(&mut model, at(0.0, 0.0, 0.0), (20.0, 20.0, 20.0), T)
        .unwrap()
        .shape;
    let pocket = make_box(&mut model, at(15.0, 5.0, 8.0), (6.0, 10.0, 4.0), T)
        .unwrap()
        .shape;
    let solid = ogeom::boolean::cut(&mut model, &block, &pocket, T)
        .unwrap()
        .shape;
    sound(&model, &solid, 8000.0 - 200.0, "the pocketed block");
    let top = face_where(&model, &solid, |p, n| {
        n.z > 0.99 && (p.z - 20.0).abs() < 1e-9
    });
    let err = offset_faces(&mut model, &solid, &[top], -15.0, T)
        .unwrap_err()
        .to_string();
    assert!(err.contains("cross a gap"), "{err}");
}

/// A floor 20 x 20 x 8, a back wall at x 0 .. 2 up to the plate, and an
/// L plate over x <= 3 and y <= 3 at z 12 .. 20, one prism with one top:
/// 3200 + 160 + 888 = 4248. The plate's top pushed down 14 would cross the
/// gap under it into the floor, whose top inside the slab is L-shaped
/// round the wall (its outline's average lies off it), and is refused.
#[test]
fn a_face_swept_across_a_gap_under_an_l_plate_is_refused_by_name() {
    let mut model = Model::new();
    let floor = make_box(&mut model, at(0.0, 0.0, 0.0), (20.0, 20.0, 8.0), T)
        .unwrap()
        .shape;
    let wall = make_box(&mut model, at(0.0, 0.0, 8.0), (2.0, 20.0, 4.0), T)
        .unwrap()
        .shape;
    let corners = [
        (0.0, 0.0),
        (20.0, 0.0),
        (20.0, 3.0),
        (3.0, 3.0),
        (3.0, 20.0),
        (0.0, 20.0),
    ]
    .map(|(x, y)| Point::new(x, y, 12.0));
    let wire = ogeom::algo::make_polygon(&mut model, &corners, true, T)
        .unwrap()
        .shape;
    let profile = ogeom::algo::make_face(
        &mut model,
        ogeom::geom::PlaneSurface::new(ogeom::math::Plane::new(at(0.0, 0.0, 12.0))).into(),
        &[wire],
        T,
    )
    .unwrap()
    .shape;
    let plate = ogeom::algo::make_prism(&mut model, &profile, Vector::new(0.0, 0.0, 8.0), T)
        .unwrap()
        .shape;
    let solid = ogeom::boolean::fuse(&mut model, &floor, &wall, T)
        .unwrap()
        .shape;
    let solid = ogeom::boolean::fuse(&mut model, &solid, &plate, T)
        .unwrap()
        .shape;
    sound(&model, &solid, 4248.0, "the L");
    let top = face_where(&model, &solid, |p, n| {
        n.z > 0.99 && (p.z - 20.0).abs() < 1e-9
    });
    let err = offset_faces(&mut model, &solid, &[top], -14.0, T)
        .unwrap_err()
        .to_string();
    assert!(err.contains("cross a gap"), "{err}");
}

/// A round boss of radius 3 at (10, 16) on a block 20 x 20 x 10, its
/// circle's one vertex at +x. The +y side pushed in 2 cuts the top's
/// outline across the circle, a cap of it outside where neither the vertex
/// nor the edge's middle falls. The boss's wall stands across the moved
/// side there, so the rebuild refuses it as crossing itself.
#[test]
fn a_side_pushed_across_part_of_a_round_boss_is_refused_by_name() {
    let mut model = Model::new();
    let block = make_box(&mut model, at(0.0, 0.0, 0.0), (20.0, 20.0, 10.0), T)
        .unwrap()
        .shape;
    let boss = make_cylinder(&mut model, at(10.0, 16.0, 10.0), 3.0, 3.0, T)
        .unwrap()
        .shape;
    let solid = ogeom::boolean::fuse(&mut model, &block, &boss, T)
        .unwrap()
        .shape;
    let side = face_where(&model, &solid, |p, n| {
        n.y > 0.99 && (p.y - 20.0).abs() < 1e-9
    });
    let err = offset_faces(&mut model, &solid, &[side], -2.0, T)
        .unwrap_err()
        .to_string();
    assert!(err.contains("cross itself"), "{err}");
}
