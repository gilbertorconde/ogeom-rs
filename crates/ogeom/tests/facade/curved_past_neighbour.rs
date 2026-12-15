//! A cylinder face offset along its radius past its neighbours: the solid
//! less (or joined with) the slab between the two radii, each case
//! measured against its closed form.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use crate::walks;
use ogeom::algo::{check, face_normal, make_box, make_cylinder, volume_properties};
use ogeom::core::Tolerances;
use ogeom::math::{Direction, Frame, Point, Vector};
use ogeom::mesh::Deflection;
use ogeom::offset::offset_faces;
use ogeom::topo::{Model, Shape, ShapeType, explore_unique};
use std::f64::consts::PI;

const T: Tolerances = Tolerances::millimetres();

fn at(x: f64, y: f64, z: f64) -> Frame {
    Frame::new(Point::new(x, y, z), Direction::Z, Direction::X, T).unwrap()
}

/// The one face of `shape` whose middle and outward normal pass `pick`.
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

/// The face of `shape` square to no axis: its cylinder wall.
fn wall(model: &Model, shape: &Shape) -> Shape {
    face_where(model, shape, |_, n| {
        n.z.abs() < 0.5 && n.x.abs() < 0.99 && n.y.abs() < 0.99
    })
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

/// The one image of `face` in `built`, its distance from the vertical
/// axis through (`cx`, `cy`) and whether its normal points away from it.
fn radius_of_image(
    model: &Model,
    built: &ogeom::algo::Built,
    face: &Shape,
    (cx, cy): (f64, f64),
) -> (f64, bool) {
    let images = built.history.modified(face);
    assert_eq!(images.len(), 1, "one image");
    let (p, n) = face_normal(model, &images[0], T).unwrap();
    let r = Vector::new(p.x - cx, p.y - cy, 0.0);
    (r.magnitude(), n.dot(r) > 0.0)
}

/// A block 20 x 20 x 10 with a round boss of radius `r`, 3 high, on the
/// middle of its top.
fn round_bossed(model: &mut Model, r: f64) -> Shape {
    let block = make_box(model, at(0.0, 0.0, 0.0), (20.0, 20.0, 10.0), T)
        .unwrap()
        .shape;
    let boss = make_cylinder(model, at(10.0, 10.0, 10.0), r, 3.0, T)
        .unwrap()
        .shape;
    ogeom::boolean::fuse(model, &block, &boss, T).unwrap().shape
}

/// The round boss of radius 4 grown 8 out, to radius 12, past the block's
/// sides at 10 from its axis: the boss hangs over them, between the
/// planes of its top and the block's top that hold every radial move.
/// 4000 + 144 pi x 3.
#[test]
fn a_round_boss_grown_past_the_block_hangs_over_it() {
    let mut model = Model::new();
    let solid = round_bossed(&mut model, 4.0);
    let w = wall(&model, &solid);
    let built = offset_faces(&mut model, &solid, std::slice::from_ref(&w), 8.0, T).unwrap();
    sound(&model, &built.shape, 4000.0 + 432.0 * PI, "grown");
    let (r, out) = radius_of_image(&model, &built, &w, (10.0, 10.0));
    assert!((r - 12.0).abs() < 1e-9 && out, "{r}");
}

/// A round pocket of radius 3, 4 deep, in the middle of the block's top,
/// its wall moved 8 into the block, to radius 11: the pocket opens out
/// through the four sides at 10 from its axis. The disc of radius 11 in
/// the square 20 x 20 is 121 pi less four caps of 121 acos(10/11) -
/// 10 sqrt(21); 4000 less 4 times that.
#[test]
fn a_round_pocket_grown_past_the_sides_opens_out_through_them() {
    let mut model = Model::new();
    let block = make_box(&mut model, at(0.0, 0.0, 0.0), (20.0, 20.0, 10.0), T)
        .unwrap()
        .shape;
    let hole = make_cylinder(&mut model, at(10.0, 10.0, 6.0), 3.0, 4.0, T)
        .unwrap()
        .shape;
    let solid = ogeom::boolean::cut(&mut model, &block, &hole, T)
        .unwrap()
        .shape;
    let w = wall(&model, &solid);
    let built = offset_faces(&mut model, &solid, std::slice::from_ref(&w), -8.0, T).unwrap();
    let cap = 121.0 * (10.0_f64 / 11.0).acos() - 10.0 * 21.0_f64.sqrt();
    let disc = 121.0 * PI - 4.0 * cap;
    sound(&model, &built.shape, 4000.0 - 4.0 * disc, "opened");
}

/// A quarter of a round boss, radius 4 and 3 high, on the block's corner
/// at the origin, its flat sides on the planes x = 0 and y = 0 through its
/// axis. Its wall grown 20 out, to radius 24, past the block's far sides:
/// a quarter disc of 576 pi / 4 under 3 high, 4000 + 432 pi.
#[test]
fn a_quarter_round_boss_grown_past_the_block_keeps_its_flat_sides() {
    let mut model = Model::new();
    let block = make_box(&mut model, at(0.0, 0.0, 0.0), (20.0, 20.0, 10.0), T)
        .unwrap()
        .shape;
    let round = make_cylinder(&mut model, at(0.0, 0.0, 10.0), 4.0, 3.0, T)
        .unwrap()
        .shape;
    let corner = make_box(&mut model, at(0.0, 0.0, 10.0), (4.0, 4.0, 3.0), T)
        .unwrap()
        .shape;
    let quarter = ogeom::boolean::common(&mut model, &round, &corner, T)
        .unwrap()
        .shape;
    let solid = ogeom::boolean::fuse(&mut model, &block, &quarter, T)
        .unwrap()
        .shape;
    let w = wall(&model, &solid);
    let built = offset_faces(&mut model, &solid, std::slice::from_ref(&w), 20.0, T).unwrap();
    sound(&model, &built.shape, 4000.0 + 432.0 * PI, "quarter");
    let (r, out) = radius_of_image(&model, &built, &w, (0.0, 0.0));
    assert!((r - 24.0).abs() < 1e-9 && out, "{r}");
}

/// Offsets past a neighbour where no slab is exact, refused by name: the
/// boss's wall moved in past its axis; its top edge rounded, the torus
/// holding no radial move; the wall moved with the top.
#[test]
fn cylinder_offsets_past_the_neighbours_that_are_not_built_are_refused_by_name() {
    let mut model = Model::new();
    let solid = round_bossed(&mut model, 4.0);
    let w = wall(&model, &solid);
    let err = offset_faces(&mut model, &solid, std::slice::from_ref(&w), -5.0, T)
        .unwrap_err()
        .to_string();
    assert!(err.contains("no radius left"), "{err}");

    let mut model = Model::new();
    let solid = round_bossed(&mut model, 4.0);
    let top = face_where(&model, &solid, |p, n| {
        n.z > 0.99 && (p.z - 13.0).abs() < 1e-9
    });
    let w = wall(&model, &solid);
    let err = offset_faces(&mut model, &solid, &[w, top], 8.0, T)
        .unwrap_err()
        .to_string();
    assert!(err.contains("only alone"), "{err}");

    let mut model = Model::new();
    let solid = round_bossed(&mut model, 4.0);
    let rim = explore_unique(&model, &solid, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .find(|e| {
            explore_unique(&model, e, ShapeType::Vertex)
                .unwrap()
                .iter()
                .all(|v| {
                    let p = model.node(v).unwrap().data().as_vertex().unwrap().point;
                    (p.z - 13.0).abs() < 1e-9
                })
        })
        .unwrap();
    let solid = ogeom::fillet::BlendRequest::new()
        .round([rim], 1.0)
        .build(&mut model, &solid, T)
        .unwrap()
        .shape;
    let w = wall(&model, &solid);
    let err = offset_faces(&mut model, &solid, std::slice::from_ref(&w), 8.0, T)
        .unwrap_err()
        .to_string();
    assert!(err.contains("square to its axis or through it"), "{err}");
}

/// A round boss of radius 4 on a step whose riser, x = 10, runs through
/// its axis: its wall stands from the low tread, z = 5, on one side and
/// from the high one, z = 10, on the other. Grown 8 out, the wall is not
/// one band of heights: refused by name.
#[test]
fn a_round_boss_on_a_step_grown_past_the_block_is_refused() {
    let mut model = Model::new();
    let block = make_box(&mut model, at(0.0, 0.0, 0.0), (20.0, 20.0, 10.0), T)
        .unwrap()
        .shape;
    let notch = make_box(&mut model, at(0.0, 0.0, 5.0), (10.0, 20.0, 5.0), T)
        .unwrap()
        .shape;
    let step = ogeom::boolean::cut(&mut model, &block, &notch, T)
        .unwrap()
        .shape;
    let boss = make_cylinder(&mut model, at(10.0, 10.0, 5.0), 4.0, 8.0, T)
        .unwrap()
        .shape;
    let solid = ogeom::boolean::fuse(&mut model, &step, &boss, T)
        .unwrap()
        .shape;
    let walls: Vec<Shape> = explore_unique(&model, &solid, ShapeType::Face)
        .unwrap()
        .into_iter()
        .filter(|f| {
            let (_, n) = face_normal(&model, f, T).unwrap();
            n.z.abs() < 0.5 && n.x.abs() < 0.99 && n.y.abs() < 0.99
        })
        .collect();
    assert_eq!(walls.len(), 1, "one wall");
    let err = offset_faces(&mut model, &solid, &walls, 8.0, T)
        .unwrap_err()
        .to_string();
    assert!(err.contains("stepped"), "{err}");
}

/// The round pocket of radius 3 grown 8 into the block past a pin hole of
/// radius 1 at (17, 10) through it: the pin hole's wall stands inside the
/// slab, and a curved face there is not read. Refused by name.
#[test]
fn a_round_pocket_grown_over_a_pin_hole_is_refused() {
    let mut model = Model::new();
    let block = make_box(&mut model, at(0.0, 0.0, 0.0), (20.0, 20.0, 10.0), T)
        .unwrap()
        .shape;
    let hole = make_cylinder(&mut model, at(10.0, 10.0, 6.0), 3.0, 4.0, T)
        .unwrap()
        .shape;
    let pin = make_cylinder(&mut model, at(17.0, 10.0, 0.0), 1.0, 10.0, T)
        .unwrap()
        .shape;
    let solid = ogeom::boolean::cut(&mut model, &block, &hole, T)
        .unwrap()
        .shape;
    let solid = ogeom::boolean::cut(&mut model, &solid, &pin, T)
        .unwrap()
        .shape;
    let w = face_where(&model, &solid, |p, n| {
        n.z.abs() < 0.5 && (p - Point::new(10.0, 10.0, p.z)).magnitude() < 3.5
    });
    let err = offset_faces(&mut model, &solid, &[w], -8.0, T)
        .unwrap_err()
        .to_string();
    assert!(err.contains("cross a gap"), "{err}");
}

/// A three-quarter round boss, radius 4 and 3 high, on the middle of the
/// block's top: the quarter over x > 10, y > 10 taken off, its flat sides
/// on planes through its axis, its wall turning through more than a half
/// turn. Grown 8 out, to radius 12: 4000 + 3/4 x 144 pi x 3.
#[test]
fn a_three_quarter_round_boss_grown_past_the_block_turns_the_long_way() {
    let mut model = Model::new();
    let block = make_box(&mut model, at(0.0, 0.0, 0.0), (20.0, 20.0, 10.0), T)
        .unwrap()
        .shape;
    let round = make_cylinder(&mut model, at(10.0, 10.0, 10.0), 4.0, 3.0, T)
        .unwrap()
        .shape;
    let quarter = make_box(&mut model, at(10.0, 10.0, 10.0), (5.0, 5.0, 3.0), T)
        .unwrap()
        .shape;
    let boss = ogeom::boolean::cut(&mut model, &round, &quarter, T)
        .unwrap()
        .shape;
    let solid = ogeom::boolean::fuse(&mut model, &block, &boss, T)
        .unwrap()
        .shape;
    let w = wall(&model, &solid);
    let built = offset_faces(&mut model, &solid, std::slice::from_ref(&w), 8.0, T).unwrap();
    sound(&model, &built.shape, 4000.0 + 324.0 * PI, "three quarters");
    let (r, out) = radius_of_image(&model, &built, &w, (10.0, 10.0));
    assert!((r - 12.0).abs() < 1e-9 && out, "{r}");
}

/// The round pocket's block with the material over y > 14 above the ramp
/// z = 7 + x / 10 taken off. Grown 8 into the block, the pocket's slab
/// meets the ramp, a flat face tilted to its axis: the radial move runs
/// into it from below on one side of x = 10 and from above on the other.
/// Refused by name.
#[test]
fn a_round_pocket_grown_under_a_tilted_ramp_is_refused() {
    let mut model = Model::new();
    let block = make_box(&mut model, at(0.0, 0.0, 0.0), (20.0, 20.0, 10.0), T)
        .unwrap()
        .shape;
    let hole = make_cylinder(&mut model, at(10.0, 10.0, 6.0), 3.0, 4.0, T)
        .unwrap()
        .shape;
    let solid = ogeom::boolean::cut(&mut model, &block, &hole, T)
        .unwrap()
        .shape;
    let corners: Vec<Point> = [(-1.0, 6.9), (21.0, 9.1), (21.0, 12.0), (-1.0, 12.0)]
        .iter()
        .map(|&(x, z)| Point::new(x, 14.0, z))
        .collect();
    let wire = ogeom::algo::make_polygon(&mut model, &corners, true, T)
        .unwrap()
        .shape;
    let profile = ogeom::algo::make_face(
        &mut model,
        ogeom::geom::PlaneSurface::new(ogeom::math::Plane::new(
            Frame::new(Point::new(0.0, 14.0, 0.0), Direction::Y, Direction::X, T).unwrap(),
        ))
        .into(),
        &[wire],
        T,
    )
    .unwrap()
    .shape;
    let ramp = ogeom::algo::make_prism(&mut model, &profile, Vector::new(0.0, 10.0, 0.0), T)
        .unwrap()
        .shape;
    let ramp = if volume_properties(&model, &ramp, Deflection::default(), T)
        .unwrap()
        .mass
        < 0.0
    {
        ramp.reversed()
    } else {
        ramp
    };
    let solid = ogeom::boolean::cut(&mut model, &solid, &ramp, T)
        .unwrap()
        .shape;
    let w = wall(&model, &solid);
    let err = offset_faces(&mut model, &solid, &[w], -8.0, T)
        .unwrap_err()
        .to_string();
    assert!(err.contains("tilted to a cylinder face's axis"), "{err}");
}
