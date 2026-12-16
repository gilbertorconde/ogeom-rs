//! Pockets, cut-outs and pads of any outline found by the face loops that
//! hold them, and removed by the sets found: each removal measured against
//! the block's closed-form volume.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use core::f64::consts::PI;
use ogeom::core::Tolerances;
use ogeom::heal::{FoundFeature, find_loop_features};
use ogeom::math::{Direction, Frame, Plane, Point, Vector};
use ogeom::mesh::Deflection;
use ogeom::topo::{Model, Shape, ShapeType};

const T: Tolerances = Tolerances::millimetres();

fn volume(model: &Model, shape: &Shape) -> f64 {
    ogeom::algo::volume_properties(model, shape, Deflection::default(), T)
        .unwrap()
        .mass
}

fn boxed(model: &mut Model, corner: Point, size: (f64, f64, f64)) -> Shape {
    let at = Frame::new(corner, Direction::Z, Direction::X, T).unwrap();
    ogeom::algo::make_box(model, at, size, T).unwrap().shape
}

/// A prism over the polygon `corners`, all at one height, standing
/// `height` up.
fn prism(model: &mut Model, corners: &[Point], height: f64) -> Shape {
    let wire = ogeom::algo::make_polygon(model, corners, true, T)
        .unwrap()
        .shape;
    let edges =
        ogeom::topo::explore(model, &wire, ogeom::topo::Filter::OfType(ShapeType::Edge)).unwrap();
    let plane = ogeom::geom::PlaneSurface::new(Plane::through(corners[0], Direction::Z));
    let face = ogeom::algo::make_face_with_pcurves(model, plane.into(), &[edges], T)
        .unwrap()
        .shape;
    ogeom::algo::make_prism(model, &face, Vector::new(0.0, 0.0, height), T)
        .unwrap()
        .shape
}

/// The feature found of size `size`.
fn sized(found: &[FoundFeature], size: f64) -> &FoundFeature {
    found
        .iter()
        .find(|f| (f.size - size).abs() < 1e-6)
        .unwrap_or_else(|| panic!("no feature of size {size} in {found:?}"))
}

fn sizes(found: &[FoundFeature]) -> Vec<f64> {
    let mut s: Vec<f64> = found.iter().map(|f| f.size).collect();
    s.sort_by(f64::total_cmp);
    s
}

/// A 40 x 30 x 10 block with, from its lid, a rectangular pocket 8 x 6
/// sunk 4, a hexagonal hole through it, its corners 3 from its axis, and
/// a rectangular pad 6 x 6 standing 3 high.
const BLOCK: f64 = 12_000.0;
const POCKET: f64 = 8.0 * 6.0 * 4.0;
const PAD: f64 = 6.0 * 6.0 * 3.0;
/// A regular hexagon's area, its corners `r` from the middle.
fn hexagon(r: f64) -> f64 {
    1.5 * 3.0_f64.sqrt() * r * r
}

fn featured_block(model: &mut Model) -> Shape {
    let block = boxed(model, Point::ORIGIN, (40.0, 30.0, 10.0));
    let pocket = boxed(model, Point::new(5.0, 5.0, 6.0), (8.0, 6.0, 5.0));
    let part = ogeom::boolean::cut(model, &block, &pocket, T)
        .unwrap()
        .shape;
    let corners: Vec<Point> = (0..6)
        .map(|k| {
            let a = f64::from(k) * PI / 3.0;
            Point::new(30.0 + 3.0 * a.cos(), 15.0 + 3.0 * a.sin(), -1.0)
        })
        .collect();
    let bar = prism(model, &corners, 12.0);
    let part = ogeom::boolean::cut(model, &part, &bar, T).unwrap().shape;
    let pad = boxed(model, Point::new(5.0, 20.0, 10.0), (6.0, 6.0, 3.0));
    ogeom::boolean::fuse(model, &part, &pad, T).unwrap().shape
}

#[test]
fn a_pocket_a_hexagonal_hole_and_a_pad_are_found_by_size_and_removed() {
    let mut model = Model::new();
    let part = featured_block(&mut model);
    let hole = 10.0 * hexagon(3.0);
    let whole = BLOCK - POCKET - hole + PAD;
    assert!((volume(&model, &part) - whole).abs() < 1e-6);

    // Each size is its tight box's diagonal: the hexagon spans 6 across
    // its corners and 3 sqrt 3 across its flats.
    let pocket_size = (8.0_f64 * 8.0 + 6.0 * 6.0 + 4.0 * 4.0).sqrt();
    let hole_size = (6.0_f64 * 6.0 + 27.0 + 10.0 * 10.0).sqrt();
    let pad_size = (6.0_f64 * 6.0 + 6.0 * 6.0 + 3.0 * 3.0).sqrt();
    let found = find_loop_features(&model, &part, 20.0, T).unwrap();
    // The hole, held by the lid and the base, is found once.
    assert_eq!(found.len(), 3, "{found:?}");
    assert_eq!(sized(&found, pocket_size).faces.len(), 5, "walls and floor");
    assert_eq!(sized(&found, hole_size).faces.len(), 6, "six walls");
    assert_eq!(sized(&found, pad_size).faces.len(), 5, "walls and top");

    // The bound leaves out what is larger.
    assert_eq!(
        sizes(&find_loop_features(&model, &part, 10.0, T).unwrap()),
        [pad_size]
    );
    assert_eq!(
        sizes(&find_loop_features(&model, &part, 11.0, T).unwrap()),
        [pad_size, pocket_size]
    );

    for (size, change) in [(pocket_size, POCKET), (hole_size, hole), (pad_size, -PAD)] {
        let faces = &sized(&found, size).faces;
        let left = ogeom::boolean::remove_faces(&mut model, &part, faces, T).unwrap();
        let got = volume(&model, &left.shape);
        assert!((got - (whole + change)).abs() < 1e-6, "{size}: {got}");
    }
}

/// A hole sunk into a pad's top is found on its own, and among the pad's
/// faces: removing the pad takes the hole with it.
#[test]
fn a_hole_in_a_pads_top_is_found_alone_and_with_the_pad() {
    let mut model = Model::new();
    let block = boxed(&mut model, Point::ORIGIN, (40.0, 30.0, 10.0));
    let pad = boxed(&mut model, Point::new(10.0, 10.0, 10.0), (10.0, 10.0, 4.0));
    let part = ogeom::boolean::fuse(&mut model, &block, &pad, T)
        .unwrap()
        .shape;
    let at = Frame::new(Point::new(15.0, 15.0, 12.0), Direction::Z, Direction::X, T).unwrap();
    let drill = ogeom::algo::make_cylinder(&mut model, at, 1.0, 3.0, T)
        .unwrap()
        .shape;
    let part = ogeom::boolean::cut(&mut model, &part, &drill, T)
        .unwrap()
        .shape;
    let hole = PI * 2.0;
    let whole = BLOCK + 400.0 - hole;
    assert!((volume(&model, &part) - whole).abs() < 1e-6);

    let hole_size = 12.0_f64.sqrt();
    let pad_size = (100.0_f64 + 100.0 + 16.0).sqrt();
    let found = find_loop_features(&model, &part, 20.0, T).unwrap();
    assert_eq!(found.len(), 2, "{found:?}");
    let drilled = sized(&found, hole_size);
    assert_eq!(drilled.faces.len(), 2, "wall and floor");
    let pad = sized(&found, pad_size);
    assert_eq!(pad.faces.len(), 7, "walls, top, and the hole in it");

    let left = ogeom::boolean::remove_faces(&mut model, &part, &drilled.faces, T).unwrap();
    let got = volume(&model, &left.shape);
    assert!((got - (whole + hole)).abs() < 1e-6, "{got}");
    let left = ogeom::boolean::remove_faces(&mut model, &part, &pad.faces, T).unwrap();
    let got = volume(&model, &left.shape);
    assert!((got - BLOCK).abs() < 1e-6, "{got}");
}

/// A notch open at the block's side has its rim in the side's outer wire,
/// held by no inner loop: not found.
#[test]
fn a_notch_open_at_a_side_is_no_loop_feature() {
    let mut model = Model::new();
    let block = boxed(&mut model, Point::ORIGIN, (40.0, 30.0, 10.0));
    let notch = boxed(&mut model, Point::new(10.0, -1.0, 6.0), (5.0, 6.0, 5.0));
    let part = ogeom::boolean::cut(&mut model, &block, &notch, T)
        .unwrap()
        .shape;
    assert!(
        find_loop_features(&model, &part, 50.0, T)
            .unwrap()
            .is_empty()
    );
    assert!(find_loop_features(&model, &part, 0.0, T).is_err());
}

/// A hole across a drum, square to its axis and clear of its seam: its
/// rims are inner loops of the drum's side, its wall spans the drum's
/// diameter, and its removal gives back the drum.
#[test]
fn a_cross_hole_through_a_drum_is_found_and_removed() {
    let mut model = Model::new();
    let drum = ogeom::algo::make_cylinder(&mut model, Frame::WORLD, 10.0, 20.0, T)
        .unwrap()
        .shape;
    let at = Frame::new(Point::new(0.0, -12.0, 10.0), Direction::Y, Direction::Z, T).unwrap();
    let drill = ogeom::algo::make_cylinder(&mut model, at, 2.0, 24.0, T)
        .unwrap()
        .shape;
    let part = ogeom::boolean::cut(&mut model, &drum, &drill, T)
        .unwrap()
        .shape;

    // The wall spans 4 across and 4 up, and the drum's diameter along
    // the drill, where it passes the axis.
    let size = (16.0_f64 + 16.0 + 400.0).sqrt();
    let found = find_loop_features(&model, &part, 25.0, T).unwrap();
    assert_eq!(found.len(), 1, "{found:?}");
    assert!((found[0].size - size).abs() < 1e-6, "{}", found[0].size);
    assert!(
        find_loop_features(&model, &part, 20.0, T)
            .unwrap()
            .is_empty()
    );

    let left = ogeom::boolean::remove_faces(&mut model, &part, &found[0].faces, T).unwrap();
    let got = volume(&model, &left.shape);
    assert!((got - PI * 100.0 * 20.0).abs() < 1e-6, "{got}");
}
