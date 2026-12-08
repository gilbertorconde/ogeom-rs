//! Offsets and shells of planar solids in which faces vanish: a wall or
//! step thinner than the offset leaves no face in it.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_core::Tolerances;
use ogeom_math::{Frame, Point};
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

fn at(x: f64, y: f64, z: f64) -> Frame {
    Frame::new(
        Point::new(x, y, z),
        ogeom_math::Direction::Z,
        ogeom_math::Direction::X,
        T,
    )
    .unwrap()
}

fn volume(model: &Model, shape: &Shape) -> f64 {
    ogeom_algo::volume_properties(model, shape, ogeom_mesh::Deflection::default(), T)
        .unwrap()
        .mass
}

fn valid(model: &Model, shape: &Shape) {
    let diagnosis = ogeom_algo::check(model, shape, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
}

/// The bounds of `shape`, low and high corners.
fn bounds(model: &Model, shape: &Shape) -> (Point, Point) {
    let b = ogeom_algo::tight_bounds(model, shape, T).unwrap();
    (b.low().unwrap(), b.high().unwrap())
}

fn near(a: Point, b: Point) -> bool {
    (a - b).magnitude() < 1e-7
}

/// A base 4 x 3 x 1 with an upright `wide` x 3 x 3 standing flush with
/// its end at x = 4.
fn l_block(model: &mut Model, wide: f64) -> Shape {
    let base = ogeom_algo::make_box(model, Frame::WORLD, (4.0, 3.0, 1.0), T)
        .unwrap()
        .shape;
    let upright = ogeom_algo::make_box(model, at(4.0 - wide, 0.0, 0.0), (wide, 3.0, 3.0), T)
        .unwrap()
        .shape;
    ogeom_bool::fuse(model, &base, &upright, T).unwrap().shape
}

/// The face of `shape` lying in the plane z = `z` over x below `x_max`.
fn face_at_height(model: &Model, shape: &Shape, z: f64, x_max: f64) -> Shape {
    explore_unique(model, shape, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| {
            let (lo, hi) = bounds(model, f);
            (lo.z - z).abs() < 1e-9 && (hi.z - z).abs() < 1e-9 && hi.x <= x_max + 1e-9
        })
        .expect("a face at that height")
}

/// The L's upright, 0.4 thick, is thinner than twice an inward offset of
/// 0.3: it vanishes, and what is left is the base shrunk by 0.3, a box,
/// its upright's faces reported deleted.
#[test]
fn an_inward_offset_past_a_thin_upright_leaves_the_shrunk_base() {
    let mut model = Model::new();
    let l = l_block(&mut model, 0.4);
    let top = face_at_height(&model, &l, 3.0, 4.0);
    let shrunk = ogeom_offset::offset_shape(&mut model, &l, -0.3, T).unwrap();
    valid(&model, &shrunk.shape);
    let (lo, hi) = bounds(&model, &shrunk.shape);
    assert!(
        near(lo, Point::new(0.3, 0.3, 0.3)) && near(hi, Point::new(3.7, 2.7, 0.7)),
        "{lo:?} {hi:?}"
    );
    let want = 3.4 * 2.4 * 0.4;
    let got = volume(&model, &shrunk.shape);
    assert!((got - want).abs() < 1e-9 * want, "{got} against {want}");
    assert_eq!(
        explore_unique(&model, &shrunk.shape, ShapeType::Face)
            .unwrap()
            .len(),
        6
    );
    assert!(shrunk.history.is_deleted(&top));
}

/// With the upright 2 wide, an inward offset of 0.6 takes the 1 thick
/// base whole and leaves the upright shrunk, a box 0.8 x 1.8 x 1.8.
#[test]
fn an_inward_offset_past_a_thin_base_leaves_the_shrunk_upright() {
    let mut model = Model::new();
    let l = l_block(&mut model, 2.0);
    let shrunk = ogeom_offset::offset_shape(&mut model, &l, -0.6, T).unwrap();
    valid(&model, &shrunk.shape);
    let (lo, hi) = bounds(&model, &shrunk.shape);
    assert!(
        near(lo, Point::new(2.6, 0.6, 0.6)) && near(hi, Point::new(3.4, 2.4, 2.4)),
        "{lo:?} {hi:?}"
    );
    let want = 0.8 * 1.8 * 1.8;
    let got = volume(&model, &shrunk.shape);
    assert!((got - want).abs() < 1e-9 * want, "{got} against {want}");
}

/// The thin L hollowed 0.3 thick, open at its base's top: the upright is
/// too thin to hold a cavity and stays solid; the cavity is the base's
/// inside, [0.3, 3.7] x [0.3, 2.7] x [0.3, 1], open to the top, so the
/// shell is the L less that box.
#[test]
fn a_shell_of_a_thin_upright_keeps_it_solid() {
    let mut model = Model::new();
    let l = l_block(&mut model, 0.4);
    let open = face_at_height(&model, &l, 1.0, 3.6);
    let shell = ogeom_offset::make_thick_solid(&mut model, &l, std::slice::from_ref(&open), 0.3, T)
        .unwrap();
    valid(&model, &shell.shape);
    let whole = 4.0 * 3.0 * 1.0 + 0.4 * 3.0 * 2.0;
    let want = whole - 3.4 * 2.4 * 0.7;
    let got = volume(&model, &shell.shape);
    assert!((got - want).abs() < 1e-9 * want, "{got} against {want}");
    assert!(shell.history.is_deleted(&open));
    // The cavity is open: a point inside it, just under the opening, is
    // outside the shell.
    let inside =
        ogeom_algo::classify_in_solid_exact(&model, &shell.shape, Point::new(2.0, 1.5, 0.9), T)
            .unwrap();
    assert_eq!(inside, ogeom_algo::Containment::Out);
}

/// Two 3 cubes joined by a neck 0.4 square and 2 long: an inward offset
/// of 0.3 takes the neck whole, leaving two cubes of side 2.4 apart.
#[test]
fn an_inward_offset_past_a_thin_neck_splits_the_solid() {
    let mut model = Model::new();
    let a = ogeom_algo::make_box(&mut model, Frame::WORLD, (3.0, 3.0, 3.0), T)
        .unwrap()
        .shape;
    let b = ogeom_algo::make_box(&mut model, at(5.0, 0.0, 0.0), (3.0, 3.0, 3.0), T)
        .unwrap()
        .shape;
    let neck = ogeom_algo::make_box(&mut model, at(3.0, 1.3, 1.3), (2.0, 0.4, 0.4), T)
        .unwrap()
        .shape;
    let joined = ogeom_bool::fuse(&mut model, &a, &neck, T).unwrap().shape;
    let joined = ogeom_bool::fuse(&mut model, &joined, &b, T).unwrap().shape;
    let shrunk = ogeom_offset::offset_shape(&mut model, &joined, -0.3, T).unwrap();
    valid(&model, &shrunk.shape);
    let solids = explore_unique(&model, &shrunk.shape, ShapeType::Solid).unwrap();
    assert_eq!(solids.len(), 2);
    for solid in &solids {
        let got = volume(&model, solid);
        assert!((got - 2.4_f64.powi(3)).abs() < 1e-9 * got, "{got}");
    }
}
