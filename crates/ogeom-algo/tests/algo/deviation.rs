//! The largest distance from one shape to another and the Hausdorff
//! distance, against closed forms: a cube about its inscribed ball, two
//! coaxial drums, a box and its translate, two segments, and a shape
//! against itself.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_algo::{PointDistance, deviation_between_shapes};
use ogeom_core::{OgeomError, Tolerances};
use ogeom_math::{Direction, Frame, Point};
use ogeom_topo::{Model, Shape};

const T: Tolerances = Tolerances::millimetres();

fn at(x: f64, y: f64, z: f64) -> Frame {
    Frame::new(Point::new(x, y, z), Direction::Z, Direction::X, T).unwrap()
}

/// How far `p` stands from `shape`'s boundary.
fn off(model: &Model, shape: &Shape, p: Point) -> f64 {
    PointDistance::of(model, shape, T)
        .unwrap()
        .nearest(model, p, T)
        .unwrap()
        .0
}

/// The cube of side 2 about its inscribed unit ball: from the cube, its
/// corners stand `sqrt(3) - 1` off the ball; from the ball, the point
/// toward a corner stands `1 - 1/sqrt(3)` off the nearest face. Each
/// witness lies on its shape, and the bound left is within the precision.
#[test]
fn a_cube_and_its_inscribed_ball_deviate_by_their_closed_forms() {
    let mut model = Model::new();
    let cube = ogeom_algo::make_box(&mut model, at(-1.0, -1.0, -1.0), (2.0, 2.0, 2.0), T)
        .unwrap()
        .shape;
    let ball = ogeom_algo::make_sphere(&mut model, Frame::WORLD, 1.0, T)
        .unwrap()
        .shape;
    let precision = 1e-5;
    let found = deviation_between_shapes(&model, &cube, &ball, precision, T).unwrap();
    let (out, back) = (3.0_f64.sqrt() - 1.0, 1.0 - 1.0 / 3.0_f64.sqrt());
    assert!(
        (found.a_to_b.distance - out).abs() <= 1e-9,
        "{:?}",
        found.a_to_b
    );
    assert!(found.a_to_b.bound <= precision, "{:?}", found.a_to_b);
    assert!(
        (found.b_to_a.distance - back).abs() <= precision,
        "{:?}",
        found.b_to_a
    );
    assert!(found.b_to_a.distance <= back + 1e-9, "{:?}", found.b_to_a);
    assert!(found.b_to_a.bound <= precision, "{:?}", found.b_to_a);
    assert!((found.hausdorff - out).abs() <= 1e-9);
    for (from, to, d) in [(&cube, &ball, found.a_to_b), (&ball, &cube, found.b_to_a)] {
        assert!(off(&model, from, d.point) <= 1e-7, "{d:?}");
        assert!(off(&model, to, d.foot) <= 1e-7, "{d:?}");
        assert!(
            (d.point.distance(d.foot) - d.distance).abs() <= 1e-9,
            "{d:?}"
        );
    }
}

/// Coaxial drums of radii 1 and 1.5 and one height, on one base: the
/// walls stand 0.5 apart at mid-height, every other point nearer, so each
/// directed distance is 0.5.
#[test]
fn coaxial_drums_deviate_by_the_gap_between_their_walls() {
    let mut model = Model::new();
    let inner = ogeom_algo::make_cylinder(&mut model, Frame::WORLD, 1.0, 2.0, T)
        .unwrap()
        .shape;
    let outer = ogeom_algo::make_cylinder(&mut model, Frame::WORLD, 1.5, 2.0, T)
        .unwrap()
        .shape;
    let precision = 1e-4;
    let found = deviation_between_shapes(&model, &inner, &outer, precision, T).unwrap();
    for d in [found.a_to_b, found.b_to_a] {
        assert!((d.distance - 0.5).abs() <= precision, "{d:?}");
        assert!(d.distance <= 0.5 + 1e-9, "{d:?}");
        assert!(d.bound <= precision, "{d:?}");
    }
}

/// A box and its translate by 0.3 along x deviate by 0.3 both ways.
#[test]
fn a_box_and_its_translate_deviate_by_the_translation() {
    let mut model = Model::new();
    let a = ogeom_algo::make_box(&mut model, Frame::WORLD, (10.0, 6.0, 4.0), T)
        .unwrap()
        .shape;
    let b = ogeom_algo::make_box(&mut model, at(0.3, 0.0, 0.0), (10.0, 6.0, 4.0), T)
        .unwrap()
        .shape;
    let found = deviation_between_shapes(&model, &a, &b, 1e-4, T).unwrap();
    for d in [found.a_to_b, found.b_to_a] {
        assert!((d.distance - 0.3).abs() <= 1e-9, "{d:?}");
        assert!(d.bound <= 1e-4, "{d:?}");
    }
    assert!((found.hausdorff - 0.3).abs() <= 1e-9);
}

/// Shapes without faces are measured along their edges: from the segment
/// of length 10 every point is 1 off the longer parallel one; from the
/// longer one, its far end stands `sqrt(5)` off the shorter one's end.
#[test]
fn two_segments_deviate_along_their_edges() {
    let mut model = Model::new();
    let short = ogeom_algo::make_polygon(
        &mut model,
        &[Point::ORIGIN, Point::new(10.0, 0.0, 0.0)],
        false,
        T,
    )
    .unwrap()
    .shape;
    let long = ogeom_algo::make_polygon(
        &mut model,
        &[Point::new(0.0, 1.0, 0.0), Point::new(12.0, 1.0, 0.0)],
        false,
        T,
    )
    .unwrap()
    .shape;
    let found = deviation_between_shapes(&model, &short, &long, 1e-6, T).unwrap();
    assert!(
        (found.a_to_b.distance - 1.0).abs() <= 1e-9,
        "{:?}",
        found.a_to_b
    );
    assert!(
        (found.b_to_a.distance - 5.0_f64.sqrt()).abs() <= 1e-9,
        "{:?}",
        found.b_to_a
    );
    assert!(found.b_to_a.point.distance(Point::new(12.0, 1.0, 0.0)) <= 1e-9);
}

/// A shape against itself deviates by nothing; the bound the search leaves
/// is within the precision asked.
#[test]
fn a_shape_against_itself_deviates_by_nothing() {
    let mut model = Model::new();
    let cube = ogeom_algo::make_box(&mut model, Frame::WORLD, (1.0, 1.0, 1.0), T)
        .unwrap()
        .shape;
    let found = deviation_between_shapes(&model, &cube, &cube, 0.05, T).unwrap();
    assert!(found.hausdorff <= 1e-9, "{found:?}");
    assert!(found.a_to_b.bound <= 0.05, "{found:?}");
}

#[test]
fn a_precision_that_is_not_a_positive_length_is_refused() {
    let mut model = Model::new();
    let cube = ogeom_algo::make_box(&mut model, Frame::WORLD, (1.0, 1.0, 1.0), T)
        .unwrap()
        .shape;
    for precision in [0.0, -1.0, f64::NAN] {
        let refused = deviation_between_shapes(&model, &cube, &cube, precision, T);
        assert!(
            matches!(refused, Err(OgeomError::Construction(_))),
            "{precision}: {refused:?}"
        );
    }
}
