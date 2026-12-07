//! A face split along many closed curves, each meeting only its own
//! neighbourhood of the face, costs about what the curves cost one by one:
//! the processor time grows with their count, not with its square.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use std::time::Duration;

use crate::cpu_time::cpu_time;
use ogeom::algo::{make_box, make_polygon, shape_bounds};
use ogeom::core::Tolerances;
use ogeom::heal::{Projection, SplitOptions, split_face_with};
use ogeom::math::{Direction, Frame, Point, Vector};
use ogeom::topo::{Model, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// A closed polygon of `n` corners round `(cx, cy)` at height 25, every
/// other corner pulled in to 0.6 of the radius where `wobble` is set.
fn blob(cx: f64, cy: f64, r: f64, n: u32, wobble: bool) -> Vec<Point> {
    (0..n)
        .map(|i| {
            let a = core::f64::consts::TAU * f64::from(i) / f64::from(n);
            let rr = if wobble && i % 2 == 1 { r * 0.6 } else { r };
            Point::new(cx + rr * a.cos(), cy + rr * a.sin(), 25.0)
        })
        .collect()
}

/// The top of a box split along `count` concave 40-gons dropped onto it
/// in a row, every other one holding a 12-gon: the split's processor time
/// (the fastest of three) and its pieces.
fn split_row(count: u32) -> (Duration, usize) {
    let mut best = Duration::MAX;
    let mut pieces = 0;
    for _ in 0..3 {
        let mut model = Model::new();
        let length = 5.4f64.mul_add(f64::from(count), 6.0);
        let solid = make_box(&mut model, Frame::WORLD, (length, 30.0, 20.0), T)
            .unwrap()
            .shape;
        let top = explore_unique(&model, &solid, ShapeType::Face)
            .unwrap()
            .into_iter()
            .find(|f| shape_bounds(&model, f, T).unwrap().low().unwrap().z > 19.9)
            .unwrap();
        let mut wires = Vec::new();
        for k in 0..count {
            let cx = 5.4f64.mul_add(f64::from(k), 4.0);
            let outer = blob(cx, 15.0, 2.5, 40, true);
            wires.push(make_polygon(&mut model, &outer, true, T).unwrap().shape);
            if k % 2 == 0 {
                let hole = blob(cx, 15.0, 0.8, 12, false);
                wires.push(make_polygon(&mut model, &hole, true, T).unwrap().shape);
            }
        }
        let down = Direction::new(Vector::new(0.0, 0.0, -1.0), T).unwrap();
        let options = SplitOptions { skip_misses: true };
        let (split, took) = cpu_time(|| {
            split_face_with(
                &mut model,
                &solid,
                &top,
                &wires,
                Projection::Along(down),
                options,
                T,
            )
        });
        let split = split.unwrap();
        assert!(split.missed.is_empty(), "{:?}", split.missed);
        best = best.min(took);
        pieces = split.pieces.len();
    }
    (best, pieces)
}

/// Four times the curves take well under four squared times the time. A
/// split that tests every curve against every boundary span takes sixteen
/// times as long; one that tests each curve against the spans near it,
/// about four.
#[test]
fn splitting_along_many_closed_curves_grows_with_their_count() {
    let (few, few_pieces) = split_row(4);
    let (many, many_pieces) = split_row(16);
    // The rest of the face, a ring inside each 40-gon, and the inside of
    // each 12-gon.
    assert_eq!(few_pieces, 1 + 4 + 2);
    assert_eq!(many_pieces, 1 + 16 + 8);
    assert!(
        many < few * 8,
        "16 curves took {many:?}, 4 took {few:?}: more than 8 times as long"
    );
}
