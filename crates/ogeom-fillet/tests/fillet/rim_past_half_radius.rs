//! A drum's rim chamfered, then its wall and top blended by a ball wider
//! than half the drum's radius, on the world frame and on a frame turned
//! off every axis. The ball's centre runs `R - r` from the axis, within
//! its radius of it, so the round is part of a spindle torus; the quarter
//! of it from the wall to the top stays off the axis.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use core::f64::consts::PI;
use ogeom_core::Tolerances;
use ogeom_fillet::{BlendRequest, Chamfer};
use ogeom_math::{Direction, Frame, Point, Vector};
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

const RADIUS: f64 = 2.0;
const HEIGHT: f64 = 3.0;
/// The chamfer's distances down the wall and across the top, both short
/// of every ball asked, so each round takes the chamfer off whole.
const DOWN: f64 = 0.3;
const ACROSS: f64 = 0.4;

fn volume(m: &Model, s: &Shape) -> f64 {
    ogeom_algo::volume_properties(m, s, ogeom_mesh::Deflection::default(), T)
        .unwrap()
        .mass
}

fn face_at(m: &Model, s: &Shape, p: Point) -> Shape {
    let d = ogeom_mesh::Deflection::with_chord(1e-3).unwrap();
    explore_unique(m, s, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| {
            matches!(
                ogeom_algo::classify_on_face(m, f, p, d, T),
                Ok(ogeom_algo::Containment::In)
            )
        })
        .unwrap()
}

/// The drum with its top rim chamfered, and its wall and top.
fn chamfered(m: &mut Model, frame: &Frame) -> (Shape, Shape, Shape) {
    let (z, side) = (frame.z().vector(), frame.y().vector());
    let at = |out: f64, up: f64| frame.origin() + side * out + z * up;
    let drum = ogeom_algo::make_cylinder(m, *frame, RADIUS, HEIGHT, T)
        .unwrap()
        .shape;
    let wall = face_at(m, &drum, at(RADIUS, HEIGHT / 2.0));
    let top = face_at(m, &drum, at(RADIUS / 2.0, HEIGHT));
    let shared = explore_unique(m, &wall, ShapeType::Edge).unwrap();
    let rim = explore_unique(m, &top, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .find(|e| shared.iter().any(|w| w.is_same(e)))
        .unwrap();
    let solid = BlendRequest::new()
        .edge(
            rim,
            Chamfer::Distances {
                face: wall,
                on_face: DOWN,
                on_other: ACROSS,
            },
        )
        .build(m, &drum, T)
        .unwrap()
        .shape;
    let wall = face_at(m, &solid, at(RADIUS, (HEIGHT - DOWN) / 2.0));
    let top = face_at(m, &solid, at((RADIUS - ACROSS) / 2.0, HEIGHT));
    (solid, wall, top)
}

/// The drum less the rim's round of radius `r`, by Pappus: the section
/// the round takes off is the square of side `r` at the corner less the
/// quarter disc, `r^2 (1 - pi/4)`, its centroid `r (10 - 3 pi) / (3 (4 -
/// pi))` in from the corner along each side.
fn by_hand(r: f64) -> f64 {
    let inward = r * (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI));
    PI * RADIUS * RADIUS * HEIGHT - 2.0 * PI * (RADIUS - inward) * r * r * (1.0 - PI / 4.0)
}

/// A frame turned off every axis of the model.
fn turned() -> Frame {
    let z = Vector::new(0.502_965, 0.725_782, 0.469_327);
    let x = Vector::new(-0.864_307, 0.422_353, 0.273_115);
    let z = z.normalized(T).unwrap();
    let x = (x - z * x.dot(z)).normalized(T).unwrap();
    Frame::new(
        Point::new(0.4, 2.6, -2.9),
        Direction::new(z, T).unwrap(),
        Direction::new(x, T).unwrap(),
        T,
    )
    .unwrap()
}

/// Balls from 0.6 to 0.95 of the drum's radius round the chamfered rim to
/// the hand volume on either frame.
#[test]
fn a_chamfered_rim_blends_past_half_the_drums_radius() {
    for frame in [Frame::WORLD, turned()] {
        for r in [1.2, 1.5, 1.9] {
            let mut m = Model::new();
            let (solid, wall, top) = chamfered(&mut m, &frame);
            let blended = ogeom_fillet::blend_faces(&mut m, &solid, &wall, &top, r, T)
                .unwrap()
                .shape;
            let (got, want) = (volume(&m, &blended), by_hand(r));
            assert!(
                (got - want).abs() < 1e-9 * want,
                "r {r}: {got} against {want} by hand"
            );
        }
    }
}
