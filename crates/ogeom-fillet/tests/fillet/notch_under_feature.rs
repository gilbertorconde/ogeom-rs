//! A round whose contact runs under a feature fused onto its face: the
//! face reaches out from the edge, but not as far as the ball's contact,
//! which stands inside the feature. The round keeps its surface, the
//! spandrel is taken whole along the edge, cut from under the feature
//! (ADR 0001, amendment "M5c, non-local rounds keep their surfaces").
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use core::f64::consts::FRAC_PI_4;

use ogeom_algo::Containment;
use ogeom_core::Tolerances;
use ogeom_fillet::{BlendRequest, Overflow};
use ogeom_geom::Curve3d as _;
use ogeom_math::{Direction, Frame, Point, Vector};
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// The round's radius.
const R: f64 = 0.5;

/// The height of the ledge's top: the block's side runs from it up to the
/// block's top at `z = 5`, 0.3 tall, short of the ball's contact on the
/// side at `z = 5 - R`.
const LEDGE: f64 = 4.7;

fn volume(m: &Model, s: &Shape) -> f64 {
    ogeom_algo::volume_properties(m, s, ogeom_mesh::Deflection::default(), T)
        .unwrap()
        .mass
}

/// The block 10 by 10 by 5, and against its side `y = 10` over
/// `2 <= x <= 8` a ledge whose top passes through the line `y = 10`,
/// `z = LEDGE` with outward normal `(0, sin t, cos t)`, `t` its tilt out
/// from level; the block's top edge along `y = 10`.
fn ledged(m: &mut Model, tilt: f64) -> (Shape, Shape) {
    let block = ogeom_algo::make_box(
        m,
        Frame::new(Point::ORIGIN, Direction::Z, Direction::X, T).unwrap(),
        (10.0, 10.0, 5.0),
        T,
    )
    .unwrap()
    .shape;
    let (sin, cos) = tilt.sin_cos();
    let up = Direction::new(Vector::new(0.0, sin, cos), T).unwrap();
    let corner = Point::new(2.0, 10.0, LEDGE);
    let frame = Frame::new(corner - up.vector() * 6.0, up, Direction::X, T).unwrap();
    let ledge = ogeom_algo::make_box(m, frame, (6.0, 2.5, 6.0), T)
        .unwrap()
        .shape;
    let part = ogeom_bool::fuse(m, &block, &ledge, T).unwrap().shape;
    let edges: Vec<Shape> = explore_unique(m, &part, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            ogeom_algo::placed_edge_curve(m, e, T)
                .unwrap()
                .is_some_and(|(c, (a, b))| {
                    (0..=10).all(|k| {
                        let p = c.point_at(a + (b - a) * f64::from(k) / 10.0, T).unwrap();
                        (p.y - 10.0).abs() < 1e-7 && (p.z - 5.0).abs() < 1e-7
                    })
                })
        })
        .collect();
    assert_eq!(edges.len(), 1, "the block's top edge along its side");
    (part, edges[0].clone())
}

/// Across a square convex edge at its point `p`, its faces' outward
/// normals `a` and `b`: the arc between the ball's contacts on the
/// result's boundary, the spandrel's corner gone, the ball's inside kept.
fn holds_the_ball(m: &Model, s: &Shape, p: Point, a: Vector, b: Vector) {
    let side = |q: Point| ogeom_algo::classify_in_solid_exact(m, s, q, T).unwrap();
    let centre = p - (a + b) * R;
    for degrees in [10.0_f64, 45.0, 80.0] {
        let (sin, cos) = degrees.to_radians().sin_cos();
        let arc = centre + (a * cos + b * sin) * R;
        assert_eq!(side(arc), Containment::On, "the arc at {arc:?}");
    }
    let corner = p - (a + b) * (0.1 * R);
    assert_eq!(side(corner), Containment::Out, "the spandrel at {corner:?}");
    let ball = centre + (a + b) * (0.25 * R);
    assert_eq!(side(ball), Containment::In, "the ball at {ball:?}");
}

/// The ledge level and tilted out 30 degrees: past the side's 0.3 the
/// ball's contact stands in the ledge. The block loses its spandrel
/// `R^2 (1 - pi/4)` along the whole 10 of the edge, under the ledge as
/// beside it, and the ledge keeps everything outside the block. With trim
/// through off, the round is refused by name: it reaches the ledge's
/// faces.
#[test]
fn a_round_whose_contact_runs_under_a_ledge_keeps_its_surface() {
    let spandrel = R * R * (1.0 - FRAC_PI_4) * 10.0;
    for tilt in [0.0_f64, 30.0] {
        let mut m = Model::new();
        let (part, edge) = ledged(&mut m, tilt.to_radians());
        let built = BlendRequest::new()
            .round([edge.clone()], R)
            .build(&mut m, &part, T)
            .unwrap()
            .shape;
        assert!(ogeom_algo::check(&m, &built, T).unwrap().is_valid());
        let taken = volume(&m, &part) - volume(&m, &built);
        assert!(
            (taken - spandrel).abs() < 1e-6,
            "tilted {tilt}: {taken} against {spandrel}"
        );
        for x in [1.0, 5.0, 7.5] {
            holds_the_ball(
                &m,
                &built,
                Point::new(x, 10.0, 5.0),
                Vector::new(0.0, 1.0, 0.0),
                Vector::new(0.0, 0.0, 1.0),
            );
        }
        let mut off = Overflow::default();
        off.trim_through = false;
        let refused = BlendRequest::new()
            .round([edge], R)
            .overflow(off)
            .build(&mut m, &part, T)
            .err()
            .map(|e| e.to_string())
            .unwrap_or_default();
        assert!(refused.contains("trim through is off"), "{refused}");
    }
}
