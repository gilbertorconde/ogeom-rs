//! A round the blend engine refuses by name after more than one route has
//! tried it: each tool boolean the request saw refused is not asked again
//! on the same operands.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_algo::{PointDistance, make_cylinder};
use ogeom_core::Tolerances;
use ogeom_math::{Direction, Frame, Point, Vector};
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// The face of `solid` nearest `at`.
fn face_at(model: &Model, solid: &Shape, at: Point) -> Shape {
    explore_unique(model, solid, ShapeType::Face)
        .unwrap()
        .into_iter()
        .map(|f| {
            let d = PointDistance::of(model, &f, T)
                .unwrap()
                .nearest(at, T)
                .unwrap()
                .0;
            (d, f)
        })
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap()
        .1
}

/// A tee: a pipe of radius 2.186 with a branch of radius 0.771 fused into
/// it, the branch's axis slanted 22.9 degrees and off the pipe's by 0.025,
/// their closed concave crease rounded at 0.0518: a round two routes try
/// over the same bands, whose two tool booleans against the tee both
/// refuse. The request is refused by name, and the boolean reaches its last
/// retry once for each of the two, not once per route as well.
#[test]
#[ignore = "heavy"]
fn a_tee_crease_round_tried_by_two_routes_asks_its_refused_boolean_once() {
    let mut model = Model::new();
    let g = Frame::new(
        Point::new(2.7662431848527227, 0.3237555596925086, 0.5207111201821206),
        Direction::new(
            Vector::new(0.6823050332464846, 0.7251662545496832, -0.09270245341358344),
            T,
        )
        .unwrap(),
        Direction::new(
            Vector::new(
                -0.7310676039919383,
                0.6767973067306187,
                -0.08651915392366809,
            ),
            T,
        )
        .unwrap(),
        T,
    )
    .unwrap();
    let (gx, gy, gz) = (g.x().vector(), g.y().vector(), g.z().vector());
    let (r1, r2) = (2.185726163965329, 0.7707838465933111);
    let (slant, off): (f64, f64) = (0.39996615002749814, 0.02498090098634183);
    let (reach, tall) = (6.95651001055864, 6.359283749733452);
    let pipe_frame = Frame::new(
        g.origin() - gx * reach,
        Direction::new(gx, T).unwrap(),
        Direction::new(-gz, T).unwrap(),
        T,
    )
    .unwrap();
    let pipe = make_cylinder(&mut model, pipe_frame, r1, 2.0 * reach, T)
        .unwrap()
        .shape;
    let (s, c) = slant.sin_cos();
    let axis = gx * s + gz * c;
    let across = gx * c - gz * s;
    let start = g.origin() + gy * off;
    let branch_frame = Frame::new(
        start,
        Direction::new(axis, T).unwrap(),
        Direction::new(-across, T).unwrap(),
        T,
    )
    .unwrap();
    let branch = make_cylinder(&mut model, branch_frame, r2, tall, T)
        .unwrap()
        .shape;
    let sharp = ogeom_bool::fuse(&mut model, &pipe, &branch, T)
        .unwrap()
        .shape;
    let pipe_wall = face_at(&model, &sharp, g.origin() + gx * (reach * 0.8) + gy * r1);
    let branch_wall = face_at(&model, &sharp, start + axis * (tall * 0.85) + gy * r2);
    let theirs = explore_unique(&model, &branch_wall, ShapeType::Edge).unwrap();
    let crease: Vec<Shape> = explore_unique(&model, &pipe_wall, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| theirs.iter().any(|t| t.node() == e.node()))
        .collect();
    assert_eq!(crease.len(), 2);
    let (refused, work) = ogeom_bool::work::counted(|| {
        ogeom_fillet::BlendRequest::new()
            .round(crease, 0.05176541272498258)
            .build(&mut model, &sharp, T)
    });
    let refusal = refused
        .expect_err("the engine builds no round here")
        .to_string();
    assert!(
        refusal.contains("builds no round of this kind"),
        "{refusal}"
    );
    assert_eq!(work.stated_retries, 2, "{work:?}");
}
