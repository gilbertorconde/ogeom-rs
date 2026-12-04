//! A round the blend engine refuses by name after more than one route has
//! tried it: each tool boolean the request saw refused is not asked again
//! on the same operands.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_algo::{PointDistance, make_box, make_cylinder};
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

/// The rim of a drum of radius 3.19 cut by a plane tilted 12.5 degrees,
/// rounded at 0.176: a closed crease the marched route and the closed
/// crease route both round over the same band, whose boolean against the
/// drum refuses. The request is refused by name, and the boolean reaches
/// its last retry once, not once per route.
#[test]
#[ignore = "heavy"]
fn a_rim_round_both_routes_build_alike_asks_its_refused_boolean_once() {
    let mut model = Model::new();
    let g = Frame::new(
        Point::new(-2.6246864879295515, 1.4690581992229736, -2.051717618056635),
        Direction::new(
            Vector::new(0.18428318359135346, 0.6710527287009865, -0.7181420079262846),
            T,
        )
        .unwrap(),
        Direction::new(
            Vector::new(
                -0.9828731903177722,
                0.12581860449637552,
                -0.13464757895019547,
            ),
            T,
        )
        .unwrap(),
        T,
    )
    .unwrap();
    let (radius, height) = (3.1854577296606617, 8.184379755596764);
    let n = Vector::new(
        -0.013924394538841478,
        0.744563472610155,
        -0.6674064327615024,
    );
    let p = Point::new(-1.6149451447291778, 5.14595193652328, -5.986627258537382);
    let ux = Vector::new(
        4.3079195385877055e-19,
        -0.667471143475589,
        -0.7446356643536419,
    );
    let size = 24.92621067423941;
    let drum = make_cylinder(&mut model, g, radius, height, T)
        .unwrap()
        .shape;
    let uy = n.cross(ux);
    let lid = Frame::new(
        p - ux * (size / 2.0) - uy * (size / 2.0),
        Direction::new(n, T).unwrap(),
        Direction::new(ux, T).unwrap(),
        T,
    )
    .unwrap();
    let lid = make_box(&mut model, lid, (size, size, size), T)
        .unwrap()
        .shape;
    let sharp = ogeom_bool::cut(&mut model, &drum, &lid, T).unwrap().shape;
    let wall = face_at(
        &model,
        &sharp,
        Point::new(-1.229630348869812, 3.7541625293399807, -0.25470411871749654),
    );
    let cap = face_at(&model, &sharp, p);
    let theirs = explore_unique(&model, &cap, ShapeType::Edge).unwrap();
    let rim: Vec<Shape> = explore_unique(&model, &wall, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| theirs.iter().any(|t| t.node() == e.node()))
        .collect();
    let (refused, work) = ogeom_bool::work::counted(|| {
        ogeom_fillet::BlendRequest::new()
            .round(rim, 0.1761344389549372)
            .build(&mut model, &sharp, T)
    });
    let refusal = refused
        .expect_err("the engine builds no round here")
        .to_string();
    assert!(
        refusal.contains("builds no round of this kind"),
        "{refusal}"
    );
    assert_eq!(work.stated_retries, 1, "{work:?}");
}
