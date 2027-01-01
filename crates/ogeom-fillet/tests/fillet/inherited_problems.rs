//! A body that comes in failing its check, broken far from the edges asked:
//! the rounds are judged on what they did, the input's own problems left as
//! they came.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_core::Tolerances;
use ogeom_fillet::BlendRequest;
use ogeom_geom::Curve3d as _;
use ogeom_math::{Direction, Frame, Point, Vector};
use ogeom_mesh::Deflection;
use ogeom_topo::{Model, NodeData, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// The edge of `solid` whose middle `at` holds of.
fn edge_where(model: &Model, solid: &Shape, at: &dyn Fn(Point) -> bool) -> Shape {
    explore_unique(model, solid, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .find(|e| {
            ogeom_algo::placed_edge_curve(model, e, T)
                .unwrap()
                .is_some_and(|(c, (a, b))| at(c.point_at(0.5 * (a + b), T).unwrap()))
        })
        .expect("no edge there")
}

/// What the kernel's check says of `solid`, in order.
fn problems(model: &Model, solid: &Shape) -> Vec<String> {
    let mut said: Vec<String> = ogeom_algo::check(model, solid, T)
        .unwrap()
        .problems
        .into_iter()
        .map(|p| p.what)
        .collect();
    said.sort();
    said
}

fn volume(model: &Model, solid: &Shape) -> f64 {
    ogeom_algo::volume_properties(model, solid, Deflection::default(), T)
        .unwrap()
        .mass
}

/// A block 20 × 20 × 10 bored through about (4, 4), radius 2. Every node is
/// its own, as an imported body's are.
fn bored_block(model: &mut Model) -> Shape {
    let block = ogeom_algo::make_box(model, Frame::WORLD, (20.0, 20.0, 10.0), T)
        .unwrap()
        .shape;
    let axis = Frame::new(Point::new(4.0, 4.0, -1.0), Direction::Z, Direction::X, T).unwrap();
    let bore = ogeom_algo::make_cylinder(model, axis, 2.0, 12.0, T)
        .unwrap()
        .shape;
    let bored = ogeom_bool::cut(model, &block, &bore, T).unwrap().shape;
    let bored = explore_unique(model, &bored, ShapeType::Solid).unwrap()[0].clone();
    ogeom_algo::baked_where_placed(model, &bored, T)
        .unwrap()
        .shape
}

/// [`bored_block`], the vertex of the bore's lower rim lifted `by` off the
/// curves that end at it.
fn block_with_a_broken_rim(model: &mut Model, by: f64) -> Shape {
    let solid = bored_block(model);
    let rim = edge_where(model, &solid, &|p| {
        ((p.x - 4.0).hypot(p.y - 4.0) - 2.0).abs() < 1e-9 && p.z.abs() < 1e-9
    });
    let vertex = explore_unique(model, &rim, ShapeType::Vertex).unwrap()[0].clone();
    let Some(NodeData::Vertex(data)) = model.node_mut(&vertex).map(ogeom_topo::TShape::data_mut)
    else {
        panic!("not a vertex")
    };
    data.point += Vector::new(0.0, 0.0, by);
    solid
}

/// The top edge across the block from the bore is rounded 1, the rim's
/// vertex off by from just past its tolerance to half the bore's radius: the
/// round is built, it takes off `(1 - π/4) r²` along its length, and the
/// result has the problems the block came in with and no others.
#[test]
fn a_round_far_from_a_broken_face_keeps_the_input_s_problems_and_no_more() {
    for by in [1.01e-7, 1e-6, 1e-4, 0.01, 1.0] {
        let mut model = Model::new();
        let solid = block_with_a_broken_rim(&mut model, by);
        let before = problems(&model, &solid);
        assert!(!before.is_empty(), "{by}: the rim reads broken");
        let edge = edge_where(&model, &solid, &|p| {
            p.distance(Point::new(20.0, 10.0, 10.0)) < 1e-9
        });
        let mass = volume(&model, &solid);
        let rounded = BlendRequest::new()
            .round([edge], 1.0)
            .build(&mut model, &solid, T)
            .unwrap_or_else(|e| panic!("{by}: {e}"))
            .shape;
        assert_eq!(problems(&model, &rounded), before, "{by}");
        let taken = mass - volume(&model, &rounded);
        let want = (1.0 - core::f64::consts::FRAC_PI_4) * 20.0;
        // Exact faces: both volumes come from their closed forms, rounded.
        assert!((taken - want).abs() <= 1e-8, "{by}: {taken} against {want}");
    }
}

/// The three edges of the corner across from the broken rim rounded 1, their
/// tools taking one ball and applied by a boolean that copies every face it
/// leaves alone: they take off as much as from the same block with its rim
/// whole, and the broken one keeps its problems and no others.
#[test]
fn a_ball_corner_far_from_a_broken_face_takes_off_what_it_takes_off_a_whole_block() {
    let corner = [(20.0, 10.0, 10.0), (20.0, 20.0, 5.0), (10.0, 20.0, 10.0)];
    let rounded = |model: &mut Model, solid: &Shape| {
        let edges = corner
            .map(|(x, y, z)| edge_where(model, solid, &|p| p.distance(Point::new(x, y, z)) < 1e-9));
        let built = BlendRequest::new()
            .round(edges, 1.0)
            .build(model, solid, T)
            .unwrap()
            .shape;
        let taken = volume(model, solid) - volume(model, &built);
        (taken, problems(model, &built))
    };
    let mut whole = Model::new();
    let sound = bored_block(&mut whole);
    let (want, none) = rounded(&mut whole, &sound);
    assert!(none.is_empty(), "{none:?}");
    let mut model = Model::new();
    let solid = block_with_a_broken_rim(&mut model, 0.01);
    let before = problems(&model, &solid);
    let (got, after) = rounded(&mut model, &solid);
    assert_eq!(after, before);
    // One construction on faces the lifted vertex does not bound: equal but
    // for rounding.
    assert!((got - want).abs() <= 1e-8, "{got} against {want}");
}
