//! A probe cache kept over a run of solids answers as a fresh one: which
//! faces read inside out, and the whole diagnosis, are the same warm and
//! cold. The run holds spline solids from separate models,
//! whose surfaces share ids and differ, and a solid one of whose faces
//! reads inside out.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom::algo::{
    ProbeCache, check, check_kept, inside_out_faces, inside_out_faces_kept, make_box,
};
use ogeom::core::Tolerances;
use ogeom::math::{Frame, Point};
use ogeom::topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// The first solid of a conformance part, in a model of its own.
fn part(name: &str) -> (Model, Shape) {
    let path = format!(
        "{}/../../tests/corpus/step-conformance/generated/{name}",
        env!("CARGO_MANIFEST_DIR")
    );
    let import = ogeom::io::read_step(&std::fs::read_to_string(path).unwrap(), T).unwrap();
    let solid = import.solids[0].clone();
    (import.document.model().clone(), solid)
}

/// Two overlapping boxes as the shells of one solid: the first box's top
/// face reads facing in over the half the second covers.
fn overlapping_boxes() -> (Model, Shape) {
    let mut model = Model::new();
    let first = make_box(&mut model, Frame::WORLD, (2.0, 1.0, 1.0), T)
        .unwrap()
        .shape;
    let at = Frame::WORLD.with_origin(Point::new(1.0, -1.0, 0.5));
    let second = make_box(&mut model, at, (2.0, 3.0, 1.0), T).unwrap().shape;
    let shells =
        [&first, &second].map(|s| explore_unique(&model, s, ShapeType::Shell).unwrap()[0].clone());
    let solid = model.add_solid(&shells).unwrap();
    (model, solid)
}

fn named(faces: &[Shape]) -> Vec<String> {
    faces
        .iter()
        .map(|f| format!("{:?} {:?}", f.node(), f.orientation()))
        .collect()
}

#[test]
fn a_kept_probe_cache_answers_as_a_fresh_one_over_a_run_of_solids() {
    let solids = [
        part("torus_ring_nurbs.step"),
        part("dome_nurbs.step"),
        overlapping_boxes(),
        part("cylinder_nurbs.step"),
    ];
    let kept = ProbeCache::new();
    let mut inside_out = 0;
    // Twice round: the first round reads every answer fresh into the
    // cache, the second reads them back, over surfaces another model
    // stored under the same id.
    for round in 0..2 {
        for (at, (model, solid)) in solids.iter().enumerate() {
            let cold = inside_out_faces(model, solid, T).unwrap();
            let warm = inside_out_faces_kept(model, solid, T, &kept).unwrap();
            assert_eq!(named(&warm), named(&cold), "solid {at}, round {round}");
            inside_out += cold.len();
            assert_eq!(
                check_kept(model, solid, T, &kept).unwrap().to_string(),
                check(model, solid, T).unwrap().to_string(),
                "solid {at}, round {round}"
            );
        }
    }
    assert!(inside_out > 0, "no face read inside out");
}
