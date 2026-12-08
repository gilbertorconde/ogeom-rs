//! Booleans run inside `sharing_sections` take a section an earlier one
//! asked from its answer, and build what they build alone.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom::algo::{make_box, make_cylinder, volume_properties};
use ogeom::boolean::{cut, sharing_sections};
use ogeom::core::Tolerances;
use ogeom::math::{Direction, Frame, Point, Vector};
use ogeom::mesh::Deflection;
use ogeom::topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// A 10 mm cube with a bore of radius 2 leaning through it, cut, read as
/// its volume's bits and its face count, with the sections the cut solved.
fn bored(model: &mut Model) -> ((u64, usize), usize) {
    let block = make_box(model, Frame::WORLD, (10.0, 10.0, 10.0), T)
        .unwrap()
        .shape;
    let axis = Direction::new(Vector::new(0.3, 0.2, 1.0), T).unwrap();
    let at = Frame::new(Point::new(3.5, 4.0, -2.0), axis, Direction::X, T).unwrap();
    let bore = make_cylinder(model, at, 2.0, 16.0, T).unwrap().shape;
    let (built, work) = ogeom_bool::work::counted(|| cut(model, &block, &bore, T));
    let shape = built.unwrap().shape;
    (read(model, &shape), work.sections_solved)
}

fn read(model: &Model, shape: &Shape) -> (u64, usize) {
    let volume = volume_properties(model, shape, Deflection::default(), T)
        .unwrap()
        .mass;
    let faces = explore_unique(model, shape, ShapeType::Face).unwrap().len();
    (volume.to_bits(), faces)
}

#[test]
fn a_boolean_asking_sections_an_earlier_one_asked_solves_none_and_builds_the_same() {
    let alone = bored(&mut Model::new());
    assert!(alone.1 > 0, "the cut solves its sections");
    let (first, again, after) = sharing_sections(|| {
        let mut model = Model::new();
        let first = bored(&mut model);
        // A sharing inside another is the outer one, and ending it ends
        // nothing.
        let again = sharing_sections(|| bored(&mut model));
        let after = bored(&mut model);
        (first, again, after)
    });
    assert_eq!(
        first, alone,
        "the first cut inside solves as many and builds the same"
    );
    for later in [again, after] {
        assert_eq!(later.0, alone.0, "a later cut builds the same");
        assert_eq!(later.1, 0, "a later cut takes every section from the first");
    }
    // Outside, the answers are gone.
    assert_eq!(bored(&mut Model::new()), alone);
}
