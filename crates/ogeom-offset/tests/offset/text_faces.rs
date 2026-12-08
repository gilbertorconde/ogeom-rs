//! Text drawn with a round pen as planar faces, and embossed.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use core::f64::consts::{PI, SQRT_2};
use ogeom_core::Tolerances;
use ogeom_math::{Frame, Vector};
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

fn area(m: &Model, s: &Shape) -> f64 {
    ogeom_algo::surface_properties(m, s, ogeom_mesh::Deflection::with_chord(1e-5).unwrap(), T)
        .unwrap()
        .mass
}

fn faces_of(m: &mut Model, text: &str, width: f64) -> Vec<Shape> {
    // Nine tall: one font unit to the millimetre.
    let built = ogeom_offset::make_text_faces(m, text, &Frame::WORLD, 9.0, width, T)
        .unwrap_or_else(|e| panic!("{text:?}: {e}"));
    let faces = explore_unique(m, &built.shape, ShapeType::Face).unwrap();
    for face in &faces {
        let diagnosis = ogeom_algo::check(m, face, T).unwrap();
        assert!(diagnosis.is_valid(), "{text:?}: {:?}", diagnosis.problems);
    }
    faces
}

/// A closed stroke comes back as a closed wire: the O's ends meet.
#[test]
fn a_stroke_returning_to_its_start_is_a_closed_wire() {
    let mut m = Model::new();
    let text = ogeom_algo::make_text(&mut m, "O.", &Frame::WORLD, 9.0, T).unwrap();
    for wire in explore_unique(&m, &text.shape, ShapeType::Wire).unwrap() {
        assert!(ogeom_algo::is_wire_closed(&m, &wire, T).unwrap());
    }
}

/// The band a round pen of half width `h` draws round a closed convex
/// polygon of area `a` and perimeter `l`: the polygon grown by `h`
/// (`a + l h + pi h^2`) less the polygon shrunk by `h`, whose corners stay
/// sharp (`a - l h + h^2 sum cot(alpha/2)` over its interior angles).
fn loop_band(a: f64, l: f64, cot_sum: f64, h: f64) -> f64 {
    (a + l * h + PI * h * h) - (a - l * h + h * h * cot_sum)
}

/// The O, an octagon of area 46 and perimeter 14 + 8 sqrt 2 with eight
/// corners of 135 degrees, and the dot, a square of side 0.8, each drawn
/// 0.4 wide: one face each, of the band's area.
#[test]
fn an_o_and_a_dot_cover_their_bands() {
    let h = 0.2;
    let o = loop_band(46.0, 14.0 + 8.0 * SQRT_2, 8.0 * (SQRT_2 - 1.0), h);
    let dot = loop_band(0.64, 3.2, 4.0, h);
    for (text, want) in [("O", o), (".", dot)] {
        let mut m = Model::new();
        let faces = faces_of(&mut m, text, 2.0 * h);
        assert_eq!(faces.len(), 1, "{text:?}");
        let got = area(&m, &faces[0]);
        assert!(
            (got - want).abs() < 1e-6 * want,
            "{text:?}: {got} by hand {want}"
        );
    }
}

/// Strokes touching themselves or each other (the B's bowls on its stem,
/// the 8's waist, the P's bowl, the 4's crossing) draw one face per piece
/// of ink.
#[test]
fn self_touching_strokes_draw_one_face_per_glyph() {
    let mut m = Model::new();
    assert_eq!(faces_of(&mut m, "OB8.", 0.4).len(), 4);
    assert_eq!(faces_of(&mut m, "P4R69Q", 0.6).len(), 6);
}

/// Text embossed 1 high on a plate: the plate and the ink's faces swept up
/// 1, fused, valid, of the plate's volume plus the ink's area.
#[test]
fn text_embosses_onto_a_plate() {
    let mut m = Model::new();
    let plate = ogeom_algo::make_box(
        &mut m,
        Frame::new(
            ogeom_math::Point::new(-4.0, -4.0, -3.0),
            ogeom_math::Direction::Z,
            ogeom_math::Direction::X,
            T,
        )
        .unwrap(),
        (80.0, 17.0, 3.0),
        T,
    )
    .unwrap()
    .shape;
    let faces = faces_of(&mut m, "ogeom 0.9", 0.8);
    let ink: f64 = faces.iter().map(|f| area(&m, f)).sum();
    let mut solids = vec![plate];
    for face in &faces {
        solids.push(
            ogeom_algo::make_prism(&mut m, face, Vector::new(0.0, 0.0, 1.0), T)
                .unwrap()
                .shape,
        );
    }
    let embossed = ogeom_bool::fuse_all(&mut m, &solids, T).unwrap().shape;
    let diagnosis = ogeom_algo::check(&m, &embossed, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
    let got = ogeom_algo::volume_properties(&m, &embossed, ogeom_mesh::Deflection::default(), T)
        .unwrap()
        .mass;
    let want = 80.0 * 17.0 * 3.0 + ink;
    assert!((got - want).abs() < 1e-6 * want, "{got} against {want}");
}
