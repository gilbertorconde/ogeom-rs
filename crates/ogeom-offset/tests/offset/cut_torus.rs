//! A torus cut by planes through its axis (a pipe elbow) offset inward and
//! shelled open at its cut faces. Each cut meridian moves to a plane off
//! the axis, which meets the moved torus in a quartic, and the tube seam
//! runs along a row of the torus's chart. The volumes are the tube's
//! cross-section integrated about the axis.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_algo::{Containment, check, classify_on_face, make_box, make_torus};
use ogeom_core::Tolerances;
use ogeom_math::{Direction, Frame, Point};
use ogeom_mesh::Deflection;
use ogeom_offset::{make_thick_solid, offset_shape};
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};
use std::f64::consts::{FRAC_PI_2, PI};

const T: Tolerances = Tolerances::millimetres();
const MAJOR: f64 = 6.0;
const MINOR: f64 = 2.0;
const WALL: f64 = 0.5;

fn volume(model: &Model, solid: &Shape) -> f64 {
    let deflection = Deflection {
        chord: 1e-4,
        ..Deflection::default()
    };
    ogeom_algo::volume_properties(model, solid, deflection, T)
        .unwrap()
        .mass
}

/// The torus about z kept where the box from `corner` of `size` holds it.
fn cut_torus(model: &mut Model, corner: Point, size: (f64, f64, f64)) -> Shape {
    let torus = make_torus(model, Frame::WORLD, MAJOR, MINOR, T)
        .unwrap()
        .shape;
    let frame = Frame::new(corner, Direction::Z, Direction::X, T).unwrap();
    let block = make_box(model, frame, size, T).unwrap().shape;
    ogeom_bool::common(model, &torus, &block, T).unwrap().shape
}

fn face_at(model: &Model, solid: &Shape, at: Point) -> Shape {
    explore_unique(model, solid, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| {
            classify_on_face(model, f, at, Deflection::default(), T).unwrap() == Containment::In
        })
        .expect("a face there")
}

/// The integral over the tube's disc of radius `minor`, about the axis,
/// of `arc(rho)` times `rho`: the volume swept by the angles `arc` keeps
/// of each circle about the axis. The disc is read at `x = minor sin p`,
/// which takes the square root off its edge, by the midpoint rule.
fn about_axis(minor: f64, arc: impl Fn(f64) -> f64) -> f64 {
    let n = 4000;
    let h = PI / f64::from(n);
    let mut total = 0.0;
    for i in 0..n {
        let p = -FRAC_PI_2 + (f64::from(i) + 0.5) * h;
        let (x, half_chord) = (minor * p.sin(), minor * p.cos());
        let rho = MAJOR + x;
        total += arc(rho) * rho * 2.0 * half_chord * minor * p.cos() * h;
    }
    total
}

fn valid(model: &Model, solid: &Shape) {
    let diagnosis = check(model, solid, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
}

#[test]
fn an_elbow_shells_open_at_both_ends() {
    let mut model = Model::new();
    let elbow = cut_torus(&mut model, Point::new(0.0, 0.0, -5.0), (10.0, 10.0, 10.0));
    let ends = [
        face_at(&model, &elbow, Point::new(MAJOR, 0.0, 0.0)),
        face_at(&model, &elbow, Point::new(0.0, MAJOR, 0.0)),
    ];
    let tube = make_thick_solid(&mut model, &elbow, &ends, WALL, T)
        .unwrap()
        .shape;
    valid(&model, &tube);
    let inner = MINOR - WALL;
    let by_hand = PI * PI * MAJOR * (MINOR * MINOR - inner * inner) / 2.0;
    let got = volume(&model, &tube);
    assert!(
        (got - by_hand).abs() < by_hand * 1e-6,
        "{got} against {by_hand}"
    );
}

#[test]
fn a_half_torus_shells_open_at_one_end() {
    let mut model = Model::new();
    let half = cut_torus(&mut model, Point::new(-10.0, 0.0, -5.0), (20.0, 10.0, 10.0));
    let open = face_at(&model, &half, Point::new(MAJOR, 0.0, 0.0));
    let shelled = make_thick_solid(&mut model, &half, &[open], WALL, T)
        .unwrap()
        .shape;
    valid(&model, &shelled);
    // The cavity keeps each circle's half above the cut, less the wall's
    // strip below y = WALL on the closed end's side.
    let cavity = about_axis(MINOR - WALL, |rho| PI - (WALL / rho).asin());
    let by_hand = PI * PI * MAJOR * MINOR * MINOR - cavity;
    let got = volume(&model, &shelled);
    assert!(
        (got - by_hand).abs() < by_hand * 1e-6,
        "{got} against {by_hand}"
    );
}

#[test]
fn a_half_torus_offsets_inward() {
    let mut model = Model::new();
    let half = cut_torus(&mut model, Point::new(-10.0, 0.0, -5.0), (20.0, 10.0, 10.0));
    let moved = offset_shape(&mut model, &half, -WALL, T).unwrap().shape;
    valid(&model, &moved);
    // The thinner tube kept above y = WALL.
    let by_hand = about_axis(MINOR - WALL, |rho| PI - 2.0 * (WALL / rho).asin());
    let got = volume(&model, &moved);
    assert!(
        (got - by_hand).abs() < by_hand * 1e-6,
        "{got} against {by_hand}"
    );
}
