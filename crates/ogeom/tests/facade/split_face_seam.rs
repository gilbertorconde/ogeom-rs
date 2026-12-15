//! Closed surfaces split along a ring round them, which crosses their seam:
//! the seam is cut once, and the pieces are the closed-form zones.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use core::f64::consts::PI;

use ogeom::algo::{
    check, make_cone, make_cylinder, make_edge, make_sphere, surface_properties, volume_properties,
};
use ogeom::core::Tolerances;
use ogeom::geom::{CircleCurve, Curve, Curve3d as _};
use ogeom::heal::{Projection, split_face};
use ogeom::math::{Circle, Direction, Frame, Plane, Point, Vector};
use ogeom::mesh::Deflection;
use ogeom::offset::apply_draft;
use ogeom::topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// A circle of radius `r` round z at height `z`, starting `turn` radians
/// round from +x.
fn ring(model: &mut Model, z: f64, r: f64, turn: f64) -> Shape {
    let x = Direction::new(Vector::new(turn.cos(), turn.sin(), 0.0), T).unwrap();
    let frame = Frame::new(Point::new(0.0, 0.0, z), Direction::Z, x, T).unwrap();
    let curve: Curve = CircleCurve::new(Circle::new(frame, r, T).unwrap()).into();
    let range = curve.domain();
    make_edge(model, curve, range, T).unwrap().shape
}

/// The one face of `solid` that is neither flat nor a disc: the curved one.
fn curved(model: &Model, solid: &Shape) -> Shape {
    explore_unique(model, solid, ShapeType::Face)
        .unwrap()
        .into_iter()
        .max_by(|a, b| area(model, a).total_cmp(&area(model, b)))
        .unwrap()
}

fn area(model: &Model, face: &Shape) -> f64 {
    let fine = Deflection {
        chord: 1e-4,
        angular: 0.01,
        ..Deflection::default()
    };
    surface_properties(model, face, fine, T).unwrap().mass
}

/// The heights of the vertices of `shape` on the seam meridian, the half
/// plane y = 0, x > 0, away from the rims at `lo` and `hi`.
fn on_seam(model: &Model, shape: &Shape, lo: f64, hi: f64) -> Vec<f64> {
    explore_unique(model, shape, ShapeType::Vertex)
        .unwrap()
        .iter()
        .map(|v| model.node(v).unwrap().data().as_vertex().unwrap().point)
        .filter(|p| p.y.abs() < 1e-6 && p.x > 1e-6 && p.z > lo + 1e-3 && p.z < hi - 1e-3)
        .map(|p| p.z)
        .collect()
}

/// One vertex on the seam, at the ring's height `z`.
fn cut_once_at(model: &Model, shape: &Shape, lo: f64, hi: f64, z: f64) {
    let seam = on_seam(model, shape, lo, hi);
    assert_eq!(seam.len(), 1, "{seam:?}");
    assert!((seam[0] - z).abs() < 1e-9, "{seam:?}");
}

/// The pieces' areas, smaller first, each within 1e-6 relative of `want`.
fn split_into(model: &mut Model, solid: &Shape, edge: Shape, want: [f64; 2]) -> Shape {
    let face = curved(model, solid);
    let built = split_face(model, solid, &face, &[edge], Projection::OnFace, T).unwrap();
    let diagnosis = check(model, &built.shape, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    let mut got: Vec<f64> = built
        .history
        .modified(&face)
        .iter()
        .map(|p| area(model, p))
        .collect();
    got.sort_by(f64::total_cmp);
    assert_eq!(got.len(), 2);
    for (g, w) in got.iter().zip(want) {
        assert!((g - w).abs() < w * 1e-6, "{got:?} against {want:?}");
    }
    built.shape
}

/// A drum of radius 10 and height 20 split round its middle, the ring
/// starting on the seam and away from it: two bands of 200 pi, the seam
/// cut once at the ring, and only the ring's own start besides.
#[test]
fn a_drum_split_round_its_middle_cuts_its_seam_once() {
    for turn in [0.0, 0.5, 3.0] {
        let mut model = Model::new();
        let drum = make_cylinder(&mut model, Frame::WORLD, 10.0, 20.0, T)
            .unwrap()
            .shape;
        let edge = ring(&mut model, 10.0, 10.0, turn);
        let split = split_into(&mut model, &drum, edge, [200.0 * PI, 200.0 * PI]);
        let off_seam = usize::from(turn != 0.0);
        let inside = explore_unique(&model, &split, ShapeType::Vertex)
            .unwrap()
            .len()
            - 2;
        cut_once_at(&model, &split, 0.0, 20.0, 10.0);
        assert_eq!(inside, 1 + off_seam, "turn {turn}");
    }
}

/// A cone frustum from radius 10 at z = 0 to 5 at z = 20 split at z = 10,
/// where its radius is 7.5: bands of pi (r1 + r2) times their slant.
#[test]
fn a_cone_split_round_its_middle_cuts_its_seam_once() {
    let mut model = Model::new();
    let cone = make_cone(&mut model, Frame::WORLD, 10.0, 5.0, 20.0, T)
        .unwrap()
        .shape;
    let edge = ring(&mut model, 10.0, 7.5, 0.0);
    let slant = 2.5_f64.hypot(10.0);
    let split = split_into(
        &mut model,
        &cone,
        edge,
        [PI * 12.5 * slant, PI * 17.5 * slant],
    );
    cut_once_at(&model, &split, 0.0, 20.0, 10.0);
}

/// A sphere of radius 10 split at z = 5: zones of 2 pi R h, 100 pi above
/// and 300 pi below.
#[test]
fn a_sphere_split_round_a_parallel_cuts_its_seam_once() {
    let mut model = Model::new();
    let ball = make_sphere(&mut model, Frame::WORLD, 10.0, T)
        .unwrap()
        .shape;
    let edge = ring(&mut model, 5.0, 75.0_f64.sqrt(), 0.0);
    let split = split_into(&mut model, &ball, edge, [100.0 * PI, 300.0 * PI]);
    cut_once_at(&model, &split, -10.0, 10.0, 5.0);
}

/// The drum's upper band drafted 3 degrees about the ring: a drum of
/// height 10 under a frustum of `pi (1000 - 1000 t + 1000 t^2 / 3)`.
#[test]
fn the_upper_band_of_a_split_drum_drafts_about_the_ring() {
    let mut model = Model::new();
    let drum = make_cylinder(&mut model, Frame::WORLD, 10.0, 20.0, T)
        .unwrap()
        .shape;
    let edge = ring(&mut model, 10.0, 10.0, 0.0);
    let split = split_into(&mut model, &drum, edge, [200.0 * PI, 200.0 * PI]);
    let upper = explore_unique(&model, &split, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| {
            let p = ogeom::algo::face_normal(&model, f, T).unwrap();
            p.1.z.abs() < 1e-9 && p.0.z > 10.0
        })
        .unwrap();
    let a = 3.0_f64.to_radians();
    let neutral = Plane::through(Point::new(0.0, 0.0, 10.0), Direction::Z);
    let built = apply_draft(&mut model, &split, &[upper], neutral, Direction::Z, a, T).unwrap();
    let diagnosis = check(&model, &built.shape, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    let t = a.tan();
    let want = PI * 1000.0 + PI * (1000.0 - 1000.0 * t + 1000.0 * t * t / 3.0);
    let got = volume_properties(&model, &built.shape, Deflection::default(), T)
        .unwrap()
        .mass;
    assert!((got - want).abs() < want * 1e-9, "{got} against {want}");
}
