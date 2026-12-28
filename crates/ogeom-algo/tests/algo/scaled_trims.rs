//! Trims of faces placed with a scale, read by the callers that measure a
//! ring's sag against the chord on the face's unplaced surface.
//!
//! Each case is a circle of radius `R` in the face's own frame, placed at a
//! scale of a hundredth, and a point a fixed distance in from (or out past)
//! the true circle: whether it lies on the face is known in closed form,
//! and the distance clears the chord band the caller reads with margin.
//! Each point stands where a ring drawn to the chord in space would cut
//! the circle short (between two of its vertices, the ring's first side
//! from angle 0), so reading the chord there instead puts it on the wrong
//! side.
#![allow(clippy::unwrap_used, reason = "test code")]

use std::f64::consts::TAU;

use ogeom_algo::classify::{FaceTrim, classify_on_face_precise};
use ogeom_algo::distance::{DistanceOptions, ShapeFeature, to_shape};
use ogeom_algo::{
    Containment, HalfSpaces, SolidBoundary, certify_face_within, classify_in_solid_exact,
    classify_on_face,
};
use ogeom_core::Tolerances;
use ogeom_geom::{CircleCurve, PlaneSurface, Surface as _, SurfaceGeometry};
use ogeom_math::{Circle, Frame, Plane, Point, Transform, Vector};
use ogeom_mesh::Deflection;
use ogeom_topo::{Filter, Location, Model, Shape, ShapeType};

const T: Tolerances = Tolerances::millimetres();
const SCALE: f64 = 0.01;

fn scaled(m: &mut Model, shape: &Shape) -> Shape {
    let placement = Transform::scaling(Point::ORIGIN, SCALE, T).unwrap();
    shape.located(Location::of(m.add_datum(placement)))
}

fn circle_edge(m: &mut Model, radius: f64) -> Shape {
    let circle = CircleCurve::new(Circle::new(Frame::WORLD, radius, T).unwrap());
    ogeom_algo::make_edge(m, circle.into(), (0.0, TAU), T)
        .unwrap()
        .shape
}

fn plane() -> SurfaceGeometry {
    PlaneSurface::new(Plane::new(Frame::WORLD)).into()
}

/// A disc of radius `radius` in its own frame, placed at [`SCALE`].
fn disc(m: &mut Model, radius: f64) -> Shape {
    let edge = circle_edge(m, radius);
    let face = ogeom_algo::make_face_with_pcurves(m, plane(), &[vec![edge]], T)
        .unwrap()
        .shape;
    scaled(m, &face)
}

/// The point at `radius` and `angle` about the origin in the plane `z`,
/// in space.
fn polar(radius: f64, angle: f64, z: f64) -> Point {
    Point::new(radius * angle.cos(), radius * angle.sin(), z)
}

/// A disc of radius 500 placed at a hundredth, radius 5 in space, and the
/// half-space below a plane square to the direction `pi / 32`, 4.888 out:
/// the disc stands 5 - 4.888 = 0.112 past it there, more than the fit of
/// 0.1, so no proof may hold. A chord of 0.025 in space is 2.5 in the
/// disc's frame, where the circle's ring is 32 sides, cut 500 (1 -
/// cos(pi / 32)) = 2.41 short at that direction: the disc then looked
/// 0.088 past the plane in space. Wholly below a plane at 5, it is proved.
#[test]
fn certify_reads_a_scaled_trim_to_its_own_chord() {
    let mut m = Model::new();
    let face = disc(&mut m, 500.0);
    let angle = TAU / 64.0;
    let normal = Vector::new(angle.cos(), angle.sin(), 0.0);
    let past = HalfSpaces::Below {
        normal,
        at: polar(4.888, angle, 0.0),
    };
    assert!(
        certify_face_within(&m, &face, &past, 0.1, T)
            .unwrap()
            .is_err()
    );
    let clear = HalfSpaces::Below {
        normal,
        at: polar(5.0, angle, 0.0),
    };
    assert!(
        certify_face_within(&m, &face, &clear, 0.1, T)
            .unwrap()
            .is_ok()
    );
}

/// A disc of radius 100 placed at a hundredth, and points one unit of its
/// own frame (a hundredth in space) inside the circle: past the chord of
/// 0.1 the trim is drawn to there, so on the face. Read as a chord in
/// space, the ring is 16 sides cut 100 (1 - cos(pi / 16)) = 1.92 short at
/// the direction `pi / 16`, past the point. Length controls shape meshes,
/// not sides, and leave the answer alone.
#[test]
fn classify_reads_a_scaled_rim_to_its_own_chord() {
    let mut m = Model::new();
    let face = disc(&mut m, 100.0);
    let angle = TAU / 32.0;
    let drawn = Deflection::for_tolerances(T);
    let sized = Deflection {
        min_edge: Some(0.5),
        max_edge: Some(1.0),
        ..drawn
    };
    for deflection in [drawn, sized] {
        let point = polar(99.0 * SCALE, angle, 0.0);
        assert_eq!(
            classify_on_face(&m, &face, point, deflection, T).unwrap(),
            Containment::In,
            "{deflection:?}"
        );
        let trim = FaceTrim::of(&m, &face, deflection, T).unwrap();
        let chart = (99.0 * angle.cos(), 99.0 * angle.sin());
        assert_eq!(
            trim.holds(&m, chart, T.confusion(), T).unwrap(),
            Containment::In,
            "{deflection:?}"
        );
    }
    assert_eq!(
        classify_on_face_precise(&m, &face, polar(99.0 * SCALE, angle, 0.0), T).unwrap(),
        Containment::In
    );
}

/// The same reading about a hole: an annulus between radii 200 and 100,
/// placed at a hundredth, and a point one unit inside the hole's circle,
/// off the face.
#[test]
fn classify_reads_a_scaled_hole_to_its_own_chord() {
    let mut m = Model::new();
    let outer = circle_edge(&mut m, 200.0);
    let hole = circle_edge(&mut m, 100.0).reversed();
    let face = ogeom_algo::make_face_with_pcurves(&mut m, plane(), &[vec![outer], vec![hole]], T)
        .unwrap()
        .shape;
    let face = scaled(&mut m, &face);
    let angle = TAU / 32.0;
    let deflection = Deflection::for_tolerances(T);
    let point = polar(99.0 * SCALE, angle, 0.0);
    assert_eq!(
        classify_on_face(&m, &face, point, deflection, T).unwrap(),
        Containment::Out
    );
    assert_eq!(
        classify_on_face_precise(&m, &face, point, T).unwrap(),
        Containment::Out
    );
    let trim = FaceTrim::of(&m, &face, deflection, T).unwrap();
    let chart = (99.0 * angle.cos(), 99.0 * angle.sin());
    assert_eq!(
        trim.holds(&m, chart, T.confusion(), T).unwrap(),
        Containment::Out
    );
}

/// A cylinder of radius 100 and height 200 placed at a hundredth, and a
/// point on its cap 0.015 of the cap's frame in from the rim: on the
/// boundary. Ring chords of 1e-3 drawn in space are 0.1 in the cap's
/// frame, a ring of 128 sides cut 100 (1 - cos(pi / 128)) = 0.030 short at
/// the direction `pi / 128`, so the point looked off the cap and inside.
#[test]
fn solid_boundary_reads_a_scaled_cap_to_its_own_chord() {
    let mut m = Model::new();
    let rod = ogeom_algo::make_cylinder(&mut m, Frame::WORLD, 100.0, 200.0, T)
        .unwrap()
        .shape;
    let rod = scaled(&mut m, &rod);
    // Each cap's height in space, read off its surface.
    let mut caps = Vec::new();
    for face in ogeom_topo::explore(&m, &rod, Filter::OfType(ShapeType::Face)).unwrap() {
        let surface = m.node(&face).unwrap().data().as_face().unwrap().surface;
        let surface = m.geometry().surface(surface).unwrap();
        if matches!(surface, SurfaceGeometry::Plane(_)) {
            let placement = face.transform(m.datums()).unwrap();
            caps.push(placement.apply(surface.point_at(0.0, 0.0, T).unwrap()).z);
        }
    }
    assert_eq!(caps.len(), 2);
    let boundary = SolidBoundary::of(&m, &rod, 1e-3, T).unwrap();
    for z in caps {
        let point = polar(99.985 * SCALE, TAU / 256.0, z);
        assert_eq!(
            boundary.holds(&m, point, T).unwrap(),
            Containment::On,
            "cap at {z}"
        );
        assert_eq!(
            classify_in_solid_exact(&m, &rod, point, T).unwrap(),
            Containment::On,
            "cap at {z}"
        );
    }
}

/// A disc of radius 100 placed at a hundredth, and a point 0.5 above it,
/// over a point 0.015 of the disc's frame in from the rim: nearest the face
/// itself, at 0.5. Rings drawn to proximity's chord in space are cut short
/// past that point at the direction `pi / 128` (see above), and the rim
/// answered instead.
#[test]
fn distance_reads_a_scaled_rim_to_its_own_chord() {
    let mut m = Model::new();
    let face = disc(&mut m, 100.0);
    let point = polar(99.985 * SCALE, TAU / 256.0, 0.5);
    let found = to_shape(&m, &face, &[point], None, &DistanceOptions::default(), T).unwrap();
    let nearest = found[0].as_ref().unwrap();
    assert!(
        matches!(nearest.feature, ShapeFeature::Face(_)),
        "{:?}",
        nearest.feature
    );
    assert!(
        (nearest.distance - 0.5).abs() <= 1e-12,
        "{}",
        nearest.distance
    );
}

/// The faces of a box placed at a scale of a hundredth, of two and of
/// fifty present unit directions, each the box's own face normal: the
/// placement turns nothing, and scales points, not directions.
#[test]
fn a_scaled_face_presents_a_unit_direction() {
    for scale in [SCALE, 2.0, 50.0] {
        let mut model = Model::new();
        let block = ogeom_algo::make_box(&mut model, Frame::WORLD, (1.0, 2.0, 3.0), T)
            .unwrap()
            .shape;
        let placed = ogeom_algo::transformed(
            &mut model,
            &block,
            Transform::scaling(Point::ORIGIN, scale, T).unwrap(),
        )
        .unwrap()
        .shape;
        let faces = ogeom_topo::explore_unique(&model, &placed, ShapeType::Face).unwrap();
        assert_eq!(faces.len(), 6);
        for face in &faces {
            let (at, normal) = ogeom_algo::face_normal(&model, face, T).unwrap();
            assert!(
                (normal.magnitude() - 1.0).abs() <= 1e-15,
                "{scale}: {normal:?}"
            );
            // An axis direction, pointing out of the placed box.
            let axes = [normal.x, normal.y, normal.z].map(f64::abs);
            assert!(axes.iter().filter(|c| (**c - 1.0).abs() <= 1e-15).count() == 1);
            let middle = Point::new(0.5 * scale, scale, 1.5 * scale);
            assert!(
                (at - middle).dot(normal) > 0.0,
                "{scale}: {normal:?} at {at:?}"
            );
        }
    }
}
