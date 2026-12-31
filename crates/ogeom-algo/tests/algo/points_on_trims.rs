//! Points on a face's own trim, or a hair off it, whose side is known in
//! closed form.
#![allow(clippy::unwrap_used, reason = "test code")]

use std::f64::consts::TAU;
use std::time::Duration;

use ogeom_algo::Containment::{In, On, Out};
use ogeom_algo::classify::classify_on_face_precise;
use ogeom_core::progress::{Watch, watched};
use ogeom_core::{OgeomError, Tolerances};
use ogeom_geom::{BSplineCurve, CircleCurve, Curve3d as _, Line2d, LineCurve, PlaneSurface};
use ogeom_math::{Circle, Frame, KnotVector, Plane, Point, Point2, Transform, Vector};
use ogeom_topo::{Location, Model, NodeData, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// Ten times the confusion distance a point on the trim is allowed: clear
/// of it on either side.
const CLEAR: f64 = 1e-6;

fn disc(m: &mut Model, radius: f64) -> Shape {
    let circle = CircleCurve::new(Circle::new(Frame::WORLD, radius, T).unwrap());
    let edge = ogeom_algo::make_edge(m, circle.into(), (0.0, TAU), T)
        .unwrap()
        .shape;
    let plane = PlaneSurface::new(Plane::new(Frame::WORLD)).into();
    ogeom_algo::make_face_with_pcurves(m, plane, &[vec![edge]], T)
        .unwrap()
        .shape
}

/// A disc of radius 1000: no polyline of 2^20 sides keeps within 1e-9 of
/// its rim, which takes `pi / sqrt(2 * 1e-9 / 1000)` = 2.2 million, so a
/// point on the rim is never settled by drawing the rim finer.
#[test]
fn a_point_on_a_rim_no_polyline_holds_is_on_it() {
    let mut m = Model::new();
    let face = disc(&mut m, 1000.0);
    for angle in [0.0, 0.3, 2.0, 4.1] {
        let at = |r: f64| Point::new(r * f64::cos(angle), r * f64::sin(angle), 0.0);
        for (radius, side) in [(1000.0, On), (1000.0 - CLEAR, In), (1000.0 + CLEAR, Out)] {
            assert_eq!(
                classify_on_face_precise(&m, &face, at(radius), T).unwrap(),
                side,
                "at {radius} from the centre, {angle} round it"
            );
        }
    }
}

/// The region of a plane between a wave of a spline and a line below it:
/// the wave's own points are on the trim, and points a hair to either side
/// along its normal are in and out. The parameters fall between the
/// samples a search for the foot would take.
#[test]
fn a_point_on_a_spline_trim_is_on_it_and_one_beside_it_is_not() {
    let mut m = Model::new();
    let poles = [
        (0.0, 0.0),
        (2.0, 5.0),
        (4.0, -4.0),
        (6.0, 6.0),
        (8.0, -3.0),
        (10.0, 0.0),
    ]
    .map(|(x, y)| Point::new(x, y, 0.0));
    let knots = KnotVector::new(vec![0.0, 0.0, 0.0, 0.0, 0.4, 0.7, 1.0, 1.0, 1.0, 1.0], 3).unwrap();
    let wave = BSplineCurve::new(knots, poles.to_vec(), T).unwrap();
    let corners = [
        poles[5],
        Point::new(10.0, -10.0, 0.0),
        Point::new(0.0, -10.0, 0.0),
        poles[0],
    ];
    let ends = corners.map(|p| ogeom_algo::make_vertex(&mut m, p).shape);
    let mut wire = vec![
        ogeom_algo::make_edge_between(
            &mut m,
            wave.clone().into(),
            (0.0, 1.0),
            &ends[3],
            &ends[0],
            T,
        )
        .unwrap()
        .shape,
    ];
    for i in 0..3 {
        let line = LineCurve::segment(corners[i], corners[i + 1], T).unwrap();
        let range = line.domain();
        wire.push(
            ogeom_algo::make_edge_between(&mut m, line.into(), range, &ends[i], &ends[i + 1], T)
                .unwrap()
                .shape,
        );
    }
    let plane = PlaneSurface::new(Plane::new(Frame::WORLD)).into();
    let face = ogeom_algo::make_face_with_pcurves(&mut m, plane, &[wire], T)
        .unwrap()
        .shape;
    for t in [0.013, 0.1234, 0.377, 0.55, 0.713, 0.9] {
        let on = wave.point_at(t, T).unwrap();
        let along = wave.d1_at(t, T).unwrap();
        let up = Vector::new(-along.y, along.x, 0.0) / along.magnitude();
        for (point, side) in [(on, On), (on + up * CLEAR, Out), (on - up * CLEAR, In)] {
            assert_eq!(
                classify_on_face_precise(&m, &face, point, T).unwrap(),
                side,
                "{point:?} beside the wave at {t}"
            );
        }
    }
}

/// The wall of a drum: points on either rim and on the seam are on its
/// trim, the seam's being drawn on both sides of the chart.
#[test]
fn a_point_on_a_drum_wall_s_rim_or_seam_is_on_its_trim() {
    let mut m = Model::new();
    let drum = ogeom_algo::make_cylinder(&mut m, Frame::WORLD, 1000.0, 200.0, T)
        .unwrap()
        .shape;
    let at = |angle: f64, z: f64| Point::new(1000.0 * angle.cos(), 1000.0 * angle.sin(), z);
    let middle = at(1.0, 100.0);
    let wall = explore_unique(&m, &drum, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| classify_on_face_precise(&m, f, middle, T).unwrap() == In)
        .unwrap();
    for (angle, z, side) in [
        (0.7, 0.0, On),
        (3.9, 200.0, On),
        (0.0, 77.0, On),
        (0.7, CLEAR, In),
        (0.7, -CLEAR, Out),
    ] {
        assert_eq!(
            classify_on_face_precise(&m, &wall, at(angle, z), T).unwrap(),
            side,
            "at {angle} round the drum and {z} up it"
        );
    }
}

/// A point past the confusion distance off the rim of the same disc by a
/// ten-thousandth of it is settled by no chord down to 1e-9: the rim is
/// drawn to its last side, which takes many times the 20 ms after which the
/// watch is cancelled, and the answer is the cancel.
#[test]
fn a_trim_drawn_fine_stops_when_its_watch_is_cancelled() {
    let mut m = Model::new();
    let face = disc(&mut m, 1000.0);
    let point = Point::new(1000.0 - 1.0001e-7, 0.0, 0.0);
    let watch = Watch::new();
    let stop = watch.canceller();
    let found = std::thread::scope(|scope| {
        scope.spawn(move || {
            std::thread::sleep(Duration::from_millis(20));
            stop.cancel();
        });
        watched(&watch, || classify_on_face_precise(&m, &face, point, T))
    });
    assert!(matches!(found, Err(OgeomError::Cancelled)), "{found:?}");
}

/// A square whose foot is an edge that also bounds the same plane a
/// hundredth higher, at another placement, as a swept edge bounds its wall
/// at both ends: the higher line is no trim of this square, and a point on
/// it is inside.
#[test]
fn a_point_on_the_same_edge_placed_elsewhere_is_not_on_the_trim() {
    const LIFT: f64 = 0.01;
    let mut m = Model::new();
    let corners =
        [(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0)].map(|(x, y)| Point::new(x, y, 0.0));
    let ends = corners.map(|p| ogeom_algo::make_vertex(&mut m, p).shape);
    let mut wire = Vec::new();
    for i in 0..4 {
        let j = (i + 1) % 4;
        let line = LineCurve::segment(corners[i], corners[j], T).unwrap();
        let range = line.domain();
        wire.push(
            ogeom_algo::make_edge_between(&mut m, line.into(), range, &ends[i], &ends[j], T)
                .unwrap()
                .shape,
        );
    }
    let foot = wire[0].clone();
    let plane = PlaneSurface::new(Plane::new(Frame::WORLD)).into();
    let face = ogeom_algo::make_face_with_pcurves(&mut m, plane, &[wire], T)
        .unwrap()
        .shape;
    let NodeData::Face(data) = m.node(&face).unwrap().data() else {
        panic!("not a face")
    };
    let surface = data.surface;
    let lifted = m.add_datum(Transform::translation(Vector::new(0.0, LIFT, 0.0)));
    let line = Line2d::segment(Point2::new(0.0, LIFT), Point2::new(10.0, LIFT), T).unwrap();
    ogeom_algo::attach_pcurve(
        &mut m,
        &foot,
        line.into(),
        surface,
        Location::of(lifted),
        (0.0, 10.0),
    )
    .unwrap();
    for (y, side) in [(LIFT, In), (0.0, On), (CLEAR, In), (-CLEAR, Out)] {
        assert_eq!(
            classify_on_face_precise(&m, &face, Point::new(5.0, y, 0.0), T).unwrap(),
            side,
            "{y} above the foot"
        );
    }
}
