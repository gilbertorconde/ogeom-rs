//! How big a body is: the smallest box holding it, not the carriers'.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use crate::cpu_time;
use cpu_time::cpu_time;

use ogeom::algo::{
    covers_whole_surface, face_bounds, make_box, make_cylinder, make_face, make_polygon,
    make_revolution, make_sphere, make_torus, tight_bounds,
};
use ogeom::core::Tolerances;
use ogeom::geom::PlaneSurface;
use ogeom::math::{Aabb, Axis, Direction, Frame, Plane, Point, Transform, Vector};
use ogeom::mesh::Deflection;
use ogeom::offset::move_faces;
use ogeom::topo::{Model, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

fn near(a: Point, b: Point) {
    assert!(a.distance(b) < 1e-6, "{a:?} against {b:?}");
}

#[test]
fn a_revolved_tube_reaches_its_outer_radius() {
    let mut model = Model::new();
    let pts =
        [(4.0, 0.0), (6.0, 0.0), (6.0, 10.0), (4.0, 10.0)].map(|(x, y)| Point::new(x, y, 0.0));
    let wire = make_polygon(&mut model, &pts, true, T).unwrap().shape;
    let face = make_face(
        &mut model,
        PlaneSurface::new(Plane::new(Frame::WORLD)).into(),
        &[wire],
        T,
    )
    .unwrap()
    .shape;
    let axis = Axis {
        location: Point::ORIGIN,
        direction: Direction::Y,
    };
    let tube = make_revolution(&mut model, &face, axis, core::f64::consts::TAU, T)
        .unwrap()
        .shape;
    let b = tight_bounds(&model, &tube, T).unwrap();
    near(b.low().unwrap(), Point::new(-6.0, 0.0, -6.0));
    near(b.high().unwrap(), Point::new(6.0, 10.0, 6.0));
}

#[test]
fn a_ball_and_a_box_are_as_big_as_they_are() {
    let mut model = Model::new();
    let ball = make_sphere(&mut model, Frame::WORLD, 5.0, T).unwrap().shape;
    let b = tight_bounds(&model, &ball, T).unwrap();
    near(b.low().unwrap(), Point::new(-5.0, -5.0, -5.0));
    near(b.high().unwrap(), Point::new(5.0, 5.0, 5.0));
    let block = make_box(&mut model, Frame::WORLD, (3.0, 4.0, 5.0), T)
        .unwrap()
        .shape;
    let b = tight_bounds(&model, &block, T).unwrap();
    near(b.low().unwrap(), Point::ORIGIN);
    near(b.high().unwrap(), Point::new(3.0, 4.0, 5.0));
}

/// A tilted frame about `origin`.
fn tilted(origin: Point) -> Frame {
    let z = Direction::new(Vector::new(0.3, -0.5, 0.8), T).unwrap();
    let x = Direction::new(Vector::new(0.8, 0.6, 0.0), T).unwrap();
    Frame::new(origin, z, x, T).unwrap()
}

#[test]
fn a_whole_ball_or_ring_is_as_big_as_its_closed_form_however_placed() {
    let c = Point::new(0.5, 1.5, -2.0);
    let d = Direction::new(Vector::new(-0.2, 0.9, 0.4), T).unwrap();
    let moves = [
        Transform::translation(Vector::ZERO),
        Transform::rotation(
            Axis {
                location: c,
                direction: d,
            },
            1.1,
        ),
        Transform::plane_mirror(c, d),
        Transform::point_mirror(c),
        Transform::scaling(c, 2.5, T).unwrap(),
        Transform::plane_mirror(c, d) * Transform::scaling(c, 0.4, T).unwrap(),
    ];
    let frame = tilted(Point::new(1.0, -2.0, 3.0));
    let (radius, major, minor) = (4.0, 5.0, 1.5);
    for t in moves {
        let mut model = Model::new();
        let ball = make_sphere(&mut model, frame, radius, T).unwrap().shape;
        let ring = make_torus(&mut model, frame, major, minor, T)
            .unwrap()
            .shape;
        let centre = t.apply(frame.origin());
        let axis = t.apply_vector(frame.z().vector()).normalized(T).unwrap();
        let scale = t.scale_factor().abs();
        for (solid, reach) in [
            (ball, [radius * scale; 3]),
            (
                ring,
                [Vector::X, Vector::Y, Vector::Z].map(|e| {
                    let along = axis.dot(e);
                    major * scale * (1.0 - along * along).max(0.0).sqrt() + minor * scale
                }),
            ),
        ] {
            let placed = model.placed(&solid, t);
            let face = explore_unique(&model, &placed, ShapeType::Face).unwrap()[0].clone();
            assert!(covers_whole_surface(&model, &face).unwrap());
            let b = tight_bounds(&model, &placed, T).unwrap();
            let reach = Vector::new(reach[0], reach[1], reach[2]);
            near(b.low().unwrap(), centre - reach);
            near(b.high().unwrap(), centre + reach);
        }
    }
}

#[test]
fn a_ball_with_a_corner_cut_away_reaches_only_where_it_is_left() {
    let mut model = Model::new();
    let ball = make_sphere(&mut model, Frame::WORLD, 5.0, T).unwrap().shape;
    let corner = Frame::new(Point::new(1.0, 1.0, 1.0), Direction::Z, Direction::X, T).unwrap();
    let block = make_box(&mut model, corner, (10.0, 10.0, 10.0), T)
        .unwrap()
        .shape;
    let cut = ogeom::boolean::cut(&mut model, &ball, &block, T)
        .unwrap()
        .shape;
    for face in explore_unique(&model, &cut, ShapeType::Face).unwrap() {
        assert!(!covers_whole_surface(&model, &face).unwrap());
    }
    // Every extreme of the ball stands clear of the corner taken.
    let b = tight_bounds(&model, &cut, T).unwrap();
    near(b.low().unwrap(), Point::new(-5.0, -5.0, -5.0));
    near(b.high().unwrap(), Point::new(5.0, 5.0, 5.0));
    // The corner of a ball, the eighth past (1, 1, 1), reaches no further
    // than the ball does along each axis there.
    let piece = ogeom::boolean::common(&mut model, &ball, &block, T)
        .unwrap()
        .shape;
    for face in explore_unique(&model, &piece, ShapeType::Face).unwrap() {
        assert!(!covers_whole_surface(&model, &face).unwrap());
    }
    let b = tight_bounds(&model, &piece, T).unwrap();
    let far = (25.0_f64 - 2.0).sqrt();
    near(b.low().unwrap(), Point::new(1.0, 1.0, 1.0));
    near(b.high().unwrap(), Point::new(far, far, far));
    holds_its_faces(&model, &piece);
}

/// A square plate drilled through with a grid of holes of radius 1.5,
/// `pitch` apart and from the edges.
fn drilled_plate(model: &mut Model, rows: u32, pitch: f64, height: f64) -> ogeom::topo::Shape {
    let size = pitch * f64::from(rows) + pitch;
    let block = make_box(model, Frame::WORLD, (size, size, height), T)
        .unwrap()
        .shape;
    let mut pins = Vec::new();
    for i in 0..rows {
        for j in 0..rows {
            let at = Point::new(
                pitch + pitch * f64::from(i),
                pitch + pitch * f64::from(j),
                -height,
            );
            let frame = Frame::new(at, Direction::Z, Direction::X, T).unwrap();
            pins.push(
                make_cylinder(model, frame, 1.5, 3.0 * height, T)
                    .unwrap()
                    .shape,
            );
        }
    }
    let pins = model.add_compound(&pins).unwrap();
    ogeom::boolean::cut(model, &block, &pins, T).unwrap().shape
}

/// Every face's kept box holds a fine mesh of the face and stands off its
/// extremes by no more than the mesh's chord and the face's tolerance.
fn holds_its_faces(model: &Model, shape: &ogeom::topo::Shape) {
    let chord = 1e-3;
    for face in explore_unique(model, shape, ShapeType::Face).unwrap() {
        let kept = face_bounds(model, &face).unwrap();
        assert_eq!(model.face_bounds(&face), Some(kept));
        let tolerance = model.tolerance_of(&face).unwrap().unwrap().get();
        let mesh =
            ogeom::mesh::triangulate_face(model, &face, Deflection::with_chord(chord).unwrap(), T)
                .unwrap();
        let reached = Aabb::of_points(&mesh.positions);
        let (low, high) = (kept.low().unwrap(), kept.high().unwrap());
        let (near_low, near_high) = (reached.low().unwrap(), reached.high().unwrap());
        let slack = chord + tolerance + 1e-6;
        for axis in 0..3 {
            let pick = |p: Point| [p.x, p.y, p.z][axis];
            assert!(
                pick(low) <= pick(near_low) + 1e-9,
                "{kept} against {reached}"
            );
            assert!(
                pick(high) >= pick(near_high) - 1e-9,
                "{kept} against {reached}"
            );
            assert!(
                pick(near_low) - pick(low) <= slack,
                "{kept} against {reached}"
            );
            assert!(
                pick(high) - pick(near_high) <= slack,
                "{kept} against {reached}"
            );
        }
    }
}

#[test]
fn each_face_keeps_a_box_that_holds_it_and_no_more() {
    let mut model = Model::new();
    let plate = drilled_plate(&mut model, 2, 10.0, 5.0);
    // A boolean's faces on planes and drums come out with their boxes.
    for face in explore_unique(&model, &plate, ShapeType::Face).unwrap() {
        assert!(model.face_bounds(&face).is_some());
    }
    let b = tight_bounds(&model, &plate, T).unwrap();
    near(b.low().unwrap(), Point::ORIGIN);
    near(b.high().unwrap(), Point::new(30.0, 30.0, 5.0));
    holds_its_faces(&model, &plate);

    let ball = make_sphere(&mut model, Frame::WORLD, 5.0, T).unwrap().shape;
    let any = explore_unique(&model, &ball, ShapeType::Face).unwrap()[0].clone();
    assert_eq!(model.face_bounds(&any), None);
    holds_its_faces(&model, &ball);
}

#[test]
fn a_turned_occurrence_is_bounded_where_it_stands() {
    let mut model = Model::new();
    let pts =
        [(4.0, 0.0), (6.0, 0.0), (6.0, 10.0), (4.0, 10.0)].map(|(x, y)| Point::new(x, y, 0.0));
    let wire = make_polygon(&mut model, &pts, true, T).unwrap().shape;
    let face = make_face(
        &mut model,
        PlaneSurface::new(Plane::new(Frame::WORLD)).into(),
        &[wire],
        T,
    )
    .unwrap()
    .shape;
    let axis = Axis {
        location: Point::ORIGIN,
        direction: Direction::Y,
    };
    let tube = make_revolution(&mut model, &face, axis, core::f64::consts::TAU, T)
        .unwrap()
        .shape;
    tight_bounds(&model, &tube, T).unwrap();
    // Turned about its own axis the tube fills the same box, which the box
    // of its turned box would overshoot by the diagonal.
    let turned = model.placed(
        &tube,
        Transform::rotation(axis, core::f64::consts::FRAC_PI_4),
    );
    let b = tight_bounds(&model, &turned, T).unwrap();
    near(b.low().unwrap(), Point::new(-6.0, 0.0, -6.0));
    near(b.high().unwrap(), Point::new(6.0, 10.0, 6.0));
}

#[test]
fn a_face_moved_by_move_faces_reports_its_new_box() {
    let mut model = Model::new();
    let block = make_box(&mut model, Frame::WORLD, (10.0, 10.0, 10.0), T)
        .unwrap()
        .shape;
    tight_bounds(&model, &block, T).unwrap();
    let top = explore_unique(&model, &block, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| face_bounds(&model, f).unwrap().low().unwrap().z > 9.0)
        .unwrap();
    let lift = Transform::translation(Vector::new(0.0, 0.0, 2.0));
    let raised = move_faces(&mut model, &block, &[top], &lift, T)
        .unwrap()
        .shape;
    let b = tight_bounds(&model, &raised, T).unwrap();
    near(b.high().unwrap(), Point::new(10.0, 10.0, 12.0));
    let tops: Vec<_> = explore_unique(&model, &raised, ShapeType::Face)
        .unwrap()
        .into_iter()
        .map(|f| face_bounds(&model, &f).unwrap())
        .filter(|b| b.low().unwrap().z > 11.0)
        .collect();
    assert_eq!(tops.len(), 1);
    near(tops[0].high().unwrap(), Point::new(10.0, 10.0, 12.0));
    let b = tight_bounds(&model, &block, T).unwrap();
    near(b.high().unwrap(), Point::new(10.0, 10.0, 10.0));
}

/// The plate of 582 faces: a box with a 24 by 24 grid of holes.
#[test]
#[ignore = "heavy"]
fn a_second_tight_bounds_of_a_drilled_plate_costs_a_tenth_of_the_first() {
    let mut model = Model::new();
    let plate = drilled_plate(&mut model, 24, 10.0, 10.0);
    assert_eq!(
        explore_unique(&model, &plate, ShapeType::Face)
            .unwrap()
            .len(),
        582
    );
    // Processor time on this thread, every parallel stage run on it.
    let time = |model: &Model| {
        let (b, took) = cpu_time(|| tight_bounds(model, &plate, T));
        near(b.unwrap().high().unwrap(), Point::new(250.0, 250.0, 10.0));
        took.as_secs_f64()
    };
    // The least of a few runs each way, taken in turns, every first one on
    // a copy whose faces have forgotten their boxes: the boolean keeps
    // them, and a face handed out for editing forgets its own.
    let mut forgotten = model.clone();
    for face in explore_unique(&model, &plate, ShapeType::Face).unwrap() {
        let _ = forgotten.node_mut(&face);
    }
    time(&model);
    let (mut first, mut second) = (f64::INFINITY, f64::INFINITY);
    for _ in 0..5 {
        first = first.min(time(&forgotten.clone()));
        second = second.min(time(&model));
    }
    assert!(
        second * 10.0 < first,
        "first {first:.6} s, second {second:.6} s of processor time"
    );
    holds_its_faces(&model, &plate);
}

/// The six sides of `curve` over `range`: the best of a dense reading,
/// then a golden-section search about it, as `[x, -x, y, -y, z, -z]`.
fn read_sides(curve: &ogeom::geom::Curve, range: (f64, f64)) -> [f64; 6] {
    use ogeom::geom::Curve3d as _;
    let at = |t: f64| curve.point_at(t, T).unwrap();
    let score = |p: Point, k: usize| [p.x, -p.x, p.y, -p.y, p.z, -p.z][k];
    let n = 100_000_u32;
    let step = (range.1 - range.0) / f64::from(n);
    core::array::from_fn(|k| {
        let (mut best, mut at_best) = (f64::NEG_INFINITY, range.0);
        for i in 0..=n {
            let t = step.mul_add(f64::from(i), range.0);
            let s = score(at(t), k);
            if s > best {
                (best, at_best) = (s, t);
            }
        }
        let (mut a, mut b) = ((at_best - step).max(range.0), (at_best + step).min(range.1));
        for _ in 0..100 {
            let (m1, m2) = ((b - a).mul_add(0.381_966, a), (b - a).mul_add(0.618_034, a));
            if score(at(m1), k) > score(at(m2), k) {
                b = m2;
            } else {
                a = m1;
            }
        }
        best.max(score(at(f64::midpoint(a, b)), k))
    })
}

/// An edge's box against its curve: no side short of the curve by more
/// than the confusion distance, nor past it by more than `over`.
fn holds_its_curve(curve: ogeom::geom::Curve, range: (f64, f64), want: [f64; 6], over: f64) {
    let mut model = Model::new();
    let edge = ogeom::algo::make_edge(&mut model, curve, range, T)
        .unwrap()
        .shape;
    let b = tight_bounds(&model, &edge, T).unwrap();
    let (lo, hi) = (b.low().unwrap(), b.high().unwrap());
    let got = [hi.x, -lo.x, hi.y, -lo.y, hi.z, -lo.z];
    for k in 0..6 {
        assert!(
            got[k] >= want[k] - T.confusion() && got[k] <= want[k] + over,
            "side {k}: {} against {}",
            got[k],
            want[k]
        );
    }
}

/// A helix of radius 10 and pitch 1, ten turns from the x axis, reaches
/// 10 either way along x and y, and 0 and 10 along z.
#[test]
fn a_helix_edge_is_as_big_as_it_is() {
    let helix: ogeom::geom::Curve = ogeom::geom::HelixCurve::new(Frame::WORLD, 10.0, 1.0, 10.0)
        .unwrap()
        .into();
    let range = ogeom::geom::Curve3d::domain(&helix);
    holds_its_curve(
        helix,
        range,
        [10.0, 10.0, 10.0, 10.0, 10.0, 0.0],
        T.confusion(),
    );
}

/// A cubic spline over 2000 spans waving along y and z: every side within
/// a micron of where a dense reading finds the curve, and none short.
#[test]
fn a_spline_edge_of_many_spans_is_as_big_as_it_is() {
    let n = 2000_u32;
    let mut knots = vec![0.0; 4];
    knots.extend((1..n).map(|i| f64::from(i) / f64::from(n)));
    knots.extend([1.0; 4]);
    let spline: ogeom::geom::Curve = ogeom::geom::BSplineCurve::new(
        ogeom::math::KnotVector::new(knots, 3).unwrap(),
        (0..n + 3)
            .map(|i| {
                let i = f64::from(i);
                Point::new(i * 0.1, (i * 0.37).sin(), (i * 0.11).cos())
            })
            .collect(),
        T,
    )
    .unwrap()
    .into();
    let want = read_sides(&spline, (0.0, 1.0));
    holds_its_curve(spline, (0.0, 1.0), want, 1e-6);
}
