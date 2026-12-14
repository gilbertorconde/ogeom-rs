//! Pipe shells that have closed forms: a flat profile edge down a straight
//! leg is a plane, a circle down a line a drum; a ring walked by reversed
//! edges sweeps as the same ring walked forward; a profile square to a
//! curved spine's start sweeps along it.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use crate::walks;

use ogeom::algo::{make_edge, make_face, make_polygon, make_wire, volume_properties};
use ogeom::core::Tolerances;
use ogeom::geom::{CircleCurve, Curve, Curve3d as _, LineCurve, PlaneSurface, SurfaceGeometry};
use ogeom::math::{Circle, Direction, Frame, Plane, Point, Transform, Vector};
use ogeom::mesh::Deflection;
use ogeom::topo::{Location, Model, NodeData, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

fn line(model: &mut Model, a: Point, b: Point) -> Shape {
    let curve = LineCurve::segment(a, b, T).unwrap();
    let range = curve.domain();
    make_edge(model, Curve::Line(curve), range, T)
        .unwrap()
        .shape
}

fn xy_face(model: &mut Model, wire: Shape) -> Shape {
    let plane = PlaneSurface::new(Plane::new(Frame::WORLD));
    make_face(model, plane.into(), &[wire], T).unwrap().shape
}

fn square(model: &mut Model, half: f64) -> Shape {
    let pts = [(-half, -half), (half, -half), (half, half), (-half, half)]
        .map(|(x, y)| Point::new(x, y, 0.0));
    let wire = make_polygon(model, &pts, true, T).unwrap().shape;
    xy_face(model, wire)
}

/// Volume, and whether it was integrated exactly.
fn measure(model: &Model, shape: &Shape) -> (f64, bool) {
    let p = volume_properties(model, shape, Deflection::default(), T).unwrap();
    (p.mass, p.deflection == 0.0)
}

fn planes_only(model: &Model, shape: &Shape) -> bool {
    explore_unique(model, shape, ShapeType::Face)
        .unwrap()
        .iter()
        .all(|f| {
            let Some(NodeData::Face(d)) = model.node(f).map(|n| n.data()) else {
                return false;
            };
            matches!(
                model.geometry().surface(d.surface),
                Some(SurfaceGeometry::Plane(_))
            )
        })
}

#[test]
fn a_square_down_an_l_is_planes_and_measures_exactly() {
    let mut model = Model::new();
    let profile = square(&mut model, 2.0);
    let spine = make_polygon(
        &mut model,
        &[
            Point::ORIGIN,
            Point::new(0.0, 0.0, 20.0),
            Point::new(20.0, 0.0, 20.0),
        ],
        false,
        T,
    )
    .unwrap()
    .shape;
    let pipe = ogeom::offset::make_pipe_shell(&mut model, &profile, &spine, false, 1e-3, T)
        .unwrap()
        .shape;
    assert!(planes_only(&model, &pipe));
    let (v, exact) = measure(&model, &pipe);
    assert!(exact, "measured from a mesh");
    assert!((v - 640.0).abs() < 640.0 * 1e-9, "{v}");
}

#[test]
fn a_ring_of_reversed_edges_sweeps_as_the_forward_ring() {
    let mut model = Model::new();
    let pts =
        [(-2.0, -2.0), (2.0, -2.0), (2.0, 2.0), (-2.0, 2.0)].map(|(x, y)| Point::new(x, y, 0.0));
    let forward = make_polygon(&mut model, &pts, true, T).unwrap().shape;
    let edges = model.ordered_children_of(&forward).unwrap();
    let reversed: Vec<Shape> = edges.iter().rev().map(Shape::reversed).collect();
    let wire = make_wire(&mut model, &reversed, T).unwrap().shape;
    let profile = xy_face(&mut model, wire);
    let e = line(&mut model, Point::ORIGIN, Point::new(0.0, 0.0, 20.0));
    let spine = make_wire(&mut model, &[e], T).unwrap().shape;
    let pipe = ogeom::offset::make_pipe_shell(&mut model, &profile, &spine, false, 1e-3, T)
        .unwrap()
        .shape;
    let (v, _) = measure(&model, &pipe);
    assert!((v - 320.0).abs() < 320.0 * 1e-9, "{v}");
}

#[test]
fn a_circle_down_a_line_is_a_drum() {
    let mut model = Model::new();
    let circle = Circle::new(Frame::WORLD, 2.0, T).unwrap();
    let e = make_edge(
        &mut model,
        CircleCurve::new(circle).into(),
        (0.0, core::f64::consts::TAU),
        T,
    )
    .unwrap()
    .shape;
    let wire = make_wire(&mut model, &[e], T).unwrap().shape;
    let profile = xy_face(&mut model, wire);
    let s = line(&mut model, Point::ORIGIN, Point::new(0.0, 0.0, 20.0));
    let spine = make_wire(&mut model, &[s], T).unwrap().shape;
    let pipe = ogeom::offset::make_pipe_shell(&mut model, &profile, &spine, false, 1e-3, T)
        .unwrap()
        .shape;
    let (v, exact) = measure(&model, &pipe);
    let want = core::f64::consts::PI * 4.0 * 20.0;
    assert!(exact, "measured from a mesh");
    assert!((v - want).abs() < want * 1e-9, "{v} against {want}");
}

#[test]
fn a_square_square_to_an_arcs_start_sweeps_along_it() {
    let quarter = core::f64::consts::FRAC_PI_2;
    // A quarter circle from the origin to (10, 0, 10), centred on
    // (10, 0, 0) in the XZ plane: its start tangent is +Z. Walked forward,
    // and as the same arc stored the other way round and used reversed.
    for backward in [false, true] {
        let mut model = Model::new();
        let profile = square(&mut model, 2.0);
        let (x, range) = if backward {
            (Direction::Z, (0.0, quarter))
        } else {
            (-Direction::X, (0.0, quarter))
        };
        let frame = Frame::new(
            Point::new(10.0, 0.0, 0.0),
            if backward {
                -Direction::Y
            } else {
                Direction::Y
            },
            x,
            T,
        )
        .unwrap();
        let circle = Circle::new(frame, 10.0, T).unwrap();
        let edge = make_edge(&mut model, CircleCurve::new(circle).into(), range, T)
            .unwrap()
            .shape;
        let edge = if backward { edge.reversed() } else { edge };
        let spine = make_wire(&mut model, &[edge], T).unwrap().shape;
        let pipe = ogeom::offset::make_pipe_shell(&mut model, &profile, &spine, false, 1e-3, T)
            .unwrap_or_else(|e| panic!("backward {backward}: {e}"))
            .shape;
        let (v, exact) = measure(&model, &pipe);
        let want = 16.0 * quarter * 10.0;
        assert!(exact, "measured from a mesh");
        assert!((v - want).abs() < want * 1e-9, "{v} against {want}");
    }
}

/// A square centred on a conical helix and square to it, walked either
/// way: valid, every edge walked once each way, caps included, and the
/// volume its area times the helix's length.
#[test]
fn a_profile_square_to_a_conical_helix_sweeps() {
    for back in [false, true] {
        let mut model = Model::new();
        let frame = Frame::WORLD;
        let taper = 5.0 * 10f64.to_radians().tan();
        let helix = ogeom::geom::HelixCurve::conical(
            frame,
            10.0,
            5.0,
            taper,
            0.0,
            2.0 * core::f64::consts::TAU,
        )
        .unwrap();
        let range = helix.domain();
        let start = helix.point_at(range.0, T).unwrap();
        let tangent = helix.d1_at(range.0, T).unwrap();
        let length = simpson(range.0, range.1, 4000, |t| {
            helix.d1_at(t, T).unwrap().magnitude()
        });
        let edge = make_edge(&mut model, helix.into(), range, T).unwrap().shape;
        let spine = make_wire(&mut model, &[edge], T).unwrap().shape;
        // A small square square to the start tangent, centred on the start.
        let normal = Direction::new(tangent, T).unwrap();
        let plane = Plane::through(start, normal);
        let (u, w) = (plane.frame().x().vector(), plane.frame().y().vector());
        let mut pts: Vec<Point> = [(-0.5, -0.5), (0.5, -0.5), (0.5, 0.5), (-0.5, 0.5)]
            .iter()
            .map(|(a, b)| start + u * *a + w * *b)
            .collect();
        if back {
            pts.reverse();
        }
        let wire = make_polygon(&mut model, &pts, true, T).unwrap().shape;
        let face = make_face(&mut model, PlaneSurface::new(plane).into(), &[wire], T)
            .unwrap()
            .shape;
        let pipe = ogeom::offset::make_pipe_shell(&mut model, &face, &spine, false, 1e-3, T)
            .unwrap()
            .shape;
        assert_eq!(walks::edges_walked_one_way(&model, &pipe), 0, "back {back}");
        let found = ogeom::algo::check(&model, &pipe, T).unwrap();
        assert!(found.is_valid(), "back {back}: {found}");
        let fine = Deflection {
            chord: 1e-3,
            ..Deflection::default()
        };
        let v = volume_properties(&model, &pipe, fine, T).unwrap().mass;
        assert!(
            (v - length).abs() < length * 1e-3,
            "back {back}: {v} against {length}"
        );
    }
}

/// Simpson's rule over `[a, b]` in `n` (even) steps.
fn simpson(a: f64, b: f64, n: usize, f: impl Fn(f64) -> f64) -> f64 {
    #[allow(clippy::cast_precision_loss)]
    let h = (b - a) / (n as f64);
    let mut sum = f(a) + f(b);
    for i in 1..n {
        #[allow(clippy::cast_precision_loss)]
        let x = a + h * (i as f64);
        sum += f(x) * if i % 2 == 1 { 4.0 } else { 2.0 };
    }
    sum * h / 3.0
}

#[test]
fn a_placed_profile_square_to_an_arc_sweeps_along_it() {
    let mut model = Model::new();
    let profile = square(&mut model, 2.0);
    let profile = ogeom::algo::transformed(&mut model, &profile, ogeom::math::Transform::IDENTITY)
        .unwrap()
        .shape;
    let frame = Frame::new(Point::new(10.0, 0.0, 0.0), Direction::Y, -Direction::X, T).unwrap();
    let circle = Circle::new(frame, 10.0, T).unwrap();
    let quarter = core::f64::consts::FRAC_PI_2;
    let edge = make_edge(
        &mut model,
        CircleCurve::new(circle).into(),
        (0.0, quarter),
        T,
    )
    .unwrap()
    .shape;
    let spine = make_wire(&mut model, &[edge], T).unwrap().shape;
    let pipe = ogeom::offset::make_pipe_shell(&mut model, &profile, &spine, false, 1e-3, T)
        .unwrap()
        .shape;
    let (v, exact) = measure(&model, &pipe);
    let want = 16.0 * quarter * 10.0;
    assert!(exact);
    assert!((v - want).abs() < want * 1e-9, "{v} against {want}");
}

#[test]
/// A square, holed or not, round a closed ellipse under either frame law:
/// centred on the spine, it sweeps its area times the ellipse's length, the
/// hole a void tunnel whichever way its ring is wound.
fn a_holed_profile_rounds_an_elliptic_ring() {
    let length = {
        let n = 20_000;
        (0..n)
            .map(|i| {
                let t = core::f64::consts::TAU * (f64::from(i) + 0.5) / f64::from(n);
                (20.0 * t.sin()).hypot(15.0 * t.cos())
            })
            .sum::<f64>()
            * core::f64::consts::TAU
            / f64::from(n)
    };
    for frenet in [false, true] {
        for holed in [false, true] {
            let mut model = Model::new();
            // An ellipse 20 by 15 in the XY plane, closed.
            let ellipse = ogeom::math::Ellipse::new(Frame::WORLD, 20.0, 15.0, T).unwrap();
            let e = make_edge(
                &mut model,
                ogeom::geom::EllipseCurve::new(ellipse).into(),
                (0.0, core::f64::consts::TAU),
                T,
            )
            .unwrap()
            .shape;
            let spine = make_wire(&mut model, &[e], T).unwrap().shape;
            // A 4 x 4 square in the XZ plane at (20, 0, 0), square to +Y.
            let pts = [(-2.0, -2.0), (2.0, -2.0), (2.0, 2.0), (-2.0, 2.0)]
                .map(|(a, b)| Point::new(20.0 + a, 0.0, b));
            let outer = make_polygon(&mut model, &pts, true, T).unwrap().shape;
            let frame =
                Frame::new(Point::new(20.0, 0.0, 0.0), Direction::Y, Direction::X, T).unwrap();
            let mut wires = vec![outer];
            if holed {
                let c = Circle::new(frame, 1.0, T).unwrap();
                let he = make_edge(
                    &mut model,
                    CircleCurve::new(c).into(),
                    (0.0, core::f64::consts::TAU),
                    T,
                )
                .unwrap()
                .shape;
                wires.push(make_wire(&mut model, &[he], T).unwrap().shape);
            }
            let face = make_face(
                &mut model,
                PlaneSurface::new(Plane::new(frame)).into(),
                &wires,
                T,
            )
            .unwrap()
            .shape;
            let r = ogeom::offset::make_pipe_shell(&mut model, &face, &spine, frenet, 1e-3, T);
            let pipe = r
                .unwrap_or_else(|e| panic!("frenet {frenet} holed {holed}: {e}"))
                .shape;
            let (v, _) = measure(&model, &pipe);
            let area = if holed {
                16.0 - core::f64::consts::PI
            } else {
                16.0
            };
            let want = area * length;
            assert!(
                (v - want).abs() < want * 2e-3,
                "frenet {frenet} holed {holed}: {v} against {want}"
            );
        }
    }
}

/// A disc piped round an L of straight legs is exact whatever the circle's
/// seam: each leg a drum run on past the corner and trimmed at the mitre,
/// so the tube measures its area times the path's length.
#[test]
fn a_disc_round_an_l_is_exact_wherever_its_seam() {
    use ogeom::math::{Transform, Vector};
    let disc = |model: &mut Model, frame: Frame| {
        let circle = Circle::new(frame, 1.0, T).unwrap();
        let e = make_edge(
            model,
            CircleCurve::new(circle).into(),
            (0.0, core::f64::consts::TAU),
            T,
        )
        .unwrap()
        .shape;
        let w = make_wire(model, &[e], T).unwrap().shape;
        make_face(model, PlaneSurface::new(Plane::new(frame)).into(), &[w], T)
            .unwrap()
            .shape
    };
    for placed in [true, false] {
        let mut model = Model::new();
        let spine = make_polygon(
            &mut model,
            &[
                Point::new(10.0, 10.0, 0.0),
                Point::new(0.0, 10.0, 0.0),
                Point::ORIGIN,
            ],
            false,
            T,
        )
        .unwrap()
        .shape;
        let profile = if placed {
            // The disc in the XZ plane, turned a quarter about Z and moved to
            // the spine's start: its seam on the far side.
            let f = disc(
                &mut model,
                Frame::new(Point::ORIGIN, -Direction::Y, Direction::X, T).unwrap(),
            );
            let turn = Transform::rotation(
                ogeom::math::Axis::new(Point::ORIGIN, Direction::Z),
                -core::f64::consts::FRAC_PI_2,
            );
            let moved = Transform::translation(Vector::new(10.0, 10.0, 0.0)) * turn;
            ogeom::algo::transformed(&mut model, &f, moved)
                .unwrap()
                .shape
        } else {
            disc(
                &mut model,
                Frame::new(Point::new(10.0, 10.0, 0.0), Direction::X, Direction::Y, T).unwrap(),
            )
        };
        let pipe = ogeom::offset::make_pipe_shell(&mut model, &profile, &spine, false, 1e-3, T)
            .unwrap_or_else(|e| panic!("placed {placed}: {e}"))
            .shape;
        let (v, exact) = measure(&model, &pipe);
        let want = 20.0 * core::f64::consts::PI;
        assert!(exact, "measured from a mesh");
        assert!(
            (v - want).abs() < want * 1e-9,
            "placed {placed}: {v} against {want}"
        );
    }
}

/// A square down a spine of three straight legs turning out of plane:
/// mitred exactly at both corners, its volume the area times the length.
#[test]
fn a_square_down_a_skew_polyline_is_mitred_exactly() {
    let mut model = Model::new();
    let profile = square(&mut model, 1.0);
    let spine = make_polygon(
        &mut model,
        &[
            Point::ORIGIN,
            Point::new(0.0, 0.0, 12.0),
            Point::new(10.0, 0.0, 12.0),
            Point::new(10.0, 8.0, 12.0),
        ],
        false,
        T,
    )
    .unwrap()
    .shape;
    let pipe = ogeom::offset::make_pipe_shell(&mut model, &profile, &spine, false, 1e-3, T)
        .unwrap()
        .shape;
    let diagnosis = ogeom::algo::check(&model, &pipe, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
    let (v, exact) = measure(&model, &pipe);
    let want = 4.0 * 30.0;
    assert!(exact, "measured from a mesh");
    assert!((v - want).abs() < want * 1e-9, "{v} against {want}");
}

/// Two quarter arcs turning opposite ways meet at a corner, a square
/// swept down them: the flat strips of the second leg start on the
/// corner's join row, which lies along the leg's own chord, and still walk
/// every edge once each way. Valid, and the volume the union of the two
/// annuli and the corner fill makes.
#[test]
fn a_square_round_a_corner_between_curved_legs_walks_each_edge_once_each_way() {
    let mut model = Model::new();
    let r = 20.0;
    let vertex = |model: &mut Model, p: Point| ogeom::algo::make_vertex(model, p).shape;
    let (va, vb, vd) = (
        vertex(&mut model, Point::new(r, 0.0, 0.0)),
        vertex(&mut model, Point::new(0.0, r, 0.0)),
        vertex(&mut model, Point::new(r, 2.0 * r, 0.0)),
    );
    let arc = |model: &mut Model, centre: Point, range: (f64, f64), from: &Shape, to: &Shape| {
        let frame = Frame::new(centre, Direction::Z, Direction::X, T).unwrap();
        let curve = CircleCurve::new(Circle::new(frame, r, T).unwrap()).into();
        ogeom::algo::make_edge_between(model, curve, range, from, to, T)
            .unwrap()
            .shape
    };
    let half_pi = core::f64::consts::FRAC_PI_2;
    let first = arc(&mut model, Point::ORIGIN, (0.0, half_pi), &va, &vb);
    // About (r, r) from b back to d: walked against its parameter, turning
    // the other way.
    let second = arc(
        &mut model,
        Point::new(r, r, 0.0),
        (half_pi, core::f64::consts::PI),
        &vd,
        &vb,
    );
    let spine = make_wire(&mut model, &[first, second.reversed()], T)
        .unwrap()
        .shape;
    // A 4 x 4 square square to the spine's start, centred on it.
    let w = 2.0;
    let pts = [(-w, -w), (w, -w), (w, w), (-w, w)].map(|(a, b)| Point::new(r + a, 0.0, b));
    let wire = make_polygon(&mut model, &pts, true, T).unwrap().shape;
    let plane =
        Plane::new(Frame::new(Point::new(r, 0.0, 0.0), Direction::Y, Direction::X, T).unwrap());
    let profile = make_face(&mut model, PlaneSurface::new(plane).into(), &[wire], T)
        .unwrap()
        .shape;
    let pipe = ogeom::offset::make_pipe_shell(&mut model, &profile, &spine, false, 1e-3, T)
        .unwrap()
        .shape;
    assert_eq!(walks::edges_walked_one_way(&model, &pipe), 0);
    let found = ogeom::algo::check(&model, &pipe, T).unwrap();
    assert!(found.is_valid(), "{found}");
    // The plane slice's width at height y: the first annulus's span
    // (x >= 0), the second's (x <= r), and the corner fill, merged.
    let width = |y: f64| -> f64 {
        let (ro, ri) = (r + w, r - w);
        let mut spans: Vec<(f64, f64)> = Vec::new();
        if (0.0..=ro).contains(&y) {
            spans.push(((ri * ri - y * y).max(0.0).sqrt(), (ro * ro - y * y).sqrt()));
        }
        let e = y - r;
        if (0.0..=ro).contains(&e) {
            spans.push((
                r - (ro * ro - e * e).sqrt(),
                r - (ri * ri - e * e).max(0.0).sqrt(),
            ));
        }
        if (r - w..=r).contains(&y) {
            spans.push((-w, 0.0));
        }
        spans.sort_by(|p, q| p.0.total_cmp(&q.0));
        let (mut total, mut reach) = (0.0, f64::NEG_INFINITY);
        for (lo, hi) in spans {
            let lo = lo.max(reach);
            if hi > lo {
                total += hi - lo;
                reach = hi;
            }
        }
        total
    };
    let want = simpson(0.0, 2.0 * r + w, 40000, width) * 2.0 * w;
    let fine = Deflection {
        chord: 1e-3,
        ..Deflection::default()
    };
    let v = volume_properties(&model, &pipe, fine, T).unwrap().mass;
    assert!((v - want).abs() < want * 5e-3, "{v} against {want}");
}

/// Whether every face of `shape` stands on a plane or a drum.
fn planes_and_drums_only(model: &Model, shape: &Shape) -> bool {
    explore_unique(model, shape, ShapeType::Face)
        .unwrap()
        .iter()
        .all(|f| {
            let NodeData::Face(data) = model.node(f).unwrap().data() else {
                return false;
            };
            matches!(
                model.geometry().surface(data.surface),
                Some(SurfaceGeometry::Plane(_) | SurfaceGeometry::Cylinder(_))
            )
        })
}

/// Closed paths of straight legs, flat and skew: a rectangle, an
/// equilateral triangle and a ring of six legs climbing round a cube,
/// round each of which the least turns at the corners compose to no turn;
/// and a skew pentagon round which they leave a turn of about 8 degrees
/// about the first leg.
fn closed_polylines() -> [(&'static str, Vec<Point>); 4] {
    let h = 20.0 * 3.0_f64.sqrt() / 2.0;
    [
        (
            "rectangle",
            vec![
                Point::ORIGIN,
                Point::new(20.0, 0.0, 0.0),
                Point::new(20.0, 10.0, 0.0),
                Point::new(0.0, 10.0, 0.0),
            ],
        ),
        (
            "triangle",
            vec![
                Point::ORIGIN,
                Point::new(20.0, 0.0, 0.0),
                Point::new(10.0, h, 0.0),
            ],
        ),
        (
            "skew ring",
            vec![
                Point::ORIGIN,
                Point::new(10.0, 0.0, 0.0),
                Point::new(10.0, 10.0, 0.0),
                Point::new(10.0, 10.0, 10.0),
                Point::new(0.0, 10.0, 10.0),
                Point::new(0.0, 0.0, 10.0),
            ],
        ),
        (
            "skew pentagon",
            vec![
                Point::ORIGIN,
                Point::new(12.0, 0.0, 0.0),
                Point::new(12.0, 10.0, 0.0),
                Point::new(0.0, 10.0, 7.0),
                Point::new(-3.0, 4.0, 9.0),
            ],
        ),
    ]
}

fn ring_length(points: &[Point]) -> f64 {
    (0..points.len())
        .map(|i| points[i].distance(points[(i + 1) % points.len()]))
        .sum()
}

/// The pipe shell of `profile` round the closed polyline `points`, checked
/// valid and walked once each way.
fn ring_pipe(model: &mut Model, name: &str, points: &[Point], profile: &Shape) -> Shape {
    let spine = make_polygon(model, points, true, T).unwrap().shape;
    let pipe = ogeom::offset::make_pipe_shell(model, profile, &spine, false, 1e-3, T)
        .unwrap_or_else(|e| panic!("{name}: {e}"))
        .shape;
    let diagnosis = ogeom::algo::check(model, &pipe, T).unwrap();
    assert!(diagnosis.is_valid(), "{name}: {:?}", diagnosis.problems);
    assert_eq!(walks::edges_walked_one_way(model, &pipe), 0, "{name}");
    pipe
}

/// The frame square to the first leg of `points` at its start.
fn start_frame(points: &[Point]) -> Frame {
    Frame::about(points[0], Direction::new(points[1] - points[0], T).unwrap())
}

/// An annulus of radii one and a half on `frame`.
fn annulus(model: &mut Model, frame: Frame) -> Shape {
    let ring = |model: &mut Model, radius: f64| {
        let circle = CircleCurve::new(Circle::new(frame, radius, T).unwrap());
        let edge = make_edge(model, circle.into(), (0.0, core::f64::consts::TAU), T)
            .unwrap()
            .shape;
        make_wire(model, &[edge], T).unwrap().shape
    };
    let (outer, inner) = (ring(model, 1.0), ring(model, 0.5));
    let plane = PlaneSurface::new(Plane::new(frame));
    make_face(model, plane.into(), &[outer, inner.reversed()], T)
        .unwrap()
        .shape
}

/// `shape` placed by a translation through `by`.
fn placed(model: &mut Model, shape: &Shape, by: Vector) -> Shape {
    let datum = model.add_datum(Transform::translation(by));
    shape.located(Location::of(datum))
}

/// A tube of radius one round a closed path of straight legs: every
/// corner mitred, the one where the path closes too, so each leg's wall
/// is a drum and the volume is pi r^2 times the path's length exactly.
/// A disc comes back onto itself however the corners turn it, so this
/// holds round the pentagon too.
#[test]
fn a_pipe_round_a_closed_polyline_is_mitred_exactly() {
    for (name, points) in closed_polylines() {
        let mut model = Model::new();
        let spine = make_polygon(&mut model, &points, true, T).unwrap().shape;
        let pipe = ogeom::offset::make_pipe(&mut model, &spine, 1.0, T)
            .unwrap_or_else(|e| panic!("{name}: {e}"))
            .shape;
        let diagnosis = ogeom::algo::check(&model, &pipe, T).unwrap();
        assert!(diagnosis.is_valid(), "{name}: {:?}", diagnosis.problems);
        assert_eq!(walks::edges_walked_one_way(&model, &pipe), 0, "{name}");
        assert!(
            planes_and_drums_only(&model, &pipe),
            "{name}: a fitted wall"
        );
        let (v, exact) = measure(&model, &pipe);
        let want = core::f64::consts::PI * ring_length(&points);
        assert!(exact, "{name}: measured from a mesh");
        assert!((v - want).abs() < want * 1e-9, "{name}: {v} against {want}");
    }
}

/// A ring section, radii one and a half, round the same closed paths as a
/// pipe shell, built where it stands and built elsewhere and placed onto
/// the spine's start: mitred exactly at every corner, to pi (1 - 1/4)
/// times the length.
#[test]
fn an_annulus_round_a_closed_polyline_is_mitred_exactly() {
    for (name, points) in closed_polylines() {
        for moved in [false, true] {
            let mut model = Model::new();
            let frame = start_frame(&points);
            let profile = if moved {
                let off = Vector::new(3.0, -2.0, 5.0);
                let built = annulus(&mut model, Frame::about(points[0] + off, frame.z()));
                placed(&mut model, &built, -off)
            } else {
                annulus(&mut model, frame)
            };
            let name = format!("{name}, placed {moved}");
            let pipe = ring_pipe(&mut model, &name, &points, &profile);
            assert!(
                planes_and_drums_only(&model, &pipe),
                "{name}: a fitted wall"
            );
            let (v, exact) = measure(&model, &pipe);
            let want = core::f64::consts::PI * 0.75 * ring_length(&points);
            assert!(exact, "{name}: measured from a mesh");
            assert!((v - want).abs() < want * 1e-9, "{name}: {v} against {want}");
        }
    }
}

/// A square section round the closed paths whose corners turn it by
/// nothing in total is mitred exactly: planes only, its area times the
/// length. Round the pentagon it would come back turned, so it is not
/// mitred shut there: the general sweep spreads the turn along the ring
/// and its walls are fitted, not planes.
#[test]
fn a_square_round_a_closed_polyline_is_mitred_only_where_it_comes_home() {
    for (name, points) in closed_polylines() {
        let mut model = Model::new();
        let frame = start_frame(&points);
        let corners = [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)]
            .map(|(x, y)| points[0] + frame.x().vector() * x + frame.y().vector() * y);
        let wire = make_polygon(&mut model, &corners, true, T).unwrap().shape;
        let plane = PlaneSurface::new(Plane::new(frame));
        let profile = make_face(&mut model, plane.into(), &[wire], T)
            .unwrap()
            .shape;
        let pipe = ring_pipe(&mut model, name, &points, &profile);
        if name == "skew pentagon" {
            assert!(!planes_only(&model, &pipe), "{name}: mitred shut turned");
            continue;
        }
        assert!(planes_only(&model, &pipe), "{name}: a fitted wall");
        let (v, exact) = measure(&model, &pipe);
        let want = 4.0 * ring_length(&points);
        assert!(exact, "{name}: measured from a mesh");
        assert!((v - want).abs() < want * 1e-9, "{name}: {v} against {want}");
    }
}

/// An annulus whose stored circles stand on the pentagon's start but which
/// is placed off it, along its own plane: where it stands it is off
/// centre, so a turn about the spine moves it and it is not mitred shut.
#[test]
fn an_annulus_placed_off_the_spine_is_not_mitred_shut() {
    let (name, points) = closed_polylines()[3].clone();
    let mut model = Model::new();
    let frame = start_frame(&points);
    let built = annulus(&mut model, frame);
    let profile = placed(&mut model, &built, frame.x().vector() * 0.2);
    let pipe = ring_pipe(&mut model, name, &points, &profile);
    assert!(
        !planes_and_drums_only(&model, &pipe),
        "{name}: mitred shut off centre"
    );
}

/// A ring drawn from the middle of a leg: the corner where it closes is
/// straight on, and the leg it splits joins on the section there.
#[test]
fn a_pipe_round_a_ring_started_mid_leg_is_exact() {
    let mut model = Model::new();
    let points = [
        Point::new(10.0, 0.0, 0.0),
        Point::new(20.0, 0.0, 0.0),
        Point::new(20.0, 10.0, 0.0),
        Point::new(0.0, 10.0, 0.0),
        Point::ORIGIN,
    ];
    let spine = make_polygon(&mut model, &points, true, T).unwrap().shape;
    let pipe = ogeom::offset::make_pipe(&mut model, &spine, 1.0, T)
        .unwrap()
        .shape;
    let diagnosis = ogeom::algo::check(&model, &pipe, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
    assert_eq!(walks::edges_walked_one_way(&model, &pipe), 0);
    assert!(planes_and_drums_only(&model, &pipe), "a fitted wall");
    let (v, exact) = measure(&model, &pipe);
    let want = core::f64::consts::PI * 60.0;
    assert!(exact, "measured from a mesh");
    assert!((v - want).abs() < want * 1e-9, "{v} against {want}");
}

/// A triangle drawn from its sharpest corner, which turns past the
/// doubling-back limit (cosine -0.8) where the ring closes: refused by
/// name, as the same corner is inside an open path.
#[test]
fn a_ring_doubling_back_where_it_closes_is_refused_by_name() {
    let mut model = Model::new();
    let points = [
        Point::new(20.0, 0.0, 0.0),
        Point::new(0.0, 15.0, 0.0),
        Point::ORIGIN,
    ];
    let spine = make_polygon(&mut model, &points, true, T).unwrap().shape;
    let err = ogeom::offset::make_pipe(&mut model, &spine, 1.0, T).unwrap_err();
    assert!(err.to_string().contains("not swept exactly"), "{err}");
}
