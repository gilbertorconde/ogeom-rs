use std::f64::consts::{FRAC_1_SQRT_2, PI, TAU};

use ogeom_geom::{BSplineCurve, CircleCurve, Curve, EllipseCurve, LineCurve};
use ogeom_math::{Circle, Direction, Ellipse, KnotVector, Vector, Weighted};
use ogeom_mesh::Deflection;

use super::*;
use crate::build::{make_edge, make_edge_between, make_polygon, make_vertex, make_wire};

fn tol() -> Tolerances {
    Tolerances::default()
}

fn p(x: f64, y: f64) -> Point {
    Point::new(x, y, 0.0)
}

/// A full circle in the `xy` plane, counterclockwise about `+z` when `ccw`.
fn circle_wire(m: &mut Model, centre: Point, r: f64, ccw: bool) -> Shape {
    let z = if ccw { Direction::Z } else { -Direction::Z };
    let circle = Circle::new(Frame::about(centre, z), r, tol()).unwrap();
    let edge = make_edge(m, CircleCurve::new(circle).into(), (0.0, TAU), tol())
        .unwrap()
        .shape;
    make_wire(m, &[edge], tol()).unwrap().shape
}

/// A closed polygon through `points` in order.
fn polygon(m: &mut Model, points: &[Point]) -> Shape {
    make_polygon(m, points, true, tol()).unwrap().shape
}

/// An axis-aligned square of side `side` about `centre`.
fn square_wire(m: &mut Model, centre: Point, side: f64, ccw: bool) -> Shape {
    let h = side / 2.0;
    let mut corners = vec![
        Point::new(centre.x - h, centre.y - h, centre.z),
        Point::new(centre.x + h, centre.y - h, centre.z),
        Point::new(centre.x + h, centre.y + h, centre.z),
        Point::new(centre.x - h, centre.y + h, centre.z),
    ];
    if !ccw {
        corners.reverse();
    }
    polygon(m, &corners)
}

/// A wire through the given curves in turn, each over its range, each
/// ending where the next starts and the last where the first starts.
fn chained(m: &mut Model, pieces: Vec<(Curve, (f64, f64))>) -> Shape {
    let starts: Vec<Shape> = pieces
        .iter()
        .map(|(c, r)| make_vertex(m, c.point_at(r.0, tol()).unwrap()).shape)
        .collect();
    let n = pieces.len();
    let edges: Vec<Shape> = pieces
        .into_iter()
        .enumerate()
        .map(|(k, (c, r))| {
            make_edge_between(m, c, r, &starts[k], &starts[(k + 1) % n], tol())
                .unwrap()
                .shape
        })
        .collect();
    make_wire(m, &edges, tol()).unwrap().shape
}

fn segment(a: Point, b: Point) -> (Curve, (f64, f64)) {
    (
        LineCurve::segment(a, b, tol()).unwrap().into(),
        (0.0, a.distance(b)),
    )
}

fn area(m: &Model, face: &Shape) -> f64 {
    crate::surface_properties(m, face, Deflection::default(), tol())
        .unwrap()
        .mass
}

/// Every face valid, facing `normal`, its outer wire counterclockwise
/// about it and its holes clockwise; returns the faces' areas.
fn checked(m: &Model, built: &PlanarFaces, normal: Vector) -> Vec<f64> {
    assert_eq!(built.faces.len(), built.wire_of.len());
    built
        .faces
        .iter()
        .map(|face| {
            let diagnosis = crate::check(m, face, tol()).unwrap();
            assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
            let (_, n) = crate::face_normal(m, face, tol()).unwrap();
            assert!(
                (n.normalized(tol()).unwrap() - normal).magnitude() < 1e-12,
                "face normal {n:?} against {normal:?}"
            );
            for (k, wire) in m.ordered_children_of(face).unwrap().iter().enumerate() {
                let turn = crate::build::wire_turn(m, wire, normal, tol()).unwrap();
                assert_eq!(turn > 0.0, k == 0, "wire {k} turns {turn}");
            }
            area(m, face)
        })
        .collect()
}

fn close(measured: f64, expected: f64) {
    let bound = 1e-9 * expected.abs().max(1.0);
    assert!(
        (measured - expected).abs() <= bound,
        "measured {measured}, expected {expected} (off {:.3e}, bound {bound:.1e})",
        (measured - expected).abs()
    );
}

fn refusal(result: OgeomResult<PlanarFaces>) -> String {
    match result {
        Ok(built) => panic!("expected a refusal, got {:?}", built.wire_of),
        Err(e) => e.to_string(),
    }
}

#[test]
fn an_annulus_with_a_square_hole_and_an_island_disc() {
    let mut m = Model::new();
    let outer = circle_wire(&mut m, p(0.0, 0.0), 20.0, true);
    let hole = square_wire(&mut m, p(0.0, 0.0), 10.0, true);
    let island = circle_wire(&mut m, p(0.0, 0.0), 3.0, true);
    let built = faces_from_planar_wires(&mut m, Plane::XY, &[outer, hole, island], tol()).unwrap();
    assert_eq!(built.wire_of, vec![vec![0, 1], vec![2]]);
    let areas = checked(&m, &built, Vector::Z);
    close(areas[0], PI * 400.0 - 100.0);
    close(areas[1], PI * 9.0);
}

#[test]
fn wires_given_clockwise_and_shuffled_bound_the_same_faces() {
    // Each draw: a permutation and which wires run clockwise.
    let mut seed: u64 = 0x2545_f491_4f6c_dd1d;
    let mut next = || {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        seed
    };
    for _ in 0..8 {
        let mut order = [0_usize, 1, 2, 3];
        for k in (1..order.len()).rev() {
            order.swap(
                k,
                usize::try_from(next() % (u64::try_from(k).unwrap() + 1)).unwrap(),
            );
        }
        let flips = next();
        let mut m = Model::new();
        let wires: Vec<Shape> = order
            .iter()
            .enumerate()
            .map(|(slot, &which)| {
                let ccw = flips >> slot & 1 == 0;
                match which {
                    0 => square_wire(&mut m, p(0.0, 0.0), 40.0, ccw),
                    1 => circle_wire(&mut m, p(0.0, 0.0), 15.0, ccw),
                    2 => square_wire(&mut m, p(0.0, 0.0), 10.0, ccw),
                    _ => circle_wire(&mut m, p(50.0, 0.0), 4.0, ccw),
                }
            })
            .collect();
        let built = faces_from_planar_wires(&mut m, Plane::XY, &wires, tol()).unwrap();
        let slot = |which: usize| order.iter().position(|&w| w == which).unwrap();
        let mut expected = vec![vec![slot(0), slot(1)], vec![slot(2)], vec![slot(3)]];
        expected.sort();
        assert_eq!(built.wire_of, expected, "order {order:?}");
        let areas = checked(&m, &built, Vector::Z);
        for (bounding, measured) in built.wire_of.iter().zip(areas) {
            let want = match order[bounding[0]] {
                0 => 1600.0 - PI * 225.0,
                2 => 100.0,
                _ => PI * 16.0,
            };
            close(measured, want);
        }
    }
}

#[test]
fn a_square_with_a_square_hole() {
    let mut m = Model::new();
    let hole = square_wire(&mut m, p(1.0, 2.0), 4.0, true);
    let outer = square_wire(&mut m, p(0.0, 0.0), 10.0, false);
    let built = faces_from_planar_wires(&mut m, Plane::XY, &[hole, outer], tol()).unwrap();
    assert_eq!(built.wire_of, vec![vec![1, 0]]);
    close(checked(&m, &built, Vector::Z)[0], 84.0);
}

#[test]
fn islands_alternate_with_holes_down_a_nest() {
    let mut m = Model::new();
    let radii = [10.0, 8.0, 6.0, 4.0, 2.0];
    let wires: Vec<Shape> = radii
        .iter()
        .rev()
        .map(|&r| circle_wire(&mut m, p(0.0, 0.0), r, r > 5.0))
        .collect();
    let built = faces_from_planar_wires(&mut m, Plane::XY, &wires, tol()).unwrap();
    // Given innermost first: 2, 4, 6, 8, 10.
    assert_eq!(built.wire_of, vec![vec![0], vec![2, 1], vec![4, 3]]);
    let areas = checked(&m, &built, Vector::Z);
    close(areas[0], PI * 4.0);
    close(areas[1], PI * (36.0 - 16.0));
    close(areas[2], PI * (100.0 - 64.0));
}

#[test]
fn a_ring_of_circles_is_classified_in_one_sweep() {
    const N: u32 = 200;
    let mut m = Model::new();
    let mut wires = vec![circle_wire(&mut m, p(0.0, 0.0), 120.0, true)];
    for k in 0..N {
        let a = TAU * f64::from(k) / f64::from(N);
        wires.push(circle_wire(
            &mut m,
            p(100.0 * a.cos(), 100.0 * a.sin()),
            1.0,
            k % 2 == 0,
        ));
    }
    let (built, tests) = arranged(&mut m, Plane::XY, &wires, tol()).unwrap();
    let all: Vec<usize> = (0..=N).map(|k| k as usize).collect();
    assert_eq!(built.wire_of, vec![all]);
    close(
        checked(&m, &built, Vector::Z)[0],
        PI * (120.0 * 120.0 - f64::from(N)),
    );
    // One point per small circle against the big one; neighbours 3.14
    // apart never share a box.
    assert!(tests <= N as usize, "{tests} points classified");

    // The same ring with no circle around it: a face per circle.
    let mut m = Model::new();
    let ring: Vec<Shape> = (0..N)
        .map(|k| {
            let a = TAU * f64::from(k) / f64::from(N);
            circle_wire(&mut m, p(100.0 * a.cos(), 100.0 * a.sin()), 1.0, true)
        })
        .collect();
    let (built, tests) = arranged(&mut m, Plane::XY, &ring, tol()).unwrap();
    assert_eq!(built.faces.len(), N as usize);
    assert_eq!(tests, 0);
}

#[test]
fn arcs_ellipses_and_b_splines_bound_exact_areas() {
    let mut m = Model::new();
    // A slot: two half circles of radius 2 joined by segments 6 long.
    let half = |centre: Point, from: f64| -> (Curve, (f64, f64)) {
        let frame =
            Frame::from_axes(centre, Direction::X, Direction::Y, Direction::Z, tol()).unwrap();
        let circle = Circle::new(frame, 2.0, tol()).unwrap();
        (CircleCurve::new(circle).into(), (from, from + PI))
    };
    let slot = chained(
        &mut m,
        vec![
            segment(p(0.0, -2.0), p(6.0, -2.0)),
            half(p(6.0, 0.0), -PI / 2.0),
            segment(p(6.0, 2.0), p(0.0, 2.0)),
            half(p(0.0, 0.0), PI / 2.0),
        ],
    );
    // A parabolic cap y = h(1 - x^2) on [-1, 1] as a quadratic Bezier,
    // closed by its chord: 4h/3.
    let h = 1.5;
    let (dx, dy) = (20.0, 0.0);
    let cap_curve: Curve = BSplineCurve::new(
        KnotVector::new(vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0], 2).unwrap(),
        vec![p(dx - 1.0, dy), p(dx, dy + 2.0 * h), p(dx + 1.0, dy)],
        tol(),
    )
    .unwrap()
    .into();
    let cap = chained(
        &mut m,
        vec![
            (cap_curve, (0.0, 1.0)),
            segment(p(dx + 1.0, dy), p(dx - 1.0, dy)),
        ],
    );
    // A quarter disc of radius 3 whose arc is a rational quadratic: 9 pi/4.
    let r = 3.0;
    let o = p(30.0, 0.0);
    let arc: Curve = BSplineCurve::rational(
        KnotVector::new(vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0], 2).unwrap(),
        vec![
            Weighted::new(p(o.x + r, o.y), 1.0, tol()).unwrap(),
            Weighted::new(p(o.x + r, o.y + r), FRAC_1_SQRT_2, tol()).unwrap(),
            Weighted::new(p(o.x, o.y + r), 1.0, tol()).unwrap(),
        ],
    )
    .unwrap()
    .into();
    let quarter = chained(
        &mut m,
        vec![
            (arc, (0.0, 1.0)),
            segment(p(o.x, o.y + r), o),
            segment(o, p(o.x + r, o.y)),
        ],
    );
    // An ellipse 5 by 4 around the quarter disc, clockwise: a hole.
    let clockwise = Frame::from_axes(
        p(31.0, 1.0),
        Direction::X,
        -Direction::Y,
        -Direction::Z,
        tol(),
    )
    .unwrap();
    let ellipse = Ellipse::new(clockwise, 5.0, 4.0, tol()).unwrap();
    let ring_edge = make_edge(&mut m, EllipseCurve::new(ellipse).into(), (0.0, TAU), tol())
        .unwrap()
        .shape;
    let around = make_wire(&mut m, &[ring_edge], tol()).unwrap().shape;
    // A square round the cap.
    let frame = square_wire(&mut m, p(dx, dy + 0.5), 4.0, true);

    let built = faces_from_planar_wires(
        &mut m,
        Plane::XY,
        &[slot, cap, quarter, around, frame],
        tol(),
    )
    .unwrap();
    // The quarter disc is a hole in the ellipse, the cap one in the square.
    assert_eq!(built.wire_of, vec![vec![0], vec![3, 2], vec![4, 1]]);
    let areas = checked(&m, &built, Vector::Z);
    close(areas[0], 4.0 * 6.0 + PI * 4.0);
    close(areas[1], PI * 20.0 - PI * r * r / 4.0);
    close(areas[2], 16.0 - 4.0 * h / 3.0);
}

#[test]
fn wires_of_different_faces_may_touch() {
    let mut m = Model::new();
    // Two squares meeting at one corner.
    let a = square_wire(&mut m, p(0.0, 0.0), 2.0, true);
    let b = square_wire(&mut m, p(2.0, 2.0), 2.0, false);
    // An annulus, and an island in its hole tangent to the hole at (30, 0).
    let outer = circle_wire(&mut m, p(20.0, 0.0), 15.0, true);
    let hole = circle_wire(&mut m, p(20.0, 0.0), 10.0, true);
    let island = circle_wire(&mut m, p(25.0, 0.0), 5.0, false);
    // A disc outside the annulus, tangent to it at (35, 0).
    let beside = circle_wire(&mut m, p(38.0, 0.0), 3.0, false);
    let built = faces_from_planar_wires(
        &mut m,
        Plane::XY,
        &[a, b, outer, hole, island, beside],
        tol(),
    )
    .unwrap();
    assert_eq!(
        built.wire_of,
        vec![vec![0], vec![1], vec![2, 3], vec![4], vec![5]]
    );
    let areas = checked(&m, &built, Vector::Z);
    close(areas[0], 4.0);
    close(areas[1], 4.0);
    close(areas[2], PI * 125.0);
    close(areas[3], PI * 25.0);
    close(areas[4], PI * 9.0);
}

#[test]
fn wires_of_one_face_touching_are_refused_by_name() {
    // A hole tangent to its outer boundary.
    let mut m = Model::new();
    let lone = square_wire(&mut m, p(-40.0, 0.0), 1.0, true);
    let outer = circle_wire(&mut m, p(0.0, 0.0), 10.0, true);
    let hole = circle_wire(&mut m, p(5.0, 0.0), 5.0, true);
    let message = refusal(faces_from_planar_wires(
        &mut m,
        Plane::XY,
        &[lone, outer, hole],
        tol(),
    ));
    assert!(message.contains("wires 1 and 2 touch"), "{message}");

    // A diamond whose corners sit on its square's sides.
    let mut m = Model::new();
    let square = square_wire(&mut m, p(0.0, 0.0), 2.0, true);
    let diamond = polygon(
        &mut m,
        &[p(1.0, 0.0), p(0.0, 1.0), p(-1.0, 0.0), p(0.0, -1.0)],
    );
    let message = refusal(faces_from_planar_wires(
        &mut m,
        Plane::XY,
        &[diamond, square],
        tol(),
    ));
    assert!(message.contains("wires 0 and 1 touch"), "{message}");

    // Two holes of one face touching each other.
    let mut m = Model::new();
    let outer = square_wire(&mut m, p(0.0, 0.0), 20.0, true);
    let left = circle_wire(&mut m, p(-2.0, 0.0), 2.0, true);
    let right = circle_wire(&mut m, p(2.0, 0.0), 2.0, true);
    let message = refusal(faces_from_planar_wires(
        &mut m,
        Plane::XY,
        &[outer, left, right],
        tol(),
    ));
    assert!(message.contains("wires 1 and 2 touch"), "{message}");
}

#[test]
fn crossing_wires_are_refused_by_name() {
    let mut m = Model::new();
    let lone = circle_wire(&mut m, p(-40.0, 0.0), 1.0, true);
    let a = circle_wire(&mut m, p(0.0, 0.0), 5.0, true);
    let b = square_wire(&mut m, p(6.0, 0.0), 6.0, true);
    let message = refusal(faces_from_planar_wires(
        &mut m,
        Plane::XY,
        &[lone, a, b],
        tol(),
    ));
    assert!(message.contains("wires 1 and 2 cross"), "{message}");

    // A circle round a square's corner.
    let mut m = Model::new();
    let s = square_wire(&mut m, p(0.0, 0.0), 2.0, true);
    let c = circle_wire(&mut m, p(1.0, 1.0), 1.0, true);
    let message = refusal(faces_from_planar_wires(&mut m, Plane::XY, &[s, c], tol()));
    assert!(message.contains("wires 0 and 1 cross"), "{message}");
}

#[test]
fn wires_sharing_a_stretch_are_refused_by_name() {
    let mut m = Model::new();
    let a = square_wire(&mut m, p(0.0, 0.0), 2.0, true);
    let b = square_wire(&mut m, p(2.0, 0.0), 2.0, true);
    let message = refusal(faces_from_planar_wires(&mut m, Plane::XY, &[a, b], tol()));
    assert!(
        message.contains("wires 0 and 1 run along each other"),
        "{message}"
    );

    let mut m = Model::new();
    let a = circle_wire(&mut m, p(0.0, 0.0), 2.0, true);
    let b = circle_wire(&mut m, p(0.0, 0.0), 2.0, false);
    let message = refusal(faces_from_planar_wires(&mut m, Plane::XY, &[a, b], tol()));
    assert!(
        message.contains("wires 0 and 1 run along each other"),
        "{message}"
    );
}

#[test]
fn open_crossed_and_off_plane_wires_are_refused_by_name() {
    let mut m = Model::new();
    let fine = square_wire(&mut m, p(0.0, 0.0), 2.0, true);
    let open = make_polygon(
        &mut m,
        &[p(5.0, 0.0), p(6.0, 0.0), p(6.0, 1.0)],
        false,
        tol(),
    )
    .unwrap()
    .shape;
    let message = refusal(faces_from_planar_wires(
        &mut m,
        Plane::XY,
        &[fine.clone(), open],
        tol(),
    ));
    assert!(message.contains("wire 1 is open"), "{message}");

    let bow_tie = polygon(
        &mut m,
        &[p(5.0, 0.0), p(7.0, 2.0), p(7.0, 0.0), p(5.0, 2.0)],
    );
    let message = refusal(faces_from_planar_wires(
        &mut m,
        Plane::XY,
        &[fine.clone(), bow_tie],
        tol(),
    ));
    assert!(message.contains("wire 1 crosses itself"), "{message}");

    let lifted = circle_wire(&mut m, Point::new(5.0, 0.0, 1.0), 1.0, true);
    let message = refusal(faces_from_planar_wires(
        &mut m,
        Plane::XY,
        &[fine.clone(), lifted],
        tol(),
    ));
    assert!(
        message.contains("wire 1 does not lie in the plane"),
        "{message}"
    );

    let tilted = polygon(
        &mut m,
        &[
            Point::new(5.0, 0.0, 0.0),
            Point::new(6.0, 0.0, 0.0),
            Point::new(6.0, 1.0, 0.1),
        ],
    );
    let message = refusal(faces_from_planar_wires(
        &mut m,
        Plane::XY,
        &[fine, tilted],
        tol(),
    ));
    assert!(
        message.contains("wire 1 does not lie in the plane"),
        "{message}"
    );
}

fn left_handed(plane: Plane) -> Plane {
    let f = plane.frame();
    Plane::new(Frame::from_axes(f.origin(), f.x(), -f.y(), f.z(), tol()).unwrap())
}

#[test]
fn faces_face_the_plane_s_normal_however_it_points() {
    let normal = Vector::new(1.0, -2.0, 0.5).normalized(tol()).unwrap();
    let origin = Point::new(3.0, -1.0, 7.0);
    for plane in [
        Plane::through(origin, Direction::new(normal, tol()).unwrap()),
        Plane::through(origin, Direction::new(-normal, tol()).unwrap()),
        left_handed(Plane::through(
            origin,
            Direction::new(normal, tol()).unwrap(),
        )),
    ] {
        let frame = plane.frame();
        let at = |x: f64, y: f64| frame.origin() + frame.x().vector() * x + frame.y().vector() * y;
        let mut m = Model::new();
        let outer = polygon(
            &mut m,
            &[at(0.0, 0.0), at(6.0, 0.0), at(6.0, 4.0), at(0.0, 4.0)],
        );
        let hole = polygon(
            &mut m,
            &[at(1.0, 1.0), at(2.0, 1.0), at(2.0, 3.0), at(1.0, 3.0)],
        );
        let built = faces_from_planar_wires(&mut m, plane, &[outer, hole], tol()).unwrap();
        assert_eq!(built.wire_of, vec![vec![0, 1]]);
        close(checked(&m, &built, frame.z().vector())[0], 22.0);
    }
}

#[test]
fn no_wires_make_no_faces() {
    let mut m = Model::new();
    let built = faces_from_planar_wires(&mut m, Plane::XY, &[], tol()).unwrap();
    assert!(built.faces.is_empty() && built.wire_of.is_empty());
}

/// A box `c` wide whose top side is the arc through `(0, 0)`, `(c/2, s
/// c/2)` and `(c, 0)`, its other sides lines down to `y = -c/2`, the arc
/// built by `make_edge_between` over its circle's own range from `(0, 0)`.
/// `None` where `make_edge_between` refuses the arc.
fn arc_topped_box(m: &mut Model, c: f64, s: f64) -> Option<Shape> {
    let t = tol();
    let h = s * c / 2.0;
    let radius = (h * h + c * c / 4.0) / (2.0 * h);
    let centre = p(c / 2.0, h - radius);
    // Clockwise about +z from (0, 0) over the top to (c, 0).
    let x = Direction::new(p(0.0, 0.0) - centre, t).ok()?;
    let frame = Frame::new(centre, -Direction::Z, x, t).ok()?;
    let circle = Circle::new(frame, radius, t).ok()?;
    let span = 2.0 * (c / (2.0 * radius)).asin();
    let corners = [p(0.0, 0.0), p(c, 0.0), p(c, -c / 2.0), p(0.0, -c / 2.0)];
    let v: Vec<Shape> = corners.iter().map(|q| make_vertex(m, *q).shape).collect();
    let arc = make_edge_between(
        m,
        CircleCurve::new(circle).into(),
        (0.0, span),
        &v[0],
        &v[1],
        t,
    )
    .ok()?
    .shape;
    let mut edges = vec![arc];
    for k in 1..4 {
        let (curve, range) = segment(corners[k], corners[(k + 1) % 4]);
        edges.push(
            make_edge_between(m, curve, range, &v[k], &v[(k + 1) % 4], t)
                .unwrap()
                .shape,
        );
    }
    Some(make_wire(m, &edges, t).unwrap().shape)
}

/// The area of the arc-topped box: the rectangle `c` by `c/2` and the
/// circular segment above the chord, `r^2 (theta - sin theta) / 2` for the
/// arc's angle `theta`, by its series where `theta` is small enough for the
/// difference to cancel.
fn arc_topped_area(c: f64, s: f64) -> f64 {
    let h = s * c / 2.0;
    let r = (h * h + c * c / 4.0) / (2.0 * h);
    let theta = 2.0 * (c / (2.0 * r)).asin();
    let lens = if theta < 1e-3 {
        r * r * theta.powi(3) / 12.0 * (1.0 - theta * theta / 20.0)
    } else {
        r * r * (theta - theta.sin()) / 2.0
    };
    c * c / 2.0 + lens
}

/// A box 1e-5 wide topped by an arc of a circle of radius about 1.25e6,
/// spanning about 8e-12 rad: an arc 1e-5 long, far above the confusion
/// distance, whose parameter range is narrower than the parametric
/// confusion. One face, its area the rectangle's and the circular
/// segment's (closed form) within the confusion distance squared.
#[test]
fn a_box_topped_by_a_very_flat_short_arc_builds_its_face() {
    for s in [2e-12, 1e-11] {
        let mut m = Model::new();
        let c = 1e-5;
        let Some(wire) = arc_topped_box(&mut m, c, s) else {
            panic!("s = {s}: make_edge_between refuses the arc");
        };
        let built = faces_from_planar_wires(&mut m, Plane::XY, &[wire], tol())
            .unwrap_or_else(|e| panic!("s = {s}: {e}"));
        let areas = checked(&m, &built, Vector::Z);
        let want = arc_topped_area(c, s);
        eprintln!("s = {s}: area {} against {want}", areas[0]);
        assert!(
            (areas[0] - want).abs() <= tol().confusion().powi(2),
            "s = {s}: {} against {want}",
            areas[0]
        );
    }
}

/// Over chords from 1e-5 to 1e3 and arc sines from 2e-13 to 1e-2, the box
/// builds a face, of the closed-form area within the confusion distance
/// times the box's size, exactly where `make_edge_between` builds its arc.
#[test]
fn arc_topped_boxes_build_a_face_wherever_their_arc_is_built() {
    let mut built_arcs = 0;
    for c in [1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1.0, 1e1, 1e2, 1e3] {
        for s in [
            2e-13, 1e-12, 2e-12, 1e-11, 1e-10, 1e-9, 1e-8, 1e-6, 1e-4, 1e-2,
        ] {
            let mut m = Model::new();
            let Some(wire) = arc_topped_box(&mut m, c, s) else {
                continue;
            };
            built_arcs += 1;
            let built = faces_from_planar_wires(&mut m, Plane::XY, &[wire], tol())
                .unwrap_or_else(|e| panic!("c = {c}, s = {s}: {e}"));
            let areas = checked(&m, &built, Vector::Z);
            let want = arc_topped_area(c, s);
            assert!(
                (areas[0] - want).abs() <= tol().confusion() * c,
                "c = {c}, s = {s}: {} against {want}",
                areas[0]
            );
        }
    }
    eprintln!("{built_arcs} of 90 arcs built");
    assert!(built_arcs > 0);
}

/// A circle so large that rounding in evaluating it passes the confusion
/// distance (radius 1e10: about 1e-6 in the last place of its centre's
/// coordinates) is refused by `make_edge_between`, naming why, rather than
/// built into a wire every boundary walk then reads as crossing itself.
#[test]
fn make_edge_between_refuses_a_circle_too_large_to_evaluate() {
    let t = tol();
    let mut m = Model::new();
    let r = 1e10;
    let frame = Frame::new(p(0.0, -r), -Direction::Z, Direction::Y, t).unwrap();
    let circle = Circle::new(frame, r, t).unwrap();
    let span = 1e-12;
    let a = make_vertex(&mut m, p(0.0, 0.0)).shape;
    let b = make_vertex(&mut m, CircleCurve::new(circle).point_at(span, t).unwrap()).shape;
    let err = make_edge_between(
        &mut m,
        CircleCurve::new(circle).into(),
        (0.0, span),
        &a,
        &b,
        t,
    )
    .unwrap_err()
    .to_string();
    assert!(
        err.contains("cannot be evaluated to the confusion distance"),
        "{err}"
    );
}

/// An outer wire whose top edge is the parabola `n = 0.3 + (s - s0)^2`
/// over `s` in `[-1, 1]`, a square hole whose top edge runs along
/// `n = 0.3 + eps`, all turned by 0.3 rad. A ray along the hole's top edge
/// crosses the parabola twice, at `s0 ± sqrt(eps)`, inside one sample
/// step; read as one crossing it would put the hole outside. Down to a
/// dip too shallow to tell the two apart, the hole stays one.
#[test]
fn a_hole_whose_ray_grazes_a_shallow_dip_of_the_outer_wire_is_a_hole() {
    let theta: f64 = 0.3;
    let turned = |s: f64, n: f64| {
        p(
            s * theta.cos() - n * theta.sin(),
            s * theta.sin() + n * theta.cos(),
        )
    };
    for s0 in [1.0 / 128.0, 3.0 / 256.0] {
        for eps in [1e-5, 1e-6, 1e-7, 1e-8, 1e-12] {
            let mut m = Model::new();
            let top = |s: f64| 0.3 + (s - s0) * (s - s0);
            let middle = (4.0 * top(0.0) - top(1.0) - top(-1.0)) / 2.0;
            let knots = KnotVector::new(vec![0., 0., 0., 1., 1., 1.], 2).unwrap();
            let dip: Curve = BSplineCurve::new(
                knots,
                vec![
                    turned(1.0, top(1.0)),
                    turned(0.0, middle),
                    turned(-1.0, top(-1.0)),
                ],
                tol(),
            )
            .unwrap()
            .into();
            let outer = chained(
                &mut m,
                vec![
                    segment(turned(-1.0, -1.0), turned(1.0, -1.0)),
                    segment(turned(1.0, -1.0), turned(1.0, top(1.0))),
                    (dip, (0.0, 1.0)),
                    segment(turned(-1.0, top(-1.0)), turned(-1.0, -1.0)),
                ],
            );
            // The hole's first edge runs along the ray: its middle is the
            // point read against the outer wire.
            let n = 0.3 + eps;
            let hole = polygon(
                &mut m,
                &[
                    turned(-0.6, n),
                    turned(-0.4, n),
                    turned(-0.4, n - 0.2),
                    turned(-0.6, n - 0.2),
                ],
            );
            let built = faces_from_planar_wires(&mut m, Plane::XY, &[outer, hole], tol()).unwrap();
            assert_eq!(built.wire_of, vec![vec![0, 1]], "s0 {s0}, eps {eps}");
        }
    }
}

/// A wire with a quadratic spline `y = x(x − 2)` from `(0, 0)` to `(2, 0)`,
/// then straight edges up to `(2, 1)`, down to the point `V` on the
/// spline at `x = vx`, on to `(0.5, −2)` below the spline and back to the
/// start: its edges pass from above the spline to below it through `V`, a
/// vertex of the wire that is no end of the spline, so the wire crosses
/// itself there, turned about the origin or not.
#[test]
fn a_wire_crossing_its_own_spline_at_a_vertex_is_refused() {
    for vx in [1.0_f64, 0.6, 1.3] {
        for turn in [0.0_f64, 0.3] {
            let (sin, cos) = turn.sin_cos();
            let at = |x: f64, y: f64| p(x * cos - y * sin, x * sin + y * cos);
            let mut m = Model::new();
            let spline: Curve = BSplineCurve::new(
                KnotVector::new(vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0], 2).unwrap(),
                vec![at(0.0, 0.0), at(1.0, -2.0), at(2.0, 0.0)],
                tol(),
            )
            .unwrap()
            .into();
            let v = at(vx, vx * (vx - 2.0));
            let wire = chained(
                &mut m,
                vec![
                    (spline, (0.0, 1.0)),
                    segment(at(2.0, 0.0), at(2.0, 1.0)),
                    segment(at(2.0, 1.0), v),
                    segment(v, at(0.5, -2.0)),
                    segment(at(0.5, -2.0), at(0.0, 0.0)),
                ],
            );
            let e = refusal(faces_from_planar_wires(&mut m, Plane::XY, &[wire], tol()));
            assert!(
                e.contains("wire 0 crosses itself"),
                "vx {vx}, turn {turn}: {e}"
            );
        }
    }
}

/// A full circle of radius `r` about `centre` as four rational quadratic
/// arcs, joined where it starts at `centre + (r, 0)`.
fn rational_circle_wire(m: &mut Model, centre: Point, r: f64) -> Shape {
    let w = FRAC_1_SQRT_2;
    let poles: Vec<Weighted<Point>> = [
        (1.0, 0.0, 1.0),
        (1.0, 1.0, w),
        (0.0, 1.0, 1.0),
        (-1.0, 1.0, w),
        (-1.0, 0.0, 1.0),
        (-1.0, -1.0, w),
        (0.0, -1.0, 1.0),
        (1.0, -1.0, w),
        (1.0, 0.0, 1.0),
    ]
    .iter()
    .map(|&(x, y, weight)| {
        Weighted::new(p(centre.x + r * x, centre.y + r * y), weight, tol()).unwrap()
    })
    .collect();
    let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0];
    let curve: Curve = BSplineCurve::rational(KnotVector::new(knots, 2).unwrap(), poles)
        .unwrap()
        .into();
    let v = make_vertex(m, p(centre.x + r, centre.y)).shape;
    let edge = make_edge_between(m, curve, (0.0, 4.0), &v, &v, tol())
        .unwrap()
        .shape;
    make_wire(m, &[edge], tol()).unwrap().shape
}

/// Two rational circles a little apart, one inside the other: one face
/// with a hole, its area `π (r² − ρ²)` for radii `r` and `ρ`, the inner
/// one about its own centre where it is moved off (still clear inside).
#[test]
fn a_thin_annulus_of_rational_circles_is_one_face_with_a_hole() {
    for (r, gap, off) in [
        (1.0, 1e-5, 0.0),
        (1.0, 1e-6, 0.0),
        (10.0, 1e-4, 0.0),
        (100.0, 1e-3, 0.0),
        (1.0, 2e-5, 1e-5),
    ] {
        let mut m = Model::new();
        let outer = rational_circle_wire(&mut m, p(0.0, 0.0), r);
        let inner = rational_circle_wire(&mut m, p(off, 0.0), r - gap);
        let built = faces_from_planar_wires(&mut m, Plane::XY, &[outer, inner], tol()).unwrap();
        assert_eq!(built.wire_of, vec![vec![0, 1]], "r {r}, gap {gap}");
        let areas = checked(&m, &built, Vector::Z);
        close(areas[0], PI * (r * r - (r - gap) * (r - gap)));
    }
}
