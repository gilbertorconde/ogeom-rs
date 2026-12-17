//! Guided lofts through sections whose curves differ in their control
//! structure: control point counts, degrees, rational against
//! polynomial. Measured against closed forms.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom::algo::{make_edge, make_polygon, project_on_surface};
use ogeom::core::Tolerances;
use ogeom::geom::{BSplineCurve, CircleCurve, Curve, Curve3d as _, Surface as _, SurfaceGeometry};
use ogeom::math::{Circle, KnotVector, Point};
use ogeom::offset::{LoftContact, LoftEnd, make_guided_loft_surface_with_contacts};
use ogeom::topo::{Filter, Model, NodeData, Shape, ShapeType, explore};

const T: Tolerances = Tolerances::millimetres();
const FREE: LoftContact = LoftContact::End(LoftEnd::Free);

/// The arc of the circle through `a`, `b` and `c`, from `a` through `b`
/// to `c`, with the circle and the arc's end angle (it starts at 0).
fn arc_through(model: &mut Model, a: Point, b: Point, c: Point) -> (Shape, Circle, f64) {
    let circle = Circle::through(a, b, c, T).unwrap();
    let f = circle.frame();
    let d = c - f.origin();
    let end = d
        .dot(f.y().vector())
        .atan2(d.dot(f.x().vector()))
        .rem_euclid(core::f64::consts::TAU);
    let edge = make_edge(model, CircleCurve::new(circle).into(), (0.0, end), T)
        .unwrap()
        .shape;
    (edge, circle, end)
}

/// Points along an arc of `circle` from angle 0 to `end`.
fn on_arc(circle: &Circle, end: f64, count: u32) -> Vec<Point> {
    let f = circle.frame();
    (0..=count)
        .map(|i| {
            let t = end * f64::from(i) / f64::from(count);
            f.origin() + (f.x().vector() * t.cos() + f.y().vector() * t.sin()) * circle.radius()
        })
        .collect()
}

/// The Bezier curve with `points` as its control points, and its edge.
fn bezier(model: &mut Model, points: &[Point]) -> (BSplineCurve, Shape) {
    let degree = points.len() - 1;
    let mut knots = vec![0.0; degree + 1];
    knots.extend(vec![1.0; degree + 1]);
    let curve =
        BSplineCurve::new(KnotVector::new(knots, degree).unwrap(), points.to_vec(), T).unwrap();
    let edge = make_edge(model, Curve::BSpline(curve.clone()), (0.0, 1.0), T)
        .unwrap()
        .shape;
    (curve, edge)
}

fn line(model: &mut Model, a: Point, b: Point) -> Shape {
    make_polygon(model, &[a, b], false, T).unwrap().shape
}

/// Points along the segment from `a` to `b`.
fn along(a: Point, b: Point, count: u32) -> Vec<Point> {
    (0..=count)
        .map(|i| a + (b - a) * (f64::from(i) / f64::from(count)))
        .collect()
}

/// The one face of a loft, and its surface.
fn one_face(model: &Model, loft: &Shape) -> SurfaceGeometry {
    let faces = explore(model, loft, Filter::OfType(ShapeType::Face)).unwrap();
    assert_eq!(faces.len(), 1);
    let NodeData::Face(data) = model.node(&faces[0]).unwrap().data() else {
        panic!("not a face");
    };
    model.geometry().surface(data.surface).unwrap().clone()
}

/// The largest distance from points to a surface, by projection.
fn off(surface: &SurfaceGeometry, points: &[Point]) -> f64 {
    points
        .iter()
        .map(|p| project_on_surface(surface, *p, 24, T).unwrap().distance)
        .fold(0.0, f64::max)
}

/// Points along the skin's boundary row at each end of its `v` domain.
fn end_rows(surface: &SurfaceGeometry, count: u32) -> [Vec<Point>; 2] {
    let ((u0, u1), (v0, v1)) = surface.domain();
    [v0, v1].map(|v| {
        (0..=count)
            .map(|i| {
                let u = u0 + (u1 - u0) * f64::from(i) / f64::from(count);
                surface.point_at(u, v, T).unwrap()
            })
            .collect()
    })
}

/// The skin holds the arc of `circle` from angle 0 to `end` as one of its
/// end `rows`: every point of that row at the circle's radius from its
/// centre and in its plane within 1e-9, and points along the arc on the
/// skin within 1e-8, the projection's own convergence.
fn holds_arc(s: &SurfaceGeometry, rows: &[Vec<Point>; 2], circle: &Circle, end: f64) {
    let centre = circle.frame().origin();
    let row = rows
        .iter()
        .find(|r| (r[0].z - centre.z).abs() < 1e-6)
        .expect("an end row in the arc's plane");
    for p in row {
        let radial = (p.distance(centre) - circle.radius()).abs();
        assert!(
            radial < 1e-9,
            "{p:?} is {radial:.3e} off the circle of radius {}",
            circle.radius()
        );
        let level = (p.z - centre.z).abs();
        assert!(level < 1e-9, "{p:?} is {level:.3e} off the arc's plane");
    }
    let worst = off(s, &on_arc(circle, end, 32));
    assert!(worst < 1e-8, "an arc is {worst:.3e} off the skin");
}

/// The control point count of the exact B-spline of `circle` from angle
/// 0 to `end`.
fn control_count(circle: Circle, end: f64) -> usize {
    Curve::from(CircleCurve::new(circle))
        .to_bspline_over((0.0, end), T)
        .unwrap()
        .control_points()
        .len()
}

/// Two quarter arcs made from three points each, of radius 10 at z = 0
/// and radius 14 at z = 10, between two straight guides through their
/// ends. The rounded middle points put the first arc's sweep a hair past
/// a quarter turn, two rational spans, and the second's a hair short of
/// one, a single span: their curves differ in control point count.
/// Lofted in both orders, so either section's curve is read first.
#[test]
fn a_guided_loft_holds_two_quarter_arcs_of_different_control_counts() {
    for reversed in [false, true] {
        let mut model = Model::new();
        let (low, low_circle, low_end) = arc_through(
            &mut model,
            Point::new(0.0, 0.0, 0.0),
            Point::new(7.0711, 2.9289, 0.0),
            Point::new(10.0, 10.0, 0.0),
        );
        let (high, high_circle, high_end) = arc_through(
            &mut model,
            Point::new(0.0, 0.0, 10.0),
            Point::new(9.89949, 4.10051, 10.0),
            Point::new(14.0, 14.0, 10.0),
        );
        assert_ne!(
            control_count(low_circle, low_end),
            control_count(high_circle, high_end),
            "the two arcs' curves share a control point count"
        );
        let guides = [
            (Point::new(0.0, 0.0, 0.0), Point::new(0.0, 0.0, 10.0)),
            (Point::new(10.0, 10.0, 0.0), Point::new(14.0, 14.0, 10.0)),
        ];
        let guide_edges: Vec<Shape> = guides
            .iter()
            .map(|&(a, b)| line(&mut model, a, b))
            .collect();
        let sections = if reversed { [high, low] } else { [low, high] };
        let loft = make_guided_loft_surface_with_contacts(
            &mut model,
            &sections,
            &guide_edges,
            &FREE,
            &FREE,
            T,
        )
        .unwrap()
        .shape;
        let s = one_face(&model, &loft);

        // The skin's end rows run on the arcs' circles, and the arcs lie
        // on the skin.
        let rows = end_rows(&s, 32);
        for (circle, end) in [(&low_circle, low_end), (&high_circle, high_end)] {
            holds_arc(&s, &rows, circle, end);
        }
        for &(a, b) in &guides {
            let worst = off(&s, &along(a, b, 32));
            assert!(worst < 1e-6, "a guide is {worst:.3e} off the skin");
        }
    }
}

/// A rational quarter arc and a polynomial cubic Bezier, between two
/// straight guides through their ends.
#[test]
fn a_guided_loft_joins_a_rational_arc_and_a_polynomial_bezier() {
    let mut model = Model::new();
    let (arc, circle, end) = arc_through(
        &mut model,
        Point::new(0.0, 0.0, 0.0),
        Point::new(
            10.0 - 10.0 * core::f64::consts::FRAC_1_SQRT_2,
            10.0 * core::f64::consts::FRAC_1_SQRT_2,
            0.0,
        ),
        Point::new(10.0, 10.0, 0.0),
    );
    let control = [
        Point::new(0.0, 0.0, 10.0),
        Point::new(6.0, -1.0, 10.0),
        Point::new(12.0, 4.0, 10.0),
        Point::new(10.0, 10.0, 10.0),
    ];
    let (curve, top) = bezier(&mut model, &control);
    let guides = [
        (Point::new(0.0, 0.0, 0.0), Point::new(0.0, 0.0, 10.0)),
        (Point::new(10.0, 10.0, 0.0), Point::new(10.0, 10.0, 10.0)),
    ];
    let guide_edges: Vec<Shape> = guides
        .iter()
        .map(|&(a, b)| line(&mut model, a, b))
        .collect();
    let loft = make_guided_loft_surface_with_contacts(
        &mut model,
        &[arc, top],
        &guide_edges,
        &FREE,
        &FREE,
        T,
    )
    .unwrap()
    .shape;
    let s = one_face(&model, &loft);
    holds_arc(&s, &end_rows(&s, 32), &circle, end);
    let on_bezier: Vec<Point> = (0..=32)
        .map(|i| curve.point_at(f64::from(i) / 32.0, T).unwrap())
        .collect();
    let worst = off(&s, &on_bezier);
    assert!(worst < 1e-8, "the Bezier is {worst:.3e} off the skin");
    for &(a, b) in &guides {
        let worst = off(&s, &along(a, b, 32));
        assert!(worst < 1e-6, "a guide is {worst:.3e} off the skin");
    }
}

/// A cubic Bezier and a quintic one, between two straight guides through
/// their ends.
#[test]
fn a_guided_loft_joins_a_cubic_and_a_quintic_bezier() {
    let mut model = Model::new();
    let cubic = [
        Point::new(0.0, 0.0, 0.0),
        Point::new(3.0, 2.0, 0.0),
        Point::new(7.0, -2.0, 0.0),
        Point::new(10.0, 0.0, 0.0),
    ];
    let quintic = [
        Point::new(0.0, 0.0, 8.0),
        Point::new(2.0, 3.0, 8.0),
        Point::new(4.0, -1.0, 8.0),
        Point::new(6.0, 4.0, 8.0),
        Point::new(8.0, -3.0, 8.0),
        Point::new(10.0, 0.0, 8.0),
    ];
    let (low_curve, low) = bezier(&mut model, &cubic);
    let (high_curve, high) = bezier(&mut model, &quintic);
    let guides = [
        (Point::new(0.0, 0.0, 0.0), Point::new(0.0, 0.0, 8.0)),
        (Point::new(10.0, 0.0, 0.0), Point::new(10.0, 0.0, 8.0)),
    ];
    let guide_edges: Vec<Shape> = guides
        .iter()
        .map(|&(a, b)| line(&mut model, a, b))
        .collect();
    let loft = make_guided_loft_surface_with_contacts(
        &mut model,
        &[low, high],
        &guide_edges,
        &FREE,
        &FREE,
        T,
    )
    .unwrap()
    .shape;
    let s = one_face(&model, &loft);
    for curve in [&low_curve, &high_curve] {
        let points: Vec<Point> = (0..=32)
            .map(|i| curve.point_at(f64::from(i) / 32.0, T).unwrap())
            .collect();
        let worst = off(&s, &points);
        assert!(worst < 1e-8, "a section is {worst:.3e} off the skin");
    }
    for &(a, b) in &guides {
        let worst = off(&s, &along(a, b, 32));
        assert!(worst < 1e-6, "a guide is {worst:.3e} off the skin");
    }
}
