//! What the writer states for an edge: its same-parameter flag, against
//! edges built here whose curves part, or not, by a known amount, and the
//! senses of its vertices.

#![allow(clippy::unwrap_used, reason = "test code")]

use core::f64::consts::TAU;

use ogeom_core::Tolerances;
use ogeom_geom::{
    BSpline2d, BSplineCurve, CircleCurve, CylinderSurface, LineCurve, PlanarCurve, PlaneSurface,
    SurfaceGeometry,
};
use ogeom_math::{
    Axis, Circle, Cylinder, Direction, Frame, KnotVector, Plane, Point, Point2, Transform, Vector,
};
use ogeom_topo::{EdgeData, EdgeRepr, Location, Model, Shape};

const T: Tolerances = Tolerances::millimetres();

/// The flags `same parameter` and `same range` of the one edge written.
fn flags(model: &Model, edge: &Shape) -> String {
    let text = super::write(model, edge, T).unwrap();
    let line = text
        .lines()
        .skip_while(|line| line.trim() != "Ed")
        .nth(1)
        .unwrap();
    let words: Vec<&str> = line.split_whitespace().collect();
    format!("{} {}", words[1], words[2])
}

/// The degree-one chart from `a` to `b` over `range`.
fn chart(a: [f64; 2], b: [f64; 2], range: (f64, f64)) -> PlanarCurve {
    let knots = KnotVector::new(vec![range.0, range.0, range.1, range.1], 1).unwrap();
    let points = vec![Point2::new(a[0], a[1]), Point2::new(b[0], b[1])];
    BSpline2d::new(knots, points, T).unwrap().into()
}

/// The degree-one curve in space from `a` to `b` over `range`.
fn segment(a: [f64; 3], b: [f64; 3], range: (f64, f64)) -> ogeom_geom::Curve {
    let knots = KnotVector::new(vec![range.0, range.0, range.1, range.1], 1).unwrap();
    let points = vec![Point::new(a[0], a[1], a[2]), Point::new(b[0], b[1], b[2])];
    BSplineCurve::new(knots, points, T).unwrap().into()
}

fn line_along(through: [f64; 3], direction: Direction) -> ogeom_geom::Curve {
    LineCurve::new(Axis::new(
        Point::new(through[0], through[1], through[2]),
        direction,
    ))
    .into()
}

/// A chart representation, plain or the two sides of a seam.
enum Side {
    Plain(PlanarCurve),
    Seam(PlanarCurve, PlanarCurve),
}

/// An edge with no vertices: `curve` over `range` placed at `at`, and one
/// chart over `chart_range` on `surface`, its representation at `chart_at`.
fn edge(
    model: &mut Model,
    (curve, range, at): (ogeom_geom::Curve, (f64, f64), Location),
    (side, chart_range, surface, chart_at): (Side, (f64, f64), SurfaceGeometry, Location),
) -> Shape {
    let geometry = model.geometry_mut();
    let curve = geometry.add_curve(curve);
    let surface = geometry.add_surface(surface);
    let mut data = EdgeData::new_in(T);
    data.add(EdgeRepr::Curve3d {
        curve,
        range,
        location: at,
    });
    match side {
        Side::Plain(chart) => {
            let chart = model.geometry_mut().add_pcurve(chart);
            data.add(EdgeRepr::PCurve {
                curve: chart,
                range: chart_range,
                surface,
                location: chart_at,
            });
        }
        Side::Seam(forward, reversed) => {
            let forward = model.geometry_mut().add_pcurve(forward);
            let reversed = model.geometry_mut().add_pcurve(reversed);
            data.add(EdgeRepr::Seam {
                forward,
                reversed,
                range: chart_range,
                surface,
                location: chart_at,
            });
        }
    }
    model.add_edge(data, &[]).unwrap()
}

fn plane_at(z: f64) -> SurfaceGeometry {
    let frame = Frame::new(Point::new(0.0, 0.0, z), Direction::Z, Direction::X, T).unwrap();
    PlaneSurface::new(Plane::new(frame)).into()
}

/// The cylinder of radius ten about `z`, from nought to ten high: its
/// point at `(u, v)` is `10 (cos u, sin u) + v z`.
fn cylinder() -> SurfaceGeometry {
    let cylinder = Cylinder::new(Frame::WORLD, 10.0, T).unwrap();
    CylinderSurface::new(cylinder, (0.0, 10.0)).unwrap().into()
}

/// The file reads a chart at the parameter its curve in space is read at.
/// A degree-one chart stretched over a hair more than its curve's range,
/// 9e-10 past one, which the writer holds the same range, is read at one
/// short of its end: 1000 times 9e-10 off, past the tolerance of 1e-7.
#[test]
fn a_chart_a_hair_longer_than_its_curve_is_not_said_to_agree() {
    let mut model = Model::new();
    for start in [0.0, 5.0] {
        let range = (start, start + 1.0);
        for (end, expected) in [(start + 1.0 + 9e-10, "0 1"), (start + 1.0, "1 1")] {
            let e = edge(
                &mut model,
                (
                    segment([0.0; 3], [1000.0, 0.0, 0.0], range),
                    range,
                    Location::identity(),
                ),
                (
                    Side::Plain(chart([0.0, 0.0], [1000.0, 0.0], (start, end))),
                    (start, end),
                    plane_at(0.0),
                    Location::identity(),
                ),
            );
            assert_eq!(flags(&model, &e), expected, "chart over {start}..{end}");
        }
    }
}

/// A curve in space is where its own placement puts it: a line moved five
/// up from a chart on the plane `z = 0` is five off it, and on the plane
/// `z = 5` is on it.
#[test]
fn a_curve_placed_off_its_chart_is_not_said_to_agree() {
    let mut model = Model::new();
    let up = Location::of(model.add_datum(Transform::translation(Vector::new(0.0, 0.0, 5.0))));
    for (plane, expected) in [(0.0, "0 1"), (5.0, "1 1")] {
        let e = edge(
            &mut model,
            (
                line_along([0.0; 3], Direction::X),
                (0.0, 1000.0),
                up.clone(),
            ),
            (
                Side::Plain(chart([0.0, 0.0], [1000.0, 0.0], (0.0, 1000.0))),
                (0.0, 1000.0),
                plane_at(plane),
                Location::identity(),
            ),
        );
        assert_eq!(flags(&model, &e), expected, "plane at {plane}");
    }
}

/// A chart no face uses is written where its face's surface sits as seen
/// from the edge: its representation's placement taken back. Held at a
/// tenth, with or without a mirror in `y = 0`, its surface is read ten
/// times larger, and so is its distance from the curve in space: a chart
/// 9e-8 off in its own frame is 9e-7 off where the tolerance of 1e-7 is
/// stated.
#[test]
fn a_chart_placed_with_a_scale_is_measured_where_the_edge_is() {
    let mut model = Model::new();
    let tenth = Transform::scaling(Point::ORIGIN, 0.1, T).unwrap();
    let mirror = Transform::plane_mirror(Point::ORIGIN, Direction::Y);
    let placements = [
        (Location::of(model.add_datum(tenth)), 1.0),
        (Location::of(model.add_datum(tenth * mirror)), -1.0),
    ];
    for (at, sign) in placements {
        // The curve runs along `x` at `y = 1`; held at a tenth and turned
        // by `sign` in `y`, the chart that is it stands at `y = 0.1 sign`.
        let y = 0.1 * sign;
        for (off, expected) in [(9e-8, "0 1"), (0.0, "1 1")] {
            let e = edge(
                &mut model,
                (
                    line_along([0.0, 1.0, 0.0], Direction::X),
                    (0.0, 10.0),
                    Location::identity(),
                ),
                (
                    Side::Plain(chart([0.0, y + off], [1.0, y + off], (0.0, 10.0))),
                    (0.0, 10.0),
                    plane_at(0.0),
                    at.clone(),
                ),
            );
            assert_eq!(flags(&model, &e), expected, "mirrored {sign}, off {off}");
        }
    }
}

/// A number that is not one shows nothing, on either side, though the
/// rest of the curve is on its chart.
#[test]
fn a_curve_or_chart_that_holds_no_number_is_not_said_to_agree() {
    let mut model = Model::new();
    let curves = [
        (
            segment([0.0; 3], [1000.0, f64::NAN, 0.0], (0.0, 1.0)),
            [1000.0, 0.0],
        ),
        (
            segment([0.0; 3], [1000.0, 0.0, 0.0], (0.0, 1.0)),
            [1000.0, f64::NAN],
        ),
    ];
    for (curve, end) in curves {
        let e = edge(
            &mut model,
            (curve, (0.0, 1.0), Location::identity()),
            (
                Side::Plain(chart([0.0, 0.0], end, (0.0, 1.0))),
                (0.0, 1.0),
                plane_at(0.0),
                Location::identity(),
            ),
        );
        assert_eq!(flags(&model, &e), "0 1");
    }
}

/// Both sides of a seam are read. On the cylinder the line `x = 10, y = 0`
/// is `u = 0` and `u = 2 pi`; a reversed side at `2 pi + 1e-7` stands
/// 1e-6 off it.
#[test]
fn a_seam_is_said_to_agree_only_where_both_its_sides_do() {
    let mut model = Model::new();
    for (off, expected) in [(1e-7, "0 1"), (0.0, "1 1")] {
        let e = edge(
            &mut model,
            (
                line_along([10.0, 0.0, 0.0], Direction::Z),
                (0.0, 10.0),
                Location::identity(),
            ),
            (
                Side::Seam(
                    chart([0.0, 0.0], [0.0, 10.0], (0.0, 10.0)),
                    chart([TAU + off, 0.0], [TAU + off, 10.0], (0.0, 10.0)),
                ),
                (0.0, 10.0),
                cylinder(),
                Location::identity(),
            ),
        );
        assert_eq!(flags(&model, &e), expected, "reversed side off by {off}");
    }
}

/// A chart line along `u` on the cylinder lifts to a ring whose angle runs
/// at the chart's rate. One from `u = 0` to `1 + d` over the parameter of
/// the unit arc of the circle it lies on reaches `10 d` past the arc's end:
/// for `d` of 1.5e-8, 1.5e-7, which a bound without the rates' difference
/// would halve to within the tolerance; for 5e-9, 5e-8, within it.
#[test]
fn a_ring_charted_at_another_rate_is_said_to_agree_only_within_its_tolerance() {
    let mut model = Model::new();
    let circle = || {
        let circle = Circle::new(Frame::WORLD, 10.0, T).unwrap();
        CircleCurve::new(circle).into()
    };
    for (d, expected) in [(1.5e-8, "0 1"), (5e-9, "1 1")] {
        let e = edge(
            &mut model,
            (circle(), (0.0, 1.0), Location::identity()),
            (
                Side::Plain(chart([0.0, 0.0], [1.0 + d, 0.0], (0.0, 1.0))),
                (0.0, 1.0),
                cylinder(),
                Location::identity(),
            ),
        );
        assert_eq!(flags(&model, &e), expected, "rate off by {d}");
    }
}

/// A chart within a hair of a line along `v` is lifted as the line through
/// the middle of its hull, plus what the surface moves across the hull. A
/// chart from `(0, 0)` to `(h, 10)` leaves the ruling `u = 0` by `10 h` at
/// its end: for `h` of 1.5e-8, 1.5e-7, which a bound without the hull's
/// width would halve to within the tolerance; for 5e-9, 5e-8, within it.
#[test]
fn a_chart_a_hair_off_a_ruling_is_said_to_agree_only_within_its_tolerance() {
    let mut model = Model::new();
    for (h, expected) in [(1.5e-8, "0 1"), (5e-9, "1 1")] {
        let e = edge(
            &mut model,
            (
                line_along([10.0, 0.0, 0.0], Direction::Z),
                (0.0, 10.0),
                Location::identity(),
            ),
            (
                Side::Plain(chart([0.0, 0.0], [h, 10.0], (0.0, 10.0))),
                (0.0, 10.0),
                cylinder(),
                Location::identity(),
            ),
        );
        assert_eq!(flags(&model, &e), expected, "off the ruling by {h}");
    }
}

/// The senses an edge's record states its vertices in, in order.
fn senses(model: &Model, edge: &Shape) -> String {
    let text = super::write(model, edge, T).unwrap();
    let children = text
        .lines()
        .skip_while(|line| line.trim() != "Ed")
        .find(|line| line.trim_end().ends_with('*'))
        .unwrap();
    children
        .split_whitespace()
        .filter_map(|word| word.chars().next())
        .filter(|sense| "+-ie".contains(*sense))
        .collect()
}

/// Of an edge's two vertices both held forward or reversed, the first is
/// its start and is stated forward, the second reversed. Beside a vertex
/// held internal, or alone, a vertex keeps the sense it is held in.
#[test]
fn only_an_edge_s_start_and_end_are_stated_by_their_place() {
    use ogeom_topo::Orientation::{Forward, Internal, Reversed};
    let mut model = Model::new();
    let a = model.add_point(Point::ORIGIN);
    let b = model.add_point(Point::new(10.0, 0.0, 0.0));
    let cases = [
        (vec![a.oriented(Reversed), b.oriented(Internal)], "-i"),
        (vec![a.oriented(Internal), b.oriented(Forward)], "i+"),
        (vec![b.oriented(Reversed)], "-"),
        (vec![a.oriented(Reversed), b.oriented(Forward)], "+-"),
    ];
    for (ends, expected) in cases {
        let geometry = model.geometry_mut();
        let curve = geometry.add_curve(line_along([0.0; 3], Direction::X));
        let mut data = EdgeData::new_in(T);
        data.add(EdgeRepr::Curve3d {
            curve,
            range: (0.0, 10.0),
            location: Location::identity(),
        });
        let e = model.add_edge(data, &ends).unwrap();
        assert_eq!(senses(&model, &e), expected);
    }
}
