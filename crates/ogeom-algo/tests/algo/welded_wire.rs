//! Wires welded across ends that are different vertices: edges from
//! different sources joined into one path.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_algo::{
    edge_vertices, is_wire_closed, make_box, make_edge, make_wire_unordered, make_wire_welded,
    placed_edge_curve,
};
use ogeom_core::Tolerances;
use ogeom_geom::{Curve, Curve3d as _, LineCurve};
use ogeom_math::{Frame, Point};
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

fn point_of(m: &Model, v: &Shape) -> Point {
    let data = m.node(v).unwrap().data().as_vertex().unwrap();
    v.transform(m.datums()).unwrap().apply(data.point)
}

fn tolerance_of(m: &Model, v: &Shape) -> f64 {
    m.node(v)
        .unwrap()
        .data()
        .as_vertex()
        .unwrap()
        .tolerance
        .get()
}

/// The world points an edge occurrence's curve starts and ends at, in the
/// way it is walked.
fn curve_ends(m: &Model, e: &Shape) -> (Point, Point) {
    let (c, (a, b)) = placed_edge_curve(m, e, T).unwrap().unwrap();
    let (p, q) = (c.point_at(a, T).unwrap(), c.point_at(b, T).unwrap());
    if e.orientation() == ogeom_topo::Orientation::Reversed {
        (q, p)
    } else {
        (p, q)
    }
}

/// A line edge from `from` to `to`, on vertices of its own.
fn segment(m: &mut Model, from: Point, to: Point) -> Shape {
    let line = LineCurve::segment(from, to, T).unwrap();
    make_edge(m, Curve::Line(line), (0.0, from.distance(to)), T)
        .unwrap()
        .shape
}

/// A 10 mm box's edge along +x through the origin, and a line built on
/// its own from (10, 0.0005, 0), 10 long along +x: the line starts 5e-4
/// past the edge's corner. Not a wire as they stand; welded within 1e-3 one
/// wire of two edges sharing one vertex, at the box's corner. The oracle is
/// the curves themselves: that vertex's tolerance holds the box's corner
/// (with its own tolerance) and both curves' ends there, measured from the
/// curves, and
/// the wire runs from (0, 0, 0) to (20, 0.0005, 0). The box is untouched.
/// Welded within 1e-4 it fails, naming the 5e-4 gap.
#[test]
fn a_solid_s_edge_and_a_loose_line_weld_into_one_wire() {
    let mut m = Model::new();
    let solid = make_box(&mut m, Frame::WORLD, (10.0, 10.0, 10.0), T)
        .unwrap()
        .shape;
    let edge = explore_unique(&m, &solid, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .find(|e| {
            let (p, q) = curve_ends(&m, e);
            let (lo, hi) = if p.x < q.x { (p, q) } else { (q, p) };
            lo.distance(Point::ORIGIN) < 1e-12 && hi.distance(Point::new(10.0, 0.0, 0.0)) < 1e-12
        })
        .unwrap();
    let corner = explore_unique(&m, &solid, ShapeType::Vertex)
        .unwrap()
        .into_iter()
        .find(|v| point_of(&m, v).distance(Point::new(10.0, 0.0, 0.0)) < 1e-12)
        .unwrap();
    let corner_tolerance = tolerance_of(&m, &corner);
    let line = segment(
        &mut m,
        Point::new(10.0, 0.0005, 0.0),
        Point::new(20.0, 0.0005, 0.0),
    );
    let given = [edge.clone(), line.clone()];

    let refused = make_wire_unordered(&mut m, &given, T).unwrap_err();
    eprintln!("unwelded: {refused}");

    let built = make_wire_welded(&mut m, &given, 1e-3, T).unwrap();
    let wire = built.shape;
    let edges = m.ordered_children_of(&wire).unwrap();
    assert_eq!(edges.len(), 2);
    let (_, joint) = edge_vertices(&m, &edges[0]).unwrap().unwrap();
    let (next, _) = edge_vertices(&m, &edges[1]).unwrap().unwrap();
    assert!(joint.is_same(&next), "the shared end is one vertex");
    let at = point_of(&m, &joint);
    let reach = tolerance_of(&m, &joint);
    let need = [
        at.distance(Point::new(10.0, 0.0, 0.0)) + corner_tolerance,
        at.distance(curve_ends(&m, &edges[0]).1),
        at.distance(curve_ends(&m, &edges[1]).0),
    ];
    eprintln!("weld vertex {at:?}, tolerance {reach:e}, needs {need:?}");
    assert!(
        reach >= 5e-4 && need.iter().all(|d| *d <= reach),
        "{reach} {need:?}"
    );
    // Kept at the box's corner, the edge picked first: the weld widens
    // to the gap and the line's own vertex tolerance, no further.
    assert!(at.distance(Point::new(10.0, 0.0, 0.0)) < 1e-15, "{at:?}");
    assert!(reach <= 5e-4 + 2.0 * corner_tolerance + 1e-15, "{reach}");
    assert!(!is_wire_closed(&m, &wire, T).unwrap());
    let (first, _) = edge_vertices(&m, &edges[0]).unwrap().unwrap();
    let (_, last) = edge_vertices(&m, &edges[1]).unwrap().unwrap();
    assert!(point_of(&m, &first).distance(Point::ORIGIN) < 1e-12);
    assert!(point_of(&m, &last).distance(Point::new(20.0, 0.0005, 0.0)) < 1e-12);

    // The history: each given edge modified into its rebuilt one and
    // generating the wire.
    for (old, new) in given.iter().zip(&edges) {
        assert!(built.history.modified(old).iter().any(|e| e.is_same(new)));
        assert!(
            built
                .history
                .generated(old)
                .iter()
                .any(|w| w.is_same(&wire))
        );
    }
    // The box keeps its corner and its tolerance, and is still valid.
    assert_eq!(
        tolerance_of(&m, &corner).to_bits(),
        corner_tolerance.to_bits()
    );
    assert!(ogeom_algo::check(&m, &solid, T).unwrap().is_valid());

    let err = make_wire_welded(&mut m, &given, 1e-4, T)
        .unwrap_err()
        .to_string();
    eprintln!("weld 1e-4: {err}");
    assert!(err.contains("5.000e-4"), "{err}");
}

/// Four sides of a 10 mm square, each built on its own with its start
/// 1e-6 past the previous side's end, given out of order and one reversed:
/// welded within 1e-5 they close into one wire of four vertices, each
/// holding both curves' ends at its corner (measured from the curves), and
/// the wire turns about z by twice the square's area (Green's theorem over
/// the curves, sign by direction of walk).
#[test]
fn sides_built_apart_weld_into_a_closed_square() {
    let mut m = Model::new();
    let e = 1e-6;
    let a = segment(
        &mut m,
        Point::new(0.0, 0.0, 0.0),
        Point::new(10.0, 0.0, 0.0),
    );
    let b = segment(
        &mut m,
        Point::new(10.0, e, 0.0),
        Point::new(10.0, 10.0, 0.0),
    );
    let c = segment(
        &mut m,
        Point::new(10.0 - e, 10.0, 0.0),
        Point::new(0.0, 10.0, 0.0),
    );
    let d = segment(
        &mut m,
        Point::new(0.0, e, 0.0),
        Point::new(0.0, 10.0 - e, 0.0),
    );
    let given = [c, a, d.reversed(), b];
    let wire = make_wire_welded(&mut m, &given, 1e-5, T).unwrap().shape;
    assert!(is_wire_closed(&m, &wire, T).unwrap());
    let edges = m.ordered_children_of(&wire).unwrap();
    assert_eq!(edges.len(), 4);
    assert_eq!(
        explore_unique(&m, &wire, ShapeType::Vertex).unwrap().len(),
        4
    );
    for k in 0..4 {
        let (_, end) = edge_vertices(&m, &edges[k]).unwrap().unwrap();
        let (start, _) = edge_vertices(&m, &edges[(k + 1) % 4]).unwrap().unwrap();
        assert!(end.is_same(&start), "corner {k}");
        let at = point_of(&m, &end);
        let reach = tolerance_of(&m, &end);
        let need = at
            .distance(curve_ends(&m, &edges[k]).1)
            .max(at.distance(curve_ends(&m, &edges[(k + 1) % 4]).0));
        assert!(need <= reach && reach < 1e-5, "corner {k}: {need} {reach}");
    }
    let turn =
        ogeom_algo::edges_turn(&m, &edges, ogeom_math::Vector::new(0.0, 0.0, 1.0), T).unwrap();
    assert!((turn.abs() - 200.0).abs() < 1e-4, "{turn}");
}

/// An edge shorter than the weld would close on itself: refused, naming
/// it, rather than collapsed.
#[test]
fn an_edge_shorter_than_the_weld_is_refused() {
    let mut m = Model::new();
    let short = segment(&mut m, Point::ORIGIN, Point::new(5e-4, 0.0, 0.0));
    let long = segment(
        &mut m,
        Point::new(5e-4, 0.0, 0.0),
        Point::new(10.0, 0.0, 0.0),
    );
    let err = make_wire_welded(&mut m, &[short, long], 1e-3, T)
        .unwrap_err()
        .to_string();
    assert!(err.contains("edge 0"), "{err}");
}

/// The same weld on a box placed 5 along +x by a location: its edge comes
/// with that placement and is rebuilt where it stands. The rebuilt edge's
/// curve runs between the placed edge's own world ends, (5, 0, 0) and
/// (15, 0, 0), and the wire from there to the line's far end; each edge
/// passes the validity check.
#[test]
fn a_placed_solid_s_edge_welds_where_it_stands() {
    let mut m = Model::new();
    let solid = make_box(&mut m, Frame::WORLD, (10.0, 10.0, 10.0), T)
        .unwrap()
        .shape;
    let shift = m.add_datum(ogeom_math::Transform::translation(ogeom_math::Vector::new(
        5.0, 0.0, 0.0,
    )));
    let placed = solid.located(ogeom_topo::Location::of(shift));
    let edge = explore_unique(&m, &placed, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .find(|e| {
            let (p, q) = curve_ends(&m, e);
            let (lo, hi) = if p.x < q.x { (p, q) } else { (q, p) };
            lo.distance(Point::new(5.0, 0.0, 0.0)) < 1e-12
                && hi.distance(Point::new(15.0, 0.0, 0.0)) < 1e-12
        })
        .unwrap();
    assert!(!edge.location().is_identity());
    let line = segment(
        &mut m,
        Point::new(15.0, 1e-4, 0.0),
        Point::new(25.0, 1e-4, 0.0),
    );
    let wire = make_wire_welded(&mut m, &[edge, line], 1e-3, T)
        .unwrap()
        .shape;
    let edges = m.ordered_children_of(&wire).unwrap();
    let (p, q) = curve_ends(&m, &edges[0]);
    assert!(p.distance(Point::new(5.0, 0.0, 0.0)) < 1e-12, "{p:?}");
    assert!(q.distance(Point::new(15.0, 0.0, 0.0)) < 1e-12, "{q:?}");
    let (first, joint) = edge_vertices(&m, &edges[0]).unwrap().unwrap();
    let (next, last) = edge_vertices(&m, &edges[1]).unwrap().unwrap();
    assert!(joint.is_same(&next));
    assert!(point_of(&m, &first).distance(Point::new(5.0, 0.0, 0.0)) < 1e-12);
    assert!(point_of(&m, &joint).distance(Point::new(15.0, 0.0, 0.0)) < 1e-12);
    assert!(point_of(&m, &last).distance(Point::new(25.0, 1e-4, 0.0)) < 1e-12);
    // Each rebuilt edge on its own: its vertices hold its curve's ends.
    for e in &edges {
        let found = ogeom_algo::check(&m, e, T).unwrap();
        assert!(found.is_valid(), "{:?}", found.problems);
    }
}
