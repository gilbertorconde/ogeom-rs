//! The 2D wire offset, measured against Minkowski's arithmetic.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_core::Tolerances;
use ogeom_geom::Curve3d as _;
use ogeom_math::Point;
use ogeom_offset::Join;
use ogeom_topo::{EdgeRepr, Filter, ShapeType, explore};

const T: Tolerances = Tolerances::millimetres();

fn rectangle(model: &mut ogeom_topo::Model) -> ogeom_topo::Shape {
    let corners = [
        Point::new(0.0, 0.0, 0.0),
        Point::new(4.0, 0.0, 0.0),
        Point::new(4.0, 3.0, 0.0),
        Point::new(0.0, 3.0, 0.0),
    ];
    ogeom_algo::make_polygon(model, &corners, true, T)
        .unwrap()
        .shape
}

/// The wire's enclosed area, by shoelace over a fine sampling.
fn area(model: &ogeom_topo::Model, wire: &ogeom_topo::Shape) -> f64 {
    let mut samples: Vec<(f64, f64, f64)> = Vec::new();
    for edge in explore(model, wire, Filter::OfType(ShapeType::Edge)).unwrap() {
        let node = model.node(&edge).unwrap();
        let data = node.data().as_edge().unwrap();
        let Some(EdgeRepr::Curve3d { curve, range, .. }) = data.curve3d() else {
            panic!("an edge without a curve");
        };
        let geometry = model.geometry().curve(*curve).unwrap().clone();
        let (a, b) = *range;
        let reversed = edge.orientation() == ogeom_topo::Orientation::Reversed;
        for i in 0..256 {
            let f = f64::from(i) / 256.0;
            let t = if reversed {
                b - (b - a) * f
            } else {
                a + (b - a) * f
            };
            let p = geometry.point_at(t, T).unwrap();
            samples.push((p.x, p.y, p.z));
        }
    }
    // The vector area: half the norm of the cross-product sum, which works
    // in whatever plane the wire lies.
    let mut sum = ogeom_math::Vector::new(0.0, 0.0, 0.0);
    for i in 0..samples.len() {
        let (p, q) = (samples[i], samples[(i + 1) % samples.len()]);
        sum += ogeom_math::Vector::new(
            p.1 * q.2 - p.2 * q.1,
            p.2 * q.0 - p.0 * q.2,
            p.0 * q.1 - p.1 * q.0,
        );
    }
    sum.magnitude() / 2.0
}

#[test]
fn an_outward_offset_with_arc_joins_grows_by_minkowski() {
    let mut model = ogeom_topo::Model::new();
    let wire = rectangle(&mut model);
    let w = 0.5;
    let result = ogeom_offset::offset_wire(&mut model, &wire, w, Join::Arc, T).unwrap();

    assert!(ogeom_algo::is_wire_closed(&model, &result.shape, T).unwrap());
    let edges = explore(&model, &result.shape, Filter::OfType(ShapeType::Edge)).unwrap();
    assert_eq!(edges.len(), 8, "four sides and four corner arcs");

    let expected = 12.0 + 14.0 * w + core::f64::consts::PI * w * w;
    let measured = area(&model, &result.shape);
    assert!(
        (measured - expected).abs() < 1e-3,
        "area {measured} against {expected}"
    );
}

#[test]
fn an_outward_offset_with_intersection_joins_is_the_bigger_rectangle() {
    let mut model = ogeom_topo::Model::new();
    let wire = rectangle(&mut model);
    let w = 0.5;
    let result = ogeom_offset::offset_wire(&mut model, &wire, w, Join::Intersection, T).unwrap();

    assert!(ogeom_algo::is_wire_closed(&model, &result.shape, T).unwrap());
    let edges = explore(&model, &result.shape, Filter::OfType(ShapeType::Edge)).unwrap();
    assert_eq!(edges.len(), 4, "the corners extend to sharp meetings");

    let expected = 5.0 * 4.0;
    let measured = area(&model, &result.shape);
    assert!(
        (measured - expected).abs() < 1e-9,
        "area {measured} against {expected}"
    );
}

#[test]
fn an_inward_offset_trims_to_the_smaller_rectangle() {
    let mut model = ogeom_topo::Model::new();
    let wire = rectangle(&mut model);
    let result = ogeom_offset::offset_wire(&mut model, &wire, -0.5, Join::Arc, T).unwrap();

    assert!(ogeom_algo::is_wire_closed(&model, &result.shape, T).unwrap());
    let edges = explore(&model, &result.shape, Filter::OfType(ShapeType::Edge)).unwrap();
    assert_eq!(edges.len(), 4, "inward corners trim rather than join");

    let expected = 3.0 * 2.0;
    let measured = area(&model, &result.shape);
    assert!(
        (measured - expected).abs() < 1e-9,
        "area {measured} against {expected}"
    );
}

#[test]
fn offsetting_the_offset_composes_like_one_bigger_offset() {
    // The second pass exercises arc pieces and tangent-continuous corners:
    // a rounded rectangle's sides meet its corner arcs with no gap at all.
    let mut model = ogeom_topo::Model::new();
    let wire = rectangle(&mut model);
    let first = ogeom_offset::offset_wire(&mut model, &wire, 0.5, Join::Arc, T).unwrap();
    let second = ogeom_offset::offset_wire(&mut model, &first.shape, 0.5, Join::Arc, T).unwrap();

    assert!(ogeom_algo::is_wire_closed(&model, &second.shape, T).unwrap());
    let expected = 12.0 + 14.0 * 1.0 + core::f64::consts::PI;
    let measured = area(&model, &second.shape);
    assert!(
        (measured - expected).abs() < 1e-3,
        "area {measured} against {expected}"
    );
}

#[test]
fn an_offset_that_consumes_the_wire_is_refused() {
    let mut model = ogeom_topo::Model::new();
    let wire = rectangle(&mut model);
    assert!(ogeom_offset::offset_wire(&mut model, &wire, -1.6, Join::Arc, T).is_err());
}

#[test]
fn history_reports_the_edit_edge_by_edge() {
    let mut model = ogeom_topo::Model::new();
    let wire = rectangle(&mut model);
    let inputs = explore(&model, &wire, Filter::OfType(ShapeType::Edge)).unwrap();
    let result = ogeom_offset::offset_wire(&mut model, &wire, 0.5, Join::Arc, T).unwrap();
    for edge in &inputs {
        assert_eq!(
            result.history.modified(edge).len(),
            1,
            "every side moved to exactly one offset side"
        );
    }
    assert_eq!(result.history.modified(&wire).len(), 1);
}

/// The wire's total enclosed area works for compounds too: sum per wire.
fn area_of_all(model: &ogeom_topo::Model, shape: &ogeom_topo::Shape) -> (usize, f64) {
    let wires = if model.kind_of(shape).unwrap() == ogeom_topo::ShapeType::Wire {
        vec![shape.clone()]
    } else {
        explore(model, shape, Filter::OfType(ogeom_topo::ShapeType::Wire)).unwrap()
    };
    let total = wires.iter().map(|w| area(model, w)).sum();
    (wires.len(), total)
}

#[test]
fn an_open_path_offsets_into_its_rounded_outline() {
    let mut model = ogeom_topo::Model::new();
    let path = ogeom_algo::make_polygon(
        &mut model,
        &[Point::new(0.0, 0.0, 0.0), Point::new(6.0, 0.0, 0.0)],
        false,
        T,
    )
    .unwrap()
    .shape;
    let w = 0.5;
    let result = ogeom_offset::offset_wire(&mut model, &path, w, Join::Arc, T).unwrap();
    assert!(ogeom_algo::is_wire_closed(&model, &result.shape, T).unwrap());
    let expected = 2.0 * w * 6.0 + core::f64::consts::PI * w * w;
    let measured = area(&model, &result.shape);
    assert!(
        (measured - expected).abs() < 1e-3,
        "rounded outline area {measured} against {expected}"
    );
}

#[test]
fn an_open_path_offsets_into_its_square_outline() {
    let mut model = ogeom_topo::Model::new();
    let path = ogeom_algo::make_polygon(
        &mut model,
        &[Point::new(0.0, 0.0, 0.0), Point::new(6.0, 0.0, 0.0)],
        false,
        T,
    )
    .unwrap()
    .shape;
    let w = 0.5;
    let result = ogeom_offset::offset_wire(&mut model, &path, w, Join::Intersection, T).unwrap();
    assert!(ogeom_algo::is_wire_closed(&model, &result.shape, T).unwrap());
    let expected = 2.0 * w * (6.0 + 2.0 * w);
    let measured = area(&model, &result.shape);
    assert!(
        (measured - expected).abs() < 1e-9,
        "square outline area {measured} against {expected}"
    );
}

#[test]
fn a_collapsing_inward_offset_resolves_into_its_islands() {
    // A dumbbell: two 4-squares joined by a thin neck. Offsetting inward
    // past the neck's half-width severs it, and the survivors are two loops.
    let mut model = ogeom_topo::Model::new();
    let outline = [
        Point::new(0.0, 0.0, 0.0),
        Point::new(4.0, 0.0, 0.0),
        Point::new(4.0, 1.5, 0.0),
        Point::new(5.0, 1.5, 0.0),
        Point::new(5.0, 0.0, 0.0),
        Point::new(9.0, 0.0, 0.0),
        Point::new(9.0, 4.0, 0.0),
        Point::new(5.0, 4.0, 0.0),
        Point::new(5.0, 2.5, 0.0),
        Point::new(4.0, 2.5, 0.0),
        Point::new(4.0, 4.0, 0.0),
        Point::new(0.0, 4.0, 0.0),
    ];
    let wire = ogeom_algo::make_polygon(&mut model, &outline, true, T)
        .unwrap()
        .shape;
    let result = ogeom_offset::offset_wire(&mut model, &wire, -0.8, Join::Arc, T).unwrap();
    let (loops, total) = area_of_all(&model, &result.shape);
    assert_eq!(loops, 2, "the severed neck leaves two islands");
    assert!(
        total > 9.0 && total < 13.0,
        "island area sum {total} within the plausible band"
    );
}

/// A wide arc closed by two chords meeting below it, off to one side. The
/// inward offset trims the arc's offset at its two ends by different
/// angles, so the middle of what is left falls between any fixed sampling
/// of the source arc, where a chord of that sampling lies closer to it
/// than the offset; it is still a full offset from the arc and survives.
#[test]
fn an_inward_offset_keeps_the_offset_of_a_wide_arc() {
    use ogeom_geom::{CircleCurve, Curve, LineCurve};
    use ogeom_math::{Circle, Frame};
    let mut model = ogeom_topo::Model::new();
    let (r, a0, a1) = (100.0_f64, 0.05_f64, 3.0_f64);
    let on_arc = |a: f64| Point::new(r * a.cos(), r * a.sin(), 0.0);
    let (p, q, below) = (on_arc(a0), on_arc(a1), Point::new(90.0, -20.0, 0.0));
    let [vp, vq, vb] = [p, q, below].map(|x| ogeom_algo::make_vertex(&mut model, x).shape);
    let arc = Curve::Circle(CircleCurve::new(Circle::new(Frame::WORLD, r, T).unwrap()));
    let arc = ogeom_algo::make_edge_between(&mut model, arc, (a0, a1), &vp, &vq, T)
        .unwrap()
        .shape;
    let mut chord = |from: Point, to: Point, va: &ogeom_topo::Shape, vb: &ogeom_topo::Shape| {
        let line = Curve::Line(LineCurve::segment(from, to, T).unwrap());
        let domain = line.domain();
        ogeom_algo::make_edge_between(&mut model, line, domain, va, vb, T)
            .unwrap()
            .shape
    };
    let down = chord(q, below, &vq, &vb);
    let up = chord(below, p, &vb, &vp);
    let wire = ogeom_algo::make_wire(&mut model, &[arc, down, up], T)
        .unwrap()
        .shape;

    let d = 1.0;
    let result = ogeom_offset::offset_wire(&mut model, &wire, -d, Join::Arc, T).unwrap();
    assert_eq!(model.kind_of(&result.shape).unwrap(), ShapeType::Wire);
    let edges = explore(&model, &result.shape, Filter::OfType(ShapeType::Edge)).unwrap();
    assert_eq!(
        edges.len(),
        3,
        "the arc's offset and the two chords' offsets"
    );
    let radii: Vec<f64> = edges
        .iter()
        .filter_map(|e| {
            let data = model.node(e)?.data().as_edge()?;
            let Some(EdgeRepr::Curve3d { curve, .. }) = data.curve3d() else {
                return None;
            };
            match model.geometry().curve(*curve)? {
                Curve::Circle(c) => Some(c.circle().radius()),
                _ => None,
            }
        })
        .collect();
    assert_eq!(radii.len(), 1, "one arc: {radii:?}");
    assert!((radii[0] - (r - d)).abs() < 1e-9, "{radii:?}");
}

/// A circular arc with radial ends and a return inscribed in the smaller
/// disc. Its narrowest gap exceeds twice the offset, so no edge disappears.
#[test]
fn a_thin_band_offsets_on_the_same_side_in_either_walk() {
    use core::f64::consts::PI;
    use ogeom_geom::{CircleCurve, Curve};
    use ogeom_math::{Circle, Direction, Frame, Vector};

    let tilted = Frame::about(
        Point::new(30_000.0, -40_000.0, 50_000.0),
        Direction::new(Vector::new(2.0, -3.0, 4.0), T).unwrap(),
    );
    for frame in [Frame::WORLD, tilted] {
        let at = |r: f64, a: f64| frame.to_world(Point::new(r * a.cos(), r * a.sin(), 0.0));
        for (outer, inner, sweep) in [(10.0, 9.995, PI), (10.0, 9.99, PI), (1000.0, 999.99, 0.5)] {
            let mut model = ogeom_topo::Model::new();
            let mut points = vec![at(outer, sweep)];
            points.extend(
                (0..=64)
                    .rev()
                    .map(|i| at(inner, sweep * f64::from(i) / 64.0)),
            );
            points.push(at(outer, 0.0));
            let path = ogeom_algo::make_polygon(&mut model, &points, false, T).unwrap();
            let mut edges = model.ordered_children_of(&path.shape).unwrap();
            let (end, _) = ogeom_algo::edge_vertices(&model, &edges[0])
                .unwrap()
                .unwrap();
            let (_, start) = ogeom_algo::edge_vertices(&model, edges.last().unwrap())
                .unwrap()
                .unwrap();
            let circle = Curve::Circle(CircleCurve::new(Circle::new(frame, outer, T).unwrap()));
            let arc =
                ogeom_algo::make_edge_between(&mut model, circle, (0.0, sweep), &start, &end, T)
                    .unwrap()
                    .shape;
            edges.push(arc.clone());
            let wire = ogeom_algo::make_wire(&mut model, &edges, T).unwrap().shape;
            for source in [&wire, &wire.reversed()] {
                assert!(ogeom_algo::check(&model, source, T).unwrap().is_valid());
                for (d, join) in [(0.001, Join::Arc), (-0.001, Join::Intersection)] {
                    let result = ogeom_offset::offset_wire(&mut model, source, d, join, T).unwrap();
                    assert_eq!(model.kind_of(&result.shape).unwrap(), ShapeType::Wire);
                    assert!(ogeom_algo::is_wire_closed(&model, &result.shape, T).unwrap());
                    let diagnosis = ogeom_algo::check(&model, &result.shape, T).unwrap();
                    assert!(diagnosis.is_valid(), "{diagnosis}");
                    assert_eq!(
                        result.history.modified(source),
                        std::slice::from_ref(&result.shape)
                    );
                    let image = |e| {
                        let moved = result.history.modified(e);
                        assert_eq!(moved.len(), 1);
                        ogeom_algo::placed_edge_curve(&model, &moved[0], T)
                            .unwrap()
                            .unwrap()
                    };
                    let (Curve::Circle(c), (lo, hi)) = image(&arc) else {
                        panic!("the outer arc must remain circular");
                    };
                    // Concentric arc and parallel lines, within the model's point tolerance.
                    assert!(c.circle().centre().distance(frame.origin()) < T.confusion());
                    let radius = c.circle().radius();
                    assert!(
                        (radius - (outer + d)).abs() < T.confusion(),
                        "R{outer} over R{inner}: {d} gave R{radius}"
                    );
                    let crown = c.point_at(f64::midpoint(lo, hi), T).unwrap();
                    assert!(crown.distance(at(outer + d, sweep / 2.0)) < T.confusion());
                    // The points follow the positive walk even when the wire is reversed.
                    for (edge, pair) in edges.iter().zip(points.windows(2)) {
                        let (Curve::Line(line), (a, b)) = image(edge) else {
                            panic!("a straight side must remain straight");
                        };
                        let tangent = pair[1] - pair[0];
                        let out = tangent.cross(frame.z().vector()) / tangent.magnitude();
                        for t in [a, b] {
                            let p = line.point_at(t, T).unwrap();
                            let step = (p - pair[0]).dot(out);
                            assert!((step - d).abs() < T.confusion(), "{step} against {d}");
                        }
                    }
                }
            }
        }
    }
}

/// Two 10-squares joined by a 4-wide neck of height `neck` centred on
/// y = 5, as one counter-clockwise polygon.
fn two_squares(model: &mut ogeom_topo::Model, neck: f64) -> (ogeom_topo::Shape, Vec<Point>) {
    let (lo, hi) = (5.0 - neck / 2.0, 5.0 + neck / 2.0);
    let outline: Vec<Point> = [
        (0.0, 0.0),
        (10.0, 0.0),
        (10.0, lo),
        (14.0, lo),
        (14.0, 0.0),
        (24.0, 0.0),
        (24.0, 10.0),
        (14.0, 10.0),
        (14.0, hi),
        (10.0, hi),
        (10.0, 10.0),
        (0.0, 10.0),
    ]
    .iter()
    .map(|&(x, y)| Point::new(x, y, 0.0))
    .collect();
    let wire = ogeom_algo::make_polygon(model, &outline, true, T)
        .unwrap()
        .shape;
    (wire, outline)
}

/// The largest departure of the result from the offset's definition, over
/// a fine sampling of every result edge. With arc joins every point stands
/// exactly `distance` off the polygon. With intersection joins a mitred
/// corner stands farther off, so every point must be at least `distance`
/// off the polygon and exactly `distance` off the line of one of its sides.
fn worst_distance_error(
    model: &ogeom_topo::Model,
    shape: &ogeom_topo::Shape,
    polygon: &[Point],
    distance: f64,
    join: Join,
) -> f64 {
    let sides: Vec<(Point, Point)> = (0..polygon.len())
        .map(|i| (polygon[i], polygon[(i + 1) % polygon.len()]))
        .collect();
    let to_polygon = |p: Point| -> f64 {
        sides
            .iter()
            .map(|&(a, b)| {
                let d = b - a;
                let t = ((p - a).dot(d) / d.dot(d)).clamp(0.0, 1.0);
                p.distance(a + d * t)
            })
            .fold(f64::INFINITY, f64::min)
    };
    let off_a_line = |p: Point| -> f64 {
        sides
            .iter()
            .map(|&(a, b)| {
                let d = (b - a) / (b - a).magnitude();
                ((p - a).cross(d).magnitude() - distance).abs()
            })
            .fold(f64::INFINITY, f64::min)
    };
    let mut worst = 0.0_f64;
    for edge in explore(model, shape, Filter::OfType(ShapeType::Edge)).unwrap() {
        let data = model.node(&edge).unwrap().data().as_edge().unwrap();
        let Some(EdgeRepr::Curve3d { curve, range, .. }) = data.curve3d() else {
            panic!("an edge without a curve");
        };
        let geometry = model.geometry().curve(*curve).unwrap().clone();
        for i in 0..=64 {
            let t = range.0 + (range.1 - range.0) * f64::from(i) / 64.0;
            let p = geometry.point_at(t, T).unwrap();
            let error = match join {
                Join::Arc => (to_polygon(p) - distance).abs(),
                Join::Intersection => (distance - to_polygon(p)).max(0.0).max(off_a_line(p)),
            };
            worst = worst.max(error);
        }
    }
    worst
}

/// The walls' inward offsets pass each other inside the neck, and the
/// pieces that survive on either side of it share a line with a piece of
/// the next wall: the shared stretch is one boundary, and the neck closes.
#[test]
fn an_inward_offset_through_a_neck_merges_the_pieces_on_one_line() {
    let d = 1.5;
    // The two arc joins at the neck's mouth leave a lens past x = 10 - d,
    // between the circles of radius d about (10, 5 -+ 1); each half is
    // the integral of d - sqrt(d^2 - u^2) over u in [0, 1].
    let half_lens = d - 0.5 * (d * d - 1.0_f64).sqrt() - 0.5 * d * d * (1.0 / d).asin();
    for (join, island) in [
        (Join::Intersection, 49.0),
        (Join::Arc, 49.0 + 2.0 * half_lens),
    ] {
        let mut model = ogeom_topo::Model::new();
        let (wire, outline) = two_squares(&mut model, 2.0);
        let result = ogeom_offset::offset_wire(&mut model, &wire, -d, join, T)
            .unwrap_or_else(|e| panic!("{join:?}: {e}"));
        let (loops, total) = area_of_all(&model, &result.shape);
        assert_eq!(loops, 2, "{join:?}: the neck closes into two islands");
        assert!(
            (total - 2.0 * island).abs() < 1e-3,
            "{join:?}: area {total} against {}",
            2.0 * island
        );
        let worst = worst_distance_error(&model, &result.shape, &outline, d, join);
        assert!(worst < 1e-9, "{join:?}: distance off by {worst}");
    }
}

/// A neck exactly twice the offset wide: its two walls' offsets meet on
/// the centre line running opposite ways, a sliver with no inside, and
/// the islands are what is left.
#[test]
fn an_inward_offset_drops_a_neck_that_closes_exactly() {
    let d = 1.5;
    // The arc joins at the mouth are quarter circles about (10, 5 -+ d),
    // touching on the centre line; the lens they leave past x = 10 - d is
    // the square of side d less its quarter disc, twice.
    let lens = 2.0 * d * d * (1.0 - core::f64::consts::FRAC_PI_4);
    for (join, island) in [(Join::Intersection, 49.0), (Join::Arc, 49.0 + lens)] {
        let mut model = ogeom_topo::Model::new();
        let (wire, outline) = two_squares(&mut model, 2.0 * d);
        let result = ogeom_offset::offset_wire(&mut model, &wire, -d, join, T)
            .unwrap_or_else(|e| panic!("{join:?}: {e}"));
        let (loops, total) = area_of_all(&model, &result.shape);
        assert_eq!(loops, 2, "{join:?}: the closed neck leaves two islands");
        assert!(
            (total - 2.0 * island).abs() < 1e-3,
            "{join:?}: area {total} against {}",
            2.0 * island
        );
        let worst = worst_distance_error(&model, &result.shape, &outline, d, join);
        assert!(worst < 1e-9, "{join:?}: distance off by {worst}");
    }
}

/// A D: the chord x = 0 from (0, -5) to (0, 5) closed by the half circle
/// of radius 5 through (5, 0). Offset out by 1 with sharp corners, the
/// chord's line x = -1 and the circle of radius 6 are extended to their
/// meeting at (-1, ±√35): the disc of radius 6 less its segment beyond
/// x = -1, area 36π − (36 acos(1/6) − √35).
#[test]
fn an_intersection_join_carries_an_arc_on_to_its_meeting() {
    use ogeom_geom::{CircleCurve, Curve, LineCurve};
    use ogeom_math::{Circle, Frame};
    let mut model = ogeom_topo::Model::new();
    let (top, bottom) = (Point::new(0.0, 5.0, 0.0), Point::new(0.0, -5.0, 0.0));
    let [vt, vb] = [top, bottom].map(|x| ogeom_algo::make_vertex(&mut model, x).shape);
    let circle = Curve::Circle(CircleCurve::new(Circle::new(Frame::WORLD, 5.0, T).unwrap()));
    let half = core::f64::consts::FRAC_PI_2;
    let arc = ogeom_algo::make_edge_between(&mut model, circle, (-half, half), &vb, &vt, T)
        .unwrap()
        .shape;
    let line = Curve::Line(LineCurve::segment(top, bottom, T).unwrap());
    let domain = line.domain();
    let chord = ogeom_algo::make_edge_between(&mut model, line, domain, &vt, &vb, T)
        .unwrap()
        .shape;
    let wire = ogeom_algo::make_wire(&mut model, &[arc, chord], T)
        .unwrap()
        .shape;

    let result = ogeom_offset::offset_wire(&mut model, &wire, 1.0, Join::Intersection, T)
        .unwrap()
        .shape;
    let mut corners = 0;
    for v in explore(&model, &result, Filter::OfType(ShapeType::Vertex)).unwrap() {
        let at = model.node(&v).unwrap().data().as_vertex().unwrap().point;
        let at = v.transform(model.datums()).unwrap().apply(at);
        if (at.x + 1.0).abs() < 1e-9 && (at.y.abs() - 35.0_f64.sqrt()).abs() < 1e-9 {
            corners += 1;
        }
    }
    assert!(corners >= 2, "the two meetings at (-1, ±√35)");
    let faces = ogeom_algo::faces_from_planar_wires(
        &mut model,
        ogeom_math::Plane::XY,
        std::slice::from_ref(&result),
        T,
    )
    .unwrap()
    .faces;
    let measured =
        ogeom_algo::surface_properties(&model, &faces[0], ogeom_mesh::Deflection::default(), T)
            .unwrap()
            .mass;
    let want = 36.0f64.mul_add(
        core::f64::consts::PI,
        -36.0f64.mul_add((1.0f64 / 6.0).acos(), -35.0f64.sqrt()),
    );
    assert!(
        (measured - want).abs() < 1e-6,
        "area {measured}, want {want}"
    );
}
