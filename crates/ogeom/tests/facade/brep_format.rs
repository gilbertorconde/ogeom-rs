//! The `.brep` interchange format: what the writer emits, the reader
//! returns, and a file written by hand from the specification reads as the
//! shape it describes.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom::core::Tolerances;
use ogeom::math::{Direction, Frame, Point};
use ogeom::mesh::Deflection;
use ogeom::topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

fn volume(model: &Model, shape: &Shape) -> f64 {
    ogeom::algo::volume_properties(model, shape, Deflection::default(), T)
        .unwrap()
        .mass
}

fn counts(model: &Model, shape: &Shape) -> (usize, usize, usize, usize) {
    (
        explore_unique(model, shape, ShapeType::Vertex)
            .unwrap()
            .len(),
        explore_unique(model, shape, ShapeType::Edge).unwrap().len(),
        explore_unique(model, shape, ShapeType::Face).unwrap().len(),
        explore_unique(model, shape, ShapeType::Solid)
            .unwrap()
            .len(),
    )
}

#[test]
fn a_drilled_block_survives_the_round_trip() {
    let mut model = Model::new();
    let block = ogeom::algo::make_box(&mut model, Frame::WORLD, (40.0, 30.0, 12.0), T)
        .unwrap()
        .shape;
    let bore = ogeom::algo::make_cylinder(
        &mut model,
        Frame::new(Point::new(30.0, 15.0, -1.0), Direction::Z, Direction::X, T).unwrap(),
        4.0,
        14.0,
        T,
    )
    .unwrap()
    .shape;
    let part = ogeom::boolean::cut(&mut model, &block, &bore, T)
        .unwrap()
        .shape;

    let text = ogeom::io::brep::write(&model, &part, T).unwrap();
    assert!(
        text.starts_with("DBRep_DrawableShape"),
        "the file says what it is"
    );

    let (back, shape) = ogeom::io::brep::read(&text, T).unwrap();
    assert_eq!(
        counts(&back, &shape),
        counts(&model, &part),
        "every vertex, edge, face and solid comes back"
    );
    let (was, now) = (volume(&model, &part), volume(&back, &shape));
    assert!(
        (now - was).abs() < was * 1e-9,
        "and it is the same solid: {now} against {was}"
    );

    // And the text is a fixed point: write, read, write again, and the bytes
    // are identical, so the format carries everything the reader put back and
    // the reader takes everything the format carries.
    let again = ogeom::io::brep::write(&back, &shape, T).unwrap();
    assert_eq!(again, text, "the text is a fixed point");
}

/// The edge records of a file: whether each states that its curves agree at
/// each parameter and that they share their range, and the signs its
/// vertices are listed with.
fn edge_records(text: &str) -> Vec<(String, String)> {
    let mut lines = text.lines().skip_while(|line| !line.starts_with("TShapes"));
    let mut found = Vec::new();
    while let Some(line) = lines.next() {
        if line.trim() != "Ed" {
            continue;
        }
        let head = lines.next().unwrap();
        let flags: Vec<&str> = head.split_whitespace().skip(1).take(2).collect();
        let ends = lines.find(|line| line.trim_end().ends_with('*')).unwrap();
        let signs = ends
            .split_whitespace()
            .filter_map(|word| word.chars().next())
            .filter(|sign| "+-ie".contains(*sign))
            .collect();
        found.push((flags.join(" "), signs));
    }
    found
}

/// Every edge record states its start forward and its end reversed, and that
/// its curves agree, on shapes from each kind of builder: a primitive, a
/// boolean, a blend, and a ball, whose poles are edges with no length.
#[test]
fn an_edge_is_written_from_its_start_to_its_end() {
    let mut model = Model::new();
    let block = ogeom::algo::make_box(&mut model, Frame::WORLD, (40.0, 30.0, 12.0), T)
        .unwrap()
        .shape;
    let bore = ogeom::algo::make_cylinder(
        &mut model,
        Frame::new(Point::new(30.0, 15.0, -1.0), Direction::Z, Direction::X, T).unwrap(),
        4.0,
        14.0,
        T,
    )
    .unwrap()
    .shape;
    let drilled = ogeom::boolean::cut(&mut model, &block, &bore, T)
        .unwrap()
        .shape;
    let edge = explore_unique(&model, &drilled, ShapeType::Edge).unwrap()[0].clone();
    let rounded = ogeom::fillet::BlendRequest::new()
        .round([edge], 2.0)
        .build(&mut model, &drilled, T)
        .unwrap()
        .shape;
    let ball = ogeom::algo::make_sphere(&mut model, Frame::WORLD, 5.0, T)
        .unwrap()
        .shape;

    for (name, shape) in [
        ("a block", &block),
        ("a drilled block", &drilled),
        ("a rounded block", &rounded),
        ("a ball", &ball),
    ] {
        let text = ogeom::io::brep::write(&model, shape, T).unwrap();
        let records = edge_records(&text);
        assert_eq!(
            records.len(),
            explore_unique(&model, shape, ShapeType::Edge)
                .unwrap()
                .iter()
                .map(Shape::node)
                .collect::<ogeom::core::FastSet<_>>()
                .len(),
            "{name}: one record per edge"
        );
        for (flags, signs) in &records {
            assert_eq!(signs, "+-", "{name}: an edge's start, then its end");
            assert_eq!(
                flags, "1 1",
                "{name}: its curves agree, and the file says so"
            );
        }
    }
}

/// How far apart the curves of any edge under `shape` run, each read at one
/// parameter over the range of the curve in space, as the format has them
/// read, and how many charts were read so. A chart over a range of its own
/// fails outright.
fn apart_at_one_parameter(model: &Model, shape: &Shape, tol: Tolerances) -> (f64, usize) {
    use ogeom::geom::{Curve2d as _, Curve3d as _, Surface as _};
    use ogeom::topo::EdgeRepr;
    let (mut worst, mut charts) = (0.0_f64, 0);
    for edge in explore_unique(model, shape, ShapeType::Edge).unwrap() {
        let data = model.node(&edge).unwrap().data().as_edge().unwrap().clone();
        let Some(EdgeRepr::Curve3d { curve, range, .. }) = data.curve3d() else {
            continue;
        };
        let space = model.geometry().curve(*curve).unwrap();
        for representation in &data.representations {
            let (sides, own, surface) = match representation {
                EdgeRepr::PCurve {
                    curve,
                    range,
                    surface,
                    ..
                } => (vec![*curve], *range, *surface),
                EdgeRepr::Seam {
                    forward,
                    reversed,
                    range,
                    surface,
                    ..
                } => (vec![*forward, *reversed], *range, *surface),
                _ => continue,
            };
            assert!(
                tol.same_parameter(own.0, range.0) && tol.same_parameter(own.1, range.1),
                "a chart over {own:?} on a curve over {range:?}"
            );
            let on = model.geometry().surface(surface).unwrap();
            for side in sides {
                charts += 1;
                let chart = model.geometry().pcurve(side).unwrap();
                for k in 0..=10 {
                    let t = (range.1 - range.0).mul_add(f64::from(k) / 10.0, range.0);
                    let uv = chart.point_at(t, tol).unwrap();
                    let lifted = on.point_at(uv.x, uv.y, tol).unwrap();
                    worst = worst.max(lifted.distance(space.point_at(t, tol).unwrap()));
                }
            }
        }
    }
    (worst, charts)
}

/// A sphere's seam is charted a quarter turn on from its curve, and a
/// cone's by its height, not its slant. The file states both over their
/// curve's own range, so each edge read back holds together at one
/// parameter, and the solid read back has the closed form's volume.
#[test]
fn charts_are_written_over_the_range_of_their_edge_s_curve() {
    use core::f64::consts::PI;
    let mut model = Model::new();
    let ball = ogeom::algo::make_sphere(&mut model, Frame::WORLD, 5.0, T)
        .unwrap()
        .shape;
    let cone = ogeom::algo::make_cone(&mut model, Frame::WORLD, 5.0, 0.0, 6.0, T)
        .unwrap()
        .shape;
    let frustum = ogeom::algo::make_cone(&mut model, Frame::WORLD, 5.0, 2.0, 6.0, T)
        .unwrap()
        .shape;
    let block = ogeom::algo::make_box(&mut model, Frame::WORLD, (10.0, 10.0, 10.0), T)
        .unwrap()
        .shape;
    // The block's corner is the ball's centre: it takes an eighth away.
    let bitten = ogeom::boolean::cut(&mut model, &ball, &block, T)
        .unwrap()
        .shape;
    let sphere = 4.0 / 3.0 * PI * 125.0;

    for (name, shape, exact) in [
        ("a ball", &ball, sphere),
        ("a cone", &cone, PI * 6.0 / 3.0 * 25.0),
        ("a frustum", &frustum, PI * 6.0 / 3.0 * (25.0 + 10.0 + 4.0)),
        ("a ball less an eighth", &bitten, sphere * 7.0 / 8.0),
    ] {
        let text = ogeom::io::brep::write(&model, shape, T).unwrap();
        for (flags, signs) in edge_records(&text) {
            assert_eq!((flags.as_str(), signs.as_str()), ("1 1", "+-"), "{name}");
        }
        let (back, read) = ogeom::io::brep::read(&text, T).unwrap();
        let (apart, charts) = apart_at_one_parameter(&back, &read, T);
        assert!(charts > 0, "{name}: it has charts to hold together");
        // Every shape here is analytic, so its curves meet and its volume is
        // the formula's to rounding: a hundred times and more what either
        // measures, and far below the confusion.
        assert!(apart < 1e-12, "{name}: its curves are {apart} apart");
        let now = volume(&back, &read);
        assert!(
            (now - exact).abs() < exact * 1e-12,
            "{name}: {now} for {exact}"
        );
        let again = ogeom::io::brep::write(&back, &read, T).unwrap();
        let (twice, reread) = ogeom::io::brep::read(&again, T).unwrap();
        assert_eq!(
            ogeom::io::brep::write(&twice, &reread, T).unwrap(),
            again,
            "{name}: the text is a fixed point"
        );
    }
}

/// A cone in metres that narrows by three microns over six millimetres:
/// its slant is longer than its height by three quarters of a nanometre,
/// past the metre's confusion though within a parameter's. The chart is
/// written over the slant all the same, and the seam holds together to
/// the confusion of the unit.
#[test]
fn a_chart_s_range_is_told_from_its_curve_s_in_the_model_s_unit() {
    let metres = Tolerances::metres();
    let mut model = Model::with_tolerances(metres);
    let cone = ogeom::algo::make_cone(&mut model, Frame::WORLD, 5e-3, 4.997e-3, 6e-3, metres)
        .unwrap()
        .shape;
    let text = ogeom::io::brep::write(&model, &cone, metres).unwrap();
    let (back, read) = ogeom::io::brep::read(&text, metres).unwrap();
    let (apart, charts) = apart_at_one_parameter(&back, &read, metres);
    assert!(charts > 0, "the cone has charts to hold together");
    assert!(apart < metres.confusion(), "its curves are {apart} apart");
}

/// An ellipse's parameter does not move within its record, so a chart
/// drawn half a turn on from its edge's curve keeps its own range. The
/// edge then says that its ranges are not shared and that its curves do
/// not agree at one parameter, rather than claim what the file does not
/// hold, and the face reads back as it was written.
#[test]
fn a_chart_no_record_states_over_its_curve_s_range_says_so() {
    use core::f64::consts::{PI, TAU};
    use ogeom::geom::{Ellipse2d, EllipseCurve, Line2d, LineCurve, PlaneSurface};
    use ogeom::math::{Axis, Direction2, Ellipse, Ellipse2, Frame2, Plane, Point2};
    use ogeom::topo::{EdgeData, EdgeRepr, FaceData, Location};
    let mut model = Model::new();
    let curve = EllipseCurve::new(Ellipse::new(Frame::WORLD, 10.0, 5.0, T).unwrap());
    let half_on = Frame2::from_axes(
        Point2::new(0.0, 0.0),
        Direction2::new(ogeom::math::Vector2::new(-1.0, 0.0), T).unwrap(),
        Direction2::new(ogeom::math::Vector2::new(0.0, -1.0), T).unwrap(),
        T,
    )
    .unwrap();
    let chart = Ellipse2d::new(Ellipse2::new(half_on, 10.0, 5.0, T).unwrap());
    let geometry = model.geometry_mut();
    let curve = geometry.add_curve(curve.into());
    let chart = geometry.add_pcurve(chart.into());
    let diameter = geometry
        .add_curve(LineCurve::new(Axis::new(Point::new(-10.0, 0.0, 0.0), Direction::X)).into());
    let diameter_chart = geometry.add_pcurve(
        Line2d::segment(Point2::new(-10.0, 0.0), Point2::new(10.0, 0.0), T)
            .unwrap()
            .into(),
    );
    let surface = geometry.add_surface(PlaneSurface::new(Plane::XY).into());
    let mut data = EdgeData::new_in(T);
    data.add(EdgeRepr::Curve3d {
        curve,
        range: (0.0, PI),
        location: Location::identity(),
    });
    data.add(EdgeRepr::PCurve {
        curve: chart,
        range: (PI, TAU),
        surface,
        location: Location::identity(),
    });
    let start = model.add_point(Point::new(10.0, 0.0, 0.0));
    let end = model.add_point(Point::new(-10.0, 0.0, 0.0));
    let arc = model.add_edge(data, &[start.clone(), end.clone()]).unwrap();
    // The diameter closes the half ellipse, its chart over its own range.
    let mut data = EdgeData::new_in(T);
    data.add(EdgeRepr::Curve3d {
        curve: diameter,
        range: (0.0, 20.0),
        location: Location::identity(),
    });
    data.add(EdgeRepr::PCurve {
        curve: diameter_chart,
        range: (0.0, 20.0),
        surface,
        location: Location::identity(),
    });
    let diameter = model.add_edge(data, &[end, start]).unwrap();
    let wire = model.add_wire(&[arc, diameter]).unwrap();
    let face = model
        .add_face(FaceData::new_in(surface, Location::identity(), T), &[wire])
        .unwrap();

    let text = ogeom::io::brep::write(&model, &face, T).unwrap();
    let flags: Vec<_> = edge_records(&text).into_iter().map(|(f, _)| f).collect();
    assert_eq!(flags, ["0 0", "1 1"], "the arc, then the diameter");
    let (back, read) = ogeom::io::brep::read(&text, T).unwrap();
    assert_eq!(ogeom::io::brep::write(&back, &read, T).unwrap(), text);
}

/// An edge on the plane `z = 0` with `curve` over `range` in space and
/// `chart` over `chart_range`, bounded by `ends`.
fn edge_on_the_plane(
    model: &mut Model,
    curve: ogeom::geom::Curve,
    range: (f64, f64),
    chart: ogeom::geom::PlanarCurve,
    chart_range: (f64, f64),
    ends: &[Shape],
) -> Shape {
    use ogeom::geom::PlaneSurface;
    use ogeom::math::Plane;
    use ogeom::topo::{EdgeData, EdgeRepr, Location};
    let geometry = model.geometry_mut();
    let curve = geometry.add_curve(curve);
    let chart = geometry.add_pcurve(chart);
    let surface = geometry.add_surface(PlaneSurface::new(Plane::XY).into());
    let mut data = EdgeData::new_in(T);
    data.add(EdgeRepr::Curve3d {
        curve,
        range,
        location: Location::identity(),
    });
    data.add(EdgeRepr::PCurve {
        curve: chart,
        range: chart_range,
        surface,
        location: Location::identity(),
    });
    model.add_edge(data, ends).unwrap()
}

/// A degree-one spline passes through each control point at its knot. One
/// with a knot at every half from nought to eight, its points on the line
/// but `(0.5, 0.3)`, meets the line `y = 0` at every whole number and is
/// 0.3 off it at a half: the file must leave that edge for the reader to
/// measure. A cubic whose points stand at its knots' averages along the
/// line is the line at every parameter, and the file says so.
#[test]
fn an_edge_s_curves_are_said_to_agree_only_where_shown_to() {
    use ogeom::geom::{BSpline2d, LineCurve};
    use ogeom::math::{Axis, KnotVector, Point2};
    let mut model = Model::new();
    let line = || LineCurve::new(Axis::new(Point::ORIGIN, Direction::X)).into();
    let mut knots = vec![0.0, 0.0];
    knots.extend((1..16).map(|k| f64::from(k) * 0.5));
    knots.extend([8.0, 8.0]);
    let mut points: Vec<Point2> = (0..=16)
        .map(|k| Point2::new(f64::from(k) * 0.5, 0.0))
        .collect();
    points[1] = Point2::new(0.5, 0.3);
    let off = BSpline2d::new(KnotVector::new(knots, 1).unwrap(), points, T).unwrap();
    let start = model.add_point(Point::ORIGIN);
    let end = model.add_point(Point::new(8.0, 0.0, 0.0));
    let ends = [start, end];
    let off = edge_on_the_plane(
        &mut model,
        line(),
        (0.0, 8.0),
        off.into(),
        (0.0, 8.0),
        &ends,
    );

    let knots = vec![0.0, 0.0, 0.0, 0.0, 2.0, 5.0, 8.0, 8.0, 8.0, 8.0];
    let averages: Vec<Point2> = (0..6)
        .map(|i| Point2::new(knots[i + 1..=i + 3].iter().sum::<f64>() / 3.0, 0.0))
        .collect();
    let cubic = BSpline2d::new(KnotVector::new(knots, 3).unwrap(), averages, T).unwrap();
    let on = edge_on_the_plane(
        &mut model,
        line(),
        (0.0, 8.0),
        cubic.into(),
        (0.0, 8.0),
        &ends,
    );

    for (edge, flags) in [(off, "0 1"), (on, "1 1")] {
        let text = ogeom::io::brep::write(&model, &edge, T).unwrap();
        let records = edge_records(&text);
        assert_eq!(records.len(), 1);
        assert_eq!(records[0].0, flags);
    }
}

/// A chart over `[0, 1]` with knots `0.3` and `0.3 + 1e-12`, on a line over
/// `[1e6, 1e6 + 10]`: stretched onto the line's range the two knots land on
/// one float, and no spline has them so. The chart is written over its own
/// range, the edge saying that its ranges are not shared, as for a chart no
/// record states.
#[test]
fn a_chart_whose_stretch_does_not_build_keeps_its_own_range() {
    use ogeom::geom::{BSpline2d, LineCurve};
    use ogeom::math::{Axis, KnotVector, Point2};
    let mut model = Model::new();
    let line = LineCurve::new(Axis::new(Point::new(-1e6, 0.0, 0.0), Direction::X));
    let knots = KnotVector::new(vec![0.0, 0.0, 0.3, 0.3 + 1e-12, 1.0, 1.0], 1).unwrap();
    let chart = BSpline2d::new(
        knots,
        vec![
            Point2::new(0.0, 0.0),
            Point2::new(3.0, 0.0),
            Point2::new(3.0 + 1e-11, 0.0),
            Point2::new(10.0, 0.0),
        ],
        T,
    )
    .unwrap();
    let ends = [
        model.add_point(Point::ORIGIN),
        model.add_point(Point::new(10.0, 0.0, 0.0)),
    ];
    let edge = edge_on_the_plane(
        &mut model,
        line.into(),
        (1e6, 1e6 + 10.0),
        chart.into(),
        (0.0, 1.0),
        &ends,
    );
    let text = ogeom::io::brep::write(&model, &edge, T).unwrap();
    assert_eq!(edge_records(&text)[0].0, "0 0");
    let chart_line = text
        .lines()
        .find(|line| line.starts_with("2 "))
        .expect("the chart's line in the edge record");
    let range: Vec<f64> = chart_line
        .split_whitespace()
        .skip(4)
        .map(|word| word.parse().unwrap())
        .collect();
    assert_eq!(range, [0.0, 1.0], "the chart's own range");
}

/// Of an edge's two vertices both held forward or reversed, the start is
/// written forward and the end reversed. A vertex held internal keeps its
/// sense, and so does the vertex beside it, and a lone vertex, which no
/// order places: here the end of the edge, held reversed.
#[test]
fn a_vertex_the_order_does_not_place_keeps_its_sense() {
    use ogeom::geom::{Line2d, LineCurve};
    use ogeom::math::{Axis, Point2};
    use ogeom::topo::Orientation;
    let mut model = Model::new();
    let line = || LineCurve::new(Axis::new(Point::ORIGIN, Direction::X)).into();
    let chart = || {
        Line2d::segment(Point2::new(0.0, 0.0), Point2::new(10.0, 0.0), T)
            .unwrap()
            .into()
    };
    let start = model.add_point(Point::ORIGIN);
    let end = model.add_point(Point::new(10.0, 0.0, 0.0));
    let lone = edge_on_the_plane(
        &mut model,
        line(),
        (0.0, 10.0),
        chart(),
        (0.0, 10.0),
        &[end.oriented(Orientation::Reversed)],
    );
    let internal = edge_on_the_plane(
        &mut model,
        line(),
        (0.0, 10.0),
        chart(),
        (0.0, 10.0),
        &[start.oriented(Orientation::Internal), end],
    );
    for (edge, signs) in [(lone, "-"), (internal, "i+")] {
        let text = ogeom::io::brep::write(&model, &edge, T).unwrap();
        assert_eq!(edge_records(&text)[0].1, signs);
    }
}

#[test]
fn seams_and_poles_come_back_as_themselves() {
    // A drum and a ball: between them a cylinder with a seam, a sphere with
    // a seam and two degenerate poles, two planes, and circular edges. The
    // format has to carry all of it, including the edges that are points.
    let mut model = Model::new();
    let drum = ogeom::algo::make_cylinder(&mut model, Frame::WORLD, 5.0, 20.0, T)
        .unwrap()
        .shape;
    let ball = ogeom::algo::make_sphere(
        &mut model,
        Frame::new(Point::new(30.0, 0.0, 0.0), Direction::Z, Direction::X, T).unwrap(),
        5.0,
        T,
    )
    .unwrap()
    .shape;
    let both = ogeom::algo::make_compound(&mut model, &[drum, ball])
        .unwrap()
        .shape;

    let text = ogeom::io::brep::write(&model, &both, T).unwrap();
    let (back, shape) = ogeom::io::brep::read(&text, T).unwrap();
    assert_eq!(counts(&back, &shape), counts(&model, &both));

    // The sphere is still a sphere and the cylinder still a cylinder, read
    // back as the surfaces they are, not fitted into splines.
    let kinds = |model: &Model, shape: &Shape| -> (usize, usize) {
        let faces = explore_unique(model, shape, ShapeType::Face).unwrap();
        let mut spheres = 0;
        let mut cylinders = 0;
        for face in faces {
            let ogeom::topo::NodeData::Face(data) = model.node(&face).unwrap().data() else {
                continue;
            };
            match model.geometry().surface(data.surface) {
                Some(ogeom::geom::SurfaceGeometry::Sphere(_)) => spheres += 1,
                Some(ogeom::geom::SurfaceGeometry::Cylinder(_)) => cylinders += 1,
                _ => {}
            }
        }
        (spheres, cylinders)
    };
    assert_eq!(kinds(&back, &shape), kinds(&model, &both));
    assert_eq!(kinds(&back, &shape), (1, 1));

    // And the degenerate edges (the sphere's poles) survived as degenerate
    // edges rather than as nothing.
    let poles = |model: &Model, shape: &Shape| -> usize {
        explore_unique(model, shape, ShapeType::Edge)
            .unwrap()
            .iter()
            .filter(|e| {
                model
                    .node(e)
                    .and_then(|n| n.data().as_edge())
                    .is_some_and(|d| d.degenerate)
            })
            .count()
    };
    assert_eq!(poles(&back, &shape), poles(&model, &both));
    assert_eq!(poles(&back, &shape), 2, "the ball has two poles");
}

#[test]
fn a_file_written_by_hand_reads_as_the_square_it_describes() {
    // Four vertices, four edges on four lines, one wire, one planar face,
    // spelled out against the specification rather than produced by the
    // writer, so the reader is tested against the format and not against
    // its own dialect.
    let text = "\
DBRep_DrawableShape

CASCADE Topology V1, (c) Matra-Datavision
Locations 0
Curve2ds 4
1 0 0 1 0
1 10 0 0 1
1 10 10 -1 0
1 0 10 0 -1
Curves 4
1 0 0 0 1 0 0
1 10 0 0 0 1 0
1 10 10 0 -1 0 0
1 0 10 0 0 -1 0
Polygon3D 0
PolygonOnTriangulations 0
Surfaces 1
1 0 0 0 0 0 1 1 0 0 0 1 0
Triangulations 0

TShapes 10
Ve
1e-07
0 0 0
0 0

0001000
*
Ve
1e-07
10 0 0
0 0

0001000
*
Ed
 1e-07 1 1 0
1 1 0 0 10
2 1 1 0 0 10
0

0001000
+10 0 -9 0 *
Ve
1e-07
10 10 0
0 0

0001000
*
Ed
 1e-07 1 1 0
1 2 0 0 10
2 2 1 0 0 10
0

0001000
+9 0 -7 0 *
Ve
1e-07
0 10 0
0 0

0001000
*
Ed
 1e-07 1 1 0
1 3 0 0 10
2 3 1 0 0 10
0

0001000
+7 0 -5 0 *
Ed
 1e-07 1 1 0
1 4 0 0 10
2 4 1 0 0 10
0

0001000
+5 0 -10 0 *
Wi

0001000
+8 0 +6 0 +4 0 +3 0 *
Fa
0 1e-07 1 0

0001000
+2 0 *

+1 0
";
    let (model, face) = ogeom::io::brep::read(text, T).unwrap();
    assert_eq!(model.kind_of(&face).unwrap(), ShapeType::Face);
    let (vertices, edges, faces, _) = counts(&model, &face);
    assert_eq!((vertices, edges, faces), (4, 4, 1));

    // It is the ten-by-ten square in the z = 0 plane: its area says so.
    let area = ogeom::algo::surface_properties(&model, &face, Deflection::default(), T)
        .unwrap()
        .mass;
    assert!((area - 100.0).abs() < 1e-9, "a ten by ten square: {area}");
}

#[test]
fn placed_shapes_and_cone_charts_survive_the_round_trip() {
    // A cone and an L-shaped prism, the pair placed by a turn and a shift:
    // the placement has to be written as a placement record the reader
    // takes back, the cone's charts in the format's own terms (along the
    // ruling), and the prism's edges charted where each face uses them.
    let mut model = Model::new();
    let cone = ogeom::algo::make_cone(&mut model, Frame::WORLD, 5.0, 2.0, 10.0, T)
        .unwrap()
        .shape;
    let corners = [
        Point::new(20.0, 0.0, 0.0),
        Point::new(40.0, 0.0, 0.0),
        Point::new(40.0, 5.0, 0.0),
        Point::new(25.0, 5.0, 0.0),
        Point::new(25.0, 15.0, 0.0),
        Point::new(20.0, 15.0, 0.0),
    ];
    let outline = ogeom::algo::make_polygon(&mut model, &corners, true, T)
        .unwrap()
        .shape;
    let plane = ogeom::geom::PlaneSurface::new(ogeom::math::Plane::new(Frame::WORLD)).into();
    let ell = ogeom::algo::make_face(&mut model, plane, &[outline], T)
        .unwrap()
        .shape;
    let prism =
        ogeom::algo::make_prism(&mut model, &ell, ogeom::math::Vector::new(0.0, 0.0, 7.0), T)
            .unwrap()
            .shape;
    let both = ogeom::algo::make_compound(&mut model, &[cone, prism])
        .unwrap()
        .shape;
    let turn = ogeom::math::Transform::rotation(
        ogeom::math::Axis::new(Point::new(1.0, 2.0, 3.0), Direction::X),
        0.7,
    ) * ogeom::math::Transform::translation(ogeom::math::Vector::new(5.0, -4.0, 2.0));
    let datum = model.add_datum(turn);
    let placed = both.moved(&ogeom::topo::Location::of(datum));

    let text = ogeom::io::brep::write(&model, &placed, T).unwrap();
    let (back, shape) = ogeom::io::brep::read(&text, T).unwrap();
    assert_eq!(counts(&back, &shape), counts(&model, &placed));
    // A frustum of radii 5 and 2 over 10, and an L of area 150 over 7: both
    // integrate in closed form, so a billionth is rounding's share.
    let frustum = core::f64::consts::PI * 10.0 / 3.0 * (25.0 + 10.0 + 4.0);
    let exact = frustum + 150.0 * 7.0;
    let now = ogeom::algo::volume_properties(&back, &shape, Deflection::default(), T).unwrap();
    assert!(
        (now.mass - exact).abs() < exact * 1e-9,
        "{} against {exact}",
        now.mass
    );
    let was = ogeom::algo::volume_properties(&model, &placed, Deflection::default(), T).unwrap();
    assert!(
        now.centre.distance(was.centre) < 1e-9,
        "and where it was: {:?} against {:?}",
        now.centre,
        was.centre
    );
}

#[test]
fn a_read_extrusion_survives_the_native_format() {
    // An elliptic prism's wall is an extrusion; read back from `.brep` it
    // reaches both ways from its curve, and the native format has to carry
    // that window through a write and a read.
    let mut model = Model::new();
    let ellipse = ogeom::geom::Curve::Ellipse(ogeom::geom::EllipseCurve::new(
        ogeom::math::Ellipse::new(Frame::WORLD, 10.0, 5.0, T).unwrap(),
    ));
    let range = ogeom::geom::Curve3d::domain(&ellipse);
    let edge = ogeom::algo::make_edge(&mut model, ellipse, range, T)
        .unwrap()
        .shape;
    let plane =
        ogeom::geom::PlaneSurface::over(ogeom::math::Plane::XY, (-20.0, 20.0), (-20.0, 20.0))
            .unwrap();
    let face = ogeom::algo::make_face_with_pcurves(&mut model, plane.into(), &[vec![edge]], T)
        .unwrap()
        .shape;
    let prism = ogeom::algo::make_prism(
        &mut model,
        &face,
        ogeom::math::Vector::new(0.0, 0.0, 4.0),
        T,
    )
    .unwrap()
    .shape;

    let text = ogeom::io::brep::write(&model, &prism, T).unwrap();
    let (read, solid) = ogeom::io::brep::read(&text, T).unwrap();
    assert!(
        read.geometry()
            .surfaces()
            .any(|(_, s)| matches!(s, ogeom::geom::SurfaceGeometry::Extrusion(_))),
        "the wall is an extrusion"
    );
    let options = ogeom::io::native::WriteOptions::default();
    let native = ogeom::io::native::write(&read, std::slice::from_ref(&solid), options).unwrap();
    let (back, roots) = ogeom::io::native::read(&native).unwrap();
    assert_eq!(
        ogeom::io::native::write(&back, &roots, options).unwrap(),
        native
    );
    assert_eq!(counts(&back, &roots[0]), counts(&read, &solid));
    assert!(ogeom::algo::check(&back, &roots[0], T).unwrap().is_valid());
    let (now, was) = (volume(&back, &roots[0]), volume(&model, &prism));
    assert!((now - was).abs() < 1e-9 * was, "{now} against {was}");
}

/// A curve in the `z = 0` plane paired with its chart curve on that plane
/// under the world chart, at the same parameter, and the part an edge uses.
type Drawn = (
    &'static str,
    ogeom::geom::Curve,
    ogeom::geom::PlanarCurve,
    (f64, f64),
);

/// One of each curve kind the format has a record for, forward, each with
/// its chart curve on the plane: lines, conics, splines, and trims and
/// offsets of them, a trim across a circle's seam and one of a curve
/// already run backwards among them.
fn drawn_curves() -> Vec<Drawn> {
    use ogeom::geom::{
        BSpline2d, BSplineCurve, Circle2d, CircleCurve, Curve, Curve3d as _, Ellipse2d,
        EllipseCurve, Hyperbola2d, HyperbolaCurve, Line2d, LineCurve, Offset2d, OffsetCurve,
        ParabolaCurve, PlanarCurve, Reversible as _, Trimmed2d, TrimmedCurve,
    };
    use ogeom::math::{
        Axis, Axis2, Circle, Circle2, Direction2, Ellipse, Ellipse2, Frame2, Hyperbola, Hyperbola2,
        KnotVector, Parabola, Point2, Vector, Vector2,
    };
    let (angle, centre) = (0.4_f64, Point2::new(0.3, -0.2));
    let x = Vector::new(angle.cos(), angle.sin(), 0.0);
    let frame = Frame::new(
        Point::new(centre.x, centre.y, 0.0),
        Direction::Z,
        Direction::new(x, T).unwrap(),
        T,
    )
    .unwrap();
    let frame2 = Frame2::new(centre, Direction2::new(Vector2::new(x.x, x.y), T).unwrap());
    let flat = |p: Point| Point2::new(p.x, p.y);

    let line: Curve = LineCurve::over(Axis::new(frame.origin(), frame.x()), -1.0, 2.0)
        .unwrap()
        .into();
    let line2: PlanarCurve = Line2d::over(Axis2::new(centre, frame2.x()), -1.0, 2.0)
        .unwrap()
        .into();
    let circle: Curve = CircleCurve::new(Circle::new(frame, 1.5, T).unwrap()).into();
    let circle2: PlanarCurve = Circle2d::new(Circle2::new(frame2, 1.5, T).unwrap()).into();
    let ellipse: Curve = EllipseCurve::new(Ellipse::new(frame, 2.0, 1.0, T).unwrap()).into();
    let ellipse2: PlanarCurve = Ellipse2d::new(Ellipse2::new(frame2, 2.0, 1.0, T).unwrap()).into();
    let hyperbola: Curve =
        HyperbolaCurve::over(Hyperbola::new(frame, 1.2, 0.7, T).unwrap(), -1.0, 2.0)
            .unwrap()
            .into();
    let hyperbola2: PlanarCurve =
        Hyperbola2d::over(Hyperbola2::new(frame2, 1.2, 0.7, T).unwrap(), -1.0, 2.0)
            .unwrap()
            .into();
    // A parabola is quadratic in its parameter: in the plane, the Bezier
    // through its ends whose middle pole stands on both end tangents.
    let parabola: Curve = ParabolaCurve::over(Parabola::new(frame, 0.8, T).unwrap(), -1.0, 2.0)
        .unwrap()
        .into();
    let (start, end) = (
        parabola.point_at(-1.0, T).unwrap(),
        parabola.point_at(2.0, T).unwrap(),
    );
    let middle = start + parabola.d1_at(-1.0, T).unwrap() * 1.5;
    let parabola2: PlanarCurve = BSpline2d::new(
        KnotVector::new(vec![-1.0, -1.0, -1.0, 2.0, 2.0, 2.0], 2).unwrap(),
        vec![flat(start), flat(middle), flat(end)],
        T,
    )
    .unwrap()
    .into();
    let poles = [(0.0, 0.0), (0.5, 1.0), (1.2, -0.4), (2.0, 0.8), (2.6, 0.1)];
    let knots = || KnotVector::new(vec![0.0, 0.0, 0.0, 0.0, 0.4, 1.0, 1.0, 1.0, 1.0], 3).unwrap();
    let spline: Curve = BSplineCurve::new(
        knots(),
        poles.iter().map(|&(x, y)| Point::new(x, y, 0.0)).collect(),
        T,
    )
    .unwrap()
    .into();
    let spline2: PlanarCurve = BSpline2d::new(
        knots(),
        poles.iter().map(|&(x, y)| Point2::new(x, y)).collect(),
        T,
    )
    .unwrap()
    .into();

    let trim = |c: &Curve, s: f64, e: f64| -> Curve {
        TrimmedCurve::new(c.clone(), s, e, T).unwrap().into()
    };
    let trim2 = |c: &PlanarCurve, s: f64, e: f64| -> PlanarCurve {
        Trimmed2d::new(c.clone(), s, e, T).unwrap().into()
    };
    // An offset along the tangent crossed with `-z` is one along the
    // chart curve's left normal.
    let offset = |c: &Curve| -> Curve {
        Curve::Offset(Box::new(
            OffsetCurve::new(c.clone(), 0.25, -Direction::Z).unwrap(),
        ))
    };
    let offset2 = |c: &PlanarCurve| -> PlanarCurve {
        PlanarCurve::Offset(Box::new(Offset2d::new(c.clone(), 0.25).unwrap()))
    };
    vec![
        ("line", line.clone(), line2.clone(), (-0.5, 1.5)),
        ("circle", circle.clone(), circle2.clone(), (0.4, 2.5)),
        ("ellipse", ellipse.clone(), ellipse2.clone(), (0.4, 2.5)),
        (
            "hyperbola",
            hyperbola.clone(),
            hyperbola2.clone(),
            (-0.5, 1.5),
        ),
        ("parabola", parabola, parabola2, (-0.5, 1.5)),
        ("spline", spline.clone(), spline2.clone(), (0.1, 0.9)),
        (
            "trimmed line",
            trim(&line, -0.8, 1.7),
            trim2(&line2, -0.8, 1.7),
            (-0.5, 1.5),
        ),
        (
            "circle trimmed across its seam",
            trim(&circle, 5.0, 7.0),
            trim2(&circle2, 5.0, 7.0),
            (5.2, 6.8),
        ),
        (
            "trimmed ellipse",
            trim(&ellipse, 0.5, 2.5),
            trim2(&ellipse2, 0.5, 2.5),
            (0.7, 2.3),
        ),
        (
            "trimmed hyperbola",
            trim(&hyperbola, -0.5, 1.8),
            trim2(&hyperbola2, -0.5, 1.8),
            (-0.2, 1.5),
        ),
        (
            "trimmed spline",
            trim(&spline, 0.2, 0.7),
            trim2(&spline2, 0.2, 0.7),
            (0.3, 0.6),
        ),
        (
            "trim of a circle run backwards",
            trim(&circle.reversed(), 1.0, 3.0),
            trim2(&circle2.reversed(), 1.0, 3.0),
            (1.2, 2.8),
        ),
        (
            "offset circle",
            offset(&circle),
            offset2(&circle2),
            (0.4, 2.5),
        ),
        (
            "offset of a trimmed hyperbola",
            offset(&trim(&hyperbola, -0.5, 1.8)),
            offset2(&trim2(&hyperbola2, -0.5, 1.8)),
            (-0.2, 1.5),
        ),
    ]
}

/// An edge on `curve` over `range` between `ends`, carrying `chart` on
/// `surface` over the same range.
fn edge_with_chart(
    model: &mut Model,
    (curve, chart): (ogeom::geom::Curve, ogeom::geom::PlanarCurve),
    range: (f64, f64),
    surface: ogeom::topo::SurfaceId,
    ends: &[Shape],
) -> Shape {
    use ogeom::topo::{EdgeData, EdgeRepr, Location};
    let curve = model.geometry_mut().add_curve(curve);
    let chart = model.geometry_mut().add_pcurve(chart);
    let mut data = EdgeData::on_curve(curve, Location::identity(), range);
    data.add(EdgeRepr::PCurve {
        curve: chart,
        surface,
        location: Location::identity(),
        range,
    });
    data.assert_same_parameter(true);
    model.add_edge(data, ends).unwrap()
}

/// Every curve kind crosses as an edge's curve in space and as its chart
/// curve on a plane, forward and run backwards. The edge bounds a face on
/// the plane, closed through a point off its chord. Read back, the curve
/// and the chart curve each stand where they were written at every
/// fraction of the edge's range, to 1e-12, and still share one range, so
/// they still agree at each parameter.
#[test]
fn every_curve_kind_crosses_forward_and_run_backwards() {
    use ogeom::geom::{
        Curve2d as _, Curve3d as _, Line2d, LineCurve, Reversible as _, Surface as _,
    };
    use ogeom::math::{Point2, Vector};
    use ogeom::topo::{EdgeRepr, FaceData, Location};
    let plane: ogeom::geom::SurfaceGeometry =
        ogeom::geom::PlaneSurface::new(ogeom::math::Plane::new(Frame::WORLD)).into();
    let flat = |p: Point| Point2::new(p.x, p.y);
    let mut failures = Vec::new();
    for (name, curve, chart, range) in drawn_curves() {
        assert_eq!(curve.domain(), chart.domain(), "{name}");
        let (lo, hi) = curve.domain();
        let backwards = (lo + hi - range.1, lo + hi - range.0);
        for (way, curve, chart, range) in [
            ("forward", curve.clone(), chart.clone(), range),
            ("backwards", curve.reversed(), chart.reversed(), backwards),
        ] {
            let at = format!("{name}, {way}");
            let mut model = Model::new();
            let surface = model.geometry_mut().add_surface(plane.clone());
            let (start, end) = (
                curve.point_at(range.0, T).unwrap(),
                curve.point_at(range.1, T).unwrap(),
            );
            let aside = start.midpoint(end) + Vector::new(0.0, 0.0, 1.0).cross(end - start);
            let corners = [start, end, aside].map(|p| model.add_point(p));
            let mut edges = vec![edge_with_chart(
                &mut model,
                (curve.clone(), chart.clone()),
                range,
                surface,
                &corners[..2],
            )];
            for (from, to) in [(1, 2), (2, 0)] {
                let (a, b) = ([start, end, aside][from], [start, end, aside][to]);
                let segment = (
                    LineCurve::segment(a, b, T).unwrap().into(),
                    Line2d::segment(flat(a), flat(b), T).unwrap().into(),
                );
                let edge = edge_with_chart(
                    &mut model,
                    segment,
                    (0.0, a.distance(b)),
                    surface,
                    &[corners[from].clone(), corners[to].clone()],
                );
                edges.push(edge);
            }
            let wire = model.add_wire(&edges).unwrap();
            let face = model
                .add_face(FaceData::new(surface, Location::identity()), &[wire])
                .unwrap();

            let text = match ogeom::io::brep::write(&model, &face, T) {
                Ok(text) => text,
                Err(e) => {
                    failures.push(format!("{at}: refused: {e}"));
                    continue;
                }
            };
            let (back, shape) = ogeom::io::brep::read(&text, T).unwrap();
            // The edge is the one whose ends are the curve's, read within a
            // hundredth of the confusion distance: each closing segment has
            // an end at the point aside, more than a chord off both.
            let Some(data) = explore_unique(&back, &shape, ShapeType::Edge)
                .unwrap()
                .into_iter()
                .filter_map(|e| back.node(&e).and_then(|n| n.data().as_edge()).cloned())
                .find(|data| {
                    let Some(EdgeRepr::Curve3d { curve, range, .. }) = data.curve3d() else {
                        return false;
                    };
                    let read = back.geometry().curve(*curve).unwrap();
                    [(range.0, start), (range.1, end)]
                        .iter()
                        .all(|(t, p)| read.point_at(*t, T).unwrap().distance(*p) < 1e-9)
                })
            else {
                failures.push(format!("{at}: the edge is lost"));
                continue;
            };
            let Some(EdgeRepr::Curve3d {
                curve: read,
                range: read_range,
                ..
            }) = data.curve3d()
            else {
                unreachable!("found by its curve");
            };
            let Some((read_chart, chart_range, on)) =
                data.representations.iter().find_map(|r| match r {
                    EdgeRepr::PCurve {
                        curve,
                        range,
                        surface,
                        ..
                    } => Some((*curve, *range, *surface)),
                    _ => None,
                })
            else {
                failures.push(format!("{at}: the chart curve is lost"));
                continue;
            };
            let read = back.geometry().curve(*read).unwrap();
            let read_chart = back.geometry().pcurve(read_chart).unwrap();
            let on = back.geometry().surface(on).unwrap();
            if *read_range != chart_range {
                failures.push(format!(
                    "{at}: curve over {read_range:?}, chart curve over {chart_range:?}"
                ));
            }
            let mut widest = (0.0_f64, 0.0_f64);
            for k in 0..=64 {
                let f = f64::from(k) / 64.0;
                let along = |(a, b): (f64, f64)| (b - a).mul_add(f, a);
                let point = curve.point_at(along(range), T).unwrap();
                let drawn = chart.point_at(along(range), T).unwrap();
                let read_point = read.point_at(along(*read_range), T).unwrap();
                let read_drawn = read_chart.point_at(along(chart_range), T).unwrap();
                let lifted = on.point_at(read_drawn.x, read_drawn.y, T).unwrap();
                widest.0 = widest.0.max(read_point.distance(point));
                widest.1 = widest
                    .1
                    .max(read_drawn.distance(drawn))
                    .max(lifted.distance(point));
            }
            // Each curve written is the one in the model with its frame
            // turned, its origin or knots moved or its window mirrored, all
            // by arithmetic exact to rounding, on curves a few units across.
            if widest.0 > 1e-12 || widest.1 > 1e-12 {
                failures.push(format!(
                    "{at}: the curve misses by {:.3e}, the chart curve by {:.3e}",
                    widest.0, widest.1
                ));
            }
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

/// Each edge's pcurve on `face`, walked the way the wire walks it.
fn walked(model: &Model, face: &Shape) -> Vec<(ogeom::math::Point2, ogeom::math::Point2)> {
    use ogeom::geom::Curve2d as _;
    use ogeom::topo::{EdgeRepr, Orientation};
    let surface = model.node(face).unwrap().data().as_face().unwrap().surface;
    let mut out = Vec::new();
    for wire in model.children_of(face).unwrap() {
        for e in model.ordered_children_of(&wire).unwrap() {
            let data = model.node(&e).unwrap().data().as_edge().unwrap();
            let back = e.orientation() == Orientation::Reversed;
            let (curve, range) = match data.pcurve_for(surface, e.location()).unwrap() {
                EdgeRepr::PCurve { curve, range, .. } => (*curve, *range),
                EdgeRepr::Seam {
                    forward,
                    reversed,
                    range,
                    ..
                } => (if back { *reversed } else { *forward }, *range),
                other => panic!("{other:?}"),
            };
            let c = model.geometry().pcurve(curve).unwrap();
            let (a, b) = (
                c.point_at(range.0, T).unwrap(),
                c.point_at(range.1, T).unwrap(),
            );
            out.push(if back { (b, a) } else { (a, b) });
        }
    }
    out
}

#[test]
fn a_fitted_ring_wall_keeps_its_seam_sides_through_the_file() {
    use ogeom::geom::{BSplineCurve, CircleCurve, Curve3d as _, PlaneSurface, SurfaceGeometry};
    use ogeom::math::{Circle, KnotVector, Plane};
    use ogeom::offset::{PipeLaw, SpineLaw, make_pipe_shell_certified};
    use ogeom::topo::{Filter, explore};
    let mut model = Model::new();
    let knots = KnotVector::new(vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0], 2).unwrap();
    let control = vec![
        Point::ORIGIN,
        Point::new(3.0, 0.0, 0.0),
        Point::new(6.0, 3.0, 0.0),
    ];
    let parabola = BSplineCurve::new(knots, control, T).unwrap();
    let domain = parabola.domain();
    let spine = ogeom::algo::make_edge(&mut model, parabola.into(), domain, T)
        .unwrap()
        .shape;
    let f = Frame::new(Point::ORIGIN, Direction::X, Direction::Y, T).unwrap();
    let rim = CircleCurve::new(Circle::new(f, 0.5, T).unwrap());
    let domain = rim.domain();
    let rim = ogeom::algo::make_edge(&mut model, rim.into(), domain, T)
        .unwrap()
        .shape;
    let disc = ogeom::algo::make_face_with_pcurves(
        &mut model,
        PlaneSurface::new(Plane::new(f)).into(),
        &[vec![rim]],
        T,
    )
    .unwrap()
    .shape;
    let plane: SurfaceGeometry = PlaneSurface::new(Plane::new(Frame::WORLD)).into();
    let pipe = make_pipe_shell_certified(
        &mut model,
        &disc,
        &spine,
        &PipeLaw::SurfaceNormal(&plane),
        &SpineLaw::Linear(0.0),
        1e-5,
        T,
    )
    .unwrap();
    let text = ogeom::io::brep::write(&model, &pipe.built.shape, T).unwrap();
    let (back, shape) = ogeom::io::brep::read(&text, T).unwrap();
    let diagnosis = ogeom::algo::check(&back, &shape, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    let before = volume(&model, &pipe.built.shape);
    assert!((volume(&back, &shape) - before).abs() <= 1e-9 * before);
    let walls: Vec<_> = explore(&back, &shape, Filter::OfType(ShapeType::Face))
        .unwrap()
        .into_iter()
        .filter(|f| {
            let id = back.node(f).unwrap().data().as_face().unwrap().surface;
            matches!(
                back.geometry().surface(id),
                Some(SurfaceGeometry::BSpline(_))
            )
        })
        .collect();
    assert_eq!(walls.len(), 1);
    let walk = walked(&back, &walls[0]);
    assert_eq!(walk.len(), 4);
    // Chart rows and columns: each edge starts where the last one ended.
    for (i, &(_, end)) in walk.iter().enumerate() {
        let next = walk[(i + 1) % walk.len()].0;
        assert!((end - next).magnitude() <= 1e-12, "{walk:?}");
    }
}

/// Each shape built, in a model of its own, by name: primitives, booleans,
/// revolutions, a prism, a pipe, a round, and placements that mirror and
/// scale.
fn built_shapes() -> Vec<(&'static str, Model, Shape)> {
    use ogeom::algo::{make_box, make_cone, make_cylinder, make_sphere, make_torus};
    use ogeom::math::{Axis, Transform, Vector};
    let at = |x: f64, y: f64, z: f64| {
        Frame::new(Point::new(x, y, z), Direction::Z, Direction::X, T).unwrap()
    };
    let quad = |model: &mut Model| {
        let corners = [
            Point::new(1.0, 0.0, 0.0),
            Point::new(5.0, 0.0, 0.0),
            Point::new(5.0, 3.0, 0.0),
            Point::new(2.0, 6.0, 0.0),
        ];
        let wire = ogeom::algo::make_polygon(model, &corners, true, T)
            .unwrap()
            .shape;
        let plane = ogeom::geom::PlaneSurface::new(ogeom::math::Plane::new(Frame::WORLD)).into();
        ogeom::algo::make_face(model, plane, &[wire], T)
            .unwrap()
            .shape
    };
    let revolved = |model: &mut Model, angle: f64| {
        let face = quad(model);
        let axis = Axis::new(Point::ORIGIN, Direction::Y);
        ogeom::algo::make_revolution(model, &face, axis, angle, T)
            .unwrap()
            .shape
    };
    let mut shapes: Vec<(&'static str, Model, Shape)> = Vec::new();
    let mut add = |name: &'static str, build: &dyn Fn(&mut Model) -> Shape| {
        let mut model = Model::new();
        let shape = build(&mut model);
        shapes.push((name, model, shape));
    };
    add("box", &|m| {
        make_box(m, Frame::WORLD, (40.0, 30.0, 12.0), T)
            .unwrap()
            .shape
    });
    add("cylinder", &|m| {
        make_cylinder(m, Frame::WORLD, 4.0, 14.0, T).unwrap().shape
    });
    add("cone", &|m| {
        make_cone(m, Frame::WORLD, 5.0, 2.0, 10.0, T).unwrap().shape
    });
    add("sphere", &|m| {
        make_sphere(m, Frame::WORLD, 6.0, T).unwrap().shape
    });
    add("torus", &|m| {
        make_torus(m, Frame::WORLD, 10.0, 3.0, T).unwrap().shape
    });
    add("drilled", &|m| {
        let block = make_box(m, Frame::WORLD, (40.0, 30.0, 12.0), T)
            .unwrap()
            .shape;
        let bore = make_cylinder(m, at(30.0, 15.0, -1.0), 4.0, 14.0, T)
            .unwrap()
            .shape;
        ogeom::boolean::cut(m, &block, &bore, T).unwrap().shape
    });
    add("coned", &|m| {
        let block = make_box(m, Frame::WORLD, (40.0, 30.0, 12.0), T)
            .unwrap()
            .shape;
        let cone = make_cone(m, at(12.0, 10.0, -1.0), 6.0, 2.0, 14.0, T)
            .unwrap()
            .shape;
        ogeom::boolean::cut(m, &block, &cone, T).unwrap().shape
    });
    add("fused", &|m| {
        let block = make_box(m, Frame::WORLD, (20.0, 20.0, 10.0), T)
            .unwrap()
            .shape;
        let post = make_cylinder(m, at(10.0, 10.0, 5.0), 3.0, 12.0, T)
            .unwrap()
            .shape;
        ogeom::boolean::fuse(m, &block, &post, T).unwrap().shape
    });
    add("revolved whole", &|m| revolved(m, core::f64::consts::TAU));
    add("revolved two radians", &|m| revolved(m, 2.0));
    add("prism", &|m| {
        let face = quad(m);
        ogeom::algo::make_prism(m, &face, Vector::new(0.0, 0.0, 7.0), T)
            .unwrap()
            .shape
    });
    add("pipe", &|m| {
        let circle = ogeom::math::Circle::new(Frame::WORLD, 20.0, T).unwrap();
        let spine = ogeom::algo::make_edge(
            m,
            ogeom::geom::CircleCurve::new(circle).into(),
            (0.0, 2.0),
            T,
        )
        .unwrap()
        .shape;
        ogeom::offset::make_pipe(m, &spine, 3.0, T).unwrap().shape
    });
    add("rounded", &|m| {
        let block = make_box(m, Frame::WORLD, (20.0, 20.0, 10.0), T)
            .unwrap()
            .shape;
        let edge = explore_unique(m, &block, ShapeType::Edge).unwrap()[0].clone();
        ogeom::fillet::BlendRequest::new()
            .round([edge], 2.0)
            .build(m, &block, T)
            .unwrap()
            .shape
    });
    add("mirrored", &|m| {
        let solid = revolved(m, 2.0);
        let mirror = Transform::plane_mirror(Point::new(3.0, 0.0, 0.0), Direction::X);
        m.placed(&solid, mirror)
    });
    add("scaled", &|m| {
        let solid = make_cone(m, Frame::WORLD, 5.0, 2.0, 10.0, T).unwrap().shape;
        let scale = Transform::scaling(Point::new(1.0, 0.0, 0.0), 2.0, T).unwrap();
        m.placed(&solid, scale)
    });
    shapes
}

/// The `.brep` files the suites hold: the ones another application wrote,
/// read by the format, and the ones 0.27.0 wrote for cones under trims and
/// offsets, read deciding which way their trims run.
fn fixtures() -> Vec<(&'static str, &'static str, bool)> {
    macro_rules! cones {
        ($($name:literal),*) => {
            [$((
                $name,
                include_str!(concat!(
                    "../../../ogeom-io/tests/io/brep_cone_trims/v0_27_0/",
                    $name,
                    ".brep"
                )),
                true,
            )),*]
        };
    }
    macro_rules! saved {
        ($($name:literal),*) => {
            [$(($name, include_str!(concat!("../saved_shapes/", $name, ".brp")), false)),*]
        };
    }
    let mut all = Vec::new();
    all.extend(cones!(
        "apex",
        "beside_bare",
        "cut",
        "mirrored",
        "nested",
        "offset",
        "offset_trimmed",
        "pair",
        "rotated",
        "scaled",
        "steep",
        "trimmed",
        "trimmed_offset"
    ));
    all.extend(saved!(
        "bored_block",
        "mirrored_drill",
        "padded_disc",
        "padded_ell",
        "placed_block"
    ));
    all
}

/// A file read and written again is the file it was read from, for each
/// shape built and each file the suites hold: once text, every number the
/// writer states is one the reader takes back as itself.
#[test]
fn a_file_read_and_written_again_is_the_file() {
    for (name, text, detect) in fixtures() {
        let (model, shape) = if detect {
            let trims = ogeom::io::brep::ConeTrims::Detect;
            let (m, s, _) = ogeom::io::brep::read_with_cone_trims(text, T, trims).unwrap();
            (m, s)
        } else {
            ogeom::io::brep::read(text, T).unwrap()
        };
        let first = ogeom::io::brep::write(&model, &shape, T).unwrap();
        let (back, read) = ogeom::io::brep::read(&first, T).unwrap();
        let second = ogeom::io::brep::write(&back, &read, T).unwrap();
        let moved = first
            .lines()
            .zip(second.lines())
            .position(|(a, b)| a != b)
            .map(|at| (at + 1, first.lines().nth(at), second.lines().nth(at)));
        assert!(first == second, "{name}: line {moved:?} moves");
    }
    for (name, model, shape) in built_shapes() {
        let first = ogeom::io::brep::write(&model, &shape, T).unwrap();
        let (back, read) = ogeom::io::brep::read(&first, T).unwrap();
        let second = ogeom::io::brep::write(&back, &read, T).unwrap();
        let (back, read) = ogeom::io::brep::read(&second, T).unwrap();
        let third = ogeom::io::brep::write(&back, &read, T).unwrap();
        let moved = second
            .lines()
            .zip(third.lines())
            .position(|(a, b)| a != b)
            .map(|at| (at + 1, second.lines().nth(at), third.lines().nth(at)));
        assert!(second == third, "{name}: line {moved:?} moves");
    }
}
