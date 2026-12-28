//! Free curves and points through IGES: a part's colour, a sub-shape's
//! own and a product's go out on the curve and point entries as they do
//! on bodies, with the part's name and layers, and read back onto the
//! wires, edges and vertices they came from. Written again from what was
//! read, the deck is the same deck.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_core::Tolerances;
use ogeom_doc::{Colour, Document};
use ogeom_geom::Curve3d as _;
use ogeom_geom::{BSplineCurve, CircleCurve, Curve, EllipseCurve, LineCurve};
use ogeom_math::{Axis, Circle, Direction, Ellipse, Frame, KnotVector, Point, Transform, Vector};
use ogeom_mesh::Deflection;
use ogeom_topo::{EdgeRepr, Model, Shape};

const T: Tolerances = Tolerances::millimetres();

/// Colours away from the specification's palette, and one on it.
const RUST: Colour = Colour::rgb(0.8, 0.1, 0.25);
const LEAF: Colour = Colour::rgb(0.1, 0.7, 0.2);
const SEA: Colour = Colour::rgb(0.15, 0.3, 0.9);
const LILAC: Colour = Colour::rgb(0.5, 0.25, 1.0);
const SLATE: Colour = Colour::rgb(0.3125, 0.3125, 0.375);
const YELLOW: Colour = Colour::rgb(1.0, 1.0, 0.0);

/// A colour as a colour definition (314) states it and the reader reads
/// it: each component in percent, to a hundredth, divided by 100.
fn stated(c: Colour) -> Colour {
    let percent = |x: f64| (x * 10_000.0).round() / 100.0 / 100.0;
    Colour::rgb(percent(c.r), percent(c.g), percent(c.b))
}

fn edge(model: &mut Model, curve: Curve, range: (f64, f64)) -> Shape {
    ogeom_algo::make_edge(model, curve, range, T).unwrap().shape
}

fn line(model: &mut Model, from: Point, to: Point) -> Shape {
    let direction = Direction::new(to - from, T).unwrap();
    let length = from.distance(to);
    let curve = LineCurve::over(
        Axis {
            location: from,
            direction,
        },
        0.0,
        length,
    )
    .unwrap();
    edge(model, Curve::Line(curve), (0.0, length))
}

/// The rail: a line from the origin to (10, 0, 0), a quarter circle of
/// radius 5 about (10, 5, 0) up to (15, 5, 0), and a cubic on to
/// (30, 20, 0); its edges and the arc's own.
fn rail(model: &mut Model) -> (Shape, [Shape; 3]) {
    let corners = [
        Point::ORIGIN,
        Point::new(10.0, 0.0, 0.0),
        Point::new(15.0, 5.0, 0.0),
        Point::new(30.0, 20.0, 0.0),
    ];
    let v = corners.map(|p| ogeom_algo::make_vertex(model, p).shape);
    let between = |model: &mut Model, curve: Curve, range: (f64, f64), i: usize| {
        ogeom_algo::make_edge_between(model, curve, range, &v[i], &v[i + 1], T)
            .unwrap()
            .shape
    };
    let straight = between(
        model,
        Curve::Line(LineCurve::segment(corners[0], corners[1], T).unwrap()),
        (0.0, 10.0),
        0,
    );
    let frame = Frame::from_axes(
        Point::new(10.0, 5.0, 0.0),
        Direction::X,
        Direction::Y,
        Direction::Z,
        T,
    )
    .unwrap();
    let circle = CircleCurve::new(Circle::new(frame, 5.0, T).unwrap());
    let quarter = std::f64::consts::FRAC_PI_2;
    let arc = between(model, Curve::Circle(circle), (-quarter, 0.0), 1);
    let spline = BSplineCurve::new(
        KnotVector::new(vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0], 3).unwrap(),
        vec![
            corners[2],
            Point::new(15.0, 12.0, 0.0),
            Point::new(22.0, 20.0, 2.0),
            corners[3],
        ],
        T,
    )
    .unwrap();
    let tail = between(model, Curve::BSpline(spline), (0.0, 1.0), 2);
    let wire = ogeom_algo::make_wire(model, &[straight.clone(), arc.clone(), tail.clone()], T)
        .unwrap()
        .shape;
    (wire, [straight, arc, tail])
}

/// A document of free curves and points, each part one wire or point but
/// the sketch's two, in the order a read lists them back: the rail, its
/// arc green over the wire's rust, on two layers; a whole ellipse placed
/// by a turn and a move, coloured on its edge; a sketch of two wires,
/// slate on the sketch and yellow on one wire; a lone cubic, its name
/// past a B-spline curve's plane normal; a point coloured by its product
/// alone.
fn document() -> (Document, Shape) {
    let mut model = Model::new();
    let (rail, [_, arc, _]) = rail(&mut model);
    let ellipse = EllipseCurve::new(
        Ellipse::new(
            Frame::from_axes(Point::ORIGIN, Direction::X, Direction::Y, Direction::Z, T).unwrap(),
            6.0,
            2.5,
            T,
        )
        .unwrap(),
    );
    let loop_edge = edge(
        &mut model,
        Curve::Ellipse(ellipse),
        (0.0, std::f64::consts::TAU),
    );
    let turn = Transform::rotation(
        Axis {
            location: Point::new(2.0, 0.0, 0.0),
            direction: Direction::new(Vector::new(1.0, 1.0, 1.0), T).unwrap(),
        },
        0.75,
    );
    let placed_edge = model.placed(
        &loop_edge,
        Transform::translation(Vector::new(0.0, 40.0, -5.0)) * turn,
    );
    let first = line(
        &mut model,
        Point::new(0.0, -10.0, 0.0),
        Point::new(10.0, -10.0, 0.0),
    );
    let first = ogeom_algo::make_wire(&mut model, &[first], T)
        .unwrap()
        .shape;
    let second = line(
        &mut model,
        Point::new(0.0, -20.0, 0.0),
        Point::new(5.0, -25.0, 3.0),
    );
    let second = ogeom_algo::make_wire(&mut model, &[second], T)
        .unwrap()
        .shape;
    let sketch = ogeom_algo::make_compound(&mut model, &[first, second.clone()])
        .unwrap()
        .shape;
    let guide = BSplineCurve::new(
        KnotVector::new(vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0], 3).unwrap(),
        vec![
            Point::new(0.0, 0.0, 10.0),
            Point::new(4.0, 6.0, 10.0),
            Point::new(8.0, -6.0, 12.0),
            Point::new(12.0, 0.0, 10.0),
        ],
        T,
    )
    .unwrap();
    let guide = edge(&mut model, Curve::BSpline(guide), (0.0, 1.0));
    let point = ogeom_algo::make_vertex(&mut model, Point::new(-3.5, 2.25, 7.0)).shape;

    let mut document = Document::over(model);
    document.add_part("frame rail left side", rail.clone());
    document.set_colour(&rail, RUST);
    document.set_colour(&arc, LEAF);
    let level = document.add_layer("level 3");
    let sketch_layer = document.add_layer("sketch");
    document.place_on_layer(&rail, level);
    document.place_on_layer(&rail, sketch_layer);
    document.add_part("ellipse", placed_edge.clone());
    document.set_colour(&placed_edge, LILAC);
    document.add_part("sketch", sketch.clone());
    document.set_colour(&sketch, SLATE);
    document.set_colour(&second, YELLOW);
    document.add_part("guide spline", guide.clone());
    document.set_colour(&guide, LEAF);
    let datum = document.add_part("datum point", point);
    document.set_product_colour(datum, SEA).unwrap();
    (document, placed_edge)
}

/// The names of the layers a shape is on.
fn layer_names(document: &Document, shape: &Shape) -> Vec<String> {
    document
        .layers_of(shape)
        .iter()
        .map(|id| document.layer(*id).unwrap().name.clone())
        .collect()
}

#[test]
fn free_curves_and_points_keep_colours_names_and_layers_through_write_read_write() {
    let (document, placed) = document();
    let written = ogeom_io::write_iges_reported(&document, T).unwrap();
    assert!(written.warnings.is_empty(), "{:?}", written.warnings);
    let import = ogeom_io::read_iges(&written.text, T).unwrap();
    assert!(
        import.report.warnings.is_empty(),
        "{:?}",
        import.report.warnings
    );
    assert!(
        import.report.skipped.is_empty(),
        "{:?}",
        import.report.skipped
    );
    assert_eq!(import.wires.len(), 5);
    assert_eq!(import.points.len(), 1);
    let back = &import.document;
    let model = back.model();
    let [rail, ellipse, plain, yellow, guide] = [0, 1, 2, 3, 4].map(|i| import.wires[i].clone());
    let point = import.points[0].clone();

    let names = [&rail, &ellipse, &plain, &yellow, &guide, &point].map(|s| back.name_of(s));
    assert_eq!(
        names,
        [
            Some("frame rail left side"),
            Some("ellipse"),
            Some("sketch"),
            Some("sketch"),
            Some("guide spline"),
            Some("datum point")
        ]
    );
    assert_eq!(back.colour_of(&rail), Some(stated(RUST)));
    let rail_edges = model.ordered_children_of(&rail).unwrap();
    let edge_colours: Vec<_> = rail_edges.iter().map(|e| back.colour_of(e)).collect();
    assert_eq!(edge_colours, [None, Some(stated(LEAF)), None]);
    assert_eq!(back.colour_of(&ellipse), Some(stated(LILAC)));
    assert_eq!(back.colour_of(&plain), Some(stated(SLATE)));
    assert_eq!(back.colour_of(&yellow), Some(YELLOW));
    assert_eq!(back.colour_of(&guide), Some(stated(LEAF)));
    assert_eq!(back.colour_of(&point), Some(stated(SEA)));
    assert_eq!(layer_names(back, &rail), ["level 3", "sketch"]);
    for shape in [&ellipse, &plain, &yellow, &guide, &point] {
        assert!(back.layers_of(shape).is_empty());
    }

    // The geometry: the rail's line runs from the origin to (10, 0, 0),
    // its arc is the circle of radius 5 about (10, 5, 0) between those
    // ends, and its spline keeps its ends; the ellipse sits where its
    // placement put it.
    let ends = |shape: &Shape| {
        let data = model.node(shape).unwrap().data().as_edge().unwrap();
        let Some(EdgeRepr::Curve3d { curve, range, .. }) = data.curve3d() else {
            panic!("an edge with no curve");
        };
        let curve = model.geometry().curve(*curve).unwrap();
        [range.0, range.1].map(|t| curve.point_at(t, T).unwrap())
    };
    let close = |p: Point, q: Point| p.distance(q) <= 1e-12;
    let has = |found: [Point; 2], a: Point, b: Point| {
        (close(found[0], a) && close(found[1], b)) || (close(found[0], b) && close(found[1], a))
    };
    let corner = Point::new(10.0, 0.0, 0.0);
    let bend = Point::new(15.0, 5.0, 0.0);
    assert!(has(ends(&rail_edges[0]), Point::ORIGIN, corner));
    assert!(has(ends(&rail_edges[1]), corner, bend));
    assert!(has(ends(&rail_edges[2]), bend, Point::new(30.0, 20.0, 0.0)));
    let arc = model
        .node(&rail_edges[1])
        .unwrap()
        .data()
        .as_edge()
        .unwrap();
    let Some(EdgeRepr::Curve3d { curve, .. }) = arc.curve3d() else {
        panic!("an edge with no curve");
    };
    let Curve::Circle(circle) = model.geometry().curve(*curve).unwrap() else {
        panic!("the arc reads as another curve");
    };
    assert!((circle.circle().radius() - 5.0).abs() <= 1e-12);
    assert!(close(
        circle.circle().frame().origin(),
        Point::new(10.0, 5.0, 0.0)
    ));
    let ellipse_edge = &model.children_of(&ellipse).unwrap()[0];
    let original = document.model();
    let data = original.node(&placed).unwrap().data().as_edge().unwrap();
    let Some(EdgeRepr::Curve3d { curve, .. }) = data.curve3d() else {
        panic!("an edge with no curve");
    };
    let at = placed.transform(original.datums()).unwrap();
    let want = original
        .geometry()
        .curve(*curve)
        .unwrap()
        .point_at(0.0, T)
        .unwrap();
    let got = ends(ellipse_edge)[0];
    assert!(at.apply(want).distance(got) <= 1e-12, "{got:?}");
    let guide_edge = &model.children_of(&guide).unwrap()[0];
    assert!(has(
        ends(guide_edge),
        Point::new(0.0, 0.0, 10.0),
        Point::new(12.0, 0.0, 10.0)
    ));

    // Written again from what was read, one part to each free curve and
    // point in the deck's order, under the names they read back with. The
    // reader states the arc in a frame of its own, so the first rewrite may
    // word the arc differently; from there on the deck holds.
    let once = rewrite(&written.text);
    assert_eq!(rewrite(&once), once);
}

/// The deck written from what `text` reads as, one part to each free curve
/// and point in the deck's order under the name it reads back with.
fn rewrite(text: &str) -> String {
    let read = ogeom_io::read_iges(text, T).unwrap();
    assert!(
        read.report.warnings.is_empty(),
        "{:?}",
        read.report.warnings
    );
    let mut again = read.document;
    for shape in read.wires.iter().chain(&read.points) {
        let name = again.name_of(shape).unwrap().to_owned();
        again.add_part(name, shape.clone());
    }
    let rewritten = ogeom_io::write_iges_reported(&again, T).unwrap();
    assert!(rewritten.warnings.is_empty(), "{:?}", rewritten.warnings);
    rewritten.text
}

/// A solid's product colour, on a part whose shape has none, goes out on
/// the solid and reads back on it, and the box keeps its volume.
#[test]
fn a_solid_shows_its_products_colour() {
    let mut model = Model::new();
    let solid = ogeom_algo::make_box(&mut model, Frame::WORLD, (2.0, 3.0, 4.0), T)
        .unwrap()
        .shape;
    let mut document = Document::over(model);
    let part = document.add_part("block", solid);
    document.set_product_colour(part, SEA).unwrap();
    let import = ogeom_io::read_iges(&ogeom_io::write_iges(&document, T).unwrap(), T).unwrap();
    let back = &import.document;
    assert_eq!(back.colour_of(&import.solids[0]), Some(stated(SEA)));
    let volume =
        ogeom_algo::volume_properties(back.model(), &import.solids[0], Deflection::default(), T)
            .unwrap()
            .mass;
    assert!((volume - 24.0).abs() <= 1e-9, "{volume}");
}

/// What a deck cannot carry is said: a translucent colour goes out opaque,
/// a colour with a component past 1 goes out as none, and an assembly's
/// instance, the writer writing each part once, is not written, nor the
/// colour it gives its part.
#[test]
fn colours_the_deck_cannot_carry_are_reported() {
    let mut model = Model::new();
    let a = line(&mut model, Point::ORIGIN, Point::new(1.0, 0.0, 0.0));
    let b = line(
        &mut model,
        Point::new(0.0, 2.0, 0.0),
        Point::new(1.0, 2.0, 0.0),
    );
    let point = ogeom_algo::make_vertex(&mut model, Point::new(0.0, 0.0, 9.0)).shape;
    let mut document = Document::over(model);
    document.add_part("glass", a.clone());
    document.set_colour(
        &a,
        Colour {
            r: 0.5,
            g: 0.5,
            b: 1.0,
            a: 0.25,
        },
    );
    document.add_part("glare", b.clone());
    document.set_colour(&b, Colour::rgb(1.5, 0.0, 0.0));
    let pin = document.add_part("pin", point);
    let rack = document.add_assembly("rack");
    document
        .add_instance(
            rack,
            pin,
            Transform::translation(Vector::new(5.0, 0.0, 0.0)),
            None,
        )
        .unwrap();
    document.set_instance_colour(rack, 0, SEA).unwrap();
    let written = ogeom_io::write_iges_reported(&document, T).unwrap();
    assert_eq!(
        written.warnings,
        [
            "instance 'pin' of 'pin' in assembly 'rack' is not written: the IGES writer \
             writes each part once, where its own shape stands, and not its placement, \
             nor its colour (0.15, 0.3, 0.9)",
            "colour (0.5, 0.5, 1) has opacity 0.25; an IGES colour definition (314) states \
             none, so it goes out opaque",
            "colour (1.5, 0, 0) has a component outside 0 to 1, which an IGES colour \
             definition (314) cannot state; what it colours goes out uncoloured",
        ]
    );
    let import = ogeom_io::read_iges(&written.text, T).unwrap();
    let back = &import.document;
    assert_eq!(
        back.colour_of(&import.wires[0]),
        Some(Colour::rgb(0.5, 0.5, 1.0))
    );
    assert_eq!(back.colour_of(&import.wires[1]), None);
}

/// A colour component less than half a hundredth of a percent outside 0
/// to 1, as a reader that does not clamp may hand on, goes out as 0 or
/// 100 percent with no warning, on a solid and on a free curve.
#[test]
fn a_component_a_hair_outside_0_to_1_goes_out_on_the_bound() {
    let mut model = Model::new();
    let solid = ogeom_algo::make_box(&mut model, Frame::WORLD, (2.0, 3.0, 4.0), T)
        .unwrap()
        .shape;
    let rod = line(
        &mut model,
        Point::new(0.0, 10.0, 0.0),
        Point::new(5.0, 10.0, 0.0),
    );
    let mut document = Document::over(model);
    document.add_part("hot", solid.clone());
    document.set_colour(&solid, Colour::rgb(1.000_000_1, 0.5, 0.25));
    document.add_part("rod", rod.clone());
    document.set_colour(&rod, Colour::rgb(-4e-8, 0.2, 1.000_04));
    let written = ogeom_io::write_iges_reported(&document, T).unwrap();
    assert!(written.warnings.is_empty(), "{:?}", written.warnings);
    let import = ogeom_io::read_iges(&written.text, T).unwrap();
    let back = &import.document;
    assert_eq!(
        back.colour_of(&import.solids[0]),
        Some(Colour::rgb(1.0, 0.5, 0.25))
    );
    assert_eq!(
        back.colour_of(&import.wires[0]),
        Some(Colour::rgb(0.0, 0.2, 1.0))
    );
}

/// The directory entries of a deck by entity type: each entry's level
/// field (5), colour field (13) and hierarchy digits (the last two of the
/// status field, 9).
fn entries(deck: &str, kind: i64) -> Vec<(i64, i64, String)> {
    let lines: Vec<&str> = deck
        .lines()
        .filter(|l| l.as_bytes().get(72) == Some(&b'D'))
        .collect();
    let field = |line: &str, n: usize| line[8 * (n - 1)..8 * n].trim().to_owned();
    lines
        .chunks(2)
        .filter(|pair| field(pair[0], 1).parse::<i64>().unwrap() == kind)
        .map(|pair| {
            let status = field(pair[0], 9);
            (
                field(pair[0], 5).parse().unwrap(),
                field(pair[1], 3).parse().unwrap(),
                status[status.len() - 2..].to_owned(),
            )
        })
        .collect()
}

/// A coloured wire of one edge of another colour keeps both: it goes out
/// as a composite of that one piece, the composite in the wire's colour
/// and deferring, the piece in the edge's.
#[test]
fn a_one_edge_wire_keeps_its_colour_and_its_edges() {
    let mut model = Model::new();
    let rod = line(&mut model, Point::ORIGIN, Point::new(5.0, 0.0, 0.0));
    let wire = ogeom_algo::make_wire(&mut model, std::slice::from_ref(&rod), T)
        .unwrap()
        .shape;
    let mut document = Document::over(model);
    document.add_part("solo", wire.clone());
    document.set_colour(&wire, SEA);
    document.set_colour(&rod, RUST);
    let written = ogeom_io::write_iges_reported(&document, T).unwrap();
    assert!(written.warnings.is_empty(), "{:?}", written.warnings);
    let composite = entries(&written.text, 102);
    assert_eq!(composite.len(), 1);
    assert_eq!(composite[0].2, "01");
    let import = ogeom_io::read_iges(&written.text, T).unwrap();
    let back = &import.document;
    let edge = &back.model().children_of(&import.wires[0]).unwrap()[0];
    assert_eq!(back.colour_of(&import.wires[0]), Some(stated(SEA)));
    assert_eq!(back.colour_of(edge), Some(stated(RUST)));
}

/// An uncoloured wire on a level with one edge of its own colour: the
/// composite defers (01), so no reader hands its attributes down, and
/// every piece states the wire's level, the coloured one its colour.
#[test]
fn an_uncoloured_composite_with_a_coloured_piece_defers_and_its_pieces_keep_its_level() {
    let mut model = Model::new();
    let corners = [
        Point::ORIGIN,
        Point::new(5.0, 0.0, 0.0),
        Point::new(5.0, 5.0, 0.0),
        Point::new(0.0, 9.0, 0.0),
    ];
    let v = corners.map(|p| ogeom_algo::make_vertex(&mut model, p).shape);
    let edges: Vec<Shape> = (0..3)
        .map(|i| {
            let length = corners[i].distance(corners[i + 1]);
            ogeom_algo::make_edge_between(
                &mut model,
                Curve::Line(LineCurve::segment(corners[i], corners[i + 1], T).unwrap()),
                (0.0, length),
                &v[i],
                &v[i + 1],
                T,
            )
            .unwrap()
            .shape
        })
        .collect();
    let wire = ogeom_algo::make_wire(&mut model, &edges, T).unwrap().shape;
    let mut document = Document::over(model);
    document.add_part("tri", wire.clone());
    document.set_colour(&edges[1], RUST);
    let level = document.add_layer("level 4");
    document.place_on_layer(&wire, level);
    let written = ogeom_io::write_iges_reported(&document, T).unwrap();
    assert!(written.warnings.is_empty(), "{:?}", written.warnings);
    let composite = entries(&written.text, 102);
    assert_eq!(composite.len(), 1);
    assert_eq!(composite[0], (4, 0, "01".to_owned()));
    let pieces = entries(&written.text, 110);
    assert_eq!(pieces.len(), 3);
    for (i, (level, colour, _)) in pieces.iter().enumerate() {
        assert_eq!(*level, 4, "piece {i}");
        assert_eq!(*colour < 0, i == 1, "piece {i}: colour field {colour}");
    }
    let import = ogeom_io::read_iges(&written.text, T).unwrap();
    let back = &import.document;
    let read = back.model().ordered_children_of(&import.wires[0]).unwrap();
    assert_eq!(back.colour_of(&import.wires[0]), None);
    let colours: Vec<_> = read.iter().map(|e| back.colour_of(e)).collect();
    assert_eq!(colours, [None, Some(stated(RUST)), None]);
    assert_eq!(layer_names(back, &import.wires[0]), ["level 4"]);
}
