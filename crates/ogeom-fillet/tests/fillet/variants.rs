//! The chamfer's other spellings, and the corner blends of the sketch plane.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_core::Tolerances;
use ogeom_geom::Curve3d as _;
use ogeom_math::{Frame, Point};
use ogeom_topo::{Filter, ShapeType, explore};

const T: Tolerances = Tolerances::millimetres();

/// The top edge of the box along y at x = 2, z = 2, and the top face z = 2.
fn top_edge_and_face(
    model: &ogeom_topo::Model,
    block: &ogeom_topo::Shape,
) -> (ogeom_topo::Shape, ogeom_topo::Shape) {
    let edge = explore(model, block, Filter::OfType(ShapeType::Edge))
        .unwrap()
        .into_iter()
        .find(|e| {
            ogeom_algo::edge_vertices(model, e)
                .unwrap()
                .is_some_and(|(a, b)| {
                    let p = |v: &ogeom_topo::Shape| {
                        model
                            .node(v)
                            .and_then(|n| n.data().as_vertex().map(|d| d.point))
                            .unwrap()
                    };
                    let (pa, pb) = (p(&a), p(&b));
                    (pa.x - 2.0).abs() < 1e-9
                        && (pa.z - 2.0).abs() < 1e-9
                        && (pb.x - 2.0).abs() < 1e-9
                        && (pb.z - 2.0).abs() < 1e-9
                })
        })
        .expect("the box has that edge");
    let face = explore(model, block, Filter::OfType(ShapeType::Face))
        .unwrap()
        .into_iter()
        .find(|f| {
            ogeom_algo::classify_on_face(model, f, Point::new(1.0, 1.0, 2.0), fine(), T)
                .map(|c| c == ogeom_algo::Containment::In)
                .unwrap_or(false)
        })
        .expect("the box has its top face");
    (edge, face)
}

fn fine() -> ogeom_mesh::Deflection {
    ogeom_mesh::Deflection {
        chord: 1e-3,
        ..ogeom_mesh::Deflection::default()
    }
}

#[test]
fn an_asymmetric_chamfer_cuts_each_face_its_own_distance() {
    let mut model = ogeom_topo::Model::new();
    let block = ogeom_algo::make_box(&mut model, Frame::WORLD, (2.0, 2.0, 2.0), T).unwrap();
    let (edge, top) = top_edge_and_face(&model, &block.shape);

    let (d_top, d_side) = (0.5, 0.25);
    let result = ogeom_fillet::BlendRequest::new()
        .edge(
            edge.clone(),
            ogeom_fillet::Chamfer::Distances {
                face: top.clone(),
                on_face: d_top,
                on_other: d_side,
            },
        )
        .build(&mut model, &block.shape, T)
        .unwrap();

    let diagnosis = ogeom_algo::check(&model, &result.shape, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);

    let props = ogeom_algo::volume_properties(&model, &result.shape, fine(), T).unwrap();
    let exact = 8.0 - d_top * d_side / 2.0 * 2.0;
    assert!(
        (props.mass - exact).abs() < 1e-9,
        "asymmetric chamfer volume {} against {exact}",
        props.mass
    );

    // The named face carries the first distance: the bevel runs from
    // x = 2 − d_top on the top face to z = 2 − d_side on the side.
    let mid = Point::new(2.0 - d_top / 2.0, 1.0, 2.0 - d_side / 2.0);
    let faces = explore(&model, &result.shape, Filter::OfType(ShapeType::Face)).unwrap();
    let on_bevel = faces.iter().any(|f| {
        ogeom_algo::classify_on_face(&model, f, mid, fine(), T)
            .map(|c| c == ogeom_algo::Containment::In)
            .unwrap_or(false)
    });
    assert!(on_bevel, "the bevel runs between the two unequal contacts");
    assert!(result.history.is_deleted(&edge));
}

#[test]
fn a_distance_angle_chamfer_at_forty_five_degrees_is_the_symmetric_one() {
    let mut model = ogeom_topo::Model::new();
    let block = ogeom_algo::make_box(&mut model, Frame::WORLD, (2.0, 2.0, 2.0), T).unwrap();
    let (edge, top) = top_edge_and_face(&model, &block.shape);

    let result = ogeom_fillet::BlendRequest::new()
        .edge(
            edge.clone(),
            ogeom_fillet::Chamfer::Angle {
                face: top.clone(),
                distance: 0.5,
                angle: core::f64::consts::FRAC_PI_4,
            },
        )
        .build(&mut model, &block.shape, T)
        .unwrap();
    let props = ogeom_algo::volume_properties(&model, &result.shape, fine(), T).unwrap();
    let exact = 8.0 - 0.5 * 0.5 / 2.0 * 2.0;
    assert!(
        (props.mass - exact).abs() < 1e-9,
        "45-degree chamfer volume {} against {exact}",
        props.mass
    );
}

#[test]
fn a_distance_angle_chamfer_that_never_meets_the_other_face_is_refused() {
    let mut model = ogeom_topo::Model::new();
    let block = ogeom_algo::make_box(&mut model, Frame::WORLD, (2.0, 2.0, 2.0), T).unwrap();
    let (edge, top) = top_edge_and_face(&model, &block.shape);
    // Parallel to the reference face: the bevel never reaches the other.
    let refused = ogeom_fillet::BlendRequest::new()
        .edge(
            edge.clone(),
            ogeom_fillet::Chamfer::Angle {
                face: top.clone(),
                distance: 0.5,
                angle: core::f64::consts::PI - 1e-6,
            },
        )
        .build(&mut model, &block.shape, T);
    assert!(refused.is_err());
}

/// A rectangle wire in the xy plane, and its corner vertex at (4, 3).
fn rectangle_with_corner(model: &mut ogeom_topo::Model) -> (ogeom_topo::Shape, ogeom_topo::Shape) {
    let corners = [
        Point::new(0.0, 0.0, 0.0),
        Point::new(4.0, 0.0, 0.0),
        Point::new(4.0, 3.0, 0.0),
        Point::new(0.0, 3.0, 0.0),
    ];
    let wire = ogeom_algo::make_polygon(model, &corners, true, T)
        .unwrap()
        .shape;
    let vertex = explore(model, &wire, Filter::OfType(ShapeType::Vertex))
        .unwrap()
        .into_iter()
        .find(|v| {
            model
                .node(v)
                .and_then(|n| n.data().as_vertex().map(|d| d.point))
                .is_some_and(|p| (p.x - 4.0).abs() < 1e-9 && (p.y - 3.0).abs() < 1e-9)
        })
        .expect("the rectangle has that corner");
    (wire, vertex)
}

#[test]
fn a_filleted_corner_becomes_a_tangent_arc() {
    let mut model = ogeom_topo::Model::new();
    let (wire, vertex) = rectangle_with_corner(&mut model);

    let radius = 0.5;
    let result = ogeom_fillet::fillet_corner_2d(&mut model, &wire, &vertex, radius, T).unwrap();

    assert!(ogeom_algo::is_wire_closed(&model, &result.shape, T).unwrap());
    let edges = explore(&model, &result.shape, Filter::OfType(ShapeType::Edge)).unwrap();
    assert_eq!(edges.len(), 5);

    // The arc's midpoint bulges toward the old corner from the centre at
    // (3.5, 2.5): tangency is what places it exactly.
    let arc_mid = Point::new(
        3.5 + radius / core::f64::consts::SQRT_2,
        2.5 + radius / core::f64::consts::SQRT_2,
        0.0,
    );
    let reached = edges.iter().any(|e| {
        let Some(node) = model.node(e) else {
            return false;
        };
        let Some(data) = node.data().as_edge() else {
            return false;
        };
        let Some(ogeom_topo::EdgeRepr::Curve3d { curve, range, .. }) = data.curve3d() else {
            return false;
        };
        let Some(geometry) = model.geometry().curve(*curve) else {
            return false;
        };
        let mid = f64::midpoint(range.0, range.1);
        geometry
            .point_at(mid, T)
            .map(|p| p.is_within(arc_mid, 1e-9))
            .unwrap_or(false)
    });
    assert!(reached, "the arc passes through its tangent midpoint");

    // History: the corner is gone, the arc came from it, both edges trimmed.
    assert!(result.history.is_deleted(&vertex));
    assert_eq!(result.history.generated(&vertex).len(), 1);
}

#[test]
fn a_chamfered_corner_becomes_a_straight_cut() {
    let mut model = ogeom_topo::Model::new();
    let (wire, vertex) = rectangle_with_corner(&mut model);

    let result = ogeom_fillet::chamfer_corner_2d(&mut model, &wire, &vertex, 0.5, 1.0, T).unwrap();
    assert!(ogeom_algo::is_wire_closed(&model, &result.shape, T).unwrap());
    let edges = explore(&model, &result.shape, Filter::OfType(ShapeType::Edge)).unwrap();
    assert_eq!(edges.len(), 5);

    // The cut runs from 0.5 back along the earlier edge to 1.0 along the
    // later; its midpoint says which side got which.
    let cut_mid = Point::new(f64::midpoint(4.0, 3.0), f64::midpoint(2.5, 3.0), 0.0);
    let reached = edges.iter().any(|e| {
        let Some(node) = model.node(e) else {
            return false;
        };
        let Some(data) = node.data().as_edge() else {
            return false;
        };
        let Some(ogeom_topo::EdgeRepr::Curve3d { curve, range, .. }) = data.curve3d() else {
            return false;
        };
        let Some(geometry) = model.geometry().curve(*curve) else {
            return false;
        };
        let mid = f64::midpoint(range.0, range.1);
        geometry
            .point_at(mid, T)
            .map(|p| p.is_within(cut_mid, 1e-9))
            .unwrap_or(false)
    });
    assert!(reached, "the cut runs between its two unequal trims");
}

#[test]
fn a_corner_blend_that_consumes_a_whole_edge_is_refused() {
    let mut model = ogeom_topo::Model::new();
    let (wire, vertex) = rectangle_with_corner(&mut model);
    assert!(ogeom_fillet::fillet_corner_2d(&mut model, &wire, &vertex, 5.0, T).is_err());
}

/// A wire with an arc top: segments up the sides, an arc bulging over.
fn arched_wire(model: &mut ogeom_topo::Model) -> (ogeom_topo::Shape, ogeom_topo::Shape) {
    use ogeom_geom::Curve3d as _;
    let a = Point::new(0.0, 0.0, 0.0);
    let b = Point::new(4.0, 0.0, 0.0);
    let c = Point::new(4.0, 2.0, 0.0);
    let d = Point::new(0.0, 2.0, 0.0);
    let centre = Point::new(2.0, 0.5, 0.0);
    let radius = centre.distance(c);
    let va = ogeom_algo::make_vertex(model, a).shape;
    let vb = ogeom_algo::make_vertex(model, b).shape;
    let vc = ogeom_algo::make_vertex(model, c).shape;
    let vd = ogeom_algo::make_vertex(model, d).shape;
    let seg = |model: &mut ogeom_topo::Model,
               p: (&ogeom_topo::Shape, Point),
               q: (&ogeom_topo::Shape, Point)| {
        let line = ogeom_geom::LineCurve::segment(p.1, q.1, T).unwrap();
        let curve = ogeom_geom::Curve::Line(line);
        let domain = curve.domain();
        ogeom_algo::make_edge_between(model, curve, domain, p.0, q.0, T)
            .unwrap()
            .shape
    };
    // The arc from c to d over the top: angles measured from centre.
    let arc = {
        let x = ogeom_math::Direction::new(c - centre, T).unwrap();
        let frame = ogeom_math::Frame::new(centre, ogeom_math::Direction::Z, x, T).unwrap();
        let circle = ogeom_math::Circle::new(frame, radius, T).unwrap();
        let to_d = d - centre;
        let sweep = to_d
            .dot(frame.y().vector())
            .atan2(to_d.dot(frame.x().vector()));
        ogeom_algo::make_edge_between(
            &mut *model,
            ogeom_geom::Curve::Circle(ogeom_geom::CircleCurve::new(circle)),
            (0.0, sweep),
            &vc,
            &vd,
            T,
        )
        .unwrap()
        .shape
    };
    let e1 = seg(model, (&va, a), (&vb, b));
    let e2 = seg(model, (&vb, b), (&vc, c));
    let e4 = seg(model, (&vd, d), (&va, a));
    let wire = ogeom_algo::make_wire(model, &[e1, e2, arc, e4], T)
        .unwrap()
        .shape;
    let vertex = explore(model, &wire, Filter::OfType(ShapeType::Vertex))
        .unwrap()
        .into_iter()
        .find(|v| {
            model
                .node(v)
                .and_then(|n| n.data().as_vertex().map(|p| p.point))
                .is_some_and(|p| (p.x - 4.0).abs() < 1e-9 && (p.y - 2.0).abs() < 1e-9)
        })
        .expect("the arched wire has its line-arc corner");
    (wire, vertex)
}

#[test]
fn a_line_arc_corner_takes_a_tangent_fillet() {
    let mut model = ogeom_topo::Model::new();
    let (wire, vertex) = arched_wire(&mut model);
    let r = 0.3;
    let result = ogeom_fillet::fillet_corner_2d(&mut model, &wire, &vertex, r, T).unwrap();
    assert!(ogeom_algo::is_wire_closed(&model, &result.shape, T).unwrap());
    let edges = explore(&model, &result.shape, Filter::OfType(ShapeType::Edge)).unwrap();
    assert_eq!(edges.len(), 5);

    // The connector: a circle of the asked radius, tangent to the straight
    // side (centre one radius off the line x = 4) and to the arc (centre
    // radii-summed-or-differenced from the arc's own centre).
    let big_centre = Point::new(2.0, 0.5, 0.0);
    let big_r = big_centre.distance(Point::new(4.0, 2.0, 0.0));
    let connector = edges
        .iter()
        .find_map(|e| {
            let node = model.node(e)?;
            let data = node.data().as_edge()?;
            let ogeom_topo::EdgeRepr::Curve3d { curve, .. } = data.curve3d()? else {
                return None;
            };
            match model.geometry().curve(*curve)? {
                ogeom_geom::Curve::Circle(c) if (c.circle().radius() - r).abs() < 1e-9 => {
                    Some(c.circle())
                }
                _ => None,
            }
        })
        .expect("the fillet arc is in the wire");
    let centre = connector.centre();
    assert!(
        ((4.0 - centre.x).abs() - r).abs() < 1e-9,
        "tangent to the straight side"
    );
    let to_big = centre.distance(big_centre);
    assert!(
        ((to_big - (big_r - r)).abs()).min((to_big - (big_r + r)).abs()) < 1e-9,
        "tangent to the arc: centre distance {to_big} against {big_r} +/- {r}"
    );
    assert!(result.history.is_deleted(&vertex));
}

#[test]
fn a_line_arc_corner_takes_a_chamfer_by_arc_length() {
    let mut model = ogeom_topo::Model::new();
    let (wire, vertex) = arched_wire(&mut model);
    let result = ogeom_fillet::chamfer_corner_2d(&mut model, &wire, &vertex, 0.4, 0.6, T).unwrap();
    assert!(ogeom_algo::is_wire_closed(&model, &result.shape, T).unwrap());
    assert_eq!(
        explore(&model, &result.shape, Filter::OfType(ShapeType::Edge))
            .unwrap()
            .len(),
        5
    );
}

#[test]
fn a_prism_wall_is_a_plane_a_chamfer_can_melt_into() {
    // A prism's straight walls are planes, so the wedge's same-domain melt
    // works on them.
    let mut model = ogeom_topo::Model::new();
    let base = ogeom_algo::make_box(&mut model, Frame::WORLD, (2.0, 2.0, 1.0), T).unwrap();
    let profile = explore(&model, &base.shape, Filter::OfType(ShapeType::Face))
        .unwrap()
        .into_iter()
        .find(|f| {
            ogeom_algo::classify_on_face(&model, f, Point::new(1.0, 1.0, 1.0), fine(), T)
                .map(|c| c == ogeom_algo::Containment::In)
                .unwrap_or(false)
        })
        .expect("the base has its top face");
    let solid = ogeom_algo::make_prism(
        &mut model,
        &profile,
        ogeom_math::Vector::new(0.0, 0.0, 2.0),
        T,
    )
    .unwrap()
    .shape;
    let edge = explore(&model, &solid, Filter::OfType(ShapeType::Edge))
        .unwrap()
        .into_iter()
        .find(|e| {
            ogeom_algo::edge_vertices(&model, e)
                .unwrap()
                .is_some_and(|(a, b)| {
                    let p = |v: &ogeom_topo::Shape| {
                        let d = model
                            .node(v)
                            .and_then(|n| n.data().as_vertex().map(|d| d.point))
                            .unwrap();
                        v.transform(model.datums()).unwrap().apply(d)
                    };
                    let (pa, pb) = (p(&a), p(&b));
                    (pa.x - 2.0).abs() < 1e-9
                        && (pa.y - 0.0).abs() < 1e-9
                        && (pb.x - 2.0).abs() < 1e-9
                        && (pb.y - 0.0).abs() < 1e-9
                        && (pa.z - pb.z).abs() > 1.5
                })
        })
        .expect("the prism has its vertical edge");
    let result = ogeom_fillet::BlendRequest::new()
        .chamfer([edge.clone()], 0.5)
        .build(&mut model, &solid, T)
        .unwrap();
    let props = ogeom_algo::volume_properties(&model, &result.shape, fine(), T).unwrap();
    let exact = 8.0 - 0.5 * 0.5 / 2.0 * 2.0;
    assert!(
        (props.mass - exact).abs() < 1e-9,
        "prism chamfer volume {} against {exact}",
        props.mass
    );
}
