//! A body that comes in failing its check, broken far from a marched
//! round: the round is judged on what it did, and the input's own problems,
//! carried over unchanged by the tool's boolean, are left as they came.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_core::Tolerances;
use ogeom_geom::{Curve3d as _, Offset2d, PlanarCurve};
use ogeom_math::{Direction, Frame, Point, Vector};
use ogeom_topo::{EdgeRepr, Model, NodeData, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

fn dir(v: Vector) -> Direction {
    Direction::new(v, T).unwrap()
}

/// Whether `edge` runs, at nine points along it, where `on` holds.
fn runs_on(model: &Model, edge: &Shape, on: &dyn Fn(Point) -> bool) -> bool {
    let Some((c, (a, b))) = ogeom_algo::placed_edge_curve(model, edge, T).unwrap() else {
        return false;
    };
    (0..=8).all(|i| on(c.point_at(a + (b - a) * f64::from(i) / 8.0, T).unwrap()))
}

/// A tube of radius 1 up Z from the origin, six long, and an arm of
/// radius 0.7 from (0, 0, 2) along (cos 43°, 0, sin 43°): the crease
/// between them, in its two arcs, is rounded by marched bands. Every node
/// is its own, as an imported body's are.
fn arm_on_a_tube(model: &mut Model) -> (Shape, Vec<Shape>) {
    let beta = 43.0_f64.to_radians();
    let frame = Frame::new(Point::ORIGIN, dir(Vector::Z), dir(-Vector::X), T).unwrap();
    let tube = ogeom_algo::make_cylinder(model, frame, 1.0, 6.0, T)
        .unwrap()
        .shape;
    let a = Vector::new(beta.cos(), 0.0, beta.sin());
    let n = Vector::new(-beta.sin(), 0.0, beta.cos());
    let seam = 80.6_f64.to_radians();
    let foot = Point::new(0.0, 0.0, 2.0);
    let frame = Frame::new(
        foot,
        dir(a),
        dir(n * seam.cos() + Vector::Y * seam.sin()),
        T,
    )
    .unwrap();
    let arm = ogeom_algo::make_cylinder(model, frame, 0.7, 3.0, T)
        .unwrap()
        .shape;
    let s = ogeom_bool::fuse(model, &tube, &arm, T).unwrap().shape;
    let s = explore_unique(model, &s, ShapeType::Solid).unwrap()[0].clone();
    let s = ogeom_algo::baked_where_placed(model, &s, T).unwrap().shape;
    let crease: Vec<Shape> = explore_unique(model, &s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            runs_on(model, e, &|p| {
                let d = p - foot;
                (p.x.hypot(p.y) - 1.0).abs() < 1e-6
                    && ((d - a * d.dot(a)).magnitude() - 0.7).abs() < 1e-5
            })
        })
        .collect();
    assert_eq!(crease.len(), 2, "the crease, in two arcs");
    (s, crease)
}

/// The tube's foot, far below the crease, has the pcurve of its rim in the
/// foot's plane moved a hundredth off in its chart, which the check reads
/// as problems the round never comes near. The round is built, and the
/// result has those problems and no others.
#[test]
fn a_marched_round_far_from_a_broken_face_keeps_the_input_s_problems_and_no_more() {
    let mut model = Model::new();
    let (solid, crease) = arm_on_a_tube(&mut model);
    let rim = explore_unique(&model, &solid, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .find(|e| runs_on(&model, e, &|p| p.z.abs() < 1e-9))
        .expect("the tube's foot rim");
    let NodeData::Edge(data) = model.node(&rim).unwrap().data().clone() else {
        panic!("not an edge")
    };
    let original = data
        .representations
        .iter()
        .find_map(|r| match r {
            EdgeRepr::PCurve { curve, surface, .. }
                if matches!(
                    model.geometry().surface(*surface),
                    Some(ogeom_geom::SurfaceGeometry::Plane(_))
                ) =>
            {
                Some(*curve)
            }
            _ => None,
        })
        .expect("the rim's pcurve on the foot's plane");
    let basis = model.geometry().pcurve(original).unwrap().clone();
    let moved = model
        .geometry_mut()
        .add_pcurve(PlanarCurve::Offset(Box::new(
            Offset2d::new(basis, 0.01).unwrap(),
        )));
    if let Some(NodeData::Edge(data)) = model.node_mut(&rim).map(ogeom_topo::TShape::data_mut) {
        for r in &mut data.representations {
            if let EdgeRepr::PCurve { curve, .. } = r
                && *curve == original
            {
                *curve = moved;
                break;
            }
        }
    }
    let mut before: Vec<String> = ogeom_algo::check(&model, &solid, T)
        .unwrap()
        .problems
        .into_iter()
        .map(|p| p.what)
        .collect();
    assert!(!before.is_empty(), "the foot reads broken");

    let rounded = ogeom_fillet::BlendRequest::new()
        .round(crease.iter().cloned(), 0.2)
        .build(&mut model, &solid, T)
        .unwrap()
        .shape;
    let mut after: Vec<String> = ogeom_algo::check(&model, &rounded, T)
        .unwrap()
        .problems
        .into_iter()
        .map(|p| p.what)
        .collect();
    after.sort();
    before.sort();
    assert_eq!(after, before);
}
