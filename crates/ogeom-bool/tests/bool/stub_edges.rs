//! Edges without a curve where a run of edges falls within one loose
//! vertex, on a surface that is regular there.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_core::{Tolerance, Tolerances};
use ogeom_geom::PlanarCurve;
use ogeom_math::{Direction, Frame, KnotVector, Point, Point2};
use ogeom_topo::{EdgeData, EdgeRepr, FaceData, Model, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

fn segment(from: Point2, to: Point2) -> PlanarCurve {
    let knots = KnotVector::clamped_uniform(1, 2).unwrap();
    PlanarCurve::BSpline(ogeom_geom::BSpline2d::new(knots, vec![from, to], T).unwrap())
}

#[test]
fn stubs_at_a_loose_corner_of_a_plane_weld_as_boundary() {
    // A box's top, its corner (2, 2, 1) a vertex of radius 1e-3, walked
    // in a zigzag a file leaves there: edges with no curve from the corner
    // to B, from B to C and from C back to the corner, B and C 2e-4 off it
    // along the top's two sides.
    // The plane does not collapse along those edges: they are stubs of
    // boundary, not poles, and weld as boundary does. Read as poles, whose
    // ends are never welded and kept apart, their pieces would hang and
    // every boolean on the top would be refused.
    let mut model = Model::new();
    let solid = ogeom_algo::make_box(&mut model, Frame::WORLD, (2.0, 2.0, 1.0), T)
        .unwrap()
        .shape;
    let corner = Point::new(2.0, 2.0, 1.0);
    let v = explore_unique(&model, &solid, ShapeType::Vertex)
        .unwrap()
        .into_iter()
        .find(|v| {
            model
                .node(v)
                .and_then(|n| n.data().as_vertex())
                // The box's corner, placed exactly by its construction.
                .is_some_and(|d| d.point.distance(corner) <= 1e-12)
        })
        .unwrap();
    model.widen(&v, Tolerance::new(1e-3).unwrap()).unwrap();

    let shell = model.children_of(&solid).unwrap()[0].clone();
    let faces = model.children_of(&shell).unwrap();
    let top_at = faces
        .iter()
        .position(|f| {
            explore_unique(&model, f, ShapeType::Vertex)
                .unwrap()
                .iter()
                .all(|w| {
                    model
                        .node(w)
                        .and_then(|n| n.data().as_vertex())
                        // A vertex of the top face, at z = 1 exactly.
                        .is_some_and(|d| (d.point.z - 1.0).abs() <= 1e-12)
                })
        })
        .unwrap();
    let top = faces[top_at].clone();
    let data = model.node(&top).unwrap().data().as_face().unwrap().clone();
    let surface = model.geometry().surface(data.surface).unwrap().clone();
    let chart = |p: Point| -> Point2 {
        let (u, w) = ogeom_algo::project_on_surface(&surface, p, 16, T)
            .unwrap()
            .parameters;
        Point2::new(u, w)
    };
    let (b, c) = (
        Point::new(2.0 - 2e-4, 2.0, 1.0),
        Point::new(2.0, 2.0 - 2e-4, 1.0),
    );
    let (ca, cb, cc) = (chart(corner), chart(b), chart(c));
    let pcurve_edge = |model: &mut Model, from: Point2, to: Point2| {
        let id = model.geometry_mut().add_pcurve(segment(from, to));
        let mut edge = EdgeData::new();
        edge.degenerate = true;
        edge.add(EdgeRepr::PCurve {
            curve: id,
            surface: data.surface,
            location: data.location.clone(),
            range: (0.0, 1.0),
        });
        model.add_edge(edge, &[v.clone(), v.clone()]).unwrap()
    };
    let wire = model.children_of(&top).unwrap()[0].clone();
    let ring = model.children_of(&wire).unwrap();
    // The face walks its ring forward or backward; the zigzag goes where
    // the ring reaches the corner, walked the ring's way.
    let reversed = top.orientation() == ogeom_topo::Orientation::Reversed;
    let at = ring
        .iter()
        .position(|e| {
            let occurrence = if reversed { e.reversed() } else { e.clone() };
            ogeom_algo::edge_vertices(&model, &occurrence)
                .unwrap()
                .is_some_and(|(_, end)| end.is_same(&v))
        })
        .unwrap();
    let (first, micro, last) = if reversed {
        (
            pcurve_edge(&mut model, cc, ca).reversed(),
            pcurve_edge(&mut model, cb, cc).reversed(),
            pcurve_edge(&mut model, ca, cb).reversed(),
        )
    } else {
        (
            pcurve_edge(&mut model, ca, cb),
            pcurve_edge(&mut model, cb, cc),
            pcurve_edge(&mut model, cc, ca),
        )
    };
    let mut edges = ring.clone();
    let zigzag = if reversed {
        [last, micro, first]
    } else {
        [first, micro, last]
    };
    let insert = if reversed { at } else { at + 1 };
    for (k, e) in zigzag.into_iter().enumerate() {
        edges.insert(insert + k, e);
    }
    let new_wire = model.add_wire(&edges).unwrap();
    let new_top = model
        .add_face(
            FaceData::new(data.surface, data.location.clone()),
            &[new_wire],
        )
        .unwrap()
        .oriented(top.orientation());
    let mut new_faces = faces.clone();
    new_faces[top_at] = new_top;
    let new_shell = model
        .add_shell(&new_faces)
        .unwrap()
        .oriented(shell.orientation());
    let stubbed = model.add_solid(&[new_shell]).unwrap();
    let found = ogeom_algo::check(&model, &stubbed, T).unwrap();
    assert!(found.is_valid(), "the stubbed box: {:?}", found.problems);

    // A block through the top, far from the corner.
    let block = ogeom_algo::make_box(
        &mut model,
        Frame::new(Point::new(0.5, -1.0, 0.5), Direction::Z, Direction::X, T).unwrap(),
        (0.5, 4.0, 1.0),
        T,
    )
    .unwrap()
    .shape;
    let joined = ogeom_bool::fuse(&mut model, &stubbed, &block, T).unwrap();
    let solids = explore_unique(&model, &joined.shape, ShapeType::Solid).unwrap();
    assert_eq!(solids.len(), 1, "one solid");
    let found = ogeom_algo::check(&model, &joined.shape, T).unwrap();
    assert!(found.is_valid(), "{:?}", found.problems);
}
