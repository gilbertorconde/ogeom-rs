//! Offsets of parts from a few millimetres across down to a few hundredths
//! of a micrometre, in a model in millimetres: a box hollowed outward
//! through its open top and a rectangle's outline offset outward. Each
//! result holds what closed forms give it at every size.
#![allow(clippy::unwrap_used, reason = "test code")]

use ogeom_core::Tolerances;
use ogeom_math::{Frame, Point};
use ogeom_mesh::Deflection;
use ogeom_offset::Join;
use ogeom_topo::{Filter, Model, Shape, ShapeType, explore};

const T: Tolerances = Tolerances::millimetres();

/// The points of the vertices of `shape`.
fn corners(model: &Model, shape: &Shape) -> Vec<Point> {
    explore(model, shape, Filter::OfType(ShapeType::Vertex))
        .unwrap()
        .iter()
        .map(|v| model.node(v).unwrap().data().as_vertex().unwrap().point)
        .collect()
}

#[test]
fn a_tiny_box_hollowed_through_its_top_holds_its_closed_forms() {
    let t = 0.2;
    for s in [1.0, 1e-1, 1e-2, 3e-3, 1e-3, 3e-4, 1e-4] {
        let mut model = Model::new();
        let block = ogeom_algo::make_box(&mut model, Frame::WORLD, (4.0 * s, 3.0 * s, 2.0 * s), T)
            .unwrap()
            .shape;
        let top = explore(&model, &block, Filter::OfType(ShapeType::Face))
            .unwrap()
            .into_iter()
            .find(|face| corners(&model, face).iter().all(|p| p.z == 2.0 * s))
            .unwrap();
        // A negative thickness lays the wall outside the faces kept.
        let shell = ogeom_offset::make_thick_solid(&mut model, &block, &[top], -t * s, T)
            .unwrap()
            .shape;
        let report = ogeom_algo::check(&model, &shell, T).unwrap();
        assert!(report.is_valid(), "scale {s}: {report}");
        // The box grown by the wall below and about it, less the box.
        let (outer, inner) = ((4.0 + 2.0 * t) * (3.0 + 2.0 * t) * (2.0 + t), 24.0);
        let volume = (outer - inner) * s.powi(3);
        let height = (outer * (2.0 - t) / 2.0 - inner) / (outer - inner) * s;
        let mass = ogeom_algo::volume_properties(&model, &shell, Deflection::default(), T).unwrap();
        assert!(
            mass.deflection == 0.0 && (mass.mass - volume).abs() <= 1e-9 * volume,
            "scale {s}: volume {} against {volume}, at a deflection of {}",
            mass.mass,
            mass.deflection
        );
        let centre = Point::new(2.0 * s, 1.5 * s, height);
        assert!(
            mass.centre.distance(centre) <= 1e-9 * s,
            "scale {s}: centre {:?} against {centre:?}",
            mass.centre
        );
    }
}

#[test]
fn a_tiny_rectangle_offset_outward_is_the_rectangle_grown() {
    for s in [1.0, 1e-2, 1e-4, 3e-5, 1e-5] {
        let mut model = Model::new();
        let p = |x: f64, y: f64| Point::new(x * s, y * s, 0.0);
        let outline = [p(0.0, 0.0), p(4.0, 0.0), p(4.0, 3.0), p(0.0, 3.0)];
        let wire = ogeom_algo::make_polygon(&mut model, &outline, true, T)
            .unwrap()
            .shape;
        let grown = ogeom_offset::offset_wire(&mut model, &wire, 0.5 * s, Join::Intersection, T)
            .unwrap()
            .shape;
        assert!(ogeom_algo::is_wire_closed(&model, &grown, T).unwrap());
        let edges = explore(&model, &grown, Filter::OfType(ShapeType::Edge)).unwrap();
        assert_eq!(edges.len(), 4, "scale {s}: four sides");
        let found = corners(&model, &grown);
        let want = [p(-0.5, -0.5), p(4.5, -0.5), p(4.5, 3.5), p(-0.5, 3.5)];
        let near = |a: &Point, b: &Point| a.distance(*b) <= 1e-12 * s;
        for corner in &want {
            assert!(
                found.iter().any(|q| near(q, corner)),
                "scale {s}: no corner at {corner:?} among {found:?}"
            );
        }
        for corner in &found {
            assert!(
                want.iter().any(|q| near(q, corner)),
                "scale {s}: a corner at {corner:?} off the grown rectangle"
            );
        }
    }
}
