//! Rounds on parts from a few millimetres across down to a few tenths of a
//! micrometre, in a model in millimetres: a cylinder's top edge rounded.
//! The result is valid and holds the volume and area worked in closed form,
//! to rounding, at every size.
#![allow(clippy::unwrap_used, reason = "test code")]

use core::f64::consts::PI;

use ogeom_core::Tolerances;
use ogeom_math::Frame;
use ogeom_mesh::Deflection;
use ogeom_topo::{ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

#[test]
fn a_tiny_cylinder_with_its_top_edge_rounded_holds_its_closed_forms() {
    for s in [1.0, 1e-1, 1e-2, 3e-3, 1e-3, 3e-4, 1e-4] {
        let mut model = ogeom_topo::Model::new();
        let drum = ogeom_algo::make_cylinder(&mut model, Frame::WORLD, s, 2.0 * s, T)
            .unwrap()
            .shape;
        let top: Vec<_> = explore_unique(&model, &drum, ShapeType::Edge)
            .unwrap()
            .into_iter()
            .filter(|edge| {
                explore_unique(&model, edge, ShapeType::Vertex)
                    .unwrap()
                    .iter()
                    .all(|v| model.node(v).unwrap().data().as_vertex().unwrap().point.z == 2.0 * s)
            })
            .collect();
        let rho = 0.2 * s;
        let rounded = ogeom_fillet::BlendRequest::new()
            .round(top, rho)
            .build(&mut model, &drum, T)
            .unwrap()
            .shape;
        let report = ogeom_algo::check(&model, &rounded, T).unwrap();
        assert!(report.is_valid(), "scale {s}: {report}");
        // By Pappus about the axis: the corner taken off is the square of
        // side rho less a quarter disc, its centroid (10 - 3 pi) / (12 - 3 pi)
        // rho in from the corner; the round is a quarter arc, its centroid
        // 2 rho / pi out from the arc's centre.
        let corner = rho * rho * (1.0 - PI / 4.0);
        let corner_at = s - rho * (10.0 - 3.0 * PI) / (12.0 - 3.0 * PI);
        let volume = 2.0 * PI * s.powi(3) - 2.0 * PI * corner_at * corner;
        let round = PI * rho / 2.0 * 2.0 * PI * (s - rho + 2.0 * rho / PI);
        let area = 2.0 * PI * s * s + 4.0 * PI * s * s
            - PI * (s * s - (s - rho) * (s - rho))
            - 2.0 * PI * s * rho
            + round;
        let deflection = Deflection::default();
        let mass = ogeom_algo::volume_properties(&model, &rounded, deflection, T).unwrap();
        let skin = ogeom_algo::surface_properties(&model, &rounded, deflection, T).unwrap();
        for (what, found, want) in [("volume", &mass, volume), ("area", &skin, area)] {
            assert!(
                found.deflection == 0.0 && (found.mass - want).abs() <= 1e-9 * want,
                "scale {s}: {what} {} against {want}, at a deflection of {}",
                found.mass,
                found.deflection
            );
        }
        let off_axis = mass.centre.x.hypot(mass.centre.y);
        assert!(off_axis <= 1e-9 * s, "scale {s}: centre {:?}", mass.centre);
    }
}
