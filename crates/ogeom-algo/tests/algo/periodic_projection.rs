//! A periodic spline's edge projected onto a plane: an edge over any part
//! of the spline, whole periods off its domain or across its seam, projects
//! to the spline's own plane curve over the edge's range.
#![allow(clippy::unwrap_used, reason = "test code")]

use ogeom_algo::{ProjectedCurve, make_edge, project_edge_onto_plane};
use ogeom_core::Tolerances;
use ogeom_geom::{BSplineCurve, Curve, Curve2d as _, Curve3d as _};
use ogeom_math::{Plane, Point};
use ogeom_topo::Model;

const T: Tolerances = Tolerances::millimetres();

#[test]
fn a_periodic_splines_edge_across_its_seam_or_a_period_off_projects() {
    let ring: Vec<Point> = (0..8)
        .map(|i| {
            let a = f64::from(i) * std::f64::consts::TAU / 8.0;
            let r = 10.0 + f64::from(i % 3);
            Point::new(r * a.cos(), r * a.sin(), 0.0)
        })
        .collect();
    let spline = BSplineCurve::periodic(&ring, 3, T).unwrap();
    let (a, b) = spline.domain();
    let period = b - a;
    for range in [
        (a + period + 0.5, a + period + 2.0),
        (a + 6.5, a + 9.5),
        (a - 1.0, a + 2.0),
    ] {
        let mut model = Model::new();
        let edge = make_edge(&mut model, Curve::BSpline(spline.clone()), range, T)
            .unwrap()
            .shape;
        let ProjectedCurve::BSpline { curve, .. } =
            project_edge_onto_plane(&model, &edge, &Plane::XY, T).unwrap()
        else {
            panic!("{range:?}: a spline projects to a spline");
        };
        assert_eq!(curve.domain(), range);
        for i in 0..=8 {
            let t = range.0 + (range.1 - range.0) * f64::from(i) / 8.0;
            let (flat, solid) = (
                curve.point_at(t, T).unwrap(),
                spline.point_at(t, T).unwrap(),
            );
            let gap = (flat.x - solid.x).hypot(flat.y - solid.y);
            assert!(gap < 1e-12, "{range:?} at {t}: {gap:e}");
        }
    }
}
