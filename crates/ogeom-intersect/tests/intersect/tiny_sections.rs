#![allow(
    clippy::unwrap_used,
    reason = "test code; a failed unwrap is a failed test"
)]

//! A plane parallel to a torus's axis and off it, crossing the tube on
//! both sides of the hole, meets the torus in two loops at every size, a
//! torus a few millimetres across or a few tenths of a millimetre, in a
//! model in millimetres.

use ogeom_core::Tolerances;
use ogeom_geom::{Curve3d as _, PlaneSurface, SurfaceGeometry, TorusSurface};
use ogeom_intersect::{IntersectOptions, Marching, SurfaceIntersection, intersect_surfaces};
use ogeom_math::{Direction, Frame, Plane, Point, Torus};

const T: Tolerances = Tolerances::millimetres();

#[test]
fn a_plane_beside_a_tiny_torus_axis_meets_it_in_two_loops() {
    for s in [1.0, 1e-2, 1e-3, 5e-4, 3e-4, 1e-4] {
        let (major, minor, off) = (s, 0.3 * s, 0.2 * s);
        let torus: SurfaceGeometry =
            TorusSurface::new(Torus::new(Frame::WORLD, major, minor, T).unwrap()).into();
        let plane: SurfaceGeometry = PlaneSurface::over(
            Plane::through(Point::new(off, 0.0, 0.0), Direction::X),
            (-4.0 * s, 4.0 * s),
            (-4.0 * s, 4.0 * s),
        )
        .unwrap()
        .into();
        // The chord a boolean asks of a pair of faces this size.
        let chord = (8.0 * s * 1e-7_f64).max(T.confusion() * 0.5);
        let options = IntersectOptions {
            tolerance: chord,
            marching: Marching {
                chord,
                ..Marching::default()
            },
        };
        let met = intersect_surfaces(&plane, &torus, options, T).unwrap();
        let SurfaceIntersection::Along(curves) = met else {
            panic!("at a scale of {s}: {met:?}");
        };
        assert_eq!(curves.len(), 2, "at a scale of {s}");
        // Each loop lies in the plane and on the tube, whose points stand
        // the minor radius off the centre circle.
        for curve in &curves {
            let (t0, t1) = curve.curve.domain();
            for k in 0..=64 {
                let p = curve
                    .curve
                    .point_at(t0 + (t1 - t0) * f64::from(k) / 64.0, T)
                    .unwrap();
                let off_plane = (p.x - off).abs();
                let off_tube = ((p.x.hypot(p.y) - major).hypot(p.z) - minor).abs();
                let within = curve.tolerance + T.confusion();
                assert!(
                    off_plane <= within && off_tube <= within,
                    "at a scale of {s}: {p:?} stands {off_plane:e} off the plane and \
                     {off_tube:e} off the tube"
                );
            }
        }
    }
}
