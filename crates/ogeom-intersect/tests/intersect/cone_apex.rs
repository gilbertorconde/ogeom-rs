#![allow(
    clippy::unwrap_used,
    reason = "test code; a failed unwrap is a failed test"
)]

//! A cylinder whose wall holds a cone's axis passes through the cone's
//! apex, tangent there to a plane through the axis. That plane meets the
//! cone in two generators through the apex, and the section turns from
//! one to the other there.

use ogeom_core::Tolerances;
use ogeom_geom::{
    ConeSurface, Curve2d as _, Curve3d as _, CylinderSurface, Surface as _, SurfaceGeometry,
};
use ogeom_intersect::{IntersectOptions, SurfaceIntersection, intersect_surfaces};
use ogeom_math::{Cone, Cylinder, Direction, Frame, Point, Vector};

const T: Tolerances = Tolerances::millimetres();

fn frame(origin: Point, z: Vector, x: Vector) -> Frame {
    Frame::new(
        origin,
        Direction::new(z, T).unwrap(),
        Direction::new(x, T).unwrap(),
        T,
    )
    .unwrap()
}

/// A drill point's cone, its chart running through the apex to the other
/// nappe, and a drill along its axis whose seam is that axis. Each section
/// lies on both surfaces and its image on each surface stands on it, the
/// apex ends a section, and the pair is answered in full.
#[test]
fn a_cylinder_holding_a_cone_s_axis_meets_it_through_the_apex() {
    let y = Vector::new(0.0, 1.0, 0.0);
    let cone = Cone::new(
        frame(
            Point::new(76.2, 72.39, -158.75),
            y,
            Vector::new(0.0, 0.0, 1.0),
        ),
        3.175,
        1.029_744_257_5,
        T,
    )
    .unwrap();
    let radius = 37.290_221_592_686_67;
    let cylinder = Cylinder::new(
        frame(
            Point::new(76.2 + radius, -40.471_773_826_894_65, -158.75),
            y,
            Vector::new(-1.0, 0.0, 0.0),
        ),
        radius,
        T,
    )
    .unwrap();
    let a: SurfaceGeometry = ConeSurface::new(cone, (-110_000.0, 110_000.0))
        .unwrap()
        .into();
    let b: SurfaceGeometry = CylinderSurface::new(cylinder, (0.0, 221.908_082_722_964))
        .unwrap()
        .into();
    let found = intersect_surfaces(&a, &b, IntersectOptions::default(), T).unwrap();
    let SurfaceIntersection::Along(curves) = found else {
        panic!("the cylinder crosses the cone: {found:?}");
    };
    let apex = cone.apex();
    let mut ends_on_apex = 0;
    for c in &curves {
        let within = c.tolerance + T.confusion();
        let (lo, hi) = c.curve.domain();
        for i in 0..=400 {
            let t = lo + (hi - lo) * f64::from(i) / 400.0;
            let p = c.curve.point_at(t, T).unwrap();
            assert!(cone.distance_to(p) <= within, "off the cone at {p:?}");
            assert!(
                cylinder.distance_to(p) <= within,
                "off the cylinder at {p:?}"
            );
            for (surface, image) in [(&a, &c.on_a), (&b, &c.on_b)] {
                let image = image.as_ref().unwrap();
                let (ilo, ihi) = image.domain();
                let s = ilo + (ihi - ilo) * f64::from(i) / 400.0;
                let at = image.point_at(s, T).unwrap();
                let q = surface.point_at(at.x, at.y, T).unwrap();
                assert!(
                    cone.distance_to(q) <= within * 4.0 && cylinder.distance_to(q) <= within * 4.0,
                    "an image off the section at {q:?}"
                );
            }
        }
        for t in [lo, hi] {
            if c.curve.point_at(t, T).unwrap().distance(apex) <= T.confusion() {
                ends_on_apex += 1;
            }
        }
    }
    assert!(ends_on_apex >= 2, "{ends_on_apex} section ends on the apex");
}
