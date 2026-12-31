//! Normals of surfaces a few micrometres across and less, in a model in
//! millimetres: a chart's cross product is an area, so it falls below the
//! confusion distance long before the surface does, and the normal is
//! still the closed form's everywhere off a pole.
#![allow(clippy::unwrap_used, reason = "test code")]

use ogeom_core::Tolerances;
use ogeom_geom::{SphereSurface, Surface as _, TorusSurface};
use ogeom_math::{Frame, Sphere, Torus, Vector};

const T: Tolerances = Tolerances::millimetres();

/// From a ball 3 mm across down to one 0.3 µm across.
const SCALES: [f64; 7] = [1.0, 1e-1, 1e-2, 3e-3, 1e-3, 3e-4, 1e-4];

/// The chart points the normals are read at, clear of any pole.
const AT: [(f64, f64); 4] = [(0.3, 0.2), (2.0, -0.9), (4.5, 1.1), (5.9, 0.0)];

fn near(found: Vector, want: Vector) -> bool {
    (found - want).magnitude() <= 1e-12
}

#[test]
fn a_tiny_sphere_has_its_closed_form_normal_off_its_poles() {
    for s in SCALES {
        let sphere = SphereSurface::new(Sphere::new(Frame::WORLD, 1.5 * s, T).unwrap());
        for (u, v) in AT {
            let want = Vector::new(v.cos() * u.cos(), v.cos() * u.sin(), v.sin());
            let found = sphere.normal_at(u, v, T).unwrap().vector();
            assert!(near(found, want), "scale {s} at ({u}, {v}): {found:?}");
        }
        // At a pole the chart determines no normal, at any size.
        assert!(
            sphere
                .normal_at(1.0, core::f64::consts::FRAC_PI_2, T)
                .is_err()
        );
    }
}

#[test]
fn a_tiny_torus_has_its_closed_form_normal_everywhere() {
    for s in SCALES {
        let torus = TorusSurface::new(Torus::new(Frame::WORLD, 0.6 * s, 0.12 * s, T).unwrap());
        for (u, v) in AT {
            let want = Vector::new(v.cos() * u.cos(), v.cos() * u.sin(), v.sin());
            let found = torus.normal_at(u, v, T).unwrap().vector();
            assert!(near(found, want), "scale {s} at ({u}, {v}): {found:?}");
        }
    }
}
