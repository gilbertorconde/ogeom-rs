//! A long plane face lying across its chart's axes: an `L` by one by one
//! prism turned skew, its ends framed through a corner along their
//! normal, so each end's rectangle runs diagonally across the chart. The
//! chart integral must sweep the face as it lies, not the `L^2` of chart
//! a start at fixed `u` would sweep, which rounds by `L / w` times a
//! sample's rounding. Each measure holds to its closed form at deflection
//! zero, to a few samples' rounding of the prism's corners.
#![allow(clippy::unwrap_used, reason = "test code")]

use ogeom_algo::{make_face, make_polygon, make_prism, surface_properties, volume_properties};
use ogeom_core::Tolerances;
use ogeom_geom::PlaneSurface;
use ogeom_math::{Direction, Frame, Plane, Point, Vector};
use ogeom_mesh::Deflection;
use ogeom_topo::{Model, Shape};

const T: Tolerances = Tolerances::millimetres();

/// The prism `L` along `e1`, one along `e2` and one along their normal,
/// from the corner `o`, and its three edge directions.
fn leaning_prism(m: &mut Model, o: Point, length: f64) -> (Shape, [Vector; 3]) {
    let e1 = Vector::new(1.0, 2.0, 3.0).normalized(T).unwrap();
    let e2 = Vector::new(2.0, -1.0, 0.0).normalized(T).unwrap();
    let n = e1.cross(e2);
    let at = |a: f64, b: f64| o + e1 * a + e2 * b;
    let corners = [at(0.0, 0.0), at(length, 0.0), at(length, 1.0), at(0.0, 1.0)];
    let wire = make_polygon(m, &corners, true, T).unwrap().shape;
    let plane = Plane::through(corners[0], Direction::new(n, T).unwrap());
    let end = make_face(m, PlaneSurface::new(plane).into(), &[wire], T)
        .unwrap()
        .shape;
    (make_prism(m, &end, n, T).unwrap().shape, [e1, e2, n])
}

#[test]
fn a_long_prism_across_its_ends_charts_has_its_closed_measures() {
    for (length, o) in [
        (1e5, Point::ORIGIN),
        (1e6, Point::ORIGIN),
        (1e6, Point::new(1e6, -1e6, 1e6)),
    ] {
        let case = format!("{length:e} long at {o:?}");
        let mut m = Model::new();
        let (prism, [e1, e2, n]) = leaning_prism(&mut m, o, length);
        // A corner stands to `eps` of its distance from the origin, and
        // the prism is one wide: its measures hold to that share.
        let within = 8.0 * f64::EPSILON * (length + o.to_vector().magnitude());
        let got = volume_properties(&m, &prism, Deflection::default(), T).unwrap();
        assert!(
            got.deflection == 0.0 && (got.mass - length).abs() <= within * length,
            "{case}: volume {} at a deflection of {}",
            got.mass,
            got.deflection
        );
        let centre = o + e1 * (length / 2.0) + e2 * 0.5 + n * 0.5;
        let off = (got.centre - centre).magnitude();
        assert!(off <= within * length, "{case}: centre {off} off");
        // About the centre, `diag(2, L^2 + 1, L^2 + 1) L / 12` in the
        // prism's own directions.
        let (along, across) = (length * 2.0 / 12.0, length * (length * length + 1.0) / 12.0);
        let a = [e1.x, e1.y, e1.z];
        for (i, row) in got.inertia.rows.iter().enumerate() {
            for (j, &value) in row.iter().enumerate() {
                let identity = if i == j { across } else { 0.0 };
                let want = identity + (along - across) * a[i] * a[j];
                assert!(
                    (value - want).abs() <= within * across,
                    "{case}: inertia [{i}][{j}] {value} against {want}"
                );
            }
        }
        let area = surface_properties(&m, &prism, Deflection::default(), T).unwrap();
        let want = 4.0 * length + 2.0;
        assert!(
            area.deflection == 0.0 && (area.mass - want).abs() <= within * want,
            "{case}: area {} at a deflection of {}",
            area.mass,
            area.deflection
        );
    }
}

/// A unit cube drawn on the world's `xy` plane far out: the faces across
/// its axes are rectangles of charts framed at the origin, their
/// parameters as large as the distance. Its inertia is `1/6` about each
/// axis, and holds to the cube's own rounding, not to the distance's.
#[test]
fn a_cube_drawn_far_out_on_a_plane_at_the_origin_keeps_its_inertia() {
    for far in [1e4, 1e5, 1e6] {
        let mut m = Model::new();
        let at = |a: f64, b: f64| Point::new(far + a, far / 2.0 + b, 0.0);
        let corners = [at(0.0, 0.0), at(1.0, 0.0), at(1.0, 1.0), at(0.0, 1.0)];
        let wire = make_polygon(&mut m, &corners, true, T).unwrap().shape;
        let plane = PlaneSurface::new(Plane::new(Frame::WORLD));
        let end = make_face(&mut m, plane.into(), &[wire], T).unwrap().shape;
        let cube = make_prism(&mut m, &end, Vector::Z, T).unwrap().shape;
        let got = volume_properties(&m, &cube, Deflection::default(), T).unwrap();
        assert!(got.deflection == 0.0 && (got.mass - 1.0).abs() < 1e-13);
        for (i, row) in got.inertia.rows.iter().enumerate() {
            for (j, &value) in row.iter().enumerate() {
                let want = if i == j { 1.0 / 6.0 } else { 0.0 };
                assert!(
                    (value - want).abs() < 1e-14,
                    "{far:e} out: inertia [{i}][{j}] {value} against {want}"
                );
            }
        }
    }
}
