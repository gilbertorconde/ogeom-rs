//! A tube wall a micrometre thick, revolved from a box's face a million
//! from the origin, and its common with a box. The faces either side of
//! the wall carry fluxes some `1e5` times the volume between them, so the
//! volume is what their cancellation leaves. The tube holds to its closed
//! form; the common, whose section edges at a million stand to that
//! distance's rounding, measures as the same solid moved to the origin,
//! and at the origin its closed form. Every reading is at deflection zero.
#![allow(clippy::unwrap_used, reason = "test code")]

use core::f64::consts::{PI, TAU};

use ogeom_algo::{
    MassProperties, baked_shape, make_box, make_revolution, shape_bounds, surface_properties,
    transformed, volume_properties,
};
use ogeom_core::Tolerances;
use ogeom_math::{Axis, Direction, Frame, Point, Transform};
use ogeom_mesh::Deflection;
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// The frame the case stands in: the world's axes, from `o`.
fn frame(o: Point, at: (f64, f64, f64)) -> Frame {
    Frame::new(
        Point::new(o.x + at.0, o.y + at.1, o.z + at.2),
        Direction::Z,
        Direction::X,
        T,
    )
    .unwrap()
}

/// The tube and its common with the box, from `o`: the face on `y = 0.5`
/// of the box `(1, 0.5, 0)` sized `(1e-6, 0.1, 1)`, revolved a whole turn
/// about the line through `(0.5, 0.5, 0)` along `z`, and the box `(0.4,
/// -0.2, 0.2)` sized `(0.4, 0.4, 0.6)`.
fn tube_and_common(m: &mut Model, o: Point) -> (Shape, Shape) {
    let slab = make_box(m, frame(o, (1.0, 0.5, 0.0)), (1e-6, 0.1, 1.0), T)
        .unwrap()
        .shape;
    let on = o.y + 0.5;
    let face = explore_unique(m, &slab, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| {
            let c = surface_properties(m, f, Deflection::default(), T)
                .unwrap()
                .centre;
            (c.y - on).abs() < 1e-3 && (c.x - (o.x + 1.0)).abs() < 1e-3
        })
        .unwrap();
    let axis = Axis::new(Point::new(o.x + 0.5, o.y + 0.5, o.z), Direction::Z);
    let tube = make_revolution(m, &face, axis, TAU, T).unwrap().shape;
    let block = make_box(m, frame(o, (0.4, -0.2, 0.2)), (0.4, 0.4, 0.6), T)
        .unwrap()
        .shape;
    let common = ogeom_bool::common(m, &tube, &block, T).unwrap().shape;
    (tube, common)
}

fn measured(m: &Model, shape: &Shape) -> MassProperties {
    let got = volume_properties(m, shape, Deflection::default(), T).unwrap();
    assert!(
        got.deflection == 0.0,
        "measured at a deflection of {}",
        got.deflection
    );
    got
}

/// The area of the band between radii `q0` and `q1` over `x` in `[xl,
/// xh]` below the axis: the integral over the radius of the arc's length,
/// `q (asin(xh / q) - asin(xl / q))`, taken by the three-point rule, whose
/// miss over a band `1e-6` across is far below rounding.
fn band(q0: f64, q1: f64, xl: f64, xh: f64) -> f64 {
    let arc = |q: f64| q * ((xh / q).asin() - (xl / q).asin());
    let (half, middle) = ((q1 - q0) / 2.0, f64::midpoint(q0, q1));
    let node = 0.6_f64.sqrt() * half;
    half * (5.0 * arc(middle - node) + 8.0 * arc(middle) + 5.0 * arc(middle + node)) / 9.0
}

#[test]
fn a_thin_tube_far_out_has_its_closed_volume_centre_and_inertia() {
    let o = Point::new(1e6, -1e6, 1e6);
    let mut m = Model::new();
    let (tube, _) = tube_and_common(&mut m, o);
    // The radii and height as stored: each a difference of coordinates a
    // million out, which Sterbenz makes exact.
    let axis_x = o.x + 0.5;
    let (q0, q1) = ((o.x + 1.0) - axis_x, ((o.x + 1.0) + 1e-6) - axis_x);
    let h = (o.z + 1.0) - o.z;
    let volume = PI * (q1 - q0) * (q1 + q0) * h;
    let got = measured(&m, &tube);
    // Each wall's flux is about the drum it bounds, `pi q^2 h`, and the
    // volume is their difference: it holds to a few roundings of that.
    let within = 16.0 * f64::EPSILON * PI * q1 * q1 * h;
    assert!(
        (got.mass - volume).abs() <= within,
        "volume {} against {volume}",
        got.mass
    );
    let centre = Point::new(axis_x, o.y + 0.5, o.z + 0.5);
    let off = (got.centre - centre).magnitude();
    assert!(
        off <= 8.0 * f64::EPSILON * centre.to_vector().magnitude(),
        "centre {off} off"
    );
    let squares = q0 * q0 + q1 * q1;
    let (along, across) = (
        volume * squares / 2.0,
        volume * (3.0 * squares + h * h) / 12.0,
    );
    // Likewise the second moments' fluxes, about the drum's times a
    // squared length of the tube.
    let within = 64.0 * f64::EPSILON * PI * q1 * q1 * h * (q1 * q1 + h * h);
    for (i, row) in got.inertia.rows.iter().enumerate() {
        for (j, &value) in row.iter().enumerate() {
            let want = match (i, j) {
                (2, 2) => along,
                _ if i == j => across,
                _ => 0.0,
            };
            assert!(
                (value - want).abs() <= within,
                "inertia [{i}][{j}] {value} against {want}"
            );
        }
    }
}

#[test]
fn a_thin_common_far_out_measures_as_moved_home_and_at_home_as_its_closed_form() {
    let mut m = Model::new();
    let (_, common) = tube_and_common(&mut m, Point::new(1e6, -1e6, 1e6));
    let far = measured(&m, &common);
    let low = shape_bounds(&m, &common, T).unwrap().low().unwrap();
    let home = transformed(&mut m, &common, Transform::translation(Point::ORIGIN - low))
        .unwrap()
        .shape;
    let home = baked_shape(&mut m, &home, T).unwrap().shape;
    let moved = measured(&m, &home);
    assert!(
        (far.mass - moved.mass).abs() <= 1e-10 * moved.mass,
        "volume {} against {} moved",
        far.mass,
        moved.mass
    );
    let off = (far.centre - (moved.centre + (low - Point::ORIGIN))).magnitude();
    assert!(off <= 1e-9, "centre {off} off the moved solid's");

    // At the origin the wall's sides and the box's stand as stated.
    let mut m = Model::new();
    let (_, common) = tube_and_common(&mut m, Point::ORIGIN);
    let (q0, q1) = (0.5, (1.0 + 1e-6) - 0.5);
    let volume = band(q0, q1, -0.1, 0.3) * 0.6;
    let got = measured(&m, &common);
    assert!(
        (got.mass - volume).abs() <= 1e-9 * volume,
        "volume {} against {volume}",
        got.mass
    );
    assert!(
        (got.centre.z - 0.5).abs() <= 1e-9,
        "centre height {}",
        got.centre.z
    );
}
