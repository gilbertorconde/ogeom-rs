//! Drills through parts that already have bores, placed where three faces
//! meet at one point: a drill with its axis in a cube's face, its wall
//! crossing that face where the rim of a bore through the face does, an
//! oblique drill whose wall touches a plate's bore rim at the rim's vertex,
//! tangent to it, and an oblique drill whose wall runs all but along a
//! cube's bore rim from the rim's vertex. Each cut, common and drill less
//! the part is valid, the cut and the common add up to the part, and the
//! drill less the part and the common add up to the drill's closed-form
//! volume.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom::algo::{check, make_box, make_cylinder, volume_properties};
use ogeom::core::Tolerances;
use ogeom::math::{Direction, Frame, Point, Vector};
use ogeom::mesh::Deflection;
use ogeom::topo::{Model, Shape};

const T: Tolerances = Tolerances::millimetres();

fn volume(model: &Model, shape: &Shape) -> f64 {
    volume_properties(model, shape, Deflection::with_chord(1e-3).unwrap(), T)
        .unwrap()
        .mass
}

fn cylinder(model: &mut Model, at: Point, axis: Vector, across: Vector, r: f64, h: f64) -> Shape {
    let frame = Frame::new(
        at,
        Direction::new(axis, T).unwrap(),
        Direction::new(across, T).unwrap(),
        T,
    )
    .unwrap();
    make_cylinder(model, frame, r, h, T).unwrap().shape
}

/// A 20 mm cube with a bore of radius 4 along x through its middle and one
/// of radius 3 along y two millimetres above it.
fn cross_bored_cube(model: &mut Model) -> Shape {
    let block = make_box(model, Frame::WORLD, (20.0, 20.0, 20.0), T)
        .unwrap()
        .shape;
    let a = cylinder(
        model,
        Point::new(-1.0, 10.0, 10.0),
        Vector::new(1.0, 0.0, 0.0),
        Vector::new(0.0, 1.0, 0.0),
        4.0,
        22.0,
    );
    let b = cylinder(
        model,
        Point::new(10.0, -1.0, 12.0),
        Vector::new(0.0, 1.0, 0.0),
        Vector::new(0.0, 0.0, 1.0),
        3.0,
        22.0,
    );
    let once = ogeom::boolean::cut(model, &block, &a, T).unwrap().shape;
    ogeom::boolean::cut(model, &once, &b, T).unwrap().shape
}

/// A 20 by 20 by 5 plate with a bore of radius 3 through its middle.
fn bored_plate(model: &mut Model) -> Shape {
    let plate = make_box(model, Frame::WORLD, (20.0, 20.0, 5.0), T)
        .unwrap()
        .shape;
    let bore = cylinder(
        model,
        Point::new(10.0, 10.0, -1.0),
        Vector::new(0.0, 0.0, 1.0),
        Vector::new(1.0, 0.0, 0.0),
        3.0,
        7.0,
    );
    ogeom::boolean::cut(model, &plate, &bore, T).unwrap().shape
}

/// Cuts, takes in common and cuts by the part a drill of `radius` and
/// `length` from `start` along `axis`, its seam toward `across`, and checks
/// each result and the two volume sums against the part's volume `whole`.
fn drill(
    model: &mut Model,
    (part, whole): (&Shape, f64),
    start: Point,
    (axis, across): (Vector, Vector),
    radius: f64,
    length: f64,
) {
    let tool = cylinder(model, start, axis, across, radius, length);
    let mut volumes = Vec::new();
    for (name, made) in [
        ("cut", ogeom::boolean::cut(model, part, &tool, T)),
        ("common", ogeom::boolean::common(model, part, &tool, T)),
        ("rest", ogeom::boolean::cut(model, &tool, part, T)),
    ] {
        let made = made.unwrap_or_else(|e| panic!("{name} of r {radius}: {e}"));
        let diagnosis = check(model, &made.shape, T).unwrap();
        assert!(diagnosis.is_valid(), "{name} of r {radius}: {diagnosis}");
        volumes.push(volume(model, &made.shape));
    }
    let (cut, common, rest) = (volumes[0], volumes[1], volumes[2]);
    assert!(
        (cut + common - whole).abs() < whole * 1e-6,
        "r {radius}: cut {cut} + common {common} against the part's {whole}"
    );
    let bore = core::f64::consts::PI * radius * radius * length;
    assert!(
        (rest + common - bore).abs() < bore * 1e-6,
        "r {radius}: rest {rest} + common {common} against the drill's {bore}"
    );
}

/// The drill's axis lies in the cube's face `y = 20` and its seam on that
/// face, and its wall crosses the face's bore rim where the rim does: the
/// drill's line along the face, the rim and the section of the drill with
/// the bore meet at one point, the last only to within its fit.
#[test]
fn a_drill_with_its_axis_in_a_face_across_a_bore_s_end_cuts() {
    let mut model = Model::new();
    let part = cross_bored_cube(&mut model);
    let whole = volume(&model, &part);
    drill(
        &mut model,
        (&part, whole),
        Point::new(10.0, 20.0, -3.464_101_749_778_77),
        (Vector::new(0.0, 0.0, 1.0), Vector::new(-1.0, 0.0, 0.0)),
        1.882_732_775_639_129_4,
        36.928_203_499_557_54,
    );
}

/// The drill's seam line passes through the vertex `(10, 20, 9)` of the y
/// bore's rim, and its wall runs all but along the rim from there, so the
/// sections along the rim reach the seam's vertex on both copies of the
/// seam. The cut and the drill less the part are valid and add up to the
/// part less the drill's volume.
#[test]
fn a_drill_whose_seam_meets_a_cube_s_bore_rim_at_its_vertex_cuts() {
    let mut model = Model::new();
    let part = cross_bored_cube(&mut model);
    let whole = volume(&model, &part);
    let (radius, length) = (3.896_703_572_262_32, 30.585_128_399_538_267);
    let tool = cylinder(
        &mut model,
        Point::new(
            16.429_625_575_615_887,
            14.022_377_892_596_488,
            22.113_915_030_707_243,
        ),
        Vector::new(
            -0.420_441_300_204_772_16,
            0.585_532_123_449_598,
            -0.693_095_408_649_289_3,
        ),
        Vector::new(0.0, -0.763_893_230_849_079_2, -0.645_342_646_865_179_2),
        radius,
        length,
    );
    let mut volumes = Vec::new();
    for (name, made) in [
        ("cut", ogeom::boolean::cut(&mut model, &part, &tool, T)),
        ("rest", ogeom::boolean::cut(&mut model, &tool, &part, T)),
    ] {
        let made = made.unwrap_or_else(|e| panic!("{name}: {e}"));
        let diagnosis = check(&model, &made.shape, T).unwrap();
        assert!(diagnosis.is_valid(), "{name}: {diagnosis}");
        volumes.push(volume(&model, &made.shape));
    }
    let (cut, rest) = (volumes[0], volumes[1]);
    let bore = core::f64::consts::PI * radius * radius * length;
    assert!(
        (rest + whole - cut - bore).abs() < bore * 1e-6,
        "rest {rest} + part {whole} - cut {cut} against the drill's {bore}"
    );
}

/// The drill's wall passes through the vertex of the plate's lower bore rim
/// tangent to the rim, so its sections with the plate's face and with the
/// bore leave that vertex along one tangent, a thin lens of the drill's wall
/// between them.
#[test]
fn an_oblique_drill_touching_a_plate_s_bore_rim_at_its_vertex_cuts() {
    let mut model = Model::new();
    let part = bored_plate(&mut model);
    let whole = 20.0 * 20.0 * 5.0 - core::f64::consts::PI * 9.0 * 5.0;
    let measured = volume(&model, &part);
    assert!(
        (measured - whole).abs() < whole * 1e-6,
        "the bored plate measures {measured} against {whole}"
    );
    drill(
        &mut model,
        (&part, whole),
        Point::new(
            14.216_049_050_339_457,
            5.737_766_719_472_683,
            -6.498_032_986_555_291,
        ),
        (
            Vector::new(
                -0.615_335_377_439_054_8,
                0.570_036_362_472_378_9,
                0.544_445_514_933_491_4,
            ),
            Vector::new(
                -0.788_265_420_573_512_1,
                -0.444_981_513_942_638_7,
                -0.425_004_798_742_605_1,
            ),
        ),
        3.827_261_427_126_462_7,
        13.703_255_833_870_955,
    );
}

/// The cross-bored cube's volume: the cube less both bores, plus the part
/// of the bores they share. At height `z` the two bores' shared section is
/// a rectangle, `2 sqrt(16 - (z - 10)^2)` across y by `2 sqrt(9 - (z -
/// 12)^2)` across x, for `z` from 9 to 14, integrated by the midpoint rule.
#[allow(
    clippy::cast_precision_loss,
    reason = "a step count well inside f64's integers"
)]
fn cross_bored_cube_volume() -> f64 {
    let (low, high, steps) = (9.0_f64, 14.0_f64, 400_000_usize);
    let step = (high - low) / steps as f64;
    let shared: f64 = (0..steps)
        .map(|i| {
            let z = low + (i as f64 + 0.5) * step;
            let across_y = (16.0 - (z - 10.0).powi(2)).max(0.0).sqrt();
            let across_x = (9.0 - (z - 12.0).powi(2)).max(0.0).sqrt();
            4.0 * across_y * across_x * step
        })
        .sum();
    let pi = core::f64::consts::PI;
    20.0_f64.powi(3) - pi * 16.0 * 20.0 - pi * 9.0 * 20.0 + shared
}

/// The drill's wall passes through the vertex `(10, 20, 9)` of the y bore's
/// rim on the face `y = 20`, all but tangent to the rim there. Its section
/// with the face runs outside the rim by at most 1.1e-5 between two points
/// 0.157 apart, and its marched section with the bore runs along the rim
/// there, so the face, the bore and the drill meet along a crescent thinner
/// than the bore's section can tell from the rim.
#[test]
fn an_oblique_drill_along_a_cube_s_bore_rim_from_its_vertex_cuts() {
    let mut model = Model::new();
    let part = cross_bored_cube(&mut model);
    let whole = cross_bored_cube_volume();
    let measured = volume(&model, &part);
    assert!(
        (measured - whole).abs() < whole * 1e-6,
        "the cross-bored cube measures {measured} against {whole}"
    );
    drill(
        &mut model,
        (&part, whole),
        Point::new(
            16.429_625_575_615_887,
            14.022_377_892_596_488,
            22.113_915_030_707_243,
        ),
        (
            Vector::new(
                -0.420_441_300_204_772_16,
                0.585_532_123_449_598,
                -0.693_095_408_649_289_3,
            ),
            Vector::new(
                -0.543_005_591_006_341_8,
                0.449_605_515_095_300_4,
                0.709_224_794_357_715,
            ),
        ),
        3.896_703_572_262_32,
        30.585_128_399_538_267,
    );
}
