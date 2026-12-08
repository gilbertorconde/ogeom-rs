//! A face blend whose ball nearly fits the round already between the two
//! faces: the round is built again at the new radius, and the solid is the
//! one a round of that radius on the sharp corner gives. It takes about
//! what rounding the sharp corner takes, measured in the same run.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use crate::cpu_time::cpu_time;
use core::f64::consts::{FRAC_PI_4, PI, TAU};
use ogeom_core::Tolerances;
use ogeom_geom::SurfaceKind;
use ogeom_math::{Direction, Frame, Point, Vector};
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// A frame at `(x, y, z)` with its axis along a leaning direction, so no
/// chart is the one a world-aligned solid gets.
fn leaning(x: f64, y: f64, z: f64) -> Frame {
    let axis = Direction::new(Vector::new(0.300_882, -0.814_548, -0.495_965), T).unwrap();
    let across = Direction::new(axis.vector().cross(Vector::new(0.3, 0.5, 0.7)), T).unwrap();
    Frame::new(Point::new(x, y, z), axis, across, T).unwrap()
}

fn kind(m: &Model, face: &Shape) -> SurfaceKind {
    use ogeom_geom::Surface as _;
    let data = m.node(face).unwrap().data().as_face().unwrap();
    m.geometry().surface(data.surface).unwrap().kind()
}

fn volume(m: &Model, s: &Shape) -> f64 {
    let fine = ogeom_mesh::Deflection {
        chord: 1e-5,
        ..ogeom_mesh::Deflection::default()
    };
    ogeom_algo::volume_properties(m, s, fine, T).unwrap().mass
}

/// The face of `want` holding the point `at`, a point of its surface.
fn face_at(m: &Model, solid: &Shape, want: SurfaceKind, at: Point) -> Shape {
    let found: Vec<Shape> = explore_unique(m, solid, ShapeType::Face)
        .unwrap()
        .into_iter()
        .filter(|f| kind(m, f) == want)
        .filter(|f| {
            ogeom_algo::classify_on_face(m, f, at, ogeom_mesh::Deflection::default(), T).unwrap()
                == ogeom_algo::Containment::In
        })
        .collect();
    let [face] = found.as_slice() else {
        panic!("{} faces of {want:?} at {at:?}", found.len());
    };
    face.clone()
}

/// The edges `a` and `b` share.
fn shared(m: &Model, a: &Shape, b: &Shape) -> Vec<Shape> {
    let of_b = explore_unique(m, b, ShapeType::Edge).unwrap();
    explore_unique(m, a, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| of_b.iter().any(|x| x.is_same(e)))
        .collect()
}

/// The spandrel a round of `r` takes off or fills in a square corner,
/// `(1 - pi/4) r^2`, and how far its centroid stands out from each face,
/// `r (10 - 3 pi) / (12 - 3 pi)`.
fn spandrel(r: f64) -> (f64, f64) {
    (
        (1.0 - FRAC_PI_4) * r * r,
        r * (10.0 - 3.0 * PI) / (12.0 - 3.0 * PI),
    )
}

/// A post of radius 2 fused on a block 12 by 8 by 1, its foot rounded
/// 0.3; then the post's wall and the block's top blended at a radius a
/// thousandth above it. The solid is the sharp one with the spandrel of
/// the new radius turned about the axis (Pappus), not the old round's.
#[test]
fn a_ball_a_hair_wider_than_a_post_s_foot_round_fills_it_again() {
    let (rho, r) = (0.3, 0.3003);
    let mut m = Model::new();
    let base = leaning(-2.4, 1.9, 2.5);
    let axis = base.z().vector();
    let o = base.origin();
    let (x, y) = (base.x().vector(), base.y().vector());
    let block_frame = Frame::new(o - x * 6.0 - y * 4.0, base.z(), base.x(), T).unwrap();
    let block = ogeom_algo::make_box(&mut m, block_frame, (12.0, 8.0, 1.0), T)
        .unwrap()
        .shape;
    let post_frame = Frame::new(o + axis * 0.5, base.z(), base.x(), T).unwrap();
    let post = ogeom_algo::make_cylinder(&mut m, post_frame, 2.0, 3.5, T)
        .unwrap()
        .shape;
    let sharp = ogeom_bool::fuse(&mut m, &block, &post, T).unwrap().shape;
    let sharp_volume = volume(&m, &sharp);
    let foot = o + axis;
    let side = (x * 0.6 + y * 0.8) * 2.0;
    let wall = face_at(&m, &sharp, SurfaceKind::Cylinder, foot + axis + side);
    let top = face_at(&m, &sharp, SurfaceKind::Plane, foot + x * 4.0);
    let rounded = ogeom_fillet::BlendRequest::new()
        .round(shared(&m, &wall, &top), rho)
        .build(&mut m, &sharp, T)
        .unwrap()
        .shape;
    let (_, reference) = cpu_time(|| {
        ogeom_fillet::BlendRequest::new()
            .round(shared(&m, &wall, &top), r)
            .build(&mut m, &sharp, T)
            .unwrap()
    });
    let wall = face_at(
        &m,
        &rounded,
        SurfaceKind::Cylinder,
        foot + axis * 2.0 + side,
    );
    let top = face_at(&m, &rounded, SurfaceKind::Plane, foot + x * 4.0);

    let (blended, took) =
        cpu_time(|| ogeom_fillet::blend_faces(&mut m, &rounded, &wall, &top, r, T).unwrap());
    assert!(
        took < reference * 20,
        "{took:?} against rounding the sharp foot's {reference:?}"
    );

    assert!(ogeom_algo::check(&m, &blended.shape, T).unwrap().is_valid());
    let (area, out) = spandrel(r);
    let want = sharp_volume + area * TAU * (2.0 + out);
    let (old_area, old_out) = spandrel(rho);
    let old = sharp_volume + old_area * TAU * (2.0 + old_out);
    let got = volume(&m, &blended.shape);
    // The two radii's solids differ by about 1.4e-3.
    assert!(
        (got - want).abs() < 1e-4,
        "{got} against {want} (the old round's {old})"
    );
}

/// A block 10 by 10 by 3 bored through with radius 1.5, the bore's top
/// rim rounded 0.4; then the bore's wall and the top blended at a radius a
/// thousandth above it. The solid is the sharp one less the spandrel of
/// the new radius turned about the axis (Pappus).
#[test]
fn a_ball_a_hair_wider_than_a_bore_s_rim_round_takes_it_off_again() {
    let (rho, r) = (0.4, 0.4004);
    let mut m = Model::new();
    let base = leaning(0.7, 1.4, -2.6);
    let axis = base.z().vector();
    let o = base.origin();
    let (x, y) = (base.x().vector(), base.y().vector());
    let block_frame = Frame::new(o - x * 5.0 - y * 5.0, base.z(), base.x(), T).unwrap();
    let block = ogeom_algo::make_box(&mut m, block_frame, (10.0, 10.0, 3.0), T)
        .unwrap()
        .shape;
    let bore_frame = Frame::new(o - axis, base.z(), base.x(), T).unwrap();
    let bore = ogeom_algo::make_cylinder(&mut m, bore_frame, 1.5, 5.0, T)
        .unwrap()
        .shape;
    let sharp = ogeom_bool::cut(&mut m, &block, &bore, T).unwrap().shape;
    let sharp_volume = volume(&m, &sharp);
    let lip = o + axis * 3.0;
    let side = (x * 0.6 + y * 0.8) * 1.5;
    let wall = face_at(&m, &sharp, SurfaceKind::Cylinder, lip - axis + side);
    let top = face_at(&m, &sharp, SurfaceKind::Plane, lip + x * 4.0);
    let rounded = ogeom_fillet::BlendRequest::new()
        .round(shared(&m, &wall, &top), rho)
        .build(&mut m, &sharp, T)
        .unwrap()
        .shape;
    let (_, reference) = cpu_time(|| {
        ogeom_fillet::BlendRequest::new()
            .round(shared(&m, &wall, &top), r)
            .build(&mut m, &sharp, T)
            .unwrap()
    });
    let wall = face_at(&m, &rounded, SurfaceKind::Cylinder, lip - axis * 2.0 + side);
    let top = face_at(&m, &rounded, SurfaceKind::Plane, lip + x * 4.0);

    let (blended, took) =
        cpu_time(|| ogeom_fillet::blend_faces(&mut m, &rounded, &wall, &top, r, T).unwrap());
    assert!(
        took < reference * 20,
        "{took:?} against rounding the sharp rim's {reference:?}"
    );

    assert!(ogeom_algo::check(&m, &blended.shape, T).unwrap().is_valid());
    let (area, out) = spandrel(r);
    let want = sharp_volume - area * TAU * (1.5 + out);
    let (old_area, old_out) = spandrel(rho);
    let old = sharp_volume - old_area * TAU * (1.5 + old_out);
    let got = volume(&m, &blended.shape);
    assert!(
        (got - want).abs() < 1e-4,
        "{got} against {want} (the old round's {old})"
    );
}

/// A drum of radius 2.9122 and height 3.0275 on a leaning axis, its top
/// rim rounded 0.49323; then the wall and the top blended with a ball
/// about a thousandth wider. The sharp rim leaves the world-aligned box
/// of the round on such an axis. The solid is the sharp drum less the
/// spandrel of the new radius turned about the axis (Pappus).
#[test]
fn a_ball_a_hair_wider_than_a_leaning_drum_s_rim_round_takes_it_off_again() {
    let (radius, height) = (2.912_2, 3.027_5);
    let (rho, r) = (0.493_234_045_684_319_5, 0.493_759_809_887_238_2);
    let mut m = Model::new();
    let axis = Direction::new(Vector::new(-0.711_276, 0.042_732, -0.701_613), T).unwrap();
    let across = Direction::new(Vector::new(0.0, -0.998_150, -0.060_793), T).unwrap();
    let frame = Frame::new(
        Point::new(-1.859_853, -2.917_540, -2.766_907),
        axis,
        across,
        T,
    )
    .unwrap();
    let sharp = ogeom_algo::make_cylinder(&mut m, frame, radius, height, T)
        .unwrap()
        .shape;
    let sharp_volume = volume(&m, &sharp);
    let (o, z) = (frame.origin(), frame.z().vector());
    let side = frame.x().vector() * 0.6 + frame.y().vector() * 0.8;
    let on_wall = o + z * (height / 2.0) + side * radius;
    let on_top = o + z * height + side * (radius / 2.0);
    let wall = face_at(&m, &sharp, SurfaceKind::Cylinder, on_wall);
    let top = face_at(&m, &sharp, SurfaceKind::Plane, on_top);
    let rounded = ogeom_fillet::BlendRequest::new()
        .round(shared(&m, &wall, &top), rho)
        .build(&mut m, &sharp, T)
        .unwrap()
        .shape;
    let wall = face_at(&m, &rounded, SurfaceKind::Cylinder, on_wall);
    let top = face_at(&m, &rounded, SurfaceKind::Plane, on_top);

    let blended = ogeom_fillet::blend_faces(&mut m, &rounded, &wall, &top, r, T).unwrap();

    assert!(ogeom_algo::check(&m, &blended.shape, T).unwrap().is_valid());
    let (area, out) = spandrel(r);
    let want = sharp_volume - area * TAU * (radius - out);
    let (old_area, old_out) = spandrel(rho);
    let old = sharp_volume - old_area * TAU * (radius - old_out);
    let got = volume(&m, &blended.shape);
    assert!(
        (got - want).abs() < 1e-4,
        "{got} against {want} (the old round's {old})"
    );
}

/// The same bore's rim round asked of a ball a thousandth narrower: the
/// smaller ball touches the wall and the top only where the round took
/// them away, and the blend says so by name.
#[test]
fn a_ball_a_hair_narrower_than_a_rim_round_is_refused_by_name() {
    let mut m = Model::new();
    let base = leaning(0.7, 1.4, -2.6);
    let axis = base.z().vector();
    let o = base.origin();
    let (x, y) = (base.x().vector(), base.y().vector());
    let block_frame = Frame::new(o - x * 5.0 - y * 5.0, base.z(), base.x(), T).unwrap();
    let block = ogeom_algo::make_box(&mut m, block_frame, (10.0, 10.0, 3.0), T)
        .unwrap()
        .shape;
    let bore_frame = Frame::new(o - axis, base.z(), base.x(), T).unwrap();
    let bore = ogeom_algo::make_cylinder(&mut m, bore_frame, 1.5, 5.0, T)
        .unwrap()
        .shape;
    let sharp = ogeom_bool::cut(&mut m, &block, &bore, T).unwrap().shape;
    let lip = o + axis * 3.0;
    let side = (x * 0.6 + y * 0.8) * 1.5;
    let wall = face_at(&m, &sharp, SurfaceKind::Cylinder, lip - axis + side);
    let top = face_at(&m, &sharp, SurfaceKind::Plane, lip + x * 4.0);
    let rounded = ogeom_fillet::BlendRequest::new()
        .round(shared(&m, &wall, &top), 0.4)
        .build(&mut m, &sharp, T)
        .unwrap()
        .shape;
    let wall = face_at(&m, &rounded, SurfaceKind::Cylinder, lip - axis * 2.0 + side);
    let top = face_at(&m, &rounded, SurfaceKind::Plane, lip + x * 4.0);

    let refused = ogeom_fillet::blend_faces(&mut m, &rounded, &wall, &top, 0.3996, T).unwrap_err();

    assert!(
        refused.to_string().contains("nearly fits the round"),
        "{refused}"
    );
}

/// A pipe of radius 1.46 fused at a slant and off centre into one of
/// radius 3.73, and the closed crease between their walls rounded at
/// `rho`: the sharp solid, the rounded one, and a point on each wall.
fn crossed_pipes(m: &mut Model, rho: f64) -> (Shape, Shape, Point, Point) {
    let (r1, r2) = (3.7323, 1.4619);
    let (slant, off) = (12.472_f64.to_radians(), -0.2012);
    let reach = r1 + r2 + 4.0;
    let big_frame = Frame::new(
        Point::new(-reach, 0.0, 0.0),
        Direction::X,
        Direction::new(Vector::new(0.0, 0.0, -1.0), T).unwrap(),
        T,
    )
    .unwrap();
    let big = ogeom_algo::make_cylinder(m, big_frame, r1, 2.0 * reach, T)
        .unwrap()
        .shape;
    let (sin, cos) = slant.sin_cos();
    let axis = Vector::new(sin, 0.0, cos);
    let start = Point::new(0.0, off, 0.0);
    let tall = r1 + 2.0 * r2 + 3.0;
    let small_frame = Frame::new(
        start,
        Direction::new(axis, T).unwrap(),
        Direction::new(Vector::new(-cos, 0.0, sin), T).unwrap(),
        T,
    )
    .unwrap();
    let small = ogeom_algo::make_cylinder(m, small_frame, r2, tall, T)
        .unwrap()
        .shape;
    let sharp = ogeom_bool::fuse(m, &big, &small, T).unwrap().shape;
    let on_big = Point::new(reach * 0.8, r1, 0.0);
    let on_small = start + axis * (tall * 0.85) + Vector::new(0.0, r2, 0.0);
    let wall = face_at(m, &sharp, SurfaceKind::Cylinder, on_big);
    let branch = face_at(m, &sharp, SurfaceKind::Cylinder, on_small);
    let rounded = ogeom_fillet::BlendRequest::new()
        .round(shared(m, &wall, &branch), rho)
        .build(m, &sharp, T)
        .unwrap()
        .shape;
    (sharp, rounded, on_big, on_small)
}

/// The crossed pipes' crease rounded 0.0926; then the two walls blended
/// with a ball 0.03% narrower. The crease round is a fitted band, so the
/// radii read from samples of its surface scatter about the radius it was
/// built at by more than the two radii differ. The ball is narrower than
/// the round as asked for, so it touches the walls only where the round
/// took them away: no ball of it rolls there, and the blend must refuse
/// rather than build anything.
#[test]
#[ignore = "heavy"]
fn a_ball_within_a_fitted_round_s_scatter_is_refused_by_name() {
    let rho = 0.092_597_820_795_542_19;
    let r = 0.092_571_279_384_322_84;
    let mut m = Model::new();
    let (_, rounded, on_big, on_small) = crossed_pipes(&mut m, rho);
    let wall = face_at(&m, &rounded, SurfaceKind::Cylinder, on_big);
    let branch = face_at(&m, &rounded, SurfaceKind::Cylinder, on_small);

    let refused = ogeom_fillet::blend_faces(&mut m, &rounded, &wall, &branch, r, T)
        .map(|built| built.shape)
        .unwrap_err();

    assert!(
        refused.to_string().contains("nearly fits the round"),
        "{refused}"
    );
}

/// The crossed pipes' crease rounded 0.0926; then the two walls blended
/// with a ball 0.04% wider, within the scatter of radii read from samples
/// of the fitted band's surface but well past that of radii read along its
/// lines of contact. The ball is the larger: the round is built again at
/// its radius, and the solid is the one rounding the sharp crease at that
/// radius gives.
#[test]
#[ignore = "heavy"]
fn a_ball_a_hair_wider_than_a_fitted_crease_round_builds_it_again() {
    let rho = 0.092_597_820_795_542_19;
    let r = rho * 1.0004;
    let mut m = Model::new();
    let (sharp, rounded, on_big, on_small) = crossed_pipes(&mut m, rho);
    let wall = face_at(&m, &rounded, SurfaceKind::Cylinder, on_big);
    let branch = face_at(&m, &rounded, SurfaceKind::Cylinder, on_small);

    let blended = ogeom_fillet::blend_faces(&mut m, &rounded, &wall, &branch, r, T).unwrap();

    assert!(ogeom_algo::check(&m, &blended.shape, T).unwrap().is_valid());
    let wall = face_at(&m, &sharp, SurfaceKind::Cylinder, on_big);
    let branch = face_at(&m, &sharp, SurfaceKind::Cylinder, on_small);
    let direct = ogeom_fillet::BlendRequest::new()
        .round(shared(&m, &wall, &branch), r)
        .build(&mut m, &sharp, T)
        .unwrap()
        .shape;
    let (got, want, old) = (
        volume(&m, &blended.shape),
        volume(&m, &direct),
        volume(&m, &rounded),
    );
    // The two radii's solids differ by about 1e-5.
    assert!(
        (got - want).abs() < 1e-6,
        "{got} against {want} (the old round's {old})"
    );
}

/// A drum leaning 23 degrees on a block, its foot (a closed ellipse on the
/// top) rounded 0.098; then the wall and the top blended with a ball
/// 6.7e-6 wider. The ball is the larger past the scatter of the round's
/// contact reads, in a lune too thin for its own read of the round to
/// settle: the round is taken off, the wall's seam line carried down to a
/// corner found on the closed crease a hair off the line, and the solid is
/// the one rounding the sharp foot at the new radius gives.
#[test]
#[ignore = "heavy"]
fn a_ball_a_hair_wider_than_a_leaning_drum_s_foot_round_builds_it_again() {
    let v = |x, y, z| Vector::new(x, y, z);
    let p = |x, y, z| Point::new(x, y, z);
    let origin = p(
        1.383_044_803_030_261_8,
        -0.596_682_951_898_663_4,
        0.709_714_817_906_063_7,
    );
    let x = v(
        6.867_903_616_702_869e-18,
        -0.291_579_202_780_852_36,
        -0.956_546_689_140_515_9,
    );
    let up = v(
        0.190_352_608_469_247_62,
        0.939_056_984_759_375_5,
        -0.286_247_906_234_410_04,
    );
    let axis = v(
        -0.197_131_404_085_387_8,
        0.957_029_412_955_243,
        -0.212_682_656_231_924_28,
    );
    let e = v(
        -0.980_377_075_172_264_4,
        -0.192_436_723_281_938_67,
        0.042_765_617_137_918_17,
    );
    let foot = p(
        -7.124_791_706_199_946,
        1.429_829_565_759_555_4,
        -11.250_285_574_234_223,
    );
    let (radius, sunk, rise) = (
        2.367_064_569_081_222,
        1.318_960_473_336_889_6,
        4.221_668_964_491_451,
    );
    let (side, base) = (20.202_387_414_487_333, 3.707_046_933_260_268_2);
    let rho = 0.097_972_023_097_619_11;
    let r = 0.097_978_685_020_533_99;
    let wall_point = p(
        -6.824_853_590_410_456,
        5.318_531_229_160_605,
        -9.909_605_136_829_974,
    );
    let top_point = p(
        1.097_040_724_526_576_3,
        2.773_839_266_915_084,
        -1.373_710_460_615_259_7,
    );
    let dir = |w: Vector| Direction::new(w, T).unwrap();

    let mut m = Model::new();
    let block_frame = Frame::new(origin, dir(up), dir(x), T).unwrap();
    let block = ogeom_algo::make_box(&mut m, block_frame, (side, side, base), T)
        .unwrap()
        .shape;
    let drum_frame = Frame::new(foot - axis * sunk, dir(axis), dir(e), T).unwrap();
    let drum = ogeom_algo::make_cylinder(&mut m, drum_frame, radius, sunk + rise, T)
        .unwrap()
        .shape;
    let sharp = ogeom_bool::fuse(&mut m, &block, &drum, T).unwrap().shape;
    let wall = face_at(&m, &sharp, SurfaceKind::Cylinder, wall_point);
    let top = face_at(&m, &sharp, SurfaceKind::Plane, top_point);
    let rounded = ogeom_fillet::BlendRequest::new()
        .round(shared(&m, &wall, &top), rho)
        .build(&mut m, &sharp, T)
        .unwrap()
        .shape;
    let wall = face_at(&m, &rounded, SurfaceKind::Cylinder, wall_point);
    let top = face_at(&m, &rounded, SurfaceKind::Plane, top_point);

    let blended = ogeom_fillet::blend_faces(&mut m, &rounded, &wall, &top, r, T).unwrap();

    assert!(ogeom_algo::check(&m, &blended.shape, T).unwrap().is_valid());
    let wall = face_at(&m, &sharp, SurfaceKind::Cylinder, wall_point);
    let top = face_at(&m, &sharp, SurfaceKind::Plane, top_point);
    let direct = ogeom_fillet::BlendRequest::new()
        .round(shared(&m, &wall, &top), r)
        .build(&mut m, &sharp, T)
        .unwrap()
        .shape;
    let (got, want, old) = (
        volume(&m, &blended.shape),
        volume(&m, &direct),
        volume(&m, &rounded),
    );
    // The two radii's solids differ by about 5e-6.
    assert!(
        (got - want).abs() < 2e-7,
        "{got} against {want} (the old round's {old})"
    );
}

/// A drum of radius 3.604 leaning 23.4 degrees on a block, fused, its foot
/// (a closed curve on the top, read as two arcs) rounded at `rho`: the
/// model, the sharp solid, the rounded one, and a point on the wall and
/// one on the top.
fn leaning_drum(rho: f64) -> (Model, Shape, Shape, Point, Point) {
    let v = |x, y, z| Vector::new(x, y, z);
    let p = |x, y, z| Point::new(x, y, z);
    let dir = |w: Vector| Direction::new(w, T).unwrap();
    let origin = p(
        1.051_442_602_316_362_8,
        -0.301_014_806_904_690_96,
        1.106_383_650_635_352,
    );
    let up = v(
        -0.098_229_508_683_347_54,
        -0.341_361_617_422_653_4,
        -0.934_785_114_223_808_2,
    );
    let x = v(0.0, -0.939_327_903_727_986_8, 0.343_020_537_691_238);
    let axis = v(
        0.135_474_166_737_582_95,
        -0.627_782_965_524_827_5,
        -0.766_508_511_592_409_4,
    );
    let e = v(0.0, -0.773_640_799_753_542_6, 0.633_624_425_789_204_5);
    let foot = p(
        -13.302_492_814_316_31,
        -14.037_729_633_606_368,
        3.602_836_592_768_325_5,
    );
    let (radius, depth, rise) = (
        3.604_080_524_886_801_3,
        1.733_353_760_162_913_4,
        3.262_741_550_731_886,
    );
    let (side, base) = (27.624_483_149_320_81, 3.765_520_166_298_824);
    let sunk = depth / axis.dot(up);
    let mut m = Model::new();
    let block_frame = Frame::new(origin, dir(up), dir(x), T).unwrap();
    let block = ogeom_algo::make_box(&mut m, block_frame, (side, side, base), T)
        .unwrap()
        .shape;
    let drum_frame = Frame::new(foot - axis * sunk, dir(axis), dir(e), T).unwrap();
    let drum = ogeom_algo::make_cylinder(&mut m, drum_frame, radius, sunk + rise, T)
        .unwrap()
        .shape;
    let sharp = ogeom_bool::fuse(&mut m, &block, &drum, T).unwrap().shape;
    let f = axis.cross(e);
    let wall_point = foot + axis * (rise * 0.8) + (e * 2.0_f64.cos() + f * 2.0_f64.sin()) * radius;
    let y = up.cross(x);
    let top_point = origin + x * (side * 0.05) + y * (side * 0.05) + up * base;
    let wall = face_at(&m, &sharp, SurfaceKind::Cylinder, wall_point);
    let top = face_at(&m, &sharp, SurfaceKind::Plane, top_point);
    let rounded = ogeom_fillet::BlendRequest::new()
        .round(shared(&m, &wall, &top), rho)
        .build(&mut m, &sharp, T)
        .unwrap()
        .shape;
    (m, sharp, rounded, wall_point, top_point)
}

/// The leaning drum's foot rounded 1.077, then the round's faces taken
/// off: the corner closes from the wall's and the top's own surfaces, and
/// the solid is the sharp one again. The wall's seam line, carried down to
/// where the closed corner crosses it, ends on a corner vertex found on
/// the crease a hair off the line.
#[test]
#[ignore = "heavy"]
fn a_leaning_drum_s_foot_round_comes_off_whole() {
    let (mut m, sharp, rounded, wall_point, top_point) = leaning_drum(1.077_038_941_158_511);
    let wall = face_at(&m, &rounded, SurfaceKind::Cylinder, wall_point);
    let top = face_at(&m, &rounded, SurfaceKind::Plane, top_point);
    let of_wall = shared(&m, &wall, &wall);
    let round: Vec<Shape> = explore_unique(&m, &rounded, ShapeType::Face)
        .unwrap()
        .into_iter()
        .filter(|f| !f.is_same(&wall) && !f.is_same(&top))
        .filter(|f| !shared(&m, f, &top).is_empty())
        .filter(|f| {
            let edges = explore_unique(&m, f, ShapeType::Edge).unwrap();
            edges.iter().any(|e| of_wall.iter().any(|w| w.is_same(e)))
        })
        .collect();
    assert!(!round.is_empty());

    let bare = ogeom_bool::remove_faces(&mut m, &rounded, &round, T).unwrap();

    assert!(ogeom_algo::check(&m, &bare.shape, T).unwrap().is_valid());
    let (got, want, old) = (
        volume(&m, &bare.shape),
        volume(&m, &sharp),
        volume(&m, &rounded),
    );
    // The round fills about 6.5 cubic units of the corner.
    assert!(
        (got - want).abs() < 1e-6 * want,
        "{got} against the sharp solid's {want} (the rounded one's {old})"
    );
}

/// The leaning drum's foot rounded 1.077, then the wall and the top
/// blended with a ball 1.8% wider. The ball takes the round in whole, and
/// the solid is the one blending the sharp foot at that radius gives.
#[test]
#[ignore = "heavy"]
fn a_ball_wider_than_a_leaning_drum_s_foot_round_blends_the_sharp_foot() {
    let r = 1.096_940_144_046_717_2;
    let (mut m, sharp, rounded, wall_point, top_point) = leaning_drum(1.077_038_941_158_511);
    let wall = face_at(&m, &rounded, SurfaceKind::Cylinder, wall_point);
    let top = face_at(&m, &rounded, SurfaceKind::Plane, top_point);

    let again = ogeom_fillet::blend_faces(&mut m, &rounded, &wall, &top, r, T).unwrap();

    assert!(ogeom_algo::check(&m, &again.shape, T).unwrap().is_valid());
    let wall = face_at(&m, &sharp, SurfaceKind::Cylinder, wall_point);
    let top = face_at(&m, &sharp, SurfaceKind::Plane, top_point);
    let once = ogeom_fillet::blend_faces(&mut m, &sharp, &wall, &top, r, T).unwrap();
    let (again, once, old) = (
        volume(&m, &again.shape),
        volume(&m, &once.shape),
        volume(&m, &rounded),
    );
    assert!(
        (again - once).abs() < 1e-7 * once,
        "{again} blended again against {once} from the sharp foot (the rounded solid's {old})"
    );
}
