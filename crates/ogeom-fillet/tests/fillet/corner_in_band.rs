//! A straight edge between planes rounded where a corner of one of its
//! faces' outlines reaches inside the band between the stations the ball
//! is read at: the corner of a block standing on the face, which leaves
//! the ball no seat there, or a seam to a coplanar piece of the face, past
//! which the ball still sits.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_core::Tolerances;
use ogeom_math::{Direction, Frame, Point, Vector};
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

fn volume(m: &Model, s: &Shape) -> f64 {
    ogeom_algo::volume_properties(m, s, ogeom_mesh::Deflection::default(), T)
        .unwrap()
        .mass
}

/// The edge of `solid` between `a` and `b`, either way.
fn edge_between(m: &Model, solid: &Shape, a: Point, b: Point) -> Shape {
    let ends = |e: &Shape| -> Vec<Point> {
        explore_unique(m, e, ShapeType::Vertex)
            .unwrap()
            .iter()
            .map(|v| m.node(v).unwrap().data().as_vertex().unwrap().point)
            .collect()
    };
    explore_unique(m, solid, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .find(|e| {
            let v = ends(e);
            v.len() == 2
                && ((v[0].distance(a) < 1e-9 && v[1].distance(b) < 1e-9)
                    || (v[0].distance(b) < 1e-9 && v[1].distance(a) < 1e-9))
        })
        .expect("the edge")
}

/// A box with its corner at `at`, its axis along `z` and its first side
/// along `x`.
fn box_at(m: &mut Model, size: (f64, f64, f64), at: Point, z: Vector, x: Vector) -> Shape {
    let frame = Frame::new(
        at,
        Direction::new(z, T).unwrap(),
        Direction::new(x, T).unwrap(),
        T,
    )
    .unwrap();
    ogeom_algo::make_box(m, frame, size, T).unwrap().shape
}

/// A block 10 by 4 by 2 with a square prism turned 45 degrees standing on
/// its top, sunk 1 into it and rising 2 above, the prism's corner 0.15
/// behind the top's front edge at `x = 9`. That edge rounded at 0.3: the
/// ball reads at a quarter, half and three quarters of the edge, and at
/// sixteenths of it, all clear of the corner, but at `x = 9` its contact
/// on the top stands 0.3 back, inside the prism. The ball has no seat
/// there, and the round is refused by name, not built across the prism's
/// corner.
#[test]
fn a_round_whose_contact_runs_into_a_block_standing_on_its_face_is_refused() {
    let mut m = Model::new();
    let block = box_at(
        &mut m,
        (10.0, 4.0, 2.0),
        Point::ORIGIN,
        Vector::new(0.0, 0.0, 1.0),
        Vector::new(1.0, 0.0, 0.0),
    );
    let prism = box_at(
        &mut m,
        (6.0, 6.0, 3.0),
        Point::new(9.0, 0.15, 1.0),
        Vector::new(0.0, 0.0, 1.0),
        Vector::new(1.0, 1.0, 0.0),
    );
    let solid = ogeom_bool::fuse(&mut m, &block, &prism, T).unwrap().shape;
    let edge = edge_between(
        &m,
        &solid,
        Point::new(0.0, 0.0, 2.0),
        Point::new(10.0, 0.0, 2.0),
    );
    // Where the ball would touch the top at x = 9: inside the solid, under
    // the prism, not on its boundary.
    let contact = Point::new(9.0, 0.3, 2.0);
    assert_eq!(
        ogeom_algo::classify_in_solid_exact(&m, &solid, contact, T).unwrap(),
        ogeom_algo::Containment::In
    );
    let Err(refused) = ogeom_fillet::BlendRequest::new()
        .round([edge], 0.3)
        .build(&mut m, &solid, T)
    else {
        panic!("built across the prism's corner");
    };
    let refused = refused.to_string();
    assert!(
        refused.contains("sets back")
            && refused.contains("across a face that does not reach so far"),
        "{refused}"
    );
}

/// Two boxes on oblique axes fused, the first 2.24 by 2.88 by 5.20, an
/// edge of its 2.88 side rounded at 0.212. Beside the edge's far end the
/// second box cuts the first's face back to 0.209 from the edge, inside
/// the band, past which a coplanar piece of that face carries the
/// contact on. The ball sits all along the edge between its two square
/// faces, so the round takes off the closed form, the section
/// `(1 - pi/4) r^2` over the edge's length.
#[test]
fn a_round_whose_contact_crosses_a_seam_inside_its_band_takes_the_closed_form() {
    let mut m = Model::new();
    let first = box_at(
        &mut m,
        (
            2.239_419_741_717_862,
            2.879_204_651_927_811_4,
            5.197_074_717_855_116,
        ),
        Point::new(
            1.958_965_225_545_984_6,
            -0.284_307_831_152_776,
            -0.843_958_373_447_752_9,
        ),
        Vector::new(
            -0.077_601_587_276_454_22,
            -0.838_690_675_553_277_3,
            0.539_050_966_414_273_5,
        ),
        Vector::new(0.0, 0.540_681_418_235_104_1, 0.841_227_438_910_118_2),
    );
    let second = box_at(
        &mut m,
        (
            3.485_075_351_134_801_4,
            5.167_447_950_644_762,
            4.489_249_681_988_396,
        ),
        Point::new(
            -1.632_133_346_882_155_5,
            0.785_687_814_790_008_2,
            -1.174_826_283_973_165,
        ),
        Vector::new(
            0.826_618_091_283_667_4,
            -0.501_693_189_559_363_7,
            0.254_963_673_318_962_7,
        ),
        Vector::new(0.0, 0.453_056_682_243_458_4, 0.891_481_711_912_560_9),
    );
    let solid = ogeom_bool::fuse(&mut m, &first, &second, T).unwrap().shape;
    let (a, b) = (
        Point::new(
            -0.911_557_040_953_078_9,
            -0.096_351_668_522_422_3,
            -0.964_763_282_888_974_4,
        ),
        Point::new(
            1.958_965_225_545_984_6,
            -0.284_307_831_152_776,
            -0.843_958_373_447_752_9,
        ),
    );
    let edge = edge_between(&m, &solid, a, b);
    let r = 0.211_852_241_560_056_05;
    let before = volume(&m, &solid);
    let built = ogeom_fillet::BlendRequest::new()
        .round([edge], r)
        .build(&mut m, &solid, T)
        .unwrap();
    assert!(ogeom_algo::check(&m, &built.shape, T).unwrap().is_valid());
    let taken = before - volume(&m, &built.shape);
    let want = (1.0 - core::f64::consts::FRAC_PI_4) * r * r * a.distance(b);
    // Integrated on the exact surfaces: rounding only.
    assert!(
        (taken - want).abs() < 1e-9,
        "took {taken}, the closed form {want}"
    );
}

/// Two oblique boxes fused, three of their edges rounded at 0.257, one of
/// them only 0.224 long. On the second box's bottom the outline set back
/// by the rounds crosses itself: one round's contact line runs across
/// another's. The sheet route reads that outline and declines, and the
/// request is refused by name before a solid is assembled, not by the
/// final check of a solid with a folded face.
#[test]
fn a_face_whose_set_back_outline_crosses_itself_is_refused_by_name() {
    let mut m = Model::new();
    let boxed = |m: &mut Model, at: Point, z: Vector, x: Vector, size: (f64, f64, f64)| {
        let frame = Frame::new(
            at,
            Direction::new(z, T).unwrap(),
            Direction::new(x, T).unwrap(),
            T,
        )
        .unwrap();
        ogeom_algo::make_box(m, frame, size, T).unwrap().shape
    };
    let first = boxed(
        &mut m,
        Point::new(
            -1.797_191_048_037_889_7,
            0.540_867_367_889_333_2,
            0.101_637_846_009_747_35,
        ),
        Vector::new(
            -0.670_896_248_963_529_6,
            -0.501_984_210_255_070_2,
            0.545_811_392_132_171_6,
        ),
        Vector::new(-0.0, 0.736_040_035_848_585_7, 0.676_938_007_226_668_3),
        (
            5.675_839_046_228_072,
            2.805_144_445_176_986,
            3.894_470_040_926_599,
        ),
    );
    let second = boxed(
        &mut m,
        Point::new(
            -1.214_573_779_480_389_7,
            -1.958_748_578_580_662_9,
            0.838_677_597_397_660_3,
        ),
        Vector::new(
            -0.472_692_844_274_908_65,
            -0.863_940_813_222_371,
            0.173_688_647_354_871_58,
        ),
        Vector::new(
            -0.881_227_255_009_340_4,
            0.463_420_346_982_949_1,
            -0.093_167_091_995_543_92,
        ),
        (
            5.891_657_352_040_442_5,
            4.108_105_707_492_225,
            2.438_107_180_098_472,
        ),
    );
    let fused = ogeom_bool::fuse(&mut m, &first, &second, T).unwrap().shape;
    let edges = [
        edge_between(
            &m,
            &fused,
            Point::new(
                -5.801_441_471_817_755,
                0.453_396_308_523_778_44,
                0.353_734_443_592_397_7,
            ),
            Point::new(
                -5.933_640_039_330_137,
                0.276_261_343_146_413_4,
                0.389_346_064_278_419_45,
            ),
        ),
        edge_between(
            &m,
            &fused,
            Point::new(
                -6.490_134_697_058_941_5,
                4.037_520_526_984_119,
                4.684_276_575_909_186,
            ),
            Point::new(
                -3.877_349_354_900_443,
                5.992_482_994_840_689,
                2.558_630_461_254_004,
            ),
        ),
        edge_between(
            &m,
            &fused,
            Point::new(
                -6.406_462_815_274_589,
                0.771_565_315_806_562_5,
                0.289_769_014_873_885_6,
            ),
            Point::new(
                -7.558_938_632_882_413,
                -1.334_814_984_091_013_3,
                0.713_240_553_091_389_5,
            ),
        ),
    ];
    let refused = ogeom_fillet::BlendRequest::new()
        .round(edges.iter().cloned(), 0.256_863_823_263_071_7)
        .build(&mut m, &fused, T)
        .unwrap_err()
        .to_string();
    assert!(
        refused.contains("builds no round of this kind"),
        "refused otherwise: {refused}"
    );
}
