//! A request whose check blames an edge that is refused when asked alone,
//! in other words: the request is refused in that edge's own words, which
//! say why its band does not hold, rather than by the band's setback
//! across a face.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_core::{OgeomError, Tolerances};
use ogeom_fillet::BlendRequest;
use ogeom_geom::Curve3d as _;
use ogeom_math::{Direction, Frame, Point, Vector};
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// A box: its size, its corner, its frame's z and x.
type Box = ((f64, f64, f64), [f64; 3], [f64; 3], [f64; 3]);

fn fused(m: &mut Model, boxes: [Box; 2]) -> Shape {
    let [a, b] = boxes.map(|(size, at, z, x)| {
        let z = Direction::new(Vector::new(z[0], z[1], z[2]), T).unwrap();
        let x = Direction::new(Vector::new(x[0], x[1], x[2]), T).unwrap();
        let frame = Frame::new(Point::new(at[0], at[1], at[2]), z, x, T).unwrap();
        ogeom_algo::make_box(m, frame, size, T).unwrap().shape
    });
    ogeom_bool::fuse(m, &a, &b, T).unwrap().shape
}

/// The edge of `s` whose middle lies nearest `at`.
fn edge_at(m: &Model, s: &Shape, at: [f64; 3]) -> Shape {
    let at = Point::new(at[0], at[1], at[2]);
    let off = |e: &Shape| {
        let (c, (lo, hi)) = ogeom_algo::placed_edge_curve(m, e, T).unwrap().unwrap();
        c.point_at(0.5 * (lo + hi), T).unwrap().distance(at)
    };
    explore_unique(m, s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .min_by(|a, b| off(a).total_cmp(&off(b)))
        .unwrap()
}

/// The construction refusal of `edges` rounded at `r`, in its own words.
fn refused(m: &Model, solid: &Shape, edges: &[&Shape], r: f64) -> String {
    let mut m = m.clone();
    match BlendRequest::new()
        .round(edges.iter().map(|e| (*e).clone()), r)
        .build(&mut m, solid, T)
    {
        Err(OgeomError::Construction(why)) => why.to_string(),
        other => panic!("not a construction refusal: {other:?}"),
    }
}

fn builds(m: &Model, solid: &Shape, edge: &Shape, r: f64) -> bool {
    let mut m = m.clone();
    BlendRequest::new()
        .round([edge.clone()], r)
        .build(&mut m, solid, T)
        .is_ok_and(|b| ogeom_algo::check(&m, &b.shape, T).unwrap().is_valid())
}

/// The request of `kept`, which builds alone, and `failing`, refused alone
/// in `why_alone`'s words: refused in those words.
fn refused_in_its_words(
    boxes: [Box; 2],
    r: f64,
    kept: [f64; 3],
    failing: [f64; 3],
    why_alone: &str,
) {
    let mut m = Model::new();
    let solid = fused(&mut m, boxes);
    let kept = edge_at(&m, &solid, kept);
    let failing = edge_at(&m, &solid, failing);
    assert!(builds(&m, &solid, &kept, r));
    let alone = refused(&m, &solid, &[&failing], r);
    assert!(alone.contains(why_alone), "{alone}");
    assert_eq!(
        refused(&m, &solid, &[&kept, &failing], r),
        format!("an edge of the request is refused when asked alone: {alone}")
    );
}

/// The case of [`a_far_edge_seam_running_off_its_face_is_named_in_a_request`]:
/// its boxes, its radius, the edge that builds alone and the seam that does
/// not.
const BOXES_4_48: [Box; 2] = [
    (
        (
            2.046_355_204_862_794,
            2.590_597_502_362_926,
            3.527_221_948_704_642_3,
        ),
        [
            1.628_127_847_034_723_4,
            0.037_105_525_081_733_15,
            1.679_059_340_380_058_4,
        ],
        [
            0.222_768_821_511_279_55,
            -0.798_630_498_789_225_4,
            -0.559_073_679_013_910_4,
        ],
        [0.0, -0.573_484_601_339_466_4, 0.819_216_340_185_248_8],
    ),
    (
        (
            2.120_327_165_027_590_8,
            5.147_019_993_568_881,
            5.548_783_423_281_569,
        ),
        [
            1.396_815_761_480_637_4,
            -0.969_516_907_142_788,
            1.313_475_598_868_063,
        ],
        [
            -0.578_968_739_511_853_3,
            0.012_785_328_081_205_307,
            -0.815_249_491_906_564_7,
        ],
        [
            -0.815_349_740_091_977_8,
            -0.009_078_687_242_343_265,
            0.578_897_554_641_492_6,
        ],
    ),
];
const R_4_48: f64 = 0.338_100_226_541_891_4;
const KEPT_4_48: [f64; 3] = [
    0.422_658_230_942_622_67,
    -0.532_325_447_644_285_6,
    2.012_152_996_941_001_2,
];
const FAILING_4_48: [f64; 3] = [
    -0.341_495_286_136_137_1,
    -0.985_859_245_286_397_8,
    2.355_535_902_954_325_7,
];

/// A seam whose ball rests on the far edge of the narrow face beside it
/// and whose contact runs off the face it touches, asked with an edge
/// meeting it at a vertex.
#[test]
fn a_far_edge_seam_running_off_its_face_is_named_in_a_request() {
    refused_in_its_words(
        BOXES_4_48,
        R_4_48,
        KEPT_4_48,
        FAILING_4_48,
        "rests on the far edge of the narrow face beside it, and the ball's contact runs off \
         the face it touches",
    );
}

/// A seam whose ball rests on the far edge of the narrow face beside it
/// and comes onto the face beyond that edge, asked with an edge sharing no
/// vertex with it.
#[test]
fn a_far_edge_seam_coming_onto_the_face_beyond_is_named_in_a_request() {
    refused_in_its_words(
        [
            (
                (
                    5.813_917_018_643_573,
                    2.781_873_304_770_357_4,
                    3.326_417_342_507_062,
                ),
                [
                    0.185_608_055_292_724_4,
                    1.249_698_128_534_607,
                    0.347_100_533_503_728_94,
                ],
                [
                    0.478_044_565_884_413_96,
                    -0.791_048_182_948_060_7,
                    -0.381_727_868_098_405_75,
                ],
                [0.0, -0.434_603_671_207_103_2, 0.900_621_812_401_469_8],
            ),
            (
                (
                    3.642_183_353_876_019,
                    4.849_374_161_161,
                    4.614_198_247_559_818,
                ),
                [
                    1.790_308_512_570_206_7,
                    -1.083_074_821_839_066_4,
                    -0.908_011_099_734_421_3,
                ],
                [
                    0.303_083_969_976_255_25,
                    -0.762_178_037_385_555_7,
                    0.572_035_616_435_318_6,
                ],
                [
                    -0.952_963_854_059_235_8,
                    -0.242_405_778_997_327_85,
                    0.181_932_215_853_229_9,
                ],
            ),
        ],
        0.188_995_990_961_548,
        [
            -1.036_101_097_554_969_2,
            0.650_847_929_649_992_5,
            0.058_119_641_241_772_21,
        ],
        [
            1.518_248_129_862_774_6,
            -1.188_022_581_077_675,
            -0.829_244_914_926_089,
        ],
        "rests on the far edge of the narrow face beside it, and the ball comes onto the face \
         beyond that edge",
    );
}

/// A short edge whose one-edge check reads its ball resting on the far
/// edges of both its faces, yet which is built when asked alone, asked
/// with an edge meeting it at a vertex: it is not named as refused alone,
/// and the request keeps its own refusal.
#[test]
fn an_edge_built_alone_is_not_named_as_refused_alone() {
    let mut m = Model::new();
    let solid = fused(
        &mut m,
        [
            (
                (
                    5.920_688_173_524_28,
                    4.832_475_255_002_235,
                    4.541_222_045_411_509,
                ),
                [
                    0.414_714_733_857_129_3,
                    -0.347_696_674_917_261_2,
                    0.073_040_045_168_928_37,
                ],
                [
                    -0.243_801_466_383_949_28,
                    0.405_398_402_813_933_3,
                    -0.881_029_500_065_093_3,
                ],
                [
                    -0.969_825_162_072_544,
                    -0.101_911_900_145_517_94,
                    0.221_479_388_701_734_3,
                ],
            ),
            (
                (
                    5.484_375_827_114_805,
                    5.461_342_539_613_229,
                    2.859_486_759_485_009,
                ),
                [
                    -0.698_666_334_538_385_2,
                    -1.556_400_745_023_752_5,
                    -0.786_415_711_523_769_1,
                ],
                [
                    0.536_341_877_273_511_3,
                    0.489_623_567_289_310_95,
                    0.687_463_564_880_070_8,
                ],
                [
                    -0.844_000_823_863_772,
                    0.311_143_799_641_229_96,
                    0.436_866_278_467_556_4,
                ],
            ),
        ],
    );
    let r = 0.368_628_532_537_498_67;
    let long = edge_at(
        &m,
        &solid,
        [
            -3.446_875_231_559_856,
            -0.103_028_300_177_210_99,
            1.254_214_414_930_685_5,
        ],
    );
    let short = edge_at(
        &m,
        &solid,
        [
            -5.203_746_886_867_06,
            0.142_993_666_938_886_04,
            1.853_586_851_721_150_7,
        ],
    );
    assert!(builds(&m, &solid, &long, r) && builds(&m, &solid, &short, r));
    let why = refused(&m, &solid, &[&long, &short], r);
    assert!(
        !why.contains("refused when asked alone")
            && why.contains("across a face that does not reach so far"),
        "{why}"
    );
}

/// The checked and the partial builds of the request above name the same
/// edge and build the same: the checked one refuses the seam (index 1),
/// in the seam's own words; the partial one rounds the other edge alone,
/// as it does asked alone, and refuses the seam. Their searches probe
/// builds, which the reading of the seam alone stays out of.
#[test]
fn a_checked_and_a_partial_build_keep_their_blamed_edge() {
    let mut m = Model::new();
    let solid = fused(&mut m, BOXES_4_48);
    let kept = edge_at(&m, &solid, KEPT_4_48);
    let failing = edge_at(&m, &solid, FAILING_4_48);
    let alone = refused(&m, &solid, &[&failing], R_4_48);
    let request = BlendRequest::new().round([kept.clone(), failing], R_4_48);
    let refusal = request
        .build_checked(&mut m.clone(), &solid, T)
        .expect_err("the pair is refused");
    assert_eq!((refusal.edges, refusal.culprits), (vec![1], vec![1]));
    let OgeomError::Construction(why) = refusal.error else {
        panic!("not a construction refusal: {:?}", refusal.error);
    };
    assert_eq!(
        why.to_string(),
        format!("an edge of the request is refused when asked alone: {alone}")
    );
    let mut partial = m.clone();
    let (built, refused) = request.build_partial(&mut partial, &solid, T).unwrap();
    assert!(
        ogeom_algo::check(&partial, &built.shape, T)
            .unwrap()
            .is_valid()
    );
    assert_eq!(
        refused
            .iter()
            .map(|r| (r.edges.clone(), r.culprits.clone()))
            .collect::<Vec<_>>(),
        vec![(vec![1], vec![1])]
    );
    let mut single = m.clone();
    let one = BlendRequest::new()
        .round([kept], R_4_48)
        .build(&mut single, &solid, T)
        .unwrap();
    let volume = |m: &Model, s: &Shape| {
        ogeom_algo::volume_properties(m, s, ogeom_mesh::Deflection::default(), T)
            .unwrap()
            .mass
    };
    assert!((volume(&partial, &built.shape) - volume(&single, &one.shape)).abs() < 1e-9);
}

/// A plate 1 thick whose top front edge is rounded at 1.5: the ball sets
/// back 1.5 down the front face, which reaches only 1. Asked with the
/// bottom back edge, the request's check blames the top edge in the very
/// words it is refused in alone, so the request is refused in those words
/// as they stand, with no edge named as refused alone.
#[test]
fn an_edge_refused_alone_in_the_request_s_words_is_not_reworded() {
    let mut m = Model::new();
    let frame = Frame::new(Point::ORIGIN, Direction::Z, Direction::X, T).unwrap();
    let plate = ogeom_algo::make_box(&mut m, frame, (10.0, 10.0, 1.0), T)
        .unwrap()
        .shape;
    let top_front = edge_at(&m, &plate, [5.0, 0.0, 1.0]);
    let bottom_back = edge_at(&m, &plate, [5.0, 10.0, 0.0]);
    let alone = refused(&m, &plate, &[&top_front], 1.5);
    assert!(
        alone.contains("across a face that does not reach so far"),
        "{alone}"
    );
    assert_eq!(refused(&m, &plate, &[&top_front, &bottom_back], 1.5), alone);
}
