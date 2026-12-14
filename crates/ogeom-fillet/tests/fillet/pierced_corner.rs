//! Two boxes fused so that one's convex edge pierces the other's face: at
//! the piercing vertex the convex edge meets two concave seams. Rounding
//! the convex edge and one seam there, the third edge left sharp, is a
//! corner of both kinds; where its setbacks do not fit it is refused by
//! name, as is a request holding an edge that fails, asked alone, the
//! check of a request of one edge.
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

/// The edge of `s` whose middle lies nearest `at`, and its two ends.
fn edge_at(m: &Model, s: &Shape, at: [f64; 3]) -> (Shape, [Point; 2]) {
    let at = Point::new(at[0], at[1], at[2]);
    explore_unique(m, s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .map(|e| {
            let (c, (lo, hi)) = ogeom_algo::placed_edge_curve(m, &e, T).unwrap().unwrap();
            let ends = [c.point_at(lo, T).unwrap(), c.point_at(hi, T).unwrap()];
            (e, ends)
        })
        .min_by(|(_, a), (_, b)| {
            let off = |p: &[Point; 2]| p[0].midpoint(p[1]).distance(at);
            off(a).total_cmp(&off(b))
        })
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

fn built(m: &Model, solid: &Shape, edge: &Shape, r: f64) -> bool {
    let mut m = m.clone();
    BlendRequest::new()
        .round([edge.clone()], r)
        .build(&mut m, solid, T)
        .is_ok_and(|b| ogeom_algo::check(&m, &b.shape, T).unwrap().is_valid())
}

/// The seam's ball rides past the side of the pierced face near the seam's
/// far end, so its contact on that face runs off it there: cut off. Each
/// round alone is built; together they meet at the piercing vertex, and
/// the request is refused there by name.
#[test]
fn a_cut_off_seam_meeting_a_convex_round_is_refused_by_name() {
    let mut m = Model::new();
    let solid = fused(
        &mut m,
        [
            (
                (
                    3.150_970_384_475_422_7,
                    5.032_327_058_502_627,
                    3.625_118_193_862_456,
                ),
                [
                    1.734_711_848_283_525_5,
                    0.505_334_838_488_550_5,
                    1.367_236_918_716_202,
                ],
                [
                    -0.604_477_933_780_439_5,
                    -0.341_934_551_384_827_15,
                    -0.719_504_822_875_974_7,
                ],
                [
                    -0.796_621_884_944_501_6,
                    0.259_460_473_049_446_14,
                    0.545_961_386_319_973_2,
                ],
            ),
            (
                (
                    4.533_573_978_070_027,
                    5.884_418_279_092_928_5,
                    3.889_828_775_593_254_6,
                ),
                [
                    0.545_265_415_323_752,
                    1.009_207_665_945_975_2,
                    -1.475_489_390_012_601,
                ],
                [
                    0.692_566_137_234_102_7,
                    0.344_652_062_617_597_34,
                    -0.633_693_223_326_610_9,
                ],
                [
                    -0.721_354_382_780_498_7,
                    0.330_897_480_343_538_6,
                    -0.608_403_412_174_573,
                ],
            ),
        ],
    );
    let r = 0.270_251_577_691_301_3;
    let (convex, a) = edge_at(
        &m,
        &solid,
        [
            -2.446_919_830_072_775_2,
            4.459_205_355_267_848,
            -2.037_019_704_188_529,
        ],
    );
    let (seam, b) = edge_at(
        &m,
        &solid,
        [
            -1.191_853_846_530_219_3,
            2.895_275_452_176_504_5,
            -2.348_203_195_334_715_8,
        ],
    );
    let v = a
        .into_iter()
        .find(|p| b.iter().any(|q| q.distance(*p) < 1e-9))
        .expect("the two edges meet at the piercing vertex");
    assert!(built(&m, &solid, &convex, r) && built(&m, &solid, &seam, r));
    let why = refused(&m, &solid, &[&convex, &seam], r);
    // The seam asked twice is the same request.
    assert_eq!(refused(&m, &solid, &[&convex, &seam, &seam], r), why);
    let at = format!("({:.6}, {:.6}, {:.6})", v.x, v.y, v.z);
    assert!(
        why.contains(&format!(
            "a convex and a concave round of the request meet at {at} beside an edge left sharp"
        )) && why.contains("contact runs off a face across one of its sides, cut off"),
        "{why}"
    );
}

/// The convex edge from the piercing vertex is shorter than the radius,
/// the seam 0.538 long, not twice it: together their setbacks take a face
/// at that vertex past the seam, its corners reversed along it. Each round
/// alone is built; together the request is refused by name, naming the
/// seam's length.
#[test]
fn a_corner_set_back_past_a_short_convex_edge_is_refused_by_name() {
    let mut m = Model::new();
    let solid = fused(
        &mut m,
        [
            (
                (
                    4.864_616_531_692_77,
                    5.739_958_855_521_811,
                    5.081_278_687_279_605,
                ),
                [
                    1.033_039_965_874_484,
                    0.943_927_056_854_556_6,
                    1.997_381_925_547_828,
                ],
                [
                    -0.606_919_322_697_953,
                    0.764_718_707_704_242_3,
                    0.216_458_388_202_009_24,
                ],
                [
                    -0.794_763_446_401_417,
                    -0.583_975_725_400_806_7,
                    -0.165_297_962_500_279_12,
                ],
            ),
            (
                (
                    4.522_808_398_759_492_5,
                    3.693_074_879_260_833,
                    4.021_833_454_914_002_5,
                ),
                [
                    -1.482_358_738_387_523_2,
                    1.076_187_651_604_084,
                    1.770_049_944_604_371_8,
                ],
                [
                    -0.553_619_657_250_269_1,
                    -0.650_653_047_580_370_1,
                    0.519_765_222_750_109_7,
                ],
                [-0.0, 0.624_140_455_066_835_7, 0.781_312_160_630_412_3],
            ),
        ],
    );
    let r = 0.316_314_979_448_644_84;
    let (seam, along) = edge_at(
        &m,
        &solid,
        [
            -5.649_384_583_302_38,
            2.015_383_242_495_844,
            2.300_664_265_363_012,
        ],
    );
    let (convex, ends) = edge_at(
        &m,
        &solid,
        [
            -5.831_787_660_389_675,
            1.881_357_237_978_782_4,
            2.262_727_370_891_04,
        ],
    );
    let length = ends[0].distance(ends[1]);
    assert!(length < r && along[0].distance(along[1]) < 2.0 * r);
    assert!(built(&m, &solid, &convex, r) && built(&m, &solid, &seam, r));
    let why = refused(&m, &solid, &[&seam, &convex], r);
    let seam_length = format!("{:.6}", along[0].distance(along[1]));
    assert_eq!(seam_length, "0.538273");
    assert!(
        why.contains("a convex and a concave round of the request meet at")
            && why.contains(&format!(
                "the setbacks take a face there past its side of length {seam_length}:"
            )),
        "{why}"
    );
}

/// An edge 0.09 long, refused alone because its setback crosses a face
/// that does not reach so far, asked with a far edge sharing no vertex
/// with it: the request is refused in the words of the short edge's own
/// check.
#[test]
fn a_request_holding_an_edge_refused_alone_is_refused_in_its_words() {
    let mut m = Model::new();
    let solid = fused(
        &mut m,
        [
            (
                (
                    4.868_863_054_383_302_5,
                    3.762_712_711_694_877_3,
                    3.179_063_364_307_598,
                ),
                [
                    -0.573_854_805_745_623_9,
                    -1.821_745_810_417_772_4,
                    -1.895_528_365_885_443,
                ],
                [
                    0.347_838_942_485_637_57,
                    -0.646_887_112_164_295_1,
                    0.678_634_757_587_770_5,
                ],
                [-0.0, 0.723_835_148_317_124_7, 0.689_972_954_586_428_9],
            ),
            (
                (
                    2.466_947_267_865_279,
                    3.542_728_274_160_023_4,
                    2.125_494_361_216_165_6,
                ),
                [
                    -0.139_021_018_022_695_84,
                    -0.285_530_949_204_975_1,
                    1.126_924_563_133_334_4,
                ],
                [
                    0.152_081_340_984_574_7,
                    -0.312_671_167_420_119_1,
                    0.937_607_597_446_007,
                ],
                [
                    -0.988_367_980_928_324_9,
                    -0.048_111_079_421_858_11,
                    0.144_270_781_215_498_22,
                ],
            ),
        ],
    );
    let r = 0.231_477_734_621_733_16;
    let (short, a) = edge_at(
        &m,
        &solid,
        [
            -0.139_880_866_149_921_23,
            -0.300_181_667_120_258_2,
            1.170_857_697_546_558_8,
        ],
    );
    let (far, b) = edge_at(
        &m,
        &solid,
        [
            0.184_227_014_686_210_67,
            -2.720_429_853_916_923,
            2.529_442_724_704_270_3,
        ],
    );
    assert!(a[0].distance(a[1]) < 0.1);
    assert!(a.iter().all(|p| b.iter().all(|q| q.distance(*p) > 1.0)));
    let alone = refused(&m, &solid, &[&short], r);
    assert!(alone.contains("does not reach so far"), "{alone}");
    let why = refused(&m, &solid, &[&short, &far], r);
    assert_eq!(
        why,
        format!("an edge of the request fails the check of a request of one edge: {alone}")
    );
}
