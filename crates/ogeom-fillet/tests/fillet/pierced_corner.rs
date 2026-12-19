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

/// The convex rail reaches the sharp line beyond its far end. The patch
/// keeps that edge sharp and meets the convex round's plane on the rest.
#[test]
fn a_signed_corner_runs_past_the_end_of_the_sharp_seam() {
    for shift in [[0.0; 3], [-13.0, 8.0, 48.0]] {
        check_short_seam(shift);
    }
}

fn check_short_seam(shift: [f64; 3]) {
    use ogeom_geom::{Surface as _, SurfaceGeometry};
    let mut model = Model::new();
    let moved = |p: [f64; 3]| std::array::from_fn(|i| p[i] + shift[i]);
    let solid = fused(
        &mut model,
        [
            (
                (3.901488892813193, 5.49647883794862, 3.961140795665687),
                moved([
                    -1.3247591573026738,
                    -1.7119605802968336,
                    -1.3486692184036633,
                ]),
                [
                    -0.656348592412643,
                    -0.7528739847499983,
                    0.048859884615106396,
                ],
                [0.0, 0.06476158987458085, 0.997900764844339],
            ),
            (
                (3.587384684730772, 5.397890104780872, 2.707596702740504),
                moved([-0.8270975187169629, 0.6878817940313859, -1.2752891538736435]),
                [-0.6088429988715164, 0.6667355814982436, -0.4298533088035239],
                [0.0, -0.5418609919078763, -0.8404681228033652],
            ),
        ],
    );
    let r = 0.31150557652458893;
    let [seam, convex, third, sharp] = [
        [-3.601915, 0.294466, -1.021649],
        [-5.007970, 1.485561, -1.556181],
        [-1.846891, -1.258680, -1.378086],
        [-4.602960, 1.083050, -1.530059],
    ]
    .map(|p| edge_at(&model, &solid, moved(p)).0);
    let (a, b) = ogeom_algo::edge_vertices(&model, &sharp).unwrap().unwrap();
    let contains = |s: &Shape, v: &Shape| {
        explore_unique(&model, s, ShapeType::Vertex)
            .unwrap()
            .iter()
            .any(|w| w.is_same(v))
    };
    let o = if contains(&convex, &a) { a } else { b };
    let n = ogeom_topo::ancestors_of(&model, &solid, &sharp, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| {
            explore_unique(&model, f, ShapeType::Edge)
                .unwrap()
                .iter()
                .any(|e| e.is_same(&convex))
        })
        .unwrap();
    // Oriented flux of the five Kato sectors by independent 96- and
    // 144-point quadrature, plus the cylindrical spandrels cut flush.
    // The plane areas are polygon sums with the convex rail ending at
    // the adjacent crossing, plus the triangle up to the sharp line.
    for (asked, expected, clipped) in [
        (
            vec![&seam, &convex, &third],
            129.204935617962,
            11.423209624288,
        ),
        (vec![&seam, &convex], 129.234565546191, 11.860918372178),
    ] {
        let mut first = None;
        let mut reversed = asked.clone();
        reversed.reverse();
        reversed.push(&seam);
        for order in [&asked, &reversed] {
            let mut m = model.clone();
            let result = BlendRequest::new()
                .round(order.iter().map(|e| (*e).clone()), r)
                .build(&mut m, &solid, T)
                .unwrap();
            let s = &result.shape;
            let check = ogeom_algo::check(&m, s, T).unwrap();
            assert!(check.is_valid(), "{:?}", check.problems);
            let mesh =
                ogeom_mesh::triangulate(&m, s, ogeom_mesh::Deflection::default(), T).unwrap();
            assert!(mesh.is_closed());
            let volume = ogeom_algo::volume_properties(&m, s, ogeom_mesh::Deflection::default(), T)
                .unwrap()
                .mass;
            // One part per million for integration of the fitted patches.
            assert!((volume - expected).abs() < 1e-6 * expected, "{volume}");
            let area = |f: &Shape| {
                ogeom_algo::surface_properties(&m, f, ogeom_mesh::Deflection::default(), T)
                    .unwrap()
                    .mass
            };
            let image = |f: &Shape| {
                let [kept] = result.history.modified(f) else {
                    panic!("no unique image of {f:?}");
                };
                kept
            };
            // The plane areas and straight lengths come from intersections
            // of planes, to within the kernel's distance resolution.
            let plane = image(&n);
            assert!((area(plane) - clipped - 0.0279020698402).abs() < T.confusion());
            let faces = explore_unique(&m, s, ShapeType::Face).unwrap();
            for f in explore_unique(&model, &solid, ShapeType::Face).unwrap() {
                if asked.iter().all(|e| {
                    let (p, q) = ogeom_algo::edge_vertices(&model, e).unwrap().unwrap();
                    !contains(&f, &p) && !contains(&f, &q)
                }) {
                    assert!((area(&f) - area(image(&f))).abs() < T.confusion());
                }
            }
            for edge in &asked {
                let [strip] = result.history.generated(edge) else {
                    panic!("no unique strip");
                };
                assert!(faces.iter().any(|f| f.is_same(strip)));
                let data = m.node(strip).unwrap().data().as_face().unwrap();
                let Some(SurfaceGeometry::Cylinder(c)) = m.geometry().surface(data.surface) else {
                    panic!("the strip must be a cylinder");
                };
                assert!((c.cylinder().radius() - r).abs() < T.confusion());
                if edge.is_same(&seam) {
                    // Both rail ends on the oblique end plane, not a square cut.
                    for end in [
                        Point::new(-2.721763540457, -0.427410045994, -0.321593135625),
                        Point::new(-2.489833372765, -0.384667936040, -0.583802058957),
                    ] {
                        assert!(
                            explore_unique(&m, strip, ShapeType::Vertex)
                                .unwrap()
                                .iter()
                                .any(|v| {
                                    m.node(v)
                                        .unwrap()
                                        .data()
                                        .as_vertex()
                                        .unwrap()
                                        .point
                                        .distance(end + Vector::new(shift[0], shift[1], shift[2]))
                                        < T.confusion()
                                })
                        );
                    }
                }
            }
            let mut joins = [false; 2];
            let mut worst = 0.0_f64;
            let mut least = f64::INFINITY;
            // Sum of the three outward plane normals: the whole corner
            // projects onto its perpendicular plane without turning over.
            let out = Vector::new(0.656348592413, 1.229973386783, -0.206292526656);
            let sectors = faces.iter().filter(|face| {
                let d = m.node(face).unwrap().data().as_face().unwrap();
                matches!(
                    m.geometry().surface(d.surface),
                    Some(SurfaceGeometry::BSpline(_))
                )
            });
            for sector in sectors {
                assert!(
                    result
                        .history
                        .generated(&o)
                        .iter()
                        .any(|p| p.is_same(sector)),
                    "unattributed vertex patch"
                );
            }
            for patch in result.history.generated(&o) {
                let data = m.node(patch).unwrap().data().as_face().unwrap();
                let Some(SurfaceGeometry::BSpline(surface)) = m.geometry().surface(data.surface)
                else {
                    panic!("the vertex generates the patch");
                };
                for u in surface.u_knots().knots().windows(2).filter(|x| x[0] < x[1]) {
                    for v in surface.v_knots().knots().windows(2).filter(|x| x[0] < x[1]) {
                        let (a, b) = surface
                            .d1_at(u[0].midpoint(u[1]), v[0].midpoint(v[1]), T)
                            .unwrap();
                        least = least.min(a.cross(b).dot(out));
                    }
                }
                for c in ogeom_fillet::analyse_blend(&m, s, patch, 33, T).unwrap() {
                    // The bands' fit target in millimetres and radians.
                    assert!(c.gap < 2e-4, "{c:?}");
                    let crease = c.edge.is_same(image(&sharp));
                    if crease || c.neighbour.is_same(plane) {
                        let (curve, (l, h)) = ogeom_algo::placed_edge_curve(&m, &c.edge, T)
                            .unwrap()
                            .unwrap();
                        let length = curve
                            .point_at(l, T)
                            .unwrap()
                            .distance(curve.point_at(h, T).unwrap());
                        let want = if crease {
                            0.117281643416
                        } else {
                            0.357322218199
                        };
                        assert!((length - want).abs() < T.confusion(), "{length}");
                        joins[usize::from(crease)] = true;
                    }
                    if crease {
                        assert!((c.tangency_error - 0.8737955618997355_f64.acos()).abs() < 2e-4);
                    } else {
                        worst = worst.max(c.tangency_error);
                    }
                }
            }
            assert_eq!(joins, [true, true]);
            assert!(least > 0.0 && worst < 2e-4);
            let signature = (volume.to_bits(), area(plane).to_bits(), least.to_bits());
            assert_eq!(*first.get_or_insert(signature), signature);
        }
    }
}
