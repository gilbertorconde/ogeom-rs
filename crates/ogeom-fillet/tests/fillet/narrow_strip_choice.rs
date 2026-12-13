//! A round wider than both faces beside its edge: the narrower strip is the
//! one taken off whole, and none is taken where the faces closing over it
//! already meet along an edge (ADR 0001, amendment "M5d").
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_core::Tolerances;
use ogeom_fillet::BlendRequest;
use ogeom_geom::Curve3d as _;
use ogeom_math::{Direction, Frame, Point, Vector};
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

fn volume(m: &Model, s: &Shape) -> f64 {
    let deflection = ogeom_mesh::Deflection {
        chord: 1e-6,
        ..ogeom_mesh::Deflection::default()
    };
    ogeom_algo::volume_properties(m, s, deflection, T)
        .unwrap()
        .mass
}

/// The edge of `s` from `a` to `b`, either way round.
fn edge_between(m: &Model, s: &Shape, a: Point, b: Point) -> Option<Shape> {
    explore_unique(m, s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .find(|e| {
            let Some((c, (lo, hi))) = ogeom_algo::placed_edge_curve(m, e, T).unwrap() else {
                return false;
            };
            let (p, q) = (c.point_at(lo, T).unwrap(), c.point_at(hi, T).unwrap());
            (p.distance(a) < 1e-7 && q.distance(b) < 1e-7)
                || (p.distance(b) < 1e-7 && q.distance(a) < 1e-7)
        })
}

/// A unit-deep prism over the plan `points`, counter-clockwise.
fn prism(m: &mut Model, points: &[[f64; 2]]) -> Shape {
    let pts: Vec<Point> = points.iter().map(|p| Point::new(p[0], p[1], 0.0)).collect();
    let wire = ogeom_algo::make_polygon(m, &pts, true, T).unwrap().shape;
    let plane: ogeom_geom::SurfaceGeometry = ogeom_geom::PlaneSurface::over(
        ogeom_math::Plane::through(Point::ORIGIN, Direction::Z),
        (-1e3, 1e3),
        (-1e3, 1e3),
    )
    .unwrap()
    .into();
    let face = ogeom_algo::make_face(m, plane, &[wire], T).unwrap().shape;
    let made = ogeom_algo::make_prism(m, &face, Vector::new(0.0, 0.0, 1.0), T)
        .unwrap()
        .shape;
    explore_unique(m, &made, ShapeType::Solid)
        .unwrap()
        .into_iter()
        .next()
        .unwrap_or(made)
}

/// The area a round of radius `r` takes from a convex corner of interior
/// angle `theta`.
fn corner_area(r: f64, theta: f64) -> f64 {
    r * r * (1.0 / (theta / 2.0).tan() - (core::f64::consts::PI - theta) / 2.0)
}

/// A knife edge of 20 degrees between a strip 0.15 wide and one 0.8 wide,
/// both narrower than the setback of a 0.2 round across a 160 degree turn
/// (1.13). The ball rests on the wide face and on the face past the narrow
/// strip: the plan loses the narrow strip's corner to where those two
/// faces' lines meet, and that corner is rounded. Mirrored, so that the
/// wide face comes first in either order.
#[test]
fn the_narrower_of_two_strips_is_taken_off_whole() {
    let r = 0.2;
    let (s20, c20) = 20f64.to_radians().sin_cos();
    let b = [0.15 * c20, 0.15 * s20];
    let (c, d) = ([0.8, 0.0], [0.7, 2.0]);
    // Where the wide face's line meets the line of the face past the strip.
    let p = b[0] - b[1] * (d[0] - b[0]) / (d[1] - b[1]);
    let theta = (d[1] - b[1]).atan2(d[0] - b[0]);
    let kept = 0.5 * ((c[0] - p) * d[1] - (d[0] - p) * c[1]);
    let expected = kept - corner_area(r, theta);
    for mirror in [1.0, -1.0] {
        let flip = |q: [f64; 2]| [q[0], mirror * q[1]];
        let mut plan = vec![[0.0, 0.0], flip(c), flip(d), flip(b)];
        if mirror < 0.0 {
            plan.reverse();
        }
        let mut m = Model::new();
        let solid = prism(&mut m, &plan);
        let edge = edge_between(&m, &solid, Point::ORIGIN, Point::new(0.0, 0.0, 1.0)).unwrap();
        let built = BlendRequest::new()
            .round([edge], r)
            .build(&mut m, &solid, T)
            .unwrap();
        assert!(ogeom_algo::check(&m, &built.shape, T).unwrap().is_valid());
        let got = volume(&m, &built.shape);
        assert!(
            (got - expected).abs() < 1e-6,
            "mirror {mirror}: volume {got}, expected {expected}"
        );
    }
}

/// Two boxes fused at a slant leave a slit 7 degrees wide under an
/// overhang, its floor a triangle whose far edge leaves the seam at one
/// end. The face past that edge already meets the seam's other face along
/// an edge from there, which is not asked: taking the triangle off would
/// round that edge too, so the triangle is not taken off.
#[test]
fn a_strip_whose_closing_faces_already_meet_is_not_taken() {
    let mut m = Model::new();
    let boxes = [
        (
            (
                3.989_147_868_015_328_5,
                2.737_661_299_007_932,
                4.500_524_333_805_354,
            ),
            [
                -1.652_418_905_628_996_6,
                0.913_513_767_028_110_8,
                -0.224_864_429_025_378_5,
            ],
            [
                -0.045_285_559_467_436_12,
                -0.716_875_625_556_440_2,
                0.695_728_794_564_939_4,
            ],
            [0.0, 0.696_443_287_713_458_9, 0.717_611_835_882_650_7],
        ),
        (
            (
                3.513_128_300_955_904_2,
                2.504_556_122_659_612_7,
                2.913_668_729_043_71,
            ),
            [
                -1.949_648_016_386_762,
                1.234_431_598_948_592_8,
                -0.371_880_915_462_501_35,
            ],
            [
                -0.110_467_016_296_947_34,
                -0.655_523_370_787_010_6,
                -0.747_051_637_212_907_2,
            ],
            [0.0, -0.751_651_904_206_842_9, 0.659_560_016_148_816_4],
        ),
    ];
    let [a, b] = boxes.map(|(size, at, z, x)| {
        let z = Direction::new(Vector::new(z[0], z[1], z[2]), T).unwrap();
        let x = Direction::new(Vector::new(x[0], x[1], x[2]), T).unwrap();
        let frame = Frame::new(Point::new(at[0], at[1], at[2]), z, x, T).unwrap();
        ogeom_algo::make_box(&mut m, frame, size, T).unwrap().shape
    });
    let solid = ogeom_bool::fuse(&mut m, &a, &b, T).unwrap().shape;
    let v = Point::new(
        -1.949_648_016_386_762,
        -0.533_289_695_760_736_7,
        1.179_260_349_742_421_7,
    );
    let seam = edge_between(
        &m,
        &solid,
        Point::new(
            -2.474_572_072_873_933_3,
            -1.367_736_693_684_917,
            1.989_092_325_189_346_9,
        ),
        v,
    )
    .unwrap();
    let beyond = Point::new(
        -1.960_969_604_871_621_2,
        0.923_551_176_570_495_1,
        -0.234_605_748_987_341_54,
    );
    assert!(edge_between(&m, &solid, beyond, v).is_some());
    let radius = 0.388_942_021_935_939_7;
    // Handed back from taking the floor off; the ball past it is the next
    // layer's, refused by name until then.
    let refused = BlendRequest::new()
        .round([seam], radius)
        .build(&mut m, &solid, T)
        .unwrap_err()
        .to_string();
    assert!(
        refused.contains("does not rest on that edge over the whole crease"),
        "{refused}"
    );
}

/// A knife edge of 20 degrees whose narrow face ends at a reflex corner,
/// past which the face beyond turns from the wide face's plane by `turn`
/// degrees and meets it beyond the knife. The round of that crease sets
/// back `0.2 tan(turn / 2)`, less than the reflex corner stands from it
/// along the face beyond, so a ball touching the wide face and the reflex
/// corner reaches material between the knife and the crease: the narrow
/// face is not taken off whole there.
#[test]
fn a_strip_past_the_crease_round_s_reach_is_not_taken() {
    let r = 0.2;
    let (s20, c20) = 20f64.to_radians().sin_cos();
    let b = [0.15 * c20, 0.15 * s20];
    for turn in [10.0_f64, 30.0] {
        let (st, ct) = turn.to_radians().sin_cos();
        // The reflex corner stands `b[1] / st` from the crease.
        assert!(b[1] / st > r * (0.5 * turn.to_radians()).tan());
        let d = [b[0] - 2.0 * ct, b[1] + 2.0 * st];
        let plan = [[0.0, 0.0], [3.0, 0.0], [3.0, 3.0], [d[0], 3.0], d, b];
        let mut m = Model::new();
        let solid = prism(&mut m, &plan);
        let edge = edge_between(&m, &solid, Point::ORIGIN, Point::new(0.0, 0.0, 1.0)).unwrap();
        let refused = BlendRequest::new()
            .round([edge], r)
            .build(&mut m, &solid, T)
            .unwrap_err()
            .to_string();
        assert!(
            refused.contains("does not reach so far"),
            "{turn}: {refused}"
        );
    }
}

/// The knife above where the face past the reflex corner turns 78 degrees:
/// the knife and the reflex corner stand 0.152 and 0.052 from the crease
/// the wide face and that face close in, within its setback (0.162), so no
/// ball reaches the sliver between the knife and the crease. The narrow
/// face comes off whole: the plan loses that sliver, and the crease's
/// corner of 102 degrees is rounded.
#[test]
fn a_strip_just_inside_the_crease_round_s_reach_is_taken() {
    let r = 0.2;
    let (s20, c20) = 20f64.to_radians().sin_cos();
    let b = [0.15 * c20, 0.15 * s20];
    let turn = 78f64.to_radians();
    let (st, ct) = turn.sin_cos();
    let p = b[0] + b[1] * ct / st;
    assert!(p.max(b[1] / st) < r * (0.5 * turn).tan());
    let d = [b[0] - 2.0 * ct, b[1] + 2.0 * st];
    let plan = [[0.0, 0.0], [3.0, 0.0], [3.0, 3.0], [d[0], 3.0], d, b];
    let area = 0.5
        * plan
            .iter()
            .zip(plan.iter().cycle().skip(1))
            .map(|(p, q)| p[0] * q[1] - q[0] * p[1])
            .sum::<f64>();
    // The plan less the sliver between the knife and the crease at `p`.
    let expected = area - 0.5 * p * b[1] - corner_area(r, core::f64::consts::PI - turn);
    let mut m = Model::new();
    let solid = prism(&mut m, &plan);
    let edge = edge_between(&m, &solid, Point::ORIGIN, Point::new(0.0, 0.0, 1.0)).unwrap();
    let built = BlendRequest::new()
        .round([edge], r)
        .build(&mut m, &solid, T)
        .unwrap();
    assert!(ogeom_algo::check(&m, &built.shape, T).unwrap().is_valid());
    let got = volume(&m, &built.shape);
    assert!(
        (got - expected).abs() < 1e-6,
        "volume {got}, expected {expected}"
    );
}

/// Two boxes fused at a slant leave a slit 14 degrees wide, whose floor
/// seam meets a convex edge of the solid at a vertex. Alone the seam's
/// ball rests on the far edge of the narrow face beside it, and with the
/// convex edge asked too the two rounds meet at that vertex, one concave
/// past the narrow face, one convex: a corner not built. The request is
/// refused in those words, not by the seam's setback across the narrow
/// face.
#[test]
fn a_slit_seam_meeting_a_convex_round_is_refused_by_name() {
    let mut m = Model::new();
    let boxes = [
        (
            (
                5.563_556_801_182_165,
                3.694_822_296_023_351_4,
                4.910_261_542_056_647,
            ),
            [
                0.809_282_206_145_868_4,
                -1.806_764_447_212_562_8,
                -1.223_895_654_531_831_5,
            ],
            [
                -0.862_878_129_332_841_9,
                0.211_813_409_763_837_83,
                0.458_886_057_059_126_44,
            ],
            [0.0, 0.907_944_444_097_326, -0.419_090_546_818_700_9],
        ),
        (
            (
                4.152_323_410_122_213,
                4.174_491_300_329_292,
                2.228_746_628_141_250_2,
            ),
            [
                -1.286_369_092_491_499_9,
                -1.390_463_943_396_972_5,
                -0.352_855_743_710_191_1,
            ],
            [
                -0.051_167_279_328_412_515,
                0.625_670_478_637_448_5,
                0.778_407_580_697_743_9,
            ],
            [
                -0.998_690_096_839_919_8,
                -0.032_055_846_202_223_22,
                -0.039_881_238_673_481_57,
            ],
        ),
    ];
    let [a, b] = boxes.map(|(size, at, z, x)| {
        let z = Direction::new(Vector::new(z[0], z[1], z[2]), T).unwrap();
        let x = Direction::new(Vector::new(x[0], x[1], x[2]), T).unwrap();
        let frame = Frame::new(Point::new(at[0], at[1], at[2]), z, x, T).unwrap();
        ogeom_algo::make_box(&mut m, frame, size, T).unwrap().shape
    });
    let solid = ogeom_bool::fuse(&mut m, &a, &b, T).unwrap().shape;
    let corner = Point::new(
        -4.346_212_776_566_023_5,
        -1.423_922_103_547_034_4,
        -0.394_481_625_681_999_4,
    );
    let seam = edge_between(
        &m,
        &solid,
        Point::new(
            -2.328_747_852_033_759,
            -1.423_922_103_547_034_9,
            -0.394_481_625_681_999_96,
        ),
        corner,
    )
    .unwrap();
    let convex = edge_between(
        &m,
        &solid,
        Point::new(
            -5.295_082_775_547_929,
            -2.102_841_872_909_23,
            -1.865_336_640_808_141_3,
        ),
        corner,
    )
    .unwrap();
    let r = 0.196_875_186_869_026_16;
    let alone = BlendRequest::new()
        .round([seam.clone()], r)
        .build(&mut m, &solid, T)
        .unwrap_err()
        .to_string();
    assert!(
        alone.contains("does not rest on that edge over the whole crease"),
        "{alone}"
    );
    let both = BlendRequest::new()
        .round([seam, convex], r)
        .build(&mut m, &solid, T)
        .unwrap_err()
        .to_string();
    assert!(
        both.contains("meets a convex round of the request at a vertex"),
        "{both}"
    );
}
