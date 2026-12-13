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
/// round that edge too, so the triangle is not taken off. The slit under
/// it is closed only where that face stands square to the seam's other
/// face, and it leans 6 degrees past, so that is handed back too.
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

fn at(p: [f64; 3]) -> Point {
    Point::new(p[0], p[1], p[2])
}

/// A slit under an overhang on the slab under `z = 0`: its floor on that
/// plane, its roof the triangle on `V`, `W` and `Q`, and its mouths the
/// overhang's faces through `V`, `Q`, `X` and through `W`, `Q`, `X`. The
/// overhang is a prism over a triangle in the roof's plane, run along the
/// line where its mouths meet. With `end`, the slab stops at a face that
/// stands `end.1` in front of the mouth through `V` and `X` (`end.0` 0) or
/// through `W` and `X` (1), parallel to it.
fn overhang(m: &mut Model, [v, w, x, q]: [Point; 4], end: Option<(usize, f64)>) -> Shape {
    let base = [v + (v - q) * 2.0, q, w + (w - q) * 2.0];
    let normal = (q - v).cross(w - v);
    let wire = ogeom_algo::make_polygon(m, &base, true, T).unwrap().shape;
    let plane: ogeom_geom::SurfaceGeometry = ogeom_geom::PlaneSurface::over(
        ogeom_math::Plane::through(v, Direction::new(normal, T).unwrap()),
        (-1e3, 1e3),
        (-1e3, 1e3),
    )
    .unwrap()
    .into();
    let face = ogeom_algo::make_face(m, plane, &[wire], T).unwrap().shape;
    let made = ogeom_algo::make_prism(m, &face, (q - x) * (4.0 / q.distance(x)), T)
        .unwrap()
        .shape;
    let roof = explore_unique(m, &made, ShapeType::Solid)
        .unwrap()
        .into_iter()
        .next()
        .unwrap_or(made);
    // The slab's sides: square to that mouth's foot where it has an end.
    let (corner, out) = match end {
        Some((mouth, end)) => {
            let (foot, away) = if mouth == 0 { (v, w) } else { (w, v) };
            let along = (x - foot) / x.distance(foot);
            let out = Vector::new(along.y, -along.x, 0.0);
            let out = if out.dot(away - foot) > 0.0 {
                -out
            } else {
                out
            };
            let side = Vector::new(-out.y, out.x, 0.0);
            (foot + out * (end - 24.0) - side * 12.0, out)
        }
        None => (Point::new(-12.0, -12.0, 0.0), Vector::new(1.0, 0.0, 0.0)),
    };
    let frame = Frame::new(
        corner - Vector::new(0.0, 0.0, 2.0),
        Direction::Z,
        Direction::new(out, T).unwrap(),
        T,
    )
    .unwrap();
    let slab = ogeom_algo::make_box(m, frame, (24.0, 24.0, 2.0), T)
        .unwrap()
        .shape;
    ogeom_bool::fuse(m, &slab, &roof, T).unwrap().shape
}

/// `Q`, `h` over the floor `z = 0`, for the slit on `V`, `W` and `X` on
/// it whose mouth through `V` and `X` stands square to the floor and whose
/// mouth through `W` and `X` leans back to an air angle of `beta` degrees
/// with it.
fn apex([v, w, x]: [Point; 3], h: f64, beta: f64) -> Point {
    let d = (x - w) / x.distance(w);
    let out = Vector::new(d.y, -d.x, 0.0);
    let out = if out.dot(v - w) > 0.0 { -out } else { out };
    let beta = beta.to_radians();
    let n = out * beta.sin() - Vector::new(0.0, 0.0, beta.cos());
    let up = Vector::new(0.0, 0.0, h);
    let s = -(n.dot(v - w) + n.dot(up)) / n.dot(x - v);
    v + (x - v) * s + up
}

/// The slit's floor on `z = 0`: the seam from `V` to `W`, and where the
/// mouths meet the floor, `X`. The mouths' feet stand square at `X`, the
/// one through `W` nearer the seam's direction: the round runs along it,
/// and the mouth through `V` is its end plane, square to it.
const SLIT_FLOOR: [[f64; 3]; 3] = [[0.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.8, 0.4, 0.0]];

/// The round on the seam of the slit under the overhang over `SLIT_FLOOR`
/// open `h` radii at `Q`, its mouth through `W` leaning to `beta` degrees,
/// the slab ending as `end` says.
fn round_slit(
    h: f64,
    beta: f64,
    end: Option<(usize, f64)>,
) -> (Model, Shape, Result<Shape, String>) {
    let [v, w, x] = SLIT_FLOOR.map(at);
    let r = 0.2;
    let mut m = Model::new();
    let solid = overhang(&mut m, [v, w, x, apex([v, w, x], h * r, beta)], end);
    let seam = edge_between(&m, &solid, v, w).unwrap();
    let built = BlendRequest::new()
        .round([seam], r)
        .build(&mut m, &solid, T)
        .map(|b| b.shape)
        .map_err(|e| e.to_string());
    (m, solid, built)
}

/// Both mouths square and the slit open 0.95 of the radius, just under the
/// radius that keeps a ball out over a floor without end. The fill is the
/// slit's tetrahedron and the round along the foot of the mouth through
/// `W`, from the plane square to it through `W` to the other mouth's
/// plane, square to it at `X`. The round's section in that right-angled
/// corner has area `r^2 (1 - pi / 4)`.
#[test]
fn a_slit_open_nearly_a_radius_is_closed() {
    let [v, w, x] = SLIT_FLOOR.map(at);
    let r = 0.2;
    let q = apex([v, w, x], 0.95 * r, 90.0);
    let (m, solid, built) = round_slit(0.95, 90.0, None);
    let built = built.unwrap();
    assert!(ogeom_algo::check(&m, &built, T).unwrap().is_valid());
    let tetra = (w - v).cross(x - v).dot(q - v).abs() / 6.0;
    let expected = tetra + corner_area(r, 0.5 * core::f64::consts::PI) * w.distance(x);
    let added = volume(&m, &built) - volume(&m, &solid);
    assert!(
        (added - expected).abs() < 1e-6,
        "added {added}, expected {expected} (slit {tetra})"
    );
}

/// Square mouths open 1.05 of the radius: a ball resting on the floor in
/// front of either reaches behind it into the slit, where the slit's fill
/// would stand. The slit is not closed and the round past its floor is
/// refused. Open half the radius, the same slit is closed.
#[test]
fn a_slit_a_ball_pokes_into_is_not_closed() {
    let (_, _, open) = round_slit(1.05, 90.0, None);
    let err = open.unwrap_err();
    assert!(err.contains("the ball's sections cross"), "{err}");
    let (m, solid, shut) = round_slit(0.5, 90.0, None);
    let shut = shut.unwrap();
    assert!(ogeom_algo::check(&m, &shut, T).unwrap().is_valid());
    assert!(volume(&m, &shut) > volume(&m, &solid));
}

/// Slits each mouth alone keeps a ball out of, over a floor that ends
/// 0.05 of the radius in front of the mouth through `W`: square open 0.9
/// of the radius, and leaning back to 110 degrees open 0.65 of it, under
/// `r (1 + cos 110)`. A ball resting on the floor's end sits lower than a
/// radius over it and reaches into the slit. Neither slit is closed, and
/// the round past its floor is refused.
#[test]
fn a_slit_over_a_floor_ending_at_its_mouth_is_not_closed() {
    for (h, beta) in [(0.9, 90.0), (0.65, 110.0)] {
        let (_, _, built) = round_slit(h, beta, Some((1, 0.05 * 0.2)));
        let err = built.unwrap_err();
        assert!(
            err.contains("does not rest on that edge over the whole crease"),
            "h {h}, beta {beta}: {err}"
        );
    }
}

/// Square mouths open 0.9 of the radius over a floor cut back to 0.3 of the
/// radius in front of the mouth through `W` only just past `W`, from 0.05
/// to 1.05 radii along that mouth's foot beyond it, and whole everywhere
/// else. A ball resting on the cut floor's end there reaches into the
/// slit past `W`. The band in front of that mouth is read slice by slice
/// past its foot, so the cut is seen; the slit is not closed and the round
/// past its floor is refused.
#[test]
fn a_slit_over_a_floor_cut_back_beside_its_seam_is_not_closed() {
    let [v, w, x] = SLIT_FLOOR.map(at);
    let r = 0.2;
    let mut m = Model::new();
    let solid = overhang(&mut m, [v, w, x, apex([v, w, x], 0.9 * r, 90.0)], None);
    let along = (x - w) / x.distance(w);
    let out = Vector::new(along.y, -along.x, 0.0);
    let out = if out.dot(v - w) > 0.0 { -out } else { out };
    // The cut: from 0.05 to 1.05 radii back along the foot past `W`, from
    // 0.3 of a radius in front of it out past the slab.
    let corner = w - along * (1.05 * r) + out * (0.3 * r) - Vector::new(0.0, 0.0, 3.0);
    let frame = Frame::new(corner, Direction::Z, Direction::new(along, T).unwrap(), T).unwrap();
    let notch = ogeom_algo::make_box(&mut m, frame, (r, 30.0, 4.0), T)
        .unwrap()
        .shape;
    let cut = ogeom_bool::cut(&mut m, &solid, &notch, T).unwrap().shape;
    let seam = edge_between(&m, &cut, v, w).unwrap();
    let err = BlendRequest::new()
        .round([seam], r)
        .build(&mut m, &cut, T)
        .unwrap_err();
    assert!(
        err.to_string()
            .contains("does not rest on that edge over the whole crease"),
        "{err}"
    );
}

/// The round's end, past which nothing walls its crease, is proved where
/// the mouth it runs along stands square to the floor, the other mouth
/// square to the crease, and the floor a radius wide in front of both by
/// `X`. With square mouths open 0.3 of the radius, a floor ending half a
/// radius in front of either mouth fails the last, and a mouth through `W`
/// leaning to 100 degrees fails the first: none of these is closed. With
/// `X` off the circle on the seam, the mouths' feet stand at 100 degrees
/// and the second fails too.
#[test]
fn a_slit_whose_round_end_is_not_proved_is_not_closed() {
    for (beta, end) in [
        (90.0, Some((0, 0.1))),
        (90.0, Some((1, 0.1))),
        (100.0, None),
    ] {
        let (_, _, built) = round_slit(0.3, beta, end);
        let err = built.unwrap_err();
        assert!(
            err.contains("does not rest on that edge over the whole crease"),
            "beta {beta}, end {end:?}: {err}"
        );
    }
    let [v, w] = [SLIT_FLOOR[0], SLIT_FLOOR[1]].map(at);
    let x = Point::new(0.8, 0.7, 0.0);
    let mut m = Model::new();
    let solid = overhang(&mut m, [v, w, x, apex([v, w, x], 0.3 * 0.2, 90.0)], None);
    let seam = edge_between(&m, &solid, v, w).unwrap();
    let err = BlendRequest::new()
        .round([seam], 0.2)
        .build(&mut m, &solid, T)
        .unwrap_err();
    assert!(
        err.to_string()
            .contains("does not rest on that edge over the whole crease"),
        "{err}"
    );
}

/// The slit open half the radius, with a hole wider than the ball drilled
/// up through its floor: a ball rising in the hole reaches into the slit,
/// and closing the slit would seal the hole. The slit is not closed, and
/// the round past its floor is refused.
#[test]
fn a_slit_with_a_hole_through_its_floor_is_not_closed() {
    let [v, w, x] = SLIT_FLOOR.map(at);
    let r = 0.2;
    let mut m = Model::new();
    let slit = overhang(&mut m, [v, w, x, apex([v, w, x], 0.5 * r, 90.0)], None);
    // Within the floor's triangle: its inscribed circle has radius 0.34
    // about this centre.
    let frame = Frame::new(
        Point::new(0.341_7, 0.552_8, -3.0),
        Direction::Z,
        Direction::X,
        T,
    )
    .unwrap();
    let drill = ogeom_algo::make_cylinder(&mut m, frame, 0.25, 3.01, T)
        .unwrap()
        .shape;
    let holed = ogeom_bool::cut(&mut m, &slit, &drill, T).unwrap().shape;
    let seam = edge_between(&m, &holed, v, w).unwrap();
    let err = BlendRequest::new()
        .round([seam], r)
        .build(&mut m, &holed, T)
        .unwrap_err();
    assert!(
        err.to_string()
            .contains("does not rest on that edge over the whole crease"),
        "{err}"
    );
}
