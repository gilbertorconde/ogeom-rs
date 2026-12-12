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

/// Two boxes fused at a slant: a slit 7 degrees wide under an overhang,
/// its floor `F2` a triangle on the seam from `V` to `W`. `F2`'s far edge
/// leaves the seam at `V` up to `Q`. The face `G` past it already meets the
/// seam's other face `F1` along an edge out of `V` to `G_FAR`, and the end
/// face at `W` holds `W`, `Q` and `F4_OTHER`.
fn slit(m: &mut Model) -> Shape {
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
        ogeom_algo::make_box(m, frame, size, T).unwrap().shape
    });
    ogeom_bool::fuse(m, &a, &b, T).unwrap().shape
}

const V: [f64; 3] = [
    -1.949_648_016_386_762,
    -0.533_289_695_760_736_7,
    1.179_260_349_742_421_7,
];
const W: [f64; 3] = [
    -2.474_572_072_873_933_3,
    -1.367_736_693_684_917,
    1.989_092_325_189_346_9,
];
const Q: [f64; 3] = [
    -1.949_648_016_386_762,
    -1.406_217_978_187_863_4,
    1.945_238_043_448_839,
];
const G_FAR: [f64; 3] = [
    -1.960_969_604_871_621_2,
    0.923_551_176_570_495_1,
    -0.234_605_748_987_341_54,
];
/// The far edge of `F1` on the corner's side, convex: `F1` is 0.2 wide
/// between the crease and it, narrower than the setback (0.35).
const F1_FAR: [[f64; 3]; 2] = [
    [
        -1.652_418_905_628_996_6,
        0.913_513_767_028_110_8,
        -0.224_864_429_025_378_5,
    ],
    [
        -1.856_227_667_982_182_3,
        -2.312_802_430_100_584_5,
        2.906_279_940_643_198,
    ],
];
const F4_OTHER: [f64; 3] = [
    -4.463_142_176_093_883,
    -1.367_736_693_684_917_3,
    1.989_092_325_189_347,
];
/// Eight-point Gauss-Legendre on `[-1, 1]`: its positive nodes, each with
/// its weight, the negative ones mirrored.
const GAUSS_8: [(f64, f64); 4] = [
    (0.183_434_642_495_649_8, 0.362_683_783_378_362),
    (0.525_532_409_916_329, 0.313_706_645_877_887_3),
    (0.796_666_477_413_626_7, 0.222_381_034_453_374_5),
    (0.960_289_856_497_536_3, 0.101_228_536_290_376_3),
];
const SLIT_RADIUS: f64 = 0.388_942_021_935_939_7;

fn at(p: [f64; 3]) -> Point {
    Point::new(p[0], p[1], p[2])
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

/// The seam at the slit's floor. No ball enters the slit. Past its mouth,
/// `F1` is narrower beside the crease `L` where `F1`'s plane meets `G`'s
/// (0.21) than the ball's setback (0.35), so the ball touching `G` does not
/// reach `F1`: it rests on `F1`'s far edge `l`, a convex straight edge
/// running 2.9 degrees off `L`.
///
/// The fill is the slit closed up to `G`'s plane, the tetrahedron on `V`,
/// `W`, `Q` and where `L` meets the end face's plane, and the corner of the
/// wedge between `F1`'s and `G`'s planes along `L` that the balls leave,
/// from the plane square to `L` through `V` to the end face's plane.
///
/// The ball's centre in the slice square to `L` at `t` along it, in closed
/// form: it stands a radius over `G`'s plane, `c = o + d u` with
/// `o = V + t L + r n_G` and `u` the unit direction square to `L` in that
/// offset plane, and a radius from `l` through `e0` along `e`. With `g` and
/// `h` the parts of `o - e0` and `u` square to `e`, `|g + d h| = r` gives
/// `d = (-g.h -+ sqrt((g.h)^2 - |h|^2 (|g|^2 - r^2))) / |h|^2`, the root
/// over `F1`'s plane (the other stands inside the solid). The ball touches
/// `G` at its foot `c - r n_G` and `l` at `c`'s foot on `l`. In the slice
/// the corner runs from `L` out to the chords from `c` to those two
/// contacts (past them other balls cover the air) and to the swept balls,
/// the points within `r` of some `c(s)`. Its area is integrated in angle
/// across the wedge, split at the contacts, and its volume along `L`.
#[test]
fn a_slit_floor_rounds_the_corner_past_it() {
    let mut m = Model::new();
    let solid = slit(&mut m);
    let (v, w, q) = (at(V), at(W), at(Q));
    let r = SLIT_RADIUS;
    let unit = |x: Vector| x / x.magnitude();
    // Outward normals: the slit stands on `F1`'s air side and under `G`;
    // the solid stands inside the end face.
    let n1 = {
        let n = unit((w - v).cross(at(G_FAR) - v));
        if n.dot(q - v) > 0.0 { n } else { -n }
    };
    let ng = {
        let n = unit((q - v).cross(at(G_FAR) - v));
        if n.dot(w - v) < 0.0 { n } else { -n }
    };
    let n4 = {
        let n = unit((q - w).cross(at(F4_OTHER) - w));
        if n.dot(v - w) < 0.0 { n } else { -n }
    };
    let d4 = n4.dot(w - Point::ORIGIN);
    // The crease from `V` toward `W`, and where it meets the end face.
    let along = {
        let l = unit(n1.cross(ng));
        if l.dot(w - v) > 0.0 { l } else { -l }
    };
    let end = (d4 - n4.dot(v - Point::ORIGIN)) / n4.dot(along);
    let tetra = ((w - v).cross(q - v).dot(along * end) / 6.0).abs();
    // Across the corner, square to the crease: into `F1` on `G`'s air
    // side, and up `G` on `F1`'s.
    let into1 = {
        let d = unit(n1.cross(along));
        if d.dot(ng) < 0.0 { -d } else { d }
    };
    let into_g = {
        let d = unit(ng.cross(along));
        if d.dot(n1) < 0.0 { -d } else { d }
    };
    let wedge = into1.dot(into_g).clamp(-1.0, 1.0).acos();
    let (e0, e1) = (at(F1_FAR[0]), at(F1_FAR[1]));
    let e_dir = unit(e1 - e0);
    // The centre in the slice `t` along the crease: a radius over `G` and a
    // radius from the far edge's line, the one nearer the crease.
    let centre = |t: f64| -> Point {
        // Points `o + d u` run along the slice's line a radius over `G`.
        let o = v + along * t + ng * r;
        let u = into1 - ng * ng.dot(into1);
        let u = unit(u - along * along.dot(u));
        let g = (o - e0) - e_dir * (o - e0).dot(e_dir);
        let h = u - e_dir * u.dot(e_dir);
        let (a, b, c) = (h.dot(h), g.dot(h), g.dot(g) - r * r);
        let root = (b * b - a * c).sqrt();
        let near = o + u * ((-b - root) / a);
        // The other root stands under `F1`'s plane, inside the solid.
        if n1.dot(near - v) > 0.0 {
            near
        } else {
            o + u * ((-b + root) / a)
        }
    };
    // The distance from `p` to the centres' path near slice `t`.
    let to_path = |p: Point, t: f64| -> f64 {
        let (mut lo, mut hi) = (t - 2.0 * r, t + 2.0 * r);
        let k = 0.5 * (5f64.sqrt() - 1.0);
        for _ in 0..40 {
            let (a, b) = (hi - k * (hi - lo), lo + k * (hi - lo));
            if centre(a).distance(p) < centre(b).distance(p) {
                hi = b;
            } else {
                lo = a;
            }
        }
        centre(0.5 * (lo + hi)).distance(p)
    };
    let slice_area = |t: f64, subs: u32| -> f64 {
        let base = v + along * t;
        // The fill ends at the ball's contacts: past the chord from the
        // centre to its foot on `G`, or to its touch on the far edge, other
        // balls cover the air.
        let c = centre(t);
        let foot = c - ng * r;
        let touch = e0 + e_dir * (c - e0).dot(e_dir);
        let inside = |p: Point| {
            [(touch, c), (c, foot)].iter().all(|&(a, b)| {
                let side = along.cross(b - a);
                side.dot(p - a) * side.dot(base - a) >= 0.0
            })
        };
        // Angles from `into1` toward `into_g`, square to the crease. The ray
        // ends on a chord, the ball, then the other chord, so the angles are
        // split at the contacts and each piece integrated by Gauss-Legendre
        // over `subs` panels.
        let side = unit(into_g - into1 * into1.dot(into_g));
        let angle = |x: Point| (x - base).dot(side).atan2((x - base).dot(into1));
        let mut cuts = [
            0.0,
            angle(touch).clamp(0.0, wedge),
            angle(foot).clamp(0.0, wedge),
            wedge,
        ];
        cuts.sort_by(f64::total_cmp);
        let ray = |th: f64| {
            let dir = into1 * th.cos() + side * th.sin();
            let reach = |rho: f64| {
                let p = base + dir * rho;
                n4.dot(p - Point::ORIGIN) <= d4 && inside(p) && to_path(p, t) >= r
            };
            let (mut lo, mut hi) = (0.0, 3.0 * r);
            for _ in 0..40 {
                let mid = 0.5 * (lo + hi);
                if reach(mid) { lo = mid } else { hi = mid }
            }
            0.5 * lo * lo
        };
        let mut sum = 0.0;
        for pair in cuts.windows(2) {
            for j in 0..subs {
                let (half, part) = (f64::from(j) / f64::from(subs), 1.0 / f64::from(subs));
                let (a, b) = (
                    pair[0] + half * (pair[1] - pair[0]),
                    pair[0] + (half + part) * (pair[1] - pair[0]),
                );
                let (mid, h) = (0.5 * (a + b), 0.5 * (b - a));
                sum += GAUSS_8
                    .iter()
                    .map(|(x, w)| w * (ray(mid - h * x) + ray(mid + h * x)))
                    .sum::<f64>()
                    * h;
            }
        }
        sum
    };
    // The end face's plane stands nearly square to the crease: slices meet
    // it only within `spread` of where the crease does, so that stretch is
    // integrated on its own, each piece by Simpson's rule.
    let spread = 2.0 * r * (n4 - along * n4.dot(along)).magnitude() / n4.dot(along);
    let simpson = |a: f64, b: f64, n: u32, subs: u32| -> f64 {
        let h = (b - a) / f64::from(n);
        let sum: f64 = (0..=n)
            .map(|k| {
                let weight = if k == 0 || k == n {
                    1.0
                } else if k % 2 == 1 {
                    4.0
                } else {
                    2.0
                };
                weight * slice_area(a + h * f64::from(k), subs)
            })
            .sum();
        sum * h / 3.0
    };
    // The ball's edge meets the chords a little off the cuts, so the angular
    // rule converges as its panels' square: two panel counts extrapolated.
    let corner_at = |subs: u32| {
        simpson(0.0, end - spread, 8, subs) + simpson(end - spread, end + spread, 16, subs)
    };
    let (coarse, fine) = (corner_at(2), corner_at(4));
    let corner = fine + (fine - coarse) / 3.0;
    let expected = tetra + corner;

    let seam = edge_between(&m, &solid, w, v).unwrap();
    let before = volume(&m, &solid);
    let built = BlendRequest::new()
        .round([seam], r)
        .build(&mut m, &solid, T)
        .unwrap();
    assert!(ogeom_algo::check(&m, &built.shape, T).unwrap().is_valid());
    let added = volume(&m, &built.shape) - before;
    assert!(
        (added - expected).abs() < 1e-5,
        "added {added}, expected {expected} (slit {tetra}, corner {corner})"
    );
    // The floor is gone, and the edge past `V` stays sharp.
    assert!(edge_between(&m, &built.shape, at(G_FAR), v).is_some());
    assert!(edge_between(&m, &built.shape, w, q).is_none());
}
