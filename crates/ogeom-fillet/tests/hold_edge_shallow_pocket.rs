//! Hold edge beside a shallow pocket: the front top edge of a block rounded
//! at `R`, a pocket sunk into the top beside it, its floor within the box
//! the round can take up. Where the floor stands clear of the region cut
//! away, the ball rests on the pocket's rims as beside a deep pocket and
//! the pocket's walls trim the round at its corners; where that region
//! would reach the floor, the round is not held.
//!
//! The reference is the definition, independent of the construction: the
//! ball's centre stands `R` behind the front, as high as it may while it
//! stays `R` from the top's region, and a point of the solid is cut away
//! where it lies farther than `R` from every centre, on the corner's side
//! of its nearest one. The solid is the block less the pocket, its floor
//! included.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use core::f64::consts::PI;

use ogeom_core::Tolerances;
use ogeom_fillet::{BlendRequest, Overflow};
use ogeom_geom::{Curve3d as _, Surface as _, SurfaceGeometry};
use ogeom_math::{Direction, Frame, Point, Vector};
use ogeom_topo::{Model, Shape, ShapeType, ancestors_of, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// The round's radius.
const R: f64 = 4.0;

/// A pocket whose sides lean in plan: its front rim from `(10, 2)` to
/// `(20, 2.6)`, its sides back to `(21.5, 10)` and `(8.5, 10)`.
const SLANTED: [(f64, f64); 4] = [(10.0, 2.0), (20.0, 2.6), (21.5, 10.0), (8.5, 10.0)];

/// A round pocket: centre in plan and radius.
const ROUND: (f64, f64, f64) = (15.0, 7.0, 5.0);

/// The slanted pocket's depth whose floor stands clear of the cut.
const CLEAR: f64 = 1.0;

/// The slanted pocket's depth whose floor the cut would reach.
const REACHED: f64 = 0.3;

fn at(x: f64, y: f64, z: f64) -> Frame {
    Frame::new(Point::new(x, y, z), Direction::Z, Direction::X, T).unwrap()
}

fn edges_where(m: &Model, s: &Shape, on: impl Fn(Point) -> bool) -> Vec<Shape> {
    explore_unique(m, s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            // A degenerate edge (where a piece closes to a vertex) has no
            // curve.
            let Some((c, (a, b))) = ogeom_algo::placed_edge_curve(m, e, T).unwrap() else {
                return false;
            };
            (0..=10).all(|k| on(c.point_at(a + (b - a) * f64::from(k) / 10.0, T).unwrap()))
        })
        .collect()
}

fn volume(m: &Model, s: &Shape) -> f64 {
    ogeom_algo::volume_properties(m, s, ogeom_mesh::Deflection::default(), T)
        .unwrap()
        .mass
}

fn surface_of(m: &Model, face: &Shape) -> SurfaceGeometry {
    let data = m.node(face).unwrap().data().as_face().unwrap();
    m.geometry().surface(data.surface).unwrap().clone()
}

/// The faceted solid over `points` and `rings`, the rings taken as given
/// or every one reversed, whichever encloses a volume.
fn faceted(m: &mut Model, points: &[Point], rings: &[Vec<usize>]) -> Shape {
    for flip in [false, true] {
        let mut rings = rings.to_vec();
        if flip {
            rings.iter_mut().for_each(|r| r.reverse());
        }
        if let Ok((built, _)) = ogeom_algo::make_faceted_solid(m, points, &rings, &[], T) {
            return built.shape;
        }
    }
    panic!("the rings enclose no volume either way round");
}

fn prism(m: &mut Model, a: &[Point], b: &[Point]) -> Shape {
    let n = a.len();
    let mut points = a.to_vec();
    points.extend_from_slice(b);
    let mut rings = vec![(0..n).collect::<Vec<_>>(), (n..2 * n).rev().collect()];
    rings.extend((0..n).map(|i| vec![i, n + i, n + (i + 1) % n, (i + 1) % n]));
    faceted(m, &points, &rings)
}

/// A block 30 by 20 by 15 under `z = 0` less `pocket` sunk `depth` into its
/// top, its front top edge along `y = 0` asked.
fn part(m: &mut Model, pocket: Pocket, depth: f64) -> (Shape, Vec<Shape>) {
    let block = ogeom_algo::make_box(m, at(0.0, 0.0, -15.0), (30.0, 20.0, 15.0), T)
        .unwrap()
        .shape;
    let tool = match pocket {
        Pocket::Polygon(corners) => {
            let ring = |z: f64| -> Vec<Point> {
                corners.iter().map(|(x, y)| Point::new(*x, *y, z)).collect()
            };
            prism(m, &ring(-depth), &ring(1.0))
        }
        Pocket::Circle(x, y, r) => {
            ogeom_algo::make_cylinder(m, at(x, y, -depth), r, depth + 1.0, T)
                .unwrap()
                .shape
        }
    };
    let s = ogeom_bool::cut(m, &block, &tool, T).unwrap().shape;
    let edge = edges_where(m, &s, |p| p.y.abs() < 1e-9 && p.z.abs() < 1e-9);
    assert_eq!(edge.len(), 1, "the front top edge");
    (s, edge)
}

/// The distance from `(x, y)` to the segment `a b`, or to the line through
/// it where `open`.
fn to_piece(x: f64, y: f64, a: (f64, f64), b: (f64, f64), open: bool) -> f64 {
    let (dx, dy) = (b.0 - a.0, b.1 - a.1);
    let mut t = ((x - a.0) * dx + (y - a.1) * dy) / dx.mul_add(dx, dy * dy);
    if !open {
        t = t.clamp(0.0, 1.0);
    }
    (x - t.mul_add(dx, a.0)).hypot(y - t.mul_add(dy, a.1))
}

/// A pocket in plan: a convex polygon, or a circle `(x, y, radius)`.
#[derive(Clone, Copy)]
enum Pocket {
    Polygon(&'static [(f64, f64)]),
    Circle(f64, f64, f64),
}

impl Pocket {
    /// Whether `(x, y)` lies strictly inside the pocket in plan.
    fn inside(self, x: f64, y: f64) -> bool {
        match self {
            Self::Polygon(corners) => {
                let n = corners.len();
                let side = |k: usize| {
                    let (a, b) = (corners[k], corners[(k + 1) % n]);
                    (b.0 - a.0) * (y - a.1) - (b.1 - a.1) * (x - a.0)
                };
                let turn = side(0).signum();
                (0..n).all(|k| side(k) * turn > 0.0)
            }
            Self::Circle(cx, cy, r) => (x - cx).hypot(y - cy) < r,
        }
    }

    /// The distance in the top's plane from `(x, y)` to the top, nought on
    /// it: inside a convex pocket, the distance to its nearest side.
    fn distance(self, x: f64, y: f64) -> f64 {
        if !self.inside(x, y) {
            return 0.0;
        }
        match self {
            Self::Polygon(corners) => {
                let n = corners.len();
                (0..n)
                    .map(|k| to_piece(x, y, corners[k], corners[(k + 1) % n], false))
                    .fold(f64::INFINITY, f64::min)
            }
            Self::Circle(cx, cy, r) => r - (x - cx).hypot(y - cy),
        }
    }
}

/// The definition of the round over the top `z = 0` (material below) and
/// the front `y = 0` (material behind), `pocket` sunk `depth` into the top.
struct Reference {
    pocket: Pocket,
    depth: f64,
}

impl Reference {
    fn centre(&self, t: f64) -> Point {
        let h = self.pocket.distance(t, R).min(R);
        Point::new(t, R, -(R * R - h * h).sqrt())
    }

    /// Whether `p` lies in the corner farther than `R` from every centre,
    /// on the corner's side of its nearest one (solid or not).
    fn cut(&self, p: Point) -> bool {
        if p.z > 0.0 || p.y < 0.0 {
            return false;
        }
        let d = |t: f64| p.distance(self.centre(t));
        let (mut lo, mut hi) = (p.x - 2.0 * R, p.x + 2.0 * R);
        let mut best = p.x;
        let mut least = f64::INFINITY;
        for k in 0..=128 {
            let t = lo + (hi - lo) * f64::from(k) / 128.0;
            if d(t) < least {
                least = d(t);
                best = t;
            }
        }
        let step = (hi - lo) / 128.0;
        lo = best - step;
        hi = best + step;
        let g = 0.5 * (5.0_f64.sqrt() - 1.0);
        for _ in 0..60 {
            let (a, b) = (hi - g * (hi - lo), lo + g * (hi - lo));
            if d(a) < d(b) {
                hi = b;
            } else {
                lo = a;
            }
        }
        let c = self.centre(0.5 * (lo + hi));
        let w = p - c;
        w.magnitude() > R && w.y <= 0.0 && w.z >= 0.0
    }

    /// Whether `p`, under the top and behind the front, is in the solid.
    fn solid(&self, p: Point) -> bool {
        !(self.pocket.inside(p.x, p.y) && p.z > -self.depth)
    }

    /// How far behind the front the cut reaches at `(x, z)`, by bisection.
    fn reach(&self, x: f64, z: f64) -> f64 {
        if !self.cut(Point::new(x, 1e-12, z)) {
            return 0.0;
        }
        let (mut lo, mut hi) = (0.0, R);
        for _ in 0..50 {
            let mid = 0.5 * (lo + hi);
            if self.cut(Point::new(x, mid, z)) {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        0.5 * (lo + hi)
    }

    /// How far behind the front the solid runs at `(x, z)` before it first
    /// gives way to the pocket, up to `R`: under the floor, all the way.
    fn wall(&self, x: f64, z: f64) -> f64 {
        if self.solid(Point::new(x, R, z)) {
            return R;
        }
        let (mut lo, mut hi) = (0.0, R);
        for _ in 0..60 {
            let mid = 0.5 * (lo + hi);
            if self.solid(Point::new(x, mid, z)) {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        0.5 * (lo + hi)
    }

    /// The volume cut away within the solid: in `x` over `ranges`, each
    /// Gauss-Legendre of `n` points; down the front from the top to the
    /// ball's contact there, in `s` with `z = -s^2`, split where the floor
    /// stands and where the cut stops reaching past the wall. Each
    /// column's length is the cut's reach, up to the wall.
    fn volume(&self, ranges: &[(f64, f64)], n: usize) -> f64 {
        let g = gauss(n);
        let mut sum = 0.0;
        for &(x0, x1) in ranges {
            let hx = 0.5 * (x1 - x0);
            for (gx, wx) in &g {
                let x = x0 + hx * (gx + 1.0);
                let s1 = (-self.centre(x).z).sqrt();
                let past = |s: f64| self.reach(x, -s * s) > self.wall(x, -s * s);
                let mut splits = vec![0.0];
                let floor = self.depth.sqrt();
                if floor < s1 {
                    splits.push(floor);
                }
                splits.push(s1);
                let mut cuts = vec![0.0];
                for w in splits.windows(2) {
                    // Just inside each end, off the floor's step.
                    let (a, b) = (w[0] + 1e-12, w[1] - 1e-12);
                    if past(a) && !past(b) {
                        let (mut lo, mut hi) = (a, b);
                        for _ in 0..50 {
                            let mid = 0.5 * (lo + hi);
                            if past(mid) {
                                lo = mid;
                            } else {
                                hi = mid;
                            }
                        }
                        cuts.push(0.5 * (lo + hi));
                    }
                    cuts.push(w[1]);
                }
                for w in cuts.windows(2) {
                    let hs = 0.5 * (w[1] - w[0]);
                    for (gs, ws) in &g {
                        let s = w[0] + hs * (gs + 1.0);
                        let d = self.reach(x, -s * s).min(self.wall(x, -s * s));
                        sum += wx * ws * hx * hs * d * 2.0 * s;
                    }
                }
            }
        }
        sum
    }

    /// How deep below the top the cut reaches over the pocket's corner
    /// `(x, y)`, measured `1e-6` inside it along `inward`.
    fn dip_at(&self, (x, y): (f64, f64), inward: (f64, f64)) -> f64 {
        let p = |z: f64| Point::new(x + 1e-6 * inward.0, y + 1e-6 * inward.1, z);
        let (mut lo, mut hi) = (0.0, -R);
        assert!(self.cut(p(-1e-9)), "the cut reaches the corner");
        for _ in 0..60 {
            let mid = 0.5 * (lo + hi);
            if self.cut(p(mid)) {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        -0.5 * (lo + hi)
    }
}

/// Gauss-Legendre nodes and weights on [-1, 1], by Newton on the
/// polynomial's roots.
fn gauss(n: usize) -> Vec<(f64, f64)> {
    #[expect(clippy::cast_precision_loss, reason = "a few dozen nodes")]
    let nf = n as f64;
    (0..n)
        .map(|i| {
            #[expect(clippy::cast_precision_loss, reason = "a few dozen nodes")]
            let mut x = (PI * (i as f64 + 0.75) / (nf + 0.5)).cos();
            let mut d = 0.0;
            for _ in 0..100 {
                let (mut p0, mut p1) = (1.0, x);
                for k in 2..=n {
                    #[expect(clippy::cast_precision_loss, reason = "a few dozen nodes")]
                    let kf = k as f64;
                    let p2 = ((2.0 * kf - 1.0) * x * p1 - (kf - 1.0) * p0) / kf;
                    p0 = p1;
                    p1 = p2;
                }
                d = nf * (x * p1 - p0) / (x * x - 1.0);
                let step = p1 / d;
                x -= step;
                if step.abs() < 1e-16 {
                    break;
                }
            }
            (x, 2.0 / ((1.0 - x * x) * d * d))
        })
        .collect()
}

/// Where the foot of the ball whose contact is `(x, R)` jumps from the line
/// `l0` to the line `l1`, between `lo` and `hi`: `x` the contact stands as
/// far from both at, and the feet on each.
fn jump_between(
    l0: [(f64, f64); 2],
    l1: [(f64, f64); 2],
    (mut lo, mut hi): (f64, f64),
) -> (f64, (f64, f64), (f64, f64)) {
    let gap = |x: f64| to_piece(x, R, l0[0], l0[1], true) - to_piece(x, R, l1[0], l1[1], true);
    let below = gap(lo) < 0.0;
    for _ in 0..80 {
        let mid = 0.5 * (lo + hi);
        if (gap(mid) < 0.0) == below {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let x = 0.5 * (lo + hi);
    let foot = |[a, b]: [(f64, f64); 2]| {
        let (dx, dy) = (b.0 - a.0, b.1 - a.1);
        let t = ((x - a.0) * dx + (R - a.1) * dy) / dx.mul_add(dx, dy * dy);
        (t.mul_add(dx, a.0), t.mul_add(dy, a.1))
    };
    (x, foot(l0), foot(l1))
}

/// Where the line through `a` and `b` meets the contact line `y = R`.
fn onto([a, b]: [(f64, f64); 2]) -> f64 {
    a.0 + (R - a.1) * (b.0 - a.0) / (b.1 - a.1)
}

/// `ranges` from 0 to 30, split at each of `at` between.
fn split(at: &[f64]) -> Vec<(f64, f64)> {
    let mut cuts: Vec<f64> = at
        .iter()
        .copied()
        .filter(|x| *x > 0.0 && *x < 30.0)
        .collect();
    cuts.extend([0.0, 30.0]);
    cuts.sort_by(f64::total_cmp);
    cuts.dedup_by(|a, b| (*a - *b).abs() < 1e-9);
    cuts.windows(2).map(|w| (w[0], w[1])).collect()
}

/// The result's edges on the line `l` of the top `z = 0`: the farthest
/// they stray from it in the top's plane, and the x-range they cover
/// behind the front by less than `R`.
fn kept_on(m: &Model, s: &Shape, [a, b]: [(f64, f64); 2]) -> (f64, (f64, f64)) {
    let on = |p: Point| p.z.abs() < 1e-9 && to_piece(p.x, p.y, a, b, true) < 1e-6;
    let (mut worst, mut lo, mut hi) = (0.0_f64, f64::INFINITY, f64::NEG_INFINITY);
    for e in edges_where(m, s, on) {
        let (cv, (ta, tb)) = ogeom_algo::placed_edge_curve(m, &e, T).unwrap().unwrap();
        for k in 0..=50 {
            let p = cv
                .point_at(ta + (tb - ta) * f64::from(k) / 50.0, T)
                .unwrap();
            worst = worst.max(to_piece(p.x, p.y, a, b, true));
            if p.y < R + 1e-6 {
                lo = lo.min(p.x);
                hi = hi.max(p.x);
            }
        }
    }
    (worst, (lo, hi))
}

/// How many faces of `s` lie on a sphere of radius `R`: the jumping balls'
/// own surfaces.
fn spheres(m: &Model, s: &Shape) -> usize {
    explore_unique(m, s, ShapeType::Face)
        .unwrap()
        .iter()
        .filter(|f| {
            matches!(surface_of(m, f), SurfaceGeometry::Sphere(sp) if (sp.sphere().radius() - R).abs() < 1e-12)
        })
        .count()
}

/// The largest angle between the normals either side of each edge a fitted
/// face shares with another fitted face, a sphere, a cylinder along `x`
/// (the band) or the front `y = 0`, sampled along the edge, and how many
/// such edges.
fn worst_join(m: &Model, s: &Shape) -> (f64, usize) {
    let mut worst = 0.0_f64;
    let mut joins = 0;
    for e in explore_unique(m, s, ShapeType::Edge).unwrap() {
        let faces = ancestors_of(m, s, &e, ShapeType::Face).unwrap();
        let [a, b] = &faces[..] else {
            continue;
        };
        let (sa, sb) = (surface_of(m, a), surface_of(m, b));
        let other = match (&sa, &sb) {
            (SurfaceGeometry::BSpline(_), o) | (o, SurfaceGeometry::BSpline(_)) => o,
            _ => continue,
        };
        let Some((c, (lo, hi))) = ogeom_algo::placed_edge_curve(m, &e, T).unwrap() else {
            continue;
        };
        let mid = c.point_at(0.5 * (lo + hi), T).unwrap();
        let tangent_kind = match other {
            SurfaceGeometry::BSpline(_) | SurfaceGeometry::Sphere(_) => true,
            SurfaceGeometry::Cylinder(cy) => {
                cy.cylinder()
                    .axis()
                    .direction
                    .vector()
                    .cross(Vector::X)
                    .magnitude()
                    < 1e-9
            }
            SurfaceGeometry::Plane(pl) => {
                mid.y.abs() < 1e-6 && pl.plane().normal().vector().y.abs() > 1.0 - 1e-9
            }
            _ => false,
        };
        if !tangent_kind {
            continue;
        }
        joins += 1;
        for k in 1..20 {
            let p = c.point_at(lo + (hi - lo) * f64::from(k) / 20.0, T).unwrap();
            let normal = |g: &SurfaceGeometry| -> Vector {
                let foot = ogeom_geom::project::project_on_surface(g, p, 16, T).unwrap();
                let (u, v) = foot.parameters;
                g.normal_at(u, v, T).unwrap().vector()
            };
            let angle = normal(&sa).dot(normal(&sb)).abs().clamp(0.0, 1.0).acos();
            worst = worst.max(angle);
        }
    }
    (worst, joins)
}

/// The built round checked: valid and closed, the round in the history,
/// every join of a fitted piece tangent within 1e-5 rad.
fn sound(m: &Model, built: &ogeom_algo::Built, edge: &Shape) {
    let found = ogeom_algo::check(m, &built.shape, T).unwrap();
    assert!(found.is_valid(), "{:?}", found.problems);
    for shell in explore_unique(m, &built.shape, ShapeType::Shell).unwrap() {
        assert!(ogeom_algo::is_shell_closed(m, &shell).unwrap(), "closed");
    }
    assert!(!built.history.generated(edge).is_empty(), "the round");
    let (crease, joins) = worst_join(m, &built.shape);
    eprintln!("worst join {crease:.1e} rad over {joins} edges");
    assert!(joins >= 2, "the fitted pieces' joins");
    assert!(crease < 1e-5, "the fitted pieces' joins crease by {crease}");
}

/// The cut away against `reference` split at `ranges`, within the
/// reference's own bound (the change from 24 to 48 points per range) plus
/// 1e-6.
fn cuts_away(got: f64, reference: &Reference, ranges: &[(f64, f64)]) {
    let (coarse, fine) = (reference.volume(ranges, 24), reference.volume(ranges, 48));
    let bound = (fine - coarse).abs();
    eprintln!(
        "cut away {got:.9}, reference {fine:.9}, error {:.1e}, bound {bound:.1e}",
        (got - fine).abs()
    );
    assert!(
        (got - fine).abs() < 1e-6 + bound,
        "cut away {got} against the reference {fine} (within {bound})"
    );
}

/// Trim through off, so only hold edge builds.
fn held_only() -> Overflow {
    let mut held = Overflow::default();
    held.trim_through = false;
    held
}

/// The slanted pocket sunk [`CLEAR`]: its floor stands within the box the
/// round can take up, below the cut. The ball rests on the left rim from
/// `x = 9.625`; where its contact stands as far from the front rim, its
/// foot jumps there, and on to the right rim the same way, which it rests
/// on until the contact leaves the pocket. At each jump the round is the
/// ball's sphere between its arcs to the two feet, and the pocket's walls
/// trim it there; each rim is kept under every foot.
fn a_ball_on_a_shallow_pocket_s_corners_case(heavy: bool) {
    let mut m = Model::new();
    let pocket = Pocket::Polygon(&SLANTED);
    let (s, edge) = part(&mut m, pocket, CLEAR);
    let before = volume(&m, &s);
    let built = BlendRequest::new()
        .round(edge.iter().cloned(), R)
        .overflow(held_only())
        .build(&mut m, &s, T)
        .unwrap();
    sound(&m, &built, &edge[0]);
    assert_eq!(spheres(&m, &built.shape), 2, "the jumping balls' faces");
    let [p0, p1, p2, p3] = SLANTED;
    let (left, front, right) = ([p3, p0], [p0, p1], [p1, p2]);
    let (on, off) = (onto(left), onto(right));
    let (x0, f0, f1) = jump_between(left, front, (on, 15.0));
    let (x1, g0, g1) = jump_between(front, right, (15.0, off));
    let (worst, (lo, hi)) = kept_on(&m, &built.shape, left);
    assert!(worst < 1e-9, "off the left rim by {worst}");
    assert!(lo <= on + 1e-6 && (hi - f0.0).abs() < 1e-6, "{lo}..{hi}");
    let (worst, (lo, hi)) = kept_on(&m, &built.shape, front);
    assert!(worst < 1e-9, "off the front rim by {worst}");
    assert!(
        (lo - f1.0).abs() < 1e-6 && (hi - g0.0).abs() < 1e-6,
        "{lo}..{hi}"
    );
    let (worst, (lo, hi)) = kept_on(&m, &built.shape, right);
    assert!(worst < 1e-9, "off the right rim by {worst}");
    assert!((lo - g1.0).abs() < 1e-6 && hi >= off - 1e-6, "{lo}..{hi}");
    if !heavy {
        return;
    }
    let reference = Reference {
        pocket,
        depth: CLEAR,
    };
    // The floor stands below the cut at both corners.
    let dips = [
        reference.dip_at(p0, (1.0, 1.0)),
        reference.dip_at(p1, (-1.0, 1.0)),
    ];
    eprintln!("the cut dips {dips:?} at the corners, the floor {CLEAR} down");
    assert!(dips.iter().all(|d| *d < CLEAR - 0.1), "{dips:?}");
    let got = before - volume(&m, &built.shape);
    cuts_away(
        got,
        &reference,
        &split(&[on, x0, x1, off, p0.0, p1.0, f0.0, f1.0, g0.0, g1.0]),
    );
}

#[test]
fn hold_edge_rests_the_ball_on_a_shallow_pocket_s_corners() {
    a_ball_on_a_shallow_pocket_s_corners_case(false);
}

/// The shallow pocket's corners' volume against the reference.
#[test]
#[ignore = "heavy"]
fn a_ball_on_a_shallow_pocket_s_corners_cuts_away_the_reference() {
    a_ball_on_a_shallow_pocket_s_corners_case(true);
}

/// A round pocket sunk 0.3: the ball rests on its rim from `x = 11` to
/// `19`, its foot never jumping, and the floor stands clear of the cut.
fn a_shallow_round_pocket_s_rim_case(heavy: bool) {
    let mut m = Model::new();
    let (cx, cy, r) = ROUND;
    let pocket = Pocket::Circle(cx, cy, r);
    let depth = 0.3;
    let (s, edge) = part(&mut m, pocket, depth);
    let before = volume(&m, &s);
    let built = BlendRequest::new()
        .round(edge.iter().cloned(), R)
        .overflow(held_only())
        .build(&mut m, &s, T)
        .unwrap();
    sound(&m, &built, &edge[0]);
    if !heavy {
        return;
    }
    let got = before - volume(&m, &built.shape);
    cuts_away(
        got,
        &Reference { pocket, depth },
        &[(0.0, 11.0), (11.0, 19.0), (19.0, 30.0)],
    );
}

#[test]
fn hold_edge_keeps_a_shallow_round_pocket_s_rim() {
    a_shallow_round_pocket_s_rim_case(false);
}

/// The shallow round pocket's volume against the reference.
#[test]
#[ignore = "heavy"]
fn a_shallow_round_pocket_s_rim_cuts_away_the_reference() {
    a_shallow_round_pocket_s_rim_case(true);
}

/// The slanted pocket sunk [`REACHED`]: the cut over its front corner
/// reaches deeper than the floor (the reference says so), so the floor
/// would be a seat of the ball. Not held: with trim through on the
/// request gives what it gives with hold edge off, and with trim through
/// off it is refused by name.
#[test]
fn a_floor_the_cut_would_reach_is_not_held() {
    let reference = Reference {
        pocket: Pocket::Polygon(&SLANTED),
        depth: REACHED,
    };
    let dip = reference.dip_at(SLANTED[0], (1.0, 1.0));
    eprintln!("the cut dips {dip} at the corner, the floor {REACHED} down");
    assert!(dip > REACHED + 0.05, "{dip}");
    let mut m = Model::new();
    let (s, edge) = part(&mut m, Pocket::Polygon(&SLANTED), REACHED);
    let request = BlendRequest::new().round(edge.iter().cloned(), R);
    let mut off = Overflow::default();
    off.hold_edge = false;
    let on = request.build(&mut m, &s, T).unwrap().shape;
    let without = request
        .clone()
        .overflow(off)
        .build(&mut m, &s, T)
        .unwrap()
        .shape;
    let (on, without) = (volume(&m, &on), volume(&m, &without));
    assert!((on - without).abs() < 1e-9, "{on} against {without}");
    let err = request
        .overflow(held_only())
        .build(&mut m, &s, T)
        .unwrap_err();
    assert!(
        err.to_string()
            .contains("reaches a face it is not seated on"),
        "{err}"
    );
}

/// The shallow pocket with hold edge and trim through off is refused
/// naming hold edge.
#[test]
fn a_shallow_pocket_with_hold_edge_off_is_refused_by_name() {
    let mut m = Model::new();
    let (s, edge) = part(&mut m, Pocket::Polygon(&SLANTED), CLEAR);
    let mut off = Overflow::default();
    off.hold_edge = false;
    off.trim_through = false;
    let err = BlendRequest::new()
        .round(edge, R)
        .overflow(off)
        .build(&mut m, &s, T)
        .unwrap_err();
    assert!(err.to_string().contains("hold edge is off"), "{err}");
}
