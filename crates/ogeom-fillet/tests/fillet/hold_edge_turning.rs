//! Hold edge on a round whose chain turns: the front top edges of a part
//! whose plan runs along a line, round an arc and along a line, the wall
//! about the arc a cylinder on its axis. A pocket in the top beside the
//! first line comes within the band's contact; the ball rests on its rim
//! there, and round the arc and along the second line it is the band's.
//!
//! The reference is independent of the construction. Along the first line
//! it is the definition sampled: the ball's centre stands `R` behind the
//! front, at `R` under the top where its contact lies on the top, else
//! `R` from the rim, and a point is cut away where it lies farther than
//! `R` from every centre on the corner's side. Round the arc the band's
//! section turns about the arc's axis, and the volume it cuts away is
//! Pappus's: the section's area times the path of its centroid. Along the
//! second line it is the section's area times the line's length.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use ogeom_core::Tolerances;
use ogeom_fillet::{BlendRequest, Overflow};
use ogeom_geom::{
    CircleCurve, Curve, Curve3d as _, LineCurve, PlaneSurface, Surface as _, SurfaceGeometry,
};
use ogeom_math::{Direction, Frame, Point, Vector};
use ogeom_topo::{Model, Shape, ShapeType, ancestors_of, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// The round's radius.
const R: f64 = 4.0;

/// The pocket beside the first line: centre in plan and radius, sunk 8.
const POCKET: Pocket = (15.0, 7.0, 5.0);

/// Where the first line ends and the arc begins.
const JOIN: f64 = 28.0;

/// The arc's radius in plan.
const TURN: f64 = 12.0;

type Pocket = (f64, f64, f64);

fn at(x: f64, y: f64, z: f64) -> Frame {
    Frame::new(Point::new(x, y, z), Direction::Z, Direction::X, T).unwrap()
}

fn edges_where(m: &Model, s: &Shape, on: impl Fn(Point) -> bool) -> Vec<Shape> {
    explore_unique(m, s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            let (c, (a, b)) = ogeom_algo::placed_edge_curve(m, e, T).unwrap().unwrap();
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

/// Which way the chain turns: the corner convex in plan (the solid inside
/// the arc's cylinder) or concave (outside it).
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Turn {
    Convex,
    Concave,
}

impl Turn {
    /// The centre in plan of the arc of radius `turn`.
    fn centre(self, turn: f64) -> (f64, f64) {
        match self {
            Self::Convex => (JOIN, turn),
            Self::Concave => (JOIN, -turn),
        }
    }

    /// The second line's length after the arc of radius `turn`: to the back
    /// `y = 24`, or on 18 past the arc.
    fn second_len(self, turn: f64) -> f64 {
        match self {
            Self::Convex => 24.0 - turn,
            Self::Concave => 18.0,
        }
    }

    /// Whether `p`, on the top, lies on the chain: the first line, the arc
    /// or the second line.
    fn on_chain(self, p: Point, turn: f64) -> bool {
        let (cx, cy) = self.centre(turn);
        let x2 = JOIN + turn;
        let (y_lo, y_hi) = match self {
            Self::Convex => (cy, cy + self.second_len(turn)),
            Self::Concave => (cy - self.second_len(turn), cy),
        };
        let first = p.y.abs() < 1e-9 && p.x <= JOIN + 1e-9 && p.x >= -10.0;
        let arc = ((p.x - cx).hypot(p.y - cy) - turn).abs() < 1e-9 && p.x >= JOIN - 1e-9;
        let second = (p.x - x2).abs() < 1e-9 && p.y >= y_lo - 1e-9 && p.y <= y_hi + 1e-9;
        p.z.abs() < 1e-9 && (first || arc || second)
    }
}

/// The part: 15 tall under the top `z = 0`, its plan's front the line
/// `y = 0` from `x = 0` to [`JOIN`], an arc of radius `turn` turning
/// `which` way through a quarter, and a line on along `y`; `pockets` sunk
/// into its top. Its front top chain, the three edges.
fn part(m: &mut Model, which: Turn, turn: f64, pockets: &[Pocket]) -> (Shape, Vec<Shape>) {
    part_from(m, which, turn, pockets, 0.0)
}

/// [`part`], its front starting at `x = start` rather than 0: the end face
/// there leans from `x = start` on the front to `x = 0` at the back.
fn part_from(
    m: &mut Model,
    which: Turn,
    turn: f64,
    pockets: &[Pocket],
    start: f64,
) -> (Shape, Vec<Shape>) {
    let floor = -15.0;
    let x2 = JOIN + turn;
    let (ring, sign) = match which {
        Turn::Convex => (
            vec![
                (start, 0.0),
                (JOIN, 0.0),
                (x2, turn),
                (x2, 24.0),
                (0.0, 24.0),
            ],
            1.0,
        ),
        Turn::Concave => (
            vec![
                (0.0, 0.0),
                (JOIN, 0.0),
                (x2, -turn),
                (x2, -turn - 18.0),
                (x2 + 20.0, -turn - 18.0),
                (x2 + 20.0, 20.0),
                (0.0, 20.0),
            ],
            -1.0,
        ),
    };
    let p = |(u, v): (f64, f64)| Point::new(u, v, floor);
    let corners: Vec<Shape> = ring
        .iter()
        .map(|q| ogeom_algo::make_vertex(m, p(*q)).shape)
        .collect();
    let mut edges = Vec::new();
    for k in 0..ring.len() {
        let (a, b) = (ring[k], ring[(k + 1) % ring.len()]);
        let (va, vb) = (&corners[k], &corners[(k + 1) % ring.len()]);
        let edge = if k == 1 {
            // From the arc's point square to the front to the one square to
            // the second line: its frame's `y` along `-y` in plan either
            // way, so it runs from three quarters of a turn to a whole one.
            let up = if sign > 0.0 {
                Direction::Z
            } else {
                -Direction::Z
            };
            let frame = Frame::new(p(which.centre(turn)), up, Direction::X, T).unwrap();
            let circle = ogeom_math::Circle::new(frame, turn, T).unwrap();
            ogeom_algo::make_edge_between(
                m,
                CircleCurve::new(circle).into(),
                (1.5 * PI, TAU),
                va,
                vb,
                T,
            )
        } else {
            let line = Curve::Line(LineCurve::segment(p(a), p(b), T).unwrap());
            ogeom_algo::make_edge_between(m, line, (0.0, p(a).distance(p(b))), va, vb, T)
        };
        edges.push(edge.unwrap().shape);
    }
    let wire = ogeom_algo::make_wire(m, &edges, T).unwrap().shape;
    let plane = PlaneSurface::new(ogeom_math::Plane::new(at(0.0, 0.0, floor)));
    let face = ogeom_algo::make_face(m, SurfaceGeometry::Plane(plane), &[wire], T)
        .unwrap()
        .shape;
    let mut s = ogeom_algo::make_prism(m, &face, Vector::new(0.0, 0.0, -floor), T)
        .unwrap()
        .shape;
    for &(px, py, pr) in pockets {
        // Its seam faces `-x`, away from every foot on its rim.
        let frame = Frame::new(Point::new(px, py, -8.0), Direction::Z, -Direction::X, T).unwrap();
        let pocket = ogeom_algo::make_cylinder(m, frame, pr, 9.0, T)
            .unwrap()
            .shape;
        s = ogeom_bool::cut(m, &s, &pocket, T).unwrap().shape;
    }
    let chain = edges_where(m, &s, |q| which.on_chain(q, turn));
    assert_eq!(chain.len(), 3, "the front top chain");
    (s, chain)
}

/// The band's section, the region between the corner and the ball's arc:
/// its area `R^2 (1 - pi/4)`, and how far its centroid stands from either
/// face, `R (10 - 3 pi) / (12 - 3 pi)`.
fn spandrel() -> (f64, f64) {
    (
        R * R * (1.0 - PI / 4.0),
        R * (10.0 - 3.0 * PI) / (12.0 - 3.0 * PI),
    )
}

/// What the band cuts away round the arc: the section turned through a
/// quarter about the axis, its centroid `TURN` less (a convex turn) or
/// more (a concave one) its offset from the wall from the axis.
fn round_the_arc(which: Turn) -> f64 {
    let (area, offset) = spandrel();
    let reach = match which {
        Turn::Convex => TURN - offset,
        Turn::Concave => TURN + offset,
    };
    FRAC_PI_2 * area * reach
}

/// The line a pocket's rim is held beside.
#[derive(Clone, Copy, Debug)]
enum Line {
    First,
    Second,
}

impl Line {
    /// The pocket beside the line, in plan.
    fn pocket(self) -> Pocket {
        match self {
            Self::First => POCKET,
            Self::Second => (33.0, 18.0, 5.0),
        }
    }

    /// A point of the top in the line's own frame: how far along the line
    /// and how far behind its front. The first line runs from `x = 0`, the
    /// second (of the convex turn) from the arc's end at `y = TURN`.
    fn local(self, p: Point) -> (f64, f64) {
        match self {
            Self::First => (p.x, p.y),
            Self::Second => (p.y - TURN, JOIN + TURN - p.x),
        }
    }

    /// The line's length, and the pocket in its own frame.
    fn len(self) -> f64 {
        match self {
            Self::First => JOIN,
            Self::Second => Turn::Convex.second_len(TURN),
        }
    }

    fn local_pocket(self) -> Pocket {
        let (px, py, pr) = self.pocket();
        let (t, w) = self.local(Point::new(px, py, 0.0));
        (t, w, pr)
    }

    /// Where the band's contact `w = R` meets the rim, along the line.
    fn held(self) -> (f64, f64) {
        let (t, w, pr) = self.local_pocket();
        let half = (pr * pr - (R - w).powi(2)).sqrt();
        (t - half, t + half)
    }

    /// The other line's length, which the band runs along.
    fn other_len(self, which: Turn) -> f64 {
        match self {
            Self::First => which.second_len(TURN),
            Self::Second => JOIN,
        }
    }
}

/// The ball's centre along the held line at `t`, in its own frame: `R`
/// behind the front, at `R` under the top where its contact `(t, R)` lies
/// on the top, else where it stands `R` from the rim of `pocket` (the rim
/// lying in the top's plane).
fn centre(pocket: Pocket, t: f64) -> Point {
    let (px, py, pr) = pocket;
    let off = (t - px).hypot(R - py);
    if off >= pr {
        return Point::new(t, R, -R);
    }
    let h = pr - off;
    Point::new(t, R, -(R * R - h * h).max(0.0).sqrt())
}

/// Whether `p` of the corner along the held line, in its own frame, is
/// cut away: farther than `R` from its nearest centre, behind and above
/// it.
fn cut(pocket: Pocket, p: Point) -> bool {
    if p.z > 0.0 || p.y < 0.0 {
        return false;
    }
    let d = |t: f64| p.distance(centre(pocket, t));
    let (mut lo, mut hi) = (p.x - 2.0 * R, p.x + 2.0 * R);
    let mut best = p.x;
    let mut least = f64::INFINITY;
    for k in 0..=64 {
        let t = lo + (hi - lo) * f64::from(k) / 64.0;
        if d(t) < least {
            least = d(t);
            best = t;
        }
    }
    let step = (hi - lo) / 64.0;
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
    let c = centre(pocket, 0.5 * (lo + hi));
    let w = p - c;
    w.magnitude() > R && w.y <= 0.0 && w.z >= 0.0
}

/// How far behind the front the cut reaches at `(x, z)`, by bisection.
fn depth(pocket: Pocket, x: f64, z: f64) -> f64 {
    let (mut lo, mut hi) = (0.0, R);
    if !cut(pocket, Point::new(x, 1e-12, z)) {
        return 0.0;
    }
    for _ in 0..50 {
        let mid = 0.5 * (lo + hi);
        if cut(pocket, Point::new(x, mid, z)) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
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

/// The volume cut away along the held line, in its own frame: in `x`
/// over `ranges`, each Gauss-Legendre of `n` points; down the front from
/// the top to the ball's contact there, in `s` with `z = -s^2` (smooth
/// where the band meets the top tangentially), each column's depth.
fn held_line(pocket: Pocket, ranges: &[(f64, f64)], n: usize) -> f64 {
    let g = gauss(n);
    let mut sum = 0.0;
    for &(x0, x1) in ranges {
        let hx = 0.5 * (x1 - x0);
        for (gx, wx) in &g {
            let x = x0 + hx * (gx + 1.0);
            let s1 = (-centre(pocket, x).z).sqrt();
            let hs = 0.5 * s1;
            for (gs, ws) in &g {
                let s = hs * (gs + 1.0);
                sum += wx * ws * hx * hs * depth(pocket, x, -s * s) * 2.0 * s;
            }
        }
    }
    sum
}

/// The reference for the rim held beside `line` of the part turning
/// `which` way, and its bound: the held line's volume split where the
/// ball's seat changes, at 48 points a range, the bound the change from
/// 24; the band round the arc; the band along the other line, the
/// section times its length.
fn reference(which: Turn, line: Line) -> (f64, f64) {
    let held = line.held();
    let ranges = [(0.0, held.0), held, (held.1, line.len())];
    let pocket = line.local_pocket();
    let (coarse, fine) = (
        held_line(pocket, &ranges, 24),
        held_line(pocket, &ranges, 48),
    );
    let (area, _) = spandrel();
    let past = round_the_arc(which) + area * line.other_len(which);
    (fine + past, (fine - coarse).abs())
}

/// The largest angle between the normals either side of each edge of `s`
/// where a round face (fitted, a torus, or a band about a horizontal
/// axis) meets another round face, the top or a wall, sampled along the
/// edge, and how many such edges there are. The rim, where the held edge
/// is sharp, and the end faces are left out.
fn worst_join(m: &Model, s: &Shape, pocket: Pocket) -> (f64, usize) {
    let round = |g: &SurfaceGeometry| match g {
        SurfaceGeometry::BSpline(_) | SurfaceGeometry::Torus(_) => true,
        SurfaceGeometry::Cylinder(c) => c.cylinder().axis().direction.vector().z.abs() < 1e-9,
        _ => false,
    };
    let (px, py, pr) = pocket;
    let on_rim = |p: Point| p.z.abs() < 1e-6 && ((p.x - px).hypot(p.y - py) - pr).abs() < 1e-6;
    let mut worst = 0.0_f64;
    let mut joins = 0;
    for e in explore_unique(m, s, ShapeType::Edge).unwrap() {
        let faces = ancestors_of(m, s, &e, ShapeType::Face).unwrap();
        let [a, b] = &faces[..] else {
            continue;
        };
        let (sa, sb) = (surface_of(m, a), surface_of(m, b));
        if !round(&sa) && !round(&sb) {
            continue;
        }
        let (c, (lo, hi)) = ogeom_algo::placed_edge_curve(m, &e, T).unwrap().unwrap();
        let mid = c.point_at(0.5 * (lo + hi), T).unwrap();
        let on_end =
            |p: Point| p.x.abs() < 1e-6 || (p.y - 24.0).abs() < 1e-6 || (p.y + 30.0).abs() < 1e-6;
        if on_rim(mid) || on_end(mid) {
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

/// The range along `line` the result's edges on its pocket's rim cover in
/// front of the band's contact, and how far they stray from the rim.
fn rim_kept(m: &Model, s: &Shape, line: Line) -> ((f64, f64), f64) {
    let (px, py, pr) = line.pocket();
    let off = |p: Point| ((p.x - px).hypot(p.y - py) - pr).abs().max(p.z.abs());
    let held = edges_where(m, s, |p| off(p) < 1e-6);
    let (mut lo, mut hi, mut worst) = (f64::INFINITY, f64::NEG_INFINITY, 0.0_f64);
    for e in &held {
        let (c, (a, b)) = ogeom_algo::placed_edge_curve(m, e, T).unwrap().unwrap();
        for k in 0..=50 {
            let p = c.point_at(a + (b - a) * f64::from(k) / 50.0, T).unwrap();
            worst = worst.max(off(p));
            let (t, w) = line.local(p);
            if w < R + 1e-6 {
                lo = lo.min(t);
                hi = hi.max(t);
            }
        }
    }
    ((lo, hi), worst)
}

/// The part turning `which` way, its chain rounded at `R` with the rim
/// beside `line` held, checked against the reference.
fn holds_the_rim(which: Turn, line: Line) {
    let mut m = Model::new();
    let (s, chain) = part(&mut m, which, TURN, &[line.pocket()]);
    let before = volume(&m, &s);
    let built = BlendRequest::new()
        .round(chain.iter().cloned(), R)
        .build(&mut m, &s, T)
        .unwrap();
    let found = ogeom_algo::check(&m, &built.shape, T).unwrap();
    assert!(found.is_valid(), "{:?}", found.problems);
    for shell in explore_unique(&m, &built.shape, ShapeType::Shell).unwrap() {
        assert!(ogeom_algo::is_shell_closed(&m, &shell).unwrap(), "closed");
    }
    for e in &chain {
        assert!(
            !built.history.generated(e).is_empty(),
            "the round of each edge"
        );
    }
    let got = before - volume(&m, &built.shape);
    let (want, bound) = reference(which, line);
    eprintln!(
        "{which:?}, {line:?}: cut away {got:.9}, reference {want:.9}, error {:.1e}, bound {bound:.1e}",
        (got - want).abs()
    );
    assert!(
        (got - want).abs() < 1e-6 + bound,
        "cut away {got} against the reference {want} (within {bound})"
    );
    // Not the band trimmed through: the ball rests on the rim.
    let (area, _) = spandrel();
    let band = round_the_arc(which) + area * (line.len() + line.other_len(which));
    assert!((got - band).abs() > 1e-2, "{got} against the band's {band}");
    let held = line.held();
    let ((lo, hi), off) = rim_kept(&m, &built.shape, line);
    eprintln!("rim kept over {lo}..{hi} of {held:?}, off it by {off:.1e}");
    assert!(
        lo <= held.0 + 1e-6 && hi >= held.1 - 1e-6,
        "rim kept over {lo}..{hi}"
    );
    assert!(off < 1e-6, "rim off its circle by {off}");
    let (crease, joins) = worst_join(&m, &built.shape, line.pocket());
    eprintln!("{joins} joins, worst {crease:.1e} rad");
    assert!(joins >= 10, "the round's joins: {joins}");
    assert!(crease < 1e-5, "the joins crease by {crease}");
}

/// A convex turn: the ball rests on the rim beside the first line, and
/// round the corner and along the second line it is the band's.
#[test]
fn a_chain_turning_round_a_convex_corner_holds_the_rim() {
    holds_the_rim(Turn::Convex, Line::First);
}

/// The rim beside the second line, whose join to the arc is its first
/// vertex: the band runs back round the arc and along the first line.
#[test]
fn a_rim_beside_the_line_after_the_turn_is_held() {
    holds_the_rim(Turn::Convex, Line::Second);
}

/// A concave turn, the solid outside the arc's cylinder.
#[test]
fn a_chain_turning_round_a_concave_corner_holds_the_rim() {
    holds_the_rim(Turn::Concave, Line::First);
}

/// The section's area and centroid, as Pappus takes them, against the
/// region integrated directly: the square of side `R` less the quarter
/// disc about its far corner.
#[test]
fn the_spandrel_s_area_and_centroid_are_the_closed_forms() {
    let g = gauss(48);
    let (mut area, mut moment) = (0.0, 0.0);
    // Over `u` from the corner along one face, the region reaches `R -
    // sqrt(R^2 - (R - u)^2)` along the other; in `u = R (1 - cos t)` the
    // integrands are smooth.
    for (gt, wt) in &g {
        let t = 0.25 * PI * (gt + 1.0);
        let u = R * (1.0 - t.cos());
        let du = R * t.sin() * 0.25 * PI;
        let height = R - (R * R - (R - u).powi(2)).max(0.0).sqrt();
        area += wt * height * du;
        moment += wt * height * u * du;
    }
    let (want_area, want_offset) = spandrel();
    let offset = moment / area;
    eprintln!("area {area} against {want_area}, centroid {offset} against {want_offset}");
    assert!(
        (area - want_area).abs() < 1e-12,
        "{area} against {want_area}"
    );
    assert!(
        (offset - want_offset).abs() < 1e-12,
        "{offset} against {want_offset}"
    );
}

/// The same request with hold edge on and off: the same solid's volume, or
/// the same refusal.
fn as_with_hold_edge_off(m: &mut Model, s: &Shape, edge: &[Shape]) {
    let mut off = Overflow::default();
    off.hold_edge = false;
    let request = BlendRequest::new().round(edge.iter().cloned(), R);
    let on = request.build(m, s, T).map(|b| volume(m, &b.shape));
    let without = request
        .clone()
        .overflow(off)
        .build(m, s, T)
        .map(|b| volume(m, &b.shape));
    eprintln!("on {on:?}, off {without:?}");
    match (on, without) {
        (Ok(a), Ok(b)) => assert!((a - b).abs() < 1e-9, "{a} against {b}"),
        (Err(a), Err(b)) => assert_eq!(a.to_string(), b.to_string()),
        (a, b) => panic!("hold edge on gives {a:?}, off {b:?}"),
    }
}

/// With hold edge and trim through off, the turning chain beside the
/// pocket is refused naming hold edge.
#[test]
fn a_turning_chain_with_hold_edge_off_is_refused_by_name() {
    let mut m = Model::new();
    let (s, chain) = part(&mut m, Turn::Convex, TURN, &[POCKET]);
    let mut off = Overflow::default();
    off.hold_edge = false;
    off.trim_through = false;
    let err = BlendRequest::new()
        .round(chain, R)
        .overflow(off)
        .build(&mut m, &s, T)
        .unwrap_err();
    assert!(err.to_string().contains("hold edge is off"), "{err}");
}

/// A pocket within the band's reach round the arc is not held: the
/// request goes on to trim through, as with hold edge off.
#[test]
fn a_rim_beside_the_arc_goes_on_to_trim_through() {
    let mut m = Model::new();
    let (cx, cy) = Turn::Convex.centre(TURN);
    let (u, v) = (0.25 * PI).sin_cos();
    let pocket = (cx + 7.0 * u, cy - 7.0 * v, 2.5);
    let (s, chain) = part(&mut m, Turn::Convex, TURN, &[pocket]);
    as_with_hold_edge_off(&mut m, &s, &chain);
}

/// Rims beside both lines are not held: the band past either join would
/// pass the other's.
#[test]
fn rims_beside_both_lines_go_on_to_trim_through() {
    let mut m = Model::new();
    let (s, chain) = part(&mut m, Turn::Convex, TURN, &[POCKET, Line::Second.pocket()]);
    as_with_hold_edge_off(&mut m, &s, &chain);
}

/// A held stretch reaching the join is not held: the ball there is not
/// the band's, whose section the torus round the arc sweeps.
#[test]
fn a_held_stretch_reaching_the_join_goes_on_to_trim_through() {
    let mut m = Model::new();
    let (s, chain) = part(&mut m, Turn::Convex, TURN, &[(26.0, 7.0, 5.0)]);
    as_with_hold_edge_off(&mut m, &s, &chain);
}

/// A convex corner tighter than twice the radius is not held: the band's
/// section would sweep a torus that is not a ring.
#[test]
fn a_corner_tighter_than_twice_the_radius_goes_on_to_trim_through() {
    let mut m = Model::new();
    let (s, chain) = part(&mut m, Turn::Convex, 6.0, &[POCKET]);
    as_with_hold_edge_off(&mut m, &s, &chain);
}

/// A held edge on the front wall rather than the top is not held on a
/// turning chain: a hole through the part, square to the front, comes
/// within the band's contact on the front.
#[test]
fn a_rim_on_the_wall_goes_on_to_trim_through() {
    let mut m = Model::new();
    let (s, _) = part(&mut m, Turn::Convex, TURN, &[]);
    let hole = ogeom_algo::make_cylinder(
        &mut m,
        Frame::new(Point::new(15.0, -1.0, -7.0), Direction::Y, Direction::X, T).unwrap(),
        4.0,
        30.0,
        T,
    )
    .unwrap()
    .shape;
    let s = ogeom_bool::cut(&mut m, &s, &hole, T).unwrap().shape;
    let chain = edges_where(&m, &s, |q| Turn::Convex.on_chain(q, TURN));
    assert_eq!(chain.len(), 3, "the front top chain");
    as_with_hold_edge_off(&mut m, &s, &chain);
}

/// On a chain that turns, a held line's end face that leans from square is
/// not held: the request goes on to trim through.
#[test]
fn a_leaning_end_on_the_held_line_goes_on_to_trim_through() {
    let mut m = Model::new();
    let (s, chain) = part_from(&mut m, Turn::Convex, TURN, &[POCKET], -3.0);
    as_with_hold_edge_off(&mut m, &s, &chain);
}

/// On a chain that turns, a held stretch reaching the held line's end face
/// is not held: the request goes on to trim through.
#[test]
fn a_held_stretch_reaching_the_line_s_end_goes_on_to_trim_through() {
    let mut m = Model::new();
    let (s, chain) = part(&mut m, Turn::Convex, TURN, &[(2.0, 7.0, 5.0)]);
    as_with_hold_edge_off(&mut m, &s, &chain);
}
