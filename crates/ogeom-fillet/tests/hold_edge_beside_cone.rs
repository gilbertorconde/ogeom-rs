//! Hold edge beside a cone: the front below the round's edge is a cone the
//! edge is a ruling of, the solid inside it, and the top a plane with a
//! pocket the band's contact would run into. The band's centres lie on the
//! conic where the two offsets meet. The reference is the definition: each
//! ball touches the cone and rests on the nearest point of the top's
//! region, found here by walking down the offset cone's section by the plane
//! square to the edge, and the volume cut away follows by the divergence
//! theorem about the cone's apex.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_core::Tolerances;
use ogeom_fillet::{BlendRequest, Overflow};
use ogeom_geom::{Curve3d as _, Surface as _, SurfaceGeometry};
use ogeom_math::{Direction, Frame, Point, Vector};
use ogeom_topo::{Model, Shape, ShapeType, ancestors_of, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// The round's radius.
const R: f64 = 4.0;

/// The direction `(y, z)` the cone's axis leans toward from the edge, over
/// its length: the axis leans from `x` by the half angle toward it.
const LEAN: (f64, f64) = (0.8, -0.6);

/// The cone's slope, the tangent of its half angle.
const SLOPE: f64 = 0.25;

/// The cone's apex, on the edge's line before the part.
const APEX: Point = Point::new(-40.0, 0.0, 0.0);

/// The part's length along the edge.
const LEN: f64 = 30.0;

/// The top's back, `y = 14`.
const BACK: f64 = 14.0;

/// The round pocket in the top: centre `(x, y)` and radius, sunk 8.
const POCKET: (f64, f64, f64) = (15.0, 6.5, 5.0);

fn at(x: f64, y: f64, z: f64) -> Frame {
    Frame::new(Point::new(x, y, z), Direction::Z, Direction::X, T).unwrap()
}

fn edges_where(m: &Model, s: &Shape, on: impl Fn(Point) -> bool) -> Vec<Shape> {
    explore_unique(m, s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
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

/// The front top edge `y = z = 0`, the one edge asked.
fn front_edge(m: &Model, s: &Shape) -> Vec<Shape> {
    let edge = edges_where(m, s, |p| p.y.abs() < 1e-9 && p.z.abs() < 1e-9);
    assert_eq!(edge.len(), 1, "the front top edge");
    edge
}

/// A block `LEN` long under `z = 0` from `y = -5` to [`BACK`], down to
/// `z = -12`, its end faces leaning to `x = k z` and `x = LEN + k z`.
fn block(m: &mut Model, k: f64) -> Shape {
    if k == 0.0 {
        return ogeom_algo::make_box(m, at(0.0, -5.0, -12.0), (LEN, BACK + 5.0, 12.0), T)
            .unwrap()
            .shape;
    }
    let corners = [(0.0, -12.0), (LEN, -12.0), (LEN, 0.0), (0.0, 0.0)]
        .map(|(x, z): (f64, f64)| Point::new(x + k * z, -5.0, z));
    let vs: Vec<Shape> = corners
        .iter()
        .map(|p| ogeom_algo::make_vertex(m, *p).shape)
        .collect();
    let es: Vec<Shape> = (0..4)
        .map(|i| {
            let (a, b) = (corners[i], corners[(i + 1) % 4]);
            let line = ogeom_geom::Curve::Line(ogeom_geom::LineCurve::segment(a, b, T).unwrap());
            ogeom_algo::make_edge_between(
                m,
                line,
                (0.0, a.distance(b)),
                &vs[i],
                &vs[(i + 1) % 4],
                T,
            )
            .unwrap()
            .shape
        })
        .collect();
    let wire = ogeom_algo::make_wire(m, &es, T).unwrap().shape;
    let frame = Frame::new(Point::new(0.0, -5.0, 0.0), Direction::Y, Direction::X, T).unwrap();
    let plane = ogeom_geom::PlaneSurface::new(ogeom_math::Plane::new(frame));
    let face = ogeom_algo::make_face(m, SurfaceGeometry::Plane(plane), &[wire], T)
        .unwrap()
        .shape;
    ogeom_algo::make_prism(m, &face, Vector::new(0.0, BACK + 5.0, 0.0), T)
        .unwrap()
        .shape
}

/// The cone through [`APEX`] whose ruling along `x` is the edge, its axis
/// leaning toward `(0, lean.0, lean.1)`, from 36 to 75 along its axis.
fn cone(m: &mut Model, lean: (f64, f64)) -> Shape {
    let beta = SLOPE.atan();
    let axis = Vector::X * beta.cos() + Vector::new(0.0, lean.0, lean.1) * beta.sin();
    let (s0, s1) = (36.0, 75.0);
    let frame = Frame::new(
        APEX + axis * s0,
        Direction::new(axis, T).unwrap(),
        Direction::new(axis.cross(Vector::Y), T).unwrap(),
        T,
    )
    .unwrap();
    ogeom_algo::make_cone(m, frame, s0 * SLOPE, s1 * SLOPE, s1 - s0, T)
        .unwrap()
        .shape
}

/// The block with end faces leaning `k` within the cone, its front the
/// cone bulging out below the edge, less `pocket` sunk into its top.
fn part(m: &mut Model, k: f64, pocket: Option<fn(&mut Model) -> Shape>) -> Shape {
    let block = block(m, k);
    let cone = cone(m, LEAN);
    let s = ogeom_bool::common(m, &block, &cone, T).unwrap().shape;
    let Some(pocket) = pocket else {
        return s;
    };
    let cutter = pocket(m);
    ogeom_bool::cut(m, &s, &cutter, T).unwrap().shape
}

/// The prism over the polygon `plan` from `z = -8` to `z = 1`.
fn prism(m: &mut Model, plan: &[(f64, f64)]) -> Shape {
    let corners: Vec<Point> = plan.iter().map(|(x, y)| Point::new(*x, *y, -8.0)).collect();
    let vs: Vec<Shape> = corners
        .iter()
        .map(|p| ogeom_algo::make_vertex(m, *p).shape)
        .collect();
    let n = corners.len();
    let es: Vec<Shape> = (0..n)
        .map(|i| {
            let (a, b) = (corners[i], corners[(i + 1) % n]);
            let line = ogeom_geom::Curve::Line(ogeom_geom::LineCurve::segment(a, b, T).unwrap());
            ogeom_algo::make_edge_between(
                m,
                line,
                (0.0, a.distance(b)),
                &vs[i],
                &vs[(i + 1) % n],
                T,
            )
            .unwrap()
            .shape
        })
        .collect();
    let wire = ogeom_algo::make_wire(m, &es, T).unwrap().shape;
    let plane = ogeom_geom::PlaneSurface::new(ogeom_math::Plane::new(at(0.0, 0.0, -8.0)));
    let face = ogeom_algo::make_face(m, SurfaceGeometry::Plane(plane), &[wire], T)
        .unwrap()
        .shape;
    ogeom_algo::make_prism(m, &face, Vector::new(0.0, 0.0, 9.0), T)
        .unwrap()
        .shape
}

/// The round pocket [`POCKET`], sunk 8.
fn round_pocket(m: &mut Model) -> Shape {
    let (px, py, pr) = POCKET;
    ogeom_algo::make_cylinder(m, at(px, py, -8.0), pr, 9.0, T)
        .unwrap()
        .shape
}

/// The cone's unit axis, the unit radial direction of the edge's ruling and
/// the one a quarter turn on from it, and the half angle.
fn frame() -> (Vector, Vector, Vector, f64) {
    let beta = SLOPE.atan();
    let d = Vector::X * beta.cos() + Vector::new(0.0, LEAN.0, LEAN.1) * beta.sin();
    let e0 = (Vector::X - d * beta.cos()) / beta.sin();
    (d, e0, d.cross(e0), beta)
}

/// The cone's ruling direction at angle `phi` from the edge's.
fn ruling(phi: f64) -> Vector {
    let (d, u1, u2, beta) = frame();
    d * beta.cos() + (u1 * phi.cos() + u2 * phi.sin()) * beta.sin()
}

/// The point at angle `phi` in the plane `x` of the cone about `apex`.
fn on_cone(apex: Point, phi: f64, x: f64) -> Point {
    let g = ruling(phi);
    apex + g * ((x - apex.x) / g.x)
}

/// The cone's outward normal at the angle of `p` about its axis.
fn cone_normal(p: Point) -> Vector {
    let (d, _, _, beta) = frame();
    let q = p - APEX;
    let radial = q - d * q.dot(d);
    radial / radial.magnitude() * beta.cos() - d * beta.sin()
}

/// Which seat a ball's foot keeps: the top, or the pocket's rim.
#[derive(Clone, Copy, PartialEq, Debug)]
enum On {
    Top,
    Rim,
}

/// The ball whose centre stands in the plane `x` on the cone's offset,
/// the radius from its seat `on`: found from under the edge, the offset's
/// ruling parallel to it, walking down that plane's section of the offset
/// to the first point the radius from the seat. Its centre, contact on the
/// cone and foot.
fn ball(x: f64, on: On, pocket: Option<(f64, f64, f64)>) -> (Point, Point, Point) {
    let (d, _, _, beta) = frame();
    let apex = APEX + d * (R / beta.sin());
    let foot = |c: Point| match on {
        On::Top => Point::new(c.x, c.y, 0.0),
        On::Rim => {
            let (px, py, pr) = pocket.unwrap();
            let q = Vector::new(c.x - px, c.y - py, 0.0);
            Point::new(px, py, 0.0) + q * (pr / q.magnitude())
        }
    };
    let gap = |phi: f64| {
        let c = on_cone(apex, phi, x);
        c.distance(foot(c)) - R
    };
    // Down is the way the centre falls.
    let sign = if on_cone(apex, 0.01, x).z < on_cone(apex, -0.01, x).z {
        1.0
    } else {
        -1.0
    };
    let step = 1e-3;
    let mut lo = 0.0;
    let mut k = 1.0;
    let hi = loop {
        let t = sign * step * k;
        if gap(t) >= 0.0 {
            break t;
        }
        lo = t;
        k += 1.0;
        assert!(k < 4000.0, "no ball at {x}");
    };
    let (mut a, mut b) = (lo, hi);
    for _ in 0..200 {
        let m = 0.5 * (a + b);
        if gap(m) < 0.0 {
            a = m;
        } else {
            b = m;
        }
    }
    let c = on_cone(apex, 0.5 * (a + b), x);
    (c, c + cone_normal(c) * R, foot(c))
}

/// The point a fraction `u` along the arc of the ball at `x` on `on`, from
/// its contact on the cone to its foot, and the arc's centre.
fn arc(x: f64, u: f64, on: On, pocket: Option<(f64, f64, f64)>) -> (Point, Point) {
    let (c, b, f) = ball(x, on, pocket);
    let (eb, ef) = ((b - c) / R, (f - c) / R);
    let sweep = eb.dot(ef).clamp(-1.0, 1.0).acos();
    let w = ef - eb * eb.dot(ef);
    let w = w / w.magnitude();
    let t = sweep * u;
    (c + (eb * t.cos() + w * t.sin()) * R, c)
}

/// A central difference of `f` at `t`, fourth order.
fn diff(f: impl Fn(f64) -> Vector, t: f64, h: f64) -> Vector {
    (f(t - 2.0 * h) - f(t - h) * 8.0 + f(t + h) * 8.0 - f(t + 2.0 * h)) / (12.0 * h)
}

/// The station whose ball's arc at `u` meets the plane `x = at`, near `x`.
fn station(at: f64, u: f64, on: On, pocket: Option<(f64, f64, f64)>) -> f64 {
    let g = |x: f64| arc(x, u, on, pocket).0.x - at;
    let mut x = at;
    for _ in 0..60 {
        let dx = (g(x + 1e-6) - g(x - 1e-6)) / 2e-6;
        let step = g(x) / dx;
        x -= step;
        if step.abs() < 1e-14 {
            break;
        }
    }
    x
}

/// Where the band's contact on the top crosses the pocket's rim: the two
/// stations about the pocket's middle.
fn changes() -> (f64, f64) {
    let (px, py, pr) = POCKET;
    let inside = |x: f64| {
        let (_, _, f) = ball(x, On::Top, Some(POCKET));
        (f.x - px).hypot(f.y - py) < pr
    };
    let cross = |mut a: f64, mut b: f64| {
        for _ in 0..100 {
            let m = 0.5 * (a + b);
            if inside(m) == inside(b) {
                b = m;
            } else {
                a = m;
            }
        }
        0.5 * (a + b)
    };
    (cross(px - pr, px), cross(px + pr, px))
}

/// The area the cut takes from the end plane `x = at`, by Green's theorem
/// round its outline: the top from the edge (nought), the ball's arc cut by
/// the plane, and the cone back to the edge.
fn end_area(at: f64, g: &[(f64, f64)]) -> f64 {
    let p = |u: f64| arc(station(at, u, On::Top, None), u, On::Top, None).0;
    let h = 1e-4;
    let green = |q: Point, dq: Vector| 0.5 * (q.y * dq.z - q.z * dq.y);
    // From the arc's foot on the top back to its contact on the cone.
    let trace = integral(g, 1.0, 0.0, |u| {
        green(p(u), diff(|t| p(t) - Point::ORIGIN, u, h))
    });
    // The cone from the arc's contact on it back to the edge.
    let (_, u1, u2, _) = frame();
    let qb = p(0.0) - APEX;
    let phi_b = qb.dot(u2).atan2(qb.dot(u1));
    let cone = |phi: f64| on_cone(APEX, phi, at);
    let back = integral(g, phi_b, 0.0, |phi| {
        green(cone(phi), diff(|t| cone(t) - Point::ORIGIN, phi, h))
    });
    (trace + back).abs()
}

/// The volume cut away, by the divergence theorem about the cone's apex:
/// the top and the cone pass through it, so only the end planes and the
/// round count. Gauss-Legendre on `n` points, the stations split where
/// the seat changes.
fn reference(n: usize, pocket: Option<(f64, f64, f64)>) -> f64 {
    let g = gauss(n);
    let ends = (-(0.0 - APEX.x) * end_area(0.0, &g) + (LEN - APEX.x) * end_area(LEN, &g)) / 3.0;
    let breaks = match pocket {
        Some(_) => {
            let (a, b) = changes();
            vec![(a, On::Top), (b, On::Rim)]
        }
        None => Vec::new(),
    };
    let h = 1e-3;
    let round = integral(&g, 0.0, 1.0, |u| {
        let (x0, x1) = (
            station(0.0, u, On::Top, pocket),
            station(LEN, u, On::Top, pocket),
        );
        let mut cuts = vec![(x0, On::Top)];
        cuts.extend(breaks.iter().copied());
        cuts.push((x1, On::Top));
        let mut sum = 0.0;
        for k in 0..cuts.len() - 1 {
            let (a, b) = (cuts[k].0, cuts[k + 1].0);
            let on = if k % 2 == 0 { On::Top } else { On::Rim };
            sum += integral(&g, a, b, |x| {
                let (p, c) = arc(x, u, on, pocket);
                let px = diff(|t| arc(t, u, on, pocket).0 - Point::ORIGIN, x, h);
                let pu = diff(|t| arc(x, t, on, pocket).0 - Point::ORIGIN, u, 1e-4);
                let n = (c - p) / R;
                (p - APEX).dot(n) * px.cross(pu).magnitude()
            });
        }
        sum
    });
    ends + round / 3.0
}

/// Gauss-Legendre nodes and weights on [-1, 1], by Newton on the
/// polynomial's roots.
fn gauss(n: usize) -> Vec<(f64, f64)> {
    use core::f64::consts::PI;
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

/// `f` integrated over `[a, b]` by Gauss-Legendre on `g`.
fn integral(g: &[(f64, f64)], a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
    let h = 0.5 * (b - a);
    g.iter().map(|(x, w)| w * h * f(a + h * (x + 1.0))).sum()
}

/// The largest angle between the normals either side of each edge a fitted
/// face shares with the cone, the top or another fitted face, sampled along
/// the edge, and how many such edges.
fn worst_join(m: &Model, s: &Shape) -> (f64, usize) {
    let surface_of = |face: &Shape| -> SurfaceGeometry {
        let data = m.node(face).unwrap().data().as_face().unwrap();
        m.geometry().surface(data.surface).unwrap().clone()
    };
    let mut worst = 0.0_f64;
    let mut joins = 0;
    for e in explore_unique(m, s, ShapeType::Edge).unwrap() {
        let faces = ancestors_of(m, s, &e, ShapeType::Face).unwrap();
        let [a, b] = &faces[..] else {
            continue;
        };
        let (sa, sb) = (surface_of(a), surface_of(b));
        let other = match (&sa, &sb) {
            (SurfaceGeometry::BSpline(_), o) | (o, SurfaceGeometry::BSpline(_)) => o,
            _ => continue,
        };
        let Some((c, (lo, hi))) = ogeom_algo::placed_edge_curve(m, &e, T).unwrap() else {
            continue;
        };
        let mid = c.point_at(0.5 * (lo + hi), T).unwrap();
        let tangent_kind = match other {
            SurfaceGeometry::Cone(_) | SurfaceGeometry::BSpline(_) => true,
            SurfaceGeometry::Plane(_) => mid.z.abs() < 1e-6,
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

/// The result's edges on the pocket's rim in front of its middle: how far,
/// at most, they stray from the exact rim, and the x-range they cover.
fn kept(m: &Model, s: &Shape) -> (f64, (f64, f64)) {
    let (px, py, pr) = POCKET;
    let off = |p: Point| p.z.abs().hypot((p.x - px).hypot(p.y - py) - pr);
    let mut worst = 0.0_f64;
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for e in edges_where(m, s, |p| off(p) < 1e-5 && p.y < py) {
        let (c, (ta, tb)) = ogeom_algo::placed_edge_curve(m, &e, T).unwrap().unwrap();
        for k in 0..=50 {
            let p = c.point_at(ta + (tb - ta) * f64::from(k) / 50.0, T).unwrap();
            worst = worst.max(off(p));
            lo = lo.min(p.x);
            hi = hi.max(p.x);
        }
    }
    (worst, (lo, hi))
}

/// The pocket part, rounded: its volume before and the result.
fn held_part(m: &mut Model) -> (Shape, f64, ogeom_algo::Built) {
    let s = part(m, 0.0, Some(round_pocket));
    let edge = front_edge(m, &s);
    let before = volume(m, &s);
    let built = BlendRequest::new()
        .round(edge.clone(), R)
        .build(m, &s, T)
        .unwrap();
    (edge[0].clone(), before, built)
}

/// The ball rests on a pocket's rim beside a cone: the front top edge
/// rounded at 4 between the top and the cone, a pocket of radius 5 about
/// `(15, 6.5)` sunk 8 into the top. The band's contact on the top runs into
/// the pocket's mouth between `x = 12.3836` and `17.5724`, where the ball
/// rests on the rim. The result is valid, the rim is kept under the feet,
/// and the fitted pieces meet each other, the cone and the top G1.
#[test]
fn hold_edge_keeps_a_pocket_rim_beside_a_cone() {
    let mut m = Model::new();
    let (edge, _, built) = held_part(&mut m);
    let found = ogeom_algo::check(&m, &built.shape, T).unwrap();
    assert!(found.is_valid(), "{:?}", found.problems);
    for shell in explore_unique(&m, &built.shape, ShapeType::Shell).unwrap() {
        assert!(ogeom_algo::is_shell_closed(&m, &shell).unwrap(), "closed");
    }
    assert!(!built.history.generated(&edge).is_empty(), "the round");

    let (crease, joins) = worst_join(&m, &built.shape);
    eprintln!("worst join {crease:.1e} rad over {joins} edges");
    assert!(joins >= 6, "the fitted pieces' joins: {joins}");
    assert!(crease < 1e-5, "the fitted pieces' joins crease by {crease}");

    let (c, d) = changes();
    let pocket = Some(POCKET);
    let (f0, f1) = (ball(c, On::Rim, pocket).2, ball(d, On::Rim, pocket).2);
    let (worst, (lo, hi)) = kept(&m, &built.shape);
    eprintln!("rim kept over x {lo:.6} .. {hi:.6}, off the exact rim by {worst:.1e}");
    assert!(worst < 1e-6, "the rim strays {worst} off its curve");
    assert!(
        lo <= f0.x + 1e-9 && hi >= f1.x - 1e-9,
        "the rim kept over {lo}..{hi}, the feet over {}..{}",
        f0.x,
        f1.x
    );
}

/// The volume the pocket part's round cuts away is the reference's.
#[test]
fn a_pocket_beside_a_cone_cuts_away_the_reference() {
    let mut m = Model::new();
    let (_, before, built) = held_part(&mut m);
    let got = before - volume(&m, &built.shape);
    let pocket = Some(POCKET);
    let (c, d) = changes();
    let (coarse, fine) = (reference(24, pocket), reference(48, pocket));
    let bound = (fine - coarse).abs();
    eprintln!(
        "held over {c:.9} .. {d:.9}; cut away {got:.9}, reference {fine:.9}, bound {bound:.1e}, error {:.1e}",
        (got - fine).abs()
    );
    assert!(
        (got - fine).abs() < 1e-6 + bound,
        "cut away {got} against the reference {fine} (within {bound})"
    );
}

/// The reference, run on the part with no pocket, reads the same round as
/// the plain fillet between the top and the cone, which the engine builds
/// its own way; and its two seats agree where they meet.
#[test]
fn the_cone_reference_reads_the_plain_round() {
    let mut m = Model::new();
    let s = part(&mut m, 0.0, None);
    let edge = front_edge(&m, &s);
    let before = volume(&m, &s);
    let built = BlendRequest::new()
        .round(edge, R)
        .build(&mut m, &s, T)
        .unwrap();
    let got = before - volume(&m, &built.shape);
    let (coarse, fine) = (reference(12, None), reference(24, None));
    eprintln!(
        "plain cut away {got:.9}, reference {fine:.9}, bound {:.1e}, apart {:.1e}",
        (fine - coarse).abs(),
        (got - fine).abs()
    );
    assert!((got - fine).abs() < 1e-5, "{got} against {fine}");
    let pocket = Some(POCKET);
    for x in [changes().0, changes().1] {
        let (top, rim) = (ball(x, On::Top, pocket), ball(x, On::Rim, pocket));
        assert!(top.0.distance(rim.0) < 1e-9, "the seats part at {x}");
    }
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

/// With hold edge and trim through off, the pocket beside the cone is
/// refused naming hold edge.
#[test]
fn a_pocket_beside_a_cone_with_hold_edge_off_is_refused_by_name() {
    let mut m = Model::new();
    let s = part(&mut m, 0.0, Some(round_pocket));
    let edge = front_edge(&m, &s);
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

/// A pocket the balls beside a cone rest on up to an end face is not held:
/// the request goes on to trim through, as with hold edge off.
#[test]
fn a_pocket_beside_a_cone_reaching_an_end_goes_on_to_trim_through() {
    let mut m = Model::new();
    let s = part(
        &mut m,
        0.0,
        Some(|m: &mut Model| {
            ogeom_algo::make_cylinder(m, at(0.0, 6.5, -8.0), 5.0, 9.0, T)
                .unwrap()
                .shape
        }),
    );
    let edge = front_edge(&m, &s);
    as_with_hold_edge_off(&mut m, &s, &edge);
}

/// Beside a cone, end faces leaning over the band are not read: the
/// request goes on to trim through.
#[test]
#[ignore = "heavy"]
fn a_pocket_beside_a_cone_between_leaning_ends_goes_on_to_trim_through() {
    let mut m = Model::new();
    let s = part(&mut m, 0.3, Some(round_pocket));
    let edge = front_edge(&m, &s);
    as_with_hold_edge_off(&mut m, &s, &edge);
}

/// A square pocket beside a cone, where the foot would jump from its front
/// to its sides, is not held: the request goes on to trim through.
#[test]
fn a_square_pocket_beside_a_cone_goes_on_to_trim_through() {
    let mut m = Model::new();
    let s = part(
        &mut m,
        0.0,
        Some(|m: &mut Model| {
            ogeom_algo::make_box(m, at(12.0, 1.9, -8.0), (6.0, 8.0, 9.0), T)
                .unwrap()
                .shape
        }),
    );
    let edge = front_edge(&m, &s);
    as_with_hold_edge_off(&mut m, &s, &edge);
}

/// A pocket whose front is a notch, where the ball would rest on the
/// notch's vertex beside a cone, is not held: the request goes on to trim
/// through.
#[test]
fn a_notched_pocket_beside_a_cone_goes_on_to_trim_through() {
    let mut m = Model::new();
    let s = part(
        &mut m,
        0.0,
        Some(|m: &mut Model| {
            prism(
                m,
                &[
                    (11.0, 1.0),
                    (15.3, 2.0),
                    (19.0, 1.0),
                    (19.0, 9.0),
                    (11.0, 9.0),
                ],
            )
        }),
    );
    let edge = front_edge(&m, &s);
    as_with_hold_edge_off(&mut m, &s, &edge);
}

/// A cone with the solid outside it, beside the top, is not held: the
/// request goes on to trim through.
#[test]
fn a_pocket_beside_a_cone_the_solid_lies_outside_goes_on_to_trim_through() {
    let mut m = Model::new();
    let block = block(&mut m, 0.0);
    let hole = cone(&mut m, (-0.8, -0.6));
    let s = ogeom_bool::cut(&mut m, &block, &hole, T).unwrap().shape;
    let cutter = round_pocket(&mut m);
    let s = ogeom_bool::cut(&mut m, &s, &cutter, T).unwrap().shape;
    let edge = front_edge(&m, &s);
    as_with_hold_edge_off(&mut m, &s, &edge);
}
