//! Certified sweeps against oracles that bound the true distance from
//! below: spline spines whose poles are no Bézier poles, profiles with
//! gaps, and supports that are not convex or stand far from the origin.
#![allow(clippy::unwrap_used, reason = "test fixtures and construction results")]

use ogeom_algo::{
    check, make_edge, make_edge_between, make_face_with_pcurves, make_polygon, make_vertex,
    make_wire, placed_edge_curve, volume_properties,
};
use ogeom_core::{OgeomError, OgeomResult, Tolerances};
use ogeom_geom::{
    BSplineCurve, CircleCurve, Curve, Curve3d as _, LineCurve, PlaneSurface, SurfaceGeometry,
    Transformable as _,
};
use ogeom_math::{Axis, Circle, Direction, Frame, KnotVector, Plane, Point, Vector};
use ogeom_offset::{CertifiedPipe, PipeLaw, SpineLaw, make_pipe_shell_certified};
use ogeom_topo::{FaceData, Filter, Location, Model, Shape, ShapeType, explore};
use std::f64::consts::{FRAC_PI_2, PI, TAU};

const T: Tolerances = Tolerances::millimetres();
const FIT: f64 = 1e-5;

fn certified(
    m: &mut Model,
    profile: &Shape,
    spine: &Shape,
    law: &PipeLaw<'_>,
    twist: f64,
    tolerance: f64,
) -> OgeomResult<CertifiedPipe> {
    make_pipe_shell_certified(
        m,
        profile,
        spine,
        law,
        &SpineLaw::Linear(twist),
        tolerance,
        T,
    )
}

fn says(err: &OgeomError, text: &str) {
    assert!(
        matches!(err, OgeomError::Construction(_)) && err.to_string().contains(text),
        "{err}"
    );
}

/// Distance from `q` to the box `[lo, hi]`.
fn to_box(q: Point, lo: Point, hi: Point) -> f64 {
    let gap = |x: f64, a: f64, b: f64| (a - x).max(x - b).max(0.0);
    Vector::new(
        gap(q.x, lo.x, hi.x),
        gap(q.y, lo.y, hi.y),
        gap(q.z, lo.z, hi.z),
    )
    .magnitude()
}

/// A lower bound on the distance from `q` to a curve over `range`: halve
/// the range while `enclose` proves a box that holds each half, and keep
/// the nearest box once it is a millionth of the distance across. The
/// curve's own points bound from above and prune.
fn distance_below(
    q: Point,
    range: (f64, f64),
    enclose: &dyn Fn(f64, f64) -> (Point, Point),
    at: &dyn Fn(f64) -> Point,
) -> f64 {
    let mut above = f64::INFINITY;
    let mut below = f64::INFINITY;
    let mut open = vec![(range.0, range.1, 0)];
    while let Some((a, b, depth)) = open.pop() {
        let (lo, hi) = enclose(a, b);
        let d = to_box(q, lo, hi);
        above = above.min(q.distance(at(f64::midpoint(a, b))));
        if d >= above {
            continue;
        }
        if depth == 60 || lo.distance(hi) <= 1e-6 * above {
            below = below.min(d);
            continue;
        }
        let m = f64::midpoint(a, b);
        open.push((a, m, depth + 1));
        open.push((m, b, depth + 1));
    }
    below.min(above)
}

fn split(poles: &[Point], s: f64) -> (Vec<Point>, Vec<Point>) {
    let mut row = poles.to_vec();
    let (mut left, mut right) = (vec![row[0]], vec![row[row.len() - 1]]);
    while row.len() > 1 {
        row = row.windows(2).map(|w| w[0] + (w[1] - w[0]) * s).collect();
        left.push(row[0]);
        right.push(row[row.len() - 1]);
    }
    right.reverse();
    (left, right)
}

/// The box round the Bézier poles of `poles` restricted to `[a, b]` in
/// `[0, 1]`: the curve lies in their hull.
fn bezier_box(poles: &[Point], a: f64, b: f64) -> (Point, Point) {
    let left = split(poles, b).0;
    let part = if a > 0.0 { split(&left, a / b).1 } else { left };
    let mut lo = part[0];
    let mut hi = part[0];
    for p in &part {
        lo = Point::new(lo.x.min(p.x), lo.y.min(p.y), lo.z.min(p.z));
        hi = Point::new(hi.x.max(p.x), hi.y.max(p.y), hi.z.max(p.z));
    }
    (lo, hi)
}

/// The Bernstein poles of the polynomial piece of `curve` on `(t0, t1)`,
/// interpolated through `degree + 1` of its interior points: a curve
/// evaluation, independent of any knot insertion, and of the next piece
/// past a periodic seam at either end.
fn bernstein(curve: &BSplineCurve, (t0, t1): (f64, f64)) -> Vec<Point> {
    let n = curve.degree();
    let size = n + 1;
    let degree = f64::from(u32::try_from(n).unwrap());
    // Bernstein weights at s, a row of de Casteljau's triangle at a time.
    let basis = |s: f64| {
        let mut row = vec![1.0];
        for _ in 0..n {
            let mut next = vec![0.0; row.len() + 1];
            for (i, &v) in row.iter().enumerate() {
                next[i] += v * (1.0 - s);
                next[i + 1] += v * s;
            }
            row = next;
        }
        row
    };
    let mut rows: Vec<Vec<f64>> = (0..size)
        .map(|j| {
            let s = 0.05 + 0.9 * f64::from(u32::try_from(j).unwrap()) / degree;
            let mut row = basis(s);
            let p = curve.point_at(t0 + (t1 - t0) * s, T).unwrap();
            row.extend([p.x, p.y, p.z]);
            row
        })
        .collect();
    for c in 0..size {
        let pivot = (c..size)
            .max_by(|&a, &b| rows[a][c].abs().total_cmp(&rows[b][c].abs()))
            .unwrap();
        rows.swap(c, pivot);
        let lead = rows[c][c];
        for v in &mut rows[c] {
            *v /= lead;
        }
        let pivot_row = rows[c].clone();
        for (r, row) in rows.iter_mut().enumerate() {
            if r != c {
                let f = row[c];
                for (v, p) in row.iter_mut().zip(&pivot_row) {
                    *v -= f * p;
                }
            }
        }
    }
    rows.iter()
        .map(|r| Point::new(r[size], r[size + 1], r[size + 2]))
        .collect()
}

/// The built edges with one end within `near` of `from` and the other off
/// the start plane through `from` normal to `along`.
fn rails(m: &Model, shape: &Shape, from: Point, along: Vector) -> Vec<(Curve, (f64, f64))> {
    explore(m, shape, Filter::OfType(ShapeType::Edge))
        .unwrap()
        .iter()
        .filter_map(|e| placed_edge_curve(m, e, T).unwrap())
        .filter(|(c, (a, b))| {
            let (p, q) = (c.point_at(*a, T).unwrap(), c.point_at(*b, T).unwrap());
            let starts =
                |x: Point, y: Point| x.distance(from) <= 1e-9 && (y - from).dot(along) > 0.1;
            starts(p, q) || starts(q, p)
        })
        .collect()
}

fn witnesses((c, (a, b)): &(Curve, (f64, f64))) -> Vec<Point> {
    (0..=64)
        .map(|i| c.point_at(a + (b - a) * f64::from(i) / 64.0, T).unwrap())
        .collect()
}

#[test]
fn a_periodic_spline_spine_bounds_its_own_bezier_pieces() {
    // A degree-4 ring whose span (4, 5) the old pole reading underrates.
    let ring = [
        Point::new(0.0, 0.0, 0.0),
        Point::new(12.0, 24.0, 0.0),
        Point::new(28.0, 120.0, 0.0),
        Point::new(56.0, 432.0, 0.0),
        Point::new(216.0, 3120.0, 0.0),
        Point::new(-50.0, 200.0, 0.0),
    ];
    let spline = BSplineCurve::periodic(&ring, 4, T).unwrap();
    let span = (4.0, 5.0);
    let poles = bernstein(&spline, span);
    let at = spline.point_at(span.0, T).unwrap();
    let t = spline.d1_at(span.0, T).unwrap();
    let t = t / t.magnitude();
    let n = Vector::Z.cross(t);
    let s = 1e-4;
    // The square of half side s about the spine, with a vertex at the
    // middle of its upper side: a planar spine keeps Z in every frame
    // below, so that vertex runs exactly s above the spine.
    let top = at + Vector::Z * s;
    for law in [PipeLaw::RotationMinimizing, PipeLaw::Binormal(Direction::Z)] {
        for tolerance in [1e-5, 1e-6] {
            let mut m = Model::new();
            let spine = make_edge(&mut m, spline.clone().into(), span, T)
                .unwrap()
                .shape;
            let corners = [
                at - n * s - Vector::Z * s,
                at + n * s - Vector::Z * s,
                at + n * s + Vector::Z * s,
                top,
                at - n * s + Vector::Z * s,
            ];
            let profile = make_polygon(&mut m, &corners, true, T).unwrap().shape;
            let pipe = certified(&mut m, &profile, &spine, &law, 0.0, tolerance).unwrap();
            let found = rails(&m, &pipe.built.shape, top, t);
            assert!(!found.is_empty());
            // |q - (c(u) + s Z)| is at least the distance in plan from q
            // to the spine, which lies in z = 0.
            let enclose = |a: f64, b: f64| bezier_box(&poles, a, b);
            let on = |u: f64| spline.point_at(span.0 + u, T).unwrap();
            let truth = found
                .iter()
                .flat_map(witnesses)
                .map(|q| distance_below(Point::new(q.x, q.y, 0.0), (0.0, 1.0), &enclose, &on))
                .fold(0.0, f64::max);
            // The interpolated poles carry roundoff of coordinates near 3e3.
            assert!(
                pipe.error + 1e-10 >= truth && pipe.error <= tolerance,
                "claimed {} for a rail {truth} off",
                pipe.error
            );
        }
    }
}

#[test]
fn an_unclamped_spline_spine_bounds_its_own_bezier_pieces() {
    let knots = KnotVector::new(vec![0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 5.0, 5.0, 5.0, 5.0], 4).unwrap();
    let poles: Vec<Point> = (0..5)
        .map(|i| Point::new(10.0 * f64::from(i), 0.0, 0.0))
        .collect();
    let spline = BSplineCurve::new(knots, poles, T).unwrap();
    let span = (4.0, 5.0);
    let mut m = Model::new();
    let spine = make_edge(&mut m, spline.clone().into(), span, T)
        .unwrap()
        .shape;
    let (x0, x1) = (
        spline.point_at(span.0, T).unwrap().x,
        spline.point_at(span.1, T).unwrap().x,
    );
    let corners = [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)];
    let at = |(y, z): (f64, f64)| Point::new(x0, y, z);
    let profile = make_polygon(&mut m, &corners.map(at), true, T)
        .unwrap()
        .shape;
    let law = PipeLaw::Binormal(Direction::Z);
    let pipe = certified(&mut m, &profile, &spine, &law, 1.0, 1e-3).unwrap();
    // The spine runs straight along +X, monotone in x, so a corner turns
    // by one radian times its share of x: a helix, in either sense.
    let mut truth = 0.0_f64;
    for corner in corners {
        let found = rails(&m, &pipe.built.shape, at(corner), Vector::X);
        assert!(!found.is_empty());
        let rho = corner.0.hypot(corner.1);
        let phi = corner.1.atan2(corner.0);
        let below = |q: Point, sense: f64| {
            let angle = |x: f64| phi + sense * (x - x0) / (x1 - x0);
            let helix = |x: f64| {
                let a = angle(x);
                Point::new(x, rho * a.cos(), rho * a.sin())
            };
            let enclose = |a: f64, b: f64| {
                let (u, v) = (angle(a).min(angle(b)), angle(a).max(angle(b)));
                let (c0, c1) = cos_range(u, v);
                let (s0, s1) = cos_range(u - FRAC_PI_2, v - FRAC_PI_2);
                (
                    Point::new(a, rho * c0, rho * s0),
                    Point::new(b, rho * c1, rho * s1),
                )
            };
            distance_below(q, (x0, x1), &enclose, &helix)
        };
        for q in found.iter().flat_map(witnesses) {
            truth = truth.max(below(q, 1.0).min(below(q, -1.0)));
        }
    }
    assert!(
        pipe.error + 1e-12 >= truth && pipe.error <= 1e-3,
        "claimed {} for a rail {truth} off",
        pipe.error
    );
}

/// The least and greatest cosine over `[lo, hi]`.
/// A degree-3 ring over uneven knots, its wrapped knots moved `tear`
/// off the period, its trailing poles `pole` off the ring and all its knots
/// `shift` along, swept across its seam to `tolerance`: refused by name,
/// or certified no closer than a bound from below.
fn torn_ring(tear: f64, pole: f64, shift: f64, tolerance: f64) -> OgeomResult<(f64, f64)> {
    let ring = [
        Point::new(0.0, 0.0, 0.0),
        Point::new(3.0, -0.5, 0.0),
        Point::new(6.0, 1.0, 0.0),
        Point::new(6.5, 4.0, 0.0),
        Point::new(3.0, 6.0, 0.0),
        Point::new(-0.5, 3.5, 0.0),
    ];
    let inner = [0.0, 0.5, 2.0, 2.2, 4.0, 5.5, 6.0];
    let mut knots = vec![inner[3] - 6.0, inner[4] - 6.0, inner[5] - 6.0 + tear];
    knots.extend_from_slice(&inner);
    knots.extend([inner[1] + 6.0, inner[2] + 6.0, inner[3] + 6.0]);
    let knots = knots.iter().map(|k| k + shift).collect();
    let control = (0..ring.len() + 3)
        .map(|i| {
            let off = if i >= ring.len() { pole } else { 0.0 };
            ogeom_math::Weighted::new(ring[i % ring.len()] + Vector::Y * off, 1.0, T).unwrap()
        })
        .collect();
    let spline = BSplineCurve::periodic_from_parts(KnotVector::new(knots, 3)?, control, T)?;
    // The walk's polynomial pieces, the seam at 6 between the middle two.
    let pieces = [(4.5, 5.5), (5.5, 6.0), (6.0, 6.5), (6.5, 7.5)]
        .map(|(a, b): (f64, f64)| bernstein(&spline, (a + shift, b + shift)));
    let span = (4.5 + shift, 7.5 + shift);
    let at = spline.point_at(span.0, T)?;
    let t = spline.d1_at(span.0, T)?;
    let t = t / t.magnitude();
    let n = Vector::Z.cross(t);
    let s = 1e-2;
    let top = at + Vector::Z * s;
    let mut m = Model::new();
    let spine = make_edge(&mut m, spline.into(), span, T)?.shape;
    let corners = [
        at - n * s - Vector::Z * s,
        at + n * s - Vector::Z * s,
        at + n * s + Vector::Z * s,
        top,
        at - n * s + Vector::Z * s,
    ];
    let profile = make_polygon(&mut m, &corners, true, T)?.shape;
    let pipe = certified(
        &mut m,
        &profile,
        &spine,
        &PipeLaw::Binormal(Direction::Z),
        0.0,
        tolerance,
    )?;
    // The spine turns back on itself, so a rail is told by its far end
    // standing off, not ahead.
    let found: Vec<_> = explore(&m, &pipe.built.shape, Filter::OfType(ShapeType::Edge))?
        .iter()
        .filter_map(|e| placed_edge_curve(&m, e, T).unwrap())
        .filter(|(c, (a, b))| {
            let (p, q) = (c.point_at(*a, T).unwrap(), c.point_at(*b, T).unwrap());
            let starts = |x: Point, y: Point| x.distance(top) <= 1e-9 && y.distance(top) > 0.1;
            starts(p, q) || starts(q, p)
        })
        .collect();
    assert!(!found.is_empty());
    // The rail of `top` runs s above the spine in z = 0, so its distance
    // in plan from the spine bounds its distance from the ideal rail.
    // The rail strays only near the seam: sample it densely.
    let truth = found
        .iter()
        .flat_map(|(c, (a, b))| {
            (0..=2000).map(move |i| c.point_at(a + (b - a) * f64::from(i) / 2000.0, T).unwrap())
        })
        .map(|q| {
            let q = Point::new(q.x, q.y, 0.0);
            pieces
                .iter()
                .map(|poles| {
                    let enclose = |a: f64, b: f64| bezier_box(poles, a, b);
                    let on = |u: f64| *split(poles, u).0.last().unwrap();
                    distance_below(q, (0.0, 1.0), &enclose, &on)
                })
                .fold(f64::INFINITY, f64::min)
        })
        .fold(0.0, f64::max);
    Ok((pipe.error, truth))
}

/// A ring torn at its seam past the confusion is refused where it is
/// built, and one torn within it is refused by name where the jump alone
/// reaches the tolerance: the issue's knots shifted by 1e7, poles torn by
/// 9e-8, a tolerance of 1e-8.
#[test]
fn a_periodic_spine_that_tears_at_its_seam_is_refused_by_name() {
    for (tear, pole, shift, tolerance) in [
        (1e-2, 0.0, 0.0, 1e-5),
        (1e-3, 0.0, 0.0, 1e-5),
        (0.0, 9e-8, 1e7, 1e-8),
    ] {
        let case = format!("tear {tear}, pole {pole}, shift {shift}, tolerance {tolerance}");
        match torn_ring(tear, pole, shift, tolerance) {
            Ok((claimed, truth)) => panic!("{case}: claimed {claimed} for a rail {truth} off"),
            Err(err) => says(&err, "tears at its seam"),
        }
    }
}

/// A ring smooth at its seam, or torn there within the confusion, is
/// certified no closer than its rail stands, the seam's jump counted in,
/// with its knots near zero or far from it.
#[test]
#[ignore = "heavy"]
fn a_periodic_spine_torn_within_the_confusion_counts_its_tear() {
    for (tear, pole, shift) in [
        (0.0, 0.0, 0.0),
        (0.0, 0.0, 1e6 + 1.0 / 3.0),
        (0.0, 0.0, 1e7),
        (5e-10, 0.0, 0.0),
        (0.0, 9e-8, 1e7),
    ] {
        let case = format!("tear {tear}, pole {pole}, shift {shift}");
        let (claimed, truth) = torn_ring(tear, pole, shift, 1e-5).unwrap();
        assert!(
            claimed >= truth && claimed <= 1e-5,
            "{case}: claimed {claimed} for a rail {truth} off"
        );
    }
}

/// The smooth ring alone, in the default tier.
#[test]
fn a_periodic_spine_smooth_at_its_seam_is_certified_across_it() {
    let (claimed, truth) = torn_ring(0.0, 0.0, 0.0, 1e-5).unwrap();
    assert!(
        claimed >= truth && claimed <= 1e-5,
        "claimed {claimed} for a rail {truth} off"
    );
}

fn cos_range(lo: f64, hi: f64) -> (f64, f64) {
    let (a, b) = (lo.cos(), hi.cos());
    let (mut least, mut most) = (a.min(b), a.max(b));
    if (lo / TAU).ceil() * TAU <= hi {
        most = 1.0;
    }
    if ((lo - PI) / TAU).ceil() * TAU + PI <= hi {
        least = -1.0;
    }
    (least, most)
}

/// The largest distance of a planar face's edge ends from its plane.
fn off_planes(m: &Model, shape: &Shape) -> f64 {
    let mut off = 0.0_f64;
    for f in explore(m, shape, Filter::OfType(ShapeType::Face)).unwrap() {
        let data = m.node(&f).unwrap().data().as_face().unwrap();
        let surface = m.geometry().surface(data.surface).unwrap();
        let placement =
            f.transform(m.datums()).unwrap() * data.location.composed(m.datums()).unwrap();
        let SurfaceGeometry::Plane(p) = surface.transformed(&placement, T).unwrap() else {
            continue;
        };
        let (o, z) = (p.plane().origin(), p.plane().frame().z().vector());
        for e in explore(m, &f, Filter::OfType(ShapeType::Edge)).unwrap() {
            let (c, (a, b)) = placed_edge_curve(m, &e, T).unwrap().unwrap();
            for u in [a, b] {
                off = off.max((c.point_at(u, T).unwrap() - o).dot(z).abs());
            }
        }
    }
    off
}

#[test]
fn an_exact_sweep_counts_the_gaps_it_keeps() {
    let gap = 8e-8;
    let rmf = PipeLaw::RotationMinimizing;
    let line = |m: &mut Model, length: f64| {
        make_edge(
            m,
            LineCurve::new(Axis::new(Point::ORIGIN, Direction::X)).into(),
            (0.0, length),
            T,
        )
        .unwrap()
        .shape
    };
    let side = |m: &mut Model, a: Point, b: Point, v: &Shape, w: &Shape| {
        let curve = LineCurve::segment(a, b, T).unwrap();
        make_edge_between(m, curve.into(), (0.0, a.distance(b)), v, w, T)
            .unwrap()
            .shape
    };

    // A unit square on x = 0 whose closing side ends `gap` along y from
    // the first corner it shares.
    let mut m = Model::new();
    let corners = [
        Point::ORIGIN,
        Point::new(0.0, 1.0, 0.0),
        Point::new(0.0, 1.0, 1.0),
        Point::new(0.0, 0.0, 1.0),
    ];
    let v: Vec<_> = corners
        .iter()
        .map(|&p| make_vertex(&mut m, p).shape)
        .collect();
    let mut sides = Vec::new();
    for i in 0..4 {
        let end = if i == 3 {
            Point::new(0.0, gap, 0.0)
        } else {
            corners[i + 1]
        };
        sides.push(side(&mut m, corners[i], end, &v[i], &v[(i + 1) % 4]));
    }
    let yz = Frame::new(Point::ORIGIN, Direction::X, Direction::Y, T).unwrap();
    let square = make_face_with_pcurves(
        &mut m,
        PlaneSurface::new(Plane::new(yz)).into(),
        &[sides],
        T,
    )
    .unwrap()
    .shape;
    let straight = line(&mut m, 5.0);
    let err = certified(&mut m, &square, &straight, &rmf, 0.0, 1e-9).unwrap_err();
    says(&err, "closing the profile's gaps");
    let pipe = certified(&mut m, &square, &straight, &rmf, 0.0, FIT).unwrap();
    let off = off_planes(&m, &pipe.built.shape);
    assert!(off >= gap * 0.5, "{off}");
    assert!(
        pipe.error >= off && pipe.error <= FIT,
        "{} < {off}",
        pipe.error
    );

    // An open wire whose second side starts `gap` past the vertex it
    // shares with the first.
    let corners = [
        Point::ORIGIN,
        Point::new(0.0, 1.0, 0.0),
        Point::new(0.0, 1.0 + gap, 1.0),
    ];
    let v: Vec<_> = corners
        .iter()
        .map(|&p| make_vertex(&mut m, p).shape)
        .collect();
    let first = side(&mut m, corners[0], corners[1], &v[0], &v[1]);
    let second = side(
        &mut m,
        Point::new(0.0, 1.0 + gap, 0.0),
        corners[2],
        &v[1],
        &v[2],
    );
    let open = make_wire(&mut m, &[first, second], T).unwrap().shape;
    let err = certified(&mut m, &open, &straight, &rmf, 0.0, 1e-9).unwrap_err();
    says(&err, "closing the profile's gaps");
    let pipe = certified(&mut m, &open, &straight, &rmf, 0.0, FIT).unwrap();
    let off = off_planes(&m, &pipe.built.shape);
    assert!(
        pipe.error >= off && pipe.error >= gap && pipe.error <= FIT,
        "{} < {off}",
        pipe.error
    );

    // A circle of radius 1e5 short of a whole turn by 5e-13 radians: its
    // ends lie 5e-8 apart, within confusion.
    let centre = Frame::new(Point::new(0.0, 1.0, 0.0), Direction::X, Direction::Y, T).unwrap();
    let circle: Curve = CircleCurve::new(Circle::new(centre, 1e5, T).unwrap()).into();
    let start = make_vertex(&mut m, circle.point_at(0.0, T).unwrap()).shape;
    let rim = make_edge_between(&mut m, circle, (0.0, TAU - 5e-13), &start, &start, T)
        .unwrap()
        .shape;
    let disc = make_face_with_pcurves(
        &mut m,
        PlaneSurface::new(Plane::new(centre)).into(),
        &[vec![rim]],
        T,
    )
    .unwrap()
    .shape;
    let long = line(&mut m, 10.0);
    let err = certified(&mut m, &disc, &long, &rmf, 0.0, 1e-8).unwrap_err();
    says(&err, "closing the profile's gaps");
}

fn support(m: &mut Model, corners: &[Point]) -> Shape {
    let plane = m
        .geometry_mut()
        .add_surface(PlaneSurface::new(Plane::new(Frame::WORLD)).into());
    let wire = make_polygon(m, corners, true, T).unwrap().shape;
    m.add_face(FaceData::new(plane, Location::identity()), &[wire])
        .unwrap()
}

/// A straight spine from `from` along the unit `along`, and a 0.02
/// square standing on the support where it starts.
fn spine_and_section(m: &mut Model, from: Point, along: Vector, length: f64) -> (Shape, Shape) {
    let axis = Axis::new(from, Direction::new(along, T).unwrap());
    let spine = make_edge(m, LineCurve::new(axis).into(), (0.0, length), T)
        .unwrap()
        .shape;
    (spine, section_at(m, from, along))
}

/// A 0.02 square standing on the support at `from`, across the unit `along`.
fn section_at(m: &mut Model, from: Point, along: Vector) -> Shape {
    let u = Vector::Z.cross(along) * 0.01;
    let w = Vector::Z * 0.02;
    make_polygon(
        m,
        &[from - u, from + u, from + u + w, from - u + w],
        true,
        T,
    )
    .unwrap()
    .shape
}

/// A prism of the 0.02 square, exact up to the profile's own roundoff.
/// Its volume is checked near the origin, where the mesh integral keeps
/// its digits.
fn prism(m: &mut Model, face: &Shape, from: Point, along: Vector, length: f64, tolerance: f64) {
    let (spine, section) = spine_and_section(m, from, along, length);
    let pipe = certified(
        m,
        &section,
        &spine,
        &PipeLaw::FaceNormal(face),
        0.0,
        tolerance,
    )
    .unwrap_or_else(|e| panic!("{from:?}: {e}"));
    assert!(pipe.error <= 1e-12, "{}", pipe.error);
    let diagnosis = check(m, &pipe.built.shape, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    if from.x.abs() < 1e3 {
        let v = volume_properties(m, &pipe.built.shape, ogeom_mesh::Deflection::default(), T)
            .unwrap()
            .mass;
        let exact = 0.02 * 0.02 * length;
        assert!((v - exact).abs() <= 1e-9 * exact, "{v} != {exact}");
    }
}

#[test]
fn a_spine_inside_a_nonconvex_support_is_certified_against_the_polygon() {
    let mut m = Model::new();
    let p = |x: f64, y: f64| Point::new(x, y, 0.0);
    let l_shape = support(
        &mut m,
        &[
            p(0.0, 0.0),
            p(10.0, 0.0),
            p(10.0, 5.0),
            p(5.0, 5.0),
            p(5.0, 10.0),
            p(0.0, 10.0),
        ],
    );
    // Down the arm beyond the square the two arms share.
    prism(&mut m, &l_shape, p(6.0, 2.0), Vector::X, 3.0, FIT);
    // Across the notch the L leaves open.
    let (spine, section) = spine_and_section(&mut m, p(6.0, 4.0), Vector::Y, 2.0);
    let law = PipeLaw::FaceNormal(&l_shape);
    let err = certified(&mut m, &section, &spine, &law, 0.0, FIT).unwrap_err();
    says(&err, "cannot certify that the spine stays inside");
    // The back of a C, whose sides' inward half-planes share no point.
    let c_shape = support(
        &mut m,
        &[
            p(0.0, 0.0),
            p(10.0, 0.0),
            p(10.0, 3.0),
            p(3.0, 3.0),
            p(3.0, 7.0),
            p(10.0, 7.0),
            p(10.0, 10.0),
            p(0.0, 10.0),
        ],
    );
    prism(&mut m, &c_shape, p(1.5, 1.0), Vector::Y, 8.0, FIT);
}

#[test]
fn a_spine_along_a_support_edge_into_a_reflex_corner_is_certified() {
    let mut m = Model::new();
    let p = |x: f64, y: f64| Point::new(x, y, 0.0);
    let l_shape = support(
        &mut m,
        &[
            p(0.0, 0.0),
            p(10.0, 0.0),
            p(10.0, 5.0),
            p(5.0, 5.0),
            p(5.0, 10.0),
            p(0.0, 10.0),
        ],
    );
    // Along the inner edges that meet at the reflex corner (5, 5), into it
    // and out of it, whole and in part.
    prism(&mut m, &l_shape, p(10.0, 5.0), -Vector::X, 5.0, FIT);
    prism(&mut m, &l_shape, p(9.0, 5.0), -Vector::X, 4.0, FIT);
    prism(&mut m, &l_shape, p(5.0, 5.0), Vector::Y, 4.0, FIT);
    let u_shape = support(
        &mut m,
        &[
            p(0.0, 0.0),
            p(10.0, 0.0),
            p(10.0, 10.0),
            p(7.0, 10.0),
            p(7.0, 3.0),
            p(3.0, 3.0),
            p(3.0, 10.0),
            p(0.0, 10.0),
        ],
    );
    // Down the notch's wall into its corner, and along its floor.
    prism(&mut m, &u_shape, p(7.0, 10.0), -Vector::Y, 7.0, FIT);
    prism(&mut m, &u_shape, p(3.0, 3.0), Vector::X, 4.0, FIT);

    // Still refused by name: a spine across the reflex vertex from one arm
    // to the other, and an arc round it, though both stay on the face.
    let law = PipeLaw::FaceNormal(&l_shape);
    let along = Vector::new(1.0, -1.0, 0.0) / 2.0_f64.sqrt();
    let (spine, section) = spine_and_section(&mut m, p(2.0, 8.0), along, 6.0 * 2.0_f64.sqrt());
    let err = certified(&mut m, &section, &spine, &law, 0.0, FIT).unwrap_err();
    says(&err, "one convex part of the face");
    let centre = Frame::new(p(5.0, 5.0), Direction::Z, Direction::X, T).unwrap();
    let arc: Curve = CircleCurve::new(Circle::new(centre, 2.0, T).unwrap()).into();
    let range = (95f64.to_radians(), 355f64.to_radians());
    let from = arc.point_at(range.0, T).unwrap();
    let tangent = arc.d1_at(range.0, T).unwrap();
    let spine = make_edge(&mut m, arc, range, T).unwrap().shape;
    let section = section_at(&mut m, from, tangent / tangent.magnitude());
    let err = certified(&mut m, &section, &spine, &law, 0.0, FIT).unwrap_err();
    says(&err, "one convex part of the face");
}

#[test]
fn a_spine_on_the_edge_of_a_support_far_from_the_origin_is_certified() {
    let mut m = Model::new();
    for x0 in [0.0, 1e7] {
        let p = |x: f64, y: f64| Point::new(x0 + x, y, 0.0);
        let square = support(
            &mut m,
            &[p(0.0, 0.0), p(10.0, 0.0), p(10.0, 10.0), p(0.0, 10.0)],
        );
        // Along a side, and within confusion inside it.
        for y in [0.0, 5e-8] {
            prism(&mut m, &square, p(1.0, y), Vector::X, 8.0, 1e-4);
        }
    }
}

#[test]
fn a_spine_range_a_rounding_past_its_spline_is_certified_as_on_it() {
    let knots = KnotVector::new(vec![0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 3.0, 3.0, 3.0], 3).unwrap();
    let poles = [
        (0.0, 0.0),
        (2.0, 1.0),
        (4.0, -1.0),
        (6.0, 1.5),
        (8.0, 0.0),
        (10.0, 0.5),
    ]
    .map(|(x, y)| Point::new(x, y, 0.0));
    let spline = BSplineCurve::new(knots, poles.to_vec(), T).unwrap();
    let law = PipeLaw::Binormal(Direction::Z);
    // Each end past the domain by less than evaluation's slack, as an
    // edge's range may stand after arithmetic on it.
    let mut claims = Vec::new();
    for range in [
        (0.0, 3.0),
        (-1e-13, 3.0),
        (0.0, 3.0 + 4.0 * f64::EPSILON),
        (0.0, 3.0 + 1e-11),
    ] {
        let mut m = Model::new();
        let curve: Curve = spline.clone().into();
        let at = curve.point_at(range.0, T).unwrap();
        let t = curve.d1_at(range.0, T).unwrap();
        let n = Vector::Z.cross(t / t.magnitude()) * 0.3;
        let w = Vector::Z * 0.3;
        let profile = make_polygon(
            &mut m,
            &[at - n - w, at + n - w, at + n + w, at - n + w],
            true,
            T,
        )
        .unwrap()
        .shape;
        let spine = make_edge(&mut m, curve, range, T).unwrap().shape;
        let pipe = certified(&mut m, &profile, &spine, &law, 0.0, 1e-4)
            .unwrap_or_else(|e| panic!("{range:?}: {e}"));
        let diagnosis = check(&m, &pipe.built.shape, T).unwrap();
        assert!(diagnosis.is_valid(), "{range:?}: {diagnosis}");
        claims.push(pipe.error);
    }
    // The same walk each time: a rounding of the range moves no bound.
    assert!(
        claims
            .iter()
            .all(|&c| c <= 1e-4 && (c - claims[0]).abs() <= 1e-3 * claims[0]),
        "{claims:?}"
    );
}
