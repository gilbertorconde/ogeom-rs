//! Pieces cut just short of a knot, patches whose rows must share one knot
//! vector, and periodic seams that tear or kink beside narrow spans.
//!
//! The oracles: two polynomial patches of degree `(1, 3)` that agree at two
//! by four distinct points of a span are one polynomial there, and a
//! periodic ring's jets at its two ends are read from the same data as an
//! open spline, by the evaluator rather than the seam check.
#![allow(clippy::unwrap_used, reason = "test code")]
#![allow(
    clippy::cast_precision_loss,
    reason = "test code: degrees and indices of a few dozen"
)]

use ogeom_core::Tolerances;
use ogeom_geom::{BSplineCurve, BSplineSurface, Curve3d as _, Surface as _};
use ogeom_math::{ControlGrid, KnotVector, Point, Vector, Weighted, bspline};

const T: Tolerances = Tolerances::millimetres();

/// `x` moved `n` units in its last place, down or up.
fn ulps(x: f64, n: i64) -> f64 {
    f64::from_bits(x.to_bits().checked_add_signed(n).unwrap())
}

/// Four distinct parameters inside `[a, b]`, or every representable one
/// where the span holds too few for that.
fn stations(a: f64, b: f64) -> Vec<f64> {
    let mut at: Vec<f64> = (1..=4).map(|j| a + (b - a) * 0.2 * f64::from(j)).collect();
    at.dedup();
    if at.len() < 4 || at[0] <= a || at[3] >= b {
        at = vec![a];
        while *at.last().unwrap() < b {
            at.push(at.last().unwrap().next_up());
        }
    }
    at
}

/// `patch` is `surface` over its domain, a polynomial of degree `(1, 3)`
/// on each of its spans: it agrees with the surface at two by four
/// distinct points of every span the surface has no knot inside, so it is
/// the surface's polynomial there.
fn is_the_surface_there(surface: &BSplineSurface, patch: &BSplineSurface, within: f64) {
    let u_spans = patch.u_knots().distinct();
    let v_spans = patch.v_knots().distinct();
    for u in u_spans.windows(2) {
        for v in v_spans.windows(2) {
            for s in [u[0].0, u[1].0] {
                for t in stations(v[0].0, v[1].0) {
                    let got = patch.point_at(s, t, T).unwrap();
                    let want = surface.point_at(s, t, T).unwrap();
                    assert!(
                        got.distance(want) <= within,
                        "at ({s}, {t}): {got:?} against {want:?}"
                    );
                }
            }
        }
    }
}

/// The reviewed surface: a straight row and a wobbling one over a cubic
/// `v` direction with simple knots, either row first, cut from just short
/// of the knot at 1. Each row cut on its own used to keep or drop that knot
/// on its own, and the rows were then read on the last row's knots: a
/// panic, or a patch 0.3 off with the rows swapped.
#[test]
fn a_patch_cut_just_short_of_a_knot_reads_all_its_rows_on_one_knot_vector() {
    let xi = [0.0, 1.0 / 3.0, 1.0, 2.0, 8.0 / 3.0, 3.0];
    let wobble = [0.0, 0.7, -0.4, 0.9, -0.2, 0.3];
    for swap in [false, true] {
        let straight: Vec<Point> = xi.iter().map(|x| Point::new(*x, 0.0, 0.0)).collect();
        let wavy: Vec<Point> = xi
            .iter()
            .zip(wobble)
            .map(|(x, z)| Point::new(*x, 1.0, z))
            .collect();
        let rows = if swap {
            [wavy, straight]
        } else {
            [straight, wavy]
        };
        let surface = BSplineSurface::new(
            KnotVector::new(vec![0.0, 0.0, 1.0, 1.0], 1).unwrap(),
            KnotVector::new(vec![0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 3.0, 3.0, 3.0], 3).unwrap(),
            &ControlGrid::new(rows.concat(), 2, 6).unwrap(),
            T,
        )
        .unwrap();
        for gap in [1e-4, 1e-6, 1e-10, 4.0 * f64::EPSILON, 0.0] {
            let v = (1.0 - gap, 3.0);
            let patch = surface.segment((0.0, 1.0), v, T).unwrap();
            assert_eq!(patch.v_knots().domain(), v, "gap {gap:e}");
            is_the_surface_there(&surface, &patch, 1e-12);
        }
    }
}

/// Rows that would be cut on different knots: knots at 1e7 in steps of
/// 1e-5, cut four units in the last place short of one. Over that gap a
/// straight row's next span runs on as itself, and a row whose controls
/// swing by a thousand would move by more than half the confusion. All
/// rows keep the narrow span, and the patch is the surface on every span,
/// on every representable parameter of the narrow one.
#[test]
fn a_patch_whose_rows_would_cut_apart_keeps_its_narrow_span_in_every_row() {
    let knots: Vec<f64> = (0..12).map(|i| 1e7 + 1e-5 * f64::from(i)).collect();
    let straight = (0..8).map(|i| Point::new(f64::from(i), 0.0, 0.0));
    let swinging =
        (0..8).map(|i| Point::new(f64::from(i), 1.0, if i % 2 == 0 { 1e3 } else { -1e3 }));
    let surface = BSplineSurface::new(
        KnotVector::new(vec![0.0, 0.0, 1.0, 1.0], 1).unwrap(),
        KnotVector::new(knots.clone(), 3).unwrap(),
        &ControlGrid::new(straight.chain(swinging).collect(), 2, 8).unwrap(),
        T,
    )
    .unwrap();
    let v = (ulps(knots[5], -4), knots[7]);
    let patch = surface.segment((0.0, 1.0), v, T).unwrap();
    assert_eq!(patch.v_knots().domain(), v);
    assert_eq!(
        patch.v_knots().multiplicity_of(knots[5]),
        1,
        "the narrow span kept"
    );
    is_the_surface_there(&surface, &patch, 1e-9);
}

/// An unclamped curve over knots about 0.7 to 1.3 apart, its controls
/// about `centre` at `speed` per span, one knot in the middle raised to
/// multiplicity `mult`. Returns the curve and that knot.
fn uneven(p: usize, centre: f64, speed: f64, mult: usize) -> (BSplineCurve, f64) {
    let n = 3 * p + 4;
    let count = n + p + 1 - (mult - 1);
    let wave = |i: usize, s: f64| ((i as f64 * 12.9898 + s).sin() * 43758.5453).fract().abs();
    let mut distinct = vec![0.0];
    for i in 1..count {
        distinct.push(distinct[i - 1] + 0.7 + 0.6 * wave(i, 1.0));
    }
    let mid = count / 2;
    let mut knots = Vec::new();
    for (i, k) in distinct.iter().enumerate() {
        knots.extend(std::iter::repeat_n(*k, if i == mid { mult } else { 1 }));
    }
    let control: Vec<Point> = (0..n)
        .map(|i| {
            Point::new(
                centre + speed * (i as f64 + wave(i, 2.0)),
                centre + speed * (wave(i, 3.0) - 0.5) * 3.0,
                centre + speed * (wave(i, 4.0) - 0.5),
            )
        })
        .collect();
    let curve = BSplineCurve::new(KnotVector::new(knots, p).unwrap(), control, T).unwrap();
    (curve, distinct[mid])
}

/// The reviewed cuts just short of a knot. A gap of a fifty-thousandth of
/// the next span is no rounding: the piece keeps it as a span, as the
/// curve has it, and its end tangent and curvature are the curve's to the
/// rounding of a span that wide; continuing the next span over such a gap
/// turned them by up to 1e-8 and 2.5e-4 of their size. Beside a
/// corner (a knot of multiplicity `p`) the next span is never continued,
/// however narrow the gap: its tangent is the far side's. Far from the
/// origin, a gap of 1e-9 beside a corner moved the piece's end by 8.4e-7.
#[test]
fn a_cut_just_short_of_a_knot_keeps_the_curve_and_its_corners() {
    let p = 3;
    let (simple, k) = uneven(p, 0.0, 1.0, 1);
    let next = simple
        .knots()
        .distinct()
        .into_iter()
        .map(|(x, _)| x)
        .find(|x| *x > k)
        .unwrap();
    let far = simple.domain().1 - 1.0;
    let lo = k - 2e-5 * (next - k);
    let piece = simple.segment((lo, far), T).unwrap();
    assert_eq!(piece.domain(), (lo, far));
    assert_eq!(piece.knots().multiplicity_of(k), 1, "the narrow span kept");
    let (got, want) = (
        piece.derivatives_at(lo, 2, T).unwrap(),
        simple.derivatives_at(lo, 2, T).unwrap(),
    );
    for (order, allowed) in [(1, 1e-9), (2, 1e-4)] {
        let off = (got[order] - want[order]).magnitude() / want[order].magnitude();
        assert!(off <= allowed, "order {order}: {off:e} off");
    }
    for (centre, speed, gap) in [
        (0.0, 1.0, k * f64::EPSILON),
        (0.0, 1.0, 1e-14),
        (1e7, 100.0, 1e-9),
    ] {
        let (corner, k) = uneven(p, centre, speed, p);
        let lo = k - gap.max(k * f64::EPSILON);
        let hi = corner.domain().1 - 1.0;
        let piece = corner.segment((lo, hi), T).unwrap();
        assert_eq!(piece.domain(), (lo, hi));
        assert_eq!(
            piece.knots().multiplicity_of(k),
            p,
            "the corner kept at {centre}"
        );
        let moved = piece
            .point_at(lo, T)
            .unwrap()
            .distance(corner.point_at(lo, T).unwrap());
        assert!(
            moved <= 0.5 * T.confusion(),
            "{centre}: the end moved {moved:e}"
        );
    }
}

/// The reviewer's ring: `n` jittered poles about `centre`, radius 10,
/// wrapped `p` times over uniform knots, each pole's weight from
/// `weights`.
fn ring(p: usize, centre: f64, weights: &dyn Fn(usize) -> f64) -> (Vec<f64>, Vec<Weighted<Point>>) {
    let n = 12;
    let poles: Vec<Point> = (0..n)
        .map(|i| {
            let a = i as f64 * std::f64::consts::TAU / n as f64;
            let j = ((i as f64 * 78.233).sin() * 43758.5453).fract() * 0.5;
            Point::new(
                centre + 10.0 * a.cos() * (1.0 + 0.2 * j),
                centre + 10.0 * a.sin(),
                centre + 2.0 * j,
            )
        })
        .collect();
    let control = (0..n + p)
        .map(|i| Weighted::new(poles[i % n], weights(i % n), T).unwrap())
        .collect();
    ((0..=n + 2 * p).map(|i| i as f64).collect(), control)
}

/// `pole` of the ring moved by `by`, its weight kept.
fn moved(ring: &mut (Vec<f64>, Vec<Weighted<Point>>), pole: usize, by: Vector) {
    let q = ring.1[pole];
    ring.1[pole] = Weighted::new(q.point() + by, q.weight, T).unwrap();
}

/// The ring with a knot inserted at each of `at`, the curve kept.
fn narrowed(
    ring: &(Vec<f64>, Vec<Weighted<Point>>),
    p: usize,
    at: &[f64],
) -> (Vec<f64>, Vec<Weighted<Point>>) {
    let mut out = ring.clone();
    for u in at {
        let knots = KnotVector::new(out.0.clone(), p).unwrap();
        let (k, c) = bspline::insert_knot(&knots, &out.1, *u, 1, T).unwrap();
        out = (k.knots().to_vec(), c);
    }
    out
}

/// The ring's two ends, as an open spline over the same data: the jump in
/// position and the angle between the tangents.
fn ends(ring: &(Vec<f64>, Vec<Weighted<Point>>), p: usize) -> (f64, f64) {
    let open = BSplineCurve::rational(KnotVector::new(ring.0.clone(), p).unwrap(), ring.1.clone())
        .unwrap();
    let (a, b) = open.domain();
    let (s, e) = (
        open.derivatives_at(a, 1, T).unwrap(),
        open.derivatives_at(b, 1, T).unwrap(),
    );
    let angle = s[1].cross(e[1]).magnitude().atan2(s[1].dot(e[1]));
    ((s[0] - e[0]).magnitude(), angle)
}

fn built(ring: &(Vec<f64>, Vec<Weighted<Point>>), p: usize) -> Result<BSplineCurve, String> {
    BSplineCurve::periodic_from_parts(
        KnotVector::new(ring.0.clone(), p).unwrap(),
        ring.1.clone(),
        T,
    )
    .map_err(|e| e.to_string())
}

/// The reviewed seams. Rings smooth across their seam, with a span of
/// 1e-6 or 1e-9 beside it on one side or both, are taken near the origin
/// and a thousand out, and a million out may be refused, their controls' own
/// rounding tearing them past the confusion. The same rings torn are refused by name: in position by
/// 1.6e-6 or more with weights a thousand apart, where the weights' spread let
/// such a tear through; and kinked by a degree or more beside narrow
/// spans, where the narrow width let kinks of up to 111 degrees through.
#[test]
fn a_seam_beside_narrow_spans_takes_smooth_rings_and_refuses_tears_and_kinks() {
    let even = |_: usize| 1.0;
    for p in [2, 3, 5] {
        for centre in [0.0, 1e3, 1e6] {
            for w in [1e-6, 1e-9] {
                let base = ring(p, centre, &even);
                let (a, b) = (p as f64, (12 + p) as f64);
                for at in [vec![a + w], vec![a + w, b - w]] {
                    let label = format!("p {p} centre {centre} w {w:e} at {at:?}");
                    let smooth = narrowed(&base, p, &at);
                    // A million out, the inserted knot's controls round by
                    // enough to tear the ring past the confusion.
                    match built(&smooth, p) {
                        Ok(_) => {}
                        Err(e) => assert!(
                            centre >= 1e6 && e.contains("tears at its seam"),
                            "{label}: {e}"
                        ),
                    }
                    // A kink: two trailing copies moved apart along x, the
                    // position at the end kept to first order.
                    let mut kinked = base.clone();
                    moved(&mut kinked, 12, Vector::new(-0.5, 0.0, 0.0));
                    moved(&mut kinked, 12 + p - 1, Vector::new(0.5, 0.0, 0.0));
                    let kinked = narrowed(&kinked, p, &at);
                    let (_, angle) = ends(&kinked, p);
                    assert!(angle > 1e-3, "{label}: the kink is {angle:e}");
                    let err = built(&kinked, p).unwrap_err();
                    assert!(err.contains("tears at its seam"), "{label}: {err}");
                }
            }
        }
    }
    for (p, centre, light, heavy) in [(2, 1e4, 1.0, 1e3), (3, 1e4, 1.0, 1e3), (3, 1e6, 1e-3, 1e4)] {
        let weights = move |i: usize| if i == p { heavy } else { light };
        let mut torn = ring(p, centre, &weights);
        moved(&mut torn, 12, Vector::new(1e-5, 0.0, 0.0));
        let (jump, _) = ends(&torn, p);
        assert!(jump >= 1.6e-6, "{p} {centre}: the tear is {jump:e}");
        let err = built(&torn, p).unwrap_err();
        assert!(err.contains("tears at its seam"), "{p} {centre}: {err}");
    }
}
