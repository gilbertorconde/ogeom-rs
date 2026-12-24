//! A spline's piece over a range is the spline there, in position and in
//! every derivative, with both its ends clamped, whatever the spline's own
//! knots: clamped, unclamped, repeated, rational, of high degree, shifted
//! far from zero, or periodic and cut across its seam. A periodic spline is
//! taken only where its last piece ends as its first begins, and the
//! operations that cannot keep it periodic say so by dropping the flag.
//!
//! The oracles are closed forms. A polynomial curve of degree at most `p`
//! is a B-spline over any knot vector, its control point `i` the blossom of
//! the polynomial at the knots `i + 1 ..= i + p`; a uniform periodic cubic
//! is the uniform cubic basis matrix over each span.
#![allow(clippy::unwrap_used, reason = "test code")]
#![allow(
    clippy::cast_precision_loss,
    clippy::cast_possible_truncation,
    clippy::cast_possible_wrap,
    clippy::cast_sign_loss,
    reason = "test code: degrees, orders and indices of a few dozen"
)]

use ogeom_core::Tolerances;
use ogeom_geom::{BSplineCurve, Continuity, Curve, Curve3d as _, TrimmedCurve};
use ogeom_math::{KnotVector, Point, Vector, Weighted, bspline};

const T: Tolerances = Tolerances::millimetres();

/// A polynomial in `s = t - centre`, one coefficient list per coordinate,
/// the homogeneous numerator over `weight` where that is not one.
struct Poly {
    centre: f64,
    xyz: [Vec<f64>; 3],
    weight: Vec<f64>,
}

impl Poly {
    fn polynomial(centre: f64, xyz: [Vec<f64>; 3]) -> Self {
        Self {
            centre,
            xyz,
            weight: vec![1.0],
        }
    }

    /// The `k`th derivative of one coefficient list at `s`.
    fn d(c: &[f64], s: f64, k: usize) -> f64 {
        let mut total = 0.0;
        for (m, a) in c.iter().enumerate().skip(k) {
            let falling: f64 = (m - k + 1..=m).map(|j| j as f64).product();
            total += a * falling * s.powi(i32::try_from(m - k).unwrap());
        }
        total
    }

    /// Derivatives `0..=n` of the curve at `t`, by Leibniz's rule on the
    /// quotient of the closed-form numerator and weight.
    fn jet(&self, t: f64, n: usize) -> Vec<Vector> {
        let s = t - self.centre;
        let a: Vec<Vector> = (0..=n)
            .map(|k| {
                Vector::new(
                    Self::d(&self.xyz[0], s, k),
                    Self::d(&self.xyz[1], s, k),
                    Self::d(&self.xyz[2], s, k),
                )
            })
            .collect();
        let w: Vec<f64> = (0..=n).map(|k| Self::d(&self.weight, s, k)).collect();
        let mut c: Vec<Vector> = Vec::with_capacity(n + 1);
        for k in 0..=n {
            let mut v = a[k];
            for i in 1..=k {
                v -= c[k - i] * (binomial(k, i) * w[i]);
            }
            c.push(v / w[0]);
        }
        c
    }

    /// The B-spline over `knots` that is this polynomial curve exactly.
    fn spline(&self, knots: &[f64], p: usize) -> BSplineCurve {
        let count = knots.len() - p - 1;
        let blossom = |c: &[f64], i: usize| -> f64 {
            let args: Vec<f64> = knots[i + 1..=i + p]
                .iter()
                .map(|k| k - self.centre)
                .collect();
            // The elementary symmetric polynomials of the arguments.
            let mut e = vec![0.0; p + 1];
            e[0] = 1.0;
            for x in &args {
                for m in (1..=p).rev() {
                    e[m] += e[m - 1] * x;
                }
            }
            c.iter()
                .enumerate()
                .map(|(m, a)| a * e[m] / binomial(p, m))
                .sum()
        };
        let control: Vec<Weighted<Point>> = (0..count)
            .map(|i| Weighted {
                scaled: Point::new(
                    blossom(&self.xyz[0], i),
                    blossom(&self.xyz[1], i),
                    blossom(&self.xyz[2], i),
                ),
                weight: blossom(&self.weight, i),
            })
            .collect();
        BSplineCurve::rational(KnotVector::new(knots.to_vec(), p).unwrap(), control).unwrap()
    }
}

fn binomial(n: usize, k: usize) -> f64 {
    (1..=k).map(|j| (n + 1 - j) as f64 / j as f64).product()
}

/// Every order through the degree of `piece` agrees with `oracle` over
/// `range`, the domain is the range exactly, both ends are clamped and the
/// end controls are the end points.
///
/// Order `k` is held to `1e-12 (2p)^k` of its largest size over the range,
/// the rounding of the convex combinations, plus `64` units in the last
/// place of the curve's size times `(p / w)^k` in a span of width `w`: a
/// pole rounded in its last place, read through a span's width. At a knot
/// the order `p` is one side's, so there only orders below it compare.
fn agrees(piece: &BSplineCurve, range: (f64, f64), oracle: &dyn Fn(f64, usize) -> Vec<Vector>) {
    let p = piece.degree();
    let k = piece.knots().knots();
    assert!(!piece.is_periodic(), "a piece is never periodic");
    assert_eq!(piece.knots().domain(), range, "the piece's domain");
    assert!(
        k[..=p].iter().all(|x| *x == range.0) && k[k.len() - p - 1..].iter().all(|x| *x == range.1),
        "both ends clamped: {k:?}"
    );
    let knots: Vec<f64> = piece
        .knots()
        .distinct()
        .into_iter()
        .map(|(x, _)| x)
        .collect();
    let mut at: Vec<(f64, bool)> = (1..40)
        .map(|i| (range.0 + (range.1 - range.0) * f64::from(i) / 40.0, false))
        .collect();
    at.extend(knots.iter().map(|x| (*x, true)));
    for w in knots.windows(2) {
        at.push((f64::midpoint(w[0], w[1]), false));
    }
    let truth: Vec<Vec<Vector>> = at.iter().map(|(t, _)| oracle(*t, p)).collect();
    let size: Vec<f64> = (0..=p)
        .map(|o| {
            truth
                .iter()
                .fold(1e-300_f64, |m, d| m.max(d[o].magnitude()))
        })
        .collect();
    let rounding = 64.0 * f64::EPSILON * size[0];
    for ((t, on_knot), want) in at.iter().zip(&truth) {
        let got = piece.derivatives_at(*t, p, T).unwrap();
        let i = knots.partition_point(|x| x <= t).clamp(1, knots.len() - 1);
        let width = knots[i] - knots[i - 1];
        let orders = if *on_knot { p } else { p + 1 };
        for o in 0..orders {
            let gap = (got[o] - want[o]).magnitude();
            let allowed = 1e-12 * (2.0 * p as f64).powi(o as i32) * size[o]
                + rounding * (p as f64 / width).powi(o as i32);
            assert!(
                gap <= allowed,
                "order {o} at {t}: {:?} against {:?}, {gap:e} off past {allowed:e}",
                got[o],
                want[o]
            );
        }
    }
    let ends = [range.0, range.1].map(|t| oracle(t, 0)[0]);
    let poles = piece.control_points();
    let first = poles[0].point().to_vector();
    let last = poles[poles.len() - 1].point().to_vector();
    assert!((first - ends[0]).magnitude() <= rounding, "first pole");
    assert!((last - ends[1]).magnitude() <= rounding, "last pole");
}

/// The source's own derivatives as the oracle.
fn source(curve: &BSplineCurve) -> impl Fn(f64, usize) -> Vec<Vector> + '_ {
    move |t, n| curve.derivatives_at(t, n, T).unwrap()
}

fn cubic_poly(centre: f64) -> Poly {
    Poly::polynomial(
        centre,
        [
            vec![1.0, 2.0, -0.5, 0.25],
            vec![-3.0, 0.5, 1.0, -0.125],
            vec![0.5, -1.0, 0.0, 0.0625],
        ],
    )
}

#[test]
fn a_clamped_spline_cut_anywhere_is_its_own_closed_form_there() {
    let poly = cubic_poly(0.0);
    let knots = [0.0, 0.0, 0.0, 0.0, 1.0, 2.5, 3.0, 4.0, 4.0, 4.0, 4.0];
    let spline = poly.spline(&knots, 3);
    for range in [
        (0.0, 1.0),
        (3.0, 4.0),
        (0.3, 3.7),
        (1.0, 2.5),
        (0.0, 4.0),
        (2.6, 2.7),
    ] {
        agrees(&spline.segment(range, T).unwrap(), range, &|t, n| {
            poly.jet(t, n)
        });
    }
}

/// The issue's unclamped knots: the last span's piece is one Bézier
/// segment, its poles the Bernstein form of the span.
#[test]
fn an_unclamped_spline_cut_at_its_last_span_is_that_spans_bezier_segment() {
    let poly = Poly::polynomial(
        0.0,
        [
            vec![0.0, 1.0, -2.0, 0.5, 0.125],
            vec![1.0, 0.0, 0.5, -0.25, 0.0625],
            vec![0.0, 0.0, 0.0, 0.0, 1.0],
        ],
    );
    let knots = [0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 5.0, 5.0, 5.0, 5.0];
    let spline = poly.spline(&knots, 4);
    let piece = spline.segment((4.0, 5.0), T).unwrap();
    assert_eq!(piece.control_points().len(), 5, "one Bézier segment");
    agrees(&piece, (4.0, 5.0), &|t, n| poly.jet(t, n));
    // Its first derivative at the start read off the first two poles.
    let poles = piece.control_points();
    let d1 = (poles[1].point() - poles[0].point()) * 4.0;
    assert!((d1 - poly.jet(4.0, 1)[1]).magnitude() < 1e-11);
    // Unclamped at both ends, every span and the whole.
    let open = [0.0, 0.5, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 7.5, 8.0];
    let spline = poly.spline(&open, 4);
    let (a, b) = spline.domain();
    assert_eq!((a, b), (3.0, 5.0));
    for range in [(3.0, 4.0), (4.0, 5.0), (3.0, 5.0), (3.25, 4.75)] {
        agrees(&spline.segment(range, T).unwrap(), range, &|t, n| {
            poly.jet(t, n)
        });
    }
}

#[test]
fn a_spline_with_repeated_knots_cuts_at_and_across_them() {
    let poly = cubic_poly(1.0);
    let knots = [
        0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0, 3.0, 3.0, 3.0, 3.0,
    ];
    let spline = poly.spline(&knots, 3);
    for range in [(1.0, 2.0), (0.5, 2.0), (1.0, 2.5), (2.0, 3.0), (0.0, 1.0)] {
        agrees(&spline.segment(range, T).unwrap(), range, &|t, n| {
            poly.jet(t, n)
        });
    }
}

#[test]
fn a_rational_spline_cut_anywhere_is_its_own_closed_form_there() {
    let poly = Poly {
        centre: 0.5,
        xyz: [
            vec![1.0, 2.0, -0.5, 0.25],
            vec![-3.0, 0.5, 1.0, -0.125],
            vec![0.5, -1.0, 0.0, 0.0625],
        ],
        weight: vec![1.0, 0.0, 0.75],
    };
    let knots = [-1.0, 0.0, 0.5, 1.0, 1.5, 2.0, 3.0, 3.5, 4.0, 4.5, 5.0];
    let spline = poly.spline(&knots, 3);
    assert!(spline.is_rational());
    let (a, b) = spline.domain();
    assert_eq!((a, b), (1.0, 3.5));
    for range in [(a, b), (a, 1.2), (1.2, b), (1.1, 2.6)] {
        let piece = spline.segment(range, T).unwrap();
        assert!(piece.is_rational());
        agrees(&piece, range, &|t, n| poly.jet(t, n));
    }
}

#[test]
fn a_high_degree_spline_cut_at_its_first_and_last_spans_is_its_closed_form() {
    let p = 9;
    let coefficients = |seed: f64| -> Vec<f64> {
        (0..=p)
            .map(|m| (seed + m as f64).sin() / (m as f64 + 1.0))
            .collect()
    };
    let poly = Poly::polynomial(
        2.0,
        [coefficients(0.1), coefficients(1.3), coefficients(2.7)],
    );
    let knots: Vec<f64> = (0..2 * p + 6).map(|i| 0.25 * i as f64).collect();
    let spline = poly.spline(&knots, p);
    let (a, b) = spline.domain();
    let distinct: Vec<f64> = (p..=knots.len() - p - 1).map(|i| knots[i]).collect();
    for range in [
        (a, distinct[1]),
        (distinct[distinct.len() - 2], b),
        (a, b),
        (a + 0.1, b - 0.1),
    ] {
        agrees(&spline.segment(range, T).unwrap(), range, &|t, n| {
            poly.jet(t, n)
        });
    }
}

#[test]
fn a_spline_whose_knots_stand_far_from_zero_cuts_as_one_near_it() {
    let shift = 1e7;
    let poly = cubic_poly(shift);
    let knots: Vec<f64> = [0.0, 1.0, 2.0, 2.5, 4.0, 5.0, 6.0, 7.5, 8.0, 9.0]
        .iter()
        .map(|k| k + shift)
        .collect();
    let spline = poly.spline(&knots, 3);
    let (a, b) = spline.domain();
    for range in [
        (a, b),
        (a, shift + 4.5),
        (shift + 2.75, b),
        (shift + 3.0, shift + 5.5),
    ] {
        agrees(&spline.segment(range, T).unwrap(), range, &|t, n| {
            poly.jet(t, n)
        });
    }
}

/// An end within the parametric confusion past the domain is held to it;
/// one within the domain is cut where asked, however near its end.
#[test]
fn a_range_at_the_domains_ends_within_rounding_is_held_to_the_domain() {
    let poly = cubic_poly(0.0);
    let knots = [0.0, 0.5, 1.0, 2.0, 3.0, 4.0, 5.0, 5.5, 6.0];
    let spline = poly.spline(&knots, 3);
    let (a, b) = spline.domain();
    let eps = T.parametric();
    agrees(
        &spline.segment((a - 0.5 * eps, b + 0.5 * eps), T).unwrap(),
        (a, b),
        &|t, n| poly.jet(t, n),
    );
    for range in [(a + 1e-10, b), (a, b - 1e-10), (a + 1e-15, b - 1e-15)] {
        let piece = spline.segment(range, T).unwrap();
        let (lo, hi) = piece.knots().domain();
        assert!((lo - range.0).abs() <= 1e-14 && (hi - range.1).abs() <= 1e-14);
        agrees(&piece, (lo, hi), &|t, n| poly.jet(t, n));
    }
    assert!(spline.segment((a - 2.0 * eps, b), T).is_err());
    assert!(spline.segment((a, a + 0.5 * eps), T).is_err());
}

/// The uniform periodic cubic over integer knots moved by `centre`, from
/// its wrapped controls: the cubic basis matrix over each span.
fn uniform_cubic(q: &[Point], centre: f64) -> impl Fn(f64, usize) -> Vec<Vector> + '_ {
    let n = q.len() - 3;
    move |t, order| {
        let (a, period) = (centre + 3.0, n as f64);
        let u = (t - a).rem_euclid(period);
        let j = (u.floor() as usize).min(n - 1);
        let s = u - j as f64;
        let basis: [[f64; 4]; 4] = [
            [
                (1.0 - s).powi(3) / 6.0,
                (3.0 * s.powi(3) - 6.0 * s * s + 4.0) / 6.0,
                (-3.0 * s.powi(3) + 3.0 * s * s + 3.0 * s + 1.0) / 6.0,
                s.powi(3) / 6.0,
            ],
            [
                -(1.0 - s).powi(2) / 2.0,
                1.5 * s * s - 2.0 * s,
                -1.5 * s * s + s + 0.5,
                s * s / 2.0,
            ],
            [1.0 - s, 3.0 * s - 2.0, -3.0 * s + 1.0, s],
            [-1.0, 3.0, -3.0, 1.0],
        ];
        (0..=order)
            .map(|k| {
                if k > 3 {
                    return Vector::ZERO;
                }
                (0..4).fold(Vector::ZERO, |v, r| v + q[j + r].to_vector() * basis[k][r])
            })
            .collect()
    }
}

fn ring() -> Vec<Point> {
    vec![
        Point::new(0.0, 0.0, 0.0),
        Point::new(3.0, -0.5, 0.25),
        Point::new(6.0, 1.0, -0.5),
        Point::new(6.5, 4.0, 0.0),
        Point::new(3.0, 6.0, 1.0),
        Point::new(-0.5, 3.5, 0.5),
    ]
}

fn wrapped(ring: &[Point], degree: usize) -> Vec<Point> {
    (0..ring.len() + degree)
        .map(|i| ring[i % ring.len()])
        .collect()
}

/// The issue's examples and more: a periodic cubic cut across its seam,
/// over one whole period from anywhere, whole turns off its domain, and
/// within rounding of the seam.
#[test]
fn a_periodic_spline_cut_across_its_seam_is_its_closed_form_there() {
    let ring = ring();
    let spline = BSplineCurve::periodic(&ring, 3, T).unwrap();
    let q = wrapped(&ring, 3);
    let oracle = uniform_cubic(&q, 0.0);
    assert_eq!(spline.domain(), (3.0, 9.0));
    for range in [
        (7.0, 9.5),
        (8.5, 9.0),
        (3.0, 9.0),
        (5.25, 11.25),
        (4.0, 10.0),
        (8.0, 12.5),
        (3.0 - 6.0 * 3.0 + 0.4, 3.0 - 6.0 * 3.0 + 5.9),
        (3.0 + 6.0 * 5.0 + 4.5, 3.0 + 6.0 * 5.0 + 8.0),
        (3.0 + 6e3 + 1.0, 3.0 + 6e3 + 6.5),
        (8.9999999999, 9.3),
        (6.6, 12.6000000005),
        (2.9999999999, 3.5),
    ] {
        let piece = spline.segment(range, T).unwrap();
        agrees(&piece, range, &oracle);
        // The piece's ends are the curve's at the range's own ends.
        let ends = [range.0, range.1].map(|t| spline.point_at(t, T).unwrap());
        assert!(piece.start(T).unwrap().distance(ends[0]) < 1e-12);
        assert!(piece.end(T).unwrap().distance(ends[1]) < 1e-12);
    }
    assert!(
        spline
            .segment((4.0, 10.0 + 2.0 * T.parametric()), T)
            .is_err()
    );
}

/// The issue's two examples on a domain `(0, 6)`, the piece's ends on the
/// curve at the range's ends to rounding, not a parametric rounding off.
#[test]
fn a_periodic_piece_cut_within_rounding_of_its_seam_ends_on_the_curve() {
    let ring = ring();
    let q = wrapped(&ring, 3);
    let knots: Vec<f64> = (0..q.len() + 4).map(|i| i as f64 - 3.0).collect();
    let control = q
        .iter()
        .map(|p| Weighted::new(*p, 1.0, T).unwrap())
        .collect();
    let spline =
        BSplineCurve::periodic_from_parts(KnotVector::new(knots, 3).unwrap(), control, T).unwrap();
    assert_eq!(spline.domain(), (0.0, 6.0));
    let oracle = uniform_cubic(&q, -3.0);
    for range in [(5.999_999_999_9, 6.3), (3.6, 9.600_000_000_5)] {
        let piece = spline.segment(range, T).unwrap();
        agrees(&piece, range, &oracle);
        for t in [range.0, range.1] {
            let gap = piece
                .point_at(t, T)
                .unwrap()
                .distance(spline.point_at(t, T).unwrap());
            assert!(gap <= 1e-13, "{t}: {gap:e}");
        }
    }
}

#[test]
fn a_periodic_spline_whose_knots_stand_far_from_zero_cuts_across_its_seam() {
    let ring = ring();
    let q = wrapped(&ring, 3);
    let shift = 1e7;
    let knots: Vec<f64> = (0..q.len() + 4).map(|i| i as f64 + shift).collect();
    let control = q
        .iter()
        .map(|p| Weighted::new(*p, 1.0, T).unwrap())
        .collect();
    let spline =
        BSplineCurve::periodic_from_parts(KnotVector::new(knots, 3).unwrap(), control, T).unwrap();
    let oracle = uniform_cubic(&q, shift);
    let (a, b) = spline.domain();
    for range in [(b - 1.5, b + 2.0), (a + 0.5, b + 0.5), (b + 6.25, b + 9.0)] {
        agrees(&spline.segment(range, T).unwrap(), range, &oracle);
    }
}

/// The issue's degree-4 ring over span `(4, 5)`, read as a Bézier piece.
#[test]
fn a_periodic_quartic_cut_at_its_first_span_is_that_spans_bezier_segment() {
    let ring = [
        Point::new(0.0, 0.0, 0.0),
        Point::new(12.0, 24.0, 0.0),
        Point::new(28.0, 120.0, 0.0),
        Point::new(56.0, 432.0, 0.0),
        Point::new(216.0, 3120.0, 0.0),
        Point::new(-50.0, 200.0, 0.0),
    ];
    let spline = BSplineCurve::periodic(&ring, 4, T).unwrap();
    let piece = spline.segment((4.0, 5.0), T).unwrap();
    assert_eq!(piece.control_points().len(), 5);
    agrees(&piece, (4.0, 5.0), &source(&spline));
    let (a, b) = spline.domain();
    for range in [(b - 0.5, b + 0.5), (a, b), (a + 2.5, b + 2.5)] {
        agrees(&spline.segment(range, T).unwrap(), range, &source(&spline));
    }
}

/// A trim of a periodic spline across its seam, as the issue gives it,
/// cut and converted.
#[test]
fn a_trim_across_a_periodic_seam_cuts_and_converts() {
    let ring: Vec<Point> = ring().into_iter().take(5).collect();
    let spline = BSplineCurve::periodic(&ring, 3, T).unwrap();
    assert_eq!(spline.domain(), (3.0, 8.0));
    let q = wrapped(&ring, 3);
    let oracle = uniform_cubic(&q, 0.0);
    agrees(&spline.segment((7.0, 9.5), T).unwrap(), (7.0, 9.5), &oracle);
    let trim = Curve::Trimmed(Box::new(
        TrimmedCurve::new(spline.clone().into(), 7.0, 9.5, T).unwrap(),
    ));
    let converted = trim.to_bspline(T).unwrap();
    let (lo, hi) = converted.domain();
    for i in 0..=20 {
        let s = f64::from(i) / 20.0;
        let want = oracle(7.0 + 2.5 * s, 0)[0];
        let got = converted
            .point_at(lo + (hi - lo) * s, T)
            .unwrap()
            .to_vector();
        assert!((got - want).magnitude() < 1e-12);
    }
}

/// A degree-3 ring over uneven knots, its knots before the domain moved
/// `tear` off the period's and all of them `shift` along.
fn torn(tear: f64, shift: f64) -> ogeom_core::OgeomResult<BSplineCurve> {
    let ring = ring();
    let inner = [0.0, 0.5, 2.0, 2.2, 4.0, 5.5, 6.0];
    let mut knots = vec![inner[3] - 6.0, inner[4] - 6.0, inner[5] - 6.0 + tear];
    knots.extend_from_slice(&inner);
    knots.extend([inner[1] + 6.0, inner[2] + 6.0, inner[3] + 6.0]);
    let knots = knots.iter().map(|k| k + shift).collect();
    let control = wrapped(&ring, 3)
        .into_iter()
        .map(|p| Weighted::new(p, 1.0, T).unwrap())
        .collect();
    BSplineCurve::periodic_from_parts(KnotVector::new(knots, 3)?, control, T)
}

#[test]
fn a_periodic_spline_that_tears_at_its_seam_is_refused_by_name() {
    for shift in [0.0, 1e7] {
        torn(0.0, shift).unwrap();
        for tear in [1e-2, 1e-4] {
            let err = torn(tear, shift).unwrap_err().to_string();
            assert!(err.contains("tears at its seam"), "{err}");
        }
    }
    // Poles that do not close the ring tear in position.
    let mut poles = wrapped(&ring(), 3);
    let last = poles.len() - 1;
    poles[last] += Vector::new(0.0, 1e-3, 0.0);
    let control = poles
        .iter()
        .map(|p| Weighted::new(*p, 1.0, T).unwrap())
        .collect();
    let knots: Vec<f64> = (0..poles.len() + 4).map(|i| i as f64).collect();
    let err = BSplineCurve::periodic_from_parts(KnotVector::new(knots, 3).unwrap(), control, T)
        .unwrap_err()
        .to_string();
    assert!(err.contains("tears at its seam"), "{err}");
}

/// A knot inserted beside the seam stops the knots and the poles repeating
/// a period on, and leaves the curve whole: it is still taken.
#[test]
fn a_spline_smooth_across_its_seam_is_taken_though_its_knots_do_not_repeat() {
    let spline = BSplineCurve::periodic(&ring(), 3, T).unwrap();
    let (a, b) = spline.domain();
    let (knots, control) =
        bspline::insert_knot(spline.knots(), spline.control_points(), a + 0.25, 1, T).unwrap();
    let refined = BSplineCurve::periodic_from_parts(knots, control, T).unwrap();
    assert!(refined.is_periodic());
    for i in 0..=48 {
        let t = a - 3.0 + 12.0 * f64::from(i) / 48.0;
        let (x, y) = (
            refined.point_at(t, T).unwrap(),
            spline.point_at(t, T).unwrap(),
        );
        assert!(x.distance(y) < 1e-12, "{t}");
    }
    agrees(
        &refined.segment((b - 1.0, b + 1.0), T).unwrap(),
        (b - 1.0, b + 1.0),
        &source(&spline),
    );
}

/// The seam is a knot of the periodic curve: doubled there, the curve
/// reports what the doubled knot leaves it.
#[test]
fn a_periodic_curves_continuity_counts_its_seam_knot() {
    let spline = BSplineCurve::periodic(&ring(), 3, T).unwrap();
    assert_eq!(spline.continuity(), Continuity::C2);
    let (a, _) = spline.domain();
    let (knots, control) =
        bspline::insert_knot(spline.knots(), spline.control_points(), a, 1, T).unwrap();
    let doubled = BSplineCurve::periodic_from_parts(knots, control, T).unwrap();
    assert_eq!(doubled.continuity(), Continuity::C1);
}

/// Knot insertion, elevation and splitting cannot keep the wrap: each
/// comes back as the period over the domain, no longer periodic.
#[test]
fn a_periodic_splines_refinements_are_its_period_and_say_so() {
    let spline = BSplineCurve::periodic(&ring(), 3, T).unwrap();
    let (a, b) = spline.domain();
    let inserted = spline.with_knot_inserted(a + 0.25, 2, T).unwrap();
    let elevated = spline.elevated(T).unwrap();
    let (left, right) = spline.split_at(a + 2.5, T).unwrap();
    for c in [&inserted, &elevated, &left, &right] {
        assert!(!c.is_periodic());
    }
    assert_eq!(left.domain(), (a, a + 2.5));
    assert_eq!(right.domain(), (a + 2.5, b));
    // A parameter a period on is not wrapped: it is no parameter of the
    // domain, and both refuse it, as they do on a curve that is not
    // periodic.
    assert!(spline.with_knot_inserted(b + 6.5, 1, T).is_err());
    assert!(spline.split_at(a + 6.0 + 2.5, T).is_err());
    assert!(spline.split_at(a - 0.5, T).is_err());
    for c in [&inserted, &elevated] {
        assert_eq!(c.domain(), (a, b));
        for i in 0..=48 {
            let t = a + (b - a) * f64::from(i) / 48.0;
            let (x, y) = (c.point_at(t, T).unwrap(), spline.point_at(t, T).unwrap());
            assert!(x.distance(y) < 1e-12, "{t}");
        }
    }
}

/// The reviewed ring: six control points about `centre`, radius about 10,
/// jittered, wrapped by the degree over knots of cyclic spacing `spacing`
/// from zero, so its last span (the third spacing) is the narrow one.
fn jittered_ring(
    centre: f64,
    spacing: &[f64],
    weights: &[f64],
) -> (Vec<f64>, Vec<Weighted<Point>>) {
    let (n, p) = (6, 3);
    let ring: Vec<Weighted<Point>> = (0..n)
        .map(|i| {
            let a = i as f64 * std::f64::consts::TAU / n as f64;
            let j = ((i as f64 * 12.9898 + 7.0).sin() * 43758.5453).fract();
            let q = Point::new(
                centre + 10.0 * a.cos() * (1.0 + 0.3 * j),
                centre + 10.0 * a.sin(),
                2.0 * j,
            );
            Weighted::new(q, weights[i % weights.len()], T).unwrap()
        })
        .collect();
    let mut knots = vec![0.0];
    for i in 0..n + 2 * p {
        knots.push(knots[i] + spacing[i % spacing.len()]);
    }
    let mut control = ring.clone();
    control.extend_from_slice(&ring[..p]);
    (knots, control)
}

/// The curve at `t` as the polynomial of knot span `span`, by the
/// Cox-de Boor recurrence over that span's own knots: either side of a
/// seam, independently of the kernel's evaluator.
fn on_span(knots: &[f64], control: &[Weighted<Point>], p: usize, span: usize, t: f64) -> Point {
    let mut basis = vec![0.0; p + 1];
    let (mut left, mut right) = (vec![0.0; p + 1], vec![0.0; p + 1]);
    basis[0] = 1.0;
    for j in 1..=p {
        left[j] = t - knots[span + 1 - j];
        right[j] = knots[span + j] - t;
        let mut saved = 0.0;
        for r in 0..j {
            let temp = basis[r] / (right[r + 1] + left[j - r]);
            basis[r] = saved + right[r + 1] * temp;
            saved = left[j - r] * temp;
        }
        basis[j] = saved;
    }
    let (mut x, mut weight) = (Vector::new(0.0, 0.0, 0.0), 0.0);
    for (r, b) in basis.iter().enumerate() {
        let c = control[span - p + r];
        x += c.scaled.to_vector() * *b;
        weight += c.weight * b;
    }
    Point::ORIGIN + x / weight
}

/// How far the last span's polynomial at the domain's end stands from the
/// first span's at its start: the position tear, by [`on_span`].
fn position_tear(knots: &[f64], control: &[Weighted<Point>], p: usize) -> f64 {
    let n = control.len();
    let (a, b) = (knots[p], knots[n]);
    on_span(knots, control, p, n - 1, b).distance(on_span(knots, control, p, p, a))
}

/// The reviewed rings: centres 0, 1000 and 1e4, a span beside the seam of
/// 1e-3 down to 1e-6 next to spans of 1, polynomial and rational. A ring
/// smooth across its seam is taken, however narrow the span beside it: its
/// two ends are read from the controls that reach the seam, whose rounding
/// a single narrow span does not inflate. The same ring torn by 1e-6 in one
/// control point, one knot past the domain or one weight is refused
/// wherever that tears it in position by more than the confusion, by the
/// independent evaluator, and taken wherever it does not tear it by even
/// the confusion's half.
#[test]
fn a_ring_with_a_narrow_span_at_its_seam_is_taken_and_torn_ones_are_refused() {
    let p = 3;
    let mut refused = 0;
    for weights in [&[1.0][..], &[1.0, 0.5][..]] {
        for centre in [0.0, 1000.0, 1e4] {
            for narrow in [1e-3, 1e-4, 1e-5, 1e-6] {
                let spacing = [1.0, 1.0, narrow, 1.0, 1.0, 1.0];
                let (knots, control) = jittered_ring(centre, &spacing, weights);
                let label = format!("centre {centre} narrow {narrow:e} weights {weights:?}");
                let whole = BSplineCurve::periodic_from_parts(
                    KnotVector::new(knots.clone(), p).unwrap(),
                    control.clone(),
                    T,
                );
                assert!(whole.is_ok(), "{label}: {:?}", whole.err());
                let n = control.len();
                let mut tears = Vec::new();
                // The trailing copy of a control point the last span reads
                // most, moved; the knot after the domain's end, moved; the
                // same copy's weight, changed.
                let mut moved = control.clone();
                moved[n - 2].scaled =
                    moved[n - 2].scaled + Vector::new(1e-6, 0.0, 0.0) * moved[n - 2].weight;
                tears.push(("pole", knots.clone(), moved));
                let mut shifted = knots.clone();
                shifted[n + 1] += 1e-6;
                tears.push(("knot", shifted, control.clone()));
                let mut heavier = control.clone();
                let q = heavier[n - 2].point();
                heavier[n - 2] = Weighted::new(q, heavier[n - 2].weight * (1.0 + 1e-6), T).unwrap();
                tears.push(("weight", knots.clone(), heavier));
                for (what, k, c) in tears {
                    let jump = position_tear(&k, &c, p);
                    let built =
                        BSplineCurve::periodic_from_parts(KnotVector::new(k, p).unwrap(), c, T);
                    if jump > 2.0 * T.confusion() {
                        let err = built.err().map(|e| e.to_string()).unwrap_or_default();
                        assert!(
                            err.contains("tears at its seam"),
                            "{label} {what} {jump:e}: {err}"
                        );
                        refused += 1;
                    } else if jump < 0.5 * T.confusion() && what != "knot" {
                        assert!(built.is_ok(), "{label} {what} {jump:e}");
                    }
                }
            }
        }
    }
    assert!(refused >= 24, "{refused} torn rings refused");
}

/// An unclamped cubic whose knots stand at 1e7, in steps of 0.01 with
/// every fifth 1e-6, cut from `n` units in the last place below a knot,
/// and to `n` past another, `n` from 0 to 10. The piece's domain is the range exactly, it
/// evaluates at its own ends and agrees with the curve there to
/// `64 (p + 1)` units in the last place of its control points, and no span
/// of the piece is narrower than the curve's own narrowest: the gap is not
/// kept as a span. Every order agrees as [`agrees`] holds it with the
/// curve, save that within the gap it agrees with the span past the knot,
/// the curve's Taylor polynomial there, as at the knot itself.
#[test]
fn a_spline_cut_just_short_of_a_knot_far_from_zero_keeps_its_range_and_no_sliver() {
    let p = 3;
    let mut knots = Vec::new();
    let mut x = 1e7;
    for i in 0..20 {
        knots.push(x);
        x += if i % 5 == 2 { 1e-6 } else { 0.01 };
    }
    let count = knots.len() - p - 1;
    let control: Vec<Point> = (0..count)
        .map(|i| {
            let a = i as f64 * 0.9;
            Point::new(10.0 * a.cos(), 10.0 * a.sin(), (i % 3) as f64)
        })
        .collect();
    let size = control
        .iter()
        .map(|q| q.to_vector().magnitude())
        .fold(0.0, f64::max);
    let spline = BSplineCurve::new(KnotVector::new(knots.clone(), p).unwrap(), control, T).unwrap();
    let narrowest = knots
        .windows(2)
        .map(|w| w[1] - w[0])
        .fold(f64::INFINITY, f64::min);
    // `x` moved `n` units in its last place, down or up.
    let ulps = |x: f64, n: i64| f64::from_bits(x.to_bits().checked_add_signed(n).unwrap());
    // The span before the knot `k`, split out at its knots: its jet at `k`
    // is the curve's from below.
    let below = |k: usize| -> Vec<Vector> {
        let (_, (rk, rc)) =
            bspline::split(spline.knots(), spline.control_points(), knots[k - 1], T).unwrap();
        let ((bk, bc), _) = bspline::split(&rk, &rc, knots[k], T).unwrap();
        bspline::rational_derivatives(&bk, &bc, knots[k], p, T)
            .unwrap()
            .into_iter()
            .map(Point::to_vector)
            .collect()
    };
    // Each case: the gap in units in the last place, the range, the knot
    // the gap stands beside, and the curve's jet there on the gap's side.
    type Case = (i64, (f64, f64), usize, Vec<Vector>);
    let cases: Vec<Case> = (0..=10)
        .flat_map(|n| {
            [
                (
                    n,
                    (ulps(knots[6], -n), knots[9]),
                    6,
                    spline.derivatives_at(knots[6], p, T).unwrap(),
                ),
                (n, (knots[4], ulps(knots[9], n)), 9, below(9)),
            ]
        })
        .collect();
    for (n, range, at, past) in cases {
        let piece = spline.segment(range, T).unwrap();
        assert_eq!(piece.domain(), range, "{n} ulp");
        let bound = 64.0 * (p + 1) as f64 * f64::EPSILON * size;
        for t in [range.0, range.1] {
            let gap = piece
                .point_at(t, T)
                .unwrap()
                .distance(spline.point_at(t, T).unwrap());
            assert!(gap <= bound, "{n} ulp at {t}: {gap:e} past {bound:e}");
        }
        let spans: Vec<f64> = piece
            .knots()
            .distinct()
            .windows(2)
            .map(|w| w[1].0 - w[0].0)
            .collect();
        assert!(spans.iter().all(|w| *w >= narrowest), "{n} ulp: {spans:?}");
        let knot = knots[at];
        let oracle = |t: f64, order: usize| -> Vec<Vector> {
            let inside = if at == 6 { t >= knot } else { t <= knot };
            if inside {
                return spline.derivatives_at(t, order, T).unwrap();
            }
            (0..=order)
                .map(|j| {
                    (j..=p).fold(Vector::new(0.0, 0.0, 0.0), |sum, i| {
                        let f: f64 = (1..=i - j).map(|m| m as f64).product();
                        sum + past[i] * ((t - knot).powi((i - j) as i32) / f)
                    })
                })
                .collect()
        };
        agrees(&piece, range, &oracle);
    }
}
