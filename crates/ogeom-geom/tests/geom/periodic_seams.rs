//! Periodic rings judged at their seams: a ring that repeats a period is
//! taken however dense, however far from the origin and however far its
//! knots stand from zero, and one kinked at its seam under weights spread
//! far apart is refused.
//!
//! The oracle for the kink is the evaluator: the ring's two ends read as an
//! open spline over the same data, the angle between their tangents.
#![allow(clippy::unwrap_used, reason = "test code")]
#![allow(
    clippy::cast_precision_loss,
    reason = "test code: degrees and indices of a few thousand"
)]

use ogeom_core::Tolerances;
use ogeom_geom::{BSplineCurve, Curve3d as _};
use ogeom_math::{KnotVector, Point, Vector, Weighted};

const T: Tolerances = Tolerances::millimetres();

/// `n` points on a circle of radius `r` about `centre`, tilted out of the
/// xy plane.
fn circle(n: usize, centre: Point, r: f64) -> Vec<Point> {
    let tilt: f64 = 0.3;
    (0..n)
        .map(|i| {
            let a = i as f64 * std::f64::consts::TAU / n as f64;
            let (x, y) = (r * a.cos(), r * a.sin());
            Point::new(
                centre.x + x,
                centre.y + y * tilt.cos(),
                centre.z + y * tilt.sin(),
            )
        })
        .collect()
}

/// A ring built periodic over integer knots, its trailing controls the
/// leading ones exactly, hundreds of controls a million out: its parts
/// read back as the ring. The seam's jets there round by far more than
/// the confusion carried over the ring's extent, so only the repetition
/// itself shows the seam whole.
#[test]
fn a_dense_ring_far_from_zero_reads_back_from_its_parts() {
    let centre = Point::new(1e6, 5e5, 2.5e5);
    for p in [2, 3, 5] {
        for n in [512, 4096] {
            for r in [1.0, 1e3] {
                let ring = BSplineCurve::periodic(&circle(n, centre, r), p, T).unwrap();
                let back = BSplineCurve::periodic_from_parts(
                    ring.knots().clone(),
                    ring.control_points().to_vec(),
                    T,
                );
                assert!(back.is_ok(), "p {p} n {n} r {r}: {:?}", back.err());
            }
        }
    }
}

/// Rings whose knots are `1e4 + i step`, each knot rounded where the
/// product and the sum are, their controls repeating exactly: smooth by
/// construction, their knot differences repeating to the knots' rounding,
/// and taken.
#[test]
fn a_ring_whose_knots_step_on_from_far_from_zero_is_taken() {
    for (p, n, r, step) in [(5, 256, 1.0, 0.01), (3, 256, 1e3, 0.1), (5, 64, 1e3, 0.01)] {
        let poles = circle(n, Point::ORIGIN, r);
        let control: Vec<Weighted<Point>> = (0..n + p)
            .map(|i| Weighted::new(poles[i % n], 1.0, T).unwrap())
            .collect();
        let knots: Vec<f64> = (0..=n + 2 * p).map(|i| 1e4 + i as f64 * step).collect();
        let built =
            BSplineCurve::periodic_from_parts(KnotVector::new(knots, p).unwrap(), control, T);
        assert!(built.is_ok(), "p {p} n {n} r {r}: {:?}", built.err());
    }
}

/// The review's generator: xorshift, uniform in `[0, 1)`.
struct Draw(u64);

impl Draw {
    fn next(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        #[allow(clippy::cast_precision_loss, reason = "53 bits")]
        let x = (self.0 >> 11) as f64 / (1_u64 << 53) as f64;
        x
    }
}

/// The review's ring: twelve controls about `centre`, radius about 10,
/// jittered, wrapped `p` times over integer knots, their weights drawn
/// from 1e-3 to 1e4.
fn heavy_ring(p: usize, centre: f64) -> (Vec<f64>, Vec<Weighted<Point>>) {
    let n = 12;
    let mut draw = Draw(12345 + p as u64);
    let weights: Vec<f64> = (0..n)
        .map(|_| 10f64.powf(-3.0 + 7.0 * draw.next()))
        .collect();
    let poles: Vec<Point> = (0..n)
        .map(|i| {
            let a = i as f64 * std::f64::consts::TAU / n as f64;
            let j = draw.next() - 0.5;
            Point::new(
                centre + 10.0 * a.cos() * (1.0 + 0.2 * j),
                centre + 10.0 * a.sin(),
                centre + 2.0 * j,
            )
        })
        .collect();
    let control = (0..n + p)
        .map(|i| Weighted::new(poles[i % n], weights[i % n], T).unwrap())
        .collect();
    ((0..=n + 2 * p).map(|i| i as f64).collect(), control)
}

/// The angle between the tangents at the two ends of the ring's data read
/// as an open spline.
fn kink(knots: &[f64], control: &[Weighted<Point>], p: usize) -> f64 {
    let open = BSplineCurve::rational(
        KnotVector::new(knots.to_vec(), p).unwrap(),
        control.to_vec(),
    )
    .unwrap();
    let (a, b) = open.domain();
    let (s, e) = (
        open.derivatives_at(a, 1, T).unwrap()[1],
        open.derivatives_at(b, 1, T).unwrap()[1],
    );
    s.cross(e).magnitude().atan2(s.dot(e))
}

/// The ring's first trailing control moved along x by 1e-12 up to 100 in
/// quarter decades. Under weights spread over seven decades a move that
/// barely tears the ring in position turns its seam by a corner: a
/// tangent jump carried over no more than one period let corners of 3e-5
/// radians through near the origin and of 2e-4 a million out. The largest
/// corner taken is at most 1e-7 radians, past the 2.3e-8 that a move within
/// the confusion, which the trailing controls' repetition allows, turns
/// these rings by.
#[test]
fn a_ring_kinked_under_weights_spread_far_apart_is_refused() {
    for p in [2, 3] {
        for centre in [0.0, 1e6] {
            let (knots, base) = heavy_ring(p, centre);
            let (mut taken, mut refused) = ((0.0_f64, 0.0), 0);
            for e in 0..=56 {
                let d = 1e-12 * 10f64.powf(f64::from(e) / 4.0);
                let mut control = base.clone();
                let q = control[12];
                control[12] =
                    Weighted::new(q.point() + Vector::new(d, 0.0, 0.0), q.weight, T).unwrap();
                let angle = kink(&knots, &control, p);
                let built = BSplineCurve::periodic_from_parts(
                    KnotVector::new(knots.clone(), p).unwrap(),
                    control,
                    T,
                );
                if built.is_ok() {
                    if angle > taken.0 {
                        taken = (angle, d);
                    }
                } else {
                    refused += 1;
                }
            }
            assert!(
                taken.0 <= 1e-7,
                "p {p} centre {centre}: a corner of {:e} taken, the control moved {:e}",
                taken.0,
                taken.1
            );
            assert!(refused > 0, "p {p} centre {centre}");
        }
    }
}
