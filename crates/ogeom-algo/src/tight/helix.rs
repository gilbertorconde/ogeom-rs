//! A helix edge's extremes along each side of its box, in closed form.
//!
//! Seen along a unit direction `e`, a helix's point at turn angle `t`
//! stands at
//!
//! `f(t) = k + rho(t) R cos(t - phi) + c t`, with `rho(t) = r + s t > 0`,
//!
//! where `R` and `phi` are the length and angle of `e` seen in the plane of
//! the helix's frame, `c` its rise along `e` per radian and `s` its taper
//! per radian. `f` never stands above the line `E(t) = rho(t) R + c t`, and
//! meets it at the peaks `t = phi + 2 pi k`. `E` runs one way along the
//! whole range, rising where `s R + c >= 0`, so no point before the last
//! peak in the range stands above that peak, and where it falls no point
//! after the first. The greatest of `f` lies within less than one turn of
//! the range's far end (or near end): between that peak and the end.
//!
//! Within that turn a helix on a drum (`s` zero) leads where
//! `sin(t - phi) = c / (r R)`, in closed form. A helix on a cone leads
//! where `f'` vanishes, isolated by halving the turn while `f'` may change
//! sign over a piece, read against a bound on `f''`; halving stops at a
//! piece whose most past its middle is within the side's rounding pad, or
//! at pieces [`DEPTH`] halvings down, and the side takes the most the piece
//! may reach.

use ogeom_core::{OgeomResult, Tolerances};
use ogeom_geom::{Curve3d as _, HelixCurve};
use ogeom_math::{Point, Transform, TransformKind, Vector};

use super::AXES;

/// How many times a turn of a helix on a cone is halved at most while a
/// piece of it may hold a turning point of `f`.
const DEPTH: u32 = 48;

/// How a helix reads along one direction: `f(t) = k + rho(t) R cos(t -
/// phi) + c t`, `rho(t) = r + s t`.
struct Reading {
    amplitude: f64,
    phase: f64,
    rise: f64,
    radius: f64,
    slope: f64,
}

impl Reading {
    fn rho(&self, t: f64) -> f64 {
        self.slope.mul_add(t, self.radius)
    }

    /// `f'(t)`.
    fn slope_at(&self, t: f64) -> f64 {
        let (sin, cos) = (t - self.phase).sin_cos();
        self.amplitude
            .mul_add(self.slope * cos - self.rho(t) * sin, self.rise)
    }
}

/// What the search along one side did: the parameters that may hold the
/// side, and how far past the best of them the curve may still reach
/// between them.
struct Side {
    candidates: Vec<f64>,
    beyond: f64,
}

/// The raw turn angles `(t0, t1)` an edge over `range` of `helix` runs
/// through.
fn raw_range(helix: &HelixCurve, range: (f64, f64)) -> (f64, f64) {
    let (d0, d1) = helix.domain();
    let (a, b) = (range.0.max(d0), range.1.min(d1));
    if helix.is_reversed() {
        (d0 + d1 - b, d0 + d1 - a)
    } else {
        (a, b)
    }
}

/// The parameters of the greatest of `reading` over `(t0, t1)`, a piece of
/// a cone's turn left unhalved once the most it may hold past its middle
/// is within `negligible`.
fn greatest(
    reading: &Reading,
    (t0, t1): (f64, f64),
    negligible: f64,
    evaluations: &mut usize,
) -> Side {
    let mut side = Side {
        candidates: vec![t0, t1],
        beyond: 0.0,
    };
    let big_r = reading.amplitude;
    if big_r <= 0.0 {
        return side;
    }
    let tau = core::f64::consts::TAU;
    let phi = reading.phase;
    // The peak that bounds every point on its far side, moved out by how
    // far rounding may have moved it, so the true peak stays inside.
    let rises = reading.slope.mul_add(big_r, reading.rise) >= 0.0;
    let peak = if rises {
        ((t1 - phi) / tau).floor().mul_add(tau, phi)
    } else {
        ((t0 - phi) / tau).ceil().mul_add(tau, phi)
    };
    let slip = 8.0 * f64::EPSILON * (peak.abs() + phi.abs() + tau);
    let (lo, hi) = if rises {
        ((peak - slip).max(t0), t1)
    } else {
        (t0, (peak + slip).min(t1))
    };
    if hi <= lo {
        return side;
    }
    side.candidates.extend([lo, hi]);
    let rho_most = reading.rho(lo).abs().max(reading.rho(hi).abs());
    // `|f''| <= R (2 |s| + rho)` over the turn.
    let bend = big_r * 2.0f64.mul_add(reading.slope.abs(), rho_most);
    if reading.slope == 0.0 {
        let sine = reading.rise / (reading.radius * big_r);
        if sine.abs() <= 1.0 {
            let base = phi + sine.asin();
            let first = ((lo - base) / tau).ceil();
            let last = ((hi - base) / tau).floor();
            let mut k = first;
            while k <= last && k < first + 3.0 {
                side.candidates.push(k.mul_add(tau, base).clamp(lo, hi));
                k += 1.0;
            }
            // The turning point found stands within rounding of the true
            // one, where `f` is flat to first order.
            let slip = 8.0 * f64::EPSILON * (base.abs() + last.abs() * tau + tau);
            side.beyond = 0.5 * bend * slip * slip;
        }
        return side;
    }
    // `f'` rounds by a few units in the last place of its largest term,
    // and by the rounding of `t - phi`, at the rate `f'` turns.
    let turn_reach = 1.0 + lo.abs().max(hi.abs()) + phi.abs();
    let rounding = 8.0
        * f64::EPSILON
        * (big_r * (reading.slope.abs() + rho_most)).mul_add(turn_reach, reading.rise.abs());
    let mut pending = vec![(lo, hi, 0u32)];
    while let Some((a, b, depth)) = pending.pop() {
        let mid = f64::midpoint(a, b);
        let half = 0.5 * (b - a);
        let at_mid = reading.slope_at(mid);
        *evaluations += 1;
        let reach = bend.mul_add(half, rounding);
        if at_mid.abs() > reach {
            // `f'` keeps its sign: `f` leads at an end of the piece.
            continue;
        }
        // At most this past `f(mid)` anywhere in the piece. Where `f'` runs
        // flat over a stretch (a flat inflection), every piece of it may
        // hold a root at every depth, so halving stops once that is no
        // more than the side is widened by already.
        let past = (at_mid.abs() + reach) * half;
        if past <= negligible || depth >= DEPTH || mid <= a || mid >= b {
            side.candidates.push(mid);
            side.beyond = side.beyond.max(past);
            continue;
        }
        pending.push((a, mid, depth + 1));
        pending.push((mid, b, depth + 1));
    }
    side
}

/// The points of `helix`, over the edge's `range` and carried by
/// `placement`, that reach each side of its box, each moved out along its
/// side by as far as rounding lets any evaluated point of the edge stand
/// past the curve; how many times it evaluated the curve or its slope.
///
/// # Errors
///
/// If the curve cannot be evaluated over `range`.
pub(super) fn extremes(
    helix: &HelixCurve,
    range: (f64, f64),
    placement: Transform,
    tol: Tolerances,
    points: &mut Vec<Point>,
) -> OgeomResult<usize> {
    let tau = core::f64::consts::TAU;
    let (d0, d1) = helix.domain();
    let (t0, t1) = raw_range(helix, range);
    let edge_parameter = |t: f64| {
        let u = if helix.is_reversed() { d0 + d1 - t } else { t };
        u.clamp(range.0, range.1)
    };
    let frame = helix.frame();
    let (x, y, z) = (
        placement.apply_vector(frame.x().vector()),
        placement.apply_vector(frame.y().vector()),
        placement.apply_vector(frame.z().vector()),
    );
    let (rise, slope) = (helix.pitch() / tau, helix.taper() / tau);
    let rho_most = slope
        .mul_add(t0, helix.radius())
        .abs()
        .max(slope.mul_add(t1, helix.radius()).abs());
    let shift = placement.apply(Point::ORIGIN).to_vector();
    let eps = f64::EPSILON;
    // How many roundings carrying a vector through the placement takes.
    let carry_roundings = match placement.kind() {
        TransformKind::Identity | TransformKind::Translation => 0.0,
        TransformKind::Scale | TransformKind::PointMirror => 2.0,
        TransformKind::Rotation | TransformKind::PlaneMirror => 4.0,
        TransformKind::Compound => 6.0,
    };
    // How many roundings, in units of the terms summed, an evaluated point
    // takes: the sine and cosine within a unit in the last place each, the
    // radius, two products and three sums in the frame, then the
    // placement's products and sums, and one more for the side's own sum.
    let point_roundings = 9.0
        + match placement.kind() {
            TransformKind::Identity => 0.0,
            TransformKind::Translation => 1.0,
            TransformKind::Scale | TransformKind::PointMirror => 2.0,
            TransformKind::Rotation | TransformKind::PlaneMirror => 4.0,
            TransformKind::Compound => 5.0,
        };
    let (fx, fy, fz) = (frame.x().vector(), frame.y().vector(), frame.z().vector());
    let mut evaluations = 0;
    for axis in AXES {
        // `|M_kj|`, the placement's linear part from world axis `j` onto
        // this side, and how far a vector reaches along this side through
        // it, term by term.
        let carried = AXES.map(|w| axis.dot(placement.apply_vector(w)).abs());
        let along = |v: Vector| -> f64 {
            AXES.iter()
                .zip(&carried)
                .map(|(w, m)| m * v.dot(*w).abs())
                .sum()
        };
        // How far rounding lets the point evaluated at `t` stand off the
        // curve along this side: a few units in the last place of the
        // terms it is summed from, in the frame and through the placement,
        // `fixed + per_turn |t|`. A backwards helix rounds the turn angle
        // it evaluates at, but by the same monotone operations that give
        // `(t0, t1)`, so that angle stays within them.
        let fixed = point_roundings
            * eps
            * (along(frame.origin().to_vector())
                + rho_most * (along(fx) + along(fy))
                + shift.dot(axis).abs());
        let per_turn = point_roundings * eps * rise.abs() * along(fz);
        for sense in [1.0, -1.0] {
            let e: Vector = axis * sense;
            let (a, b) = (e.dot(x), e.dot(y));
            let amplitude = a.hypot(b);
            // The reading is the curve's along `e` up to the rounding of
            // `a`, `b` and the rise carried through the placement.
            let da = carry_roundings * eps * (along(fx) + along(fy)) + 3.0 * eps * amplitude;
            let dc = carry_roundings * eps * rise.abs() * along(fz);
            // Each side of zero, the reading with the rounding that grows
            // with `|t|` added to its rise, so that the greatest found
            // bounds every evaluated point's reach.
            let mut pieces = Vec::with_capacity(2);
            if t0 < 0.0 {
                pieces.push(((t0, t1.min(0.0)), -per_turn));
            }
            if t1 > 0.0 || t0 >= 0.0 {
                pieces.push(((t0.max(0.0), t1), per_turn));
            }
            let mut candidates = Vec::new();
            let mut beyond = 0.0f64;
            for ((lo, hi), grows) in pieces {
                let reading = Reading {
                    amplitude,
                    phase: b.atan2(a),
                    rise: rise.mul_add(e.dot(z), grows),
                    radius: helix.radius(),
                    slope,
                };
                let mut side = greatest(&reading, (lo, hi), fixed, &mut evaluations);
                // The reading's best stands short of the curve's by at most
                // twice what the rounding of the reading moves it by
                // between the two: `rho |da|` and `|dc|` times how far
                // apart they lie, within one turn of the same end where
                // the reading's lead `s R + c` is clear of its rounding,
                // across the range where it may not be. The proof needs
                // this term. On a thin steep helix (radius 1e-3, pitch
                // 1000, one radian long) it is the larger, 8.9e-13 along z
                // against an evaluation pad of 6.4e-13, but the side's
                // best is then an end of the range, which is evaluated, and
                // the box holds every point read there without it too.
                let dc = dc + 2.0 * eps * reading.rise.abs();
                let lead = slope.mul_add(amplitude, reading.rise);
                let apart = if lead.abs() > dc + slope.abs() * da {
                    2.0 * tau
                } else {
                    hi - lo
                };
                beyond = beyond.max(side.beyond + 2.0 * rho_most * da + dc * apart);
                candidates.append(&mut side.candidates);
            }
            candidates.sort_by(f64::total_cmp);
            candidates.dedup();
            let mut best: Option<(f64, Point, f64)> = None;
            for t in candidates {
                let p = placement.apply(helix.point_at(edge_parameter(t), tol)?);
                evaluations += 1;
                let reach = p.to_vector().dot(e) + 2.0 * per_turn * t.abs();
                if best.is_none_or(|(held, _, _)| reach > held) {
                    best = Some((reach, p, t));
                }
            }
            if let Some((_, p, t)) = best {
                let out = 2.0f64.mul_add(per_turn.mul_add(t.abs(), fixed), beyond);
                points.push(p + e * out);
            }
        }
    }
    Ok(evaluations)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, reason = "test code")]

    use super::*;
    use ogeom_geom::Reversible as _;
    use ogeom_math::{Axis, Direction, Frame};

    const T: Tolerances = Tolerances::millimetres();

    fn tilted(origin: Point) -> Frame {
        let z = Direction::new(Vector::new(0.3, -0.5, 0.8), T).unwrap();
        let x = Direction::new(Vector::new(0.8, 0.6, 0.0), T).unwrap();
        Frame::new(origin, z, x, T).unwrap()
    }

    fn placements() -> [Transform; 3] {
        [
            Transform::IDENTITY,
            Transform::rotation(
                Axis {
                    location: Point::new(1.0, -2.0, 3.0),
                    direction: Direction::new(Vector::new(-0.2, 0.9, 0.4), T).unwrap(),
                },
                1.3,
            ),
            Transform::scaling(Point::new(2.0, 0.0, 1.0), -1.7, T).unwrap(),
        ]
    }

    /// The six sides `[x, -x, y, -y, z, -z]` of the box of `points`.
    fn sides(points: &[Point]) -> [f64; 6] {
        let mut out = [f64::NEG_INFINITY; 6];
        for p in points {
            for (k, s) in [p.x, -p.x, p.y, -p.y, p.z, -p.z].into_iter().enumerate() {
                out[k] = out[k].max(s);
            }
        }
        out
    }

    /// A helix on a drum, seen along each side: the greatest of its ends
    /// and of every turning point of the range, each from its own sine
    /// equation, turn by turn; and the ends and where each side leads.
    fn drum_oracle(
        helix: &HelixCurve,
        range: (f64, f64),
        placement: Transform,
    ) -> ([f64; 6], Vec<f64>) {
        let (d0, d1) = helix.domain();
        let (t0, t1) = raw_range(helix, range);
        let frame = helix.frame();
        let tau = core::f64::consts::TAU;
        let mut parameters = vec![range.0, range.1];
        let mut out = [f64::NEG_INFINITY; 6];
        for k in 0..6 {
            let e = AXES[k / 2] * if k % 2 == 0 { 1.0 } else { -1.0 };
            let (a, b) = (
                e.dot(placement.apply_vector(frame.x().vector())),
                e.dot(placement.apply_vector(frame.y().vector())),
            );
            let c = helix.pitch() / tau * e.dot(placement.apply_vector(frame.z().vector()));
            let r = a.hypot(b);
            let mut at = vec![t0, t1];
            if r > 0.0 && (c / (helix.radius() * r)).abs() <= 1.0 {
                let base = b.atan2(a) + (c / (helix.radius() * r)).asin();
                let mut t = ((t0 - base) / tau).ceil().mul_add(tau, base);
                while t <= t1 {
                    at.push(t);
                    t += tau;
                }
            }
            let mut best = range.0;
            for t in at {
                let u = if helix.is_reversed() { d0 + d1 - t } else { t };
                let u = u.clamp(range.0, range.1);
                let p = placement.apply(helix.point_at(u, T).unwrap());
                if p.to_vector().dot(e) > out[k] {
                    out[k] = p.to_vector().dot(e);
                    best = u;
                }
            }
            parameters.push(best);
        }
        (out, parameters)
    }

    /// Every evaluated point within `ulps` units in the last place of
    /// `parameters`, inside the box `got`.
    fn holds_near(
        helix: &HelixCurve,
        range: (f64, f64),
        placement: Transform,
        parameters: &[f64],
        got: [f64; 6],
    ) {
        for &u in parameters {
            let mut below = u;
            let mut above = u;
            for _ in 0..64 {
                for t in [below, above] {
                    let p = placement.apply(helix.point_at(t.clamp(range.0, range.1), T).unwrap());
                    let s = sides(&[p]);
                    for k in 0..6 {
                        assert!(
                            s[k] <= got[k],
                            "side {k}: a point at {t} reads {} past {}",
                            s[k],
                            got[k]
                        );
                    }
                }
                below = below.next_down();
                above = above.next_up();
            }
        }
    }

    /// Helices on drums, either hand, of several turns and ranges, on
    /// tilted frames, run backwards and placed: each side as the turning
    /// points read it, out only by rounding, every point read about those
    /// points held, and the same work whatever the number of turns.
    #[test]
    fn a_helix_on_a_drum_leads_where_its_sine_equation_says() {
        let tau = core::f64::consts::TAU;
        let mut work = Vec::new();
        for (radius, pitch) in [(10.0, 1.0), (2.0, -3.0), (0.5, 40.0), (3.0, 1e-6)] {
            for turns in [0.3, 1.0, 10.0, 1000.0] {
                for (from, frame) in [
                    (0.0, Frame::WORLD),
                    (-2.5, tilted(Point::new(4.0, -1.0, 2.0))),
                ] {
                    for backwards in [false, true] {
                        let mut helix =
                            HelixCurve::over(frame, radius, pitch, from, tau.mul_add(turns, from))
                                .unwrap();
                        if backwards {
                            let ogeom_geom::Curve::Helix(h) =
                                ogeom_geom::Curve::Helix(helix).reversed()
                            else {
                                unreachable!()
                            };
                            helix = h;
                        }
                        let (d0, d1) = helix.domain();
                        for range in [(d0, d1), (d0 + 0.3 * (d1 - d0), d1 - 0.1 * (d1 - d0))] {
                            for placement in placements() {
                                let mut points = Vec::new();
                                let evaluations =
                                    extremes(&helix, range, placement, T, &mut points).unwrap();
                                let got = sides(&points);
                                let (want, parameters) = drum_oracle(&helix, range, placement);
                                let size = placement.scale_factor().abs()
                                    * (radius + pitch.abs() * (d1.abs() + d0.abs()) / tau + 10.0);
                                for k in 0..6 {
                                    assert!(
                                        got[k] >= want[k] && got[k] <= want[k] + 1e-12 * size,
                                        "radius {radius} pitch {pitch} turns {turns} side {k}: {} against {}",
                                        got[k],
                                        want[k]
                                    );
                                }
                                holds_near(&helix, range, placement, &parameters, got);
                                if turns >= 10.0 {
                                    work.push(evaluations);
                                }
                            }
                        }
                    }
                }
            }
        }
        // At most the range's two ends, the ends of the turn that leads and
        // three turning points in it, per side.
        assert!(work.iter().all(|&w| w <= 6 * 7), "work {work:?}");
    }

    /// A helix on a cone whose slope along a side runs flat over a stretch,
    /// near a double root (a flat inflection): every piece of the stretch
    /// may hold a root at every depth. The box is the one its hulls hold
    /// it to, within the confusion distance, and the halving stops where
    /// the side's rounding pad covers a piece.
    #[test]
    fn a_helix_with_a_flat_inflection_is_halved_a_bounded_number_of_times() {
        let (tilt_sin, tilt_cos) = 0.3f64.sin_cos();
        let frame = Frame::new(
            Point::ORIGIN,
            Direction::new(Vector::new(tilt_sin, 0.0, tilt_cos), T).unwrap(),
            Direction::new(Vector::new(tilt_cos, 0.0, -tilt_sin), T).unwrap(),
            T,
        )
        .unwrap();
        let helix = HelixCurve::conical(
            frame,
            0.459_688_428_274_216_85,
            101.562_432_932_408_27,
            2.0,
            0.0,
            15.263_809_478_742_447,
        )
        .unwrap();
        let range = helix.domain();
        let mut points = Vec::new();
        let evaluations = extremes(&helix, range, Transform::IDENTITY, T, &mut points).unwrap();
        let got = sides(&points);
        let curve = ogeom_geom::Curve::Helix(helix);
        let at = |t: f64| -> OgeomResult<Point> { curve.point_at(t, T) };
        let mut held = Vec::new();
        super::super::searched_extremes(&curve, range, &at, Transform::IDENTITY, T, &mut held)
            .unwrap();
        for v in [range.0, range.1] {
            held.push(at(v).unwrap());
        }
        let want = sides(&held);
        for k in 0..6 {
            assert!(
                (got[k] - want[k]).abs() <= T.confusion(),
                "side {k}: {} against {}",
                got[k],
                want[k]
            );
        }
        // About 56 000 here; halving every piece that may hold a root down
        // to [`DEPTH`] levels keeps some 2^24.
        assert!(evaluations <= 60_000, "work {evaluations}");
    }

    /// Helices on cones, either hand and either way out: each side within
    /// the confusion distance of the box the curve's hulls hold it to, never
    /// short of a point read, and work that does not grow with the turns.
    #[test]
    fn a_helix_on_a_cone_leads_where_its_slope_vanishes() {
        let tau = core::f64::consts::TAU;
        for (radius, pitch, taper) in [
            (10.0_f64, 1.0_f64, 0.5_f64),
            (4.0, -2.0, -0.3),
            (1.0, 5.0, 2.0),
        ] {
            let mut work = Vec::new();
            for turns in [0.4, 3.0, 12.0, 300.0] {
                let end = tau * turns;
                // The radius stays positive over the range.
                let taper = if taper < 0.0 {
                    taper.max(-0.9 * radius / turns)
                } else {
                    taper
                };
                let helix = HelixCurve::conical(
                    tilted(Point::new(1.0, 2.0, 3.0)),
                    radius,
                    pitch,
                    taper,
                    0.0,
                    end,
                )
                .unwrap();
                for placement in placements() {
                    let range = helix.domain();
                    let mut points = Vec::new();
                    let evaluations = extremes(&helix, range, placement, T, &mut points).unwrap();
                    let got = sides(&points);
                    if turns <= 12.0 {
                        let curve = ogeom_geom::Curve::Helix(helix);
                        let at = |t: f64| -> OgeomResult<Point> {
                            Ok(placement.apply(curve.point_at(t, T)?))
                        };
                        let mut held = Vec::new();
                        super::super::searched_extremes(
                            &curve, range, &at, placement, T, &mut held,
                        )
                        .unwrap();
                        for v in [range.0, range.1] {
                            held.push(at(v).unwrap());
                        }
                        let want = sides(&held);
                        for k in 0..6 {
                            assert!(
                                (got[k] - want[k]).abs() <= T.confusion(),
                                "taper {taper} turns {turns} side {k}: {} against {}",
                                got[k],
                                want[k]
                            );
                        }
                    }
                    work.push((turns, evaluations));
                }
            }
            // A turn of a cone holds a few turning points; the halving
            // about each keeps a handful of pieces a level, down to
            // [`DEPTH`] levels or pieces the side's rounding pad covers.
            let most = work.iter().map(|w| w.1).max().unwrap_or(0);
            assert!(most <= 6 * (6 + 4 * 2 * DEPTH as usize), "work {work:?}");
        }
    }
}
