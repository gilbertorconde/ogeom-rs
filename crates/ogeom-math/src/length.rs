//! Certified comparisons of a distance against a limit.
//!
//! A length read off `Point::distance` rounds, and near a limit the
//! rounding decides which side it falls on; far from one it overflows past
//! `2^512` or loses its bits below `2^-511`. Code that bounds edge lengths
//! (a mesh's sizing, and the welds and seals that join its pieces) asks
//! these instead, so every stage answers the same question the same way.

use crate::Point;

/// Whether `|a - b| <= max` holds certainly. Rounding can only make it
/// answer `false`: see [`compare_length`].
#[must_use]
pub fn within_length(a: Point, b: Point, max: f64) -> bool {
    compare_length([a.x, a.y, a.z], [b.x, b.y, b.z], max).0
}

/// Whether `|a - b| >= min` holds certainly. Rounding can only make it
/// answer `false`: see [`compare_length`].
#[must_use]
pub fn at_least_length(a: Point, b: Point, min: f64) -> bool {
    compare_length([a.x, a.y, a.z], [b.x, b.y, b.z], min).1
}

/// Whether the distance between `a` and `b` is certainly at most and
/// certainly at least `limit`, from enclosures of both sides rather than a
/// rounded distance: each gap is bracketed with TwoSum (exact for
/// axis-aligned edges exactly at the limit), squared and summed with
/// directed rounding, and compared with the bracketed square of the limit.
///
/// Squares of lengths far from one leave `f64`: past `2^512` they overflow,
/// and below `2^-511` they lose bits to subnormals or vanish. An extreme
/// limit and its gaps are first moved into the squaring range by one exact
/// power of two. Only gaps much smaller than the limit can still round on
/// the way down, and those are enclosed from both sides there.
#[must_use]
pub fn compare_length<const N: usize>(a: [f64; N], b: [f64; N], limit: f64) -> (bool, bool) {
    // TwoSum of `x - y` for `x >= y`: the rounded difference and the sign
    // of what rounding dropped.
    fn gap(x: f64, y: f64) -> (f64, f64) {
        let (x, y) = if x >= y { (x, -y) } else { (y, -x) };
        let s = x + y;
        if !s.is_finite() {
            // Only a difference beyond the largest finite value rounds there.
            return (f64::MAX, f64::INFINITY);
        }
        let v = s - x;
        let tail = (x - (s - v)) + (y - v);
        if tail > 0.0 {
            (s, s.next_up())
        } else if tail < 0.0 {
            (s.next_down(), s)
        } else {
            (s, s)
        }
    }
    fn sum(x: f64, y: f64, up: bool) -> f64 {
        let s = x + y;
        let v = s - x;
        let tail = (x - (s - v)) + (y - v);
        if up && tail > 0.0 {
            s.next_up()
        } else if !up && tail < 0.0 {
            s.next_down()
        } else {
            s
        }
    }
    // For tiny squares even the fused residual can underflow. Widen
    // unconditionally there: a product of two 53-bit significands has at
    // most 106 bits, so below 2^-968 its low bit may fall below 2^-1074.
    fn square(x: f64, up: bool) -> f64 {
        let s = x * x;
        if x == 0.0 {
            0.0
        } else if s < 2.0_f64.powi(-968) {
            if up {
                s.next_up()
            } else {
                s.next_down().max(0.0)
            }
        } else {
            let r = x.mul_add(x, -s);
            if up && r > 0.0 {
                s.next_up()
            } else if !up && r < 0.0 {
                s.next_down()
            } else {
                s
            }
        }
    }
    let gaps: [(f64, f64); N] = std::array::from_fn(|i| gap(a[i], b[i]));
    if gaps.iter().any(|g| g.1.is_nan()) || limit.is_nan() {
        return (false, false);
    }
    // One axis alone is the distance, enclosed exactly.
    if gaps.iter().filter(|g| g.1 != 0.0).count() <= 1 {
        let (lo, hi) = gaps
            .iter()
            .copied()
            .find(|g| g.1 != 0.0)
            .unwrap_or((0.0, 0.0));
        return (hi <= limit, lo >= limit);
    }
    // Any one axis already reaching the limit decides `at least`, and any
    // beyond it `at most`. Otherwise every gap is under the limit, so the
    // scaled gaps below cannot overflow.
    if gaps.iter().any(|g| g.0 >= limit) {
        return (false, true);
    }
    let at_most_possible = gaps.iter().all(|g| g.1 <= limit);
    let factor = if limit < 2.0_f64.powi(-480) {
        2.0_f64.powi(768)
    } else if limit > 2.0_f64.powi(480) {
        2.0_f64.powi(-768)
    } else {
        1.0
    };
    let limit = limit * factor;
    let scaled = |x: f64, up: bool| {
        let y = x * factor;
        if x != 0.0 && factor < 1.0 && y <= f64::MIN_POSITIVE {
            if up {
                y.next_up()
            } else {
                y.next_down().max(0.0)
            }
        } else {
            y
        }
    };
    let (mut low, mut high) = (0.0, 0.0);
    for (lo, hi) in gaps {
        low = sum(low, square(scaled(lo, false), false), false);
        high = sum(high, square(scaled(hi, true), true), true);
    }
    let s = limit * limit;
    let r = limit.mul_add(limit, -s);
    let (limit_low, limit_high) = if r < 0.0 {
        (s.next_down(), s)
    } else if r > 0.0 {
        (s, s.next_up())
    } else {
        (s, s)
    };
    (at_most_possible && high <= limit_low, low >= limit_high)
}
