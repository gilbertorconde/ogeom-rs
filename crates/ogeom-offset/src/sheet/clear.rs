//! Whether a skin's B-spline faces stay clear of each other and of
//! themselves: a proof on their control nets, not a reading of a mesh.
//!
//! The skin's faces form a grid, a face per section edge across and per
//! span along, and their shared edges are checked to be one curve on both
//! sides, the same knots and control points. Laid side by side, each face
//! over a unit square, they are one continuous map `S` from a rectangle
//! (a cylinder where the sections close) to space, cut into Bezier
//! patches. The skin passes through itself exactly where `S` is not one
//! to one, and the check proves it is, box by box of the rectangle:
//!
//! - Two boxes that do not touch are apart when a plane parts their
//!   control points (a rational patch with positive weights lies in their
//!   hull) by more than a confusion.
//! - A box, or two that touch, side or corner, is free of any meeting
//!   inside the smallest box `B` round them when some linear map `L` to
//!   the plane makes `L S` monotone on `B`: if the symmetric part of
//!   `L DS` is positive definite everywhere on `B`, then for any two
//!   points `x != y` of `B`, `(L S(x) - L S(y)) . (x - y) > 0`, so
//!   `S(x) != S(y)`. The bound is a proof: `L DS` times `w^2` is a
//!   polynomial on each patch, whose Bernstein coefficients are formed
//!   from the net and bound it. `L` is fitted to `DS` on both sides of any
//!   crease in `B`, so walls meeting at a corner are taken in stride.
//!
//! Every patch's net is carried with a bound on how far it lies from the
//! exact restriction of the skin's own net to its box (its drift): taken
//! from the skin by knot insertion and cut down by de Casteljau's
//! construction, every rounding bounded ([`Bounded`]). The coefficients
//! above are formed from it the same way, and the parting plane allows
//! for it, so neither test rests on a rounding it does not count.
//!
//! A pair neither test settles is halved, the larger box across its longer
//! side, until it is settled, Newton's method on `S(x) = S(y)` from two
//! apart boxes' middles lands on a common point (a crossing, at any angle),
//! or both shrink to a hundred confusions, which is reported as a meeting
//! that cannot be ruled out.

use ogeom_core::{OgeomResult, Tolerances};
use ogeom_geom::{BSplineSurface, Surface as _};
use ogeom_math::{KnotVector, Point, Vector, Weighted};

use super::bounded::{
    Bounded, Grid, Point4, Scaled, breaks, dotted, numerator, patches, raised, segment, settled,
    standard, summed, transposed,
};

/// How a skin's faces were found to stand.
pub(super) enum Meeting {
    /// The skin passes through or touches itself at this point.
    Crossing(Point),
    /// Two of its parts come within this distance of each other near this
    /// point and could not be shown to keep apart.
    Unsure(Point, f64),
    /// Two neighbouring faces do not share their edge as one curve, near
    /// this point, so they cannot be read as one surface.
    Unjoined(Point),
}

/// The most box pairs one skin's check reads before it gives up and
/// reports the skin as not shown clear.
const MOST_PAIRS: usize = 2_000_000;

/// A box of the skin's rectangle inside one Bezier patch, with that
/// patch's control net restricted to it: `net[i][j]`, `i` along `u` and
/// `j` along `v`, homogeneous, each coordinate within `drift` of the
/// exact restriction of the skin's own net to the box.
#[derive(Clone)]
struct Patch {
    net: Vec<Vec<Weighted<Point>>>,
    u: (f64, f64),
    v: (f64, f64),
    drift: f64,
}

/// A patch's homogeneous point `a`, weight `w` and their derivatives in
/// the patch's own parameters, each running over `[0, 1]`.
struct Jet {
    a: Vector,
    w: f64,
    a_s: Vector,
    w_s: f64,
    a_t: Vector,
    w_t: f64,
}

impl Jet {
    fn point(&self) -> Point {
        Point::ORIGIN + self.a / self.w
    }

    /// The Cartesian derivatives along `s` and `t`.
    fn d1(&self) -> (Vector, Vector) {
        let p = self.a / self.w;
        (
            (self.a_s - p * self.w_s) / self.w,
            (self.a_t - p * self.w_t) / self.w,
        )
    }
}

impl Patch {
    fn points(&self) -> impl Iterator<Item = Point> + '_ {
        self.net.iter().flatten().map(|w| w.point())
    }

    /// The diagonal of the box round the control points.
    fn size(&self) -> f64 {
        let (lo, hi) = bounds(self.points());
        (hi - lo).magnitude()
    }

    fn same_box(&self, other: &Self) -> bool {
        self.u == other.u && self.v == other.v
    }

    /// The patch's two halves, across `u` (`along`) or across `v`.
    fn halved(&self, along: bool) -> (Self, Self) {
        if along {
            let mid = f64::midpoint(self.u.0, self.u.1);
            (
                self.restricted((self.u.0, mid), self.v),
                self.restricted((mid, self.u.1), self.v),
            )
        } else {
            let mid = f64::midpoint(self.v.0, self.v.1);
            (
                self.restricted(self.u, (self.v.0, mid)),
                self.restricted(self.u, (mid, self.v.1)),
            )
        }
    }

    /// The patch over the box `u x v` inside its own, by de Casteljau's
    /// construction on the homogeneous points, its rounding bounded.
    fn restricted(&self, u: (f64, f64), v: (f64, f64)) -> Self {
        // A box side on the patch's own reads exactly 0 or 1, so the
        // split there is skipped.
        let local = |x: f64, (a, b): (f64, f64)| {
            if x == a {
                Bounded::exact(0.0)
            } else if x == b {
                Bounded::exact(1.0)
            } else {
                Bounded::exact(x)
                    .sub(Bounded::exact(a))
                    .div(Bounded::exact(b).sub(Bounded::exact(a)))
            }
        };
        let along = segment(&self.grid(), local(u.0, self.u), local(u.1, self.u));
        let across = segment(&transposed(&along), local(v.0, self.v), local(v.1, self.v));
        Self::of(&transposed(&across), u, v)
    }

    /// The net as bounded numbers, each within the patch's drift.
    fn grid(&self) -> Grid {
        self.net
            .iter()
            .map(|row| {
                row.iter()
                    .map(|w| {
                        [w.scaled.x, w.scaled.y, w.scaled.z, w.weight]
                            .map(|x| Bounded::within(x, self.drift))
                    })
                    .collect()
            })
            .collect()
    }

    /// The patch over `u x v` with a bounded net.
    fn of(grid: &Grid, u: (f64, f64), v: (f64, f64)) -> Self {
        let (points, drift) = settled(grid);
        let net = points
            .iter()
            .map(|row| {
                row.iter()
                    .map(|p| Weighted {
                        scaled: Point::new(p[0], p[1], p[2]),
                        weight: p[3],
                    })
                    .collect()
            })
            .collect();
        Self { net, u, v, drift }
    }

    /// How far any Cartesian control point may lie from its exact place:
    /// a homogeneous coordinate off by `d` moves its Cartesian one `x` by
    /// at most `d (1 + |x|) / (w - d)`, and `sqrt(3)` that in all three.
    fn cartesian_drift(&self) -> f64 {
        let d = self.drift;
        self.net.iter().flatten().fold(0.0_f64, |most, h| {
            let room = h.weight - d;
            if room <= 0.0 {
                return f64::INFINITY;
            }
            let p = h.point() - Point::ORIGIN;
            most.max(1.8 * d * (1.0 + p.magnitude()) / room)
        })
    }

    /// Which way the patch is longer: across `u` (true) or `v`.
    fn longer_along_u(&self) -> bool {
        let rows = self.net.len();
        let cols = self.net[0].len();
        let span = |a: Point, b: Point| a.distance(b);
        let along_u = (0..cols)
            .map(|j| span(self.net[0][j].point(), self.net[rows - 1][j].point()))
            .fold(0.0, f64::max);
        let along_v = (0..rows)
            .map(|i| span(self.net[i][0].point(), self.net[i][cols - 1].point()))
            .fold(0.0, f64::max);
        along_u >= along_v
    }

    /// A normal of the patch's control net: across its diagonals.
    fn normal(&self) -> Vector {
        let rows = self.net.len();
        let cols = self.net[0].len();
        let a = self.net[rows - 1][cols - 1].point() - self.net[0][0].point();
        let b = self.net[0][cols - 1].point() - self.net[rows - 1][0].point();
        a.cross(b)
    }

    /// The homogeneous point and its derivatives at `(s, t)` of the
    /// patch's own parameters.
    fn jet(&self, s: f64, t: f64) -> Jet {
        let (bs, ds) = basis(self.net.len() - 1, s);
        let (bt, dt) = basis(self.net[0].len() - 1, t);
        let mut jet = Jet {
            a: Vector::ZERO,
            w: 0.0,
            a_s: Vector::ZERO,
            w_s: 0.0,
            a_t: Vector::ZERO,
            w_t: 0.0,
        };
        for (i, row) in self.net.iter().enumerate() {
            for (j, h) in row.iter().enumerate() {
                let a = h.scaled - Point::ORIGIN;
                let (b, b_s, b_t) = (bs[i] * bt[j], ds[i] * bt[j], bs[i] * dt[j]);
                jet.a += a * b;
                jet.w += h.weight * b;
                jet.a_s += a * b_s;
                jet.w_s += h.weight * b_s;
                jet.a_t += a * b_t;
                jet.w_t += h.weight * b_t;
            }
        }
        jet
    }

    fn middle(&self) -> Point {
        self.jet(0.5, 0.5).point()
    }
}

/// The Bernstein basis of degree `d` at `x` and its derivatives.
fn basis(d: usize, x: f64) -> (Vec<f64>, Vec<f64>) {
    let value = (0..=d).map(|j| bernstein(d, j, x)).collect();
    #[allow(clippy::cast_precision_loss)]
    let slope = (0..=d)
        .map(|j| {
            if d == 0 {
                return 0.0;
            }
            let before = if j > 0 {
                bernstein(d - 1, j - 1, x)
            } else {
                0.0
            };
            let after = if j < d { bernstein(d - 1, j, x) } else { 0.0 };
            d as f64 * (before - after)
        })
        .collect();
    (value, slope)
}

fn bernstein(d: usize, j: usize, x: f64) -> f64 {
    let mut choose = 1.0;
    for i in 0..j {
        #[allow(clippy::cast_precision_loss)]
        {
            choose = choose * (d - i) as f64 / (i + 1) as f64;
        }
    }
    #[allow(clippy::cast_possible_truncation, clippy::cast_possible_wrap)]
    {
        choose * x.powi(j as i32) * (1.0 - x).powi((d - j) as i32)
    }
}

fn bounds(points: impl Iterator<Item = Point>) -> (Point, Point) {
    let mut lo = Point::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
    let mut hi = Point::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
    for p in points {
        lo = Point::new(lo.x.min(p.x), lo.y.min(p.y), lo.z.min(p.z));
        hi = Point::new(hi.x.max(p.x), hi.y.max(p.y), hi.z.max(p.z));
    }
    (lo, hi)
}

/// Whether some plane, read along a few directions, keeps the two
/// patches' control points more than `gap` apart, beyond what their
/// drift and the rounding of the reading can move them.
fn parted(a: &Patch, b: &Patch, gap: f64) -> bool {
    let drifts = a.cartesian_drift() + b.cartesian_drift();
    if !drifts.is_finite() {
        return false;
    }
    let reach_most = |p: &Patch| {
        p.points()
            .fold(0.0_f64, |m, q| m.max((q - Point::ORIGIN).magnitude()))
    };
    let (alo, ahi) = bounds(a.points());
    let (blo, bhi) = bounds(b.points());
    let centre = |lo: Point, hi: Point| {
        Point::new(
            f64::midpoint(lo.x, hi.x),
            f64::midpoint(lo.y, hi.y),
            f64::midpoint(lo.z, hi.z),
        )
    };
    let axes = [
        Vector::new(1.0, 0.0, 0.0),
        Vector::new(0.0, 1.0, 0.0),
        Vector::new(0.0, 0.0, 1.0),
        centre(blo, bhi) - centre(alo, ahi),
        a.normal(),
        b.normal(),
    ];
    axes.iter().any(|axis| {
        let size = axis.magnitude();
        if size <= 0.0 || !size.is_finite() {
            return false;
        }
        let n = *axis / size;
        let reach = |p: &Patch| {
            p.points()
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), q| {
                    let d = n.dot(q - Point::ORIGIN);
                    (lo.min(d), hi.max(d))
                })
        };
        let (a0, a1) = reach(a);
        let (b0, b1) = reach(b);
        // The true nets' points lie within each patch's Cartesian drift
        // of the stored ones, and each dot rounds by at most `4u` of
        // `|n| |q|` (three products and two sums, `|n|` within `2u` of one).
        let far = [a0, a1, b0, b1].iter().fold(0.0_f64, |m, x| m.max(x.abs()));
        let slack = drifts + 8.0 * f64::EPSILON * (far + reach_most(a).max(reach_most(b)));
        a1 + gap + slack < b0 || b1 + gap + slack < a0
    })
}

/// Newton's method on `A(s, t) = B(s', t')`, the least-norm step each
/// time, from the patches' middles: a point where they meet within a
/// confusion, if it converges to one.
fn common_point(a: &Patch, b: &Patch, tol: Tolerances) -> Option<Point> {
    let (mut x, mut y) = ([0.5, 0.5], [0.5, 0.5]);
    for _ in 0..40 {
        let (ja, jb) = (a.jet(x[0], x[1]), b.jet(y[0], y[1]));
        let r = ja.point() - jb.point();
        if r.magnitude() <= tol.confusion() {
            return Some(ja.point());
        }
        let (au, av) = ja.d1();
        let (bu, bv) = jb.d1();
        let columns = [au, av, -bu, -bv];
        // J J^T, 3x3, and its solve against r.
        let mut m = [[0.0; 3]; 3];
        for c in &columns {
            let c = [c.x, c.y, c.z];
            for (i, row) in m.iter_mut().enumerate() {
                for (k, entry) in row.iter_mut().enumerate() {
                    *entry += c[i] * c[k];
                }
            }
        }
        let z = solve3(m, [r.x, r.y, r.z])?;
        let z = Vector::new(z[0], z[1], z[2]);
        let step: Vec<f64> = columns.iter().map(|c| -c.dot(z)).collect();
        x = [
            (x[0] + step[0]).clamp(0.0, 1.0),
            (x[1] + step[1]).clamp(0.0, 1.0),
        ];
        y = [
            (y[0] + step[2]).clamp(0.0, 1.0),
            (y[1] + step[3]).clamp(0.0, 1.0),
        ];
    }
    None
}

/// The 3x3 system `m x = r` by Cramer's rule, or `None` where `m` is
/// singular.
fn solve3(m: [[f64; 3]; 3], r: [f64; 3]) -> Option<[f64; 3]> {
    let det = |m: [[f64; 3]; 3]| {
        m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
            - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
    };
    let d = det(m);
    let scale = m.iter().flatten().fold(0.0_f64, |a, x| a.max(x.abs()));
    if d.is_nan() || d.abs() <= 1e-14 * scale * scale * scale {
        return None;
    }
    let mut out = [0.0; 3];
    for (k, slot) in out.iter_mut().enumerate() {
        let mut n = m;
        for i in 0..3 {
            n[i][k] = r[i];
        }
        *slot = det(n) / d;
    }
    Some(out)
}

/// The skin as one map from its rectangle: the Bezier patches of every
/// face, placed at `[e, e + 1] x [k, k + 1]` for face `k` of section edge
/// `e`, and the rectangle's width where the sections close round on
/// themselves.
struct Chart {
    patches: Vec<Patch>,
    period: Option<f64>,
}

impl Chart {
    /// The shifts across `u` at which `b` touches `a`, sides or corners.
    fn touching(&self, a: &Patch, b: &Patch) -> Vec<f64> {
        let shifts: &[f64] = match self.period {
            Some(p) => &[-p, 0.0, p],
            None => &[0.0],
        };
        let meet = |x: (f64, f64), y: (f64, f64)| x.0 <= y.1 && y.0 <= x.1;
        shifts
            .iter()
            .copied()
            .filter(|&d| meet(a.u, (b.u.0 + d, b.u.1 + d)) && meet(a.v, b.v))
            .collect()
    }

    /// Whether the skin is proved one to one over the box `u x v` of its
    /// rectangle, `u` read past the rectangle's width where it closes.
    fn monotone(&self, u: (f64, f64), v: (f64, f64)) -> bool {
        let shifts: &[f64] = match self.period {
            Some(p) => &[-p, 0.0, p],
            None => &[0.0],
        };
        let mut pieces = Vec::new();
        for patch in &self.patches {
            for &d in shifts {
                let lo = (u.0.max(patch.u.0 + d), v.0.max(patch.v.0));
                let hi = (u.1.min(patch.u.1 + d), v.1.min(patch.v.1));
                if lo.0 >= hi.0 || lo.1 >= hi.1 {
                    continue;
                }
                pieces.push(patch.restricted((lo.0 - d, hi.0 - d), (lo.1, hi.1)));
            }
        }
        let Some(l) = fitted(&pieces) else {
            return false;
        };
        pieces.iter().all(|piece| monotone_on(piece, l))
    }
}

/// The `L` that brings `DS` nearest the identity, in least squares, over
/// its corners and middles on `pieces`: `L = (sum J^T) (sum J J^T)^-1`,
/// the sum steadied by a trace's millionth. Any `L` makes the proof
/// sound; this one, read from both sides of a crease, makes it likely.
fn fitted(pieces: &[Patch]) -> Option<[Vector; 2]> {
    let mut m = [[0.0; 3]; 3];
    let mut sum = [Vector::ZERO; 2];
    for piece in pieces {
        let widths = (piece.u.1 - piece.u.0, piece.v.1 - piece.v.0);
        for (s, t) in [(0.0, 0.0), (1.0, 0.0), (0.0, 1.0), (1.0, 1.0), (0.5, 0.5)] {
            let (du, dv) = piece.jet(s, t).d1();
            let columns = [du / widths.0, dv / widths.1];
            for (k, c) in columns.iter().enumerate() {
                sum[k] += *c;
                let c = [c.x, c.y, c.z];
                for (i, row) in m.iter_mut().enumerate() {
                    for (j, entry) in row.iter_mut().enumerate() {
                        *entry += c[i] * c[j];
                    }
                }
            }
        }
    }
    let trace = m[0][0] + m[1][1] + m[2][2];
    if !trace.is_finite() || trace <= 0.0 {
        return None;
    }
    for (i, row) in m.iter_mut().enumerate() {
        row[i] += 1e-6 * trace;
    }
    // Rows of L solve m l = sum, m symmetric.
    let row = |r: Vector| solve3(m, [r.x, r.y, r.z]).map(|x| Vector::new(x[0], x[1], x[2]));
    Some([row(sum[0])?, row(sum[1])?])
}

/// Whether the symmetric part of `L DS` is positive definite over the
/// whole patch, `DS` taken in the rectangle's parameters. Times `w^2`, the
/// entries of `L DS` are `L (a_s w - a w_s) p / width` and
/// `L (a_t w - a w_t) q / height`, polynomials of degree `2p - 1` by `2q`
/// and `2p` by `2q - 1`; they are formed in scaled Bernstein form from the
/// net, each raised to `2p` by `2q`, with every rounding bounded, and
/// their standard coefficients bound them. The patch is first moved so
/// its middle is the origin, which leaves the derivatives as they are and
/// keeps the terms as small as the patch. The form is positive definite
/// where both diagonal entries are positive and their product beats the
/// square of half the off-diagonal sum, so it is where the diagonals'
/// least coefficients, less their bounds, do and their product beats the
/// square of the sum's largest, plus its bound. The weights must be
/// positive: a patch with a weight within its drift of zero is not
/// shown one to one.
fn monotone_on(piece: &Patch, l: [Vector; 2]) -> bool {
    let (p, q) = (piece.net.len() - 1, piece.net[0].len() - 1);
    // The form's sign is `L DS`'s only where the weight is not zero: every
    // weight above the drift keeps the true weights positive, and so the
    // weight over the patch, by the convex hull.
    if p == 0 || q == 0 || piece.net.iter().flatten().any(|h| h.weight <= piece.drift) {
        return false;
    }
    let shift = piece.middle() - Point::ORIGIN;
    let shift = [shift.x, shift.y, shift.z];
    let grid: Grid = piece
        .grid()
        .iter()
        .map(|row| {
            row.iter()
                .map(|h: &Point4| {
                    core::array::from_fn(|c| {
                        if c == 3 {
                            h[3]
                        } else {
                            h[c].sub(Bounded::exact(shift[c]).mul(h[3]))
                        }
                    })
                })
                .collect()
        })
        .collect();
    let rate = |n: usize, (a, b): (f64, f64)| {
        Bounded::count(n).div(Bounded::exact(b).sub(Bounded::exact(a)))
    };
    let (ru, rv) = (rate(p, piece.u), rate(q, piece.v));
    // The numerator along u is of degree 2p - 1 along u and the one
    // along v of 2q - 1 along v: each raised by one there.
    let along_u = numerator(&grid).map(|n| raised(&n, true));
    let along_v = numerator(&transposed(&grid)).map(|n| raised(&transposed(&n), false));
    let entry = |k: Vector, n: &[Scaled; 3], rate: Bounded| -> Scaled {
        dotted([k.x, k.y, k.z], n)
            .iter()
            .map(|r| r.iter().map(|x| x.mul(rate)).collect())
            .collect()
    };
    let (du, dv) = (entry(l[0], &along_u, ru), entry(l[1], &along_v, rv));
    let (cu, cv) = (entry(l[1], &along_u, ru), entry(l[0], &along_v, rv));
    let half = Bounded::exact(0.5);
    let off: Scaled = summed(&cu, &cv)
        .iter()
        .map(|r| r.iter().map(|x| x.mul(half)).collect())
        .collect();
    let least = |e: &Scaled| {
        standard(e)
            .iter()
            .flatten()
            .fold(f64::INFINITY, |m, c| m.min(c.v - c.bound()))
    };
    let (low_u, low_v) = (least(&du), least(&dv));
    let most = standard(&off)
        .iter()
        .flatten()
        .fold(0.0_f64, |m, c| m.max(c.v.abs() + c.bound()));
    // `low` and `most` are each one rounding (`u`) from the exact
    // `c - bound` and `|c| + bound`, the product and the square one more
    // each, and the two margins one more each: `4 EPSILON` (`8u`) a side
    // covers all of them. The operands are kept above the square root of
    // the least normal, so neither product underflows, where a relative
    // rounding would not hold.
    let up = 1.0 + 4.0 * f64::EPSILON;
    let normal = f64::MIN_POSITIVE.sqrt();
    low_u > normal
        && low_v > normal
        && (most == 0.0 || most > normal)
        && low_u * low_v / up > most * most * up
}

/// Whether two control lines on their knots are one curve: the same
/// knots, read over the unit interval, and the same Cartesian points with
/// one ratio between their weights.
fn one_curve(
    a: &[Weighted<Point>],
    ka: &KnotVector,
    b: &[Weighted<Point>],
    kb: &KnotVector,
    tol: Tolerances,
) -> bool {
    let unit = |k: &KnotVector| {
        let (lo, hi) = k.domain();
        k.knots()
            .iter()
            .map(|x| (x - lo) / (hi - lo))
            .collect::<Vec<_>>()
    };
    let (ua, ub) = (unit(ka), unit(kb));
    if ka.degree() != kb.degree()
        || a.len() != b.len()
        || ua.len() != ub.len()
        || ua.iter().zip(&ub).any(|(x, y)| (x - y).abs() > 1e-12)
    {
        return false;
    }
    let ratio = a[0].weight / b[0].weight;
    a.iter().zip(b).all(|(p, q)| {
        let (p, w) = (p.point(), p.weight);
        let size = 1.0 + (p - Point::ORIGIN).magnitude();
        // Relative roundoff may explain a difference at large coordinates,
        // but a shared edge must still meet both faces within confusion.
        p.distance(q.point()) <= (1e-12 * size).min(tol.confusion())
            && (w / q.weight - ratio).abs() <= 1e-12 * ratio
    })
}

/// The skin's chart: every face's Bezier patches, and `Err` with a point
/// near the first shared edge that is not one curve on both its faces.
fn chart(
    surfaces: &[Vec<BSplineSurface>],
    closed: bool,
    tol: Tolerances,
) -> OgeomResult<Result<Chart, Point>> {
    let count = surfaces.len();
    let spans = surfaces[0].len();
    let column = |s: &BSplineSurface, last: bool| -> Vec<Weighted<Point>> {
        let grid = s.grid();
        let i = if last { grid.u_count() - 1 } else { 0 };
        (0..grid.v_count()).filter_map(|j| grid.get(i, j)).collect()
    };
    let row = |s: &BSplineSurface, last: bool| -> Vec<Weighted<Point>> {
        let grid = s.grid();
        let j = if last { grid.v_count() - 1 } else { 0 };
        (0..grid.u_count()).filter_map(|i| grid.get(i, j)).collect()
    };
    let corner = |s: &BSplineSurface| -> OgeomResult<Point> {
        let ((_, u1), (v0, v1)) = s.domain();
        s.point_at(u1, f64::midpoint(v0, v1), tol)
    };
    for (e, faces) in surfaces.iter().enumerate() {
        for (k, a) in faces.iter().enumerate() {
            let next = if e + 1 < count {
                Some(e + 1)
            } else if closed {
                Some(0)
            } else {
                None
            };
            if let Some(n) = next {
                let b = &surfaces[n][k];
                if !one_curve(
                    &column(a, true),
                    a.v_knots(),
                    &column(b, false),
                    b.v_knots(),
                    tol,
                ) {
                    return Ok(Err(corner(a)?));
                }
            }
            if k + 1 < spans {
                let b = &surfaces[e][k + 1];
                if !one_curve(&row(a, true), a.u_knots(), &row(b, false), b.u_knots(), tol) {
                    let ((u0, u1), (_, v1)) = a.domain();
                    return Ok(Err(a.point_at(f64::midpoint(u0, u1), v1, tol)?));
                }
            }
        }
    }
    let mut patches_out = Vec::new();
    for (e, faces) in surfaces.iter().enumerate() {
        for (k, surface) in faces.iter().enumerate() {
            let ((u0, u1), (v0, v1)) = surface.domain();
            #[allow(clippy::cast_precision_loss)]
            let (eu, kv) = (e as f64, k as f64);
            let at_u = |x: f64| eu + (x - u0) / (u1 - u0);
            let at_v = |x: f64| kv + (x - v0) / (v1 - v0);
            let grid = surface.grid();
            let (nu, nv) = (grid.u_count(), grid.v_count());
            let net: Grid = (0..nu)
                .map(|i| {
                    (0..nv)
                        .filter_map(|j| grid.get(i, j))
                        .map(|w| [w.scaled.x, w.scaled.y, w.scaled.z, w.weight].map(Bounded::exact))
                        .collect()
                })
                .collect();
            let (ku, kv) = (surface.u_knots(), surface.v_knots());
            let (bu, bv) = (breaks(ku, ku), breaks(kv, kv));
            for (a, row) in patches(ku, kv, net, &bu, &bv).iter().enumerate() {
                for (b, piece) in row.iter().enumerate() {
                    patches_out.push(Patch::of(
                        piece,
                        (at_u(bu[a]), at_u(bu[a + 1])),
                        (at_v(bv[b]), at_v(bv[b + 1])),
                    ));
                }
            }
        }
    }
    #[allow(clippy::cast_precision_loss)]
    let period = closed.then_some(count as f64);
    Ok(Ok(Chart {
        patches: patches_out,
        period,
    }))
}

/// The first place a skin's faces, `surfaces[e][k]` the face of section
/// edge `e` on span `k`, meet each other or themselves, or cannot be
/// shown not to; `None` where the skin is proved one to one, any two of
/// its points either the same point of its rectangle or more than a
/// confusion apart where they lie on parts that do not touch.
pub(super) fn meeting(
    surfaces: &[Vec<BSplineSurface>],
    closed: bool,
    tol: Tolerances,
) -> OgeomResult<Option<Meeting>> {
    if surfaces.is_empty() || surfaces[0].is_empty() {
        return Ok(None);
    }
    let chart = match chart(surfaces, closed, tol)? {
        Ok(chart) => chart,
        Err(at) => return Ok(Some(Meeting::Unjoined(at))),
    };
    let gap = tol.confusion();
    let leaf = 100.0 * tol.confusion();
    // Each pair of the chart's patches is read in turn, and only its own
    // subdivision is held at once.
    let count = chart.patches.len();
    let mut tops = (0..count).flat_map(|i| (i..count).map(move |j| (i, j)));
    let mut pairs: Vec<(Patch, Patch, usize)> = Vec::new();
    let mut read = 0;
    while let Some((a, b, depth)) = pairs.pop().or_else(|| {
        tops.next()
            .map(|(i, j)| (chart.patches[i].clone(), chart.patches[j].clone(), 0))
    }) {
        read += 1;
        let (sa, sb) = (a.size(), b.size());
        let unsure = |a: &Patch, b: &Patch| {
            let (p, q) = (a.middle(), b.middle());
            Ok(Some(Meeting::Unsure(p, p.distance(q))))
        };
        if read >= MOST_PAIRS {
            return unsure(&a, &b);
        }
        if a.same_box(&b) {
            if chart.monotone(a.u, a.v) {
                continue;
            }
            if sa <= leaf {
                return unsure(&a, &b);
            }
            let (x, y) = a.halved(a.longer_along_u());
            pairs.push((x.clone(), y.clone(), depth + 1));
            pairs.push((x.clone(), x, depth + 1));
            pairs.push((y.clone(), y, depth + 1));
            continue;
        }
        let shifts = chart.touching(&a, &b);
        match shifts.as_slice() {
            [] => {
                if parted(&a, &b, gap) {
                    continue;
                }
                if depth >= 4
                    && let Some(at) = common_point(&a, &b, tol)
                {
                    return Ok(Some(Meeting::Crossing(at)));
                }
            }
            [d] => {
                let u = (a.u.0.min(b.u.0 + d), a.u.1.max(b.u.1 + d));
                let v = (a.v.0.min(b.v.0), a.v.1.max(b.v.1));
                if chart.monotone(u, v) {
                    continue;
                }
            }
            _ => {}
        }
        if sa <= leaf && sb <= leaf {
            return unsure(&a, &b);
        }
        if sa >= sb {
            let (x, y) = a.halved(a.longer_along_u());
            pairs.push((x, b.clone(), depth + 1));
            pairs.push((y, b, depth + 1));
        } else {
            let (x, y) = b.halved(b.longer_along_u());
            pairs.push((a.clone(), x, depth + 1));
            pairs.push((a, y, depth + 1));
        }
    }
    Ok(None)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The patch `(x, y) = (u + bend u (1 - u), v)` on the unit square,
    /// raised to degree `p` along `u` and `q` along `v`, every homogeneous
    /// point weighted `weight`: one to one exactly where `bend` is below
    /// one, where `x` keeps rising along `u`.
    #[allow(clippy::cast_precision_loss)]
    fn bent(p: usize, q: usize, bend: f64, weight: f64) -> Patch {
        // `u + bend u (1 - u)` in Bernstein form of degree `p`: the
        // coefficients of `u` and `u (1 - u)` are `i / p` and
        // `i (p - i) / (p (p - 1))`.
        let x = |i: usize| {
            let (i, p) = (i as f64, p as f64);
            i / p + bend * i * (p - i) / (p * (p - 1.0))
        };
        let net = (0..=p)
            .map(|i| {
                (0..=q)
                    .map(|j| Weighted {
                        scaled: Point::new(x(i) * weight, j as f64 / q as f64 * weight, 0.0),
                        weight,
                    })
                    .collect()
            })
            .collect();
        Patch {
            net,
            u: (0.0, 1.0),
            v: (0.0, 1.0),
            drift: 0.0,
        }
    }

    const PLANE: [Vector; 2] = [Vector::new(1.0, 0.0, 0.0), Vector::new(0.0, 1.0, 0.0)];

    #[test]
    fn a_patch_rising_along_both_ways_is_shown_one_to_one_at_degree_nine_by_eight() {
        // x' = 1 + 0.9 (1 - 2u) stays above 0.1: the entries are of degree
        // 18 by 16, with weights of three.
        assert!(monotone_on(&bent(9, 8, 0.9, 3.0), PLANE));
    }

    #[test]
    fn a_patch_turning_back_along_u_is_not_shown_one_to_one() {
        // x' = 1 + 1.5 (1 - 2u) is negative past u = 5/6.
        assert!(!monotone_on(&bent(9, 8, 1.5, 3.0), PLANE));
    }

    #[test]
    fn a_patch_halved_thirty_times_each_way_keeps_its_drift_near_one_rounding() {
        // Each restriction blends points with weights summing to one, so
        // the bound adds a few roundings of the points a step (sixty steps
        // of some forty blends on points up to three: about 4e-12) and
        // does not grow by a factor.
        // Thirty halvings leave a box a billionth wide, far finer than the
        // hundred confusions the check stops at, and still a width the
        // parameters hold.
        let mut patch = bent(9, 8, 0.9, 3.0);
        for _ in 0..30 {
            patch = patch.halved(true).1;
            patch = patch.halved(false).0;
        }
        assert!(patch.drift < 1e-10, "drift {:e}", patch.drift);
        assert!(monotone_on(&patch, PLANE));
    }

    use num_rational::BigRational;

    fn rational(x: f64) -> BigRational {
        BigRational::from_float(x).unwrap_or_default()
    }

    /// A line of exact homogeneous points cut to `[a, b]` of its parameter
    /// by de Casteljau's construction in exact arithmetic.
    fn cut_exactly(
        line: &[[BigRational; 4]],
        a: &BigRational,
        b: &BigRational,
    ) -> Vec<[BigRational; 4]> {
        let split = |line: &[[BigRational; 4]], t: &BigRational, left: bool| {
            let mut work = line.to_vec();
            let n = work.len();
            let mut out = vec![work[if left { 0 } else { n - 1 }].clone()];
            for r in 1..n {
                for i in 0..n - r {
                    work[i] =
                        core::array::from_fn(|c| &work[i][c] + (&work[i + 1][c] - &work[i][c]) * t);
                }
                out.push(work[if left { 0 } else { n - 1 - r }].clone());
            }
            if !left {
                out.reverse();
            }
            out
        };
        let upper = split(line, b, true);
        split(&upper, &(a / b), false)
    }

    #[test]
    fn a_net_restricted_twice_lies_within_its_drift_of_the_exact_restriction() {
        // A rational patch of degree 4 by 3 cut to (0.1, 0.7) x (0.25, 0.9)
        // and then to (0.2, 0.5) x (0.3, 0.45) of the same labels: against
        // the exact cut of the first net to (0.2, 0.5) x (0.3, 0.45).
        #[allow(clippy::cast_precision_loss)]
        let net: Vec<Vec<Weighted<Point>>> = (0..5)
            .map(|i| {
                (0..4)
                    .map(|j| {
                        let (x, y) = (i as f64, j as f64);
                        let w = 1.0 + 0.3 * x - 0.2 * y + 0.1 * x * y;
                        Weighted {
                            scaled: Point::new(
                                (x / 3.0 + 7.1) * w,
                                (y * y / 7.0 - 2.3) * w,
                                (x * y / 11.0) * w,
                            ),
                            weight: w,
                        }
                    })
                    .collect()
            })
            .collect();
        let patch = Patch {
            net: net.clone(),
            u: (0.0, 1.0),
            v: (0.0, 1.0),
            drift: 0.0,
        };
        let cut = patch
            .restricted((0.1, 0.7), (0.25, 0.9))
            .restricted((0.2, 0.5), (0.3, 0.45));
        let exact: Vec<Vec<[BigRational; 4]>> = net
            .iter()
            .map(|row| {
                row.iter()
                    .map(|h| [h.scaled.x, h.scaled.y, h.scaled.z, h.weight].map(rational))
                    .collect()
            })
            .collect();
        let (ua, ub, va, vb) = (rational(0.2), rational(0.5), rational(0.3), rational(0.45));
        // Along u for each column, then along v for each row.
        let columns: Vec<Vec<[BigRational; 4]>> = (0..4)
            .map(|j| {
                let line: Vec<_> = exact.iter().map(|row| row[j].clone()).collect();
                cut_exactly(&line, &ua, &ub)
            })
            .collect();
        let drift = rational(cut.drift);
        let mut moved = false;
        for i in 0..5 {
            let row: Vec<_> = columns.iter().map(|c| c[i].clone()).collect();
            let truth = cut_exactly(&row, &va, &vb);
            for (j, t) in truth.iter().enumerate() {
                let h = cut.net[i][j];
                for (c, got) in [h.scaled.x, h.scaled.y, h.scaled.z, h.weight]
                    .into_iter()
                    .enumerate()
                {
                    let error = rational(got) - &t[c];
                    assert!(
                        -drift.clone() <= error && error <= drift,
                        "point {i} {j} coordinate {c}"
                    );
                    moved |= error != rational(0.0);
                }
            }
        }
        assert!(moved, "the cut rounded nowhere");
    }

    #[test]
    fn patches_apart_by_more_than_the_gap_are_parted_until_their_drift_closes_it() {
        // Two unit squares, z = 0 and z = 1e-6, weights two; a gap of 1e-7.
        let square = |z: f64, drift: f64| Patch {
            net: vec![
                vec![
                    Weighted {
                        scaled: Point::new(0.0, 0.0, 2.0 * z),
                        weight: 2.0,
                    },
                    Weighted {
                        scaled: Point::new(0.0, 2.0, 2.0 * z),
                        weight: 2.0,
                    },
                ],
                vec![
                    Weighted {
                        scaled: Point::new(2.0, 0.0, 2.0 * z),
                        weight: 2.0,
                    },
                    Weighted {
                        scaled: Point::new(2.0, 2.0, 2.0 * z),
                        weight: 2.0,
                    },
                ],
            ],
            u: (0.0, 1.0),
            v: (0.0, 1.0),
            drift,
        };
        assert!(parted(&square(0.0, 0.0), &square(1e-6, 0.0), 1e-7));
        // A drift of 6e-7 moves a Cartesian point by up to
        // 1.8 * 6e-7 * (1 + |x|) / (2 - 6e-7), 1.3e-6 at the far corner,
        // past the 9e-7 the gap leaves.
        let drifting = square(1e-6, 6e-7);
        assert!(drifting.cartesian_drift() > 9e-7);
        assert!(!parted(&square(0.0, 0.0), &drifting, 1e-7));
        // A weight within its drift of zero cannot be parted at all.
        assert!(square(1e-6, 2.0).cartesian_drift().is_infinite());
    }
}
