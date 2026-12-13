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
//!   polynomial on each patch, restated in Bernstein form, whose
//!   coefficients bound it. `L` is fitted to `DS` on both sides of any
//!   crease in `B`, so walls meeting at a corner are taken in stride.
//!
//! A pair neither test settles is halved, the larger box across its longer
//! side, until it is settled, Newton's method on `S(x) = S(y)` from two
//! apart boxes' middles lands on a common point (a crossing, at any angle),
//! or both shrink to a hundred confusions, which is reported as a meeting
//! that cannot be ruled out.

use ogeom_core::{OgeomResult, Tolerances};
use ogeom_geom::{BSplineSurface, Surface as _};
use ogeom_math::bspline::{BezierSegment, to_bezier_segments};
use ogeom_math::{KnotVector, Point, Vector, Weighted};

use super::inverted;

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

/// What rounding can move one term of a value read at a node by,
/// relative to the term's size, with room for the few operations that
/// make it.
const ROUNDING: f64 = 1e-13;

/// A box of the skin's rectangle inside one Bezier patch, with that
/// patch's control net restricted to it: `net[i][j]`, `i` along `u` and
/// `j` along `v`, homogeneous.
#[derive(Clone)]
struct Patch {
    net: Vec<Vec<Weighted<Point>>>,
    u: (f64, f64),
    v: (f64, f64),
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
    /// construction on the homogeneous points.
    fn restricted(&self, u: (f64, f64), v: (f64, f64)) -> Self {
        let local = |x: f64, (a, b): (f64, f64)| (x - a) / (b - a);
        let (s0, s1) = (local(u.0, self.u), local(u.1, self.u));
        let (t0, t1) = (local(v.0, self.v), local(v.1, self.v));
        let rows = self.net.len();
        let cols = self.net[0].len();
        let mut net = vec![Vec::with_capacity(cols); rows];
        for j in 0..cols {
            let line: Vec<_> = self.net.iter().map(|row| row[j]).collect();
            for (i, w) in segment(&line, s0, s1).into_iter().enumerate() {
                net[i].push(w);
            }
        }
        let net = net.iter().map(|row| segment(row, t0, t1)).collect();
        Self { net, u, v }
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

    /// This patch moved so its middle is the origin: the derivatives the
    /// same, the coefficients they are formed from as small as the patch,
    /// so rounding in them scales with the patch and not with how far it
    /// lies from the origin.
    fn centred(&self) -> Self {
        let shift = self.middle() - Point::ORIGIN;
        let net = self
            .net
            .iter()
            .map(|row| {
                row.iter()
                    .map(|w| Weighted {
                        scaled: w.scaled - shift * w.weight,
                        weight: w.weight,
                    })
                    .collect()
            })
            .collect();
        Self {
            net,
            u: self.u,
            v: self.v,
        }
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

fn lerp(a: Weighted<Point>, b: Weighted<Point>, x: f64) -> Weighted<Point> {
    let m = |p: f64, q: f64| p + (q - p) * x;
    Weighted {
        scaled: Point::new(
            m(a.scaled.x, b.scaled.x),
            m(a.scaled.y, b.scaled.y),
            m(a.scaled.z, b.scaled.z),
        ),
        weight: m(a.weight, b.weight),
    }
}

/// A Bezier line split at `x` by de Casteljau's construction.
fn split(line: &[Weighted<Point>], x: f64) -> (Vec<Weighted<Point>>, Vec<Weighted<Point>>) {
    let mut work = line.to_vec();
    let n = work.len();
    let mut left = Vec::with_capacity(n);
    let mut right = Vec::with_capacity(n);
    left.push(work[0]);
    right.push(work[n - 1]);
    for level in 1..n {
        for k in 0..n - level {
            work[k] = lerp(work[k], work[k + 1], x);
        }
        left.push(work[0]);
        right.push(work[n - 1 - level]);
    }
    right.reverse();
    (left, right)
}

/// A Bezier line over `[a, b]` of its parameter.
fn segment(line: &[Weighted<Point>], a: f64, b: f64) -> Vec<Weighted<Point>> {
    let upper = if b < 1.0 {
        split(line, b).0
    } else {
        line.to_vec()
    };
    if a > 0.0 {
        split(&upper, a / b).1
    } else {
        upper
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
/// patches' control points more than `gap` apart.
fn parted(a: &Patch, b: &Patch, gap: f64) -> bool {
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
        a1 + gap < b0 || b1 + gap < a0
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
/// entries of `L DS` are the polynomials `L (a_s w - a w_s) / width` and
/// `L (a_t w - a w_t) / height` of degree `2p` by `2q`; they are read at
/// that many points and restated in Bernstein form, which bound them. The
/// form is positive definite where both diagonal entries are positive
/// and their product beats the square of half the off-diagonal sum, so
/// it is where the diagonals' least coefficients do and their product
/// beats the square of the sum's largest, by a margin for rounding.
fn monotone_on(piece: &Patch, l: [Vector; 2]) -> bool {
    let piece = &piece.centred();
    let (p, q) = (piece.net.len() - 1, piece.net[0].len() - 1);
    let (du, dv) = (2 * p, 2 * q);
    let widths = (piece.u.1 - piece.u.0, piece.v.1 - piece.v.0);
    #[allow(clippy::cast_precision_loss)]
    let nodes = |d: usize| -> Vec<f64> { (0..=d).map(|k| k as f64 / d as f64).collect() };
    let (su, sv) = (nodes(du), nodes(dv));
    // The diagonal entries and half the off-diagonal sum of w^2 L DS at
    // each node.
    let mut values = vec![vec![[0.0; 3]; sv.len()]; su.len()];
    let mut largest = 0.0_f64;
    for (i, &s) in su.iter().enumerate() {
        for (j, &t) in sv.iter().enumerate() {
            let jet = piece.jet(s, t);
            let cu = (jet.a_s * jet.w - jet.a * jet.w_s) / widths.0;
            let cv = (jet.a_t * jet.w - jet.a * jet.w_t) / widths.1;
            let entry = [
                l[0].dot(cu),
                l[1].dot(cv),
                0.5 * (l[1].dot(cu) + l[0].dot(cv)),
            ];
            let scale = (l[0].magnitude() + l[1].magnitude()) * (cu.magnitude() + cv.magnitude());
            largest = largest.max(scale);
            values[i][j] = entry;
        }
    }
    let matrix = |nodes: &[f64], d: usize| -> Option<Vec<Vec<f64>>> {
        inverted(
            nodes
                .iter()
                .map(|&x| (0..=d).map(|k| bernstein(d, k, x)).collect())
                .collect(),
        )
        .ok()
    };
    let (Some(mu), Some(mv)) = (matrix(&su, du), matrix(&sv, dv)) else {
        return false;
    };
    let reach = |m: &[Vec<f64>]| {
        m.iter()
            .map(|row| row.iter().map(|x| x.abs()).sum::<f64>())
            .fold(0.0, f64::max)
    };
    // What rounding in the values and the restatement can move a
    // coefficient by.
    let margin = ROUNDING * reach(&mu) * reach(&mv) * largest;
    let mut low = [f64::INFINITY; 2];
    let mut off = 0.0_f64;
    for along_u in &mu {
        for along_v in &mv {
            let mut c = [0.0; 3];
            for (i, row) in values.iter().enumerate() {
                for (j, entry) in row.iter().enumerate() {
                    let k = along_u[i] * along_v[j];
                    for (x, e) in c.iter_mut().zip(entry) {
                        *x += k * e;
                    }
                }
            }
            low[0] = low[0].min(c[0] - margin);
            low[1] = low[1].min(c[1] - margin);
            off = off.max(c[2].abs() + margin);
        }
    }
    low[0] > 0.0 && low[1] > 0.0 && low[0] * low[1] > off * off
}

/// Whether two control lines on their knots are one curve: the same
/// knots, read over the unit interval, and the same Cartesian points with
/// one ratio between their weights.
fn one_curve(
    a: &[Weighted<Point>],
    ka: &KnotVector,
    b: &[Weighted<Point>],
    kb: &KnotVector,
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
        p.distance(q.point()) <= 1e-12 * size && (w / q.weight - ratio).abs() <= 1e-12 * ratio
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
                ) {
                    return Ok(Err(corner(a)?));
                }
            }
            if k + 1 < spans {
                let b = &surfaces[e][k + 1];
                if !one_curve(&row(a, true), a.u_knots(), &row(b, false), b.u_knots()) {
                    let ((u0, u1), (_, v1)) = a.domain();
                    return Ok(Err(a.point_at(f64::midpoint(u0, u1), v1, tol)?));
                }
            }
        }
    }
    let mut patches = Vec::new();
    for (e, faces) in surfaces.iter().enumerate() {
        for (k, surface) in faces.iter().enumerate() {
            let ((u0, u1), (v0, v1)) = surface.domain();
            #[allow(clippy::cast_precision_loss)]
            let (eu, kv) = (e as f64, k as f64);
            let at_u = |x: f64| eu + (x - u0) / (u1 - u0);
            let at_v = |x: f64| kv + (x - v0) / (v1 - v0);
            let grid = surface.grid();
            let (nu, nv) = (grid.u_count(), grid.v_count());
            // Along u for each row of v, then along v for each piece.
            let mut by_u: Vec<Vec<BezierSegment<Weighted<Point>>>> = Vec::with_capacity(nv);
            for j in 0..nv {
                let line: Vec<Weighted<Point>> = (0..nu).filter_map(|i| grid.get(i, j)).collect();
                by_u.push(to_bezier_segments(surface.u_knots(), &line, tol)?);
            }
            for (piece, (u_range, first)) in by_u[0].iter().enumerate() {
                let mut columns = Vec::with_capacity(first.len());
                for i in 0..first.len() {
                    let line: Vec<Weighted<Point>> =
                        by_u.iter().map(|row| row[piece].1[i]).collect();
                    columns.push(to_bezier_segments(surface.v_knots(), &line, tol)?);
                }
                for (along, (v_range, _)) in columns[0].iter().enumerate() {
                    patches.push(Patch {
                        net: columns.iter().map(|c| c[along].1.clone()).collect(),
                        u: (at_u(u_range.0), at_u(u_range.1)),
                        v: (at_v(v_range.0), at_v(v_range.1)),
                    });
                }
            }
        }
    }
    #[allow(clippy::cast_precision_loss)]
    let period = closed.then_some(count as f64);
    Ok(Ok(Chart { patches, period }))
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
