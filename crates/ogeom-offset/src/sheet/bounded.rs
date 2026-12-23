//! Floating-point arithmetic carrying a bound on its own rounding, and the
//! Bezier and Bernstein operations the skins' proofs build on it: knot
//! insertion to Bezier patches, de Casteljau splits, scaled Bernstein
//! products and numerators of rational derivatives.
//!
//! A polynomial in scaled Bernstein form has coefficient `c_ij` times
//! `C(n, i) C(m, j)`, so the product of two is a plain convolution and a
//! coefficient's sign is its standard one's. [`standard`] divides the
//! binomials back out where coefficients are read as bounds on values.

use ogeom_geom::BSplineCurve;
use ogeom_math::KnotVector;

/// The unit roundoff, `2^-53`.
const UNIT: f64 = f64::EPSILON / 2.0;

/// The smallest subnormal, `2^-1074`: an underflowing product or quotient
/// loses at most half of it beyond its relative rounding.
const TINY: f64 = f64::from_bits(1);

/// The most rounding `v` to the nearest float moved it by: `u |v|`, and
/// what that term itself loses where it underflows.
fn rounding(v: f64) -> f64 {
    let x = UNIT * v.abs();
    x + lost(x, v, 1.0)
}

/// What a product or quotient `x` of `a` and `b` may have lost to
/// underflow: nothing when an operand is zero (the result is exact) or
/// `x` is normal, [`TINY`] otherwise.
fn lost(x: f64, a: f64, b: f64) -> f64 {
    if a == 0.0 || b == 0.0 || x.abs() >= f64::MIN_POSITIVE {
        0.0
    } else {
        TINY
    }
}

/// How many roundings one operation adds to the longest chain computing
/// a [`Bounded`]'s bound: at most six for the bound's own sums and
/// products, and two more for an underflow's loss and the rounding of
/// the value it is read against.
const STEP: u32 = 8;

/// A float carried with a bound on its rounding: `v` lies within `e` of
/// the exact value of the same computation on the same inputs, once `e`
/// is read through [`Bounded::bound`].
///
/// Each operation adds the operands' bounds as they propagate and the
/// rounding of the result, `u |v|` with `u` the unit roundoff, the first
/// order and second order terms in full:
///
/// - `a + b`: `e_a + e_b + u |v|`;
/// - `a b`: `|a| e_b + |b| e_a + e_a e_b + u |v|`, its chain the two
///   operands' chains end to end for the `e_a e_b` term;
/// - `a / b`, for `|b| > E_b`: `(e_a + |v| E_b) / (|b| - E_b) + u |v|`, with
///   `E_b` the divisor's bound as read ([`Bounded::bound`]): a smaller
///   divisor bound would enlarge `|b| - E_b`, which no factor on the
///   chain covers.
///
/// Products and quotients whose operands are not zero add [`TINY`] for
/// each of their own and their bound's terms that underflows. The bound is itself
/// computed in floating point from non-negative terms, so it falls short
/// of its exact value by at most a factor `(1 - u)^k`, `k` the roundings
/// along its longest chain ([`STEP`] per operation); [`Bounded::bound`]
/// returns `1.01 e`, which covers that while `k u <= 1e-3`.
#[derive(Clone, Copy, Debug)]
pub(super) struct Bounded {
    pub(super) v: f64,
    e: f64,
    k: u32,
}

impl Bounded {
    pub(super) const fn exact(v: f64) -> Self {
        Self { v, e: 0.0, k: 0 }
    }

    #[allow(clippy::cast_precision_loss)]
    pub(super) fn count(n: usize) -> Self {
        // Exact below `2^53`, far past any degree read here.
        Self::exact(n as f64)
    }

    pub(super) fn add(self, o: Self) -> Self {
        let v = self.v + o.v;
        Self {
            v,
            e: self.e + o.e + rounding(v),
            k: self.k.max(o.k).saturating_add(STEP),
        }
    }

    pub(super) fn neg(self) -> Self {
        Self { v: -self.v, ..self }
    }

    pub(super) fn sub(self, o: Self) -> Self {
        self.add(o.neg())
    }

    pub(super) fn mul(self, o: Self) -> Self {
        let v = self.v * o.v;
        let (x, y, z) = (self.v.abs() * o.e, o.v.abs() * self.e, self.e * o.e);
        let lost = lost(v, self.v, o.v)
            + lost(x, self.v, o.e)
            + lost(y, o.v, self.e)
            + lost(z, self.e, o.e);
        Self {
            v,
            e: x + y + z + rounding(v) + lost,
            k: self.k.saturating_add(o.k).saturating_add(STEP),
        }
    }

    pub(super) fn div(self, o: Self) -> Self {
        let v = self.v / o.v;
        let divisor = o.bound();
        let room = o.v.abs() - divisor;
        let e = if room > 0.0 {
            let carried = v.abs() * divisor;
            let moved = (self.e + carried) / room;
            moved
                + rounding(v)
                + lost(v, self.v, 1.0)
                + lost(carried, v, divisor)
                + lost(moved, self.e + carried, 1.0)
        } else {
            f64::INFINITY
        };
        Self {
            v,
            e,
            k: self.k.max(o.k).saturating_add(STEP),
        }
    }

    /// How far rounding can have moved `v`; infinite where that cannot be
    /// stated.
    pub(super) fn bound(self) -> f64 {
        let chain = f64::from(self.k) * UNIT;
        if chain > 1e-3 || !self.v.is_finite() || !self.e.is_finite() {
            return f64::INFINITY;
        }
        1.01 * self.e
    }
}

/// A homogeneous control point, `(w x, w y, w z, w)`.
pub(super) type Point4 = [Bounded; 4];

/// A control net indexed `[x][y]`, `x` the parameter read.
pub(super) type Grid = Vec<Vec<Point4>>;

/// A polynomial in scaled Bernstein form, indexed `[x][y]`.
pub(super) type Scaled = Vec<Vec<Bounded>>;

/// The Bezier pieces of a net along `x` between consecutive `breaks`:
/// each break inserted until it is `p` deep, after which the `p + 1`
/// points over a span are its Bezier points.
pub(super) fn pieces(knots: &KnotVector, mut grid: Grid, breaks: &[f64]) -> Vec<Grid> {
    let p = knots.degree();
    let mut u = knots.knots().to_vec();
    for &t in breaks {
        while u.iter().filter(|&&x| x == t).count() < p {
            insert(&mut u, p, &mut grid, t);
        }
    }
    breaks
        .windows(2)
        .map(|w| {
            let k = u.partition_point(|&x| x <= w[0]) - 1;
            grid[k - p..=k].to_vec()
        })
        .collect()
}

/// Insert `t` once into `knots`, of degree `p`, refining the net along
/// `x`: Boehm's insertion, each new point `a P_i + b P_(i-1)` with
/// `a = (t - U_i) / (U_(i+p) - U_i)` and `b = (U_(i+p) - t) / (U_(i+p) - U_i)`,
/// both read from the knots so neither is the other's rounded complement.
pub(super) fn insert(knots: &mut Vec<f64>, p: usize, grid: &mut Grid, t: f64) {
    let k = knots.partition_point(|&x| x <= t) - 1;
    let already = knots[..=k].iter().rev().take_while(|&&x| x == t).count();
    let at = Bounded::exact(t);
    let mut out = Vec::with_capacity(grid.len() + 1);
    for i in 0..=grid.len() {
        if i + p <= k {
            out.push(grid[i].clone());
        } else if i + already > k {
            out.push(grid[i - 1].clone());
        } else {
            let (lo, hi) = (Bounded::exact(knots[i]), Bounded::exact(knots[i + p]));
            let width = hi.sub(lo);
            let (a, b) = (at.sub(lo).div(width), hi.sub(at).div(width));
            out.push(
                grid[i]
                    .iter()
                    .zip(&grid[i - 1])
                    .map(|(x, y)| core::array::from_fn(|c| x[c].mul(a).add(y[c].mul(b))))
                    .collect(),
            );
        }
    }
    knots.insert(k + 1, t);
    *grid = out;
}

pub(super) fn transposed<T: Clone>(grid: &[Vec<T>]) -> Vec<Vec<T>> {
    (0..grid[0].len())
        .map(|j| grid.iter().map(|row| row[j].clone()).collect())
        .collect()
}

/// A Bezier net halved along `x` by de Casteljau's construction at one
/// half.
pub(super) fn halved(grid: &Grid) -> (Grid, Grid) {
    let half = Bounded::exact(0.5);
    let n = grid.len() - 1;
    let mut work = grid.clone();
    let mut left = vec![work[0].clone()];
    let mut right = vec![work[n].clone()];
    for r in 1..=n {
        for i in 0..=n - r {
            work[i] = work[i]
                .iter()
                .zip(&work[i + 1])
                .map(|(a, b)| core::array::from_fn(|c| a[c].add(b[c]).mul(half)))
                .collect();
        }
        left.push(work[0].clone());
        right.push(work[n - r].clone());
    }
    right.reverse();
    (left, right)
}

/// A Bezier net's four quarters: low `x` low `y`, low `x` high `y`, high
/// `x` low `y`, high `x` high `y`.
pub(super) fn quarters(grid: &Grid) -> [Grid; 4] {
    let (low, high) = halved(grid);
    let split = |g: &Grid| {
        let (a, b) = halved(&transposed(g));
        (transposed(&a), transposed(&b))
    };
    let ((a, b), (c, d)) = (split(&low), split(&high));
    [a, b, c, d]
}

/// `C(n, i)`: exact in integers, carried with its rounding past `2^53`.
pub(super) fn choose(n: usize, i: usize) -> Bounded {
    let exact = (0..i).try_fold(1_u128, |c, r| {
        Some(c.checked_mul(u128::try_from(n - r).ok()?)? / u128::try_from(r + 1).ok()?)
    });
    match exact {
        #[allow(clippy::cast_precision_loss)]
        Some(c) if c <= 1 << 53 => Bounded::exact(c as f64),
        _ => (0..i).fold(Bounded::exact(1.0), |c, r| {
            c.mul(Bounded::count(n - r)).div(Bounded::count(r + 1))
        }),
    }
}

/// `A_x W - A W_x` over a Bezier patch in scaled Bernstein form, less the
/// positive factor `p / (x1 - x0)` the derivative's control points carry.
/// Of degree `2p - 1` along `x` and `2q` across.
pub(super) fn numerator(grid: &Grid) -> [Scaled; 3] {
    let (p, q) = (grid.len() - 1, grid[0].len() - 1);
    let scale = |rows: &[Vec<Bounded>], n: usize| -> Scaled {
        rows.iter()
            .enumerate()
            .map(|(i, row)| {
                let along = choose(n, i);
                row.iter()
                    .enumerate()
                    .map(|(j, c)| c.mul(along.mul(choose(q, j))))
                    .collect()
            })
            .collect()
    };
    let coordinate = |c: usize| -> (Scaled, Scaled) {
        let points: Vec<Vec<Bounded>> = grid
            .iter()
            .map(|row| row.iter().map(|w| w[c]).collect())
            .collect();
        let legs: Vec<Vec<Bounded>> = points
            .windows(2)
            .map(|w| w[1].iter().zip(&w[0]).map(|(b, a)| b.sub(*a)).collect())
            .collect();
        (scale(&points, p), scale(&legs, p - 1))
    };
    let (weight, weight_x) = coordinate(3);
    core::array::from_fn(|c| {
        let (a, a_x) = coordinate(c);
        let first = convolved(&a_x, &weight);
        let second = convolved(&a, &weight_x);
        first
            .iter()
            .zip(&second)
            .map(|(r, s)| r.iter().zip(s).map(|(x, y)| x.sub(*y)).collect())
            .collect()
    })
}

/// The product of two polynomials in scaled Bernstein form.
pub(super) fn convolved(a: &Scaled, b: &Scaled) -> Scaled {
    let (nx, ny) = (a.len() + b.len() - 1, a[0].len() + b[0].len() - 1);
    let mut out = vec![vec![Bounded::exact(0.0); ny]; nx];
    for (i, ra) in a.iter().enumerate() {
        for (j, ca) in ra.iter().enumerate() {
            for (k, rb) in b.iter().enumerate() {
                for (l, cb) in rb.iter().enumerate() {
                    out[i + k][j + l] = out[i + k][j + l].add(ca.mul(*cb));
                }
            }
        }
    }
    out
}

/// The distinct knots of two vectors over their shared domain, ends
/// included, in order.
pub(super) fn breaks(a: &KnotVector, b: &KnotVector) -> Vec<f64> {
    let (lo, hi) = a.domain();
    let mut out: Vec<f64> = a
        .knots()
        .iter()
        .chain(b.knots())
        .copied()
        .filter(|&t| lo <= t && t <= hi)
        .collect();
    out.sort_by(f64::total_cmp);
    out.dedup();
    out
}

/// The Bezier patches of a net between consecutive `bx` and `by`,
/// `[x piece][y piece]`.
pub(super) fn patches(
    kx: &KnotVector,
    ky: &KnotVector,
    grid: Grid,
    bx: &[f64],
    by: &[f64],
) -> Vec<Vec<Grid>> {
    pieces(kx, grid, bx)
        .into_iter()
        .map(|strip| {
            pieces(ky, transposed(&strip), by)
                .iter()
                .map(|p| transposed(p))
                .collect()
        })
        .collect()
}

impl Bounded {
    /// `v`, known to lie within `e` of the value it stands for.
    pub(super) const fn within(v: f64, e: f64) -> Self {
        Self { v, e, k: 0 }
    }
}

/// A Bezier net split along `x` at `t` by de Casteljau's construction,
/// each step `(1 - t) a + t b`: the pieces over `[0, t]` and `[t, 1]`. A
/// bound on `t` is carried into the points, so they are bounded against
/// the split at `t`'s exact value. Written as a blend with weights summing
/// to one, each step's bound is the blend of its operands' bounds plus its
/// own rounding, so a deep subdivision adds bounds and does not multiply
/// them.
pub(super) fn split(grid: &Grid, t: Bounded) -> (Grid, Grid) {
    let n = grid.len() - 1;
    let rest = Bounded::exact(1.0).sub(t);
    let mut work = grid.clone();
    let mut left = vec![work[0].clone()];
    let mut right = vec![work[n].clone()];
    for r in 1..=n {
        for i in 0..=n - r {
            work[i] = work[i]
                .iter()
                .zip(&work[i + 1])
                .map(|(a, b)| core::array::from_fn(|c| a[c].mul(rest).add(b[c].mul(t))))
                .collect();
        }
        left.push(work[0].clone());
        right.push(work[n - r].clone());
    }
    right.reverse();
    (left, right)
}

/// A Bezier net along `x` over `[a, b]` of its parameter, the ends
/// carried with their bounds.
pub(super) fn segment(grid: &Grid, a: Bounded, b: Bounded) -> Grid {
    let whole = |x: Bounded, end: f64| x.v == end && x.bound() == 0.0;
    let upper = if whole(b, 1.0) {
        grid.clone()
    } else {
        split(grid, b).0
    };
    if whole(a, 0.0) {
        upper
    } else {
        split(&upper, a.div(b)).1
    }
}

/// Coefficients in scaled Bernstein form restated in the standard form,
/// each a bound on the polynomial's values: the binomials divided out.
pub(super) fn standard(scaled: &Scaled) -> Scaled {
    let (n, m) = (scaled.len() - 1, scaled[0].len() - 1);
    scaled
        .iter()
        .enumerate()
        .map(|(i, row)| {
            let along = choose(n, i);
            row.iter()
                .enumerate()
                .map(|(j, c)| c.div(along.mul(choose(m, j))))
                .collect()
        })
        .collect()
}

/// A polynomial in scaled Bernstein form raised one degree along `x`
/// (`along`) or across: times `(1 - x) + x`, a convolution with `[1, 1]`.
pub(super) fn raised(scaled: &Scaled, along: bool) -> Scaled {
    let one = Bounded::exact(1.0);
    let unit = if along {
        vec![vec![one], vec![one]]
    } else {
        vec![vec![one, one]]
    };
    convolved(scaled, &unit)
}

/// A net's points as floats and the largest bound on any of their
/// coordinates.
pub(super) fn settled(grid: &Grid) -> (Vec<Vec<[f64; 4]>>, f64) {
    let mut drift = 0.0_f64;
    let points = grid
        .iter()
        .map(|row| {
            row.iter()
                .map(|p| {
                    core::array::from_fn(|c| {
                        drift = drift.max(p[c].bound());
                        p[c].v
                    })
                })
                .collect()
        })
        .collect();
    (points, drift)
}

/// `D_A W - A D_W` over a Bezier line of homogeneous points `line` and
/// one `across` of differences on the same knots, in scaled Bernstein
/// form along `x` (one wide across): of degree `2p`.
pub(super) fn leaning(line: &[Point4], across: &[Point4]) -> [Scaled; 3] {
    let p = line.len() - 1;
    let scale = |points: &[Point4], c: usize| -> Scaled {
        points
            .iter()
            .enumerate()
            .map(|(i, w)| vec![w[c].mul(choose(p, i))])
            .collect()
    };
    let (w, dw) = (scale(line, 3), scale(across, 3));
    core::array::from_fn(|c| {
        let first = convolved(&scale(across, c), &w);
        let second = convolved(&scale(line, c), &dw);
        first
            .iter()
            .zip(&second)
            .map(|(r, s)| r.iter().zip(s).map(|(x, y)| x.sub(*y)).collect())
            .collect()
    })
}

/// The sum of two polynomials of one degree in scaled Bernstein form.
pub(super) fn summed(a: &Scaled, b: &Scaled) -> Scaled {
    a.iter()
        .zip(b)
        .map(|(r, s)| r.iter().zip(s).map(|(x, y)| x.add(*y)).collect())
        .collect()
}

/// `sum_c k_c f_c` for float constants `k` and polynomials `f` of one
/// degree in scaled Bernstein form.
pub(super) fn dotted(k: [f64; 3], f: &[Scaled; 3]) -> Scaled {
    let term = |c: usize| -> Scaled {
        f[c].iter()
            .map(|r| r.iter().map(|x| x.mul(Bounded::exact(k[c]))).collect())
            .collect()
    };
    summed(&summed(&term(0), &term(1)), &term(2))
}

/// The cross product of two vector polynomials in scaled Bernstein form.
pub(super) fn crossed(a: &[Scaled; 3], b: &[Scaled; 3]) -> [Scaled; 3] {
    let minus = |x: &Scaled, y: &Scaled| -> Scaled {
        x.iter()
            .zip(y)
            .map(|(r, s)| r.iter().zip(s).map(|(p, q)| p.sub(*q)).collect())
            .collect()
    };
    core::array::from_fn(|c| {
        let (i, j) = ((c + 1) % 3, (c + 2) % 3);
        minus(&convolved(&a[i], &b[j]), &convolved(&a[j], &b[i]))
    })
}

/// The dot product of two vector polynomials in scaled Bernstein form.
pub(super) fn dot(a: &[Scaled; 3], b: &[Scaled; 3]) -> Scaled {
    summed(
        &summed(&convolved(&a[0], &b[0]), &convolved(&a[1], &b[1])),
        &convolved(&a[2], &b[2]),
    )
}

/// A Bezier net along `x` raised one degree: each new point the blend
/// `i / (p + 1)` of the point before and the rest of the point at `i`.
fn elevated(grid: &Grid) -> Grid {
    let p = grid.len() - 1;
    let up = Bounded::count(p + 1);
    (0..=p + 1)
        .map(|i| {
            if i == 0 {
                return grid[0].clone();
            }
            if i == p + 1 {
                return grid[p].clone();
            }
            let (a, b) = (Bounded::count(i).div(up), Bounded::count(p + 1 - i).div(up));
            grid[i]
                .iter()
                .zip(&grid[i - 1])
                .map(|(x, y)| core::array::from_fn(|c| y[c].mul(a).add(x[c].mul(b))))
                .collect()
        })
        .collect()
}

/// `|v|` rounded up, from components that are bounds themselves.
pub(super) fn norm_up(v: [f64; 3]) -> f64 {
    let sum = v
        .iter()
        .fold(0.0_f64, |s, x| (s + (x * x).next_up()).next_up());
    sum.sqrt().next_up()
}

/// A bound on how far `replaced` lies from `original` at any one
/// parameter of the domain both span, or infinity.
///
/// Both are cut into Bezier pieces at every knot either has, and the
/// lower degree is raised, so each pair of pieces shares one Bernstein
/// basis `B_i`. Measured from a point `c`, write `Q_i` and `w_i` for a
/// piece of `original` (homogeneous points less `w_i c`), `Q'_i`, `w'_i`
/// for one of `replaced` and `C'` for its point. Then
/// `W (C - C') = sum B_i (Q_i - Q'_i) + sum B_i (w'_i - w_i) C'` with
/// `W = sum B_i w_i`. The basis is nonnegative with unit sum and the
/// weights are positive, so `|C - C'|` is at most
/// `(max |Q_i - Q'_i| + max |w_i - w'_i| max |C'|) / min w_i`, with `|C'|`
/// bounded by its points' hull. Every piece is computed with its rounding
/// carried, so the bound holds for the exact pieces.
pub(super) fn gap(original: &BSplineCurve, replaced: &BSplineCurve) -> f64 {
    if original.knots().domain() != replaced.knots().domain() {
        return f64::INFINITY;
    }
    let origin = original.control_points()[0].point().to_array();
    let net = |curve: &BSplineCurve| -> Grid {
        curve
            .control_points()
            .iter()
            .map(|w| {
                let weight = Bounded::exact(w.weight);
                let s = w.scaled.to_array();
                let [x, y, z] = core::array::from_fn(|c| {
                    Bounded::exact(s[c]).sub(weight.mul(Bounded::exact(origin[c])))
                });
                vec![[x, y, z, weight]]
            })
            .collect()
    };
    let cuts = breaks(original.knots(), replaced.knots());
    let ours = pieces(original.knots(), net(original), &cuts);
    let theirs = pieces(replaced.knots(), net(replaced), &cuts);
    ours.into_iter()
        .zip(theirs)
        .map(|(a, b)| apart(a, b))
        .fold(0.0, f64::max)
}

/// A bound on how far two rational Bezier nets over one parameter lie
/// apart at any one parameter, by [`gap`]'s argument, or infinity. Both
/// are measured from the same point.
pub(super) fn apart(mut a: Grid, mut b: Grid) -> f64 {
    while a.len() < b.len() {
        a = elevated(&a);
    }
    while b.len() < a.len() {
        b = elevated(&b);
    }
    // NaN never wins a `max`, so read it as unbounded.
    let upper = |x: Bounded| {
        let u = (x.v.abs() + x.bound()).next_up();
        if u.is_nan() { f64::INFINITY } else { u }
    };
    let (mut moved, mut reweighed, mut reach) = (0.0_f64, 0.0_f64, 0.0_f64);
    let mut lightest = f64::INFINITY;
    for (p, q) in a.iter().zip(&b) {
        let (p, q) = (p[0], q[0]);
        moved = moved.max(norm_up(core::array::from_fn(|c| upper(p[c].sub(q[c])))));
        reweighed = reweighed.max(upper(p[3].sub(q[3])));
        let (low, room) = (
            (p[3].v - p[3].bound()).next_down(),
            (q[3].v - q[3].bound()).next_down(),
        );
        if !(low > 0.0 && room > 0.0) {
            return f64::INFINITY;
        }
        lightest = lightest.min(low);
        reach = reach.max(norm_up(core::array::from_fn(|c| {
            (upper(q[c]) / room).next_up()
        })));
    }
    let piece = ((moved + (reweighed * reach).next_up()).next_up() / lightest).next_up();
    if piece.is_nan() { f64::INFINITY } else { piece }
}

/// The distinct knots of a vector over its domain, ends included, each
/// with the exact value `exact` gives its first copy.
fn breaks_within(knots: &KnotVector, exact: &[Bounded]) -> Vec<(f64, Bounded)> {
    let (lo, hi) = knots.domain();
    let mut out: Vec<(f64, Bounded)> = Vec::new();
    for (&t, &at) in knots.knots().iter().zip(exact) {
        if lo <= t && t <= hi && out.last().is_none_or(|last| last.0 != t) {
            out.push((t, at));
        }
    }
    out
}

/// The Bezier pieces of a curve's net between its distinct knots, as
/// [`pieces`] cuts them, for knots whose exact values are known only
/// within bounds: `exact[i]` stands for knot `i`. The exact knots keep
/// the stored ones' order and multiplicities, so each piece bounds the
/// exact curve's Bezier net over the matching exact span. Each piece
/// comes with a lower bound on that span's length.
pub(super) fn pieces_within(
    knots: &KnotVector,
    exact: &[Bounded],
    mut grid: Grid,
) -> Vec<(Grid, f64)> {
    let p = knots.degree();
    let cuts = breaks_within(knots, exact);
    let mut u = knots.knots().to_vec();
    let mut values = exact.to_vec();
    for &(t, at) in &cuts {
        while u.iter().filter(|&&x| x == t).count() < p {
            let k = u.partition_point(|&x| x <= t) - 1;
            let already = u[..=k].iter().rev().take_while(|&&x| x == t).count();
            let mut out = Vec::with_capacity(grid.len() + 1);
            for i in 0..=grid.len() {
                if i + p <= k {
                    out.push(grid[i].clone());
                } else if i + already > k {
                    out.push(grid[i - 1].clone());
                } else {
                    let (lo, hi) = (values[i], values[i + p]);
                    let width = hi.sub(lo);
                    let (a, b) = (at.sub(lo).div(width), hi.sub(at).div(width));
                    out.push(
                        grid[i]
                            .iter()
                            .zip(&grid[i - 1])
                            .map(|(x, y)| core::array::from_fn(|c| x[c].mul(a).add(y[c].mul(b))))
                            .collect(),
                    );
                }
            }
            u.insert(k + 1, t);
            values.insert(k + 1, at);
            grid = out;
        }
    }
    cuts.windows(2)
        .map(|w| {
            let k = u.partition_point(|&x| x <= w[0].0) - 1;
            let span = w[1].1.sub(w[0].1);
            (
                grid[k - p..=k].to_vec(),
                (span.v - span.bound()).next_down(),
            )
        })
        .collect()
}

/// A bound on the speed of a rational Bezier curve whose net is `grid`
/// over a span at least `span` long, or infinity. Its derivative is
/// `(A' W - A W') / W²`, and the numerator is `p / span` times a
/// Bernstein polynomial bounded by its coefficients ([`numerator`]).
pub(super) fn speed(grid: &Grid, span: f64) -> f64 {
    let p = grid.len() - 1;
    let low = grid
        .iter()
        .map(|row| (row[0][3].v - row[0][3].bound()).next_down())
        .fold(f64::INFINITY, f64::min);
    if !(low > 0.0 && span > 0.0) {
        return f64::INFINITY;
    }
    let along = numerator(grid).map(|c| {
        standard(&c)
            .iter()
            .flatten()
            .map(|x| (x.v.abs() + x.bound()).next_up())
            .fold(0.0, f64::max)
    });
    #[allow(clippy::cast_precision_loss)]
    let degree = p as f64;
    let top = (degree * norm_up(along)).next_up();
    let fast = ((top / span).next_up() / (low * low).next_down()).next_up();
    if fast.is_nan() { f64::INFINITY } else { fast }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_bound_covers_the_exact_error_of_a_chain_of_products_sums_and_quotients() {
        use num_bigint::BigInt;
        use num_rational::BigRational;
        let exact = |x: f64| {
            BigRational::from_float(x).unwrap_or_else(|| BigRational::from_integer(BigInt::from(0)))
        };
        // A Horner chain with a quotient at every step, on inputs that
        // round at every operation.
        let inputs = [0.1, 1.0 / 3.0, -0.7, 2.0 / 7.0, 1e-3, 5.5, -1.0 / 9.0, 0.37];
        let at = Bounded::exact(0.913);
        let mut chain = Bounded::exact(inputs[0]);
        let mut truth = exact(inputs[0]);
        let x = exact(0.913);
        let mut rounded = false;
        for &c in &inputs[1..] {
            let d = Bounded::exact(1.0 + c * c);
            chain = chain.mul(at).add(Bounded::exact(c)).div(d);
            truth = (truth * x.clone() + exact(c)) / exact(1.0 + c * c);
            let error = exact(chain.v) - truth.clone();
            let bound = exact(chain.bound());
            assert!(
                -bound.clone() <= error && error <= bound,
                "the error passes the bound {:e}",
                chain.bound()
            );
            assert!(
                chain.bound() <= 1e-13 * chain.v.abs(),
                "{:e}",
                chain.bound()
            );
            rounded |= error != exact(0.0);
        }
        assert!(rounded, "the chain rounded nowhere");
    }

    #[test]
    fn bezier_pieces_by_knot_insertion_lie_within_their_bounds_of_the_exact_ones() {
        use num_rational::BigRational;
        let exact = |x: f64| BigRational::from_float(x).unwrap_or_default();
        // A quadratic line on knots 0.37 and 0.81, cut into its three
        // Bezier pieces, against Boehm's insertion in exact arithmetic.
        let knots = [0.0, 0.0, 0.0, 0.37, 0.81, 1.0, 1.0, 1.0];
        let points = [0.3, -1.7, 2.9, 0.1, 5.3];
        let grid: Grid = points
            .iter()
            .map(|&x| vec![[x, 2.0 * x, -x, 1.0 + x * x].map(Bounded::exact)])
            .collect();
        let vector = KnotVector::new(knots.to_vec(), 2).unwrap_or_else(|e| panic!("{e}"));
        let got = pieces(&vector, grid, &breaks(&vector, &vector));
        let mut u: Vec<BigRational> = knots.iter().map(|&k| exact(k)).collect();
        let mut line: Vec<[BigRational; 4]> = points
            .iter()
            .map(|&x| [x, 2.0 * x, -x, 1.0 + x * x].map(exact))
            .collect();
        for t in [0.37, 0.81] {
            let t = exact(t);
            let k = u.iter().rposition(|x| *x <= t).unwrap_or(0);
            let mut out = Vec::with_capacity(line.len() + 1);
            for i in 0..=line.len() {
                if i + 2 <= k {
                    out.push(line[i].clone());
                } else if i > k - 1 {
                    out.push(line[i - 1].clone());
                } else {
                    let a = (&t - &u[i]) / (&u[i + 2] - &u[i]);
                    out.push(core::array::from_fn(|c| {
                        &line[i][c] * &a + &line[i - 1][c] * (exact(1.0) - &a)
                    }));
                }
            }
            u.insert(k + 1, t);
            line = out;
        }
        let mut moved = false;
        for (k, piece) in got.iter().enumerate() {
            for (i, point) in piece.iter().enumerate() {
                for (c, x) in point[0].iter().enumerate() {
                    let error = exact(x.v) - &line[2 * k + i][c];
                    let room = exact(x.bound());
                    assert!(
                        -room.clone() <= error && error <= room,
                        "piece {k} point {i}"
                    );
                    moved |= error != exact(0.0);
                }
            }
        }
        assert!(moved, "the insertion rounded nowhere");
    }

    #[test]
    #[allow(clippy::unwrap_used, reason = "test code")]
    fn a_knot_moved_beside_a_short_span_is_bounded_by_the_jump_it_carries() {
        use ogeom_core::Tolerances;
        use ogeom_math::{Point, Weighted};
        let curve = |knot: f64| {
            let knots = KnotVector::new(vec![0., 0., knot, 0.5 + 2e-12, 1., 1.], 1).unwrap();
            let poles = [0., 10., 110., 120.].map(|z| {
                Weighted::new(Point::new(0., 0., z), 1., Tolerances::millimetres()).unwrap()
            });
            BSplineCurve::rational(knots, poles.to_vec()).unwrap()
        };
        let moved = 0.5 + 7. * UNIT;
        let (original, snapped) = (curve(moved), curve(0.5));
        // Both are piecewise linear, so they differ most at a knot: at
        // `moved` the original is at 10, the snapped curve a fraction
        // `(moved - 0.5) / (0.5 + 2e-12 - 0.5)` of the way up the jump.
        let exact = 100. * (moved - 0.5) / ((0.5 + 2e-12) - 0.5);
        let bound = gap(&original, &snapped);
        assert!(bound >= exact * (1. - 1e-12), "{bound} < {exact}");
        assert!(bound <= exact * 1.01, "{bound} is loose against {exact}");
        assert!(gap(&original, &original) < 1e-12);
    }
}
