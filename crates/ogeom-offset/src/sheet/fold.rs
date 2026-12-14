//! Whether a skin runs the same way as another along one parameter: a
//! proof on their control nets, with every rounding bounded.
//!
//! With `S = A / W` a skin in homogeneous form and `x` the parameter read,
//! `W^2 S_x = A_x W - A W_x`, a polynomial over each Bezier patch of the
//! net. Over a patch the sign of `S_x . F_x`, `F` the skin read against,
//! is the sign of the product of the two numerators, again a polynomial.
//! The patches are cut out of the nets by knot insertion at the knots of
//! both skins each way, so a knot where a skin is only continuous parts
//! two patches and each reads its own side. The product is formed in
//! scaled Bernstein form, coefficient `c_ij` times `C(n, i) C(m, j)`, in
//! which a product of polynomials is a plain convolution and a sign is
//! unchanged. Every coefficient positive proves the product positive over
//! the patch.
//!
//! Each number is carried with a bound on how far rounding has moved it
//! from the exact value of the same computation on the input nets
//! ([`Bounded`]), so a coefficient is positive when it clears its bound.
//! No collocation and no inverse are taken.

use ogeom_core::{OgeomResult, ogeom_bail};
use ogeom_math::{KnotVector, Point, Weighted};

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

/// How far below zero the product across may read and pass, as a share
/// of the patch's largest scaled coefficient `M`. This is a tolerance for
/// the net's own construction, not a proof: a run-in leaving square to
/// the spine has the product zero along that row in exact geometry, and
/// its net, built in floating point, reads about `1e-19 M` there.
///
/// What passes: every coefficient of a passing patch is exactly at least
/// `-(FLUSH M + 2E)`, `E` the largest rounding bound on the patch, and the
/// scaled basis sums to at most one, so the product is at least that over
/// the whole patch. With `S_x = (p / D) N_S / W^2`, `p` the skin's degree
/// across, `D` the patch's width and `W` the skin's weight, and the same
/// for the rigid skin `F`, the run-in's slope along the rigid sweep's
/// direction is at least `-(FLUSH M + 2E) p / (D W^2 |N_F|)`. Over the
/// patch it turns back along the sweep by at most
/// `(FLUSH M + 2E) p / min(W^2 |N_F|)`. `M` grows with the binomials of
/// the product's degree, so on a patch whose numerators are large
/// against their dot product (a run-in leaving obliquely) this can refuse
/// more than the run-in's own rounding.
const FLUSH: f64 = 1e-14;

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
struct Bounded {
    v: f64,
    e: f64,
    k: u32,
}

impl Bounded {
    const fn exact(v: f64) -> Self {
        Self { v, e: 0.0, k: 0 }
    }

    #[allow(clippy::cast_precision_loss)]
    fn count(n: usize) -> Self {
        // Exact below `2^53`, far past any degree read here.
        Self::exact(n as f64)
    }

    fn add(self, o: Self) -> Self {
        let v = self.v + o.v;
        Self {
            v,
            e: self.e + o.e + rounding(v),
            k: self.k.max(o.k).saturating_add(STEP),
        }
    }

    fn neg(self) -> Self {
        Self { v: -self.v, ..self }
    }

    fn sub(self, o: Self) -> Self {
        self.add(o.neg())
    }

    fn mul(self, o: Self) -> Self {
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

    fn div(self, o: Self) -> Self {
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
    fn bound(self) -> f64 {
        let chain = f64::from(self.k) * UNIT;
        if chain > 1e-3 || !self.v.is_finite() || !self.e.is_finite() {
            return f64::INFINITY;
        }
        1.01 * self.e
    }
}

/// A homogeneous control point, `(w x, w y, w z, w)`.
type Point4 = [Bounded; 4];

/// A control net indexed `[x][y]`, `x` the parameter read.
type Grid = Vec<Vec<Point4>>;

/// A polynomial in scaled Bernstein form, indexed `[x][y]`.
type Scaled = Vec<Vec<Bounded>>;

/// A skin as [`read`] takes it: its knots and its homogeneous net, rows
/// along `v`, `net[j][i]` over `u`'s `i`-th and `v`'s `j`-th basis.
#[derive(Clone, Copy)]
pub(super) struct Sheet<'a> {
    pub(super) u: &'a KnotVector,
    pub(super) v: &'a KnotVector,
    pub(super) net: &'a [Vec<Weighted<Point>>],
}

impl<'a> Sheet<'a> {
    /// The knots along the parameter read, then across it.
    fn axes(self, across: bool) -> (&'a KnotVector, &'a KnotVector) {
        if across {
            (self.v, self.u)
        } else {
            (self.u, self.v)
        }
    }
}

/// What [`read`] found.
#[derive(Debug, PartialEq)]
pub(super) enum Verdict {
    /// The product is proved positive everywhere along; across, every
    /// patch passes [`FLUSH`]'s tolerance.
    Forward,
    /// The product is shown not positive at `(u, v)` (across: below zero by
    /// more than [`FLUSH`]).
    Fold(f64, f64),
    /// Neither could be shown on the patch around `(u, v)`.
    Unproven(f64, f64),
}

/// Whether `skin` runs the way `free` does along `u` (`across` false) or
/// along `v` (`across` true). Along, the product of the two derivatives
/// is proved positive over the whole skin. Across, each patch passes
/// [`FLUSH`]'s tolerance, which bounds how far a run-in may turn back. A
/// patch that neither passes nor is shown to fold at a corner is halved
/// each way and read again, `depth` times at most.
///
/// # Errors
///
/// A construction error when the two skins do not share their parameter
/// domains, or a skin has degree zero along the parameter read.
pub(super) fn read(
    skin: Sheet<'_>,
    free: Sheet<'_>,
    across: bool,
    depth: usize,
) -> OgeomResult<Verdict> {
    let ((sx, sy), (fx, fy)) = (skin.axes(across), free.axes(across));
    if sx.domain() != fx.domain() || sy.domain() != fy.domain() {
        ogeom_bail!(
            Construction,
            "a skin and the skin it is read against do not share their parameters"
        );
    }
    if sx.degree() == 0 || fx.degree() == 0 {
        ogeom_bail!(
            Construction,
            "a skin of degree zero has no derivative to read along"
        );
    }
    let (bx, by) = (breaks(sx, fx), breaks(sy, fy));
    let grid = |s: Sheet<'_>| -> Grid {
        let point = |w: &Weighted<Point>| {
            [
                Bounded::exact(w.scaled.x),
                Bounded::exact(w.scaled.y),
                Bounded::exact(w.scaled.z),
                Bounded::exact(w.weight),
            ]
        };
        if across {
            s.net
                .iter()
                .map(|row| row.iter().map(point).collect())
                .collect()
        } else {
            (0..s.net[0].len())
                .map(|i| s.net.iter().map(|row| point(&row[i])).collect())
                .collect()
        }
    };
    let (ps, pf) = (
        patches(sx, sy, grid(skin), &bx, &by),
        patches(fx, fy, grid(free), &bx, &by),
    );
    let at = |x: f64, y: f64| if across { (y, x) } else { (x, y) };
    let mut stack = Vec::with_capacity(ps.len());
    for (a, (s_row, f_row)) in ps.into_iter().zip(pf).enumerate() {
        for (b, (s, f)) in s_row.into_iter().zip(f_row).enumerate() {
            stack.push((s, f, (bx[a], bx[a + 1]), (by[b], by[b + 1]), 0));
        }
    }
    while let Some((s, f, (x0, x1), (y0, y1), level)) = stack.pop() {
        let g = product(&numerator(&s), &numerator(&f));
        // Across, the net's own rounding may leave a row that is zero
        // in exact geometry a hair below it: that much passes.
        let flush = if across {
            FLUSH * g.iter().flatten().fold(0.0_f64, |m, c| m.max(c.v.abs()))
        } else {
            0.0
        };
        let clears = |c: &Bounded| {
            let room = c.bound();
            if across {
                c.v + room + flush >= 0.0
            } else {
                c.v - room > 0.0
            }
        };
        if g.iter().flatten().all(clears) {
            continue;
        }
        // A corner's coefficient is the product's value there.
        let (nx, ny) = (g.len() - 1, g[0].len() - 1);
        for (i, j, x, y) in [
            (0, 0, x0, y0),
            (nx, 0, x1, y0),
            (0, ny, x0, y1),
            (nx, ny, x1, y1),
        ] {
            let c = g[i][j];
            let top = c.v + c.bound() + flush;
            if top < 0.0 || (!across && top <= 0.0) {
                let (u, v) = at(x, y);
                return Ok(Verdict::Fold(u, v));
            }
        }
        let (xm, ym) = (0.5 * (x0 + x1), 0.5 * (y0 + y1));
        if level == depth {
            let (u, v) = at(xm, ym);
            return Ok(Verdict::Unproven(u, v));
        }
        let (s_halves, f_halves) = (quarters(&s), quarters(&f));
        for ((s, f), (xs, ys)) in s_halves.into_iter().zip(f_halves).zip([
            ((x0, xm), (y0, ym)),
            ((x0, xm), (ym, y1)),
            ((xm, x1), (y0, ym)),
            ((xm, x1), (ym, y1)),
        ]) {
            stack.push((s, f, xs, ys, level + 1));
        }
    }
    Ok(Verdict::Forward)
}

/// The distinct knots of two vectors over their shared domain, ends
/// included, in order.
fn breaks(a: &KnotVector, b: &KnotVector) -> Vec<f64> {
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
fn patches(kx: &KnotVector, ky: &KnotVector, grid: Grid, bx: &[f64], by: &[f64]) -> Vec<Vec<Grid>> {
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

/// The Bezier pieces of a net along `x` between consecutive `breaks`:
/// each break inserted until it is `p` deep, after which the `p + 1`
/// points over a span are its Bezier points.
fn pieces(knots: &KnotVector, mut grid: Grid, breaks: &[f64]) -> Vec<Grid> {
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
fn insert(knots: &mut Vec<f64>, p: usize, grid: &mut Grid, t: f64) {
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

fn transposed<T: Clone>(grid: &[Vec<T>]) -> Vec<Vec<T>> {
    (0..grid[0].len())
        .map(|j| grid.iter().map(|row| row[j].clone()).collect())
        .collect()
}

/// A Bezier net halved along `x` by de Casteljau's construction at one
/// half.
fn halved(grid: &Grid) -> (Grid, Grid) {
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
fn quarters(grid: &Grid) -> [Grid; 4] {
    let (low, high) = halved(grid);
    let split = |g: &Grid| {
        let (a, b) = halved(&transposed(g));
        (transposed(&a), transposed(&b))
    };
    let ((a, b), (c, d)) = (split(&low), split(&high));
    [a, b, c, d]
}

/// `C(n, i)`: exact in integers, carried with its rounding past `2^53`.
fn choose(n: usize, i: usize) -> Bounded {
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
fn numerator(grid: &Grid) -> [Scaled; 3] {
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
fn convolved(a: &Scaled, b: &Scaled) -> Scaled {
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

/// The dot product of two numerators.
fn product(s: &[Scaled; 3], f: &[Scaled; 3]) -> Scaled {
    let terms: Vec<Scaled> = s.iter().zip(f).map(|(a, b)| convolved(a, b)).collect();
    terms[0]
        .iter()
        .enumerate()
        .map(|(i, row)| {
            row.iter()
                .enumerate()
                .map(|(j, c)| c.add(terms[1][i][j]).add(terms[2][i][j]))
                .collect()
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    type Net = Vec<Vec<Weighted<Point>>>;

    /// A skin of degree `p` along `u`, one span, whose slices run along x
    /// at speed `x'(u) = u^2 + b u + c` (`x = u^3 / 3 + b u^2 / 2 + c u`,
    /// written exactly in Bernstein form), two rows a unit apart in y;
    /// and the free skin `(u, v, 0)` it is read against. The product of
    /// their slopes along is then of degree `2 (2p - 1)` in the numerators
    /// the proof forms, `4p - 2` once their cancelling top terms go.
    #[allow(clippy::cast_precision_loss)]
    fn pair(p: usize, b: f64, c: f64) -> OgeomResult<(KnotVector, KnotVector, [Net; 2])> {
        let power = [0.0, c, 0.5 * b, 1.0 / 3.0];
        let choose =
            |n: usize, k: usize| (0..k).fold(1.0, |m, i| m * (n - i) as f64 / (i + 1) as f64);
        let x: Vec<f64> = (0..=p)
            .map(|i| {
                (0..=3.min(i))
                    .map(|k| power[k] * choose(i, k) / choose(p, k))
                    .sum()
            })
            .collect();
        let mut knots = vec![0.0; p + 1];
        knots.extend(vec![1.0; p + 1]);
        let u = KnotVector::new(knots, p)?;
        let v = KnotVector::new(vec![0.0, 0.0, 1.0, 1.0], 1)?;
        let at = |x: f64, y: f64| Weighted {
            scaled: Point::new(x, y, 0.0),
            weight: 1.0,
        };
        let skin = (0..2)
            .map(|j| x.iter().map(|&xi| at(xi, j as f64)).collect())
            .collect();
        let free = (0..2)
            .map(|j| (0..=p).map(|i| at(i as f64 / p as f64, j as f64)).collect())
            .collect();
        Ok((u, v, [skin, free]))
    }

    fn verdict(p: usize, b: f64, c: f64) -> OgeomResult<Verdict> {
        let (u, v, [skin, free]) = pair(p, b, c)?;
        let sheet = |net| Sheet { u: &u, v: &v, net };
        read(sheet(&skin), sheet(&free), false, 8)
    }

    #[test]
    fn a_slice_stopping_at_a_corner_is_a_fold_at_degree_22_and_30() -> OgeomResult<()> {
        // x' = u (u + 0.6): the slice stands still at u = 0, the edge
        // collapsed there: the product's corner coefficient is exactly
        // zero, a fold, with no rounding to hide it.
        for p in [6, 8] {
            assert!(
                matches!(verdict(p, 0.6, 0.0)?, Verdict::Fold(u, _) if u == 0.0),
                "degree {p}"
            );
        }
        Ok(())
    }

    #[test]
    fn a_slice_dipping_backwards_between_reads_is_a_fold_at_degree_22() -> OgeomResult<()> {
        // x' = (u - 0.3)^2 - 1e-6: backwards on 0.3 +- 1e-3, under one
        // part in a thousand of the patch.
        assert!(matches!(
            verdict(6, -0.6, 0.09 - 1e-6)?,
            Verdict::Fold(u, _) if (u - 0.3).abs() < 1e-3
        ));
        Ok(())
    }

    #[test]
    fn a_slice_slowing_to_a_thousandth_runs_forward_at_degree_22_and_30() -> OgeomResult<()> {
        // x' = (u - 0.3)^2 + 1e-3: the Bernstein coefficients over the
        // whole span dip below zero, so the proof must quarter to show it.
        for p in [6, 8] {
            assert_eq!(
                verdict(p, -0.6, 0.09 + 1e-3)?,
                Verdict::Forward,
                "degree {p}"
            );
        }
        Ok(())
    }

    /// A rational skin of degree two along `u` over two spans that meet
    /// with a corner, the knot `0.5` doubled, its slices' x along the
    /// columns `x` with weights `w`, two rows a unit apart in y; and the
    /// free skin `(u, v, 0)` on the knots `0.25` and `0.75` once each and
    /// `0.5` once, so the proof inserts each skin's knots into the other.
    fn cornered(x: [f64; 5], w: [f64; 5]) -> OgeomResult<Verdict> {
        let u = KnotVector::new(vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0], 2)?;
        let free_u = KnotVector::new(vec![0.0, 0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0, 1.0], 2)?;
        let v = KnotVector::new(vec![0.0, 0.0, 1.0, 1.0], 1)?;
        let row = |y: f64| -> Vec<Weighted<Point>> {
            x.iter()
                .zip(w)
                .map(|(&x, w)| Weighted {
                    scaled: Point::new(x * w, y * w, 0.0),
                    weight: w,
                })
                .collect()
        };
        let skin = vec![row(0.0), row(1.0)];
        // `u` itself on `free_u`: each control point at its Greville
        // abscissa, the average of the two knots after it.
        let knots = free_u.knots();
        let free_row = |y: f64| -> Vec<Weighted<Point>> {
            (0..6)
                .map(|i| Weighted {
                    scaled: Point::new(0.5 * (knots[i + 1] + knots[i + 2]), y, 0.0),
                    weight: 1.0,
                })
                .collect()
        };
        let free = vec![free_row(0.0), free_row(1.0)];
        read(
            Sheet {
                u: &u,
                v: &v,
                net: &skin,
            },
            Sheet {
                u: &free_u,
                v: &v,
                net: &free,
            },
            false,
            8,
        )
    }

    #[test]
    fn a_rational_skin_turning_back_past_a_corner_knot_is_a_fold_on_its_own_side() -> OgeomResult<()>
    {
        // Control x rising to the corner at u = 0.5 and on past it: with
        // positive weights each span is monotone, so the skin runs forward.
        let weights = [1.0, 2.0, 1.0, 0.5, 1.0];
        assert_eq!(
            cornered([0.0, 0.3, 1.0, 1.6, 2.0], weights)?,
            Verdict::Forward
        );
        // Past the corner the control x falls: the second span runs back
        // from its first point on, while the first span still runs forward
        // up to the corner. Read at the corner from the left, the product
        // is positive; the fold is on the right span's own side.
        match cornered([0.0, 0.3, 1.0, 0.6, 0.2], weights)? {
            Verdict::Fold(u, _) => assert!(u >= 0.5, "fold read at u = {u}"),
            other => panic!("expected a fold past the corner, got {other:?}"),
        }
        Ok(())
    }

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
}
