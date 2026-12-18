//! Bernstein operations shared by sheet bounds and fixed-section sweeps.

use ogeom_math::bspline::Blend;

/// The binomial coefficients of degree `d`.
pub(crate) fn binomials(d: usize) -> Vec<f64> {
    let mut row = Vec::with_capacity(d + 1);
    row.push(1.0);
    for k in 0..d {
        #[allow(clippy::cast_precision_loss)]
        let next = row[k] * (d - k) as f64 / (k + 1) as f64;
        row.push(next);
    }
    row
}

/// The product of two polynomials in Bernstein form, its terms `f`.
pub(crate) fn product<A: Copy, B: Copy, C: Blend>(
    a: &[A],
    b: &[B],
    f: impl Fn(A, B) -> C,
) -> Vec<C> {
    let (m, n) = (a.len() - 1, b.len() - 1);
    let (rm, rn, rmn) = (binomials(m), binomials(n), binomials(m + n));
    let mut out = vec![C::zero(); m + n + 1];
    for (i, &x) in a.iter().enumerate() {
        for (j, &y) in b.iter().enumerate() {
            out[i + j] = out[i + j].add(f(x, y).scale(rm[i] * rn[j] / rmn[i + j]));
        }
    }
    out
}

/// `c` split at `x` into its two halves, each over `0..1`.
pub(crate) fn split<P: Blend>(c: &[P], x: f64) -> (Vec<P>, Vec<P>) {
    let mut work = c.to_vec();
    let d = work.len();
    let mut left = Vec::with_capacity(d);
    let mut right = Vec::with_capacity(d);
    for k in (0..d).rev() {
        left.push(work[0]);
        right.push(work[k]);
        for i in 0..k {
            work[i] = work[i].scale(1.0 - x).add(work[i + 1].scale(x));
        }
    }
    right.reverse();
    (left, right)
}
