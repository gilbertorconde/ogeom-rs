//! A bound on the rounding in the second derivatives of a unit vector.
//!
//! An offset's second derivative is its basis's plus the distance times the
//! second derivative of the basis's unit normal `n = c / |c|`, where `c` is
//! `Su x Sv` for a surface and the tangent crossed or turned for a curve.
//! Differentiating `|c| n = c` twice divides by `|c|` at each order, so
//! where `|c|` is small against the terms that make up its derivatives the
//! rounding in those terms is magnified past the result: near a ball's pole
//! or a cone's apex every digit goes. The bound here is the first-order
//! propagation of each term's rounding through those divisions. It takes
//! every partial of the basis to carry a rounding error of at most
//! [`PARTIAL`] of its own size, and the arithmetic forming `c` and its
//! derivatives to add a few units in the last place of the products it
//! sums.

/// The relative error taken for each partial of the basis.
pub(crate) const PARTIAL: f64 = 16.0 * f64::EPSILON;

/// The relative error of a cross product or a sum of them, over the sum of
/// the products of their factors' sizes: each factor's [`PARTIAL`], and the
/// arithmetic's own rounding.
pub(crate) const PRODUCT: f64 = 2.0 * PARTIAL + 4.0 * f64::EPSILON;

/// The largest share of the second derivative's scale the bound may reach
/// for the derivative to be given.
pub(crate) const BUDGET: f64 = 1e-8;

/// One first derivative of the unit vector: the sizes of `c_x`, of the
/// error bound on it, of `|c|_x` and of `n_x`.
#[derive(Clone, Copy)]
pub(crate) struct First {
    pub(crate) c: f64,
    pub(crate) error: f64,
    pub(crate) m: f64,
    pub(crate) n: f64,
}

/// One second derivative of the unit vector: the sizes of `c_xy`, of the
/// error bound on it, of `|c|_xy` and of `n_xy`.
#[derive(Clone, Copy)]
pub(crate) struct Second {
    pub(crate) c: f64,
    pub(crate) error: f64,
    pub(crate) m: f64,
    pub(crate) n: f64,
}

/// The bound on the rounding in `n_xy`, `n = c / m` with `m = |c|` and
/// `error` the bound on `c`'s, propagated to first order through
/// `n_x = (c_x - m_x n) / m` and
/// `n_xy = (c_xy - m_xy n - m_x n_y - m_y n_x) / m`, twice over for the
/// arithmetic forming them.
pub(crate) fn unit_second(m: f64, error: f64, x: First, y: First, xy: Second) -> f64 {
    let en = 2.0 * error / m;
    let first = |f: First| {
        let em = en * f.c + f.error;
        let n = (f.error + em + f.m * en + f.n * error) / m;
        (em, n)
    };
    let (em_x, en_x) = first(x);
    let (em_y, en_y) = first(y);
    let em_xy = en_y * x.c + y.n * x.error + en * xy.c + xy.error;
    let en_xy = (xy.error
        + em_xy
        + xy.m * en
        + em_x * y.n
        + x.m * en_y
        + em_y * x.n
        + y.m * en_x
        + xy.n * error)
        / m;
    2.0 * en_xy
}

/// Refuses an offset curve's second derivative at `t` where its rounding
/// bound passes [`BUDGET`] of its scale. `sizes` are the basis's first three
/// derivatives' sizes, the unit offset direction being `w / m` with `w`
/// the first derivative crossed with a unit vector or turned a quarter, so
/// `w`'s derivatives are as large as the basis's next ones; `(m, m1, m2)`
/// are `|w|` and its derivatives, `(n1, n2)` the sizes of the direction's.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) where
/// the bound passes the budget.
pub(crate) fn within_budget(
    sizes: [f64; 3],
    (m, m1, m2): (f64, f64, f64),
    (n1, n2): (f64, f64),
    distance: f64,
    t: f64,
) -> ogeom_core::OgeomResult<()> {
    let [s1, s2, s3] = sizes;
    let x = First {
        c: s2,
        error: PRODUCT * s2,
        m: m1.abs(),
        n: n1,
    };
    let xx = Second {
        c: s3,
        error: PRODUCT * s3,
        m: m2.abs(),
        n: n2,
    };
    let rounding = unit_second(m, PRODUCT * s1, x, x, xx);
    let scale = s2 + distance.abs() * n2.max(n1 * n1);
    let bound = PARTIAL * s2 + distance.abs() * rounding;
    if bound > BUDGET * scale {
        ogeom_core::ogeom_bail!(
            Construction,
            "the offset curve's second derivative at {t} is not given: its offset \
             direction is short there against its derivatives, and the rounding \
             bound on the result, {:.1e} of its scale, passes the budget of {BUDGET:.0e}",
            bound / scale
        );
    }
    Ok(())
}
