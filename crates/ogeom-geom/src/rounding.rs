//! A bound on the rounding in the second derivatives of a unit vector.
//!
//! An offset's second derivative is its basis's plus the distance times the
//! second derivative of the basis's unit normal `n = c / |c|`, where `c` is
//! `Su x Sv` for a surface and the tangent crossed or turned for a curve.
//! Differentiating `|c| n = c` twice divides by `|c|` at each order, so
//! where `|c|` is small against the terms that make up its derivatives the
//! rounding in those terms is magnified past the result: near a ball's pole
//! or a cone's apex every digit goes. The bound here is the first-order
//! propagation of each term's rounding through those divisions. Each
//! partial of the basis is taken to carry a rounding error of [`PARTIAL`]
//! of its own size, and past that what its evaluation loses for its kind
//! and placement: a spline's partials are sums over its control points,
//! as large as its placement, or for a surface far from the origin their
//! spread about one of them ([`spline_rounding`]), a cone's and a ring's
//! radius terms cancel towards the apex or the axis, a swept curve's
//! rounding is its curve's. The arithmetic forming `c` and its derivatives
//! adds a few units in the last place of the products it sums.
//!
//! The bound is first order with a factor of two for what that drops, not
//! an interval enclosure. It is held to [`BUDGET`] of the larger of the
//! result's size and [`own_scale`], so a flat or straight basis, whose
//! offset's second derivative is nought, is given where it keeps its
//! speed. Near a point where the basis slows to a stop (a curve's zero
//! speed, a ball's pole) the bound grows as the inverse square of the
//! speed, so it refuses there even where the rounding it bounds is small:
//! a straight curve's direction does not turn, but the bound cannot see
//! that.

/// The relative error taken for each partial of the basis.
pub(crate) const PARTIAL: f64 = 16.0 * f64::EPSILON;

/// The rounding a cross product or a sum of them adds, against the sum of
/// the products of their factors' sizes.
pub(crate) const PRODUCT: f64 = 5.0 * f64::EPSILON;

/// The rounding of a product of factors of sizes `x` and `y` with errors
/// `ex` and `ey`.
pub(crate) fn product(ex: f64, x: f64, ey: f64, y: f64) -> f64 {
    ex.mul_add(y, x.mul_add(ey, PRODUCT * x * y))
}

/// The largest share of the second derivative's scale the bound may reach
/// for the derivative to be given. The scale is the larger of the result's
/// own size and [`own_scale`].
pub(crate) const BUDGET: f64 = 1e-8;

/// The second derivative a turn over the basis's own length would have:
/// the largest first derivative's size over the parameter length of the
/// basis's domain along it. A flat or straight basis's second derivative
/// is nought but for rounding, so against its own size every bound is
/// too large; against this one its rounding reads as a share of the
/// bending the basis could show over itself. Nought for an unbounded
/// domain.
pub(crate) fn own_scale(first: &[(f64, (f64, f64))]) -> f64 {
    first
        .iter()
        .map(|&(size, (lo, hi))| {
            let length = hi - lo;
            if length.is_finite() && length > 0.0 {
                size / length
            } else {
                0.0
            }
        })
        .fold(0.0, f64::max)
}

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
/// bound passes [`BUDGET`] of its scale, the larger of the result's size
/// and [`own_scale`] over the basis's `domain`. `sizes` are the basis's first three
/// derivatives' sizes and `errors` the bounds on their rounding, the unit
/// offset direction being `w / m` with `w` the first derivative crossed
/// with a unit vector or turned a quarter, so `w`'s derivatives are as
/// large as the basis's next ones; `(m, m1, m2)` are `|w|` and its
/// derivatives, `(n1, n2)` the sizes of the direction's.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) where
/// the bound passes the budget.
pub(crate) fn within_budget(
    sizes: [f64; 3],
    errors: [f64; 3],
    (m, m1, m2): (f64, f64, f64),
    (n1, n2): (f64, f64),
    distance: f64,
    domain: (f64, f64),
    t: f64,
) -> ogeom_core::OgeomResult<()> {
    let [s1, s2, s3] = sizes;
    let [e1, e2, e3] = errors;
    // Crossed with a unit vector or turned: the factor's own rounding and
    // the product's.
    let turned = |e: f64, s: f64| product(e, s, f64::EPSILON, 1.0);
    let x = First {
        c: s2,
        error: turned(e2, s2),
        m: m1.abs(),
        n: n1,
    };
    let xx = Second {
        c: s3,
        error: turned(e3, s3),
        m: m2.abs(),
        n: n2,
    };
    let rounding = unit_second(m, turned(e1, s1), x, x, xx);
    let scale = distance
        .abs()
        .mul_add(n2.max(n1 * n1), s2)
        .max(own_scale(&[(s1, domain)]));
    let bound = e2 + distance.abs() * rounding;
    if bound.is_nan() || bound > BUDGET * scale {
        ogeom_core::ogeom_bail!(
            Construction,
            "the offset curve's second derivative at {t} is not given: its offset \
             direction is short there against its derivatives, or its basis is \
             evaluated far from its own size, and the rounding bound on the \
             result, {:.1e} of its scale (its own size or the basis's speed \
             over its parameter length, the larger), passes the budget of \
             {BUDGET:.0e}",
            bound / scale
        );
    }
    Ok(())
}

/// Bounds along one direction of a spline at `u`, for each order of
/// derivative `k` up to three: on the sum of the sizes of its basis
/// functions' `k`th derivatives there, and on the sum of their rounding.
///
/// The derivatives are formed by the triangular recurrence over the span
/// holding `u`. Each of its divisions is by a knot difference spanning that
/// span, so no smaller than its length `L`, and each of its `k` levels of
/// differences at most doubles the coefficients: every basis function's
/// `k`th derivative is formed from terms of at most `p! / (p - k)! (2 / L)^k`,
/// rounded at most `6 k + 3 p + 3` times relative to them. The sizes are the
/// computed derivatives' plus that rounding. Orders past the degree are
/// zero. A span of no length bounds nothing.
///
/// # Errors
///
/// As [`ogeom_math::KnotVector::span`].
pub(crate) fn basis_bounds(
    knots: &ogeom_math::KnotVector,
    u: f64,
    tol: ogeom_core::Tolerances,
) -> ogeom_core::OgeomResult<([f64; 4], [f64; 4])> {
    let span = knots.span(u, tol)?;
    Ok(span_bounds(
        knots,
        span,
        &knots.basis_derivatives(span, u, 3),
    ))
}

/// [`basis_bounds`] in a span whose basis derivatives up to the third,
/// `rows`, the caller holds.
fn span_bounds(
    knots: &ogeom_math::KnotVector,
    span: usize,
    rows: &ogeom_math::knots::DerivativeRows,
) -> ([f64; 4], [f64; 4]) {
    let p = knots.degree();
    let k = knots.knots();
    let length = k.get(span + 1).map_or(0.0, |next| next - k[span]);
    if !(length > 0.0 && length.is_finite()) {
        return ([f64::INFINITY; 4], [f64::INFINITY; 4]);
    }
    #[allow(clippy::cast_precision_loss)]
    let count = (p + 1) as f64;
    let mut sizes = [0.0; 4];
    let mut errors = [0.0; 4];
    let mut falling = 1.0;
    for order in 0..=3usize.min(p) {
        if order > 0 {
            #[allow(clippy::cast_precision_loss)]
            let next = (p + 1 - order) as f64;
            falling *= next * 2.0 / length;
        }
        #[allow(clippy::cast_precision_loss)]
        let steps = (6 * order + 3 * p + 3) as f64 * f64::EPSILON;
        errors[order] = count * falling * steps;
        let computed: f64 = rows
            .get(order)
            .map_or(0.0, |row| row.iter().map(|n| n.abs()).sum());
        sizes[order] = computed + errors[order];
    }
    (sizes, errors)
}

/// A curve's second direction for [`spline_rounding`]: nothing along it.
const CURVE: ([f64; 4], [f64; 4]) = ([1.0, 0.0, 0.0, 0.0], [0.0; 4]);

/// `n` choose `k` for `n` up to three.
const BINOMIAL: [[f64; 4]; 4] = [
    [1.0, 0.0, 0.0, 0.0],
    [1.0, 1.0, 0.0, 0.0],
    [1.0, 2.0, 1.0, 0.0],
    [1.0, 3.0, 3.0, 1.0],
];

/// A spline curve's derivatives up to the third at the normalized `t`, the
/// point first, as its own evaluation gives them, and the bounds on their
/// rounding past a [`PARTIAL`] of each one's own size, as
/// [`spline_rounding`] gives them: both from one evaluation of its basis.
/// `size` reads a point's distance from the origin.
///
/// # Errors
///
/// As [`ogeom_math::KnotVector::span`], where the control points do not
/// cover the span, or where the weight at the point vanishes.
pub(crate) fn spline_curve_jet<P: ogeom_math::bspline::Blend>(
    knots: &ogeom_math::KnotVector,
    control: &[ogeom_math::Weighted<P>],
    rational: bool,
    t: f64,
    size: impl Fn(P) -> f64,
    tol: ogeom_core::Tolerances,
) -> ogeom_core::OgeomResult<([P; 4], [f64; 4])> {
    use ogeom_math::Weighted;
    use ogeom_math::bspline::Blend as _;
    let span = knots.span(t, tol)?;
    let Some(window) = span
        .checked_sub(knots.degree())
        .and_then(|first| control.get(first..=span))
    else {
        ogeom_core::ogeom_bail!(Dimension, "the control points do not cover span {span}");
    };
    let rows = knots.basis_derivatives(span, t, 3);
    let mut homogeneous = [Weighted::<P>::zero(); 4];
    for (slot, row) in homogeneous.iter_mut().zip(&rows) {
        let mut sum = Weighted::<P>::zero();
        for (&point, &weight) in window.iter().zip(row) {
            sum = sum.add(point.scale(weight));
        }
        *slot = sum;
    }
    let projected = ogeom_math::bspline::project_derivatives(&homogeneous, tol)?;
    let points = [0, 1, 2, 3].map(|k| projected.get(k).copied().unwrap_or_else(P::zero));
    let column = |f: &dyn Fn(usize) -> f64| {
        let mut c = [[0.0; 4]; 4];
        for (k, row) in c.iter_mut().enumerate() {
            row[0] = f(k);
        }
        c
    };
    let quotient = rational.then(|| Quotient {
        scaled: column(&|k| size(homogeneous[k].scaled)),
        weight: column(&|k| homogeneous[k].weight),
        point: column(&|k| size(points[k])),
    });
    let out = spline_rounding(
        span_bounds(knots, span, &rows),
        CURVE,
        window.iter().map(|w| (size(w.scaled), w.weight)),
        quotient.as_ref(),
    );
    Ok((points, [out[0][0], out[1][0], out[2][0], out[3][0]]))
}

/// The sizes of a rational spline's derivatives at a parameter, `[k][l]`
/// as [`spline_rounding`] reads them: of its homogeneous derivatives'
/// weighted points, of their weights, and of the quotient's derivatives,
/// all as the quotient rule reads them (for a surface far out, summed
/// relative to a control, point included).
pub(crate) struct Quotient {
    pub(crate) scaled: [[f64; 4]; 4],
    pub(crate) weight: [[f64; 4]; 4],
    pub(crate) point: [[f64; 4]; 4],
}

/// Bounds on the rounding of a spline's derivatives at a parameter,
/// `[k][l]` for the derivative taken `k` times along the first direction
/// and `l` along the second, `k + l` up to three: from [`basis_bounds`]
/// along each direction (a curve's second is `([1, 0, 0, 0], [0; 4])`), and
/// the window of control points the parameter's spans read, as the sums
/// read them, each its weighted point's size and its weight.
///
/// A homogeneous derivative is a sum of products of two basis derivatives
/// and a weighted point, so its rounding is at most the largest such point
/// times each factor's rounding against the other's size, and the sum's
/// own. A rational spline's derivatives come from those by the quotient
/// rule, `s_kl = (h_kl - sum C(k,i) C(l,j) s_(k-i)(l-j) w_ij) / w_00`, each
/// term read with its size in `rational` and its bound, and the weight at
/// the point dividing it.
///
/// A surface's derivatives far from the origin are summed over its
/// controls taken relative to the span's first point `f`: each weighted
/// point `w p` replaced by `w p - w f` in one rounding, the weights kept
/// (`ogeom_math::bspline::SurfaceSums`). Whatever `f` is, rounded or not,
/// those controls make the surface moved by `-f`: its homogeneous
/// derivatives are `h_kl - f w_kl` and its quotient `s - f`, whose partials
/// past the point are `s`'s exactly; a polynomial one's weights are all
/// one, so `w_kl` is nought past the point and `h_kl` is unchanged. The
/// computed table is then that surface's, summed over controls each
/// rounded once from it, and the bound for any controls holds with the
/// moved ones read here: the one rounding of each is one more along each
/// term, within the count below.
pub(crate) fn spline_rounding(
    along: ([f64; 4], [f64; 4]),
    across: ([f64; 4], [f64; 4]),
    window: impl Iterator<Item = (f64, f64)>,
    rational: Option<&Quotient>,
) -> [[f64; 4]; 4] {
    let (mut held, mut point, mut heaviest, mut terms) = (0.0f64, 0.0f64, 0.0f64, 0usize);
    for (scaled, weight) in window {
        held = held.max(scaled);
        point = point.max(scaled / weight);
        heaviest = heaviest.max(weight);
        terms += 1;
    }
    // Twice the sizes as read: they are of the controls as rounded, and the
    // bound is first order.
    let (held, point) = (2.0 * held, 2.0 * point);
    // Each term of a sum is rounded at most `p + q + 3` times: once moved
    // far out, once by each basis factor, and once by each of the `p + q`
    // additions, `p + q + 1` being no more than `terms`. A unit `EPSILON`
    // per rounding is twice the unit roundoff, which holds what the
    // rounding of the rounded terms adds.
    #[allow(clippy::cast_precision_loss)]
    let sum = (terms + 6) as f64 * f64::EPSILON;
    let (su, eu) = along;
    let (sv, ev) = across;
    let product = |k: usize, l: usize| eu[k] * sv[l] + su[k] * ev[l] + sum * su[k] * sv[l];
    // A curve has nothing across, and every entry past its first column is
    // zero; a rational surface's quotient has derivatives across past its
    // basis's degree there, so all are read.
    let flat = sv[1..].iter().chain(&ev).all(|&x| x == 0.0);
    let deepest = if flat { 0 } else { 3 };
    let mut out = [[0.0; 4]; 4];
    let Some(q) = rational else {
        for (k, row) in out.iter_mut().enumerate() {
            for (l, slot) in row.iter_mut().enumerate().take((4 - k).min(deepest + 1)) {
                *slot = point * product(k, l);
            }
        }
        return out;
    };
    let w0 = q.weight[0][0];
    if w0.is_nan() || w0 <= 0.0 {
        return [[f64::INFINITY; 4]; 4];
    }
    let error_w = |k: usize, l: usize| heaviest * product(k, l);
    for k in 0..=3usize {
        for l in 0..=(3 - k).min(deepest) {
            let (mut magnitude, mut error) = (q.scaled[k][l], held * product(k, l));
            for i in 0..=k {
                for j in 0..=l {
                    if i == 0 && j == 0 {
                        continue;
                    }
                    let c = BINOMIAL[k][i] * BINOMIAL[l][j];
                    let (s, e) = (q.point[k - i][l - j], out[k - i][l - j]);
                    let w = q.weight[i][j].abs();
                    magnitude += c * s * w;
                    error += c * e.mul_add(w, s * error_w(i, j));
                }
            }
            out[k][l] = sum.mul_add(magnitude, error) / w0 + q.point[k][l] * error_w(0, 0) / w0;
        }
    }
    out
}
