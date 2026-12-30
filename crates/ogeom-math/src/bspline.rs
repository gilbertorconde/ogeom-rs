//! B-spline algorithms over control points: evaluation, refinement, elevation.
//!
//! Everything here is generic over [`Blend`], the affine structure a control
//! point needs. That is what lets one implementation serve curves and surfaces,
//! 2D and 3D, and (through the homogeneous trick) rational and non-rational
//! alike, instead of four near-copies that drift apart.
//!
//! # Rational curves
//!
//! A rational B-spline is a non-rational one in one higher dimension: weight
//! each control point, carry the weight as an extra coordinate, evaluate as
//! usual, then divide through. Every algorithm here therefore applies unchanged
//! to rational geometry via [`Weighted`], which matters because exact circles,
//! cylinders and spheres are *only* representable rationally.

use smallvec::SmallVec;

/// Derivatives up to a small order in each direction, inline: the kernel
/// asks for jets of order two, and the innermost evaluation loops must not
/// pay heap for their own scratch.
pub type DerivativeGrid<P> = SmallVec<[SmallVec<[P; 4]>; 4]>;
use ogeom_core::{OgeomResult, Tolerances, ogeom_bail};

use crate::knots::SMALL_ORDER;
use crate::{KnotVector, Point, Point2, Vector, Vector2};

/// The affine structure a control point needs: scaling and addition.
///
/// Implemented for vectors, points and scalars. de Boor and the refinement
/// algorithms take only affine combinations (coefficients summing to one), so
/// applying them to positions is meaningful even though positions have no
/// meaningful sum on their own.
pub trait Blend: Copy {
    /// The additive identity.
    fn zero() -> Self;
    /// Scale by a factor.
    fn scale(self, k: f64) -> Self;
    /// Add another value.
    fn add(self, other: Self) -> Self;

    /// `self * (1 - t) + other * t`.
    #[must_use]
    fn lerp(self, other: Self, t: f64) -> Self {
        self.scale(1.0 - t).add(other.scale(t))
    }

    /// Subtract, via scaling by `-1`.
    #[must_use]
    fn sub(self, other: Self) -> Self {
        self.add(other.scale(-1.0))
    }

    /// The largest magnitude among the value's coordinates. Nought by
    /// default, which leaves [`surface_derivatives`] summing the controls
    /// themselves.
    #[must_use]
    fn reach(self) -> f64 {
        0.0
    }

    /// Whether `first` stands farther from the origin than `factor` times
    /// its distance from this value, both read by [`reach`](Self::reach):
    /// for weighted controls, their points'. Never, with the default
    /// `reach`.
    #[must_use]
    fn beside(self, first: Self, factor: f64) -> bool {
        first.reach() > factor * self.sub(first).reach()
    }

    /// This value less `other` times `k`: of the coordinate types here,
    /// each coordinate rounded once, so what is left of two large terms is
    /// as true as the terms are. Two roundings with the default.
    #[must_use]
    fn less_scaled(self, other: Self, k: f64) -> Self {
        self.sub(other.scale(k))
    }

    /// The value taken relative to `first`: for a weighted control, the
    /// control of its point less `first`'s, at its own weight; for any
    /// other, the difference.
    #[must_use]
    fn relative_to(self, first: Self) -> Self {
        self.sub(first)
    }
}

/// How many times their spread a surface span's controls stand from the
/// origin before [`surface_derivatives`] sums them relative to the span:
/// summed plainly, the derivatives lose up to this factor of the
/// coordinates' precision, 16 of their 53 bits. A weighted control's
/// weight is no coordinate here ([`Blend::beside`]), so a small patch at
/// the origin keeps the plain sums: only how far it stands, in its own
/// size, moves it off them.
const FAR: f64 = 65_536.0;

impl Blend for f64 {
    fn zero() -> Self {
        0.0
    }
    fn scale(self, k: f64) -> Self {
        self * k
    }
    fn add(self, other: Self) -> Self {
        self + other
    }
    fn less_scaled(self, other: Self, k: f64) -> Self {
        (-k).mul_add(other, self)
    }
    fn reach(self) -> f64 {
        self.abs()
    }
}

impl Blend for Vector {
    fn zero() -> Self {
        Self::ZERO
    }
    fn scale(self, k: f64) -> Self {
        self * k
    }
    fn add(self, other: Self) -> Self {
        self + other
    }
    fn less_scaled(self, other: Self, k: f64) -> Self {
        Self::new(
            (-k).mul_add(other.x, self.x),
            (-k).mul_add(other.y, self.y),
            (-k).mul_add(other.z, self.z),
        )
    }
    fn reach(self) -> f64 {
        self.x.abs().max(self.y.abs()).max(self.z.abs())
    }
}

impl Blend for Vector2 {
    fn zero() -> Self {
        Self::ZERO
    }
    fn scale(self, k: f64) -> Self {
        self * k
    }
    fn add(self, other: Self) -> Self {
        self + other
    }
    fn less_scaled(self, other: Self, k: f64) -> Self {
        Self::new((-k).mul_add(other.x, self.x), (-k).mul_add(other.y, self.y))
    }
    fn reach(self) -> f64 {
        self.x.abs().max(self.y.abs())
    }
}

impl Blend for Point {
    fn zero() -> Self {
        Self::ORIGIN
    }
    fn scale(self, k: f64) -> Self {
        Self::from_vector(self.to_vector() * k)
    }
    fn add(self, other: Self) -> Self {
        Self::from_vector(self.to_vector() + other.to_vector())
    }
    fn less_scaled(self, other: Self, k: f64) -> Self {
        Self::new(
            (-k).mul_add(other.x, self.x),
            (-k).mul_add(other.y, self.y),
            (-k).mul_add(other.z, self.z),
        )
    }
    fn reach(self) -> f64 {
        self.x.abs().max(self.y.abs()).max(self.z.abs())
    }
}

impl Blend for Point2 {
    fn zero() -> Self {
        Self::ORIGIN
    }
    fn scale(self, k: f64) -> Self {
        Self::from_vector(self.to_vector() * k)
    }
    fn add(self, other: Self) -> Self {
        Self::from_vector(self.to_vector() + other.to_vector())
    }
    fn less_scaled(self, other: Self, k: f64) -> Self {
        Self::new((-k).mul_add(other.x, self.x), (-k).mul_add(other.y, self.y))
    }
    fn reach(self) -> f64 {
        self.x.abs().max(self.y.abs())
    }
}

/// A control point carrying a weight, for rational geometry.
///
/// Stored in *homogeneous* form (the point is already multiplied through by
/// the weight) because that is the form every algorithm needs, and converting
/// on each access would be both slower and a source of drift.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Weighted<P> {
    /// The point scaled by the weight.
    pub scaled: P,
    /// The weight.
    pub weight: f64,
}

impl<P: Blend> Weighted<P> {
    /// A weighted control point from a position and a weight.
    ///
    /// # Errors
    ///
    /// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if the weight
    /// is not finite and positive. A zero weight makes the projection undefined
    /// and a negative one makes the curve leave its control polygon's convex
    /// hull, so neither is admitted.
    pub fn new(point: P, weight: f64, tol: Tolerances) -> OgeomResult<Self> {
        if !weight.is_finite() || weight <= tol.confusion() {
            ogeom_bail!(
                Construction,
                "control point weight {weight} must be finite and positive"
            );
        }
        Ok(Self {
            scaled: point.scale(weight),
            weight,
        })
    }

    /// The unweighted position.
    #[must_use]
    pub fn point(self) -> P {
        self.scaled.scale(1.0 / self.weight)
    }
}

impl<P: Blend> Blend for Weighted<P> {
    fn zero() -> Self {
        Self {
            scaled: P::zero(),
            weight: 0.0,
        }
    }
    fn scale(self, k: f64) -> Self {
        Self {
            scaled: self.scaled.scale(k),
            weight: self.weight * k,
        }
    }
    fn add(self, other: Self) -> Self {
        Self {
            scaled: self.scaled.add(other.scaled),
            weight: self.weight + other.weight,
        }
    }
    fn reach(self) -> f64 {
        self.scaled.reach()
    }
    // Cross-multiplied by both weights, so no division: `w_i |w_0 p_0| >
    // k |w_0 w_i p_i - w_i w_0 p_0|` is `|p_0| > k |p_i - p_0|`.
    fn beside(self, first: Self, factor: f64) -> bool {
        let apart = self
            .scaled
            .scale(first.weight)
            .sub(first.scaled.scale(self.weight));
        self.weight * first.scaled.reach() > factor * apart.reach()
    }
    // Every control is moved by the one point `first` reads as, rounded or
    // not, and its product with the weight is not rounded on its own: a
    // rounding of either per control is one of the point's size, which the
    // derivatives would carry.
    fn relative_to(self, first: Self) -> Self {
        Self {
            scaled: self.scaled.less_scaled(first.point(), self.weight),
            weight: self.weight,
        }
    }
}

/// Check that a control point count matches a knot vector.
fn check_shape<P>(knots: &KnotVector, control: &[P]) -> OgeomResult<()> {
    if control.len() != knots.control_point_count() {
        ogeom_bail!(
            Dimension,
            "knot vector describes {} control points, got {}",
            knots.control_point_count(),
            control.len()
        );
    }
    Ok(())
}

/// Evaluate a B-spline at `u` by de Boor's algorithm.
///
/// Numerically the right way to do it: a sequence of convex combinations of
/// control points, so the result stays inside their hull and no intermediate
/// can blow up. Evaluating the basis functions and taking a weighted sum gives
/// the same answer in exact arithmetic but is less stable, and expanding the
/// polynomial in monomials is far worse.
///
/// # Errors
///
/// [`OgeomError::Dimension`](ogeom_core::OgeomError::Dimension) if the control point
/// count disagrees with the knot vector; [`OgeomError::Domain`](ogeom_core::OgeomError::Domain)
/// if `u` is outside the domain.
pub fn evaluate<P: Blend>(
    knots: &KnotVector,
    control: &[P],
    u: f64,
    tol: Tolerances,
) -> OgeomResult<P> {
    check_shape(knots, control)?;
    let span = knots.span(u, tol)?;
    let window = &control[span - knots.degree()..=span];
    let k = knots.knots();
    Ok(match *window {
        [a, b] => de_boor(k, span, u, &mut [a, b]),
        [a, b, c] => de_boor(k, span, u, &mut [a, b, c]),
        [a, b, c, d] => de_boor(k, span, u, &mut [a, b, c, d]),
        _ => de_boor(k, span, u, &mut SmallVec::<[P; 8]>::from_slice(window)),
    })
}

#[inline(always)]
fn de_boor<P: Blend>(k: &[f64], span: usize, u: f64, d: &mut [P]) -> P {
    let p = d.len() - 1;
    for r in 1..=p {
        for j in (r..=p).rev() {
            let left = k[span + j - p];
            let right = k[span + j + 1 - r];
            // The span lookup guarantees this width is positive: a zero would
            // mean a knot of multiplicity above the degree, which the knot
            // vector's own validation rejects.
            let alpha = (u - left) / (right - left);
            d[j] = d[j - 1].lerp(d[j], alpha);
        }
    }
    d[p]
}

/// Evaluate a B-spline and its derivatives up to order `n`.
///
/// `result[0]` is the point; `result[k]` is the `k`th derivative. Orders above
/// the degree are zero.
///
/// # Errors
///
/// As [`evaluate`].
pub fn derivatives<P: Blend>(
    knots: &KnotVector,
    control: &[P],
    u: f64,
    n: usize,
    tol: Tolerances,
) -> OgeomResult<Vec<P>> {
    derivative_sums(knots, control, u, n, tol)
}

fn derivative_sums<P: Blend, S: FromIterator<P>>(
    knots: &KnotVector,
    control: &[P],
    u: f64,
    n: usize,
    tol: Tolerances,
) -> OgeomResult<S> {
    check_shape(knots, control)?;
    let span = knots.span(u, tol)?;
    let window = &control[span - knots.degree()..=span];
    let basis = knots.basis_derivatives(span, u, n);

    Ok(basis
        .iter()
        .map(|row| {
            let mut sum = P::zero();
            for (&point, &weight) in window.iter().zip(row) {
                sum = sum.add(point.scale(weight));
            }
            sum
        })
        .collect())
}

/// Insert `value` into the knot vector `count` times, adjusting control points
/// so the curve is unchanged.
///
/// Boehm's algorithm. The foundation of nearly everything else: splitting a
/// curve, converting to Bézier form, and raising continuity constraints all
/// reduce to knot insertion.
///
/// # Errors
///
/// [`OgeomError::Dimension`](ogeom_core::OgeomError::Dimension) on a shape mismatch,
/// [`OgeomError::Domain`](ogeom_core::OgeomError::Domain) if `value` is outside the
/// domain, and [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if the
/// insertion would push a multiplicity above the degree.
pub fn insert_knot<P: Blend>(
    knots: &KnotVector,
    control: &[P],
    value: f64,
    count: usize,
    tol: Tolerances,
) -> OgeomResult<Spline<P>> {
    check_shape(knots, control)?;
    if count == 0 {
        return Ok((knots.clone(), control.to_vec()));
    }
    let mut span = knots.span(value, tol)?;
    let p = knots.degree();
    let existing = knots.multiplicity_of(value);
    // The insertion works in the span the value opens: the last knot at or
    // below it with a greater one after. At the end of an unclamped domain
    // that lies past the domain's last span, which the evaluator's lookup
    // returns; the control points the window reads are still there, the
    // value being a knot already.
    let k = knots.knots();
    let opened = k.partition_point(|x| *x <= value).saturating_sub(1);
    if opened > span
        && opened + 1 < k.len()
        && opened >= existing
        && opened - existing < control.len()
    {
        span = opened;
    }
    if existing + count > p {
        ogeom_bail!(
            Construction,
            "inserting {count} copies of {value} would reach multiplicity {}, above degree {p}",
            existing + count
        );
    }

    let new_knots = knots.with_knot_inserted(value, count)?;
    let last = control.len() - 1;
    let (s, r) = (existing, count);

    let mut points: Vec<P> = vec![P::zero(); control.len() + r];
    // Control points outside the affected window are unchanged. Those before it
    // keep their index, those after it shift right by the number inserted.
    points[..=span - p].copy_from_slice(&control[..=span - p]);
    points[span - s + r..=last + r].copy_from_slice(&control[span - s..=last]);

    // The window that the insertion actually reworks, refined in place. Each
    // pass is a set of convex combinations, so the points stay in the hull.
    let mut window: Vec<P> = (0..=p - s).map(|i| control[span - p + i]).collect();
    let mut window_start = span - p;
    for j in 1..=r {
        window_start = span - p + j;
        for i in 0..=p - j - s {
            let left = k[window_start + i];
            let right = k[i + span + 1];
            let alpha = (value - left) / (right - left);
            window[i] = window[i].lerp(window[i + 1], alpha);
        }
        points[window_start] = window[0];
        points[span + r - j - s] = window[p - j - s];
    }

    // Whatever the passes left in the middle of the window.
    if window_start + 1 < span - s {
        let width = (span - s) - (window_start + 1);
        points[window_start + 1..span - s].copy_from_slice(&window[1..=width]);
    }

    Ok((new_knots, points))
}

/// A B-spline: a knot vector paired with its control points.
pub type Spline<P> = (KnotVector, Vec<P>);

/// A Bézier segment: the parameter interval it covers, and its control points.
pub type BezierSegment<P> = ((f64, f64), Vec<P>);

/// Join two clamped B-splines of one degree end to start into one.
///
/// `a`'s last control point and `b`'s first are taken to be the same
/// point (the caller checks, since a control point is whatever blends)
/// and become one control. The join knot is left at multiplicity `degree`,
/// so the curve passes through it and continues with `b`'s parameter
/// shifted to begin where `a`'s ends. The domain is the two domains laid
/// end to end.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if the
/// degrees differ, either knot vector is not clamped, or a knot vector does
/// not fit its control points.
pub fn join<P: Blend>(a: &Spline<P>, b: &Spline<P>) -> OgeomResult<Spline<P>> {
    let ((ak, ac), (bk, bc)) = (a, b);
    check_shape(ak, ac)?;
    check_shape(bk, bc)?;
    let p = ak.degree();
    if bk.degree() != p {
        ogeom_bail!(
            Construction,
            "cannot join a degree {p} B-spline to a degree {} one",
            bk.degree()
        );
    }
    if !ak.is_clamped() || !bk.is_clamped() {
        ogeom_bail!(Construction, "only clamped B-splines join");
    }
    let shift = ak.domain_end() - bk.domain_start();
    let mut knots: Vec<f64> = ak.knots()[..ak.knots().len() - 1].to_vec();
    knots.extend(bk.knots()[p + 1..].iter().map(|k| k + shift));
    let mut control: Vec<P> = ac[..ac.len() - 1].to_vec();
    control.extend_from_slice(bc);
    Ok((KnotVector::new(knots, p)?, control))
}

/// Continue a clamped B-spline past one end by `span` in parameter: the
/// polynomial continuation of the curve's own end derivatives, joined on.
///
/// The continuation is the Taylor polynomial of order `continuity` at the
/// end (the polynomial whose derivatives up to that order agree with the
/// curve's there), expressed in Bernstein form over the new span, raised to
/// the spline's degree and joined on with the knot at multiplicity
/// `degree`. The curve is continued rather than approximated: a polynomial
/// spline of degree at most `continuity` continues *as itself*, and so does
/// a rational curve's homogeneous polynomial: a rational circle arc
/// continued at order two stays on its circle. Orders above the degree are
/// held to the degree, which is as smooth as the spline itself is.
///
/// Extended at the start, the original run keeps its parameters and the
/// domain grows downward. Extended at the end, it grows upward.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if the
/// knot vector is not clamped or the span is not positive and finite; as
/// [`derivatives`] on a shape mismatch.
pub fn extend<P: Blend>(
    knots: &KnotVector,
    control: &[P],
    at_end: bool,
    span: f64,
    continuity: usize,
    tol: Tolerances,
) -> OgeomResult<Spline<P>> {
    check_shape(knots, control)?;
    if !knots.is_clamped() {
        ogeom_bail!(Construction, "only clamped B-splines extend");
    }
    if !(span > 0.0 && span.is_finite()) {
        ogeom_bail!(
            Construction,
            "an extension needs a positive, finite span; got {span}"
        );
    }
    if !at_end {
        // The start is the end of the reversed curve. Reversed back, the
        // extension stands before the original, which keeps its parameters
        // once the whole is slid down by the span.
        let (rk, rc) = reverse(knots, control);
        let (ek, ec) = extend(&rk, &rc, true, span, continuity, tol)?;
        let (bk, bc) = reverse(&ek, &ec);
        let (lo, hi) = knots.domain();
        return Ok((bk.reparameterized(lo - span, hi)?, bc));
    }
    let p = knots.degree();
    let k = continuity.min(p);
    let end = knots.domain_end();
    let jet = derivatives(knots, control, end, k, tol)?;
    // Monomial coefficients `D_i / i!` on `s` in `[0, span]`, in Bernstein
    // form: `b_j = sum over i <= j of C(j, i) / C(k, i) * a_i * span^i`.
    let mut bezier: Vec<P> = Vec::with_capacity(k + 1);
    for j in 0..=k {
        let mut b = P::zero();
        let (mut factorial, mut power) = (1.0_f64, 1.0_f64);
        for (i, derivative) in jet.iter().enumerate().take(j + 1) {
            if i > 0 {
                #[allow(clippy::cast_precision_loss)]
                {
                    factorial *= i as f64;
                }
                power *= span;
            }
            #[allow(clippy::cast_precision_loss)]
            let ratio = binomial_coefficient(j, i) as f64 / binomial_coefficient(k, i) as f64;
            b = b.add(derivative.scale(ratio * power / factorial));
        }
        bezier.push(b);
    }
    let mut piece_knots: Vec<f64> = Vec::with_capacity(2 * (k + 1));
    piece_knots.extend(core::iter::repeat_n(end, k + 1));
    piece_knots.extend(core::iter::repeat_n(end + span, k + 1));
    let mut piece: Spline<P> = (KnotVector::new(piece_knots, k)?, bezier);
    for _ in k..p {
        piece = elevate_degree(&piece.0, &piece.1, tol)?;
    }
    join(&(knots.clone(), control.to_vec()), &piece)
}

/// Continue a clamped B-spline past one end to `target`, over `span` in
/// parameter: a Bézier piece whose first `continuity + 1` controls carry
/// the curve's own end derivatives (as [`extend`] does) and whose last is
/// `target`, joined on. The curve is raised a degree first where the piece
/// needs one more than it has.
///
/// # Errors
///
/// As [`extend`].
pub fn extend_to<P: Blend>(
    knots: &KnotVector,
    control: &[P],
    at_end: bool,
    target: P,
    span: f64,
    continuity: usize,
    tol: Tolerances,
) -> OgeomResult<Spline<P>> {
    check_shape(knots, control)?;
    if !knots.is_clamped() {
        ogeom_bail!(Construction, "only clamped B-splines extend");
    }
    if !(span > 0.0 && span.is_finite()) {
        ogeom_bail!(
            Construction,
            "an extension needs a positive, finite span; got {span}"
        );
    }
    if !at_end {
        let (rk, rc) = reverse(knots, control);
        let (ek, ec) = extend_to(&rk, &rc, true, target, span, continuity, tol)?;
        let (bk, bc) = reverse(&ek, &ec);
        let (lo, hi) = knots.domain();
        return Ok((bk.reparameterized(lo - span, hi)?, bc));
    }
    let mut base: Spline<P> = (knots.clone(), control.to_vec());
    let k = continuity.min(base.0.degree());
    let n = k + 1;
    while base.0.degree() < n {
        base = elevate_degree(&base.0, &base.1, tol)?;
    }
    let end = base.0.domain_end();
    let jet = derivatives(&base.0, &base.1, end, k, tol)?;
    // Bernstein controls of degree `n` for the Taylor data through order
    // `k`, then the target in the last place.
    let mut bezier: Vec<P> = Vec::with_capacity(n + 1);
    for j in 0..=k {
        let mut b = P::zero();
        let (mut factorial, mut power) = (1.0_f64, 1.0_f64);
        for (i, derivative) in jet.iter().enumerate().take(j + 1) {
            if i > 0 {
                #[allow(clippy::cast_precision_loss)]
                {
                    factorial *= i as f64;
                }
                power *= span;
            }
            #[allow(clippy::cast_precision_loss)]
            let ratio = binomial_coefficient(j, i) as f64 / binomial_coefficient(n, i) as f64;
            b = b.add(derivative.scale(ratio * power / factorial));
        }
        bezier.push(b);
    }
    bezier.push(target);
    let mut piece_knots: Vec<f64> = Vec::with_capacity(2 * (n + 1));
    piece_knots.extend(core::iter::repeat_n(end, n + 1));
    piece_knots.extend(core::iter::repeat_n(end + span, n + 1));
    let mut piece: Spline<P> = (KnotVector::new(piece_knots, n)?, bezier);
    for _ in n..base.0.degree() {
        piece = elevate_degree(&piece.0, &piece.1, tol)?;
    }
    join(&base, &piece)
}

/// Split a B-spline at `u` into two, each with its own clamped knot vector.
///
/// Works by raising the multiplicity at `u` to the degree, at which point the
/// control points either side are already independent.
///
/// # Errors
///
/// As [`insert_knot`], plus [`OgeomError::Domain`](ogeom_core::OgeomError::Domain) if
/// `u` is at either end of the domain, where one half would be empty.
pub fn split<P: Blend>(
    knots: &KnotVector,
    control: &[P],
    u: f64,
    tol: Tolerances,
) -> OgeomResult<(Spline<P>, Spline<P>)> {
    check_shape(knots, control)?;
    let (start, end) = knots.domain();
    if u <= start + tol.parametric() || u >= end - tol.parametric() {
        ogeom_bail!(
            Domain,
            "cannot split at {u}, an end of the domain [{start}, {end}]"
        );
    }
    let p = knots.degree();
    let existing = knots.multiplicity_of(u);
    let (refined, points) = insert_knot(knots, control, u, p - existing, tol)?;

    // After refinement the two halves meet at a control point they share.
    let cut = refined.knots().partition_point(|k| *k < u);
    let left_points = points[..cut].to_vec();
    let right_points = points[cut - 1..].to_vec();

    let mut left_knots = refined.knots()[..cut + p].to_vec();
    left_knots.push(u);
    let mut right_knots = vec![u];
    right_knots.extend_from_slice(&refined.knots()[cut..]);

    Ok((
        (KnotVector::new(left_knots, p)?, left_points),
        (KnotVector::new(right_knots, p)?, right_points),
    ))
}

/// The piece of a B-spline over `[lo, hi]`, with both ends clamped: the
/// knot at each end raised to full multiplicity by insertion, and the knots
/// and control points past it dropped, whose basis functions vanish over
/// the piece. Insertion moves nothing, so the piece at every `t` of the
/// range is the spline at `t`, its derivatives too, up to the rounding of
/// the convex combinations that insertion takes. Its first and last control
/// points are its ends, whatever the spline's own end knots were.
///
/// The piece is cut exactly at `lo` and `hi`, so its domain is the range.
/// An end just short of a knot leaves a span as narrow as the gap; see
/// [`extend_end_span`] for continuing the next span over it instead.
///
/// # Errors
///
/// [`OgeomError::Domain`](ogeom_core::OgeomError::Domain) unless
/// `start <= lo < hi <= end` for the domain `[start, end]`; as
/// [`insert_knot`] on a shape mismatch.
pub fn restrict<P: Blend>(
    knots: &KnotVector,
    control: &[P],
    (lo, hi): (f64, f64),
    tol: Tolerances,
) -> OgeomResult<Spline<P>> {
    check_shape(knots, control)?;
    let (start, end) = knots.domain();
    if !(lo >= start && hi <= end && lo < hi) {
        ogeom_bail!(
            Domain,
            "[{lo}, {hi}] is no piece of the domain [{start}, {end}]"
        );
    }
    let p = knots.degree();
    let raise = |knots: &KnotVector, control: &[P], at: f64| {
        let needed = p.saturating_sub(knots.multiplicity_of(at));
        insert_knot(knots, control, at, needed, tol)
    };
    // The start, raised to at least `degree`: the point before its last
    // copy is the curve there, and opens the piece.
    let (k, c) = raise(knots, control, lo)?;
    let after = k.knots().partition_point(|x| *x <= lo);
    let mut piece_knots = vec![lo; p + 1];
    piece_knots.extend_from_slice(&k.knots()[after..]);
    let piece_control = c[after - p - 1..].to_vec();
    let (k, c) = raise(&KnotVector::new(piece_knots, p)?, &piece_control, hi)?;
    // The end, likewise: its first copy closes the piece, the point before
    // it the curve there.
    let first = k.knots().partition_point(|x| *x < hi);
    let mut piece_knots = k.knots()[..first + p].to_vec();
    piece_knots.push(hi);
    Ok((KnotVector::new(piece_knots, p)?, c[..first].to_vec()))
}

/// A clamped end of a B-spline moved to `to` along its end span's own
/// polynomial: the span next to that end, continued past the end or cut
/// short of it, with every other span unchanged. At the start `to` must
/// lie below the first interior knot, at the end above the last.
///
/// Each control point that reads the end knot is the polar form of the end
/// span's polynomial at arguments that include it; each copy of the end
/// knot among them is replaced by `to` in turn, the polar form being
/// affine in each argument, so the result is that polynomial's own control
/// points over the moved span. A control point that also reads the next
/// knot is shared with the next span, whose polynomial has the same polar
/// form at those arguments, so that span is unchanged. Each step blends
/// neighbouring control points with weights `1 - s` and `s`, `s` the
/// ratio of the move to the span: rounding of a few units in the last
/// place of the control points where the move is small.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if
/// that end is not clamped or `to` does not leave the end span a positive
/// width; [`OgeomError::Dimension`](ogeom_core::OgeomError::Dimension) on a
/// shape mismatch.
pub fn extend_end_span<P: Blend>(
    knots: &KnotVector,
    control: &[P],
    at_end: bool,
    to: f64,
) -> OgeomResult<Spline<P>> {
    check_shape(knots, control)?;
    let p = knots.degree();
    let k = knots.knots();
    let n = control.len();
    let mut points = control.to_vec();
    let mut moved = k.to_vec();
    if at_end {
        let end = k[n];
        let before = k[n - 1];
        if k[n..].iter().any(|x| *x != end) || !to.is_finite() || to <= before {
            ogeom_bail!(
                Construction,
                "cannot move the end of the span [{before}, {end}] to {to}"
            );
        }
        // Control `n - 1 - i` reads `p - i` copies of the end knot after
        // `i` interior knots; each pass takes one copy to `to`, blending
        // towards the control before it, whose next argument is the knot
        // `k[n - 1 - i]`.
        for pass in 1..=p {
            for i in 0..=p - pass {
                let j = n - 1 - i;
                let s = (to - end) / (k[n - 1 - i] - end);
                points[j] = points[j].lerp(points[j - 1], s);
            }
        }
        for x in &mut moved[n..] {
            *x = to;
        }
    } else {
        let start = k[p];
        let after = k[p + 1];
        if k[..=p].iter().any(|x| *x != start) || !to.is_finite() || to >= after {
            ogeom_bail!(
                Construction,
                "cannot move the start of the span [{start}, {after}] to {to}"
            );
        }
        for pass in 1..=p {
            for i in 0..=p - pass {
                let s = (to - start) / (k[p + 1 + i] - start);
                points[i] = points[i].lerp(points[i + 1], s);
            }
        }
        for x in &mut moved[..=p] {
            *x = to;
        }
    }
    Ok((KnotVector::new(moved, p)?, points))
}

/// Decompose a B-spline into its Bézier segments.
///
/// Returns one control-point array per segment, each of `degree + 1` points,
/// together with the parameter interval it covers. Many algorithms (plotting,
/// intersection, conversion to exchange formats) are far simpler on Bézier
/// pieces than on the whole spline.
///
/// # Errors
///
/// As [`insert_knot`].
pub fn to_bezier_segments<P: Blend>(
    knots: &KnotVector,
    control: &[P],
    tol: Tolerances,
) -> OgeomResult<Vec<BezierSegment<P>>> {
    check_shape(knots, control)?;
    let p = knots.degree();
    let end = knots.domain().1;

    // Raise every knot of the domain to full multiplicity, its ends too: an
    // unclamped vector's curve starts and ends inside its first and last
    // spans' hulls, and only a clamped end makes a segment's first control
    // point its first point. The start is raised in place. The end is the
    // start of the reversed curve.
    let clamp_start = |knots: &KnotVector, control: &[P]| -> OgeomResult<Spline<P>> {
        let (start, _) = knots.domain();
        let needed = p.saturating_sub(knots.multiplicity_of(start));
        insert_knot(knots, control, start, needed, tol)
    };
    let (mut current_knots, mut current_points) = clamp_start(knots, control)?;
    if current_knots.multiplicity_of(end) < p {
        let (reversed_knots, reversed_points) = reverse(&current_knots, &current_points);
        let (reversed_knots, reversed_points) = clamp_start(&reversed_knots, &reversed_points)?;
        (current_knots, current_points) = reverse(&reversed_knots, &reversed_points);
    }
    let (start, end) = current_knots.domain();
    let mut sliding = Sliding::new(current_knots.knots(), &current_points, p);
    let mut inserted = false;
    for (value, multiplicity) in current_knots.distinct() {
        if value <= start || value >= end {
            continue;
        }
        let needed = p.saturating_sub(multiplicity);
        if needed > 0 {
            sliding.insert(value, needed, tol)?;
            inserted = true;
        }
    }
    if inserted {
        let (k, c) = sliding.finish();
        current_knots = KnotVector::new(k, p)?;
        current_points = c;
    }

    let breaks: Vec<f64> = core::iter::once(start)
        .chain(
            current_knots
                .distinct()
                .into_iter()
                .filter(|(v, _)| *v > start && *v < end)
                .map(|(v, _)| v),
        )
        .chain(core::iter::once(end))
        .collect();

    // Each segment's points are the `p + 1` its span reads.
    let mut out = Vec::with_capacity(breaks.len() - 1);
    for w in breaks.windows(2) {
        let span = current_knots.span(f64::midpoint(w[0], w[1]), tol)?;
        out.push(((w[0], w[1]), current_points[span - p..=span].to_vec()));
    }
    Ok(out)
}

/// Raise the degree by one, leaving the curve unchanged.
///
/// Works segment by segment on the Bézier decomposition, where degree elevation
/// is the exact closed form `Q[i] = (i/(p+1)) P[i-1] + (1 - i/(p+1)) P[i]`, and
/// reassembles by removing the knots that were introduced: an interior knot of
/// multiplicity `m` comes back with `m + 1`, so the curve keeps its continuity
/// there.
///
/// # Errors
///
/// As [`to_bezier_segments`].
pub fn elevate_degree<P: Blend>(
    knots: &KnotVector,
    control: &[P],
    tol: Tolerances,
) -> OgeomResult<Spline<P>> {
    check_shape(knots, control)?;
    let p = knots.degree();
    let segments = to_bezier_segments(knots, control, tol)?;

    let mut points: Vec<P> = Vec::with_capacity(segments.len() * (p + 1) + 1);
    let mut new_knots: Vec<f64> = Vec::new();

    for (index, ((a, b), segment)) in segments.iter().enumerate() {
        // The elevated Bezier segment has p + 2 control points.
        let mut elevated: Vec<P> = Vec::with_capacity(p + 2);
        elevated.push(segment[0]);
        #[allow(clippy::cast_precision_loss)]
        for i in 1..=p {
            let t = i as f64 / (p + 1) as f64;
            elevated.push(segment[i - 1].lerp(segment[i], 1.0 - t));
        }
        elevated.push(segment[p]);

        if index == 0 {
            points.extend_from_slice(&elevated);
            new_knots.extend(core::iter::repeat_n(*a, p + 2));
        } else {
            // The shared endpoint is already present.
            points.extend_from_slice(&elevated[1..]);
            new_knots.extend(core::iter::repeat_n(*a, p + 1));
        }
        if index == segments.len() - 1 {
            new_knots.extend(core::iter::repeat_n(*b, p + 2));
        }
    }

    // Each interior knot stands at full multiplicity, `p + 1` in degree
    // `p + 1`. The curve is as smooth there as it was, so all but `m + 1`
    // come out exactly.
    let mut sliding = Sliding::new(&new_knots, &points, p + 1);
    for (value, multiplicity) in knots.distinct() {
        let (start, end) = knots.domain();
        if value <= start || value >= end {
            continue;
        }
        for _ in multiplicity..p {
            sliding.remove(value);
        }
    }
    let (new_knots, points) = sliding.finish();

    Ok((KnotVector::new(new_knots, p + 1)?, points))
}

/// The product of two Bézier pieces over one interval, in the Bernstein
/// basis of the summed degree: `c[k] = sum over i + j = k of
/// C(m, i) C(n, j) / C(m + n, k) a[i] b[j]`. Exact, as the product of two
/// polynomials is.
#[must_use]
pub fn bezier_product<P: Blend>(a: &[f64], b: &[P]) -> Vec<P> {
    let (m, n) = (a.len().saturating_sub(1), b.len().saturating_sub(1));
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    #[allow(clippy::cast_precision_loss, reason = "binomials of small degrees")]
    let choose = |n: usize, k: usize| binomial_coefficient(n, k) as f64;
    (0..=m + n)
        .map(|k| {
            let whole = choose(m + n, k);
            (k.saturating_sub(n)..=m.min(k)).fold(P::zero(), |acc, i| {
                acc.add(b[k - i].scale(a[i] * choose(m, i) * choose(n, k - i) / whole))
            })
        })
        .collect()
}

/// The product of a scalar spline and another over one domain, exactly: of
/// the summed degree, each interior knot as smooth as the rougher factor
/// is there.
///
/// Both are cut into Bézier pieces at every knot of either, each pair of
/// pieces multiplied by [`bezier_product`], and the pieces joined. Each
/// knot is then taken back out as many times as the product is smooth
/// there, which is exact because the product is that smooth.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if
/// the domains differ; as [`to_bezier_segments`] otherwise.
pub fn product<P: Blend>(
    a: &Spline<f64>,
    b: &Spline<P>,
    tol: Tolerances,
) -> OgeomResult<Spline<P>> {
    check_shape(&a.0, &a.1)?;
    check_shape(&b.0, &b.1)?;
    let (start, end) = a.0.domain();
    if b.0.domain() != (start, end) {
        ogeom_bail!(
            Construction,
            "a product needs both factors over one domain, got {:?} and {:?}",
            a.0.domain(),
            b.0.domain()
        );
    }
    let inside = |knots: &KnotVector| -> Vec<(f64, usize)> {
        knots
            .distinct()
            .into_iter()
            .filter(|(v, _)| *v > start && *v < end)
            .collect()
    };
    let (da, db) = (a.0.degree(), b.0.degree());
    let degree = da + db;
    // Each break, and how smooth the product is there: as smooth as the
    // rougher factor, a factor without the knot being a polynomial there.
    let mut breaks: Vec<(f64, usize)> = Vec::new();
    for (value, mult) in inside(&a.0) {
        breaks.push((value, da - mult.min(da)));
    }
    // The first factor's breaks are ascending and distinct, so a value's
    // match among them is the first at or above it.
    let ours = breaks.len();
    for (value, mult) in inside(&b.0) {
        let smooth = db - mult.min(db);
        let at = breaks[..ours].partition_point(|(v, _)| *v < value);
        match breaks[..ours].get_mut(at).filter(|(v, _)| *v == value) {
            Some(entry) => entry.1 = entry.1.min(smooth),
            None => breaks.push((value, smooth)),
        }
    }
    breaks.sort_by(|x, y| x.0.total_cmp(&y.0));
    let at: Vec<f64> = breaks.iter().map(|(value, _)| *value).collect();
    let pieces_a = cut_at(a, &at, tol)?;
    let pieces_b = cut_at(b, &at, tol)?;
    if pieces_a.len() != pieces_b.len() {
        ogeom_bail!(Construction, "the factors did not cut into the same pieces");
    }
    let mut knots: Vec<f64> = vec![start; degree + 1];
    let mut points: Vec<P> = Vec::with_capacity(pieces_a.len() * degree + 1);
    for (index, ((range, pa), (_, pb))) in pieces_a.iter().zip(&pieces_b).enumerate() {
        let piece = bezier_product(pa, pb);
        if index == 0 {
            points.extend_from_slice(&piece);
        } else {
            // The pieces meet: the product is continuous where both are.
            if let Some(last) = points.last_mut() {
                *last = last.lerp(piece[0], 0.5);
            }
            points.extend_from_slice(&piece[1..]);
        }
        if index + 1 < pieces_a.len() {
            knots.extend(core::iter::repeat_n(range.1, degree));
        }
    }
    knots.extend(core::iter::repeat_n(end, degree + 1));
    let mut sliding = Sliding::new(&knots, &points, degree);
    for (value, smooth) in breaks {
        for _ in 0..smooth.min(degree - 1) {
            sliding.remove(value);
        }
    }
    let (knots, points) = sliding.finish();
    Ok((KnotVector::new(knots, degree)?, points))
}

/// A spline's Bézier pieces, cut at every knot it has and at each of `at`.
fn cut_at<P: Blend>(
    spline: &Spline<P>,
    at: &[f64],
    tol: Tolerances,
) -> OgeomResult<Vec<BezierSegment<P>>> {
    let (mut knots, mut control) = spline.clone();
    for value in at {
        if knots.multiplicity_of(*value) == 0 {
            (knots, control) = insert_knot(&knots, &control, *value, 1, tol)?;
        }
    }
    to_bezier_segments(&knots, &control, tol)
}

/// A spline edited at ascending interior knot values, each edit made on a
/// window of it about its value instead of on the whole.
///
/// An edit here, [`insert_knot`] or [`remove_knot_once`], reads and writes
/// only the run of knots at its value, the `degree + 1` knots on either side
/// of the run and the points those carry, by their places relative to the
/// run. A window that holds them gives the edit the same numbers at the same
/// relative places, so it computes the same values in the same order as on
/// the whole spline. The values ascend, so what lies more than `degree + 2`
/// knots behind the current one is final: it leaves the window, and each
/// edit costs the window's length instead of the spline's.
struct Sliding<'a, P> {
    degree: usize,
    done: (Vec<f64>, Vec<P>),
    window: (Vec<f64>, Vec<P>),
    rest: (&'a [f64], &'a [P]),
    last: f64,
}

impl<'a, P: Blend> Sliding<'a, P> {
    fn new(knots: &'a [f64], control: &'a [P], degree: usize) -> Self {
        // Point `i` rides with knot `i`: the window starts with the first
        // `degree + 1` knots and no points, and each step brings one of each.
        let head = (degree + 1).min(knots.len());
        Self {
            degree,
            done: (
                Vec::with_capacity(knots.len()),
                Vec::with_capacity(control.len()),
            ),
            window: (knots[..head].to_vec(), Vec::new()),
            rest: (&knots[head..], control),
            last: f64::NEG_INFINITY,
        }
    }

    /// Slide the window to `value`: `degree + 2` knots past its run where
    /// the spline has them, and no more than `degree + 2` before it.
    fn slide(&mut self, value: f64) {
        debug_assert!(value >= self.last, "the edits' values must ascend");
        self.last = value;
        let margin = self.degree + 2;
        while self
            .window
            .0
            .iter()
            .rev()
            .take_while(|k| **k > value)
            .count()
            < margin
        {
            let (Some((k, knots)), Some((c, control))) =
                (self.rest.0.split_first(), self.rest.1.split_first())
            else {
                break;
            };
            self.window.0.push(*k);
            self.window.1.push(*c);
            self.rest = (knots, control);
        }
        // The domain's end lies past an interior value, and `degree + 1`
        // knots with it, so the window holds a point for each knot behind.
        let behind = self.window.0.partition_point(|k| *k < value);
        if behind > margin {
            let gone = behind - margin;
            self.done.0.extend(self.window.0.drain(..gone));
            self.done.1.extend(self.window.1.drain(..gone));
        }
    }

    /// [`insert_knot`] of `count` copies of the interior `value`.
    fn insert(&mut self, value: f64, count: usize, tol: Tolerances) -> OgeomResult<()> {
        self.slide(value);
        let knots = KnotVector::new(core::mem::take(&mut self.window.0), self.degree)?;
        let (knots, control) = insert_knot(&knots, &self.window.1, value, count, tol)?;
        self.window = (knots.knots().to_vec(), control);
        Ok(())
    }

    /// [`remove_knot_once`] of the interior `value`.
    fn remove(&mut self, value: f64) {
        self.slide(value);
        self.window = remove_knot_once(&self.window.0, &self.window.1, self.degree, value);
    }

    /// The edited spline's knots and points.
    fn finish(self) -> (Vec<f64>, Vec<P>) {
        let (mut knots, mut control) = self.done;
        knots.extend(self.window.0);
        knots.extend_from_slice(self.rest.0);
        control.extend(self.window.1);
        control.extend_from_slice(self.rest.1);
        (knots, control)
    }
}

/// One occurrence of the interior knot `u` taken out of a degree-`p` spline
/// the knot is exactly removable from: the inverse of inserting it, solved
/// from both ends of the points it touches and met in the middle.
fn remove_knot_once<P: Blend>(
    knots: &[f64],
    control: &[P],
    p: usize,
    u: f64,
) -> (Vec<f64>, Vec<P>) {
    let Some(r) = knots.iter().rposition(|k| *k == u) else {
        return (knots.to_vec(), control.to_vec());
    };
    let left = knots.iter().filter(|k| **k == u).count() - 1;
    let mut reduced = knots.to_vec();
    reduced.remove(r);
    // Inserting `u` into the reduced spline rewrites its points `lo..=hi`:
    // `P[i] = a[i] Q[i] + (1 - a[i]) Q[i - 1]`, keeping those before and
    // shifting those after by one.
    let k = r - 1;
    let (lo, hi) = (k + 1 - p, k - left);
    let alpha = |i: usize| (u - reduced[i]) / (reduced[i + p] - reduced[i]);
    let mut q: Vec<P> = Vec::with_capacity(control.len() - 1);
    q.extend_from_slice(&control[..lo]);
    let mut forward: Vec<P> = Vec::with_capacity(hi - lo);
    let mut previous = control[lo - 1];
    for (i, point) in control.iter().enumerate().take(hi).skip(lo) {
        let a = alpha(i);
        previous = point.sub(previous.scale(1.0 - a)).scale(1.0 / a);
        forward.push(previous);
    }
    let mut backward: Vec<P> = vec![P::zero(); hi - lo];
    let mut next = control[hi + 1];
    for i in (lo + 1..=hi).rev() {
        let a = alpha(i);
        next = control[i].sub(next.scale(a)).scale(1.0 / (1.0 - a));
        backward[i - 1 - lo] = next;
    }
    let middle = (hi - lo) / 2;
    for j in 0..hi - lo {
        q.push(if j < middle { forward[j] } else { backward[j] });
    }
    q.extend_from_slice(&control[hi + 1..]);
    (reduced, q)
}

/// Reverse the parameter direction, leaving the curve's shape unchanged.
#[must_use]
pub fn reverse<P: Blend>(knots: &KnotVector, control: &[P]) -> Spline<P> {
    let mut points = control.to_vec();
    points.reverse();
    (knots.reversed(), points)
}

/// Evaluate a rational B-spline: de Boor in homogeneous coordinates, then
/// divide through by the weight.
///
/// # Errors
///
/// As [`evaluate`], plus [`OgeomError::Numeric`](ogeom_core::OgeomError::Numeric) if the
/// accumulated weight vanishes, which positive input weights make impossible.
pub fn evaluate_rational<P: Blend>(
    knots: &KnotVector,
    control: &[Weighted<P>],
    u: f64,
    tol: Tolerances,
) -> OgeomResult<P> {
    let h = evaluate(knots, control, u, tol)?;
    if h.weight.abs() <= tol.confusion() {
        ogeom_bail!(Numeric, "rational evaluation produced a vanishing weight");
    }
    Ok(h.point())
}

/// Evaluate a rational B-spline and its derivatives up to order `n`.
///
/// The quotient rule applied to the homogeneous form. Differentiating the
/// projected curve directly is not an option: the projection is a quotient, so
/// its derivatives mix all lower orders.
///
/// # Errors
///
/// As [`evaluate_rational`].
pub fn rational_derivatives<P: Blend>(
    knots: &KnotVector,
    control: &[Weighted<P>],
    u: f64,
    n: usize,
    tol: Tolerances,
) -> OgeomResult<Vec<P>> {
    let homogeneous: SmallVec<[Weighted<P>; 4]> = derivative_sums(knots, control, u, n, tol)?;
    project_derivatives(&homogeneous, tol)
}

/// A rational curve's derivatives from its homogeneous ones, as
/// [`derivatives`] gives them over the weighted control points: the
/// quotient rule of [`rational_derivatives`], for a caller that reads the
/// homogeneous ones too.
///
/// # Errors
///
/// Where the weight at the point vanishes, or `homogeneous` is empty.
#[inline(always)]
pub fn project_derivatives<P: Blend>(
    homogeneous: &[Weighted<P>],
    tol: Tolerances,
) -> OgeomResult<Vec<P>> {
    let Some(first) = homogeneous.first() else {
        ogeom_bail!(Numeric, "no homogeneous derivatives to project");
    };
    if first.weight.abs() <= tol.confusion() {
        ogeom_bail!(Numeric, "rational evaluation produced a vanishing weight");
    }

    // C^(k) = ( A^(k) - sum_{i=1..k} C(k,i) w^(i) C^(k-i) ) / w
    let mut out: Vec<P> = Vec::with_capacity(homogeneous.len());
    for (order, term) in homogeneous.iter().enumerate() {
        let mut value = term.scaled;
        for i in 1..=order {
            #[allow(clippy::cast_precision_loss)]
            let binomial = binomial_coefficient(order, i) as f64;
            value = value.sub(out[order - i].scale(binomial * homogeneous[i].weight));
        }
        out.push(value.scale(1.0 / first.weight));
    }
    Ok(out)
}

/// `n choose k`, computed multiplicatively so it stays exact for the small
/// values derivative formulas need.
#[must_use]
pub fn binomial_coefficient(n: usize, k: usize) -> u64 {
    if k > n {
        return 0;
    }
    let k = k.min(n - k);
    let mut result = 1_u64;
    for i in 0..k {
        result = result * (n - i) as u64 / (i as u64 + 1);
    }
    result
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod join_tests {
    use super::*;
    use crate::Point;

    #[test]
    fn a_joined_spline_evaluates_as_its_two_halves_did() {
        let tol = Tolerances::millimetres();
        let control: Vec<Point> = (0..6)
            .map(|i| Point::new(f64::from(i), f64::from(i * i % 5), 0.0))
            .collect();
        let knots = KnotVector::clamped_uniform(3, control.len()).unwrap();
        let ((lk, lc), (rk, rc)) = split(&knots, &control, 0.4, tol).unwrap();
        let (jk, jc) = join(&(lk, lc), &(rk, rc)).unwrap();
        assert_eq!(
            jk.domain(),
            knots.domain(),
            "the domain is the two laid end to end"
        );
        assert_eq!(
            jc.len() + 3 + 1,
            jk.knots().len(),
            "the knots fit the controls"
        );
        for i in 0..=20 {
            let u = f64::from(i) / 20.0;
            let before = evaluate(&knots, &control, u, tol).unwrap();
            let after = evaluate(&jk, &jc, u, tol).unwrap();
            assert!(
                before.is_equal(after, tol),
                "at {u}: {before:?} became {after:?}"
            );
        }
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod product_tests {
    use super::*;
    use crate::Vector;

    const T: Tolerances = Tolerances::millimetres();

    /// A product is the pointwise product, of the summed degree, and as
    /// smooth at each knot as the rougher factor: a knot of one factor
    /// only, a knot both share, and a double knot of one.
    #[test]
    fn a_product_is_the_pointwise_product_and_keeps_the_smoothness() {
        let scalar: Spline<f64> = (
            KnotVector::new(vec![0.0, 0.0, 0.0, 0.0, 0.3, 0.6, 1.0, 1.0, 1.0, 1.0], 3).unwrap(),
            vec![1.0, -2.0, 0.5, 3.0, -1.0, 2.0],
        );
        let vector: Spline<Vector> = (
            KnotVector::new(vec![0.0, 0.0, 0.0, 0.6, 0.8, 0.8, 1.0, 1.0, 1.0], 2).unwrap(),
            (0..6)
                .map(|i| {
                    let i = f64::from(i);
                    Vector::new(i, 1.0 - i * i * 0.3, (i * 1.7).sin())
                })
                .collect(),
        );
        let (knots, control) = product(&scalar, &vector, T).unwrap();
        assert_eq!(knots.degree(), 5);
        // C2 against C1 at 0.6 is C1, multiplicity 4; C1 alone at 0.3 is
        // C2, 3 for the cubic; the double knot at 0.8 is C0, 5.
        assert_eq!(
            knots.distinct(),
            vec![(0.0, 6), (0.3, 3), (0.6, 4), (0.8, 5), (1.0, 6)]
        );
        for k in 0..=200 {
            let t = f64::from(k) / 200.0;
            let want = evaluate(&vector.0, &vector.1, t, T)
                .unwrap()
                .scale(evaluate(&scalar.0, &scalar.1, t, T).unwrap());
            let got = evaluate(&knots, &control, t, T).unwrap();
            assert!(
                (got - want).magnitude() < 1e-12,
                "at {t}: {got:?} against {want:?}"
            );
        }
    }

    #[test]
    fn factors_over_different_domains_are_refused() {
        let a: Spline<f64> = (
            KnotVector::new(vec![0.0, 0.0, 1.0, 1.0], 1).unwrap(),
            vec![1.0, 2.0],
        );
        let b: Spline<f64> = (
            KnotVector::new(vec![0.0, 0.0, 2.0, 2.0], 1).unwrap(),
            vec![1.0, 2.0],
        );
        assert!(product(&a, &b, T).is_err());
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use approx::assert_relative_eq;

    const T: Tolerances = Tolerances::millimetres();

    /// An extension continues the curve: the original run evaluates as it
    /// did, the derivatives agree at the join to the order asked, and the
    /// domain grows by the span at the end asked for.
    #[test]
    fn an_extension_continues_the_curve_to_its_order() {
        let knots = KnotVector::clamped_uniform(3, 6).unwrap();
        let control = vec![
            Point::new(0.0, 0.0, 0.0),
            Point::new(1.0, 2.0, 0.5),
            Point::new(2.5, 1.0, -0.5),
            Point::new(4.0, 3.0, 1.0),
            Point::new(5.0, 0.5, 0.0),
            Point::new(6.0, 2.0, 2.0),
        ];
        let (lo, hi) = knots.domain();
        for at_end in [true, false] {
            let (ek, ec) = extend(&knots, &control, at_end, 0.4, 2, T).unwrap();
            let (elo, ehi) = ek.domain();
            if at_end {
                assert!((elo - lo).abs() < 1e-12 && (ehi - (hi + 0.4)).abs() < 1e-12);
            } else {
                assert!((elo - (lo - 0.4)).abs() < 1e-12 && (ehi - hi).abs() < 1e-12);
            }
            for i in 0..=10 {
                let u = lo + (hi - lo) * f64::from(i) / 10.0;
                let was = evaluate(&knots, &control, u, T).unwrap();
                let now = evaluate(&ek, &ec, u, T).unwrap();
                assert!(
                    was.distance(now) < 1e-9,
                    "the original run at {u}: {was:?} vs {now:?}"
                );
            }
            // A hair either side of the join: the jets agree to the order
            // asked, up to the next derivative's step across the hair.
            let join_at = if at_end { hi } else { lo };
            let step = if at_end { 1e-7 } else { -1e-7 };
            let inside = derivatives(&knots, &control, join_at - step, 2, T).unwrap();
            let outside = derivatives(&ek, &ec, join_at + step, 2, T).unwrap();
            for order in 0..=2 {
                let (a, b) = (inside[order], outside[order]);
                let gap = a.to_vector().sub(b.to_vector()).magnitude();
                let scale = a.to_vector().magnitude().max(1.0);
                assert!(
                    gap < scale * 1e-4,
                    "order {order} across the join: {a:?} vs {b:?}"
                );
            }
        }
    }

    fn cubic_curve() -> (KnotVector, Vec<Point>) {
        let control = vec![
            Point::new(0.0, 0.0, 0.0),
            Point::new(1.0, 2.0, 0.0),
            Point::new(3.0, 3.0, 1.0),
            Point::new(5.0, 1.0, 2.0),
            Point::new(6.0, -1.0, 1.0),
            Point::new(8.0, 0.0, 0.0),
        ];
        (
            KnotVector::clamped_uniform(3, control.len()).unwrap(),
            control,
        )
    }

    fn sample(knots: &KnotVector, control: &[Point], n: usize) -> Vec<Point> {
        let (a, b) = knots.domain();
        (0..=n)
            .map(|i| {
                #[allow(clippy::cast_precision_loss)]
                let u = a + (b - a) * (i as f64 / n as f64);
                evaluate(knots, control, u, T).unwrap()
            })
            .collect()
    }

    #[test]
    fn a_clamped_curve_interpolates_its_end_points() {
        let (k, c) = cubic_curve();
        let (a, b) = k.domain();
        assert!(evaluate(&k, &c, a, T).unwrap().is_equal(c[0], T));
        assert!(evaluate(&k, &c, b, T).unwrap().is_equal(c[c.len() - 1], T));
    }

    #[test]
    fn de_boor_agrees_with_the_basis_function_sum() {
        // Two independent routes to the same value. They must agree.
        let (k, c) = cubic_curve();
        for i in 0..=50 {
            let u = f64::from(i) / 50.0;
            let span = k.span(u, T).unwrap();
            let basis = k.basis(span, u);
            let mut sum = Vector::ZERO;
            for j in 0..=k.degree() {
                sum += c[span - k.degree() + j].to_vector() * basis[j];
            }
            let de_boor = evaluate(&k, &c, u, T).unwrap();
            assert!(de_boor.is_equal(Point::from_vector(sum), T), "at u = {u}");
        }
    }

    #[test]
    fn shape_mismatches_and_out_of_domain_parameters_are_refused() {
        let (k, c) = cubic_curve();
        assert!(
            evaluate(&k, &c[..3], 0.5, T).is_err(),
            "too few control points"
        );
        assert!(evaluate(&k, &c, -0.1, T).is_err());
        assert!(evaluate(&k, &c, 1.1, T).is_err());
    }

    #[test]
    fn derivatives_agree_with_finite_differences() {
        let (k, c) = cubic_curve();
        let h = 1e-6;
        for i in 1..20 {
            let u = f64::from(i) / 20.0;
            let d = derivatives(&k, &c, u, 2, T).unwrap();
            assert!(d[0].is_equal(evaluate(&k, &c, u, T).unwrap(), T));

            let ahead = evaluate(&k, &c, u + h, T).unwrap();
            let behind = evaluate(&k, &c, u - h, T).unwrap();
            let numeric = (ahead - behind) * (1.0 / (2.0 * h));
            assert!(
                (d[1].to_vector() - numeric).magnitude() < 1e-5,
                "first derivative disagrees at {u}"
            );
        }
    }

    #[test]
    fn knot_insertion_does_not_move_the_curve() {
        let (k, c) = cubic_curve();
        let before = sample(&k, &c, 100);
        for (value, count) in [(0.25, 1), (0.5, 2), (0.75, 3), (0.1, 1)] {
            let (k2, c2) = insert_knot(&k, &c, value, count, T).unwrap();
            assert_eq!(c2.len(), c.len() + count);
            assert_eq!(k2.multiplicity_of(value), k.multiplicity_of(value) + count);
            let after = sample(&k2, &c2, 100);
            for (a, b) in before.iter().zip(&after) {
                assert!(
                    a.is_equal(*b, T),
                    "inserting {count} at {value} moved the curve"
                );
            }
        }
    }

    /// An unclamped cubic, uniform knots: a knot inserted at either end of
    /// its domain, up to the degree, leaves the curve where it was, and the
    /// curve with its end knots so repeated evaluates at its ends.
    #[test]
    fn insertion_at_an_unclamped_domain_end_does_not_move_the_curve() {
        let k = KnotVector::new((0..=9).map(f64::from).collect(), 3).unwrap();
        let c: Vec<Point> = [
            (0.0, 0.0),
            (4.0, 0.0),
            (5.0, 3.0),
            (2.0, 5.0),
            (-1.0, 3.0),
            (0.0, 1.0),
        ]
        .into_iter()
        .map(|(x, y)| Point::new(x, y, 0.5 * x))
        .collect();
        let (lo, hi) = k.domain();
        for value in [lo, hi] {
            for count in 1..=2 {
                let (k2, c2) = insert_knot(&k, &c, value, count, T).unwrap();
                for i in 0..=40 {
                    let u = lo + (hi - lo) * f64::from(i) / 40.0;
                    let (a, b) = (
                        evaluate(&k, &c, u, T).unwrap(),
                        evaluate(&k2, &c2, u, T).unwrap(),
                    );
                    assert!(
                        a.is_equal(b, T),
                        "{count} at {value} moved u {u}: {a:?} {b:?}"
                    );
                }
            }
        }
    }

    #[test]
    fn repeated_insertion_matches_a_single_multiple_insertion() {
        let (k, c) = cubic_curve();
        let (ka, ca) = insert_knot(&k, &c, 0.4, 3, T).unwrap();

        let (k1, c1) = insert_knot(&k, &c, 0.4, 1, T).unwrap();
        let (k2, c2) = insert_knot(&k1, &c1, 0.4, 1, T).unwrap();
        let (kb, cb) = insert_knot(&k2, &c2, 0.4, 1, T).unwrap();

        assert_eq!(ka.knots(), kb.knots());
        for (a, b) in ca.iter().zip(&cb) {
            assert!(a.is_equal(*b, T));
        }
    }

    #[test]
    fn insertion_beyond_the_degree_is_refused() {
        let (k, c) = cubic_curve();
        assert!(insert_knot(&k, &c, 0.5, 4, T).is_err());
        assert!(insert_knot(&k, &c, 0.5, 3, T).is_ok());
        assert!(
            insert_knot(&k, &c, 2.0, 1, T).is_err(),
            "outside the domain"
        );
    }

    #[test]
    fn splitting_reproduces_both_halves_of_the_original() {
        let (k, c) = cubic_curve();
        let cut = 0.4;
        let ((lk, lc), (rk, rc)) = split(&k, &c, cut, T).unwrap();

        assert_relative_eq!(lk.domain().1, cut, epsilon = 1e-15);
        assert_relative_eq!(rk.domain().0, cut, epsilon = 1e-15);
        assert!(lk.is_clamped() && rk.is_clamped());

        for i in 0..=40 {
            let t = f64::from(i) / 40.0;
            let left_u = lk.domain().0 + (cut - lk.domain().0) * t;
            let right_u = cut + (rk.domain().1 - cut) * t;
            assert!(
                evaluate(&lk, &lc, left_u, T)
                    .unwrap()
                    .is_equal(evaluate(&k, &c, left_u, T).unwrap(), T),
                "left half diverges at {left_u}"
            );
            assert!(
                evaluate(&rk, &rc, right_u, T)
                    .unwrap()
                    .is_equal(evaluate(&k, &c, right_u, T).unwrap(), T),
                "right half diverges at {right_u}"
            );
        }
    }

    #[test]
    fn splitting_at_an_end_of_the_domain_is_refused() {
        let (k, c) = cubic_curve();
        assert!(split(&k, &c, 0.0, T).is_err());
        assert!(split(&k, &c, 1.0, T).is_err());
    }

    #[test]
    fn an_unclamped_curve_decomposes_and_elevates_unchanged() {
        // A uniform cubic whose outer knots lie beyond its domain [3, 6].
        let knots = KnotVector::new((0..10).map(f64::from).collect(), 3).unwrap();
        let control = vec![
            Point::new(0.0, 0.0, 0.0),
            Point::new(5.0, 1.0, 0.0),
            Point::new(-2.0, 3.0, 1.0),
            Point::new(7.0, 2.0, 2.0),
            Point::new(1.0, -1.0, 1.0),
            Point::new(3.0, 0.0, 0.0),
        ];
        let segments = to_bezier_segments(&knots, &control, T).unwrap();
        assert_eq!(segments.len(), 3);
        for ((a, b), points) in &segments {
            let bezier = KnotVector::clamped_uniform(3, points.len()).unwrap();
            for s in [0.0, 0.25, 0.5, 1.0] {
                let on_segment = evaluate(&bezier, points, s, T).unwrap();
                let on_curve = evaluate(&knots, &control, a + (b - a) * s, T).unwrap();
                assert!(on_segment.distance(on_curve) < 1e-12, "[{a}, {b}] at {s}");
            }
        }
        let (raised, points) = elevate_degree(&knots, &control, T).unwrap();
        assert_eq!(raised.domain(), knots.domain());
        for i in 0..=30 {
            let u = 3.0 + f64::from(i) / 10.0;
            let moved = evaluate(&raised, &points, u, T)
                .unwrap()
                .distance(evaluate(&knots, &control, u, T).unwrap());
            assert!(moved < 1e-12, "elevation moved the curve {moved} at {u}");
        }
    }

    #[test]
    fn bezier_decomposition_covers_the_curve_exactly() {
        let (k, c) = cubic_curve();
        let segments = to_bezier_segments(&k, &c, T).unwrap();
        // Two interior knots means three segments.
        assert_eq!(segments.len(), 3);
        for (_, points) in &segments {
            assert_eq!(points.len(), k.degree() + 1);
        }

        // Each segment, evaluated as a Bezier, must match the original curve
        // over its own interval.
        for ((a, b), points) in &segments {
            let bezier = KnotVector::clamped_uniform(k.degree(), points.len())
                .unwrap()
                .reparameterized(*a, *b)
                .unwrap();
            for i in 0..=20 {
                let u = a + (b - a) * (f64::from(i) / 20.0);
                assert!(
                    evaluate(&bezier, points, u, T)
                        .unwrap()
                        .is_equal(evaluate(&k, &c, u, T).unwrap(), T),
                    "segment [{a}, {b}] diverges at {u}"
                );
            }
        }
    }

    #[test]
    fn degree_elevation_does_not_move_the_curve() {
        let (k, c) = cubic_curve();
        let before = sample(&k, &c, 100);
        let (k2, c2) = elevate_degree(&k, &c, T).unwrap();
        assert_eq!(k2.degree(), k.degree() + 1);
        assert_eq!(k2.domain(), k.domain());

        let after = sample(&k2, &c2, 100);
        for (a, b) in before.iter().zip(&after) {
            assert!(a.is_equal(*b, T), "elevation moved the curve");
        }
    }

    #[test]
    fn elevation_keeps_the_continuity_at_every_knot() {
        let (k, c) = cubic_curve();
        let (k2, c2) = elevate_degree(&k, &c, T).unwrap();
        let interior = |v: &KnotVector| -> Vec<(f64, usize)> {
            let (a, b) = v.domain();
            v.distinct()
                .into_iter()
                .filter(|(x, _)| *x > a && *x < b)
                .collect()
        };
        let raised: Vec<(f64, usize)> = interior(&k).into_iter().map(|(x, m)| (x, m + 1)).collect();
        assert_eq!(interior(&k2), raised);
        let before = sample(&k, &c, 100);
        for (a, b) in before.iter().zip(&sample(&k2, &c2, 100)) {
            assert!(a.distance(*b) < 1e-12, "elevation moved the curve");
        }
        // Second derivatives agree from either side of a knot.
        for (x, _) in interior(&k2) {
            let left = derivatives(&k2, &c2, x - 1e-9, 2, T).unwrap()[2];
            let right = derivatives(&k2, &c2, x + 1e-9, 2, T).unwrap()[2];
            assert!(
                left.distance(right) < 1e-5,
                "{left:?} against {right:?} at {x}"
            );
        }
    }

    #[test]
    fn elevation_twice_is_still_the_same_curve() {
        let (k, c) = cubic_curve();
        let before = sample(&k, &c, 60);
        let (k1, c1) = elevate_degree(&k, &c, T).unwrap();
        let (k2, c2) = elevate_degree(&k1, &c1, T).unwrap();
        assert_eq!(k2.degree(), 5);
        for (a, b) in before.iter().zip(&sample(&k2, &c2, 60)) {
            assert!(a.is_equal(*b, T));
        }
    }

    #[test]
    fn reversal_traverses_the_same_points_backwards() {
        let (k, c) = cubic_curve();
        let (rk, rc) = reverse(&k, &c);
        let (a, b) = k.domain();
        for i in 0..=40 {
            let t = f64::from(i) / 40.0;
            let forward = evaluate(&k, &c, a + (b - a) * t, T).unwrap();
            let backward = evaluate(&rk, &rc, a + (b - a) * (1.0 - t), T).unwrap();
            assert!(forward.is_equal(backward, T), "at t = {t}");
        }
    }

    /// A quarter circle, exactly, as a rational quadratic. This is the reason
    /// rational geometry exists: no polynomial curve is a circular arc.
    fn quarter_circle() -> (KnotVector, Vec<Weighted<Point>>) {
        let w = core::f64::consts::FRAC_1_SQRT_2;
        let control = vec![
            Weighted::new(Point::new(1.0, 0.0, 0.0), 1.0, T).unwrap(),
            Weighted::new(Point::new(1.0, 1.0, 0.0), w, T).unwrap(),
            Weighted::new(Point::new(0.0, 1.0, 0.0), 1.0, T).unwrap(),
        ];
        (KnotVector::clamped_uniform(2, 3).unwrap(), control)
    }

    #[test]
    fn a_rational_quadratic_traces_an_exact_circular_arc() {
        let (k, c) = quarter_circle();
        for i in 0..=100 {
            let u = f64::from(i) / 100.0;
            let p = evaluate_rational(&k, &c, u, T).unwrap();
            // Every point is at exactly unit distance from the origin, which
            // no non-rational B-spline can achieve.
            assert_relative_eq!(p.to_vector().magnitude(), 1.0, epsilon = 1e-14);
            assert_relative_eq!(p.z, 0.0, epsilon = 1e-15);
        }
        assert!(
            evaluate_rational(&k, &c, 0.0, T)
                .unwrap()
                .is_equal(Point::new(1.0, 0.0, 0.0), T)
        );
        assert!(
            evaluate_rational(&k, &c, 1.0, T)
                .unwrap()
                .is_equal(Point::new(0.0, 1.0, 0.0), T)
        );
    }

    #[test]
    fn rational_derivatives_agree_with_finite_differences() {
        let (k, c) = quarter_circle();
        let h = 1e-6;
        for i in 1..20 {
            let u = f64::from(i) / 20.0;
            let d = rational_derivatives(&k, &c, u, 2, T).unwrap();
            assert!(d[0].is_equal(evaluate_rational(&k, &c, u, T).unwrap(), T));

            let ahead = evaluate_rational(&k, &c, u + h, T).unwrap();
            let behind = evaluate_rational(&k, &c, u - h, T).unwrap();
            let numeric = (ahead - behind) * (1.0 / (2.0 * h));
            assert!(
                (d[1].to_vector() - numeric).magnitude() < 1e-5,
                "at u = {u}: {:?} vs {numeric:?}",
                d[1]
            );
        }
    }

    #[test]
    fn the_tangent_of_a_circular_arc_is_perpendicular_to_its_radius() {
        let (k, c) = quarter_circle();
        for i in 0..=20 {
            let u = f64::from(i) / 20.0;
            let d = rational_derivatives(&k, &c, u, 1, T).unwrap();
            let radius = d[0].to_vector();
            let tangent = d[1].to_vector();
            assert!(
                radius.dot(tangent).abs() < 1e-12,
                "not perpendicular at {u}: {}",
                radius.dot(tangent)
            );
        }
    }

    #[test]
    fn knot_insertion_preserves_a_rational_curve_too() {
        let (k, c) = quarter_circle();
        let (k2, c2) = insert_knot(&k, &c, 0.5, 1, T).unwrap();
        for i in 0..=50 {
            let u = f64::from(i) / 50.0;
            let a = evaluate_rational(&k, &c, u, T).unwrap();
            let b = evaluate_rational(&k2, &c2, u, T).unwrap();
            assert!(a.is_equal(b, T), "at {u}");
            assert_relative_eq!(b.to_vector().magnitude(), 1.0, epsilon = 1e-14);
        }
    }

    #[test]
    fn degenerate_weights_are_refused() {
        assert!(Weighted::new(Point::ORIGIN, 0.0, T).is_err());
        assert!(Weighted::new(Point::ORIGIN, -1.0, T).is_err());
        assert!(Weighted::new(Point::ORIGIN, f64::NAN, T).is_err());
        assert!(Weighted::new(Point::ORIGIN, f64::INFINITY, T).is_err());
        assert!(Weighted::new(Point::ORIGIN, 2.0, T).is_ok());
    }

    #[test]
    fn weighted_round_trips_through_its_homogeneous_form() {
        let p = Point::new(3.0, -1.0, 2.0);
        let w = Weighted::new(p, 2.5, T).unwrap();
        assert!(w.point().is_equal(p, T));
        assert!(w.scaled.is_equal(Point::new(7.5, -2.5, 5.0), T));
    }

    #[test]
    fn binomial_coefficients() {
        assert_eq!(binomial_coefficient(0, 0), 1);
        assert_eq!(binomial_coefficient(5, 0), 1);
        assert_eq!(binomial_coefficient(5, 5), 1);
        assert_eq!(binomial_coefficient(5, 2), 10);
        assert_eq!(binomial_coefficient(10, 5), 252);
        assert_eq!(binomial_coefficient(3, 4), 0);
    }

    #[test]
    fn scalar_and_planar_control_points_work_too() {
        // The Blend abstraction has to serve every control point type, not just
        // 3D positions.
        let k = KnotVector::clamped_uniform(2, 4).unwrap();
        let scalars = vec![0.0_f64, 1.0, 3.0, 2.0];
        assert_relative_eq!(evaluate(&k, &scalars, 0.0, T).unwrap(), 0.0);
        assert_relative_eq!(evaluate(&k, &scalars, 1.0, T).unwrap(), 2.0);

        let planar = vec![
            Point2::new(0.0, 0.0),
            Point2::new(1.0, 2.0),
            Point2::new(3.0, 1.0),
            Point2::new(4.0, 0.0),
        ];
        assert!(
            evaluate(&k, &planar, 0.0, T)
                .unwrap()
                .is_equal(planar[0], T)
        );
        assert!(
            evaluate(&k, &planar, 1.0, T)
                .unwrap()
                .is_equal(planar[3], T)
        );
    }
}

/// A rectangular grid of control points for a tensor-product surface.
///
/// Stored row-major: `points[i * v_count + j]` is the point at `u` index `i` and
/// `v` index `j`. Carrying the shape with the data means the surface functions
/// cannot be handed a grid with the wrong stride, which is the mistake that
/// otherwise produces a plausible but transposed surface.
#[derive(Debug, Clone, PartialEq)]
pub struct ControlGrid<P> {
    points: Vec<P>,
    u_count: usize,
    v_count: usize,
}

impl<P: Blend> ControlGrid<P> {
    /// A grid from row-major points.
    ///
    /// # Errors
    ///
    /// [`OgeomError::Dimension`](ogeom_core::OgeomError::Dimension) if the point count
    /// is not `u_count * v_count`, or either count is zero.
    pub fn new(points: Vec<P>, u_count: usize, v_count: usize) -> OgeomResult<Self> {
        if u_count == 0 || v_count == 0 {
            ogeom_bail!(Dimension, "control grid must be at least 1x1");
        }
        if points.len() != u_count * v_count {
            ogeom_bail!(
                Dimension,
                "a {u_count}x{v_count} grid needs {} points, got {}",
                u_count * v_count,
                points.len()
            );
        }
        Ok(Self {
            points,
            u_count,
            v_count,
        })
    }

    /// Number of control points along `u`.
    #[must_use]
    pub const fn u_count(&self) -> usize {
        self.u_count
    }

    /// Number of control points along `v`.
    #[must_use]
    pub const fn v_count(&self) -> usize {
        self.v_count
    }

    /// The point at `(i, j)`, or `None` if either index is out of range.
    #[must_use]
    pub fn get(&self, i: usize, j: usize) -> Option<P> {
        if i >= self.u_count || j >= self.v_count {
            return None;
        }
        self.points.get(i * self.v_count + j).copied()
    }

    // A checked grid and the two spans put the whole window in bounds.
    #[inline]
    fn row_window(&self, i: usize, sv: usize, q: usize) -> &[P] {
        let last = i * self.v_count + sv;
        &self.points[last - q..=last]
    }

    /// All points, row-major.
    #[must_use]
    pub fn points(&self) -> &[P] {
        &self.points
    }

    /// This grid with `u` and `v` exchanged.
    #[must_use]
    pub fn transposed(&self) -> Self {
        let mut points = Vec::with_capacity(self.points.len());
        for j in 0..self.v_count {
            for i in 0..self.u_count {
                points.push(self.points[i * self.v_count + j]);
            }
        }
        Self {
            points,
            u_count: self.v_count,
            v_count: self.u_count,
        }
    }

    /// Apply `f` to every point.
    #[must_use]
    pub fn map<Q: Blend>(&self, f: impl Fn(P) -> Q) -> ControlGrid<Q> {
        ControlGrid {
            points: self.points.iter().map(|p| f(*p)).collect(),
            u_count: self.u_count,
            v_count: self.v_count,
        }
    }
}

/// Check that a grid's shape matches its two knot vectors.
fn check_grid_shape<P>(ku: &KnotVector, kv: &KnotVector, grid: &ControlGrid<P>) -> OgeomResult<()> {
    if grid.u_count != ku.control_point_count() || grid.v_count != kv.control_point_count() {
        ogeom_bail!(
            Dimension,
            "knot vectors describe a {}x{} grid, got {}x{}",
            ku.control_point_count(),
            kv.control_point_count(),
            grid.u_count,
            grid.v_count
        );
    }
    Ok(())
}

/// Evaluate a tensor-product B-spline surface at `(u, v)`.
///
/// Sums the `(p+1) x (q+1)` non-zero basis products over the control window.
/// Only that window contributes (the basis has local support), so cost depends
/// on the degrees, not on the size of the surface.
///
/// # Errors
///
/// [`OgeomError::Dimension`](ogeom_core::OgeomError::Dimension) on a shape mismatch, and
/// [`OgeomError::Domain`](ogeom_core::OgeomError::Domain) if a parameter is outside its
/// knot vector's domain.
pub fn evaluate_surface<P: Blend>(
    ku: &KnotVector,
    kv: &KnotVector,
    grid: &ControlGrid<P>,
    u: f64,
    v: f64,
    tol: Tolerances,
) -> OgeomResult<P> {
    check_grid_shape(ku, kv, grid)?;
    let (p, q) = (ku.degree(), kv.degree());
    let (su, sv) = (ku.span(u, tol)?, kv.span(v, tol)?);
    let (nu, nv) = (ku.basis(su, u), kv.basis(sv, v));

    let mut total = P::zero();
    for (i, &weight_u) in nu.iter().enumerate() {
        // Accumulate along v first, then weight the row: one multiply per row
        // instead of one per point.
        let mut row = P::zero();
        let points = grid.row_window(su - p + i, sv, q);
        for (&point, &weight_v) in points.iter().zip(&nv) {
            row = row.add(point.scale(weight_v));
        }
        total = total.add(row.scale(weight_u));
    }
    Ok(total)
}

/// Evaluate a surface and its partial derivatives up to total order `order`.
///
/// `result[k][l]` is the derivative taken `k` times in `u` and `l` times in `v`,
/// so `result[0][0]` is the point itself, for `k + l <= order`; entries of
/// higher total order are left zero rather than computed.
///
/// Where the span's first control stands farther from the origin than
/// 2^16 times its distance from any of the span's controls
/// ([`Blend::beside`]; for weighted controls, their points'), the
/// derivatives are summed over the controls taken relative to it
/// ([`Blend::relative_to`]): the surface moved
/// by that point, whose derivatives are the same, but which summed over
/// the controls themselves would be the small difference of large terms,
/// and beside a pole, where the derivative shrinks to nothing, rounding
/// alone. For weighted controls the move is of their points, so the
/// weights' own derivatives carry no multiple of the point either. The
/// point is summed over the controls as [`evaluate_surface`] sums it.
/// Nearer, the sums are the plain ones, bit for bit.
///
/// # Errors
///
/// As [`evaluate_surface`].
pub fn surface_derivatives<P: Blend>(
    ku: &KnotVector,
    kv: &KnotVector,
    grid: &ControlGrid<P>,
    u: f64,
    v: f64,
    order: usize,
    tol: Tolerances,
) -> OgeomResult<DerivativeGrid<P>> {
    check_grid_shape(ku, kv, grid)?;
    let (p, q) = (ku.degree(), kv.degree());
    let (su, sv) = (ku.span(u, tol)?, kv.span(v, tol)?);
    let du = ku.basis_derivatives(su, u, order);
    let dv = kv.basis_derivatives(sv, v, order);
    let window = |i: usize| grid.row_window(su - p + i, sv, q);
    let mut out = zero_table(order);
    if stands_far(window, p) {
        out[0][0] = far_table(&mut out, &du, &dv, window, order);
    } else {
        plain_table(&mut out, &du, &dv, window, order);
    }
    Ok(out)
}

/// [`surface_derivatives`] up to total order `R - 1`, bit for bit, in a
/// table of fixed size: what the innermost loops, which ask for order one
/// or two at each point, move about at the least cost.
///
/// # Errors
///
/// As [`surface_derivatives`].
pub fn surface_jet<P: Blend, const R: usize>(
    ku: &KnotVector,
    kv: &KnotVector,
    grid: &ControlGrid<P>,
    u: f64,
    v: f64,
    tol: Tolerances,
) -> OgeomResult<[[P; R]; R]> {
    const { assert!(R > 0, "a jet holds the point at least") };
    let mut out = [[P::zero(); R]; R];
    if let Some((point, _)) = sum_jet(&mut out, ku, kv, grid, u, v, tol)? {
        out[0][0] = point;
    }
    Ok(out)
}

/// [`rational_surface_derivatives`] up to total order `R - 1`, bit for
/// bit, in a table of fixed size, as [`surface_jet`] is.
///
/// # Errors
///
/// As [`rational_surface_derivatives`].
pub fn rational_surface_jet<P: Blend, const R: usize>(
    ku: &KnotVector,
    kv: &KnotVector,
    grid: &ControlGrid<Weighted<P>>,
    u: f64,
    v: f64,
    tol: Tolerances,
) -> OgeomResult<[[P; R]; R]> {
    const { assert!(R > 0, "a jet holds the point at least") };
    let mut h = [[Weighted::zero(); R]; R];
    let far = sum_jet(&mut h, ku, kv, grid, u, v, tol)?;
    let mut out = [[P::zero(); R]; R];
    quotient(&mut out, &h, far.map(|(point, _)| point), R - 1, tol)?;
    Ok(out)
}

/// [`sum_table`] into a table of fixed size.
#[inline(always)]
fn sum_jet<P: Blend, const R: usize>(
    out: &mut [[P; R]; R],
    ku: &KnotVector,
    kv: &KnotVector,
    grid: &ControlGrid<P>,
    u: f64,
    v: f64,
    tol: Tolerances,
) -> OgeomResult<Option<(P, P)>> {
    let (p, q) = (ku.degree(), kv.degree());
    if p >= SMALL_ORDER || q >= SMALL_ORDER {
        return sum_table(out, ku, kv, grid, u, v, R - 1, tol);
    }
    check_grid_shape(ku, kv, grid)?;
    let (su, sv) = (ku.span(u, tol)?, kv.span(v, tol)?);
    let (du, dv) = (ku.basis_jet::<R>(su, u), kv.basis_jet::<R>(sv, v));
    let du = du.each_ref().map(|row| &row[..=p]);
    let dv = dv.each_ref().map(|row| &row[..=q]);
    let window = |i: usize| grid.row_window(su - p + i, sv, q);
    if stands_far(window, p) {
        let point = far_table(out, &du, &dv, window, R - 1);
        return Ok(Some((point, window(0)[0])));
    }
    plain_table(out, &du, &dv, window, R - 1);
    Ok(None)
}

/// A table of zeros for derivatives up to total order `order`.
#[inline(always)]
fn zero_table<P: Blend>(order: usize) -> DerivativeGrid<P> {
    core::iter::repeat_with(|| core::iter::repeat_with(P::zero).take(order + 1).collect())
        .take(order + 1)
        .collect()
}

/// Fill `out`, a [`zero_table`] of `order`, with [`surface_derivatives`]'
/// table as summed. Where the span stands far, every entry, the point's
/// too, is that of the controls taken relative to the span's first
/// control, and the point summed over the controls themselves is returned
/// with that control; nearer, the plain table and `None`. The table is
/// filled in place: it is held inline, and each move of it is a copy.
#[allow(clippy::too_many_arguments)]
fn sum_table<P: Blend>(
    out: &mut [impl AsMut<[P]>],
    ku: &KnotVector,
    kv: &KnotVector,
    grid: &ControlGrid<P>,
    u: f64,
    v: f64,
    order: usize,
    tol: Tolerances,
) -> OgeomResult<Option<(P, P)>> {
    check_grid_shape(ku, kv, grid)?;
    let (p, q) = (ku.degree(), kv.degree());
    let (su, sv) = (ku.span(u, tol)?, kv.span(v, tol)?);
    let du = ku.basis_derivatives(su, u, order);
    let dv = kv.basis_derivatives(sv, v, order);
    let window = |i: usize| grid.row_window(su - p + i, sv, q);
    if stands_far(window, p) {
        let point = far_table(out, &du, &dv, window, order);
        return Ok(Some((point, window(0)[0])));
    }
    plain_table(out, &du, &dv, window, order);
    Ok(None)
}

/// Whether the span's first control stands far from the origin beside
/// each of the span's controls ([`Blend::beside`]), the span's rows given
/// by `window`. Near the origin the second control already says no.
#[inline(always)]
fn stands_far<'a, P: Blend + 'a>(window: impl Fn(usize) -> &'a [P], p: usize) -> bool {
    let row = window(0);
    let first = row[0];
    row[1..].iter().all(|control| control.beside(first, FAR))
        && (1..=p).all(|i| window(i).iter().all(|control| control.beside(first, FAR)))
}

/// The plain sums of the span's rows, given by `window`, into `out`.
#[inline(always)]
fn plain_table<'a, P: Blend + 'a>(
    out: &mut [impl AsMut<[P]>],
    du: &[impl AsRef<[f64]>],
    dv: &[impl AsRef<[f64]>],
    window: impl Fn(usize) -> &'a [P],
    order: usize,
) {
    // All u orders use the same row sums for a given v order. Finish
    // that column before reusing the scratch for the next one.
    let mut across = SmallVec::<[P; 8]>::with_capacity(du[0].as_ref().len());
    for (l, weights_v) in dv.iter().enumerate() {
        across.clear();
        for i in 0..du[0].as_ref().len() {
            let mut inner = P::zero();
            for (&point, &weight_v) in window(i).iter().zip(weights_v.as_ref()) {
                inner = inner.add(point.scale(weight_v));
            }
            across.push(inner);
        }
        for (row, weights_u) in out.iter_mut().zip(du).take(order + 1 - l) {
            let mut total = P::zero();
            for (&value, &weight_u) in across.iter().zip(weights_u.as_ref()) {
                total = total.add(value.scale(weight_u));
            }
            row.as_mut()[l] = total;
        }
    }
}

/// [`sum_table`] far from the origin: `out` filled from the controls
/// taken relative to `first`, and the point summed over the controls
/// themselves returned. Kept apart so the plain sums compile as they
/// would alone.
#[inline(never)]
fn far_table<'a, P: Blend + 'a>(
    out: &mut [impl AsMut<[P]>],
    du: &[impl AsRef<[f64]>],
    dv: &[impl AsRef<[f64]>],
    window: impl Fn(usize) -> &'a [P],
    order: usize,
) -> P {
    let first = window(0)[0];
    let mut across = SmallVec::<[P; 8]>::with_capacity(du[0].as_ref().len());
    let mut point = P::zero();
    for (l, weights_v) in dv.iter().enumerate() {
        across.clear();
        for (i, &weight_u) in du[0].as_ref().iter().enumerate() {
            let mut inner = P::zero();
            let mut whole = P::zero();
            for (&control, &weight_v) in window(i).iter().zip(weights_v.as_ref()) {
                inner = inner.add(control.relative_to(first).scale(weight_v));
                if l == 0 {
                    whole = whole.add(control.scale(weight_v));
                }
            }
            if l == 0 {
                point = point.add(whole.scale(weight_u));
            }
            across.push(inner);
        }
        for (row, weights_u) in out.iter_mut().zip(du).take(order + 1 - l) {
            let mut total = P::zero();
            for (&value, &weight_u) in across.iter().zip(weights_u.as_ref()) {
                total = total.add(value.scale(weight_u));
            }
            row.as_mut()[l] = total;
        }
    }
    point
}

/// Evaluate a rational tensor-product surface: homogeneous evaluation, then
/// divide through.
///
/// # Errors
///
/// As [`evaluate_surface`], plus
/// [`OgeomError::Numeric`](ogeom_core::OgeomError::Numeric) if the accumulated weight
/// vanishes, which positive input weights make impossible.
pub fn evaluate_rational_surface<P: Blend>(
    ku: &KnotVector,
    kv: &KnotVector,
    grid: &ControlGrid<Weighted<P>>,
    u: f64,
    v: f64,
    tol: Tolerances,
) -> OgeomResult<P> {
    let h = evaluate_surface(ku, kv, grid, u, v, tol)?;
    if h.weight.abs() <= tol.confusion() {
        ogeom_bail!(
            Numeric,
            "rational surface evaluation produced a vanishing weight"
        );
    }
    Ok(h.point())
}

/// Evaluate a rational surface and its partial derivatives up to total order
/// `order`.
///
/// The two-parameter quotient rule. Each mixed partial subtracts the weight's
/// influence in `u`, in `v`, and in both together; dropping the last of those
/// three sums is the classic error, and it only shows up on genuinely rational
/// surfaces with mixed derivatives, which is to say, on exactly the spheres and
/// tori where the answer matters.
///
/// # Errors
///
/// As [`evaluate_rational_surface`].
pub fn rational_surface_derivatives<P: Blend>(
    ku: &KnotVector,
    kv: &KnotVector,
    grid: &ControlGrid<Weighted<P>>,
    u: f64,
    v: f64,
    order: usize,
    tol: Tolerances,
) -> OgeomResult<DerivativeGrid<P>> {
    // Far from the origin the quotient rule runs on the controls taken
    // relative to the span's first point, the surface moved by it, so that
    // no term carries the point itself; the point is the one summed whole.
    let mut h = zero_table(order);
    let far = sum_table(&mut h, ku, kv, grid, u, v, order, tol)?;
    let mut out = zero_table(order);
    quotient(&mut out, &h, far.map(|(point, _)| point), order, tol)?;
    Ok(out)
}

/// A surface's derivative table as [`surface_derivatives`] sums it, with
/// what it is summed relative to: the one input the quotient rule of
/// [`SurfaceSums::derivatives`] reads.
#[derive(Clone, Debug)]
pub struct SurfaceSums<P> {
    table: DerivativeGrid<P>,
    origin: Option<P>,
    point: P,
}

impl<P: Blend> SurfaceSums<P> {
    /// The derivatives up to total order `order`, `[k][l]` taken `k` times
    /// in `u` and `l` in `v`, every entry, the point's too, summed over the
    /// span's controls taken relative to [`origin`](Self::origin)
    /// ([`Blend::relative_to`]) where it is given, and over the controls
    /// themselves where not. For weighted controls the weights are summed
    /// as they are in either case.
    #[must_use]
    pub fn table(&self) -> &DerivativeGrid<P> {
        &self.table
    }

    /// The span's first control, where the span stands far from the
    /// origin as [`surface_derivatives`] reads it; `None` nearer.
    #[must_use]
    pub fn origin(&self) -> Option<P> {
        self.origin
    }

    /// The point summed over the controls themselves, as
    /// [`evaluate_surface`] sums it.
    #[must_use]
    pub fn point(&self) -> P {
        self.point
    }
}

impl<P: Blend> SurfaceSums<Weighted<P>> {
    /// The rational surface's derivatives from these sums, bit for bit
    /// those of [`rational_surface_derivatives`]: the quotient rule run on
    /// the table as summed, which far out is the surface moved by the
    /// origin's point and has the same derivatives, and the whole point
    /// put in at the end.
    ///
    /// # Errors
    ///
    /// As [`rational_surface_derivatives`].
    pub fn derivatives(&self, tol: Tolerances) -> OgeomResult<DerivativeGrid<P>> {
        let whole = self.origin.map(|_| self.point);
        let order = self.table.len() - 1;
        let mut out = zero_table(order);
        quotient(&mut out, &self.table, whole, order, tol)?;
        Ok(out)
    }
}

/// A surface's [`SurfaceSums`] at `(u, v)` up to total order `order`.
///
/// # Errors
///
/// As [`evaluate_surface`].
pub fn surface_sums<P: Blend>(
    ku: &KnotVector,
    kv: &KnotVector,
    grid: &ControlGrid<P>,
    u: f64,
    v: f64,
    order: usize,
    tol: Tolerances,
) -> OgeomResult<SurfaceSums<P>> {
    let mut sums = SurfaceSums {
        table: zero_table(order),
        origin: None,
        point: P::zero(),
    };
    match sum_table(&mut sums.table, ku, kv, grid, u, v, order, tol)? {
        Some((point, origin)) => {
            sums.point = point;
            sums.origin = Some(origin);
        }
        None => sums.point = sums.table[0][0],
    }
    Ok(sums)
}

/// The quotient rule of [`rational_surface_derivatives`] into `s`, a table
/// of zeros, from `h`, a homogeneous table up to total order `order` as
/// [`sum_table`] fills it, `whole` the point summed whole where `h` is
/// summed relative to the span's first control.
#[inline(always)]
fn quotient<P: Blend, S: AsRef<[P]> + AsMut<[P]>>(
    s: &mut [S],
    h: &[impl AsRef<[Weighted<P>]>],
    whole: Option<Weighted<P>>,
    order: usize,
    tol: Tolerances,
) -> OgeomResult<()> {
    let w0 = h[0].as_ref()[0].weight;
    if w0.abs() <= tol.confusion() {
        ogeom_bail!(
            Numeric,
            "rational surface evaluation produced a vanishing weight"
        );
    }

    let weight = |i: usize, j: usize| h[i].as_ref()[j].weight;
    for k in 0..=order {
        // Each value reads only lower orders in both directions, so the
        // total order's bound holds the recurrence closed.
        for l in 0..=order - k {
            let mut value = h[k].as_ref()[l].scaled;
            #[allow(clippy::cast_precision_loss)]
            for i in 1..=k {
                let c = binomial_coefficient(k, i) as f64;
                value = value.sub(s[k - i].as_ref()[l].scale(c * weight(i, 0)));
            }
            #[allow(clippy::cast_precision_loss)]
            for j in 1..=l {
                let c = binomial_coefficient(l, j) as f64;
                value = value.sub(s[k].as_ref()[l - j].scale(c * weight(0, j)));
            }
            #[allow(clippy::cast_precision_loss)]
            for i in 1..=k {
                let ci = binomial_coefficient(k, i) as f64;
                for j in 1..=l {
                    let cj = binomial_coefficient(l, j) as f64;
                    value = value.sub(s[k - i].as_ref()[l - j].scale(ci * cj * weight(i, j)));
                }
            }
            s[k].as_mut()[l] = value.scale(1.0 / w0);
        }
    }
    if let Some(point) = whole {
        s[0].as_mut()[0] = point.scaled.scale(1.0 / w0);
    }
    Ok(())
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod surface_tests {
    use super::*;
    use approx::assert_relative_eq;

    const T: Tolerances = Tolerances::millimetres();

    /// A bicubic patch with some genuine curvature.
    fn patch() -> (KnotVector, KnotVector, ControlGrid<Point>) {
        let (nu, nv) = (5, 4);
        let mut points = Vec::with_capacity(nu * nv);
        for i in 0..nu {
            for j in 0..nv {
                #[allow(clippy::cast_precision_loss)]
                let (x, y) = (i as f64, j as f64);
                points.push(Point::new(x, y, (x * 0.7).sin() * (y * 0.5).cos()));
            }
        }
        (
            KnotVector::clamped_uniform(3, nu).unwrap(),
            KnotVector::clamped_uniform(2, nv).unwrap(),
            ControlGrid::new(points, nu, nv).unwrap(),
        )
    }

    /// A surface's derivatives are the same moved however far: here a
    /// bicubic whose last row is a pole, its controls on a grid of 1/1024
    /// so that moving them by 2^20 each way, or moving the pole to the
    /// origin, is exact. Beside the pole the derivative along `u` shrinks
    /// to nothing; summed over the moved controls themselves it would be
    /// rounding of their million-sized coordinates. The derivatives are
    /// measured against the surface moved so that its pole is the origin,
    /// whose pole row then adds nothing to any sum, to the rounding of the
    /// controls' spread. The point is the one
    /// [`evaluate_surface`] gives.
    #[test]
    fn derivatives_beside_a_pole_are_the_same_moved_a_million_away() {
        // A few units in the last place of the controls' spread, some 4;
        // summed plainly, the moved controls' own last place is 2^-32.
        const ROUNDING: f64 = 64.0 * f64::EPSILON;
        let (nu, nv) = (5, 4);
        let shift = Point::new(1_048_576.0, 1_048_576.0, -1_048_576.0);
        let grid = |by: Point| {
            let mut points = Vec::with_capacity(nu * nv);
            for i in 0..nu {
                for j in 0..nv {
                    #[allow(clippy::cast_precision_loss)]
                    let (x, y) = (i as f64, j as f64);
                    let p = if j == nv - 1 {
                        Point::new(2.0, 3.0, 1.5)
                    } else {
                        let k = f64::from(u32::try_from(nv - 1 - j).unwrap());
                        Point::new(
                            2.0 + (x - 2.0) * k * 0.25,
                            3.0 + 0.5 * k,
                            1.5 - (x * 0.75 + y) / 1024.0 * 37.0,
                        )
                    };
                    points.push(Point::new(p.x + by.x, p.y + by.y, p.z + by.z));
                }
            }
            ControlGrid::new(points, nu, nv).unwrap()
        };
        let (ku, kv) = (
            KnotVector::clamped_uniform(3, nu).unwrap(),
            KnotVector::clamped_uniform(3, nv).unwrap(),
        );
        let (near, far) = (grid(Point::new(-2.0, -3.0, -1.5)), grid(shift));
        for v in [1.0 - 1e-4, 1.0 - 1e-6, 1.0 - 1e-8] {
            let a = surface_derivatives(&ku, &kv, &near, 0.37, v, 1, T).unwrap();
            let b = surface_derivatives(&ku, &kv, &far, 0.37, v, 1, T).unwrap();
            for (x, y) in [(a[1][0], b[1][0]), (a[0][1], b[0][1])] {
                let (x, y) = (x.to_vector(), y.to_vector());
                assert!(
                    (x - y).magnitude() <= ROUNDING,
                    "at v = {v}: {x:?} near, {y:?} far"
                );
            }
            assert_eq!(
                b[0][0],
                evaluate_surface(&ku, &kv, &far, 0.37, v, T).unwrap()
            );
        }
    }

    /// A patch a millionth across at the origin keeps the plain sums, as a
    /// polynomial spline surface stores it (weighted controls of weight
    /// one): its derivatives are, bit for bit, those of the same patch a
    /// million times larger scaled back, scaling by a power of two being
    /// exact in every product and sum the plain table takes. Its weights
    /// are not its coordinates, so how small it is does not move it off
    /// them.
    #[test]
    fn a_small_patch_at_the_origin_keeps_the_plain_sums() {
        let (nu, nv) = (5, 4);
        let grid = |scale: f64| {
            let mut points = Vec::with_capacity(nu * nv);
            for i in 0..nu {
                for j in 0..nv {
                    #[allow(clippy::cast_precision_loss)]
                    let (x, y) = (i as f64, j as f64);
                    let p = Point::new(
                        0.3 + x * 0.71,
                        -0.2 + y * 0.93 + (x * 0.4).sin() * 0.1,
                        (x * 0.7).sin() * (y * 0.5).cos(),
                    );
                    let p = Point::new(p.x * scale, p.y * scale, p.z * scale);
                    points.push(Weighted::new(p, 1.0, T).unwrap());
                }
            }
            ControlGrid::new(points, nu, nv).unwrap()
        };
        let (ku, kv) = (
            KnotVector::clamped_uniform(3, nu).unwrap(),
            KnotVector::clamped_uniform(3, nv).unwrap(),
        );
        let small = 1.0 / 1_048_576.0;
        let (a, b) = (grid(small), grid(1.0));
        for (u, v) in [(0.37, 0.61), (0.05, 0.93), (0.81, 0.12)] {
            let x = surface_derivatives(&ku, &kv, &a, u, v, 2, T).unwrap();
            let y = surface_derivatives(&ku, &kv, &b, u, v, 2, T).unwrap();
            for (k, l) in [(1, 0), (0, 1), (2, 0), (1, 1), (0, 2)] {
                let (x, y) = (x[k][l].scaled, y[k][l].scaled.scale(small));
                assert_eq!(x, y, "d{k}{l} at ({u}, {v})");
            }
        }
    }

    /// A rational patch of unequal weights is the same moved a million
    /// away: a biquadratic whose last row is a pole, its points on a grid
    /// of 1/1024 and its weights powers of two and their sums, so every
    /// weighted control is exact near and far. Taken relative to the span's
    /// first control as they are stored, the weights' differences would
    /// carry that many multiples of the million-sized point into every sum;
    /// taken relative to its point they carry none. Its first and second
    /// derivatives are measured against the surface moved so that its pole
    /// is the origin, to the rounding of the controls' spread, and the point
    /// is the one [`evaluate_rational_surface`] gives.
    #[test]
    fn a_rational_patch_beside_a_pole_is_the_same_moved_a_million_away() {
        // A few units in the last place of the derivatives' own size.
        const ROUNDING: f64 = 64.0 * f64::EPSILON;
        let (nu, nv) = (5, 4);
        let weights = [1.0, 0.75, 1.5, 0.5, 1.25];
        let shift = Vector::new(1_048_576.0, 1_048_576.0, -1_048_576.0);
        let grid = |by: Vector| {
            let mut points = Vec::with_capacity(nu * nv);
            for (i, w) in weights.iter().enumerate() {
                for j in 0..nv {
                    #[allow(clippy::cast_precision_loss)]
                    let (x, y) = (i as f64, j as f64);
                    let p = if j == nv - 1 {
                        Point::ORIGIN
                    } else {
                        let k = f64::from(u32::try_from(nv - 1 - j).unwrap());
                        Point::new(
                            (x - 2.0) * k * 0.25,
                            0.5 * k,
                            -(x * 0.75 + y) / 1024.0 * 37.0,
                        )
                    };
                    let w = if j == 1 { w * 2.0 } else { *w };
                    points.push(Weighted::new(p + by, w, T).unwrap());
                }
            }
            ControlGrid::new(points, nu, nv).unwrap()
        };
        let (ku, kv) = (
            KnotVector::clamped_uniform(2, nu).unwrap(),
            KnotVector::clamped_uniform(2, nv).unwrap(),
        );
        let (near, far) = (grid(Vector::ZERO), grid(shift));
        for v in [0.5, 1.0 - 1e-4, 1.0 - 1e-6, 1.0 - 1e-8] {
            let a = rational_surface_derivatives(&ku, &kv, &near, 0.37, v, 2, T).unwrap();
            let b = rational_surface_derivatives(&ku, &kv, &far, 0.37, v, 2, T).unwrap();
            for (k, l) in [(1, 0), (0, 1), (2, 0), (1, 1), (0, 2)] {
                let (x, y) = (a[k][l].to_vector(), b[k][l].to_vector());
                assert!(
                    (x - y).magnitude() <= ROUNDING * x.magnitude().max(1.0),
                    "d{k}{l} at v = {v}: {x:?} near, {y:?} far"
                );
            }
            assert_eq!(
                b[0][0],
                evaluate_rational_surface(&ku, &kv, &far, 0.37, v, T).unwrap()
            );
        }
    }

    /// A table of fixed size holds, bit for bit, what the grid of the same
    /// order does: near the origin, far from it, and on a degree the fixed
    /// basis rows do not reach.
    #[test]
    fn a_jet_of_fixed_size_is_the_derivative_grid_bit_for_bit() {
        fn same<const R: usize>(jet: &[[Point; R]; R], grid: &DerivativeGrid<Point>) {
            for (k, row) in jet.iter().enumerate() {
                for (l, at) in row.iter().enumerate() {
                    let want = grid[k][l];
                    assert_eq!(
                        [at.x, at.y, at.z].map(f64::to_bits),
                        [want.x, want.y, want.z].map(f64::to_bits),
                        "the derivative {k}, {l}"
                    );
                }
            }
        }
        let tol = Tolerances::millimetres();
        for degree in [1_usize, 2, 3, 5, 9] {
            let knots: Vec<f64> = [0.0, 1.0]
                .iter()
                .flat_map(|&x| core::iter::repeat_n(x, degree + 1))
                .collect();
            let knots = KnotVector::new(knots, degree).unwrap();
            for away in [0.0, 1e6] {
                let count = degree + 1;
                #[allow(clippy::cast_precision_loss)]
                let points: Vec<Point> = (0..count * count)
                    .map(|n| {
                        let (i, j) = ((n / count) as f64, (n % count) as f64);
                        Point::new(away + i, j, (1.3 * i).sin() * (0.7 * j).cos())
                    })
                    .collect();
                #[allow(clippy::cast_precision_loss)]
                let weighted: Vec<Weighted<Point>> = points
                    .iter()
                    .enumerate()
                    .map(|(n, &p)| Weighted::new(p, 1.0 + 0.1 * (n % 3) as f64, tol).unwrap())
                    .collect();
                let plain = ControlGrid::new(points, count, count).unwrap();
                let rational = ControlGrid::new(weighted, count, count).unwrap();
                for (u, v) in [(0.0, 0.0), (0.3, 0.8), (1.0, 0.5)] {
                    let k = &knots;
                    same(
                        &surface_jet::<_, 2>(k, k, &plain, u, v, tol).unwrap(),
                        &surface_derivatives(k, k, &plain, u, v, 1, tol).unwrap(),
                    );
                    same(
                        &surface_jet::<_, 3>(k, k, &plain, u, v, tol).unwrap(),
                        &surface_derivatives(k, k, &plain, u, v, 2, tol).unwrap(),
                    );
                    same(
                        &rational_surface_jet::<_, 2>(k, k, &rational, u, v, tol).unwrap(),
                        &rational_surface_derivatives(k, k, &rational, u, v, 1, tol).unwrap(),
                    );
                    same(
                        &rational_surface_jet::<_, 3>(k, k, &rational, u, v, tol).unwrap(),
                        &rational_surface_derivatives(k, k, &rational, u, v, 2, tol).unwrap(),
                    );
                }
            }
        }
    }

    /// A rational patch whose weights are no powers of two, nor its first
    /// one, is the same moved a million away. Its controls as stored far out
    /// are the surface measured, so the near one is made of them, each moved
    /// back in one rounding of its own size.
    #[test]
    fn a_rational_patch_of_any_weights_is_the_same_moved_a_million_away() {
        const ROUNDING: f64 = 256.0 * f64::EPSILON;
        let (nu, nv) = (5, 4);
        let weights = [0.73, 0.3, 1.7, 0.9, 1.1];
        let shift = Vector::new(1.14e6, -0.72e6, 0.58e6);
        let mut far = Vec::with_capacity(nu * nv);
        for (i, w) in weights.iter().enumerate() {
            for j in 0..nv {
                #[allow(clippy::cast_precision_loss)]
                let (x, y) = (i as f64, j as f64);
                let p = Point::new(0.31 * x, 0.37 * y, 0.11 * (x - 2.0) * (y - 1.3));
                let w = if j % 2 == 1 { w * 1.3 } else { *w };
                far.push(Weighted::new(p + shift, w, T).unwrap());
            }
        }
        let near: Vec<Weighted<Point>> = far
            .iter()
            .map(|c| Weighted {
                scaled: Point::new(
                    (-c.weight).mul_add(shift.x, c.scaled.x),
                    (-c.weight).mul_add(shift.y, c.scaled.y),
                    (-c.weight).mul_add(shift.z, c.scaled.z),
                ),
                weight: c.weight,
            })
            .collect();
        let near = ControlGrid::new(near, nu, nv).unwrap();
        let far = ControlGrid::new(far, nu, nv).unwrap();
        let (ku, kv) = (
            KnotVector::clamped_uniform(3, nu).unwrap(),
            KnotVector::clamped_uniform(2, nv).unwrap(),
        );
        for (u, v) in [(0.37, 0.21), (0.5, 0.5), (0.93, 0.77), (0.0, 1.0)] {
            let a = rational_surface_derivatives(&ku, &kv, &near, u, v, 2, T).unwrap();
            let b = rational_surface_derivatives(&ku, &kv, &far, u, v, 2, T).unwrap();
            let size = a[1][0].to_vector().magnitude() + a[0][1].to_vector().magnitude();
            for (k, l) in [(1, 0), (0, 1), (2, 0), (1, 1), (0, 2)] {
                let (x, y) = (a[k][l].to_vector(), b[k][l].to_vector());
                assert!(
                    (x - y).magnitude() <= ROUNDING * x.magnitude().max(size),
                    "d{k}{l} at ({u}, {v}): {x:?} near, {y:?} far"
                );
            }
        }
    }

    #[test]
    fn grid_shape_is_checked_on_construction() {
        assert!(ControlGrid::new(vec![Point::ORIGIN; 6], 2, 3).is_ok());
        assert!(ControlGrid::new(vec![Point::ORIGIN; 6], 3, 3).is_err());
        assert!(ControlGrid::new(Vec::<Point>::new(), 0, 3).is_err());
    }

    #[test]
    fn grid_indexing_is_row_major_and_bounds_checked() {
        let g = ControlGrid::new(
            vec![
                Point::new(0.0, 0.0, 0.0),
                Point::new(0.0, 1.0, 0.0),
                Point::new(0.0, 2.0, 0.0),
                Point::new(1.0, 0.0, 0.0),
                Point::new(1.0, 1.0, 0.0),
                Point::new(1.0, 2.0, 0.0),
            ],
            2,
            3,
        )
        .unwrap();
        assert_eq!(g.get(1, 2), Some(Point::new(1.0, 2.0, 0.0)));
        assert_eq!(g.get(0, 1), Some(Point::new(0.0, 1.0, 0.0)));
        assert_eq!(g.get(2, 0), None);
        assert_eq!(g.get(0, 3), None);
    }

    #[test]
    fn transposing_twice_is_the_identity() {
        let (_, _, g) = patch();
        let t = g.transposed();
        assert_eq!(t.u_count(), g.v_count());
        assert_eq!(t.v_count(), g.u_count());
        for i in 0..g.u_count() {
            for j in 0..g.v_count() {
                assert_eq!(t.get(j, i), g.get(i, j));
            }
        }
        assert_eq!(t.transposed(), g);
    }

    #[test]
    fn a_clamped_patch_interpolates_its_corner_control_points() {
        let (ku, kv, g) = patch();
        let ((u0, u1), (v0, v1)) = (ku.domain(), kv.domain());
        let corners = [
            (u0, v0, g.get(0, 0).unwrap()),
            (u0, v1, g.get(0, g.v_count() - 1).unwrap()),
            (u1, v0, g.get(g.u_count() - 1, 0).unwrap()),
            (u1, v1, g.get(g.u_count() - 1, g.v_count() - 1).unwrap()),
        ];
        for (u, v, expected) in corners {
            assert!(
                evaluate_surface(&ku, &kv, &g, u, v, T)
                    .unwrap()
                    .is_equal(expected, T),
                "corner ({u}, {v})"
            );
        }
    }

    #[test]
    fn surface_shape_mismatches_are_refused() {
        let (ku, kv, g) = patch();
        let wrong = ControlGrid::new(g.points().to_vec(), 4, 5).unwrap();
        assert!(evaluate_surface(&ku, &kv, &wrong, 0.5, 0.5, T).is_err());
        assert!(evaluate_surface(&ku, &kv, &g, 1.5, 0.5, T).is_err());
        assert!(evaluate_surface(&ku, &kv, &g, 0.5, -0.5, T).is_err());
    }

    #[test]
    fn surface_partials_agree_with_finite_differences() {
        let (ku, kv, g) = patch();
        let h = 1e-6;
        for iu in 1..6 {
            for iv in 1..6 {
                let (u, v) = (f64::from(iu) / 6.0, f64::from(iv) / 6.0);
                let d = surface_derivatives(&ku, &kv, &g, u, v, 2, T).unwrap();
                assert!(d[0][0].is_equal(evaluate_surface(&ku, &kv, &g, u, v, T).unwrap(), T));

                let du = (evaluate_surface(&ku, &kv, &g, u + h, v, T).unwrap()
                    - evaluate_surface(&ku, &kv, &g, u - h, v, T).unwrap())
                    * (1.0 / (2.0 * h));
                let dv = (evaluate_surface(&ku, &kv, &g, u, v + h, T).unwrap()
                    - evaluate_surface(&ku, &kv, &g, u, v - h, T).unwrap())
                    * (1.0 / (2.0 * h));
                assert!((d[1][0].to_vector() - du).magnitude() < 1e-5 * du.magnitude().max(1.0));
                assert!((d[0][1].to_vector() - dv).magnitude() < 1e-5 * dv.magnitude().max(1.0));

                // The mixed partial, which the naive quotient rule drops.
                let mixed = (evaluate_surface(&ku, &kv, &g, u + h, v + h, T).unwrap()
                    - evaluate_surface(&ku, &kv, &g, u + h, v - h, T).unwrap()
                    - (evaluate_surface(&ku, &kv, &g, u - h, v + h, T).unwrap()
                        - evaluate_surface(&ku, &kv, &g, u - h, v - h, T).unwrap()))
                    * (1.0 / (4.0 * h * h));
                assert!(
                    (d[1][1].to_vector() - mixed).magnitude() < 1e-3 * mixed.magnitude().max(1.0),
                    "mixed partial wrong at ({u}, {v})"
                );
            }
        }
    }

    /// A hemisphere, exactly, as a rational biquadratic. Only a rational
    /// surface can be one.
    fn rational_hemisphere() -> (KnotVector, KnotVector, ControlGrid<Weighted<Point>>) {
        let w = core::f64::consts::FRAC_1_SQRT_2;
        // A quarter arc in u, swept through a quarter turn in v.
        let rows: [[(Point, f64); 3]; 3] = [
            [
                (Point::new(1.0, 0.0, 0.0), 1.0),
                (Point::new(1.0, 1.0, 0.0), w),
                (Point::new(0.0, 1.0, 0.0), 1.0),
            ],
            [
                (Point::new(1.0, 0.0, 1.0), w),
                (Point::new(1.0, 1.0, 1.0), w * w),
                (Point::new(0.0, 1.0, 1.0), w),
            ],
            [
                (Point::new(0.0, 0.0, 1.0), 1.0),
                (Point::new(0.0, 0.0, 1.0), w),
                (Point::new(0.0, 0.0, 1.0), 1.0),
            ],
        ];
        let points: Vec<_> = rows
            .iter()
            .flatten()
            .map(|(p, w)| Weighted::new(*p, *w, T).unwrap())
            .collect();
        (
            KnotVector::clamped_uniform(2, 3).unwrap(),
            KnotVector::clamped_uniform(2, 3).unwrap(),
            ControlGrid::new(points, 3, 3).unwrap(),
        )
    }

    #[test]
    fn a_rational_biquadratic_traces_an_exact_sphere() {
        let (ku, kv, g) = rational_hemisphere();
        for iu in 0..=10 {
            for iv in 0..=10 {
                let (u, v) = (f64::from(iu) / 10.0, f64::from(iv) / 10.0);
                let p = evaluate_rational_surface(&ku, &kv, &g, u, v, T).unwrap();
                assert_relative_eq!(
                    p.to_vector().magnitude(),
                    1.0,
                    epsilon = 1e-13,
                    max_relative = 1e-13
                );
            }
        }
    }

    #[test]
    fn rational_surface_partials_agree_with_finite_differences() {
        let (ku, kv, g) = rational_hemisphere();
        let h = 1e-6;
        let at = |u: f64, v: f64| evaluate_rational_surface(&ku, &kv, &g, u, v, T).unwrap();
        for iu in 1..6 {
            for iv in 1..6 {
                let (u, v) = (f64::from(iu) / 6.0, f64::from(iv) / 6.0);
                let d = rational_surface_derivatives(&ku, &kv, &g, u, v, 2, T).unwrap();
                assert!(d[0][0].is_equal(at(u, v), T));

                let du = (at(u + h, v) - at(u - h, v)) * (1.0 / (2.0 * h));
                let dv = (at(u, v + h) - at(u, v - h)) * (1.0 / (2.0 * h));
                assert!(
                    (d[1][0].to_vector() - du).magnitude() < 1e-5 * du.magnitude().max(1.0),
                    "du wrong at ({u}, {v})"
                );
                assert!(
                    (d[0][1].to_vector() - dv).magnitude() < 1e-5 * dv.magnitude().max(1.0),
                    "dv wrong at ({u}, {v})"
                );

                // The mixed partial is where the cross term in the two-parameter
                // quotient rule matters; without it this is visibly wrong.
                let mixed =
                    (at(u + h, v + h) - at(u + h, v - h) - (at(u - h, v + h) - at(u - h, v - h)))
                        * (1.0 / (4.0 * h * h));
                assert!(
                    (d[1][1].to_vector() - mixed).magnitude() < 1e-2 * mixed.magnitude().max(1.0),
                    "mixed partial wrong at ({u}, {v}): {:?} vs {mixed:?}",
                    d[1][1]
                );
            }
        }
    }

    #[test]
    fn a_spheres_normal_is_radial() {
        // Independent of the derivative formulas: on a unit sphere centred at
        // the origin, du x dv must be parallel to the position vector.
        let (ku, kv, g) = rational_hemisphere();
        for iu in 1..8 {
            for iv in 1..8 {
                let (u, v) = (f64::from(iu) / 8.0, f64::from(iv) / 8.0);
                let d = rational_surface_derivatives(&ku, &kv, &g, u, v, 1, T).unwrap();
                let radius = d[0][0].to_vector();
                let normal = d[1][0].to_vector().cross(d[0][1].to_vector());
                assert!(
                    normal.magnitude() > 1e-6,
                    "degenerate tangents at ({u}, {v})"
                );
                let sine =
                    radius.cross(normal).magnitude() / (radius.magnitude() * normal.magnitude());
                assert!(sine < 1e-9, "normal not radial at ({u}, {v}): sine {sine}");
            }
        }
    }

    #[test]
    fn uniform_weights_reduce_to_the_polynomial_surface() {
        let (ku, kv, g) = patch();
        let weighted = g.map(|p| Weighted {
            scaled: p.scale(2.0),
            weight: 2.0,
        });
        for iu in 0..=6 {
            for iv in 0..=6 {
                let (u, v) = (f64::from(iu) / 6.0, f64::from(iv) / 6.0);
                let plain = evaluate_surface(&ku, &kv, &g, u, v, T).unwrap();
                let rational = evaluate_rational_surface(&ku, &kv, &weighted, u, v, T).unwrap();
                assert!(plain.is_equal(rational, T));
            }
        }
    }
}

#[cfg(test)]
mod sliding_tests {
    //! The sliding window against the whole-spline loops it replaced: the
    //! same numbers, bit for bit.
    #![allow(
        clippy::unwrap_used,
        clippy::cast_precision_loss,
        clippy::cast_possible_truncation
    )]

    use super::*;

    const T: Tolerances = Tolerances::millimetres();

    /// A small deterministic generator: the cases are reproducible.
    struct Draw(u64);

    impl Draw {
        fn next(&mut self) -> u64 {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            self.0
        }
        fn below(&mut self, n: usize) -> usize {
            (self.next() % n as u64) as usize
        }
        fn unit(&mut self) -> f64 {
            (self.next() >> 11) as f64 / (1u64 << 53) as f64
        }
    }

    /// Knots of degree `p` over `[0, 1]`: clamped or not, with interior
    /// runs of up to `p` copies, some of them from `shared`.
    fn knots(draw: &mut Draw, p: usize, clamped: bool, shared: &[f64]) -> KnotVector {
        let mut inside: Vec<f64> = (0..draw.below(40)).map(|_| draw.unit()).collect();
        inside.extend(shared.iter().filter(|_| draw.below(2) == 0));
        inside.retain(|v| *v > 0.0 && *v < 1.0);
        inside.sort_by(f64::total_cmp);
        inside.dedup();
        let mut all = Vec::new();
        for i in 0..=p {
            all.push(if clamped {
                0.0
            } else {
                -1.0 + i as f64 / (p + 1) as f64
            });
        }
        for v in inside {
            all.extend(core::iter::repeat_n(v, 1 + draw.below(p)));
        }
        for i in 0..=p {
            all.push(if clamped {
                1.0
            } else {
                1.0 + (i + 1) as f64 / (p + 1) as f64
            });
        }
        KnotVector::new(all, p).unwrap()
    }

    fn points(draw: &mut Draw, knots: &KnotVector) -> Vec<Point> {
        (0..knots.control_point_count())
            .map(|_| Point::new(draw.unit() * 9.0, draw.unit() - 0.5, draw.unit() * 1e3))
            .collect()
    }

    fn bezier_whole<P: Blend>(knots: &KnotVector, control: &[P]) -> Vec<BezierSegment<P>> {
        let p = knots.degree();
        let end = knots.domain().1;
        let clamp_start = |knots: &KnotVector, control: &[P]| -> Spline<P> {
            let (start, _) = knots.domain();
            let needed = p.saturating_sub(knots.multiplicity_of(start));
            insert_knot(knots, control, start, needed, T).unwrap()
        };
        let (mut current_knots, mut current_points) = clamp_start(knots, control);
        if current_knots.multiplicity_of(end) < p {
            let (k, c) = reverse(&current_knots, &current_points);
            let (k, c) = clamp_start(&k, &c);
            (current_knots, current_points) = reverse(&k, &c);
        }
        let (start, end) = current_knots.domain();
        for (value, multiplicity) in current_knots.clone().distinct() {
            if value <= start || value >= end {
                continue;
            }
            let needed = p.saturating_sub(multiplicity);
            if needed > 0 {
                (current_knots, current_points) =
                    insert_knot(&current_knots, &current_points, value, needed, T).unwrap();
            }
        }
        let breaks: Vec<f64> = current_knots
            .distinct()
            .into_iter()
            .map(|(v, _)| v)
            .filter(|v| *v >= start && *v <= end)
            .collect();
        breaks
            .windows(2)
            .map(|w| {
                let span = current_knots.span(f64::midpoint(w[0], w[1]), T).unwrap();
                ((w[0], w[1]), current_points[span - p..=span].to_vec())
            })
            .collect()
    }

    fn elevate_whole<P: Blend>(knots: &KnotVector, control: &[P]) -> (Vec<f64>, Vec<P>) {
        let p = knots.degree();
        let segments = bezier_whole(knots, control);
        let (mut new_knots, mut points) = (Vec::new(), Vec::new());
        for (index, ((a, b), segment)) in segments.iter().enumerate() {
            let mut elevated = vec![segment[0]];
            for i in 1..=p {
                let t = i as f64 / (p + 1) as f64;
                elevated.push(segment[i - 1].lerp(segment[i], 1.0 - t));
            }
            elevated.push(segment[p]);
            if index == 0 {
                points.extend_from_slice(&elevated);
                new_knots.extend(core::iter::repeat_n(*a, p + 2));
            } else {
                points.extend_from_slice(&elevated[1..]);
                new_knots.extend(core::iter::repeat_n(*a, p + 1));
            }
            if index == segments.len() - 1 {
                new_knots.extend(core::iter::repeat_n(*b, p + 2));
            }
        }
        for (value, multiplicity) in knots.distinct() {
            let (start, end) = knots.domain();
            if value <= start || value >= end {
                continue;
            }
            for _ in multiplicity..p {
                (new_knots, points) = remove_knot_once(&new_knots, &points, p + 1, value);
            }
        }
        (new_knots, points)
    }

    fn product_whole<P: Blend>(a: &Spline<f64>, b: &Spline<P>) -> (Vec<f64>, Vec<P>) {
        let (start, end) = a.0.domain();
        let inside = |knots: &KnotVector| -> Vec<(f64, usize)> {
            knots
                .distinct()
                .into_iter()
                .filter(|(v, _)| *v > start && *v < end)
                .collect()
        };
        let (da, db) = (a.0.degree(), b.0.degree());
        let degree = da + db;
        let mut breaks: Vec<(f64, usize)> = Vec::new();
        for (value, mult) in inside(&a.0) {
            breaks.push((value, da - mult.min(da)));
        }
        for (value, mult) in inside(&b.0) {
            let smooth = db - mult.min(db);
            match breaks.iter_mut().find(|(v, _)| *v == value) {
                Some(entry) => entry.1 = entry.1.min(smooth),
                None => breaks.push((value, smooth)),
            }
        }
        breaks.sort_by(|x, y| x.0.total_cmp(&y.0));
        let cut = |spline: &Spline<f64>| -> Vec<BezierSegment<f64>> {
            let (mut knots, mut control) = spline.clone();
            for (value, _) in &breaks {
                if !knots.knots().contains(value) {
                    (knots, control) = insert_knot(&knots, &control, *value, 1, T).unwrap();
                }
            }
            bezier_whole(&knots, &control)
        };
        let cut_p = |spline: &Spline<P>| -> Vec<BezierSegment<P>> {
            let (mut knots, mut control) = spline.clone();
            for (value, _) in &breaks {
                if !knots.knots().contains(value) {
                    (knots, control) = insert_knot(&knots, &control, *value, 1, T).unwrap();
                }
            }
            bezier_whole(&knots, &control)
        };
        let (pieces_a, pieces_b) = (cut(a), cut_p(b));
        let mut knots: Vec<f64> = vec![start; degree + 1];
        let mut points: Vec<P> = Vec::new();
        for (index, ((range, pa), (_, pb))) in pieces_a.iter().zip(&pieces_b).enumerate() {
            let piece = bezier_product(pa, pb);
            if index == 0 {
                points.extend_from_slice(&piece);
            } else {
                if let Some(last) = points.last_mut() {
                    *last = last.lerp(piece[0], 0.5);
                }
                points.extend_from_slice(&piece[1..]);
            }
            if index + 1 < pieces_a.len() {
                knots.extend(core::iter::repeat_n(range.1, degree));
            }
        }
        knots.extend(core::iter::repeat_n(end, degree + 1));
        for (value, smooth) in breaks {
            for _ in 0..smooth.min(degree - 1) {
                (knots, points) = remove_knot_once(&knots, &points, degree, value);
            }
        }
        (knots, points)
    }

    fn bits(points: &[Point]) -> Vec<[u64; 3]> {
        points
            .iter()
            .map(|p| [p.x.to_bits(), p.y.to_bits(), p.z.to_bits()])
            .collect()
    }

    fn knot_bits(knots: &[f64]) -> Vec<u64> {
        knots.iter().map(|k| k.to_bits()).collect()
    }

    #[test]
    fn bezier_pieces_and_raised_degrees_match_the_whole_spline_loops_bit_for_bit() {
        let mut draw = Draw(0x9e37_79b9_7f4a_7c15);
        for case in 0..600 {
            let p = 1 + case % 5;
            let k = knots(&mut draw, p, case % 3 != 0, &[]);
            let c = points(&mut draw, &k);
            let ours = to_bezier_segments(&k, &c, T).unwrap();
            let whole = bezier_whole(&k, &c);
            assert_eq!(ours.len(), whole.len(), "case {case}");
            for (a, b) in ours.iter().zip(&whole) {
                assert_eq!(
                    (a.0.0.to_bits(), a.0.1.to_bits()),
                    (b.0.0.to_bits(), b.0.1.to_bits())
                );
                assert_eq!(bits(&a.1), bits(&b.1), "case {case}");
            }
            let (raised_k, raised_c) = elevate_degree(&k, &c, T).unwrap();
            let (whole_k, whole_c) = elevate_whole(&k, &c);
            assert_eq!(
                knot_bits(raised_k.knots()),
                knot_bits(&whole_k),
                "case {case}"
            );
            assert_eq!(bits(&raised_c), bits(&whole_c), "case {case}");
        }
    }

    #[test]
    fn products_match_the_whole_spline_loop_bit_for_bit() {
        let mut draw = Draw(0x2545_f491_4f6c_dd1d);
        for case in 0..600 {
            let (pa, pb) = (1 + case % 4, 1 + (case / 4) % 4);
            let ka = knots(&mut draw, pa, true, &[]);
            let shared: Vec<f64> = ka.knots().to_vec();
            let kb = knots(&mut draw, pb, true, &shared);
            let a: Spline<f64> = (
                ka.clone(),
                (0..ka.control_point_count())
                    .map(|_| draw.unit() * 4.0 - 1.0)
                    .collect(),
            );
            let b: Spline<Point> = (kb.clone(), points(&mut draw, &kb));
            let (ours_k, ours_c) = product(&a, &b, T).unwrap();
            let (whole_k, whole_c) = product_whole(&a, &b);
            assert_eq!(
                knot_bits(ours_k.knots()),
                knot_bits(&whole_k),
                "case {case}"
            );
            assert_eq!(bits(&ours_c), bits(&whole_c), "case {case}");
        }
    }
}
