//! Curves in the plane: pcurves.
//!
//! These carry a curve through a surface's `(u, v)` parameter space. An edge
//! holds one per adjacent face (`docs/DATA_MODEL.md` §6), and boolean face
//! splitting happens entirely in this space: without a pcurve on each face
//! there is nothing to split *with*.
//!
//! A separate type hierarchy from [`crate::curve`] rather than a generic
//! parameter, because a pcurve is used differently from a spatial curve.
//! Distance in parameter space is not distance in space: the same parametric
//! step covers a metre near a cylinder's equator and nothing at all near a
//! sphere's pole, so a function that treats the two alike is wrong, and
//! separate types keep that from compiling.

use ogeom_core::{OgeomResult, Tolerances, ogeom_bail};
use ogeom_math::{
    Axis2, Circle2, Direction2, Ellipse2, Hyperbola2, KnotVector, Point2, Transform2, Vector2,
    Weighted, bspline, elementary,
};

use crate::traits::{Curve2d, CurveKind, Reversible};

const TAU: f64 = core::f64::consts::TAU;

/// A curve in the plane.
#[derive(Debug, Clone, PartialEq)]
pub enum PlanarCurve {
    /// A straight line.
    Line(Line2d),
    /// A circle or arc.
    Circle(Circle2d),
    /// An ellipse or arc.
    Ellipse(Ellipse2d),
    /// One branch of a hyperbola.
    Hyperbola(Hyperbola2d),
    /// A polynomial or rational B-spline.
    BSpline(BSpline2d),
    /// Another planar curve restricted to a sub-interval.
    Trimmed(Box<Trimmed2d>),
    /// A curve at a constant signed distance along another's left normal.
    Offset(Box<Offset2d>),
    /// An affine-plus-trigonometric curve: `c + d·t + a·cos t + b·sin t`:
    /// the exact chart trace of an oblique analytic section on a periodic
    /// surface.
    Trig(Trig2d),
}

/// A straight line in the plane, parameterized by length.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Line2d {
    axis: Axis2,
    domain: (f64, f64),
}

/// A circle in the plane, parameterized by angle.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Circle2d {
    circle: Circle2,
    reversed: bool,
}

/// An ellipse in the plane, parameterized by eccentric angle.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Ellipse2d {
    ellipse: Ellipse2,
    reversed: bool,
}

/// One branch of a hyperbola in the plane, `c + a cosh t x + b sinh t y`,
/// parameterized by `t` over a finite domain.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Hyperbola2d {
    hyperbola: Hyperbola2,
    domain: (f64, f64),
    reversed: bool,
}

/// A B-spline in the plane, polynomial or rational.
#[derive(Debug, Clone, PartialEq)]
pub struct BSpline2d {
    knots: KnotVector,
    control: Vec<Weighted<Point2>>,
    rational: bool,
}

/// Another planar curve restricted to a sub-interval.
#[derive(Debug, Clone, PartialEq)]
pub struct Trimmed2d {
    basis: PlanarCurve,
    domain: (f64, f64),
    reversed: bool,
}

/// Reverse a parameter within `[a, b]`, preserving the interval.
fn mirror(u: f64, a: f64, b: f64) -> f64 {
    a + b - u
}

/// The affine-plus-trigonometric curve `p(t) = c + d·t + a·cos t + b·sin t`.
///
/// This is the family chart traces of oblique analytic sections live in: an
/// oblique plane's ellipse on a cylinder runs linearly in the chart angle
/// and sinusoidally in height, which no line, conic or spline states
/// exactly. Closed under similarity transforms and reversal, exact
/// derivatives to any order.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Trig2d {
    c: Point2,
    d: Vector2,
    a: Vector2,
    b: Vector2,
    domain: (f64, f64),
    reversed: bool,
}

impl Trig2d {
    /// A trig curve over an increasing domain.
    ///
    /// # Errors
    ///
    /// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if
    /// any coefficient is not finite or the domain is not increasing.
    pub fn new(
        c: Point2,
        d: Vector2,
        a: Vector2,
        b: Vector2,
        domain: (f64, f64),
    ) -> OgeomResult<Self> {
        let finite = c.to_vector().is_finite()
            && d.is_finite()
            && a.is_finite()
            && b.is_finite()
            && domain.0.is_finite()
            && domain.1.is_finite();
        if !finite || domain.0 >= domain.1 {
            ogeom_bail!(
                Construction,
                "a trig curve needs finite coefficients and an increasing domain"
            );
        }
        Ok(Self {
            c,
            d,
            a,
            b,
            domain,
            reversed: false,
        })
    }

    /// The constant term.
    #[must_use]
    pub const fn constant(&self) -> Point2 {
        self.c
    }

    /// The linear coefficient.
    #[must_use]
    pub const fn linear(&self) -> Vector2 {
        self.d
    }

    /// The cosine coefficient.
    #[must_use]
    pub const fn cosine(&self) -> Vector2 {
        self.a
    }

    /// The sine coefficient.
    #[must_use]
    pub const fn sine(&self) -> Vector2 {
        self.b
    }

    /// Whether evaluation runs the domain backwards.
    #[must_use]
    pub const fn is_reversed(&self) -> bool {
        self.reversed
    }

    fn raw(&self, t: f64) -> Point2 {
        let (sin, cos) = t.sin_cos();
        self.c + self.d * t + self.a * cos + self.b * sin
    }
}

impl Curve2d for Trig2d {
    fn domain(&self) -> (f64, f64) {
        self.domain
    }

    fn point_at(&self, u: f64, tol: Tolerances) -> OgeomResult<Point2> {
        let u = clamp_to_domain(u, self.domain, false, tol)?;
        let t = if self.reversed {
            self.domain.0 + self.domain.1 - u
        } else {
            u
        };
        Ok(self.raw(t))
    }

    fn d1_at(&self, u: f64, tol: Tolerances) -> OgeomResult<Vector2> {
        Ok(self.derivatives_at(u, 1, tol)?[1])
    }

    fn derivatives_at(&self, u: f64, n: usize, tol: Tolerances) -> OgeomResult<Vec<Vector2>> {
        let u = clamp_to_domain(u, self.domain, false, tol)?;
        let t = if self.reversed {
            self.domain.0 + self.domain.1 - u
        } else {
            u
        };
        let (sin, cos) = t.sin_cos();
        let sign = if self.reversed { -1.0 } else { 1.0 };
        let mut out = Vec::with_capacity(n + 1);
        out.push(self.raw(t).to_vector());
        for order in 1..=n {
            // The trig part cycles with period four. The linear part
            // survives only to first order. Odd orders pick up the
            // reversal sign.
            let trig = match order % 4 {
                1 => self.a * -sin + self.b * cos,
                2 => self.a * -cos + self.b * -sin,
                3 => self.a * sin + self.b * -cos,
                _ => self.a * cos + self.b * sin,
            };
            let linear = if order == 1 { self.d } else { Vector2::ZERO };
            let odd = if order % 2 == 1 { sign } else { 1.0 };
            out.push((trig + linear) * odd);
        }
        Ok(out)
    }

    fn kind(&self) -> CurveKind {
        CurveKind::Trig
    }

    fn is_closed(&self, tol: Tolerances) -> bool {
        self.raw(self.domain.0).distance(self.raw(self.domain.1)) <= tol.confusion()
    }

    fn is_periodic(&self) -> bool {
        false
    }
}

/// A planar curve displaced a constant signed distance along its basis's
/// left normal (the tangent turned a quarter left), sharing the basis's
/// parameterization.
///
/// Point and derivatives to the second are exact from the basis's first
/// three derivatives; `derivatives_at` beyond order two refuses by name, as
/// it does where the basis carries no third derivative. Where the basis's
/// tangent vanishes the offset direction is undefined and evaluation
/// refuses.
#[derive(Debug, Clone, PartialEq)]
pub struct Offset2d {
    basis: PlanarCurve,
    distance: f64,
}

impl Offset2d {
    /// Offset `basis` by a signed `distance` along its left normal.
    ///
    /// # Errors
    ///
    /// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if the
    /// distance is not finite and non-zero.
    pub fn new(basis: PlanarCurve, distance: f64) -> OgeomResult<Self> {
        if !distance.is_finite() || distance == 0.0 {
            ogeom_bail!(
                Construction,
                "an offset of {distance} is not a displacement"
            );
        }
        Ok(Self { basis, distance })
    }

    /// The curve being offset.
    #[must_use]
    pub const fn basis(&self) -> &PlanarCurve {
        &self.basis
    }

    /// The signed displacement along the left normal.
    #[must_use]
    pub const fn distance(&self) -> f64 {
        self.distance
    }

    /// The unit left normal and its derivative at `t`, from the basis's
    /// first two derivatives.
    fn normal_and_slope(&self, t: f64, tol: Tolerances) -> OgeomResult<(Vector2, Vector2)> {
        let d = self.basis.derivatives_at(t, 2, tol)?;
        let rot = |v: Vector2| Vector2::new(-v.y, v.x);
        let w = rot(d[1]);
        let m = w.magnitude();
        if m <= tol.confusion() {
            ogeom_bail!(
                Construction,
                "the basis has no tangent at {t}; the offset direction is undefined"
            );
        }
        let n = w / m;
        let wp = rot(d[2]);
        let np = (wp - n * n.dot(wp)) / m;
        Ok((n, np))
    }
}

impl Curve2d for Offset2d {
    fn domain(&self) -> (f64, f64) {
        self.basis.domain()
    }

    fn point_at(&self, u: f64, tol: Tolerances) -> OgeomResult<Point2> {
        let base = self.basis.point_at(u, tol)?;
        let (n, _) = self.normal_and_slope(u, tol)?;
        Ok(base + n * self.distance)
    }

    fn d1_at(&self, u: f64, tol: Tolerances) -> OgeomResult<Vector2> {
        let d1 = self.basis.d1_at(u, tol)?;
        let (_, np) = self.normal_and_slope(u, tol)?;
        Ok(d1 + np * self.distance)
    }

    fn derivatives_at(&self, u: f64, n: usize, tol: Tolerances) -> OgeomResult<Vec<Vector2>> {
        if n >= 3 {
            ogeom_bail!(
                Construction,
                "an offset curve's third derivative needs its basis's fourth, which the \
                 vocabulary does not carry"
            );
        }
        if n == 2 {
            // n = w/m with w the tangent turned left, differentiated twice
            // through m n' = w' - m' n, all from one evaluation of the
            // basis's first three derivatives.
            let d = self.basis.derivatives_at(u, 3, tol)?;
            let rot = |v: Vector2| Vector2::new(-v.y, v.x);
            let (w, w1, w2) = (rot(d[1]), rot(d[2]), rot(d[3]));
            let m = w.magnitude();
            if m <= tol.confusion() {
                ogeom_bail!(
                    Construction,
                    "the basis has no tangent at {u}; the offset direction is undefined"
                );
            }
            let unit = w / m;
            let m1 = unit.dot(w1);
            let unit1 = (w1 - unit * m1) / m;
            let m2 = unit1.dot(w1) + unit.dot(w2);
            let unit2 = (w2 - unit * m2 - unit1 * (2.0 * m1)) / m;
            let reach = self.distance;
            let sizes = [d[1], d[2], d[3]].map(Vector2::magnitude);
            let loses = derivative_rounding(&self.basis, u, tol)?;
            crate::rounding::within_budget(
                sizes,
                [0, 1, 2].map(|k| crate::rounding::PARTIAL.mul_add(sizes[k], loses[k + 1])),
                (m, m1, m2),
                (unit1.magnitude(), unit2.magnitude()),
                reach,
                u,
            )?;
            return Ok(vec![
                d[0] + unit * reach,
                d[1] + unit1 * reach,
                d[2] + unit2 * reach,
            ]);
        }
        let mut out = vec![self.point_at(u, tol)?.to_vector()];
        if n >= 1 {
            out.push(self.d1_at(u, tol)?);
        }
        Ok(out)
    }

    fn kind(&self) -> CurveKind {
        CurveKind::Offset
    }

    fn is_closed(&self, tol: Tolerances) -> bool {
        self.basis.is_closed(tol)
    }

    fn is_periodic(&self) -> bool {
        self.basis.is_periodic()
    }
}

impl Line2d {
    /// A segment between two distinct points, parameterized by arc length.
    ///
    /// # Errors
    ///
    /// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if the points
    /// coincide.
    pub fn segment(from: Point2, to: Point2, tol: Tolerances) -> OgeomResult<Self> {
        Ok(Self {
            axis: Axis2::through(from, to, tol)?,
            domain: (0.0, from.distance(to)),
        })
    }

    /// A line over an explicit parameter range.
    ///
    /// # Errors
    ///
    /// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if the range
    /// is empty or non-finite.
    pub fn over(axis: Axis2, start: f64, end: f64) -> OgeomResult<Self> {
        if !start.is_finite() || !end.is_finite() || end <= start {
            ogeom_bail!(Construction, "line range [{start}, {end}] is empty");
        }
        Ok(Self {
            axis,
            domain: (start, end),
        })
    }

    /// The underlying axis.
    #[must_use]
    pub const fn axis(&self) -> Axis2 {
        self.axis
    }
}

impl Circle2d {
    /// A full circle.
    #[must_use]
    pub const fn new(circle: Circle2) -> Self {
        Self {
            circle,
            reversed: false,
        }
    }

    /// The underlying circle.
    #[must_use]
    pub const fn circle(&self) -> Circle2 {
        self.circle
    }

    /// Whether the curve runs backwards along its underlying circle.
    ///
    /// Part of the curve's state and not derivable from its circle, so
    /// anything that has to reproduce this curve exactly (the native format
    /// above all) needs to be able to read it.
    #[must_use]
    pub const fn is_reversed(&self) -> bool {
        self.reversed
    }
}

impl Hyperbola2d {
    /// A hyperbola branch over `[start, end]` in its natural parameter.
    ///
    /// # Errors
    ///
    /// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if the
    /// interval is not finite and increasing.
    pub fn over(hyperbola: Hyperbola2, start: f64, end: f64) -> OgeomResult<Self> {
        if !start.is_finite() || !end.is_finite() || start >= end {
            ogeom_bail!(
                Construction,
                "hyperbola domain [{start}, {end}] must be finite and increasing"
            );
        }
        Ok(Self {
            hyperbola,
            domain: (start, end),
            reversed: false,
        })
    }

    /// The underlying hyperbola.
    #[must_use]
    pub const fn hyperbola(&self) -> Hyperbola2 {
        self.hyperbola
    }

    /// Whether the curve runs its domain backwards.
    #[must_use]
    pub const fn is_reversed(&self) -> bool {
        self.reversed
    }
}

impl Ellipse2d {
    /// A full ellipse.
    #[must_use]
    pub const fn new(ellipse: Ellipse2) -> Self {
        Self {
            ellipse,
            reversed: false,
        }
    }

    /// The underlying ellipse.
    #[must_use]
    pub const fn ellipse(&self) -> Ellipse2 {
        self.ellipse
    }

    /// Whether the curve runs backwards along its underlying ellipse.
    ///
    /// Part of the curve's state and not derivable from its ellipse, so
    /// anything that has to reproduce this curve exactly (the native format
    /// above all) needs to be able to read it.
    #[must_use]
    pub const fn is_reversed(&self) -> bool {
        self.reversed
    }
}

impl BSpline2d {
    /// A polynomial B-spline.
    ///
    /// # Errors
    ///
    /// [`OgeomError::Dimension`](ogeom_core::OgeomError::Dimension) on a shape mismatch.
    pub fn new(knots: KnotVector, control: Vec<Point2>, tol: Tolerances) -> OgeomResult<Self> {
        let weighted = control
            .into_iter()
            .map(|p| Weighted::new(p, 1.0, tol))
            .collect::<OgeomResult<Vec<_>>>()?;
        Self::rational(knots, weighted)
    }

    /// A rational B-spline.
    ///
    /// # Errors
    ///
    /// [`OgeomError::Dimension`](ogeom_core::OgeomError::Dimension) on a shape mismatch.
    pub fn rational(knots: KnotVector, control: Vec<Weighted<Point2>>) -> OgeomResult<Self> {
        if control.len() != knots.control_point_count() {
            ogeom_bail!(
                Dimension,
                "knot vector describes {} control points, got {}",
                knots.control_point_count(),
                control.len()
            );
        }
        let first = control[0].weight;
        let rational = control
            .iter()
            .any(|w| (w.weight - first).abs() > 1e-12 * first.abs());
        Ok(Self {
            knots,
            control,
            rational,
        })
    }

    /// The knot vector.
    #[must_use]
    pub const fn knots(&self) -> &KnotVector {
        &self.knots
    }

    /// The weighted control points.
    #[must_use]
    pub fn control_points(&self) -> &[Weighted<Point2>] {
        &self.control
    }

    /// Whether the weights differ.
    #[must_use]
    pub const fn is_rational(&self) -> bool {
        self.rational
    }

    /// The same closed image with its seam moved to `u`: what was the
    /// stretch from `u` to the end now comes first, and the stretch from
    /// the start to `u` follows it, carried by `lap` so that it continues
    /// from the end. `lap` is how far the end stands from the start: zero
    /// for a loop closed in the plane, a whole period for an image winding
    /// once round a periodic chart. The domain keeps its length and begins
    /// at `u`, so the image at a parameter past the old end is the old
    /// image a domain's length earlier, moved by `lap`.
    ///
    /// # Errors
    ///
    /// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if
    /// the end stands further than the parametric tolerance from the start
    /// carried by `lap`; as [`bspline::split`] if `u` is an end of the
    /// domain.
    pub fn reseamed_at(&self, u: f64, lap: Vector2, tol: Tolerances) -> OgeomResult<Self> {
        let (start, end) = self.domain();
        let (head, tail) = (self.point_at(start, tol)? + lap, self.point_at(end, tol)?);
        if head.distance(tail) > tol.parametric() {
            ogeom_bail!(
                Construction,
                "the image does not close over its lap: its ends are {:.3e} apart",
                head.distance(tail)
            );
        }
        let ((before_knots, before), (after_knots, after)) =
            bspline::split(&self.knots, &self.control, u, tol)?;
        let carried = before
            .iter()
            .map(|w| Weighted::new(w.point() + lap, w.weight, tol))
            .collect::<OgeomResult<Vec<_>>>()?;
        let (knots, control) = bspline::join(&(after_knots, after), &(before_knots, carried))?;
        Self::rational(knots, control)
    }
}

impl Trimmed2d {
    /// Restrict `basis` to `[start, end]`.
    ///
    /// # Errors
    ///
    /// [`OgeomError::Domain`](ogeom_core::OgeomError::Domain) if the range is empty or
    /// leaves the basis curve's domain.
    pub fn new(basis: PlanarCurve, start: f64, end: f64, tol: Tolerances) -> OgeomResult<Self> {
        let (a, b) = basis.domain();
        if !start.is_finite() || !end.is_finite() || end <= start + tol.parametric() {
            ogeom_bail!(Domain, "trim range [{start}, {end}] is empty");
        }
        if !basis.is_periodic() && (start < a - tol.parametric() || end > b + tol.parametric()) {
            ogeom_bail!(Domain, "trim range [{start}, {end}] leaves [{a}, {b}]");
        }
        Ok(Self {
            basis,
            domain: (start, end),
            reversed: false,
        })
    }

    /// Restrict `basis` to `[start, end]` however narrow the range, for a
    /// range that comes from an edge the kernel built: a short arc of a
    /// very large circle spans less than the parametric confusion of its
    /// angle while still covering a real length. [`Trimmed2d::new`]
    /// refuses such a range as empty; this refuses only a range that is
    /// empty or reversed.
    ///
    /// # Errors
    ///
    /// [`OgeomError::Domain`](ogeom_core::OgeomError::Domain) if `end` is not
    /// past `start`, or the range leaves the basis curve's domain.
    pub fn spanning(
        basis: PlanarCurve,
        start: f64,
        end: f64,
        tol: Tolerances,
    ) -> OgeomResult<Self> {
        let (a, b) = basis.domain();
        if !start.is_finite() || !end.is_finite() || end <= start {
            ogeom_bail!(Domain, "trim range [{start}, {end}] is empty");
        }
        if !basis.is_periodic() && (start < a - tol.parametric() || end > b + tol.parametric()) {
            ogeom_bail!(Domain, "trim range [{start}, {end}] leaves [{a}, {b}]");
        }
        Ok(Self {
            basis,
            domain: (start, end),
            reversed: false,
        })
    }

    /// The curve being trimmed.
    #[must_use]
    pub const fn basis(&self) -> &PlanarCurve {
        &self.basis
    }

    /// Whether the curve runs backwards along its underlying curve.
    ///
    /// Part of the curve's state and not derivable from its basis curve, so
    /// anything that has to reproduce this curve exactly (the native format
    /// above all) needs to be able to read it.
    #[must_use]
    pub const fn is_reversed(&self) -> bool {
        self.reversed
    }

    /// This curve's parameter mapped onto the basis curve's.
    fn basis_parameter(&self, u: f64, tol: Tolerances) -> OgeomResult<f64> {
        let u = clamp_to_domain(u, self.domain, false, tol)?;
        Ok(if self.reversed {
            mirror(u, self.domain.0, self.domain.1)
        } else {
            u
        })
    }
}

/// Bring `u` into `domain`, wrapping if periodic.
fn clamp_to_domain(
    u: f64,
    domain: (f64, f64),
    periodic: bool,
    tol: Tolerances,
) -> OgeomResult<f64> {
    let (a, b) = domain;
    if periodic {
        return Ok(a + (u - a).rem_euclid(b - a));
    }
    let slack = crate::traits::domain_slack(a, b, tol);
    if !u.is_finite() || u < a - slack || u > b + slack {
        ogeom_bail!(Domain, "parameter {u} outside curve domain [{a}, {b}]");
    }
    Ok(u.clamp(a, b))
}

/// The derivatives of a turning curve to order `n`: `d1, d2, -d1, -d2`
/// and round again, the cycle a circle's and an ellipse's take, each order
/// times `sign` to its power (the reversal's chain rule).
fn turning(point: Vector2, d1: Vector2, d2: Vector2, n: usize, sign: f64) -> Vec<Vector2> {
    let mut out = vec![point];
    let mut factor = 1.0;
    for order in 1..=n {
        factor *= sign;
        let d = match order % 4 {
            1 => d1,
            2 => d2,
            3 => -d1,
            _ => -d2,
        };
        out.push(d * factor);
    }
    out
}

/// Fill a derivative list to `n + 1` entries, padding with zeros.
fn pad(mut out: Vec<Vector2>, n: usize) -> Vec<Vector2> {
    out.resize(n.max(out.len().saturating_sub(1)) + 1, Vector2::ZERO);
    out.truncate(n + 1);
    out
}

impl Curve2d for Line2d {
    fn domain(&self) -> (f64, f64) {
        self.domain
    }

    fn point_at(&self, u: f64, tol: Tolerances) -> OgeomResult<Point2> {
        Ok(self
            .axis
            .point_at(clamp_to_domain(u, self.domain, false, tol)?))
    }

    fn d1_at(&self, u: f64, tol: Tolerances) -> OgeomResult<Vector2> {
        clamp_to_domain(u, self.domain, false, tol)?;
        Ok(self.axis.direction.vector())
    }

    fn derivatives_at(&self, u: f64, n: usize, tol: Tolerances) -> OgeomResult<Vec<Vector2>> {
        let p = self.point_at(u, tol)?;
        Ok(pad(vec![p.to_vector(), self.axis.direction.vector()], n))
    }

    fn kind(&self) -> CurveKind {
        CurveKind::Line
    }

    fn is_closed(&self, _tol: Tolerances) -> bool {
        false
    }

    fn is_periodic(&self) -> bool {
        false
    }
}

impl Curve2d for Circle2d {
    fn domain(&self) -> (f64, f64) {
        (0.0, TAU)
    }

    fn point_at(&self, u: f64, tol: Tolerances) -> OgeomResult<Point2> {
        // The point alone, by the same arithmetic as `derivatives_at`.
        let u = clamp_to_domain(u, self.domain(), true, tol)?;
        let angle = if self.reversed { -u } else { u };
        let f = self.circle.frame();
        let r = self.circle.radius();
        let (sin, cos) = angle.sin_cos();
        let (x, y) = (f.x().vector(), f.y().vector());
        Ok(self.circle.centre() + x * (r * cos) + y * (r * sin))
    }

    fn d1_at(&self, u: f64, tol: Tolerances) -> OgeomResult<Vector2> {
        Ok(self.derivatives_at(u, 1, tol)?[1])
    }

    fn derivatives_at(&self, u: f64, n: usize, tol: Tolerances) -> OgeomResult<Vec<Vector2>> {
        let u = clamp_to_domain(u, self.domain(), true, tol)?;
        let angle = if self.reversed { -u } else { u };
        let f = self.circle.frame();
        let r = self.circle.radius();
        let (sin, cos) = angle.sin_cos();
        let (x, y) = (f.x().vector(), f.y().vector());
        let point = self.circle.centre() + x * (r * cos) + y * (r * sin);
        let sign = if self.reversed { -1.0 } else { 1.0 };
        Ok(turning(
            point.to_vector(),
            x * (-r * sin) + y * (r * cos),
            x * (-r * cos) + y * (-r * sin),
            n,
            sign,
        ))
    }

    fn kind(&self) -> CurveKind {
        CurveKind::Circle
    }

    fn is_closed(&self, _tol: Tolerances) -> bool {
        true
    }

    fn is_periodic(&self) -> bool {
        true
    }
}

impl Curve2d for Ellipse2d {
    fn domain(&self) -> (f64, f64) {
        (0.0, TAU)
    }

    fn point_at(&self, u: f64, tol: Tolerances) -> OgeomResult<Point2> {
        Ok(Point2::from_vector(self.derivatives_at(u, 0, tol)?[0]))
    }

    fn d1_at(&self, u: f64, tol: Tolerances) -> OgeomResult<Vector2> {
        Ok(self.derivatives_at(u, 1, tol)?[1])
    }

    fn derivatives_at(&self, u: f64, n: usize, tol: Tolerances) -> OgeomResult<Vec<Vector2>> {
        let u = clamp_to_domain(u, self.domain(), true, tol)?;
        let angle = if self.reversed { -u } else { u };
        let f = self.ellipse.frame();
        let (a, b) = (self.ellipse.major_radius(), self.ellipse.minor_radius());
        let (sin, cos) = angle.sin_cos();
        let (x, y) = (f.x().vector(), f.y().vector());
        let point = self.ellipse.centre() + x * (a * cos) + y * (b * sin);
        let sign = if self.reversed { -1.0 } else { 1.0 };
        Ok(turning(
            point.to_vector(),
            x * (-a * sin) + y * (b * cos),
            x * (-a * cos) + y * (-b * sin),
            n,
            sign,
        ))
    }

    fn kind(&self) -> CurveKind {
        CurveKind::Ellipse
    }

    fn is_closed(&self, _tol: Tolerances) -> bool {
        true
    }

    fn is_periodic(&self) -> bool {
        true
    }
}

impl Curve2d for Hyperbola2d {
    fn domain(&self) -> (f64, f64) {
        self.domain
    }

    fn point_at(&self, u: f64, tol: Tolerances) -> OgeomResult<Point2> {
        Ok(Point2::from_vector(self.derivatives_at(u, 0, tol)?[0]))
    }

    fn d1_at(&self, u: f64, tol: Tolerances) -> OgeomResult<Vector2> {
        Ok(self.derivatives_at(u, 1, tol)?[1])
    }

    fn derivatives_at(&self, u: f64, n: usize, tol: Tolerances) -> OgeomResult<Vec<Vector2>> {
        let u = clamp_to_domain(u, self.domain, false, tol)?;
        let t = if self.reversed {
            mirror(u, self.domain.0, self.domain.1)
        } else {
            u
        };
        let f = self.hyperbola.frame();
        let (a, b) = (self.hyperbola.major_radius(), self.hyperbola.minor_radius());
        let (cosh, sinh) = (t.cosh(), t.sinh());
        let (x, y) = (f.x().vector(), f.y().vector());
        let sign = if self.reversed { -1.0 } else { 1.0 };
        // `cosh` and `sinh` are each other's derivatives: the odd orders
        // are the first, the even ones the position about the centre, each
        // odd order times the reversal's sign.
        let odd = x * (a * sinh) + y * (b * cosh);
        let even = x * (a * cosh) + y * (b * sinh);
        let mut out = Vec::with_capacity(n + 1);
        out.push(self.hyperbola.centre().to_vector() + even);
        for order in 1..=n {
            out.push(if order % 2 == 1 { odd * sign } else { even });
        }
        Ok(out)
    }

    fn kind(&self) -> CurveKind {
        CurveKind::Hyperbola
    }

    fn is_closed(&self, _tol: Tolerances) -> bool {
        false
    }

    fn is_periodic(&self) -> bool {
        false
    }
}

impl Curve2d for BSpline2d {
    fn domain(&self) -> (f64, f64) {
        self.knots.domain()
    }

    fn point_at(&self, u: f64, tol: Tolerances) -> OgeomResult<Point2> {
        let u = clamp_to_domain(u, self.domain(), false, tol)?;
        if self.rational {
            bspline::evaluate_rational(&self.knots, &self.control, u, tol)
        } else {
            Ok(bspline::evaluate(&self.knots, &self.control, u, tol)?.point())
        }
    }

    fn d1_at(&self, u: f64, tol: Tolerances) -> OgeomResult<Vector2> {
        Ok(self.derivatives_at(u, 1, tol)?[1])
    }

    fn derivatives_at(&self, u: f64, n: usize, tol: Tolerances) -> OgeomResult<Vec<Vector2>> {
        let u = clamp_to_domain(u, self.domain(), false, tol)?;
        let points = bspline::rational_derivatives(&self.knots, &self.control, u, n, tol)?;
        Ok(points.into_iter().map(Point2::to_vector).collect())
    }

    fn kind(&self) -> CurveKind {
        CurveKind::BSpline
    }

    /// Where its ends meet, which its end control points say only for
    /// clamped knots.
    fn is_closed(&self, tol: Tolerances) -> bool {
        match (self.start(tol), self.end(tol)) {
            (Ok(a), Ok(b)) => a.is_equal(b, tol),
            _ => false,
        }
    }

    fn is_periodic(&self) -> bool {
        false
    }
}

impl Curve2d for Trimmed2d {
    fn domain(&self) -> (f64, f64) {
        self.domain
    }

    fn point_at(&self, u: f64, tol: Tolerances) -> OgeomResult<Point2> {
        self.basis.point_at(self.basis_parameter(u, tol)?, tol)
    }

    fn d1_at(&self, u: f64, tol: Tolerances) -> OgeomResult<Vector2> {
        let d = self.basis.d1_at(self.basis_parameter(u, tol)?, tol)?;
        Ok(if self.reversed { -d } else { d })
    }

    fn derivatives_at(&self, u: f64, n: usize, tol: Tolerances) -> OgeomResult<Vec<Vector2>> {
        let t = self.basis_parameter(u, tol)?;
        let mut out = self.basis.derivatives_at(t, n, tol)?;
        if self.reversed {
            for (order, d) in out.iter_mut().enumerate() {
                if order % 2 == 1 {
                    *d = -*d;
                }
            }
        }
        Ok(out)
    }

    fn kind(&self) -> CurveKind {
        CurveKind::Trimmed
    }

    fn is_closed(&self, tol: Tolerances) -> bool {
        match (self.start(tol), self.end(tol)) {
            (Ok(a), Ok(b)) => a.is_equal(b, tol),
            _ => false,
        }
    }

    fn is_periodic(&self) -> bool {
        false
    }
}

macro_rules! dispatch {
    ($self:ident, $c:ident => $body:expr) => {
        match $self {
            Self::Line($c) => $body,
            Self::Circle($c) => $body,
            Self::Ellipse($c) => $body,
            Self::Hyperbola($c) => $body,
            Self::BSpline($c) => $body,
            Self::Trimmed($c) => $body,
            Self::Offset($c) => $body,
            Self::Trig($c) => $body,
        }
    };
}

impl Curve2d for PlanarCurve {
    fn domain(&self) -> (f64, f64) {
        dispatch!(self, c => c.domain())
    }

    fn point_at(&self, u: f64, tol: Tolerances) -> OgeomResult<Point2> {
        dispatch!(self, c => c.point_at(u, tol))
    }

    fn d1_at(&self, u: f64, tol: Tolerances) -> OgeomResult<Vector2> {
        dispatch!(self, c => c.d1_at(u, tol))
    }

    fn derivatives_at(&self, u: f64, n: usize, tol: Tolerances) -> OgeomResult<Vec<Vector2>> {
        dispatch!(self, c => c.derivatives_at(u, n, tol))
    }

    fn kind(&self) -> CurveKind {
        dispatch!(self, c => c.kind())
    }

    fn is_closed(&self, tol: Tolerances) -> bool {
        dispatch!(self, c => c.is_closed(tol))
    }

    fn is_periodic(&self) -> bool {
        dispatch!(self, c => c.is_periodic())
    }
}

impl PlanarCurve {
    /// This curve moved by a planar similarity.
    ///
    /// # Errors
    ///
    /// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if the result
    /// would be degenerate.
    pub fn transformed(&self, t: &Transform2, tol: Tolerances) -> OgeomResult<Self> {
        let scale = t.scale_factor().abs();
        Ok(match self {
            Self::Line(c) => Self::Line(Line2d {
                axis: Axis2::new(
                    t.apply(c.axis.location),
                    Direction2::new(t.apply_vector(c.axis.direction.vector()), tol)?,
                ),
                // A line's parameter is a length, so the domain rescales with it.
                domain: (c.domain.0 * scale, c.domain.1 * scale),
            }),
            Self::Circle(c) => Self::Circle(Circle2d {
                circle: c.circle.transformed(t, tol)?,
                ..*c
            }),
            Self::Ellipse(c) => Self::Ellipse(Ellipse2d {
                ellipse: c.ellipse.transformed(t, tol)?,
                ..*c
            }),
            Self::Hyperbola(c) => Self::Hyperbola(Hyperbola2d {
                hyperbola: c.hyperbola.transformed(t, tol)?,
                ..*c
            }),
            Self::BSpline(c) => Self::BSpline(BSpline2d {
                control: c
                    .control
                    .iter()
                    .map(|w| Weighted::new(t.apply(w.point()), w.weight, tol))
                    .collect::<OgeomResult<Vec<_>>>()?,
                ..c.clone()
            }),
            // The offset runs along the tangent turned a quarter, which a
            // reflection turns the other way: the distance goes with it.
            Self::Offset(c) => Self::Offset(Box::new(Offset2d {
                basis: c.basis.transformed(t, tol)?,
                distance: c.distance * scale * if t.preserves_handedness() { 1.0 } else { -1.0 },
            })),
            Self::Trig(c) => Self::Trig(Trig2d {
                c: t.apply(c.c),
                d: t.apply_vector(c.d),
                a: t.apply_vector(c.a),
                b: t.apply_vector(c.b),
                ..*c
            }),
            // The trim lives in the basis's parameter and moves with it: a
            // line's is a length and rescales, and so does anything built on
            // one (a trim of it, an offset of it), as in space.
            Self::Trimmed(c) => {
                let basis = c.basis.transformed(t, tol)?;
                let (from, to) = (c.basis.domain(), basis.domain());
                Self::Trimmed(Box::new(Trimmed2d {
                    domain: (
                        crate::surface::carried(c.domain.0, from, to),
                        crate::surface::carried(c.domain.1, from, to),
                    ),
                    basis,
                    reversed: c.reversed,
                }))
            }
        })
    }
}

impl PlanarCurve {
    /// This curve with each point's coordinates stretched, `u` by `su` and
    /// `v` by `sv`, at the same parameters: the image a chart curve takes
    /// when its surface's length directions rescale unevenly (a cylinder's
    /// height under a scaling, its angle not). Equal factors are a plain
    /// scaling about the chart's origin.
    ///
    /// # Errors
    ///
    /// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) for
    /// an uneven stretch of a circle, an ellipse, an offset or a
    /// trigonometric curve, whose stretched image no curve here states at
    /// the same parameters.
    pub fn stretched(&self, su: f64, sv: f64, tol: Tolerances) -> OgeomResult<Self> {
        if su == sv {
            if su == 1.0 {
                return Ok(self.clone());
            }
            let scaling = ogeom_math::Transform2::scaling(Point2::ORIGIN, su, tol)?;
            return self.transformed(&scaling, tol);
        }
        let map = |p: Point2| Point2::new(p.x * su, p.y * sv);
        Ok(match self {
            Self::Line(c) => {
                let (a, b) = c.domain;
                let knots = KnotVector::new(vec![a, a, b, b], 1)?;
                Self::BSpline(BSpline2d::new(
                    knots,
                    vec![map(c.axis.point_at(a)), map(c.axis.point_at(b))],
                    tol,
                )?)
            }
            Self::BSpline(c) => Self::BSpline(BSpline2d {
                control: c
                    .control
                    .iter()
                    .map(|w| Weighted::new(map(w.point()), w.weight, tol))
                    .collect::<OgeomResult<Vec<_>>>()?,
                ..c.clone()
            }),
            Self::Trimmed(c) => Self::Trimmed(Box::new(Trimmed2d {
                basis: c.basis.stretched(su, sv, tol)?,
                ..(**c).clone()
            })),
            _ => ogeom_bail!(
                Construction,
                "a chart curve of this kind has no image under an uneven stretch"
            ),
        })
    }
}

impl Reversible for PlanarCurve {
    fn reversed(&self) -> Self {
        match self {
            Self::Line(c) => Self::Line(Line2d {
                axis: Axis2::new(
                    c.axis.point_at(c.domain.0 + c.domain.1),
                    c.axis.direction.reversed(),
                ),
                domain: c.domain,
            }),
            Self::Circle(c) => Self::Circle(Circle2d {
                reversed: !c.reversed,
                ..*c
            }),
            Self::Ellipse(c) => Self::Ellipse(Ellipse2d {
                reversed: !c.reversed,
                ..*c
            }),
            Self::Hyperbola(c) => Self::Hyperbola(Hyperbola2d {
                reversed: !c.reversed,
                ..*c
            }),
            Self::BSpline(c) => {
                let (knots, control) = bspline::reverse(&c.knots, &c.control);
                Self::BSpline(BSpline2d {
                    knots,
                    control,
                    ..c.clone()
                })
            }
            Self::Trimmed(c) => Self::Trimmed(Box::new(Trimmed2d {
                reversed: !c.reversed,
                ..(**c).clone()
            })),
            // Reversing flips the tangent and with it the left normal, so
            // the distance negates to keep the same point set traversed
            // backwards.
            Self::Offset(c) => Self::Offset(Box::new(Offset2d {
                basis: c.basis.reversed(),
                distance: -c.distance,
            })),
            Self::Trig(c) => Self::Trig(Trig2d {
                reversed: !c.reversed,
                ..*c
            }),
        }
    }
}

/// The angle a planar curve's tangent makes with the `u` axis at `t`.
///
/// The natural way to ask which way a pcurve is heading, which is what wire
/// ordering and outer/inner classification are built from.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) at a cusp, where
/// the derivative vanishes.
pub fn tangent_angle(curve: &PlanarCurve, t: f64, tol: Tolerances) -> OgeomResult<f64> {
    let d = curve.d1_at(t, tol)?;
    if d.is_zero(tol) {
        ogeom_bail!(Construction, "curve has no tangent at {t}");
    }
    Ok(elementary::wrap_signed_angle(d.y.atan2(d.x)))
}

impl From<Line2d> for PlanarCurve {
    fn from(c: Line2d) -> Self {
        Self::Line(c)
    }
}
impl From<Circle2d> for PlanarCurve {
    fn from(c: Circle2d) -> Self {
        Self::Circle(c)
    }
}
impl From<Ellipse2d> for PlanarCurve {
    fn from(c: Ellipse2d) -> Self {
        Self::Ellipse(c)
    }
}
impl From<Hyperbola2d> for PlanarCurve {
    fn from(c: Hyperbola2d) -> Self {
        Self::Hyperbola(c)
    }
}
impl From<BSpline2d> for PlanarCurve {
    fn from(c: BSpline2d) -> Self {
        Self::BSpline(c)
    }
}
impl From<Trimmed2d> for PlanarCurve {
    fn from(c: Trimmed2d) -> Self {
        Self::Trimmed(Box::new(c))
    }
}

/// Bounds on the rounding of a chart curve's point and first three
/// derivatives at `u`, past a [`PARTIAL`](crate::rounding::PARTIAL) of each
/// one's own size, as [`crate::curve::derivative_rounding`] gives a space
/// curve's. A trigonometric trace's terms need not be square, so its
/// derivatives round to the size of its terms. An offset has no third
/// derivative, and bounds nothing.
///
/// # Errors
///
/// Where the parameter cannot be normalized into the curve's domain.
pub(crate) fn derivative_rounding(
    curve: &PlanarCurve,
    u: f64,
    tol: Tolerances,
) -> OgeomResult<[f64; 4]> {
    use crate::rounding::{PARTIAL, Quotient, basis_bounds, spline_rounding};
    let placed = |p: Point2, origin: Point2| {
        PARTIAL * ((p - Point2::ORIGIN).magnitude() + 2.0 * (origin - Point2::ORIGIN).magnitude())
    };
    Ok(match curve {
        PlanarCurve::Line(l) => {
            let origin = l.axis.location;
            [placed(origin, origin) + PARTIAL * u.abs(), 0.0, 0.0, 0.0]
        }
        PlanarCurve::Circle(c) => [
            placed(curve.point_at(u, tol)?, c.circle.centre()),
            0.0,
            0.0,
            0.0,
        ],
        PlanarCurve::Ellipse(e) => [
            placed(curve.point_at(u, tol)?, e.ellipse.centre()),
            0.0,
            0.0,
            0.0,
        ],
        PlanarCurve::Hyperbola(h) => [
            placed(curve.point_at(u, tol)?, h.hyperbola.centre()),
            0.0,
            0.0,
            0.0,
        ],
        // `c + d t + a cos t + b sin t`, whose terms need not be square.
        PlanarCurve::Trig(c) => {
            let t = clamp_to_domain(u, curve.domain(), false, tol)?;
            let swing = c.a.magnitude() + c.b.magnitude();
            let size = |v: Vector2| v.magnitude();
            [
                PARTIAL * ((c.c - Point2::ORIGIN).magnitude() + size(c.d) * t.abs() + swing),
                PARTIAL * (swing + size(c.d)),
                PARTIAL * swing,
                PARTIAL * swing,
            ]
        }
        PlanarCurve::BSpline(b) => {
            let t = clamp_to_domain(u, curve.domain(), false, tol)?;
            let along = basis_bounds(&b.knots, t, tol)?;
            let span = b.knots.span(t, tol)?;
            let p = b.knots.degree();
            let window = b.control[span - p..=span]
                .iter()
                .map(|w| ((w.scaled - Point2::ORIGIN).magnitude(), w.weight));
            let quotient = if b.rational {
                let h = ogeom_math::bspline::derivatives(&b.knots, &b.control, t, 3, tol)?;
                let q = ogeom_math::bspline::rational_derivatives(&b.knots, &b.control, t, 3, tol)?;
                let column = |f: &dyn Fn(usize) -> f64| {
                    let mut c = [[0.0; 4]; 4];
                    for (k, row) in c.iter_mut().enumerate() {
                        row[0] = f(k);
                    }
                    c
                };
                Some(Quotient {
                    scaled: column(&|k| (h[k].scaled - Point2::ORIGIN).magnitude()),
                    weight: column(&|k| h[k].weight),
                    point: column(&|k| (q[k] - Point2::ORIGIN).magnitude()),
                })
            } else {
                None
            };
            let out = spline_rounding(
                along,
                ([1.0, 0.0, 0.0, 0.0], [0.0; 4]),
                window,
                quotient.as_ref(),
            );
            [out[0][0], out[1][0], out[2][0], out[3][0]]
        }
        PlanarCurve::Trimmed(t) => derivative_rounding(&t.basis, t.basis_parameter(u, tol)?, tol)?,
        PlanarCurve::Offset(_) => [f64::INFINITY; 4],
    })
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use approx::assert_relative_eq;
    use ogeom_math::Frame2;

    /// A planar offset carried by a reflection, a half turn (a negative
    /// scale) or a rotation names, at every parameter, the image of the
    /// point it named.
    #[test]
    fn a_moved_offset_2d_is_the_image_of_the_original() {
        use ogeom_math::{Circle2, Transform2};
        let frame = Frame2::new(Point2::new(1.0, -2.0), Direction2::X);
        let circle = PlanarCurve::Circle(Circle2d::new(Circle2::new(frame, 2.0, T).unwrap()));
        let offset = PlanarCurve::Offset(Box::new(Offset2d::new(circle, 0.5).unwrap()));
        let mirror = Transform2::line_mirror(Point2::ORIGIN, Direction2::X);
        for t in [
            mirror,
            Transform2::scaling(Point2::new(3.0, 1.0), -2.0, T).unwrap(),
            Transform2::rotation(Point2::ORIGIN, 0.7),
        ] {
            let moved = offset.transformed(&t, T).unwrap();
            for u in [0.0, 1.0, 2.5, 4.0] {
                let want = t.apply(offset.point_at(u, T).unwrap());
                let got = moved.point_at(u, T).unwrap();
                assert!(
                    got.distance(want) < 1e-9,
                    "{t:?} at {u}: {got:?} against {want:?}"
                );
            }
        }
    }

    #[test]
    fn an_offset_2d_circle_is_the_larger_circle() {
        use ogeom_math::Circle2;
        // Counterclockwise circle: the left normal points inward, so a
        // negative distance grows the radius.
        let frame = Frame2::new(Point2::new(1.0, -2.0), Direction2::X);
        let circle = PlanarCurve::Circle(Circle2d::new(Circle2::new(frame, 2.0, T).unwrap()));
        let offset = Offset2d::new(circle, -1.0).unwrap();
        for i in 0..8 {
            let t = core::f64::consts::TAU * f64::from(i) / 8.0;
            let p = offset.point_at(t, T).unwrap();
            assert!((p.distance(Point2::new(1.0, -2.0)) - 3.0).abs() < 1e-12);
        }
        let h = 1e-6;
        let d = offset.d1_at(1.0, T).unwrap();
        let fd = (offset.point_at(1.0 + h, T).unwrap() - offset.point_at(1.0 - h, T).unwrap())
            / (2.0 * h);
        assert!((d - fd).magnitude() < 1e-5);
        // The second derivative is the larger circle's at the same angle.
        let larger = Circle2d::new(Circle2::new(frame, 3.0, T).unwrap());
        for t in [0.0, 1.0, 4.0] {
            let got = offset.derivatives_at(t, 2, T).unwrap();
            let want = larger.derivatives_at(t, 2, T).unwrap();
            assert!((got[2] - want[2]).magnitude() < 1e-12);
        }
        assert!(offset.derivatives_at(1.0, 3, T).is_err());
    }

    const T: Tolerances = Tolerances::millimetres();

    fn frame() -> Frame2 {
        Frame2::new(Point2::new(2.0, -1.0), Direction2::from_angle(0.4))
    }

    fn every_curve() -> Vec<PlanarCurve> {
        let spline = {
            let control = vec![
                Point2::new(0.0, 0.0),
                Point2::new(1.0, 2.0),
                Point2::new(3.0, 1.0),
                Point2::new(5.0, 0.0),
                Point2::new(6.0, -1.0),
            ];
            BSpline2d::new(
                KnotVector::clamped_uniform(3, control.len()).unwrap(),
                control,
                T,
            )
            .unwrap()
        };
        vec![
            Line2d::segment(Point2::ORIGIN, Point2::new(3.0, 4.0), T)
                .unwrap()
                .into(),
            Circle2d::new(Circle2::new(frame(), 2.0, T).unwrap()).into(),
            Ellipse2d::new(Ellipse2::new(frame(), 5.0, 3.0, T).unwrap()).into(),
            Hyperbola2d::over(Hyperbola2::new(frame(), 2.0, 0.7, T).unwrap(), -1.1, 0.6)
                .unwrap()
                .into(),
            spline.clone().into(),
            Trimmed2d::new(spline.into(), 0.2, 0.8, T).unwrap().into(),
        ]
    }

    fn interior(c: &PlanarCurve, n: usize) -> Vec<f64> {
        let (a, b) = c.domain();
        (1..n)
            .map(|i| {
                #[allow(clippy::cast_precision_loss)]
                let t = i as f64 / n as f64 + 0.0413;
                a + (b - a) * t
            })
            .collect()
    }

    #[test]
    fn every_order_agrees_with_the_difference_of_the_one_below() {
        let h = 1e-5;
        let mut curves = every_curve();
        let reversed: Vec<PlanarCurve> = curves.iter().map(Reversible::reversed).collect();
        curves.extend(reversed);
        // The closed forms: a spline's orders jump at its knots.
        curves.retain(|c| !matches!(c.kind(), CurveKind::BSpline | CurveKind::Trimmed));
        for c in curves {
            for u in interior(&c, 6) {
                let at = c.derivatives_at(u, 5, T).unwrap();
                let below = c.derivatives_at(u + h, 4, T).unwrap();
                let above = c.derivatives_at(u - h, 4, T).unwrap();
                for order in 2..=5 {
                    let numeric = (below[order - 1] - above[order - 1]) * (1.0 / (2.0 * h));
                    let scale = numeric.magnitude().max(1.0);
                    assert!(
                        (at[order] - numeric).magnitude() <= 1e-5 * scale,
                        "{:?} order {order} at {u}: {:?} against {numeric:?}",
                        c.kind(),
                        at[order]
                    );
                }
            }
        }
    }

    #[test]
    fn derivatives_agree_with_finite_differences() {
        let h = 1e-6;
        for c in every_curve() {
            for u in interior(&c, 8) {
                let d1 = c.d1_at(u, T).unwrap();
                let numeric = (c.point_at(u + h, T).unwrap() - c.point_at(u - h, T).unwrap())
                    * (1.0 / (2.0 * h));
                assert!(
                    (d1 - numeric).magnitude() <= 1e-5 * numeric.magnitude().max(1.0),
                    "{:?} at {u}",
                    c.kind()
                );
            }
        }
    }

    #[test]
    fn derivatives_at_zero_returns_the_point() {
        for c in every_curve() {
            for u in interior(&c, 4) {
                let d = c.derivatives_at(u, 0, T).unwrap();
                assert_eq!(d.len(), 1);
                assert!(Point2::from_vector(d[0]).is_equal(c.point_at(u, T).unwrap(), T));
            }
        }
    }

    #[test]
    fn out_of_domain_parameters_follow_periodicity() {
        for c in every_curve() {
            let (a, b) = c.domain();
            if c.is_periodic() {
                assert!(c.point_at(b + 1.0, T).is_ok(), "{:?}", c.kind());
            } else {
                assert!(c.point_at(b + 1.0, T).is_err(), "{:?}", c.kind());
                assert!(c.point_at(a - 1.0, T).is_err(), "{:?}", c.kind());
            }
        }
    }

    #[test]
    fn reversal_traverses_the_same_points_backwards() {
        for c in every_curve() {
            let r = c.reversed();
            let (a, b) = c.domain();
            assert_eq!(r.domain(), (a, b), "{:?} changed its domain", c.kind());
            for i in 0..=8 {
                let t = f64::from(i) / 8.0;
                let forward = c.point_at(a + (b - a) * t, T).unwrap();
                let backward = r.point_at(a + (b - a) * (1.0 - t), T).unwrap();
                assert!(forward.is_equal(backward, T), "{:?} at {t}", c.kind());
            }
        }
    }

    #[test]
    fn reversing_twice_is_the_identity() {
        for c in every_curve() {
            let twice = c.reversed().reversed();
            for u in interior(&c, 8) {
                assert!(
                    c.point_at(u, T)
                        .unwrap()
                        .is_equal(twice.point_at(u, T).unwrap(), T),
                    "{:?}",
                    c.kind()
                );
            }
        }
    }

    #[test]
    fn a_reversed_curve_heads_the_other_way() {
        for c in every_curve() {
            let r = c.reversed();
            let (a, b) = c.domain();
            let u = a + (b - a) * 0.4;
            let forward = tangent_angle(&c, u, T).unwrap();
            let backward = tangent_angle(&r, mirror(u, a, b), T).unwrap();
            let difference = (forward - backward).abs();
            assert!(
                (difference - core::f64::consts::PI).abs() < 1e-9,
                "{:?}: {forward} vs {backward}",
                c.kind()
            );
        }
    }

    #[test]
    fn transforms_move_curves() {
        let t = Transform2::rotation(Point2::new(1.0, 1.0), 0.7);
        for c in every_curve() {
            let moved = c.transformed(&t, T).unwrap();
            assert_eq!(moved.kind(), c.kind());
            for u in interior(&c, 8) {
                let expected = t.apply(c.point_at(u, T).unwrap());
                assert!(
                    moved.point_at(u, T).unwrap().is_equal(expected, T),
                    "{:?} at {u}",
                    c.kind()
                );
            }
        }
    }

    #[test]
    fn a_line_segments_parameter_is_arc_length() {
        let l = Line2d::segment(Point2::ORIGIN, Point2::new(3.0, 4.0), T).unwrap();
        assert_eq!(l.domain(), (0.0, 5.0));
        assert!(
            l.point_at(2.5, T)
                .unwrap()
                .is_equal(Point2::new(1.5, 2.0), T)
        );
        assert_relative_eq!(l.d1_at(1.0, T).unwrap().magnitude(), 1.0, epsilon = 1e-15);
        assert!(Line2d::segment(Point2::ORIGIN, Point2::ORIGIN, T).is_err());
        assert!(Line2d::over(Axis2::X, 1.0, 1.0).is_err());
    }

    #[test]
    fn a_rational_quadratic_traces_an_exact_arc() {
        let w = core::f64::consts::FRAC_1_SQRT_2;
        let control: Vec<_> = [
            (Point2::new(1.0, 0.0), 1.0),
            (Point2::new(1.0, 1.0), w),
            (Point2::new(0.0, 1.0), 1.0),
        ]
        .iter()
        .map(|(p, w)| Weighted::new(*p, *w, T).unwrap())
        .collect();
        let c = BSpline2d::rational(KnotVector::clamped_uniform(2, 3).unwrap(), control).unwrap();
        assert!(c.is_rational());
        for i in 0..=20 {
            let u = f64::from(i) / 20.0;
            assert_relative_eq!(
                c.point_at(u, T).unwrap().to_vector().magnitude(),
                1.0,
                epsilon = 1e-14
            );
        }
    }

    #[test]
    fn tangent_angle_reports_the_heading() {
        // Along +x, then +y after a quarter turn of the circle.
        let l: PlanarCurve = Line2d::segment(Point2::ORIGIN, Point2::new(5.0, 0.0), T)
            .unwrap()
            .into();
        assert_relative_eq!(tangent_angle(&l, 1.0, T).unwrap(), 0.0, epsilon = 1e-15);

        let c: PlanarCurve =
            Circle2d::new(Circle2::centred(Point2::ORIGIN, 1.0, T).unwrap()).into();
        assert_relative_eq!(
            tangent_angle(&c, 0.0, T).unwrap(),
            core::f64::consts::FRAC_PI_2,
            epsilon = 1e-12
        );
        assert_relative_eq!(
            tangent_angle(&c, core::f64::consts::FRAC_PI_2, T).unwrap(),
            core::f64::consts::PI,
            epsilon = 1e-12
        );
    }

    /// An arc of a circle of radius 1.25e6 over 8e-12 rad is 1e-5 long:
    /// `spanning` keeps it, its ends the circle's own at those angles
    /// (`centre + r (cos t, sin t)`), where `new` reads the range as empty.
    /// An empty or reversed range is refused by both.
    #[test]
    fn spanning_trims_a_range_narrower_than_the_parametric_confusion() {
        let r = 1.25e6;
        let base: PlanarCurve =
            Circle2d::new(Circle2::centred(Point2::new(0.0, -r), r, T).unwrap()).into();
        let span = 8e-12;
        assert!(Trimmed2d::new(base.clone(), 0.0, span, T).is_err());
        let arc = Trimmed2d::spanning(base.clone(), 0.0, span, T).unwrap();
        assert_eq!(arc.domain(), (0.0, span));
        for t in [0.0, span] {
            let want = Point2::new(r * t.cos(), -r + r * t.sin());
            assert!((arc.point_at(t, T).unwrap() - want).magnitude() < 1e-9);
        }
        let length = (arc.point_at(span, T).unwrap() - arc.point_at(0.0, T).unwrap()).magnitude();
        assert!((length - r * span).abs() < 1e-9, "{length}");
        assert!(Trimmed2d::spanning(base.clone(), 1.0, 1.0, T).is_err());
        assert!(Trimmed2d::spanning(base, 1.0, 0.5, T).is_err());
    }

    #[test]
    fn trimming_is_bounds_checked_and_agrees_with_its_basis() {
        let base: PlanarCurve = Line2d::over(Axis2::X, 0.0, 10.0).unwrap().into();
        assert!(Trimmed2d::new(base.clone(), 2.0, 8.0, T).is_ok());
        assert!(Trimmed2d::new(base.clone(), 8.0, 2.0, T).is_err());
        assert!(Trimmed2d::new(base.clone(), -1.0, 5.0, T).is_err());

        let trimmed = Trimmed2d::new(base.clone(), 2.0, 8.0, T).unwrap();
        assert_eq!(trimmed.domain(), (2.0, 8.0));
        for i in 0..=6 {
            let u = 2.0 + 6.0 * f64::from(i) / 6.0;
            assert!(
                trimmed
                    .point_at(u, T)
                    .unwrap()
                    .is_equal(base.point_at(u, T).unwrap(), T)
            );
        }
        assert!(trimmed.point_at(1.0, T).is_err());
    }

    #[test]
    fn a_circle_in_parameter_space_closes_on_itself() {
        let c: PlanarCurve = Circle2d::new(Circle2::new(frame(), 2.0, T).unwrap()).into();
        assert!(c.is_closed(T) && c.is_periodic());
        let base = c.point_at(0.7, T).unwrap();
        for k in [-2.0_f64, 1.0, 3.0] {
            assert!(base.is_equal(c.point_at(k.mul_add(TAU, 0.7), T).unwrap(), T));
        }
    }

    /// An image winding once round a periodic chart, its seam moved, is
    /// the same image from the new start: past the old end it is the old
    /// image a domain earlier, carried by the lap. An image that does not
    /// close over the lap it is given is refused.
    #[test]
    fn a_reseamed_winding_image_is_the_same_image_from_a_new_start() {
        // A cubic climbing one period in v while wobbling in u.
        let lap = Vector2::new(0.0, TAU);
        let ring = [
            Point2::new(1.0, 0.0),
            Point2::new(1.4, 1.5),
            Point2::new(0.7, 3.0),
            Point2::new(1.2, 4.5),
            Point2::new(0.9, 5.5),
            Point2::new(1.0, TAU),
        ];
        let knots = KnotVector::clamped_uniform(3, ring.len()).unwrap();
        let image = BSpline2d::new(knots, ring.to_vec(), T).unwrap();
        let (start, end) = image.domain();
        let seam = 0.35;
        let moved = image.reseamed_at(seam, lap, T).unwrap();
        let (new_start, new_end) = moved.domain();
        assert_relative_eq!(new_start, seam, epsilon = 1e-12);
        assert_relative_eq!(new_end - new_start, end - start, epsilon = 1e-12);
        for i in 0..=40 {
            let s = (end - start) * f64::from(i) / 40.0;
            let want = if seam + s <= end {
                image.point_at(seam + s, T).unwrap()
            } else {
                image.point_at(seam + s - (end - start), T).unwrap() + lap
            };
            let got = moved.point_at(new_start + s, T).unwrap();
            assert!(
                got.distance(want) < 1e-12,
                "at {s}: {got:?} against {want:?}"
            );
        }
        assert!(image.reseamed_at(seam, Vector2::new(0.0, 0.0), T).is_err());
    }
}
