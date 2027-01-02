//! Concrete surfaces.
//!
//! The five analytic surfaces plus a NURBS patch, a surface of revolution, a
//! surface of extrusion, and a trimmed restriction of any of them. All reachable
//! through [`SurfaceGeometry`], an enum for the same reasons curves are one: see
//! [`crate::curve`].
//!
//! # Keeping analytic surfaces analytic
//!
//! A cylinder could be written as a NURBS patch. Keeping it a cylinder is worth
//! the extra types: intersection can take a closed-form path, measurement can
//! report a radius rather than a fit, files stay small, and a fillet knows it
//! is filleting a cylinder. The cost is that every algorithm must handle a
//! handful of cases, which the `kind` method makes an explicit choice rather
//! than a hidden one.

use ogeom_core::{OgeomResult, Tolerances, ogeom_bail};
use ogeom_math::{
    Axis, Cone, ControlGrid, Cylinder, Direction, KnotVector, Plane, Point, Sphere, Torus,
    Transform, Vector, Weighted, bspline, elementary,
};

use crate::curve::{BSplineCurve, CircleCurve, Curve};
use crate::traits::{Continuity, Curve3d, Surface, SurfaceKind, Transformable};

/// How far an unbounded surface's default domain reaches.
///
/// A plane and a cylinder are unbounded, but every interface here works on a
/// finite rectangle. Far past any real model, and well short of where `f64`
/// spacing turns coarse.
pub const SURFACE_EXTENT: f64 = 1.0e9;

const TAU: f64 = core::f64::consts::TAU;

/// A surface.
#[derive(Debug, Clone, PartialEq)]
pub enum SurfaceGeometry {
    /// A plane.
    Plane(PlaneSurface),
    /// A circular cylinder.
    Cylinder(CylinderSurface),
    /// A circular cone.
    Cone(ConeSurface),
    /// A sphere.
    Sphere(SphereSurface),
    /// A torus.
    Torus(TorusSurface),
    /// A polynomial or rational B-spline patch.
    BSpline(BSplineSurface),
    /// A curve revolved about an axis.
    Revolution(Box<RevolutionSurface>),
    /// A curve swept along a direction.
    Extrusion(Box<ExtrusionSurface>),
    /// Another surface restricted to a sub-rectangle.
    Trimmed(Box<TrimmedSurface>),
    /// A surface at a constant signed distance along another's normal.
    Offset(Box<OffsetSurface>),
}

/// A plane, parameterized by its frame's `x` and `y` axes.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PlaneSurface {
    plane: Plane,
    domain: ((f64, f64), (f64, f64)),
}

/// A cylinder, parameterized by `(angle, height)`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CylinderSurface {
    cylinder: Cylinder,
    height: (f64, f64),
}

/// A cone, parameterized by `(angle, height)`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ConeSurface {
    cone: Cone,
    height: (f64, f64),
}

/// A sphere, parameterized by `(longitude, latitude)`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SphereSurface {
    sphere: Sphere,
}

/// A torus, parameterized by `(angle about the axis, angle around the tube)`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TorusSurface {
    torus: Torus,
}

/// A tensor-product B-spline patch, polynomial or rational.
#[derive(Debug, Clone, PartialEq)]
pub struct BSplineSurface {
    u_knots: KnotVector,
    v_knots: KnotVector,
    grid: ControlGrid<Weighted<Point>>,
    rational: bool,
    /// Whether the net's first and last columns, and rows, coincide:
    /// settled once here, because a parameter past the end of a closed
    /// direction is wrapped rather than refused, and asking the net at
    /// every such evaluation walks a control column per evaluation,
    /// millions of times over one face.
    closed: (bool, bool),
}

/// A curve revolved about an axis.
///
/// `u` is the angle of revolution; `v` is the generating curve's own parameter.
#[derive(Debug, Clone, PartialEq)]
pub struct RevolutionSurface {
    curve: Curve,
    axis: Axis,
    angle: (f64, f64),
}

/// A curve swept along a direction.
///
/// `u` is the generating curve's parameter; `v` is the distance swept.
#[derive(Debug, Clone, PartialEq)]
pub struct ExtrusionSurface {
    curve: Curve,
    direction: Direction,
    extent: (f64, f64),
}

/// Another surface restricted to a sub-rectangle of its domain.
#[derive(Debug, Clone, PartialEq)]
pub struct TrimmedSurface {
    basis: SurfaceGeometry,
    domain: ((f64, f64), (f64, f64)),
}

/// A surface displaced a constant signed distance along its basis's normal,
/// sharing the basis's parameterization.
///
/// Point and derivatives are exact. The normal's derivatives are the
/// projection formula over the basis's second derivatives, and over its
/// third for the offset's second derivative. That second derivative divides
/// by the length of the basis's normal twice over, so near a point where
/// the basis has no normal it is given only where its rounding is bounded
/// small, and read off the analytic spelling, or refused by name, where it
/// is not. Every basis carries its third partials except an offset with no
/// analytic spelling, so `d2_at` refuses by name for an offset of such an
/// offset rather than differencing quietly. For an analytic basis whose
/// normal keeps to one side over its window the offset is itself analytic
/// and the direct type is the better spelling ([`OffsetSurface::analytic`]).
/// This type exists for the bases that have no such spelling.
#[derive(Clone)]
pub struct OffsetSurface {
    basis: SurfaceGeometry,
    distance: f64,
    /// The analytic spelling, read once at the tolerances it was first
    /// asked for: not part of the surface's value.
    spelling: std::sync::OnceLock<Box<(Tolerances, Option<SurfaceGeometry>)>>,
}

impl PartialEq for OffsetSurface {
    fn eq(&self, other: &Self) -> bool {
        self.basis == other.basis && self.distance == other.distance
    }
}

impl core::fmt::Debug for OffsetSurface {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.debug_struct("OffsetSurface")
            .field("basis", &self.basis)
            .field("distance", &self.distance)
            .finish_non_exhaustive()
    }
}

/// Reject an empty or non-finite parameter range.
fn check_range(name: &str, lo: f64, hi: f64) -> OgeomResult<()> {
    if !lo.is_finite() || !hi.is_finite() || hi <= lo {
        ogeom_bail!(
            Construction,
            "{name} range [{lo}, {hi}] is empty or non-finite"
        );
    }
    Ok(())
}

impl PlaneSurface {
    /// A plane spanning [`SURFACE_EXTENT`] in both directions.
    #[must_use]
    pub const fn new(plane: Plane) -> Self {
        Self {
            plane,
            domain: (
                (-SURFACE_EXTENT, SURFACE_EXTENT),
                (-SURFACE_EXTENT, SURFACE_EXTENT),
            ),
        }
    }

    /// A plane over an explicit rectangle of its own coordinates.
    ///
    /// # Errors
    ///
    /// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if either
    /// range is empty.
    pub fn over(plane: Plane, u: (f64, f64), v: (f64, f64)) -> OgeomResult<Self> {
        check_range("u", u.0, u.1)?;
        check_range("v", v.0, v.1)?;
        Ok(Self {
            plane,
            domain: (u, v),
        })
    }

    /// The underlying plane.
    #[must_use]
    pub const fn plane(&self) -> Plane {
        self.plane
    }
}

impl CylinderSurface {
    /// A cylinder over a height range.
    ///
    /// # Errors
    ///
    /// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if the range
    /// is empty.
    pub fn new(cylinder: Cylinder, height: (f64, f64)) -> OgeomResult<Self> {
        check_range("height", height.0, height.1)?;
        Ok(Self { cylinder, height })
    }

    /// The underlying cylinder.
    #[must_use]
    pub const fn cylinder(&self) -> Cylinder {
        self.cylinder
    }
}

impl ConeSurface {
    /// A cone over a height range.
    ///
    /// # Errors
    ///
    /// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if the range
    /// is empty.
    pub fn new(cone: Cone, height: (f64, f64)) -> OgeomResult<Self> {
        check_range("height", height.0, height.1)?;
        Ok(Self { cone, height })
    }

    /// The underlying cone.
    #[must_use]
    pub const fn cone(&self) -> Cone {
        self.cone
    }

    /// The height at which the radius vanishes: the apex.
    #[must_use]
    pub fn apex_height(&self) -> f64 {
        -self.cone.reference_radius() / self.cone.half_angle().tan()
    }
}

impl SphereSurface {
    /// A whole sphere.
    #[must_use]
    pub const fn new(sphere: Sphere) -> Self {
        Self { sphere }
    }

    /// The underlying sphere.
    #[must_use]
    pub const fn sphere(&self) -> Sphere {
        self.sphere
    }
}

impl TorusSurface {
    /// A whole torus.
    #[must_use]
    pub const fn new(torus: Torus) -> Self {
        Self { torus }
    }

    /// The underlying torus.
    #[must_use]
    pub const fn torus(&self) -> Torus {
        self.torus
    }
}

impl BSplineSurface {
    /// A polynomial patch.
    ///
    /// # Errors
    ///
    /// [`OgeomError::Dimension`](ogeom_core::OgeomError::Dimension) on a shape mismatch.
    pub fn new(
        u_knots: KnotVector,
        v_knots: KnotVector,
        grid: &ControlGrid<Point>,
        tol: Tolerances,
    ) -> OgeomResult<Self> {
        let weighted = ControlGrid::new(
            grid.points()
                .iter()
                .map(|p| Weighted::new(*p, 1.0, tol))
                .collect::<OgeomResult<Vec<_>>>()?,
            grid.u_count(),
            grid.v_count(),
        )?;
        Self::rational(u_knots, v_knots, weighted)
    }

    /// A rational patch.
    ///
    /// # Errors
    ///
    /// [`OgeomError::Dimension`](ogeom_core::OgeomError::Dimension) on a shape mismatch.
    pub fn rational(
        u_knots: KnotVector,
        v_knots: KnotVector,
        grid: ControlGrid<Weighted<Point>>,
    ) -> OgeomResult<Self> {
        if grid.u_count() != u_knots.control_point_count()
            || grid.v_count() != v_knots.control_point_count()
        {
            ogeom_bail!(
                Dimension,
                "knot vectors describe a {}x{} grid, got {}x{}",
                u_knots.control_point_count(),
                v_knots.control_point_count(),
                grid.u_count(),
                grid.v_count()
            );
        }
        let first = grid.points()[0].weight;
        let rational = grid
            .points()
            .iter()
            .any(|w| (w.weight - first).abs() > 1e-12 * first.abs());
        let closed = (
            Self::net_closed_u(&grid, Tolerances::millimetres()),
            Self::net_closed_v(&grid, Tolerances::millimetres()),
        );
        Ok(Self {
            u_knots,
            v_knots,
            grid,
            rational,
            closed,
        })
    }

    /// Whether the net's first and last columns coincide, within `tol`.
    fn net_closed_u(grid: &ControlGrid<Weighted<Point>>, tol: Tolerances) -> bool {
        let last = grid.u_count() - 1;
        (0..grid.v_count()).all(|j| match (grid.get(0, j), grid.get(last, j)) {
            (Some(a), Some(b)) => a.point().is_equal(b.point(), tol),
            _ => false,
        })
    }

    /// Whether the net's first and last rows coincide, within `tol`.
    fn net_closed_v(grid: &ControlGrid<Weighted<Point>>, tol: Tolerances) -> bool {
        let last = grid.v_count() - 1;
        (0..grid.u_count()).all(|i| match (grid.get(i, 0), grid.get(i, last)) {
            (Some(a), Some(b)) => a.point().is_equal(b.point(), tol),
            _ => false,
        })
    }

    /// This patch continued past one of its four sides by about `length`
    /// in space: every column of the control net continued along `u` (or
    /// every row along `v`), as [`BSplineCurve::extended`] continues a
    /// curve, over one shared span so the net stays a grid. The span is the
    /// length over the mean speed along that side, so the continuation
    /// reaches the length where the side runs at its mean speed and less
    /// where the surface stretches faster. The original patch keeps its
    /// parameters. The domain grows at the side continued.
    ///
    /// # Errors
    ///
    /// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if the
    /// side stands still, or the length is not positive; as
    /// [`ogeom_math::bspline::extend`].
    pub fn extended(
        &self,
        along_u: bool,
        at_end: bool,
        length: f64,
        continuity: usize,
        tol: Tolerances,
    ) -> OgeomResult<Self> {
        if !along_u {
            let turned = Self::rational(
                self.v_knots.clone(),
                self.u_knots.clone(),
                self.grid.transposed(),
            )?;
            let longer = turned.extended(true, at_end, length, continuity, tol)?;
            return Self::rational(
                longer.v_knots.clone(),
                longer.u_knots.clone(),
                longer.grid.transposed(),
            );
        }
        if !(length > 0.0 && length.is_finite()) {
            ogeom_bail!(
                Construction,
                "an extension needs a positive length; got {length}"
            );
        }
        use crate::traits::Surface as _;
        let ((ua, ub), (va, vb)) = self.domain();
        let u = if at_end { ub } else { ua };
        let mut speed = 0.0;
        const STATIONS: usize = 9;
        for k in 0..STATIONS {
            #[allow(clippy::cast_precision_loss)]
            let v = va + (vb - va) * (k as f64 + 0.5) / STATIONS as f64;
            speed += self.d1_at(u, v, tol)?.0.magnitude();
        }
        #[allow(clippy::cast_precision_loss)]
        let speed = speed / STATIONS as f64;
        if speed <= tol.confusion() {
            ogeom_bail!(
                Construction,
                "the surface stands still along that side; there is no \
                 direction to continue in"
            );
        }
        let span = length / speed;
        let (nu, nv) = (self.grid.u_count(), self.grid.v_count());
        let mut columns: Vec<Vec<Weighted<Point>>> = Vec::with_capacity(nv);
        let mut knots = None;
        for j in 0..nv {
            let column: Vec<Weighted<Point>> = (0..nu)
                .map(|i| self.grid.get(i, j).unwrap_or_else(|| self.grid.points()[0]))
                .collect();
            let (longer_knots, longer) =
                ogeom_math::bspline::extend(&self.u_knots, &column, at_end, span, continuity, tol)?;
            knots.get_or_insert(longer_knots);
            columns.push(longer);
        }
        let Some(u_knots) = knots else {
            ogeom_bail!(Construction, "a patch with no columns cannot be continued");
        };
        let longer_nu = columns[0].len();
        let mut points = Vec::with_capacity(longer_nu * nv);
        for i in 0..longer_nu {
            for column in &columns {
                points.push(column[i]);
            }
        }
        Self::rational(
            u_knots,
            self.v_knots.clone(),
            ControlGrid::new(points, longer_nu, nv)?,
        )
    }

    /// The `u = at` iso-curve: a B-spline over the `v` knots whose controls
    /// are the control columns blended by the `u` basis at `at`, weights
    /// and all: exactly the curve the surface traces up that column.
    ///
    /// # Errors
    ///
    /// [`OgeomError::Domain`](ogeom_core::OgeomError::Domain) if `at` is
    /// outside the `u` domain.
    pub fn iso_u_curve(&self, at: f64, tol: Tolerances) -> OgeomResult<BSplineCurve> {
        use ogeom_math::Blend as _;
        let span = self.u_knots.span(at, tol)?;
        let basis = self.u_knots.basis(span, at);
        let p = self.u_knots.degree();
        let (k, l) = (self.grid.u_count(), self.grid.v_count());
        let mut control: Vec<Weighted<Point>> = Vec::with_capacity(l);
        for j in 0..l {
            let mut acc = Weighted::<Point>::zero();
            for (b, i) in basis.iter().zip(span - p..=span) {
                if let Some(w) = self.grid.get(i.min(k - 1), j) {
                    acc = acc.add(w.scale(*b));
                }
            }
            control.push(acc);
        }
        BSplineCurve::rational(self.v_knots.clone(), control)
    }

    /// The `v = at` iso-curve, as [`BSplineSurface::iso_u_curve`] the other
    /// way round.
    ///
    /// # Errors
    ///
    /// As [`BSplineSurface::iso_u_curve`].
    pub fn iso_v_curve(&self, at: f64, tol: Tolerances) -> OgeomResult<BSplineCurve> {
        use ogeom_math::Blend as _;
        let span = self.v_knots.span(at, tol)?;
        let basis = self.v_knots.basis(span, at);
        let q = self.v_knots.degree();
        let (k, l) = (self.grid.u_count(), self.grid.v_count());
        let mut control: Vec<Weighted<Point>> = Vec::with_capacity(k);
        for i in 0..k {
            let mut acc = Weighted::<Point>::zero();
            for (b, j) in basis.iter().zip(span - q..=span) {
                if let Some(w) = self.grid.get(i, j.min(l - 1)) {
                    acc = acc.add(w.scale(*b));
                }
            }
            control.push(acc);
        }
        BSplineCurve::rational(self.u_knots.clone(), control)
    }

    /// The patch of this surface over `u` by `v`, exactly and keeping its
    /// parameters: the patch at `(u, v)` is this surface at `(u, v)`.
    ///
    /// Each row of the control grid is cut along `v` as
    /// [`BSplineCurve::segment`] cuts a curve, then each column of the
    /// result along `u`. Where the rows (or columns) would not all come out
    /// on one knot vector, because an end just short of a knot is
    /// continued over its gap in some and not in others, every one of them
    /// keeps its narrow span instead, which depends on the knot vector and
    /// the range alone.
    ///
    /// # Errors
    ///
    /// [`OgeomError::Domain`](ogeom_core::OgeomError::Domain) if either range
    /// is empty or leaves the domain.
    pub fn segment(&self, u: (f64, f64), v: (f64, f64), tol: Tolerances) -> OgeomResult<Self> {
        let (nu, nv) = (self.grid.u_count(), self.grid.v_count());
        let points = self.grid.points();
        let rows: Vec<Vec<Weighted<Point>>> = (0..nu)
            .map(|i| points[i * nv..(i + 1) * nv].to_vec())
            .collect();
        let (v_knots, rows) = alike(&self.v_knots, rows, v, tol)?;
        let mv = v_knots.control_point_count();
        let columns: Vec<Vec<Weighted<Point>>> = (0..mv)
            .map(|j| rows.iter().map(|r| r[j]).collect())
            .collect();
        let (u_knots, columns) = alike(&self.u_knots, columns, u, tol)?;
        let mu = u_knots.control_point_count();
        let net: Vec<Weighted<Point>> = (0..mu)
            .flat_map(|i| columns.iter().map(move |c| c[i]))
            .collect();
        Self::rational(u_knots, v_knots, ControlGrid::new(net, mu, mv)?)
    }

    /// The `u` knot vector.
    #[must_use]
    pub const fn u_knots(&self) -> &KnotVector {
        &self.u_knots
    }

    /// The `v` knot vector.
    #[must_use]
    pub const fn v_knots(&self) -> &KnotVector {
        &self.v_knots
    }

    /// The control grid.
    #[must_use]
    pub const fn grid(&self) -> &ControlGrid<Weighted<Point>> {
        &self.grid
    }

    /// Whether the weights differ, so the patch is genuinely rational.
    #[must_use]
    pub const fn is_rational(&self) -> bool {
        self.rational
    }
}

/// Each of `curves`, the controls of splines over `knots`, cut to `range`
/// on one knot vector: as [`BSplineCurve::segment`] cuts each, where that
/// gives them all the same knots, else each with its narrow end spans
/// kept.
///
/// # Errors
///
/// As [`BSplineCurve::segment`];
/// [`OgeomError::Numeric`](ogeom_core::OgeomError::Numeric) if the pieces
/// still disagree on their knots.
fn alike(
    knots: &KnotVector,
    curves: Vec<Vec<Weighted<Point>>>,
    range: (f64, f64),
    tol: Tolerances,
) -> OgeomResult<(KnotVector, Vec<Vec<Weighted<Point>>>)> {
    let cut = |continue_gaps: bool| -> OgeomResult<Vec<BSplineCurve>> {
        curves
            .iter()
            .map(|c| {
                BSplineCurve::rational(knots.clone(), c.clone())?.segment_as(
                    range,
                    continue_gaps,
                    tol,
                )
            })
            .collect()
    };
    let same = |pieces: &[BSplineCurve]| pieces.windows(2).all(|w| w[0].knots() == w[1].knots());
    let mut pieces = cut(true)?;
    if !same(&pieces) {
        pieces = cut(false)?;
    }
    let Some(first) = pieces.first() else {
        ogeom_bail!(Construction, "a patch with no control rows");
    };
    if !same(&pieces) {
        ogeom_bail!(Numeric, "the rows of a patch cut to different knots");
    }
    let knots = first.knots().clone();
    Ok((
        knots,
        pieces
            .into_iter()
            .map(|p| p.control_points().to_vec())
            .collect(),
    ))
}

impl RevolutionSurface {
    /// Revolve `curve` about `axis` through `angle` radians.
    ///
    /// # Errors
    ///
    /// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if the angle
    /// is not finite and positive, or exceeds a full turn.
    pub fn new(curve: Curve, axis: Axis, angle: f64) -> OgeomResult<Self> {
        if !angle.is_finite() || angle <= 0.0 || angle > TAU + 1e-12 {
            ogeom_bail!(
                Construction,
                "revolution angle {angle} must be in (0, 2*pi]"
            );
        }
        Ok(Self {
            curve,
            axis,
            angle: (0.0, angle.min(TAU)),
        })
    }

    /// Revolve `curve` about `axis` over the angles `range`, which may
    /// start anywhere: the point at angle `u` is the curve turned by `u`, as
    /// for [`RevolutionSurface::new`], so a wider range sweeps the same
    /// surface further either way, its parameters kept.
    ///
    /// # Errors
    ///
    /// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if the range
    /// is not finite, empty, or spans more than a full turn.
    pub fn over(curve: Curve, axis: Axis, range: (f64, f64)) -> OgeomResult<Self> {
        let (a0, a1) = range;
        let sweep = a1 - a0;
        if !a0.is_finite() || !a1.is_finite() || sweep <= 0.0 || sweep > TAU + 1e-12 {
            ogeom_bail!(
                Construction,
                "revolution range [{a0}, {a1}] must sweep (0, 2*pi]"
            );
        }
        Ok(Self {
            curve,
            axis,
            angle: (a0, a0 + sweep.min(TAU)),
        })
    }

    /// The generating curve.
    #[must_use]
    pub const fn curve(&self) -> &Curve {
        &self.curve
    }

    /// The axis of revolution.
    #[must_use]
    pub const fn axis(&self) -> Axis {
        self.axis
    }
}

impl ExtrusionSurface {
    /// Sweep `curve` along `direction` over `[0, distance]`.
    ///
    /// # Errors
    ///
    /// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if `distance`
    /// is not finite and positive.
    pub fn new(curve: Curve, direction: Direction, distance: f64) -> OgeomResult<Self> {
        if !distance.is_finite() || distance <= 0.0 {
            ogeom_bail!(
                Construction,
                "extrusion distance {distance} must be positive"
            );
        }
        Ok(Self {
            curve,
            direction,
            extent: (0.0, distance),
        })
    }

    /// Sweep `curve` along `direction` over an explicit window of the
    /// sweep parameter: a file's extrusion, unbounded either way, is
    /// given the window its faces reach.
    ///
    /// # Errors
    ///
    /// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if
    /// the window is not finite and increasing.
    pub fn over(curve: Curve, direction: Direction, extent: (f64, f64)) -> OgeomResult<Self> {
        if !extent.0.is_finite() || !extent.1.is_finite() || extent.1 <= extent.0 {
            ogeom_bail!(
                Construction,
                "extrusion window {extent:?} must be finite and increasing"
            );
        }
        Ok(Self {
            curve,
            direction,
            extent,
        })
    }

    /// The generating curve.
    #[must_use]
    pub const fn curve(&self) -> &Curve {
        &self.curve
    }

    /// The sweep direction.
    #[must_use]
    pub const fn direction(&self) -> Direction {
        self.direction
    }
}

impl TrimmedSurface {
    /// Restrict `basis` to a sub-rectangle.
    ///
    /// # Errors
    ///
    /// [`OgeomError::Domain`](ogeom_core::OgeomError::Domain) if either range is empty
    /// or leaves the basis surface's domain in a non-periodic direction.
    pub fn new(
        basis: SurfaceGeometry,
        u: (f64, f64),
        v: (f64, f64),
        tol: Tolerances,
    ) -> OgeomResult<Self> {
        check_range("u", u.0, u.1)?;
        check_range("v", v.0, v.1)?;
        let ((ua, ub), (va, vb)) = basis.domain();
        let eps = tol.parametric();
        if !basis.is_periodic_u() && (u.0 < ua - eps || u.1 > ub + eps) {
            ogeom_bail!(Domain, "u range [{}, {}] leaves [{ua}, {ub}]", u.0, u.1);
        }
        if !basis.is_periodic_v() && (v.0 < va - eps || v.1 > vb + eps) {
            ogeom_bail!(Domain, "v range [{}, {}] leaves [{va}, {vb}]", v.0, v.1);
        }
        Ok(Self {
            basis,
            domain: (u, v),
        })
    }

    /// The surface being trimmed.
    #[must_use]
    pub const fn basis(&self) -> &SurfaceGeometry {
        &self.basis
    }
}

/// The height of `cone`'s apex: `r(v) = R + v tan α = tan α (v - apex)`.
fn cone_apex(cone: ogeom_math::Cone) -> f64 {
    -cone.reference_radius() / cone.half_angle().tan()
}

/// Whether the height `v` of `cone` is at its apex to the confusion,
/// measured along the surface, `|v - apex| <= confusion · |cos α|`, with
/// the rounding of the apex's own height.
fn at_apex(cone: ogeom_math::Cone, v: f64, tol: Tolerances) -> bool {
    let apex = cone_apex(cone);
    let rounding = 4.0 * f64::EPSILON * (v.abs() + apex.abs());
    (v - apex).abs() <= tol.confusion().mul_add(cone.half_angle().cos(), rounding)
}

/// The nappe of `cone` a face stands on, `1` where its signed radius is
/// positive and `-1` past the apex, read off `extent` (the heights of the
/// chart's `v` the face reaches) or, without one, off the window, and the
/// window kept to that nappe, apex included. A height within the
/// confusion of the apex along the surface, `|v - apex| <= confusion ·
/// |cos α|` with the rounding of the apex's own height, is at the apex,
/// whose points are the apex to the model's tolerance. `None` where the
/// extent reaches past the apex both ways, where it is the apex alone, or
/// where the window holds nothing of its nappe.
fn cone_nappe(
    cone: &ConeSurface,
    extent: Option<(f64, f64)>,
    tol: Tolerances,
) -> Option<(f64, (f64, f64))> {
    let shape = cone.cone();
    let (v0, v1) = cone.domain().1;
    let (e0, e1) = extent.unwrap_or((v0, v1));
    let tan = shape.half_angle().tan();
    let apex = cone_apex(shape);
    let side = |v: f64| {
        if at_apex(shape, v, tol) {
            0.0
        } else {
            (tan * (v - apex)).signum()
        }
    };
    let (s0, s1) = (side(e0), side(e1));
    if s0 * s1 < 0.0 || s0 + s1 == 0.0 {
        return None;
    }
    let nappe = (s0 + s1).signum();
    // The nappe lies above the apex where the radius grows with height.
    let window = if nappe * tan > 0.0 {
        (v0.max(apex), v1)
    } else {
        (v0, v1.min(apex))
    };
    (window.0 < window.1).then_some((nappe, window))
}

impl OffsetSurface {
    /// Offset `basis` by a signed `distance` along its own normal.
    ///
    /// # Errors
    ///
    /// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if the
    /// distance is not finite and non-zero.
    pub fn new(basis: SurfaceGeometry, distance: f64) -> OgeomResult<Self> {
        if !distance.is_finite() || distance == 0.0 {
            ogeom_bail!(
                Construction,
                "an offset of {distance} is not a displacement"
            );
        }
        Ok(Self {
            basis,
            distance,
            spelling: std::sync::OnceLock::new(),
        })
    }

    /// The surface being offset.
    #[must_use]
    pub const fn basis(&self) -> &SurfaceGeometry {
        &self.basis
    }

    /// The signed displacement along the basis normal.
    #[must_use]
    pub const fn distance(&self) -> f64 {
        self.distance
    }

    /// The offset as the analytic surface it is, chart for chart, where the
    /// basis is one: a plane moved along its normal, a drum, ball or ring's
    /// tube grown or shrunk, a cone's reference radius changed by
    /// `d cos α` and its frame moved along the axis by `d sin α`, a revolved
    /// circle in a plane through its axis revolved again with its radius
    /// grown or shrunk, an offset of a trim as the trim of its basis's
    /// spelling over the trim's window, and an offset of an offset spelled
    /// so. The offset
    /// at `(u, v)` is `B + d n` with `n` the unit `Su x Sv`, so which way it
    /// grows is read off the basis's frame and the sign of its radius over
    /// its window, never off a sampled point.
    ///
    /// `None` where no analytic surface is that offset at every parameter of
    /// the window: where the normal turns over inside it (a cone's window
    /// passing its apex, a ring whose tube crosses its axis, a revolved
    /// circle crossing the axis), where the radius would pass through zero,
    /// and for any other basis. A cone's window wholly past its apex is
    /// spelled, the far nappe's radius shrinking where the near one's grows.
    /// A cone's window end within the confusion of its apex, measured along
    /// the surface, is at the apex: the basis's points there are the apex
    /// to the model's tolerance, and the offset there is read as the limit
    /// from the rest of the window. The spelled cone's window stops at the
    /// apex. Where a cone's window spans its apex but a face on it stays on
    /// one nappe, [`Self::analytic_over`] spells it over the face's extent.
    ///
    /// # Errors
    ///
    /// As the analytic constructors.
    pub fn analytic(&self, tol: Tolerances) -> OgeomResult<Option<SurfaceGeometry>> {
        Ok(self.spelling(tol)?.map(std::borrow::Cow::into_owned))
    }

    /// [`Self::analytic`] for the part of the window a face covers, the
    /// heights `extent` of the chart's `v` its trims reach: where the basis
    /// is a cone, or a trim or an offset of one, the nappe is the one the
    /// extent lies on, read as `analytic` reads a window's ends, and the
    /// spelling's window is the basis's window on that nappe, apex
    /// included. `None` where the extent reaches both nappes. For any other
    /// basis the extent says nothing, and this is `analytic`.
    ///
    /// # Errors
    ///
    /// As [`Self::analytic`].
    pub fn analytic_over(
        &self,
        extent: (f64, f64),
        tol: Tolerances,
    ) -> OgeomResult<Option<SurfaceGeometry>> {
        if !extent.0.is_finite() || !extent.1.is_finite() || extent.0 > extent.1 {
            return Ok(None);
        }
        self.spell_within(Some(extent), tol)
    }

    /// [`Self::analytic`], read once per surface at the tolerances first
    /// asked for and borrowed from then on.
    fn spelling(
        &self,
        tol: Tolerances,
    ) -> OgeomResult<Option<std::borrow::Cow<'_, SurfaceGeometry>>> {
        use std::borrow::Cow;
        if self.spelling.get().is_none() {
            let spelled = self.spell(tol)?;
            // Another thread may have read it first, at the same or other
            // tolerances: either way the stored value stands.
            let _ = self.spelling.set(Box::new((tol, spelled)));
        }
        match self.spelling.get() {
            Some(known) if known.0 == tol => Ok(known.1.as_ref().map(Cow::Borrowed)),
            _ => Ok(self.spell(tol)?.map(Cow::Owned)),
        }
    }

    /// The analytic spelling, worked out afresh ([`Self::analytic`]).
    fn spell(&self, tol: Tolerances) -> OgeomResult<Option<SurfaceGeometry>> {
        self.spell_within(None, tol)
    }

    /// The analytic spelling over the window, a cone's nappe read off
    /// `extent` where one is given and off the window where not
    /// ([`Self::analytic_over`]).
    fn spell_within(
        &self,
        extent: Option<(f64, f64)>,
        tol: Tolerances,
    ) -> OgeomResult<Option<SurfaceGeometry>> {
        let d = self.distance;
        // An offset of an offset spelled analytically is the offset of
        // that spelling: the two are one surface, chart for chart.
        if let SurfaceGeometry::Offset(inner) = &self.basis {
            let spelled = match extent {
                None => inner.spelling(tol)?.map(std::borrow::Cow::into_owned),
                Some(_) => inner.spell_within(extent, tol)?,
            };
            return match spelled {
                Some(spelled) => OffsetSurface::new(spelled, d)?.spell_within(extent, tol),
                None => Ok(None),
            };
        }
        // `x × y = hand · z`: a left-handed frame turns every elementary
        // surface's normal over.
        let hand = |frame: &ogeom_math::Frame| match frame.handedness() {
            ogeom_math::Handedness::Right => 1.0,
            ogeom_math::Handedness::Left => -1.0,
        };
        Ok(match &self.basis {
            SurfaceGeometry::Plane(p) => {
                // `Su x Sv = x × y`: the plane's own frame moved along it,
                // of whichever hand it is.
                let frame = p.plane().frame();
                let normal = frame.z().vector() * hand(&frame);
                let moved = ogeom_math::Frame::from_axes(
                    frame.origin() + normal * d,
                    frame.x(),
                    frame.y(),
                    frame.z(),
                    tol,
                )?;
                let (u, v) = p.domain();
                Some(PlaneSurface::over(ogeom_math::Plane::new(moved), u, v)?.into())
            }
            SurfaceGeometry::Cylinder(c) => {
                // `Su x Sv = R · hand · e(u)`, `e` the chart's radial.
                let cylinder = c.cylinder();
                let frame = cylinder.frame();
                let radius = cylinder.radius() + hand(&frame) * d;
                if radius <= tol.confusion() {
                    return Ok(None);
                }
                Some(
                    CylinderSurface::new(
                        ogeom_math::Cylinder::new(frame, radius, tol)?,
                        c.domain().1,
                    )?
                    .into(),
                )
            }
            SurfaceGeometry::Cone(c) => {
                // `Su x Sv = r(v) · hand · (e(u) - tan α z)` with `r(v)` the
                // signed radius, negative past the apex: the unit normal is
                // `s (cos α e - sin α z)` with `s = hand · sign r`, so the
                // offset is `(r + s d cos α) e + (v - s d sin α) z`, a cone
                // over the same chart while `s` holds over the window.
                let cone = c.cone();
                let frame = cone.frame();
                let Some((nappe, (v0, v1))) = cone_nappe(c, extent, tol) else {
                    return Ok(None);
                };
                let s = hand(&frame) * nappe;
                let (sin, cos) = cone.half_angle().sin_cos();
                let radius = (s * d).mul_add(cos, cone.reference_radius());
                if radius < 0.0 {
                    return Ok(None);
                }
                let raised = ogeom_math::Frame::from_axes(
                    frame.origin() - frame.z().vector() * (s * d * sin),
                    frame.x(),
                    frame.y(),
                    frame.z(),
                    tol,
                )?;
                Some(
                    ConeSurface::new(
                        ogeom_math::Cone::new(raised, radius, cone.half_angle(), tol)?,
                        (v0, v1),
                    )?
                    .into(),
                )
            }
            SurfaceGeometry::Sphere(s) => {
                // `Su x Sv = hand · R² cos v · (the outward radial)`, and
                // `cos v >= 0` over the latitudes.
                let sphere = s.sphere();
                let radius = sphere.radius() + hand(&sphere.frame()) * d;
                if radius <= tol.confusion() {
                    return Ok(None);
                }
                Some(
                    SphereSurface::new(ogeom_math::Sphere::new(sphere.frame(), radius, tol)?)
                        .into(),
                )
            }
            SurfaceGeometry::Torus(t) => {
                // `Su x Sv = hand · ρ r · (cos v e + sin v z)` with
                // `ρ = R + r cos v` the distance from the axis, signed: over
                // the whole tube it keeps its sign only where the tube
                // stays off the axis, `R >= r`.
                let torus = t.torus();
                let frame = torus.frame();
                let (major, minor) = (torus.major_radius(), torus.minor_radius());
                if major < minor {
                    return Ok(None);
                }
                let minor = minor + hand(&frame) * d;
                if minor <= tol.confusion() {
                    return Ok(None);
                }
                Some(TorusSurface::new(ogeom_math::Torus::new(frame, major, minor, tol)?).into())
            }
            SurfaceGeometry::Revolution(r) => self.revolved_circle_offset(r, tol)?,
            SurfaceGeometry::Trimmed(t) => {
                // The offset of a trim is the trim of the basis's offset
                // over the same window, spelled where that offset is over
                // the window: a cone's read over the trim's heights alone,
                // and the trim kept to the spelled cone's nappe.
                let (u, v) = t.domain();
                let within: SurfaceGeometry = match t.basis() {
                    SurfaceGeometry::Cone(c) => ConeSurface::new(c.cone(), v)?.into(),
                    other => other.clone(),
                };
                match OffsetSurface::new(within, d)?.spell_within(extent, tol)? {
                    Some(spelled) => {
                        let v = match &spelled {
                            SurfaceGeometry::Cone(c) => c.domain().1,
                            _ => v,
                        };
                        TrimmedSurface::new(spelled, u, v, tol).ok().map(Into::into)
                    }
                    None => None,
                }
            }
            _ => None,
        })
    }

    /// The offset of a revolution whose profile is a circle in a plane
    /// through the axis, where that circle stays on one side of the axis:
    /// each meridian's normal is then its circle's radius, the same way
    /// round all along, so the offset is the concentric circle revolved
    /// over the same angle, and each `(u, v)` names the offset of the point
    /// it names on the basis. `None` for any other profile, for a circle
    /// crossing the axis (its normal turns over there), or where the radius
    /// would pass through zero.
    fn revolved_circle_offset(
        &self,
        r: &RevolutionSurface,
        tol: Tolerances,
    ) -> OgeomResult<Option<SurfaceGeometry>> {
        let Curve::Circle(profile) = r.curve() else {
            return Ok(None);
        };
        // Running forward, the same point at every parameter.
        let circle = profile.forward(tol)?.circle();
        let frame = circle.frame();
        let axis = r.axis();
        let (x, y, z) = (frame.x().vector(), frame.y().vector(), frame.z().vector());
        let along = axis.direction.vector();
        // The profile's plane holds the axis: its normal is square to the
        // axis and the axis's point lies in it.
        if z.dot(along).abs() > tol.angular()
            || (axis.location - frame.origin()).dot(z).abs() > tol.confusion()
        {
            return Ok(None);
        }
        // At `u = 0`, `Su x Sv = (a × (C - A)) × C' = q (z × C')` with
        // `q = (a × (C - A)) · z` the profile point's signed distance from
        // the axis, and `z × C'` the circle's radius times `k` and its
        // speed, `k = (z × y) · x` the same at every point of a circle
        // running forward. Over the circle `q` is `q0` plus at most
        // `reach`, so it keeps its sign where `|q0| >= reach`.
        let q0 = along.cross(frame.origin() - axis.location).dot(z);
        let reach = circle.radius() * along.cross(x).dot(z).hypot(along.cross(y).dot(z));
        if q0.abs() < reach || q0 == 0.0 {
            return Ok(None);
        }
        let k = z.cross(y).dot(x).signum();
        let radius = (q0.signum() * k * self.distance) + circle.radius();
        if radius <= tol.confusion() {
            return Ok(None);
        }
        let curve = CircleCurve::new(ogeom_math::Circle::new(frame, radius, tol)?);
        let angle = r.domain().0;
        Ok(Some(
            RevolutionSurface::over(curve.into(), axis, angle)?.into(),
        ))
    }

    /// The analytic spelling where the offset at height `v` is read as it:
    /// throughout for an offset whose basis is itself an offset, and, for
    /// an offset of a cone or of a trim of one, at a height outside the
    /// spelling's window that is at the apex to the confusion
    /// ([`Self::analytic`]), where the basis's normal is the other nappe's.
    /// Borrowed from the one read for this surface, with the height to read
    /// it at: on the sliver, the window's end at the apex, the same point
    /// to the confusion.
    fn read_as_spelling(
        &self,
        v: f64,
        tol: Tolerances,
    ) -> Option<(std::borrow::Cow<'_, SurfaceGeometry>, f64)> {
        let cone = match &self.basis {
            SurfaceGeometry::Offset(_) => return self.spelling(tol).ok().flatten().map(|s| (s, v)),
            SurfaceGeometry::Cone(c) => c.cone(),
            SurfaceGeometry::Trimmed(t) => match t.basis() {
                SurfaceGeometry::Cone(c) => c.cone(),
                _ => return None,
            },
            _ => return None,
        };
        let spelled = self.spelling(tol).ok().flatten()?;
        let (w0, w1) = spelled.domain().1;
        ((v < w0 || v > w1) && at_apex(cone, v, tol)).then(|| (spelled, v.clamp(w0, w1)))
    }

    /// The point by the basis's normal, where the basis has one.
    fn direct_point_at(&self, u: f64, v: f64, tol: Tolerances) -> OgeomResult<Point> {
        let base = self.basis.point_at(u, v, tol)?;
        let normal = self.basis.normal_at(u, v, tol)?;
        Ok(base + normal.vector() * self.distance)
    }

    /// The first derivatives by the basis's normal, where it has one.
    fn direct_d1_at(&self, u: f64, v: f64, tol: Tolerances) -> OgeomResult<(Vector, Vector)> {
        // Differentiate S + d·c/|c| with c = Su x Sv: the unit normal's
        // derivative is the tangential projection of c's derivative, scaled
        // by the magnitude, exact from the basis's first and second
        // derivatives.
        let (su, sv) = self.basis.d1_at(u, v, tol)?;
        let (suu, suv, svv) = self.basis.d2_at(u, v, tol)?;
        let c = su.cross(sv);
        let m = c.magnitude();
        let scale = su.magnitude().max(sv.magnitude());
        if m <= tol.angular() * scale * scale {
            ogeom_bail!(
                Construction,
                "the basis is degenerate at ({u}, {v}); the offset has no tangent plane there"
            );
        }
        let n = c / m;
        let cu = suu.cross(sv) + su.cross(suv);
        let cv = suv.cross(sv) + su.cross(svv);
        let nu = (cu - n * n.dot(cu)) / m;
        let nv = (cv - n * n.dot(cv)) / m;
        Ok((su + nu * self.distance, sv + nv * self.distance))
    }

    /// The second derivatives by the basis's normal, where it has one.
    fn direct_d2_at(
        &self,
        u: f64,
        v: f64,
        tol: Tolerances,
    ) -> OgeomResult<(Vector, Vector, Vector)> {
        // Differentiate the unit normal n = c/m, m = |c|, twice: m n = c
        // gives n_x = (c_x - m_x n)/m with m_x = n.c_x, and once more
        // n_xy = (c_xy - m_xy n - m_x n_y - m_y n_x)/m with
        // m_xy = n_y.c_x + n.c_xy, each c derivative a sum of crossed
        // basis partials up to the third.
        // An offset basis is read as the surface it spells throughout, as
        // its third partials are.
        let spelled = match &self.basis {
            SurfaceGeometry::Offset(o) => o.spelling(tol)?,
            _ => None,
        };
        let basis: &SurfaceGeometry = spelled.as_deref().unwrap_or(&self.basis);
        // A spline's partials and their rounding come from one table.
        let (partials, loses) = if let SurfaceGeometry::BSpline(b) = basis {
            let (u, v) = basis.normalize_parameters(u, v, tol)?;
            let (table, loses) = spline_partials(b, u, v, tol)?;
            let at = |k: usize, l: usize| table[k][l] - Point::ORIGIN;
            let partials = [
                at(1, 0),
                at(0, 1),
                at(2, 0),
                at(1, 1),
                at(0, 2),
                at(3, 0),
                at(2, 1),
                at(1, 2),
                at(0, 3),
            ];
            (partials, loses)
        } else {
            let [suuu, suuv, suvv, svvv] = third_partials(basis, u, v, tol)?;
            let (su, sv) = basis.d1_at(u, v, tol)?;
            let (suu, suv, svv) = basis.d2_at(u, v, tol)?;
            let partials = [su, sv, suu, suv, svv, suuu, suuv, suvv, svvv];
            (partials, partial_rounding(basis, u, v, tol)?)
        };
        let [su, sv, suu, suv, svv, suuu, suuv, suvv, svvv] = partials;
        let c = su.cross(sv);
        let m = c.magnitude();
        let scale = su.magnitude().max(sv.magnitude());
        if m <= tol.angular() * scale * scale {
            ogeom_bail!(
                Construction,
                "the basis is degenerate at ({u}, {v}); the offset has no tangent plane there"
            );
        }
        let n = c / m;
        let cu = suu.cross(sv) + su.cross(suv);
        let cv = suv.cross(sv) + su.cross(svv);
        let cuu = suuu.cross(sv) + suu.cross(suv) * 2.0 + su.cross(suuv);
        let cuv = suuv.cross(sv) + suu.cross(svv) + su.cross(suvv);
        let cvv = suvv.cross(sv) + suv.cross(svv) * 2.0 + su.cross(svvv);
        let (mu, mv) = (n.dot(cu), n.dot(cv));
        let nu = (cu - n * mu) / m;
        let nv = (cv - n * mv) / m;
        let muu = nu.dot(cu) + n.dot(cuu);
        let muv = nv.dot(cu) + n.dot(cuv);
        let mvv = nv.dot(cv) + n.dot(cvv);
        let nuu = (cuu - n * muu - nu * (2.0 * mu)) / m;
        let nuv = (cuv - n * muv - nu * mv - nv * mu) / m;
        let nvv = (cvv - n * mvv - nv * (2.0 * mv)) / m;
        let d = self.distance;

        // Given only where the rounding bound stays within budget of the
        // result's scale: the basis's second partials and the distance
        // times the normal's. Each partial rounds to a few units of its own
        // size and what its kind and placement lose past that.
        use crate::rounding::{BUDGET, First, PARTIAL, Second, product, unit_second};
        let size = Vector::magnitude;
        let own = |k: usize, l: usize, x: Vector| PARTIAL.mul_add(size(x), loses[k][l]);
        let (a, b) = (size(su), size(sv));
        let (ea, eb) = (own(1, 0, su), own(0, 1, sv));
        let (euu, euv, evv) = (own(2, 0, suu), own(1, 1, suv), own(0, 2, svv));
        let (euuu, euuv, euvv, evvv) = (
            own(3, 0, suuu),
            own(2, 1, suuv),
            own(1, 2, suvv),
            own(0, 3, svvv),
        );
        let (auu, auv, avv) = (size(suu), size(suv), size(svv));
        let error = product(ea, a, eb, b);
        let first = |c: Vector, error: f64, m: f64, n: Vector| First {
            c: size(c),
            error,
            m: m.abs(),
            n: size(n),
        };
        let fu = first(
            cu,
            product(euu, auu, eb, b) + product(ea, a, euv, auv),
            mu,
            nu,
        );
        let fv = first(
            cv,
            product(euv, auv, eb, b) + product(ea, a, evv, avv),
            mv,
            nv,
        );
        let second = |c: Vector, error: f64, m: f64, n: Vector| Second {
            c: size(c),
            error,
            m: m.abs(),
            n: size(n),
        };
        let guu = second(
            cuu,
            product(euuu, size(suuu), eb, b)
                + 2.0 * product(euu, auu, euv, auv)
                + product(ea, a, euuv, size(suuv)),
            muu,
            nuu,
        );
        let guv = second(
            cuv,
            product(euuv, size(suuv), eb, b)
                + product(euu, auu, evv, avv)
                + product(ea, a, euvv, size(suvv)),
            muv,
            nuv,
        );
        let gvv = second(
            cvv,
            product(euvv, size(suvv), eb, b)
                + 2.0 * product(euv, auv, evv, avv)
                + product(ea, a, evvv, size(svvv)),
            mvv,
            nvv,
        );
        let rounding = unit_second(m, error, fu, fu, guu)
            .max(unit_second(m, error, fu, fv, guv))
            .max(unit_second(m, error, fv, fv, gvv));
        let basis_scale = size(suu).max(size(suv)).max(size(svv));
        let normal_scale = size(nuu)
            .max(size(nuv))
            .max(size(nvv))
            .max(size(nu) * size(nu))
            .max(size(nv) * size(nv));
        let (u_range, v_range) = basis.domain();
        let scale = d
            .abs()
            .mul_add(normal_scale, basis_scale)
            .max(crate::rounding::own_scale(&[(a, u_range), (b, v_range)]));
        let bound = euu.max(euv).max(evv) + d.abs() * rounding;
        if bound.is_nan() || bound > BUDGET * scale {
            ogeom_bail!(
                Construction,
                "the offset's second derivative at ({u}, {v}) is not given: the basis's \
                 normal is short there against its derivatives, or the basis is \
                 evaluated far from its own size, and the rounding bound on the \
                 result, {:.1e} of its scale (its own size or the basis's speed over \
                 its parameter length, the larger), passes the budget of {BUDGET:.0e}",
                bound / scale
            );
        }
        Ok((suu + nuu * d, suv + nuv * d, svv + nvv * d))
    }
}

impl Surface for OffsetSurface {
    fn domain(&self) -> ((f64, f64), (f64, f64)) {
        self.basis.domain()
    }

    // An offset of an offset is read as the analytic surface it spells,
    // where it spells one: read directly, each level would evaluate its
    // basis's derivatives twice over. Where the basis has no normal (a
    // ball's pole, a cone's apex), or the second derivative's rounding is
    // not bounded small near one, an offset spelling an analytic surface is
    // read there as that surface too, and so is an offset of a cone on the
    // sliver of its window past the apex by no more than the confusion.
    fn point_at(&self, u: f64, v: f64, tol: Tolerances) -> OgeomResult<Point> {
        if let Some((spelled, v)) = self.read_as_spelling(v, tol) {
            return spelled.point_at(u, v, tol);
        }
        self.direct_point_at(u, v, tol)
            .or_else(|why| match self.spelling(tol) {
                Ok(Some(spelled)) => spelled.point_at(u, v, tol),
                _ => Err(why),
            })
    }

    fn d1_at(&self, u: f64, v: f64, tol: Tolerances) -> OgeomResult<(Vector, Vector)> {
        if let Some((spelled, v)) = self.read_as_spelling(v, tol) {
            return spelled.d1_at(u, v, tol);
        }
        self.direct_d1_at(u, v, tol)
            .or_else(|why| match self.spelling(tol) {
                Ok(Some(spelled)) => spelled.d1_at(u, v, tol),
                _ => Err(why),
            })
    }

    fn d2_at(&self, u: f64, v: f64, tol: Tolerances) -> OgeomResult<(Vector, Vector, Vector)> {
        if let Some((spelled, v)) = self.read_as_spelling(v, tol) {
            return spelled.d2_at(u, v, tol);
        }
        self.direct_d2_at(u, v, tol)
            .or_else(|why| match self.spelling(tol) {
                Ok(Some(spelled)) => spelled.d2_at(u, v, tol),
                _ => Err(why),
            })
    }

    fn kind(&self) -> SurfaceKind {
        SurfaceKind::Offset
    }

    fn continuity(&self) -> Continuity {
        // Offsetting spends one order of smoothness.
        match self.basis.continuity() {
            Continuity::CInfinity => Continuity::CInfinity,
            Continuity::C2 | Continuity::G2 => Continuity::C1,
            Continuity::C1 | Continuity::G1 | Continuity::C0 => Continuity::C0,
        }
    }

    fn is_closed_u(&self, tol: Tolerances) -> bool {
        self.basis.is_closed_u(tol)
    }

    fn is_closed_v(&self, tol: Tolerances) -> bool {
        self.basis.is_closed_v(tol)
    }

    fn is_periodic_u(&self) -> bool {
        self.basis.is_periodic_u()
    }

    fn is_periodic_v(&self) -> bool {
        self.basis.is_periodic_v()
    }
}

/// The third partials `[Suuu, Suuv, Suvv, Svvv]` of `surface` at `(u, v)`,
/// which an offset of it needs for its own second derivative: closed forms
/// for the elementary surfaces, the derivative table for a patch, and the
/// generating curve's third derivative for a revolution or an extrusion.
///
/// # Errors
///
/// As the surface's evaluation, and
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) for an
/// offset with no analytic spelling, whose third partials would need its
/// basis's fourth.
fn third_partials(
    surface: &SurfaceGeometry,
    u: f64,
    v: f64,
    tol: Tolerances,
) -> OgeomResult<[Vector; 4]> {
    let zero = Vector::ZERO;
    // A plane is evaluated anywhere, past its window as well.
    if let SurfaceGeometry::Plane(_) = surface {
        finite_parameters(u, v)?;
        return Ok([zero; 4]);
    }
    let (u, v) = surface.normalize_parameters(u, v, tol)?;
    // Round a frame's axis: e(u) = x cos u + y sin u and its turn e'(u).
    let round = |f: &ogeom_math::Frame| {
        let (sin, cos) = u.sin_cos();
        let (x, y) = (f.x().vector(), f.y().vector());
        (x * cos + y * sin, x * -sin + y * cos, f.z().vector())
    };
    Ok(match surface {
        SurfaceGeometry::Plane(_) => [zero; 4],
        SurfaceGeometry::Cylinder(c) => {
            let (_, turn, _) = round(&c.cylinder().frame());
            [turn * -c.cylinder().radius(), zero, zero, zero]
        }
        SurfaceGeometry::Cone(c) => {
            // r(v) e(u) + v z, the radius linear in the height.
            let cone = c.cone();
            let (out, turn, _) = round(&cone.frame());
            [
                turn * -cone.radius_at(v),
                out * -cone.half_angle().tan(),
                zero,
                zero,
            ]
        }
        SurfaceGeometry::Sphere(s) => {
            // R cos v e(u) + R sin v z.
            let sphere = s.sphere();
            let (out, turn, z) = round(&sphere.frame());
            let r = sphere.radius();
            let (sin_v, cos_v) = v.sin_cos();
            [
                turn * (-r * cos_v),
                out * (r * sin_v),
                turn * (-r * cos_v),
                out * (r * sin_v) + z * (-r * cos_v),
            ]
        }
        SurfaceGeometry::Torus(t) => {
            // (R + r cos v) e(u) + r sin v z.
            let torus = t.torus();
            let (out, turn, z) = round(&torus.frame());
            let (major, minor) = (torus.major_radius(), torus.minor_radius());
            let (sin_v, cos_v) = v.sin_cos();
            [
                turn * -minor.mul_add(cos_v, major),
                out * (minor * sin_v),
                turn * (-minor * cos_v),
                out * (minor * sin_v) + z * (-minor * cos_v),
            ]
        }
        SurfaceGeometry::BSpline(b) => {
            let d: Vec<Vec<Vector>> = if b.rational {
                bspline::rational_surface_derivatives(
                    &b.u_knots, &b.v_knots, &b.grid, u, v, 3, tol,
                )?
                .iter()
                .map(|row| row.iter().map(|p| p.to_vector()).collect())
                .collect()
            } else {
                bspline::surface_derivatives(&b.u_knots, &b.v_knots, &b.grid, u, v, 3, tol)?
                    .iter()
                    .map(|row| row.iter().map(|p| p.scaled.to_vector()).collect())
                    .collect()
            };
            [d[3][0], d[2][1], d[1][2], d[0][3]]
        }
        SurfaceGeometry::Revolution(r) => {
            // Turning about the axis differentiates a vector w to a x w,
            // so the u partials of the rotated curve's derivatives are
            // crossings with the axis.
            let rotate = Transform::rotation(r.axis, u);
            let p = rotate.apply(r.curve.point_at(v, tol)?);
            let radius = p - r.axis.project(p);
            let d = r.curve.derivatives_at(v, 3, tol)?;
            let axis = r.axis.direction;
            let c1 = rotate.apply_vector(d[1]);
            [
                -axis.cross_with(radius),
                axis.vector() * axis.vector().dot(c1) - c1,
                axis.cross_with(rotate.apply_vector(d[2])),
                rotate.apply_vector(d[3]),
            ]
        }
        SurfaceGeometry::Extrusion(e) => [e.curve.derivatives_at(u, 3, tol)?[3], zero, zero, zero],
        SurfaceGeometry::Trimmed(t) => third_partials(&t.basis, u, v, tol)?,
        SurfaceGeometry::Offset(o) => match o.spelling(tol)? {
            Some(spelled) => third_partials(&spelled, u, v, tol)?,
            None => ogeom_bail!(
                Construction,
                "an offset of an offset surface has no second derivative here: \
                 it needs the inner offset's third, its basis's fourth, which \
                 the vocabulary does not carry"
            ),
        },
    })
}

/// Bounds on the rounding of `surface`'s partials at `(u, v)` past a
/// [`PARTIAL`](crate::rounding::PARTIAL) of each one's own size, `[k][l]`
/// for the partial taken `k` times in `u` and `l` in `v`, `1 <= k + l <= 3`:
/// what their evaluation loses for the surface's kind and placement.
///
/// A plane's, a drum's and a ball's partials are sums of a few products
/// along their frames' orthogonal axes, and round to a few units of their
/// own size. A cone's radius `r0 + v tan` and a ring's `R + r cos v` cancel
/// towards the apex or the axis, so the partials they scale round to the
/// size of their terms. A spline's are sums over its control points, far
/// from the origin taken relative to one of them
/// ([`crate::rounding::spline_rounding`]). A swept
/// surface's are its curve's, and a revolved curve's distance from the
/// axis rounds to the size of its point and the axis's placement. An
/// offset is read through the surface it spells, and one that spells none
/// bounds nothing.
///
/// # Errors
///
/// Where the parameters cannot be normalized into the surface's domain, or
/// a revolved curve cannot be evaluated there.
fn partial_rounding(
    surface: &SurfaceGeometry,
    u: f64,
    v: f64,
    tol: Tolerances,
) -> OgeomResult<[[f64; 4]; 4]> {
    use crate::rounding::PARTIAL;
    let mut out = [[0.0; 4]; 4];
    let along_u = |out: &mut [[f64; 4]; 4], e: f64| {
        for row in out.iter_mut().skip(1) {
            row[0] = e;
        }
    };
    match surface {
        SurfaceGeometry::Plane(_) | SurfaceGeometry::Cylinder(_) | SurfaceGeometry::Sphere(_) => {}
        SurfaceGeometry::Cone(c) => {
            let (_, v) = surface.normalize_parameters(u, v, tol)?;
            let cone = c.cone();
            let terms = cone.reference_radius().abs() + v.abs() * cone.half_angle().tan().abs();
            along_u(&mut out, PARTIAL * terms);
        }
        SurfaceGeometry::Torus(t) => {
            let ring = t.torus();
            along_u(
                &mut out,
                PARTIAL * (ring.major_radius().abs() + ring.minor_radius().abs()),
            );
        }
        SurfaceGeometry::BSpline(b) => {
            let (u, v) = surface.normalize_parameters(u, v, tol)?;
            out = spline_partials(b, u, v, tol)?.1;
        }
        SurfaceGeometry::Revolution(r) => {
            let (_, v) = surface.normalize_parameters(u, v, tol)?;
            let curve = crate::curve::derivative_rounding(&r.curve, v, tol)?;
            let p = r.curve.point_at(v, tol)?;
            let reach =
                (p - Point::ORIGIN).magnitude() + (r.axis.location - Point::ORIGIN).magnitude();
            along_u(&mut out, PARTIAL.mul_add(reach, curve[0]));
            for (k, row) in out.iter_mut().enumerate() {
                for (l, slot) in row.iter_mut().enumerate().take(4 - k).skip(1) {
                    *slot = curve[l];
                }
            }
        }
        SurfaceGeometry::Extrusion(e) => {
            let (u, _) = surface.normalize_parameters(u, v, tol)?;
            let curve = crate::curve::derivative_rounding(&e.curve, u, tol)?;
            for (k, row) in out.iter_mut().enumerate().skip(1) {
                row[0] = curve[k];
            }
        }
        SurfaceGeometry::Trimmed(t) => out = partial_rounding(&t.basis, u, v, tol)?,
        SurfaceGeometry::Offset(o) => {
            out = match o.spelling(tol)? {
                Some(spelled) => partial_rounding(&spelled, u, v, tol)?,
                None => [[f64::INFINITY; 4]; 4],
            };
        }
    }
    Ok(out)
}

/// A bound or size per partial, `[k][l]` taken `k` times in `u` and `l` in `v`.
type Table = [[f64; 4]; 4];

/// A spline's partials up to the third at normalized `(u, v)`, as points
/// (`[0][0]` the point itself), and the bounds on their rounding past a
/// [`PARTIAL`](crate::rounding::PARTIAL) of each one's own size, as
/// [`partial_rounding`] gives them, from one homogeneous table.
///
/// Far from the origin the table is summed over the controls taken
/// relative to the span's first one ([`bspline::SurfaceSums`]), each moved
/// in one rounding: the surface moved by that point, whose partials are
/// the same. The bounds read the controls as summed, so far out they are
/// of the controls' spread, not their placement. The bound at `[0][0]` is
/// the point's as the sums read it, relative to that control's far out;
/// only the partials' bounds are read.
fn spline_partials(
    b: &BSplineSurface,
    u: f64,
    v: f64,
    tol: Tolerances,
) -> OgeomResult<([[Point; 4]; 4], Table)> {
    use crate::rounding::{Quotient, basis_bounds, spline_rounding};
    use ogeom_math::bspline::Blend as _;
    let (p, q) = (b.u_knots.degree(), b.v_knots.degree());
    let (su, sv) = (b.u_knots.span(u, tol)?, b.v_knots.span(v, tol)?);
    let along = basis_bounds(&b.u_knots, u, tol)?;
    let across = basis_bounds(&b.v_knots, v, tol)?;
    let sums = bspline::surface_sums(&b.u_knots, &b.v_knots, &b.grid, u, v, 3, tol)?;
    let origin = sums.origin();
    let size = |p: Point| (p - Point::ORIGIN).magnitude();
    let window = (su - p..=su).flat_map(|i| {
        (sv - q..=sv).filter_map(move |j| {
            b.grid.get(i, j).map(|w| {
                let w = origin.map_or(w, |first| w.relative_to(first));
                (size(w.scaled), w.weight)
            })
        })
    });
    let h = sums.table();
    let fill = |f: &dyn Fn(usize, usize) -> Point| {
        let mut t = [[Point::ORIGIN; 4]; 4];
        for (k, row) in t.iter_mut().enumerate() {
            for (l, slot) in row.iter_mut().enumerate().take(4 - k) {
                *slot = f(k, l);
            }
        }
        t
    };
    let table = |f: &dyn Fn(usize, usize) -> f64| {
        let mut t = [[0.0; 4]; 4];
        for (k, row) in t.iter_mut().enumerate() {
            for (l, slot) in row.iter_mut().enumerate().take(4 - k) {
                *slot = f(k, l);
            }
        }
        t
    };
    if !b.rational {
        let mut partials = fill(&|k, l| h[k][l].scaled);
        partials[0][0] = sums.point().scaled;
        return Ok((partials, spline_rounding(along, across, window, None)));
    }
    let s = sums.derivatives(tol)?;
    // The quotient rule's terms as it reads them: its point is the table's
    // divided through, relative to the first control's far out.
    let w0 = h[0][0].weight;
    let quotient = Quotient {
        scaled: table(&|k, l| size(h[k][l].scaled)),
        weight: table(&|k, l| h[k][l].weight),
        point: table(&|k, l| {
            if k + l == 0 {
                size(h[0][0].scaled) / w0
            } else {
                size(s[k][l])
            }
        }),
    };
    let partials = fill(&|k, l| s[k][l]);
    Ok((
        partials,
        spline_rounding(along, across, window, Some(&quotient)),
    ))
}

fn finite_parameters(u: f64, v: f64) -> OgeomResult<()> {
    if u.is_finite() && v.is_finite() {
        Ok(())
    } else {
        ogeom_bail!(Domain, "parameters ({u}, {v}) are not finite")
    }
}

impl Surface for PlaneSurface {
    fn domain(&self) -> ((f64, f64), (f64, f64)) {
        self.domain
    }

    // A plane's window says where its face was built, not where the plane
    // ends: it is evaluated anywhere, so a face merged across two windows
    // (or trimmed a hair past one) is read where it lies.
    fn point_at(&self, u: f64, v: f64, _tol: Tolerances) -> OgeomResult<Point> {
        finite_parameters(u, v)?;
        Ok(elementary::plane_at(&self.plane, u, v).point)
    }

    fn d1_at(&self, u: f64, v: f64, _tol: Tolerances) -> OgeomResult<(Vector, Vector)> {
        finite_parameters(u, v)?;
        let f = self.plane.frame();
        Ok((f.x().vector(), f.y().vector()))
    }

    fn d2_at(&self, u: f64, v: f64, _tol: Tolerances) -> OgeomResult<(Vector, Vector, Vector)> {
        finite_parameters(u, v)?;
        Ok((Vector::ZERO, Vector::ZERO, Vector::ZERO))
    }

    fn kind(&self) -> SurfaceKind {
        SurfaceKind::Plane
    }

    fn continuity(&self) -> Continuity {
        Continuity::CInfinity
    }

    fn is_closed_u(&self, _tol: Tolerances) -> bool {
        false
    }

    fn is_closed_v(&self, _tol: Tolerances) -> bool {
        false
    }

    fn is_periodic_u(&self) -> bool {
        false
    }

    fn is_periodic_v(&self) -> bool {
        false
    }
}

impl Surface for CylinderSurface {
    fn domain(&self) -> ((f64, f64), (f64, f64)) {
        ((0.0, TAU), self.height)
    }

    fn point_at(&self, u: f64, v: f64, tol: Tolerances) -> OgeomResult<Point> {
        let (u, v) = self.normalize_parameters(u, v, tol)?;
        Ok(elementary::cylinder_at(&self.cylinder, u, v).point)
    }

    fn d1_at(&self, u: f64, v: f64, tol: Tolerances) -> OgeomResult<(Vector, Vector)> {
        let (u, v) = self.normalize_parameters(u, v, tol)?;
        let p = elementary::cylinder_at(&self.cylinder, u, v);
        Ok((p.du, p.dv))
    }

    fn d2_at(&self, u: f64, v: f64, tol: Tolerances) -> OgeomResult<(Vector, Vector, Vector)> {
        let (u, _) = self.normalize_parameters(u, v, tol)?;
        let f = self.cylinder.frame();
        let r = self.cylinder.radius();
        let (sin, cos) = u.sin_cos();
        // Second derivative in u points back at the axis. The surface is ruled
        // along v, so everything involving v vanishes.
        Ok((
            f.x() * (-r * cos) + f.y() * (-r * sin),
            Vector::ZERO,
            Vector::ZERO,
        ))
    }

    fn kind(&self) -> SurfaceKind {
        SurfaceKind::Cylinder
    }

    fn continuity(&self) -> Continuity {
        Continuity::CInfinity
    }

    fn is_closed_u(&self, _tol: Tolerances) -> bool {
        true
    }

    fn is_closed_v(&self, _tol: Tolerances) -> bool {
        false
    }

    fn is_periodic_u(&self) -> bool {
        true
    }

    fn is_periodic_v(&self) -> bool {
        false
    }
}

impl Surface for ConeSurface {
    fn domain(&self) -> ((f64, f64), (f64, f64)) {
        ((0.0, TAU), self.height)
    }

    fn point_at(&self, u: f64, v: f64, tol: Tolerances) -> OgeomResult<Point> {
        let (u, v) = self.normalize_parameters(u, v, tol)?;
        Ok(elementary::cone_at(&self.cone, u, v).point)
    }

    fn d1_at(&self, u: f64, v: f64, tol: Tolerances) -> OgeomResult<(Vector, Vector)> {
        let (u, v) = self.normalize_parameters(u, v, tol)?;
        let p = elementary::cone_at(&self.cone, u, v);
        Ok((p.du, p.dv))
    }

    fn d2_at(&self, u: f64, v: f64, tol: Tolerances) -> OgeomResult<(Vector, Vector, Vector)> {
        let (u, v) = self.normalize_parameters(u, v, tol)?;
        let f = self.cone.frame();
        let r = self.cone.radius_at(v);
        let slope = self.cone.half_angle().tan();
        let (sin, cos) = u.sin_cos();
        Ok((
            // Radial, scaled by the radius at this height.
            f.x() * (-r * cos) + f.y() * (-r * sin),
            // The radius grows linearly along v, so the mixed partial is the
            // u-tangent's rate of growth.
            f.x() * (-slope * sin) + f.y() * (slope * cos),
            // Straight along the ruling.
            Vector::ZERO,
        ))
    }

    fn kind(&self) -> SurfaceKind {
        SurfaceKind::Cone
    }

    fn continuity(&self) -> Continuity {
        Continuity::CInfinity
    }

    fn is_closed_u(&self, _tol: Tolerances) -> bool {
        true
    }

    fn is_closed_v(&self, _tol: Tolerances) -> bool {
        false
    }

    fn is_periodic_u(&self) -> bool {
        true
    }

    fn is_periodic_v(&self) -> bool {
        false
    }
}

impl Surface for SphereSurface {
    fn domain(&self) -> ((f64, f64), (f64, f64)) {
        let half = core::f64::consts::FRAC_PI_2;
        ((0.0, TAU), (-half, half))
    }

    fn point_at(&self, u: f64, v: f64, tol: Tolerances) -> OgeomResult<Point> {
        let (u, v) = self.normalize_parameters(u, v, tol)?;
        Ok(elementary::sphere_at(&self.sphere, u, v).point)
    }

    fn d1_at(&self, u: f64, v: f64, tol: Tolerances) -> OgeomResult<(Vector, Vector)> {
        let (u, v) = self.normalize_parameters(u, v, tol)?;
        let p = elementary::sphere_at(&self.sphere, u, v);
        Ok((p.du, p.dv))
    }

    fn d2_at(&self, u: f64, v: f64, tol: Tolerances) -> OgeomResult<(Vector, Vector, Vector)> {
        let (u, v) = self.normalize_parameters(u, v, tol)?;
        let f = self.sphere.frame();
        let r = self.sphere.radius();
        let (sin_u, cos_u) = u.sin_cos();
        let (sin_v, cos_v) = v.sin_cos();
        let (x, y, z) = (f.x().vector(), f.y().vector(), f.z().vector());
        let ring = r * cos_v;
        Ok((
            x * (-ring * cos_u) + y * (-ring * sin_u),
            x * (r * sin_v * sin_u) + y * (-r * sin_v * cos_u),
            x * (-ring * cos_u) + y * (-ring * sin_u) + z * (-r * sin_v),
        ))
    }

    fn kind(&self) -> SurfaceKind {
        SurfaceKind::Sphere
    }

    fn continuity(&self) -> Continuity {
        Continuity::CInfinity
    }

    fn is_closed_u(&self, _tol: Tolerances) -> bool {
        true
    }

    fn is_closed_v(&self, _tol: Tolerances) -> bool {
        false
    }

    fn is_periodic_u(&self) -> bool {
        true
    }

    fn is_periodic_v(&self) -> bool {
        // Latitude runs pole to pole and stops. Treating it as periodic would
        // let a parameter past the pole wrap round to the far side, which is a
        // different point.
        false
    }
}

impl Surface for TorusSurface {
    fn domain(&self) -> ((f64, f64), (f64, f64)) {
        ((0.0, TAU), (0.0, TAU))
    }

    fn point_at(&self, u: f64, v: f64, tol: Tolerances) -> OgeomResult<Point> {
        let (u, v) = self.normalize_parameters(u, v, tol)?;
        Ok(elementary::torus_at(&self.torus, u, v).point)
    }

    fn d1_at(&self, u: f64, v: f64, tol: Tolerances) -> OgeomResult<(Vector, Vector)> {
        let (u, v) = self.normalize_parameters(u, v, tol)?;
        let p = elementary::torus_at(&self.torus, u, v);
        Ok((p.du, p.dv))
    }

    fn d2_at(&self, u: f64, v: f64, tol: Tolerances) -> OgeomResult<(Vector, Vector, Vector)> {
        let jet = self.jet_at(u, v, tol)?;
        Ok((jet.d2u, jet.duv, jet.d2v))
    }

    // Share both rotations across the point and its derivatives. Keep the
    // arithmetic order of torus_at: a last-bit change can move a silhouette.
    #[inline]
    fn jet_at(&self, u: f64, v: f64, tol: Tolerances) -> OgeomResult<crate::SurfaceJet> {
        let (u, v) = self.normalize_parameters(u, v, tol)?;
        let f = self.torus.frame();
        let (major, minor) = (self.torus.major_radius(), self.torus.minor_radius());
        let (sin_u, cos_u) = u.sin_cos();
        let (sin_v, cos_v) = v.sin_cos();
        let (x, y, z) = (f.x().vector(), f.y().vector(), f.z().vector());
        let out = x * cos_u + y * sin_u;
        let side = x * -sin_u + y * cos_u;
        let radius = minor.mul_add(cos_v, major);
        Ok(crate::SurfaceJet {
            point: f.origin() + out * radius + z * (minor * sin_v),
            du: side * radius,
            dv: out * (-minor * sin_v) + z * (minor * cos_v),
            d2u: out * -radius,
            duv: side * (-minor * sin_v),
            d2v: out * (-minor * cos_v) + z * (-minor * sin_v),
        })
    }

    fn kind(&self) -> SurfaceKind {
        SurfaceKind::Torus
    }

    fn continuity(&self) -> Continuity {
        Continuity::CInfinity
    }

    fn is_closed_u(&self, _tol: Tolerances) -> bool {
        true
    }

    fn is_closed_v(&self, _tol: Tolerances) -> bool {
        true
    }

    fn is_periodic_u(&self) -> bool {
        true
    }

    fn is_periodic_v(&self) -> bool {
        true
    }
}

impl Surface for BSplineSurface {
    fn domain(&self) -> ((f64, f64), (f64, f64)) {
        (self.u_knots.domain(), self.v_knots.domain())
    }

    fn point_at(&self, u: f64, v: f64, tol: Tolerances) -> OgeomResult<Point> {
        let (u, v) = self.normalize_parameters(u, v, tol)?;
        if self.rational {
            bspline::evaluate_rational_surface(&self.u_knots, &self.v_knots, &self.grid, u, v, tol)
        } else {
            Ok(
                bspline::evaluate_surface(&self.u_knots, &self.v_knots, &self.grid, u, v, tol)?
                    .point(),
            )
        }
    }

    fn d1_at(&self, u: f64, v: f64, tol: Tolerances) -> OgeomResult<(Vector, Vector)> {
        let (u, v) = self.normalize_parameters(u, v, tol)?;
        // A polynomial patch has no weights to divide through: the plain
        // table, without the quotient rule's second table and its loops.
        // Every normal of every spline face comes through here.
        if !self.rational {
            let d =
                bspline::surface_jet::<_, 2>(&self.u_knots, &self.v_knots, &self.grid, u, v, tol)?;
            return Ok((d[1][0].scaled.to_vector(), d[0][1].scaled.to_vector()));
        }
        let d = bspline::rational_surface_jet::<_, 2>(
            &self.u_knots,
            &self.v_knots,
            &self.grid,
            u,
            v,
            tol,
        )?;
        Ok((d[1][0].to_vector(), d[0][1].to_vector()))
    }

    fn d2_at(&self, u: f64, v: f64, tol: Tolerances) -> OgeomResult<(Vector, Vector, Vector)> {
        let (u, v) = self.normalize_parameters(u, v, tol)?;
        if !self.rational {
            let d =
                bspline::surface_jet::<_, 3>(&self.u_knots, &self.v_knots, &self.grid, u, v, tol)?;
            return Ok((
                d[2][0].scaled.to_vector(),
                d[1][1].scaled.to_vector(),
                d[0][2].scaled.to_vector(),
            ));
        }
        let d = bspline::rational_surface_jet::<_, 3>(
            &self.u_knots,
            &self.v_knots,
            &self.grid,
            u,
            v,
            tol,
        )?;
        Ok((
            d[2][0].to_vector(),
            d[1][1].to_vector(),
            d[0][2].to_vector(),
        ))
    }

    fn point_d1_at(&self, u: f64, v: f64, tol: Tolerances) -> OgeomResult<(Point, Vector, Vector)> {
        let (u, v) = self.normalize_parameters(u, v, tol)?;
        if self.rational {
            let d = bspline::rational_surface_jet::<_, 2>(
                &self.u_knots,
                &self.v_knots,
                &self.grid,
                u,
                v,
                tol,
            )?;
            return Ok((
                Point::ORIGIN + d[0][0].to_vector(),
                d[1][0].to_vector(),
                d[0][1].to_vector(),
            ));
        }
        let d = bspline::surface_jet::<_, 2>(&self.u_knots, &self.v_knots, &self.grid, u, v, tol)?;
        Ok((
            Point::ORIGIN + d[0][0].scaled.to_vector(),
            d[1][0].scaled.to_vector(),
            d[0][1].scaled.to_vector(),
        ))
    }

    fn jet_at(&self, u: f64, v: f64, tol: Tolerances) -> OgeomResult<crate::SurfaceJet> {
        // One order-two table answers for all six. Through the separate
        // accessors this patch locates its spans, builds its basis functions
        // and sums its control grid three times for the same numbers.
        let (u, v) = self.normalize_parameters(u, v, tol)?;
        let d = if self.rational {
            bspline::rational_surface_jet::<_, 3>(
                &self.u_knots,
                &self.v_knots,
                &self.grid,
                u,
                v,
                tol,
            )?
        } else {
            bspline::surface_jet::<_, 3>(&self.u_knots, &self.v_knots, &self.grid, u, v, tol)?
                .map(|row| row.map(|w| w.scaled))
        };
        Ok(crate::SurfaceJet {
            point: Point::ORIGIN + d[0][0].to_vector(),
            du: d[1][0].to_vector(),
            dv: d[0][1].to_vector(),
            d2u: d[2][0].to_vector(),
            duv: d[1][1].to_vector(),
            d2v: d[0][2].to_vector(),
        })
    }

    fn kind(&self) -> SurfaceKind {
        SurfaceKind::BSpline
    }

    fn continuity(&self) -> Continuity {
        // The worse of the two directions governs the patch.
        let worst = |k: &KnotVector| {
            let (a, b) = k.domain();
            k.distinct()
                .into_iter()
                .filter(|(x, _)| *x > a && *x < b)
                .map(|(_, m)| m)
                .max()
                .map_or(Continuity::CInfinity, |m| {
                    match k.degree().saturating_sub(m) {
                        0 => Continuity::C0,
                        1 => Continuity::C1,
                        _ => Continuity::C2,
                    }
                })
        };
        worst(&self.u_knots).min(worst(&self.v_knots))
    }

    fn is_closed_u(&self, tol: Tolerances) -> bool {
        // Settled at construction. The walk is repeated only where the net
        // was not closed then and a coarser tolerance might say otherwise.
        self.closed.0 || Self::net_closed_u(&self.grid, tol)
    }

    fn is_closed_v(&self, tol: Tolerances) -> bool {
        self.closed.1 || Self::net_closed_v(&self.grid, tol)
    }

    fn is_periodic_u(&self) -> bool {
        false
    }

    fn is_periodic_v(&self) -> bool {
        false
    }
}

impl Surface for RevolutionSurface {
    fn domain(&self) -> ((f64, f64), (f64, f64)) {
        (self.angle, self.curve.domain())
    }

    fn point_at(&self, u: f64, v: f64, tol: Tolerances) -> OgeomResult<Point> {
        let (u, v) = self.normalize_parameters(u, v, tol)?;
        let p = self.curve.point_at(v, tol)?;
        Ok(Transform::rotation(self.axis, u).apply(p))
    }

    fn d1_at(&self, u: f64, v: f64, tol: Tolerances) -> OgeomResult<(Vector, Vector)> {
        let (u, v) = self.normalize_parameters(u, v, tol)?;
        let rotate = Transform::rotation(self.axis, u);
        let p = rotate.apply(self.curve.point_at(v, tol)?);
        // Rotating about an axis moves a point along a circle centred on the
        // axis, so the u-tangent is the axis direction crossed with the radius.
        let radius = p - self.axis.project(p);
        Ok((
            self.axis.direction.cross_with(radius),
            rotate.apply_vector(self.curve.d1_at(v, tol)?),
        ))
    }

    fn d2_at(&self, u: f64, v: f64, tol: Tolerances) -> OgeomResult<(Vector, Vector, Vector)> {
        let (u, v) = self.normalize_parameters(u, v, tol)?;
        let rotate = Transform::rotation(self.axis, u);
        let p = rotate.apply(self.curve.point_at(v, tol)?);
        let radius = p - self.axis.project(p);
        let d = self.curve.derivatives_at(v, 2, tol)?;
        let curve_d1 = rotate.apply_vector(d[1]);
        // Circular motion: the second derivative in u points back at the axis.
        let d2u = -radius;
        // The mixed partial is the u-derivative of the rotated curve tangent,
        // which is the same circular relation applied to that tangent.
        let duv = self.axis.direction.cross_with(curve_d1);
        Ok((d2u, duv, rotate.apply_vector(d[2])))
    }

    fn kind(&self) -> SurfaceKind {
        SurfaceKind::Revolution
    }

    fn continuity(&self) -> Continuity {
        // Rotation is smooth, so the generating curve governs.
        self.curve.continuity()
    }

    fn is_closed_u(&self, _tol: Tolerances) -> bool {
        (self.angle.1 - self.angle.0 - TAU).abs() <= 1e-12
    }

    fn is_closed_v(&self, tol: Tolerances) -> bool {
        self.curve.is_closed(tol)
    }

    fn is_periodic_u(&self) -> bool {
        (self.angle.1 - self.angle.0 - TAU).abs() <= 1e-12
    }

    fn is_periodic_v(&self) -> bool {
        self.curve.is_periodic()
    }
}

impl Surface for ExtrusionSurface {
    fn domain(&self) -> ((f64, f64), (f64, f64)) {
        (self.curve.domain(), self.extent)
    }

    fn point_at(&self, u: f64, v: f64, tol: Tolerances) -> OgeomResult<Point> {
        let (u, v) = self.normalize_parameters(u, v, tol)?;
        Ok(self.curve.point_at(u, tol)? + self.direction * v)
    }

    fn d1_at(&self, u: f64, v: f64, tol: Tolerances) -> OgeomResult<(Vector, Vector)> {
        let (u, _) = self.normalize_parameters(u, v, tol)?;
        Ok((self.curve.d1_at(u, tol)?, self.direction.vector()))
    }

    fn d2_at(&self, u: f64, v: f64, tol: Tolerances) -> OgeomResult<(Vector, Vector, Vector)> {
        let (u, _) = self.normalize_parameters(u, v, tol)?;
        // Ruled along v, so only the curve's own curvature survives.
        Ok((
            self.curve.derivatives_at(u, 2, tol)?[2],
            Vector::ZERO,
            Vector::ZERO,
        ))
    }

    fn kind(&self) -> SurfaceKind {
        SurfaceKind::Extrusion
    }

    fn continuity(&self) -> Continuity {
        self.curve.continuity()
    }

    fn is_closed_u(&self, tol: Tolerances) -> bool {
        self.curve.is_closed(tol)
    }

    fn is_closed_v(&self, _tol: Tolerances) -> bool {
        false
    }

    fn is_periodic_u(&self) -> bool {
        self.curve.is_periodic()
    }

    fn is_periodic_v(&self) -> bool {
        false
    }
}

impl Surface for TrimmedSurface {
    fn domain(&self) -> ((f64, f64), (f64, f64)) {
        self.domain
    }

    fn point_at(&self, u: f64, v: f64, tol: Tolerances) -> OgeomResult<Point> {
        let (u, v) = self.normalize_parameters(u, v, tol)?;
        self.basis.point_at(u, v, tol)
    }

    fn d1_at(&self, u: f64, v: f64, tol: Tolerances) -> OgeomResult<(Vector, Vector)> {
        let (u, v) = self.normalize_parameters(u, v, tol)?;
        self.basis.d1_at(u, v, tol)
    }

    fn d2_at(&self, u: f64, v: f64, tol: Tolerances) -> OgeomResult<(Vector, Vector, Vector)> {
        let (u, v) = self.normalize_parameters(u, v, tol)?;
        self.basis.d2_at(u, v, tol)
    }

    // The basis's chart, so the basis's normal and its own reading of a
    // collapse: a small sphere restricted has normals as the sphere does.
    fn normal_at(&self, u: f64, v: f64, tol: Tolerances) -> OgeomResult<Direction> {
        let (u, v) = self.normalize_parameters(u, v, tol)?;
        self.basis.normal_at(u, v, tol)
    }

    fn kind(&self) -> SurfaceKind {
        SurfaceKind::Trimmed
    }

    fn continuity(&self) -> Continuity {
        self.basis.continuity()
    }

    fn is_closed_u(&self, _tol: Tolerances) -> bool {
        // A trim narrower than the basis cannot close, whatever the basis does.
        false
    }

    fn is_closed_v(&self, _tol: Tolerances) -> bool {
        false
    }

    fn is_periodic_u(&self) -> bool {
        false
    }

    fn is_periodic_v(&self) -> bool {
        false
    }
}

/// Dispatch a method across every surface variant.
macro_rules! dispatch {
    ($self:ident, $s:ident => $body:expr) => {
        match $self {
            Self::Plane($s) => $body,
            Self::Cylinder($s) => $body,
            Self::Cone($s) => $body,
            Self::Sphere($s) => $body,
            Self::Torus($s) => $body,
            Self::BSpline($s) => $body,
            Self::Revolution($s) => $body,
            Self::Extrusion($s) => $body,
            Self::Trimmed($s) => $body,
            Self::Offset($s) => $body,
        }
    };
}

impl Surface for SurfaceGeometry {
    fn domain(&self) -> ((f64, f64), (f64, f64)) {
        dispatch!(self, s => s.domain())
    }

    fn point_at(&self, u: f64, v: f64, tol: Tolerances) -> OgeomResult<Point> {
        dispatch!(self, s => s.point_at(u, v, tol))
    }

    fn d1_at(&self, u: f64, v: f64, tol: Tolerances) -> OgeomResult<(Vector, Vector)> {
        dispatch!(self, s => s.d1_at(u, v, tol))
    }

    fn d2_at(&self, u: f64, v: f64, tol: Tolerances) -> OgeomResult<(Vector, Vector, Vector)> {
        dispatch!(self, s => s.d2_at(u, v, tol))
    }

    // Dispatched like the rest. Without it the enum answers with the trait's
    // default, which asks the three accessors, so the variant that overrides
    // `jet_at` to avoid exactly that would never be reached through a
    // `SurfaceGeometry`, which is how every caller holds a surface.
    fn point_d1_at(&self, u: f64, v: f64, tol: Tolerances) -> OgeomResult<(Point, Vector, Vector)> {
        dispatch!(self, s => s.point_d1_at(u, v, tol))
    }

    fn jet_at(&self, u: f64, v: f64, tol: Tolerances) -> OgeomResult<crate::SurfaceJet> {
        dispatch!(self, s => s.jet_at(u, v, tol))
    }

    // Dispatched so a trimmed surface reads a collapse as its basis does.
    fn normal_at(&self, u: f64, v: f64, tol: Tolerances) -> OgeomResult<Direction> {
        dispatch!(self, s => s.normal_at(u, v, tol))
    }

    fn kind(&self) -> SurfaceKind {
        dispatch!(self, s => s.kind())
    }

    fn continuity(&self) -> Continuity {
        dispatch!(self, s => s.continuity())
    }

    fn is_closed_u(&self, tol: Tolerances) -> bool {
        dispatch!(self, s => s.is_closed_u(tol))
    }

    fn is_closed_v(&self, tol: Tolerances) -> bool {
        dispatch!(self, s => s.is_closed_v(tol))
    }

    fn is_periodic_u(&self) -> bool {
        dispatch!(self, s => s.is_periodic_u())
    }

    fn is_periodic_v(&self) -> bool {
        dispatch!(self, s => s.is_periodic_v())
    }
}

impl Transformable for SurfaceGeometry {
    fn transformed(&self, t: &Transform, tol: Tolerances) -> OgeomResult<Self> {
        if t.kind() == ogeom_math::TransformKind::Identity {
            return Ok(self.clone());
        }
        let scale = t.scale_factor().abs();
        Ok(match self {
            Self::Plane(s) => Self::Plane(PlaneSurface {
                plane: s.plane.transformed(t, tol)?,
                // The parameters are lengths along the frame axes, so a scaling
                // rescales the extent with them.
                domain: (
                    (s.domain.0.0 * scale, s.domain.0.1 * scale),
                    (s.domain.1.0 * scale, s.domain.1.1 * scale),
                ),
            }),
            Self::Cylinder(s) => Self::Cylinder(CylinderSurface {
                cylinder: s.cylinder.transformed(t, tol)?,
                height: (s.height.0 * scale, s.height.1 * scale),
            }),
            // The basis's normal is the cross of its two tangents, which a
            // reflection turns to the other side: the offset goes with it.
            Self::Offset(s) => Self::Offset(Box::new(OffsetSurface::new(
                s.basis.transformed(t, tol)?,
                s.distance * scale * if t.preserves_handedness() { 1.0 } else { -1.0 },
            )?)),
            Self::Cone(s) => Self::Cone(ConeSurface {
                cone: s.cone.transformed(t, tol)?,
                height: (s.height.0 * scale, s.height.1 * scale),
            }),
            Self::Sphere(s) => Self::Sphere(SphereSurface {
                sphere: s.sphere.transformed(t, tol)?,
            }),
            Self::Torus(s) => Self::Torus(TorusSurface {
                torus: s.torus.transformed(t, tol)?,
            }),
            Self::BSpline(s) => {
                let grid = ControlGrid::new(
                    s.grid
                        .points()
                        .iter()
                        .map(|w| Weighted::new(t.apply(w.point()), w.weight, tol))
                        .collect::<OgeomResult<Vec<_>>>()?,
                    s.grid.u_count(),
                    s.grid.v_count(),
                )?;
                Self::BSpline(BSplineSurface {
                    u_knots: s.u_knots.clone(),
                    v_knots: s.v_knots.clone(),
                    grid,
                    rational: s.rational,
                    closed: s.closed,
                })
            }
            Self::Revolution(s) => {
                // A reflection turns a rotation the other way round its
                // image axis (`M·R(a, u) = R(-M·a, u)·M`), so under one the
                // axis is carried reversed and every `(u, v)` still names
                // the image of the point it named.
                let direction = t.apply_direction(s.axis.direction, tol)?;
                let direction = if t.preserves_handedness() {
                    direction
                } else {
                    direction.reversed()
                };
                Self::Revolution(Box::new(RevolutionSurface {
                    curve: s.curve.transformed(t, tol)?,
                    axis: Axis::new(t.apply(s.axis.location), direction),
                    angle: s.angle,
                }))
            }
            Self::Extrusion(s) => Self::Extrusion(Box::new(ExtrusionSurface {
                curve: s.curve.transformed(t, tol)?,
                direction: t.apply_direction(s.direction, tol)?,
                extent: (s.extent.0 * scale, s.extent.1 * scale),
            })),
            Self::Trimmed(s) => {
                let basis = s.basis.transformed(t, tol)?;
                // The trim range lives in the basis surface's parameters, and
                // moves with them: carried affinely from the basis's old
                // domain to its new one, so a domain starting at zero
                // rescales as surely as any other.
                let (old_u, old_v) = s.basis.domain();
                let (new_u, new_v) = basis.domain();
                let carry = |x: f64, from: (f64, f64), to: (f64, f64)| carried(x, from, to);
                Self::Trimmed(Box::new(TrimmedSurface {
                    basis,
                    domain: (
                        (
                            carry(s.domain.0.0, old_u, new_u),
                            carry(s.domain.0.1, old_u, new_u),
                        ),
                        (
                            carry(s.domain.1.0, old_v, new_v),
                            carry(s.domain.1.1, old_v, new_v),
                        ),
                    ),
                }))
            }
        })
    }
}

impl From<PlaneSurface> for SurfaceGeometry {
    fn from(s: PlaneSurface) -> Self {
        Self::Plane(s)
    }
}
impl From<CylinderSurface> for SurfaceGeometry {
    fn from(s: CylinderSurface) -> Self {
        Self::Cylinder(s)
    }
}
impl From<ConeSurface> for SurfaceGeometry {
    fn from(s: ConeSurface) -> Self {
        Self::Cone(s)
    }
}
impl From<SphereSurface> for SurfaceGeometry {
    fn from(s: SphereSurface) -> Self {
        Self::Sphere(s)
    }
}
impl From<TorusSurface> for SurfaceGeometry {
    fn from(s: TorusSurface) -> Self {
        Self::Torus(s)
    }
}
impl From<BSplineSurface> for SurfaceGeometry {
    fn from(s: BSplineSurface) -> Self {
        Self::BSpline(s)
    }
}
impl From<RevolutionSurface> for SurfaceGeometry {
    fn from(s: RevolutionSurface) -> Self {
        Self::Revolution(Box::new(s))
    }
}
impl From<ExtrusionSurface> for SurfaceGeometry {
    fn from(s: ExtrusionSurface) -> Self {
        Self::Extrusion(Box::new(s))
    }
}
impl From<TrimmedSurface> for SurfaceGeometry {
    fn from(s: TrimmedSurface) -> Self {
        Self::Trimmed(Box::new(s))
    }
}

/// A parameter carried from one domain to another by the affine map
/// between them: where a transform rescales a parameter, a trim inside the
/// old domain lands at the same place inside the new. Unchanged where the
/// old domain has no width to map from.
#[must_use]
pub fn carried(x: f64, from: (f64, f64), to: (f64, f64)) -> f64 {
    let span = from.1 - from.0;
    if span == 0.0 || !span.is_finite() || !(to.1 - to.0).is_finite() {
        return x;
    }
    if from == to {
        return x;
    }
    let ratio = (to.1 - to.0) / span;
    // A plain rescaling about zero, as a length parameter under a scaling
    // transform: the product, exactly, rather than an affine map that
    // loses digits to cancellation across a wide domain.
    let about_zero = |a: f64, b: f64| (a * ratio - b).abs() <= f64::EPSILON * 4.0 * b.abs();
    if about_zero(from.0, to.0) && about_zero(from.1, to.1) {
        return x * ratio;
    }
    to.0 + (x - from.0) * ratio
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    /// The closed form an offset of a plane, cylinder, cone or sphere
    /// stands for names, at every `(u, v)`, the point the offset names
    /// there, and turns the same way: a mirrored plane's included, and a
    /// cone offset either way.
    #[test]
    fn an_offset_s_closed_form_is_the_offset_point_for_point() {
        use crate::Surface as _;
        use ogeom_math::{Cone, Cylinder, Direction, Plane, Point, Sphere};
        let tilted = Frame::new(
            Point::new(1.0, -2.0, 3.0),
            Direction::from_coords(1.0, 2.0, 3.0, T).unwrap(),
            Direction::from_coords(3.0, 0.0, -1.0, T).unwrap(),
            T,
        )
        .unwrap();
        let bases: Vec<SurfaceGeometry> = vec![
            PlaneSurface::new(Plane::new(tilted.mirrored())).into(),
            CylinderSurface::new(Cylinder::new(tilted, 5.0, T).unwrap(), (0.0, 10.0))
                .unwrap()
                .into(),
            ConeSurface::new(Cone::new(tilted, 5.0, 0.4, T).unwrap(), (0.0, 10.0))
                .unwrap()
                .into(),
            SphereSurface::new(Sphere::new(tilted, 5.0, T).unwrap()).into(),
        ];
        for basis in bases {
            for d in [1.5, -1.5] {
                let offset = OffsetSurface::new(basis.clone(), d).unwrap();
                let closed = offset.analytic(T).unwrap().unwrap();
                for (u, v) in [(0.3, 1.0), (2.0, 4.0), (4.5, 8.0)] {
                    let v = if matches!(basis, SurfaceGeometry::Sphere(_)) {
                        v / 10.0
                    } else {
                        v
                    };
                    let want = offset.point_at(u, v, T).unwrap();
                    let got = closed.point_at(u, v, T).unwrap();
                    assert!(
                        got.distance(want) < 1e-9,
                        "{basis:?} by {d} at ({u}, {v}): {got:?} against {want:?}"
                    );
                    let (a, b) = (
                        offset.normal_at(u, v, T).unwrap(),
                        closed.normal_at(u, v, T).unwrap(),
                    );
                    assert!(
                        a.vector().dot(b.vector()) > 0.999_999,
                        "{basis:?} by {d}: normals {a:?} against {b:?}"
                    );
                }
            }
        }
    }

    /// An offset sphere carried by a mirror, a point mirror or a negative
    /// scale names, at every `(u, v)`, the image of the point it named.
    #[test]
    fn a_mirrored_offset_surface_is_the_image_of_the_original() {
        use crate::Surface as _;
        use ogeom_math::{Direction, Point, Sphere, Transform};
        let sphere: SurfaceGeometry =
            SphereSurface::new(Sphere::new(Frame::WORLD, 20.0, T).unwrap()).into();
        let offset = SurfaceGeometry::Offset(Box::new(OffsetSurface::new(sphere, 3.0).unwrap()));
        for t in [
            Transform::plane_mirror(Point::ORIGIN, Direction::X),
            Transform::point_mirror(Point::new(1.0, 2.0, 3.0)),
            Transform::scaling(Point::ORIGIN, -2.0, T).unwrap(),
        ] {
            let moved = offset.transformed(&t, T).unwrap();
            for (u, v) in [(0.0, 0.0), (0.5, 0.3), (2.0, -1.0), (4.0, 1.2)] {
                let want = t.apply(offset.point_at(u, v, T).unwrap());
                let got = moved.point_at(u, v, T).unwrap();
                assert!(
                    got.distance(want) < 1e-9,
                    "{t:?} at ({u}, {v}): {got:?} against {want:?}"
                );
            }
        }
    }

    /// A mirrored or point-mirrored surface of revolution names, at every
    /// `(u, v)`, the image of the point the original named there.
    #[test]
    fn a_mirrored_revolution_is_the_image_of_the_original() {
        use crate::Surface as _;
        use crate::curve::LineCurve;
        use ogeom_math::{Direction, Point, Transform};
        let profile: Curve =
            LineCurve::segment(Point::new(10.0, 0.0, 0.0), Point::new(20.0, 0.0, 5.0), T)
                .unwrap()
                .into();
        let original: SurfaceGeometry = RevolutionSurface::new(profile, Axis::Z, 1.5)
            .unwrap()
            .into();
        for t in [
            Transform::plane_mirror(Point::ORIGIN, Direction::X),
            Transform::point_mirror(Point::new(1.0, 2.0, 3.0)),
            Transform::rotation(ogeom_math::Axis::new(Point::ORIGIN, Direction::Y), 0.7),
        ] {
            let moved = original.transformed(&t, T).unwrap();
            for (u, v) in [(0.0, 0.0), (0.5, 3.0), (1.2, 7.5), (1.5, 11.0)] {
                let want = t.apply(original.point_at(u, v, T).unwrap());
                let got = moved.point_at(u, v, T).unwrap();
                assert!(
                    got.distance(want) < 1e-9,
                    "{t:?} at ({u}, {v}): {got:?} against {want:?}"
                );
            }
        }
    }

    /// A surface that closes on itself evaluates past its join as a
    /// periodic one would.
    ///
    /// A clamped tube whose first and last control columns coincide has
    /// the same points at both ends of `u` and repeats nowhere. A ring that
    /// runs right round it spans exactly a period, so wherever it is slid
    /// some of it lies past the end, and a refusal there leaves the face
    /// unmeshable. A parameter a period past the end names a point the
    /// surface has, and is answered with it.
    #[test]
    fn a_closed_surface_wraps_a_parameter_past_its_join() {
        use crate::Surface as _;
        use ogeom_math::{ControlGrid, KnotVector, Point};
        let ring = [
            Point::new(1.0, 0.0, 0.0),
            Point::new(0.0, 1.0, 0.0),
            Point::new(-1.0, 0.0, 0.0),
            Point::new(0.0, -1.0, 0.0),
            Point::new(1.0, 0.0, 0.0),
        ];
        let mut control = Vec::new();
        for p in &ring {
            for z in [0.0, 5.0] {
                control.push(Point::new(p.x, p.y, z));
            }
        }
        let tube = BSplineSurface::new(
            KnotVector::new(vec![0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0], 1).unwrap(),
            KnotVector::clamped_uniform(1, 2).unwrap(),
            &ControlGrid::new(control, 5, 2).unwrap(),
            T,
        )
        .unwrap();
        assert!(
            tube.is_closed_u(T) && !tube.is_periodic_u(),
            "closed, not periodic"
        );
        let inside = tube.point_at(0.3, 0.5, T).unwrap();
        let past = tube.point_at(1.3, 0.5, T).unwrap();
        let before = tube.point_at(-0.7, 0.5, T).unwrap();
        assert!(
            inside.is_equal(past, T),
            "a period past the end: {inside:?} vs {past:?}"
        );
        assert!(
            inside.is_equal(before, T),
            "a period before the start: {inside:?} vs {before:?}"
        );
        // Along `v` the tube is open, and past its end is still past it.
        assert!(
            tube.point_at(0.3, 1.5, T).is_err(),
            "an open direction still refuses"
        );
    }

    use super::*;
    use crate::curve::{CircleCurve, LineCurve};
    use approx::assert_relative_eq;
    use ogeom_math::{Circle, Frame};

    const T: Tolerances = Tolerances::millimetres();

    #[test]
    fn a_torus_jet_keeps_the_same_point_and_tangents_across_both_seams() {
        let frame = Frame::new(
            Point::new(-3.0, 7.0, 1.0),
            Direction::new(Vector::new(1.0, -2.0, 3.0), T).unwrap(),
            Direction::X,
            T,
        )
        .unwrap();
        let surface = TorusSurface::new(Torus::new(frame, 8.0, 5.0, T).unwrap());
        for u in [-0.3, 0.0, 1.2, TAU] {
            for v in [-1.2, 0.0, 2.3, 7.0] {
                let jet = surface.jet_at(u, v, T).unwrap();
                assert_eq!(jet.point, surface.point_at(u, v, T).unwrap());
                assert_eq!((jet.du, jet.dv), surface.d1_at(u, v, T).unwrap());

                // Turning around the axis rotates both tangents. Turning
                // around the tube accelerates toward its centre circle.
                let z = frame.z().vector();
                let centre = frame.origin() + z.cross(jet.du).normalized(T).unwrap() * -8.0;
                // Roundoff in rotations and centre reconstruction at radius 13.
                assert!((jet.d2u - z.cross(jet.du)).magnitude() < 1e-13);
                assert!((jet.duv - z.cross(jet.dv)).magnitude() < 1e-13);
                assert!((jet.d2v - (centre - jet.point)).magnitude() < 1e-13);
            }
        }
    }

    #[test]
    fn a_jet_agrees_with_the_separate_accessors() {
        // `jet_at` answers in one evaluation what three accessors answer in
        // three. Its contract is agreement to rounding, not to the bit: a
        // patch sums its point by de Boor and its derivatives by basis
        // functions, and those reassociate differently. Held to a relative
        // ulp-scale bound, which a real disagreement would blow through by
        // orders of magnitude.
        let close = |a: Vector, b: Vector, what: &str| {
            let scale = a.magnitude().max(b.magnitude()).max(1.0);
            assert!(
                (a - b).magnitude() <= scale * 1e-12,
                "{what}: {a:?} against {b:?}"
            );
        };
        let surfaces: Vec<SurfaceGeometry> = vec![
            SurfaceGeometry::Plane(PlaneSurface::new(ogeom_math::Plane::XY)),
            SurfaceGeometry::Sphere(SphereSurface::new(
                ogeom_math::Sphere::new(ogeom_math::Frame::WORLD, 3.0, T).unwrap(),
            )),
            bspline_patch(),
        ];
        for surface in &surfaces {
            let ((ua, ub), (va, vb)) = surface.domain();
            for i in 1..5 {
                for j in 1..5 {
                    let u = ua + (ub - ua) * f64::from(i) / 5.0;
                    let v = va + (vb - va) * f64::from(j) / 5.0;
                    let jet = surface.jet_at(u, v, T).unwrap();
                    let point = surface.point_at(u, v, T).unwrap();
                    close(jet.point - Point::ORIGIN, point - Point::ORIGIN, "point");
                    let (du, dv) = surface.d1_at(u, v, T).unwrap();
                    close(jet.du, du, "du");
                    close(jet.dv, dv, "dv");
                    let (d2u, duv, d2v) = surface.d2_at(u, v, T).unwrap();
                    close(jet.d2u, d2u, "d2u");
                    close(jet.duv, duv, "duv");
                    close(jet.d2v, d2v, "d2v");
                }
            }
        }
    }

    /// A bicubic patch with a bulge, so its derivatives are not degenerate.
    fn bspline_patch() -> SurfaceGeometry {
        let knots = KnotVector::new(vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0], 3).unwrap();
        let mut points = Vec::new();
        for i in 0..4 {
            for j in 0..4 {
                let z = if i == 1 && j == 2 { 2.0 } else { 0.0 };
                points.push(Point::new(f64::from(i), f64::from(j), z));
            }
        }
        let grid = ControlGrid::new(points, 4, 4).unwrap();
        SurfaceGeometry::BSpline(BSplineSurface::new(knots.clone(), knots, &grid, T).unwrap())
    }

    #[test]
    fn an_offset_cylinder_is_the_larger_cylinder() {
        use ogeom_math::Cylinder;
        let basis = SurfaceGeometry::Cylinder(
            CylinderSurface::new(Cylinder::new(Frame::WORLD, 2.0, T).unwrap(), (0.0, 5.0)).unwrap(),
        );
        let offset = OffsetSurface::new(basis, 1.5).unwrap();
        // The cylinder's outward normal is radial, so every offset point
        // stands at the grown radius, at the same height.
        for (u, v) in [(0.0, 0.0), (1.0, 2.0), (3.5, 4.5)] {
            let p = offset.point_at(u, v, T).unwrap();
            let radial = (p.x * p.x + p.y * p.y).sqrt();
            assert_relative_eq!(radial, 3.5, epsilon = 1e-12);
        }
        // Exact first derivatives against differencing the exact points.
        let h = 1e-6;
        let (du, dv) = offset.d1_at(1.0, 2.0, T).unwrap();
        let fdu = (offset.point_at(1.0 + h, 2.0, T).unwrap()
            - offset.point_at(1.0 - h, 2.0, T).unwrap())
            / (2.0 * h);
        let fdv = (offset.point_at(1.0, 2.0 + h, T).unwrap()
            - offset.point_at(1.0, 2.0 - h, T).unwrap())
            / (2.0 * h);
        assert_relative_eq!((du - fdu).magnitude(), 0.0, epsilon = 1e-5);
        assert_relative_eq!((dv - fdv).magnitude(), 0.0, epsilon = 1e-5);
        // The second derivatives are the larger cylinder's.
        let larger =
            CylinderSurface::new(Cylinder::new(Frame::WORLD, 3.5, T).unwrap(), (0.0, 5.0)).unwrap();
        for (u, v) in [(0.0, 0.0), (1.0, 2.0), (3.5, 4.5)] {
            let (a, b, c) = offset.d2_at(u, v, T).unwrap();
            let (x, y, z) = larger.d2_at(u, v, T).unwrap();
            for (got, want) in [(a, x), (b, y), (c, z)] {
                assert_relative_eq!((got - want).magnitude(), 0.0, epsilon = 1e-12);
            }
        }
    }

    fn tilted() -> Frame {
        Frame::new(
            Point::new(1.0, -2.0, 3.0),
            Direction::from_coords(1.0, 2.0, 3.0, T).unwrap(),
            Direction::X,
            T,
        )
        .unwrap()
    }

    /// A patch continued past a side keeps its own run and continues it:
    /// a rational cylinder patch continued along its axis and round its
    /// circle stays on the cylinder both ways, and the fitted patch keeps
    /// every point it had.
    #[test]
    fn a_patch_extended_stays_itself_and_continues() {
        use crate::Surface as _;
        let cylinder = ogeom_math::Cylinder::new(Frame::WORLD, 5.0, T).unwrap();
        let wall =
            SurfaceGeometry::Cylinder(crate::CylinderSurface::new(cylinder, (0.0, 10.0)).unwrap())
                .to_bspline(T)
                .unwrap();
        let ((ua, ub), (va, vb)) = wall.domain();
        for (along_u, at_end) in [(true, true), (true, false), (false, true), (false, false)] {
            let longer = wall.extended(along_u, at_end, 3.0, 2, T).unwrap();
            let ((la, lb), (ma, mb)) = longer.domain();
            assert!(
                (la <= ua && lb >= ub && ma <= va && mb >= vb)
                    && ((la < ua) || (lb > ub) || (ma < va) || (mb > vb)),
                "the domain grows: {:?}",
                longer.domain()
            );
            for i in 0..=6 {
                for j in 0..=6 {
                    let u = la + (lb - la) * f64::from(i) / 6.0;
                    let v = ma + (mb - ma) * f64::from(j) / 6.0;
                    let p = longer.point_at(u, v, T).unwrap();
                    let radial = (p.x * p.x + p.y * p.y).sqrt();
                    assert!(
                        (radial - 5.0).abs() < 1e-9,
                        "off the cylinder at ({u},{v}): {p:?}"
                    );
                    if (ua..=ub).contains(&u) && (va..=vb).contains(&v) {
                        let was = wall.point_at(u, v, T).unwrap();
                        assert!(was.distance(p) < 1e-9, "the wall itself at ({u},{v})");
                    }
                }
            }
            if !along_u {
                let reach = if at_end { mb } else { ma };
                let p = longer.point_at(ua, reach, T).unwrap();
                assert!(
                    (p.z - if at_end { 13.0 } else { -3.0 }).abs() < 1e-9,
                    "the axial continuation reaches the length asked: {p:?}"
                );
            }
        }
        let fitted = patch();
        let ((ua, ub), (va, vb)) = fitted.domain();
        let longer = fitted.extended(true, true, 1.0, 2, T).unwrap();
        for i in 0..=5 {
            for j in 0..=5 {
                let u = ua + (ub - ua) * f64::from(i) / 5.0;
                let v = va + (vb - va) * f64::from(j) / 5.0;
                let (was, now) = (
                    fitted.point_at(u, v, T).unwrap(),
                    longer.point_at(u, v, T).unwrap(),
                );
                assert!(was.distance(now) < 1e-9, "the patch itself at ({u},{v})");
            }
        }
    }

    /// An iso-curve lifted off the control net is the surface's own trace
    /// up that column, point for point.
    #[test]
    fn an_iso_curve_traces_the_surface_exactly() {
        use crate::Curve3d as _;
        let surface = patch();
        let ((ua, ub), (va, vb)) = surface.domain();
        for frac in [0.1, 0.5, 0.83] {
            let u = ua + (ub - ua) * frac;
            let column = surface.iso_u_curve(u, T).unwrap();
            let v = va + (vb - va) * frac;
            let row = surface.iso_v_curve(v, T).unwrap();
            for k in 0..=10 {
                let f = f64::from(k) / 10.0;
                let vv = va + (vb - va) * f;
                let on = surface.point_at(u, vv, T).unwrap();
                let along = column.point_at(vv, T).unwrap();
                assert!(
                    on.distance(along) < 1e-9,
                    "column at u {u}: {on:?} vs {along:?}"
                );
                let uu = ua + (ub - ua) * f;
                let on = surface.point_at(uu, v, T).unwrap();
                let along = row.point_at(uu, T).unwrap();
                assert!(
                    on.distance(along) < 1e-9,
                    "row at v {v}: {on:?} vs {along:?}"
                );
            }
        }
    }

    fn patch() -> BSplineSurface {
        let (nu, nv) = (5, 4);
        let mut points = Vec::with_capacity(nu * nv);
        for i in 0..nu {
            for j in 0..nv {
                #[allow(clippy::cast_precision_loss)]
                let (x, y) = (i as f64, j as f64);
                points.push(Point::new(x, y, (x * 0.7).sin() * (y * 0.5).cos()));
            }
        }
        BSplineSurface::new(
            KnotVector::clamped_uniform(3, nu).unwrap(),
            KnotVector::clamped_uniform(2, nv).unwrap(),
            &ControlGrid::new(points, nu, nv).unwrap(),
            T,
        )
        .unwrap()
    }

    fn every_surface() -> Vec<SurfaceGeometry> {
        let circle: Curve = CircleCurve::new(
            Circle::new(
                Frame::new(Point::new(5.0, 0.0, 0.0), Direction::Y, Direction::X, T).unwrap(),
                1.0,
                T,
            )
            .unwrap(),
        )
        .into();
        let line: Curve =
            LineCurve::segment(Point::new(2.0, 0.0, 0.0), Point::new(2.0, 0.0, 4.0), T)
                .unwrap()
                .into();
        vec![
            PlaneSurface::over(Plane::new(tilted()), (-5.0, 5.0), (-3.0, 3.0))
                .unwrap()
                .into(),
            CylinderSurface::new(Cylinder::new(tilted(), 2.0, T).unwrap(), (-4.0, 4.0))
                .unwrap()
                .into(),
            ConeSurface::new(Cone::new(tilted(), 3.0, 0.6, T).unwrap(), (-1.0, 5.0))
                .unwrap()
                .into(),
            SphereSurface::new(Sphere::new(tilted(), 4.0, T).unwrap()).into(),
            TorusSurface::new(Torus::new(tilted(), 5.0, 2.0, T).unwrap()).into(),
            patch().into(),
            RevolutionSurface::new(circle, Axis::Z, TAU).unwrap().into(),
            ExtrusionSurface::new(line, Direction::X, 3.0)
                .unwrap()
                .into(),
            TrimmedSurface::new(patch().into(), (0.2, 0.8), (0.3, 0.7), T)
                .unwrap()
                .into(),
        ]
    }

    /// Interior sample parameters, avoiding the domain edges *and* the tidy
    /// fractions where a spline's interior knots sit.
    ///
    /// At a knot a spline's second derivative is one-sided, while a central
    /// difference straddles two different polynomial pieces, so a comparison
    /// there measures the discontinuity rather than the derivative. The offset
    /// keeps samples clear of knots at halves, thirds and quarters.
    fn interior(s: &SurfaceGeometry, n: usize) -> Vec<(f64, f64)> {
        const OFF: f64 = 0.0413;
        let ((ua, ub), (va, vb)) = s.domain();
        let mut out = Vec::new();
        for i in 1..n {
            for j in 1..n {
                #[allow(clippy::cast_precision_loss)]
                let (tu, tv) = (i as f64 / n as f64 + OFF, j as f64 / n as f64 + OFF);
                out.push((ua + (ub - ua) * tu, va + (vb - va) * tv));
            }
        }
        out
    }

    #[test]
    fn every_surfaces_first_partials_agree_with_finite_differences() {
        let h = 1e-6;
        for s in every_surface() {
            for (u, v) in interior(&s, 5) {
                let (du, dv) = s.d1_at(u, v, T).unwrap();
                let nu = (s.point_at(u + h, v, T).unwrap() - s.point_at(u - h, v, T).unwrap())
                    * (1.0 / (2.0 * h));
                let nv = (s.point_at(u, v + h, T).unwrap() - s.point_at(u, v - h, T).unwrap())
                    * (1.0 / (2.0 * h));
                assert!(
                    (du - nu).magnitude() <= 1e-5 * nu.magnitude().max(1.0),
                    "{:?} du at ({u}, {v}): {du:?} vs {nu:?}",
                    s.kind()
                );
                assert!(
                    (dv - nv).magnitude() <= 1e-5 * nv.magnitude().max(1.0),
                    "{:?} dv at ({u}, {v}): {dv:?} vs {nv:?}",
                    s.kind()
                );
            }
        }
    }

    #[test]
    fn every_surfaces_second_partials_agree_with_finite_differences() {
        let h = 1e-5;
        for s in every_surface() {
            for (u, v) in interior(&s, 4) {
                let (d2u, duv, d2v) = s.d2_at(u, v, T).unwrap();

                let nuu = (s.point_at(u + h, v, T).unwrap().to_vector()
                    - s.point_at(u, v, T).unwrap().to_vector() * 2.0
                    + s.point_at(u - h, v, T).unwrap().to_vector())
                    * (1.0 / (h * h));
                let nvv = (s.point_at(u, v + h, T).unwrap().to_vector()
                    - s.point_at(u, v, T).unwrap().to_vector() * 2.0
                    + s.point_at(u, v - h, T).unwrap().to_vector())
                    * (1.0 / (h * h));
                let nuv = (s.point_at(u + h, v + h, T).unwrap()
                    - s.point_at(u + h, v - h, T).unwrap()
                    - (s.point_at(u - h, v + h, T).unwrap()
                        - s.point_at(u - h, v - h, T).unwrap()))
                    * (1.0 / (4.0 * h * h));

                for (analytic, numeric, name) in
                    [(d2u, nuu, "d2u"), (duv, nuv, "duv"), (d2v, nvv, "d2v")]
                {
                    assert!(
                        (analytic - numeric).magnitude() <= 1e-3 * numeric.magnitude().max(1.0),
                        "{:?} {name} at ({u}, {v}): {analytic:?} vs {numeric:?}",
                        s.kind()
                    );
                }
            }
        }
    }

    #[test]
    fn out_of_domain_parameters_are_refused_where_the_surface_is_not_periodic() {
        for s in every_surface() {
            let ((ua, ub), (va, vb)) = s.domain();
            let inside = ((ua + ub) / 2.0, (va + vb) / 2.0);
            if s.kind() == SurfaceKind::Plane {
                // A plane's window is where its face was built. The plane
                // goes on past it.
                let p = s.point_at(ub + 1.0, inside.1, T).unwrap();
                let q = s.point_at(ub, inside.1, T).unwrap();
                assert!((p.distance(q) - 1.0).abs() < 1e-12);
                continue;
            }
            if s.is_periodic_u() {
                assert!(s.point_at(ub + 1.0, inside.1, T).is_ok(), "{:?}", s.kind());
            } else {
                assert!(s.point_at(ub + 1.0, inside.1, T).is_err(), "{:?}", s.kind());
            }
            if s.is_periodic_v() {
                assert!(s.point_at(inside.0, vb + 1.0, T).is_ok(), "{:?}", s.kind());
            } else {
                assert!(s.point_at(inside.0, vb + 1.0, T).is_err(), "{:?}", s.kind());
            }
        }
    }

    #[test]
    fn periodic_parameters_wrap_to_the_same_point() {
        for s in every_surface() {
            let ((ua, ub), (va, vb)) = s.domain();
            let (u, v) = ((ua + ub) * 0.4, (va + vb) * 0.4);
            let base = s.point_at(u, v, T).unwrap();
            if s.is_periodic_u() {
                let wrapped = s.point_at(u + (ub - ua), v, T).unwrap();
                assert!(base.is_equal(wrapped, T), "{:?} u wrap", s.kind());
            }
            if s.is_periodic_v() {
                let wrapped = s.point_at(u, v + (vb - va), T).unwrap();
                assert!(base.is_equal(wrapped, T), "{:?} v wrap", s.kind());
            }
        }
    }

    #[test]
    fn analytic_surfaces_contain_their_own_points() {
        // Cross-check against the independent distance functions in ogeom-math.
        let cyl = Cylinder::new(tilted(), 2.0, T).unwrap();
        let cone = Cone::new(tilted(), 3.0, 0.6, T).unwrap();
        let sph = Sphere::new(tilted(), 4.0, T).unwrap();
        let tor = Torus::new(tilted(), 5.0, 2.0, T).unwrap();
        let plane = Plane::new(tilted());

        let cyl_s = CylinderSurface::new(cyl, (-4.0, 4.0)).unwrap();
        let cone_s = ConeSurface::new(cone, (-1.0, 5.0)).unwrap();
        let sph_s = SphereSurface::new(sph);
        let tor_s = TorusSurface::new(tor);
        let plane_s = PlaneSurface::over(plane, (-5.0, 5.0), (-3.0, 3.0)).unwrap();

        for i in 1..6 {
            for j in 1..6 {
                let (tu, tv) = (f64::from(i) / 6.0, f64::from(j) / 6.0);
                assert!(
                    plane.contains(
                        plane_s
                            .point_at(-5.0 + 10.0 * tu, -3.0 + 6.0 * tv, T)
                            .unwrap(),
                        T
                    )
                );
                assert!(cyl.contains(cyl_s.point_at(TAU * tu, -4.0 + 8.0 * tv, T).unwrap(), T));
                assert!(cone.contains(cone_s.point_at(TAU * tu, -1.0 + 6.0 * tv, T).unwrap(), T));
                let half = core::f64::consts::FRAC_PI_2;
                assert!(
                    sph.contains(
                        sph_s
                            .point_at(TAU * tu, -half + core::f64::consts::PI * tv, T)
                            .unwrap(),
                        T
                    )
                );
                assert!(tor.contains(tor_s.point_at(TAU * tu, TAU * tv, T).unwrap(), T));
            }
        }
    }

    #[test]
    fn normals_of_analytic_surfaces_match_their_own_definitions() {
        let sph = Sphere::new(tilted(), 4.0, T).unwrap();
        let s = SphereSurface::new(sph);
        for i in 1..6 {
            for j in 1..6 {
                let u = TAU * f64::from(i) / 6.0;
                let v = -1.2 + 2.4 * f64::from(j) / 6.0;
                let p = s.point_at(u, v, T).unwrap();
                assert!(
                    s.normal_at(u, v, T)
                        .unwrap()
                        .is_equal(sph.normal_at(p, T).unwrap(), T)
                );
            }
        }
    }

    #[test]
    fn a_sphere_degenerates_at_its_poles_and_says_so() {
        let s = SphereSurface::new(Sphere::new(tilted(), 4.0, T).unwrap());
        let half = core::f64::consts::FRAC_PI_2;
        for pole in [-half, half] {
            assert!(s.is_degenerate_at(1.0, pole, T).unwrap());
            assert!(s.normal_at(1.0, pole, T).is_err());
        }
        assert!(!s.is_degenerate_at(1.0, 0.0, T).unwrap());
        assert!(s.normal_at(1.0, 0.0, T).is_ok());
    }

    #[test]
    fn a_cone_degenerates_at_its_apex() {
        let cone = Cone::new(tilted(), 3.0, 0.6, T).unwrap();
        let apex_height = -3.0 / 0.6_f64.tan();
        let s = ConeSurface::new(cone, (apex_height, 5.0)).unwrap();
        assert!(s.is_degenerate_at(1.0, apex_height, T).unwrap());
        assert!(s.normal_at(1.0, apex_height, T).is_err());
        assert!(
            s.point_at(1.0, apex_height, T)
                .unwrap()
                .is_equal(cone.apex(), T)
        );
    }

    #[test]
    fn revolving_a_circle_about_an_offset_axis_gives_a_torus() {
        // The strongest cross-check available here: two independent
        // constructions of the same surface must agree pointwise.
        let major = 5.0;
        let minor = 1.0;
        // The generator's normal is -Y, not +Y. A frame's second axis is
        // `z x x`, so a normal of +Y with an x of +X gives a y of -Z and winds
        // the circle backwards relative to the torus's v parameter. Getting
        // this wrong produces a surface that is the right shape and the wrong
        // parameterization, which is exactly the sort of mistake that survives
        // a visual check.
        let generator: Curve = CircleCurve::new(
            Circle::new(
                Frame::new(Point::new(major, 0.0, 0.0), -Direction::Y, Direction::X, T).unwrap(),
                minor,
                T,
            )
            .unwrap(),
        )
        .into();
        let revolved = RevolutionSurface::new(generator, Axis::Z, TAU).unwrap();
        let torus = TorusSurface::new(Torus::new(Frame::WORLD, major, minor, T).unwrap());

        for i in 0..12 {
            for j in 0..12 {
                let u = TAU * f64::from(i) / 12.0;
                let v = TAU * f64::from(j) / 12.0;
                let a = revolved.point_at(u, v, T).unwrap();
                let b = torus.point_at(u, v, T).unwrap();
                assert!(a.is_equal(b, T), "at ({u}, {v}): {a:?} vs {b:?}");
            }
        }
    }

    #[test]
    fn extruding_a_line_gives_a_plane_and_a_circle_gives_a_cylinder() {
        let line: Curve = LineCurve::segment(Point::ORIGIN, Point::new(0.0, 4.0, 0.0), T)
            .unwrap()
            .into();
        let sheet = ExtrusionSurface::new(line, Direction::Z, 3.0).unwrap();
        let plane = Plane::new(Frame::WORLD);
        for i in 0..=4 {
            for j in 0..=4 {
                let p = sheet
                    .point_at(4.0 * f64::from(i) / 4.0, 3.0 * f64::from(j) / 4.0, T)
                    .unwrap();
                assert!(plane.distance_to(p) < 1e-12 || p.x.abs() < 1e-12);
            }
        }

        let circle: Curve = CircleCurve::new(Circle::new(Frame::WORLD, 2.0, T).unwrap()).into();
        let tube = ExtrusionSurface::new(circle, Direction::Z, 5.0).unwrap();
        let cylinder = Cylinder::new(Frame::WORLD, 2.0, T).unwrap();
        for i in 0..8 {
            for j in 0..=4 {
                let p = tube
                    .point_at(TAU * f64::from(i) / 8.0, 5.0 * f64::from(j) / 4.0, T)
                    .unwrap();
                assert!(cylinder.contains(p, T));
            }
        }
    }

    #[test]
    fn degenerate_constructions_are_refused() {
        assert!(PlaneSurface::over(Plane::new(tilted()), (1.0, 1.0), (0.0, 1.0)).is_err());
        assert!(
            CylinderSurface::new(Cylinder::new(tilted(), 1.0, T).unwrap(), (2.0, 1.0)).is_err()
        );
        let circle: Curve = CircleCurve::new(Circle::new(tilted(), 1.0, T).unwrap()).into();
        assert!(RevolutionSurface::new(circle.clone(), Axis::Z, 0.0).is_err());
        assert!(RevolutionSurface::new(circle.clone(), Axis::Z, 7.0).is_err());
        assert!(RevolutionSurface::new(circle.clone(), Axis::Z, TAU).is_ok());
        assert!(ExtrusionSurface::new(circle.clone(), Direction::Z, 0.0).is_err());
        assert!(ExtrusionSurface::new(circle, Direction::Z, f64::NAN).is_err());
    }

    #[test]
    fn trimming_is_bounds_checked_and_agrees_with_its_basis() {
        let basis: SurfaceGeometry = patch().into();
        assert!(TrimmedSurface::new(basis.clone(), (0.2, 0.8), (0.3, 0.7), T).is_ok());
        assert!(TrimmedSurface::new(basis.clone(), (0.8, 0.2), (0.3, 0.7), T).is_err());
        assert!(TrimmedSurface::new(basis.clone(), (-0.5, 0.8), (0.3, 0.7), T).is_err());

        let trimmed = TrimmedSurface::new(basis.clone(), (0.2, 0.8), (0.3, 0.7), T).unwrap();
        assert_eq!(trimmed.domain(), ((0.2, 0.8), (0.3, 0.7)));
        for i in 0..=4 {
            for j in 0..=4 {
                let u = 0.2 + 0.6 * f64::from(i) / 4.0;
                let v = 0.3 + 0.4 * f64::from(j) / 4.0;
                assert!(
                    trimmed
                        .point_at(u, v, T)
                        .unwrap()
                        .is_equal(basis.point_at(u, v, T).unwrap(), T)
                );
            }
        }
        assert!(trimmed.point_at(0.1, 0.5, T).is_err());
    }

    /// A ball 3e-4 across restricted to part of its chart has its normal
    /// where the ball does, pointing away from the centre, and none at a
    /// pole: its tangents' cross product, some 1e-8, is read as the
    /// sphere reads it, not held to the confusion distance as a patch's.
    #[test]
    fn a_small_sphere_trimmed_has_the_sphere_s_normals() {
        use core::f64::consts::FRAC_PI_2;
        let r = 1.5e-4;
        let basis: SurfaceGeometry =
            SphereSurface::new(Sphere::new(Frame::WORLD, r, T).unwrap()).into();
        let trimmed =
            TrimmedSurface::new(basis.clone(), (0.1, 6.0), (-FRAC_PI_2, FRAC_PI_2), T).unwrap();
        for (u, v) in [(0.675, 0.694), (3.0, -1.2), (5.9, 1.5)] {
            let out = basis.point_at(u, v, T).unwrap() - Point::ORIGIN;
            let want = out * (1.0 / out.magnitude());
            for s in [&basis, &trimmed.clone().into()] {
                let n = s.normal_at(u, v, T).unwrap().vector();
                assert!(
                    (n - want).magnitude() <= 1e-12,
                    "{:?} at ({u}, {v})",
                    s.kind()
                );
            }
        }
        assert!(trimmed.normal_at(1.0, FRAC_PI_2, T).is_err());
    }

    #[test]
    fn transforms_move_surfaces_and_preserve_their_kind() {
        let t =
            Transform::rotation(Axis::X, 0.7) * Transform::translation(Vector::new(1.0, 2.0, 3.0));
        for s in every_surface() {
            let moved = s.transformed(&t, T).unwrap();
            assert_eq!(moved.kind(), s.kind());
            for (u, v) in interior(&s, 4) {
                let expected = t.apply(s.point_at(u, v, T).unwrap());
                assert!(
                    moved.point_at(u, v, T).unwrap().is_equal(expected, T),
                    "{:?} at ({u}, {v})",
                    s.kind()
                );
            }
        }
    }

    #[test]
    fn a_scaling_rescales_length_valued_parameters() {
        // A cylinder's v is a height, so it must rescale. Its u is an angle and
        // must not.
        let s: SurfaceGeometry =
            CylinderSurface::new(Cylinder::new(Frame::WORLD, 2.0, T).unwrap(), (0.0, 4.0))
                .unwrap()
                .into();
        let scaled = s
            .transformed(&Transform::scaling(Point::ORIGIN, 3.0, T).unwrap(), T)
            .unwrap();
        assert_eq!(scaled.domain(), ((0.0, TAU), (0.0, 12.0)));
        assert!(
            scaled
                .point_at(0.0, 12.0, T)
                .unwrap()
                .is_equal(Point::new(6.0, 0.0, 12.0), T)
        );
    }

    #[test]
    fn a_rational_patch_is_recognized_and_a_uniformly_weighted_one_is_not() {
        let g = patch();
        assert!(!g.is_rational());

        let w = core::f64::consts::FRAC_1_SQRT_2;
        let points: Vec<_> = [
            (Point::new(1.0, 0.0, 0.0), 1.0),
            (Point::new(1.0, 1.0, 0.0), w),
            (Point::new(0.0, 1.0, 0.0), 1.0),
            (Point::new(1.0, 0.0, 1.0), 1.0),
            (Point::new(1.0, 1.0, 1.0), w),
            (Point::new(0.0, 1.0, 1.0), 1.0),
        ]
        .iter()
        .map(|(p, w)| Weighted::new(*p, *w, T).unwrap())
        .collect();
        let arc = BSplineSurface::rational(
            KnotVector::clamped_uniform(1, 2).unwrap(),
            KnotVector::clamped_uniform(2, 3).unwrap(),
            ControlGrid::new(points, 2, 3).unwrap(),
        )
        .unwrap();
        assert!(arc.is_rational());
        // Each isoparametric line is an exact unit arc in the xy plane.
        for i in 0..=4 {
            for j in 0..=8 {
                let p = arc
                    .point_at(f64::from(i) / 4.0, f64::from(j) / 8.0, T)
                    .unwrap();
                assert_relative_eq!(p.x.hypot(p.y), 1.0, epsilon = 1e-14);
            }
        }
    }

    #[test]
    fn closure_and_periodicity_are_reported_correctly() {
        let s = every_surface();
        let expect = [
            (SurfaceKind::Plane, false, false, false, false),
            (SurfaceKind::Cylinder, true, false, true, false),
            (SurfaceKind::Cone, true, false, true, false),
            (SurfaceKind::Sphere, true, false, true, false),
            (SurfaceKind::Torus, true, true, true, true),
            (SurfaceKind::BSpline, false, false, false, false),
            (SurfaceKind::Revolution, true, true, true, true),
            (SurfaceKind::Extrusion, false, false, false, false),
            (SurfaceKind::Trimmed, false, false, false, false),
        ];
        for (surface, (kind, cu, cv, pu, pv)) in s.iter().zip(expect) {
            assert_eq!(surface.kind(), kind);
            assert_eq!(surface.is_closed_u(T), cu, "{kind:?} closed u");
            assert_eq!(surface.is_closed_v(T), cv, "{kind:?} closed v");
            assert_eq!(surface.is_periodic_u(), pu, "{kind:?} periodic u");
            assert_eq!(surface.is_periodic_v(), pv, "{kind:?} periodic v");
        }
    }

    /// A rational patch of unequal weights a million out has the partials
    /// of its twin at the origin, and its partials' rounding bounds hold
    /// them. Far out the sums run on the controls taken relative to the
    /// span's first one, the surface moved by it, whose partials are the
    /// same; a quotient rule fed the whole point beside the moved partials
    /// would be off by that point times the weights' derivatives.
    ///
    /// First the points lie on a grid of 1/1024 and the weights have a few
    /// bits, so each control moved by the span's first is exact and the
    /// twin made of the moved controls is summed from the same numbers: its
    /// partials are the far ones bit for bit, and its bounds, those of
    /// controls the size of the patch, are the far ones too. Then the
    /// weights and the shift have any digits, and the twin is the far
    /// patch's controls each moved back by the shift in one rounding. Moved
    /// by the shift or by the first control, each is the surface moved, its
    /// controls rounded once on the way, which both bounds count: the two
    /// differ by no more than both bounds and a
    /// [`PARTIAL`](crate::rounding::PARTIAL) of each. Both patches' partials
    /// are throughout those of [`bspline::rational_surface_derivatives`],
    /// bit for bit.
    #[test]
    fn a_rational_patch_a_million_out_has_its_twin_s_partials_within_their_bounds() {
        use crate::rounding::PARTIAL;
        let (nu, nv) = (5, 4);
        let (ku, kv) = (
            KnotVector::clamped_uniform(3, nu).unwrap(),
            KnotVector::clamped_uniform(2, nv).unwrap(),
        );
        let patch = |controls: Vec<Weighted<Point>>| {
            let grid = ControlGrid::new(controls, nu, nv).unwrap();
            BSplineSurface::rational(ku.clone(), kv.clone(), grid).unwrap()
        };
        let at = [
            (0.37, 0.21),
            (0.5, 0.5),
            (0.93, 0.77),
            (0.0, 1.0),
            (1.0, 0.0),
        ];
        let orders = (1..=3usize).flat_map(|n| (0..=n).map(move |k| (k, n - k)));
        let size = |p: Point| (p - Point::ORIGIN).magnitude();
        let check =
            |far: &BSplineSurface, twin: &dyn Fn(f64, f64) -> BSplineSurface, exact: bool| {
                for (u, v) in at {
                    let near = twin(u, v);
                    let (a, ea) = spline_partials(far, u, v, T).unwrap();
                    let (b, eb) = spline_partials(&near, u, v, T).unwrap();
                    for (surface, got) in [(far, a), (&near, b)] {
                        let want = bspline::rational_surface_derivatives(
                            &surface.u_knots,
                            &surface.v_knots,
                            &surface.grid,
                            u,
                            v,
                            3,
                            T,
                        )
                        .unwrap();
                        for (k, l) in orders.clone().chain([(0, 0)]) {
                            assert_eq!(got[k][l], want[k][l], "d{k}{l} at ({u}, {v})");
                        }
                    }
                    for (k, l) in orders.clone() {
                        let (x, y) = (a[k][l] - Point::ORIGIN, b[k][l] - Point::ORIGIN);
                        if exact {
                            assert_eq!(x, y, "d{k}{l} at ({u}, {v})");
                            assert_eq!(ea[k][l], eb[k][l], "bound on d{k}{l} at ({u}, {v})");
                        }
                        let bound = ea[k][l] + eb[k][l] + PARTIAL * (size(a[k][l]) + size(b[k][l]));
                        assert!(
                            (x - y).magnitude() <= bound,
                            "d{k}{l} at ({u}, {v}): {x:?} far, {y:?} near, bound {bound:e}"
                        );
                    }
                }
            };

        // On a grid of 1/1024, weights of a few bits, 2^20 out each way.
        let shape = |i: usize, j: usize| {
            #[allow(clippy::cast_precision_loss)]
            let (x, y) = (i as f64, j as f64);
            Vector::new(0.25 * x, 0.375 * y, (x - 2.0) * (y - 1.5) / 1024.0 * 37.0)
        };
        let weights = [1.0, 0.75, 1.5, 0.5, 1.25];
        let weight = |i: usize, j: usize| weights[i] * if j % 2 == 1 { 2.0 } else { 1.0 };
        let shift = Point::new(1_048_576.0, 1_048_576.0, -1_048_576.0);
        let controls = |by: Point, less: Vector| {
            (0..nu)
                .flat_map(|i| (0..nv).map(move |j| (i, j)))
                .map(|(i, j)| Weighted::new(by + (shape(i, j) - less), weight(i, j), T).unwrap())
                .collect::<Vec<_>>()
        };
        let far = patch(controls(shift, Vector::ZERO));
        let twin = |u: f64, v: f64| {
            let i = ku.span(u, T).unwrap() - 3;
            let j = kv.span(v, T).unwrap() - 2;
            patch(controls(Point::ORIGIN, shape(i, j)))
        };
        check(&far, &twin, true);

        // Weights and shift of any digits.
        let weights = [0.73, 0.3, 1.7, 0.9, 1.1];
        let shift = Vector::new(1.14e6, -0.72e6, 0.58e6);
        let mut stored = Vec::with_capacity(nu * nv);
        for (i, w) in weights.iter().enumerate() {
            for j in 0..nv {
                #[allow(clippy::cast_precision_loss)]
                let (x, y) = (i as f64, j as f64);
                let p = Point::new(0.31 * x, 0.37 * y, 0.11 * (x - 2.0) * (y - 1.3));
                let w = if j % 2 == 1 { w * 1.3 } else { *w };
                stored.push(Weighted::new(p + shift, w, T).unwrap());
            }
        }
        let moved = stored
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
        let moved = patch(moved);
        check(&patch(stored), &|_, _| moved.clone(), false);
    }

    #[test]
    fn a_sphere_is_not_periodic_in_latitude() {
        // Wrapping past a pole would land on the far side of the sphere, which
        // is a different point, so latitude stops rather than repeating.
        let s = SphereSurface::new(Sphere::new(Frame::WORLD, 1.0, T).unwrap());
        assert!(!s.is_periodic_v());
        assert!(s.point_at(0.0, core::f64::consts::PI, T).is_err());
    }
}
