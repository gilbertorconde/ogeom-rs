//! The stretch of a curve and the window of a surface a writer states,
//! held to the domain of what the file writes them over.
//!
//! A B-spline's formula ends at its knots, in a file as in this kernel, so
//! a stretch or window past them names no points of it: it is refused by
//! name. One past them by no more than the slack the kernel evaluates
//! within is the stretch to them, as the kernel evaluates it, and is
//! written clamped onto them. That slack is a curve's own
//! ([`Curve3d::normalize_parameter`]: the parametric tolerance, or four
//! ulps of the larger end where the knots are large) and a surface's
//! parametric tolerance. A periodic spline goes out unrolled over the one
//! period its knots span, so its stretch anywhere else, by however little,
//! is written as the spline's piece over that stretch
//! ([`BSplineCurve::segment`]): cut by knot insertion, the same curve at
//! every parameter of the stretch, which is the piece's whole domain. A
//! sweep or an offset of such a spline is written over its piece the same
//! way. Every other kind a writer states in its own parameter goes on past
//! its domain in the file, or repeats there, and its stretch is written as
//! given.

use ogeom_core::{OgeomResult, Tolerances, ogeom_bail};
use ogeom_geom::Curve3d;
use ogeom_geom::Surface as _;
use ogeom_geom::{
    BSplineCurve, Curve, ExtrusionSurface, OffsetCurve, OffsetSurface, RevolutionSurface,
    SurfaceGeometry,
};
use std::borrow::Cow;

/// A surface's window, its `u` range then its `v` range.
pub(crate) type Window = ((f64, f64), (f64, f64));

/// A spline and the stretch of it to write for `range`: the spline itself
/// over `range` clamped onto its knots, or a periodic spline's piece over
/// `range` and that piece's domain.
///
/// # Errors
///
/// [`OgeomError::Domain`](ogeom_core::OgeomError::Domain) if `range`
/// leaves the domain of a spline that is not periodic by more than the
/// kernel evaluates within, or covers more than one period of one that is.
pub(crate) fn spline_stretch(
    spline: &BSplineCurve,
    range: (f64, f64),
    tol: Tolerances,
) -> OgeomResult<(Cow<'_, BSplineCurve>, (f64, f64))> {
    let (lo, hi) = spline.domain();
    if spline.is_periodic() {
        if range.0 >= lo && range.1 <= hi {
            return Ok((Cow::Borrowed(spline), range));
        }
        let piece = spline.segment(range, tol)?;
        let stretch = piece.domain();
        return Ok((Cow::Owned(piece), stretch));
    }
    match (
        spline.normalize_parameter(range.0, tol),
        spline.normalize_parameter(range.1, tol),
    ) {
        (Ok(from), Ok(to)) => Ok((Cow::Borrowed(spline), (from, to))),
        _ => ogeom_bail!(
            Domain,
            "the range [{}, {}] leaves the curve's domain [{lo}, {hi}], where the B-spline's \
             knots end",
            range.0,
            range.1
        ),
    }
}

/// A curve a writer states in its own parameter, and the stretch of it to
/// write for `range`: a spline as [`spline_stretch`] gives it, an offset
/// over its basis so given, any other kind as it is.
///
/// # Errors
///
/// As [`spline_stretch`].
pub(crate) fn stated_stretch(
    curve: &Curve,
    range: (f64, f64),
    tol: Tolerances,
) -> OgeomResult<(Curve, (f64, f64))> {
    Ok(match curve {
        Curve::BSpline(spline) => {
            let (piece, stretch) = spline_stretch(spline, range, tol)?;
            (Curve::BSpline(piece.into_owned()), stretch)
        }
        Curve::Offset(offset) => {
            let (basis, stretch) = stated_stretch(offset.basis(), range, tol)?;
            if basis == *offset.basis() {
                (curve.clone(), stretch)
            } else {
                let moved = OffsetCurve::new(basis, offset.distance(), offset.reference())?;
                (Curve::Offset(Box::new(moved)), stretch)
            }
        }
        _ => (curve.clone(), range),
    })
}

/// The surface a writer states in its own parameters, and the window of it
/// to write for `u` by `v`: a spline patch with the window clamped onto its
/// knots, a sphere with its latitude clamped onto its poles, a sweep over
/// its curve's stretch as [`stated_stretch`] gives it (over a periodic
/// spline's piece where the window leaves the spline's period), an offset
/// over its basis so given, and a trim, which the file writes as its
/// basis, as its basis so given. Every other kind as it is.
///
/// # Errors
///
/// [`OgeomError::Domain`](ogeom_core::OgeomError::Domain) if the window
/// leaves a patch's knots, a sweep's spline's knots or a sphere's poles.
pub(crate) fn stated_window(
    surface: &SurfaceGeometry,
    u: (f64, f64),
    v: (f64, f64),
    tol: Tolerances,
) -> OgeomResult<(Cow<'_, SurfaceGeometry>, Window)> {
    let held = |name: &str, range: (f64, f64), (lo, hi): (f64, f64)| {
        let eps = tol.parametric();
        if range.0 >= lo - eps && range.1 <= hi + eps {
            Ok((range.0.max(lo), range.1.min(hi)))
        } else {
            ogeom_bail!(
                Domain,
                "{name} range [{}, {}] leaves [{lo}, {hi}]",
                range.0,
                range.1
            )
        }
    };
    Ok(match surface {
        SurfaceGeometry::BSpline(patch) => {
            let (du, dv) = patch.domain();
            (
                Cow::Borrowed(surface),
                (held("u", u, du)?, held("v", v, dv)?),
            )
        }
        SurfaceGeometry::Sphere(sphere) => (
            Cow::Borrowed(surface),
            (u, held("v", v, sphere.domain().1)?),
        ),
        SurfaceGeometry::Extrusion(e) => {
            let (curve, u) = stated_stretch(e.curve(), u, tol)?;
            if curve == *e.curve() {
                (Cow::Borrowed(surface), (u, v))
            } else {
                let swept = ExtrusionSurface::over(curve, e.direction(), e.domain().1)?;
                (
                    Cow::Owned(SurfaceGeometry::Extrusion(Box::new(swept))),
                    (u, v),
                )
            }
        }
        SurfaceGeometry::Revolution(r) => {
            let (curve, v) = stated_stretch(r.curve(), v, tol)?;
            if curve == *r.curve() {
                (Cow::Borrowed(surface), (u, v))
            } else {
                let swept = RevolutionSurface::over(curve, r.axis(), r.domain().0)?;
                (
                    Cow::Owned(SurfaceGeometry::Revolution(Box::new(swept))),
                    (u, v),
                )
            }
        }
        SurfaceGeometry::Offset(o) => match stated_window(o.basis(), u, v, tol)? {
            (Cow::Borrowed(_), window) => (Cow::Borrowed(surface), window),
            (Cow::Owned(basis), window) => {
                let moved = OffsetSurface::new(basis, o.distance())?;
                (Cow::Owned(SurfaceGeometry::Offset(Box::new(moved))), window)
            }
        },
        SurfaceGeometry::Trimmed(t) => match stated_window(t.basis(), u, v, tol)? {
            (Cow::Borrowed(_), window) => (Cow::Borrowed(surface), window),
            (Cow::Owned(basis), window) => (Cow::Owned(basis), window),
        },
        _ => (Cow::Borrowed(surface), (u, v)),
    })
}
