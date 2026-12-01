//! A surface's chart weighed as lengths, for a fit that holds space and
//! charts to one distance.

use ogeom_core::{OgeomResult, Tolerances};
use ogeom_math::{Point2, Weighted};

use crate::curve::Curve;
use crate::curve2d::BSpline2d;
use crate::surface::SurfaceGeometry;

/// How many model units one unit of each of `surface`'s parameters weighs
/// in a joint fit, along `u` and along `v`.
///
/// A joint fit ([`fit_points_joint`](super::fit_points_joint) and its
/// siblings) sets its chord-length parameters, its stations and the
/// residual held to the tolerance from one distance over space and the
/// charts together, so a chart's parameters must enter it as lengths, and
/// as the same lengths whatever the model's unit. A parameter that is a
/// length (a plane's, a cylinder's or cone's height, a line's, a
/// parabola's) is one already and weighs one. An angle, or a free-form
/// curve's or patch's parameter, keeps its value in every unit, and weighs
/// one millimetre per unit, read in model units. Taken as one model unit,
/// it would ask a chart in metres for a thousandth of the resolution it is
/// held to in millimetres, at many times the work. In millimetres every
/// weight is one.
#[must_use]
pub fn chart_weights(surface: &SurfaceGeometry, tol: Tolerances) -> (f64, f64) {
    let free = 1.0 / tol.scale();
    let weight = |length: bool| if length { 1.0 } else { free };
    let (u, v) = parameters_are_lengths(surface);
    (weight(u), weight(v))
}

/// Whether each of `surface`'s parameters, `u` and `v`, is a length.
fn parameters_are_lengths(surface: &SurfaceGeometry) -> (bool, bool) {
    match surface {
        SurfaceGeometry::Plane(_) => (true, true),
        SurfaceGeometry::Cylinder(_) | SurfaceGeometry::Cone(_) => (false, true),
        SurfaceGeometry::Sphere(_) | SurfaceGeometry::Torus(_) | SurfaceGeometry::BSpline(_) => {
            (false, false)
        }
        SurfaceGeometry::Revolution(s) => (false, parameter_is_length(s.curve())),
        SurfaceGeometry::Extrusion(s) => (parameter_is_length(s.curve()), true),
        SurfaceGeometry::Trimmed(s) => parameters_are_lengths(s.basis()),
        SurfaceGeometry::Offset(s) => parameters_are_lengths(s.basis()),
    }
}

/// Whether `curve`'s parameter is a length.
fn parameter_is_length(curve: &Curve) -> bool {
    match curve {
        Curve::Line(_) | Curve::Parabola(_) => true,
        Curve::Circle(_)
        | Curve::Ellipse(_)
        | Curve::Hyperbola(_)
        | Curve::BSpline(_)
        | Curve::Helix(_)
        | Curve::OnSurface(_) => false,
        Curve::Trimmed(c) => parameter_is_length(c.basis()),
        Curve::Offset(c) => parameter_is_length(c.basis()),
    }
}

/// A chart's samples scaled by its [`chart_weights`], as a joint fit takes
/// them.
#[must_use]
pub fn weighed_chart(image: &[Point2], (wu, wv): (f64, f64)) -> Vec<Point2> {
    image
        .iter()
        .map(|p| Point2::new(p.x * wu, p.y * wv))
        .collect()
}

/// A fitted image back in its chart's own parameters, undoing
/// [`weighed_chart`]. Weights of one return the image as it is.
///
/// # Errors
///
/// As [`BSpline2d::new`] and [`BSpline2d::rational`], for the image's own
/// knots and weights read back in its chart.
pub fn unweighed_chart(
    image: &BSpline2d,
    (wu, wv): (f64, f64),
    tol: Tolerances,
) -> OgeomResult<BSpline2d> {
    if wu == 1.0 && wv == 1.0 {
        return Ok(image.clone());
    }
    let control = image
        .control_points()
        .iter()
        .map(|held| {
            let p = held.point();
            Weighted::new(Point2::new(p.x / wu, p.y / wv), held.weight, tol)
        })
        .collect::<OgeomResult<Vec<_>>>()?;
    if image.is_rational() {
        BSpline2d::rational(image.knots().clone(), control)
    } else {
        let points = control.into_iter().map(Weighted::point).collect();
        BSpline2d::new(image.knots().clone(), points, tol)
    }
}
