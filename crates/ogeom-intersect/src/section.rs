//! Where two surfaces meet: the one call.
//!
//! Everything else in this crate is a stage: closed forms, seeding, tracing,
//! fitting. This is the function an application calls, and the one `ogeom-bool`
//! builds on: give it two surfaces, get back what they do to each other,
//! with the analytic path taken where it exists and the marched-and-fitted
//! path where it does not. The caller does not choose; the pair does.
//!
//! # What a section curve carries
//!
//! Three descriptions, because three consumers: the curve in space for the
//! edge, and a pcurve per surface for the faces; face splitting happens in
//! parameter space, and a curve a face cannot express is one it cannot be
//! split along. Analytic results carry exact pcurves where the projection has
//! a closed form and `None` where it does not; fitted results always carry
//! fitted pcurves, because the tracer recorded the parameters as it walked.
//!
//! A pcurve here is **same-parameter** with its 3D curve: evaluating either at
//! the same `t` lands on the same point of the intersection. That is the claim
//! `docs/DATA_MODEL.md` §6 makes edges carry, and it is arranged here by
//! construction (the 2D curves inherit the 3D curve's own parameterization)
//! rather than asserted and repaired later.

use ogeom_core::{OgeomResult, Tolerances, ogeom_bail};
use ogeom_geom::{
    Circle2d, Curve, Curve2d as _, Curve3d, Ellipse2d, Line2d, Offset2d, PlanarCurve, Surface,
    SurfaceGeometry,
};
use ogeom_math::{Circle2, Ellipse2, Frame2, Point, Point2};

use crate::approx::approximate_branch;
use crate::contact::trace_tangential;
use crate::march::{Marching, TANGENTIAL_SINE, branches_from_touches, leaves_at_an_angle};
use crate::surface::{Meeting, surface_surface};

mod apart;
mod coincide;
mod drums;
mod exact;
mod marched;
mod pcurves;
mod planar;

use coincide::surfaces_coincide;
use drums::{ball_through_drum, near_parallel_drums, near_parallel_plane_drum};
use exact::exact_section;
pub(crate) use exact::{inside_box, touches_box};
use marched::marched;
use pcurves::exact_pcurve;
pub use pcurves::{exact_pcurve_of, exact_pcurve_over};
use planar::{axial_plane_revolution, plane_along_spline_lines};

/// How to intersect, when the general path runs.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct IntersectOptions {
    /// The tolerance the fitted curves are held to.
    pub tolerance: f64,
    /// The marching settings, for pairs with no closed form.
    pub marching: Marching,
}

/// The options for a model in millimetres:
/// [`IntersectOptions::for_tolerances`] at one millimetre per unit, a
/// tolerance of `1e-6` and a marching chord of `1e-4`. A model in another
/// unit wants `for_tolerances` with its own tolerances.
impl Default for IntersectOptions {
    fn default() -> Self {
        Self::for_tolerances(Tolerances::millimetres())
    }
}

impl IntersectOptions {
    /// The default options for a model in `tol`'s unit: fitted curves held to
    /// a millionth of a millimetre (`1e-6 / tol.scale()` model units), and
    /// [`Marching::for_tolerances`].
    ///
    /// At one millimetre per unit it is [`IntersectOptions::default`], bit
    /// for bit.
    #[must_use]
    pub fn for_tolerances(tol: Tolerances) -> Self {
        Self {
            tolerance: 1e-6 / tol.scale(),
            marching: Marching::for_tolerances(tol),
        }
    }
}

/// One curve of a section, with its parameter-space descriptions.
#[derive(Debug, Clone, PartialEq)]
pub struct SectionCurve {
    /// The curve in space.
    pub curve: Curve,
    /// The curve in the first surface's parameter space, where it has one.
    ///
    /// Always present for a fitted curve. For an exact curve, present when the
    /// projection has a closed form (a line on a plane, a circle on the
    /// cylinder it wraps) and `None` where it does not, which is a statement
    /// about the projection rather than about the curve.
    pub on_a: Option<PlanarCurve>,
    /// The same, on the second surface.
    pub on_b: Option<PlanarCurve>,
    /// How far this curve may sit from the true intersection.
    ///
    /// Zero for an exact curve. For a fitted one, the trace's chord tolerance
    /// plus the fit's reported error: the sum of the stated parts.
    pub tolerance: f64,
    /// Whether the curve came from a closed form.
    pub exact: bool,
    /// Whether it is a closed loop.
    pub closed: bool,
    /// Whether the surfaces *touch* along this curve rather than crossing
    /// it.
    ///
    /// A tangential contact is a real curve (the two surfaces meet there,
    /// and a drawing has to show it), but it carries no boundary parity:
    /// neither surface passes through the other, so nothing is inside on
    /// one side and outside on the other. Consumers that classify by
    /// crossing must leave these out of that arithmetic; consumers that
    /// draw or measure contact want them.
    pub tangential: bool,
}

/// What two surfaces do to each other.
#[derive(Debug, Clone, PartialEq)]
pub enum SurfaceIntersection {
    /// They do not meet.
    ///
    /// From the general path this means *no crossing was found at the seeding
    /// resolution*: a branch thinner than the sampling grid is found only from
    /// a border it pierces or from the approach of the surfaces near it, and
    /// the completeness instrument in `tests/support/coverage.rs` is what
    /// checks.
    Apart,
    /// They touch at isolated points without crossing.
    Touching(Vec<Point>),
    /// They meet along these curves.
    Along(Vec<SectionCurve>),
    /// They are the same surface wherever they overlap.
    Same,
}

/// Where two surfaces meet.
///
/// The analytic path answers the pairs with closed forms, exactly, with
/// tolerance zero. Every other pair is seeded, traced and fitted to
/// `options.tolerance`, after a pair without a closed form is first measured
/// for coincidence: two patches lying on one another to within
/// `options.tolerance` wherever they overlap are [`Same`]. One call, and the
/// pair decides the path.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if the options
/// are unusable, and [`OgeomError::Cancelled`](ogeom_core::OgeomError::Cancelled)
/// if the active progress watch was cancelled while it ran. A pair the
/// marcher finds nothing for is [`Apart`], not an error; see that variant
/// for what it can and cannot claim.
///
/// [`Apart`]: SurfaceIntersection::Apart
/// [`Same`]: SurfaceIntersection::Same
pub fn intersect_surfaces(
    a: &SurfaceGeometry,
    b: &SurfaceGeometry,
    options: IntersectOptions,
    tol: Tolerances,
) -> OgeomResult<SurfaceIntersection> {
    intersect_surfaces_within(a, b, (None, None), options, tol)
}

/// A rectangle of a surface's parameters, `((u0, u1), (v0, v1))`.
pub type ParameterWindow = ((f64, f64), (f64, f64));

/// [`intersect_surfaces`] with the marched path held to a window of each
/// surface's parameters.
///
/// Where the pair has a closed form the windows change nothing. Where it
/// is marched, seeding and tracing walk only each surface's window, so a
/// face trimmed from a larger patch is not seeded and traced over the
/// whole patch; a branch is followed to the window's edge and stops there.
/// The chart is untouched, so every pcurve returned means on the surface
/// what it would have meant without the window.
///
/// A window is clamped to its surface's domain in a direction that does
/// not repeat. In a periodic direction it is kept as given, so it may
/// straddle the seam and the walk reads it in the window's own period;
/// one that covers a period leaves that direction whole. A drum keeps its
/// turn whole that way and is narrowed along its axis alone; any other
/// surface with a periodic direction left whole is walked whole, since a
/// window does not wrap. `None` leaves that surface whole.
///
/// # Errors
///
/// As [`intersect_surfaces`].
pub fn intersect_surfaces_within(
    a: &SurfaceGeometry,
    b: &SurfaceGeometry,
    windows: (Option<ParameterWindow>, Option<ParameterWindow>),
    options: IntersectOptions,
    tol: Tolerances,
) -> OgeomResult<SurfaceIntersection> {
    ogeom_core::progress::finished(sectioned(a, b, windows, options, tol))
}

/// [`intersect_surfaces_within`], before the watch is asked whether it was
/// cancelled.
fn sectioned(
    a: &SurfaceGeometry,
    b: &SurfaceGeometry,
    windows: (Option<ParameterWindow>, Option<ParameterWindow>),
    options: IntersectOptions,
    tol: Tolerances,
) -> OgeomResult<SurfaceIntersection> {
    if !options.tolerance.is_finite() || options.tolerance <= 0.0 {
        ogeom_bail!(
            Construction,
            "a tolerance of {} is not a distance",
            options.tolerance
        );
    }
    // An offset of an analytic surface is met as that surface, on the
    // same chart, so its sections and their pcurves are the closed forms.
    let (a, b) = (
        &*crate::surface::spelled(a, tol),
        &*crate::surface::spelled(b, tol),
    );

    // Two equal spline patches are one surface. Deciding that by identity
    // keeps it exact: the sampled measure further down would also call
    // two fits within its tolerance of each other the same.
    if let (SurfaceGeometry::BSpline(x), SurfaceGeometry::BSpline(y)) = (a, b)
        && x == y
    {
        return Ok(SurfaceIntersection::Same);
    }

    // A plane all but along a drum's axis meets it in an ellipse
    // kilometres long, whose parameter is too coarse a ruler for the few
    // millimetres of it the drum's height holds: a crossing solved on it
    // lands tens of microns off. Over that height it is two lines.
    if let Some(sections) = near_parallel_plane_drum(a, b, tol) {
        return Ok(if sections.is_empty() {
            SurfaceIntersection::Apart
        } else {
            SurfaceIntersection::Along(sections)
        });
    }
    // Two planes over the windows their faces stand in are parallel or
    // not across those windows, not across a stored domain that for an
    // unbounded carrier runs a billion units: a face a few microns wide
    // carries a normal rounded to the machine epsilon over its width,
    // which across a billion units is a crossing.
    let met = match (a, b, windows) {
        (SurfaceGeometry::Plane(p), SurfaceGeometry::Plane(q), (Some(wp), Some(wq))) => {
            Ok(crate::surface::plane_plane_over(p, q, (wp, wq), tol))
        }
        _ => surface_surface(a, b, tol),
    };
    match met {
        Ok(Meeting::Apart) => Ok(SurfaceIntersection::Apart),
        Ok(Meeting::Same) => Ok(SurfaceIntersection::Same),
        Ok(Meeting::Touching(points)) => Ok(SurfaceIntersection::Touching(points)),
        Ok(Meeting::Along(curves)) => {
            let sections: Vec<SectionCurve> = curves
                .into_iter()
                .filter_map(|curve| exact_section(curve, a, b, tol))
                .collect();
            Ok(if sections.is_empty() {
                // Every curve fell outside the surfaces' stated extents: the
                // unbounded geometries meet, the surfaces as given do not.
                SurfaceIntersection::Apart
            } else {
                SurfaceIntersection::Along(sections)
            })
        }
        // No closed form for this pair. A pair the control net holds far
        // apart is apart: the marcher only starts where the surfaces cross
        // or come within the confusion distance of each other, and a pair
        // more than sixteen times the largest of its chord, the asked
        // tolerance and the confusion distance apart everywhere gives it
        // no such start ([`apart::proved_apart`]).
        Err(_)
            if apart::proved_apart(
                a,
                b,
                16.0 * options
                    .tolerance
                    .max(options.marching.chord)
                    .max(tol.confusion()),
            ) =>
        {
            Ok(SurfaceIntersection::Apart)
        }
        // Coincidence is measured next: the marcher seeds on sign changes,
        // and a pair that never separates has none, so what it would trace
        // over a coincident pair is noise under a section's name, and costs
        // seconds to produce.
        Err(_) if surfaces_coincide(a, b, options.tolerance, tol) => Ok(SurfaceIntersection::Same),
        // Otherwise the marcher, unless the pair is two drums all but
        // parallel.
        Err(_) => match near_parallel_drums(a, b, tol)
            .or_else(|| ball_through_drum(a, b, tol))
            .or_else(|| axial_plane_revolution(a, b, tol))
            .or_else(|| crate::extrusion::plane_extrusion(a, b, tol))
            .or_else(|| crate::extrusion::drum_extrusion(a, b, tol))
            .or_else(|| plane_along_spline_lines(a, b, tol))
        {
            Some(sections) if sections.is_empty() => Ok(SurfaceIntersection::Apart),
            Some(sections) => Ok(SurfaceIntersection::Along(sections)),
            None => marched(a, b, windows, options, tol),
        },
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used)]
mod tests;
