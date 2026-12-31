//! Parametric geometry: the `Curve3d`, `Curve2d` and `Surface` traits plus every
//! concrete type behind them.
//!
//! The trait layer is the point: every intersection, projection and extrema
//! algorithm is written against an *adaptor*, so nothing downstream cares
//! whether the input is an analytic cylinder or a NURBS patch. Concrete types
//! implement the traits. Algorithms only ever see the traits.

// Debug output goes through `ogeom_core::diag`, never to stdout or stderr.
#![cfg_attr(
    not(test),
    warn(clippy::print_stderr, clippy::print_stdout, clippy::dbg_macro)
)]

pub mod convert;
pub mod curve;
pub mod curve2d;
pub mod fit;
pub mod project;
mod rounding;
pub mod span_hull;
pub mod surface;
pub mod traits;

pub use curve::{
    BSplineCurve, CircleCurve, Curve, CurveOnSurface, EllipseCurve, HelixCurve, HyperbolaCurve,
    LineCurve, OffsetCurve, ParabolaCurve, TrimmedCurve,
};
pub use curve2d::{
    BSpline2d, Circle2d, Ellipse2d, Hyperbola2d, Line2d, Offset2d, PlanarCurve, Trig2d, Trimmed2d,
    tangent_angle,
};
pub use project::{SurfaceProjection, SurfaceSeeds, project_on_surface, project_on_surface_from};
pub use surface::{
    BSplineSurface, ConeSurface, CylinderSurface, ExtrusionSurface, OffsetSurface, PlaneSurface,
    RevolutionSurface, SphereSurface, SurfaceGeometry, TorusSurface, TrimmedSurface, carried,
};
pub use traits::{
    Continuity, Curve2d, Curve3d, CurveKind, Reversible, Surface, SurfaceCurvature, SurfaceJet,
    SurfaceKind, Transformable, tangents_collapse,
};
