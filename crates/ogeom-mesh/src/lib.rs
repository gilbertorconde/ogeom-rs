//! Tessellation. Discretize edges to a deflection tolerance, then build a
//! constrained Delaunay triangulation in each face's (u,v) parametric domain,
//! refine it, and attach the result to the face.
//!
//! Uses `spade` for CDT and refinement rather than ear-clipping: ear-clipping offers
//! no quality guarantees and cannot insert Steiner points, which curved surfaces
//! need.
//!
//! Also the spatial indexes over meshes and point clouds that inspection
//! asks of them: [`Bvh`] over triangles and [`PointIndex`] over points,
//! the sections of a mesh by planes ([`section()`]), and the shadow it casts
//! on one ([`shadow()`]), traced by the exact planar region engine in
//! [`planar`], and its curvature at each vertex ([`curvature()`]).

// Debug output goes through `ogeom_core::diag`, never to stdout or stderr.
#![cfg_attr(
    not(test),
    warn(clippy::print_stderr, clippy::print_stdout, clippy::dbg_macro)
)]

pub mod attach;
pub mod boolean;
pub mod bvh;
mod chart_regions;
pub mod curvature;
pub mod discretize;
pub mod editable;
pub mod hatch;
pub mod hollow;
pub mod parity;
pub mod planar;
pub mod point_index;
mod quantum;
pub mod section;
pub mod shadow;
pub mod simplify;
mod span_hull;
pub use span_hull::{chart_curve_hull, curve_hull, hold_chart_spans, hold_curve_spans};
mod sphere_trim;
mod tails;
pub mod thicken;
pub mod triangulate;
mod weld;

pub use attach::{Tessellated, polyline_of, tessellate, triangulation_of};
pub use boolean::{
    BoolKind, MeshBoolean, Quantum, Resolved, boolean, boolean_with_shape,
    resolve_self_intersections, resolve_self_intersections_with, self_intersections,
};
pub use bvh::{Bvh, Hit};
pub use curvature::{Curvature, NEIGHBOURS, curvature};
pub use discretize::{
    Deflection, Polyline, discretize, discretize_on_surface, discretize_planar, is_straight,
    is_straight_planar,
};
pub use editable::{
    Cap, Component, CutReport, Editable, Fairing, Fill, FillReport, OFFSET_EDGE_ANGLE,
    OFFSET_FARTHEST, OPTIMAL_UP_TO, OffsetReport, PASSES, RIM_CORNER, Remesh, RemeshReport, Rim,
    RimId, Side, SimplifyReport, Smooth, SmoothReport, SubdivideReport, Subdivision,
};
pub use hatch::hatch_face;
pub use hollow::{Grid, Hollowed, hollow};
pub use parity::{Lies, Line};
pub use planar::{Edge2, Loop2, region};
pub use point_index::{Neighbour, PointIndex};
pub use quantum::single_precision_quantum;
pub use section::{Chain, Section, section, sections};
pub use shadow::shadow;
pub use simplify::{Deviation, Simplified, Target, simplify};
pub use thicken::{Thicken, Thickened, thicken};
#[doc(hidden)]
pub use triangulate::EdgeSamples;
pub use triangulate::{
    EdgeAgreement, EdgeChords, FaceMesh, FaceMeshCache, FaceMeshCacheStats, WeldedMesh,
    edge_agreement_for, edge_chords_for, face_boundary, face_boundary_in_chart,
    face_boundary_in_chart_met, face_meshes_agreed_for, face_meshes_for, inside_boundary,
    inside_boundary_with, open_chart_ring, polyline_of_edge, triangulate, triangulate_face,
    triangulate_face_agreed, triangulate_face_kept, triangulate_face_with, triangulate_with_chords,
    triangulate_with_face_meshes, triangulate_with_faces,
};
#[doc(hidden)]
pub use triangulate::{
    RingShortfall, chart_periods, face_boundary_in_chart_held, open_chart_ring_held,
    shortfall_reason,
};
#[doc(hidden)]
pub use weld::weld_points;
