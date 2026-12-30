//! Building topology from geometry.
//!
//! One level above [`Model`]'s raw builders: these take geometry, derive the
//! topology it implies, check the invariants that need geometry to check, and
//! report history.
//!
//! # What "checked" means here
//!
//! [`Model::add_wire`] verifies that its children are edges. That is all it can
//! do, because it has no geometry. [`make_wire`] additionally verifies that
//! consecutive edges actually *meet*, which is the property that makes a wire
//! a connected path rather than a bag of edges, and which every algorithm
//! downstream assumes without checking. A wire whose edges do not join produces
//! a face with a gap in its boundary, and the first thing to notice is usually
//! a boolean, several operations later.

use ogeom_core::FastMap;
use ogeom_core::diag::{self, Channel};

use ogeom_core::{OgeomResult, Tolerances, ogeom_bail};
use ogeom_geom::{Curve, Curve3d, SurfaceGeometry};
use ogeom_math::{Point, Point2};
use ogeom_topo::{EdgeData, EdgeRepr, FaceData, Location, Model, Shape, ShapeType, VertexData};

use crate::history::{Built, History};

mod apart;
mod chart_branch;
mod edge;
mod face;
mod iso;
mod pcurve;
mod revolution;
mod ring_band;
mod solid;
mod wire;

pub use chart_branch::{belted_wire, chain_wire_branches, closed_at_poles, pole_rows};
pub(crate) use edge::charted_edge_curve;
pub use edge::{edge_vertices, make_edge, make_edge_between, make_vertex, placed_edge_curve};
pub(crate) use face::make_face_placed_on;
pub use face::{make_face, make_face_on, make_face_with_pcurves, make_natural_face};
pub use iso::surface_iso_u_curve;
use iso::{analytic_chart_of, iso_curve_parameter_at, seam_iso_u_curve, spin, surface_iso_axis};
pub use pcurve::{
    attach_pcurve, attach_seam, covers_whole_surface, trimmed_or_fitted_where_bare,
    trimmed_where_bare,
};
use revolution::surface_axis_origin;
pub use revolution::{
    make_apex_band, make_profile_revolution_band, make_revolution_band, rings_are_parallels,
};
use ring_band::circle_crossing_of;
pub use ring_band::{
    ColumnCut, make_band_between, make_band_of_rings, ring_column_cut, ring_start_point,
    same_ring_column, shortest_kept_piece, split_ring_at, split_ring_on_column,
};
#[cfg(test)]
use solid::enclosed_volume;
pub use solid::{
    NestedSolid, is_shell_closed, make_compound, make_compsolid, make_shell, make_solid,
    nested_solids, outer_solid,
};
pub use wire::{edges_turn, find_plane, is_wire_closed, make_polygon, make_wire};
pub(crate) use wire::{one_point, walked_back, wire_turn};

/// Roles a builder assigns, so a rebuild can match entities up.
pub mod roles {
    use ogeom_core::Role;

    /// The vertex an edge starts at.
    pub const EDGE_START: Role = Role::op_defined(0);
    /// The vertex an edge ends at.
    pub const EDGE_END: Role = Role::op_defined(1);
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used)]
mod tests;
