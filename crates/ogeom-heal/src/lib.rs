//! Shape healing: analysis, fixing and upgrading.
//!
//! Imported STEP and IGES geometry carries boundary slop, missing trims and
//! false same-parameter claims. Healing repairs those before the shape is
//! modelled with.

// Debug output goes through `ogeom_core::diag`, never to stdout or stderr.
#![cfg_attr(
    not(test),
    warn(clippy::print_stderr, clippy::print_stdout, clippy::dbg_macro)
)]

pub mod divide;
pub mod features;
pub mod fix;
pub mod fix_shape;
pub mod free_bounds;
mod free_gaps;
mod lacking;
mod pole;
pub mod reanchor;
pub mod remodel;
pub mod same_parameter;
pub mod seam;
pub mod small;
pub mod small_edges;
mod small_wires;
pub mod solid;
pub mod split;
mod tails;

pub mod canonical;
mod crossing;
pub mod reshape;
pub mod upgrade;

pub use canonical::{CanonicalReport, Simplified, canonical_simplify, recognize_surface};
pub use divide::{
    IsoLine, divide_by_angle, divide_by_area, divide_by_continuity, divide_face, to_bezier,
};
pub use features::{
    FoundFeature, find_chamfers, find_holes, find_loop_features, find_rounds, find_slots,
};
pub use fix::{FixedTrims, ReanchoredBoundaries, fix_face_pcurves, reanchor_boundaries};
pub use fix_shape::{FixReport, Fixed, fix_shape};
pub use free_bounds::{FreeBounds, free_bounds};
pub use ogeom_algo::join_seam_columns;
pub use reanchor::reanchor_periodic_rings;
pub use remodel::{restrict_degree, swept_to_elementary};
pub use reshape::Reshape;
pub use same_parameter::{SameParameterReport, repair_same_parameter};
pub use seam::seam_periodic_faces;
pub use small::{SmallFaces, fix_small_faces, remove_small_solids};
pub use small_edges::{SmallEdges, fix_small_edges};
pub use solid::solids_from_shells;
pub use split::{PieceOrigin, Projection, Split, SplitOptions, split_face, split_face_with};
pub use upgrade::{
    UnifyOptions, merge_edges, reduce_tolerances, same_domain, unify_same_domain,
    unify_same_domain_around, unify_same_domain_with,
};
