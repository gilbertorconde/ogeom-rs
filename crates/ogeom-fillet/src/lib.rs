//! Blending: constant- and variable-radius edge fillets, vertex blends, chamfers,
//! and their 2D counterparts.

// Debug output goes through `ogeom_core::diag`, never to stdout or stderr.
#![cfg_attr(
    not(test),
    warn(clippy::print_stderr, clippy::print_stdout, clippy::dbg_macro)
)]

pub mod analyse;
mod asym;
mod asym_law;
mod between;
mod blame;
mod blend;
pub mod bridge;
pub mod chamfer;
mod chamfer_corner;
mod chamfer_marched;
mod chamfer_overflow;
mod chamfer_sphere;
mod compound;
mod contact_region;
pub mod corner2d;
mod cusp;
mod engine;
pub mod facepair;
pub mod fillet;
mod fits;
mod hugged;
mod law;
mod limit;
pub mod march;
mod marched;
mod pair_marched;
mod pinched;
mod refit;
mod request;
mod rim_arc;
#[allow(
    dead_code,
    reason = "the blend engine's sections and vertex blends, which its phases call"
)]
mod round;
mod setback;
mod sharp;
pub mod sheet;
mod sheet_curved;
mod support;
mod tangent_chain;
mod trims;
mod turned_pole;
mod wrap;

/// `f` run with every closed round band it fits held to its seats, as a
/// band is fitted again where its tool boolean refuses one that stands past
/// them: refitted at a tenth of its target wherever a rail stands past its
/// seat by more than a quarter of it.
#[cfg(feature = "test-hooks")]
#[doc(hidden)]
pub fn holding_closed_bands_to_seats<T>(f: impl FnOnce() -> T) -> T {
    marched::holding_to_seats(f)
}

pub use analyse::{
    BlendContact, FaceCurvature, FaceCurvatureProbe, ProbeCounts, analyse_blend, face_curvature_at,
    face_curvature_samples,
};
pub use asym::RoundProfile;
pub use blame::BlendRefusal;
pub use bridge::{End, make_blend_curve, make_blend_surface};
pub use chamfer::Chamfer;
pub use chamfer_corner::ChamferCorner;
pub use corner2d::{chamfer_corner_2d, fillet_corner_2d};
pub use engine::vertex::round_vertex;
pub use facepair::blend_faces;
pub use fillet::{FilletCorner, Overflow};
pub use law::RadiusLaw;
pub use limit::{BlendLimit, LIMIT_PROBES, LIMIT_SAMPLES, LIMIT_TOLERANCE, LawStation};
pub use march::{
    BlendStop, MarchedBlend, Sides, march_blend, march_blend_seeded, march_blend_sided,
};
pub use ogeom_algo::{FillBoundary, FillSide, Filled, make_filling_n};
pub use request::{BlendRequest, BlendSection, Vary};
pub use setback::{Setbacks, round_vertex_setback};
pub use sharp::round_vertex_setback_sharp;
pub use sheet::{fillet_faces, fillet_sheet_edges};
pub use tangent_chain::{
    ChainRules, TANGENT_CHAIN_ANGLE, tangent_chain, tangent_chain_with, tangent_faces,
    tangent_faces_with,
};
