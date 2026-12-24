//! Offsetting and sweeping: offset shape, thicken/shell, pipe, pipe-shell,
//! loft/thru-sections, draft angle, evolved, filling, normal projection.

// Debug output goes through `ogeom_core::diag`, never to stdout or stderr.
#![cfg_attr(
    not(test),
    warn(clippy::print_stderr, clippy::print_stdout, clippy::dbg_macro)
)]

mod bernstein;
pub mod draft;
pub mod feature;
pub mod fill;
pub(crate) mod fixed;
mod freeform;
pub mod loft;
pub mod middle;
pub mod open_chain;
mod past;
mod prism_until;
pub mod project;
pub mod shape;
pub mod sheet;
pub mod sweep;
pub mod text;
pub mod thick;
pub mod thread;
pub mod unfold;
mod vanishing;
pub mod wire2d;

/// `f` run, with how many corners its offsets moved along two nearly
/// tangent seats' mean normal, the move a fitted round's meeting with its
/// wall takes where the exact rebuild refuses.
#[cfg(feature = "test-hooks")]
#[doc(hidden)]
pub fn counting_near_tangent_corners<T>(f: impl FnOnce() -> T) -> (T, usize) {
    shape::counting_near_tangent_corners(f)
}

pub use draft::{DraftOptions, apply_draft, apply_draft_with, apply_parting_draft};
pub use feature::{Feature, feature_prism, feature_revol, feature_rib, feature_slot};
pub use fill::{FillBoundary, FillSide, Filled, make_filling, make_filling_n};
pub use loft::{
    make_guided_loft_solid_with_contacts, make_loft_solid, make_loft_solid_with_contacts,
    make_loft_solid_with_ends,
};
pub use middle::{MiddlePath, middle_path};
pub use open_chain::{Cap, Rib, make_rib, make_rib_with_web, thicken_open_wire};
pub use prism_until::{make_prism_until, make_prism_until_tapered};
pub use project::{Projected, normal_projection};
pub use shape::{
    Walls, make_thick_solid, make_thick_solid_sided, make_thick_solid_varying,
    make_thick_solid_with, move_faces, offset_faces, offset_shape, offset_shape_with,
};
pub use sheet::{
    LoftContact, LoftEnd, LoftEnds, RailContact, make_guided_loft_surface_with_contacts,
    make_guided_loft_surface_with_rails, make_loft_surface, make_loft_surface_with_contacts,
    make_loft_surface_with_ends, make_ruled, make_sweep_surface, make_sweep_surface_with_contacts,
    make_sweep_two_rails, make_sweep_two_rails_solid,
};
pub use sweep::{
    CertifiedPipe, PipeContact, PipeCorners, PipeEvolution, PipeLaw, PipeLaws, PipePlacement,
    SpineFunction, SpineLaw, make_evolved, make_helical_sweep, make_loft, make_loft_skinned,
    make_loft_skinned_aligned, make_loft_skinned_closed, make_pipe, make_pipe_sections,
    make_pipe_shell, make_pipe_shell_certified, make_pipe_shell_evolving, make_pipe_shell_law,
    make_pipe_shell_laws, make_pipe_shell_with, make_pipe_skinned, make_revolution,
    make_revolution_until, place_on_spine,
};
pub use text::make_text_faces;
pub use thick::{make_thick_sheet, make_thick_sheet_sided, offset_sheet};
pub use thread::{ThreadForm, make_thread};
pub use unfold::{Unfolded, UnfoldedBend, unfold_sheet};
pub use wire2d::{Join, offset_wire};
