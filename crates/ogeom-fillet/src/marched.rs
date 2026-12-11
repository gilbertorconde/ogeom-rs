//! The marched fillet: a rolling-ball blend whose seat has no closed form,
//! carried all the way to topology.
//!
//! [`march_blend`](crate::march_blend) solves the ball's two contact points
//! station by station; this module turns those stations into the same wedge
//! the closed-form blends build. The blend face is a surface fitted through
//! the ball's own arcs, its rails are the surface's own border iso-curves,
//! and the legs are patches of the hosts' *own* surfaces (exact geometry
//! bounded by fitted rails), so the boolean's same-domain resolution melts
//! them exactly as it melts a closed-form wedge's.
//!
//! The chart discipline that makes it sound: the marcher *solves* the
//! contact parameters rather than projecting, so a pcurve fitted through
//! them at the grid's own parameters is same-parameter by construction; the
//! blend chart's rail images are straight iso rows; and the apex ring's
//! images come from closed-form inversion on the host charts, unwrapped for
//! continuity.

use crate::law::Profile;
use crate::march::{BlendStop, Sides, march_blend_seeded};
use crate::support::{edge_curve, face_from_edges};
use ogeom_algo::Built;
use ogeom_core::diag::Channel;
use ogeom_core::{OgeomResult, Tolerances, ogeom_bail};
use ogeom_geom::Curve3d as _;
use ogeom_geom::{Curve, PlanarCurve, SurfaceGeometry};
use ogeom_intersect::Marching;
use ogeom_math::{Point, Point2, Vector, solve};
use ogeom_topo::{Filter, Model, NodeData, Orientation, Shape, ShapeType, explore};

/// How many samples cross each blend arc.
const ACROSS: usize = 17;

/// How many samples along an edge's guide its seat is read at, as the apex
/// ring's image is.
const GUIDE_SAMPLES: u32 = 256;

/// How far, in radii, an open spline crease is continued past each end:
/// the march runs on into the continuation, and a run-out's caps and its
/// crease stand on it.
const CREASE_REACH: f64 = 8.0;

/// How far, in radii, a fitted host patch is continued past each open
/// side: room for the ball to roll out through the wall it meets.
pub(crate) const HOST_REACH: f64 = 6.0;

/// How far, in radii, a wall swept from a fitted profile has its profile
/// continued: twice the crease's reach, so a crease continuation that
/// runs across the profile at a slant meets the wall over its whole
/// length.
const WALL_REACH: f64 = 2.0 * CREASE_REACH;

thread_local! {
    /// Whether marched bands run out past an end face they lean into
    /// ([`carried_past_ends`]).
    static CARRIED_PAST: core::cell::Cell<bool> = const { core::cell::Cell::new(false) };
    /// Whether marched bands stop just past their crease's ends
    /// ([`held_to_crease`]).
    static HELD_TO_CREASE: core::cell::Cell<bool> = const { core::cell::Cell::new(false) };
}

/// `f` run with each marched band's fitted guide held to a quarter of its
/// crease's length past each end, never run out farther: a band its
/// caller trims back inside the crease, whose ball farther on would roll
/// over a fitted host's continuation where no seat holds.
pub(crate) fn held_to_crease<T>(f: impl FnOnce() -> T) -> T {
    struct Restore(bool);
    impl Drop for Restore {
        fn drop(&mut self) {
            HELD_TO_CREASE.with(|flag| flag.set(self.0));
        }
    }
    let _restore = Restore(HELD_TO_CREASE.with(|flag| flag.replace(true)));
    f()
}

/// `f` run with marched bands carried past their ends: a straight crease
/// and a cylinder or cone host over a height range are read on past the
/// edge, and where the crease runs on into the material across one planar
/// face at its end, the band runs out there and its wedge is clipped by
/// that face's plane, so the face trims the band and keeps all it holds.
/// A band stopped at such a vertex instead caps in its section's own
/// plane, which leans off the face wherever the crease does and cuts into
/// it or falls short of it.
pub(crate) fn carried_past_ends<T>(f: impl FnOnce() -> T) -> T {
    struct Restore(bool);
    impl Drop for Restore {
        fn drop(&mut self) {
            CARRIED_PAST.with(|flag| flag.set(self.0));
        }
    }
    let _restore = Restore(CARRIED_PAST.with(|flag| flag.replace(true)));
    f()
}

/// Whether [`carried_past_ends`] is at work on this thread.
fn carried_past() -> bool {
    CARRIED_PAST.with(core::cell::Cell::get)
}

mod ball;
mod band_fit;
mod chart;
mod closed_band;
mod continuation;
mod crease;
mod held_band;
mod legs;
mod open_band;
mod seat;
#[cfg(test)]
mod tests;
mod wedge;

use ball::{
    ACROSS_CONIC, CONIC_AIM, Station, conic_point, conic_samples, conic_sections, conic_stations,
};
pub(crate) use ball::{Ball, Chord, ConicWeight, conic_section, touching_ball};
pub(crate) use band_fit::{band_fit_target, conic_fit_met, fit_open_band};
use band_fit::{fit_closed_conic, fit_open_band_by, fit_open_conic, fit_open_ruled, widen_edge};
use chart::{averaged_chordal, chart_area, period_of, period_v_of, windowed};
pub(crate) use chart::{chart_of, ruled_on};
pub(crate) use closed_band::{
    closed_band_wedge, fit_closed_band, holding_to_seats, owned_once, watching_strays,
};
pub(crate) use continuation::continued_patch;
use continuation::{
    arc_run_out, continued_curve, crease_continued, crease_loop, ends_apart,
    loop_through_neighbours,
};
pub(crate) use crease::{
    crease_convexity, crease_terminates_at, face_normal_near, face_normal_within,
};
use crease::{crease_runs_behind, stored_end, wall_holding};
pub(crate) use held_band::build_held_band_by;
use legs::{RailPieces, host_leg};
use open_band::open_runout_wedge;
pub(crate) use open_band::{build_open_band, open_ruled_wedge};
use seat::marched_seat_over;
pub(crate) use seat::{MarchedSeat, marched_seat};
pub(crate) use wedge::{marched_fillet_law, marched_wedge, run_out_guide};
