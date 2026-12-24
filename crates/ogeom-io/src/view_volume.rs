//! The one check every reader and writer of a saved view's volume applies.

use ogeom_core::{OgeomResult, Tolerances, ogeom_bail};
use ogeom_doc::ViewVolume;
use ogeom_math::{Direction, Handedness};

/// Refuse a volume no exchange format can state: a value that is not
/// finite, a window without positive extents, or a window that is not a
/// right-handed frame facing camera +Z.
///
/// The extents are tested as `!(x > 0.0)` so a NaN fails. The window's
/// axis is compared with +Z within the angular tolerance, the threshold
/// below which this kernel calls two directions the same: a file that
/// states `(0,0,1)` through a rounded normalisation still passes.
#[expect(
    clippy::neg_cmp_op_on_partial_ord,
    reason = "a NaN extent must fail the test"
)]
pub(crate) fn validate_view_volume(
    volume: &ViewVolume,
    view: &str,
    tol: Tolerances,
) -> OgeomResult<()> {
    let origin = volume.window.origin();
    let p = volume.projection_point;
    let values = [
        p.x,
        p.y,
        p.z,
        origin.x,
        origin.y,
        origin.z,
        volume.width,
        volume.height,
        volume.front,
        volume.back,
    ];
    if values.iter().any(|v| !v.is_finite()) {
        ogeom_bail!(
            Construction,
            "view '{view}' has a volume with a non-finite value"
        );
    }
    if !(volume.width > 0.0) || !(volume.height > 0.0) {
        ogeom_bail!(
            Construction,
            "view '{view}' has a window without a positive width and height"
        );
    }
    if !volume.window.z().is_equal(Direction::Z, tol)
        || volume.window.handedness() == Handedness::Left
    {
        ogeom_bail!(
            Construction,
            "view '{view}' has a window that is not a right-handed frame facing +Z"
        );
    }
    Ok(())
}
