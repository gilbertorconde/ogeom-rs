//! The revolution of a profile of several faces on both sides of its axis.

use super::*;

/// Revolve `profile` about `axis` through `angle` radians, as
/// [`ogeom_algo::make_revolution`] does, and also where `profile` is a
/// shell or compound of planar faces in the axis's plane lying on both
/// sides of the axis.
///
/// There the faces on each side turn together as the one-sided profile
/// does (a solid per face, glued along shared walls), and the two sides
/// are then joined by what their turns make together. A face on one side
/// passes through the other side's half-plane once the turn passes half a
/// revolution: where the two sides' solids then overlap (mirror images
/// turned a full revolution, or any pair whose bands of radius meet over
/// a common angle), every solid of both is fused into their union, as
/// [`fuse_all`](ogeom_bool::fuse_all) fuses them. Where they do not (a
/// turn of half a revolution or less, or bands that never meet), the two
/// sides stay separate solids in a compound.
///
/// History: each side's records (each profile edge generating the walls
/// it turns, each face its solid and caps), followed through the union
/// where there is one, so a wall the two sides make together is generated
/// by the edges of both; the profile generates the result.
///
/// # Errors
///
/// As [`ogeom_algo::make_revolution`] for a face or a one-sided profile;
/// for faces on both sides, as it refuses either side's faces, and as the
/// boolean.
pub fn make_revolution(
    model: &mut Model,
    profile: &Shape,
    axis: ogeom_math::Axis,
    angle: f64,
    tol: Tolerances,
) -> OgeomResult<Built> {
    let turned = super::both_sides::turned_both_sides(model, profile, axis, tol, |model, side| {
        ogeom_algo::make_revolution(model, side, axis, angle, tol)
    })?;
    match turned {
        Some(built) => Ok(built),
        None => ogeom_algo::make_revolution(model, profile, axis, angle, tol),
    }
}
