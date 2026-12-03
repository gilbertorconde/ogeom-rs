//! Turning a profile of several faces that lie on both sides of the axis.

use ogeom_algo::{Built, History};
use ogeom_core::{OgeomResult, Tolerances};
use ogeom_math::{Axis, Point};
use ogeom_mesh::Deflection;
use ogeom_topo::{Filter, Model, Shape, ShapeType, explore};

/// Turn `profile` about `axis` where it is a shell or compound of faces
/// lying on both sides of the axis: the faces on each side turned together
/// by `turn` (which takes a compound of faces all on one side), then the
/// two sides' solids kept apart where they do not overlap, and fused into
/// their union where they do. `None` where the profile is one face, or its
/// faces lie on one side, or one face reaches across the axis: the caller's
/// own path takes those.
///
/// Turned about one axis, a face on one side passes through the half-plane
/// of the other side, so the two sides' turns may overlap (a full turn of
/// mirror images, or any pair whose bands of radius meet over a common
/// angle). The overlap is read off the solids themselves: a common volume
/// of more than a millionth of the smaller.
///
/// History: each side's, joined, then followed through the union where
/// there is one; the profile generates the result.
pub(crate) fn turned_both_sides(
    model: &mut Model,
    profile: &Shape,
    axis: Axis,
    tol: Tolerances,
    mut turn: impl FnMut(&mut Model, &Shape) -> OgeomResult<Built>,
) -> OgeomResult<Option<Built>> {
    if !matches!(
        model.kind_of(profile)?,
        ShapeType::Shell | ShapeType::Compound
    ) {
        return Ok(None);
    }
    let faces = explore(model, profile, Filter::OfType(ShapeType::Face))?;
    let Some(first) = faces.first() else {
        return Ok(None);
    };
    let (_, normal) = ogeom_algo::face_normal(model, first, tol)?;
    let across = axis.direction.vector().cross(normal);
    if across.magnitude() <= tol.angular() {
        return Ok(None);
    }
    let across = across / across.magnitude();
    let near = tol.confusion() * 10.0;
    let (mut ahead, mut behind) = (Vec::new(), Vec::new());
    for face in &faces {
        let (mut plus, mut minus) = (false, false);
        for point in face_samples(model, face, tol)? {
            let side = (point - axis.location).dot(across);
            plus |= side > near;
            minus |= side < -near;
        }
        match (plus, minus) {
            (true, false) => ahead.push(face.clone()),
            (false, true) => behind.push(face.clone()),
            _ => return Ok(None),
        }
    }
    if ahead.is_empty() || behind.is_empty() {
        return Ok(None);
    }
    let mut history = History::new();
    let mut sides: Vec<Shape> = Vec::with_capacity(2);
    for side in [ahead, behind] {
        let group = ogeom_algo::make_compound(model, &side)?.shape;
        let built = turn(model, &group)?;
        history = history.joined(built.history);
        sides.push(built.shape);
    }
    let solids: Vec<Vec<Shape>> = sides
        .iter()
        .map(|s| explore(model, s, Filter::OfType(ShapeType::Solid)))
        .collect::<OgeomResult<_>>()?;
    let shape = if overlap(model, &solids[0], &solids[1], tol)? {
        let all: Vec<Shape> = solids.into_iter().flatten().collect();
        let fused = ogeom_bool::fuse_all(model, &all, tol)?;
        history = history.then(&fused.history);
        fused.shape
    } else {
        let gathered = ogeom_algo::make_compound(model, &sides)?;
        history = history.joined(gathered.history);
        gathered.shape
    };
    history.generate(profile, shape.clone());
    Ok(Some(Built::new(shape, history)))
}

/// Whether a solid of `a` and one of `b` share a volume of more than a
/// millionth of the smaller of the two.
fn overlap(model: &mut Model, a: &[Shape], b: &[Shape], tol: Tolerances) -> OgeomResult<bool> {
    let deflection = Deflection::for_tolerances(tol);
    for x in a {
        let bx = ogeom_algo::shape_bounds(model, x, tol)?;
        for y in b {
            let by = ogeom_algo::shape_bounds(model, y, tol)?;
            if !bx.intersects(&by) {
                continue;
            }
            let common = ogeom_bool::common(model, x, y, tol)?.shape;
            if explore(model, &common, Filter::OfType(ShapeType::Solid))?.is_empty() {
                continue;
            }
            let shared = ogeom_algo::volume_properties(model, &common, deflection, tol)?
                .mass
                .abs();
            let least = ogeom_algo::volume_properties(model, x, deflection, tol)?
                .mass
                .abs()
                .min(
                    ogeom_algo::volume_properties(model, y, deflection, tol)?
                        .mass
                        .abs(),
                );
            if shared > least * 1e-6 {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// A few points along each edge of a face where it stands.
fn face_samples(model: &Model, face: &Shape, tol: Tolerances) -> OgeomResult<Vec<Point>> {
    use ogeom_geom::Curve3d as _;
    let mut out = Vec::new();
    for edge in explore(model, face, Filter::OfType(ShapeType::Edge))? {
        let Some((curve, (lo, hi))) = ogeom_algo::placed_edge_curve(model, &edge, tol)? else {
            continue;
        };
        for k in 0..=8 {
            out.push(curve.point_at(lo + (hi - lo) * f64::from(k) / 8.0, tol)?);
        }
    }
    Ok(out)
}
