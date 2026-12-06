//! Arcs of one closed crease asked together (a pipe tee's junction loop the
//! boolean split into several edges, a drum's rim its wall's seam splits):
//! one round over the whole loop, as tangent edges asked in one request are
//! one feature. The march of any one arc runs the whole loop, so the loop
//! is rounded from its first arc's march; the arcs after it lie on the
//! crease that band rounded and go with it. A band marched for each arc
//! would round the loop once per arc, every band after the first standing
//! within its fit of the first.

use ogeom_algo::Built;
use ogeom_core::{OgeomError, OgeomResult, Tolerances};
use ogeom_topo::{Model, Shape, ShapeType, ancestors_of, explore_unique};

/// `once` rounded on `solid` where its edges, two or more at one radius,
/// lie on one closed crease between the same two faces: either they run
/// end to end round it, or the first edge's crease comes back to its start
/// and runs through every other edge. The result is the first edge's
/// marched band, which runs the loop, every other edge gone from the
/// result and deleted in the history. `None` otherwise, or where the band
/// leaves any of the other edges standing.
///
/// # Errors
///
/// As reading the edges and the march.
pub(crate) fn rounds(
    model: &mut Model,
    solid: &Shape,
    once: &[(Shape, f64)],
    tol: Tolerances,
) -> OgeomResult<Option<Built>> {
    let [(first, radius), rest @ ..] = once else {
        return Ok(None);
    };
    if rest.is_empty() || rest.iter().any(|(_, r)| r != radius) {
        return Ok(None);
    }
    // One pair of faces along every edge.
    let faces_of = |edge: &Shape| -> OgeomResult<Vec<Shape>> {
        let mut out: Vec<Shape> = Vec::new();
        for f in ancestors_of(model, solid, edge, ShapeType::Face)? {
            if !out.iter().any(|g| g.is_same(&f)) {
                out.push(f);
            }
        }
        Ok(out)
    };
    let pair = faces_of(first)?;
    if pair.len() != 2 {
        return Ok(None);
    }
    for (edge, _) in rest {
        let faces = faces_of(edge)?;
        if faces.len() != 2 || !faces.iter().all(|f| pair.iter().any(|g| g.is_same(f))) {
            return Ok(None);
        }
    }
    // A closed loop: every end met by exactly two of the edges.
    let mut ends: Vec<Shape> = Vec::new();
    for (edge, _) in once {
        let Some((a, b)) = ogeom_algo::edge_vertices(model, edge)? else {
            return Ok(None);
        };
        ends.push(a);
        ends.push(b);
    }
    let closes = ends
        .iter()
        .all(|v| ends.iter().filter(|w| w.is_same(v)).count() == 2);
    if !closes && !on_first_loop(model, solid, first, *radius, rest, tol)? {
        return Ok(None);
    }
    let mut scratch = model.clone();
    let Some(mut built) =
        super::marched_seats::rounds(&mut scratch, solid, &[(first.clone(), *radius)], false, tol)?
    else {
        return Ok(None);
    };
    let left = explore_unique(&scratch, &built.shape, ShapeType::Edge)?;
    for (edge, _) in rest {
        if !built.history.trace(edge).is_empty() || left.iter().any(|e| e.node() == edge.node()) {
            return Ok(None);
        }
        built.history.delete(edge);
    }
    *model = scratch;
    Ok(Some(built))
}

/// Whether `first`'s marched seat on `solid` is a crease that comes back to
/// its start and each of `rest` lies on it: the middle of each within a
/// thousand confusion distances of the crease. Two closed creases between
/// one pair of faces (two bores crossing right through each other) stand
/// far further apart than that.
///
/// # Errors
///
/// As reading the edges; a seat the march does not read is no loop.
fn on_first_loop(
    model: &Model,
    solid: &Shape,
    first: &Shape,
    radius: f64,
    rest: &[(Shape, f64)],
    tol: Tolerances,
) -> OgeomResult<bool> {
    use ogeom_geom::Curve3d as _;
    // Reading the seat may write a fitted host back wider; that is the
    // march's to do, on the model it rounds.
    let mut scratch = model.clone();
    let seat = match crate::marched::marched_seat(&mut scratch, solid, first, radius, tol) {
        Ok(seat) => seat,
        Err(e @ (OgeomError::Cancelled | OgeomError::Dangling(_))) => return Err(e),
        Err(_) => return Ok(false),
    };
    if !seat.loops {
        return Ok(false);
    }
    let near = tol.confusion() * 1e3;
    for (edge, _) in rest {
        let (curve, (lo, hi)) = crate::support::edge_curve(model, edge, tol)?;
        let middle = curve.point_at(f64::midpoint(lo, hi), tol)?;
        let foot = ogeom_algo::project_on_curve(&seat.guide, middle, 64, tol)?;
        if foot.distance > near {
            return Ok(false);
        }
    }
    Ok(true)
}
