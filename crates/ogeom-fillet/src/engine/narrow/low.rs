//! A narrow passage between walls lower than the radius (ADR 0001, part
//! "Narrow passages, walls lower than the radius"): a through slot whose two
//! facing walls stand lower than the radius, so that no ball touches a wall
//! and the floor. Each wall's round is the far-edge round of amendment
//! "M5d": the ball rests on the floor and on the wall's top edge, and its
//! section closes on the crease between the floor and the wall. The fill is
//! the union of the two sections, as for any narrow passage.

use ogeom_core::{OgeomResult, Tolerances};
use ogeom_geom::{Curve, SurfaceGeometry};
use ogeom_math::{Aabb, Point, Vector};
use ogeom_topo::Model;

use super::super::Id;
use super::super::curved::Curved;
use super::super::trimmed::{faces_of, outward};
use super::{Band, Narrow, Needs, faces_at, padded};

/// The face's vertices, from its loops' edges.
fn corners_of(curved: &Curved, face: usize) -> Vec<Id> {
    let mut found: Vec<Id> = Vec::new();
    for (e, _) in curved.faces[face].loops.iter().flatten() {
        let Some(edge) = curved.edges.get(e) else {
            continue;
        };
        for v in [edge.ends.0, edge.ends.1] {
            if !found.contains(&v) {
                found.push(v);
            }
        }
    }
    found
}

/// How high the face `wall` reaches above the point `from` of its floor
/// edge: its highest vertex's height.
pub(super) fn height(curved: &Curved, wall: usize, from: Point, up: Vector) -> f64 {
    corners_of(curved, wall)
        .iter()
        .map(|v| (curved.points[v] - from).dot(up))
        .fold(0.0, f64::max)
}

/// A wall lower than the radius: a rectangle square to the floor standing
/// `h` above its floor edge `pa` .. `pb`, its top edge straight and the face
/// past it a plane facing up. The wall's top edge and that face.
fn low_wall(
    curved: &Curved,
    wall: usize,
    (pa, pb): (Point, Point),
    up: Vector,
    h: f64,
    tol: Tolerances,
) -> Option<usize> {
    let (eps, ang) = (tol.confusion(), tol.angular());
    let [l] = &curved.faces[wall].loops[..] else {
        return None;
    };
    if l.len() != 4 {
        return None;
    }
    let corners = corners_of(curved, wall);
    let wanted = [pa, pb, pa + up * h, pb + up * h];
    if corners.len() != 4
        || !wanted
            .iter()
            .all(|w| corners.iter().any(|v| curved.points[v].distance(*w) <= eps))
    {
        return None;
    }
    let (ta, tb) = (pa + up * h, pb + up * h);
    let top = l.iter().map(|(e, _)| *e).find(|e| {
        let ends = curved.edges[e].ends;
        let (p, q) = (curved.points[&ends.0], curved.points[&ends.1]);
        (p.distance(ta) <= eps && q.distance(tb) <= eps)
            || (p.distance(tb) <= eps && q.distance(ta) <= eps)
    })?;
    if !matches!(curved.edges[&top].curve, Curve::Line(_)) {
        return None;
    }
    let [f0, f1] = faces_of(curved, top)[..] else {
        return None;
    };
    let over = if f0 == wall { f1 } else { f0 };
    let SurfaceGeometry::Plane(_) = &curved.faces[over].surface else {
        return None;
    };
    outward(curved, over, ta)
        .is_some_and(|n| n.dot(up) >= 1.0 - ang)
        .then_some(over)
}

/// The passage two facing walls lower than the radius make, or `None` where
/// it is not this case.
///
/// The case: two straight floor edges along walls square to the floor
/// facing each other `w` apart over the same run, each wall a rectangle
/// `h < r` high under a plane facing up. Its ball rests on the floor and
/// on the top edge, touching the floor `d = sqrt(h (2 r - h))` out from the
/// wall. Both touches lie on the floor (`d < w`), and the two sections meet
/// over it (`w <= d + d'`). The ends are flush on end faces square to the
/// edges. Nothing of the solid but the passage's faces stands in the box of
/// the two balls rolling the run, which holds both sections.
#[allow(
    clippy::too_many_arguments,
    reason = "the passage as the caller has read it"
)]
pub(super) fn reach(
    model: &Model,
    curved: &Curved,
    ids: &[Id],
    edges: &[ogeom_topo::Shape],
    floor: usize,
    walls: &[usize],
    up: Vector,
    radius: f64,
    tol: Tolerances,
) -> OgeomResult<Option<Narrow>> {
    let (eps, ang) = (tol.confusion(), tol.angular());
    let ([a, b], [wa, wb]) = (ids, walls) else {
        return Ok(None);
    };
    let line = |e: Id| {
        let edge = &curved.edges[&e];
        let Curve::Line(_) = &edge.curve else {
            return None;
        };
        Some((curved.points[&edge.ends.0], curved.points[&edge.ends.1]))
    };
    let (Some(ea), Some(mut eb)) = (line(*a), line(*b)) else {
        return Ok(None);
    };
    let len = ea.0.distance(ea.1);
    let along = (ea.1 - ea.0) / len;
    if (eb.1 - eb.0).dot(along) < 0.0 {
        eb = (eb.1, eb.0);
    }
    let (Some(na), Some(nb)) = (outward(curved, *wa, ea.0), outward(curved, *wb, eb.0)) else {
        return Ok(None);
    };
    let w = (eb.0 - ea.0).dot(na);
    // Facing, over the same run.
    if na.dot(nb) > -1.0 + ang
        || w <= eps
        || (eb.0 - ea.0 - na * w).magnitude() > eps
        || (eb.1 - ea.1 - na * w).magnitude() > eps
    {
        return Ok(None);
    }
    let mut tops = Vec::with_capacity(2);
    let mut reach = [0.0; 2];
    for (k, (wall, e)) in [(*wa, ea), (*wb, eb)].into_iter().enumerate() {
        let h = height(curved, wall, e.0, up);
        if h <= eps || h >= radius - eps {
            return Ok(None);
        }
        let Some(over) = low_wall(curved, wall, e, up, h, tol) else {
            return Ok(None);
        };
        tops.push((over, h));
        reach[k] = (h * 2.0f64.mul_add(radius, -h)).sqrt();
    }
    // Each ball touches the floor, and the two sections meet over it.
    if reach.iter().any(|d| *d >= w - eps) || w > reach[0] + reach[1] + eps {
        return Ok(None);
    }
    // Open ends, flush on end faces square to the edges.
    let mut ours = vec![floor, *wa, *wb, tops[0].0, tops[1].0];
    for (k, e) in ids.iter().enumerate() {
        let ends = curved.edges[e].ends;
        let start = curved.points[&ends.0];
        let dir = (curved.points[&ends.1] - start) / len;
        for (v, out) in [(ends.0, -dir), (ends.1, dir)] {
            let [end] = faces_at(curved, v, &[floor, walls[k]])[..] else {
                return Ok(None);
            };
            let SurfaceGeometry::Plane(_) = &curved.faces[end].surface else {
                return Ok(None);
            };
            if !outward(curved, end, curved.points[&v]).is_some_and(|n| n.dot(out) >= 1.0 - ang) {
                return Ok(None);
            }
            ours.push(end);
        }
    }
    ours.sort_unstable();
    ours.dedup();
    // The two balls rolling the run: across from where the first stands
    // behind its wall's top edge to where the second does, up to their
    // tops.
    let margin = radius * 1e-3 + eps * 10.0;
    let behind = [radius - reach[0], radius - reach[1]];
    let room: [Point; 8] = core::array::from_fn(|i| {
        let t = if i & 4 == 0 { 0.0 } else { len };
        let s = if i & 2 == 0 {
            -behind[0]
        } else {
            w + behind[1]
        };
        let z = if i & 1 == 0 { 0.0 } else { 2.0 * radius };
        ea.0 + along * t + na * s + up * z
    });
    let Some(room) = padded(&room, margin) else {
        return Ok(None);
    };
    if !clear(model, curved, &room, &ours, ids, tol)? {
        return Ok(None);
    }
    let bands = [(*a, *wa, ea, na, tops[0].1), (*b, *wb, eb, nb, tops[1].1)]
        .into_iter()
        .map(|(edge, wall, (start, end), inward, h)| Band {
            edge,
            wall,
            start,
            along: (end - start) / start.distance(end),
            len: start.distance(end),
            inward,
            lead: [0.0; 2],
            reaches: Vec::new(),
            trims: Vec::new(),
            top: Some(h),
        })
        .collect();
    Ok(Some(Narrow {
        needs: Needs::BlendMade,
        up,
        radius,
        bands,
        pivots: Vec::new(),
        corners: Vec::new(),
        stops: Vec::new(),
        shapes: ids.iter().copied().zip(edges.iter().cloned()).collect(),
    }))
}

/// Whether nothing of the solid but the faces `ours` stands in `room`, and
/// none of their edges but the request's and those between two of them.
fn clear(
    model: &Model,
    curved: &Curved,
    room: &Aabb,
    ours: &[usize],
    asked: &[Id],
    tol: Tolerances,
) -> OgeomResult<bool> {
    for (fi, face) in curved.faces.iter().enumerate() {
        if !ours.contains(&fi)
            && room.intersects(&ogeom_algo::shape_bounds(model, &face.shape, tol)?)
        {
            return Ok(false);
        }
    }
    for &fi in ours {
        for (e, _) in curved.faces[fi].loops.iter().flatten() {
            if asked.contains(e) {
                continue;
            }
            let between = faces_of(curved, *e);
            if between.len() == 2 && between.iter().all(|f| ours.contains(f)) {
                continue;
            }
            if room.intersects(&ogeom_algo::shape_bounds(
                model,
                &curved.edges[e].shape,
                tol,
            )?) {
                return Ok(false);
            }
        }
    }
    Ok(true)
}
