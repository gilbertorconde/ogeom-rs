//! Both rails on a shared triangle have run out at the *same* flush
//! face. Each surviving strip has one rail and two conics meeting there.

use super::*;
use ogeom_geom::Curve3d as _;

pub(super) struct CommonCap {
    pub vertex: Id,
    pub shared: usize,
    pub face: usize,
    pub base: Id,
    pub ends: [End; 2],
}

pub(super) struct End {
    pub edge: Id,
    pub far: Id,
    pub hit: Point,
    pub range: (f64, f64),
    pub conics: [Option<Curve>; 2],
}

impl CommonCap {
    pub fn end(&self, edge: Id) -> Option<&End> {
        self.ends.iter().find(|e| e.edge == edge)
    }
}

/// A reversed rail alone is not enough: a side collision can require
/// rolling on the edge instead. Check incidence at all three vertices,
/// the on-face feet before the collision, and the two remaining rails.
pub(super) fn read(
    planar: &Planar,
    seats: &FastMap<(Id, Id), Seat>,
    sections: &FastMap<Id, (PlanarSection, f64)>,
    corners: &FastMap<(usize, Id), Point>,
    shared: usize,
    reach: f64,
    tol: Tolerances,
) -> OgeomResult<Option<CommonCap>> {
    let triangle = &planar.faces[shared];
    if triangle.corners.len() != 3 || !triangle.holes.is_empty() {
        return Ok(None);
    }
    let seat = |v: Id, w: Id| seats.get(&(v.min(w), v.max(w)));
    let Some((v, a, b)) = triangle.corners.iter().find_map(|&v| {
        let (a, b) = triangle.beside(v)?;
        (sections.contains_key(&seat(a, v)?.edge) && sections.contains_key(&seat(v, b)?.edge))
            .then_some((v, a, b))
    }) else {
        return Ok(None);
    };
    let Some(base) = seat(a, b) else {
        return Ok(None);
    };
    let Some(face) = base.faces.into_iter().find(|f| *f != shared) else {
        return Ok(None);
    };
    let cap = &planar.faces[face];
    if !base.convex
        || sections.contains_key(&base.edge)
        || cap.plane.is_none()
        || !cap.holes.is_empty()
    {
        return Ok(None);
    }
    let at = planar.points[&a];
    let height = |p: Point| (p - at).dot(cap.normal);
    if height(corners[&(shared, v)]) <= reach || height(planar.points[&v]) >= -reach {
        return Ok(None);
    }
    let incident = |p| {
        seats
            .values()
            .filter(|s| s.ends.0 == p || s.ends.1 == p)
            .collect::<Vec<_>>()
    };
    let here = incident(v);
    let Some(round) = faces_round(&planar.faces, v) else {
        return Ok(None);
    };
    let Some(corner) = signed_at(sections, &here, &round, corners, v, planar, reach) else {
        return Ok(None);
    };
    if here.len() != 3
        || corner.sharp_convex
        || corner.carrier != corner.faces[1]
        || corner.shared != shared
    {
        return Ok(None);
    }
    let mut ends = Vec::with_capacity(2);
    for far in [a, b] {
        let Some(s) = seat(v, far) else {
            return Ok(None);
        };
        let Some(other) = s.faces.into_iter().find(|f| *f != shared) else {
            return Ok(None);
        };
        let there = incident(far);
        if there.len() != 3
            || !there.iter().any(|e| {
                e.faces.contains(&face)
                    && e.faces.contains(&other)
                    && !sections.contains_key(&e.edge)
            })
        {
            return Ok(None);
        }
        let foot = corners[&(shared, far)];
        if !within_face(planar, shared, foot, reach)
            || height(foot).abs() > reach
            || height(corners[&(other, far)]).abs() > reach
            || height(corners[&(other, v)]) >= -reach
            || (corners[&(shared, v)] - foot).dot(planar.points[&far] - planar.points[&v])
                <= reach * section_length(planar, s)
        {
            return Ok(None);
        }
        let section = &sections[&s.edge].0;
        let order = section.order();
        let levels =
            |w| order.map(|k| (corners[&(s.faces[k], w)] - section.crease(0.0)).dot(s.along));
        let (end, _) = section.skew_end(order, levels(v), tol)?;
        let (flush, _) = section.plane_end(order, levels(far), cap.normal, tol)?;
        // Both are affine images of the same rational quadratic. Opposite
        // endpoint signs imply exactly one root of its height numerator.
        let from_shared = s.faces[order[0]] == shared;
        let (mut outside, mut inside) = if from_shared { (0.0, 1.0) } else { (1.0, 0.0) };
        if height(end.point_at(outside, tol)?) <= reach
            || height(end.point_at(inside, tol)?) >= -reach
        {
            return Ok(None);
        }
        for _ in 0..52 {
            let mid = 0.5 * (outside + inside);
            if height(end.point_at(mid, tol)?) > 0.0 {
                outside = mid;
            } else {
                inside = mid;
            }
        }
        let hit = end.point_at(inside, tol)?;
        if hit.distance(flush.point_at(inside, tol)?) > tol.confusion() {
            return Ok(None);
        }
        let range = if from_shared {
            (inside, 1.0)
        } else {
            (0.0, inside)
        };
        ends.push(End {
            edge: s.edge,
            far,
            hit,
            range,
            conics: [Some(end), Some(flush)],
        });
    }
    let Ok(ends) = ends.try_into() else {
        return Ok(None);
    };
    Ok(Some(CommonCap {
        vertex: v,
        shared,
        face,
        base: base.edge,
        ends,
    }))
}
