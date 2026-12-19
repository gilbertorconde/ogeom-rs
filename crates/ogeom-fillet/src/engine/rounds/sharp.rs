//! Vertices beside an edge left sharp: split ends, signed corners and sharp sides.

use super::*;

/// The points a face's boundary passes at one of its corners, in turn, and
/// the edges between them (a strip's end flush in the face, a ridge's or a
/// signed corner's lines).
pub(super) type Corner = (Vec<usize>, Vec<(usize, bool)>);

/// A strip ending at a vertex of four faces whose two faces beyond its own
/// meet on an edge left sharp: the strip carried on is cut by each of their
/// planes, from its corner on the face beside that one to where the two
/// cuts meet on the sharp edge, past the vertex (the rounds' flush end in
/// two planes; ADR 0001's amendment "M5f").
pub(super) struct SplitEnd {
    pub(super) edge: Id,
    /// The faces beyond the strip's, each beside the seat's face of the
    /// same index.
    pub(super) faces: [usize; 2],
    /// Where the two cuts meet, on the sharp edge.
    pub(super) meet: Point,
    /// Each cut: its curve, its range, and whether the range runs from the
    /// strip's corner to `meet`.
    pub(super) cuts: [(Curve, (f64, f64), bool); 2],
}

/// The [`SplitEnd`] of `seat`'s strip at `v`, a vertex of four faces where
/// it is the one round; `None` where the faces beyond do not meet on a
/// convex edge left sharp, a corner does not stand on its face beyond, the
/// cuts do not meet once on the sharp edge or leave their faces.
///
/// # Errors
///
/// As evaluating the cuts.
#[allow(
    clippy::too_many_arguments,
    reason = "one vertex's reading of the solid"
)]
pub(super) fn split_end(
    planar: &Planar,
    section: &PlanarSection,
    seat: &Seat,
    here: &[&Seat],
    corners: &FastMap<(usize, Id), Point>,
    v: Id,
    reach: f64,
    tol: Tolerances,
) -> OgeomResult<Option<SplitEnd>> {
    use ogeom_geom::Curve3d as _;
    let at_v = planar.points[&v];
    // The face beyond each of the seat's faces, across its other edge here.
    let beyond = |k: usize| -> Option<usize> {
        let other = here
            .iter()
            .find(|s| s.edge != seat.edge && s.faces.contains(&seat.faces[k]))?;
        other.faces.iter().copied().find(|f| *f != seat.faces[k])
    };
    let (Some(c0), Some(c1)) = (beyond(0), beyond(1)) else {
        return Ok(None);
    };
    let Some(sharp) = here
        .iter()
        .find(|s| s.faces.contains(&c0) && s.faces.contains(&c1))
    else {
        return Ok(None);
    };
    if !seat.convex || !sharp.convex || c0 == c1 {
        return Ok(None);
    }
    let faces = [c0, c1];
    let normal = |f: usize| planar.faces[f].normal;
    // Each strip corner on its face beyond, the faces beyond keeping theirs.
    for k in 0..2 {
        let corner = corners[&(seat.faces[k], v)];
        if (corner - at_v).dot(normal(faces[k])).abs() > reach
            || corners[&(faces[k], v)].distance(at_v) > reach
        {
            return Ok(None);
        }
    }
    let order = section.order();
    let along = seat.along;
    let mut cuts = Vec::with_capacity(2);
    let mut meets = Vec::with_capacity(2);
    for k in 0..2 {
        let n = normal(faces[k]);
        if n.dot(along).abs() <= tol.angular() {
            return Ok(None);
        }
        // The stations where each contact crosses this face's plane: the
        // strip's corner's own, and the other contact's carried on.
        let mut stations = [0.0; 2];
        for (j, station) in stations.iter_mut().enumerate() {
            let p = section.contact(j, 0.0);
            *station = (at_v - p).dot(n) / along.dot(n);
        }
        let (curve, _) =
            section.plane_end(order, [stations[order[0]], stations[order[1]]], n, tol)?;
        // The cut runs from the first face of the order's contact: from the
        // strip's corner where that face is this one's neighbour.
        let from_corner = seat.faces[order[0]] == seat.faces[k];
        let other = normal(faces[1 - k]);
        let side = |t: f64| -> OgeomResult<f64> { Ok((curve.point_at(t, tol)? - at_v).dot(other)) };
        // Inside the other plane at the strip's corner, outside it at the
        // far contact, crossing it once between.
        let (inner, outer) = if from_corner { (0.0, 1.0) } else { (1.0, 0.0) };
        if side(inner)? >= -reach || side(outer)? <= reach {
            return Ok(None);
        }
        let mut changes = 0;
        let mut last = side(0.0)?;
        for i in 1..=SPLIT_SAMPLES {
            let next = side(f64::from(i) / f64::from(SPLIT_SAMPLES))?;
            if (last < 0.0) != (next < 0.0) {
                changes += 1;
            }
            last = next;
        }
        if changes != 1 {
            return Ok(None);
        }
        let (mut lo, mut hi) = (inner, outer);
        for _ in 0..60 {
            let mid = 0.5 * (lo + hi);
            if side(mid)? < 0.0 {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let t = 0.5 * (lo + hi);
        meets.push(curve.point_at(t, tol)?);
        let range = if from_corner { (0.0, t) } else { (t, 1.0) };
        // The cut within its face, end to end.
        for i in 0..=SPLIT_SAMPLES {
            let u = range.0 + (range.1 - range.0) * f64::from(i) / f64::from(SPLIT_SAMPLES);
            if !within_face(planar, faces[k], curve.point_at(u, tol)?, reach) {
                return Ok(None);
            }
        }
        cuts.push((curve, range, from_corner));
    }
    // One meeting point, on the sharp edge past the vertex, short of its
    // other end.
    let meet = meets[0];
    if meets[1].distance(meet) > reach {
        return Ok(None);
    }
    let far = if sharp.ends.0 == v {
        sharp.ends.1
    } else {
        sharp.ends.0
    };
    let line = planar.points[&far] - at_v;
    let length = line.magnitude();
    let t = (meet - at_v).dot(line) / (length * length);
    if (meet - (at_v + line * t)).magnitude() > reach
        || t * length <= reach
        || (1.0 - t) * length <= reach
    {
        return Ok(None);
    }
    let [first, second]: [(Curve, (f64, f64), bool); 2] = match cuts.try_into() {
        Ok(cuts) => cuts,
        Err(_) => return Ok(None),
    };
    Ok(Some(SplitEnd {
        edge: seat.edge,
        faces,
        meet,
        cuts: [first, second],
    }))
}

/// How finely a split end's cuts are sampled: for the one crossing of the
/// other face's plane, and lying within their faces.
const SPLIT_SAMPLES: u32 = 32;

/// A convex and a concave round beside an edge left sharp: the rounds'
/// shared face, each round's other face (the convex's first), the rounds
/// in that order, the sharp edge and whether it is convex, the face whose
/// setback corner stands on the sharp edge's line past the vertex (off the
/// edge), and the other.
pub(super) struct Signed {
    pub(super) shared: usize,
    pub(super) faces: [usize; 2],
    pub(super) rounds: [Id; 2],
    pub(super) sharp: Id,
    pub(super) sharp_convex: bool,
    pub(super) carrier: usize,
    pub(super) other: usize,
}

/// The [`Signed`] corner at `v`, or `None` where it is not one: two rounds
/// of opposite convexity sharing a face at a vertex of three planes, the
/// third edge sharp between their other faces, those faces' setback
/// corners on the sharp edge's line either side of the vertex.
pub(super) fn signed_at(
    sections: &FastMap<Id, (PlanarSection, f64)>,
    here: &[&Seat],
    round: &[usize],
    corners: &FastMap<(usize, Id), Point>,
    v: Id,
    planar: &Planar,
    reach: f64,
) -> Option<Signed> {
    let rounds: Vec<&&Seat> = here
        .iter()
        .filter(|s| sections.contains_key(&s.edge))
        .collect();
    let sharp = here.iter().find(|s| !sections.contains_key(&s.edge))?;
    let [a, b] = rounds.as_slice() else {
        return None;
    };
    if a.convex == b.convex || round.len() != 3 {
        return None;
    }
    let (convex, concave) = if a.convex { (a, b) } else { (b, a) };
    let shared = convex
        .faces
        .iter()
        .copied()
        .find(|f| concave.faces.contains(f))?;
    let other = |s: &Seat| s.faces.iter().copied().find(|f| *f != shared);
    let faces = [other(convex)?, other(concave)?];
    if !(sharp.faces.contains(&faces[0]) && sharp.faces.contains(&faces[1])) {
        return None;
    }
    let at_v = planar.points[&v];
    let far = if sharp.ends.0 == v {
        sharp.ends.1
    } else {
        sharp.ends.0
    };
    let along = (planar.points[&far] - at_v) / planar.points[&far].distance(at_v);
    let mut stations = [0.0; 2];
    for (k, f) in faces.iter().enumerate() {
        let off = *corners.get(&(*f, v))? - at_v;
        if off.cross(along).magnitude() > reach {
            return None;
        }
        stations[k] = off.dot(along);
    }
    let (carrier, other) = if stations[0] < -reach && stations[1] > reach {
        (faces[0], faces[1])
    } else if stations[1] < -reach && stations[0] > reach {
        (faces[1], faces[0])
    } else {
        return None;
    };
    Some(Signed {
        shared,
        faces,
        rounds: [convex.edge, concave.edge],
        sharp: sharp.edge,
        sharp_convex: sharp.convex,
        carrier,
        other,
    })
}

/// The sharp seam `vq` ends before the convex rail reaches its line at
/// `k`. Across `q` the carrier stops and the other plane must actually
/// contain `qk`. Its next edge must cross the rail behind `k`, leaving a
/// triangle of that plane between the crossing, `k` and `q`.
pub(super) fn continues_on_plane(
    planar: &Planar,
    corner: &Signed,
    v: Id,
    q: Id,
    here: &[&Seat],
    corners: &FastMap<(usize, Id), Point>,
    reach: f64,
) -> bool {
    let [plane, carrier] = corner.faces;
    if corner.sharp_convex || plane != corner.other || here.len() != 3 {
        return false;
    }
    let (o, end, k) = (planar.points[&v], planar.points[&q], corners[&(plane, v)]);
    let seam = end - o;
    if (k - end).dot(seam) <= reach * seam.magnitude()
        || !within_face(planar, plane, k, reach)
        || !super::super::fallback::contact_on_face(planar, plane, end, k, reach)
    {
        return false;
    }
    let Some(next) = here
        .iter()
        .find(|s| s.edge != corner.sharp && s.faces.contains(&plane))
    else {
        return false;
    };
    let across = if next.faces[0] == plane {
        next.faces[1]
    } else {
        next.faces[0]
    };
    let beyond = |p: Point| (p - end).dot(planar.faces[across].normal);
    if beyond(k) <= reach
        || planar.faces[carrier]
            .corners
            .iter()
            .any(|p| beyond(planar.points[p]) > reach)
    {
        return false;
    }
    let far = if next.ends.0 == q {
        next.ends.1
    } else {
        next.ends.0
    };
    let h = planar.faces[corner.shared].normal;
    let offset = |p: Point| (p - k).dot(h);
    let tip = corners[&(plane, far)];
    if offset(end) <= reach || offset(tip) >= -reach {
        return false;
    }
    let crossing = end + (tip - end) * (offset(end) / (offset(end) - offset(tip)));
    (crossing - k).dot(planar.faces[carrier].normal) < -reach
        && super::super::fallback::contact_on_face(planar, plane, crossing, k, reach)
}

/// One straight ribbon, even where the face beside it changes. The two
/// edges keep their own parameters on the sector's bottom row.
pub(super) fn join_line(
    sides: &mut Vec<crate::round::transfinite::HoleSide>,
    index: usize,
    [a, b]: [Point; 2],
    tol: Tolerances,
) -> OgeomResult<()> {
    use crate::round::transfinite::SidePiece;
    let second = sides.remove(index + 1);
    let first = &mut sides[index];
    let length = a.distance(b);
    let split = (first.range.1 - first.range.0) / length;
    first.pieces = vec![
        SidePiece {
            edge: first.edge.clone(),
            range: first.range,
            forward: first.forward,
            along: (0.0, split),
            support: first.support.clone(),
        },
        SidePiece {
            edge: second.edge,
            range: second.range,
            forward: second.forward,
            along: (split, 1.0),
            support: second.support,
        },
    ];
    first.curve = Curve::Line(ogeom_geom::LineCurve::segment(a, b, tol)?);
    first.range = (0.0, length);
    first.forward = true;
    Ok(())
}

/// The index of the sheet point at `p`, added where none stands within
/// `reach`.
pub(super) fn index_of(points: &mut Vec<Point>, p: Point, reach: f64) -> usize {
    if let Some(i) = points.iter().position(|q| q.distance(p) <= reach) {
        return i;
    }
    points.push(p);
    points.len() - 1
}

/// A vertex of four edges or more, every one rounded but `sharp`: the
/// sharp edge's face whose corner stands nearer the vertex on it, and the
/// other. Between the two corners the near face still stands beside the
/// edge and the far face's band took the other side: the patch runs along
/// the edge there tangent to the far face's plane, inside the material, the
/// crease carrying on along it, and opens a point side at the near corner,
/// where its tangent plane turns to the near face's (the crease ending).
pub(super) struct SharpSide {
    pub(super) sharp: Id,
    pub(super) near: usize,
    pub(super) far: usize,
}

/// The [`SharpSide`] at `v`, or `None` where the sharp edge's two faces'
/// corners stand together on it (the strips' ends meet there, and the
/// patch closes through them alone), or off it.
pub(super) fn sharp_side_at(
    planar: &Planar,
    here: &[&Seat],
    sections: &FastMap<Id, (PlanarSection, f64)>,
    corners: &FastMap<(usize, Id), Point>,
    v: Id,
    reach: f64,
) -> Option<SharpSide> {
    let sharp = here.iter().find(|s| !sections.contains_key(&s.edge))?;
    let at_v = planar.points[&v];
    let far_end = if sharp.ends.0 == v {
        sharp.ends.1
    } else {
        sharp.ends.0
    };
    let along = planar.points[&far_end] - at_v;
    let length = along.magnitude();
    let along = along / length;
    let mut stations = [0.0; 2];
    for (k, f) in sharp.faces.iter().enumerate() {
        let off = *corners.get(&(*f, v))? - at_v;
        if off.cross(along).magnitude() > reach {
            return None;
        }
        stations[k] = off.dot(along);
        if stations[k] < -reach || stations[k] > length - reach {
            return None;
        }
    }
    if (stations[0] - stations[1]).abs() <= reach {
        return None;
    }
    let (near, far) = if stations[0] < stations[1] {
        (sharp.faces[0], sharp.faces[1])
    } else {
        (sharp.faces[1], sharp.faces[0])
    };
    Some(SharpSide {
        sharp: sharp.edge,
        near,
        far,
    })
}
