//! The ring of the hole a vertex leaves, from its strips' ends and faces' edges.

use super::*;

/// The strips' ends at `v`, each walked against its strip, chained end to
/// end into the ring of the hole they bound; `None` where they do not
/// close into one.
pub(super) fn hole_at(
    here: &[&Seat],
    arcs: &FastMap<(Id, Id), (usize, bool)>,
    edges: &[SheetEdge],
    at: &FastMap<(usize, Id), usize>,
    v: Id,
) -> Option<Vec<(usize, bool)>> {
    // Each strip walks its end at `v` from its first face's contact at the
    // edge's start, from its second's at the edge's end; the hole the
    // other way.
    let mut pending: Vec<(usize, bool)> = here
        .iter()
        .map(|s| {
            let (arc, _) = arcs[&(s.edge, v)];
            let face = if v == s.ends.0 {
                s.faces[0]
            } else {
                s.faces[1]
            };
            (arc, edges[arc].ends.0 != at[&(face, v)])
        })
        .collect();
    let ends = |(e, walk): (usize, bool)| {
        let (a, b) = edges[e].ends;
        if walk { (a, b) } else { (b, a) }
    };
    let first = pending.remove(0);
    let start = ends(first).0;
    let mut tip = ends(first).1;
    let mut ring = vec![first];
    while !pending.is_empty() {
        let k = pending.iter().position(|m| ends(*m).0 == tip)?;
        let next = pending.remove(k);
        tip = ends(next).1;
        ring.push(next);
    }
    (tip == start).then_some(ring)
}

/// [`hole_at`] where a face's two strips here end apart on it (a step):
/// each strip's end walked against it, as there, its corner on that face
/// its own (`strip_corner`), and the face's `lines` between them, each
/// walked whichever way closes the ring.
pub(super) fn hole_through(
    here: &[&Seat],
    arcs: &FastMap<(Id, Id), (usize, bool)>,
    edges: &[SheetEdge],
    strip_corner: &FastMap<(Id, usize, Id), usize>,
    at: &FastMap<(usize, Id), usize>,
    v: Id,
    lines: &[usize],
) -> Option<Vec<(usize, bool)>> {
    let mut pending: Vec<(usize, bool)> = here
        .iter()
        .map(|s| {
            let (arc, _) = arcs[&(s.edge, v)];
            let face = if v == s.ends.0 {
                s.faces[0]
            } else {
                s.faces[1]
            };
            let corner = strip_corner
                .get(&(s.edge, face, v))
                .copied()
                .unwrap_or(at[&(face, v)]);
            (arc, edges[arc].ends.0 != corner)
        })
        .collect();
    let ends = |(e, walk): (usize, bool)| {
        let (a, b) = edges[e].ends;
        if walk { (a, b) } else { (b, a) }
    };
    let first = pending.remove(0);
    let start = ends(first).0;
    let mut tip = ends(first).1;
    let mut ring = vec![first];
    let mut left: Vec<usize> = lines.to_vec();
    while !pending.is_empty() || (!left.is_empty() && tip != start) {
        if let Some(k) = pending.iter().position(|m| ends(*m).0 == tip) {
            let next = pending.remove(k);
            tip = ends(next).1;
            ring.push(next);
        } else {
            let k = left.iter().position(|l| {
                let (a, b) = edges[*l].ends;
                a == tip || b == tip
            })?;
            let line = left.remove(k);
            let walk = edges[line].ends.0 == tip;
            tip = ends((line, walk)).1;
            ring.push((line, walk));
        }
    }
    (tip == start && left.is_empty()).then_some(ring)
}

/// The edge of `face` running between `from` and `to`, as a node (its own
/// orientation forward).
pub(super) fn edge_between(
    model: &Model,
    face: &Shape,
    from: Point,
    to: Point,
    reach: f64,
) -> OgeomResult<Option<Shape>> {
    for edge in explore_unique(model, face, ShapeType::Edge)? {
        let edge = edge.oriented(Orientation::Forward);
        let Some((a, b)) = ogeom_algo::edge_vertices(model, &edge)? else {
            continue;
        };
        let at = |v: &Shape| {
            model
                .node(v)
                .and_then(|n| n.data().as_vertex().map(|d| d.point))
        };
        let (Some(p), Some(q)) = (at(&a), at(&b)) else {
            continue;
        };
        if (p.distance(from) <= reach && q.distance(to) <= reach)
            || (p.distance(to) <= reach && q.distance(from) <= reach)
        {
            return Ok(Some(edge));
        }
    }
    Ok(None)
}

/// The seats of the edges meeting at `v`, in `keys`' order.
pub(super) fn seats_at<'a>(
    keys: &[(Id, Id)],
    seats: &'a FastMap<(Id, Id), Seat>,
    v: Id,
) -> Vec<&'a Seat> {
    keys.iter()
        .filter(|(a, b)| *a == v || *b == v)
        .map(|k| &seats[k])
        .collect()
}
