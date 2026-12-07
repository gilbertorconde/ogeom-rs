//! A face cut back to a closed line of contact that runs along a stretch
//! of the face's own boundary.
//!
//! A ball a hair larger or smaller than an old round between two faces
//! touches each face along a line that runs within the two edges'
//! tolerances of the edge the old round left, over all or part of its
//! length, and never far outside the face. A split along that line cannot
//! tell, where the two stand within their tolerances, whether the line
//! crosses the edge, runs on it, or stays inside, and finds nothing to cut.
//! The face cut back to the line is still well defined: everything of the
//! face on the round's side of the line goes, which is the face with the
//! stretch of boundary the line runs along taken out and the line put in
//! its place. Where the line stands clear inside the face the strip
//! between the two goes with it; where the two stand within their
//! tolerances they are one edge.

use ogeom_algo::{make_edge_between, make_vertex, make_wire};
use ogeom_core::{OgeomResult, Tolerance, Tolerances};
use ogeom_geom::{Curve, Curve3d as _};
use ogeom_math::{Point, Vector};
use ogeom_topo::{FaceData, Location, Model, Orientation, Shape};

use crate::sheet_curved::{attach_image_at, occurrence_end, piece_of, unplaced_face, vertex_point};
use crate::support::edge_curve;

/// The line of contact as the march found it: the ball's touch points on
/// the face, and at each the direction along the face, square to the line,
/// away from the round.
pub(crate) struct Contact {
    pub(crate) touch: Vec<Point>,
    pub(crate) away: Vec<Vector>,
    /// The ball's radius: past it from the line, a point is not read as on
    /// either side of it.
    pub(crate) radius: f64,
}

/// Where a point of the face's boundary stands against the line.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Side {
    /// Within reach of the line.
    On,
    /// On the face's side of it, clear.
    Ahead,
    /// On the round's side of it, clear.
    Behind,
    /// Farther from it than the ball's radius.
    Far,
}

impl Contact {
    /// How far `q` stands from the line, positive on the face's side of it
    /// and negative on the round's, if no farther than the ball's radius.
    fn signed(&self, q: Point) -> Option<f64> {
        let (d, side) = self.nearest(q);
        (d <= self.radius).then_some(d * side)
    }

    /// Where `q` stands against the line, read within `reach` of it as on
    /// it, and how far it stands from it.
    fn side(&self, q: Point, reach: f64) -> (Side, f64) {
        let (d, side) = self.nearest(q);
        if d <= reach {
            (Side::On, d)
        } else if d > self.radius {
            (Side::Far, d)
        } else if side > 0.0 {
            (Side::Ahead, d)
        } else {
            (Side::Behind, d)
        }
    }

    /// How far `q` stands from the line, and which side of it: one on the
    /// face's, minus one on the round's.
    fn nearest(&self, q: Point) -> (f64, f64) {
        let n = self.touch.len();
        let mut best = (f64::INFINITY, 0, q);
        for i in 0..n {
            let (a, b) = (self.touch[i], self.touch[(i + 1) % n]);
            let ab = b - a;
            let length = ab.dot(ab);
            let s = if length > 0.0 {
                ((q - a).dot(ab) / length).clamp(0.0, 1.0)
            } else {
                0.0
            };
            let foot = a + ab * s;
            let d = q.distance(foot);
            if d < best.0 {
                best = (d, if s < 0.5 { i } else { (i + 1) % n }, foot);
            }
        }
        let (d, i, foot) = best;
        (
            d,
            if (q - foot).dot(self.away[i]) > 0.0 {
                1.0
            } else {
                -1.0
            },
        )
    }
}

/// The parameter of `curve` over `range` nearest `p`, and how far it is.
fn nearest_param(
    curve: &Curve,
    range: (f64, f64),
    p: Point,
    tol: Tolerances,
) -> OgeomResult<(f64, f64)> {
    const N: usize = 1024;
    let at = |t: f64| -> OgeomResult<f64> { Ok(curve.point_at(t, tol)?.distance(p)) };
    let step = (range.1 - range.0) / 1024.0;
    let mut best = (range.0, f64::INFINITY);
    for k in 0..=N {
        #[expect(clippy::cast_precision_loss, reason = "a sample index")]
        let t = step.mul_add(k as f64, range.0);
        let d = at(t)?;
        if d < best.1 {
            best = (t, d);
        }
    }
    let (mut a, mut b) = ((best.0 - step).max(range.0), (best.0 + step).min(range.1));
    let g = 0.5 * (5.0_f64.sqrt() - 1.0);
    for _ in 0..80 {
        let (x, y) = (b - g * (b - a), a + g * (b - a));
        if at(x)? <= at(y)? {
            b = y;
        } else {
            a = x;
        }
    }
    let t = f64::midpoint(a, b);
    Ok((t, at(t)?))
}

/// One edge of a ring as the face walks it, read against the line.
struct Walked {
    edge: Shape,
    /// Every sample on the line or behind it, within the ball's radius.
    hugged: bool,
    /// Off the stretch, where the line crosses it to leave an end of it
    /// clear behind: the parameter there, and whether the end behind is
    /// the curve's first.
    crossed: Option<(f64, bool)>,
}

/// `face` cut back to the closed `rail` along which the ball touches it,
/// where the rail runs along a stretch of the face's boundary within
/// their tolerances over all or part of its length: the face with that
/// stretch replaced by the rail, and the rail's edges in the face in order
/// round it from the rail's own vertex. `None` where the rail and the
/// face's boundary do not stand that way: some edge crosses the rail
/// clear of the stretch, the stretch is not one run of a ring closing at
/// one vertex the rail passes, or the face rebuilt is not the face less a
/// strip along the rail.
pub(crate) fn trimmed_along_boundary(
    model: &mut Model,
    face: &Shape,
    rail: &Shape,
    contact: &Contact,
    tol: Tolerances,
) -> OgeomResult<Option<(Shape, Vec<Shape>)>> {
    const SAMPLES: usize = 128;
    let (surface_id, surface, face_tolerance) = unplaced_face(model, face)?;
    let tolerance_of = |model: &Model, e: &Shape| {
        model
            .node(e)
            .and_then(|n| n.data().as_edge().map(|d| d.tolerance.get()))
            .unwrap_or(0.0)
    };
    let rail_tolerance = tolerance_of(model, rail);
    let (rail_curve, rail_range) = edge_curve(model, &rail.oriented(Orientation::Forward), tol)?;
    let Some((rail_vertex, _)) = ogeom_algo::edge_vertices(model, rail)? else {
        return Ok(None);
    };

    // Each ring's edges, read against the rail. Two edges stand on one
    // another where they come within both their tolerances.
    let face_fwd = face.oriented(Orientation::Forward);
    let wires = model.children_of(&face_fwd)?;
    let mut rings: Vec<(Shape, Vec<Walked>)> = Vec::with_capacity(wires.len());
    // The strip the rail cuts off, read from the boundary's samples behind
    // or on it: how far each stands behind, or the reach for one on it,
    // over the length it stands for.
    let mut strip = 0.0;
    let mut reach_most: f64 = 0.0;
    // The samples of edges off the stretch that stand on the rail: they
    // must lie at the vertex the stretch closes on.
    let mut touching: Vec<(Point, f64)> = Vec::new();
    for wire in &wires {
        let mut walked = Vec::new();
        for edge in model.ordered_children_of(&wire.oriented(Orientation::Forward))? {
            let reach = tolerance_of(model, &edge) + rail_tolerance + tol.confusion();
            reach_most = reach_most.max(reach);
            let (curve, range) = edge_curve(model, &edge.oriented(Orientation::Forward), tol)?;
            let mut sides = Vec::with_capacity(SAMPLES + 1);
            for k in 0..=SAMPLES {
                #[expect(clippy::cast_precision_loss, reason = "a sample index")]
                let t = (range.1 - range.0).mul_add(k as f64 / SAMPLES as f64, range.0);
                let q = curve.point_at(t, tol)?;
                let (side, d) = contact.side(q, reach);
                sides.push((q, side, d, reach));
            }
            let hugged = sides.iter().all(|s| matches!(s.1, Side::On | Side::Behind));
            let behind: Vec<usize> = (0..=SAMPLES)
                .filter(|&k| sides[k].1 == Side::Behind)
                .collect();
            for k in 1..=SAMPLES {
                let width = |s: &(Point, Side, f64, f64)| match s.1 {
                    Side::Behind => s.2,
                    Side::On if hugged => s.3,
                    _ => 0.0,
                };
                let (p, q) = (&sides[k - 1], &sides[k]);
                strip += 0.5 * (width(p) + width(q)) * p.0.distance(q.0);
            }
            let mut crossed = None;
            if !hugged {
                // Behind the line only over a stretch at one end, crossing
                // it once to stand clear on the face's side.
                if let (Some(&lo), Some(&hi)) = (behind.first(), behind.last()) {
                    let tail = hi - lo + 1 == behind.len() && (lo == 0 || hi == SAMPLES);
                    if !tail {
                        return Ok(None);
                    }
                    let first = lo == 0;
                    let (inside, outside) = if first { (hi + 1, hi) } else { (lo - 1, lo) };
                    // From the last sample not behind to the first behind,
                    // the line's own side changes sign once.
                    #[expect(clippy::cast_precision_loss, reason = "a sample index")]
                    let at =
                        |k: usize| (range.1 - range.0).mul_add(k as f64 / SAMPLES as f64, range.0);
                    let (mut a, mut b) = (at(inside), at(outside));
                    for _ in 0..60 {
                        let mid = f64::midpoint(a, b);
                        match contact.signed(curve.point_at(mid, tol)?) {
                            Some(v) if v > 0.0 => a = mid,
                            Some(_) => b = mid,
                            None => return Ok(None),
                        }
                    }
                    crossed = Some((f64::midpoint(a, b), first));
                } else {
                    touching.extend(sides.iter().filter(|s| s.1 == Side::On).map(|s| (s.0, s.3)));
                }
            }
            walked.push(Walked {
                edge,
                hugged,
                crossed,
            });
        }
        rings.push((wire.clone(), walked));
    }

    // The rail's direction along the stretch: the face walks the stretch
    // the way the rail must run to keep the face on the same side.
    let Some((_, first)) = rings
        .iter()
        .flat_map(|(_, ring)| ring.iter().map(move |w| (ring, w)))
        .find(|(_, w)| w.hugged)
    else {
        return Ok(None);
    };
    let along_stretch = {
        let (curve, range) = edge_curve(model, &first.edge.oriented(Orientation::Forward), tol)?;
        let (a, b) = (
            curve.point_at((range.1 - range.0).mul_add(0.45, range.0), tol)?,
            curve.point_at((range.1 - range.0).mul_add(0.55, range.0), tol)?,
        );
        let walk = if first.edge.orientation() == Orientation::Reversed {
            a - b
        } else {
            b - a
        };
        let middle = a.midpoint(b);
        let (t, _) = nearest_param(&rail_curve, rail_range, middle, tol)?;
        let h = (rail_range.1 - rail_range.0) * 1e-4;
        let along = rail_curve.point_at((t + h).min(rail_range.1), tol)?
            - rail_curve.point_at((t - h).max(rail_range.0), tol)?;
        walk.dot(along) > 0.0
    };

    // The stretch: one ring wholly on the rail, or one run of a ring that
    // leaves and comes back to one vertex.
    let mut swap_edges: Vec<(Shape, Shape)> = Vec::new();
    let mut new_wires: Vec<Shape> = Vec::with_capacity(rings.len());
    let mut stretches = 0;
    let mut rail_pieces: Vec<Shape> = Vec::new();
    for (wire, ring) in &rings {
        let n = ring.len();
        let hugged = ring.iter().filter(|w| w.hugged).count();
        if hugged == 0 {
            if ring.iter().any(|w| w.crossed.is_some()) {
                return Ok(None);
            }
            new_wires.push(wire.clone());
            continue;
        }
        stretches += 1;
        if stretches > 1 {
            return Ok(None);
        }
        // Where the run starts: the first hugged edge after one that is not.
        let start = (0..n).find(|&k| ring[k].hugged && !ring[(k + n - 1) % n].hugged);
        if let Some(start) = start {
            let run = (0..n)
                .map(|k| (start + k) % n)
                .take_while(|&k| ring[k].hugged)
                .count();
            if run != hugged {
                return Ok(None);
            }
        }
        // The vertex the run leaves from and comes back to, and the chart
        // point there as the edge before the run leaves it.
        let (junction, near) = match start {
            None => (
                None,
                occurrence_end(model, &ring[0].edge, surface_id, false)?,
            ),
            Some(start) => {
                let before = &ring[(start + n - 1) % n].edge;
                let after = &ring[(start + hugged) % n].edge;
                let Some((_, leaves)) = ogeom_algo::edge_vertices(model, before)? else {
                    return Ok(None);
                };
                let Some((comes, _)) = ogeom_algo::edge_vertices(model, after)? else {
                    return Ok(None);
                };
                if !leaves.is_same(&comes) {
                    return Ok(None);
                }
                (
                    Some(leaves),
                    occurrence_end(model, before, surface_id, true)?,
                )
            }
        };

        // The rail walked from the junction round to it, or from its own
        // vertex where the stretch is a whole ring.
        let (from_vertex, split_at) = match &junction {
            None => (rail_vertex.clone(), None),
            Some(v) => {
                // Where an edge leaving the junction crosses the line, the
                // ring meets the line there, and the edge is cut back to it.
                let mut cut: Option<(Shape, f64)> = None;
                for w in ring.iter().filter(|w| !w.hugged) {
                    let Some((at, first)) = w.crossed else {
                        continue;
                    };
                    let forward = w.edge.oriented(Orientation::Forward);
                    let Some((e0, e1)) = ogeom_algo::edge_vertices(model, &forward)? else {
                        return Ok(None);
                    };
                    if !(if first { e0 } else { e1 }).is_same(v) {
                        return Ok(None);
                    }
                    match &cut {
                        Some((held, _)) if !held.is_same(&forward) => return Ok(None),
                        _ => cut = Some((forward, at)),
                    }
                }
                let (p, own) = match &cut {
                    Some((edge, at)) => (
                        edge_curve(model, edge, tol)?.0.point_at(*at, tol)?,
                        tolerance_of(model, edge),
                    ),
                    None => (vertex_point(model, v)?, tolerance_of_vertex(model, v)),
                };
                let (t, d) = nearest_param(&rail_curve, rail_range, p, tol)?;
                if d > reach_most {
                    return Ok(None);
                }
                for &(q, reach) in &touching {
                    if cut.is_none() && q.distance(p) > reach + d {
                        return Ok(None);
                    }
                }
                let span = rail_range.1 - rail_range.0;
                let at_end = (t - rail_range.0).min(rail_range.1 - t) <= span * 1e-9;
                let mut farthest = d;
                if at_end {
                    farthest = farthest.max(rail_curve.point_at(rail_range.0, tol)?.distance(p));
                }
                let moved = make_vertex(model, p).shape;
                model.widen(
                    &moved,
                    Tolerance::new_in(own.max(farthest) + tol.confusion(), tol)?,
                )?;
                // The edges off the stretch meeting the junction move onto
                // the new vertex.
                for w in ring.iter().filter(|w| !w.hugged) {
                    let forward = w.edge.oriented(Orientation::Forward);
                    if swap_edges.iter().any(|(old, _)| old.is_same(&forward)) {
                        continue;
                    }
                    let Some((e0, e1)) = ogeom_algo::edge_vertices(model, &forward)? else {
                        return Ok(None);
                    };
                    if !(e0.is_same(v) || e1.is_same(v)) {
                        continue;
                    }
                    let pick = |e: &Shape| {
                        if e.is_same(v) {
                            moved.clone()
                        } else {
                            e.clone()
                        }
                    };
                    let (_, mut range) = edge_curve(model, &forward, tol)?;
                    if let Some((edge, at)) = &cut
                        && edge.is_same(&forward)
                    {
                        if e0.is_same(v) {
                            range.0 = *at;
                        } else {
                            range.1 = *at;
                        }
                    }
                    let fresh = piece_of(
                        model,
                        &forward,
                        surface_id,
                        range,
                        &pick(&e0),
                        &pick(&e1),
                        tol,
                    )?;
                    swap_edges.push((forward, fresh));
                }
                (moved, (!at_end).then_some(t))
            }
        };
        let mut pieces = Vec::with_capacity(2);
        match split_at {
            None => {
                let edge = make_edge_between(
                    model,
                    rail_curve.clone(),
                    rail_range,
                    &from_vertex,
                    &from_vertex,
                    tol,
                )?
                .shape;
                pieces.push(edge);
            }
            Some(t) => {
                pieces.push(
                    make_edge_between(
                        model,
                        rail_curve.clone(),
                        (rail_range.0, t),
                        &rail_vertex,
                        &from_vertex,
                        tol,
                    )?
                    .shape,
                );
                pieces.push(
                    make_edge_between(
                        model,
                        rail_curve.clone(),
                        (t, rail_range.1),
                        &from_vertex,
                        &rail_vertex,
                        tol,
                    )?
                    .shape,
                );
            }
        }
        for piece in &pieces {
            model.widen(piece, Tolerance::new_in(rail_tolerance, tol)?)?;
        }
        // Walked as the face walks the stretch, each piece's image put on
        // the chart's branch where the last one ended.
        let walk: Vec<Shape> = if along_stretch {
            match pieces.as_slice() {
                [one] => vec![one.clone()],
                [a, b] => vec![b.clone(), a.clone()],
                _ => return Ok(None),
            }
        } else {
            pieces.iter().map(Shape::reversed).collect()
        };
        let mut chart = near;
        for piece in &walk {
            let forward = piece.oriented(Orientation::Forward);
            let (_, range) = edge_curve(model, &forward, tol)?;
            let start = if piece.orientation() == Orientation::Reversed {
                range.1
            } else {
                range.0
            };
            attach_image_at(
                model,
                &forward,
                surface_id,
                &surface,
                chart.map(|c| (c, start)),
                tol,
            )?;
            chart = occurrence_end(model, piece, surface_id, true)?;
        }
        // The ring again: the edges off the stretch from the junction on,
        // then the rail.
        let mut edges = Vec::with_capacity(n - hugged + walk.len());
        if let Some(start) = start {
            for k in 0..n - hugged {
                let w = &ring[(start + hugged + k) % n];
                let forward = w.edge.oriented(Orientation::Forward);
                let edge = swap_edges
                    .iter()
                    .find(|(old, _)| old.is_same(&forward))
                    .map_or_else(
                        || w.edge.clone(),
                        |(_, new)| new.oriented(w.edge.orientation()),
                    );
                edges.push(edge);
            }
        }
        edges.extend(walk.iter().cloned());
        new_wires.push(
            make_wire(model, &edges, tol)?
                .shape
                .oriented(wire.orientation()),
        );
        rail_pieces = pieces;
    }
    if stretches != 1 {
        return Ok(None);
    }
    let mut data = FaceData::new_in(surface_id, Location::identity(), tol);
    data.tolerance = face_tolerance;
    let kept = model
        .add_face(data, &new_wires)?
        .oriented(face.orientation());

    // The face kept is the face less the strip along the rail, read from
    // the samples within half again (their sum stands for a strip whose
    // sides need not run square to one another), give or take the rail's
    // reach along its length.
    if !ogeom_algo::check(model, &kept, tol)?.is_valid() {
        return Ok(None);
    }
    let area = |model: &Model, f: &Shape| -> Option<f64> {
        ogeom_algo::surface_properties(model, f, ogeom_mesh::Deflection::default(), tol)
            .ok()
            .filter(|found| found.deflection == 0.0)
            .map(|found| found.mass)
    };
    let length = ogeom_algo::curve_length(&rail_curve, rail_range, tol)?;
    let (Some(whole), Some(left)) = (area(model, face), area(model, &kept)) else {
        return Ok(None);
    };
    let lost = whole - left;
    if lost < -reach_most * length || lost > 1.5 * strip + reach_most * length {
        return Ok(None);
    }
    Ok(Some((kept, rail_pieces)))
}

/// A vertex's stated tolerance.
fn tolerance_of_vertex(model: &Model, v: &Shape) -> f64 {
    model
        .node(v)
        .and_then(|n| n.data().as_vertex().map(|d| d.tolerance.get()))
        .unwrap_or(0.0)
}
