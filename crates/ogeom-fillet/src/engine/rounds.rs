//! P3 and P4 for rounds between planes: the strips, the vertex blends and
//! the faces set back to their corners, built as one sheet over shared
//! points and edges.
//!
//! P2 has set every face back to its setback corners. Each round's strip
//! is its section's cylinder between its contact lines, ended by its arc
//! at each end: where both its faces' setback corners there stand at one
//! station along the edge, its arc runs between them. Each vertex closes by
//! its [`RoundVertex`]: a sphere through the three strips' arcs, or a flush
//! end, where a strip's arc lies in the vertex's third face and becomes
//! that face's corner. A vertex no method closes hands the request back.

use ogeom_algo::{Built, HalfSpaces, History};
use ogeom_core::{FastMap, OgeomResult, Tolerances};
use ogeom_geom::{Curve, SurfaceGeometry};
use ogeom_math::{Point, Vector};
use ogeom_topo::{Model, Orientation, Shape, ShapeType, explore_unique};

use super::Id;
use super::classify::{Planar, Seat, faces_round};
use super::curved::{SheetEdge, SheetFace, build_sheet};
use super::request::Section;
use super::vertices::RoundVertex;
use crate::round::section::{PlanarSection, RoundSpec};

mod common_cap;
mod crease;
mod elbow;
mod holes;
mod material;
mod ridge;
mod sharp;

use crease::{Crease, crease_at, crease_edges, mitre, walk_path};
use elbow::{Elbow, chained, elbow_at};
use holes::{edge_between, hole_at, hole_through, seats_at};
use material::{corner_material, edge_material, local_cone};
use ridge::{Ridge, one_ball, ridge_at};
use sharp::{Corner, SharpSide, Signed, SplitEnd, index_of, sharp_side_at, signed_at, split_end};

/// A concave strip stopped inside its edge, short of `far`. The sheet
/// keeps the rest of the edge sharp for a square-ended continuation.
pub(super) struct Stop {
    pub edge: Id,
    pub far: Id,
    pub at: Point,
    pub contacts: [Point; 2],
}

/// The rounded solid of `by_edge` (every section a round) on `planar`, its
/// faces set back to `corners`; `None` where a section is not a round, a
/// strip's ends do not stand square to its edge, or a vertex is not one
/// [`RoundVertex`] closes.
///
/// # Errors
///
/// As the strips', faces' and guards' own: a face that cannot be trimmed,
/// or a solid failing its check.
#[allow(
    clippy::too_many_arguments,
    reason = "the phases' products, as P4 takes them"
)]
pub(super) fn assemble(
    model: &mut Model,
    planar: &Planar,
    seats: &FastMap<(Id, Id), Seat>,
    by_edge: &FastMap<Id, &Section>,
    corners: &FastMap<(usize, Id), Point>,
    steps: &FastMap<(usize, Id), [Point; 2]>,
    setback_at: &[super::setbacks::SetbackCorner],
    rolling: bool,
    stop: Option<&Stop>,
    tol: Tolerances,
) -> OgeomResult<Option<Built>> {
    let mut keys: Vec<(Id, Id)> = seats.keys().copied().collect();
    keys.sort_unstable();
    // Each round's section, keyed by its edge.
    let mut sections: FastMap<Id, (PlanarSection, f64)> = FastMap::default();
    let mut conic: ogeom_core::FastSet<Id> = ogeom_core::FastSet::default();
    // Rounds of a varying radius, which close flush alone.
    let mut varying: ogeom_core::FastSet<Id> = ogeom_core::FastSet::default();
    for key in &keys {
        let seat = &seats[key];
        let Some(section) = by_edge.get(&seat.edge) else {
            continue;
        };
        // A conic round's spec, its distances in the seat's face order, and
        // a length of its own for the margins a radius sets (no ball or
        // mitre is read from it: its vertices close flush alone).
        let (spec, radius) = match section {
            Section::Round { radius } => (RoundSpec::Circular(*radius), *radius),
            Section::Conic { profile, .. } => {
                let d = super::sections::law(section).setbacks(seat, planar)?;
                conic.insert(seat.edge);
                (
                    RoundSpec::Conic {
                        d,
                        profile: *profile,
                    },
                    d[0].max(d[1]),
                )
            }
            // The ball's radius along the edge, read on each face as its
            // distance (the radius over the half-angle's tangent), the
            // section the circle the equal distances' ellipse is.
            Section::Varying { law, start } => {
                let theta = if seat.convex {
                    seat.opening
                } else {
                    core::f64::consts::TAU - seat.opening
                };
                if !(theta > 0.0 && theta < core::f64::consts::PI) {
                    return Ok(None);
                }
                let k = 1.0 / (0.5 * theta).tan();
                let reversed = super::id(start) != seat.ends.0;
                let along = law.along(k, reversed, tol)?;
                conic.insert(seat.edge);
                varying.insert(seat.edge);
                let largest = along.largest();
                (
                    RoundSpec::Varying {
                        laws: [along.clone(), along],
                        profile: crate::asym::RoundProfile::Elliptical,
                    },
                    largest,
                )
            }
            Section::Chamfer { .. } => return Ok(None),
        };
        let support = crate::support::Seat {
            start: planar.points[&seat.ends.0],
            end: planar.points[&seat.ends.1],
            along: seat.along,
            normals: seat.normals,
            faces: [
                planar.faces[seat.faces[0]].shape.clone(),
                planar.faces[seat.faces[1]].shape.clone(),
            ],
            convex: seat.convex,
        };
        let solved = PlanarSection::new(&support, &spec, tol)?;
        sections.insert(seat.edge, (solved, radius));
    }
    // An edge asked that is not one of the solid's is handed back, to be
    // refused.
    if sections.len() != by_edge.len() {
        return Ok(None);
    }
    let edge_seat: FastMap<Id, &Seat> = keys.iter().map(|k| (seats[k].edge, &seats[k])).collect();

    // Each strip's end at each of its vertices: the station along its edge
    // of each face's setback corner there, and their middle. Where they
    // stand level the end is the section's arc there; else the strip ends
    // skew, through both corners.
    let reach = tol.confusion() * 100.0;
    let mut level: FastMap<(Id, Id), [f64; 2]> = FastMap::default();
    let mut station: FastMap<(Id, Id), f64> = FastMap::default();
    for (edge, (section, _)) in &sections {
        let seat = edge_seat[edge];
        for v in [seat.ends.0, seat.ends.1] {
            let s = [0, 1]
                .map(|k| (corners[&(seat.faces[k], v)] - section.crease(0.0)).dot(seat.along));
            level.insert((*edge, v), s);
            station.insert((*edge, v), 0.5 * (s[0] + s[1]));
        }
    }
    if let Some(end) = stop {
        let seat = edge_seat[&end.edge];
        let s = (end.at - planar.points[&seat.ends.0]).dot(seat.along);
        level.insert((end.edge, end.far), [s, s]);
        station.insert((end.edge, end.far), s);
    }
    // At a setback corner each strip ends square to its edge at its setback
    // (ADR 0001, §13 question 2), its rails there its corners, and the
    // opening between the strips' ends and the faces' trims is the patch's.
    let setbacks: FastMap<Id, &super::setbacks::SetbackCorner> =
        setback_at.iter().map(|c| (c.vertex, c)).collect();
    for c in setback_at {
        for end in &c.ends {
            if end.radius == 0.0 {
                continue;
            }
            let (Some((section, _)), Some(seat)) =
                (sections.get(&end.edge), edge_seat.get(&end.edge))
            else {
                return Ok(None);
            };
            let s = (end.at - section.crease(0.0)).dot(seat.along);
            level.insert((end.edge, c.vertex), [s, s]);
            station.insert((end.edge, c.vertex), s);
        }
    }
    let stands_level = |edge: Id, v: Id| {
        let s = level[&(edge, v)];
        (s[0] - s[1]).abs() <= reach
    };

    let mut reversed = Vec::new();
    let mut common = None;
    let mut consumed = vec![false; planar.faces.len()];
    'faces: for (fi, face) in planar.faces.iter().enumerate() {
        let mut collapsed = false;
        for walk in face.loops() {
            let n = walk.len();
            for k in 0..n {
                let (v, w) = (walk[k], walk[(k + 1) % n]);
                let side = planar.points[&w] - planar.points[&v];
                let kept = corners[&(fi, w)] - corners[&(fi, v)];
                if kept.magnitude() <= reach {
                    collapsed = true;
                } else if set_back_past(kept, side, reach) {
                    if common.is_some() {
                        return Ok(None);
                    }
                    if stop.is_none()
                        && reversed.is_empty()
                        && conic.is_empty()
                        && setback_at.is_empty()
                        && steps.is_empty()
                    {
                        common =
                            common_cap::read(planar, seats, &sections, corners, fi, reach, tol)?;
                        if common.is_some() {
                            consumed[fi] = true;
                            continue 'faces;
                        }
                    }
                    let side = &seats[&(v.min(w), v.max(w))];
                    if side.convex
                        || sections.contains_key(&side.edge)
                        || kept.dot(side.along).abs() <= reach
                    {
                        return Ok(None);
                    }
                    reversed.push((fi, v, w, side.edge));
                }
            }
        }
        if collapsed {
            if stop.is_some() || !face.holes.is_empty() {
                return Ok(None);
            }
            let ring: Vec<Point> = face.corners.iter().map(|v| corners[&(fi, *v)]).collect();
            let mut area = Vector::ZERO;
            for k in 1..ring.len().saturating_sub(1) {
                area += (ring[k] - ring[0]).cross(ring[k + 1] - ring[0]);
            }
            consumed[fi] = area.magnitude() <= reach * reach;
        }
    }

    // Only the two rails move to the stop. The face across the far end
    // keeps its original vertex.
    let rail = |fi: usize, v: Id, original: Point| {
        if let Some(end) = stop
            && end.far == v
            && let Some(k) = edge_seat[&end.edge].faces.iter().position(|f| *f == fi)
        {
            return end.contacts[k];
        }
        original
    };

    // Every strip's contact on each face within that face between its
    // corners (ADR 0001, §3.5), crossing none of its sides: one running off
    // a face narrower than its setback, or across a corner of the face
    // reaching inside the band, rolls onto the face beyond (M5) and is not
    // built here.
    for (edge, _) in &sections {
        let seat = edge_seat[edge];
        for fi in seat.faces {
            if common
                .as_ref()
                .is_some_and(|c| c.shared == fi && c.end(*edge).is_some())
            {
                // No contact remains on the triangle. Both outer contacts
                // still undergo the full on-face check.
                continue;
            }
            let [a, b] = [seat.ends.0, seat.ends.1].map(|v| rail(fi, v, corners[&(fi, v)]));
            if !super::fallback::contact_on_face(planar, fi, a, b, reach) {
                return Ok(None);
            }
        }
    }

    // Each vertex's method.
    let mut vertices: Vec<Id> = planar.points.keys().copied().collect();
    vertices.sort_unstable();
    let mut method: FastMap<Id, RoundVertex> = FastMap::default();
    // For a flush vertex, its third face and the round ending there.
    let mut flush: FastMap<Id, (usize, Id)> = FastMap::default();
    // For a mitre vertex, its two rounds and the mitre plane's normal.
    let mut mitres: FastMap<Id, ([Id; 2], Vector)> = FastMap::default();
    // For two rounds beside an edge left sharp that meet otherwise.
    let mut creases: FastMap<Id, Crease> = FastMap::default();
    // For a vertex the ball rounds rolling along a ridge.
    let mut ridges: FastMap<Id, Ridge> = FastMap::default();
    // For a convex and a concave round beside an edge left sharp.
    let mut signed: FastMap<Id, Signed> = FastMap::default();
    // For a vertex where a face's two edges run on in one line set back
    // differently, that face.
    let mut step_faces: FastMap<Id, usize> = FastMap::default();
    // For a vertex of four edges or more with one left sharp whose two
    // faces' corners stand apart on it.
    let mut sharp_sides: FastMap<Id, SharpSide> = FastMap::default();
    // For a vertex of four faces where one strip ends cut by the two
    // beyond its own.
    let mut splits: FastMap<Id, SplitEnd> = FastMap::default();
    // For a vertex the ball rolls through, a convex and a concave round
    // meeting there.
    let mut elbows: FastMap<Id, Elbow> = FastMap::default();
    for &v in &vertices {
        if stop.is_some_and(|end| end.far == v) {
            method.insert(v, RoundVertex::Sharp);
            continue;
        }
        // A setback corner closes on the patch over its opening.
        if setbacks.contains_key(&v) {
            method.insert(v, RoundVertex::Patch);
            continue;
        }
        let Some(round) = faces_round(&planar.faces, v) else {
            return Ok(None);
        };
        let here: Vec<&Seat> = keys
            .iter()
            .filter(|(a, b)| *a == v || *b == v)
            .map(|k| &seats[k])
            .collect();
        let blended: Vec<&Seat> = here
            .iter()
            .copied()
            .filter(|s| sections.contains_key(&s.edge))
            .collect();
        // A face whose two edges here run on in one line, set back
        // differently (ADR 0001, §13, question 5): with every edge here
        // rounded, the strips end level where their other faces' corners
        // stand and the patch closes the hole, its side on that face.
        let stepped: Vec<usize> = round
            .iter()
            .copied()
            .filter(|f| steps.contains_key(&(*f, v)))
            .collect();
        if !stepped.is_empty() {
            if stepped.len() != 1 || blended.len() + 1 < here.len() || here.len() < 4 {
                return Ok(None);
            }
            // One edge here left sharp: the patch runs along it between its
            // faces' corners (as at a vertex of rounds with one left sharp).
            // On the stepped face itself, that face's corner on it is the
            // vertex (the edge is set back by nothing).
            if blended.len() + 1 == here.len() {
                let Some(sharp) = here.iter().find(|s| !sections.contains_key(&s.edge)) else {
                    return Ok(None);
                };
                let side = if sharp.faces.contains(&stepped[0]) {
                    let other = if sharp.faces[0] == stepped[0] {
                        sharp.faces[1]
                    } else {
                        sharp.faces[0]
                    };
                    let at_v = planar.points[&v];
                    let off = corners[&(other, v)] - at_v;
                    (off.magnitude() > reach).then_some(SharpSide {
                        sharp: sharp.edge,
                        near: stepped[0],
                        far: other,
                    })
                } else {
                    sharp_side_at(planar, &here, &sections, corners, v, reach)
                };
                if let Some(side) = side {
                    sharp_sides.insert(v, side);
                }
            }
            step_faces.insert(v, stepped[0]);
            if round.iter().any(|f| consumed[*f]) {
                return Ok(None);
            }
            method.insert(v, RoundVertex::Patch);
            continue;
        }
        let chosen = match (here.len(), blended.len()) {
            (_, 0) => RoundVertex::Sharp,
            (3, 1) => {
                // The strip ends in the third face, cut by its plane: square
                // to the edge, its section's arc; leaning, the ellipse.
                let seat = blended[0];
                let Some(third) = round.iter().copied().find(|f| !seat.faces.contains(f)) else {
                    return Ok(None);
                };
                let normal = planar.faces[third].normal;
                let square = normal.cross(seat.along).magnitude() <= tol.angular();
                let ends = if square {
                    let s = station[&(seat.edge, v)];
                    let at_end =
                        s.abs() <= reach || (s - section_length(planar, seat)).abs() <= reach;
                    at_end && stands_level(seat.edge, v)
                } else {
                    // Each contact ends in the third face's plane and on
                    // its own face. The third face can extend to meet the
                    // strip: a roof over a rib ends it on the roof's plane,
                    // even where the roof's outline lies beyond the rib.
                    // A plane nearly parallel to the edge cuts no end.
                    let on = |k: usize| {
                        let corner = corners[&(seat.faces[k], v)];
                        (corner - planar.points[&v]).dot(normal).abs() <= reach
                            && within_face(planar, seat.faces[k], corner, reach)
                    };
                    let cuts = normal.dot(seat.along).abs() > tol.angular() && on(0) && on(1);
                    // Past the face, the end stands in its plane where the
                    // plane runs on through the round's material (a band
                    // running up under a roof): the cut caps the band there,
                    // the face carried on over it.
                    // At a trihedral vertex the three half-spaces give
                    // the material exactly. A ray's crossing parity alone
                    // cannot tell which side it ends on at infinity.
                    let cone = seat
                        .convex
                        .then(|| corner_material(planar, &sections, &here, &round, v));
                    let under = |p: Point| {
                        cone.as_ref().is_some_and(|cone| {
                            [1.0, -1.0].iter().all(|side| {
                                cone.height(p + normal * (side * 10.0 * reach)).0 <= 0.0
                            })
                        })
                    };
                    cuts && {
                        let (section, _) = &sections[&seat.edge];
                        let order = section.order();
                        let s = level[&(seat.edge, v)];
                        let (end, (a, b)) =
                            section.plane_end(order, [s[order[0]], s[order[1]]], normal, tol)?;
                        (0..=16).all(|k| {
                            let t = a + (b - a) * f64::from(k) / 16.0;
                            ogeom_geom::Curve3d::point_at(&end, t, tol).is_ok_and(|p| {
                                !seat.convex || within_face(planar, third, p, reach) || under(p)
                            })
                        })
                    }
                };
                if !ends {
                    return Ok(None);
                }
                flush.insert(v, (third, seat.edge));
                RoundVertex::Flush
            }
            // A conic round beside an edge left sharp: no mitre or crease is
            // read from its section. A convex and a concave band close on
            // the signed patch, which reads only the strips' end sections
            // and their faces' setback corners; two of one sense are left
            // to the tools that meet them by intersection.
            (3, 2) if blended.iter().any(|s| conic.contains(&s.edge)) => {
                let Some(corner) = signed_at(&sections, &here, &round, corners, v, planar, reach)
                else {
                    return Ok(None);
                };
                if here.iter().any(|s| s.edge == corner.sharp && !s.convex)
                    || blended.iter().any(|s| varying.contains(&s.edge))
                    || round.iter().any(|f| consumed[*f])
                {
                    return Ok(None);
                }
                signed.insert(v, corner);
                method.insert(v, RoundVertex::Signed);
                continue;
            }
            (3, 2) => {
                match mitre(planar, &sections, &here, &round, corners, v, reach, tol)? {
                    Some((pair, normal)) => {
                        mitres.insert(v, (pair, normal));
                    }
                    None => {
                        if let Some(crease) =
                            crease_at(&sections, &here, &round, corners, v, planar, reach)
                        {
                            creases.insert(v, crease);
                        } else if let Some(corner) =
                            signed_at(&sections, &here, &round, corners, v, planar, reach)
                        {
                            signed.insert(v, corner);
                            if round.iter().any(|f| {
                                consumed[*f]
                                    && !common
                                        .as_ref()
                                        .is_some_and(|c| c.vertex == v && c.shared == *f)
                            }) {
                                return Ok(None);
                            }
                            method.insert(v, RoundVertex::Signed);
                            continue;
                        } else {
                            return Ok(None);
                        }
                    }
                }
                RoundVertex::Mitre
            }
            // Rounds at every edge: one ball touching every face at its
            // setback corner, or the patch, at three edges or more of one
            // sense.
            (n, k) if n >= 3 && k == n => {
                let radius = sections[&blended[0].edge].1;
                let convex = blended[0].convex;
                // Rolling, a convex and a concave round with the third edge
                // rounded too close on the ball's sweep round the lone
                // band's end.
                if rolling && n == 3 && blended.iter().any(|s| s.convex != convex) {
                    let elbow =
                        elbow_at(planar, &sections, &blended, &round, corners, v, reach, tol)?;
                    elbows.insert(v, elbow);
                    if round.iter().any(|f| consumed[*f]) {
                        return Ok(None);
                    }
                    method.insert(v, RoundVertex::Elbow);
                    continue;
                }
                // A conic round's section is no ball's: its corner is the
                // patch's.
                let conics = blended.iter().any(|s| conic.contains(&s.edge));
                // A varying strip has no skew end.
                if blended
                    .iter()
                    .any(|s| varying.contains(&s.edge) && !stands_level(s.edge, v))
                {
                    return Ok(None);
                }
                let alike = !conics
                    && blended.iter().all(|s| {
                        s.convex == convex
                            && sections[&s.edge].1 == radius
                            && stands_level(s.edge, v)
                    });
                let ball = if alike {
                    one_ball(planar, &round, v, radius, convex, tol)
                } else {
                    None
                };
                let ridge = if n == 4
                    && !conics
                    && blended
                        .iter()
                        .all(|s| s.convex && sections[&s.edge].1 == radius)
                {
                    ridge_at(planar, &round, v, radius, corners, reach, tol)
                } else {
                    None
                };
                let fits = ball.as_ref().is_some_and(|(_, feet)| {
                    round
                        .iter()
                        .zip(feet)
                        .all(|(f, foot)| foot.distance(corners[&(*f, v)]) <= reach)
                });
                if !fits && let Some(ridge) = ridge {
                    ridges.insert(v, ridge);
                    if round.iter().any(|f| consumed[*f]) {
                        return Ok(None);
                    }
                    method.insert(v, RoundVertex::Ridge);
                    continue;
                }
                match ball {
                    Some((_, feet))
                        if round
                            .iter()
                            .zip(&feet)
                            .all(|(f, foot)| foot.distance(corners[&(*f, v)]) <= reach) =>
                    {
                        RoundVertex::Sphere
                    }
                    // Mixed convexity at four edges or more closes on the
                    // patch too (ADR 0001, §13, question 7), proved against
                    // the solid's own material there.
                    _ if n == 3
                        || blended.iter().all(|s| s.convex == convex)
                        || local_cone(planar, &here, &round, v).is_some() =>
                    {
                        RoundVertex::Patch
                    }
                    _ => return Ok(None),
                }
            }
            // One round at a vertex of four faces, the two beyond its own
            // meeting on an edge left sharp: its strip carried on ends cut by
            // both their planes, the cuts meeting on the sharp edge.
            (4, 1) => {
                let seat = blended[0];
                if varying.contains(&seat.edge) || round.iter().any(|f| consumed[*f]) {
                    return Ok(None);
                }
                let (section, _) = &sections[&seat.edge];
                let Some(end) = split_end(planar, section, seat, &here, corners, v, reach, tol)?
                else {
                    return Ok(None);
                };
                splits.insert(v, end);
                RoundVertex::Flush
            }
            // Every edge rounded but one, left sharp: the patch closes the
            // hole, along the sharp edge between its faces' corners where
            // they stand apart on it.
            (n, k) if n >= 4 && k + 1 == n => {
                if let Some(side) = sharp_side_at(planar, &here, &sections, corners, v, reach) {
                    sharp_sides.insert(v, side);
                }
                RoundVertex::Patch
            }
            _ => return Ok(None),
        };
        // Beside a consumed face only a strip's flush end and a corner's
        // sphere are built: the other corners read that face's corner.
        if round.iter().any(|f| consumed[*f])
            && !matches!(
                chosen,
                RoundVertex::Sharp | RoundVertex::Flush | RoundVertex::Sphere
            )
        {
            return Ok(None);
        }
        // A conic round closes flush in its third face alone, on the signed
        // patch (taken above), or on the patch with others at a vertex
        // rounded on every edge; its other corners are not built here yet.
        let ends_conic = seats
            .values()
            .any(|s| conic.contains(&s.edge) && (s.ends.0 == v || s.ends.1 == v));
        if ends_conic
            && !matches!(
                chosen,
                RoundVertex::Flush | RoundVertex::Sharp | RoundVertex::Patch
            )
        {
            return Ok(None);
        }
        let ends_varying = seats
            .values()
            .any(|s| varying.contains(&s.edge) && (s.ends.0 == v || s.ends.1 == v));
        if ends_varying && !matches!(chosen, RoundVertex::Flush | RoundVertex::Sharp) {
            return Ok(None);
        }
        method.insert(v, chosen);
    }
    if let Some(end) = stop
        && !signed
            .values()
            .any(|c| c.rounds[1] == end.edge && !c.sharp_convex)
    {
        return Ok(None);
    }
    let mut continuations = FastMap::default();
    for (fi, a, b, edge) in reversed {
        let (v, q) = if method[&a] == RoundVertex::Sharp {
            (b, a)
        } else {
            (a, b)
        };
        let Some(corner) = signed.get(&v) else {
            return Ok(None);
        };
        if method[&q] != RoundVertex::Sharp
            || corner.sharp != edge
            || fi != corner.other
            || !sharp::continues_on_plane(
                planar,
                corner,
                v,
                q,
                &seats_at(&keys, seats, q),
                corners,
                reach,
            )
        {
            return Ok(None);
        }
        continuations.insert(v, q);
    }
    if let Some(c) = &common
        && (!signed.contains_key(&c.vertex)
            || c.ends
                .iter()
                .any(|e| flush.get(&e.far) != Some(&(c.face, e.edge))))
    {
        return Ok(None);
    }
    // Rolling, no vertex closes on a patch: refused by name where one
    // would.
    if rolling {
        for &v in &vertices {
            if !matches!(method[&v], RoundVertex::Patch | RoundVertex::Signed) {
                continue;
            }
            let here = seats_at(&keys, seats, v);
            let sharp = here.iter().any(|s| !sections.contains_key(&s.edge));
            let mixed = here
                .iter()
                .filter(|s| sections.contains_key(&s.edge))
                .any(|s| s.convex != here[0].convex);
            let p = planar.points[&v];
            ogeom_core::ogeom_bail!(
                Construction,
                "a rolling corner does not close the vertex at ({:.6}, {:.6}, {:.6}): {}",
                p.x,
                p.y,
                p.z,
                if sharp && mixed {
                    "a convex and a concave round meet there beside an edge left sharp, \
                     and no sphere or torus the ball sweeps closes the opening"
                } else {
                    "the rounds meeting there leave an opening no sphere or torus the ball \
                     sweeps closes"
                }
            );
        }
    }

    // A skew end opposite a flush end can leave just one short contact.
    // Both signed corners and mitres cut the strips through the shared face.
    let mixed = signed.iter().map(|(&v, c)| (v, c.rounds, c.shared));
    let convex = mitres.iter().filter_map(|(&v, &(pair, _))| {
        let [a, b] = pair.map(|edge| edge_seat[&edge]);
        if !a.convex {
            return None;
        }
        let shared = a.faces.into_iter().find(|f| b.faces.contains(f))?;
        Some((v, pair, shared))
    });
    let mut precise = ogeom_core::FastSet::default();
    for (v, pair, face) in mixed.chain(convex) {
        for edge in pair {
            let seat = edge_seat[&edge];
            let (a, b) = seat.ends;
            let far = if v == a { b } else { a };
            if !flush.contains_key(&far) {
                continue;
            }
            let other = seat.faces[usize::from(seat.faces[0] == face)];
            let rail = corners[&(face, b)] - corners[&(face, a)];
            if rail.magnitude() > reach
                || corners[&(other, a)].distance(corners[&(other, b)]) <= reach
            {
                continue;
            }
            if rail.dot(seat.along) <= tol.confusion()
                || !super::fallback::contact_on_face(
                    planar,
                    face,
                    corners[&(face, a)],
                    corners[&(face, b)],
                    tol.confusion(),
                )
            {
                return Ok(None);
            }
            // A skew cut can keep part of a section whose other foot has
            // already left the face. That needs a change of seat.
            for band in pair {
                let section = &sections[&band].0;
                let i = usize::from(edge_seat[&band].faces[1] == face);
                let [s, t] = level[&(band, v)];
                if !super::fallback::contact_on_face(
                    planar,
                    face,
                    section.contact(i, s),
                    section.contact(i, t),
                    tol.confusion(),
                ) {
                    return Ok(None);
                }
            }
            // The other end of this wall can be equally thin. Keep each
            // short side distinct on every face incident to its ends.
            let wall = &planar.faces[face].corners;
            for (&p, &q) in wall.iter().zip(wall.iter().cycle().skip(1)) {
                let kept = corners[&(face, q)] - corners[&(face, p)];
                if kept.magnitude() <= reach {
                    let side = planar.points[&q] - planar.points[&p];
                    if set_back_past(kept, side, tol.confusion()) {
                        return Ok(None);
                    }
                    precise.extend([p, q]);
                }
            }
        }
    }

    let corner_reach = |v| {
        if precise.contains(&v) {
            tol.confusion()
        } else {
            reach
        }
    };
    // The sheet's points, shared by index.
    let mut points: Vec<Point> = Vec::new();
    let mut at: FastMap<(usize, Id), usize> = {
        let mut sorted: Vec<_> = corners
            .iter()
            .map(|(&(fi, v), &p)| ((fi, v), rail(fi, v, p)))
            .collect();
        sorted.sort_unstable_by_key(|(k, _)| *k);
        sorted
            .into_iter()
            .map(|(k, p)| (k, index_of(&mut points, p, corner_reach(k.1))))
            .collect()
    };
    let mut point = |p: Point| index_of(&mut points, p, reach);
    let cap = stop.map(|end| (end, point(end.at), point(planar.points[&end.far])));
    if let Some(c) = &common {
        for end in &c.ends {
            at.insert((c.shared, end.far), point(end.hit));
        }
    }
    // Each setback corner's rails, by vertex, strip and face.
    let mut rails: FastMap<(Id, Id, usize), usize> = FastMap::default();
    for c in setback_at {
        for end in &c.ends {
            for (face, p) in end.rails {
                rails.insert((c.vertex, end.edge, face), point(p));
            }
        }
    }
    // Each elbow's bands' feet on its cap, by vertex and band.
    let mut elbow_list: Vec<(Id, &Elbow)> = elbows.iter().map(|(v, e)| (*v, e)).collect();
    elbow_list.sort_unstable_by_key(|(v, _)| *v);
    let mut elbow_feet: FastMap<(Id, Id), usize> = FastMap::default();
    for &(v, elbow) in &elbow_list {
        for band in &elbow.bands {
            elbow_feet.insert((v, band.edge), point(band.foot));
        }
    }
    // Each ridge's balls' feet, by vertex, face and ball.
    let mut ridge_points: FastMap<(Id, usize, usize), usize> = FastMap::default();
    let mut ridge_list: Vec<(&Id, &Ridge)> = ridges.iter().collect();
    ridge_list.sort_unstable_by_key(|(v, _)| **v);
    for &(&v, ridge) in &ridge_list {
        for k in 0..2 {
            for f in [ridge.faces[0], ridge.faces[1 + 2 * k], ridge.faces[2]] {
                if let Some(foot) = ridge.foot(k, f) {
                    ridge_points.insert((v, f, k), point(foot));
                }
            }
        }
    }
    // At each step, each of the stepped face's strips' corner there: on its
    // contact on that face at the station of its other face's corner, and
    // that station.
    let mut step_points: FastMap<(Id, Id), (usize, f64)> = FastMap::default();
    let mut step_list: Vec<(Id, usize)> = step_faces.iter().map(|(v, f)| (*v, *f)).collect();
    step_list.sort_unstable();
    for &(v, face) in &step_list {
        for seat in seats_at(&keys, seats, v) {
            let Some(k) = seat.faces.iter().position(|f| *f == face) else {
                continue;
            };
            let Some((section, _)) = sections.get(&seat.edge) else {
                // An edge left sharp there runs on to the vertex.
                step_points.insert((v, seat.edge), (point(planar.points[&v]), 0.0));
                continue;
            };
            let other = corners[&(seat.faces[1 - k], v)];
            let s = (other - section.crease(0.0)).dot(seat.along);
            step_points.insert((v, seat.edge), (point(section.contact(k, s)), s));
        }
    }
    // Where face `fi`'s ring passes vertex `v`, coming from `prev`: its
    // setback corner, or at a ridge's faces either side the two balls'
    // feet, the one of the ball the arriving edge's strip ends on first.
    let passes = |fi: usize, prev: Id, v: Id| -> Option<Vec<usize>> {
        if let Some((end, tip, far)) = cap
            && v == end.far
            && edge_seat[&end.edge].faces.contains(&fi)
        {
            let rail = at[&(fi, v)];
            let arriving = seats.get(&(prev.min(v), prev.max(v)))?;
            return Some(if arriving.edge == end.edge {
                vec![rail, tip, far]
            } else {
                vec![far, tip, rail]
            });
        }
        if let Some(&(third, _)) = flush.get(&v)
            && third == fi
        {
            // The strip's end takes the face's corner: from the arriving
            // side's contact to the leaving side's. Where a contact runs
            // past its side's far end, the end crosses the outline.
            let arriving = seats.get(&(prev.min(v), prev.max(v)))?;
            let leaving = seats_at(&keys, seats, v)
                .into_iter()
                .find(|s| s.edge != arriving.edge && s.faces.contains(&fi))?;
            let other = |s: &Seat| s.faces.iter().copied().find(|f| *f != fi);
            return Some(vec![
                *at.get(&(other(arriving)?, v))?,
                *at.get(&(other(leaving)?, v))?,
            ]);
        }
        if let Some(elbow) = elbows.get(&v)
            && elbow.cap == fi
        {
            // Round the sweep's foot on the cap, from the arriving band's
            // foot to the leaving one's.
            let arriving = seats.get(&(prev.min(v), prev.max(v)))?;
            let leaving = elbow.bands.iter().find(|b| b.edge != arriving.edge)?;
            return Some(vec![
                *elbow_feet.get(&(v, arriving.edge))?,
                *elbow_feet.get(&(v, leaving.edge))?,
            ]);
        }
        if setbacks.contains_key(&v) {
            // From the arriving strip's rail on this face to the leaving
            // one's.
            let arriving = seats.get(&(prev.min(v), prev.max(v)))?;
            let leaving = seats_at(&keys, seats, v)
                .into_iter()
                .find(|s| s.edge != arriving.edge && s.faces.contains(&fi))?;
            return Some(vec![
                *rails.get(&(v, arriving.edge, fi))?,
                *rails.get(&(v, leaving.edge, fi))?,
            ]);
        }
        if let Some(side) = sharp_sides.get(&v)
            && side.near == fi
            && step_faces.get(&v) == Some(&fi)
        {
            // A stepped face beside its sharp partner: from the rounded
            // edge's step point to the vertex, then along the sharp edge to
            // the other face's corner; or back.
            let arriving = seats.get(&(prev.min(v), prev.max(v)))?;
            let rounded = seats_at(&keys, seats, v)
                .into_iter()
                .find(|s| s.edge != side.sharp && s.faces.contains(&fi))?;
            let (step, vertex, far) = (
                step_points.get(&(v, rounded.edge))?.0,
                step_points.get(&(v, side.sharp))?.0,
                at[&(side.far, v)],
            );
            return Some(if arriving.edge == side.sharp {
                vec![far, vertex, step]
            } else {
                vec![step, vertex, far]
            });
        }
        if let Some(side) = sharp_sides.get(&v)
            && side.near == fi
        {
            // Along the sharp edge from this face's corner to the other's,
            // or in from the other's where the walk comes down the edge.
            let (near, far) = (at[&(fi, v)], at[&(side.far, v)]);
            let arriving = seats.get(&(prev.min(v), prev.max(v)))?;
            return Some(if arriving.edge == side.sharp {
                vec![far, near]
            } else {
                vec![near, far]
            });
        }
        if step_faces.get(&v) == Some(&fi) {
            // From the arriving strip's corner to the leaving one's.
            let arriving = seats.get(&(prev.min(v), prev.max(v)))?;
            let leaving = seats_at(&keys, seats, v)
                .into_iter()
                .find(|s| s.edge != arriving.edge && s.faces.contains(&fi))?;
            return Some(vec![
                step_points.get(&(v, arriving.edge))?.0,
                step_points.get(&(v, leaving.edge))?.0,
            ]);
        }
        let Some(ridge) = ridges.get(&v) else {
            return Some(vec![at[&(fi, v)]]);
        };
        if fi != ridge.faces[0] && fi != ridge.faces[2] {
            return Some(vec![at[&(fi, v)]]);
        }
        let seat = seats.get(&(prev.min(v), prev.max(v)))?;
        let first = ridge.ball_of(seat)?;
        Some(vec![
            ridge_points[&(v, fi, first)],
            ridge_points[&(v, fi, 1 - first)],
        ])
    };
    // The faces' setback polygons: none crossing itself or another, none
    // turned over.
    let mut rings: Vec<super::assemble::Ring> = Vec::with_capacity(planar.faces.len());
    let mut ring_holes: Vec<Vec<Vec<usize>>> = Vec::with_capacity(planar.faces.len());
    for (fi, face) in planar.faces.iter().enumerate() {
        if consumed[fi] {
            continue;
        }
        let mut walked = Vec::new();
        for walk in face.loops() {
            let n = walk.len();
            let mut ring = Vec::with_capacity(n);
            for k in 0..n {
                let Some(pts) = passes(fi, walk[(k + n - 1) % n], walk[k]) else {
                    return Ok(None);
                };
                ring.extend(pts);
            }
            // A contact landing on the next corner meets it in one point,
            // no side of its own.
            ring.dedup();
            while ring.len() > 1 && ring.first() == ring.last() {
                ring.pop();
            }
            walked.push(ring);
        }
        let outer = walked.remove(0);
        rings.push((outer, vec![super::Origin::Face(fi)], Some(face.normal)));
        ring_holes.push(walked);
    }
    // A sliver of a face, set back to within the sheet's reach, may read
    // turned over; the sheet merges it. An outline folded over itself is
    // no sliver, and no solid the sheet closes holds it.
    if !super::guards::rings_fit_holed(&points, &rings, &ring_holes, tol)?
        && (stop.is_some() || !continuations.is_empty() || common.is_some())
    {
        return Ok(None);
    }
    if super::guards::rings_cross(&points, &rings, &ring_holes, tol) {
        return Ok(None);
    }

    // The sheet's edges: straight segments by their ends, and each strip's
    // end arcs by edge and vertex.
    let mut edges: Vec<SheetEdge> = Vec::new();
    let mut segments: FastMap<(usize, usize), usize> = FastMap::default();
    // A varying strip's contacts bend with its law: each is its section's
    // contact curve between its corners, shared by the strip and the face,
    // set down first where a straight one would go.
    let mut contact_list: Vec<Id> = varying.iter().copied().collect();
    contact_list.sort_unstable();
    for edge in contact_list {
        let (section, _) = &sections[&edge];
        let seat = edge_seat[&edge];
        for k in 0..2 {
            let face = seat.faces[k];
            let (a, b) = (at[&(face, seat.ends.0)], at[&(face, seat.ends.1)]);
            let (curve, range) = section.contact_curve(k, (0.0, section.length()), tol)?;
            let start = ogeom_geom::Curve3d::point_at(&curve, range.0, tol)?;
            let ends = if start.distance(points[a]) <= start.distance(points[b]) {
                (a, b)
            } else {
                (b, a)
            };
            segments.insert((a.min(b), a.max(b)), edges.len());
            edges.push(SheetEdge {
                ends,
                curve: Some((curve, range)),
            });
        }
    }
    let mut segment = |edges: &mut Vec<SheetEdge>, a: usize, b: usize| -> (usize, bool) {
        let key = (a.min(b), a.max(b));
        let index = *segments.entry(key).or_insert_with(|| {
            edges.push(SheetEdge {
                ends: key,
                curve: None,
            });
            edges.len() - 1
        });
        (index, edges[index].ends.0 == a)
    };
    // Each strip's arc at each end: the edge's index, from the first face's
    // corner to the second's.
    let mut arcs: FastMap<(Id, Id), (usize, bool)> = FastMap::default();
    // Each split end's meeting point and its two cuts, by strip and vertex.
    let mut split_paths: FastMap<(Id, Id), (usize, [usize; 2])> = FastMap::default();
    // For each crease vertex: the smaller round's corner on the far face,
    // the larger's corner on the sharp edge, and the larger's end there.
    let mut crease_corners: FastMap<Id, (usize, usize, usize)> = FastMap::default();
    let mut strip_list: Vec<Id> = sections.keys().copied().collect();
    strip_list.sort_unstable();
    // The strips over no length of their edge (an upright edge of a plate
    // rounded at half its thickness, both its faces consumed): each end the
    // other's, the vertex blends either side meeting on it.
    let collapsed: Vec<Id> = strip_list
        .iter()
        .copied()
        .filter(|edge| {
            let seat = edge_seat[edge];
            let (a, b) = seat.ends;
            seat.faces.iter().all(|f| at[&(*f, a)] == at[&(*f, b)])
        })
        .collect();
    for edge in &strip_list {
        let (section, _) = &sections[edge];
        let seat = edge_seat[edge];
        for v in [seat.ends.0, seat.ends.1] {
            let order = section.order();
            let [from_face, _] = order;
            let (p0, p1) = (at[&(seat.faces[0], v)], at[&(seat.faces[1], v)]);
            if let Some(c) = &mut common
                && let Some(end) = c.ends.iter_mut().find(|e| e.edge == *edge)
            {
                let Some(curve) = end.conics[usize::from(v == end.far)].take() else {
                    return Ok(None);
                };
                let [a, b] = order.map(|i| {
                    let f = seat.faces[i];
                    at[&(f, if f == c.shared { end.far } else { v })]
                });
                arcs.insert((*edge, v), (edges.len(), from_face == 0));
                edges.push(SheetEdge {
                    ends: (a, b),
                    curve: Some((curve, end.range)),
                });
                continue;
            }
            if v == seat.ends.1
                && collapsed.contains(edge)
                && let Some(&shared) = arcs.get(&(*edge, seat.ends.0))
            {
                arcs.insert((*edge, v), shared);
                continue;
            }
            if creases.contains_key(&v) {
                continue;
            }
            // A split end: its two cuts, from the strip's first face's corner
            // to the meeting point and on to the second's.
            if let Some(split) = splits.get(&v)
                && split.edge == *edge
            {
                let meet = index_of(&mut points, split.meet, reach);
                let mut path = [0; 2];
                for (k, (curve, range, from_corner)) in split.cuts.iter().enumerate() {
                    let corner = at[&(seat.faces[k], v)];
                    edges.push(SheetEdge {
                        ends: if *from_corner {
                            (corner, meet)
                        } else {
                            (meet, corner)
                        },
                        curve: Some((curve.clone(), *range)),
                    });
                    path[k] = edges.len() - 1;
                }
                split_paths.insert((*edge, v), (meet, path));
                continue;
            }
            // At a setback corner the strip ends square at its setback,
            // between its rails.
            if setbacks.contains_key(&v) {
                let (Some(&q0), Some(&q1)) = (
                    rails.get(&(v, *edge, seat.faces[0])),
                    rails.get(&(v, *edge, seat.faces[1])),
                ) else {
                    return Ok(None);
                };
                let (curve, range) = section.arc_at(station[&(*edge, v)], tol)?;
                edges.push(SheetEdge {
                    ends: if from_face == 0 { (q0, q1) } else { (q1, q0) },
                    curve: Some((curve, range)),
                });
                arcs.insert((*edge, v), (edges.len() - 1, from_face == 0));
                continue;
            }
            // At an elbow each band carried round ends square at the station
            // of its corner on its other face, from its foot on the cap.
            if let Some(band) = elbows.get(&v).and_then(|e| e.band(*edge)) {
                let foot = elbow_feet[&(v, *edge)];
                let (q0, q1) = if seat.faces[0] == elbows[&v].cap {
                    (foot, p1)
                } else {
                    (p0, foot)
                };
                let (curve, range) = section.arc_at(band.station, tol)?;
                edges.push(SheetEdge {
                    ends: if from_face == 0 { (q0, q1) } else { (q1, q0) },
                    curve: Some((curve, range)),
                });
                arcs.insert((*edge, v), (edges.len() - 1, from_face == 0));
                continue;
            }
            // At a step the stepped face's strips end level where their
            // other faces' corners stand.
            if let Some(&(q, s)) = step_points.get(&(v, *edge)) {
                let face = step_faces[&v];
                let (q0, q1) = if seat.faces[0] == face {
                    (q, p1)
                } else {
                    (p0, q)
                };
                let (curve, range) = section.arc_at(s, tol)?;
                edges.push(SheetEdge {
                    ends: if from_face == 0 { (q0, q1) } else { (q1, q0) },
                    curve: Some((curve, range)),
                });
                arcs.insert((*edge, v), (edges.len() - 1, from_face == 0));
                continue;
            }
            // At a ridge the strip ends on its cap's ball, its section's arc
            // through the ball's feet.
            if let Some(ridge) = ridges.get(&v) {
                let Some(k) = ridge.ball_of(seat) else {
                    return Ok(None);
                };
                let (Some(&q0), Some(&q1)) = (
                    ridge_points.get(&(v, seat.faces[0], k)),
                    ridge_points.get(&(v, seat.faces[1], k)),
                ) else {
                    return Ok(None);
                };
                let s = (ridge.balls[k].0 - section.crease(0.0)).dot(seat.along);
                let (curve, range) = section.arc_at(s, tol)?;
                edges.push(SheetEdge {
                    ends: if from_face == 0 { (q0, q1) } else { (q1, q0) },
                    curve: Some((curve, range)),
                });
                arcs.insert((*edge, v), (edges.len() - 1, from_face == 0));
                continue;
            }
            // At a mitre the second round ends on the first's end: the two
            // equal cylinders meet in the mitre plane, on one ellipse.
            if let Some(([first, _], _)) = mitres.get(&v)
                && *first != *edge
            {
                let (shared, _) = arcs[&(*first, v)];
                let ends = edges[shared].ends;
                if !(ends == (p0, p1) || ends == (p1, p0)) {
                    return Ok(None);
                }
                arcs.insert((*edge, v), (shared, ends.0 == p0));
                continue;
            }
            // A flush end in a face leaning across the edge.
            let leaning = flush.get(&v).and_then(|(third, at_edge)| {
                let n = planar.faces[*third].normal;
                (*at_edge == *edge && n.cross(seat.along).magnitude() > tol.angular()).then_some(n)
            });
            let (curve, range) = if let Some((_, normal)) = mitres.get(&v) {
                let s = level[&(*edge, v)];
                section.plane_end(order, [s[order[0]], s[order[1]]], *normal, tol)?
            } else if let Some(normal) = leaning {
                let s = level[&(*edge, v)];
                section.plane_end(order, [s[order[0]], s[order[1]]], normal, tol)?
            } else if stands_level(*edge, v) {
                section.arc_at(station[&(*edge, v)], tol)?
            } else {
                let s = level[&(*edge, v)];
                section.skew_end(order, [s[order[0]], s[order[1]]], tol)?
            };
            // The arc runs from the first face of its order's contact.
            let ends = if from_face == 0 { (p0, p1) } else { (p1, p0) };
            edges.push(SheetEdge {
                ends,
                curve: Some((curve, range)),
            });
            arcs.insert((*edge, v), (edges.len() - 1, from_face == 0));
        }
    }

    // Where two rounds meet in a crease beside an edge left sharp: each
    // strip's end at the vertex as a path of edges from its first face's
    // corner to its second's, and the smaller's corner on the far face.
    let mut end_paths: FastMap<(Id, Id), Vec<usize>> = FastMap::default();
    for (key, (_, path)) in &split_paths {
        end_paths.insert(*key, path.to_vec());
    }
    let mut strip_corner: FastMap<(Id, usize, Id), usize> = FastMap::default();
    if let Some(c) = &common {
        for end in &c.ends {
            strip_corner.insert((end.edge, c.shared, c.vertex), at[&(c.shared, end.far)]);
        }
    }
    let mut crease_list: Vec<(&Id, &Crease)> = creases.iter().collect();
    crease_list.sort_unstable_by_key(|(v, _)| **v);
    for (&v, crease) in crease_list {
        let Some(built) = crease_edges(planar, &sections, &edge_seat, crease, v, &level, tol)?
        else {
            return Ok(None);
        };
        let [small, large] = crease.pair;
        let c_f = at[&(crease.shared, v)];
        let p_b = at[&(crease.near, v)];
        // The smaller's corner on the far face where the crease ends on the
        // sharp edge itself: the larger's flush end there has shrunk to it.
        if built.q.distance(points[p_b]) <= reach {
            edges.push(SheetEdge {
                ends: (c_f, p_b),
                curve: Some(built.crease),
            });
            let crease_edge = edges.len() - 1;
            end_paths.insert((small, v), vec![crease_edge]);
            end_paths.insert((large, v), vec![crease_edge]);
            strip_corner.insert((small, crease.far, v), p_b);
            continue;
        }
        points.push(built.q);
        let q = points.len() - 1;
        edges.push(SheetEdge {
            ends: (c_f, q),
            curve: Some(built.crease),
        });
        let crease_edge = edges.len() - 1;
        let (t_q, t_b) = built.arc_ends;
        let (ends, range) = if t_b < t_q {
            ((p_b, q), (t_b, t_q))
        } else {
            ((q, p_b), (t_q, t_b))
        };
        edges.push(SheetEdge {
            ends,
            curve: Some((built.arc, range)),
        });
        let arc_edge = edges.len() - 1;
        end_paths.insert((small, v), vec![crease_edge]);
        end_paths.insert((large, v), vec![crease_edge, arc_edge]);
        strip_corner.insert((small, crease.far, v), q);
        crease_corners.insert(v, (q, p_b, arc_edge));
    }

    // At a step the stepped face's strips' corners there are their own.
    for &(v, face) in &step_list {
        for seat in seats_at(&keys, seats, v) {
            if let Some(&(q, _)) = step_points.get(&(v, seat.edge)) {
                strip_corner.insert((seat.edge, face, v), q);
            }
        }
    }
    // At a setback corner each strip's corners are its rails.
    for (&(v, edge, face), &q) in &rails {
        strip_corner.insert((edge, face, v), q);
    }
    // At an elbow each band carried round ends on the cap at its foot, and
    // the cap runs between the two feet along the sweep's contact circle.
    let mut elbow_arcs: FastMap<Id, usize> = FastMap::default();
    for &(v, elbow) in &elbow_list {
        for band in &elbow.bands {
            strip_corner.insert((band.edge, elbow.cap, v), elbow_feet[&(v, band.edge)]);
        }
        let (from, to) = (
            elbow_feet[&(v, elbow.bands[0].edge)],
            elbow_feet[&(v, elbow.bands[1].edge)],
        );
        let (curve, range) = elbow.cap_arc(tol)?;
        edges.push(SheetEdge {
            ends: (from, to),
            curve: Some((curve, range)),
        });
        elbow_arcs.insert(v, edges.len() - 1);
    }
    // Each setback corner's face trims, as sheet edges by vertex and face.
    let mut trim_edges: FastMap<(Id, usize), usize> = FastMap::default();
    for c in setback_at {
        for (k, trim) in c.trims.iter().enumerate() {
            let (from, to) = (&c.ends[k], &c.ends[(k + 1) % c.ends.len()]);
            let (Some(&a), Some(&b)) = (
                rails.get(&(c.vertex, from.edge, trim.face)),
                rails.get(&(c.vertex, to.edge, trim.face)),
            ) else {
                return Ok(None);
            };
            edges.push(SheetEdge {
                ends: (a, b),
                curve: Some((trim.conic.clone(), ogeom_geom::Curve3d::domain(&trim.conic))),
            });
            trim_edges.insert((c.vertex, trim.face), edges.len() - 1);
        }
    }
    // At a ridge each strip's corners are its cap's ball's feet.
    for &(&v, ridge) in &ridge_list {
        for seat in seats_at(&keys, seats, v) {
            if !sections.contains_key(&seat.edge) {
                continue;
            }
            let Some(k) = ridge.ball_of(seat) else {
                return Ok(None);
            };
            for f in seat.faces {
                let Some(&q) = ridge_points.get(&(v, f, k)) else {
                    return Ok(None);
                };
                strip_corner.insert((seat.edge, f, v), q);
            }
        }
    }
    // The faces: each with whether its surface's own normal faces out of
    // the solid along its ring (wound counter-clockwise from outside).
    let mut faces: Vec<(SheetFace, bool)> = Vec::new();
    // What each face of the sheet is built from, in turn: an original
    // face, an edge's strip or a vertex's sphere.
    let mut origins: Vec<Result<usize, Id>> = Vec::new();
    // Each original face's place in the sheet, `None` for one consumed.
    let mut face_at: Vec<Option<usize>> = vec![None; planar.faces.len()];
    let mut open_cap = None;
    for (fi, face) in planar.faces.iter().enumerate() {
        if consumed[fi] {
            continue;
        }
        // The outer loop's ring, then each hole's.
        let mut walked: Vec<Vec<(usize, bool)>> = Vec::new();
        for walk in face.loops() {
            let n = walk.len();
            let mut ring: Vec<(usize, bool)> = Vec::new();
            let mut at_corner: Vec<Corner> = Vec::with_capacity(n);
            for k in 0..n {
                let (prev, v, next) = (walk[(k + n - 1) % n], walk[k], walk[(k + 1) % n]);
                if elbows.get(&v).is_some_and(|e| e.cap == fi) {
                    let Some(pts) = passes(fi, prev, v) else {
                        return Ok(None);
                    };
                    let arc = elbow_arcs[&v];
                    let forward = edges[arc].ends == (pts[0], pts[1]);
                    if !forward && edges[arc].ends != (pts[1], pts[0]) {
                        return Ok(None);
                    }
                    at_corner.push((pts, vec![(arc, forward)]));
                    continue;
                }
                if setbacks.contains_key(&v) {
                    // Along the face's trim from the arriving strip's rail to
                    // the leaving one's.
                    let Some(pts) = passes(fi, prev, v) else {
                        return Ok(None);
                    };
                    let Some(&trim) = trim_edges.get(&(v, fi)) else {
                        return Ok(None);
                    };
                    let forward = edges[trim].ends == (pts[0], pts[1]);
                    if !forward && edges[trim].ends != (pts[1], pts[0]) {
                        return Ok(None);
                    }
                    at_corner.push((pts, vec![(trim, forward)]));
                    continue;
                }
                if step_faces.get(&v) == Some(&fi)
                    || sharp_sides.get(&v).is_some_and(|side| side.near == fi)
                    || stop
                        .is_some_and(|end| end.far == v && edge_seat[&end.edge].faces.contains(&fi))
                {
                    let Some(pts) = passes(fi, prev, v) else {
                        return Ok(None);
                    };
                    let lines = pts
                        .windows(2)
                        .map(|w| segment(&mut edges, w[0], w[1]))
                        .collect();
                    at_corner.push((pts, lines));
                    continue;
                }
                if let Some(corner) = signed.get(&v)
                    && fi == corner.carrier
                {
                    // The carrier stops at the far end of the sharp edge
                    // if the other face takes over the line there.
                    let own = at[&(fi, v)];
                    let other = at[&(corner.other, continuations.get(&v).copied().unwrap_or(v))];
                    let middle = index_of(&mut points, planar.points[&v], reach);
                    let arriving = seats.get(&(prev.min(v), prev.max(v)));
                    let pts = if arriving.is_some_and(|s| s.edge == corner.sharp) {
                        vec![other, middle, own]
                    } else {
                        vec![own, middle, other]
                    };
                    let lines = vec![
                        segment(&mut edges, pts[0], pts[1]),
                        segment(&mut edges, pts[1], pts[2]),
                    ];
                    at_corner.push((pts, lines));
                    continue;
                }
                if ridges
                    .get(&v)
                    .is_some_and(|r| fi == r.faces[0] || fi == r.faces[2])
                {
                    // Along the ridge's line on this face, from the arriving
                    // strip's ball's foot to the other's.
                    let Some(pts) = passes(fi, prev, v) else {
                        return Ok(None);
                    };
                    let line = segment(&mut edges, pts[0], pts[1]);
                    at_corner.push((pts, vec![line]));
                    continue;
                }
                if let Some(split) = splits.get(&v)
                    && let Some(k) = split.faces.iter().position(|f| *f == fi)
                {
                    // In along the edge beside the strip's face to its corner,
                    // along the cut to the sharp edge; or the other way.
                    let seat = edge_seat[&split.edge];
                    let corner = at[&(seat.faces[k], v)];
                    let (meet, path) = split_paths[&(split.edge, v)];
                    let cut = path[k];
                    let beside = seats
                        .get(&(prev.min(v), prev.max(v)))
                        .is_some_and(|s| s.faces.contains(&seat.faces[k]));
                    let (entry, exit) = if beside {
                        (corner, meet)
                    } else {
                        (meet, corner)
                    };
                    at_corner.push((vec![entry, exit], vec![(cut, edges[cut].ends.0 == entry)]));
                    continue;
                }
                match flush.get(&v) {
                    Some(&(third, edge)) if third == fi => {
                        // In from the face across the arriving edge, out to the
                        // face across the leaving one: each a strip's face.
                        let across = |a: Id, b: Id| -> Option<usize> {
                            let seat = seats.get(&(a.min(b), a.max(b)))?;
                            seat.faces.iter().copied().find(|f| *f != fi)
                        };
                        let (Some(g_in), Some(g_out)) = (across(prev, v), across(v, next)) else {
                            return Ok(None);
                        };
                        let (entry, exit) = (at[&(g_in, v)], at[&(g_out, v)]);
                        let (arc, _) = arcs[&(edge, v)];
                        let runs = if edges[arc].ends == (entry, exit) {
                            true
                        } else if edges[arc].ends == (exit, entry) {
                            false
                        } else {
                            return Ok(None);
                        };
                        at_corner.push((vec![entry, exit], vec![(arc, runs)]));
                    }
                    _ => match (creases.get(&v), crease_corners.get(&v)) {
                        (Some(crease), Some(&(q, p_b, arc))) if crease.far == fi => {
                            // In along the smaller round's contact to its corner,
                            // round the larger's end in this face to the sharp
                            // edge; or the other way.
                            let arriving = seats.get(&(prev.min(v), prev.max(v))).map(|s| s.edge);
                            let (entry, exit) = if arriving == Some(crease.pair[0]) {
                                (q, p_b)
                            } else {
                                (p_b, q)
                            };
                            at_corner
                                .push((vec![entry, exit], vec![(arc, edges[arc].ends.0 == entry)]));
                        }
                        _ => at_corner.push((vec![at[&(fi, v)]], Vec::new())),
                    },
                }
            }
            let mut gap = None;
            for (k, (pts, arcs_here)) in at_corner.iter().enumerate() {
                let next_first = at_corner[(k + 1) % n].0[0];
                ring.extend(arcs_here.iter().copied());
                let last = *pts.last().unwrap_or(&next_first);
                if last != next_first {
                    if let Some(c) = &common
                        && c.face == fi
                        && c.ends
                            .iter()
                            .all(|e| [last, next_first].contains(&at[&(c.shared, e.far)]))
                    {
                        gap = Some(ring.len());
                        continue;
                    }
                    ring.push(segment(&mut edges, last, next_first));
                }
            }
            if let Some(gap) = gap {
                // The patch supplies the missing path from the last hit
                // back to the first. Keep all other cap edges in order.
                ring.rotate_left(gap);
                open_cap = Some(ring);
                continue;
            }
            walked.push(ring);
        }
        if common.as_ref().is_some_and(|c| c.face == fi) {
            if open_cap.is_none() || !walked.is_empty() {
                return Ok(None);
            }
            continue;
        }
        let ring = walked.remove(0);
        let holes = walked;
        let (surface, out) = match face.plane {
            Some(plane) => {
                let out = plane.normal().vector().dot(face.normal) > 0.0;
                (
                    Some(SurfaceGeometry::from(ogeom_geom::PlaneSurface::new(plane))),
                    out,
                )
            }
            None => (None, true),
        };
        face_at[fi] = Some(faces.len());
        faces.push((
            SheetFace {
                surface,
                ring,
                holes,
            },
            out,
        ));
        origins.push(Ok(fi));
    }
    // Each strip's face in the sheet, by its edge.
    let mut strip_face: FastMap<Id, usize> = FastMap::default();
    // The strips: along the first face's contact backward, the arc at the
    // edge's start, along the second face's contact, the arc at its end.
    for edge in &strip_list {
        if collapsed.contains(edge) {
            continue;
        }
        let (section, _) = &sections[edge];
        let seat = edge_seat[edge];
        let (a, b) = seat.ends;
        let corner = |k: usize, w: Id| {
            strip_corner
                .get(&(*edge, seat.faces[k], w))
                .copied()
                .unwrap_or(at[&(seat.faces[k], w)])
        };
        let path = |w: Id| -> Vec<usize> {
            end_paths
                .get(&(*edge, w))
                .cloned()
                .unwrap_or_else(|| vec![arcs[&(*edge, w)].0])
        };
        let mut ring = Vec::with_capacity(5);
        let lost_contact = |k: usize| {
            common
                .as_ref()
                .is_some_and(|c| c.shared == seat.faces[k] && c.end(*edge).is_some())
        };
        if (0..2).any(|k| !lost_contact(k) && corner(k, a) == corner(k, b)) {
            return Ok(None);
        }
        if !lost_contact(0) {
            ring.push(segment(&mut edges, corner(0, b), corner(0, a)));
        }
        let Some(end_a) = walk_path(&edges, &path(a), corner(0, a), corner(1, a)) else {
            return Ok(None);
        };
        ring.extend(end_a);
        if !lost_contact(1) {
            ring.push(segment(&mut edges, corner(1, a), corner(1, b)));
        }
        let Some(end_b) = walk_path(&edges, &path(b), corner(1, b), corner(0, b)) else {
            return Ok(None);
        };
        ring.extend(end_b);
        // Over the strip's own stations, from the least of its four corners'
        // and its ends' to the greatest, no farther: a surface reaching past
        // its face's trim is one more thing a later operation reads. An end
        // cut by a plane leaning across the crease reaches past its corners'
        // stations between them.
        // A ridge's strip stands level at its cap's ball.
        let level_at = |w: Id| -> [f64; 2] {
            if let Some(c) = &common
                && let Some(end) = c.end(*edge)
            {
                return seat.faces.map(|f| {
                    let p = if f == c.shared {
                        end.hit
                    } else {
                        corners[&(f, w)]
                    };
                    (p - section.crease(0.0)).dot(seat.along)
                });
            }
            if let Some(&(_, s)) = step_points.get(&(w, *edge)) {
                return [s, s];
            }
            if let Some(band) = elbows.get(&w).and_then(|e| e.band(*edge)) {
                return [band.station, band.station];
            }
            ridges
                .get(&w)
                .and_then(|r| r.ball_of(seat))
                .map_or(level[&(*edge, w)], |k| {
                    let s = (ridges[&w].balls[k].0 - section.crease(0.0)).dot(seat.along);
                    [s, s]
                })
        };
        let (corners_lo, corners_hi) = (
            level_at(a)[0].min(level_at(a)[1]),
            level_at(b)[0].max(level_at(b)[1]),
        );
        let (mut lo, mut hi) = (corners_lo, corners_hi);
        for end in path(a).into_iter().chain(path(b)) {
            if let Some((curve, range)) = &edges[end].curve {
                let (l, h) = station_span(
                    curve,
                    *range,
                    |p| (p - section.crease(0.0)).dot(seat.along),
                    tol,
                )?;
                lo = lo.min(l);
                hi = hi.max(h);
            }
        }
        // The span holds every end whole, and the reach beyond an end that
        // reaches farther than that past its corners.
        let (lo, hi) = (
            if lo < corners_lo - reach {
                lo - reach
            } else {
                lo
            },
            if hi > corners_hi + reach {
                hi + reach
            } else {
                hi
            },
        );
        let surface = section.surface((lo, hi), tol)?;
        // A strip's chart faces out of a convex round's material and into a
        // concave one's fill, but a varying band's net, whose chart is read
        // where it stands: out where its normal at the strip's middle looks
        // toward the crease at a convex round, away at a concave one.
        let out = if varying.contains(edge) {
            let middle = 0.5 * (lo + hi);
            let (arc, (t0, t1)) = section.arc_at(middle, tol)?;
            let p = ogeom_geom::Curve3d::point_at(&arc, 0.5 * (t0 + t1), tol)?;
            let foot = ogeom_geom::project::project_on_surface(&surface, p, 16, tol)?;
            let (u, v) = foot.parameters;
            let (du, dv) = ogeom_geom::Surface::d1_at(&surface, u, v, tol)?;
            (du.cross(dv).dot(section.crease(middle) - p) > 0.0) == seat.convex
        } else {
            seat.convex
        };
        strip_face.insert(*edge, faces.len());
        faces.push((
            SheetFace {
                surface: Some(surface),
                ring,
                holes: Vec::new(),
            },
            out,
        ));
        origins.push(Err(*edge));
    }
    if let Some((end, tip, _)) = cap {
        // Against the strip's end arc and the two supports' radial lines.
        let seat = edge_seat[&end.edge];
        let (arc, from_first) = arcs[&(end.edge, end.far)];
        let forward = from_first == (end.far == seat.ends.1);
        let (a, b) = edges[arc].ends;
        let (from, to) = if forward { (a, b) } else { (b, a) };
        let ring = vec![
            (arc, forward),
            segment(&mut edges, to, tip),
            segment(&mut edges, tip, from),
        ];
        faces.push((
            SheetFace {
                surface: None,
                ring,
                holes: Vec::new(),
            },
            true,
        ));
        origins.push(Err(end.edge));
    }
    // The spheres: the three arcs round the vertex, each walked against
    // its strip, chained end to end.
    for &v in &vertices {
        if method[&v] != RoundVertex::Sphere {
            continue;
        }
        let here: Vec<&Seat> = keys
            .iter()
            .filter(|(a, b)| *a == v || *b == v)
            .map(|k| &seats[k])
            .collect();
        let Some(ring) = hole_at(&here, &arcs, &edges, &at, v) else {
            return Ok(None);
        };
        let seat = here[0];
        let radius = sections[&seat.edge].1;
        let round = faces_round(&planar.faces, v).unwrap_or_default();
        let Some((centre, feet)) = one_ball(planar, &round, v, radius, seat.convex, tol) else {
            return Ok(None);
        };
        let surface = crate::round::sphere::corner_sphere(centre, radius, &feet, tol)?;
        faces.push((
            SheetFace {
                surface: Some(surface),
                ring,
                holes: Vec::new(),
            },
            seat.convex,
        ));
        origins.push(Err(v));
    }

    // Each elbow: the piece of the torus the ball sweeps rolling round the
    // lone band's end, bounded by the three bands' ends and its contact
    // circle on the cap, each walked against the face beyond it.
    for &(v, elbow) in &elbow_list {
        let mut sides: Vec<(usize, usize)> = Vec::with_capacity(4);
        for edge in [elbow.bands[0].edge, elbow.through, elbow.bands[1].edge] {
            let (Some(&(arc, _)), Some(&face)) = (arcs.get(&(edge, v)), strip_face.get(&edge))
            else {
                return Ok(None);
            };
            sides.push((arc, face));
        }
        let Some(cap) = face_at[elbow.cap] else {
            return Ok(None);
        };
        sides.push((elbow_arcs[&v], cap));
        let mut walked: Vec<(usize, bool)> = Vec::with_capacity(4);
        for (edge, face) in sides {
            // On the cap the circle may lie on a hole's ring (a boss's foot).
            let sheet = &faces[face].0;
            let Some(&(_, walk)) = sheet
                .ring
                .iter()
                .chain(sheet.holes.iter().flatten())
                .find(|(e, _)| *e == edge)
            else {
                return Ok(None);
            };
            walked.push((edge, !walk));
        }
        let Some(ring) = chained(&edges, &walked) else {
            return Ok(None);
        };
        faces.push((
            SheetFace {
                surface: Some(elbow.surface(tol)?),
                ring,
                holes: Vec::new(),
            },
            elbow.convex,
        ));
        origins.push(Err(v));
    }

    // Each ridge: a sphere at each ball, through its strips' ends and the
    // ridge's arc there, and the cylinder the ball sweeps between them,
    // bounded by its two arcs and its lines on the faces either side.
    for &(&v, ridge) in &ridge_list {
        let radius = ridge
            .balls
            .iter()
            .map(|(c, feet)| c.distance(feet[0]))
            .fold(0.0, f64::max);
        let (axis_from, axis_to) = (ridge.balls[0].0, ridge.balls[1].0);
        let along = (axis_to - axis_from).normalized(tol)?;
        let [a, _, c, _] = ridge.faces;
        // The ridge's arc at each ball, from its foot on `A` to its foot
        // on `C`, the shorter way round.
        let mut ends = [0usize; 2];
        for k in 0..2 {
            let (centre, _) = ridge.balls[k];
            let (from, to) = (ridge_points[&(v, a, k)], ridge_points[&(v, c, k)]);
            let (x, w) = (points[from] - centre, points[to] - centre);
            let normal = x.cross(w);
            let frame = ogeom_math::Frame::new(
                centre,
                ogeom_math::Direction::new(normal, tol)?,
                ogeom_math::Direction::new(x, tol)?,
                tol,
            )?;
            let y = normal.cross(x);
            let angle = w.dot(y).atan2(w.dot(x) * normal.magnitude());
            let circle = ogeom_geom::CircleCurve::new(ogeom_math::Circle::new(frame, radius, tol)?);
            edges.push(SheetEdge {
                ends: (from, to),
                curve: Some((circle.into(), (0.0, angle))),
            });
            ends[k] = edges.len() - 1;
        }
        let ends_of = |(e, walk): (usize, bool)| {
            let (p, q) = edges[e].ends;
            if walk { (p, q) } else { (q, p) }
        };
        for k in 0..2 {
            let here: Vec<&Seat> = seats_at(&keys, seats, v)
                .into_iter()
                .filter(|s| ridge.ball_of(s) == Some(k))
                .collect();
            // The strips' ends walked against them, as a hole's are, then
            // the ridge's arc back to the start.
            let mut ring: Vec<(usize, bool)> = Vec::with_capacity(3);
            for s in &here {
                let (arc, _) = arcs[&(s.edge, v)];
                let face = if v == s.ends.0 {
                    s.faces[0]
                } else {
                    s.faces[1]
                };
                ring.push((arc, edges[arc].ends.0 != ridge_points[&(v, face, k)]));
            }
            let [first, second] = ring[..] else {
                return Ok(None);
            };
            let ring = if ends_of(first).1 == ends_of(second).0 {
                vec![first, second]
            } else if ends_of(second).1 == ends_of(first).0 {
                vec![second, first]
            } else {
                return Ok(None);
            };
            let (start, tip) = (ends_of(ring[0]).0, ends_of(ring[1]).1);
            let arc = ends[k];
            let walk = if edges[arc].ends == (tip, start) {
                true
            } else if edges[arc].ends == (start, tip) {
                false
            } else {
                return Ok(None);
            };
            let mut ring = ring;
            ring.push((arc, walk));
            let (centre, _) = ridge.balls[k];
            let feet: Vec<Point> = ring.iter().map(|m| points[ends_of(*m).0]).collect();
            let surface = crate::round::sphere::corner_sphere(centre, radius, &feet, tol)?;
            faces.push((
                SheetFace {
                    surface: Some(surface),
                    ring,
                    holes: Vec::new(),
                },
                true,
            ));
            origins.push(Err(v));
        }
        // The cylinder: each arc walked against its sphere, the lines on
        // `C` and `A` between.
        let walked: Vec<(usize, bool)> = faces[faces.len() - 2..]
            .iter()
            .map(|(f, _)| {
                f.ring
                    .iter()
                    .find(|(e, _)| ends.contains(e))
                    .map(|(e, w)| (*e, !*w))
            })
            .collect::<Option<Vec<_>>>()
            .unwrap_or_default();
        let [arc0, arc1] = walked[..] else {
            return Ok(None);
        };
        let (e0, e1) = (ends_of(arc0), ends_of(arc1));
        let line0 = segment(&mut edges, e0.1, e1.0);
        let line1 = segment(&mut edges, e1.1, e0.0);
        let frame = ogeom_math::Frame::new(
            axis_from,
            ogeom_math::Direction::new(along, tol)?,
            ogeom_math::Direction::new(points[ridge_points[&(v, a, 0)]] - axis_from, tol)?,
            tol,
        )?;
        let surface: SurfaceGeometry = ogeom_geom::CylinderSurface::new(
            ogeom_math::Cylinder::new(frame, radius, tol)?,
            (0.0, axis_from.distance(axis_to)),
        )?
        .into();
        faces.push((
            SheetFace {
                surface: Some(surface),
                ring: vec![arc0, line0, arc1, line1],
                holes: Vec::new(),
            },
            true,
        ));
        origins.push(Err(v));
    }
    // Built once, each face whose surface faces into the solid built on
    // its ring walked back and turned over.
    let sheet: Vec<SheetFace> = faces
        .iter()
        .map(|(f, out)| {
            if *out {
                f.clone()
            } else {
                SheetFace {
                    surface: f.surface.clone(),
                    ring: f.ring.iter().rev().map(|(e, w)| (*e, !w)).collect(),
                    holes: f
                        .holes
                        .iter()
                        .map(|h| h.iter().rev().map(|(e, w)| (*e, !w)).collect())
                        .collect(),
                }
            }
        })
        .collect();
    let sheet = build_sheet(model, &points, &edges, &sheet, tol)?;
    let mut built: Vec<_> = sheet
        .faces
        .into_iter()
        .zip(&faces)
        .map(|(f, (_, out))| if *out { f } else { f.reversed() })
        .collect();
    // The patches, each through its hole's strip ends as built, tangent
    // to the strips, held to the bands' fit target.
    let fit = crate::marched::band_fit_target(tol);
    for &v in &vertices {
        if method[&v] != RoundVertex::Patch {
            continue;
        }
        // The rounded edges here: an edge left sharp ends no strip.
        let here: Vec<&Seat> = seats_at(&keys, seats, v)
            .into_iter()
            .filter(|s| sections.contains_key(&s.edge))
            .collect();
        // Each side's built face to borrow its edge from and surface across
        // it: a strip's end its strip's, a step's line its face's.
        let mut owner: FastMap<usize, usize> = here
            .iter()
            .map(|s| (arcs[&(s.edge, v)].0, strip_face[&s.edge]))
            .collect();
        // A side along a sharp edge, with the face whose plane it is
        // tangent to.
        let mut along_sharp: FastMap<usize, usize> = FastMap::default();
        // The hole's sides that are no strip's end: a step's line on its
        // face, and a piece along an edge left sharp between its faces'
        // corners.
        let mut lines: Vec<usize> = Vec::with_capacity(2);
        if let Some(side) = sharp_sides.get(&v) {
            // On a stepped face beside its sharp partner the near corner is
            // the vertex, where the edge runs on unset.
            let near = if step_faces.get(&v) == Some(&side.near) {
                let Some(&(q, _)) = step_points.get(&(v, side.sharp)) else {
                    return Ok(None);
                };
                q
            } else {
                at[&(side.near, v)]
            };
            let far = at[&(side.far, v)];
            let line = segments[&(near.min(far), near.max(far))];
            let (Some(near_face), Some(far_face)) = (face_at[side.near], face_at[side.far]) else {
                return Ok(None);
            };
            owner.insert(line, near_face);
            // Along the sharp edge between the corners the patch stands
            // where the far face was (its band took it), tangent to that
            // face's plane, so inside the material; at the near corner,
            // where the near face's strip ends tangent to that face, the
            // patch opens a point side turning from the one plane to the
            // other (the crease ending there).
            along_sharp.insert(line, far_face);
            lines.push(line);
        }
        if let Some(c) = setbacks.get(&v) {
            for trim in &c.trims {
                let (Some(&line), Some(at_face)) =
                    (trim_edges.get(&(v, trim.face)), face_at[trim.face])
                else {
                    return Ok(None);
                };
                owner.insert(line, at_face);
                lines.push(line);
            }
        }
        if let Some(&face) = step_faces.get(&v) {
            let ends: Vec<usize> = seats_at(&keys, seats, v)
                .into_iter()
                .filter(|s| s.faces.contains(&face))
                .filter_map(|s| step_points.get(&(v, s.edge)).map(|p| p.0))
                .collect();
            let [a, b] = ends[..] else {
                return Ok(None);
            };
            let line = segments[&(a.min(b), a.max(b))];
            let Some(at_face) = face_at[face] else {
                return Ok(None);
            };
            owner.insert(line, at_face);
            lines.push(line);
        }
        let ring = if lines.is_empty() {
            let Some(ring) = hole_at(&here, &arcs, &edges, &at, v) else {
                return Ok(None);
            };
            ring
        } else {
            let Some(ring) = hole_through(&here, &arcs, &edges, &strip_corner, &at, v, &lines)
            else {
                return Ok(None);
            };
            ring
        };
        let mut sides = Vec::with_capacity(ring.len());
        let mut supports = Vec::with_capacity(ring.len());
        for (e, walk) in &ring {
            let strip = owner[e];
            supports.push(built[strip].clone());
            let (a, b) = edges[*e].ends;
            let Some(edge) = edge_between(model, &built[strip], points[a], points[b], reach)?
            else {
                return Ok(None);
            };
            let curve = match edges[*e].curve.clone() {
                Some(c) => Some(c),
                None => {
                    let line = ogeom_geom::LineCurve::segment(points[a], points[b], tol)?;
                    let range = ogeom_geom::Curve3d::domain(&line);
                    Some((Curve::Line(line), range))
                }
            };
            let support = match along_sharp.get(e) {
                Some(&far) => faces[far].0.surface.clone(),
                None => faces[strip].0.surface.clone(),
            };
            let (Some((curve, range)), Some(support)) = (curve, support) else {
                return Ok(None);
            };
            sides.push(crate::round::transfinite::HoleSide {
                edge,
                curve,
                range,
                forward: *walk,
                support,
                pieces: Vec::new(),
            });
        }
        let patches = if let Some(corner) = setbacks.get(&v) {
            let round = faces_round(&planar.faces, v).ok_or_else(|| {
                ogeom_core::ogeom_err!(Construction, "a setback vertex has no closed face ring")
            })?;
            let within: Vec<_> = round
                .iter()
                .map(|f| (planar.faces[*f].normal, planar.points[&v]))
                .collect();
            if corner.ends.iter().any(|end| end.radius == 0.0) {
                super::vertex_setbacks::opening(model, &sides, &supports, &within, tol)?
            } else {
                super::vertex_setbacks::filled_opening(model, &sides, planar.points[&v], tol)?
            }
        } else {
            let patch = crate::round::transfinite::corner_patch(model, &sides, tol)?;
            if !(patch.gap <= fit && patch.angle <= fit) {
                ogeom_core::ogeom_bail!(
                    Construction,
                    "a round vertex's patch misses the bands' fit target: {:.1e} off its strips' \
                     ends, {:.1e} rad off their tangent planes",
                    patch.gap,
                    patch.angle
                );
            }
            patch.faces
        };
        for face in patches {
            built.push(face);
            origins.push(Err(v));
        }
    }
    // Each signed corner's patch: the convex strip's end, the sharp edge's
    // line from its face's corner to the vertex and on to the concave
    // strip's face's corner, each piece tangent to the face whose corner it
    // ends at, and the concave strip's end; wound counter-clockwise seen
    // from outside, held to the bands' fit target.
    let mut signed_list: Vec<(&Id, &Signed)> = signed.iter().collect();
    signed_list.sort_unstable_by_key(|(v, _)| **v);
    for &(&v, corner) in &signed_list {
        let middle = index_of(&mut points, planar.points[&v], reach);
        let (c_shared, c_a, c_b) = (
            at[&(corner.shared, v)],
            at[&(corner.faces[0], v)],
            at[&(corner.faces[1], v)],
        );
        // Each side: its sheet edge, whether the walk runs with it, the
        // built face it borrows the edge from and the face whose surface
        // it meets tangentially. Along the sharp edge these differ.
        let side_of = |e: usize, from: usize, face: usize, across: usize| {
            (e, edges[e].ends.0 == from, face, across)
        };
        let (arc_a, arc_b) = (strip_face[&corner.rounds[0]], strip_face[&corner.rounds[1]]);
        let (Some(carrier), Some(face_a), Some(face_b)) = (
            face_at[corner.carrier],
            face_at[corner.faces[0]],
            face_at[corner.faces[1]],
        ) else {
            return Ok(None);
        };
        let split = continuations.get(&v).map(|q| at[&(corner.other, *q)]);
        let tip = split.unwrap_or(middle);
        let clip = common.as_ref().filter(|c| c.vertex == v);
        let start = strip_corner
            .get(&(corner.rounds[0], corner.shared, v))
            .copied()
            .unwrap_or(c_shared);
        let mut ring = vec![
            side_of(arcs[&(corner.rounds[0], v)].0, start, arc_a, arc_a),
            side_of(
                segments[&(c_a.min(tip), c_a.max(tip))],
                c_a,
                if split.is_some() { face_a } else { carrier },
                face_a,
            ),
            side_of(
                segments[&(middle.min(c_b), middle.max(c_b))],
                middle,
                carrier,
                face_b,
            ),
            side_of(arcs[&(corner.rounds[1], v)].0, c_b, arc_b, arc_b),
        ];
        if let Some(q) = split {
            ring.insert(
                2,
                side_of(
                    segments[&(q.min(middle), q.max(middle))],
                    q,
                    carrier,
                    face_a,
                ),
            );
        }
        let cycle = [c_shared, c_a, middle, c_b];
        let mut newell = Vector::ZERO;
        for k in 0..4 {
            newell += points[cycle[k]]
                .to_vector()
                .cross(points[cycle[(k + 1) % 4]].to_vector());
        }
        let out: Vector = [corner.shared, corner.faces[0], corner.faces[1]]
            .iter()
            .map(|f| planar.faces[*f].normal)
            .fold(Vector::ZERO, |a, b| a + b);
        let reverse = newell.dot(out) < 0.0;
        if reverse {
            ring.reverse();
            for side in &mut ring {
                side.1 = !side.1;
            }
        }
        let mut sides = Vec::with_capacity(ring.len());
        for (e, walk, face, across) in ring {
            let (a, b) = edges[e].ends;
            let Some(edge) = edge_between(model, &built[face], points[a], points[b], reach)? else {
                return Ok(None);
            };
            let (curve, range) = match edges[e].curve.clone() {
                Some((curve, range)) => (curve, if clip.is_some() { (0.0, 1.0) } else { range }),
                None => {
                    let line = ogeom_geom::LineCurve::segment(points[a], points[b], tol)?;
                    let range = ogeom_geom::Curve3d::domain(&line);
                    (Curve::Line(line), range)
                }
            };
            let Some(support) = faces[across].0.surface.clone() else {
                return Ok(None);
            };
            sides.push(crate::round::transfinite::HoleSide {
                edge,
                curve,
                range,
                forward: walk,
                support,
                pieces: Vec::new(),
            });
        }
        let patch = if split.is_some() {
            let (index, ends) = if reverse {
                (2, [points[middle], points[c_a]])
            } else {
                (1, [points[c_a], points[middle]])
            };
            sharp::join_line(&mut sides, index, ends, tol)?;
            let mut normals = corner.faces.map(|f| planar.faces[f].normal);
            if reverse {
                normals.reverse();
            }
            crate::round::transfinite::split_signed_patch(model, &sides, normals, out, tol)?
        } else if let Some(c) = clip {
            let face = &planar.faces[c.face];
            let Some(plane) = face.plane else {
                return Ok(None);
            };
            let mut cap = crate::round::transfinite::Cap {
                at: planar.points[&c.ends[0].far],
                normal: face.normal,
                vertex: planar.points[&v],
                wedge: [
                    -planar.faces[corner.other].normal,
                    planar.faces[corner.carrier].normal,
                ],
                out,
                trace: Vec::with_capacity(2),
            };
            let patch = crate::round::transfinite::capped_patch(model, &sides, &mut cap, tol)?;
            let Some(path) = open_cap.take() else {
                return Ok(None);
            };
            let mut rim: Vec<_> = path
                .into_iter()
                .map(|(e, forward)| {
                    if forward {
                        sheet.edges[e].clone()
                    } else {
                        sheet.edges[e].reversed()
                    }
                })
                .collect();
            rim.extend(cap.trace);
            let reverse = plane.normal().vector().dot(face.normal) < 0.0;
            if reverse {
                rim.reverse();
                for e in &mut rim {
                    *e = e.reversed();
                }
            }
            let surface = ogeom_geom::PlaneSurface::new(plane).into();
            let end = crate::support::face_from_edges(model, surface, &rim, tol)?;
            face_at[c.face] = Some(built.len());
            built.push(if reverse { end.reversed() } else { end });
            origins.push(Ok(c.face));
            patch
        } else {
            crate::round::transfinite::corner_patch(model, &sides, tol)?
        };
        for face in signed_faces(patch, corner.sharp_convex, fit)? {
            built.push(face);
            origins.push(Err(v));
        }
    }
    if !setback_at.is_empty() {
        let sewn = ogeom_algo::sew_within(model, &built, fit, tol)?;
        let [shell] = sewn.shells.as_slice() else {
            ogeom_core::ogeom_bail!(Construction, "the setback corner's faces did not close");
        };
        let joined = explore_unique(model, shell, ShapeType::Face)?;
        built = built
            .iter()
            .map(|face| {
                let image = sewn
                    .history
                    .copy_of(face)
                    .unwrap_or_else(|| sewn.history.modified(face).first().unwrap_or(face));
                joined
                    .iter()
                    .find(|candidate| candidate.is_same(image))
                    .cloned()
                    .ok_or_else(|| {
                        ogeom_core::ogeom_err!(
                            Construction,
                            "a setback corner's face is missing from its sheet"
                        )
                    })
            })
            .collect::<OgeomResult<Vec<_>>>()?;
    }
    let shell = ogeom_algo::make_shell(model, &built)?.shape;
    let solid = ogeom_algo::make_solid(model, &[shell])?.shape;
    super::guards::solid_fits(model, &solid, tol)?;
    // P5 on the curved faces: each strip proved within its edge's material,
    // each sphere within its vertex's, to the bands' fit target.
    let fit = crate::marched::band_fit_target(tol);
    for (face, from) in built.iter().zip(&origins) {
        let Err(element) = from else {
            continue;
        };
        // Neither the signed patch nor the convex band may reach the
        // continuation. Allow for the proof's fit inside the cap.
        if let Some(end) = stop
            && *element != end.edge
        {
            let seat = edge_seat[&end.edge];
            let normal = if end.far == seat.ends.1 {
                seat.along
            } else {
                -seat.along
            };
            let before = HalfSpaces::Below {
                normal,
                at: end.at - normal * (fit + reach),
            };
            if ogeom_algo::certify_face_within(model, face, &before, fit, tol)?.is_err() {
                return Ok(None);
            }
        }
        let region = match edge_seat.get(element) {
            Some(seat) => edge_material(planar, seat, &sections),
            None => {
                let round = faces_round(&planar.faces, *element).unwrap_or_default();
                let material = corner_material(
                    planar,
                    &sections,
                    &seats_at(&keys, seats, *element),
                    &round,
                    *element,
                );
                if continuations.contains_key(element) {
                    let [plane, carrier] = signed[element].faces;
                    let at = planar.points[element];
                    HalfSpaces::Every(vec![
                        material,
                        HalfSpaces::Below {
                            at,
                            normal: planar.faces[plane].normal,
                        },
                        HalfSpaces::Below {
                            at,
                            normal: -planar.faces[carrier].normal,
                        },
                    ])
                } else {
                    material
                }
            }
        };
        let filled_setback = setbacks
            .get(element)
            .is_some_and(|corner| corner.ends.iter().all(|end| end.radius != 0.0));
        let proved = if hull_within(model, face, &region, fit) {
            Ok(())
        } else {
            ogeom_algo::certify_face_within(model, face, &region, fit, tol)?
        };
        let net_held = proved.is_err();
        if let Err(out) = proved {
            // A corner's patch over a convex corner not proved within it
            // (interpolated, it can lean past a face it is tangent to along
            // its side): its net held within the corner's planes, the
            // surface within them by the hull of its net, then proved again.
            let held = edge_seat.get(element).is_none()
                && held_within(model, face, &region, fit)?
                && ogeom_algo::certify_face_within(model, face, &region, fit, tol)?.is_ok();
            if !held {
                // Not proved either way (a patch tangent to a face only to
                // its fit, its bound stalling there): handed back.
                if !out.found {
                    return Ok(None);
                }
                ogeom_core::ogeom_bail!(
                    Construction,
                    "a round's face stands {:.1e} past the material it blends, at {:?}",
                    out.past,
                    out.at,
                );
            }
        }
        // A setback corner's patch over bands alone is proved free of folds
        // as it is built, a net held since proved so again, and at a convex
        // corner its normal proved within the cone of its faces'.
        if filled_setback
            && let Some(ogeom_geom::SurfaceGeometry::BSpline(surface)) = model
                .node(face)
                .and_then(|n| n.data().as_face())
                .and_then(|f| model.geometry().surface(f.surface))
        {
            if net_held && !super::vertex_setbacks::regular(surface) {
                ogeom_core::ogeom_bail!(
                    NotDone,
                    "a setback corner's patch is not proved free of folds"
                );
            }
            let convex = seats_at(&keys, seats, *element).iter().all(|s| s.convex);
            let normals: Vec<Vector> = faces_round(&planar.faces, *element)
                .unwrap_or_default()
                .iter()
                .map(|fi| planar.faces[*fi].normal)
                .collect();
            if convex
                && let Some((axis, half)) = super::vertex_setbacks::smallest_cone(&normals)
                && !super::vertex_setbacks::within_cone(surface, axis, half + fit)
            {
                ogeom_core::ogeom_bail!(
                    NotDone,
                    "a setback corner's patch is not proved within its faces' normals"
                );
            }
        }
    }

    let mut history = History::new();
    for edge in &strip_list {
        history.delete(&planar.shapes[edge]);
    }
    for (fi, gone) in consumed.iter().enumerate() {
        if *gone {
            history.delete(&planar.faces[fi].shape);
        }
    }
    for (face, from) in built.iter().zip(&origins) {
        match from {
            Ok(fi) => history.modify(&planar.faces[*fi].shape, face.clone()),
            Err(element) => history.generate(&planar.shapes[element], face.clone()),
        }
    }
    // Each sharp edge to what the setbacks leave on its line. Where the
    // patch runs past its end, only the carrier still owns the edge.
    let at_point = |v: &Shape| {
        model
            .node(v)
            .and_then(|n| n.data().as_vertex().map(|d| d.point))
    };
    for key in &keys {
        let seat = &seats[key];
        if sections.contains_key(&seat.edge) {
            continue;
        }
        if common.as_ref().is_some_and(|c| c.base == seat.edge) {
            history.delete(&planar.shapes[&seat.edge]);
            continue;
        }
        let (p, q) = (planar.points[&seat.ends.0], planar.points[&seat.ends.1]);
        let edge_reach = corner_reach(seat.ends.0).min(corner_reach(seat.ends.1));
        // At the concave end the cap edge grows past its old endpoint.
        // Require overlap on the same line, not just collinearity.
        let extended = common.as_ref().is_some_and(|c| {
            seat.faces.contains(&c.face)
                && c.ends
                    .iter()
                    .any(|e| seat.ends.0 == e.far || seat.ends.1 == e.far)
        });
        let follows = |x: Point, y: Point| {
            let d = q - p;
            let parameter = |a: Point| (a - p).dot(d) / d.dot(d);
            let (a, b) = (parameter(x), parameter(y));
            if extended && (a.max(b) <= 0.0 || a.min(b) >= 1.0) {
                return false;
            }
            let at = |t: f64| p + d * if extended { t } else { t.clamp(0.0, 1.0) };
            at(a).distance(x) <= edge_reach && at(b).distance(y) <= edge_reach
        };
        let carrier = [seat.ends.0, seat.ends.1]
            .into_iter()
            .filter(|v| {
                continuations.contains_key(v) || common.as_ref().is_some_and(|c| c.vertex == *v)
            })
            .find_map(|v| {
                signed
                    .get(&v)
                    .filter(|c| c.sharp == seat.edge)
                    .map(|c| c.carrier)
            });
        let Some(index) = carrier
            .and_then(|f| face_at[f])
            .or_else(|| seat.faces.iter().find_map(|f| face_at[*f]))
        else {
            continue;
        };
        for e in explore_unique(model, &built[index], ShapeType::Edge)? {
            let Some((a, b)) = ogeom_algo::edge_vertices(model, &e)? else {
                continue;
            };
            if let (Some(x), Some(y)) = (at_point(&a), at_point(&b))
                && follows(x, y)
                && x.distance(y) > edge_reach
            {
                history.modify(&planar.shapes[&seat.edge], e.oriented(Orientation::Forward));
                if carrier.is_none() {
                    break;
                }
            }
        }
    }
    if let Some(c) = &common {
        for end in &c.ends {
            history.delete(&planar.shapes[&end.far]);
        }
    }
    for &v in &vertices {
        // A signed patch keeps the sharp vertex on its carrier, even
        // when the triangular face that met it has disappeared.
        let first = if let Some(corner) = signed.get(&v) {
            face_at[corner.carrier]
        } else if method[&v] == RoundVertex::Sharp {
            faces_round(&planar.faces, v).and_then(|round| round.iter().find_map(|f| face_at[*f]))
        } else {
            continue;
        };
        let point = planar.points[&v];
        let Some(first) = first else {
            continue;
        };
        if let Some(kept) = explore_unique(model, &built[first], ShapeType::Vertex)?
            .into_iter()
            .find(|w| at_point(w).is_some_and(|x| x.distance(point) <= corner_reach(v)))
        {
            history.modify(&planar.shapes[&v], kept);
        }
    }
    Ok(Some(Built::new(solid, history)))
}

/// The points read along a strip's end for the stations it reaches.
const END_SAMPLES: u32 = 32;

/// The least and greatest of `station` along `curve` over `(t0, t1)`. The
/// samples bracket each turn of it, and each turn is found where it peaks:
/// an end cut by a face leaning steeply across the crease swings its
/// station by many radii over its arc, and its peak falls between samples,
/// as near an end of the arc as anywhere. A turn is taken to come at most
/// once between neighbouring samples, as it does along a thirty-second of
/// a section's arc.
fn station_span(
    curve: &Curve,
    (t0, t1): (f64, f64),
    station: impl Fn(Point) -> f64,
    tol: Tolerances,
) -> OgeomResult<(f64, f64)> {
    let read = |t: f64| ogeom_geom::Curve3d::point_at(curve, t, tol).map(&station);
    let at: Vec<f64> = (0..=END_SAMPLES)
        .map(|k| t0 + (t1 - t0) * f64::from(k) / f64::from(END_SAMPLES))
        .collect();
    let samples = at
        .iter()
        .map(|&t| read(t))
        .collect::<OgeomResult<Vec<f64>>>()?;
    let (mut lo, mut hi) = samples
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), &s| {
            (l.min(s), h.max(s))
        });
    let last = samples.len() - 1;
    for k in 0..=last {
        let (before, after) = (k.saturating_sub(1), (k + 1).min(last));
        // A peak, then a trough: `sign` turns the trough into a peak. A
        // sample is one where it stands at least as high as its neighbours
        // and higher than one of them.
        for sign in [1.0, -1.0] {
            let h = sign * samples[k];
            let neighbours = [before, after].map(|j| sign * samples[j]);
            let higher = |j: usize, n: f64| j != k && h > n;
            if neighbours.iter().any(|&n| n > h)
                || !(higher(before, neighbours[0]) || higher(after, neighbours[1]))
            {
                continue;
            }
            let mut failed = None;
            let found = ogeom_math::solve::minimize(
                |t| match read(t) {
                    Ok(s) => -sign * s,
                    Err(e) => {
                        failed.get_or_insert(e);
                        f64::INFINITY
                    }
                },
                at[before],
                at[after],
                ogeom_math::solve::Criteria::default(),
            )?;
            if let Some(e) = failed {
                return Err(e);
            }
            let s = -sign * found.residual;
            lo = lo.min(s);
            hi = hi.max(s);
        }
    }
    Ok((lo, hi))
}

fn section_length(planar: &Planar, seat: &Seat) -> f64 {
    planar.points[&seat.ends.0].distance(planar.points[&seat.ends.1])
}

/// Whether a face's setback corners at the two ends of one of its sides,
/// `kept` apart where the side runs `side`, stand past it: apart by more
/// than `reach`, and not on along the side by more than `reach`.
pub(super) fn set_back_past(kept: Vector, side: Vector, reach: f64) -> bool {
    kept.magnitude() > reach && kept.dot(side) <= reach * side.magnitude()
}

/// Whether `p`, a point of face `fi`'s plane, lies within the face's
/// polygon, outside its holes, or within `reach` of its boundary.
pub(super) fn within_face(planar: &Planar, fi: usize, p: Point, reach: f64) -> bool {
    let face = &planar.faces[fi];
    let n = face.normal;
    // Within reach of a loop, or how many times the loop winds round `p`.
    let wound = |walk: &[Id]| -> Option<bool> {
        let ring: Vec<Point> = walk.iter().map(|c| planar.points[c]).collect();
        let x = ring
            .iter()
            .map(|q| *q - ring[0])
            .find(|d| d.magnitude() > reach)
            .map_or(Vector::ZERO, |d| d / d.magnitude());
        let y = n.cross(x);
        let flat = |q: Point| ((q - p).dot(x), (q - p).dot(y));
        let mut winding = 0.0;
        for k in 0..ring.len() {
            let (a, b) = (ring[k], ring[(k + 1) % ring.len()]);
            let side = b - a;
            let t = ((p - a).dot(side) / side.dot(side)).clamp(0.0, 1.0);
            if (a + side * t).distance(p) <= reach {
                return None;
            }
            let ((ax, ay), (bx, by)) = (flat(a), flat(b));
            winding += (ax * by - ay * bx).atan2(ax * bx + ay * by);
        }
        Some(winding.abs() > core::f64::consts::PI)
    };
    match wound(&face.corners) {
        None => true,
        Some(false) => false,
        Some(true) => face
            .holes
            .iter()
            .all(|hole| wound(hole).is_none_or(|inside| !inside)),
    }
}

pub(super) fn signed_faces(
    patch: crate::round::transfinite::CornerPatch,
    sharp_convex: bool,
    fit: f64,
) -> OgeomResult<Vec<Shape>> {
    if !(patch.gap <= fit && patch.angle <= fit) {
        let beside = if sharp_convex {
            "a signed corner's patch"
        } else {
            "a convex and a concave round beside a concave edge left sharp close on a patch \
             that"
        };
        ogeom_core::ogeom_bail!(
            Construction,
            "{beside} misses the bands' fit target: {:.1e} off its sides, {:.1e} rad off \
             their tangent planes",
            patch.gap,
            patch.angle
        );
    }
    Ok(patch.faces)
}

/// Whether the face `face` is proved within `fit` of `region` by its
/// surface's net alone: a B-spline of positive weights lies in its net's
/// hull, and [`HalfSpaces::bound_over`](ogeom_algo::HalfSpaces::bound_over)
/// bounds the region's height over a hull.
fn hull_within(
    model: &Model,
    face: &ogeom_topo::Shape,
    region: &ogeom_algo::HalfSpaces,
    fit: f64,
) -> bool {
    let Some(ogeom_geom::SurfaceGeometry::BSpline(surface)) = model
        .node(face)
        .and_then(|n| n.data().as_face())
        .and_then(|f| model.geometry().surface(f.surface))
    else {
        return false;
    };
    let net = surface.grid().points();
    if !net.iter().all(|c| c.weight > 0.0) {
        return false;
    }
    let hull: Vec<Point> = net.iter().map(|c| c.point()).collect();
    region.bound_over(&hull) <= fit
}

/// The corner patch `face` held within the convex `region` (every one of
/// its half-spaces a plane's) by its net ([`ogeom_fit::net_held_within`]):
/// the net's two outermost rows each way kept, as they carry the patch's
/// sides and its tangency across them, every other point past a plane
/// moved to the region's nearest point. `Ok(true)` where the net is held,
/// the surface written back; `Ok(false)` where the region is not planes
/// alone, the surface not a B-spline, or a kept point stands past a plane
/// by more than `fit`.
fn held_within(
    model: &mut Model,
    face: &ogeom_topo::Shape,
    region: &ogeom_algo::HalfSpaces,
    fit: f64,
) -> OgeomResult<bool> {
    use ogeom_algo::HalfSpaces;
    let HalfSpaces::Every(pieces) = region else {
        return Ok(false);
    };
    let mut planes = Vec::with_capacity(pieces.len());
    for piece in pieces {
        let HalfSpaces::Below { normal, at } = piece else {
            return Ok(false);
        };
        planes.push((*normal, *at));
    }
    let Some(data) = model.node(face).and_then(|n| n.data().as_face()) else {
        return Ok(false);
    };
    let id = data.surface;
    let Some(ogeom_geom::SurfaceGeometry::BSpline(surface)) = model.geometry().surface(id) else {
        return Ok(false);
    };
    let Ok(held) = ogeom_fit::net_held_within(surface, &planes, 2, fit)? else {
        return Ok(false);
    };
    if let Some(slot) = model.geometry_mut().surface_mut(id) {
        *slot = held.into();
    }
    Ok(true)
}

#[cfg(test)]
mod tests;
