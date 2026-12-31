//! Rounds on solids with curved faces through the trimmed assembly: each
//! edge's strip in closed form, handed to [`assemble`](super::trimmed::assemble::assemble) with the corners
//! where the contacts cross ([`curved_corners`]).
//!
//! A straight edge between two planes, or between a plane and a cylinder
//! along one of its rulings (the plane holding the cylinder's direction),
//! rounds on the cylinder its ball sweeps: the ball's centre stands a radius
//! in from both faces, on the line where the plane moved in meets the other
//! plane moved in, or the cylinder moved in or out (by the side its
//! material is on), out of both at a concave edge. A rim between a planar
//! cap and a coaxial cylinder or cone rounds on the torus its ball sweeps.

use ogeom_algo::Built;
use ogeom_core::{FastMap, FastSet, OgeomResult, Tolerances};
use ogeom_geom::{
    CircleCurve, Curve, Curve3d as _, CylinderSurface, LineCurve, SurfaceGeometry, TorusSurface,
};
use ogeom_math::{Circle, Cylinder, Direction, Frame, Point, Torus, Vector};
use ogeom_topo::{Model, Shape};

use super::curved::{Curved, CurvedEdge, read};
use super::setbacks::{corner_for, curved_corners, roll_overs, rolls_over};
use super::trimmed::{RolledRun, Section, Strip, assemble_rolled, faces_of, outward};
use super::{Id, id};

/// The rounds of `rounds` (each an edge and its radius) on `solid` with
/// curved faces, or `None` where an edge, a vertex or the result lies
/// outside the classes built here.
///
/// # Errors
///
/// Where the operation is cancelled.
pub(crate) fn round(
    model: &mut Model,
    solid: &Shape,
    rounds: &[(Shape, f64)],
    tol: Tolerances,
) -> OgeomResult<Option<Built>> {
    let Some(curved) = read(model, solid, tol)? else {
        return Ok(None);
    };
    // A face's own seam (an edge one face walks both ways) names nothing.
    let mut asked: Vec<(Id, &Shape, f64)> = rounds
        .iter()
        .map(|(e, r)| (id(e), e, *r))
        .filter(|(e, _, _)| faces_of(&curved, *e).len() != 1)
        .collect();
    if asked.is_empty() {
        return Ok(None);
    }
    asked.sort_unstable_by_key(|(e, _, _)| *e);
    if asked.windows(2).any(|w| w[0].0 == w[1].0) {
        return Ok(None);
    }
    // A pole is an edge of the solid the read leaves out, with nothing to
    // round; an edge not of the solid at all is the caller's mistake.
    for (e, shape, _) in &asked {
        if !curved.edges.contains_key(e) {
            if ogeom_topo::ancestors_of(model, solid, shape, ogeom_topo::ShapeType::Face)?
                .is_empty()
            {
                ogeom_core::ogeom_bail!(
                    Dangling,
                    "an edge asked is not an edge of the solid rounded"
                );
            }
            return Ok(None);
        }
    }
    // In order of where each edge stands, its key only between two that
    // stand alike: a dissolved solid's keys change from one reading to the
    // next, and the strips' order is the result's face order.
    asked.sort_by_cached_key(|(e, _, _)| {
        let c = &curved.edges[e];
        let at = c
            .curve
            .point_at(0.5 * (c.range.0 + c.range.1), tol)
            .map_or([u64::MAX; 3], |p| {
                [p.x.to_bits(), p.y.to_bits(), p.z.to_bits()]
            });
        (at, *e)
    });
    // P1.
    let mut strips: Vec<Strip> = Vec::with_capacity(asked.len());
    let mut boxes: Vec<(usize, ogeom_algo::HalfSpaces)> = Vec::new();
    // Whether a round reaches a face it does not end at (ADR 0001, §4.5).
    let mut non_local = false;
    for (edge, _, radius) in &asked {
        let Some((strip, clear, under)) = strip_of(model, &curved, *edge, *radius, tol)? else {
            return Ok(None);
        };
        non_local |= !under.is_empty();
        if let Some(clear) = clear {
            boxes.push((strips.len(), clear));
        }
        strips.push(strip);
    }
    let mut contacts: FastMap<(usize, Id), Curve> = FastMap::default();
    for s in &strips {
        for k in 0..2 {
            contacts.insert((s.faces[k], s.edge), s.contacts[k].clone());
        }
    }
    // P2.
    let Some(corners) = curved_corners(&curved, &contacts, tol)? else {
        return Ok(None);
    };
    // A contact leaving its face rolls over onto what bounds it there: the
    // ball rests on the edge it crosses until it comes back (ADR 0001,
    // section 13, question 8), each run read from the crossing pairs.
    let crossings = roll_overs(&curved, &contacts, &corners, tol)?;
    let mut rolled: Vec<RolledRun> = Vec::new();
    if rolls_over(&crossings) {
        let mut k = 0;
        while k < crossings.len() {
            let (enter, Some(leave)) = (&crossings[k], crossings.get(k + 1)) else {
                return Ok(None);
            };
            if (enter.face, enter.edge) != (leave.face, leave.edge) {
                return Ok(None);
            }
            let Some(strip) = strips.iter().position(|s| s.edge == enter.edge) else {
                return Ok(None);
            };
            let s = &strips[strip];
            let Some(side) = s.faces.iter().position(|f| *f == enter.face) else {
                return Ok(None);
            };
            let Section::Arc { spine } = &s.section else {
                return Ok(None);
            };
            let radius = asked
                .iter()
                .find(|(e, _, _)| *e == s.edge)
                .map_or(0.0, |(_, _, r)| *r);
            let run = match super::seats::edge_run(
                model,
                &curved,
                spine,
                radius,
                enter.face,
                s.faces[1 - side],
                enter,
                leave,
                tol,
            )? {
                Ok(run) => run,
                // A ball that would pass a vertex of the edge it rests on, or
                // leave that edge at its end, takes a vertex for a seat, which
                // is refused by name (ADR 0001, section 13, question 8); so
                // is a sweep that folds over itself on the edge.
                Err(
                    why @ (super::seats::NotSeated::PastAVertex
                    | super::seats::NotSeated::OffTheEdge
                    | super::seats::NotSeated::FoldsOver),
                ) => ogeom_core::ogeom_bail!(Construction, "{}", why.name()),
                // A seat change not built here is handed back.
                Err(_) => return Ok(None),
            };
            // Nothing else of the solid in the box the run's piece can take
            // up: its arcs, the edge it rests on and the strip's edge there.
            if !run_clear(model, &curved, s, &run, tol)? {
                return Ok(None);
            }
            rolled.push(RolledRun {
                strip,
                side,
                enter: enter.clone(),
                leave: leave.clone(),
                run,
            });
            k += 2;
        }
    }
    // A rim's round reaching a face it does not blend (a cavity's wall
    // under a thin cap) is not built here: every face but the strip's two
    // and those at its ends proved outside the box the round can take up.
    let fit = crate::marched::band_fit_target(tol);
    for (k, clear) in &boxes {
        // The faces met at the strip's ends close its corners there, and
        // those of the edges its ball rests on hold its run.
        let e = &curved.edges[&strips[*k].edge];
        let local: Vec<usize> = (0..curved.faces.len())
            .filter(|fi| {
                curved.faces[*fi].loops.iter().flatten().any(|(x, _)| {
                    let c = &curved.edges[x];
                    [c.ends.0, c.ends.1]
                        .iter()
                        .any(|v| *v == e.ends.0 || *v == e.ends.1)
                })
            })
            .chain(
                rolled
                    .iter()
                    .filter(|r| r.strip == *k)
                    .flat_map(|r| r.run.over.iter().flat_map(|o| faces_of(&curved, *o))),
            )
            .collect();
        for (fi, face) in curved.faces.iter().enumerate() {
            if strips[*k].faces.contains(&fi) || local.contains(&fi) {
                continue;
            }
            if ogeom_algo::certify_face_within(model, &face.shape, clear, fit, tol)?.is_err() {
                non_local = true;
            }
        }
    }
    // A round reaching a face it does not end at is the one boolean's
    // (`non_local_tools`).
    if non_local {
        return Ok(None);
    }
    // A straight strip's cylinder over its own stations, from the least of
    // its corners' to the greatest: a surface reaching past its face's trim
    // is one more thing a later operation reads. An end whose two corners
    // stand at different stations (a leaning cap), or on a plane leaning
    // straight away from the edge, is widened by a radius, or by as far as
    // the plane rises over one, for its arc between them.
    for strip in &mut strips {
        let SurfaceGeometry::Cylinder(c) = &strip.surface else {
            continue;
        };
        let cyl = c.cylinder();
        let frame = cyl.frame();
        let (o, u) = (frame.origin(), frame.z().vector());
        let e = &curved.edges[&strip.edge];
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for (end, v) in [e.ends.0, e.ends.1].into_iter().enumerate() {
            let (Some(c0), Some(c1)) = (
                corner_for(
                    &corners,
                    &curved,
                    strip.faces[0],
                    v,
                    strip.edge,
                    end == 0,
                    tol,
                )?,
                corner_for(
                    &corners,
                    &curved,
                    strip.faces[1],
                    v,
                    strip.edge,
                    end == 0,
                    tol,
                )?,
            ) else {
                return Ok(None);
            };
            let (s0, s1) = ((c0.point - o).dot(u), (c1.point - o).dot(u));
            let lean = match leaning_end(&curved, strip.faces, v, u, tol) {
                Some((_, _, across)) => {
                    cyl.radius() * ((1.0 - across * across).sqrt() / across).max(1.0)
                }
                None if (s0 - s1).abs() > tol.confusion() => cyl.radius(),
                None => 0.0,
            };
            lo = lo.min(s0.min(s1) - lean);
            hi = hi.max(s0.max(s1) + lean);
        }
        if hi - lo <= tol.confusion() {
            return Ok(None);
        }
        let start = Frame::new(o + u * lo, frame.z(), frame.x(), tol)?;
        strip.surface =
            CylinderSurface::new(Cylinder::new(start, cyl.radius(), tol)?, (0.0, hi - lo))?.into();
        // Each contact the segment between its face's two corners, and the
        // spine over the surface's span: the lines run past the edge only to
        // find the corners, and a curve's domain past its edge is one more
        // thing a later operation reads.
        // Each keeps its own line and parameters (the corners hold theirs on
        // it), its domain cut to them.
        let trimmed = |curve: &Curve, from: Point, to: Point| -> OgeomResult<Option<Curve>> {
            let Curve::Line(line) = curve else {
                return Ok(None);
            };
            let axis = line.axis();
            let t = |p: Point| (p - axis.location).dot(axis.direction.vector());
            let (a, b) = (t(from), t(to));
            Ok(Some(LineCurve::over(axis, a.min(b), a.max(b))?.into()))
        };
        for k in 0..2 {
            let (Some(p), Some(q)) = (
                corner_for(
                    &corners,
                    &curved,
                    strip.faces[k],
                    e.ends.0,
                    strip.edge,
                    true,
                    tol,
                )?,
                corner_for(
                    &corners,
                    &curved,
                    strip.faces[k],
                    e.ends.1,
                    strip.edge,
                    false,
                    tol,
                )?,
            ) else {
                return Ok(None);
            };
            let (p, q) = (p.point, q.point);
            let Some(cut) = trimmed(&strip.contacts[k], p, q)? else {
                return Ok(None);
            };
            strip.contacts[k] = cut;
        }
        let Section::Arc { spine } = &strip.section else {
            return Ok(None);
        };
        let Some(spine) = trimmed(spine, o + u * lo, o + u * hi)? else {
            return Ok(None);
        };
        strip.section = Section::Arc { spine };
    }
    let blended: FastSet<Id> = strips.iter().map(|s| s.edge).collect();
    // P4 and P5; what the assembly or the solid's check refuses is handed
    // back.
    let built = match assemble_rolled(model, &curved, &strips, &blended, &corners, &rolled, tol) {
        Ok(Some(built)) => built,
        Ok(None) => return Ok(None),
        Err(e @ ogeom_core::OgeomError::Cancelled) => return Err(e),
        Err(_) => return Ok(None),
    };
    match super::guards::solid_fits(model, &built.shape, tol) {
        Ok(()) => Ok(Some(built)),
        Err(e @ ogeom_core::OgeomError::Cancelled) => Err(e),
        Err(_) => Ok(None),
    }
}

/// A strip, the outside of the box its round can take up where read, and
/// the edges of other faces standing under its round.
type Seated = (Strip, Option<ogeom_algo::HalfSpaces>, Vec<Id>);

/// The strip of `edge` rounded at `radius`, with, for a rim, the outside of
/// the box its round can take up; `None` where its seat is not one built
/// here.
fn strip_of(
    model: &Model,
    curved: &Curved,
    edge: Id,
    radius: f64,
    tol: Tolerances,
) -> OgeomResult<Option<Seated>> {
    let Some(e) = curved.edges.get(&edge) else {
        return Ok(None);
    };
    let [f0, f1] = faces_of(curved, edge)[..] else {
        return Ok(None);
    };
    if !(radius.is_finite() && radius > tol.confusion()) {
        return Ok(None);
    }
    match &e.curve {
        Curve::Line(_) => straight(model, curved, edge, e, [f0, f1], radius, tol),
        Curve::Circle(circle) => Ok(rim(model, curved, edge, circle, [f0, f1], radius, tol)?
            .map(|(s, c, u)| (s, Some(c), u))),
        _ => Ok(None),
    }
}

/// Which way along `up` the cylinder face `fi` leaves the rim `edge` at the
/// arc's middle: `+1` or `-1` where its face holds the wall a little above
/// the rim there and not below, or below and not above; `None` where it
/// reads both or neither.
fn wall_way(
    model: &Model,
    curved: &Curved,
    edge: Id,
    fi: usize,
    up: Vector,
    radius: f64,
    tol: Tolerances,
) -> OgeomResult<Option<f64>> {
    let e = &curved.edges[&edge];
    let middle = e.curve.point_at(0.5 * (e.range.0 + e.range.1), tol)?;
    let step = (radius * 1e-2).max(tol.confusion() * 100.0);
    let fine = ogeom_mesh::Deflection {
        chord: tol.confusion(),
        ..Default::default()
    };
    let holds = |p: Point| -> OgeomResult<bool> {
        Ok(!matches!(
            ogeom_algo::classify_on_face(model, &curved.faces[fi].shape, p, fine, tol)?,
            ogeom_algo::Containment::Out
        ))
    };
    Ok(
        match (holds(middle + up * step)?, holds(middle - up * step)?) {
            (true, false) => Some(1.0),
            (false, true) => Some(-1.0),
            _ => None,
        },
    )
}

/// A straight edge's strip between two planes, a plane and a cylinder
/// along its ruling, or two cylinders along their rulings, their axes
/// parallel: the ball's centre a radius in from both faces at a
/// convex edge, out from both at a concave one. A concave strip's fill also
/// gives the region every other face must keep to: past the edge's ends or
/// farther from the spine than the edge stands, which holds the whole fill
/// (from the ball's centre the fill's boundary is farthest at the edge:
/// along the plane, and along the cylinder, whose nearest point is the
/// foot); between two planes also behind either plane, or past the chord
/// between the contacts. Those last hold a hole's bore or a notch's sides
/// hanging from either plane's own loops, whose mouth the band may cover:
/// such a face is read alone, and an edge of it on the plane is under the
/// round where the face is not proved past the edge's ends, outside the
/// spine's cylinder or past the contact on that plane.
fn straight(
    model: &Model,
    curved: &Curved,
    edge: Id,
    e: &CurvedEdge,
    faces: [usize; 2],
    radius: f64,
    tol: Tolerances,
) -> OgeomResult<Option<Seated>> {
    // Read on the edge's own line: a vertex a boolean left within its
    // tolerance off the line (an earlier band's end meeting the edge) tilts
    // the edge read through its vertices.
    let (a, b) = match &e.curve {
        Curve::Line(_) => (
            e.curve.point_at(e.range.0, tol)?,
            e.curve.point_at(e.range.1, tol)?,
        ),
        _ => (curved.points[&e.ends.0], curved.points[&e.ends.1]),
    };
    let length = a.distance(b);
    if length <= tol.confusion() {
        return Ok(None);
    }
    let u = (b - a) / length;
    let mid = a + (b - a) * 0.5;
    let (Some(n0), Some(n1)) = (
        outward(curved, faces[0], mid),
        outward(curved, faces[1], mid),
    ) else {
        return Ok(None);
    };
    // Into each face from the edge, square to it: along the face's other
    // edge leaving one of the edge's ends.
    let (Some(into0), Some(into1)) = (
        into_face(curved, faces[0], edge, u, tol)?,
        into_face(curved, faces[1], edge, u, tol)?,
    ) else {
        return Ok(None);
    };
    let into = [into0, into1];
    // Convex where the second face leaves under the first's tangent plane;
    // the ball's centre a radius off each face, in at a convex edge and out
    // at a concave one.
    let convex = n0.dot(into1) < 0.0;
    let side = if convex { -1.0 } else { 1.0 };
    // A cone along its ruling: no closed form (the ball's centre runs on a
    // conic), the strip fitted through its exact sections.
    if faces
        .iter()
        .any(|fi| matches!(curved.faces[*fi].surface, SurfaceGeometry::Cone(_)))
    {
        return Ok(
            fitted_straight(curved, edge, e, faces, [n0, n1], side, radius, tol)?
                .map(|(s, c)| (s, c, Vec::new())),
        );
    }
    // Each face as the ball's centre sees it: a plane's offset, or a
    // cylinder's axis and the radius its centre stands at.
    enum Offset {
        Plane(Vector),
        Cylinder(Point, f64),
    }
    let mut offsets = Vec::with_capacity(2);
    for (k, fi) in faces.iter().enumerate() {
        let n = if k == 0 { n0 } else { n1 };
        match &curved.faces[*fi].surface {
            SurfaceGeometry::Plane(_) => offsets.push(Offset::Plane(n)),
            SurfaceGeometry::Cylinder(c) => {
                let cyl = c.cylinder();
                let axis = cyl.axis();
                let (o, ax) = (axis.location, axis.direction.vector());
                if u.cross(ax).magnitude() > tol.angular() {
                    return Ok(None);
                }
                // The axis where it crosses the edge's section through `mid`.
                let o = o + ax * (mid - o).dot(ax);
                // Material inside the cylinder where its outward normal
                // points off the axis.
                let inside = n.dot(mid - o) > 0.0;
                let rho = if inside == convex {
                    cyl.radius() - radius
                } else {
                    cyl.radius() + radius
                };
                if rho <= tol.confusion() {
                    return Ok(None);
                }
                offsets.push(Offset::Cylinder(o, rho));
            }
            _ => return Ok(None),
        }
    }
    // The ball's centre in the section through `mid`.
    let centre = match (&offsets[0], &offsets[1]) {
        (Offset::Plane(p), Offset::Plane(q)) => {
            let g = p.dot(*q);
            if (1.0 + g).abs() <= tol.angular() {
                return Ok(None);
            }
            let s = side * radius / (1.0 + g);
            mid + (*p + *q) * s
        }
        (Offset::Plane(n), Offset::Cylinder(o, rho))
        | (Offset::Cylinder(o, rho), Offset::Plane(n)) => {
            // Along the plane moved in: `mid - n r + t m`.
            let m = n.cross(u);
            let base = mid + *n * (side * radius);
            let w = base - *o;
            let (qb, qc) = (2.0 * w.dot(m), w.dot(w) - rho * rho);
            let disc = qb * qb - 4.0 * qc;
            if disc < 0.0 {
                return Ok(None);
            }
            let root = disc.sqrt();
            let pick = [(-qb - root) / 2.0, (-qb + root) / 2.0]
                .into_iter()
                .map(|t| base + m * t)
                .min_by(|x, y| x.distance(mid).total_cmp(&y.distance(mid)));
            let Some(c) = pick else {
                return Ok(None);
            };
            c
        }
        (Offset::Cylinder(o0, r0), Offset::Cylinder(o1, r1)) => {
            // Two walls along the edge (a boss's lobes fused side by side):
            // where the two circles their axes and offset radii draw in the
            // section cross, the crossing nearer the edge.
            let d = *o1 - *o0;
            let gap = d.magnitude();
            if gap <= tol.confusion() {
                return Ok(None);
            }
            let e = d / gap;
            let along = (r0 * r0 - r1 * r1 + gap * gap) / (2.0 * gap);
            let h2 = r0 * r0 - along * along;
            if h2 < 0.0 {
                return Ok(None);
            }
            let w = u.cross(e);
            let base = *o0 + e * along;
            let h = h2.sqrt();
            let Some(c) = [base + w * h, base - w * h]
                .into_iter()
                .min_by(|x, y| x.distance(mid).total_cmp(&y.distance(mid)))
            else {
                return Ok(None);
            };
            c
        }
    };
    // Each contact, and its standing on its own face's side of the edge.
    let mut feet = [Point::ORIGIN; 2];
    for (k, fi) in faces.iter().enumerate() {
        let foot = match &offsets[k] {
            Offset::Plane(n) => centre - *n * (side * radius),
            Offset::Cylinder(o, _) => {
                let cyl_r = match &curved.faces[*fi].surface {
                    SurfaceGeometry::Cylinder(c) => c.cylinder().radius(),
                    _ => return Ok(None),
                };
                let off = centre - *o;
                *o + off / off.magnitude() * cyl_r
            }
        };
        if (foot - mid).dot(into[k]) <= 0.0 {
            return Ok(None);
        }
        feet[k] = foot;
    }
    // Lines run on past both ends; the assembly trims them.
    let run = u * (2.0 * radius);
    // Each line's parameter nought at the edge's start, as the edge's own.
    let line = |p: Point| -> OgeomResult<Curve> {
        let at = p + (a - mid);
        let reach = run.magnitude();
        Ok(LineCurve::over(
            ogeom_math::Axis {
                location: at,
                direction: Direction::new(u, tol)?,
            },
            -reach,
            length + reach,
        )?
        .into())
    };
    let contacts = [line(feet[0])?, line(feet[1])?];
    // The surface over the edge and two radii past each end, no farther: a
    // surface reaching far past its face's trim is one more thing a later
    // operation reads. An end the assembly cuts beyond that refuses.
    let reach = 2.0 * radius;
    let start = centre + (a - mid) - u * reach;
    let x = Direction::new(feet[0] - centre, tol)?;
    let frame = Frame::new(start, Direction::new(u, tol)?, x, tol)?;
    let surface: SurfaceGeometry = CylinderSurface::new(
        Cylinder::new(frame, radius, tol)?,
        (0.0, length + 2.0 * reach),
    )?
    .into();
    // Outside the box the round can take up: between its ends, within the
    // spine's cylinder through the edge; at a convex edge also on the
    // edge's side of the spine and inside both faces' tangent planes there
    // (the spandrel lies in that wedge).
    let mut under = Vec::new();
    let clear = {
        let at = centre + (a - mid);
        let mut outside = vec![
            ogeom_algo::HalfSpaces::Below { normal: u, at: a },
            ogeom_algo::HalfSpaces::Below { normal: -u, at: b },
            ogeom_algo::HalfSpaces::Revolved {
                at,
                axis: u,
                radius: (mid - centre).magnitude(),
                slope: 0.0,
                inside: false,
            },
        ];
        if !convex && matches!(offsets[..], [Offset::Plane(_), Offset::Plane(_)]) {
            under = hung_under(model, curved, edge, e, faces, (&outside, into, feet), tol)?;
            // Between two planes the fill is the triangle the edge and its
            // contacts span less the ball's segment: the arc between the
            // contacts bows toward the edge, off the chord. So behind
            // either face's plane, or past the chord (square to the line
            // from the edge to the ball's centre, the planes' bisector) is
            // clear too.
            let w = centre - mid;
            let w = w / w.magnitude();
            outside.push(ogeom_algo::HalfSpaces::Below {
                normal: -w,
                at: feet[0],
            });
            for n in [n0, n1] {
                outside.push(ogeom_algo::HalfSpaces::Below {
                    normal: n / n.magnitude(),
                    at: mid,
                });
            }
        }
        // An end on one plane leaning off square to the edge: the round
        // ends on it, so what stands behind it there is clear too.
        for (v, square) in [(e.ends.0, u), (e.ends.1, -u)] {
            if let Some(plane) = end_plane(model, curved, faces, v, &feet, square, tol)? {
                outside.push(plane);
            }
        }
        if convex {
            let w = mid - centre;
            let w = w / w.magnitude();
            outside.push(ogeom_algo::HalfSpaces::Below {
                normal: w,
                at: centre,
            });
            for n in [n0, n1] {
                outside.push(ogeom_algo::HalfSpaces::Below {
                    normal: -(n / n.magnitude()),
                    at: mid,
                });
            }
        }
        Some(ogeom_algo::HalfSpaces::Any(outside))
    };
    Ok(Some((
        Strip {
            edge,
            faces,
            contacts,
            surface,
            section: Section::Arc {
                spine: line(centre)?,
            },
        },
        clear,
        under,
    )))
}

/// The edges of a concave straight strip's two planar faces, other than
/// the strip's and those meeting its ends, whose other face is not proved
/// within `outside` (past the edge's ends, or outside the spine's cylinder
/// through the edge) or past the contact on that plane (`feet`, with
/// `into` each face from the edge), its boundary included: the mouth of a
/// hole or a notch the band may cover, which the face's rebuilt loops
/// would keep where the band fills.
///
/// # Errors
///
/// As certifying the faces.
fn hung_under(
    model: &Model,
    curved: &Curved,
    edge: Id,
    e: &CurvedEdge,
    faces: [usize; 2],
    (outside, into, feet): (&[ogeom_algo::HalfSpaces], [Vector; 2], [Point; 2]),
    tol: Tolerances,
) -> OgeomResult<Vec<Id>> {
    let fit = crate::marched::band_fit_target(tol);
    let mut under = Vec::new();
    for k in 0..2 {
        let mut region = outside.to_vec();
        region.push(ogeom_algo::HalfSpaces::Below {
            normal: -(into[k] / into[k].magnitude()),
            at: feet[k],
        });
        // Grown by the proof's fit, so the fit lets no face in: a face
        // reaching past the contact or the spine's cylinder by less than
        // the fit is under the round too.
        let region = ogeom_algo::HalfSpaces::Any(region).shrunk(fit);
        for (x, _) in curved.faces[faces[k]].loops.iter().flatten() {
            let c = &curved.edges[x];
            if *x == edge
                || [c.ends.0, c.ends.1]
                    .iter()
                    .any(|v| *v == e.ends.0 || *v == e.ends.1)
            {
                continue;
            }
            for g in faces_of(curved, *x) {
                if faces.contains(&g) {
                    continue;
                }
                if ogeom_algo::certify_face_within(
                    model,
                    &curved.faces[g].shape,
                    &region,
                    fit,
                    tol,
                )?
                .is_err()
                {
                    under.push(*x);
                    break;
                }
            }
        }
    }
    Ok(under)
}

/// The plane of the one face meeting a straight strip's two, `faces`, at
/// its vertex `v`, where it leans off square to the edge: the face, its
/// normal the way `square` runs along the edge, and the cosine between the
/// two. `None` where another count of faces meets there, or the face is
/// curved, square to the edge or runs along it.
fn leaning_end(
    curved: &Curved,
    faces: [usize; 2],
    v: Id,
    square: Vector,
    tol: Tolerances,
) -> Option<(usize, Vector, f64)> {
    let mut at_v = (0..curved.faces.len()).filter(|fi| {
        !faces.contains(fi)
            && curved.faces[*fi].loops.iter().flatten().any(|(x, _)| {
                let c = &curved.edges[x];
                c.ends.0 == v || c.ends.1 == v
            })
    });
    let (Some(fi), None) = (at_v.next(), at_v.next()) else {
        return None;
    };
    let SurfaceGeometry::Plane(plane) = &curved.faces[fi].surface else {
        return None;
    };
    let n = plane.plane().normal().vector();
    let n = if n.dot(square) < 0.0 { -n } else { n };
    let across = n.dot(square);
    (across < 1.0 - tol.angular() && across > LEAVING).then_some((fi, n, across))
}

/// The half-space behind the plane a straight strip ends on at its vertex
/// `v`, as [`HalfSpaces::Below`](ogeom_algo::HalfSpaces::Below): where that
/// plane leans off square to the edge ([`leaning_end`], `square` the edge's
/// direction into the strip from `v`) and the strip's contacts, lines along
/// the edge through `feet`, cross it on its face, so the cap the assembly
/// cuts there stands on it. `None` otherwise: the end is read square.
///
/// # Errors
///
/// As classifying a point on the face.
fn end_plane(
    model: &Model,
    curved: &Curved,
    faces: [usize; 2],
    v: Id,
    feet: &[Point; 2],
    square: Vector,
    tol: Tolerances,
) -> OgeomResult<Option<ogeom_algo::HalfSpaces>> {
    let Some((fi, normal, across)) = leaning_end(curved, faces, v, square, tol) else {
        return Ok(None);
    };
    let at = curved.points[&v];
    let fine = ogeom_mesh::Deflection {
        chord: tol.confusion() * 10.0,
        ..Default::default()
    };
    for foot in feet {
        let crossing = *foot + square * ((at - *foot).dot(normal) / across);
        if matches!(
            ogeom_algo::classify_on_face(model, &curved.faces[fi].shape, crossing, fine, tol)?,
            ogeom_algo::Containment::Out
        ) {
            return Ok(None);
        }
    }
    Ok(Some(ogeom_algo::HalfSpaces::Below { normal, at }))
}

/// How far off a straight edge's line another edge must leave it, as a
/// sine, to tell which side of the edge its face lies.
const LEAVING: f64 = 1e-3;

/// Into `face` from the straight `edge` along `u`, square to it: on the
/// left of the edge as the face walks it, about the face's outward normal
/// at the edge's middle (every loop, a hole's too, walks with the face on
/// its left, under the face's sense); where that reads nothing, the face's
/// other edge leaving one of the edge's ends, its tangent there with its
/// part along `u` taken off. The walk comes first: a neighbour leaving a
/// reflex corner of the face (a plate's top round a rib standing on it)
/// runs along the face's boundary, not into it, and a neighbour's chord
/// would point into a hole beside it. `None` where neither reads.
///
/// # Errors
///
/// As evaluating the curves.
fn into_face(
    curved: &Curved,
    face: usize,
    edge: Id,
    u: Vector,
    tol: Tolerances,
) -> OgeomResult<Option<Vector>> {
    use ogeom_geom::Curve3d as _;
    let f = &curved.faces[face];
    if let Some(&(_, w)) = f.loops.iter().flatten().find(|(e, _)| *e == edge) {
        let c = &curved.edges[&edge];
        let mid = c.curve.point_at(0.5 * (c.range.0 + c.range.1), tol)?;
        if let Some(n) = outward(curved, face, mid) {
            // The walk already carries the face's sense: a reversed face's
            // wires and edges come back reversed beneath it.
            let along = if w { u } else { -u };
            let into = n.cross(along);
            let square = into - u * into.dot(u);
            if square.magnitude() > LEAVING * into.magnitude().max(f64::MIN_POSITIVE) {
                return Ok(Some(square));
            }
        }
    }
    let ends = curved.edges[&edge].ends;
    for (e, _) in f.loops.iter().flatten() {
        if *e == edge {
            continue;
        }
        let c = &curved.edges[e];
        for (v, at, sign) in [(c.ends.0, c.range.0, 1.0), (c.ends.1, c.range.1, -1.0)] {
            if v != ends.0 && v != ends.1 {
                continue;
            }
            let t = c.curve.d1_at(at, tol)? * sign;
            let square = t - u * t.dot(u);
            if square.magnitude() > LEAVING * t.magnitude() {
                return Ok(Some(square));
            }
        }
    }
    Ok(None)
}

/// The points each other edge of a rim's face is read at, to keep the
/// contact ring clear of it.
const RING_SAMPLES: u32 = 32;

/// A rim's strip, between two faces of revolution about the rim's axis
/// (a plane square to it, a coaxial cylinder or cone): the torus its ball
/// sweeps. In the rim's meridian each face is a straight line leaving the
/// rim's point, read from a point of the face off the rim; the ball's centre
/// stands a radius in from both (out of the material at a concave rim), and
/// its feet on them are the strip's contact rings.
fn rim(
    model: &Model,
    curved: &Curved,
    edge: Id,
    circle: &CircleCurve,
    faces: [usize; 2],
    radius: f64,
    tol: Tolerances,
) -> OgeomResult<Option<(Strip, ogeom_algo::HalfSpaces, Vec<Id>)>> {
    let c = circle.circle();
    // Each edge of another face standing under the round, wholly within its
    // contact ring: the round reaches a face it does not end at.
    let mut under: Vec<Id> = Vec::new();
    let frame = c.frame();
    let (centre, up) = (frame.origin(), frame.z().vector());
    let r0 = c.radius();
    let x = frame.x();
    let meridian = |p: Point| {
        let off = p - centre;
        let h = off.dot(up);
        ((off - up * h).magnitude(), h)
    };
    let radial = x.vector();
    // Each face's way out of the rim and its outward normal, in (radial,
    // axial) coordinates.
    let mut ways = [(0.0, 0.0); 2];
    let mut outs = [(0.0, 0.0); 2];
    for (k, fi) in faces.iter().enumerate() {
        let face = &curved.faces[*fi];
        let sign = if face.reversed { -1.0 } else { 1.0 };
        let coaxial = |o: Point, a: Vector| {
            a.cross(up).magnitude() <= tol.angular()
                && ((o - centre) - up * (o - centre).dot(up)).magnitude() <= tol.confusion()
        };
        let natural: Vector = match &face.surface {
            SurfaceGeometry::Plane(p) => {
                let n = p.plane().normal().vector();
                if n.cross(up).magnitude() > tol.angular() {
                    return Ok(None);
                }
                n
            }
            SurfaceGeometry::Cylinder(cy) => {
                let axis = cy.cylinder().axis();
                if !coaxial(axis.location, axis.direction.vector())
                    || (cy.cylinder().radius() - r0).abs() > tol.confusion()
                {
                    return Ok(None);
                }
                radial
            }
            SurfaceGeometry::Cone(co) => {
                let cone = co.cone();
                let f = cone.frame();
                let a = f.z().vector();
                if !coaxial(f.origin(), a) {
                    return Ok(None);
                }
                radial - a * cone.half_angle().tan()
            }
            _ => return Ok(None),
        };
        let n = natural * sign;
        let out = (n.dot(radial), n.dot(up));
        let norm = out.0.hypot(out.1);
        if norm <= tol.angular() {
            return Ok(None);
        }
        outs[k] = (out.0 / norm, out.1 / norm);
        // A wall's way out of the rim, read at a point of it off the rim; a
        // plane's is read from the wall below, the plane being the one face
        // that can reach both sides of the circle.
        if !matches!(face.surface, SurfaceGeometry::Plane(_)) {
            // A vertex of the face off the rim's circle (another arc of the
            // rim stands on it).
            let off = face
                .loops
                .iter()
                .flatten()
                .flat_map(|(e, _)| {
                    let c = &curved.edges[e];
                    [c.ends.0, c.ends.1]
                })
                .map(|v| {
                    let (rho, h) = meridian(curved.points[&v]);
                    (rho - r0, h)
                })
                .find(|w| w.0.hypot(w.1) > tol.confusion());
            let Some(way) = off else {
                return Ok(None);
            };
            let length = way.0.hypot(way.1);
            ways[k] = (way.0 / length, way.1 / length);
            // A wall the rim leaves both ways somewhere along its circle (a
            // drum's wall running down beside an arm's side and up above
            // its top, the two meeting at a cusp) is read beside the arc
            // itself: the side of the rim its face holds there.
            if let SurfaceGeometry::Cylinder(_) = face.surface
                && let Some(read) = wall_way(model, curved, edge, *fi, up, radius, tol)?
            {
                ways[k] = (0.0, read);
            }
        }
    }
    let dot = |a: (f64, f64), b: (f64, f64)| a.0 * b.0 + a.1 * b.1;
    let planes: Vec<usize> = (0..2)
        .filter(|k| matches!(curved.faces[faces[*k]].surface, SurfaceGeometry::Plane(_)))
        .collect();
    match planes.as_slice() {
        [] => {}
        [k] => {
            let (k, w) = (*k, 1 - *k);
            // Convex where the wall leaves on the plane's material side; the
            // plane then leaves on the wall's, and the other way round at a
            // concave rim.
            let convex = dot(ways[w], outs[k]) < 0.0;
            let square = (-outs[k].1, outs[k].0);
            let side = dot(square, outs[w]);
            if side.abs() <= tol.angular() {
                return Ok(None);
            }
            let toward = if convex {
                -side.signum()
            } else {
                side.signum()
            };
            ways[k] = (square.0 * toward, square.1 * toward);
        }
        _ => return Ok(None),
    }
    // Convex where the other face leaves on this one's material side.
    let convex = dot(ways[1], outs[0]) < 0.0;
    let s = if convex { -radius } else { radius };
    let g = dot(outs[0], outs[1]);
    if (1.0 + g).abs() <= tol.angular() {
        return Ok(None);
    }
    let t = s / (1.0 + g);
    let ball = (
        r0 + (outs[0].0 + outs[1].0) * t,
        (outs[0].1 + outs[1].1) * t,
    );
    let mut feet = [(0.0, 0.0); 2];
    for k in 0..2 {
        let foot = (ball.0 - outs[k].0 * s, ball.1 - outs[k].1 * s);
        if dot((foot.0 - r0, foot.1), ways[k]) <= tol.confusion() || foot.0 <= tol.confusion() {
            return Ok(None);
        }
        feet[k] = foot;
    }
    // Nearer the axis than its radius, the ball's centre folds the torus
    // over itself (a spindle), its tube crossing the axis on the side of
    // the centre facing it. The band between the contacts is the shorter
    // arc of the ball's section from one foot to the other; where that arc
    // turns away from the axis (a convex rim's, whose feet lie on the far
    // side of the centre or level with it) the band stays on the tube's
    // outer side, clear of the fold.
    if ball.0 < radius - tol.confusion() {
        let cross = |a: (f64, f64), b: (f64, f64)| a.0 * b.1 - a.1 * b.0;
        let (a, b) = (
            (feet[0].0 - ball.0, feet[0].1 - ball.1),
            (feet[1].0 - ball.0, feet[1].1 - ball.1),
        );
        let turn = cross(a, b);
        let axis = (-1.0, 0.0);
        let holds_axis = cross(a, axis) * turn >= 0.0 && cross(axis, b) * turn >= 0.0;
        if holds_axis {
            return Ok(None);
        }
    }
    // Each face holds its contact ring: nothing else of a plane face stands
    // between the rim and the ring, and nothing else of a wall between the
    // rim and the ring's height; a straight edge leaving the rim's circle is
    // read at its far end. A face narrower than the round (a cap the ring
    // runs off) is handed back.
    let on_rim =
        |p: (f64, f64)| (p.0 - r0).abs() <= tol.confusion() && p.1.abs() <= tol.confusion();
    // An arc of less than a half turn rounds only between the planes
    // through the axis at its ends, as a straight strip rounds between its
    // ends: each plane's normal toward the arc's side. Past them the
    // neighbouring strips round, or the band ends.
    let e = &curved.edges[&edge];
    let mut sides: Vec<Vector> = Vec::new();
    if e.range.1 - e.range.0 < core::f64::consts::PI - tol.angular() {
        let across = |p: Point| {
            let off = p - centre;
            let off = off - up * off.dot(up);
            off / off.magnitude()
        };
        let (d0, d1) = (
            across(curved.points[&e.ends.0]),
            across(curved.points[&e.ends.1]),
        );
        for (d, other) in [(d0, d1), (d1, d0)] {
            let n = up.cross(d);
            sides.push(if n.dot(other) < 0.0 { -n } else { n });
        }
    }
    let in_arc = |p: Point| sides.iter().all(|n| (p - centre).dot(*n) > tol.confusion());
    for (k, fi) in faces.iter().enumerate() {
        let plane = matches!(curved.faces[*fi].surface, SurfaceGeometry::Plane(_));
        let foot = feet[k];
        let between = |p: (f64, f64)| {
            let (a, b, x) = if plane {
                (r0, foot.0, p.0)
            } else {
                (0.0, foot.1, p.1)
            };
            x > a.min(b) + tol.confusion() && x < a.max(b) - tol.confusion()
        };
        for (e, _) in curved.faces[*fi].loops.iter().flatten() {
            if *e == edge {
                continue;
            }
            let c = &curved.edges[e];
            let ends = (
                meridian(curved.points[&c.ends.0]),
                meridian(curved.points[&c.ends.1]),
            );
            let points: Vec<Point> =
                if matches!(c.curve, Curve::Line(_)) && (on_rim(ends.0) || on_rim(ends.1)) {
                    vec![curved.points[if on_rim(ends.0) { &c.ends.1 } else { &c.ends.0 }]]
                } else {
                    let (t0, t1) = c.range;
                    (0..=RING_SAMPLES)
                        .map(|j| {
                            let t = t0 + (t1 - t0) * f64::from(j) / f64::from(RING_SAMPLES);
                            ogeom_geom::Curve3d::point_at(&c.curve, t, tol)
                        })
                        .collect::<OgeomResult<_>>()?
                };
            let samples: Vec<(f64, f64)> = points.iter().copied().map(meridian).collect();
            // One crossing the ring too is where the contact leaves its
            // face, the roll-over P2 labels; one standing wholly inside it
            // is under the round, which is not built here.
            let beyond = |p: &(f64, f64)| {
                let (a, b, x) = if plane {
                    (r0, foot.0, p.0)
                } else {
                    (0.0, foot.1, p.1)
                };
                (x - b) * (b - a) > tol.confusion() * (b - a).abs()
            };
            let inside = points
                .iter()
                .zip(&samples)
                .any(|(p, m)| in_arc(*p) && between(*m));
            if inside && !samples.iter().any(beyond) {
                under.push(*e);
            }
        }
    }
    let at = |h: f64| Frame::new(centre + up * h, frame.z(), x, tol);
    let ring = |(rho, h): (f64, f64)| -> OgeomResult<Curve> {
        Ok(CircleCurve::new(Circle::new(at(h)?, rho, tol)?).into())
    };
    let contacts = [ring(feet[0])?, ring(feet[1])?];
    let surface: SurfaceGeometry =
        TorusSurface::new(Torus::new(at(ball.1)?, ball.0, radius, tol)?).into();
    // The box the round can take up: between the rim and both feet along
    // the axis and off it.
    let span = |v: [f64; 3]| {
        (
            v.iter().copied().fold(f64::INFINITY, f64::min),
            v.iter().copied().fold(f64::NEG_INFINITY, f64::max),
        )
    };
    let (h_lo, h_hi) = span([0.0, feet[0].1, feet[1].1]);
    let (r_lo, r_hi) = span([r0, feet[0].0, feet[1].0]);
    let off_axis = |radius: f64, inside: bool| ogeom_algo::HalfSpaces::Revolved {
        at: centre,
        axis: up,
        radius,
        slope: 0.0,
        inside,
    };
    let mut outside = vec![
        ogeom_algo::HalfSpaces::Below {
            normal: -up,
            at: centre + up * h_hi,
        },
        ogeom_algo::HalfSpaces::Below {
            normal: up,
            at: centre + up * h_lo,
        },
        off_axis(r_lo, true),
        off_axis(r_hi, false),
    ];
    for n in &sides {
        outside.push(ogeom_algo::HalfSpaces::Below {
            normal: *n,
            at: centre,
        });
    }
    let clear = ogeom_algo::HalfSpaces::Any(outside);
    Ok(Some((
        Strip {
            edge,
            faces,
            contacts,
            surface,
            section: Section::Arc { spine: ring(ball)? },
        },
        clear,
        under,
    )))
}

/// Whether every face of `curved` but the strip's two and those of the edges
/// the run rests on stands outside the box the run's piece can take up:
/// round its balls' arcs, the edges it rests on between the crossings and
/// the strip's own edge over the run's stations.
///
/// # Errors
///
/// As certifying the faces.
fn run_clear(
    model: &Model,
    curved: &Curved,
    strip: &Strip,
    run: &super::seats::EdgeRun,
    tol: Tolerances,
) -> OgeomResult<bool> {
    use ogeom_geom::Curve3d as _;
    let mut lo = Point::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
    let mut hi = Point::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
    let mut hold = |p: Point| {
        lo = Point::new(lo.x.min(p.x), lo.y.min(p.y), lo.z.min(p.z));
        hi = Point::new(hi.x.max(p.x), hi.y.max(p.y), hi.z.max(p.z));
    };
    let SurfaceGeometry::BSpline(surface) = &run.surface else {
        return Ok(false);
    };
    // A B-spline surface lies in its control net's hull.
    for w in surface.grid().points() {
        hold(w.point());
    }
    let edge = &curved.edges[&strip.edge];
    for (c, f) in run.centres.iter().zip(&run.feet) {
        let t = super::trimmed::param_on(&edge.curve, edge.range, *c, tol)?;
        hold(edge.curve.point_at(t, tol)?);
        hold(*f);
    }
    for p in &run.on_edge {
        hold(*p);
    }
    let pad = 2.0 * crate::marched::band_fit_target(tol);
    let below = |normal: Vector, at: Point| ogeom_algo::HalfSpaces::Below { normal, at };
    let clear = ogeom_algo::HalfSpaces::Any(vec![
        below(-Vector::X, Point::new(lo.x - pad, 0.0, 0.0)),
        below(Vector::X, Point::new(hi.x + pad, 0.0, 0.0)),
        below(-Vector::Y, Point::new(0.0, lo.y - pad, 0.0)),
        below(Vector::Y, Point::new(0.0, hi.y + pad, 0.0)),
        below(-Vector::Z, Point::new(0.0, 0.0, lo.z - pad)),
        below(Vector::Z, Point::new(0.0, 0.0, hi.z + pad)),
    ]);
    let mut own: Vec<usize> = strip.faces.to_vec();
    for e in &run.over {
        own.extend(faces_of(curved, *e));
    }
    let fit = crate::marched::band_fit_target(tol);
    for (fi, face) in curved.faces.iter().enumerate() {
        if own.contains(&fi) {
            continue;
        }
        if ogeom_algo::certify_face_within(model, &face.shape, &clear, fit, tol)?.is_err() {
            return Ok(false);
        }
    }
    Ok(true)
}

/// How close the fit holds a fitted straight strip to its exact sections:
/// twice the confusion distance.
fn straight_fit(tol: Tolerances) -> f64 {
    tol.confusion() * 2.0
}

/// A straight edge's strip where no closed form gives it (a cone along its
/// ruling beside a plane: the ball's centre runs on the conic their offsets
/// cut): the ball's centre at stations along the edge, each in the plane
/// square to it, found by Newton a radius off both faces (in from both at a
/// convex edge, `side` negative, out at a concave one) from the centre the
/// faces' tangent planes at the edge give; its feet on each face; the balls'
/// arcs between the feet fitted along the stations, the spine through the
/// centres and each contact through its feet, each within [`straight_fit`]
/// of them, the stations doubled until it holds. The stations run on two
/// radii past each end, for the assembly to find the corners. `None` where
/// a centre does not converge or the fit misses at the finest stations.
///
/// # Errors
///
/// As evaluating, projecting and fitting.
#[allow(clippy::too_many_arguments, reason = "the strip's whole reading")]
fn fitted_straight(
    curved: &Curved,
    edge: Id,
    e: &CurvedEdge,
    faces: [usize; 2],
    normals: [Vector; 2],
    side: f64,
    radius: f64,
    tol: Tolerances,
) -> OgeomResult<Option<(Strip, Option<ogeom_algo::HalfSpaces>)>> {
    const FIRST: usize = 33;
    const MOST: usize = 513;
    const ACROSS: usize = 17;
    let (a, b) = (curved.points[&e.ends.0], curved.points[&e.ends.1]);
    let length = a.distance(b);
    let u = (b - a) / length;
    let surfaces = [
        &curved.faces[faces[0]].surface,
        &curved.faces[faces[1]].surface,
    ];
    let reach = 2.0 * radius;
    let (w0, w1) = {
        let w0 = ogeom_math::Direction::new(u, tol)?
            .any_perpendicular()
            .vector();
        (w0, u.cross(w0))
    };
    // The centre in the plane through `o` square to the edge, from `start`.
    let solve = |o: Point, start: Point| -> OgeomResult<Option<Point>> {
        let at = |x: f64, y: f64| o + w0 * x + w1 * y;
        let residual = |p: Point| -> OgeomResult<[f64; 2]> {
            let (Some(f0), Some(f1)) = (foot_on(surfaces[0], p), foot_on(surfaces[1], p)) else {
                ogeom_core::ogeom_bail!(Construction, "a strip's face with no foot read");
            };
            Ok([p.distance(f0) - radius, p.distance(f1) - radius])
        };
        let (mut x, mut y) = ((start - o).dot(w0), (start - o).dot(w1));
        let h = radius * 1e-7;
        for _ in 0..50 {
            let r = residual(at(x, y))?;
            if r[0].abs().max(r[1].abs()) <= tol.confusion() * 1e-3 {
                return Ok(Some(at(x, y)));
            }
            let (rx, ry) = (residual(at(x + h, y))?, residual(at(x, y + h))?);
            let j = [
                [(rx[0] - r[0]) / h, (ry[0] - r[0]) / h],
                [(rx[1] - r[1]) / h, (ry[1] - r[1]) / h],
            ];
            let det = j[0][0] * j[1][1] - j[0][1] * j[1][0];
            if det.abs() <= f64::EPSILON {
                return Ok(None);
            }
            let dx = (r[0] * j[1][1] - r[1] * j[0][1]) / det;
            let dy = (j[0][0] * r[1] - j[1][0] * r[0]) / det;
            x -= dx;
            y -= dy;
            if dx.abs().max(dy.abs()) <= radius * 1e-14 {
                return Ok(Some(at(x, y)));
            }
        }
        Ok(None)
    };
    // The faces' tangent planes along the edge give the first guess.
    let g = normals[0].dot(normals[1]);
    if (1.0 + g).abs() <= tol.angular() {
        return Ok(None);
    }
    let lean = (normals[0] + normals[1]) * (side * radius / (1.0 + g));
    let mut n = FIRST;
    loop {
        let mut centres = Vec::with_capacity(n);
        let mut feet = [Vec::with_capacity(n), Vec::with_capacity(n)];
        let mut guess: Option<Point> = None;
        for i in 0..n {
            #[expect(clippy::cast_precision_loss, reason = "a few stations")]
            let s = -reach + (length + 2.0 * reach) * (i as f64) / ((n - 1) as f64);
            let o = a + u * s;
            let start = guess.unwrap_or(o + lean);
            let Some(c) = solve(o, start)? else {
                return Ok(None);
            };
            for k in 0..2 {
                let Some(foot) = foot_on(surfaces[k], c) else {
                    return Ok(None);
                };
                feet[k].push(foot);
            }
            centres.push(c);
            guess = Some(c);
        }
        let rows: Vec<Vec<Point>> = (0..n)
            .map(|i| -> OgeomResult<Vec<Point>> {
                let (c, p, q) = (centres[i], feet[0][i], feet[1][i]);
                let (p1, q1) = ((p - c) / radius, (q - c) / radius);
                let axis = p1.cross(q1).normalized(tol)?;
                let sweep = p1.dot(q1).clamp(-1.0, 1.0).acos();
                Ok((0..ACROSS)
                    .map(|k| {
                        #[expect(clippy::cast_precision_loss, reason = "a few points")]
                        let t = sweep * (k as f64) / ((ACROSS - 1) as f64);
                        c + (p1 * t.cos() + axis.cross(p1) * t.sin()) * radius
                    })
                    .collect())
            })
            .collect::<OgeomResult<_>>()?;
        let surface = ogeom_geom::fit::fit_surface_grid_chordal(&rows, 3, straight_fit(tol), tol)?;
        let spine = ogeom_geom::fit::fit_points(&centres, 3, straight_fit(tol), tol)?;
        let c0 = ogeom_geom::fit::fit_points(&feet[0], 3, straight_fit(tol), tol)?;
        let c1 = ogeom_geom::fit::fit_points(&feet[1], 3, straight_fit(tol), tol)?;
        if surface.met && spine.met && c0.met && c1.met {
            // Outside the box a convex round takes up: between the edge's
            // ends, inside both faces' tangent planes along it (a cone's is
            // one plane along its ruling), and no deeper than its feet.
            let clear = (side < 0.0).then(|| {
                let (u, mid) = ((b - a) / length, a + (b - a) * 0.5);
                let w = -(normals[0] + normals[1]);
                let w = w / w.magnitude();
                let deep = feet
                    .iter()
                    .flatten()
                    .map(|p| (*p - mid).dot(w))
                    .fold(0.0, f64::max);
                let mut outside = vec![
                    ogeom_algo::HalfSpaces::Below { normal: u, at: a },
                    ogeom_algo::HalfSpaces::Below { normal: -u, at: b },
                    ogeom_algo::HalfSpaces::Below {
                        normal: -w,
                        at: mid + w * deep,
                    },
                ];
                for n in normals {
                    outside.push(ogeom_algo::HalfSpaces::Below {
                        normal: -(n / n.magnitude()),
                        at: mid,
                    });
                }
                ogeom_algo::HalfSpaces::Any(outside)
            });
            return Ok(Some((
                Strip {
                    edge,
                    faces,
                    contacts: [Curve::BSpline(c0.curve), Curve::BSpline(c1.curve)],
                    surface: SurfaceGeometry::BSpline(surface.curve),
                    section: Section::Arc {
                        spine: Curve::BSpline(spine.curve),
                    },
                },
                clear,
            )));
        }
        if n >= MOST {
            return Ok(None);
        }
        n = 2 * n - 1;
    }
}

/// The foot of `p` on the whole of `surface` (not its window): a plane's,
/// a cylinder's or a cone's (the nearest point on its line in `p`'s
/// meridian); `None` on any other surface or on the axis.
fn foot_on(surface: &SurfaceGeometry, p: Point) -> Option<Point> {
    match surface {
        SurfaceGeometry::Plane(plane) => {
            let plane = plane.plane();
            let n = plane.normal().vector();
            Some(p - n * n.dot(p - plane.frame().origin()))
        }
        SurfaceGeometry::Cylinder(c) => {
            let cyl = c.cylinder();
            let frame = cyl.frame();
            let (o, z) = (frame.origin(), frame.z().vector());
            let w = p - o;
            let radial = w - z * w.dot(z);
            let rho = radial.magnitude();
            (rho > 0.0).then(|| o + z * w.dot(z) + radial / rho * cyl.radius())
        }
        SurfaceGeometry::Cone(c) => {
            let cone = c.cone();
            let frame = cone.frame();
            let (o, z) = (frame.origin(), frame.z().vector());
            let w = p - o;
            let h = w.dot(z);
            let radial = w - z * h;
            let rho = radial.magnitude();
            if rho <= 0.0 {
                return None;
            }
            // In the meridian the cone is the line `rho = r0 + h tan a`.
            let (r0, t) = (cone.reference_radius(), cone.half_angle().tan());
            let s = ((rho - r0) * t + h) / t.mul_add(t, 1.0);
            Some(o + z * s + radial / rho * t.mul_add(s, r0))
        }
        _ => None,
    }
}

/// Whether each of `strip`'s contacts lies on its own face, by stations
/// along it held by the face's trim: a contact running where its face does
/// not reach leaves the ball no seat there.
fn contacts_on_faces(
    model: &Model,
    curved: &Curved,
    strip: &Strip,
    tol: Tolerances,
) -> OgeomResult<bool> {
    let fine = ogeom_mesh::Deflection {
        chord: tol.confusion() * 10.0,
        ..Default::default()
    };
    for (k, fi) in strip.faces.iter().enumerate() {
        let face = &curved.faces[*fi];
        let trim = ogeom_algo::classify::FaceTrim::of(model, &face.shape, fine, tol)?;
        let contact = &strip.contacts[k];
        let (mut lo, mut hi) = contact.domain();
        // A straight contact runs on past the edge's ends: only its piece
        // between them is the strip's. It is read inside its own domain,
        // which a short edge's contact keeps short; a piece reaching past
        // that domain leaves the ball no seat.
        if let Curve::Line(_) = contact {
            let e = &curved.edges[&strip.edge];
            let o = contact.point_at(lo, tol)?;
            let d = contact.point_at(hi, tol)? - o;
            let at = |v: Id| lo + (hi - lo) * (curved.points[&v] - o).dot(d) / d.dot(d);
            let (ta, tb) = (at(e.ends.0), at(e.ends.1));
            let slack = tol.confusion();
            if ta.min(tb) < lo - slack || ta.max(tb) > hi + slack {
                return Ok(false);
            }
            (lo, hi) = (ta.min(tb).max(lo), ta.max(tb).min(hi));
        }
        for i in 0..64 {
            let p = contact.point_at(lo + (hi - lo) * (f64::from(i) + 0.5) / 64.0, tol)?;
            let foot = ogeom_algo::project_on_surface(&face.surface, p, 16, tol)?;
            if !trim
                .holds_in_space(model, foot.parameters, tol.confusion() * 10.0, tol)?
                .0
                .is_inside_or_on()
            {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// The closed tools of `rounds` on `solid` where a rim's round reaches a
/// face it does not end at (ADR 0001, §4.5, M5c): a face standing under
/// the round within its contact ring, or one not proved outside the box it
/// can take up. Each strip closed into its tool ([`close_tool`]), named for
/// its edge, for the caller to apply by booleans on the solid as given.
/// `None` where the request is local, any edge's seat is not one built
/// here, a contact rolls over or leaves its face, or a tool will not close.
///
/// [`close_tool`]: super::trimmed::close_tool
///
/// # Errors
///
/// As reading the solid, certifying its faces and building the tools.
pub(crate) fn non_local_tools(
    model: &mut Model,
    solid: &Shape,
    rounds: &[(Shape, f64)],
    tol: Tolerances,
) -> OgeomResult<Option<Vec<super::fallback::Tool>>> {
    let Some(curved) = read(model, solid, tol)? else {
        return Ok(None);
    };
    let mut asked: Vec<(Id, f64)> = rounds
        .iter()
        .map(|(e, r)| (id(e), *r))
        .filter(|(e, _)| faces_of(&curved, *e).len() != 1)
        .collect();
    asked.sort_unstable_by_key(|a| a.0);
    if asked.is_empty() || asked.windows(2).any(|w| w[0].0 == w[1].0) {
        return Ok(None);
    }
    let mut strips = Vec::with_capacity(asked.len());
    let mut non_local = false;
    let mut boxes = Vec::new();
    for (edge, radius) in &asked {
        let Some((strip, clear, under)) = strip_of(model, &curved, *edge, *radius, tol)? else {
            return Ok(None);
        };
        non_local |= !under.is_empty();
        boxes.push(clear);
        strips.push(strip);
    }
    let mut contacts: FastMap<(usize, Id), Curve> = FastMap::default();
    for s in &strips {
        for k in 0..2 {
            contacts.insert((s.faces[k], s.edge), s.contacts[k].clone());
        }
    }
    let Some(corners) = curved_corners(&curved, &contacts, tol)? else {
        return Ok(None);
    };
    if rolls_over(&roll_overs(&curved, &contacts, &corners, tol)?) {
        return Ok(None);
    }
    let fit = crate::marched::band_fit_target(tol);
    for (strip, clear) in strips.iter().zip(&boxes) {
        let Some(clear) = clear else {
            continue;
        };
        let e = &curved.edges[&strip.edge];
        for (fi, face) in curved.faces.iter().enumerate() {
            let at_end = face.loops.iter().flatten().any(|(x, _)| {
                let c = &curved.edges[x];
                [c.ends.0, c.ends.1]
                    .iter()
                    .any(|v| *v == e.ends.0 || *v == e.ends.1)
            });
            if strip.faces.contains(&fi) || at_end {
                continue;
            }
            if ogeom_algo::certify_face_within(model, &face.shape, clear, fit, tol)?.is_err() {
                non_local = true;
            }
        }
    }
    if !non_local {
        return Ok(None);
    }
    let mut tools = Vec::with_capacity(strips.len());
    for s in &strips {
        if !contacts_on_faces(model, &curved, s, tol)? {
            return Ok(None);
        }
        // An end where another strip runs on tangent is a joint (a rim's
        // arcs), capped square to the edge there; one where another meets
        // it at an angle needs the corner's blend, which no tool here
        // closes; any other end is the strip's own.
        let e = &curved.edges[&s.edge];
        let tangent = |c: &CurvedEdge, v: Id| -> OgeomResult<Vector> {
            let (lo, hi) = c.range;
            let h = (hi - lo) * 1e-6;
            let (t, inward) = if c.ends.0 == v { (lo, h) } else { (hi, -h) };
            let d = c.curve.point_at(t + inward, tol)? - c.curve.point_at(t, tol)?;
            Ok(d / d.magnitude())
        };
        let mut ends = [super::trimmed::EndCap::Own; 2];
        for (k, v) in [e.ends.0, e.ends.1].into_iter().enumerate() {
            let along = tangent(e, v)?;
            let mut meets = false;
            for o in &strips {
                let c = &curved.edges[&o.edge];
                if o.edge == s.edge || (c.ends.0 != v && c.ends.1 != v) {
                    continue;
                }
                if tangent(c, v)?.cross(along).magnitude() > LEAVING {
                    return Ok(None);
                }
                meets = true;
            }
            if meets {
                ends[k] = super::trimmed::EndCap::Plane {
                    at: curved.points[&v],
                    normal: along,
                };
            }
        }
        let Some(tool) = super::trimmed::close_tool(model, &curved, s, ends, tol)? else {
            return Ok(None);
        };
        tools.push(tool);
    }
    Ok(Some(tools))
}

/// The faces `rounds` on `solid` reach without ending at them, and the
/// faces they end at, where any is reached (ADR 0001, §4.5): those with an
/// edge standing under a rim's round within its contact ring, and those not
/// proved outside the box a round can take up; its two faces and those at
/// its ends are the faces it ends at. `None` where every round is local,
/// any edge's seat is not one read here, or a contact rolls over.
///
/// # Errors
///
/// As reading the solid and certifying its faces.
pub(crate) fn far_faces(
    model: &mut Model,
    solid: &Shape,
    rounds: &[(Shape, f64)],
    tol: Tolerances,
) -> OgeomResult<Option<(Vec<Shape>, Vec<Shape>)>> {
    let Some(curved) = read(model, solid, tol)? else {
        return Ok(None);
    };
    let mut far: Vec<usize> = Vec::new();
    let mut near: Vec<usize> = Vec::new();
    let mut strips = Vec::with_capacity(rounds.len());
    let mut boxes = Vec::with_capacity(rounds.len());
    for (edge, radius) in rounds {
        let e = id(edge);
        if faces_of(&curved, e).len() == 1 {
            continue;
        }
        let Some((strip, clear, under)) = strip_of(model, &curved, e, *radius, tol)? else {
            return Ok(None);
        };
        for u in under {
            far.extend(
                faces_of(&curved, u)
                    .into_iter()
                    .filter(|f| !strip.faces.contains(f)),
            );
        }
        near.extend(strip.faces);
        let c = &curved.edges[&e];
        for (fi, face) in curved.faces.iter().enumerate() {
            if face.loops.iter().flatten().any(|(x, _)| {
                let d = &curved.edges[x];
                [d.ends.0, d.ends.1]
                    .iter()
                    .any(|v| *v == c.ends.0 || *v == c.ends.1)
            }) {
                near.push(fi);
            }
        }
        boxes.push(clear);
        strips.push(strip);
    }
    let mut contacts: FastMap<(usize, Id), Curve> = FastMap::default();
    for s in &strips {
        for k in 0..2 {
            contacts.insert((s.faces[k], s.edge), s.contacts[k].clone());
        }
    }
    let Some(corners) = curved_corners(&curved, &contacts, tol)? else {
        return Ok(None);
    };
    // A contact crossing a hole in its face (an edge on a loop of the face
    // other than the one holding the rounded edge): the hole's faces are a
    // far feature, taken off the copy the rounds are built on and put back
    // after, so the round runs on across the hole and the hole cuts it, as
    // a hole drilled after the round would. Any other roll-over is handed
    // back.
    for roll in roll_overs(&curved, &contacts, &corners, tol)? {
        let face = &curved.faces[roll.face];
        let Some(ring) = face
            .loops
            .iter()
            .find(|l| l.iter().any(|(x, _)| *x == roll.over))
        else {
            return Ok(None);
        };
        if ring.iter().any(|(x, _)| *x == roll.edge) {
            return Ok(None);
        }
        for (x, _) in ring {
            let beyond: Vec<usize> = faces_of(&curved, *x)
                .into_iter()
                .filter(|f| *f != roll.face)
                .collect();
            if beyond.iter().any(|f| near.contains(f)) {
                return Ok(None);
            }
            far.extend(beyond);
        }
    }
    let fit = crate::marched::band_fit_target(tol);
    for clear in boxes.iter().flatten() {
        for (fi, face) in curved.faces.iter().enumerate() {
            if near.contains(&fi) || far.contains(&fi) {
                continue;
            }
            if ogeom_algo::certify_face_within(model, &face.shape, clear, fit, tol)?.is_err() {
                far.push(fi);
            }
        }
    }
    far.retain(|f| !near.contains(f));
    if far.is_empty() {
        return Ok(None);
    }
    far.sort_unstable();
    far.dedup();
    near.sort_unstable();
    near.dedup();
    let shape = |f: &usize| curved.faces[*f].shape.clone();
    Ok(Some((
        far.iter().map(shape).collect(),
        near.iter().map(shape).collect(),
    )))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, reason = "test code")]
    use ogeom_core::OgeomError;
    use ogeom_math::{Direction, Frame, Point};
    use ogeom_topo::{ShapeType, explore_unique};

    use super::*;

    const T: Tolerances = Tolerances::millimetres();

    /// An edge of another solid asked of a drum is refused by name, never
    /// looked up.
    #[test]
    fn an_edge_of_another_solid_is_refused_by_name() {
        let mut m = Model::new();
        let at = Frame::new(Point::ORIGIN, Direction::Z, Direction::X, T).unwrap();
        let drum = ogeom_algo::make_cylinder(&mut m, at, 5.0, 5.0, T)
            .unwrap()
            .shape;
        let block = ogeom_algo::make_box(&mut m, Frame::WORLD, (1.0, 1.0, 1.0), T)
            .unwrap()
            .shape;
        let foreign = explore_unique(&m, &block, ShapeType::Edge).unwrap()[0].clone();
        let r = round(&mut m, &drum, &[(foreign, 1.0)], T);
        assert!(matches!(r, Err(OgeomError::Dangling(_))), "{r:?}");
    }

    /// The concave edge between a pocket's floor and wall at radius 5, a
    /// hole of radius 1 through the floor two in from the edge, inside the
    /// band the round fills on the floor (between the edge and the contact
    /// five in): the floor's loops rebuilt about the band would keep the
    /// hole's loop outside the floor's shrunk outer loop. Built here only
    /// as a valid solid whose mesh closes, every planar face's wires within
    /// its outer wire's box, of the block less the pocket and the hole
    /// under the band, plus the fill's prism `R^2 (1 - pi/4)` over the
    /// edge's length 20; else handed back.
    #[test]
    fn a_concave_band_over_a_hole_in_its_floor_is_not_rebuilt_about_the_hole() {
        use core::f64::consts::{FRAC_PI_4, PI};
        use ogeom_geom::Curve3d as _;
        let mut m = Model::new();
        let block = ogeom_algo::make_box(&mut m, Frame::WORLD, (60.0, 40.0, 20.0), T)
            .unwrap()
            .shape;
        let at = Frame::new(Point::new(15.0, 10.0, 12.0), Direction::Z, Direction::X, T).unwrap();
        let cavity = ogeom_algo::make_box(&mut m, at, (30.0, 20.0, 10.0), T)
            .unwrap()
            .shape;
        let pocket = ogeom_bool::cut(&mut m, &block, &cavity, T).unwrap().shape;
        let at = Frame::new(Point::new(17.0, 20.0, -1.0), Direction::Z, Direction::X, T).unwrap();
        let bore = ogeom_algo::make_cylinder(&mut m, at, 1.0, 13.5, T)
            .unwrap()
            .shape;
        let solid = ogeom_bool::cut(&mut m, &pocket, &bore, T).unwrap().shape;
        let edges: Vec<Shape> = explore_unique(&m, &solid, ShapeType::Edge)
            .unwrap()
            .into_iter()
            .filter(|e| {
                let (c, (a, b)) = ogeom_algo::placed_edge_curve(&m, e, T).unwrap().unwrap();
                [a, 0.5 * (a + b), b].iter().all(|t| {
                    let p = c.point_at(*t, T).unwrap();
                    (p.x - 15.0).abs() < 1e-9 && (p.z - 12.0).abs() < 1e-9
                })
            })
            .collect();
        assert_eq!(edges.len(), 1);
        let big = 5.0;
        let built = match round(&mut m, &solid, &[(edges[0].clone(), big)], T) {
            Ok(Some(built)) => built,
            Ok(None) | Err(OgeomError::Construction(_)) => return,
            Err(e) => panic!("{e}"),
        };
        // Each planar face's other wires within the box of the one whose
        // box is the largest, its outer wire: a hole outside it is no hole.
        for f in explore_unique(&m, &built.shape, ShapeType::Face).unwrap() {
            let data = m.node(&f).unwrap().data().as_face().unwrap();
            if !matches!(
                m.geometry().surface(data.surface),
                Some(SurfaceGeometry::Plane(_))
            ) {
                continue;
            }
            let boxes: Vec<ogeom_math::Aabb> = m
                .children_of(&f)
                .unwrap()
                .iter()
                .map(|w| ogeom_algo::shape_bounds(&m, w, T).unwrap())
                .collect();
            let size = |b: &ogeom_math::Aabb| b.high().unwrap() - b.low().unwrap();
            let outer = boxes
                .iter()
                .max_by(|a, b| size(a).magnitude().total_cmp(&size(b).magnitude()))
                .unwrap();
            let (lo, hi) = (outer.low().unwrap(), outer.high().unwrap());
            for b in &boxes {
                let (l, h) = (b.low().unwrap(), b.high().unwrap());
                assert!(
                    l.x >= lo.x - 1e-6
                        && l.y >= lo.y - 1e-6
                        && l.z >= lo.z - 1e-6
                        && h.x <= hi.x + 1e-6
                        && h.y <= hi.y + 1e-6
                        && h.z <= hi.z + 1e-6,
                    "a wire {l:?}..{h:?} outside its face's outer wire {lo:?}..{hi:?}"
                );
            }
        }
        let diagnosis = ogeom_algo::check(&m, &built.shape, T).unwrap();
        assert!(diagnosis.is_valid(), "{diagnosis}");
        let deflection = ogeom_mesh::Deflection::default();
        let mesh = ogeom_algo::check_tessellation(&m, &built.shape, deflection, T).unwrap();
        assert!(mesh.is_valid(), "{mesh}");
        let got = ogeom_algo::volume_properties(&m, &built.shape, deflection, T)
            .unwrap()
            .mass;
        let want = 60.0 * 40.0 * 20.0 - 30.0 * 20.0 * 8.0 - PI * 12.0
            + big * big * (1.0 - FRAC_PI_4) * 20.0;
        assert!(
            (got - want).abs() < 1e-6 * want,
            "volume {got}, by hand {want}"
        );
    }
}
