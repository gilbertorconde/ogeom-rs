//! A rim's round whose band runs on past an end of its arc (ADR 0001,
//! amendment "corners where a round's rail misses").
//!
//! At a vertex of three edges of one convexity where a rim's arc ends (a
//! boss's rim where a rib's wall leaves it, turned towards the material),
//! the round's rail on the cap may cross the edge beside it well back from
//! the vertex: the ball still finds material past the arc's end. The
//! round's surface then runs on past the vertex round its own circle until
//! the end face trims it, and the end face is trimmed back to it, as the
//! mainstream applications end a fillet there; it is not capped in the
//! meridian plane through the vertex. Its tool is the rim's section turned
//! about the axis from where, behind one end, the section has left the
//! solid to where, past the other, it has; the solid is cut by it. A band
//! that does not run on at an end stops there inside the material and ends
//! in the plane through the axis at the vertex where that vertex is a
//! corner convex in plan, or a seam where the rim's circle runs on
//! unasked, or where a face beside the cap or the wall carries it on; at an
//! inside corner such a free end is amendment "M5e"'s.
//!
//! Other edges asked with such a rim are rounded alone by the engine and
//! the rim's tool is cut from what that leaves: past where the bands meet
//! each runs out as it does alone, and the request takes the union of the
//! cuts, whatever the order.
//!
//! A rim whose wall's radius is the round's (amendment "a rim's round at
//! its wall's radius") has its ball touch the cap on the axis, its band an
//! eighth of a ball. Where each end of its arc runs on tangent into
//! another asked edge on the cap (a loop over earlier rounds), its tool is
//! its section turned over its own arc, cut from what the others rounded
//! alone leave, each of them ending square where the arc begins.

use ogeom_algo::Built;
use ogeom_core::{OgeomResult, Tolerances};
use ogeom_geom::{CircleCurve, Curve, Curve3d as _, LineCurve, PlaneSurface, SurfaceGeometry};
use ogeom_math::{Axis, Direction, Frame, Point};
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

use super::curved::{Curved, read};
use super::defeatured::Rounder;
use super::fallback::{Sense, Tool};
use super::flush::{EndSurface, cut_far, cut_material_far, rejoined};
use super::trimmed::{faces_of, outward};
use super::{Id, id};

/// A point a band ends at and the surface it ends flush on there.
type EndCut = (Point, EndSurface);

/// A rim to build, with its span and its end cuts on planes and past walls.
type Planned = (Rim, (f64, f64), Vec<EndCut>, Vec<EndCut>);

/// A rim asked: its edge, its circle's arc, the cap and the wall, and its
/// radius.
struct Rim {
    shape: Shape,
    circle: ogeom_math::Circle,
    range: (f64, f64),
    top: usize,
    wall: usize,
    radius: f64,
    /// The arc's vertices, at its range's start and end.
    ends: (Id, Id),
    /// Whether the rim is concave (its wall standing up off the cap, as a
    /// pocket's rounded corner stands on its floor): the ball then rolls in
    /// the air outside both faces, and the band fills.
    concave: bool,
}

/// The rounds of `asked` on `solid` where some asked edge is a convex rim
/// between a plane square to its axis and a coaxial cylinder or cone,
/// open, its band run on past an end of its arc in the solid where it runs
/// on and else, at a corner convex in plan or a seam, ended in the plane
/// through the axis at the vertex, each
/// such rim's ball sitting on its faces along the arc and its ends' faces
/// meeting its own at an angle; the other edges asked rounded alone by
/// `round`. `None` otherwise, or where a tool or a boolean will not build.
///
/// # Errors
///
/// As reading the solid, `round` and the booleans, other than refusals,
/// which decline.
pub(crate) fn rounds(
    model: &mut Model,
    solid: &Shape,
    asked: &[(Shape, f64)],
    round: Rounder,
    tol: Tolerances,
) -> OgeomResult<Option<Built>> {
    let Some(curved) = read(model, solid, tol)? else {
        return Ok(None);
    };
    let asked_ids: Vec<Id> = asked.iter().map(|(e, _)| id(e)).collect();
    let mut rims: Vec<Planned> = Vec::new();
    let mut others: Vec<(Shape, f64)> = Vec::new();
    for (edge, radius) in asked {
        let Some(rim) = rim_of(model, solid, &curved, id(edge), edge, *radius, tol)? else {
            others.push((edge.clone(), *radius));
            continue;
        };
        if collapsed(&curved, &rim, tol)? {
            if !seat_held(&curved, &rim, &asked_ids, tol)?
                || !runs_on_asked(&curved, &rim, asked, tol)?
            {
                return Ok(None);
            }
            let range = rim.range;
            rims.push((rim, range, Vec::new(), Vec::new()));
            continue;
        }
        // A concave rim's band is built here only where it is a piece of a
        // ball; its torus is the curved engine's.
        if rim.concave {
            return Ok(None);
        }
        if !seat_held(&curved, &rim, &asked_ids, tol)? || !ends_apart(&curved, &rim, id(edge), tol)
        {
            return Ok(None);
        }
        let Some((span, longer)) = span(model, solid, &curved, &rim, tol)? else {
            return Ok(None);
        };
        // Where it does not run on, the band ends at its vertex in the
        // plane through the axis at a corner convex in plan or where the
        // cap or wall runs on; at an inside corner it ends flush on the
        // plane of the face it meets there, as amendment "M5e" ends a free
        // end (SMLib's mixed 3x1 corner: "the end face will be extended out
        // to the fillet surface").
        let Some(planes) = end_cuts(&curved, &rim, tol)? else {
            return Ok(None);
        };
        // Another asked crease leaving that inside corner is no end face:
        // the two rounds meet there, each carried on past the other
        // (amendment "M5e"), which this route does not build.
        if !longer && meets_asked(&curved, edge, asked, &planes, tol) {
            return Ok(None);
        }
        let Some(clips) = wall_clips(model, solid, &curved, &rim, tol)? else {
            return Ok(None);
        };
        rims.push((rim, span, planes, clips));
    }
    if rims.is_empty() {
        return Ok(None);
    }
    // A rim's vertex of three edges or more, every one asked, is a corner
    // of rounds, the corner patch's (one call rounds a cube's corner with
    // one ball); this route rounds the rim on past a vertex holding an edge
    // left sharp (amendment "corners where a round's rail misses"), or
    // through a vertex where two asked arcs continue one another.
    for (rim, ..) in &rims {
        for v in [rim.ends.0, rim.ends.1] {
            let at: Vec<Id> = curved
                .edges
                .iter()
                .filter(|(_, g)| g.ends.0 == v || g.ends.1 == v)
                .map(|(x, _)| *x)
                .collect();
            if at.len() >= 3 && at.iter().all(|x| asked_ids.contains(x)) {
                return Ok(None);
            }
        }
    }
    let mut scratch = model.clone();
    // The other edges on marched seats: their wedges as each builds alone,
    // applied with the rims' tools, the rims' first.
    if !others.is_empty()
        && let Some(wedges) = super::marched_seats::wedges(&mut scratch, solid, &others, tol)?
    {
        let mut tools = Vec::with_capacity(rims.len() + wedges.len());
        for (rim, span, planes, clips) in &rims {
            let Some(made) = rim_tool(
                &mut scratch,
                &curved,
                rim,
                *span,
                (planes, clips),
                (solid, solid),
                tol,
            )?
            else {
                return Ok(None);
            };
            tools.extend(made);
        }
        for wedge in &wedges {
            let Some(own) = wedge.edges.first() else {
                return Ok(None);
            };
            let faces = explore_unique(&scratch, &wedge.solid, ShapeType::Face)?
                .into_iter()
                .map(|face| {
                    let from = wedge
                        .credit
                        .iter()
                        .find(|(f, _)| f.is_same(&face))
                        .map_or_else(|| own.clone(), |(_, e)| e.clone());
                    (face, from)
                })
                .collect();
            tools.push(Tool {
                solid: wedge.solid.clone(),
                sense: if wedge.additive {
                    Sense::Fuse
                } else {
                    Sense::Cut
                },
                faces,
            });
        }
        let edges: Vec<Shape> = asked.iter().map(|(e, _)| e.clone()).collect();
        let Some(built) = super::fallback::applied(&mut scratch, solid, &edges, &tools, tol)?
        else {
            return Ok(None);
        };
        return match super::guards::solid_fits(&scratch, &built.shape, tol) {
            Ok(()) => {
                *model = scratch;
                Ok(Some(built))
            }
            Err(e @ ogeom_core::OgeomError::Cancelled) => Err(e),
            Err(_) => Ok(None),
        };
    }
    let mut scratch = model.clone();
    // The other edges, rounded alone.
    let base = if others.is_empty() {
        Built::from_nothing(solid.clone())
    } else {
        let Some(built) = round(&mut scratch, solid, &others, tol)? else {
            return Ok(None);
        };
        built
    };
    let mut tools = Vec::with_capacity(rims.len());
    for (rim, span, planes, clips) in &rims {
        let Some(made) = rim_tool(
            &mut scratch,
            &curved,
            rim,
            *span,
            (planes, clips),
            (solid, &base.shape),
            tol,
        )?
        else {
            return Ok(None);
        };
        tools.extend(made);
    }
    let Some(cut) = super::fallback::apply(&mut scratch, &base.shape, &tools, tol)? else {
        return Ok(None);
    };
    // A band ending flush on a plane leaves a face on that plane beside
    // the face it ended on: one face again, so a crease running on along
    // both stays one edge to its real end.
    let kept: Vec<Shape> = explore_unique(&scratch, &base.shape, ShapeType::Face)?
        .iter()
        .flat_map(|f| cut.history.trace(f).to_vec())
        .collect();
    let around: Vec<Shape> = explore_unique(&scratch, &cut.shape, ShapeType::Face)?
        .into_iter()
        .filter(|f| {
            !kept.iter().any(|k| k.is_same(f))
                && rims
                    .iter()
                    .flat_map(|(_, _, planes, _)| planes)
                    .any(|(_, end)| on_end_plane(&scratch, f, end, tol))
        })
        .collect();
    let unified = rejoined(
        &mut scratch,
        Built::from_nothing(cut.shape.clone()),
        &around,
        tol,
    )?;
    let mut history = base.history.then(&cut.history).then(&unified.history);
    for (rim, _, _, _) in &rims {
        let made: Vec<Shape> = cut
            .history
            .generated(&rim.shape)
            .iter()
            .flat_map(|f| unified.history.trace(f).to_vec())
            .collect();
        if made.is_empty() {
            return Ok(None);
        }
        for f in made {
            history.generate(&rim.shape, f);
        }
        history.delete(&rim.shape);
    }
    for (edge, _) in asked {
        if history.generated(edge).is_empty() {
            return Ok(None);
        }
    }
    let fits = super::guards::solid_fits(&scratch, &unified.shape, tol);
    match fits {
        Err(e @ ogeom_core::OgeomError::Cancelled) => Err(e),
        // Where the rule's own figure touches itself along an edge (two
        // bands' wall contacts at one depth, the gap between them closing
        // to the edge), it is zero thickness: refused by name, as
        // SOLIDWORKS refuses it (ADR 0001, amendment "M5e", bullet "not
        // built"). Read whether or not the guard passes: a torus and a cone
        // back to back pass it as a cusp edge, and only the side the void
        // stands on tells a crack from a knife of material.
        _ if super::guards::touches_itself(&scratch, &unified.shape, tol)? => {
            ogeom_core::ogeom_bail!(
                Construction,
                "a rim's round would leave the solid touching itself along an edge \
                 (zero thickness): its band and an earlier round's meet their walls \
                 at one depth there; see docs/CAPABILITIES.md, fillet.edge-blends"
            )
        }
        Ok(()) => {
            *model = scratch;
            Ok(Some(Built::new(unified.shape, history)))
        }
        Err(_) => Ok(None),
    }
}

/// The refusal's words for an asked open rim whose round is wider than its
/// wall: a convex rim of a cylinder holding its material inside (a box's
/// top loop over its rounded uprights). No ball of the round's radius fits
/// inside the wall, so none touches the cap and the wall together along
/// the arc. `None` where no asked edge is such a rim. A solid with voids is
/// read whole; a compound solid by solid, each with the asked edges it
/// holds.
///
/// # Errors
///
/// As reading the solid.
pub(crate) fn wider_than_wall(
    model: &Model,
    solid: &Shape,
    asked: &[(Shape, f64)],
    tol: Tolerances,
) -> OgeomResult<Option<String>> {
    if model.kind_of(solid)? == ShapeType::Compound {
        for part in explore_unique(model, solid, ShapeType::Solid)? {
            let held = explore_unique(model, &part, ShapeType::Edge)?;
            let own: Vec<(Shape, f64)> = asked
                .iter()
                .filter(|(edge, _)| held.iter().any(|h| h.is_same(edge)))
                .cloned()
                .collect();
            if own.is_empty() {
                continue;
            }
            if let Some(why) = wider_than_wall(model, &part, &own, tol)? {
                return Ok(Some(why));
            }
        }
        return Ok(None);
    }
    let Some(curved) = super::curved::read_shells(model, solid, tol)? else {
        return Ok(None);
    };
    for (edge, radius) in asked {
        let Some(rim) = rim_of(model, solid, &curved, id(edge), edge, *radius, tol)? else {
            continue;
        };
        let SurfaceGeometry::Cylinder(wall) = &curved.faces[rim.wall].surface else {
            continue;
        };
        let wall_radius = wall.cylinder().radius();
        let p = CircleCurve::new(rim.circle).point_at(0.5 * (rim.range.0 + rim.range.1), tol)?;
        let Some(nw) = outward(&curved, rim.wall, p) else {
            continue;
        };
        // At a convex rim the ball stands behind the wall: inside the
        // cylinder where the wall faces away from the axis.
        let away = (p - rim.circle.centre()).dot(nw) > 0.0;
        if !rim.concave && away && *radius > wall_radius + tol.confusion() {
            return Ok(Some(format!(
                "a round of radius {radius} over an open arc of radius {wall_radius} (a rim \
                 between a cap and a coaxial cylindrical wall, such as an earlier round's \
                 foot) is wider than its wall: no ball of that radius touches the cap and \
                 the wall together along the arc; see docs/CAPABILITIES.md, \
                 fillet.edge-blends"
            )));
        }
    }
    Ok(None)
}

/// The refusal's words for an asked concave open rim wider than its wall:
/// an arc between a cap and a coaxial cylindrical wall holding the air
/// inside it (a pocket's floor at an upright corner rounded earlier),
/// asked at a radius past the wall's. No ball of that radius fits inside
/// the wall, so none touches the cap and the wall together along the arc:
/// the ball rolling along the floor stops against both walls beside the
/// corner. That corner is built before this is read, where the walls'
/// floor edges are asked with the arc at one radius and the narrow-passage
/// reading takes the rim ([`crate::engine::narrow_reach`]); what reaches
/// here is not built, such as the arc asked alone, a ball standing in
/// another wall of a floor narrower than it, or feet within the confusion
/// distance of the arc's ends. A radius past the wall's by more than its
/// rounding is refused, as no ball of it fits. Only an arc the cap's edges leave tangent at both ends is such a
/// corner: one meeting its walls at kinks stops the ball there whatever
/// its radius, and an arc of a half turn or more (a stadium's end) has
/// walls either side closer than the ball; both are narrow passages.
/// `None` where no asked edge is such a rim, or `solid` is no solid of one
/// shell.
///
/// # Errors
///
/// As reading the solid.
pub(crate) fn concave_wider_than_wall(
    model: &Model,
    solid: &Shape,
    asked: &[(Shape, f64)],
    tol: Tolerances,
) -> OgeomResult<Option<String>> {
    let arcs: Vec<(&Shape, f64)> = asked
        .iter()
        .filter(|(edge, _)| {
            matches!(
                crate::support::edge_curve(model, edge, tol),
                Ok((Curve::Circle(_), _))
            )
        })
        .map(|(edge, radius)| (edge, *radius))
        .collect();
    if arcs.is_empty() {
        return Ok(None);
    }
    let Some(curved) = read(model, solid, tol)? else {
        return Ok(None);
    };
    for (edge, radius) in arcs {
        let Some(rim) = rim_of(model, solid, &curved, id(edge), edge, radius, tol)? else {
            continue;
        };
        let SurfaceGeometry::Cylinder(wall) = &curved.faces[rim.wall].surface else {
            continue;
        };
        let wall_radius = wall.cylinder().radius();
        let p = CircleCurve::new(rim.circle).point_at(0.5 * (rim.range.0 + rim.range.1), tol)?;
        let Some(nw) = outward(&curved, rim.wall, p) else {
            continue;
        };
        // The air inside the cylinder: the wall faces the axis. Under a half
        // turn the walls either side of the corner part, so a ball resting
        // on the floor stops against both; a half turn or more closes a
        // passage narrower than the ball, whose rounds the narrow-passage
        // strategies run on through it.
        let toward = (p - rim.circle.centre()).dot(nw) < 0.0;
        let corner = rim.range.1 - rim.range.0 < core::f64::consts::PI - tol.angular();
        // A wall no taller than the ball's radius: the ball resting on the
        // floor at the arc's radius or past it touches the wall at its top
        // edge, or above it, and the round would take the whole wall.
        if rim.concave
            && toward
            && corner
            && radius >= wall_radius * (1.0 - 4.0 * f64::EPSILON)
            && let Some(up) = outward(&curved, rim.top, p)
        {
            let c = rim.circle.centre();
            let mut tall = 0.0_f64;
            for (e, _) in curved.faces[rim.wall].loops.iter().flatten() {
                if let Some(g) = curved.edges.get(e) {
                    for v in [g.ends.0, g.ends.1] {
                        tall = tall.max((curved.points[&v] - c).dot(up));
                    }
                }
            }
            if tall <= radius + tol.confusion() {
                return Ok(Some(format!(
                    "a round of radius {radius} over a concave open arc of radius \
                     {wall_radius} (a pocket's floor at a corner rounded earlier) whose wall \
                     stands {tall:.6} above the floor, no taller than the radius: the ball \
                     touches the walls at their top edges, the rounds would take the whole \
                     walls, and that is not built; see docs/CAPABILITIES.md, \
                     fillet.edge-blends"
                )));
            }
        }
        if rim.concave
            && toward
            && corner
            && radius > wall_radius * (1.0 + 4.0 * f64::EPSILON)
            && runs_on_tangent(&curved, &rim, tol)?
        {
            return Ok(Some(format!(
                "a round of radius {radius} over a concave open arc of radius {wall_radius} \
                 (a pocket's floor at a corner rounded earlier) is wider than the corner's \
                 round: no ball of that radius fits inside its wall to touch the floor and the \
                 wall together along the arc. The ball stops against both walls beside it, \
                 and that corner is built only with the floor's edges along both walls asked \
                 at the same radius, the walls planar and square to a planar floor, the \
                 stopped ball clear of every other wall and its feet on the walls more than \
                 the confusion distance past the arc's ends; see docs/CAPABILITIES.md, \
                 fillet.edge-blends"
            )));
        }
    }
    Ok(None)
}

/// Whether the cap's edges leaving `rim`'s arc at both its vertices run on
/// from it tangent: the arc rounds a corner of the cap's outline, as against
/// meeting its neighbours at a kink, where a ball stops against two walls
/// whatever its radius.
fn runs_on_tangent(curved: &Curved, rim: &Rim, tol: Tolerances) -> OgeomResult<bool> {
    let arc = CircleCurve::new(rim.circle);
    let mut tangent = true;
    for (vertex, at) in [(rim.ends.0, rim.range.0), (rim.ends.1, rim.range.1)] {
        let along = arc.derivatives_at(at, 1, tol)?[1];
        let mut met = false;
        for (edge, _) in curved.faces[rim.top].loops.iter().flatten() {
            let Some(next) = curved.edges.get(edge) else {
                continue;
            };
            if next.shape == rim.shape {
                continue;
            }
            let from = if next.ends.0 == vertex {
                next.range.0
            } else if next.ends.1 == vertex {
                next.range.1
            } else {
                continue;
            };
            met = true;
            let leaves = next.curve.derivatives_at(from, 1, tol)?[1];
            let scale = along.magnitude() * leaves.magnitude();
            tangent &= scale > 0.0 && along.cross(leaves).magnitude() <= tol.angular() * scale;
        }
        tangent &= met;
    }
    Ok(tangent)
}

/// Whether `face` lies on the plane `end` a band ends flush on.
fn on_end_plane(model: &Model, face: &Shape, end: &EndSurface, tol: Tolerances) -> bool {
    let EndSurface::Plane { at, keep } = end else {
        return false;
    };
    model
        .node(face)
        .and_then(|n| n.data().as_face())
        .and_then(|d| model.geometry().surface(d.surface))
        .is_some_and(|s| match s {
            SurfaceGeometry::Plane(p) => {
                let plane = p.plane();
                plane.normal().vector().cross(*keep).magnitude() <= tol.angular()
                    && keep.dot(plane.origin() - *at).abs() <= tol.confusion()
            }
            _ => false,
        })
}

/// Whether another of the `asked` creases leaves `edge` at a vertex where
/// its band ends flush, at one of `ends`.
fn meets_asked(
    curved: &Curved,
    edge: &Shape,
    asked: &[(Shape, f64)],
    ends: &[EndCut],
    tol: Tolerances,
) -> bool {
    asked.iter().any(|(other, _)| {
        id(other) != id(edge)
            && curved.edges.get(&id(other)).is_some_and(|g| {
                [g.ends.0, g.ends.1].iter().any(|v| {
                    curved.points.get(v).is_some_and(|p| {
                        ends.iter()
                            .any(|(at, _)| p.distance(*at) <= tol.confusion())
                    })
                })
            })
    })
}

/// The rim's band over `span` as tools, its band's faces named for the
/// rim: over its own arc the section standing off the wall (no tool face
/// on the solid's own wall), past each end the section bounded by the
/// wall's surface carried on, which is no face of the solid there and
/// takes nothing past it ([`span`] keeps the wall's contact outside the
/// solid there). `None` where one will not build.
fn rim_tool(
    model: &mut Model,
    curved: &Curved,
    rim: &Rim,
    span: (f64, f64),
    (planes, clips): (&[EndCut], &[EndCut]),
    (solid, onto): (&Shape, &Shape),
    tol: Tolerances,
) -> OgeomResult<Option<Vec<Tool>>> {
    let pieces = [
        ((rim.range.0, rim.range.1), true),
        ((span.0, rim.range.0), false),
        ((rim.range.1, span.1), false),
    ];
    let mut out = Vec::with_capacity(3);
    // A piece shorter than a twentieth of the run's step is the reading's
    // own tolerance at a face the band ends square on.
    let least = 0.0125 * rim.radius / rim.circle.radius();
    for ((t0, t1), standoff) in pieces {
        if t1 - t0 <= least.max(tol.angular()) {
            continue;
        }
        // A concave rim's tool is fused on: what it holds besides the fill
        // stands back into the material behind the wall, a quarter radius
        // where the shape it is fused onto holds that much there, else a
        // twentieth, else the rim is not built here. Only a standoff over
        // the arc is read: past the arc the section stands into the cap.
        let back = if rim.concave {
            if !standoff {
                return Ok(None);
            }
            let mut found = None;
            for share in [0.25, 0.05] {
                let back = share * rim.radius;
                if standoff_inside(model, curved, rim, (t0, t1), back, onto, tol)? {
                    found = Some(back);
                    break;
                }
            }
            let Some(back) = found else {
                return Ok(None);
            };
            back
        } else {
            0.25 * rim.radius
        };
        let Some((mut made, mut band)) = tool(model, curved, rim, (t0, t1), standoff, back, tol)?
        else {
            return Ok(None);
        };
        // Cut flush on each inside corner's end plane, the crease's side
        // kept, the band's faces traced through the cut.
        for (at, end) in planes {
            let reach = 3.0 * rim.radius;
            let Some((kept, traced)) = cut_far(model, &made, &band, end, *at, reach, None, tol)?
            else {
                return Ok(None);
            };
            made = kept;
            band = traced;
        }
        // Where the solid holds material past the wall near an end, the
        // band's standoff past the wall takes none of it.
        for (at, wall) in clips {
            let reach = 3.0 * rim.radius;
            let Some((kept, traced)) =
                cut_material_far(model, &made, &band, wall, *at, reach, solid, tol)?
            else {
                return Ok(None);
            };
            made = kept;
            band = traced;
        }
        out.push(Tool {
            solid: made,
            sense: if rim.concave { Sense::Fuse } else { Sense::Cut },
            faces: band.into_iter().map(|f| (f, rim.shape.clone())).collect(),
        });
    }
    Ok(Some(out))
}

/// `edge` as a rim: an open arc of a circle between a planar cap square to
/// its axis and a coaxial cylinder or cone, convex or concave; `None`
/// otherwise.
fn rim_of(
    model: &Model,
    solid: &Shape,
    curved: &Curved,
    edge: Id,
    shape: &Shape,
    radius: f64,
    tol: Tolerances,
) -> OgeomResult<Option<Rim>> {
    let Some(c) = curved.edges.get(&edge) else {
        return Ok(None);
    };
    let Curve::Circle(circle) = &c.curve else {
        return Ok(None);
    };
    if c.ends.0 == c.ends.1 {
        return Ok(None);
    }
    let circle = circle.circle();
    // Arcs of its circle running the whole turn, each a rim between a
    // planar cap and a curved wall, the rim only split (by a boolean's
    // seams): a whole rim, rounded whole by the routes before this one, not
    // a rim that stops. An arc between two faces of one plane is a seam,
    // no rim.
    let rim_like = |id: Id| match faces_of(curved, id)[..] {
        [fa, fb] => matches!(
            (&curved.faces[fa].surface, &curved.faces[fb].surface),
            (
                SurfaceGeometry::Plane(_),
                SurfaceGeometry::Cylinder(_) | SurfaceGeometry::Cone(_)
            ) | (
                SurfaceGeometry::Cylinder(_) | SurfaceGeometry::Cone(_),
                SurfaceGeometry::Plane(_)
            )
        ),
        _ => false,
    };
    let turn: f64 = curved
        .edges
        .iter()
        .filter_map(|(id, e)| match &e.curve {
            Curve::Circle(other)
                if crate::fillet::same_circle(&other.circle(), &circle, tol) && rim_like(*id) =>
            {
                Some((e.range.1 - e.range.0).abs())
            }
            _ => None,
        })
        .sum();
    if (turn - core::f64::consts::TAU).abs() <= tol.angular() {
        return Ok(None);
    }
    let axis = circle.frame().z().vector();
    let [fa, fb] = faces_of(curved, edge)[..] else {
        return Ok(None);
    };
    let (top, wall) = match (&curved.faces[fa].surface, &curved.faces[fb].surface) {
        (SurfaceGeometry::Plane(_), SurfaceGeometry::Cylinder(_) | SurfaceGeometry::Cone(_)) => {
            (fa, fb)
        }
        (SurfaceGeometry::Cylinder(_) | SurfaceGeometry::Cone(_), SurfaceGeometry::Plane(_)) => {
            (fb, fa)
        }
        _ => return Ok(None),
    };
    let mid = c.curve.point_at(0.5 * (c.range.0 + c.range.1), tol)?;
    let (Some(nt), Some(nw)) = (outward(curved, top, mid), outward(curved, wall, mid)) else {
        return Ok(None);
    };
    if nt.cross(axis).magnitude() > tol.angular() {
        return Ok(None);
    }
    // Just in from the rim, behind both faces, the material: so at a
    // convex rim and at a concave one alike. Read ten times the exact
    // classifier's boundary band in (a tenth of the radius where that is
    // less), so a floor or a wall thinner than the round still reads.
    let depth = (0.1 * radius).min(1e5 * tol.confusion());
    let inside = mid - (nt + nw) * depth;
    if ogeom_algo::classify_in_solid_exact(model, solid, inside, tol)?
        != ogeom_algo::Containment::In
    {
        return Ok(None);
    }
    let Some(concave) = wall_rises(curved, wall, edge, (nt, nw), tol)? else {
        return Ok(None);
    };
    Ok(Some(Rim {
        shape: shape.clone(),
        circle,
        range: c.range,
        top,
        wall,
        radius,
        ends: c.ends,
        concave,
    }))
}

/// Whether the wall rises off the cap from the rim (along the cap's
/// outward normal `nt`, a concave rim) rather than falling from it (a
/// convex one). Read exactly at the arc's middle, where the cap's and the
/// wall's outward normals `nt` and `nw` are taken: the wall lies on the
/// left of the rim as its loop walks it (every loop walks with its face on
/// its left, under the face's sense). A wall leaves its rim square to the
/// cap's plane on a cylinder and leaning on a cone, never along it. `None`
/// where the walk reads nothing: the rim not in the wall's loops, or the
/// wall leaving along the cap's plane to within the sine [`LEAVING`].
fn wall_rises(
    curved: &Curved,
    wall: usize,
    edge: Id,
    (nt, nw): (ogeom_math::Vector, ogeom_math::Vector),
    tol: Tolerances,
) -> OgeomResult<Option<bool>> {
    let Some(&(_, forward)) = curved.faces[wall]
        .loops
        .iter()
        .flatten()
        .find(|(e, _)| *e == edge)
    else {
        return Ok(None);
    };
    let c = &curved.edges[&edge];
    let tangent = c.curve.d1_at(0.5 * (c.range.0 + c.range.1), tol)?;
    let along = if forward { tangent } else { -tangent };
    let into = nw.cross(along);
    let rise = into.dot(nt);
    let size = into.magnitude() * nt.magnitude();
    if rise.abs() <= LEAVING * size.max(f64::MIN_POSITIVE) {
        return Ok(None);
    }
    Ok(Some(rise > 0.0))
}

/// How far off the cap's plane a wall must leave its rim, as a sine, to
/// tell which side of the plane it stands.
const LEAVING: f64 = 1e-3;

/// The rim's ball at parameter `t` of its circle, the faces' surfaces
/// carried on past the arc: the rim's point, the centre, and the contacts
/// on the cap and on the wall.
fn ball(curved: &Curved, rim: &Rim, t: f64, tol: Tolerances) -> OgeomResult<Option<[Point; 4]>> {
    let p = CircleCurve::new(rim.circle).point_at(t, tol)?;
    let (Some(nt), Some(nw)) = (outward(curved, rim.top, p), outward(curved, rim.wall, p)) else {
        return Ok(None);
    };
    let g = nt.dot(nw);
    if (1.0 + g).abs() <= tol.angular() {
        return Ok(None);
    }
    // The ball stands behind both faces at a convex rim and in front of
    // them at a concave one.
    let side = if rim.concave { 1.0 } else { -1.0 };
    let centre = p + (nt + nw) * (side * rim.radius / (1.0 + g));
    Ok(Some([
        p,
        centre,
        centre - nt * (side * rim.radius),
        centre - nw * (side * rim.radius),
    ]))
}

/// Whether the rim's ball touches its cap on the axis, its wall a cylinder
/// of the round's radius: the band a piece of the sphere about the ball's
/// centre, its cap contact one point.
fn collapsed(curved: &Curved, rim: &Rim, tol: Tolerances) -> OgeomResult<bool> {
    if !matches!(curved.faces[rim.wall].surface, SurfaceGeometry::Cylinder(_)) {
        return Ok(false);
    }
    let (a, b) = rim.range;
    let Some([_, _, on_top, _]) = ball(curved, rim, 0.5 * (a + b), tol)? else {
        return Ok(false);
    };
    let off = on_top - rim.circle.centre();
    let up = rim.circle.frame().z().vector();
    Ok((off - up * off.dot(up)).magnitude() <= tol.confusion())
}

/// Whether each end of the rim's arc runs on tangent into another of the
/// `asked` edges on the rim's cap: a loop of rounds the rim's band closes
/// with its neighbours' bands, each ending square there.
fn runs_on_asked(
    curved: &Curved,
    rim: &Rim,
    asked: &[(Shape, f64)],
    tol: Tolerances,
) -> OgeomResult<bool> {
    let arc = CircleCurve::new(rim.circle);
    for (v, t) in [(rim.ends.0, rim.range.0), (rim.ends.1, rim.range.1)] {
        let along = arc.d1_at(t, tol)?;
        let mut found = false;
        for (other, radius) in asked {
            let o = id(other);
            if o == id(&rim.shape) || (*radius - rim.radius).abs() > tol.confusion() {
                continue;
            }
            let Some(g) = curved.edges.get(&o) else {
                continue;
            };
            if (g.ends.0 != v && g.ends.1 != v) || !faces_of(curved, o).contains(&rim.top) {
                continue;
            }
            let s = if g.ends.0 == v { g.range.0 } else { g.range.1 };
            let d = g.curve.d1_at(s, tol)?;
            if d.cross(along).magnitude() <= 1e-6 * d.magnitude() * along.magnitude() {
                found = true;
            }
        }
        if !found {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Whether the rim's ball sits on both its faces along its arc: the way
/// from the rim to each contact across its face, swept over the arc, lies
/// on that face. On the cap that is the sector of the annulus between the
/// rim and the contact ring (the whole sector to the axis where the
/// contact is the axis's point); on the wall the band between the rim and
/// the contact's circle. Each lies on the face's side of the rim, as the
/// contacts do, so it lies on the face where no other edge of the face's
/// loops enters it.
///
/// Proved on the edges' exact curves ([`ogeom_algo::certify_curve_within`]),
/// a quarter turn of the arc at a time, against the open region grown by
/// the proof's fit, so the fit lets no edge in. An edge leaving one of the
/// rim's vertices (the next edge of the cap's or the wall's loop) bounds
/// the face that ends the band there: where it crosses the strip near
/// that end is what [`end_cuts`] and [`wall_clips`] read, cutting the band
/// flush or clear of the material, so it is read only over the quarter
/// turns away from that end, against the region as it stands, within the
/// fit.
///
/// A curve the proof cannot convert or clear leaves the seat unproved. An
/// edge not in `asked` with a point standing in the strip by more than the
/// fit is a [`Seat::Entered`]: the ball leaves its faces there.
///
/// # Errors
///
/// As reading the curves, other than a curve the proof cannot convert.
fn seated(curved: &Curved, rim: &Rim, asked: &[Id], tol: Tolerances) -> OgeomResult<Seat> {
    use ogeom_algo::HalfSpaces;
    let (a, b) = rim.range;
    let Some([p, _, on_top, on_wall]) = ball(curved, rim, 0.5 * (a + b), tol)? else {
        return Ok(Seat::Unproved);
    };
    let c = rim.circle.centre();
    let up = rim.circle.frame().z().vector();
    let rho = |q: Point| {
        let d = q - c;
        (d - up * d.dot(up)).magnitude()
    };
    let height = |q: Point| (q - c).dot(up);
    let (near, far) = {
        let (r0, r1) = (rho(p), rho(on_top));
        (r0.min(r1), r0.max(r1))
    };
    let (low, high) = {
        let (h0, h1) = (height(p), height(on_wall));
        (h0.min(h1), h0.max(h1))
    };
    let fit = crate::marched::band_fit_target(tol);
    let arc = CircleCurve::new(rim.circle);
    let pieces = ((b - a) / core::f64::consts::FRAC_PI_2).ceil().max(1.0);
    let step = (b - a) / pieces;
    // Counted, not stepped: a sum of steps can stop an ulp short of the
    // arc's end and leave the last piece unread as last.
    let mut unproved = false;
    let mut i = 0.0;
    while i < pieces - 0.5 {
        let (first, last) = (i < 0.5, i + 1.5 > pieces);
        let s0 = if first { a } else { step.mul_add(i, a) };
        let s1 = if last { b } else { step.mul_add(i + 1.0, a) };
        i += 1.0;
        let (ta, tb) = (arc.d1_at(s0, tol)?, arc.d1_at(s1, tol)?);
        let ends = [
            HalfSpaces::Below {
                normal: ta / ta.magnitude(),
                at: c,
            },
            HalfSpaces::Below {
                normal: -(tb / tb.magnitude()),
                at: c,
            },
        ];
        // Outside the cap's sector: past either end's plane, off the
        // annulus on either side.
        let mut cap = ends.to_vec();
        cap.push(HalfSpaces::Revolved {
            at: c,
            axis: up,
            radius: far,
            slope: 0.0,
            inside: false,
        });
        if near > tol.confusion() {
            cap.push(HalfSpaces::Revolved {
                at: c,
                axis: up,
                radius: near,
                slope: 0.0,
                inside: true,
            });
        }
        // Outside the wall's band: past either end's plane, under or over
        // the band's heights.
        let mut wall = ends.to_vec();
        wall.push(HalfSpaces::Below {
            normal: up,
            at: c + up * low,
        });
        wall.push(HalfSpaces::Below {
            normal: -up,
            at: c + up * high,
        });
        for (face, region) in [
            (rim.top, HalfSpaces::Any(cap)),
            (rim.wall, HalfSpaces::Any(wall)),
        ] {
            let grown = region.shrunk(fit);
            let walked = &curved.faces[face].loops;
            for (x, _) in walked.iter().flatten() {
                // The rim itself, and a seam the face walks both ways.
                if *x == id(&rim.shape)
                    || walked.iter().flatten().filter(|(y, _)| y == x).count() > 1
                {
                    continue;
                }
                let e = &curved.edges[x];
                let at = |v: Id| e.ends.0 == v || e.ends.1 == v;
                if (at(rim.ends.0) && first) || (at(rim.ends.1) && last) {
                    continue;
                }
                let touching = at(rim.ends.0) || at(rim.ends.1);
                let against = if touching { &region } else { &grown };
                match ogeom_algo::certify_curve_within(&e.curve, e.range, against, fit, tol) {
                    Ok(Ok(())) => {}
                    Ok(Err(_)) if asked.contains(x) => unproved = true,
                    // Searched again against the strip as it stands: a
                    // point found there stands in it by more than the fit.
                    Ok(Err(_)) => {
                        match ogeom_algo::certify_curve_within(&e.curve, e.range, &region, fit, tol)
                        {
                            Ok(Err(why)) if why.found => return Ok(Seat::Entered),
                            Err(e @ ogeom_core::OgeomError::Cancelled) => return Err(e),
                            _ => unproved = true,
                        }
                    }
                    Err(e @ ogeom_core::OgeomError::Cancelled) => return Err(e),
                    Err(_) => unproved = true,
                }
            }
        }
    }
    Ok(if unproved { Seat::Unproved } else { Seat::Held })
}

/// Whether [`seated`] holds the rim's ball on its faces along its arc.
///
/// # Errors
///
/// A convex rim whose ball an edge not asked sends off its faces is
/// refused by name: the band would have to run on over what that edge
/// bounds (an earlier round's band crossing the strip, the rim rounded
/// after it), and no route builds that run-on, while each later route's
/// band, rolled on the cap's and the wall's surfaces over the arc, leaves
/// it out. A concave rim's fill over a hole in its strip is the general
/// routes' and only declines here. Else as [`seated`].
fn seat_held(curved: &Curved, rim: &Rim, asked: &[Id], tol: Tolerances) -> OgeomResult<bool> {
    match seated(curved, rim, asked, tol)? {
        Seat::Held => Ok(true),
        Seat::Unproved => Ok(false),
        Seat::Entered if rim.concave => Ok(false),
        Seat::Entered => ogeom_core::ogeom_bail!(
            Construction,
            "a rim's ball leaves its faces along the arc: another edge of the cap or \
             the wall (an earlier round's band) crosses the strip between the rim and \
             the ball's contacts, and the round run on over it is not built; see \
             docs/CAPABILITIES.md, fillet.edge-blends"
        ),
    }
}

/// What [`seated`] proves of a rim's ball along its arc.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Seat {
    /// On both its faces the whole way.
    Held,
    /// Not proved either way.
    Unproved,
    /// Off a face somewhere: an edge of the cap's or the wall's loops, not
    /// asked, stands in the strip between the rim and a contact.
    Entered,
}

/// Whether each end of the rim's arc stands on the solid's own faces, each
/// meeting the rim's at an angle: one running on tangent from them (a band
/// an earlier round left) is that round's to meet.
fn ends_apart(curved: &Curved, rim: &Rim, edge: Id, tol: Tolerances) -> bool {
    let c = &curved.edges[&edge];
    for v in [c.ends.0, c.ends.1] {
        let at = curved.points[&v];
        let (Some(nt), Some(nw)) = (outward(curved, rim.top, at), outward(curved, rim.wall, at))
        else {
            return false;
        };
        for (f, face) in curved.faces.iter().enumerate() {
            if f == rim.top
                || f == rim.wall
                || !face.loops.iter().flatten().any(|(x, _)| {
                    let g = &curved.edges[x];
                    g.ends.0 == v || g.ends.1 == v
                })
            {
                continue;
            }
            // The cap or the wall carried on past a boolean's split (a
            // neck fused on flush with the drum's top) is that face itself.
            if continues(curved, rim, f, tol) {
                continue;
            }
            let Some(n) = outward(curved, f, at) else {
                return false;
            };
            // A curved face tangent to the cap or wall there (an earlier
            // round's band) is the end face the band ends flush on.
            let curved_face = !matches!(face.surface, SurfaceGeometry::Plane(_));
            if !curved_face
                && (n.cross(nt).magnitude() <= tol.angular()
                    || n.cross(nw).magnitude() <= tol.angular())
            {
                return false;
            }
        }
    }
    true
}

/// The surfaces the rim's band ends flush on, one per end at an inside
/// corner, each with its vertex: the surface of the one face at the vertex,
/// past the cap and the wall and the faces carrying them on, that the arc
/// carried on runs into (the end face; an earlier round's band among them).
/// An end where the arc carried on leaves
/// through every such face (a corner convex in plan, or a seam the circle
/// runs on through) has none. `None` where an end meets more than one such
/// face, one [`EndSurface`] does not read, or the arc runs tangent into an
/// earlier round's band.
fn end_cuts(curved: &Curved, rim: &Rim, tol: Tolerances) -> OgeomResult<Option<Vec<EndCut>>> {
    let mut cuts = Vec::new();
    for (k, sign) in [(0, -1.0), (1, 1.0)] {
        let v = if k == 0 { rim.ends.0 } else { rim.ends.1 };
        let from = if k == 0 { rim.range.0 } else { rim.range.1 };
        let at = curved.points[&v];
        let arc = CircleCurve::new(rim.circle);
        let ahead = arc.d1_at(from, tol)? * sign;
        let ahead = ahead / ahead.magnitude();
        let mut blocking = Vec::new();
        for (f, face) in curved.faces.iter().enumerate() {
            if f == rim.top
                || f == rim.wall
                || !face.loops.iter().flatten().any(|(x, _)| {
                    let g = &curved.edges[x];
                    g.ends.0 == v || g.ends.1 == v
                })
                || continues(curved, rim, f, tol)
            {
                continue;
            }
            let Some(n) = outward(curved, f, at) else {
                return Ok(None);
            };
            // A curved face the arc carried on runs tangent to (an earlier
            // round's band beside the cap) is no end face: the band runs on
            // into it and is trimmed by it (amendments "a later round
            // reaching an earlier band at its end" and "a later round
            // reaching a band seated on a curved face").
            if !matches!(curved.faces[f].surface, SurfaceGeometry::Plane(_))
                && n.dot(ahead).abs() <= 1e-6
            {
                continue;
            }
            if n.dot(ahead) > tol.angular() {
                continue;
            }
            blocking.push((f, n));
        }
        // The crease's side: where the arc stands just back from its end.
        let back = from - sign * 1e-3 * (rim.range.1 - rim.range.0);
        let q = arc.point_at(back, tol)?;
        match blocking.as_slice() {
            [] => {}
            [(f, n)] => {
                let Some(end) = EndSurface::of(&curved.faces[*f].surface, at, *n, q) else {
                    return Ok(None);
                };
                cuts.push((at, end));
            }
            _ => return Ok(None),
        }
    }
    Ok(Some(cuts))
}

/// The rim's wall surface, its outside the far side, at each end of its
/// arc where the solid holds material just past the wall within the arc
/// (a block fused against the drum, at an inside corner), with that end's
/// vertex. `None` where the wall's surface is not one [`EndSurface`] reads.
fn wall_clips(
    model: &Model,
    solid: &Shape,
    curved: &Curved,
    rim: &Rim,
    tol: Tolerances,
) -> OgeomResult<Option<Vec<EndCut>>> {
    let mut clips = Vec::new();
    let arc = CircleCurve::new(rim.circle);
    for (k, sign) in [(0, 1.0), (1, -1.0)] {
        let from = if k == 0 { rim.range.0 } else { rim.range.1 };
        let v = if k == 0 { rim.ends.0 } else { rim.ends.1 };
        let at = curved.points[&v];
        // Stations into the arc from the end, the nearest a few
        // thousandths of the radius on, each the wall's contact carried a
        // hundredth of the radius out past the wall: the material a block
        // leaning against the drum holds there is a thin wedge at the end.
        let mut held = false;
        for step in [0.002, 0.01, 0.05, 0.25] {
            let t = from + sign * step * rim.radius / rim.circle.radius();
            if (t - rim.range.0) * (rim.range.1 - t) < 0.0 {
                break;
            }
            let Some([_, _, _, on_wall]) = ball(curved, rim, t, tol)? else {
                return Ok(None);
            };
            let Some(nw) = outward(curved, rim.wall, arc.point_at(t, tol)?) else {
                return Ok(None);
            };
            let probe = on_wall + nw * (0.01 * rim.radius);
            if ogeom_algo::classify_in_solid_exact(model, solid, probe, tol)?
                == ogeom_algo::Containment::In
            {
                held = true;
                break;
            }
        }
        if !held {
            continue;
        }
        let Some(nw) = outward(curved, rim.wall, at) else {
            return Ok(None);
        };
        // The drum's side: a point just inside the wall at the end.
        let Some(wall) = EndSurface::of(
            &curved.faces[rim.wall].surface,
            at,
            nw,
            at - nw * (0.1 * rim.radius),
        ) else {
            return Ok(None);
        };
        clips.push((at, wall));
    }
    Ok(Some(clips))
}

/// Whether face `f` carries on the rim's cap or wall: a plane the cap's
/// own, or the wall's own cylinder, faced alike.
fn continues(curved: &Curved, rim: &Rim, f: usize, tol: Tolerances) -> bool {
    let same = |a: &SurfaceGeometry, b: &SurfaceGeometry| match (a, b) {
        (SurfaceGeometry::Plane(p), SurfaceGeometry::Plane(q)) => {
            let (p, q) = (p.plane(), q.plane());
            p.normal().vector().cross(q.normal().vector()).magnitude() <= tol.angular()
                && p.distance_to(q.origin()) <= tol.confusion()
        }
        (SurfaceGeometry::Cone(p), SurfaceGeometry::Cone(q)) => {
            let (p, q) = (p.cone(), q.cone());
            (p.half_angle() - q.half_angle()).abs() <= tol.angular()
                && p.apex().distance(q.apex()) <= tol.confusion()
                && p.axis()
                    .direction
                    .vector()
                    .cross(q.axis().direction.vector())
                    .magnitude()
                    <= tol.angular()
        }
        (SurfaceGeometry::Cylinder(p), SurfaceGeometry::Cylinder(q)) => {
            let (p, q) = (p.cylinder(), q.cylinder());
            (p.radius() - q.radius()).abs() <= tol.confusion()
                && p.axis()
                    .direction
                    .vector()
                    .cross(q.axis().direction.vector())
                    .magnitude()
                    <= tol.angular()
                && p.axis().distance_to(q.axis().location) <= tol.confusion()
        }
        _ => false,
    };
    let faced = |g: usize| curved.faces[g].shape.orientation();
    [rim.top, rim.wall].iter().any(|&g| {
        g != f && faced(g) == faced(f) && same(&curved.faces[g].surface, &curved.faces[f].surface)
    })
}

/// The stations of the rim's circle its band runs between (ADR 0001,
/// amendment "corners where a round's rail misses"): from each end of its
/// arc on round its circle while the end face trims the band, its contact
/// on the cap standing in the solid and its contact on the wall's surface
/// carried on standing outside it, to the first station where that trim
/// reaches either contact, found by halving to rounding, and never past
/// where the cap's contact first meets the cap's boundary, crossing or
/// touching it (amendment "a band's run past its end"); and whether either
/// lies past its end of the arc. `None` where the band runs on half a
/// turn.
fn span(
    model: &Model,
    solid: &Shape,
    curved: &Curved,
    rim: &Rim,
    tol: Tolerances,
) -> OgeomResult<Option<((f64, f64), bool)>> {
    let step = 0.25 * rim.radius / rim.circle.radius();
    let steps = (core::f64::consts::PI / step).ceil();
    let trims = |t: f64, at_band: bool| -> OgeomResult<Option<bool>> {
        let Some([_, _, on_top, on_wall]) = ball(curved, rim, t, tol)? else {
            return Ok(None);
        };
        let on = ogeom_algo::classify_in_solid_exact(model, solid, on_top, tol)?;
        let off = ogeom_algo::classify_in_solid_exact(model, solid, on_wall, tol)?;
        if !at_band {
            return Ok(Some(
                on != ogeom_algo::Containment::Out && off == ogeom_algo::Containment::Out,
            ));
        }
        // Past an end where an earlier round's band took the edge, not its
        // faces (amendment "a later round reaching a band seated on a curved
        // face"), the ball runs on seated on its own faces, its contact on
        // the cap in air only where that band cut the cap back, until a
        // contact is in the material.
        let on_cap = on != ogeom_algo::Containment::Out
            || outward(curved, rim.top, on_top).is_some_and(|n| {
                super::ruling_out::cut_back(
                    model,
                    solid,
                    curved,
                    (on_top, n),
                    4.0 * rim.radius,
                    tol,
                )
                .unwrap_or(false)
            });
        Ok(Some(on_cap && off != ogeom_algo::Containment::In))
    };
    // Whether the contact on the cap at `t` stands in the solid, and
    // whether the section there holds any of it, read at points across the
    // corner it takes, outside the ball.
    let cap_held = |t: f64| -> OgeomResult<bool> {
        let Some([_, _, on_top, _]) = ball(curved, rim, t, tol)? else {
            return Ok(true);
        };
        Ok(
            ogeom_algo::classify_in_solid_exact(model, solid, on_top, tol)?
                != ogeom_algo::Containment::Out,
        )
    };
    let holds = |t: f64| -> OgeomResult<bool> {
        let Some([p, centre, on_top, on_wall]) = ball(curved, rim, t, tol)? else {
            return Ok(true);
        };
        for i in 0..=8 {
            for j in 0..=(8 - i) {
                let (a, b) = (f64::from(i) / 8.0, f64::from(j) / 8.0);
                let q = p + (on_top - p) * a + (on_wall - p) * b;
                if q.distance(centre) < rim.radius {
                    continue;
                }
                if ogeom_algo::classify_in_solid_exact(model, solid, q, tol)?
                    == ogeom_algo::Containment::In
                {
                    return Ok(true);
                }
            }
        }
        Ok(false)
    };
    let mut ends = [rim.range.0, rim.range.1];
    let mut longer = false;
    for (k, sign) in [(0, -1.0), (1, 1.0)] {
        let from = ends[k];
        // Only at a corner convex in plan, the arc carried on leaving
        // through every face at its vertex but its own (all its edges of
        // one convexity): at a re-entrant corner it runs into the material.
        let v = if k == 0 { rim.ends.0 } else { rim.ends.1 };
        let at = curved.points[&v];
        let ahead = CircleCurve::new(rim.circle).d1_at(from, tol)? * sign;
        let at_band = curved.faces.iter().enumerate().any(|(f, face)| {
            f != rim.top
                && f != rim.wall
                && !matches!(face.surface, SurfaceGeometry::Plane(_))
                && face.loops.iter().flatten().any(|(x, _)| {
                    let g = &curved.edges[x];
                    g.ends.0 == v || g.ends.1 == v
                })
                && outward(curved, f, at)
                    .is_some_and(|n| n.dot(ahead / ahead.magnitude()).abs() <= 1e-6)
        });
        let leaves = curved.faces.iter().enumerate().all(|(f, face)| {
            f == rim.top
                || f == rim.wall
                || !face.loops.iter().flatten().any(|(x, _)| {
                    let g = &curved.edges[x];
                    g.ends.0 == v || g.ends.1 == v
                })
                || outward(curved, f, at).is_some_and(|n| n.dot(ahead) > tol.angular())
                // An earlier round's band the arc runs tangent into: the
                // band runs on past, trimmed by it.
                || (!matches!(face.surface, SurfaceGeometry::Plane(_))
                    && outward(curved, f, at)
                        .is_some_and(|n| n.dot(ahead / ahead.magnitude()).abs() <= 1e-6))
        });
        if !leaves {
            continue;
        }
        // The first point past the end where the contact on the cap meets
        // the cap's boundary, crossing it or touching it: past there the
        // section holds no material connected to the arc's (ADR 0001,
        // amendment "a band's run past its end").
        let limit = cap_boundary(curved, rim, from, sign, tol)?;
        let within = |t: f64| limit.is_none_or(|l| sign * (l - t) > 0.0);
        let mut good = from;
        let mut bad = None;
        let mut i = 1.0;
        while i <= steps {
            let t = from + sign * step * i;
            if !within(t) {
                bad = limit;
                break;
            }
            match trims(t, at_band)? {
                None => return Ok(None),
                Some(true) => good = t,
                Some(false) => {
                    bad = Some(t);
                    break;
                }
            }
            i += 1.0;
        }
        let Some(mut bad) = bad else {
            return Ok(None);
        };
        for _ in 0..60 {
            let mid = f64::midpoint(good, bad);
            if !within(mid) {
                bad = mid;
                continue;
            }
            match trims(mid, at_band)? {
                None => return Ok(None),
                Some(true) => good = mid,
                Some(false) => bad = mid,
            }
        }
        // Past an end it stops square on, the reading's own tolerance at the
        // face it ends on: no running on.
        longer |= (good - from).abs() > 0.05 * step;
        // Where the band stops because its contact on the cap has left the
        // solid, it holds nothing past there: the tool runs half a step on,
        // its end clear of where that contact crosses the cap's edge. Where
        // it stops because its contact on the wall's surface enters the
        // solid, it ends there in the plane through the axis, set a few
        // dozen confusions back along the wall so that plane's edge on the
        // wall's surface does not lie on the end face it reaches.
        let past = good + sign * 0.5 * step;
        ends[k] = if !cap_held(past)? && !holds(past)? {
            past
        } else {
            good - sign * (32.0 * tol.confusion() / rim.circle.radius())
        };
    }
    Ok(Some(((ends[0], ends[1]), longer)))
}

/// Where the rim's contact on its cap, run on from `from` the way `sign`
/// takes it round the circle, first meets an edge of the cap other than
/// the rim's own, crossing it or touching it: a parameter on the rim's
/// circle, or `None` where it meets none within a turn.
///
/// # Errors
///
/// As intersecting the curves.
fn cap_boundary(
    curved: &Curved,
    rim: &Rim,
    from: f64,
    sign: f64,
    tol: Tolerances,
) -> OgeomResult<Option<f64>> {
    let Some([_, _, on_top, _]) = ball(curved, rim, from, tol)? else {
        return Ok(None);
    };
    let frame = rim.circle.frame();
    let axis = frame.z().vector();
    let off = on_top - frame.origin();
    let radius = (off - axis * axis.dot(off)).magnitude();
    let height = axis.dot(off);
    // The rim's own frame raised, its handedness kept: the contact circle's
    // parameter turns as the rim's does, on a mirrored rim too.
    let at = frame.with_origin(frame.origin() + axis * height);
    let contact_circle = ogeom_math::Circle::new(at, radius, tol)?;
    let contact: Curve = CircleCurve::new(contact_circle).into();
    let period = core::f64::consts::TAU;
    let mut nearest: Option<f64> = None;
    for (x, _) in curved.faces[rim.top].loops.iter().flatten() {
        if *x == id(&rim.shape) {
            continue;
        }
        // Where the cap runs on tangent into an earlier round's band, the
        // band is no boundary: the cap's contact runs on past it to where
        // it meets the band's other seat, a plane, as it would have met
        // that face's edge with the cap had the band not been there.
        if let Some(seats) = band_seats(curved, rim, *x, tol)? {
            for plane in seats {
                for t in circle_meets_plane(&contact_circle, plane, tol) {
                    let ahead = (sign * (t - from)).rem_euclid(core::f64::consts::TAU);
                    if ahead > tol.parametric() && nearest.is_none_or(|n| ahead < n) {
                        nearest = Some(ahead);
                    }
                }
            }
            continue;
        }
        let e = &curved.edges[x];
        let (dlo, dhi) = e.curve.domain();
        let boundary: Curve = if (e.range.0 - dlo).abs() <= tol.parametric()
            && (e.range.1 - dhi).abs() <= tol.parametric()
        {
            e.curve.clone()
        } else {
            ogeom_geom::TrimmedCurve::new(e.curve.clone(), e.range.0, e.range.1, tol)?.into()
        };
        let found = ogeom_intersect::curves::intersect_curves(
            &contact,
            &boundary,
            ogeom_intersect::curves::CurveCurveOptions {
                gap: tol.confusion(),
                ..ogeom_intersect::curves::CurveCurveOptions::for_tolerances(tol)
            },
            tol,
        )?;
        for c in found.crossings {
            let ahead = (sign * (c.on_a - from)).rem_euclid(period);
            if ahead > tol.parametric() && nearest.is_none_or(|n| ahead < n) {
                nearest = Some(ahead);
            }
        }
    }
    Ok(nearest.map(|d| from + sign * d))
}

/// Where the cap meets an earlier round's band tangentially along edge
/// `x`: that band's other seats that are planes, each by a point and its
/// unit normal; `None` where `x` is no such edge.
fn band_seats(
    curved: &Curved,
    rim: &Rim,
    x: Id,
    tol: Tolerances,
) -> OgeomResult<Option<Vec<(Point, ogeom_math::Vector)>>> {
    let e = &curved.edges[&x];
    let mid = e.curve.point_at(0.5 * (e.range.0 + e.range.1), tol)?;
    let Some(nt) = outward(curved, rim.top, mid) else {
        return Ok(None);
    };
    let tangent =
        |f: usize, g: usize, at: Point| match (outward(curved, f, at), outward(curved, g, at)) {
            (Some(a), Some(b)) => a.cross(b).magnitude() <= 1e-6 && a.dot(b) > 0.0,
            _ => false,
        };
    let Some(band) = faces_of(curved, x).into_iter().find(|g| {
        *g != rim.top
            && !matches!(curved.faces[*g].surface, SurfaceGeometry::Plane(_))
            && outward(curved, *g, mid)
                .is_some_and(|n| n.cross(nt).magnitude() <= 1e-6 && n.dot(nt) > 0.0)
    }) else {
        return Ok(None);
    };
    let mut seats = Vec::new();
    for (y, _) in curved.faces[band].loops.iter().flatten() {
        let edge = &curved.edges[y];
        let at = edge
            .curve
            .point_at(0.5 * (edge.range.0 + edge.range.1), tol)?;
        for g in faces_of(curved, *y) {
            if g == band || g == rim.top || !tangent(band, g, at) {
                continue;
            }
            if let SurfaceGeometry::Plane(p) = &curved.faces[g].surface {
                let plane = p.plane();
                let seat = (plane.origin(), plane.normal().vector());
                if !seats.iter().any(|(o, n): &(Point, ogeom_math::Vector)| {
                    n.cross(seat.1).magnitude() <= 1e-9
                        && (seat.0 - *o).dot(*n).abs() <= tol.confusion()
                }) {
                    seats.push(seat);
                }
            }
        }
    }
    Ok(Some(seats))
}

/// The parameters at which `circle` meets the plane through `plane.0` with
/// normal `plane.1`, a touch counted once.
fn circle_meets_plane(
    circle: &ogeom_math::Circle,
    (on, n): (Point, ogeom_math::Vector),
    tol: Tolerances,
) -> Vec<f64> {
    let frame = circle.frame();
    let (e1, e2) = (frame.x().vector(), frame.y().vector());
    let r = circle.radius();
    let (a, b, d) = (r * n.dot(e1), r * n.dot(e2), n.dot(frame.origin() - on));
    let m = a.hypot(b);
    if m <= tol.confusion() {
        return Vec::new();
    }
    let c = -d / m;
    if c.abs() > 1.0 + tol.confusion() / r {
        return Vec::new();
    }
    let base = b.atan2(a);
    let spread = c.clamp(-1.0, 1.0).acos();
    if spread <= 1e-9 {
        vec![base]
    } else {
        vec![base + spread, base - spread]
    }
}

/// Whether what a concave rim's tool over `(t0, t1)` holds behind its wall
/// (the section's quadrilateral from the rim's point up the wall to the
/// wall's contact, `back` behind it, and down to the cap, turned over the
/// span) lies inside `onto`. Proved over a box holding it, a quarter turn
/// of the span at a time: between the cap's plane and the plane through
/// the higher of the contact and its standoff, between the wall's surface
/// and the surface of revolution of the standoff's far side, between the
/// planes through the axis at the piece's ends.
///
/// No face of `onto` but the cap's and the wall's reaches into any piece's
/// box, so each box is wholly in or wholly out, as a point inside it is;
/// each piece's middle is read. A face is proved against the box grown by
/// the fit the proof allows on every side, so the fit lets no face in.
/// One that touches the box (a wall running on tangent from the arc's
/// end, a band the solid was rounded with first ending on an end's plane)
/// leaves the proof no margin; it is proved against the box as it stands
/// to a hundredth of the fit instead, so it enters the box by no more than
/// that, a hundredth of what the band itself is built to. The standoff is
/// at least twice the fit, so a box grown by it is still a box.
///
/// # Errors
///
/// As reading the faces and classifying the points.
fn standoff_inside(
    model: &Model,
    curved: &Curved,
    rim: &Rim,
    (t0, t1): (f64, f64),
    back: f64,
    onto: &Shape,
    tol: Tolerances,
) -> OgeomResult<bool> {
    use ogeom_algo::HalfSpaces;
    let fit = crate::marched::band_fit_target(tol);
    if back <= 2.0 * fit {
        return Ok(false);
    }
    let Some([p, _, on_top, on_wall]) = ball(curved, rim, t0, tol)? else {
        return Ok(false);
    };
    let (Some(nw), Some(nt)) = (outward(curved, rim.wall, p), outward(curved, rim.top, p)) else {
        return Ok(false);
    };
    let out = on_wall - nw * back;
    let past = p + (p - on_top) / p.distance(on_top) * back;
    let c = rim.circle.centre();
    let up = nt / nt.magnitude();
    let height = |q: Point| (q - c).dot(up);
    let rho = |q: Point| {
        let d = q - c;
        (d - up * d.dot(up)).magnitude()
    };
    let top = height(on_wall).max(height(out));
    let (h_wall, h_out) = (height(on_wall) - height(p), height(out) - height(past));
    if top <= tol.confusion() || h_wall <= tol.confusion() || h_out <= tol.confusion() {
        return Ok(false);
    }
    // Each side as a wall of revolution through its two points: its
    // radius at the cap's plane and its slope along `up`.
    let side = |a: Point, b: Point, inside: bool| {
        let slope = (rho(b) - rho(a)) / (height(b) - height(a));
        HalfSpaces::Revolved {
            at: c,
            axis: up,
            radius: rho(a) - slope * height(a),
            slope,
            inside,
        }
    };
    // Behind a wall the material holds farther off the axis than the wall,
    // or nearer it.
    let farther = rho(past) > rho(p);
    let (wall_side, far_side) = (side(p, on_wall, farther), side(past, out, !farther));
    let cap_side = HalfSpaces::Below { normal: up, at: c };
    let arc = CircleCurve::new(rim.circle);
    let pieces = ((t1 - t0) / core::f64::consts::FRAC_PI_2).ceil().max(1.0);
    let step = (t1 - t0) / pieces;
    let carriers = [
        &curved.faces[rim.top].surface,
        &curved.faces[rim.wall].surface,
    ];
    // Each face of `onto` off the carriers.
    let faces = explore_unique(model, onto, ShapeType::Face)?;
    let others: Vec<&Shape> = faces
        .iter()
        .filter(|face| {
            !model
                .node(face)
                .and_then(|n| n.data().as_face())
                .and_then(|d| model.geometry().surface(d.surface))
                .is_some_and(|g| face.location().is_identity() && carriers.contains(&g))
        })
        .collect();
    let mut a = t0;
    while a < t1 - 0.5 * step {
        let b = (a + step).min(t1);
        let (ta, tb) = (arc.d1_at(a, tol)?, arc.d1_at(b, tol)?);
        // Outside the box: under the cap's plane, in front of the wall,
        // over its top, past its far side, or past either end's plane.
        let rest = [
            HalfSpaces::Below {
                normal: -up,
                at: c + up * top,
            },
            far_side.clone(),
            HalfSpaces::Below {
                normal: ta / ta.magnitude(),
                at: c,
            },
            HalfSpaces::Below {
                normal: -(tb / tb.magnitude()),
                at: c,
            },
        ];
        let as_stands = HalfSpaces::Any(
            [cap_side.clone(), wall_side.clone()]
                .into_iter()
                .chain(rest.iter().cloned())
                .collect(),
        );
        let grown = as_stands.shrunk(fit);
        // Grown on every side but its two end planes.
        let [over, far, start, end] = &rest;
        let grown_between = HalfSpaces::Any(vec![
            cap_side.shrunk(fit),
            wall_side.shrunk(fit),
            over.shrunk(fit),
            far.shrunk(fit),
            start.clone(),
            end.clone(),
        ]);
        for face in &others {
            if ogeom_algo::certify_face_within(model, face, &grown, fit, tol)?.is_ok() {
                continue;
            }
            // A face touching the box from outside (a band the solid was
            // rounded with first, ending on the plane through the axis at
            // the arc's end, a wall running on past it) is no farther out
            // than that plane, so the fit's margin cannot be proved for it.
            // It is proved past the end planes to a hundredth of the fit
            // instead; the other sides keep the whole margin, so a wall's
            // far side is never let nearer.
            if ogeom_algo::certify_face_within(model, face, &grown_between, 1e-2 * fit, tol)?
                .is_err()
            {
                return Ok(false);
            }
        }
        // The piece's middle: half the standoff behind the wall at half
        // the wall's contact's height, over the piece's middle; inside the
        // box as it stands, or nothing is read.
        let mid = 0.5 * (a + b);
        let Some([q, _, _, q_wall]) = ball(curved, rim, mid, tol)? else {
            return Ok(false);
        };
        let Some(qw) = outward(curved, rim.wall, q) else {
            return Ok(false);
        };
        let probe = q + (q_wall - q) * 0.5 - qw * (0.5 * back);
        if as_stands.height(probe).0 <= 0.0
            || ogeom_algo::classify_in_solid_exact(model, onto, probe, tol)?
                != ogeom_algo::Containment::In
        {
            return Ok(false);
        }
        a = b;
    }
    Ok(true)
}

/// The rim's band over `span` of its circle: its section at the span's
/// start, from the rim's point by its two contacts and the ball's arc,
/// turned about the axis to the span's end; with the band's faces in it.
/// The section's other sides stand off the faces' surfaces, `back` out, so
/// no tool face lies on the solid's own.
fn tool(
    model: &mut Model,
    curved: &Curved,
    rim: &Rim,
    (t0, t1): (f64, f64),
    standoff: bool,
    back: f64,
    tol: Tolerances,
) -> OgeomResult<Option<(Shape, Vec<Shape>)>> {
    let built = (|| -> OgeomResult<Option<(Shape, Vec<Shape>)>> {
        let Some([p, centre, on_top, on_wall]) = ball(curved, rim, t0, tol)? else {
            return Ok(None);
        };
        let r = rim.radius;
        let (x, y) = (on_top - centre, on_wall - centre);
        let normal = x.cross(y);
        if normal.magnitude() <= tol.confusion() * r {
            return Ok(None);
        }
        let Some(nw) = outward(curved, rim.wall, p) else {
            return Ok(None);
        };
        let Some(nt) = outward(curved, rim.top, p) else {
            return Ok(None);
        };
        // A convex rim's tool takes material off, its sides standing out
        // into the air; a concave rim's fills, its sides standing back into
        // the material.
        let off = if rim.concave { -back } else { back };
        let past = p + (p - on_top) / p.distance(on_top) * back;
        let out = on_wall + nw * off;
        // Past the arc the cap's side stands off the cap, above it (no tool
        // face on the solid's own cap there either), and the wall's side on
        // the wall's surface carried on, outside the solid.
        let (lift_p, lift_t) = (p + nt * off, on_top + nt * off);
        let [vt, vq, vo, vw, vp, vlp, vlt] = [on_top, past, out, on_wall, p, lift_p, lift_t]
            .map(|q| ogeom_algo::make_vertex(model, q).shape);
        let mut line = |from: Point, to: Point, a: &Shape, b: &Shape| -> OgeomResult<Shape> {
            Ok(ogeom_algo::make_edge_between(
                model,
                LineCurve::segment(from, to, tol)?.into(),
                (0.0, from.distance(to)),
                a,
                b,
                tol,
            )?
            .shape)
        };
        // Without the standoff, the rim's point closes the section, the wall's
        // surface and the cap's its two other sides.
        let (back, across, along_top) = if standoff {
            (
                line(on_wall, out, &vw, &vo)?,
                line(out, past, &vo, &vq)?,
                line(past, on_top, &vq, &vt)?,
            )
        } else {
            (
                line(on_wall, p, &vw, &vp)?,
                line(p, lift_p, &vp, &vlp)?,
                line(lift_p, lift_t, &vlp, &vlt)?,
            )
        };
        let down = if standoff {
            None
        } else {
            Some(line(lift_t, on_top, &vlt, &vt)?)
        };
        let frame = Frame::new(
            centre,
            Direction::new(normal, tol)?,
            Direction::new(x, tol)?,
            tol,
        )?;
        let arc_curve: Curve = CircleCurve::new(ogeom_math::Circle::new(frame, r, tol)?).into();
        let arc = ogeom_algo::make_edge_between(
            model,
            arc_curve,
            (0.0, x.angle(y, tol)?),
            &vt,
            &vw,
            tol,
        )?
        .shape;
        let mut sides = vec![arc.clone(), back, across, along_top];
        sides.extend(down);
        let wire = ogeom_algo::make_wire(model, &sides, tol)?.shape;
        let tangent = CircleCurve::new(rim.circle).d1_at(t0, tol)?;
        let plane = PlaneSurface::new(ogeom_math::Plane::through(p, Direction::new(tangent, tol)?));
        let face = ogeom_algo::make_face(model, plane.into(), &[wire], tol)?.shape;
        // Turned the way the circle's parameter runs: against its frame's
        // third axis where the frame is left-handed (a mirrored rim).
        let frame = rim.circle.frame();
        let direction = match frame.handedness() {
            ogeom_math::Handedness::Right => frame.z(),
            ogeom_math::Handedness::Left => -frame.z(),
        };
        let turned = ogeom_algo::make_revolution(
            model,
            &face,
            Axis {
                location: rim.circle.centre(),
                direction,
            },
            t1 - t0,
            tol,
        )?;
        let band = turned.history.generated(&arc).to_vec();
        Ok((!band.is_empty()).then_some((turned.shape, band)))
    })();
    match built {
        Ok(found) => Ok(found),
        Err(e @ ogeom_core::OgeomError::Cancelled) => Err(e),
        Err(_) => Ok(None),
    }
}
