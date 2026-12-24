//! Defeaturing by face removal: delete faces, close the wound from the
//! neighbours' own surfaces.
//!
//! The input is a set of faces. What those faces *mean* is the caller's
//! business, and the operation works on a solid whose history is gone.
//! Three wounds exist, and they close differently.
//!
//! A feature whose rim is an **inner loop** of a surviving face (a bore in a
//! lid, a boss on a base, a pocket in the middle of a top) leaves survivors
//! whose boundary is already right except for that loop. The cure is wire
//! surgery: the surviving face is rebuilt without the rim wire, edges,
//! pcurves and all, and nothing is re-intersected because nothing new meets.
//! On a closed surface the rim may cross the face's seam (a hole or a boss
//! across a drum's join). Then it stands in the face's outer wire between
//! two pieces of the seam rather than in a loop of its own, and the same
//! surgery drops it and joins the pieces into one seam edge again.
//!
//! A feature that **interrupts** its neighbours' outer boundaries (a fillet
//! band or a chamfer along an edge) leaves a gap no surviving boundary
//! closes. The cure is the neighbours themselves: the two side faces'
//! surfaces are re-intersected to recover the edge the blend replaced, the
//! end faces' edges are extended along their own curves to the recovered
//! corners, and the faces are rebuilt on the result. Extension here is the
//! surfaces' and curves' own unbounded carriers: no new geometry is
//! invented, only wider windows of what is already there.
//!
//! A feature that takes a **whole ring** out of a neighbour (a rim
//! blend, round a drum's top, a bore's mouth or a boss's seat) looks
//! like the first wound and closes like the second. The neighbours' own
//! surfaces tell the two apart: a bore's two mouths sit in faces that
//! never meet, so the rings are dropped and the faces grow over them,
//! while a rim blend's cap and wall meet along the very circle it
//! replaced, in the wound's own room. There the ring is replaced rather
//! than dropped, and a neighbour's outer boundary may be the ring: a
//! drum's cap grows back to its own rim. The wall's chart has a seam, and
//! the seam reaches the recovered circle: that is where the circle is
//! cut, and the seam extends to meet it, exactly as a band's end faces
//! extend to their corners. One corner leaves the rim one closed edge,
//! re-anchored so the whole turn stands in the curve's own domain: the
//! shape the rim had before the feature was cut.
//!
//! Several bands close together. Each removed band recovers its own
//! crease. Where two creases meet (two blends that met at a corner, or
//! one blend's flush cap standing against another's band, the cap named
//! with its band), the corner is where one crease pierces the other's
//! side, and it is one vertex for both.
//!
//! Every rebuilt wire is spliced in the face's own order rather than
//! re-chained from a bag of edges: a chart's seam stands in its wire
//! twice, and a bag cannot say so. Where a gap leaves and arrives at one
//! vertex, the rim it replaces says which way round it goes. Nothing in
//! the topology notices a face inside out along its own rim, and the
//! mesher finds it as a boundary that will not close.
//!
//! A feature of several faces each bordering only one of the faces that
//! must meet again (a step along an edge, a notch cut from a corner, a
//! pocket open at an edge) is no band, and closes by **extension**: every
//! two neighbours whose surfaces meet across the wound close the stretch
//! of that curve it took. Between two neighbours that share no edge there
//! (a step's top and front) the crease comes back as an edge from the face
//! it leaves to the face it reaches; where they already share an edge along
//! it, cut short (a notch's three edges) or split (the edge a pocket opens
//! on), that edge runs on to where a third neighbour pierces the curve or
//! to the other half's end.
//!
//! Two neighbours the wound left on one surface, facing one way (a slot
//! across a top leaves the top in two halves on one plane), come back as
//! one face, its boundary running through both halves' surviving edges.
//! A curve two neighbours meet along that no other face stops (a rebate
//! round a drum's rim, its cap and wall meeting again along the rim's
//! whole circle) is taken whole, closing on itself, cut where a side's
//! seam reaches it.
//!
//! A keyway along a shaft leaves each end it reaches notched, its two sides
//! dangling on one circle, and a slot across a shaft's end leaves two such
//! notches. Of the stretches of the circle between dangling ends, those no
//! surviving edge holds are what the wound took: each closes as an arc,
//! cut where the wall's seam, cut short by the feature, reaches it. Where
//! a keyway runs the shaft's whole length the wall meets itself across it,
//! and it grows back over the slot as a band between its two rings with a
//! seam of its own.
//!
//! Elsewhere the stretch a curve closes is the one between the stops either
//! side of the wound's centre. Where an edge both neighbours keep runs
//! through that stretch's middle, the centre fell on what survived (two
//! slots on one edge, joined behind it): the stretches are then read as on
//! a closed curve when every stop is a dangling end, and the removal is
//! refused by name otherwise.
//!
//! What this does not yet close is refused by name: a wound whose sides
//! do not meet in a curve and lie on no one surface, a removal that would
//! leave a face with no boundary and no edge to grow to, a gap the
//! recovered edges do not bridge, and a face grown over a ring where
//! something that stays stands: a surviving face passing through it (a
//! post between two faces with a bore through all three), or an edge lying
//! on it (a pad's underside left as the floor of a hole the pad stood
//! over).

mod blends;
pub use blends::remove_blends;

use crate::{OgeomResult, Tolerances, ogeom_bail};
use ogeom_algo::{Built, History, make_edge_between, make_solid, make_vertex, sew};
use ogeom_core::diag::{self, Channel};
use ogeom_core::ogeom_err;
use ogeom_core::{FastMap, FastSet};
use ogeom_geom::Curve3d as _;
use ogeom_geom::Surface as _;
use ogeom_geom::Transformable as _;
use ogeom_geom::{Curve, SurfaceGeometry};
use ogeom_intersect::{
    CurveSurfaceOptions, IntersectOptions, SurfaceIntersection, intersect_curve_surface,
    intersect_surfaces,
};
use ogeom_math::Point;
use ogeom_topo::{Filter, Model, Shape, ShapeType, TShapeId, explore};

/// Remove `faces` from `solid` and close the openings from the neighbours'
/// own geometry.
///
/// What `solid` shares with other shapes is copied before it is
/// worked on ([`ogeom_algo::on_own_nodes`]), which leaves them as they are.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction), by
/// name, when the removal is not one this operation closes: no face named,
/// every face named, a named shape that is not a face of the solid, a wound
/// whose side surfaces do not meet in a single curve, more than one band,
/// geometry whose pcurves have no closed form to rebuild with, or a face
/// grown over a removed ring where a surviving face passes through it or a
/// surviving edge lies on it.
pub fn remove_faces(
    model: &mut Model,
    solid: &Shape,
    faces: &[Shape],
    tol: Tolerances,
) -> OgeomResult<Built> {
    ogeom_algo::on_own_nodes(model, solid, faces, |model, solid, parts| {
        let mut grown = Vec::new();
        let built = remove_faces_own(model, solid, parts, &mut grown, tol)?;
        if !grown.is_empty() {
            refuse_covered(model, &built.shape, &grown, tol)?;
        }
        Ok(built)
    })
}

/// One fill, traced through the sewing of every subsequent feature group.
struct Growth {
    before: Shape,
    after: Shape,
    reach: ogeom_math::Aabb,
}

/// [`remove_faces`] on a shape every node below which is its own.
fn remove_faces_own(
    model: &mut Model,
    solid: &Shape,
    faces: &[Shape],
    grown: &mut Vec<Growth>,
    tol: Tolerances,
) -> OgeomResult<Built> {
    if faces.is_empty() {
        ogeom_bail!(Construction, "no faces named; there is nothing to remove");
    }
    // Separate features remove separately. Two bores named in one call are
    // two wounds. Classifying their ring edges together declares the two
    // longest interrupted faces "the sides" across both and recovers a
    // nonsense edge. Close each connected group on the previous result,
    // but check fills only against faces that survive all groups.
    let groups = feature_groups(model, faces)?;
    if groups.len() > 1 {
        let mut current = Built::from_nothing(solid.clone());
        for group in &groups {
            // A later group's faces stand in other regions than the earlier
            // surgeries, but the sewing that closes those rebuilds every
            // face it joins: each is named by what it became.
            let traced: Vec<Shape> = group
                .iter()
                .flat_map(|face| current.history.trace(face).to_vec())
                .collect();
            let step = remove_faces_own(model, &current.shape, &traced, grown, tol)?;
            current = Built {
                shape: step.shape,
                history: current.history.then(&step.history),
            };
        }
        return Ok(current);
    }
    let all_faces = explore(model, solid, Filter::OfType(ShapeType::Face))?;
    let removed: FastSet<TShapeId> = faces.iter().map(Shape::node).collect();
    for face in faces {
        if !all_faces.iter().any(|f| f.node() == face.node()) {
            ogeom_bail!(
                Construction,
                "a face named for removal is not a face of this solid"
            );
        }
    }
    let survivors: Vec<Shape> = all_faces
        .iter()
        .filter(|f| !removed.contains(&f.node()))
        .cloned()
        .collect();
    if survivors.is_empty() {
        ogeom_bail!(
            Construction,
            "every face was named for removal; nothing remains to close"
        );
    }

    // Which edges the removed set shares with the world: an edge is a ring
    // edge when a removed face and a surviving face both use it.
    let mut users: FastMap<TShapeId, Vec<Shape>> = FastMap::default();
    for face in &all_faces {
        for edge in explore(model, face, Filter::OfType(ShapeType::Edge))? {
            users.entry(edge.node()).or_default().push(face.clone());
        }
    }
    let is_ring = |edge: &Shape| -> bool {
        users.get(&edge.node()).is_some_and(|fs| {
            fs.iter().any(|f| removed.contains(&f.node()))
                && fs.iter().any(|f| !removed.contains(&f.node()))
        })
    };

    // Sort survivors: untouched, whole-ring, and interrupted: a wire with
    // no rim edge, a wire that is all rim, a wire that is part rim.
    struct Touched {
        face: Shape,
        /// The wires with no rim edge at all, which stand either way.
        kept: Vec<Shape>,
        /// Some wire of this face is all rim.
        whole: bool,
        /// Some wire of this face is part rim.
        partial: bool,
        /// And the outer wire is one of the whole ones.
        outer: bool,
        /// Some wire's rim runs all stand on the face's own seam, and the
        /// wire is kept, rewritten over them.
        reseamed: bool,
    }
    let mut untouched: Vec<Shape> = Vec::new();
    let mut touched: Vec<Touched> = Vec::new();
    for face in &survivors {
        // The wires as the face stores them: a rebuilt face takes the old
        // one's sense on top of them.
        let forward = face.oriented(ogeom_topo::Orientation::Forward);
        let wires = model.ordered_children_of(&forward)?;
        let mut holes = None;
        let mut kept = Vec::new();
        let (mut whole, mut partial, mut outer, mut reseamed) = (false, false, false, false);
        for wire in &wires {
            let edges = model.ordered_children_of(wire)?;
            let ring_count = edges.iter().filter(|e| is_ring(e)).count();
            if ring_count == 0 {
                kept.push(wire.clone());
            } else if ring_count == edges.len() {
                whole = true;
                if holes.is_none() {
                    holes = Some(ogeom_algo::hole_wires(model, &forward, tol)?.unwrap_or_default());
                }
                outer |= !holes.iter().flatten().any(|h| h.is_same(wire));
            } else if let Some(wire) = close_over_seam(model, face, &wires, &edges, &is_ring, tol)?
            {
                kept.push(wire);
                reseamed = true;
            } else {
                partial = true;
            }
        }
        if whole || partial || reseamed {
            touched.push(Touched {
                face: face.clone(),
                kept,
                whole,
                partial,
                outer,
                reseamed,
            });
        } else {
            untouched.push(face.clone());
        }
    }

    // A neighbour that lost a whole ring is closed one of two ways, and the
    // neighbours' surfaces say which: where they meet in the wound's own
    // room the ring is replaced by the edge they meet along, and where they
    // do not meet at all it is simply dropped and the face grows over what
    // the feature stood in.
    let sides: Vec<Shape> = touched.iter().map(|t| t.face.clone()).collect();
    let recovers =
        touched.iter().any(|t| t.whole || t.reseamed) && wound_recovers(model, faces, &sides, tol)?;
    let mut rim_surgery: Vec<(Shape, Vec<Shape>)> = Vec::new(); // face, kept wires
    let mut interrupted: Vec<Shape> = Vec::new();
    for entry in touched {
        if entry.partial || recovers {
            interrupted.push(entry.face);
        } else {
            // Dropping the outer boundary would leave a face with nothing
            // to stand on. Replacing it, where the neighbours meet, is the
            // branch above.
            if entry.outer {
                ogeom_bail!(
                    Construction,
                    "removing these faces erases a neighbour's whole outer \
                     boundary; that face has nothing left to stand on"
                );
            }
            rim_surgery.push((entry.face, entry.kept));
        }
    }

    let mut history = History::new();
    for face in faces {
        history.delete(face);
    }

    let mut rebuilt: Vec<Shape> = untouched;
    for (face, kept_wires) in rim_surgery {
        let Some(data) = model.node(&face).and_then(|n| n.data().as_face()) else {
            ogeom_bail!(Construction, "a surviving face holds no face data");
        };
        let surface = data.surface;
        // The kept wires already carry pcurves on this surface.
        let built = ogeom_algo::make_face_on(model, surface, &kept_wires, tol)?.shape;
        let new_face = orient_like(&face, built);
        history.modify(&face, new_face.clone());
        // On a plane every coordinate reaches its extrema on the rim.
        // On a curved sheet the patch can bulge beyond the rim's box.
        let reach = if matches!(
            model.geometry().surface(surface),
            Some(SurfaceGeometry::Plane(_))
        ) {
            let mut bounds = ogeom_math::Aabb::EMPTY;
            for edge in explore(model, &face, Filter::OfType(ShapeType::Edge))? {
                if is_ring(&edge) {
                    bounds = bounds.union(&ogeom_algo::tight_bounds(model, &edge, tol)?);
                }
            }
            bounds.expanded(tol.confusion())
        } else {
            ogeom_algo::face_bounds(model, &new_face)?
        };
        grown.push(Growth {
            before: face,
            after: new_face.clone(),
            reach,
        });
        rebuilt.push(new_face);
    }

    if !interrupted.is_empty() {
        // A band closes from its own two sides. A feature of several faces
        // each bordering only one of the faces that must meet (a step, a
        // notch, a pocket open at an edge) closes by extension instead;
        // where that does not close it either, the band's refusal stands.
        let band = match close_wound(model, faces, &interrupted, &removed, &users, &is_ring, tol) {
            Ok(band) => band,
            // Halves of one face left on either side of the wound (a
            // slot across a top) close as one face, tried only where
            // closing them apart does not.
            // Where neither closes, the refusal names both reasons.
            Err(refused) => {
                let extended =
                    close_by_extension(model, faces, &interrupted, &users, &is_ring, false, tol)
                        .or_else(|_| {
                            close_by_extension(
                                model,
                                faces,
                                &interrupted,
                                &users,
                                &is_ring,
                                true,
                                tol,
                            )
                        });
                match (extended, refused) {
                    (Ok(band), _) => band,
                    (
                        Err(ogeom_core::OgeomError::Construction(by_extension)),
                        ogeom_core::OgeomError::Construction(as_band),
                    ) => ogeom_bail!(
                        Construction,
                        "{as_band}; closing it by extension: {by_extension}"
                    ),
                    (Err(_), refused) => return Err(refused),
                }
            }
        };
        for (old, new) in band {
            history.modify(&old, new.clone());
            // Faces closed as one come back as one face, once.
            if !rebuilt.iter().any(|f| f.is_same(&new)) {
                rebuilt.push(new);
            }
        }
    }

    let sewn = sew(model, &rebuilt, tol)?;
    let [shell] = sewn.shells.as_slice() else {
        ogeom_bail!(
            Construction,
            "closing the wound left {} shells where one solid's worth was \
             expected; the removal disconnected the boundary",
            sewn.shells.len()
        );
    };
    if !ogeom_algo::is_shell_closed(model, shell)? {
        ogeom_bail!(
            Construction,
            "the boundary does not close after removal; the wound needs a \
             closure this operation does not construct yet"
        );
    }
    let built = make_solid(model, std::slice::from_ref(shell))?;
    // Sewing rebuilds every face it joins: the faces trace on to the ones
    // the solid holds.
    let mut solid_history = history.then(&sewn.history);
    for patch in grown {
        let [image] = solid_history.trace(&patch.after) else {
            ogeom_bail!(Construction, "a filled face no longer has a single image");
        };
        patch.after = image.clone();
    }
    solid_history.modify(solid, built.shape.clone());
    Ok(Built::new(built.shape, solid_history))
}

/// A wire of `face` whose every rim run stands between two pieces of the
/// face's own seam, rewritten without the rim: each chain of seam pieces
/// the rim runs part becomes one seam edge over the pieces' whole span.
///
/// A feature on a closed surface's seam (a hole or a boss across a drum's
/// join) leaves its rim in the face's outer wire rather than as an inner
/// loop of its own: the seam was cut where the rim crosses it, and the rim
/// arcs stand between the pieces. Dropping the arcs and joining the pieces
/// is the inner loop's closure. The joined edge keeps the pieces' own
/// curve and seam pcurves over the range from the lowest piece's start to
/// the highest's end, so the seam is the line it was, and the face grows
/// over the wound on its own surface.
///
/// `None` where any rim run has an edge either side that is not a seam
/// piece of this face, or the two pieces either side run opposite ways,
/// or the pieces do not carry one curve and one pair of seam pcurves on
/// the face's surface, equal as values, the curve a line or a circle and
/// the pcurves lines, or a joined edge would not stand in the wire once
/// each way, or the spliced edges do not meet end to end: such a wire
/// stays interrupted.
fn close_over_seam(
    model: &mut Model,
    face: &Shape,
    wires: &[Shape],
    edges: &[Shape],
    is_ring: &dyn Fn(&Shape) -> bool,
    tol: Tolerances,
) -> OgeomResult<Option<Shape>> {
    use ogeom_topo::{EdgeData, EdgeRepr};
    let Some(surface) = model
        .node(face)
        .and_then(|n| n.data().as_face())
        .map(|d| d.surface)
    else {
        ogeom_bail!(Dangling, "face is not in this model");
    };
    // The face's seam edges: walked twice by the face, once each way.
    let mut walks: FastMap<TShapeId, Vec<ogeom_topo::Orientation>> = FastMap::default();
    for wire in wires {
        for edge in model.ordered_children_of(wire)? {
            walks
                .entry(edge.node())
                .or_default()
                .push(edge.orientation());
        }
    }
    let is_seam = |edge: &Shape| {
        walks
            .get(&edge.node())
            .is_some_and(|w| w.len() == 2 && w[0] != w[1])
    };

    // Each rim run's two neighbours join; a chain of joins is one edge.
    let n = edges.len();
    let mut join: FastMap<TShapeId, TShapeId> = FastMap::default();
    let root = |join: &FastMap<TShapeId, TShapeId>, mut at: TShapeId| {
        while let Some(&up) = join.get(&at) {
            at = up;
        }
        at
    };
    for i in 0..n {
        let before = &edges[(i + n - 1) % n];
        if !is_ring(&edges[i]) || is_ring(before) {
            continue;
        }
        let mut j = i;
        while is_ring(&edges[j % n]) {
            j += 1;
        }
        let after = &edges[j % n];
        if !is_seam(before)
            || !is_seam(after)
            || before.node() == after.node()
            || before.orientation() != after.orientation()
        {
            return Ok(None);
        }
        let (a, b) = (root(&join, before.node()), root(&join, after.node()));
        if a != b {
            join.insert(a, b);
        }
    }

    // One edge per chain: the pieces' curve and seam pcurves over their
    // whole span, its ends the outermost pieces' outer vertices.
    let mut chains: FastMap<TShapeId, Vec<Shape>> = FastMap::default();
    for edge in edges {
        if is_ring(edge) || !is_seam(edge) {
            continue;
        }
        let key = root(&join, edge.node());
        let chain = chains.entry(key).or_default();
        if !chain.iter().any(|e| e.node() == edge.node()) {
            chain.push(edge.clone());
        }
    }
    let mut joined: FastMap<TShapeId, Shape> = FastMap::default();
    for (key, pieces) in &chains {
        if pieces.len() < 2 {
            continue;
        }
        let datas: Vec<EdgeData> = pieces
            .iter()
            .map(|e| {
                model
                    .node(e)
                    .and_then(|nd| nd.data().as_edge())
                    .cloned()
                    .ok_or_else(|| ogeom_err!(Dangling, "edge is not in this model"))
            })
            .collect::<OgeomResult<_>>()?;
        let first = &datas[0];
        let (
            Some(EdgeRepr::Curve3d {
                curve, location, ..
            }),
            Some(EdgeRepr::Seam {
                forward,
                reversed,
                surface: on,
                location: placed,
                ..
            }),
        ) = (first.curve3d(), first.pcurve_on(surface))
        else {
            return Ok(None);
        };
        // Only a seam whose curve is a line or a circle, its pcurves lines:
        // there the curve and the pcurves agree at every parameter, the gap
        // between the pieces included, by their closed forms. Any other
        // seam's agreement is known only over the pieces' own ranges.
        let geometry = model.geometry();
        let closed_form = matches!(
            geometry.curve(*curve),
            Some(Curve::Line(_) | Curve::Circle(_))
        ) && [forward, reversed].iter().all(|id| {
            matches!(
                geometry.pcurve(**id),
                Some(ogeom_geom::PlanarCurve::Line(_))
            )
        });
        if *on != surface || !closed_form {
            return Ok(None);
        }
        // Every piece on the same curve and the same seam pcurves, equal
        // as values if not as entries, its ranges increasing: then the
        // span is one range of each, the parameters agreeing exactly.
        let (mut low, mut high) = (f64::INFINITY, f64::NEG_INFINITY);
        let (mut seam_low, mut seam_high) = (f64::INFINITY, f64::NEG_INFINITY);
        let (mut start, mut end) = (None, None);
        let mut widest = first.tolerance;
        for (piece, data) in pieces.iter().zip(&datas) {
            let (
                Some(EdgeRepr::Curve3d {
                    curve: c,
                    location: l,
                    range,
                }),
                Some(EdgeRepr::Seam {
                    forward: f,
                    reversed: r,
                    location: pl,
                    range: seam,
                    ..
                }),
            ) = (data.curve3d(), data.pcurve_on(surface))
            else {
                return Ok(None);
            };
            let geometry = model.geometry();
            let same = l == location
                && pl == placed
                && geometry.curve(*c) == geometry.curve(*curve)
                && geometry.pcurve(*f) == geometry.pcurve(*forward)
                && geometry.pcurve(*r) == geometry.pcurve(*reversed);
            if !same {
                return Ok(None);
            }
            if range.0 >= range.1 || seam.0 >= seam.1 || data.degenerate {
                return Ok(None);
            }
            let bounds = model.children_of(&piece.oriented(ogeom_topo::Orientation::Forward))?;
            let (Some(from), Some(to)) = (bounds.first(), bounds.last()) else {
                return Ok(None);
            };
            if range.0 < low {
                low = range.0;
                start = Some(from.clone());
            }
            if range.1 > high {
                high = range.1;
                end = Some(to.clone());
            }
            seam_low = seam_low.min(seam.0);
            seam_high = seam_high.max(seam.1);
            widest = widest.widen(data.tolerance);
        }
        let (Some(start), Some(end)) = (start, end) else {
            return Ok(None);
        };
        let mut data = EdgeData::on_curve_in(*curve, location.clone(), (low, high), tol);
        data.add(EdgeRepr::Seam {
            forward: *forward,
            reversed: *reversed,
            surface,
            location: placed.clone(),
            range: (seam_low, seam_high),
        });
        data.tolerance = widest;
        data.assert_same_parameter(datas.iter().all(EdgeData::same_parameter));
        let edge = model.add_edge(data, &[start, end])?;
        joined.insert(*key, edge);
    }

    // The wire spliced in its own order: rim runs out, each chain's pieces
    // one occurrence of its edge, walked the way the pieces were.
    let kept: Vec<&Shape> = edges.iter().filter(|e| !is_ring(e)).collect();
    let chain_of = |edge: &Shape| {
        is_seam(edge)
            .then(|| root(&join, edge.node()))
            .filter(|key| joined.contains_key(key))
    };
    let m = kept.len();
    let Some(begin) = (0..m).find(|&i| {
        let here = chain_of(kept[i]);
        here.is_none()
            || here != chain_of(kept[(i + m - 1) % m])
            || kept[i].orientation() != kept[(i + m - 1) % m].orientation()
    }) else {
        return Ok(None);
    };
    let mut spliced: Vec<Shape> = Vec::new();
    let mut last: Option<(TShapeId, ogeom_topo::Orientation)> = None;
    for step in 0..m {
        let edge = kept[(begin + step) % m];
        match chain_of(edge) {
            Some(key) => {
                if last != Some((key, edge.orientation())) {
                    spliced.push(joined[&key].oriented(edge.orientation()));
                }
                last = Some((key, edge.orientation()));
            }
            None => {
                spliced.push(edge.clone());
                last = None;
            }
        }
    }
    // Each joined edge stands in the wire once each way, as the seam it
    // was: a chain walked more often than that (a kept feature touching
    // the removed one along the seam) or only one way is not the seam
    // closed over, and stays interrupted.
    for edge in joined.values() {
        let walked: Vec<ogeom_topo::Orientation> = spliced
            .iter()
            .filter(|e| e.node() == edge.node())
            .map(Shape::orientation)
            .collect();
        let [one, other] = walked.as_slice() else {
            return Ok(None);
        };
        if one == other {
            return Ok(None);
        }
    }
    Ok(ogeom_algo::make_wire(model, &spliced, tol)
        .ok()
        .map(|built| built.shape))
}

/// A face's surface, carried into space by the face's own placement.
fn placed_surface(model: &Model, face: &Shape, tol: Tolerances) -> OgeomResult<SurfaceGeometry> {
    let placement = face.transform(model.datums())?;
    let Some(data) = model.node(face).and_then(|n| n.data().as_face().cloned()) else {
        ogeom_bail!(Construction, "a band face holds no face data");
    };
    let Some(surface) = model.geometry().surface(data.surface) else {
        ogeom_bail!(Construction, "a band face's surface is not in this model");
    };
    surface.clone().transformed(&placement, tol)
}

/// Whether the wound's neighbours meet each other where it sat.
///
/// A whole ring taken out of a neighbour is two different wounds, and only
/// the neighbours' own surfaces tell them apart. A bore's wall leaves its
/// two mouths as whole inner wires, and the faces holding them (a block's
/// top and bottom) never meet: dropping the wires is the closure, and the
/// block comes back whole. A rim blend leaves a whole ring too (the
/// annulus a mouth fillet takes out of the top, the circle a boss's seat
/// takes out of the wall), but there the cap and the wall meet along the
/// very circle the blend replaced, and dropping would leave the boundary
/// open where that circle belongs.
///
/// Meeting *somewhere* is not enough: two faces of any solid meet if their
/// surfaces are carried far enough, and a bore through a wedge would
/// recover the line where the wedge closes. The meeting must stand in the
/// wound's own room (the removed faces' bounds), which is where the edge
/// the feature replaced stood, or every ring edge of both faces must open
/// onto it ([`opens_onto`]).
fn wound_recovers(
    model: &Model,
    removed_faces: &[Shape],
    candidates: &[Shape],
    tol: Tolerances,
) -> OgeomResult<bool> {
    let mut room = ogeom_math::Aabb::default();
    for face in removed_faces {
        room = room.union(&ogeom_algo::shape_bounds(model, face, tol)?);
    }
    let room = room.expanded(tol.confusion() * 1e3);
    let Some(centre) = room.centre() else {
        return Ok(false);
    };
    let mut removed_edges: FastSet<TShapeId> = FastSet::default();
    for face in removed_faces {
        for edge in explore(model, face, Filter::OfType(ShapeType::Edge))? {
            removed_edges.insert(edge.node());
        }
    }
    for (i, first) in candidates.iter().enumerate() {
        let sa = placed_surface(model, first, tol)?;
        for second in &candidates[i + 1..] {
            let sb = placed_surface(model, second, tol)?;
            let Ok(SurfaceIntersection::Along(sections)) =
                intersect_surfaces(&sa, &sb, IntersectOptions::for_tolerances(tol), tol)
            else {
                continue;
            };
            for section in sections {
                let foot = ogeom_algo::project_on_curve(&section.curve, centre, 64, tol)?;
                if room.contains(foot.point)
                    || opens_onto(model, &section.curve, [first, second], &removed_edges, tol)?
                {
                    return Ok(true);
                }
            }
        }
    }
    Ok(false)
}

/// How many points each ring edge is read at in [`opens_onto`].
const RING_READS: u32 = 8;

/// The part of the way from a ring point to its foot on the curve that
/// [`opens_onto`] steps: short, so the step stays beside the ring and does
/// not reach past a thin stretch of the face's material beyond it.
const STEP_FRACTION: f64 = 16.0;

/// Whether every ring edge of both `sides` faces the wound toward `curve`.
///
/// The room's box is the world's, and a curve the removed faces stand
/// round need not lie in it: a round on a rim leaning off the world's axes
/// sits inside a box the sharp circle leaves, and the box's centre lies on
/// the axis, as near one point of the circle as any other. What does not
/// depend on the frame is the face itself: where the sides meet along the
/// edge the removed faces replaced, the stretch of each side's surface
/// between its ring edge and that edge is what the feature took away, and
/// lies off the face. A curve the sides meet along elsewhere (the line a
/// wedge closes on, past a bore through it) has some ring point whose
/// stretch toward it crosses the face's own material.
///
/// Each ring edge is read at a few points; a point a short step from each
/// toward its foot on `curve`, carried onto the side's surface, must not
/// be in the side, and at least one must be off it. A point the curve
/// passes through, or a step read as on the boundary, says nothing either
/// way.
fn opens_onto(
    model: &Model,
    curve: &Curve,
    sides: [&Shape; 2],
    removed_edges: &FastSet<TShapeId>,
    tol: Tolerances,
) -> OgeomResult<bool> {
    let mut read = false;
    for side in sides {
        let surface = placed_surface(model, side, tol)?;
        for edge in explore(model, side, Filter::OfType(ShapeType::Edge))? {
            if !removed_edges.contains(&edge.node()) {
                continue;
            }
            let Some((ring, (lo, hi))) = ogeom_algo::placed_edge_curve(model, &edge, tol)? else {
                return Ok(false);
            };
            for k in 0..RING_READS {
                let t = lo + (hi - lo) * (f64::from(k) + 0.5) / f64::from(RING_READS);
                let at = ring.point_at(t, tol)?;
                let foot = ogeom_algo::project_on_curve(curve, at, 64, tol)?.point;
                if at.distance(foot) <= tol.confusion() * 1e3 {
                    continue;
                }
                let step = (foot - at) / STEP_FRACTION;
                let on = ogeom_algo::project_on_surface(&surface, at + step, 16, tol)?.point;
                // The boundary is drawn finely enough that its uncertain
                // band stays well inside the step.
                let coarse = ogeom_mesh::Deflection::default();
                let fine = ogeom_mesh::Deflection {
                    chord: coarse.chord.min(step.magnitude() / 4.0),
                    ..coarse
                };
                match ogeom_algo::classify_on_face(model, side, on, fine, tol)? {
                    ogeom_algo::Containment::In => return Ok(false),
                    ogeom_algo::Containment::Out => read = true,
                    ogeom_algo::Containment::On => {}
                }
            }
        }
    }
    Ok(read)
}

/// One crease the wound recovers: the edge a removed band replaced, from
/// its two side faces' own surfaces.
struct Crease {
    /// The side faces, by node, in a fixed order.
    sides: [Shape; 2],
    /// The recovered curve, the branch nearest the removed faces.
    curve: Curve,
    /// The removed faces' extent along the curve, unwrapped about the
    /// anchor on a periodic curve.
    extent: (f64, f64),
    /// The parameter nearest the removed faces' centre: what a periodic
    /// curve's parameters are unwrapped about, so a band straddling the
    /// curve's seam reads as one run and not its complement.
    anchor: f64,
}

/// A periodic curve's parameter brought within half a period of `about`;
/// any other curve's parameter as it is.
fn unwrapped(curve: &Curve, t: f64, about: f64) -> f64 {
    if !curve.is_periodic() {
        return t;
    }
    let (lo, hi) = curve.domain();
    let period = hi - lo;
    if period <= 0.0 {
        return t;
    }
    about + (t - about + period / 2.0).rem_euclid(period) - period / 2.0
}

/// Close a wound: each removed band's two side faces re-intersected into
/// the crease it replaced, the creases' ends placed where they pierce the
/// other interrupted faces (or one another's sides, which is where two
/// bands meeting at a corner share their corner), every dangling edge
/// extended along its own curve to the corner standing on it, and every
/// interrupted face rebuilt with the creases it borders.
///
/// A band's sides are the two survivors it shares the most ring length
/// with. A wedge's cap named alongside its band shares the band's sides
/// and folds into the same crease. A crease's ends are the nearest
/// piercings just past the removed faces' own extent along it, so a
/// survivor the curve merely runs through far away is not mistaken for an
/// end. Corners are one vertex wherever two creases place them within
/// tolerance of each other.
#[allow(clippy::too_many_lines, reason = "one wound, one narrative")]
fn close_wound(
    model: &mut Model,
    removed_faces: &[Shape],
    interrupted: &[Shape],
    removed: &FastSet<TShapeId>,
    users: &FastMap<TShapeId, Vec<Shape>>,
    is_ring: &dyn Fn(&Shape) -> bool,
    tol: Tolerances,
) -> OgeomResult<Vec<(Shape, Shape)>> {
    let surface_of = |model: &Model, face: &Shape| placed_surface(model, face, tol);
    let vertices_of = |model: &Model, face: &Shape| -> OgeomResult<Vec<Point>> {
        let mut out = Vec::new();
        for vertex in explore(model, face, Filter::OfType(ShapeType::Vertex))? {
            let placement = vertex.transform(model.datums())?;
            if let Some(d) = model.node(&vertex).and_then(|nd| nd.data().as_vertex()) {
                out.push(placement.apply(d.point));
            }
        }
        Ok(out)
    };
    let interrupted_by_node: FastMap<TShapeId, Shape> =
        interrupted.iter().map(|f| (f.node(), f.clone())).collect();

    // Each removed face's sides: the two interrupted survivors it shares
    // the most ring length with. Creases are keyed by the side pair. A
    // removed face with fewer than two such neighbours (a wedge's cap
    // standing against another blend's band, bordering one wall and two
    // removed faces) joins the crease of a removed neighbour it shares an
    // edge with, once that neighbour has one.
    let mut creases: Vec<(TShapeId, TShapeId, [Shape; 2], Vec<Point>)> = Vec::new();
    let mut crease_of: FastMap<TShapeId, usize> = FastMap::default();
    let mut leftovers: Vec<Shape> = Vec::new();
    for face in removed_faces {
        let mut shared: FastMap<TShapeId, f64> = FastMap::default();
        for edge in explore(model, face, Filter::OfType(ShapeType::Edge))? {
            if !is_ring(&edge) {
                continue;
            }
            let length = edge_length(model, &edge, tol)?;
            for user in users.get(&edge.node()).into_iter().flatten() {
                if !removed.contains(&user.node()) && interrupted_by_node.contains_key(&user.node())
                {
                    *shared.entry(user.node()).or_default() += length;
                }
            }
        }
        let mut ranked: Vec<(TShapeId, f64)> = shared.into_iter().collect();
        ranked.sort_by(|a, b| b.1.total_cmp(&a.1).then(a.0.index().cmp(&b.0.index())));
        let [(a, _), (b, _), ..] = ranked.as_slice() else {
            leftovers.push(face.clone());
            continue;
        };
        let (lo, hi) = if a.index() <= b.index() {
            (*a, *b)
        } else {
            (*b, *a)
        };
        let points = vertices_of(model, face)?;
        let index = match creases.iter().position(|c| c.0 == lo && c.1 == hi) {
            Some(i) => {
                creases[i].3.extend(points);
                i
            }
            None => {
                creases.push((
                    lo,
                    hi,
                    [
                        interrupted_by_node[&lo].clone(),
                        interrupted_by_node[&hi].clone(),
                    ],
                    points,
                ));
                creases.len() - 1
            }
        };
        crease_of.insert(face.node(), index);
    }
    for face in leftovers {
        let mut joined = None;
        for edge in explore(model, &face, Filter::OfType(ShapeType::Edge))? {
            for user in users.get(&edge.node()).into_iter().flatten() {
                if let Some(&index) = crease_of.get(&user.node()) {
                    joined = Some(index);
                }
            }
        }
        let Some(index) = joined else {
            ogeom_bail!(
                Construction,
                "a removed face shares ring edges with fewer than two \
                 interrupted neighbours and borders no removed face with a \
                 crease; closing it needs a neighbour to meet itself, which \
                 is not constructed yet"
            );
        };
        let points = vertices_of(model, &face)?;
        creases[index].3.extend(points);
    }

    // The recovered curve of each crease, and the removed faces' extent on it.
    let mut recovered: Vec<Crease> = Vec::new();
    for (_, _, sides, points) in creases {
        let sa = surface_of(model, &sides[0])?;
        let sb = surface_of(model, &sides[1])?;
        let meeting = intersect_surfaces(&sa, &sb, IntersectOptions::for_tolerances(tol), tol)?;
        let SurfaceIntersection::Along(sections) = meeting else {
            ogeom_bail!(
                Construction,
                "the band's side surfaces do not meet along a curve; the edge \
                 the feature replaced cannot be recovered from them"
            );
        };
        let anchor = {
            let mut sum = ogeom_math::Vector::ZERO;
            for p in &points {
                sum += p.to_vector();
            }
            #[allow(clippy::cast_precision_loss)]
            let n = points.len().max(1) as f64;
            Point::ORIGIN + sum * (1.0 / n)
        };
        let section = sections
            .into_iter()
            .min_by(|p, q| {
                nearest_distance(&p.curve, anchor, tol)
                    .total_cmp(&nearest_distance(&q.curve, anchor, tol))
            })
            .ok_or_else(|| ogeom_err!(Construction, "the side surfaces meet along no branch"))?;
        let curve = section.curve;
        let anchor = parameter_near(&curve, anchor, tol)?;
        let mut extent = (f64::INFINITY, f64::NEG_INFINITY);
        for p in &points {
            let t = unwrapped(&curve, parameter_near(&curve, *p, tol)?, anchor);
            extent = (extent.0.min(t), extent.1.max(t));
        }
        recovered.push(Crease {
            sides,
            curve,
            extent,
            anchor,
        });
    }

    // Corners: where each crease pierces an interrupted face that is not
    // one of its sides, the nearest piercing past each end of its extent.
    // A shared corner is one vertex.
    let mut corner_vertices: Vec<(Point, Shape)> = Vec::new();
    let mut vertex_at = |model: &mut Model, p: Point| -> Shape {
        if let Some((_, v)) = corner_vertices
            .iter()
            .find(|(q, _)| q.distance(p) <= tol.confusion() * 1e3)
        {
            return v.clone();
        }
        let v = make_vertex(model, p).shape;
        corner_vertices.push((p, v.clone()));
        v
    };
    let mut new_edges: Vec<(Shape, [TShapeId; 2])> = Vec::new(); // edge, its sides
    let mut corners: Vec<Shape> = Vec::new();
    for (index, crease) in recovered.iter().enumerate() {
        let mut piercings: Vec<(f64, Point)> = Vec::new();
        for face in interrupted {
            if crease.sides.iter().any(|s| s.node() == face.node()) {
                continue;
            }
            let se = surface_of(model, face)?;
            let hit = intersect_curve_surface(
                &crease.curve,
                &se,
                CurveSurfaceOptions::for_tolerances(tol),
                tol,
            )?;
            for c in &hit.crossings {
                piercings.push((unwrapped(&crease.curve, c.on_curve, crease.anchor), c.point));
            }
        }
        // A tangent junction: two bands of one chain meeting flush (a
        // stadium's straight run into its semicircular end) share the
        // cross-section edge where they meet, and their creases touch
        // there without either piercing the other's side. A wall the
        // crease merely grazes yields no piercing, and a touch found as a
        // closest approach sits anywhere in a valley the width of the
        // slop. The shared edge says exactly where: the cross-section
        // stands in the plane normal to the rim at the junction, so the
        // junction is the foot of that edge on either crease: a
        // transversal projection, exact to the last bit. Taken only where
        // the two creases are tangent there. Bands meeting at a corner
        // place theirs by piercing.
        for face in removed_faces {
            if crease_of.get(&face.node()) != Some(&index) {
                continue;
            }
            for edge in explore(model, face, Filter::OfType(ShapeType::Edge))? {
                let Some(other) = users
                    .get(&edge.node())
                    .into_iter()
                    .flatten()
                    .filter(|user| user.node() != face.node())
                    .filter_map(|user| crease_of.get(&user.node()).copied())
                    .find(|&other| other != index)
                else {
                    continue;
                };
                let samples = sample_edge(model, &edge, tol)?;
                let Some(&middle) = samples.get(samples.len() / 2) else {
                    continue;
                };
                let here = ogeom_algo::project_on_curve(&crease.curve, middle, 64, tol)?;
                let there = ogeom_algo::project_on_curve(&recovered[other].curve, middle, 64, tol)?;
                if here.point.distance(there.point) > tol.confusion() * 1e3 {
                    continue;
                }
                let ta = crease.curve.d1_at(here.parameter, tol)?;
                let tb = recovered[other].curve.d1_at(there.parameter, tol)?;
                if ta.cross(tb).magnitude() > ta.magnitude() * tb.magnitude() * 1e-3 {
                    continue;
                }
                piercings.push((
                    unwrapped(&crease.curve, here.parameter, crease.anchor),
                    here.point,
                ));
            }
        }
        let slack = tol.parametric().max(1e-6);
        let below = piercings
            .iter()
            .filter(|(t, _)| *t <= crease.extent.0 + slack)
            .max_by(|a, b| a.0.total_cmp(&b.0));
        let above = piercings
            .iter()
            .filter(|(t, _)| *t >= crease.extent.1 - slack)
            .min_by(|a, b| a.0.total_cmp(&b.0));
        match (below, above) {
            (None, None) if piercings.is_empty() => {
                // No ends: the band wraps, and the recovered edge closes on
                // itself.
                let (edges, cut) = wrap_round(
                    model,
                    &crease.curve,
                    &crease.sides,
                    is_ring,
                    &mut vertex_at,
                    tol,
                )?;
                for edge in edges {
                    new_edges.push((edge, [crease.sides[0].node(), crease.sides[1].node()]));
                }
                corners.extend(cut);
            }
            (Some(&(t0, p0)), Some(&(t1, p1))) => {
                let v0 = vertex_at(model, p0);
                let v1 = vertex_at(model, p1);
                // Unwrapped about the anchor, a window can start before a
                // periodic curve's domain. Slid by whole turns to start
                // inside it, it is the same run, and may end a turn past
                // the end as any run across the seam does.
                let window = if crease.curve.is_periodic() {
                    let (lo, hi) = crease.curve.domain();
                    let turns = ((t0 - lo) / (hi - lo)).floor() * (hi - lo);
                    (t0 - turns, t1 - turns)
                } else {
                    (t0, t1)
                };
                let edge =
                    make_edge_between(model, crease.curve.clone(), window, &v0, &v1, tol)?.shape;
                corners.push(v0);
                corners.push(v1);
                new_edges.push((edge, [crease.sides[0].node(), crease.sides[1].node()]));
            }
            _ => ogeom_bail!(
                Construction,
                "an end face's surface never meets the recovered edge; the \
                 corner cannot be placed"
            ),
        }
    }

    let mut out = Vec::new();
    let mut extended: FastMap<TShapeId, Shape> = FastMap::default();
    for face in interrupted {
        let rims: Vec<Shape> = explore(model, face, Filter::OfType(ShapeType::Edge))?
            .into_iter()
            .filter(|e| is_ring(e))
            .collect();
        let borders: Vec<Shape> = new_edges
            .iter()
            .filter(|(_, sides)| sides.contains(&face.node()))
            .map(|(e, _)| e.clone())
            .collect();
        let new_face = rebuild_interrupted(
            model,
            face,
            &[],
            &rims,
            &borders,
            &corners,
            &mut extended,
            tol,
        )?;
        out.push((face.clone(), new_face));
    }
    Ok(out)
}

/// A curve the wound took whole, closed on itself: a periodic curve no
/// other face stops, cut where a side's dangling boundary reaches it.
///
/// It closes, but not always as one edge. A chart's seam reaches the
/// recovered curve too: a cylinder wall's wire runs up its seam, round the
/// rim and back down, and a closed edge carrying a vertex of its own leaves
/// that wire two chains that never meet. So each side's own dangling
/// boundary names a corner where it reaches the curve, the curve is cut
/// there, and the dangling edge then extends to it like any other. The
/// edges are returned with the vertices they were cut at.
fn wrap_round(
    model: &mut Model,
    curve: &Curve,
    sides: &[Shape; 2],
    is_ring: &dyn Fn(&Shape) -> bool,
    vertex_at: &mut dyn FnMut(&mut Model, Point) -> Shape,
    tol: Tolerances,
) -> OgeomResult<(Vec<Shape>, Vec<Shape>)> {
    let (lo, hi) = curve.domain();
    // A closed curve that is not periodic (a clamped spline through its own
    // start, as the intersection of two cylinders is fitted) wraps as well:
    // it is cut at its chart's start below, so every edge stands inside
    // its domain and the last ends where the first begins.
    if !curve.is_periodic()
        && curve.point_at(lo, tol)?.distance(curve.point_at(hi, tol)?) > tol.confusion()
    {
        ogeom_bail!(
            Construction,
            "a wrapping band recovered an open curve; the closure is \
             not constructible from it"
        );
    }
    let period = hi - lo;
    let stops: Vec<f64> = reaches(model, curve, sides, is_ring, tol)?
        .into_iter()
        .map(|t| lo + (t - lo).rem_euclid(period))
        .collect();
    // Re-anchored at the first corner, so the whole turn stands
    // inside the curve's own domain: a rim written from a corner
    // right round to itself would otherwise end a turn past the
    // end of it. One corner then leaves the rim one closed edge,
    // which is the shape it had before the feature was cut,
    // and the shape the exact volume integrator reads as a disc.
    let (curve, stops) = match (&curve, stops.first().copied()) {
        (Curve::Circle(circle), Some(first)) => {
            let at = curve.point_at(first, tol)?;
            let held = circle.circle();
            let anchored = ogeom_geom::CircleCurve::new(ogeom_math::Circle::new(
                ogeom_math::Frame::new(
                    held.centre(),
                    held.frame().z(),
                    ogeom_math::Direction::new(at - held.centre(), tol)?,
                    tol,
                )?,
                held.radius(),
                tol,
            )?);
            let mut anchored = Curve::Circle(anchored);
            // The same circle, and the same way round it: the
            // re-anchoring moves where the parameter starts and
            // must not turn the rim over.
            if anchored.d1_at(0.0, tol)?.dot(curve.d1_at(first, tol)?) < 0.0 {
                anchored = ogeom_geom::Reversible::reversed(&anchored);
            }
            let shifted = stops
                .iter()
                .map(|t| (t - first).rem_euclid(period))
                .collect::<Vec<f64>>();
            (anchored, shifted)
        }
        // A rim that is not a circle cannot be re-anchored, so
        // it is cut at the chart's start as well and the turn
        // stays inside the domain in pieces instead.
        _ => {
            let mut kept = stops;
            kept.push(lo);
            (curve.clone(), kept)
        }
    };
    let mut cuts = stops;
    cuts.sort_by(f64::total_cmp);
    cuts.dedup_by(|a, b| (*a - *b).abs() <= tol.parametric().max(1e-9));
    if cuts.is_empty() {
        cuts.push(lo);
    }
    let mut cut: Vec<Shape> = Vec::with_capacity(cuts.len());
    let mut edges: Vec<Shape> = Vec::with_capacity(cuts.len());
    for t in &cuts {
        let at = curve.point_at(*t, tol)?;
        cut.push(vertex_at(model, at));
    }
    for (index, t) in cuts.iter().enumerate() {
        let next = if index + 1 == cuts.len() {
            cuts[0] + period
        } else {
            cuts[index + 1]
        };
        let edge = make_edge_between(
            model,
            curve.clone(),
            (*t, next),
            &cut[index],
            &cut[(index + 1) % cuts.len()],
            tol,
        )?
        .shape;
        edges.push(edge);
    }
    Ok((edges, cut))
}

/// Where the sides' surviving edges that dangle at the wound's rim reach
/// `curve`: each such edge's own curve (a segment's whole line) followed to
/// its closest approach, from the dangling end, kept where the two meet.
/// The parameters are `curve`'s, as projection gives them. An edge lying
/// along `curve` reaches it at its own dangling end.
fn reaches(
    model: &Model,
    curve: &Curve,
    sides: &[Shape],
    is_ring: &dyn Fn(&Shape) -> bool,
    tol: Tolerances,
) -> OgeomResult<Vec<f64>> {
    let mut stops: Vec<f64> = Vec::new();
    for side in sides {
        let mut rim_vertices: FastSet<TShapeId> = FastSet::default();
        for edge in explore(model, side, Filter::OfType(ShapeType::Edge))? {
            if is_ring(&edge) {
                for v in model.ordered_children_of(&edge)? {
                    rim_vertices.insert(v.node());
                }
            }
        }
        for edge in explore(model, side, Filter::OfType(ShapeType::Edge))? {
            if is_ring(&edge) {
                continue;
            }
            let free: Vec<Point> = model
                .ordered_children_of(&edge)?
                .iter()
                .filter(|v| rim_vertices.contains(&v.node()))
                .filter_map(|v| {
                    model
                        .node(v)
                        .and_then(|n| n.data().as_vertex())
                        .map(|d| d.point)
                })
                .collect();
            if free.is_empty() {
                continue;
            }
            let Some(geometry) = edge_geometry(model, &edge, tol)? else {
                continue;
            };
            for start in free {
                // The two curves' closest approach, from the
                // dangling end: each in turn answers where the
                // other's nearest point is, and an edge that
                // genuinely reaches the curve settles on it.
                let mut point = start;
                for _ in 0..8 {
                    let on_curve = ogeom_algo::project_on_curve(curve, point, 64, tol)?;
                    let t = parameter_near(&geometry, on_curve.point, tol)?;
                    // A segment's own curve is its whole line, as
                    // `corner_on_edge` reads it: a seam cut short of the
                    // recovered circle reaches it along its line.
                    let on_edge = match &geometry {
                        Curve::Line(line) => {
                            let axis = line.axis();
                            axis.location + axis.direction.vector() * t
                        }
                        other => match other.point_at(t, tol) {
                            Ok(p) => p,
                            Err(_) => break,
                        },
                    };
                    if on_edge.distance(on_curve.point) <= tol.confusion() * 10.0 {
                        // Read back off `curve` from the edge's own point:
                        // in closed form on a line or a circle, where the
                        // projection's iterate stops a little short; by
                        // projection on any other curve, as before.
                        stops.push(parameter_near(curve, on_edge, tol)?);
                        break;
                    }
                    point = on_edge;
                }
            }
        }
    }
    Ok(stops)
}

/// Close a wound by extension alone: every pair of interrupted faces whose
/// surfaces meet along a curve through the wound's room closes the stretch
/// of that curve the wound took, between the nearest stops either side of
/// the room. A stop is where another interrupted face's surface pierces
/// the curve, or where an edge the two faces already share along it
/// dangles. Between two piercings the stretch is a new edge (a step's lost
/// crease, from the end face it leaves to the one it reaches). Against a
/// dangling end the other stop is the corner that edge extends to (a
/// notch's three edges, each run on to where the three faces meet, or a
/// pocket open at an edge, its rim's two halves joined across it). A
/// periodic curve with no stop at all is taken whole, closing on itself
/// (a rebate round a drum's rim, its cap and wall meeting again along the
/// rim's circle), cut where a side's seam reaches it.
///
/// With `merge`, interrupted faces on one surface, facing one way, are one
/// face (a slot across a top leaves the top in two halves on one plane):
/// they close as one, and come back as one face whose boundary runs
/// through all their surviving edges.
#[allow(clippy::too_many_lines, reason = "one wound, one narrative")]
fn close_by_extension(
    model: &mut Model,
    removed_faces: &[Shape],
    interrupted: &[Shape],
    users: &FastMap<TShapeId, Vec<Shape>>,
    is_ring: &dyn Fn(&Shape) -> bool,
    merge: bool,
    tol: Tolerances,
) -> OgeomResult<Vec<(Shape, Shape)>> {
    let mut room = ogeom_math::Aabb::default();
    for face in removed_faces {
        room = room.union(&ogeom_algo::shape_bounds(model, face, tol)?);
    }
    let room = room.expanded(tol.confusion() * 1e3);
    let Some(centre) = room.centre() else {
        ogeom_bail!(Construction, "the removed faces have no extent");
    };
    let near = tol.confusion() * 1e3;
    let point_of = |model: &Model, v: &Shape| -> OgeomResult<Point> {
        let placement = v.transform(model.datums())?;
        model
            .node(v)
            .and_then(|n| n.data().as_vertex())
            .map(|d| placement.apply(d.point))
            .ok_or_else(|| ogeom_err!(Construction, "a vertex holds no point"))
    };

    // Each interrupted face's representative: itself, or with `merge` the
    // first interrupted face on the same surface facing the same way.
    let mut rep: FastMap<TShapeId, Shape> = FastMap::default();
    for (i, face) in interrupted.iter().enumerate() {
        let mut found = face.clone();
        if merge {
            let surface = placed_surface(model, face, tol)?;
            let sense = if face.orientation() == ogeom_topo::Orientation::Reversed {
                -1.0
            } else {
                1.0
            };
            for earlier in &interrupted[..i] {
                let other = placed_surface(model, earlier, tol)?;
                let same = matches!(
                    intersect_surfaces(
                        &surface,
                        &other,
                        IntersectOptions::for_tolerances(tol),
                        tol
                    ),
                    Ok(SurfaceIntersection::Same)
                );
                if !same {
                    continue;
                }
                // The two faces' normals compared at one point of their
                // shared surface: the earlier face's own, read on this
                // face's chart.
                let (at, theirs) = ogeom_algo::face_normal(model, earlier, tol)?;
                let foot = ogeom_algo::project_on_surface(&surface, at, 16, tol)?;
                let (u, v) = foot.parameters;
                let ours = surface.normal_at(u, v, tol)?.vector() * sense;
                if theirs.dot(ours) > 0.0 {
                    found = rep[&earlier.node()].clone();
                    break;
                }
            }
        }
        rep.insert(face.node(), found);
    }
    let rep_of = |id: TShapeId| rep.get(&id).map_or(id, Shape::node);
    let leaders: Vec<Shape> = interrupted
        .iter()
        .filter(|f| rep_of(f.node()) == f.node())
        .cloned()
        .collect();

    // The ends the removal leaves dangling: each interrupted face's edges
    // that survive and reach a vertex the rim owned.
    let mut dangling: Vec<(Point, [TShapeId; 2], Shape)> = Vec::new();
    for face in interrupted {
        let mut rim_vertices: FastSet<TShapeId> = FastSet::default();
        for edge in explore(model, face, Filter::OfType(ShapeType::Edge))? {
            if is_ring(&edge) {
                for v in model.ordered_children_of(&edge)? {
                    rim_vertices.insert(v.node());
                }
            }
        }
        for edge in explore(model, face, Filter::OfType(ShapeType::Edge))? {
            if is_ring(&edge) {
                continue;
            }
            let faces_of: Vec<TShapeId> = users
                .get(&edge.node())
                .into_iter()
                .flatten()
                .map(Shape::node)
                .collect();
            let [a, b] = faces_of.as_slice() else {
                continue;
            };
            for v in model.ordered_children_of(&edge)? {
                if rim_vertices.contains(&v.node()) {
                    let p = point_of(model, &v)?;
                    if !dangling.iter().any(|(q, _, _)| q.distance(p) <= near) {
                        dangling.push((p, [rep_of(*a), rep_of(*b)], v.clone()));
                    }
                }
            }
        }
    }

    let mut corner_vertices: Vec<(Point, Shape)> = Vec::new();
    let mut vertex_at = |model: &mut Model, p: Point| -> Shape {
        if let Some((_, v)) = corner_vertices.iter().find(|(q, _)| q.distance(p) <= near) {
            return v.clone();
        }
        let v = make_vertex(model, p).shape;
        corner_vertices.push((p, v.clone()));
        v
    };
    let mut new_edges: Vec<(Shape, [TShapeId; 2])> = Vec::new();
    let mut corners: Vec<Shape> = Vec::new();
    // Surviving edges a recovered arc meets at their own ends.
    let mut met: Vec<Shape> = Vec::new();
    for (i, first) in leaders.iter().enumerate() {
        let sa = placed_surface(model, first, tol)?;
        for second in &leaders[i + 1..] {
            let sb = placed_surface(model, second, tol)?;
            let Ok(SurfaceIntersection::Along(sections)) =
                intersect_surfaces(&sa, &sb, IntersectOptions::for_tolerances(tol), tol)
            else {
                continue;
            };
            let pair = [first.node(), second.node()];
            for section in sections {
                let curve = section.curve;
                let foot = ogeom_algo::project_on_curve(&curve, centre, 64, tol)?;
                // The curve stands in the wound where its nearest point to
                // the wound's centre is in the room, or, closed, where it
                // carries this pair's own dangling ends, which stand on the
                // rim: a circle across a keyway bulges past the removed
                // faces' box, between ends that are in it.
                let mut ends_on_it = false;
                for (p, faces_of, _) in dangling.iter().filter(|_| curve.is_periodic()) {
                    if faces_of.contains(&pair[0])
                        && faces_of.contains(&pair[1])
                        && nearest_distance(&curve, *p, tol) <= near
                    {
                        ends_on_it = true;
                    }
                }
                if !room.contains(foot.point) && !ends_on_it {
                    continue;
                }
                let anchor = foot.parameter;
                // The stops along the curve: piercings by the other
                // interrupted faces, and this pair's dangling ends on it.
                let mut stops: Vec<(f64, Point, bool)> = Vec::new();
                for face in &leaders {
                    if pair.contains(&face.node()) {
                        continue;
                    }
                    let se = placed_surface(model, face, tol)?;
                    let hit = intersect_curve_surface(
                        &curve,
                        &se,
                        CurveSurfaceOptions::for_tolerances(tol),
                        tol,
                    )?;
                    for c in &hit.crossings {
                        stops.push((unwrapped(&curve, c.on_curve, anchor), c.point, false));
                    }
                }
                for (p, faces_of, _) in &dangling {
                    let shares = faces_of.contains(&pair[0]) && faces_of.contains(&pair[1]);
                    if !shares || nearest_distance(&curve, *p, tol) > near {
                        continue;
                    }
                    let t = unwrapped(&curve, parameter_near(&curve, *p, tol)?, anchor);
                    stops.push((t, *p, true));
                }
                let below = stops
                    .iter()
                    .filter(|s| s.0 < anchor)
                    .max_by(|a, b| a.0.total_cmp(&b.0))
                    .copied();
                let above = stops
                    .iter()
                    .filter(|s| s.0 > anchor)
                    .min_by(|a, b| a.0.total_cmp(&b.0))
                    .copied();
                let sides: Vec<Shape> = interrupted
                    .iter()
                    .filter(|f| pair.contains(&rep_of(f.node())))
                    .cloned()
                    .collect();
                let shared_by = |edge: &Shape| {
                    users.get(&edge.node()).is_some_and(|fs| {
                        fs.iter().any(|f| rep_of(f.node()) == pair[0])
                            && fs.iter().any(|f| rep_of(f.node()) == pair[1])
                    })
                };
                // The stops either side of the box's centre bound the
                // stretch the wound took only where no edge both faces keep
                // runs through its middle. Where one does, the centre fell
                // on what survived (two notches on one crease, joined
                // behind it), and that stretch is not the wound's.
                // Read only where it decides something: a closed curve
                // whose stops all dangle takes the stretches anyway. A
                // reading that fails is taken as not held, which leaves the
                // stretch as the centre chose it.
                let all_dangling = stops.len() >= 2 && stops.iter().all(|s| s.2);
                let round = curve.is_periodic() && all_dangling;
                let mut shared = None;
                let mut anchor_held = false;
                if !round && let (Some(lo), Some(hi)) = (below, above) {
                    let read = SharedEdges::of(model, &sides, &shared_by, is_ring, tol).and_then(
                        |edges| {
                            let middle = curve.point_at(f64::midpoint(lo.0, hi.0), tol)?;
                            Ok((edges.hold(middle, tol)?, edges))
                        },
                    );
                    if let Ok((held, edges)) = read {
                        anchor_held = held;
                        shared = Some(edges);
                    }
                }
                // Only dangling ends, on a closed curve (a keyway's notches
                // in a shaft's end, their sides on one circle) or on an
                // open one whose centre fell on what survived: the
                // stretches between neighbouring ends are either held by a
                // surviving edge the pair's faces share or open, and the
                // open ones, alternating with held ones, are what the
                // wound took. Each is an edge of its own between the ends'
                // vertices, cut where a side's edge dangling at the rim
                // reaches it (a wall's seam the keyway cut short), which
                // extends to the cut as to any corner. The box's centre
                // has no say in which.
                if round || (all_dangling && anchor_held) {
                    let shared = match shared {
                        Some(edges) => edges,
                        None => SharedEdges::of(model, &sides, &shared_by, is_ring, tol)?,
                    };
                    let closed = close_open_stretches(
                        model,
                        &curve,
                        &stops,
                        &sides,
                        &shared,
                        &dangling,
                        pair,
                        &shared_by,
                        is_ring,
                        &mut vertex_at,
                        tol,
                    )?;
                    new_edges.extend(closed.edges.into_iter().map(|e| (e, pair)));
                    corners.extend(closed.cuts);
                    met.extend(closed.met);
                    continue;
                }
                if anchor_held {
                    ogeom_bail!(
                        Construction,
                        "the stretch between the stops either side of the \
                         wound's centre, on a curve two neighbours meet \
                         along, is held by an edge both keep, and a stop is \
                         a piercing; which stretch the wound took is not \
                         determined"
                    );
                }
                if stops.is_empty() {
                    let sides = [first.clone(), second.clone()];
                    let (edges, cut) =
                        wrap_round(model, &curve, &sides, is_ring, &mut vertex_at, tol)?;
                    for edge in edges {
                        new_edges.push((edge, pair));
                    }
                    corners.extend(cut);
                    continue;
                }
                let (Some(lo), Some(hi)) = (below, above) else {
                    ogeom_bail!(
                        Construction,
                        "a curve two neighbours meet along leaves the wound \
                         with no stop on one side; the corner cannot be placed"
                    );
                };
                match (lo.2, hi.2) {
                    // Two piercings: the stretch is an edge of its own.
                    (false, false) => {
                        let (v0, v1) = (vertex_at(model, lo.1), vertex_at(model, hi.1));
                        let window = if curve.is_periodic() {
                            let (dlo, dhi) = curve.domain();
                            let turns = ((lo.0 - dlo) / (dhi - dlo)).floor() * (dhi - dlo);
                            (lo.0 - turns, hi.0 - turns)
                        } else {
                            (lo.0, hi.0)
                        };
                        let edge =
                            make_edge_between(model, curve.clone(), window, &v0, &v1, tol)?.shape;
                        corners.push(v0);
                        corners.push(v1);
                        new_edges.push((edge, pair));
                    }
                    // A dangling end runs on to the other stop, which is
                    // the corner. Two dangling ends meet at the upper one.
                    (true, false) | (true, true) => corners.push(vertex_at(model, hi.1)),
                    (false, true) => corners.push(vertex_at(model, lo.1)),
                }
            }
        }
    }

    let mut out = Vec::new();
    let mut extended: FastMap<TShapeId, Shape> = FastMap::default();
    for edge in met {
        extended.insert(edge.node(), edge);
    }
    let rims_of = |model: &Model, face: &Shape| -> OgeomResult<Vec<Shape>> {
        Ok(explore(model, face, Filter::OfType(ShapeType::Edge))?
            .into_iter()
            .filter(|e| is_ring(e))
            .collect())
    };
    for face in &leaders {
        let mut rims = rims_of(model, face)?;
        let borders: Vec<Shape> = new_edges
            .iter()
            .filter(|(_, sides)| sides.contains(&face.node()))
            .map(|(e, _)| e.clone())
            .collect();
        let absorbed: Vec<Shape> = interrupted
            .iter()
            .filter(|f| f.node() != face.node() && rep_of(f.node()) == face.node())
            .cloned()
            .collect();
        for other in &absorbed {
            rims.extend(rims_of(model, other)?);
        }
        let new_face = rebuild_interrupted(
            model,
            face,
            &absorbed,
            &rims,
            &borders,
            &corners,
            &mut extended,
            tol,
        )?;
        for other in &absorbed {
            out.push((other.clone(), new_face.clone()));
        }
        out.push((face.clone(), new_face));
    }
    Ok(out)
}

/// What [`close_open_stretches`] recovers: the new edges, the cuts the
/// sides' dangling edges extend to, and the surviving edges the new edges
/// meet at their own ends, which stay as they are.
struct Stretches {
    edges: Vec<Shape>,
    cuts: Vec<Shape>,
    met: Vec<Shape>,
}

/// The stretches of `curve` between neighbouring `stops`, all of them
/// dangling ends of edges the pair shares, that no surviving edge the
/// pair shares holds: each recovered as an edge between the ends' own
/// vertices, cut where a side's edge dangling at the rim reaches it.
/// `shared` holds the surviving edges both faces of the pair keep, and
/// `shared_by` tells such an edge.
///
/// A stretch is held where its midpoint lies on one of `shared`. The open
/// ones must alternate with held ones, each end then having its own edge
/// on one side and the wound on the other: otherwise which stretches the
/// wound took is not determined, and the closure is refused by name. On a
/// closed curve the stretches run round, and there must be at least one
/// of each. On an open curve only the stretches between the ends count,
/// and the first and the last must be open; an outer end with surviving
/// edges on both sides would make its stretch held, so that check is what
/// leaves the curve past each outer end to that end's own edge.
///
/// The reading never builds over what survived. Every place the wound
/// meets the curve is a stop, a dangling end or a piercing, since a face
/// bordering the wound is interrupted there; so no surviving edge lies on
/// a stretch the wound took, and such a stretch always reads open. A held
/// stretch may read open where a kept feature breaks its edge at the
/// midpoint. Held stretches lie between wound ones (on an open curve the
/// first and last stretches are the wound's, as a wound past an outer end
/// would need a stop beyond it), so the misreading puts two open
/// stretches side by side, or leaves none held on a closed curve, and
/// either is refused. This rests on every piercing being found: a touch
/// the intersection does not report as a crossing would leave a stop out.
#[allow(
    clippy::too_many_arguments,
    reason = "the extension's state, passed through"
)]
fn close_open_stretches(
    model: &mut Model,
    curve: &Curve,
    stops: &[(f64, Point, bool)],
    sides: &[Shape],
    shared: &SharedEdges,
    dangling: &[(Point, [TShapeId; 2], Shape)],
    pair: [TShapeId; 2],
    shared_by: &dyn Fn(&Shape) -> bool,
    is_ring: &dyn Fn(&Shape) -> bool,
    vertex_at: &mut dyn FnMut(&mut Model, Point) -> Shape,
    tol: Tolerances,
) -> OgeomResult<Stretches> {
    let near = tol.confusion() * 1e3;
    let (dlo, dhi) = curve.domain();
    let period = dhi - dlo;
    let margin = tol.parametric().max(1e-9);
    let mut ends: Vec<(f64, Point)> = stops.iter().map(|s| (s.0, s.1)).collect();
    ends.sort_by(|a, b| a.0.total_cmp(&b.0));
    ends.dedup_by(|a, b| (a.0 - b.0).abs() <= margin);
    let count = ends.len();
    if count < 2 {
        ogeom_bail!(
            Construction,
            "a curve two neighbours meet along carries one dangling end; \
             the stretch the wound took is not determined"
        );
    }

    let holds = |p: Point| shared.hold(p, tol);
    // A closed curve has a stretch from each end to the next, the last
    // round to the first; an open one only those between its ends.
    let closed = curve.is_periodic();
    let stretches = if closed { count } else { count - 1 };
    let mut open: Vec<bool> = Vec::with_capacity(stretches);
    for k in 0..stretches {
        let (t0, t1) = (
            ends[k].0,
            if k + 1 < count {
                ends[k + 1].0
            } else {
                ends[0].0 + period
            },
        );
        open.push(!holds(curve.point_at(f64::midpoint(t0, t1), tol)?)?);
    }
    let opens = open.iter().filter(|o| **o).count();
    // On an open curve the parts past the first and the last end are
    // their ends' own edges: held, so the stretches next to them are open.
    let alternating = if closed {
        (0..count).all(|k| !(open[k] && open[(k + 1) % count]))
    } else {
        open.first() == Some(&true)
            && open.last() == Some(&true)
            && open.windows(2).all(|w| w[0] != w[1])
    };
    if opens == 0 || (closed && opens == count) || !alternating {
        ogeom_bail!(
            Construction,
            "dangling ends on a curve two neighbours meet along leave \
             {opens} of its {stretches} stretches open; which the wound took \
             is not determined"
        );
    }

    let end_at = |p: Point| -> OgeomResult<Shape> {
        dangling
            .iter()
            .find(|(q, faces_of, _)| {
                q.distance(p) <= near && faces_of.contains(&pair[0]) && faces_of.contains(&pair[1])
            })
            .map(|(_, _, v)| v.clone())
            .ok_or_else(|| ogeom_err!(Construction, "a dangling end has no vertex"))
    };
    let reach: Vec<f64> = reaches(model, curve, sides, is_ring, tol)?;
    let mut out = Stretches {
        edges: Vec::new(),
        cuts: Vec::new(),
        met: Vec::new(),
    };
    for k in (0..stretches).filter(|k| open[*k]) {
        let (t0, p0) = ends[k];
        let (t1, p1) = if k + 1 < count {
            ends[k + 1]
        } else {
            (ends[0].0 + period, ends[0].1)
        };
        let (v0, v1) = (end_at(p0)?, end_at(p1)?);
        let mut cuts: Vec<f64> = reach
            .iter()
            .map(|t| unwrapped(curve, *t, f64::midpoint(t0, t1)))
            .filter(|t| *t > t0 + margin && *t < t1 - margin)
            .collect();
        cuts.sort_by(f64::total_cmp);
        cuts.dedup_by(|a, b| (*a - *b).abs() <= margin);
        let turns = if closed {
            ((t0 - dlo) / period).floor() * period
        } else {
            0.0
        };
        let mut at = (t0, v0.clone());
        for t in cuts {
            let cut = vertex_at(model, curve.point_at(t, tol)?);
            let edge = make_edge_between(
                model,
                curve.clone(),
                (at.0 - turns, t - turns),
                &at.1,
                &cut,
                tol,
            )?
            .shape;
            out.edges.push(edge);
            out.cuts.push(cut.clone());
            at = (t, cut);
        }
        let edge = make_edge_between(
            model,
            curve.clone(),
            (at.0 - turns, t1 - turns),
            &at.1,
            &v1,
            tol,
        )?
        .shape;
        out.edges.push(edge);
        // The surviving edges ending at the two ends are met there by the
        // new edge and stay as they are, not run on to a cut on their own
        // curve.
        for side in sides {
            for edge in explore(model, side, Filter::OfType(ShapeType::Edge))? {
                if is_ring(&edge) {
                    continue;
                }
                let shared = shared_by(&edge);
                let bounds = model.ordered_children_of(&edge)?;
                if shared && bounds.iter().any(|v| v.is_same(&v0) || v.is_same(&v1)) {
                    out.met
                        .push(edge.oriented(ogeom_topo::Orientation::Forward));
                }
            }
        }
    }
    Ok(out)
}

/// The surviving edges both faces of a pair hold, with their curves and
/// ranges: what of the curve the two meet along survived. An edge of only
/// one face says nothing about that curve.
struct SharedEdges {
    held: Vec<(Curve, (f64, f64))>,
}

impl SharedEdges {
    fn of(
        model: &Model,
        sides: &[Shape],
        shared_by: &dyn Fn(&Shape) -> bool,
        is_ring: &dyn Fn(&Shape) -> bool,
        tol: Tolerances,
    ) -> OgeomResult<Self> {
        let mut held: Vec<(Curve, (f64, f64))> = Vec::new();
        let mut seen: FastSet<TShapeId> = FastSet::default();
        for side in sides {
            for edge in explore(model, side, Filter::OfType(ShapeType::Edge))? {
                if is_ring(&edge) || !shared_by(&edge) || !seen.insert(edge.node()) {
                    continue;
                }
                let range =
                    model
                        .node(&edge)
                        .and_then(|n| n.data().as_edge())
                        .and_then(|d| match d.curve3d()? {
                            ogeom_topo::EdgeRepr::Curve3d { range, .. } => Some(*range),
                            _ => None,
                        });
                if let (Some(geometry), Some(range)) = (edge_geometry(model, &edge, tol)?, range) {
                    held.push((geometry, range));
                }
            }
        }
        Ok(Self { held })
    }

    /// Whether one of the edges runs through `p`.
    fn hold(&self, p: Point, tol: Tolerances) -> OgeomResult<bool> {
        let near = tol.confusion() * 1e3;
        let margin = tol.parametric().max(1e-9);
        for (geometry, range) in &self.held {
            if nearest_distance(geometry, p, tol) > near {
                continue;
            }
            let mut t = parameter_near(geometry, p, tol)?;
            if geometry.is_periodic() {
                let (lo, hi) = geometry.domain();
                t = range.0 + (t - range.0).rem_euclid(hi - lo);
            }
            if t >= range.0 - margin
                && t <= range.1 + margin
                && geometry.point_at(t, tol)?.distance(p) <= near
            {
                return Ok(true);
            }
        }
        Ok(false)
    }
}

/// The connected components of the removal set: faces joined by shared
/// edges belong to one feature and close as one wound.
fn feature_groups(model: &Model, faces: &[Shape]) -> OgeomResult<Vec<Vec<Shape>>> {
    let mut edge_sets: Vec<FastSet<TShapeId>> = Vec::with_capacity(faces.len());
    for face in faces {
        edge_sets.push(
            explore(model, face, Filter::OfType(ShapeType::Edge))?
                .iter()
                .map(Shape::node)
                .collect(),
        );
    }
    let mut group_of: Vec<usize> = (0..faces.len()).collect();
    // Union by scan: small sets, clarity over asymptotics.
    fn root(group_of: &mut [usize], mut i: usize) -> usize {
        while group_of[i] != i {
            group_of[i] = group_of[group_of[i]];
            i = group_of[i];
        }
        i
    }
    for i in 0..faces.len() {
        for j in i + 1..faces.len() {
            if edge_sets[i].intersection(&edge_sets[j]).next().is_some() {
                let (a, b) = (root(&mut group_of, i), root(&mut group_of, j));
                group_of[a.max(b)] = a.min(b);
            }
        }
    }
    let mut groups: FastMap<usize, Vec<Shape>> = FastMap::default();
    for (i, face) in faces.iter().enumerate() {
        groups
            .entry(root(&mut group_of, i))
            .or_default()
            .push(face.clone());
    }
    let mut out: Vec<Vec<Shape>> = groups.into_values().collect();
    // Deterministic order: by each group's smallest node index.
    out.sort_by_key(|g| g.iter().map(|f| f.node().index()).min());
    Ok(out)
}

/// Rebuild one interrupted face: drop its ring edges, extend the edges that
/// now dangle to the corner vertex standing on their own curve, add the
/// recovered edges this face borders, and rechain.
///
/// `absorbed` are faces on the same surface, facing the same way, that
/// come back as part of this one: their wires the wound did not touch are
/// kept as this face's, turned to its surface, and the edges that survive
/// of the wires it did touch join the recovered ones in bridging this
/// face's own wound, which must then be in one wire.
#[allow(
    clippy::too_many_arguments,
    reason = "one face, everything it is rebuilt from"
)]
fn rebuild_interrupted(
    model: &mut Model,
    face: &Shape,
    absorbed: &[Shape],
    rims: &[Shape],
    borders: &[Shape],
    corners: &[Shape],
    extended: &mut FastMap<TShapeId, Shape>,
    tol: Tolerances,
) -> OgeomResult<Shape> {
    match splice_interrupted(model, face, absorbed, rims, borders, corners, extended, tol) {
        Ok(built) => Ok(built),
        Err(refused) if absorbed.is_empty() => {
            regrow_band(model, face, rims, borders, corners, extended, tol)?.ok_or(refused)
        }
        Err(refused) => Err(refused),
    }
}

/// A face on a surface closed in u that the wound cut right across (a
/// keyway along a shaft's whole length), grown back over it as a band.
///
/// Such a face meets itself across the wound: its rim runs stand between
/// its two rings, not within one of them, and no recovered edge bridges a
/// run, since what the wound took is a strip from one ring to the other.
/// Its surviving edges, extended to the corners, and the recovered edges
/// bordering it close into the two rings; the face's seam edges, if any,
/// are dropped, and the band between the rings is built with a seam of
/// its own along the iso-curve through a vertex of each ring on one
/// column ([`ogeom_algo::make_band_of_rings`]).
///
/// `None` where the face has more than one touched wire, an edge other
/// than its seam is walked twice, the edges do not close into exactly two
/// rings, the first ring holds no surviving edge, no two vertices of the
/// rings share a column, or the band is not built: the splice's refusal
/// then stands. Two rings on a face holding other wires besides are
/// refused by name.
fn regrow_band(
    model: &mut Model,
    face: &Shape,
    rims: &[Shape],
    borders: &[Shape],
    corners: &[Shape],
    extended: &mut FastMap<TShapeId, Shape>,
    tol: Tolerances,
) -> OgeomResult<Option<Shape>> {
    let placement = face.transform(model.datums())?;
    let Some(data) = model.node(face).and_then(|n| n.data().as_face().cloned()) else {
        ogeom_bail!(Construction, "an interrupted face holds no face data");
    };
    let Some(surface) = model.geometry().surface(data.surface).cloned() else {
        ogeom_bail!(
            Construction,
            "an interrupted face's surface is not in this model"
        );
    };
    let surface = surface.transformed(&placement, tol)?;
    if !surface.is_periodic_u() {
        return Ok(None);
    }
    let rim_nodes: FastSet<TShapeId> = rims.iter().map(Shape::node).collect();
    let mut touched: Vec<Vec<Shape>> = Vec::new();
    let mut others = 0;
    for wire in model.ordered_children_of(&face.oriented(ogeom_topo::Orientation::Forward))? {
        let edges = model.ordered_children_of(&wire)?;
        if edges.iter().any(|e| rim_nodes.contains(&e.node())) {
            touched.push(edges);
        } else {
            others += 1;
        }
    }
    let [edges] = touched.as_slice() else {
        return Ok(None);
    };
    let mut rim_vertices: FastSet<TShapeId> = FastSet::default();
    for edge in edges.iter().filter(|e| rim_nodes.contains(&e.node())) {
        for v in model.ordered_children_of(edge)? {
            rim_vertices.insert(v.node());
        }
    }
    // The face's seam, walked once each way on its seam pcurves, is
    // dropped: the band builds its own. Any other edge walked twice (a
    // slit) is not a band's.
    let walks = |edge: &Shape| -> Vec<ogeom_topo::Orientation> {
        edges
            .iter()
            .filter(|e| e.node() == edge.node())
            .map(Shape::orientation)
            .collect()
    };
    let mut pool: Vec<Shape> = borders.to_vec();
    let mut survived: FastSet<TShapeId> = FastSet::default();
    for edge in edges {
        if rim_nodes.contains(&edge.node()) {
            continue;
        }
        match walks(edge).as_slice() {
            [_] => {}
            [one, other] if one != other => {
                let on_seam = model
                    .node(edge)
                    .and_then(|n| n.data().as_edge())
                    .and_then(|d| d.pcurve_on(data.surface))
                    .is_some_and(|r| matches!(r, ogeom_topo::EdgeRepr::Seam { .. }));
                if on_seam {
                    continue;
                }
                return Ok(None);
            }
            _ => return Ok(None),
        }
        let kept = survivor(model, edge, &rim_vertices, corners, extended, tol)?;
        survived.insert(kept.node());
        pool.push(kept);
    }

    // The rings, each chained from its edges by their shared vertices.
    let mut rings: Vec<Vec<Shape>> = Vec::new();
    while let Some(first) = pool.pop() {
        let (start, mut end) = edge_ends(model, &first)?;
        let mut ring = vec![first];
        while end.node() != start.node() {
            let mut next = None;
            for (at, edge) in pool.iter().enumerate() {
                let (a, b) = edge_ends(model, edge)?;
                if a.node() == end.node() {
                    next = Some((at, edge.clone(), b));
                    break;
                }
                if b.node() == end.node() {
                    next = Some((at, edge.clone().reversed(), a));
                    break;
                }
            }
            let Some((at, edge, reached)) = next else {
                return Ok(None);
            };
            pool.remove(at);
            ring.push(edge);
            end = reached;
        }
        rings.push(ring);
    }
    let Ok([mut ring_a, mut ring_b]) = <[Vec<Shape>; 2]>::try_from(rings) else {
        return Ok(None);
    };
    // The first ring is walked as it was popped, from a surviving edge in
    // the wire's own sense, and fixes which way round the band runs: a
    // ring of recovered edges alone would say nothing of the face's sense.
    if !survived.contains(&ring_a[0].node()) {
        return Ok(None);
    }
    if others > 0 {
        ogeom_bail!(
            Construction,
            "the face the wound cut right across holds {others} more wires; \
             it grows back only as a band between its two rings, which is \
             not built with them"
        );
    }

    // A vertex of each ring on one column, the nearest pair, neither with
    // an edge of its ring along the column's iso-curve (a ruling of a
    // notched rim): the band's seam runs between them, and each ring is
    // walked from there. Ties go to the first pair in ring order.
    let ((u_low, u_high), _) = surface.domain();
    let period = u_high - u_low;
    let column_of = |p: Point| -> OgeomResult<f64> {
        Ok(ogeom_algo::project_on_surface(&surface, p, 16, tol)?
            .parameters
            .0)
    };
    let apart = |a: f64, b: f64| {
        let d = (a - b).rem_euclid(period);
        d.min(period - d)
    };
    let mut columns: [Vec<Option<f64>>; 2] = [Vec::new(), Vec::new()];
    for (ring, out) in [&ring_a, &ring_b].into_iter().zip(columns.iter_mut()) {
        for (k, edge) in ring.iter().enumerate() {
            let (start, _) = edge_ends(model, edge)?;
            let placed = start.transform(model.datums())?;
            let Some(point) = model.node(&start).and_then(|n| n.data().as_vertex()) else {
                ogeom_bail!(Dangling, "vertex is not in this model");
            };
            let u = column_of(placed.apply(point.point))?;
            let mut along = false;
            for beside in [&ring[(k + ring.len() - 1) % ring.len()], edge] {
                let samples = sample_edge(model, beside, tol)?;
                if let Some(mid) = samples.get(samples.len() / 2) {
                    along |= apart(column_of(*mid)?, u) <= period * 1e-9;
                }
            }
            out.push((!along).then_some(u));
        }
    }
    let mut best: Option<(f64, usize, usize)> = None;
    for (i, ua) in columns[0].iter().enumerate() {
        for (j, ub) in columns[1].iter().enumerate() {
            let (Some(ua), Some(ub)) = (ua, ub) else {
                continue;
            };
            let d = apart(*ua, *ub);
            if best.is_none_or(|(b, _, _)| d < b) {
                best = Some((d, i, j));
            }
        }
    }
    let Some((_, i, j)) = best else {
        return Ok(None);
    };
    ring_a.rotate_left(i);
    ring_b.rotate_left(j);
    let Ok(built) = ogeom_algo::make_band_of_rings(model, &surface, &ring_a, &ring_b, tol) else {
        return Ok(None);
    };
    Ok(Some(orient_like(face, built)))
}

/// [`rebuild_interrupted`]'s splice: the face's wires in their own order,
/// each run of rim edges bridged by the recovered edges.
#[allow(
    clippy::too_many_arguments,
    reason = "the closure's state, passed through"
)]
fn splice_interrupted(
    model: &mut Model,
    face: &Shape,
    absorbed: &[Shape],
    rims: &[Shape],
    borders: &[Shape],
    corners: &[Shape],
    extended: &mut FastMap<TShapeId, Shape>,
    tol: Tolerances,
) -> OgeomResult<Shape> {
    let placement = face.transform(model.datums())?;
    let Some(data) = model.node(face).and_then(|n| n.data().as_face().cloned()) else {
        ogeom_bail!(Construction, "an interrupted face holds no face data");
    };
    let Some(surface) = model.geometry().surface(data.surface).cloned() else {
        ogeom_bail!(
            Construction,
            "an interrupted face's surface is not in this model"
        );
    };
    let surface = surface.transformed(&placement, tol)?;
    let rim_nodes: FastSet<TShapeId> = rims.iter().map(Shape::node).collect();

    // The wires as the face stores them: the rebuilt face takes the old
    // one's sense on top of them.
    let mut wires: Vec<Vec<Shape>> = Vec::new();
    // What the absorbed faces bring: their untouched wires, and the edges
    // that survive of their touched ones.
    let mut carried: Vec<Shape> = Vec::new();
    for other in absorbed {
        // An absorbed face stored the other way round its surface walks its
        // wires the other way round this face's.
        let turned = other.orientation() != face.orientation();
        for wire in model.ordered_children_of(&other.oriented(ogeom_topo::Orientation::Forward))? {
            let mut edges = model.ordered_children_of(&wire)?;
            if !edges.iter().any(|e| rim_nodes.contains(&e.node())) {
                if turned {
                    edges.reverse();
                    edges = edges.into_iter().map(|e| e.reversed()).collect();
                }
                wires.push(edges);
                continue;
            }
            let mut rim_vertices: FastSet<TShapeId> = FastSet::default();
            for edge in &edges {
                if rim_nodes.contains(&edge.node()) {
                    for v in model.ordered_children_of(edge)? {
                        rim_vertices.insert(v.node());
                    }
                }
            }
            for edge in &edges {
                if rim_nodes.contains(&edge.node()) {
                    continue;
                }
                carried.push(survivor(
                    model,
                    edge,
                    &rim_vertices,
                    corners,
                    extended,
                    tol,
                )?);
            }
        }
    }
    let own_touched = model
        .ordered_children_of(&face.oriented(ogeom_topo::Orientation::Forward))?
        .iter()
        .map(|wire| model.ordered_children_of(wire))
        .collect::<OgeomResult<Vec<_>>>()?
        .iter()
        .filter(|edges| edges.iter().any(|e| rim_nodes.contains(&e.node())))
        .count();
    if !carried.is_empty() && own_touched != 1 {
        ogeom_bail!(
            Construction,
            "faces on one surface close as one only through a single wire of \
             the face they join"
        );
    }
    for wire in model.ordered_children_of(&face.oriented(ogeom_topo::Orientation::Forward))? {
        let edges = model.ordered_children_of(&wire)?;
        let touched = edges.iter().any(|e| rim_nodes.contains(&e.node()));
        if !touched {
            wires.push(edges);
            continue;
        }
        // Which vertices the dropped rim owned: an edge that shared one now
        // dangles there and must reach a corner instead.
        let mut rim_vertices: FastSet<TShapeId> = FastSet::default();
        for edge in &edges {
            if rim_nodes.contains(&edge.node()) {
                for v in model.ordered_children_of(edge)? {
                    rim_vertices.insert(v.node());
                }
            }
        }
        // Substituted in the wire's own order rather than re-chained from
        // a bag of edges. A chart's seam stands in its wire *twice* (up
        // one column and down the other), and a bag cannot say so: four
        // edge ends meet at each of the seam's vertices, which reads as a
        // branching network and not a wire. The order the face already has
        // is the answer the bag was being asked to guess.
        let mut ring: Vec<(Shape, Option<Shape>)> = Vec::with_capacity(edges.len());
        for edge in &edges {
            if rim_nodes.contains(&edge.node()) {
                ring.push((edge.clone(), None));
                continue;
            }
            ring.push((
                edge.clone(),
                Some(survivor(
                    model,
                    edge,
                    &rim_vertices,
                    corners,
                    extended,
                    tol,
                )?),
            ));
        }
        if diag::enabled(Channel::Defeature) {
            let point = |v: &Shape| {
                model
                    .node(v)
                    .and_then(|n| n.data().as_vertex())
                    .map(|d| d.point)
            };
            for (edge, spliced) in &ring {
                let (a, b) = edge_ends(model, spliced.as_ref().unwrap_or(edge))?;
                ogeom_core::diag!(
                    Channel::Defeature,
                    "DEFEATURE wire edge {} {} {:?} .. {:?}",
                    edge.node().index(),
                    if spliced.is_none() { "RIM" } else { "kept" },
                    point(&a),
                    point(&b)
                );
            }
        }
        let mut pool: Vec<Shape> = borders.to_vec();
        pool.append(&mut carried);
        let mut chained: Vec<Shape> = Vec::new();
        if ring.iter().all(|(_, spliced)| spliced.is_none()) {
            // The whole wire was the wound's rim: the recovered edges are
            // the wire, closing on themselves.
            let Some(start) = pool.first().cloned() else {
                ogeom_bail!(
                    Construction,
                    "a neighbour lost a whole ring and no recovered edge \
                     borders it; the wound needs a closure this operation \
                     does not construct yet"
                );
            };
            let (from, _) = edge_ends(model, &start)?;
            chained = bridge_gap(model, &mut pool, &from, &from)?;
            let mut was = Vec::new();
            for (edge, _) in &ring {
                was.extend(sample_edge(model, edge, tol)?);
            }
            wind_like(model, &mut chained, &was, tol)?;
        } else {
            // Rotated so the wire begins on an edge that survived, which
            // puts every run of rim edges between two of them.
            let first = ring
                .iter()
                .position(|(_, spliced)| spliced.is_some())
                .unwrap_or(0);
            ring.rotate_left(first);
            let mut index = 0;
            while index < ring.len() {
                if let Some(edge) = ring[index].1.clone() {
                    chained.push(edge);
                    index += 1;
                    continue;
                }
                let run_end = ring[index..]
                    .iter()
                    .position(|(_, spliced)| spliced.is_some())
                    .map_or(ring.len(), |k| index + k);
                let Some(previous) = chained.last() else {
                    ogeom_bail!(Construction, "a wound's rim opens a wire that has no start");
                };
                let (_, from) = edge_ends(model, previous)?;
                let to = match ring.get(run_end).and_then(|(_, spliced)| spliced.as_ref()) {
                    Some(next) => edge_ends(model, next)?.0,
                    // The run closes the ring: it comes back to the start.
                    None => edge_ends(model, &chained[0])?.0,
                };
                let mut bridge = bridge_gap(model, &mut pool, &from, &to)?;
                // A gap that leaves and arrives at one vertex could be
                // walked either way round. The rim it replaces says which.
                if from.node() == to.node() {
                    let mut was = Vec::new();
                    for (edge, _) in &ring[index..run_end] {
                        was.extend(sample_edge(model, edge, tol)?);
                    }
                    wind_like(model, &mut bridge, &was, tol)?;
                }
                chained.extend(bridge);
                index = run_end;
            }
        }
        if !pool.is_empty() {
            ogeom_bail!(
                Construction,
                "{} recovered edges border this face and its wound's rim has \
                 nowhere to put them",
                pool.len()
            );
        }
        wires.push(chained);
    }
    let built = ogeom_algo::make_face_with_pcurves(model, surface, &wires, tol)?.shape;
    // The face's own side of its surface, carried over. A rebuilt face is
    // born forward, and a bore's wall is not: the mesher reads the wires'
    // winding and forgives it, but the exact integrator reads the flag and
    // hands back the bore as material.
    Ok(orient_like(face, built))
}

/// An edge that survives a wound, as its wire uses it after: extended along
/// its own curve to the corner standing on it where the rim it shared a
/// vertex with is gone, and as it was otherwise. A face that has already
/// extended this edge decided for everyone, and sewing rejoins on the
/// shared node.
fn survivor(
    model: &mut Model,
    edge: &Shape,
    rim_vertices: &FastSet<TShapeId>,
    corners: &[Shape],
    extended: &mut FastMap<TShapeId, Shape>,
    tol: Tolerances,
) -> OgeomResult<Shape> {
    let replaced = match extended.get(&edge.node()) {
        Some(found) => Some(found.clone()),
        None => {
            let dangles = model
                .ordered_children_of(edge)?
                .iter()
                .any(|v| rim_vertices.contains(&v.node()));
            match (dangles, corner_on_edge(model, edge, corners, tol)?) {
                (true, Some(corner)) => {
                    Some(extend_to_corner(model, edge, &corner, extended, tol)?)
                }
                _ => None,
            }
        }
    };
    // A replacement is built forward. The wire's own use decides which way
    // it runs here.
    Ok(match replaced {
        Some(fresh) if edge.orientation() == ogeom_topo::Orientation::Reversed => fresh.reversed(),
        Some(fresh) => fresh,
        None => edge.clone(),
    })
}

/// A rebuilt face put back on the side of its surface the old one was on.
fn orient_like(was: &Shape, built: Shape) -> Shape {
    if was.orientation() == ogeom_topo::Orientation::Reversed {
        built.reversed()
    } else {
        built
    }
}

/// Points along an edge, in the direction this use of it runs.
fn sample_edge(model: &Model, edge: &Shape, tol: Tolerances) -> OgeomResult<Vec<Point>> {
    const STATIONS: usize = 12;
    let Some(geometry) = edge_geometry(model, edge, tol)? else {
        return Ok(Vec::new());
    };
    let Some(range) = model
        .node(edge)
        .and_then(|n| n.data().as_edge())
        .and_then(|d| match d.curve3d()? {
            ogeom_topo::EdgeRepr::Curve3d { range, .. } => Some(*range),
            _ => None,
        })
    else {
        return Ok(Vec::new());
    };
    let backwards = edge.orientation() == ogeom_topo::Orientation::Reversed;
    let mut out = Vec::with_capacity(STATIONS + 1);
    for i in 0..=STATIONS {
        #[allow(clippy::cast_precision_loss)]
        let f = i as f64 / STATIONS as f64;
        let f = if backwards { 1.0 - f } else { f };
        out.push(geometry.point_at(range.0 + (range.1 - range.0) * f, tol)?);
    }
    Ok(out)
}

/// Only the final survivors matter. A later group can remove the floor
/// under a pad, or grow the same face over another hole.
fn refuse_covered(
    model: &Model,
    solid: &Shape,
    grown: &[Growth],
    tol: Tolerances,
) -> OgeomResult<()> {
    let mut boxes = ogeom_algo::FaceBoundsEdges::new(model);
    let mut near = Vec::new();
    let mut active = FastSet::default();
    for face in ogeom_topo::explore_unique(model, solid, ShapeType::Face)? {
        let bounds = ogeom_algo::face_bounds_sharing(&face, &mut boxes)?;
        let mut keep = false;
        for patch in grown {
            if !face.is_same(&patch.after) && patch.reach.intersects(&bounds) {
                keep = true;
                active.insert(patch.after.node());
            }
        }
        if keep {
            near.push((face, bounds));
        }
    }
    if near.is_empty() {
        return Ok(());
    }
    for patch in grown {
        if !active.contains(&patch.after.node()) {
            continue;
        }
        let surface = placed_surface(model, &patch.after, tol)?;
        let mut seen: FastSet<_> = explore(model, &patch.after, Filter::OfType(ShapeType::Edge))?
            .iter()
            .map(Shape::node)
            .collect();
        for (face, bounds) in &near {
            if !patch.reach.intersects(bounds) {
                continue;
            }
            for edge in explore(model, face, Filter::OfType(ShapeType::Edge))? {
                if seen.insert(edge.node())
                    && patch
                        .reach
                        .intersects(&ogeom_algo::tight_bounds(model, &edge, tol)?)
                {
                    check_contact(model, &edge, patch, &surface, tol)?;
                }
            }
        }
    }
    // A closed intersection can lie entirely inside both faces, without
    // touching an edge. Mesh the union of candidate faces just once.
    let mut sheets: Vec<_> = near.into_iter().map(|(face, _)| face).collect();
    for patch in grown {
        if active.remove(&patch.after.node()) && !sheets.iter().any(|f| f.is_same(&patch.after)) {
            sheets.push(patch.after.clone());
        }
    }
    let cache = ogeom_mesh::FaceMeshCache::default();
    for crossing in ogeom_algo::crossings_of_faces(model, &sheets, &cache, tol)? {
        if grown
            .iter()
            .any(|p| crossing.face.is_same(&p.after) || crossing.other.is_same(&p.after))
        {
            ogeom_bail!(
                Construction,
                "a face grown over the removed feature's rim is crossed by a face \
                 the removal keeps, near {:?}: the solid would pass through itself",
                crossing.at
            );
        }
    }
    Ok(())
}

/// A surviving edge can end on a fill or lie in it without crossing it.
/// A connected run in the surface cannot enter or leave the dropped ring
/// without meeting the old boundary, so one interior witness suffices for
/// each such run. Isolated piercings must be within the edge's own trim.
fn check_contact(
    model: &Model,
    edge: &Shape,
    patch: &Growth,
    surface: &SurfaceGeometry,
    tol: Tolerances,
) -> OgeomResult<()> {
    let Some(data) = model.node(edge).and_then(|n| n.data().as_edge()) else {
        ogeom_bail!(Construction, "a surviving edge has no edge data");
    };
    if data.degenerate {
        return Ok(());
    }
    let (Some(ogeom_topo::EdgeRepr::Curve3d { range, .. }), Some(curve)) =
        (data.curve3d(), edge_geometry(model, edge, tol)?)
    else {
        ogeom_bail!(Construction, "a surviving edge near a fill has no 3D curve");
    };
    let check = |p: Point| -> OgeomResult<()> {
        use ogeom_algo::Containment::{In, On, Out};
        use ogeom_algo::classify::classify_on_face_precise;
        let after = classify_on_face_precise(model, &patch.after, p, tol)?;
        if after == Out {
            return Ok(());
        }
        let before = classify_on_face_precise(model, &patch.before, p, tol)?;
        // On both trims is an unchanged boundary, not newly covered.
        if before == Out || (before == On && after == In) {
            ogeom_bail!(
                Construction,
                "a face grown over the removed feature's rim covers a surviving edge \
                 near {p:?}: the solid would pass through itself or have no thickness"
            );
        }
        Ok(())
    };
    let (lo, hi) = *range;
    let mid = (lo + hi) * 0.5;
    for t in [lo, hi, mid] {
        check(curve.point_at(t, tol)?)?;
    }
    let options = CurveSurfaceOptions::for_tolerances(tol);
    let hits = intersect_curve_surface(&curve, surface, options, tol)?;
    for hit in hits.crossings {
        if (lo..=hi).contains(&unwrapped(&curve, hit.on_curve, mid)) {
            check(hit.point)?;
        }
    }
    for (a, b) in hits.lying {
        let start = lo.max(a);
        let end = hi.min(b);
        if start < end && (start > lo || end < hi) {
            check(curve.point_at((start + end) * 0.5, tol)?)?;
        }
    }
    Ok(())
}

/// Twice the area a closed run of points sweeps about its own centre, as a
/// vector: which way round the run goes, in the only terms two runs of
/// different shapes can be compared in.
fn swept_area(points: &[Point]) -> ogeom_math::Vector {
    if points.len() < 3 {
        return ogeom_math::Vector::ZERO;
    }
    let mut sum = ogeom_math::Vector::ZERO;
    for p in points {
        sum += p.to_vector();
    }
    #[allow(clippy::cast_precision_loss)]
    let centre = Point::ORIGIN + sum / points.len() as f64;
    let mut area = ogeom_math::Vector::ZERO;
    for pair in points.windows(2) {
        area += (pair[0] - centre).cross(pair[1] - centre);
    }
    area
}

/// An edge's curve, carried into space by the edge's own placement.
///
/// The curve, not the trim: a segment cut short by the feature still
/// carries the line the whole edge was cut from, which is what an
/// extension runs along.
fn edge_geometry(model: &Model, edge: &Shape, tol: Tolerances) -> OgeomResult<Option<Curve>> {
    let placement = edge.transform(model.datums())?;
    let Some(curve) = model
        .node(edge)
        .and_then(|n| n.data().as_edge())
        .and_then(|d| match d.curve3d()? {
            ogeom_topo::EdgeRepr::Curve3d { curve, .. } => Some(*curve),
            _ => None,
        })
        .and_then(|id| model.geometry().curve(id).cloned())
    else {
        return Ok(None);
    };
    Ok(Some(curve.transformed(&placement, tol)?))
}

/// An edge's vertices as this use of it runs: start first.
fn edge_ends(model: &Model, edge: &Shape) -> OgeomResult<(Shape, Shape)> {
    ogeom_algo::edge_vertices(model, edge)?
        .ok_or_else(|| ogeom_err!(Construction, "an edge of a rebuilt wire has no vertices"))
}

/// Turn a bridging chain to run the way the rim it replaces ran.
///
/// A chain that leaves and arrives at one vertex closes either way round,
/// and the walk that built it took whichever direction its first edge
/// happened to be stored in. The rim the wound took out went one way round
/// its face, and the recovered one must go the same way or the face is
/// inside out along it, which nothing in the topology notices, and the
/// mesher finds as a boundary that will not close.
fn wind_like(
    model: &Model,
    chain: &mut [Shape],
    was: &[Point],
    tol: Tolerances,
) -> OgeomResult<()> {
    let mut now = Vec::new();
    for edge in chain.iter() {
        now.extend(sample_edge(model, edge, tol)?);
    }
    if swept_area(&now).dot(swept_area(was)) >= 0.0 {
        return Ok(());
    }
    chain.reverse();
    for edge in chain.iter_mut() {
        *edge = edge.clone().reversed();
    }
    Ok(())
}

/// Walk `pool` from `from` to `to`, orienting each edge to run the way the
/// walk goes and consuming what it uses.
///
/// The gap a wound's rim leaves in a wire is bridged by the recovered
/// edges, and which of them and which way round is decided by their own
/// vertices rather than by any ordering they arrive in. Some gaps need no
/// edge at all: an end face's rim was the band's cap, and once the two
/// edges either side of it reach the corner they meet there themselves. So
/// the walk steps only when the pool offers a step, and arriving with
/// nothing taken is an answer.
fn bridge_gap(
    model: &Model,
    pool: &mut Vec<Shape>,
    from: &Shape,
    to: &Shape,
) -> OgeomResult<Vec<Shape>> {
    let mut chain = Vec::new();
    let mut here = from.node();
    loop {
        let mut found = None;
        for (index, edge) in pool.iter().enumerate() {
            let (a, b) = edge_ends(model, edge)?;
            if a.node() == here {
                found = Some((index, false, b));
                break;
            }
            if b.node() == here {
                found = Some((index, true, a));
                break;
            }
        }
        let Some((index, backwards, next)) = found else {
            if here == to.node() {
                // Nothing to bridge: the wire's own edges already meet
                // where the rim stood.
                return Ok(chain);
            }
            if diag::enabled(Channel::Defeature) {
                let point = |v: &Shape| {
                    model
                        .node(v)
                        .and_then(|n| n.data().as_vertex())
                        .map(|d| d.point)
                };
                ogeom_core::diag!(
                    Channel::Defeature,
                    "DEFEATURE bridge stuck at {:?} heading for {:?}",
                    point(from),
                    point(to)
                );
                for edge in pool.iter() {
                    let (a, b) = edge_ends(model, edge)?;
                    ogeom_core::diag!(
                        Channel::Defeature,
                        "  border {:?} .. {:?}",
                        point(&a),
                        point(&b)
                    );
                }
            }
            ogeom_bail!(
                Construction,
                "no recovered edge bridges the wound's rim; the closure is \
                 not constructible from what the neighbours meet along"
            );
        };
        let edge = pool.remove(index);
        chain.push(if backwards { edge.reversed() } else { edge });
        here = next.node();
        if here == to.node() {
            return Ok(chain);
        }
        if pool.is_empty() {
            ogeom_bail!(
                Construction,
                "the recovered edges do not reach across the wound's rim; \
                 the closure is not constructible from them"
            );
        }
    }
}

/// The corner vertex standing on an edge's own curve, nearest the edge,
/// when one does.
fn corner_on_edge(
    model: &Model,
    edge: &Shape,
    corners: &[Shape],
    tol: Tolerances,
) -> OgeomResult<Option<Shape>> {
    let placement = edge.transform(model.datums())?;
    let Some((curve, range)) = model
        .node(edge)
        .and_then(|n| n.data().as_edge())
        .and_then(|d| match d.curve3d()? {
            ogeom_topo::EdgeRepr::Curve3d { curve, range, .. } => Some((*curve, *range)),
            _ => None,
        })
    else {
        return Ok(None);
    };
    let Some(geometry) = model.geometry().curve(curve).cloned() else {
        return Ok(None);
    };
    let geometry = geometry.transformed(&placement, tol)?;
    let head = geometry.point_at(range.0, tol)?;
    let tail = geometry.point_at(range.1, tol)?;
    let mut best: Option<(f64, Shape)> = None;
    for corner in corners {
        let Some(p) = model
            .node(corner)
            .and_then(|n| n.data().as_vertex())
            .map(|d| d.point)
        else {
            continue;
        };
        let t = parameter_near(&geometry, p, tol)?;
        // A segment's own curve is its whole line, as `extend_to_corner`
        // reads it: a corner past the segment's end stands on it.
        let on = match &geometry {
            Curve::Line(line) => {
                let axis = line.axis();
                axis.location + axis.direction.vector() * t
            }
            other => other.point_at(t, tol)?,
        };
        if on.distance(p) > tol.confusion() * 1e3 {
            continue;
        }
        let gap = head.distance(p).min(tail.distance(p));
        if best.as_ref().is_none_or(|(g, _)| gap < *g) {
            best = Some((gap, corner.clone()));
        }
    }
    Ok(best.map(|(_, c)| c))
}

/// The edge, extended along its own curve so its dangling end reaches the
/// corner vertex, shared across the faces that use it, so sewing rejoins
/// them on one node.
fn extend_to_corner(
    model: &mut Model,
    edge: &Shape,
    corner: &Shape,
    extended: &mut FastMap<TShapeId, Shape>,
    tol: Tolerances,
) -> OgeomResult<Shape> {
    if let Some(found) = extended.get(&edge.node()) {
        return Ok(found.clone());
    }
    let placement = edge.transform(model.datums())?;
    let Some((curve, range)) = model
        .node(edge)
        .and_then(|n| n.data().as_edge())
        .and_then(|d| match d.curve3d()? {
            ogeom_topo::EdgeRepr::Curve3d { curve, range, .. } => Some((*curve, *range)),
            _ => None,
        })
    else {
        ogeom_bail!(Construction, "a dangling edge has no curve to extend");
    };
    let Some(geometry) = model.geometry().curve(curve).cloned() else {
        ogeom_bail!(Construction, "a dangling edge's curve is not in this model");
    };
    let geometry = geometry.transformed(&placement, tol)?;
    let corner_point = model
        .node(corner)
        .and_then(|n| n.data().as_vertex())
        .map(|d| d.point)
        .ok_or_else(|| ogeom_err!(Construction, "a corner vertex holds no point"))?;

    // Which end dangles: the one nearer the corner. The corner's parameter
    // on this curve comes from the geometry the curve already has.
    let head = geometry.point_at(range.0, tol)?;
    let tail = geometry.point_at(range.1, tol)?;
    let t_corner = parameter_near(&geometry, corner_point, tol)?;
    let (vertices, new_range) = {
        // Storage order, deliberately: the range is the stored curve's, and
        // `edge_vertices` would swap the pair for a reversed use.
        let bounds = model.children_of(edge)?;
        let (Some(va), Some(vb)) = (bounds.first().cloned(), bounds.last().cloned()) else {
            ogeom_bail!(Construction, "a dangling edge has no vertices");
        };
        if head.distance(corner_point) <= tail.distance(corner_point) {
            ((corner.clone(), vb), (t_corner, range.1))
        } else {
            ((va, corner.clone()), (range.0, t_corner))
        }
    };
    if new_range.1 <= new_range.0 {
        ogeom_bail!(
            Construction,
            "extending an edge to its corner inverted its range; the corner \
             sits on the wrong side of the edge"
        );
    }
    // A segment's stored domain ends at its own vertices. The extension is
    // the same line over a wider window.
    let geometry = match geometry {
        Curve::Line(line) => {
            let (lo, hi) = ogeom_geom::Curve3d::domain(&line);
            Curve::Line(ogeom_geom::LineCurve::over(
                line.axis(),
                lo.min(new_range.0),
                hi.max(new_range.1),
            )?)
        }
        other => other,
    };
    // The corner was found on this curve within a thousand confusion
    // distances of it (`corner_on_edge`), and stands there on the other
    // curves it was made from: it holds this one at the gap measured.
    let gap = geometry.point_at(t_corner, tol)?.distance(corner_point);
    if gap > tol.confusion() {
        model.widen(
            corner,
            ogeom_core::Tolerance::new_in(gap + tol.confusion(), tol)?,
        )?;
    }
    let built = make_edge_between(model, geometry, new_range, &vertices.0, &vertices.1, tol)?;
    extended.insert(edge.node(), built.shape.clone());
    Ok(built.shape)
}

/// The corner's parameter on a curve, by closed form where one exists and by
/// projection where not.
fn parameter_near(curve: &Curve, p: Point, tol: Tolerances) -> OgeomResult<f64> {
    match curve {
        Curve::Line(line) => {
            let axis = line.axis();
            Ok((p - axis.location).dot(axis.direction.vector()))
        }
        Curve::Circle(c) => {
            let local = c.circle().frame().to_local(p);
            Ok(local.y.atan2(local.x).rem_euclid(core::f64::consts::TAU))
        }
        _ => Ok(ogeom_algo::project_on_curve(curve, p, 64, tol)?.parameter),
    }
}

fn nearest_distance(curve: &Curve, p: Point, tol: Tolerances) -> f64 {
    ogeom_algo::project_on_curve(curve, p, 32, tol).map_or(f64::INFINITY, |pr| pr.distance)
}

fn edge_length(model: &Model, edge: &Shape, tol: Tolerances) -> OgeomResult<f64> {
    let Some((curve, range)) = model
        .node(edge)
        .and_then(|n| n.data().as_edge())
        .and_then(|d| match d.curve3d()? {
            ogeom_topo::EdgeRepr::Curve3d { curve, range, .. } => Some((*curve, *range)),
            _ => None,
        })
    else {
        return Ok(0.0);
    };
    let Some(geometry) = model.geometry().curve(curve) else {
        return Ok(0.0);
    };
    ogeom_algo::curve_length(geometry, range, tol)
}
