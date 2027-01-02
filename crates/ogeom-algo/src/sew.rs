//! Joining loose topology: ordering a bag of edges into a wire, and sewing free
//! faces into a shell.
//!
//! Both exist because geometry arrives disconnected. An imported file gives a
//! pile of faces that *touch* but share nothing; a sketch gives edges in
//! whatever order they were drawn. Topologically these are unrelated pieces,
//! and every algorithm that walks a boundary treats them that way: a shell of
//! faces that merely abut has a free edge everywhere two of them meet, encloses
//! no volume, and cannot be classified against.
//!
//! # Sewing is a topological operation, not a geometric one
//!
//! It does not move anything. Two edges within tolerance of each other are
//! decided to be *one* edge, and every face that used either uses that one,
//! so the shell closes because the topology says so, not because the geometry
//! was nudged until it did. A version that moved geometry to close gaps would
//! be a repair, would need to decide which of two positions is right, and would
//! quietly invalidate every tolerance in the neighbourhood.
//!
//! What it will not do is claim a closure it did not achieve. Faces that do not
//! meet within tolerance stay in separate shells, and the result says how many
//! there are.

use ogeom_core::diag::{self, Channel};
use ogeom_core::{FastMap, FastSet};

use ogeom_core::{OgeomResult, Tolerances, ogeom_bail};
use ogeom_geom::Curve3d;
use ogeom_math::Point;
use ogeom_topo::{
    EdgeData, EdgeRepr, Filter, Location, Model, NodeData, Orientation, SameKey, Shape, ShapeType,
    TShapeId, VertexData, explore, explore_unique,
};

use crate::bins::Bins;
use crate::build::{edge_vertices, make_face_placed_on, make_shell, make_wire};
use crate::history::{Built, History};

/// Roles sewing assigns.
pub mod roles {
    use ogeom_core::Role;

    /// An edge that two faces were found to share.
    pub const SEWN_EDGE: Role = Role::op_defined(40);
    /// A face rebuilt on shared edges.
    pub const SEWN_FACE: Role = Role::op_defined(41);
}

/// Put a bag of edges into an order that walks them end to end.
///
/// Reverses an edge where the chain reaches its far end first, so the result is
/// a path rather than a set. [`make_wire`] then accepts it: it checks that
/// consecutive edges meet, and a bag in the order it happened to be built in
/// almost never does.
///
/// Follows the chain from one end. Where an end meets more than two edges the
/// path is genuinely ambiguous (that is a branching network, not a wire), and
/// this refuses rather than picking one, because picking one silently discards
/// the branch nobody asked it to drop.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if the list is
/// empty, an edge is unbounded, the edges do not form a single connected path,
/// or a vertex joins three or more of them.
pub fn order_edges(model: &Model, edges: &[Shape], tol: Tolerances) -> OgeomResult<Vec<Shape>> {
    order_within(model, edges, tol.confusion())
}

/// [`order_edges`], two ends meeting where they lie within `reach` of each
/// other.
fn order_within(model: &Model, edges: &[Shape], reach: f64) -> OgeomResult<Vec<Shape>> {
    if edges.is_empty() {
        ogeom_bail!(Construction, "there are no edges to order");
    }
    if edges.len() == 1 {
        return Ok(edges.to_vec());
    }

    let mut ends = Vec::with_capacity(edges.len());
    for edge in edges {
        let Some((start, finish)) = edge_vertices(model, edge)? else {
            ogeom_bail!(
                Construction,
                "an unbounded edge cannot be shown to join anything"
            );
        };
        ends.push((placed(model, &start)?, placed(model, &finish)?));
    }

    // How many edge-ends meet at each position. Three is a branch, and a branch
    // has no single walk through it.
    for i in 0..edges.len() {
        for at in [ends[i].0, ends[i].1] {
            let meeting = ends
                .iter()
                .filter(|(a, b)| a.is_within(at, reach) || b.is_within(at, reach))
                .count();
            if meeting > 2 {
                ogeom_bail!(
                    Construction,
                    "{meeting} edges meet at {at:?}; that is a branching \
                     network rather than a wire, and choosing a path through it \
                     would silently drop the branches not chosen"
                );
            }
        }
    }

    // Start from a free end if there is one, so an open chain comes out running
    // the way it reads. A closed loop has none, and any edge will do. A free
    // end at an edge's start is taken first, so a chain whose edges all run
    // one way keeps their direction; only where every free end is an edge's
    // finish does the walk leave along that edge backwards.
    let free = |i: usize, at: Point| {
        !ends
            .iter()
            .enumerate()
            .any(|(j, (a, b))| j != i && (a.is_within(at, reach) || b.is_within(at, reach)))
    };
    let (start, backwards) = (0..edges.len())
        .find(|&i| free(i, ends[i].0))
        .map(|i| (i, false))
        .or_else(|| {
            (0..edges.len())
                .find(|&i| free(i, ends[i].1))
                .map(|i| (i, true))
        })
        .unwrap_or((0, false));

    let mut used = vec![false; edges.len()];
    let mut out = Vec::with_capacity(edges.len());
    used[start] = true;
    let origin = if backwards {
        ends[start].1
    } else {
        ends[start].0
    };
    let mut at = if backwards {
        out.push(edges[start].reversed());
        ends[start].0
    } else {
        out.push(edges[start].clone());
        ends[start].1
    };

    while out.len() < edges.len() {
        let mut stepped = false;
        for i in 0..edges.len() {
            if used[i] {
                continue;
            }
            let (a, b) = ends[i];
            if a.is_within(at, reach) {
                out.push(edges[i].clone());
                at = b;
            } else if b.is_within(at, reach) {
                // The chain arrived at this edge's far end, so it is walked
                // backwards. Reversing the occurrence is what keeps the wire a
                // path; leaving it would make `make_wire` report a gap that is
                // really a direction.
                out.push(edges[i].reversed());
                at = a;
            } else {
                continue;
            }
            used[i] = true;
            stepped = true;
            break;
        }
        if !stepped {
            let gap = (0..edges.len())
                .filter(|&i| !used[i])
                .flat_map(|i| [ends[i].0, ends[i].1])
                .flat_map(|p| [at.distance(p), origin.distance(p)])
                .fold(f64::INFINITY, f64::min);
            ogeom_bail!(
                Construction,
                "the edges do not form one connected path: {} of {} could not \
                 be reached from the first; the nearest end left is {gap:.3e} \
                 from the path's ends, farther than {reach:.3e}",
                edges.len() - out.len(),
                edges.len()
            );
        }
    }
    Ok(out)
}

/// Build a wire from edges in any order.
///
/// [`order_edges`] then [`make_wire`].
///
/// # Errors
///
/// As [`order_edges`] and [`make_wire`].
pub fn make_wire_unordered(
    model: &mut Model,
    edges: &[Shape],
    tol: Tolerances,
) -> OgeomResult<Built> {
    let ordered = order_edges(model, edges, tol)?;
    make_wire(model, &ordered, tol)
}

/// Order `edges` end to end and build one wire from them, where two
/// consecutive ends that are different vertices lie within `weld` of each
/// other, rebuilding the edges on one vertex there.
///
/// The edges may come from different sources: an edge of one solid and an
/// edge of another, or a solid's edge and a freshly built curve, each with
/// its own vertices. Where two consecutive ends are different vertices
/// within `weld`, a new vertex replaces both, at the point of the earlier
/// edge's end in the walk, its tolerance widened to hold both vertices
/// (their own tolerances included) and both curves' ends. Each edge with an end
/// welded is rebuilt on the new vertex, its data carried over whole; the
/// edges given, and the shapes they belong to, are left as they were. The
/// last edge's end is welded to the first edge's start the same way where
/// they lie within `weld`, closing the wire. Ends that are one vertex
/// already are kept.
///
/// The history reports each rebuilt edge, and each welded vertex, modified
/// into its new one, and every edge given generating the wire.
///
/// `weld` should be well under the shortest edge: an edge whose own two
/// ends lie within it is refused, since welding would close it on itself.
/// A `weld` below the confusion distance is read as the confusion
/// distance.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if
/// `weld` is negative or not finite, an edge's two ends are different
/// vertices within `weld` of each other, or as [`order_edges`] with ends
/// compared within `weld` (two consecutive ends further apart than `weld`
/// fail there, naming the gap), and as [`make_wire`].
pub fn make_wire_welded(
    model: &mut Model,
    edges: &[Shape],
    weld: f64,
    tol: Tolerances,
) -> OgeomResult<Built> {
    if !weld.is_finite() || weld < 0.0 {
        ogeom_bail!(
            Construction,
            "a weld distance of {weld} is not a finite, non-negative length"
        );
    }
    let reach = weld.max(tol.confusion());
    for (i, edge) in edges.iter().enumerate() {
        if let Some((start, finish)) = edge_vertices(model, edge)?
            && !start.is_same(&finish)
            && !crate::build::one_point(model, &start, &finish, tol)?
        {
            let gap = placed(model, &start)?.distance(placed(model, &finish)?);
            if gap <= reach {
                ogeom_bail!(
                    Construction,
                    "edge {i}'s two ends lie {gap:.3e} apart, within the weld of \
                     {reach:.3e}; welding them would close the edge on itself"
                );
            }
        }
    }
    let ordered = order_within(model, edges, reach)?;
    let n = ordered.len();
    let mut joins: Vec<(usize, usize)> = (1..n).map(|k| (k - 1, k)).collect();
    if n > 1 {
        joins.push((n - 1, 0));
    }

    // Per ordered edge, the vertices replaced on it: old node to new vertex.
    let mut moved: Vec<Vec<(TShapeId, Shape)>> = vec![Vec::new(); n];
    let mut history = History::new();
    for (k, l) in joins {
        let (Some((_, end)), Some((start, _))) = (
            edge_vertices(model, &ordered[k])?,
            edge_vertices(model, &ordered[l])?,
        ) else {
            ogeom_bail!(
                Construction,
                "an unbounded edge cannot be shown to join anything"
            );
        };
        if end.is_same(&start) || crate::build::one_point(model, &end, &start, tol)? {
            continue;
        }
        let (p, q) = (placed(model, &end)?, placed(model, &start)?);
        if !p.is_within(q, reach) {
            // Only the closing join can be apart: the path is open there.
            continue;
        }
        // At the earlier edge's end, so an edge of a solid picked first
        // keeps its corner where it is.
        let at = p;
        let mut hold = 0.0_f64;
        for (vertex, point) in [(&end, p), (&start, q)] {
            let own = model
                .node(vertex)
                .and_then(|node| node.data().as_vertex())
                .map_or(0.0, |data| data.tolerance.get());
            hold = hold.max(at.distance(point) + own);
        }
        for (edge, last) in [(&ordered[k], true), (&ordered[l], false)] {
            if let Some((curve, (s, t))) = crate::build::placed_edge_curve(model, edge, tol)? {
                let forward = edge.orientation() != Orientation::Reversed;
                let u = if forward == last { t } else { s };
                hold = hold.max(at.distance(curve.point_at(u, tol)?));
            }
        }
        let vertex = model.add_vertex(VertexData::with_tolerance_in(at, hold, tol)?);
        history.modify(&end, vertex.clone());
        history.modify(&start, vertex.clone());
        moved[k].push((end.node(), vertex.clone()));
        moved[l].push((start.node(), vertex));
    }

    let mut rebuilt = Vec::with_capacity(n);
    for (edge, moves) in ordered.iter().zip(&moved) {
        if moves.is_empty() {
            rebuilt.push(edge.clone());
            continue;
        }
        let fresh = rebuild_on(model, edge, moves, tol)?;
        history.modify(edge, fresh.clone());
        rebuilt.push(fresh);
    }
    let wire = make_wire(model, &rebuilt, tol)?.shape;
    for edge in edges {
        history.generate(edge, wire.clone());
    }
    Ok(Built::new(wire, history))
}

/// `edge` built again with each of its vertices named in `moves` replaced
/// by its new vertex, in the same orientation. An edge placed where it
/// stands keeps its data whole; a placed one is rebuilt on its curve where
/// it stands, its tolerance kept.
fn rebuild_on(
    model: &mut Model,
    edge: &Shape,
    moves: &[(TShapeId, Shape)],
    tol: Tolerances,
) -> OgeomResult<Shape> {
    let Some(node) = model.node(edge) else {
        ogeom_bail!(Dangling, "edge is not in this model");
    };
    let NodeData::Edge(data) = node.data().clone() else {
        ogeom_bail!(Construction, "expected an edge");
    };
    let swap = |b: &Shape| match moves.iter().find(|(old, _)| *old == b.node()) {
        Some((_, new)) => Shape::new(new.node(), Location::identity(), b.orientation()),
        None => b.clone(),
    };
    let fresh = if edge.location().is_identity() {
        let bounds: Vec<Shape> = node.children().iter().map(swap).collect();
        model.add_edge(*data, &bounds)?
    } else {
        let Some((curve, range)) = crate::build::placed_edge_curve(model, edge, tol)? else {
            ogeom_bail!(
                Construction,
                "a placed edge with no curve cannot be rebuilt"
            );
        };
        let bounds: Vec<Shape> = model
            .children_of(&edge.oriented(Orientation::Forward))?
            .iter()
            .map(swap)
            .collect();
        let id = model.geometry_mut().add_curve(curve);
        let mut fresh = EdgeData::on_curve_in(id, Location::identity(), range, tol);
        fresh.widen(data.tolerance);
        model.add_edge(fresh, &bounds)?
    };
    Ok(if edge.orientation() == Orientation::Reversed {
        fresh.reversed()
    } else {
        fresh
    })
}

/// What sewing produced.
#[derive(Debug, Clone)]
pub struct Sewn {
    /// One shell per connected group of faces.
    ///
    /// More than one means the faces did not all meet. That is reported rather
    /// than papered over: a single shell containing disconnected pieces would
    /// claim a closure that is not there.
    pub shells: Vec<Shape>,
    /// How many pairs of edges were found to be the same edge.
    pub joined: usize,
    /// Edges still used by exactly one face after sewing, each where it
    /// stands: placed as the face holding it places it.
    ///
    /// Zero means every shell is closed. Anything else is the boundary that
    /// remains, and a caller that needs a solid needs this to be empty.
    pub free_edges: Vec<Shape>,
    /// History, as every operation reports.
    pub history: History,
}

impl Sewn {
    /// The edges two faces of a shell both walk the same way, in shell
    /// order: none where every face keeps its material on the left of its
    /// rings.
    ///
    /// Sewing turns faces until every edge two of them share is walked once
    /// each way, so an edge named here belongs to a shell that admits no
    /// such orientation (a band with a half twist), whose faces sewing left
    /// as given.
    ///
    /// # Errors
    ///
    /// [`OgeomError::Dangling`](ogeom_core::OgeomError::Dangling) if a shell
    /// is not in `model`.
    pub fn edges_walked_one_way(&self, model: &Model) -> OgeomResult<Vec<Shape>> {
        let mut out = Vec::new();
        for shell in &self.shells {
            let mut walks: FastMap<(TShapeId, Place), (Shape, usize, usize)> = FastMap::default();
            let mut order = Vec::new();
            for face in explore(model, shell, Filter::OfType(ShapeType::Face))? {
                for edge in explore(model, &face, Filter::OfType(ShapeType::Edge))? {
                    if model
                        .node(&edge)
                        .and_then(|n| n.data().as_edge())
                        .is_some_and(|d| d.degenerate)
                    {
                        continue;
                    }
                    let key = (edge.node(), standing(model, edge.location())?);
                    let walk = walks.entry(key).or_insert_with(|| {
                        order.push(key);
                        (edge.clone(), 0, 0)
                    });
                    walk.1 += 1;
                    if edge.orientation() == Orientation::Forward {
                        walk.2 += 1;
                    }
                }
            }
            out.extend(order.into_iter().filter_map(|key| {
                let (edge, count, forward) = walks.remove(&key)?;
                (count == 2 && forward != 1).then_some(edge)
            }));
        }
        Ok(out)
    }
}

/// Sew free faces into shells by finding the edges they share.
///
/// Two edges are the same edge when their ends coincide within tolerance
/// (either way round) *and* a point along them does too. The midpoint test is
/// what stops two different arcs between the same pair of vertices from being
/// merged into one, which is a real case: the two halves of a circle share both
/// ends.
///
/// Each face keeps its material on the left of its rings, so two faces
/// sharing an edge walk it opposite ways. Where two faces of a shell walk
/// a shared edge the same way, the shell's faces are turned over breadth
/// first across their shared edges until each is walked once each way,
/// keeping the orientation most of them already have (open shells too);
/// a closed shell whose faces were turned is then made to face out of the
/// volume it bounds, where it can be meshed to measure that volume. One
/// that cannot keeps the orientation most of its faces had, unmeasured;
/// [`sew_measured`] refuses it instead. A closed shell whose faces already
/// agree is kept as given, facing in or out: it may bound a void, which
/// only the solid it joins can say, and [`make_solid`](crate::make_solid)
/// turns it to face out as an outer shell or in as a void. A shell that
/// admits no such orientation (a band with a half twist) keeps its faces
/// as given, and [`Sewn::edges_walked_one_way`] names the edges that show
/// it.
///
/// Nothing is moved. See the module documentation. What the faces share
/// with other shapes is copied before the sewing edits it
/// ([`Model::unshare_each`]); the history runs from the faces given.
///
/// Edges are compared where they stand. Faces that all stand under
/// placements composing to one transform that keeps distances (one
/// location, or separate datums holding the same move, turn or mirror)
/// are sewn as stored and come back under the first face's placement,
/// each on its own surface with its own trims. Where placements differ,
/// or the transform scales, a face standing elsewhere than unplaced is
/// baked first: rebuilt with its placement in its geometry, its trims
/// derived again where its edges now stand, so the gap and the
/// tolerances stated are distances where it stands; faces all under one
/// scale that the sewing changes nothing of come back as given. A
/// placement that moves nothing ([`Location::moves_nothing`]) counts as
/// none.
///
/// A face given again where it already stands and the same way round, as
/// two copies of one shell put in one place, is another instance of it:
/// each instance keeps its own edges, and nothing of one is joined to
/// another. A face given once each way round is one wall seen from both
/// sides, as between two cells, and is sewn to both.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if `faces` is
/// empty or holds something that is not a face;
/// [`OgeomError::Dangling`](ogeom_core::OgeomError::Dangling) if a handle fails to
/// resolve.
pub fn sew(model: &mut Model, faces: &[Shape], tol: Tolerances) -> OgeomResult<Sewn> {
    sew_with(model, faces, 0.0, false, tol)
}

/// Sew faces as [`sew`] does, refusing a closed shell whose faces it
/// turned where the shell cannot be meshed to tell which way it faces.
///
/// [`sew`] keeps such a shell as most of its faces had it, which may face
/// into what it bounds. A repair that must hand back a shell facing out
/// sews with this instead.
///
/// # Errors
///
/// As [`sew`], and [`OgeomError::Construction`](ogeom_core::OgeomError::Construction)
/// if a closed shell whose faces were turned cannot be meshed.
pub fn sew_measured(model: &mut Model, faces: &[Shape], tol: Tolerances) -> OgeomResult<Sewn> {
    sew_with(model, faces, 0.0, true, tol)
}

/// Sew faces whose edges meet across a gap of up to `gap`.
///
/// As [`sew`], with two edges taken for one where their ends and middle
/// lie within `gap` of each other rather than within the confusion
/// distance: surfaces built apart (an imported sheet, a fitted fill beside
/// an exact extrusion) meet a few micrometres apart. The edge kept, and the
/// vertices it ends on, widen their tolerances to reach the edge they
/// replace, as healing does, so the shell checks clean. An edge that runs
/// along two or more shorter edges of other faces is first split where
/// their vertices meet it within `gap`, so each piece has a twin.
///
/// The widening is done in place on the given faces' own edges and
/// vertices; only what they share with other shapes is copied first. The
/// faces given therefore carry the wider tolerances afterwards, and a later
/// [`sew`] of the same faces joins what this one joined. To keep the faces
/// as they were, sew a copy of them.
///
/// # Errors
///
/// As [`sew`], and [`OgeomError::Construction`](ogeom_core::OgeomError::Construction)
/// if `gap` is not finite and non-negative.
pub fn sew_within(
    model: &mut Model,
    faces: &[Shape],
    gap: f64,
    tol: Tolerances,
) -> OgeomResult<Sewn> {
    if !(gap.is_finite() && gap >= 0.0) {
        ogeom_bail!(
            Construction,
            "the gap to sew across, {gap}, is not finite and non-negative"
        );
    }
    sew_with(model, faces, gap, false, tol)
}

/// Sew faces of which some already share their edges and vertices with
/// every neighbour and are to be passed through as they stand.
///
/// As [`sew`], with each face whose `settled` flag is set taken as already
/// sewn: it is neither compared nor rebuilt, and comes through as an exact
/// copy of itself into the shell it closes with the others. The question is
/// asked only of the other faces, so a large shell with a few faces to sew
/// costs what those few cost. Where sewing the others would move an edge or
/// a vertex a settled face holds, the faces are sewn as [`sew`] sews them,
/// all alike. Unlike [`sew`], nothing the faces share with other shapes is
/// copied first: the edges and vertices kept are edited where they stand.
///
/// # Errors
///
/// As [`sew`], and [`OgeomError::Construction`](ogeom_core::OgeomError::Construction)
/// if `settled` does not hold one flag per face.
pub fn sew_around(
    model: &mut Model,
    faces: &[Shape],
    settled: &[bool],
    tol: Tolerances,
) -> OgeomResult<Sewn> {
    sew_around_within(model, faces, settled, 0.0, tol)
}

/// Sew faces of which some are settled, as [`sew_around`], across a gap of
/// up to `gap` as [`sew_within`] sews: the edge kept, and the vertices it
/// ends on, widen to reach the edge they replace.
///
/// # Errors
///
/// As [`sew_around`], and [`OgeomError::Construction`](ogeom_core::OgeomError::Construction)
/// if `gap` is not finite and non-negative.
pub fn sew_around_within(
    model: &mut Model,
    faces: &[Shape],
    settled: &[bool],
    gap: f64,
    tol: Tolerances,
) -> OgeomResult<Sewn> {
    sew_around_kept_apart(model, faces, settled, gap, &|_, _| false, tol)
}

/// Sew faces as [`sew_around_within`] does, never joining two vertices
/// `apart` names, nor taking two edges for one where that would join them.
///
/// `apart` is asked of two vertex nodes the faces hold, the order
/// unspecified. It tells the sewing what the faces' maker knows and the
/// vertices' tolerances do not: two corners a hair apart, each within the
/// other's tolerance, that stand on faces apart.
///
/// # Errors
///
/// As [`sew_around_within`].
pub fn sew_around_kept_apart(
    model: &mut Model,
    faces: &[Shape],
    settled: &[bool],
    gap: f64,
    apart: KeptApart<'_>,
    tol: Tolerances,
) -> OgeomResult<Sewn> {
    if !(gap.is_finite() && gap >= 0.0) {
        ogeom_bail!(
            Construction,
            "the gap to sew across, {gap}, is not finite and non-negative"
        );
    }
    if settled.len() != faces.len() {
        ogeom_bail!(
            Construction,
            "{} settled flags for {} faces; one flag per face",
            settled.len(),
            faces.len()
        );
    }
    check_faces(model, faces)?;
    model.begin_operation();
    if let Some(sewn) = sew_faces(model, faces, settled, gap, false, apart, tol)? {
        return Ok(sewn);
    }
    let none = vec![false; faces.len()];
    match sew_faces(model, faces, &none, gap, false, apart, tol)? {
        Some(sewn) => Ok(sewn),
        None => ogeom_bail!(
            Construction,
            "sewing with no face settled moved a settled face"
        ),
    }
}

/// Which two vertex nodes a sewing must keep apart; see
/// [`sew_around_kept_apart`].
pub type KeptApart<'a> = &'a (dyn Fn(TShapeId, TShapeId) -> bool + Sync);

fn check_faces(model: &Model, faces: &[Shape]) -> OgeomResult<()> {
    if faces.is_empty() {
        ogeom_bail!(Construction, "there are no faces to sew");
    }
    for face in faces {
        if model.kind_of(face)? != ShapeType::Face {
            ogeom_bail!(Construction, "sewing joins faces");
        }
    }
    Ok(())
}

fn sew_with(
    model: &mut Model,
    faces: &[Shape],
    gap: f64,
    measured: bool,
    tol: Tolerances,
) -> OgeomResult<Sewn> {
    check_faces(model, faces)?;
    model.begin_operation();
    // Sewing widens and describes the edges and vertices it keeps where
    // they stand, so what other shapes hold as well is copied first, a
    // face held whole included; the history runs from the faces given.
    let given = faces;
    let faces = model.unshare_each(given)?.shapes;
    let none = vec![false; faces.len()];
    let Some(mut sewn) = sew_faces(model, &faces, &none, gap, measured, &|_, _| false, tol)? else {
        ogeom_bail!(
            Construction,
            "sewing with no face settled moved a settled face"
        );
    };
    let mut copied = History::new();
    for (given, face) in given.iter().zip(&faces) {
        if given.node() != face.node() {
            copied.copy(given, face.clone());
        }
    }
    if !copied.is_empty() {
        sewn.history = copied.then(&sewn.history);
    }
    Ok(sewn)
}

/// The sewing itself, the faces flagged `settled` passed through as they
/// stand; `None` where sewing the others would move an edge or a vertex a
/// settled face holds.
fn sew_faces(
    model: &mut Model,
    all: &[Shape],
    settled: &[bool],
    gap: f64,
    measured: bool,
    apart: KeptApart<'_>,
    tol: Tolerances,
) -> OgeomResult<Option<Sewn>> {
    if let Some(at) = one_placement(model, all)? {
        return sew_where_stored(model, all, settled, gap, measured, apart, &at, tol);
    }
    let reach = gap.max(tol.confusion());
    let originals: Vec<Shape> = all
        .iter()
        .zip(settled)
        .filter(|(_, settled)| !**settled)
        .map(|(face, _)| face.clone())
        .collect();
    // What the settled faces hold, which the sewing of the others must
    // leave where it is.
    let mut held_edges: FastSet<TShapeId> = FastSet::default();
    let mut held_vertices: FastSet<TShapeId> = FastSet::default();
    for (face, _) in all.iter().zip(settled).filter(|(_, settled)| **settled) {
        for edge in explore_unique(model, face, ShapeType::Edge)? {
            held_edges.insert(edge.node());
        }
        for vertex in explore_unique(model, face, ShapeType::Vertex)? {
            held_vertices.insert(vertex.node());
        }
    }

    // Sewing tells edges apart by their nodes, so one node placed twice (a
    // prism's far end edges are its profile's, carried along it by a
    // location) would be read as one edge where it stands first. A face
    // holding such a node is baked: rebuilt with its placements in its
    // geometry, every edge a node of its own where it stands.
    // Faces all under one scaled placement are baked for their tolerances'
    // sake alone; where the sewing then changes nothing of them, they come
    // back as given, each instance's faces still the definition's.
    let scaled_alone = common_place(model, &originals)?.is_some_and(|at| !at.is_rigid());
    let (mut baked, instances) = unshared(model, &originals, tol)?;
    let mut cut = false;
    if gap > 0.0 {
        let whole = split_at_vertices(model, &baked, &instances, reach, tol)?;
        cut = whole != baked;
        baked = whole;
    }
    let faces = baked.as_slice();
    // Which instance each edge and vertex is of: nothing of one instance is
    // merged with anything of another, coincident as they are.
    let mut instance_of: FastMap<TShapeId, usize> = FastMap::default();
    for (face, &instance) in faces.iter().zip(&instances) {
        if instance == 0 {
            continue;
        }
        for kind in [ShapeType::Edge, ShapeType::Vertex] {
            for sub in explore_unique(model, face, kind)? {
                instance_of.insert(sub.node(), instance);
            }
        }
    }
    let instance = |id: TShapeId| instance_of.get(&id).copied().unwrap_or(0);

    // Vertices first, and this is not an optimisation; it is what makes the
    // rest work. Deciding that two edges are one edge leaves the *neighbouring*
    // edges ending at the vertices they always had, which sit at the same
    // places as the survivor's but are different nodes. A wire built from that
    // mixture is reported to have a gap, because it has one: `is_same_position`
    // asks whether one node appears at two placements, which is the right
    // question and not this one.
    let mut vertices = merge_vertices(model, faces, &instance, reach, apart, tol)?;
    // Two edges decided to be one must end on the same vertices, or the
    // faces that bounded the dropped one keep its neighbours ending where
    // the dropped one did, and their wires open. Twins whose ends are still
    // two vertices (each within its own span of the other edge's end, not
    // of the other vertex) have those vertices joined, and the edges are
    // rebuilt on them and matched again.
    let mut rounds = 0;
    let (rebuilt_edges, mut merged, mut joined) = loop {
        let rebuilt_edges = rebuild_edges(model, faces, &vertices)?;

        // Every distinct edge node used by the faces, with the geometry that
        // decides whether two of them are the same edge.
        let mut catalogue: Vec<(TShapeId, Fingerprint)> = Vec::new();
        let mut of_instance: FastMap<TShapeId, usize> = FastMap::default();
        let mut catalogued: FastSet<TShapeId> = FastSet::default();
        for face in faces {
            for edge in explore_unique(model, face, ShapeType::Edge)? {
                let at = instance(edge.node());
                let id = rebuilt_edges
                    .get(&edge.node())
                    .copied()
                    .unwrap_or(edge.node());
                if !catalogued.insert(id) {
                    continue;
                }
                if at > 0 {
                    of_instance.insert(id, at);
                }
                if let Some(mut print) = fingerprint(model, &Shape::of(id), tol)? {
                    // Every comparison honours an edge's width, so the gap
                    // sewn across is carried as one.
                    print.width = print.width.max(reach);
                    print.ends = print.ends.map(|w| w.max(reach));
                    catalogue.push((id, print));
                }
            }
        }

        // Which node each edge is decided to *be*, and whether it runs the other
        // way from the one it replaced.
        let mut merged: FastMap<TShapeId, (TShapeId, bool)> = FastMap::default();
        let mut joined = 0;
        let instances = catalogue
            .iter()
            .map(|(id, _)| of_instance.get(id).copied().unwrap_or(0))
            .collect();
        let starts = StartBins::new(&catalogue, instances, tol);
        let groups = Groups::of(&vertices);
        for i in 0..catalogue.len() {
            if merged.contains_key(&catalogue[i].0) {
                continue;
            }
            for j in starts.twin_candidates(&catalogue, i) {
                if merged.contains_key(&catalogue[j].0)
                    || of_instance.get(&catalogue[i].0) != of_instance.get(&catalogue[j].0)
                {
                    continue;
                }
                let Some(flipped) = catalogue[i].1.same_as(&catalogue[j].1, tol)? else {
                    continue;
                };
                if twins_kept_apart(
                    model,
                    catalogue[i].0,
                    catalogue[j].0,
                    flipped,
                    &groups,
                    apart,
                ) {
                    continue;
                }
                // The survivor answers for both descriptions of the edge,
                // and its vertices must reach the twin's ends: two fingerprints
                // that matched within their stated widths may still disagree by
                // more than a fresh vertex's tolerance, and the disagreement is
                // recorded where the data model records it.
                let (kept_fp, dropped_fp) = (catalogue[i].1.clone(), catalogue[j].1.clone());
                let survivor = Shape::of(catalogue[i].0);
                let ends = if flipped {
                    [
                        (kept_fp.start, dropped_fp.end),
                        (kept_fp.end, dropped_fp.start),
                    ]
                } else {
                    [
                        (kept_fp.start, dropped_fp.start),
                        (kept_fp.end, dropped_fp.end),
                    ]
                };
                let bounds = model.children_of(&survivor)?;
                for vertex in &bounds {
                    if let Some(data) = model.node(vertex).and_then(|n| n.data().as_vertex()) {
                        let at = data.point;
                        let mut need = data.tolerance.get();
                        for (a, b) in &ends {
                            if at.distance(*a) <= need.max(tol.confusion() * 1e2) {
                                need = need.max(a.distance(*b) + tol.confusion());
                            }
                        }
                        if need > data.tolerance.get()
                            && let Some(node) = model.node_mut(vertex)
                            && let NodeData::Vertex(v) = node.data_mut()
                        {
                            v.tolerance = v.tolerance.widen_to(need);
                        }
                    }
                }
                // Across a gap, the kept edge answers for where the dropped
                // one ran: its tolerance reaches the farthest of the dropped
                // edge's ends and middle from it.
                if gap > 0.0 {
                    let mut need = 0.0_f64;
                    for p in [dropped_fp.start, dropped_fp.middle, dropped_fp.end] {
                        need = need.max(kept_fp.off(p, tol)?);
                    }
                    let need = need + tol.confusion();
                    // Its vertices with it: none is held tighter than an
                    // edge it bounds.
                    model.widen(&survivor, ogeom_core::Tolerance::new_in(need, tol)?)?;
                }
                merged.insert(catalogue[j].0, (catalogue[i].0, flipped));
                joined += 1;
            }
        }
        let apart = twin_ends_apart(model, &merged)?;
        if apart.is_empty() || rounds == 3 {
            break (rebuilt_edges, merged, joined);
        }
        rounds += 1;
        for (gone, keep) in apart {
            join_vertex(model, &mut vertices, gone, keep, tol)?;
        }
    };
    // A settled face keeps its edges and vertices, so none of them may be
    // merged away or rebuilt.
    if vertices.keys().any(|v| held_vertices.contains(v))
        || rebuilt_edges.keys().any(|e| held_edges.contains(e))
        || merged.keys().any(|e| held_edges.contains(e))
    {
        return Ok(None);
    }

    // The survivor has to carry the pcurves of the edge it replaced, or the
    // face that used the replaced one loses its description in parameter space
    // and stops being triangulable.
    //
    // Carrying is not copying. When the merge *flipped* (the two edges run
    // opposite ways), the dropped edge's pcurve traverses the shared points
    // backwards relative to the survivor's own curve, and copied unchanged it
    // makes the survivor's face walk one edge of its boundary the wrong way:
    // the parameter-space ring zigzags to zero area and the face stops being
    // triangulable. The pcurve is consumed by *proportional* same-parameter
    // mapping, so reversing its traversal exactly is swapping the stored
    // range's ends.
    //
    // Nor is it copying when the two edges describe one curve at different
    // paces: a fitted rim against the exact circle it traces, which the
    // match admits by asking each middle to lie on the other's stretch. The
    // dropped edge's pcurve is same-parameter with the *dropped* curve; on
    // the survivor's parameter it drifts along the edge, and a face walks
    // its boundary off the vertex it shares. Such a pcurve is refitted at
    // the survivor's own parameters: the survivor's point at each, found
    // on the dropped curve, read through the pcurve into the chart.
    // In a fixed order: this adds pcurves to the geometry tables and
    // appends to survivors' representations, and a map's order would make
    // both differ from run to run.
    let mut carries: Vec<(TShapeId, (TShapeId, bool))> =
        merged.iter().map(|(d, k)| (*d, *k)).collect();
    carries.sort_by_key(|(dropped, _)| dropped.index());
    for (dropped, (kept, flipped)) in carries {
        let carried: Vec<EdgeRepr> = model
            .node_by_id(dropped)
            .and_then(|n| n.data().as_edge())
            .map(|d| {
                d.representations
                    .iter()
                    .filter(|r| r.is_parametric())
                    .cloned()
                    .collect()
            })
            .unwrap_or_default();
        if carried.is_empty() {
            continue;
        }
        let survivor = Shape::of(kept);
        let Some((paced, missed)) = repaced_carry(
            model,
            &Shape::of(dropped),
            &survivor,
            flipped,
            &carried,
            reach,
            tol,
        )?
        else {
            // The dropped edge's pcurves, carried to the survivor's pace,
            // run elsewhere than the survivor does: the two are not one
            // edge, and each stays with its own faces.
            merged.remove(&dropped);
            joined -= 1;
            continue;
        };
        let off = carried_off(model, &survivor, &paced, tol)?;
        // A face finds an edge's pcurve by its surface, so a carried pcurve
        // on a surface the survivor already holds one on must run where
        // that one does, to within what the survivor will state: a face on
        // the surface reads the first. Where they part further (two edges
        // that agree only within a vertex widened at one of their ends),
        // the two are not one edge on that surface.
        let stated = Some(off.map_or(missed, |o| o.max(missed)));
        if parts_from_own(model, &survivor, &paced, stated, tol)? {
            merged.remove(&dropped);
            joined -= 1;
            continue;
        }
        let Some(node) = model.node_mut(&survivor) else {
            ogeom_bail!(Dangling, "an edge is not in this model");
        };
        let NodeData::Edge(data) = node.data_mut() else {
            ogeom_bail!(Construction, "edge node holds no edge data");
        };
        let off = if missed > data.tolerance.get() {
            Some(off.map_or(missed, |o| o.max(missed)))
        } else {
            off
        };
        for repr in paced {
            data.add(repr);
        }
        // Two edges a little apart (a fitted section beside the circle it
        // hugs) are one edge to their ends' tolerances, and the survivor's
        // curve then stands off the twin's pcurves by up to the gap between
        // them. The survivor states that gap, and its vertices hold it,
        // with the smallest tolerance as margin: a fuzzy sew's confusion
        // is its fuzz.
        if let Some(off) = off {
            model.widen(
                &survivor,
                ogeom_core::Tolerance::new_in(off + tol.least_tolerance(), tol)?,
            )?;
        }
    }

    // One map from every original edge to what it becomes: rebuilt onto merged
    // vertices, then possibly merged with a coincident twin.
    let mut substitution: FastMap<TShapeId, (TShapeId, bool)> = FastMap::default();
    for (original, rebuilt) in &rebuilt_edges {
        let (final_id, flipped) = merged.get(rebuilt).copied().unwrap_or((*rebuilt, false));
        substitution.insert(*original, (final_id, flipped));
    }
    for (dropped, kept) in &merged {
        substitution.entry(*dropped).or_insert(*kept);
    }
    // An edge whose two ends were merged into one vertex, all of it within
    // the reach of that vertex, has shrunk to the point: no ring walks it.
    let mut collapsed: FastSet<TShapeId> = FastSet::default();
    for (original, rebuilt) in &rebuilt_edges {
        let ends = |id: TShapeId| -> Option<(TShapeId, TShapeId)> {
            let children = model.node_by_id(id)?.children();
            Some((children.first()?.node(), children.last()?.node()))
        };
        let (Some((a, b)), Some((c, d))) = (ends(*original), ends(*rebuilt)) else {
            continue;
        };
        if a == b || c != d {
            continue;
        }
        let Some(print) = fingerprint(model, &Shape::of(*rebuilt), tol)? else {
            continue;
        };
        let at = placed(model, &Shape::of(c))?;
        let held = model
            .node_by_id(c)
            .and_then(|n| n.data().as_vertex())
            .map_or(0.0, |v| v.tolerance.get())
            .max(reach);
        let points = [
            print.start,
            print.middle,
            print.end,
            print.quarters[0],
            print.quarters[1],
        ];
        if points.iter().all(|p| p.distance(at) <= held) {
            let (id, _) = substitution
                .get(original)
                .copied()
                .unwrap_or((*rebuilt, false));
            collapsed.insert(id);
        }
    }

    let as_given = scaled_alone
        && !cut
        && vertices.is_empty()
        && merged.is_empty()
        && rebuilt_edges.is_empty()
        && collapsed.is_empty();

    let mut history = History::new();
    let mut rebuilt = Vec::with_capacity(all.len());
    // Each rebuilt face's original, and whether it is that original's copy.
    let mut sources: Vec<(Shape, bool)> = Vec::with_capacity(all.len());
    let mut sewing = faces.iter().zip(&originals);
    for (face, settled) in all.iter().zip(settled) {
        if *settled {
            // Its edges and vertices stay as they were: the face is its own
            // copy.
            model.set_derived(face, std::slice::from_ref(face), roles::SEWN_FACE)?;
            rebuilt.push(face.clone());
            sources.push((face.clone(), true));
            continue;
        }
        let Some((face, original)) = sewing.next() else {
            ogeom_bail!(Construction, "a face to sew was lost");
        };
        if as_given {
            model.set_derived(original, std::slice::from_ref(original), roles::SEWN_FACE)?;
            rebuilt.push(original.clone());
            sources.push((original.clone(), true));
            continue;
        }
        let Some((sewn, whole)) = rebuild_face(model, face, &substitution, &collapsed, tol)? else {
            history.delete(original);
            continue;
        };
        model.set_derived(&sewn, std::slice::from_ref(original), roles::SEWN_FACE)?;
        // Moved onto the shared edges with every ring kept, the face is the
        // same face: a copy, on its own surface within its own boundary.
        rebuilt.push(sewn);
        sources.push((original.clone(), whole && face == original));
    }

    for face in &rebuilt {
        seam_walked_both_ways(model, face, tol)?;
    }
    let groups = connected_groups(model, &rebuilt)?;
    let mut shells = Vec::with_capacity(groups.len());
    for group in groups {
        let members: Vec<Shape> = group.iter().map(|&i| rebuilt[i].clone()).collect();
        let mut shell = make_shell(model, &members)?.shape;
        if orient_group(model, &mut rebuilt, &group, measured, tol)? {
            let members: Vec<Shape> = group.iter().map(|&i| rebuilt[i].clone()).collect();
            shell = make_shell(model, &members)?.shape;
        }
        for &i in &group {
            let (original, copy) = &sources[i];
            // A face turned over to face out of what it bounds is the same
            // face presented the other way: changed, not copied.
            if *copy && rebuilt[i].orientation() == original.orientation() {
                history.copy(original, rebuilt[i].clone());
            } else {
                history.modify(original, rebuilt[i].clone());
            }
            history.generate(&rebuilt[i], shell.clone());
        }
        shells.push(shell);
    }

    let free_edges = free_edges(model, &rebuilt)?;
    Ok(Some(Sewn {
        shells,
        joined,
        free_edges,
        history,
    }))
}

/// The placement every face stands under, where all of them compose to
/// one rigid transform that moves something and no node is given twice:
/// the first face's. `None` where any differs, none moves, or the
/// transform scales.
fn one_placement(model: &Model, faces: &[Shape]) -> OgeomResult<Option<Location>> {
    Ok(match (faces.first(), common_place(model, faces)?) {
        (Some(first), Some(at)) if at != Place::unplaced() && at.is_rigid() => {
            Some(first.location().clone())
        }
        _ => None,
    })
}

/// Where every face stands, where all stand in one place and no node is
/// given twice; `None` otherwise.
fn common_place(model: &Model, faces: &[Shape]) -> OgeomResult<Option<Place>> {
    let Some(first) = faces.first() else {
        return Ok(None);
    };
    let at = standing(model, first.location())?;
    let mut nodes: FastSet<TShapeId> = FastSet::default();
    for face in faces {
        if !nodes.insert(face.node()) || standing(model, face.location())? != at {
            return Ok(None);
        }
    }
    Ok(Some(at))
}

/// Faces that all stand under one rigid placement, sewn where they are
/// stored and the shells placed by `at` as one.
///
/// A move, a turn, a mirror or a point mirror keeps every distance, which
/// edges meet, which way a closed shell faces and every chart, so the gap
/// and every tolerance stated read the same in the stored frame as where
/// the faces stand. The faces' own geometry is sewn as it is, with nothing
/// baked, and every face comes back under `at`, its surface and its trims
/// as they were. A scale is not taken this way: tolerances are stated in
/// the stored frame and read as distances where the shape stands.
#[allow(
    clippy::too_many_arguments,
    reason = "the sewing's inputs and the placement"
)]
fn sew_where_stored(
    model: &mut Model,
    all: &[Shape],
    settled: &[bool],
    gap: f64,
    measured: bool,
    apart: KeptApart<'_>,
    at: &Location,
    tol: Tolerances,
) -> OgeomResult<Option<Sewn>> {
    let stored: Vec<Shape> = all
        .iter()
        .map(|face| Shape::new(face.node(), Location::identity(), face.orientation()))
        .collect();
    let Some(sewn) = sew_faces(model, &stored, settled, gap, measured, apart, tol)? else {
        return Ok(None);
    };
    let place = |shape: &Shape| shape.moved(at);
    // The history runs from the faces given, to the faces as placed.
    let given: FastMap<TShapeId, &Shape> = all.iter().map(|face| (face.node(), face)).collect();
    let mut history = History::new();
    for input in sewn.history.inputs() {
        let from = match given.get(&input.node()) {
            Some(face) if input.location().is_identity() => (*face).clone(),
            _ => place(&input),
        };
        if sewn.history.is_deleted(&input) {
            history.delete(&from);
        } else if let Some(copy) = sewn.history.copy_of(&input) {
            history.copy(&from, place(copy));
        } else {
            for image in sewn.history.modified(&input) {
                history.modify(&from, place(image));
            }
        }
        for made in sewn.history.generated(&input) {
            history.generate(&from, place(made));
        }
    }
    Ok(Some(Sewn {
        shells: sewn.shells.iter().map(place).collect(),
        joined: sewn.joined,
        free_edges: sewn.free_edges.iter().map(place).collect(),
        history,
    }))
}

/// How `faces` turn so that every edge two of them walk is walked once
/// each way, and the runs of faces that edges join.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Agreement {
    /// Whether each face, by position, is to be turned.
    pub turn: Vec<bool>,
    /// The faces, by position, joined across edges with exactly two of
    /// them: each run, turned as [`Agreement::turn`] says, faces one way
    /// throughout.
    pub runs: Vec<Vec<usize>>,
}

/// Which of `faces` to turn so that every edge two of them share is walked
/// once each way, or `None` where no turning does (a band with a half
/// twist).
///
/// Each face keeps its material on the left of its rings, so two faces
/// sharing an edge agree where they walk it opposite ways, and a face
/// that walks it the way its neighbour does is turned against it. The
/// faces are oriented breadth first over their shared edges from a seed,
/// and each run of them keeps the orientation most of its faces already
/// have (its first face's on a tie). An edge with one face or more than
/// two, a degenerate edge and a seam walked both ways by its one face
/// constrain nothing. Nothing is measured: the answer is the topology's.
///
/// # Errors
///
/// [`OgeomError::Dangling`](ogeom_core::OgeomError::Dangling) if a face is
/// not in `model`.
pub fn agreeing_orientation(model: &Model, faces: &[Shape]) -> OgeomResult<Option<Agreement>> {
    // Each edge's walks, by position: which faces walk it and whether
    // forward.
    let mut walkers: FastMap<(TShapeId, ogeom_topo::Location), Vec<(usize, bool)>> =
        FastMap::default();
    for (k, face) in faces.iter().enumerate() {
        for edge in explore(model, face, Filter::OfType(ShapeType::Edge))? {
            if model
                .node(&edge)
                .and_then(|n| n.data().as_edge())
                .is_some_and(|d| d.degenerate)
            {
                continue;
            }
            walkers
                .entry((edge.node(), edge.location().clone()))
                .or_default()
                .push((k, edge.orientation() == Orientation::Forward));
        }
    }
    // Each face's neighbours across an edge with exactly two faces, and
    // whether the two must differ in sense to walk it opposite ways (they
    // must where they now walk it the same way).
    let mut across: Vec<Vec<(usize, bool)>> = vec![Vec::new(); faces.len()];
    for walks in walkers.values() {
        if let [(a, a_forward), (b, b_forward)] = walks[..]
            && a != b
        {
            let differ = a_forward == b_forward;
            across[a].push((b, differ));
            across[b].push((a, differ));
        }
    }
    let mut turn: Vec<Option<bool>> = vec![None; faces.len()];
    let mut runs = Vec::new();
    for seed in 0..faces.len() {
        if turn[seed].is_some() {
            continue;
        }
        turn[seed] = Some(false);
        let mut run = vec![seed];
        let mut queue = std::collections::VecDeque::from([seed]);
        while let Some(k) = queue.pop_front() {
            let here = turn[k].unwrap_or(false);
            for &(n, differ) in &across[k] {
                let want = here != differ;
                match turn[n] {
                    None => {
                        turn[n] = Some(want);
                        run.push(n);
                        queue.push_back(n);
                    }
                    Some(has) if has != want => return Ok(None),
                    Some(_) => {}
                }
            }
        }
        // The run keeps the orientation most of its faces have.
        let against = run.iter().filter(|&&k| turn[k] == Some(true)).count();
        if 2 * against > run.len() {
            for &k in &run {
                turn[k] = turn[k].map(|t| !t);
            }
        }
        runs.push(run);
    }
    Ok(Some(Agreement {
        turn: turn.into_iter().map(|t| t == Some(true)).collect(),
        runs,
    }))
}

/// Turn the faces of one group (indices into `faces`) as
/// [`agreeing_orientation`] says; whether any was turned. A closed group
/// whose faces were turned is then made to face out of what it bounds:
/// where its meshed volume comes out negative, every face is turned. Where
/// it cannot be meshed, `measured` refuses it, and otherwise it keeps the
/// orientation most of its faces had.
/// Where the faces admit no consistent orientation, every face is left
/// as given, and [`Sewn::edges_walked_one_way`] names the edges that say
/// so.
fn orient_group(
    model: &mut Model,
    faces: &mut [Shape],
    group: &[usize],
    measured: bool,
    tol: Tolerances,
) -> OgeomResult<bool> {
    let uses = walks(model, group.iter().map(|&i| &faces[i]))?;
    if walked_each_way(&uses) {
        return Ok(false);
    }
    let closed = uses.values().all(|(count, _)| *count >= 2);
    let members: Vec<Shape> = group.iter().map(|&i| faces[i].clone()).collect();
    let Some(agreement) = agreeing_orientation(model, &members)? else {
        return Ok(false);
    };
    if !agreement.turn.contains(&true) {
        return Ok(false);
    }
    let mut turned: Vec<Shape> = group
        .iter()
        .zip(&agreement.turn)
        .map(|(&i, t)| {
            if *t {
                faces[i].reversed()
            } else {
                faces[i].clone()
            }
        })
        .collect();
    if closed {
        let candidate = model.add_shell(&turned)?;
        match ogeom_mesh::triangulate(model, &candidate, ogeom_mesh::Deflection::default(), tol) {
            Ok(mesh) => {
                if mesh.volume() < 0.0 {
                    for face in &mut turned {
                        *face = face.reversed();
                    }
                }
            }
            Err(e) if measured => ogeom_bail!(
                Construction,
                "sewing cannot tell which way a turned closed shell faces: {e}"
            ),
            Err(_) => {}
        }
    }
    let mut changed = false;
    for (&i, face) in group.iter().zip(turned) {
        changed |= face.orientation() != faces[i].orientation();
        faces[i] = face;
    }
    Ok(changed)
}

/// The faces, each holding an edge node that some face places elsewhere
/// too baked into a copy with its placements in its geometry; the others
/// as they are. Edges are matched on their nodes' own geometry, which is
/// sound where every edge stands under one rigid placement (an instance's
/// faces sewn among themselves); where placements differ, a face holding a
/// placed edge is baked too, and so is one holding an edge under a scale,
/// whose tolerances are stated in the stored frame.
///
/// A face node given again where it already stands, the same way round, is
/// another instance of it: two copies of one shell put in one place by two
/// placements, or by one given twice. The instances are told apart by how
/// many times the node stood there that way round before, so each copy
/// keeps its own edges, baked apart from the others'; faces of one copy,
/// given once each, stay one instance however their placements are
/// written. The face given the other way round is its other side, as a
/// wall between two cells, and belongs to the same instance. Ways round
/// are compared only between occurrences under one placement, which share
/// its handedness; a placement that carries a face onto itself, as a
/// mirror in its plane, puts it in another place, and the face there is
/// sewn as a coincident face of another node would be.
///
/// Returns the faces, and each one's instance.
fn unshared(
    model: &mut Model,
    faces: &[Shape],
    tol: Tolerances,
) -> OgeomResult<(Vec<Shape>, Vec<usize>)> {
    let mut placements: FastMap<TShapeId, FastSet<(Place, usize)>> = FastMap::default();
    let mut held: Vec<Vec<TShapeId>> = Vec::with_capacity(faces.len());
    let mut placed: Vec<bool> = Vec::with_capacity(faces.len());
    let mut scaled: Vec<bool> = Vec::with_capacity(faces.len());
    let mut instances: Vec<usize> = Vec::with_capacity(faces.len());
    let mut given: FastMap<(TShapeId, Place, Orientation), usize> = FastMap::default();
    let mut seen: FastSet<(Place, usize)> = FastSet::default();
    let mut sides: FastSet<(TShapeId, Place)> = FastSet::default();
    let mut repeated = false;
    for face in faces {
        let here = standing(model, face.location())?;
        repeated |= !sides.insert((face.node(), here));
        let count = given
            .entry((face.node(), here, face.orientation()))
            .or_insert(0);
        let instance = *count;
        *count += 1;
        let mut nodes = Vec::new();
        let mut moved = false;
        let mut scales = false;
        for edge in ogeom_topo::explore(model, face, ogeom_topo::Filter::OfType(ShapeType::Edge))? {
            // An edge is placed twice, placements are mixed and a face is
            // moved by where edges stand, each instance a place of its own.
            let at = standing(model, edge.location())?;
            placements
                .entry(edge.node())
                .or_default()
                .insert((at, instance));
            moved |= at != Place::unplaced();
            scales |= !at.is_rigid();
            seen.insert((at, instance));
            nodes.push(edge.node());
        }
        held.push(nodes);
        placed.push(moved);
        scaled.push(scales);
        instances.push(instance);
    }
    // Faces all under one placement are sewn where they are stored, unless
    // a face node is given twice there, as a wall given both ways round;
    // then a face moved is baked, as where placements are mixed.
    let mixed = seen.len() > 1 || repeated;
    let placed_twice: Vec<bool> = held
        .iter()
        .zip(placed.iter().zip(&scaled))
        .map(|(nodes, (moved, scales))| {
            (mixed && *moved)
                || *scales
                || nodes
                    .iter()
                    .any(|n| placements.get(n).is_some_and(|l| l.len() > 1))
        })
        .collect();
    let mut out = faces.to_vec();
    // Each instance baked on its own, in a solid of its own for the rebuild
    // to walk, so the edges its faces share stay shared and no two
    // instances share one.
    let mut by_instance: Vec<Vec<usize>> = Vec::new();
    for (k, (&instance, twice)) in instances.iter().zip(&placed_twice).enumerate() {
        if !*twice {
            continue;
        }
        if by_instance.len() <= instance {
            by_instance.resize_with(instance + 1, Vec::new);
        }
        by_instance[instance].push(k);
    }
    // A face given both ways round is baked once, the way it was first
    // given, and its other side is that face reversed: the history answers
    // by node and placement alone.
    for members in by_instance.iter().filter(|m| !m.is_empty()) {
        let mut first: FastMap<SameKey, Orientation> = FastMap::default();
        let mut to_bake: Vec<Shape> = Vec::new();
        for &k in members {
            let key = SameKey(faces[k].clone());
            if !first.contains_key(&key) {
                first.insert(key, faces[k].orientation());
                to_bake.push(faces[k].clone());
            }
        }
        let shell = model.add_shell(&to_bake)?;
        let solid = model.add_solid(&[shell])?;
        let baked = crate::baked_shape(model, &solid, tol)?;
        for &k in members {
            if let Some(now) = baked.history.modified(&faces[k]).first() {
                let given = first.get(&SameKey(faces[k].clone()));
                out[k] = if given == Some(&faces[k].orientation()) {
                    now.clone()
                } else {
                    now.reversed()
                };
            }
        }
    }
    Ok((out, instances))
}

/// The faces with every edge split where a vertex of another edge of the
/// same instance (`instances`, one per face) meets its interior within
/// `reach`, the pieces ending on that vertex; faces with no such edge as
/// they are. Edges and vertices placed by a location are left whole.
fn split_at_vertices(
    model: &mut Model,
    faces: &[Shape],
    instances: &[usize],
    reach: f64,
    tol: Tolerances,
) -> OgeomResult<Vec<Shape>> {
    let mut vertices: Vec<(TShapeId, Point, usize)> = Vec::new();
    let mut seen: FastSet<TShapeId> = FastSet::default();
    for (face, &instance) in faces.iter().zip(instances) {
        for vertex in explore_unique(model, face, ShapeType::Vertex)? {
            if vertex.location().is_identity() && seen.insert(vertex.node()) {
                vertices.push((vertex.node(), placed(model, &vertex)?, instance));
            }
        }
    }
    // Each edge's cuts: the parameter, and the vertex the pieces meet at.
    let mut cuts: Vec<(TShapeId, Vec<(f64, TShapeId)>)> = Vec::new();
    let mut walked: FastSet<TShapeId> = FastSet::default();
    for (face, &instance) in faces.iter().zip(instances) {
        for edge in explore_unique(model, face, ShapeType::Edge)? {
            if !edge.location().is_identity() || !walked.insert(edge.node()) {
                continue;
            }
            let Some(print) = fingerprint(model, &edge, tol)? else {
                continue;
            };
            let own: Vec<TShapeId> = model.children_of(&edge)?.iter().map(Shape::node).collect();
            let deflection = ogeom_mesh::Deflection::default();
            let drawn = ogeom_mesh::polyline_of_edge(model, &edge, deflection, tol)?;
            let (mut lo, mut hi) = (drawn[0], drawn[0]);
            for p in &drawn {
                lo = Point::new(lo.x.min(p.x), lo.y.min(p.y), lo.z.min(p.z));
                hi = Point::new(hi.x.max(p.x), hi.y.max(p.y), hi.z.max(p.z));
            }
            let (r0, r1) = (
                print.range.0.min(print.range.1),
                print.range.0.max(print.range.1),
            );
            // The curve strays from its polyline's chords by up to the
            // chord deflection, past the polyline's box where it bulges
            // out at an extreme.
            let margin = reach + deflection.chord;
            let mut here: Vec<(f64, TShapeId)> = Vec::new();
            for &(v, p, of) in &vertices {
                if of != instance {
                    continue;
                }
                let outside = p.x < lo.x - margin
                    || p.y < lo.y - margin
                    || p.z < lo.z - margin
                    || p.x > hi.x + margin
                    || p.y > hi.y + margin
                    || p.z > hi.z + margin;
                if own.contains(&v)
                    || outside
                    || p.distance(print.start) <= reach
                    || p.distance(print.end) <= reach
                {
                    continue;
                }
                let foot = crate::project_on_curve(&print.curve, p, 64, tol)?;
                if foot.distance > reach {
                    continue;
                }
                let mut t = foot.parameter;
                if print.curve.is_periodic() {
                    let (dlo, dhi) = print.curve.domain();
                    let period = dhi - dlo;
                    if period > 0.0 {
                        t = r0 + (t - r0).rem_euclid(period);
                    }
                }
                if t > r0 + tol.parametric() && t < r1 - tol.parametric() {
                    here.push((t, v));
                }
            }
            if !here.is_empty() {
                here.sort_by(|a, b| a.0.total_cmp(&b.0));
                here.dedup_by_key(|c| c.1);
                cuts.push((edge.node(), here));
            }
        }
    }
    if cuts.is_empty() {
        return Ok(faces.to_vec());
    }
    // Each cut edge's pieces, in its own direction.
    let mut pieces: FastMap<TShapeId, Vec<Shape>> = FastMap::default();
    for (node, at) in cuts {
        let edge = Shape::of(node);
        let Some(data) = model.node(&edge).and_then(|n| n.data().as_edge()).cloned() else {
            continue;
        };
        let Some(EdgeRepr::Curve3d { curve, range, .. }) = data.curve3d().cloned() else {
            continue;
        };
        let Some((first, last)) = edge_vertices(model, &edge)? else {
            continue;
        };
        let Some(geometry) = model.geometry().curve(curve).cloned() else {
            continue;
        };
        // The vertex at the curve's start, and the one at its end.
        let start_at = geometry.point_at(range.0, tol)?;
        let (from, to) = if placed(model, &first)?.distance(start_at)
            <= placed(model, &last)?.distance(start_at)
        {
            (first, last)
        } else {
            (last, first)
        };
        let rising = range.1 >= range.0;
        let mut stops: Vec<f64> = at.iter().map(|c| c.0).collect();
        let mut through: Vec<Shape> = at.iter().map(|c| Shape::of(c.1)).collect();
        if !rising {
            stops.reverse();
            through.reverse();
        }
        let mut params = vec![range.0];
        params.extend(stops);
        params.push(range.1);
        let mut ends = vec![from];
        ends.extend(through);
        ends.push(to);
        let span = range.1 - range.0;
        let mut out = Vec::with_capacity(params.len() - 1);
        for k in 0..params.len() - 1 {
            let (a, b) = (params[k], params[k + 1]);
            // Each representation's own stretch for this piece, read
            // proportionally, as same-parameter pcurves are.
            let sub = |r: (f64, f64)| {
                let at = |t: f64| r.0 + (t - range.0) / span * (r.1 - r.0);
                (at(a), at(b))
            };
            let mut piece = data.clone();
            piece.representations.retain(|r| {
                matches!(
                    r,
                    EdgeRepr::Curve3d { .. } | EdgeRepr::PCurve { .. } | EdgeRepr::Seam { .. }
                )
            });
            for r in &mut piece.representations {
                match r {
                    EdgeRepr::Curve3d { range: own, .. } => *own = (a, b),
                    EdgeRepr::PCurve { range: own, .. } | EdgeRepr::Seam { range: own, .. } => {
                        *own = sub(*own);
                    }
                    _ => {}
                }
            }
            // The vertex the piece ends on reaches the curve where the
            // piece does.
            for (vertex, t) in [(&ends[k], a), (&ends[k + 1], b)] {
                let need =
                    placed(model, vertex)?.distance(geometry.point_at(t, tol)?) + tol.confusion();
                if let Some(node) = model.node_mut(vertex)
                    && let NodeData::Vertex(v) = node.data_mut()
                    && need > v.tolerance.get()
                {
                    v.tolerance = v.tolerance.widen_to(need);
                }
            }
            out.push(model.add_edge(piece, &[ends[k].clone(), ends[k + 1].clone()])?);
        }
        pieces.insert(node, out);
    }
    let mut out = Vec::with_capacity(faces.len());
    for face in faces {
        let touched = explore_unique(model, face, ShapeType::Edge)?
            .iter()
            .any(|e| pieces.contains_key(&e.node()));
        let Some(data) = model.node(face).and_then(|n| n.data().as_face()).cloned() else {
            ogeom_bail!(Construction, "expected a face");
        };
        if !touched || !face.location().is_identity() {
            out.push(face.clone());
            continue;
        }
        // Read as stored, the face's own sense put back below.
        let stored = face.oriented(Orientation::Forward);
        let mut wires = Vec::new();
        for wire in model.ordered_children_of(&stored)? {
            let mut ring = Vec::new();
            for edge in model.ordered_children_of(&wire)? {
                match pieces.get(&edge.node()) {
                    Some(list) if edge.orientation() == Orientation::Reversed => {
                        ring.extend(list.iter().rev().map(Shape::reversed));
                    }
                    Some(list) => ring.extend(list.iter().cloned()),
                    None => ring.push(edge),
                }
            }
            wires.push(make_wire(model, &ring, tol)?.shape);
        }
        let split = make_face_placed_on(model, data.surface, &data.location, &wires, tol)?.shape;
        out.push(if face.orientation() == Orientation::Reversed {
            split.reversed()
        } else {
            split
        });
    }
    Ok(out)
}

/// Decide which coincident vertices are the same vertex.
///
/// Returns only the ones that were replaced, mapping each to its survivor.
fn merge_vertices(
    model: &mut Model,
    faces: &[Shape],
    instance: &impl Fn(TShapeId) -> usize,
    reach: f64,
    apart: KeptApart<'_>,
    tol: Tolerances,
) -> OgeomResult<FastMap<TShapeId, TShapeId>> {
    let tolerance_of = |model: &Model, vertex: &Shape| {
        model
            .node(vertex)
            .and_then(|n| n.data().as_vertex())
            .map_or(0.0, |d| d.tolerance.get())
    };
    // The survivors, binned by position on cells sized to the loosest
    // vertex's reach; a vertex is compared with the survivors within the widest
    // reach any comparison can have, in the order they were kept.
    let mut loosest = reach;
    for face in faces {
        for vertex in explore_unique(model, face, ShapeType::Vertex)? {
            loosest = loosest.max(tolerance_of(model, &vertex));
        }
    }
    // One grid and one list per instance: a vertex is only ever compared
    // with its own instance's survivors, so many copies in one place do
    // not each walk the others'.
    let mut bins: FastMap<usize, Bins> = FastMap::default();
    let mut kept_of: FastMap<usize, Vec<usize>> = FastMap::default();
    let mut seen: Vec<(TShapeId, Point, f64)> = Vec::new();
    let mut index_of: FastMap<TShapeId, usize> = FastMap::default();
    let mut widest = reach;
    let mut out = FastMap::default();
    // Each survivor's vertices, itself first: a vertex joins a survivor
    // only where none of them is kept apart from it.
    let mut members: FastMap<TShapeId, Vec<TShapeId>> = FastMap::default();
    for face in faces {
        for vertex in explore_unique(model, face, ShapeType::Vertex)? {
            if index_of.contains_key(&vertex.node()) {
                continue;
            }
            let at = placed(model, &vertex)?;
            let own = tolerance_of(model, &vertex);
            let of = instance(vertex.node());
            // Two vertices are one junction within what their *stated*
            // tolerances allow, not within a fresh vertex's default: a
            // vertex that recorded a welded gap reaches that far, and
            // merging by raw confusion would leave its twin standing a
            // recorded-but-ignored distance away.
            let node = vertex.node();
            let within =
                |(_, p, w): &&(TShapeId, Point, f64)| p.distance(at) <= reach.max(*w).max(own);
            let allowed = |(kept, _, _): &&(TShapeId, Point, f64)| {
                members
                    .get(kept)
                    .map_or(&[*kept][..], Vec::as_slice)
                    .iter()
                    .all(|&m| !apart(m, node))
            };
            let grid = bins.entry(of).or_insert_with(|| Bins::new(loosest));
            let near = grid.near(at, widest.max(own));
            let pool: &[usize] = match &near {
                Some(near) => near,
                None => kept_of.get(&of).map_or(&[][..], Vec::as_slice),
            };
            let in_reach = || pool.iter().map(|&i| &seen[i]).filter(within);
            // The first survivor in reach, as with nothing kept apart; where
            // that one is kept apart from the vertex, the nearest allowed,
            // whatever order the survivors were met in.
            let hit = match in_reach().next() {
                Some(first) if allowed(&first) => Some(first),
                None => None,
                Some(_) => in_reach().filter(|c| allowed(c)).min_by(|x, y| {
                    x.1.distance(at)
                        .total_cmp(&y.1.distance(at))
                        .then(x.0.cmp(&y.0))
                }),
            }
            .map(|(kept, p, w)| (*kept, *p, *w));
            match hit {
                Some((kept, p, w)) => {
                    // The survivor answers for the absorbed vertex: its
                    // tolerance widens to reach the absorbed position plus
                    // whatever that vertex itself was allowed to stray.
                    let need = p.distance(at) + own + tol.confusion();
                    if need > w
                        && let Some(node) = model.node_mut(&Shape::of(kept))
                        && let NodeData::Vertex(v) = node.data_mut()
                    {
                        v.tolerance = v.tolerance.widen_to(need);
                    }
                    if let Some(entry) = index_of.get(&kept).map(|&i| &mut seen[i]) {
                        entry.2 = entry.2.max(need);
                        widest = widest.max(entry.2);
                    }
                    out.insert(vertex.node(), kept);
                    members.entry(kept).or_insert_with(|| vec![kept]).push(node);
                }
                None => {
                    grid.insert(at, seen.len());
                    kept_of.entry(of).or_default().push(seen.len());
                    index_of.insert(vertex.node(), seen.len());
                    seen.push((vertex.node(), at, own));
                    widest = widest.max(own);
                }
            }
        }
    }
    Ok(out)
}

/// The vertices each survivor of [`merge_vertices`] and [`join_vertex`]
/// stands for, itself among them.
struct Groups(FastMap<TShapeId, Vec<TShapeId>>);

impl Groups {
    fn of(vertices: &FastMap<TShapeId, TShapeId>) -> Self {
        let mut groups: FastMap<TShapeId, Vec<TShapeId>> = FastMap::default();
        for (&gone, &keep) in vertices {
            if gone != keep {
                groups.entry(keep).or_insert_with(|| vec![keep]).push(gone);
            }
        }
        Self(groups)
    }

    fn members(&self, survivor: TShapeId) -> Vec<TShapeId> {
        self.0
            .get(&survivor)
            .cloned()
            .unwrap_or_else(|| vec![survivor])
    }
}

/// Whether taking `dropped` for `kept` would join two vertices kept apart:
/// the edges' matched ends are still two vertices, and joining them is
/// what the twins would ask next.
fn twins_kept_apart(
    model: &Model,
    kept: TShapeId,
    dropped: TShapeId,
    flipped: bool,
    groups: &Groups,
    apart: KeptApart<'_>,
) -> bool {
    let ends = |id: TShapeId| -> Option<(TShapeId, TShapeId)> {
        let children = model.node_by_id(id)?.children();
        Some((children.first()?.node(), children.last()?.node()))
    };
    let (Some((d0, d1)), Some((k0, k1))) = (ends(dropped), ends(kept)) else {
        return false;
    };
    let matched = if flipped {
        [(d0, k1), (d1, k0)]
    } else {
        [(d0, k0), (d1, k1)]
    };
    matched.into_iter().any(|(d, k)| {
        d != k && {
            let (of_d, of_k) = (groups.members(d), groups.members(k));
            of_d.iter().any(|&x| of_k.iter().any(|&y| apart(x, y)))
        }
    })
}

/// The vertex pairs twin edges end on that are not yet one vertex: the
/// dropped edge's end first, the survivor's second.
fn twin_ends_apart(
    model: &Model,
    merged: &FastMap<TShapeId, (TShapeId, bool)>,
) -> OgeomResult<Vec<(TShapeId, TShapeId)>> {
    let ends = |id: TShapeId| -> Option<(TShapeId, TShapeId)> {
        let children = model.node_by_id(id)?.children();
        Some((children.first()?.node(), children.last()?.node()))
    };
    let mut out = Vec::new();
    let mut pairs: Vec<(&TShapeId, &(TShapeId, bool))> = merged.iter().collect();
    pairs.sort_by_key(|(dropped, _)| dropped.index());
    for (dropped, (kept, flipped)) in pairs {
        let (Some((d0, d1)), Some((k0, k1))) = (ends(*dropped), ends(*kept)) else {
            continue;
        };
        let matched = if *flipped {
            [(d0, k1), (d1, k0)]
        } else {
            [(d0, k0), (d1, k1)]
        };
        for (d, k) in matched {
            if d != k && !out.contains(&(d, k)) {
                out.push((d, k));
            }
        }
    }
    Ok(out)
}

/// Make `gone` one vertex with `keep`: every vertex mapped to either then
/// maps to `keep`'s survivor, whose tolerance reaches `gone`'s span.
fn join_vertex(
    model: &mut Model,
    vertices: &mut FastMap<TShapeId, TShapeId>,
    gone: TShapeId,
    keep: TShapeId,
    tol: Tolerances,
) -> OgeomResult<()> {
    let resolve = |vertices: &FastMap<TShapeId, TShapeId>, mut v: TShapeId| {
        while let Some(&next) = vertices.get(&v) {
            if next == v {
                break;
            }
            v = next;
        }
        v
    };
    let (gone, keep) = (resolve(vertices, gone), resolve(vertices, keep));
    if gone == keep {
        return Ok(());
    }
    let (Some(g), Some(k)) = (
        model
            .node_by_id(gone)
            .and_then(|n| n.data().as_vertex())
            .map(|d| (d.point, d.tolerance.get())),
        model
            .node_by_id(keep)
            .and_then(|n| n.data().as_vertex())
            .map(|d| d.point),
    ) else {
        return Ok(());
    };
    let need = g.0.distance(k) + g.1 + tol.confusion();
    if let Some(node) = model.node_mut(&Shape::of(keep))
        && let NodeData::Vertex(v) = node.data_mut()
    {
        v.tolerance = v.tolerance.widen_to(need);
    }
    for target in vertices.values_mut() {
        if *target == gone {
            *target = keep;
        }
    }
    vertices.insert(gone, keep);
    Ok(())
}

/// Whether a carried plain pcurve runs further from the survivor's own
/// plain pcurve on the same surface, at the same placement, than `check`
/// lets two fits of one edge part at the tolerance the survivor states
/// once it states `off`, measured where the two lie
/// on the surface: two columns of a closed surface's seam lie on the
/// same points, and become the seam's two sides, where two pcurves that
/// part on the surface are no one edge's.
fn parts_from_own(
    model: &Model,
    survivor: &Shape,
    carried: &[EdgeRepr],
    off: Option<f64>,
    tol: Tolerances,
) -> OgeomResult<bool> {
    let Some(data) = model.node(survivor).and_then(|n| n.data().as_edge()) else {
        ogeom_bail!(Dangling, "an edge is not in this model");
    };
    let stated = off.map_or(data.tolerance.get(), |o| {
        data.tolerance.get().max(o + tol.least_tolerance())
    });
    let reach = crate::check::CHART_GAP_SLACK * stated.max(tol.approximation());
    for repr in carried {
        let EdgeRepr::PCurve {
            curve,
            surface,
            location,
            range,
        } = repr
        else {
            continue;
        };
        for own in &data.representations {
            let EdgeRepr::PCurve {
                curve: own_curve,
                surface: own_surface,
                location: own_location,
                range: own_range,
            } = own
            else {
                continue;
            };
            if own_surface != surface || own_location != location {
                continue;
            }
            let (Some(on), Some(a), Some(b)) = (
                model.geometry().surface(*surface),
                model.geometry().pcurve(*own_curve),
                model.geometry().pcurve(*curve),
            ) else {
                ogeom_bail!(Dangling, "an edge names geometry not in this model");
            };
            if lifted_apart(on, (a, *own_range), (b, *range), tol)? > reach {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// The widest distance in space between two pcurves on one surface, each
/// lifted at the same fractions of its range.
fn lifted_apart(
    surface: &ogeom_geom::SurfaceGeometry,
    (a, ra): (&ogeom_geom::PlanarCurve, (f64, f64)),
    (b, rb): (&ogeom_geom::PlanarCurve, (f64, f64)),
    tol: Tolerances,
) -> OgeomResult<f64> {
    use ogeom_geom::{Curve2d as _, Surface as _};
    const SAMPLES: u32 = 4;
    let mut widest = 0.0_f64;
    for i in 0..=SAMPLES {
        let t = f64::from(i) / f64::from(SAMPLES);
        let pa = a.point_at(ra.0 + (ra.1 - ra.0) * t, tol)?;
        let pb = b.point_at(rb.0 + (rb.1 - rb.0) * t, tol)?;
        let apart = surface
            .point_at(pa.x, pa.y, tol)?
            .distance(surface.point_at(pb.x, pb.y, tol)?);
        widest = widest.max(apart);
    }
    Ok(widest)
}

/// The dropped edge's parametric representations as the survivor carries
/// them: reversed when the merge flipped, and refitted at the survivor's
/// parameters when the two curves pace one stretch differently. Two edges
/// on one curve object, or on curves whose middle and quarter parameters
/// land within the pair's honesty of each other, are carried as they are.
///
/// A refit is lifted through its surface and measured against the
/// survivor's curve at the same parameter, bounded between samples by
/// [`widest_refined`]; the widest miss comes back with the carry, for the
/// survivor to state where it is wider than its tolerance. `None` where a
/// refit misses by more than the readers' trim cap, or the gap sewn across
/// where that is wider: the two edges are not one, unless their middles
/// agree, when the pcurves are carried as they are.
///
/// [`widest_refined`]: crate::pcurve_gap::widest_refined
fn repaced_carry(
    model: &mut Model,
    dropped: &Shape,
    survivor: &Shape,
    flipped: bool,
    carried: &[EdgeRepr],
    floor: f64,
    tol: Tolerances,
) -> OgeomResult<Option<(Vec<EdgeRepr>, f64)>> {
    let as_is = || -> Option<(Vec<EdgeRepr>, f64)> {
        Some((
            carried
                .iter()
                .cloned()
                .map(|r| if flipped { reversed_repr(r) } else { r })
                .collect(),
            0.0,
        ))
    };
    let (Some(dropped_fp), Some(kept_fp)) = (
        fingerprint(&*model, dropped, tol)?,
        fingerprint(&*model, survivor, tol)?,
    ) else {
        return Ok(as_is());
    };
    let reach = floor.max(dropped_fp.width).max(kept_fp.width);
    // Two curves through one shoulder can still pace the stretch either
    // side of it apart (a conic's rational parameter against a fit's
    // across one fitted band), so the quarters must land together too, the
    // dropped one's swapped where the merge flipped.
    let middles_agree = dropped_fp.middle.distance(kept_fp.middle) <= reach;
    let quarters = if flipped {
        [dropped_fp.quarters[1], dropped_fp.quarters[0]]
    } else {
        dropped_fp.quarters
    };
    let paced_alike = middles_agree
        && quarters
            .iter()
            .zip(&kept_fp.quarters)
            .all(|(d, k)| d.distance(*k) <= reach);
    if paced_alike {
        ogeom_core::diag!(
            Channel::Sew,
            "SEW carry as is: flipped {flipped}, middles {:.2e} apart, kept {:?} {:?} dropped {:?} {:?}",
            dropped_fp.middle.distance(kept_fp.middle),
            kept_fp.start,
            kept_fp.end,
            dropped_fp.start,
            dropped_fp.end
        );
        return Ok(as_is());
    }
    const SAMPLES: usize = 24;
    let (klo, khi) = (kept_fp.range.0, kept_fp.range.1);
    let closes = {
        let (da, db) = dropped_fp.curve.domain();
        db > da
            && dropped_fp
                .curve
                .point_at(da, tol)?
                .distance(dropped_fp.curve.point_at(db, tol)?)
                <= tol.confusion()
    };
    // The survivor's own statement, below which a refit's miss need not be
    // known; and the line past which a refit is no description of the edge
    // at all: the readers' trim cap, or the gap sewn across where that is
    // wider, every pair within it being sewn as one edge.
    let stated = model
        .node(survivor)
        .and_then(|n| n.data().as_edge())
        .map_or(0.0, |d| d.tolerance.get());
    let cap = floor.max(tol.confusion() * crate::pcurve_fit::TRIM_CAP);
    let mut missed = 0.0_f64;
    let mut out = Vec::with_capacity(carried.len());
    let mut pending: Vec<(
        ogeom_topo::SurfaceId,
        ogeom_topo::Location,
        ogeom_geom::PlanarCurve,
        (f64, f64),
    )> = Vec::new();
    for repr in carried {
        let EdgeRepr::PCurve {
            curve: pc_id,
            surface,
            location,
            range: prange,
        } = repr
        else {
            out.push(if flipped {
                reversed_repr(repr.clone())
            } else {
                repr.clone()
            });
            continue;
        };
        let Some(pcurve) = model.geometry().pcurve(*pc_id) else {
            ogeom_bail!(Dangling, "pcurve is not in this model");
        };
        let periods = model.geometry().surface(*surface).map(|sg| {
            use ogeom_geom::Surface as _;
            let ((ua, ub), (va, vb)) = sg.domain();
            (
                if sg.is_periodic_u() { ub - ua } else { 0.0 },
                if sg.is_periodic_v() { vb - va } else { 0.0 },
            )
        });
        let (dlo, dhi) = (dropped_fp.range.0, dropped_fp.range.1);
        let mut params = Vec::with_capacity(SAMPLES + 1);
        let mut image: Vec<ogeom_math::Point2> = Vec::with_capacity(SAMPLES + 1);
        for k in 0..=SAMPLES {
            #[allow(clippy::cast_precision_loss)]
            let t = klo + (khi - klo) * (k as f64) / (SAMPLES as f64);
            let p = kept_fp.curve.point_at(t, tol)?;
            let foot = crate::project_on_curve(&dropped_fp.curve, p, 64, tol)?;
            // The foot's parameter on the dropped curve, then through the
            // proportional map onto the pcurve's own window. On a curve that
            // closes on itself the foot may come back a turn away from the
            // stretch (a rim's last piece, seen from its own points, sits
            // at the start of the loop as much as at its end) and is
            // carried across the turn before it is clamped.
            let (lo, hi) = (dlo.min(dhi), dlo.max(dhi));
            let (da, db) = dropped_fp.curve.domain();
            let turn = db - da;
            let mut s = foot.parameter;
            if closes {
                if s < lo - tol.parametric() && s + turn <= hi + tol.parametric() {
                    s += turn;
                } else if s > hi + tol.parametric() && s - turn >= lo - tol.parametric() {
                    s -= turn;
                }
            }
            // A foot still off the stretch on a curve that closes is held
            // at the end nearer it round the turn, not across the stretch:
            // just past the closing point is just before the stretch's
            // start.
            let s = if (s < lo || s > hi) && closes {
                let round = |a: f64, b: f64| {
                    let d = (a - b).rem_euclid(turn);
                    d.min(turn - d)
                };
                if round(s, lo) <= round(s, hi) { lo } else { hi }
            } else {
                s.clamp(lo, hi)
            };
            let pt = if (dhi - dlo).abs() <= f64::MIN_POSITIVE {
                prange.0
            } else {
                prange.0 + (prange.1 - prange.0) * (s - dlo) / (dhi - dlo)
            };
            let mut uv = ogeom_geom::Curve2d::point_at(pcurve, pt, tol)?;
            if let (Some((pu, pv)), Some(prev)) = (periods, image.last()) {
                for (coord, period, before) in [(&mut uv.x, pu, prev.x), (&mut uv.y, pv, prev.y)] {
                    if period > 0.0 {
                        while *coord - before > period / 2.0 {
                            *coord -= period;
                        }
                        while before - *coord > period / 2.0 {
                            *coord += period;
                        }
                    }
                }
            }
            params.push(t);
            image.push(uv);
        }
        let fitted =
            ogeom_geom::fit::fit_points_2d_at(&params, &image, 3, tol.confusion() * 10.0, tol)?;
        if diag::enabled(Channel::Sew) {
            use ogeom_geom::Surface as _;
            let mut worst_sample = 0.0_f64;
            let mut worst_fit = 0.0_f64;
            if let Some(sg) = model.geometry().surface(*surface) {
                for (t, uv) in params.iter().zip(&image) {
                    let p = kept_fp.curve.point_at(*t, tol)?;
                    worst_sample = worst_sample.max(sg.point_at(uv.x, uv.y, tol)?.distance(p));
                    let f = ogeom_geom::Curve2d::point_at(&fitted.curve, *t, tol)?;
                    worst_fit = worst_fit.max(sg.point_at(f.x, f.y, tol)?.distance(p));
                }
            }
            ogeom_core::diag!(
                Channel::Sew,
                "SEW refit: samples off surface by {worst_sample:.2e}, fit off by {worst_fit:.2e} (fit error {:.2e} met {}) domain {:?} over ({klo:.4}, {khi:.4}); dropped range {:?}",
                fitted.error,
                fitted.met,
                ogeom_geom::Curve2d::domain(&fitted.curve),
                dropped_fp.range
            );
        }
        if fitted.error > reach.max(tol.confusion() * 1e3) {
            // A refit that misses its budget is no description of the edge;
            // the pcurve is carried as it came, its drift along the edge and
            // all, rather than replaced by a worse one. One that falls short
            // of the fit's own target but within the budget is measured
            // below like any other.
            out.push(if flipped {
                reversed_repr(repr.clone())
            } else {
                repr.clone()
            });
            continue;
        }
        let planar: ogeom_geom::PlanarCurve = fitted.curve.into();
        let Some(chart) = model.geometry().surface(*surface) else {
            ogeom_bail!(Dangling, "surface is not in this model");
        };
        let placement = location.composed(model.datums())?;
        let gap = |f: f64| -> OgeomResult<Option<ogeom_math::Vector>> {
            let t = klo + (khi - klo) * f;
            let uv = ogeom_geom::Curve2d::point_at(&planar, t, tol)?;
            let Ok(lifted) = ogeom_geom::Surface::point_at(chart, uv.x, uv.y, tol) else {
                return Ok(None);
            };
            Ok(Some(
                placement.apply(lifted) - kept_fp.curve.point_at(t, tol)?,
            ))
        };
        let mut breaks = crate::pcurve_gap::curve_breaks(&kept_fp.curve, (klo, khi));
        breaks.extend(crate::pcurve_gap::pcurve_breaks(&planar, (klo, khi)));
        let off = crate::pcurve_gap::widest_refined(
            &gap,
            &breaks,
            stated,
            tol.confusion(),
            tol.parametric() / (khi - klo).abs(),
        )?;
        if off > cap {
            // Where the middles agree, or the fit fell short of its target,
            // the pcurves are carried as they came rather than the edges
            // parted.
            return Ok(if middles_agree || !fitted.met {
                as_is()
            } else {
                None
            });
        }
        missed = missed.max(off);
        pending.push((*surface, location.clone(), planar, (klo, khi)));
    }
    for (surface, location, planar, range) in pending {
        let curve = model.geometry_mut().add_pcurve(planar);
        out.push(EdgeRepr::PCurve {
            curve,
            surface,
            location,
            range,
        });
    }
    Ok(Some((out, missed)))
}

/// Each edge `face` walks once each way, holding two plain pcurves on the
/// face's surface at one placement, made the seam it is.
///
/// Two edges sewn into one can both bound one face, as the two columns of
/// a closed surface's seam do: the lines where a plane cuts a drum within
/// the weld of tangent, merged into one line the drum's face meets on
/// both sides. Each carries its own column of the chart as a plain
/// pcurve, and a lookup by surface finds the first for both walks, so one
/// walk reads its boundary a period away. The column whose start meets
/// the end of the edge walked before it is the one a walk follows, and
/// the pair is stated as one seam, the forward walk's column first.
fn seam_walked_both_ways(model: &mut Model, face: &Shape, tol: Tolerances) -> OgeomResult<()> {
    use ogeom_geom::Curve2d as _;
    let Some(surface) = model
        .node(face)
        .and_then(|n| n.data().as_face())
        .map(|d| d.surface)
    else {
        return Ok(());
    };
    for wire in model.ordered_children_of(face)? {
        let walk = model.ordered_children_of(&wire)?;
        let n = walk.len();
        for (i, occurrence) in walk.iter().enumerate() {
            if occurrence.orientation() != ogeom_topo::Orientation::Forward {
                continue;
            }
            let Some(back) = walk.iter().position(|o| {
                o.node() == occurrence.node()
                    && o.orientation() == ogeom_topo::Orientation::Reversed
            }) else {
                continue;
            };
            let Some(data) = model.node(occurrence).and_then(|n| n.data().as_edge()) else {
                continue;
            };
            let plain: Vec<(ogeom_topo::PCurveId, (f64, f64), ogeom_topo::Location)> = data
                .representations
                .iter()
                .filter_map(|r| match r {
                    EdgeRepr::PCurve {
                        curve,
                        surface: on,
                        location,
                        range,
                    } if *on == surface => Some((*curve, *range, location.clone())),
                    _ => None,
                })
                .collect();
            let [(first, range, at), (second, other_range, other_at)] = plain.as_slice() else {
                continue;
            };
            if at != other_at || range != other_range {
                continue;
            }
            // Where the walk stands in the chart just before the forward
            // walk of this edge: the end of the edge before it.
            let before = &walk[(i + n - 1) % n];
            if before.node() == occurrence.node() || back == (i + n - 1) % n {
                continue;
            }
            let Some(arrived) = chart_end(model, before, surface, tol)? else {
                continue;
            };
            let start = |id: ogeom_topo::PCurveId| -> OgeomResult<Option<ogeom_math::Point2>> {
                let Some(pc) = model.geometry().pcurve(id) else {
                    return Ok(None);
                };
                Ok(Some(pc.point_at(range.0, tol)?))
            };
            let (Some(a), Some(b)) = (start(*first)?, start(*second)?) else {
                continue;
            };
            let (forward, reversed) = if a.distance(arrived) <= b.distance(arrived) {
                (*first, *second)
            } else {
                (*second, *first)
            };
            let (range, at) = (*range, at.clone());
            let Some(node) = model.node_mut(occurrence) else {
                continue;
            };
            let ogeom_topo::NodeData::Edge(data) = node.data_mut() else {
                continue;
            };
            data.representations.retain(|r| {
                !matches!(r, EdgeRepr::PCurve { curve, surface: on, .. }
                    if *on == surface && (*curve == forward || *curve == reversed))
            });
            data.add(EdgeRepr::Seam {
                forward,
                reversed,
                surface,
                location: at,
                range,
            });
        }
    }
    Ok(())
}

/// Where an edge occurrence ends in the chart of `surface`, walked as it
/// stands: its pcurve there (the column its orientation reads, where it is
/// a seam) at the end of its range it arrives at.
fn chart_end(
    model: &Model,
    occurrence: &Shape,
    surface: ogeom_topo::SurfaceId,
    tol: Tolerances,
) -> OgeomResult<Option<ogeom_math::Point2>> {
    use ogeom_geom::Curve2d as _;
    let Some(data) = model.node(occurrence).and_then(|n| n.data().as_edge()) else {
        return Ok(None);
    };
    let reversed = occurrence.orientation() == ogeom_topo::Orientation::Reversed;
    let (id, range) = match data.pcurve_for(surface, occurrence.location()) {
        Some(EdgeRepr::PCurve { curve, range, .. }) => (*curve, *range),
        Some(EdgeRepr::Seam {
            forward,
            reversed: back,
            range,
            ..
        }) => (if reversed { *back } else { *forward }, *range),
        _ => return Ok(None),
    };
    let Some(pc) = model.geometry().pcurve(id) else {
        return Ok(None);
    };
    Ok(Some(
        pc.point_at(if reversed { range.0 } else { range.1 }, tol)?,
    ))
}

/// How far the pcurves carried onto `survivor` leave its curve beyond its
/// stated tolerance, each lifted through its surface and bounded by
/// [`carried_gap`]; `None` where they keep within it.
fn carried_off(
    model: &Model,
    survivor: &Shape,
    carried: &[EdgeRepr],
    tol: Tolerances,
) -> OgeomResult<Option<f64>> {
    let Some(data) = model.node(survivor).and_then(|n| n.data().as_edge()) else {
        ogeom_bail!(Dangling, "an edge is not in this model");
    };
    let Some(EdgeRepr::Curve3d {
        curve,
        range,
        location,
    }) = data.curve3d()
    else {
        return Ok(None);
    };
    let Some(curve) = model.geometry().curve(*curve) else {
        ogeom_bail!(Dangling, "curve is not in this model");
    };
    // The edge's own statement, not the confusion: a fuzzy sew's
    // confusion is its fuzz, and a pcurve standing off within it still
    // stands off the curve.
    let reach = data.tolerance.get();
    let mut widest: Option<f64> = None;
    for repr in carried {
        let (sides, prange, surface, at) = match repr {
            EdgeRepr::PCurve {
                curve,
                range,
                surface,
                location,
            } => ([Some(*curve), None], *range, *surface, location),
            EdgeRepr::Seam {
                forward,
                reversed,
                range,
                surface,
                location,
            } => (
                [Some(*forward), Some(*reversed)],
                *range,
                *surface,
                location,
            ),
            _ => continue,
        };
        if at != location {
            continue;
        }
        let Some(surface) = model.geometry().surface(surface) else {
            ogeom_bail!(Dangling, "surface is not in this model");
        };
        for id in sides.into_iter().flatten() {
            let Some(pcurve) = model.geometry().pcurve(id) else {
                ogeom_bail!(Dangling, "pcurve is not in this model");
            };
            let lifted = |f: f64| -> OgeomResult<Option<Point>> {
                let uv = ogeom_geom::Curve2d::point_at(
                    pcurve,
                    prange.0 + (prange.1 - prange.0) * f,
                    tol,
                )?;
                Ok(ogeom_geom::Surface::point_at(surface, uv.x, uv.y, tol).ok())
            };
            let mut breaks = crate::pcurve_gap::curve_breaks(curve, *range);
            breaks.extend(crate::pcurve_gap::pcurve_breaks(pcurve, prange));
            let wide = (range.1 - range.0).abs().max((prange.1 - prange.0).abs());
            // The refinement stops within the confusion distance of the
            // widest, so it may read that much short; the edge's own measure
            // ([`crate::pcurve_gap::pcurve_gap`], the one every reader of the
            // edge holds it to) is taken too, and the wider stands.
            let off = carried_gap(curve, *range, &lifted, &breaks, wide, reach, tol)?.max(
                crate::pcurve_gap::pcurve_gap(
                    (curve, *range),
                    (pcurve, prange),
                    surface,
                    reach,
                    tol,
                )?,
            );
            if off > reach {
                widest = Some(widest.map_or(off, |w| w.max(off)));
            }
        }
    }
    Ok(widest)
}

/// How far a carried pcurve stands off `curve` over `range`, `lifted`
/// giving its point at each fraction of the way along (`None` where it
/// cannot be had), bounded between samples with `reach` as the floor.
///
/// Each span is bounded against the curve's point at the same fraction,
/// which stands no nearer than the nearest point, unless one of its
/// samples stands past `reach` that way: that span, and every span halved
/// from it, is bounded against the nearest point of the stretch
/// ([`widest_refined_by_two`]), but where the points at the same fraction
/// already settle it within the widest found. Where no sample stands past `reach`, the
/// bound is the one the points at the same fraction give alone. No span
/// mixes the two: far from the origin, a carried pcurve running a little
/// ahead of the curve's pace stands as far from either point to within
/// rounding while the two offsets part by its lead, and a bound choosing
/// between them sample by sample near the tolerance never settles.
/// Rounding still decides which reading a span takes where an offset at
/// the same fraction stands at `reach` to within rounding.
///
/// [`widest_refined_by_two`]: crate::pcurve_gap::widest_refined_by_two
fn carried_gap(
    curve: &ogeom_geom::Curve,
    range: (f64, f64),
    lifted: &impl Fn(f64) -> OgeomResult<Option<Point>>,
    breaks: &[f64],
    wide: f64,
    reach: f64,
    tol: Tolerances,
) -> OgeomResult<f64> {
    let at = |f: f64| range.0 + (range.1 - range.0) * f;
    let along = |f: f64| -> OgeomResult<Option<ogeom_math::Vector>> {
        let Some(point) = lifted(f)? else {
            return Ok(None);
        };
        Ok(Some(point - curve.point_at(at(f), tol)?))
    };
    let nearest = |f: f64| -> OgeomResult<Option<ogeom_math::Vector>> {
        let Some(point) = lifted(f)? else {
            return Ok(None);
        };
        let (foot, _) = crate::pcurve_gap::nearest_point_on_stretch(curve, range, point, tol)?;
        Ok(Some(point - curve.point_at(foot, tol)?))
    };
    crate::pcurve_gap::widest_refined_by_two(
        &along,
        &nearest,
        reach,
        breaks,
        reach,
        tol.confusion(),
        tol.parametric() / wide,
    )
}

/// A parametric representation running the other way.
///
/// The consumers map a 3D-curve parameter onto the stored range
/// proportionally, so swapping the range's ends reverses the traversal
/// exactly, with no new geometry. A seam also swaps which pcurve is the
/// forward one, since "forward" is defined by the traversal that just
/// reversed.
fn reversed_repr(repr: EdgeRepr) -> EdgeRepr {
    match repr {
        EdgeRepr::PCurve {
            curve,
            surface,
            location,
            range,
        } => EdgeRepr::PCurve {
            curve,
            surface,
            location,
            range: (range.1, range.0),
        },
        EdgeRepr::Seam {
            forward,
            reversed,
            surface,
            location,
            range,
        } => EdgeRepr::Seam {
            forward: reversed,
            reversed: forward,
            surface,
            location,
            range: (range.1, range.0),
        },
        other => other,
    }
}

/// Rebuild every edge whose bounding vertices were merged away.
///
/// An edge's bounds live in its node, so an edge cannot be pointed at a
/// different vertex; it has to be built again. Its data comes across whole,
/// representations included, so the new edge describes itself exactly as the
/// old one did and only its ends have changed.
fn rebuild_edges(
    model: &mut Model,
    faces: &[Shape],
    vertices: &FastMap<TShapeId, TShapeId>,
) -> OgeomResult<FastMap<TShapeId, TShapeId>> {
    let mut out = FastMap::default();
    if vertices.is_empty() {
        return Ok(out);
    }
    let mut done: FastSet<TShapeId> = FastSet::default();
    for face in faces {
        for edge in explore_unique(model, face, ShapeType::Edge)? {
            if !done.insert(edge.node()) {
                continue;
            }

            let Some(node) = model.node(&edge) else {
                ogeom_bail!(Dangling, "edge is not in this model");
            };
            let bounds: Vec<Shape> = node.children().to_vec();
            if !bounds.iter().any(|b| vertices.contains_key(&b.node())) {
                continue;
            }
            let NodeData::Edge(data) = node.data().clone() else {
                continue;
            };
            let moved: Vec<Shape> = bounds
                .iter()
                .map(|b| match vertices.get(&b.node()) {
                    Some(kept) => Shape::new(*kept, b.location().clone(), b.orientation()),
                    None => b.clone(),
                })
                .collect();
            let fresh = model.add_edge(*data, &moved)?;
            out.insert(edge.node(), fresh.node());
        }
    }
    Ok(out)
}

/// What decides whether two edges are the same edge.
#[derive(Debug, Clone)]
struct Fingerprint {
    start: Point,
    middle: Point,
    end: Point,
    /// The points a quarter and three quarters of the way along, which tell
    /// the sense of a closed edge whose ends are one point.
    quarters: [Point; 2],
    /// The edge's curve in space and the stretch it covers, for the middle
    /// of another edge to be asked whether it lies on this one.
    curve: ogeom_geom::Curve,
    range: (f64, f64),
    /// How far this edge's own stated tolerances let it stray: the widest of
    /// the edge's and its vertices'. An edge whose junction was welded across
    /// a recorded gap carries that gap here, and the comparison honours it:
    /// per-entity tolerances are the data model's, not a nicety of import.
    width: f64,
    /// How far each end may stray: the edge's own tolerance and that end's
    /// vertex's. A vertex widened where it was welded claims its span there
    /// and not at the edge's other end.
    ends: [f64; 2],
}

impl Fingerprint {
    /// How far `p` sits from this edge's own stretch of its curve.
    fn off(&self, p: Point, tol: Tolerances) -> OgeomResult<f64> {
        // A line's or a circle's foot is had in closed form; a point on a
        // circle's axis, every angle as near, is left to the search.
        let closed = match &self.curve {
            ogeom_geom::Curve::Line(line) => {
                let t = ogeom_math::elementary::line_parameter(line.axis(), p);
                let at = ogeom_math::elementary::line_at(line.axis(), t).point;
                Some((t, p.distance(at)))
            }
            ogeom_geom::Curve::Circle(circle) => {
                match ogeom_math::elementary::circle_parameter(&circle.circle(), p, tol) {
                    Ok(angle) => {
                        let t = if circle.is_reversed() {
                            (-angle).rem_euclid(core::f64::consts::TAU)
                        } else {
                            angle
                        };
                        let at = ogeom_math::elementary::circle_at(&circle.circle(), angle).point;
                        Some((t, p.distance(at)))
                    }
                    Err(_) => None,
                }
            }
            _ => None,
        };
        let (parameter, distance) = match closed {
            Some(foot) => foot,
            None => {
                let foot = crate::project_on_curve(&self.curve, p, 64, tol)?;
                (foot.parameter, foot.distance)
            }
        };
        let (lo, hi) = (
            self.range.0.min(self.range.1),
            self.range.0.max(self.range.1),
        );
        let mut t = parameter;
        if self.curve.is_periodic() {
            let (dlo, dhi) = self.curve.domain();
            let period = dhi - dlo;
            if period > 0.0 {
                t = lo + (t - lo).rem_euclid(period);
            }
        }
        if t >= lo - tol.parametric() && t <= hi + tol.parametric() {
            return Ok(distance);
        }
        Ok(p.distance(self.start).min(p.distance(self.end)))
    }

    /// Whether two edges coincide, and if so whether the second runs backwards.
    fn same_as(&self, other: &Self, tol: Tolerances) -> OgeomResult<Option<bool>> {
        let reach = tol.confusion().max(self.width).max(other.width);
        let near = |a: Point, b: Point| a.distance(b) <= reach;
        // Each pair of ends within what those two ends state: a vertex
        // widened where a section was welded into a junction claims that
        // span at the junction, and two edges of a sliver that meet there
        // stay apart at their other ends by however much they part.
        let meet =
            |a: Point, wa: f64, b: Point, wb: f64| a.distance(b) <= tol.confusion().max(wa).max(wb);
        let [self_start, self_end] = self.ends;
        let [other_start, other_end] = other.ends;
        // Ends first: they cost a distance each, and most candidates that
        // start near this edge end somewhere else. The middle is asked only
        // of a pair whose ends already agree.
        let along = meet(self.start, self_start, other.start, other_start)
            && meet(self.end, self_end, other.end, other_end);
        let against = meet(self.start, self_start, other.end, other_end)
            && meet(self.end, self_end, other.start, other_start);
        if !along && !against {
            return Ok(None);
        }
        // The midpoint is not a nicety. Two arcs between the same pair of
        // vertices (the two halves of a circle) agree at both ends and are
        // not the same edge, and merging them would fuse a shape to itself.
        // Two descriptions of one curve need not agree on where its middle
        // *parameter* falls (a fitted rim against the exact circle it
        // traces paces itself differently), so each middle is asked to lie
        // on the other's stretch instead, which the far half of a circle
        // still fails.
        if !near(self.middle, other.middle)
            && !(other.off(self.middle, tol)? <= reach && self.off(other.middle, tol)? <= reach)
        {
            if diag::enabled(Channel::Sew) {
                let foot = crate::project_on_curve(&other.curve, self.middle, 64, tol)?;
                ogeom_core::diag!(
                    Channel::Sew,
                    "SEW near miss: ends agree within {reach:.2e}, middles off {:.2e} / {:.2e} (widths {:.2e}, {:.2e}) at {:?}; foot on other at {:.6} (range {:?}, domain {:?}, periodic {}) distance {:.2e}",
                    other.off(self.middle, tol)?,
                    self.off(other.middle, tol)?,
                    self.width,
                    other.width,
                    self.middle,
                    foot.parameter,
                    other.range,
                    other.curve.domain(),
                    other.curve.is_periodic(),
                    foot.distance
                );
            }
            return Ok(None);
        }
        // A closed edge meets the other's ends both ways round; its sense is
        // the one whose quarter points lie the nearer.
        if along && against {
            let [q1, q3] = self.quarters;
            let [p1, p3] = other.quarters;
            let forward = q1.distance(p1) + q3.distance(p3);
            let backward = q1.distance(p3) + q3.distance(p1);
            return Ok(Some(backward < forward));
        }
        Ok(Some(!along))
    }
}

/// Edge starts binned for the twin search. Two edges are one only when
/// each end of one meets an end of the other, so an edge's twin starts
/// within reach of one of its ends, and the edges binned near either end
/// are every edge that could match. A pair is compared within the wider
/// of its two edges' widths, so the few loose edges an import can carry
/// are binned apart: the tight edges' cells are sized by the tight edges,
/// and one loose edge does not coarsen the search for all of them.
struct StartBins {
    /// Edges no wider than `cell`, by instance.
    tight: FastMap<usize, Bins>,
    cell: f64,
    /// Edges wider than `cell`, in cells sized to the widest, by instance.
    loose: FastMap<usize, Bins>,
    widest: f64,
    /// Each catalogued edge's instance; only edges of one instance are
    /// twins.
    instances: Vec<usize>,
}

impl StartBins {
    fn new(catalogue: &[(TShapeId, Fingerprint)], instances: Vec<usize>, tol: Tolerances) -> Self {
        let mut widths: Vec<f64> = catalogue
            .iter()
            .map(|(_, print)| print.width.max(tol.confusion()))
            .collect();
        widths.sort_by(f64::total_cmp);
        let widest = widths.last().copied().unwrap_or(tol.confusion());
        // The width nine in ten edges keep within.
        let cell = widths
            .get(widths.len().saturating_sub(1) * 9 / 10)
            .copied()
            .unwrap_or(tol.confusion());
        let mut tight: FastMap<usize, Bins> = FastMap::default();
        let mut loose: FastMap<usize, Bins> = FastMap::default();
        for (index, (_, print)) in catalogue.iter().enumerate() {
            let of = instances[index];
            if print.width <= cell {
                tight
                    .entry(of)
                    .or_insert_with(|| Bins::new(cell))
                    .insert(print.start, index);
            } else {
                loose
                    .entry(of)
                    .or_insert_with(|| Bins::new(widest))
                    .insert(print.start, index);
            }
        }
        Self {
            tight,
            cell,
            loose,
            widest,
            instances,
        }
    }

    /// The edges of its instance after `i` whose start lies within reach
    /// of either of its ends: every edge that could be its twin, and
    /// perhaps some that are not, in order.
    fn twin_candidates(&self, catalogue: &[(TShapeId, Fingerprint)], i: usize) -> Vec<usize> {
        let print = &catalogue[i].1;
        let of = self.instances[i];
        // A tight edge is compared within this edge's width or its own,
        // which is at most `cell`; a loose one within at most the widest.
        let near_tight = self.cell.max(print.width);
        // An instance with no edge of a kind answers as an empty grid of
        // that kind's cells would.
        let near =
            |bins: &FastMap<usize, Bins>, cell: f64, p: Point, radius: f64| match bins.get(&of) {
                Some(grid) => grid.near(p, radius),
                None => Bins::new(cell).near(p, radius),
            };
        let found = [
            near(&self.tight, self.cell, print.start, near_tight),
            near(&self.tight, self.cell, print.end, near_tight),
            near(&self.loose, self.widest, print.start, self.widest),
            near(&self.loose, self.widest, print.end, self.widest),
        ];
        // A reach wider than the grid answers for is walked: every later
        // edge whose start lies within the widest reach of either end.
        if found.iter().any(Option::is_none) {
            let reach = self.widest.max(near_tight);
            return ((i + 1)..catalogue.len())
                .filter(|&j| {
                    let start = catalogue[j].1.start;
                    self.instances[j] == of
                        && (start.distance(print.start) <= reach
                            || start.distance(print.end) <= reach)
                })
                .collect();
        }
        let mut out: Vec<usize> = found
            .into_iter()
            .flatten()
            .flatten()
            .filter(|&j| j > i)
            .collect();
        out.sort_unstable();
        out.dedup();
        out
    }
}

/// An edge's ends and midpoint, in space.
fn fingerprint(model: &Model, edge: &Shape, tol: Tolerances) -> OgeomResult<Option<Fingerprint>> {
    let Some(data) = model.node(edge).and_then(|n| n.data().as_edge()) else {
        return Ok(None);
    };
    let Some(EdgeRepr::Curve3d {
        curve,
        range,
        location,
    }) = data.curve3d()
    else {
        // A degenerate edge has no curve and no length; there is nothing about
        // it that could match another edge's geometry.
        return Ok(None);
    };
    let Some(geometry) = model.geometry().curve(*curve) else {
        ogeom_bail!(Dangling, "curve is not in this model");
    };
    // The curve sits where its own location puts it, inside wherever the
    // edge is placed: a prism's far end edges are its profile's curves
    // carried along it by a location, not new curves.
    let own = location.composed(model.datums())?;
    let outer = edge.transform(model.datums())?;
    let own_width = data.tolerance.get();
    let bounds = model.children_of(edge)?;
    let reach_of = |vertex: Option<&Shape>| {
        vertex
            .and_then(|v| model.node(v))
            .and_then(|n| n.data().as_vertex())
            .map_or(own_width, |v| own_width.max(v.tolerance.get()))
    };
    let ends = [reach_of(bounds.first()), reach_of(bounds.last())];
    let mut width = own_width;
    for vertex in &bounds {
        if let Some(v) = model.node(vertex).and_then(|n| n.data().as_vertex()) {
            width = width.max(v.tolerance.get());
        }
    }
    use ogeom_geom::Transformable as _;
    let placement = |p: Point| outer.apply(own.apply(p));
    Ok(Some(Fingerprint {
        start: placement(geometry.point_at(range.0, tol)?),
        middle: placement(geometry.point_at(f64::midpoint(range.0, range.1), tol)?),
        end: placement(geometry.point_at(range.1, tol)?),
        quarters: [
            placement(geometry.point_at(range.0 + 0.25 * (range.1 - range.0), tol)?),
            placement(geometry.point_at(range.0 + 0.75 * (range.1 - range.0), tol)?),
        ],
        curve: geometry
            .clone()
            .transformed(&own, tol)?
            .transformed(&outer, tol)?,
        range: *range,
        width,
        ends,
    }))
}

/// A vertex's position in space.
fn placed(model: &Model, vertex: &Shape) -> OgeomResult<Point> {
    let Some(data) = model.node(vertex).and_then(|n| n.data().as_vertex()) else {
        ogeom_bail!(Construction, "expected a vertex");
    };
    Ok(vertex.transform(model.datums())?.apply(data.point))
}

/// Rebuild a face with merged edges in place of the ones they replaced.
fn rebuild_face(
    model: &mut Model,
    face: &Shape,
    merged: &FastMap<TShapeId, (TShapeId, bool)>,
    collapsed: &FastSet<TShapeId>,
    tol: Tolerances,
) -> OgeomResult<Option<(Shape, bool)>> {
    let mut whole = true;
    let Some(data) = model.node(face).and_then(|n| n.data().as_face()).cloned() else {
        ogeom_bail!(Construction, "expected a face");
    };
    // Nothing to substitute: the face is already built on the shared edges, and
    // rebuilding it would only mint a node identical to the one there.
    let mut touched = false;

    // The wires are read as the face stores them, its own sense left out:
    // the rebuilt face takes that sense back at the end, and reading them
    // under it as well would turn every ring of a reversed face around.
    let stored = face.oriented(Orientation::Forward);
    let mut wires = Vec::new();
    for wire in model.ordered_children_of(&stored)? {
        let mut ring = Vec::new();
        let mut shrunk = false;
        for edge in model.ordered_children_of(&wire)? {
            match merged.get(&edge.node()) {
                Some((kept, flipped)) => {
                    touched = true;
                    if collapsed.contains(kept) {
                        shrunk = true;
                        continue;
                    }
                    let mut replacement =
                        Shape::new(*kept, edge.location().clone(), edge.orientation());
                    if *flipped {
                        replacement = replacement.reversed();
                    }
                    ring.push(replacement);
                }
                None => ring.push(edge),
            }
        }
        // A ring that merging collapsed onto one edge, walked out and back,
        // bounds no area: the sliver between two coincident strands that the
        // sew has just found to be one edge. So does one that, the edges
        // shrunk to a point left out, walks each of its edges once each way:
        // a sliver whose sides were found to be one edge piece by piece.
        // Such a ring is dropped, and a face whose outer ring it was with it.
        let one_edge = !ring.is_empty() && ring.iter().all(|e| e.node() == ring[0].node());
        let out_and_back = shrunk
            && ring.iter().all(|e| {
                let walks = |o: Orientation| {
                    ring.iter()
                        .filter(|f| f.node() == e.node() && f.orientation() == o)
                        .count()
                };
                walks(Orientation::Forward) == 1 && walks(Orientation::Reversed) == 1
            });
        if (one_edge && ring.len() >= 2) || out_and_back {
            if wires.is_empty() {
                return Ok(None);
            }
            whole = false;
            continue;
        }
        let wire = match make_wire(model, &ring, tol) {
            Ok(w) => w.shape,
            Err(e) => {
                if diag::enabled(Channel::Sew) {
                    ogeom_core::diag!(Channel::Sew, "SEW WIRE FAIL: {e}");
                    for edge in &ring {
                        if let Some((a, b)) = edge_vertices(model, edge)? {
                            let (pa, pb) = (placed(model, &a)?, placed(model, &b)?);
                            let fp = fingerprint(model, edge, tol)?;
                            ogeom_core::diag!(
                                Channel::Sew,
                                "   edge {:?}{} ({:.5},{:.5},{:.5}) v{} -> ({:.5},{:.5},{:.5}) v{} width {:.2e}",
                                edge.node(),
                                if edge.orientation() == ogeom_topo::Orientation::Reversed {
                                    " rev"
                                } else {
                                    ""
                                },
                                pa.x,
                                pa.y,
                                pa.z,
                                a.node().index(),
                                pb.x,
                                pb.y,
                                pb.z,
                                b.node().index(),
                                fp.map_or(0.0, |f| f.width)
                            );
                        }
                    }
                }
                return Err(e);
            }
        };
        wires.push(wire);
    }
    if !touched {
        return Ok(Some((face.clone(), whole)));
    }
    if wires.is_empty() {
        return Ok(None);
    }
    let sewn = match make_face_placed_on(model, data.surface, &data.location, &wires, tol) {
        Ok(built) => built.shape,
        Err(e) => {
            if diag::enabled(Channel::Sew) {
                ogeom_core::diag!(Channel::Sew, "SEW FACE FAIL: {e}");
                for (wi, wire) in wires.iter().enumerate() {
                    for edge in model.ordered_children_of(wire)? {
                        if let Some((a, b)) = edge_vertices(model, &edge)? {
                            let (pa, pb) = (placed(model, &a)?, placed(model, &b)?);
                            ogeom_core::diag!(
                                Channel::Sew,
                                "   wire {wi} edge {:?}{} ({:.5},{:.5},{:.5}) v{} -> ({:.5},{:.5},{:.5}) v{}",
                                edge.node(),
                                if edge.orientation() == ogeom_topo::Orientation::Reversed {
                                    " rev"
                                } else {
                                    ""
                                },
                                pa.x,
                                pa.y,
                                pa.z,
                                a.node().index(),
                                pb.x,
                                pb.y,
                                pb.z,
                                b.node().index()
                            );
                        }
                    }
                }
            }
            return Err(e);
        }
    };
    Ok(Some((
        if face.orientation() == Orientation::Reversed {
            sewn.reversed()
        } else {
            sewn
        },
        whole,
    )))
}

/// How many times the faces use each edge, and how many of those uses walk
/// it forward.
fn walks<'a>(
    model: &Model,
    faces: impl Iterator<Item = &'a Shape>,
) -> OgeomResult<FastMap<(TShapeId, Place), (usize, usize)>> {
    let mut uses: FastMap<(TShapeId, Place), (usize, usize)> = FastMap::default();
    for face in faces {
        for edge in explore(model, face, Filter::OfType(ShapeType::Edge))? {
            if model
                .node(&edge)
                .and_then(|n| n.data().as_edge())
                .is_some_and(|d| d.degenerate)
            {
                continue;
            }
            let walk = uses
                .entry((edge.node(), standing(model, edge.location())?))
                .or_default();
            walk.0 += 1;
            if edge.orientation() == Orientation::Forward {
                walk.1 += 1;
            }
        }
    }
    Ok(uses)
}

/// Whether every edge used by two faces is walked once each way.
fn walked_each_way(uses: &FastMap<(TShapeId, Place), (usize, usize)>) -> bool {
    uses.values()
        .all(|(count, forward)| *count != 2 || *forward == 1)
}

/// Where an occurrence stands, as sewing tells two occurrences of one node
/// apart: the transform its placement composes to, entry for entry. Two
/// placements that compose to the same transform (two datums holding one
/// translation, or a datum holding the identity inside another) put the
/// node in one place, and a placement that moves nothing is none.
///
/// Exactly, not within a tolerance: two transforms that differ by rounding
/// put a node a rounding apart, and the occurrences are then told apart and
/// baked where they stand, which is right either way.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
struct Place([u64; 13]);

impl Place {
    /// Where nothing is placed.
    fn unplaced() -> Self {
        Self::of(&ogeom_math::Transform::IDENTITY)
    }

    /// Whether the transform keeps every distance: its scale has magnitude
    /// exactly one. A scale a rounding off one is a scale.
    fn is_rigid(self) -> bool {
        f64::from_bits(self.0[9]).abs() == 1.0
    }

    fn of(t: &ogeom_math::Transform) -> Self {
        // A zero of either sign is one entry.
        let bits = |x: f64| (x + 0.0).to_bits();
        let m = t.linear().rows;
        let v = t.translation_vector();
        Self([
            bits(m[0][0]),
            bits(m[0][1]),
            bits(m[0][2]),
            bits(m[1][0]),
            bits(m[1][1]),
            bits(m[1][2]),
            bits(m[2][0]),
            bits(m[2][1]),
            bits(m[2][2]),
            bits(t.scale_factor()),
            bits(v.x),
            bits(v.y),
            bits(v.z),
        ])
    }
}

/// Where an occurrence placed by `location` stands.
fn standing(model: &Model, location: &Location) -> OgeomResult<Place> {
    if location.is_identity() {
        return Ok(Place::unplaced());
    }
    Ok(Place::of(&location.composed(model.datums())?))
}

/// Group faces by whether they share an edge where it stands,
/// transitively.
fn connected_groups(model: &Model, faces: &[Shape]) -> OgeomResult<Vec<Vec<usize>>> {
    let mut group_of: Vec<usize> = (0..faces.len()).collect();
    let mut edges_of = Vec::with_capacity(faces.len());
    for face in faces {
        edges_of.push(
            explore_unique(model, face, ShapeType::Edge)?
                .into_iter()
                .map(|e| Ok((e.node(), standing(model, e.location())?)))
                .collect::<OgeomResult<Vec<_>>>()?,
        );
    }

    // Union-find: each face joins the first face seen with each of its
    // edges, which joins it to every face sharing that edge transitively.
    let mut first_user: FastMap<(TShapeId, Place), usize> = FastMap::default();
    for (i, edges) in edges_of.iter().enumerate() {
        for edge in edges {
            let j = *first_user.entry(*edge).or_insert(i);
            let (a, b) = (find(&mut group_of, j), find(&mut group_of, i));
            if a != b {
                group_of[b] = a;
            }
        }
    }

    let mut groups: FastMap<usize, Vec<usize>> = FastMap::default();
    for i in 0..faces.len() {
        groups.entry(find(&mut group_of, i)).or_default().push(i);
    }
    let mut out: Vec<Vec<usize>> = groups.into_values().collect();
    // Deterministic: a result whose shells come back in a different order each
    // run is one nobody can compare against.
    out.sort_by_key(|group| group.first().map(|&i| faces[i].node()));
    Ok(out)
}

/// Follow a union-find chain to its root.
fn find(parent: &mut [usize], mut i: usize) -> usize {
    // Halving the path on the way up keeps every chain short.
    while parent[i] != i {
        parent[i] = parent[parent[i]];
        i = parent[i];
    }
    i
}

/// Edges still used by exactly one face where they stand.
fn free_edges(model: &Model, faces: &[Shape]) -> OgeomResult<Vec<Shape>> {
    let mut uses: FastMap<(TShapeId, Place), (usize, Shape)> = FastMap::default();
    for face in faces {
        for edge in explore(model, face, Filter::OfType(ShapeType::Edge))? {
            if model
                .node(&edge)
                .and_then(|n| n.data().as_edge())
                .is_some_and(|d| d.degenerate)
            {
                continue;
            }
            let at = standing(model, edge.location())?;
            let entry = uses.entry((edge.node(), at)).or_insert((0, edge.clone()));
            entry.0 += 1;
        }
    }
    let mut out: Vec<Shape> = uses
        .into_values()
        .filter(|(count, _)| count % 2 == 1)
        .map(|(_, edge)| edge)
        .collect();
    out.sort_by_key(Shape::node);
    Ok(out)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used)]
mod tests {
    use super::*;
    use crate::{check_tessellation, is_shell_closed, make_box, make_polygon};
    use ogeom_geom::PlaneSurface;
    use ogeom_math::{Frame, Plane, Vector};
    use ogeom_topo::Location;

    const T: Tolerances = Tolerances::millimetres();

    fn fine() -> ogeom_mesh::Deflection {
        ogeom_mesh::Deflection {
            chord: 0.02,
            ..ogeom_mesh::Deflection::default()
        }
    }

    /// A flat face on `corners`, built from its own fresh edges so it shares
    /// nothing with anything else.
    fn loose_polygon<const N: usize>(model: &mut Model, corners: [Point; N]) -> Shape {
        let wire = make_polygon(model, &corners, true, T).unwrap().shape;
        let normal =
            ogeom_math::Direction::from_cross(corners[1] - corners[0], corners[2] - corners[1], T)
                .unwrap();
        let frame = ogeom_math::Frame::new(
            corners[0],
            normal,
            ogeom_math::Direction::new(corners[1] - corners[0], T).unwrap(),
            T,
        )
        .unwrap();
        let surface = model
            .geometry_mut()
            .add_surface(PlaneSurface::new(Plane::new(frame)).into());
        for edge in model.children_of(&wire).unwrap() {
            let (a, b) = crate::edge_vertices(model, &edge).unwrap().unwrap();
            let (pa, pb) = (placed(model, &a).unwrap(), placed(model, &b).unwrap());
            let flat = |p: Point| {
                let l = frame.to_local(p);
                ogeom_math::Point2::new(l.x, l.y)
            };
            crate::attach_pcurve(
                model,
                &edge,
                ogeom_geom::Line2d::segment(flat(pa), flat(pb), T)
                    .unwrap()
                    .into(),
                surface,
                Location::identity(),
                (0.0, pa.distance(pb)),
            )
            .unwrap();
        }
        crate::make_face_on(model, surface, std::slice::from_ref(&wire), T)
            .unwrap()
            .shape
    }

    /// A mirrored box beside two loose squares that join, and a moved
    /// square beside an unplaced one it meets: the placements are mixed, so
    /// the placed faces are baked and every edge is compared where it
    /// stands. The box closes facing out where the mirror puts it, and the
    /// squares join along the edge they meet at.
    #[test]
    fn placed_faces_beside_unplaced_ones_are_sewn_where_they_stand() {
        let at = |x: f64, y: f64| Point::new(x, y, 0.0);
        let mut model = Model::new();
        let solid = make_box(&mut model, Frame::WORLD, (2.0, 3.0, 4.0), T)
            .unwrap()
            .shape;
        let mirror = ogeom_math::Transform::plane_mirror(
            Point::new(-5.0, 0.0, 0.0),
            ogeom_math::Direction::X,
        );
        let placement = Location::of(model.add_datum(mirror));
        let mut faces: Vec<Shape> = explore_unique(&model, &solid, ShapeType::Face)
            .unwrap()
            .iter()
            .map(|f| f.moved(&placement))
            .collect();
        faces.push(loose_polygon(
            &mut model,
            [at(20.0, 0.0), at(21.0, 0.0), at(21.0, 1.0), at(20.0, 1.0)],
        ));
        faces.push(loose_polygon(
            &mut model,
            [at(21.0, 0.0), at(22.0, 0.0), at(22.0, 1.0), at(21.0, 1.0)],
        ));
        let sewn = sew_measured(&mut model, &faces, T).unwrap();
        assert_eq!(sewn.joined, 1);
        assert_eq!(sewn.shells.len(), 2);
        let closed: Vec<&Shape> = sewn
            .shells
            .iter()
            .filter(|s| is_shell_closed(&model, s).unwrap())
            .collect();
        assert_eq!(closed.len(), 1);
        let box_shell = closed[0];
        assert!(crate::check(&model, box_shell, T).unwrap().is_valid());
        let props = crate::volume_as_flagged(&model, box_shell, fine(), None, T).unwrap();
        approx::assert_relative_eq!(props.mass, 24.0, max_relative = 1e-9);
        // The box's middle, (1, 1.5, 2), mirrored in the plane x = -5.
        assert!(props.centre.distance(Point::new(-11.0, 1.5, 2.0)) < 1e-9);

        let mut model = Model::new();
        let first = loose_polygon(
            &mut model,
            [at(0.0, 0.0), at(1.0, 0.0), at(1.0, 1.0), at(0.0, 1.0)],
        );
        let second = loose_polygon(
            &mut model,
            [at(11.0, 0.0), at(12.0, 0.0), at(12.0, 1.0), at(11.0, 1.0)],
        );
        let shift = ogeom_math::Transform::translation(Vector::new(-10.0, 0.0, 0.0));
        let second = second.moved(&Location::of(model.add_datum(shift)));
        let sewn = sew_measured(&mut model, &[first, second], T).unwrap();
        assert_eq!(sewn.joined, 1);
        assert_eq!(sewn.shells.len(), 1);
        assert_eq!(sewn.free_edges.len(), 6);
    }

    /// A box with one face placed by a datum holding the identity and
    /// another swapped for a loose copy: the edges the placed face shares
    /// stand where they stood, so nothing is baked and the copy joins as it
    /// does beside the unplaced box.
    #[test]
    fn a_placement_that_moves_nothing_does_not_place_an_edge_twice() {
        for placed in [false, true] {
            let mut model = Model::new();
            let solid = make_box(&mut model, Frame::WORLD, (2.0, 3.0, 4.0), T)
                .unwrap()
                .shape;
            let mut faces = explore_unique(&model, &solid, ShapeType::Face).unwrap();
            let on_top = |model: &Model, f: &Shape| {
                explore_unique(model, f, ShapeType::Vertex)
                    .unwrap()
                    .iter()
                    .all(|v| model.node(v).unwrap().data().as_vertex().unwrap().point.z > 3.9)
            };
            let top = faces.iter().position(|f| on_top(&model, f)).unwrap();
            faces[top] = loose_polygon(
                &mut model,
                [
                    Point::new(0.0, 0.0, 4.0),
                    Point::new(2.0, 0.0, 4.0),
                    Point::new(2.0, 3.0, 4.0),
                    Point::new(0.0, 3.0, 4.0),
                ],
            );
            if placed {
                let still = Location::of(model.add_datum(ogeom_math::Transform::IDENTITY));
                let other = usize::from(top == 0);
                faces[other] = faces[other].moved(&still);
            }
            let sewn = sew_measured(&mut model, &faces, T).unwrap();
            assert_eq!(sewn.shells.len(), 1, "{placed}");
            assert_eq!(sewn.joined, 4, "{placed}");
            assert!(sewn.free_edges.is_empty(), "{placed}");
        }
    }

    /// Two unit squares side by side, the second a twentieth of a
    /// millimetre off: sewn across a tenth they are one shell of one joined
    /// pair with nothing broken; across a hundredth they stay apart.
    #[test]
    fn squares_a_little_apart_sew_across_the_gap_asked_for() {
        let at = |x: f64, y: f64| Point::new(x, y, 0.0);
        for (gap, shells, joined) in [(0.1, 1, 1), (0.01, 2, 0)] {
            let mut model = Model::new();
            let first = loose_polygon(
                &mut model,
                [at(0.0, 0.0), at(1.0, 0.0), at(1.0, 1.0), at(0.0, 1.0)],
            );
            let second = loose_polygon(
                &mut model,
                [at(1.05, 0.0), at(2.05, 0.0), at(2.05, 1.0), at(1.05, 1.0)],
            );
            let sewn = sew_within(&mut model, &[first, second], gap, T).unwrap();
            assert_eq!(sewn.shells.len(), shells, "gap {gap}");
            assert_eq!(sewn.joined, joined, "gap {gap}");
            if shells == 1 {
                let d = crate::check(&model, &sewn.shells[0], T).unwrap();
                assert!(d.is_usable(), "{d}");
            }
        }
    }

    /// A strip a twentieth wide between two unit squares, its sides each in
    /// two pieces and its end standing on a third square's side, all four
    /// loose, sewn across a tenth: the strip's end shrinks to a point and
    /// its sides are found to be the squares' edges piece by piece, so it
    /// bounds nothing and goes, and the third square walks no edge where
    /// the strip's end was. Kept, the strip walked each of its sides out
    /// and back, and the edge shrunk to a point.
    #[test]
    fn a_strip_narrower_than_the_gap_between_faces_goes() {
        let at = |x: f64, y: f64| Point::new(x, y, 0.0);
        let mut model = Model::new();
        let below = loose_polygon(
            &mut model,
            [
                at(1.0, -1.0),
                at(1.0, 0.0),
                at(0.5, 0.0),
                at(0.0, 0.0),
                at(0.0, -1.0),
            ],
        );
        let strip = loose_polygon(
            &mut model,
            [
                at(1.0, 0.0),
                at(1.0, 0.05),
                at(0.5, 0.05),
                at(0.0, 0.05),
                at(0.0, 0.0),
                at(0.5, 0.0),
            ],
        );
        let above = loose_polygon(
            &mut model,
            [
                at(1.0, 0.05),
                at(1.0, 1.05),
                at(0.0, 1.05),
                at(0.0, 0.05),
                at(0.5, 0.05),
            ],
        );
        let beside = loose_polygon(
            &mut model,
            [
                at(2.0, -1.0),
                at(2.0, 1.05),
                at(1.0, 1.05),
                at(1.0, 0.05),
                at(1.0, 0.0),
                at(1.0, -1.0),
            ],
        );
        let sewn = sew_within(&mut model, &[below, strip, above, beside], 0.1, T).unwrap();
        assert_eq!(sewn.shells.len(), 1);
        let shell = &sewn.shells[0];
        let faces = explore_unique(&model, shell, ShapeType::Face).unwrap();
        assert_eq!(faces.len(), 3);
        for face in &faces {
            for edge in explore_unique(&model, face, ShapeType::Edge).unwrap() {
                let (a, b) = crate::edge_vertices(&model, &edge).unwrap().unwrap();
                assert!(!a.is_same(&b), "an edge shrunk to a point is walked");
            }
        }
        let d = crate::check(&model, shell, T).unwrap();
        assert!(d.is_usable(), "{d}");
    }

    /// A unit square whose top is an arc bowing a twentieth of a millimetre
    /// up, and the square above it on the chord: sewn across a tenth, arc
    /// and chord are one edge, which states how far the chord stands off
    /// the arc, and the vertices it ends on reach as far.
    #[test]
    fn an_edge_sewn_across_a_bow_widens_its_vertices_with_it() {
        let at = |x: f64, y: f64| Point::new(x, y, 0.0);
        let mut model = Model::new();
        let circle =
            ogeom_math::Circle::through(at(1.0, 0.0), at(0.5, 0.05), at(0.0, 0.0), T).unwrap();
        let param = |p: Point| ogeom_math::elementary::circle_parameter(&circle, p, T).unwrap();
        let (from, middle) = (param(at(1.0, 0.0)), param(at(0.5, 0.05)));
        let to = param(at(0.0, 0.0));
        let span = |a: f64, b: f64| (b - a).rem_euclid(core::f64::consts::TAU);
        let (lo, hi) = if span(from, middle) < span(from, to) {
            (from, from + span(from, to))
        } else {
            (to, to + span(to, from))
        };
        let corners = [at(0.0, -1.0), at(1.0, -1.0), at(1.0, 0.0), at(0.0, 0.0)];
        let vertices: Vec<Shape> = corners
            .iter()
            .map(|&p| crate::make_vertex(&mut model, p).shape)
            .collect();
        let mut edges = Vec::new();
        for k in [0, 1, 3] {
            let (a, b) = (corners[k], corners[(k + 1) % 4]);
            let line = ogeom_geom::LineCurve::segment(a, b, T).unwrap();
            edges.push(
                crate::make_edge_between(
                    &mut model,
                    line.into(),
                    (0.0, a.distance(b)),
                    &vertices[k],
                    &vertices[(k + 1) % 4],
                    T,
                )
                .unwrap()
                .shape,
            );
        }
        let (start, end) = if lo == from { (2, 3) } else { (3, 2) };
        let arc = crate::make_edge_between(
            &mut model,
            ogeom_geom::CircleCurve::new(circle).into(),
            (lo, hi),
            &vertices[start],
            &vertices[end],
            T,
        )
        .unwrap()
        .shape;
        edges.insert(2, if start == 2 { arc } else { arc.reversed() });
        let plane = || PlaneSurface::new(Plane::new(Frame::WORLD)).into();
        let below = crate::make_face_with_pcurves(&mut model, plane(), &[edges], T)
            .unwrap()
            .shape;
        let wire = make_polygon(
            &mut model,
            &[at(0.0, 0.0), at(1.0, 0.0), at(1.0, 1.0), at(0.0, 1.0)],
            true,
            T,
        )
        .unwrap()
        .shape;
        let ring = model.ordered_children_of(&wire).unwrap();
        let above = crate::make_face_with_pcurves(&mut model, plane(), &[ring], T)
            .unwrap()
            .shape;
        let sewn = sew_within(&mut model, &[below, above], 0.1, T).unwrap();
        assert_eq!((sewn.shells.len(), sewn.joined), (1, 1));
        let d = crate::check(&model, &sewn.shells[0], T).unwrap();
        assert!(d.is_usable(), "{d}");
    }

    /// A 10 mm edge against two 5 mm edges along it: the long edge is split
    /// where the short ones meet, and the three faces sew into one shell.
    #[test]
    fn a_long_edge_against_two_short_ones_is_split_and_sewn() {
        let at = |x: f64, y: f64| Point::new(x, y, 0.0);
        let mut model = Model::new();
        let long = loose_polygon(
            &mut model,
            [at(0.0, 0.0), at(10.0, 0.0), at(10.0, 10.0), at(0.0, 10.0)],
        );
        let left = loose_polygon(
            &mut model,
            [at(0.0, -5.0), at(5.0, -5.0), at(5.0, 0.0), at(0.0, 0.0)],
        );
        let right = loose_polygon(
            &mut model,
            [at(5.0, -5.0), at(10.0, -5.0), at(10.0, 0.0), at(5.0, 0.0)],
        );
        let sewn = sew_within(&mut model, &[long, left, right], 1e-3, T).unwrap();
        assert_eq!(sewn.shells.len(), 1);
        assert_eq!(sewn.joined, 3);
        let d = crate::check(&model, &sewn.shells[0], T).unwrap();
        assert!(d.is_usable(), "{d}");
    }

    /// A circular segment whose arc runs past the top of its circle, beside
    /// two annular pieces whose inner arcs meet right at that top. The
    /// segment's arc is split there and sewn to both, though its default
    /// polyline cuts under the top and leaves the vertex outside its box.
    #[test]
    fn an_arc_is_split_at_a_vertex_on_its_bulge() {
        use ogeom_geom::{CircleCurve, Curve, LineCurve, SurfaceGeometry};
        let mut model = Model::new();
        let turn = 130_f64.to_radians();
        let circle = |r: f64| -> Curve {
            CircleCurve::new(ogeom_math::Circle::new(Frame::WORLD, r, T).unwrap()).into()
        };
        let on = |r: f64, a: f64| Point::new(r * a.cos(), r * a.sin(), 0.0);
        // A ring through the corners `(radius, angle)` in turn, each edge
        // the arc about the origin where the radius holds and the line
        // across where it changes.
        let ring = |model: &mut Model, corners: &[(f64, f64)]| -> Vec<Shape> {
            let vertices: Vec<Shape> = corners
                .iter()
                .map(|&(r, a)| crate::make_vertex(model, on(r, a)).shape)
                .collect();
            let n = corners.len();
            (0..n)
                .map(|k| {
                    let ((r, a), (_, b)) = (corners[k], corners[(k + 1) % n]);
                    let (from, to) = (&vertices[k], &vertices[(k + 1) % n]);
                    if (corners[(k + 1) % n].0 - r).abs() > 0.0 {
                        let curve =
                            LineCurve::segment(on(r, a), on(corners[(k + 1) % n].0, b), T).unwrap();
                        let range = ogeom_geom::Curve3d::domain(&curve);
                        crate::make_edge_between(model, Curve::Line(curve), range, from, to, T)
                            .unwrap()
                            .shape
                    } else if a < b {
                        crate::make_edge_between(model, circle(r), (a, b), from, to, T)
                            .unwrap()
                            .shape
                    } else {
                        crate::make_edge_between(model, circle(r), (b, a), to, from, T)
                            .unwrap()
                            .shape
                            .reversed()
                    }
                })
                .collect()
        };
        let plane: SurfaceGeometry = PlaneSurface::new(Plane::new(Frame::WORLD)).into();
        let quarter = core::f64::consts::FRAC_PI_2;
        // The segment's chord is a line between two corners on one circle.
        let segment = {
            let a = crate::make_vertex(&mut model, on(10.0, 0.0)).shape;
            let b = crate::make_vertex(&mut model, on(10.0, turn)).shape;
            let chord = LineCurve::segment(on(10.0, turn), on(10.0, 0.0), T).unwrap();
            let range = ogeom_geom::Curve3d::domain(&chord);
            vec![
                crate::make_edge_between(&mut model, circle(10.0), (0.0, turn), &a, &b, T)
                    .unwrap()
                    .shape,
                crate::make_edge_between(&mut model, Curve::Line(chord), range, &b, &a, T)
                    .unwrap()
                    .shape,
            ]
        };
        let first = ring(
            &mut model,
            &[(10.0, 0.0), (12.0, 0.0), (12.0, quarter), (10.0, quarter)],
        );
        let second = ring(
            &mut model,
            &[(10.0, quarter), (12.0, quarter), (12.0, turn), (10.0, turn)],
        );
        let faces: Vec<Shape> = [segment, first, second]
            .into_iter()
            .map(|ring| {
                crate::make_face_with_pcurves(&mut model, plane.clone(), &[ring], T)
                    .unwrap()
                    .shape
            })
            .collect();
        let sewn = sew_within(&mut model, &faces, 1e-6, T).unwrap();
        assert_eq!(sewn.shells.len(), 1);
        // The segment's arc against both inner arcs, and the two pieces'
        // lines between them.
        assert_eq!(sewn.joined, 3);
    }

    /// A prism's walls with a lid built apart at each end: the walls' end
    /// edges are the profile's edges, the top ones carried up the prism,
    /// and both lids sew on, closing the box.
    #[test]
    fn a_prism_s_walls_sew_to_lids_at_both_ends() {
        let mut model = Model::new();
        let at = |x: f64, y: f64, z: f64| Point::new(x, y, z);
        let profile = make_polygon(
            &mut model,
            &[
                at(0.0, 0.0, 0.0),
                at(10.0, 0.0, 0.0),
                at(10.0, 10.0, 0.0),
                at(0.0, 10.0, 0.0),
            ],
            true,
            T,
        )
        .unwrap()
        .shape;
        let walls = crate::make_prism(&mut model, &profile, Vector::new(0.0, 0.0, 5.0), T)
            .unwrap()
            .shape;
        let mut faces = explore_unique(&model, &walls, ShapeType::Face).unwrap();
        faces.push(loose_polygon(
            &mut model,
            [
                at(0.0, 0.0, 0.0),
                at(0.0, 10.0, 0.0),
                at(10.0, 10.0, 0.0),
                at(10.0, 0.0, 0.0),
            ],
        ));
        faces.push(loose_polygon(
            &mut model,
            [
                at(0.0, 0.0, 5.0),
                at(10.0, 0.0, 5.0),
                at(10.0, 10.0, 5.0),
                at(0.0, 10.0, 5.0),
            ],
        ));
        let sewn = sew(&mut model, &faces, T).unwrap();
        assert_eq!(sewn.shells.len(), 1);
        assert_eq!(sewn.joined, 8);
        assert!(sewn.free_edges.is_empty());
        assert!(is_shell_closed(&model, &sewn.shells[0]).unwrap());
        let solid = crate::make_solid(&mut model, &sewn.shells).unwrap().shape;
        let volume = crate::volume_properties(&model, &solid, fine(), T)
            .unwrap()
            .mass;
        assert!((volume.abs() - 500.0).abs() < 1e-6, "{volume}");
    }

    /// A 10 x 10 x 5 box's six faces: a prism's four walls, turned to face
    /// in where `walls_in`, and two lids built apart, the bottom one wound
    /// to face up into the box where `bottom_in` and down out of it
    /// otherwise; the top one faces up.
    fn box_faces(model: &mut Model, walls_in: bool, bottom_in: bool) -> Vec<Shape> {
        box_faces_in(model, walls_in, bottom_in, Frame::WORLD)
    }

    /// [`box_faces`] laid out in `frame`.
    fn box_faces_in(
        model: &mut Model,
        walls_in: bool,
        bottom_in: bool,
        frame: Frame,
    ) -> Vec<Shape> {
        let at = |x: f64, y: f64, z: f64| {
            frame.origin()
                + frame.x().vector() * x
                + frame.y().vector() * y
                + frame.z().vector() * z
        };
        let square = |z: f64| {
            [
                at(0.0, 0.0, z),
                at(10.0, 0.0, z),
                at(10.0, 10.0, z),
                at(0.0, 10.0, z),
            ]
        };
        let profile = make_polygon(model, &square(0.0), true, T).unwrap().shape;
        let walls = crate::make_prism(model, &profile, frame.z().vector() * 5.0, T)
            .unwrap()
            .shape;
        let mut faces: Vec<Shape> = explore_unique(model, &walls, ShapeType::Face)
            .unwrap()
            .into_iter()
            .map(|f| if walls_in { f.reversed() } else { f })
            .collect();
        let mut bottom = square(0.0);
        if !bottom_in {
            bottom.reverse();
        }
        faces.push(loose_polygon(model, bottom));
        faces.push(loose_polygon(model, square(5.0)));
        faces
    }

    /// The solid a sewn closed shell bounds, checked valid with no face
    /// facing into it, and its volume.
    fn solid_volume(model: &mut Model, shell: &Shape) -> f64 {
        let solid = crate::make_solid(model, std::slice::from_ref(shell))
            .unwrap()
            .shape;
        let d = crate::check(model, &solid, T).unwrap();
        assert!(d.is_valid(), "{d}");
        assert!(
            crate::inside_out_faces(model, &solid, T)
                .unwrap()
                .is_empty()
        );
        crate::volume_properties(model, &solid, ogeom_mesh::Deflection::default(), T)
            .unwrap()
            .mass
    }

    /// Both lids of a box filled the same way round, so the bottom one
    /// faces into the box: sewn, that lid is turned over, every edge is
    /// walked once each way and the box measures its volume.
    #[test]
    fn a_lid_facing_into_the_box_is_turned_over_when_sewn() {
        let mut model = Model::new();
        let faces = box_faces(&mut model, false, true);
        let sewn = sew(&mut model, &faces, T).unwrap();
        assert!(sewn.free_edges.is_empty());
        assert_eq!(
            crate::check::edges_walked_one_way(&model, &sewn.shells[0]),
            0
        );
        let image = sewn.history.modified(&faces[4]);
        assert_eq!(image.len(), 1);
        assert_ne!(image[0].orientation(), faces[4].orientation());
        let volume = solid_volume(&mut model, &sewn.shells[0]);
        assert!((volume - 500.0).abs() < 1e-9, "{volume}");
    }

    /// A box whose walls face in and whose lids face out: the lids are
    /// turned to agree with the walls, and the shell, then facing in as a
    /// whole, is turned over to face out.
    #[test]
    fn a_closed_shell_whose_faces_disagree_is_turned_to_face_out() {
        let mut model = Model::new();
        let faces = box_faces(&mut model, true, false);
        let sewn = sew(&mut model, &faces, T).unwrap();
        for face in &faces[..4] {
            assert_ne!(
                sewn.history.modified(face)[0].orientation(),
                face.orientation()
            );
        }
        for face in &faces[4..] {
            assert!(sewn.history.copy_of(face).is_some());
        }
        let volume = solid_volume(&mut model, &sewn.shells[0]);
        assert!((volume - 500.0).abs() < 1e-9, "{volume}");
    }

    /// The box whose walls face in and whose lids face out, up to 2e7 from
    /// the origin: which way the sewn shell faces is read off the volume it
    /// encloses, a sum the box's own size, so the walls are turned there as
    /// at the origin and the shell faces out.
    #[test]
    fn a_closed_shell_far_from_the_origin_whose_faces_disagree_is_turned_to_face_out() {
        for o in [0.0, 1e6, 1e7, 2e7] {
            let mut model = Model::new();
            let n = ogeom_math::Direction::new(Vector::new(1.0, 1.0, 1.0), T).unwrap();
            let frame = Frame::new(Point::new(o, -o, o), n, ogeom_math::Direction::X, T).unwrap();
            let faces = box_faces_in(&mut model, true, false, frame);
            let sewn = sew(&mut model, &faces, T).unwrap();
            for face in &faces[..4] {
                assert_ne!(
                    sewn.history.modified(face)[0].orientation(),
                    face.orientation(),
                    "o {o:e}: a wall facing in is turned"
                );
            }
            let mesh = ogeom_mesh::triangulate(
                &model,
                &sewn.shells[0],
                ogeom_mesh::Deflection::default(),
                T,
            )
            .unwrap();
            let volume = mesh.volume();
            assert!((volume - 500.0).abs() < 1e-6, "o {o:e}: {volume}");
        }
    }

    /// A box whose six faces all face in, so every edge is already walked
    /// once each way: sewing turns nothing (the shell may bound a void),
    /// and the solid made of it faces out.
    #[test]
    fn a_closed_shell_facing_in_throughout_makes_a_solid_facing_out() {
        let mut model = Model::new();
        let mut faces = box_faces(&mut model, true, true);
        faces[5] = faces[5].reversed();
        let sewn = sew(&mut model, &faces, T).unwrap();
        assert!(sewn.free_edges.is_empty());
        for face in &faces {
            let image = sewn
                .history
                .copy_of(face)
                .cloned()
                .unwrap_or_else(|| sewn.history.modified(face)[0].clone());
            assert_eq!(image.orientation(), face.orientation());
        }
        let volume = solid_volume(&mut model, &sewn.shells[0]);
        assert!((volume - 500.0).abs() < 1e-9, "{volume}");
    }

    /// Three unit squares in a row, the middle one wound to face down:
    /// sewn, the middle one is turned to agree with the two beside it, the
    /// others are copies, and every shared edge is walked once each way.
    #[test]
    fn a_sheet_turns_the_one_face_walking_against_its_neighbours() {
        let mut model = Model::new();
        let at = |x: f64, y: f64| Point::new(x, y, 0.0);
        let square = |x: f64| [at(x, 0.0), at(x + 1.0, 0.0), at(x + 1.0, 1.0), at(x, 1.0)];
        let mut middle = square(1.0);
        middle.reverse();
        let faces = vec![
            loose_polygon(&mut model, square(0.0)),
            loose_polygon(&mut model, middle),
            loose_polygon(&mut model, square(2.0)),
        ];
        let sewn = sew(&mut model, &faces, T).unwrap();
        assert_eq!(sewn.shells.len(), 1);
        assert_eq!(sewn.joined, 2);
        assert!(sewn.edges_walked_one_way(&model).unwrap().is_empty());
        let image = sewn.history.modified(&faces[1]);
        assert_eq!(image.len(), 1);
        assert_ne!(image[0].orientation(), faces[1].orientation());
        for face in [&faces[0], &faces[2]] {
            assert!(sewn.history.copy_of(face).is_some());
        }
    }

    /// A band of twelve triangles around a circle, given a half twist so
    /// that its two sides are one: no orientation walks every shared edge
    /// once each way. Sewn, it is one open shell whose faces are all kept
    /// as given, and the edges walked the same way are named.
    #[test]
    fn a_half_twisted_band_is_kept_and_named() {
        let mut model = Model::new();
        let (radius, half_width, steps) = (5.0, 1.0, 6_u32);
        let at = |k: u32, side: f64| {
            let u = std::f64::consts::TAU * f64::from(k) / f64::from(steps);
            let (radial, up) = ((u / 2.0).cos(), (u / 2.0).sin());
            Point::new(
                (radius + side * half_width * radial) * u.cos(),
                (radius + side * half_width * radial) * u.sin(),
                side * half_width * up,
            )
        };
        let mut faces = Vec::new();
        for k in 0..steps {
            faces.push(loose_polygon(
                &mut model,
                [at(k, -1.0), at(k + 1, -1.0), at(k, 1.0)],
            ));
            faces.push(loose_polygon(
                &mut model,
                [at(k + 1, -1.0), at(k + 1, 1.0), at(k, 1.0)],
            ));
        }
        let sewn = sew(&mut model, &faces, T).unwrap();
        assert_eq!(sewn.shells.len(), 1);
        // Six rungs and six diagonals shared, the rim of twelve edges free.
        assert_eq!(sewn.joined, 12);
        assert_eq!(sewn.free_edges.len(), 12);
        for face in &faces {
            assert!(sewn.history.copy_of(face).is_some());
        }
        assert!(!sewn.edges_walked_one_way(&model).unwrap().is_empty());
    }

    #[test]
    fn edges_in_any_order_come_back_as_a_path() {
        let mut model = Model::new();
        let corners = [
            Point::new(0.0, 0.0, 0.0),
            Point::new(1.0, 0.0, 0.0),
            Point::new(1.0, 1.0, 0.0),
            Point::new(0.0, 1.0, 0.0),
        ];
        let wire = make_polygon(&mut model, &corners, true, T).unwrap().shape;
        let mut edges = model.children_of(&wire).unwrap();
        // Shuffled, and some of them turned round.
        edges.swap(0, 2);
        edges[1] = edges[1].reversed();
        edges[3] = edges[3].reversed();

        let ordered = order_edges(&model, &edges, T).unwrap();
        assert_eq!(ordered.len(), 4);
        // A wire only builds if consecutive edges actually meet, so this is the
        // property under test rather than a separate one.
        let rebuilt = make_wire(&mut model, &ordered, T).unwrap().shape;
        assert!(crate::is_wire_closed(&model, &rebuilt, T).unwrap());
    }

    #[test]
    fn edges_that_do_not_form_one_path_are_refused() {
        let mut model = Model::new();
        let a = make_polygon(
            &mut model,
            &[Point::ORIGIN, Point::new(1.0, 0.0, 0.0)],
            false,
            T,
        )
        .unwrap()
        .shape;
        let b = make_polygon(
            &mut model,
            &[Point::new(5.0, 0.0, 0.0), Point::new(6.0, 0.0, 0.0)],
            false,
            T,
        )
        .unwrap()
        .shape;
        let mut edges = model.children_of(&a).unwrap();
        edges.extend(model.children_of(&b).unwrap());

        let err = order_edges(&model, &edges, T).unwrap_err();
        assert!(
            err.to_string().contains("connected path"),
            "unexpected message: {err}"
        );
        assert!(order_edges(&model, &[], T).is_err());
    }

    #[test]
    fn a_branching_network_is_refused_rather_than_arbitrarily_walked() {
        // Three edges from one point. Any path through it drops a branch, and
        // dropping one silently is worse than saying there is no answer.
        let mut model = Model::new();
        let hub = Point::ORIGIN;
        let mut edges = Vec::new();
        for tip in [
            Point::new(1.0, 0.0, 0.0),
            Point::new(0.0, 1.0, 0.0),
            Point::new(0.0, 0.0, 1.0),
        ] {
            let w = make_polygon(&mut model, &[hub, tip], false, T)
                .unwrap()
                .shape;
            edges.extend(model.children_of(&w).unwrap());
        }
        let err = order_edges(&model, &edges, T).unwrap_err();
        assert!(
            err.to_string().contains("branching"),
            "unexpected message: {err}"
        );
    }

    /// A line edge per consecutive pair of `points`, sharing a vertex where
    /// two meet (one vertex for a repeated point), the `k`th running from
    /// its second point to its first where bit `k` of `flip` is set.
    fn chain_of_lines(model: &mut Model, points: &[Point], flip: u32) -> Vec<Shape> {
        let mut vertices: Vec<(Point, Shape)> = Vec::new();
        for p in points {
            if !vertices.iter().any(|(q, _)| q.is_equal(*p, T)) {
                vertices.push((*p, crate::make_vertex(model, *p).shape));
            }
        }
        let vertex = |p: Point| {
            vertices
                .iter()
                .find(|(q, _)| q.is_equal(p, T))
                .unwrap()
                .1
                .clone()
        };
        let mut edges = Vec::new();
        for (k, pair) in points.windows(2).enumerate() {
            let (from, to) = if flip >> k & 1 == 1 {
                (pair[1], pair[0])
            } else {
                (pair[0], pair[1])
            };
            let line: ogeom_geom::Curve =
                ogeom_geom::LineCurve::segment(from, to, T).unwrap().into();
            let range = (0.0, from.distance(to));
            edges.push(
                crate::make_edge_between(model, line, range, &vertex(from), &vertex(to), T)
                    .unwrap()
                    .shape,
            );
        }
        edges
    }

    /// The positions an ordered chain walks through: each edge's start in
    /// turn, then the last edge's end, checking that every edge starts
    /// where the one before it ends.
    fn walked(model: &Model, ordered: &[Shape]) -> Vec<Point> {
        let mut out = Vec::new();
        for edge in ordered {
            let (a, b) = edge_vertices(model, edge).unwrap().unwrap();
            let (a, b) = (placed(model, &a).unwrap(), placed(model, &b).unwrap());
            if let Some(last) = out.last() {
                assert!(a.is_equal(*last, T), "a gap at {a:?} after {last:?}");
                out.pop();
            }
            out.push(a);
            out.push(b);
        }
        out
    }

    #[test]
    fn an_open_chain_orders_whichever_way_its_edges_point() {
        // A walk that turns at every vertex, in and out of the plane, so no
        // two of its vertices are confused.
        let path = [
            Point::new(0.0, 0.0, 0.0),
            Point::new(10.0, 0.0, 0.0),
            Point::new(10.0, 10.0, 0.0),
            Point::new(10.0, 10.0, 7.0),
            Point::new(3.0, 12.0, 7.0),
            Point::new(-4.0, 5.0, 9.0),
        ];
        for count in [2usize, 3, 5] {
            let points = &path[..=count];
            let backwards: Vec<Point> = points.iter().rev().copied().collect();
            for flip in 0..1u32 << count {
                for turn in 0..count {
                    let mut model = Model::new();
                    let mut edges = chain_of_lines(&mut model, points, flip);
                    // Every starting edge of the bag, and the bag both ways.
                    edges.rotate_left(turn);
                    if turn % 2 == 1 {
                        edges.reverse();
                    }
                    let ordered = order_edges(&model, &edges, T).unwrap_or_else(|e| {
                        panic!("{count} edges, flip {flip:b}, turn {turn}: {e}")
                    });
                    // Each edge exactly once, the walk through the chain's
                    // own vertices in order, one free end to the other.
                    assert_eq!(ordered.len(), count);
                    for edge in &edges {
                        assert_eq!(ordered.iter().filter(|o| o.is_same(edge)).count(), 1);
                    }
                    let walk = walked(&model, &ordered);
                    let same = |run: &[Point]| walk.iter().zip(run).all(|(p, q)| p.is_equal(*q, T));
                    assert!(
                        walk.len() == points.len() && (same(points) || same(&backwards)),
                        "{count} edges, flip {flip:b}, turn {turn}: walked {walk:?}"
                    );
                    make_wire(&mut model, &ordered, T).unwrap();
                }
            }
        }
    }

    #[test]
    fn a_loop_of_mixed_directions_orders_to_a_loop() {
        let ring = [
            Point::new(0.0, 0.0, 0.0),
            Point::new(10.0, 0.0, 0.0),
            Point::new(10.0, 10.0, 0.0),
            Point::new(0.0, 10.0, 3.0),
            Point::new(0.0, 0.0, 0.0),
        ];
        for flip in 0..1u32 << 4 {
            let mut model = Model::new();
            let edges = chain_of_lines(&mut model, &ring, flip);
            let ordered = order_edges(&model, &edges, T).unwrap();
            let walk = walked(&model, &ordered);
            assert_eq!(walk.len(), 5);
            assert!(walk[0].is_equal(walk[4], T), "flip {flip:b}: {walk:?}");
            let wire = make_wire(&mut model, &ordered, T).unwrap().shape;
            assert!(crate::is_wire_closed(&model, &wire, T).unwrap());
        }
    }

    #[test]
    fn two_faces_that_touch_are_sewn_into_one_shell() {
        let mut model = Model::new();
        let left = loose_polygon(
            &mut model,
            [
                Point::new(0.0, 0.0, 0.0),
                Point::new(1.0, 0.0, 0.0),
                Point::new(1.0, 1.0, 0.0),
                Point::new(0.0, 1.0, 0.0),
            ],
        );
        let right = loose_polygon(
            &mut model,
            [
                Point::new(1.0, 0.0, 0.0),
                Point::new(2.0, 0.0, 0.0),
                Point::new(2.0, 1.0, 0.0),
                Point::new(1.0, 1.0, 0.0),
            ],
        );

        // Before: eight edges, nothing shared.
        let before = explore_unique(&model, &left, ShapeType::Edge)
            .unwrap()
            .len()
            + explore_unique(&model, &right, ShapeType::Edge)
                .unwrap()
                .len();
        assert_eq!(before, 8);

        let sewn = sew(&mut model, &[left.clone(), right.clone()], T).unwrap();
        assert_eq!(sewn.shells.len(), 1, "they touch, so they are one shell");
        assert_eq!(sewn.joined, 1, "one shared edge");
        assert_eq!(
            explore_unique(&model, &sewn.shells[0], ShapeType::Edge)
                .unwrap()
                .len(),
            7,
            "the shared edge is one edge now, not two"
        );
        // A sheet, so it still has a boundary: six free edges round the
        // outside, and the shared one is not among them.
        assert_eq!(sewn.free_edges.len(), 6);
        assert!(!is_shell_closed(&model, &sewn.shells[0]).unwrap());
        assert!(sewn.history.is_affected(&left));
    }

    /// A face presented reversed, its rings wound against its surface's
    /// normal, beside one presented as built: both face up, so the edge
    /// they share is walked once each way. Rebuilt onto the shared edge,
    /// the reversed face still walks it against its neighbour.
    #[test]
    fn a_reversed_face_rebuilt_onto_a_shared_edge_keeps_its_walk() {
        let at = |x: f64, y: f64| Point::new(x, y, 0.0);
        let mut model = Model::new();
        let left = loose_polygon(
            &mut model,
            [at(0.0, 0.0), at(1.0, 0.0), at(1.0, 1.0), at(0.0, 1.0)],
        );
        // Wound clockwise seen from above: its plane faces down, and the
        // face is presented the other way round.
        let right = loose_polygon(
            &mut model,
            [at(1.0, 0.0), at(1.0, 1.0), at(2.0, 1.0), at(2.0, 0.0)],
        )
        .reversed();
        let sewn = sew(&mut model, &[left, right], T).unwrap();
        assert_eq!(sewn.joined, 1, "one shared edge");
        let mut walks: FastMap<TShapeId, (usize, usize)> = FastMap::default();
        for face in ogeom_topo::explore(
            &model,
            &sewn.shells[0],
            ogeom_topo::Filter::OfType(ShapeType::Face),
        )
        .unwrap()
        {
            for edge in
                ogeom_topo::explore(&model, &face, ogeom_topo::Filter::OfType(ShapeType::Edge))
                    .unwrap()
            {
                let entry = walks.entry(edge.node()).or_default();
                if edge.orientation() == Orientation::Forward {
                    entry.0 += 1;
                } else {
                    entry.1 += 1;
                }
            }
        }
        let shared: Vec<_> = walks.values().filter(|(f, r)| f + r == 2).collect();
        assert_eq!(shared, [&(1, 1)], "the shared edge, walked once each way");
    }

    /// Twin edges whose ends are two vertices apart by more than either
    /// vertex's own tolerance, though within the edges': the right square's
    /// corner sits a hundredth below the left's, and its shared edge is loose
    /// enough to be the left's. Merged, the edges must end on one vertex, or
    /// the right square's bottom edge still ends at its own corner and its
    /// wire opens.
    #[test]
    fn twin_edges_join_the_vertices_they_end_on() {
        let mut model = Model::new();
        let left = loose_polygon(
            &mut model,
            [
                Point::new(0.0, 0.0, 0.0),
                Point::new(1.0, 0.0, 0.0),
                Point::new(1.0, 1.0, 0.0),
                Point::new(0.0, 1.0, 0.0),
            ],
        );
        let right = loose_polygon(
            &mut model,
            [
                Point::new(1.0, -0.01, 0.0),
                Point::new(2.0, 0.0, 0.0),
                Point::new(2.0, 1.0, 0.0),
                Point::new(1.0, 1.0, 0.0),
            ],
        );
        for edge in explore_unique(&model, &right, ShapeType::Edge).unwrap() {
            let (a, b) = crate::edge_vertices(&model, &edge).unwrap().unwrap();
            let (pa, pb) = (placed(&model, &a).unwrap(), placed(&model, &b).unwrap());
            if (pa.x - 1.0).abs() < 1e-9
                && (pb.x - 1.0).abs() < 1e-9
                && let Some(node) = model.node_mut(&edge)
                && let NodeData::Edge(data) = node.data_mut()
            {
                data.tolerance = data.tolerance.widen_to(0.012);
            }
        }
        let sewn = sew(&mut model, &[left, right], T).unwrap();
        assert_eq!(sewn.joined, 1, "the loose edge is the left square's");
        assert_eq!(sewn.shells.len(), 1);
        assert_eq!(
            explore_unique(&model, &sewn.shells[0], ShapeType::Vertex)
                .unwrap()
                .len(),
            6,
            "the two corners at the bottom of the shared edge are one"
        );
        assert_eq!(sewn.free_edges.len(), 6);
    }

    #[test]
    fn faces_that_do_not_meet_stay_in_separate_shells() {
        // Claiming one shell would claim a closure that is not there.
        let mut model = Model::new();
        let here = loose_polygon(
            &mut model,
            [
                Point::new(0.0, 0.0, 0.0),
                Point::new(1.0, 0.0, 0.0),
                Point::new(1.0, 1.0, 0.0),
                Point::new(0.0, 1.0, 0.0),
            ],
        );
        let far = loose_polygon(
            &mut model,
            [
                Point::new(50.0, 0.0, 0.0),
                Point::new(51.0, 0.0, 0.0),
                Point::new(51.0, 1.0, 0.0),
                Point::new(50.0, 1.0, 0.0),
            ],
        );
        let sewn = sew(&mut model, &[here, far], T).unwrap();
        assert_eq!(sewn.shells.len(), 2);
        assert_eq!(sewn.joined, 0);
        assert_eq!(sewn.free_edges.len(), 8);
    }

    #[test]
    fn a_boxs_faces_taken_apart_and_sewn_back_close_again() {
        // The end-to-end case. The faces already share edges here, so what is
        // under test is that sewing does not *break* a shell that was closed,
        // and that the mesh still agrees with the topology afterwards, which is
        // the check a re-built face is most likely to fail.
        let mut model = Model::new();
        let solid = make_box(&mut model, Frame::WORLD, (2.0, 3.0, 4.0), T)
            .unwrap()
            .shape;
        let faces = explore_unique(&model, &solid, ShapeType::Face).unwrap();

        let sewn = sew(&mut model, &faces, T).unwrap();
        assert_eq!(sewn.shells.len(), 1);
        assert!(sewn.free_edges.is_empty(), "a box has no free edges");
        assert!(is_shell_closed(&model, &sewn.shells[0]).unwrap());
        assert!(
            check_tessellation(&model, &sewn.shells[0], fine(), T)
                .unwrap()
                .is_valid()
        );
    }

    #[test]
    fn two_arcs_between_the_same_vertices_are_not_the_same_edge() {
        // The reason the fingerprint samples the middle. Both halves of a
        // circle agree at both ends; merging them would fuse the shape to
        // itself and the mistake would look like a successful sew.
        let mut model = Model::new();
        let circle = ogeom_math::Circle::new(Frame::WORLD, 1.0, T).unwrap();
        let upper = crate::make_edge(
            &mut model,
            ogeom_geom::CircleCurve::new(circle).into(),
            (0.0, std::f64::consts::PI),
            T,
        )
        .unwrap()
        .shape;
        let lower = crate::make_edge(
            &mut model,
            ogeom_geom::CircleCurve::new(circle).into(),
            (std::f64::consts::PI, std::f64::consts::TAU),
            T,
        )
        .unwrap()
        .shape;

        let a = fingerprint(&model, &upper, T).unwrap().unwrap();
        let b = fingerprint(&model, &lower, T).unwrap().unwrap();
        assert!(
            a.same_as(&b, T).unwrap().is_none(),
            "two different arcs were called the same edge"
        );
        assert!(a.same_as(&a, T).unwrap() == Some(false));
    }

    #[test]
    fn a_wide_vertex_at_one_end_does_not_join_edges_apart_at_the_other() {
        // Two sides of a sliver six microns long, a quarter of a micron
        // wide at its open end, meeting at a vertex widened to most of a
        // micron where a section was welded. The open end's vertices are
        // exact, so the sides are two edges and the sliver stays a face.
        let mut model = Model::new();
        let shared = Point::new(0.0, 0.0, 0.0);
        let side = |model: &mut Model, to: Point| {
            crate::make_edge(
                model,
                ogeom_geom::LineCurve::segment(shared, to, T)
                    .unwrap()
                    .into(),
                (0.0, to.distance(shared)),
                T,
            )
            .unwrap()
            .shape
        };
        let a = side(&mut model, Point::new(6e-3, 0.0, 0.0));
        let b = side(&mut model, Point::new(6e-3, 2.7e-4, 0.0));
        for edge in [&a, &b] {
            let start = model.children_of(edge).unwrap()[0].clone();
            model
                .widen(&start, ogeom_core::Tolerance::new(8.8e-4).unwrap())
                .unwrap();
        }
        let pa = fingerprint(&model, &a, T).unwrap().unwrap();
        let pb = fingerprint(&model, &b, T).unwrap().unwrap();
        assert!(pa.same_as(&pb, T).unwrap().is_none());
    }

    #[test]
    fn an_edge_found_the_other_way_round_is_reversed_rather_than_dropped() {
        let mut model = Model::new();
        let up = Point::new(0.0, 0.0, 1.0);
        let down = Point::new(0.0, 0.0, 0.0);
        let a = crate::make_edge(
            &mut model,
            ogeom_geom::LineCurve::segment(down, up, T).unwrap().into(),
            (0.0, 1.0),
            T,
        )
        .unwrap()
        .shape;
        let b = crate::make_edge(
            &mut model,
            ogeom_geom::LineCurve::segment(up, down, T).unwrap().into(),
            (0.0, 1.0),
            T,
        )
        .unwrap()
        .shape;

        let pa = fingerprint(&model, &a, T).unwrap().unwrap();
        let pb = fingerprint(&model, &b, T).unwrap().unwrap();
        assert_eq!(
            pa.same_as(&pb, T).unwrap(),
            Some(true),
            "the same edge, running the other way"
        );
    }

    #[test]
    fn flipped_merges_carry_their_pcurves_the_right_way_round() {
        // Six faces of a unit cube, each built loose with its own vertices
        // and pre-attached pcurves, wound counter-clockwise around the
        // outward normal as a shell is. Sewing merges all twelve edge pairs,
        // and every merge is *flipped*: the two faces walk their shared
        // edge opposite ways. A carried pcurve copied unchanged then makes
        // the losing face walk edges backwards in parameter space; with
        // several such edges in one ring the boundary zigzags, and faces
        // stop triangulating or triangulate degenerately. Two squares are
        // not enough to see it (a single backwards two-point edge self-heals
        // in ring assembly), which is why this test is a cube.
        //
        // The carry must reverse with the merge: consumers map 3D parameters
        // onto the pcurve range proportionally, so swapping the stored
        // range's ends reverses the traversal exactly.
        let mut model = Model::new();
        let c = Point::new;
        let faces = [
            [c(0., 0., 0.), c(0., 1., 0.), c(1., 1., 0.), c(1., 0., 0.)],
            [c(0., 0., 1.), c(1., 0., 1.), c(1., 1., 1.), c(0., 1., 1.)],
            [c(0., 0., 0.), c(1., 0., 0.), c(1., 0., 1.), c(0., 0., 1.)],
            [c(0., 1., 0.), c(0., 1., 1.), c(1., 1., 1.), c(1., 1., 0.)],
            [c(0., 0., 0.), c(0., 0., 1.), c(0., 1., 1.), c(0., 1., 0.)],
            [c(1., 0., 0.), c(1., 1., 0.), c(1., 1., 1.), c(1., 0., 1.)],
        ];
        let built: Vec<Shape> = faces
            .iter()
            .map(|f| loose_polygon(&mut model, *f))
            .collect();
        let sewn = sew(&mut model, &built, T).unwrap();
        assert_eq!(sewn.joined, 12, "every edge pair merged");
        assert!(sewn.free_edges.is_empty());
        for face in ogeom_topo::explore(
            &model,
            &sewn.shells[0],
            ogeom_topo::Filter::OfType(ShapeType::Face),
        )
        .unwrap()
        {
            let mesh = ogeom_mesh::triangulate(&model, &face, fine(), T).unwrap();
            assert_eq!(
                mesh.triangles.len(),
                2,
                "a unit square triangulates into two triangles, whichever twin \
                 survived and whichever way it runs"
            );
        }
    }

    /// One loose edge among tight ones: the tight edges' twin search stays
    /// local, and every pair within its wider width is still a candidate.
    #[test]
    fn one_loose_edge_does_not_widen_every_search() {
        let mut model = Model::new();
        let mut catalogue = Vec::new();
        for k in 0..200 {
            let x = f64::from(k);
            let wire = make_polygon(
                &mut model,
                &[Point::new(x, 0.0, 0.0), Point::new(x + 0.5, 0.0, 0.0)],
                false,
                T,
            )
            .unwrap()
            .shape;
            let edge = model.children_of(&wire).unwrap()[0].clone();
            let print = fingerprint(&model, &edge, T).unwrap().unwrap();
            catalogue.push((edge.node(), print));
        }
        let loose = 150;
        catalogue[loose].1.width = 20.0;
        let bins = StartBins::new(&catalogue, vec![0; catalogue.len()], T);
        assert!(bins.twin_candidates(&catalogue, 0).len() <= 3);
        // Edge 140 starts 10 from the loose edge, within its width.
        assert!(bins.twin_candidates(&catalogue, 140).contains(&loose));
        let from_loose = bins.twin_candidates(&catalogue, loose);
        assert!((151..=170).all(|j| from_loose.contains(&j)));
    }

    #[test]
    fn sewing_nothing_and_sewing_the_wrong_kind_are_refused() {
        let mut model = Model::new();
        assert!(sew(&mut model, &[], T).is_err());
        let vertex = model.add_point(Point::ORIGIN);
        assert!(sew(&mut model, &[vertex], T).is_err());
    }

    /// An edge from `(0, 0, 0)` to `(1, 0, 0)` at uniform pace, and its twin
    /// on an open quadratic, `x = s²`, used over `[0, 1 − 10⁻⁶]`, whose
    /// pcurve on the plane `z = 0` is `(s², 0)`: the twin's pcurve
    /// carried to the edge's pace is `(t, 0)`, and the edge's end, whose
    /// foot lies past the twin's stretch on a curve that does not close,
    /// is held at the stretch's end, not a domain's length back at its
    /// start.
    #[test]
    fn a_pcurve_carried_from_an_open_twin_keeps_its_far_end() {
        use ogeom_geom::{BSpline2d, BSplineCurve, Curve2d as _};
        use ogeom_math::{KnotVector, Point2};
        let mut model = Model::new();
        let line = BSplineCurve::new(
            KnotVector::clamped_uniform(1, 2).unwrap(),
            vec![Point::ORIGIN, Point::new(1.0, 0.0, 0.0)],
            T,
        )
        .unwrap();
        let kept = crate::make_edge(&mut model, line.into(), (0.0, 1.0), T)
            .unwrap()
            .shape;
        let square = BSplineCurve::new(
            KnotVector::clamped_uniform(2, 3).unwrap(),
            vec![Point::ORIGIN, Point::ORIGIN, Point::new(1.0, 0.0, 0.0)],
            T,
        )
        .unwrap();
        let short = 1.0 - 1e-6;
        let dropped = crate::make_edge(&mut model, square.into(), (0.0, short), T)
            .unwrap()
            .shape;
        let frame = Frame::new(
            Point::ORIGIN,
            ogeom_math::Direction::Z,
            ogeom_math::Direction::X,
            T,
        )
        .unwrap();
        let surface = model
            .geometry_mut()
            .add_surface(PlaneSurface::new(Plane::new(frame)).into());
        let trace = BSpline2d::new(
            KnotVector::clamped_uniform(2, 3).unwrap(),
            vec![
                Point2::new(0.0, 0.0),
                Point2::new(0.0, 0.0),
                Point2::new(1.0, 0.0),
            ],
            T,
        )
        .unwrap();
        let curve = model.geometry_mut().add_pcurve(trace.into());
        let carried = [EdgeRepr::PCurve {
            curve,
            surface,
            location: Location::identity(),
            range: (0.0, short),
        }];
        let paced = repaced_carry(
            &mut model,
            &dropped,
            &kept,
            false,
            &carried,
            T.confusion(),
            T,
        )
        .unwrap()
        .unwrap()
        .0;
        let [EdgeRepr::PCurve { curve, range, .. }] = paced.as_slice() else {
            panic!("{paced:?}");
        };
        assert_eq!(*range, (0.0, 1.0));
        let pcurve = model.geometry().pcurve(*curve).unwrap();
        // The twin's stretch stops `1 − short²` short of the edge's end.
        let gap = 1.0 - short * short;
        for k in 0..=64 {
            let t = f64::from(k) / 64.0;
            let uv = pcurve.point_at(t, T).unwrap();
            assert!(
                uv.distance(Point2::new(t, 0.0)) <= gap + T.confusion(),
                "at {t}: {uv:?}"
            );
        }
    }

    /// Two strips side by side on the plane `z = 0`: `[0, L] × [−1, 0]`, its
    /// edges straight, and `[0, L] × [0, 1]`, whose bottom edge is `bottom`
    /// (its curve and range) drawn by `trace` over `[0, 1]` in the plane's
    /// own coordinates, the world's `x` and `y`. The first strip's edge
    /// along `y = 0`, catalogued first, is the one kept. Returns the strips
    /// and the second's surface.
    fn strips_meeting_on(
        model: &mut Model,
        length: f64,
        bottom: (ogeom_geom::Curve, (f64, f64)),
        trace: ogeom_geom::PlanarCurve,
    ) -> ([Shape; 2], ogeom_topo::SurfaceId) {
        use ogeom_geom::{Line2d, LineCurve};
        use ogeom_math::Point2;
        let at = |x: f64, y: f64| Point::new(x, y, 0.0);
        let below = loose_polygon(
            model,
            [
                at(0.0, -1.0),
                at(length, -1.0),
                at(length, 0.0),
                at(0.0, 0.0),
            ],
        );
        let surface = model
            .geometry_mut()
            .add_surface(PlaneSurface::new(Plane::new(Frame::WORLD)).into());
        let corners = [at(0.0, 0.0), at(length, 0.0), at(length, 1.0), at(0.0, 1.0)];
        let vertices: Vec<Shape> = corners
            .iter()
            .map(|p| crate::make_vertex(model, *p).shape)
            .collect();
        let mut edges = vec![
            crate::make_edge_between(model, bottom.0, bottom.1, &vertices[0], &vertices[1], T)
                .unwrap()
                .shape,
        ];
        crate::attach_pcurve(
            model,
            &edges[0],
            trace,
            surface,
            Location::identity(),
            (0.0, 1.0),
        )
        .unwrap();
        for k in 1..4 {
            let (a, b) = (corners[k], corners[(k + 1) % 4]);
            let edge = crate::make_edge_between(
                model,
                LineCurve::segment(a, b, T).unwrap().into(),
                (0.0, a.distance(b)),
                &vertices[k],
                &vertices[(k + 1) % 4],
                T,
            )
            .unwrap()
            .shape;
            crate::attach_pcurve(
                model,
                &edge,
                Line2d::segment(Point2::new(a.x, a.y), Point2::new(b.x, b.y), T)
                    .unwrap()
                    .into(),
                surface,
                Location::identity(),
                (0.0, a.distance(b)),
            )
            .unwrap();
            edges.push(edge);
        }
        let wire = crate::make_wire(model, &edges, T).unwrap().shape;
        let above = crate::make_face_on(model, surface, std::slice::from_ref(&wire), T)
            .unwrap()
            .shape;
        ([below, above], surface)
    }

    /// The edge from `(0, 0, 0)` to `(L, 0, 0)` paced as `x = L s²`.
    fn squared_pace(length: f64) -> (ogeom_geom::Curve, (f64, f64)) {
        use ogeom_geom::BSplineCurve;
        use ogeom_math::KnotVector;
        let curve = BSplineCurve::new(
            KnotVector::clamped_uniform(2, 3).unwrap(),
            vec![Point::ORIGIN, Point::ORIGIN, Point::new(length, 0.0, 0.0)],
            T,
        )
        .unwrap();
        (curve.into(), (0.0, 1.0))
    }

    /// The trace `(L s², 0)` drawn as a polyline through 65 of its points
    /// over `[0, 1 − 10⁻³]`, then run back to `(0, 0)` over the last
    /// thousandth: everywhere on the edge's line, but at `s = 1` at its
    /// start, as a pcurve read at a foot carried a domain back from an open
    /// curve's end lands.
    fn traced_back_to_its_start(length: f64) -> ogeom_geom::PlanarCurve {
        use ogeom_geom::BSpline2d;
        use ogeom_math::{KnotVector, Point2};
        const N: u32 = 64;
        let reach = 1.0 - 1e-3;
        let mut knots = vec![0.0, 0.0];
        let mut control = Vec::new();
        for i in 0..=N {
            let s = f64::from(i) / f64::from(N);
            if i > 0 {
                knots.push(s * reach);
            }
            control.push(Point2::new(length * s * s, 0.0));
        }
        knots.extend([1.0, 1.0]);
        control.push(Point2::new(0.0, 0.0));
        BSpline2d::new(KnotVector::new(knots, 1).unwrap(), control, T)
            .unwrap()
            .into()
    }

    /// The widest the edge's pcurve on `surface`, lifted, stands off its
    /// curve at the same fraction of the way along, over 4096 samples.
    fn matched_miss(model: &Model, edge: &Shape, surface: ogeom_topo::SurfaceId) -> f64 {
        use ogeom_geom::{Curve2d as _, Surface as _};
        let data = model.node(edge).unwrap().data().as_edge().unwrap();
        let Some(EdgeRepr::Curve3d { curve, range, .. }) = data.curve3d() else {
            panic!("no curve");
        };
        let curve = model.geometry().curve(*curve).unwrap();
        let Some(EdgeRepr::PCurve {
            curve: pc,
            range: prange,
            ..
        }) = data.pcurve_for(surface, &Location::identity())
        else {
            panic!("no pcurve on the surface");
        };
        let pcurve = model.geometry().pcurve(*pc).unwrap();
        let chart = model.geometry().surface(surface).unwrap();
        let mut widest = 0.0_f64;
        for k in 0..=4096 {
            let f = f64::from(k) / 4096.0;
            let uv = pcurve
                .point_at(prange.0 + (prange.1 - prange.0) * f, T)
                .unwrap();
            let lifted = chart.point_at(uv.x, uv.y, T).unwrap();
            let on = curve
                .point_at(range.0 + (range.1 - range.0) * f, T)
                .unwrap();
            widest = widest.max(lifted.distance(on));
        }
        widest
    }

    /// The edge both strips share, after sewing.
    fn shared_edge(model: &Model, sewn: &Sewn) -> Shape {
        let mut uses: FastMap<TShapeId, (usize, Shape)> = FastMap::default();
        for shell in &sewn.shells {
            for face in explore_unique(model, shell, ShapeType::Face).unwrap() {
                for edge in explore_unique(model, &face, ShapeType::Edge).unwrap() {
                    uses.entry(edge.node()).or_insert((0, edge.clone())).0 += 1;
                }
            }
        }
        let shared: Vec<Shape> = uses
            .into_values()
            .filter(|(n, _)| *n == 2)
            .map(|(_, e)| e)
            .collect();
        let [edge] = shared.as_slice() else {
            panic!("{} shared edges", shared.len());
        };
        edge.clone()
    }

    /// A twin paced `x = 2 s²` whose pcurve lies on the shared line but at
    /// its end is back at its start: carried to the kept edge's pace it
    /// misses the kept edge's end by its whole length, 2, past the trim
    /// cap of a millimetre at unit scale, though every lifted point stands
    /// on the line. The two are not one edge, and the strips stay apart.
    #[test]
    fn a_twin_whose_carried_pcurve_ends_at_its_start_is_kept_apart() {
        let mut model = Model::new();
        let length = 2.0;
        let (strips, _) = strips_meeting_on(
            &mut model,
            length,
            squared_pace(length),
            traced_back_to_its_start(length),
        );
        let sewn = sew(&mut model, &strips, T).unwrap();
        assert_eq!(sewn.joined, 0);
        assert_eq!(sewn.shells.len(), 2);
    }

    /// The same twin half a unit long, within the cap: sewn, and the kept
    /// edge states how far the carried pcurve misses it, at least half a
    /// unit at its end, measured densely.
    #[test]
    fn a_twin_whose_carried_pcurve_ends_at_its_start_states_its_miss() {
        let mut model = Model::new();
        let length = 0.5;
        let (strips, surface) = strips_meeting_on(
            &mut model,
            length,
            squared_pace(length),
            traced_back_to_its_start(length),
        );
        let sewn = sew(&mut model, &strips, T).unwrap();
        assert_eq!(sewn.joined, 1);
        let edge = shared_edge(&model, &sewn);
        let stated = model
            .node(&edge)
            .unwrap()
            .data()
            .as_edge()
            .unwrap()
            .tolerance
            .get();
        let miss = matched_miss(&model, &edge, surface);
        assert!(miss >= length, "{miss}");
        assert!(stated >= miss, "states {stated} against a miss of {miss}");
    }

    /// The twin paced `x = 2 s²` with its own pcurve `(2 s², 0)`: carried
    /// to the kept edge's pace, by length along it, it is `(t, 0)`, and the
    /// kept edge states the tolerance its strip's edges held before sewing.
    #[test]
    fn a_twin_carried_at_its_own_pace_keeps_the_kept_edge_s_tolerance() {
        use ogeom_geom::BSpline2d;
        use ogeom_math::{KnotVector, Point2};
        let mut model = Model::new();
        let length = 2.0;
        let trace = BSpline2d::new(
            KnotVector::clamped_uniform(2, 3).unwrap(),
            vec![
                Point2::new(0.0, 0.0),
                Point2::new(0.0, 0.0),
                Point2::new(length, 0.0),
            ],
            T,
        )
        .unwrap();
        let (strips, surface) =
            strips_meeting_on(&mut model, length, squared_pace(length), trace.into());
        let before: Vec<f64> = explore_unique(&model, &strips[0], ShapeType::Edge)
            .unwrap()
            .iter()
            .map(|e| {
                model
                    .node(e)
                    .unwrap()
                    .data()
                    .as_edge()
                    .unwrap()
                    .tolerance
                    .get()
            })
            .collect();
        let sewn = sew(&mut model, &strips, T).unwrap();
        assert_eq!(sewn.joined, 1);
        let edge = shared_edge(&model, &sewn);
        let stated = model
            .node(&edge)
            .unwrap()
            .data()
            .as_edge()
            .unwrap()
            .tolerance
            .get();
        assert!(
            before.iter().all(|b| *b == stated),
            "{before:?} against {stated}"
        );
        assert!(matched_miss(&model, &edge, surface) <= T.confusion());
    }

    /// A twin on the kept edge's own line and pace, its pcurve rising to a
    /// hundredth off the line over a tenth of the width between two of the
    /// 33 points a uniform sampling reads, and nowhere near the middle of
    /// that span: carried as it is, the kept edge states the rise.
    #[test]
    fn a_rise_in_a_carried_pcurve_between_samples_is_stated() {
        use ogeom_geom::{BSpline2d, LineCurve};
        use ogeom_math::{KnotVector, Point2};
        let mut model = Model::new();
        let length = 1.0;
        let (rise, step) = (1e-2, 1.0 / 32.0);
        let (from, top, to) = (10.2 * step, 10.25 * step, 10.3 * step);
        let trace = BSpline2d::new(
            KnotVector::new(vec![0.0, 0.0, from, top, to, 1.0, 1.0], 1).unwrap(),
            vec![
                Point2::new(0.0, 0.0),
                Point2::new(from * length, 0.0),
                Point2::new(top * length, rise),
                Point2::new(to * length, 0.0),
                Point2::new(length, 0.0),
            ],
            T,
        )
        .unwrap();
        let line = LineCurve::segment(Point::ORIGIN, Point::new(length, 0.0, 0.0), T).unwrap();
        let (strips, _) = strips_meeting_on(
            &mut model,
            length,
            (line.into(), (0.0, length)),
            trace.into(),
        );
        let sewn = sew(&mut model, &strips, T).unwrap();
        assert_eq!(sewn.joined, 1);
        let edge = shared_edge(&model, &sewn);
        let stated = model
            .node(&edge)
            .unwrap()
            .data()
            .as_edge()
            .unwrap()
            .tolerance
            .get();
        assert!(stated >= rise, "states {stated} against a rise of {rise}");
        assert!(
            stated <= rise * (1.0 + 1e-3),
            "states {stated} against a rise of {rise}"
        );
    }

    #[test]
    fn sewing_does_not_move_anything() {
        // A repair that closes gaps by moving geometry has to decide which of
        // two positions is right, and would invalidate every tolerance nearby.
        // This decides that two edges *are* one edge and leaves the points
        // where they were.
        let mut model = Model::new();
        let solid = make_box(&mut model, Frame::WORLD, (1.0, 1.0, 1.0), T)
            .unwrap()
            .shape;
        let faces = explore_unique(&model, &solid, ShapeType::Face).unwrap();
        let before: Vec<Point> = explore_unique(&model, &solid, ShapeType::Vertex)
            .unwrap()
            .iter()
            .map(|v| placed(&model, v).unwrap())
            .collect();

        let sewn = sew(&mut model, &faces, T).unwrap();
        let after: Vec<Point> = explore_unique(&model, &sewn.shells[0], ShapeType::Vertex)
            .unwrap()
            .iter()
            .map(|v| placed(&model, v).unwrap())
            .collect();
        assert_eq!(before.len(), after.len());
        for p in &after {
            assert!(
                before.iter().any(|q| q.is_equal(*p, T)),
                "a vertex moved: {p:?}"
            );
        }
        let _ = Vector::ZERO;
    }

    /// A circle of radius 0.03 a million from the origin, turned off every
    /// axis, or the same circle at the origin.
    fn rim(far: bool) -> (ogeom_math::Frame, ogeom_geom::Curve) {
        let frame = if far {
            Frame::new(
                Point::new(1e6, 2e5, -1e6),
                ogeom_math::Direction::new(Vector::new(1.0, 2.0, 3.0), T).unwrap(),
                ogeom_math::Direction::new(Vector::new(2.0, -1.0, 0.0), T).unwrap(),
                T,
            )
            .unwrap()
        } else {
            Frame::WORLD
        };
        let circle = ogeom_math::Circle::new(frame, 0.03, T).unwrap();
        (frame, ogeom_geom::CircleCurve::new(circle).into())
    }

    /// [`carried_gap`] of the whole rim against a carried curve giving its
    /// point at each angle, with the number of points it read; `None` for
    /// the gap once more than `cap` are read.
    fn rim_gap(
        far: bool,
        reach: f64,
        cap: usize,
        carried: impl Fn(&ogeom_math::Frame, &ogeom_geom::Curve, f64) -> Point,
    ) -> (Option<f64>, usize) {
        let (frame, curve) = rim(far);
        let range = (0.0, core::f64::consts::TAU);
        let read = core::cell::Cell::new(0_usize);
        let lifted = |f: f64| -> OgeomResult<Option<Point>> {
            read.set(read.get() + 1);
            if read.get() > cap {
                ogeom_bail!(NotDone, "more than {cap} points read");
            }
            Ok(Some(carried(&frame, &curve, range.1 * f)))
        };
        let gap = carried_gap(&curve, range, &lifted, &[], range.1, reach, T).ok();
        (gap, read.get())
    }

    /// A curve standing 0.02 above the rim along its axis, two stated
    /// tolerances off, its pace lagging the rim's by up to one and a half
    /// radians and turning back where the lag grows fastest: every point
    /// of it stands 0.02 from the rim, while the point at the same angle
    /// stands up to nearly twice that off. The gap is bounded at 0.02 in a
    /// few times as many points as the samples it starts from, at the
    /// origin and a million from it.
    #[test]
    fn a_carried_curve_lagging_the_rim_s_pace_is_measured_to_its_nearest_point() {
        for far in [false, true] {
            for amp in [1.2, 1.3, 1.5] {
                let (gap, read) = rim_gap(far, 1e-2, 256, |frame, curve, t| {
                    curve.point_at(t - amp * t.sin(), T).unwrap() + frame.z().vector() * 0.02
                });
                assert!(read <= 256, "far {far}, amp {amp}: {read} points read");
                assert!(
                    gap.is_some_and(|gap| (gap - 0.02).abs() <= T.confusion()),
                    "far {far}, amp {amp}: {gap:?}"
                );
            }
        }
    }

    /// A circle standing out from the rim in its plane by the stated
    /// tolerance, or by the rounding of a point a million from the origin
    /// either side of it, and running ahead of the rim's pace: the point
    /// at the same angle stands off by the lead across the tolerance, the
    /// nearest point within it, and the two lengths are equal to within
    /// rounding all round. The gap is bounded at the stand-off in about as
    /// many points as an offset turning with the rim needs to settle at all,
    /// a couple of thousand.
    #[test]
    fn a_carried_curve_at_the_stated_tolerance_running_ahead_is_measured_in_few_points() {
        let reach = 1e-2;
        for lead in [2.2e-7, 1e-6, 1e-5] {
            for d in [reach - 5e-9, reach, reach + 5e-9] {
                let (gap, read) = rim_gap(true, reach, 2_300, |frame, curve, t| {
                    let p = curve.point_at(t + lead / 0.03, T).unwrap();
                    p + (p - frame.origin()) * (d / 0.03)
                });
                assert!(
                    read <= 2_300,
                    "lead {lead:e}, stand-off {d}: {read} points read"
                );
                assert!(
                    gap.is_some_and(|gap| (gap - d).abs() <= T.confusion()),
                    "lead {lead:e}, stand-off {d}: {gap:?}"
                );
            }
        }
    }

    /// A bound on a gap that never settles, a wave far finer than the
    /// parameter's resolution, stops at the span after its watch is
    /// cancelled: the gap refuses any sample read later.
    #[test]
    fn a_cancelled_watch_stops_the_bound_between_samples() {
        let watch = ogeom_core::progress::Watch::new();
        let stop = watch.canceller();
        let read = core::cell::Cell::new(0_usize);
        let gap = |f: f64| -> OgeomResult<Option<Vector>> {
            read.set(read.get() + 1);
            if read.get() == 100 {
                stop.cancel();
            }
            if read.get() > 101 {
                ogeom_bail!(NotDone, "read past the cancel");
            }
            Ok(Some(Vector::new((f * 1e12).sin(), 0.0, 0.0)))
        };
        let out = ogeom_core::progress::watched(&watch, || {
            crate::pcurve_gap::widest_refined(&gap, &[], 0.0, 1e-7, 1e-15)
        });
        assert!(
            matches!(out, Err(ogeom_core::OgeomError::Cancelled)),
            "{out:?}"
        );
        assert!(read.get() <= 101, "{} samples read", read.get());
    }

    /// A strip of the plane between `x = 0` and `x = length`, on the side
    /// `side` of the curve `bottom`, which runs from the origin to
    /// `(length, 0, 0)` over `[0, 1]`; `trace` is its pcurve on the strip's
    /// plane, whose frame faces `z` or `-z` so that the strip faces out
    /// the same way on either side.
    fn strip_beside(
        model: &mut Model,
        length: f64,
        side: f64,
        bottom: ogeom_geom::Curve,
        trace: ogeom_geom::PlanarCurve,
    ) -> Shape {
        use ogeom_geom::{Line2d, LineCurve};
        let z = if side > 0.0 {
            ogeom_math::Direction::Z
        } else {
            -ogeom_math::Direction::Z
        };
        let frame = Frame::new(Point::ORIGIN, z, ogeom_math::Direction::X, T).unwrap();
        let surface = model
            .geometry_mut()
            .add_surface(PlaneSurface::new(Plane::new(frame)).into());
        let at = |x: f64, y: f64| Point::new(x, y, 0.0);
        let corners = [
            at(0.0, 0.0),
            at(length, 0.0),
            at(length, side),
            at(0.0, side),
        ];
        let uv = |p: Point| ogeom_math::Point2::new(p.x, side * p.y);
        let vertices: Vec<Shape> = corners
            .iter()
            .map(|p| crate::make_vertex(model, *p).shape)
            .collect();
        let first =
            crate::make_edge_between(model, bottom, (0.0, 1.0), &vertices[0], &vertices[1], T)
                .unwrap()
                .shape;
        crate::attach_pcurve(
            model,
            &first,
            trace,
            surface,
            Location::identity(),
            (0.0, 1.0),
        )
        .unwrap();
        let mut edges = vec![first];
        for k in 1..4 {
            let (a, b) = (corners[k], corners[(k + 1) % 4]);
            let edge = crate::make_edge_between(
                model,
                LineCurve::segment(a, b, T).unwrap().into(),
                (0.0, a.distance(b)),
                &vertices[k],
                &vertices[(k + 1) % 4],
                T,
            )
            .unwrap()
            .shape;
            crate::attach_pcurve(
                model,
                &edge,
                Line2d::segment(uv(a), uv(b), T).unwrap().into(),
                surface,
                Location::identity(),
                (0.0, a.distance(b)),
            )
            .unwrap();
            edges.push(edge);
        }
        let wire = make_wire(model, &edges, T).unwrap().shape;
        crate::make_face_on(model, surface, std::slice::from_ref(&wire), T)
            .unwrap()
            .shape
    }

    /// Two strips of the plane either side of a wave, a cubic B-spline
    /// through `poles` poles on `y = 0.3 sin(6 pi x / 10)` for `x` from 0 to
    /// 10, each with its own copy of it on the same knots. The second copy
    /// stands off by `0.6e-7 sin(pi f spans)` (within the edges' stated
    /// 1e-7) plus `bumps` bumps rising to `high`, each over `share` of
    /// its length: one from `f = 0.4`, more evenly spaced. Sewn within 1e-5, the strips join along the
    /// wave, and the kept edge states at least the widest the copies part.
    /// Nearest points are searched only about the bumps, and no further
    /// where a bump's flank adds nothing to the widest found: each wave
    /// keeps to its own count, where searching all along the wave takes
    /// over 2,000 on the finest.
    #[test]
    fn a_wave_two_copies_part_past_the_tolerance_over_bumps_is_searched_about_the_bumps() {
        use ogeom_geom::{BSpline2d, BSplineCurve};
        use ogeom_math::{KnotVector, Point2};
        let length = 10.0;
        for (poles, bumps, high, share, most) in [
            (50_u32, 1_u32, 2e-7, 0.05, 120),
            (200, 1, 2e-7, 0.01, 120),
            (1000, 1, 2e-7, 0.01, 120),
            (1000, 1, 2e-7, 0.05, 160),
            (1000, 20, 1.05e-7, 0.01, 130),
            (1000, 50, 1.2e-7, 0.005, 510),
            (1000, 100, 1.05e-7, 0.004, 510),
        ] {
            let wave = format!("{poles} poles, {bumps} bump(s) of {high:e} over {share}");
            let spans = f64::from(poles - 3);
            let knots = KnotVector::clamped_uniform(3, usize::try_from(poles).unwrap()).unwrap();
            let xs: Vec<f64> = (0..poles)
                .map(|i| length * f64::from(i) / f64::from(poles - 1))
                .collect();
            let off = |x: f64| {
                let f = x / length;
                // How far `f` lies from the middle of the bump nearest it.
                let from = if bumps == 1 {
                    (f - 0.40 - share / 2.0).abs()
                } else {
                    let n = f64::from(bumps);
                    ((f * n).fract() - 0.5).abs() / n
                };
                let bump = if from <= share / 2.0 {
                    high * (core::f64::consts::PI * from / share).cos()
                } else {
                    0.0
                };
                0.6e-7 * (core::f64::consts::PI * f * spans).sin() + bump
            };
            let mut model = Model::new();
            let mut faces = Vec::new();
            let mut copies = Vec::new();
            for (side, with) in [(-1.0, 0.0), (1.0, 1.0)] {
                let mut ys: Vec<f64> = xs
                    .iter()
                    .map(|&x| {
                        0.3 * (core::f64::consts::TAU * 3.0 * x / length).sin() + with * off(x)
                    })
                    .collect();
                ys[0] = 0.0;
                *ys.last_mut().unwrap() = 0.0;
                let curve = BSplineCurve::new(
                    knots.clone(),
                    xs.iter()
                        .zip(&ys)
                        .map(|(&x, &y)| Point::new(x, y, 0.0))
                        .collect(),
                    T,
                )
                .unwrap();
                let trace = BSpline2d::new(
                    knots.clone(),
                    xs.iter()
                        .zip(&ys)
                        .map(|(&x, &y)| Point2::new(x, side * y))
                        .collect(),
                    T,
                )
                .unwrap();
                let curve: ogeom_geom::Curve = curve.into();
                copies.push(curve.clone());
                faces.push(strip_beside(&mut model, length, side, curve, trace.into()));
            }
            let parted = (0..=4096)
                .map(|k| {
                    let p = copies[1].point_at(f64::from(k) / 4096.0, T).unwrap();
                    crate::pcurve_gap::nearest_on_stretch(&copies[0], (0.0, 1.0), p, T).unwrap()
                })
                .fold(0.0_f64, f64::max);
            crate::pcurve_gap::SEARCHES.with(|n| n.set(0));
            let sewn = sew_within(&mut model, &faces, 1e-5, T).unwrap();
            let searched = crate::pcurve_gap::SEARCHES.with(core::cell::Cell::get);
            assert_eq!(sewn.joined, 1, "{wave}");
            let edge = shared_edge(&model, &sewn);
            let stated = model
                .node(&edge)
                .unwrap()
                .data()
                .as_edge()
                .unwrap()
                .tolerance
                .get();
            assert!(
                stated >= parted,
                "{wave}: states {stated:e}, parted {parted:e}"
            );
            assert!(searched <= most, "{wave}: {searched} searches");
        }
    }
}
