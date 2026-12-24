//! Seams and poles for periodic faces that arrive without them.
//!
//! A STEP face on a cylinder may be a band between two rings that each go
//! round once, with no seam edge: one ring a whole circle, the other a
//! notched run of arcs and rulings. A face on a sphere may be a cap bounded
//! by one circle, an octant whose two meridians meet at the pole with no
//! edge along the pole's row, or a hemisphere bounded by one great circle
//! through both poles. Each is a valid solid's boundary and meshes, but in
//! the surface's chart the boundary does not close (or, for the great
//! circle, has no exact image), and anything that works in the chart (a
//! boolean's arrangement) cannot use it.
//!
//! The band gets a seam at a column where each ring passes once: a vertex
//! of the notched ring, with the whole circle re-anchored there when it has
//! no vertex of its own on that column. The cap gets a pole vertex, a
//! degenerate pole edge and a seam down to it. The octant gets a degenerate
//! edge along the pole's row between the two meridians. The great circle
//! is split at the poles into half meridians, each a straight line in the
//! chart, with a degenerate edge along the pole's row between them.

use ogeom_core::FastMap;

use ogeom_algo::{
    Built, History, is_shell_closed, make_band_of_rings, make_edge_between, make_face_on,
    make_shell, make_solid, make_vertex, make_wire,
};
use ogeom_core::{OgeomResult, Tolerances, ogeom_bail};
use ogeom_geom::{Curve, Curve2d as _, Curve3d as _, Surface as _, SurfaceGeometry};
use ogeom_math::{Axis2, Direction2, Point, Point2, Vector2};
use ogeom_topo::{
    EdgeData, EdgeRepr, Filter, Location, Model, NodeData, Shape, ShapeType, TShapeId, explore,
    explore_unique,
};

use crate::reanchor::{attach_face_pcurves, circle_parameter};

struct Rim {
    edges: Vec<Shape>,
    /// Where each edge's curve starts, which fixes its column, and the
    /// column's angle about the carrier's axis.
    points: Vec<Point>,
    columns: Vec<f64>,
    /// The carrier's radius on the rim's row.
    radius: f64,
    /// The radius of the rim's own circle, the last edge's.
    circle_radius: f64,
    row: f64,
    forward: bool,
}

/// The angle about the carrier's axis of each point.
fn columns_of(surface: &SurfaceGeometry, points: &[Point]) -> OgeomResult<Vec<f64>> {
    let frame = rim_frame(surface)?;
    Ok(points
        .iter()
        .map(|p| {
            let p = frame.to_local(*p);
            p.y.atan2(p.x)
        })
        .collect())
}

// Classify both wires before checking either against the wall. An open
// arc or an independently placed trim need not lie on a local parallel.
fn rim_edges(
    model: &Model,
    surface: &SurfaceGeometry,
    wire: &Shape,
    tol: Tolerances,
) -> OgeomResult<Option<Vec<Shape>>> {
    if !wire.location().is_identity() {
        return Ok(None);
    }
    let edges = model.ordered_children_of(wire)?;
    let Some(last) = edges.last() else {
        return Ok(None);
    };
    let Some((_, mut at)) = ogeom_algo::edge_vertices(model, last)? else {
        return Ok(None);
    };
    for edge in &edges {
        let Some(data) = model.node(edge).and_then(|n| n.data().as_edge()) else {
            ogeom_bail!(Dangling, "missing seam: rim is not an edge");
        };
        let Some(EdgeRepr::Curve3d { location, .. }) = data.curve3d() else {
            return Ok(None);
        };
        let Some((a, b)) = ogeom_algo::edge_vertices(model, edge)? else {
            return Ok(None);
        };
        if data.degenerate
            || !edge.location().is_identity()
            || !location.is_identity()
            || !a.location().is_identity()
            || !b.location().is_identity()
            || !at.is_same(&a)
            || !ogeom_algo::rings_are_parallels(model, surface, &[edge], tol)?
        {
            return Ok(None);
        }
        at = b;
    }
    Ok(Some(edges))
}

fn rim_frame(surface: &SurfaceGeometry) -> OgeomResult<ogeom_math::Frame> {
    match surface {
        SurfaceGeometry::Cylinder(s) => Ok(s.cylinder().frame()),
        SurfaceGeometry::Cone(s) => Ok(s.cone().frame()),
        _ => ogeom_bail!(Construction, "missing seam: not a cylinder or cone"),
    }
}

/// The circle's axis alone does not put it on the wall. Bound the departure
/// of the entire arc by the offset of its centre, the radius error and the
/// chord swept by tilting its plane onto the parallel's.
fn circular_rim(
    model: &Model,
    surface: &SurfaceGeometry,
    edges: Vec<Shape>,
    tol: Tolerances,
) -> OgeomResult<Rim> {
    use core::f64::consts::TAU;
    use ogeom_topo::Orientation;

    let frame = rim_frame(surface)?;
    let axis = frame.x().vector().cross(frame.y().vector());
    let mut points = Vec::with_capacity(edges.len());
    let mut turn: f64 = 0.0;
    let mut row = None;
    let mut radius = 0.0;
    let mut circle_radius = 0.0;
    for edge in &edges {
        let Some(data) = model.node(edge).and_then(|n| n.data().as_edge()) else {
            ogeom_bail!(Dangling, "missing seam: rim is not an edge");
        };
        let Some(EdgeRepr::Curve3d { curve, range, .. }) = data.curve3d() else {
            ogeom_bail!(Construction, "missing seam: rim has no space curve");
        };
        let Some(Curve::Circle(c)) = model.geometry().curve(*curve) else {
            ogeom_bail!(Construction, "missing seam: rim is not circular");
        };
        let Some((a, b)) = ogeom_algo::edge_vertices(model, edge)? else {
            ogeom_bail!(Construction, "missing seam: rim has no vertex");
        };
        if range.1 <= range.0 {
            ogeom_bail!(Construction, "missing seam: empty circular arc");
        }
        let reversed = edge.orientation() == Orientation::Reversed;
        let (from, to) = if reversed { (range.1, range.0) } else { *range };
        let vertex = |v: &Shape, t: f64| -> OgeomResult<()> {
            let Some(d) = model.node(v).and_then(|n| n.data().as_vertex()) else {
                ogeom_bail!(Dangling, "missing seam: rim vertex is absent");
            };
            // A curve end may miss its vertex by the stated modelling
            // error of either entity, with confusion as the resolution floor.
            let reach = d
                .tolerance
                .get()
                .max(data.tolerance.get())
                .max(tol.confusion());
            if c.point_at(t, tol)?.distance(d.point) > reach {
                ogeom_bail!(Construction, "missing seam: rim vertex is off its arc");
            }
            Ok(())
        };
        vertex(&a, from)?;
        vertex(&b, to)?;
        let circle = c.circle();
        let centre = frame.to_local(circle.centre());
        let z = *row.get_or_insert(centre.z);
        let expected = match surface {
            SurfaceGeometry::Cylinder(s) => s.cylinder().radius(),
            SurfaceGeometry::Cone(s) => s.cone().radius_at(z),
            _ => ogeom_bail!(Construction, "missing seam: not a cylinder or cone"),
        };
        let spin = circle
            .frame()
            .x()
            .vector()
            .cross(circle.frame().y().vector());
        let along = spin.dot(axis) > 0.0;
        let tilt = if along { spin - axis } else { spin + axis };
        let miss = centre.x.hypot(centre.y).hypot(centre.z - z)
            + (circle.radius() - expected).abs()
            + circle.radius() * tilt.magnitude();
        // Stay on the positive nappe, off the singular row. No new trim is
        // allowed to move the rim even by the wider tolerance of a loose edge.
        if expected <= tol.confusion() || miss > tol.confusion() {
            ogeom_bail!(Construction, "missing seam: rim is off the wall");
        }
        let forward = along ^ c.is_reversed() ^ reversed;
        if turn != 0.0 && (turn > 0.0) != forward {
            ogeom_bail!(Construction, "missing seam: rim doubles back");
        }
        turn += if forward {
            range.1 - range.0
        } else {
            range.0 - range.1
        };
        // The column is where the curve starts, which the vertex may miss
        // along the circle by its tolerance. A direction below linear
        // resolution cannot define a column.
        let start = ogeom_algo::ring_start_point(model, edge, tol)?;
        let local = frame.to_local(start);
        if local.x.hypot(local.y) <= tol.confusion() {
            ogeom_bail!(Construction, "missing seam: rim vertex on the axis");
        }
        points.push(start);
        radius = expected;
        circle_radius = circle.radius();
    }
    // The endpoints already meet within their own tolerances. Accumulated
    // arc ranges need the builder's millionth-of-a-turn winding test, not
    // the angular threshold for parallel axes.
    if (turn.abs() - TAU).abs() > 1e-6 * TAU {
        ogeom_bail!(Construction, "missing seam: rim is not one closed turn");
    }
    let Some(row) = row else {
        ogeom_bail!(Construction, "missing seam: empty rim")
    };
    Ok(Rim {
        edges,
        columns: columns_of(surface, &points)?,
        points,
        radius,
        circle_radius,
        row,
        forward: turn > 0.0,
    })
}

type Cuts = FastMap<TShapeId, Vec<Shape>>;

impl Rim {
    // Start at the old vertex in either direction, so a later cut cannot
    // invalidate the column an earlier band selected. Adjacent faces need
    // not have the same chart origin.
    fn use_cut(
        &mut self,
        model: &Model,
        surface: &SurfaceGeometry,
        cuts: &Cuts,
        tol: Tolerances,
    ) -> OgeomResult<()> {
        let [edge] = self.edges.as_slice() else {
            return Ok(());
        };
        let Some(pieces) = cuts.get(&edge.node()) else {
            return Ok(());
        };
        let reversed = edge.orientation() == ogeom_topo::Orientation::Reversed;
        self.edges.clear();
        if reversed {
            self.edges.extend(pieces.iter().rev().map(Shape::reversed));
        } else {
            self.edges.extend_from_slice(pieces);
        }
        self.points = self
            .edges
            .iter()
            .map(|e| ogeom_algo::ring_start_point(model, e, tol))
            .collect::<OgeomResult<_>>()?;
        self.columns = columns_of(surface, &self.points)?;
        Ok(())
    }

    /// The columns both rims stand on, as an index into each: of those,
    /// the one least far round from the carrier's x axis, so the seam does
    /// not depend on where either wire starts.
    ///
    /// A pair of columns is ranked by how far round each stands, as an
    /// angle in (-π, π], the lower rim's and the upper's together: first the
    /// sum of their sizes, then the counterclockwise side, then the lower
    /// rim's angle. The comparison is exact, so the ranking is a total order
    /// that depends on the geometry alone, not on which rim or wire comes
    /// first; a column a hair either side of the x axis ranks first either
    /// way. Rows are distinct, checked before.
    fn common_column(&self, other: &Rim, tol: Tolerances) -> Option<(usize, usize)> {
        use core::f64::consts::{PI, TAU};
        let radius = self.radius.min(other.radius);
        // `atan2` gives [-π, π]: -π is the column π.
        let round = |angle: f64| if angle <= -PI { angle + TAU } else { angle };
        let lower_first = self.row < other.row;
        let mut least: Option<([f64; 3], usize, usize)> = None;
        for (i, u) in self.columns.iter().enumerate() {
            for (j, v) in other.columns.iter().enumerate() {
                if !ogeom_algo::build::same_ring_column(u - v, radius, tol) {
                    continue;
                }
                let (lower, upper) = if lower_first {
                    (round(*u), round(*v))
                } else {
                    (round(*v), round(*u))
                };
                let rank = [lower.abs() + upper.abs(), -(lower + upper), -lower];
                if least.is_none_or(|(at, ..)| rank < at) {
                    least = Some((rank, i, j));
                }
            }
        }
        least.map(|(_, i, j)| (i, j))
    }
}

/// A seamless band: its face, its stored surface and its two rims.
type Band = (TShapeId, ogeom_topo::SurfaceId, SurfaceGeometry, [Rim; 2]);

/// The faces holding each edge, in their stored frames.
type Holders = FastMap<TShapeId, Vec<Shape>>;

fn held<'a>(holders: &'a Holders, edge: &Shape) -> &'a [Shape] {
    holders.get(&edge.node()).map_or(&[], Vec::as_slice)
}

/// What [`stage_band_seams`] did.
#[derive(Default)]
pub(crate) struct BandSeams {
    /// Bands given a seam.
    pub(crate) made: usize,
    /// Seamless two-wire faces whose wires each go round, left as they were.
    pub(crate) skipped: usize,
    /// The stored surfaces of the bands replaced.
    replaced: ogeom_core::FastSet<ogeom_topo::SurfaceId>,
    /// Edges whose trim on such a surface a neighbour on it still holds.
    retained: ogeom_core::FastSet<(TShapeId, ogeom_topo::SurfaceId)>,
}

impl BandSeams {
    /// Whether a trim of `edge` on `surface` outlasts the repair: a band
    /// given its seam takes trims on a chart of its own.
    pub(crate) fn keeps(&self, edge: TShapeId, surface: ogeom_topo::SurfaceId) -> bool {
        !self.replaced.contains(&surface) || self.retained.contains(&(edge, surface))
    }
}

/// Restore missing seams without moving a rim vertex. Work in the stored
/// face's frame: a placement of the whole part carries the repair with it.
/// The rims, their neighbours and the cuts are all checked and planned
/// before anything is built.
pub(crate) fn stage_band_seams(
    model: &mut Model,
    shape: &Shape,
    reshape: &mut crate::Reshape,
    tol: Tolerances,
) -> OgeomResult<BandSeams> {
    use ogeom_topo::Orientation;

    let mut faces = explore(model, shape, Filter::OfType(ShapeType::Face))?;
    let mut seen = ogeom_core::FastSet::default();
    faces.retain(|face| seen.insert(face.node()));
    let mut bands: Vec<Band> = Vec::new();
    let mut skipped = 0;
    let mut neighbours = Vec::new();
    for face in &mut faces {
        *face = Shape::new(face.node(), Location::identity(), Orientation::Forward);
        let Some(data) = model.node(face).and_then(|n| n.data().as_face()) else {
            ogeom_bail!(Dangling, "face is not in this model");
        };
        let surface = model.geometry().surface(data.surface);
        let Some(surface @ (SurfaceGeometry::Cylinder(_) | SurfaceGeometry::Cone(_))) = surface
        else {
            neighbours.push(face.node());
            continue;
        };
        let wires = model.children_of(face)?;
        let [a, b] = wires.as_slice() else {
            neighbours.push(face.node());
            continue;
        };
        if has_seam(model, &wires, data.surface)? {
            neighbours.push(face.node());
            continue;
        }
        let rims = if data.location.is_identity() {
            (
                rim_edges(model, surface, a, tol)?,
                rim_edges(model, surface, b, tol)?,
            )
        } else {
            (None, None)
        };
        let (Some(a), Some(b)) = rims else {
            // Only a face both of whose wires go round is a band left as
            // it was; a patch of the wall with a hole is none.
            let mut round = true;
            for wire in &wires {
                let ring = model.ordered_children_of(wire)?;
                round &= walk(model, data.surface, surface, &ring, tol)?.is_some_and(|w| w.wraps);
            }
            skipped += usize::from(round);
            neighbours.push(face.node());
            continue;
        };
        let a = circular_rim(model, surface, a, tol)?;
        let b = circular_rim(model, surface, b, tol)?;
        let (za, zb) = (a.row, b.row);
        // Distinct rows are necessary for a seam with resolvable length.
        if (za - zb).abs() <= tol.confusion() {
            ogeom_bail!(Construction, "missing seam: coincident rim rows");
        }
        if a.forward == b.forward {
            ogeom_bail!(Construction, "missing seam: inconsistent rim winding");
        }
        bands.push((face.node(), data.surface, surface.clone(), [a, b]));
    }
    let mut done = BandSeams {
        skipped,
        ..BandSeams::default()
    };
    if bands.is_empty() {
        return Ok(done);
    }
    let mut holders = Holders::default();
    for face in &faces {
        for edge in explore_unique(model, face, ShapeType::Edge)? {
            holders.entry(edge.node()).or_default().push(face.clone());
        }
    }

    // A neighbour must take a cut rim's pieces: only a plane in the
    // stored frame holding the whole circle on it can.
    let stored = |id| Shape::new(id, Location::identity(), Orientation::Forward);
    let mut blocked = ogeom_core::FastSet::default();
    let mut retained = ogeom_core::FastSet::default();
    for &id in &neighbours {
        let face = stored(id);
        let Some(data) = model.node(&face).and_then(|n| n.data().as_face()) else {
            ogeom_bail!(Dangling, "missing seam: neighbour is not a face");
        };
        let surface = data.surface;
        for edge in explore_unique(model, &face, ShapeType::Edge)? {
            match cap_for_split(model, &face, &edge, held(&holders, &edge), tol)? {
                Cap::Takes => {}
                Cap::Misses => {
                    blocked.insert(edge.node());
                }
                Cap::Other => {
                    blocked.insert(edge.node());
                    retained.insert((edge.node(), surface));
                }
            }
        }
    }
    let plan = plan_cuts(model, &bands, &blocked, &holders, tol)?;
    build_bands(
        model,
        &mut bands,
        &plan,
        &neighbours,
        (&retained, &holders),
        reshape,
        tol,
    )?;
    done.made = bands.len();
    done.replaced = bands.iter().map(|band| band.1).collect();
    done.retained = retained;
    Ok(done)
}

fn build_bands(
    model: &mut Model,
    bands: &mut [Band],
    plan: &[(Shape, f64)],
    neighbours: &[TShapeId],
    (retained, holders): (
        &ogeom_core::FastSet<(TShapeId, ogeom_topo::SurfaceId)>,
        &Holders,
    ),
    reshape: &mut crate::Reshape,
    tol: Tolerances,
) -> OgeomResult<()> {
    use ogeom_topo::Orientation;

    let stored = |id| Shape::new(id, Location::identity(), Orientation::Forward);
    let mut cuts = Cuts::default();
    for (edge, t) in plan {
        let built = ogeom_algo::split_ring_at(model, edge, *t, tol)?;
        // The split wire starts at the cut, substitutions at the old vertex.
        let mut pieces = model.ordered_children_of(&built.shape)?;
        pieces.reverse();
        cuts.insert(edge.node(), pieces);
    }
    for (id, old_surface, surface, [a, b]) in bands.iter_mut() {
        a.use_cut(model, surface, &cuts, tol)?;
        b.use_cut(model, surface, &cuts, tol)?;
        // Anchor the seam on the larger radius, so only the shorter arc
        // must be absorbed at the opposite end.
        if b.radius > a.radius {
            core::mem::swap(a, b);
        }
        let Some((i, j)) = a.common_column(b, tol) else {
            ogeom_bail!(Construction, "missing seam: unresolved rim column");
        };
        a.edges.rotate_left(i);
        b.edges.rotate_left(j);
        let built = make_band_of_rings(model, surface, &a.edges, &b.edges, tol)?;
        // The new chart owns the band's trims. A neighbouring face on
        // the same carrier can still need the old one on a shared edge.
        for edge in a.edges.iter().chain(&b.edges) {
            if !retained.contains(&(edge.node(), *old_surface)) {
                let Some(NodeData::Edge(data)) = model.node_mut(edge).map(|n| n.data_mut()) else {
                    ogeom_bail!(Dangling, "missing seam: rim edge is absent");
                };
                data.representations
                    .retain(|r| r.surface() != Some(*old_surface));
            }
        }
        reshape.replace(&stored(*id), built);
    }
    if !cuts.is_empty() {
        for &id in neighbours {
            let face = stored(id);
            for edge in explore_unique(model, &face, ShapeType::Edge)? {
                if let Some(pieces) = cuts.get(&edge.node()) {
                    trim_split_rim(model, &face, &edge, pieces, held(holders, &edge), tol)?;
                }
            }
        }
    }
    for (id, pieces) in cuts {
        reshape.split(&stored(id), pieces);
    }
    Ok(())
}

/// Whether a neighbour can take the pieces of a cut in an edge it holds.
enum Cap {
    /// A plane in the stored frame, holding the whole circle within reach.
    Takes,
    /// A plane in the stored frame not holding the edge as a whole
    /// circle within reach.
    Misses,
    /// Anything else, which may also need the edge's trim on the band's
    /// carrier.
    Other,
}

/// A plane has one chart branch. A neighbouring periodic face may need
/// a different cut, so never project a split onto it independently.
fn cap_for_split(
    model: &Model,
    face: &Shape,
    edge: &Shape,
    holders: &[Shape],
    tol: Tolerances,
) -> OgeomResult<Cap> {
    let Some(data) = model.node(face).and_then(|n| n.data().as_face()) else {
        ogeom_bail!(Dangling, "missing seam: neighbour is not a face");
    };
    let Some(SurfaceGeometry::Plane(plane)) = model.geometry().surface(data.surface) else {
        return Ok(Cap::Other);
    };
    if !edge.location().is_identity() || !data.location.is_identity() {
        return Ok(Cap::Other);
    }
    let Some((Curve::Circle(c), _)) = lone_circle(model, std::slice::from_ref(edge)) else {
        return Ok(Cap::Misses);
    };
    let circle = c.circle();
    let normal = plane.plane().normal().vector();
    let tilt = circle.frame().z().vector().cross(normal).magnitude();
    // The extreme signed distances are the centre's plus or minus r sin tilt.
    // The pieces' trims on the cap stand off them by as much, which their
    // edges then state: the reach that also bounds how short a piece the
    // cut may leave, so no stated gap outgrows a piece kept.
    let reach = ogeom_algo::shortest_kept_piece(model, edge, holders, tol)?;
    if plane.plane().distance_to(circle.centre()) + circle.radius() * tilt > reach {
        return Ok(Cap::Misses);
    }
    Ok(Cap::Takes)
}

fn trim_split_rim(
    model: &mut Model,
    face: &Shape,
    edge: &Shape,
    pieces: &[Shape],
    holders: &[Shape],
    tol: Tolerances,
) -> OgeomResult<()> {
    if !matches!(cap_for_split(model, face, edge, holders, tol)?, Cap::Takes) {
        ogeom_bail!(
            Construction,
            "missing seam: split rim's neighbour cannot take it"
        );
    }
    let Some(id) = model
        .node(face)
        .and_then(|n| n.data().as_face())
        .map(|d| d.surface)
    else {
        ogeom_bail!(Dangling, "missing seam: neighbour is not a face");
    };
    let Some(plane @ SurfaceGeometry::Plane(_)) = model.geometry().surface(id).cloned() else {
        ogeom_bail!(
            Construction,
            "missing seam: split rim has a non-planar neighbour"
        );
    };
    attach_face_pcurves(model, &plane, id, pieces, tol)?;
    for piece in pieces {
        if model
            .node(piece)
            .and_then(|n| n.data().as_edge())
            .and_then(|e| e.pcurve_on(id))
            .is_none()
        {
            ogeom_bail!(Construction, "missing seam: no exact trim on the cap");
        }
    }
    Ok(())
}

/// Most search steps one plan may take. Stacks of bands chain their rims,
/// and with every value checked against its neighbours first a chain is
/// solved without going back; this bounds what a ring of bands may cost.
const PLAN_STEPS: usize = 1 << 16;

/// A whole circle free to take one cut.
struct Slot {
    edge: Shape,
    /// The circle's own radius.
    radius: f64,
    /// The band holding it with the least face handle, whose carrier the
    /// cut is checked against, whatever order the faces come in.
    band: usize,
}

/// A band's rims as the plan sees them: the vertices each has, and the
/// slot, if it is one, that may add a column to them.
struct Link {
    frame: ogeom_math::Frame,
    radius: f64,
    ends: [(Vec<usize>, Option<usize>); 2],
}

/// A slot's choice: no cut, or a cut on the column of an anchor vertex.
type Choice = Option<usize>;

struct Planner<'a> {
    points: Vec<Point>,
    slots: Vec<Slot>,
    links: Vec<Link>,
    /// The links each slot is in.
    holding: Vec<Vec<usize>>,
    /// The links of the group being planned.
    active: Vec<usize>,
    tol: Tolerances,
    steps: &'a mut usize,
}

impl Planner<'_> {
    fn angle(&self, link: usize, anchor: usize) -> f64 {
        let p = self.links[link].frame.to_local(self.points[anchor]);
        p.y.atan2(p.x)
    }

    /// Whether the band's rims, with these choices, have a column in common.
    fn meets(&self, k: usize, choice: [Choice; 2]) -> bool {
        let link = &self.links[k];
        let columns = |e: usize| link.ends[e].0.iter().copied().chain(choice[e]);
        columns(0).any(|u| {
            columns(1).any(|v| {
                ogeom_algo::build::same_ring_column(
                    self.angle(k, u) - self.angle(k, v),
                    link.radius,
                    self.tol,
                )
            })
        })
    }

    /// Strike every choice no choice of a band's other slot supports.
    fn prune(&self, domains: &mut [Vec<Choice>]) -> bool {
        if domains.iter().any(Vec::is_empty) {
            return false;
        }
        let mut changed = true;
        while changed {
            changed = false;
            for &k in &self.active {
                let [(_, Some(s)), (_, Some(t))] = &self.links[k].ends else {
                    continue;
                };
                let (s, t) = (*s, *t);
                let before = (domains[s].len(), domains[t].len());
                let theirs = domains[t].clone();
                domains[s].retain(|&v| theirs.iter().any(|&w| self.meets(k, [v, w])));
                let ours = domains[s].clone();
                domains[t].retain(|&w| ours.iter().any(|&v| self.meets(k, [v, w])));
                if domains[s].is_empty() || domains[t].is_empty() {
                    return false;
                }
                changed |= before != (domains[s].len(), domains[t].len());
            }
        }
        true
    }

    /// The first plan, in a fixed order of slots and choices, under which
    /// every band meets: the slot with fewest choices first, then the
    /// smaller circle, so a cut falls on the larger and longer arc.
    fn solve(&mut self, mut domains: Vec<Vec<Choice>>) -> OgeomResult<Option<Vec<Choice>>> {
        if !self.prune(&mut domains) {
            return Ok(None);
        }
        let open = (0..domains.len())
            .filter(|&s| domains[s].len() > 1)
            .min_by(|&a, &b| {
                domains[a]
                    .len()
                    .cmp(&domains[b].len())
                    .then(self.slots[a].radius.total_cmp(&self.slots[b].radius))
                    .then(self.slots[a].edge.node().cmp(&self.slots[b].edge.node()))
            });
        let Some(s) = open else {
            return Ok(Some(domains.into_iter().map(|d| d[0]).collect()));
        };
        for v in domains[s].clone() {
            *self.steps += 1;
            if *self.steps > PLAN_STEPS {
                ogeom_bail!(
                    Construction,
                    "missing seam: rim cut plan exceeds its step bound"
                );
            }
            let mut next = domains.clone();
            next[s] = vec![v];
            if let Some(found) = self.solve(next)? {
                return Ok(Some(found));
            }
        }
        Ok(None)
    }
}

/// Which whole circles to cut, and where, so that every band's rims share
/// a column. A circle that is not blocked takes at most one cut, shared by
/// every band holding it; segmented and blocked rims keep their vertices.
/// Slots linked through bands are planned together, each choosing among
/// the columns of the vertices of their bands' rims, so the plan does not
/// depend on the order the faces come in. Returns each cut circle and the
/// parameter of its curve where it is cut.
fn plan_cuts(
    model: &Model,
    bands: &[Band],
    blocked: &ogeom_core::FastSet<TShapeId>,
    holders: &Holders,
    tol: Tolerances,
) -> OgeomResult<Vec<(Shape, f64)>> {
    let mut anchors: Vec<Shape> = Vec::new();
    // Each vertex's column point, and the edge whose curve start gave it:
    // where curves meeting at a vertex start apart, the least edge handle
    // decides.
    let mut points: Vec<(Point, TShapeId)> = Vec::new();
    let mut anchor_of: FastMap<TShapeId, usize> = FastMap::default();
    let mut slots: Vec<Slot> = Vec::new();
    let mut slot_of: FastMap<TShapeId, usize> = FastMap::default();
    let mut links = Vec::with_capacity(bands.len());
    for (k, (face, _, surface, rims)) in bands.iter().enumerate() {
        let mut ends: [(Vec<usize>, Option<usize>); 2] = Default::default();
        for (end, rim) in ends.iter_mut().zip(rims) {
            for (edge, point) in rim.edges.iter().zip(&rim.points) {
                let Some((vertex, _)) = ogeom_algo::edge_vertices(model, edge)? else {
                    ogeom_bail!(Construction, "missing seam: rim has no vertex");
                };
                let index = if let Some(&index) = anchor_of.get(&vertex.node()) {
                    if edge.node() < points[index].1 {
                        points[index] = (*point, edge.node());
                    }
                    index
                } else {
                    anchors.push(vertex.clone());
                    points.push((*point, edge.node()));
                    anchor_of.insert(vertex.node(), anchors.len() - 1);
                    anchors.len() - 1
                };
                end.0.push(index);
            }
            if let [edge] = rim.edges.as_slice()
                && !blocked.contains(&edge.node())
            {
                let slot = if let Some(&slot) = slot_of.get(&edge.node()) {
                    if *face < bands[slots[slot].band].0 {
                        slots[slot].band = k;
                    }
                    slot
                } else {
                    slots.push(Slot {
                        edge: edge.clone(),
                        radius: rim.circle_radius,
                        band: k,
                    });
                    slot_of.insert(edge.node(), slots.len() - 1);
                    slots.len() - 1
                };
                end.1 = Some(slot);
            }
        }
        links.push(Link {
            frame: rim_frame(surface)?,
            radius: rims[0].radius.min(rims[1].radius),
            ends,
        });
    }

    // Slots joined through bands, each group planned on its own.
    let mut group: Vec<usize> = (0..slots.len()).collect();
    fn root(group: &mut [usize], mut s: usize) -> usize {
        while group[s] != s {
            group[s] = group[group[s]];
            s = group[s];
        }
        s
    }
    for link in &links {
        if let [(_, Some(s)), (_, Some(t))] = &link.ends {
            let (s, t) = (root(&mut group, *s), root(&mut group, *t));
            group[s.max(t)] = s.min(t);
        }
    }
    let mut holding = vec![Vec::new(); slots.len()];
    for (k, link) in links.iter().enumerate() {
        for slot in link.ends.iter().filter_map(|e| e.1) {
            if !holding[slot].contains(&k) {
                holding[slot].push(k);
            }
        }
    }
    let mut steps = 0;
    let mut planner = Planner {
        points: points.iter().map(|p| p.0).collect(),
        slots,
        links,
        holding,
        active: Vec::new(),
        tol,
        steps: &mut steps,
    };

    // Bands with no slot must meet as they stand.
    for (k, link) in planner.links.iter().enumerate() {
        if link.ends.iter().all(|e| e.1.is_none()) && !planner.meets(k, [None, None]) {
            let single = link.ends.iter().any(|e| e.0.len() == 1);
            if single {
                ogeom_bail!(
                    Construction,
                    "missing seam: split rim has a non-planar neighbour, placed trim or off-cap circle"
                );
            }
            ogeom_bail!(
                Construction,
                "missing seam: segmented rims have no common column"
            );
        }
    }

    let count = planner.slots.len();
    let groups: Vec<usize> = (0..count).map(|s| root(&mut group, s)).collect();
    let mut plan = Vec::new();
    for head in 0..count {
        if groups[head] != head {
            continue;
        }
        let members: Vec<usize> = (0..count).filter(|&s| groups[s] == head).collect();
        // Every vertex on a rim of the group's bands.
        let mut candidates: Vec<usize> = members
            .iter()
            .flat_map(|&s| &planner.holding[s])
            .flat_map(|&k| {
                planner.links[k]
                    .ends
                    .iter()
                    .flat_map(|e| e.0.iter().copied())
            })
            .collect();
        candidates.sort_by_key(|&a| anchors[a].node());
        candidates.dedup();
        // The cuts each slot can take, and those too near its own vertex
        // to keep a piece, which only say why a plan failed.
        let mut cut_at: FastMap<(usize, usize), f64> = FastMap::default();
        let mut domains = vec![vec![None]; count];
        let mut near = vec![vec![None]; count];
        for &s in &members {
            let slot = &planner.slots[s];
            let surface = &bands[slot.band].2;
            let reach = held(holders, &slot.edge);
            let (mut domain, mut wider) = (vec![None], vec![None]);
            for &a in &candidates {
                let at = planner.points[a];
                match ogeom_algo::ring_column_cut(model, surface, &slot.edge, at, reach, tol)? {
                    ogeom_algo::ColumnCut::Cut(t) => {
                        cut_at.insert((s, a), t);
                        domain.push(Some(a));
                        wider.push(Some(a));
                    }
                    ogeom_algo::ColumnCut::TooClose => wider.push(Some(a)),
                    ogeom_algo::ColumnCut::OnColumn => {}
                }
            }
            // A band whose other rim is fixed admits only what meets it.
            for &k in &planner.holding[s] {
                let link = &planner.links[k];
                if link.ends.iter().any(|e| e.1.is_none()) {
                    let side = usize::from(link.ends[1].1 == Some(s));
                    let fits = |v: &Choice| {
                        let mut choice = [None, None];
                        choice[side] = *v;
                        planner.meets(k, choice)
                    };
                    domain.retain(fits);
                    wider.retain(fits);
                }
            }
            domains[s] = domain;
            near[s] = wider;
        }
        let mut active: Vec<usize> = members
            .iter()
            .flat_map(|&s| planner.holding[s].iter().copied())
            .collect();
        active.sort_unstable();
        active.dedup();
        planner.active = active;
        let Some(found) = planner.solve(domains)? else {
            // Allowed the cuts too near to keep, a plan that then exists
            // failed for want of them; otherwise no cuts could serve.
            if planner.solve(near)?.is_some() {
                ogeom_bail!(
                    Construction,
                    "missing seam: rim columns differ within a stated tolerance"
                );
            }
            ogeom_bail!(
                Construction,
                "missing seam: no rim cuts give every band a common column"
            );
        };
        for &s in &members {
            if let Some(a) = found[s] {
                let Some(&t) = cut_at.get(&(s, a)) else {
                    ogeom_bail!(Construction, "missing seam: a planned cut has no parameter");
                };
                plan.push((planner.slots[s].edge.clone(), t));
            }
        }
    }
    Ok(plan)
}

/// Give every seamless periodic face of a solid the seam or pole edge its
/// chart needs to close.
///
/// Four shapes of face are repaired, each only on a cylinder, cone or
/// sphere and only where every edge has (or, split, takes) a closed-form
/// pcurve: a band between two rings that each go once round, a sphere's cap
/// bounded by one ring, a sphere's face reaching a pole with no edge along
/// the pole's row, and a sphere's face whose boundary runs along a great
/// circle through a pole (split there, its neighbours taking the pieces). A
/// face that resists is left as it was. Returns the solid and how many faces
/// were repaired; a solid with none comes back as itself with an empty
/// history.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if the
/// shape is not a solid, or the rebuilt shell does not close.
pub fn seam_periodic_faces(
    model: &mut Model,
    shape: &Shape,
    tol: Tolerances,
) -> OgeomResult<(Built, usize)> {
    if model.kind_of(shape)? != ShapeType::Solid {
        ogeom_bail!(Construction, "seaming heals solids");
    }
    let mut substitution: FastMap<TShapeId, Vec<Shape>> = FastMap::default();
    let mut face_map: FastMap<TShapeId, Shape> = FastMap::default();
    // Edges a rebuilt face already holds, which no later repair may replace.
    let mut settled: ogeom_core::FastSet<TShapeId> = ogeom_core::FastSet::default();
    for face in explore_unique(model, shape, ShapeType::Face)? {
        let Some((surface_id, surface)) = seamless_periodic(model, &face)? else {
            continue;
        };
        // The rings as the face stores them: each rebuilt face is the face
        // as stored, and the shells below turn it as the old one was.
        let rings: Vec<Vec<Shape>> = model
            .ordered_children_of(&face.oriented(ogeom_topo::Orientation::Forward))?
            .iter()
            .map(|w| model.ordered_children_of(w))
            .collect::<OgeomResult<_>>()?;
        // A face whose edges another repair here already replaced takes
        // them as replaced where it can: a cap on a re-anchored circle
        // seams wherever the circle now starts. Anything else is left
        // alone, since its rings would have to agree with that repair's
        // column.
        let resolved: Vec<Vec<Shape>> = rings
            .iter()
            .map(|ring| {
                ring.iter()
                    .flat_map(|e| match substitution.get(&e.node()) {
                        Some(new_edges) if e.orientation() == ogeom_topo::Orientation::Reversed => {
                            new_edges.iter().rev().map(Shape::reversed).collect()
                        }
                        Some(new_edges) => new_edges.clone(),
                        None => vec![e.clone()],
                    })
                    .collect()
            })
            .collect();
        if resolved != rings {
            let rebuilt = match &resolved[..] {
                [ring] if lone_circle(model, ring).is_some() => {
                    cap(model, &face, &surface, ring, tol)
                }
                [ring] => meridian_poles(
                    model,
                    &face,
                    (surface_id, &surface),
                    ring,
                    &settled,
                    true,
                    tol,
                )
                .map(|done| done.and_then(|(rebuilt, more)| more.is_empty().then_some(rebuilt))),
                _ => Ok(None),
            };
            if let Ok(Some(rebuilt)) = rebuilt {
                settled.extend(
                    explore_unique(model, &rebuilt, ShapeType::Edge)?
                        .iter()
                        .map(Shape::node),
                );
                face_map.insert(face.node(), rebuilt);
            }
            continue;
        }
        if let [ring] = &rings[..]
            && let Ok(Some((rebuilt, added))) = meridian_poles(
                model,
                &face,
                (surface_id, &surface),
                ring,
                &settled,
                false,
                tol,
            )
        {
            settled.extend(
                explore_unique(model, &face, ShapeType::Edge)?
                    .iter()
                    .map(Shape::node),
            );
            substitution.extend(added);
            face_map.insert(face.node(), rebuilt);
            continue;
        }
        let walks: Vec<Option<Walk>> = rings
            .iter()
            .map(|ring| walk(model, surface_id, &surface, ring, tol))
            .collect::<OgeomResult<_>>()?;
        let repaired = match (rings.len(), &walks[..]) {
            (2, [Some(a), Some(b)]) if a.wraps && b.wraps => band(
                model,
                &surface,
                [&rings[0], &rings[1]],
                [a, b],
                (&mut substitution, &settled),
                tol,
            ),
            (1, [Some(a)]) if a.wraps => match (0..rings[0].len()).find(|&i| a.passes_once_at(i)) {
                Some(i) => {
                    let mut ring = rings[0].clone();
                    ring.rotate_left(i);
                    cap(model, &face, &surface, &ring, tol)
                }
                None => Ok(None),
            },
            (1, [Some(a)]) => pole_gap(model, surface_id, &surface, &rings[0], a, tol),
            _ => Ok(None),
        };
        // A face the repair cannot rebuild is kept unchanged.
        if let Ok(Some(rebuilt)) = repaired {
            settled.extend(
                explore_unique(model, &face, ShapeType::Edge)?
                    .iter()
                    .map(Shape::node),
            );
            face_map.insert(face.node(), rebuilt);
        }
    }
    if face_map.is_empty() {
        return Ok((Built::new(shape.clone(), History::new()), 0));
    }
    let repaired = face_map.len();

    // Neighbours of a re-anchored ring use its new edge.
    let mut history = History::new();
    for face in explore(model, shape, Filter::OfType(ShapeType::Face))? {
        if face_map.contains_key(&face.node()) {
            continue;
        }
        let uses_any = explore_unique(model, &face, ShapeType::Edge)?
            .iter()
            .any(|e| substitution.contains_key(&e.node()));
        if uses_any {
            let rebuilt = rebuild_with(model, &face, &substitution, tol)?;
            face_map.insert(face.node(), rebuilt);
        }
    }
    for face in explore_unique(model, shape, ShapeType::Face)? {
        if let Some(rebuilt) = face_map.get(&face.node()) {
            let oriented = if face.orientation() == ogeom_topo::Orientation::Reversed {
                rebuilt.reversed()
            } else {
                rebuilt.clone()
            };
            history.modify(&face, oriented);
        }
    }
    let mut shells = Vec::new();
    for shell in explore_unique(model, shape, ShapeType::Shell)? {
        let faces: Vec<Shape> = explore(model, &shell, Filter::OfType(ShapeType::Face))?
            .into_iter()
            .map(|f| {
                face_map.get(&f.node()).map_or(f.clone(), |n| {
                    if f.orientation() == ogeom_topo::Orientation::Reversed {
                        n.reversed()
                    } else {
                        n.clone()
                    }
                })
            })
            .collect();
        let rebuilt = make_shell(model, &faces)?.shape;
        if !is_shell_closed(model, &rebuilt)? {
            ogeom_bail!(
                Construction,
                "seaming left the shell open; the shape resists this repair"
            );
        }
        history.modify(&shell, rebuilt.clone());
        shells.push(rebuilt);
    }
    let solid = make_solid(model, &shells)?.shape;
    history.modify(shape, solid.clone());
    Ok((Built::new(solid, history), repaired))
}

/// The face's surface, where it closes in `u` only, is a cylinder, cone or
/// sphere, and the face has no seam on it.
fn seamless_periodic(
    model: &Model,
    face: &Shape,
) -> OgeomResult<Option<(ogeom_topo::SurfaceId, SurfaceGeometry)>> {
    let Some(NodeData::Face(data)) = model.node(face).map(|n| n.data()) else {
        return Ok(None);
    };
    let Some(surface) = model.geometry().surface(data.surface) else {
        return Ok(None);
    };
    if !surface.is_periodic_u()
        || surface.is_periodic_v()
        || !matches!(
            surface,
            SurfaceGeometry::Cylinder(_) | SurfaceGeometry::Cone(_) | SurfaceGeometry::Sphere(_)
        )
    {
        return Ok(None);
    }
    if has_seam(model, &model.ordered_children_of(face)?, data.surface)? {
        return Ok(None);
    }
    Ok(Some((data.surface, surface.clone())))
}

fn has_seam(model: &Model, wires: &[Shape], surface: ogeom_topo::SurfaceId) -> OgeomResult<bool> {
    for wire in wires {
        let edges = model.ordered_children_of(wire)?;
        for edge in &edges {
            if edges.iter().filter(|e| e.node() == edge.node()).count() > 1 {
                return Ok(true);
            }
            let seam = model
                .node(edge)
                .and_then(|n| n.data().as_edge())
                .and_then(|d| d.pcurve_for(surface, edge.location()))
                .is_some_and(|r| matches!(r, EdgeRepr::Seam { .. }));
            if seam {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// A ring walked through its stored pcurves, each piece moved by whole
/// periods to continue the one before.
struct Walk {
    /// Each occurrence's samples, first to last.
    samples: Vec<Vec<Point2>>,
    /// Whether the walk goes once round in `u`.
    wraps: bool,
    /// How far round it goes: plus or minus the period, or less.
    turn: f64,
    span: f64,
    /// The surface the pcurves were read on.
    surface: ogeom_topo::SurfaceId,
    /// How far in `u` each occurrence's stored pcurve was moved.
    shifts: Vec<f64>,
}

impl Walk {
    /// Occurrence `i`'s start, in the walk's unwrapped chart.
    fn start(&self, i: usize) -> Point2 {
        self.samples[i][0]
    }

    /// Whether the column through occurrence `i`'s start meets the ring
    /// there only: every other sample stands strictly between the column
    /// and its copy a turn along.
    fn passes_once_at(&self, i: usize) -> bool {
        let from = self.start(i).x;
        let n = self.samples.len();
        let margin = 1e-6 * self.span;
        for k in 0..n {
            let occurrence = (i + k) % n;
            let shift = if i + k >= n { self.turn } else { 0.0 };
            for (j, p) in self.samples[occurrence].iter().enumerate() {
                if k == 0 && j == 0 {
                    continue;
                }
                if k == n - 1 && j == self.samples[occurrence].len() - 1 {
                    continue;
                }
                let along = (p.x + shift - from) / self.turn;
                if along * self.span.abs() <= margin || (1.0 - along) * self.span <= margin {
                    return false;
                }
            }
        }
        true
    }
}

fn walk(
    model: &Model,
    surface_id: ogeom_topo::SurfaceId,
    surface: &SurfaceGeometry,
    ring: &[Shape],
    tol: Tolerances,
) -> OgeomResult<Option<Walk>> {
    const SAMPLES: u32 = 16;
    let ((ua, ub), _) = surface.domain();
    let span = ub - ua;
    let mut samples: Vec<Vec<Point2>> = Vec::with_capacity(ring.len());
    let mut shifts = Vec::with_capacity(ring.len());
    let mut at: Option<Point2> = None;
    for occurrence in ring {
        let Some(data) = model.node(occurrence).and_then(|n| n.data().as_edge()) else {
            return Ok(None);
        };
        let Some(EdgeRepr::PCurve { curve, range, .. }) =
            data.pcurve_for(surface_id, occurrence.location())
        else {
            return Ok(None);
        };
        let Some(pcurve) = model.geometry().pcurve(*curve) else {
            return Ok(None);
        };
        let reversed = occurrence.orientation() == ogeom_topo::Orientation::Reversed;
        let mut piece = Vec::with_capacity(SAMPLES as usize + 1);
        for k in 0..=SAMPLES {
            let f = f64::from(k) / f64::from(SAMPLES);
            let t = if reversed {
                range.1 - (range.1 - range.0) * f
            } else {
                range.0 + (range.1 - range.0) * f
            };
            piece.push(pcurve.point_at(t, tol)?);
        }
        let shift = at.map_or(0.0, |at| ((at.x - piece[0].x) / span).round() * span);
        for p in &mut piece {
            p.x += shift;
        }
        shifts.push(shift);
        at = piece.last().copied();
        samples.push(piece);
    }
    let (Some(first), Some(last)) = (samples.first(), at) else {
        return Ok(None);
    };
    let turn = last.x - first[0].x;
    let wraps = (turn.abs() - span).abs() <= 1e-6 * span;
    Ok(Some(Walk {
        samples,
        wraps,
        turn,
        span,
        surface: surface_id,
        shifts,
    }))
}

/// A ring's single closed circle edge, if that is all it is.
fn lone_circle(model: &Model, ring: &[Shape]) -> Option<(Curve, (f64, f64))> {
    let [edge] = ring else {
        return None;
    };
    let data = model.node(edge).and_then(|n| n.data().as_edge())?;
    let Some(EdgeRepr::Curve3d { curve, range, .. }) = data.curve3d() else {
        return None;
    };
    let curve = model.geometry().curve(*curve)?;
    matches!(curve, Curve::Circle(_)).then(|| (curve.clone(), *range))
}

/// A band between two wrapping rings, seamed at a column clear of every
/// vertex where each ring passes once: a lone circle is re-anchored there,
/// any other ring has the edge crossing it split.
fn band(
    model: &mut Model,
    surface: &SurfaceGeometry,
    rings: [&[Shape]; 2],
    walks: [&Walk; 2],
    (substitution, settled): (
        &mut FastMap<TShapeId, Vec<Shape>>,
        &ogeom_core::FastSet<TShapeId>,
    ),
    tol: Tolerances,
) -> OgeomResult<Option<Shape>> {
    let span = walks[0].span;
    // An edge a rebuilt face holds cannot be replaced.
    if rings
        .iter()
        .flat_map(|r| r.iter())
        .any(|e| settled.contains(&e.node()))
    {
        return Ok(None);
    }
    // Candidate columns midway between neighbouring vertex columns, the
    // widest gaps first.
    let mut columns: Vec<f64> = walks
        .iter()
        .flat_map(|w| (0..w.samples.len()).map(|i| w.start(i).x.rem_euclid(span)))
        .collect();
    columns.sort_by(f64::total_cmp);
    columns.dedup_by(|a, b| (*a - *b).abs() <= 1e-9 * span);
    let mut gaps: Vec<(f64, f64)> = (0..columns.len())
        .map(|k| {
            let (a, b) = (
                columns[k],
                columns.get(k + 1).copied().unwrap_or(columns[0] + span),
            );
            (b - a, f64::midpoint(a, b))
        })
        .collect();
    gaps.sort_by(|x, y| y.0.total_cmp(&x.0));
    for (_, column) in gaps {
        let plans = [
            plan(model, rings[0], walks[0], column, tol)?,
            plan(model, rings[1], walks[1], column, tol)?,
        ];
        let [Some(first), Some(second)] = plans else {
            continue;
        };
        let mut built = Vec::with_capacity(2);
        let mut added = Vec::new();
        for (ring, planned) in rings.iter().zip([first, second]) {
            let (ring, replaced) =
                apply(model, surface, walks[0].surface, ring, planned, column, tol)?;
            built.push(ring);
            added.extend(replaced);
        }
        match make_band_of_rings(model, surface, &built[0], &built[1], tol) {
            Ok(face) => {
                substitution.extend(added);
                return Ok(Some(face));
            }
            Err(_) => continue,
        }
    }
    Ok(None)
}

/// How one ring comes to have a vertex on a column.
enum Plan {
    /// A lone circle, anchored anew there.
    Reanchor,
    /// Occurrence `k` crosses there, at its stored pcurve's parameter `t`.
    Split { k: usize, t: f64 },
}

/// How a ring gets a vertex on `column`, where it passes the column once
/// and not at a vertex.
fn plan(
    model: &Model,
    ring: &[Shape],
    walk: &Walk,
    column: f64,
    tol: Tolerances,
) -> OgeomResult<Option<Plan>> {
    if lone_circle(model, ring).is_some() {
        return Ok(Some(Plan::Reanchor));
    }
    let span = walk.span;
    let level = |p: Point2| ((p.x - column) / span).floor();
    let margin = 1e-6;
    let mut crossing = None;
    let mut crossings = 0.0;
    for (k, piece) in walk.samples.iter().enumerate() {
        for pair in piece.windows(2) {
            let near = |p: Point2| {
                let g = (p.x - column) / span;
                (g - g.round()).abs() <= margin
            };
            if near(pair[0]) || near(pair[1]) {
                return Ok(None);
            }
            let steps = (level(pair[1]) - level(pair[0])).abs();
            if steps > 0.0 {
                crossings += steps;
                crossing = Some((k, pair[0], pair[1]));
            }
        }
    }
    let Some((k, _, _)) = crossing else {
        return Ok(None);
    };
    if crossings != 1.0 {
        return Ok(None);
    }
    // Where along the occurrence's stored pcurve the column falls.
    let Some((pcurve, range, shift)) = stored_piece(model, walk, ring, k)? else {
        return Ok(None);
    };
    let target = {
        let at = pcurve.point_at(range.0, tol)?.x + shift;
        column + ((at - column) / span).round() * span
    };
    let u = |t: f64| -> OgeomResult<f64> { Ok(pcurve.point_at(t, tol)?.x + shift) };
    let (mut lo, mut hi) = range;
    let (mut f_lo, f_hi) = (u(lo)? - target, u(hi)? - target);
    if f_lo.signum() == f_hi.signum() {
        return Ok(None);
    }
    for _ in 0..80 {
        let mid = f64::midpoint(lo, hi);
        let f_mid = u(mid)? - target;
        if f_mid.signum() == f_lo.signum() {
            lo = mid;
            f_lo = f_mid;
        } else {
            hi = mid;
        }
    }
    Ok(Some(Plan::Split {
        k,
        t: f64::midpoint(lo, hi),
    }))
}

/// A stored pcurve, its range, and the shift a walk moved it by.
type StoredPiece = (ogeom_geom::PlanarCurve, (f64, f64), f64);

/// Occurrence `k`'s stored pcurve, its range, and the shift the walk moved
/// it by.
fn stored_piece(
    model: &Model,
    walk: &Walk,
    ring: &[Shape],
    k: usize,
) -> OgeomResult<Option<StoredPiece>> {
    let occurrence = &ring[k];
    let Some(data) = model.node(occurrence).and_then(|n| n.data().as_edge()) else {
        return Ok(None);
    };
    let surface = walk.surface;
    let Some(EdgeRepr::PCurve { curve, range, .. }) =
        data.pcurve_for(surface, occurrence.location())
    else {
        return Ok(None);
    };
    let Some(pcurve) = model.geometry().pcurve(*curve) else {
        return Ok(None);
    };
    Ok(Some((pcurve.clone(), *range, walk.shifts[k])))
}

/// Give a ring its vertex on `column` as planned: the ring's occurrences
/// with the new edges in place, starting at that vertex, and what each
/// replaced edge became, in its stored direction.
#[allow(clippy::type_complexity)]
fn apply(
    model: &mut Model,
    surface: &SurfaceGeometry,
    surface_id: ogeom_topo::SurfaceId,
    ring: &[Shape],
    planned: Plan,
    column: f64,
    tol: Tolerances,
) -> OgeomResult<(Vec<Shape>, Vec<(TShapeId, Vec<Shape>)>)> {
    let edge_curve = |model: &Model, edge: &Shape| -> OgeomResult<(Curve, (f64, f64))> {
        let Some(EdgeRepr::Curve3d { curve, range, .. }) = model
            .node(edge)
            .and_then(|n| n.data().as_edge())
            .and_then(|d| d.curve3d())
        else {
            ogeom_bail!(Construction, "a ring edge has no curve");
        };
        let Some(geometry) = model.geometry().curve(*curve) else {
            ogeom_bail!(Dangling, "curve is not in this model");
        };
        Ok((geometry.clone(), *range))
    };
    let reversed = |e: &Shape| e.orientation() == ogeom_topo::Orientation::Reversed;
    match planned {
        Plan::Reanchor => {
            let old = &ring[0];
            let (curve, range) = edge_curve(model, old)?;
            let row = {
                let Some((a, _)) = ogeom_algo::edge_vertices(model, old)? else {
                    ogeom_bail!(Construction, "a ring has no vertex");
                };
                let Some(data) = model.node(&a).and_then(|n| n.data().as_vertex()) else {
                    ogeom_bail!(Dangling, "vertex is not in this model");
                };
                ogeom_algo::measure::project_on_surface(surface, data.point, 32, tol)?
                    .parameters
                    .1
            };
            let target = surface.point_at(column, row, tol)?;
            let Some(at) = circle_parameter(&curve, target) else {
                ogeom_bail!(Construction, "an anchor point fell off its circle");
            };
            let period = range.1 - range.0;
            let vertex = make_vertex(model, target).shape;
            let edge =
                make_edge_between(model, curve, (at, at + period), &vertex, &vertex, tol)?.shape;
            let placed = if reversed(old) {
                edge.reversed()
            } else {
                edge.clone()
            };
            Ok((vec![placed], vec![(old.node(), vec![edge])]))
        }
        Plan::Split { k, t } => {
            let old = &ring[k];
            let (curve, range) = edge_curve(model, old)?;
            // The stored pcurve and the edge share their parameter
            // proportionally across their ranges.
            let Some(EdgeRepr::PCurve { range: prange, .. }) = model
                .node(old)
                .and_then(|n| n.data().as_edge())
                .and_then(|d| d.pcurve_for(surface_id, old.location()))
                .cloned()
            else {
                ogeom_bail!(Construction, "a ring edge has no pcurve");
            };
            let at = range.0 + (t - prange.0) / (prange.1 - prange.0) * (range.1 - range.0);
            let bounds = model.children_of(old)?;
            let (Some(first), Some(last)) = (bounds.first(), bounds.last()) else {
                ogeom_bail!(Construction, "a ring edge has no vertices");
            };
            let point = curve.point_at(at, tol)?;
            let vertex = make_vertex(model, point).shape;
            let head =
                make_edge_between(model, curve.clone(), (range.0, at), first, &vertex, tol)?.shape;
            let tail = make_edge_between(model, curve, (at, range.1), &vertex, last, tol)?.shape;
            // In the ring's direction: the occurrence's two halves, the
            // second starting on the column.
            let halves = if reversed(old) {
                [tail.reversed(), head.reversed()]
            } else {
                [head.clone(), tail.clone()]
            };
            let mut out: Vec<Shape> = Vec::with_capacity(ring.len() + 1);
            out.push(halves[1].clone());
            out.extend(ring[k + 1..].iter().cloned());
            out.extend(ring[..k].iter().cloned());
            out.push(halves[0].clone());
            Ok((out, vec![(old.node(), vec![head, tail])]))
        }
    }
}

/// A sphere's cap bounded by one wrapping ring, given from a vertex the
/// seam may start at: a pole vertex inside it, a degenerate edge there, and
/// a seam down to the ring.
fn cap(
    model: &mut Model,
    face: &Shape,
    surface: &SurfaceGeometry,
    ring: &[Shape],
    tol: Tolerances,
) -> OgeomResult<Option<Shape>> {
    let SurfaceGeometry::Sphere(_) = surface else {
        return Ok(None);
    };
    let half = core::f64::consts::FRAC_PI_2;
    // The pole the face covers: its mesh reaches that one. The chart does
    // not close, so asking the face itself of a point is unreliable; its
    // triangulation works from the edges and is not.
    let mesh = ogeom_mesh::triangulate(model, face, ogeom_mesh::Deflection::default(), tol)?;
    let reach = |pole: Point| {
        mesh.positions
            .iter()
            .map(|p| p.distance(pole))
            .fold(f64::INFINITY, f64::min)
    };
    let poles = [
        surface.point_at(0.0, half, tol)?,
        surface.point_at(0.0, -half, tol)?,
    ];
    let pole = if mesh.positions.is_empty() {
        None
    } else if reach(poles[0]) < reach(poles[1]) {
        Some(poles[0])
    } else {
        Some(poles[1])
    };
    let Some(pole) = pole else {
        return Ok(None);
    };
    let apex = make_vertex(model, pole).shape;
    let mut data = EdgeData::new_in(tol);
    data.degenerate = true;
    let degenerate = model.add_edge(data, &[apex.clone(), apex])?;
    Ok(Some(make_band_of_rings(
        model,
        surface,
        ring,
        &[degenerate],
        tol,
    )?))
}

/// A sphere's face whose boundary reaches a pole from one column and leaves
/// it on another: a degenerate edge along the pole's row between them.
fn pole_gap(
    model: &mut Model,
    surface_id: ogeom_topo::SurfaceId,
    surface: &SurfaceGeometry,
    ring: &[Shape],
    walk: &Walk,
    tol: Tolerances,
) -> OgeomResult<Option<Shape>> {
    let SurfaceGeometry::Sphere(_) = surface else {
        return Ok(None);
    };
    let half = core::f64::consts::FRAC_PI_2;
    let n = ring.len();
    let mut edges = Vec::with_capacity(n + 1);
    let mut inserted = false;
    for (k, occurrence) in ring.iter().enumerate() {
        edges.push(occurrence.clone());
        let end = *walk.samples[k].last().unwrap_or(&walk.samples[k][0]);
        let next = walk.samples[(k + 1) % n][0];
        // The walk moved each piece to continue the last, so a piece
        // leaving the pole on another column shows as a jump along the row.
        // The ring does not go round, so it closes where it started.
        let gap = next.x - end.x;
        if (end.y.abs() - half).abs() > 1e-9 || gap.abs() <= 1e-9 * walk.span {
            continue;
        }
        let Some((_, vertex)) = ogeom_algo::edge_vertices(model, occurrence)? else {
            return Ok(None);
        };
        let mut data = EdgeData::new_in(tol);
        data.degenerate = true;
        let degenerate = model.add_edge(data, &[vertex.clone(), vertex])?;
        // The pole's pcurve joins the stored pieces where they stand.
        let stored_end = stored_end(model, surface_id, occurrence, tol)?;
        let Some(stored_end) = stored_end else {
            return Ok(None);
        };
        let pcurve: ogeom_geom::PlanarCurve = ogeom_geom::Line2d::over(
            Axis2::new(
                stored_end,
                Direction2::new(Vector2::new(gap.signum(), 0.0), tol)?,
            ),
            0.0,
            gap.abs(),
        )?
        .into();
        ogeom_algo::attach_pcurve(
            model,
            &degenerate,
            pcurve,
            surface_id,
            Location::identity(),
            (0.0, gap.abs()),
        )?;
        edges.push(degenerate);
        inserted = true;
    }
    if !inserted {
        return Ok(None);
    }
    // Which way the closed loop goes round the chart, read on the pcurves
    // as stored, where the pole's edges join them: clockwise, the face
    // faces against the surface.
    let mut area = 0.0;
    let stored: Vec<Point2> = walk
        .samples
        .iter()
        .zip(&walk.shifts)
        .flat_map(|(piece, shift)| piece.iter().map(move |p| Point2::new(p.x - shift, p.y)))
        .collect();
    for (k, p) in stored.iter().enumerate() {
        let q = stored[(k + 1) % stored.len()];
        area += p.x * q.y - q.x * p.y;
    }
    let wire = make_wire(model, &edges, tol)?.shape;
    let face = make_face_on(model, surface_id, &[wire], tol)?.shape;
    Ok(Some(if area < 0.0 { face.reversed() } else { face }))
}

/// What [`meridian_poles`] rebuilt: the face, and each split edge's pieces in
/// its stored direction.
type Halved = (Shape, Vec<(TShapeId, Vec<Shape>)>);

/// A sphere's face bounded by one ring where an edge on a great circle
/// through the poles passes a pole inside its range: such a circle has no
/// single chart image (its longitude jumps by half a turn at the pole), so
/// any stored pcurve for it is a fit that strays off the meridian. Each such
/// edge is split at the poles it passes into exact half meridians, and the
/// pole's row between two pieces gets a degenerate edge.
///
/// With `resolved`, `ring` holds pieces another face's repair split, which
/// take exact pcurves here; without it, the repair splits an edge or does
/// nothing. Each piece's column is the copy, a whole turn
/// apart, nearest the longitude of the face's middle (read on its mesh,
/// which works from the edges' 3D curves). The rebuilt face must mesh to the
/// old face's area, or the repair is refused.
fn meridian_poles(
    model: &mut Model,
    face: &Shape,
    (surface_id, surface): (ogeom_topo::SurfaceId, &SurfaceGeometry),
    ring: &[Shape],
    settled: &ogeom_core::FastSet<TShapeId>,
    resolved: bool,
    tol: Tolerances,
) -> OgeomResult<Option<Halved>> {
    let SurfaceGeometry::Sphere(sphere) = surface else {
        return Ok(None);
    };
    if !face.location().is_identity() {
        return Ok(None);
    }
    let sphere = sphere.sphere();
    let half = core::f64::consts::FRAC_PI_2;
    let turn = core::f64::consts::TAU;
    let poles = [
        surface.point_at(0.0, half, tol)?,
        surface.point_at(0.0, -half, tol)?,
    ];
    let has_pcurve = |model: &Model, e: &Shape| {
        model
            .node(e)
            .and_then(|n| n.data().as_edge())
            .and_then(|d| d.pcurve_for(surface_id, e.location()))
            .is_some()
    };
    let ring_vertices: Vec<Shape> = ring
        .iter()
        .filter_map(|e| ogeom_algo::edge_vertices(model, e).ok().flatten())
        .flat_map(|(a, b)| [a, b])
        .collect();
    let vertex_at = |model: &Model, p: Point| {
        ring_vertices.iter().find(|v| {
            model
                .node(v)
                .and_then(|n| n.data().as_vertex())
                .is_some_and(|d| d.point.is_within(p, d.tolerance.get().max(tol.confusion())))
        })
    };

    // The ring with each pole-crossing meridian edge split at its poles.
    let mut pieces: Vec<Shape> = Vec::with_capacity(ring.len() + 2);
    let mut added: Vec<(TShapeId, Vec<Shape>)> = Vec::new();
    let mut fresh: Vec<Shape> = Vec::new();
    for occurrence in ring {
        let Some(data) = model.node(occurrence).and_then(|n| n.data().as_edge()) else {
            return Ok(None);
        };
        if data.degenerate {
            pieces.push(occurrence.clone());
            continue;
        }
        // Pieces are built on the curve as stored, so only an edge placed
        // where its curve lies is split.
        let Some(EdgeRepr::Curve3d {
            curve,
            range,
            location,
        }) = data.curve3d()
        else {
            return Ok(None);
        };
        if !location.is_identity() || !occurrence.location().is_identity() {
            return Ok(None);
        }
        let (curve_id, range) = (*curve, *range);
        let Some(Curve::Circle(circle)) = model.geometry().curve(curve_id).cloned() else {
            if !has_pcurve(model, occurrence) {
                return Ok(None);
            }
            pieces.push(occurrence.clone());
            continue;
        };
        let c = circle.circle();
        let great = c.centre().distance(sphere.centre()) <= tol.confusion()
            && (c.radius() - sphere.radius()).abs() <= tol.confusion();
        // The circle's parameters strictly inside the range where it passes
        // a pole.
        let mut cuts: Vec<(f64, Point)> = Vec::new();
        if great {
            let margin = 1e-9 * (range.1 - range.0).abs().max(1.0);
            for pole in poles {
                let Some(base) = circle_parameter(&Curve::Circle(circle), pole) else {
                    continue;
                };
                for t0 in [base, -base] {
                    let first = t0 + ((range.0 - t0) / turn).ceil() * turn;
                    let mut t = first;
                    while t < range.1 - margin {
                        if t > range.0 + margin
                            && circle.point_at(t, tol)?.is_within(pole, tol.confusion())
                            && !cuts.iter().any(|(s, _)| (s - t).abs() <= margin)
                        {
                            cuts.push((t, pole));
                        }
                        t += turn;
                    }
                }
            }
        }
        if cuts.is_empty() {
            if !has_pcurve(model, occurrence) {
                fresh.push(occurrence.clone());
            }
            pieces.push(occurrence.clone());
            continue;
        }
        if settled.contains(&occurrence.node()) {
            return Ok(None);
        }
        cuts.sort_by(|a, b| a.0.total_cmp(&b.0));
        let bounds = model.children_of(occurrence)?;
        let (Some(first), Some(last)) = (bounds.first().cloned(), bounds.last().cloned()) else {
            return Ok(None);
        };
        let mut split = Vec::with_capacity(cuts.len() + 1);
        let (mut from, mut at) = (first, range.0);
        for (t, pole) in cuts {
            let vertex = match vertex_at(model, pole) {
                Some(v) => v.clone(),
                None => make_vertex(model, pole).shape,
            };
            let edge =
                make_edge_between(model, Curve::Circle(circle), (at, t), &from, &vertex, tol)?
                    .shape;
            split.push(edge);
            (from, at) = (vertex, t);
        }
        let edge = make_edge_between(
            model,
            Curve::Circle(circle),
            (at, range.1),
            &from,
            &last,
            tol,
        )?
        .shape;
        split.push(edge);
        fresh.extend(split.iter().cloned());
        if occurrence.orientation() == ogeom_topo::Orientation::Reversed {
            pieces.extend(split.iter().rev().map(Shape::reversed));
        } else {
            pieces.extend(split.iter().cloned());
        }
        added.push((occurrence.node(), split));
    }
    if fresh.is_empty() || (!resolved && added.is_empty()) {
        return Ok(None);
    }

    // The longitude of the face's middle, from its mesh.
    let old_mesh = ogeom_mesh::triangulate(model, face, ogeom_mesh::Deflection::default(), tol)?;
    let mut middle = ogeom_math::Vector::new(0.0, 0.0, 0.0);
    for p in &old_mesh.positions {
        if let Ok(d) = (*p - sphere.centre()).normalized(tol) {
            middle += d;
        }
    }
    let local = sphere.frame().to_local(sphere.centre() + middle);
    if local.x.hypot(local.y) <= 1e-6 * middle.magnitude().max(1.0) {
        return Ok(None);
    }
    let centre_u = local.y.atan2(local.x);
    for edge in &fresh {
        let Some(EdgeRepr::Curve3d { curve, range, .. }) = model
            .node(edge)
            .and_then(|n| n.data().as_edge())
            .and_then(|d| d.curve3d())
            .cloned()
        else {
            return Ok(None);
        };
        let Some(geometry) = model.geometry().curve(curve).cloned() else {
            return Ok(None);
        };
        let Some(pcurve) = ogeom_intersect::exact_pcurve_over(&geometry, range, surface, tol)
        else {
            return Ok(None);
        };
        // A meridian's column moved by whole turns to the copy nearest the
        // face's middle; a parallel spans the whole row and stays.
        let pcurve = match &pcurve {
            ogeom_geom::PlanarCurve::Line(l) if l.axis().direction.vector().x.abs() <= 1e-12 => {
                let at = l.axis().location;
                let shift = ((centre_u - at.x) / turn).round() * turn;
                ogeom_geom::Line2d::over(
                    Axis2::new(Point2::new(at.x + shift, at.y), l.axis().direction),
                    l.domain().0,
                    l.domain().1,
                )?
                .into()
            }
            _ => pcurve,
        };
        ogeom_algo::attach_pcurve(model, edge, pcurve, surface_id, Location::identity(), range)?;
    }

    // Each piece's stored ends; where two pieces meet on a pole's row at
    // different columns, a degenerate edge along the row joins them.
    let mut ends: Vec<(Point2, Point2)> = Vec::with_capacity(pieces.len());
    let mut samples: Vec<Point2> = Vec::new();
    for piece in &pieces {
        let Some(EdgeRepr::PCurve { curve, range, .. }) = model
            .node(piece)
            .and_then(|n| n.data().as_edge())
            .and_then(|d| d.pcurve_for(surface_id, piece.location()))
            .cloned()
        else {
            return Ok(None);
        };
        let Some(pcurve) = model.geometry().pcurve(curve).cloned() else {
            return Ok(None);
        };
        let reversed = piece.orientation() == ogeom_topo::Orientation::Reversed;
        const SAMPLES: u32 = 16;
        let mut run = Vec::with_capacity(SAMPLES as usize + 1);
        for k in 0..=SAMPLES {
            let f = f64::from(k) / f64::from(SAMPLES);
            let t = if reversed {
                range.1 - (range.1 - range.0) * f
            } else {
                range.0 + (range.1 - range.0) * f
            };
            run.push(pcurve.point_at(t, tol)?);
        }
        ends.push((run[0], run[run.len() - 1]));
        samples.extend(run);
    }
    let n = pieces.len();
    let joint = tol.parametric().max(1e-9);
    let mut edges = Vec::with_capacity(n + 2);
    for k in 0..n {
        edges.push(pieces[k].clone());
        let (end, next) = (ends[k].1, ends[(k + 1) % n].0);
        if end.distance(next) <= joint {
            continue;
        }
        if (end.y - next.y).abs() > joint || (end.y.abs() - half).abs() > joint {
            return Ok(None);
        }
        let Some((_, vertex)) = ogeom_algo::edge_vertices(model, &pieces[k])? else {
            return Ok(None);
        };
        let gap = next.x - end.x;
        let mut data = EdgeData::new_in(tol);
        data.degenerate = true;
        let degenerate = model.add_edge(data, &[vertex.clone(), vertex])?;
        let pcurve: ogeom_geom::PlanarCurve = ogeom_geom::Line2d::over(
            Axis2::new(end, Direction2::new(Vector2::new(gap.signum(), 0.0), tol)?),
            0.0,
            gap.abs(),
        )?
        .into();
        ogeom_algo::attach_pcurve(
            model,
            &degenerate,
            pcurve,
            surface_id,
            Location::identity(),
            (0.0, gap.abs()),
        )?;
        edges.push(degenerate);
    }
    // Clockwise in the chart, the face faces against the surface, as for a
    // pole gap.
    let mut area = 0.0;
    for (k, p) in samples.iter().enumerate() {
        let q = samples[(k + 1) % samples.len()];
        area += p.x * q.y - q.x * p.y;
    }
    let wire = make_wire(model, &edges, tol)?.shape;
    let rebuilt = make_face_on(model, surface_id, &[wire], tol)?.shape;
    let rebuilt = if area < 0.0 {
        rebuilt.reversed()
    } else {
        rebuilt
    };
    let new_mesh =
        ogeom_mesh::triangulate(model, &rebuilt, ogeom_mesh::Deflection::default(), tol)?;
    let (before, after) = (old_mesh.area(), new_mesh.area());
    if (before - after).abs() > 1e-2 * before.max(after) {
        return Ok(None);
    }
    Ok(Some((rebuilt, added)))
}

/// Where an occurrence's stored pcurve ends, as stored.
fn stored_end(
    model: &Model,
    surface_id: ogeom_topo::SurfaceId,
    occurrence: &Shape,
    tol: Tolerances,
) -> OgeomResult<Option<Point2>> {
    let Some(EdgeRepr::PCurve { curve, range, .. }) = model
        .node(occurrence)
        .and_then(|n| n.data().as_edge())
        .and_then(|d| d.pcurve_for(surface_id, occurrence.location()))
    else {
        return Ok(None);
    };
    let Some(pcurve) = model.geometry().pcurve(*curve) else {
        return Ok(None);
    };
    let t = if occurrence.orientation() == ogeom_topo::Orientation::Reversed {
        range.0
    } else {
        range.1
    };
    Ok(Some(pcurve.point_at(t, tol)?))
}

/// Rebuild a face around replaced edges, each by the edges it became (in
/// its stored direction), pcurves on the face's surface found in closed
/// form for the new ones.
fn rebuild_with(
    model: &mut Model,
    face: &Shape,
    substitution: &FastMap<TShapeId, Vec<Shape>>,
    tol: Tolerances,
) -> OgeomResult<Shape> {
    let Some(NodeData::Face(data)) = model.node(face).map(|n| n.data()) else {
        ogeom_bail!(Dangling, "face is not in this model");
    };
    let surface_id = data.surface;
    let Some(surface) = model.geometry().surface(surface_id).cloned() else {
        ogeom_bail!(Dangling, "face refers to a surface not in this model");
    };
    let mut wires = Vec::new();
    let mut replaced = Vec::new();
    // The wires as the face stores them: the caller turns the rebuilt face
    // as the old one was turned.
    for wire in model.ordered_children_of(&face.oriented(ogeom_topo::Orientation::Forward))? {
        let mut edges = Vec::new();
        for edge in model.ordered_children_of(&wire)? {
            match substitution.get(&edge.node()) {
                Some(new_edges) => {
                    replaced.extend(new_edges.iter().cloned());
                    if edge.orientation() == ogeom_topo::Orientation::Reversed {
                        edges.extend(new_edges.iter().rev().map(Shape::reversed));
                    } else {
                        edges.extend(new_edges.iter().cloned());
                    }
                }
                None => edges.push(edge),
            }
        }
        wires.push(make_wire(model, &edges, tol)?.shape);
    }
    attach_face_pcurves(model, &surface, surface_id, &replaced, tol)?;
    Ok(make_face_on(model, surface_id, &wires, tol)?.shape)
}
