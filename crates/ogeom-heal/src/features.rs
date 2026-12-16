//! Features found by their size: the rounds, chamfers and holes a caller
//! simplifying a part for meshing or analysis wants gone, as face sets
//! for the boolean crate's `remove_faces` to take.
//!
//! Each finder reads the solid and changes nothing. A feature is found
//! from its faces' exact surfaces and how they meet their neighbours:
//!
//! - a round is a cylinder, torus or sphere face, its radius (a torus's
//!   tube) at most the bound, or a face on a free-form surface curved
//!   everywhere across it no flatter than the bound, that meets two or
//!   more other faces tangent; rounds meeting each other tangent are
//!   one feature;
//! - a chamfer is a plane or cone face that meets two other faces along
//!   its rails at an angle between tangent and square, its width between
//!   them at most the bound;
//! - a hole or a boss is the ring of coaxial cylinder and cone faces that
//!   one face holds as an inner loop, its diameter at most the bound, with
//!   any face that only those walls bound (a floor, or a boss's top);
//! - a slot or keyway is two parallel planar walls facing each other across
//!   empty space no wider than the bound, with the faces joining them (a
//!   floor, flat or round ends), the whole set meeting the rest of the
//!   solid only along convex edges;
//! - a loop feature (a pocket, cut-out, hole or pad of any outline) is the
//!   faces reached from a hole in a face, never entering a face across one
//!   of its own holes, held by one face or meeting every face holding it
//!   on an outside corner; its size is its tight box's diagonal.

use ogeom_core::{FastMap, OgeomResult, Tolerances, ogeom_bail};
use ogeom_geom::{Curve, Curve3d as _, Surface as _, SurfaceGeometry, Transformable as _};
use ogeom_math::{Axis, Point, Vector};
use ogeom_topo::{
    EdgeRepr, Filter, Model, NodeData, Orientation, SameKey, Shape, ShapeType, explore,
};

/// A feature found on a solid: its faces, as the solid holds them, and
/// its size.
#[derive(Debug, Clone)]
pub struct FoundFeature {
    /// The feature's faces, in the order the solid lists them.
    pub faces: Vec<Shape>,
    /// A round's largest radius, a chamfer's width, a hole's or boss's
    /// largest diameter, a slot's width, or a loop feature's tight box's
    /// diagonal.
    pub size: f64,
}

/// How far apart, in radians, two faces' normals may stand along an edge
/// that still meets them tangent: a tenth of a degree, far above what an
/// exact tangent junction parts by and far below any modelled crease.
const TANGENT: f64 = core::f64::consts::PI / 1800.0;

/// Interior samples read along an edge.
const SAMPLES: u32 = 7;

/// The rounds of `solid` whose radius is at most `max_radius`, each a
/// tangent chain of round faces.
///
/// A round face is a cylinder, a torus or a sphere face that meets at
/// least two other faces tangent along an edge; its radius is the
/// cylinder's or sphere's, or the torus's tube. A face on a free-form
/// surface (a spline patch, a surface of revolution or extrusion of a
/// curve, an offset), as a variable round or an imported blend is, is a
/// round face the same way where its radius of curvature (the inverse of
/// the larger principal curvature's size) is at most the bound everywhere
/// on it: read at every vertex and every triangle's middle of the face's
/// mesh, and refined about the largest, which is its radius. A face flat
/// anywhere (a lid flat in the middle and turning down into its walls)
/// is no round, nor is a face whose curvature cannot be read somewhere on
/// it (a patch with a degenerate corner, where it has no normal). Round
/// faces meeting each other tangent are one round. A hole's wall meets its
/// rims square, and is no round.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if
/// `max_radius` is not a positive length or `solid` holds no face.
pub fn find_rounds(
    model: &Model,
    solid: &Shape,
    max_radius: f64,
    tol: Tolerances,
) -> OgeomResult<Vec<FoundFeature>> {
    bound(max_radius, "round radius")?;
    let faces = Faces::of(model, solid, tol)?;
    let mut round: Vec<Option<f64>> = Vec::with_capacity(faces.len());
    for k in 0..faces.len() {
        let radius = match faces.basis(k) {
            Some(SurfaceGeometry::Cylinder(c)) => Some(c.cylinder().radius()),
            Some(SurfaceGeometry::Sphere(s)) => Some(s.sphere().radius()),
            Some(SurfaceGeometry::Torus(t)) => Some(t.torus().minor_radius()),
            Some(SurfaceGeometry::Plane(_) | SurfaceGeometry::Cone(_)) | None => None,
            Some(_) => faces.curvature_radius(k, max_radius + tol.confusion())?,
        };
        let held = match radius {
            Some(r) if r <= max_radius + tol.confusion() => {
                let mut tangent = Vec::new();
                for (edge, other) in faces.across(k) {
                    if !tangent.contains(&other) && faces.meet(edge, k, other)? == Meeting::Tangent
                    {
                        tangent.push(other);
                    }
                }
                (tangent.len() >= 2).then_some(r)
            }
            _ => None,
        };
        round.push(held);
    }
    let mut found = Vec::new();
    let mut taken = vec![false; faces.len()];
    for seed in 0..faces.len() {
        if taken[seed] || round[seed].is_none() {
            continue;
        }
        taken[seed] = true;
        let mut chain = vec![seed];
        let mut next = 0;
        while next < chain.len() {
            let k = chain[next];
            next += 1;
            for (edge, other) in faces.across(k) {
                if taken[other] || round[other].is_none() {
                    continue;
                }
                if faces.meet(edge, k, other)? == Meeting::Tangent {
                    taken[other] = true;
                    chain.push(other);
                }
            }
        }
        chain.sort_unstable();
        let size = chain.iter().filter_map(|&k| round[k]).fold(0.0, f64::max);
        found.push(faces.feature(&chain, size));
    }
    Ok(found)
}

/// The chamfers of `solid` no wider than `max_width`.
///
/// A chamfer face is a plane or a cone face with two rails: edges along
/// which it meets another face at an angle between tangent and square,
/// leaning out from both. Its width is the farthest a point of one rail
/// stands from the other. Every other edge of the face (its ends) may meet
/// its neighbour at any angle. A thin wall's side meets both its
/// neighbours square, and is no chamfer.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if
/// `max_width` is not a positive length or `solid` holds no face.
pub fn find_chamfers(
    model: &Model,
    solid: &Shape,
    max_width: f64,
    tol: Tolerances,
) -> OgeomResult<Vec<FoundFeature>> {
    bound(max_width, "chamfer width")?;
    let faces = Faces::of(model, solid, tol)?;
    let mut found = Vec::new();
    for k in 0..faces.len() {
        if !matches!(
            faces.basis(k),
            Some(SurfaceGeometry::Plane(_) | SurfaceGeometry::Cone(_))
        ) {
            continue;
        }
        let mut rails = Vec::new();
        for (edge, other) in faces.across(k) {
            if faces.meet(edge, k, other)? == Meeting::Oblique {
                rails.push(edge);
            }
        }
        let [a, b] = rails[..] else {
            continue;
        };
        let width = faces.gap(a, b)?.max(faces.gap(b, a)?);
        if width <= max_width + tol.confusion() {
            found.push(faces.feature(&[k], width));
        }
    }
    Ok(found)
}

/// The holes and bosses of `solid` no wider than `max_diameter`.
///
/// A hole or a boss starts at an inner loop of a face, every face across
/// whose edges is a cylinder or a cone about one axis. Its walls are
/// those faces and every such face about the same axis reached from them,
/// its radius never more than half the bound; with them come the faces
/// that only the walls bound, a blind hole's floor or a boss's top. A
/// through hole is found once, from either end.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if
/// `max_diameter` is not a positive length or `solid` holds no face.
pub fn find_holes(
    model: &Model,
    solid: &Shape,
    max_diameter: f64,
    tol: Tolerances,
) -> OgeomResult<Vec<FoundFeature>> {
    bound(max_diameter, "hole diameter")?;
    let faces = Faces::of(model, solid, tol)?;
    let mut found: Vec<FoundFeature> = Vec::new();
    let mut claimed = vec![false; faces.len()];
    for k in 0..faces.len() {
        for wire in &hole_wires(model, &faces.unique[k], tol)? {
            let mut ring = Vec::new();
            for edge in explore(model, wire, Filter::OfType(ShapeType::Edge))? {
                if let Some(other) = faces.other(&edge, k)
                    && !ring.contains(&other)
                {
                    ring.push(other);
                }
            }
            let Some(axis) = ring.first().and_then(|&w| faces.axis(w)) else {
                continue;
            };
            if ring
                .iter()
                .any(|&w| claimed[w] || !faces.about(w, axis, tol))
            {
                continue;
            }
            // The walls: the ring, and every face about the axis reached
            // from it other than the face holding the loop.
            let mut walls = ring;
            let mut next = 0;
            while next < walls.len() {
                let w = walls[next];
                next += 1;
                for (_, other) in faces.across(w) {
                    if other != k && !walls.contains(&other) && faces.about(other, axis, tol) {
                        walls.push(other);
                    }
                }
            }
            let mut radius: f64 = 0.0;
            for &w in &walls {
                radius = radius.max(faces.reach(w, axis)?);
            }
            if 2.0 * radius > max_diameter + tol.confusion() {
                continue;
            }
            // The faces only the walls bound.
            let mut members = walls.clone();
            for &w in &walls {
                for (_, other) in faces.across(w) {
                    if other == k || members.contains(&other) {
                        continue;
                    }
                    if faces
                        .across(other)
                        .all(|(_, o)| o == other || walls.contains(&o))
                    {
                        members.push(other);
                    }
                }
            }
            for &m in &members {
                claimed[m] = true;
            }
            members.sort_unstable();
            found.push(faces.feature(&members, 2.0 * radius));
        }
    }
    Ok(found)
}

/// The slots and keyways of `solid` no wider than `max_width`.
///
/// A slot's walls are two planar faces whose outward normals are opposite
/// and point at each other, so that empty space lies between them; its
/// width is the distance between their planes. The faces joining the walls
/// (every face that shares an edge with both) are its floor and closed
/// ends, and there must be at least one:
///
/// - a plane square to the walls, meeting both on an inside corner: a flat
///   floor or a flat end;
/// - a cylinder whose axis is square to the walls' normal, of radius half
///   the width and its axis midway between them: a round end, tangent to
///   both walls, as a milled keyway or a racetrack slot has;
/// - a cylinder whose axis is square to the walls' normal, meeting both on
///   an inside corner: a keyway's floor on a round.
///
/// An end where the slot runs out of the part is open, and a slot through
/// a plate has no floor. Every edge between the slot's faces and the rest
/// of the solid must be convex: the slot's mouth on the face it is cut
/// into, and the rim of an open end. A step has one wall, and a dovetail's
/// walls are not parallel; neither is a slot. A floor split into several
/// faces on one plane (as a fuse of cutters can leave it) is not read as
/// one, and such a slot is not found. Candidates are taken narrowest
/// first, and a face found in one slot is not used in another, so a
/// pocket square in plan is found once.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if
/// `max_width` is not a positive length or `solid` holds no face.
pub fn find_slots(
    model: &Model,
    solid: &Shape,
    max_width: f64,
    tol: Tolerances,
) -> OgeomResult<Vec<FoundFeature>> {
    bound(max_width, "slot width")?;
    let faces = Faces::of(model, solid, tol)?;
    let square = TANGENT.sin();
    let planes: Vec<(usize, Point, Vector)> = (0..faces.len())
        .filter_map(|k| match faces.basis(k)? {
            SurfaceGeometry::Plane(_) => Some(k),
            _ => None,
        })
        .map(|k| faces.flat(k).map(|f| f.map(|(p, n)| (k, p, n))))
        .collect::<OgeomResult<Vec<_>>>()?
        .into_iter()
        .flatten()
        .collect();
    let mut candidates: Vec<(f64, Vec<usize>)> = Vec::new();
    for (i, &(a, pa, na)) in planes.iter().enumerate() {
        for &(b, pb, nb) in &planes[i + 1..] {
            if na.dot(nb) > -TANGENT.cos() {
                continue;
            }
            let width = (pb - pa).dot(na);
            if width <= tol.confusion() || width > max_width + tol.confusion() {
                continue;
            }
            // The faces beside both walls that join them; any other beside
            // both (the face the slot is cut into, round its mouth, or a
            // face wrapped round an open end) is outside the slot, and
            // must meet it convex.
            let mut joining: Vec<usize> = Vec::new();
            for (_, o) in faces.across(a) {
                if o != b
                    && !joining.contains(&o)
                    && faces.across(b).any(|(_, x)| x == o)
                    && faces.joins(o, (a, b), (pa, na), width, square)?
                {
                    joining.push(o);
                }
            }
            if joining.is_empty() {
                continue;
            }
            let mut members = vec![a, b];
            members.extend(&joining);
            let mut outside_convex = true;
            for &m in &members {
                for (edge, other) in faces.across(m) {
                    if !members.contains(&other) {
                        outside_convex &= faces.convex(edge, m, other)? == Some(true);
                    }
                }
            }
            if outside_convex {
                members.sort_unstable();
                candidates.push((width, members));
            }
        }
    }
    candidates.sort_by(|x, y| x.0.total_cmp(&y.0));
    let mut claimed = vec![false; faces.len()];
    let mut found = Vec::new();
    for (width, members) in candidates {
        if members.iter().any(|&m| claimed[m]) {
            continue;
        }
        for &m in &members {
            claimed[m] = true;
        }
        found.push(faces.feature(&members, width));
    }
    Ok(found)
}

/// The features of `solid` held by a face's inner loops, of any shape,
/// whose size is at most `max_size`: pockets, cut-outs and holes of any
/// outline, and pads and bosses standing on a face, whatever surfaces
/// their walls lie on.
///
/// A feature starts at a hole in a face, with the faces across the hole's
/// edges, and takes in every face reached from those across an edge. A
/// face is never entered across one of its own holes' edges: it holds the
/// feature too, as the far face of a through hole does. So every edge
/// between a feature and the rest of the solid lies on a hole of a face
/// that holds it. A hole is a wire of the face that closes in its chart
/// without winding round it and is not the face's outer boundary: the
/// rims of a band round a drum, which wind round its chart, hold nothing.
///
/// A feature held by one face (a pocket, a blind hole, a pad, a boss) is
/// found, and so is one held by several faces where it meets every one of
/// them on an outside corner (a hole through a plate, or through a block
/// from one side to another). One held by several faces and meeting any
/// on an inside corner (a post or hub standing between two faces) is not
/// found: taking its faces out would have both faces grow over its foot,
/// leaving the solid in two, or crossing whatever passes through the post.
///
/// A feature is not found where its faces reach the face it started
/// from, or hold an edge with more than two faces. A cut whose rim stands
/// in a face's outer wire (open at an edge of the face, or running across
/// a closed face's seam) is held by no hole and is not found here.
///
/// A feature's size is the diagonal of its faces' tight box: no two of
/// its points stand farther apart, so a feature found is no larger than
/// the bound. It is not the feature's diameter, and reads larger than it
/// for a feature at an angle to the axes. A feature with a face that
/// cannot be bounded is not found. A feature reached from several holes
/// (a through hole, from either end) is found once; one held inside
/// another (a hole in a pad's top) is found on its own and among the
/// faces of the larger one too.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if
/// `max_size` is not a positive length, `solid` holds no face, or an edge
/// of it bounds one face only (an open shell, which holds no feature).
pub fn find_loop_features(
    model: &Model,
    solid: &Shape,
    max_size: f64,
    tol: Tolerances,
) -> OgeomResult<Vec<FoundFeature>> {
    bound(max_size, "feature size")?;
    let faces = Faces::of(model, solid, tol)?;
    if faces.open {
        ogeom_bail!(
            Construction,
            "an edge of the shape bounds one face only: an open shell holds no feature"
        );
    }
    // Each face's holes, and their edges.
    let mut holes: Vec<Vec<Shape>> = Vec::with_capacity(faces.len());
    let mut hole_edges: Vec<ogeom_core::FastSet<SameKey>> = Vec::with_capacity(faces.len());
    for face in &faces.unique {
        let wires = hole_wires(model, face, tol)?;
        let mut edges = ogeom_core::FastSet::default();
        for wire in &wires {
            for edge in explore(model, wire, Filter::OfType(ShapeType::Edge))? {
                edges.insert(SameKey(edge));
            }
        }
        holes.push(wires);
        hole_edges.push(edges);
    }
    let on_hole = |k: usize, edge: &Shape| hole_edges[k].contains(&SameKey(edge.clone()));
    // Each face's tight box, read once and only for a feature that needs it.
    let mut boxes: Vec<Option<Option<ogeom_math::Aabb>>> = vec![None; faces.len()];
    let mut found: Vec<FoundFeature> = Vec::new();
    let mut seen: ogeom_core::FastSet<Vec<usize>> = ogeom_core::FastSet::default();
    for (k, own) in holes.iter().enumerate() {
        for wire in own {
            let mut members: Vec<usize> = Vec::new();
            let mut taken: ogeom_core::FastSet<usize> = ogeom_core::FastSet::default();
            for edge in explore(model, wire, Filter::OfType(ShapeType::Edge))? {
                if let Some(other) = faces.other(&edge, k)
                    && taken.insert(other)
                {
                    members.push(other);
                }
            }
            if members.is_empty() {
                continue;
            }
            let mut next = 0;
            let mut held = true;
            while held && next < members.len() {
                let m = members[next];
                next += 1;
                held &= !faces.crowded[m];
                for (edge, other) in faces.across(m) {
                    if !taken.contains(&other) && !on_hole(other, edge) {
                        taken.insert(other);
                        members.push(other);
                    }
                }
            }
            if !held || taken.contains(&k) {
                continue;
            }
            members.sort_unstable();
            if !seen.insert(members.clone()) {
                continue;
            }
            if !faces.removable(&members, &taken)? {
                continue;
            }
            let mut extent: Option<ogeom_math::Aabb> = None;
            let mut bounded = true;
            for &m in &members {
                let own = *boxes[m].get_or_insert_with(|| {
                    ogeom_algo::tight_bounds(model, &faces.unique[m], tol).ok()
                });
                let Some(own) = own else {
                    bounded = false;
                    break;
                };
                let union = extent.map_or(own, |e| e.union(&own));
                extent = Some(union);
                if union.diagonal() > max_size + tol.confusion() {
                    bounded = false;
                    break;
                }
            }
            if let (true, Some(extent)) = (bounded, extent) {
                found.push(faces.feature(&members, extent.diagonal()));
            }
        }
    }
    Ok(found)
}

/// The wires of `face` that bound holes in it: of its wires that close in
/// its chart without winding round it, every one but the one enclosing the
/// most of the chart, its outer boundary. Where some wire winds round a
/// closed direction of the chart (a band's two rims), the winding wires
/// are the outer boundary together and every other wire is a hole. A face
/// with a wire whose trace cannot be read has none.
fn hole_wires(model: &Model, face: &Shape, tol: Tolerances) -> OgeomResult<Vec<Shape>> {
    let wires = model.children_of(face)?;
    if wires.len() < 2 {
        return Ok(Vec::new());
    }
    let Some(NodeData::Face(data)) = model.node(face).map(|n| n.data()) else {
        return Ok(Vec::new());
    };
    let Some(surface) = model.geometry().surface(data.surface) else {
        return Ok(Vec::new());
    };
    let ((u0, u1), (v0, v1)) = surface.domain();
    let period = (
        if surface.is_periodic_u() || surface.is_closed_u(tol) {
            u1 - u0
        } else {
            0.0
        },
        if surface.is_periodic_v() || surface.is_closed_v(tol) {
            v1 - v0
        } else {
            0.0
        },
    );
    let mut closed: Vec<(Shape, f64)> = Vec::new();
    let mut winds = false;
    for wire in wires {
        let Some(trace) = wire_trace(model, &wire, data.surface, period, tol)? else {
            return Ok(Vec::new());
        };
        let (Some(first), Some(last)) = (trace.first(), trace.last()) else {
            return Ok(Vec::new());
        };
        let round = |d: f64, period: f64| period > 0.0 && d.abs() > period / 2.0;
        if round(last.x - first.x, period.0) || round(last.y - first.y, period.1) {
            winds = true;
        } else {
            closed.push((wire, enclosed(&trace)));
        }
    }
    if !winds
        && let Some(outer) = closed
            .iter()
            .enumerate()
            .max_by(|a, b| a.1.1.total_cmp(&b.1.1))
            .map(|(at, _)| at)
    {
        closed.remove(outer);
    }
    Ok(closed.into_iter().map(|(wire, _)| wire).collect())
}

/// Samples read along each edge of a wire's trace.
const TRACE: u32 = 16;

/// `wire`'s trace in the chart of `surface`, each edge's pcurve walked the
/// way the wire walks it and every sample moved by whole periods to stand
/// nearest the one before: the trace's two ends stand apart by the periods
/// it winds round. `None` where an edge has no pcurve there.
fn wire_trace(
    model: &Model,
    wire: &Shape,
    surface: ogeom_topo::SurfaceId,
    period: (f64, f64),
    tol: Tolerances,
) -> OgeomResult<Option<Vec<ogeom_math::Point2>>> {
    use ogeom_geom::Curve2d as _;
    let unwrap = |value: f64, near: f64, period: f64| {
        if period > 0.0 {
            value - ((value - near) / period).round() * period
        } else {
            value
        }
    };
    let mut trace: Vec<ogeom_math::Point2> = Vec::new();
    for edge in model.ordered_children_of(wire)? {
        let Some(NodeData::Edge(data)) = model.node(&edge).map(|n| n.data()) else {
            return Ok(None);
        };
        let (id, range) = match data.pcurve_for(surface, edge.location()) {
            Some(EdgeRepr::PCurve { curve, range, .. }) => (*curve, *range),
            Some(EdgeRepr::Seam { forward, range, .. }) => (*forward, *range),
            _ => return Ok(None),
        };
        let Some(pcurve) = model.geometry().pcurve(id) else {
            return Ok(None);
        };
        let (s, t) = if edge.orientation() == Orientation::Reversed {
            (range.1, range.0)
        } else {
            range
        };
        for step in 0..=TRACE {
            let mut p =
                pcurve.point_at((t - s).mul_add(f64::from(step) / f64::from(TRACE), s), tol)?;
            if let Some(last) = trace.last() {
                p.x = unwrap(p.x, last.x, period.0);
                p.y = unwrap(p.y, last.y, period.1);
            }
            trace.push(p);
        }
    }
    Ok(Some(trace))
}

/// The area a closed trace encloses, either way round.
fn enclosed(trace: &[ogeom_math::Point2]) -> f64 {
    let twice: f64 = trace
        .iter()
        .zip(trace.iter().cycle().skip(1))
        .map(|(a, b)| a.x.mul_add(b.y, -(b.x * a.y)))
        .sum();
    twice.abs() / 2.0
}

fn bound(value: f64, what: &str) -> OgeomResult<()> {
    if !(value.is_finite() && value > 0.0) {
        ogeom_bail!(Construction, "a {what} bound of {value} is not a length");
    }
    Ok(())
}

/// How two faces meet along an edge.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Meeting {
    /// Their normals agree all along.
    Tangent,
    /// They lean towards each other at less than a right angle somewhere
    /// and are never tangent nor square: the outward normals' dot product
    /// stays inside `(0, 1)`.
    Oblique,
    /// Any other way: square, reflex, or changing along the edge.
    Other,
}

/// A solid's faces, each once, with the edges each holds and the faces
/// across them.
struct Faces<'m> {
    model: &'m Model,
    tol: Tolerances,
    /// Each face once, as the solid holds it.
    unique: Vec<Shape>,
    /// Each face's surface, placed in the world.
    surfaces: Vec<Option<SurfaceGeometry>>,
    /// The edges of each face, each once, with the face across: `None`
    /// where the edge is the face's own seam or held by more than two.
    edges: Vec<Vec<(Shape, Option<usize>)>>,
    /// Whether each face holds an edge with more than two faces.
    crowded: Vec<bool>,
    /// Whether some edge, neither degenerate nor a face's own seam, bounds
    /// one face only.
    open: bool,
}

impl<'m> Faces<'m> {
    fn of(model: &'m Model, solid: &Shape, tol: Tolerances) -> OgeomResult<Self> {
        let mut index: FastMap<SameKey, usize> = FastMap::default();
        let mut unique = Vec::new();
        for face in explore(model, solid, Filter::OfType(ShapeType::Face))? {
            index.entry(SameKey(face.clone())).or_insert_with(|| {
                unique.push(face);
                unique.len() - 1
            });
        }
        if unique.is_empty() {
            ogeom_bail!(Construction, "the shape to search holds no face");
        }
        let mut holders: FastMap<SameKey, Vec<usize>> = FastMap::default();
        let mut own: Vec<Vec<Shape>> = Vec::with_capacity(unique.len());
        // The edges a face holds twice: its seams.
        let mut seams: ogeom_core::FastSet<SameKey> = ogeom_core::FastSet::default();
        for (k, face) in unique.iter().enumerate() {
            let mut edges: Vec<Shape> = Vec::new();
            for edge in explore(model, face, Filter::OfType(ShapeType::Edge))? {
                let held = holders.entry(SameKey(edge.clone())).or_default();
                if !held.contains(&k) {
                    held.push(k);
                }
                if edges.iter().any(|e| e.is_same(&edge)) {
                    seams.insert(SameKey(edge));
                } else {
                    edges.push(edge);
                }
            }
            own.push(edges);
        }
        let mut open = false;
        for (key, held) in &holders {
            if held.len() == 1 && !seams.contains(key) {
                let degenerate = model
                    .node(&key.0)
                    .and_then(|n| n.data().as_edge())
                    .is_some_and(|d| d.degenerate);
                open |= !degenerate;
            }
        }
        let crowded = own
            .iter()
            .map(|list| {
                list.iter().any(|e| {
                    holders
                        .get(&SameKey(e.clone()))
                        .is_some_and(|h| h.len() > 2)
                })
            })
            .collect();
        let edges = own
            .into_iter()
            .enumerate()
            .map(|(k, list)| {
                list.into_iter()
                    .map(|e| {
                        let across = match holders.get(&SameKey(e.clone())).map(Vec::as_slice) {
                            Some(&[a, b]) => Some(if a == k { b } else { a }),
                            _ => None,
                        };
                        (e, across)
                    })
                    .collect()
            })
            .collect();
        let mut surfaces = Vec::with_capacity(unique.len());
        for face in &unique {
            surfaces.push(placed_surface(model, face, tol)?);
        }
        Ok(Self {
            model,
            tol,
            unique,
            surfaces,
            edges,
            crowded,
            open,
        })
    }

    const fn len(&self) -> usize {
        self.unique.len()
    }

    /// Whether taking faces `members` (the set `taken`) out leaves the
    /// faces holding them whole: where one face holds them, or where they
    /// meet every face holding them on an outside corner. Faces holding a
    /// post between them, on its inside corners, would grow over its foot
    /// from both sides.
    fn removable(
        &self,
        members: &[usize],
        taken: &ogeom_core::FastSet<usize>,
    ) -> OgeomResult<bool> {
        let mut holders: ogeom_core::FastSet<usize> = ogeom_core::FastSet::default();
        let mut rims: Vec<(&Shape, usize, usize)> = Vec::new();
        for &m in members {
            for (edge, other) in self.across(m) {
                if !taken.contains(&other) {
                    holders.insert(other);
                    rims.push((edge, other, m));
                }
            }
        }
        if holders.len() <= 1 {
            return Ok(true);
        }
        for (edge, holder, m) in rims {
            if self.convex(edge, holder, m)? != Some(true) {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// Face `k`'s surface with any trim taken off.
    fn basis(&self, k: usize) -> Option<&SurfaceGeometry> {
        let mut at = self.surfaces[k].as_ref()?;
        while let SurfaceGeometry::Trimmed(t) = at {
            at = t.basis();
        }
        Some(at)
    }

    /// Face `k`'s edges with another face across, and that face.
    fn across(&self, k: usize) -> impl Iterator<Item = (&Shape, usize)> {
        self.edges[k]
            .iter()
            .filter_map(move |(e, o)| o.filter(|&o| o != k).map(|o| (e, o)))
    }

    /// The face across `edge` from face `k`.
    fn other(&self, edge: &Shape, k: usize) -> Option<usize> {
        self.edges[k]
            .iter()
            .find(|(e, _)| e.is_same(edge))
            .and_then(|(_, o)| *o)
            .filter(|&o| o != k)
    }

    /// Face `k`'s outward normal at its surface's point nearest `p`.
    fn outward(&self, k: usize, p: Point) -> OgeomResult<Option<Vector>> {
        let Some(surface) = self.surfaces[k].as_ref() else {
            return Ok(None);
        };
        let foot = ogeom_geom::project_on_surface(surface, p, 24, self.tol)?;
        if foot.distance > self.tol.confusion() * 1e3 {
            return Ok(None);
        }
        let (u, v) = foot.parameters;
        let Ok(n) = surface.normal_at(u, v, self.tol) else {
            return Ok(None);
        };
        Ok(Some(
            if self.unique[k].orientation() == Orientation::Reversed {
                -n.vector()
            } else {
                n.vector()
            },
        ))
    }

    /// How faces `a` and `b` meet along `edge`, read at interior samples.
    fn meet(&self, edge: &Shape, a: usize, b: usize) -> OgeomResult<Meeting> {
        let Some((curve, (s, t))) = placed_curve(self.model, edge, self.tol)? else {
            return Ok(Meeting::Other);
        };
        let tangent = TANGENT.cos();
        let (mut all_tangent, mut all_oblique, mut read) = (true, true, false);
        for step in 1..=SAMPLES {
            let p = curve.point_at(
                s + (t - s) * f64::from(step) / f64::from(SAMPLES + 1),
                self.tol,
            )?;
            let (Some(n), Some(m)) = (self.outward(a, p)?, self.outward(b, p)?) else {
                continue;
            };
            read = true;
            let dot = n.dot(m);
            all_tangent &= dot >= tangent;
            all_oblique &= dot > TANGENT.sin() && dot < tangent;
        }
        Ok(match (read, all_tangent, all_oblique) {
            (true, true, _) => Meeting::Tangent,
            (true, _, true) => Meeting::Oblique,
            _ => Meeting::Other,
        })
    }

    /// The farthest a sample of edge `a` stands from edge `b`'s curve.
    fn gap(&self, a: &Shape, b: &Shape) -> OgeomResult<f64> {
        let (Some((ca, (s, t))), Some((cb, range))) = (
            placed_curve(self.model, a, self.tol)?,
            placed_curve(self.model, b, self.tol)?,
        ) else {
            return Ok(f64::INFINITY);
        };
        let mut widest: f64 = 0.0;
        for step in 0..=SAMPLES + 1 {
            let p = ca.point_at(
                s + (t - s) * f64::from(step) / f64::from(SAMPLES + 1),
                self.tol,
            )?;
            widest = widest.max(distance_to_curve(&cb, range, p, self.tol)?);
        }
        Ok(widest)
    }

    /// The largest radius of curvature of face `k`'s surface, where it is
    /// at most `bound` everywhere on the face: read at every vertex and
    /// every triangle's middle of the face's mesh, then refined about the
    /// largest reading by golden-section search along each parameter.
    /// `None` where any reading passes the bound or cannot be taken.
    fn curvature_radius(&self, k: usize, bound: f64) -> OgeomResult<Option<f64>> {
        let Some(surface) = self.surfaces[k].as_ref() else {
            return Ok(None);
        };
        let radius = |(u, v): (f64, f64)| -> Option<f64> {
            let bend = surface.curvature_at(u, v, self.tol).ok()?;
            let r = 1.0 / bend.max.abs().max(bend.min.abs());
            r.is_finite().then_some(r)
        };
        let mesh = ogeom_mesh::triangulate_face(
            self.model,
            &self.unique[k],
            ogeom_mesh::Deflection {
                angular: 0.2,
                ..ogeom_mesh::Deflection::default()
            },
            self.tol,
        )?;
        let mut largest: Option<(f64, (f64, f64))> = None;
        let mut spacing: f64 = 0.0;
        let mut charted: Vec<[(f64, f64); 3]> = Vec::with_capacity(mesh.triangles.len());
        for n in 0..mesh.triangles.len() {
            let Some(corners) = mesh.triangle_parameters(n) else {
                return Ok(None);
            };
            charted.push(corners);
            let middle = (
                (corners[0].0 + corners[1].0 + corners[2].0) / 3.0,
                (corners[0].1 + corners[1].1 + corners[2].1) / 3.0,
            );
            for (i, &at) in corners.iter().chain([&middle]).enumerate() {
                let Some(r) = radius(at) else {
                    return Ok(None);
                };
                if r > bound {
                    return Ok(None);
                }
                if largest.is_none_or(|(l, _)| r > l) {
                    largest = Some((r, at));
                }
                if i < 3 {
                    let next = corners[(i + 1) % 3];
                    spacing = spacing
                        .max((next.0 - at.0).abs())
                        .max((next.1 - at.1).abs());
                }
            }
        }
        let Some((mut r, (mut u, mut v))) = largest else {
            return Ok(None);
        };
        // A peak between the readings: up and down each parameter within a
        // triangle's reach of the largest, where the radius has one
        // maximum, kept to the face: a point no triangle of its mesh holds
        // in the chart is outside its trim, and is not read.
        let on_face = |(u, v): (f64, f64)| charted.iter().any(|t| holds(t, (u, v)));
        let ((ua, ub), (va, vb)) = surface.domain();
        for _ in 0..2 {
            for along_u in [true, false] {
                let (lo, hi) = if along_u {
                    ((u - spacing).max(ua), (u + spacing).min(ub))
                } else {
                    ((v - spacing).max(va), (v + spacing).min(vb))
                };
                let at = |t: f64| if along_u { (t, v) } else { (u, t) };
                let t = golden_max(lo, hi, self.tol.parametric(), |t| {
                    if on_face(at(t)) {
                        radius(at(t)).unwrap_or(f64::NEG_INFINITY)
                    } else {
                        f64::NEG_INFINITY
                    }
                });
                if on_face(at(t))
                    && let Some(found) = radius(at(t))
                    && found > r
                {
                    r = found;
                    (u, v) = at(t);
                }
            }
        }
        Ok((r <= bound).then_some(r))
    }

    /// Planar face `k`'s plane, as a point on it and its outward normal.
    fn flat(&self, k: usize) -> OgeomResult<Option<(Point, Vector)>> {
        let Some(SurfaceGeometry::Plane(plane)) = self.basis(k) else {
            return Ok(None);
        };
        let frame = plane.plane().frame();
        let normal = frame.z().vector();
        Ok(Some((
            frame.origin(),
            if self.unique[k].orientation() == Orientation::Reversed {
                -normal
            } else {
                normal
            },
        )))
    }

    /// Whether face `j`, beside both slot walls `a` and `b`, joins them,
    /// wall `a` on the plane through `at` with outward normal `n` and
    /// `width` across: a plane square to the walls, or a cylinder whose
    /// axis is square to them, meeting both walls on an inside corner; or
    /// a cylinder of radius half the width about an axis midway between
    /// them.
    fn joins(
        &self,
        j: usize,
        (a, b): (usize, usize),
        (at, n): (Point, Vector),
        width: f64,
        square: f64,
    ) -> OgeomResult<bool> {
        match self.basis(j) {
            Some(SurfaceGeometry::Plane(_)) => {
                let Some((_, m)) = self.flat(j)? else {
                    return Ok(false);
                };
                if m.dot(n).abs() > square {
                    return Ok(false);
                }
            }
            Some(SurfaceGeometry::Cylinder(c)) => {
                let axis = c.cylinder().axis();
                if axis.direction.vector().dot(n).abs() > square {
                    return Ok(false);
                }
                let middle = (axis.location - at).dot(n) - width / 2.0;
                if (c.cylinder().radius() - width / 2.0).abs() <= self.tol.confusion()
                    && middle.abs() <= self.tol.confusion()
                {
                    return Ok(true);
                }
            }
            _ => return Ok(false),
        }
        for wall in [a, b] {
            let mut inside = false;
            for (edge, other) in self.across(j) {
                if other == wall {
                    if self.convex(edge, wall, j)? != Some(false) {
                        return Ok(false);
                    }
                    inside = true;
                }
            }
            if !inside {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// How faces `a` and `b` meet along `edge`, read at its middle:
    /// `Some(true)` where `b` turns away behind `a`'s tangent plane (an
    /// outside corner), `Some(false)` where it rises in front of it (an
    /// inside corner), `None` where they meet tangent or it cannot be read.
    /// The way into `b` is the direction square to the edge in `b`'s tangent
    /// plane whose short step, taken onto `b`'s surface, lies inside `b`.
    fn convex(&self, edge: &Shape, a: usize, b: usize) -> OgeomResult<Option<bool>> {
        let Some((curve, (s, t))) = placed_curve(self.model, edge, self.tol)? else {
            return Ok(None);
        };
        let middle = f64::midpoint(s, t);
        let p = curve.point_at(middle, self.tol)?;
        let along = curve.d1_at(middle, self.tol)?;
        let (Some(na), Some(nb)) = (self.outward(a, p)?, self.outward(b, p)?) else {
            return Ok(None);
        };
        if na.dot(nb) >= TANGENT.cos() {
            return Ok(None);
        }
        let Ok(into) = nb.cross(along).normalized(self.tol) else {
            return Ok(None);
        };
        let Some(surface) = self.surfaces[b].as_ref() else {
            return Ok(None);
        };
        // Steps from a quarter of the edge's length down: the one where
        // exactly one way lands inside `b` tells the way into it.
        let mut step = along.magnitude() * (t - s).abs() / 4.0;
        while step > self.tol.confusion() * 1e2 {
            let mut inside = Vec::with_capacity(2);
            for way in [into, -into] {
                let foot = ogeom_geom::project_on_surface(surface, p + way * step, 24, self.tol)?;
                let at = ogeom_algo::classify_on_face(
                    self.model,
                    &self.unique[b],
                    foot.point,
                    ogeom_mesh::Deflection::default(),
                    self.tol,
                )?;
                if at == ogeom_algo::Containment::In {
                    inside.push(way);
                }
            }
            if let [way] = inside[..] {
                let lean = way.dot(na);
                if lean.abs() <= TANGENT.sin() {
                    return Ok(None);
                }
                return Ok(Some(lean < 0.0));
            }
            step /= 4.0;
        }
        Ok(None)
    }

    /// The axis of face `k`'s cylinder or cone.
    fn axis(&self, k: usize) -> Option<Axis> {
        match self.basis(k)? {
            SurfaceGeometry::Cylinder(c) => Some(c.cylinder().axis()),
            SurfaceGeometry::Cone(c) => Some(c.cone().axis()),
            _ => None,
        }
    }

    /// Whether face `k` is a cylinder or cone about `axis`.
    fn about(&self, k: usize, axis: Axis, tol: Tolerances) -> bool {
        self.axis(k).is_some_and(|own| {
            let (d, e) = (own.direction.vector(), axis.direction.vector());
            d.cross(e).magnitude() <= tol.angular()
                && off_axis(own.location, axis) <= tol.confusion() * 1e2
        })
    }

    /// The farthest face `k`'s edges reach from `axis`.
    fn reach(&self, k: usize, axis: Axis) -> OgeomResult<f64> {
        let mut far: f64 = 0.0;
        for (edge, _) in &self.edges[k] {
            let Some((curve, (s, t))) = placed_curve(self.model, edge, self.tol)? else {
                continue;
            };
            for step in 0..=SAMPLES + 1 {
                let p = curve.point_at(
                    s + (t - s) * f64::from(step) / f64::from(SAMPLES + 1),
                    self.tol,
                )?;
                far = far.max(off_axis(p, axis));
            }
        }
        Ok(far)
    }

    fn feature(&self, members: &[usize], size: f64) -> FoundFeature {
        FoundFeature {
            faces: members.iter().map(|&k| self.unique[k].clone()).collect(),
            size,
        }
    }
}

/// How far `p` stands from `axis`.
fn off_axis(p: Point, axis: Axis) -> f64 {
    let r = p - axis.location;
    let d = axis.direction.vector();
    (r - d * r.dot(d)).magnitude()
}

/// `face`'s surface, placed in the world.
fn placed_surface(
    model: &Model,
    face: &Shape,
    tol: Tolerances,
) -> OgeomResult<Option<SurfaceGeometry>> {
    let Some(NodeData::Face(data)) = model.node(face).map(|n| n.data()) else {
        return Ok(None);
    };
    let Some(stored) = model.geometry().surface(data.surface) else {
        return Ok(None);
    };
    Ok(Some(
        stored.transformed(&face.transform(model.datums())?, tol)?,
    ))
}

/// `edge`'s curve placed in the world, and its range; `None` for an edge
/// with no curve.
fn placed_curve(
    model: &Model,
    edge: &Shape,
    tol: Tolerances,
) -> OgeomResult<Option<(Curve, (f64, f64))>> {
    let Some(NodeData::Edge(data)) = model.node(edge).map(|n| n.data()) else {
        return Ok(None);
    };
    let Some(EdgeRepr::Curve3d { curve, range, .. }) = data.curve3d() else {
        return Ok(None);
    };
    let Some(geometry) = model.geometry().curve(*curve) else {
        return Ok(None);
    };
    Ok(Some((
        geometry
            .clone()
            .transformed(&edge.transform(model.datums())?, tol)?,
        *range,
    )))
}

/// How far `p` stands from `curve` over `range`: the nearest of a coarse
/// sampling, refined by golden-section search in the samples' best
/// bracket. The curves read here are lines and circular arcs, on which
/// the distance has one minimum per bracket.
fn distance_to_curve(
    curve: &Curve,
    range: (f64, f64),
    p: Point,
    tol: Tolerances,
) -> OgeomResult<f64> {
    const COARSE: u32 = 32;
    let at = |u: f64| -> OgeomResult<f64> { Ok(curve.point_at(u, tol)?.distance(p)) };
    let step = (range.1 - range.0) / f64::from(COARSE);
    let (mut best, mut best_d) = (range.0, at(range.0)?);
    for i in 1..=COARSE {
        let u = step.mul_add(f64::from(i), range.0);
        let d = at(u)?;
        if d < best_d {
            (best, best_d) = (u, d);
        }
    }
    let (mut lo, mut hi) = ((best - step).max(range.0), (best + step).min(range.1));
    let ratio = (5.0_f64.sqrt() - 1.0) / 2.0;
    while hi - lo > tol.parametric() {
        let (x1, x2) = (hi - ratio * (hi - lo), lo + ratio * (hi - lo));
        if at(x1)? < at(x2)? {
            hi = x2;
        } else {
            lo = x1;
        }
    }
    Ok(best_d.min(at(f64::midpoint(lo, hi))?))
}

/// Where `f` peaks on `[lo, hi]`, to `eps`, by golden-section search.
fn golden_max(mut lo: f64, mut hi: f64, eps: f64, f: impl Fn(f64) -> f64) -> f64 {
    let ratio = (5.0_f64.sqrt() - 1.0) / 2.0;
    while hi - lo > eps {
        let (x1, x2) = (hi - ratio * (hi - lo), lo + ratio * (hi - lo));
        if f(x1) > f(x2) {
            hi = x2;
        } else {
            lo = x1;
        }
    }
    f64::midpoint(lo, hi)
}

/// Whether the chart triangle `t` holds `p`, its edges included, to a
/// relative hair.
fn holds(t: &[(f64, f64); 3], p: (f64, f64)) -> bool {
    let cross = |a: (f64, f64), b: (f64, f64), c: (f64, f64)| {
        (b.0 - a.0).mul_add(c.1 - a.1, -((b.1 - a.1) * (c.0 - a.0)))
    };
    let area = cross(t[0], t[1], t[2]);
    if area == 0.0 {
        return false;
    }
    let hair = -1e-9 * area.abs();
    (0..3).all(|i| cross(t[i], t[(i + 1) % 3], p) * area.signum() >= hair)
}
