//! A union with slabs that sit on planar or cylindrical faces of the
//! solid, or a cut by slabs sunk into it from them, made by taking out the
//! faces they cover rather than by the general fuse.
//!
//! A slab is a solid swept from a face along that face's normal: a base
//! face, a far face on the surface parallel to the base's a depth `h` from
//! it, and one wall over each edge of the base, the edge swept across to
//! the far face. A sheet thickened one way is one. Where the base is the
//! exact copy of a face `F` of the solid (the same surface, bounded by
//! edges whose curves, ranges and end points are the same to the bit),
//! faced the other way for a slab standing on `F` and the same way for one
//! sunk from it, and where nothing else of the solid comes near it, the
//! boolean is known without intersecting anything: `F` and the base go,
//! the walls stand on `F`'s edges, and every other face stays.
//!
//! Each condition is checked, and where one fails the boolean is not made
//! here. With `n` the outward normal of `F`, `g` the height over `F`'s
//! surface along it (over a plane, the height above it; over a cylinder,
//! the distance from its axis less its radius, counted away from the axis
//! where `F` faces away from it), and `s` the side the slab lies on (`+1`
//! standing, `-1` sunk):
//!
//! - The far face lies on the surface at `g = s h` facing `s n`: a parallel
//!   plane, or a cylinder about the same axis. `h` is past the reach the
//!   boolean welds. Every other face but the base is a wall of four edges:
//!   an edge of the base, an edge of the far face, and two straight risers
//!   from a vertex `p` of the base to the point `s h n(p)` from it. Over a
//!   plane the wall's surface is a plane through `n`, a cylinder about `n`,
//!   or a B-spline net of two rows, linear across, each control point of
//!   one row the one of the other moved by `s h n`, that row on `F`'s
//!   plane. Over a cylinder it is such a net whose rows are related by the
//!   scaling about the axis that carries the cylinder to the far one: a net
//!   fitted to points on the base's edge and the same points moved along
//!   `n` keeps that relation, a fit being linear in its points and keeping
//!   a point that stands still. Each wall is then its first row swept along
//!   `n` to the far surface: a plane through `n` meets two parallel planes
//!   in two lines, a cylinder about `n` in two arcs, the net over a plane
//!   is a curve moved along `n`, and the net over a cylinder holds, at each
//!   parameter along it, the segment from its first row's point away from
//!   the axis. The first row is the base's edge within the tolerance the
//!   edge states, so the slab is the region between `g = 0` and `g = s h`
//!   over `F`, every description within the tolerance it states.
//! - Every face of the solid but `F` stands clear of the slab past the
//!   boolean's reach and both tolerances, or lies on `F`'s surface. A face
//!   off that surface may share no vertex with `F`, and stands clear by its
//!   box, or lies beyond the slab across `g`: over a plane, its box on the
//!   other side of the plane from the slab; over a cylinder, on a cylinder
//!   about the same axis whose radius is past the slab's. `g` changes no
//!   more than a point moves, so either way it is farther than the reach.
//!   A face on the surface meets the region only where it meets `F` within
//!   the surface, which two faces of a solid do only along their shared
//!   boundary; each of its edges `F` does not share stands clear by its
//!   box, so it comes within reach of the region nowhere else. Over a
//!   cylinder that box is farther by a factor: from a point of the face
//!   within reach `r` of the region to the foot on the cylinder of the
//!   region's point nearest it is at most `r` times the root of the radius
//!   over the slab's inner radius, and a path along the cylinder between
//!   them at most a quarter turn's arc over its chord longer.
//! - Slabs stand apart from each other past that reach, each on a face of
//!   its own.
//!
//! The boxes are sound. Over a cylinder an edge lying on it is boxed from
//! its pcurve's chart window lifted to the cylinder, the base and the far
//! face from their edges' pcurves (each coordinate is linear along the
//! axis at each angle, so it is greatest and least on the face's
//! boundary), and a wall by its net's control points, which hold it.
//!
//! The region's inside then meets no face of the solid. Beside `F` the
//! solid is on the side against `n` and the outside on the side along it,
//! so a standing slab lies wholly outside the solid and a sunk one wholly
//! inside, either touching the solid's boundary on `F` alone. The union is
//! bounded by the solid's faces less `F` and by the slab's less its base;
//! the cut by the same faces, the slab's turned to face out of the
//! material. Either way the walls join the faces beside `F` along `F`'s
//! edges.
//!
//! The result is put together as the general fuse puts its own together:
//! the faces it would set aside kept, `F` and each base deleted, every
//! other face copied (a cut's slab faces turned, and recorded as
//! modified), each edge of `F` copied once with the images of the base's
//! edge on its wall, and each closed edge of a face made again cut at its
//! middle as the general fuse cuts one holding a single vertex, its faces
//! recorded as modified, so the two record the same history.

use ogeom_algo::{Built, History};
use ogeom_core::{FastMap, FastSet, OgeomResult, Tolerance, Tolerances};
use ogeom_geom::{Curve2d as _, PlanarCurve, SurfaceGeometry};
use ogeom_math::{Aabb, Point, Vector};
use ogeom_topo::{EdgeRepr, Model, NodeData, Orientation, Shape, ShapeType, TShapeId};

use super::{Copies, Lies, Solid, curve_of, cylinder_lies, lumps, plane_of, read_solid, vertex_at};

/// A slab read on a face of the solid: the slab, the face it stands on or
/// is sunk from and the surface that face lies on, its base, its far face
/// and depth, and each edge and vertex of the base with the one of the face
/// it copies.
struct Slab {
    lump: Shape,
    host: usize,
    lies: Lies,
    base: Shape,
    far: Shape,
    depth: f64,
    edges: Vec<(Shape, Shape)>,
    vertices: Vec<(Shape, Shape)>,
}

/// `a` with the slabs of `b` fused on to it, or where `sunk` is set cut
/// from it, with the faces' history as the general fuse records it; `None`
/// where a condition of the module's fails, and the boolean is the general
/// fuse's.
pub(super) fn slab_cut(
    model: &mut Model,
    a: &Shape,
    b: &Shape,
    sunk: bool,
    tol: Tolerances,
) -> OgeomResult<Option<Built>> {
    let side = if sunk { -1.0 } else { 1.0 };
    let Some(lumps) = lumps(model, b)? else {
        return Ok(None);
    };
    let Some(mut solid) = read_solid(model, a)? else {
        return Ok(None);
    };
    let weld = crate::sub_shapes::reach(tol) + tol.confusion();
    // Each lump read as a slab, with its box and the widest tolerance
    // anything of it states.
    let mut slabs: Vec<Slab> = Vec::with_capacity(lumps.len());
    let mut boxes = Vec::with_capacity(lumps.len());
    for lump in &lumps {
        let Some(slab) = read_slab(model, &solid, lump, side, tol)? else {
            return Ok(None);
        };
        if slabs.iter().any(|s| s.host == slab.host) {
            return Ok(None);
        }
        let stated = widest_stated(model, lump)?;
        boxes.push((slab_bounds(model, &slab, stated, tol)?, stated));
        slabs.push(slab);
    }
    for i in 0..boxes.len() {
        for j in i + 1..boxes.len() {
            if boxes[i].0.distance_to_box(&boxes[j].0) <= weld + boxes[i].1 + boxes[j].1 {
                return Ok(None);
            }
        }
    }
    for (slab, (bounds, stated)) in slabs.iter().zip(&boxes) {
        if !clear(model, &mut solid, slab, *bounds, weld + stated, side, tol)? {
            return Ok(None);
        }
    }
    // The faces the general fuse would set aside, which it passes through as
    // they stand: none is a slab's face of the solid, a base or a wall, nor
    // holds an edge of a slab's face of the solid. A cut sets aside none of
    // a slab's faces, which would then leave the result.
    let mut aside_a: FastSet<TShapeId> = FastSet::default();
    let mut aside_b: FastSet<TShapeId> = FastSet::default();
    if let Some(sides) = crate::aside::set_aside(model, a, b, tol)? {
        aside_a.extend(sides[0].faces.iter().map(|(f, _)| f.node()));
        aside_b.extend(sides[1].faces.iter().map(|(f, _)| f.node()));
    }
    if sunk && !aside_b.is_empty() {
        return Ok(None);
    }
    let mut copies = Copies {
        kept: FastSet::default(),
        vertices: FastMap::default(),
        edges: FastMap::default(),
    };
    for root in [a, b] {
        for face in ogeom_topo::explore_unique(model, root, ShapeType::Face)? {
            if aside_a.contains(&face.node()) || aside_b.contains(&face.node()) {
                for kind in [ShapeType::Edge, ShapeType::Vertex] {
                    for sub in ogeom_topo::explore_unique(model, &face, kind)? {
                        copies.kept.insert(sub.node());
                    }
                }
            }
        }
    }
    for slab in &slabs {
        if aside_a.contains(&solid.faces[slab.host].node())
            || slab
                .edges
                .iter()
                .any(|(_, held)| copies.kept.contains(&held.node()))
        {
            return Ok(None);
        }
        for face in model.children_of(&model.children_of(&slab.lump)?[0])? {
            if aside_b.contains(&face.node()) && !face.is_same(&slab.far) {
                return Ok(None);
            }
        }
    }
    // Every closed edge of a face made again, cut at its middle as the
    // general fuse cuts one holding a single vertex. A slab's face of the
    // solid holds none, its edges being copied whole.
    for slab in &slabs {
        for (_, held) in &slab.edges {
            let Some((first, last)) = ogeom_algo::edge_vertices(model, held)? else {
                return Ok(None);
            };
            if first.node() == last.node() {
                return Ok(None);
            }
        }
    }
    let aside: Vec<bool> = solid
        .faces
        .iter()
        .map(|f| aside_a.contains(&f.node()))
        .collect();
    let Some(halves) =
        super::ring::halved(model, &solid, &aside, &FastSet::default(), &mut copies, tol)?
    else {
        return Ok(None);
    };
    // Each edge of a slab's face of the solid, copied once with its base's
    // images on the walls, and each vertex as wide as the base's.
    let mut standing: FastMap<TShapeId, Shape> = FastMap::default();
    for slab in &slabs {
        for (own, held) in &slab.vertices {
            let copy = copies.vertex(model, held)?;
            let wider = vertex_at(model, own).map_or(0.0, |(_, t)| t);
            if vertex_at(model, &copy).is_some_and(|(_, t)| t < wider) {
                model.widen(&copy, Tolerance::new_in(wider, tol)?)?;
            }
            standing.insert(own.node(), held.clone());
        }
        let Some(NodeData::Face(base)) = model.node(&slab.base).map(|n| n.data()) else {
            return Ok(None);
        };
        let base_surface = base.surface;
        for (own, held) in &slab.edges {
            let (Some(own_data), Some(held_node)) = (
                model.node(own).and_then(|n| n.data().as_edge()).cloned(),
                model.node(held),
            ) else {
                return Ok(None);
            };
            let Some(mut data) = held_node.data().as_edge().cloned() else {
                return Ok(None);
            };
            let bounds = held_node.children().to_vec();
            data.representations
                .retain(|r| !matches!(r, EdgeRepr::PolygonOnTriangulation { .. }));
            for repr in &own_data.representations {
                let on_wall = match repr {
                    EdgeRepr::PCurve { surface, .. } | EdgeRepr::Seam { surface, .. } => {
                        *surface != base_surface
                    }
                    _ => false,
                };
                if on_wall {
                    data.representations.push(repr.clone());
                }
            }
            if own_data.tolerance.get() > data.tolerance.get() {
                data.tolerance = own_data.tolerance;
            }
            let mut ends = Vec::with_capacity(bounds.len());
            for bound in &bounds {
                ends.push(copies.vertex(model, bound)?.oriented(bound.orientation()));
            }
            let tolerance = data.tolerance;
            let copy = model.add_edge(data, &ends)?;
            model.widen(&copy, tolerance)?;
            copies.edges.insert(held.node(), copy);
            standing.insert(own.node(), held.clone());
        }
    }
    let gone: FastSet<TShapeId> = slabs
        .iter()
        .map(|s| solid.faces[s.host].node())
        .chain(slabs.iter().map(|s| s.base.node()))
        .collect();
    let mut history = History::new();
    let mut faces: Vec<Shape> = Vec::new();
    // Each face with whether the result turns it: a slab's, in a cut, faces
    // out of the material, against the way it faces the slab.
    let mut every: Vec<(Shape, bool)> = solid.faces.iter().map(|f| (f.clone(), false)).collect();
    for slab in &slabs {
        for face in model.children_of(&model.children_of(&slab.lump)?[0])? {
            every.push((face, sunk));
        }
    }
    for (face, turned) in &every {
        if gone.contains(&face.node()) {
            history.delete(face);
            continue;
        }
        if aside_a.contains(&face.node()) || aside_b.contains(&face.node()) {
            history.copy(face, face.clone());
            faces.push(face.clone());
            continue;
        }
        let Some(NodeData::Face(data)) = model.node(face).map(|n| n.data()) else {
            return Ok(None);
        };
        let mut data = (**data).clone();
        data.triangulation = None;
        let mut wires = Vec::new();
        let mut halved = false;
        for wire in model.node(face).map_or(&[][..], |n| n.children()).to_vec() {
            let mut edges = Vec::new();
            for edge in model.node(&wire).map_or(&[][..], |n| n.children()).to_vec() {
                if let Some(parts) = halves.get(&edge.node()) {
                    halved = true;
                    if edge.orientation() == Orientation::Reversed {
                        edges.extend(parts.iter().rev().map(Shape::reversed));
                    } else {
                        edges.extend(parts.iter().cloned());
                    }
                    continue;
                }
                let held = standing
                    .get(&edge.node())
                    .cloned()
                    .unwrap_or_else(|| edge.clone());
                edges.push(
                    copy_edge(model, &mut copies, &standing, &held)?.oriented(edge.orientation()),
                );
            }
            wires.push(model.add_wire(&edges)?.oriented(wire.orientation()));
        }
        let orientation = if *turned {
            face.orientation().reversed()
        } else {
            face.orientation()
        };
        let image = model.add_face(data, &wires)?.oriented(orientation);
        // The general fuse records a face it turns, or whose closed edge it
        // cuts, as modified, and one it keeps whole facing its way as copied.
        if *turned || halved {
            history.modify(face, image.clone());
        } else {
            history.copy(face, image.clone());
        }
        faces.push(image);
    }
    let shell = model.add_shell(&faces)?;
    let result = model.add_solid(&[shell])?;
    history.modify(a, result.clone());
    history.modify(b, result.clone());
    Ok(Some(Built::new(result, history)))
}

/// An edge as the result holds it, forward, its vertices taken for the
/// face's vertices they copy where they are a base's.
fn copy_edge(
    model: &mut Model,
    copies: &mut Copies,
    standing: &FastMap<TShapeId, Shape>,
    edge: &Shape,
) -> OgeomResult<Shape> {
    if copies.kept.contains(&edge.node()) {
        return Ok(edge.oriented(Orientation::Forward));
    }
    if let Some(copy) = copies.edges.get(&edge.node()) {
        return Ok(copy.clone());
    }
    let Some(node) = model.node(edge) else {
        ogeom_core::ogeom_bail!(Dangling, "an edge of a slab is not in this model");
    };
    let Some(mut data) = node.data().as_edge().cloned() else {
        ogeom_core::ogeom_bail!(Construction, "an edge node holds no edge data");
    };
    let bounds = node.children().to_vec();
    data.representations
        .retain(|r| !matches!(r, EdgeRepr::PolygonOnTriangulation { .. }));
    let mut ends = Vec::with_capacity(bounds.len());
    for bound in &bounds {
        let held = standing
            .get(&bound.node())
            .cloned()
            .unwrap_or_else(|| bound.clone());
        ends.push(copies.vertex(model, &held)?.oriented(bound.orientation()));
    }
    let copy = model.add_edge(data, &ends)?;
    copies.edges.insert(edge.node(), copy.clone());
    Ok(copy)
}

/// The widest tolerance `shape` or anything below it states.
fn widest_stated(model: &Model, shape: &Shape) -> OgeomResult<f64> {
    let mut stated = 0.0_f64;
    for kind in [ShapeType::Face, ShapeType::Edge, ShapeType::Vertex] {
        for sub in ogeom_topo::explore_unique(model, shape, kind)? {
            stated = stated.max(model.tolerance_of(&sub)?.map_or(0.0, |t| t.get()));
        }
    }
    Ok(stated)
}

/// The surface of a face, where it stands at no placement.
fn surface_of<'m>(model: &'m Model, face: &Shape) -> Option<&'m SurfaceGeometry> {
    let NodeData::Face(data) = model.node(face)?.data() else {
        return None;
    };
    if !face.location().is_identity() || !data.location.is_identity() {
        return None;
    }
    model.geometry().surface(data.surface)
}

/// The surface `face` lies on where it is a plane or a cylinder at no
/// placement, facing the way the face does.
fn lies_of(model: &Model, face: &Shape) -> Option<Lies> {
    if let Some((_, origin, outward)) = plane_of(model, face) {
        return Some(Lies::Plane { origin, outward });
    }
    cylinder_lies(model, face)
}

/// The part of `v` square to the unit `axis`.
fn square_to(v: Vector, axis: Vector) -> Vector {
    v - axis * v.dot(axis)
}

/// The outward normal of `lies` at the foot of `p`: a plane's own, or a
/// cylinder's radial direction through `p`; `None` on a cylinder's axis.
fn normal_at(lies: Lies, p: Point) -> Option<Vector> {
    match lies {
        Lies::Plane { outward, .. } => Some(outward),
        Lies::Cylinder {
            origin,
            axis,
            sense,
            ..
        } => {
            let out = square_to(p - origin, axis);
            let length = out.magnitude();
            (length > 0.0).then(|| out * (sense / length))
        }
    }
}

/// Where `other` lies parallel to `lies` (a plane parallel to a plane
/// within the confusion distance, or a cylinder about the same axis as a
/// cylinder, its direction within the angular tolerance and a point of it
/// within the confusion distance), the height of `other`'s surface over
/// `lies`'s along its outward normal, and `+1` where it faces the way
/// `lies` does, `-1` against it.
fn level(lies: Lies, other: Lies, tol: Tolerances) -> Option<(f64, f64)> {
    let eta = tol.confusion();
    match (lies, other) {
        (
            Lies::Plane { origin, outward },
            Lies::Plane {
                origin: at,
                outward: facing,
            },
        ) => (facing.cross(outward).magnitude() <= eta)
            .then(|| (outward.dot(at - origin), facing.dot(outward).signum())),
        (
            Lies::Cylinder {
                origin,
                axis,
                radius,
                sense,
            },
            Lies::Cylinder {
                origin: at,
                axis: along,
                radius: own,
                sense: facing,
            },
        ) => (along.cross(axis).magnitude() <= tol.angular()
            && square_to(at - origin, axis).magnitude() <= eta)
            .then_some((sense * (own - radius), facing * sense)),
        _ => None,
    }
}

/// How far a face on `other`, held within `face_box`, may stand from
/// `lies` where `level` reads the two as one surface. Each of the face's
/// points lies within the box, so no farther from `other`'s origin than the
/// box's farthest corner. Over that distance the two surfaces part by no
/// more than the sine of the angle between their normals or axes times it,
/// on top of their gap at that origin. Infinite for an empty box.
fn drift(lies: Lies, other: Lies, face_box: &Aabb) -> f64 {
    let far = |at: Point| {
        face_box
            .corners()
            .into_iter()
            .map(|c| (c - at).magnitude())
            .fold(None, |most: Option<f64>, d| {
                Some(most.map_or(d, |m| m.max(d)))
            })
            .unwrap_or(f64::INFINITY)
    };
    match (lies, other) {
        (
            Lies::Plane { origin, outward },
            Lies::Plane {
                origin: at,
                outward: facing,
            },
        ) => outward.dot(at - origin).abs() + facing.cross(outward).magnitude() * far(at),
        (
            Lies::Cylinder {
                origin,
                axis,
                radius,
                ..
            },
            Lies::Cylinder {
                origin: at,
                axis: along,
                radius: own,
                ..
            },
        ) => {
            (own - radius).abs()
                + square_to(at - origin, axis).magnitude()
                + along.cross(axis).magnitude() * far(at)
        }
        _ => f64::INFINITY,
    }
}

/// The slab `lump` reads as on side `side` of a face of the solid, as the
/// module states; `None` where it is not one.
fn read_slab(
    model: &Model,
    solid: &Solid,
    lump: &Shape,
    side: f64,
    tol: Tolerances,
) -> OgeomResult<Option<Slab>> {
    let eta = tol.confusion();
    let Some(own) = read_solid(model, lump)? else {
        return Ok(None);
    };
    // The base: the one face of the slab that is the exact copy of a face of
    // the solid, faced the other way for a slab standing on it and the same
    // way for one sunk from it.
    let mut found = None;
    for (k, face) in own.faces.iter().enumerate() {
        if lies_of(model, face).is_none() {
            continue;
        }
        let Some(surface) = surface_of(model, face) else {
            continue;
        };
        for (i, host) in solid.faces.iter().enumerate() {
            if (host.orientation() == face.orientation()) != (side < 0.0)
                || surface_of(model, host).is_none_or(|s| s != surface)
            {
                continue;
            }
            let Some(pairs) = copied_edges(model, solid, i, &own, k)? else {
                continue;
            };
            if found.is_some() {
                return Ok(None);
            }
            found = Some((k, i, pairs));
        }
    }
    let Some((k, host, (edges, vertices))) = found else {
        return Ok(None);
    };
    let base = own.faces[k].clone();
    let Some(lies) = lies_of(model, &solid.faces[host]) else {
        return Ok(None);
    };
    let base_edges: FastSet<TShapeId> = edges.iter().map(|(e, _)| e.node()).collect();
    // The far face: the one face on the surface parallel to the host's,
    // facing along `side n`, at a depth `h` past the weld.
    let mut far: Option<(usize, f64)> = None;
    for (j, face) in own.faces.iter().enumerate() {
        if j == k {
            continue;
        }
        let Some((at, facing)) = lies_of(model, face).and_then(|l| level(lies, l, tol)) else {
            continue;
        };
        if facing != side {
            continue;
        }
        if far.is_some() {
            return Ok(None);
        }
        far = Some((j, side * at));
    }
    let Some((t, h)) = far else {
        return Ok(None);
    };
    if h <= crate::sub_shapes::reach(tol) + eta {
        return Ok(None);
    }
    // A sunk slab's far face on a cylinder facing away from the axis lies
    // inside it, and stands off the axis.
    if let Lies::Cylinder { radius, sense, .. } = lies
        && radius + sense * side * h <= eta
    {
        return Ok(None);
    }
    let far_edges: FastSet<TShapeId> = own.loops[t]
        .iter()
        .flatten()
        .map(|w| w.edge.node())
        .collect();
    let lift = |p: Point| normal_at(lies, p).map(|n| n * (side * h));
    // Every other face a wall: four edges, one of the base, one of the far
    // face and two risers `h` long along the normal, on a surface swept
    // along it.
    for (j, rings) in own.loops.iter().enumerate() {
        if j == k || j == t {
            continue;
        }
        let [ring] = rings.as_slice() else {
            return Ok(None);
        };
        if ring.len() != 4 {
            return Ok(None);
        }
        let (mut low, mut high, mut risers) = (0, 0, 0);
        for walked in ring {
            if base_edges.contains(&walked.edge.node()) {
                low += 1;
            } else if far_edges.contains(&walked.edge.node()) {
                high += 1;
            } else if is_riser(model, &walked.edge, &lift, &base_vertices(&vertices), eta)? {
                risers += 1;
            } else {
                return Ok(None);
            }
        }
        if (low, high, risers) != (1, 1, 2) {
            return Ok(None);
        }
        if !swept(surface_of(model, &own.faces[j]), lies, side * h, eta) {
            return Ok(None);
        }
    }
    let mut vertices: Vec<(Shape, Shape)> = vertices.into_values().collect();
    vertices.sort_by_key(|(v, _)| v.node());
    Ok(Some(Slab {
        lump: lump.clone(),
        host,
        lies,
        base,
        far: own.faces[t].clone(),
        depth: h,
        edges,
        vertices,
    }))
}

/// Each edge of face `k` of the slab with the edge of face `host` of the
/// solid it copies, by its ends, curve and range, every edge of either
/// paired once; and each vertex with the vertex it copies. `None` where
/// the faces' edges do not pair so.
#[allow(clippy::type_complexity, reason = "the pairs read")]
fn copied_edges(
    model: &Model,
    solid: &Solid,
    host: usize,
    own: &Solid,
    k: usize,
) -> OgeomResult<Option<(Vec<(Shape, Shape)>, FastMap<TShapeId, (Shape, Shape)>)>> {
    let key = |p: Point, q: Point| [p.x, p.y, p.z, q.x, q.y, q.z].map(f64::to_bits);
    let ends = |edge: &Shape| -> OgeomResult<Option<(Shape, Shape, Point, Point)>> {
        let Some((first, last)) = ogeom_algo::edge_vertices(model, edge)? else {
            return Ok(None);
        };
        let (Some((p, _)), Some((q, _))) = (vertex_at(model, &first), vertex_at(model, &last))
        else {
            return Ok(None);
        };
        Ok(Some((first, last, p, q)))
    };
    let mut held: FastMap<[u64; 6], Vec<Shape>> = FastMap::default();
    let mut host_edges = 0usize;
    for walked in solid.loops[host].iter().flatten() {
        let edge = walked.edge.oriented(Orientation::Forward);
        let Some((_, _, p, q)) = ends(&edge)? else {
            return Ok(None);
        };
        held.entry(key(p, q)).or_default().push(edge);
        host_edges += 1;
    }
    let mut edges = Vec::new();
    let mut vertices: FastMap<TShapeId, (Shape, Shape)> = FastMap::default();
    let mut used: FastSet<TShapeId> = FastSet::default();
    for walked in own.loops[k].iter().flatten() {
        let edge = walked.edge.oriented(Orientation::Forward);
        let Some((first, last, p, q)) = ends(&edge)? else {
            return Ok(None);
        };
        let Some((curve, range, _)) = curve_of(model, &edge) else {
            return Ok(None);
        };
        let Some(matched) = held.get(&key(p, q)).and_then(|candidates| {
            candidates
                .iter()
                .find(|c| curve_of(model, c).is_some_and(|(cc, r, _)| cc == curve && r == range))
                .cloned()
        }) else {
            return Ok(None);
        };
        if !used.insert(matched.node()) {
            return Ok(None);
        }
        let Some((held_first, held_last, _, _)) = ends(&matched)? else {
            return Ok(None);
        };
        for (mine, theirs) in [(first, held_first), (last, held_last)] {
            let entry = vertices
                .entry(mine.node())
                .or_insert_with(|| (mine.clone(), theirs.clone()));
            if entry.1.node() != theirs.node() {
                return Ok(None);
            }
        }
        edges.push((edge, matched));
    }
    if used.len() != host_edges {
        return Ok(None);
    }
    Ok(Some((edges, vertices)))
}

/// The base's vertices among the pairs read.
fn base_vertices(vertices: &FastMap<TShapeId, (Shape, Shape)>) -> FastSet<TShapeId> {
    vertices.keys().copied().collect()
}

/// Whether `edge` is a riser: a straight edge from a vertex `p` of the base
/// to the point `lift(p)` from it.
fn is_riser(
    model: &Model,
    edge: &Shape,
    lift: &impl Fn(Point) -> Option<Vector>,
    base: &FastSet<TShapeId>,
    eta: f64,
) -> OgeomResult<bool> {
    let Some((curve, _, _)) = curve_of(model, edge) else {
        return Ok(false);
    };
    if !matches!(curve, ogeom_geom::Curve::Line(_)) {
        return Ok(false);
    }
    let Some((first, last)) = ogeom_algo::edge_vertices(model, edge)? else {
        return Ok(false);
    };
    let (Some((p, _)), Some((q, _))) = (vertex_at(model, &first), vertex_at(model, &last)) else {
        return Ok(false);
    };
    let (from, to) = if base.contains(&first.node()) && !base.contains(&last.node()) {
        (p, q)
    } else if base.contains(&last.node()) && !base.contains(&first.node()) {
        (q, p)
    } else {
        return Ok(false);
    };
    Ok(lift(from).is_some_and(|lift| (to - from - lift).magnitude() <= eta))
}

/// Whether `surface` is swept along the normal of `lies` by `rise`, each
/// point of one boundary moved by `rise` along the normal at it, row by
/// row within `eta`.
///
/// Over a plane of outward normal `n`, the surface is a plane through `n`,
/// a cylinder about `n`, or a net of two rows linear across, one row on
/// the plane and the other it moved by `rise n`. Over a cylinder, it is a
/// net of two rows linear across, each control point of one row the one of
/// the other moved away from the axis in proportion, by the ratio of the
/// far radius to the cylinder's: the move from the cylinder to its offset
/// is that scaling about the axis, which a net fitted to points and their
/// moved points at the same parameters keeps, as a fit is linear in the
/// points it is fitted to and keeps a point that stands still. The net's
/// points then each lie on the line from the axis through its point of the
/// first row, square to the axis.
fn swept(surface: Option<&SurfaceGeometry>, lies: Lies, rise: f64, eta: f64) -> bool {
    let moved = |p: Point| -> (Point, bool) {
        match lies {
            Lies::Plane { origin, outward } => {
                (p + outward * rise, outward.dot(p - origin).abs() <= eta)
            }
            Lies::Cylinder {
                origin,
                axis,
                radius,
                sense,
            } => {
                let ratio = (radius + sense * rise) / radius;
                let out = square_to(p - origin, axis);
                (p + out * (ratio - 1.0), true)
            }
        }
    };
    match (surface, lies) {
        (Some(SurfaceGeometry::Plane(plane)), Lies::Plane { outward, .. }) => {
            plane.plane().normal().vector().dot(outward).abs() <= eta
        }
        (Some(SurfaceGeometry::Cylinder(cylinder)), Lies::Plane { outward, .. }) => {
            cylinder
                .cylinder()
                .axis()
                .direction
                .vector()
                .cross(outward)
                .magnitude()
                <= eta
        }
        (Some(SurfaceGeometry::BSpline(net)), _) => {
            let grid = net.grid();
            let (across, along) = if net.v_knots().degree() == 1 && grid.v_count() == 2 {
                (2, grid.u_count())
            } else if net.u_knots().degree() == 1 && grid.u_count() == 2 {
                (grid.v_count(), 2)
            } else {
                return false;
            };
            let pair = |i: usize| {
                if across == 2 {
                    (grid.get(i, 0), grid.get(i, 1))
                } else {
                    (grid.get(0, i), grid.get(1, i))
                }
            };
            let count = if across == 2 { along } else { across };
            let mut rising: Option<bool> = None;
            for i in 0..count {
                let (Some(p), Some(q)) = pair(i) else {
                    return false;
                };
                if p.weight != q.weight || p.weight <= 0.0 {
                    return false;
                }
                let (p, q) = (p.point(), q.point());
                let ((up, from_p), (down, from_q)) = (moved(p), moved(q));
                let up = from_p && up.distance(q) <= eta;
                let down = from_q && down.distance(p) <= eta;
                let this = match (up, down) {
                    (true, false) => true,
                    (false, true) => false,
                    _ => return false,
                };
                if rising.is_some_and(|r| r != this) {
                    return false;
                }
                rising = Some(this);
            }
            rising.is_some()
        }
        _ => false,
    }
}

/// Whether every face of the solid but `slab`'s own stands clear of the
/// slab, which lies on side `side` of that face, as the module states,
/// `reach` past both their tolerances.
fn clear(
    model: &Model,
    solid: &mut Solid,
    slab: &Slab,
    bounds: Aabb,
    reach: f64,
    side: f64,
    tol: Tolerances,
) -> OgeomResult<bool> {
    let lies = slab.lies;
    // How far a face on the host's surface may come along it toward the
    // slab for every point of it `reach` from the slab: on a plane, as far;
    // on a cylinder, a path along it from the foot of a point of the slab
    // to a point within `reach` of it, the longer by the ratio of the
    // radius to the slab's inner radius, under its root, and by at most a
    // quarter turn's arc over its chord.
    let spread = match lies {
        Lies::Plane { .. } => 1.0,
        Lies::Cylinder { radius, sense, .. } => {
            let inner = radius.min(radius + sense * side * slab.depth) - reach;
            if inner <= 0.0 {
                return Ok(false);
            }
            core::f64::consts::FRAC_PI_2 * (radius / inner).sqrt()
        }
    };
    let host_vertices: FastSet<TShapeId> = slab.vertices.iter().map(|(_, v)| v.node()).collect();
    let host_edges: FastSet<TShapeId> = slab.edges.iter().map(|(_, e)| e.node()).collect();
    for i in 0..solid.faces.len() {
        if i == slab.host {
            continue;
        }
        let face = solid.faces[i].clone();
        let (face_box, stated) = solid.face_box(model, i, tol)?;
        let on_surface = lies_of(model, &face).and_then(|other| {
            level(lies, other, tol)
                .is_some_and(|(at, _)| at.abs() <= tol.confusion())
                .then(|| drift(lies, other, &face_box))
        });
        if let Some(drift) = on_surface {
            // `G` stands within `drift` of the host's surface: a point of it
            // within `reach` of the slab has its foot on that surface within
            // `reach + drift`, and a point of its boundary stands within
            // `drift` of that boundary's foot.
            for walked in solid.loops[i].iter().flatten() {
                if host_edges.contains(&walked.edge.node()) {
                    continue;
                }
                let edge_box = edge_bounds(model, &walked.edge, tol)?;
                if edge_box.distance_to_box(&bounds) <= spread * (reach + stated + drift) + drift {
                    return Ok(false);
                }
            }
            continue;
        }
        let touches = solid.loops[i]
            .iter()
            .flatten()
            .any(|w| host_vertices.contains(&w.from) || host_vertices.contains(&w.to));
        if touches {
            return Ok(false);
        }
        if face_box.distance_to_box(&bounds) <= reach + stated
            && !beyond(
                model,
                &face,
                face_box,
                lies,
                slab.depth * side,
                reach + stated,
                tol,
            )
        {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Whether `face` stands clear of a slab reaching `rise` along the normal
/// of `lies` past `reach`, by where it lies: for a plane, every corner of
/// its box `face_box` farther than `reach` on the side the slab is not on,
/// the height over a plane being linear and so greatest over a box at a
/// corner; for a cylinder, `face` on a cylinder about the same axis whose
/// radius stands farther than `reach` from every radius the slab reaches.
/// Each measure moves no more than a point does.
fn beyond(
    model: &Model,
    face: &Shape,
    face_box: Aabb,
    lies: Lies,
    rise: f64,
    reach: f64,
    tol: Tolerances,
) -> bool {
    match lies {
        Lies::Plane { origin, outward } => {
            let side = rise.signum();
            let toward = face_box
                .corners()
                .iter()
                .map(|c| side * outward.dot(*c - origin))
                .fold(f64::NEG_INFINITY, f64::max);
            toward < -reach
        }
        Lies::Cylinder { .. } => lies_of(model, face)
            .and_then(|other| level(lies, other, tol))
            .is_some_and(|(at, _)| at < rise.min(0.0) - reach || at > rise.max(0.0) + reach),
    }
}

/// A box holding the slab: its own conservative box, and on a cylinder
/// the box of its faces' chart boxes and its walls' nets, widened by
/// `stated`. A solid lies within the box of its faces; a face on a
/// cylinder within the box of its edges' pcurves lifted to it, every
/// coordinate in space being linear along the axis at each angle, so that
/// over each line of the face along the axis it is greatest and least at
/// the face's boundary; and a net within the hull of its control points.
fn slab_bounds(model: &Model, slab: &Slab, stated: f64, tol: Tolerances) -> OgeomResult<Aabb> {
    let own = ogeom_algo::shape_bounds(model, &slab.lump, tol)?;
    if matches!(slab.lies, Lies::Plane { .. }) {
        return Ok(own);
    }
    let mut bound = Aabb::EMPTY;
    for face in model.children_of(&model.children_of(&slab.lump)?[0])? {
        let found = match surface_of(model, &face) {
            Some(SurfaceGeometry::Cylinder(_)) => cylinder_face_bounds(model, &face, tol),
            Some(SurfaceGeometry::BSpline(net)) => net_bounds(net),
            _ => None,
        };
        let Some(found) = found else {
            return Ok(own);
        };
        let widened = model.tolerance_of(&face)?.map_or(0.0, |t| t.get());
        bound = bound.union(&found.expanded(widened));
    }
    Ok(own.intersection(&bound.expanded(stated)))
}

/// A box holding an edge: its conservative box, and where its curve is a
/// pcurve on a cylinder, the box of that pcurve's chart window lifted to
/// it, widened by the edge's tolerance.
fn edge_bounds(model: &Model, edge: &Shape, tol: Tolerances) -> OgeomResult<Aabb> {
    let own = ogeom_algo::shape_bounds(model, edge, tol)?;
    let Some((ogeom_geom::Curve::OnSurface(on), range, widened)) = curve_of(model, edge) else {
        return Ok(own);
    };
    let SurfaceGeometry::Cylinder(cylinder) = on.surface() else {
        return Ok(own);
    };
    let cylinder = cylinder.cylinder();
    let Some(window) = chart_window(on.pcurve(), range, tol) else {
        return Ok(own);
    };
    let radius = cylinder.radius();
    Ok(own.intersection(&sector_bounds(&cylinder, (radius, radius), window).expanded(widened)))
}

/// The box of a face on a cylinder at no placement from its edges' pcurves
/// on its surface; `None` where an edge has none there, or is a seam.
fn cylinder_face_bounds(model: &Model, face: &Shape, tol: Tolerances) -> Option<Aabb> {
    let NodeData::Face(data) = model.node(face)?.data() else {
        return None;
    };
    let Some(SurfaceGeometry::Cylinder(surface)) = surface_of(model, face) else {
        return None;
    };
    let cylinder = surface.cylinder();
    let mut window: Option<((f64, f64), (f64, f64))> = None;
    for wire in model.node(face)?.children() {
        for edge in model.node(wire)?.children() {
            let held = model.node(edge)?.data().as_edge()?;
            let mut found = None;
            for repr in &held.representations {
                match repr {
                    EdgeRepr::PCurve {
                        curve,
                        surface,
                        location,
                        range,
                    } if *surface == data.surface && location.is_identity() => {
                        found = Some((model.geometry().pcurve(*curve)?, *range));
                    }
                    EdgeRepr::Seam { surface, .. } if *surface == data.surface => return None,
                    _ => {}
                }
            }
            let (pcurve, range) = found?;
            let ((u0, u1), (v0, v1)) = chart_window(pcurve, range, tol)?;
            window = Some(match window {
                None => ((u0, u1), (v0, v1)),
                Some(((a0, a1), (b0, b1))) => ((a0.min(u0), a1.max(u1)), (b0.min(v0), b1.max(v1))),
            });
        }
    }
    let radius = cylinder.radius();
    Some(sector_bounds(&cylinder, (radius, radius), window?))
}

/// The box of a B-spline net's control points, which hold it in their hull
/// where every weight is positive.
fn net_bounds(net: &ogeom_geom::BSplineSurface) -> Option<Aabb> {
    let grid = net.grid();
    let mut points = Vec::with_capacity(grid.u_count() * grid.v_count());
    for i in 0..grid.u_count() {
        for j in 0..grid.v_count() {
            let p = grid.get(i, j)?;
            if p.weight <= 0.0 {
                return None;
            }
            points.push(p.point());
        }
    }
    Some(Aabb::of_points(&points))
}

/// The window of the chart `pcurve` covers over `range`, widened by the
/// parametric slack a surface clamps to its domain: a line's ends, or a
/// B-spline's control points, which hold it in their hull where every
/// weight is positive.
fn chart_window(
    pcurve: &PlanarCurve,
    range: (f64, f64),
    tol: Tolerances,
) -> Option<((f64, f64), (f64, f64))> {
    let points: Vec<ogeom_math::Point2> = match pcurve {
        PlanarCurve::Line(_) => vec![
            pcurve.point_at(range.0, tol).ok()?,
            pcurve.point_at(range.1, tol).ok()?,
        ],
        PlanarCurve::BSpline(spline) => {
            let mut points = Vec::with_capacity(spline.control_points().len());
            for p in spline.control_points() {
                if p.weight <= 0.0 {
                    return None;
                }
                points.push(p.point());
            }
            points
        }
        _ => return None,
    };
    let slack = tol.parametric();
    let mut window = (
        (f64::INFINITY, f64::NEG_INFINITY),
        (f64::INFINITY, f64::NEG_INFINITY),
    );
    for p in points {
        if !(p.x.is_finite() && p.y.is_finite()) {
            return None;
        }
        window.0 = (window.0.0.min(p.x - slack), window.0.1.max(p.x + slack));
        window.1 = (window.1.0.min(p.y - slack), window.1.1.max(p.y + slack));
    }
    window.0.0.is_finite().then_some(window)
}

/// The box of the part of the space about `cylinder`'s axis between the
/// radii `radii`, at the angles and heights of the chart window `window`:
/// over each angle the coordinates are linear in the radius, and over each
/// radius they are greatest and least at the window's ends or where the
/// angle crosses an axis of the frame, so the box of those points is the
/// part's in the frame, and that box carried into space holds it.
fn sector_bounds(
    cylinder: &ogeom_math::Cylinder,
    radii: (f64, f64),
    ((u0, u1), (v0, v1)): ((f64, f64), (f64, f64)),
) -> Aabb {
    let quarter = core::f64::consts::FRAC_PI_2;
    let mut angles = vec![u0, u1];
    if u1 - u0 >= core::f64::consts::TAU {
        angles.extend([0.0, quarter, 2.0 * quarter, 3.0 * quarter]);
    } else {
        let mut k = (u0 / quarter).ceil();
        while k * quarter <= u1 {
            angles.push(k * quarter);
            k += 1.0;
        }
    }
    let frame = cylinder.frame();
    let (x, y, z) = (frame.x().vector(), frame.y().vector(), frame.z().vector());
    let (mut low, mut high) = (
        (f64::INFINITY, f64::INFINITY),
        (f64::NEG_INFINITY, f64::NEG_INFINITY),
    );
    for angle in angles {
        let (sin, cos) = angle.sin_cos();
        for radius in [radii.0, radii.1] {
            let (a, b) = (radius * cos, radius * sin);
            low = (low.0.min(a), low.1.min(b));
            high = (high.0.max(a), high.1.max(b));
        }
    }
    let mut corners = Vec::with_capacity(8);
    for a in [low.0, high.0] {
        for b in [low.1, high.1] {
            for c in [v0, v1] {
                corners.push(frame.origin() + x * a + y * b + z * c);
            }
        }
    }
    Aabb::of_points(&corners)
}
