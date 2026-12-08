//! A union with slabs that sit on planar faces of the solid, or a cut by
//! slabs sunk into it from them, made by taking out the faces they cover
//! rather than by the general fuse.
//!
//! A slab is a solid swept from a planar face along that face's normal: a
//! base face, a far face on the parallel plane a depth `h` from it, and one
//! wall over each edge of the base, the edge swept across to the far face.
//! A sheet thickened one way is one. Where the base is the exact copy of a
//! face `F` of the solid (the same plane, bounded by edges whose curves,
//! ranges and end points are the same to the bit), faced the other way for
//! a slab standing on `F` and the same way for one sunk from it, and where
//! nothing else of the solid comes near it, the boolean is known without
//! intersecting anything: `F` and the base go, the walls stand on `F`'s
//! edges, and every other face stays.
//!
//! Each condition is checked, and where one fails the boolean is not made
//! here. With `n` the outward normal of `F`, `g` the height above `F`'s
//! plane along it, and `s` the side the slab lies on (`+1` standing, `-1`
//! sunk):
//!
//! - The far face is a plane facing `s n` at `g = s h`, `h` past the reach
//!   the boolean welds. Every other face but the base is a wall of four
//!   edges: an edge of the base, an edge of the far face, and two straight
//!   risers from a vertex of the base to the vertex of the far face `s h n`
//!   from it. The wall's surface is a plane through `n`, a cylinder about
//!   `n`, or a B-spline net of two rows, linear across, each control point
//!   of one row the one of the other moved by `s h n`, that row on `F`'s
//!   plane. Each is swept along `n`: a plane through `n` meets `F`'s plane
//!   and the far face's in two lines, a cylinder about `n` in two arcs, and
//!   the net is a curve moved along `n`. So each wall is its base edge
//!   swept by `s h n`, the far face is the base moved so, and the slab is
//!   the prism over `F`'s region between `g = 0` and `g = s h`, every
//!   description within the tolerance it states.
//! - Every face of the solid but `F` stands clear of the slab past the
//!   boolean's reach and both tolerances, or lies on `F`'s plane. A face off
//!   that plane may share no vertex with `F`, and stands clear by its box,
//!   or by its box on the other side of `F`'s plane from the slab. A face on
//!   the plane meets the prism only where it meets `F`'s region in the
//!   plane, which two faces of a solid do only along their shared boundary;
//!   each of its edges `F` does not share stands clear by its box, so it
//!   comes within reach of the prism nowhere else.
//! - Slabs stand apart from each other past that reach, each on a face of
//!   its own.
//!
//! The prism's inside then meets no face of the solid. Beside `F` the
//! solid is on the side against `n` and the outside on the side along it,
//! so a standing prism lies wholly outside the solid and a sunk one wholly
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
//! edge on its wall, so the two record the same history.

use ogeom_algo::{Built, History};
use ogeom_core::{FastMap, FastSet, OgeomResult, Tolerance, Tolerances};
use ogeom_geom::SurfaceGeometry;
use ogeom_math::{Aabb, Point, Vector};
use ogeom_topo::{EdgeRepr, Model, NodeData, Orientation, Shape, ShapeType, TShapeId};

use super::{Copies, Solid, curve_of, lumps, plane_of, read_solid, vertex_at};

/// A slab read on a face of the solid: the slab, the face it stands on or
/// is sunk from, its base, and each edge and vertex of the base with the
/// one of the face it copies.
struct Slab {
    lump: Shape,
    host: usize,
    base: Shape,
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
    // Each lump's box and the widest tolerance anything of it states.
    let mut boxes = Vec::with_capacity(lumps.len());
    for lump in &lumps {
        boxes.push((
            ogeom_algo::shape_bounds(model, lump, tol)?,
            widest_stated(model, lump)?,
        ));
    }
    for i in 0..boxes.len() {
        for j in i + 1..boxes.len() {
            if boxes[i].0.distance_to_box(&boxes[j].0) <= weld + boxes[i].1 + boxes[j].1 {
                return Ok(None);
            }
        }
    }
    let mut slabs: Vec<Slab> = Vec::with_capacity(lumps.len());
    for (lump, (bounds, stated)) in lumps.iter().zip(&boxes) {
        let Some(slab) = read_slab(model, &solid, lump, side, tol)? else {
            return Ok(None);
        };
        if slabs.iter().any(|s| s.host == slab.host)
            || !clear(model, &mut solid, &slab, *bounds, weld + stated, side, tol)?
        {
            return Ok(None);
        }
        slabs.push(slab);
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
            if aside_b.contains(&face.node()) && !is_far(model, &face, slab)? {
                return Ok(None);
            }
        }
    }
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
        for wire in model.node(face).map_or(&[][..], |n| n.children()).to_vec() {
            let mut edges = Vec::new();
            for edge in model.node(&wire).map_or(&[][..], |n| n.children()).to_vec() {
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
        // The general fuse records a face it turns as modified, one it keeps
        // facing its way as copied.
        if *turned {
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

/// Whether `face` of a slab standing on a face is its far face: a plane
/// facing the way the face it stands on does, other than its base.
fn is_far(model: &Model, face: &Shape, slab: &Slab) -> OgeomResult<bool> {
    if face.is_same(&slab.base) {
        return Ok(false);
    }
    let (Some((_, _, up)), Some((_, _, own))) =
        (plane_of(model, &slab.base), plane_of(model, face))
    else {
        return Ok(false);
    };
    Ok((own + up).magnitude() <= 1e-12)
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
        if plane_of(model, face).is_none() {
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
    let Some((_, origin, outward)) = plane_of(model, &solid.faces[host]) else {
        return Ok(None);
    };
    let n = outward;
    let g = |p: Point| n.dot(p - origin);
    let base_edges: FastSet<TShapeId> = edges.iter().map(|(e, _)| e.node()).collect();
    // The far face: one plane facing along `side n` at a depth `h` past the
    // weld.
    let mut far: Option<(usize, f64)> = None;
    for (j, face) in own.faces.iter().enumerate() {
        if j == k {
            continue;
        }
        let Some((_, at, facing)) = plane_of(model, face) else {
            continue;
        };
        if (facing - n * side).magnitude() > eta {
            continue;
        }
        if far.is_some() {
            return Ok(None);
        }
        far = Some((j, side * g(at)));
    }
    let Some((t, h)) = far else {
        return Ok(None);
    };
    if h <= crate::sub_shapes::reach(tol) + eta {
        return Ok(None);
    }
    let far_edges: FastSet<TShapeId> = own.loops[t]
        .iter()
        .flatten()
        .map(|w| w.edge.node())
        .collect();
    let lift = n * (side * h);
    // Every other face a wall: four edges, one of the base, one of the far
    // face and two risers `h` long along `n`, on a surface swept along `n`.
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
            } else if is_riser(model, &walked.edge, lift, &base_vertices(&vertices), eta)? {
                risers += 1;
            } else {
                return Ok(None);
            }
        }
        if (low, high, risers) != (1, 1, 2) {
            return Ok(None);
        }
        if !swept(surface_of(model, &own.faces[j]), n, origin, lift, eta) {
            return Ok(None);
        }
    }
    let mut vertices: Vec<(Shape, Shape)> = vertices.into_values().collect();
    vertices.sort_by_key(|(v, _)| v.node());
    Ok(Some(Slab {
        lump: lump.clone(),
        host,
        base,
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

/// Whether `edge` is a riser: a straight edge from a vertex of the base to
/// the point `lift` from it.
fn is_riser(
    model: &Model,
    edge: &Shape,
    lift: Vector,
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
    Ok(
        if base.contains(&first.node()) && !base.contains(&last.node()) {
            (q - p - lift).magnitude() <= eta
        } else if base.contains(&last.node()) && !base.contains(&first.node()) {
            (p - q - lift).magnitude() <= eta
        } else {
            false
        },
    )
}

/// Whether `surface` is swept along `n`: a plane through `n`, a cylinder
/// about `n`, or a net of two rows linear across, one row on the plane
/// through `origin` normal to `n` and the other it moved by `lift`, row by
/// row within `eta`.
fn swept(
    surface: Option<&SurfaceGeometry>,
    n: Vector,
    origin: Point,
    lift: Vector,
    eta: f64,
) -> bool {
    match surface {
        Some(SurfaceGeometry::Plane(plane)) => plane.plane().normal().vector().dot(n).abs() <= eta,
        Some(SurfaceGeometry::Cylinder(cylinder)) => {
            cylinder
                .cylinder()
                .axis()
                .direction
                .vector()
                .cross(n)
                .magnitude()
                <= eta
        }
        Some(SurfaceGeometry::BSpline(net)) => {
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
                let up = (q - p - lift).magnitude() <= eta && n.dot(p - origin).abs() <= eta;
                let down = (p - q - lift).magnitude() <= eta && n.dot(q - origin).abs() <= eta;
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
    let eta = tol.confusion();
    let Some((_, origin, n)) = plane_of(model, &solid.faces[slab.host]) else {
        return Ok(false);
    };
    let host_vertices: FastSet<TShapeId> = slab.vertices.iter().map(|(_, v)| v.node()).collect();
    let host_edges: FastSet<TShapeId> = slab.edges.iter().map(|(_, e)| e.node()).collect();
    for i in 0..solid.faces.len() {
        if i == slab.host {
            continue;
        }
        let face = solid.faces[i].clone();
        let (face_box, stated) = solid.face_box(model, i, tol)?;
        let on_plane = plane_of(model, &face).is_some_and(|(_, at, facing)| {
            facing.cross(n).magnitude() <= eta && n.dot(at - origin).abs() <= eta
        });
        if on_plane {
            for walked in solid.loops[i].iter().flatten() {
                if host_edges.contains(&walked.edge.node()) {
                    continue;
                }
                let edge_box = ogeom_algo::shape_bounds(model, &walked.edge, tol)?;
                if edge_box.distance_to_box(&bounds) <= reach + stated {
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
        // How far the face's box reaches toward the slab's side of the
        // plane: below `-reach`, it lies wholly on the other side.
        let toward = face_box
            .corners()
            .iter()
            .map(|c| side * n.dot(*c - origin))
            .fold(f64::NEG_INFINITY, f64::max);
        if face_box.distance_to_box(&bounds) <= reach + stated && toward >= -(reach + stated) {
            return Ok(false);
        }
    }
    Ok(true)
}
