//! A union with slabs that sit on planar, cylindrical or conical faces of
//! the solid, or a cut by slabs sunk into it from them, made by taking out the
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
//! where `F` faces away from it; over a cone of half angle `a`, the
//! distance from the cone's line in the half plane through the axis, read
//! as [`level`] states), and `s` the side the slab lies on (`+1` standing,
//! `-1` sunk):
//!
//! - The far face lies on the surface at `g = s h` facing `s n`: a parallel
//!   plane, a cylinder about the same axis, or a cone about the same axis
//!   leaning the same way, its face on the nappe away from the apex. `h` is past the reach the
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
//!   a point that stands still. Over a cone it is a net of two rows, linear
//!   across with the weights of each column equal, one row a curve on the
//!   cone and the other that curve moved by `s h n`, which [`cone_swept`]
//!   proves from polynomial identities on the rows' Bezier coefficients
//!   within the confusion distance. Each wall is then its first row swept along
//!   `n` to the far surface: a plane through `n` meets two parallel planes
//!   in two lines, a cylinder about `n` in two arcs, the net over a plane
//!   is a curve moved along `n`, and the net over a cylinder or a cone
//!   holds, at each parameter along it, the segment from its first row's
//!   point along the normal there. The first row is the base's edge within the tolerance the
//!   edge states, so the slab is the region between `g = 0` and `g = s h`
//!   over `F`, every description within the tolerance it states.
//! - Every face of the solid but `F` stands clear of the slab past the
//!   boolean's reach and both tolerances, or lies on `F`'s surface. A face
//!   off that surface may share no vertex with `F`, and stands clear by its
//!   box, or lies beyond the slab across `g`: over a plane, its box on the
//!   other side of the plane from the slab; over a cylinder, on a cylinder
//!   about the same axis whose radius is past the slab's; over a cone, on
//!   the far nappe of a cone about the same axis leaning the same way whose
//!   level is past the slab's. `g` changes no more than a point moves, so
//!   either way it is farther than the reach.
//!   A face on the surface meets the region only where it meets `F` within
//!   the surface, which two faces of a solid do only along their shared
//!   boundary; each of its edges `F` does not share stands clear by its
//!   box, so it comes within reach of the region nowhere else. Over a
//!   cylinder or a cone that box is farther by a factor: from a point `q`
//!   of the face within reach `r` of a point `p` of the region to the foot
//!   `p'` of `p` is at most `r` times the root of `F`'s greatest radius over
//!   the slab's inner radius. Turned about the axis into the half plane of
//!   `p`, `q` lies on the surface's line there, onto which `p'` is `p`'s
//!   nearest point, so no farther from `p'` than from `p` in that plane; the
//!   part of the distance across the half planes grows with the product of
//!   the two radii, by `rho(p') / rho(p)`. A path along the surface between
//!   `p'` and `q` is at most a quarter turn's arc over its chord longer: on
//!   a cone, the surface unrolled flat, the straight line between them
//!   turns by the sine of the half angle times their angle apart, at most
//!   half a turn, and its length over the chord is at most that of a
//!   circle's arc.
//!   Only a face on the same cone, its axis, reference circle and lean equal
//!   to the bit, is read on a cone's surface; one on another cone near it is
//!   refused.
//! - Slabs stand apart from each other past that reach, each on a face of
//!   its own: by their boxes, or, for two on one surface, by their walls'
//!   boxes, two such slabs coming nearest each other on their walls.
//!
//! The boxes are sound. Over a cylinder or a cone an edge lying on it is
//! boxed from its pcurve's chart window lifted to the surface, the base
//! and the far face from their edges' pcurves (each coordinate is linear
//! along the axis at each angle, so it is greatest and least on the face's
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
//! middle as the general fuse cuts one holding a single vertex (an edge of
//! `F` once it holds the wall's images, its halves on both faces), its
//! faces recorded as modified. A face with a corner at a junction the
//! general fuse makes at a wide vertex is recorded as modified too, so the
//! two record the same history. The junctions are read from the edges the
//! general fuse gathers, and a face whose record a merge or a junction
//! from its paves could change is left to it.

use ogeom_algo::{Built, History};
use ogeom_core::{FastMap, FastSet, OgeomResult, Tolerance, Tolerances};
use ogeom_geom::{Curve2d as _, Curve3d as _, PlanarCurve, SurfaceGeometry};
use ogeom_math::{Aabb, Point, Vector};
use ogeom_topo::{EdgeRepr, Model, NodeData, Orientation, Shape, ShapeType, TShapeId};

use super::{
    Copies, Lies, Solid, cone_lies, curve_of, cylinder_lies, lumps, plane_of, read_solid, vertex_at,
};

/// A slab read on a face of the solid: the slab, the face it stands on or
/// is sunk from and the surface that face lies on, its base, its far face
/// and depth, the least distance from the axis its region reaches on a
/// cylinder or a cone (infinite on a plane) and the greatest its host face
/// reaches, and each edge and vertex of the base with the one of the face
/// it copies.
struct Slab {
    lump: Shape,
    host: usize,
    lies: Lies,
    base: Shape,
    far: Shape,
    depth: f64,
    inner: f64,
    outer: f64,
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
    let mut walls: Vec<Option<Vec<WallBox>>> = vec![None; slabs.len()];
    for i in 0..boxes.len() {
        for j in i + 1..boxes.len() {
            let within = weld + boxes[i].1 + boxes[j].1;
            if boxes[i].0.distance_to_box(&boxes[j].0) <= within
                && !walls_apart(
                    model,
                    &solid,
                    &slabs,
                    &mut walls,
                    (boxes[i].1, boxes[j].1),
                    (i, j),
                    within,
                    tol,
                )?
            {
                return Ok(None);
            }
        }
    }
    // Each slab's face of the solid has its edges' curves and ranges on
    // the slab's base, so in the slab, and each such edge, as `clear`
    // reads it, within its tolerance of its curve. Where two slabs stand
    // farther apart than `clear` asks of the edges of a face on either's
    // host surface (each a face lying on that surface, its tolerance
    // within the widest the solid states) and that widest tolerance, each
    // one's edges stand that far from the other.
    let widest = widest_stated(model, a)?;
    let margins: Vec<Option<f64>> = slabs
        .iter()
        .zip(&boxes)
        .map(|(slab, (_, stated))| {
            let reach = weld + stated;
            spread_of(slab, reach)
                .map(|spread| spread.mul_add(reach + widest, widest) + tol.confusion())
        })
        .collect();
    let mut far: Vec<FastSet<TShapeId>> = vec![FastSet::default(); slabs.len()];
    for i in 0..slabs.len() {
        for j in i + 1..slabs.len() {
            let (Some(one), Some(other)) = (margins[i], margins[j]) else {
                continue;
            };
            let within = one.max(other);
            if boxes[i].0.distance_to_box(&boxes[j].0) <= within
                && walls_apart(
                    model,
                    &solid,
                    &slabs,
                    &mut walls,
                    (boxes[i].1, boxes[j].1),
                    (i, j),
                    within,
                    tol,
                )?
            {
                far[i].extend(slabs[j].edges.iter().map(|(_, e)| e.node()));
                far[j].extend(slabs[i].edges.iter().map(|(_, e)| e.node()));
            }
        }
    }
    for ((slab, (bounds, stated)), far) in slabs.iter().zip(&boxes).zip(&far) {
        if !clear(
            model,
            &mut solid,
            slab,
            *bounds,
            weld + stated,
            side,
            far,
            tol,
        )? {
            return Ok(None);
        }
    }
    // Where the general fuse's sections may end on a loose edge, a pave
    // junction of its own may stand.
    let mut loose = Vec::new();
    for slab in &slabs {
        let Some(found) = loose_corners(model, &solid, slab, tol)? else {
            return Ok(None);
        };
        loose.extend(found);
    }
    // The faces the general fuse would set aside, which it passes through as
    // they stand: none is a slab's face of the solid, a base or a wall, nor
    // holds an edge of a slab's face of the solid. A cut sets aside none of
    // a slab's faces, which would then leave the result.
    let mut aside_a: FastSet<TShapeId> = FastSet::default();
    let mut aside_b: FastSet<TShapeId> = FastSet::default();
    let mut holes: Holes = FastMap::default();
    if let Some(sides) = crate::aside::set_aside(model, a, b, tol)? {
        aside_a.extend(sides[0].faces.iter().map(|(f, _)| f.node()));
        aside_b.extend(sides[1].faces.iter().map(|(f, _)| f.node()));
        for side in &sides {
            holes.extend(side.holes.iter().map(|(k, h)| (k.clone(), h.clone())));
        }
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
    // solid has its edges cut below, once each holds its base's images on
    // the walls.
    let held_edges: FastSet<TShapeId> = slabs
        .iter()
        .flat_map(|s| s.edges.iter().map(|(_, held)| held.node()))
        .collect();
    let aside: Vec<bool> = solid
        .faces
        .iter()
        .map(|f| aside_a.contains(&f.node()))
        .collect();
    let Some(mut halves) =
        super::ring::halved(model, &solid, &aside, &held_edges, &mut copies, tol)?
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
            standing.insert(own.node(), held.clone());
            // A closed edge is cut as the general fuse cuts the one edge the
            // face and the base's merge into, its halves on the walls too.
            let Some((first, last)) = ogeom_algo::edge_vertices(model, held)? else {
                return Ok(None);
            };
            if first.node() == last.node() {
                let start = copies.vertex(model, &first)?;
                let Some(parts) = super::ring::halve(model, &copy, start, tol)? else {
                    return Ok(None);
                };
                halves.insert(own.node(), parts.clone());
                halves.insert(held.node(), parts);
            } else {
                copies.edges.insert(held.node(), copy);
            }
        }
        // Every other closed edge of a slab's face made again, cut as the
        // solid's are; `None` where a face set aside keeps it whole.
        for face in model.children_of(&model.children_of(&slab.lump)?[0])? {
            if face.node() == slab.base.node() || aside_b.contains(&face.node()) {
                continue;
            }
            for wire in model.children_of(&face)? {
                for edge in model.children_of(&wire)? {
                    let id = edge.node();
                    if halves.contains_key(&id) || standing.contains_key(&id) {
                        continue;
                    }
                    let edge = edge.oriented(Orientation::Forward);
                    let Some((first, last)) = ogeom_algo::edge_vertices(model, &edge)? else {
                        return Ok(None);
                    };
                    if first.node() != last.node() {
                        continue;
                    }
                    if copies.kept.contains(&id) {
                        return Ok(None);
                    }
                    let start = copies.vertex(model, &first)?;
                    let Some(parts) = super::ring::halve(model, &edge, start, tol)? else {
                        return Ok(None);
                    };
                    halves.insert(id, parts);
                }
            }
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
    let aside_any = |f: &Shape| aside_a.contains(&f.node()) || aside_b.contains(&f.node());
    let gathered: Vec<Shape> = every
        .iter()
        .filter(|(f, _)| !aside_any(f))
        .map(|(f, _)| f.clone())
        .collect();
    let set_aside: Vec<Shape> = every
        .iter()
        .filter(|(f, _)| aside_any(f))
        .map(|(f, _)| f.clone())
        .collect();
    let Some(junctions) = Junctions::of(model, &gathered, &set_aside, &holes, tol)? else {
        return Ok(None);
    };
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
        // The general fuse records a face it turns, whose closed edge it
        // cuts, or with a corner at a junction, as modified, and one it keeps
        // whole facing its way as copied.
        let Some(at_junction) = junctions.holds(model, face, tol)? else {
            return Ok(None);
        };
        if *turned || halved || at_junction {
            history.modify(face, image.clone());
        } else {
            if near_loose(model, face, &loose)? {
                return Ok(None);
            }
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

/// The holes of each gathered plane the general fuse leaves out of its
/// arrangement, by the face's node and placement.
type Holes = FastMap<ogeom_topo::SameKey, std::sync::Arc<[crate::aside::Hole]>>;

/// The junctions the general fuse makes at the vertices of the faces it
/// gathers: each end of each edge it gathers of such a face, as far as its
/// vertex's tolerance reaches past the confusion distance, where that is
/// more than ten confusions and no vertex of an edge the gathered faces
/// share with faces set aside stands within it; merged as the general fuse
/// merges them. The general fuse records a face whose corner stands at one
/// as modified even where it keeps the face whole.
///
/// The edges are the ones the general fuse gathers of each face: each once,
/// however often the face's wires walk it (a seam twice), less the wires
/// of the holes it leaves out and the face's slits. Each junction merged
/// from several keeps how far its centre stands from its farthest member,
/// by which a merge the general fuse makes of one more or one fewer member
/// may move it.
struct Junctions {
    list: Vec<crate::pieces::Junction>,
    spread: Vec<f64>,
    bins: crate::bins::Bins,
}

impl Junctions {
    /// Those of `gathered`, beside the faces `aside`; `None` where an edge
    /// or a vertex stands at a placement.
    fn of(
        model: &Model,
        gathered: &[Shape],
        aside: &[Shape],
        holes: &Holes,
        tol: Tolerances,
    ) -> OgeomResult<Option<Self>> {
        let eta = tol.confusion();
        let mut each = Vec::with_capacity(gathered.len());
        for face in gathered {
            let Some(edges) = gathered_edges(model, face, holes, tol)? else {
                return Ok(None);
            };
            each.push(edges);
        }
        let mut held: FastSet<TShapeId> = FastSet::default();
        for edge in each.iter().flatten() {
            held.insert(edge.node());
        }
        let mut kept: Vec<Point> = Vec::new();
        for face in aside {
            for edge in ogeom_topo::explore_unique(model, face, ShapeType::Edge)? {
                if held.contains(&edge.node()) {
                    for vertex in model.children_of(&edge)? {
                        let Some((at, _)) = vertex_at(model, &vertex) else {
                            return Ok(None);
                        };
                        kept.push(at);
                    }
                }
            }
        }
        let mut list = Vec::new();
        for edge in each.iter().flatten() {
            let Some((curve, range, _)) = curve_of(model, &edge.oriented(Orientation::Forward))
            else {
                return Ok(None);
            };
            let (a, b) = (curve.point_at(range.0, tol)?, curve.point_at(range.1, tol)?);
            let mut ends = [(a, eta), (b, eta)];
            for vertex in model.children_of(edge)? {
                let Some((at, own)) = vertex_at(model, &vertex) else {
                    return Ok(None);
                };
                let k = usize::from(at.distance(b) < at.distance(a));
                ends[k].1 = ends[k].1.max(own);
            }
            for (at, radius) in ends {
                if radius > eta * 10.0 && !kept.iter().any(|p| p.distance(at) <= radius) {
                    list.push(crate::pieces::Junction {
                        at,
                        reach: radius,
                        onto_vertex: false,
                        vertex: None,
                        found: 0.0,
                    });
                }
            }
        }
        let members = list.clone();
        let list = crate::pieces::merge_junctions(list);
        // A merged junction's ball holds each of its members' balls, and no
        // other member's: a member outside every ball it overlaps would
        // have merged with it.
        let spread = list
            .iter()
            .map(|j| {
                members
                    .iter()
                    .filter(|m| j.at.distance(m.at) + m.reach <= j.reach * (1.0 + 1e-12))
                    .map(|m| j.at.distance(m.at))
                    .fold(0.0_f64, f64::max)
            })
            .collect();
        let mut bins = crate::bins::Bins::new(eta * 1e2);
        for (index, j) in list.iter().enumerate() {
            bins.insert(j.at, index);
        }
        Ok(Some(Self { list, spread, bins }))
    }

    /// Whether a corner of `face` stands at a junction as the general fuse
    /// reads one, within the junction's reach and a floor of its own
    /// between a hundred confusions and three times the widest tolerance it
    /// takes as honest: `Some(true)` within the least floor, `Some(false)`
    /// past the greatest, `None` between, or where a vertex stands at a
    /// placement.
    fn holds(&self, model: &Model, face: &Shape, tol: Tolerances) -> OgeomResult<Option<bool>> {
        if self.list.is_empty() {
            return Ok(Some(false));
        }
        let least = tol.confusion() * 1e2;
        let most = least.max(3.0 * crate::sections::honest(f64::INFINITY, tol));
        let widest = self.list.iter().map(|j| j.reach).fold(0.0_f64, f64::max);
        let far = self.spread.iter().copied().fold(0.0_f64, f64::max);
        let mut near = Vec::new();
        let mut doubt = false;
        for vertex in ogeom_topo::explore_unique(model, face, ShapeType::Vertex)? {
            let Some((at, _)) = vertex_at(model, &vertex) else {
                return Ok(None);
            };
            let candidates: Vec<usize> = if self.bins.near_into(at, widest + most + far, &mut near)
            {
                near.clone()
            } else {
                (0..self.list.len()).collect()
            };
            for i in candidates {
                let (j, spread) = (&self.list[i], self.spread[i]);
                let apart = j.at.distance(at);
                if apart + spread <= j.reach + least {
                    return Ok(Some(true));
                }
                doubt |= apart <= j.reach + most + spread;
            }
        }
        Ok((!doubt).then_some(false))
    }
}

/// The corners of `slab` where the general fuse may make a junction from
/// its paves, each with how far one could reach: each vertex of the slab's
/// face of the solid at which an edge is tolerant past a hundred
/// confusions, an edge of the slab from its base or an edge of the solid.
/// The general fuse's sections there run along the face's edges and end
/// at its corners, and a section ending on such an edge makes a junction
/// reaching twice the edge's tolerance past the paves' spread and
/// honesty, which are not read here: the reach is taken as four times
/// that floor past the band [`Junctions::holds`] doubts. `None` where a
/// vertex stands at a placement.
fn loose_corners(
    model: &Model,
    solid: &Solid,
    slab: &Slab,
    tol: Tolerances,
) -> OgeomResult<Option<Vec<(Point, f64)>>> {
    let floor = tol.confusion() * 1e2;
    let stated = |edge: &Shape| -> OgeomResult<f64> {
        Ok(model.tolerance_of(edge)?.map_or(0.0, |t| t.get()))
    };
    let mut widest: FastMap<TShapeId, f64> = FastMap::default();
    let base: FastMap<TShapeId, TShapeId> = slab
        .vertices
        .iter()
        .map(|(mine, theirs)| (mine.node(), theirs.node()))
        .collect();
    for edge in ogeom_topo::explore_unique(model, &slab.lump, ShapeType::Edge)? {
        for vertex in model.children_of(&edge)? {
            if let Some(host) = base.get(&vertex.node()) {
                let most = widest.entry(*host).or_insert(0.0);
                *most = most.max(stated(&edge)?);
            }
        }
    }
    for walked in solid.loops.iter().flatten().flatten() {
        for end in [walked.from, walked.to] {
            if let Some(most) = widest.get_mut(&end) {
                *most = most.max(stated(&walked.edge)?);
            }
        }
    }
    let most = floor.max(3.0 * crate::sections::honest(f64::INFINITY, tol));
    let mut out = Vec::new();
    for (_, vertex) in &slab.vertices {
        let Some(&edge) = widest.get(&vertex.node()) else {
            continue;
        };
        if edge <= floor {
            continue;
        }
        let Some((at, own)) = vertex_at(model, vertex) else {
            return Ok(None);
        };
        out.push((at, 8.0 * edge.max(own) + most));
    }
    Ok(Some(out))
}

/// Whether a corner of `face` stands within reach of one of `loose`.
fn near_loose(model: &Model, face: &Shape, loose: &[(Point, f64)]) -> OgeomResult<bool> {
    if loose.is_empty() {
        return Ok(false);
    }
    for vertex in ogeom_topo::explore_unique(model, face, ShapeType::Vertex)? {
        let Some((at, _)) = vertex_at(model, &vertex) else {
            return Ok(true);
        };
        if loose.iter().any(|(p, reach)| p.distance(at) <= *reach) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// The edges of `face` the general fuse gathers, as `gather` reads them:
/// each once, less the wires of the holes `holes` holds for it and the
/// face's slits; `None` where the face stands at a placement or holds no
/// surface.
fn gathered_edges(
    model: &Model,
    face: &Shape,
    holes: &Holes,
    tol: Tolerances,
) -> OgeomResult<Option<Vec<Shape>>> {
    let Some(NodeData::Face(data)) = model.node(face).map(|n| n.data()) else {
        return Ok(None);
    };
    if !face.location().is_identity() || !data.location.is_identity() {
        return Ok(None);
    }
    let Some(surface) = model.geometry().surface(data.surface) else {
        return Ok(None);
    };
    let left = holes.get(&ogeom_topo::SameKey(face.clone()));
    let mut edges = match left {
        Some(left) if !left.is_empty() => {
            let wires = model.children_of(face)?;
            let mut seen: FastSet<TShapeId> = FastSet::default();
            let mut edges = Vec::new();
            for (k, wire) in wires.iter().enumerate() {
                if left.iter().any(|hole| hole.at == k) {
                    continue;
                }
                for edge in ogeom_topo::explore_unique(model, wire, ShapeType::Edge)? {
                    if seen.insert(edge.node()) {
                        edges.push(edge);
                    }
                }
            }
            edges
        }
        _ => ogeom_topo::explore_unique(model, face, ShapeType::Edge)?,
    };
    let slits = crate::gather::slits(model, face, surface, data.surface, tol)?;
    edges.retain(|edge| !slits.contains(&crate::gather::EdgeKey::of(edge)));
    Ok(Some(edges))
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

/// The surface `face` lies on where it is a plane, a cylinder or a cone at
/// no placement, facing the way the face does.
fn lies_of(model: &Model, face: &Shape) -> Option<Lies> {
    if let Some((_, origin, outward)) = plane_of(model, face) {
        return Some(Lies::Plane { origin, outward });
    }
    cylinder_lies(model, face).or_else(|| cone_lies(model, face))
}

/// The part of `v` square to the unit `axis`.
fn square_to(v: Vector, axis: Vector) -> Vector {
    v - axis * v.dot(axis)
}

/// The outward normal of `lies` at the foot of `p`: a plane's own, a
/// cylinder's radial direction through `p`, or a cone's normal in the half
/// plane through its axis and `p`, which is the same along every line of
/// that half plane square to the cone; `None` on the axis.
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
        Lies::Cone {
            origin,
            axis,
            half,
            sense,
            ..
        } => {
            let out = square_to(p - origin, axis);
            let length = out.magnitude();
            let (sin, cos) = half.sin_cos();
            (length > 0.0).then(|| (out * (cos / length) - axis * sin) * sense)
        }
    }
}

/// Where `other` lies parallel to `lies` (a plane parallel to a plane
/// within the confusion distance, a cylinder about the same axis as a
/// cylinder, its direction within the angular tolerance and a point of its
/// axis within the confusion distance, or a cone about an axis along the
/// same direction as a cone's, leaning the same way, its direction and its
/// lean equal to the bit and a point of its axis within the confusion
/// distance), the height of `other`'s
/// surface over `lies`'s along its outward normal, and `+1` where it faces
/// the way `lies` does, `-1` against it.
///
/// Over a cone of half angle `a`, in each half plane through its axis, the
/// height of a point at distance `rho` from the axis and `z` along it is
/// `(rho - r0) cos(a) - z sin(a)` times the facing: its distance from the
/// cone's line in that half plane, on the side its normal points to. Its
/// level sets are the cones about the axis leaning by `a`, and it changes
/// no more than a point moves. A lean apart by any angle parts the two
/// cones by that angle times the distance along the line, read through
/// `tan(a)` at a level, which grows without bound as `a` nears a right
/// angle; so only equal leans are read.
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
        (
            Lies::Cone {
                origin,
                axis,
                radius,
                half,
                sense,
            },
            Lies::Cone {
                origin: at,
                axis: along,
                radius: own,
                half: lean,
                sense: facing,
            },
        ) => {
            // The other cone's line in each half plane, read along this
            // axis: its axis may run the other way, turning its lean.
            let turn = along.dot(axis).signum();
            let shift = (at - origin).dot(axis);
            let parallel = (along == axis || along == -axis)
                && square_to(at - origin, axis).magnitude() <= eta
                && turn * lean == half;
            // Where the other cone's line meets this frame's level.
            let rho = own - turn * lean.tan() * shift;
            parallel.then_some((sense * (rho - radius) * half.cos(), facing * sense))
        }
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
        // A cone stands off another wherever their axes or leans part, so
        // only the same cone, its axis, reference circle and lean equal to
        // the bit, is read as one surface.
        (
            Lies::Cone {
                origin,
                axis,
                radius,
                half,
                ..
            },
            Lies::Cone {
                origin: at,
                axis: along,
                radius: own,
                half: lean,
                ..
            },
        ) if origin == at && axis == along && radius == own && half == lean => 0.0,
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
    // inside it, and stands off the axis. Over a cone the region's points
    // stand off the axis by their foot's radius, moved by `side h` along
    // the normal, whose part away from the axis is `cos(a)` times the
    // facing; the foot's radius is linear along the axis, so least and
    // greatest at the ends of the host's chart window.
    let (inner, outer) = match lies {
        Lies::Plane { .. } => (f64::INFINITY, f64::INFINITY),
        Lies::Cylinder { radius, sense, .. } => (radius.min(radius + sense * side * h), radius),
        Lies::Cone { half, sense, .. } => {
            let Some((least, most)) = cone_radii(model, &solid.faces[host], tol) else {
                return Ok(None);
            };
            (least + (sense * side * h).min(0.0) * half.cos(), most)
        }
    };
    if inner <= eta {
        return Ok(None);
    }
    // A far face on a cone lies on its nappe away from the slab's apex,
    // where the height over the host is its level.
    if matches!(lies, Lies::Cone { .. })
        && cone_radii(model, &own.faces[t], tol).is_none_or(|(least, _)| least <= eta)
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
        if !swept(surface_of(model, &own.faces[j]), lies, side * h, tol) {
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
        inner,
        outer,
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
/// first row, square to the axis. Over a cone, it is a net as
/// [`cone_swept`] reads it.
fn swept(surface: Option<&SurfaceGeometry>, lies: Lies, rise: f64, tol: Tolerances) -> bool {
    let eta = tol.confusion();
    if let (Some(SurfaceGeometry::BSpline(net)), Lies::Cone { .. }) = (surface, lies) {
        return cone_swept(net, lies, rise, tol);
    }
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
            Lies::Cone { .. } => (p, false),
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

/// The relative rounding a product [`cone_swept`] forms may take: far over
/// the few dozen roundings, each within the unit roundoff of the sizes of
/// the coefficients multiplied, that forming its Bernstein coefficients and
/// adding them take.
const ROUNDING: f64 = 1e-12;

/// The rounding, in units of roundoff per degree of a row plus one and of
/// the largest coordinate the rows hold, that forming `A`, `R` and `D`
/// from the net's points, the cone's origin and its sine, cosine and
/// tangent, cutting them into Bezier segments (each new coefficient a
/// convex mix of old ones, one mix per degree) and reading their parts
/// along and square to the axis may take: far over the dozen or so
/// roundings, each within the unit roundoff of that coordinate, they take.
const FORMING: f64 = 64.0;

/// Whether `net` is swept along the normal of the cone `lies` by `rise`:
/// a net of two rows linear across, the two control points of each column
/// of equal weight, one row `P` holding a curve on the cone and the other
/// `Q` it moved by `rise` along the cone's outward normal at each of its
/// points, both within `eta` (the confusion distance) once taken together.
///
/// The net's point at `(t, w)` is then `P(t) + w (Q(t) - P(t))`, the
/// columns' weights being equal. With `W` the rows' weight, `A` a row's
/// homogeneous point less the cone's origin times `W`, `Z` its part along
/// the axis `z` and `A'` its part square to it, `D` the second row's
/// homogeneous point less the first's, `R = r0 W + tan(a) Z` (the radius at
/// that height times `W`), and `k` the rise times the facing, the checks
/// are the polynomials
///
/// - `E1 = |A'|^2 - R^2`,
/// - `E2 = R D' - k cos(a) W A'`,
/// - `E3 = D.z + k sin(a) W`,
///
/// each read on its Bernstein coefficients over every Bezier segment of the
/// rows, which bound it, the basis being positive and summing to one. With
/// `W >= w` and `R >= r` there, `r > 0`, `rho` the distance of `P(t)` from
/// the axis and `rho - radius = E1 / (W^2 (rho + radius))`, `P(t)` stands
/// off the cone by at most `d1 = e1 / (w r)`; and since the cone's natural
/// normal at a point is `cos(a) e - sin(a) z` with `e` its direction from
/// the axis, `Q(t) - P(t) - k n` is at most `d2 = sqrt(3) e2 / (w r) + |k|
/// d1 W_max / r + e3 / w`. The foot of `P(t)` on the cone lies in the half
/// plane through the axis and `P(t)` where `d1 < r / W_max`, with the same
/// normal, so each point of the net lies within `d1 + d2` of the segment
/// from that foot along `k n`, which the check holds within `eta`.
fn cone_swept(net: &ogeom_geom::BSplineSurface, lies: Lies, rise: f64, tol: Tolerances) -> bool {
    let Lies::Cone {
        origin,
        axis,
        radius,
        half,
        sense,
    } = lies
    else {
        return false;
    };
    let grid = net.grid();
    let (knots, count, pick): (_, usize, &dyn Fn(usize, usize) -> Option<_>) =
        if net.v_knots().degree() == 1 && grid.v_count() == 2 {
            (net.u_knots(), grid.u_count(), &|i, row| grid.get(i, row))
        } else if net.u_knots().degree() == 1 && grid.u_count() == 2 {
            (net.v_knots(), grid.v_count(), &|i, row| grid.get(row, i))
        } else {
            return false;
        };
    let k = sense * rise;
    let (sin, cos) = half.sin_cos();
    let slope = half.tan();
    // The rows' weights, homogeneous points less the origin and moves,
    // and a bound on every coordinate formed from them: `W`, `A`, `D` and
    // `R`.
    type Rows = (Vec<f64>, Vec<Vector>, Vec<Vector>, f64);
    let reads = |on: usize| -> Option<Rows> {
        let (mut weights, mut points, mut moves) = (Vec::new(), Vec::new(), Vec::new());
        let mut size = 0.0_f64;
        let away = (origin - Point::ORIGIN).magnitude();
        for i in 0..count {
            let (p, q) = (pick(i, on)?, pick(i, 1 - on)?);
            if p.weight != q.weight || p.weight <= 0.0 {
                return None;
            }
            let w = p.weight;
            let (at, to) = (
                (p.scaled - Point::ORIGIN).magnitude(),
                (q.scaled - Point::ORIGIN).magnitude(),
            );
            let a = away.mul_add(w, at);
            size = size
                .max(w)
                .max(a)
                .max(at + to)
                .max(radius.abs().mul_add(w, slope.abs() * a));
            weights.push(w);
            points.push((p.scaled - Point::ORIGIN) - (origin - Point::ORIGIN) * w);
            moves.push(q.scaled - p.scaled);
        }
        Some((weights, points, moves, size))
    };
    // The row standing nearer the cone at its first point is read first:
    // the wall passes where either row does, so the order only spares
    // reading the row that does not hold the curve.
    let off_cone = |on: usize| -> f64 {
        pick(0, on).map_or(f64::INFINITY, |p| {
            let v = p.point() - origin;
            let z = v.dot(axis);
            ((v - axis * z).magnitude() - slope.mul_add(z, radius)).abs()
        })
    };
    let order = if off_cone(1) < off_cone(0) {
        [1, 0]
    } else {
        [0, 1]
    };
    order.into_iter().any(|on| {
        reads(on).is_some_and(|(weights, points, moves, size)| {
            cone_bounds(
                knots,
                (&weights, &points, &moves, size),
                axis,
                (radius, slope, sin, cos, k),
                tol,
            )
            .is_some_and(|(d1, d2, least)| d1 < least && d1 + d2 <= tol.confusion())
        })
    })
}

/// The bounds `(d1, d2, r / W_max)` [`cone_swept`] reads from the rows'
/// weights, homogeneous points less the origin and moves, every coordinate
/// of `W`, `A`, `D` and `R` within `size`; `None` where a row does not cut
/// into segments or `W` or `R` is not positive.
///
/// Each coefficient read stands within `delta`, [`FORMING`] times the
/// roundoff, the degree plus one and `size`, of the true one, and each
/// Bernstein coefficient of a product is a convex mix of products of the
/// factors' coefficients, so moves by at most `2 size delta + delta^2` per
/// product: four products in `E1`, and in `E2` and `E3` products and terms
/// scaled by at most `1 + |k|`. Those and the rounding [`ROUNDING`] covers
/// widen `e1`, `e2` and `e3`, and `W` and `R` are read `delta` smaller and
/// `W_max` `delta` larger.
#[allow(clippy::type_complexity, reason = "the rows and the cone read")]
fn cone_bounds(
    knots: &ogeom_math::KnotVector,
    (weights, points, moves, size): (&[f64], &[Vector], &[Vector], f64),
    axis: Vector,
    (radius, slope, sin, cos, k): (f64, f64, f64, f64, f64),
    tol: Tolerances,
) -> Option<(f64, f64, f64)> {
    use ogeom_math::bspline::{bezier_product, to_bezier_segments};
    let cut_w = to_bezier_segments(knots, weights, tol).ok()?;
    let cut_a = to_bezier_segments(knots, points, tol).ok()?;
    let cut_d = to_bezier_segments(knots, moves, tol).ok()?;
    let largest = |f: &[f64]| f.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
    // A product's coefficients and the rounding they may carry.
    let times = |f: &[f64], g: &[f64]| (bezier_product(f, g), ROUNDING * largest(f) * largest(g));
    let (mut least_w, mut most_w, mut least_r) = (f64::INFINITY, 0.0_f64, f64::INFINITY);
    let (mut e1, mut e2, mut e3) = (0.0_f64, 0.0_f64, 0.0_f64);
    for ((w, a), d) in cut_w.iter().zip(&cut_a).zip(&cut_d) {
        let (w, a, d) = (&w.1, &a.1, &d.1);
        let along = |v: &[Vector]| -> Vec<f64> { v.iter().map(|x| x.dot(axis)).collect() };
        let square = |v: &[Vector], c: usize| -> Vec<f64> {
            v.iter()
                .map(|x| (*x - axis * x.dot(axis)).to_array()[c])
                .collect()
        };
        let (z, dz) = (along(a), along(d));
        let r: Vec<f64> = w
            .iter()
            .zip(&z)
            .map(|(w, z)| radius.mul_add(*w, slope * z))
            .collect();
        for (w, r) in w.iter().zip(&r) {
            if !(*w > 0.0 && *r > 0.0) {
                return None;
            }
            least_w = least_w.min(*w);
            most_w = most_w.max(*w);
            least_r = least_r.min(*r);
        }
        let (rr, slack_r) = times(&r, &r);
        let mut first: Vec<f64> = rr.iter().map(|x| -x).collect();
        let mut slack1 = slack_r;
        for c in 0..3 {
            let (ac, dc) = (square(a, c), square(d, c));
            let (aa, slack_a) = times(&ac, &ac);
            for (f, x) in first.iter_mut().zip(&aa) {
                *f += x;
            }
            slack1 += slack_a;
            let (rd, slack_rd) = times(&r, &dc);
            let (wa, slack_wa) = times(w, &ac);
            let slack = slack_rd + (k * cos).abs() * slack_wa;
            let worst = rd
                .iter()
                .zip(&wa)
                .map(|(x, y)| (x - k * cos * y).abs())
                .fold(0.0_f64, f64::max);
            e2 = e2.max(worst + slack);
        }
        e1 = e1.max(largest(&first) + slack1);
        let slack3 = ROUNDING * (largest(&dz) + (k * sin).abs() * largest(w));
        let worst3 = dz
            .iter()
            .zip(w)
            .map(|(x, w)| (k * sin).mul_add(*w, *x).abs())
            .fold(0.0_f64, f64::max);
        e3 = e3.max(worst3 + slack3);
    }
    #[allow(clippy::cast_precision_loss, reason = "a small degree")]
    let delta = FORMING * f64::EPSILON * (knots.degree() as f64 + 1.0) * size;
    let moved = (2.0 * size).mul_add(delta, delta * delta);
    let scaled = 1.0 + k.abs();
    e1 = 4.0_f64.mul_add(moved, e1);
    e2 = scaled.mul_add(moved, e2);
    e3 = scaled.mul_add(delta, e3);
    let (least_w, most_w, least_r) = (least_w - delta, most_w + delta, least_r - delta);
    if !(least_w > 0.0 && least_r > 0.0 && least_w.is_finite() && least_r.is_finite()) {
        return None;
    }
    let d1 = e1 / (least_w * least_r);
    let d2 =
        3.0_f64.sqrt() * e2 / (least_w * least_r) + k.abs() * d1 * most_w / least_r + e3 / least_w;
    Some((d1, d2, least_r / most_w))
}

/// How far a face on the host's surface of `slab` may come along it
/// toward the slab for every point of it `reach` from the slab: on a
/// plane, as far; on a cylinder or a cone, a path along it from the foot
/// of a point of the slab to a point within `reach` of it, the longer by
/// the ratio of the greatest radius of the host face to the slab's inner
/// radius, under its root, and by at most a quarter turn's arc over its
/// chord. `None` where the inner radius is not past `reach`.
fn spread_of(slab: &Slab, reach: f64) -> Option<f64> {
    match slab.lies {
        Lies::Plane { .. } => Some(1.0),
        Lies::Cylinder { .. } | Lies::Cone { .. } => {
            let inner = slab.inner - reach;
            (inner > 0.0)
                .then(|| core::f64::consts::FRAC_PI_2 * (slab.outer / inner).max(1.0).sqrt())
        }
    }
}

/// Whether every face of the solid but `slab`'s own stands clear of the
/// slab, which lies on side `side` of that face, as the module states,
/// `reach` past both their tolerances. The edges in `far`, of other
/// slabs' faces of the solid, are known to stand farther from the slab
/// than a face on its host's surface is asked to keep its edges.
#[allow(
    clippy::too_many_arguments,
    reason = "the slab and what it is read against"
)]
fn clear(
    model: &Model,
    solid: &mut Solid,
    slab: &Slab,
    bounds: Aabb,
    reach: f64,
    side: f64,
    far: &FastSet<TShapeId>,
    tol: Tolerances,
) -> OgeomResult<bool> {
    let lies = slab.lies;
    let Some(spread) = spread_of(slab, reach) else {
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
        let on_surface = lies_of(model, &face).and_then(|other| {
            level(lies, other, tol)
                .is_some_and(|(at, _)| at.abs() <= tol.confusion())
                .then(|| drift(lies, other, &face_box))
        });
        if let Some(drift) = on_surface {
            // A face on a cone close to the host's but not the same one is
            // refused. So is one on the host's cone not held on its nappe:
            // the height is zero on the nappe its chart's radius is positive
            // on alone, and a face on the other nappe stands off it.
            if !drift.is_finite() || !on_nappe(lies, &face_box, tol) {
                return Ok(false);
            }
            // `G` stands within `drift` of the host's surface: a point of it
            // within `reach` of the slab has its foot on that surface within
            // `reach + drift`, and a point of its boundary stands within
            // `drift` of that boundary's foot.
            for walked in solid.loops[i].iter().flatten() {
                if host_edges.contains(&walked.edge.node())
                    || (drift == 0.0 && far.contains(&walked.edge.node()))
                {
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

/// Whether every point of `face_box` stands where the chart radius of the
/// cone `lies` is past the confusion distance, so a face on that cone held
/// in the box lies on the nappe its chart's radius is positive on; always
/// on a plane or a cylinder. The radius is linear along the axis, so least
/// over the box at a corner.
fn on_nappe(lies: Lies, face_box: &Aabb, tol: Tolerances) -> bool {
    let Lies::Cone {
        origin,
        axis,
        radius,
        half,
        ..
    } = lies
    else {
        return true;
    };
    let slope = half.tan();
    let corners = face_box.corners();
    !corners.is_empty()
        && corners
            .into_iter()
            .all(|c| slope.mul_add((c - origin).dot(axis), radius) > tol.confusion())
}

/// Whether `face` stands clear of a slab reaching `rise` along the normal
/// of `lies` past `reach`, by where it lies: for a plane, every corner of
/// its box `face_box` farther than `reach` on the side the slab is not on,
/// the height over a plane being linear and so greatest over a box at a
/// corner; for a cylinder, `face` on a cylinder about the same axis whose
/// radius stands farther than `reach` from every radius the slab reaches;
/// for a cone, `face` on the nappe away from the apex of a cone about the
/// same axis leaning the same way, its level farther than `reach` from
/// every level the slab reaches. Each measure moves no more than a point
/// does.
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
        Lies::Cylinder { .. } | Lies::Cone { .. } => {
            let nappe = !matches!(lies, Lies::Cone { .. })
                || cone_radii(model, face, tol).is_some_and(|(least, _)| least > 0.0);
            nappe
                && lies_of(model, face)
                    .and_then(|other| level(lies, other, tol))
                    .is_some_and(|(at, _)| at < rise.min(0.0) - reach || at > rise.max(0.0) + reach)
        }
    }
}

/// Whether slabs `pair.0` and `pair.1`, whose boxes come within `within`
/// of each other, still stand farther apart than it, read from their
/// walls' boxes (each slab's read once into `walls`). Made only where both
/// stand on one surface; `false` otherwise.
///
/// With `pi` the foot on that surface and `g` the height over it, each
/// slab, taken as the description its checks read, is the region `R` of
/// the points whose foot lies in its face `F` of the solid and whose `g`
/// lies between `0` and its far face's. Two faces of a solid meet only on
/// their boundaries, so a point whose foot is inside one `F` has it in no
/// other. Let `p` in `R1` and `q` in `R2` be nearest each other, the
/// regions being closed and bounded. Where they meet, they meet at a point
/// whose foot lies on both faces' boundaries, so on both slabs' walls.
/// Otherwise, were the foot of `p` inside `F1`, `p` would lie inside `R1`,
/// where moving it toward `q` brings it nearer, or on its base or far face,
/// a level set of `g` near it. There `q` lies on the normal through `p` of
/// that level set: square to a plane, on a cylinder the line from the axis
/// through `p`, or on a cone the line square to it in the half plane
/// through its axis and `p`. Along it the foot stays that of `p`, inside `F1`, but
/// past the axis, where `q` is farther than `p` stands from the axis. So
/// the regions stand at least as far apart as their walls, or than the
/// least distance either stands from the axis. Each wall lies in its box
/// and every description within the confusion distance and the tolerance
/// it states of the region, so walls' boxes and both distances from the
/// axis past `within` and three times both slabs' slack keep the slabs
/// farther apart than `within`. Two boxes that come nearer are cut, where
/// both hold Bezier pieces of nets, into the boxes of the pieces' halves,
/// as [`pieces_apart`] does, which hold the same walls.
#[allow(clippy::too_many_arguments, reason = "the pair and what is read of it")]
fn walls_apart(
    model: &Model,
    solid: &Solid,
    slabs: &[Slab],
    walls: &mut [Option<Vec<WallBox>>],
    stated: (f64, f64),
    pair: (usize, usize),
    within: f64,
    tol: Tolerances,
) -> OgeomResult<bool> {
    let (one, other) = (&slabs[pair.0], &slabs[pair.1]);
    let (Some(a), Some(b)) = (
        surface_of(model, &solid.faces[one.host]),
        surface_of(model, &solid.faces[other.host]),
    ) else {
        return Ok(false);
    };
    if a != b {
        return Ok(false);
    }
    let reach = within + 3.0 * (stated.0 + stated.1 + 2.0 * tol.confusion());
    if one.inner.min(other.inner) <= reach {
        return Ok(false);
    }
    for k in [pair.0, pair.1] {
        if walls[k].is_none() {
            walls[k] = Some(wall_boxes(model, &slabs[k], tol)?);
        }
    }
    let (Some(near), Some(far)) = (&walls[pair.0], &walls[pair.1]) else {
        return Ok(false);
    };
    Ok(near.iter().all(|w| {
        far.iter().all(|v| {
            w.bound.distance_to_box(&v.bound) > reach
                || w.piece
                    .as_ref()
                    .zip(v.piece.as_ref())
                    .is_some_and(|(a, b)| pieces_apart(a, b, reach, HALVINGS, &mut { WORK }))
        })
    }))
}

/// How many times [`pieces_apart`] may halve a pair of pieces along one
/// path before it gives up on them, and how many pairs of boxes it may
/// read for one pair of pieces in all.
const HALVINGS: usize = 24;
const WORK: usize = 1 << 14;

/// A box holding part of a slab's wall, and the Bezier piece of the wall's
/// net it holds, where the net is one [`Piece`] reads.
#[derive(Clone)]
struct WallBox {
    bound: Aabb,
    piece: Option<Piece>,
}

/// A Bezier piece of a net of two rows, linear across: each row's control
/// points, homogeneous (the point times its weight, and the weight). The
/// net over the piece is `(1 - s) P(t) + s Q(t)` in homogeneous terms, `P`
/// and `Q` the rows' Bezier curves, so it is a weighted mean of the
/// pieces' control points where every weight is positive and lies in
/// their box.
#[derive(Clone)]
struct Piece {
    rows: [Vec<(Vector, f64)>; 2],
    /// The wall's own box and the tolerance it states, which every box of
    /// the piece is cut to and widened by.
    own: Aabb,
    widened: f64,
    /// A bound on every coordinate and weight of the net's control points,
    /// and the least weight.
    size: f64,
    least: f64,
    /// How many halvings made it.
    depth: usize,
}

impl Piece {
    /// The box holding the net over the piece, past the rounding cutting
    /// it took: [`FORMING`] times the roundoff, the degree plus one and the
    /// halvings plus one, of `size` for each homogeneous coordinate, each
    /// halving's new control points means of old ones; that much over the
    /// least weight, times one plus the size over it, for the points; the
    /// halves' weights are means of the net's, so no less than its least
    /// but for that rounding. `None` where a weight reads below half the
    /// least.
    fn bound(&self) -> Option<Aabb> {
        let mut points = Vec::with_capacity(2 * self.rows[0].len());
        for row in &self.rows {
            for &(scaled, weight) in row {
                if weight <= self.least * 0.5 {
                    return None;
                }
                points.push(Point::ORIGIN + scaled * weight.recip());
            }
        }
        #[allow(clippy::cast_precision_loss, reason = "a small degree and depth")]
        let rounding = FORMING
            * f64::EPSILON
            * (self.rows[0].len() as f64)
            * (self.depth as f64 + 1.0)
            * self.size;
        let slack = rounding / (self.least * 0.5) * (1.0 + self.size / (self.least * 0.5));
        Some(
            self.own
                .intersection(&Aabb::of_points(&points).expanded(self.widened + slack)),
        )
    }

    /// The lengths of the piece's control polygon along its rows, the
    /// longer row's, and across them, the longest column's.
    fn lengths(&self) -> (f64, f64) {
        let at = |(scaled, weight): (Vector, f64)| Point::ORIGIN + scaled * weight.recip();
        let along = self
            .rows
            .iter()
            .map(|row| {
                row.windows(2)
                    .map(|pair| at(pair[0]).distance(at(pair[1])))
                    .sum::<f64>()
            })
            .fold(0.0_f64, f64::max);
        let across = self.rows[0]
            .iter()
            .zip(&self.rows[1])
            .map(|(p, q)| at(*p).distance(at(*q)))
            .fold(0.0_f64, f64::max);
        (along, across)
    }

    /// The piece's two halves across its rows: the net being linear
    /// across in homogeneous terms, the row half way is the rows' mean.
    fn halves_across(&self) -> (Self, Self) {
        let middle: Vec<(Vector, f64)> = self.rows[0]
            .iter()
            .zip(&self.rows[1])
            .map(|(p, q)| ((p.0 + q.0) * 0.5, (p.1 + q.1) * 0.5))
            .collect();
        let mut low = self.clone();
        let mut high = self.clone();
        low.rows[1] = middle.clone();
        high.rows[0] = middle;
        low.depth += 1;
        high.depth += 1;
        (low, high)
    }

    /// The piece's two halves along its rows, by de Casteljau's
    /// construction at the middle on each row.
    fn halves(&self) -> (Self, Self) {
        let mut left = self.clone();
        let mut right = self.clone();
        for (k, row) in self.rows.iter().enumerate() {
            let n = row.len();
            let mut work = row.clone();
            let (mut first, mut last) = (vec![work[0]], vec![work[n - 1]]);
            for level in 1..n {
                for i in 0..n - level {
                    work[i] = (
                        (work[i].0 + work[i + 1].0) * 0.5,
                        (work[i].1 + work[i + 1].1) * 0.5,
                    );
                }
                first.push(work[0]);
                last.push(work[n - 1 - level]);
            }
            last.reverse();
            left.rows[k] = first;
            right.rows[k] = last;
        }
        left.depth += 1;
        right.depth += 1;
        (left, right)
    }
}

/// Whether pieces `a` and `b` of two walls stand farther apart than
/// `reach`: their boxes do, or, halving the one with the longer box
/// the way its control polygon is longer, both halves stand apart from
/// the other, with `left` halvings left on this path and `work` boxes
/// left to read.
fn pieces_apart(a: &Piece, b: &Piece, reach: f64, left: usize, work: &mut usize) -> bool {
    if *work == 0 {
        return false;
    }
    *work -= 1;
    let (Some(x), Some(y)) = (a.bound(), b.bound()) else {
        return false;
    };
    if x.distance_to_box(&y) > reach {
        return true;
    }
    if left == 0 {
        return false;
    }
    let (cut, kept) = if x.diagonal() >= y.diagonal() {
        (a, b)
    } else {
        (b, a)
    };
    let (along, across) = cut.lengths();
    let (one, other) = if along >= across {
        cut.halves()
    } else {
        cut.halves_across()
    };
    pieces_apart(&one, kept, reach, left - 1, work)
        && pieces_apart(&other, kept, reach, left - 1, work)
}

/// The Bezier pieces of `net` where it is two rows linear across with
/// positive weights, one per span of the rows, from knot insertion; `None`
/// otherwise.
fn pieces_of(
    net: &ogeom_geom::BSplineSurface,
    own: Aabb,
    widened: f64,
    tol: Tolerances,
) -> Option<Vec<Piece>> {
    use ogeom_math::bspline::to_bezier_segments;
    let grid = net.grid();
    let (knots, count, pick): (_, usize, &dyn Fn(usize, usize) -> Option<_>) =
        if net.v_knots().degree() == 1 && grid.v_count() == 2 {
            (net.u_knots(), grid.u_count(), &|i, row| grid.get(i, row))
        } else if net.u_knots().degree() == 1 && grid.u_count() == 2 {
            (net.v_knots(), grid.v_count(), &|i, row| grid.get(row, i))
        } else {
            return None;
        };
    let (mut size, mut least) = (0.0_f64, f64::INFINITY);
    let mut cut = Vec::with_capacity(2);
    for row in 0..2 {
        let (mut scaled, mut weights) = (Vec::with_capacity(count), Vec::with_capacity(count));
        for i in 0..count {
            let p = pick(i, row)?;
            if p.weight <= 0.0 {
                return None;
            }
            let v = p.scaled - Point::ORIGIN;
            size = size
                .max(v.x.abs())
                .max(v.y.abs())
                .max(v.z.abs())
                .max(p.weight);
            least = least.min(p.weight);
            scaled.push(v);
            weights.push(p.weight);
        }
        let points = to_bezier_segments(knots, &scaled, tol).ok()?;
        let weights = to_bezier_segments(knots, &weights, tol).ok()?;
        cut.push((points, weights));
    }
    let [(p0, w0), (p1, w1)] = <[_; 2]>::try_from(cut).ok()?;
    let row = |p: &[Vector], w: &[f64]| -> Vec<(Vector, f64)> {
        p.iter().copied().zip(w.iter().copied()).collect()
    };
    Some(
        p0.iter()
            .zip(&w0)
            .zip(p1.iter().zip(&w1))
            .map(|((a, wa), (b, wb))| Piece {
                rows: [row(&a.1, &wa.1), row(&b.1, &wb.1)],
                own,
                widened,
                size,
                least,
                depth: 0,
            })
            .collect(),
    )
}

/// Boxes holding the walls of `slab` between them: each wall's
/// conservative box, and for a net, that box cut to each of the net's
/// spans, widened by the face's tolerance. A net of two rows, linear
/// across, is cut into its Bezier pieces instead, each box keeping its
/// piece for [`pieces_apart`] to halve.
fn wall_boxes(model: &Model, slab: &Slab, tol: Tolerances) -> OgeomResult<Vec<WallBox>> {
    let mut boxes = Vec::new();
    for face in model.children_of(&model.children_of(&slab.lump)?[0])? {
        if face.node() == slab.base.node() || face.node() == slab.far.node() {
            continue;
        }
        let own = ogeom_algo::shape_bounds(model, &face, tol)?;
        let widened = model.tolerance_of(&face)?.map_or(0.0, |t| t.get());
        let net = match surface_of(model, &face) {
            Some(SurfaceGeometry::BSpline(net)) => Some(net),
            _ => None,
        };
        let pieces = net
            .and_then(|net| pieces_of(net, own, widened, tol))
            .and_then(|pieces| {
                pieces
                    .into_iter()
                    .map(|piece| {
                        piece.bound().map(|bound| WallBox {
                            bound,
                            piece: Some(piece),
                        })
                    })
                    .collect::<Option<Vec<_>>>()
            });
        if let Some(pieces) = pieces {
            boxes.extend(pieces.into_iter().filter(|b| b.bound.low().is_some()));
            continue;
        }
        match net.and_then(span_boxes) {
            Some(spans) => boxes.extend(
                spans
                    .iter()
                    .map(|span| own.intersection(&span.expanded(widened)))
                    .filter(|b| b.low().is_some())
                    .map(|bound| WallBox { bound, piece: None }),
            ),
            None => boxes.push(WallBox {
                bound: own,
                piece: None,
            }),
        }
    }
    Ok(boxes)
}

/// The boxes of a B-spline net's spans: over each knot span of each
/// direction, the box of the degree plus one rows of control points the
/// net there is a weighted mean of, which holds it there where every
/// weight is positive, widened by what evaluating the mean rounds
/// ([`blended`]). The spans together cover the net's domain. `None` where
/// a weight is not positive or the knots do not fit the grid.
fn span_boxes(net: &ogeom_geom::BSplineSurface) -> Option<Vec<Aabb>> {
    let grid = net.grid();
    let spans = |knots: &ogeom_math::KnotVector, count: usize| -> Option<Vec<usize>> {
        let k = knots.knots();
        if count != knots.control_point_count() || k.len() != count + knots.degree() + 1 {
            return None;
        }
        let found: Vec<usize> = (knots.degree()..count)
            .filter(|&i| k[i] < k[i + 1])
            .collect();
        (!found.is_empty()).then_some(found)
    };
    let (us, vs) = (
        spans(net.u_knots(), grid.u_count())?,
        spans(net.v_knots(), grid.v_count())?,
    );
    let (pu, pv) = (net.u_knots().degree(), net.v_knots().degree());
    let margin = blended(pu + pv, net_bounds(net)?);
    let mut boxes = Vec::with_capacity(us.len() * vs.len());
    for &i in &us {
        for &j in &vs {
            let mut points = Vec::with_capacity((pu + 1) * (pv + 1));
            for a in i - pu..=i {
                for b in j - pv..=j {
                    let p = grid.get(a, b)?;
                    if p.weight <= 0.0 {
                        return None;
                    }
                    points.push(p.point());
                }
            }
            boxes.push(Aabb::of_points(&points).expanded(margin));
        }
    }
    Some(boxes)
}

/// A box holding the slab: its own conservative box, and on a cylinder or a
/// cone the box of its faces' chart boxes and its walls' nets, widened by
/// `stated`. A solid lies within the box of its faces; a face on a
/// cylinder or a cone within the box of its edges' pcurves lifted to it,
/// every coordinate in space being linear along the axis at each angle, so
/// that over each line of the face along the axis it is greatest and least
/// at the face's boundary; and a net within the hull of its control points.
fn slab_bounds(model: &Model, slab: &Slab, stated: f64, tol: Tolerances) -> OgeomResult<Aabb> {
    let own = ogeom_algo::shape_bounds(model, &slab.lump, tol)?;
    if matches!(slab.lies, Lies::Plane { .. }) {
        return Ok(own);
    }
    let mut bound = Aabb::EMPTY;
    for face in model.children_of(&model.children_of(&slab.lump)?[0])? {
        let found = match surface_of(model, &face) {
            Some(SurfaceGeometry::Cylinder(_) | SurfaceGeometry::Cone(_)) => {
                face_bounds(model, &face, tol)
            }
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
/// pcurve on a cylinder or a cone, the box of that pcurve's chart window
/// lifted to it, widened by the edge's tolerance.
fn edge_bounds(model: &Model, edge: &Shape, tol: Tolerances) -> OgeomResult<Aabb> {
    let own = ogeom_algo::shape_bounds(model, edge, tol)?;
    let Some((ogeom_geom::Curve::OnSurface(on), range, widened)) = curve_of(model, edge) else {
        return Ok(own);
    };
    let Some(window) = chart_window(on.pcurve(), range, tol) else {
        return Ok(own);
    };
    let Some(lifted) = window_bounds(on.surface(), window) else {
        return Ok(own);
    };
    Ok(own.intersection(&lifted.expanded(widened)))
}

/// The box of the chart window `window` of a cylinder or a cone lifted to
/// it; `None` on another surface. The radius is linear along the axis, so
/// the window lies between the radii at its ends.
fn window_bounds(surface: &SurfaceGeometry, window: ((f64, f64), (f64, f64))) -> Option<Aabb> {
    match surface {
        SurfaceGeometry::Cylinder(cylinder) => {
            let cylinder = cylinder.cylinder();
            let radius = cylinder.radius();
            Some(sector_bounds(&cylinder.frame(), (radius, radius), window))
        }
        SurfaceGeometry::Cone(cone) => {
            let cone = cone.cone();
            let (v0, v1) = window.1;
            Some(sector_bounds(
                &cone.frame(),
                (cone.radius_at(v0), cone.radius_at(v1)),
                window,
            ))
        }
        _ => None,
    }
}

/// The box of a face on a cylinder or a cone at no placement from its
/// edges' pcurves on its surface; `None` where an edge has none there, or
/// is a seam.
fn face_bounds(model: &Model, face: &Shape, tol: Tolerances) -> Option<Aabb> {
    window_bounds(surface_of(model, face)?, face_window(model, face, tol)?)
}

/// The least and greatest radius a face on a cone at no placement reaches,
/// read at the ends of its chart window; `None` off a cone or where the
/// window is not read.
fn cone_radii(model: &Model, face: &Shape, tol: Tolerances) -> Option<(f64, f64)> {
    let Some(SurfaceGeometry::Cone(cone)) = surface_of(model, face) else {
        return None;
    };
    let cone = cone.cone();
    let (_, (v0, v1)) = face_window(model, face, tol)?;
    let (a, b) = (cone.radius_at(v0), cone.radius_at(v1));
    Some((a.min(b), a.max(b)))
}

/// The chart window a face at no placement covers, from its edges' pcurves
/// on its surface; `None` where an edge has none there, or is a seam.
fn face_window(model: &Model, face: &Shape, tol: Tolerances) -> Option<((f64, f64), (f64, f64))> {
    let NodeData::Face(data) = model.node(face)?.data() else {
        return None;
    };
    surface_of(model, face)?;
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
    window
}

/// The box of a B-spline net's control points, which hold it in their hull
/// where every weight is positive, widened by what evaluating it rounds
/// ([`blended`]).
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
    let hull = Aabb::of_points(&points);
    let levels = net.u_knots().degree() + net.v_knots().degree();
    Some(hull.expanded(blended(levels, hull)))
}

/// What evaluating a spline over `levels` levels of its knots may round,
/// twice over, at a point of the hull `hull` of its control points: a
/// point is a mean of the control points, weights no less than nought
/// however they round, and each of the `2 levels + 1` blends (products and
/// sums) is off by under four ulps of the largest coordinate of the hull,
/// so eight ulps of it each.
fn blended(levels: usize, hull: Aabb) -> f64 {
    let reach = hull.low().zip(hull.high()).map_or(0.0, |(l, h)| {
        l.to_array()
            .into_iter()
            .chain(h.to_array())
            .fold(0.0_f64, |m, x| m.max(x.abs()))
    });
    #[allow(clippy::cast_precision_loss, reason = "a small degree")]
    let blends = 2.0 * levels as f64 + 1.0;
    8.0 * f64::EPSILON * blends * reach
}

/// The window of the chart `pcurve` covers over `range`, widened by the
/// parametric slack a surface clamps to its domain: a line's ends, between
/// which its evaluated points lie (a point is its origin plus its
/// direction times the parameter, monotone in it however it rounds), or a
/// B-spline's control points, which hold it in their hull where every
/// weight is positive, widened by what evaluating it rounds ([`blended`]).
fn chart_window(
    pcurve: &PlanarCurve,
    range: (f64, f64),
    tol: Tolerances,
) -> Option<((f64, f64), (f64, f64))> {
    let mut rounds = 0.0;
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
            let reach = points
                .iter()
                .fold(0.0_f64, |m, p| m.max(p.x.abs()).max(p.y.abs()));
            #[allow(clippy::cast_precision_loss, reason = "a small degree")]
            let blends = 2.0 * spline.knots().degree() as f64 + 1.0;
            rounds = 8.0 * f64::EPSILON * blends * reach;
            points
        }
        _ => return None,
    };
    let slack = tol.parametric() + rounds;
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

/// The box of the part of the space about `frame`'s `z` axis between the
/// radii `radii`, at the angles and heights of the chart window `window`:
/// over each angle the coordinates are linear in the radius, and over each
/// radius they are greatest and least at the window's ends or where the
/// angle crosses an axis of the frame, so the box of those points is the
/// part's in the frame, and that box carried into space holds it.
///
/// A point a drum or a cone evaluates to is `o + x a + y b + z c` with `a`
/// and `b` the radius times a cosine and a sine, summed in the order a
/// corner here is, each step monotone in `a`, `b` and `c` however it
/// rounds: so the corners bound every point whose `a` and `b` lie between
/// the extremes read. A sine or a cosine is within an ulp of its value,
/// which runs between its values at the angles read, so the extremes are
/// widened by four ulps of the radius.
fn sector_bounds(
    frame: &ogeom_math::Frame,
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
    let slack = 4.0 * f64::EPSILON * radii.0.abs().max(radii.1.abs());
    let (low, high) = (
        (low.0 - slack, low.1 - slack),
        (high.0 + slack, high.1 + slack),
    );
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

#[cfg(test)]
#[allow(clippy::unwrap_used, reason = "test code")]
mod tests {
    use ogeom_core::Tolerances;
    use ogeom_geom::BSplineSurface;
    use ogeom_math::{ControlGrid, KnotVector, Point, Vector, Weighted};

    use super::{Lies, cone_swept};

    const T: Tolerances = Tolerances::millimetres();

    /// The half angle of a cone narrowing by 10 over 40.
    fn half() -> f64 {
        (-10.0f64 / 40.0).atan()
    }

    /// A cone about `z` through the origin of radius 25 there, narrowing by
    /// 10 over 40, facing `sense`.
    fn cone(sense: f64) -> Lies {
        Lies::Cone {
            origin: Point::ORIGIN,
            axis: Vector::Z,
            radius: 25.0,
            half: half(),
            sense,
        }
    }

    /// The cone's radius at height 10.
    const R: f64 = 22.5;

    /// A net of two rows: a quarter of the cone's parallel at height 10 as
    /// a rational quadratic, each control point moved by `off`, and each
    /// control point of it carried by `far`, the first row first unless
    /// `swapped`.
    fn net(off: Vector, far: impl Fn(usize, Point) -> Point, swapped: bool) -> BSplineSurface {
        let near = [
            (Point::new(R, 0.0, 10.0), 1.0),
            (Point::new(R, R, 10.0), core::f64::consts::FRAC_1_SQRT_2),
            (Point::new(0.0, R, 10.0), 1.0),
        ];
        let mut points = Vec::new();
        for (i, (p, w)) in near.into_iter().enumerate() {
            let q = far(i, p) + off;
            let p = p + off;
            let (a, b) = if swapped { (q, p) } else { (p, q) };
            points.push(Weighted::new(a, w, T).unwrap());
            points.push(Weighted::new(b, w, T).unwrap());
        }
        BSplineSurface::rational(
            KnotVector::new(vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0], 2).unwrap(),
            KnotVector::new(vec![0.0, 0.0, 1.0, 1.0], 1).unwrap(),
            ControlGrid::new(points, 3, 2).unwrap(),
        )
        .unwrap()
    }

    /// A control point of the parallel moved by `k` along the cone's
    /// natural normal `cos(a) e - sin(a) z`: the parallel scaled about the
    /// axis to the radius `k cos(a)` out, and moved `k sin(a)` down it.
    fn along_normal(k: f64) -> impl Fn(usize, Point) -> Point {
        move |_, p| {
            let ratio = k.mul_add(half().cos(), R) / R;
            Point::new(p.x * ratio, p.y * ratio, k.mul_add(-half().sin(), p.z))
        }
    }

    #[test]
    fn a_net_holding_a_curve_on_a_cone_and_its_normal_move_reads_as_swept() {
        let still = Vector::ZERO;
        for swapped in [false, true] {
            assert!(cone_swept(
                &net(still, along_normal(1.5), swapped),
                cone(1.0),
                1.5,
                T
            ));
        }
        assert!(cone_swept(
            &net(still, along_normal(-1.5), false),
            cone(-1.0),
            1.5,
            T
        ));
        assert!(cone_swept(
            &net(still, along_normal(-1.5), false),
            cone(1.0),
            -1.5,
            T
        ));
    }

    #[test]
    fn a_net_off_the_cone_s_normal_sweep_does_not_read_as_swept() {
        let still = Vector::ZERO;
        let swept = |net: &BSplineSurface| cone_swept(net, cone(1.0), 1.5, T);
        // The rise, or the facing, the net does not hold.
        assert!(!cone_swept(
            &net(still, along_normal(1.5), false),
            cone(1.0),
            1.4,
            T
        ));
        assert!(!cone_swept(
            &net(still, along_normal(1.5), false),
            cone(-1.0),
            1.5,
            T
        ));
        // The second row moved by the normal at the arc's middle throughout.
        let side = R * core::f64::consts::FRAC_1_SQRT_2;
        let middle = Point::new(side, side, 10.0);
        let moved = along_normal(1.5)(1, middle) - middle;
        assert!(!swept(&net(still, |_, p| p + moved, false)));
        // One control point of the second row moved by 1e-6.
        let nudge = Vector::new(0.0, 0.0, 1e-6);
        let nudged = |i: usize, p: Point| {
            along_normal(1.5)(i, p) + if i == 1 { nudge } else { Vector::ZERO }
        };
        assert!(!swept(&net(still, nudged, false)));
        // Both rows lifted 1e-6 up the axis, off the cone.
        assert!(!swept(&net(nudge, along_normal(1.5), false)));
    }

    /// A bicubic net whose control points all have `x = 1e7`: the exact
    /// net lies in that plane, and blending equal numbers need not give
    /// them back. Its box and its spans' boxes hold the points it
    /// evaluates to.
    #[test]
    fn a_net_whose_poles_share_a_far_coordinate_is_held_by_its_boxes() {
        use ogeom_geom::Surface as _;
        let points = (0..16)
            .map(|k| {
                let (i, j) = (f64::from(k / 4), f64::from(k % 4));
                Point::new(1e7, i * 1.7 - j * 0.3, i * j * 0.9 + j)
            })
            .collect();
        let knots = || KnotVector::clamped_uniform(3, 4).unwrap();
        let grid = ControlGrid::new(points, 4, 4).unwrap();
        let net = BSplineSurface::new(knots(), knots(), &grid, T).unwrap();
        let whole = super::net_bounds(&net).unwrap();
        let spans = super::span_boxes(&net).unwrap();
        let mut rounded_off = false;
        for i in 0..=120 {
            for j in 0..=120 {
                let (u, v) = (f64::from(i) / 120.0, f64::from(j) / 120.0);
                let p = net.point_at(u, v, T).unwrap();
                rounded_off |= p.x != 1e7;
                assert!(whole.contains(p), "{p:?} escaped {whole}");
                assert!(
                    spans.iter().any(|b| b.contains(p)),
                    "{p:?} escaped the spans"
                );
            }
        }
        assert!(rounded_off, "no point rounded off the plane");
    }
}
