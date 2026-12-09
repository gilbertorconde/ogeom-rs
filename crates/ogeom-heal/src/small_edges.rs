//! Small edges, collapsed where a caller names the length below which
//! they are noise.
//!
//! [`fix_shape`](crate::fix_shape()) collapses an edge only where the model
//! itself says its two ends are one point: shorter than its own vertices'
//! tolerances. An imported part often carries edges a little longer than
//! that, slivers another system's booleans left at a corner, which a caller
//! healing at a coarser precision wants gone. This step takes that
//! precision as a length, and a ceiling on how far the tolerances may grow
//! to own what the collapse leaves.
//!
//! A collapsed edge goes and its far vertex becomes its near one, which
//! stays where it stood and widens to reach every curve that ended at the
//! vertex it absorbed. No geometry moves.

use ogeom_core::FastMap;

use ogeom_algo::{Built, History, check, edge_vertices, linear_properties};
use ogeom_core::{OgeomResult, Tolerance, Tolerances, ogeom_bail};
use ogeom_math::Point;
use ogeom_mesh::Deflection;
use ogeom_topo::{Model, Shape, ShapeType, TShapeId, explore_unique};

use crate::Reshape;

/// What [`fix_small_edges`] collapsed, and what it left.
#[derive(Debug, Clone)]
pub struct SmallEdges {
    /// The shape without the collapsed edges, and what became of every
    /// input.
    pub built: Built,
    /// Edges collapsed to a vertex.
    pub collapsed: usize,
    /// Edges shorter than the length that stay, as they stand in the input:
    /// their collapse would widen a vertex past the maximum tolerance, or
    /// leave a wire of fewer than three edges.
    pub left: Vec<Shape>,
}

/// Collapse every edge of `shape` shorter than `length` into one vertex,
/// where the vertex it leaves needs a tolerance of at most
/// `max_tolerance` and every wire it is in keeps three edges or more.
///
/// The edge's start vertex stays where it stood; its end vertex, and every
/// vertex already merged with either, becomes that one, which widens to
/// reach each as far as it stood plus its own tolerance, so the curves
/// that ended within each still end within the one kept. A closed edge (a
/// loop on one vertex) is never collapsed, however short, nor is an edge
/// whose collapse would leave a face bounded by one or two edges: that
/// face is a small face, for [`fix_small_faces`](crate::fix_small_faces).
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if
/// `length` or `max_tolerance` is not a distance, or if `shape` checked
/// valid and the collapse leaves it invalid.
pub fn fix_small_edges(
    model: &mut Model,
    shape: &Shape,
    length: f64,
    max_tolerance: f64,
    tol: Tolerances,
) -> OgeomResult<SmallEdges> {
    if !length.is_finite() || length <= 0.0 {
        ogeom_bail!(
            Construction,
            "a small-edge length of {length} is not a distance"
        );
    }
    if !max_tolerance.is_finite() || max_tolerance < tol.confusion() {
        ogeom_bail!(
            Construction,
            "a maximum tolerance of {max_tolerance} is not a distance"
        );
    }
    let was_valid = check(model, shape, tol)?.is_valid();
    // Collapses merge vertices node by node, and a node placed twice (a
    // prism's far cap is its near cap moved) would merge at both places at
    // once: such a shape is baked first, every occurrence its own node.
    let placed_twice = explore_unique(model, shape, ShapeType::Edge)?
        .iter()
        .any(|e| !e.location().is_identity());
    let (shape, start) = if placed_twice {
        let baked = ogeom_algo::baked_shape(model, shape, tol)?;
        (baked.shape, baked.history)
    } else {
        (shape.clone(), History::identity())
    };
    let shape = &shape;
    // The collapse widens vertices in place: what other shapes hold as
    // well is copied first.
    let unshared = start.then(&ogeom_algo::unshare(model, shape)?);

    let placed = |model: &Model, v: &Shape| -> OgeomResult<Option<(Point, f64)>> {
        let Some(data) = model.node(v).and_then(|n| n.data().as_vertex()) else {
            return Ok(None);
        };
        Ok(Some((
            v.transform(model.datums())?.apply(data.point),
            data.tolerance.get(),
        )))
    };

    // Each wire's edge count, and the wires each edge is in.
    let mut edges_left: Vec<usize> = Vec::new();
    let mut wires_of: FastMap<TShapeId, Vec<usize>> = FastMap::default();
    for wire in explore_unique(model, shape, ShapeType::Wire)? {
        let edges = explore_unique(model, &wire, ShapeType::Edge)?;
        let w = edges_left.len();
        edges_left.push(edges.len());
        for e in edges {
            wires_of.entry(e.node()).or_default().push(w);
        }
    }

    // Each vertex's class: the vertex kept for it, and the members merged
    // into the kept one, by node.
    let mut kept_for: FastMap<TShapeId, Shape> = FastMap::default();
    let mut members: FastMap<TShapeId, Vec<Shape>> = FastMap::default();
    let root = |kept_for: &FastMap<TShapeId, Shape>, v: &Shape| -> Shape {
        kept_for
            .get(&v.node())
            .cloned()
            .unwrap_or_else(|| v.clone())
    };

    let mut reshape = Reshape::new();
    let mut collapsed = 0;
    let mut left = Vec::new();
    for edge in explore_unique(model, shape, ShapeType::Edge)? {
        let Some((a, b)) = edge_vertices(model, &edge)? else {
            continue;
        };
        if a.is_same(&b) {
            continue;
        }
        // An edge is at least as long as the gap between its ends.
        if let (Some((pa, _)), Some((pb, _))) = (placed(model, &a)?, placed(model, &b)?)
            && pa.distance(pb) >= length
        {
            continue;
        }
        if linear_properties(model, &edge, Deflection::default(), tol)?.mass >= length {
            continue;
        }
        let wires = wires_of.get(&edge.node()).cloned().unwrap_or_default();
        if wires.iter().any(|&w| edges_left[w] <= 3) {
            left.push(edge);
            continue;
        }
        let (keep, drop) = (root(&kept_for, &a), root(&kept_for, &b));
        if keep.is_same(&drop) {
            // A loop on one vertex through earlier collapses: it goes.
            reshape.remove(&edge);
            for &w in &wires {
                edges_left[w] -= 1;
            }
            collapsed += 1;
            continue;
        }
        let Some((at, _)) = placed(model, &keep)? else {
            left.push(edge);
            continue;
        };
        let class: Vec<Shape> = [&keep, &drop]
            .into_iter()
            .flat_map(|r| {
                members
                    .get(&r.node())
                    .cloned()
                    .unwrap_or_else(|| vec![r.clone()])
            })
            .collect();
        let mut need = tol.confusion();
        for v in &class {
            if let Some((p, own)) = placed(model, v)? {
                need = need.max(p.distance(at) + own);
            }
        }
        if need > max_tolerance {
            left.push(edge);
            continue;
        }
        for v in &class {
            kept_for.insert(v.node(), keep.clone());
        }
        members.remove(&drop.node());
        members.insert(keep.node(), class);
        reshape.remove(&edge);
        for &w in &wires {
            edges_left[w] -= 1;
        }
        collapsed += 1;
    }

    for (keep_node, class) in &members {
        let Some(keep) = class.iter().find(|v| v.node() == *keep_node) else {
            continue;
        };
        let Some((at, _)) = placed(model, keep)? else {
            continue;
        };
        let mut need = tol.confusion();
        for v in class {
            if let Some((p, own)) = placed(model, v)? {
                need = need.max(p.distance(at) + own);
            }
        }
        model.widen(keep, Tolerance::new_in(need, tol)?)?;
        for v in class {
            if !v.is_same(keep) {
                reshape.replace(v, keep.clone());
            }
        }
    }

    let built = if reshape.is_empty() {
        Built::new(shape.clone(), unshared)
    } else {
        let rebuilt = reshape.apply(model, shape)?;
        Built::new(rebuilt.shape, unshared.then(&rebuilt.history))
    };
    if was_valid && !check(model, &built.shape, tol)?.is_valid() {
        ogeom_bail!(
            Construction,
            "collapsing {collapsed} edge(s) shorter than {length} leaves the shape invalid"
        );
    }
    Ok(SmallEdges {
        built,
        collapsed,
        left,
    })
}
