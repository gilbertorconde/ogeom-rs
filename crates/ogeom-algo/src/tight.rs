//! The smallest axis-aligned box that holds a shape: how big a body is.
//!
//! [`shape_bounds`](crate::shape_bounds) promises to hold everything and
//! so keeps each surface's carrier bound, which for a surface of
//! revolution or a trimmed cone can stand well clear of the solid. Here
//! each extreme is found where it is: on an edge, by a one-dimensional
//! search along its curve, or inside a face, at a point of the exact
//! surface found from the face's own mesh and held to the face's chart.

use ogeom_core::{OgeomResult, Tolerances, ogeom_bail};
use ogeom_geom::{Curve3d as _, Surface as _};
use ogeom_math::{Aabb, Axis, Frame, Point, Point2, Transform, Vector, solve};
use ogeom_mesh::Deflection;
use ogeom_topo::{EdgeRepr, Model, NodeData, SameKey, Shape, ShapeType, explore_unique};

mod helix;

const AXES: [Vector; 3] = [Vector::X, Vector::Y, Vector::Z];

/// Whether a surface is swept by straight lines: a plane, a drum, a cone,
/// a linear extrusion, or a trim of one.
fn ruled(surface: &ogeom_geom::SurfaceGeometry) -> bool {
    use ogeom_geom::SurfaceGeometry as S;
    match surface {
        S::Plane(_) | S::Cylinder(_) | S::Cone(_) | S::Extrusion(_) => true,
        S::Trimmed(t) => ruled(t.basis()),
        S::Sphere(_) | S::Torus(_) | S::BSpline(_) | S::Revolution(_) | S::Offset(_) => false,
    }
}

/// The smallest axis-aligned box holding `shape`, to within `tol`: each of
/// its six sides where the shape actually reaches, on an edge, at a vertex
/// or inside a face.
///
/// Along a circle edge each side is where the circle's frame names it.
/// Along a helix edge each side is found in closed form (on a cone, by
/// halving a turn) and moved out past every point evaluated on the edge:
/// by twice a bound on how far rounding may carry such a point past the
/// curve along that side, a few units in the last place of the terms the
/// point sums there, and by how far the side's own reading may stand
/// short through rounding and, on a cone, how far a piece of the turn left
/// unhalved may reach past the point found in it, which is within one
/// more such bound unless the piece is the deepest the halving goes. It
/// stands no point of the edge short.
///
/// Along any other edge whose curve has span hulls ([`ogeom_mesh::curve_hull`]) a
/// side stands no more than the confusion distance short of the edge and
/// no farther out than the farthest point found on it, unless a piece
/// 2^-24 of one of the edge's 64 equal parameter spans long still has its
/// hull past that point: the side then stands at that hull's reach, out
/// by at most how far the hull stands off its curve. Along any other
/// curve, and inside a face, each side is where a search from the nearest
/// samples ends.
///
/// Each face's box is the one the model keeps for it ([`face_bounds`]),
/// found the first time it is asked for, where `tol` is the model's own and
/// the face's placement keeps the axes; otherwise it is found again here.
///
/// # Errors
///
/// [`OgeomError::Dangling`](ogeom_core::OgeomError::Dangling) if a handle
/// does not resolve; [`OgeomError::Construction`](ogeom_core::OgeomError::Construction)
/// if the shape holds nothing to bound, or as the face meshes report.
pub fn tight_bounds(model: &Model, shape: &Shape, tol: Tolerances) -> OgeomResult<Aabb> {
    bounds_seen_by(model, shape, Transform::IDENTITY, tol)
}

/// The exact interval `shape` covers along `axis`: the least and greatest of
/// `(p - axis.location) . axis.direction` over every point `p` of it, to
/// within `tol`.
///
/// Each end is found where the shape reaches it, as [`tight_bounds`] finds
/// a side of its box: on an edge, at a vertex or inside a face. A face on a
/// cylinder or a cone reaches its ends on its boundary, so its interval is
/// that of its edges, found on their exact curves.
///
/// # Errors
///
/// As [`tight_bounds`].
pub fn extent_along(
    model: &Model,
    shape: &Shape,
    axis: Axis,
    tol: Tolerances,
) -> OgeomResult<(f64, f64)> {
    let view = Transform::to_frame(&Frame::about(axis.location, axis.direction));
    let bound = bounds_seen_by(model, shape, view, tol)?;
    match (bound.low(), bound.high()) {
        (Some(low), Some(high)) => Ok((low.z, high.z)),
        _ => ogeom_bail!(Construction, "the shape holds nothing to bound"),
    }
}

/// The tight box of `shape` as seen through `view`: every point of it
/// carried by `view` before it is bounded.
fn bounds_seen_by(
    model: &Model,
    shape: &Shape,
    view: Transform,
    tol: Tolerances,
) -> OgeomResult<Aabb> {
    let mut edges = EdgeBoxes::default();
    let mut bound = Aabb::EMPTY;
    let keep = tol == model.tolerances() && view.kind() == ogeom_math::TransformKind::Identity;
    for face in explore_unique(model, shape, ShapeType::Face)? {
        let placement = face.transform(model.datums())?;
        let found = if keep && keeps_axes(&placement) {
            let kept = model.kept_face_box(&face, |bare| {
                face_box(model, bare, Transform::IDENTITY, tol, &mut edges)
            })?;
            kept.transformed(&placement)
        } else {
            face_box(model, &face, view, tol, &mut edges)?
        };
        bound = bound.union(&found);
    }
    let (loose_edges, loose_vertices) = outside_faces(model, shape)?;
    for edge in &loose_edges {
        bound = bound.union(&edge_box(model, edge, view, tol, &mut edges)?);
    }
    for vertex in &loose_vertices {
        if let Some(point) = vertex_point(model, vertex, view)? {
            bound = bound.with_point(point);
        }
    }
    if bound.is_empty() {
        ogeom_bail!(Construction, "the shape holds nothing to bound");
    }
    Ok(bound)
}

/// The box the model keeps for `face`: every point of the face, its
/// tolerance included, in the face's placement; found at the model's
/// tolerances the first time it is asked for and kept until the face
/// changes ([`Model::face_bounds`] reads it without finding it).
///
/// The box is within the model's tolerances of the face's tightest one
/// widened by its tolerance, where the face's placement keeps the axes;
/// under a placement that turns the face off them it is the box of the
/// turned box.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if
/// `face` is not a face of the model; as [`tight_bounds`].
pub fn face_bounds(model: &Model, face: &Shape) -> OgeomResult<Aabb> {
    face_bounds_sharing(face, &mut FaceBoundsEdges::new(model))
}

/// The edges' boxes [`face_bounds_sharing`] has found in one model, for
/// the next face of it asked about: an edge bounding two faces is boxed
/// once. It borrows the model, so no edit can come between two faces it
/// serves.
#[doc(hidden)]
pub struct FaceBoundsEdges<'m> {
    model: &'m Model,
    edges: EdgeBoxes,
}

impl<'m> FaceBoundsEdges<'m> {
    /// No boxes yet, for the faces of `model`.
    #[must_use]
    pub fn new(model: &'m Model) -> Self {
        Self {
            model,
            edges: EdgeBoxes::default(),
        }
    }
}

impl std::fmt::Debug for FaceBoundsEdges<'_> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("FaceBoundsEdges").finish_non_exhaustive()
    }
}

/// [`face_bounds`], each edge's box taken from `edges` where an earlier
/// face found it and kept there for the faces after. An edge's box is
/// read off the edge alone, so the face's box is the same either way.
///
/// # Errors
///
/// As [`face_bounds`].
#[doc(hidden)]
pub fn face_bounds_sharing(face: &Shape, edges: &mut FaceBoundsEdges<'_>) -> OgeomResult<Aabb> {
    let model = edges.model;
    let tol = model.tolerances();
    let edges = &mut edges.edges;
    model.kept_face_box(face, |bare| {
        face_box(model, bare, Transform::IDENTITY, tol, edges)
    })?;
    if let Some(kept) = model.face_bounds(face) {
        return Ok(kept);
    }
    let tolerance = model.tolerance_of(face)?.map_or(0.0, |t| t.get());
    Ok(face_box(model, face, Transform::IDENTITY, tol, edges)?.expanded(tolerance))
}

/// Whether a placement carries a box onto a box: no turn off the axes.
fn keeps_axes(placement: &ogeom_math::Transform) -> bool {
    use ogeom_math::TransformKind as K;
    matches!(
        placement.kind(),
        K::Identity | K::Translation | K::Scale | K::PointMirror
    )
}

/// Each edge's box, found once for every face it bounds.
type EdgeBoxes = ogeom_core::FastMap<SameKey, Aabb>;

/// The box of a face seen through `view`: its edges' boxes and the
/// extremes inside it.
fn face_box(
    model: &Model,
    face: &Shape,
    view: Transform,
    tol: Tolerances,
    edges: &mut EdgeBoxes,
) -> OgeomResult<Aabb> {
    let mut bound = Aabb::EMPTY;
    for edge in explore_unique(model, face, ShapeType::Edge)? {
        bound = bound.union(&edge_box(model, &edge, view, tol, edges)?);
    }
    let mut points = Vec::new();
    face_extremes(model, face, view, tol, &mut points)?;
    for point in points {
        bound = bound.with_point(point);
    }
    Ok(bound)
}

/// The box of an edge seen through `view`: its vertices and its curve's
/// extremes.
fn edge_box(
    model: &Model,
    edge: &Shape,
    view: Transform,
    tol: Tolerances,
    edges: &mut EdgeBoxes,
) -> OgeomResult<Aabb> {
    let key = SameKey(edge.clone());
    if let Some(known) = edges.get(&key) {
        return Ok(*known);
    }
    let mut points = Vec::new();
    for vertex in model.children_of(edge)? {
        if let Some(point) = vertex_point(model, &vertex, view)? {
            points.push(point);
        }
    }
    edge_extremes(model, edge, view, tol, &mut points)?;
    let found = Aabb::of_points(&points);
    edges.insert(key, found);
    Ok(found)
}

/// Where a vertex stands, placed and seen through `view`.
fn vertex_point(model: &Model, vertex: &Shape, view: Transform) -> OgeomResult<Option<Point>> {
    let Some(data) = model.node(vertex).and_then(|n| n.data().as_vertex()) else {
        return Ok(None);
    };
    Ok(Some(
        (view * vertex.transform(model.datums())?).apply(data.point),
    ))
}

/// The edges and vertices of `shape` that no face of it holds.
fn outside_faces(model: &Model, shape: &Shape) -> OgeomResult<(Vec<Shape>, Vec<Shape>)> {
    let mut edges = Vec::new();
    let mut vertices = Vec::new();
    let mut seen = ogeom_core::FastSet::default();
    let mut stack = vec![shape.clone()];
    while let Some(at) = stack.pop() {
        let Some(node) = model.node(&at) else {
            ogeom_bail!(Dangling, "shape refers to a node not in this model");
        };
        match node.kind() {
            ShapeType::Face => {}
            ShapeType::Edge => {
                if seen.insert(SameKey(at.clone())) {
                    edges.push(at);
                }
            }
            ShapeType::Vertex => {
                if seen.insert(SameKey(at.clone())) {
                    vertices.push(at);
                }
            }
            _ => stack.extend(model.children_of(&at)?),
        }
    }
    Ok((edges, vertices))
}

/// Along an edge, each coordinate's least and greatest, the search
/// bracketed by the samples that led.
fn edge_extremes(
    model: &Model,
    edge: &Shape,
    view: Transform,
    tol: Tolerances,
    points: &mut Vec<Point>,
) -> OgeomResult<()> {
    let Some(data) = model.node(edge).and_then(|n| n.data().as_edge()) else {
        return Ok(());
    };
    let Some(EdgeRepr::Curve3d { curve, range, .. }) = data.curve3d() else {
        return Ok(());
    };
    let Some(geometry) = model.geometry().curve(*curve) else {
        ogeom_bail!(Dangling, "curve is not in this model");
    };
    // A straight edge leads at its ends, which the vertices hold.
    if matches!(geometry, ogeom_geom::Curve::Line(_)) {
        return Ok(());
    }
    let placement = view * edge.transform(model.datums())?;
    let at = |t: f64| -> OgeomResult<Point> { Ok(placement.apply(geometry.point_at(t, tol)?)) };
    // A circle leads along each side at the angle its frame names, or
    // half a turn on: those angles, either way round the circle, are
    // the candidates, and each that falls on the arc is a point of it.
    if let ogeom_geom::Curve::Circle(c) = geometry {
        let frame = c.circle().frame();
        let (x, y) = (
            placement.apply_vector(frame.x().vector()),
            placement.apply_vector(frame.y().vector()),
        );
        let tau = core::f64::consts::TAU;
        for axis in AXES {
            let theta = axis.dot(y).atan2(axis.dot(x));
            for angle in [
                theta,
                theta + core::f64::consts::PI,
                -theta,
                core::f64::consts::PI - theta,
            ] {
                let turns = ((range.0 - angle) / tau).ceil();
                let t = turns.mul_add(tau, angle);
                if t <= range.1 {
                    points.push(at(t)?);
                }
            }
        }
        return Ok(());
    }
    // A helix leads along each side within a turn of an end of its range,
    // at a closed-form turning point.
    if let ogeom_geom::Curve::Helix(h) = geometry {
        helix::extremes(h, *range, placement, tol, points)?;
        return Ok(());
    }
    searched_extremes(geometry, *range, &at, placement, tol, points)
}

/// Along a curve over `range`, each coordinate's least and greatest as `at`
/// places its points: the best of 64 equal spans' ends, searched about,
/// then raised to the curve's by [`held_extremes`].
fn searched_extremes(
    geometry: &ogeom_geom::Curve,
    range: (f64, f64),
    at: &dyn Fn(f64) -> OgeomResult<Point>,
    placement: Transform,
    tol: Tolerances,
    points: &mut Vec<Point>,
) -> OgeomResult<()> {
    const N: usize = 64;
    #[allow(clippy::cast_precision_loss)]
    let step = (range.1 - range.0) / N as f64;
    let samples: Vec<(f64, Point)> = (0..=N)
        .map(|i| {
            #[allow(clippy::cast_precision_loss)]
            let t = range.0 + step * i as f64;
            at(t).map(|p| (t, p))
        })
        .collect::<OgeomResult<_>>()?;
    for axis in AXES {
        for sense in [1.0, -1.0] {
            let score = |p: Point| p.to_vector().dot(axis) * sense;
            let Some((best, _)) = samples
                .iter()
                .enumerate()
                .max_by(|a, b| score(a.1.1).total_cmp(&score(b.1.1)))
            else {
                continue;
            };
            let lo = samples[best.saturating_sub(1)].0;
            let hi = samples[(best + 1).min(N)].0;
            points.push(samples[best].1);
            if hi > lo {
                let found = solve::minimize(
                    |t| at(t).map_or(f64::INFINITY, |p| -score(p)),
                    lo,
                    hi,
                    solve::Criteria::default(),
                )?;
                points.push(at(found.value)?);
            }
        }
    }
    held_extremes(geometry, &samples, placement, at, tol, points)
}

/// How many times a sample span whose hull reaches past a side is halved
/// before the piece is searched along that side.
const SEARCH_AFTER: u32 = 6;

/// How many times a sample span is halved at most: a piece whose hull
/// still reaches past a side then takes the side out to that reach.
const HELD_HALVINGS: u32 = 24;

/// The six sides `points` reach, raised to the curve's: each span between
/// two `samples` whose hull ([`ogeom_mesh::curve_hull`]) reaches past a side
/// by more than the confusion distance is halved, the curve read at each
/// halving's middle, and searched along that side after [`SEARCH_AFTER`]
/// halvings; a piece passed over is one whose hull reaches no farther.
///
/// So every side stands at least where the curve reaches less the
/// confusion distance, and no farther than the farthest point of the curve
/// found, except where a piece [`HELD_HALVINGS`] halvings down still has
/// its hull past that by more than the confusion distance: there the side
/// stands at the hull's reach, out from the curve by at most how far that
/// piece's hull reaches past it. A curve with no hull over a span keeps
/// what the samples found there.
fn held_extremes(
    geometry: &ogeom_geom::Curve,
    samples: &[(f64, Point)],
    placement: Transform,
    at: &dyn Fn(f64) -> OgeomResult<Point>,
    tol: Tolerances,
    points: &mut Vec<Point>,
) -> OgeomResult<()> {
    let sides: [(Vector, f64); 6] =
        core::array::from_fn(|k| (AXES[k / 2], if k % 2 == 0 { 1.0 } else { -1.0 }));
    let score = |p: Point, (axis, sense): (Vector, f64)| p.to_vector().dot(axis) * sense;
    let mut best: [f64; 6] = core::array::from_fn(|k| {
        points
            .iter()
            .fold(f64::NEG_INFINITY, |m, &p| m.max(score(p, sides[k])))
    });
    let slack = tol.confusion();
    let mut pending: Vec<(f64, f64, u32)> = samples
        .windows(2)
        .map(|pair| (pair[0].0, pair[1].0, 0))
        .collect();
    while let Some((lo, hi, depth)) = pending.pop() {
        let Some(hull) = ogeom_mesh::curve_hull(geometry, (lo, hi), tol) else {
            continue;
        };
        let hull: Vec<Point> = hull.into_iter().map(|p| placement.apply(p)).collect();
        let reach: [f64; 6] = core::array::from_fn(|k| {
            hull.iter()
                .fold(f64::NEG_INFINITY, |m, &p| m.max(score(p, sides[k])))
        });
        if reach.iter().any(|r| !r.is_finite()) {
            continue;
        }
        let past = |best: &[f64; 6]| -> Vec<usize> {
            (0..6).filter(|&k| reach[k] > best[k] + slack).collect()
        };
        if past(&best).is_empty() {
            continue;
        }
        if depth == SEARCH_AFTER {
            for k in past(&best) {
                let side = sides[k];
                let found = solve::minimize(
                    |t| at(t).map_or(f64::INFINITY, |p| -score(p, side)),
                    lo,
                    hi,
                    solve::Criteria::default(),
                )?;
                let point = at(found.value)?;
                points.push(point);
                for (b, s) in best.iter_mut().zip(sides) {
                    *b = b.max(score(point, s));
                }
            }
        }
        let still = past(&best);
        if still.is_empty() {
            continue;
        }
        let mid = f64::midpoint(lo, hi);
        let middle = at(mid)?;
        if still.iter().any(|&k| score(middle, sides[k]) > best[k]) {
            points.push(middle);
            for (b, s) in best.iter_mut().zip(sides) {
                *b = b.max(score(middle, s));
            }
        }
        if depth < HELD_HALVINGS && mid > lo && mid < hi {
            pending.push((lo, mid, depth + 1));
            pending.push((mid, hi, depth + 1));
            continue;
        }
        for k in past(&best) {
            // The side out to the hull's reach, the middle's other
            // coordinates kept.
            let (axis, sense) = sides[k];
            let shift = (reach[k] - score(middle, sides[k])) * sense;
            points.push(middle + axis * shift);
            best[k] = reach[k];
        }
    }
    Ok(())
}

/// Inside a face: the mesh's leading vertex for each side, moved on
/// the exact surface as far as the side leads while it stays inside the
/// face's own chart triangles.
fn face_extremes(
    model: &Model,
    face: &Shape,
    view: Transform,
    tol: Tolerances,
    points: &mut Vec<Point>,
) -> OgeomResult<()> {
    let Some(NodeData::Face(data)) = model.node(face).map(|n| n.data()) else {
        return Ok(());
    };
    let Some(surface) = model.geometry().surface(data.surface) else {
        ogeom_bail!(Dangling, "surface is not in this model");
    };
    // A face on a ruled surface reaches no further than its boundary:
    // every point of it lies on a straight stretch of the surface that
    // ends on the boundary, and a coordinate along a straight stretch
    // leads at one end of it. The edges hold those extremes already.
    if ruled(surface) {
        return Ok(());
    }
    let placement = view * face.transform(model.datums())?;
    // A sphere's and a torus's extreme along each side is closed form,
    // and where it falls inside the face it is the face's extreme; the
    // descent below can stall short of it in a general frame.
    use ogeom_geom::Transformable as _;
    let placed = surface.transformed(&placement, tol);
    let extremes = placed
        .as_ref()
        .map_or([None; 6], |placed| closed_form_extremes(placed, tol));
    // A face covering its whole surface holds every one of them, and no
    // point of it leads past them: the mesh has nothing to add.
    if extremes.iter().all(Option::is_some) && crate::covers_whole_surface(model, face)? {
        points.extend(extremes.iter().flatten().map(|e| e.0));
        return Ok(());
    }
    let mesh = ogeom_mesh::triangulate_face(model, face, Deflection::for_tolerances(tol), tol)?;
    if mesh.positions.is_empty() {
        return Ok(());
    }
    let chart: Vec<[Point2; 3]> = (0..mesh.triangles.len())
        .filter_map(|i| mesh.triangle_parameters(i))
        .map(|t| t.map(|(u, v)| Point2::new(u, v)))
        .collect();
    if chart.len() != mesh.triangles.len() {
        return Ok(());
    }
    let inside = |p: Point2| chart.iter().any(|t| in_triangle(*t, p));
    let span = chart.iter().flatten().fold(
        (
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::INFINITY,
            f64::NEG_INFINITY,
        ),
        |b, p| (b.0.min(p.x), b.1.max(p.x), b.2.min(p.y), b.3.max(p.y)),
    );
    let lower = [span.0, span.2];
    let upper = [span.1, span.3];
    if !(upper[0] > lower[0] && upper[1] > lower[1]) {
        return Ok(());
    }
    // The chart triangles' own border: the sides only one triangle has.
    // It runs on chords of the face's boundary, and where that boundary
    // curves in the chart the chords stand outside it. A descent that
    // ends against the border was stopped by the chords, not by the
    // surface, and an extreme on the boundary is the edges' to find.
    // Each side with the chart points its last triangle gives its ends.
    let mut sides: ogeom_core::FastMap<(u32, u32), (usize, (Point2, Point2))> =
        ogeom_core::FastMap::default();
    for (t, corners) in mesh.triangles.iter().zip(&chart) {
        for (j, k) in [(0, 1), (1, 2), (2, 0)] {
            let (a, b) = (t[j], t[k]);
            let entry = sides
                .entry((a.min(b), a.max(b)))
                .or_insert((0, (corners[j], corners[k])));
            entry.0 += 1;
        }
    }
    let border: Vec<(Point2, Point2)> = sides
        .into_values()
        .filter(|(n, _)| *n == 1)
        .map(|(_, ends)| ends)
        .collect();
    let at_vertex = mesh.vertex_parameters();
    let against = ((upper[0] - lower[0]).min(upper[1] - lower[1])) * 1e-6;
    let on_border = |p: Point2| {
        border
            .iter()
            .any(|(a, b)| distance_to_segment(p, *a, *b) <= against)
    };
    // A surface its placement cannot carry is refused.
    placed?;
    // Angles are tried a whole turn either way, as the chart may run them.
    let tau = core::f64::consts::TAU;
    let inside_turned = |u: f64, v: f64, periodic_v: bool| {
        let turns: &[f64] = &[0.0, 1.0, -1.0];
        turns.iter().any(|&a| {
            let shifts: &[f64] = if periodic_v { turns } else { &[0.0] };
            shifts
                .iter()
                .any(|&b| inside(Point2::new(u + a * tau, v + b * tau)))
        })
    };
    for (p, u, v, periodic_v) in extremes.into_iter().flatten() {
        if inside_turned(u, v, periodic_v) {
            points.push(p);
        }
    }
    // The mesh stands where the face is placed; the search reads it as
    // `view` sees it.
    let seen: Vec<Point> = mesh.positions.iter().map(|p| view.apply(*p)).collect();
    for axis in AXES {
        for sense in [1.0, -1.0] {
            let score = |p: Point| p.to_vector().dot(axis) * sense;
            let Some(best) =
                (0..seen.len()).max_by(|a, b| score(seen[*a]).total_cmp(&score(seen[*b])))
            else {
                continue;
            };
            points.push(seen[best]);
            let Some((u, v)) = at_vertex[best] else {
                continue;
            };
            let refined = solve_on_face(
                |uv: &[f64]| {
                    let p = Point2::new(uv[0], uv[1]);
                    if !inside(p) {
                        return f64::INFINITY;
                    }
                    surface
                        .point_at(uv[0], uv[1], tol)
                        .map_or(f64::INFINITY, |q| -score(placement.apply(q)))
                },
                [u, v],
                lower,
                upper,
            )?;
            if let Some([u, v]) = refined
                && !on_border(Point2::new(u, v))
            {
                points.push(placement.apply(surface.point_at(u, v, tol)?));
            }
        }
    }
    Ok(())
}

/// A sphere's or a torus's extreme along each side of [`AXES`], each way:
/// the point, its parameters, and whether `v` is periodic. `None` for
/// every other surface, and where the point's parameters are not found.
fn closed_form_extremes(
    placed: &ogeom_geom::SurfaceGeometry,
    tol: Tolerances,
) -> [Option<(Point, f64, f64, bool)>; 6] {
    let mut found = [None; 6];
    for (k, toward) in AXES
        .iter()
        .flat_map(|axis| [*axis, *axis * -1.0])
        .enumerate()
    {
        found[k] = match placed {
            ogeom_geom::SurfaceGeometry::Sphere(s) => {
                let sphere = s.sphere();
                let p = sphere.centre() + toward * sphere.radius();
                ogeom_math::elementary::sphere_parameters(&sphere, p, tol)
                    .ok()
                    .map(|(u, v)| (p, u, v, false))
            }
            ogeom_geom::SurfaceGeometry::Torus(t) => {
                let torus = t.torus();
                let frame = torus.frame();
                let z = frame.z().vector();
                let along = toward.dot(z);
                let across = toward - z * along;
                let reach = across.magnitude();
                // Facing straight along the axis every parallel
                // leads equally; any one of them will do.
                let out = if reach > 1e-12 {
                    across / reach
                } else {
                    frame.x().vector()
                };
                let lean = along.hypot(reach);
                let tilt = (out * reach + z * along) / lean;
                let p = frame.origin() + out * torus.major_radius() + tilt * torus.minor_radius();
                ogeom_math::elementary::torus_parameters(&torus, p, tol)
                    .ok()
                    .map(|(u, v)| (p, u, v, true))
            }
            _ => None,
        };
    }
    found
}

/// A local descent from `start` inside the chart window; `None` where it
/// found nothing better than the start.
fn solve_on_face(
    f: impl FnMut(&[f64]) -> f64,
    start: [f64; 2],
    lower: [f64; 2],
    upper: [f64; 2],
) -> OgeomResult<Option<[f64; 2]>> {
    let step = ((upper[0] - lower[0]).min(upper[1] - lower[1]) * 1e-2).max(1e-9);
    let found = ogeom_math::minimize_local(f, &start, &lower, &upper, step, 1e-15, 2000)?;
    Ok(found
        .value
        .is_finite()
        .then(|| [found.point[0], found.point[1]]))
}

fn distance_to_segment(p: Point2, a: Point2, b: Point2) -> f64 {
    let (dx, dy) = (b.x - a.x, b.y - a.y);
    let squared = dx * dx + dy * dy;
    let t = if squared > 0.0 {
        (((p.x - a.x) * dx + (p.y - a.y) * dy) / squared).clamp(0.0, 1.0)
    } else {
        0.0
    };
    (p.x - a.x - dx * t).hypot(p.y - a.y - dy * t)
}

fn in_triangle(t: [Point2; 3], p: Point2) -> bool {
    let cross =
        |a: Point2, b: Point2, c: Point2| (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x);
    let (d1, d2, d3) = (
        cross(t[0], t[1], p),
        cross(t[1], t[2], p),
        cross(t[2], t[0], p),
    );
    let eps = 1e-12;
    let neg = d1 < -eps || d2 < -eps || d3 < -eps;
    let pos = d1 > eps || d2 > eps || d3 > eps;
    !(neg && pos)
}
