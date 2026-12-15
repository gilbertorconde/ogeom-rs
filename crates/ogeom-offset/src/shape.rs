//! Offsetting a solid, and the shelling built on it.
//!
//! The topology-preserving offset: every face's surface moves along its own
//! outward normal (a plane translates, a cylinder's radius grows or
//! shrinks), and the topology is rebuilt one-for-one on the moved surfaces.
//! Vertices re-solve where their planes now meet, edges re-derive on the
//! moved supports with their directions and parameterizations preserved, and
//! band faces rebuild through [`make_revolution_band`] so seams stay seams.
//! Corners stay sharp: this is the parallel solid of the intersection join,
//! not the rounded Minkowski body.
//!
//! Shelling is the offset pointed inward and the boolean pointed at the
//! result: the cavity is the inward offset with the *removed* faces left
//! exactly where they were, so it reaches the boundary at the openings,
//! and the cut's same-domain resolution melts the flush faces away, which is
//! what opens the shell.
//!
//! A face on a surface outside the five analytics (a spline, revolution,
//! extrusion, trimmed or offset surface) has no same-family parallel: it
//! moves to a fit of its parallel at its own chart's parameters, run on
//! past the face so its moved neighbours meet it, its poles moved along
//! the limit of the normals there. The fit's
//! measured deviation widens the moved face.
//!
//! The honest limits, refused by name: a free-form face moved past its
//! radius of curvature (its parallel folds) or whose fit misses its bound,
//! vertices whose seats leave them under-determined, and offsets that
//! collapse the solid. Edges between moved supports re-derive exactly where
//! a line or circle exists; anywhere else the pair's own intersection is
//! marched and fitted, with its stated slop widening the edge; an edge
//! that sits unmoved on both supports rebuilds on its own curve.

use crate::wire2d::Join;
use ogeom_algo::{
    Built, History, edge_vertices, make_edge, make_edge_between, make_face_with_pcurves,
    make_revolution_band, make_vertex, sew,
};
use ogeom_core::{OgeomResult, Tolerances, ogeom_bail};
use ogeom_geom::Curve3d as _;
use ogeom_geom::{Curve, CylinderSurface, LineCurve, PlaneSurface, SurfaceGeometry};
use ogeom_math::{Cylinder, Frame, Plane, Point, Vector};
use ogeom_topo::{
    EdgeData, EdgeRepr, Filter, Model, NodeData, Orientation, Shape, ShapeType, TShapeId, explore,
    explore_unique,
};

use ogeom_core::FastMap;

/// Whether `surface` is outside the five analytic families, its parallel
/// a fit.
fn is_free_form(surface: &SurfaceGeometry) -> bool {
    !matches!(
        surface,
        SurfaceGeometry::Plane(_)
            | SurfaceGeometry::Cylinder(_)
            | SurfaceGeometry::Cone(_)
            | SurfaceGeometry::Sphere(_)
            | SurfaceGeometry::Torus(_)
    )
}

/// The independent normals a vertex's seats offer, their amounts, and the
/// seats offering them.
type Seats = (Vec<Vector>, Vec<f64>, Vec<usize>);

/// The displacement constraint one face puts on a point of itself.
///
/// The point counts as on the face within the last argument's distance.
type Displacement<'a> =
    dyn Fn(&Model, usize, Point, f64) -> OgeomResult<Option<(Vector, f64)>> + 'a;

/// A tenth of a micron in every unit: what a fitted support (a drafted
/// wall, its border rows) holds to.
pub(crate) fn support_fit_target(tol: Tolerances) -> f64 {
    1e-4 / tol.scale()
}

/// Canonicalize a solid whose topology is *placed*: a node placed twice (a
/// prism's far cap reusing the profile's nodes under the travel), or any
/// occurrence standing away from its node under a location (a solid moved
/// as a whole).
///
/// The rebuild below resolves everything by node, in the node's own frame,
/// which is one name for two places on an instanced solid and the wrong
/// place on a moved one. Baking restates every occurrence as its own node
/// in world coordinates, and the caller's face handles ride the bake's
/// history. A solid whose nodes each stand where they are placed passes
/// through untouched.
pub(crate) fn canonical_input(
    model: &mut Model,
    solid: &Shape,
    handles: &[Shape],
    tol: Tolerances,
) -> OgeomResult<(Shape, Vec<Shape>, Option<ogeom_algo::History>)> {
    let probe = Point::new(0.123_456_789, 9.87, -3.21);
    let mut seen: FastMap<TShapeId, Point> = FastMap::default();
    let mut instanced = false;
    'outer: for kind in [ShapeType::Vertex, ShapeType::Edge, ShapeType::Face] {
        for occurrence in explore(model, solid, Filter::OfType(kind))? {
            let at = occurrence.transform(model.datums())?.apply(probe);
            if at.distance(probe) > tol.confusion() {
                instanced = true;
                break 'outer;
            }
            match seen.entry(occurrence.node()) {
                ogeom_core::collections::hash_map::Entry::Occupied(held) => {
                    if held.get().distance(at) > tol.confusion() {
                        instanced = true;
                        break 'outer;
                    }
                }
                ogeom_core::collections::hash_map::Entry::Vacant(slot) => {
                    slot.insert(at);
                }
            }
        }
    }
    if !instanced {
        return Ok((solid.clone(), handles.to_vec(), None));
    }
    let baked = ogeom_algo::baked_shape(model, solid, tol)?;
    let mapped = handles
        .iter()
        .map(|h| match baked.history.trace(h) {
            [one] => Ok(one.clone()),
            traced => ogeom_bail!(
                Construction,
                "a face handle resolved to {} faces through the canonical \
                 rebuild; the reference is ambiguous",
                traced.len()
            ),
        })
        .collect::<OgeomResult<Vec<Shape>>>()?;
    Ok((baked.shape, mapped, Some(baked.history)))
}

/// Offset a solid by `offset`: positive grows it, negative shrinks it, and
/// the topology is preserved one-for-one where every face keeps a place in
/// the offset.
///
/// Where a face has none (a wall or step thinner than the offset, a
/// narrow part's faces moving past each other) on a solid of planar faces,
/// the face vanishes: the offset is built from each face's slab (see the
/// `vanishing` module), the narrow part is taken whole, a solid may come
/// apart into several, and the history deletes each vanished face and
/// takes each kept one to what is left of its moved copy.
///
/// Shrunk past a convex round's radius (a cylinder, torus or sphere that
/// bulges out of the material), the round has no place in the offset: the
/// offset is that of the solid with the round taken away and its edge left
/// sharp, and the history deletes the round.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if an
/// edge or vertex falls outside what this rebuild re-derives, a free-form
/// face is moved past its radius of curvature (see the module
/// documentation), or the offset collapses the solid;
/// [`OgeomError::NotDone`](ogeom_core::OgeomError::NotDone) if a free-form
/// face's parallel does not fit within its bound.
pub fn offset_shape(
    model: &mut Model,
    solid: &Shape,
    offset: f64,
    tol: Tolerances,
) -> OgeomResult<Built> {
    if !offset.is_finite() || offset.abs() <= tol.confusion() {
        ogeom_bail!(Construction, "an offset of {offset} moves nothing");
    }
    let (canonical, _, prefix) = canonical_input(model, solid, &[], tol)?;
    if let Some(prefix) = prefix {
        let mut out = offset_shape(model, &canonical, offset, tol)?;
        out.history = prefix.then(&out.history);
        return Ok(out);
    }
    match rebuilt(model, solid, &|_| offset, &|_| None, tol)
        .and_then(|b| right_side_out(model, b, tol))
    {
        Err(refused @ ogeom_core::OgeomError::Construction(_)) => {
            // Moved inward past a convex round's radius, the round has no
            // place in the offset: the offset is the solid's without it,
            // which runs this whole chain again on the sharp solid.
            if offset < 0.0 {
                let rounds = consumed_rounds(model, solid, &[], -offset, tol)?;
                if !rounds.is_empty()
                    && let Ok(sharp) = ogeom_bool::remove_faces(model, solid, &rounds, tol)
                    && let Ok(mut out) = offset_shape(model, &sharp.shape, offset, tol)
                {
                    out.history = sharp.history.then(&out.history);
                    return Ok(out);
                }
            }
            // A face the offset leaves no room for: the slabs build the
            // offset without it, on a solid of planar faces.
            match crate::vanishing::offset_by_slabs(model, solid, offset, tol) {
                Ok(Some(built)) => Ok(built),
                _ => Err(refused),
            }
        }
        done => done,
    }
}

/// The convex rounds of `solid` a move of `reach` into its material
/// consumes: its cylinders, tori (by their tubes) and spheres of radius
/// no more than `reach` that bulge out of the material, but the faces of
/// `skip`. The parallel body of a convex round moved in past its radius
/// is the parallel body of the sharp edge it rounds: the round has no
/// place in it.
fn consumed_rounds(
    model: &Model,
    solid: &Shape,
    skip: &[TShapeId],
    reach: f64,
    tol: Tolerances,
) -> OgeomResult<Vec<Shape>> {
    let mut out = Vec::new();
    for face in explore_unique(model, solid, ShapeType::Face)? {
        if skip.contains(&face.node()) {
            continue;
        }
        let Some(NodeData::Face(data)) = model.node(&face).map(ogeom_topo::TShape::data) else {
            continue;
        };
        let mut surface = model.geometry().surface(data.surface);
        while let Some(SurfaceGeometry::Trimmed(t)) = surface {
            surface = Some(t.basis());
        }
        let placement = face.transform(model.datums())?;
        let scale = placement.scale_factor().abs();
        let (at, normal) = ogeom_algo::face_normal(model, &face, tol)?;
        // The centre of curvature the face bulges away from, and the
        // radius about it.
        let (centre, radius) = match surface {
            Some(SurfaceGeometry::Cylinder(c)) => {
                let frame = c.cylinder().frame();
                let origin = placement.apply(frame.origin());
                let axis = placement.apply_direction(frame.z(), tol)?.vector();
                let q = at - origin;
                (origin + axis * q.dot(axis), c.cylinder().radius() * scale)
            }
            Some(SurfaceGeometry::Sphere(sp)) => (
                placement.apply(sp.sphere().centre()),
                sp.sphere().radius() * scale,
            ),
            Some(SurfaceGeometry::Torus(t)) => {
                let torus = t.torus();
                let origin = placement.apply(torus.centre());
                let axis = placement.apply_direction(torus.frame().z(), tol)?.vector();
                let q = at - origin;
                let flat = q - axis * q.dot(axis);
                if flat.magnitude() <= tol.confusion() {
                    continue;
                }
                let tube = origin + flat * (torus.major_radius() * scale / flat.magnitude());
                (tube, torus.minor_radius() * scale)
            }
            _ => continue,
        };
        if radius <= reach + tol.confusion() && normal.dot(at - centre) > 0.0 {
            out.push(face);
        }
    }
    Ok(out)
}

/// `solid` hollowed as [`make_thick_solid_with`] hollows it, through the
/// solid without the convex rounds a wall of `thickness` consumes: the
/// cavity is that sharp solid's, and the walls are its shell taken in
/// common with `solid`, so the outer skin keeps its rounds. `None` where
/// no round is consumed or the rounds do not come away.
fn shell_past_rounds(
    model: &mut Model,
    solid: &Shape,
    removed: &[Shape],
    thickness: f64,
    join: Join,
    tol: Tolerances,
) -> OgeomResult<Option<Built>> {
    let skip: Vec<TShapeId> = removed.iter().map(Shape::node).collect();
    let rounds = consumed_rounds(model, solid, &skip, thickness, tol)?;
    if rounds.is_empty() {
        return Ok(None);
    }
    let Ok(sharp) = ogeom_bool::remove_faces(model, solid, &rounds, tol) else {
        return Ok(None);
    };
    let mut openings = Vec::with_capacity(removed.len());
    for face in removed {
        match sharp.history.trace(face) {
            [one] => openings.push(one.clone()),
            _ => return Ok(None),
        }
    }
    let shell = make_thick_solid_with(model, &sharp.shape, &openings, thickness, join, tol)?;
    let mut result = ogeom_bool::common(model, solid, &shell.shape, tol)?;
    for face in removed {
        result.history.delete(face);
    }
    Ok(Some(result))
}

/// [`offset_shape`] with a choice of how the moved faces meet across an
/// edge.
///
/// [`Join::Intersection`] is [`offset_shape`]: the moved faces run on to
/// their meeting and corners stay sharp. [`Join::Arc`] gives the rounded
/// parallel body, every point within `offset.abs()` of the solid (grown)
/// or every point of it at least that far inside (shrunk): each edge
/// convex on the side the faces move toward is rounded by a cylinder of
/// that radius about the old edge (the exact round of its curve), and a
/// ball closes each corner where several meet. Edges concave on that side,
/// and edges where the faces meet tangentially, are the same under either
/// join.
///
/// History: as [`offset_shape`]'s, then each rounded edge generates its
/// round.
///
/// # Errors
///
/// As [`offset_shape`], and for [`Join::Arc`] if the rounding fails.
pub fn offset_shape_with(
    model: &mut Model,
    solid: &Shape,
    offset: f64,
    join: Join,
    tol: Tolerances,
) -> OgeomResult<Built> {
    let moved = offset_shape(model, solid, offset, tol)?;
    if join != Join::Arc {
        return Ok(moved);
    }
    let edges = growing_edges(model, &moved.shape, &[], offset > 0.0, tol)?;
    if edges.is_empty() {
        return Ok(moved);
    }
    let rounded = ogeom_fillet::BlendRequest::new()
        .round(edges, offset.abs())
        .build(model, &moved.shape, tol)?;
    Ok(Built::new(
        rounded.shape,
        moved.history.then(&rounded.history),
    ))
}
/// The circle `first` and `second`, moved, meet along in place of
/// `circle` (over `range` of it): their own analytic intersection's circle
/// nearest it, or the circle they stay tangent along. `None` where they
/// meet along nothing circular there.
fn moved_circle(
    circle: &ogeom_math::Circle,
    range: (f64, f64),
    first: &SurfaceGeometry,
    second: &SurfaceGeometry,
    tol: Tolerances,
) -> OgeomResult<Option<ogeom_math::Circle>> {
    // The moved pair's own analytic intersection, taken in the circle's
    // old frame so parameters and orientations carry.
    let found = ogeom_intersect::intersect_surfaces(
        first,
        second,
        ogeom_intersect::IntersectOptions::default(),
        tol,
    )?;
    let ogeom_intersect::SurfaceIntersection::Along(candidates) = found else {
        ogeom_bail!(
            Construction,
            "the moved faces no longer meet along the edge they \
             shared; the offset collapses it"
        );
    };
    let mut best: Option<(ogeom_math::Circle, f64)> = None;
    for section in &candidates {
        let Curve::Circle(cc) = &section.curve else {
            continue;
        };
        let candidate = cc.circle();
        let score = candidate.centre().distance(circle.centre())
            + (candidate.radius() - circle.radius()).abs();
        if best.as_ref().is_none_or(|(_, held)| score < *held) {
            best = Some((candidate, score));
        }
    }
    match best {
        Some((found, _)) => Ok(Some(found)),
        None => tangent_circle(circle, range, first, second, tol),
    }
}

/// The circle two moved supports still touch along where they met
/// tangentially along `circle` over its parameters `range`: a band's torus
/// and the round running into it share a circle of contact, and moved
/// alike they share its parallel, which no transversal intersection
/// reports. Three points of the edge carried to their feet on the first
/// support fix it; the edge's own points, not the whole circle's, since a
/// torus folded over itself (a spindle) holds nearer feet past the face.
/// `None` unless the edge's span of it lies on both supports within the
/// confusion.
fn tangent_circle(
    circle: &ogeom_math::Circle,
    range: (f64, f64),
    first: &SurfaceGeometry,
    second: &SurfaceGeometry,
    tol: Tolerances,
) -> OgeomResult<Option<ogeom_math::Circle>> {
    let on = |c: &ogeom_math::Circle, angle: f64| {
        let frame = c.frame();
        frame.origin()
            + (frame.x().vector() * angle.cos() + frame.y().vector() * angle.sin()) * c.radius()
    };
    let at = |i: u32, n: u32| range.0 + (range.1 - range.0) * f64::from(i) / f64::from(n);
    let mut feet = [Point::ORIGIN; 3];
    for (i, foot) in (0..3).zip(feet.iter_mut()) {
        *foot = ogeom_geom::project_on_surface(first, on(circle, at(i, 2)), 17, tol)?.point;
    }
    let Ok(moved) = ogeom_math::Circle::through(feet[0], feet[1], feet[2], tol) else {
        return Ok(None);
    };
    // The moved circle in the old one's frame, so the edge's angles carry.
    for i in 0..=8 {
        let p = ogeom_geom::project_on_surface(first, on(circle, at(i, 8)), 17, tol)?.point;
        if moved.distance_to(p) > tol.confusion()
            || ogeom_geom::project_on_surface(second, p, 17, tol)?.distance > tol.confusion()
        {
            return Ok(None);
        }
    }
    Ok(Some(moved))
}

/// The offset solid, unless the offset ran its faces through each other.
///
/// Driven inward past half the solid's thickness, opposite faces cross and
/// the rebuild closes a body turned inside out there, which the boolean and
/// every measure downstream would read as material.
fn right_side_out(model: &Model, built: Built, tol: Tolerances) -> OgeomResult<Built> {
    if !ogeom_algo::inside_out_faces(model, &built.shape, tol)?.is_empty() {
        ogeom_bail!(
            Construction,
            "the offset runs the solid's faces through each other and \
             collapses it"
        );
    }
    Ok(built)
}

/// Offset some faces of a solid by `distance` along their outward normals
/// (negative moves them into the material), the faces around them
/// following: a plane moves parallel, a cylinder, cone, sphere or torus
/// changes radius about its own axis or centre, and each neighbour stays on
/// its own surface, its edges re-derived where the moved faces now meet it.
/// Where it can, the topology is kept one for one, so the history maps
/// every face to the face it became.
///
/// A move that takes a face past a neighbour (a boss top pushed down to
/// the base or below it, a pocket floor pushed up past the top, a side
/// pushed in to a chamfer's far edge) changes the topology. The moved planar faces
/// then sweep slabs, each bounded by its neighbours' surfaces, and the
/// result is the solid less the slabs (moved in) or joined with them
/// (moved out). A slab is built only where it is exactly the region swept:
///
/// - every neighbour of a moved face contains the direction it moves in
///   (a plane square to it, a cylinder or an extrusion along it), or
/// - every face of the solid is planar, and each neighbour that does not
///   contain the move is a four-sided face the moved plane stops at or
///   short of, so its strip of the slab is the part the move passes, or
/// - one cylinder face is offset alone, every neighbour a plane square to
///   its axis or through it, the face one band of heights between at most
///   two angles: its slab lies between the two radii (a round boss grown
///   to hang over the block, a round pocket opened out through its sides).
///
/// A planar face's sweep runs only where the move reaches past a
/// neighbour: a moved face's plane reaches or passes a corner of a face
/// beside it. A cylinder face's runs wherever the rebuild refuses, its
/// refusals carrying the rebuild's reason. A face
/// moves through empty space or through material, never from one into
/// the other: moved out, its slab must not overlap the solid; moved in, no
/// face of the solid strictly inside its slab may face against the move.
/// A face moved in past the far side of the solid opens a hole through it.
/// Faces moved by different amounts past their neighbours, into and out of
/// the solid at once or two beside each other, move one amount at a time,
/// each as one offset, on a solid whose every face is planar. Every order
/// of the amounts must build and give the same faces: on the same planes,
/// facing the same way, with the same edges to within the confusion
/// distance. Every face must lie on a plane an unmoved face stands on or a
/// moved face was asked to, and a face no order keeps must be proved gone
/// by its own and its neighbours' planes as asked.
/// A slab's face left on a plane the solid already has (a boss pushed
/// flush) stays a face of its own. History: each moved face maps to what
/// is left of its moved copy, or is deleted where nothing is; the other
/// faces follow the boolean.
///
/// # Errors
///
/// As [`offset_shape`], and additionally if `distance` moves nothing or a
/// face is not a face of `solid`. A move past a neighbour where no slab is
/// exact keeps the rebuild's refusal. A sweep is refused by name where:
///
/// - faces moved by different amounts (into and out of the solid at once,
///   or two meeting along an edge) give different faces in different
///   orders, build in some orders and not others, leave a face on a plane
///   no face stands on or was moved to, take away a face whose planes do
///   not prove it gone, are on a solid with a face that is not planar, or
///   are more than three amounts, or two amounts within twice the
///   confusion distance;
/// - a cylinder face is offset to its axis or past it, with other faces,
///   beside a neighbour that is not a plane square to its axis or through
///   it, or is stepped or holed;
/// - a moved outline crosses itself;
/// - a neighbour that does not contain the move is passed, whole or in
///   part, or is not a four-sided face meeting one other face at each of
///   the moved face's corners on it;
/// - a face moved out runs into the solid, or one moved in crosses a gap;
/// - the solid has an inner void;
/// - the result is not one sound solid of one shell (nothing left, cut
///   apart, or crossing itself).
pub fn offset_faces(
    model: &mut Model,
    solid: &Shape,
    faces: &[Shape],
    distance: f64,
    tol: Tolerances,
) -> OgeomResult<Built> {
    if !distance.is_finite() || distance.abs() <= tol.confusion() {
        ogeom_bail!(Construction, "an offset of {distance} moves nothing");
    }
    let (canonical, mapped, prefix) = canonical_input(model, solid, faces, tol)?;
    if let Some(prefix) = prefix {
        let mut out = offset_faces(model, &canonical, &mapped, distance, tol)?;
        out.history = prefix.then(&out.history);
        return Ok(out);
    }
    let chosen = chosen_faces(model, solid, faces)?;
    let amount = |face: &Shape| {
        if chosen.contains(&face.node()) {
            distance
        } else {
            0.0
        }
    };
    match rebuilt(model, solid, &amount, &|_| None, tol)
        .and_then(|built| still_sound(model, solid, &chosen, built, tol))
    {
        Err(refused @ ogeom_core::OgeomError::Construction(_)) => {
            crate::past::moved_past(model, solid, &amount, refused, tol)
        }
        other => other,
    }
}

/// Move some faces of a solid rigidly by `transform` (a translation or a
/// rotation), the faces around them following as in [`offset_faces`]:
/// each moved face keeps its surface, carried by the transform, and each
/// neighbour stays on its own.
///
/// # Errors
///
/// As [`offset_faces`], and if `transform` is not a rigid motion: a scale
/// or a reflection changes the faces themselves, not where they stand.
/// Past a neighbour, a translation moves each planar face as an offset by
/// its part along the face's normal does, and leaves a curved face where it
/// is only if it runs along the face's surface (a cylinder along its axis).
/// A curved face moved any other way is refused by name; a rotation keeps
/// the rebuild's refusal.
pub fn move_faces(
    model: &mut Model,
    solid: &Shape,
    faces: &[Shape],
    transform: &ogeom_math::Transform,
    tol: Tolerances,
) -> OgeomResult<Built> {
    use ogeom_geom::Transformable as _;
    use ogeom_math::TransformKind;
    if !matches!(
        transform.kind(),
        TransformKind::Identity | TransformKind::Translation | TransformKind::Rotation
    ) {
        ogeom_bail!(
            Construction,
            "moving faces takes a translation or a rotation; a scale or a \
             reflection reshapes them"
        );
    }
    if transform.kind() == TransformKind::Identity {
        ogeom_bail!(Construction, "the identity moves nothing");
    }
    let (canonical, mapped, prefix) = canonical_input(model, solid, faces, tol)?;
    if let Some(prefix) = prefix {
        let mut out = move_faces(model, &canonical, &mapped, transform, tol)?;
        out.history = prefix.then(&out.history);
        return Ok(out);
    }
    let chosen = chosen_faces(model, solid, faces)?;
    // Each surface is stated in its face's own frame: the motion is taken
    // into that frame, so the placed surface moves as the world one would.
    let mut moved: FastMap<TShapeId, SurfaceGeometry> = FastMap::default();
    for face in explore(model, solid, Filter::OfType(ShapeType::Face))? {
        if !chosen.contains(&face.node()) || moved.contains_key(&face.node()) {
            continue;
        }
        let Some(NodeData::Face(data)) = model.node(&face).map(ogeom_topo::TShape::data) else {
            ogeom_bail!(Construction, "face node holds no face data");
        };
        let Some(surface) = model.geometry().surface(data.surface) else {
            ogeom_bail!(Dangling, "face refers to a surface not in this model");
        };
        let placement = face.transform(model.datums())?;
        let local = placement.inverse()? * *transform * placement;
        moved.insert(face.node(), surface.transformed(&local, tol)?);
    }
    let refused = match rebuilt(
        model,
        solid,
        &|_| 0.0,
        &|face| moved.get(&face.node()).cloned(),
        tol,
    )
    .and_then(|built| still_sound(model, solid, &chosen, built, tol))
    {
        Err(refused @ ogeom_core::OgeomError::Construction(_)) => refused,
        other => return other,
    };
    // Past a neighbour, a translated plane stands where an offset by the
    // translation's part along its normal puts it; the part along the
    // plane moves nothing its neighbours do not re-derive. A curved face
    // stands still only where the translation runs along its surface (a
    // cylinder along its axis); moved any other way, no slab is exact and
    // the move is refused by name.
    if transform.kind() != TransformKind::Translation {
        return Err(refused);
    }
    let shift = transform.apply(Point::ORIGIN) - Point::ORIGIN;
    let mut amounts: FastMap<TShapeId, f64> = FastMap::default();
    for face in explore(model, solid, Filter::OfType(ShapeType::Face))? {
        if !chosen.contains(&face.node()) || amounts.contains_key(&face.node()) {
            continue;
        }
        let planar = matches!(
            crate::past::surface_of(model, &face),
            Some(SurfaceGeometry::Plane(_))
        );
        let amount = if planar {
            ogeom_algo::face_normal(model, &face, tol)?.1.dot(shift)
        } else if crate::past::holds(model, &face, shift, tol)? {
            0.0
        } else {
            ogeom_bail!(
                Construction,
                "a curved face moved off its own surface past its neighbours \
                 is not built: no slab is exact for it ({refused})"
            );
        };
        amounts.insert(face.node(), amount);
    }
    crate::past::moved_past(
        model,
        solid,
        &|face| amounts.get(&face.node()).copied().unwrap_or(0.0),
        refused,
        tol,
    )
}

/// The edited solid, unless the edit ran a face through the rest of it.
///
/// Only the faces the edit touched can have gone wrong: the ones it moved
/// and every face sharing a vertex with them, whose boundaries followed.
/// Driven past the faces across from it, a moved face turns the solid
/// inside out there; driven into them, it crosses them.
fn still_sound(
    model: &mut Model,
    solid: &Shape,
    chosen: &ogeom_core::FastSet<TShapeId>,
    built: Built,
    tol: Tolerances,
) -> OgeomResult<Built> {
    let faces = explore_unique(model, solid, ShapeType::Face)?;
    let mut corners: ogeom_core::FastSet<TShapeId> = ogeom_core::FastSet::default();
    for face in faces.iter().filter(|f| chosen.contains(&f.node())) {
        for v in explore_unique(model, face, ShapeType::Vertex)? {
            corners.insert(v.node());
        }
    }
    let mut touched: Vec<Shape> = Vec::new();
    for face in &faces {
        let near = chosen.contains(&face.node())
            || explore_unique(model, face, ShapeType::Vertex)?
                .iter()
                .any(|v| corners.contains(&v.node()));
        if near {
            touched.extend(built.history.trace(face).iter().cloned());
        }
    }
    if !ogeom_algo::inside_out_faces(model, &built.shape, tol)?.is_empty() {
        ogeom_bail!(
            Construction,
            "the moved faces run past the faces across from them and turn \
             the solid inside out"
        );
    }
    if !ogeom_algo::check_self_intersection_near(model, &built.shape, &touched, tol)?.is_empty() {
        ogeom_bail!(
            Construction,
            "the moved faces run into the rest of the solid; the edit would \
             make it cross itself"
        );
    }
    if touched.iter().try_fold(false, |out, face| {
        Ok::<_, ogeom_core::OgeomError>(out || hole_left_outside(model, face, tol)?)
    })? {
        ogeom_bail!(
            Construction,
            "a moved face leaves a hole of a face outside its outline; the \
             face no longer holds it"
        );
    }
    Ok(built)
}

/// Whether a hole of `face` stands outside its outline. The rebuild trims
/// a neighbour's outline where a moved face meets it and carries its holes
/// as they were, so an outline moved past a hole leaves it outside, whole
/// or in part.
///
/// A hole edge that meets an outline edge anywhere, crossing or touching,
/// counts as outside. With no such contact each hole's wire, being
/// connected, lies wholly inside the outline or wholly outside it, and one
/// corner says which; a corner not proven inside counts as outside.
fn hole_left_outside(model: &mut Model, face: &Shape, tol: Tolerances) -> OgeomResult<bool> {
    // Only a plane's first wire is surely its outline: a curved band can
    // be bounded by two rings, neither outside the other.
    if !matches!(
        crate::past::surface_of(model, face),
        Some(SurfaceGeometry::Plane(_))
    ) {
        return Ok(false);
    }
    let Some(outer) = model.outer_wire(face)? else {
        return Ok(false);
    };
    let holes: Vec<Shape> = model
        .children_of(face)?
        .into_iter()
        .filter(|w| !w.is_same(&outer))
        .collect();
    if holes.is_empty() {
        return Ok(false);
    }
    let rim = placed_edges(model, &outer, tol)?;
    let Some(surface) = model
        .node(face)
        .and_then(|n| n.data().as_face())
        .map(|d| d.surface)
    else {
        ogeom_bail!(Construction, "face node holds no face data");
    };
    let outline =
        ogeom_algo::make_face_on(model, surface, std::slice::from_ref(&outer), tol)?.shape;
    let outline = outline.located(face.location().clone());
    for hole in &holes {
        let edges = placed_edges(model, hole, tol)?;
        for a in &edges {
            for b in &rim {
                if edges_meet(model, a, b, tol)? {
                    return Ok(true);
                }
            }
        }
        let Some((_, curve, (lo, _))) = edges.first() else {
            continue;
        };
        let p = curve.point_at(*lo, tol)?;
        let at = ogeom_algo::classify_on_face(
            model,
            &outline,
            p,
            ogeom_mesh::Deflection::default(),
            tol,
        )?;
        // On is within the outline's mesh band, not proven inside.
        if at != ogeom_algo::Containment::In {
            return Ok(true);
        }
    }
    Ok(false)
}

/// An edge with its placed curve and parameter range.
type PlacedEdge = (Shape, Curve, (f64, f64));

/// A wire's edges with their placed curves and parameter ranges.
fn placed_edges(model: &Model, wire: &Shape, tol: Tolerances) -> OgeomResult<Vec<PlacedEdge>> {
    let mut edges = Vec::new();
    for e in explore_unique(model, wire, ShapeType::Edge)? {
        let Some((curve, range)) = ogeom_algo::placed_edge_curve(model, &e, tol)? else {
            ogeom_bail!(Construction, "a face's edge holds no curve");
        };
        edges.push((e, curve, range));
    }
    Ok(edges)
}

/// Whether two edges cross or touch within their ranges. Edges whose
/// bounds are apart do not; otherwise both must be lines or conics, whose
/// meeting is solved in closed form, or the move is refused.
fn edges_meet(
    model: &Model,
    (a, curve_a, range_a): &PlacedEdge,
    (b, curve_b, range_b): &PlacedEdge,
    tol: Tolerances,
) -> OgeomResult<bool> {
    let bounds_a = ogeom_algo::shape_bounds(model, a, tol)?;
    if !bounds_a.intersects(&ogeom_algo::shape_bounds(model, b, tol)?) {
        return Ok(false);
    }
    if !(closed_form(curve_a) && closed_form(curve_b)) {
        ogeom_bail!(
            Construction,
            "a moved face's hole runs near its outline along a curve that is \
             not a line or conic; whether the outline leaves it is not read \
             exactly, and the move is not built"
        );
    }
    let found = ogeom_intersect::intersect_curves(
        curve_a,
        curve_b,
        ogeom_intersect::CurveCurveOptions::for_tolerances(tol),
        tol,
    )?;
    let slack = tol.parametric();
    let within = |t: f64, (lo, hi): (f64, f64)| t >= lo - slack && t <= hi + slack;
    let shared =
        |(p, q): (f64, f64), (lo, hi): (f64, f64)| p.min(q) <= hi + slack && p.max(q) >= lo - slack;
    Ok(found
        .crossings
        .iter()
        .any(|c| within(c.on_a, *range_a) && within(c.on_b, *range_b))
        || found
            .overlaps
            .iter()
            .any(|o| shared(o.on_a, *range_a) && shared(o.on_b, *range_b)))
}

/// Whether a curve is a line, circle or ellipse, trimmed or not.
fn closed_form(curve: &Curve) -> bool {
    match curve {
        Curve::Line(_) | Curve::Circle(_) | Curve::Ellipse(_) => true,
        Curve::Trimmed(t) => closed_form(t.basis()),
        _ => false,
    }
}

/// The faces named, each checked to be one of the solid's.
fn chosen_faces(
    model: &Model,
    solid: &Shape,
    faces: &[Shape],
) -> OgeomResult<ogeom_core::FastSet<TShapeId>> {
    if faces.is_empty() {
        ogeom_bail!(Construction, "no face was named to move");
    }
    let own: ogeom_core::FastSet<TShapeId> =
        explore(model, solid, Filter::OfType(ShapeType::Face))?
            .iter()
            .map(Shape::node)
            .collect();
    for face in faces {
        if !own.contains(&face.node()) {
            ogeom_bail!(Construction, "a named face is not a face of the solid");
        }
    }
    Ok(faces.iter().map(Shape::node).collect())
}

/// Hollow a solid into a shell of the given wall `thickness`, opening it at
/// the `removed` faces.
///
/// Two constructions, chosen by the opening's neighbours. When a removed
/// face meets every neighbour across a corner, the cavity is the inward
/// offset of every kept face with the removed faces left in place,
/// subtracted through the boolean; the flush faces melt away, which is
/// what opens the shell. When a removed face has a *tangent* neighbour (a
/// blend melting into the face it rounds), leaving it in place would tear
/// the shared vertices, so instead the whole solid offsets inward and each
/// removed face's cavity image extrudes back out through the opening; the
/// rim a tangent opening leaves is the tapering strip a true
/// constant-thickness wall has there, which is correct rather than a
/// defect.
///
/// On a solid of planar faces, a wall or step thinner than `thickness`
/// leaves no cavity behind it and stays solid, the cavity built without
/// the faces it has no room for, as [`offset_shape`] builds an offset.
///
/// A wall at least as thick as a convex round's radius leaves the round
/// no place in the cavity: the cavity is that of the solid with the round
/// taken away, its corner sharp, while the outer skin keeps the round.
///
/// # Errors
///
/// As [`offset_shape`], and additionally if `thickness` is not a usable
/// length, a removed face is not a face of `solid`, or a tangent opening is
/// not planar.
pub fn make_thick_solid(
    model: &mut Model,
    solid: &Shape,
    removed: &[Shape],
    thickness: f64,
    tol: Tolerances,
) -> OgeomResult<Built> {
    make_thick_solid_with(model, solid, removed, thickness, Join::Intersection, tol)
}

/// [`make_thick_solid`] with a choice of how the walls meet across an edge.
///
/// [`Join::Intersection`] extends the walls until they meet: sharp corners,
/// what [`make_thick_solid`] builds. [`Join::Arc`] rounds them about each
/// edge that is convex on the side the walls grow toward, a cylinder of the
/// wall thickness about the edge and a ball about a corner where several
/// meet: the rolling ball's parallel body. Where the growing side is
/// concave the two joins agree, and the opening faces stay flush either
/// way.
///
/// # Errors
///
/// As [`make_thick_solid`], and for [`Join::Arc`] where an opening meets a
/// tangent neighbour or the rounding fails.
pub fn make_thick_solid_with(
    model: &mut Model,
    solid: &Shape,
    removed: &[Shape],
    thickness: f64,
    join: Join,
    tol: Tolerances,
) -> OgeomResult<Built> {
    if !thickness.is_finite() || thickness.abs() <= tol.confusion() {
        ogeom_bail!(Construction, "a wall of {thickness} holds nothing");
    }
    let (canonical, mapped, prefix) = canonical_input(model, solid, removed, tol)?;
    if let Some(prefix) = prefix {
        let mut out = make_thick_solid_with(model, &canonical, &mapped, thickness, join, tol)?;
        out.history = prefix.then(&out.history);
        return Ok(out);
    }
    // The sign is the side: positive hollows inward, negative builds the
    // walls outward around the solid, which becomes the cavity itself.
    let outward_walls = thickness < 0.0;
    let reach = thickness.abs();
    let own: Vec<TShapeId> = explore(model, solid, Filter::OfType(ShapeType::Face))?
        .iter()
        .map(Shape::node)
        .collect();
    for face in removed {
        if !own.contains(&face.node()) {
            ogeom_bail!(Construction, "a removed face is not a face of the solid");
        }
    }

    let mut tangent_opening = false;
    for face in removed {
        if has_tangent_neighbour(model, solid, face, tol)? {
            tangent_opening = true;
            break;
        }
    }
    if !tangent_opening {
        let skip: Vec<TShapeId> = removed.iter().map(Shape::node).collect();
        let amount_of = |face: &Shape| {
            if skip.contains(&face.node()) {
                0.0
            } else if outward_walls {
                reach
            } else {
                -reach
            }
        };
        let moved = rebuilt(model, solid, &amount_of, &|_| None, tol)
            .and_then(|moved| right_side_out(model, moved, tol));
        let moved = match moved {
            Err(refused @ ogeom_core::OgeomError::Construction(_)) => {
                // A wall at least as thick as a convex round: the cavity of
                // the solid without it, the walls in common with the solid.
                if !outward_walls
                    && let Ok(Some(built)) =
                        shell_past_rounds(model, solid, removed, reach, join, tol)
                {
                    return Ok(built);
                }
                // A wall or step thinner than the shell: the kept faces'
                // slabs build the walls, solid where the cavity vanishes.
                if join == Join::Intersection
                    && let Ok(Some(built)) =
                        crate::vanishing::thick_by_slabs(model, solid, removed, thickness, tol)
                {
                    return Ok(built);
                }
                // Last, walls fitted on past their old sides, where two
                // nearly tangent walls meet the opening (see
                // [`Pass::Continued`]).
                rebuilt_continued(model, solid, &amount_of, refused, tol)?
            }
            moved => moved?,
        };
        // The arc join rounds the moved copy about every edge between two
        // moved faces that is convex on the growing side: a ball of the
        // wall's thickness touching both moved walls stands on the old edge.
        let moved = if join == Join::Arc {
            let held: Vec<TShapeId> = removed
                .iter()
                .flat_map(|f| {
                    moved
                        .history
                        .modified(f)
                        .iter()
                        .map(Shape::node)
                        .collect::<Vec<_>>()
                })
                .collect();
            let edges = growing_edges(model, &moved.shape, &held, outward_walls, tol)?;
            if edges.is_empty() {
                moved
            } else {
                ogeom_fillet::BlendRequest::new()
                    .round(edges.iter().cloned(), reach)
                    .build(model, &moved.shape, tol)?
            }
        } else {
            moved
        };
        // Inward, the moved copy is the cavity carved from the solid;
        // outward, the solid is the cavity carved from the moved copy. The
        // held-in-place opening faces coincide either way, and the melt is
        // what leaves them open.
        let mut result = if outward_walls {
            ogeom_bool::cut(model, &moved.shape, solid, tol)?
        } else {
            ogeom_bool::cut(model, solid, &moved.shape, tol)?
        };
        for face in removed {
            result.history.delete(face);
        }
        return Ok(result);
    }

    if join == Join::Arc {
        ogeom_bail!(
            Construction,
            "the arc join is built where every opening meets its neighbours \
             across a corner; an opening with a tangent neighbour is not yet"
        );
    }
    // The tangent construction: everything moves together (which is what
    // keeps the tangencies intact), and each opening is drilled back out by
    // extruding its opening image through where the wall now stands.
    let displaced = if outward_walls { reach } else { -reach };
    let moved = rebuilt(model, solid, &|_| displaced, &|_| None, tol)
        .and_then(|moved| right_side_out(model, moved, tol));
    let moved = match moved {
        Err(refused @ ogeom_core::OgeomError::Construction(_)) if !outward_walls => {
            return match shell_past_rounds(model, solid, removed, reach, join, tol) {
                Ok(Some(built)) => Ok(built),
                _ => Err(refused),
            };
        }
        moved => moved?,
    };
    let opening_normal = |model: &Model, face: &Shape| -> OgeomResult<Vector> {
        let Some(NodeData::Face(data)) = model.node(face).map(ogeom_topo::TShape::data) else {
            ogeom_bail!(Construction, "face node holds no face data");
        };
        let Some(SurfaceGeometry::Plane(p)) = model.geometry().surface(data.surface) else {
            ogeom_bail!(
                Construction,
                "a tangent opening must be planar; a curved opening needs \
                 the general rebuild; see docs/CAPABILITIES.md, offset.shell-thicken"
            );
        };
        let mut normal = p.plane().normal().vector();
        if face.orientation() == Orientation::Reversed {
            normal = -normal;
        }
        Ok(normal)
    };
    let mut result = if outward_walls {
        // The solid itself is the cavity; the openings drill outward from
        // its own faces through the new walls.
        let mut tool = solid.clone();
        for face in removed {
            let outward = opening_normal(model, face)?;
            let punch = ogeom_algo::make_prism(model, &face.clone(), outward * (2.0 * reach), tol)?;
            tool = ogeom_bool::fuse(model, &tool, &punch.shape, tol)?.shape;
        }
        ogeom_bool::cut(model, &moved.shape, &tool, tol)?
    } else {
        let mut tool = moved.shape.clone();
        for face in removed {
            let outward = opening_normal(model, face)?;
            let [image] = moved.history.modified(face) else {
                ogeom_bail!(Construction, "a removed face has no single cavity image");
            };
            let punch =
                ogeom_algo::make_prism(model, &image.clone(), outward * (2.0 * reach), tol)?;
            tool = ogeom_bool::fuse(model, &tool, &punch.shape, tol)?.shape;
        }
        ogeom_bool::cut(model, solid, &tool, tol)?
    };
    for face in removed {
        result.history.delete(face);
    }
    Ok(result)
}

/// Hollow a solid as [`make_thick_solid_with`] does, the walls of some
/// faces of their own thickness.
///
/// Every kept face's wall is `thickness` thick except each face named in
/// `overrides`, whose wall is the thickness given with it. `thickness`
/// sets the side as in [`make_thick_solid`]: positive hollows inward,
/// negative walls the solid round its outside. An override is a positive
/// thickness standing on that same side. The cavity, inward, is the solid
/// with each kept face moved in by its own wall's thickness, the faces
/// around it re-derived where the moved faces now meet; outward, the solid
/// is the cavity of its faces each moved out so. A corner where walls of
/// different thickness meet is where their moved faces meet.
///
/// An override equal to `thickness` (within the confusion distance) is no
/// override: where every override is, this is [`make_thick_solid_with`],
/// history included.
///
/// Where walls differ, the cavity is one rebuild of the solid with the
/// topology kept one for one, so none of the plain shell's fallbacks
/// apply: no tangent opening, no arc join, no wall or step thinner than
/// its wall left solid, no round dropped from the cavity. Each of these is
/// refused rather than built another way. So is a rebuild where a moved
/// face runs past a neighbour: an edge the rebuild collapses, a straight
/// edge that would turn end for end, faces that would run through each
/// other, or a result that is not one sound solid. A curved edge is held
/// only by the last two checks.
///
/// History: where walls differ, each kept face is modified into its two
/// walls (the face itself and its moved face behind or ahead of it), each
/// kept edge likewise as the cut keeps it, and each removed face is
/// deleted, as [`make_thick_solid_sided`] records them. This is not the
/// plain shell's history: a face of the plain shell maps only to the faces
/// its own construction leaves.
///
/// # Errors
///
/// As [`make_thick_solid_with`], and
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if an
/// override is not a positive length, names a face that is not a face of
/// `solid` or is removed, or names one face twice. Where walls differ,
/// also if a removed face is not a face of `solid`, the join is
/// [`Join::Arc`], an opening has a tangent neighbour, two faces meeting
/// tangentially have different walls, or the walls leave the cavity no
/// room as above, each with the reason the rebuild or check gives.
pub fn make_thick_solid_varying(
    model: &mut Model,
    solid: &Shape,
    removed: &[Shape],
    thickness: f64,
    overrides: &[(Shape, f64)],
    join: Join,
    tol: Tolerances,
) -> OgeomResult<Built> {
    if !thickness.is_finite() || thickness.abs() <= tol.confusion() {
        ogeom_bail!(Construction, "a wall of {thickness} holds nothing");
    }
    for (_, wall) in overrides {
        if !wall.is_finite() || *wall <= tol.confusion() {
            ogeom_bail!(
                Construction,
                "a face's wall of {wall} is not a thickness; an override is \
                 a positive length, on the side the default thickness sets"
            );
        }
    }
    let own: Vec<TShapeId> = explore(model, solid, Filter::OfType(ShapeType::Face))?
        .iter()
        .map(Shape::node)
        .collect();
    for (k, (face, _)) in overrides.iter().enumerate() {
        if !own.contains(&face.node()) {
            ogeom_bail!(
                Construction,
                "a face given its own wall is not a face of the solid"
            );
        }
        if removed.iter().any(|r| r.node() == face.node()) {
            ogeom_bail!(
                Construction,
                "a face given its own wall is removed; an opening has no wall"
            );
        }
        if overrides[..k].iter().any(|(f, _)| f.node() == face.node()) {
            ogeom_bail!(Construction, "a face is given its own wall twice");
        }
    }
    let reach = thickness.abs();
    let differing: Vec<(Shape, f64)> = overrides
        .iter()
        .filter(|(_, wall)| (wall - reach).abs() > tol.confusion())
        .cloned()
        .collect();
    if differing.is_empty() {
        return make_thick_solid_with(model, solid, removed, thickness, join, tol);
    }
    for face in removed {
        if !own.contains(&face.node()) {
            ogeom_bail!(Construction, "a removed face is not a face of the solid");
        }
    }

    let handles: Vec<Shape> = removed
        .iter()
        .chain(differing.iter().map(|(f, _)| f))
        .cloned()
        .collect();
    let (canonical, mapped, prefix) = canonical_input(model, solid, &handles, tol)?;
    if let Some(prefix) = prefix {
        let (removed, faces) = mapped.split_at(removed.len());
        let overrides: Vec<(Shape, f64)> = faces
            .iter()
            .cloned()
            .zip(differing.iter().map(|(_, wall)| *wall))
            .collect();
        let mut out =
            make_thick_solid_varying(model, &canonical, removed, thickness, &overrides, join, tol)?;
        out.history = prefix.then(&out.history);
        return Ok(out);
    }
    let skip: Vec<TShapeId> = removed.iter().map(Shape::node).collect();
    let wall_of = |node: TShapeId| {
        differing
            .iter()
            .find(|(f, _)| f.node() == node)
            .map_or(reach, |(_, wall)| *wall)
    };
    if join == Join::Arc {
        ogeom_bail!(
            Construction,
            "walls of different thickness are built with the intersection \
             join; the arc join is not yet"
        );
    }
    for face in removed {
        if has_tangent_neighbour(model, solid, face, tol)? {
            ogeom_bail!(
                Construction,
                "walls of different thickness are built where every opening \
                 meets its neighbours across a corner; an opening with a \
                 tangent neighbour is not yet"
            );
        }
    }
    // Two kept faces meeting tangentially (a round on a wall) stay tangent
    // only when their walls agree: walls of different thickness there
    // would step across the smooth edge.
    for face in explore_unique(model, solid, ShapeType::Face)? {
        if skip.contains(&face.node()) {
            continue;
        }
        for other in tangent_neighbours(model, solid, &face, tol)? {
            if !skip.contains(&other)
                && (wall_of(face.node()) - wall_of(other)).abs() > tol.confusion()
            {
                ogeom_bail!(
                    Construction,
                    "two faces meeting tangentially are given walls of \
                     different thickness; their walls would step across the \
                     smooth edge, which a varying shell does not build"
                );
            }
        }
    }

    let outward_walls = thickness < 0.0;
    let amount_of = |face: &Shape| {
        if skip.contains(&face.node()) {
            return 0.0;
        }
        let wall = wall_of(face.node());
        if outward_walls { wall } else { -wall }
    };
    let moved = rebuilt(model, solid, &amount_of, &|_| None, tol)?;
    let moved = right_side_out(model, moved, tol)?;
    kept_one_for_one(model, solid, &moved, tol)?;
    if !ogeom_algo::check_self_intersection(model, &moved.shape, tol)?.is_empty() {
        ogeom_bail!(
            Construction,
            "the walls of different thickness run into each other; the cavity \
             would cross itself"
        );
    }
    let cut = if outward_walls {
        ogeom_bool::cut(model, &moved.shape, solid, tol)?
    } else {
        ogeom_bool::cut(model, solid, &moved.shape, tol)?
    };
    // Each kept face becomes its two walls: the solid's own face where the
    // cut keeps it, and its moved copy where the cut keeps that.
    let mut originals: ogeom_core::FastSet<TShapeId> = ogeom_core::FastSet::default();
    for kind in [ShapeType::Face, ShapeType::Edge, ShapeType::Vertex] {
        for s in explore(model, solid, Filter::OfType(kind))? {
            originals.insert(s.node());
        }
    }
    let ours = |s: &Shape| originals.contains(&s.node());
    let behind = moved.history.then(&cut.history).only_for(ours);
    let mut history = cut
        .history
        .only_for(ours)
        .joined(behind)
        .without_repeated_images();
    for face in removed {
        history.delete(face);
    }
    let solids = explore(model, &cut.shape, Filter::OfType(ShapeType::Solid))?;
    if solids.len() != 1 {
        ogeom_bail!(
            Construction,
            "the walls of different thickness came out as {} solids, not one",
            solids.len()
        );
    }
    if !ogeom_algo::check(model, &cut.shape, tol)?.is_valid() {
        ogeom_bail!(
            Construction,
            "the walls of different thickness do not close into a sound solid"
        );
    }
    Ok(Built::new(cut.shape, history))
}

/// Refuse a rebuild that changed the solid's topology in all but name: a
/// straight edge whose two vertices' images meet (a face vanishing) or
/// trade places along it (two faces crossed over where it stood).
fn kept_one_for_one(
    model: &Model,
    solid: &Shape,
    moved: &Built,
    tol: Tolerances,
) -> OgeomResult<()> {
    let point = |v: &Shape| -> OgeomResult<Option<Point>> {
        let Some(data) = model.node(v).and_then(|n| n.data().as_vertex()) else {
            return Ok(None);
        };
        Ok(Some(v.transform(model.datums())?.apply(data.point)))
    };
    // The rebuild keeps no vertex history: a vertex's image is the one
    // vertex the images of all its edges share.
    let edges = explore_unique(model, solid, ShapeType::Edge)?;
    let mut ends: FastMap<TShapeId, Vec<Vec<Shape>>> = FastMap::default();
    for edge in &edges {
        let [image] = moved.history.modified(edge) else {
            continue;
        };
        let image_ends = explore_unique(model, image, ShapeType::Vertex)?;
        for v in explore_unique(model, edge, ShapeType::Vertex)? {
            ends.entry(v.node()).or_default().push(image_ends.clone());
        }
    }
    let image = |v: &Shape| -> OgeomResult<Option<Point>> {
        let Some(lists) = ends.get(&v.node()) else {
            return Ok(None);
        };
        if lists.len() < 2 {
            return Ok(None);
        }
        let shared: Vec<&Shape> = lists[0]
            .iter()
            .filter(|c| {
                lists[1..]
                    .iter()
                    .all(|l| l.iter().any(|o| o.node() == c.node()))
            })
            .collect();
        match shared.as_slice() {
            [one] => point(one),
            _ => Ok(None),
        }
    };
    for edge in edges {
        let Some((curve, _)) = ogeom_algo::placed_edge_curve(model, &edge, tol)? else {
            continue;
        };
        let straight = match &curve {
            ogeom_geom::Curve::Line(_) => true,
            ogeom_geom::Curve::Trimmed(t) => matches!(t.basis(), ogeom_geom::Curve::Line(_)),
            _ => false,
        };
        let vertices = explore_unique(model, &edge, ShapeType::Vertex)?;
        let [a, b] = vertices.as_slice() else {
            continue;
        };
        if !straight {
            continue;
        }
        let (Some(a0), Some(b0), Some(a1), Some(b1)) = (point(a)?, point(b)?, image(a)?, image(b)?)
        else {
            continue;
        };
        if (b1 - a1).dot(b0 - a0) < 0.0 {
            ogeom_bail!(
                Construction,
                "a wall of its own thickness turns an edge of the solid end for \
                 end; its faces would cross over, which a varying shell does \
                 not build"
            );
        }
    }
    Ok(())
}

/// How far a wall stands to each side of the faces it thickens.
///
/// `ahead` is along each face's outward normal as the face is oriented
/// (out of a solid's material, to a sheet's front), `behind` against it
/// (into the material, to the sheet's back). The wall is every point within
/// those distances of the faces on their own side, so a split wall is the
/// two one-sided walls laid against each other with the faces themselves as
/// their common boundary. Each side takes zero or more; zero builds no wall
/// on that side.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Walls {
    /// The wall's depth against the faces' outward normals.
    pub behind: f64,
    /// The wall's depth along the faces' outward normals.
    pub ahead: f64,
}

impl Walls {
    /// A wall of `thickness` behind the faces only: a solid hollowed
    /// inward, a sheet thickened to its back.
    #[must_use]
    pub const fn behind(thickness: f64) -> Self {
        Self {
            behind: thickness,
            ahead: 0.0,
        }
    }

    /// A wall of `thickness` ahead of the faces only: a solid walled round
    /// its outside, a sheet thickened to its front.
    #[must_use]
    pub const fn ahead(thickness: f64) -> Self {
        Self {
            behind: 0.0,
            ahead: thickness,
        }
    }

    /// A wall of `thickness` centred on the faces: half of it to each side.
    #[must_use]
    pub const fn both(thickness: f64) -> Self {
        Self {
            behind: thickness / 2.0,
            ahead: thickness / 2.0,
        }
    }

    /// A wall `behind` the faces on one side and `ahead` of them on the
    /// other.
    #[must_use]
    pub const fn split(behind: f64, ahead: f64) -> Self {
        Self { behind, ahead }
    }

    /// The two depths, each a length of zero or more (a depth within the
    /// confusion distance read as none), and not both none.
    pub(crate) fn depths(self, tol: Tolerances) -> OgeomResult<(f64, f64)> {
        for (side, depth) in [("behind", self.behind), ("ahead of", self.ahead)] {
            if !depth.is_finite() || depth < -tol.confusion() {
                ogeom_bail!(
                    Construction,
                    "a wall of {depth} {side} the faces is not a depth; each \
                     side takes zero or more"
                );
            }
        }
        let read = |depth: f64| if depth <= tol.confusion() { 0.0 } else { depth };
        let (behind, ahead) = (read(self.behind), read(self.ahead));
        if behind == 0.0 && ahead == 0.0 {
            ogeom_bail!(
                Construction,
                "walls of {} behind and {} ahead of the faces hold nothing",
                self.behind,
                self.ahead
            );
        }
        Ok((behind, ahead))
    }
}

/// Hollow a solid into a wall standing to either side of its faces, or
/// both: [`make_thick_solid_with`] with the wall's depth given per side.
///
/// With a wall on one side only this is [`make_thick_solid_with`]. With
/// both, the wall is what lies between the solid's faces moved
/// `walls.ahead` outward and the same faces moved `walls.behind` inward,
/// built as one boolean between the two moved copies; [`Walls::both`] is
/// the wall centred on the faces (the mid-plane wall).
///
/// The openings follow the one-sided rule on both sides: each `removed`
/// face stays exactly where it is in both moved copies, so the walls run up
/// to its surface and stop there, and the rim it leaves is one face on that
/// surface, from the outer wall to the inner, never split along the old
/// face's edges. A solid with nothing removed becomes a closed wall round a
/// sealed cavity, one solid with two shells.
///
/// `join` applies on each side as [`make_thick_solid_with`] reads it:
/// [`Join::Arc`] rounds each moved copy about its edges that are convex on
/// the side that copy grows toward, at that side's depth, so on a convex
/// solid the outer wall's corners round and the inner wall's stay sharp.
///
/// History: each kept face of the solid is modified into its two walls
/// (the one ahead of it and the one behind it); its edges and vertices map
/// the same way; each removed face is deleted, as in
/// [`make_thick_solid_with`].
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if a
/// depth is negative or not finite, or both are none; as
/// [`make_thick_solid_with`] for a one-sided wall; and, with walls on both
/// sides, if a removed face is not a face of `solid`, a removed face meets
/// a neighbour tangentially (the rim of a both-sided wall has no single
/// surface to stop on there), a side's moved copy runs its faces through
/// each other (that side's depth is more than the solid has room for), the
/// rounding fails, or the walls do not come out one sound solid.
pub fn make_thick_solid_sided(
    model: &mut Model,
    solid: &Shape,
    removed: &[Shape],
    walls: Walls,
    join: Join,
    tol: Tolerances,
) -> OgeomResult<Built> {
    let (behind, ahead) = walls.depths(tol)?;
    if ahead == 0.0 {
        return make_thick_solid_with(model, solid, removed, behind, join, tol);
    }
    if behind == 0.0 {
        return make_thick_solid_with(model, solid, removed, -ahead, join, tol);
    }
    let (canonical, mapped, prefix) = canonical_input(model, solid, removed, tol)?;
    if let Some(prefix) = prefix {
        let mut out = make_thick_solid_sided(model, &canonical, &mapped, walls, join, tol)?;
        out.history = prefix.then(&out.history);
        return Ok(out);
    }
    let own: ogeom_core::FastSet<TShapeId> =
        explore(model, solid, Filter::OfType(ShapeType::Face))?
            .iter()
            .map(Shape::node)
            .collect();
    for face in removed {
        if !own.contains(&face.node()) {
            ogeom_bail!(Construction, "a removed face is not a face of the solid");
        }
        if has_tangent_neighbour(model, solid, face, tol)? {
            ogeom_bail!(
                Construction,
                "a removed face meets a neighbour tangentially; a wall on \
                 both sides of the faces is built where every opening meets \
                 its neighbours across a corner, and a tangent opening is \
                 hollowed to one side only"
            );
        }
    }
    let skip: Vec<TShapeId> = removed.iter().map(Shape::node).collect();
    let side = |model: &mut Model, depth: f64, outward: bool| -> OgeomResult<Built> {
        let amount = if outward { depth } else { -depth };
        let moved = rebuilt(
            model,
            solid,
            &|face| {
                if skip.contains(&face.node()) {
                    0.0
                } else {
                    amount
                }
            },
            &|_| None,
            tol,
        )?;
        if !ogeom_algo::inside_out_faces(model, &moved.shape, tol)?.is_empty() {
            ogeom_bail!(
                Construction,
                "the wall {} the faces runs the solid's faces through each \
                 other: {depth} is more than the solid has room for on that side",
                if outward { "ahead of" } else { "behind" }
            );
        }
        if join != Join::Arc {
            return Ok(moved);
        }
        let held: Vec<TShapeId> = removed
            .iter()
            .flat_map(|f| {
                moved
                    .history
                    .modified(f)
                    .iter()
                    .map(Shape::node)
                    .collect::<Vec<_>>()
            })
            .collect();
        let edges = growing_edges(model, &moved.shape, &held, outward, tol)?;
        if edges.is_empty() {
            return Ok(moved);
        }
        let rounded = ogeom_fillet::BlendRequest::new()
            .round(edges.iter().cloned(), depth)
            .build(model, &moved.shape, tol)?;
        Ok(Built::new(
            rounded.shape,
            moved.history.then(&rounded.history),
        ))
    };
    let outer = side(model, ahead, true)?;
    let inner = side(model, behind, false)?;
    // The held opening faces coincide in both copies, and the cut's melt of
    // the flush faces is what leaves each opening one rim face.
    let cut = ogeom_bool::cut(model, &outer.shape, &inner.shape, tol)?;
    let solids = explore(model, &cut.shape, Filter::OfType(ShapeType::Solid))?;
    if solids.len() != 1 {
        ogeom_bail!(
            Construction,
            "the walls on both sides of the faces came out as {} solids, \
             not one",
            solids.len()
        );
    }
    if !ogeom_algo::check(model, &cut.shape, tol)?.is_valid() {
        ogeom_bail!(
            Construction,
            "the walls on both sides of the faces do not close into a sound \
             solid"
        );
    }
    let mut originals: ogeom_core::FastSet<TShapeId> = ogeom_core::FastSet::default();
    for kind in [ShapeType::Face, ShapeType::Edge, ShapeType::Vertex] {
        for s in explore(model, solid, Filter::OfType(kind))? {
            originals.insert(s.node());
        }
    }
    let ours = |s: &Shape| originals.contains(&s.node());
    let mut history = outer
        .history
        .then(&cut.history)
        .only_for(ours)
        .joined(inner.history.then(&cut.history).only_for(ours))
        .without_repeated_images();
    for face in removed {
        history.delete(face);
    }
    Ok(Built::new(cut.shape, history))
}

/// Whether any neighbour meets `face` tangentially along a shared edge.
fn has_tangent_neighbour(
    model: &Model,
    solid: &Shape,
    face: &Shape,
    tol: Tolerances,
) -> OgeomResult<bool> {
    Ok(!tangent_neighbours(model, solid, face, tol)?.is_empty())
}

/// The neighbours of `face` in `solid` that meet it tangentially along a
/// shared edge.
fn tangent_neighbours(
    model: &Model,
    solid: &Shape,
    face: &Shape,
    tol: Tolerances,
) -> OgeomResult<Vec<TShapeId>> {
    use ogeom_geom::Surface as _;

    let mut found: Vec<TShapeId> = Vec::new();
    let own_edges: Vec<TShapeId> = explore(model, face, Filter::OfType(ShapeType::Edge))?
        .iter()
        .map(Shape::node)
        .collect();
    let normal_at = |model: &Model, face: &Shape, at: Point| -> OgeomResult<Option<Vector>> {
        let Some(NodeData::Face(data)) = model.node(face).map(ogeom_topo::TShape::data) else {
            ogeom_bail!(Construction, "face node holds no face data");
        };
        let Some(surface) = model.geometry().surface(data.surface) else {
            ogeom_bail!(Dangling, "face refers to a surface not in this model");
        };
        let projection = ogeom_algo::project_on_surface(surface, at, 32, tol)?;
        if projection.distance > tol.confusion() * 100.0 {
            return Ok(None);
        }
        let (u, v) = projection.parameters;
        let (du, dv) = surface.d1_at(u, v, tol)?;
        let n = du.cross(dv);
        let m = n.magnitude();
        if m <= tol.confusion() {
            return Ok(None);
        }
        Ok(Some(n / m))
    };
    for other in explore(model, solid, Filter::OfType(ShapeType::Face))? {
        if other.node() == face.node() {
            continue;
        }
        for edge in explore(model, &other, Filter::OfType(ShapeType::Edge))? {
            if !own_edges.contains(&edge.node()) {
                continue;
            }
            let Some(data) = model.node(&edge).and_then(|n| n.data().as_edge()) else {
                continue;
            };
            let Some(EdgeRepr::Curve3d { curve, range, .. }) = data.curve3d() else {
                continue;
            };
            let Some(geometry) = model.geometry().curve(*curve) else {
                continue;
            };
            let mid = geometry.point_at(f64::midpoint(range.0, range.1), tol)?;
            let (Some(a), Some(b)) = (normal_at(model, face, mid)?, normal_at(model, &other, mid)?)
            else {
                continue;
            };
            if a.cross(b).magnitude() <= 1e-6 {
                if !found.contains(&other.node()) {
                    found.push(other.node());
                }
                break;
            }
        }
    }
    Ok(found)
}

/// A face prepared for the rebuild.
struct Prepared {
    shape: Shape,
    /// The moved surface.
    surface: SurfaceGeometry,
    /// The outward normal amount this face moved.
    amount: f64,
    /// The sign relating the face's outward side to the surface's own
    /// normal: `+1` for a Forward face.
    sign: f64,
    /// For a full revolution band (seam and two closed rings), the rings.
    rings: Option<[Shape; 2]>,
    /// Whether the face is a whole torus, bounded by its seams alone.
    whole_torus: bool,
    /// How far a fitted parallel of a free-form face stands, at most, off
    /// the exact one; zero for every other face.
    fit_deviation: f64,
}

/// Rebuild a solid's topology on moved supports: the rebuild under both
/// entry points, every face offset by its own amount and the topology
/// re-derived on the moved surfaces.
///
/// One rule serves every element. A surface moves along its own normal (a
/// plane translates, a revolution surface's radius grows), which makes the
/// *displacement* constraint at any point of it exactly planar: normal
/// there, offset amount along it. Vertices solve those constraints in the
/// least-squares sense and then Newton-polish onto the moved surfaces
/// themselves, edges re-derive from the moved pair (a line from its planes'
/// constraints, a circle from the pair's analytic intersection re-framed on
/// its old axes so parameters and orientations carry), and faces rebuild
/// wire by wire with exact pcurves, or wholesale through
/// [`make_revolution_band`] where a seam says the face wraps.
///
/// `amount_of` says how far each face travels along its own outward normal;
/// `instead_of` may hand back a surface to use *in place* of that move,
/// which is how an operation that turns a face rather than translating it
/// (a draft) rides the same rebuild. The two are exclusive per face: a
/// surface supplied by `instead_of` is taken as it stands.
pub(crate) fn rebuilt(
    model: &mut Model,
    solid: &Shape,
    amount_of: &dyn Fn(&Shape) -> f64,
    instead_of: &dyn Fn(&Shape) -> Option<SurfaceGeometry>,
    tol: Tolerances,
) -> OgeomResult<Built> {
    match rebuilt_in(model, solid, amount_of, instead_of, Pass::Exact, tol) {
        // A refusal is asked again reading nearly tangent meetings as a
        // fit leaves them; an answer the exact rebuild gives is its own.
        Err(refused @ ogeom_core::OgeomError::Construction(_)) => {
            match rebuilt_in(model, solid, amount_of, instead_of, Pass::NearTangent, tol) {
                Err(ogeom_core::OgeomError::Construction(_)) => Err(refused),
                other => other,
            }
        }
        other => other,
    }
}

/// [`rebuilt`] with fitted walls run on past their old sides
/// ([`Pass::Continued`]), for a shell whose rebuild and every other way to
/// build it refused with `refused`. Where this fails too, in whatever way,
/// `refused` stands; cancelling is still cancelling.
fn rebuilt_continued(
    model: &mut Model,
    solid: &Shape,
    amount_of: &dyn Fn(&Shape) -> f64,
    refused: ogeom_core::OgeomError,
    tol: Tolerances,
) -> OgeomResult<Built> {
    match rebuilt_in(model, solid, amount_of, &|_| None, Pass::Continued, tol)
        .and_then(|moved| right_side_out(model, moved, tol))
    {
        Err(ogeom_core::OgeomError::Cancelled) => Err(ogeom_core::OgeomError::Cancelled),
        Err(_) => Err(refused),
        built => built,
    }
}

/// How a rebuild reads the moved supports; see [`rebuilt_in`].
#[derive(Clone, Copy, PartialEq, Eq)]
enum Pass {
    /// Every meeting as the supports give it.
    Exact,
    /// Meetings a fit leaves only nearly tangent read as tangent ones.
    NearTangent,
    /// A fitted wall continued past its sides where its fit there fails
    /// (see [`crate::freeform::moved_free_form`]), and an edge the march of
    /// its supports' meeting does not carry between its ends solved point
    /// by point ([`solved_edge`]).
    Continued,
}

/// [`rebuilt`], exactly, continued (see [`Pass::Continued`]), or with
/// [`Pass::NearTangent`] reading the meetings a fit leaves only nearly
/// tangent (a blend on its supports) as tangent ones are read:
///
/// - a vertex's seats are read within its own tolerance where the strict
///   reach finds none;
/// - a corner on two seats whose normals agree within a tangent chain's
///   turn, and whose amounts agree, moves along their mean normal;
/// - an edge between two such faces is its points moved along their mean
///   normal, fitted, and carried onto its corners;
/// - a fitted face's row seam is rebuilt on its iso-v curve, and may end
///   off it by its vertex's tolerance.
///
/// Two nearly tangent supports fix a point only along their normal; read
/// by one rule, the corners and edges between them agree, and each owns
/// how far the moved supports stand off it, refused past a small share of
/// the amount moved.
fn rebuilt_in(
    model: &mut Model,
    solid: &Shape,
    amount_of: &dyn Fn(&Shape) -> f64,
    instead_of: &dyn Fn(&Shape) -> Option<SurfaceGeometry>,
    pass: Pass,
    tol: Tolerances,
) -> OgeomResult<Built> {
    use ogeom_geom::Surface as _;
    let near = pass == Pass::NearTangent;
    let continued = pass == Pass::Continued;
    let faces = explore(model, solid, Filter::OfType(ShapeType::Face))?;

    // Move every surface.
    let span = ogeom_algo::shape_bounds(model, solid, tol)?.diagonal();
    let mut prepared: Vec<Prepared> = Vec::with_capacity(faces.len());
    for face in &faces {
        let amount = amount_of(face);
        let Some(node) = model.node(face) else {
            ogeom_bail!(Dangling, "face is not in this model");
        };
        let NodeData::Face(data) = node.data() else {
            ogeom_bail!(Construction, "face node holds no face data");
        };
        let Some(surface) = model.geometry().surface(data.surface) else {
            ogeom_bail!(Dangling, "face refers to a surface not in this model");
        };
        let sign = if face.orientation() == Orientation::Reversed {
            -1.0
        } else {
            1.0
        };
        let edges = explore(model, face, Filter::OfType(ShapeType::Edge))?;
        let mut counts: FastMap<TShapeId, usize> = FastMap::default();
        for e in &edges {
            *counts.entry(e.node()).or_insert(0) += 1;
        }
        let has_seam = counts.values().any(|c| *c >= 2);
        let closed_rings: Vec<Shape> = edges
            .iter()
            .filter(|e| {
                edge_vertices(model, e)
                    .ok()
                    .flatten()
                    .is_some_and(|(a, b)| a.node() == b.node())
            })
            .cloned()
            .collect();

        // A whole torus: its seams, walked twice each, whole or in pieces,
        // are its only edges.
        let whole_torus = matches!(surface, SurfaceGeometry::Torus(_))
            && !counts.is_empty()
            && counts.values().all(|c| *c == 2);
        let both_poles = closed_rings.len() == 2
            && closed_rings.iter().all(|ring| {
                model
                    .node(ring)
                    .and_then(|n| n.data().as_edge())
                    .is_some_and(|d| d.degenerate)
            });
        let grow = amount.abs() * 4.0 + 1.0;
        let mut fit_deviation = 0.0;
        let replacement = instead_of(face);
        let moved: SurfaceGeometry = if let Some(given) = replacement {
            given
        } else if amount == 0.0 {
            // A face a draft or a partial offset leaves alone stays on its
            // own surface, whatever family that is: moving by nothing is
            // identity, not a construction the family has to support. Its
            // window opens by the solid's own size, so a neighbour moved
            // beyond the face's edge still meets it; the face's trim, not
            // the window, says what is kept.
            match surface {
                SurfaceGeometry::Plane(p) => {
                    let ((u0, u1), (v0, v1)) = surface.domain();
                    PlaneSurface::over(p.plane(), (u0 - span, u1 + span), (v0 - span, v1 + span))?
                        .into()
                }
                SurfaceGeometry::Cylinder(c) => {
                    let (_, (v0, v1)) = surface.domain();
                    CylinderSurface::new(c.cylinder(), (v0 - span, v1 + span))?.into()
                }
                SurfaceGeometry::Cone(co) => {
                    // Up to the apex and no farther: past it is the other
                    // nappe.
                    let (_, (v0, v1)) = surface.domain();
                    let apex = co.apex_height();
                    let (lo, hi) = if apex <= v0 {
                        ((v0 - span).max(apex), v1 + span)
                    } else {
                        (v0 - span, (v1 + span).min(apex))
                    };
                    ogeom_geom::ConeSurface::new(co.cone(), (lo, hi))?.into()
                }
                _ => surface.clone(),
            }
        } else {
            match surface {
                SurfaceGeometry::Plane(p) => {
                    let plane = p.plane();
                    let ((u0, u1), (v0, v1)) = surface.domain();
                    let shifted = Plane::new(Frame::new(
                        plane.origin() + plane.normal().vector() * (sign * amount),
                        plane.normal(),
                        plane.frame().x(),
                        tol,
                    )?);
                    PlaneSurface::over(shifted, (u0 - grow, u1 + grow), (v0 - grow, v1 + grow))?
                        .into()
                }
                SurfaceGeometry::Cylinder(c) => {
                    let cylinder = c.cylinder();
                    let grown = sign.mul_add(amount, cylinder.radius());
                    if grown <= tol.confusion() {
                        ogeom_bail!(Construction, "the offset consumes the cylinder's radius");
                    }
                    let (_, (v0, v1)) = surface.domain();
                    CylinderSurface::new(
                        Cylinder::new(cylinder.frame(), grown, tol)?,
                        (v0 - grow, v1 + grow),
                    )?
                    .into()
                }
                SurfaceGeometry::Sphere(sp) => {
                    let sphere = sp.sphere();
                    let grown = sign.mul_add(amount, sphere.radius());
                    if grown <= tol.confusion() {
                        ogeom_bail!(Construction, "the offset consumes the sphere's radius");
                    }
                    // Concentric in the same frame: the chart carries over,
                    // so the face's seam and poles stay where its trim had
                    // them rather than landing on its boundary.
                    ogeom_geom::SphereSurface::new(ogeom_math::Sphere::new(
                        sphere.frame(),
                        grown,
                        tol,
                    )?)
                    .into()
                }
                SurfaceGeometry::Torus(t) => {
                    let torus = t.torus();
                    let grown = sign.mul_add(amount, torus.minor_radius());
                    if grown <= tol.confusion() {
                        ogeom_bail!(Construction, "the offset consumes the torus's tube");
                    }
                    ogeom_geom::TorusSurface::new(ogeom_math::Torus::new(
                        torus.frame(),
                        torus.major_radius(),
                        grown,
                        tol,
                    )?)
                    .into()
                }
                SurfaceGeometry::Cone(co) => {
                    let cone = co.cone();
                    // The parallel cone: same axis and half-angle, the reference
                    // radius moved by the offset over the slant's cosine.
                    let grown = (sign * amount / cone.half_angle().cos())
                        .mul_add(1.0, cone.reference_radius());
                    if grown <= tol.confusion() {
                        ogeom_bail!(Construction, "the offset consumes the cone's throat");
                    }
                    let (_, (v0, v1)) = surface.domain();
                    ogeom_geom::ConeSurface::new(
                        ogeom_math::Cone::new(cone.frame(), grown, cone.half_angle(), tol)?,
                        (v0 - grow, v1 + grow),
                    )?
                    .into()
                }
                free_form => {
                    let (fitted, deviation) = crate::freeform::moved_free_form(
                        model,
                        face,
                        free_form,
                        (sign, amount),
                        grow,
                        continued,
                        tol,
                    )?;
                    fit_deviation = deviation;
                    fitted
                }
            }
        };
        // A band rebuilds wholesale only on a surface of revolution; a
        // drafted wall on a fitted support is a band the wire path
        // assembles, seam and all.
        let fitted_support = matches!(moved, SurfaceGeometry::BSpline(_));
        prepared.push(Prepared {
            shape: face.clone(),
            surface: moved,
            amount,
            sign,
            whole_torus,
            fit_deviation,
            // A band needs a ring with an angle to anchor its chart; a whole
            // sphere, bounded by its two poles alone, is assembled wire by
            // wire like any other seamed face.
            rings: if has_seam && closed_rings.len() == 2 && !fitted_support && !both_poles {
                Some([closed_rings[0].clone(), closed_rings[1].clone()])
            } else {
                None
            },
        });
    }

    // Which faces meet each edge, seams excluded by their double use.
    let mut edge_faces: FastMap<TShapeId, Vec<usize>> = FastMap::default();
    for (fi, face) in faces.iter().enumerate() {
        for e in explore(model, face, Filter::OfType(ShapeType::Edge))? {
            let entry = edge_faces.entry(e.node()).or_default();
            if !entry.contains(&fi) {
                entry.push(fi);
            }
        }
    }

    // The displacement constraint each face puts on a point of itself: the
    // surface normal there, moved its amount along it. Exact, because a
    // normal offset moves every point of a surface along its own normal.
    let constraint =
        |model: &Model, fi: usize, at: Point, reach: f64| -> OgeomResult<Option<(Vector, f64)>> {
            let face = &faces[fi];
            let Some(node) = model.node(face) else {
                ogeom_bail!(Dangling, "face is not in this model");
            };
            let NodeData::Face(data) = node.data() else {
                ogeom_bail!(Construction, "face node holds no face data");
            };
            let Some(surface) = model.geometry().surface(data.surface) else {
                ogeom_bail!(Dangling, "face refers to a surface not in this model");
            };
            let projection = ogeom_algo::project_on_surface(surface, at, 32, tol)?;
            if projection.distance > reach {
                return Ok(None);
            }
            let (u, v) = projection.parameters;
            let (du, dv) = surface.d1_at(u, v, tol)?;
            let n = du.cross(dv);
            let m = n.magnitude();
            if m <= tol.confusion() {
                // A free-form face's pole moves along the limit of the normals
                // approaching it, as its fitted parallel moved it; an analytic
                // family's apex and pole are answered by the moved surface.
                if prepared[fi].amount == 0.0 || !is_free_form(surface) {
                    return Ok(None);
                }
                let amount = prepared[fi].amount;
                let along = amount * prepared[fi].sign;
                return Ok(crate::freeform::limit_normal(surface, u, v, along, tol)?
                    .map(|n| (n * prepared[fi].sign, amount)));
            }
            let outward = n / m * prepared[fi].sign;
            Ok(Some((outward, prepared[fi].amount)))
        };

    // New vertices: the linear constraint solve seeds a Newton polish onto
    // the moved surfaces themselves; the tangent-plane answer is exact for
    // planes and off by the surfaces' own curvature otherwise.
    let mut new_vertices: FastMap<TShapeId, (Shape, Point)> = FastMap::default();
    // The breadth each nearly tangent corner was given when it was moved,
    // by the new vertex's node: how far a seam it ends may stand off it.
    let mut breadths: FastMap<TShapeId, f64> = FastMap::default();
    for vertex in explore_unique(model, solid, ShapeType::Vertex)? {
        let Some(data) = model.node(&vertex).and_then(|n| n.data().as_vertex()) else {
            continue;
        };
        let at = vertex.transform(model.datums())?.apply(data.point);
        let mut seats: Vec<usize> = Vec::new();
        for (fi, face) in faces.iter().enumerate() {
            for v in explore(model, face, Filter::OfType(ShapeType::Vertex))? {
                if v.node() == vertex.node() && !seats.contains(&fi) {
                    seats.push(fi);
                }
            }
        }
        if seats.is_empty() {
            continue;
        }
        let vertex_tolerance = data.tolerance.get();
        // Independent constraints only: tangent faces share their normal and
        // must agree on the displacement, or the vertex tears.
        let read_seats = |model: &Model, reach: f64| -> OgeomResult<Seats> {
            let mut normals: Vec<Vector> = Vec::new();
            let mut amounts: Vec<f64> = Vec::new();
            let mut kept: Vec<usize> = Vec::new();
            for fi in &seats {
                let Some((n, w)) = constraint(model, *fi, at, reach)? else {
                    continue;
                };
                if let Some(k) = normals
                    .iter()
                    .position(|m| m.cross(n).magnitude() <= tol.angular().max(1e-6))
                {
                    if (amounts[k] - w).abs() > tol.confusion() {
                        ogeom_bail!(
                            Construction,
                            "two tangent faces move a shared vertex by different \
                         amounts; the offset tears it"
                        );
                    }
                    continue;
                }
                normals.push(n);
                amounts.push(w);
                kept.push(*fi);
            }
            Ok((normals, amounts, kept))
        };
        let (mut normals, mut amounts, mut kept) = read_seats(model, tol.confusion() * 100.0)?;
        if normals.is_empty() {
            // A cone's apex has no normal to offer (the projection there is
            // degenerate), but the parallel cone knows exactly where its own
            // apex went.
            let mut apex: Option<Point> = None;
            for fi in &seats {
                let Some(node) = model.node(&faces[*fi]) else {
                    continue;
                };
                let NodeData::Face(data) = node.data() else {
                    continue;
                };
                let Some(SurfaceGeometry::Cone(old)) = model.geometry().surface(data.surface)
                else {
                    continue;
                };
                if old.cone().apex().distance(at) > tol.confusion() * 100.0 {
                    continue;
                }
                if let SurfaceGeometry::Cone(moved_cone) = &prepared[*fi].surface {
                    apex = Some(moved_cone.cone().apex());
                    break;
                }
            }
            // A sphere's pole has no normal to offer either, and a moved
            // sphere keeps its chart (concentric under an offset, carried
            // along under a rigid move): the pole is where the moved surface
            // stands at the old one's parameters there.
            if apex.is_none() {
                for fi in &seats {
                    let Some(NodeData::Face(data)) = model.node(&faces[*fi]).map(|n| n.data())
                    else {
                        continue;
                    };
                    let Some(old @ SurfaceGeometry::Sphere(_)) =
                        model.geometry().surface(data.surface)
                    else {
                        continue;
                    };
                    if !matches!(prepared[*fi].surface, SurfaceGeometry::Sphere(_)) {
                        continue;
                    }
                    let local = faces[*fi].transform(model.datums())?;
                    let found =
                        ogeom_algo::project_on_surface(old, local.inverse()?.apply(at), 32, tol)?;
                    if found.distance > tol.confusion() * 100.0 {
                        continue;
                    }
                    let (u, v) = found.parameters;
                    apex = Some(local.apply(prepared[*fi].surface.point_at(u, v, tol)?));
                    break;
                }
            }
            if let Some(moved) = apex {
                new_vertices.insert(vertex.node(), (make_vertex(model, moved).shape, moved));
                continue;
            }
            // A vertex stands on each seat within its own tolerance, which a
            // fitted meeting (a blend's end on its support) can leave wider
            // than the least distance a seat is read at.
            if near && vertex_tolerance > tol.confusion() * 100.0 {
                (normals, amounts, kept) = read_seats(model, vertex_tolerance)?;
            }
            if normals.is_empty() {
                ogeom_bail!(
                    Construction,
                    "a vertex with no seat the rebuild can read cannot be \
                     re-solved"
                );
            }
        }
        if normals.len() == 1 {
            // Every seat is tangent to the rest, and the dedup above made
            // them agree on the amount. A normal offset moves each point of a
            // surface along its own normal, so the shared normal is the exact
            // answer: no corner to solve, nothing to polish.
            let moved = at + normals[0] * amounts[0];
            corner_met(&prepared, &kept, moved, tol)?;
            new_vertices.insert(vertex.node(), (make_vertex(model, moved).shape, moved));
            continue;
        }
        // Two nearly tangent seats fix the corner only along their normal,
        // and a seam column crossing the other seat there crosses it at a
        // hair's angle, where a fit's least deviation slides the crossing
        // far along the edge. Where both seats move the corner along their
        // mean normal within the share, that move is taken, the seam's
        // crossing only where they do not.
        if near
            && let Some((moved, slack)) =
                near_tangent_corner(&prepared, &kept, &normals, &amounts, at, tol)?
        {
            // The vertex owns how far the moved seats stand off it, and the
            // breadth the old one had. A seam it ends may stand off it by
            // that breadth, but never past the share of the move a nearly
            // tangent rebuild is held to.
            let share = amounts[0].abs() * NEAR_TANGENT_SHARE;
            let breadth = (slack * 2.0).max(vertex_tolerance).min(share * 2.0);
            let built = make_vertex(model, moved).shape;
            if breadth > tol.confusion() {
                model.widen(&built, ogeom_core::Tolerance::new_in(breadth, tol)?)?;
            }
            breadths.insert(built.node(), breadth.min(share));
            new_vertices.insert(vertex.node(), (built, moved));
            #[cfg(feature = "test-hooks")]
            NEAR_TANGENT_CORNERS.with(|count| count.set(count.get() + 1));
            continue;
        }
        // A vertex where a seam ends has two seats, not three, and the
        // third constraint is the seam itself: the vertex is where the moved
        // support's seam column meets the other seat. Solved as that
        // crossing where the seam has an iso-curve to offer; the nearest
        // point two seats agree on is somewhere along their whole edge.
        if kept.len() == 2
            && let Some(moved) = seam_end(model, &faces, &prepared, &vertex, &kept, at, tol)?
        {
            new_vertices.insert(vertex.node(), (make_vertex(model, moved).shape, moved));
            continue;
        }
        let mut moved = at + solve_corner(&normals, &amounts, tol)?;
        // Newton onto the moved surfaces: residuals are the signed
        // distances, gradients the normals, and the same least-squares
        // machinery takes the step.
        for _ in 0..8 {
            let mut ns: Vec<Vector> = Vec::new();
            let mut rs: Vec<f64> = Vec::new();
            for fi in &kept {
                let projection =
                    ogeom_algo::project_on_surface(&prepared[*fi].surface, moved, 32, tol)?;
                let (u, v) = projection.parameters;
                let (du, dv) = prepared[*fi].surface.d1_at(u, v, tol)?;
                let n = du.cross(dv);
                let m = n.magnitude();
                if m <= tol.confusion() {
                    continue;
                }
                let n = n / m;
                let foot = prepared[*fi].surface.point_at(u, v, tol)?;
                ns.push(n);
                rs.push((moved - foot).dot(n));
            }
            if ns.len() < 2 {
                break;
            }
            let worst = rs.iter().fold(0.0_f64, |a, r| a.max(r.abs()));
            if worst <= tol.confusion() * 0.1 {
                break;
            }
            let step: Vec<f64> = rs.iter().map(|r| -r).collect();
            moved += solve_corner(&ns, &step, tol)?;
        }
        corner_met(&prepared, &kept, moved, tol)?;
        new_vertices.insert(vertex.node(), (make_vertex(model, moved).shape, moved));
    }

    // How many times each edge occurs across all faces; a seam is one face
    // using an edge twice, which face-deduplicated sides cannot see.
    let mut edge_uses: FastMap<TShapeId, usize> = FastMap::default();
    for face in &faces {
        for e in explore(model, face, Filter::OfType(ShapeType::Edge))? {
            *edge_uses.entry(e.node()).or_insert(0) += 1;
        }
    }

    // New edges on the moved supports.
    let mut new_edges: FastMap<TShapeId, Shape> = FastMap::default();
    let mut history = History::new();
    for edge in explore_unique(model, solid, ShapeType::Edge)? {
        let sides = edge_faces.get(&edge.node()).cloned().unwrap_or_default();
        if sides.len() != 2 {
            if edge_uses.get(&edge.node()).copied().unwrap_or(0) >= 2 {
                // A seam. A band face rebuilds its own; a face assembled wire
                // by wire (a band a boolean split into arc rings) needs the
                // moved seam here: the same iso-column on the moved surface,
                // which chart preservation makes exact.
                if let [fi] = sides.as_slice()
                    && let Some(built) = rebuilt_seam_edge(
                        model,
                        &edge,
                        &prepared[*fi],
                        &new_vertices,
                        &breadths,
                        near,
                        tol,
                    )?
                {
                    history.modify(&edge, built.clone());
                    new_edges.insert(edge.node(), built);
                }
                continue;
            }
            // A genuinely single-sided edge: the ring a boolean left
            // coincident with a neighbour's twin, or a cone's apex.
            let Some(built) =
                rebuilt_lone_edge(model, &edge, &sides, &constraint, &new_vertices, tol)?
            else {
                ogeom_bail!(
                    Construction,
                    "an edge with one face is neither a ring nor an apex; \
                     the offset cannot re-derive it"
                );
            };
            history.modify(&edge, built.clone());
            new_edges.insert(edge.node(), built);
            continue;
        }
        let (curve, range) = {
            let Some(data) = model.node(&edge).and_then(|n| n.data().as_edge()) else {
                ogeom_bail!(Construction, "edge node holds no edge data");
            };
            let Some(EdgeRepr::Curve3d { curve, range, .. }) = data.curve3d() else {
                ogeom_bail!(Construction, "an edge has no curve to offset");
            };
            let Some(geometry) = model.geometry().curve(*curve) else {
                ogeom_bail!(Dangling, "curve is not in this model");
            };
            (geometry.clone(), *range)
        };
        let forward = if edge.orientation() == Orientation::Reversed {
            edge.reversed()
        } else {
            edge.clone()
        };
        // The circle the moved pair meets along where the edge was a circle
        // between analytic supports. A pair that meets along something else
        // there (a plane through a torus's axis, moved off it, cuts the
        // moved torus in a quartic) rebuilds as the general edge below.
        let circular = match &curve {
            Curve::Circle(c)
                if !matches!(prepared[sides[0]].surface, SurfaceGeometry::BSpline(_))
                    && !matches!(prepared[sides[1]].surface, SurfaceGeometry::BSpline(_)) =>
            {
                moved_circle(
                    &c.circle(),
                    range,
                    &prepared[sides[0]].surface,
                    &prepared[sides[1]].surface,
                    tol,
                )?
            }
            _ => None,
        };
        // In the continued pass a straight edge against a fitted support
        // stays straight only where the line through its re-solved ends
        // lies on both moved supports: a free-form wall moved off a plane
        // meets the moved plane along a curve where the wall's normal turns
        // along the old edge.
        let bowed = continued
            && matches!(curve, Curve::Line(_))
            && sides
                .iter()
                .any(|&fi| matches!(prepared[fi].surface, SurfaceGeometry::BSpline(_)))
            && {
                let ends = edge_vertices(model, &forward)?.and_then(|(sv, ev)| {
                    Some((
                        new_vertices.get(&sv.node())?.1,
                        new_vertices.get(&ev.node())?.1,
                    ))
                });
                match ends {
                    Some((a, b)) => {
                        let mut worst = 0.0_f64;
                        for i in 1..8 {
                            let p = a + (b - a) * (f64::from(i) / 8.0);
                            for &fi in &sides {
                                worst = worst.max(support_distance(&prepared, fi, p, tol)?);
                            }
                        }
                        worst > tol.confusion()
                    }
                    None => false,
                }
            };
        let built = match &curve {
            Curve::Line(_) if !bowed => {
                // A straight edge is the line through its own re-solved
                // ends. That is true whether the supports were translated
                // or turned (an offset leaves the direction alone and this
                // reproduces it, a draft does not and this follows it),
                // whereas a line anchored where the old one sat misses its
                // own vertices the moment either end moves sideways.
                let Some((sv, ev)) = edge_vertices(model, &forward)? else {
                    ogeom_bail!(Construction, "a straight edge has no vertices");
                };
                let (Some((v_from, p_from)), Some((v_to, p_to))) = (
                    new_vertices.get(&sv.node()).cloned(),
                    new_vertices.get(&ev.node()).cloned(),
                ) else {
                    ogeom_bail!(Construction, "an edge end has no re-solved vertex");
                };
                if p_to.distance(p_from) <= tol.parametric() {
                    ogeom_bail!(Construction, "the offset collapses an edge");
                }
                let segment = LineCurve::segment(p_from, p_to, tol)?;
                let (t0, t1) = segment.domain();
                let moved: Curve = segment.into();
                make_edge_between(model, moved, (t0, t1), &v_from, &v_to, tol)?.shape
            }
            Curve::Circle(c) if circular.is_some() => {
                let circle = c.circle();
                let Some(candidate) = circular else {
                    ogeom_bail!(Construction, "a moved circle went missing");
                };
                let reframed = ogeom_math::Circle::new(
                    Frame::new(
                        candidate.centre(),
                        circle.frame().z(),
                        circle.frame().x(),
                        tol,
                    )?,
                    candidate.radius(),
                    tol,
                )?;
                let moved: Curve = ogeom_geom::CircleCurve::new(reframed).into();
                let closed = {
                    let Some((sv, ev)) = edge_vertices(model, &forward)? else {
                        ogeom_bail!(Construction, "a ring has no vertex");
                    };
                    sv.node() == ev.node()
                };
                if closed {
                    make_edge(model, moved, range, tol)?.shape
                } else {
                    let Some((sv, ev)) = edge_vertices(model, &forward)? else {
                        ogeom_bail!(Construction, "an arc has no vertices");
                    };
                    let (Some((v_from, p_from)), Some((v_to, p_to))) = (
                        new_vertices.get(&sv.node()).cloned(),
                        new_vertices.get(&ev.node()).cloned(),
                    ) else {
                        ogeom_bail!(Construction, "an arc end has no re-solved vertex");
                    };
                    let angle_of = |p: Point| {
                        let l = reframed.frame().to_local(p);
                        l.y.atan2(l.x)
                    };
                    let tau = core::f64::consts::TAU;
                    let mut t0 = angle_of(p_from);
                    let mut t1 = angle_of(p_to);
                    // Keep the new range in the old one's winding and span.
                    while t0 < range.0 - core::f64::consts::PI {
                        t0 += tau;
                    }
                    while t0 > range.0 + core::f64::consts::PI {
                        t0 -= tau;
                    }
                    while t1 <= t0 + tol.parametric() {
                        t1 += tau;
                    }
                    if (t1 - t0) - (range.1 - range.0) > core::f64::consts::PI {
                        t1 -= tau;
                    }
                    if t1 <= t0 + tol.parametric() {
                        ogeom_bail!(Construction, "the offset collapses an arc");
                    }
                    make_edge_between(model, moved, (t0, t1), &v_from, &v_to, tol)?.shape
                }
            }
            _ => {
                // The general edge. First the still question: a hinge edge
                // (a draft's neutral crossing) sits on both moved supports
                // exactly where it always was, and an edge that did not move
                // rebuilds on its own curve rather than on a march of it.
                let unmoved = {
                    let mut worst = 0.0_f64;
                    'probe: for i in 0..9 {
                        #[allow(clippy::cast_precision_loss)]
                        let t = range.0 + (range.1 - range.0) * (i as f64) / 8.0;
                        let p = curve.point_at(t, tol)?;
                        for side in [sides[0], sides[1]] {
                            let Ok(near) =
                                ogeom_algo::project_on_surface(&prepared[side].surface, p, 17, tol)
                            else {
                                worst = f64::INFINITY;
                                break 'probe;
                            };
                            worst = worst.max(near.distance);
                        }
                    }
                    // Within the moved supports' own stated accuracy: a
                    // fitted support holds its points only to the fit
                    // target, and the hinge is exactly on it by less.
                    (worst <= support_fit_target(tol)).then_some(worst)
                };
                if let Some(worst) = unmoved {
                    let Some((sv, ev)) = edge_vertices(model, &forward)? else {
                        ogeom_bail!(Construction, "an edge has no vertices");
                    };
                    let closed = sv.node() == ev.node();
                    let built = if closed {
                        // On the vertex the rest of the rebuild uses (a
                        // seam starts from it), not one of the curve's own.
                        match new_vertices.get(&sv.node()).cloned() {
                            Some((v_at, p_at)) => {
                                let gap = curve.point_at(range.0, tol)?.distance(p_at);
                                if gap > tol.confusion() {
                                    model.widen(
                                        &v_at,
                                        ogeom_core::Tolerance::new_in(gap * 2.0, tol)?,
                                    )?;
                                }
                                make_edge_between(model, curve.clone(), range, &v_at, &v_at, tol)?
                                    .shape
                            }
                            None => make_edge(model, curve.clone(), range, tol)?.shape,
                        }
                    } else {
                        let (Some((v_from, p_from)), Some((v_to, p_to))) = (
                            new_vertices.get(&sv.node()).cloned(),
                            new_vertices.get(&ev.node()).cloned(),
                        ) else {
                            ogeom_bail!(Construction, "an edge end has no re-solved vertex");
                        };
                        // The ends re-solved against a fitted support land a
                        // fit's breadth from the curve that did not move; the
                        // vertices own that breadth.
                        let gap = curve
                            .point_at(range.0, tol)?
                            .distance(p_from)
                            .min(curve.point_at(range.0, tol)?.distance(p_to))
                            .max(
                                curve
                                    .point_at(range.1, tol)?
                                    .distance(p_to)
                                    .min(curve.point_at(range.1, tol)?.distance(p_from)),
                            );
                        if gap > tol.confusion() {
                            for v in [&v_from, &v_to] {
                                model.widen(v, ogeom_core::Tolerance::new_in(gap * 2.0, tol)?)?;
                            }
                        }
                        make_edge_between(model, curve.clone(), range, &v_from, &v_to, tol)?.shape
                    };
                    if worst > tol.confusion() {
                        model.widen(&built, ogeom_core::Tolerance::new_in(worst, tol)?)?;
                    }
                    history.modify(&edge, built.clone());
                    new_edges.insert(edge.node(), built);
                    continue;
                }
                // Otherwise the moved pair's own intersection, marched where
                // no closed form exists (a drafted spline wall re-meeting
                // its cap plane), with the candidate nearest the old edge
                // kept and trimmed between the re-solved ends. The section's
                // stated slop widens the edge; nothing pretends the fit is
                // exact.
                let nearly_tangent = if near {
                    near_tangent_edge(
                        model,
                        &edge,
                        &forward,
                        (&curve, range),
                        (sides[0], sides[1]),
                        &prepared,
                        &constraint,
                        &new_vertices,
                        tol,
                    )?
                } else {
                    None
                };
                if let Some(built) = nearly_tangent {
                    built
                } else {
                    let mid = curve.point_at(f64::midpoint(range.0, range.1), tol)?;
                    let found = ogeom_intersect::intersect_surfaces(
                        &prepared[sides[0]].surface,
                        &prepared[sides[1]].surface,
                        ogeom_intersect::IntersectOptions::default(),
                        tol,
                    )?;
                    let ogeom_intersect::SurfaceIntersection::Along(candidates) = found else {
                        ogeom_bail!(
                            Construction,
                            "the moved faces no longer meet along the edge they \
                         shared; the offset collapses it"
                        );
                    };
                    let mut best: Option<(Curve, f64, f64)> = None;
                    for section in candidates {
                        let Ok(projected) =
                            ogeom_algo::project_on_curve(&section.curve, mid, 64, tol)
                        else {
                            continue;
                        };
                        if best
                            .as_ref()
                            .is_none_or(|(_, _, held)| projected.distance < *held)
                        {
                            best = Some((section.curve, section.tolerance, projected.distance));
                        }
                    }
                    let Some((moved, slop, _)) = best else {
                        ogeom_bail!(
                            Construction,
                            "the moved faces meet along nothing where the edge \
                         was; the offset collapses it"
                        );
                    };
                    let closed = {
                        let Some((sv, ev)) = edge_vertices(model, &forward)? else {
                            ogeom_bail!(Construction, "an edge has no vertices");
                        };
                        sv.node() == ev.node()
                    };
                    if closed {
                        // A ring's one vertex is a corner the neighbours' seams
                        // start from, re-solved like any other: the marched
                        // section is re-seamed to begin there, so the ring and
                        // the seam meet at one vertex rather than at two a
                        // section's start apart.
                        let Some((sv, _)) = edge_vertices(model, &forward)? else {
                            ogeom_bail!(Construction, "a ring has no vertex");
                        };
                        let built = match (new_vertices.get(&sv.node()).cloned(), &moved) {
                            (Some((v_at, p_at)), Curve::BSpline(spline)) => {
                                let t = ogeom_algo::project_on_curve(&moved, p_at, 64, tol)?;
                                let (lo, hi) = moved.domain();
                                let seamed: Curve = if t.parameter > lo + tol.parametric()
                                    && t.parameter < hi - tol.parametric()
                                {
                                    Curve::BSpline(spline.reseamed_at(t.parameter, tol)?)
                                } else {
                                    moved.clone()
                                };
                                // Run the way the old ring ran: the wire uses the
                                // rebuilt edge with the old orientation, and a
                                // march has no opinion about direction.
                                let seamed = {
                                    use ogeom_geom::Reversible as _;
                                    let (a, _) = seamed.domain();
                                    let old = curve.d1_at(range.0, tol)?;
                                    if seamed.d1_at(a, tol)?.dot(old) < 0.0 {
                                        seamed.reversed()
                                    } else {
                                        seamed
                                    }
                                };
                                let miss = t.distance.max(slop);
                                if miss > tol.confusion() {
                                    model.widen(
                                        &v_at,
                                        ogeom_core::Tolerance::new_in(miss * 2.0, tol)?,
                                    )?;
                                }
                                let window = seamed.domain();
                                make_edge_between(model, seamed, window, &v_at, &v_at, tol)?.shape
                            }
                            _ => {
                                let window = moved.domain();
                                make_edge(model, moved, window, tol)?.shape
                            }
                        };
                        if slop > tol.confusion() {
                            model.widen(&built, ogeom_core::Tolerance::new_in(slop, tol)?)?;
                        }
                        built
                    } else {
                        let Some((sv, ev)) = edge_vertices(model, &forward)? else {
                            ogeom_bail!(Construction, "an edge has no vertices");
                        };
                        let (Some((v_from, p_from)), Some((v_to, p_to))) = (
                            new_vertices.get(&sv.node()).cloned(),
                            new_vertices.get(&ev.node()).cloned(),
                        ) else {
                            ogeom_bail!(Construction, "an edge end has no re-solved vertex");
                        };
                        let ta = ogeom_algo::project_on_curve(&moved, p_from, 64, tol)?.parameter;
                        let tb = ogeom_algo::project_on_curve(&moved, p_to, 64, tol)?.parameter;
                        // A march that does not run between the re-solved ends
                        // (it stops where two nearly tangent supports' meeting
                        // crosses another branch) is solved point by point.
                        // Within a vertex's own tolerance, or twice the
                        // section's slop it is widened by where the march is
                        // kept.
                        let reach = |v: &Shape| {
                            model
                                .node(v)
                                .and_then(|n| n.data().tolerance())
                                .map_or(tol.confusion(), |t| t.get())
                                .max(slop * 2.0)
                        };
                        let missed = continued
                            && !moved.is_periodic()
                            && !moved.is_closed(tol)
                            && (moved.point_at(ta, tol)?.distance(p_from) > reach(&v_from)
                                || moved.point_at(tb, tol)?.distance(p_to) > reach(&v_to));
                        let solved = if missed {
                            solved_edge(
                                &prepared,
                                (&curve, range),
                                (sides[0], sides[1]),
                                (p_from, p_to),
                                tol,
                            )?
                        } else {
                            None
                        };
                        // The solved edge and its ends own how far it stands off
                        // the supports and the re-solved ends; a kept march's
                        // section lands within its stated slop of the re-solved
                        // ends, and the vertices own that slop.
                        let (moved, ta, tb, solved_miss, slop) = match solved {
                            Some((solved, miss)) => {
                                if miss > tol.confusion() {
                                    for v in [&v_from, &v_to] {
                                        model.widen(
                                            v,
                                            ogeom_core::Tolerance::new_in(miss * 2.0, tol)?,
                                        )?;
                                    }
                                }
                                let (t0, t1) = solved.domain();
                                (solved, t0, t1, miss, 0.0)
                            }
                            None => {
                                if slop > tol.confusion() {
                                    for v in [&v_from, &v_to] {
                                        model.widen(
                                            v,
                                            ogeom_core::Tolerance::new_in(slop * 2.0, tol)?,
                                        )?;
                                    }
                                }
                                (moved, ta, tb, 0.0, slop)
                            }
                        };
                        if (tb - ta).abs() <= tol.parametric() {
                            ogeom_bail!(Construction, "the offset collapses an edge");
                        }
                        // The ends run with the curve or against it; a run
                        // against builds on the reversed parameterization so
                        // the edge still leaves `v_from` first. On a periodic
                        // section the order of the two parameters says nothing
                        // (either arc joins them), so the old edge's direction
                        // picks the run and the far end is taken one period on
                        // where it falls behind the near one.
                        let (moved, ta, tb) = if moved.is_periodic() {
                            let along =
                                moved.d1_at(ta, tol)?.dot(curve.d1_at(range.0, tol)?) >= 0.0;
                            let (moved, ta, tb) = if along {
                                (moved, ta, tb)
                            } else {
                                use ogeom_geom::Reversible as _;
                                let (lo, hi) = moved.domain();
                                (moved.reversed(), lo + hi - ta, lo + hi - tb)
                            };
                            let (lo, hi) = moved.domain();
                            let tb = ta + (tb - ta).rem_euclid(hi - lo);
                            if tb - ta <= tol.parametric() {
                                ogeom_bail!(Construction, "the offset collapses an edge");
                            }
                            (moved, ta, tb)
                        } else if let (true, Curve::BSpline(_)) = (moved.is_closed(tol), &moved) {
                            // A section that closes without repeating (a march
                            // round a drafted drum, or round a boss's foot) is
                            // a loop whose closure lies wherever the march
                            // began, and either arc between the ends may run
                            // through it. The arc kept is the one holding the
                            // old edge's middle; one through the closure is
                            // read on the loop reseamed at its start, where an
                            // old parameter behind the start stands a domain's
                            // length on.
                            use ogeom_geom::Reversible as _;
                            let (lo, hi) = moved.domain();
                            let period = hi - lo;
                            let tm = ogeom_algo::project_on_curve(&moved, mid, 64, tol)?.parameter;
                            let ahead = |t: f64| (t - ta).rem_euclid(period);
                            let (moved, ta, tb) = if ahead(tm) <= ahead(tb) {
                                (moved, ta, tb)
                            } else {
                                (moved.reversed(), lo + hi - ta, lo + hi - tb)
                            };
                            let ta = if ta >= hi - tol.parametric() { lo } else { ta };
                            let tb = if tb <= lo + tol.parametric() { hi } else { tb };
                            if tb > ta + tol.parametric() {
                                (moved, ta, tb)
                            } else {
                                let Curve::BSpline(spline) = &moved else {
                                    ogeom_bail!(Construction, "a reversed section is not a spline");
                                };
                                let reseamed = Curve::BSpline(spline.reseamed_at(ta, tol)?);
                                let tb = tb + period;
                                if tb - ta <= tol.parametric() {
                                    ogeom_bail!(Construction, "the offset collapses an edge");
                                }
                                (reseamed, ta, tb)
                            }
                        } else {
                            let (lo, hi) = moved.domain();
                            if (tb - ta).abs() <= tol.parametric() {
                                ogeom_bail!(Construction, "the offset collapses an edge");
                            }
                            if ta <= tb {
                                (moved, ta, tb)
                            } else {
                                use ogeom_geom::Reversible as _;
                                (moved.reversed(), lo + hi - ta, lo + hi - tb)
                            }
                        };
                        let built =
                            make_edge_between(model, moved, (ta, tb), &v_from, &v_to, tol)?.shape;
                        let own = solved_miss.max(slop);
                        if own > tol.confusion() {
                            model.widen(&built, ogeom_core::Tolerance::new_in(own, tol)?)?;
                        }
                        built
                    }
                }
            }
        };
        history.modify(&edge, built.clone());
        new_edges.insert(edge.node(), built);
    }

    // Faces: bands wholesale, everything else wire by wire with exact
    // pcurves on the moved surface.
    let mut rebuilt_faces: Vec<Shape> = Vec::with_capacity(prepared.len());
    for prep in &prepared {
        let built = if let (true, SurfaceGeometry::Torus(t)) = (prep.whole_torus, &prep.surface) {
            // The moved torus whole, built as a torus primitive's face is:
            // nothing but its seams bounds it, and the wire assembly has no
            // trim to rebuild it from.
            let torus = t.torus();
            let face = ogeom_algo::torus_face_seamed_at(
                model,
                torus.frame(),
                torus.major_radius(),
                torus.minor_radius(),
                0.0,
                tol,
            )?;
            if prep.shape.orientation() == Orientation::Reversed {
                face.reversed()
            } else {
                face
            }
        } else if let Some(rings) = &prep.rings {
            let (Some(lo), Some(hi)) = (
                new_edges.get(&rings[0].node()),
                new_edges.get(&rings[1].node()),
            ) else {
                ogeom_bail!(Construction, "a band's ring was not rebuilt");
            };
            let band = make_revolution_band(model, &prep.surface, lo, hi, tol)?;
            if prep.shape.orientation() == Orientation::Reversed {
                band.reversed()
            } else {
                band
            }
        } else {
            let mut wires: Vec<Vec<Shape>> = Vec::new();
            let mut face_uses: FastMap<TShapeId, usize> = FastMap::default();
            // The wires as the face stores them: the rebuilt face takes the
            // old one's sense below.
            let stored = prep.shape.oriented(Orientation::Forward);
            for wire in explore(model, &stored, Filter::OfType(ShapeType::Wire))? {
                let mut edges: Vec<Shape> = Vec::new();
                // The wire's own order, not the walker's: a rebuilt wire is
                // re-chained edge to edge, and the walk order is not a chain.
                for used in model.ordered_children_of(&wire)? {
                    *face_uses.entry(used.node()).or_insert(0) += 1;
                    let Some(fresh) = new_edges.get(&used.node()) else {
                        ogeom_bail!(Construction, "a face edge was not rebuilt");
                    };
                    edges.push(if used.orientation() == Orientation::Reversed {
                        fresh.reversed()
                    } else {
                        fresh.clone()
                    });
                }
                wires.push(edges);
            }
            let face = if face_uses.values().any(|c| *c >= 2) {
                // A seam in a wire-assembled face: a band a boolean split
                // into arc rings. Every ordinary pcurve is recomputed on the
                // moved surface; the seam's columns carry over, which the
                // seam rebuild already validated against the re-solved ends.
                assembled_with_seam(model, prep, &wires, &new_edges, tol)?
            } else {
                make_face_with_pcurves(model, prep.surface.clone(), &wires, tol)?.shape
            };
            if prep.shape.orientation() == Orientation::Reversed {
                face.reversed()
            } else {
                face
            }
        };
        // A face whose boundary does not close in its surface's chart sews
        // and passes the shell's edge count, yet meshes open and leaves a
        // boolean through it a dangling strand.
        if let Some(why) = ogeom_algo::chart_breaks(model, &built, &|_| false, tol)?.first() {
            ogeom_bail!(
                Construction,
                "the offset cannot close a face it rebuilt: {why}"
            );
        }
        if prep.fit_deviation > tol.confusion() {
            model.widen(
                &built,
                ogeom_core::Tolerance::new_in(prep.fit_deviation, tol)?,
            )?;
        }
        history.modify(&prep.shape, built.clone());
        rebuilt_faces.push(built);
    }

    // Each of the solid's shells sewn on its own, its faces in the order
    // the walk of the solid met them: the outer shell and every void, each
    // closed. The faces carried their use-orientations through; a shell
    // has one too, and one used reversed reads inside out if its rebuilt
    // shell forgets it.
    let mut shells = Vec::new();
    let mut taken = 0;
    for old in model.children_of(solid)? {
        let count = explore(model, &old, Filter::OfType(ShapeType::Face))?.len();
        let Some(own) = rebuilt_faces.get(taken..taken + count) else {
            ogeom_bail!(Construction, "the offset solid did not close");
        };
        taken += count;
        let sewn = sew(model, own, tol)?;
        if sewn.shells.len() != 1 || !ogeom_algo::is_shell_closed(model, &sewn.shells[0])? {
            ogeom_bail!(Construction, "the offset solid did not close");
        }
        shells.push(if old.orientation() == Orientation::Reversed {
            sewn.shells[0].reversed()
        } else {
            sewn.shells[0].clone()
        });
    }
    if shells.is_empty() || taken != rebuilt_faces.len() {
        ogeom_bail!(Construction, "the offset solid did not close");
    }
    // Put together raw: `make_solid` would turn an inside-out shell to
    // face out, and the guard below reads it.
    let offset = model.add_solid(&shells)?;

    // The one global guard the local checks cannot give: an offset that
    // moved faces past each other builds a shell that is closed and inside
    // out. Its measured volume is the tell.
    // The guard meshes at the default deflection, and a thin tangential
    // cusp (a small blend meeting its face) can defeat that resolution
    // without anything being wrong. One finer retry separates a mesh that
    // cannot see the cusp from a solid that is genuinely inside out.
    // The finer retry is a fraction of the part's own size, not a fixed
    // length: a metre-sized part meshed at a tenth of a micron is millions
    // of triangles for a sign.
    let size = ogeom_algo::shape_bounds(model, &offset, tol)?.diagonal();
    let fine = (size * 1e-5).clamp(
        tol.confusion() * 1e2,
        ogeom_mesh::Deflection::default().chord,
    );
    let mut mass = None;
    let mut first_error = None;
    for chord in [ogeom_mesh::Deflection::default().chord, fine] {
        let deflection = ogeom_mesh::Deflection {
            chord,
            ..ogeom_mesh::Deflection::default()
        };
        match ogeom_algo::volume_properties(model, &offset, deflection, tol) {
            Ok(props) => {
                mass = Some(props.mass);
                break;
            }
            Err(e @ (ogeom_core::OgeomError::Cancelled | ogeom_core::OgeomError::Dangling(_))) => {
                return Err(e);
            }
            Err(e) => {
                first_error.get_or_insert(e);
            }
        }
    }
    let Some(mass) = mass else {
        ogeom_bail!(
            Construction,
            "the offset solid's mesh does not close at any tried resolution{}",
            first_error.map_or_else(String::new, |e| format!(": {e}"))
        );
    };
    if !mass.is_finite() || mass <= tol.confusion() {
        ogeom_bail!(Construction, "the offset collapses the solid");
    }

    history.modify(solid, offset.clone());
    Ok(Built::new(offset, history))
}

/// Rebuild a seam for a face assembled wire by wire: the same iso-column on
/// the moved surface, over the same rows, or for a torus's tube seam the
/// same row.
///
/// A same-family move preserves the chart (every point travels along its
/// own normal without changing its parameters), so the moved seam sits at
/// the column (or row) the old one's own pcurves state, between the
/// re-solved end vertices. `None` when the old edge carries no seam
/// representation on this face's surface.
fn rebuilt_seam_edge(
    model: &mut Model,
    edge: &Shape,
    prep: &Prepared,
    new_vertices: &FastMap<TShapeId, (Shape, Point)>,
    breadths: &FastMap<TShapeId, f64>,
    near: bool,
    tol: Tolerances,
) -> OgeomResult<Option<Shape>> {
    use ogeom_geom::Curve2d as _;

    let old_surface = {
        let Some(NodeData::Face(data)) = model.node(&prep.shape).map(ogeom_topo::TShape::data)
        else {
            ogeom_bail!(Construction, "face node holds no face data");
        };
        data.surface
    };
    let found = {
        let Some(data) = model.node(edge).and_then(|n| n.data().as_edge()) else {
            ogeom_bail!(Construction, "edge node holds no edge data");
        };
        let mut found = None;
        for repr in &data.representations {
            if let EdgeRepr::Seam {
                forward,
                surface,
                range,
                ..
            } = repr
                && *surface == old_surface
            {
                let Some(pcurve) = model.geometry().pcurve(*forward) else {
                    ogeom_bail!(Dangling, "a seam pcurve is not in this model");
                };
                // The pcurve states the column the seam sits at. The rows
                // cannot come from it: the seam's ends are corner vertices,
                // moved by the corner solve rather than by this face alone.
                // They state the turn of the chart the seam stands in and
                // the way it runs along the column.
                let (from, to) = (
                    pcurve.point_at(range.0, tol)?,
                    pcurve.point_at(range.1, tol)?,
                );
                // A seam running along a row (a torus's tube seam) stays on
                // its row, as a column seam stays on its column.
                found = Some(if (to.x - from.x).abs() >= (to.y - from.y).abs() {
                    (true, from.y, (from.x, to.x))
                } else {
                    (false, from.x, (from.y, to.y))
                });
                break;
            }
        }
        found
    };
    let Some((along_row, at, rows)) = found else {
        return Ok(None);
    };
    // Rebuilt edges are kept in their node's own direction, each wire
    // turning its use of them as it did the old one's, so the ends are read
    // off the node's forward occurrence, however the seam was reached.
    let forward = if edge.orientation() == Orientation::Reversed {
        edge.reversed()
    } else {
        edge.clone()
    };
    let Some((sv, ev)) = edge_vertices(model, &forward)? else {
        ogeom_bail!(Construction, "a seam has no vertices");
    };
    let (Some((v_from, p_from)), Some((v_to, p_to))) = (
        new_vertices.get(&sv.node()).cloned(),
        new_vertices.get(&ev.node()).cloned(),
    ) else {
        ogeom_bail!(Construction, "a seam end has no re-solved vertex");
    };
    let iso = match (&prep.surface, along_row) {
        // Where `near` reads a fit's meetings, a fitted support's row seam
        // (a blend's cross-section where its spine closes) is its iso-v
        // curve; a band rebuilds its own.
        (SurfaceGeometry::BSpline(b), true) if near && prep.rings.is_none() => {
            Some(Curve::BSpline(b.iso_v_curve(at, tol)?))
        }
        (_, true) => torus_row(&prep.surface, at, tol),
        (_, false) => ogeom_algo::surface_iso_u_curve(&prep.surface, at, tol),
    };
    let Some(curve) = iso else {
        ogeom_bail!(
            Construction,
            "the moved surface's iso-curve has no closed form; no seam can \
             be rebuilt"
        );
    };
    // The parameters the re-solved ends land at, by the iso-curve's own
    // closed form. An end Newton-polished onto this very surface lies on
    // the curve; one moved as nearly tangent may stand off it, and the
    // check below holds it to the breadth it owns.
    let along = |p: Point| -> OgeomResult<f64> {
        match &curve {
            Curve::Line(l) => Ok((p - l.axis().location).dot(l.axis().direction.vector())),
            Curve::Circle(c) => {
                let local = c.circle().frame().to_local(p);
                let mut angle = local.y.atan2(local.x);
                if angle < 0.0 {
                    angle += core::f64::consts::TAU;
                }
                Ok(angle)
            }
            // A fitted support's iso-curve is a B-spline: the parameter is
            // found by projection, and the check below says whether the end
            // lies on it.
            _ => Ok(ogeom_algo::project_on_curve(&curve, p, 64, tol)?.parameter),
        }
    };
    let (t_start, t_end) = (along(p_from)?, along(p_to)?);
    // A circle's angle is its row only up to whole turns: the start is
    // taken in the turn of the old start's row, and the end on the side
    // the old seam ran, less than a turn on unless the seam closes on its
    // own vertex. A sphere's meridian turns through rows the chart does not
    // have, and a seam reaching its south pole ends below its start, not
    // three quarters of a turn above it.
    let (t_start, t_end) = if matches!(curve, Curve::Circle(_)) {
        let tau = core::f64::consts::TAU;
        let start = rows.0 + (t_start - rows.0 + core::f64::consts::PI).rem_euclid(tau)
            - core::f64::consts::PI;
        let sweep = match (sv.node() == ev.node(), rows.1 >= rows.0) {
            (true, true) => tau,
            (true, false) => -tau,
            (false, true) => (t_end - t_start).rem_euclid(tau),
            (false, false) => (t_end - t_start).rem_euclid(tau) - tau,
        };
        (start, start + sweep)
    } else {
        (t_start, t_end)
    };
    // Self-validation instead of trusting the move: a turned support only
    // keeps its column when the turn was built to; the re-solved ends say
    // whether it was.
    // A fitted support holds its column only to the fit's target, and the
    // ends were polished onto the surface, not the column: the slack is the
    // fit's, on a fitted support, and a hundred confusions elsewhere.
    // A drafted support is two fits, the hinge's and its rulings', and at
    // the far end of a ruling their errors add; a few targets' worth is
    // the support's own honesty, not a wrong column.
    let slack = if matches!(prep.surface, SurfaceGeometry::BSpline(_)) {
        support_fit_target(tol) * 4.0
    } else {
        tol.confusion() * 100.0
    };
    for (t, p, v) in [(t_start, p_from, &v_from), (t_end, p_to, &v_to)] {
        let off = curve.point_at(t, tol)?.distance(p);
        // An end a nearly tangent corner was moved to may stand off the
        // seam by the breadth that corner was given when it was moved,
        // capped at the share of the move: its seats fix it only along
        // their normal, and a row or a column of either seat passes it as
        // closely as its seats do. Read from the record, not the vertex,
        // whose tolerance edges rebuilt before may have widened.
        let owned = breadths.get(&v.node()).copied().unwrap_or(0.0);
        if off > slack.max(owned) {
            return Ok(None);
        }
        // The end sits on the column to the fit's breadth, and the vertex
        // owns that breadth.
        if off > tol.confusion() {
            model.widen(v, ogeom_core::Tolerance::new_in(off * 2.0, tol)?)?;
        }
    }
    Ok(Some(if t_start <= t_end {
        make_edge_between(model, curve, (t_start, t_end), &v_from, &v_to, tol)?.shape
    } else {
        // The old seam ran against the iso-curve's own direction: build it
        // the way the curve runs, then hand back the reversed occurrence so
        // the wire's stored orientations still compose.
        make_edge_between(model, curve, (t_end, t_start), &v_to, &v_from, tol)?
            .shape
            .reversed()
    }))
}

/// The torus's `v = at` row, a circle about its axis framed so the
/// circle's own angle is the surface's `u`. `None` on any other surface:
/// no other has a seam along a row.
fn torus_row(surface: &SurfaceGeometry, at: f64, tol: Tolerances) -> Option<Curve> {
    let SurfaceGeometry::Torus(t) = surface else {
        return None;
    };
    let torus = t.torus();
    let frame = torus.frame();
    let centre = frame.origin() + frame.z().vector() * (torus.minor_radius() * at.sin());
    let radius = torus.major_radius() + torus.minor_radius() * at.cos();
    let row_frame = Frame::new(centre, frame.z(), frame.x(), tol).ok()?;
    let circle = ogeom_math::Circle::new(row_frame, radius, tol).ok()?;
    Some(ogeom_geom::CircleCurve::new(circle).into())
}

/// Assemble a moved face whose wires contain a seam.
///
/// Every ordinary edge gets its exact pcurve recomputed on the moved
/// surface. The seam is the one edge no closed-form projection can answer
/// (it needs a column per side), so its columns carry over from the old
/// face's own seam representation (a same-family move leaves the columns
/// where they were), rebuilt over the rows the moved seam actually spans.
fn assembled_with_seam(
    model: &mut Model,
    prep: &Prepared,
    wires: &[Vec<Shape>],
    new_edges: &FastMap<TShapeId, Shape>,
    tol: Tolerances,
) -> OgeomResult<Shape> {
    let mut rings: Vec<Shape> = Vec::with_capacity(wires.len());
    for edges in wires {
        rings.push(ogeom_algo::make_wire(model, edges, tol)?.shape);
    }
    let face = ogeom_algo::make_face(model, prep.surface.clone(), &rings, tol)?.shape;
    // A seam is an edge the face uses twice. An edge lying along the
    // chart's seam line but used once (a torus cut by a plane through its
    // axis, the cut on the column where the chart closes) bounds the face on
    // one side only and takes an ordinary pcurve.
    let mut twice: FastMap<TShapeId, usize> = FastMap::default();
    for edge in wires.iter().flatten() {
        *twice.entry(edge.node()).or_insert(0) += 1;
    }
    let new_surface = {
        let Some(NodeData::Face(data)) = model.node(&face).map(ogeom_topo::TShape::data) else {
            ogeom_bail!(Construction, "the face just built holds no face data");
        };
        data.surface
    };
    let old_surface = {
        let Some(NodeData::Face(data)) = model.node(&prep.shape).map(ogeom_topo::TShape::data)
        else {
            ogeom_bail!(Construction, "face node holds no face data");
        };
        data.surface
    };

    let mut done: Vec<TShapeId> = Vec::new();
    for used in explore(model, &prep.shape, Filter::OfType(ShapeType::Edge))? {
        if done.contains(&used.node()) {
            continue;
        }
        done.push(used.node());
        let Some(fresh) = new_edges.get(&used.node()).cloned() else {
            ogeom_bail!(Construction, "a face edge was not rebuilt");
        };
        // A pole has no curve, only its row, and the moved surface keeps
        // its chart: the old row carries over as it is.
        if model
            .node(&fresh)
            .and_then(|n| n.data().as_edge())
            .is_some_and(|d| d.degenerate)
        {
            let Some(EdgeRepr::PCurve { curve, range, .. }) = model
                .node(&used)
                .and_then(|n| n.data().as_edge())
                .and_then(|d| d.pcurve_for(old_surface, used.location()))
                .cloned()
            else {
                ogeom_bail!(Construction, "a pole has no row on its face");
            };
            let Some(row) = model.geometry().pcurve(curve).cloned() else {
                ogeom_bail!(Dangling, "a pole's row is not in this model");
            };
            ogeom_algo::attach_pcurve(
                model,
                &fresh,
                row,
                new_surface,
                ogeom_topo::Location::identity(),
                range,
            )?;
            continue;
        }
        let (fresh_curve, fresh_range) = {
            let Some(data) = model.node(&fresh).and_then(|n| n.data().as_edge()) else {
                ogeom_bail!(Construction, "a rebuilt edge holds no edge data");
            };
            let Some(EdgeRepr::Curve3d { curve, range, .. }) = data.curve3d() else {
                ogeom_bail!(Construction, "a rebuilt edge has no curve");
            };
            let Some(geometry) = model.geometry().curve(*curve) else {
                ogeom_bail!(Dangling, "curve is not in this model");
            };
            (geometry.clone(), *range)
        };
        let columns = if twice.get(&fresh.node()).copied().unwrap_or(0) < 2 {
            None
        } else {
            let Some(data) = model.node(&used).and_then(|n| n.data().as_edge()) else {
                ogeom_bail!(Construction, "edge node holds no edge data");
            };
            let mut columns = None;
            for repr in &data.representations {
                if let EdgeRepr::Seam {
                    forward,
                    reversed,
                    surface,
                    range,
                    ..
                } = repr
                    && *surface == old_surface
                {
                    use ogeom_geom::Curve2d as _;
                    let (Some(f), Some(r)) = (
                        model.geometry().pcurve(*forward),
                        model.geometry().pcurve(*reversed),
                    ) else {
                        ogeom_bail!(Dangling, "a seam pcurve is not in this model");
                    };
                    let (start, end) = (f.point_at(range.0, tol)?, f.point_at(range.1, tol)?);
                    let reversed_start = r.point_at(range.0, tol)?;
                    // A torus's tube seam runs along a row: its two sides
                    // are rows, as a column seam's are columns.
                    columns = Some(if (end.x - start.x).abs() >= (end.y - start.y).abs() {
                        (true, start.y, reversed_start.y)
                    } else {
                        (false, start.x, reversed_start.x)
                    });
                    break;
                }
            }
            columns
        };
        if let Some((true, forward_row, reversed_row)) = columns {
            // The row seam's columns are the rebuilt circle's own angles,
            // which are the surface's u.
            let row = |v: f64| -> OgeomResult<ogeom_geom::PlanarCurve> {
                Ok(ogeom_geom::Line2d::over(
                    ogeom_math::Axis2::new(
                        ogeom_math::Point2::new(0.0, v),
                        ogeom_math::Direction2::new(ogeom_math::Vector2::new(1.0, 0.0), tol)?,
                    ),
                    fresh_range.0 - 1.0,
                    fresh_range.1 + 1.0,
                )?
                .into())
            };
            ogeom_algo::attach_seam(
                model,
                &fresh,
                row(forward_row)?,
                row(reversed_row)?,
                new_surface,
                ogeom_topo::Location::identity(),
                fresh_range,
            )?;
        } else if let Some((false, forward_col, reversed_col)) = columns {
            // The rows the moved seam spans, from its own rebuilt range,
            // identical to the curve range except a cone's slant rescale.
            let rows = match &prep.surface {
                SurfaceGeometry::Cone(c) => {
                    let cos = c.cone().half_angle().cos();
                    (fresh_range.0 * cos, fresh_range.1 * cos)
                }
                _ => fresh_range,
            };
            let column = |u: f64| -> OgeomResult<ogeom_geom::PlanarCurve> {
                Ok(ogeom_geom::Line2d::over(
                    ogeom_math::Axis2::new(
                        ogeom_math::Point2::new(u, 0.0),
                        ogeom_math::Direction2::new(ogeom_math::Vector2::new(0.0, 1.0), tol)?,
                    ),
                    rows.0 - 1.0,
                    rows.1 + 1.0,
                )?
                .into())
            };
            ogeom_algo::attach_seam(
                model,
                &fresh,
                column(forward_col)?,
                column(reversed_col)?,
                new_surface,
                ogeom_topo::Location::identity(),
                rows,
            )?;
        } else {
            // A closed form where one exists; on a fitted support, the
            // projected fit the face builder trusts, the measured offset
            // widening the edge.
            let pcurve = match ogeom_intersect::exact_pcurve_over(
                &fresh_curve,
                fresh_range,
                &prep.surface,
                tol,
            ) {
                Some(exact) => exact,
                None => {
                    let (fitted, _, _, worst_off, _) =
                        ogeom_algo::pcurve_fit::fit_projected_pcurve(
                            &fresh_curve,
                            fresh_range,
                            &prep.surface,
                            tol,
                        )?;
                    if worst_off > tol.confusion() {
                        // The edge owns the offset, and so must the vertices
                        // that bound it: a bound no looser than what it
                        // bounds is the containment rule.
                        let widened =
                            ogeom_core::Tolerance::new_in(worst_off + tol.confusion(), tol)?;
                        model.widen(&fresh, widened)?;
                        if let Some((a, b)) = edge_vertices(model, &fresh)? {
                            model.widen(&a, widened)?;
                            model.widen(&b, widened)?;
                        }
                    }
                    fitted
                }
            };
            ogeom_algo::attach_pcurve(
                model,
                &fresh,
                pcurve,
                new_surface,
                ogeom_topo::Location::identity(),
                fresh_range,
            )?;
            // The fit was measured at its own samples; lifted, it may stand
            // farther off the curve between them, and an exact image of a
            // curve that left the moved surface stands off along its whole
            // length. Measured along the whole edge, that is what the edge
            // and the vertices bounding it state.
            if let Some(gap) = ogeom_algo::edge_pcurve_gap(model, &fresh, tol)?
                && model
                    .node(&fresh)
                    .and_then(|n| n.data().as_edge())
                    .is_some_and(|d| gap > d.tolerance.get())
            {
                let widened = ogeom_core::Tolerance::new_in(gap * (1.0 + 1e-6), tol)?;
                model.widen(&fresh, widened)?;
                if let Some((a, b)) = edge_vertices(model, &fresh)? {
                    model.widen(&a, widened)?;
                    model.widen(&b, widened)?;
                }
            }
        }
    }
    Ok(face)
}

/// Where a seam ending at `vertex` meets the other seat, on the moved
/// supports: the seam's column as an iso-curve on its face's moved surface,
/// pierced through the other face's; `None` where no seam ends here or the
/// column has no curve.
fn seam_end(
    model: &Model,
    faces: &[Shape],
    prepared: &[Prepared],
    vertex: &Shape,
    kept: &[usize],
    at: Point,
    tol: Tolerances,
) -> OgeomResult<Option<Point>> {
    use ogeom_geom::Curve2d as _;
    for (slot, &fi) in kept.iter().enumerate() {
        let other = kept[1 - slot];
        let face = &faces[fi];
        let Some(NodeData::Face(data)) = model.node(face).map(ogeom_topo::TShape::data) else {
            continue;
        };
        let old_surface = data.surface;
        let mut uses: FastMap<TShapeId, usize> = FastMap::default();
        for e in explore(model, face, Filter::OfType(ShapeType::Edge))? {
            *uses.entry(e.node()).or_insert(0) += 1;
        }
        for e in explore_unique(model, face, ShapeType::Edge)? {
            if uses.get(&e.node()).copied().unwrap_or(0) < 2 {
                continue;
            }
            let Some((a, b)) = edge_vertices(model, &e)? else {
                continue;
            };
            if a.node() != vertex.node() && b.node() != vertex.node() {
                continue;
            }
            let Some(edata) = model.node(&e).and_then(|n| n.data().as_edge()) else {
                continue;
            };
            let mut column = None;
            for repr in &edata.representations {
                if let EdgeRepr::Seam {
                    forward,
                    surface,
                    range,
                    ..
                } = repr
                    && *surface == old_surface
                    && let Some(pcurve) = model.geometry().pcurve(*forward)
                {
                    column = Some(pcurve.point_at(range.0, tol)?.x);
                    break;
                }
            }
            let Some(column) = column else {
                continue;
            };
            let Some(iso) = ogeom_algo::surface_iso_u_curve(&prepared[fi].surface, column, tol)
            else {
                continue;
            };
            let found = ogeom_intersect::intersect_curve_surface(
                &iso,
                &prepared[other].surface,
                ogeom_intersect::CurveSurfaceOptions::default(),
                tol,
            )?;
            let nearest = found
                .crossings
                .iter()
                .map(|hit| hit.point)
                .min_by(|p, q| p.distance(at).total_cmp(&q.distance(at)));
            if let Some(p) = nearest {
                return Ok(Some(p));
            }
        }
    }
    Ok(None)
}

/// Rebuild an edge only one face owns: the ring a boolean left coincident
/// with a neighbour's twin, or a cone's apex.
///
/// A normal offset moves every point of a face along the face's own normal,
/// so three displaced samples of a ring pin the moved ring exactly; no
/// second face required. `None` when the edge is neither shape.
fn rebuilt_lone_edge(
    model: &mut Model,
    edge: &Shape,
    sides: &[usize],
    constraint: &Displacement<'_>,
    new_vertices: &FastMap<TShapeId, (Shape, Point)>,
    tol: Tolerances,
) -> OgeomResult<Option<Shape>> {
    use ogeom_geom::Curve3d as _;

    let (degenerate, curve) = {
        let Some(data) = model.node(edge).and_then(|n| n.data().as_edge()) else {
            ogeom_bail!(Construction, "edge node holds no edge data");
        };
        let curve = data.curve3d().and_then(|repr| {
            let EdgeRepr::Curve3d { curve, range, .. } = repr else {
                return None;
            };
            model.geometry().curve(*curve).cloned().map(|c| (c, *range))
        });
        (data.degenerate, curve)
    };
    let Some((start, end)) = edge_vertices(model, edge)? else {
        ogeom_bail!(Construction, "a lone edge has no vertices");
    };
    if degenerate {
        // An apex: a rim of no length at the re-solved vertex.
        let Some((vertex, _)) = new_vertices.get(&start.node()) else {
            ogeom_bail!(Construction, "an apex has no re-solved vertex");
        };
        let mut data = EdgeData::new_in(tol);
        data.degenerate = true;
        return Ok(Some(
            model.add_edge(data, &[vertex.clone(), vertex.clone()])?,
        ));
    }
    let (Some((Curve::Circle(c), range)), true, &[fi]) = (curve, start.node() == end.node(), sides)
    else {
        return Ok(None);
    };
    let circle = c.circle();
    let mut moved_points = Vec::with_capacity(3);
    for k in 0..3 {
        #[allow(clippy::cast_precision_loss, reason = "k is 0..3")]
        let t = (range.1 - range.0).mul_add(k as f64 / 3.0, range.0);
        let p = Curve::Circle(c).point_at(t, tol)?;
        let Some((n, w)) = constraint(model, fi, p, tol.confusion() * 100.0)? else {
            return Ok(None);
        };
        moved_points.push(p + n * w);
    }
    // Equally spaced samples average to the centre; the displacement is
    // rotationally symmetric about the ring's own axis, so the moved ring is
    // concentric on it.
    let centre = Point::from_vector(
        moved_points
            .iter()
            .fold(Vector::new(0.0, 0.0, 0.0), |a, p| a + p.to_vector())
            / 3.0,
    );
    let radius = centre.distance(moved_points[0]);
    let reframed = ogeom_math::Circle::new(
        Frame::new(centre, circle.frame().z(), circle.frame().x(), tol)?,
        radius,
        tol,
    )?;
    let moved: Curve = ogeom_geom::CircleCurve::new(reframed).into();
    Ok(Some(make_edge(model, moved, range, tol)?.shape))
}

/// Whether two seats, each a unit normal and the amount it moves, meet as
/// a fit's nearly tangent supports do: normals pointing the same way within
/// the turn at which a tangent chain stops, and the same amount. Normals
/// turned against each other (a knife edge closing to nothing) are no such
/// meeting: their mean points anywhere.
fn near_tangent((a, wa): (Vector, f64), (b, wb): (Vector, f64), tol: Tolerances) -> bool {
    a.dot(b) > 0.0
        && a.cross(b).magnitude() <= ogeom_fillet::TANGENT_CHAIN_ANGLE.sin()
        && (wa - wb).abs() <= tol.confusion()
}

/// The farthest a nearly tangent rebuild may leave the moved supports from
/// what it builds, as a share of the amount moved: past it the meeting is
/// not the near tangency a fit leaves, and the rebuild refuses rather than
/// widen tolerances to cover it.
const NEAR_TANGENT_SHARE: f64 = 1e-3;

#[cfg(feature = "test-hooks")]
thread_local! {
    /// How many corners this thread's rebuilds moved along two nearly
    /// tangent seats' mean normal.
    static NEAR_TANGENT_CORNERS: core::cell::Cell<usize> = const { core::cell::Cell::new(0) };
}

/// `f` run, with how many corners its rebuilds moved along two nearly
/// tangent seats' mean normal.
#[cfg(feature = "test-hooks")]
pub(crate) fn counting_near_tangent_corners<T>(f: impl FnOnce() -> T) -> (T, usize) {
    struct Restore(usize);
    impl Drop for Restore {
        fn drop(&mut self) {
            NEAR_TANGENT_CORNERS.with(|count| count.set(self.0));
        }
    }
    let _restore = Restore(NEAR_TANGENT_CORNERS.with(|count| count.replace(0)));
    let out = f();
    (out, NEAR_TANGENT_CORNERS.with(core::cell::Cell::get))
}

/// How far `at` stands off a moved support. An analytic support's distance
/// is its own; a projection is clamped to the surface's parameter window
/// and measures the window's edge where the point lies past it.
fn support_distance(
    prepared: &[Prepared],
    fi: usize,
    at: Point,
    tol: Tolerances,
) -> OgeomResult<f64> {
    surface_distance(&prepared[fi].surface, at, tol)
}

/// How far `at` stands off `surface`: exact on an elementary surface, and
/// on any other the distance to the foot a projection finds, a point of
/// the surface, so never less than the true distance.
fn surface_distance(surface: &SurfaceGeometry, at: Point, tol: Tolerances) -> OgeomResult<f64> {
    Ok(match surface {
        SurfaceGeometry::Plane(s) => s.plane().distance_to(at),
        SurfaceGeometry::Cylinder(s) => s.cylinder().distance_to(at),
        SurfaceGeometry::Cone(s) => s.cone().distance_to(at),
        SurfaceGeometry::Sphere(s) => s.sphere().distance_to(at),
        SurfaceGeometry::Torus(s) => s.torus().distance_to(at),
        other => ogeom_algo::project_on_surface(other, at, 32, tol)?.distance,
    })
}

/// A vertex on two seats whose normals there agree within a tangent
/// chain's turn and whose amounts agree, moved along their mean normal,
/// with the farthest the moved seats stand off it. `None` for any other
/// corner.
fn near_tangent_corner(
    prepared: &[Prepared],
    kept: &[usize],
    normals: &[Vector],
    amounts: &[f64],
    at: Point,
    tol: Tolerances,
) -> OgeomResult<Option<(Point, f64)>> {
    let (&[a, b], &[wa, wb]) = (normals, amounts) else {
        return Ok(None);
    };
    if !near_tangent((a, wa), (b, wb), tol) {
        return Ok(None);
    }
    let mean = a + b;
    let m = mean.magnitude();
    if m <= tol.confusion() {
        return Ok(None);
    }
    let moved = at + mean * (wa / m);
    let mut slack = 0.0_f64;
    for fi in kept {
        slack = slack.max(support_distance(prepared, *fi, moved, tol)?);
    }
    if slack > wa.abs() * NEAR_TANGENT_SHARE {
        return Ok(None);
    }
    Ok(Some((moved, slack)))
}

/// An open edge between two faces whose normals agree within a tangent
/// chain's turn all along it and whose amounts agree, moved point by point
/// along their mean normal and fitted, its ends on the re-solved vertices.
/// The edge and its vertices own how far the moved supports stand off the
/// fit, bounded over the whole fit, not only at samples. `None` for any
/// other edge, and for one whose fit misses its target or cannot be shown
/// to stand within the old edge's own standoff and the share of the move a
/// nearly tangent rebuild is held to.
#[allow(clippy::too_many_arguments, reason = "the rebuild's shared state")]
fn near_tangent_edge(
    model: &mut Model,
    edge: &Shape,
    forward: &Shape,
    (curve, range): (&Curve, (f64, f64)),
    (fa, fb): (usize, usize),
    prepared: &[Prepared],
    constraint: &Displacement<'_>,
    new_vertices: &FastMap<TShapeId, (Shape, Point)>,
    tol: Tolerances,
) -> OgeomResult<Option<Shape>> {
    const SAMPLES: u32 = 128;
    let Some((sv, ev)) = edge_vertices(model, forward)? else {
        return Ok(None);
    };
    if sv.node() == ev.node() {
        return Ok(None);
    }
    let (Some((v_from, p_from)), Some((v_to, p_to))) = (
        new_vertices.get(&sv.node()).cloned(),
        new_vertices.get(&ev.node()).cloned(),
    ) else {
        return Ok(None);
    };
    let Some(data) = model.node(edge).and_then(|n| n.data().as_edge()) else {
        return Ok(None);
    };
    let reach = (tol.confusion() * 100.0).max(data.tolerance.get());
    let mut old_surfaces = Vec::with_capacity(2);
    for fi in [fa, fb] {
        let Some(id) = model
            .node(&prepared[fi].shape)
            .and_then(|n| n.data().as_face())
            .map(|f| f.surface)
        else {
            return Ok(None);
        };
        let Some(surface) = model.geometry().surface(id) else {
            return Ok(None);
        };
        old_surfaces.push(surface.clone());
    }
    let mut standoff = 0.0_f64;
    let mut points = Vec::with_capacity(SAMPLES as usize + 1);
    let mut amount = 0.0_f64;
    for i in 0..=SAMPLES {
        let t = (range.1 - range.0).mul_add(f64::from(i) / f64::from(SAMPLES), range.0);
        let p = curve.point_at(t, tol)?;
        for surface in &old_surfaces {
            let Ok(d) = surface_distance(surface, p, tol) else {
                return Ok(None);
            };
            standoff = standoff.max(d);
        }
        let (Some((a, wa)), Some((b, wb))) = (
            constraint(model, fa, p, reach)?,
            constraint(model, fb, p, reach)?,
        ) else {
            return Ok(None);
        };
        if !near_tangent((a, wa), (b, wb), tol) {
            return Ok(None);
        }
        let mean = a + b;
        let m = mean.magnitude();
        if m <= tol.confusion() {
            return Ok(None);
        }
        amount = wa;
        points.push(p + mean * (wa / m));
    }
    // The re-solved corners at the ends hold every seat there, a third face
    // too, and two nearly tangent supports fix a point only along their
    // normal: across it the corner and the moved end part by far more than
    // either stands off the supports. The samples are carried onto the
    // corners by a shift running evenly from one end's part to the other's,
    // and how far that leaves the edge off the supports is measured below.
    let (Some(&first), Some(&last)) = (points.first(), points.last()) else {
        return Ok(None);
    };
    let (start_shift, end_shift) = (p_from - first, p_to - last);
    let count = points.len() - 1;
    for (i, point) in points.iter_mut().enumerate() {
        #[allow(clippy::cast_precision_loss, reason = "a few dozen samples")]
        let f = i as f64 / count as f64;
        *point = *point + start_shift * (1.0 - f) + end_shift * f;
    }
    // A shift is straight and the edge is not: carried along a curved
    // meeting it leaves the samples off the supports by the shift's sag.
    // Each sample between the corners is set back halfway between its feet
    // on the two moved supports, as near both as two nearly tangent
    // surfaces let a point be.
    for point in points.iter_mut().take(count).skip(1) {
        let (Ok(a), Ok(b)) = (
            ogeom_algo::project_on_surface(&prepared[fa].surface, *point, 32, tol),
            ogeom_algo::project_on_surface(&prepared[fb].surface, *point, 32, tol),
        ) else {
            return Ok(None);
        };
        *point = a.point + (b.point - a.point) * 0.5;
    }
    let fitted = ogeom_geom::fit::fit_points(&points, 3, support_fit_target(tol) * 0.1, tol)?;
    if !fitted.met {
        return Ok(None);
    }
    // The old edge stood off its faces by what a fit leaves (a fitted round
    // meets its walls only to its fit), and the move along the normal
    // carries that standoff over: it is the part's, not the move's, and only
    // what the move adds past it is held to the share. The standoff is
    // measured at the samples and owned only up to a fitted support's
    // target; a stored tolerance, which only ever widens, is not read.
    let mut limit = amount
        .abs()
        .mul_add(NEAR_TANGENT_SHARE, standoff.min(support_fit_target(tol)));
    // The ends are the re-solved corners, which own how far they stand off
    // the moved supports in their own tolerance, and near them the edge
    // stands off as far. The edge as a whole may stand off as far as either
    // corner does, where that corner's tolerance owns it: never looser than
    // a vertex it ends at already is.
    for (v, p) in [(&v_from, p_from), (&v_to, p_to)] {
        let owned = model
            .node(v)
            .and_then(|n| n.data().as_vertex())
            .map_or(0.0, |d| d.tolerance.get());
        let mut off = 0.0_f64;
        for fi in [fa, fb] {
            let Ok(d) = support_distance(prepared, fi, p, tol) else {
                return Ok(None);
            };
            off = off.max(d);
        }
        if off <= owned {
            limit = limit.max(off);
        }
    }
    let moved_supports = [&prepared[fa].surface, &prepared[fb].surface];
    let Some(slop) = standoff_bound(&fitted.curve, &moved_supports, limit, tol) else {
        // The moved supports' own intersection is asked instead, and
        // refuses by name where they meet along nothing.
        return Ok(None);
    };
    let moved: Curve = fitted.curve.into();
    let (t0, t1) = moved.domain();
    let gap = moved
        .point_at(t0, tol)?
        .distance(p_from)
        .max(moved.point_at(t1, tol)?.distance(p_to));
    let miss = gap.max(slop);
    if miss > limit {
        return Ok(None);
    }
    if miss > tol.confusion() {
        for v in [&v_from, &v_to] {
            model.widen(v, ogeom_core::Tolerance::new_in(miss * 2.0, tol)?)?;
        }
    }
    let built = make_edge_between(model, moved, (t0, t1), &v_from, &v_to, tol)?.shape;
    if slop > tol.confusion() {
        model.widen(&built, ogeom_core::Tolerance::new_in(slop, tol)?)?;
    }
    Ok(Some(built))
}

/// The control points of a polynomial B-spline's derivative, and its
/// knots: the differences of `points` over the knot spans they bridge.
/// A span with no length bridges no basis function and adds nothing.
fn differenced(points: &[Vector], knots: &[f64], degree: usize) -> (Vec<Vector>, Vec<f64>) {
    if degree == 0 || points.len() < 2 {
        return (Vec::new(), Vec::new());
    }
    #[allow(clippy::cast_precision_loss, reason = "a spline's degree")]
    let scale = degree as f64;
    let control = points
        .windows(2)
        .enumerate()
        .map(|(i, pair)| {
            let span = knots[i + degree + 1] - knots[i + 1];
            if span > 0.0 {
                (pair[1] - pair[0]) * (scale / span)
            } else {
                Vector::splat(0.0)
            }
        })
        .collect();
    (control, knots[1..knots.len() - 1].to_vec())
}

/// The longest of `points`: by the convex hull, a bound on the B-spline
/// they control over its whole domain.
fn longest(points: &[Vector]) -> f64 {
    points.iter().map(|v| v.magnitude()).fold(0.0, f64::max)
}

/// The knots strictly inside the domain repeated at least `degree` times:
/// the creases. A B-spline of degree `p` is `C^(p - m)` across a knot
/// repeated `m` times, so across a crease its first derivative may jump,
/// and a bound on its second derivative holds only within the spans either
/// side; across any other knot its first derivative is continuous.
fn creases(knots: &[f64], degree: usize) -> Vec<f64> {
    let (Some(&first), Some(&last)) = (knots.first(), knots.last()) else {
        return Vec::new();
    };
    let mut found = Vec::new();
    let mut run = 0;
    let mut at = f64::NAN;
    for &k in knots {
        if k <= first || k >= last {
            continue;
        }
        run = if k == at { run + 1 } else { 1 };
        at = k;
        if run == degree.max(1) {
            found.push(k);
        }
    }
    found
}

/// Whether a crease lies strictly between `a` and `b`.
fn crosses(creases: &[f64], a: f64, b: f64) -> bool {
    let (low, high) = if a <= b { (a, b) } else { (b, a) };
    creases.iter().any(|&c| low < c && c < high)
}

/// Bounds on a polynomial B-spline surface's second derivatives over its
/// whole domain, `(uu, uv, vv)`, from the control nets of its derivatives.
fn second_derivative_bounds(b: &ogeom_geom::BSplineSurface) -> (f64, f64, f64) {
    let grid = b.grid();
    let (nu, nv) = (grid.u_count(), grid.v_count());
    let at = |i: usize, j: usize| {
        grid.get(i, j)
            .map_or_else(|| Vector::splat(0.0), |w| w.scaled - Point::ORIGIN)
    };
    let (pu, pv) = (b.u_knots().degree(), b.v_knots().degree());
    let (ku, kv) = (b.u_knots().knots(), b.v_knots().knots());
    let (mut uu, mut uv, mut vv) = (0.0_f64, 0.0_f64, 0.0_f64);
    for j in 0..nv {
        let column: Vec<Vector> = (0..nu).map(|i| at(i, j)).collect();
        let (du, du_knots) = differenced(&column, ku, pu);
        let (duu, _) = differenced(&du, &du_knots, pu.saturating_sub(1));
        uu = uu.max(longest(&duu));
    }
    for i in 0..nu {
        let row: Vec<Vector> = (0..nv).map(|j| at(i, j)).collect();
        let (dv, dv_knots) = differenced(&row, kv, pv);
        let (dvv, _) = differenced(&dv, &dv_knots, pv.saturating_sub(1));
        vv = vv.max(longest(&dvv));
    }
    // The mixed derivative's net: the `v` differences of the `u` one's.
    let du_rows: Vec<Vec<Vector>> = (0..nv)
        .map(|j| differenced(&(0..nu).map(|i| at(i, j)).collect::<Vec<_>>(), ku, pu).0)
        .collect();
    for i in 0..nu.saturating_sub(1) {
        let row: Vec<Vector> = du_rows.iter().map(|column| column[i]).collect();
        uv = uv.max(longest(&differenced(&row, kv, pv).0));
    }
    (uu, uv, vv)
}

/// One sample of a fitted edge: its parameter, its point, and for each
/// support how far it stands off it, with the support parameters of the
/// surface point that distance is measured to where the support is a
/// spline.
#[derive(Clone)]
struct Sample {
    t: f64,
    off: Vec<(f64, Option<(f64, f64)>)>,
}

/// An upper bound on how far a polynomial `curve` stands off any of
/// `surfaces` anywhere over its domain, where that bound is at most
/// `limit`; `None` where none within it is found, or a support is not a
/// plane, a cylinder, a sphere or a polynomial spline.
///
/// Between two samples `h` apart a smooth function exceeds the larger of
/// its two ends by at most `h * h / 8` times a bound on its second
/// derivative. The distance to a plane is linear in the point, and to a
/// cylinder or a sphere it is the distance to an axis or a centre less the
/// radius, whose second derivative along the curve is at most the curve's
/// own plus its speed squared over that distance; the curve's speed and
/// second derivative are bounded by the control points of its derivatives.
/// A spline support is measured to the surface at parameters running
/// straight between the two samples' feet: a point of the surface, so
/// never nearer than the surface is, and the second derivative of the gap
/// to it is bounded by the curve's and the surface's second derivatives.
/// Where that does not hold (feet either side of a closed spline's seam, a
/// curve that may reach an axis), the distance growing no faster than the
/// curve moves bounds it instead, and the smaller bound is taken.
/// Intervals are halved until that excess is within a hundredth of `limit`;
/// an end past `limit`, or an interval halved 24 times, has no bound, and
/// neither has one where a point or a foot cannot be evaluated. A curve is
/// sampled at its creases, and between two feet either side of a spline's
/// crease only the speed bounds the gap.
fn standoff_bound(
    curve: &ogeom_geom::BSplineCurve,
    surfaces: &[&SurfaceGeometry],
    limit: f64,
    tol: Tolerances,
) -> Option<f64> {
    bounded_standoff(curve, surfaces, limit, tol).ok().flatten()
}

/// [`standoff_bound`], with an evaluation's error as it stands.
fn bounded_standoff(
    curve: &ogeom_geom::BSplineCurve,
    surfaces: &[&SurfaceGeometry],
    limit: f64,
    tol: Tolerances,
) -> OgeomResult<Option<f64>> {
    const START: u32 = 64;
    const DEPTH: u32 = 24;
    if curve.is_rational() {
        return Ok(None);
    }
    enum Bend {
        Flat,
        Round(f64),
        /// A spline's second derivative bounds, its window, and the
        /// creases along each direction.
        Spline((f64, f64, f64), (f64, f64), (Vec<f64>, Vec<f64>)),
    }
    let mut bends = Vec::with_capacity(surfaces.len());
    for surface in surfaces {
        bends.push(match surface {
            SurfaceGeometry::Plane(_) => Bend::Flat,
            SurfaceGeometry::Cylinder(c) => Bend::Round(c.cylinder().radius()),
            SurfaceGeometry::Sphere(c) => Bend::Round(c.sphere().radius()),
            SurfaceGeometry::BSpline(b) if !b.is_rational() => {
                let (u, v) = (b.u_knots(), b.v_knots());
                let ((u0, u1), (v0, v1)) = ogeom_geom::Surface::domain(b);
                Bend::Spline(
                    second_derivative_bounds(b),
                    (u1 - u0, v1 - v0),
                    (
                        creases(u.knots(), u.degree()),
                        creases(v.knots(), v.degree()),
                    ),
                )
            }
            _ => return Ok(None),
        });
    }
    let degree = curve.degree();
    let knots = curve.knots().knots();
    // A curve broken at a knot has no speed to bound it by. One creased at
    // a knot is sampled there, so no interval runs across the crease.
    if !creases(knots, degree + 1).is_empty() {
        return Ok(None);
    }
    let curve_creases = creases(knots, degree);
    let control: Vec<Vector> = curve
        .control_points()
        .iter()
        .map(|w| w.scaled - Point::ORIGIN)
        .collect();
    let (first, first_knots) = differenced(&control, knots, degree);
    let (second, _) = differenced(&first, &first_knots, degree.saturating_sub(1));
    let (speed, bend) = (longest(&first), longest(&second));

    let sample = |t: f64, near: Option<&Sample>| -> OgeomResult<Sample> {
        let p = curve.point_at(t, tol)?;
        let mut off = Vec::with_capacity(surfaces.len());
        for (k, surface) in surfaces.iter().enumerate() {
            off.push(match surface {
                SurfaceGeometry::BSpline(b) => {
                    // The whole patch is searched, and a neighbour's foot
                    // seeds a second search where there is one: a closed
                    // band's far side can hold either. Both are points of
                    // the surface, and the nearer is kept.
                    let whole = ogeom_algo::project_on_surface(surface, p, 32, tol)?;
                    let found = match near.and_then(|n| n.off[k].1) {
                        Some(guess) => {
                            let seeded =
                                ogeom_algo::project_on_surface_from(surface, p, guess, tol)?;
                            if seeded.distance < whole.distance {
                                seeded
                            } else {
                                whole
                            }
                        }
                        None => whole,
                    };
                    let (u, v) = found.parameters;
                    let foot = ogeom_geom::Surface::point_at(b, u, v, tol)?;
                    (p.distance(foot), Some((u, v)))
                }
                other => (surface_distance(other, p, tol)?, None),
            });
        }
        Ok(Sample { t, off })
    };
    // How far past the larger end the gap to support `k` may rise between
    // `a` and `b`; infinite where no bound holds over the interval.
    let excess = |a: &Sample, b: &Sample, k: usize| -> f64 {
        let h = b.t - a.t;
        let (da, db) = (a.off[k].0, b.off[k].0);
        // Distance to any surface grows no faster than the curve moves:
        // past the larger end by at most what the tent of slopes `speed`
        // from both ends rises to, which holds where the bend below does not.
        let tent = (speed.mul_add(h, da + db) * 0.5 - da.max(db)).max(0.0);
        let second = match &bends[k] {
            Bend::Flat => bend,
            Bend::Round(radius) => {
                // The distance to the axis or centre, at least the radius
                // less the gap at either end less what the curve travels.
                let reach = radius - da.max(db) - speed * h * 0.5;
                if reach <= 0.0 {
                    return tent;
                }
                speed.mul_add(speed / reach, bend)
            }
            Bend::Spline((uu, uv, vv), (width, height), (along_u, along_v)) => {
                let (Some((ua, va)), Some((ub, vb))) = (a.off[k].1, b.off[k].1) else {
                    return tent;
                };
                let (du, dv) = (ub - ua, vb - va);
                // Feet across a closed spline's seam lie a whole window
                // apart: no straight run of parameters joins them.
                if du.abs() * 2.0 > *width || dv.abs() * 2.0 > *height {
                    return tent;
                }
                // Across a crease the surface folds, and only the speed
                // bounds the gap.
                if crosses(along_u, ua, ub) || crosses(along_v, va, vb) {
                    return tent;
                }
                let (a, b) = (du / h, dv / h);
                bend + a * a * uu + 2.0 * (a * b).abs() * uv + b * b * vv
            }
        };
        (h * h * 0.125 * second).min(tent)
    };

    let (start, end) = curve.domain();
    let mut at: Vec<f64> = (0..=START)
        .map(|i| (end - start).mul_add(f64::from(i) / f64::from(START), start))
        .chain(curve_creases)
        .collect();
    at.sort_by(f64::total_cmp);
    at.dedup();
    let mut samples: Vec<Sample> = Vec::with_capacity(at.len());
    for t in at {
        let next = sample(t, samples.last())?;
        samples.push(next);
    }
    let mut pending: Vec<(Sample, Sample, u32)> = samples
        .windows(2)
        .map(|pair| (pair[0].clone(), pair[1].clone(), 0))
        .collect();
    let fine = limit * 0.01;
    let mut bound = 0.0_f64;
    while let Some((a, b, depth)) = pending.pop() {
        let mut worst = 0.0_f64;
        let mut rise = 0.0_f64;
        for k in 0..surfaces.len() {
            let ends = a.off[k].0.max(b.off[k].0);
            if ends > limit {
                return Ok(None);
            }
            let e = excess(&a, &b, k);
            rise = rise.max(e);
            worst = worst.max(ends + e);
        }
        if rise <= fine && worst <= limit {
            bound = bound.max(worst);
            continue;
        }
        if depth == DEPTH {
            return Ok(None);
        }
        let mid = sample((a.t + b.t) * 0.5, Some(&a))?;
        pending.push((a, mid.clone(), depth + 1));
        pending.push((mid, b, depth + 1));
    }
    Ok(Some(bound))
}

/// An edge between two moved supports solved point by point between its
/// re-solved ends, where the marched meeting of the supports does not run
/// between them: two faces that close to tangent along the edge meet the
/// moved ones in branches that cross there, and the march stops at the
/// crossing.
///
/// Each sample of the old edge, carried by a shift running evenly from one
/// end's move to the other's, is polished by Newton onto both moved
/// supports within the plane across the old edge there. Each Newton starts
/// from the point solved before it, moved as the carried samples move, so
/// the points follow one branch of the meeting from the first end; where
/// the branches cross, a start from the carried sample alone may settle on
/// the other one. A point that steps back along the old edge, or lands
/// further from its neighbour than twice the carried samples' spacing, has
/// left the branch. The polished points are fitted, and the fit is kept
/// only where it stands off both supports, and off the ends, within the
/// supports' own fit target and the share of the thinner move a nearly
/// tangent meeting is allowed. `None` where any sample does not settle,
/// leaves the branch, or the fit stands off further.
fn solved_edge(
    prepared: &[Prepared],
    (curve, range): (&Curve, (f64, f64)),
    (fa, fb): (usize, usize),
    (p_from, p_to): (Point, Point),
    tol: Tolerances,
) -> OgeomResult<Option<(Curve, f64)>> {
    const SAMPLES: u32 = 32;
    const STEPS: usize = 16;
    let (start, end) = (curve.point_at(range.0, tol)?, curve.point_at(range.1, tol)?);
    let (start_shift, end_shift) = (p_from - start, p_to - end);
    // The signed distance off a moved support and its unit normal there.
    use ogeom_geom::Surface as _;
    let reading = |fi: usize, q: Point| -> OgeomResult<Option<(f64, Vector)>> {
        let surface = &prepared[fi].surface;
        let found = ogeom_algo::project_on_surface(surface, q, 32, tol)?;
        let (u, v) = found.parameters;
        let (du, dv) = surface.d1_at(u, v, tol)?;
        let n = du.cross(dv);
        let m = n.magnitude();
        if m <= tol.confusion() {
            return Ok(None);
        }
        let n = n / m;
        Ok(Some(((q - surface.point_at(u, v, tol)?).dot(n), n)))
    };
    // Whether `q` follows `last` along the branch: ahead along the old
    // edge, and no further than twice the carried samples' step.
    let follows = |last: Point, q: Point, step: Vector, along: Vector| {
        let moved = q - last;
        moved.dot(along) > 0.0 && moved.magnitude() <= step.magnitude() * 2.0
    };
    let mut points = Vec::with_capacity(SAMPLES as usize + 1);
    points.push(p_from);
    let mut last_seed = p_from;
    for i in 1..SAMPLES {
        let f = f64::from(i) / f64::from(SAMPLES);
        let t = (range.1 - range.0).mul_add(f, range.0);
        let across = curve.d1_at(t, tol)?;
        let m = across.magnitude();
        if m <= tol.confusion() {
            return Ok(None);
        }
        let across = across / m;
        let seed = curve.point_at(t, tol)? + start_shift * (1.0 - f) + end_shift * f;
        let last = points[points.len() - 1];
        let step = seed - last_seed;
        last_seed = seed;
        let mut q = last + step;
        let mut settled = false;
        for _ in 0..STEPS {
            let (Some((ra, na)), Some((rb, nb))) = (reading(fa, q)?, reading(fb, q)?) else {
                return Ok(None);
            };
            let off = (q - seed).dot(across);
            if ra.abs().max(rb.abs()).max(off.abs()) <= tol.confusion() * 0.1 {
                settled = true;
                break;
            }
            let Ok(newton) = solve_corner(&[na, nb, across], &[-ra, -rb, -off], tol) else {
                return Ok(None);
            };
            q += newton;
        }
        if !settled || !follows(last, q, step, across) {
            return Ok(None);
        }
        points.push(q);
    }
    let last = points[points.len() - 1];
    if !follows(last, p_to, p_to - last_seed, curve.d1_at(range.1, tol)?) {
        return Ok(None);
    }
    points.push(p_to);
    let thinner = prepared[fa].amount.abs().min(prepared[fb].amount.abs());
    let target = support_fit_target(tol).min(thinner * NEAR_TANGENT_SHARE);
    let fitted = ogeom_geom::fit::fit_points(&points, 3, target * 0.1, tol)?;
    let moved: Curve = fitted.curve.into();
    let (t0, t1) = moved.domain();
    let mut slop = fitted.error;
    for i in 0..=2 * SAMPLES {
        let t = (t1 - t0).mul_add(f64::from(i) / f64::from(2 * SAMPLES), t0);
        let p = moved.point_at(t, tol)?;
        for fi in [fa, fb] {
            slop = slop.max(fitted.error + support_distance(prepared, fi, p, tol)?);
        }
    }
    let gap = moved
        .point_at(t0, tol)?
        .distance(p_from)
        .max(moved.point_at(t1, tol)?.distance(p_to));
    let miss = gap.max(slop);
    if miss > target {
        return Ok(None);
    }
    Ok(Some((moved, miss)))
}

/// Refuse a re-solved corner that does not lie on every moved support it
/// sits on: a plane moved clear of the drum it was tangent to meets it
/// nowhere, and the solve stops on neither. Within the supports' own
/// stated accuracy, as the hinge test allows a fitted support.
fn corner_met(
    prepared: &[Prepared],
    seats: &[usize],
    at: Point,
    tol: Tolerances,
) -> OgeomResult<()> {
    for fi in seats {
        let off = support_distance(prepared, *fi, at, tol)?;
        if off > support_fit_target(tol) {
            ogeom_bail!(
                Construction,
                "the moved faces no longer meet at a corner they shared; the \
                 edit pulls them apart there"
            );
        }
    }
    Ok(())
}

/// The displacement that puts a point back on every moved plane: solve
/// `x · nᵢ = wᵢ` for the corner's normals, exactly for three, in the least
/// squares sense beyond.
fn solve_corner(normals: &[Vector], amounts: &[f64], tol: Tolerances) -> OgeomResult<Vector> {
    // Normal equations: (NᵀN) x = Nᵀw, 3×3 whatever the seat count.
    let mut a = [[0.0_f64; 3]; 3];
    let mut b = [0.0_f64; 3];
    for (n, w) in normals.iter().zip(amounts) {
        let row = [n.x, n.y, n.z];
        for i in 0..3 {
            for j in 0..3 {
                a[i][j] += row[i] * row[j];
            }
            b[i] += row[i] * w;
        }
    }
    // For an edge between two planes the system is rank two; regularize
    // along the null direction (the edge itself), where the displacement is
    // rightly zero.
    if normals.len() == 2 {
        let along = normals[0].cross(normals[1]);
        let m = along.magnitude();
        if m <= tol.angular() {
            ogeom_bail!(Construction, "an edge between parallel faces has no corner");
        }
        let d = along / m;
        let row = [d.x, d.y, d.z];
        for i in 0..3 {
            for j in 0..3 {
                a[i][j] += row[i] * row[j];
            }
        }
    }
    let det = a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1])
        - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
        + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0]);
    if det.abs() <= tol.angular() * tol.angular() {
        ogeom_bail!(
            Construction,
            "a corner's faces are too nearly parallel to re-solve"
        );
    }
    let inv = |r: usize, c: usize| -> f64 {
        let (r1, r2) = ((r + 1) % 3, (r + 2) % 3);
        let (c1, c2) = ((c + 1) % 3, (c + 2) % 3);
        (a[c1][r1] * a[c2][r2] - a[c1][r2] * a[c2][r1]) / det
    };
    let mut x = [0.0_f64; 3];
    for (i, xi) in x.iter_mut().enumerate() {
        for (j, bj) in b.iter().enumerate() {
            *xi += inv(i, j) * bj;
        }
    }
    Ok(Vector::new(x[0], x[1], x[2]))
}

/// The edges of `body` between two faces neither of which is `held`, that
/// are convex (`convex` true) or concave: where the walls, grown toward
/// that side, round about the old edge. An edge is convex where the face
/// across it falls away below its neighbour's outward normal.
fn growing_edges(
    model: &Model,
    body: &Shape,
    held: &[TShapeId],
    convex: bool,
    tol: Tolerances,
) -> OgeomResult<Vec<Shape>> {
    use ogeom_geom::{Curve3d as _, Surface as _};
    // Which faces hold each edge, gathered in one walk over the faces, in
    // the faces' order: asking per edge walked every face each time.
    let mut holders: ogeom_core::FastMap<TShapeId, Vec<(Shape, Shape)>> =
        ogeom_core::FastMap::default();
    for face in ogeom_topo::explore(model, body, ogeom_topo::Filter::OfType(ShapeType::Face))? {
        for e in ogeom_topo::explore(model, &face, ogeom_topo::Filter::OfType(ShapeType::Edge))? {
            holders.entry(e.node()).or_default().push((e, face.clone()));
        }
    }
    let mut out = Vec::new();
    for edge in ogeom_topo::explore_unique(model, body, ShapeType::Edge)? {
        let mut faces: Vec<Shape> = Vec::new();
        for (e, face) in holders.get(&edge.node()).map_or(&[][..], Vec::as_slice) {
            if e.is_same(&edge) && !faces.iter().any(|f| f.is_same(face)) {
                faces.push(face.clone());
            }
        }
        let mut distinct: Vec<Shape> = Vec::new();
        for f in faces {
            if !distinct.iter().any(|d| d.node() == f.node()) {
                distinct.push(f);
            }
        }
        let [f1, f2] = distinct.as_slice() else {
            continue;
        };
        if held.contains(&f1.node()) || held.contains(&f2.node()) {
            continue;
        }
        let Some(data) = model.node(&edge).and_then(|n| n.data().as_edge()) else {
            continue;
        };
        let Some(ogeom_topo::EdgeRepr::Curve3d { curve, range, .. }) = data.curve3d() else {
            continue;
        };
        let Some(geometry) = model.geometry().curve(*curve) else {
            continue;
        };
        let p = edge
            .transform(model.datums())?
            .apply(geometry.point_at(f64::midpoint(range.0, range.1), tol)?);
        // The first face's outward normal at the edge.
        let Some(NodeData::Face(face_data)) = model.node(f1).map(ogeom_topo::TShape::data) else {
            continue;
        };
        let Some(surface) = model.geometry().surface(face_data.surface) else {
            continue;
        };
        use ogeom_geom::Transformable as _;
        let placed = surface
            .clone()
            .transformed(&f1.transform(model.datums())?, tol)?;
        let (u, v) = ogeom_algo::project_on_surface(&placed, p, 16, tol)?.parameters;
        let mut n1 = placed.normal_at(u, v, tol)?.vector();
        if f1.orientation() == Orientation::Reversed {
            n1 = -n1;
        }
        // Faces meeting tangentially need no round: the moved faces still
        // meet there without a gap.
        if let Some(NodeData::Face(other)) = model.node(f2).map(ogeom_topo::TShape::data)
            && let Some(surface) = model.geometry().surface(other.surface)
        {
            let placed = surface
                .clone()
                .transformed(&f2.transform(model.datums())?, tol)?;
            let (u, v) = ogeom_algo::project_on_surface(&placed, p, 16, tol)?.parameters;
            let mut n2 = placed.normal_at(u, v, tol)?.vector();
            if f2.orientation() == Orientation::Reversed {
                n2 = -n2;
            }
            if n1.angle(n2, tol)? <= ogeom_fillet::TANGENT_CHAIN_ANGLE {
                continue;
            }
        }
        // Which side of the first face's plane the other face lies: its
        // mesh point standing furthest off that plane says.
        let mesh = ogeom_mesh::triangulate_face(model, f2, ogeom_mesh::Deflection::default(), tol)?;
        let below = mesh
            .positions
            .iter()
            .map(|q| (*q - p).dot(n1))
            .max_by(|a, b| a.abs().total_cmp(&b.abs()))
            .unwrap_or(0.0);
        if (convex && below < -tol.confusion()) || (!convex && below > tol.confusion()) {
            out.push(edge);
        }
    }
    Ok(out)
}

#[cfg(test)]
mod near_tangent_tests {
    #![allow(clippy::unwrap_used, reason = "test code")]

    use super::*;

    const T: Tolerances = Tolerances::millimetres();

    /// A polynomial cubic through `points` as its control points, on a
    /// clamped uniform knot vector.
    fn cubic(points: Vec<Point>) -> ogeom_geom::BSplineCurve {
        let knots = ogeom_math::KnotVector::clamped_uniform(3, points.len()).unwrap();
        ogeom_geom::BSplineCurve::new(knots, points, T).unwrap()
    }

    /// `f` at `count` + 1 parameters evenly over `curve`'s domain, the
    /// largest.
    fn most(curve: &ogeom_geom::BSplineCurve, count: u32, f: impl Fn(Point) -> f64) -> f64 {
        let (t0, t1) = curve.domain();
        (0..=count)
            .map(|i| {
                f(curve
                    .point_at((t1 - t0).mul_add(f64::from(i) / f64::from(count), t0), T)
                    .unwrap())
            })
            .fold(0.0, f64::max)
    }

    /// A curve on a plane but for one bump, its whole span between two of
    /// the bound's first samples: every one of those reads the curve on the
    /// plane, and the bound still covers the bump, and no more than the
    /// hundredth of the limit it refines to.
    #[test]
    fn a_bump_between_samples_is_bounded() {
        const N: usize = 400;
        let height = 1e-3;
        #[allow(clippy::cast_precision_loss, reason = "a few hundred points")]
        let mut points: Vec<Point> = (0..N)
            .map(|i| Point::new(10.0 * i as f64 / (N - 1) as f64, 0.0, 0.0))
            .collect();
        // Its basis function spans knots 63/397 to 67/397, between the
        // samples at 10/64 and 11/64.
        points[66] = Point::new(points[66].x, 0.0, height);
        let curve = cubic(points);
        let plane: SurfaceGeometry = PlaneSurface::over(
            Plane::through(Point::ORIGIN, ogeom_math::Direction::Z),
            (-1.0, 11.0),
            (-1.0, 1.0),
        )
        .unwrap()
        .into();
        assert!(
            most(&curve, 64, |p| p.z.abs()) < 1e-15,
            "a sample reads the bump"
        );
        let bump = most(&curve, 100_000, |p| p.z.abs());
        assert!(bump > height * 0.5, "the bump stands {bump}");
        let limit = 2e-3;
        let bound = standoff_bound(&curve, &[&plane], limit, T).unwrap();
        assert!(bound >= bump, "bounded at {bound}, under the bump's {bump}");
        assert!(
            bound <= limit.mul_add(0.01, bump) + 1e-12,
            "bounded at {bound}, far over {bump}"
        );
    }

    /// A roof of two planes meeting along a ridge, a spline of degree one
    /// across it with a knot at the ridge, and a straight line under the
    /// ridge whose samples fall either side of it. The roof's control net
    /// has no second differences, but its ridge is a crease: the distance
    /// peaks under the ridge, between the samples, and the bound covers it.
    #[test]
    fn a_line_under_a_creased_spline_is_bounded_over_the_crease() {
        let grid = ogeom_math::ControlGrid::new(
            vec![
                Point::new(0.0, -1.0, 0.0),
                Point::new(0.0, 1.0, 0.0),
                Point::new(1.0, -1.0, 0.5),
                Point::new(1.0, 1.0, 0.5),
                Point::new(2.0, -1.0, 0.0),
                Point::new(2.0, 1.0, 0.0),
            ],
            3,
            2,
        )
        .unwrap();
        let roof: SurfaceGeometry = ogeom_geom::BSplineSurface::new(
            ogeom_math::KnotVector::clamped_uniform(1, 3).unwrap(),
            ogeom_math::KnotVector::clamped_uniform(1, 2).unwrap(),
            &grid,
            T,
        )
        .unwrap()
        .into();
        // Samples every 1/64 from x = 0.5 + 1/128: the ridge at x = 1 lies
        // halfway between two.
        let start = 0.5 + 1.0 / 128.0;
        let line = cubic(
            (0..4)
                .map(|i| Point::new(start + f64::from(i) / 3.0, 0.0, 0.25))
                .collect(),
        );
        // Under the roof the nearest point is on one of its two planes.
        let scale = 1.25_f64.sqrt();
        let under = |p: Point| {
            let left = (0.25 - 0.5 * p.x).abs() / scale;
            let right = (0.5f64.mul_add(p.x, 0.25) - 1.0).abs() / scale;
            left.min(right)
        };
        let peak = most(&line, 100_000, under);
        let bound = standoff_bound(&line, &[&roof], 1.0, T).unwrap();
        assert!(
            bound >= peak,
            "bounded at {bound}, under the ridge's {peak}"
        );
    }

    /// The unit normal at `degrees` from +z, turned about x.
    fn tilted(degrees: f64) -> Vector {
        let (s, c) = degrees.to_radians().sin_cos();
        Vector::new(0.0, s, c)
    }

    /// Normals half a degree apart, the same way up, meet nearly tangent;
    /// half a degree apart turned against each other (a knife edge) they
    /// do not, though the sine between them is as small; past a tangent
    /// chain's turn, or moved by different amounts, neither does.
    #[test]
    fn a_knife_edge_is_no_nearly_tangent_meeting() {
        let up = tilted(0.0);
        assert!(near_tangent((up, -1.0), (tilted(0.5), -1.0), T));
        assert!(!near_tangent((up, -1.0), (-tilted(0.5), -1.0), T));
        assert!(!near_tangent((up, -1.0), (tilted(2.0), -1.0), T));
        assert!(!near_tangent((up, -1.0), (tilted(0.5), -2.0), T));
    }
}
