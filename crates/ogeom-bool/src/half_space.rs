//! Half spaces bounded by curved faces, resolved into finite solids.
//!
//! A half space is one face and the side of it `make_half_space` was told
//! the material is on. The boolean acts on solids, so a half space is
//! resolved against the other operand into the finite solid that agrees
//! with it wherever the other operand reaches: the part of the material
//! side inside a box past the other operand's bound.
//!
//! A closed surface divides all of space. A drum, a cone, a ball or a
//! ring is resolved into its own primitive where the material is inside
//! it, and into a box with the primitive cut out where the material is
//! outside. The primitive's surface is the face's own, so the result is
//! exact on it. A drum is read as unbounded along its axis and a cone's
//! nappe as unbounded away from its apex, whatever heights their surfaces
//! declare.
//!
//! An open surface (a spline patch, an extrusion, a revolution, a trimmed
//! or offset surface of those) divides space only across its extent. It is
//! resolved into the prism the face sweeps travelling into the material,
//! which is the material side wherever each line along that direction
//! crosses the face once and the other operand lies within the face's
//! reach. Where either fails the half space is refused by name.

use ogeom_core::{OgeomResult, Tolerances, ogeom_bail};
use ogeom_geom::{Surface as _, SurfaceGeometry, Transformable as _};
use ogeom_math::{Direction, Frame, Point, Vector};
use ogeom_topo::{Model, Orientation, Shape, ShapeType};

/// The face bounding a half space, where `shape` is one: a solid of one
/// shell of one face, whose shell is open (the face does not close on
/// itself) or closes inside out (the material outside a ball or a ring).
/// A ball or ring the right way out is an ordinary solid.
pub(crate) fn half_space_face(
    model: &Model,
    shape: &Shape,
    tol: Tolerances,
) -> OgeomResult<Option<Shape>> {
    if model.kind_of(shape)? != ShapeType::Solid {
        return Ok(None);
    }
    let shells = ogeom_topo::explore_unique(model, shape, ShapeType::Shell)?;
    // One shell of one face: a shell of two faces or more is no half space,
    // and is not explored through.
    let [shell] = shells.as_slice() else {
        return Ok(None);
    };
    if model.node(shell).is_none_or(|n| {
        n.children()
            .iter()
            .any(|face| face.node() != n.children()[0].node())
    }) {
        return Ok(None);
    }
    let faces = ogeom_topo::explore_unique(model, shape, ShapeType::Face)?;
    if faces.len() != 1 {
        return Ok(None);
    }
    if !ogeom_algo::is_shell_closed(model, &shells[0])? {
        return Ok(Some(faces[0].clone()));
    }
    // Closed on itself: a half space only if it encloses the outside, which
    // a whole sphere or torus says by its orientation, and any other face by
    // the sign of its drawn volume.
    if let Some(inside_out) = whole_inside_out(model, &faces[0], tol)? {
        return Ok(inside_out.then(|| faces[0].clone()));
    }
    let coarse = ogeom_mesh::Deflection::default();
    let mesh = ogeom_mesh::triangulate(model, shape, coarse, tol)?;
    Ok((mesh.volume() < 0.0).then(|| faces[0].clone()))
}

/// Whether a face covering the whole of a sphere or a torus faces into
/// it: whether its drawn volume is negative, read from the surface. `None`
/// for any other face.
///
/// A sphere's parametric normal leads away from its centre at every point
/// where its frame is right-handed, and towards it at every point where
/// the frame is left-handed; a torus's leads the same way from its core
/// circle everywhere. So one point decides which way the surface faces.
/// The face's mesh winds with that normal, against it where the face is
/// reversed; a reflecting placement turns the normal and the points
/// together, and the mesh's winding with them, so the volume's sign does
/// not depend on the placement. The face covers its surface once, so its
/// volume is the enclosed one or its negative.
fn whole_inside_out(model: &Model, face: &Shape, tol: Tolerances) -> OgeomResult<Option<bool>> {
    let reversed = match face.orientation() {
        Orientation::Forward => false,
        Orientation::Reversed => true,
        Orientation::Internal | Orientation::External => return Ok(None),
    };
    let Some(data) = model.node(face).and_then(|n| n.data().as_face()) else {
        return Ok(None);
    };
    let Some(surface) = model.geometry().surface(data.surface) else {
        return Ok(None);
    };
    if !matches!(
        surface,
        SurfaceGeometry::Sphere(_) | SurfaceGeometry::Torus(_)
    ) || !ogeom_algo::covers_whole_surface(model, face)?
    {
        return Ok(None);
    }
    let (Ok(normal), Ok(at)) = (
        surface.normal_at(0.0, 0.0, tol),
        surface.point_at(0.0, 0.0, tol),
    ) else {
        return Ok(None);
    };
    let away = match surface {
        SurfaceGeometry::Sphere(s) => at - s.sphere().centre(),
        SurfaceGeometry::Torus(t) => {
            let ring = t.torus();
            let frame = ring.frame();
            let local = frame.to_local(at);
            let flat = Vector::new(local.x, local.y, 0.0);
            let reach = flat.magnitude();
            if reach == 0.0 {
                return Ok(None);
            }
            let core = flat * (ring.major_radius() / reach);
            world_vector(&frame, Vector::new(local.x, local.y, local.z) - core)
        }
        _ => return Ok(None),
    };
    let along = normal.vector().dot(away);
    if along == 0.0 || !along.is_finite() {
        return Ok(None);
    }
    Ok(Some((along < 0.0) != reversed))
}

/// The surface a face lies on, in world space, with trims and offsets of
/// the closed kinds seen through to the closed surface they are.
fn world_surface(model: &Model, face: &Shape, tol: Tolerances) -> OgeomResult<SurfaceGeometry> {
    let Some(data) = model.node(face).and_then(|n| n.data().as_face()) else {
        ogeom_bail!(Construction, "the half space's face holds no face data");
    };
    let Some(stored) = model.geometry().surface(data.surface) else {
        ogeom_bail!(Dangling, "face refers to a surface not in this model");
    };
    let placement = face.transform(model.datums())?;
    let placed = stored.transformed(&placement, tol)?;
    Ok(seen_through(&placed, tol).unwrap_or(placed))
}

/// A trimmed surface's basis, and an offset of an analytic surface as the
/// analytic surface it is where [`ogeom_geom::OffsetSurface::analytic`]
/// spells it, grown or shrunk the way its basis's normal leads. `None`
/// where there is nothing to see through.
fn seen_through(surface: &SurfaceGeometry, tol: Tolerances) -> Option<SurfaceGeometry> {
    match surface {
        SurfaceGeometry::Trimmed(t) => {
            Some(seen_through(t.basis(), tol).unwrap_or_else(|| t.basis().clone()))
        }
        SurfaceGeometry::Offset(o) => {
            let basis = seen_through(o.basis(), tol).unwrap_or_else(|| o.basis().clone());
            ogeom_geom::OffsetSurface::new(basis, o.distance())
                .ok()?
                .analytic(tol)
                .ok()
                .flatten()
        }
        _ => None,
    }
}

/// The other operand's bound in `frame`'s coordinates: its eight corners
/// carried over, low and high.
fn local_extent(frame: &Frame, bound: &ogeom_math::Aabb) -> Option<(Point, Point)> {
    let (lo, hi) = (bound.low()?, bound.high()?);
    let mut low = Point::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
    let mut high = Point::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
    for k in 0..8 {
        let corner = Point::new(
            if k & 1 == 0 { lo.x } else { hi.x },
            if k & 2 == 0 { lo.y } else { hi.y },
            if k & 4 == 0 { lo.z } else { hi.z },
        );
        let local = frame.to_local(corner);
        low = Point::new(low.x.min(local.x), low.y.min(local.y), low.z.min(local.z));
        high = Point::new(
            high.x.max(local.x),
            high.y.max(local.y),
            high.z.max(local.z),
        );
    }
    Some((low, high))
}

/// The least and greatest heights along `frame`'s `z` that a face on a
/// cone about that axis reaches, and the slack about them: its tolerances
/// and the rounding of carrying its edges into `frame`. `None` where the
/// face has no edge, or an edge of length has no curve in space.
///
/// A cone's height has no extreme on its surface but at its apex, so a
/// face's heights are its boundary's unless the apex lies inside it, and
/// then the face reaches both nappes, which its boundary does too. The
/// edges are carried into `frame` before they are bounded: a world box
/// turned into a tilted frame reaches past them.
fn face_heights(
    model: &Model,
    face: &Shape,
    frame: &Frame,
    tol: Tolerances,
) -> OgeomResult<Option<(f64, f64, f64)>> {
    use ogeom_geom::Curve;
    // The heights a stretch of an edge's curve reaches: a segment's are
    // its ends', rounding being monotone in the parameter, and any other
    // curve's are held by its whole bound.
    fn reach(curve: &Curve, range: (f64, f64), tol: Tolerances) -> OgeomResult<ogeom_math::Aabb> {
        use ogeom_geom::Curve3d as _;
        Ok(match curve {
            Curve::Line(_) => ogeom_math::Aabb::of_corners(
                curve.point_at(range.0, tol)?,
                curve.point_at(range.1, tol)?,
            ),
            Curve::Trimmed(t) => {
                let (a, b) = t.domain();
                let range = if t.is_reversed() {
                    (a + b - range.1, a + b - range.0)
                } else {
                    range
                };
                reach(t.basis(), range, tol)?
            }
            _ => ogeom_algo::curve_bounds(curve, tol)?,
        })
    }
    let into = ogeom_math::Transform::to_frame(frame);
    let mut low = f64::INFINITY;
    let mut high = f64::NEG_INFINITY;
    let mut loose = model
        .node(face)
        .and_then(|n| n.data().as_face())
        .map_or(0.0, |f| f.tolerance.get());
    let mut size = frame.origin().to_vector().magnitude();
    let edges = ogeom_topo::explore_unique(model, face, ShapeType::Edge)?;
    if edges.is_empty() {
        return Ok(None);
    }
    for edge in &edges {
        let Some(data) = model.node(edge).and_then(|n| n.data().as_edge()) else {
            return Ok(None);
        };
        loose = loose.max(data.tolerance.get());
        let placement = edge.transform(model.datums())?;
        let mut drawn = false;
        for repr in &data.representations {
            if let ogeom_topo::EdgeRepr::Curve3d {
                curve,
                range,
                location,
            } = repr
                && let Some(geometry) = model.geometry().curve(*curve)
            {
                let at = into * placement * location.composed(model.datums())?;
                let held = reach(&geometry.transformed(&at, tol)?, *range, tol)?;
                let (Some(lo), Some(hi)) = (held.low(), held.high()) else {
                    return Ok(None);
                };
                low = low.min(lo.z);
                high = high.max(hi.z);
                size = size
                    .max(lo.to_vector().magnitude())
                    .max(hi.to_vector().magnitude());
                drawn = true;
            }
        }
        if !drawn && !data.degenerate {
            return Ok(None);
        }
    }
    for vertex in ogeom_topo::explore_unique(model, face, ShapeType::Vertex)? {
        let Some(v) = model.node(&vertex).and_then(|n| n.data().as_vertex()) else {
            return Ok(None);
        };
        let at = frame.to_local(vertex.transform(model.datums())?.apply(v.point));
        low = low.min(at.z);
        high = high.max(at.z);
        loose = loose.max(v.tolerance.get());
        size = size.max(at.to_vector().magnitude());
    }
    if !(low.is_finite() && high.is_finite()) {
        return Ok(None);
    }
    Ok(Some((
        low,
        high,
        loose.mul_add(2.0, 64.0 * f64::EPSILON * size),
    )))
}

/// A box in `frame` from `low` to `high` in its coordinates.
fn framed_box(
    model: &mut Model,
    frame: &Frame,
    low: Point,
    high: Point,
    tol: Tolerances,
) -> OgeomResult<Shape> {
    // The box stands on the right-handed frame with `frame`'s `x` and `z`,
    // whose `y` runs against a left-handed frame's: its corner is then the
    // one at `frame`'s highest `y`.
    let start = match frame.handedness() {
        ogeom_math::Handedness::Right => low,
        ogeom_math::Handedness::Left => Point::new(low.x, high.y, low.z),
    };
    let corner = Frame::new(frame.to_world(start), frame.z(), frame.x(), tol)?;
    let size = (high.x - low.x, high.y - low.y, high.z - low.z);
    Ok(ogeom_algo::make_box(model, corner, size, tol)?.shape)
}

/// A vector in `frame`'s coordinates, in the world's.
fn world_vector(frame: &Frame, v: Vector) -> Vector {
    frame.x().vector() * v.x + frame.y().vector() * v.y + frame.z().vector() * v.z
}

/// `frame` moved along its own `z` to `height`.
fn raised(frame: &Frame, height: f64, tol: Tolerances) -> OgeomResult<Frame> {
    Frame::new(
        frame.to_world(Point::new(0.0, 0.0, height)),
        frame.z(),
        frame.x(),
        tol,
    )
}

/// A half space bounded by a curved face, resolved against `other` into
/// the finite solid that agrees with it wherever `other` reaches.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) where
/// the surface is open and `other` reaches past it, or it folds back over
/// itself along the direction into the material; where a cone's face
/// reaches both its nappes; or where `other` lies wholly beyond a cone's
/// apex, on the side the face's nappe does not reach.
pub(crate) fn resolved(
    model: &mut Model,
    face: &Shape,
    other: &Shape,
    tol: Tolerances,
) -> OgeomResult<Shape> {
    let surface = world_surface(model, face, tol)?;
    let (at, outward) = ogeom_algo::face_normal(model, face, tol)?;
    let bound = ogeom_algo::shape_bounds(model, other, tol)?;
    if bound.low().is_none() {
        ogeom_bail!(
            Construction,
            "the other argument has no bound to fill against"
        );
    }
    let margin = bound.diagonal().max(tol.confusion() * 1e3) * 0.5 + tol.confusion() * 1e3;
    // Whether the material is inside the closed surface: its outward
    // normal leads away from the axis or centre.
    let inside_of = |away: Vector| away.dot(outward) > 0.0;
    match surface {
        SurfaceGeometry::Cylinder(c) => {
            let cylinder = c.cylinder();
            let frame = cylinder.frame();
            let axis = cylinder.axis();
            let rel = at - axis.location;
            let radial = rel - axis.direction.vector() * rel.dot(axis.direction.vector());
            let Some((low, high)) = local_extent(&frame, &bound) else {
                ogeom_bail!(
                    Construction,
                    "the other argument has no bound to fill against"
                );
            };
            let r = cylinder.radius();
            if inside_of(radial) {
                let start = raised(&frame, low.z - margin, tol)?;
                let length = high.z - low.z + 2.0 * margin;
                Ok(ogeom_algo::make_cylinder(model, start, r, length, tol)?.shape)
            } else {
                let pad = Vector::new(margin, margin, margin);
                let low = Point::new(low.x.min(-r), low.y.min(-r), low.z) - pad;
                let high = Point::new(high.x.max(r), high.y.max(r), high.z) + pad;
                let block = framed_box(model, &frame, low, high, tol)?;
                let start = raised(&frame, low.z - margin, tol)?;
                let drum =
                    ogeom_algo::make_cylinder(model, start, r, high.z - low.z + 2.0 * margin, tol)?
                        .shape;
                Ok(crate::cut(model, &block, &drum, tol)?.shape)
            }
        }
        SurfaceGeometry::Sphere(s) => {
            let ball = s.sphere();
            let solid = ogeom_algo::make_sphere(model, ball.frame(), ball.radius(), tol)?.shape;
            if inside_of(at - ball.centre()) {
                return Ok(solid);
            }
            let frame = ball.frame();
            let Some((low, high)) = local_extent(&frame, &bound) else {
                ogeom_bail!(
                    Construction,
                    "the other argument has no bound to fill against"
                );
            };
            let r = ball.radius();
            let pad = Vector::new(margin, margin, margin);
            let low = Point::new(low.x.min(-r), low.y.min(-r), low.z.min(-r)) - pad;
            let high = Point::new(high.x.max(r), high.y.max(r), high.z.max(r)) + pad;
            let block = framed_box(model, &frame, low, high, tol)?;
            Ok(crate::cut(model, &block, &solid, tol)?.shape)
        }
        SurfaceGeometry::Torus(t) => {
            let ring = t.torus();
            let frame = ring.frame();
            let local = frame.to_local(at);
            let flat = Vector::new(local.x, local.y, 0.0);
            let tube = if flat.magnitude() > tol.confusion() {
                flat * (ring.major_radius() / flat.magnitude())
            } else {
                Vector::new(ring.major_radius(), 0.0, 0.0)
            };
            let away = world_vector(&frame, Vector::new(local.x, local.y, local.z) - tube);
            let solid = ogeom_algo::make_torus(
                model,
                frame,
                ring.major_radius(),
                ring.minor_radius(),
                tol,
            )?
            .shape;
            if inside_of(away) {
                return Ok(solid);
            }
            let Some((low, high)) = local_extent(&frame, &bound) else {
                ogeom_bail!(
                    Construction,
                    "the other argument has no bound to fill against"
                );
            };
            let reach = ring.major_radius() + ring.minor_radius();
            let pad = Vector::new(margin, margin, margin);
            let low = Point::new(low.x.min(-reach), low.y.min(-reach), low.z.min(-reach)) - pad;
            let high = Point::new(high.x.max(reach), high.y.max(reach), high.z.max(reach)) + pad;
            let block = framed_box(model, &frame, low, high, tol)?;
            Ok(crate::cut(model, &block, &solid, tol)?.shape)
        }
        SurfaceGeometry::Cone(c) => {
            let cone = c.cone();
            let frame = cone.frame();
            let slope = cone.half_angle().tan();
            let apex = -cone.reference_radius() / slope;
            // Each nappe is a cone of its own, read as unbounded away from
            // the apex: the face's is the one its window lies on, or, where
            // its surface's window passes the apex, the one its edges'
            // heights lie on, within their slack of the apex.
            let side = |lo: f64, hi: f64, slack: f64| {
                if lo >= apex - slack {
                    Some(1.0)
                } else if hi <= apex + slack {
                    Some(-1.0)
                } else {
                    None
                }
            };
            let (v0, v1) = c.domain().1;
            let face_side = match side(v0, v1, tol.confusion()) {
                Some(side) => side,
                None => {
                    // A face with an edge drawn only in a chart is read off
                    // its world bound, which holds it.
                    let heights = match face_heights(model, face, &frame, tol)? {
                        Some(heights) => Some(heights),
                        None => local_extent(&frame, &ogeom_algo::shape_bounds(model, face, tol)?)
                            .map(|(lo, hi)| (lo.z, hi.z, tol.confusion())),
                    };
                    let Some(side) = heights.and_then(|(lo, hi, slack)| {
                        side(lo, hi, slack + 64.0 * f64::EPSILON * apex.abs())
                    }) else {
                        ogeom_bail!(
                            Construction,
                            "the half space's face reaches both nappes of its cone, \
                             which together do not bound one side of it"
                        );
                    };
                    side
                }
            };
            // The distance from the axis at each height, on either nappe.
            let radius_at = |h: f64| slope.mul_add(h, cone.reference_radius()).abs();
            let local = frame.to_local(at);
            let radial = world_vector(&frame, Vector::new(local.x, local.y, 0.0));
            let Some((low, high)) = local_extent(&frame, &bound) else {
                ogeom_bail!(
                    Construction,
                    "the other argument has no bound to fill against"
                );
            };
            let (h0, h1) = if face_side > 0.0 {
                ((low.z - 2.0 * margin).max(apex), high.z + 2.0 * margin)
            } else {
                (low.z - 2.0 * margin, (high.z + 2.0 * margin).min(apex))
            };
            if h1 <= h0 + tol.confusion() {
                ogeom_bail!(
                    Construction,
                    "the other argument lies wholly beyond the cone's apex, where \
                     its surface does not reach"
                );
            }
            let start = raised(&frame, h0, tol)?;
            let frustum =
                ogeom_algo::make_cone(model, start, radius_at(h0), radius_at(h1), h1 - h0, tol)?
                    .shape;
            if inside_of(radial) {
                return Ok(frustum);
            }
            let reach = radius_at(h0).max(radius_at(h1));
            let pad = Vector::new(margin, margin, margin);
            let low = Point::new(low.x.min(-reach), low.y.min(-reach), low.z) - pad;
            let high = Point::new(high.x.max(reach), high.y.max(reach), high.z) + pad;
            let block = framed_box(model, &frame, low, high, tol)?;
            Ok(crate::cut(model, &block, &frustum, tol)?.shape)
        }
        _ => swept_into_material(model, face, outward, at, &bound, margin, tol),
    }
}

/// An open surface's half space over the other operand: the prism the face
/// sweeps into the material, far enough to pass the other operand.
fn swept_into_material(
    model: &mut Model,
    face: &Shape,
    outward: Vector,
    at: Point,
    bound: &ogeom_math::Aabb,
    margin: f64,
    tol: Tolerances,
) -> OgeomResult<Shape> {
    let into = Direction::new(-outward, tol)?.vector();
    let face = &bounded(model, face, tol)?;
    let fine = ogeom_mesh::Deflection::default();
    let mesh = ogeom_mesh::triangulate_face(model, face, fine, tol)?;
    // Every line along `into` must cross the face once: no drawn triangle
    // may turn edge-on to it or face back along it.
    for t in &mesh.triangles {
        let [a, b, c] = t.map(|i| mesh.positions[i as usize]);
        let n = (b - a).cross(c - a);
        let m = n.magnitude();
        if m <= tol.confusion() * tol.confusion() {
            continue;
        }
        if n.dot(outward) / m <= 1e-3 {
            ogeom_bail!(
                Construction,
                "the half space's surface folds back along the direction into its \
                 material, so a sweep of it is not its side"
            );
        }
    }
    // And the other operand must lie across the face's reach: every corner
    // of its bound on a line along `into` that meets the face.
    let (Some(lo), Some(hi)) = (bound.low(), bound.high()) else {
        ogeom_bail!(
            Construction,
            "the other argument has no bound to fill against"
        );
    };
    let meets = |p: Point| -> bool {
        mesh.triangles.iter().any(|t| {
            let [a, b, c] = t.map(|i| mesh.positions[i as usize]);
            crosses(p, into, a, b, c)
        })
    };
    let mut deepest = 0.0_f64;
    for k in 0..8 {
        let corner = Point::new(
            if k & 1 == 0 { lo.x } else { hi.x },
            if k & 2 == 0 { lo.y } else { hi.y },
            if k & 4 == 0 { lo.z } else { hi.z },
        );
        if !meets(corner) {
            ogeom_bail!(
                Construction,
                "the other argument reaches past the half space's surface, which \
                 divides space only across its own extent"
            );
        }
        deepest = deepest.max((corner - at).dot(into));
    }
    let reach = mesh
        .positions
        .iter()
        .map(|p| (at - *p).dot(into))
        .fold(0.0_f64, f64::max);
    let length = deepest + reach + margin;
    Ok(ogeom_algo::make_prism(model, face, into * length, tol)?.shape)
}

/// A face with edges round it: the face itself where it has them, and a
/// face bounded by its surface's whole domain where it is the surface's
/// natural face, whose sweep would have no sides. The four edges run along
/// the domain's sides, each fitted through the surface and carrying the
/// straight side as its image.
fn bounded(model: &mut Model, face: &Shape, tol: Tolerances) -> OgeomResult<Shape> {
    if !model.children_of(face)?.is_empty() {
        return Ok(face.clone());
    }
    let Some(data) = model.node(face).and_then(|n| n.data().as_face()) else {
        ogeom_bail!(Construction, "the half space's face holds no face data");
    };
    let id = data.surface;
    let Some(surface) = model.geometry().surface(id).cloned() else {
        ogeom_bail!(Dangling, "face refers to a surface not in this model");
    };
    let ((u0, u1), (v0, v1)) = surface.domain();
    if [u0, u1, v0, v1]
        .iter()
        .any(|x| !x.is_finite() || x.abs() > 1e6)
    {
        ogeom_bail!(
            Construction,
            "the half space's surface reaches without bound; a face trimmed to              the part of it that matters divides space across that part"
        );
    }
    let corners = [(u0, v0), (u1, v0), (u1, v1), (u0, v1)];
    let mut vertices = Vec::with_capacity(4);
    for &(u, v) in &corners {
        let p = surface.point_at(u, v, tol)?;
        vertices.push(ogeom_algo::make_vertex(model, p).shape);
    }
    // Each side sampled at every span of the patch it runs along, and the
    // fit held to its target between the samples as well as at them.
    const SAMPLES: usize = 32;
    let (u_breaks, v_breaks): (Vec<f64>, Vec<f64>) = match &surface {
        SurfaceGeometry::BSpline(patch) => (
            patch
                .u_knots()
                .distinct()
                .into_iter()
                .map(|(k, _)| k)
                .collect(),
            patch
                .v_knots()
                .distinct()
                .into_iter()
                .map(|(k, _)| k)
                .collect(),
        ),
        _ => (Vec::new(), Vec::new()),
    };
    let mut edges = Vec::with_capacity(4);
    for k in 0..4 {
        let (from, to) = (corners[k], corners[(k + 1) % 4]);
        // The patch's breaks along this side, as fractions of it.
        let breaks: Vec<f64> = if (to.0 - from.0).abs() > 0.0 {
            u_breaks
                .iter()
                .map(|b| (b - from.0) / (to.0 - from.0))
                .collect()
        } else {
            v_breaks
                .iter()
                .map(|b| (b - from.1) / (to.1 - from.1))
                .collect()
        };
        let stations = ogeom_algo::traced::stations_between((0.0, 1.0), &breaks, 3, SAMPLES);
        let fitted = ogeom_algo::traced::fit_traced(
            |t| {
                surface.point_at(
                    from.0 + (to.0 - from.0) * t,
                    from.1 + (to.1 - from.1) * t,
                    tol,
                )
            },
            &stations,
            3,
            tol.confusion(),
            tol,
        )?;
        let edge = ogeom_algo::make_edge_between(
            model,
            fitted.curve.into(),
            (0.0, 1.0),
            &vertices[k],
            &vertices[(k + 1) % 4],
            tol,
        )?
        .shape;
        let side = ogeom_geom::Line2d::segment(
            ogeom_math::Point2::new(from.0, from.1),
            ogeom_math::Point2::new(to.0, to.1),
            tol,
        )?;
        let length = (to.0 - from.0).hypot(to.1 - from.1);
        ogeom_algo::attach_pcurve(
            model,
            &edge,
            side.into(),
            id,
            ogeom_topo::Location::identity(),
            (0.0, length),
        )?;
        // The edge states how far its side, lifted, stands from the fit.
        ogeom_algo::state_pcurve_gaps_of(model, core::slice::from_ref(&edge), tol)?;
        edges.push(edge);
    }
    let wire = ogeom_algo::make_wire(model, &edges, tol)?.shape;
    let built = ogeom_algo::make_face_on(model, id, std::slice::from_ref(&wire), tol)?.shape;
    let placed = built.moved(face.location());
    Ok(if face.orientation() == ogeom_topo::Orientation::Reversed {
        placed.reversed()
    } else {
        placed
    })
}

/// Whether the line through `p` along `d` crosses the triangle `a b c`.
fn crosses(p: Point, d: Vector, a: Point, b: Point, c: Point) -> bool {
    let (e1, e2) = (b - a, c - a);
    let h = d.cross(e2);
    let det = e1.dot(h);
    if det.abs() <= f64::EPSILON {
        return false;
    }
    let s = p - a;
    let u = s.dot(h) / det;
    if !(0.0..=1.0).contains(&u) {
        return false;
    }
    let q = s.cross(e1);
    let v = d.dot(q) / det;
    v >= 0.0 && u + v <= 1.0
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use ogeom_math::{Axis, Handedness, Transform};

    const T: Tolerances = Tolerances::millimetres();

    fn tilted() -> Frame {
        let z = Direction::new(Vector::new(0.3, -0.5, 0.8), T).unwrap();
        let x = Direction::new(Vector::new(0.8, 0.6, 0.0), T).unwrap();
        Frame::new(Point::new(1.0, -2.0, 3.0), z, x, T).unwrap()
    }

    fn face_of(model: &Model, solid: &Shape) -> Shape {
        ogeom_topo::explore_unique(model, solid, ShapeType::Face).unwrap()[0].clone()
    }

    /// The solid's one face read from its surface, and whether its drawn
    /// volume is negative.
    fn signs(model: &Model, solid: &Shape) -> (Option<bool>, bool) {
        let face = face_of(model, solid);
        let read = whole_inside_out(model, &face, T).unwrap();
        let mesh =
            ogeom_mesh::triangulate(model, solid, ogeom_mesh::Deflection::default(), T).unwrap();
        (read, mesh.volume() < 0.0)
    }

    /// `solid` with its face reversed, its shell reversed, and itself
    /// reversed: each a solid of one shell of one face.
    fn turned_over(model: &mut Model, solid: &Shape) -> Vec<Shape> {
        let face = face_of(model, solid);
        let shell = model.add_shell(&[face.reversed()]).unwrap();
        let face_reversed = model.add_solid(&[shell]).unwrap();
        let shell = model.add_shell(&[face]).unwrap();
        let shell_reversed = model.add_solid(&[shell.reversed()]).unwrap();
        vec![
            solid.clone(),
            face_reversed,
            shell_reversed,
            solid.reversed(),
        ]
    }

    /// `solid` placed by each of a rotation, a reflection in a plane, a
    /// reflection in a point, a scaling up and down, and a reflection with
    /// a scaling.
    fn placed(model: &mut Model, solid: &Shape) -> Vec<Shape> {
        let c = Point::new(0.5, 1.5, -2.0);
        let d = Direction::new(Vector::new(-0.2, 0.9, 0.4), T).unwrap();
        [
            Transform::rotation(
                Axis {
                    location: c,
                    direction: d,
                },
                1.1,
            ),
            Transform::plane_mirror(c, d),
            Transform::point_mirror(c),
            Transform::scaling(c, 2.5, T).unwrap(),
            Transform::scaling(c, 0.4, T).unwrap(),
            Transform::plane_mirror(c, d) * Transform::scaling(c, 1.7, T).unwrap(),
        ]
        .into_iter()
        .map(|t| ogeom_algo::transformed(model, solid, t).unwrap().shape)
        .collect()
    }

    /// A ball whose surface's own frame is left-handed: `make_sphere`'s,
    /// its `y` reversed. The seam at longitude zero and the poles are the
    /// same points on either surface, so its edges bound it as they are.
    fn left_handed_ball(model: &mut Model) -> Shape {
        let ball = ogeom_algo::make_sphere(model, tilted(), 4.0, T)
            .unwrap()
            .shape;
        let face = face_of(model, &ball);
        let id = model.node(&face).unwrap().data().as_face().unwrap().surface;
        let mirrored = ogeom_math::Sphere::new(tilted().mirrored(), 4.0, T).unwrap();
        assert_eq!(mirrored.frame().handedness(), Handedness::Left);
        *model.geometry_mut().surface_mut(id).unwrap() =
            ogeom_geom::SphereSurface::new(mirrored).into();
        ball
    }

    #[test]
    fn a_whole_ball_or_ring_reads_inside_out_as_its_drawn_volume_does() {
        let mut model = Model::new();
        let ball = ogeom_algo::make_sphere(&mut model, tilted(), 4.0, T)
            .unwrap()
            .shape;
        let ring = ogeom_algo::make_torus(&mut model, tilted(), 5.0, 1.5, T)
            .unwrap()
            .shape;
        let left = left_handed_ball(&mut model);
        // Its normal leads in, so as built it draws inside out.
        assert_eq!(signs(&model, &left), (Some(true), true));
        let mut seen = [false; 2];
        for solid in [ball, ring, left] {
            for moved in std::iter::once(solid.clone()).chain(placed(&mut model, &solid)) {
                for turned in turned_over(&mut model, &moved) {
                    let (read, drawn) = signs(&model, &turned);
                    assert_eq!(read, Some(drawn), "{turned:?}");
                    seen[usize::from(drawn)] = true;
                    assert_eq!(
                        half_space_face(&model, &turned, T).unwrap().is_some(),
                        drawn
                    );
                }
            }
        }
        assert_eq!(seen, [true, true]);
    }

    #[test]
    fn a_face_short_of_its_whole_surface_is_left_to_its_drawn_volume() {
        let mut model = Model::new();
        let drum = ogeom_algo::make_cylinder(&mut model, tilted(), 2.0, 5.0, T)
            .unwrap()
            .shape;
        for face in ogeom_topo::explore_unique(&model, &drum, ShapeType::Face).unwrap() {
            assert_eq!(whole_inside_out(&model, &face, T).unwrap(), None);
        }
        let ball = ogeom_algo::make_sphere(&mut model, tilted(), 4.0, T)
            .unwrap()
            .shape;
        let block = ogeom_algo::make_box(&mut model, tilted(), (9.0, 9.0, 9.0), T)
            .unwrap()
            .shape;
        let cut = crate::cut(&mut model, &ball, &block, T).unwrap().shape;
        let curved: Vec<Shape> = ogeom_topo::explore_unique(&model, &cut, ShapeType::Face)
            .unwrap()
            .into_iter()
            .filter(|f| {
                let data = model.node(f).unwrap().data().as_face().unwrap();
                matches!(
                    model.geometry().surface(data.surface),
                    Some(SurfaceGeometry::Sphere(_))
                )
            })
            .collect();
        assert!(!curved.is_empty());
        for face in curved {
            assert_eq!(whole_inside_out(&model, &face, T).unwrap(), None);
        }
    }
}
