//! Reading the crease off the solid: its convexity, its ends and the faces' normals.

use super::*;

/// Whether the crease between the two hosts is convex, read from the solid
/// itself the way the planar seat reads it: which way the first face
/// extends from the edge, leaned against the second's outward normal. It
/// decides which of the four ball seatings is the fillet's, and whether
/// the wedge adds or removes.
///
/// Probed at the *edge's* own midpoint, not a reconstructed loop's: a
/// conic arc re-opened to its full period runs through territory the
/// boolean cut away, and a probe standing off the solid reads nothing in
/// either direction. The edge's midpoint is on the crease by definition.
pub(crate) fn crease_convexity(
    model: &Model,
    face_first: &Shape,
    hosts: [(&SurfaceGeometry, f64); 2],
    guide: &Curve,
    edge_range: (f64, f64),
    radius: f64,
    tol: Tolerances,
) -> OgeomResult<bool> {
    use ogeom_geom::Surface as _;
    let [(first, sign_first), (second, sign_second)] = hosts;
    let mid_t = f64::midpoint(edge_range.0, edge_range.1);
    let mid = guide.point_at(mid_t, tol)?;
    let outward_at = |surface: &SurfaceGeometry, sign: f64| -> OgeomResult<Vector> {
        let projection = ogeom_algo::project_on_surface(surface, mid, 32, tol)?;
        let (u, v) = projection.parameters;
        let (du, dv) = surface.d1_at(u, v, tol)?;
        let n = du.cross(dv);
        Ok(n / n.magnitude() * sign)
    };
    let n1 = outward_at(first, sign_first)?;
    let n2 = outward_at(second, sign_second)?;
    {
        let tangent = {
            let d = guide.d1_at(mid_t, tol)?;
            d / d.magnitude()
        };
        let raw = {
            let t = n1.cross(tangent);
            let m = t.magnitude();
            if m <= tol.angular() {
                ogeom_bail!(Construction, "a face is tangent to its own edge");
            }
            t / m
        };
        let span = guide.point_at(edge_range.0, tol)?.distance(mid).max(radius);
        let mut extends: Option<Vector> = None;
        'scales: for scale in [1e-3, 1e-2, 5e-2] {
            let eps = span * scale;
            let deflection = ogeom_mesh::Deflection {
                chord: eps * 0.1,
                ..ogeom_mesh::Deflection::default()
            };
            for dir in [raw, -raw] {
                // The step is chordal; on a curved host it leaves the
                // surface quadratically, and an off-surface probe classifies
                // as nothing. Project it home first.
                let probe = ogeom_algo::project_on_surface(first, mid + dir * eps, 32, tol)?.point;
                if ogeom_algo::classify_on_face(model, face_first, probe, deflection, tol)?
                    == ogeom_algo::Containment::In
                {
                    extends = Some(dir);
                    break 'scales;
                }
            }
        }
        let Some(extends) = extends else {
            ogeom_bail!(
                Construction,
                "cannot read which way the edge's face extends; the face is \
                 thinner than the probe can resolve"
            );
        };
        let lean = extends.dot(n2);
        if lean.abs() <= tol.angular() {
            ogeom_bail!(
                Construction,
                "the edge's faces are tangent; there is no corner"
            );
        }
        Ok(lean < 0.0)
    }
}

/// The start or end of the edge's own stored curve over its own range,
/// placed: the crease's ends, whatever loop the seat was rebuilt on.
pub(super) fn stored_end(
    model: &Model,
    edge: &Shape,
    end: bool,
    tol: Tolerances,
) -> OgeomResult<Point> {
    let (curve, (lo, hi)) = edge_curve(model, edge, tol)?;
    curve.point_at(if end { hi } else { lo }, tol)
}

/// Whether the crease ends at `at` because the solid does (its end vertex
/// there belongs to a third face) rather than continuing as another edge
/// on the same two hosts past a split.
pub(crate) fn crease_terminates_at(
    model: &Model,
    solid: &Shape,
    edge: &Shape,
    host_faces: [&Shape; 2],
    at: Point,
    tol: Tolerances,
) -> OgeomResult<bool> {
    let Some((a, b)) = ogeom_algo::edge_vertices(model, edge)? else {
        return Ok(true);
    };
    let point_of = |v: &Shape| -> OgeomResult<Point> {
        let Some(data) = model.node(v).and_then(|n| n.data().as_vertex().cloned()) else {
            ogeom_bail!(Construction, "vertex node holds no point");
        };
        Ok(v.transform(model.datums())?.apply(data.point))
    };
    let vertex = if point_of(&a)?.distance(at) <= point_of(&b)?.distance(at) {
        a
    } else {
        b
    };
    let _ = tol;
    for other in explore(model, solid, Filter::OfType(ShapeType::Edge))? {
        if other.is_same(edge) {
            continue;
        }
        let shares = ogeom_algo::edge_vertices(model, &other)?
            .is_some_and(|(x, y)| x.is_same(&vertex) || y.is_same(&vertex));
        if !shares {
            continue;
        }
        // The crease continues where another edge on both hosts leaves the
        // vertex.
        let on_both = host_faces.iter().all(|face| {
            explore(model, face, Filter::OfType(ShapeType::Edge))
                .is_ok_and(|edges| edges.iter().any(|e| e.is_same(&other)))
        });
        if on_both {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The plane of a planar face other than the hosts at the crease's end
/// vertex nearest `at` that holds every point of `section` (the crease's
/// end and the ball's two touches there) within the march's own
/// tolerance, as a point on it and its unit normal; `None` where no face
/// there does.
pub(crate) fn wall_holding(
    model: &Model,
    solid: &Shape,
    edge: &Shape,
    host_faces: [&Shape; 2],
    at: Point,
    section: &[Point],
    tol: Tolerances,
) -> OgeomResult<Option<(Point, Vector)>> {
    use ogeom_geom::Transformable as _;
    let Some((a, b)) = ogeom_algo::edge_vertices(model, edge)? else {
        return Ok(None);
    };
    let point_of = |v: &Shape| -> OgeomResult<Point> {
        let Some(data) = model.node(v).and_then(|n| n.data().as_vertex().cloned()) else {
            ogeom_bail!(Construction, "vertex node holds no point");
        };
        Ok(v.transform(model.datums())?.apply(data.point))
    };
    let vertex = if point_of(&a)?.distance(at) <= point_of(&b)?.distance(at) {
        a
    } else {
        b
    };
    let held = tol.confusion() * 10.0;
    for face in explore(model, solid, Filter::OfType(ShapeType::Face))? {
        if host_faces.iter().any(|h| h.is_same(&face)) {
            continue;
        }
        let meets = explore(model, &face, Filter::OfType(ShapeType::Vertex))?
            .iter()
            .any(|v| v.is_same(&vertex));
        if !meets {
            continue;
        }
        let Some(data) = model.node(&face).and_then(|n| n.data().as_face()) else {
            continue;
        };
        let Some(surface @ SurfaceGeometry::Plane(_)) =
            model.geometry().surface(data.surface).cloned()
        else {
            continue;
        };
        let SurfaceGeometry::Plane(placed) =
            surface.transformed(&face.transform(model.datums())?, tol)?
        else {
            continue;
        };
        let plane = placed.plane();
        if section
            .iter()
            .all(|p| plane.signed_distance_to(*p).abs() <= held)
        {
            return Ok(Some((plane.origin(), plane.normal().vector())));
        }
    }
    Ok(None)
}

/// Whether every face other than the hosts at the crease's end vertex
/// nearest `at` turns back behind the crease: the crease carried on a
/// `radius` past the vertex along `outward` stands behind the face's
/// tangent plane there by more than the face's own tolerance. The crease's
/// continuation then runs into the material, not out through those faces.
/// `false` where no other face meets the vertex, or where one stands
/// across the crease, or along it within what its tolerance can say.
#[allow(clippy::too_many_arguments, reason = "one question, all its data")]
pub(super) fn crease_runs_behind(
    model: &Model,
    solid: &Shape,
    edge: &Shape,
    host_faces: [&Shape; 2],
    at: Point,
    outward: Vector,
    radius: f64,
    tol: Tolerances,
) -> OgeomResult<bool> {
    let Some((a, b)) = ogeom_algo::edge_vertices(model, edge)? else {
        return Ok(false);
    };
    let point_of = |v: &Shape| -> OgeomResult<Point> {
        let Some(data) = model.node(v).and_then(|n| n.data().as_vertex().cloned()) else {
            ogeom_bail!(Construction, "vertex node holds no point");
        };
        Ok(v.transform(model.datums())?.apply(data.point))
    };
    let vertex = if point_of(&a)?.distance(at) <= point_of(&b)?.distance(at) {
        a
    } else {
        b
    };
    let mut behind = false;
    for face in explore(model, solid, Filter::OfType(ShapeType::Face))? {
        if host_faces.iter().any(|h| h.is_same(&face)) {
            continue;
        }
        let meets = explore(model, &face, Filter::OfType(ShapeType::Vertex))?
            .iter()
            .any(|v| v.is_same(&vertex));
        if !meets {
            continue;
        }
        let Some(normal) = face_normal_near(model, &face, at, tol)? else {
            return Ok(false);
        };
        let sign = if face.orientation() == Orientation::Reversed {
            -1.0
        } else {
            1.0
        };
        let held = model
            .tolerance_of(&face)?
            .map_or(tol.confusion(), ogeom_core::Tolerance::get);
        if (normal * sign).dot(outward) * radius >= -held {
            return Ok(false);
        }
        behind = true;
    }
    Ok(behind)
}

/// A face's surface normal (either sign) at the point of it nearest `at`.
pub(crate) fn face_normal_near(
    model: &Model,
    face: &Shape,
    at: Point,
    tol: Tolerances,
) -> OgeomResult<Option<Vector>> {
    face_normal_within(model, face, at, tol.confusion() * 1e3, tol)
}

/// [`face_normal_near`] for a point up to `reach` off the face's surface:
/// a vertex standing off a face it bounds within its own tolerance.
pub(crate) fn face_normal_within(
    model: &Model,
    face: &Shape,
    at: Point,
    reach: f64,
    tol: Tolerances,
) -> OgeomResult<Option<Vector>> {
    use ogeom_geom::Surface as _;
    let Some(NodeData::Face(data)) = model.node(face).map(|n| n.data()) else {
        return Ok(None);
    };
    let Some(stored) = model.geometry().surface(data.surface) else {
        return Ok(None);
    };
    let surface = {
        use ogeom_geom::Transformable as _;
        stored.transformed(&face.transform(model.datums())?, tol)?
    };
    let projection = ogeom_algo::project_on_surface(&surface, at, 24, tol)?;
    if projection.distance > reach {
        return Ok(None);
    }
    let (u, v) = projection.parameters;
    let (du, dv) = surface.d1_at(u, v, tol)?;
    let n = du.cross(dv);
    let m = n.magnitude();
    if m <= tol.angular() {
        return Ok(None);
    }
    Ok(Some(n / m))
}
