//! Faces on a surface, from wires or from edges with exact pcurves.

use super::*;

/// Build a face on `surface`, bounded by `wires`.
///
/// The first wire is the outer boundary; any others are holes. Every wire must
/// be closed, since an open boundary encloses nothing. On a plane the face
/// faces the plane's normal and walks its outer boundary counter-clockwise
/// about it and its holes clockwise, whichever way the wires were walked.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if a wire is open
/// or is not a wire.
pub fn make_face(
    model: &mut Model,
    surface: SurfaceGeometry,
    wires: &[Shape],
    tol: Tolerances,
) -> OgeomResult<Built> {
    for (i, wire) in wires.iter().enumerate() {
        if model.kind_of(wire)? != ShapeType::Wire {
            ogeom_bail!(Construction, "a face is bounded by wires");
        }
        if !is_wire_closed(model, wire, tol)? {
            ogeom_bail!(
                Construction,
                "wire {i} is open; an open boundary encloses no area"
            );
        }
    }

    let wound = wound_to_plane(model, &surface, wires, tol)?;
    let id = model.geometry_mut().add_surface(surface);
    let mut built = make_face_on(model, id, &wound, tol)?;
    for (given, used) in wires.iter().zip(&wound) {
        if !given.is_same(used) {
            built.history.generate(given, built.shape.clone());
        }
    }
    Ok(built)
}

/// `wires` as a face on `surface` walks them: on a plane, the outer ring
/// counter-clockwise about the plane's normal and each hole clockwise, so
/// the material lies on the left of every ring seen from the side the
/// face faces. A ring wound the other way is replaced by a fresh wire
/// walking its edges back; the plane, and so the face's normal, is kept.
/// Any other surface, and a ring enclosing no area, is left as given.
fn wound_to_plane(
    model: &mut Model,
    surface: &SurfaceGeometry,
    wires: &[Shape],
    tol: Tolerances,
) -> OgeomResult<Vec<Shape>> {
    use ogeom_geom::Surface as _;
    let SurfaceGeometry::Plane(plane) = surface else {
        return Ok(wires.to_vec());
    };
    let normal = plane.normal_at(0.0, 0.0, tol)?.vector();
    let mut wound = Vec::with_capacity(wires.len());
    for (i, wire) in wires.iter().enumerate() {
        let turn = wire_turn(model, wire, normal, tol)?;
        let want = if i == 0 { 1.0 } else { -1.0 };
        // Twice the enclosed area: a ring closing on itself within the
        // confusion distance encloses nothing to wind about.
        let against = turn * want < -tol.confusion() * tol.confusion();
        wound.push(if against {
            walked_back(model, wire, tol)?
        } else {
            wire.clone()
        });
    }
    Ok(wound)
}

/// Build a face on a surface the model already holds.
///
/// The distinction from [`make_face`] matters more than it looks: a pcurve
/// names the surface it is drawn on by id, so an edge's pcurve and the face
/// bounded by that edge have to name the *same* id. Registering the surface
/// twice gives two ids for one surface, and every lookup of "the pcurve on this
/// face" comes back empty even though the pcurve is right there.
///
/// # Errors
///
/// As [`make_face`].
pub fn make_face_on(
    model: &mut Model,
    surface: ogeom_topo::SurfaceId,
    wires: &[Shape],
    tol: Tolerances,
) -> OgeomResult<Built> {
    make_face_placed_on(model, surface, &Location::identity(), wires, tol)
}

/// [`make_face_on`], the surface placed by `location` within the face.
pub(crate) fn make_face_placed_on(
    model: &mut Model,
    surface: ogeom_topo::SurfaceId,
    location: &Location,
    wires: &[Shape],
    tol: Tolerances,
) -> OgeomResult<Built> {
    for (i, wire) in wires.iter().enumerate() {
        if model.kind_of(wire)? != ShapeType::Wire {
            ogeom_bail!(Construction, "a face is bounded by wires");
        }
        if !is_wire_closed(model, wire, tol)? {
            ogeom_bail!(
                Construction,
                "wire {i} is open; an open boundary encloses no area"
            );
        }
    }

    let data = FaceData::new_in(surface, location.clone(), tol);
    let face = model.add_face(data, wires)?;

    let mut history = History::new();
    for wire in wires {
        history.generate(wire, face.clone());
    }
    Ok(Built::new(face, history))
}

/// Build a face on `surface` from per-wire edge lists, attaching an exact
/// same-parameter pcurve to every edge.
///
/// The construction path for faces whose curves were *chosen* to have
/// closed-form charts: blend wedges, offset rebuilds. Every edge's curve
/// must lie on the surface in a configuration
/// [`ogeom_intersect::exact_pcurve_of`] recognises; a fitted pcurve here would
/// manufacture disagreement where none exists, so an edge with no closed
/// form is refused instead.
///
/// Each ring is walked as its edges are listed, on a plane too: a rebuilt
/// face whose ring winds against its surface was driven through itself,
/// and the face keeps that for the checks downstream to find.
///
/// # Errors
///
/// As [`make_wire`] and [`make_face`], and
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if an edge has
/// no 3D curve or no closed-form pcurve on `surface`.
pub fn make_face_with_pcurves(
    model: &mut Model,
    surface: SurfaceGeometry,
    wires: &[Vec<Shape>],
    tol: Tolerances,
) -> OgeomResult<Built> {
    let mut rings: Vec<Shape> = Vec::with_capacity(wires.len());
    for edges in wires {
        rings.push(make_wire(model, edges, tol)?.shape);
    }
    let id = model.geometry_mut().add_surface(surface.clone());
    let built = make_face_on(model, id, &rings, tol)?;
    let surface_id = {
        let Some(node) = model.node(&built.shape) else {
            ogeom_bail!(Dangling, "the face just built is not in this model");
        };
        let ogeom_topo::NodeData::Face(data) = node.data() else {
            ogeom_bail!(Construction, "the face holds no face data");
        };
        data.surface
    };
    // Walked in each wire's own traversal order, so that on a periodic
    // chart every pcurve lands on the *same branch* as its neighbour: an
    // exact inversion answers with whatever phase its construction likes,
    // and two images a full period apart describe the same points while
    // tearing the boundary the arrangement walks. Each pcurve after the
    // first is shifted by whole periods until its start meets the previous
    // traversal's end.
    use ogeom_geom::Curve2d as _;
    use ogeom_geom::Surface as _;
    let ((ua, ub), (va, vb)) = surface.domain();
    let u_period = surface.is_periodic_u().then_some(ub - ua);
    let v_period = surface.is_periodic_v().then_some(vb - va);
    // Each edge's image as its first walk reads it, and the second walk's
    // where it stands a whole period over: an edge the face walks up one
    // seam column and down the other.
    let mut walked: Vec<Walked> = Vec::new();
    for edges in wires {
        let mut prev_end: Option<ogeom_math::Point2> = None;
        for edge in edges {
            let (curve, prange) = charted_edge_curve(model, edge, tol)?;
            let mut pcurve = match ogeom_intersect::exact_pcurve_over(&curve, prange, &surface, tol)
            {
                Some(exact) => exact,
                // No closed form: a fitted surface, mostly. The edge lies on
                // the surface by construction here (a rebuilt boundary, a
                // recovered intersection), so the projected fit speaks it: the
                // same machinery the exchange readers trust, at the same cap.
                // The edge is widened to the offset its samples sat at and to
                // how far the fitted trim, lifted, stands from the curve
                // anywhere along it.
                None => {
                    let (fitted, _, _, worst_off, _) =
                        crate::pcurve_fit::fit_projected_pcurve(&curve, prange, &surface, tol)?;
                    let gap = crate::pcurve_fit::lifted_gap(
                        (&curve, prange),
                        (&fitted, prange),
                        &surface,
                        false,
                        tol,
                    )?;
                    let worst_off = worst_off.max(gap);
                    if worst_off > tol.confusion() {
                        // The edge owns the offset, and so must the vertices
                        // that bound it: the containment rule.
                        let widened =
                            ogeom_core::Tolerance::new_in(worst_off + tol.confusion(), tol)?;
                        model.widen(edge, widened)?;
                        if let Some((a, b)) = edge_vertices(model, edge)? {
                            model.widen(&a, widened)?;
                            model.widen(&b, widened)?;
                        }
                    }
                    fitted
                }
            };
            let (t_start, t_end) = if edge.orientation() == ogeom_topo::Orientation::Reversed {
                (prange.1, prange.0)
            } else {
                (prange.0, prange.1)
            };
            if u_period.is_some() || v_period.is_some() {
                let start = pcurve.point_at(t_start, tol)?;
                if let Some(prev) = prev_end {
                    let shift = ogeom_math::Vector2::new(
                        u_period.map_or(0.0, |p| ((prev.x - start.x) / p).round() * p),
                        v_period.map_or(0.0, |p| ((prev.y - start.y) / p).round() * p),
                    );
                    if shift.x != 0.0 || shift.y != 0.0 {
                        pcurve =
                            pcurve.transformed(&ogeom_math::Transform2::translation(shift), tol)?;
                    }
                }
                prev_end = Some(pcurve.point_at(t_end, tol)?);
            }
            if let Some(first) = walked.iter_mut().find(|w| w.edge.is_same(edge)) {
                // Walked back over the same column, a slit, the edge keeps
                // the one image.
                if first.other.is_none()
                    && first.edge.orientation() != edge.orientation()
                    && pcurve
                        .point_at(prange.0, tol)?
                        .distance(first.pcurve.point_at(prange.0, tol)?)
                        > tol.parametric()
                {
                    first.other = Some(pcurve);
                }
                continue;
            }
            walked.push(Walked {
                edge: edge.clone(),
                pcurve,
                prange,
                other: None,
            });
        }
    }
    for w in walked {
        match w.other {
            Some(other) => {
                let (forward, reversed) =
                    if w.edge.orientation() == ogeom_topo::Orientation::Reversed {
                        (other, w.pcurve)
                    } else {
                        (w.pcurve, other)
                    };
                attach_seam(
                    model,
                    &w.edge,
                    forward,
                    reversed,
                    surface_id,
                    w.edge.location().clone(),
                    w.prange,
                )?;
            }
            None => attach_pcurve(
                model,
                &w.edge,
                w.pcurve,
                surface_id,
                w.edge.location().clone(),
                w.prange,
            )?,
        }
    }
    Ok(built)
}

/// An edge of a face [`make_face_with_pcurves`] builds, as its walks read it.
struct Walked {
    edge: Shape,
    pcurve: ogeom_geom::PlanarCurve,
    prange: (f64, f64),
    /// The other seam column, where a second walk reads the edge on it.
    other: Option<ogeom_geom::PlanarCurve>,
}

/// Build a face covering the whole of `surface`, with no trimming.
///
/// # Errors
///
/// Never fails for a well-formed surface; the signature matches [`make_face`]
/// so the two are interchangeable at a call site.
pub fn make_natural_face(model: &mut Model, surface: SurfaceGeometry) -> OgeomResult<Built> {
    let tol = model.tolerances();
    let id = model.geometry_mut().add_surface(surface);
    let face = model.add_face(FaceData::natural_in(id, Location::identity(), tol), &[])?;
    Ok(Built::from_nothing(face))
}
