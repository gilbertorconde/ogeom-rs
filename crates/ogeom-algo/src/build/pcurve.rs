//! Pcurves and seams, and trimming the bare edges of a face.

use super::*;

/// Whether a face covers the whole of its surface: it has a wire, and
/// every edge its wires walk has no length or is a seam of that surface
/// walked once each way.
///
/// Such a face has no boundary on the surface: a seam's two walks run
/// along one line in opposite senses and cancel, and an edge of no length
/// bounds nothing. On a connected closed surface (a sphere, a torus) a
/// face without boundary is the whole surface. Any other edge, or a seam
/// walked otherwise, and the answer is `false`.
///
/// # Errors
///
/// [`OgeomError::Dangling`](ogeom_core::OgeomError::Dangling) if the face,
/// a wire or an edge is not in this model.
pub fn covers_whole_surface(model: &Model, face: &Shape) -> OgeomResult<bool> {
    use ogeom_topo::Orientation;
    let Some(data) = model.node(face).and_then(|n| n.data().as_face()) else {
        ogeom_bail!(Dangling, "face is not in this model");
    };
    let wires = model.children_of(face)?;
    if wires.is_empty() {
        return Ok(false);
    }
    // Each seam's walks, forward and reversed.
    let mut walks: FastMap<ogeom_topo::TShapeId, (u32, u32)> = FastMap::default();
    for wire in &wires {
        for edge in model.children_of(wire)? {
            let Some(edge_data) = model.node(&edge).and_then(|n| n.data().as_edge()) else {
                ogeom_bail!(Dangling, "edge is not in this model");
            };
            if edge_data.degenerate {
                continue;
            }
            if !matches!(
                edge_data.pcurve_for(data.surface, edge.location()),
                Some(EdgeRepr::Seam { .. })
            ) {
                return Ok(false);
            }
            let walked = walks.entry(edge.node()).or_default();
            match edge.orientation() {
                Orientation::Forward => walked.0 += 1,
                Orientation::Reversed => walked.1 += 1,
                Orientation::Internal | Orientation::External => return Ok(false),
            }
        }
    }
    Ok(walks.values().all(|&w| w == (1, 1)))
}

/// Give every edge of `face` that has no trim on the face's surface its
/// exact one, where a closed form exists: a profile built from bare
/// curves becomes a face a sweep can keep as an end.
///
/// # Errors
///
/// [`OgeomError::Dangling`](ogeom_core::OgeomError::Dangling) if the face
/// or an edge is not in this model.
pub fn trimmed_where_bare(model: &mut Model, face: &Shape, tol: Tolerances) -> OgeomResult<()> {
    trim_bare_edges(model, face, false, tol)
}

/// As [`trimmed_where_bare`], with every edge left without a closed form
/// given a pcurve fitted by projection at the curve's own parameters: a
/// face kept whole in a solid (a sweep's end) is only valid with a trim on
/// every edge.
///
/// The fit's miss is measured, the lifted pcurve against the curve at the
/// same parameter, and the edge and its vertices widened to it. An edge
/// sitting off the surface by more than its own tolerance is not the
/// face's boundary, and refuses.
///
/// # Errors
///
/// As [`trimmed_where_bare`], and
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if an
/// edge with no closed-form trim sits off the face's surface by more than
/// its tolerance, or cannot be projected onto it.
pub fn trimmed_or_fitted_where_bare(
    model: &mut Model,
    face: &Shape,
    tol: Tolerances,
) -> OgeomResult<()> {
    trim_bare_edges(model, face, true, tol)
}

fn trim_bare_edges(model: &mut Model, face: &Shape, fit: bool, tol: Tolerances) -> OgeomResult<()> {
    let Some(data) = model.node(face).and_then(|n| n.data().as_face().cloned()) else {
        ogeom_bail!(Dangling, "face is not in this model");
    };
    let Some(surface) = model.geometry().surface(data.surface).cloned() else {
        ogeom_bail!(Dangling, "face refers to a surface not in this model");
    };
    // Trims live in the face's chart. Moving the whole face keeps them,
    // but moving one hole within it needs a different trim for each edge.
    let local = face.located(Location::identity());
    for edge in ogeom_topo::explore_unique(model, &local, ShapeType::Edge)? {
        let Some(edge_data) = model.node(&edge).and_then(|n| n.data().as_edge().cloned()) else {
            continue;
        };
        // The lookup fallback to an unplaced trim is for reading a placed
        // face, not evidence that this occurrence already has a trim.
        if edge_data
            .representations
            .iter()
            .any(|r| r.surface() == Some(data.surface) && r.location() == Some(edge.location()))
        {
            continue;
        }
        let Some(EdgeRepr::Curve3d { curve, range, .. }) = edge_data.curve3d() else {
            continue;
        };
        let Some(geometry) = model.geometry().curve(*curve).cloned() else {
            continue;
        };
        use ogeom_geom::Transformable as _;
        let placed = geometry.transformed(&edge.transform(model.datums())?, tol)?;
        // A plane's closed forms project the curve rather than test that it
        // lies there, so where a fit could take over, the projection stands
        // only if its lift meets the curve within the edge's tolerance at
        // the same parameter, the measure `check` holds it to.
        let exact = ogeom_intersect::exact_pcurve_of(&placed, &surface, tol).filter(|exact| {
            !fit || crate::pcurve_fit::lifted_gap(
                (&placed, *range),
                (exact, *range),
                &surface,
                true,
                tol,
            )
            .is_ok_and(|gap| gap <= edge_data.tolerance.get().max(tol.confusion()))
        });
        let pcurve = match exact {
            Some(exact) => exact,
            None if fit => {
                fitted_where_bare(model, &edge, &edge_data, (&placed, *range), &surface, tol)?
            }
            None => continue,
        };
        attach_pcurve(
            model,
            &edge,
            pcurve,
            data.surface,
            edge.location().clone(),
            *range,
        )?;
    }
    Ok(())
}

/// The pcurve of a bare edge with no closed form, fitted at the curve's
/// own parameters, the edge and its vertices widened to the fit's
/// measured miss.
fn fitted_where_bare(
    model: &mut Model,
    edge: &Shape,
    edge_data: &EdgeData,
    (curve, range): (&Curve, (f64, f64)),
    surface: &SurfaceGeometry,
    tol: Tolerances,
) -> OgeomResult<ogeom_geom::PlanarCurve> {
    let reach = edge_data.tolerance.get().max(tol.confusion());
    let fitted =
        match crate::pcurve_fit::fit_projected_pcurve_within(curve, range, surface, reach, tol)? {
            crate::pcurve_fit::CappedFit::Fitted((fitted, ..)) => fitted,
            crate::pcurve_fit::CappedFit::TooFar(off) => ogeom_bail!(
                Construction,
                "an edge of the face sits {off:.2e} off its surface, outside the edge's \
                 tolerance of {reach:.2e}, so it has no trim there"
            ),
        };
    // Held to the same parameter, the stricter of the two measures `check`
    // takes, so the width holds whether or not the edge claims it.
    let gap = crate::pcurve_fit::lifted_gap((curve, range), (&fitted, range), surface, true, tol)?;
    if gap > tol.confusion() {
        // The edge owns the miss, and so must the vertices that bound it:
        // the containment rule.
        let widened = ogeom_core::Tolerance::new_in(gap + tol.confusion(), tol)?;
        model.widen(edge, widened)?;
        if let Some((a, b)) = edge_vertices(model, edge)? {
            model.widen(&a, widened)?;
            model.widen(&b, widened)?;
        }
    }
    Ok(fitted)
}

/// Attach a pcurve to an edge, describing it in a surface's parameter space.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if `edge` is not
/// an edge; [`OgeomError::Dangling`](ogeom_core::OgeomError::Dangling) if it does not
/// resolve.
pub fn attach_pcurve(
    model: &mut Model,
    edge: &Shape,
    pcurve: ogeom_geom::PlanarCurve,
    surface: ogeom_topo::SurfaceId,
    location: Location,
    range: (f64, f64),
) -> OgeomResult<()> {
    if model.kind_of(edge)? != ShapeType::Edge {
        ogeom_bail!(Construction, "pcurves attach to edges");
    }
    let id = model.geometry_mut().add_pcurve(pcurve);
    let Some(node) = model.node_mut(edge) else {
        ogeom_bail!(Dangling, "edge is not in this model");
    };
    let ogeom_topo::NodeData::Edge(data) = node.data_mut() else {
        ogeom_bail!(Construction, "edge node holds no edge data");
    };
    data.add(EdgeRepr::PCurve {
        curve: id,
        surface,
        location,
        range,
    });
    Ok(())
}

/// Attach a seam representation to an edge: one pcurve per side of a closed
/// surface's join.
///
/// The counterpart of [`attach_pcurve`] for the edge that bounds one face
/// twice: up one side of the parameter rectangle and down the other. Which
/// pcurve applies to an occurrence is decided by that occurrence's
/// orientation, which is the only thing distinguishing the two.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if `edge` is not
/// an edge; [`OgeomError::Dangling`](ogeom_core::OgeomError::Dangling) if it is not in
/// this model.
pub fn attach_seam(
    model: &mut Model,
    edge: &Shape,
    forward: ogeom_geom::PlanarCurve,
    reversed: ogeom_geom::PlanarCurve,
    surface: ogeom_topo::SurfaceId,
    location: Location,
    range: (f64, f64),
) -> OgeomResult<()> {
    if model.kind_of(edge)? != ShapeType::Edge {
        ogeom_bail!(Construction, "seams attach to edges");
    }
    let forward = model.geometry_mut().add_pcurve(forward);
    let reversed = model.geometry_mut().add_pcurve(reversed);
    let Some(node) = model.node_mut(edge) else {
        ogeom_bail!(Dangling, "edge is not in this model");
    };
    let ogeom_topo::NodeData::Edge(data) = node.data_mut() else {
        ogeom_bail!(Construction, "edge node holds no edge data");
    };
    data.add(EdgeRepr::Seam {
        forward,
        reversed,
        surface,
        location,
        range,
    });
    Ok(())
}
