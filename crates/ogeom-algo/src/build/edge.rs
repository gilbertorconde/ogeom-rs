//! Vertices and edges, and the curves an edge's occurrences stand on.

use super::*;

/// Add a vertex at `point`.
pub fn make_vertex(model: &mut Model, point: Point) -> Built {
    let tol = model.tolerances();
    Built::from_nothing(model.add_vertex(VertexData::new_in(point, tol)))
}

/// Build an edge on `curve`, bounded by its own endpoints.
///
/// Creates the two bounding vertices from the curve's ends, so the edge's
/// topology and its geometry cannot disagree about where it starts and stops. A
/// closed curve gets one vertex named twice, which is what keeps "walk to the
/// end" meaningful for a full circle.
///
/// # Errors
///
/// [`OgeomError::Domain`](ogeom_core::OgeomError::Domain) if `range` leaves the curve's
/// domain, and [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if it
/// is empty.
pub fn make_edge(
    model: &mut Model,
    curve: Curve,
    range: (f64, f64),
    tol: Tolerances,
) -> OgeomResult<Built> {
    let (lo, hi) = range;
    if !lo.is_finite() || !hi.is_finite() || hi <= lo + tol.parametric() {
        ogeom_bail!(Construction, "edge range [{lo}, {hi}] is empty");
    }
    let start = curve.point_at(lo, tol)?;
    let end = curve.point_at(hi, tol)?;

    let start_vertex = model.add_vertex(VertexData::new_in(start, tol));
    // A closed edge names one vertex twice rather than two coincident ones:
    // two would leave the wire looking open at the join.
    let end_vertex = if start.is_equal(end, tol) {
        start_vertex.clone()
    } else {
        model.add_vertex(VertexData::new_in(end, tol))
    };

    let id = model.geometry_mut().add_curve(curve);
    let data = EdgeData::on_curve_in(id, Location::identity(), range, tol);
    let edge = model.add_edge(data, &[start_vertex.clone(), end_vertex.clone()])?;

    model.set_derived(
        &start_vertex,
        std::slice::from_ref(&edge),
        roles::EDGE_START,
    )?;
    if !end_vertex.is_same(&start_vertex) {
        model.set_derived(&end_vertex, std::slice::from_ref(&edge), roles::EDGE_END)?;
    }

    let mut history = History::new();
    history.generate(&edge, start_vertex);
    if !end_vertex.is_same(&edge) {
        history.generate(&edge, end_vertex);
    }
    Ok(Built::new(edge, history))
}

/// Build an edge between two existing vertices, on `curve`.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if either shape is
/// not a vertex, the curve's ends do not reach them within tolerance, or
/// the curve is a circle or an ellipse so large, or so far out, that
/// rounding in evaluating it exceeds the confusion distance.
pub fn make_edge_between(
    model: &mut Model,
    curve: Curve,
    range: (f64, f64),
    from: &Shape,
    to: &Shape,
    tol: Tolerances,
) -> OgeomResult<Built> {
    for v in [from, to] {
        if model.kind_of(v)? != ShapeType::Vertex {
            ogeom_bail!(Construction, "an edge is bounded by vertices");
        }
    }
    evaluable_to_confusion(&curve, tol)?;
    // The geometry has to actually reach the vertices it claims to join. An
    // edge whose curve stops short leaves a gap that only shows up later, in
    // whatever first tries to walk the boundary.
    let ends = [(range.0, from), (range.1, to)];
    for (parameter, vertex) in ends {
        let Some(node) = model.node(vertex) else {
            ogeom_bail!(Dangling, "vertex is not in this model");
        };
        let Some(data) = node.data().as_vertex() else {
            ogeom_bail!(Construction, "vertex node holds no point");
        };
        // Through the vertex's own placement, not against its stored point. A
        // vertex is a triple like any other shape, and the same node appears at
        // different places: the two ends of a prism are one vertex twice.
        // Comparing against the stored point would put both ends at the origin
        // of the placement and reject every edge that joins them.
        let placed = vertex.transform(model.datums())?.apply(data.point);
        let on_curve = curve.point_at(parameter, tol)?;
        let reach = data.tolerance.get().max(tol.confusion());
        if !on_curve.is_within(placed, reach) {
            ogeom_core::diag!(
                Channel::Edge,
                "EDGE MISS range {range:?} at {parameter}: curve {on_curve:?} vertex {placed:?} kind {}",
                match &curve {
                    Curve::Line(_) => "line",
                    Curve::Circle(_) => "circle",
                    Curve::BSpline(b) =>
                        if b.degree() == 1 {
                            "bspline-1"
                        } else {
                            "bspline"
                        },
                    _ => "other",
                }
            );
            ogeom_bail!(
                Construction,
                "curve at {parameter} is {} from the vertex it should meet, \
                 outside its tolerance of {reach}",
                on_curve.distance(placed)
            );
        }
    }

    let id = model.geometry_mut().add_curve(curve);
    let data = EdgeData::on_curve_in(id, Location::identity(), range, tol);
    let edge = model.add_edge(data, &[from.clone(), to.clone()])?;
    Ok(Built::from_nothing(edge))
}

/// Refuses a circle or an ellipse so large, or so far out, that rounding
/// in evaluating it exceeds the confusion distance. A conic's points are
/// its centre plus its radii turned, so each carries a rounding error of a
/// few units in the last place of the larger of the two: past the
/// confusion distance, no point of the curve, its ends included, can be
/// placed to it, and every boundary walk over the edge reads noise as
/// crossings.
fn evaluable_to_confusion(curve: &Curve, tol: Tolerances) -> OgeomResult<()> {
    let (centre, radius) = match curve {
        Curve::Circle(c) => (c.circle().centre(), c.circle().radius()),
        Curve::Ellipse(e) => (e.ellipse().centre(), e.ellipse().major_radius()),
        _ => return Ok(()),
    };
    let noise = 4.0 * f64::EPSILON * (centre.to_vector().magnitude() + radius);
    if noise > tol.confusion() {
        ogeom_bail!(
            Construction,
            "a conic of radius {radius:.3e} about a centre {:.3e} from the origin \
             cannot be evaluated to the confusion distance of {:.1e}: rounding \
             alone moves its points by up to {noise:.1e}",
            centre.to_vector().magnitude(),
            tol.confusion()
        );
    }
    Ok(())
}

/// The vertices an edge runs between, in the direction it is traversed.
///
/// A reversed edge runs the other way, so its start is its stored second
/// bound. Every caller that walks a boundary needs this, and getting it from
/// the raw children instead is how a wire ends up appearing disconnected.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if `edge` is not
/// an edge.
pub fn edge_vertices(model: &Model, edge: &Shape) -> OgeomResult<Option<(Shape, Shape)>> {
    if model.kind_of(edge)? != ShapeType::Edge {
        ogeom_bail!(Construction, "expected an edge");
    }
    let bounds = model.children_of(edge)?;
    let (first, last) = match bounds.len() {
        0 => return Ok(None),
        1 => (bounds[0].clone(), bounds[0].clone()),
        _ => (bounds[0].clone(), bounds[bounds.len() - 1].clone()),
    };
    Ok(Some(
        if edge.orientation() == ogeom_topo::Orientation::Reversed {
            (last, first)
        } else {
            (first, last)
        },
    ))
}

/// An edge occurrence's curve where the occurrence stands, and the range of
/// it the edge covers; `None` for an edge with no curve in space.
///
/// The curve is moved by the curve's own location and then by the
/// occurrence's, so a reader building geometry from it builds it where the
/// edge is. A placement with a scale rescales a length-parameterized
/// curve's domain, and the range is carried with it. An unplaced edge's
/// curve comes back as stored.
///
/// # Errors
///
/// [`OgeomError::Dangling`](ogeom_core::OgeomError::Dangling) if the edge,
/// its curve or a datum is not in `model`; as
/// [`Transformable::transformed`](ogeom_geom::Transformable::transformed).
pub fn placed_edge_curve(
    model: &Model,
    edge: &Shape,
    tol: Tolerances,
) -> OgeomResult<Option<(Curve, (f64, f64))>> {
    use ogeom_geom::Transformable as _;
    let Some(data) = model.node(edge).and_then(|n| n.data().as_edge()) else {
        ogeom_bail!(Dangling, "edge is not in this model");
    };
    let Some(EdgeRepr::Curve3d {
        curve,
        location,
        range,
    }) = data.curve3d()
    else {
        return Ok(None);
    };
    let Some(stored) = model.geometry().curve(*curve) else {
        ogeom_bail!(Dangling, "curve is not in this model");
    };
    if location.is_identity() && edge.location().is_identity() {
        return Ok(Some((stored.clone(), *range)));
    }
    let placement = edge.transform(model.datums())? * location.composed(model.datums())?;
    let placed = stored.transformed(&placement, tol)?;
    let (from, to) = (stored.domain(), placed.domain());
    let range = (
        ogeom_geom::carried(range.0, from, to),
        ogeom_geom::carried(range.1, from, to),
    );
    Ok(Some((placed, range)))
}

/// An edge's curve where its occurrence places it in the face it bounds,
/// for a pcurve on that face's surface: `edge` is the occurrence as the
/// face's wire holds it. The pcurve runs on the edge's own parameter, so an
/// occurrence placed with a scale, which carries the curve to another
/// parameter, is refused.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if the
/// edge has no curve in space or its placement rescales its parameter; as
/// [`placed_edge_curve`].
pub(crate) fn charted_edge_curve(
    model: &Model,
    edge: &Shape,
    tol: Tolerances,
) -> OgeomResult<(Curve, (f64, f64))> {
    let Some((curve, range)) = placed_edge_curve(model, edge, tol)? else {
        ogeom_bail!(Construction, "a face edge has no 3D curve");
    };
    let stored = model
        .node(edge)
        .and_then(|n| n.data().as_edge())
        .and_then(EdgeData::curve3d)
        .and_then(EdgeRepr::range);
    if stored != Some(range) {
        ogeom_bail!(
            Construction,
            "an edge placed with a scale runs on another parameter than its \
             curve; bake its placement before charting it on a face"
        );
    }
    Ok((curve, range))
}
