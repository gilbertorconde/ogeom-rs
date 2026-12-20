//! Polygons and wires, and how a wire closes and turns.

use super::*;

/// Build a wire of straight segments through a sequence of points.
///
/// `closed` adds a final segment back to the first point, and does it by
/// naming the *first vertex again* rather than making a coincident second one,
/// which is what keeps the wire closed under [`is_wire_closed`] rather than
/// merely looking closed.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if there are fewer
/// than two points, fewer than three for a closed polygon, if consecutive
/// points coincide within tolerance (a zero-length edge is not an edge), or if
/// a closed polygon's ends do not meet.
pub fn make_polygon(
    model: &mut Model,
    points: &[Point],
    closed: bool,
    tol: Tolerances,
) -> OgeomResult<Built> {
    let least = if closed { 3 } else { 2 };
    if points.len() < least {
        ogeom_bail!(
            Construction,
            "a {} polygon needs at least {least} points, got {}",
            if closed { "closed" } else { "open" },
            points.len()
        );
    }
    for i in 1..points.len() {
        if points[i].is_equal(points[i - 1], tol) {
            ogeom_bail!(
                Construction,
                "points {} and {i} coincide, so the edge between them has no \
                 length",
                i - 1
            );
        }
    }
    // Whether or not `closed` was asked for. A caller that repeated the first
    // point at the end wants a loop, and building it as written would give the
    // wire two vertices in the same place, which every later boundary walk
    // treats as a gap that happens to be zero wide. `closed` produces the loop
    // by naming the first vertex again, which is the thing that actually
    // closes.
    if points[0].is_equal(points[points.len() - 1], tol) {
        ogeom_bail!(
            Construction,
            "the first and last points coincide; pass `closed` and drop the \
             repeat, or the wire gets two vertices in one place rather than a \
             closed loop"
        );
    }

    let mut vertices: Vec<Shape> = Vec::with_capacity(points.len());
    for point in points {
        vertices.push(model.add_vertex(VertexData::new_in(*point, tol)));
    }

    let mut edges = Vec::with_capacity(points.len());
    let segments = if closed {
        points.len()
    } else {
        points.len() - 1
    };
    for i in 0..segments {
        let (from, to) = (points[i], points[(i + 1) % points.len()]);
        let curve: Curve = ogeom_geom::LineCurve::segment(from, to, tol)?.into();
        edges.push(
            make_edge_between(
                model,
                curve,
                (0.0, from.distance(to)),
                &vertices[i],
                // The closing segment names the first vertex again rather than
                // a second one at the same place.
                &vertices[(i + 1) % points.len()],
                tol,
            )?
            .shape,
        );
    }
    make_wire(model, &edges, tol)
}

/// The plane a shape lies in, if it lies in one.
///
/// Fitted to the shape's geometry and then *checked*: the fit always produces a
/// plane, and the answer is only useful if every sample is within tolerance of
/// it. `None` means the shape is not planar, which is a fact about the shape
/// rather than a failure.
///
/// Curved edges are sampled along their length, not only at their ends. A
/// circular arc's endpoints lie in a great many planes that the arc does not.
/// A spline contributes samples from each knot span inside the edge.
///
/// # Errors
///
/// [`OgeomError::Dangling`](ogeom_core::OgeomError::Dangling) if a handle fails to
/// resolve.
pub fn find_plane(
    model: &Model,
    shape: &Shape,
    tol: Tolerances,
) -> OgeomResult<Option<ogeom_math::Plane>> {
    let points = sample_shape(model, shape, tol)?;
    if points.len() < 3 {
        return Ok(None);
    }
    let Some((centroid, normal)) = crate::measure::least_squares_plane(&points, tol) else {
        return Ok(None);
    };
    // Fitting always yields a plane. Whether the shape is *in* it is the
    // question, and it is answered by measuring, not by having fitted.
    let reach = tol.confusion().max(
        points
            .iter()
            .map(|p| normal.dot_vector(*p - centroid).abs())
            .fold(0.0_f64, f64::max),
    );
    if reach > tol.confusion() {
        return Ok(None);
    }
    Ok(Some(ogeom_math::Plane::new(ogeom_math::Frame::about(
        centroid, normal,
    ))))
}

/// Points along a shape's geometry: every vertex, and every curved edge sampled
/// along its length.
fn sample_shape(model: &Model, shape: &Shape, tol: Tolerances) -> OgeomResult<Vec<Point>> {
    const ALONG_EDGE: u32 = 8;

    let mut points = Vec::new();
    for vertex in ogeom_topo::explore_unique(model, shape, ShapeType::Vertex)? {
        if let Some(data) = model.node(&vertex).and_then(|n| n.data().as_vertex()) {
            points.push(vertex.transform(model.datums())?.apply(data.point));
        }
    }
    for edge in ogeom_topo::explore_unique(model, shape, ShapeType::Edge)? {
        let Some(walk) = edge_walk(model, &edge)? else {
            continue;
        };
        let (lo, hi) = walk.range;
        if let Curve::BSpline(spline) = walk.curve {
            sample_spline(spline, walk.range, tol, |p| {
                points.push(walk.placement.apply(p))
            })?;
            continue;
        }
        if matches!(walk.curve, Curve::Line(_)) {
            continue;
        }
        for i in 1..ALONG_EDGE {
            let t = f64::from(i) / f64::from(ALONG_EDGE);
            points.push(
                walk.placement
                    .apply(walk.curve.point_at(lo + (hi - lo) * t, tol)?),
            );
        }
    }
    Ok(points)
}

/// On a degree-p span, signed distance to a plane times weight is a
/// polynomial of degree at most p. Its values at p+1 distinct parameters
/// determine it. Adjacent spans share the sample at their common knot.
fn sample_spline(
    spline: &ogeom_geom::BSplineCurve,
    (lo, hi): (f64, f64),
    tol: Tolerances,
    mut add: impl FnMut(Point),
) -> OgeomResult<()> {
    let knots = spline.knots().knots();
    let degree = spline.knots().degree();
    // The topological vertex can differ from the curve end at a weld.
    add(spline.point_at(lo, tol)?);
    let mut sample = |mut a: f64, end: f64| -> OgeomResult<()> {
        let interior = &knots[knots.partition_point(|&k| k <= a)..];
        for b in interior
            .iter()
            .copied()
            .take_while(|&k| k < end)
            .chain([end])
        {
            if b <= a {
                continue;
            }
            for i in 1..degree {
                #[allow(
                    clippy::cast_precision_loss,
                    reason = "indices within one spline degree"
                )]
                let t = i as f64 / degree as f64;
                add(spline.point_at(a + (b - a) * t, tol)?);
            }
            add(spline.point_at(b, tol)?);
            a = b;
        }
        Ok(())
    };
    if spline.is_periodic() {
        let (start, end) = spline.domain();
        if hi - lo >= end - start {
            return sample(start, end);
        }
        let a = spline.normalize_parameter(lo, tol)?;
        let b = spline.normalize_parameter(hi, tol)?;
        if a > b {
            sample(a, end)?;
            return sample(start, b);
        }
        return sample(a, b);
    }
    sample(lo, hi)
}

struct EdgeWalk<'a> {
    curve: &'a Curve,
    range: (f64, f64),
    placement: ogeom_math::Transform,
    reversed: bool,
}

/// Read the range in the basis curve's own parameters so its knots are
/// usable even through a reversed trim. Keep placement off the geometry.
fn edge_walk<'a>(model: &'a Model, edge: &Shape) -> OgeomResult<Option<EdgeWalk<'a>>> {
    let Some(EdgeRepr::Curve3d {
        curve,
        location,
        range,
    }) = model
        .node(edge)
        .and_then(|n| n.data().as_edge())
        .and_then(|d| d.curve3d())
    else {
        return Ok(None);
    };
    let Some(mut curve) = model.geometry().curve(*curve) else {
        return Ok(None);
    };
    let mut placement = edge.transform(model.datums())?;
    if !location.is_identity() {
        placement = placement * location.composed(model.datums())?;
    }
    let (mut lo, mut hi) = *range;
    let mut reversed = edge.orientation() == ogeom_topo::Orientation::Reversed;
    while let Curve::Trimmed(trim) = curve {
        if trim.is_reversed() {
            let (a, b) = trim.domain();
            (lo, hi) = (a + b - hi, a + b - lo);
            reversed = !reversed;
        }
        curve = trim.basis();
    }
    Ok(Some(EdgeWalk {
        curve,
        range: (lo, hi),
        placement,
        reversed,
    }))
}

/// Build a wire from edges that meet end to end.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if a child is not
/// an edge, the list is empty, or consecutive edges do not share a vertex.
pub fn make_wire(model: &mut Model, edges: &[Shape], tol: Tolerances) -> OgeomResult<Built> {
    if edges.is_empty() {
        ogeom_bail!(Construction, "a wire needs at least one edge");
    }
    check_connected(model, edges, tol)?;

    let wire = model.add_wire(edges)?;
    let mut history = History::new();
    for edge in edges {
        // The edges are not consumed: they are shared, and an edge between two
        // faces belongs to both wires. Reporting them modified into the wire
        // would claim the edge ceased to exist.
        history.generate(edge, wire.clone());
    }
    Ok(Built::new(wire, history))
}

/// Verify that consecutive edges share a vertex.
fn check_connected(model: &Model, edges: &[Shape], tol: Tolerances) -> OgeomResult<()> {
    let mut ends: Vec<Option<(Shape, Shape)>> = Vec::with_capacity(edges.len());
    for edge in edges {
        ends.push(edge_vertices(model, edge)?);
    }
    for i in 0..edges.len().saturating_sub(1) {
        let (Some((_, end)), Some((next_start, _))) = (&ends[i], &ends[i + 1]) else {
            // An unbounded edge cannot be shown to join anything, and pretending
            // otherwise is worse than saying so.
            ogeom_bail!(
                Construction,
                "edge {i} or {} has no bounding vertices, so the wire cannot be \
                 shown to connect",
                i + 1
            );
        };
        if !end.is_same(next_start)
            && !model.same_position(end, next_start, tol)?
            && !one_point(model, end, next_start, tol)?
        {
            if diag::enabled(Channel::Wire)
                && let (Some(a), Some(b)) = (
                    model.node(end).and_then(|n| n.data().as_vertex().cloned()),
                    model
                        .node(next_start)
                        .and_then(|n| n.data().as_vertex().cloned()),
                )
            {
                ogeom_core::diag!(
                    Channel::Wire,
                    "WIRE GAP: {:?} (tol {:.2e}) vs {:?} (tol {:.2e}), gap {:.3e}",
                    a.point,
                    a.tolerance.get(),
                    b.point,
                    b.tolerance.get(),
                    a.point.distance(b.point)
                );
            }
            ogeom_bail!(
                Construction,
                "edge {i} ends where edge {} does not begin; a wire whose edges \
                 do not meet leaves a gap in every face built on it",
                i + 1
            );
        }
    }
    Ok(())
}

/// Whether a wire's walk returns to where it starts: its last edge, in
/// traversal order, ends at its first edge's start. The answer is the same
/// for a wire and its reverse.
///
/// # Errors
///
/// As [`edge_vertices`].
pub fn is_wire_closed(model: &Model, wire: &Shape, tol: Tolerances) -> OgeomResult<bool> {
    let edges = model.ordered_children_of(wire)?;
    let (Some(first), Some(last)) = (edges.first(), edges.last()) else {
        return Ok(false);
    };
    let (Some((start, _)), Some((_, end))) =
        (edge_vertices(model, first)?, edge_vertices(model, last)?)
    else {
        return Ok(false);
    };
    Ok(start.is_same(&end)
        || model.same_position(&start, &end, tol)?
        || one_point(model, &start, &end, tol)?)
}

/// Whether two occurrences of one vertex node land on one point: a vertex
/// on a revolution's axis, turned, is itself under another placement.
pub(crate) fn one_point(model: &Model, a: &Shape, b: &Shape, tol: Tolerances) -> OgeomResult<bool> {
    if a.node() != b.node() {
        return Ok(false);
    }
    let Some(data) = model.node(a).and_then(|n| n.data().as_vertex()) else {
        return Ok(false);
    };
    let pa = a.transform(model.datums())?.apply(data.point);
    let pb = b.transform(model.datums())?.apply(data.point);
    Ok(pa.distance(pb) <= data.tolerance.get().max(tol.confusion()))
}

/// A fresh wire walking `wire`'s edges the other way round.
pub(crate) fn walked_back(model: &mut Model, wire: &Shape, tol: Tolerances) -> OgeomResult<Shape> {
    let edges = model.ordered_children_of(&wire.reversed())?;
    Ok(make_wire(model, &edges, tol)?.shape)
}

/// How a wire turns about `axis`: twice the area it encloses projected
/// square to the axis, signed by the right-hand rule.
pub(crate) fn wire_turn(
    model: &Model,
    wire: &Shape,
    axis: ogeom_math::Vector,
    tol: Tolerances,
) -> OgeomResult<f64> {
    edges_turn(model, &model.ordered_children_of(wire)?, axis, tol)
}

/// How a closed walk of edge occurrences turns about `axis`: twice the
/// area it encloses projected square to the axis, signed by the right-hand
/// rule. Each edge contributes its chord and the signed area between
/// chord and curve, so splitting a curved edge preserves its turn.
///
/// # Errors
///
/// As the model's placements and the curves' evaluation and integration.
pub fn edges_turn(
    model: &Model,
    edges: &[Shape],
    axis: ogeom_math::Vector,
    tol: Tolerances,
) -> OgeomResult<f64> {
    use ogeom_math::Vector;

    let mut anchor = None;
    let mut last = Vector::ZERO;
    let mut turn = 0.0;
    for edge in edges {
        let Some(EdgeWalk {
            curve: geometry,
            range: (lo, hi),
            placement,
            reversed,
        }) = edge_walk(model, edge)?
        else {
            continue;
        };
        let p = geometry.point_at(lo, tol)?;
        let q = geometry.point_at(hi, tol)?;
        let (start, end) = if reversed { (q, p) } else { (p, q) };
        let start = placement.apply(start);
        let origin = *anchor.get_or_insert(start);
        let (a, b) = (start - origin, placement.apply(end) - origin);
        // Bridge any gap at a welded vertex. Closing back to the first
        // point contributes zero about that point.
        turn += (last.cross(a) + a.cross(b)).dot(axis);
        last = b;

        // A circular or elliptical segment is its sector less the
        // triangle at the centre. Transform both vectors so a mirrored
        // placement reverses the sign and a scale enters twice.
        let segment = |frame: ogeom_math::Frame, radii: f64, backwards: bool| {
            let x = placement.apply_vector(frame.x().vector());
            let y = placement.apply_vector(frame.y().vector());
            let angle = if backwards { lo - hi } else { hi - lo };
            x.cross(y).dot(axis) * radii * (angle - angle.sin())
        };
        let extra = match geometry {
            Curve::Line(_) => continue,
            Curve::Circle(c) => segment(
                c.circle().frame(),
                c.circle().radius().powi(2),
                c.is_reversed(),
            ),
            Curve::Ellipse(e) => {
                let ellipse = e.ellipse();
                segment(
                    ellipse.frame(),
                    ellipse.major_radius() * ellipse.minor_radius(),
                    e.is_reversed(),
                )
            }
            _ => curve_segment_turn(geometry, (lo, hi), p, q, placement, axis, tol)?,
        };
        turn += if reversed { -extra } else { extra };
    }
    Ok(turn)
}

/// About the first point the return chord contributes zero. Work in
/// local coordinates before placement to avoid subtracting translations.
fn curve_segment_turn(
    curve: &Curve,
    (lo, hi): (f64, f64),
    p: Point,
    q: Point,
    placement: ogeom_math::Transform,
    axis: ogeom_math::Vector,
    tol: Tolerances,
) -> OgeomResult<f64> {
    let integrand = |t| {
        let (offset, tangent) = match curve {
            Curve::BSpline(s) => spline_turn_vectors(s, t, p, tol)?,
            _ => (curve.point_at(t, tol)? - p, curve.d1_at(t, tol)?),
        };
        Ok(placement
            .apply_vector(offset)
            .cross(placement.apply_vector(tangent))
            .dot(axis))
    };
    let spline = match curve {
        Curve::BSpline(s) => Some((s.knots(), s.is_rational())),
        _ => None,
    };
    let scale = || {
        let mid = curve.point_at(lo.midpoint(hi), tol)?;
        let span = placement
            .apply_vector(q - p)
            .square_magnitude()
            .max(placement.apply_vector(mid - p).square_magnitude());
        Ok(span * axis.magnitude())
    };
    let integrate = |range| crate::planar_faces::integrate_turn(range, spline, scale, integrand);
    // A periodic edge can cross the seam. Integrate inside the knot
    // domain, counting complete turns before the signed remainder.
    if spline.is_some() && curve.is_periodic() {
        let (a, b) = curve.domain();
        if lo < a || hi > b {
            let start = curve.normalize_parameter(lo, tol)?;
            let end = curve.normalize_parameter(hi, tol)?;
            let turns = ((hi - lo - (end - start)) / (b - a)).round();
            let whole = if turns == 0.0 {
                0.0
            } else {
                turns * integrate((a, b))?
            };
            return Ok(whole + integrate((start, end))?);
        }
    }
    integrate((lo, hi))
}

/// For a short trim, subtracting the chord start after evaluating the
/// curve puts world-coordinate roundoff into every quadrature sample.
/// Shift the homogeneous poles first. For the resulting offset A/W,
/// the term in W' is parallel to A and drops out of the cross product.
fn spline_turn_vectors(
    spline: &ogeom_geom::BSplineCurve,
    t: f64,
    start: Point,
    tol: Tolerances,
) -> OgeomResult<(ogeom_math::Vector, ogeom_math::Vector)> {
    use ogeom_math::Vector;

    let t = spline.normalize_parameter(t, tol)?;
    let knots = spline.knots();
    let span = knots.span_unchecked(t);
    let basis = knots.basis_derivatives(span, t, 1);
    let poles = &spline.control_points()[span - knots.degree()..=span];
    let mut a = Vector::ZERO;
    let mut da = Vector::ZERO;
    let mut w = 0.0;
    for (i, pole) in poles.iter().enumerate() {
        let shifted = Vector::new(
            (-pole.weight).mul_add(start.x, pole.scaled.x),
            (-pole.weight).mul_add(start.y, pole.scaled.y),
            (-pole.weight).mul_add(start.z, pole.scaled.z),
        );
        a += shifted * basis[0][i];
        da += shifted * basis[1][i];
        w += pole.weight * basis[0][i];
    }
    if w.abs() <= tol.confusion() {
        ogeom_bail!(Numeric, "rational evaluation produced a vanishing weight");
    }
    let inv = w.recip();
    Ok((a * inv, da * inv))
}
