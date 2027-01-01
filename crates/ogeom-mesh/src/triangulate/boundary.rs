//! One wire's boundary ring and its edges' samples, refined in the chart.

use super::*;

/// How far a vertex stands off a face, against the chord, before the mesh
/// keeps the face on its surface beside it: a tenth. Under that the tilt
/// it gives a face is within what the chord allows anyway, and a point
/// added nearer than that only crowds the mesh with slivers.
pub(super) const LOOSE_SHARE: f64 = 0.1;

/// The least step in from a loose vertex an edge takes, against the edge's
/// length.
const STEP_FLOOR: f64 = 1e-5;

/// The boundary of one wire, in the face's parameter space.
///
/// Each edge is drawn at its own polyline's points ([`edge_polyline`]) and
/// its pcurve evaluated at their parameters, so two faces sharing the edge
/// agree on where its points are.
/// With `in_chart`, each edge's samples are also refined until its chords
/// keep to its pcurve in the chart ([`refine_in_chart`]): a ring to place
/// points against rather than to weld a mesh along.
/// No edge steps in beside a vertex in `unstepped` (see [`Unstepped`]).
#[allow(
    clippy::too_many_arguments,
    reason = "the walk's settings, each read once"
)]
pub(super) fn boundary_ring(
    model: &Model,
    wire: &Shape,
    surface: ogeom_topo::SurfaceId,
    (placement, to_chart): (&ogeom_math::Transform, &ogeom_math::Transform),
    deflection: Deflection,
    finer: &EdgeChords,
    unstepped: &Unstepped,
    in_chart: bool,
    tol: Tolerances,
) -> OgeomResult<WalkedRing> {
    let mut ring: Vec<Point2> = Vec::new();
    let mut anchors: Vec<Option<Point>> = Vec::new();
    // Ambiguous folds: where an edge was translated a whole period to
    // continue the walk from a start that already coincided modulo the
    // period; the fold was one of two defensible choices, recorded so a
    // mis-wound ring can be unwound.
    let mut folds: Vec<(usize, f64)> = Vec::new();
    // Half-period jumps whose side could not be decided when walked.
    let mut ties: Vec<usize> = Vec::new();
    let mut met = true;
    let mut short = Shortfalls::default();
    // A sized deflection is the caller's, measured in space; an unsized one
    // is already in the face's own frame, so its chart is read unplaced.
    let chart_placement = if deflection.sized() {
        placement
    } else {
        &ogeom_math::Transform::IDENTITY
    };
    // Whether the ring's first and last points are vertices drawn one step
    // past their curves' ends.
    let mut stepped_ring = [false; 2];
    // Stepped vertices drawn at their feet, by their place in the ring, with
    // the curve's end each would stand at instead.
    let mut at_feet: Vec<(usize, Point2)> = Vec::new();
    // Whether each chart direction comes back on itself, as every reader
    // of the rings folds by. Asked once here: closure on a spline is a
    // walk down a control column, too costly to repeat at every edge of
    // every face.
    let (wraps_u, wraps_v) = model
        .geometry()
        .surface(surface)
        .map_or((false, false), |g| {
            let (u, v) = super::chart_periods(g, tol);
            (u.is_some(), v.is_some())
        });

    // Start the walk off a seam if the wire allows it: a seam's side is
    // chosen by continuity with the point already walked to, and continuity
    // needs something to continue from. The ring is cyclic, so rotating the
    // walk changes nothing it reports.
    let mut children = model.ordered_children_of(wire)?;
    let is_seam = |model: &Model, e: &Shape| -> bool {
        model
            .node(e)
            .and_then(|n| n.data().as_edge())
            .and_then(|d| d.pcurve_for(surface, e.location()))
            .is_some_and(|r| matches!(r, EdgeRepr::Seam { .. }))
    };
    if let Some(start) = children.iter().position(|e| !is_seam(model, e)) {
        children.rotate_left(start);
    }

    // The column each seam edge's first traversal effectively walked (after
    // folding), and whether its two sides differ in u or in v. A seam bounds
    // its face twice, and the two traversals must bracket the ring exactly
    // one period apart; the walk checks the second against this record.
    let mut seam_walked: ogeom_core::FastMap<ogeom_topo::TShapeId, Point2> =
        ogeom_core::FastMap::default();

    for edge in children {
        let Some(node) = model.node(&edge) else {
            ogeom_bail!(Dangling, "edge is not in this model");
        };
        let NodeData::Edge(data) = node.data() else {
            ogeom_bail!(Construction, "edge node holds no edge data");
        };
        // Whether this edge is a seam, and if so whether its two sides
        // differ in u (true) or in v.
        let mut seam: Option<bool> = None;
        let (pcurve_id, pcurve_range) = match data.pcurve_for(surface, edge.location()) {
            Some(EdgeRepr::PCurve { curve, range, .. }) => (*curve, *range),
            // A seam edge runs along a closed surface's join and bounds its
            // face twice: up one side of the parameter rectangle and down
            // the other. Which side this occurrence takes is decided by the
            // ring itself: the side whose oriented start continues the point
            // already walked to. Orientation flags cannot answer it (a
            // reversed face flips every occurrence while the chart columns
            // stay where they were built), but the chart can.
            Some(EdgeRepr::Seam {
                forward,
                reversed,
                range,
                ..
            }) => {
                let (f, r) = (*forward, *reversed);
                let side_start = |id: ogeom_topo::PCurveId| -> Option<Point2> {
                    model.geometry().pcurve(id)?.point_at(range.0, tol).ok()
                };
                seam = Some(match (side_start(f), side_start(r)) {
                    (Some(a), Some(b)) => (a.x - b.x).abs() >= (a.y - b.y).abs(),
                    _ => true,
                });
                let picked = if let Some(last) = ring.last().copied() {
                    let start_of = |id: ogeom_topo::PCurveId| -> Option<Point2> {
                        let pc = model.geometry().pcurve(id)?;
                        let t = if edge.orientation() == Orientation::Reversed {
                            range.1
                        } else {
                            range.0
                        };
                        pc.point_at(t, tol).ok()
                    };
                    match (start_of(f), start_of(r)) {
                        (Some(a), Some(b)) => {
                            if last.distance(a) <= last.distance(b) {
                                f
                            } else {
                                r
                            }
                        }
                        _ => f,
                    }
                } else if edge.orientation() == Orientation::Reversed {
                    r
                } else {
                    f
                };
                (picked, *range)
            }
            _ => ogeom_bail!(
                Construction,
                "edge has no pcurve on this face, so the face cannot be \
                 triangulated in its own parameter space"
            ),
        };
        let Some(pcurve) = model.geometry().pcurve(pcurve_id) else {
            ogeom_bail!(Dangling, "pcurve is not in this model");
        };

        // Sample where the *3D* curve says to, so an adjacent face lands on
        // the same points, and *anchor* the boundary vertices to that curve
        // too: two faces sharing an edge lift the same parameters through
        // different surfaces, and on an imported file those surfaces
        // disagree by the file's own slop. The edge is the shared authority,
        // so its points are the positions both faces use, and the weld is a
        // matter of identity rather than luck.
        let mut edge_anchors: Vec<Option<Point>> = Vec::new();
        // An edge drawn finer is drawn finer for *every* face that bounds
        // it, which is the whole point: the two sides must agree point for
        // point or the weld has nothing to join.
        let along = match finer.get(&edge.node().index()) {
            Some(chord) => Deflection {
                chord: *chord,
                ..deflection
            },
            None => deflection,
        };
        // The ends drawn from the edge's vertices rather than its curve.
        let mut snapped_ends: Vec<usize> = Vec::new();
        // Whether the edge's start and end are vertices drawn one step past
        // its curve's ends, in the curve's direction.
        let mut stepped_ends = [false; 2];
        // This edge's points moved to their feet, by index, with the
        // curve's end.
        let mut feet: Vec<(usize, Point2)> = Vec::new();
        // Whether the edge is drawn from its pcurve alone, with no 3D curve.
        let mut pcurve_only = false;
        let samples = match super::samples::edge_samples(model, &edge, data, along, tol)? {
            Some((parameters, edge_stops)) => {
                met &= edge_stops.met();
                short.stopped(edge_stops);
                let mut parameters = match (in_chart, model.geometry().surface(surface)) {
                    (true, Some(geometry)) => {
                        let (refined, chart_met) = refine_in_chart(
                            parameters,
                            |t| to_pcurve_parameter(t, data, pcurve_range),
                            pcurve,
                            (geometry, chart_placement),
                            along,
                            tol,
                        )?;
                        met &= chart_met.met();
                        short.join(chart_met);
                        refined
                    }
                    _ => parameters,
                };
                if let Some(EdgeRepr::Curve3d { curve, .. }) = data.curve3d()
                    && let Some(geometry) = model.geometry().curve(*curve)
                    && let Ok(edge_placement) = edge.transform(model.datums())
                {
                    for t in &parameters {
                        edge_anchors.push(
                            geometry
                                .point_at(*t, tol)
                                .ok()
                                .map(|p| edge_placement.apply(p)),
                        );
                    }
                    // An edge's curve may end off its vertex by up to the
                    // vertex's tolerance, and the next edge's off it on
                    // another side: each face round the vertex would then
                    // close its own gap between two of the ends, and
                    // between them the faces leave a hole. Drawn from the
                    // vertex itself, every face round it meets at one
                    // point.
                    //
                    // Moved onto a vertex off its curve's end, an end
                    // takes the edge's last segment off its faces by that
                    // much along the whole segment: a straight edge is one
                    // segment, and a face bounded by such edges alone is
                    // drawn wholly tilted toward the vertex. Under the
                    // chord too: every point then stands within the chord
                    // of the face, but all on one side, and a volume or an
                    // area read off the mesh takes the tilt over the whole
                    // face. The edge then takes one more point on its
                    // curve, as far in from the end as the vertex stands
                    // off it, and only the step from there to the vertex
                    // leaves the curve.
                    // The point is the edge's own, so every face along the
                    // edge draws it, and every face round the vertex still
                    // meets there. In the chart the vertex stands at its
                    // own foot on the surface, stepped or not: kept at the
                    // curve's end, a vertex moved along the face (inward
                    // on a top, toward the axis) would be drawn where it
                    // is not, and the triangles beside it would turn over.
                    // Where the foot folds the outline across an edge
                    // meeting this one all but tangentially, the curve's
                    // end stands instead (see `unfold_feet`).
                    let corners: Vec<(Point, f64, bool)> = model
                        .ordered_children_of(&edge)?
                        .iter()
                        .filter_map(|v| {
                            let data = model.node(v)?.data().as_vertex()?;
                            let at = v.transform(model.datums()).ok()?.apply(data.point);
                            Some((
                                at,
                                data.tolerance.get(),
                                unstepped.contains(&v.node().index()),
                            ))
                        })
                        .collect();
                    let reach = data.tolerance.get();
                    // The end last, so the start's index still holds.
                    let mut snapped = [false; 2];
                    // The edge's length as drawn, the same for every
                    // face along it.
                    let length: f64 = edge_anchors
                        .windows(2)
                        .filter_map(|w| Some(w[0]?.distance(w[1]?)))
                        .sum();
                    for i in [edge_anchors.len().saturating_sub(1), 0] {
                        let Some(Some(end)) = edge_anchors.get(i).copied() else {
                            continue;
                        };
                        let Some(&(at, within, unstep)) = corners
                            .iter()
                            .min_by(|a, b| a.0.distance(end).total_cmp(&b.0.distance(end)))
                        else {
                            continue;
                        };
                        let off = at.distance(end);
                        if off > within + reach {
                            continue;
                        }
                        let next = if i == 0 { 1 } else { i - 1 };
                        let chord = if along.sized() {
                            along.chord
                        } else {
                            along.chord * edge_placement.scale_factor().abs()
                        };
                        let mut stepped = false;
                        // A vertex moved along its edge's own line stands
                        // off the end but not the curve: the step would
                        // land on it and draw a side of no length.
                        //
                        // And a step a hundred-thousandth of the edge or
                        // less is a step a face as wide as the edge reads
                        // as no step in its chart (a full turn of a large
                        // drum's side, where a millionth is a point): one
                        // face would keep it and the other draw the
                        // corner without it. The edge decides, so every
                        // face along it draws the same.
                        if !unstep
                            && off > chord * LOOSE_SHARE
                            && off > length * STEP_FLOOR
                            && let (Some(&from), Some(&to)) =
                                (parameters.get(i), parameters.get(next))
                            && let Some(Some(inner)) = edge_anchors.get(next).copied()
                            && inner.distance(end) > 2.0 * off
                            && let t = from + (to - from) * off / inner.distance(end)
                            && let Some(point) = geometry
                                .point_at(t, tol)
                                .ok()
                                .map(|p| edge_placement.apply(p))
                            && point.distance(at) > 0.5 * off
                        {
                            if !along.permits_split(at, point, inner) {
                                met = false;
                                short.floor = true;
                            } else {
                                let step = if i == 0 { 1 } else { i };
                                parameters.insert(step, t);
                                edge_anchors.insert(step, Some(point));
                                stepped = true;
                            }
                        }
                        let i = if i == 0 { 0 } else { edge_anchors.len() - 1 };
                        edge_anchors[i] = Some(at);
                        snapped[usize::from(i != 0)] = true;
                        stepped_ends[usize::from(i != 0)] = stepped;
                    }
                    // Moving an end onto its vertex can lengthen the end
                    // span. Bisect against the snapped anchors, retaining
                    // the same curve parameters on both adjacent faces.
                    if snapped.contains(&true) && along.max_edge.is_some() {
                        refine_lengths(
                            &mut parameters,
                            &mut edge_anchors,
                            along,
                            |p| p,
                            |t| Ok(Some(edge_placement.apply(geometry.point_at(t, tol)?))),
                        )?;
                    }
                    if snapped[0] {
                        snapped_ends.push(0);
                    }
                    if snapped[1] {
                        snapped_ends.push(edge_anchors.len() - 1);
                    }
                }
                map_to_pcurve(&parameters, data, pcurve_range)
            }
            // No 3D curve to defer to: the pcurve's own shape, measured in
            // space through the surface, so the chord tolerance means the
            // same thing it means everywhere else.
            None => {
                pcurve_only = true;
                let Some(geometry) = model.geometry().surface(surface) else {
                    ogeom_bail!(Dangling, "face refers to a surface not in this model");
                };
                // At the chord the faces agreed for this edge, like the
                // 3D path above: a face that asked for finer gets it here
                // too.
                let (_, parameters, edge_stops) = crate::discretize::on_surface(
                    pcurve,
                    pcurve_range,
                    geometry,
                    chart_placement,
                    along,
                    tol,
                )?;
                met &= edge_stops.met();
                short.stopped(edge_stops);
                if in_chart {
                    let (refined, chart_met) = refine_in_chart(
                        parameters,
                        |t| t,
                        pcurve,
                        (geometry, chart_placement),
                        along,
                        tol,
                    )?;
                    met &= chart_met.met();
                    short.join(chart_met);
                    refined
                } else {
                    parameters
                }
            }
        };

        let mut points: Vec<Point2> = samples
            .iter()
            .map(|u| pcurve.point_at(*u, tol))
            .collect::<OgeomResult<_>>()?;
        // A point drawn from the vertex stands where the vertex does in the
        // chart too, or the boundary runs from the curve's end to the
        // vertex and back, a fold the triangulation covers twice. Solved
        // onto the vertex from the pcurve's own end.
        if !snapped_ends.is_empty()
            && let Some(geometry) = model.geometry().surface(surface)
        {
            use ogeom_geom::Surface as _;
            for &i in &snapped_ends {
                let (Some(Some(target)), Some(start)) = (edge_anchors.get(i), points.get(i)) else {
                    continue;
                };
                // The anchor is in world space. Undo only the face's
                // placement: the wire may itself place a copy of a hole.
                let target = to_chart.apply(*target);
                let mut uv = *start;
                let mut solved = false;
                for _ in 0..8 {
                    let Ok(jet) = geometry.jet_at(uv.x, uv.y, tol) else {
                        break;
                    };
                    let r = jet.point - target;
                    if r.magnitude() <= tol.confusion() {
                        solved = true;
                        break;
                    }
                    let (a, b, c) = (jet.du.dot(jet.du), jet.du.dot(jet.dv), jet.dv.dot(jet.dv));
                    let det = a.mul_add(c, -(b * b));
                    if det.abs() <= f64::MIN_POSITIVE {
                        break;
                    }
                    let (gu, gv) = (jet.du.dot(r), jet.dv.dot(r));
                    uv = Point2::new(
                        uv.x - (c * gu - b * gv) / det,
                        uv.y - (a * gv - b * gu) / det,
                    );
                }
                // Beside a degenerate row (a cone's apex, a sphere's pole)
                // the surface barely moves along it, and a step there runs
                // the parameter any number of periods off. A direction that
                // repeats, or closes on itself, comes back on itself, so the
                // copy nearest the start is the same point of the surface. Where the surface
                // refuses the point, the solve has left it. A plane's window
                // is only where its face was built, and a face merged from
                // two keeps one's: the plane is asked, not its window.
                {
                    let ((ua, ub), (va, vb)) = geometry.domain();
                    let periodic = [wraps_u, wraps_v];
                    let near = |x: f64, from: f64, lo: f64, hi: f64, periodic: bool| {
                        if periodic && hi > lo {
                            x - ((x - from) / (hi - lo)).round() * (hi - lo)
                        } else {
                            x
                        }
                    };
                    uv = Point2::new(
                        near(uv.x, start.x, ua, ub, periodic[0]),
                        near(uv.y, start.y, va, vb, periodic[1]),
                    );
                    if !uv.x.is_finite()
                        || !uv.y.is_finite()
                        || geometry.point_at(uv.x, uv.y, tol).is_err()
                    {
                        continue;
                    }
                }
                // Short of the vertex, the point that came nearest it.
                if !solved
                    && let Ok(p) = geometry.point_at(uv.x, uv.y, tol)
                    && let Ok(q) = geometry.point_at(start.x, start.y, tol)
                {
                    solved = p.distance(target) < q.distance(target);
                }
                if solved && let Some(slot) = points.get_mut(i) {
                    if stepped_ends[usize::from(i != 0)] {
                        feet.push((i, *slot));
                    }
                    *slot = uv;
                }
            }
        }
        if edge.orientation() == Orientation::Reversed {
            for (i, _) in &mut feet {
                *i = points.len() - 1 - *i;
            }
            points.reverse();
            edge_anchors.reverse();
            stepped_ends.reverse();
        }
        if edge_anchors.len() != points.len() {
            edge_anchors = vec![None; points.len()];
        }
        // The ends of an edge belong to its *vertices* (the one authority
        // every face and every neighbouring edge shares), but only within the
        // tolerance the vertex itself records. An imported curve ends within
        // the vertex's widened tolerance of it, and lifting the ends through
        // the curve alone would leave each corner split as many ways as there
        // are curves meeting there. A vertex that sits *beyond* its stated
        // tolerance from the curve is not describing the curve's end at all,
        // and the curve stays the authority.
        // A vertex stands where its own location puts it. Without a 3D curve
        // the end it is measured against is the pcurve's, lifted as the face
        // lifts every point no edge anchors.
        if !points.is_empty()
            && let Ok(vs) = model.children_of(&edge)
            && vs.len() >= 2
        {
            let point_of = |v: &Shape| -> Option<(Point, f64)> {
                let data = model.node(v)?.data().as_vertex()?;
                let at = v.transform(model.datums()).ok()?.apply(data.point);
                Some((at, data.tolerance.get()))
            };
            let lifted = |uv: Point2| -> Option<Point> {
                let geometry = model.geometry().surface(surface)?;
                Some(placement.apply(geometry.point_at(uv.x, uv.y, tol).ok()?))
            };
            let (from, to) = if edge.orientation() == Orientation::Reversed {
                (&vs[vs.len() - 1], &vs[0])
            } else {
                (&vs[0], &vs[vs.len() - 1])
            };
            let last = points.len() - 1;
            let mut snapped = false;
            for (vertex, i) in [(from, 0), (to, last)] {
                if let Some((p, within)) = point_of(vertex)
                    && let Some(end) = edge_anchors[i].or_else(|| lifted(points[i]))
                    && end.distance(p) <= within + tol.confusion()
                {
                    edge_anchors[i] = Some(p);
                    snapped = true;
                }
            }
            // A vertex off the pcurve's end lengthens the end span, as on
            // the 3D path: bisect against the vertex, the rest lifted
            // through the face.
            if snapped
                && pcurve_only
                && along.max_edge.is_some()
                && let Some(geometry) = model.geometry().surface(surface)
            {
                let reversed = edge.orientation() == Orientation::Reversed;
                let mut parameters = samples;
                let mut world = edge_anchors.clone();
                if reversed {
                    world.reverse();
                }
                let held = [world[0].is_some(), world[last].is_some()];
                let lift = |t: f64| -> OgeomResult<Option<Point>> {
                    let uv = pcurve.point_at(t, tol)?;
                    Ok(Some(placement.apply(geometry.point_at(uv.x, uv.y, tol)?)))
                };
                for (w, &t) in world.iter_mut().zip(&parameters) {
                    if w.is_none() {
                        *w = lift(t)?;
                    }
                }
                refine_lengths(&mut parameters, &mut world, along, |p| p, lift)?;
                let end = world.len() - 1;
                for (k, w) in world.iter_mut().enumerate() {
                    if !((k == 0 && held[0]) || (k == end && held[1])) {
                        *w = None;
                    }
                }
                points = parameters
                    .iter()
                    .map(|t| pcurve.point_at(*t, tol))
                    .collect::<OgeomResult<_>>()?;
                if reversed {
                    points.reverse();
                    world.reverse();
                }
                edge_anchors = world;
            }
        }
        // Fold onto the branch that continues the ring. Two faces sharing an
        // edge share its pcurve, and on a periodic surface the pcurve sits in
        // *one* face's window: a cylinder split into two halves has a ruling
        // at u = 0 that the other half needs at u = 2pi. The chart cannot
        // store both. Continuity with the ring being walked recovers the
        // right branch, exactly as the seam sides are chosen.
        if let Some(last) = ring.last().copied()
            && let Some(first) = points.first().copied()
            && let Some(geometry) = model.geometry().surface(surface)
        {
            use ogeom_geom::Surface as _;
            let ((ua, ub), (va, vb)) = geometry.domain();
            // Nearest whole period, ties broken toward *not moving*: a jump
            // of exactly half a period is what a boundary crossing a
            // degenerate row looks like (two rulings into an apex stand
            // half a turn apart, and the connecting run along the apex row
            // lifts to nothing), and folding it would drag the edge a full
            // period from the column its own projection put it on.
            let whole_periods = |gap: f64, span: f64| -> f64 {
                let r = gap / span;
                if (r.fract().abs() - 0.5).abs() <= 1e-9 {
                    r.trunc() * span
                } else {
                    r.round() * span
                }
            };
            let mut shift = Point2::new(0.0, 0.0);
            // A repeated seam edge folds like any other, but never onto its
            // own first traversal. The two traversals bound the face up one
            // side of the chart and down the other, one period apart, and at
            // a degenerate row continuity cannot say so: a cone walked to
            // its apex reaches a corner that maps to the whole row, both
            // sides continue it equally, and folding by nearness closes the
            // ring over nothing. The record decides instead: land exactly a
            // period from the first walk, on the side the ring occupies.
            let prior = seam.and_then(|_| seam_walked.get(&edge.node())).copied();
            if wraps_u && (ub - ua) > 0.0 {
                let span = ub - ua;
                let gap = last.x - first.x;
                shift.x = whole_periods(gap, span);
                let mut bracketed = false;
                if seam == Some(true)
                    && let Some(prior) = prior
                    && (first.x + shift.x - prior.x).abs() < span * 0.5
                {
                    let (lo, hi) = ring
                        .iter()
                        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), p| {
                            (lo.min(p.x), hi.max(p.x))
                        });
                    // Bracketing is for the face that wraps the period: a
                    // band whose rims run the whole way round, its two seam
                    // columns a period apart. A *slit* uses one edge twice
                    // without wrapping: the ring stays in a fraction of the
                    // chart, both traversals stand on one column, and
                    // forcing them apart winds the ring, invites a pole row
                    // it never touches, and meshes the complement of the
                    // face. The ring's own reach
                    // says which face this is.
                    if hi - lo >= span * 0.5 {
                        let side = if f64::midpoint(lo, hi) >= prior.x {
                            1.0
                        } else {
                            -1.0
                        };
                        shift.x = prior.x + side * span - first.x;
                        bracketed = true;
                    }
                }
                if !bracketed {
                    if shift.x != 0.0 && (gap - shift.x).abs() <= span * 1e-6 {
                        // The start already stood a whole period from the walk
                        // (the same 3D point), so this fold is a choice, not a
                        // repair; recorded so a mis-wound ring can be unwound.
                        folds.push((ring.len(), shift.x));
                    } else if ((gap / span).fract().abs() - 0.5).abs() <= 1e-9 {
                        // A half-period tie: either side of the degenerate row
                        // was defensible, and if the ring comes out wound the
                        // unwinding starts here rather than at the later fold.
                        ties.push(ring.len());
                    }
                }
            }
            if wraps_v && (vb - va) > 0.0 {
                let span = vb - va;
                shift.y = whole_periods(last.y - first.y, span);
                if seam == Some(false)
                    && let Some(prior) = prior
                    && (first.y + shift.y - prior.y).abs() < span * 0.5
                {
                    let (lo, hi) = ring
                        .iter()
                        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), p| {
                            (lo.min(p.y), hi.max(p.y))
                        });
                    let side = if f64::midpoint(lo, hi) >= prior.y {
                        1.0
                    } else {
                        -1.0
                    };
                    shift.y = prior.y + side * span - first.y;
                }
            }
            if shift.x != 0.0 || shift.y != 0.0 {
                for p in &mut points {
                    p.x += shift.x;
                    p.y += shift.y;
                }
                for (_, p) in &mut feet {
                    p.x += shift.x;
                    p.y += shift.y;
                }
            }
        }
        if seam.is_some()
            && let Some(first) = points.first().copied()
        {
            seam_walked.entry(edge.node()).or_insert(first);
        }
        // The previous edge already contributed the shared vertex, but only
        // where the chart agrees it is shared. Two rulings meeting at an
        // apex share the *vertex* while standing apart in the chart, and the
        // run between them along the degenerate row is boundary the ring
        // needs: dropping its start would cut the corner straight through
        // the face's interior.
        //
        // Two things have to hold for a gap to be such a run, and neither
        // alone is enough. It has to be wide: two ends that disagree by the
        // file's slop stand a micron over a radius apart, and a thousandth
        // of the period is three orders above that. And what lies between
        // has to be degenerate: a run along an apex row lifts to one point
        // the whole way, so its chart midpoint lands on the shared vertex,
        // where a wide gap on a live row lifts to somewhere the width of the
        // gap away. Width alone keeps slop on fitted splines. The lift alone
        // keeps every gap too small for its midpoint to land anywhere else.
        // And no fraction of the period alone is right at all: rulings into
        // an apex can stand exactly a quarter turn apart, and a threshold at
        // that fraction reads them as not apart and loses the triangle at
        // the apex.
        let keep_gap = if let (Some(last), Some(first)) = (ring.last(), points.first()) {
            model.geometry().surface(surface).is_some_and(|geometry| {
                use ogeom_geom::Surface as _;
                let ((ua, ub), (va, vb)) = geometry.domain();
                let wide = (wraps_u && (last.x - first.x).abs() > (ub - ua) * 1e-3)
                    || (wraps_v && (last.y - first.y).abs() > (vb - va) * 1e-3);
                if !wide {
                    return false;
                }
                let mid = Point2::new(
                    f64::midpoint(last.x, first.x),
                    f64::midpoint(last.y, first.y),
                );
                let reach = tol.confusion() * 1e4;
                match (
                    geometry.point_at(last.x, last.y, tol),
                    geometry.point_at(mid.x, mid.y, tol),
                    geometry.point_at(first.x, first.y, tol),
                ) {
                    (Ok(a), Ok(m), Ok(b)) => a.distance(m) <= reach && m.distance(b) <= reach,
                    _ => false,
                }
            })
        } else {
            false
        };
        let dropped = usize::from(!ring.is_empty() && !points.is_empty() && !keep_gap);
        if dropped == 1 {
            points.remove(0);
            edge_anchors.remove(0);
        }
        at_feet.extend(
            feet.into_iter()
                .filter(|&(i, _)| i >= dropped)
                .map(|(i, end)| (ring.len() + i - dropped, end)),
        );
        if ring.is_empty() {
            stepped_ring[0] = stepped_ends[0];
        }
        stepped_ring[1] = stepped_ends[1];
        ring.extend(points);
        anchors.extend(edge_anchors);
    }

    // A closed ring repeats its first point at the end; the triangulator wants
    // it named once.
    if ring.len() > 2
        && let (Some(first), Some(last)) = (ring.first().copied(), ring.last().copied())
    {
        // Equal in the chart, or the same vertex in space: the last edge's
        // curve ends where the first edge's begins to within the file's
        // slop: up to ten microns in a real assembly, recorded on the
        // vertex as its widened tolerance. Kept as two points, the ring
        // closes with a fold back over its own first segment, a crossing
        // a fraction of a micron deep that the triangulation refuses as a
        // constraint and the face is then drawn six times finer for.
        // The same vertex in space is not enough on its own: a ring that
        // winds a periodic chart ends a whole period from where it began
        // and lifts to the same point, and that closing is a seam, not
        // slop. Close in the chart too (within a thousandth of the ring's
        // own extent), or the ring is left to the winding rule below.
        let extent = ring.iter().fold(
            (
                Point2::new(f64::INFINITY, f64::INFINITY),
                Point2::new(f64::NEG_INFINITY, f64::NEG_INFINITY),
            ),
            |(lo, hi), p| {
                (
                    Point2::new(lo.x.min(p.x), lo.y.min(p.y)),
                    Point2::new(hi.x.max(p.x), hi.y.max(p.y)),
                )
            },
        );
        let extent = (extent.1.x - extent.0.x).max(extent.1.y - extent.0.y);
        let near_in_chart = (first.x - last.x).hypot(first.y - last.y) <= extent * 1e-3;
        let same_vertex = near_in_chart
            && match (anchors.first(), anchors.last()) {
                (Some(Some(a)), Some(Some(b))) => a.distance(*b) <= tol.confusion() * 1e5,
                _ => false,
            };
        // A vertex drawn one step past the last edge's curve or the first's
        // stands at that curve's end in the chart, and where the other edge
        // reaches it unstepped, at its own foot on the surface: two points
        // for one vertex, closed as the walk closes between any two edges.
        // Ends a whole period apart stay to be wound: a rim closing on its
        // own vertex a turn round, stepped at one end only, lifts its ends
        // the step apart and is still the one rim, its first point the
        // vertex the band is paired through.
        let wound = model.geometry().surface(surface).is_some_and(|geometry| {
            use ogeom_geom::Surface as _;
            let ((ua, ub), (va, vb)) = geometry.domain();
            (wraps_u && (first.x - last.x).abs() > (ub - ua) * 0.5)
                || (wraps_v && (first.y - last.y).abs() > (vb - va) * 0.5)
        });
        let stepped = stepped_ring.contains(&true)
            && !wound
            && match (anchors.first(), anchors.last()) {
                (Some(Some(a)), Some(Some(b))) => a.distance(*b) <= tol.confusion(),
                _ => false,
            }
            && model.geometry().surface(surface).is_some_and(|geometry| {
                use ogeom_geom::Surface as _;
                match (
                    geometry.point_at(first.x, first.y, tol),
                    geometry.point_at(last.x, last.y, tol),
                ) {
                    (Ok(a), Ok(b)) => a.distance(b) > tol.confusion(),
                    _ => false,
                }
            });
        if first.is_equal(last, tol) || same_vertex || stepped {
            ring.pop();
            anchors.pop();
        }
    }
    unfold_feet(&mut ring, &at_feet);
    // A joining run stopped short is stopped by the segment ceiling.
    if !met && short.met() {
        short.ceiling = true;
    }
    Ok((ring, anchors, short, folds, ties))
}

/// Put back at its curve's end each stepped vertex whose foot folds the
/// ring: a side to or from the foot crossing another side of the ring.
///
/// The foot stands within the vertex's offset of the curve's end, but where
/// two edges meet all but tangentially a side a long way along the next
/// edge turns by that offset across the first edge's own sides. The
/// outline then encloses some of the face twice. At the curve's end the
/// sides run along the edges' own curves, as they did before the step.
///
/// The test is in floating point. The face's triangles beside the vertex
/// are checked once drawn, whatever this decides (`wound_against`), and a
/// fold this misses is drawn again finer or refused there.
fn unfold_feet(ring: &mut [Point2], at_feet: &[(usize, Point2)]) {
    let n = ring.len();
    if n < 4 {
        return;
    }
    let turn = |o: Point2, a: Point2, b: Point2| {
        (a.x - o.x).mul_add(b.y - o.y, -((a.y - o.y) * (b.x - o.x)))
    };
    // Whether `a b` and `p q` cross at a point inside both.
    let cross = |a: Point2, b: Point2, p: Point2, q: Point2| {
        let (d1, d2) = (turn(p, q, a), turn(p, q, b));
        let (d3, d4) = (turn(a, b, p), turn(a, b, q));
        d1 * d2 < 0.0 && d3 * d4 < 0.0
    };
    for &(i, end) in at_feet {
        if i >= n {
            continue;
        }
        let (before, after) = ((i + n - 1) % n, (i + 1) % n);
        let folds = (0..n).any(|k| {
            let (p, q) = (ring[k], ring[(k + 1) % n]);
            [(before, i), (i, after)].iter().any(|&(a, b)| {
                k != a
                    && k != b
                    && (k + 1) % n != a
                    && (k + 1) % n != b
                    && cross(ring[a], ring[b], p, q)
            })
        });
        if folds {
            ring[i] = end;
        }
    }
}

/// Close a ring that winds a direction of its chart that comes back on
/// itself, `periods` as [`chart_periods`](super::chart_periods) reads
/// them, and found no partner to pair with; its closing columns drawn to
/// `deflection` where the face stands at `placement`.
///
/// A ring that winds one direction of a chart closing both ways (a
/// diagonal loop on a torus) ends a whole period from where it
/// began, and the face is the band between the chain and its own
/// translate one period over in the *other* direction, joined
/// at the ends by columns that lift to one 3D circle. The translate's
/// anchors are the same 3D points, and the joining columns' two copies
/// lift identically, so the weld closes them exactly as it closes a seam.
/// On a cone or a sphere the ring closes against the row where the
/// surface collapses to a point (the apex or the pole), which every `u`
/// reaches: that closure costs no area, because the row has none.
///
/// A ring that has a partner (the other rim of a band) is not closed
/// here but paired with it, or each rim would close the whole surface on
/// its own and the two would cancel where they overlap.
pub(super) fn close_wound_ring(
    ring: &mut Vec<Point2>,
    anchors: &mut Vec<Option<Point>>,
    geometry: &SurfaceGeometry,
    (wraps_u, wraps_v): (Option<f64>, Option<f64>),
    (placement, deflection): (&ogeom_math::Transform, Deflection),
    met: &std::cell::Cell<bool>,
    tol: Tolerances,
) {
    let (Some(first), Some(last)) = (ring.first().copied(), ring.last().copied()) else {
        return;
    };
    use ogeom_geom::Surface as _;
    let ((ua, ub), (va, vb)) = geometry.domain();
    let (closes_u, closes_v) = (wraps_u.is_some(), wraps_v.is_some());
    let du = last.x - first.x;
    let dv = last.y - first.y;
    let winds_u = closes_u
        && (du.abs() - (ub - ua)).abs() <= (ub - ua) * 1e-3
        && dv.abs() <= (vb - va).max(1.0) * 1e-3;
    let winds_v = closes_u
        && closes_v
        && (dv.abs() - (vb - va)).abs() <= (vb - va) * 1e-3
        && du.abs() <= (ub - ua).max(1.0) * 1e-3;
    // Where does a u-winding ring close against? On a chart closing
    // both ways, its own translate one v-period over. On a
    // cone or sphere, the row where the surface collapses to a point
    // (the apex or the pole), which every u reaches: the closure
    // costs no area error because the row has none.
    let degenerate_row = |v: f64| -> bool {
        let (Ok(p), Ok(q), Ok(r)) = (
            geometry.point_at(ua, v, tol),
            geometry.point_at(f64::midpoint(ua, ub), v, tol),
            geometry.point_at(ub, v, tol),
        ) else {
            return false;
        };
        p.distance(q) <= tol.confusion() * 10.0 && p.distance(r) <= tol.confusion() * 10.0
    };
    let target_v = if winds_u && !closes_v {
        // The nearer degenerate row, if either end has one.
        let mid_v = f64::midpoint(first.y, last.y);
        // A cone's domain can extend past its apex. Its v coordinate
        // measures axial height, not distance along the ruling.
        if deflection.sized()
            && let SurfaceGeometry::Cone(cone) = geometry
            && (va..=vb).contains(&cone.apex_height())
        {
            Some(cone.apex_height())
        } else if degenerate_row(va) && (mid_v - va).abs() <= (mid_v - vb).abs() {
            Some(va)
        } else if degenerate_row(vb) {
            Some(vb)
        } else if degenerate_row(va) {
            Some(va)
        } else {
            None
        }
    } else {
        None
    };
    // Both copies use the very same fractions, in reverse order on
    // return. Without sizing retain the eight steps of the unrolled chart.
    let column = |end| {
        if deflection.sized() {
            joining_run(geometry, last, end, placement, deflection, met, tol)
        } else {
            (0..=8).map(|i| f64::from(i) / 8.0).collect()
        }
    };
    if let Some(v_apex) = target_v {
        // Down the seam column to the apex row, across it, and back
        // up: the row has no length in space, so the closure adds no
        // area and its lifted points weld to the one apex.
        let row_steps = ring.len().max(8);
        let steps = column(Point2::new(last.x, v_apex));
        for &f in &steps[1..] {
            ring.push(Point2::new(last.x, last.y + (v_apex - last.y) * f));
            anchors.push(None);
        }
        for k in 1..row_steps {
            #[allow(clippy::cast_precision_loss)]
            let f = k as f64 / row_steps as f64;
            ring.push(Point2::new(last.x + (first.x - last.x) * f, v_apex));
            anchors.push(None);
        }
        for &f in steps[1..].iter().rev() {
            ring.push(Point2::new(first.x, first.y + (v_apex - first.y) * f));
            anchors.push(None);
        }
    } else if (winds_u && closes_v) || winds_v {
        let shift = if winds_u {
            Point2::new(0.0, -(vb - va))
        } else {
            Point2::new(-(ub - ua), 0.0)
        };
        let chain: Vec<Point2> = ring.clone();
        let chain_anchors = anchors.clone();
        // Down from the chain's end to its translate's end.
        let steps = column(Point2::new(last.x + shift.x, last.y + shift.y));
        for &f in &steps[1..] {
            ring.push(Point2::new(last.x + shift.x * f, last.y + shift.y * f));
            anchors.push(None);
        }
        // The translate, walked back.
        for (p, a) in chain.iter().rev().zip(chain_anchors.iter().rev()).skip(1) {
            ring.push(Point2::new(p.x + shift.x, p.y + shift.y));
            anchors.push(*a);
        }
        // Up from the translate's start back to the chain's start,
        // stopping one step short of closing.
        for &f in steps[1..steps.len() - 1].iter().rev() {
            ring.push(Point2::new(first.x + shift.x * f, first.y + shift.y * f));
            anchors.push(None);
        }
    }
}

/// An edge's polyline in its curve's own frame: its 3D curve discretized
/// at `deflection`, refined where a chart chord of it on a face it bounds
/// sags past the repair's reach ([`refine_in_every_chart`]). Every face
/// bounding the edge draws its boundary through these points, and the
/// edge's own polyline is these points; `None` for an edge with no 3D
/// curve. With it, what stopped the polyline short of the deflection.
pub(crate) fn edge_polyline(
    model: &Model,
    edge: &Shape,
    data: &ogeom_topo::EdgeData,
    requested: Deflection,
    tol: Tolerances,
) -> OgeomResult<Option<(crate::discretize::Polyline, crate::discretize::Stops)>> {
    let Some(EdgeRepr::Curve3d { curve, range, .. }) = data.curve3d() else {
        return Ok(None);
    };
    let Some(geometry) = model.geometry().curve(*curve) else {
        ogeom_bail!(Dangling, "curve is not in this model");
    };
    let mut local = edge_settings(model, edge, requested);
    // Placement rounds each endpoint separately. A local length comparison
    // cannot decide whether the placed segment is exactly at the limit.
    local.max_edge = None;
    let (mut line, mut stops) =
        crate::discretize::discretize_stopped(geometry, *range, local, tol)?;
    let (parameters, chart_stops) =
        refine_in_every_chart(model, data, line.parameters, local, tol)?;
    stops.join(chart_stops);
    if parameters.len() != line.points.len() {
        line.points = parameters
            .iter()
            .map(|&t| geometry.point_at(t, tol))
            .collect::<OgeomResult<_>>()?;
    }
    line.parameters = parameters;
    line.deflection_met &= chart_stops.met();
    if requested.max_edge.is_some() {
        let placement = edge.transform(model.datums())?;
        refine_lengths(
            &mut line.parameters,
            &mut line.points,
            requested,
            |p| Some(placement.apply(p)),
            |t| geometry.point_at(t, tol),
        )?;
    }
    Ok(Some((line, stops)))
}

/// Keep the curve's storage frame, but decide every split using the
/// coordinates the caller will receive, including any snapped endpoints.
fn refine_lengths<P: Copy>(
    parameters: &mut Vec<f64>,
    points: &mut Vec<P>,
    requested: Deflection,
    world: impl Fn(P) -> Option<Point>,
    at: impl Fn(f64) -> OgeomResult<P>,
) -> OgeomResult<()> {
    let Some(max) = requested.max_edge else {
        return Ok(());
    };
    let mut i = 0;
    while i + 1 < parameters.len() {
        let (Some(a), Some(b)) = (world(points[i]), world(points[i + 1])) else {
            ogeom_bail!(NotDone, "missing endpoint while enforcing max_edge {max}");
        };
        if crate::discretize::within_length(a, b, max) {
            i += 1;
            continue;
        }
        let (lo, hi) = (parameters[i], parameters[i + 1]);
        let mid = f64::midpoint(lo, hi);
        if points.len() > requested.max_segments || mid <= lo || mid >= hi {
            ogeom_bail!(NotDone, "curve subdivision cannot meet max_edge {max}");
        }
        let p = at(mid)?;
        if !world(p).is_some_and(|m| requested.permits_split(a, m, b)) {
            ogeom_bail!(NotDone, "min_edge prevents meeting max_edge {max}");
        }
        parameters.insert(i + 1, mid);
        points.insert(i + 1, p);
    }
    Ok(())
}

/// Map parameters on the 3D curve onto the pcurve's own range.
///
/// The two are parameterized over their own intervals; `same_parameter` means
/// they agree *proportionally*, which is what this converts.
fn map_to_pcurve(
    parameters: &[f64],
    data: &ogeom_topo::EdgeData,
    pcurve_range: (f64, f64),
) -> Vec<f64> {
    let Some(EdgeRepr::Curve3d { range, .. }) = data.curve3d() else {
        return parameters.to_vec();
    };
    let (ca, cb) = *range;
    let (pa, pb) = pcurve_range;
    if (cb - ca).abs() <= f64::MIN_POSITIVE {
        return parameters.to_vec();
    }
    parameters
        .iter()
        .map(|u| pa + (pb - pa) * (u - ca) / (cb - ca))
        .collect()
}

/// [`map_to_pcurve`] for one parameter.
fn to_pcurve_parameter(u: f64, data: &ogeom_topo::EdgeData, pcurve_range: (f64, f64)) -> f64 {
    map_to_pcurve(&[u], data, pcurve_range)[0]
}

/// An edge's sample `parameters` refined until its polyline in the chart
/// keeps within the chord of its pcurve, read in space through the
/// surface's tangent scales, as a classifier's band reads a chart step:
/// `(du |S_u|, dv |S_v|)`. Samples placed by the chord in space alone keep
/// the edge's chords near the edge in space, but where the edge bends more
/// in the chart than in space (a parabola on a cone) the chart's straight
/// chords stand off its pcurve by many chords.
///
/// Each span is held by its pcurve's hull ([`span_hull`](ogeom_geom::span_hull)),
/// its distances read with the largest tangent lengths the surface has over
/// the box of each hull piece and its chord, and split where the hull
/// reaches past the chord: at the pcurve's knot nearest the middle where it
/// crosses one, so a spline's pieces meet at samples, and at its middle
/// otherwise. A reading at points can miss a lobe the pcurve makes between
/// them; the hull and the box's bounds cannot. A span with no such bound
/// (its pcurve has no hull, or its surface no bound on its tangents there)
/// is split where readings at its quarters and middle stand off the chord,
/// and reported [`unbounded`](Shortfalls::unbounded). `to_pcurve` maps a
/// sample parameter onto the pcurve, an affine map. Distances are read
/// through `placement`, the frame `deflection` is stated in: a similarity,
/// so the chart's spatial reading scales by its factor.
///
/// # Errors
///
/// [`Cancelled`](ogeom_core::OgeomError::Cancelled) if the active watch is.
fn refine_in_chart(
    parameters: Vec<f64>,
    to_pcurve: impl Fn(f64) -> f64,
    pcurve: &ogeom_geom::PlanarCurve,
    (surface, placement): (&SurfaceGeometry, &ogeom_math::Transform),
    deflection: Deflection,
    tol: Tolerances,
) -> OgeomResult<(Vec<f64>, Shortfalls)> {
    use ogeom_geom::span_hull::{ChartScales, Verdict, planar_break, planar_within};
    let mut short = Shortfalls::default();
    if crate::discretize::is_straight_planar(pcurve) || parameters.len() < 2 {
        return Ok((parameters, short));
    }
    let at = |t: f64| pcurve.point_at(to_pcurve(t), tol).ok();
    let scale = placement.scale_factor().abs();
    // The sample parameter of a pcurve parameter, inverting the affine map.
    let (t0, tn) = (parameters[0], parameters[parameters.len() - 1]);
    let (s0, sn) = (to_pcurve(t0), to_pcurve(tn));
    let from_pcurve = |s: f64| {
        if sn == s0 {
            f64::midpoint(t0, tn)
        } else {
            t0 + (s - s0) * (tn - t0) / (sn - s0)
        }
    };
    let scales = ChartScales::Surface(surface, scale);
    // Whether the pcurve, read at the span's quarters and middle through
    // the tangent lengths there, stands off the chart chord by more than
    // the chord: the test for a span no bound holds.
    let stands_off = |a: f64, b: f64| -> bool {
        let (Some(pa), Some(pb)) = (at(a), at(b)) else {
            return false;
        };
        [0.25, 0.5, 0.75].into_iter().any(|share| {
            let t = (b - a).mul_add(share, a);
            let Some(q) = at(t) else {
                return false;
            };
            let Ok((du, dv)) = surface.d1_at(q.x, q.y, tol) else {
                return false;
            };
            let (su, sv) = (du.magnitude(), dv.magnitude());
            let scaled = |p: Point2| Point2::new((p.x - q.x) * su, (p.y - q.y) * sv);
            let (a, b) = (scaled(pa), scaled(pb));
            let d = b - a;
            let squared = d.dot(d);
            let w = if squared <= f64::MIN_POSITIVE {
                0.0
            } else {
                (-(a.x * d.x + a.y * d.y) / squared).clamp(0.0, 1.0)
            };
            let foot = a + d * w;
            foot.x.hypot(foot.y) * scale > deflection.chord
        })
    };
    let mut parameters = parameters;
    let ceiling = deflection.max_segments.max(parameters.len());
    let mut i = 0;
    while i + 1 < parameters.len() {
        ogeom_core::progress::checkpoint()?;
        let (a, b) = (parameters[i], parameters[i + 1]);
        let split = match planar_within(
            pcurve,
            (to_pcurve(a), to_pcurve(b)),
            scales,
            deflection.chord,
            tol,
        ) {
            Verdict::Within => false,
            Verdict::Beyond => true,
            Verdict::Unknown => {
                short.unbounded = true;
                stands_off(a, b)
            }
        };
        if !split {
            i += 1;
            continue;
        }
        let mid = planar_break(pcurve, (to_pcurve(a), to_pcurve(b)))
            .map(from_pcurve)
            .filter(|&t| t > a && t < b)
            .unwrap_or_else(|| f64::midpoint(a, b));
        if !(mid > a && mid < b) {
            short.floor = true;
            i += 1;
            continue;
        }
        if deflection.min_edge.is_some() {
            let lift = |t| {
                at(t).and_then(|p| {
                    surface
                        .point_at(p.x, p.y, tol)
                        .ok()
                        .map(|q| placement.apply(q))
                })
            };
            if !matches!([a, mid, b].map(lift), [Some(start), Some(m), Some(end)] if deflection.permits_split(start,m,end))
            {
                short.floor = true;
                i += 1;
                continue;
            }
        }
        if parameters.len() > ceiling {
            short.ceiling = true;
            return Ok((parameters, short));
        }
        parameters.insert(i + 1, mid);
    }
    Ok((parameters, short))
}

/// An edge's sample `parameters` refined until, on every curved surface
/// it has a pcurve on, no span's chart chord lifts farther off the line
/// through its lifted ends than the repair lets a chart edge sag
/// ([`REPAIR_SAG`] chords). A face is drawn from its rings' chart chords,
/// and the repair splits every triangle along one that sags so, but never
/// a span the face shares with its neighbour: where an edge bends in the
/// chart and not in space (a curve where a plane cuts a torus near the
/// tube's rim), the triangles along such a span draw the repair's points
/// towards it, off the face by the sag. Each span is read at its middle and split there, the
/// pcurves taken in the order the edge holds them and the round repeated
/// until none splits a span: the samples depend on the edge alone, so
/// every face bounding it draws the same points. A plane's chart is its
/// space and is not asked. The flag is false where `max_segments` stopped
/// a refinement short.
///
/// # Errors
///
/// [`Cancelled`](ogeom_core::OgeomError::Cancelled) if the active watch is.
fn refine_in_every_chart(
    model: &Model,
    data: &ogeom_topo::EdgeData,
    parameters: Vec<f64>,
    deflection: Deflection,
    tol: Tolerances,
) -> OgeomResult<(Vec<f64>, crate::discretize::Stops)> {
    use crate::discretize::Stops;
    use ogeom_geom::Surface as _;
    let charts: Vec<(&ogeom_geom::PlanarCurve, &SurfaceGeometry, (f64, f64))> = data
        .representations
        .iter()
        .filter_map(|repr| {
            let (curve, surface, range) = match repr {
                EdgeRepr::PCurve {
                    curve,
                    surface,
                    range,
                    ..
                } => (*curve, *surface, *range),
                EdgeRepr::Seam {
                    forward,
                    surface,
                    range,
                    ..
                } => (*forward, *surface, *range),
                _ => return None,
            };
            let surface = model.geometry().surface(surface)?;
            if matches!(surface, SurfaceGeometry::Plane(_)) {
                return None;
            }
            Some((model.geometry().pcurve(curve)?, surface, range))
        })
        .collect();
    let mut parameters = parameters;
    let ceiling = deflection.max_segments.max(parameters.len());
    let mut stops = Stops::default();
    loop {
        let before = parameters.len();
        for &(pcurve, surface, range) in &charts {
            let at = |t: f64| {
                pcurve
                    .point_at(to_pcurve_parameter(t, data, range), tol)
                    .ok()
            };
            let lift = |p: Point2| surface.point_at(p.x, p.y, tol).ok();
            let bows = |a: f64, b: f64| -> bool {
                let (Some(pa), Some(pb)) = (at(a), at(b)) else {
                    return false;
                };
                let (Some(start), Some(end)) = (lift(pa), lift(pb)) else {
                    return false;
                };
                lift(pa + (pb - pa) * 0.5)
                    .is_some_and(|m| chord_sag(start, end, m, tol) > deflection.chord * REPAIR_SAG)
            };
            let mut i = 0;
            while i + 1 < parameters.len() {
                ogeom_core::progress::checkpoint()?;
                let (a, b) = (parameters[i], parameters[i + 1]);
                let mid = f64::midpoint(a, b);
                if mid > a && mid < b && bows(a, b) {
                    if deflection.min_edge.is_some() {
                        let point = |t| {
                            let EdgeRepr::Curve3d { curve, .. } = data.curve3d()? else {
                                return None;
                            };
                            model.geometry().curve(*curve)?.point_at(t, tol).ok()
                        };
                        if !matches!([a,mid,b].map(point), [Some(start),Some(m),Some(end)] if deflection.permits_split(start,m,end))
                        {
                            stops.floor = true;
                            i += 1;
                            continue;
                        }
                    }
                    if parameters.len() > ceiling {
                        stops.ceiling = true;
                        return Ok((parameters, stops));
                    }
                    parameters.insert(i + 1, mid);
                } else {
                    i += 1;
                }
            }
        }
        if parameters.len() == before {
            return Ok((parameters, stops));
        }
    }
}

/// The edge of a surface's domain, as a boundary ring.
///
/// Refined, not just the four corners. A triangulation only ever connects the
/// points it is given, so a boundary named by its corners alone forces long
/// triangles reaching right across the domain to find one: on a sphere, a
/// sliver from the equator to the pole. The interior refinement cannot fix that;
/// the missing points are on the boundary.
pub(super) fn domain_ring(
    surface: &SurfaceGeometry,
    placement: &ogeom_math::Transform,
    deflection: Deflection,
    met: &std::cell::Cell<bool>,
    tol: Tolerances,
) -> Vec<Point2> {
    let ((ua, ub), (va, vb)) = surface.domain();
    if ![ua, ub, va, vb].iter().all(|x| x.is_finite()) {
        return Vec::new();
    }

    let along_u = |v: f64| {
        refine_line(
            surface,
            (ua, ub),
            |u| (u, v),
            placement,
            deflection,
            met,
            tol,
        )
        .0
    };
    let along_v = |u: f64| {
        refine_line(
            surface,
            (va, vb),
            |v| (u, v),
            placement,
            deflection,
            met,
            tol,
        )
        .0
    };

    // Counter-clockwise around the rectangle. Each side drops its final point,
    // which the next side contributes: a repeated vertex would be a
    // zero-length boundary edge, and a constraint of zero length is not one.
    let (bottom, top) = (along_u(va), along_u(vb));
    let (left, right) = (along_v(ua), along_v(ub));
    let mut ring = Vec::new();
    ring.extend(
        bottom[..bottom.len() - 1]
            .iter()
            .map(|u| Point2::new(*u, va)),
    );
    ring.extend(right[..right.len() - 1].iter().map(|v| Point2::new(ub, *v)));
    ring.extend(top[1..].iter().rev().map(|u| Point2::new(*u, vb)));
    ring.extend(left[1..].iter().rev().map(|v| Point2::new(ua, *v)));
    ring
}

#[cfg(test)]
#[test]
#[allow(clippy::unwrap_used, reason = "test fixture")]
fn edge_sizing_chart_continues_after_a_blocked_span() {
    use ogeom_math::{Circle2, Frame, Plane};
    let tol = Tolerances::millimetres();
    let curve =
        ogeom_geom::Circle2d::new(Circle2::centred(Point2::ORIGIN, 1.0, tol).unwrap()).into();
    let plane = ogeom_geom::PlaneSurface::new(Plane::new(Frame::WORLD)).into();
    let settings = Deflection {
        chord: 0.001,
        min_edge: Some(0.15),
        ..Deflection::default()
    };
    let (parameters, met) = refine_in_chart(
        vec![0.0, 0.2, 2.2],
        |t| t,
        &curve,
        (&plane, &ogeom_math::Transform::IDENTITY),
        settings,
        tol,
    )
    .unwrap();
    assert!(met.floor && !met.unbounded);
    // The first half-chord is shorter than 0.15. On the remaining arc
    // every span of angle >= 0.4 can still halve and exceeds the sag limit.
    assert_eq!(parameters[1], 0.2);
    assert!(parameters[1..].windows(2).all(|p| p[1] - p[0] < 0.4));
}
