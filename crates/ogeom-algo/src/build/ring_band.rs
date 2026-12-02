//! Bands between two closed rings of edges on a periodic surface.

use super::*;

/// A circle edge's curve and range, the parameter where it crosses a
/// column, and the point there.
type RingCrossing = (Curve, (f64, f64), f64, Point);

/// Where a closed circle edge crosses the column of `anchor`: the circle's
/// parameter there, inside the edge's range, and the point. `None` where
/// the edge's own vertex already stands on that column.
pub(super) fn circle_crossing_of(
    model: &Model,
    ring: &Shape,
    anchor: Point,
    tol: Tolerances,
) -> OgeomResult<Option<RingCrossing>> {
    let Some(data) = model.node(ring).and_then(|n| n.data().as_edge()) else {
        ogeom_bail!(Dangling, "edge is not in this model");
    };
    let Some(EdgeRepr::Curve3d { curve, range, .. }) = data.curve3d() else {
        ogeom_bail!(Construction, "a band ring has no curve");
    };
    let range = *range;
    let Some(geometry) = model.geometry().curve(*curve) else {
        ogeom_bail!(Dangling, "curve is not in this model");
    };
    let Curve::Circle(c) = geometry else {
        ogeom_bail!(Construction, "a band ring is not a circle");
    };
    let circle = c.circle();
    let local = circle.frame().to_local(anchor);
    if local.x.hypot(local.y) <= tol.confusion() {
        ogeom_bail!(
            Construction,
            "the anchor stands on the ring's axis, where every column meets"
        );
    }
    let angle = local.y.atan2(local.x);
    let along = if c.is_reversed() { -angle } else { angle };
    let period = core::f64::consts::TAU;
    let t = range.0 + (along - range.0).rem_euclid(period);
    let point = geometry.point_at(t, tol)?;
    let start = geometry.point_at(range.0, tol)?;
    let end = geometry.point_at(range.1, tol)?;
    if point.distance(start) <= tol.confusion() || point.distance(end) <= tol.confusion() {
        return Ok(None);
    }
    Ok(Some((geometry.clone(), range, t, point)))
}

/// Split a closed circle rim of a revolution band where it crosses the
/// column of `anchor`, the vertex of the band's other rim, so both rims
/// have a vertex on one column and a seam can join them.
///
/// The rim must be a parallel of `surface` (its axis the revolution axis,
/// its centre on it), as [`make_revolution_band`] requires. It becomes two
/// edges on its own curve: the first from its vertex to a new vertex on the
/// anchor's column, the second back. The result is a closed wire of the two
/// in the curve's direction starting on the anchor's column, the second
/// piece first, ready to be a ring of [`make_band_of_rings`]. The history
/// records the rim as modified into both pieces.
///
/// The pieces carry no pcurves, and every face holding the rim must take
/// both pieces in its place, or the shell opens along the rim: a caller
/// splitting a rim that bounds a face already built rebuilds that face.
///
/// Returns `None` when the rim's vertex already stands on the anchor's
/// column.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if the
/// rim is not a closed circle that is a parallel of `surface`, or the
/// anchor stands on its axis.
pub fn split_ring_on_column(
    model: &mut Model,
    surface: &SurfaceGeometry,
    ring: &Shape,
    anchor: &Shape,
    tol: Tolerances,
) -> OgeomResult<Option<Built>> {
    let rim = ring.oriented(ogeom_topo::Orientation::Forward);
    let Some((vertex, other)) = edge_vertices(model, &rim)? else {
        ogeom_bail!(Construction, "a band ring has no vertex");
    };
    if !vertex.is_same(&other) {
        ogeom_bail!(Construction, "a band ring is not closed");
    }
    if !rings_are_parallels(model, surface, &[&rim], tol)? {
        ogeom_bail!(
            Construction,
            "a band ring is not a parallel of the surface it bounds"
        );
    }
    let anchor_point = {
        let Some(data) = model.node(anchor).and_then(|n| n.data().as_vertex()) else {
            ogeom_bail!(Construction, "the anchor is not a vertex of this model");
        };
        anchor.transform(model.datums())?.apply(data.point)
    };
    let Some((curve, range, t, point)) = circle_crossing_of(model, &rim, anchor_point, tol)? else {
        return Ok(None);
    };
    let stated = model
        .node(&rim)
        .and_then(|n| n.data().as_edge())
        .map(|d| d.tolerance);
    let column = make_vertex(model, point).shape;
    let head = make_edge_between(model, curve.clone(), (range.0, t), &vertex, &column, tol)?.shape;
    let tail = make_edge_between(model, curve, (t, range.1), &column, &vertex, tol)?.shape;
    if let Some(stated) = stated {
        model.widen(&head, stated)?;
        model.widen(&tail, stated)?;
    }
    let wire = make_wire(model, &[tail.clone(), head.clone()], tol)?.shape;
    let mut history = History::new();
    history.modify(&rim, head);
    history.modify(&rim, tail);
    Ok(Some(Built::new(wire, history)))
}

/// Build the face of a band between two closed rings of edges on a periodic
/// analytic surface, joined by a synthesised seam.
///
/// [`make_revolution_band`] for rings of any number of edges, each edge a
/// curve with a closed-form pcurve on the surface: a notched rim of arcs and
/// rulings, not only a whole circle. Each ring is the edge occurrences of a
/// closed wire in order, the first starting on the seam's column; a ring of
/// one degenerate edge stands for a pole or an apex. The first ring is
/// walked as given and fixes the seam's column and which way round the band
/// runs; the second is walked back the other way, reversed if it was given
/// winding the same way, and the seam joins the two start vertices along the
/// surface's iso-curve. The face is built on a fresh copy of the surface.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if the
/// surface is not a periodic analytic surface, a ring does not go once round
/// it, the rings' start vertices do not share a column, an edge has no
/// closed-form pcurve, or the iso-curve has no closed form.
pub fn make_band_of_rings(
    model: &mut Model,
    surface: &SurfaceGeometry,
    ring_a: &[Shape],
    ring_b: &[Shape],
    tol: Tolerances,
) -> OgeomResult<Shape> {
    use ogeom_geom::Curve2d as _;
    use ogeom_geom::Surface as _;
    use ogeom_math::{Axis2, Direction2, Point2, Transform2, Vector2};

    let ((ua_dom, ub_dom), _) = surface.domain();
    let span = ub_dom - ua_dom;
    if !surface.is_periodic_u() || span <= 0.0 || ring_a.is_empty() || ring_b.is_empty() {
        ogeom_bail!(
            Construction,
            "a band needs two rings on a surface closing in u"
        );
    }
    let point_of = |model: &Model, vertex: &Shape| -> OgeomResult<Point> {
        let Some(data) = model.node(vertex).and_then(|n| n.data().as_vertex()) else {
            ogeom_bail!(Dangling, "vertex is not in this model");
        };
        Ok(vertex.transform(model.datums())?.apply(data.point))
    };
    let start_of = |model: &Model, ring: &[Shape]| -> OgeomResult<Shape> {
        let Some((start, _)) = edge_vertices(model, &ring[0])? else {
            ogeom_bail!(Construction, "a band ring's edge has no vertex");
        };
        Ok(start)
    };
    let (start_a, start_b) = (start_of(model, ring_a)?, start_of(model, ring_b)?);
    // The face's copy of the surface is turned about its axis so the seam
    // stands at the start of its window: the band then lies in the
    // surface's own period, as a primitive's does.
    let surface = {
        let Some(at) = analytic_chart_of(surface, point_of(model, &start_a)?) else {
            ogeom_bail!(Construction, "the band's surface has no closed-form chart");
        };
        let (Some(origin), Some(axis)) = (surface_axis_origin(surface), surface_iso_axis(surface))
        else {
            ogeom_bail!(Construction, "the band's surface has no axis");
        };
        let turn = ogeom_math::Transform::rotation(
            ogeom_math::Axis::new(origin, ogeom_math::Direction::new(axis, tol)?),
            at.x - ua_dom,
        );
        ogeom_geom::Transformable::transformed(surface, &turn, tol)?
    };
    let surface = &surface;
    let (Some(chart_a), Some(chart_b)) = (
        analytic_chart_of(surface, point_of(model, &start_a)?),
        analytic_chart_of(surface, point_of(model, &start_b)?),
    ) else {
        ogeom_bail!(Construction, "the band's surface has no closed-form chart");
    };
    // At the window's start, give or take a rounding either side of it.
    let column = if (chart_a.x - ub_dom).abs() <= 1e-9 * span {
        ua_dom
    } else {
        chart_a.x
    };
    let degenerate_b = ring_b.len() == 1
        && model
            .node(&ring_b[0])
            .and_then(|n| n.data().as_edge())
            .is_some_and(|d| d.degenerate);
    // A pole's column is any column; a rim's start must stand on the seam.
    let apart = (chart_b.x - column).rem_euclid(span);
    if !degenerate_b && apart.min(span - apart) > 1e-6 * span {
        ogeom_bail!(
            Construction,
            "the band rings' start vertices are not on one column"
        );
    }

    // A ring's pcurves, each moved by whole periods to continue the walk
    // from `from`, and where the walk ends.
    type Walk = (Vec<(Shape, ogeom_geom::PlanarCurve, (f64, f64))>, Point2);
    let walk = |model: &Model, ring: &[Shape], from: Point2| -> OgeomResult<Walk> {
        let mut out = Vec::with_capacity(ring.len());
        let mut at = from;
        for occurrence in ring {
            let Some(data) = model.node(occurrence).and_then(|n| n.data().as_edge()) else {
                ogeom_bail!(Dangling, "edge is not in this model");
            };
            let Some(EdgeRepr::Curve3d { curve, range, .. }) = data.curve3d() else {
                ogeom_bail!(Construction, "a band ring's edge has no curve");
            };
            let Some(geometry) = model.geometry().curve(*curve) else {
                ogeom_bail!(Dangling, "curve is not in this model");
            };
            let geometry = ogeom_geom::Transformable::transformed(
                geometry,
                &occurrence.transform(model.datums())?,
                tol,
            )?;
            let Some(pcurve) = ogeom_intersect::exact_pcurve_over(&geometry, *range, surface, tol)
            else {
                ogeom_bail!(Construction, "a band ring's edge has no closed-form pcurve");
            };
            // A line pcurve's stated domain must cover the edge's range,
            // which for a circle anchored anywhere runs past one period.
            let pcurve = match &pcurve {
                ogeom_geom::PlanarCurve::Line(l) => {
                    let (lo, hi) = (l.domain().0.min(range.0), l.domain().1.max(range.1));
                    ogeom_geom::Line2d::over(l.axis(), lo, hi)?.into()
                }
                _ => pcurve,
            };
            let reversed = occurrence.orientation() == ogeom_topo::Orientation::Reversed;
            let (t0, t1) = if reversed {
                (range.1, range.0)
            } else {
                (range.0, range.1)
            };
            let start = pcurve.point_at(t0, tol)?;
            let turns = ((at.x - start.x) / span).round();
            let pcurve = pcurve.transformed(
                &Transform2::translation(Vector2::new(turns * span, 0.0)),
                tol,
            )?;
            at = pcurve.point_at(t1, tol)?;
            out.push((occurrence.clone(), pcurve, *range));
        }
        Ok((out, at))
    };
    let once_round = |from: f64, to: f64| ((to - from).abs() - span).abs() <= 1e-6 * span;

    // The band stands in the period from the column up, the surface's own
    // window's way round: a ring winding backward starts a period on.
    let (mut walked_a, mut end_a) = walk(model, ring_a, Point2::new(column, chart_a.y))?;
    let column = if end_a.x < column {
        (walked_a, end_a) = walk(model, ring_a, Point2::new(column + span, chart_a.y))?;
        column + span
    } else {
        column
    };
    if !once_round(column, end_a.x) {
        ogeom_bail!(Construction, "the first band ring does not go once round");
    }
    let end_column = end_a.x;

    // The second ring runs back from where the first ended.
    let mut ring_b: Vec<Shape> = ring_b.to_vec();
    let walked_b = if degenerate_b {
        let toward = (column - end_column).signum();
        let pole: ogeom_geom::PlanarCurve = ogeom_geom::Line2d::over(
            Axis2::new(
                Point2::new(end_column, chart_b.y),
                Direction2::new(Vector2::new(toward, 0.0), tol)?,
            ),
            0.0,
            span,
        )?
        .into();
        vec![(ring_b[0].clone(), pole, (0.0, span))]
    } else {
        let mut walked = walk(model, &ring_b, Point2::new(end_column, chart_b.y))?;
        if !once_round(end_column, walked.1.x) {
            ogeom_bail!(Construction, "the second band ring does not go once round");
        }
        if (walked.1.x - column).abs() > 1e-6 * span {
            ring_b = ring_b.iter().rev().map(Shape::reversed).collect();
            walked = walk(model, &ring_b, Point2::new(end_column, chart_b.y))?;
        }
        walked.0
    };

    let surface_id = model.geometry_mut().add_surface(surface.clone());
    for (edge, pcurve, range) in walked_a.into_iter().chain(walked_b) {
        attach_pcurve(
            model,
            &edge,
            pcurve,
            surface_id,
            Location::identity(),
            range,
        )?;
    }

    // The seam along the iso-curve at the column, built upward in `v`; the
    // occurrence climbing from the first ring to the second stands on the
    // column the first ring's walk ended at.
    let (va, vb) = (chart_a.y, chart_b.y);
    let Some(seam_curve) = seam_iso_u_curve(surface, column, tol) else {
        ogeom_bail!(
            Construction,
            "the surface's iso-curve has no closed form; no seam can be built"
        );
    };
    let (rows, from, to, downward) = if va <= vb {
        ((va, vb), start_a.clone(), start_b.clone(), false)
    } else {
        ((vb, va), start_b.clone(), start_a.clone(), true)
    };
    let curve_range = (
        iso_curve_parameter_at(surface, rows.0),
        iso_curve_parameter_at(surface, rows.1),
    );
    let seam = make_edge_between(model, seam_curve, curve_range, &from, &to, tol)?.shape;
    let side = |u: f64| -> OgeomResult<ogeom_geom::PlanarCurve> {
        Ok(ogeom_geom::Line2d::over(
            Axis2::new(
                Point2::new(u, 0.0),
                Direction2::new(Vector2::new(0.0, 1.0), tol)?,
            ),
            rows.0 - 1.0,
            rows.1 + 1.0,
        )?
        .into())
    };
    // The rings run as given, so the face's neighbours still meet them
    // the other way; which way the loop then goes round the chart says
    // which side the face faces. Clockwise, it faces against the surface,
    // and stores the loop walked back so it keeps the face on its left in
    // the chart: the climbing occurrence then stands where the walk
    // starts, on the first ring's column.
    let clockwise = (end_column - column) * (vb - va) < 0.0;
    let (forward_side, reversed_side) = if downward != clockwise {
        (column, end_column)
    } else {
        (end_column, column)
    };
    attach_seam(
        model,
        &seam,
        side(forward_side)?,
        side(reversed_side)?,
        surface_id,
        Location::identity(),
        rows,
    )?;
    let up = if downward {
        seam.reversed()
    } else {
        seam.clone()
    };
    let mut edges: Vec<Shape> = ring_a.to_vec();
    edges.push(up.clone());
    edges.extend(ring_b);
    edges.push(up.reversed());
    if clockwise {
        edges = edges.iter().rev().map(Shape::reversed).collect();
    }
    let wire = make_wire(model, &edges, tol)?.shape;
    let face = make_face_on(model, surface_id, &[wire], tol)?.shape;
    Ok(if clockwise { face.reversed() } else { face })
}

/// Build the face of a band between two closed rings that need not be
/// circles, each with a caller-supplied chart image.
///
/// [`make_revolution_band`]'s general sibling: where the band derives each
/// circle's row and pcurve itself, this takes the rings as they come (a
/// fitted tangency curve, a wavy trim), with the pcurve the caller already
/// knows for each, same-parameter over the edge's own range. The seam stays
/// an exact iso-column of the surface, which is what routes around the
/// closed-form refusal in [`make_face_with_pcurves`].
///
/// The caller's contract: both rings are closed, both chart images run the
/// full period *forward* in `u`, and both start on the same column; the
/// seam runs there, between the two start vertices. One ring may be a pole:
/// a degenerate edge whose image is the pole's row over `(0, period)`. The
/// face walks the lower ring forward and the upper one back, whichever
/// order they come in, so it keeps itself on the left of its walk.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if a
/// ring is not closed, the images disagree about the start column or do not
/// run the period forward, or the surface's iso-curve has no closed form.
pub fn make_band_between(
    model: &mut Model,
    surface: &SurfaceGeometry,
    rings: [(&Shape, ogeom_geom::PlanarCurve); 2],
    tol: Tolerances,
) -> OgeomResult<Shape> {
    use ogeom_geom::Curve2d as _;
    use ogeom_geom::Surface as _;

    let surface_id = model.geometry_mut().add_surface(surface.clone());
    let ((ua_dom, ub_dom), _) = surface.domain();
    let span = ub_dom - ua_dom;

    struct Ring {
        edge: Shape,
        vertex: Shape,
        crange: (f64, f64),
        pcurve: ogeom_geom::PlanarCurve,
        start: ogeom_math::Point2,
    }
    let mut prepared: Vec<Ring> = Vec::with_capacity(2);
    for (used, pcurve) in rings {
        let edge = if used.orientation() == ogeom_topo::Orientation::Reversed {
            used.reversed()
        } else {
            used.clone()
        };
        let Some((vertex, other)) = edge_vertices(model, &edge)? else {
            ogeom_bail!(Construction, "a band ring has no vertex");
        };
        if !vertex.is_same(&other) {
            ogeom_bail!(Construction, "a band ring is not closed");
        }
        let crange = {
            let Some(data) = model.node(&edge).and_then(|n| n.data().as_edge()) else {
                ogeom_bail!(Construction, "a band ring holds no edge data");
            };
            // A pole: no curve, and its chart image the pole's row run over
            // one period.
            if data.degenerate {
                (0.0, span)
            } else {
                let Some(EdgeRepr::Curve3d { range, .. }) = data.curve3d() else {
                    ogeom_bail!(Construction, "a band ring has no curve");
                };
                *range
            }
        };
        let start = pcurve.point_at(crange.0, tol)?;
        let end = pcurve.point_at(crange.1, tol)?;
        if (end.x - start.x - span).abs() > 1e-3 {
            ogeom_bail!(
                Construction,
                "a band ring's chart image must run the period forward in u"
            );
        }
        prepared.push(Ring {
            edge,
            vertex,
            crange,
            pcurve,
            start,
        });
    }
    // The band keeps itself on the left of its walk in the chart, which
    // runs the lower ring forward and the upper one back: the rings do not
    // cross, so their start rows say which is lower.
    if prepared[1].start.y < prepared[0].start.y {
        prepared.swap(0, 1);
    }
    // The connector between the rings' starts. On one column it is the
    // surface's own iso; on different columns it is the straight chart
    // segment: a ruling, a parallel arc, or a helix, all exact on a
    // cylinder, and refused by name elsewhere.
    // The rings close round the period, so a start a whole period from the
    // other's is the same column: the second ring's image is moved into the
    // first's period, or the connector would wind a full turn round to it.
    let turns = ((prepared[1].start.x - prepared[0].start.x) / span).round();
    if turns != 0.0 {
        let shift =
            ogeom_math::Transform2::translation(ogeom_math::Vector2::new(-turns * span, 0.0));
        prepared[1].pcurve = prepared[1].pcurve.transformed(&shift, tol)?;
        prepared[1].start = shift.apply(prepared[1].start);
    }
    let (start0, start1) = (prepared[0].start, prepared[1].start);
    let dcol = start1.x - start0.x;
    // The iso is for rings sharing a column to within the confusion
    // distance: the offset times the chart's stretch there, since an
    // off-column iso misses a start vertex by exactly that. Starts further
    // apart take the chart segment, which meets both exactly; a segment
    // spanning less than confusion would be an edge with no length. The
    // stretch is read no smaller than a millimetre per chart unit.
    let stretch = {
        let (du, _) = surface.d1_at(start0.x, start0.y, tol)?;
        du.magnitude().max(1.0 / tol.unit())
    };
    let (seam, up_is_forward, chart_from, chart_to) = if dcol.abs() * stretch <= tol.confusion() {
        let column = start0.x;
        let (va, vb) = (start0.y, start1.y);
        let Some(seam_curve) = seam_iso_u_curve(surface, column, tol) else {
            ogeom_bail!(
                Construction,
                "the surface's iso-curve has no closed form; no seam can be built"
            );
        };
        let (range, from, to, downward) = if va <= vb {
            (
                (va, vb),
                prepared[0].vertex.clone(),
                prepared[1].vertex.clone(),
                false,
            )
        } else {
            (
                (vb, va),
                prepared[1].vertex.clone(),
                prepared[0].vertex.clone(),
                true,
            )
        };
        let curve_range = (
            iso_curve_parameter_at(surface, range.0),
            iso_curve_parameter_at(surface, range.1),
        );
        // A ring fitted through its stations starts a fit error off the
        // exact column; its start vertex owns that slop.
        for (vertex, at) in [(&from, curve_range.0), (&to, curve_range.1)] {
            let Some(data) = model.node(vertex).and_then(|n| n.data().as_vertex()) else {
                ogeom_bail!(Construction, "a band ring's start vertex holds no point");
            };
            let placed = vertex.transform(model.datums())?.apply(data.point);
            let miss = seam_curve.point_at(at, tol)?.distance(placed);
            if miss > tol.confusion() {
                model.widen(vertex, ogeom_core::Tolerance::new_in(miss * 2.0, tol)?)?;
            }
        }
        let seam = make_edge_between(model, seam_curve, curve_range, &from, &to, tol)?.shape;
        let (a, b) = (
            ogeom_math::Point2::new(column, range.0),
            ogeom_math::Point2::new(column, range.1),
        );
        (seam, !downward, a, b)
    } else if !matches!(surface, SurfaceGeometry::Cylinder(_)) {
        // On any other surface the chart segment lifts to a curve with no
        // closed form (a loxodrome on a sphere, a skew run on a torus)
        // and is fitted through it, at the chart's own arc length so the
        // curve and its images share one parameter. The fit's error is the
        // vertices' to carry.
        let (a, b, from, to, forward) = if dcol > 0.0 {
            (
                start0,
                start1,
                prepared[0].vertex.clone(),
                prepared[1].vertex.clone(),
                true,
            )
        } else {
            (
                start1,
                start0,
                prepared[1].vertex.clone(),
                prepared[0].vertex.clone(),
                false,
            )
        };
        let length = (b.x - a.x).hypot(b.y - a.y);
        const SAMPLES: usize = 64;
        // Held to the target between the samples as well as at them; the
        // error is the worst measured, and the edge states it below.
        let target = tol.confusion() * 10.0;
        let stations = crate::traced::stations_between((0.0, length), &[], 3, SAMPLES);
        let fitted = crate::traced::fit_traced(
            |t| {
                let f = t / length;
                surface.point_at(a.x + (b.x - a.x) * f, a.y + (b.y - a.y) * f, tol)
            },
            &stations,
            3,
            target,
            tol,
        )?;
        if fitted.error > tol.confusion() * 1e3 {
            ogeom_bail!(
                NotDone,
                "a band's connector reached {} against a target of {target}",
                fitted.error
            );
        }
        let fit_error = fitted.error;
        let connector: ogeom_geom::Curve = ogeom_geom::Curve::BSpline(fitted.curve);
        // Against the vertices' own points, not the lifted chart points: a
        // ring's start vertex stands off the host by the ring's own slop
        // (a fitted seam a few microns off the surface it trims), and the
        // connector, which lies on the host, misses it by that much.
        for (vertex, at) in [(&from, 0.0), (&to, length)] {
            let Some(data) = model.node(vertex).and_then(|n| n.data().as_vertex()) else {
                ogeom_bail!(Construction, "a band ring's start vertex holds no point");
            };
            let placed = vertex.transform(model.datums())?.apply(data.point);
            let miss = connector.point_at(at, tol)?.distance(placed);
            if miss > tol.confusion() {
                model.widen(vertex, ogeom_core::Tolerance::new_in(miss * 2.0, tol)?)?;
            }
        }
        let seam = make_edge_between(model, connector, (0.0, length), &from, &to, tol)?.shape;
        if fit_error > tol.confusion() {
            model.widen(
                &seam,
                ogeom_core::Tolerance::new_in(fit_error + tol.confusion(), tol)?,
            )?;
        }
        (seam, forward, a, b)
    } else {
        let SurfaceGeometry::Cylinder(c) = surface else {
            ogeom_bail!(
                Construction,
                "a band whose rings start on different columns needs a chart \
                 connector; the surface above was not a cylinder"
            );
        };
        let cylinder = c.cylinder();
        let frame = cylinder.frame();
        // The chart segment, parameterized by the angle so the pcurve's
        // linear map onto it is exact.
        let (a, b, from, to, forward) = if dcol > 0.0 {
            (
                start0,
                start1,
                prepared[0].vertex.clone(),
                prepared[1].vertex.clone(),
                true,
            )
        } else {
            (
                start1,
                start0,
                prepared[1].vertex.clone(),
                prepared[0].vertex.clone(),
                false,
            )
        };
        let drow = b.y - a.y;
        let connector: ogeom_geom::Curve = if drow.abs() <= 1e-9 {
            // A parallel: an arc at one height.
            let lifted = ogeom_math::Frame::new(
                frame.origin() + frame.z().vector() * a.y,
                frame.z(),
                frame.x(),
                tol,
            )?;
            ogeom_geom::CircleCurve::new(ogeom_math::Circle::new(lifted, cylinder.radius(), tol)?)
                .into()
        } else {
            // A helix through both chart points: the pitch is the slope, and
            // the frame rides down so height zero lands where it must.
            let pitch = core::f64::consts::TAU * drow / (b.x - a.x);
            let dropped = ogeom_math::Frame::new(
                frame.origin()
                    + frame.z().vector() * (pitch / core::f64::consts::TAU).mul_add(-a.x, a.y),
                frame.z(),
                frame.x(),
                tol,
            )?;
            ogeom_geom::HelixCurve::over(dropped, cylinder.radius(), pitch, a.x, b.x)?.into()
        };
        let seam = make_edge_between(model, connector, (a.x, b.x), &from, &to, tol)?.shape;
        (seam, forward, a, b)
    };

    // Both rings run forward, so the walk closes as [lo, up, hi rev, down]:
    // the bottom ends at the far column, and the seam's two chart images sit
    // one period apart, assigned to whichever occurrence the walk meets
    // first.
    let segment_line = |shift: f64| -> OgeomResult<ogeom_geom::PlanarCurve> {
        let a = ogeom_math::Point2::new(chart_from.x + shift, chart_from.y);
        let b = ogeom_math::Point2::new(chart_to.x + shift, chart_to.y);
        let d = ogeom_math::Vector2::new(b.x - a.x, b.y - a.y);
        let m = d.x.hypot(d.y);
        if m <= 1e-12 {
            ogeom_bail!(Construction, "the seam's chart image has no length");
        }
        Ok(ogeom_geom::Line2d::over(
            ogeom_math::Axis2::new(a, ogeom_math::Direction2::new(d, tol)?),
            0.0,
            m,
        )?
        .into())
    };
    let (forward_shift, reversed_shift) = if up_is_forward {
        (span, 0.0)
    } else {
        (0.0, span)
    };
    // The pcurves run over their own arc length, start-for-start with the
    // seam's curve range, so that is the window the attachment states.
    let seam_length = (chart_to.x - chart_from.x).hypot(chart_to.y - chart_from.y);
    attach_seam(
        model,
        &seam,
        segment_line(forward_shift)?,
        segment_line(reversed_shift)?,
        surface_id,
        Location::identity(),
        (0.0, seam_length),
    )?;
    crate::state_pcurve_gaps_of(model, core::slice::from_ref(&seam), tol)?;
    for ring in &prepared {
        attach_pcurve(
            model,
            &ring.edge,
            ring.pcurve.clone(),
            surface_id,
            Location::identity(),
            ring.crange,
        )?;
    }

    let up = if up_is_forward {
        seam.clone()
    } else {
        seam.reversed()
    };
    let walk = vec![
        prepared[0].edge.clone(),
        up.clone(),
        prepared[1].edge.reversed(),
        up.reversed(),
    ];
    let wire = make_wire(model, &walk, tol)?.shape;
    Ok(make_face_on(model, surface_id, &[wire], tol)?.shape)
}
