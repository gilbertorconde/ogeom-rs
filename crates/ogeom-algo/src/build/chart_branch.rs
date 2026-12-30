//! Face wires put on one branch of a periodic chart.

use super::*;

/// The rows `v = c` of a chart periodic in `u` that its surface draws
/// together to one point each, low row first: a sphere's poles, a cone's
/// apex, the ends of a whole turn's profile that stand on its axis. Read
/// off the surface's own description, not off points of it; any other
/// surface has none named here.
pub fn pole_rows(surface: &SurfaceGeometry, tol: Tolerances) -> Vec<f64> {
    use ogeom_geom::Surface as _;
    if !surface.is_periodic_u() {
        return Vec::new();
    }
    match surface {
        SurfaceGeometry::Sphere(_) => {
            let half = core::f64::consts::FRAC_PI_2;
            vec![-half, half]
        }
        SurfaceGeometry::Cone(cone) => vec![cone.apex_height()],
        SurfaceGeometry::Revolution(turned) => {
            let (lo, hi) = turned.curve().domain();
            let axis = turned.axis();
            [lo, hi]
                .into_iter()
                .filter(|&v| {
                    turned
                        .curve()
                        .point_at(v, tol)
                        .is_ok_and(|p| p.distance(axis.project(p)) <= tol.confusion())
                })
                .collect()
        }
        _ => Vec::new(),
    }
}

/// Put a face's wires on one branch of a periodic chart.
///
/// An exchange file's pcurves, or a fit of them, answer with whatever
/// phase the inversion likes: a hole loop that straddles a drum's seam
/// comes back half on each branch (a loop that never closes in the chart,
/// which no mesher can cut), and a slitted wall's outer wire hops branches
/// at every slit. Walked in each wire's own order, an image whose start
/// misses the previous traversal's end by close to a whole period is
/// shifted by that period; a miss of half a period is a pole, where two
/// meridians meet at one point with no edge between them, and is left
/// alone. A seam representation carries both branches by design: the
/// walk passes through it on the side the occurrence uses and moves
/// nothing. Every wire after the first is then carried whole onto the
/// first wire's branch, the middle of the extent its images run over
/// brought within half a period of the first's, so rims, slits, holes and
/// rings closed by one edge all read in one chart.
/// The images are rewritten in place (`GeometryStore::pcurve_mut`), once
/// each; a slit uses one image twice.
///
/// # Errors
///
/// [`OgeomError::Dangling`](ogeom_core::OgeomError::Dangling) if a wire or
/// edge is not in this model.
pub fn chain_wire_branches(
    model: &mut Model,
    surface: ogeom_topo::SurfaceId,
    wires: &[Shape],
    tol: Tolerances,
) -> OgeomResult<()> {
    use ogeom_geom::Curve2d as _;
    use ogeom_geom::Surface as _;
    let Some(geometry) = model.geometry().surface(surface) else {
        ogeom_bail!(Dangling, "surface is not in this model");
    };
    let ((ua, ub), (va, vb)) = geometry.domain();
    let u_period = geometry.is_periodic_u().then_some(ub - ua);
    let v_period = geometry.is_periodic_v().then_some(vb - va);
    if u_period.is_none() && v_period.is_none() {
        return Ok(());
    }
    // A whole number of periods, when the gap is within a quarter period
    // of one; nothing for a pole's half-period hop.
    let whole = |gap: f64, period: Option<f64>| -> f64 {
        period.map_or(0.0, |p| {
            let k = (gap / p).round();
            if k != 0.0 && (gap - k * p).abs() <= p * 0.25 {
                k * p
            } else {
                0.0
            }
        })
    };
    // A wire's images in traversal order: the pcurve to move (none for a
    // seam), its start and end in the edge's own direction, and points
    // along it, which place a loop closed by one edge whose ends say
    // nothing of where it runs.
    type Image = (
        Option<ogeom_topo::PCurveId>,
        ogeom_math::Point2,
        ogeom_math::Point2,
        Vec<ogeom_math::Point2>,
    );
    /// How many steps each image is sampled at for the wire's extent.
    const STEPS: u32 = 8;
    let images = |model: &Model, wire: &Shape| -> OgeomResult<Vec<Image>> {
        let mut out = Vec::new();
        for edge in model.ordered_children_of(wire)? {
            let Some(data) = model.node(&edge).and_then(|n| n.data().as_edge()) else {
                ogeom_bail!(Dangling, "edge is not in this model");
            };
            let reversed = edge.orientation() == ogeom_topo::Orientation::Reversed;
            let (id, movable, range) = match data.pcurve_for(surface, edge.location()) {
                Some(EdgeRepr::PCurve { curve, range, .. }) => (*curve, true, *range),
                Some(EdgeRepr::Seam {
                    forward,
                    reversed: back,
                    range,
                    ..
                }) => (if reversed { *back } else { *forward }, false, *range),
                _ => continue,
            };
            let Some(planar) = model.geometry().pcurve(id) else {
                ogeom_bail!(Dangling, "pcurve is not in this model");
            };
            let (t_start, t_end) = if reversed {
                (range.1, range.0)
            } else {
                (range.0, range.1)
            };
            let mut along = Vec::with_capacity(STEPS as usize - 1);
            for k in 1..STEPS {
                let t = range.0 + (range.1 - range.0) * f64::from(k) / f64::from(STEPS);
                along.push(planar.point_at(t, tol)?);
            }
            out.push((
                movable.then_some(id),
                planar.point_at(t_start, tol)?,
                planar.point_at(t_end, tol)?,
                along,
            ));
        }
        Ok(out)
    };
    let mut first_centre: Option<ogeom_math::Point2> = None;
    for wire in wires {
        let wire_images = images(model, wire)?;
        if wire_images.is_empty() {
            continue;
        }
        // The chain, dry: each image's shift so its start meets the
        // previous end, an image already placed taking its earlier shift.
        let mut shifts: Vec<(ogeom_topo::PCurveId, ogeom_math::Vector2)> = Vec::new();
        let mut prev_end: Option<ogeom_math::Point2> = None;
        let mut lo = ogeom_math::Point2::new(f64::INFINITY, f64::INFINITY);
        let mut hi = ogeom_math::Point2::new(f64::NEG_INFINITY, f64::NEG_INFINITY);
        for (id, start, end, along) in &wire_images {
            let shift = match id {
                None => ogeom_math::Vector2::new(0.0, 0.0),
                Some(id) => match shifts.iter().find(|(seen, _)| seen == id) {
                    Some((_, s)) => *s,
                    None => {
                        let s = prev_end.map_or(ogeom_math::Vector2::new(0.0, 0.0), |prev| {
                            ogeom_math::Vector2::new(
                                whole(prev.x - start.x, u_period),
                                whole(prev.y - start.y, v_period),
                            )
                        });
                        shifts.push((*id, s));
                        s
                    }
                },
            };
            let (s, e) = (*start + shift, *end + shift);
            for p in along.iter().map(|p| *p + shift).chain([s, e]) {
                lo = ogeom_math::Point2::new(lo.x.min(p.x), lo.y.min(p.y));
                hi = ogeom_math::Point2::new(hi.x.max(p.x), hi.y.max(p.y));
            }
            prev_end = Some(e);
        }
        // Then the whole wire onto the first wire's branch.
        let centre = ogeom_math::Point2::new(f64::midpoint(lo.x, hi.x), f64::midpoint(lo.y, hi.y));
        let carry = match first_centre {
            None => {
                first_centre = Some(centre);
                ogeom_math::Vector2::new(0.0, 0.0)
            }
            Some(first) => ogeom_math::Vector2::new(
                u_period.map_or(0.0, |p| ((first.x - centre.x) / p).round() * p),
                v_period.map_or(0.0, |p| ((first.y - centre.y) / p).round() * p),
            ),
        };
        for (id, shift) in shifts {
            let total = shift + carry;
            if total.x == 0.0 && total.y == 0.0 {
                continue;
            }
            let Some(planar) = model.geometry().pcurve(id) else {
                ogeom_bail!(Dangling, "pcurve is not in this model");
            };
            let shifted = planar.transformed(&ogeom_math::Transform2::translation(total), tol)?;
            if let Some(slot) = model.geometry_mut().pcurve_mut(id) {
                *slot = shifted;
            }
        }
    }
    Ok(())
}

/// A wire's edge uses with the chart closed where the surface collapses.
///
/// A face whose boundary passes through a pole or an apex meets it in space
/// at one vertex, but in the chart the use arriving there and the use
/// leaving it sit apart along the row (or column) that collapses to that
/// point: a sphere bounded by its seam walked both ways arrives at the north
/// pole on one side of the chart and leaves it on the other. An exchange
/// file has no edge for that stretch, and without one the boundary does not
/// close in the chart. Between consecutive uses that share a vertex and
/// whose images sit apart on a stretch the surface maps to that one point, a
/// degenerate edge is put in, its pcurve the straight run across. On a
/// B-spline patch, beside a side of the chart whose control points all
/// stand within the confusion distance of one point, where a fitted image
/// stops short of the side, the stretch need only stand within the shared
/// vertex's tolerance of it, bounded by the control points of the patch
/// over the stretch; the edge put in states that bound as its tolerance.
/// A wire of one use gets no such stretch. A wire
/// whose images break anywhere else (an image a period off its neighbours,
/// which the mesher folds back) has no run to trust, and comes back as it
/// is, as does one with a use that has no image on `surface`.
///
/// # Errors
///
/// [`OgeomError::Dangling`](ogeom_core::OgeomError::Dangling) if the surface,
/// an edge or a pcurve is not in this model.
pub fn closed_at_poles(
    model: &mut Model,
    surface: ogeom_topo::SurfaceId,
    edges: &[Shape],
    tol: Tolerances,
) -> OgeomResult<Vec<Shape>> {
    use ogeom_geom::Curve2d as _;
    use ogeom_geom::Surface as _;
    let Some(geometry) = model.geometry().surface(surface).cloned() else {
        ogeom_bail!(Dangling, "surface is not in this model");
    };
    let ((ua, ub), (va, vb)) = geometry.domain();
    let span = (ub - ua).abs().max((vb - va).abs());
    // Each use's chart start and end, in the direction it is walked.
    let mut ends = Vec::with_capacity(edges.len());
    for edge in edges {
        let Some(data) = model.node(edge).and_then(|n| n.data().as_edge()) else {
            ogeom_bail!(Dangling, "edge is not in this model");
        };
        let reversed = edge.orientation() == ogeom_topo::Orientation::Reversed;
        let (id, range) = match data.pcurve_for(surface, edge.location()) {
            Some(EdgeRepr::PCurve { curve, range, .. }) => (*curve, *range),
            Some(EdgeRepr::Seam {
                forward,
                reversed: back,
                range,
                ..
            }) => (if reversed { *back } else { *forward }, *range),
            _ => return Ok(edges.to_vec()),
        };
        let Some(planar) = model.geometry().pcurve(id) else {
            ogeom_bail!(Dangling, "pcurve is not in this model");
        };
        let (t_start, t_end) = if reversed {
            (range.1, range.0)
        } else {
            (range.0, range.1)
        };
        ends.push((planar.point_at(t_start, tol)?, planar.point_at(t_end, tol)?));
    }
    let collapses = |from: Point2, to: Point2| -> bool {
        let Ok(at) = geometry.point_at(from.x, from.y, tol) else {
            return false;
        };
        (1..=4).all(|k| {
            let s = f64::from(k) / 4.0;
            let p = Point2::new(from.x + (to.x - from.x) * s, from.y + (to.y - from.y) * s);
            geometry
                .point_at(p.x, p.y, tol)
                .is_ok_and(|q| q.distance(at) <= tol.confusion())
        })
    };
    // On a B-spline patch, the side of the chart a run lies beside, read
    // off its ends: within a millionth of the chart's span of one end of
    // the domain, `v = c` (`along_u`) or `u = c`. A fitted image reaches
    // the pole only as near as its fit, and the run between two such
    // images lies along the pole's side rather than on it. A wire of one
    // use has no such run: its two ends are one image's, and a run between
    // them walks back over the ring.
    let spline = match &geometry {
        SurfaceGeometry::BSpline(spline) if edges.len() > 1 => Some(spline),
        _ => None,
    };
    let beside_pole = |from: Point2, to: Point2| -> Option<(bool, f64)> {
        spline?;
        let near = |a: f64, c: f64| (a - c).abs() <= span * 1e-6;
        [va, vb]
            .into_iter()
            .find(|&c| near(from.y, c) && near(to.y, c))
            .map(|c| (true, c))
            .or_else(|| {
                [ua, ub]
                    .into_iter()
                    .find(|&c| near(from.x, c) && near(to.x, c))
                    .map(|c| (false, c))
            })
    };
    // Each junction: whether the images meet there, or which pole run
    // closes it.
    // A run's vertex, its ends in the chart, and how far it strays from the
    // vertex where that is not within the confusion distance.
    type Run = (Shape, Point2, Point2, Option<f64>);
    let mut runs: Vec<Option<Run>> = Vec::with_capacity(edges.len());
    for (i, edge) in edges.iter().enumerate() {
        let j = (i + 1) % edges.len();
        // A miss that small is fitting slop between images that meet, and
        // collapses to a point on any surface. So is one too short in the
        // chart to be an edge of its own whose ends stand at one point in
        // space: on a chart spanning a fortieth of a unit, a millionth of
        // the span is shorter than the confusion distance.
        let (from, to) = (ends[i].1, ends[j].0);
        let gap = from.distance(to);
        let meets_in_space = || match (
            geometry.point_at(from.x, from.y, tol),
            geometry.point_at(to.x, to.y, tol),
        ) {
            (Ok(p), Ok(q)) => p.distance(q) <= tol.confusion(),
            _ => false,
        };
        if gap <= span * 1e-6 || (gap <= tol.confusion() && meets_in_space()) {
            runs.push(None);
            continue;
        }
        let (Some((_, arriving)), Some((leaving, _))) = (
            edge_vertices(model, edge)?,
            edge_vertices(model, &edges[j])?,
        ) else {
            return Ok(edges.to_vec());
        };
        if arriving.node() != leaving.node() {
            return Ok(edges.to_vec());
        }
        // Beside a pole, the run is the pole's where the patch over the
        // run's rectangle, and the side it lies beside, stand within the
        // tolerance the shared vertex states of that vertex: a B-spline
        // patch with positive weights lies in the hull of its control
        // points, so the farthest of them from the vertex bounds how far
        // the run strays from it.
        let stray = if collapses(from, to) {
            None
        } else if let (Some(spline), Some((along_u, c))) = (spline, beside_pole(from, to)) {
            let Some(vertex) = model.node(&arriving).and_then(|n| n.data().as_vertex()) else {
                return Ok(edges.to_vec());
            };
            let at = arriving.transform(model.datums())?.apply(vertex.point);
            let place = edge.transform(model.datums())?;
            let within = vertex.tolerance.get().max(tol.confusion());
            match run_stray(
                spline,
                along_u,
                c,
                (from, to),
                |p| place.apply(p).distance(at),
                within,
                tol,
            ) {
                Some(stray) => Some(stray),
                None => return Ok(edges.to_vec()),
            }
        } else {
            return Ok(edges.to_vec());
        };
        runs.push(Some((arriving, from, to, stray)));
    }
    let mut out = Vec::with_capacity(edges.len() + 2);
    for (edge, run) in edges.iter().zip(runs) {
        out.push(edge.clone());
        let Some((at, from, to, stray)) = run else {
            continue;
        };
        let mut data = EdgeData::new_in(tol);
        data.degenerate = true;
        if let Some(stray) = stray {
            data.tolerance = ogeom_core::Tolerance::new_in(stray, tol)?;
        }
        let pole = model.add_edge(data, &[at.clone(), at])?;
        attach_pcurve(
            model,
            &pole,
            ogeom_geom::Line2d::segment(from, to, tol)?.into(),
            surface,
            Location::identity(),
            (0.0, from.distance(to)),
        )?;
        out.push(pole);
    }
    Ok(out)
}

/// How far from a vertex, by `distance`, a run from `from` to `to` in
/// `spline`'s chart strays, where it lies beside the side `v = c`
/// (`along_u`) or `u = c`, that side is drawn to one point, and the bound
/// comes within `within`: the greatest distance over the control points
/// of the patches cut to the rectangle the run and the side span, in up
/// to 64 pieces along the side, or of the side's own curve where the run
/// lies on the side. A patch, or a curve, whose weights are all
/// positive lies in the hull of its control points, and the distance from
/// a point is convex, so its greatest over the hull is at a control point;
/// for the same reason the side is drawn to within the confusion distance
/// of a point where its control points all stand that near their first.
/// `None` where the side is not drawn to a point, the bound does not come
/// within `within`, the rectangle leaves the domain or has no width along
/// the side, or a weight is not positive.
fn run_stray(
    spline: &ogeom_geom::BSplineSurface,
    along_u: bool,
    c: f64,
    (from, to): (Point2, Point2),
    distance: impl Fn(ogeom_math::Point) -> f64,
    within: f64,
    tol: Tolerances,
) -> Option<f64> {
    let (along, across) = if along_u {
        ((from.x, to.x), (from.y, to.y))
    } else {
        ((from.y, to.y), (from.x, to.x))
    };
    let along = (along.0.min(along.1), along.0.max(along.1));
    let across = (across.0.min(across.1).min(c), across.0.max(across.1).max(c));
    if along.1 <= along.0 {
        return None;
    }
    let farthest = |points: &[ogeom_math::Weighted<ogeom_math::Point>]| {
        points.iter().try_fold(0.0_f64, |far, w| {
            (w.weight > 0.0).then(|| far.max(distance(w.point())))
        })
    };
    let side = if along_u {
        spline.iso_v_curve(c, tol)
    } else {
        spline.iso_u_curve(c, tol)
    }
    .ok()?;
    let row = side.control_points();
    let first = row.first()?.point();
    let drawn = row
        .iter()
        .all(|w| w.weight > 0.0 && w.point().distance(first) <= tol.confusion());
    if !drawn {
        return None;
    }
    if across.1 <= across.0 {
        return farthest(row).filter(|&far| far <= within);
    }
    // The hull of a patch over a narrower rectangle lies nearer it, so the
    // run is cut along the side into halves, quarters and so on until the
    // bound is within reach or the pieces are a sixty-fourth of the run.
    for pieces in [1_u32, 2, 4, 8, 16, 32, 64] {
        let step = (along.1 - along.0) / f64::from(pieces);
        let mut far = 0.0_f64;
        for k in 0..pieces {
            let lo = step.mul_add(f64::from(k), along.0);
            let hi = if k + 1 == pieces { along.1 } else { lo + step };
            let (u, v) = if along_u {
                ((lo, hi), across)
            } else {
                (across, (lo, hi))
            };
            let patch = spline.segment(u, v, tol).ok()?;
            far = far.max(farthest(patch.grid().points())?);
            if far > within && pieces < 64 {
                break;
            }
        }
        if far <= within {
            return Some(far);
        }
    }
    None
}

/// The one wire a face on a B-spline closed round in `u` takes when its
/// file bounds it by rings alone and writes no seam: each ring runs the
/// whole period along the chart, from one end column to the other, and
/// without a seam no ring meets another, so the boundary encloses nothing
/// in the chart. The seam is the surface's own column at the period's
/// join, exact (the iso-curve the control columns trace), from where one
/// ring's walk ends to where the next begins; walked up one end column and
/// back down the other, it closes the two rings into one loop. A single
/// ring opposite a row the surface collapses to a point (a dome's pole)
/// takes the seam to that point and back, and the pole's run across the
/// chart is laid by [`closed_at_poles`].
///
/// `None` where the face is not that shape: another surface, one closed
/// the other way or periodic, a wire of more than one edge, or a ring
/// whose image does not run end column to end column along one row.
///
/// # Errors
///
/// [`OgeomError::Dangling`](ogeom_core::OgeomError::Dangling) if the
/// surface, an edge or a pcurve is not in this model.
pub fn belted_wire(
    model: &mut Model,
    surface: ogeom_topo::SurfaceId,
    wires: &[Shape],
    tol: Tolerances,
) -> OgeomResult<Option<Shape>> {
    use ogeom_geom::Curve2d as _;
    use ogeom_geom::Surface as _;
    let Some(SurfaceGeometry::BSpline(spline)) = model.geometry().surface(surface).cloned() else {
        return Ok(None);
    };
    if !spline.is_closed_u(tol) || spline.is_periodic_u() || spline.is_closed_v(tol) {
        return Ok(None);
    }
    if wires.is_empty() || wires.len() > 2 {
        return Ok(None);
    }
    let ((u0, u1), (v0, v1)) = spline.domain();
    let slack = (u1 - u0).abs().max((v1 - v0).abs()) * 1e-6;
    // Each ring: its use, the vertex it starts and ends at, and its walk's
    // row, start column and end column.
    struct Belt {
        edge: Shape,
        vertex: Shape,
        row: f64,
        from: f64,
        to: f64,
    }
    let mut belts = Vec::with_capacity(2);
    for wire in wires {
        let edges = model.ordered_children_of(wire)?;
        let [edge] = edges.as_slice() else {
            return Ok(None);
        };
        let Some((a, b)) = edge_vertices(model, edge)? else {
            return Ok(None);
        };
        if !a.is_same(&b) {
            return Ok(None);
        }
        let Some(data) = model.node(edge).and_then(|n| n.data().as_edge()) else {
            ogeom_bail!(Dangling, "edge is not in this model");
        };
        if data.degenerate {
            return Ok(None);
        }
        let Some(EdgeRepr::PCurve { curve, range, .. }) = data.pcurve_for(surface, edge.location())
        else {
            return Ok(None);
        };
        let Some(planar) = model.geometry().pcurve(*curve) else {
            ogeom_bail!(Dangling, "pcurve is not in this model");
        };
        let reversed = edge.orientation() == ogeom_topo::Orientation::Reversed;
        let (s, e) = (
            planar.point_at(range.0, tol)?,
            planar.point_at(range.1, tol)?,
        );
        let (s, e) = if reversed { (e, s) } else { (s, e) };
        let column = |x: f64| -> Option<f64> {
            if (x - u0).abs() <= slack {
                Some(u0)
            } else if (x - u1).abs() <= slack {
                Some(u1)
            } else {
                None
            }
        };
        let (Some(from), Some(to)) = (column(s.x), column(e.x)) else {
            return Ok(None);
        };
        if from == to || (s.y - e.y).abs() > slack {
            return Ok(None);
        }
        belts.push(Belt {
            edge: edge.clone(),
            vertex: a,
            row: f64::midpoint(s.y, e.y),
            from,
            to,
        });
    }
    // The far end of the seam: the second ring's vertex, or the point the
    // row opposite a lone ring collapses to.
    let (end_vertex, end_row) = if let [_, second] = belts.as_slice() {
        if second.from != belts[0].to {
            return Ok(None);
        }
        (second.vertex.clone(), second.row)
    } else {
        let row = if (belts[0].row - v0).abs() <= (belts[0].row - v1).abs() {
            v1
        } else {
            v0
        };
        let across = spline.iso_v_curve(row, tol)?;
        let points: Vec<Point> = (0..=8)
            .map(|k| {
                let t = u0 + (u1 - u0) * f64::from(k) / 8.0;
                ogeom_geom::Curve3d::point_at(&across, t, tol)
            })
            .collect::<OgeomResult<_>>()?;
        if points
            .iter()
            .any(|p| p.distance(points[0]) > tol.confusion())
        {
            return Ok(None);
        }
        (model.add_vertex(VertexData::new_in(points[0], tol)), row)
    };
    let first = &belts[0];
    let up = first.row < end_row;
    let (lo, hi) = if up {
        (first.vertex.clone(), end_vertex)
    } else {
        (end_vertex, first.vertex.clone())
    };
    let column_curve: Curve = spline.iso_u_curve(first.to, tol)?.into();
    let range = (first.row.min(end_row), first.row.max(end_row));
    let seam = make_edge_between(model, column_curve, range, &lo, &hi, tol)?.shape;
    let column = |u: f64| -> OgeomResult<ogeom_geom::PlanarCurve> {
        Ok(ogeom_geom::Line2d::over(
            ogeom_math::Axis2::new(
                Point2::new(u, 0.0),
                ogeom_math::Direction2::new(ogeom_math::Vector2::new(0.0, 1.0), tol)?,
            ),
            range.0,
            range.1,
        )?
        .into())
    };
    // The seam's Forward use climbs; walked up the first ring's end column
    // where the walk climbs, and down its start column where it falls.
    let (forward_col, reversed_col) = if up {
        (first.to, first.from)
    } else {
        (first.from, first.to)
    };
    attach_seam(
        model,
        &seam,
        column(forward_col)?,
        column(reversed_col)?,
        surface,
        Location::identity(),
        range,
    )?;
    let climb = if up { seam.clone() } else { seam.reversed() };
    let mut walk = vec![first.edge.clone(), climb.clone()];
    if let [_, second] = belts.as_slice() {
        walk.push(second.edge.clone());
    }
    walk.push(climb.reversed());
    Ok(Some(make_wire(model, &walk, tol)?.shape))
}
