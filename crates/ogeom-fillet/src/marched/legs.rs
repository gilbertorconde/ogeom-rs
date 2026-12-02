//! The legs: patches of the hosts' own surfaces bounded by the marched rails.

use super::*;

/// The rail as a leg left it: whole, or split into pieces (each with its
/// range on the rail's curve, in the rail's own order) that every face on
/// the rail walks in its place.
pub(super) type RailPieces = Option<Vec<(Shape, (f64, f64))>>;

/// One leg: the host's own surface bounded by the marched rail and the
/// edge's ring. A rail that winds the chart's period takes the band with its
/// connector seam; a contractible one takes the annular two-wire face.
///
/// A rail whose chart image the fit refuses comes back as the inner error,
/// the model untouched.
#[allow(clippy::too_many_arguments, reason = "one construction, all its data")]
pub(super) fn host_leg(
    model: &mut Model,
    host: &SurfaceGeometry,
    on_host: &[(f64, f64)],
    u_params: &[f64],
    rail: &Shape,
    guide: &Curve,
    guide_range: (f64, f64),
    fit_target: f64,
    tol: Tolerances,
) -> OgeomResult<Result<(Shape, RailPieces), ogeom_core::OgeomError>> {
    // A patch closed round `v` alone (a marched band, closed in `v` by the
    // fit's convention) is charted transposed, so its loops wind in `u` as
    // every leg below reads them; the leg is then rebuilt on the patch's
    // own chart, where the solid's face on it lies.
    if let SurfaceGeometry::BSpline(patch) = host
        && period_of(host).is_none()
        && period_v_of(host).is_some()
    {
        let transposed: SurfaceGeometry = ogeom_geom::BSplineSurface::rational(
            patch.v_knots().clone(),
            patch.u_knots().clone(),
            patch.grid().transposed(),
        )?
        .into();
        let swapped: Vec<(f64, f64)> = on_host.iter().map(|&(u, v)| (v, u)).collect();
        let leg = host_leg(
            model,
            &transposed,
            &swapped,
            u_params,
            rail,
            guide,
            guide_range,
            fit_target,
            tol,
        )?;
        let Ok((leg, pieces)) = leg else {
            return Ok(leg);
        };
        return Ok(Ok((untransposed(model, &leg, host, tol)?, pieces)));
    }
    let n = on_host.len();
    // The rail's chart image, closed: the marcher solved these parameters,
    // so the fit through them at the grid's own u-parameters is
    // same-parameter with the rail's curve.
    let mut rail_chart: Vec<Point2> = on_host.iter().map(|(u, v)| Point2::new(*u, *v)).collect();
    // The walker clamps parameters into the chart window, so a loop that
    // crosses the seam comes back wrapped; unwrap it before anything is
    // fitted through it.
    if let Some(period) = period_of(host) {
        for i in 1..rail_chart.len() {
            let mut u = rail_chart[i].x;
            while u - rail_chart[i - 1].x > period / 2.0 {
                u -= period;
            }
            while rail_chart[i - 1].x - u > period / 2.0 {
                u += period;
            }
            rail_chart[i].x = u;
        }
    }
    if let Some(period) = period_v_of(host) {
        for i in 1..rail_chart.len() {
            let mut v = rail_chart[i].y;
            while v - rail_chart[i - 1].y > period / 2.0 {
                v -= period;
            }
            while rail_chart[i - 1].y - v > period / 2.0 {
                v += period;
            }
            rail_chart[i].y = v;
        }
    }
    let winding = period_of(host).map_or(0.0, |period| {
        // The unwrapped loop's chart displacement over one closing step,
        // rounded to whole periods.
        let delta = rail_chart[n - 1].x - rail_chart[0].x + (rail_chart[1].x - rail_chart[0].x);
        (delta / period).round() * period
    });
    // The loop's first station stands where the march put it, which on a
    // seam's column is either side of the seam by rounding. A station
    // re-solved onto the column can land a hair under the chart's far
    // edge, and a loop unwrapped forward from there runs a whole period
    // past the window, where the host face never meets the rail: its
    // arrangement drops what lies outside its chart. The whole loop is
    // slid by whole periods so its first station starts inside the window,
    // the hair under the far edge read as the near one.
    if let Some(period) = period_of(host) {
        use ogeom_geom::Surface as _;
        let ((u0, _), _) = host.domain();
        let turns = ((rail_chart[0].x - u0 + period * 1e-6) / period).floor();
        if turns != 0.0 {
            for uv in &mut rail_chart {
                uv.x -= turns * period;
            }
        }
    }
    rail_chart.push(Point2::new(rail_chart[0].x + winding, rail_chart[0].y));
    let rail_pcurve = {
        let image = rail_image(
            model,
            host,
            rail,
            u_params,
            rail_chart[0],
            winding,
            fit_target,
            tol,
        );
        let (pcurve, deviation) = match image {
            Ok(image) => image,
            Err(refused) => return Ok(Err(refused)),
        };
        widen_edge(model, rail, deviation)?;
        pcurve
    };

    // The apex ring: a fresh closed edge on the guide's own curve (turned
    // round when its own parameterization winds the chart backward, since
    // the band runs every period forward), its chart image inverted in
    // closed form and unwrapped for continuity.
    let chart_run = |guide: &Curve| -> OgeomResult<(Vec<f64>, Vec<Point2>)> {
        // Dense enough for a loop round a bore on a cone, whose image bends
        // hard where the bore leaves the wall; a fit through fewer misses.
        let samples = 256;
        let mut params: Vec<f64> = Vec::with_capacity(samples + 1);
        let mut chart: Vec<Point2> = Vec::with_capacity(samples + 1);
        let mut prev: Option<Point2> = None;
        for i in 0..=samples {
            #[allow(clippy::cast_precision_loss)]
            let t = guide_range.0 + (guide_range.1 - guide_range.0) * (i as f64) / (samples as f64);
            let p = guide.point_at(t, tol)?;
            let uv = chart_of(host, p, prev, tol)?;
            params.push(t);
            chart.push(uv);
            prev = Some(uv);
        }
        Ok((params, chart))
    };
    let (mut apex_params, mut apex_chart) = chart_run(guide)?;
    let mut apex_guide = guide.clone();
    if apex_chart[apex_chart.len() - 1].x < apex_chart[0].x - 1e-6 {
        use ogeom_geom::Reversible as _;
        apex_guide = guide.clone().reversed();
        (apex_params, apex_chart) = chart_run(&apex_guide)?;
    }
    let apex = ogeom_algo::make_edge(model, apex_guide.clone(), guide_range, tol)?.shape;
    // Exact wherever the chart has a closed form (coinciding to machine
    // precision with the strands the boolean draws from the same curve is
    // what keeps slivers out of the arrangement), fitted only past that.
    // The leg's surface, windowed to its own neighbourhood. A leg carrying
    // the host's whole domain pairs with faces far from the seat, and the
    // duplicate strands it draws there interleave with the faces' own
    // boundaries as slivers no classifier can hold.
    let host = &windowed(host, &apex_chart, &rail_chart, tol)?;
    let apex_pcurve = match ogeom_intersect::exact_pcurve_of(&apex_guide, host, tol) {
        Some(exact) => exact,
        None => {
            let fitted = ogeom_geom::fit::fit_points_2d_at_closed(
                &apex_params,
                &apex_chart,
                3,
                fit_target,
                tol,
            )?;
            if !fitted.met {
                ogeom_bail!(
                    NotDone,
                    "the edge's chart image reached {} against a target of {fit_target}",
                    fitted.error
                );
            }
            // The target is in the chart's units; the edge states the gap
            // the image stands from the guide once lifted, as a length.
            let pcurve = PlanarCurve::from(fitted.curve);
            let gap = ogeom_algo::pcurve_fit::lifted_gap(
                (&apex_guide, guide_range),
                (&pcurve, guide_range),
                host,
                false,
                tol,
            )?;
            if gap > tol.confusion() {
                model.widen(
                    &apex,
                    ogeom_core::Tolerance::new_in(gap + tol.confusion(), tol)?,
                )?;
            }
            pcurve
        }
    };

    let apex_winds = period_of(host).is_some_and(|period| {
        let run = apex_chart[apex_chart.len() - 1].x - apex_chart[0].x;
        (run / period).round().abs() >= 1.0
    });
    if (winding.abs() > 1e-6) != apex_winds {
        // One loop winds the period and the other does not: the leg holds
        // the pole between them (a rim beside a sphere's pole, its rail
        // passing over it).
        let (wound, contractible) = if apex_winds {
            (
                (&apex, apex_pcurve, guide_range),
                (
                    rail,
                    rail_pcurve,
                    (u_params[0], u_params[u_params.len() - 1]),
                    rail_chart.as_slice(),
                ),
            )
        } else {
            (
                (
                    rail,
                    rail_pcurve,
                    (u_params[0], u_params[u_params.len() - 1]),
                ),
                (&apex, apex_pcurve, guide_range, apex_chart.as_slice()),
            )
        };
        let wound_chart = if apex_winds { &apex_chart } else { &rail_chart };
        return pole_leg(
            model,
            host,
            wound,
            wound_chart,
            contractible,
            !apex_winds,
            tol,
        )
        .map(Ok);
    }
    if winding.abs() > 1e-6 {
        // Both loops wind the period; the band with its connector closes the
        // strip between them. The band wants the period run *forward*.
        if winding < 0.0 {
            ogeom_bail!(
                Construction,
                "the seat winds against its host's chart; reversing the \
                 guide is still owed; see docs/CAPABILITIES.md, fillet.edge-blends"
            );
        }
        Ok(Ok((
            ogeom_algo::make_band_between(
                model,
                host,
                [(&apex, apex_pcurve), (rail, rail_pcurve.clone())],
                tol,
            )?,
            None,
        )))
    } else {
        // Contractible loops: an annular patch, outer wire first.
        let apex_area = chart_area(&apex_chart);
        let rail_area = chart_area(&rail_chart);
        let surface_id = model.geometry_mut().add_surface(host.clone());
        ogeom_algo::attach_pcurve(
            model,
            &apex,
            apex_pcurve,
            surface_id,
            ogeom_topo::Location::identity(),
            guide_range,
        )?;
        ogeom_algo::attach_pcurve(
            model,
            rail,
            rail_pcurve,
            surface_id,
            ogeom_topo::Location::identity(),
            (u_params[0], u_params[u_params.len() - 1]),
        )?;
        // The outer ring turns anticlockwise in the chart and the hole
        // clockwise, so the leg keeps itself on the left of both.
        let outer_apex = apex_area.abs() >= rail_area.abs();
        let turned = |ring: &Shape, area: f64, outer: bool| {
            if (area > 0.0) == outer {
                ring.clone()
            } else {
                ring.reversed()
            }
        };
        let apex_wire =
            ogeom_algo::make_wire(model, &[turned(&apex, apex_area, outer_apex)], tol)?.shape;
        let rail_wire =
            ogeom_algo::make_wire(model, &[turned(rail, rail_area, !outer_apex)], tol)?.shape;
        let wires = if outer_apex {
            [apex_wire, rail_wire]
        } else {
            [rail_wire, apex_wire]
        };
        // The two images are found apart (the rail's slid into the chart's
        // window, the ring's wherever its inversion answers) and can lie a
        // period apart; the patch between them is one chart's.
        ogeom_algo::chain_wire_branches(model, surface_id, &wires, tol)?;
        Ok(Ok((
            ogeom_algo::make_face_on(model, surface_id, &wires, tol)?.shape,
            None,
        )))
    }
}

/// `leg`, a face on a patch's transposed chart, rebuilt on `host`, the
/// patch itself: each edge's image mirrored across the chart's diagonal
/// (a seam's two sides exchanged, as its uses are turned), and the wires
/// turned so the face keeps its region; facing as `leg` faced turned over.
fn untransposed(
    model: &mut Model,
    leg: &Shape,
    host: &SurfaceGeometry,
    tol: Tolerances,
) -> OgeomResult<Shape> {
    let Some(transposed) = model
        .node(leg)
        .and_then(|n| n.data().as_face())
        .map(|d| d.surface)
    else {
        ogeom_bail!(Construction, "a leg holds no face data");
    };
    let mirror = ogeom_math::Transform2::line_mirror(
        Point2::new(0.0, 0.0),
        ogeom_math::Direction2::new(ogeom_math::Vector2::new(1.0, -1.0), tol)?,
    );
    let surface = model.geometry_mut().add_surface(host.clone());
    for edge in ogeom_topo::explore_unique(model, leg, ShapeType::Edge)? {
        let Some(repr) = model
            .node(&edge)
            .and_then(|n| n.data().as_edge())
            .and_then(|d| d.pcurve_on(transposed))
            .cloned()
        else {
            ogeom_bail!(Construction, "a leg's edge has no image on its chart");
        };
        let image = |model: &Model, id| -> OgeomResult<PlanarCurve> {
            let Some(curve) = model.geometry().pcurve(id) else {
                ogeom_bail!(Dangling, "a leg's edge image is not in this model");
            };
            curve.transformed(&mirror, tol)
        };
        match repr {
            ogeom_topo::EdgeRepr::PCurve {
                curve,
                location,
                range,
                ..
            } => {
                let mirrored = image(model, curve)?;
                ogeom_algo::attach_pcurve(model, &edge, mirrored, surface, location, range)?;
            }
            ogeom_topo::EdgeRepr::Seam {
                forward,
                reversed,
                location,
                range,
                ..
            } => {
                let (f, r) = (image(model, forward)?, image(model, reversed)?);
                ogeom_algo::attach_seam(model, &edge, r, f, surface, location, range)?;
            }
            _ => ogeom_bail!(Construction, "a leg's edge image is not a pcurve"),
        }
    }
    let mut wires = Vec::new();
    for wire in explore(model, leg, Filter::OfType(ShapeType::Wire))? {
        let edges = model.ordered_children_of(&wire.reversed())?;
        wires.push(ogeom_algo::make_wire(model, &edges, tol)?.shape);
    }
    Ok(ogeom_algo::make_face_on(model, surface, &wires, tol)?.shape)
}

/// The closed rail's chart image on its host, and how far the host's point
/// under it strays from the rail at the same parameter.
///
/// The image is fitted through the feet of the rail's own points, dense
/// between the stations, at the rail's own parameters: the march's chart
/// points sit on the stations, while the rail is the band's border fitted
/// through them, and an image fitted through the stations wanders off the
/// rail between them by up to the band's fit. The first foot is the
/// rail's start, its vertex, and the fit holds both ends, so the image
/// starts and ends on the vertex's foot (the end one `winding` over). The
/// chart tolerance is the 3D aim over the chart's steepest stretch, and the
/// deviation is measured in space between the samples.
#[allow(clippy::too_many_arguments, reason = "one fit, all its data")]
fn rail_image(
    model: &Model,
    host: &SurfaceGeometry,
    rail: &Shape,
    u_params: &[f64],
    start: Point2,
    winding: f64,
    fit_target: f64,
    tol: Tolerances,
) -> OgeomResult<(PlanarCurve, f64)> {
    use ogeom_geom::{Curve2d as _, Surface as _};
    // Samples per stride between stations.
    const PER_STRIDE: usize = 4;
    let (curve, _) = crate::support::edge_curve(model, rail, tol)?;
    let last = u_params.len() - 1;
    let mut params = Vec::with_capacity(last * PER_STRIDE + 1);
    for w in u_params.windows(2) {
        for k in 0..PER_STRIDE {
            #[allow(clippy::cast_precision_loss)]
            let s = k as f64 / PER_STRIDE as f64;
            params.push(w[0] + (w[1] - w[0]) * s);
        }
    }
    params.push(u_params[last]);
    let mut chart = Vec::with_capacity(params.len());
    let mut prev = start;
    let mut steepest: f64 = 0.0;
    for &t in &params[..params.len() - 1] {
        let uv = chart_of(host, curve.point_at(t, tol)?, Some(prev), tol)?;
        let (du, dv) = host.d1_at(uv.x, uv.y, tol)?;
        steepest = steepest.max(du.magnitude()).max(dv.magnitude());
        chart.push(uv);
        prev = uv;
    }
    chart.push(Point2::new(chart[0].x + winding, chart[0].y));
    let aim = tol.confusion() * 10.0;
    let chart_target = if steepest > 0.0 { aim / steepest } else { aim };
    let fitted = ogeom_geom::fit::fit_points_2d_at_closed(&params, &chart, 3, chart_target, tol)?;
    if !fitted.met && fitted.error * steepest > fit_target {
        // A rail passing a sphere's pole closer than one stride between its
        // stations turns half the chart round within that stride, a turn no
        // fit through the stations' samples follows.
        if let SurfaceGeometry::Sphere(sphere) = host {
            let sphere = sphere.sphere();
            let axis = sphere.frame().z().vector() * sphere.radius();
            let centre = sphere.frame().origin();
            let mut nearest = f64::INFINITY;
            for &t in &params {
                let p = curve.point_at(t, tol)?;
                nearest = nearest.min(p.distance(centre + axis).min(p.distance(centre - axis)));
            }
            let mut stride: f64 = 0.0;
            for w in u_params.windows(2) {
                stride = stride.max(
                    curve
                        .point_at(w[0], tol)?
                        .distance(curve.point_at(w[1], tol)?),
                );
            }
            if nearest < stride {
                ogeom_bail!(
                    NotDone,
                    "the blend's rail passes the sphere's pole {nearest} away, within a \
                     stride of the march, where its chart turns faster than the \
                     stations follow; see docs/CAPABILITIES.md, fillet.edge-blends"
                );
            }
        }
        ogeom_bail!(
            NotDone,
            "a rail's chart image reached {} against a target of {chart_target}",
            fitted.error
        );
    }
    let image = PlanarCurve::from(fitted.curve);
    let mut deviation: f64 = 0.0;
    for w in params.windows(2) {
        for t in [w[0], f64::midpoint(w[0], w[1])] {
            let uv = image.point_at(t, tol)?;
            let on = host.point_at(uv.x, uv.y, tol)?;
            deviation = deviation.max(on.distance(curve.point_at(t, tol)?));
        }
    }
    Ok((image, deviation))
}

/// A leg holding a pole: the band from the loop that winds the period to
/// the pole on the other loop's side, with the other loop cut from it as a
/// hole.
///
/// The seam from the winding loop to the pole is a meridian, and one
/// through the hole would cross it. When the winding loop is the rail
/// (`split_rail`), the rail is split on the column farthest from the hole
/// and the seam leaves from there; the pieces come back for the band to
/// walk too. Otherwise the seam leaves from the loop's own vertex.
#[allow(clippy::too_many_lines, reason = "one leg, assembled end to end")]
fn pole_leg(
    model: &mut Model,
    host: &SurfaceGeometry,
    wound: (&Shape, PlanarCurve, (f64, f64)),
    wound_chart: &[Point2],
    contractible: (&Shape, PlanarCurve, (f64, f64), &[Point2]),
    split_rail: bool,
    tol: Tolerances,
) -> OgeomResult<(Shape, RailPieces)> {
    use ogeom_geom::{Curve2d as _, Surface as _};
    if !matches!(host, SurfaceGeometry::Sphere(_)) {
        ogeom_bail!(
            Construction,
            "the blend's rail winds round its host on one side and its edge \
             does not, and this host has no pole to close the leg on; a ball \
             too big for the wall beside the edge walks such a rail"
        );
    }
    let (wound_edge, wound_pcurve, wound_range) = wound;
    let (hole_edge, hole_pcurve, hole_range, hole_chart) = contractible;
    let start = wound_pcurve.point_at(wound_range.0, tol)?;
    let end = wound_pcurve.point_at(wound_range.1, tol)?;
    if end.x < start.x {
        ogeom_bail!(
            Construction,
            "the seat winds against its host's chart; reversing the \
             guide is still owed; see docs/CAPABILITIES.md, fillet.edge-blends"
        );
    }
    let mean = |chart: &[Point2]| {
        #[allow(clippy::cast_precision_loss)]
        let n = chart.len() as f64;
        chart.iter().map(|p| p.y).sum::<f64>() / n
    };
    // The pole on the hole's side of the winding loop.
    let ((u0, u1), (v0, v1)) = host.domain();
    let period = u1 - u0;
    let above = mean(hole_chart) > mean(wound_chart);
    let row = if above { v1 } else { v0 };
    let (lo, hi) = column_span(hole_chart);
    let split = if split_rail && hi - lo < period {
        // The crossing of the column half a turn from the hole's middle,
        // the one nearest the pole: the meridian from there up to the
        // pole meets neither the hole nor the rail again.
        let free = f64::midpoint(lo, hi) + period / 2.0;
        let column = start.x + (free - start.x).rem_euclid(period);
        rail_crossing(&wound_pcurve, wound_range, column, row, tol)?
    } else {
        None
    };
    let Some(split) = split else {
        let pole = ogeom_algo::make_vertex(model, host.point_at(start.x, row, tol)?).shape;
        let mut data = ogeom_topo::EdgeData::new_in(tol);
        data.degenerate = true;
        let pole_edge = model.add_edge(data, &[pole.clone(), pole])?;
        let pole_pcurve: PlanarCurve = ogeom_geom::Line2d::over(
            ogeom_math::Axis2::new(Point2::new(start.x, row), ogeom_math::Direction2::X),
            0.0,
            period,
        )?
        .into();
        let band = ogeom_algo::make_band_between(
            model,
            host,
            [(wound_edge, wound_pcurve), (&pole_edge, pole_pcurve)],
            tol,
        )?;
        let Some(surface_id) = model
            .node(&band)
            .and_then(|n| n.data().as_face())
            .map(|d| d.surface)
        else {
            ogeom_bail!(Construction, "the pole band holds no face data");
        };
        let outer = model.children_of(&band)?[0].clone();
        let hole_wire = pole_hole(
            model,
            surface_id,
            (hole_edge, hole_pcurve, hole_range, hole_chart),
            start.x,
            period,
            tol,
        )?;
        let face = ogeom_algo::make_face_on(model, surface_id, &[outer, hole_wire], tol)?.shape;
        return Ok((face, None));
    };

    // The rail in two pieces meeting on the free column.
    if wound_edge.orientation() == Orientation::Reversed {
        ogeom_bail!(Construction, "a pole leg's rail is walked backwards");
    }
    let (curve, _) = edge_curve(model, wound_edge, tol)?;
    let Some((vertex, _)) = ogeom_algo::edge_vertices(model, wound_edge)? else {
        ogeom_bail!(Construction, "a pole leg's rail has no vertex");
    };
    let foot = wound_pcurve.point_at(split, tol)?;
    let column = foot.x;
    let at = curve.point_at(split, tol)?;
    let cut = ogeom_algo::make_vertex(model, at).shape;
    let first = ogeom_algo::make_edge_between(
        model,
        curve.clone(),
        (wound_range.0, split),
        &vertex,
        &cut,
        tol,
    )?
    .shape;
    let second =
        ogeom_algo::make_edge_between(model, curve, (split, wound_range.1), &cut, &vertex, tol)?
            .shape;
    let rail_tolerance = model.tolerance_of(wound_edge)?;
    if let Some(widened) = rail_tolerance {
        for piece in [&first, &second] {
            model.widen(piece, widened)?;
        }
    }
    // The cut stands where the rail's image puts it on the host, within
    // the rail's own tolerance.
    let miss = host.point_at(column, foot.y, tol)?.distance(at);
    let hold = rail_tolerance
        .map_or(0.0, ogeom_core::Tolerance::get)
        .max(miss);
    if hold > tol.confusion() {
        model.widen(&cut, ogeom_core::Tolerance::new_in(hold, tol)?)?;
    }

    // The rail's image runs from the column a period round: the second
    // piece from the column to the rail's start a period on, the first
    // from there to the column a period on.
    let surface_id = model.geometry_mut().add_surface(host.clone());
    let over = ogeom_math::Transform2::translation(ogeom_math::Vector2::new(period, 0.0));
    ogeom_algo::attach_pcurve(
        model,
        &second,
        wound_pcurve.clone(),
        surface_id,
        ogeom_topo::Location::identity(),
        (split, wound_range.1),
    )?;
    ogeom_algo::attach_pcurve(
        model,
        &first,
        wound_pcurve.transformed(&over, tol)?,
        surface_id,
        ogeom_topo::Location::identity(),
        (wound_range.0, split),
    )?;

    // The seam: the meridian on the column, run up the chart, met on the
    // column a period on going up and on the column itself coming down.
    let pole = ogeom_algo::make_vertex(model, host.point_at(column, row, tol)?).shape;
    let Some(meridian) = ogeom_algo::surface_iso_u_curve(host, column, tol) else {
        ogeom_bail!(Construction, "the pole leg's host has no meridian");
    };
    let (rows, from, to) = if above {
        ((foot.y, row), &cut, &pole)
    } else {
        ((row, foot.y), &pole, &cut)
    };
    let seam = ogeom_algo::make_edge_between(model, meridian, rows, from, to, tol)?.shape;
    let upright = |u: f64| -> OgeomResult<PlanarCurve> {
        Ok(ogeom_geom::Line2d::over(
            ogeom_math::Axis2::new(Point2::new(u, 0.0), ogeom_math::Direction2::Y),
            rows.0,
            rows.1,
        )?
        .into())
    };
    ogeom_algo::attach_seam(
        model,
        &seam,
        upright(column + period)?,
        upright(column)?,
        surface_id,
        ogeom_topo::Location::identity(),
        rows,
    )?;
    ogeom_algo::state_pcurve_gaps_of(model, std::slice::from_ref(&seam), tol)?;

    // The pole, its image the pole's row from the column a period round.
    let mut data = ogeom_topo::EdgeData::new_in(tol);
    data.degenerate = true;
    let pole_edge = model.add_edge(data, &[pole.clone(), pole])?;
    let pole_pcurve: PlanarCurve = ogeom_geom::Line2d::over(
        ogeom_math::Axis2::new(Point2::new(column, row), ogeom_math::Direction2::X),
        0.0,
        period,
    )?
    .into();
    ogeom_algo::attach_pcurve(
        model,
        &pole_edge,
        pole_pcurve,
        surface_id,
        ogeom_topo::Location::identity(),
        (0.0, period),
    )?;

    // Anticlockwise in the chart: the lower loop forward, up the far
    // column, the upper loop back, down the near column.
    let walk = if above {
        vec![
            second.clone(),
            first.clone(),
            seam.clone(),
            pole_edge.reversed(),
            seam.reversed(),
        ]
    } else {
        vec![
            pole_edge,
            seam.clone(),
            first.reversed(),
            second.reversed(),
            seam.reversed(),
        ]
    };
    let outer = ogeom_algo::make_wire(model, &walk, tol)?.shape;
    let hole_wire = pole_hole(
        model,
        surface_id,
        (hole_edge, hole_pcurve, hole_range, hole_chart),
        column,
        period,
        tol,
    )?;
    let face = ogeom_algo::make_face_on(model, surface_id, &[outer, hole_wire], tol)?.shape;
    Ok((
        face,
        Some(vec![
            (first, (wound_range.0, split)),
            (second, (split, wound_range.1)),
        ]),
    ))
}

/// The least and greatest column a chart polyline reaches.
fn column_span(chart: &[Point2]) -> (f64, f64) {
    chart
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), p| {
            (lo.min(p.x), hi.max(p.x))
        })
}

/// The parameter where a winding rail's image crosses `column`, of the
/// crossings the one nearest `row`; `None` when that is the rail's own
/// start, where its vertex already stands.
fn rail_crossing(
    image: &PlanarCurve,
    range: (f64, f64),
    column: f64,
    row: f64,
    tol: Tolerances,
) -> OgeomResult<Option<f64>> {
    use ogeom_geom::Curve2d as _;
    const SAMPLES: u32 = 512;
    let at = |t: f64| image.point_at(t, tol);
    let mut best: Option<(f64, f64, f64)> = None;
    let mut prev = (range.0, at(range.0)?);
    for k in 1..=SAMPLES {
        let t = range.0 + (range.1 - range.0) * f64::from(k) / f64::from(SAMPLES);
        let p = at(t)?;
        if (prev.1.x - column) * (p.x - column) <= 0.0 {
            let v = f64::midpoint(prev.1.y, p.y);
            if best.is_none_or(|(_, _, seen)| (row - v).abs() < (row - seen).abs()) {
                best = Some((prev.0, t, v));
            }
        }
        prev = (t, p);
    }
    let Some((mut a, mut b, _)) = best else {
        ogeom_bail!(
            Construction,
            "a pole leg's rail does not cross the column clear of its hole"
        );
    };
    let below = at(a)?.x < column;
    for _ in 0..64 {
        let m = f64::midpoint(a, b);
        if (at(m)?.x < column) == below {
            a = m;
        } else {
            b = m;
        }
    }
    let split = f64::midpoint(a, b);
    let near_end = (range.1 - range.0) * 1e-9;
    Ok((split - range.0 > near_end && range.1 - split > near_end).then_some(split))
}

/// The hole of a pole leg as a wire on `surface_id`: its image moved by
/// whole periods into the band's turn from `column`, walked clockwise.
fn pole_hole(
    model: &mut Model,
    surface_id: ogeom_topo::SurfaceId,
    hole: (&Shape, PlanarCurve, (f64, f64), &[Point2]),
    column: f64,
    period: f64,
    tol: Tolerances,
) -> OgeomResult<Shape> {
    let (edge, image, range, chart) = hole;
    let (lo, hi) = column_span(chart);
    let turns = ((column + period / 2.0 - f64::midpoint(lo, hi)) / period).round();
    let image = if turns == 0.0 {
        image
    } else {
        image.transformed(
            &ogeom_math::Transform2::translation(ogeom_math::Vector2::new(turns * period, 0.0)),
            tol,
        )?
    };
    ogeom_algo::attach_pcurve(
        model,
        edge,
        image,
        surface_id,
        ogeom_topo::Location::identity(),
        range,
    )?;
    // The band turns anticlockwise in the chart; the hole turns the other
    // way.
    let turned = if chart_area(chart) > 0.0 {
        edge.reversed()
    } else {
        edge.clone()
    };
    Ok(ogeom_algo::make_wire(model, &[turned], tol)?.shape)
}
