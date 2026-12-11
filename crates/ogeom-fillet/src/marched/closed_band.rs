//! The closed seat's wedge and the band fitted round its loop of stations.

use super::*;

/// The closed seat's wedge: a marched band all the way round its loop of
/// stations, one leg on each host between the crease (`guide` over
/// `guide_range`, a loop) and the touch rail, applied to the solid. `edge`
/// is the edge the crease runs along, where the solid has one.
#[allow(clippy::too_many_arguments, reason = "one construction, all its data")]
#[allow(clippy::too_many_lines, reason = "one wedge, assembled end to end")]
pub(crate) fn closed_band_wedge(
    model: &mut Model,
    solid: &Shape,
    edge: Option<&Shape>,
    mut blend: crate::march::MarchedBlend,
    guide: &Curve,
    guide_range: (f64, f64),
    loops: bool,
    hosts: [(&SurfaceGeometry, f64); 2],
    ball: Ball<'_>,
    convex: bool,
    aside: crate::support::Aside<'_>,
    tol: Tolerances,
) -> OgeomResult<Built> {
    use ogeom_geom::Surface as _;
    let [(first, sign_first), (second, sign_second)] = hosts;
    // The band wants every winding rail to run its period forward; when the
    // march went the other way round, the whole loop reverses.
    owned_once(&mut blend, tol);
    {
        let winding = |on: &[(f64, f64)], surface: &SurfaceGeometry| -> f64 {
            let Some(period) = period_of(surface) else {
                return 0.0;
            };
            // Unwrapped: the walker clamps parameters into the window, and a
            // wrapped sequence reads as no winding at all.
            let mut last = on[0].0;
            let mut total = 0.0;
            for &(u, _) in &on[1..] {
                let mut step = u - last;
                while step > period / 2.0 {
                    step -= period;
                }
                while step < -period / 2.0 {
                    step += period;
                }
                total += step;
                last = u;
            }
            // The loop's closing step back to the start.
            let mut close = on[0].0 - last;
            while close > period / 2.0 {
                close -= period;
            }
            while close < -period / 2.0 {
                close += period;
            }
            ((total + close) / period).round()
        };
        let (w1, w2) = (
            winding(&blend.on_first, first),
            winding(&blend.on_second, second),
        );
        if w1 * w2 < 0.0 {
            ogeom_bail!(
                Construction,
                "the seat winds its two hosts in opposite senses; that \
                 configuration is still owed; see docs/CAPABILITIES.md, \
                 fillet.edge-blends"
            );
        }
        if w1 < 0.0 || w2 < 0.0 {
            blend.spine.reverse();
            blend.touch_first.reverse();
            blend.touch_second.reverse();
            blend.on_first.reverse();
            blend.on_second.reverse();
            blend.along.reverse();
        }

        // A winding leg closes as a band, and the band's connector joins the
        // ring *starts*. Anchor the march so station zero stands on the
        // guide's own start column: the connector then runs (nearly) up the
        // iso between the rings, where it cannot cross either of them; a
        // connector thrown diagonally across the band does, and the
        // arrangement downstream cannot hold strands that cross mid-span.
        // A patch closed round `v` alone (a fitted band, not periodic) is
        // anchored first, on its own `v` column: its leg's chart then runs
        // the patch's domain and no further, where the boolean finds what
        // lies on it. A periodic host reads any column alike.
        let closed_v = |host: &SurfaceGeometry| {
            matches!(host, SurfaceGeometry::BSpline(_))
                && period_of(host).is_none()
                && period_v_of(host).is_some()
        };
        let anchor_host = if closed_v(first) {
            Some((&first, &blend.on_first, true))
        } else if closed_v(second) {
            Some((&second, &blend.on_second, true))
        } else if w1.abs() > 0.5 {
            Some((&first, &blend.on_first, false))
        } else if w2.abs() > 0.5 {
            Some((&second, &blend.on_second, false))
        } else {
            None
        };
        if let Some((host, on, in_v)) = anchor_host
            && let Some(period) = if in_v {
                period_v_of(host)
            } else {
                period_of(host)
            }
        {
            let column = |uv: (f64, f64)| if in_v { uv.1 } else { uv.0 };
            let apex = chart_of(host, guide.point_at(guide_range.0, tol)?, None, tol)?;
            let apex_u = if in_v { apex.y } else { apex.x };
            let circular = |u: f64| -> f64 {
                let d = (u - apex_u).rem_euclid(period);
                d.min(period - d)
            };
            let mut k = 0;
            for (i, &uv) in on.iter().enumerate() {
                if circular(column(uv)) < circular(column(on[k])) {
                    k = i;
                }
            }
            blend.spine.rotate_left(k);
            blend.touch_first.rotate_left(k);
            blend.touch_second.rotate_left(k);
            blend.on_first.rotate_left(k);
            blend.on_second.rotate_left(k);
            blend.along.rotate_left(k);
            // The nearest station stands a fraction of a stride off the
            // column; where the column is the host's own seam (a rim the
            // boolean opened at the sphere's meridian) that fraction is a
            // sliver between the rail's start and its seam crossing, which
            // no arrangement holds. Station zero is re-solved exactly on
            // the column, bracketed by its two neighbours.
            let host_is_first = core::ptr::eq(host, &first);
            let u_of = |x: &[f64; 5]| match (host_is_first, in_v) {
                (true, false) => x[0],
                (true, true) => x[1],
                (false, false) => x[2],
                (false, true) => x[3],
            };
            let signed = |u: f64| -> f64 {
                let d = (u - apex_u).rem_euclid(period);
                if d <= period / 2.0 { d } else { d - period }
            };
            let n = blend.len();
            let (lo, hi) = guide_range;
            let span = hi - lo;
            let w0 = blend.along[0];
            let unwrap = |w: f64| -> f64 {
                if !loops {
                    return w;
                }
                let mut w = w;
                while w - w0 > span / 2.0 {
                    w -= span;
                }
                while w0 - w > span / 2.0 {
                    w += span;
                }
                w
            };
            let fold = |w: f64| -> f64 {
                if loops {
                    lo + (w - lo).rem_euclid(span)
                } else {
                    w
                }
            };
            let near = [
                blend.on_first[0].0,
                blend.on_first[0].1,
                blend.on_second[0].0,
                blend.on_second[0].1,
            ];
            let station_at = |w: f64| -> Option<([f64; 5], f64)> {
                let x = match ball {
                    Ball::Ruled(station, _) => station(fold(w), near)?,
                    _ => crate::march::seat_section(
                        first,
                        second,
                        ball.at(fold(w)).ok()?,
                        guide,
                        blend.sides,
                        fold(w),
                        near,
                        tol,
                    )
                    .ok()?,
                };
                Some((x, signed(u_of(&x))))
            };
            let mut bracket = (unwrap(blend.along[n - 1]), unwrap(blend.along[1]));
            if let (Some((_, fa)), Some((_, fb))) = (station_at(bracket.0), station_at(bracket.1))
                && fa * fb < 0.0
            {
                let (mut fa, mut solved) = (fa, None);
                for _ in 0..60 {
                    let mid = f64::midpoint(bracket.0, bracket.1);
                    let Some((x, fm)) = station_at(mid) else {
                        break;
                    };
                    if fm.abs() <= tol.parametric() || bracket.1 - bracket.0 <= tol.parametric() {
                        solved = Some((x, mid));
                        break;
                    }
                    if fa * fm < 0.0 {
                        bracket.1 = mid;
                    } else {
                        bracket.0 = mid;
                        fa = fm;
                    }
                }
                if let Some((x, w)) = solved
                    && let (Ok(p1), Ok(p2), Ok((du, dv))) = (
                        first.point_at(x[0], x[1], tol),
                        second.point_at(x[2], x[3], tol),
                        first.d1_at(x[0], x[1], tol),
                    )
                    && let Some(centre) = match ball {
                        Ball::Ruled(..) => Some(p1.midpoint(p2)),
                        _ => ball.at(fold(w)).ok().map(|radius| {
                            let n1 = du.cross(dv);
                            p1 + n1 / n1.magnitude() * (f64::from(blend.sides.first) * radius)
                        }),
                    }
                {
                    blend.spine[0] = centre;
                    blend.touch_first[0] = p1;
                    blend.touch_second[0] = p2;
                    blend.on_first[0] = (x[0], x[1]);
                    blend.on_second[0] = (x[2], x[3]);
                    blend.along[0] = fold(w);
                }
            }
            // The march's closing step may be far shorter than its stride;
            // rotated into the loop's interior, that cramped pair would put
            // two grid columns nearly on top of each other and poison the
            // fits' parameterization. One sweep drops any station standing
            // within a fraction of the loop's median stride of its
            // predecessor.
            let mut steps: Vec<f64> = blend
                .spine
                .windows(2)
                .map(|w| w[0].distance(w[1]))
                .collect();
            steps.sort_by(|a, b| a.partial_cmp(b).unwrap_or(core::cmp::Ordering::Equal));
            let cramped = steps.get(steps.len() / 2).copied().unwrap_or(0.0) * 0.25;
            let mut i = 1;
            while i < blend.len() {
                if blend.spine[i].distance(blend.spine[i - 1]) <= cramped && blend.len() > 8 {
                    blend.spine.remove(i);
                    blend.touch_first.remove(i);
                    blend.touch_second.remove(i);
                    blend.on_first.remove(i);
                    blend.on_second.remove(i);
                    blend.along.remove(i);
                } else {
                    i += 1;
                }
            }
        }
    }

    // A convex corner's wedge is material removed; a concave notch's is
    // material added.
    let additive = !convex;

    let fit_target = band_fit_target(tol);

    // The blend surface: each station's exact ball arc, the loop of stations
    // fitted *closed*: the join is C1 wherever the seam lands, so anchoring
    // the seam column costs nothing.
    let (fitted, rows) = match ball {
        Ball::Ruled(_, Chord::Conic(weight)) => {
            let sections = conic_sections(&blend, [first, second], guide, weight, tol)?;
            fit_closed_conic(&sections, fit_target, tol)?
        }
        _ => fit_held_to_seats(&blend, ball.constant(), fit_target, tol)?,
    };
    if !fitted.met {
        ogeom_bail!(
            NotDone,
            "the blend surface reached {} against a target of {fit_target}",
            fitted.error
        );
    }
    let surface = fitted.curve;

    // The loop's own parameters, recomputed the way the fit computes them
    // (averaged centripetal), so the rail pcurves fitted at them are
    // same-parameter with the surface's borders.
    let u_params = averaged_chordal(&rows);

    let (u_knots, v_knots) = (surface.u_knots().clone(), surface.v_knots().clone());
    let (k_count, l_count, net) = {
        let grid = surface.grid();
        let net: Vec<Point> = grid.points().iter().map(|w| (*w).point()).collect();
        (grid.u_count(), grid.v_count(), net)
    };
    let point_at = |i: usize, j: usize| -> Point { net[i * l_count + j] };
    let blend_geo: SurfaceGeometry = surface.into();
    let (u_dom, v_dom) = blend_geo.domain();
    let blend_id = model.geometry_mut().add_surface(blend_geo.clone());

    // Rails and seam straight off the control net, exactly as a skin's:
    // the rails are the station loops at the arc's two ends, the seam the
    // station-zero column across the arc.
    let border = |i: usize| -> OgeomResult<Curve> {
        let control: Vec<Point> = (0..l_count).map(|j| point_at(i, j)).collect();
        Ok(Curve::BSpline(ogeom_geom::BSplineCurve::new(
            v_knots.clone(),
            control,
            tol,
        )?))
    };
    let seam_curve = {
        let control: Vec<Point> = (0..k_count).map(|i| point_at(i, 0)).collect();
        Curve::BSpline(ogeom_geom::BSplineCurve::new(u_knots, control, tol)?)
    };
    let rail_first = ogeom_algo::make_edge(model, border(0)?, v_dom, tol)?.shape;
    let rail_second = ogeom_algo::make_edge(model, border(k_count - 1)?, v_dom, tol)?.shape;
    // The rails carry the fit's honest slop: every downstream filter that
    // compares them against exact geometry (the melt's crossing paver above
    // all) widens by an edge's recorded tolerance, not by wishful thinking.
    for rail in [&rail_first, &rail_second] {
        widen_edge(model, rail, fit_target)?;
    }
    let anchor0 = ogeom_algo::edge_vertices(model, &rail_first)?
        .map(|(a, _)| a)
        .ok_or_else(|| ogeom_core::ogeom_err!(Construction, "a rail has no vertex"))?;
    let anchor1 = ogeom_algo::edge_vertices(model, &rail_second)?
        .map(|(a, _)| a)
        .ok_or_else(|| ogeom_core::ogeom_err!(Construction, "a rail has no vertex"))?;
    let seam =
        ogeom_algo::make_edge_between(model, seam_curve, u_dom, &anchor0, &anchor1, tol)?.shape;

    let row_line = |v: f64| -> OgeomResult<PlanarCurve> {
        Ok(ogeom_geom::Line2d::over(
            ogeom_math::Axis2::new(Point2::new(0.0, v), ogeom_math::Direction2::X),
            u_dom.0 - 1.0,
            u_dom.1 + 1.0,
        )?
        .into())
    };
    let column_line = |u: f64| -> OgeomResult<PlanarCurve> {
        Ok(ogeom_geom::Line2d::over(
            ogeom_math::Axis2::new(Point2::new(u, 0.0), ogeom_math::Direction2::Y),
            v_dom.0 - 1.0,
            v_dom.1 + 1.0,
        )?
        .into())
    };
    ogeom_algo::attach_pcurve(
        model,
        &rail_first,
        column_line(u_dom.0)?,
        blend_id,
        ogeom_topo::Location::identity(),
        v_dom,
    )?;
    ogeom_algo::attach_pcurve(
        model,
        &rail_second,
        column_line(u_dom.1)?,
        blend_id,
        ogeom_topo::Location::identity(),
        v_dom,
    )?;
    ogeom_algo::attach_seam(
        model,
        &seam,
        row_line(v_dom.0)?,
        row_line(v_dom.1)?,
        blend_id,
        ogeom_topo::Location::identity(),
        u_dom,
    )?;
    // The legs: one per host, the exact host surface bounded by the fitted
    // rail and a fresh ring on the edge's own curve. A rail whose image on
    // a sphere the fit refuses is taken on the same sphere charted with its
    // pole turned away from the seat, the solid's faces on it rebuilt on
    // that chart for the boolean to melt the leg with (a caller collecting
    // the wedges melts them against the rebuilt solid it is handed back);
    // where the solid cannot be, the refusal stands.
    let mut solid = solid.clone();
    let mut turned_history: Option<ogeom_algo::History> = None;
    let mut legs = Vec::with_capacity(2);
    for (host, on_host, touches, rail) in [
        (first, &blend.on_first, &blend.touch_first, &rail_first),
        (second, &blend.on_second, &blend.touch_second, &rail_second),
    ] {
        let leg = host_leg(
            model,
            host,
            on_host,
            &u_params,
            rail,
            guide,
            guide_range,
            fit_target,
            tol,
        )?;
        let refused = match leg {
            Ok(leg) => {
                legs.push(leg);
                continue;
            }
            Err(refused) => refused,
        };
        let mut seat = touches.clone();
        for k in 0..=GUIDE_SAMPLES {
            let t = guide_range.0
                + (guide_range.1 - guide_range.0) * f64::from(k) / f64::from(GUIDE_SAMPLES);
            seat.push(guide.point_at(t, tol)?);
        }
        let Ok(Some(turned)) =
            crate::turned_pole::turned_from_pole(model, &solid, host, &seat, tol)
        else {
            return Err(refused);
        };
        let mut on_turned = Vec::with_capacity(on_host.len());
        for &(u, v) in on_host.iter() {
            let uv = chart_of(&turned.host, host.point_at(u, v, tol)?, None, tol)?;
            on_turned.push((uv.x, uv.y));
        }
        let Ok(leg) = host_leg(
            model,
            &turned.host,
            &on_turned,
            &u_params,
            rail,
            guide,
            guide_range,
            fit_target,
            tol,
        )?
        else {
            return Err(refused);
        };
        legs.push(leg);
        solid = turned.solid;
        turned_history = Some(match turned_history {
            Some(earlier) => earlier.then(&turned.history),
            None => turned.history,
        });
    }
    let [(leg_first, pieces_first), (leg_second, pieces_second)]: [(Shape, RailPieces); 2] = legs
        .try_into()
        .map_err(|_| ogeom_core::ogeom_err!(Construction, "a blend of other than two legs"))?;
    // A leg that split its rail hands back the pieces, which the band walks
    // in the rail's place on the rail's own column.
    let mut rail_walk =
        |rail: &Shape, pieces: RailPieces, column: f64| -> OgeomResult<Vec<Shape>> {
            let Some(pieces) = pieces else {
                return Ok(vec![rail.clone()]);
            };
            let mut walked = Vec::with_capacity(pieces.len());
            for (piece, range) in pieces {
                ogeom_algo::attach_pcurve(
                    model,
                    &piece,
                    column_line(column)?,
                    blend_id,
                    ogeom_topo::Location::identity(),
                    range,
                )?;
                walked.push(piece);
            }
            Ok(walked)
        };
    let walked_first = rail_walk(&rail_first, pieces_first, u_dom.0)?;
    let walked_second = rail_walk(&rail_second, pieces_second, u_dom.1)?;
    let blend_face = {
        let wire = ogeom_algo::make_wire(
            model,
            &[
                vec![seam.clone()],
                walked_second,
                vec![seam.reversed()],
                walked_first.iter().rev().map(Shape::reversed).collect(),
            ]
            .concat(),
            tol,
        )?
        .shape;
        let face =
            ogeom_algo::make_face_on(model, blend_id, std::slice::from_ref(&wire), tol)?.shape;
        // The wedge's outward at the blend: towards the ball's centre
        // either way. Cutting, the wedge is the corner material outside
        // the ball; fusing, it is the fill between the ball and the
        // corner. Both lie on the far side of the blend from the ball.
        let mid_u = f64::midpoint(u_dom.0, u_dom.1);
        let mid_v = f64::midpoint(v_dom.0, v_dom.1);
        let p = blend_geo.point_at(mid_u, mid_v, tol)?;
        let (du, dv) = blend_geo.d1_at(mid_u, mid_v, tol)?;
        // A bevel's wedge lies between it and the crease: its outward
        // points away from the crease, as a ball's centre lies.
        let reference = match ball {
            Ball::Ruled(..) => {
                let nearest = blend
                    .spine
                    .iter()
                    .enumerate()
                    .min_by(|a, b| a.1.distance(p).total_cmp(&b.1.distance(p)))
                    .map_or(0, |(i, _)| i);
                let crease = guide.point_at(blend.along[nearest], tol)?;
                p + (p - crease)
            }
            _ => touching_ball(&blend.spine, p),
        };
        let towards_centre = (reference - p).dot(du.cross(dv)) > 0.0;
        if towards_centre {
            face
        } else {
            face.reversed()
        }
    };

    // Legs coincide with the solid's own faces: aligned when subtracting,
    // opposed when fusing, which is what the melt needs either way.
    let orient = |face: Shape, host_sign: f64| -> Shape {
        let aligned = if additive { -host_sign } else { host_sign };
        if aligned > 0.0 { face } else { face.reversed() }
    };
    let faces = [
        orient(leg_first, sign_first),
        orient(leg_second, sign_second),
        blend_face,
    ];
    let fitted_host = matches!(first, SurfaceGeometry::BSpline(_))
        || matches!(second, SurfaceGeometry::BSpline(_));
    let applied =
        match crate::support::finish_wedge(model, &solid, edge, &faces, additive, aside, tol) {
            Err(e) if fitted_host => ogeom_bail!(
                NotDone,
                "the blend marched and its wedge was built, but the melt against a \
             fitted host is beyond what the boolean resolves ({e}); see \
             docs/CAPABILITIES.md, fillet.edge-blends"
            ),
            other => other?,
        };
    Ok(match turned_history {
        Some(turned) => Built::new(applied.shape, turned.then(&applied.history)),
        None => applied,
    })
}

/// A closed march's stations with its loop owned once: a first station
/// handed back as the last dropped, and trailing stations that overshot
/// the start and re-trace the loop's opening arc dropped with it.
pub(crate) fn owned_once(blend: &mut crate::march::MarchedBlend, tol: Tolerances) {
    // A closed march may hand its first station back as its last; the loop
    // owns it once, and the grid closes itself.
    while blend.len() > 8
        && blend.spine[blend.len() - 1].distance(blend.spine[0]) <= tol.confusion() * 100.0
    {
        blend.spine.pop();
        blend.touch_first.pop();
        blend.touch_second.pop();
        blend.on_first.pop();
        blend.on_second.pop();
        blend.along.pop();
    }
    // A march may also overshoot its start before noticing closure, leaving
    // trailing stations that re-trace the loop's opening arc: the sequence
    // folds back on itself and no smooth fit can follow it. The overshoot
    // reads off the closing step: while it points *against* the march, the
    // last station is past the start and goes.
    while blend.len() > 8 {
        let last = blend.spine[blend.len() - 1];
        let prev = blend.spine[blend.len() - 2];
        if (blend.spine[0] - last).dot(last - prev) >= 0.0 {
            break;
        }
        blend.spine.pop();
        blend.touch_first.pop();
        blend.touch_second.pop();
        blend.on_first.pop();
        blend.on_second.pop();
        blend.along.pop();
    }
}

thread_local! {
    /// Whether closed bands are held to their seats ([`holding_to_seats`]).
    static HOLD: core::cell::Cell<bool> = const { core::cell::Cell::new(false) };
    /// Whether a closed band fitted at its target alone stood past its
    /// seats by more than a quarter of it ([`watching_strays`]).
    static STRAYED: core::cell::Cell<bool> = const { core::cell::Cell::new(false) };
}

/// `f` run with every closed band it fits held to its seats: a band whose
/// rail stands past its seat by more than a quarter of its target at a
/// station, the share each pass of an open band's fit is held to, fitted
/// again at a tenth of the target.
///
/// The band meets each seat tangent along a rail. Where the fit strays
/// past the seat, the band crosses it at a hair's angle, and between the
/// rail and the crossing lies a strip of seat whose width goes as the
/// square root of the stray's depth over the band's curvature against the
/// seat's: a stray well inside the target leaves a strip many times wider
/// than the target, which the tool boolean may not read on either side. A
/// fit held to the target alone can run past the seats by most of it
/// beside a loop's seam, where the closed fit is stiffest.
pub(crate) fn holding_to_seats<T>(f: impl FnOnce() -> T) -> T {
    struct Restore(bool);
    impl Drop for Restore {
        fn drop(&mut self) {
            HOLD.with(|hold| hold.set(self.0));
        }
    }
    let _restore = Restore(HOLD.with(|hold| hold.replace(true)));
    f()
}

/// `f` run, with whether any closed band it fitted at its target alone
/// stood past its seats by more than [`holding_to_seats`] allows.
pub(crate) fn watching_strays<T>(f: impl FnOnce() -> T) -> (T, bool) {
    struct Restore(bool);
    impl Drop for Restore {
        fn drop(&mut self) {
            STRAYED.with(|strayed| strayed.set(self.0));
        }
    }
    let restore = Restore(STRAYED.with(|strayed| strayed.replace(false)));
    let out = f();
    let strayed = STRAYED.with(core::cell::Cell::get);
    drop(restore);
    if strayed {
        STRAYED.with(|outer| outer.set(true));
    }
    (out, strayed)
}

/// [`fit_closed_band`] at `target`, held to its seats where
/// [`holding_to_seats`] asks.
fn fit_held_to_seats(
    blend: &crate::march::MarchedBlend,
    radius: Option<f64>,
    target: f64,
    tol: Tolerances,
) -> OgeomResult<(
    ogeom_geom::fit::Fitted<ogeom_geom::BSplineSurface>,
    Vec<Vec<Point>>,
)> {
    let first = fit_closed_band(blend, radius, target, tol)?;
    if !first.0.met {
        return Ok(first);
    }
    let strayed = past_seats(&first.0.curve, &first.1, blend, tol)?;
    if strayed <= target * 0.25 {
        return Ok(first);
    }
    if !HOLD.with(core::cell::Cell::get) {
        STRAYED.with(|flag| flag.set(true));
        return Ok(first);
    }
    let (mut held, rows) = fit_closed_band(blend, radius, target * 0.1, tol)?;
    if held.error > target || past_seats(&held.curve, &rows, blend, tol)? >= strayed {
        return Ok(first);
    }
    held.met = true;
    Ok((held, rows))
}

/// How far the closed band `surface`, fitted through the arcs `rows`, stands
/// past its seats at the stations: its rails' farthest step beyond each
/// station's touch point, along the ball's radius there.
fn past_seats(
    surface: &ogeom_geom::BSplineSurface,
    rows: &[Vec<Point>],
    blend: &crate::march::MarchedBlend,
    tol: Tolerances,
) -> OgeomResult<f64> {
    use ogeom_geom::Surface as _;
    let ((u0, u1), _) = surface.domain();
    let v_at = averaged_chordal(rows);
    let (Some(first), Some(last)) = (rows.first(), rows.last()) else {
        return Ok(0.0);
    };
    let mut worst = 0.0_f64;
    for (at, v) in v_at.iter().enumerate().take(blend.len()) {
        let centre = blend.spine[at];
        for (touch, u) in [(first[at], u0), (last[at], u1)] {
            let out = touch - centre;
            let reach = out.magnitude();
            if reach <= tol.confusion() {
                continue;
            }
            let p = surface.point_at(u, *v, tol)?;
            worst = worst.max((p - touch).dot(out) / reach);
        }
    }
    Ok(worst)
}

/// The closed band through each station's exact ball arc, fitted round
/// the loop of stations: `u` runs across each arc from the first support's
/// touch point to the second's, `v` round the loop, closed, at the
/// target `aim`. Back come the fit and the arcs' samples, one row across
/// per sample, each running round the loop with its first station
/// repeated at the end. A `radius` of `None` is a ball that varies, read
/// at each station off its own centre and touch.
pub(crate) fn fit_closed_band(
    blend: &crate::march::MarchedBlend,
    radius: Option<f64>,
    aim: f64,
    tol: Tolerances,
) -> OgeomResult<(
    ogeom_geom::fit::Fitted<ogeom_geom::BSplineSurface>,
    Vec<Vec<Point>>,
)> {
    let n = blend.len();
    let mut rows: Vec<Vec<Point>> = (0..ACROSS).map(|_| Vec::with_capacity(n + 1)).collect();
    for i in 0..=n {
        let at = i % n;
        let centre = blend.spine[at];
        let radius = radius.unwrap_or_else(|| blend.touch_first[at].distance(centre));
        let a = (blend.touch_first[at] - centre) / radius;
        let b = (blend.touch_second[at] - centre) / radius;
        let cross = a.cross(b);
        let m = cross.magnitude();
        if m <= tol.angular() {
            ogeom_bail!(
                Construction,
                "a blend section collapsed; the radius wedges rather than \
             seats at station {at}"
            );
        }
        let axis = cross / m;
        let sweep = a.dot(b).clamp(-1.0, 1.0).acos();
        for (k, row) in rows.iter_mut().enumerate() {
            #[allow(clippy::cast_precision_loss)]
            let theta = sweep * (k as f64) / ((ACROSS - 1) as f64);
            let dir = a * theta.cos() + axis.cross(a) * theta.sin();
            row.push(centre + dir * radius);
        }
    }
    // The closed direction is `v` by the fit's convention, so the grid goes
    // in station-major: one row per station arc, first repeated at the end.
    let loops: Vec<Vec<Point>> = (0..=n)
        .map(|i| (0..ACROSS).map(|k| rows[k][i]).collect())
        .collect();
    let fitted = ogeom_geom::fit::fit_surface_grid_closed_v_chordal(&loops, 3, aim, tol)?;
    Ok((fitted, rows))
}
