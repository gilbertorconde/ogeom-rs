//! The marched wedge's entry points: the fillet by a law, and the run-out guide.

use super::*;

/// [`marched_fillet_by`] at a constant radius, with the wedge set `aside`
/// unapplied, the solid as given handed back, where the solid stands as
/// given; a seat whose leg needs the solid rebuilt on a turned chart hands
/// that solid back.
pub(crate) fn marched_wedge(
    model: &mut Model,
    solid: &Shape,
    edge: &Shape,
    radius: f64,
    mates: Option<(usize, &[crate::fillet::Mate])>,
    aside: &core::cell::RefCell<Vec<crate::support::Wedge>>,
    tol: Tolerances,
) -> OgeomResult<Built> {
    marched_fillet_by(
        model,
        solid,
        edge,
        radius,
        None,
        None,
        mates,
        Some(aside),
        tol,
    )
}

/// Round an edge whose seat only the marching machinery can speak, the
/// ball's radius following `law` along the edge from its start. `mates`,
/// where given, are the request's edges by their ends, the edge's own at
/// `index`: a mate continuing the crease at an end stops the band flush
/// there.
pub(crate) fn marched_fillet_law(
    model: &mut Model,
    solid: &Shape,
    edge: &Shape,
    law: &Profile,
    span: Option<(f64, f64)>,
    mates: Option<(usize, &[crate::fillet::Mate])>,
    tol: Tolerances,
) -> OgeomResult<Built> {
    marched_fillet_by(
        model,
        solid,
        edge,
        law.largest(),
        Some(law),
        span,
        mates,
        None,
        tol,
    )
}

/// Round an edge whose seat only the marching machinery can speak (the
/// intersection curve of two analytic faces) with a constant radius, or
/// with `law` where one is given; `radius` is then the law's largest, the
/// scale every reach past the crease is taken at. `span`, where given, is
/// the window of `edge`'s own curve an open chain of arcs of that curve
/// covers, which the seat is rounded over in place of the edge's own.
#[allow(clippy::too_many_arguments, reason = "one seat's settings")]
#[allow(clippy::too_many_lines, reason = "one seat, read end to end")]
fn marched_fillet_by(
    model: &mut Model,
    solid: &Shape,
    edge: &Shape,
    radius: f64,
    law: Option<&Profile>,
    span: Option<(f64, f64)>,
    mates: Option<(usize, &[crate::fillet::Mate])>,
    aside: crate::support::Aside<'_>,
    tol: Tolerances,
) -> OgeomResult<Built> {
    let MarchedSeat {
        faces: [face_first, face_second],
        hosts: [(first, sign_first), (second, sign_second)],
        guide,
        guide_range,
        edge_range,
        closed,
        loops,
        march_guide,
    } = marched_seat_over(model, solid, edge, radius, span, tol)?;
    let held = HELD_TO_CREASE.with(core::cell::Cell::get) && !closed;
    let (guide, guide_range) =
        run_out_guide(guide, guide_range, closed, [&first, &second], radius, tol)?;
    let (guide, guide_range) = match &guide {
        Curve::BSpline(spline) if held => {
            let (lo, hi) = spline.domain();
            let pad = (edge_range.1 - edge_range.0) * 0.25;
            let window = ((edge_range.0 - pad).max(lo), (edge_range.1 + pad).min(hi));
            (Curve::BSpline(spline.segment(window, tol)?), window)
        }
        _ => (guide, guide_range),
    };
    let (guide, guide_range, first, second) = if carried_past() && !closed && !held {
        // Two radii: room for the ball to clear an end face, short of
        // where the seat itself turns (a cone's spine over the top of its
        // hyperbola, onto the next ruling).
        let reach = radius * 2.0;
        let (guide, guide_range) = match guide {
            Curve::Line(line) => (
                Curve::Line(ogeom_geom::LineCurve::new(line.axis())),
                (guide_range.0 - reach, guide_range.1 + reach),
            ),
            other => (other, guide_range),
        };
        (
            guide,
            guide_range,
            ruled_on(&first, reach)?,
            ruled_on(&second, reach)?,
        )
    } else {
        (guide, guide_range, first, second)
    };

    // A seat running through a point where its hosts are tangent (the
    // crossing of two equal drums) has no section there: the ball's arc
    // collapses at the pole, and the march can only stall on it. Where a
    // pole is one of the crease's own ends, the band pinches there and the
    // pinched construction builds it; a pole inside a crease with none at
    // its ends is refused by name, sampled along the whole reconstructed
    // loop.
    let pinched = [
        crate::pinched::hosts_tangent_at(
            &first,
            &second,
            stored_end(model, edge, false, tol)?,
            tol,
        )?,
        crate::pinched::hosts_tangent_at(
            &first,
            &second,
            stored_end(model, edge, true, tol)?,
            tol,
        )?,
    ];
    if pinched == [false, false] {
        use ogeom_geom::Surface as _;
        for i in 0..64 {
            #[allow(clippy::cast_precision_loss)]
            let t = guide_range.0 + (guide_range.1 - guide_range.0) * (i as f64) / 64.0;
            let p = guide.point_at(t, tol)?;
            let normal_of = |surface: &SurfaceGeometry| -> OgeomResult<Vector> {
                let projection = ogeom_algo::project_on_surface(surface, p, 32, tol)?;
                let (u, v) = projection.parameters;
                let (du, dv) = surface.d1_at(u, v, tol)?;
                let n = du.cross(dv);
                Ok(n / n.magnitude())
            };
            let (n1, n2) = (normal_of(&first)?, normal_of(&second)?);
            if n1.cross(n2).magnitude() <= 1e-2 {
                ogeom_bail!(
                    Construction,
                    "the seat passes through a point where its two hosts are \
                     tangent inside the crease; the ball's section collapses \
                     at that pole and the pinched seam is refused; see \
                     docs/CAPABILITIES.md, fillet.edge-blends"
                );
            }
        }
    }

    // Convexity, read from the solid itself the way the planar seat reads
    // it: which way the first face extends from the edge, leaned against
    // the second's outward normal. It decides everything downstream: which
    // of the four ball seatings is the fillet's, and whether the wedge adds
    // or removes.
    //
    // Probed at the *edge's* own midpoint, not the reconstructed loop's: a
    // conic arc re-opened to its full period runs through territory the
    // boolean cut away, and a probe standing off the solid reads nothing in
    // either direction. The edge's midpoint is on the crease by definition.
    use ogeom_geom::Surface as _;
    let convex = crease_convexity(
        model,
        &face_first,
        [(&first, sign_first), (&second, sign_second)],
        &guide,
        edge_range,
        radius,
        tol,
    )?;
    // The fillet's ball rides the material's own side of each support: its
    // centre sits inside the material at a convex corner and out in the
    // notch at a concave one.
    let seat_sign = if convex { -1.0 } else { 1.0 };
    #[allow(clippy::cast_possible_truncation)]
    let sides = Sides {
        first: (seat_sign * sign_first) as i8,
        second: (seat_sign * sign_second) as i8,
    };

    if pinched != [false, false] {
        return crate::pinched::pinched_fillet(
            model,
            solid,
            edge,
            [(&first, sign_first), (&second, sign_second)],
            sides,
            convex,
            radius,
            law,
            pinched,
            aside,
            tol,
        );
    }

    // Seeded on the edge itself: on a reconstructed loop the domain
    // midpoint may stand in cut-away territory where no ball seats, but the
    // crease is seat by definition, and a closed loop closes from wherever
    // the walker starts. The edge's midpoint first, then its quarters: where
    // the ball's touch on a sphere lies across the pole from the edge's
    // point, the seat's solve in the sphere's chart cannot reach it from
    // there. The first refusal stands when none seats.
    let steering = march_guide.as_ref().unwrap_or(&guide);
    // A law is laid along the loop the march walks, its arc length read
    // from where the edge starts, the way the edge runs. On an open seat it
    // is laid along the edge's own window of the guide, which keeps the
    // stored curve's parameters, the edge's start its stored start or, on a
    // reversed edge, its stored end; past the window the law holds level
    // at the end's radius, and the ball runs out at that one radius.
    // A law given over one arc of a crease that closes through others (a
    // seat the boolean split at its hosts' seams) is laid over the edge's
    // window of the loop the march walks, and run on round the rest of the
    // loop back to its start: the band is trimmed to the edge, so only the
    // window shows.
    let along = match law {
        Some(profile) if !loops => {
            let ruler = crate::law::Ruler::new(steering.clone(), edge_range, false, tol)?;
            let reversed = edge.orientation() == Orientation::Reversed;
            let origin = if reversed { 1.0 } else { 0.0 };
            Some(crate::law::RadiusAlong::new(
                profile.clone(),
                ruler,
                origin,
                reversed,
            ))
        }
        Some(profile) => {
            let ruler = crate::law::Ruler::new(steering.clone(), steering.domain(), true, tol)?;
            let (stored, (lo, hi)) = edge_curve(model, edge, tol)?;
            let (start, heading) = if edge.orientation() == Orientation::Reversed {
                (stored.point_at(hi, tol)?, -stored.d1_at(hi, tol)?)
            } else {
                (stored.point_at(lo, tol)?, stored.d1_at(lo, tol)?)
            };
            let at = ogeom_algo::project_on_curve(steering, start, 256, tol)?.parameter;
            let reversed = steering.d1_at(at, tol)?.dot(heading) < 0.0;
            let origin = ruler.fraction(at, tol)?.0;
            let laid = if profile.closed() {
                profile.clone()
            } else {
                let finish = if edge.orientation() == Orientation::Reversed {
                    stored.point_at(lo, tol)?
                } else {
                    stored.point_at(hi, tol)?
                };
                let at_finish = ogeom_algo::project_on_curve(steering, finish, 256, tol)?.parameter;
                let end = ruler.fraction(at_finish, tol)?.0;
                let span = if reversed { origin - end } else { end - origin }.rem_euclid(1.0);
                if span <= tol.parametric() || span >= 1.0 - tol.parametric() {
                    ogeom_bail!(
                        Construction,
                        "an open law over an edge that runs round its whole crease has \
                         no start or end to hold; give its radii as a closed law"
                    );
                }
                profile.round_loop(span)
            };
            let along = crate::law::RadiusAlong::new(laid, ruler, origin, reversed);
            Some(along)
        }
        None => None,
    };
    let options = Marching {
        // Three millionths of the radius: the blend's own scale, so a wide
        // rim marches as many stations as a small one rather than running
        // out of them.
        chord: (along.as_ref().map_or(radius, |a| a.least()) * 3e-6).max(tol.confusion() * 0.1),
        ..Marching::default()
    };
    let mut first_refusal = None;
    let mut marched = None;
    for share in [0.5, 0.25, 0.75] {
        let on_edge = (edge_range.1 - edge_range.0).mul_add(share, edge_range.0);
        let seed_t = match &march_guide {
            Some(smooth) => {
                let seed = guide.point_at(on_edge, tol)?;
                ogeom_algo::project_on_curve(smooth, seed, 256, tol)?.parameter
            }
            None => on_edge,
        };
        let attempt = match &along {
            Some(along) => crate::march::march_blend_law(
                &first, &second, along, steering, sides, seed_t, options, tol,
            ),
            None => march_blend_seeded(
                &first, &second, radius, steering, sides, seed_t, options, tol,
            ),
        };
        match attempt {
            Ok(found) => {
                marched = Some(found);
                break;
            }
            Err(e @ ogeom_core::OgeomError::NotDone(_)) => {
                first_refusal.get_or_insert(e);
            }
            Err(e) => return Err(e),
        }
    }
    let Some(mut blend) = marched else {
        return Err(first_refusal
            .unwrap_or_else(|| ogeom_core::ogeom_err!(NotDone, "no ball seats on the edge")));
    };
    ogeom_core::diag!(
        Channel::Fillet,
        "MARCH stopped {:?} with {} stations; guide domain {:?} closed {closed}; first {:?}/{:?} at {:?}; last {:?}/{:?} at {:?}; hosts {:?} {:?}",
        blend.stopped,
        blend.len(),
        guide.domain(),
        blend.on_first.first(),
        blend.on_second.first(),
        blend.spine.first(),
        blend.on_first.last(),
        blend.on_second.last(),
        blend.spine.last(),
        first.domain(),
        second.domain()
    );
    // Stations steered by the smooth loop carry its parameters; the seat's
    // own curve is what the wedge measures windows on, so each station is
    // re-placed on it by projection.
    if let Some(smooth) = &march_guide {
        for t in &mut blend.along {
            let p = smooth.point_at(*t, tol)?;
            *t = ogeom_algo::project_on_curve(&guide, p, 256, tol)?.parameter;
        }
    }
    // An open seat (the ball ran off the end of a support in each
    // direction) ends in run-out caps instead of closing: the arc-restricted
    // wedge of the revolved fillets, generalised to the fitted band.
    let open_stop = matches!(
        blend.stopped,
        BlendStop::LeftTheFirstSupport
            | BlendStop::LeftTheSecondSupport
            | BlendStop::LeftBothSupports
            | BlendStop::RanPastTheGuide
    );
    if blend.stopped != BlendStop::Closed && !open_stop {
        ogeom_bail!(
            Construction,
            "the blend neither closed on itself nor ran off its supports \
             ({:?}); this stop has no construction yet; see docs/CAPABILITIES.md, \
             fillet.edge-blends",
            blend.stopped
        );
    }
    if blend.len() < 8 {
        ogeom_bail!(Construction, "the march produced too few stations to fit");
    }
    if open_stop {
        return open_runout_wedge(
            model,
            solid,
            edge,
            blend,
            &guide,
            edge_range,
            [(&first, sign_first), (&second, sign_second)],
            [&face_first, &face_second],
            mates,
            radius,
            along.as_ref(),
            None,
            convex,
            aside,
            tol,
        );
    }
    // The radius at a parameter of the seat's own curve: the law's where
    // the march walked that curve, and else the law's at that point's
    // place on the smooth loop it walked.
    let on_seat = |t: f64| -> OgeomResult<f64> {
        let Some(along) = &along else {
            return Ok(radius);
        };
        let at = match &march_guide {
            Some(smooth) => {
                let p = guide.point_at(t, tol)?;
                ogeom_algo::project_on_curve(smooth, p, 256, tol)?.parameter
            }
            None => t,
        };
        Ok(along.at(at, tol)?.0)
    };
    let ball = match &along {
        Some(_) => Ball::Law(&on_seat),
        None => Ball::Constant(radius),
    };
    closed_band_wedge(
        model,
        solid,
        Some(edge),
        blend,
        &guide,
        guide_range,
        loops,
        [(&first, sign_first), (&second, sign_second)],
        ball,
        convex,
        aside,
        tol,
    )
}

/// The crease an open seat runs out along. An open seat on a spline that
/// ends with the edge (a converted solid's every edge) leaves the blend
/// nowhere to run out: the guide is continued past both ends by a few
/// times `radius`. A run-out's caps and its crease stand on that
/// continuation, so it must run where the hosts still meet: continued as
/// itself, a fitted crease bends off them by whatever its end derivatives
/// miss, and is then put back on them.
pub(crate) fn run_out_guide(
    guide: Curve,
    guide_range: (f64, f64),
    closed: bool,
    hosts: [&SurfaceGeometry; 2],
    radius: f64,
    tol: Tolerances,
) -> OgeomResult<(Curve, (f64, f64))> {
    Ok(match (&guide, closed) {
        (Curve::BSpline(spline), false)
            if !spline.is_periodic() && ends_apart(&guide, guide_range, tol) =>
        {
            let longer = continued_curve(spline.clone(), radius * CREASE_REACH, tol);
            let longer = crease_continued(spline, longer, hosts, radius, tol)?;
            let domain = longer.domain();
            (Curve::BSpline(longer), domain)
        }
        _ => (guide, guide_range),
    })
}
