//! The open seat's wedges: the run-out wedge, its end caps, and the open band.

use super::*;

/// The open seat's wedge: a marched band that ran off its supports, capped
/// at both ends: the revolved fillets' arc-restricted wedge generalised to
/// the fitted band.
///
/// Five faces close it: the band fitted *open* through the ball's arcs, one
/// leg on each host between the crease and the touch rail, and one planar
/// cap in the section plane of each end station: the plane the march's own
/// fourth equation held every section to, so the end arc, both touch points
/// and the crease point all stand in it by construction.
#[allow(clippy::too_many_arguments, reason = "one construction, all its data")]
#[allow(clippy::too_many_lines, reason = "one wedge, assembled end to end")]
pub(super) fn open_runout_wedge(
    model: &mut Model,
    solid: &Shape,
    edge: &Shape,
    mut blend: crate::march::MarchedBlend,
    guide: &Curve,
    edge_range: (f64, f64),
    hosts: [(&SurfaceGeometry, f64); 2],
    host_faces: [&Shape; 2],
    mates: Option<(usize, &[crate::fillet::Mate])>,
    radius: f64,
    law: Option<&crate::law::RadiusAlong>,
    ruled: Option<(Station<'_>, Chord)>,
    convex: bool,
    aside: crate::support::Aside<'_>,
    tol: Tolerances,
) -> OgeomResult<Built> {
    use ogeom_geom::Surface as _;
    let [(first, _), (second, _)] = hosts;

    // The walker clamps the guide parameter into its window; a run that
    // crossed the period comes back wrapped. Unwrap it into one monotonic
    // sweep, turn the whole band forward, and drop any station that fails
    // to advance: the seed join can hand back a duplicate.
    if guide.is_periodic() {
        let (lo, hi) = guide.domain();
        let period = hi - lo;
        for i in 1..blend.along.len() {
            let mut t = blend.along[i];
            while t - blend.along[i - 1] > period / 2.0 {
                t -= period;
            }
            while blend.along[i - 1] - t > period / 2.0 {
                t += period;
            }
            blend.along[i] = t;
        }
    }
    if blend.along.last() < blend.along.first() {
        blend.spine.reverse();
        blend.touch_first.reverse();
        blend.touch_second.reverse();
        blend.on_first.reverse();
        blend.on_second.reverse();
        blend.along.reverse();
    }
    let mut i = 1;
    while i < blend.len() {
        if blend.along[i] <= blend.along[i - 1] && blend.len() > 8 {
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
    // The seat the fillet owns is the *edge's* window, not everywhere the
    // supports happen to extend: the surfaces run on past the solid (a box
    // face's plane does not end at the box) and the march runs with them
    // into territory the boolean cut away. Trim the band to the edge's own
    // window, and solve the exact section at each end: the caps stand on
    // those, not on wherever the walker's last step landed.
    let mut ends_on_a_wall = false;
    // Per end (start, then end), the plane of a wall the end section lies
    // in, where the band stops at the vertex capped in that plane.
    let mut walls: [Option<(Point, Vector)>; 2] = [None, None];
    // Per end, the plane the wedge is clipped by where the band runs out
    // into the material across one planar face ([`carried_past_ends`]),
    // its normal facing back over the edge, and that face.
    let mut clips: [Option<(Point, Vector, Shape)>; 2] = [None, None];
    {
        let span = edge_range.1 - edge_range.0;
        if span <= 0.0 {
            ogeom_bail!(Construction, "the edge's window has no length");
        }
        // The unwrapped run lives on its own branch of a periodic guide;
        // shift the edge window onto it before comparing parameters.
        let mut w0 = edge_range.0;
        if guide.is_periodic() {
            let (lo, hi) = guide.domain();
            let period = hi - lo;
            let mid_run = f64::midpoint(blend.along[0], blend.along[blend.len() - 1]);
            let k = ((mid_run - (w0 + span / 2.0)) / period).round();
            w0 += k * period;
        }
        let mut w1 = w0 + span;
        let window = (w0, w1);
        // Where the crease *terminates* at the solid's own boundary (its end
        // vertex belongs to a third face, not to a continuation of the seat
        // past a seam split), the blend runs out through the wall: the band
        // carries on past the window until the ball's contacts have left
        // both host faces, and the cut trims the wedge against whatever the
        // crease ended on. Capped in its own arc plane at the crease's end
        // instead, the wedge stops short of the wall by the plane's slant
        // and leaves a sliver of sharp crease between cap and wall, the
        // remnant a second fillet then has to meet.
        ogeom_core::diag!(
            Channel::Fillet,
            "RUNOUT start: edge_range {edge_range:?} w0 {w0:.5} w1 {w1:.5} run {:.5}..{:.5} guide domain {:?}",
            blend.along[0],
            blend.along[blend.len() - 1],
            guide.domain()
        );
        for end in [true, false] {
            // The window may stand a period past a periodic guide's stored
            // domain; the point is the same turn either way.
            let at = {
                let mut w = if end { w0 } else { w1 };
                if guide.is_periodic() {
                    let (lo, hi) = guide.domain();
                    w = lo + (w - lo).rem_euclid(hi - lo);
                }
                guide.point_at(w, tol)?
            };
            let terminates = crease_terminates_at(model, solid, edge, host_faces, at, tol)?;
            ogeom_core::diag!(
                Channel::Fillet,
                "RUNOUT end {end} at {at:?} terminates {terminates}"
            );
            if !terminates {
                continue;
            }
            // A mate of the same request ending at this vertex some way
            // other than tangentially is a corner mate: the band runs on
            // through that blend until the ball has left the material, and
            // the cut trims the two against each other. A chain mate,
            // leaving the vertex the way this crease arrives, is a junction
            // the caps close flush.
            let outward_here = {
                let d = guide.d1_at(
                    {
                        let mut w = if end { w0 } else { w1 };
                        if guide.is_periodic() {
                            let (lo, hi) = guide.domain();
                            w = lo + (w - lo).rem_euclid(hi - lo);
                        }
                        w
                    },
                    tol,
                )?;
                let m = d.magnitude();
                let unit = if m > tol.confusion() {
                    d / m
                } else {
                    Vector::ZERO
                };
                if end { -unit } else { unit }
            };
            let (chain_mate, corner_mate) = match mates {
                None => (false, false),
                Some((index, mates)) => {
                    let mut chain = false;
                    let mut corner = false;
                    for (i, mate) in mates.iter().enumerate() {
                        if i == index {
                            continue;
                        }
                        for (p, leaving) in &mate.ends {
                            if p.distance(at) > tol.confusion() * 1e3 {
                                continue;
                            }
                            if leaving.cross(outward_here).magnitude() <= 1e-2
                                && leaving.dot(outward_here) > 0.0
                            {
                                chain = true;
                            } else {
                                corner = true;
                            }
                        }
                    }
                    (chain, corner && !chain)
                }
            };
            let settled = mates.is_some_and(|(index, mates)| {
                crate::fillet::Mate::settled_at(mates, index, at, tol)
            });
            if chain_mate || settled {
                continue;
            }
            // A junction of the request meets the band here and closes the
            // corner once both bands stand; run out, this band would round
            // material the junction does not hold.
            if mates
                .is_some_and(|(index, mates)| crate::fillet::Mate::meets_at(mates, index, at, tol))
            {
                continue;
            }
            // Where the crease ends on a planar face whose plane holds the
            // section at the vertex (a cut square to the crease, a drum's
            // half beside its rim), nothing of the section stands past the
            // vertex in the material: the band stops there, its cap in that
            // face's own plane. Run out instead, it would end a step past
            // the vertex, its cap a hair off the face, which the boolean
            // reads as two faces nearly coincident; under a law the
            // section's tilt at the vertex is no wider than the march's own
            // tolerance there.
            {
                let w = if end { w0 } else { w1 };
                let nearest = (0..blend.len())
                    .min_by(|&i, &j| {
                        (blend.along[i] - w)
                            .abs()
                            .total_cmp(&(blend.along[j] - w).abs())
                    })
                    .unwrap_or(0);
                let near = [
                    blend.on_first[nearest].0,
                    blend.on_first[nearest].1,
                    blend.on_second[nearest].0,
                    blend.on_second[nearest].1,
                ];
                let r = match law {
                    Some(law) => law.at(w, tol)?.0,
                    None => radius,
                };
                let solved = if ruled.is_none() {
                    crate::march::seat_section(first, second, r, guide, blend.sides, w, near, tol)
                        .ok()
                } else {
                    None
                };
                if let Some(x) = solved {
                    let p1 = first.point_at(x[0], x[1], tol)?;
                    let p2 = second.point_at(x[2], x[3], tol)?;
                    if let Some(wall) =
                        wall_holding(model, solid, edge, host_faces, at, &[at, p1, p2], tol)?
                    {
                        walls[usize::from(!end)] = Some(wall);
                        continue;
                    }
                }
            }
            // Where every face at the end turns back behind the crease (a
            // re-entrant turn of the wall, however slight), the crease's
            // continuation runs into the material: the solid goes on past
            // the vertex beside the band, and a run-out would round the
            // corner of whatever edge carries on there, material no ball on
            // this edge touches. The band stops at the vertex.
            if crease_runs_behind(
                model,
                solid,
                edge,
                host_faces,
                at,
                outward_here,
                radius,
                tol,
            )? {
                let face = if carried_past() {
                    lone_end_plane(model, solid, edge, host_faces, at, outward_here, tol)?
                } else {
                    None
                };
                let Some(plane) = face else {
                    continue;
                };
                // Carried on until the ball's centre stands one and a half
                // radii past the vertex, its section wholly past the face
                // that clips it; a march that stops short of that declines.
                let n = blend.len();
                let outside: Vec<usize> = if end {
                    (0..n).rev().filter(|&i| blend.along[i] < w0).collect()
                } else {
                    (0..n).filter(|&i| blend.along[i] > w1).collect()
                };
                let mut last = None;
                for i in outside {
                    if end {
                        w0 = blend.along[i];
                    } else {
                        w1 = blend.along[i];
                    }
                    last = Some(i);
                    if blend.spine[i].distance(at) >= radius * 1.5 {
                        break;
                    }
                }
                let (on, keep, _) = &plane;
                let past = |q: Point| (q - *on).dot(*keep) < -tol.confusion();
                let clear = last.is_some_and(|i| {
                    let (a, b, c) = (blend.touch_first[i], blend.touch_second[i], blend.spine[i]);
                    let middle = a.midpoint(b) - c;
                    let arc = if middle.magnitude() > tol.confusion() {
                        c + middle * (radius / middle.magnitude())
                    } else {
                        c
                    };
                    past(a) && past(b) && past(arc)
                });
                if !clear {
                    ogeom_bail!(
                        Construction,
                        "a band leaning into its end face does not run far enough past it \
                         to be clipped there"
                    );
                }
                clips[usize::from(!end)] = Some(plane);
                continue;
            }
            ends_on_a_wall = true;
            // Where the ball's contacts stand against the host faces past
            // the window: `Out` of both is clear of the solid, `On` either
            // is a neighbouring blend's own rail; the seat goes on under
            // that blend, which a cap in the section's own plane meets.
            let standing = |i: usize| -> OgeomResult<(bool, bool)> {
                let deflection = ogeom_mesh::Deflection {
                    chord: (radius * 1e-3).max(tol.confusion() * 1e2),
                    ..ogeom_mesh::Deflection::default()
                };
                let first = ogeom_algo::classify_on_face(
                    model,
                    host_faces[0],
                    blend.touch_first[i],
                    deflection,
                    tol,
                )?;
                let second = ogeom_algo::classify_on_face(
                    model,
                    host_faces[1],
                    blend.touch_second[i],
                    deflection,
                    tol,
                )?;
                use ogeom_algo::Containment as C;
                Ok((
                    first == C::Out && second == C::Out,
                    first == C::On || second == C::On,
                ))
            };
            let n = blend.len();
            // Stations outside the window, nearest the window first. The
            // first clear one is where the wedge has left the solid; the
            // run-out carries on a radius further so the wall crosses the
            // band well inside it (a crossing a hair from the band's end
            // is one the intersector's seeding can miss) and the run's own
            // end is the honest stop where the walker quit first.
            let outside: Vec<usize> = if end {
                (0..n).rev().filter(|&i| blend.along[i] < w0).collect()
            } else {
                (0..n).filter(|&i| blend.along[i] > w1).collect()
            };
            let mut cleared: Option<Point> = None;
            // A contact standing on a host's boundary for one station is
            // the contact crossing a wall's edge; standing there station
            // after station, it is riding a neighbouring blend's rail.
            let mut on_since: Option<Point> = None;
            for i in outside {
                let Some(from) = cleared else {
                    let (is_clear, on_edge) = standing(i)?;
                    if on_edge {
                        let since = *on_since.get_or_insert(blend.spine[i]);
                        if blend.spine[i].distance(since) > radius * 0.05 {
                            break;
                        }
                    } else {
                        on_since = None;
                    }
                    if is_clear {
                        // Clear of the host faces is not clear of the solid.
                        // Past a seam vertex whose other half is blended
                        // already, the hosts are cut away too, yet the ball
                        // still sits in the material there: the seat goes
                        // on under the neighbouring blend, which is exactly
                        // where a cap in the section's own plane meets it.
                        // Only a ball that has left the material altogether
                        // (a convex seat's, past a wall) runs out.
                        let inside = crate::support::material_probe(model, solid, tol)?.holds(
                            model,
                            blend.spine[i],
                            tol,
                        )? == ogeom_algo::Containment::In;
                        if inside == convex && !corner_mate {
                            break;
                        }
                        if inside == convex {
                            // Under the corner mate's blend still: walk on.
                            continue;
                        }
                        cleared = Some(blend.spine[i]);
                    }
                    continue;
                };
                if end {
                    w0 = blend.along[i];
                } else {
                    w1 = blend.along[i];
                }
                if blend.spine[i].distance(from) >= radius {
                    break;
                }
            }
        }
        // Only cap at an end the march actually reached past; where it
        // stopped short (the true seat ended first), the walker's own last
        // station is the honest end.
        let cap0 = blend.along[0] < w0;
        let cap1 = blend.along[blend.len() - 1] > w1;
        ogeom_core::diag!(
            Channel::Fillet,
            "RUNOUT edge_range {edge_range:?} window ({w0:.5}, {w1:.5}) run {:.5}..{:.5} cap0 {cap0} cap1 {cap1}",
            blend.along[0],
            blend.along[blend.len() - 1]
        );
        let mut keep_from = 0;
        let mut keep_to = blend.len();
        for (i, t) in blend.along.iter().enumerate() {
            if *t <= w0 {
                keep_from = i + 1;
            }
            if *t >= w1 && keep_to == blend.len() {
                keep_to = i;
            }
        }
        if keep_from >= keep_to {
            ogeom_bail!(
                Construction,
                "the marched band and the edge's window do not overlap; the \
                 guide does not run along this seat"
            );
        }
        let cut = |v: &mut Vec<Point>, from: usize, to: usize| {
            v.truncate(to);
            v.drain(..from);
        };
        cut(&mut blend.spine, keep_from, keep_to);
        cut(&mut blend.touch_first, keep_from, keep_to);
        cut(&mut blend.touch_second, keep_from, keep_to);
        blend.on_first.truncate(keep_to);
        blend.on_first.drain(..keep_from);
        blend.on_second.truncate(keep_to);
        blend.on_second.drain(..keep_from);
        blend.along.truncate(keep_to);
        blend.along.drain(..keep_from);
        // The cap stands in the plane of the ball's arc, which leans off the
        // plane square to the crease wherever the section is not symmetric
        // about it, so the arc at the vertex's own parameter crosses the
        // crease a little past the vertex. At an end that stays at the
        // edge's vertex, the station is the one whose arc plane holds the
        // vertex: the crease ends there, a chain mate leaving the vertex
        // caps in the same plane, and the wedge reaches no further along
        // its hosts than the edge does (past a drum's seam, say).
        let mut end_station = |w: f64, front: bool, at_vertex: bool| -> OgeomResult<()> {
            // Seeded from the adjacent kept station: the Newton must settle
            // in *this* seat's basin: a drum's far side holds a ball too.
            let i = if front { 0 } else { blend.len() - 1 };
            let near = [
                blend.on_first[i].0,
                blend.on_first[i].1,
                blend.on_second[i].0,
                blend.on_second[i].1,
            ];
            // The ball at the end station: under a law, the law's radius
            // there, which past the edge's end is held at the end's own.
            let section = |w: f64| -> OgeomResult<([f64; 5], Point, Point, Point)> {
                // A bevel's station stands square to the crease at `w`, the
                // vertex on its plane; its chord's middle stands for the
                // ball's centre.
                if let Some((station, _)) = ruled {
                    let Some(x) = station(w, near) else {
                        ogeom_bail!(Construction, "a bevel has no section at its run's end");
                    };
                    let p1 = first.point_at(x[0], x[1], tol)?;
                    let p2 = second.point_at(x[2], x[3], tol)?;
                    return Ok((x, p1, p2, p1.midpoint(p2)));
                }
                let radius = match law {
                    Some(law) => law.at(w, tol)?.0,
                    None => radius,
                };
                let x = crate::march::seat_section(
                    first,
                    second,
                    radius,
                    guide,
                    blend.sides,
                    w,
                    near,
                    tol,
                )?;
                let p1 = first.point_at(x[0], x[1], tol)?;
                let p2 = second.point_at(x[2], x[3], tol)?;
                let n1 = {
                    let (du, dv) = first.d1_at(x[0], x[1], tol)?;
                    let n = du.cross(dv);
                    n / n.magnitude()
                };
                Ok((x, p1, p2, p1 + n1 * (f64::from(blend.sides.first) * radius)))
            };
            let vertex = guide.point_at(w, tol)?;
            // The vertex's signed distance from a section's arc plane.
            let off = |(_, p1, p2, centre): &([f64; 5], Point, Point, Point)| -> f64 {
                let n = (*p1 - *centre).cross(*p2 - *centre);
                let m = n.magnitude();
                if m <= f64::MIN_POSITIVE {
                    0.0
                } else {
                    (vertex - *centre).dot(n / m)
                }
            };
            let mut w = w;
            let mut found = section(w)?;
            if at_vertex {
                let mut f = off(&found);
                let mut step = (window.1 - window.0).abs() * 1e-4;
                let mut previous = (w + step, off(&section(w + step)?));
                for _ in 0..30 {
                    if f.abs() <= tol.confusion() * 1e-2 {
                        break;
                    }
                    let slope = (previous.1 - f) / (previous.0 - w);
                    if !slope.is_finite() || slope.abs() <= f64::MIN_POSITIVE {
                        break;
                    }
                    step = -f / slope;
                    previous = (w, f);
                    w += step;
                    found = section(w)?;
                    f = off(&found);
                }
            }
            let (x, p1, p2, centre) = found;
            // A station moved inside the window leaves kept stations past
            // it, which would fold the band back on itself.
            let past = |t: f64| if front { t <= w } else { t >= w };
            while blend.len() > 8 {
                let i = if front { 0 } else { blend.len() - 1 };
                if !past(blend.along[i]) {
                    break;
                }
                blend.spine.remove(i);
                blend.touch_first.remove(i);
                blend.touch_second.remove(i);
                blend.on_first.remove(i);
                blend.on_second.remove(i);
                blend.along.remove(i);
            }
            if front {
                blend.spine.insert(0, centre);
                blend.touch_first.insert(0, p1);
                blend.touch_second.insert(0, p2);
                blend.on_first.insert(0, (x[0], x[1]));
                blend.on_second.insert(0, (x[2], x[3]));
                blend.along.insert(0, w);
            } else {
                blend.spine.push(centre);
                blend.touch_first.push(p1);
                blend.touch_second.push(p2);
                blend.on_first.push((x[0], x[1]));
                blend.on_second.push((x[2], x[3]));
                blend.along.push(w);
            }
            Ok(())
        };
        if cap0 {
            end_station(w0, true, w0 == window.0)?;
        }
        if cap1 {
            end_station(w1, false, w1 == window.1)?;
        }
    }
    if blend.len() < 8 {
        ogeom_bail!(
            Construction,
            "the edge's window holds too few marched stations to fit"
        );
    }

    // The forward and backward halves join at the seed, and the walker's
    // landing on each boundary comes in short refining steps: both leave
    // stations standing nearly on top of a neighbour, and a cramped pair
    // puts two grid columns in the same place and poisons the fit's
    // parameterization. One sweep, the closed loop's own remedy.
    {
        let mut steps: Vec<f64> = blend
            .spine
            .windows(2)
            .map(|w| w[0].distance(w[1]))
            .collect();
        steps.sort_by(|a, b| a.partial_cmp(b).unwrap_or(core::cmp::Ordering::Equal));
        let cramped = steps.get(steps.len() / 2).copied().unwrap_or(0.0) * 0.25;
        let mut i = 1;
        while i < blend.len() {
            // The two boundary stations are the run-out itself; the sweep
            // drops their crowding neighbours, never the ends.
            let at_end = i == blend.len() - 1;
            let victim = if at_end { i - 1 } else { i };
            if victim > 0
                && blend.spine[i].distance(blend.spine[i - 1]) <= cramped
                && blend.len() > 8
            {
                blend.spine.remove(victim);
                blend.touch_first.remove(victim);
                blend.touch_second.remove(victim);
                blend.on_first.remove(victim);
                blend.on_second.remove(victim);
                blend.along.remove(victim);
            } else {
                i += 1;
            }
        }
    }

    // A crease that ends on a third face ends the band there; where that
    // face stands in or near the band's end section, the fitted band's end
    // touches it within the fit's tolerance along a stretch, a contact the
    // melt does not resolve.
    const RUNS_OUT_ON_A_FACE: &str = "the marched band's end where its crease runs out on \
         another face does not melt with that face; see docs/CAPABILITIES.md, \
         fillet.edge-blends";
    match build_held_band_by(
        model,
        solid,
        Some(edge),
        &blend,
        guide,
        hosts,
        radius,
        law.is_some(),
        ruled.map(|(_, chord)| chord),
        convex,
        [false, false],
        walls,
        aside,
        tol,
    ) {
        Err(ogeom_core::OgeomError::NotDone(e)) if ends_on_a_wall => {
            ogeom_bail!(NotDone, "{RUNS_OUT_ON_A_FACE} ({e})")
        }
        Ok(built) => {
            if ends_on_a_wall {
                crate::support::note_melt_refusal_in(aside, RUNS_OUT_ON_A_FACE);
            }
            if clips != [None, None] {
                let Some(aside) = aside else {
                    ogeom_bail!(
                        Construction,
                        "a band clipped by its end face is built only as a tool set aside"
                    );
                };
                let reach = radius * 64.0 + (edge_range.1 - edge_range.0).abs();
                let mut held = aside.borrow_mut();
                let Some(last) = held.last_mut() else {
                    ogeom_bail!(
                        Construction,
                        "a band clipped by its end face set no wedge aside"
                    );
                };
                let mut on_faces = Vec::new();
                for (on, keep, face) in clips.into_iter().flatten() {
                    let side = clip_side(model, on, keep, reach, tol)?;
                    let kept = ogeom_bool::common(model, &last.solid, &side, tol)?.shape;
                    let solids = explore(model, &kept, Filter::OfType(ShapeType::Solid))?;
                    let [only] = solids.as_slice() else {
                        ogeom_bail!(
                            Construction,
                            "a band clipped by its end face leaves other than one wedge"
                        );
                    };
                    last.solid = only.clone();
                    on_faces.push((on, keep, face));
                }
                // The wedge's face on a clipping plane lies on the end face:
                // the cut leaves that face, which the round does not make.
                last.credit.clear();
                for face in explore(model, &last.solid, Filter::OfType(ShapeType::Face))? {
                    let Some(SurfaceGeometry::Plane(plane)) = model
                        .node(&face)
                        .and_then(|n| n.data().as_face())
                        .and_then(|d| model.geometry().surface(d.surface))
                        .cloned()
                    else {
                        continue;
                    };
                    let placement = face.transform(model.datums())?;
                    let origin = placement.apply(plane.plane().origin());
                    let normal = placement.apply_vector(plane.plane().normal().vector());
                    for (on, keep, end_face) in &on_faces {
                        if normal.cross(*keep).magnitude() <= tol.angular()
                            && (origin - *on).dot(*keep).abs() <= tol.confusion()
                        {
                            last.credit.push((face.clone(), end_face.clone()));
                        }
                    }
                }
            }
            Ok(built)
        }
        other => other,
    }
}

/// The one face of `solid` at the vertex where `edge` ends at `at`, other
/// than its hosts, where it is a plane leaning to the crease (the crease
/// leaving the vertex `outward` crosses it): that plane, as a point on it
/// and its unit normal facing back over the edge, and the face. `None`
/// where more faces or another kind of face stand there.
fn lone_end_plane(
    model: &Model,
    solid: &Shape,
    edge: &Shape,
    host_faces: [&Shape; 2],
    at: Point,
    outward: Vector,
    tol: Tolerances,
) -> OgeomResult<Option<(Point, Vector, Shape)>> {
    let Some((a, b)) = ogeom_algo::edge_vertices(model, edge)? else {
        return Ok(None);
    };
    let point_of = |v: &Shape| -> OgeomResult<Point> {
        let Some(data) = model.node(v).and_then(|n| n.data().as_vertex().cloned()) else {
            ogeom_bail!(Construction, "vertex node holds no point");
        };
        Ok(v.transform(model.datums())?.apply(data.point))
    };
    let vertex = if point_of(&a)?.distance(at) <= point_of(&b)?.distance(at) {
        a
    } else {
        b
    };
    let mut found: Option<(Point, Vector, Shape)> = None;
    for face in ogeom_topo::ancestors_of(model, solid, &vertex, ShapeType::Face)? {
        if host_faces.iter().any(|h| h.is_same(&face)) {
            continue;
        }
        let Some(plane) = model
            .node(&face)
            .and_then(|n| n.data().as_face())
            .and_then(|d| model.geometry().surface(d.surface))
            .and_then(|s| match s {
                SurfaceGeometry::Plane(p) => Some(p.plane()),
                _ => None,
            })
        else {
            return Ok(None);
        };
        let normal = face
            .transform(model.datums())?
            .apply_vector(plane.normal().vector());
        let normal = if normal.dot(outward) > 0.0 {
            -normal
        } else {
            normal
        };
        if normal.dot(outward) >= -tol.angular() {
            return Ok(None);
        }
        if found.is_some() {
            return Ok(None);
        }
        found = Some((at, normal, face));
    }
    Ok(found)
}

/// A box standing on the plane through `on` square to `keep`, reaching
/// `reach` along `keep` and either way across it: the side of that plane a
/// wedge clipped there keeps.
fn clip_side(
    model: &mut Model,
    on: Point,
    keep: Vector,
    reach: f64,
    tol: Tolerances,
) -> OgeomResult<Shape> {
    let z = ogeom_math::Direction::new(keep, tol)?;
    let x = z.any_perpendicular();
    let y = z.vector().cross(x.vector());
    let corner = on - x.vector() * reach - y * reach;
    let frame = ogeom_math::Frame::new(corner, z, x, tol)?;
    Ok(ogeom_algo::make_box(model, frame, (2.0 * reach, 2.0 * reach, reach), tol)?.shape)
}

/// The open seat's wedge for a bevel: [`open_runout_wedge`] over the
/// stations `station` reads, its chord in place of the ball's arc, its
/// reach off the crease `reach`, stopped flush where `mates` continue the
/// crease.
#[allow(clippy::too_many_arguments, reason = "one construction, all its data")]
pub(crate) fn open_ruled_wedge(
    model: &mut Model,
    solid: &Shape,
    edge: &Shape,
    blend: crate::march::MarchedBlend,
    guide: &Curve,
    edge_range: (f64, f64),
    hosts: [(&SurfaceGeometry, f64); 2],
    host_faces: [&Shape; 2],
    mates: Option<(usize, &[crate::fillet::Mate])>,
    reach: f64,
    station: Station<'_>,
    chord: Chord,
    convex: bool,
    tol: Tolerances,
) -> OgeomResult<Built> {
    open_runout_wedge(
        model,
        solid,
        edge,
        blend,
        guide,
        edge_range,
        hosts,
        host_faces,
        mates,
        reach,
        None,
        Some((station, chord)),
        convex,
        None,
        tol,
    )
}

/// The band and wedge over an open run of stations that spans exactly the
/// window the wedge owns, applied to the solid. `edge` is the edge the
/// crease runs along, where the solid has one.
///
/// An end that is `pinched` stands on a pole where the hosts turn tangent:
/// its station's touch points and crease point are the one pole, its row
/// collapses to it, and the wedge closes there without a cap, the band's
/// end arc a degenerate edge and both legs meeting the rails at the pole.
/// Every other end is capped in its section's own plane.
#[allow(clippy::too_many_arguments, reason = "one construction, all its data")]
pub(crate) fn build_open_band(
    model: &mut Model,
    solid: &Shape,
    edge: Option<&Shape>,
    blend: &crate::march::MarchedBlend,
    guide: &Curve,
    hosts: [(&SurfaceGeometry, f64); 2],
    radius: f64,
    convex: bool,
    pinched: [bool; 2],
    aside: crate::support::Aside<'_>,
    tol: Tolerances,
) -> OgeomResult<Built> {
    build_held_band_by(
        model,
        solid,
        edge,
        blend,
        guide,
        hosts,
        radius,
        false,
        None,
        convex,
        pinched,
        [None, None],
        aside,
        tol,
    )
}
