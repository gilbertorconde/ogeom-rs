//! Frame laws: stations, frames and normals, and the profile lofted under a law.

use super::*;

/// Stations added between neighbours on one edge wherever a law's frame
/// turns by more than a few degrees between them: a straight spine has
/// stations only at its ends, and a section twisting down it would be
/// skinned straight across.
pub(super) fn densified(
    model: &Model,
    spine: &Shape,
    stations: Vec<SpineStation>,
    law: &PipeLaw<'_>,
    tolerance: f64,
    tol: Tolerances,
) -> OgeomResult<Vec<SpineStation>> {
    let edges: Vec<Shape> = match model.kind_of(spine)? {
        ShapeType::Edge => vec![spine.clone()],
        ShapeType::Wire => model.ordered_children_of(spine)?,
        _ => return Ok(stations),
    };
    let mut curves = Vec::with_capacity(edges.len());
    for edge in &edges {
        curves.push(spine_curve_of(model, edge)?.0);
    }
    let mut stations = stations;
    for _ in 0..12 {
        let normals = law_normals(model, spine, &stations, law, tolerance, tol)?;
        let mut out: Vec<SpineStation> = Vec::with_capacity(stations.len() * 2);
        let mut added = false;
        for i in 0..stations.len() {
            out.push(stations[i]);
            let Some(next) = stations.get(i + 1) else {
                continue;
            };
            let here = stations[i];
            if here.edge != next.edge || here.at.distance(next.at) <= tol.confusion() {
                continue;
            }
            let turn = normals[i].dot(normals[i + 1]).clamp(-1.0, 1.0).acos();
            if turn <= MOST_TURN {
                continue;
            }
            let curve = &curves[here.edge];
            let t = f64::midpoint(here.t, next.t);
            let d = curve.d1_at(t, tol)?;
            let sense = if curve.d1_at(here.t, tol)?.dot(here.tangent) >= 0.0 {
                1.0
            } else {
                -1.0
            };
            out.push(SpineStation {
                at: curve.point_at(t, tol)?,
                tangent: d * sense / d.magnitude(),
                edge: here.edge,
                t,
            });
            added = true;
        }
        stations = out;
        if !added {
            break;
        }
        // A law whose frame jumps (a guide's nearest point switching
        // branch) never settles: each round doubles the stations at the
        // jump. Past this many the skin is refused, not grown.
        if stations.len() > MOST_STATIONS {
            ogeom_bail!(
                NotDone,
                "the frame law turns faster than {MOST_STATIONS} sections can follow; \
                 it jumps somewhere along the spine"
            );
        }
    }
    Ok(stations)
}

/// The cosine between two legs' headings below which the spine all but
/// doubles back at their corner, which no corner turns.
pub(super) const DOUBLED_BACK: f64 = -0.7;

/// The least sine of a corner's turn an extended corner's reach is divided
/// by: a corner turning less runs on as one turning this much.
pub(super) const LEAST_TURN_SINE: f64 = 1e-3;

/// The most a law's frame turns, in radians, between two neighbouring
/// stations of a law pipe.
pub(super) const MOST_TURN: f64 = 0.05;

/// The most sections a law pipe's skin is built through.
const MOST_STATIONS: usize = 2048;

/// The frame a law gives at a station: the spine's tangent as its `z`, the
/// law's normal as its `x`.
pub(crate) fn station_frame(
    station: &SpineStation,
    normal: Vector,
    tol: Tolerances,
) -> OgeomResult<Frame> {
    Frame::new(
        station.at,
        Direction::new(station.tangent, tol)?,
        Direction::new(normal, tol)?,
        tol,
    )
}

/// The range over which `curve` moved by `motion` runs between the moved
/// ends of `range`. A rigid motion keeps every parameter; under a scaling
/// a parameter that is a length scales with it, and an angle or a
/// spline's parameter stays.
fn moved_range(
    curve: &ogeom_geom::Curve,
    range: (f64, f64),
    motion: &Transform,
    moved: &Curve,
    tol: Tolerances,
) -> OgeomResult<(f64, f64)> {
    let k = motion.scale_factor().abs();
    if k == 1.0 {
        return Ok(range);
    }
    let ends = (
        motion.apply(curve.point_at(range.0, tol)?),
        motion.apply(curve.point_at(range.1, tol)?),
    );
    for candidate in [range, (range.0 * k, range.1 * k)] {
        // A candidate outside the moved curve's domain is not its range.
        let (Ok(a), Ok(b)) = (
            moved.point_at(candidate.0, tol),
            moved.point_at(candidate.1, tol),
        ) else {
            continue;
        };
        if a.distance(ends.0) <= tol.confusion() && b.distance(ends.1) <= tol.confusion() {
            return Ok(candidate);
        }
    }
    ogeom_bail!(
        Construction,
        "a scaled ring's edge parameter is neither a length nor kept"
    )
}

/// A copy of a closed wire moved by `motion`, its curves restated where
/// they land rather than placed: every edge in the wire's order and sense,
/// on vertices shared end to end.
pub(super) fn moved_ring(
    model: &mut Model,
    ring: &Shape,
    motion: &Transform,
    tol: Tolerances,
) -> OgeomResult<Shape> {
    let edges = model.ordered_children_of(ring)?;
    let mut vertices: Vec<(Point, Shape)> = Vec::new();
    let mut vertex = |model: &mut Model, at: Point| -> Shape {
        if let Some((_, v)) = vertices
            .iter()
            .find(|(p, _)| p.distance(at) <= tol.confusion() * 10.0)
        {
            return v.clone();
        }
        let v = ogeom_algo::make_vertex(model, at).shape;
        vertices.push((at, v.clone()));
        v
    };
    let mut moved = Vec::with_capacity(edges.len());
    for edge in &edges {
        let (stored, location, range) = stored_curve(model, edge)?;
        let placement = edge.transform(model.datums())? * location.composed(model.datums())?;
        let whole = *motion * placement;
        let curve = stored.transformed(&whole, tol)?;
        let range = moved_range(stored, range, &whole, &curve, tol)?;
        let (a, b) = (curve.point_at(range.0, tol)?, curve.point_at(range.1, tol)?);
        let (va, vb) = (vertex(model, a), vertex(model, b));
        let built = ogeom_algo::make_edge_between(model, curve, range, &va, &vb, tol)?.shape;
        moved.push(if edge.orientation() == ogeom_topo::Orientation::Reversed {
            built.reversed()
        } else {
            built
        });
    }
    Ok(ogeom_algo::make_wire(model, &moved, tol)?.shape)
}

/// Whether every edge of the closed wire `ring` is an arc of one circle
/// centred on the station's point, in the plane square to its tangent, to
/// the confusion distance and an angle's tolerance.
fn centred_circle(
    model: &Model,
    ring: &Shape,
    station: &SpineStation,
    tol: Tolerances,
) -> OgeomResult<bool> {
    let mut radius: Option<f64> = None;
    for edge in model.ordered_children_of(ring)? {
        let (curve, _) = profile_curve(model, &edge, tol)?;
        let basis = trim_basis(&curve);
        let Curve::Circle(c) = basis else {
            return Ok(false);
        };
        let circle = c.circle();
        let r = *radius.get_or_insert(circle.radius());
        if circle.centre().distance(station.at) > tol.confusion()
            || (circle.radius() - r).abs() > tol.confusion()
            || circle
                .frame()
                .z()
                .vector()
                .cross(station.tangent)
                .magnitude()
                > tol.angular()
        {
            return Ok(false);
        }
    }
    Ok(radius.is_some())
}

/// The face `ring` bounds on the plane of `profile`, facing along the
/// station's tangent.
fn disc_of(
    model: &mut Model,
    profile: &Shape,
    ring: &Shape,
    station: &SpineStation,
    tol: Tolerances,
) -> OgeomResult<Shape> {
    let Some(ogeom_topo::NodeData::Face(data)) = model.node(profile).map(|n| n.data()) else {
        ogeom_bail!(Construction, "a holed section is a face");
    };
    let Some(surface) = model.geometry().surface(data.surface).cloned() else {
        ogeom_bail!(Dangling, "surface is not in this model");
    };
    let edges = model.ordered_children_of(ring)?;
    let disc = make_face_with_pcurves(model, surface, &[edges], tol)?.shape;
    realized_profile_wound(
        model,
        &disc,
        &Transform::IDENTITY,
        Some(station.tangent),
        tol,
    )
}

/// A profile swept under a law that turns it about the spine, as the loft
/// through its outer ring placed at every station by the law's frame: the
/// section keeps the place it has in the frame at the spine's start, and
/// where `evolution` is given it is also scaled and twisted there by the
/// share of the spine's length run.
#[allow(clippy::too_many_arguments)]
pub(super) fn law_loft(
    model: &mut Model,
    profile: &Shape,
    spine: &Shape,
    stations: &[SpineStation],
    law: &PipeLaw<'_>,
    evolution: Option<&evolving::Evolution>,
    exact_ends: bool,
    tolerance: f64,
    tol: Tolerances,
) -> OgeomResult<Built> {
    let rings: Vec<Shape> = match model.kind_of(profile)? {
        ShapeType::Face => model.ordered_children_of(profile)?,
        ShapeType::Wire => vec![profile.clone()],
        _ => ogeom_bail!(Construction, "a pipe sweeps a planar face or wire"),
    };
    if rings.len() > 1 {
        // Each hole sweeps its own solid under the same frames, cut from
        // the outer one. A ring that is a circle about the spine's start,
        // square to it, is carried onto itself by every frame: where the
        // section neither scales nor twists, it sweeps the tube the
        // rotation-minimizing frame does. Where the run is to end on its
        // sections exactly, that tube is built exactly down lines and arcs,
        // so two runs meeting at a mitre cut it from that plane in one
        // curve.
        let mut solids = Vec::with_capacity(rings.len());
        for ring in &rings {
            let tube = if exact_ends
                && evolution.is_none()
                && centred_circle(model, ring, &stations[0], tol)?
            {
                let disc = disc_of(model, profile, ring, &stations[0], tol)?;
                exact_legs(model, &disc, spine, false, tolerance, tol, None)?
            } else {
                None
            };
            solids.push(match tube {
                Some(tube) => tube.shape,
                None => {
                    law_loft(
                        model, ring, spine, stations, law, evolution, exact_ends, tolerance, tol,
                    )?
                    .shape
                }
            });
        }
        let mut shape = solids[0].clone();
        for hole in &solids[1..] {
            shape = ogeom_bool::cut(model, &shape, hole, tol)?.shape;
        }
        let mut history = History::new();
        history.generate(spine, shape.clone());
        history.generate(profile, shape.clone());
        return Ok(Built::new(shape, history));
    }
    let normals = law_normals(model, spine, stations, law, tolerance, tol)?;
    let start = station_frame(&stations[0], normals[0], tol)?;
    let mut kept: Vec<SpineStation> = Vec::with_capacity(stations.len());
    let mut kept_normals: Vec<Vector> = Vec::with_capacity(stations.len());
    for (station, normal) in stations.iter().zip(&normals) {
        if kept
            .last()
            .is_some_and(|p| p.at.distance(station.at) <= tol.confusion())
        {
            continue;
        }
        kept.push(*station);
        kept_normals.push(*normal);
    }
    // Between two stations the spine is read off its curve and the law
    // asked for its normal there, as at a station; the rotation-minimizing
    // and Frenet laws carry it from the station before.
    let walk = SpineWalk {
        curves: walk_curves(model, spine)?,
        stations: &kept,
        normals: &kept_normals,
    };
    let lengths = match evolution {
        Some(_) => Some(evolving::SpineLengths::of(&walk.curves, tol)?),
        None => None,
    };
    // The scale and twist at `s`, in the start frame's coordinates.
    let evolved = |s: f64| -> OgeomResult<Transform> {
        let (Some(evolution), Some(lengths)) = (evolution, &lengths) else {
            return Ok(Transform::IDENTITY);
        };
        #[allow(clippy::cast_precision_loss)]
        let last = (kept.len() - 1) as f64;
        let s = s.clamp(0.0, last);
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let j = s.floor() as usize;
        #[allow(clippy::cast_precision_loss)]
        let f = s - j as f64;
        let (edge, t) = if f <= 0.0 {
            (kept[j].edge, kept[j].t)
        } else {
            walk.place_between(j, f)
        };
        evolution.local(lengths.fraction(&walk.curves, edge, t, tol)?, tol)
    };
    let mut sections: Vec<Shape> = Vec::with_capacity(kept.len());
    for (i, (station, normal)) in kept.iter().zip(&kept_normals).enumerate() {
        let frame = station_frame(station, *normal, tol)?;
        #[allow(clippy::cast_precision_loss)]
        let local = evolved(i as f64)?;
        let motion = Transform::from_frame(&frame) * local * Transform::to_frame(&start);
        sections.push(moved_ring(model, &rings[0], &motion, tol)?);
    }
    let carried = matches!(law, PipeLaw::RotationMinimizing | PipeLaw::Frenet);
    let held: std::cell::RefCell<ogeom_core::FastMap<u64, Transform>> =
        std::cell::RefCell::default();
    let guide = guide_curves(model, law)?;
    let motion = |s: f64| -> OgeomResult<Transform> {
        if let Some(m) = held.borrow().get(&s.to_bits()) {
            return Ok(*m);
        }
        let (at, tangent, carried_normal) = walk.frame_at(s, (0, kept.len() - 1), tol)?;
        let here = SpineStation {
            at,
            tangent,
            ..kept[0]
        };
        let normal = if carried {
            carried_normal
        } else {
            law_normals_on(&guide, &[], &[here], law, tolerance, tol)?[0]
        };
        let frame = station_frame(&here, normal, tol)?;
        let m = Transform::from_frame(&frame) * evolved(s)? * Transform::to_frame(&start);
        held.borrow_mut().insert(s.to_bits(), m);
        Ok(m)
    };
    let mut built =
        loft_skinned_along(model, &sections, Some(&motion), exact_ends, tolerance, tol)?;
    built.history.generate(spine, built.shape.clone());
    built.history.generate(profile, built.shape.clone());
    Ok(built)
}

/// The frame normals a law gives at each station.
///
/// An auxiliary guide ending within `reach` of a station's plane (a
/// sketch's end in single precision) is taken to cross it, carried on
/// along its end tangent.
pub(crate) fn law_normals(
    model: &Model,
    spine: &Shape,
    stations: &[SpineStation],
    law: &PipeLaw<'_>,
    reach: f64,
    tol: Tolerances,
) -> OgeomResult<Vec<Vector>> {
    let spine_curves = match law {
        PipeLaw::Frenet => walk_curves(model, spine)?,
        _ => Vec::new(),
    };
    law_normals_on(
        &guide_curves(model, law)?,
        &spine_curves,
        stations,
        law,
        reach,
        tol,
    )
}

/// An auxiliary law's guide, each edge's curve and range in the guide's
/// order; nothing for any other law.
pub(super) fn guide_curves(
    model: &Model,
    law: &PipeLaw<'_>,
) -> OgeomResult<Vec<(ogeom_geom::Curve, (f64, f64))>> {
    let PipeLaw::Auxiliary { guide } = law else {
        return Ok(Vec::new());
    };
    let edges: Vec<Shape> = match model.kind_of(guide)? {
        ShapeType::Edge => vec![(*guide).clone()],
        ShapeType::Wire => model.ordered_children_of(guide)?,
        _ => ogeom_bail!(Construction, "an auxiliary spine is an edge or a wire"),
    };
    let mut curves = Vec::with_capacity(edges.len());
    for edge in &edges {
        curves.push(spine_curve_of(model, edge)?);
    }
    Ok(curves)
}

/// [`law_normals`], an auxiliary law's guide read already
/// ([`guide_curves`]), and for the Frenet law the spine's curves the
/// stations stand on ([`walk_curves`]).
pub(super) fn law_normals_on(
    curves: &[(ogeom_geom::Curve, (f64, f64))],
    spine_curves: &[WalkCurve],
    stations: &[SpineStation],
    law: &PipeLaw<'_>,
    reach: f64,
    tol: Tolerances,
) -> OgeomResult<Vec<Vector>> {
    match law {
        PipeLaw::SurfaceNormal(_) | PipeLaw::FaceNormal(_) => ogeom_bail!(
            Construction,
            "a support normal requires a certified spine on the support surface"
        ),
        // Carried by translation, the section has no frame turning with the
        // spine; the fixed pipe is built without stations.
        PipeLaw::Fixed => ogeom_bail!(
            Construction,
            "a fixed section keeps its own frame; it has no frame normals"
        ),
        PipeLaw::RotationMinimizing => Ok(rmf_normals(stations)),
        PipeLaw::Frenet => frenet_normals(stations, spine_curves, tol),
        PipeLaw::Binormal(b) => stations
            .iter()
            .map(|s| {
                let t = s.tangent;
                let b = b.vector() - t * b.vector().dot(t);
                if b.magnitude() <= tol.angular() {
                    ogeom_bail!(
                        Construction,
                        "the spine runs along the binormal at {:?}; no frame keeps it",
                        s.at
                    );
                }
                let n = (b / b.magnitude()).cross(t);
                Ok(n / n.magnitude())
            })
            .collect(),
        PipeLaw::Auxiliary { .. } => {
            let mut out = Vec::with_capacity(stations.len());
            let mut last: Option<Point> = None;
            for s in stations {
                let (p, t) = (s.at, s.tangent);
                // Where the guide crosses this station's plane: a sign
                // change of the height along each guide edge, refined; the
                // crossing nearest the last one found.
                let mut best: Option<Point> = None;
                for (curve, range) in curves {
                    const STEPS: u32 = 256;
                    let height = |u: f64| -> OgeomResult<(f64, Point)> {
                        let q = curve.point_at(u, tol)?;
                        Ok(((q - p).dot(t), q))
                    };
                    let at =
                        |k: u32| range.0 + (range.1 - range.0) * f64::from(k) / f64::from(STEPS);
                    let mut prev = height(at(0))?;
                    for k in 1..=STEPS {
                        let here = height(at(k))?;
                        if prev.0 == 0.0 || prev.0.signum() != here.0.signum() {
                            // A sample on the plane is the crossing itself.
                            let q = if prev.0 == 0.0 {
                                prev.1
                            } else {
                                let (mut lo, mut hi) = (at(k - 1), at(k));
                                let mut f_lo = prev.0;
                                for _ in 0..60 {
                                    let mid = f64::midpoint(lo, hi);
                                    let (f_mid, _) = height(mid)?;
                                    if f_mid.signum() == f_lo.signum() {
                                        lo = mid;
                                        f_lo = f_mid;
                                    } else {
                                        hi = mid;
                                    }
                                }
                                height(f64::midpoint(lo, hi))?.1
                            };
                            let near = last.unwrap_or(p);
                            if best.is_none_or(|b| q.distance(near) < b.distance(near)) {
                                best = Some(q);
                            }
                        }
                        prev = here;
                    }
                }
                if best.is_none() {
                    let near = last.unwrap_or(p);
                    for (curve, range) in curves {
                        for u in [range.0, range.1] {
                            let q = curve.point_at(u, tol)?;
                            let h = (q - p).dot(t);
                            if h.abs() > reach {
                                continue;
                            }
                            let d = curve.d1_at(u, tol)?;
                            let along = d.dot(t);
                            let onto = if along.abs() > tol.angular() * d.magnitude() {
                                q - d * (h / along)
                            } else {
                                q
                            };
                            // A tangent nearly in the plane carries the end
                            // far; the end itself is then as good.
                            let q = if onto.distance(q) <= 2.0 * reach {
                                onto
                            } else {
                                q
                            };
                            if best.is_none_or(|b| q.distance(near) < b.distance(near)) {
                                best = Some(q);
                            }
                        }
                    }
                }
                let Some(q) = best else {
                    ogeom_bail!(
                        Construction,
                        "the auxiliary spine does not cross the plane square to the \
                         spine at {p:?}"
                    );
                };
                last = Some(q);
                let toward = (q - p) - t * (q - p).dot(t);
                if toward.magnitude() <= tol.confusion() {
                    ogeom_bail!(
                        Construction,
                        "the auxiliary spine meets the spine at {p:?}; no direction \
                         points at it"
                    );
                }
                out.push(toward / toward.magnitude());
            }
            Ok(out)
        }
    }
}

/// The stations a law's skin is taken at: as many as the law's turning
/// asks, spread evenly along the spine.
pub(super) fn law_stations(
    model: &Model,
    spine: &Shape,
    stations: Vec<SpineStation>,
    law: &PipeLaw<'_>,
    tolerance: f64,
    tol: Tolerances,
) -> OgeomResult<Vec<SpineStation>> {
    // As many stations as the law's turning asks, spread evenly: the
    // skin takes its sections at even steps of its own parameter.
    let wanted = densified(model, spine, stations.clone(), law, tolerance, tol)?.len();
    // Shared out along the spine by length, so the spacing is the same
    // on every edge: the skin steps evenly along its whole run.
    let mut lengths: Vec<f64> = Vec::new();
    for pair in stations.windows(2) {
        let e = pair[1].edge;
        if lengths.len() <= e {
            lengths.resize(e + 1, 0.0);
        }
        if pair[0].edge == e {
            lengths[e] += pair[0].at.distance(pair[1].at);
        }
    }
    let total: f64 = lengths.iter().sum();
    #[allow(
        clippy::cast_precision_loss,
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss
    )]
    let share = |e: usize| -> u32 {
        let length = lengths.get(e).copied().unwrap_or(0.0);
        if total <= 0.0 {
            return 2;
        }
        ((wanted as f64 * length / total).ceil() as u32).max(2)
    };
    evenly_by(model, spine, stations, &share, false, tol)
}

/// The spine's own principal normal at `station`, read from the second
/// derivative of the curve it stands on (`curves`, by the station's
/// edge), agreeing in sense with `estimate`. `None` where the station does
/// not stand on that curve or the curve does not bend there.
fn exact_bend(
    curves: &[WalkCurve],
    station: &SpineStation,
    estimate: Vector,
    tol: Tolerances,
) -> Option<Vector> {
    let (curve, _, _) = curves.get(station.edge)?;
    let d = curve.derivatives_at(station.t, 2, tol).ok()?;
    let on = Point::new(d[0].x, d[0].y, d[0].z);
    if on.distance(station.at) > tol.confusion() {
        return None;
    }
    // The second derivative's part square to the tangent is the bend,
    // whichever way and at whatever pace the curve is walked.
    let t = station.tangent;
    let bend = d[2] - t * d[2].dot(t);
    let (m, speed) = (bend.magnitude(), d[1].magnitude());
    let curvature = m / (speed * speed);
    (speed > tol.confusion() && curvature > 1e-9 && bend.dot(estimate) > 0.0).then(|| bend / m)
}

/// The bend at station `i` read from its neighbours' tangents, `before`
/// and `after` it: the gate for whether the spine bends there at all, and
/// the direction where its curve does not give one ([`exact_bend`]). A
/// difference is centred on the station only where its neighbours stand
/// evenly about it, so at a walk's ends and where station spacing changes
/// it leans toward the wider step; the curve's own normal does not.
fn station_bend(
    stations: &[SpineStation],
    curves: &[WalkCurve],
    (before, i, after): (usize, usize, usize),
    tol: Tolerances,
) -> Option<Vector> {
    let dt = stations[after].tangent - stations[before].tangent;
    let t = stations[i].tangent;
    let bend = dt - t * dt.dot(t);
    let m = bend.magnitude();
    (m > tol.angular().max(1e-9))
        .then(|| exact_bend(curves, &stations[i], bend, tol).unwrap_or(bend / m))
}

/// Frenet normals: each station's frame turns with the spine's own
/// curvature, read from the curve each station stands on ([`station_bend`]).
/// Straight runs carry the last bending station's normal forward; a spine
/// that never bends has no Frenet frame at all and is refused by name.
pub(super) fn frenet_normals(
    stations: &[SpineStation],
    curves: &[WalkCurve],
    tol: Tolerances,
) -> OgeomResult<Vec<Vector>> {
    let mut normals: Vec<Option<Vector>> = Vec::with_capacity(stations.len());
    for i in 0..stations.len() {
        let around = (i.saturating_sub(1), i, (i + 1).min(stations.len() - 1));
        normals.push(station_bend(stations, curves, around, tol));
    }
    // Carry forward, then backward, so straight lead-ins take the first
    // bend's frame rather than none.
    let mut carried: Vec<Vector> = Vec::with_capacity(stations.len());
    let mut last: Option<Vector> = None;
    for n in &normals {
        if let Some(n) = n {
            last = Some(*n);
        }
        carried.push(last.unwrap_or(Vector::new(0.0, 0.0, 0.0)));
    }
    let mut ahead: Option<Vector> = None;
    for i in (0..stations.len()).rev() {
        if let Some(n) = normals[i] {
            ahead = Some(n);
        } else if carried[i].magnitude() < 0.5
            && let Some(n) = ahead
        {
            carried[i] = n;
        }
    }
    if carried.iter().any(|n| n.magnitude() < 0.5) {
        ogeom_bail!(
            Construction,
            "a straight spine has no Frenet frame; use the \
             rotation-minimizing default"
        );
    }
    Ok(carried)
}

/// Frenet normals round a closed loop: each station's bend read from its
/// neighbours across the join as well, so the field is periodic. A loop
/// with a straight stretch carries the last bend's normal through it, as
/// the open form does; a loop that never bends has no Frenet frame.
pub(super) fn frenet_normals_closed(
    stations: &[SpineStation],
    curves: &[WalkCurve],
    tol: Tolerances,
) -> OgeomResult<Vec<Vector>> {
    let n = stations.len();
    let mut normals: Vec<Option<Vector>> = Vec::with_capacity(n);
    for i in 0..n {
        normals.push(station_bend(
            stations,
            curves,
            ((i + n - 1) % n, i, (i + 1) % n),
            tol,
        ));
    }
    let Some(first_bend) = normals.iter().position(Option::is_some) else {
        ogeom_bail!(
            Construction,
            "a straight spine has no Frenet frame; use the \
             rotation-minimizing default"
        );
    };
    // Carry forward round the loop from the first bend, so a straight
    // stretch anywhere takes the bend behind it.
    let mut carried: Vec<Vector> = vec![Vector::new(0.0, 0.0, 0.0); n];
    let mut last = normals[first_bend].unwrap_or_else(|| unreachable!());
    for k in 0..n {
        let i = (first_bend + k) % n;
        if let Some(bend) = normals[i] {
            last = bend;
        }
        carried[i] = last;
    }
    Ok(carried)
}
