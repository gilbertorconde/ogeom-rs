//! The circular pipe along a free-form spine, skinned, and the walk of a spine's legs.

use super::*;

/// Sweep a circular profile along a free-form spine, skinned.
///
/// Frames along the spine are rotation-minimizing (the double-reflection
/// construction), so the tube neither twists nor kinks where the spine
/// bends; the skin holds the tube to `tolerance`, measured between its
/// stations and round its circles as well as at the samples and refined
/// where it misses, and the caps sit perpendicular to the spine's ends.
///
/// A wire of several edges, open or closed, is the [`make_pipe_shell`] of
/// the disc square to its start under the rotation-minimizing frame, its
/// sharp corners mitred: each line and arc leg swept exactly where that
/// path sweeps it so, the rest held to `tolerance`.
///
/// History as [`make_pipe`]'s: each spine edge generates the walls swept
/// along it and their seams, each spine vertex the edges where its
/// edges' walls meet, and the spine's end vertices the caps.
///
/// # Errors
///
/// As [`make_pipe`], plus [`OgeomError::NotDone`](ogeom_core::OgeomError::NotDone) if
/// the skin cannot reach the
/// tolerance; along a wire, as [`make_pipe_shell`].
pub fn make_pipe_skinned(
    model: &mut Model,
    spine: &Shape,
    radius: f64,
    tolerance: f64,
    tol: Tolerances,
) -> OgeomResult<Built> {
    let built = pipe_skinned_of_radius(model, spine, radius, tolerance, tol)?;
    let placed = placed_path(model, spine, tol)?;
    traced::traced_tube(model, built, &placed, spine, radius, tolerance, tol)
}

/// [`make_pipe_skinned`] with its records as the construction made them.
fn pipe_skinned_of_radius(
    model: &mut Model,
    spine: &Shape,
    radius: f64,
    tolerance: f64,
    tol: Tolerances,
) -> OgeomResult<Built> {
    if !radius.is_finite() || radius <= tol.confusion() {
        ogeom_bail!(Construction, "a pipe of radius {radius} holds nothing");
    }
    // The spine is swept where it stands.
    let placed = placed_path(model, spine, tol)?;
    if placed != *spine {
        let mut built = pipe_skinned_of_radius(model, &placed, radius, tolerance, tol)?;
        built.history.generate(spine, built.shape.clone());
        return Ok(built);
    }
    if model.kind_of(spine)? == ShapeType::Wire {
        let edges = model.ordered_children_of(spine)?;
        if let [edge] = edges.as_slice() {
            let mut built = pipe_skinned_of_radius(model, edge, radius, tolerance, tol)?;
            built.history.generate(spine, built.shape.clone());
            return Ok(built);
        }
        let disc = disc_at_start(model, spine, &edges, radius, tol)?;
        let built = pipe_shell_plain(model, &disc, spine, tolerance, tol)?;
        let mut history = History::new();
        history.generate(spine, built.shape.clone());
        return Ok(Built::new(built.shape, history));
    }
    let (curve, range) = {
        let Some(data) = model.node(spine).and_then(|n| n.data().as_edge()) else {
            ogeom_bail!(Construction, "a pipe runs along an edge");
        };
        let Some(EdgeRepr::Curve3d { curve, range, .. }) = data.curve3d() else {
            ogeom_bail!(Construction, "the spine has no curve");
        };
        let Some(geometry) = model.geometry().curve(*curve) else {
            ogeom_bail!(Dangling, "curve is not in this model");
        };
        (geometry.clone(), *range)
    };
    // The skin starts from 33 stations; the frame is carried along 64
    // times as many, so the frame between stations turns smoothly enough
    // for the fit refining between them.
    const STATIONS: usize = 33;
    const FRAMES: usize = 64 * (STATIONS - 1) + 1;
    const AROUND: usize = 40;
    let mut stations: Vec<SpineStation> = Vec::with_capacity(FRAMES);
    for i in 0..FRAMES {
        #[allow(clippy::cast_precision_loss)]
        let t = range.0 + (range.1 - range.0) * (i as f64) / ((FRAMES - 1) as f64);
        let p = curve.point_at(t, tol)?;
        let d = curve.d1_at(t, tol)?;
        let m = d.magnitude();
        if m <= tol.confusion() {
            ogeom_bail!(Construction, "the spine is degenerate at {t}");
        }
        stations.push(SpineStation {
            at: p,
            tangent: d / m,
            edge: 0,
            t,
        });
    }
    let normals = rmf_normals(&stations);
    // The tube anywhere: the circle about the spine point at `t`, in the
    // frame carried one rotation-minimizing step from the frame station
    // behind, `u` the fraction of a turn. At a station that is the
    // station's own frame, so the tube runs continuously through every
    // station.
    let tube = |u: f64, t: f64| -> OgeomResult<Point> {
        let k = stations.partition_point(|s| s.t <= t).clamp(1, FRAMES) - 1;
        let p = curve.point_at(t, tol)?;
        let d = curve.d1_at(t, tol)?;
        let m = d.magnitude();
        if m <= tol.confusion() {
            ogeom_bail!(Construction, "the spine is degenerate at {t}");
        }
        let tangent = d / m;
        let x = rmf_step(stations[k].at, stations[k].tangent, normals[k], p, tangent);
        let y = tangent.cross(x);
        let ang = core::f64::consts::TAU * u;
        Ok(p + (x * ang.cos() + y * ang.sin()) * radius)
    };
    let fraction = |i: usize, n: usize| -> f64 {
        #[allow(clippy::cast_precision_loss, reason = "a small count")]
        let f = i as f64 / n as f64;
        f
    };
    let us: Vec<f64> = (0..=AROUND).map(|a| fraction(a, AROUND)).collect();
    let vs: Vec<f64> = stations.iter().step_by(64).map(|s| s.t).collect();
    let rows = vs
        .iter()
        .map(|&t| us[..AROUND].iter().map(|&u| tube(u, t)).collect())
        .collect::<OgeomResult<Vec<Vec<Point>>>>()?;
    let skin = Skin {
        rows,
        round: true,
        by_spacing: false,
        traced: Some(Traced {
            // The end of the way round is its start, to the bit, so the
            // seam closes exactly.
            point: Box::new(move |u, t| tube(if u >= 1.0 { 0.0 } else { u }, t)),
            sampling: ogeom_geom::fit::Sampling {
                us,
                vs,
                between: (true, true),
                closed_v: false,
                most: 512,
            },
        }),
        carried: None,
    };
    let mut built = skinned_solid(
        model,
        &skin,
        (
            EndCap::Plane(-stations[0].tangent),
            EndCap::Plane(stations[FRAMES - 1].tangent),
        ),
        tolerance,
        tol,
    )?;
    built.history.generate(spine, built.shape.clone());
    state_new_gaps(model, std::slice::from_ref(spine), &built.shape, tol)?;
    Ok(built)
}

/// One profile wire's closed shell round the spine: smooth wires skin as a
/// single closed face, faceted ones as one ring strip per facet.
///
/// `carried(s, (a, b))` is the point `(a, b)` of the profile, in the start
/// frame, at `s` along the way round `stations`: the first station's frame
/// again at the last.
#[allow(clippy::too_many_arguments, reason = "one frame, spelled out")]
pub(super) fn closed_loop_shell(
    model: &mut Model,
    profile_loop: &Shape,
    edges: &[Shape],
    smooth: bool,
    stations: &[SpineStation],
    carried: &dyn Fn(f64, (f64, f64)) -> OgeomResult<Point>,
    frame0: (Point, Vector),
    tolerance: f64,
    tol: Tolerances,
) -> OgeomResult<Shape> {
    const AROUND: usize = 40;
    let (origin, x0) = frame0;
    let t0 = stations[0].tangent;
    let y0 = t0.cross(x0);
    // The way round runs from the first station to its return home, the
    // last of the walk's stations.
    let home = stations.len() - 1;
    if !smooth {
        // A faceted profile: one ring strip per profile edge; a fit cannot
        // speak a corner, so each facet gets its own v-closed skin and the
        // strips sew along the corner loops they share within tolerance.
        const ALONG_EDGE: usize = 8;
        // Outward for a ring strip means away from the spine's own line,
        // not from the loop's centroid: a ring's inner side *faces* the
        // centroid. The hint is the station the strip's midpoint rides.
        let mid_station = stations[stations.len() / 2].at;
        let mut faces = Vec::with_capacity(edges.len());
        // Each corner loop is one rail edge shared by the two strips that
        // meet along it, the wrap included.
        let mut rails: Vec<Option<Shape>> = vec![None; edges.len()];
        for (index, edge) in edges.iter().enumerate() {
            let (curve, range) = spine_curve_of(model, edge)?;
            let reversed = edge.orientation() == ogeom_topo::Orientation::Reversed;
            // rows[j = station][i = across the facet]: each column one
            // point of the edge, at a fraction of its parameter range,
            // carried through the stations.
            let skin = Skin::swept(
                |f, s| {
                    let t = if reversed {
                        range.1 - (range.1 - range.0) * f
                    } else {
                        range.0 + (range.1 - range.0) * f
                    };
                    let p = curve.point_at(t, tol)?;
                    carried(s, ((p - origin).dot(x0), (p - origin).dot(y0)))
                },
                fractions(ALONG_EDGE),
                (0, home),
                false,
            )?;
            let next = (index + 1) % edges.len();
            let shared = [rails[index].clone(), rails[next].clone()];
            let (face, rail0, rail1) = skinned_ring_strip(
                model,
                &skin,
                mid_station,
                [shared[0].as_ref(), shared[1].as_ref()],
                tolerance,
                tol,
            )?;
            rails[index] = Some(rail0);
            rails[next] = Some(rail1);
            faces.push(face);
        }
        let sewn = sew(model, &faces, tol)?;
        if sewn.shells.len() != 1 || !ogeom_algo::is_shell_closed(model, &sewn.shells[0])? {
            if diag::enabled(Channel::Sweep) {
                use ogeom_geom::Curve3d as _;
                ogeom_core::diag!(
                    Channel::Sweep,
                    "RING: {} shells from {} strips",
                    sewn.shells.len(),
                    faces.len()
                );
                for shell in &sewn.shells {
                    for edge in ogeom_topo::explore_unique(model, shell, ShapeType::Edge)? {
                        let mut uses = 0;
                        for f in explore(model, shell, Filter::OfType(ShapeType::Face))? {
                            for w in model.children_of(&f)? {
                                for e in model.children_of(&w)? {
                                    if e.node() == edge.node() {
                                        uses += 1;
                                    }
                                }
                            }
                        }
                        if uses == 1
                            && let Some(d) = model.node(&edge).and_then(|n| n.data().as_edge())
                            && let Some(ogeom_topo::EdgeRepr::Curve3d { curve, range, .. }) =
                                d.curve3d()
                            && let Some(g) = model.geometry().curve(*curve)
                        {
                            ogeom_core::diag!(
                                Channel::Sweep,
                                "RING open edge tol {:.2e}: {:?} -> {:?}",
                                d.tolerance.get(),
                                g.point_at(range.0, tol)?,
                                g.point_at(range.1, tol)?
                            );
                        }
                    }
                }
            }
            ogeom_bail!(Construction, "the faceted ring did not close");
        }
        return Ok(sewn.shells[0].clone());
    }
    // Each column one point of the profile, read by arc length round it,
    // carried through the stations.
    let around = section_loop(model, profile_loop, None, tol)?;
    let skin = Skin::swept(
        |f, s| {
            let p = around.at(f);
            carried(s, ((p - origin).dot(x0), (p - origin).dot(y0)))
        },
        fractions(AROUND),
        (0, home),
        true,
    )?;
    closed_skinned_shell(model, &skin, tolerance, tol)
}

/// One profile wire's closed shell round the spine where the twist brings
/// the section home turned by part of a turn, onto itself by its own
/// symmetry: `carried` at the last station reads the section turned by the
/// whole twist, and `share(s)` is the share of the twist turned by `s`.
///
/// A faceted wire's edges each sweep a strip open at both ends, from the
/// edge at the first station to where it comes home: on another edge of
/// the wire, the next edge on the next, so the strips close on one
/// another, each edge at the start the end of the strip that lands on it.
/// A smooth wire (one closed edge) is read from a point that slides round
/// it as the section turns, by the share of the turn that carries its
/// start onto where its start comes home, so every column of the skin
/// comes home to itself and the skin closes as an untwisted one does.
///
/// Where the wire's image at home is not the wire itself, edge onto edge
/// (or for a smooth wire the curve onto itself, slid), the twist is
/// refused by name.
#[allow(clippy::too_many_arguments, reason = "one frame, spelled out")]
pub(super) fn turned_loop_shell(
    model: &mut Model,
    edges: &[Shape],
    smooth: bool,
    stations: &[SpineStation],
    carried: &dyn Fn(f64, (f64, f64)) -> OgeomResult<Point>,
    share: &dyn Fn(f64) -> OgeomResult<f64>,
    frame0: (Point, Vector),
    tolerance: f64,
    tol: Tolerances,
) -> OgeomResult<Shape> {
    const ALONG_EDGE: usize = 8;
    const AROUND: usize = 40;
    // Samples each edge's image is checked at.
    const CHECKED: usize = 32;
    let refused = || -> OgeomResult<Shape> {
        ogeom_bail!(
            Construction,
            "a twist round a closed spine is a whole number of turns, or a part of one \
             the section's symmetry brings home onto itself; this section comes home \
             turned off itself"
        )
    };
    let (origin, x0) = frame0;
    let y0 = stations[0].tangent.cross(x0);
    let flat = |p: Point| ((p - origin).dot(x0), (p - origin).dot(y0));
    let home = stations.len() - 1;
    #[allow(clippy::cast_precision_loss, reason = "a station count")]
    let end = home as f64;
    let near = tol.confusion();
    // Each edge read as the wire walks it, by a fraction of its range.
    let mut walked: Vec<(Curve, (f64, f64), bool)> = Vec::with_capacity(edges.len());
    for edge in edges {
        let (curve, range) = spine_curve_of(model, edge)?;
        let reversed = edge.orientation() == ogeom_topo::Orientation::Reversed;
        walked.push((curve, range, reversed));
    }
    let at = |e: usize, f: f64| -> OgeomResult<Point> {
        let (curve, range, reversed) = &walked[e];
        let t = if *reversed {
            range.1 - (range.1 - range.0) * f
        } else {
            range.0 + (range.1 - range.0) * f
        };
        curve.point_at(t, tol)
    };
    let mid = stations[home / 2].at;
    #[allow(clippy::cast_precision_loss, reason = "a small count")]
    let checked = |k: usize| k as f64 / CHECKED as f64;

    if smooth {
        // The fraction round the curve its start comes home at.
        let (curve, range, reversed) = &walked[0];
        let span = range.1 - range.0;
        let target = carried(end, flat(at(0, 0.0)?))?;
        let found = ogeom_algo::project_on_curve(curve, target, 4 * CHECKED, tol)?;
        if found.distance > near {
            return refused();
        }
        let slide = if *reversed {
            (range.1 - found.parameter) / span
        } else {
            (found.parameter - range.0) / span
        }
        .rem_euclid(1.0);
        let round = |e: usize, f: f64| at(e, f.rem_euclid(1.0));
        for k in 0..CHECKED {
            let f = checked(k);
            if carried(end, flat(round(0, f)?))?.distance(round(0, f + slide)?) > near {
                return refused();
            }
        }
        let skin = Skin::swept(
            |f, s| carried(s, flat(round(0, f - slide * share(s)?)?)),
            fractions(AROUND),
            (0, home),
            true,
        )?;
        return closed_skinned_shell(model, &skin, tolerance, tol);
    }

    // Where each edge comes home: on the edge whose start its start comes
    // home at, each next edge on the next, the image lying on it.
    let n = edges.len();
    let starts: Vec<Point> = (0..n).map(|e| at(e, 0.0)).collect::<OgeomResult<_>>()?;
    let first = carried(end, flat(starts[0]))?;
    let Some(onto) = (0..n).find(|&j| starts[j].distance(first) <= near) else {
        return refused();
    };
    let lands: Vec<usize> = (0..n).map(|i| (i + onto) % n).collect();
    for i in 0..n {
        if carried(end, flat(starts[i]))?.distance(starts[lands[i]]) > near {
            return refused();
        }
        let (curve, range, _) = &walked[lands[i]];
        let (lo, hi) = (range.0.min(range.1), range.0.max(range.1));
        for k in 0..=CHECKED {
            let image = carried(end, flat(at(i, checked(k))?))?;
            let found = ogeom_algo::project_on_curve(curve, image, CHECKED, tol)?;
            let inside = found.parameter >= lo - tol.parametric()
                && found.parameter <= hi + tol.parametric();
            if !inside || found.distance > near {
                return refused();
            }
        }
    }
    let corners: Vec<Shape> = starts
        .iter()
        .map(|p| -> OgeomResult<Shape> {
            Ok(model.add_vertex(VertexData::new_in(carried(0.0, flat(*p))?, tol)))
        })
        .collect::<OgeomResult<_>>()?;
    // Each edge at the start is one edge, the bottom of its own strip and
    // the top of the strip landing on it; each corner's path one rail, the
    // end of one strip and the start of the next.
    let mut bottoms: Vec<Option<Shape>> = vec![None; n];
    let mut rails: Vec<Option<Shape>> = vec![None; n];
    let mut faces = Vec::with_capacity(n);
    for i in 0..n {
        let next = (i + 1) % n;
        let (j, j_next) = (lands[i], lands[next]);
        let skin = Skin::swept(
            |f, s| carried(s, flat(at(i, f)?)),
            fractions(ALONG_EDGE),
            (0, home),
            false,
        )?;
        // A border is adopted by projecting it onto this strip from its
        // start; where that start is a corner the strip holds twice (the
        // strip landing beside the edge it left), the projection cannot
        // tell the two apart, and the border is fitted afresh and sewn.
        let at_corner = [i, next, j, j_next];
        let twice = |c: usize| at_corner.iter().filter(|k| **k == c).count() > 1;
        let shared = [
            (bottoms[i].as_ref(), i),
            (bottoms[j].as_ref(), j),
            (rails[i].as_ref(), i),
            (rails[next].as_ref(), next),
        ]
        .map(|(edge, start)| edge.filter(|_| !twice(start)));
        let strip = skinned_strip(
            model,
            &skin,
            (&corners[i], &corners[next], &corners[j], &corners[j_next]),
            shared,
            mid,
            false,
            tolerance,
            tol,
        )?;
        bottoms[i].get_or_insert(strip.bottom);
        bottoms[j].get_or_insert(strip.top);
        rails[i].get_or_insert(strip.rail0);
        rails[next].get_or_insert(strip.rail1);
        faces.push(strip.face);
    }
    let sewn = sew(model, &faces, tol)?;
    if sewn.shells.len() != 1 || !ogeom_algo::is_shell_closed(model, &sewn.shells[0])? {
        ogeom_bail!(Construction, "the turned faceted ring did not close");
    }
    Ok(sewn.shells[0].clone())
}

/// Rotation-minimizing normals along the stations from the default first
/// normal, as [`ogeom_algo::frames::carry_normals`] carries them: shared by
/// every sweep that must not twist where its spine bends.
pub(super) fn rmf_normals(stations: &[SpineStation]) -> Vec<Vector> {
    frames::carry_normals(stations, frames::default_start_normal(stations[0].tangent))
}

/// A leg's generators, evaluated anywhere: the spine's own curve between
/// stations with the rotation-minimizing normal carried one step from the
/// station behind (turned to meet the next station's normal where the law
/// differs from that step), and a straight extension past either end in
/// the end frame: the surface a mitre trims against. Parameters are
/// station indices; a unit beyond an end is one station spacing.
pub(super) struct SpineWalk<'a> {
    pub(super) curves: Vec<WalkCurve>,
    pub(super) stations: &'a [SpineStation],
    pub(super) normals: &'a [Vector],
}

/// A spine edge's curve, range and whether it is travelled reversed.
pub(super) type WalkCurve = (ogeom_geom::Curve, (f64, f64), bool);

/// Every spine edge as a [`WalkCurve`], in the spine's order.
pub(super) fn walk_curves(model: &Model, spine: &Shape) -> OgeomResult<Vec<WalkCurve>> {
    let edges: Vec<Shape> = match model.kind_of(spine)? {
        ShapeType::Edge => vec![spine.clone()],
        _ => model.ordered_children_of(spine)?,
    };
    let mut out = Vec::with_capacity(edges.len());
    for edge in &edges {
        let (curve, range) = spine_curve_of(model, edge)?;
        out.push((
            curve,
            range,
            edge.orientation() == ogeom_topo::Orientation::Reversed,
        ));
    }
    Ok(out)
}

/// Where two legs' generators for one profile point meet at a corner: the
/// point, each leg's parameter, and how far the two generators actually
/// miss each other (zero when the corner turns in the plane).
pub(super) struct CornerJoin {
    pub(super) at: Point,
    pub(super) s1: f64,
    pub(super) s2: f64,
    pub(super) gap: f64,
}

impl SpineWalk<'_> {
    /// The spine edge and its parameter a fraction `f` of the way from
    /// station `j` to the next: the next station's edge, walked from the
    /// station on it or from the edge's start.
    pub(super) fn place_between(&self, j: usize, f: f64) -> (usize, f64) {
        let st = self.stations;
        let edge = st[j + 1].edge;
        let (_, range, reversed) = &self.curves[edge];
        let t_from = if st[j].edge == edge {
            st[j].t
        } else if *reversed {
            range.1
        } else {
            range.0
        };
        (edge, t_from + (st[j + 1].t - t_from) * f)
    }

    /// The spine point, unit tangent and frame normal at `s` within the run
    /// `(rs, re)`.
    pub(super) fn frame_at(
        &self,
        s: f64,
        (rs, re): (usize, usize),
        tol: Tolerances,
    ) -> OgeomResult<(Point, Vector, Vector)> {
        let st = self.stations;
        let at = |i: usize| (st[i].at, st[i].tangent, self.normals[i]);
        #[allow(clippy::cast_precision_loss)]
        let (rsf, ref_) = (rs as f64, re as f64);
        if s <= rsf {
            let (p, t, n) = at(rs);
            let h = st[rs].at.distance(st[(rs + 1).min(re)].at);
            return Ok((p + t * ((s - rsf) * h), t, n));
        }
        if s >= ref_ {
            let (p, t, n) = at(re);
            let h = st[re].at.distance(st[re.saturating_sub(1).max(rs)].at);
            return Ok((p + t * ((s - ref_) * h), t, n));
        }
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let j = s.floor() as usize;
        #[allow(clippy::cast_precision_loss)]
        let f = s - j as f64;
        if f <= 0.0 {
            return Ok(at(j));
        }
        let (edge, t) = self.place_between(j, f);
        let (curve, _, reversed) = &self.curves[edge];
        let p = curve.point_at(t, tol)?;
        let d = curve.d1_at(t, tol)?;
        let m = d.magnitude();
        if m <= tol.confusion() {
            ogeom_bail!(Construction, "the spine is degenerate at {t}");
        }
        let tangent = if *reversed { -(d / m) } else { d / m };
        let n = rmf_step(st[j].at, st[j].tangent, self.normals[j], p, tangent);
        // A law whose normals are not carried by this step (Frenet, or a
        // ring's twist spread round it) turns from the carried normal by
        // the angle it reaches at the next station, a share of it in
        // proportion to the way there, so the frame meets both stations.
        let carried = rmf_step(
            st[j].at,
            st[j].tangent,
            self.normals[j],
            st[j + 1].at,
            st[j + 1].tangent,
        );
        let ahead = self.normals[j + 1];
        let turn = carried
            .cross(ahead)
            .dot(st[j + 1].tangent)
            .atan2(carried.dot(ahead));
        if turn == 0.0 {
            return Ok((p, tangent, n));
        }
        let phi = turn * f;
        let n = n * phi.cos() + tangent.cross(n) * phi.sin();
        let n = n - tangent * n.dot(tangent);
        Ok((p, tangent, n / n.magnitude()))
    }

    /// The generator of profile point `(a, b)` at `s` within the run.
    pub(super) fn generator(
        &self,
        s: f64,
        run: (usize, usize),
        (a, b): (f64, f64),
        tol: Tolerances,
    ) -> OgeomResult<Point> {
        let (p, t, x) = self.frame_at(s, run, tol)?;
        let y = t.cross(x);
        Ok(p + x * a + y * b)
    }

    /// Where the generators of one profile point on the leg `before` and
    /// the leg `after` a corner meet: Gauss-Newton on both parameters from
    /// the corner itself, minimising the distance between the two.
    pub(super) fn join(
        &self,
        before: (usize, usize),
        after: (usize, usize),
        ab: (f64, f64),
        tol: Tolerances,
    ) -> OgeomResult<CornerJoin> {
        const STEP: f64 = 1e-4;
        #[allow(clippy::cast_precision_loss)]
        let (mut s1, mut s2) = (before.1 as f64, after.0 as f64);
        for _ in 0..60 {
            let g1 = self.generator(s1, before, ab, tol)?;
            let g2 = self.generator(s2, after, ab, tol)?;
            let f = g1 - g2;
            let d1 = (self.generator(s1 + STEP, before, ab, tol)?
                - self.generator(s1 - STEP, before, ab, tol)?)
                / (2.0 * STEP);
            let d2 = (self.generator(s2 + STEP, after, ab, tol)?
                - self.generator(s2 - STEP, after, ab, tol)?)
                / (2.0 * STEP);
            let (a11, a12, a22) = (d1.dot(d1), -d1.dot(d2), d2.dot(d2));
            let (b1, b2) = (-f.dot(d1), f.dot(d2));
            let det = a11 * a22 - a12 * a12;
            if det.abs() <= 1e-30 {
                break;
            }
            let e1 = (b1 * a22 - a12 * b2) / det;
            let e2 = (a11 * b2 - a12 * b1) / det;
            s1 += e1;
            s2 += e2;
            if e1.abs().max(e2.abs()) <= 1e-12 {
                break;
            }
        }
        let g1 = self.generator(s1, before, ab, tol)?;
        let g2 = self.generator(s2, after, ab, tol)?;
        Ok(CornerJoin {
            at: g1.midpoint(g2),
            s1,
            s2,
            gap: g1.distance(g2),
        })
    }
}
