//! Sweeps about an axis: the helical sweep and the revolution up to faces.

use super::*;

/// What a helical sweep fits each of its walls to: a hundred times the
/// confusion, which a quarter turn's strip reaches.
pub(crate) fn helical_fit_target(tol: Tolerances) -> f64 {
    tol.confusion() * 100.0
}

/// Straight profile edges two helical sweeps share, and the walls fitted
/// for them: a sweep whose profile holds one of the named edges, or one a
/// whole number of turns on from it, builds that edge's wall on the very
/// surface an earlier sweep fitted for it, where it has one for the same
/// stretch of the turn under the same screw: the same axis, pitch, hand
/// and taper, to the bit. Two solids then meet along that wall on one
/// surface, to the bit, rather than on two fits of it a fit apart.
pub(crate) struct SharedStrips {
    named: Vec<[Point; 2]>,
    fitted: Vec<SharedStrip>,
}

/// One wall a sweep fitted for a named edge: the screw that swept it; the
/// edge's ends in the profile, the wall's run from first to second end;
/// the stretch of the turn it spans; its surface and the error that holds
/// to.
struct SharedStrip {
    screw: Screw,
    ends: [Point; 2],
    span: (f64, f64),
    surface: ogeom_geom::BSplineSurface,
    error: f64,
}

/// A helical sweep's motion: its axis, and its pitch, hand and taper per
/// turn.
#[derive(Clone, Copy, PartialEq)]
struct Screw {
    axis: ogeom_math::Axis,
    pitch: f64,
    left_handed: bool,
    taper_per_turn: f64,
}

impl SharedStrips {
    /// The straight profile edges, each by its two ends, to be shared.
    pub(crate) fn new(named: Vec<[Point; 2]>) -> Self {
        Self {
            named,
            fitted: Vec::new(),
        }
    }
}

/// Sweep a planar profile along a helix about `axis`: a screw motion,
/// every point of the profile running its own helix. The thread and spring
/// operation, with the profile in a plane through the axis; a profile in
/// any other plane clear of the axis (square to it, a ramp or a stair's
/// tread) climbs the same way.
///
/// `pitch` is the advance per turn along `axis`, `turns` how far the
/// profile turns, `left_handed` turns it the other way about the axis for
/// the same advance, and `taper_per_turn` moves every point away from the
/// axis by that much per turn (a conical helix; zero for a cylindrical
/// one). A pitch of zero with a taper is a flat spiral, every point
/// turning in its plane square to the axis while moving out. The walls are
/// fitted through each profile edge's exact screw images; the caps are the
/// profile where it starts and where it ends.
///
/// The profile may be a shell or compound of planar faces in one plane, as
/// [`sweep_each_face`](ogeom_algo::sweep_each_face) takes them: faces apart
/// sweep into a compound of solids, and an edge two faces share sweeps one
/// wall between their solids, glued into a compsolid. One turn on, the
/// profile must clear itself: no face may meet itself, or another face,
/// any whole number of turns on within `turns`. Faces at different radii
/// may so stack past the pitch along the axis.
///
/// The history records each profile edge as generating the walls it
/// swept and each profile vertex the edges of its path; the caps carry
/// `SWEEP_BOTTOM` and `SWEEP_TOP` derived from the profile.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if
/// the profile is not a planar face or a profile of several as above,
/// meets the axis, would meet itself one
/// turn on (a face's extent along the axis is not less than the pitch, or
/// for a flat spiral its extent away from the axis not less than the
/// taper), has a face that meets another a whole number of turns on, is
/// carried partly forward through its own plane and partly back, or tapers
/// onto the axis; if a taper is asked of a profile whose plane neither
/// holds the axis nor stands square to it; if `turns` is not positive,
/// `pitch` is negative, or both `pitch` and the taper are zero.
/// [`OgeomError::NotDone`](ogeom_core::OgeomError::NotDone) if a wall
/// cannot be fitted.
#[allow(clippy::too_many_arguments)]
pub fn make_helical_sweep(
    model: &mut Model,
    profile: &Shape,
    axis: ogeom_math::Axis,
    pitch: f64,
    turns: f64,
    left_handed: bool,
    taper_per_turn: f64,
    tol: Tolerances,
) -> OgeomResult<Built> {
    make_helical_sweep_sharing(
        model,
        profile,
        axis,
        (pitch, turns, left_handed, taper_per_turn),
        &mut SharedStrips::new(Vec::new()),
        tol,
    )
}

#[cfg(test)]
thread_local! {
    /// How many walls this thread's helical sweeps cut out of a run's one
    /// fit.
    static RUN_WALLS: core::cell::Cell<usize> = const { core::cell::Cell::new(0) };
}

/// `f` run, with how many walls its helical sweeps cut out of a run's one
/// fit.
#[cfg(test)]
pub(crate) fn counting_run_walls<T>(f: impl FnOnce() -> T) -> (T, usize) {
    struct Restore(usize);
    impl Drop for Restore {
        fn drop(&mut self) {
            RUN_WALLS.with(|count| count.set(self.0));
        }
    }
    let _restore = Restore(RUN_WALLS.with(|count| count.replace(0)));
    let out = f();
    (out, RUN_WALLS.with(core::cell::Cell::get))
}

/// [`make_helical_sweep`], the walls of `shared`'s named edges built on
/// the surfaces an earlier sweep with the same screw fitted for them, and
/// those it fits itself kept for the next. The screw is `(pitch, turns,
/// left_handed, taper_per_turn)`.
#[allow(clippy::too_many_lines)]
pub(crate) fn make_helical_sweep_sharing(
    model: &mut Model,
    profile: &Shape,
    axis: ogeom_math::Axis,
    (pitch, turns, left_handed, taper_per_turn): (f64, f64, bool, f64),
    shared: &mut SharedStrips,
    tol: Tolerances,
) -> OgeomResult<Built> {
    if !(pitch.is_finite() && pitch >= 0.0) || !(turns.is_finite() && turns > 0.0) {
        ogeom_bail!(
            Construction,
            "a helical sweep needs a pitch of zero or more and a positive turn count; \
             got {pitch} and {turns}"
        );
    }
    if !taper_per_turn.is_finite() {
        ogeom_bail!(Construction, "a taper of {taper_per_turn} is not a length");
    }
    let flat = pitch <= tol.confusion();
    if flat && taper_per_turn.abs() <= tol.confusion() {
        ogeom_bail!(
            Construction,
            "a helical sweep with no pitch and no taper turns the profile onto itself"
        );
    }
    if matches!(
        model.kind_of(profile)?,
        ShapeType::Shell | ShapeType::Compound
    ) {
        // Each face clears itself a turn on (its own sweep checks that),
        // and every other face as well.
        if turns > 1.0 {
            faces_clear_each_other(model, profile, axis, pitch, turns, taper_per_turn, tol)?;
        }
        return ogeom_algo::sweep_each_face(model, profile, Some(axis), tol, |model, face| {
            make_helical_sweep_sharing(
                model,
                face,
                axis,
                (pitch, turns, left_handed, taper_per_turn),
                shared,
                tol,
            )
        });
    }
    if model.kind_of(profile)? != ShapeType::Face {
        ogeom_bail!(
            Construction,
            "a helical sweep sweeps a planar face, or a shell or compound of them"
        );
    }
    let Some(plane) = ogeom_algo::find_plane(model, profile, tol)? else {
        ogeom_bail!(Construction, "a helical sweep sweeps a planar face");
    };
    let z = axis.direction.vector();
    let n = plane.normal().vector();
    let holds_axis = n.dot(z).abs() <= tol.angular()
        && plane.distance_to(axis.location) <= tol.confusion() * 100.0;
    let level = (n.dot(z).abs() - 1.0).abs() <= tol.angular();
    // A taper moves every point away from the axis by the same amount, which
    // keeps a profile in a plane only where that plane holds the axis or
    // stands square to it.
    if taper_per_turn.abs() > tol.confusion() && !holds_axis && !level {
        ogeom_bail!(
            Construction,
            "a tapered helical sweep carries a profile in a plane through the \
             axis or square to it; an oblique profile would leave its plane"
        );
    }
    // A profile the axis runs through has points with no helix to follow:
    // where the axis pierces the plane is asked of the profile's rings,
    // read in the plane.
    if !holds_axis && n.dot(z).abs() > tol.angular() {
        let reach = (plane.origin() - axis.location).dot(n) / z.dot(n);
        let pierce = axis.location + z * reach;
        let frame = plane.frame();
        let flat = |p: Point| {
            let l = frame.to_local(p);
            Point2::new(l.x, l.y)
        };
        let at = flat(pierce);
        let mut inside = false;
        let mut touches = false;
        for wire in explore(model, profile, Filter::OfType(ShapeType::Wire))? {
            let ring: Vec<Point2> = sample_wire(model, &wire, 256, tol)?
                .into_iter()
                .map(flat)
                .collect();
            for (k, a) in ring.iter().enumerate() {
                let b = ring[(k + 1) % ring.len()];
                let (ab, ap) = (b - *a, at - *a);
                let t = (ap.dot(ab) / ab.dot(ab).max(f64::MIN_POSITIVE)).clamp(0.0, 1.0);
                touches |= (*a + ab * t).distance(at) <= tol.confusion() * 100.0;
                if (a.y > at.y) != (b.y > at.y) && at.x < a.x + (at.y - a.y) / (b.y - a.y) * ab.x {
                    inside = !inside;
                }
            }
        }
        if inside || touches {
            ogeom_bail!(
                Construction,
                "the profile meets the axis, where a helical sweep has no helix \
                 to follow"
            );
        }
    }
    let total = core::f64::consts::TAU * turns;
    let sense = if left_handed { -1.0 } else { 1.0 };
    // How a point sets off at the start of the turn: up the axis by the
    // pitch, round it, and out by the taper, each per radian.
    let travel = |p: Point| -> Vector {
        let foot = axis.project(p);
        let out = p - foot;
        let rho = out.magnitude().max(f64::MIN_POSITIVE);
        let radial = out / rho;
        (z * pitch + radial * taper_per_turn) / core::f64::consts::TAU
            + z.cross(radial) * (rho * sense)
    };
    // The screw image of a point after turning through `theta`.
    let screw = |p: Point, theta: f64| -> OgeomResult<Point> {
        let foot = axis.project(p);
        let out = p - foot;
        let rho = out.magnitude();
        let grown = rho + taper_per_turn * theta / core::f64::consts::TAU;
        if rho <= tol.confusion() || grown <= tol.confusion() {
            ogeom_bail!(
                Construction,
                "the profile reaches the axis, where a helical sweep has no \
                 helix to follow"
            );
        }
        let radial = out / rho;
        let across = z.cross(radial);
        let (sin, cos) = (sense * theta).sin_cos();
        let turned = radial * cos + across * sin;
        Ok(foot + z * (pitch * theta / core::f64::consts::TAU) + turned * grown)
    };

    // The profile's loops, their edges in ring order, each sampled.
    let loops = explore(model, profile, Filter::OfType(ShapeType::Wire))?;
    if loops.is_empty() {
        ogeom_bail!(Construction, "the profile has no loop to sweep");
    }
    // Every point leaves the profile's plane the same way, or the profile
    // sweeps back through where it has been; a plane the motion runs
    // along everywhere (a level profile with no pitch) sweeps nothing.
    {
        let (mut ahead, mut behind) = (0.0_f64, 0.0_f64);
        for wire in &loops {
            for p in sample_wire(model, wire, 64, tol)? {
                let t = travel(p);
                let across = t.dot(n) / t.magnitude().max(f64::MIN_POSITIVE);
                ahead = ahead.max(across);
                behind = behind.max(-across);
            }
        }
        if ahead > tol.angular() && behind > tol.angular() {
            ogeom_bail!(
                Construction,
                "the screw carries part of the profile forward through its plane \
                 and part back; the sweep runs into itself"
            );
        }
        if ahead <= tol.angular() && behind <= tol.angular() {
            ogeom_bail!(
                Construction,
                "the screw carries the profile along its own plane; it sweeps \
                 no volume"
            );
        }
    }
    if turns > 1.0 {
        clears_a_turn_on(model, &loops, axis, pitch, taper_per_turn, tol)?;
    }
    let tolerance = helical_fit_target(tol);
    // The walls in quarter turns, each a strip of its own sharing its
    // borders with the next: one fit down many turns of a helix cannot
    // reach the tolerance, a quarter turn's can. The borders stand an
    // eighth of a turn off the profile's own plane and the planes square to
    // it: a strip's border is a copy of the profile, and a plane through the
    // axis at those angles (a block's face set on the axis) would otherwise
    // meet a strip only along its border, where no section starts.
    let quarter = core::f64::consts::FRAC_PI_2;
    let mut borders = vec![0.0];
    let mut next_border = quarter / 2.0;
    while next_border < total - quarter * 1e-3 {
        borders.push(next_border);
        next_border += quarter;
    }
    borders.push(total);
    let segments = borders.len() - 1;
    // The fit keeps fewer controls than samples, so its reach at the
    // samples is set by how many there are.
    const PER_SEGMENT: usize = 48;
    // The turn at `s` stations into a segment, `s` a whole station or any
    // fraction between.
    #[allow(clippy::cast_precision_loss)]
    let theta_at = |seg: usize, s: f64| {
        borders[seg] + (borders[seg + 1] - borders[seg]) * s / (PER_SEGMENT as f64)
    };

    let mut faces: Vec<Shape> = Vec::new();
    let mut cap_loops: [Vec<Vec<Shape>>; 2] = [Vec::new(), Vec::new()];
    for (li, wire) in loops.iter().enumerate() {
        let hole = li != 0;
        let edges = model.ordered_children_of(wire)?;
        let centre = {
            let samples = sample_wire(model, wire, 32, tol)?;
            #[allow(clippy::cast_precision_loss)]
            let n = samples.len() as f64;
            let sum = samples
                .iter()
                .fold(Vector::new(0.0, 0.0, 0.0), |acc, p| acc + p.to_vector());
            Point::from_vector(sum / n)
        };
        // The ring's pieces: every edge in the ring's sense, a closed one
        // (a circle, the whole ring) cut in quarters so each strip's fit
        // spans a quarter turn round it at most.
        let mut pieces: Vec<(ogeom_geom::Curve, f64, f64)> = Vec::new();
        for edge in &edges {
            let Some((curve, range)) = ogeom_algo::placed_edge_curve(model, edge, tol)? else {
                ogeom_bail!(Construction, "a profile edge has no curve");
            };
            let reversed = edge.orientation() == ogeom_topo::Orientation::Reversed;
            let (t0, t1) = if reversed { (range.1, range.0) } else { range };
            let closed =
                ogeom_algo::edge_vertices(model, edge)?.is_some_and(|(a, b)| a.is_same(&b));
            let parts = if closed { 4 } else { 1 };
            for k in 0..parts {
                #[allow(clippy::cast_precision_loss)]
                let (f0, f1) = (k as f64 / parts as f64, (k + 1) as f64 / parts as f64);
                pieces.push((curve.clone(), t0 + (t1 - t0) * f0, t0 + (t1 - t0) * f1));
            }
        }
        // Each piece's samples, in the ring's sense, ends on its corners
        // exactly.
        let starts: Vec<Point> = pieces
            .iter()
            .map(|(curve, a, _)| curve.point_at(*a, tol))
            .collect::<OgeomResult<_>>()?;
        let count = pieces.len();
        // A piece at a fraction of its range, its ends on its corners
        // exactly.
        let piece_at = |pi: usize, f: f64| -> OgeomResult<Point> {
            let (curve, a, b) = &pieces[pi];
            if f <= 0.0 {
                Ok(starts[pi])
            } else if f >= 1.0 {
                Ok(starts[(pi + 1) % count])
            } else {
                curve.point_at(a + (b - a) * f, tol)
            }
        };
        let along_of = |pi: usize| -> usize {
            if matches!(pieces[pi].0, ogeom_geom::Curve::Line(_)) {
                8
            } else {
                24
            }
        };
        // Whether the piece `q` (its two ends) is `p` screwed a whole
        // number of turns on, and if so how many, whether it runs from
        // `p`'s second end to its first, and how far its ends stand from
        // the screwed ones.
        let turned_from = |q: [Point; 2], p: [Point; 2]| -> OgeomResult<Option<(f64, bool, f64)>> {
            if pitch <= tol.confusion() {
                return Ok(None);
            }
            for against in [false, true] {
                let (a, b) = if against { (p[1], p[0]) } else { (p[0], p[1]) };
                let k = ((q[0] - a).dot(z) / pitch).round();
                let angle = core::f64::consts::TAU * k;
                let gap = screw(a, angle)?
                    .distance(q[0])
                    .max(screw(b, angle)?.distance(q[1]));
                if gap <= tol.confusion() {
                    return Ok(Some((k, against, gap)));
                }
            }
            Ok(None)
        };
        let this_screw = Screw {
            axis,
            pitch,
            left_handed,
            taper_per_turn,
        };
        // The pieces that are named edges of `shared`, each run whose way:
        // against the ring where it runs from the named edge's second end.
        let mut named: Vec<Option<bool>> = vec![None; count];
        for (pi, role) in named.iter_mut().enumerate() {
            if !matches!(pieces[pi].0, ogeom_geom::Curve::Line(_)) {
                continue;
            }
            let ends = [starts[pi], starts[(pi + 1) % count]];
            for edge in &shared.named {
                if let Some((_, against, _)) = turned_from(ends, *edge)? {
                    *role = Some(against);
                    break;
                }
            }
        }
        // A piece's strip over one segment, its parameter along the piece
        // running from its start, or from its end where `against`.
        let skin_of = |pi: usize, seg: usize, against: bool| -> OgeomResult<Skin<'_>> {
            Skin::swept(
                move |f, s| {
                    let f = if against { 1.0 - f } else { f };
                    screw(piece_at(pi, f)?, theta_at(seg, s))
                },
                fractions(along_of(pi)),
                (0, PER_SEGMENT),
                false,
            )
        };

        // Runs of straight pieces along one line (a flank split where
        // another sweep's walls end), each in ring order, the run wrapping
        // round the ring's end where it does: each run's walls over a
        // segment are one fit, each piece's wall cut out of it.
        let straight = |pi: usize| matches!(pieces[pi].0, ogeom_geom::Curve::Line(_));
        let follows = |pi: usize| -> bool {
            // Whether the piece after `pi` carries on along its line.
            let next = (pi + 1) % count;
            if !(straight(pi) && straight(next)) {
                return false;
            }
            let (a, b, c) = (starts[pi], starts[next], starts[(next + 1) % count]);
            let (ab, bc) = (b - a, c - b);
            ab.dot(bc) > 0.0 && ab.cross(bc).magnitude() <= tol.confusion() * bc.magnitude()
        };
        let mut runs: Vec<Vec<usize>> = Vec::new();
        if pitch > tol.confusion() && count > 2 && !(0..count).all(follows) {
            // Start each run at a piece the one before does not lead into.
            for first in (0..count).filter(|&pi| straight(pi) && !follows((pi + count - 1) % count))
            {
                let mut run = vec![first];
                while follows(run[run.len() - 1]) {
                    run.push((run[run.len() - 1] + 1) % count);
                }
                if run.len() > 1 {
                    runs.push(run);
                }
            }
        }
        // Each piece's run and place in it, and each run's parameter at
        // its pieces' ends, from zero to one by length.
        let mut in_run: Vec<Option<(usize, usize)>> = vec![None; count];
        let mut run_breaks: Vec<Vec<f64>> = Vec::with_capacity(runs.len());
        for (r, run) in runs.iter().enumerate() {
            let lengths: Vec<f64> = run
                .iter()
                .map(|&pi| starts[pi].distance(starts[(pi + 1) % count]))
                .collect();
            let whole: f64 = lengths.iter().sum();
            let mut breaks = vec![0.0];
            let mut gone = 0.0;
            for length in &lengths[..lengths.len() - 1] {
                gone += length;
                breaks.push(gone / whole);
            }
            breaks.push(1.0);
            for (k, &pi) in run.iter().enumerate() {
                in_run[pi] = Some((r, k));
            }
            run_breaks.push(breaks);
        }
        // A run's walls over one segment, one fit: at the run's parameter
        // `F` between a piece's breaks, that piece's own point at the
        // matching fraction of it, so the fit is measured against each
        // piece's own geometry.
        let run_skin = |r: usize, seg: usize| -> OgeomResult<Skin<'_>> {
            let (run, breaks) = (&runs[r], &run_breaks[r]);
            // Every break is a sample; an even sample all but on one gives
            // way to it.
            let mut us = breaks.clone();
            us.extend(
                fractions(along_of(run[0]))
                    .into_iter()
                    .filter(|f| breaks.iter().all(|b| (f - b).abs() > 1e-9)),
            );
            us.sort_by(f64::total_cmp);
            Skin::swept(
                move |f, s| {
                    let k = breaks[1..breaks.len() - 1]
                        .partition_point(|b| *b <= f)
                        .min(run.len() - 1);
                    let (lo, hi) = (breaks[k], breaks[k + 1]);
                    let along = ((f - lo) / (hi - lo)).clamp(0.0, 1.0);
                    screw(piece_at(run[k], along)?, theta_at(seg, s))
                },
                us,
                (0, PER_SEGMENT),
                false,
            )
        };

        // A run's fit is over the parameters its skin was sampled at, zero
        // to one; one that is not could not be cut at the run's breaks.
        let over_unit =
            |surface: &ogeom_geom::BSplineSurface| surface.u_knots().domain() == (0.0, 1.0);

        // A vertex set at every segment boundary.
        let mut corners: Vec<Vec<Shape>> = Vec::with_capacity(segments + 1);
        for b in 0..=segments {
            let theta = if b == segments {
                total
            } else {
                theta_at(b, 0.0)
            };
            let mut set = Vec::with_capacity(count);
            for p in &starts {
                set.push(ogeom_algo::make_vertex(model, screw(*p, theta)?).shape);
            }
            corners.push(set);
        }
        let mut bottoms: Vec<Option<Shape>> = vec![None; count];
        let mut tops: Vec<Option<Shape>> = vec![None; count];
        // Per edge, the previous segment's top border, for the next to
        // start on.
        let mut held_tops: Vec<Option<Shape>> = vec![None; count];
        // The named pieces first, so each fits or takes its own rails and
        // the others take them from it; the rest in ring order, each
        // taking a rail a strip before it built.
        let order: Vec<usize> = (0..count)
            .filter(|&pi| named[pi].is_some())
            .chain((0..count).filter(|&pi| named[pi].is_none()))
            .collect();
        for seg in 0..segments {
            #[allow(clippy::cast_precision_loss)]
            let hint = screw(centre, theta_at(seg, (PER_SEGMENT / 2) as f64))?;
            let span = (
                theta_at(seg, 0.0),
                if seg + 1 == segments {
                    total
                } else {
                    theta_at(seg + 1, 0.0)
                },
            );
            // Each profile vertex's rail over this segment, once built.
            let mut rails: Vec<Option<Shape>> = vec![None; count];
            // Each run's fit over this segment, once made, cut into its
            // pieces' walls: `None` inside where it is a plane, misses, or
            // is not over the run's parameters, its pieces then fitted one
            // by one.
            type RunPieces = Option<(Vec<ogeom_geom::BSplineSurface>, f64)>;
            let mut run_fits: Vec<Option<RunPieces>> = vec![None; runs.len()];
            for &ei in &order {
                let next = (ei + 1) % count;
                let against = named[ei] == Some(true);
                let (first, second) = if against { (next, ei) } else { (ei, next) };
                let (from, to) = (&corners[seg], &corners[seg + 1]);
                let ends = [starts[first], starts[second]];
                let corners_of = (&from[first], &from[second], &to[first], &to[second]);
                let given = [
                    held_tops[ei].as_ref(),
                    None,
                    rails[first].as_ref(),
                    rails[second].as_ref(),
                ];
                // A named piece's wall an earlier sweep with this screw
                // fitted over the same stretch of the turn, a whole number
                // of turns on. The segments' borders are sums of a few
                // eighths of a turn, so a border whole turns on differs from
                // this one plus those turns by rounding alone; the wall
                // holds to its fit plus how far the ends were matched.
                let mut earlier = None;
                if named[ei].is_some() {
                    for strip in shared.fitted.iter().filter(|f| f.screw == this_screw) {
                        if let Some((k, false, gap)) = turned_from(ends, strip.ends)? {
                            let on = core::f64::consts::TAU * k;
                            let rounding =
                                16.0 * f64::EPSILON * (span.1.abs() + strip.span.1.abs());
                            if (strip.span.0 - span.0 - on).abs() <= rounding
                                && (strip.span.1 - span.1 - on).abs() <= rounding
                            {
                                earlier = Some((strip.surface.clone(), strip.error + gap));
                                break;
                            }
                        }
                    }
                }
                // Otherwise a piece of a run, cut out of the run's one fit.
                let shared_earlier = earlier.is_some();
                if earlier.is_none()
                    && let Some((r, k)) = in_run[ei]
                {
                    if run_fits[r].is_none() {
                        // A run fit or cut that fails is a miss like any
                        // other: its edges are fitted one by one, each
                        // standing or failing on its own.
                        let breaks = &run_breaks[r][1..run_breaks[r].len() - 1];
                        let pieces = run_skin(r, seg)
                            .and_then(|skin| fitted_patch(&skin, tolerance, tol))
                            .ok()
                            .flatten()
                            .filter(|(surface, _)| over_unit(surface))
                            .and_then(|(surface, error)| {
                                let pieces = pieces_of_patch(&surface, breaks, tol).ok()?;
                                Some((pieces, error))
                            });
                        run_fits[r] = Some(pieces);
                    }
                    if let Some(Some((pieces, error))) = &run_fits[r] {
                        let piece = if against {
                            reversed_in_u(&pieces[k])?
                        } else {
                            pieces[k].clone()
                        };
                        earlier = Some((piece, *error));
                        #[cfg(test)]
                        RUN_WALLS.with(|count| count.set(count.get() + 1));
                    }
                }
                let strip = match earlier {
                    Some((surface, error)) => {
                        let mut strip = strip_on_surface(
                            model,
                            surface.clone(),
                            error,
                            corners_of,
                            given,
                            hint,
                            hole,
                            tol,
                        )?;
                        if !shared_earlier {
                            strip.fitted = Some((surface, error));
                        }
                        strip
                    }
                    None => skinned_strip(
                        model,
                        &skin_of(ei, seg, against)?,
                        corners_of,
                        given,
                        hint,
                        hole,
                        tolerance,
                        tol,
                    )?,
                };
                if named[ei].is_some()
                    && let Some((surface, error)) = &strip.fitted
                {
                    shared.fitted.push(SharedStrip {
                        screw: this_screw,
                        ends,
                        span,
                        surface: surface.clone(),
                        error: *error,
                    });
                }
                rails[first] = Some(strip.rail0.clone());
                rails[second] = Some(strip.rail1.clone());
                faces.push(strip.face.clone());
                // The caps' rings run each border the ring's way.
                let ring_way = |edge: &Shape| {
                    if against {
                        edge.reversed()
                    } else {
                        edge.clone()
                    }
                };
                if seg == 0 {
                    bottoms[ei] = Some(ring_way(&strip.bottom));
                }
                if seg + 1 == segments {
                    tops[ei] = Some(ring_way(&strip.top));
                }
                held_tops[ei] = Some(strip.top);
            }
        }
        let bottoms: Vec<Shape> = bottoms.into_iter().flatten().collect();
        let tops: Vec<Shape> = tops.into_iter().flatten().collect();
        cap_loops[0].push(bottoms);
        cap_loops[1].push(tops);
    }

    // The caps: the profile's plane where it starts, and that plane
    // screwed on to where it ends.
    for (end, loops) in cap_loops.iter().enumerate() {
        let theta = if end == 0 { 0.0 } else { total };
        let centre = centre_of(model, profile, tol)?;
        let at = screw(centre, theta)?;
        // The profile's plane, turned with it: out of the solid, back
        // against the motion at the start and on with it at the end.
        let normal = {
            let (sin, cos) = (sense * theta).sin_cos();
            let along = z * n.dot(z);
            let square = n - along;
            let turned = along + square * cos + z.cross(square) * sin;
            let forward = if turned.dot(travel(at)) >= 0.0 {
                turned
            } else {
                -turned
            };
            if end == 0 { -forward } else { forward }
        };
        let cap_plane = Plane::through(at, Direction::new(normal, tol)?);
        let mut reach = 1.0_f64;
        for edges in loops {
            for edge in edges {
                let (curve, range) = spine_curve_of(model, edge)?;
                for k in 0..8 {
                    let p =
                        curve.point_at(range.0 + (range.1 - range.0) * f64::from(k) / 8.0, tol)?;
                    reach = reach.max(p.distance(at) * 2.0);
                }
            }
        }
        let surface: SurfaceGeometry =
            PlaneSurface::over(cap_plane, (-reach, reach), (-reach, reach))?.into();
        // The material on the left of each ring about the outward normal:
        // the profile's first ring is its outer one.
        let mut wires = Vec::with_capacity(loops.len());
        for (li, edges) in loops.iter().enumerate() {
            let ring = walked_about(model, edges, normal, li == 0, tol)?;
            wires.push(ogeom_algo::make_wire(model, &ring, tol)?.shape);
        }
        let face = ogeom_algo::make_face(model, surface, &wires, tol)?.shape;
        let cap_id = {
            let Some(ogeom_topo::NodeData::Face(data)) = model.node(&face).map(|n| n.data()) else {
                ogeom_bail!(Construction, "the cap holds no face data");
            };
            data.surface
        };
        let frame = cap_plane.frame();
        for edges in loops {
            for edge in edges {
                let (curve, range) = spine_curve_of(model, edge)?;
                let ogeom_geom::Curve::BSpline(bs) = &curve else {
                    ogeom_bail!(Construction, "a swept ring is not a spline");
                };
                let control2: Vec<Point2> = bs
                    .control_points()
                    .iter()
                    .map(|w| {
                        let local = frame.to_local(w.point());
                        Point2::new(local.x, local.y)
                    })
                    .collect();
                let pcurve: ogeom_geom::PlanarCurve =
                    ogeom_geom::BSpline2d::new(bs.knots().clone(), control2, tol)?.into();
                ogeom_algo::attach_pcurve(
                    model,
                    edge,
                    pcurve,
                    cap_id,
                    ogeom_topo::Location::identity(),
                    range,
                )?;
            }
        }
        faces.push(face);
    }

    let sewn = sew(model, &faces, tol)?;
    if sewn.shells.len() != 1 || !ogeom_algo::is_shell_closed(model, &sewn.shells[0])? {
        ogeom_bail!(Construction, "the helical sweep did not close");
    }
    let solid = make_solid(model, &sewn.shells)?.shape;
    let mut history = History::new();
    history.generate(profile, solid.clone());
    state_new_gaps(model, std::slice::from_ref(profile), &solid, tol)?;
    let ends = traced::SweepEnds {
        start: ogeom_algo::find_plane(model, profile, tol)?,
        far: Some(screw(centre_of(model, profile, tol)?, total)?),
        caps: true,
        carried: Vec::new(),
        further: Vec::new(),
        images_on_earlier_caps: false,
    };
    traced::traced(
        model,
        Built::new(solid, history),
        profile,
        profile,
        &ends,
        tolerance,
        tol,
    )
}

/// Revolve `profile` (a planar face) about `axis`, each point turning the
/// right-handed way about it until its circle first meets the surface of
/// `limit`, a face taken as its whole surface the way
/// [`make_half_space`](ogeom_algo::make_half_space) takes it: the revolution
/// "up to face", stopping on the target at a different angle for each
/// point.
///
/// Built as the half turn of the profile kept on the profile's side of the
/// limit: exact wherever every circle meets the surface within that half
/// turn and does not come back to the profile's side before it ends.
///
/// The profile may be a shell or compound of planar faces in one plane
/// through the axis, as
/// [`sweep_each_face`](ogeom_algo::sweep_each_face) takes them: each face
/// turns up to the limit on its own, faces apart into a compound of
/// solids, and an edge two faces share sweeps one wall between their
/// solids, glued into a compsolid. Faces may lie on both sides of the
/// axis: each side turns so, and the two sides' solids are kept apart in
/// a compound. Each point stops within half a turn of where it starts, so
/// a face on one side never reaches the half-plane the other side starts
/// in, and the two sides' turns cannot overlap.
///
/// The history records each profile edge as generating the pieces of
/// its wall the limit keeps; the start cap carries `SWEEP_BOTTOM` derived
/// from the profile and the end cap, what is kept of the limit, carries
/// `SWEEP_TOP` derived from `limit`, which generates it.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if the
/// profile is not a planar face whose plane holds the axis (or a profile of
/// several such faces, as [`sweep_each_face`](ogeom_algo::sweep_each_face)
/// refuses them), a point's
/// circle never meets the surface, or one meets it only past half a turn or
/// crosses it back within the half turn; as the revolution, the half space
/// and the boolean otherwise.
pub fn make_revolution_until(
    model: &mut Model,
    profile: &Shape,
    axis: ogeom_math::Axis,
    limit: &Shape,
    tol: Tolerances,
) -> OgeomResult<Built> {
    use ogeom_geom::Surface as _;
    if matches!(
        model.kind_of(profile)?,
        ShapeType::Shell | ShapeType::Compound
    ) {
        let turned =
            super::both_sides::turned_both_sides(model, profile, axis, tol, |model, side| {
                make_revolution_until(model, side, axis, limit, tol)
            })?;
        if let Some(built) = turned {
            return Ok(built);
        }
        return ogeom_algo::sweep_each_face(model, profile, Some(axis), tol, |model, face| {
            make_revolution_until(model, face, axis, limit, tol)
        });
    }
    if model.kind_of(profile)? != ShapeType::Face {
        ogeom_bail!(
            Construction,
            "a revolution up to a face revolves a planar face, or a shell or compound of them"
        );
    }
    if model.kind_of(limit)? != ShapeType::Face {
        ogeom_bail!(Construction, "a revolution stops on a face");
    }
    let Some(plane) = ogeom_algo::find_plane(model, profile, tol)? else {
        ogeom_bail!(
            Construction,
            "a revolution up to a face revolves a planar face"
        );
    };
    let z = axis.direction.vector();
    if plane.normal().vector().dot(z).abs() > tol.angular()
        || plane.distance_to(axis.location) > tol.confusion() * 100.0
    {
        ogeom_bail!(
            Construction,
            "the profile's plane does not hold the axis; a revolution up to a \
             face turns a profile about an axis in its own plane"
        );
    }
    // The limit's surface, placed, and which side of it a point stands.
    let (surface, flip) = {
        let Some(data) = model.node(limit).and_then(|n| n.data().as_face()) else {
            ogeom_bail!(Construction, "the limit holds no face data");
        };
        let Some(surface) = model.geometry().surface(data.surface) else {
            ogeom_bail!(Dangling, "the limit's surface is not in this model");
        };
        (
            surface
                .clone()
                .transformed(&limit.transform(model.datums())?, tol)?,
            limit.orientation() == ogeom_topo::Orientation::Reversed,
        )
    };
    let side = |p: Point| -> OgeomResult<f64> {
        let foot = ogeom_algo::project_on_surface(&surface, p, 16, tol)?;
        let (u, v) = foot.parameters;
        let n = surface.normal_at(u, v, tol)?.vector();
        let s = (p - foot.point).dot(n);
        Ok(if flip { -s } else { s })
    };
    // Every boundary point's circle: its first meeting within half a turn,
    // and no return to the profile's side before the half turn ends.
    let turn_of = |p: Point, theta: f64| Transform::rotation(axis, theta).apply(p);
    let mut rings = Vec::new();
    for wire in explore(model, profile, Filter::OfType(ShapeType::Wire))? {
        rings.extend(sample_wire(model, &wire, 64, tol)?);
    }
    let start_side = side(centre_of(model, profile, tol)?)?.signum();
    const STEPS: u32 = 360;
    for p in &rings {
        let mut met: Option<f64> = None;
        for k in 1..=STEPS {
            let theta = core::f64::consts::TAU * f64::from(k) / f64::from(STEPS);
            let here = side(turn_of(*p, theta))?;
            match met {
                None if here.signum() != start_side && here.abs() > tol.confusion() => {
                    met = Some(theta);
                }
                Some(first)
                    if theta <= core::f64::consts::PI
                        && here.signum() == start_side
                        && here.abs() > tol.confusion() =>
                {
                    ogeom_bail!(
                        Construction,
                        "the circle through {p:?} meets the limit at {first} and \
                         crosses back within half a turn; a revolution up to it \
                         is not built there"
                    );
                }
                _ => {}
            }
        }
        match met {
            None => ogeom_bail!(
                Construction,
                "the circle through {p:?} never meets the limit's surface"
            ),
            Some(first) if first > core::f64::consts::PI => ogeom_bail!(
                Construction,
                "the circle through {p:?} meets the limit only past half a turn"
            ),
            _ => {}
        }
    }
    let half = ogeom_algo::make_revolution(model, profile, axis, core::f64::consts::PI, tol)?;
    let inside = centre_of(model, profile, tol)?;
    let bound = ogeom_algo::make_half_space(model, limit, inside, tol)?.shape;
    let common = ogeom_bool::common(model, &half.shape, &bound, tol)?;
    // The half turn's own records carried through the common: each profile
    // edge's wall and each vertex's rail to their kept pieces. The far cap
    // is what the common keeps of the limit, and the near one what it
    // keeps of the half turn's start.
    let mut history = half.history.then(&common.history);
    let shape = common.shape;
    history.generate(profile, shape.clone());
    let kept: Vec<Shape> = ogeom_topo::explore_unique(model, &shape, ShapeType::Face)?;
    for edge in ogeom_topo::explore_unique(model, profile, ShapeType::Edge)? {
        for piece in history.generated(&edge).to_vec() {
            if kept.iter().any(|k| k.is_same(&piece)) {
                model.set_derived(
                    &piece,
                    std::slice::from_ref(&edge),
                    ogeom_algo::sweep::roles::SWEEP_SIDE,
                )?;
            }
        }
    }
    let start_caps: Vec<Shape> = ogeom_topo::explore_unique(model, &half.shape, ShapeType::Face)?
        .into_iter()
        .filter(|f| {
            model
                .provenance_of(f)
                .and_then(ogeom_core::Provenance::role)
                == Some(ogeom_algo::sweep::roles::SWEEP_BOTTOM)
        })
        .collect();
    for cap in &start_caps {
        for piece in history_images(&common.history, cap) {
            if kept.iter().any(|k| k.is_same(&piece)) {
                model.set_derived(
                    &piece,
                    std::slice::from_ref(profile),
                    ogeom_algo::sweep::roles::SWEEP_BOTTOM,
                )?;
                history.generate(profile, piece);
            }
        }
    }
    // The far cap: what the common keeps of the limit, the kept faces
    // that are no piece of the half turn's (the common sews the limit's
    // pieces in as faces of their own).
    let mut of_half: Vec<Shape> = Vec::new();
    for face in ogeom_topo::explore_unique(model, &half.shape, ShapeType::Face)? {
        of_half.extend(history_images(&common.history, &face));
    }
    let far_caps: Vec<Shape> = kept
        .iter()
        .filter(|k| !of_half.iter().any(|h| h.is_same(k)))
        .cloned()
        .collect();
    for piece in far_caps {
        model.set_derived(
            &piece,
            std::slice::from_ref(limit),
            ogeom_algo::sweep::roles::SWEEP_TOP,
        )?;
        history.generate(limit, piece);
    }
    Ok(Built::new(shape, history))
}

/// What `history` says `input` became: its images, or itself where it
/// was left alone.
fn history_images(history: &History, input: &Shape) -> Vec<Shape> {
    if history.is_deleted(input) {
        return Vec::new();
    }
    let mut out: Vec<Shape> = history.trace(input).to_vec();
    out.extend(history.generated(input).iter().cloned());
    out
}

/// The centroid of a face's outer ring's samples.
pub(super) fn centre_of(model: &Model, profile: &Shape, tol: Tolerances) -> OgeomResult<Point> {
    let Some(wire) = explore(model, profile, Filter::OfType(ShapeType::Wire))?
        .into_iter()
        .next()
    else {
        ogeom_bail!(Construction, "the profile has no loop");
    };
    let samples = sample_wire(model, &wire, 32, tol)?;
    #[allow(clippy::cast_precision_loss)]
    let n = samples.len() as f64;
    let sum = samples
        .iter()
        .fold(Vector::new(0.0, 0.0, 0.0), |acc, p| acc + p.to_vector());
    Ok(Point::from_vector(sum / n))
}

/// Refuse loops that one turn of a helical sweep on would meet: their
/// extent along the axis must be less than the pitch, or for a flat spiral
/// (no pitch) their extent away from the axis less than the taper.
fn clears_a_turn_on(
    model: &Model,
    loops: &[Shape],
    axis: ogeom_math::Axis,
    pitch: f64,
    taper_per_turn: f64,
    tol: Tolerances,
) -> OgeomResult<()> {
    let z = axis.direction.vector();
    let flat = pitch <= tol.confusion();
    let mut low = f64::INFINITY;
    let mut high = f64::NEG_INFINITY;
    for wire in loops {
        for p in sample_wire(model, wire, 64, tol)? {
            let h = if flat {
                p.distance(axis.project(p))
            } else {
                (p - axis.location).dot(z)
            };
            low = low.min(h);
            high = high.max(h);
        }
    }
    let (clearance, across) = if flat {
        (taper_per_turn.abs(), "away from the axis")
    } else {
        (pitch, "along the axis")
    };
    if high - low >= clearance - tol.confusion() {
        ogeom_bail!(
            Construction,
            "the profile spans {} {across}, not less than the turn's advance \
             {clearance}; a turn on it meets itself",
            high - low
        );
    }
    Ok(())
}

/// Refuse a profile of several faces one of which meets another a whole
/// number of turns on. In the profile's half-plane through the axis a
/// helical sweep's turn `j` stands at the profile moved `j` pitches along
/// the axis and `j` tapers away from it, so face `a` meets face `b`'s
/// sweep exactly where `a` meets `b` so moved, for some `j` from one to
/// `turns`. Each face's own clearance is its sweep's to check. Faces
/// touching at a boundary count as meeting, as a face touching its own
/// turn does.
fn faces_clear_each_other(
    model: &Model,
    profile: &Shape,
    axis: ogeom_math::Axis,
    pitch: f64,
    turns: f64,
    taper_per_turn: f64,
    tol: Tolerances,
) -> OgeomResult<()> {
    let z = axis.direction.vector();
    // Each face as rings in the half-plane: (away from the axis, along it).
    let mut regions: Vec<Vec<Vec<(f64, f64)>>> = Vec::new();
    for face in explore(model, profile, Filter::OfType(ShapeType::Face))? {
        let mut rings = Vec::new();
        for wire in explore(model, &face, Filter::OfType(ShapeType::Wire))? {
            rings.push(
                dense_wire(model, &wire, tol)?
                    .into_iter()
                    .map(|p| (p.distance(axis.project(p)), (p - axis.location).dot(z)))
                    .collect(),
            );
        }
        regions.push(rings);
    }
    let near = tol.confusion() * 10.0;
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    let most = (turns + tol.parametric()).floor() as u32;
    for (a, first) in regions.iter().enumerate() {
        for (b, second) in regions.iter().enumerate() {
            if a == b {
                continue;
            }
            for j in 1..=most {
                let (dr, dz) = (taper_per_turn * f64::from(j), pitch * f64::from(j));
                let moved: Vec<Vec<(f64, f64)>> = second
                    .iter()
                    .map(|ring| ring.iter().map(|&(r, h)| (r + dr, h + dz)).collect())
                    .collect();
                if regions_meet(first, &moved, near) {
                    ogeom_bail!(
                        Construction,
                        "face {a} of the profile meets face {b} {j} turn(s) on; their \
                         sweeps would pass through each other"
                    );
                }
            }
        }
    }
    Ok(())
}

/// Whether two regions of the plane, each given as rings (the outer one
/// first, then its holes), meet within `near`: their boundaries come that
/// close, or a point of one's outer ring lies inside the other.
fn regions_meet(a: &[Vec<(f64, f64)>], b: &[Vec<(f64, f64)>], near: f64) -> bool {
    let bounds = |rings: &[Vec<(f64, f64)>]| {
        rings.iter().flatten().fold(
            (
                f64::INFINITY,
                f64::NEG_INFINITY,
                f64::INFINITY,
                f64::NEG_INFINITY,
            ),
            |(x0, x1, y0, y1), &(x, y)| (x0.min(x), x1.max(x), y0.min(y), y1.max(y)),
        )
    };
    let (ba, bb) = (bounds(a), bounds(b));
    if ba.0 > bb.1 + near || bb.0 > ba.1 + near || ba.2 > bb.3 + near || bb.2 > ba.3 + near {
        return false;
    }
    let segments = |rings: &[Vec<(f64, f64)>]| -> Vec<((f64, f64), (f64, f64))> {
        rings
            .iter()
            .flat_map(|ring| (0..ring.len()).map(move |i| (ring[i], ring[(i + 1) % ring.len()])))
            .collect()
    };
    let (sa, sb) = (segments(a), segments(b));
    for &(p, q) in &sa {
        for &(r, s) in &sb {
            if segment_gap(p, q, r, s) <= near {
                return true;
            }
        }
    }
    // Even-odd over every ring: inside the outer one and none of its holes.
    let inside = |rings: &[Vec<(f64, f64)>], (x, y): (f64, f64)| {
        let mut odd = false;
        for ring in rings {
            for i in 0..ring.len() {
                let ((x0, y0), (x1, y1)) = (ring[i], ring[(i + 1) % ring.len()]);
                if (y0 > y) != (y1 > y) && x < x0 + (y - y0) / (y1 - y0) * (x1 - x0) {
                    odd = !odd;
                }
            }
        }
        odd
    };
    a.first()
        .and_then(|r| r.first())
        .is_some_and(|&p| inside(b, p))
        || b.first()
            .and_then(|r| r.first())
            .is_some_and(|&p| inside(a, p))
}

/// The least distance between segments `p`-`q` and `r`-`s` of the plane.
fn segment_gap(p: (f64, f64), q: (f64, f64), r: (f64, f64), s: (f64, f64)) -> f64 {
    let cross = |o: (f64, f64), a: (f64, f64), b: (f64, f64)| {
        (a.0 - o.0) * (b.1 - o.1) - (a.1 - o.1) * (b.0 - o.0)
    };
    let (d1, d2) = (cross(r, s, p), cross(r, s, q));
    let (d3, d4) = (cross(p, q, r), cross(p, q, s));
    if ((d1 > 0.0) != (d2 > 0.0)) && ((d3 > 0.0) != (d4 > 0.0)) {
        return 0.0;
    }
    let to = |x: (f64, f64), a: (f64, f64), b: (f64, f64)| {
        let (dx, dy) = (b.0 - a.0, b.1 - a.1);
        let len = dx * dx + dy * dy;
        let t = if len > 0.0 {
            (((x.0 - a.0) * dx + (x.1 - a.1) * dy) / len).clamp(0.0, 1.0)
        } else {
            0.0
        };
        (x.0 - a.0 - dx * t).hypot(x.1 - a.1 - dy * t)
    };
    to(p, r, s)
        .min(to(q, r, s))
        .min(to(r, p, q))
        .min(to(s, p, q))
}
