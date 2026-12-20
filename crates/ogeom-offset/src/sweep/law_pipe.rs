//! The pipe shell under a frame law: mitred, in pieces at skew corners, round a closed spine.

use super::*;

/// The pipe shell under a frame law, mitred at corners.
#[allow(clippy::too_many_lines, clippy::too_many_arguments)]
pub(super) fn pipe_shell_law(
    model: &mut Model,
    profile: &Shape,
    spine: &Shape,
    law: &PipeLaw<'_>,
    exact_ends: bool,
    tolerance: f64,
    tol: Tolerances,
    walls: Option<&mut traced::TubeWalls>,
) -> OgeomResult<Built> {
    const AROUND: usize = 40;
    let frenet = matches!(law, PipeLaw::Frenet);
    let classic = matches!(law, PipeLaw::RotationMinimizing | PipeLaw::Frenet);

    if classic
        && let Some(exact) = exact_legs(model, profile, spine, frenet, tolerance, tol, walls)?
    {
        return Ok(exact);
    }
    let stations = frames::path_stations(model, spine, tol)?;
    let stations = if classic {
        stations
    } else {
        law_stations(model, spine, stations, law, tolerance, tol)?
    };
    // Corners: twin stations standing on one point with different headings.
    let corners: Vec<usize> = (0..stations.len() - 1)
        .filter(|&i| {
            stations[i].at.distance(stations[i + 1].at) <= tol.confusion()
                && (stations[i]
                    .tangent
                    .cross(stations[i + 1].tangent)
                    .magnitude()
                    > tol.angular()
                    || stations[i].tangent.dot(stations[i + 1].tangent) < 0.0)
        })
        .collect();
    // Every twin, corners and smooth junctions alike: each ends one run of
    // skin and starts the next, the two runs sharing the section there. A
    // smooth junction's mitre plane is its own section, so nothing shears.
    let kinks: Vec<usize> = (0..stations.len() - 1)
        .filter(|&i| stations[i].at.distance(stations[i + 1].at) <= tol.confusion())
        .collect();
    let ring = stations[0].at.distance(stations[stations.len() - 1].at) <= tol.confusion() * 10.0;
    if !classic && (ring || !corners.is_empty()) {
        ogeom_bail!(
            Construction,
            "an auxiliary or binormal law sweeps an open spine with no sharp corner"
        );
    }
    if !classic {
        return law_loft(
            model, profile, spine, &stations, law, None, exact_ends, tolerance, tol,
        );
    }
    if ring && kinks.is_empty() {
        let still = evolving::Ramp::level(0.0);
        return closed_pipe_shell(model, profile, spine, stations, law, &still, tolerance, tol);
    }
    // The cornered ring closes at its own wrap. Seamed on a corner, the
    // wrap is one more mitre; seamed mid-leg, the wrap's "mitre" plane is
    // the leg's own cross-section (both twin tangents are the leg's), and
    // the shear onto it moves nothing, so the two halves of that leg butt
    // together on the seam's own ring, coplanar walls meeting on it. The
    // solid is exact either way; the mid-leg seam merely leaves its leg in
    // two pieces.
    if frenet && !corners.is_empty() {
        ogeom_bail!(
            Construction,
            "a Frenet frame has no direction at a corner; sweep a cornered \
             spine with the rotation-minimizing frame"
        );
    }
    let normals = law_normals(model, spine, &stations, law, tolerance, tol)?;
    // A ring's frame must come home: carry once more across the wrap
    // corner, read the twist between departure and return, and spread it
    // along the arc: the smooth loop's own reconciliation, ending at a
    // mitre instead of a tangent join.
    let normals = if ring {
        let mut extended = stations.clone();
        extended.push(stations[0]);
        let carried = rmf_normals(&extended);
        let (n0, n_home) = (carried[0], carried[carried.len() - 1]);
        let t0 = stations[0].tangent;
        let twist = (n0.cross(n_home).dot(t0)).atan2(n0.dot(n_home));
        let mut lengths = vec![0.0_f64];
        for pair in extended.windows(2) {
            let held = lengths[lengths.len() - 1];
            lengths.push(held + pair[0].at.distance(pair[1].at));
        }
        let total = lengths[lengths.len() - 1];
        carried
            .iter()
            .take(stations.len())
            .enumerate()
            .map(|(i, n)| {
                let phi = -twist * lengths[i] / total;
                let t = extended[i].tangent;
                let v = *n * phi.cos() + t.cross(*n) * phi.sin();
                let v = v - t * v.dot(t);
                v / v.magnitude()
            })
            .collect()
    } else {
        normals
    };
    // At each corner both twin sections are thrown onto the bisector plane
    // along their own tangents; the mirror symmetry of the rotation-
    // minimizing frame lands them on one ring, the mitre both runs share.
    let mitre: Vec<Option<(Point, Vector)>> = {
        let mut out: Vec<Option<(Point, Vector)>> = vec![None; stations.len()];
        for &k in &kinks {
            let n = stations[k].tangent + stations[k + 1].tangent;
            if n.magnitude() <= tol.angular() {
                ogeom_bail!(
                    Construction,
                    "the spine doubles straight back on itself; no mitre \
                     plane divides that corner"
                );
            }
            out[k] = Some((stations[k].at, n));
            out[k + 1] = Some((stations[k + 1].at, n));
        }
        if ring {
            let wrap = stations.len() - 1;
            let n = stations[wrap].tangent + stations[0].tangent;
            if n.magnitude() <= tol.angular() {
                ogeom_bail!(
                    Construction,
                    "the spine doubles straight back on itself; no mitre \
                     plane divides that corner"
                );
            }
            out[wrap] = Some((stations[wrap].at, n));
            out[0] = Some((stations[0].at, n));
        }
        out
    };
    let runs: Vec<(usize, usize)> = {
        let mut out = Vec::with_capacity(kinks.len() + 1);
        let mut start = 0;
        for &k in &kinks {
            out.push((start, k));
            start = k + 1;
        }
        out.push((start, stations.len() - 1));
        out
    };
    // A mitred end between straight legs is a *shear*: the honest wall is
    // the run's own surface trimmed by the mitre plane, which for a
    // straight leg is exactly the ruled skin between its two end rings.
    // Under a law that turns the section along a straight leg, the leg's
    // wall is no ruled skin between its end rings.
    let straight = |rs: usize, re: usize| -> bool {
        if !classic {
            return false;
        }
        let t0 = stations[rs].tangent;
        (rs..=re).all(|i| stations[i].tangent.cross(t0).magnitude() <= tol.angular())
    };
    // Every corner as the pair of runs it stands between, the wrap
    // included, and whether either leg is curved. A curved leg's trim is
    // not a loft of its rows: the two legs' generators for one profile
    // point are followed (the leg's own curve, run straight on past the
    // corner) to where they meet, and each wall ends on that crossing.
    // Where the corner turns in the plane the crossing is exact; a skew
    // corner's generators miss each other, and that miss is refused.
    struct CornerPair {
        before: (usize, usize),
        after: (usize, usize),
        curved: bool,
    }
    let corner_pairs: Vec<CornerPair> = {
        let mut out = Vec::new();
        // A smooth junction joins its runs on their shared section; only a
        // corner that turns asks the generators where the walls meet.
        for pair in runs.windows(2) {
            out.push(CornerPair {
                before: pair[0],
                after: pair[1],
                curved: corners.contains(&pair[0].1)
                    && (!straight(pair[0].0, pair[0].1) || !straight(pair[1].0, pair[1].1)),
            });
        }
        if ring && runs.len() > 1 {
            let (before, after) = (runs[runs.len() - 1], runs[0]);
            let turns = stations[before.1]
                .tangent
                .cross(stations[after.0].tangent)
                .magnitude()
                > tol.angular()
                || stations[before.1].tangent.dot(stations[after.0].tangent) < 0.0;
            out.push(CornerPair {
                before,
                after,
                curved: turns && (!straight(before.0, before.1) || !straight(after.0, after.1)),
            });
        }
        out
    };
    let walk = SpineWalk {
        curves: walk_curves(model, spine)?,
        stations: &stations,
        normals: &normals,
    };
    let join_reach = tolerance.max(tol.confusion() * 100.0);
    let curved_join = |pair: &CornerPair, ab: (f64, f64)| -> OgeomResult<CornerJoin> {
        let join = walk.join(pair.before, pair.after, ab, tol)?;
        if join.gap > join_reach {
            ogeom_bail!(
                Construction,
                "a skew corner against a curved leg is still owed its frame \
                 law: the legs' generators miss by {}; see docs/CAPABILITIES.md, \
                 offset.sweeps",
                join.gap
            );
        }
        Ok(join)
    };
    // The curved corner a station is a twin of, if any.
    let curved_at = |i: usize| -> Option<&CornerPair> {
        corner_pairs
            .iter()
            .find(|pair| pair.curved && (pair.before.1 == i || pair.after.0 == i))
    };

    // The profile's loops: a face contributes every wire, holes included;
    // a bare wire is one loop.
    let loops: Vec<Shape> = match model.kind_of(profile)? {
        ShapeType::Face => explore(model, profile, Filter::OfType(ShapeType::Wire))?,
        ShapeType::Wire => vec![profile.clone()],
        other => ogeom_bail!(
            Construction,
            "a pipe shell sweeps a planar wire or face, not a {other:?}"
        ),
    };
    if loops.is_empty() {
        ogeom_bail!(Construction, "the profile has no loop to sweep");
    }
    let Some(plane) = ogeom_algo::find_plane(model, profile, tol)? else {
        ogeom_bail!(Construction, "a pipe shell sweeps a planar profile");
    };
    let t0 = stations[0].tangent;
    profile_square_at_start(model, &plane, spine, stations[0].at, tol)?;

    // Transport: each loop expressed in the start frame's own 2D
    // coordinates, then re-expressed in every station's frame. A loop of one
    // smooth closed edge skins as one wall; a faceted loop skins one strip
    // per edge, cornered at shared vertices, because no single fit can
    // speak a corner.
    let x0 = normals[0];
    let y0 = t0.cross(x0);
    let origin = stations[0].at;
    let flat = |p: Point| -> (f64, f64) { ((p - origin).dot(x0), (p - origin).dot(y0)) };
    // Points round the profile, in the start frame's coordinates.
    let probes: Vec<(f64, f64)> = {
        let mut out = Vec::new();
        for wire in &loops {
            out.extend(sample_wire(model, wire, AROUND, tol)?.into_iter().map(flat));
        }
        out
    };
    // A skew corner against a curved leg: the legs' generators miss, so
    // no join row closes the walls. Such a corner is a mitre instead: the
    // spine is split there, each side swept on straight past the corner
    // and trimmed by the mitre plane, and the pieces fused.
    let skew: Vec<(usize, usize)> = {
        let mut out = Vec::new();
        for pair in corner_pairs.iter().filter(|pair| pair.curved) {
            let mut worst = 0.0_f64;
            for ab in &probes {
                worst = worst.max(walk.join(pair.before, pair.after, *ab, tol)?.gap);
            }
            if worst > join_reach {
                out.push((pair.before.1, pair.after.0));
            }
        }
        out
    };
    if !skew.is_empty() {
        return mitred_pieces(
            model, profile, spine, &stations, &skew, ring, &probes, tolerance, tol,
        );
    }
    let place = |i: usize, (a, b): (f64, f64)| -> OgeomResult<Point> {
        if let Some(pair) = curved_at(i) {
            return Ok(curved_join(pair, (a, b))?.at);
        }
        let x = normals[i];
        let y = stations[i].tangent.cross(x);
        let p = stations[i].at + x * a + y * b;
        Ok(match mitre[i] {
            Some((corner, n)) => {
                let t = stations[i].tangent;
                p + t * ((corner - p).dot(n) / t.dot(n))
            }
            None => p,
        })
    };
    // Where a run's first section is the previous run's last (a smooth
    // junction, a corner's mitre or a curved corner's join row: the twin
    // stations place every profile point on one point), the two skins
    // share that section as one edge: a run adopts the previous run's end
    // row at its start, and the last run of a cornered ring adopts the
    // first run's start row at its end. Two fits of one section each stand
    // within their own error of it, but not within the sew's tolerance of
    // each other unless they happen to be the same fit. Away from a curved
    // corner placing is affine in the profile's coordinates, so agreement
    // on the probes round the profile is agreement everywhere.
    let one_section = |i: usize, j: usize| -> OgeomResult<bool> {
        for ab in &probes {
            if place(i, *ab)?.distance(place(j, *ab)?) > tol.confusion() {
                return Ok(false);
            }
        }
        Ok(true)
    };
    let mut butted_start = vec![false; runs.len()];
    for ri in 1..runs.len() {
        butted_start[ri] = corner_pairs
            .iter()
            .any(|pair| pair.curved && pair.after == runs[ri])
            || one_section(runs[ri - 1].1, runs[ri].0)?;
    }
    let butted_wrap = ring
        && runs.len() > 1
        && (corner_pairs.iter().any(|pair| {
            pair.curved && pair.before == runs[runs.len() - 1] && pair.after == runs[0]
        }) || one_section(runs[runs.len() - 1].1, runs[0].0)?);
    let shares_start = |ri: usize| -> bool { butted_start[ri] };
    let shares_end = |ri: usize| -> bool { butted_wrap && ri + 1 == runs.len() };
    // One profile point's generator along a re-rowed run: its parameter
    // against the length run from the column's start, and the whole length.
    struct RerowColumn {
        along: Vec<(f64, f64)>,
        length: f64,
    }
    // Where one profile point's generator on `run` meets the next leg's (at
    // its end) or the previous leg's (at its start), at a curved corner.
    let crossing =
        |run: (usize, usize), ab: (f64, f64), at_start: bool| -> OgeomResult<Option<CornerJoin>> {
            let pair = corner_pairs.iter().find(|pair| {
                pair.curved
                    && if at_start {
                        pair.after == run
                    } else {
                        pair.before == run
                    }
            });
            pair.map(|pair| curved_join(pair, ab)).transpose()
        };
    // Each end of one profile point's column on `run`: the crossing where
    // the run meets a curved corner there, else the end station. A crossing
    // past the middle of the run means the leg is shorter than the corner's
    // reach.
    let column_ends = |(rs, re): (usize, usize),
                       ab: (f64, f64)|
     -> OgeomResult<(Option<CornerJoin>, Option<CornerJoin>)> {
        let run = (rs, re);
        let (start, end) = (crossing(run, ab, true)?, crossing(run, ab, false)?);
        #[allow(clippy::cast_precision_loss)]
        let (rsf, ref_) = (rs as f64, re as f64);
        if start.as_ref().is_some_and(|j| j.s2 >= ref_ - 0.5)
            || end.as_ref().is_some_and(|j| j.s1 <= rsf + 0.5)
        {
            ogeom_bail!(
                Construction,
                "a leg is shorter than its corner's reach; the mitre would \
                 run off its far end"
            );
        }
        Ok((start, end))
    };
    // A straight run's column is its two ends, ruled: the trimmed prism
    // itself, whether an end is sheared onto a mitre plane or stands on a
    // curved corner's crossing.
    let straight_column = |(rs, re): (usize, usize), ab: (f64, f64)| -> OgeomResult<Vec<Point>> {
        let (start, end) = column_ends((rs, re), ab)?;
        Ok(vec![
            match start {
                Some(j) => j.at,
                None => place(rs, ab)?,
            },
            match end {
                Some(j) => j.at,
                None => place(re, ab)?,
            },
        ])
    };
    // A curved run with a crossing at either end is re-rowed whole: every
    // column runs its own generator from its start to its end, read at
    // fractions of its own arc length, so the skin's parameter across is
    // one for all columns. A column's pace differs between the leg's curve
    // and its straight extension, and a stretch skewed only near the corner
    // would pace each column differently. The skin is known everywhere
    // along its columns, so it is checked between its rows as well.
    let rerow_column = |(rs, re): (usize, usize), ab: (f64, f64)| -> OgeomResult<RerowColumn> {
        let run = (rs, re);
        let (start, end) = column_ends(run, ab)?;
        #[allow(clippy::cast_precision_loss)]
        let lo = start.map_or(rs as f64, |j| j.s2);
        #[allow(clippy::cast_precision_loss)]
        let hi = end.map_or(re as f64, |j| j.s1);
        // The length is read in eighths of a station on the stations' own
        // grid, so the run's end station, where the leg's curve gives way to
        // its straight extension and a generator off the spine changes its
        // pace, is a step's end. Read across it, one step would mix the two
        // paces and kink the column's parameter, which a cubic fit cannot
        // follow.
        let mut nodes: Vec<f64> = vec![lo];
        #[allow(clippy::cast_possible_truncation, clippy::cast_precision_loss)]
        {
            let mut m = (lo * 8.0).floor() as i64 + 1;
            while (m as f64) / 8.0 < hi {
                let sp = (m as f64) / 8.0;
                if sp - lo > 1e-9 && hi - sp > 1e-9 {
                    nodes.push(sp);
                }
                m += 1;
            }
        }
        nodes.push(hi);
        let mut along: Vec<(f64, f64)> = Vec::with_capacity(nodes.len());
        let mut prev: Option<Point> = None;
        let mut length = 0.0;
        for sp in nodes {
            let p = walk.generator(sp, run, ab, tol)?;
            if let Some(q) = prev {
                length += q.distance(p);
            }
            along.push((length, sp));
            prev = Some(p);
        }
        Ok(RerowColumn { along, length })
    };
    // The point a fraction `f` of the way along a re-rowed column.
    let rerowed_at =
        |run: (usize, usize), column: &RerowColumn, ab: (f64, f64), f: f64| -> OgeomResult<Point> {
            let along = &column.along;
            let target = column.length * f;
            let at = along
                .partition_point(|(l, _)| *l < target)
                .clamp(1, along.len() - 1);
            let ((l0, s0), (l1, s1)) = (along[at - 1], along[at]);
            let g = if l1 > l0 {
                ((target - l0) / (l1 - l0)).clamp(0.0, 1.0)
            } else {
                0.0
            };
            walk.generator(s0 + (s1 - s0) * g, run, ab, tol)
        };
    // A re-rowed run's skin known everywhere: the point `s` stations' worth
    // of the way along the column of profile point `ab` at `u`, each column
    // built once into `held`.
    #[allow(clippy::type_complexity)]
    let rerowed_point = |(rs, re): (usize, usize),
                         held: &std::cell::RefCell<ogeom_core::FastMap<u64, RerowColumn>>,
                         u: f64,
                         ab: (f64, f64),
                         s: f64|
     -> OgeomResult<Point> {
        if !held.borrow().contains_key(&u.to_bits()) {
            let column = rerow_column((rs, re), ab)?;
            held.borrow_mut().insert(u.to_bits(), column);
        }
        let held = held.borrow();
        #[allow(clippy::cast_precision_loss)]
        let f = (s - rs as f64) / (re - rs) as f64;
        rerowed_at((rs, re), &held[&u.to_bits()], ab, f)
    };
    // A curved run with no crossing at either end has its stations for
    // rows, and the frame carried between them places the profile anywhere
    // along it: its skin is checked between the stations too, its
    // parameter across even in the station index (an affine image of the
    // spine's own parameter along the run).
    let plain = |run: (usize, usize)| -> bool {
        !straight(run.0, run.1)
            && !corner_pairs
                .iter()
                .any(|pair| pair.curved && (pair.after == run || pair.before == run))
    };
    let along_run = |run: (usize, usize), s: f64, ab: (f64, f64)| -> OgeomResult<Point> {
        if s.fract() == 0.0 {
            #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
            let i = s as usize;
            place(i, ab)
        } else {
            walk.generator(s, run, ab, tol)
        }
    };
    let last = stations.len() - 1;

    enum LoopWall {
        Ring {
            ring0: Shape,
            ring1: Shape,
        },
        Chain {
            bottoms: Vec<Shape>,
            tops: Vec<Shape>,
        },
    }
    let mut faces: Vec<Shape> = Vec::new();
    let mut ends: Vec<LoopWall> = Vec::with_capacity(loops.len());
    for (li, wire) in loops.iter().enumerate() {
        let hole = li != 0;
        let edges = model.ordered_children_of(wire)?;
        let single_smooth = edges.len() == 1 && {
            let (curve, _) = spine_curve_of(model, &edges[0])?;
            !matches!(curve, ogeom_geom::Curve::Line(_))
                && ogeom_algo::edge_vertices(model, &edges[0])?.is_some_and(|(a, b)| a.is_same(&b))
        };
        if single_smooth {
            let profile_loop = section_loop(model, wire, None, tol)?;
            // One wall per smooth run: a fit across a corner speaks nothing,
            // and the twin stations put both runs' boundary rows on the one
            // mitred ring, where the sew joins them.
            let mut ring0: Option<Shape> = None;
            let mut ring1: Option<Shape> = None;
            for (ri, &(rs, re)) in runs.iter().enumerate() {
                // Each column the run's rows of one point of the profile,
                // read by arc length round it.
                let held = std::cell::RefCell::default();
                let skin = if plain((rs, re)) {
                    Skin::swept(
                        |f, s| along_run((rs, re), s, flat(profile_loop.at(f))),
                        fractions(AROUND),
                        (rs, re),
                        true,
                    )?
                } else if straight(rs, re) {
                    Skin::columns(
                        |f| straight_column((rs, re), flat(profile_loop.at(f))),
                        fractions(AROUND),
                        true,
                        false,
                        false,
                    )?
                } else {
                    Skin::swept(
                        |f, s| rerowed_point((rs, re), &held, f, flat(profile_loop.at(f)), s),
                        fractions(AROUND),
                        (rs, re),
                        true,
                    )?
                };
                let shared_start = shares_start(ri).then_some(()).and(ring1.as_ref());
                let shared_end = shares_end(ri).then_some(()).and(ring0.as_ref());
                let wall = skinned_wall(model, &skin, (shared_start, shared_end), tolerance, tol)?;
                faces.push(if hole {
                    wall.face.reversed()
                } else {
                    wall.face.clone()
                });
                if ring0.is_none() {
                    ring0 = Some(wall.ring0);
                }
                ring1 = Some(wall.ring1);
            }
            let (Some(ring0), Some(ring1)) = (ring0, ring1) else {
                ogeom_bail!(Construction, "the sweep produced no wall");
            };
            ends.push(LoopWall::Ring { ring0, ring1 });
        } else {
            // Shared corner vertices at both ends of every edge junction.
            let count = edges.len();
            let mut corner_flat: Vec<(f64, f64)> = Vec::with_capacity(count);
            for edge in &edges {
                // Already in the ring's own sense: a reversed edge's
                // vertices come back end first.
                let Some((start, _)) = ogeom_algo::edge_vertices(model, edge)? else {
                    ogeom_bail!(Construction, "a profile edge has no vertices");
                };
                let Some(data) = model.node(&start).and_then(|n| n.data().as_vertex()) else {
                    ogeom_bail!(Construction, "a profile vertex holds no data");
                };
                corner_flat.push(flat(start.transform(model.datums())?.apply(data.point)));
            }
            let make_corners = |model: &mut Model, station: usize| -> OgeomResult<Vec<Shape>> {
                let mut out = Vec::with_capacity(corner_flat.len());
                for ab in &corner_flat {
                    out.push(ogeom_algo::make_vertex(model, place(station, *ab)?).shape);
                }
                Ok(out)
            };
            // Corner vertex sets at every run boundary; a kink's twin
            // stations land on the same mitred points, so both runs take
            // the same vertex objects.
            let mut corners_at: Vec<Option<Vec<Shape>>> = vec![None; stations.len()];
            if ring {
                // The wrap is one corner: both runs take the same vertex
                // objects. Every corner's two sheared sections must land on
                // one ring for the loop to close; a planar ring's do
                // exactly, and a skew ring's (whose parallel-carried frame
                // leaves the far tangent's plane) do not, so the residue
                // is measured and the skew ring refused by name rather
                // than sewn hoping.
                let mut worst = 0.0_f64;
                for ab in &corner_flat {
                    worst = worst.max(place(last, *ab)?.distance(place(0, *ab)?));
                    for &k in &kinks {
                        worst = worst.max(place(k, *ab)?.distance(place(k + 1, *ab)?));
                    }
                }
                if worst > tolerance.max(tol.confusion() * 100.0) {
                    ogeom_bail!(
                        Construction,
                        "a skew-cornered ring's sections do not meet on \
                         their mitres; the out-of-plane corner's frame law \
                         is still owed; see docs/CAPABILITIES.md, offset.sweeps"
                    );
                }
                let set = make_corners(model, 0)?;
                if worst > tol.confusion() {
                    for v in &set {
                        model.widen(v, ogeom_core::Tolerance::new_in(worst * 2.0, tol)?)?;
                    }
                }
                corners_at[0] = Some(set.clone());
                corners_at[last] = Some(set);
            } else {
                corners_at[0] = Some(make_corners(model, 0)?);
                corners_at[last] = Some(make_corners(model, last)?);
            }
            for &k in &kinks {
                let set = make_corners(model, k)?;
                corners_at[k] = Some(set.clone());
                corners_at[k + 1] = Some(set);
            }

            // The loop's own centroid line, for orienting each strip.
            let hint_flat = {
                let mut a = 0.0;
                let mut b = 0.0;
                for (fa, fb) in &corner_flat {
                    a += fa;
                    b += fb;
                }
                #[allow(clippy::cast_precision_loss)]
                let n = count as f64;
                (a / n, b / n)
            };

            let mut bottoms = Vec::with_capacity(count);
            let mut tops = Vec::with_capacity(count);
            // Per run: the first strip's start rail, for the last strip to
            // close the loop on, and the previous strip's end rail, for
            // the next to start from: one edge for both, never two fits.
            let mut run_rails: Vec<(Option<Shape>, Option<Shape>)> = vec![(None, None); runs.len()];
            for (ei, edge) in edges.iter().enumerate() {
                let (curve, range) = profile_curve(model, edge, tol)?;
                let reversed = edge.orientation() == ogeom_topo::Orientation::Reversed;
                const ALONG_EDGE: usize = 8;
                let edge_flat = |f: f64| -> OgeomResult<(f64, f64)> {
                    let t = if reversed {
                        range.1 - (range.1 - range.0) * f
                    } else {
                        range.0 + (range.1 - range.0) * f
                    };
                    Ok(flat(curve.point_at(t, tol)?))
                };
                let next = (ei + 1) % count;
                let mut bottom: Option<Shape> = None;
                let mut top: Option<Shape> = None;
                for (ri, &(rs, re)) in runs.iter().enumerate() {
                    // Each column the run's rows of one point of the edge,
                    // at a fraction of its parameter range.
                    let held = std::cell::RefCell::default();
                    let skin = if plain((rs, re)) {
                        Skin::swept(
                            |f, s| along_run((rs, re), s, edge_flat(f)?),
                            fractions(ALONG_EDGE),
                            (rs, re),
                            false,
                        )?
                    } else if straight(rs, re) {
                        Skin::columns(
                            |f| straight_column((rs, re), edge_flat(f)?),
                            fractions(ALONG_EDGE),
                            false,
                            false,
                            false,
                        )?
                    } else {
                        Skin::swept(
                            |f, s| rerowed_point((rs, re), &held, f, edge_flat(f)?, s),
                            fractions(ALONG_EDGE),
                            (rs, re),
                            false,
                        )?
                    };
                    let shared_start = shares_start(ri).then_some(()).and(top.as_ref());
                    let shared_end = shares_end(ri).then_some(()).and(bottom.as_ref());
                    let mid_i = usize::midpoint(rs, re);
                    let hint = {
                        let x = normals[mid_i];
                        let y = stations[mid_i].tangent.cross(x);
                        stations[mid_i].at + x * hint_flat.0 + y * hint_flat.1
                    };
                    let (Some(from), Some(to)) = (&corners_at[rs], &corners_at[re]) else {
                        ogeom_bail!(Construction, "a run boundary has no corners");
                    };
                    let (first_rail0, prev_rail1) = run_rails[ri].clone();
                    let shared_rail0 = if ei > 0 { prev_rail1 } else { None };
                    let shared_rail1 = if ei + 1 == count && count > 1 {
                        first_rail0.clone()
                    } else {
                        None
                    };
                    let strip = skinned_strip(
                        model,
                        &skin,
                        (&from[ei], &from[next], &to[ei], &to[next]),
                        [
                            shared_start,
                            shared_end,
                            shared_rail0.as_ref(),
                            shared_rail1.as_ref(),
                        ],
                        hint,
                        hole,
                        tolerance,
                        tol,
                    )?;
                    run_rails[ri] = (
                        if ei == 0 {
                            Some(strip.rail0.clone())
                        } else {
                            first_rail0
                        },
                        Some(strip.rail1.clone()),
                    );
                    faces.push(strip.face.clone());
                    if bottom.is_none() {
                        bottom = Some(strip.bottom);
                    }
                    top = Some(strip.top);
                }
                let (Some(bottom), Some(top)) = (bottom, top) else {
                    ogeom_bail!(Construction, "the sweep produced no strip");
                };
                bottoms.push(bottom);
                tops.push(top);
            }
            ends.push(LoopWall::Chain { bottoms, tops });
        }
    }

    // A cap per end: one plane, one wire per loop, each edge's pcurve the
    // exact projection of its control net into the plane's chart. A ring
    // has no ends: its two boundary rings stand on one mitre plane and the
    // sew joins them.
    for end in 0..if ring { 0 } else { 2 } {
        let (at, outward) = if end == 0 {
            (stations[0].at, -stations[0].tangent)
        } else {
            (stations[last].at, stations[last].tangent)
        };
        let cap_plane = Plane::through(at, Direction::new(outward, tol)?);
        let mut loop_edges: Vec<Vec<Shape>> = Vec::with_capacity(ends.len());
        for wall in &ends {
            loop_edges.push(match wall {
                LoopWall::Ring { ring0, ring1 } => {
                    vec![if end == 0 {
                        ring0.clone()
                    } else {
                        ring1.clone()
                    }]
                }
                LoopWall::Chain { bottoms, tops } => {
                    if end == 0 {
                        bottoms.clone()
                    } else {
                        tops.clone()
                    }
                }
            });
        }
        let mut reach = 1.0_f64;
        for edges in &loop_edges {
            for edge in edges {
                let (curve, range) = spine_curve_of(model, edge)?;
                for t in 0..8 {
                    let p =
                        curve.point_at(range.0 + (range.1 - range.0) * f64::from(t) / 8.0, tol)?;
                    reach = reach.max(p.distance(at) * 2.0);
                }
            }
        }
        let cap_surface: SurfaceGeometry =
            PlaneSurface::over(cap_plane, (-reach, reach), (-reach, reach))?.into();
        // The material on the left of each ring about the outward normal:
        // the profile's first loop is its outer one.
        let mut wires: Vec<Shape> = Vec::with_capacity(loop_edges.len());
        for (li, edges) in loop_edges.iter().enumerate() {
            let ring = walked_about(model, edges, outward, li == 0, tol)?;
            wires.push(ogeom_algo::make_wire(model, &ring, tol)?.shape);
        }
        let face = ogeom_algo::make_face(model, cap_surface.clone(), &wires, tol)?.shape;
        let cap_id = {
            let Some(node) = model.node(&face) else {
                ogeom_bail!(Dangling, "the cap just built is not in this model");
            };
            let ogeom_topo::NodeData::Face(data) = node.data() else {
                ogeom_bail!(Construction, "the cap holds no face data");
            };
            data.surface
        };
        let frame = cap_plane.frame();
        for edges in &loop_edges {
            for edge in edges {
                let (curve, range) = spine_curve_of(model, edge)?;
                let ogeom_geom::Curve::BSpline(bs) = &curve else {
                    ogeom_bail!(Construction, "a swept ring is not a spline");
                };
                // A planar polynomial spline's chart image is the same-degree
                // spline of the projected control points: affine, so exact.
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
    let mut built = if ring {
        // A holed ring sews into one shell per profile loop: the outer
        // bounds the material, each hole a void tunnel. Largest bound
        // first, the voids' faces already turned at build.
        if sewn.shells.is_empty() {
            ogeom_bail!(Construction, "the pipe shell did not close");
        }
        for shell in &sewn.shells {
            if !ogeom_algo::is_shell_closed(model, shell)? {
                ogeom_bail!(Construction, "the pipe shell did not close");
            }
        }
        let mut ordered = sewn.shells.clone();
        let mut sized: Vec<(f64, Shape)> = Vec::with_capacity(ordered.len());
        for shell in ordered.drain(..) {
            let bound = ogeom_algo::shape_bounds(model, &shell, tol)?;
            sized.push((bound.diagonal(), shell));
        }
        sized.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap_or(core::cmp::Ordering::Equal));
        let shells: Vec<Shape> = sized.into_iter().map(|(_, s)| s).collect();
        make_solid(model, &shells)?
    } else {
        if sewn.shells.len() != 1 || !ogeom_algo::is_shell_closed(model, &sewn.shells[0])? {
            if diag::enabled(Channel::Sweep) {
                ogeom_core::diag!(
                    Channel::Sweep,
                    "SWEEP: {} shells, {} free edges from {} faces",
                    sewn.shells.len(),
                    sewn.free_edges.len(),
                    faces.len()
                );
                for edge in &sewn.free_edges {
                    let (curve, range) = spine_curve_of(model, edge)?;
                    let a = curve.point_at(range.0, tol)?;
                    let b = curve.point_at(range.1, tol)?;
                    let m = curve.point_at(f64::midpoint(range.0, range.1), tol)?;
                    let t = model.tolerance_of(edge)?.map_or(0.0, |t| t.get());
                    ogeom_core::diag!(
                        Channel::Sweep,
                        "  free ({:.3},{:.3},{:.3}) -> ({:.3},{:.3},{:.3}) via ({:.3},{:.3},{:.3}) tol {t:.2e}",
                        a.x,
                        a.y,
                        a.z,
                        b.x,
                        b.y,
                        b.z,
                        m.x,
                        m.y,
                        m.z
                    );
                }
            }
            ogeom_bail!(Construction, "the pipe shell did not close");
        }
        make_solid(model, std::slice::from_ref(&sewn.shells[0]))?
    };
    built.history.generate(profile, built.shape.clone());
    built.history.generate(spine, built.shape.clone());
    Ok(built)
}

/// An edge's 3D curve and range, cloned out of the model.
/// A pipe shell whose spine turns a skew corner against a curved leg,
/// built as pieces between such corners and fused.
///
/// With the frame reflected across the mitre plane, a straight leg's walls
/// and a curved leg's cut that plane in sections that differ on the inside
/// of the turn: no single join row closes both. Each piece is swept on
/// straight past its corners (the frame carries unchanged along a straight
/// run), trimmed by each corner's mitre plane, and the pieces fused: where
/// their sections on the plane coincide the caps melt, and where they
/// differ the difference stands as a face of the mitre plane. Exact, and
/// the plain mitre wherever the two sections agree.
#[allow(clippy::too_many_arguments, reason = "one construction, all its data")]
fn mitred_pieces(
    model: &mut Model,
    profile: &Shape,
    spine: &Shape,
    stations: &[SpineStation],
    skew: &[(usize, usize)],
    ring: bool,
    probes: &[(f64, f64)],
    tolerance: f64,
    tol: Tolerances,
) -> OgeomResult<Built> {
    if model.kind_of(profile)? == ShapeType::Wire {
        // A closed planar wire sweeps the walls of the face it bounds: the
        // solid pieces are mitred and fused as for that face, and its end
        // caps (on the planes square to the spine's ends) are taken off.
        if !ogeom_algo::is_wire_closed(model, profile, tol)? {
            ogeom_bail!(
                Construction,
                "a skew corner against a curved leg is mitred by fusing solid \
                 pieces; an open wire bounds no face to sweep round it"
            );
        }
        let face = bounded_face(model, profile, tol)?;
        let solid = mitred_pieces(
            model, &face, spine, stations, skew, ring, probes, tolerance, tol,
        )?
        .shape;
        let ends: Vec<(Point, Vector)> = if ring {
            Vec::new()
        } else {
            vec![
                (stations[0].at, stations[0].tangent),
                (
                    stations[stations.len() - 1].at,
                    stations[stations.len() - 1].tangent,
                ),
            ]
        };
        let shape = walls_of(model, &solid, &ends, tol)?;
        let mut history = History::new();
        history.generate(profile, shape.clone());
        history.generate(spine, shape.clone());
        return Ok(Built::new(shape, history));
    }
    if model.kind_of(profile)? != ShapeType::Face {
        ogeom_bail!(Construction, "a pipe shell sweeps a planar wire or face");
    }
    let edges: Vec<Shape> = match model.kind_of(spine)? {
        ShapeType::Edge => vec![spine.clone()],
        _ => model.ordered_children_of(spine)?,
    };
    let normals = rmf_normals(stations);
    let reach_out = probes
        .iter()
        .map(|(a, b)| a.hypot(*b))
        .fold(0.0_f64, f64::max);

    // Each split corner: the junction's edges, its point, the tangents
    // either side, the frame the far side starts in, and how far each side
    // runs on past it to cover the mitre plane across the whole profile.
    struct Split {
        edge_before: usize,
        at: Point,
        before: Vector,
        after: Vector,
        frame_after: Vector,
        run_on: f64,
    }
    let mut splits: Vec<Split> = Vec::with_capacity(skew.len());
    for &(k, next) in skew {
        let (before, after) = (stations[k].tangent, stations[next].tangent);
        let turn = before.dot(after).clamp(-1.0, 1.0).acos();
        let half = (turn * 0.5).cos();
        if half < 0.05 {
            ogeom_bail!(
                Construction,
                "the spine all but doubles back at a corner; a mitre there \
                 runs off to infinity"
            );
        }
        splits.push(Split {
            edge_before: stations[k].edge,
            at: stations[k].at,
            before,
            after,
            frame_after: normals[next],
            // The mitre plane stands at most `R·tan(φ/2)` past the corner
            // along either leg for a profile reaching `R` from the spine;
            // half as far again clears it with room.
            run_on: reach_out * ((turn * 0.5).tan() * 1.5 + 0.1),
        });
    }
    splits.sort_by_key(|s| s.edge_before);

    // Pieces as runs of spine edges, each between split corners (or the
    // open spine's own ends).
    let count = edges.len();
    let mut pieces: Vec<(Vec<usize>, Option<usize>, Option<usize>)> = Vec::new();
    if ring {
        for (i, split) in splits.iter().enumerate() {
            let next = &splits[(i + 1) % splits.len()];
            let mut run = Vec::new();
            let mut e = (split.edge_before + 1) % count;
            loop {
                run.push(e);
                if e == next.edge_before {
                    break;
                }
                e = (e + 1) % count;
            }
            pieces.push((run, Some(i), Some((i + 1) % splits.len())));
        }
    } else {
        let mut first = 0;
        for (i, split) in splits.iter().enumerate() {
            pieces.push((
                (first..=split.edge_before).collect(),
                i.checked_sub(1),
                Some(i),
            ));
            first = split.edge_before + 1;
        }
        pieces.push(((first..count).collect(), splits.len().checked_sub(1), None));
    }

    let x0 = normals[0];
    let start_frame = Frame::new(
        stations[0].at,
        Direction::new(stations[0].tangent, tol)?,
        Direction::new(x0, tol)?,
        tol,
    )?;
    // One block per split, standing on the mitre plane on the far side of
    // the corner: the piece before the corner is cut by it and the piece
    // after keeps what it shares with it, so both sides' caps are pieces
    // of the block's one face, on one surface and one chart, which is what
    // lets the fuse melt them.
    let mut blocks: Vec<Shape> = Vec::with_capacity(splits.len());
    for split in &splits {
        let n = (split.before + split.after) / (split.before + split.after).magnitude();
        let normal = Direction::new(n, tol)?;
        let plane = Plane::through(split.at, normal);
        let reach = (split.run_on + reach_out) * 4.0;
        let frame = plane.frame();
        let (u, v) = (frame.x().vector(), frame.y().vector());
        let corners: Vec<Point> = [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)]
            .iter()
            .map(|(a, b)| split.at + u * (a * reach) + v * (b * reach))
            .collect();
        let wire = ogeom_algo::make_polygon(model, &corners, true, tol)?.shape;
        let edges = explore(model, &wire, Filter::OfType(ShapeType::Edge))?;
        let surface: SurfaceGeometry = PlaneSurface::over(
            plane,
            (-reach * 2.0, reach * 2.0),
            (-reach * 2.0, reach * 2.0),
        )?
        .into();
        let base = ogeom_algo::make_face_with_pcurves(model, surface, &[edges], tol)?.shape;
        let block = ogeom_algo::make_prism(model, &base, n * (reach * 2.0), tol)?.shape;
        blocks.push(block);
    }

    let mut joined: Vec<Shape> = Vec::new();
    for (run, start, end) in pieces {
        let mut wire_edges: Vec<Shape> = Vec::new();
        let traversal = |model: &Model, e: usize, at_start: bool| -> OgeomResult<Shape> {
            // In the spine's own sense: a reversed edge's vertices come
            // back end first.
            let Some((a, b)) = ogeom_algo::edge_vertices(model, &edges[e])? else {
                ogeom_bail!(Construction, "a spine edge has no vertices");
            };
            Ok(if at_start { a } else { b })
        };
        if let Some(i) = start {
            let split = &splits[i];
            let far = ogeom_algo::make_vertex(model, split.at - split.after * split.run_on).shape;
            let near = traversal(model, run[0], true)?;
            let line: ogeom_geom::Curve =
                LineCurve::segment(split.at - split.after * split.run_on, split.at, tol)?.into();
            let domain = line.domain();
            wire_edges
                .push(ogeom_algo::make_edge_between(model, line, domain, &far, &near, tol)?.shape);
        }
        wire_edges.extend(run.iter().map(|&e| edges[e].clone()));
        if let Some(i) = end {
            let split = &splits[i];
            let near = traversal(model, run[run.len() - 1], false)?;
            let far = ogeom_algo::make_vertex(model, split.at + split.before * split.run_on).shape;
            let line: ogeom_geom::Curve =
                LineCurve::segment(split.at, split.at + split.before * split.run_on, tol)?.into();
            let domain = line.domain();
            wire_edges
                .push(ogeom_algo::make_edge_between(model, line, domain, &near, &far, tol)?.shape);
        }
        let sub_spine = ogeom_algo::make_wire(model, &wire_edges, tol)?.shape;
        // The profile where this piece starts: the spine's own start keeps
        // the caller's; a piece starting past a corner takes the profile
        // moved into the frame the corner's far side starts in, set back
        // along its run-on.
        let placed = match start {
            None => profile.clone(),
            Some(i) => {
                let split = &splits[i];
                let target = Frame::new(
                    split.at - split.after * split.run_on,
                    Direction::new(split.after, tol)?,
                    Direction::new(split.frame_after, tol)?,
                    tol,
                )?;
                let motion = Transform::from_frame(&target) * Transform::to_frame(&start_frame);
                realized_profile(model, profile, &motion, tol)?
            }
        };
        let mut piece = pipe_shell_plain(model, &placed, &sub_spine, tolerance, tol)?.shape;
        if model.kind_of(&piece)? != ShapeType::Solid {
            ogeom_bail!(Construction, "a mitred piece did not sweep into a solid");
        }
        if let Some(i) = start {
            piece = ogeom_bool::common(model, &piece, &blocks[i], tol)?.shape;
        }
        if let Some(i) = end {
            piece = ogeom_bool::cut(model, &piece, &blocks[i], tol)?.shape;
        }
        joined.push(piece);
    }
    let result = fuse_in_order(model, joined, tol)?;
    let Some(shape) = result else {
        ogeom_bail!(Construction, "the spine produced no piece to sweep");
    };
    let mut history = History::new();
    history.generate(profile, shape.clone());
    for edge in &edges {
        history.generate(edge, shape.clone());
    }
    Ok(Built::new(shape, history))
}

/// The pipe shell around a spine that loops back on itself: one wall,
/// closed both ways round, no caps at all.
///
/// The frames are rotation-minimizing with the loop's holonomy paid off:
/// transported round a closed spine, the frame comes home twisted by some
/// angle, and that twist is spread back along the arc so the last station's
/// frame *is* the first's; without it the closed fit fights a helical
/// grid. The profile may be smooth or faceted, and each hole sweeps a void
/// tunnel of its own shell; the Frenet law rides the loop as well.
///
/// The auxiliary and binormal laws set a frame at each point of the spine,
/// single-valued round it, so theirs need no reconciling: the law gives
/// the normal at each station and between them, and the skin is held to
/// `tolerance` against it. A `twist` law of the length run turns the
/// section about the spine, ending on whole turns, or a part of one the
/// section's symmetry brings home onto itself (see `turned_loop_shell`),
/// refused by name otherwise.
#[allow(clippy::too_many_arguments, clippy::too_many_lines)]
pub(super) fn closed_pipe_shell(
    model: &mut Model,
    profile: &Shape,
    spine: &Shape,
    mut stations: Vec<SpineStation>,
    law: &PipeLaw<'_>,
    twist: &evolving::Ramp,
    tolerance: f64,
    tol: Tolerances,
) -> OgeomResult<Built> {
    let frenet = matches!(law, PipeLaw::Frenet);
    let classic = matches!(law, PipeLaw::RotationMinimizing | PipeLaw::Frenet);
    // The walk visits the join twice; the loop owns it once.
    let Some(home) = stations.pop() else {
        ogeom_bail!(Construction, "a closed spine needs room to turn");
    };
    if stations.len() < 3 {
        ogeom_bail!(Construction, "a closed spine needs room to turn");
    }
    // A sharp corner is a kink, and a kinked ring is mitred by the caller;
    // one arriving here has a heading that jumps between two stations.
    for i in 0..stations.len() {
        let next = &stations[(i + 1) % stations.len()];
        if stations[i].tangent.dot(next.tangent) < 0.9 {
            ogeom_bail!(
                Construction,
                "a closed spine turns too sharply between two of its stations to skin"
            );
        }
    }

    let loops: Vec<Shape> = match model.kind_of(profile)? {
        ShapeType::Face => explore(model, profile, Filter::OfType(ShapeType::Wire))?,
        ShapeType::Wire => vec![profile.clone()],
        other => ogeom_bail!(
            Construction,
            "a pipe shell sweeps a planar wire or face, not a {other:?}"
        ),
    };
    // Every wire sweeps its own closed shell: the outer boundary first,
    // each hole a void tunnel inside it.
    let profile_loop = &loops[0];
    let edges = model.ordered_children_of(profile_loop)?;
    let smooth = edges.len() == 1
        && ogeom_algo::edge_vertices(model, &edges[0])?.is_some_and(|(a, b)| a.is_same(&b));
    let Some(plane) = ogeom_algo::find_plane(model, profile, tol)? else {
        ogeom_bail!(Construction, "a pipe shell sweeps a planar profile");
    };
    let t0 = stations[0].tangent;
    profile_square_at_start(model, &plane, spine, stations[0].at, tol)?;

    // Frames with the loop's mismatch paid off: carry once more back to the
    // start, read the twist between departure and return, and spread it
    // along the arc. Rotation-minimizing frames owe this for their
    // holonomy; the Frenet law owes it too, because straight stretches
    // carry the frame through by continuation and the continuation is
    // path-dependent. One reconciliation serves both.
    let mut normals: Vec<Vector> = if !classic {
        law_normals(model, spine, &stations, law, tolerance, tol)?
    } else if frenet {
        // The Frenet frame is the spine's own, single-valued round a loop:
        // read with wrapped neighbours it closes on itself and owes no
        // reconciliation. Read from a walk that visits the join twice it
        // does not: the one-sided differences at the walk's two ends
        // disagree with the interior, and the strips built on them miss
        // each other at the join by that kink.
        frenet_normals_closed(&stations, &walk_curves(model, spine)?, tol)?
    } else {
        let mut extended = stations.clone();
        extended.push(stations[0]);
        let carried = rmf_normals(&extended);
        let (n0, n_home) = (carried[0], carried[carried.len() - 1]);
        let twist = (n0.cross(n_home).dot(t0)).atan2(n0.dot(n_home));
        let mut lengths = vec![0.0_f64];
        for pair in extended.windows(2) {
            let last = lengths[lengths.len() - 1];
            lengths.push(last + pair[0].at.distance(pair[1].at));
        }
        let total = lengths[lengths.len() - 1];
        carried
            .iter()
            .take(stations.len())
            .enumerate()
            .map(|(i, n)| {
                let phi = -twist * lengths[i] / total;
                let t = extended[i].tangent;
                *n * phi.cos() + t.cross(*n) * phi.sin()
            })
            .collect()
    };
    for (n, station) in normals.iter_mut().zip(&stations) {
        // Re-square each corrected normal against its own tangent.
        let v = *n - station.tangent * n.dot(station.tangent);
        *n = v / v.magnitude();
    }

    let x0 = normals[0];
    let origin = stations[0].at;
    // The way round once more to its start, at the end of the spine's
    // range, so the frame is carried between the last station and home.
    let (round, round_normals) = {
        let mut round = stations.clone();
        round.push(SpineStation {
            tangent: stations[0].tangent,
            ..home
        });
        let mut normals = normals.clone();
        normals.push(normals[0]);
        (round, normals)
    };
    let walk = SpineWalk {
        curves: walk_curves(model, spine)?,
        stations: &round,
        normals: &round_normals,
    };
    let guide = guide_curves(model, law)?;
    let lengths = if twist.is_level(0.0) {
        None
    } else {
        Some(evolving::SpineLengths::of(&walk.curves, tol)?)
    };
    let home = round.len() - 1;
    // A twist of part of a turn brings the section home turned onto
    // itself only where its symmetry closes it; each loop's shell sees to
    // that, and the section reads the whole twist at home.
    let end = twist.end();
    let turned = (end - (end / core::f64::consts::TAU).round() * core::f64::consts::TAU).abs()
        > tol.angular();
    // The share of the length run to `s`, which the twist turns the
    // section in proportion to.
    let share = |s: f64| -> OgeomResult<f64> {
        let Some(lengths) = &lengths else {
            return Ok(0.0);
        };
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let station = (s.fract() == 0.0).then(|| (s as usize) % home);
        let (edge, at_t) = match station {
            Some(0) => return Ok(if turned && s > 0.0 { 1.0 } else { 0.0 }),
            Some(i) => (round[i].edge, round[i].t),
            None => {
                let j = s.floor();
                #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
                let place = walk.place_between(j as usize, s - j);
                place
            }
        };
        lengths.fraction(&walk.curves, edge, at_t, tol)
    };
    // A station's own frame at a station, the home station the first
    // again; between them the frame carried, or the law's own; then the
    // twist the length run to there turns the section by.
    let carried = |s: f64, (a, b): (f64, f64)| -> OgeomResult<Point> {
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let station = (s.fract() == 0.0).then(|| (s as usize) % home);
        let (p, t, x) = if let Some(i) = station {
            let station = &round[i];
            (station.at, station.tangent, round_normals[i])
        } else {
            let (p, t, x) = walk.frame_at(s, (0, home), tol)?;
            let x = if classic {
                x
            } else {
                let here = SpineStation {
                    at: p,
                    tangent: t,
                    ..round[0]
                };
                law_normals_on(&guide, &[], &[here], law, tolerance, tol)?[0]
            };
            (p, t, x)
        };
        let (a, b) = if lengths.is_some() {
            let (sin, cos) = twist.at(share(s)?).sin_cos();
            (a * cos - b * sin, a * sin + b * cos)
        } else {
            (a, b)
        };
        Ok(p + x * a + t.cross(x) * b)
    };
    let mut shells: Vec<Shape> = Vec::with_capacity(loops.len());
    for (li, wire) in loops.iter().enumerate() {
        let wire_edges = model.ordered_children_of(wire)?;
        let wire_smooth = wire_edges.len() == 1
            && ogeom_algo::edge_vertices(model, &wire_edges[0])?
                .is_some_and(|(a, b)| a.is_same(&b));
        let shell = if turned {
            turned_loop_shell(
                model,
                &wire_edges,
                wire_smooth,
                &round,
                &carried,
                &share,
                (origin, x0),
                tolerance,
                tol,
            )?
        } else {
            closed_loop_shell(
                model,
                wire,
                &wire_edges,
                wire_smooth,
                &round,
                &carried,
                (origin, x0),
                tolerance,
                tol,
            )?
        };
        // The material side follows each loop's own winding, so it is
        // read off the shell itself: the outer shell faces out of what it
        // encloses, a void's faces toward its tunnel.
        let enclosed = shell_signed_volume(model, &shell, tol)?;
        let outward = enclosed > 0.0;
        shells.push(if outward == (li == 0) {
            shell
        } else {
            shell.reversed()
        });
    }
    let mut built = make_solid(model, &shells)?;
    built.history.generate(profile, built.shape.clone());
    built.history.generate(spine, built.shape.clone());
    let _ = (smooth, profile_loop, edges);
    Ok(built)
}

/// The volume a closed shell encloses as it faces, from its mesh: negative
/// where its faces point into what it bounds.
fn shell_signed_volume(model: &Model, shell: &Shape, tol: Tolerances) -> OgeomResult<f64> {
    Ok(ogeom_mesh::triangulate(model, shell, ogeom_mesh::Deflection::default(), tol)?.volume())
}
