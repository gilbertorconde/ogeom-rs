//! Rounds between two faces that share no edge where the ball's seat has no
//! closed form: surfaces at a slant to each other, or a B-spline face.
//!
//! With no edge of the solid to run along, the ball is guided by where the
//! two surfaces cross (the corner it rounds) or, between faces whose
//! surfaces do not cross, by where their offsets by the radius cross (the
//! path of the ball's centre). It is marched along that guide on the two
//! surfaces, carried on past the faces, and the round spans the stations
//! where it touches both faces: the band fitted through the ball's arcs,
//! as the marched edge blend fits it.
//!
//! Where the ball touches each face is a line on it: the touch points, at
//! the guide's parameters, fitted together with their places in the face's
//! chart. A face the ball leaves is cut along that line, which settles
//! exactly where the line enters and leaves the face, each time it crosses
//! it, and the round is a run over each overlap of the two faces'
//! stretches.
//!
//! Between faces of a solid the corner between the band and the crease is
//! built as the marched edge blend builds it and cut off or fused on: a
//! ring where the ball touches both faces all the way round a closed seat,
//! and otherwise capped at each end of the run in the ball's section there,
//! as the open marched edge blend caps its run. Between separate faces each
//! face is cut back to its line of contact, keeping the piece beyond each
//! stretch of it, and the rounds sewn between them: over the overlaps of
//! the faces' stretches, or, where the ball touches
//! both all the way round a closed seat, as a band closed round the loop
//! between two closed lines of contact.

use ogeom_algo::{
    Built, History, attach_pcurve, make_edge, make_edge_between, make_vertex, project_on_curve,
    project_on_surface, shape_bounds,
};
use ogeom_core::{OgeomError, OgeomResult, Tolerance, Tolerances, ogeom_bail};
use ogeom_geom::{
    Curve, Curve3d as _, CylinderSurface, OffsetSurface, PlanarCurve, PlaneSurface, Surface as _,
    SurfaceGeometry,
};
use ogeom_intersect::{IntersectOptions, Marching, SurfaceIntersection};
use ogeom_math::{Aabb, Point, Point2, Vector, solve};
use ogeom_topo::{
    Filter, Location, Model, NodeData, Orientation, Shape, ShapeType, SurfaceId, explore,
    explore_unique,
};

use crate::march::{BlendStop, MarchedBlend, Sides, march_blend_seeded, seat_section};
use crate::marched::{band_fit_target, fit_open_band};
use crate::sheet_curved::{Marched, cut_chain_to_runs, cut_to_runs, marched_round, unplaced_face};
use crate::support::edge_curve;

/// The two faces' surfaces as the ball rolls on them, carried on past the
/// faces: a plane's or a cylinder's window widened, a B-spline patch
/// continued as itself on every open side. Each is written back as the
/// face's own surface, the same parameters over a wider window, so the
/// lines of contact cut the faces on the surfaces they were marched on.
#[derive(Clone)]
pub(crate) struct Hosts {
    ids: [SurfaceId; 2],
    surfaces: [SurfaceGeometry; 2],
    /// One where the face runs with its surface's normal, minus one where
    /// it runs against it.
    signs: [f64; 2],
    /// Whether a line of contact whose fit misses ten confusion distances,
    /// or whose chart image misses a thousandth of that, may be taken held
    /// to the round's own fit: for a caller that checks what it builds.
    loose: bool,
}

impl Hosts {}

/// The two faces' surfaces, carried on past the faces once for every seat
/// read between them.
pub(crate) fn hosts_of(
    model: &mut Model,
    faces: [&Shape; 2],
    radius: f64,
    tol: Tolerances,
) -> OgeomResult<Hosts> {
    let mut reach = radius * crate::marched::HOST_REACH;
    for face in faces {
        reach += shape_bounds(model, face, tol)?.diagonal();
    }
    let mut ids = Vec::with_capacity(2);
    let mut surfaces = Vec::with_capacity(2);
    let mut signs = [1.0; 2];
    for (f, face) in faces.iter().enumerate() {
        let (id, surface, _) = unplaced_face(model, face)?;
        let surface = match surface {
            SurfaceGeometry::Plane(plane) => {
                let ((u0, u1), (v0, v1)) = plane.domain();
                PlaneSurface::over(
                    plane.plane(),
                    (u0 - reach, u1 + reach),
                    (v0 - reach, v1 + reach),
                )?
                .into()
            }
            SurfaceGeometry::Cylinder(cylinder) => {
                let (_, (h0, h1)) = cylinder.domain();
                CylinderSurface::new(cylinder.cylinder(), (h0 - reach, h1 + reach))?.into()
            }
            SurfaceGeometry::BSpline(patch) => SurfaceGeometry::BSpline(
                crate::marched::continued_patch(patch, radius * crate::marched::HOST_REACH, tol),
            ),
            // An extruded wall over an open profile: the profile continued
            // past both ends, its sweep widened, the face's own parameters
            // kept. A closed profile has no end to run past.
            SurfaceGeometry::Extrusion(swept) => match swept.curve() {
                ogeom_geom::Curve::BSpline(profile)
                    if !profile.is_periodic() && !swept.curve().is_closed(tol) =>
                {
                    let grown = profile
                        .extended(false, reach, 2, tol)?
                        .extended(true, reach, 2, tol)?;
                    let (_, (v0, v1)) = swept.domain();
                    ogeom_geom::ExtrusionSurface::over(
                        grown.into(),
                        swept.direction(),
                        (v0 - reach, v1 + reach),
                    )?
                    .into()
                }
                _ => SurfaceGeometry::Extrusion(swept),
            },
            SurfaceGeometry::Trimmed(_) | SurfaceGeometry::Offset(_) => ogeom_bail!(
                Construction,
                "a round between faces that share no edge rolls on surfaces with their own \
                 chart; a trimmed or offset face is refused"
            ),
            other => other,
        };
        if let Some(held) = model.geometry_mut().surface_mut(id) {
            *held = surface.clone();
        }
        if face.orientation() == Orientation::Reversed {
            signs[f] = -1.0;
        }
        ids.push(id);
        surfaces.push(surface);
    }
    let [first, second] = [surfaces[0].clone(), surfaces[1].clone()];
    Ok(Hosts {
        ids: [ids[0], ids[1]],
        surfaces: [first, second],
        signs,
        loose: false,
    })
}

/// Where a face's stretches of the ball's line of contact lie on it.
pub(crate) struct FaceStretch {
    /// The pieces of the face on the far side of the line from the round.
    pieces: Vec<Shape>,
    /// Each stretch of the line on the face, in order along the guide.
    cuts: Vec<FaceCut>,
    /// The line's curve, parameterized as the guide.
    line: Curve,
}

/// One stretch of a line of contact across its face.
struct FaceCut {
    /// The edges the line cut the face along, end to end: more than one
    /// where it crosses the face's seam.
    edges: Vec<Shape>,
    /// The guide's parameters where the line enters and leaves the face.
    span: (f64, f64),
    /// Which of the face's kept pieces lies beyond it.
    piece: usize,
}

impl FaceStretch {
    fn spans(&self) -> Vec<(f64, f64)> {
        self.cuts.iter().map(|c| c.span).collect()
    }
}

/// How much of the marched seat the round takes.
pub(crate) enum Run {
    /// The whole loop: the ball touches both faces all the way round.
    Closed,
    /// The overlaps of the two faces' stretches, a run over each.
    Open(Box<[FaceStretch; 2]>),
    /// Between faces of a solid, the stretches of the seat where the ball
    /// touches both, each ended where it leaves one: the corner is capped
    /// in the ball's section at each end of each run.
    Capped,
}

/// A marched seat between two faces: the stations the round spans, the
/// guide they were marched along, and the surfaces they stand on.
pub(crate) struct PairSeat {
    hosts: Hosts,
    guide: Curve,
    /// The stations: the loop for a closed run; otherwise each run with its
    /// exact end sections, in order along the guide, the runs in order
    /// along it too.
    runs: Vec<MarchedBlend>,
    run: Run,
    /// For a seat between faces of a solid, two points beside the middle of
    /// each run's ball's arc where the solid says which side of the faces
    /// the ball rolls on: one just off the arc toward the crease, where it
    /// says whether the corner is material, and one as far inside the
    /// ball, where it says whether the ball's lune is.
    probes: Vec<[Point; 2]>,
}

impl PairSeat {
    pub(crate) fn probes(&self) -> &[[Point; 2]] {
        &self.probes
    }

    /// Whether the round runs all the way round a closed seat.
    pub(crate) const fn closed(&self) -> bool {
        matches!(self.run, Run::Closed)
    }
}

/// The marched seat of a ball of `radius` touching both faces, on the side
/// each face's normal points to, or behind both with `behind`. `hosts` are
/// the faces' surfaces as [`hosts_of`] carries them on.
///
/// Between faces of `solid` the corner is where the surfaces cross: only
/// that crossing guides the ball, and the round runs all the way round a
/// closed seat or ends where the ball leaves a face or where the solid's
/// edges along the crease end. Between separate faces, where the surfaces
/// do not cross, their offsets' crossing (the ball's own centre line)
/// guides it.
pub(crate) fn pair_seat(
    model: &mut Model,
    faces: [&Shape; 2],
    hosts: &Hosts,
    radius: f64,
    behind: bool,
    solid: Option<&Shape>,
    tol: Tolerances,
) -> OgeomResult<PairSeat> {
    pair_seat_near(model, faces, hosts, radius, behind, solid, None, tol)
}

/// [`pair_seat`], taking only the crossing of the surfaces that passes
/// nearest `near` where one is given: the corner beside a strip, where
/// the surfaces cross along other corners too.
#[allow(clippy::too_many_arguments, reason = "one seat, all its data")]
pub(crate) fn pair_seat_near(
    model: &mut Model,
    faces: [&Shape; 2],
    hosts: &Hosts,
    radius: f64,
    behind: bool,
    solid: Option<&Shape>,
    near: Option<Point>,
    tol: Tolerances,
) -> OgeomResult<PairSeat> {
    let hosts = hosts.clone();
    let seat = if behind { -1.0 } else { 1.0 };
    #[allow(clippy::cast_possible_truncation, reason = "a sign")]
    let sides = Sides {
        first: (seat * hosts.signs[0]) as i8,
        second: (seat * hosts.signs[1]) as i8,
    };
    let [first, second] = &hosts.surfaces;

    // The guides: where the surfaces cross, or where their offsets do.
    let options = IntersectOptions::default();
    let crossing = |a: &SurfaceGeometry, b: &SurfaceGeometry| -> OgeomResult<Vec<Curve>> {
        Ok(
            match ogeom_intersect::intersect_surfaces(a, b, options, tol)? {
                SurfaceIntersection::Along(curves) => curves
                    .into_iter()
                    .filter(|c| !c.tangential)
                    .map(|c| c.curve)
                    .collect(),
                _ => Vec::new(),
            },
        )
    };
    let mut guides = crossing(first, second)?;
    if guides.is_empty() {
        if solid.is_some() {
            ogeom_bail!(
                Construction,
                "the two faces' surfaces do not meet, so there is no corner between them for \
                 the round to take off or fill"
            );
        }
        let offset = |surface: &SurfaceGeometry, side: i8| -> OgeomResult<SurfaceGeometry> {
            Ok(SurfaceGeometry::Offset(Box::new(OffsetSurface::new(
                surface.clone(),
                f64::from(side) * radius,
            )?)))
        };
        guides = crossing(&offset(first, sides.first)?, &offset(second, sides.second)?)?;
        if guides.is_empty() {
            ogeom_bail!(
                Construction,
                "no ball of radius {radius} touches both faces' surfaces: neither the surfaces \
                 nor their offsets by the radius meet"
            );
        }
    }

    if let Some(p) = near {
        let mut nearest: Option<(f64, Curve)> = None;
        for guide in guides {
            let d = project_on_curve(&guide, p, 256, tol)?.distance;
            if nearest.as_ref().is_none_or(|(best, _)| d < *best) {
                nearest = Some((d, guide));
            }
        }
        guides = nearest.into_iter().map(|(_, g)| g).collect();
    }
    let mut found = Vec::new();
    let mut why: Option<OgeomError> = None;
    for guide in guides {
        match seat_along(model, faces, &hosts, &guide, sides, radius, solid, tol) {
            Ok(Some((runs, run, probes))) => found.push((guide, runs, run, probes)),
            Ok(None) => {}
            Err(e @ (OgeomError::Construction(_) | OgeomError::NotDone(_))) => why = Some(e),
            Err(e) => return Err(e),
        }
    }
    match found.len() {
        1 => {
            let (guide, runs, run, probes) = found.remove(0);
            Ok(PairSeat {
                hosts,
                guide,
                runs,
                run,
                probes,
            })
        }
        0 => Err(why.unwrap_or_else(|| {
            ogeom_core::ogeom_err!(
                Construction,
                "a ball of radius {radius} rolling along where the surfaces meet does not touch \
                 both faces; it misses at least one of them"
            )
        })),
        _ => ogeom_bail!(
            Construction,
            "a ball of radius {radius} touches both faces along more than one corner; which \
             corner to round is ambiguous"
        ),
    }
}

/// The stations' fields, reordered by `order`.
fn reordered(blend: &MarchedBlend, order: &[usize]) -> MarchedBlend {
    MarchedBlend {
        spine: order.iter().map(|&i| blend.spine[i]).collect(),
        on_first: order.iter().map(|&i| blend.on_first[i]).collect(),
        on_second: order.iter().map(|&i| blend.on_second[i]).collect(),
        touch_first: order.iter().map(|&i| blend.touch_first[i]).collect(),
        touch_second: order.iter().map(|&i| blend.touch_second[i]).collect(),
        along: order.iter().map(|&i| blend.along[i]).collect(),
        sides: blend.sides,
        stopped: blend.stopped,
    }
}

/// The deflection faces are read at for whether the ball touches them.
pub(crate) fn reading(radius: f64, tol: Tolerances) -> ogeom_mesh::Deflection {
    ogeom_mesh::Deflection {
        chord: (radius * 1e-3).max(tol.confusion() * 1e2),
        ..ogeom_mesh::Deflection::default()
    }
}

/// Of `count` stations, at most `most` spread evenly.
fn spread(count: usize, most: usize) -> Vec<usize> {
    if count <= most {
        return (0..count).collect();
    }
    (0..most).map(|k| k * (count - 1) / (most - 1)).collect()
}

/// The march along one guide, and the runs it gives: `None` where the
/// ball does not touch both faces along it. With `whole`, the solid the
/// faces bound, the run is the closed seat or the stretches of it the faces
/// and the solid's edges along the crease give ends to, and the probes
/// beside each are read.
///
/// A closed seat both faces let go of, never at the same station, gives a
/// run over each overlap of the faces' stretches round the loop: each
/// face's stretches are read with the loop opened in that face's own gap,
/// so its line of contact starts and ends off it, and the two faces'
/// stretches are intersected round the loop. Between separate faces so
/// too where the first station the ball misses a face at holds it on the
/// other. A line crossing its face more than once holds the ball over a
/// stretch each time, and every overlap is a run of its own.
#[allow(clippy::too_many_arguments, reason = "one seat, all its data")]
#[allow(clippy::type_complexity, reason = "the seat's three parts")]
fn seat_along(
    model: &mut Model,
    faces: [&Shape; 2],
    hosts: &Hosts,
    guide: &Curve,
    sides: Sides,
    radius: f64,
    whole: Option<&Shape>,
    tol: Tolerances,
) -> OgeomResult<Option<(Vec<MarchedBlend>, Run, Vec<[Point; 2]>)>> {
    let [first, second] = &hosts.surfaces;
    // Seeded where the guide passes nearest each face, then at its middle.
    let mut seeds = Vec::with_capacity(3);
    for face in faces {
        let (p, _) = ogeom_algo::face_normal(model, face, tol)?;
        seeds.push(project_on_curve(guide, p, 256, tol)?.parameter);
    }
    let (lo, hi) = guide.domain();
    seeds.push(f64::midpoint(lo, hi));
    let options = Marching {
        // The blend's own scale, as the marched edge blend steps it.
        chord: (radius * 3e-6).max(tol.confusion() * 0.1),
        ..Marching::default()
    };
    let mut marched = None;
    for seed in seeds {
        match march_blend_seeded(first, second, radius, guide, sides, seed, options, tol) {
            Ok(blend) if blend.len() >= 8 => {
                marched = Some(blend);
                break;
            }
            Ok(_) | Err(OgeomError::NotDone(_) | OgeomError::Construction(_)) => {}
            Err(e) => return Err(e),
        }
    }
    let Some(blend) = marched else {
        ogeom_bail!(
            Construction,
            "no ball of radius {radius} seats on that side of both faces' surfaces along where \
             they meet"
        );
    };

    // Whether the ball touches each face at a spread of stations. Between
    // faces of a solid every station is read: where each face lets the
    // ball go settles where the round ends.
    let deflection = reading(radius, tol);
    let n = blend.len();
    let mut missed = [vec![false; n], vec![false; n]];
    let mut read = vec![false; n];
    let sampled = if whole.is_some() {
        (0..n).collect()
    } else {
        spread(n, 128)
    };
    let readers = [
        FaceReader::of(model, faces[0], deflection, tol)?,
        FaceReader::of(model, faces[1], deflection, tol)?,
    ];
    let mut seat = |model: &Model, i: usize, missed: &mut [Vec<bool>; 2]| -> OgeomResult<()> {
        read[i] = true;
        for (f, reader) in readers.iter().enumerate() {
            let p = if f == 0 {
                blend.touch_first[i]
            } else {
                blend.touch_second[i]
            };
            missed[f][i] = reader.misses(model, p, tol)?;
        }
        Ok(())
    };
    for &i in &sampled {
        seat(model, i, &mut missed)?;
    }
    // A stretch off a face shorter than one step holds no station, and
    // would read as the ball on the face all along: the line between
    // each two stations is read against the face's boundary too. Between
    // separate faces every station is read only between two read ones
    // whose stretch a piece of a face's boundary comes near; elsewhere
    // the line stays on one side of the boundary, the side its two ends
    // are read on.
    let rims = [
        boundary_pieces(model, faces[0], deflection, tol)?,
        boundary_pieces(model, faces[1], deflection, tol)?,
    ];
    let mut near = whole.is_some();
    if whole.is_none() {
        for w in sampled.windows(2) {
            let (s0, s1) = (w[0], w[1]);
            if s1 == s0 + 1 {
                continue;
            }
            let reached = (0..2).any(|f| {
                let touch = if f == 0 {
                    &blend.touch_first
                } else {
                    &blend.touch_second
                };
                let stretch = (s0..s1).fold(Aabb::default(), |b, i| {
                    b.union(&chord_box(touch, i, n, deflection))
                });
                rims[f]
                    .iter()
                    .any(|(_, _, bound)| stretch.intersects(bound))
            });
            if reached {
                near = true;
                for i in s0 + 1..s1 {
                    seat(model, i, &mut missed)?;
                }
            }
        }
    }
    if (0..2).any(|f| (0..n).all(|i| !read[i] || missed[f][i])) {
        return Ok(None);
    }

    let closed = blend.stopped == BlendStop::Closed;
    let period = loop_period(guide, tol);
    let (blend, missed, read) = if near {
        seated_in_gaps(
            model, &readers, &rims, hosts, guide, radius, blend, missed, read, period, deflection,
            tol,
        )?
    } else {
        (blend, missed, read)
    };
    let sampled: Vec<usize> = (0..blend.len()).filter(|&i| read[i]).collect();
    let missing = sampled
        .iter()
        .copied()
        .find(|&i| missed[0][i] || missed[1][i]);
    let (blend, missed) = match (closed, missing) {
        (true, None) => {
            let probes = match whole {
                Some(_) => vec![probes_at(&blend, guide, blend.len() / 2, radius, tol)?],
                None => Vec::new(),
            };
            return Ok(Some((vec![blend], Run::Closed, probes)));
        }
        // Both faces let the ball go round a loop, never at one station:
        // a run over each overlap of their stretches. So too between
        // separate faces both of which let it go, where the first station
        // the ball misses a face at holds it on the other: a line read
        // round the loop from there would start and end on that face.
        (true, Some(at))
            if missed.iter().all(|m| m.contains(&true))
                && (!sampled.iter().any(|&i| missed[0][i] && missed[1][i])
                    || (whole.is_none() && !(missed[0][at] && missed[1][at]))) =>
        {
            let Some(period) = period else {
                ogeom_bail!(
                    Invariant,
                    "a march closed round its seat along a guide that does not loop"
                );
            };
            return runs_round_loop(
                model, faces, hosts, guide, sides, radius, whole, &blend, &missed, &sampled,
                period, tol,
            );
        }
        // A loop the faces hold part of: opened where the ball misses
        // every face it misses anywhere, and read from there round as one
        // run, so each such face's line of contact enters and leaves it
        // once along the run. It is opened in the middle of the longest
        // stretch of read stations off those faces, so the run starts and
        // ends inside it, clear of the boundary.
        (true, Some(_)) => {
            let left: Vec<usize> = (0..2).filter(|&f| missed[f].contains(&true)).collect();
            let m = sampled.len();
            let gone = |k: usize| left.iter().all(|&f| missed[f][sampled[k % m]]);
            let Some(gap) = longest_gap(m, gone) else {
                ogeom_bail!(
                    Invariant,
                    "the ball is off every face it leaves at none of its seat's stations, or at \
                     all of them"
                );
            };
            if whole.is_some() {
                opened(&blend, &missed, sampled[(gap.0 + gap.1 / 2) % m])
            } else {
                // Between separate faces a face the ball never leaves is
                // cut along its whole closed line, which starts where the
                // loop is opened; a split refuses a closed line starting
                // on the face's own seam. Between faces of a solid such a
                // face is never cut.
                let (blend, missed, at) = opening_off_seams(
                    model, faces, hosts, guide, radius, blend, missed, &sampled, gap, period,
                    deflection, tol,
                )?;
                opened(&blend, &missed, at)
            }
        }
        (false, _) => (blend, missed),
    };
    let (blend, missed) = in_order(&blend, &missed, period, tol);

    if let Some(solid) = whole {
        // A face the ball never leaves holds the whole run; one it leaves
        // is cut along its line of contact, which settles exactly where
        // the line enters and leaves it. The round spans the overlap, and
        // each of its ends must be where the ball leaves a face: where the
        // march stopped on both faces is no end the faces give.
        // A line crossing its face more than once holds the ball over
        // several stretches, and the round is a run over each overlap.
        let mut spans = vec![(blend.along[0], blend.along[blend.len() - 1])];
        let mut several = false;
        for (f, face) in faces.iter().enumerate() {
            if !missed[f].contains(&true) {
                continue;
            }
            let Some(cut) = contact_cut(model, face, f, &blend, hosts, guide, radius, tol)? else {
                return Ok(None);
            };
            let held = cut.spans();
            if held.len() == 1 && !several {
                let (w0, w1) = (spans[0].0.max(held[0].0), spans[0].1.min(held[0].1));
                spans = vec![(w0, w1)];
            } else {
                several = true;
                spans = overlaps(&spans, &held, None, tol);
            }
        }
        if spans.is_empty() {
            ogeom_bail!(
                Construction,
                "the two faces reach the round over stretches of the corner that do not overlap"
            );
        }
        let mut runs = Vec::with_capacity(spans.len());
        let mut probes = Vec::with_capacity(spans.len());
        for span in spans {
            let run = capped_run(model, solid, hosts, guide, sides, radius, &blend, span, tol)?;
            probes.push(probes_at(&run, guide, run.len() / 2, radius, tol)?);
            runs.push(run);
        }
        return Ok(Some((runs, Run::Capped, probes)));
    }

    let mut stretches = Vec::with_capacity(2);
    for (f, face) in faces.iter().enumerate() {
        stretches.push(stretch_on(
            model, face, f, &blend, hosts, guide, radius, tol,
        )?);
    }
    let [Some(a), Some(b)] = [stretches.remove(0), stretches.remove(0)] else {
        return Ok(None);
    };
    let spans = overlaps(&a.spans(), &b.spans(), None, tol);
    if spans.is_empty() {
        ogeom_bail!(
            Construction,
            "the two faces reach the round over stretches of the corner that do not overlap"
        );
    }
    let mut runs = Vec::with_capacity(spans.len());
    for span in spans {
        runs.push(trimmed(
            &blend, hosts, guide, sides, radius, span, [None; 2], tol,
        )?);
    }
    Ok(Some((runs, Run::Open(Box::new([a, b])), Vec::new())))
}

/// A face's boundary as straight pieces at `deflection`, each with its
/// box. A seam, walked both ways round the face, is left out: the surface
/// runs on across it, and a line crossing it stays on the face.
fn boundary_pieces(
    model: &Model,
    face: &Shape,
    deflection: ogeom_mesh::Deflection,
    tol: Tolerances,
) -> OgeomResult<Vec<(Point, Point, Aabb)>> {
    edge_pieces(model, face, false, deflection, tol)
}

/// A face's seams (`seams`), each an edge walked both ways round the face
/// and so given twice, or its other edges, as straight pieces at
/// `deflection`, each with its box.
fn edge_pieces(
    model: &Model,
    face: &Shape,
    seams: bool,
    deflection: ogeom_mesh::Deflection,
    tol: Tolerances,
) -> OgeomResult<Vec<(Point, Point, Aabb)>> {
    let edges = explore(model, face, Filter::OfType(ShapeType::Edge))?;
    let mut rim = Vec::new();
    for edge in &edges {
        if (edges.iter().filter(|e| e.node() == edge.node()).count() > 1) != seams {
            continue;
        }
        let line = ogeom_mesh::polyline_of_edge(model, edge, deflection, tol)?;
        for w in line.windows(2) {
            rim.push((w[0], w[1], Aabb::of_corners(w[0], w[1])));
        }
    }
    Ok(rim)
}

/// The box a piece of a face's boundary must reach for it to cross the
/// chord from station `i` to the next of `n` (round a loop) on `touch`.
fn chord_box(touch: &[Point], i: usize, n: usize, deflection: ogeom_mesh::Deflection) -> Aabb {
    let (a, b) = (touch[i], touch[(i + 1) % n]);
    Aabb::of_corners(a, b).expanded(a.distance(b) + deflection.chord)
}

/// The march with a station added inside each gap off a face that falls
/// between two stations on it, and `missed` and `read` with it: `rims` are
/// the faces' [`boundary_pieces`], and only stations `read` hold the side
/// of each face the ball is on.
///
/// Where the ball leaves a face and comes back between two stations the
/// face's boundary crosses the line of contact there twice. The chord
/// between the two touch points stands off the line by the march's sag,
/// far less than the band a station within the boundary reads as on the
/// face, so the boundary crosses the chord as well. Between each two
/// stations on a face whose chord the face's boundary crosses, the ball is
/// seated at the middle of each stretch between two crossings, and abreast
/// the two corners of the boundary farthest across the chord, the deepest
/// points of a gap whose boundary is a polyline. The first seat off the
/// face is added as a station. A chord the boundary passes nowhere near
/// costs a box test.
#[allow(clippy::too_many_arguments, reason = "one seat, all its data")]
fn seated_in_gaps(
    model: &Model,
    readers: &[FaceReader<'_>; 2],
    rims: &[Vec<(Point, Point, Aabb)>; 2],
    hosts: &Hosts,
    guide: &Curve,
    radius: f64,
    blend: MarchedBlend,
    missed: [Vec<bool>; 2],
    read: Vec<bool>,
    period: Option<f64>,
    deflection: ogeom_mesh::Deflection,
    tol: Tolerances,
) -> OgeomResult<(MarchedBlend, [Vec<bool>; 2], Vec<bool>)> {
    const CHUNK: usize = 32;
    let n = blend.len();
    let pairs = if blend.stopped == BlendStop::Closed {
        n
    } else {
        n - 1
    };
    let [first, second] = &hosts.surfaces;
    // The station each seat follows, its solve, and its two touch points
    // and centre.
    let mut added: Vec<(usize, [f64; 5], [Point; 3])> = Vec::new();
    for (f, reader) in readers.iter().enumerate() {
        let touch = if f == 0 {
            &blend.touch_first
        } else {
            &blend.touch_second
        };
        let rim = &rims[f];
        if rim.is_empty() {
            continue;
        }
        let strip = |i: usize| chord_box(touch, i, n, deflection);
        // The pairs boxed in chunks, so a stretch of the boundary is tested
        // against a chunk before its pairs.
        let chunks: Vec<Aabb> = (0..pairs)
            .step_by(CHUNK)
            .map(|c| (c..(c + CHUNK).min(pairs)).fold(Aabb::default(), |b, i| b.union(&strip(i))))
            .collect();
        let mut near = vec![Vec::new(); pairs];
        for (piece, (_, _, bound)) in rim.iter().enumerate() {
            for (c, chunk) in chunks.iter().enumerate() {
                if !chunk.intersects(bound) {
                    continue;
                }
                for (i, near) in near.iter_mut().enumerate().skip(c * CHUNK).take(CHUNK) {
                    if !missed[f][i] && !missed[f][(i + 1) % n] && strip(i).intersects(bound) {
                        near.push(piece);
                    }
                }
            }
        }
        for (i, near) in near.iter().enumerate() {
            if near.is_empty() {
                continue;
            }
            let j = (i + 1) % n;
            let (a, b) = (touch[i], touch[j]);
            let length = a.distance(b);
            let (Ok(along), Ok(normal)) = (
                (b - a).normalized(tol),
                (blend.spine[i] - a).normalized(tol),
            ) else {
                continue;
            };
            let across = normal.cross(along);
            let depth = length.max(deflection.chord);
            let frame = |q: Point| {
                let r = q - a;
                (r.dot(along), r.dot(across), r.dot(normal))
            };
            let mut crossings = Vec::new();
            let mut corners = Vec::new();
            for &piece in near {
                let (q0, q1, _) = rim[piece];
                let ((s0, h0, z0), (s1, h1, z1)) = (frame(q0), frame(q1));
                for (s, h, z) in [(s0, h0, z0), (s1, h1, z1)] {
                    if s > 0.0 && s < length && h.abs() <= length && z.abs() <= depth {
                        corners.push((h.abs(), s / length));
                    }
                }
                if h0 * h1 > 0.0 || h0 == h1 {
                    continue;
                }
                let k = h0 / (h0 - h1);
                let (s, z) = ((s1 - s0).mul_add(k, s0), (z1 - z0).mul_add(k, z0));
                if s > 0.0 && s < length && z.abs() <= depth {
                    crossings.push(s / length);
                }
            }
            if crossings.is_empty() {
                continue;
            }
            // Between two crossings the chord is off the face. With an odd
            // count one station stands just off the face, within the band
            // it reads as on, and either end stretch may be the gap.
            crossings.sort_by(f64::total_cmp);
            let odd = crossings.len() % 2 == 1;
            crossings.insert(0, 0.0);
            crossings.push(1.0);
            let last = crossings.len() - 2;
            let mut shares: Vec<f64> = crossings
                .windows(2)
                .enumerate()
                .filter(|&(k, _)| odd || (k != 0 && k != last))
                .map(|(_, w)| f64::midpoint(w[0], w[1]))
                .collect();
            corners.sort_by(|x, y| y.0.total_cmp(&x.0));
            shares.extend(corners.iter().take(2).map(|&(_, t)| t));
            shares.truncate(6);
            let (w0, mut w1) = (blend.along[i], blend.along[j]);
            if let Some(period) = period {
                w1 -= ((w1 - w0) / period).round() * period;
            }
            for share in shares {
                let k = if share < 0.5 { i } else { j };
                let seed = [
                    blend.on_first[k].0,
                    blend.on_first[k].1,
                    blend.on_second[k].0,
                    blend.on_second[k].1,
                ];
                let w = on_guide(guide, (w1 - w0).mul_add(share, w0));
                let Ok(x) = seat_section(first, second, radius, guide, blend.sides, w, seed, tol)
                else {
                    continue;
                };
                let seated = seated_at(hosts, blend.sides, radius, x, tol)?;
                let p = seated[f];
                // Another seating lands off the stretch between the two.
                if p.distance(a) + p.distance(b) > length.mul_add(3.0, tol.confusion()) {
                    continue;
                }
                if !reader.misses(model, p, tol)? {
                    continue;
                }
                added.push((i, x, seated));
                break;
            }
        }
    }
    if added.is_empty() {
        return Ok((blend, missed, read));
    }
    // Each after its station, in order along the guide, both faces read
    // there.
    let past = |&(i, x, _): &(usize, [f64; 5], [Point; 3])| {
        let ahead = x[4] - blend.along[i];
        period.map_or(ahead, |period| ahead.rem_euclid(period))
    };
    added.sort_by(|p, q| p.0.cmp(&q.0).then(past(p).total_cmp(&past(q))));
    let mut grown = blend;
    let mut off = missed;
    let mut seen = read;
    for &(i, x, seated) in added.iter().rev() {
        let at = i + 1;
        with_station(model, readers, &mut grown, &mut off, at, x, seated, tol)?;
        seen.insert(at, true);
    }
    Ok((grown, off, seen))
}

/// The overlaps of two faces' stretches along the guide, in the first
/// face's parameters and in order. Round a loop of guide parameter
/// `period`, each of the second face's stretches is taken a whole number
/// of turns either way, as each face reads its own turn.
fn overlaps(
    first: &[(f64, f64)],
    second: &[(f64, f64)],
    period: Option<f64>,
    tol: Tolerances,
) -> Vec<(f64, f64)> {
    let mut found = Vec::new();
    for &(a0, a1) in first {
        for &(b0, b1) in second {
            let turns = match period {
                Some(period) => {
                    let shift = ((f64::midpoint(a0, a1) - f64::midpoint(b0, b1)) / period).round();
                    vec![
                        (shift - 1.0) * period,
                        shift * period,
                        (shift + 1.0) * period,
                    ]
                }
                None => vec![0.0],
            };
            for d in turns {
                let (w0, w1) = (a0.max(b0 + d), a1.min(b1 + d));
                if w1 - w0 > tol.parametric() {
                    found.push((w0, w1));
                }
            }
        }
    }
    found.sort_by(|x, y| x.0.total_cmp(&y.0));
    found
}

/// The guide's period where it loops: periodic, or closed on itself
/// between the ends of its domain.
fn loop_period(guide: &Curve, tol: Tolerances) -> Option<f64> {
    let (lo, hi) = guide.domain();
    let loops = guide.is_periodic()
        || guide
            .point_at(lo, tol)
            .and_then(|p| guide.point_at(hi, tol).map(|q| p.distance(q)))
            .is_ok_and(|d| d <= tol.confusion() * 10.0);
    loops.then_some(hi - lo)
}

/// Of a loop of `n` stations, the middle of the longest stretch of
/// neighbours where `off` holds, round the loop; `None` where it holds at
/// none, or at all.
fn gap_middle(n: usize, off: impl Fn(usize) -> bool) -> Option<usize> {
    longest_gap(n, off).map(|(start, length)| (start + length / 2) % n)
}

/// Of a loop of `n` stations, the longest stretch of neighbours where
/// `off` holds, round the loop: its first station and its length, which
/// may run past `n`. `None` where it holds at none, or at all.
fn longest_gap(n: usize, off: impl Fn(usize) -> bool) -> Option<(usize, usize)> {
    let starts = (0..n).filter(|&i| off(i) && !off(i + n - 1));
    let mut best: Option<(usize, usize)> = None;
    for i in starts {
        let length = (0..n).take_while(|&k| off(i + k)).count();
        if best.is_none_or(|(_, held)| length > held) {
            best = Some((i, length));
        }
    }
    best
}

/// The station a closed march between separate faces is opened at, in the
/// longest stretch `gap` (its first read station and its length) of read
/// stations `sampled` off every face the ball leaves, and the march and
/// `missed` with any station added.
///
/// The station nearest the gap's middle whose touch point on each face the
/// ball never leaves stands clear of that face's seams. Where every one
/// stands on a seam, as where the gap holds one station and the seam lies
/// across it, the ball is seated between that station and a neighbour, at
/// halving shares of the way, until a seat falls in the gap off every face
/// the ball leaves; the seat at half that share, clear of the seams and
/// off those faces too, is added as a station, so the opening stands
/// inside the gap and clear of its ends. With none found the middle
/// station is taken.
#[allow(clippy::too_many_arguments, reason = "one seat, all its data")]
fn opening_off_seams(
    model: &Model,
    faces: [&Shape; 2],
    hosts: &Hosts,
    guide: &Curve,
    radius: f64,
    mut blend: MarchedBlend,
    mut missed: [Vec<bool>; 2],
    sampled: &[usize],
    (start, length): (usize, usize),
    period: Option<f64>,
    deflection: ogeom_mesh::Deflection,
    tol: Tolerances,
) -> OgeomResult<(MarchedBlend, [Vec<bool>; 2], usize)> {
    let m = sampled.len();
    let middle = start + length / 2;
    let held: Vec<usize> = (0..2).filter(|&f| !missed[f].contains(&true)).collect();
    // Far enough off a seam that the split takes the stretch of the line
    // between the seam and the opening as an edge of its own.
    let reach = tol.confusion() * 1e2;
    let fine = ogeom_mesh::Deflection {
        chord: reach,
        ..ogeom_mesh::Deflection::default()
    };
    let mut seams = Vec::with_capacity(held.len());
    for &f in &held {
        seams.push(edge_pieces(model, faces[f], true, fine, tol)?);
    }
    let clear = |touch: [Point; 2]| {
        held.iter().zip(&seams).all(|(&f, seam)| {
            seam.iter()
                .all(|&(a, b, _)| distance_to_segment(touch[f], a, b) > reach)
        })
    };
    let mut ks: Vec<usize> = (start..start + length).collect();
    ks.sort_by_key(|&k| k.abs_diff(middle));
    for k in ks {
        let i = sampled[k % m];
        if clear([blend.touch_first[i], blend.touch_second[i]]) {
            return Ok((blend, missed, i));
        }
    }
    let i = sampled[middle % m];
    let n = blend.len();
    let [first, second] = &hosts.surfaces;
    let readers = [
        FaceReader::of(model, faces[0], deflection, tol)?,
        FaceReader::of(model, faces[1], deflection, tol)?,
    ];
    let seed = [
        blend.on_first[i].0,
        blend.on_first[i].1,
        blend.on_second[i].0,
        blend.on_second[i].1,
    ];
    for (j, at) in [((i + 1) % n, i + 1), ((i + n - 1) % n, i)] {
        let (w0, mut w1) = (blend.along[i], blend.along[j]);
        if let Some(period) = period {
            w1 -= ((w1 - w0) / period).round() * period;
        }
        let mut entered = false;
        for halving in 1..=40 {
            let share = 0.5_f64.powi(halving);
            let w = on_guide(guide, (w1 - w0).mul_add(share, w0));
            let Ok(x) = seat_section(first, second, radius, guide, blend.sides, w, seed, tol)
            else {
                continue;
            };
            let seated = seated_at(hosts, blend.sides, radius, x, tol)?;
            let mut off = true;
            for f in 0..2 {
                if missed[f].contains(&true) {
                    off &= readers[f].misses(model, seated[f], tol)?;
                }
            }
            if !off {
                if entered {
                    break;
                }
                continue;
            }
            if entered && clear([seated[0], seated[1]]) {
                with_station(model, &readers, &mut blend, &mut missed, at, x, seated, tol)?;
                return Ok((blend, missed, at));
            }
            entered = true;
        }
    }
    Ok((blend, missed, i))
}

/// The distance from `p` to the segment from `a` to `b`.
fn distance_to_segment(p: Point, a: Point, b: Point) -> f64 {
    let ab = b - a;
    let span = ab.dot(ab);
    let t = if span > 0.0 {
        ((p - a).dot(ab) / span).clamp(0.0, 1.0)
    } else {
        0.0
    };
    p.distance(a + ab * t)
}

/// The ball seated at solve `x`: its touch points on the first and second
/// hosts, and its centre.
fn seated_at(
    hosts: &Hosts,
    sides: Sides,
    radius: f64,
    x: [f64; 5],
    tol: Tolerances,
) -> OgeomResult<[Point; 3]> {
    let [first, second] = &hosts.surfaces;
    let p1 = first.point_at(x[0], x[1], tol)?;
    let p2 = second.point_at(x[2], x[3], tol)?;
    let (du, dv) = first.d1_at(x[0], x[1], tol)?;
    let centre = p1 + du.cross(dv).normalized(tol)? * (f64::from(sides.first) * radius);
    Ok([p1, p2, centre])
}

/// The ball seated at solve `x` (touch points and centre `seated`) added
/// to the march as station `at`, and to `missed` with both faces read
/// there.
#[allow(clippy::too_many_arguments, reason = "one station, all its data")]
fn with_station(
    model: &Model,
    readers: &[FaceReader<'_>; 2],
    blend: &mut MarchedBlend,
    missed: &mut [Vec<bool>; 2],
    at: usize,
    x: [f64; 5],
    [p1, p2, centre]: [Point; 3],
    tol: Tolerances,
) -> OgeomResult<()> {
    blend.spine.insert(at, centre);
    blend.on_first.insert(at, (x[0], x[1]));
    blend.on_second.insert(at, (x[2], x[3]));
    blend.touch_first.insert(at, p1);
    blend.touch_second.insert(at, p2);
    blend.along.insert(at, x[4]);
    for (f, reader) in readers.iter().enumerate() {
        let p = if f == 0 { p1 } else { p2 };
        missed[f].insert(at, reader.misses(model, p, tol)?);
    }
    Ok(())
}

/// Whether the ball misses a face at a touch point, read as
/// [`ogeom_algo::classify_on_face`] reads it, with the face's trim drawn
/// once for every point asked about.
struct FaceReader<'m> {
    surface: &'m SurfaceGeometry,
    inverse: ogeom_math::Transform,
    reach: f64,
    trim: ogeom_algo::classify::FaceTrim<'m>,
}

impl<'m> FaceReader<'m> {
    fn of(
        model: &'m Model,
        face: &'m Shape,
        deflection: ogeom_mesh::Deflection,
        tol: Tolerances,
    ) -> OgeomResult<Self> {
        let Some(NodeData::Face(data)) = model.node(face).map(|n| n.data()) else {
            ogeom_bail!(Construction, "expected a face");
        };
        let Some(surface) = model.geometry().surface(data.surface) else {
            ogeom_bail!(Dangling, "face refers to a surface not in this model");
        };
        Ok(Self {
            surface,
            inverse: face.transform(model.datums())?.inverse()?,
            reach: tol.confusion().max(data.tolerance.get()),
            trim: ogeom_algo::classify::FaceTrim::of(model, face, deflection, tol)?,
        })
    }

    /// Whether `p` falls off the face: farther than its tolerance from its
    /// surface, or off its trim.
    fn misses(&self, model: &Model, p: Point, tol: Tolerances) -> OgeomResult<bool> {
        let foot = project_on_surface(self.surface, self.inverse.apply(p), 32, tol)?;
        if foot.distance > self.reach {
            return Ok(true);
        }
        Ok(self
            .trim
            .holds_in_space(model, foot.parameters, self.reach, tol)?
            .0
            == ogeom_algo::Containment::Out)
    }
}

/// A closed march and its misses read round the loop from station `at`
/// and back to it, so a run opened at a station off a face starts and
/// ends off it however narrow the gap there.
fn opened(
    blend: &MarchedBlend,
    missed: &[Vec<bool>; 2],
    at: usize,
) -> (MarchedBlend, [Vec<bool>; 2]) {
    let n = blend.len();
    let order: Vec<usize> = (0..=n).map(|k| (at + k) % n).collect();
    let missed = [
        order.iter().map(|&i| missed[0][i]).collect(),
        order.iter().map(|&i| missed[1][i]).collect(),
    ];
    (reordered(blend, &order), missed)
}

/// The stations in order along the guide: a looping guide's parameters
/// (`period` its period) unwrapped into one sweep from the first station,
/// then sorted, every station that fails to advance dropped.
fn in_order(
    blend: &MarchedBlend,
    missed: &[Vec<bool>; 2],
    period: Option<f64>,
    tol: Tolerances,
) -> (MarchedBlend, [Vec<bool>; 2]) {
    let mut along = blend.along.clone();
    if let Some(period) = period {
        for i in 1..along.len() {
            let mut t = along[i];
            while t - along[i - 1] > period / 2.0 {
                t -= period;
            }
            while along[i - 1] - t > period / 2.0 {
                t += period;
            }
            along[i] = t;
        }
    }
    let mut order: Vec<usize> = (0..along.len()).collect();
    order.sort_by(|&i, &j| along[i].total_cmp(&along[j]));
    order.dedup_by(|j, i| along[*j] <= along[*i] + tol.parametric());
    let mut sorted = reordered(blend, &order);
    sorted.along = order.iter().map(|&i| along[i]).collect();
    let missed = [
        order.iter().map(|&i| missed[0][i]).collect(),
        order.iter().map(|&i| missed[1][i]).collect(),
    ];
    (sorted, missed)
}

/// The capped run over `w0..w1` of a march in order along the guide,
/// between faces of `solid`: each end must lie inside the march, where a
/// face lets the ball go, the two apart. Where the solid's edges along the
/// crease end inside the run the corner ends there, capped in the section
/// plane through the edges' end (a crease running off the side of a block
/// the ball still rolls over).
#[allow(clippy::too_many_arguments, reason = "one run, all its data")]
fn capped_run(
    model: &Model,
    solid: &Shape,
    hosts: &Hosts,
    guide: &Curve,
    sides: Sides,
    radius: f64,
    blend: &MarchedBlend,
    (mut w0, mut w1): (f64, f64),
    tol: Tolerances,
) -> OgeomResult<MarchedBlend> {
    let (first_at, last_at) = (blend.along[0], blend.along[blend.len() - 1]);
    let margin = (last_at - first_at) * 1e-6;
    if w0 <= first_at + margin || w1 >= last_at - margin {
        ogeom_bail!(
            Construction,
            "the march along where the surfaces meet stops while the ball still touches \
             both faces; the round has no end the faces give it"
        );
    }
    if w1 - w0 <= tol.parametric() {
        ogeom_bail!(
            Construction,
            "the two faces reach the round over stretches of the corner that do not overlap"
        );
    }
    let loops = loop_period(guide, tol).is_some();
    let ends = crease_edge_ends(model, solid, guide, loops, (w0, w1), tol)?;
    if let Some((w, _)) = ends[0] {
        w0 = w;
    }
    if let Some((w, _)) = ends[1] {
        w1 = w;
    }
    let through = [ends[0].map(|(_, p)| p), ends[1].map(|(_, p)| p)];
    trimmed(blend, hosts, guide, sides, radius, (w0, w1), through, tol)
}

/// The runs of a closed seat both faces let go of, never at one station:
/// each face's stretch read with the loop opened in the middle of that
/// face's own longest gap, and a run over each overlap of the two
/// stretches round the loop (of guide parameter `period`). Between faces
/// of a solid (`whole`) each run is capped; between separate faces each
/// face is cut along its line and the runs share the two stretches.
#[allow(clippy::too_many_arguments, reason = "one seat, all its data")]
#[allow(clippy::type_complexity, reason = "the seat's three parts")]
fn runs_round_loop(
    model: &mut Model,
    faces: [&Shape; 2],
    hosts: &Hosts,
    guide: &Curve,
    sides: Sides,
    radius: f64,
    whole: Option<&Shape>,
    blend: &MarchedBlend,
    missed: &[Vec<bool>; 2],
    sampled: &[usize],
    period: f64,
    tol: Tolerances,
) -> OgeomResult<Option<(Vec<MarchedBlend>, Run, Vec<[Point; 2]>)>> {
    let mut read = Vec::with_capacity(2);
    let mut stretches = Vec::with_capacity(2);
    for (f, face) in faces.iter().enumerate() {
        let m = sampled.len();
        let Some(gap) = gap_middle(m, |k| missed[f][sampled[k % m]]) else {
            return Ok(None);
        };
        // Where the ball is read on the face, round the loop from the
        // middle of its gap.
        let mut held = vec![false; blend.len()];
        for &i in sampled {
            held[i] = !missed[f][i];
        }
        let flags = [held, missed[f].clone()];
        let (opened, flags) = opened(blend, &flags, sampled[gap]);
        let (in_turn, flags) = in_order(&opened, &flags, Some(period), tol);
        // The line read over the loop less the middle half of the gap: it
        // starts and ends off the face, its ends apart, so it cuts the
        // face as an open line from boundary to boundary.
        let (Some(h0), Some(h1)) = (
            flags[0].iter().position(|&h| h),
            flags[0].iter().rposition(|&h| h),
        ) else {
            return Ok(None);
        };
        let last = in_turn.len() - 1;
        let from = f64::midpoint(in_turn.along[0], in_turn.along[h0]);
        let to = f64::midpoint(in_turn.along[h1], in_turn.along[last]);
        let inner: Vec<usize> = (0..in_turn.len())
            .filter(|&i| (from..=to).contains(&in_turn.along[i]))
            .collect();
        let in_turn = reordered(&in_turn, &inner);
        let spans = if whole.is_some() {
            match contact_cut(model, face, f, &in_turn, hosts, guide, radius, tol)? {
                Some(cut) => cut.spans(),
                None => return Ok(None),
            }
        } else {
            match stretch_on(model, face, f, &in_turn, hosts, guide, radius, tol)? {
                Some(stretch) => {
                    let spans = stretch.spans();
                    stretches.push(stretch);
                    spans
                }
                None => return Ok(None),
            }
        };
        read.push((in_turn, spans));
    }
    // The overlaps, in the first face's turn: its stretches against the
    // second's a whole number of turns either way.
    let overlaps = overlaps(&read[0].1, &read[1].1, Some(period), tol);
    if overlaps.is_empty() {
        ogeom_bail!(
            Construction,
            "the two faces reach the round over stretches of the corner that do not overlap"
        );
    }
    let in_turn = &read[0].0;
    let mut runs = Vec::with_capacity(overlaps.len());
    let mut probes = Vec::with_capacity(overlaps.len());
    for (w0, w1) in overlaps {
        let run = match whole {
            Some(solid) => {
                let run = capped_run(
                    model,
                    solid,
                    hosts,
                    guide,
                    sides,
                    radius,
                    in_turn,
                    (w0, w1),
                    tol,
                )?;
                probes.push(probes_at(&run, guide, run.len() / 2, radius, tol)?);
                run
            }
            None => trimmed(
                in_turn,
                hosts,
                guide,
                sides,
                radius,
                (w0, w1),
                [None; 2],
                tol,
            )?,
        };
        runs.push(run);
    }
    if whole.is_some() {
        return Ok(Some((runs, Run::Capped, probes)));
    }
    let [a, b] = <[FaceStretch; 2]>::try_from(stretches)
        .map_err(|_| ogeom_core::ogeom_err!(Invariant, "a face's stretch was not read"))?;
    Ok(Some((runs, Run::Open(Box::new([a, b])), Vec::new())))
}

/// Two points beside the middle of the ball's arc at station `i`: one just
/// off it toward the crease, and one as far inside the ball, toward its
/// centre.
fn probes_at(
    blend: &MarchedBlend,
    guide: &Curve,
    i: usize,
    radius: f64,
    tol: Tolerances,
) -> OgeomResult<[Point; 2]> {
    let centre = blend.spine[i];
    let bisector =
        ((blend.touch_first[i] - centre) + (blend.touch_second[i] - centre)).normalized(tol)?;
    let on_arc = centre + bisector * radius;
    let crease = guide.point_at(on_guide(guide, blend.along[i]), tol)?;
    let toward = crease - on_arc;
    let gap = toward.magnitude();
    if gap <= tol.confusion() {
        ogeom_bail!(
            Construction,
            "the ball's arc runs through the crease; there is no corner between the round and \
             the crease"
        );
    }
    let off = gap.min(radius) * 0.1;
    Ok([on_arc + toward / gap * off, on_arc - bisector * off])
}

/// A face cut along the ball's line of contact.
struct ContactCut {
    /// The face split along the line.
    split: Shape,
    /// Each stretch of the line on the face, in order along the guide: the
    /// edges it cut the face along, end to end, and the guide's parameters
    /// where it enters and leaves the face.
    stretches: Vec<(Vec<Shape>, (f64, f64))>,
    /// The line's curve, parameterized as the guide.
    line: Curve,
}

impl ContactCut {
    /// The guide's parameters over which the face holds the ball.
    fn spans(&self) -> Vec<(f64, f64)> {
        self.stretches.iter().map(|(_, span)| *span).collect()
    }
}

/// The face's stretches of the ball's line of contact: the face cut along
/// the line, and the piece away from the round beyond each stretch kept.
/// `None` where the line misses the face, or a piece beyond a stretch is
/// not bounded by it. A line crossing the face more than once must leave
/// every piece beside the round apart from every piece beyond it.
#[allow(clippy::too_many_arguments, reason = "one stretch, all its data")]
fn stretch_on(
    model: &mut Model,
    face: &Shape,
    f: usize,
    blend: &MarchedBlend,
    hosts: &Hosts,
    guide: &Curve,
    radius: f64,
    tol: Tolerances,
) -> OgeomResult<Option<FaceStretch>> {
    let surface = &hosts.surfaces[f];
    let Some(ContactCut {
        split,
        stretches,
        line,
    }) = contact_cut(model, face, f, blend, hosts, guide, radius, tol)?
    else {
        return Ok(None);
    };
    let (touch, other) = if f == 0 {
        (&blend.touch_first, &blend.touch_second)
    } else {
        (&blend.touch_second, &blend.touch_first)
    };
    let several = stretches.len() > 1;
    let pieces = explore_unique(model, &split, ShapeType::Face)?;
    let mut kept: Vec<Shape> = Vec::new();
    let mut beside: Vec<Shape> = Vec::new();
    let mut cuts = Vec::with_capacity(stretches.len());
    for (edges, span) in stretches {
        // The piece away from the round: probed just off the line, half way
        // along the stretch, on the far side from the round; and, where the
        // line crosses the face more than once, the piece beside the round
        // probed as far on the near side.
        let middle = f64::midpoint(span.0, span.1);
        let i = blend
            .along
            .partition_point(|&t| t < middle)
            .min(blend.len() - 1);
        let (centre, at, to) = (blend.spine[i], touch[i], other[i]);
        let (a, b) = (at - centre, to - centre);
        let into_arc = b - a * (a.dot(b) / a.dot(a));
        let away: Vector = -into_arc.normalized(tol)?;
        // The stretch's chord, from the first edge's start to the last's
        // end.
        let chord = match edges.as_slice() {
            [one] => {
                let (cut_curve, cut_range) = edge_curve(model, one, tol)?;
                cut_curve
                    .point_at(cut_range.0, tol)?
                    .distance(cut_curve.point_at(cut_range.1, tol)?)
            }
            _ => line
                .point_at(span.0, tol)?
                .distance(line.point_at(span.1, tol)?),
        };
        let reach = chord.max(tol.confusion() * 1e3).min(a.magnitude());
        let mut found = None;
        for scale in [1e-3, 1e-2, 5e-2] {
            let eps = reach * scale;
            let deflection = ogeom_mesh::Deflection {
                chord: eps * 0.1,
                ..ogeom_mesh::Deflection::default()
            };
            let holding = |model: &Model, side: f64| -> OgeomResult<Vec<Shape>> {
                let probe = project_on_surface(surface, at + away * (side * eps), 32, tol)?.point;
                let mut holding = Vec::new();
                for piece in &pieces {
                    if ogeom_algo::classify_on_face(model, piece, probe, deflection, tol)?
                        == ogeom_algo::Containment::In
                    {
                        holding.push(piece.clone());
                    }
                }
                Ok(holding)
            };
            let Ok([piece]) = <[Shape; 1]>::try_from(holding(model, 1.0)?) else {
                continue;
            };
            let near = if several {
                let Ok([near]) = <[Shape; 1]>::try_from(holding(model, -1.0)?) else {
                    continue;
                };
                Some(near)
            } else {
                None
            };
            found = Some((piece, near));
            break;
        }
        let Some((piece, near)) = found else {
            return Ok(None);
        };
        if !explore_unique(model, &piece, ShapeType::Edge)?
            .iter()
            .any(|e| edges.iter().any(|cut| e.is_same(cut)))
        {
            return Ok(None);
        }
        beside.extend(near);
        let k = match kept.iter().position(|p| p.is_same(&piece)) {
            Some(k) => k,
            None => {
                kept.push(piece);
                kept.len() - 1
            }
        };
        cuts.push(FaceCut {
            edges,
            span,
            piece: k,
        });
    }
    if kept.iter().any(|p| beside.iter().any(|q| q.is_same(p))) {
        ogeom_bail!(
            Construction,
            "the line the ball touches a face along crosses it more than once, and a piece of \
             the face lies beyond the line at one stretch and beside the round at another"
        );
    }
    Ok(Some(FaceStretch {
        pieces: kept,
        cuts,
        line,
    }))
}

/// The ball's line of contact on one face, fitted at the guide's
/// parameters and read against the ball's true contact between the
/// stations it was fitted through.
struct ContactLine {
    /// The guide's parameter at each station the line was fitted through:
    /// the march's, and the sections solved between them.
    along: Vec<f64>,
    /// The touch point's place in the face's chart at each station.
    on: Vec<(f64, f64)>,
    /// The line, parameterized as the guide.
    line: ogeom_geom::BSplineCurve,
    /// The farthest the line stands from the ball's true contact: at its
    /// stations, and at the quarters of the way between them.
    error: f64,
}

/// The ball's line of contact on face `f` (0 the first, 1 the second),
/// fitted through the march's touch points at their guide parameters and
/// held to `target` between them as well as at them.
///
/// A fit through the stations states its error at the stations only, and
/// where the touch point runs fast or unevenly in the guide's parameter the
/// fit can leave the true contact between them by many times its target.
/// So the ball is seated exactly at the quarters of the way between every
/// two neighbouring stations, the same solve the march made at each
/// station, and wherever the line passes farther than `target` from those
/// touch points, or reaches them a guide parameter late or early by more
/// than the round's own fit, the one it misses most joins the stations
/// and the line is fitted again. A line that cannot be held to `target`
/// so is stated as far off as it was read, the closest of the fits tried.
#[allow(clippy::too_many_arguments, reason = "one line, all its data")]
fn contact_line(
    blend: &MarchedBlend,
    f: usize,
    hosts: &Hosts,
    guide: &Curve,
    radius: f64,
    target: f64,
    tol: Tolerances,
) -> OgeomResult<ContactLine> {
    /// The most rounds of sections added between stations.
    const ROUNDS: usize = 8;
    let [first, second] = &hosts.surfaces;
    let surface = &hosts.surfaces[f];
    // The round's band is fitted to this, and its corners on the line are
    // widened to it: where the line stands at a guide parameter may stray
    // from the ball's section there by no more.
    let usable = band_fit_target(tol);
    let mut along = blend.along.clone();
    let mut touch = if f == 0 {
        blend.touch_first.clone()
    } else {
        blend.touch_second.clone()
    };
    let mut seats: Vec<[f64; 4]> = blend
        .on_first
        .iter()
        .zip(&blend.on_second)
        .map(|(a, b)| [a.0, a.1, b.0, b.1])
        .collect();
    let mut best: Option<(ContactLine, f64)> = None;
    for round in 0..=ROUNDS {
        let fitted = ogeom_geom::fit::fit_points_at(&along, &touch, 3, target, tol)?;
        if !fitted.met && round == 0 {
            ogeom_bail!(
                NotDone,
                "the ball's line of contact on a face reached {} against a target of {target}",
                fitted.error
            );
        }
        let line = fitted.curve;
        let mut error = fitted.error;
        let mut slip = fitted.error;
        let mut added: Vec<(usize, f64, [f64; 4], Point)> = Vec::new();
        for i in 0..along.len() - 1 {
            // Seated from either neighbour; a section that lands off the
            // stretch between them is another seating, not this one.
            let reach = touch[i].distance(touch[i + 1]).mul_add(3.0, target);
            // Where the line passes nearest a touch point, sought over the
            // stations either side.
            let (from, to) = (i.saturating_sub(1), (i + 2).min(along.len() - 1));
            let around = (along[from], along[to]);
            // The ball's contact anywhere over those stations, seated from
            // the nearest of them and kept to the stretch they span.
            let span = touch[from].distance(touch[to]);
            let contact_at = |t: f64| -> Option<Point> {
                let k = (from..=to)
                    .min_by(|&j, &k| (along[j] - t).abs().total_cmp(&(along[k] - t).abs()))?;
                let x = seat_section(
                    first,
                    second,
                    radius,
                    guide,
                    blend.sides,
                    on_guide(guide, t),
                    seats[k],
                    tol,
                )
                .ok()?;
                let p = surface.point_at(x[2 * f], x[2 * f + 1], tol).ok()?;
                (p.distance(touch[from]) + p.distance(touch[to]) <= span.mul_add(3.0, target))
                    .then_some(p)
            };
            let mut worst: Option<(f64, f64, [f64; 4], Point)> = None;
            for share in [0.25, 0.5, 0.75] {
                let w = (along[i + 1] - along[i]).mul_add(share, along[i]);
                if w <= along[i] || w >= along[i + 1] {
                    continue;
                }
                let mut found = None;
                for near in [seats[i], seats[i + 1]] {
                    let Ok(x) = seat_section(
                        first,
                        second,
                        radius,
                        guide,
                        blend.sides,
                        on_guide(guide, w),
                        near,
                        tol,
                    ) else {
                        continue;
                    };
                    let truth = surface.point_at(x[2 * f], x[2 * f + 1], tol)?;
                    if truth.distance(touch[i]) + truth.distance(touch[i + 1]) <= reach {
                        found = Some(([x[0], x[1], x[2], x[3]], truth));
                        break;
                    }
                }
                let Some((seat, truth)) = found else {
                    ogeom_bail!(
                        NotDone,
                        "the ball does not seat between two stations of its march, so its \
                         line of contact there cannot be read"
                    );
                };
                let late = line.point_at(w, tol)?.distance(truth);
                // Off by more than the target at the same parameter, the
                // line may still run along the contact, only a parameter
                // ahead or behind: how far it stands off is then read both
                // ways, the touch point from the line and the line's point
                // from the ball's contact anywhere round the stations.
                let off = if late <= target {
                    late
                } else {
                    let criteria = solve::Criteria {
                        residual: 0.0,
                        step: tol.parametric(),
                        max_iterations: 100,
                    };
                    let to_line = |t: f64| {
                        line.point_at(t, tol)
                            .map_or(f64::INFINITY, |p| p.square_distance(truth))
                    };
                    let nearest = solve::minimize(to_line, around.0, around.1, criteria)?;
                    let point = line.point_at(w, tol)?;
                    let to_contact =
                        |t: f64| contact_at(t).map_or(f64::INFINITY, |p| p.square_distance(point));
                    let touching = solve::minimize(to_contact, around.0, around.1, criteria)?;
                    to_line(nearest.value)
                        .max(to_contact(touching.value))
                        .sqrt()
                        .min(late)
                };
                error = error.max(off);
                slip = slip.max(late);
                let miss = (off / target).max(late / usable);
                if miss > 1.0 && worst.as_ref().is_none_or(|held| miss > held.0) {
                    worst = Some((miss, w, seat, truth));
                }
            }
            if let Some((_, w, seat, truth)) = worst {
                added.push((i + 1, w, seat, truth));
            }
        }
        let settled = fitted.met && added.is_empty();
        let closer = best.as_ref().is_none_or(|(held, held_slip)| {
            (slip > usable, error) < (*held_slip > usable, held.error)
        });
        if closer {
            let on = seats.iter().map(|s| (s[2 * f], s[2 * f + 1])).collect();
            best = Some((
                ContactLine {
                    along: along.clone(),
                    on,
                    line,
                    error,
                },
                slip,
            ));
        }
        // A fit that misses its target through the stations it was given
        // gains nothing from more of them.
        if settled || !fitted.met {
            break;
        }
        for (at, w, seat, truth) in added.into_iter().rev() {
            along.insert(at, w);
            touch.insert(at, truth);
            seats.insert(at, seat);
        }
    }
    let Some((best, slip)) = best else {
        ogeom_bail!(Invariant, "a line of contact is fitted at least once");
    };
    if best.error.max(slip) > usable {
        ogeom_bail!(
            NotDone,
            "the ball's line of contact on a face strays {} from the ball's true contact \
             between the march's stations, past the round's own fit of {usable}",
            best.error.max(slip)
        );
    }
    Ok(best)
}

/// The ball's line of contact on face `f` held to `target`, its image in
/// the face's chart at the same parameters, unwrapped across a periodic
/// chart's seam and fitted to a thousandth of `target`.
#[allow(clippy::too_many_arguments, reason = "one line, all its data")]
fn contact_image(
    blend: &MarchedBlend,
    f: usize,
    hosts: &Hosts,
    guide: &Curve,
    radius: f64,
    target: f64,
    tol: Tolerances,
) -> OgeomResult<(ContactLine, ogeom_geom::fit::Fitted<ogeom_geom::BSpline2d>)> {
    let surface = &hosts.surfaces[f];
    let fitted = contact_line(blend, f, hosts, guide, radius, target, tol)?;
    let ((u0, u1), (v0, v1)) = surface.domain();
    let mut chart: Vec<Point2> = fitted.on.iter().map(|&(u, v)| Point2::new(u, v)).collect();
    for (periodic, span, pick) in [
        (surface.is_periodic_u(), u1 - u0, 0),
        (surface.is_periodic_v(), v1 - v0, 1),
    ] {
        if !periodic {
            continue;
        }
        for i in 1..chart.len() {
            let get = |p: Point2| if pick == 0 { p.x } else { p.y };
            let mut x = get(chart[i]);
            let last = get(chart[i - 1]);
            while x - last > span / 2.0 {
                x -= span;
            }
            while last - x > span / 2.0 {
                x += span;
            }
            if pick == 0 {
                chart[i].x = x;
            } else {
                chart[i].y = x;
            }
        }
    }
    let image = ogeom_geom::fit::fit_points_2d_at(&fitted.along, &chart, 3, target * 1e-3, tol)?;
    Ok((fitted, image))
}

/// The face cut along the ball's line of contact: the touch points fitted
/// at the guide's parameters with their places in the face's chart.
/// `None` where the line misses the face.
#[allow(clippy::too_many_arguments, reason = "one cut, all its data")]
fn contact_cut(
    model: &mut Model,
    face: &Shape,
    f: usize,
    blend: &MarchedBlend,
    hosts: &Hosts,
    guide: &Curve,
    radius: f64,
    tol: Tolerances,
) -> OgeomResult<Option<ContactCut>> {
    let surface = &hosts.surfaces[f];
    // Ten confusion distances along the face, a thousandth of that in its
    // chart. On loosened hosts, where only the chart image misses, it is
    // taken where, lifted onto the face, it stays within the line's own
    // target of the line: the chart's units are not lengths, the lifted gap
    // is. Where the line itself misses, it and its image are held to the
    // round's own fit, to which the band's rails and corners are widened.
    // The edge states the gap it measures either way.
    let strict = tol.confusion() * 10.0;
    let usable = band_fit_target(tol);
    let lifted = |fitted: &ContactLine, image: &ogeom_geom::BSpline2d| -> OgeomResult<f64> {
        let domain = (fitted.along[0], fitted.along[fitted.along.len() - 1]);
        ogeom_algo::pcurve_fit::lifted_gap(
            (&Curve::BSpline(fitted.line.clone()), domain),
            (&PlanarCurve::from(image.clone()), domain),
            surface,
            false,
            tol,
        )
    };
    let first = match contact_image(blend, f, hosts, guide, radius, strict, tol) {
        Ok((fitted, image)) if image.met => Ok(Some((fitted, image.curve))),
        Ok((fitted, image)) if hosts.loose => {
            if lifted(&fitted, &image.curve)? <= strict {
                Ok(Some((fitted, image.curve)))
            } else {
                Ok(None)
            }
        }
        Ok((_, image)) => ogeom_bail!(
            NotDone,
            "the chart image of the ball's line of contact on a face reached {} against a \
             target of {}",
            image.error,
            strict * 1e-3
        ),
        Err(OgeomError::NotDone(why)) if hosts.loose => Err(why),
        Err(e) => return Err(e),
    };
    let (target, ContactLine { line, error, .. }, image) = match first {
        Ok(Some((fitted, image))) => (strict, fitted, image),
        missed => {
            let refusal = || match &missed {
                Err(why) => OgeomError::NotDone(why.clone()),
                _ => ogeom_core::ogeom_err!(
                    NotDone,
                    "the chart image of the ball's line of contact on a face stands farther \
                     from the line, lifted, than its target of {strict}"
                ),
            };
            let Ok((fitted, image)) = contact_image(blend, f, hosts, guide, radius, usable, tol)
            else {
                return Err(refusal());
            };
            if lifted(&fitted, &image.curve)? > usable {
                return Err(refusal());
            }
            (usable, fitted, image.curve)
        }
    };
    let line = Curve::BSpline(line);
    let domain = line.domain();
    let image = PlanarCurve::from(image);
    // The line and its image were fitted apart through the same stations;
    // the edge states how far the image, lifted, stands from the line
    // anywhere along it, how far the line stands from the ball's true
    // contact between the stations, and never less than the fit's target.
    let gap =
        ogeom_algo::pcurve_fit::lifted_gap((&line, domain), (&image, domain), surface, false, tol)?;
    let edge = make_edge(model, line.clone(), domain, tol)?.shape;
    attach_pcurve(
        model,
        &edge,
        image,
        hosts.ids[f],
        Location::identity(),
        domain,
    )?;
    crate::sheet_curved::same_parameter(model, &edge);
    model.widen(
        &edge,
        Tolerance::new_in(target.max(gap.max(error) + tol.confusion()), tol)?,
    )?;
    let split = ogeom_heal::split_face(
        model,
        face,
        face,
        std::slice::from_ref(&edge),
        ogeom_heal::Projection::OnFace,
        tol,
    )
    .map_err(|e| match e {
        OgeomError::Construction(why) => ogeom_core::ogeom_err!(
            Construction,
            "the line along which the ball touches a face does not cut it from boundary to \
             boundary ({why}); the march ends on the face or the line runs along its boundary"
        ),
        other => other,
    })?;
    let cut: Vec<Shape> = split
        .history
        .generated(&edge)
        .iter()
        .filter(|s| model.kind_of(s).is_ok_and(|k| k == ShapeType::Edge))
        .cloned()
        .collect();
    if cut.is_empty() {
        return Ok(None);
    }
    // A line opened round a loop starts and ends at one point: an edge
    // ending there is read at whichever end of the line its middle lies
    // toward.
    let ends = (line.point_at(domain.0, tol)?, line.point_at(domain.1, tol)?);
    let looped = ends.0.distance(ends.1) <= tol.confusion();
    // A line that crosses the face more than once cuts it along a stretch
    // each time; each is read where it enters and leaves the face. Edges
    // that meet end to end on the face, the line crossing the face's seam,
    // are one stretch.
    let mut read = Vec::with_capacity(cut.len());
    for edge in cut {
        let (cut_curve, cut_range) = edge_curve(model, &edge, tol)?;
        let mut span = [0.0; 2];
        let mut closing = [false; 2];
        for (k, t) in [cut_range.0, cut_range.1].into_iter().enumerate() {
            let p = cut_curve.point_at(t, tol)?;
            span[k] = project_on_curve(&line, p, 512, tol)?.parameter;
            closing[k] = looped && p.distance(ends.0) <= target.max(tol.confusion());
        }
        if closing[0] && closing[1] {
            // An edge closed on the line's opening point, its one vertex
            // there by that vertex's tolerance: the whole line where the
            // split kept it on the line's own curve over all of its domain
            // (the face holds the ball the whole run round), which is
            // decided by the edge's curve and range, not by any point on
            // it. Any other edge closing there is not read.
            let [vertex] = &explore_unique(model, &edge, ShapeType::Vertex)?[..] else {
                ogeom_bail!(
                    Construction,
                    "the line the ball touches a face along is cut there by an edge that starts \
                     and ends where the loop is opened without closing on itself"
                );
            };
            let reach = model
                .tolerance_of(vertex)?
                .map_or(tol.confusion(), |t| t.get().max(tol.confusion()));
            let Some(data) = model.node(vertex).and_then(|n| n.data().as_vertex()) else {
                ogeom_bail!(Dangling, "vertex is not in this model");
            };
            let at = vertex.transform(model.datums())?.apply(data.point);
            let whole = cut_curve == line
                && (cut_range.0 - domain.0).abs() <= tol.parametric()
                && (cut_range.1 - domain.1).abs() <= tol.parametric();
            if at.distance(ends.0) > reach || !whole {
                ogeom_bail!(
                    Construction,
                    "the line the ball touches a face along closes on itself on the face over \
                     less than the whole run round the loop"
                );
            }
            span = [domain.0, domain.1];
        } else if closing[0] != closing[1] {
            let middle = cut_curve.point_at(f64::midpoint(cut_range.0, cut_range.1), tol)?;
            let middle = project_on_curve(&line, middle, 512, tol)?.parameter;
            let (k, other) = if closing[0] {
                (0, span[1])
            } else {
                (1, span[0])
            };
            span[k] = if middle < other { domain.0 } else { domain.1 };
        }
        read.push((edge, (span[0].min(span[1]), span[0].max(span[1]))));
    }
    read.sort_by(|x, y| x.1.0.total_cmp(&y.1.0));
    let mut stretches: Vec<(Vec<Shape>, (f64, f64))> = Vec::with_capacity(read.len());
    for (edge, span) in read {
        if let Some((edges, held)) = stretches.last_mut() {
            let shared = shared_vertex(model, &edges[edges.len() - 1], &edge)?;
            let meet = match &shared {
                Some(vertex) => {
                    let reach = model
                        .tolerance_of(vertex)?
                        .map_or(tol.confusion(), |t| t.get().max(tol.confusion()));
                    let (p, q) = (line.point_at(held.1, tol)?, line.point_at(span.0, tol)?);
                    p.distance(q) <= 2.0 * reach
                }
                None => false,
            };
            if meet {
                edges.push(edge);
                held.1 = held.1.max(span.1);
                continue;
            }
            if shared.is_some() || span.0 <= held.1 + tol.parametric() {
                ogeom_bail!(
                    Construction,
                    "the line the ball touches a face along comes back to the face where it \
                     left it, or runs over its own path there; the stretches the round spans \
                     are ambiguous"
                );
            }
        }
        stretches.push((vec![edge], span));
    }
    Ok(Some(ContactCut {
        split: split.shape,
        stretches,
        line,
    }))
}

/// The vertex two edges share, if any.
fn shared_vertex(model: &Model, a: &Shape, b: &Shape) -> OgeomResult<Option<Shape>> {
    let (Some((a0, a1)), Some((b0, b1))) = (
        ogeom_algo::edge_vertices(model, a)?,
        ogeom_algo::edge_vertices(model, b)?,
    ) else {
        return Ok(None);
    };
    Ok([a0, a1]
        .into_iter()
        .find(|v| v.is_same(&b0) || v.is_same(&b1)))
}

/// The stations over the run `w0..w1` of the guide, with the ball's exact
/// section at each end. An end given a point in `through` takes the
/// section whose arc plane holds that point, a whisker off its parameter.
#[allow(clippy::too_many_arguments, reason = "one run, all its data")]
fn trimmed(
    blend: &MarchedBlend,
    hosts: &Hosts,
    guide: &Curve,
    sides: Sides,
    radius: f64,
    (w0, w1): (f64, f64),
    through: [Option<Point>; 2],
    tol: Tolerances,
) -> OgeomResult<MarchedBlend> {
    let [first, second] = &hosts.surfaces;
    let near = |i: usize| -> [f64; 4] {
        [
            blend.on_first[i].0,
            blend.on_first[i].1,
            blend.on_second[i].0,
            blend.on_second[i].1,
        ]
    };
    let nearest = |w: f64| -> usize {
        (0..blend.len())
            .min_by(|&i, &j| {
                (blend.along[i] - w)
                    .abs()
                    .total_cmp(&(blend.along[j] - w).abs())
            })
            .unwrap_or(0)
    };
    let mut ends = Vec::with_capacity(2);
    for (w, point) in [(w0, through[0]), (w1, through[1])] {
        let seed = near(nearest(w));
        let section = |w: f64| -> OgeomResult<Section> {
            let x = seat_section(
                first,
                second,
                radius,
                guide,
                sides,
                on_guide(guide, w),
                seed,
                tol,
            )
            .map_err(|_| {
                ogeom_core::ogeom_err!(
                    Construction,
                    "the ball does not seat between the faces where the round ends"
                )
            })?;
            let p1 = first.point_at(x[0], x[1], tol)?;
            let p2 = second.point_at(x[2], x[3], tol)?;
            let (du, dv) = first.d1_at(x[0], x[1], tol)?;
            let centre = p1 + du.cross(dv).normalized(tol)? * (f64::from(sides.first) * radius);
            Ok(Section {
                w,
                x,
                p1,
                p2,
                centre,
            })
        };
        let found = match point {
            Some(point) => section_through(&section, w, (w1 - w0) * 1e-4, point, tol)?,
            None => section(w)?,
        };
        ends.push(found);
    }
    let (start, end) = (ends.remove(0), ends.remove(0));
    if end.w <= start.w {
        ogeom_bail!(
            Construction,
            "the round's end sections cross; nothing to blend"
        );
    }
    let margin = (end.w - start.w) * 1e-6;
    let inner: Vec<usize> = (0..blend.len())
        .filter(|&i| blend.along[i] > start.w + margin && blend.along[i] < end.w - margin)
        .collect();
    let mut run = reordered(blend, &inner);
    for (found, front) in [(start, true), (end, false)] {
        let at = if front { 0 } else { run.len() };
        run.spine.insert(at, found.centre);
        run.touch_first.insert(at, found.p1);
        run.touch_second.insert(at, found.p2);
        run.on_first.insert(at, (found.x[0], found.x[1]));
        run.on_second.insert(at, (found.x[2], found.x[3]));
        run.along.insert(at, found.w);
    }
    // A station crowding its neighbour puts two of the band's columns in
    // one place; the ends stay, their crowding neighbours go.
    let mut steps: Vec<f64> = run.spine.windows(2).map(|w| w[0].distance(w[1])).collect();
    steps.sort_by(f64::total_cmp);
    let cramped = steps.get(steps.len() / 2).copied().unwrap_or(0.0) * 0.25;
    let mut i = 1;
    while i < run.len() {
        let victim = if i == run.len() - 1 { i - 1 } else { i };
        if victim > 0 && run.spine[i].distance(run.spine[i - 1]) <= cramped && run.len() > 4 {
            run.spine.remove(victim);
            run.touch_first.remove(victim);
            run.touch_second.remove(victim);
            run.on_first.remove(victim);
            run.on_second.remove(victim);
            run.along.remove(victim);
        } else {
            i += 1;
        }
    }
    if run.len() < 4 {
        ogeom_bail!(
            NotDone,
            "the rolling ball's march gave too few stations over the run to fit a round"
        );
    }
    Ok(run)
}

/// The ball's exact section at one guide parameter: the seat solve, the
/// touch points and the ball's centre.
struct Section {
    w: f64,
    x: [f64; 5],
    p1: Point,
    p2: Point,
    centre: Point,
}

/// The section near `w` whose arc plane holds `point`, by secant steps on
/// the guide parameter from `w` and `w + step`.
fn section_through(
    section: &impl Fn(f64) -> OgeomResult<Section>,
    w: f64,
    step: f64,
    point: Point,
    tol: Tolerances,
) -> OgeomResult<Section> {
    // The point's signed distance from a section's arc plane.
    let off = |s: &Section| -> f64 {
        let n = (s.p1 - s.centre).cross(s.p2 - s.centre);
        let m = n.magnitude();
        if m <= f64::MIN_POSITIVE {
            0.0
        } else {
            (point - s.centre).dot(n / m)
        }
    };
    let mut found = section(w)?;
    let mut f = off(&found);
    let other = section(w + step)?;
    let mut previous = (other.w, off(&other));
    for _ in 0..30 {
        if f.abs() <= tol.confusion() * 1e-2 {
            return Ok(found);
        }
        let slope = (previous.1 - f) / (previous.0 - found.w);
        if !slope.is_finite() || slope.abs() <= f64::MIN_POSITIVE {
            break;
        }
        previous = (found.w, f);
        found = section(found.w - f / slope)?;
        f = off(&found);
    }
    if f.abs() <= tol.confusion() {
        return Ok(found);
    }
    ogeom_bail!(
        Construction,
        "no section of the ball holds the end of the solid's edges along the crease"
    )
}

/// Where the solid's edges along the crease end inside the run `w0..w1` of
/// the guide (unwrapped round a guide that `loops`): for each end of the
/// run, the guide parameter and point where the stretch those edges cover
/// round the run's middle ends before the run does. `None` at an end the
/// edges reach past, and at both where no edge runs along the crease at
/// the run's middle.
pub(crate) fn crease_edge_ends(
    model: &Model,
    solid: &Shape,
    guide: &Curve,
    loops: bool,
    (w0, w1): (f64, f64),
    tol: Tolerances,
) -> OgeomResult<[Option<(f64, Point)>; 2]> {
    let (lo, hi) = guide.domain();
    let period = hi - lo;
    let middle = f64::midpoint(w0, w1);
    let near_to = |t: f64, near: f64| -> f64 {
        if loops {
            t + ((near - t) / period).round() * period
        } else {
            t
        }
    };
    let mut covered: Vec<(f64, f64, Point, Point)> = Vec::new();
    for edge in explore_unique(model, solid, ShapeType::Edge)? {
        let (curve, (a, b)) = match edge_curve(model, &edge, tol) {
            Ok(found) => found,
            Err(OgeomError::Construction(_)) => continue,
            Err(e) => return Err(e),
        };
        if b - a <= tol.parametric() {
            continue;
        }
        let reach = model
            .node(&edge)
            .and_then(|n| n.data().as_edge().map(|d| d.tolerance.get()))
            .unwrap_or(0.0_f64)
            .mul_add(2.0, tol.confusion() * 100.0);
        // Five samples on the guide, unwrapped outward from the middle one.
        let mut params = [0.0; 5];
        let mut along = true;
        for (k, slot) in params.iter_mut().enumerate() {
            #[allow(clippy::cast_precision_loss, reason = "a small index")]
            let t = a + (b - a) * (k as f64) / 4.0;
            let found = project_on_curve(guide, curve.point_at(t, tol)?, 64, tol)?;
            if found.distance > reach {
                along = false;
                break;
            }
            *slot = found.parameter;
        }
        if !along {
            continue;
        }
        params[2] = near_to(params[2], middle);
        for k in (0..2).rev() {
            params[k] = near_to(params[k], params[k + 1]);
        }
        for k in 3..5 {
            params[k] = near_to(params[k], params[k - 1]);
        }
        let (start, end) = (curve.point_at(a, tol)?, curve.point_at(b, tol)?);
        let (from, to, p, q) = if params[0] <= params[4] {
            (params[0], params[4], start, end)
        } else {
            (params[4], params[0], end, start)
        };
        // Round a loop the same edge stands a period either way too.
        let shifts: &[f64] = if loops { &[-1.0, 0.0, 1.0] } else { &[0.0] };
        for &k in shifts {
            covered.push((from + k * period, to + k * period, p, q));
        }
    }
    covered.sort_by(|x, y| x.0.total_cmp(&y.0));
    let gap = (w1 - w0) * 1e-6 + tol.parametric();
    let mut merged: Vec<(f64, f64, Point, Point)> = Vec::new();
    for c in covered {
        match merged.last_mut() {
            Some(last) if c.0 <= last.1 + gap => {
                if c.1 > last.1 {
                    last.1 = c.1;
                    last.3 = c.3;
                }
            }
            _ => merged.push(c),
        }
    }
    let Some(&(from, to, p, q)) = merged.iter().find(|c| c.0 <= middle && middle <= c.1) else {
        return Ok([None, None]);
    };
    let margin = (w1 - w0) * 1e-6;
    Ok([
        (from > w0 + margin).then_some((from, p)),
        (to < w1 - margin).then_some((to, q)),
    ])
}

/// A point of a face of `solid` other than the two `faces` inside the ball
/// of `radius` at some station of a marched seat's run, as
/// [`face_inside_balls`](crate::between::face_inside_balls) finds it; `None`
/// where none is.
///
/// The ball is seated exactly between the march's stations, from the
/// nearest of them. A closed run goes round its loop and has no ends. A
/// capped run ends at its first and last stations, and a face holding a
/// contact or the crease there is a face it runs off. Each run of the seat
/// is read on its own.
pub(crate) fn face_inside(
    model: &mut Model,
    solid: &Shape,
    faces: [&Shape; 2],
    seat: &PairSeat,
    radius: f64,
    tol: Tolerances,
) -> OgeomResult<Option<Point>> {
    let closed = seat.closed();
    for blend in &seat.runs {
        let found = face_inside_run(
            model,
            solid,
            faces,
            (&seat.hosts, &seat.guide),
            blend,
            closed,
            radius,
            tol,
        )?;
        if found.is_some() {
            return Ok(found);
        }
    }
    Ok(None)
}

/// [`face_inside`] over one run's stations, `closed` round the loop.
#[allow(clippy::too_many_arguments, reason = "one run, all its data")]
fn face_inside_run(
    model: &mut Model,
    solid: &Shape,
    faces: [&Shape; 2],
    (hosts, guide): (&Hosts, &Curve),
    blend: &MarchedBlend,
    closed: bool,
    radius: f64,
    tol: Tolerances,
) -> OgeomResult<Option<Point>> {
    let [first, second] = &hosts.surfaces;
    let n = blend.len();
    let (lo, hi) = guide.domain();
    let period = hi - lo;
    // The stations' guide parameters in order along the run, unwrapped
    // round a loop, a closed run's last station followed by its first.
    let mut stations = blend.along.clone();
    if closed {
        for i in 1..n {
            while stations[i] - stations[i - 1] > period / 2.0 {
                stations[i] -= period;
            }
            while stations[i - 1] - stations[i] > period / 2.0 {
                stations[i] += period;
            }
        }
        let back = if stations[n - 1] >= stations[0] {
            period
        } else {
            -period
        };
        stations.push(stations[0] + back);
    }
    let index = |k: usize| k % n;
    // How far the centre moves between neighbouring stations at most: a
    // seating farther off than three times that from its seed is another
    // seating.
    let mut step = 0.0_f64;
    for k in 0..stations.len() - 1 {
        step = step.max(blend.spine[index(k)].distance(blend.spine[index(k + 1)]));
    }
    let reach = step.mul_add(3.0, tol.confusion());
    let params = stations.clone();
    // The ball's centre and its two contacts at a station.
    let section = |t: f64| -> OgeomResult<[Point; 3]> {
        let k = (0..params.len())
            .min_by(|&j, &k| (params[j] - t).abs().total_cmp(&(params[k] - t).abs()))
            .unwrap_or(0);
        let i = index(k);
        if (params[k] - t).abs() <= tol.parametric() {
            return Ok([blend.spine[i], blend.touch_first[i], blend.touch_second[i]]);
        }
        let near = [
            blend.on_first[i].0,
            blend.on_first[i].1,
            blend.on_second[i].0,
            blend.on_second[i].1,
        ];
        let x = seat_section(
            first,
            second,
            radius,
            guide,
            blend.sides,
            on_guide(guide, t),
            near,
            tol,
        )?;
        let p = first.point_at(x[0], x[1], tol)?;
        let Some(normal) = crate::march::unit_normal(first, x[0], x[1], tol) else {
            ogeom_bail!(
                NotDone,
                "the ball's seat between two stations has no normal"
            );
        };
        let c = p + normal * (f64::from(blend.sides.first) * radius);
        if c.distance(blend.spine[i]) > reach {
            ogeom_bail!(
                NotDone,
                "the ball does not seat between two stations of its march, so whether it \
                 clears the solid's other faces there cannot be read"
            );
        }
        Ok([c, p, second.point_at(x[2], x[3], tol)?])
    };
    let centre = |t: f64| -> OgeomResult<Point> { Ok(section(t)?[0]) };
    let (lines, ends) = if closed {
        (vec![(guide.clone(), (lo, hi))], Vec::new())
    } else {
        let (w0, w1) = (stations[0], stations[n - 1]);
        let crease = crease_over(guide, (w0, w1), tol)?;
        let range = crease.domain();
        let mut ends = Vec::with_capacity(6);
        for i in [0, n - 1] {
            ends.push(blend.touch_first[i]);
            ends.push(blend.touch_second[i]);
            ends.push(guide.point_at(on_guide(guide, blend.along[i]), tol)?);
        }
        (vec![(crease, range)], ends)
    };
    // The section turns along the run: a face inside a ball counts only
    // inside its lune, read cell by cell over the turning sectors.
    let lunes = crate::between::TurningLunes {
        radius,
        stations: &params,
        section: &section,
    };
    let search = |model: &Model,
                  _: &Shape,
                  measure: &ogeom_algo::PointDistance,
                  _: Option<Point>| { lunes.face_inside(model, measure, tol) };
    let rolling = crate::between::Rolling {
        radius,
        stations,
        centre: &centre,
        lines,
        ends,
        lunes: Some(&search),
    };
    crate::between::face_inside_balls(model, solid, faces, &rolling, tol)
}

/// Blend two faces of `solid` over a marched seat: the corner between the
/// round and the crease cut off (`behind`, the ball rolling in the
/// material) or filled. Round a closed seat the corner is a ring; over a
/// stretch of the seat it is capped at each end in the ball's section
/// there, as the open marched edge blend caps its run.
pub(crate) fn apply_to_solid(
    model: &mut Model,
    solid: &Shape,
    seat: PairSeat,
    radius: f64,
    behind: bool,
    aside: crate::support::Aside<'_>,
    tol: Tolerances,
) -> OgeomResult<Built> {
    let PairSeat {
        hosts,
        guide,
        runs,
        run,
        ..
    } = seat;
    let [first, second] = &hosts.surfaces;
    let surfaces = [(first, hosts.signs[0]), (second, hosts.signs[1])];
    match run {
        Run::Closed => {
            let [blend] = <[MarchedBlend; 1]>::try_from(runs).map_err(|_| {
                ogeom_core::ogeom_err!(Invariant, "a closed seat is one run round its loop")
            })?;
            let range = guide.domain();
            crate::marched::closed_band_wedge(
                model,
                solid,
                None,
                blend,
                &guide,
                range,
                true,
                surfaces,
                crate::marched::Ball::Constant(radius),
                behind,
                aside,
                tol,
            )
        }
        Run::Capped => {
            // Runs that stand apart round the seat, capped and applied one
            // after the other.
            let mut built: Option<Built> = None;
            for mut blend in runs {
                let (w0, w1) = (blend.along[0], blend.along[blend.len() - 1]);
                let crease = crease_over(&guide, (w0, w1), tol)?;
                for t in &mut blend.along {
                    *t = project_on_curve(
                        &crease,
                        guide.point_at(on_guide(&guide, *t), tol)?,
                        64,
                        tol,
                    )?
                    .parameter;
                }
                let from = built.as_ref().map_or(solid, |b| &b.shape).clone();
                let next = crate::marched::build_open_band(
                    model,
                    &from,
                    None,
                    &blend,
                    &crease,
                    surfaces,
                    radius,
                    behind,
                    [false, false],
                    aside,
                    tol,
                )?;
                built = Some(match built {
                    None => next,
                    Some(earlier) => {
                        let history = earlier.history.then(&next.history);
                        Built::new(next.shape, history)
                    }
                });
            }
            built.ok_or_else(|| ogeom_core::ogeom_err!(Invariant, "a capped seat has no run"))
        }
        Run::Open(_) => ogeom_bail!(
            Invariant,
            "a seat between faces of a solid is taken round a closed seat or capped"
        ),
    }
}

/// A parameter unwrapped round a closed guide, brought back into the
/// guide's domain where the guide is not periodic and so does not wrap
/// it itself.
fn on_guide(guide: &Curve, t: f64) -> f64 {
    let (lo, hi) = guide.domain();
    if guide.is_periodic() || (lo..=hi).contains(&t) {
        return t;
    }
    lo + (t - lo).rem_euclid(hi - lo)
}

/// The crease under a capped round as one spline over the run `w0..w1`
/// of the guide and a little past it, exact for a conic. The run's
/// parameters are unwrapped round a closed guide; a run across the start
/// of a closed guide that is not periodic takes the guide's two stretches
/// either side of the start joined end to end.
fn crease_over(guide: &Curve, (w0, w1): (f64, f64), tol: Tolerances) -> OgeomResult<Curve> {
    let (lo, hi) = guide.domain();
    let period = hi - lo;
    let margin = ((w1 - w0) * 0.02).min((period - (w1 - w0)) * 0.25).max(0.0);
    let (mut from, mut to) = (w0 - margin, w1 + margin);
    if guide.is_periodic() {
        return Ok(Curve::BSpline(guide.to_bspline_over((from, to), tol)?));
    }
    while from >= hi {
        (from, to) = (from - period, to - period);
    }
    while from < lo {
        (from, to) = (from + period, to + period);
    }
    if to <= hi {
        return Ok(Curve::BSpline(guide.to_bspline_over((from, to), tol)?));
    }
    let joined = guide
        .point_at(lo, tol)
        .and_then(|p| guide.point_at(hi, tol).map(|q| p.distance(q)))
        .is_ok_and(|d| d <= tol.confusion() * 10.0);
    if !joined || to - period >= from {
        ogeom_bail!(
            Invariant,
            "a capped run reaches past the ends of a guide it did not go round"
        );
    }
    let before = guide.to_bspline_over((from, hi), tol)?;
    let after = guide.to_bspline_over((lo, to - period), tol)?;
    let whole = ogeom_math::bspline::join(
        &(before.knots().clone(), before.control_points().to_vec()),
        &(after.knots().clone(), after.control_points().to_vec()),
    )?;
    Ok(Curve::BSpline(ogeom_geom::BSplineCurve::rational(
        whole.0, whole.1,
    )?))
}

/// Round the corner between two faces of separate shapes over a marched
/// seat, the ball in front of both, a round over each run; with `trim`,
/// each face cut back to its line of contact, every piece beyond a stretch
/// of it kept, and the pieces and rounds sewn into one shell. Trimming
/// refuses a stretch no run lies along, and a line crossing a face's seam.
pub(crate) fn fillet_faces(
    model: &mut Model,
    a: &Shape,
    b: &Shape,
    radius: f64,
    trim: bool,
    tol: Tolerances,
) -> OgeomResult<Built> {
    let hosts = hosts_of(model, [a, b], radius, tol)?;
    let seat = pair_seat(model, [a, b], &hosts, radius, false, None, tol)?;
    let PairSeat {
        hosts,
        guide,
        runs,
        run,
        ..
    } = seat;
    let stretches = match run {
        Run::Open(stretches) => stretches,
        Run::Closed => {
            let [blend] = <[MarchedBlend; 1]>::try_from(runs).map_err(|_| {
                ogeom_core::ogeom_err!(Invariant, "a closed seat is one run round its loop")
            })?;
            return closed_round(model, [a, b], &hosts, blend, radius, trim, tol);
        }
        Run::Capped => ogeom_bail!(
            Invariant,
            "a seat between separate faces is taken over their stretches"
        ),
    };
    let fit_target = band_fit_target(tol);
    let mut marched = Vec::with_capacity(runs.len());
    for blend in runs {
        let band = fit_open_band(&blend, radius, [false, false], tol)?;
        marched.push(Marched {
            blend,
            band,
            fit_target,
        });
    }
    let widened = Tolerance::new_in(fit_target, tol)?;
    let mut history = History::new();

    if !trim {
        let mut rounds = Vec::with_capacity(marched.len());
        for marched in &marched {
            let mut corners = Vec::with_capacity(2);
            let mut rails = Vec::with_capacity(2);
            for f in 0..2 {
                let v0 = make_vertex(model, marched.corner(f, 0)).shape;
                let v1 = make_vertex(model, marched.corner(f, 1)).shape;
                model.widen(&v0, widened)?;
                model.widen(&v1, widened)?;
                let border = marched.border(f, tol)?;
                let domain = border.domain();
                let rail = make_edge_between(model, border, domain, &v0, &v1, tol)?.shape;
                model.widen(&rail, widened)?;
                corners.push([v0, v1]);
                rails.push(rail);
            }
            let round = marched_round(
                model,
                marched,
                [
                    core::slice::from_ref(&rails[0]),
                    core::slice::from_ref(&rails[1]),
                ],
                &[corners[0].clone(), corners[1].clone()],
                true,
                false,
                tol,
            )?;
            history.generate(a, round.clone());
            history.generate(b, round.clone());
            rounds.push(round);
        }
        let made = match rounds.as_slice() {
            [one] => one.clone(),
            _ => model.add_compound(&rounds)?,
        };
        return Ok(Built::new(made, history));
    }

    // Each face's line is parameterized as the guide over that face's own
    // turn round a loop; a run's ends are read on it a whole number of
    // turns over.
    let period = loop_period(&guide, tol);
    let on_stretch = |w: f64, (s0, s1): (f64, f64)| match period {
        Some(period) => ((f64::midpoint(s0, s1) - w) / period)
            .round()
            .mul_add(period, w),
        None => w,
    };
    let mut kept: Vec<Vec<Shape>> = Vec::with_capacity(2);
    let mut rails: Vec<Vec<Vec<Shape>>> = vec![Vec::with_capacity(2); marched.len()];
    let mut corners: Vec<Vec<[Shape; 2]>> = vec![Vec::with_capacity(2); marched.len()];
    for stretch in &*stretches {
        // The runs along each stretch of the line across the face: a run
        // lies inside the stretch it was read over, a whole number of turns
        // over round a loop.
        let mut along: Vec<Vec<usize>> = vec![Vec::new(); stretch.cuts.len()];
        for (k, marched) in marched.iter().enumerate() {
            let at = &marched.blend.along;
            let (w0, w1) = (at[0], at[at.len() - 1]);
            let mid = f64::midpoint(w0, w1);
            let inside = |cut: &FaceCut| {
                let m = on_stretch(mid, cut.span);
                cut.span.0 < m && m < cut.span.1
            };
            let found = match stretch.cuts.as_slice() {
                [_] => Some(0),
                cuts => cuts.iter().position(inside),
            };
            let Some(c) = found else {
                ogeom_bail!(
                    Invariant,
                    "a run lies outside every stretch it was read over"
                );
            };
            along[c].push(k);
        }
        if along.iter().any(Vec::is_empty) {
            ogeom_bail!(
                Construction,
                "the line the ball touches a face along crosses it over a stretch the other face \
                 does not reach; cut there, the face would keep a piece no round meets"
            );
        }
        let mut pieces = stretch.pieces.clone();
        for (cut, runs) in stretch.cuts.iter().zip(along) {
            let piece = pieces[cut.piece].clone();
            // The piece's own surface, which the cut edge's image is on: the
            // split may restate a face's surface as a fresh one.
            let (surface_id, _, tolerance) = unplaced_face(model, &piece)?;
            let mut spans = Vec::with_capacity(runs.len());
            for &k in &runs {
                let at = &marched[k].blend.along;
                let (w0, w1) = (at[0], at[at.len() - 1]);
                spans.push((on_stretch(w0, cut.span), on_stretch(w1, cut.span)));
            }
            // A line crossing the face's seam is cut into several edges
            // end to end, each run's rail running along as many of them as
            // its stretch takes.
            let (piece, cut_rails) = if let [edge] = cut.edges.as_slice() {
                let mut ends = Vec::with_capacity(spans.len());
                for &(t0, t1) in &spans {
                    ends.push([
                        stretch.line.point_at(t0, tol)?,
                        stretch.line.point_at(t1, tol)?,
                    ]);
                }
                let (piece, cut_rails) =
                    cut_to_runs(model, &piece, edge, surface_id, tolerance, &ends, tol)?;
                let cut_rails: Vec<(Vec<Shape>, [Shape; 2])> = cut_rails
                    .into_iter()
                    .map(|(rail, ends)| (vec![rail], ends))
                    .collect();
                (piece, cut_rails)
            } else {
                cut_chain_to_runs(
                    model,
                    &piece,
                    &cut.edges,
                    &stretch.line,
                    surface_id,
                    tolerance,
                    &spans,
                    tol,
                )?
            };
            pieces[cut.piece] = piece;
            // Each rail's image on its band is fitted; it and its ends hold
            // the band's own fit.
            for (&k, (rail, ends)) in runs.iter().zip(cut_rails) {
                for edge in &rail {
                    model.widen(edge, widened)?;
                }
                for v in &ends {
                    model.widen(v, widened)?;
                }
                rails[k].push(rail);
                corners[k].push(ends);
            }
        }
        kept.push(pieces);
    }
    let mut rounds = Vec::with_capacity(marched.len());
    for (k, marched) in marched.iter().enumerate() {
        rounds.push(marched_round(
            model,
            marched,
            [&rails[k][0], &rails[k][1]],
            &[corners[k][0].clone(), corners[k][1].clone()],
            false,
            false,
            tol,
        )?);
    }
    let mut faces = kept[0].clone();
    faces.extend(rounds.iter().cloned());
    faces.extend(kept[1].iter().cloned());
    let shell = model.add_shell(&faces)?;
    for (face, pieces) in [a, b].into_iter().zip(&kept) {
        for piece in pieces {
            history.modify(face, piece.clone());
        }
    }
    for round in rounds {
        history.generate(a, round.clone());
        history.generate(b, round);
    }
    Ok(Built::new(shell, history))
}

/// Round the corner between two faces of separate shapes where the ball
/// rolls round a closed seat touching both all the way: the band fitted
/// closed round the loop of the ball's arcs, bounded by its two borders,
/// one along each line of contact, and a seam across it at the loop's
/// first station. With `trim`, each face is cut along its border and the
/// piece away from the round kept, and the three are one shell.
#[allow(clippy::too_many_arguments, reason = "one round, all its data")]
fn closed_round(
    model: &mut Model,
    faces: [&Shape; 2],
    hosts: &Hosts,
    mut blend: MarchedBlend,
    radius: f64,
    trim: bool,
    tol: Tolerances,
) -> OgeomResult<Built> {
    crate::marched::owned_once(&mut blend, tol);
    let fit_target = band_fit_target(tol);
    // Aimed at half the target, as the open band is: the borders are the
    // rails the faces are cut along, and the band's normal there, which
    // the faces' must match, strays by the fit over the arc's sampling.
    let (fitted, _) = crate::marched::fit_closed_band(&blend, Some(radius), fit_target * 0.5, tol)?;
    if fitted.error > fit_target {
        ogeom_bail!(
            NotDone,
            "the blend surface reached {} against a target of {fit_target}",
            fitted.error
        );
    }
    let band = fitted.curve;
    let marched = Marched {
        blend,
        band,
        fit_target,
    };
    let band: SurfaceGeometry = marched.band.clone().into();
    let (u_dom, v_dom) = band.domain();
    let band_id = model.geometry_mut().add_surface(band.clone());
    let widened = Tolerance::new_in(fit_target, tol)?;
    let mut rails = Vec::with_capacity(2);
    for f in 0..2 {
        let rail = make_edge(model, marched.border(f, tol)?, v_dom, tol)?.shape;
        model.widen(&rail, widened)?;
        rails.push(rail);
    }

    let mut history = History::new();
    let mut kept = Vec::with_capacity(2);
    let mut walked = Vec::with_capacity(2);
    for (f, face) in faces.iter().enumerate() {
        if !trim {
            walked.push(vec![rails[f].clone()]);
            continue;
        }
        let (piece, pieces) = cut_along_rail(model, face, f, &rails[f], hosts, &marched, tol)?;
        kept.push(piece);
        walked.push(pieces);
    }
    for (f, pieces) in walked.iter().enumerate() {
        let u = if f == 0 { u_dom.0 } else { u_dom.1 };
        for piece in pieces {
            let (_, range) = edge_curve(model, piece, tol)?;
            attach_pcurve(
                model,
                &piece.oriented(Orientation::Forward),
                column(u, v_dom)?,
                band_id,
                Location::identity(),
                range,
            )?;
        }
    }
    let anchors = [
        ogeom_algo::edge_vertices(model, &walked[0][0])?,
        ogeom_algo::edge_vertices(model, &walked[1][0])?,
    ];
    let [Some((anchor0, _)), Some((anchor1, _))] = anchors else {
        ogeom_bail!(Construction, "a rail of the round has no vertex");
    };
    let seam_curve = {
        let grid = marched.band.grid();
        let nv = grid.v_count();
        let control: Vec<Point> = (0..grid.u_count())
            .map(|i| grid.points()[i * nv].point())
            .collect();
        Curve::BSpline(ogeom_geom::BSplineCurve::new(
            marched.band.u_knots().clone(),
            control,
            tol,
        )?)
    };
    let seam = make_edge_between(model, seam_curve, u_dom, &anchor0, &anchor1, tol)?.shape;
    model.widen(&seam, widened)?;
    let row = |v: f64| -> OgeomResult<PlanarCurve> {
        Ok(ogeom_geom::Line2d::over(
            ogeom_math::Axis2::new(Point2::new(0.0, v), ogeom_math::Direction2::X),
            u_dom.0 - 1.0,
            u_dom.1 + 1.0,
        )?
        .into())
    };
    ogeom_algo::attach_seam(
        model,
        &seam,
        row(v_dom.0)?,
        row(v_dom.1)?,
        band_id,
        Location::identity(),
        u_dom,
    )?;
    let ring: Vec<Shape> = [
        vec![seam.clone()],
        walked[1].clone(),
        vec![seam.reversed()],
        walked[0].iter().rev().map(Shape::reversed).collect(),
    ]
    .concat();
    let wire = ogeom_algo::make_wire(model, &ring, tol)?.shape;
    let face = ogeom_algo::make_face_on(model, band_id, std::slice::from_ref(&wire), tol)?.shape;
    let spine = marched.blend.spine.clone();
    let round = crate::sheet_curved::oriented_round(
        model,
        face,
        false,
        |q| crate::marched::touching_ball(&spine, q),
        tol,
    )?;
    for face in faces {
        history.generate(face, round.clone());
    }
    if !trim {
        return Ok(Built::new(round, history));
    }
    let shell = model.add_shell(&[kept[0].clone(), round.clone(), kept[1].clone()])?;
    history.modify(faces[0], kept[0].clone());
    history.modify(faces[1], kept[1].clone());
    Ok(Built::new(shell, history))
}

/// The line `v` of a band's chart at its `u`, over the band's `v` window
/// and a little past it.
fn column(u: f64, (v0, v1): (f64, f64)) -> OgeomResult<PlanarCurve> {
    Ok(ogeom_geom::Line2d::over(
        ogeom_math::Axis2::new(Point2::new(u, 0.0), ogeom_math::Direction2::Y),
        v0 - 1.0,
        v1 + 1.0,
    )?
    .into())
}

/// Face `f` cut along the closed `rail` the round's band borders it with,
/// and the piece away from the round: back come the piece and the edges
/// the cut left along the rail, in order round it from the rail's own
/// vertex.
///
/// A rail that runs along the face's own boundary within the two edges'
/// tolerances, over all or part of its length, leaves the split nothing
/// it can cut, or pieces it cannot tell apart. The face cut back to it is
/// then the face with that stretch of its boundary replaced by the rail.
fn cut_along_rail(
    model: &mut Model,
    face: &Shape,
    f: usize,
    rail: &Shape,
    hosts: &Hosts,
    marched: &Marched,
    tol: Tolerances,
) -> OgeomResult<(Shape, Vec<Shape>)> {
    let why = match split_along_rail(model, face, f, rail, hosts, marched, tol) {
        Err(OgeomError::Construction(why)) => why,
        other => return other,
    };
    let blend = &marched.blend;
    let (touch, other) = if f == 0 {
        (&blend.touch_first, &blend.touch_second)
    } else {
        (&blend.touch_second, &blend.touch_first)
    };
    let mut contact = crate::hugged::Contact {
        touch: Vec::with_capacity(blend.len()),
        away: Vec::with_capacity(blend.len()),
        radius: 0.0,
    };
    for i in 0..blend.len() {
        let (a, b) = (touch[i] - blend.spine[i], other[i] - blend.spine[i]);
        let Ok(away) = (-(b - a * (a.dot(b) / a.dot(a)))).normalized(tol) else {
            continue;
        };
        contact.radius = contact.radius.max(a.magnitude());
        contact.touch.push(touch[i]);
        contact.away.push(away);
    }
    match crate::hugged::trimmed_along_boundary(model, face, rail, &contact, tol)? {
        Some(trimmed) => Ok(trimmed),
        None => Err(OgeomError::Construction(why)),
    }
}

/// [`cut_along_rail`] by splitting the face along the rail.
fn split_along_rail(
    model: &mut Model,
    face: &Shape,
    f: usize,
    rail: &Shape,
    hosts: &Hosts,
    marched: &Marched,
    tol: Tolerances,
) -> OgeomResult<(Shape, Vec<Shape>)> {
    let split = ogeom_heal::split_face(
        model,
        face,
        face,
        std::slice::from_ref(rail),
        ogeom_heal::Projection::OnFace,
        tol,
    )
    .map_err(|e| match e {
        OgeomError::Construction(why) => ogeom_core::ogeom_err!(
            Construction,
            "cutting a face along the line the ball touches it on fails ({why}); the line \
             leaves the face"
        ),
        other => other,
    })?;
    let cut: Vec<Shape> = split
        .history
        .generated(rail)
        .iter()
        .filter(|s| model.kind_of(s).is_ok_and(|k| k == ShapeType::Edge))
        .cloned()
        .collect();
    // The cut's edges stand on the rail's own curve: put in order along it
    // from its start, where the round's seam meets it.
    let (_, whole) = edge_curve(model, rail, tol)?;
    let mut cut = cut
        .into_iter()
        .map(|e| {
            let e = e.oriented(Orientation::Forward);
            edge_curve(model, &e, tol).map(|(_, range)| (range, e))
        })
        .collect::<OgeomResult<Vec<_>>>()?;
    cut.sort_by(|x, y| x.0.0.total_cmp(&y.0.0));
    let gap = tol.parametric() * 1e3;
    let chained = !cut.is_empty()
        && (cut[0].0.0 - whole.0).abs() <= gap
        && (cut[cut.len() - 1].0.1 - whole.1).abs() <= gap
        && cut.windows(2).all(|w| (w[1].0.0 - w[0].0.1).abs() <= gap);
    if !chained {
        ogeom_bail!(
            Construction,
            "the line the ball touches a face along does not stay on the face all the way round; \
             the cut along it leaves no closed rail"
        );
    }
    let cut: Vec<Shape> = cut.into_iter().map(|(_, e)| e).collect();
    let blend = &marched.blend;
    let surface = &hosts.surfaces[f];
    let i = blend.len() / 2;
    let (touch, other) = if f == 0 {
        (&blend.touch_first, &blend.touch_second)
    } else {
        (&blend.touch_second, &blend.touch_first)
    };
    let (centre, at, to) = (blend.spine[i], touch[i], other[i]);
    let (a, b) = (at - centre, to - centre);
    let away: Vector = -(b - a * (a.dot(b) / a.dot(a))).normalized(tol)?;
    let pieces = explore_unique(model, &split.shape, ShapeType::Face)?;
    // The pieces cover the face once: a cut the face's chart cannot hold
    // (a line round a closed spline face, across a seam its chart does not
    // wrap) parts it into pieces that do not. Their areas, integrated on
    // the exact surface, are held to the face's within the most a cut
    // standing within its tolerance of the line could move across it.
    let (rail_curve, rail_range) = edge_curve(model, rail, tol)?;
    let length = ogeom_algo::curve_length(&rail_curve, rail_range, tol)?;
    let slack = model
        .node(rail)
        .and_then(|n| n.data().as_edge().map(|d| d.tolerance.get()))
        .unwrap_or(marched.fit_target)
        * length;
    let area = |model: &Model, face: &Shape| -> Option<f64> {
        ogeom_algo::surface_properties(model, face, ogeom_mesh::Deflection::default(), tol)
            .ok()
            .filter(|found| found.deflection == 0.0)
            .map(|found| found.mass)
    };
    let whole = area(model, face);
    let parts: Option<f64> = pieces.iter().map(|p| area(model, p)).sum();
    if !matches!((whole, parts), (Some(w), Some(p)) if (w - p).abs() <= slack) {
        ogeom_bail!(
            Construction,
            "cutting a face along the line the ball touches it on does not part it into \
             pieces covering it once"
        );
    }
    // Each piece closed up before it is read: the sliver a cut across a seam
    // leaves can be shorter than the parametric tolerance, too short to
    // mesh. A piece that cannot be closed up is read as cut.
    let mut closed: Vec<OgeomResult<(Shape, Vec<Shape>)>> = pieces
        .iter()
        .map(|piece| closed_up(model, piece, cut.clone(), tol))
        .collect();
    let read: Vec<Shape> = pieces
        .iter()
        .zip(&closed)
        .map(|(piece, c)| c.as_ref().map_or_else(|_| piece.clone(), |c| c.0.clone()))
        .collect();
    for scale in [1e-3, 1e-2, 5e-2] {
        let eps = a.magnitude() * scale;
        let deflection = ogeom_mesh::Deflection {
            chord: eps * 0.1,
            ..ogeom_mesh::Deflection::default()
        };
        let probe = project_on_surface(surface, at + away * eps, 32, tol)?.point;
        let mut holding = Vec::new();
        for (k, piece) in read.iter().enumerate() {
            if ogeom_algo::classify_on_face(model, piece, probe, deflection, tol)?
                == ogeom_algo::Containment::In
            {
                holding.push(k);
            }
        }
        let [k] = holding.as_slice() else {
            continue;
        };
        let k = *k;
        return closed.swap_remove(k);
    }
    ogeom_bail!(
        Construction,
        "no piece of a face cut along its line of contact stands away from the round"
    )
}

/// The kept `piece` with the edges `cut` along a closed line, in order
/// round it, joined end to end. A cut across a periodic face's seam ends
/// on a second vertex beside the one it started from, with a sliver of the
/// seam between the two: the second vertex is merged into the first, the
/// sliver dropped, and every edge of the piece at the second vertex moved
/// onto the first. Back come the piece and the cut's edges as it holds
/// them.
fn closed_up(
    model: &mut Model,
    piece: &Shape,
    cut: Vec<Shape>,
    tol: Tolerances,
) -> OgeomResult<(Shape, Vec<Shape>)> {
    let ends = |model: &Model, e: &Shape| -> OgeomResult<(Shape, Shape)> {
        ogeom_algo::edge_vertices(model, e)?
            .ok_or_else(|| ogeom_core::ogeom_err!(Construction, "a cut edge has no vertices"))
    };
    let tolerance_of = |model: &Model, v: &Shape| -> f64 {
        model
            .node(v)
            .and_then(|n| n.data().as_vertex().map(|d| d.tolerance.get()))
            .unwrap_or(0.0)
    };
    // Each vertex a cut edge ends on that the next does not start from,
    // paired with the one it does start from.
    let mut moves: Vec<(Shape, Shape)> = Vec::new();
    for k in 0..cut.len() {
        let (_, end) = ends(model, &cut[k])?;
        let (start, _) = ends(model, &cut[(k + 1) % cut.len()])?;
        if end.is_same(&start) {
            continue;
        }
        let (p, q) = (
            crate::sheet_curved::vertex_point(model, &end)?,
            crate::sheet_curved::vertex_point(model, &start)?,
        );
        if p.distance(q) > tolerance_of(model, &end).max(tolerance_of(model, &start)) {
            ogeom_bail!(
                Construction,
                "the cut along the line the ball touches a face on does not close; its ends \
                 stand {} apart",
                p.distance(q)
            );
        }
        moves.push((end, start));
    }
    if moves.is_empty() {
        return Ok((piece.clone(), cut));
    }
    let (surface_id, _, tolerance) = unplaced_face(model, piece)?;
    let moved = |v: &Shape| -> Shape {
        moves
            .iter()
            .find(|(gone, _)| gone.is_same(v))
            .map_or_else(|| v.clone(), |(_, kept)| kept.clone())
    };
    let paired = |v: &Shape| moves.iter().any(|(g, k)| g.is_same(v) || k.is_same(v));
    let mut swap: Vec<(Shape, Vec<Shape>)> = Vec::new();
    let mut restated = cut.clone();
    for edge in explore_unique(model, piece, ShapeType::Edge)? {
        let forward = edge.oriented(Orientation::Forward);
        let (a, b) = ends(model, &forward)?;
        let on_cut = cut.iter().position(|c| c.is_same(&forward));
        if on_cut.is_none()
            && !a.is_same(&b)
            && paired(&a)
            && paired(&b)
            && moved(&a).is_same(&moved(&b))
        {
            // The sliver between a pair.
            swap.push((forward, Vec::new()));
            continue;
        }
        let (from, to) = (moved(&a), moved(&b));
        if from.is_same(&a) && to.is_same(&b) {
            continue;
        }
        let (_, range) = edge_curve(model, &forward, tol)?;
        let new =
            crate::sheet_curved::piece_of(model, &forward, surface_id, range, &from, &to, tol)?;
        if let Some(k) = on_cut {
            restated[k] = new.clone();
        }
        swap.push((forward, vec![new]));
    }
    for (gone, kept) in &moves {
        let p = crate::sheet_curved::vertex_point(model, gone)?;
        let reach =
            p.distance(crate::sheet_curved::vertex_point(model, kept)?) + tolerance_of(model, gone);
        model.widen(
            kept,
            Tolerance::new_in(reach.max(tolerance_of(model, kept)), tol)?,
        )?;
    }
    let rebuilt =
        crate::sheet_curved::rebuilt_face(model, piece, surface_id, tolerance, &swap, tol)?;
    Ok((rebuilt, restated))
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]
mod tests {
    use super::*;
    use ogeom_math::{ControlGrid, Direction, KnotVector, Plane};

    const T: Tolerances = Tolerances::millimetres();

    /// A floor z = 0 and a cubic patch rising through it over y from -8 to
    /// 8, leaning `lean` degrees off the floor across y, rippled by
    /// `ripple` and bowed by `bow`, each with the sign that sets the ball
    /// in the acute corner between them.
    fn floor_and_patch(lean: &dyn Fn(f64) -> f64, ripple: f64, rows: usize, bow: f64) -> Hosts {
        let mut points = Vec::with_capacity(4 * rows);
        #[allow(clippy::cast_precision_loss, reason = "a small count")]
        let last = (rows - 1) as f64;
        for i in 0..4 {
            let t = 11.0_f64.mul_add(f64::from(i) / 3.0, -3.0);
            for j in 0..rows {
                #[allow(clippy::cast_precision_loss, reason = "a small count")]
                let y = 16.0_f64.mul_add(j as f64 / last, -8.0);
                let (s, c) = lean(y).to_radians().sin_cos();
                let r = if j % 2 == 0 { ripple } else { -ripple };
                let b = bow * (y / 8.0).powi(2) + 0.3 * (t / 8.0).powi(2) + r;
                points.push(Point::new(t.mul_add(c, b), y, t * s));
            }
        }
        let cubic = KnotVector::new(vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0], 3).unwrap();
        let mut knots = vec![0.0; 4];
        for k in 1..rows - 3 {
            #[allow(clippy::cast_precision_loss, reason = "a small count")]
            knots.push(k as f64 / (rows - 3) as f64);
        }
        knots.extend([1.0; 4]);
        let along = KnotVector::new(knots, 3).unwrap();
        let patch = ogeom_geom::BSplineSurface::new(
            cubic,
            along,
            &ControlGrid::new(points, 4, rows).unwrap(),
            T,
        )
        .unwrap();
        let floor = PlaneSurface::over(
            Plane::through(Point::ORIGIN, Direction::Z),
            (-40.0, 40.0),
            (-40.0, 40.0),
        )
        .unwrap();
        let (s, c) = lean(0.0).to_radians().sin_cos();
        let (du, dv) = patch.d1_at(0.5, 0.5, T).unwrap();
        let sign = if du.cross(dv).dot(Vector::new(s, 0.0, -c)) > 0.0 {
            1.0
        } else {
            -1.0
        };
        let mut model = Model::new();
        let surfaces: [SurfaceGeometry; 2] = [floor.into(), patch.into()];
        let ids = [
            model.geometry_mut().add_surface(surfaces[0].clone()),
            model.geometry_mut().add_surface(surfaces[1].clone()),
        ];
        Hosts {
            ids,
            surfaces,
            signs: [1.0, sign],
            loose: false,
        }
    }

    /// The marches of a ball of `radius` along where the supports' offsets
    /// cross, each in order along its guide, the guide traced at a chord
    /// of a thousandth.
    fn marches(hosts: &Hosts, radius: f64) -> Vec<(Curve, MarchedBlend)> {
        #[allow(clippy::cast_possible_truncation, reason = "a sign")]
        let sides = Sides {
            first: 1,
            second: hosts.signs[1] as i8,
        };
        let [first, second] = &hosts.surfaces;
        let offset = |surface: &SurfaceGeometry, side: i8| -> SurfaceGeometry {
            SurfaceGeometry::Offset(Box::new(
                OffsetSurface::new(surface.clone(), f64::from(side) * radius).unwrap(),
            ))
        };
        let SurfaceIntersection::Along(guides) = ogeom_intersect::intersect_surfaces(
            &offset(first, sides.first),
            &offset(second, sides.second),
            IntersectOptions {
                marching: Marching {
                    chord: 1e-3,
                    ..Marching::default()
                },
                ..IntersectOptions::default()
            },
            T,
        )
        .unwrap() else {
            return Vec::new();
        };
        let options = Marching {
            chord: (radius * 3e-6).max(T.confusion() * 0.1),
            ..Marching::default()
        };
        let mut found = Vec::new();
        for guide in guides.into_iter().map(|c| c.curve) {
            let (lo, hi) = guide.domain();
            let Ok(blend) = march_blend_seeded(
                first,
                second,
                radius,
                &guide,
                sides,
                f64::midpoint(lo, hi),
                options,
                T,
            ) else {
                continue;
            };
            if blend.len() < 8 {
                continue;
            }
            let mut order: Vec<usize> = (0..blend.len()).collect();
            order.sort_by(|&i, &j| blend.along[i].total_cmp(&blend.along[j]));
            order.dedup_by(|j, i| blend.along[*j] <= blend.along[*i] + T.parametric());
            let blend = reordered(&blend, &order);
            found.push((guide, blend));
        }
        found
    }

    /// How far `line` stands from the ball's true contact on the first
    /// support at guide parameter `w`, between stations `i` and `i + 1`:
    /// at the same parameter, or, where that is past `within`, both ways
    /// over the stations either side, the contact from the line and the
    /// line's point from the contact anywhere there.
    #[allow(clippy::too_many_arguments, reason = "one reading, all its data")]
    fn off_contact(
        blend: &MarchedBlend,
        hosts: &Hosts,
        guide: &Curve,
        radius: f64,
        line: &ogeom_geom::BSplineCurve,
        i: usize,
        w: f64,
        within: f64,
    ) -> f64 {
        let [first, second] = &hosts.surfaces;
        let contact = |t: f64| -> Option<Point> {
            let k = if (t - blend.along[i]).abs() < (t - blend.along[i + 1]).abs() {
                i
            } else {
                i + 1
            };
            let near = [
                blend.on_first[k].0,
                blend.on_first[k].1,
                blend.on_second[k].0,
                blend.on_second[k].1,
            ];
            let x = seat_section(first, second, radius, guide, blend.sides, t, near, T).ok()?;
            first.point_at(x[0], x[1], T).ok()
        };
        let truth = contact(w).expect("the ball seats between two stations");
        let point = line.point_at(w, T).unwrap();
        let late = point.distance(truth);
        if late <= within {
            return late;
        }
        let (lo, hi) = (
            blend.along[i.saturating_sub(1)],
            blend.along[(i + 2).min(blend.len() - 1)],
        );
        // Scanned finely, then the best sample refined.
        let nearest = |g: &dyn Fn(f64) -> f64| -> f64 {
            let at = |k: u32| (hi - lo).mul_add(f64::from(k) / 64.0, lo);
            let best = (0..=64)
                .min_by(|&a, &b| g(at(a)).total_cmp(&g(at(b))))
                .unwrap();
            let step = (hi - lo) / 64.0;
            let refined = solve::minimize(
                g,
                (at(best) - step).max(lo),
                (at(best) + step).min(hi),
                solve::Criteria {
                    residual: 0.0,
                    step: 1e-15,
                    max_iterations: 200,
                },
            )
            .unwrap();
            g(at(best)).min(g(refined.value))
        };
        let to_line = nearest(&|t| line.point_at(t, T).unwrap().distance(truth));
        let to_contact = nearest(&|t| contact(t).map_or(f64::INFINITY, |p| p.distance(point)));
        to_line.max(to_contact).min(late)
    }

    /// The farthest the bare fit through the stations and the held line
    /// stand from the ball's true contact, read every eighth of the way
    /// between stations, against the error the held line states.
    fn read(hosts: &Hosts, radius: f64) -> Vec<(f64, f64, f64)> {
        let target = T.confusion() * 10.0;
        let mut out = Vec::new();
        for (guide, blend) in marches(hosts, radius) {
            let Ok(held) = contact_line(&blend, 0, hosts, &guide, radius, target, T) else {
                continue;
            };
            let stated = target.max(held.error + T.confusion());
            let bare =
                ogeom_geom::fit::fit_points_at(&blend.along, &blend.touch_first, 3, target, T)
                    .unwrap()
                    .curve;
            let (mut held_off, mut bare_off) = (0.0_f64, 0.0_f64);
            for i in 0..blend.len() - 1 {
                for k in 1..8 {
                    let w = (blend.along[i + 1] - blend.along[i])
                        .mul_add(f64::from(k) / 8.0, blend.along[i]);
                    let off = off_contact(&blend, hosts, &guide, radius, &held.line, i, w, stated);
                    held_off = held_off.max(off);
                    let off = off_contact(&blend, hosts, &guide, radius, &bare, i, w, target);
                    bare_off = bare_off.max(off);
                }
            }
            out.push((stated, held_off, bare_off));
        }
        out
    }

    /// The reader with each face's trim drawn once answers as the face
    /// classifier does, point by point: over a placed cylinder and sphere,
    /// at points on each surface, just off it, a hundredth off, and on,
    /// just inside and just past each rim.
    #[test]
    fn a_face_reader_misses_where_the_face_classifier_reads_out() {
        use ogeom_math::{Axis, Frame, Transform};
        let mut model = Model::new();
        let motion = Transform::translation(Vector::new(37.3, -11.9, 70.1))
            * Transform::rotation(Axis::Z, 0.7)
            * Transform::rotation(Axis::X, 0.4);
        let cylinder = ogeom_algo::make_cylinder(&mut model, Frame::WORLD, 2.0, 3.0, T)
            .unwrap()
            .shape;
        let sphere = ogeom_algo::make_sphere(&mut model, Frame::WORLD, 3.0, T)
            .unwrap()
            .shape;
        let mut points = Vec::new();
        for k in 0..24 {
            let a = f64::from(k) * std::f64::consts::TAU / 24.0 + 0.01;
            for off in [0.0, 1e-6, 1e-2, -1e-2] {
                let r = 2.0 + off;
                for z in [
                    -1e-2,
                    -1e-6,
                    0.0,
                    1e-6,
                    1e-4,
                    1.5,
                    3.0 - 1e-4,
                    3.0,
                    3.0 + 1e-6,
                    3.01,
                ] {
                    points.push(Point::new(r * a.cos(), r * a.sin(), z));
                }
                for (rho, z) in [(1.0, 3.0), (1.999, 0.0), (2.001, 3.0), (0.5, -1e-6)] {
                    points.push(Point::new(rho * a.cos(), rho * a.sin(), z + off));
                }
                let r = 3.0 + off;
                for t in [-1.55, -0.8, 0.0, 0.8, 1.56] {
                    let (s, c) = f64::sin_cos(t);
                    points.push(Point::new(r * c * a.cos(), r * c * a.sin(), r * s));
                }
            }
        }
        let deflection = ogeom_mesh::Deflection::default();
        let (mut out, mut on, mut held) = (0, 0, 0);
        for solid in [cylinder, sphere] {
            let placed = ogeom_algo::transformed(&mut model, &solid, motion)
                .unwrap()
                .shape;
            for face in explore(&model, &placed, Filter::OfType(ShapeType::Face)).unwrap() {
                let reader = FaceReader::of(&model, &face, deflection, T).unwrap();
                for &q in &points {
                    let p = motion.apply(q);
                    let want =
                        ogeom_algo::classify_on_face(&model, &face, p, deflection, T).unwrap();
                    match want {
                        ogeom_algo::Containment::Out => out += 1,
                        ogeom_algo::Containment::On => on += 1,
                        ogeom_algo::Containment::In => held += 1,
                    }
                    assert_eq!(
                        reader.misses(&model, p, T).unwrap(),
                        want == ogeom_algo::Containment::Out,
                        "at {q:?} the classifier reads {want:?}"
                    );
                }
            }
        }
        assert!(
            out > 0 && on > 0 && held > 0,
            "out {out}, on {on}, in {held}"
        );
    }

    /// Where the patch twists and ripples along a guide traced coarsely,
    /// the ball's touch point on the floor runs unevenly in the guide's
    /// parameter, and a fit through
    /// the march's stations alone strays from the true contact between
    /// them by ten times its target. The line held to the contact between
    /// the stations stands within the error it states, read every eighth
    /// of the way between them both ways: the contact from the line and
    /// the line from the contact.
    #[test]
    fn a_line_of_contact_holds_its_stated_error_between_the_stations() {
        let hosts = floor_and_patch(&|y| 25.0_f64.mul_add(y / 8.0, 55.0), 0.1, 9, 0.4);
        let target = T.confusion() * 10.0;
        let lines = read(&hosts, 2.0);
        assert!(!lines.is_empty(), "a line of contact is read on the floor");
        for (stated, held, _) in &lines {
            assert!(
                held <= stated,
                "the line stands {held:e} off, stating {stated:e}"
            );
        }
        let strayed = lines.iter().map(|l| l.2).fold(0.0, f64::max);
        assert!(
            strayed > target * 5.0,
            "the stations alone leave the contact between them: {strayed:e}"
        );
    }
}
