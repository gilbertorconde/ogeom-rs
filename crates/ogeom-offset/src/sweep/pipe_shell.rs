//! The pipe shell entry points, their laws and corners, and the spine and profile checks.

use super::*;

/// Sweep a planar profile (a wire, or a face whose holes ride along)
/// down an arbitrary spine, one skinned wall per profile loop.
///
/// The spine may be a single edge or a wire of edges of any curve the
/// vocabulary evaluates: lines, arcs, splines, helices. Frames along it are
/// rotation-minimizing by default (the double-reflection construction), so
/// the profile neither twists nor kinks where the spine bends; `frenet`
/// asks for the Frenet frame instead, which turns with the spine's own
/// curvature, the law a thread wants. Stations are placed by each edge's
/// own turning, the skin holds every transported section to `tolerance`
/// (along the profile between its samples as well as at them, the
/// sampling refined where the skin misses), and the caps sit
/// perpendicular to the spine's ends, holes and all.
///
/// Each spine edge skins its own run of wall, and neighbouring runs share
/// the section where their edges meet, so a join where the curvature steps
/// (an arc running on into its tangent line) is followed exactly rather
/// than smoothed by one fit across it. A run whose sections all lie in one
/// plane is that plane.
///
/// A sharp corner is mitred. Between straight legs the mitre is a plane and
/// each wall is sheared onto it; where a leg is curved the two legs' walls
/// end on the crossing of their generators (each profile point's own path
/// down either leg, run straight on past the corner), which is exact where
/// the corner turns in the leg's plane; there a disc centred on an open
/// spine is the union of its legs' cylinders and tori and their straight
/// run-ons outside the turn, cut on the mitre plane, and any other face on
/// an open spine of lines and arcs is the solid its rings' closed-form
/// walls bound, each cut on the mitre plane outside the turn and on the
/// crossing of its points' paths inside it. Where it turns a
/// curved leg out of its plane the generators miss, and the spine is swept
/// in pieces instead: each side runs on straight past the corner, is
/// trimmed by the mitre plane, and the pieces are fused, the difference
/// between their sections standing as a face of the mitre plane.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if the
/// profile is not planar, leans along the spine, or does not sit at the
/// spine's start; if `frenet` is asked of a spine that never bends, or of a
/// cornered one; if a wire (not a face) is swept round a corner that turns
/// a curved leg out of its plane, which only solid pieces can mitre; if the
/// spine all but doubles back at a corner; or if a leg is shorter than its
/// corner's reach.
/// [`OgeomError::NotDone`](ogeom_core::OgeomError::NotDone) if the skin
/// cannot reach the tolerance.
pub fn make_pipe_shell(
    model: &mut Model,
    profile: &Shape,
    spine: &Shape,
    frenet: bool,
    tolerance: f64,
    tol: Tolerances,
) -> OgeomResult<Built> {
    let law = if frenet {
        PipeLaw::Frenet
    } else {
        PipeLaw::RotationMinimizing
    };
    make_pipe_shell_with(
        model,
        profile,
        spine,
        &law,
        PipeCorners::Mitre,
        tolerance,
        tol,
    )
}

/// How a pipe's section turns about its spine.
#[derive(Debug, Clone, Copy)]
pub enum PipeLaw<'a> {
    /// Double-reflection rotation-minimizing frames: the section neither
    /// twists nor kinks where the spine bends.
    RotationMinimizing,
    /// The Frenet frame, turning with the spine's own curvature.
    Frenet,
    /// The section's normal axis points at `guide`, a curve running beside
    /// the spine: at each station, where the guide crosses the plane square
    /// to the spine there.
    Auxiliary {
        /// An edge or wire beside the spine.
        guide: &'a Shape,
    },
    /// Project this fixed direction into each section plane to get its
    /// binormal. A tangent parallel to the direction has no such frame.
    Binormal(Direction),
    /// Keep the support normal as the section's first axis. The profile
    /// keeps its initial angle to that axis. See [`make_pipe_shell_certified`].
    SurfaceNormal(&'a SurfaceGeometry),
    /// As [`Self::SurfaceNormal`], on the placed face, including its bounds.
    FaceNormal(&'a Shape),
    /// The section keeps the frame it has at the spine's start all the
    /// way: carried by translation along the spine, never turned.
    Fixed,
}

/// How a pipe turns a sharp corner of its spine.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum PipeCorners {
    /// The walls sheared onto the plane halving the corner.
    #[default]
    Mitre,
    /// Each leg runs on straight past the corner until its section clears
    /// the other leg's far side, and the legs are fused: the outside of the
    /// corner square.
    Extended,
    /// Each leg ends square at the corner and the section turns about the
    /// corner through its angle, joining the two ends: the outside of the
    /// corner rounded.
    ///
    /// A face's corner is the union of the legs and its section's half
    /// outside the turn revolved about the corner's axis, and a closed
    /// wire's is that solid's walls. An open wire bounds no solid: its
    /// sheet is rounded point by point, each point of the section outside
    /// the turn turning about the axis and each point inside cut on the
    /// plane halving the corner. A closed wire split into open ones sweeps
    /// its walls so only where each point of it inside the turn reaches
    /// the corner's axis across the section's interior; a section turned
    /// about the spine so that its walls inside the turn are covered by
    /// the other leg (a tilted square) does not.
    Round,
}

/// [`make_pipe_shell`] with a frame law: the section turns about the spine
/// the way `law` says.
///
/// # Errors
///
/// As [`make_pipe_shell_with`].
pub fn make_pipe_shell_law(
    model: &mut Model,
    profile: &Shape,
    spine: &Shape,
    law: PipeLaw<'_>,
    tolerance: f64,
    tol: Tolerances,
) -> OgeomResult<Built> {
    make_pipe_shell_with(
        model,
        profile,
        spine,
        &law,
        PipeCorners::Mitre,
        tolerance,
        tol,
    )
}

/// [`make_pipe_shell`] with a frame law and a way of turning corners.
///
/// Extended and round corners, and the auxiliary and binormal laws round
/// a sharp corner, sweep a face run by run (as do extended and round
/// corners under the Frenet frame): the spine is cut at its sharp
/// corners, each smooth run swept on its own (a straight run whose section
/// keeps its frame as the prism of it), and the runs joined at each corner,
/// open spine or closed. A mitre runs each side on straight past the
/// corner and trims it by the plane halving the corner; an extended corner
/// runs each side on until its section clears the other's far side; a
/// round corner turns the half of the section outside the corner about the
/// corner's axis. The rotation-minimizing frame carries the section across
/// a corner by that turn; the Frenet, auxiliary and binormal laws place it
/// themselves (the Frenet frame by each run's own curvature), so their runs may meet a mitre with different sections, the
/// difference standing as a face of the mitre plane. A straight run
/// meeting a skinned run at a mitre takes, for each ring the two share
/// within `tolerance`, the skin's own fit of it, so the two cut the mitre
/// plane alike. A closed wire sweeps the walls of the face it bounds, the
/// end caps taken off. Between straight legs
/// with the rotation-minimizing frame on an open spine, every corner is
/// built as before: each leg a prism and each round corner the section
/// revolved. An auxiliary or binormal law round a closed spine with no
/// sharp corner sweeps as the rotation-minimizing frame does where its
/// frames are those turned by a fixed angle; elsewhere its own frames,
/// single-valued round the spine, are skinned round it and held to
/// `tolerance` against the law, each hole a void tunnel of its own shell.
/// Under those laws each hole of a face swept along an open spine sweeps
/// its own solid, cut from the outer one. On a spine with no sharp corner
/// every way of turning corners is the same solid. An open wire down an
/// open spine of lines and arcs under the rotation-minimizing frame sweeps
/// one exact sheet: each line leg the prism of its section and each arc
/// leg its revolution about the arc's axis, run on straight past each
/// mitred corner and cut on the plane halving it, and at a round corner
/// the section's part outside the turn revolved about the corner. Inside a
/// corner each leg's wall runs on until it meets the other's: on the plane
/// halving a corner between two lines, and on the conic a straight profile
/// edge's two walls share where a corner against an arc turns in the arc's
/// plane, or on a curve fitted through a curved edge's points' crossings,
/// its error stated as its tolerance and held to `tolerance`. Round a
/// closed spine of lines and arcs an open wire sweeps a ring of that
/// sheet, from the middle of the first leg round to there, where it closes
/// on itself, the corner where the spine closes turned as any other. The
/// Frenet (round corners only), auxiliary and binormal laws sweep an open
/// wire round sharp corners where their frames are the
/// rotation-minimizing ones turned by a fixed angle, as that sheet. Down
/// an open spine with a leg that is neither a line nor an arc, or under a
/// law whose frames are not those turned by a fixed angle along a spine
/// with no sharp corner, an open wire sweeps one sheet of fitted skins held
/// to `tolerance`: each profile edge's strip run by run, neighbouring
/// strips sharing their rails and neighbouring runs their rows, nothing
/// capping the ends. Round its sharp corners each profile point follows
/// the exact sheet's rules: outside a mitred corner against a curved leg
/// its end row runs on straight to the plane halving the corner, as two
/// ruled faces sharing their cut; outside a round one it turns about the
/// corner's axis; inside either it runs on until its paths down the two
/// legs cross.
///
/// The profile may be a shell or compound of planar faces in one plane, as
/// [`sweep_each_face`](ogeom_algo::sweep_each_face) takes them: each face
/// is swept down the spine on its own, faces apart into a compound of
/// solids, and an edge two faces share sweeps one wall between their
/// solids, glued into a compsolid.
///
/// The history records each profile edge as generating every piece of
/// the wall it swept and each profile vertex the edges of its path; the
/// caps carry `SWEEP_BOTTOM` and `SWEEP_TOP` derived from the profile. A
/// face no one profile edge swept (two runs meeting on a mitre plane with
/// different sections) is generated by the profile.
///
/// # Errors
///
/// As [`make_pipe_shell`] and [`sweep_each_face`](ogeom_algo::sweep_each_face), and
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) where
/// the law or the corners are asked of a spine they do not serve: an open
/// wire swept round a corner run by run, or round an extended corner, or
/// down legs too short for their corners' reach, or into itself, or round
/// a round corner turning so little that its round falls within the
/// confusion distance of its square end, or reaching inside a corner that
/// turns an arc out of its plane, or so far that a point's two paths there miss each other
/// or meet past a leg's end, or inside a corner against a curved leg whose
/// paths pass each other, or under a law that turns its section other than the
/// rotation-minimizing frame does round a sharp corner, the Frenet
/// frame along a straight run
/// between sharp corners, a round corner where the law sets the next run's
/// section other than the first's turned about the corner (or the frame
/// comes home turned round a closed spine); an open wire round a closed
/// spine with an edge neither a line nor an arc, or round which the
/// rotation-minimizing frame comes home turned; where the guide does not
/// cross a station's plane, or the spine's tangent runs along the binormal
/// or toward the guide.
#[allow(clippy::too_many_arguments)]
pub fn make_pipe_shell_with(
    model: &mut Model,
    profile: &Shape,
    spine: &Shape,
    law: &PipeLaw<'_>,
    corners: PipeCorners,
    tolerance: f64,
    tol: Tolerances,
) -> OgeomResult<Built> {
    if matches!(
        model.kind_of(profile)?,
        ShapeType::Shell | ShapeType::Compound
    ) {
        return ogeom_algo::sweep_each_face(model, profile, None, tol, |model, face| {
            make_pipe_shell_with(model, face, spine, law, corners, tolerance, tol)
        });
    }
    let built = pipe_shell_ends(model, profile, spine, law, corners, false, tolerance, tol)?;
    traced_pipe(
        model,
        built,
        profile,
        profile,
        spine,
        Some(law),
        tolerance,
        tol,
    )
}

/// [`make_pipe_shell`] under the rotation-minimizing frame, its records
/// left as the construction made them: a pipe built as a step of another
/// sweep, whose own records are what that sweep reports.
pub(super) fn pipe_shell_plain(
    model: &mut Model,
    profile: &Shape,
    spine: &Shape,
    tolerance: f64,
    tol: Tolerances,
) -> OgeomResult<Built> {
    pipe_shell_ends(
        model,
        profile,
        spine,
        &PipeLaw::RotationMinimizing,
        PipeCorners::Mitre,
        false,
        tolerance,
        tol,
    )
}

/// A pipe's records traced per profile edge (see [`traced::traced`]): the
/// profile stands at the spine's start, and the far cap, where the spine
/// is open, square to its end. Under a `law` whose sections are known
/// without the pipe (the rotation-minimizing frames, or none turned at
/// all), the profile carried to the middle of each spine edge seeds that
/// run's walls too.
#[allow(clippy::too_many_arguments)]
pub(crate) fn traced_pipe(
    model: &mut Model,
    built: Built,
    profile: &Shape,
    given: &Shape,
    spine: &Shape,
    law: Option<&PipeLaw<'_>>,
    tolerance: f64,
    tol: Tolerances,
) -> OgeomResult<Built> {
    let stations = frames::path_stations(model, spine, tol)?;
    let (first, last) = (stations[0].at, stations[stations.len() - 1].at);
    let closed = first.distance(last) <= tol.confusion() * 10.0;
    let carried = match law {
        Some(PipeLaw::RotationMinimizing | PipeLaw::Fixed) => {
            let fixed = matches!(law, Some(PipeLaw::Fixed));
            // Each spine edge's middle, as a share of the walk's length.
            let mut run = vec![0.0_f64];
            for pair in stations.windows(2) {
                let last_run = run[run.len() - 1];
                run.push(last_run + pair[0].at.distance(pair[1].at));
            }
            let total = run[run.len() - 1];
            let mut shares = vec![0.0];
            if total > tol.confusion() {
                let edges = stations.iter().map(|s| s.edge).max().unwrap_or(0);
                for edge in 0..=edges {
                    let along: Vec<f64> = stations
                        .iter()
                        .zip(&run)
                        .filter(|(s, _)| s.edge == edge)
                        .map(|(_, r)| *r)
                        .collect();
                    if let (Some(a), Some(b)) = (along.first(), along.last()) {
                        shares.push((f64::midpoint(*a, *b) / total).clamp(0.0, 1.0));
                    }
                }
            }
            let found = frames::rotation_minimizing_frames(model, spine, &shares, None, tol)?;
            let placed = if found.closing_twist.is_some() {
                found.closed_up(tol)?
            } else {
                found.frames
            };
            let frame_of = |f: &frames::CurveFrame| Frame::new(f.at, f.tangent, f.normal, tol);
            let start = frame_of(&placed[0])?;
            let mut out = Vec::with_capacity(placed.len());
            for f in &placed[1..] {
                out.push(if fixed {
                    Transform::translation(f.at - placed[0].at)
                } else {
                    Transform::from_frame(&frame_of(f)?) * Transform::to_frame(&start)
                });
            }
            out
        }
        _ => Vec::new(),
    };
    let ends = traced::SweepEnds {
        start: ogeom_algo::find_plane(model, profile, tol)?,
        far: (!closed).then_some(last),
        caps: true,
        carried,
        further: Vec::new(),
        images_on_earlier_caps: false,
    };
    traced::traced(model, built, profile, given, &ends, tolerance, tol)
}

/// [`make_pipe_shell_with`], and where `exact_ends` asks it, a pipe swept
/// by a skin under the auxiliary or binormal law ends on its end sections
/// exactly wherever their loops have an exact rational form (see
/// [`Carried`]).
#[allow(clippy::too_many_arguments)]
pub(crate) fn pipe_shell_ends(
    model: &mut Model,
    profile: &Shape,
    spine: &Shape,
    law: &PipeLaw<'_>,
    corners: PipeCorners,
    exact_ends: bool,
    tolerance: f64,
    tol: Tolerances,
) -> OgeomResult<Built> {
    // The spine and an auxiliary guide are swept where they stand.
    let placed = placed_path(model, spine, tol)?;
    let guide = match law {
        PipeLaw::Auxiliary { guide } => Some(placed_path(model, guide, tol)?),
        _ => None,
    };
    let placed_law = match (law, &guide) {
        (PipeLaw::Auxiliary { .. }, Some(guide)) => PipeLaw::Auxiliary { guide },
        _ => *law,
    };
    let guide_moved =
        matches!((law, &guide), (PipeLaw::Auxiliary { guide: given }, Some(g)) if *given != g);
    if placed != *spine || guide_moved {
        let mut built = pipe_shell_ends(
            model,
            profile,
            &placed,
            &placed_law,
            corners,
            exact_ends,
            tolerance,
            tol,
        )?;
        built.history.generate(spine, built.shape.clone());
        return Ok(built);
    }
    if matches!(law, PipeLaw::SurfaceNormal(_) | PipeLaw::FaceNormal(_)) {
        return Ok(certified::sweep(
            model,
            profile,
            spine,
            law,
            &evolving::Ramp::level(0.0),
            tolerance,
            tol,
        )?
        .built);
    }
    // A section carried by translation turns no corner: every way of
    // turning one is the same solid.
    if matches!(law, PipeLaw::Fixed) {
        return crate::fixed::fixed_pipe(model, profile, spine, tol);
    }
    // Whether a wire closes is asked of it as stored: walked backward it
    // closes or not as it does.
    let stored = match profile.orientation() {
        ogeom_topo::Orientation::Reversed => profile.reversed(),
        _ => profile.clone(),
    };
    if model.kind_of(profile)? == ShapeType::Wire
        && !ogeom_algo::is_wire_closed(model, &stored, tol)?
        && !spine_closes(model, spine, tol)?
    {
        if !open_lines::lines_and_arcs(model, spine)? {
            return open_skinned::open_wire_skinned(
                model, profile, spine, law, corners, tolerance, tol,
            );
        }
        if matches!(law, PipeLaw::RotationMinimizing) {
            return open_lines::open_wire_legs(model, profile, spine, corners, tolerance, tol);
        }
        let sharp = has_sharp_corner(model, spine, tol)?;
        // The Frenet frame has no direction at a mitre, as for a face.
        if !(matches!(law, PipeLaw::Frenet) && corners == PipeCorners::Mitre) && sharp {
            return open_lines::open_wire_law(model, profile, spine, law, corners, tolerance, tol);
        }
        if !sharp {
            return open_skinned::open_wire_skinned(
                model, profile, spine, law, corners, tolerance, tol,
            );
        }
    }
    // Round a closed spine of lines and arcs an open wire sweeps a ring of
    // the same sheet.
    if model.kind_of(profile)? == ShapeType::Wire
        && !ogeom_algo::is_wire_closed(model, &stored, tol)?
        && spine_closes(model, spine, tol)?
    {
        if !open_lines::lines_and_arcs(model, spine)? {
            ogeom_bail!(
                Construction,
                "an open wire sweeps a ring round a closed spine of lines and arcs; \
                 round a closed spine with any other edge it is not built"
            );
        }
        if matches!(law, PipeLaw::RotationMinimizing) {
            return open_lines::open_wire_legs(model, profile, spine, corners, tolerance, tol);
        }
        let sharp = has_sharp_corner(model, spine, tol)? || closes_on_a_corner(model, spine, tol)?;
        if matches!(law, PipeLaw::Frenet) && corners == PipeCorners::Mitre && sharp {
            ogeom_bail!(
                Construction,
                "a Frenet frame has no direction at a mitred corner; an open wire \
                 round a cornered closed spine turns its corners round under it"
            );
        }
        return open_lines::open_wire_law(model, profile, spine, law, corners, tolerance, tol);
    }
    if corners != PipeCorners::Mitre
        && matches!(law, PipeLaw::RotationMinimizing)
        && model.kind_of(profile)? == ShapeType::Face
        && let Some(legs) = straight_legs(model, spine, tol)?
        && legs.len() > 1
        && !spine_closes(model, spine, tol)?
    {
        return cornered_lines(model, profile, spine, &legs, corners, tol);
    }
    let classic = matches!(law, PipeLaw::RotationMinimizing | PipeLaw::Frenet);
    let sharp = has_sharp_corner(model, spine, tol)? || closes_on_a_corner(model, spine, tol)?;
    if sharp && (corners != PipeCorners::Mitre || !classic) {
        return corners::law_cornered(model, profile, spine, law, corners, None, tolerance, tol);
    }
    if !classic && !sharp && spine_closes(model, spine, tol)? {
        // A law round a smooth closed spine whose frames are the
        // rotation-minimizing ones sweeps as that frame does.
        if !corners::law_is_rotation_minimizing(model, spine, law, tolerance, tol)? {
            // Any other law's frames are its own, single-valued round the
            // spine: the skin closes on them.
            let still = evolving::Ramp::level(0.0);
            let built =
                evolving::closed_law_pipe(model, profile, spine, law, &still, tolerance, tol)?;
            state_new_gaps(model, &[profile.clone(), spine.clone()], &built.shape, tol)?;
            return Ok(built);
        }
        return pipe_shell_ends(
            model,
            profile,
            spine,
            &PipeLaw::RotationMinimizing,
            corners,
            false,
            tolerance,
            tol,
        );
    }
    let built = pipe_shell_law(model, profile, spine, law, exact_ends, tolerance, tol, None)?;
    state_new_gaps(model, &[profile.clone(), spine.clone()], &built.shape, tol)?;
    Ok(built)
}

/// Whether the spine comes back to where it starts.
pub(super) fn spine_closes(model: &Model, spine: &Shape, tol: Tolerances) -> OgeomResult<bool> {
    let stations = frames::path_stations(model, spine, tol)?;
    Ok(stations[0].at.distance(stations[stations.len() - 1].at) <= tol.confusion() * 10.0)
}

/// Whether a closed spine turns sharply where it comes back to its start.
pub(super) fn closes_on_a_corner(
    model: &Model,
    spine: &Shape,
    tol: Tolerances,
) -> OgeomResult<bool> {
    if !spine_closes(model, spine, tol)? {
        return Ok(false);
    }
    let stations = frames::path_stations(model, spine, tol)?;
    let (a, b) = (stations[stations.len() - 1].tangent, stations[0].tangent);
    Ok(a.cross(b).magnitude() > tol.angular() || a.dot(b) < 0.0)
}

/// Refuse a profile on `plane` that does not stand square to the spine at
/// its start `at`: square to the start tangent, read exactly off the first
/// edge, to an angle's tolerance, and through the start point.
pub(crate) fn profile_square_at_start(
    model: &Model,
    plane: &Plane,
    spine: &Shape,
    at: Point,
    tol: Tolerances,
) -> OgeomResult<()> {
    let exact_t0 = {
        let first = match model.kind_of(spine)? {
            ShapeType::Edge => spine.clone(),
            _ => model.ordered_children_of(spine)?[0].clone(),
        };
        let (curve, range) = spine_curve_of(model, &first)?;
        let reversed = first.orientation() == ogeom_topo::Orientation::Reversed;
        let d = curve.d1_at(if reversed { range.1 } else { range.0 }, tol)?;
        let d = if reversed { -d } else { d };
        d / d.magnitude()
    };
    if plane.normal().vector().cross(exact_t0).magnitude() > tol.angular() {
        ogeom_bail!(
            Construction,
            "the profile leans along its spine; a pipe shell runs square to \
             the start"
        );
    }
    if plane.distance_to(at) > tol.confusion() * 100.0 {
        ogeom_bail!(
            Construction,
            "the profile does not sit at the spine's start"
        );
    }
    Ok(())
}
