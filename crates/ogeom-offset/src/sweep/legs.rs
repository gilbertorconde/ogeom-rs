//! Spines of lines and arcs swept exactly: tangent legs, straight legs mitred or cornered.

use super::*;

/// One edge of a spine of lines and arcs: where it starts, its heading at
/// either end, and the motion that carries the section down it.
pub(super) struct Leg {
    pub(super) start: Point,
    pub(super) heading: (Vector, Vector),
    pub(super) motion: Transform,
    pub(super) along: LegKind,
}

/// How a [`Leg`] carries its section: by its displacement, or about the
/// arc's axis (through its centre, turning the way the walk does) by its
/// angle.
#[derive(Clone, Copy)]
pub(super) enum LegKind {
    Line(Vector),
    Arc(ogeom_math::Axis, f64),
}

/// The pipe along a spine of lines and circular arcs meeting tangent to
/// one another, built exactly: down a line the section is extruded, round
/// an arc it is revolved about the arc's axis (the rotation-minimizing
/// frame of a circle is its own rotation), and the legs are fused on the
/// sections they share. Every wall is then the closed form its profile
/// edge sweeps: a plane, drum, cone, ball or torus where the edge is a
/// line or circle. `None` where the spine or profile is not of that kind,
/// for the general construction to take.
pub(super) fn exact_legs(
    model: &mut Model,
    profile: &Shape,
    spine: &Shape,
    frenet: bool,
    tolerance: f64,
    tol: Tolerances,
    mut walls: Option<&mut traced::TubeWalls>,
) -> OgeomResult<Option<Built>> {
    use ogeom_geom::{Curve, Curve3d as _};
    let edges: Vec<Shape> = match model.kind_of(spine)? {
        ShapeType::Edge => vec![spine.clone()],
        ShapeType::Wire => model.ordered_children_of(spine)?,
        _ => return Ok(None),
    };
    let solid = match model.kind_of(profile)? {
        ShapeType::Face => true,
        ShapeType::Wire => false,
        _ => return Ok(None),
    };
    if edges.is_empty() || (!solid && edges.len() > 1) {
        return Ok(None);
    }
    let mut legs = Vec::with_capacity(edges.len());
    for edge in &edges {
        let (curve, range) = spine_curve_of(model, edge)?;
        let reversed = edge.orientation() == ogeom_topo::Orientation::Reversed;
        let (t0, t1) = if reversed { (range.1, range.0) } else { range };
        let (a, b) = (curve.point_at(t0, tol)?, curve.point_at(t1, tol)?);
        let sense = if reversed { -1.0 } else { 1.0 };
        let heading = (curve.d1_at(t0, tol)? * sense, curve.d1_at(t1, tol)? * sense);
        let basis = match &curve {
            Curve::Trimmed(t) => t.basis().clone(),
            other => other.clone(),
        };
        let (motion, along) = match basis {
            Curve::Line(_) => {
                if frenet {
                    return Ok(None);
                }
                (Transform::translation(b - a), LegKind::Line(b - a))
            }
            Curve::Circle(c) => {
                let frame = c.circle().frame();
                // Turning the way the walk heads at its start.
                let turn = (a - frame.origin()).cross(heading.0);
                let direction = if turn.dot(frame.z().vector()) > 0.0 {
                    frame.z()
                } else {
                    -frame.z()
                };
                let axis = ogeom_math::Axis {
                    location: frame.origin(),
                    direction,
                };
                let angle = (t1 - t0).abs();
                (Transform::rotation(axis, angle), LegKind::Arc(axis, angle))
            }
            _ => return Ok(None),
        };
        legs.push(Leg {
            start: a,
            heading,
            motion,
            along,
        });
    }
    // Legs meet tangent, or all are straight and their corners are mitred
    // exactly below, or a face turns corners in the planes of the arcs
    // beside them, a disc as its legs' union and any other face as its
    // walls; any other corner is mitred by the general path.
    let sharp = |x: Vector, y: Vector| {
        x.cross(y).magnitude() > tol.angular() * x.magnitude() * y.magnitude() || x.dot(y) <= 0.0
    };
    // Round a ring, where the last leg runs into the first is a corner too.
    let (first, last) = (&legs[0], &legs[legs.len() - 1]);
    let closes_sharp = first.start.distance(last.motion.apply(last.start))
        <= tol.confusion() * 10.0
        && sharp(last.heading.1, first.heading.0);
    let cornered = closes_sharp
        || legs
            .windows(2)
            .any(|pair| sharp(pair[0].heading.1, pair[1].heading.0));
    if cornered {
        let lines: Option<Vec<(Point, Vector)>> = legs
            .iter()
            .map(|leg| match leg.along {
                LegKind::Line(v) => Some((leg.start, v)),
                LegKind::Arc(..) => None,
            })
            .collect();
        return match lines {
            Some(lines) if solid && !frenet => {
                mitred_lines(model, profile, spine, &lines, tol, walls)
            }
            None if solid && !frenet => {
                match mitred_arcs::mitred_arcs(model, profile, spine, &legs, tol, walls)? {
                    Some(built) => Ok(Some(built)),
                    None => open_lines::face_legs(model, profile, spine, tolerance, tol),
                }
            }
            _ => Ok(None),
        };
    }
    // The profile square to the spine's exact start tangent, and on it.
    let Some(plane) = ogeom_algo::find_plane(model, profile, tol)? else {
        return Ok(None);
    };
    let t0 = legs[0].heading.0;
    if plane.normal().vector().cross(t0).magnitude() > tol.angular() * t0.magnitude()
        || plane.distance_to(legs[0].start) > tol.confusion() * 100.0
    {
        return Ok(None);
    }

    let mut joined: Vec<Shape> = Vec::new();
    let mut carried = Transform::IDENTITY;
    for (i, leg) in legs.iter().enumerate() {
        // Rebuilt even where it stands: the caps are this face, and it
        // carries its trims on its own plane.
        let heading = carried.apply_vector(legs[0].heading.0);
        let section = realized_profile_wound(model, profile, &carried, Some(heading), tol)?;
        let piece = match leg.along {
            LegKind::Line(v) => ogeom_algo::make_prism(model, &section, v, tol)?.shape,
            LegKind::Arc(axis, angle) => {
                ogeom_algo::make_revolution(model, &section, axis, angle, tol)?.shape
            }
        };
        carried = leg.motion * carried;
        if let Some(walls) = walls.as_deref_mut() {
            walls.record(model, &piece, i);
        }
        joined.push(piece);
    }
    let result = evolved::fuse_with_walls(model, joined, tol, walls)?;
    Ok(result.map(|shape| {
        let mut history = History::new();
        history.generate(spine, shape.clone());
        history.generate(profile, shape.clone());
        Built::new(shape, history)
    }))
}

/// A face swept down a spine of straight legs with corners, exactly: each
/// leg is the profile's prism, run on past its corners and trimmed by the
/// mitre plane that halves each corner, and the pieces are fused. The
/// section turns at each corner by the least rotation taking one leg's
/// heading to the next's, as the rotation-minimizing frame does, and every
/// wall is the closed form its profile edge sweeps along a line.
///
/// Round a spine that closes on itself the corner where it closes is
/// mitred too and there are no caps. That holds only where the section
/// comes back onto itself: the legs and corners carry it home unturned, or
/// every edge of the profile is a whole circle about the spine's start, which
/// any turn about the spine leaves where it is.
///
/// `None` where a ring's section would come back turned (the general
/// construction settles that), a corner all but doubles back, or a leg is
/// too short for the corners at its ends to trim it apart.
fn mitred_lines(
    model: &mut Model,
    profile: &Shape,
    spine: &Shape,
    legs: &[(Point, Vector)],
    tol: Tolerances,
    mut walls: Option<&mut traced::TubeWalls>,
) -> OgeomResult<Option<Built>> {
    let ring = match (legs.first(), legs.last()) {
        (Some(first), Some(last)) => first.0.distance(last.0 + last.1) <= tol.confusion() * 10.0,
        _ => false,
    };
    let bounds = ogeom_algo::shape_bounds(model, profile, tol)?;
    let (Some(low), Some(high)) = (bounds.low(), bounds.high()) else {
        return Ok(None);
    };
    let width = low.distance(high);
    let unit = |v: Vector| v / v.magnitude();
    // Each corner's mitre: its point and the normal of the plane halving it,
    // pointing on along the next leg.
    // Round a ring, the last corner is where the last leg runs into the
    // first.
    let n = legs.len();
    let corner_count = if ring { n } else { n.saturating_sub(1) };
    let mut mitres: Vec<(Point, Vector)> = Vec::with_capacity(corner_count);
    for i in 0..corner_count {
        let next = (i + 1) % n;
        let (d0, d1) = (unit(legs[i].1), unit(legs[next].1));
        // A corner turning past a right angle and a half reaches too far
        // along its legs for the mitre to stay on them.
        if d0.dot(d1) < DOUBLED_BACK {
            return Ok(None);
        }
        mitres.push((legs[next].0, unit(d0 + d1)));
    }
    // The mitres either side of leg `i`: the corner it leaves and the one
    // it runs into.
    let before_of = |i: usize| -> Option<usize> {
        if i > 0 {
            Some(i - 1)
        } else {
            ring.then(|| n - 1)
        }
    };
    let after_of = |i: usize| -> Option<usize> { (ring || i + 1 < n).then_some(i) };
    // How far a section reaches along its leg from a corner's mitre.
    let reach = width * 2.0;
    for (i, (_, v)) in legs.iter().enumerate() {
        let corners = f64::from(u8::from(before_of(i).is_some()) + u8::from(after_of(i).is_some()));
        if v.magnitude() <= reach * corners * 0.5 {
            return Ok(None);
        }
    }
    if ring && !comes_home(model, profile, legs, width, tol)? {
        return Ok(None);
    }

    let mut carried = Transform::IDENTITY;
    let mut joined: Vec<Shape> = Vec::new();
    for (i, &(_, v)) in legs.iter().enumerate() {
        let d = unit(v);
        let before = if before_of(i).is_some() { reach } else { 0.0 };
        let after = if after_of(i).is_some() { reach } else { 0.0 };
        let section = realized_profile_wound(
            model,
            profile,
            &(Transform::translation(-d * before) * carried),
            Some(d),
            tol,
        )?;
        let mut piece =
            ogeom_algo::make_prism(model, &section, v + d * (before + after), tol)?.shape;
        // Trimmed back to the mitres at either end.
        for (at, normal, keep_ahead) in [
            before_of(i).map(|k| (mitres[k].0, mitres[k].1, true)),
            after_of(i).map(|k| (mitres[k].0, mitres[k].1, false)),
        ]
        .into_iter()
        .flatten()
        {
            let plane = Plane::through(at, Direction::new(normal, tol)?);
            let face = ogeom_algo::make_natural_face(
                model,
                SurfaceGeometry::Plane(ogeom_geom::PlaneSurface::over(
                    plane,
                    (-reach * 4.0 - width, reach * 4.0 + width),
                    (-reach * 4.0 - width, reach * 4.0 + width),
                )?),
            )?
            .shape;
            let side = if keep_ahead { normal } else { -normal };
            let half = ogeom_algo::make_half_space(model, &face, at + side * width, tol)?.shape;
            piece = ogeom_bool::common(model, &piece, &half, tol)?.shape;
        }
        // On to the next leg: along this one, then turned at the corner by
        // the least rotation between the headings.
        carried = Transform::translation(v) * carried;
        if let Some(&(corner, next)) = legs.get(i + 1) {
            let n = unit(next);
            let axis = d.cross(n);
            if axis.magnitude() > tol.angular() {
                let angle = axis.magnitude().atan2(d.dot(n));
                let rotation = Transform::rotation(
                    ogeom_math::Axis {
                        location: corner,
                        direction: Direction::new(axis, tol)?,
                    },
                    angle,
                );
                carried = rotation * carried;
            }
        }
        if let Some(walls) = walls.as_deref_mut() {
            walls.record(model, &piece, i);
        }
        joined.push(piece);
    }
    let result = evolved::fuse_with_walls(model, joined, tol, walls)?;
    Ok(result.map(|shape| {
        let mut history = History::new();
        history.generate(spine, shape.clone());
        history.generate(profile, shape.clone());
        Built::new(shape, history)
    }))
}

/// Whether a section carried round the ring of straight `legs`, turned at
/// each corner by the least rotation between the headings as
/// [`mitred_lines`] turns it, lands on itself back at the start: the turns
/// compose to no turn a section `width` across would show (both directions
/// square to the first leg come back within a confusion at its rim), or
/// every edge of `profile`, where it stands, is a whole circle centred on
/// the start in the plane square to the first leg.
fn comes_home(
    model: &Model,
    profile: &Shape,
    legs: &[(Point, Vector)],
    width: f64,
    tol: Tolerances,
) -> OgeomResult<bool> {
    use ogeom_geom::Curve;
    let unit = |v: Vector| v / v.magnitude();
    let start = legs[0].0;
    let first = unit(legs[0].1);
    // The turns alone: the legs' displacements sum to nothing round a ring.
    let mut turned = Transform::IDENTITY;
    for i in 0..legs.len() {
        let (d, next) = (unit(legs[i].1), unit(legs[(i + 1) % legs.len()].1));
        let axis = d.cross(next);
        if axis.magnitude() > tol.angular() {
            let rotation = Transform::rotation(
                ogeom_math::Axis {
                    location: Point::ORIGIN,
                    direction: Direction::new(axis, tol)?,
                },
                axis.magnitude().atan2(d.dot(next)),
            );
            turned = rotation * turned;
        }
    }
    // The turns take the first heading back to itself; what is left is a
    // turn about it, read off both directions square to it.
    let frame = Frame::about(start, Direction::new(first, tol)?);
    let allowed = tol.confusion() / width.max(tol.confusion());
    let mut home = true;
    for across in [frame.x().vector(), frame.y().vector()] {
        let back = turned.apply_vector(across);
        if across.cross(back).magnitude().atan2(across.dot(back)) > allowed {
            home = false;
        }
    }
    if home {
        return Ok(true);
    }
    let edges = ogeom_topo::explore_unique(model, profile, ShapeType::Edge)?;
    for edge in &edges {
        let Some((curve, range)) = ogeom_algo::placed_edge_curve(model, edge, tol)? else {
            return Ok(false);
        };
        let basis = match &curve {
            Curve::Trimmed(t) => t.basis().clone(),
            other => other.clone(),
        };
        let Curve::Circle(c) = basis else {
            return Ok(false);
        };
        let circle = c.circle().frame();
        let whole = (range.1 - range.0).abs() >= core::f64::consts::TAU - tol.parametric();
        if !whole
            || circle.origin().distance(start) > tol.confusion()
            || circle.z().vector().cross(first).magnitude() > tol.angular()
        {
            return Ok(false);
        }
    }
    Ok(!edges.is_empty())
}

/// The legs of a spine made only of straight edges, in order, each as its
/// start and its displacement; `None` where any edge is curved.
pub(super) fn straight_legs(
    model: &Model,
    spine: &Shape,
    tol: Tolerances,
) -> OgeomResult<Option<Vec<(Point, Vector)>>> {
    use ogeom_geom::Curve;
    let edges: Vec<Shape> = match model.kind_of(spine)? {
        ShapeType::Edge => vec![spine.clone()],
        ShapeType::Wire => model.ordered_children_of(spine)?,
        _ => return Ok(None),
    };
    let mut legs = Vec::with_capacity(edges.len());
    for edge in &edges {
        let (curve, range) = spine_curve_of(model, edge)?;
        let basis = match &curve {
            Curve::Trimmed(t) => t.basis().clone(),
            other => other.clone(),
        };
        if !matches!(basis, Curve::Line(_)) {
            return Ok(None);
        }
        let reversed = edge.orientation() == ogeom_topo::Orientation::Reversed;
        let (t0, t1) = if reversed { (range.1, range.0) } else { range };
        let (a, b) = (curve.point_at(t0, tol)?, curve.point_at(t1, tol)?);
        legs.push((a, b - a));
    }
    Ok(Some(legs))
}

/// Whether the spine turns sharply anywhere between its edges.
pub(crate) fn has_sharp_corner(model: &Model, spine: &Shape, tol: Tolerances) -> OgeomResult<bool> {
    let stations = frames::path_stations(model, spine, tol)?;
    Ok((0..stations.len() - 1).any(|i| {
        stations[i].at.distance(stations[i + 1].at) <= tol.confusion()
            && (stations[i]
                .tangent
                .cross(stations[i + 1].tangent)
                .magnitude()
                > tol.angular()
                || stations[i].tangent.dot(stations[i + 1].tangent) < 0.0)
    }))
}

/// A face down an open spine of straight legs with extended or round
/// corners: each leg the prism of its section, run on past its corners
/// for extended ones, and each round corner the section revolved about the
/// corner through its turn; the pieces fused.
pub(super) fn cornered_lines(
    model: &mut Model,
    profile: &Shape,
    spine: &Shape,
    legs: &[(Point, Vector)],
    corners: PipeCorners,
    tol: Tolerances,
) -> OgeomResult<Built> {
    if let (Some(first), Some(last)) = (legs.first(), legs.last())
        && first.0.distance(last.0 + last.1) <= tol.confusion() * 100.0
    {
        ogeom_bail!(
            Construction,
            "extended and round corners are built along an open spine"
        );
    }
    let unit = |v: Vector| v / v.magnitude();
    let Some(outer) = explore(model, profile, Filter::OfType(ShapeType::Wire))?
        .into_iter()
        .next()
    else {
        ogeom_bail!(Construction, "the profile has no loop");
    };
    let samples = sample_wire(model, &outer, 256, tol)?;
    let (carried, turns) = carried_down_lines(legs, tol)?;
    // How far each leg runs on past a corner for an extended corner: until
    // its section passes the far side of the other leg's section there.
    let reach_past = |section: &Transform, corner: Point, along: Vector, turn: f64| {
        let far = samples
            .iter()
            .map(|p| (section.apply(*p) - corner).dot(along))
            .fold(0.0_f64, f64::max);
        far / turn.sin().max(LEAST_TURN_SINE)
    };
    let mut joined: Vec<Shape> = Vec::new();
    for (i, &(_, v)) in legs.iter().enumerate() {
        let d = unit(v);
        let (mut before, mut after) = (0.0, 0.0);
        if corners == PipeCorners::Extended {
            if i > 0
                && let Some((_, angle)) = turns[i - 1]
            {
                // The previous leg's section at the corner, reaching back.
                let at_corner = Transform::translation(legs[i - 1].1) * carried[i - 1];
                before = reach_past(&at_corner, legs[i].0, -d, angle);
            }
            if let Some((_, angle)) = turns[i] {
                // The next leg's section at the corner, reaching on.
                after = reach_past(&carried[i + 1], legs[i + 1].0, d, angle);
            }
        }
        let section = realized_profile_wound(
            model,
            profile,
            &(Transform::translation(-d * before) * carried[i]),
            Some(d),
            tol,
        )?;
        let mut piece =
            ogeom_algo::make_prism(model, &section, v + d * (before + after), tol)?.shape;
        if corners == PipeCorners::Round
            && let Some((axis, angle)) = turns[i]
        {
            let end = realized_profile_wound(
                model,
                profile,
                &(Transform::translation(v) * carried[i]),
                Some(d),
                tol,
            )?;
            // The half of the section inside the turn sweeps within the two
            // legs; the half outside it turns the corner's round. It
            // touches the axis along its cut, which the revolution takes.
            let next = unit(legs[i + 1].1);
            let inward = next - d * next.dot(d);
            let outer = outside_half(model, &end, axis.location, d, -inward, tol)?;
            let bend = ogeom_algo::make_revolution(model, &outer, axis, angle, tol)?.shape;
            piece = ogeom_bool::fuse(model, &piece, &bend, tol)?.shape;
        }
        joined.push(piece);
    }
    let result = fuse_in_order(model, joined, tol)?;
    let Some(shape) = result else {
        ogeom_bail!(Construction, "the spine has no leg");
    };
    let mut history = History::new();
    history.generate(spine, shape.clone());
    history.generate(profile, shape.clone());
    Ok(Built::new(shape, history))
}

/// A leg's turn at its far corner: the corner's axis and the angle, where
/// the leg turns.
type Turn = Option<(ogeom_math::Axis, f64)>;

/// The motion carrying the profile to each straight leg's start, along the
/// legs before it and turned at each corner by the least rotation between
/// the headings, as the rotation-minimizing frame turns; and each leg's
/// turn at its far corner, about the corner's axis, where it turns.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) where
/// the spine all but doubles back at a corner.
fn carried_down_lines(
    legs: &[(Point, Vector)],
    tol: Tolerances,
) -> OgeomResult<(Vec<Transform>, Vec<Turn>)> {
    let unit = |v: Vector| v / v.magnitude();
    let mut carried: Vec<Transform> = Vec::with_capacity(legs.len());
    let mut turns: Vec<Turn> = Vec::with_capacity(legs.len());
    let mut motion = Transform::IDENTITY;
    for (i, &(_, v)) in legs.iter().enumerate() {
        carried.push(motion);
        motion = Transform::translation(v) * motion;
        let turn = match legs.get(i + 1) {
            Some(&(corner, next)) => {
                let (d, n) = (unit(v), unit(next));
                if d.dot(n) < DOUBLED_BACK {
                    ogeom_bail!(
                        Construction,
                        "the spine all but doubles back at a corner; no corner \
                         of that kind turns it"
                    );
                }
                // The turn is read off the cross product's length, not
                // the dot product's, which rounds a turn of an angle's
                // tolerance to none.
                let axis = d.cross(n);
                let sine = axis.magnitude();
                if sine > tol.angular() {
                    let about = ogeom_math::Axis {
                        location: corner,
                        direction: Direction::unit(axis / sine, tol)?,
                    };
                    let angle = sine.atan2(d.dot(n));
                    motion = Transform::rotation(about, angle) * motion;
                    Some((about, angle))
                } else {
                    None
                }
            }
            None => None,
        };
        turns.push(turn);
    }
    Ok((carried, turns))
}

/// The part of a planar section lying on the `outward` side of the line
/// through `at` square to it in the section's plane (whose normal is
/// `normal`), as a face on that plane: the section's slab kept on that
/// side by a half space, and the slab's face on the section's plane.
pub(super) fn outside_half(
    model: &mut Model,
    section: &Shape,
    at: Point,
    normal: Vector,
    outward: Vector,
    tol: Tolerances,
) -> OgeomResult<Shape> {
    let width = {
        let bounds = ogeom_algo::shape_bounds(model, section, tol)?;
        match (bounds.low(), bounds.high()) {
            (Some(a), Some(b)) => a.distance(b),
            _ => ogeom_bail!(Construction, "the section has no extent"),
        }
    };
    let n = normal / normal.magnitude();
    let slab = ogeom_algo::make_prism(model, section, n * width, tol)?.shape;
    let cut = Plane::through(at, Direction::new(outward, tol)?);
    let face = ogeom_algo::make_natural_face(
        model,
        SurfaceGeometry::Plane(ogeom_geom::PlaneSurface::over(
            cut,
            (-width * 4.0, width * 4.0),
            (-width * 4.0, width * 4.0),
        )?),
    )?
    .shape;
    let side = outward / outward.magnitude() * width;
    let half = ogeom_algo::make_half_space(model, &face, at + side, tol)?.shape;
    let kept = ogeom_bool::common(model, &slab, &half, tol)?.shape;
    for face in explore(model, &kept, Filter::OfType(ShapeType::Face))? {
        let Ok((point, facing)) = ogeom_algo::face_normal(model, &face, tol) else {
            continue;
        };
        if (point - at).dot(n).abs() <= tol.confusion() * 100.0
            && facing.cross(n).magnitude() <= tol.angular() * 10.0
        {
            // Facing along the section's own normal, as the section does.
            return Ok(if facing.dot(n) > 0.0 {
                face
            } else {
                face.reversed()
            });
        }
    }
    ogeom_bail!(
        Construction,
        "the section has no part outside the corner's axis to turn"
    )
}
