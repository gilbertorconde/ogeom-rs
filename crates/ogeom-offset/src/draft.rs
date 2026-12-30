//! Draft: turning faces about a neutral plane so a part can leave its mould.
//!
//! A drafted face is the same face on a *tilted* support. It keeps the line
//! where it crosses the neutral plane (that line does not move, which is
//! what makes the draft measurable from a datum) and turns about it by the
//! draft angle. Everything else follows: the neighbouring faces re-meet the
//! tilted plane, the vertices re-solve, and the solid comes back with the
//! same topology on new geometry.
//!
//! That last part is not this module's work. It is the offset's rebuild,
//! which puts a solid back together on moved supports. A draft hands it
//! turned surfaces instead of translated ones.

use ogeom_algo::Built;
use ogeom_core::{OgeomResult, Tolerances, ogeom_bail};
use ogeom_geom::{PlaneSurface, Surface as _, SurfaceGeometry};
use ogeom_math::{Direction, Frame, Plane, Point, Transform, Vector};
use ogeom_topo::{Model, NodeData, Shape, ShapeType, TShapeId};

use crate::shape::{rebuilt, support_fit_target};

/// Draft the named faces of a solid about a neutral plane.
///
/// Each face turns about its own intersection with `neutral` by `angle`,
/// in the sense that leans the face inwards as it goes: a positive angle
/// narrows the solid in the `pull` direction (the way the part leaves its
/// mould), and a negative one widens it. Leaning inwards tilts the face's
/// outward normal *towards* the pull, which is how the sense is picked, by
/// measurement. A face the neutral plane does not reach turns about where
/// its surface, run on beyond the face, meets the plane; a B-spline patch
/// that stops short of the plane is continued past its side facing it, as
/// the polynomial of its last span, until it crosses. A face parallel to
/// the neutral plane has no line to turn about and is refused by name, as
/// is a face the plane crosses in two runs (a region beside both would
/// turn about two hinges), a patch no side of which heads towards the
/// plane, and a face the rebuild cannot re-meet.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if a
/// named face is not a planar face of `solid`, is parallel to the neutral
/// plane, or the angle is not a usable one; plus whatever the rebuild
/// refuses.
pub fn apply_draft(
    model: &mut Model,
    solid: &Shape,
    faces: &[Shape],
    neutral: Plane,
    pull: Direction,
    angle: f64,
    tol: Tolerances,
) -> OgeomResult<Built> {
    let pulls = vec![pull; faces.len()];
    apply_draft_each(model, solid, faces, &pulls, neutral, angle, tol)
}

/// [`apply_draft`] with each face drafted along its own pull, `pulls[k]`
/// for `faces[k]`, in one rebuild.
fn apply_draft_each(
    model: &mut Model,
    solid: &Shape,
    faces: &[Shape],
    pulls: &[Direction],
    neutral: Plane,
    angle: f64,
    tol: Tolerances,
) -> OgeomResult<Built> {
    if !angle.is_finite() || angle.abs() >= core::f64::consts::FRAC_PI_2 {
        ogeom_bail!(
            Construction,
            "a draft of {angle} radians turns the face past its own plane"
        );
    }
    let (canonical, mapped, prefix) = crate::shape::canonical_input(model, solid, faces, tol)?;
    if let Some(prefix) = prefix {
        let mut out = apply_draft_each(model, &canonical, &mapped, pulls, neutral, angle, tol)?;
        out.history = prefix.then(&out.history);
        return Ok(out);
    }
    if faces.is_empty() {
        ogeom_bail!(Construction, "a draft of no faces drafts nothing");
    }
    // The solid's own face occurrences, orientation and all: a handle a
    // caller got from a canonical exploration carries no use-orientation,
    // and the draft's sense probe needs the true outward.
    let own: Vec<Shape> = {
        let mut seen: Vec<Shape> = Vec::new();
        for f in ogeom_topo::explore(model, solid, ogeom_topo::Filter::OfType(ShapeType::Face))? {
            if !seen.iter().any(|s| s.node() == f.node()) {
                seen.push(f);
            }
        }
        seen
    };

    // The turned surface for each named face, worked out before the
    // rebuild, so a face that cannot be drafted says so here rather than
    // half-way through a solid.
    let mut turned: Vec<(TShapeId, SurfaceGeometry)> = Vec::with_capacity(faces.len());
    for (face, &pull) in faces.iter().zip(pulls) {
        let Some(used) = own.iter().find(|f| f.node() == face.node()).cloned() else {
            ogeom_bail!(Construction, "a drafted face is not a face of the solid");
        };
        let face = &used;
        let Some(NodeData::Face(data)) = model.node(face).map(|n| n.data().clone()) else {
            ogeom_bail!(Construction, "expected a face");
        };
        let Some(surface) = model.geometry().surface(data.surface) else {
            ogeom_bail!(Dangling, "face refers to a surface not in this model");
        };
        // Which sign turns the raw surface normal outward, read from the
        // material itself rather than from an orientation flag a handle may
        // or may not carry: a step along the raw normal that lands inside
        // the solid means the raw normal points inward.
        let sign = outward_sign(model, solid, face, surface, tol)?;
        let sign_of = |_: &Shape| sign;
        // A wall of revolution drafts about its neutral *circle*: the same
        // axis, the radius at the neutral plane held, the slant turned.
        let axial = |frame: Frame| -> bool {
            (frame.z().vector().dot(neutral.normal().vector()).abs() - 1.0).abs()
                <= tol.angular().max(1e-9)
        };
        match surface {
            SurfaceGeometry::Cylinder(c) if axial(c.cylinder().frame()) => {
                let cylinder = c.cylinder();
                let (_, (v0, v1)) = surface.domain();
                turned.push((
                    face.node(),
                    revolved_draft(
                        cylinder.frame(),
                        cylinder.radius(),
                        0.0,
                        (v0, v1),
                        sign_of(face),
                        neutral,
                        pull,
                        angle,
                        tol,
                    )?,
                ));
                continue;
            }
            SurfaceGeometry::Cone(co) if axial(co.cone().frame()) => {
                let cone = co.cone();
                let (_, (v0, v1)) = surface.domain();
                turned.push((
                    face.node(),
                    revolved_draft(
                        cone.frame(),
                        cone.reference_radius(),
                        cone.half_angle(),
                        (v0, v1),
                        sign_of(face),
                        neutral,
                        pull,
                        angle,
                        tol,
                    )?,
                ));
                continue;
            }
            SurfaceGeometry::Extrusion(e) => {
                turned.push((
                    face.node(),
                    extruded_draft(
                        e,
                        surface.domain(),
                        sign_of(face),
                        neutral,
                        pull,
                        angle,
                        tol,
                    )?,
                ));
                continue;
            }
            SurfaceGeometry::Plane(_) => {}
            // Everything else (a raw fitted patch, a wall of revolution
            // about an oblique neutral) is drafted the way a mould-maker
            // drafts: along the pull, tilted by the angle, through the
            // line where the face crosses the neutral plane.
            _ => {
                turned.push((
                    face.node(),
                    general_draft(model, face, surface, sign, neutral, pull, angle, tol)?,
                ));
                continue;
            }
        }
        let SurfaceGeometry::Plane(p) = surface else {
            unreachable!("the match above let only planes through");
        };
        let plane = p.plane();
        let ((u0, u1), (v0, v1)) = surface.domain();
        // The plane's raw normal is its du x dv; the measured sign turns it
        // outward.
        let outward = plane.normal().vector() * sign;

        // The hinge: the line where this face crosses the neutral plane.
        let along = plane.normal().vector().cross(neutral.normal().vector());
        let magnitude = along.magnitude();
        if magnitude <= tol.angular() {
            ogeom_bail!(
                Construction,
                "a face parallel to the neutral plane has no line to turn \
                 about"
            );
        }
        let along = along / magnitude;
        let hinge = meet(plane, neutral, along, tol)?;

        // Which way to turn: probed at the angle's *magnitude*, so the
        // sense names the inward lean (outward normal furthest towards the
        // pull, the solid narrowing as it leaves), and the angle's sign
        // stays the caller's: positive drafts inward, negative outward.
        let axis = ogeom_math::Axis::new(hinge, Direction::new(along, tol)?);
        let mut candidates = Vec::with_capacity(2);
        for sense in [1.0, -1.0] {
            let turn = Transform::rotation(axis, angle.abs() * sense);
            candidates.push((sense, turn.apply_vector(outward).dot(pull.vector())));
        }
        let leaning = candidates
            .iter()
            .copied()
            .max_by(|a, b| a.1.partial_cmp(&b.1).unwrap_or(core::cmp::Ordering::Equal))
            .map_or(1.0, |(sense, _)| sense);
        let turn = Transform::rotation(axis, angle * leaning);
        let moved_normal = Direction::new(turn.apply_vector(plane.normal().vector()), tol)?;
        let tilted = Plane::new(Frame::new(
            hinge,
            moved_normal,
            Direction::new(along, tol)?,
            tol,
        )?);
        // The old window turned with the face, read in the tilted plane's
        // own chart: its origin is the hinge and its `u` runs along it, so
        // the old window's numbers name another stretch of it.
        let ((u0, u1), (v0, v1)) = if [u0, u1, v0, v1].iter().all(|x| x.is_finite()) {
            let (mut lo, mut hi) = (
                (f64::INFINITY, f64::INFINITY),
                (f64::NEG_INFINITY, f64::NEG_INFINITY),
            );
            for (u, v) in [(u0, v0), (u1, v0), (u1, v1), (u0, v1)] {
                let corner = tilted
                    .frame()
                    .to_local(turn.apply(surface.point_at(u, v, tol)?));
                lo = (lo.0.min(corner.x), lo.1.min(corner.y));
                hi = (hi.0.max(corner.x), hi.1.max(corner.y));
            }
            ((lo.0, hi.0), (lo.1, hi.1))
        } else {
            ((u0, u1), (v0, v1))
        };
        // The window grows with the turn: a tilted plane reaches further
        // across the same solid than the one it replaces.
        let grow = (u1 - u0)
            .abs()
            .max((v1 - v0).abs())
            .mul_add(0.5, millimetre(tol))
            * angle.abs().tan()
            + tol.confusion();
        turned.push((
            face.node(),
            PlaneSurface::over(tilted, (u0 - grow, u1 + grow), (v0 - grow, v1 + grow))?.into(),
        ));
    }

    let drafted = rebuilt(
        model,
        solid,
        &|_| 0.0,
        &|face| {
            turned
                .iter()
                .find(|(node, _)| *node == face.node())
                .map(|(_, surface)| surface.clone())
        },
        tol,
    );
    match drafted {
        Ok(built) => Ok(built),
        Err(error) => {
            // A face left undrafted beside a drafted face it meets tangent
            // no longer meets it on the edge they shared; say that, rather
            // than how the rebuild then failed.
            let chain = ogeom_fillet::tangent_faces(
                model,
                solid,
                faces,
                ogeom_fillet::TANGENT_CHAIN_ANGLE,
                tol,
            )?;
            let left = chain
                .iter()
                .filter(|f| !faces.iter().any(|g| g.node() == f.node()))
                .count();
            if left > 0 {
                ogeom_bail!(
                    Construction,
                    "{left} face(s) meeting a drafted face tangent are not drafted with it; \
                     draft the whole tangent chain (apply_draft_with propagates the selection)"
                );
            }
            Err(error)
        }
    }
}

/// How [`apply_draft_with`] reads its selection.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub struct DraftOptions {
    /// Carry the selection along edges where faces meet tangent
    /// ([`ogeom_fillet::tangent_faces`] within
    /// [`ogeom_fillet::TANGENT_CHAIN_ANGLE`]), so the rounds between
    /// drafted walls turn with them. Faces square to the pull are never
    /// taken on, since a draft has no line to turn them about.
    pub tangent_propagation: bool,
}

impl Default for DraftOptions {
    /// Tangent propagation on.
    fn default() -> Self {
        Self {
            tangent_propagation: true,
        }
    }
}

impl DraftOptions {
    /// These options with tangent propagation set to `on`.
    #[must_use]
    pub const fn with_tangent_propagation(self, on: bool) -> Self {
        Self {
            tangent_propagation: on,
        }
    }
}

/// [`apply_draft`] under `options`: with tangent propagation (the default),
/// every face reached from `faces` across tangent edges is drafted too,
/// but for planar faces square to the pull, which stop the propagation.
///
/// # Errors
///
/// As [`apply_draft`], over the propagated selection.
#[allow(
    clippy::too_many_arguments,
    reason = "apply_draft's arguments and its options"
)]
pub fn apply_draft_with(
    model: &mut Model,
    solid: &Shape,
    faces: &[Shape],
    neutral: Plane,
    pull: Direction,
    angle: f64,
    options: DraftOptions,
    tol: Tolerances,
) -> OgeomResult<Built> {
    if !options.tangent_propagation {
        return apply_draft(model, solid, faces, neutral, pull, angle, tol);
    }
    let square = |face: &Shape| -> bool {
        let Some(NodeData::Face(data)) = model.node(face).map(|n| n.data()) else {
            return false;
        };
        matches!(
            model.geometry().surface(data.surface),
            Some(SurfaceGeometry::Plane(p))
                if p.plane().normal().vector().cross(pull.vector()).magnitude() <= tol.angular()
        )
    };
    let chosen = ogeom_fillet::tangent_faces_with(
        model,
        solid,
        faces,
        ogeom_fillet::TANGENT_CHAIN_ANGLE,
        &|f| !square(f),
        tol,
    )?;
    apply_draft(model, solid, &chosen, neutral, pull, angle, tol)
}

/// Draft the named faces away from a parting line, on both sides of it.
///
/// Where the box round a named face reaches past the neutral plane on
/// both sides, the solid is split along the plane first (its halves either side, joined again), so every face
/// the plane crosses, named or not, comes back in two along it; an
/// unnamed one keeps its surface. Each piece of a named face, and each
/// named face lying wholly to one side of the plane,
/// then takes its side from a point inside it and turns about where it
/// meets the plane by `angle` as [`apply_draft`]
/// turns it: those on the side `pull` points to with `pull`, the rest
/// with the opposite pull. A positive angle narrows the solid away from
/// the parting line both ways, as a part leaving a mould that parts there
/// must; the line itself stays put, a ridge round the drafted faces.
///
/// The history takes each named face to its drafted pieces.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if
/// no face is named, a named face lies in the neutral plane (it has no
/// side to draft away from), or a piece has no point inside it off the
/// plane to read its side by; plus whatever the booleans splitting the
/// solid or [`apply_draft`] refuse.
pub fn apply_parting_draft(
    model: &mut Model,
    solid: &Shape,
    faces: &[Shape],
    neutral: Plane,
    pull: Direction,
    angle: f64,
    tol: Tolerances,
) -> OgeomResult<Built> {
    if faces.is_empty() {
        ogeom_bail!(Construction, "a draft of no faces drafts nothing");
    }
    let up = pull.vector();
    let origin = neutral.frame().origin();
    // How far a face reaches along the pull either side of the plane, read
    // from the corners of a box holding it, less the tolerances the box is
    // grown by: never less than the face's own reach, so a crossing is
    // never missed, and a face the box overstates is split only where the
    // plane really cuts the solid.
    let reach = |model: &Model, face: &Shape| -> OgeomResult<(f64, f64)> {
        let bounds = ogeom_algo::shape_bounds(model, face, tol)?;
        let (Some(lo), Some(hi)) = (bounds.low(), bounds.high()) else {
            ogeom_bail!(Construction, "a drafted face has no extent");
        };
        let (mut low, mut high) = (f64::INFINITY, f64::NEG_INFINITY);
        for x in [lo.x, hi.x] {
            for y in [lo.y, hi.y] {
                for z in [lo.z, hi.z] {
                    let h = (Point::new(x, y, z) - origin).dot(up);
                    low = low.min(h);
                    high = high.max(h);
                }
            }
        }
        let mut grown = 0.0_f64;
        for kind in [ShapeType::Vertex, ShapeType::Edge] {
            for s in ogeom_topo::explore_unique(model, face, kind)? {
                if let Some(t) = model.tolerance_of(&s)? {
                    grown = grown.max(t.get());
                }
            }
        }
        // A corner of the box sits at most `grown` off the face along each
        // axis, so at most `grown` times root 3 off it along the pull.
        let grown = grown * 3.0_f64.sqrt();
        Ok((low + grown, high - grown))
    };
    let slack = tol.confusion();
    let mut crossed = false;
    for face in faces {
        let (low, high) = reach(model, face)?;
        crossed |= low < -slack && high > slack;
    }
    // Split the solid along the plane where it may cross a named face: its
    // halves either side, joined again, every face the plane cuts then in
    // two along it.
    let mut current = solid.clone();
    let mut steps: Vec<ogeom_algo::History> = Vec::new();
    let mut groups: Vec<Vec<Shape>> = faces.iter().map(|f| vec![f.clone()]).collect();
    if crossed {
        let ground = ogeom_algo::make_natural_face(model, PlaneSurface::new(neutral).into())?.shape;
        // The point naming each half's side only has to stand off the
        // plane: the side is read where the plane comes nearest it, and
        // the plane is unbounded.
        let off = 1.0 / tol.scale();
        let mut halves = Vec::with_capacity(2);
        let mut history = ogeom_algo::History::new();
        for way in [1.0, -1.0] {
            let space =
                ogeom_algo::make_half_space(model, &ground, origin + up * (way * off), tol)?.shape;
            let half = ogeom_bool::common(model, solid, &space, tol)?;
            halves.push(half.shape);
            history = history.joined(half.history);
        }
        // A box overstating a face can name a crossing where the plane
        // misses the solid: one half is then empty and nothing is split.
        let mut missed = false;
        for half in &halves {
            missed |= ogeom_topo::explore_unique(model, half, ShapeType::Solid)?.is_empty();
        }
        if !missed {
            let joined = ogeom_bool::fuse(model, &halves[0], &halves[1], tol)?;
            let history = history.then(&joined.history);
            current = joined.shape;
            for group in &mut groups {
                let mut pieces: Vec<Shape> = Vec::new();
                for f in group.iter() {
                    for image in history.trace(f) {
                        if !pieces.iter().any(|p| p.node() == image.node()) {
                            pieces.push(image.clone());
                        }
                    }
                }
                *group = pieces;
            }
            steps.push(history);
        }
    }
    // Each piece's side, read from points of its own: after the split no
    // piece crosses the plane, so any of them off it names the side.
    let (mut above, mut below): (Vec<Shape>, Vec<Shape>) = (Vec::new(), Vec::new());
    for piece in groups.iter().flatten() {
        if let Some(SurfaceGeometry::Plane(p)) = crate::past::surface_of(model, piece) {
            let plane = p.plane();
            let square = plane.normal().vector().cross(up).magnitude() <= tol.angular();
            if square && (plane.frame().origin() - origin).dot(up).abs() <= slack {
                ogeom_bail!(
                    Construction,
                    "a face lying in the neutral plane has no side to draft away from"
                );
            }
        }
        let Some((low, high)) = heights(model, piece, origin, up, tol)? else {
            ogeom_bail!(
                Construction,
                "a drafted face has no point of its own to read its side by"
            );
        };
        if low < -slack && high > slack {
            ogeom_bail!(
                Construction,
                "a piece of a face split along the neutral plane still crosses it; \
                 there is no one side to draft it away from"
            );
        }
        let h = if high > -low { high } else { low };
        if h > slack {
            above.push(piece.clone());
        } else if h < -slack {
            below.push(piece.clone());
        } else {
            ogeom_bail!(
                Construction,
                "a piece of a drafted face lies along the neutral plane; \
                 there is no one side to draft it away from"
            );
        }
    }
    let mut pulls = vec![pull; above.len()];
    pulls.resize(above.len() + below.len(), -pull);
    above.extend(below);
    let drafted = apply_draft_each(model, &current, &above, &pulls, neutral, angle, tol)?;
    current = drafted.shape;
    steps.push(drafted.history);
    Ok(Built::new(current, ogeom_algo::History::chain(&steps)))
}

/// One millimetre in model units: the margin a drafted window grows by
/// past what its turn reaches.
fn millimetre(tol: Tolerances) -> f64 {
    1.0 / tol.scale()
}

/// The turned support for a drafted wall of revolution: a cone about the
/// same axis, holding the radius at the neutral plane and leaning the slant
/// by the draft, in the sense that tips the outward normal towards the pull.
#[allow(clippy::too_many_arguments, reason = "one construction, all its data")]
fn revolved_draft(
    frame: Frame,
    reference_radius: f64,
    half_angle: f64,
    window: (f64, f64),
    sign: f64,
    neutral: Plane,
    pull: Direction,
    angle: f64,
    tol: Tolerances,
) -> OgeomResult<SurfaceGeometry> {
    use ogeom_geom::ConeSurface;

    let axis_dir = frame.z().vector();
    let along = axis_dir.dot(neutral.normal().vector());
    if (along.abs() - 1.0).abs() > tol.angular().max(1e-9) {
        ogeom_bail!(
            Construction,
            "a wall of revolution drafts about a neutral plane square to \
             its axis; the oblique neutral needs the general machinery (see \
             docs/CAPABILITIES.md, offset.draft)"
        );
    }
    // The neutral circle: where the axis meets the plane, and the radius
    // the wall holds there.
    let height = -neutral.signed_distance_to(frame.origin()) * along.signum();
    let neutral_point = frame.origin() + axis_dir * height;
    let neutral_radius = half_angle.tan().mul_add(height, reference_radius);
    if neutral_radius <= tol.confusion() {
        ogeom_bail!(
            Construction,
            "the wall has no radius left at the neutral plane to hold"
        );
    }
    let hinge_frame = Frame::new(neutral_point, frame.z(), frame.x(), tol)?;

    // Which way to lean, by measurement: of the two candidate slants, keep
    // the one whose outward normal (probed a little above the neutral
    // circle) ends up leaning furthest towards the pull.
    let mut best: Option<(f64, f64)> = None;
    for sense in [1.0_f64, -1.0] {
        // Probed at the magnitude: the sense names the inward lean, and the
        // caller's sign then picks inward or outward through it.
        let probe = half_angle + angle.abs() * sense;
        let candidate = half_angle + angle * sense;
        if probe.abs() <= tol.angular()
            || probe.abs() >= core::f64::consts::FRAC_PI_2 - tol.angular()
            || candidate.abs() <= tol.angular()
            || candidate.abs() >= core::f64::consts::FRAC_PI_2 - tol.angular()
        {
            continue;
        }
        let cone = ogeom_math::Cone::new(hinge_frame, neutral_radius, probe, tol)?;
        let surface: SurfaceGeometry = ConeSurface::new(cone, (-1.0, 1.0))?.into();
        let (du, dv) = surface.d1_at(0.0, 1.0, tol)?;
        let n = du.cross(dv);
        let outward = n / n.magnitude() * sign;
        let lean = outward.dot(pull.vector());
        if best.as_ref().is_none_or(|(_, held)| lean > *held) {
            best = Some((candidate, lean));
        }
    }
    let Some((leaned, _)) = best else {
        ogeom_bail!(
            Construction,
            "a draft of {angle} radians flattens the wall or swallows it"
        );
    };
    let cone = ogeom_math::Cone::new(hinge_frame, neutral_radius, leaned, tol)?;

    // The old window, re-expressed against the neutral origin and grown a
    // little; refused when the slant runs out of radius inside it.
    let shift = height;
    let grow = (window.1 - window.0).abs().mul_add(0.1, millimetre(tol));
    let (w0, w1) = (window.0 - shift - grow, window.1 - shift + grow);
    let apex_height = -neutral_radius / leaned.tan();
    if apex_height > w0 && apex_height < w1 {
        ogeom_bail!(
            Construction,
            "the draft swallows the drafted face's own apex"
        );
    }
    Ok(ConeSurface::new(cone, (w0, w1))?.into())
}

/// The turned support for a drafted extruded wall: every ruling rotated
/// about the hinge curve's own tangent by the draft, the result re-fitted.
///
/// The hinge is where the wall crosses the neutral plane (one closed-form
/// height per profile parameter), and it does not move, exactly as a planar
/// draft's hinge line does not. Each ruling turns about the hinge's local
/// tangent in the sense that leans the outward normal towards the pull,
/// probed at the profile's midpoint the way the planar draft probes its
/// candidates. The turned rulings are sampled on a grid and fitted; a draft
/// whose rulings cross inside the drafted window (a concave profile turned
/// far enough to fold) is refused by name before anything is fitted.
#[allow(clippy::too_many_arguments, reason = "one construction, all its data")]
fn extruded_draft(
    extrusion: &ogeom_geom::ExtrusionSurface,
    window: ((f64, f64), (f64, f64)),
    sign: f64,
    neutral: Plane,
    pull: Direction,
    angle: f64,
    tol: Tolerances,
) -> OgeomResult<SurfaceGeometry> {
    use ogeom_geom::Curve3d as _;
    let ((u0, u1), (v0, v1)) = window;
    let d = extrusion.direction().vector();
    let n = neutral.normal().vector();
    let den = n.dot(d);
    if den.abs() <= tol.angular() {
        ogeom_bail!(
            Construction,
            "the neutral plane runs along the wall's rulings; there is no \
             hinge to turn about"
        );
    }
    let curve = extrusion.curve();
    let o = neutral.origin().to_vector();
    // Where the ruling through C(u) crosses the neutral plane, and which way
    // the hinge runs there.
    let height_at = |c: Point| n.dot(o - c.to_vector()) / den;
    let hinge_tangent = |cd: Vector| cd - d * (n.dot(cd) / den);

    // The sense, probed at the profile's midpoint exactly as the planar
    // draft probes its two candidates: the turn whose outward normal leans
    // furthest towards the pull is the inward one, and the caller's sign
    // picks inward or outward through it.
    let um = f64::midpoint(u0, u1);
    let cm = curve.point_at(um, tol)?;
    let cdm = curve.d1_at(um, tol)?;
    let hinge_m = cm + d * height_at(cm);
    let tangent_m = Direction::new(hinge_tangent(cdm), tol)?;
    let outward = {
        let nw = cdm.cross(d);
        nw / nw.magnitude() * sign
    };
    let axis_m = ogeom_math::Axis::new(hinge_m, tangent_m);
    let mut leaning = 1.0;
    let mut best = f64::NEG_INFINITY;
    for sense in [1.0_f64, -1.0] {
        let turn = Transform::rotation(axis_m, angle.abs() * sense);
        let lean = turn.apply_vector(outward).dot(pull.vector());
        if lean > best {
            best = lean;
            leaning = sense;
        }
    }
    let theta = angle * leaning;

    // One ruling per profile parameter: the hinge point, the hinge
    // tangent, and the extrusion direction turned about it.
    let ruling_at = |u: f64| -> OgeomResult<(Point, Vector, f64)> {
        let c = curve.point_at(u, tol)?;
        let cd = curve.d1_at(u, tol)?;
        let h = height_at(c);
        let hinge = c + d * h;
        let tangent = Direction::new(hinge_tangent(cd), tol)?;
        let turn = Transform::rotation(ogeom_math::Axis::new(hinge, tangent), theta);
        Ok((hinge, turn.apply_vector(d), h))
    };
    const ALONG: usize = 65;
    #[allow(clippy::cast_precision_loss)]
    let along_u = |x: f64| u0 + (u1 - u0) * x / ((ALONG - 1) as f64);
    let mut base: Vec<(Point, Vector)> = Vec::with_capacity(ALONG);
    let (mut s_lo, mut s_hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for i in 0..ALONG {
        #[allow(clippy::cast_precision_loss)]
        let (hinge, ruling, h) = ruling_at(along_u(i as f64))?;
        base.push((hinge, ruling));
        s_lo = s_lo.min(v0 - h);
        s_hi = s_hi.max(v1 - h);
    }
    // The window grows with the turn, as the planar draft's does. Along the
    // profile the curve itself ends, so the growth is a tangent-line
    // continuation at each end: the wall must still reach the neighbours it
    // re-meets, and the continuation exists only to be trimmed away there.
    // The profile's reach is measured in space: its parameter is no length.
    let reach = base
        .iter()
        .map(|(hinge, _)| hinge.distance(base[0].0))
        .fold(0.0, f64::max);
    let grow = reach.max((v1 - v0).abs()).mul_add(0.5, millimetre(tol)) * angle.abs().tan()
        + tol.confusion();
    let (s_lo, s_hi) = (s_lo - grow, s_hi + grow);
    // Quadratic continuation, so the fitted wall keeps its end curvature
    // across the join instead of kinking straight: `k` station spacings
    // past the end, from the end's last three stations.
    struct Continuation {
        hinge: Point,
        d1: Vector,
        d2: Vector,
        ruling: Vector,
        r1: Vector,
        steps: usize,
    }
    let continuation = |front: bool| -> Continuation {
        let (i0, i1, i2) = if front {
            (0, 1, 2)
        } else {
            (ALONG - 1, ALONG - 2, ALONG - 3)
        };
        let d1 = base[i0].0 - base[i1].0;
        let d2 = (base[i0].0 - base[i1].0) - (base[i1].0 - base[i2].0);
        // Far enough past the end that a neighbour standing across the
        // wall at a slant still finds wall where the turned rulings have
        // carried it sideways, as far as they lean at the window's far
        // heights.
        let step = d1.magnitude().max(tol.confusion());
        let ruling = base[i0].1;
        let lean = (ruling - d * ruling.dot(d)).magnitude() * s_lo.abs().max(s_hi.abs());
        let steps = ((grow + lean) / step).ceil().max(2.0);
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let steps = (steps as usize).min(16);
        Continuation {
            hinge: base[i0].0,
            d1,
            d2,
            ruling: base[i0].1,
            r1: base[i0].1 - base[i1].1,
            steps,
        }
    };
    let (front, back) = (continuation(true), continuation(false));
    let continued = |c: &Continuation, k: f64| -> (Point, Vector) {
        (
            c.hinge + c.d1 * k + c.d2 * (k * (k + 1.0) / 2.0),
            c.ruling + c.r1 * k,
        )
    };
    // The wall's stations by index `x` along it: the front continuation,
    // the profile's stations, the back continuation; between the
    // profile's stations the profile itself, and between the
    // continuation's its formula.
    #[allow(clippy::cast_precision_loss)]
    let (first, last) = (front.steps as f64, (front.steps + ALONG - 1) as f64);
    let station = |x: f64| -> OgeomResult<(Point, Vector)> {
        if x < first {
            return Ok(continued(&front, first - x));
        }
        if x > last {
            return Ok(continued(&back, x - last));
        }
        let (hinge, ruling, _) = ruling_at(along_u(x - first))?;
        Ok((hinge, ruling))
    };
    let along_total = front.steps + ALONG + back.steps;
    let stations: Vec<(Point, Vector)> = (0..along_total)
        .map(|i| {
            #[allow(clippy::cast_precision_loss)]
            let x = i as f64;
            match i.checked_sub(front.steps) {
                Some(j) if j < ALONG => Ok(base[j]),
                _ => station(x),
            }
        })
        .collect::<OgeomResult<_>>()?;

    // A fold is two rulings crossing inside the window: walking the wall at
    // either extreme height must still advance the way the hinge advances.
    for edge in [s_lo, s_hi] {
        for pair in stations.windows(2) {
            let ((h0, r0), (h1, r1)) = (pair[0], pair[1]);
            let step = (h1 + r1 * edge) - (h0 + r0 * edge);
            if step.dot(h1 - h0) <= 0.0 {
                ogeom_bail!(
                    Construction,
                    "the draft folds the wall onto itself inside the drafted \
                     window; refused; see docs/CAPABILITIES.md, offset.draft"
                );
            }
        }
    }

    // Rulings are straight, so a handful of rows fits them exactly; the
    // profile direction carries the shape, and is fitted to the turned
    // rulings at the stations and between them, the stations refined
    // where the wall misses.
    const ACROSS: usize = 9;
    // The chart runs over [0, 1] both ways: `u` across the window from its
    // top down, `v` along the wall by station index, which keeps the
    // extrusion's own sense (`du x dv` the same way round). The straight
    // rulings take `u`, where a measure of the face integrates along it.
    #[allow(clippy::cast_precision_loss)]
    let span = (along_total - 1) as f64;
    let xs: Vec<f64> = (0..along_total)
        .map(|i| {
            #[allow(clippy::cast_precision_loss)]
            let x = i as f64 / span;
            x
        })
        .collect();
    let ss: Vec<f64> = (0..ACROSS)
        .map(|j| {
            #[allow(clippy::cast_precision_loss)]
            let s = j as f64 / ((ACROSS - 1) as f64);
            s
        })
        .collect();
    let fit_target = support_fit_target(tol);
    let fitted = ogeom_geom::fit::fit_surface_sampled(
        |s, x| {
            let x = x * span;
            #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
            let i = x.round() as usize;
            #[allow(clippy::cast_precision_loss)]
            let (hinge, ruling) = if (i as f64 - x).abs() <= 1e-12 * span && i < along_total {
                stations[i]
            } else {
                station(x)?
            };
            Ok(hinge + ruling * (s_hi - (s_hi - s_lo) * s))
        },
        &ogeom_geom::fit::Sampling {
            us: ss,
            vs: xs,
            between: (false, true),
            closed_v: false,
            most: 4096,
        },
        3,
        fit_target,
        tol,
    )?;
    if !fitted.met {
        ogeom_bail!(
            NotDone,
            "the drafted wall's fit reached {} against a target of {fit_target}",
            fitted.error
        );
    }
    Ok(fitted.curve.into())
}

/// How many stations a general draft's hinge is sampled at, all round.
const HINGE_STATIONS: usize = 256;

/// `surface` with its window run on to where it meets `neutral`, where it
/// runs on at all: a drum's or a cone's rulings are straight lines in `v`,
/// each meeting the plane at one closed-form `v`, and the window grows to
/// hold them all (by a tenth of its span either way, so the crossing stands
/// clear of its rows), short of a cone's apex. Anything else is its stored
/// window; a B-spline patch that misses the plane there is continued later
/// (see [`patch_reaching`]).
fn reaching(
    surface: &SurfaceGeometry,
    neutral: Plane,
    tol: Tolerances,
) -> OgeomResult<SurfaceGeometry> {
    let ((ua, ub), (va, vb)) = surface.domain();
    let apex = match surface {
        SurfaceGeometry::Cylinder(_) => None,
        SurfaceGeometry::Cone(c) => {
            let cone = c.cone();
            Some(-cone.reference_radius() / cone.half_angle().tan())
        }
        _ => return Ok(surface.clone()),
    };
    let n = neutral.normal().vector();
    let o = neutral.origin().to_vector();
    let (mut lo, mut hi) = (va, vb);
    for k in 0..HINGE_STATIONS {
        #[allow(clippy::cast_precision_loss)]
        let u = (ub - ua).mul_add(k as f64 / HINGE_STATIONS as f64, ua);
        let foot = surface.point_at(u, 0.0, tol)?;
        let ruling = surface.point_at(u, 1.0, tol)? - foot;
        let along = n.dot(ruling);
        if along.abs() <= tol.angular() {
            continue;
        }
        let v = n.dot(o - foot.to_vector()) / along;
        (lo, hi) = (lo.min(v), hi.max(v));
    }
    let margin = (hi - lo) * 0.1;
    let (lo, hi) = (lo - margin, hi + margin);
    // A cone runs on only to its apex: past it is the other nappe.
    if let Some(apex) = apex
        && ((va >= apex && lo < apex) || (vb <= apex && hi > apex))
    {
        return Ok(surface.clone());
    }
    Ok(match surface {
        SurfaceGeometry::Cylinder(c) => {
            ogeom_geom::CylinderSurface::new(c.cylinder(), (lo, hi))?.into()
        }
        SurfaceGeometry::Cone(c) => ogeom_geom::ConeSurface::new(c.cone(), (lo, hi))?.into(),
        _ => surface.clone(),
    })
}

/// How many stations a side of a patch is read at when continuing it.
const SIDE_STATIONS: usize = 17;

/// How far, in multiples of the patch's own size, a patch is continued to
/// reach the neutral plane: beyond it the hinge would hang on how the
/// polynomial strays, not on the face.
const RUN_LIMIT: f64 = 10.0;

/// `patch`, which misses `neutral` everywhere on its window, continued past
/// one of its sides to cross the plane, as
/// [`ogeom_geom::BSplineSurface::extended`] continues it at the patch's own
/// degree across that side (the polynomial of its last span: a ruled or
/// polynomial patch continues as itself).
///
/// The side continued is the one, of those the patch heads towards the
/// plane across at every station (a closed direction has no side), that
/// needs the least continuation: the farthest a station stands from the
/// plane over the rate the patch closes on it there, per unit run across
/// the side. It is continued that far and half as far again, doubling
/// while its far side has not wholly passed the plane, up to
/// [`RUN_LIMIT`] times the patch's size.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction), by
/// name, where no side heads towards the plane, where reaching it would
/// take more than [`RUN_LIMIT`] times the patch's size (a side nearly
/// parallel to it), and where the continuation, before it reaches the
/// plane, pinches (its rows close to a point, as a cone at its apex),
/// turns over (its normal reverses), folds back (it runs back across its
/// own side) or cannot be evaluated (a rational patch's weights pass
/// through naught).
fn patch_reaching(
    patch: &ogeom_geom::BSplineSurface,
    neutral: Plane,
    tol: Tolerances,
) -> OgeomResult<SurfaceGeometry> {
    let ((ua, ub), (va, vb)) = patch.domain();
    let distance = |p: Point| neutral.signed_distance_to(p);
    let n = neutral.normal().vector();
    #[allow(clippy::cast_precision_loss)]
    let at = |k: usize| k as f64 / SIDE_STATIONS as f64;
    // The patch's size: the diagonal of a grid of its points.
    let mut bounds = ogeom_math::Aabb::EMPTY;
    for i in 0..=SIDE_STATIONS {
        for j in 0..=SIDE_STATIONS {
            let p = patch.point_at(ua + (ub - ua) * at(i), va + (vb - va) * at(j), tol)?;
            bounds = bounds.with_point(p);
        }
    }
    let size = match (bounds.low(), bounds.high()) {
        (Some(lo), Some(hi)) => (hi - lo).magnitude(),
        _ => 0.0,
    };
    let start = distance(patch.point_at(ua, va, tol)?).signum();
    // A side's station `f` along it, at the across parameter `c`.
    let station =
        |along_u: bool, c: f64, f: f64, ((ua, ub), (va, vb)): ((f64, f64), (f64, f64))| {
            if along_u {
                (c, va + (vb - va) * f)
            } else {
                (ua + (ub - ua) * f, c)
            }
        };
    // For each side, `(along_u, at_end)`: the run across it in space that
    // brings every station to the plane, if the patch heads towards the
    // plane at every station.
    let mut best: Option<((bool, bool), f64)> = None;
    for (along_u, at_end) in [(true, false), (true, true), (false, false), (false, true)] {
        let closed = if along_u {
            patch.is_closed_u(tol)
        } else {
            patch.is_closed_v(tol)
        };
        if closed {
            continue;
        }
        let c = match (along_u, at_end) {
            (true, false) => ua,
            (true, true) => ub,
            (false, false) => va,
            (false, true) => vb,
        };
        let mut need: f64 = 0.0;
        let mut heading = true;
        for k in 0..=SIDE_STATIONS {
            let (u, v) = station(along_u, c, at(k), patch.domain());
            let d = distance(patch.point_at(u, v, tol)?);
            let (du, dv) = patch.d1_at(u, v, tol)?;
            let across = if along_u { du } else { dv };
            let out = if at_end { across } else { -across };
            let speed = out.magnitude();
            if speed <= tol.confusion() {
                heading = false;
                break;
            }
            // The rate the distance falls per unit run outwards.
            let closing = -d.signum() * n.dot(out) / speed;
            if closing <= tol.angular() {
                heading = false;
                break;
            }
            need = need.max(d.abs() / closing);
        }
        if heading && best.is_none_or(|(_, b)| need < b) {
            best = Some(((along_u, at_end), need));
        }
    }
    let Some(((along_u, at_end), need)) = best else {
        ogeom_bail!(
            Construction,
            "no side of the drafted patch heads towards the neutral plane; \
             it has no continuation to a hinge"
        );
    };
    let limit = RUN_LIMIT * size;
    if need > limit {
        ogeom_bail!(
            Construction,
            "the drafted patch runs nearly parallel to the neutral plane: its \
             continuation would run {need} to reach it, more than {RUN_LIMIT} \
             times the patch's size"
        );
    }
    let degree = if along_u {
        patch.u_knots().degree()
    } else {
        patch.v_knots().degree()
    };
    let side = match (along_u, at_end) {
        (true, false) => ua,
        (true, true) => ub,
        (false, false) => va,
        (false, true) => vb,
    };
    let mut length = need * 1.5 + tol.confusion();
    let longer = loop {
        let longer = patch.extended(along_u, at_end, length, degree, tol)?;
        let ((la, lb), (ma, mb)) = longer.domain();
        let far = match (along_u, at_end) {
            (true, false) => la,
            (true, true) => lb,
            (false, false) => ma,
            (false, true) => mb,
        };
        let mut past = true;
        for k in 0..=SIDE_STATIONS {
            let (u, v) = station(along_u, far, at(k), longer.domain());
            let p = longer.point_at(u, v, tol)?;
            past &= distance(p) * start < 0.0;
        }
        if past {
            break longer;
        }
        if length >= limit {
            ogeom_bail!(
                Construction,
                "the drafted patch's continuation never reaches the neutral \
                 plane within {RUN_LIMIT} times the patch's size"
            );
        }
        length = (length * 2.0).min(limit);
    };
    check_continuation(&longer, (along_u, at_end), side, neutral, start, tol)?;
    Ok(longer.into())
}

/// Refuse a continuation of a patch past its side at `side` that, before
/// it reaches `neutral` (whose side the patch stands on is `start`), cannot
/// be evaluated, pinches, turns over or folds back: read at stations along
/// the side and steps across the continuation, each against the side's
/// own normal, run along it and run across it.
///
/// A pinch need not fall on a step: every interval walked, from the side
/// itself on, is cleared by a bound on how fast the run along the side can
/// shrink, bounded from the homogeneous control net of the rows walked
/// ([`turn_bound`]), or halved until it is cleared or the pinch found, so
/// rows that close on a point and open again anywhere short of the plane
/// are refused.
/// The weights are checked exactly: over the stretch walked, up to the
/// farthest crossing, every control weight whose span reaches into it
/// must be positive, which keeps the weight positive throughout (a weight
/// through naught would read as the plane crossed).
fn check_continuation(
    longer: &ogeom_geom::BSplineSurface,
    (along_u, at_end): (bool, bool),
    side: f64,
    neutral: Plane,
    start: f64,
    tol: Tolerances,
) -> OgeomResult<()> {
    const STEPS: usize = 64;
    let ((la, lb), (ma, mb)) = longer.domain();
    let far = match (along_u, at_end) {
        (true, false) => la,
        (true, true) => lb,
        (false, false) => ma,
        (false, true) => mb,
    };
    let refuse = |what: &str| -> OgeomResult<()> {
        ogeom_bail!(
            Construction,
            "the drafted patch's continuation {what} before it reaches the \
             neutral plane; there is no hinge to turn about"
        )
    };
    let step_at = |j: usize| {
        #[allow(clippy::cast_precision_loss)]
        let f = j as f64 / STEPS as f64;
        side + (far - side) * f
    };
    let station = |k: usize| {
        #[allow(clippy::cast_precision_loss)]
        let f = k as f64 / SIDE_STATIONS as f64;
        if along_u {
            ma + (mb - ma) * f
        } else {
            la + (lb - la) * f
        }
    };
    // The point, normal, run along the side and run across it at `c`
    // across the side, on the station `along`.
    let read = |along: f64,
                c: f64|
     -> Option<(
        Point,
        ogeom_math::Vector,
        ogeom_math::Vector,
        ogeom_math::Vector,
    )> {
        let (u, v) = if along_u { (c, along) } else { (along, c) };
        let p = longer.point_at(u, v, tol).ok()?;
        let (du, dv) = longer.d1_at(u, v, tol).ok()?;
        let normal = longer.normal_at(u, v, tol).ok()?.vector();
        let finite = [p.x, p.y, p.z].iter().all(|x| x.is_finite());
        finite.then_some(if along_u {
            (p, normal, dv, du)
        } else {
            (p, normal, du, dv)
        })
    };
    // The walk: each station's run lengths at the steps up to where it
    // crosses the plane, and how far across the walk went over all.
    let mut walks: Vec<(f64, f64, Vec<f64>)> = Vec::with_capacity(SIDE_STATIONS + 1);
    let mut reached = side;
    for k in 0..=SIDE_STATIONS {
        let along = station(k);
        let Some((_, normal0, run0, across0)) = read(along, side) else {
            return refuse("cannot be evaluated");
        };
        let pinch = run0.magnitude() * 1e-3;
        let mut runs = vec![run0.magnitude()];
        for j in 1..=STEPS {
            let Some((p, normal, run, across)) = read(along, step_at(j)) else {
                return refuse("cannot be evaluated (a weight passes through naught)");
            };
            runs.push(run.magnitude());
            if run.magnitude() <= pinch {
                return refuse("pinches to a point");
            }
            if normal.dot(normal0) <= 0.0 {
                return refuse("turns over");
            }
            if across.dot(across0) <= 0.0 {
                return refuse("folds back");
            }
            if neutral.signed_distance_to(p) * start <= 0.0 {
                break;
            }
        }
        let last = step_at(runs.len() - 1);
        reached = if far > side {
            reached.max(last)
        } else {
            reached.min(last)
        };
        walks.push((along, pinch, runs));
    }
    let Some(bound) = turn_bound(longer, along_u, (side, reached)) else {
        return refuse("cannot be evaluated (a weight passes through naught)");
    };
    // Between the steps: every interval walked, the side's own included,
    // cleared of a pinch by how fast the run can shrink.
    for (along, pinch, runs) in &walks {
        let run_length =
            |c: f64| read(*along, c).map_or(f64::INFINITY, |(_, _, run, _)| run.magnitude());
        let floor = pinch.max(tol.confusion());
        for j in 0..runs.len() - 1 {
            match clear_of_pinch(
                (step_at(j), runs[j]),
                (step_at(j + 1), runs[j + 1]),
                bound,
                floor,
                &run_length,
            ) {
                Some(true) => {}
                Some(false) => return refuse("pinches to a point"),
                None => return refuse("cannot be bounded clear of a pinch"),
            }
        }
    }
    Ok(())
}

/// Whether the run's length `run` stays above `floor` over `[a, b]`,
/// given its values at the ends and `bound`, a bound on how fast it
/// changes: it can fall no lower than
/// `(run(a) + run(b) - bound (b - a)) / 2` between them. Where that does
/// not clear the floor the interval is halved, down to a millionth of
/// it; an interval still not cleared holds a pinch (`Some(false)`). After
/// [`PINCH_READINGS`] readings without a verdict the bound is too loose
/// to decide, and the answer is `None`.
fn clear_of_pinch(
    (a, ra): (f64, f64),
    (b, rb): (f64, f64),
    bound: f64,
    floor: f64,
    run: &impl Fn(f64) -> f64,
) -> Option<bool> {
    let mut pending = vec![(a, ra, b, rb)];
    let least_width = (b - a).abs() * 1e-6;
    let mut readings = 0;
    while let Some((a, ra, b, rb)) = pending.pop() {
        if ra <= floor || rb <= floor {
            return Some(false);
        }
        let width = (b - a).abs();
        if 0.5 * (ra + rb - bound * width) > floor {
            continue;
        }
        if width <= least_width {
            return Some(false);
        }
        readings += 1;
        if readings > PINCH_READINGS {
            return None;
        }
        let m = 0.5 * (a + b);
        let rm = run(m);
        pending.push((a, ra, m, rm));
        pending.push((m, rm, b, rb));
    }
    Some(true)
}

/// How many readings one step of the walk may take to clear itself of a
/// pinch before the continuation is refused as undecided.
const PINCH_READINGS: usize = 4096;

/// A bound on the patch's mixed second derivative over the stretch
/// `(from, to)` of its across parameter (its `u` where `along_u`, else
/// its `v`), every along parameter included, read from the homogeneous
/// control net of the rows whose basis reaches into the stretch; `None`
/// where a weight among them is not positive.
///
/// The patch is `S = A / w`, `A` the weighted points and `w` the weight,
/// each a spline whose derivatives' control points are the net's
/// differences, so each derivative is bounded by its largest such
/// difference. With every weight of those rows positive, `w` is at least
/// their least and `S` lies in the hull of their points, and from
/// `A = w S` (all about the rows' centroid `c`, `A` being `w (S - c)`):
/// `|S_u| <= (|A_u| + |w_u| |S|) / w`, the same across, and
/// `|S_uv| <= (|A_uv| + |w_uv| |S| + |w_u| |S_v| + |w_v| |S_u|) / w`.
fn turn_bound(
    patch: &ogeom_geom::BSplineSurface,
    along_u: bool,
    (from, to): (f64, f64),
) -> Option<f64> {
    let (lo, hi) = (from.min(to), from.max(to));
    let grid = patch.grid();
    let (us, vs) = (patch.u_knots(), patch.v_knots());
    let (p, q) = (us.degree(), vs.degree());
    let (ku, kv) = (us.knots(), vs.knots());
    let (n, m) = (grid.u_count(), grid.v_count());
    // The rows across whose basis reaches into the stretch.
    let (kc, dc) = if along_u { (ku, p) } else { (kv, q) };
    let reaches = |j: usize| kc[j] <= hi && kc[j + dc + 1] >= lo;
    let kept = |i: usize, j: usize| reaches(if along_u { i } else { j });
    let mut least_weight = f64::INFINITY;
    let mut sum = ogeom_math::Vector::new(0.0, 0.0, 0.0);
    let mut count = 0.0;
    for i in 0..n {
        for j in 0..m {
            if !kept(i, j) {
                continue;
            }
            let w = grid.get(i, j)?;
            if w.weight <= 0.0 {
                return None;
            }
            least_weight = least_weight.min(w.weight);
            sum += w.point() - Point::ORIGIN;
            count += 1.0;
        }
    }
    if !least_weight.is_finite() {
        return Some(0.0);
    }
    // Measured from the rows' centroid, so the bound does not grow with
    // the patch's distance from the origin: `A - w c = w (S - c)`.
    let centre = sum / count;
    let mut farthest: f64 = 0.0;
    for i in 0..n {
        for j in 0..m {
            if kept(i, j) {
                let w = grid.get(i, j)?;
                farthest = farthest.max((w.point() - Point::ORIGIN - centre).magnitude());
            }
        }
    }
    // A homogeneous control point split into its weighted point, about
    // the centroid, and its weight.
    let h = |i: usize, j: usize| -> Option<(ogeom_math::Vector, f64)> {
        let w = grid.get(i, j)?;
        Some((w.scaled - Point::ORIGIN - centre * w.weight, w.weight))
    };
    #[allow(clippy::cast_precision_loss)]
    let (pf, qf) = (p as f64, q as f64);
    // Largest first differences along u and v, and mixed, of A and w.
    let (mut a_u, mut w_u, mut a_v, mut w_v, mut a_uv, mut w_uv) =
        (0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64);
    for i in 0..n {
        for j in 0..m {
            if i + 1 < n && p > 0 && kept(i, j) && kept(i + 1, j) {
                let du = ku[i + p + 1] - ku[i + 1];
                if du > 0.0 {
                    let ((a1, w1), (a0, w0)) = (h(i + 1, j)?, h(i, j)?);
                    a_u = a_u.max(pf * (a1 - a0).magnitude() / du);
                    w_u = w_u.max(pf * (w1 - w0).abs() / du);
                }
            }
            if j + 1 < m && q > 0 && kept(i, j) && kept(i, j + 1) {
                let dv = kv[j + q + 1] - kv[j + 1];
                if dv > 0.0 {
                    let ((a1, w1), (a0, w0)) = (h(i, j + 1)?, h(i, j)?);
                    a_v = a_v.max(qf * (a1 - a0).magnitude() / dv);
                    w_v = w_v.max(qf * (w1 - w0).abs() / dv);
                }
            }
            if i + 1 < n
                && j + 1 < m
                && p > 0
                && q > 0
                && kept(i, j)
                && kept(i + 1, j + 1)
                && kept(i + 1, j)
                && kept(i, j + 1)
            {
                let du = ku[i + p + 1] - ku[i + 1];
                let dv = kv[j + q + 1] - kv[j + 1];
                if du > 0.0 && dv > 0.0 {
                    let (a11, w11) = h(i + 1, j + 1)?;
                    let (a10, w10) = h(i + 1, j)?;
                    let (a01, w01) = h(i, j + 1)?;
                    let (a00, w00) = h(i, j)?;
                    let scale = pf * qf / (du * dv);
                    a_uv = a_uv.max(scale * ((a11 - a10) - (a01 - a00)).magnitude());
                    w_uv = w_uv.max(scale * ((w11 - w10) - (w01 - w00)).abs());
                }
            }
        }
    }
    let s_u = (a_u + w_u * farthest) / least_weight;
    let s_v = (a_v + w_v * farthest) / least_weight;
    Some((a_uv + w_uv * farthest + w_u * s_v + w_v * s_u) / least_weight)
}

/// The segments a plane cuts from a face's mesh, one per triangle it
/// crosses, each end in the face's chart and in space. A vertex the plane
/// passes through (the hinge running along a rim, as a draft about a base
/// does) is a crossing in itself, not a sign to read; read as one, rounding
/// gives every rim triangle a hair of a segment pointing anywhere. `on` is
/// how near the plane a point counts as on it.
fn crossing_segments(
    mesh: &ogeom_topo::Triangulation,
    neutral: Plane,
    on: f64,
) -> Vec<[((f64, f64), Point); 2]> {
    let side: Vec<f64> = mesh
        .positions
        .iter()
        .map(|p| neutral.signed_distance_to(*p))
        .collect();
    let mut segments: Vec<[((f64, f64), Point); 2]> = Vec::new();
    for (n, t) in mesh.triangles.iter().enumerate() {
        let Some(uv) = mesh.triangle_parameters(n) else {
            continue;
        };
        let mut ends: Vec<((f64, f64), Point)> = Vec::with_capacity(2);
        for (k, &corner) in t.iter().enumerate() {
            let i = corner as usize;
            if side[i].abs() <= on {
                ends.push((uv[k], mesh.positions[i]));
            }
        }
        for k in 0..3 {
            let (i, j) = (t[k] as usize, t[(k + 1) % 3] as usize);
            let (a, b) = (side[i], side[j]);
            if a.abs() <= on || b.abs() <= on || (a < 0.0) == (b < 0.0) {
                continue;
            }
            let f = a / (a - b);
            let (pa, pb) = (uv[k], uv[(k + 1) % 3]);
            let (qa, qb) = (mesh.positions[i], mesh.positions[j]);
            ends.push((
                (pa.0 + (pb.0 - pa.0) * f, pa.1 + (pb.1 - pa.1) * f),
                qa + (qb - qa) * f,
            ));
        }
        ends.dedup_by(|a, b| a.1.distance(b.1) <= on);
        if ends.len() == 2 && ends[0].1.distance(ends[1].1) > on {
            segments.push([ends[0], ends[1]]);
        }
    }
    segments
}

/// The turned support for any face: the ruled surface through the face's
/// crossing with the neutral plane, its rulings the pull direction turned
/// about the crossing's tangent by the draft: what a mould-maker means by
/// a draft, and what the planar and revolved paths are the closed forms
/// of. The crossing is read off the face's own mesh and corrected onto the
/// surface, so it lies inside the face whatever the surface's chart does;
/// a face the plane misses is read off its surface beyond it instead (see
/// [`reaching`]), as the closed forms read their extensions.
#[allow(clippy::too_many_arguments, reason = "one construction, all its data")]
fn general_draft(
    model: &Model,
    face: &Shape,
    surface: &SurfaceGeometry,
    sign: f64,
    neutral: Plane,
    pull: Direction,
    angle: f64,
    tol: Tolerances,
) -> OgeomResult<SurfaceGeometry> {
    let n = neutral.normal().vector();
    let mesh = ogeom_mesh::triangulate_face(
        model,
        face,
        ogeom_mesh::Deflection {
            chord: millimetre(tol) * 0.05,
            angular: 0.2,
            ..ogeom_mesh::Deflection::default()
        },
        tol,
    )?;
    let extent = {
        let b = mesh
            .positions
            .iter()
            .fold(ogeom_math::Aabb::EMPTY, |acc, p| acc.with_point(*p));
        match (b.low(), b.high()) {
            (Some(lo), Some(hi)) => (hi - lo).magnitude(),
            _ => ogeom_bail!(Construction, "the drafted face has no extent"),
        }
    };
    if extent <= tol.confusion() {
        ogeom_bail!(Construction, "the drafted face has no extent");
    }

    // The crossing, one segment per triangle the plane cuts, in the chart
    // with its ends in space. A face the plane misses is drafted about the
    // plane's crossing with its surface beyond it, as a planar face turns
    // about the line its plane's extension meets the neutral one in: the
    // same surface, meshed whole on a face of its own.
    let on = tol.confusion() * 10.0;
    let mut segments = crossing_segments(&mesh, neutral, on);
    let beyond = segments.is_empty();
    // The surface the hinge is read on: the face's own, or where the face
    // misses the plane, the same surface run on to meet it.
    let reached;
    let continued;
    let mut surface: &SurfaceGeometry = if beyond {
        reached = reaching(surface, neutral, tol)?;
        &reached
    } else {
        surface
    };
    let crossing_whole = |surface: &SurfaceGeometry| -> OgeomResult<Vec<_>> {
        let mut scratch = Model::new();
        let whole = ogeom_algo::make_natural_face(&mut scratch, surface.clone())?.shape;
        let whole_mesh = ogeom_mesh::triangulate_face(
            &scratch,
            &whole,
            ogeom_mesh::Deflection {
                chord: millimetre(tol) * 0.05,
                angular: 0.2,
                ..ogeom_mesh::Deflection::default()
            },
            tol,
        )?;
        Ok(crossing_segments(&whole_mesh, neutral, on))
    };
    if beyond {
        segments = crossing_whole(surface)?;
        // A patch whose whole window misses the plane is continued to it.
        if segments.is_empty()
            && let SurfaceGeometry::BSpline(patch) = surface
        {
            continued = patch_reaching(patch, neutral, tol)?;
            surface = &continued;
            segments = crossing_whole(surface)?;
        }
    }
    if segments.is_empty() {
        ogeom_bail!(
            Construction,
            "the neutral plane meets neither the drafted face nor its surface; \
             there is no hinge to turn about"
        );
    }
    // Chained end to end into one run, closed or open, by where the ends
    // are in space; across a seam the chart says two things and space one.
    // Two runs is a face the plane crosses twice, which has no one hinge.
    // A rim's segments come once per triangle on either side of it, so a
    // segment already covered by the chain is dropped rather than chained.
    let same = |a: Point, b: Point| a.distance(b) <= on;
    let mut chain: Vec<((f64, f64), Point)> = vec![segments[0][0], segments[0][1]];
    let mut used = vec![false; segments.len()];
    used[0] = true;
    loop {
        let mut grew = false;
        for (k, seg) in segments.iter().enumerate() {
            if used[k] {
                continue;
            }
            // The ends as they stand now: a pass grows the chain segment by
            // segment, and the one closing it may come after the segments
            // that brought its ends to the head and tail.
            let tail = chain[chain.len() - 1].1;
            let head = chain[0].1;
            // The segment that joins the tail back to the head closes the
            // run; it is kept, and the run is closed by it.
            if (same(seg[0].1, tail) && same(seg[1].1, head))
                || (same(seg[1].1, tail) && same(seg[0].1, head))
            {
                chain.push(chain[0]);
                used[k] = true;
                grew = true;
                break;
            }
            let covered = |p: Point| chain.iter().any(|c| same(c.1, p));
            if covered(seg[0].1) && covered(seg[1].1) {
                used[k] = true;
                continue;
            }
            if same(seg[0].1, tail) {
                chain.push(seg[1]);
            } else if same(seg[1].1, tail) {
                chain.push(seg[0]);
            } else if same(seg[0].1, head) {
                chain.insert(0, seg[1]);
            } else if same(seg[1].1, head) {
                chain.insert(0, seg[0]);
            } else {
                continue;
            }
            used[k] = true;
            grew = true;
        }
        if !grew {
            break;
        }
    }
    if used.iter().any(|u| !u) {
        // Each run would hinge the part of the face beside it, and a part
        // lying beside two runs would turn about both: the face would split
        // where the two turned supports meet, which a draft (the same faces
        // on turned supports) does not do.
        let what = if beyond {
            "the drafted face's surface"
        } else {
            "the drafted face"
        };
        ogeom_bail!(
            Construction,
            "the neutral plane crosses {what} more than once; there is no one \
             hinge to turn about"
        );
    }
    let closed = chain.len() > 3 && same(chain[0].1, chain[chain.len() - 1].1);
    if closed {
        chain.pop();
    }
    if chain.len() < 2 {
        ogeom_bail!(
            Construction,
            "the neutral plane touches the drafted face at a point; there is \
             no hinge to turn about"
        );
    }
    let chain: Vec<(f64, f64)> = chain.into_iter().map(|c| c.0).collect();

    // The mesh's stations are a chord apart; a cubic fitted through them
    // sits a fraction of that chord off the true hinge. Resampled between
    // them in the chart (across a periodic seam by the short way), and
    // corrected onto the surface below, the stations are as dense as the
    // fit's target wants.
    let ((ua, ub), (va, vb)) = surface.domain();
    // Closed counts as periodic here: a fitted tube closes on itself
    // without repeating, and a chain crossing its join must still take
    // the short way round.
    let period = (
        (surface.is_periodic_u() || surface.is_closed_u(tol)).then_some(ub - ua),
        (surface.is_periodic_v() || surface.is_closed_v(tol)).then_some(vb - va),
    );
    let short = |a: f64, b: f64, period: Option<f64>| -> f64 {
        let d = b - a;
        match period {
            Some(p) if d.abs() > p * 0.5 => d - p * d.signum(),
            _ => d,
        }
    };
    let chain: Vec<(f64, f64)> = {
        // A closed hinge starts where it crosses the chart's own seam
        // column, so the drafted support's seam stands where the old one
        // did and the rebuild finds it there.
        let chain: Vec<(f64, f64)> = if closed {
            // The station exactly on the column: where the chain's segments
            // cross `u = ua`, interpolated there; the nearest chain point
            // otherwise.
            let n = chain.len();
            let mut exact: Option<(usize, (f64, f64))> = None;
            for i in 0..n {
                let (a, b) = (chain[i], chain[(i + 1) % n]);
                // `b` is read as a step on from `a`: read on its own, the
                // short way from the column flips sign half a period round
                // as well, where the chain does not cross the column.
                let da = short(ua, a.0, period.0);
                let db = da + short(a.0, b.0, period.0);
                if da == 0.0 {
                    exact = Some((i, a));
                    break;
                }
                if (da < 0.0) != (db < 0.0) && (da - db).abs() > 0.0 {
                    let f = da / (da - db);
                    let dv = short(a.1, b.1, period.1);
                    exact = Some((i + 1, (ua, a.1 + dv * f)));
                    break;
                }
            }
            let (start, inserted) = exact.unwrap_or_else(|| {
                let mut best = (0usize, f64::INFINITY);
                for (i, c) in chain.iter().enumerate() {
                    let d = short(ua, c.0, period.0).abs();
                    if d < best.1 {
                        best = (i, d);
                    }
                }
                (best.0, chain[best.0])
            });
            let mut rotated: Vec<(f64, f64)> = Vec::with_capacity(n + 1);
            rotated.push(inserted);
            for k in 0..n {
                let c = chain[(start + k) % n];
                if rotated.len() == 1 && c == inserted {
                    continue;
                }
                rotated.push(c);
            }
            rotated
        } else {
            chain
        };
        // Evenly by arc length, so the fit's parameter is the hinge's own
        // length: the mesh's segments run from a hair to a chord, and a
        // cubic through stations that uneven wanders between them.
        let pairs = if closed { chain.len() } else { chain.len() - 1 };
        let mut lengths = Vec::with_capacity(pairs);
        let mut total = 0.0;
        for i in 0..pairs {
            let (a, b) = (chain[i], chain[(i + 1) % chain.len()]);
            let step = surface
                .point_at(a.0, a.1, tol)?
                .distance(surface.point_at(b.0, b.1, tol)?);
            lengths.push(step);
            total += step;
        }
        let count = if closed {
            HINGE_STATIONS
        } else {
            HINGE_STATIONS + 1
        };
        let mut dense = Vec::with_capacity(count);
        let (mut pair, mut walked) = (0usize, 0.0_f64);
        for k in 0..count {
            #[allow(clippy::cast_precision_loss)]
            let target = total * k as f64 / HINGE_STATIONS as f64;
            while pair + 1 < pairs && walked + lengths[pair] < target {
                walked += lengths[pair];
                pair += 1;
            }
            let (a, b) = (chain[pair], chain[(pair + 1) % chain.len()]);
            let (du, dv) = (short(a.0, b.0, period.0), short(a.1, b.1, period.1));
            let f = if lengths[pair] > 0.0 {
                ((target - walked) / lengths[pair]).clamp(0.0, 1.0)
            } else {
                0.0
            };
            dense.push((a.0 + du * f, a.1 + dv * f));
        }
        dense
    };

    // Each station corrected onto the surface's crossing with the plane
    // (the mesh's chord is not the surface), and read for its tangent and
    // outward normal.
    // A chart position corrected onto the crossing (along `v` alone where
    // `pinned`), with the point there, the crossing's direction (either
    // way along it) and the outward normal.
    let on_hinge = |(mut u, mut v): (f64, f64),
                    pinned: bool|
     -> OgeomResult<((f64, f64), Point, Vector, Vector)> {
        for _ in 0..8 {
            let p = surface.point_at(u, v, tol)?;
            let f = neutral.signed_distance_to(p);
            if f.abs() <= tol.confusion() * 1e-2 {
                break;
            }
            let (du, dv) = surface.d1_at(u, v, tol)?;
            let g = (if pinned { 0.0 } else { n.dot(du) }, n.dot(dv));
            let g2 = g.0 * g.0 + g.1 * g.1;
            if g2 <= 0.0 {
                break;
            }
            u -= f * g.0 / g2;
            v -= f * g.1 / g2;
        }
        let p = surface.point_at(u, v, tol)?;
        let (du, dv) = surface.d1_at(u, v, tol)?;
        let raw = du.cross(dv);
        if ogeom_geom::tangents_collapse(du, dv, tol) {
            ogeom_bail!(Construction, "the drafted face has no normal on its hinge");
        }
        let outward = raw / raw.magnitude() * sign;
        // Along the crossing: square to both normals.
        let t = outward.cross(n);
        if t.magnitude() <= tol.angular() {
            ogeom_bail!(
                Construction,
                "the neutral plane is tangent to the drafted face; there is no \
                 hinge to turn about"
            );
        }
        Ok(((u, v), p, t / t.magnitude(), outward))
    };
    let mut feet: Vec<(f64, f64)> = Vec::with_capacity(chain.len());
    let mut hinges: Vec<Point> = Vec::with_capacity(chain.len());
    let mut tangents: Vec<Vector> = Vec::with_capacity(chain.len());
    let mut outwards: Vec<Vector> = Vec::with_capacity(chain.len());
    for (k, &at) in chain.iter().enumerate() {
        // The first station of a closed hinge is the seam column's, and
        // stays on it.
        let (foot, p, mut t, outward) = on_hinge(at, closed && k == 0)?;
        // Run the way the chain runs.
        let next = chain[(k + 1) % chain.len()];
        let prev = chain[(k + chain.len() - 1) % chain.len()];
        let ahead =
            surface.point_at(next.0, next.1, tol)? - surface.point_at(prev.0, prev.1, tol)?;
        if t.dot(ahead) < 0.0 {
            t = -t;
        }
        feet.push(foot);
        hinges.push(p);
        tangents.push(t);
        outwards.push(outward);
    }

    // The sense, probed at the middle station as the other paths probe:
    // the turn whose outward normal leans furthest towards the pull is the
    // inward one, and the caller's sign picks inward or outward through it.
    let m = hinges.len() / 2;
    let axis_m = ogeom_math::Axis::new(hinges[m], Direction::new(tangents[m], tol)?);
    let mut leaning = 1.0;
    let mut best = f64::NEG_INFINITY;
    for sense in [1.0_f64, -1.0] {
        let turn = Transform::rotation(axis_m, angle.abs() * sense);
        let lean = turn.apply_vector(outwards[m]).dot(pull.vector());
        if lean > best {
            best = lean;
            leaning = sense;
        }
    }
    let theta = angle * leaning;

    // One ruling per station: the pull turned about the hinge's tangent.
    let mut rulings: Vec<Vector> = Vec::with_capacity(hinges.len());
    for (hinge, tangent) in hinges.iter().zip(&tangents) {
        let turn = Transform::rotation(
            ogeom_math::Axis::new(*hinge, Direction::new(*tangent, tol)?),
            theta,
        );
        rulings.push(turn.apply_vector(pull.vector()));
    }
    // How far the face reaches along the pull either side of its hinge,
    // grown with the turn so the wall still reaches the neighbours it
    // re-meets.
    // Measured from every hinge station, not the middle one: an oblique
    // hinge rises and falls along the pull, and a ruling from its low end
    // must still reach the face's top.
    let (mut s_lo, mut s_hi) = (f64::INFINITY, f64::NEG_INFINITY);
    let (mut h_lo, mut h_hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for h in &hinges {
        let s = h.to_vector().dot(pull.vector());
        h_lo = h_lo.min(s);
        h_hi = h_hi.max(s);
    }
    for p in &mesh.positions {
        let s = p.to_vector().dot(pull.vector());
        s_lo = s_lo.min(s - h_hi);
        s_hi = s_hi.max(s - h_lo);
    }
    let grow = extent.mul_add(0.5, millimetre(tol)) * angle.abs().tan() + tol.confusion();
    let (s_lo, s_hi) = (s_lo - grow, s_hi + grow);
    // How many stations continue an open hinge before its first.
    let mut lead = 0;
    if !closed {
        // An open hinge is continued straight past both ends, for the
        // same reason.
        let extend = |hinges: &mut Vec<Point>, rulings: &mut Vec<Vector>, front: bool| -> usize {
            let (i0, i1) = if front {
                (0, 1)
            } else {
                (hinges.len() - 1, hinges.len() - 2)
            };
            let d1 = hinges[i0] - hinges[i1];
            let steps = (grow / d1.magnitude().max(tol.confusion())).ceil().max(2.0);
            #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
            let steps = (steps as usize).min(16);
            for k in 1..=steps {
                #[allow(clippy::cast_precision_loss)]
                let station = (hinges[i0] + d1 * k as f64, rulings[i0]);
                if front {
                    hinges.insert(0, station.0);
                    rulings.insert(0, station.1);
                } else {
                    hinges.push(station.0);
                    rulings.push(station.1);
                }
            }
            steps
        };
        lead = extend(&mut hinges, &mut rulings, true);
        extend(&mut hinges, &mut rulings, false);
    } else {
        hinges.push(hinges[0]);
        rulings.push(rulings[0]);
    }
    for edge in [s_lo, s_hi] {
        for i in 0..hinges.len() - 1 {
            let step = (hinges[i + 1] + rulings[i + 1] * edge) - (hinges[i] + rulings[i] * edge);
            if step.dot(hinges[i + 1] - hinges[i]) <= 0.0 {
                ogeom_bail!(
                    Construction,
                    "the draft folds the wall onto itself inside the drafted \
                     window; refused; see docs/CAPABILITIES.md, offset.draft"
                );
            }
        }
    }
    // The ruled surface itself, exactly: the wall's two border rows, at the
    // window's two heights along the rulings, fitted as cubics on one knot
    // vector at the *same* parameters and checked between the stations,
    // and the surface linear between them: degree one along the ruling, so
    // a straight line is a straight line, and every point of the window
    // stands between two rows each within the target. A grid fit through
    // rows at several heights parameterizes each row by its own chord and
    // averages, and rows that converge along their rulings disagree by
    // enough for a cubic across them to wander.
    // Chord-length parameters, not centripetal: the stations are as evenly
    // spaced as the mesh's segments let them be, and centripetal
    // parameters kink wherever the spacing changes, which a cubic then
    // cannot follow. By chord the parameter is the arc length whatever
    // the spacing.
    let params: Vec<f64> = {
        let mut out = Vec::with_capacity(hinges.len());
        let mut total = 0.0;
        out.push(0.0);
        for pair in hinges.windows(2) {
            total += pair[0].distance(pair[1]);
            out.push(total);
        }
        if total > 0.0 {
            for t in &mut out {
                *t /= total;
            }
        }
        if let Some(last) = out.last_mut() {
            *last = 1.0;
        }
        out
    };
    // The hinge and its ruling anywhere along it: a station's own, and
    // between two stations the crossing found again from the chart between
    // their feet, its ruling turned there as at a station; along an open
    // hinge's straight continuation, the line and its end's ruling.
    let stations = feet.len();
    let wrap = |x: f64, lo: f64, period: Option<f64>| -> f64 {
        period.map_or(x, |p| lo + (x - lo).rem_euclid(p))
    };
    let exact_at = |at: f64| -> OgeomResult<(Point, Vector)> {
        let i = params
            .partition_point(|p| *p <= at)
            .saturating_sub(1)
            .min(params.len() - 2);
        let f = (at - params[i]) / (params[i + 1] - params[i]);
        if f <= 0.0 {
            return Ok((hinges[i], rulings[i]));
        }
        let (k0, k1) = (i.wrapping_sub(lead), (i + 1).wrapping_sub(lead));
        if k0 >= stations || k1 > stations || (!closed && k1 == stations) {
            return Ok((hinges[i] + (hinges[i + 1] - hinges[i]) * f, rulings[i]));
        }
        let (a, b) = (feet[k0], feet[k1 % stations]);
        let (mut u, mut v) = (
            wrap(a.0 + short(a.0, b.0, period.0) * f, ua, period.0),
            wrap(a.1 + short(a.1, b.1, period.1) * f, va, period.1),
        );
        // On the plane, and as far along the chord between the two
        // stations as the parameter is between theirs: a correction onto
        // the plane alone would slide along the hinge as it went, and the
        // hinge's pace would kink at every station.
        let (from, chord) = (hinges[i], hinges[i + 1] - hinges[i]);
        for _ in 0..8 {
            let q = surface.point_at(u, v, tol)?;
            let g = (
                neutral.signed_distance_to(q),
                (q - from).dot(chord) - f * chord.dot(chord),
            );
            if g.0.abs() <= tol.confusion() * 1e-2
                && g.1.abs() <= tol.confusion() * 1e-2 * chord.magnitude()
            {
                break;
            }
            let (du, dv) = surface.d1_at(u, v, tol)?;
            let (a11, a12, a21, a22) = (n.dot(du), n.dot(dv), chord.dot(du), chord.dot(dv));
            let det = a11 * a22 - a12 * a21;
            if det.abs() <= f64::MIN_POSITIVE {
                break;
            }
            u = wrap(u - (g.0 * a22 - a12 * g.1) / det, ua, period.0);
            v = wrap(v - (a11 * g.1 - a21 * g.0) / det, va, period.1);
        }
        let (_, p, t, _) = on_hinge((u, v), false)?;
        let t = if t.dot(tangents[k0]) < 0.0 { -t } else { t };
        let turn = Transform::rotation(ogeom_math::Axis::new(p, Direction::new(t, tol)?), theta);
        Ok((p, turn.apply_vector(pull.vector())))
    };
    // A closed hinge leaves its first station and comes back to it on the
    // two sides of the face's seam, where a face closed only to its
    // position turns its normal, and its rulings with it. The wall closes
    // on one ruling there, the mean of the two sides, and turns smoothly
    // from it to each side's own over a thirty-second of the way round
    // either side: a turn within one station would ask the fit for a knot
    // at every sample there. Each side continued past the seam on its
    // tangent plane meets the other near the mean ruling (on it, to first
    // order, where the hinge's tangent is square to the pull), so the
    // blend keeps the wall on the drafted surface; it is each side's last
    // ruling the wall leaves, by up to half the turn times the reach.
    const SEAM_BLEND: f64 = 1.0 / 32.0;
    let seam = if closed {
        let leave = exact_at(params[1] * 1e-9)?.1;
        let back = exact_at(1.0 - (1.0 - params[params.len() - 2]) * 1e-9)?.1;
        let mean = leave + back;
        Some((leave, back, mean / mean.magnitude()))
    } else {
        None
    };
    let ruled_at = |at: f64| -> OgeomResult<(Point, Vector)> {
        let Some((leave, back, mean)) = seam else {
            return exact_at(at);
        };
        if at <= 0.0 || at >= 1.0 {
            return Ok((hinges[0], mean));
        }
        let (p, r) = exact_at(at)?;
        // The share of the turn left: one at the seam, none past the blend,
        // flat at both ends.
        let left = |x: f64| {
            let x = x.clamp(0.0, 1.0);
            1.0 - x * x * 2.0f64.mul_add(-x, 3.0)
        };
        let r = if at < SEAM_BLEND {
            r + (mean - leave) * left(at / SEAM_BLEND)
        } else if at > 1.0 - SEAM_BLEND {
            r + (mean - back) * left((1.0 - at) / SEAM_BLEND)
        } else {
            return Ok((p, r));
        };
        Ok((p, r / r.magnitude()))
    };
    // Both rows on one knot vector, refined where either strays between
    // the samples: a surface fit through the two rows, which is linear
    // across them.
    let fit_target = support_fit_target(tol);
    let rows = ogeom_geom::fit::fit_surface_sampled(
        |at, side| {
            let (h, r) = ruled_at(at)?;
            Ok(h + r * if side < 0.5 { s_lo } else { s_hi })
        },
        &ogeom_geom::fit::Sampling {
            us: params.clone(),
            vs: vec![0.0, 1.0],
            between: (true, false),
            closed_v: false,
            most: 1024,
        },
        3,
        fit_target,
        tol,
    )?;
    if !rows.met {
        ogeom_bail!(
            NotDone,
            "the drafted wall's border rows reached {} against a target of {fit_target}",
            rows.error
        );
    }
    let fitted = rows.curve;
    let (k, l) = (fitted.grid().u_count(), fitted.grid().v_count());
    if l != 2 || fitted.v_knots().degree() != 1 {
        ogeom_bail!(
            Construction,
            "the drafted wall's border rows did not fit as a ruled surface"
        );
    }
    let corners: Vec<Point> = fitted.grid().points().iter().map(|w| w.point()).collect();
    let (lc, hc): (Vec<Point>, Vec<Point>) =
        (0..k).map(|i| (corners[i * 2], corners[i * 2 + 1])).unzip();
    // The face keeps its orientation flag, so the new surface's own normal
    // must turn the way the old one's did; whether it does depends on which
    // way the hinge chained. Measured at the hinge's middle, where the two
    // surfaces meet, and the rulings run from the far end back if not.
    let mid = {
        let (ud, _) = fitted.domain();
        f64::midpoint(ud.0, ud.1)
    };
    let (low_mid, high_mid) = (
        fitted.point_at(mid, 0.0, tol)?,
        fitted.point_at(mid, 1.0, tol)?,
    );
    let hinge_mid = low_mid + (high_mid - low_mid) * (-s_lo / (s_hi - s_lo));
    let across = fitted.d1_at(mid, 0.0, tol)?.0;
    let old_normal = {
        let foot = ogeom_algo::project_on_surface(surface, hinge_mid, 16, tol)?;
        let (u, v) = foot.parameters;
        surface.normal_at(u, v, tol)?.vector()
    };
    // du x dv of the new surface at the hinge: along the hinge, crossed
    // with up the ruling.
    let agrees = across.cross(high_mid - low_mid).dot(old_normal) >= 0.0;
    let (first, second, v_range) = if agrees {
        (&lc, &hc, (s_lo, s_hi))
    } else {
        (&hc, &lc, (-s_hi, -s_lo))
    };
    let mut net: Vec<Point> = Vec::with_capacity(k * 2);
    for (a, b) in first.iter().zip(second) {
        net.push(*a);
        net.push(*b);
    }
    let grid = ogeom_math::ControlGrid::new(net, k, 2)?;
    // The chart: `u` over the old surface's own `u` domain for a closed
    // hinge, so the seam column carries over; `v` the height along the
    // ruling in the model's own units.
    let u_knots = if closed {
        fitted.u_knots().reparameterized(ua, ub)?
    } else {
        fitted.u_knots().clone()
    };
    let v_knots =
        ogeom_math::KnotVector::clamped_uniform(1, 2)?.reparameterized(v_range.0, v_range.1)?;
    Ok(ogeom_geom::BSplineSurface::new(u_knots, v_knots, &grid, tol)?.into())
}

/// Which sign turns a surface's raw normal (du x dv) outward, read from
/// the solid itself: probed a step off the face midpoint on both sides, at
/// growing steps until one side is material and the other is not.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if no
/// probe separates the sides: a wall thinner than the probe can resolve.
fn outward_sign(
    model: &Model,
    solid: &Shape,
    face: &Shape,
    surface: &SurfaceGeometry,
    tol: Tolerances,
) -> OgeomResult<f64> {
    use ogeom_algo::Containment;
    // A point genuinely on the face (the surface's domain midpoint may lie
    // outside the trim), from the face's own triangulation, at its largest
    // triangle's centre.
    let mesh = ogeom_mesh::triangulate_face(model, face, ogeom_mesh::Deflection::default(), tol)?;
    let mut at = None;
    let mut largest = 0.0_f64;
    for (i, t) in mesh.triangles.iter().enumerate() {
        let [a, b, c] = [
            mesh.positions[t[0] as usize],
            mesh.positions[t[1] as usize],
            mesh.positions[t[2] as usize],
        ];
        let area = (b - a).cross(c - a).magnitude();
        if area > largest
            && let Some(params) = mesh.triangle_parameters(i)
        {
            largest = area;
            at = Some((
                (params[0].0 + params[1].0 + params[2].0) / 3.0,
                (params[0].1 + params[1].1 + params[2].1) / 3.0,
            ));
        }
    }
    let Some((um, vm)) = at else {
        ogeom_bail!(Construction, "the drafted face has no interior to probe");
    };
    let p = surface.point_at(um, vm, tol)?;
    let (du, dv) = surface.d1_at(um, vm, tol)?;
    let n = du.cross(dv);
    let m = n.magnitude();
    if m <= tol.confusion() {
        ogeom_bail!(Construction, "the face has no normal at its midpoint");
    }
    let n = n / m;
    let scale = largest.sqrt().max(tol.confusion() * 1e3);
    for eps_scale in [1e-3, 1e-2, 5e-2] {
        let eps = scale * eps_scale;
        let deflection = ogeom_mesh::Deflection {
            chord: (eps * 0.1).max(1e-4 / tol.scale()),
            ..ogeom_mesh::Deflection::default()
        };
        let ahead = ogeom_algo::classify_in_solid(model, solid, p + n * eps, deflection, tol)?;
        let behind = ogeom_algo::classify_in_solid(model, solid, p - n * eps, deflection, tol)?;
        match (ahead, behind) {
            (Containment::Out, Containment::In) => return Ok(1.0),
            (Containment::In, Containment::Out) => return Ok(-1.0),
            _ => {}
        }
    }
    ogeom_bail!(
        Construction,
        "cannot read which side of the drafted face holds material; the          wall is thinner than the probe can resolve"
    )
}

/// A point on the line where two planes meet, nearest their origins.
fn meet(a: Plane, b: Plane, along: Vector, tol: Tolerances) -> OgeomResult<Point> {
    let rows = [a.normal().vector(), b.normal().vector(), along];
    let rhs = [
        rows[0].dot(a.origin().to_vector()),
        rows[1].dot(b.origin().to_vector()),
        along.dot(Point::midpoint(a.origin(), b.origin()).to_vector()),
    ];
    let det = rows[0].dot(rows[1].cross(rows[2]));
    if det.abs() <= tol.confusion() {
        ogeom_bail!(Construction, "the two planes do not meet in a line");
    }
    Ok(Point::ORIGIN
        + (rows[1].cross(rows[2]) * rhs[0]
            + rows[2].cross(rows[0]) * rhs[1]
            + rows[0].cross(rows[1]) * rhs[2])
            / det)
}

/// The lowest and highest heights along `up` above `origin` of points of
/// `face`: the parameter middles of its mesh triangles, taken onto the
/// surface, that the face does not classify as outside. `None` where none
/// is.
fn heights(
    model: &Model,
    face: &Shape,
    origin: Point,
    up: Vector,
    tol: Tolerances,
) -> OgeomResult<Option<(f64, f64)>> {
    let mesh = ogeom_mesh::triangulate_face(model, face, ogeom_mesh::Deflection::default(), tol)?;
    let surface = crate::prism_until::placed_surface(model, face, tol)?;
    let mut seen: Option<(f64, f64)> = None;
    for i in 0..mesh.triangles.len() {
        let Some([p, q, r]) = mesh.triangle_parameters(i) else {
            continue;
        };
        let at = surface.point_at((p.0 + q.0 + r.0) / 3.0, (p.1 + q.1 + r.1) / 3.0, tol)?;
        if ogeom_algo::classify_on_face(model, face, at, ogeom_mesh::Deflection::default(), tol)?
            == ogeom_algo::Containment::Out
        {
            continue;
        }
        let h = (at - origin).dot(up);
        seen = Some(seen.map_or((h, h), |(lo, hi)| (lo.min(h), hi.max(h))));
    }
    Ok(seen)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, reason = "test code")]

    use super::*;
    use ogeom_math::{ControlGrid, Direction, KnotVector, Weighted};

    /// A sheet 100 wide along `x`, its rows at `z = 0` (weight 1) and
    /// `z = 10` (weight 2) for `v` 0 and 1, run on linearly in its
    /// homogeneous coordinates back to `v = -3`: there `z` is
    /// `20 v / (1 + v)`, its weight `1 + v` passing through naught at
    /// `v = -1`, where `z` runs off to minus infinity. The plane at
    /// `z = -1000` is met at `v = -0.98`, a step from the pole: what the
    /// walk reads as a crossing is the sheet torn open there.
    #[test]
    fn a_continuation_whose_weight_passes_through_naught_is_refused_by_name() {
        let tol = Tolerances::millimetres();
        let at = |x: f64, z: f64, w: f64| Weighted {
            scaled: Point::new(x * w, 0.0, z * w),
            weight: w,
        };
        let mut points = Vec::new();
        for x in [0.0, 100.0] {
            points.extend([at(x, 30.0, -2.0), at(x, 0.0, 1.0), at(x, 10.0, 2.0)]);
        }
        let patch = ogeom_geom::BSplineSurface::rational(
            KnotVector::new(vec![0.0, 0.0, 1.0, 1.0], 1).unwrap(),
            KnotVector::new(vec![-3.0, -3.0, 0.0, 1.0, 1.0], 1).unwrap(),
            ControlGrid::new(points, 2, 3).unwrap(),
        )
        .unwrap();
        let neutral = Plane::through(Point::new(0.0, 0.0, -1000.0), Direction::Z);
        let err = check_continuation(&patch, (false, false), 0.0, neutral, 1.0, tol)
            .unwrap_err()
            .to_string();
        assert!(err.contains("weight passes through naught"), "{err}");
    }

    /// A flat Bezier sheet, `x = (w - 1/2) 100 (s - 1.05)^2`, `z = 300 s`,
    /// run on past its side `s = 1` towards the plane `z = 1800`: its rows
    /// close to a point at `s = 1.05`, `z = 315`, nearer the side than half
    /// a step of the walk, and open again.
    #[test]
    fn a_pinch_just_past_the_side_is_refused_by_name() {
        let tol = Tolerances::millimetres();
        let (b, z) = ([110.25, 5.25, 0.25], [0.0, 150.0, 300.0]);
        let mut points = Vec::new();
        for w in [0.0, 1.0] {
            for k in 0..3 {
                points.push(Weighted {
                    scaled: Point::new((w - 0.5) * b[k], 0.0, z[k]),
                    weight: 1.0,
                });
            }
        }
        let patch = ogeom_geom::BSplineSurface::rational(
            KnotVector::new(vec![0.0, 0.0, 1.0, 1.0], 1).unwrap(),
            KnotVector::new(vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0], 2).unwrap(),
            ControlGrid::new(points, 2, 3).unwrap(),
        )
        .unwrap();
        let neutral = Plane::through(Point::new(0.0, 0.0, 1800.0), Direction::Z);
        let err = patch_reaching(&patch, neutral, tol)
            .unwrap_err()
            .to_string();
        assert!(err.contains("pinches to a point"), "{err}");
    }

    /// A rational quarter turn swept along a parabola, its weights varying
    /// both ways: the mixed derivative, read by differences of the first
    /// derivatives at a grid of points, never exceeds the bound read from
    /// its net.
    #[test]
    fn the_turn_bound_holds_a_rational_patchs_mixed_derivative() {
        use ogeom_geom::Surface as _;
        let tol = Tolerances::millimetres();
        let r = core::f64::consts::FRAC_1_SQRT_2;
        let mut points = Vec::new();
        for (k, (x, y, w)) in [(1.0, 0.0, 1.0), (1.0, 1.0, r), (0.0, 1.0, 1.0)]
            .into_iter()
            .enumerate()
        {
            for (j, z) in [0.0, 3.0, 4.0].into_iter().enumerate() {
                #[allow(clippy::cast_precision_loss)]
                let lean = (k * j) as f64 * 0.7;
                let weight = w * [1.0, 1.6, 0.8][j];
                points.push(Weighted {
                    scaled: Point::new((x + lean) * weight, y * weight, z * weight),
                    weight,
                });
            }
        }
        let patch = ogeom_geom::BSplineSurface::rational(
            KnotVector::new(vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0], 2).unwrap(),
            KnotVector::new(vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0], 2).unwrap(),
            ControlGrid::new(points, 3, 3).unwrap(),
        )
        .unwrap();
        let bound = turn_bound(&patch, false, (0.0, 1.0)).unwrap();
        let h = 1e-6;
        let mut most: f64 = 0.0;
        for i in 0..=20 {
            for j in 0..=20 {
                let (u, v) = (f64::from(i) / 20.0, f64::from(j) / 20.0);
                let v1 = if v + h <= 1.0 { v + h } else { v - h };
                let (du0, _) = patch.d1_at(u, v, tol).unwrap();
                let (du1, _) = patch.d1_at(u, v1, tol).unwrap();
                most = most.max((du1 - du0).magnitude() / h);
            }
        }
        assert!(
            most <= bound,
            "mixed derivative {most} past the bound {bound}"
        );
    }

    /// A flat rational sheet, linear across `w` and rational quadratic
    /// along `c` over two spans, its last span's weight
    /// `W = 1 + 1.8 c (c - 1)`: run on past `c = 1` its rows' width
    /// `(c - 1.5)^2 / W` closes to naught at `c = 1.5`, `z = 57.4`, short
    /// of the plane at `z = 99.99`, and opens again, every step of the
    /// walk reading it clear. The bound read from the homogeneous net
    /// finds it.
    #[test]
    fn a_rational_sheet_pinching_between_steps_is_refused_by_name() {
        let tol = Tolerances::millimetres();
        let rows = [
            (1.125, -10000.0, 1.0),
            (1.125, -10000.0, 1.0),
            (1.125, 0.0, 1.0),
            (3.75, -900.0, 0.1),
            (0.125, 0.0, 1.0),
        ];
        let mut points = Vec::new();
        for side in [-1.0, 1.0] {
            for (half, z, w) in rows {
                points.push(Weighted {
                    scaled: Point::new(side * half * w, 0.0, z * w),
                    weight: w,
                });
            }
        }
        let patch = ogeom_geom::BSplineSurface::rational(
            KnotVector::new(vec![0.0, 0.0, 1.0, 1.0], 1).unwrap(),
            KnotVector::new(vec![-1.0, -1.0, -1.0, 0.0, 0.0, 1.0, 1.0, 1.0], 2).unwrap(),
            ControlGrid::new(points, 2, 5).unwrap(),
        )
        .unwrap();
        let neutral = Plane::through(Point::new(0.0, 0.0, 99.99), Direction::Z);
        let err = patch_reaching(&patch, neutral, tol)
            .unwrap_err()
            .to_string();
        assert!(err.contains("pinches to a point"), "{err}");
    }

    #[test]
    fn a_pinch_between_two_clear_readings_is_found() {
        // |t - 0.3| reads 0.3 and 0.7 at the ends, and naught between.
        let run = |t: f64| (t - 0.3).abs();
        assert_eq!(
            clear_of_pinch((0.0, 0.3), (1.0, 0.7), 1.0, 1e-9, &run),
            Some(false)
        );
        // Kept above 0.1 everywhere, it is cleared.
        let run = |t: f64| (t - 0.3).abs() + 0.1;
        assert_eq!(
            clear_of_pinch((0.0, 0.4), (1.0, 0.8), 1.0, 1e-9, &run),
            Some(true)
        );
    }
}
