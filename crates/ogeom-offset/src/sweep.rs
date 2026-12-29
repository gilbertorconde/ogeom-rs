//! Pipes and lofts: the sweeps whose surfaces are already in the vocabulary.
//!
//! A circular profile along a straight spine is a cylinder; around a full
//! circle it is a torus; along an arc it is a torus segment, built from two
//! half-tube patches and two meridian caps so that every edge is a circle
//! with a closed-form chart. A ruled loft between two parallel sections is
//! walls of planes and cones: segment to segment gives the planar quad,
//! coaxial circle to circle gives the frustum the cone primitive already
//! builds, and a skew ruled wall between two segments is the bilinear patch
//! through its corners, exact. The sweeps that need surfaces with no closed
//! form (a free-form spine, a smoothed skin through many sections) are
//! fitted: the skin holds every section to a stated tolerance and refuses
//! when it cannot reach it.

use ogeom_algo::frames::{self, carry_normal as rmf_step};
use ogeom_algo::{
    Built, History, edge_vertices, make_cone, make_cylinder, make_edge, make_edge_between,
    make_face_with_pcurves, make_solid, make_torus, make_vertex, sew,
};
use ogeom_core::diag::{self, Channel};
use ogeom_core::{OgeomResult, Tolerances, ogeom_bail};
use ogeom_geom::Curve3d as _;
use ogeom_geom::Transformable as _;
use ogeom_geom::{
    CircleCurve, Curve, Line2d, LineCurve, PlaneSurface, SurfaceGeometry, TorusSurface,
};
use ogeom_math::{Circle, Direction, Frame, Plane, Point, Point2, Torus, Transform, Vector};
use ogeom_topo::{EdgeData, EdgeRepr, Filter, Model, Shape, ShapeType, VertexData, explore};

mod about_axis;
mod both_sides;
mod certified;
mod corners;
mod evolved;
mod evolving;
mod inside_turn;
mod law;
mod law_pipe;
mod legs;
mod meeting;
mod mitred_arcs;
mod multisection;
mod open_lines;
mod open_skinned;
mod pipe_shell;
mod pipe_skinned;
mod placement;
mod revolution;
mod ruled_loft;
mod section_samples;
mod skin;
mod skinned_loft;
pub(crate) mod traced;

#[cfg(test)]
pub(crate) use about_axis::counting_run_walls;
pub(crate) use about_axis::{SharedStrips, helical_fit_target, make_helical_sweep_sharing};
pub use about_axis::{make_helical_sweep, make_revolution_until};
pub use certified::{CertifiedPipe, make_pipe_shell_certified};
pub use evolved::make_evolved;
use evolved::{fuse_in_order, wire_ends};
pub use evolving::{
    PipeEvolution, PipeLaws, SpineFunction, SpineLaw, make_pipe_shell_evolving,
    make_pipe_shell_laws,
};
use law::{
    DOUBLED_BACK, LEAST_TURN_SINE, MOST_TURN, densified, frenet_normals, frenet_normals_closed,
    guide_curves, law_loft, law_normals_on, law_stations, moved_ring,
};
pub(crate) use law::{law_normals, station_frame};
use law_pipe::{closed_pipe_shell, pipe_shell_law};
use legs::{
    Leg, LegKind, cornered_lines, exact_legs, has_sharp_corner, outside_half, straight_legs,
};
use multisection::evenly_by;
pub use multisection::make_pipe_sections;
pub use pipe_shell::{
    PipeCorners, PipeLaw, make_pipe_shell, make_pipe_shell_law, make_pipe_shell_with,
};
use pipe_shell::{
    closes_on_a_corner, pipe_shell_ends, pipe_shell_plain, profile_square_at_start, spine_closes,
    traced_pipe,
};
pub use pipe_skinned::make_pipe_skinned;
use pipe_skinned::{
    CornerJoin, SpineWalk, WalkCurve, closed_loop_shell, rmf_normals, turned_loop_shell,
    walk_curves,
};
pub use placement::{PipeContact, PipePlacement, place_on_spine};
pub use revolution::make_revolution;
use ruled_loft::loft_plain;
pub use ruled_loft::make_loft;
pub(crate) use ruled_loft::ruled_circles_loft;
use section_samples::{
    carried_section, chords_within, dense_wire, matched_loop, sample_wire, section_loop, whole_ring,
};
use skin::{
    AROUND_SECTION, ArcLoop, Carried, EndCap, Section, Skin, Traced, closed_skinned_shell,
    closed_skinned_solid, fitted_patch, fractions, pieces_of_patch, reversed_in_u,
    skinned_ring_strip, skinned_solid, skinned_solid_to_apex, skinned_strip, skinned_wall,
    state_new_gaps, strip_on_surface, wound_alike,
};
pub(crate) use skinned_loft::traced_loft;
use skinned_loft::{
    CoaxialStack, SectionMotion, coaxial_stack, loft_skinned_along, loft_to_point, revolved_stack,
};
pub use skinned_loft::{make_loft_skinned, make_loft_skinned_aligned, make_loft_skinned_closed};

/// Sweep a circular profile of `radius` along a spine edge or wire.
///
/// A straight spine gives a cylinder, a full circular spine a torus, an arc
/// a torus segment. A wire of lines and arcs, open or closed, is the
/// [`make_pipe_shell`] of the disc standing square to its start under the
/// rotation-minimizing frame, its sharp corners mitred, wherever that is
/// exact: legs meeting tangent are the cylinders and torus segments they
/// sweep, fused on the sections they share, straight legs are mitred
/// on the planes halving their corners, and a corner between two lines or
/// turning in the plane of the arcs beside it is the legs' union with
/// their straight run-ons outside the turn, cut on the plane halving it.
/// History: the circle and its vertex are the builder's own and no
/// input, so the spine names the result. Each spine edge generates the
/// walls swept along it (every piece, a run-on past a corner included),
/// placed by the surface it sweeps and carrying `SWEEP_SIDE` derived from
/// it; the seams along them, the circle vertex's paths, carrying
/// `SWEEP_RAIL` derived from it; and the circles across its own walls
/// (where a run-on meets its arc, or where a closed spine's tube closes on
/// itself). Each spine vertex where two edges meet generates the edges
/// their walls meet on. The caps carry `SWEEP_BOTTOM` and `SWEEP_TOP`
/// derived from the spine and are generated, rims included, by the
/// vertex at their end. The spine also generates the whole solid, and
/// any wall no one spine edge sweeps.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if the spine is
/// not straight or circular, the profile radius is not usable, or the tube
/// would swallow its own spine; for a wire, if an edge is neither a line
/// nor an arc (which [`make_pipe_skinned`] sweeps to a stated tolerance),
/// where [`make_pipe_shell`] refuses the wire, or where it would sweep a
/// face of the pipe as a skin, which it does to a stated tolerance.
pub fn make_pipe(
    model: &mut Model,
    spine: &Shape,
    radius: f64,
    tol: Tolerances,
) -> OgeomResult<Built> {
    pipe_of_radius(model, spine, radius, None, tol)
}

/// Both radius builders sweep the placed spine once and name the caller's edges.
fn pipe_of_radius(
    model: &mut Model,
    spine: &Shape,
    radius: f64,
    fitted: Option<f64>,
    tol: Tolerances,
) -> OgeomResult<Built> {
    if !radius.is_finite() || radius <= tol.confusion() {
        ogeom_bail!(Construction, "a pipe of radius {radius} holds nothing");
    }
    // The spine is swept where it stands.
    let placed = placed_path(model, spine, tol)?;
    let mut walls = traced::TubeWalls::default();
    let edges = match model.kind_of(&placed)? {
        ShapeType::Wire => model.ordered_children_of(&placed)?,
        _ => vec![placed.clone()],
    };
    let mut built = match edges.as_slice() {
        [edge] => match fitted {
            Some(fit) => pipe_skinned::skinned_edge(model, edge, radius, fit, tol)?,
            None => pipe_edge(model, edge, radius, tol)?,
        },
        _ => pipe_along_wire(model, &placed, &edges, radius, fitted, &mut walls, tol)?,
    };
    if model.kind_of(spine)? == ShapeType::Wire || placed != *spine {
        built.history.generate(spine, built.shape.clone());
    }
    // A failed trace must not refuse a solid the builder already made.
    let tube = traced::Tube {
        radius,
        fitted,
        walls,
    };
    Ok(traced::traced_tube(model, built.clone(), &placed, spine, &tube, tol).unwrap_or(built))
}

fn pipe_edge(model: &mut Model, spine: &Shape, radius: f64, tol: Tolerances) -> OgeomResult<Built> {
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
    let mut built = match &curve {
        Curve::Line(line) => {
            let start = curve.point_at(range.0, tol)?;
            let length = range.1 - range.0;
            let frame = Frame::about(start, line.axis().direction);
            make_cylinder(model, frame, radius, length, tol)?
        }
        Curve::Circle(c) => {
            let circle = c.circle();
            if radius >= circle.radius() - tol.confusion() {
                ogeom_bail!(
                    Construction,
                    "a tube of radius {radius} swallows its spine of radius {}",
                    circle.radius()
                );
            }
            let closed = curve
                .point_at(range.0, tol)?
                .distance(curve.point_at(range.1, tol)?)
                <= tol.confusion();
            if closed {
                make_torus(model, circle.frame(), circle.radius(), radius, tol)?
            } else {
                pipe_segment(model, circle, range, radius, tol)?
            }
        }
        _ => ogeom_bail!(
            Construction,
            "a pipe along a free-form spine needs the sweep-surface \
             machinery; see docs/CAPABILITIES.md, offset.sweeps"
        ),
    };
    built.history.generate(spine, built.shape.clone());
    Ok(built)
}

/// A disc on a placed wire follows the rotation-minimizing law with mitres.
fn pipe_along_wire(
    model: &mut Model,
    spine: &Shape,
    edges: &[Shape],
    radius: f64,
    fitted: Option<f64>,
    walls: &mut traced::TubeWalls,
    tol: Tolerances,
) -> OgeomResult<Built> {
    let disc = disc_at_start(model, spine, edges, radius, fitted.is_none(), tol)?;
    // The exact builder refuses any fitted wall, even at model confusion.
    let built = match pipe_shell_law(
        model,
        &disc,
        spine,
        &PipeLaw::RotationMinimizing,
        false,
        fitted.unwrap_or(tol.confusion()),
        tol,
        Some(walls),
    ) {
        Err(ogeom_core::OgeomError::NotDone(_)) if fitted.is_none() => ogeom_bail!(
            Construction,
            "a pipe along this wire is not swept exactly; make_pipe_shell sweeps it \
             to a stated tolerance"
        ),
        built => built?,
    };
    state_new_gaps(model, &[disc, spine.clone()], &built.shape, tol)?;
    if fitted.is_some() {
        return Ok(Built::new(built.shape, History::new()));
    }
    for face in explore(model, &built.shape, Filter::OfType(ShapeType::Face))? {
        let Some(data) = model.node(&face).and_then(|n| n.data().as_face()) else {
            continue;
        };
        if !matches!(
            model.geometry().surface(data.surface),
            Some(
                SurfaceGeometry::Plane(_)
                    | SurfaceGeometry::Cylinder(_)
                    | SurfaceGeometry::Torus(_)
            )
        ) {
            ogeom_bail!(
                Construction,
                "a pipe along this wire is not swept exactly; make_pipe_shell sweeps it \
                 to a stated tolerance"
            );
        }
    }
    Ok(Built::new(built.shape, History::new()))
}

/// The disc of `radius` centred on the start of the wire `spine` and
/// square to it there, refused where an arc of the wire bends tighter than
/// the tube is wide.
fn disc_at_start(
    model: &mut Model,
    spine: &Shape,
    edges: &[Shape],
    radius: f64,
    exact: bool,
    tol: Tolerances,
) -> OgeomResult<Shape> {
    for edge in edges {
        let (curve, _) = spine_curve_of(model, edge)?;
        let basis = match &curve {
            Curve::Trimmed(t) => t.basis(),
            other => other,
        };
        if exact && !matches!(basis, Curve::Line(_) | Curve::Circle(_)) {
            ogeom_bail!(
                Construction,
                "a pipe runs along lines and arcs; along a free-form spine it is \
                 make_pipe_skinned's or make_pipe_shell's, to a stated tolerance"
            );
        }
        if let Curve::Circle(c) = basis
            && radius >= c.circle().radius() - tol.confusion()
        {
            ogeom_bail!(
                Construction,
                "a tube of radius {radius} swallows its spine of radius {}",
                c.circle().radius()
            );
        }
    }
    let stations = frames::path_stations(model, spine, tol)?;
    let (at, heading) = (stations[0].at, stations[0].tangent);
    let frame = Frame::about(at, Direction::new(heading, tol)?);
    let circle = Circle::new(frame, radius, tol)?;
    let rim = make_edge(
        model,
        Curve::Circle(CircleCurve::new(circle)),
        (0.0, core::f64::consts::TAU),
        tol,
    )?
    .shape;
    let ring = ogeom_algo::make_wire(model, &[rim], tol)?.shape;
    Ok(ogeom_algo::make_face(
        model,
        PlaneSurface::new(Plane::new(frame)).into(),
        &[ring],
        tol,
    )?
    .shape)
}

/// The torus segment: two half-tube patches and two meridian caps.
///
/// The tube circles are framed so their own parameter *is* the torus tube
/// angle, which makes every tube pcurve a vertical line in the chart and the
/// two patches the clean rectangles `v ∈ [0, π]` and `[π, 2π]`. The outer
/// equator is then the seam between the halves across the period (one edge,
/// two chart rows), which is exactly what [`ogeom_algo::attach_seam`] exists to
/// say.
fn pipe_segment(
    model: &mut Model,
    spine: Circle,
    range: (f64, f64),
    radius: f64,
    tol: Tolerances,
) -> OgeomResult<Built> {
    let frame = spine.frame();
    let (x, y, z) = (frame.x().vector(), frame.y().vector(), frame.z().vector());
    let major = spine.radius();
    let radial = |u: f64| x * u.cos() + y * u.sin();
    let tangent = |u: f64| x * -u.sin() + y * u.cos();
    let tube_point = |u: f64, v: f64| {
        frame.origin() + radial(u) * radius.mul_add(v.cos(), major) + z * (radius * v.sin())
    };
    let pi = core::f64::consts::PI;
    let tau = core::f64::consts::TAU;

    let torus: SurfaceGeometry = TorusSurface::new(Torus::new(frame, major, radius, tol)?).into();
    let surface_id = model.geometry_mut().add_surface(torus);

    // Vertices at the tube's v = 0 and v = π points of each end.
    let ends = [range.0, range.1];
    let mut verts: Vec<Vec<Shape>> = Vec::new();
    for &u in &ends {
        verts.push(vec![
            make_vertex(model, tube_point(u, 0.0)).shape,
            make_vertex(model, tube_point(u, pi)).shape,
        ]);
    }

    // The tube circles at each end, split at v = 0 and v = π, framed so that
    // the circle's parameter equals the torus tube angle: `z` against the
    // spine tangent makes the frame's `y` the torus's own axis.
    let mut tube_arcs: Vec<Vec<Shape>> = Vec::new();
    for (k, &u) in ends.iter().enumerate() {
        let centre = frame.origin() + radial(u) * major;
        let circle = Circle::new(
            Frame::new(
                centre,
                Direction::new(-tangent(u), tol)?,
                Direction::new(radial(u), tol)?,
                tol,
            )?,
            radius,
            tol,
        )?;
        let curve = Curve::Circle(CircleCurve::new(circle));
        let arcs = vec![
            make_edge_between(
                model,
                curve.clone(),
                (0.0, pi),
                &verts[k][0],
                &verts[k][1],
                tol,
            )?
            .shape,
            make_edge_between(model, curve, (pi, tau), &verts[k][1], &verts[k][0], tol)?.shape,
        ];
        // In the chart both arcs run up the column at this end's angle.
        let column = Line2d::over(
            ogeom_math::Axis2::new(Point2::new(u, 0.0), ogeom_math::Direction2::Y),
            0.0,
            tau,
        )?;
        ogeom_algo::attach_pcurve(
            model,
            &arcs[0],
            column.into(),
            surface_id,
            ogeom_topo::Location::identity(),
            (0.0, pi),
        )?;
        ogeom_algo::attach_pcurve(
            model,
            &arcs[1],
            column.into(),
            surface_id,
            ogeom_topo::Location::identity(),
            (pi, tau),
        )?;
        tube_arcs.push(arcs);
    }

    // The long edges: the parallels at v = 0 and v = π, parameterized by the
    // spine's own angle.
    let parallel = |model: &mut Model, v: f64, from: &Shape, to: &Shape| -> OgeomResult<Shape> {
        let height = radius * v.sin();
        let ring = radius.mul_add(v.cos(), major);
        let circle = Circle::new(
            Frame::new(frame.origin() + z * height, frame.z(), frame.x(), tol)?,
            ring,
            tol,
        )?;
        let curve = Curve::Circle(CircleCurve::new(circle));
        Ok(make_edge_between(model, curve, range, from, to, tol)?.shape)
    };
    let row = |v: f64| -> OgeomResult<Line2d> {
        Line2d::over(
            ogeom_math::Axis2::new(Point2::new(0.0, v), ogeom_math::Direction2::X),
            range.0 - 1.0,
            range.1 + 1.0,
        )
    };
    let inner = parallel(model, pi, &verts[0][1], &verts[1][1])?;
    ogeom_algo::attach_pcurve(
        model,
        &inner,
        row(pi)?.into(),
        surface_id,
        ogeom_topo::Location::identity(),
        range,
    )?;
    // The outer equator bounds both halves across the period: v = 0 for its
    // forward use under the lower patch, v = 2π for its reversed use under
    // the upper: a seam, said as one.
    let outer = parallel(model, 0.0, &verts[0][0], &verts[1][0])?;
    ogeom_algo::attach_seam(
        model,
        &outer,
        row(0.0)?.into(),
        row(tau)?.into(),
        surface_id,
        ogeom_topo::Location::identity(),
        range,
    )?;

    // The two half-tube patches, on the one registered surface, each ring
    // counter-clockwise in the chart: along the spine, up the far end's
    // tube, back, and down the near end's.
    let lower = {
        let wire = ogeom_algo::make_wire(
            model,
            &[
                outer.clone(),
                tube_arcs[1][0].clone(),
                inner.reversed(),
                tube_arcs[0][0].reversed(),
            ],
            tol,
        )?
        .shape;
        ogeom_algo::make_face_on(model, surface_id, std::slice::from_ref(&wire), tol)?.shape
    };
    let upper = {
        let wire = ogeom_algo::make_wire(
            model,
            &[
                inner.clone(),
                tube_arcs[1][1].clone(),
                outer.reversed(),
                tube_arcs[0][1].reversed(),
            ],
            tol,
        )?
        .shape;
        ogeom_algo::make_face_on(model, surface_id, std::slice::from_ref(&wire), tol)?.shape
    };

    // The meridian caps, their outward normals along the spine and away from
    // the material between the ends.
    let mut caps: Vec<Shape> = Vec::new();
    for (k, &u) in ends.iter().enumerate() {
        let outward = if k == 0 { -tangent(u) } else { tangent(u) };
        let centre = frame.origin() + radial(u) * major;
        let plane = Plane::through(centre, Direction::new(outward, tol)?);
        let reach = (major + radius) * 2.0;
        let surface: SurfaceGeometry =
            PlaneSurface::over(plane, (-reach, reach), (-reach, reach))?.into();
        // The tube circles turn about the spine's backward tangent: the near
        // cap walks its circle forward, the far one walks it back.
        let ring = if k == 0 {
            vec![tube_arcs[k][0].clone(), tube_arcs[k][1].clone()]
        } else {
            vec![tube_arcs[k][1].reversed(), tube_arcs[k][0].reversed()]
        };
        caps.push(make_face_with_pcurves(model, surface, &[ring], tol)?.shape);
    }

    let faces = [lower, upper, caps[0].clone(), caps[1].clone()];
    let sewn = sew(model, &faces, tol)?;
    if sewn.shells.len() != 1 || !ogeom_algo::is_shell_closed(model, &sewn.shells[0])? {
        ogeom_bail!(Construction, "the pipe segment did not close");
    }
    make_solid(model, std::slice::from_ref(&sewn.shells[0]))
}

/// One sampled spine station: where the spine is and which way it runs.
pub(crate) use ogeom_algo::frames::PathStation as SpineStation;

/// The planar face a closed planar wire bounds.
pub(crate) fn bounded_face(model: &mut Model, wire: &Shape, tol: Tolerances) -> OgeomResult<Shape> {
    let Some(plane) = ogeom_algo::find_plane(model, wire, tol)? else {
        ogeom_bail!(Construction, "a pipe shell sweeps a planar profile");
    };
    let reach = 1e4_f64;
    let surface: SurfaceGeometry =
        PlaneSurface::over(plane, (-reach, reach), (-reach, reach))?.into();
    let face = ogeom_algo::make_face(model, surface, std::slice::from_ref(wire), tol)?.shape;
    realized_profile(model, &face, &Transform::IDENTITY, tol)
}

/// The walls of a solid swept from the face a closed planar wire bounds:
/// every face but the end caps, the planes through each of `ends` square
/// to its heading there, sewn into a shell (or a compound of shells).
pub(crate) fn walls_of(
    model: &mut Model,
    solid: &Shape,
    ends: &[(Point, Vector)],
    tol: Tolerances,
) -> OgeomResult<Shape> {
    let mut walls = Vec::new();
    for f in explore(model, solid, Filter::OfType(ShapeType::Face))? {
        let Some(ogeom_topo::NodeData::Face(data)) = model.node(&f).map(|n| n.data()) else {
            continue;
        };
        let cap = match model.geometry().surface(data.surface) {
            Some(SurfaceGeometry::Plane(p)) => {
                let placed = p.plane();
                ends.iter().any(|(at, n)| {
                    placed.normal().vector().cross(*n).magnitude() <= tol.angular()
                        && placed.distance_to(*at) <= tol.confusion() * 100.0
                })
            }
            _ => false,
        };
        if !cap {
            walls.push(f);
        }
    }
    let sewn = sew(model, &walls, tol)?;
    Ok(match sewn.shells.as_slice() {
        [shell] => shell.clone(),
        _ => ogeom_algo::make_compound(model, &sewn.shells)?.shape,
    })
}

/// A planar profile face rebuilt under a rigid motion: every edge's curve
/// moved and re-bounded, vertices shared, the face on the moved plane.
fn realized_profile(
    model: &mut Model,
    profile: &Shape,
    motion: &Transform,
    tol: Tolerances,
) -> OgeomResult<Shape> {
    realized_profile_wound(model, profile, motion, None, tol)
}

/// As [`realized_profile`], each ring wound about `about` where given: the
/// outer ring turning positively, every hole the other way.
fn realized_profile_wound(
    model: &mut Model,
    profile: &Shape,
    motion: &Transform,
    about: Option<Vector>,
    tol: Tolerances,
) -> OgeomResult<Shape> {
    let Some(plane) = ogeom_algo::find_plane(model, profile, tol)? else {
        ogeom_bail!(Construction, "a pipe shell sweeps a planar profile");
    };
    let mut wires = realized_rings(model, profile, motion, tol)?;
    let mut normal = motion.apply_vector(plane.normal().vector());
    if about.is_none() {
        // A fitted plane's normal has no sense of its own. The face keeps
        // its rings as walked, so the plane faces the way the outer ring,
        // the one enclosing the most, runs counterclockwise about.
        let mut widest = 0.0_f64;
        for ring in &wires {
            let turning = ring_turning(model, ring, normal, tol)?;
            if turning.abs() > widest.abs() {
                widest = turning;
            }
        }
        if widest < 0.0 {
            normal = -normal;
        }
    }
    let moved_plane = Plane::through(motion.apply(plane.origin()), Direction::new(normal, tol)?);
    if let Some(axis) = about {
        for (k, ring) in wires.iter_mut().enumerate() {
            let turning = ring_turning(model, ring, axis, tol)?;
            if (turning > 0.0) != (k == 0) {
                *ring = ring.iter().rev().map(Shape::reversed).collect();
            }
        }
    }
    let reach = 1e4_f64;
    let surface: SurfaceGeometry =
        PlaneSurface::over(moved_plane, (-reach, reach), (-reach, reach))?.into();
    Ok(ogeom_algo::make_face_with_pcurves(model, surface, &wires, tol)?.shape)
}

/// Each ring of a profile (a face's loops, outer first, or a wire) rebuilt
/// under a rigid motion: every edge's curve moved and re-bounded, the
/// vertices shared, each edge used as the ring uses it.
fn realized_rings(
    model: &mut Model,
    profile: &Shape,
    motion: &Transform,
    tol: Tolerances,
) -> OgeomResult<Vec<Vec<Shape>>> {
    use ogeom_geom::Transformable as _;
    use ogeom_topo::SameKey;
    // A repeated hole shares its nodes, not its position in the profile.
    let mut vertices: ogeom_core::FastMap<SameKey, Shape> = ogeom_core::FastMap::default();
    let mut edge_copies: ogeom_core::FastMap<SameKey, Shape> = ogeom_core::FastMap::default();
    let mut wires: Vec<Vec<Shape>> = Vec::new();
    for wire in explore(model, profile, Filter::OfType(ShapeType::Wire))? {
        let mut ring = Vec::new();
        for edge in model.ordered_children_of(&wire)? {
            let reversed = edge.orientation() == ogeom_topo::Orientation::Reversed;
            let key = SameKey(edge);
            let edge = &key.0;
            let copy = match edge_copies.get(&key) {
                Some(done) => done.clone(),
                None => {
                    let (placed, range) = profile_curve(model, edge, tol)?;
                    let moved = placed.transformed(motion, tol)?;
                    // The copy is of the edge itself, in its own sense; the
                    // ring's use of it is reapplied below.
                    let own = if reversed {
                        edge.reversed()
                    } else {
                        edge.clone()
                    };
                    let Some((a, b)) = ogeom_algo::edge_vertices(model, &own)? else {
                        ogeom_bail!(Construction, "a profile edge has no vertices");
                    };
                    let mut ends = Vec::with_capacity(2);
                    for v in [a, b] {
                        let key = SameKey(v);
                        let held = match vertices.get(&key) {
                            Some(done) => done.clone(),
                            None => {
                                let Some(data) =
                                    model.node(&key.0).and_then(|n| n.data().as_vertex())
                                else {
                                    ogeom_bail!(Construction, "a profile vertex holds no data");
                                };
                                let at = key.0.transform(model.datums())?.apply(data.point);
                                let fresh = ogeom_algo::make_vertex(model, motion.apply(at)).shape;
                                vertices.insert(key, fresh.clone());
                                fresh
                            }
                        };
                        ends.push(held);
                    }
                    let fresh = ogeom_algo::make_edge_between(
                        model, moved, range, &ends[0], &ends[1], tol,
                    )?
                    .shape;
                    edge_copies.insert(key, fresh.clone());
                    fresh
                }
            };
            ring.push(if reversed { copy.reversed() } else { copy });
        }
        wires.push(ring);
    }
    Ok(wires)
}

/// `ring` walked so it turns about `axis` positively where `outer`,
/// negatively otherwise: a face whose normal is `axis` keeps its material
/// on the left of an outer ring walked so, and of a hole walked the other
/// way.
fn walked_about(
    model: &Model,
    ring: &[Shape],
    axis: Vector,
    outer: bool,
    tol: Tolerances,
) -> OgeomResult<Vec<Shape>> {
    let turn = ring_turning(model, ring, axis, tol)?;
    Ok(if (turn > 0.0) == outer {
        ring.to_vec()
    } else {
        walked_back(ring)
    })
}

/// `ring` walked the other way round: its edges in reverse order, each
/// reversed.
fn walked_back(ring: &[Shape]) -> Vec<Shape> {
    ring.iter().rev().map(Shape::reversed).collect()
}

/// Twice the signed area a ring of edges encloses about `axis`, from its
/// edges sampled in the ring's own sense.
fn ring_turning(model: &Model, ring: &[Shape], axis: Vector, tol: Tolerances) -> OgeomResult<f64> {
    let mut points: Vec<Point> = Vec::new();
    for edge in ring {
        let (curve, range) = spine_curve_of(model, edge)?;
        let reversed = edge.orientation() == ogeom_topo::Orientation::Reversed;
        for i in 0..32 {
            let f = f64::from(i) / 32.0;
            let t = if reversed {
                range.1 - (range.1 - range.0) * f
            } else {
                range.0 + (range.1 - range.0) * f
            };
            points.push(curve.point_at(t, tol)?);
        }
    }
    let Some(&origin) = points.first() else {
        return Ok(0.0);
    };
    let n = points.len();
    Ok((0..n)
        .map(|i| {
            (points[i] - origin)
                .cross(points[(i + 1) % n] - origin)
                .dot(axis)
        })
        .sum())
}

/// The curve under any chain of trims. A trim keeps its basis's parameter,
/// mirrored when reversed, so the kind, the conic's geometry and the length
/// of a parameter interval carry through every layer.
fn trim_basis(curve: &Curve) -> &Curve {
    let mut curve = curve;
    while let Curve::Trimmed(t) = curve {
        curve = t.basis();
    }
    curve
}

/// A trim restricts its basis to its own interval and, when reversed,
/// mirrors the parameter across that interval. The basis, the edge's
/// interval in the basis parameter, and whether the walk turned round.
fn untrimmed(
    mut curve: Curve,
    mut range: (f64, f64),
    tol: Tolerances,
) -> OgeomResult<(Curve, (f64, f64), bool)> {
    let mut mirrored = false;
    loop {
        let Curve::Trimmed(trim) = &curve else {
            return Ok((curve, range, mirrored));
        };
        let (a, b) = trim.domain();
        let eps = tol.parametric();
        if range.0 < a - eps || range.1 > b + eps {
            ogeom_bail!(Construction, "an edge runs past its trimmed curve");
        }
        let (lo, hi) = (range.0.max(a), range.1.min(b));
        range = if trim.is_reversed() {
            (a + b - hi, a + b - lo)
        } else {
            (lo, hi)
        };
        mirrored ^= trim.is_reversed();
        curve = trim.basis().clone();
    }
}

/// Profile edges come straight from the caller, unlike a spine whose
/// placements have already been baked by `placed_path`.
fn profile_curve(model: &Model, edge: &Shape, tol: Tolerances) -> OgeomResult<(Curve, (f64, f64))> {
    let Some(placed) = ogeom_algo::placed_edge_curve(model, edge, tol)? else {
        ogeom_bail!(Construction, "an edge has no curve");
    };
    Ok(placed)
}

pub(crate) fn spine_curve_of(
    model: &Model,
    edge: &Shape,
) -> OgeomResult<(ogeom_geom::Curve, (f64, f64))> {
    let (curve, _, range) = stored_curve(model, edge)?;
    Ok((curve.clone(), range))
}

fn stored_curve<'a>(
    model: &'a Model,
    edge: &Shape,
) -> OgeomResult<(&'a Curve, &'a ogeom_topo::Location, (f64, f64))> {
    let Some(data) = model.node(edge).and_then(|n| n.data().as_edge()) else {
        ogeom_bail!(Construction, "an edge holds no data");
    };
    let Some(EdgeRepr::Curve3d {
        curve,
        location,
        range,
    }) = data.curve3d()
    else {
        ogeom_bail!(Construction, "an edge has no curve");
    };
    let Some(geometry) = model.geometry().curve(*curve) else {
        ogeom_bail!(Dangling, "curve is not in this model");
    };
    Ok((geometry, location, *range))
}

/// A spine or guide (an edge or a wire) with each edge's placement baked
/// into its curve: the shape itself where no edge is placed, else an edge
/// or a wire of its own over the placed curves, each vertex the stated
/// vertex where it stands, so a wire that closes still closes. Every
/// reader of a spine's curves reads them as stored, so the sweeps read
/// their spine through this.
pub(crate) fn placed_path(model: &mut Model, path: &Shape, tol: Tolerances) -> OgeomResult<Shape> {
    let kind = model.kind_of(path)?;
    let edges = match kind {
        ShapeType::Edge => vec![path.clone()],
        ShapeType::Wire => model.ordered_children_of(path)?,
        _ => return Ok(path.clone()),
    };
    let curve_placed = |e: &Shape| {
        model
            .node(e)
            .and_then(|n| n.data().as_edge())
            .and_then(ogeom_topo::EdgeData::curve3d)
            .and_then(EdgeRepr::location)
            .is_some_and(|l| !l.is_identity())
    };
    if edges
        .iter()
        .all(|e| e.location().is_identity() && !curve_placed(e))
    {
        return Ok(path.clone());
    }
    // Each vertex occurrence, by node and placement, to its twin.
    let mut twins: Vec<(Shape, Shape)> = Vec::new();
    let mut twin_of = |model: &mut Model, vertex: &Shape| -> OgeomResult<Shape> {
        if let Some((_, twin)) = twins.iter().find(|(v, _)| v.is_same(vertex)) {
            return Ok(twin.clone());
        }
        let Some(data) = model.node(vertex).and_then(|n| n.data().as_vertex()) else {
            ogeom_bail!(Construction, "a spine vertex holds no point");
        };
        let at = vertex.transform(model.datums())?.apply(data.point);
        let held = data.tolerance;
        let twin = make_vertex(model, at).shape;
        model.widen(&twin, held)?;
        twins.push((vertex.clone(), twin.clone()));
        Ok(twin)
    };
    let mut placed: Vec<Shape> = Vec::with_capacity(edges.len());
    for edge in &edges {
        let Some((curve, range)) = ogeom_algo::placed_edge_curve(model, edge, tol)? else {
            ogeom_bail!(Construction, "an edge has no curve");
        };
        let Some((first, last)) = edge_vertices(model, edge)? else {
            ogeom_bail!(Construction, "a spine edge has no vertices");
        };
        let (a, b) = (twin_of(model, &first)?, twin_of(model, &last)?);
        let built = if edge.orientation() == ogeom_topo::Orientation::Reversed {
            make_edge_between(model, curve, range, &b, &a, tol)?
                .shape
                .reversed()
        } else {
            make_edge_between(model, curve, range, &a, &b, tol)?.shape
        };
        if let Some(held) = model.tolerance_of(edge)? {
            model.widen(&built, held)?;
        }
        placed.push(built);
    }
    if kind == ShapeType::Edge {
        return Ok(placed.swap_remove(0));
    }
    Ok(ogeom_algo::make_wire(model, &placed, tol)?.shape)
}
