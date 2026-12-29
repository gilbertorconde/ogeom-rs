//! Sweeping: dragging a shape through space to make one of higher dimension.
//!
//! A vertex sweeps into an edge, an edge into a face, a wire into a shell, a
//! face into a solid. One rule, applied at every level, which is why a prism
//! over a face falls out of the prism over its edges rather than being built
//! separately.
//!
//! # The top is the bottom, moved
//!
//! The far end of a prism is not a copy of the near end. It is the *same*
//! topology node at a different [`Location`], the shape triple's whole reason
//! for existing (`docs/DATA_MODEL.md` §2). A copy would double the geometry, and
//! then a later edit would have to find and fix both. Sharing means the two ends
//! of a prism cannot drift apart, because there is only one of them.
//!
//! It also means an assembly of a thousand identical extrusions holds one
//! profile and a thousand placements, which is the case the location chain was
//! designed for.
//!
//! # History
//!
//! A swept edge is *both* consumed and generative: it survives as the bottom of
//! the prism and it generates the lateral face. Recording only one of those is
//! the classic way to break downstream naming: a reference to "that edge"
//! resolves to nothing, or a reference to "the face from that edge" does.

use ogeom_core::FastMap;

use core::f64::consts::TAU;
use ogeom_core::{OgeomResult, Tolerances, ogeom_bail};
use ogeom_geom::{Curve3d, ExtrusionSurface, Line2d, PlanarCurve, Transformable};
use ogeom_math::{Axis, Circle, Direction, Frame, Point, Point2, Transform, Vector};
use ogeom_topo::{EdgeRepr, Location, Model, NodeData, Orientation, SameKey, Shape, ShapeType};

use crate::build::{
    edges_turn, make_face_on, make_shell, make_solid, make_wire, walked_back, wire_turn,
};
use crate::history::{Built, History};

mod regions;
use regions::Walls;
pub use regions::sweep_each_face;

/// Roles a sweep assigns.
pub mod roles {
    use ogeom_core::Role;

    /// The face the sweep started from.
    pub const SWEEP_BOTTOM: Role = Role::op_defined(20);
    /// The face the sweep ended at.
    pub const SWEEP_TOP: Role = Role::op_defined(21);
    /// A face swept out by one edge of the profile.
    pub const SWEEP_SIDE: Role = Role::op_defined(22);
    /// The path of a profile vertex. A pipe specified by radius builds
    /// its own circle, so its seam is derived from the spine edge instead.
    pub const SWEEP_RAIL: Role = Role::op_defined(23);
    /// A face on the plane halving a sharp corner of the path, where the
    /// runs either side meet with different sections.
    pub const SWEEP_MITRE: Role = Role::op_defined(24);
}

/// A map from the extrusion's chart to a canonical surface's own.
type ChartMap = Box<dyn Fn((f64, f64)) -> (f64, f64)>;

/// Extrude a shape along `vector`.
///
/// A face becomes a solid, a wire becomes a shell, an edge becomes a face. The
/// result's history reports each input as generating what it swept out, and the
/// profile itself as surviving into the near end.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if `vector` has no
/// length, if the shape is of a kind that cannot be swept, or if an edge of the
/// profile has no 3D curve to sweep.
pub fn make_prism(
    model: &mut Model,
    profile: &Shape,
    vector: Vector,
    tol: Tolerances,
) -> OgeomResult<Built> {
    if !vector.is_finite() || vector.magnitude() <= tol.confusion() {
        ogeom_bail!(
            Construction,
            "a prism needs a direction to travel; {vector:?} has no length"
        );
    }
    model.begin_operation();

    // One datum for the whole sweep, so every entity at the far end shares a
    // single placement rather than each carrying its own copy of the same
    // transform. Comparing two far-end shapes is then a comparison of one
    // identifier, which is what makes instance detection cheap.
    let datum = model.add_datum(Transform::translation(vector));
    let displacement = Location::of(datum);

    let baked = unmirrored(model, profile, tol)?;
    let profile = baked.as_ref().map_or(profile, |b| &b.shape);
    let rails = &mut Rails::default();
    let built = match model.kind_of(profile)? {
        ShapeType::Face => {
            crate::build::trimmed_or_fitted_where_bare(model, profile, tol)?;
            prism_over_face(
                model,
                rails,
                &mut Walls::default(),
                profile,
                &displacement,
                vector,
                tol,
            )
        }
        ShapeType::Shell | ShapeType::Compound => {
            let faces = regions::profile_faces(model, profile)?;
            for face in &faces {
                crate::build::trimmed_or_fitted_where_bare(model, face, tol)?;
            }
            if faces.len() > 1 {
                regions::one_plane(model, &faces, tol)?;
                regions::apart(model, &faces, tol)?;
            }
            regions::swept_regions(model, profile, &faces, |model, walls, face| {
                prism_over_face(model, rails, walls, face, &displacement, vector, tol)
            })
        }
        ShapeType::Wire => {
            let (faces, history) = prism_over_wire(
                model,
                rails,
                &mut Walls::default(),
                profile,
                &displacement,
                vector,
                tol,
            )?;
            let shell = make_shell(model, &faces)?.shape;
            Ok(Built::new(shell, history))
        }
        ShapeType::Edge => {
            let (face, history) =
                prism_over_edge(model, rails, profile, &displacement, vector, tol)?;
            Ok(Built::new(face, history))
        }
        other => ogeom_bail!(
            Construction,
            "a {other:?} cannot be swept into anything; sweep an edge, a wire, \
             a face, or a shell or compound of faces"
        ),
    }?;
    after_bake(model, baked, built)
}

/// `profile` baked into the world where a face of it is placed by a
/// reflection, with the bake's history; `None` where none is.
///
/// A face placed by a reflection keeps its rings counterclockwise in its
/// chart, and so runs them clockwise about its normal in the world. A sweep
/// builds its walls from the rings' walk in the world and its caps from the
/// profile's rings, and the two must walk each shared edge opposite ways: a
/// reflected cap would need its rings turned round for the walls to face out,
/// and its trim would then run against it. Baked, the profile's surfaces and
/// rings stand in the world as they are used, and both read alike.
fn unmirrored(model: &mut Model, profile: &Shape, tol: Tolerances) -> OgeomResult<Option<Built>> {
    for face in ogeom_topo::explore(model, profile, ogeom_topo::Filter::OfType(ShapeType::Face))? {
        let Some(data) = model.node(&face).and_then(|n| n.data().as_face()) else {
            continue;
        };
        let placement = face.transform(model.datums())? * data.location.composed(model.datums())?;
        if !placement.preserves_handedness() {
            return crate::convert::baked_shape(model, profile, tol).map(Some);
        }
    }
    Ok(None)
}

/// `built` from a baked profile, its history read from the profile as given.
///
/// The bake's twin of a profile shape the sweep does not keep, such as a face
/// it rebuilt as a cap, is no image of it: an image is a shape of the result.
fn after_bake(model: &Model, baked: Option<Built>, built: Built) -> OgeomResult<Built> {
    let Some(bake) = baked else {
        return Ok(built);
    };
    let held: ogeom_core::FastSet<SameKey> =
        ogeom_topo::explore(model, &built.shape, ogeom_topo::Filter::All)?
            .into_iter()
            .map(SameKey)
            .collect();
    let history = bake
        .history
        .then(&built.history)
        .with_images_only(|image| held.contains(&SameKey(image.clone())));
    Ok(Built::new(built.shape, history))
}

/// Sweep a planar face into a tapered prism: every wall leans by `taper`.
///
/// The draft-prism semantics: each section is the profile's own offset at
/// the rate the taper names (the outer loop outward, holes inward), so a
/// positive taper widens the far end and narrows every hole, and each wall
/// makes exactly `taper` with the travel. The far ring is genuinely new
/// topology: a taper breaks the plain prism's the-top-is-the-bottom-moved
/// invariant, so corners re-solve where the offset lines meet, straight
/// walls come out as exact tilted planes, and a full circular hole's wall
/// is an exact cone.
///
/// The profile may be a shell or compound of planar faces in one plane that
/// share no edge, as [`sweep_each_face`] takes them: each tapers on its
/// own, into a compound of solids. Faces sharing an edge are refused: the
/// taper leans that edge's wall away from each face, into the other, so
/// the two would sweep different walls along it and their solids overlap.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if the
/// profile is not a planar face (or faces as above), the travel is not square to it, a profile
/// edge is neither straight nor a full circle (the curved-wall taper needs a
/// fitted ruling), or the taper collapses a loop over the height.
pub fn make_prism_tapered(
    model: &mut Model,
    profile: &Shape,
    vector: Vector,
    taper: f64,
    tol: Tolerances,
) -> OgeomResult<Built> {
    use ogeom_geom::Curve;

    if !taper.is_finite() || taper.abs() <= tol.angular() {
        return make_prism(model, profile, vector, tol);
    }
    if taper.abs() >= core::f64::consts::FRAC_PI_2 - tol.angular() {
        ogeom_bail!(Construction, "a taper of {taper} flattens the prism");
    }
    let travel = vector.magnitude();
    if !travel.is_finite() || travel <= tol.confusion() {
        ogeom_bail!(Construction, "a sweep along {vector:?} goes nowhere");
    }
    if matches!(
        model.kind_of(profile)?,
        ShapeType::Shell | ShapeType::Compound
    ) {
        let faces = regions::profile_faces(model, profile)?;
        let mut seen: Vec<Shape> = Vec::new();
        for face in &faces {
            let edges =
                ogeom_topo::explore(model, face, ogeom_topo::Filter::OfType(ShapeType::Edge))?;
            if edges.iter().any(|e| seen.iter().any(|s| s.is_same(e))) {
                ogeom_bail!(
                    Construction,
                    "two faces of the profile share an edge, and a taper leans its wall \
                     away from each face into the other; taper faces that share no edge"
                );
            }
            seen.extend(edges);
        }
        return sweep_each_face(model, profile, None, tol, |model, face| {
            make_prism_tapered(model, face, vector, taper, tol)
        });
    }
    if model.kind_of(profile)? != ShapeType::Face {
        ogeom_bail!(
            Construction,
            "a tapered prism encloses volume; sweep a planar face, or a shell or \
             compound of them"
        );
    }
    // A placed profile is swept where it was built, the travel taken into
    // its frame, and the prism placed where the profile stands: the
    // construction reads the profile's edges in their own frame.
    let placement = profile.location().clone();
    if !placement.is_identity() {
        let local = placement
            .composed(model.datums())?
            .inverse()?
            .apply_vector(vector);
        let built = make_prism_tapered(
            model,
            &profile.located(Location::identity()),
            local,
            taper,
            tol,
        )?;
        return Ok(Built::new(
            built.shape.moved(&placement),
            built.history.moved(&placement),
        ));
    }
    let Some(plane) = crate::build::find_plane(model, profile, tol)? else {
        ogeom_bail!(Construction, "a tapered prism sweeps a planar face");
    };
    // The profile is probed for which side is material, which reads its
    // edges in its chart; a face built without pcurves gains its exact ones.
    attach_cap_pcurves(model, profile, tol)?;
    let mut normal = plane.normal().vector();
    if normal.cross(vector / travel).magnitude() > tol.angular().max(1e-9) {
        ogeom_bail!(
            Construction,
            "an oblique tapered sweep is ambiguous about its own sections; \
             the travel must run square to the profile"
        );
    }
    // Everything below leans on the travel direction, not the face's own
    // normal sign.
    if normal.dot(vector) < 0.0 {
        normal = -normal;
    }
    let up = Direction::new(normal, tol)?;
    let spread = travel * taper.tan();

    let mut history = History::new();
    let mut faces: Vec<Shape> = Vec::new();
    // Each face's role and what it came from, put back on the face sewing
    // rebuilds it into.
    let mut roles_of: Vec<(Shape, Shape, ogeom_core::Role)> = Vec::new();
    let mut near_wires: Vec<Shape> = Vec::new();
    let mut far_wires: Vec<Shape> = Vec::new();
    for wire in model.children_of(profile)? {
        let edges = model.ordered_children_of(&wire)?;
        // A loop of one closed circle tapers as a cone; a loop of straight
        // edges tapers as tilted planes with re-mitred corners.
        let lone_circle = edges.len() == 1 && {
            let (curve, _) = edge_geometry(model, &edges[0], tol)?;
            matches!(curve, Curve::Circle(_))
        };
        if lone_circle {
            let (curve, range) = edge_geometry(model, &edges[0], tol)?;
            let Curve::Circle(c) = curve else {
                unreachable!("just matched")
            };
            let circle = c.circle();
            // Which way is away from the material, by measurement: probe a
            // little outside the ring and ask the face. Windings are not to
            // be trusted: a hole's wire may come wound either way.
            let start = c.point_at(range.0, tol)?;
            let radial = (start - circle.centre()) / circle.radius();
            let sigma = away_sign(model, profile, start, radial, circle.radius(), tol)?;
            let far_radius = sigma.mul_add(spread, circle.radius());
            if far_radius <= tol.confusion() {
                ogeom_bail!(
                    Construction,
                    "the taper collapses a circular loop of radius {} over \
                     this height",
                    circle.radius()
                );
            }
            let near_frame = Frame::new(circle.centre(), up, circle.frame().x(), tol)?;
            let far_frame = Frame::new(circle.centre() + vector, up, circle.frame().x(), tol)?;
            let near_curve: Curve =
                ogeom_geom::CircleCurve::new(Circle::new(near_frame, circle.radius(), tol)?).into();
            let near_domain = near_curve.domain();
            let near = crate::build::make_edge(model, near_curve, near_domain, tol)?.shape;
            let far_curve: Curve =
                ogeom_geom::CircleCurve::new(Circle::new(far_frame, far_radius, tol)?).into();
            let far_domain = far_curve.domain();
            let far = crate::build::make_edge(model, far_curve, far_domain, tol)?.shape;
            // The wall cone: reference radius at the near plane, the radius
            // running to the far one; the surface's own normal points away
            // from the axis, which is outward exactly when the material is
            // inside the ring.
            let slope = (far_radius - circle.radius()) / travel;
            let cone = ogeom_math::Cone::new(near_frame, circle.radius(), slope.atan(), tol)?;
            let pad = travel * 0.1;
            let surface: ogeom_geom::SurfaceGeometry =
                ogeom_geom::ConeSurface::new(cone, (-pad, travel + pad))?.into();
            let band = crate::build::make_revolution_band(model, &surface, &near, &far, tol)?;
            let wall = if sigma > 0.0 { band } else { band.reversed() };
            model.set_derived(&wall, std::slice::from_ref(&edges[0]), roles::SWEEP_SIDE)?;
            history.generate(&edges[0], wall.clone());
            roles_of.push((wall.clone(), edges[0].clone(), roles::SWEEP_SIDE));
            faces.push(wall);
            // Both circles turn about the travel; round a hole the caps walk
            // them the other way, keeping the material on their left.
            let (near, far) = if sigma > 0.0 {
                (near, far)
            } else {
                (near.reversed(), far.reversed())
            };
            near_wires.push(make_wire(model, std::slice::from_ref(&near), tol)?.shape);
            far_wires.push(make_wire(model, std::slice::from_ref(&far), tol)?.shape);
            continue;
        }

        // Straight loops: offset every line away from the material and
        // re-mitre the corners in the far plane.
        let mut corners_near: Vec<Point> = Vec::new();
        let mut aways: Vec<Vector> = Vec::new();
        let mut dirs: Vec<Vector> = Vec::new();
        for edge in &edges {
            let (curve, range) = edge_geometry(model, edge, tol)?;
            let Curve::Line(_) = curve else {
                ogeom_bail!(
                    Construction,
                    "a tapered wall over an edge that is neither straight nor \
                     a full circle needs a fitted ruling; see docs/CAPABILITIES.md, \
                     offset.sweeps"
                );
            };
            let reversed = edge.orientation() == Orientation::Reversed;
            let (t0, t1) = if reversed {
                (range.1, range.0)
            } else {
                (range.0, range.1)
            };
            let from = curve.point_at(t0, tol)?;
            let to = curve.point_at(t1, tol)?;
            let dir = (to - from) / from.distance(to);
            corners_near.push(from);
            dirs.push(dir);
            aways.push(dir.cross(up.vector()));
        }
        let count = corners_near.len();
        if count < 3 {
            ogeom_bail!(Construction, "a straight loop needs at least three edges");
        }
        // The loop's material side, measured once and applied to every edge:
        // the wire's own winding is not to be trusted for holes.
        let flip = {
            let mid = corners_near[0] + dirs[0] * (corners_near[0].distance(corners_near[1]) / 2.0);
            let scale = corners_near[0].distance(corners_near[1]);
            away_sign(model, profile, mid, aways[0], scale, tol)?
        };
        if flip < 0.0 {
            for a in &mut aways {
                *a = -*a;
            }
        }
        // Far corners: each is where the two neighbouring offset lines meet,
        // in the far plane.
        let mut corners_far: Vec<Point> = Vec::with_capacity(count);
        for i in 0..count {
            let prev = (i + count - 1) % count;
            let (d0, d1) = (dirs[prev], dirs[i]);
            let (a0, a1) = (aways[prev], aways[i]);
            let p0 = corners_near[i] + a0 * spread + vector;
            let p1 = corners_near[i] + a1 * spread + vector;
            let cross = d0.cross(d1);
            let m = cross.magnitude();
            let far = if m <= tol.angular() {
                // Collinear neighbours offset to the same line.
                p1
            } else {
                // Solve p0 + s d0 = p1 + t d1 in the loop's own plane.
                let w = p1 - p0;
                let s = w.cross(d1).dot(cross) / (m * m);
                p0 + d0 * s
            };
            corners_far.push(far);
        }
        for (i, far) in corners_far.iter().enumerate() {
            let next = corners_far[(i + 1) % count];
            let d = next - *far;
            if d.magnitude() <= tol.confusion() || d.dot(dirs[i]) <= 0.0 {
                ogeom_bail!(
                    Construction,
                    "the taper collapses the profile's loop over this height"
                );
            }
        }

        let near_vertices: Vec<Shape> = corners_near
            .iter()
            .map(|p| crate::build::make_vertex(model, *p).shape)
            .collect();
        let far_vertices: Vec<Shape> = corners_far
            .iter()
            .map(|p| crate::build::make_vertex(model, *p).shape)
            .collect();
        let segment =
            |model: &mut Model, from: (&Shape, Point), to: (&Shape, Point)| -> OgeomResult<Shape> {
                let line = ogeom_geom::LineCurve::segment(from.1, to.1, tol)?;
                let curve: Curve = line.into();
                let domain = curve.domain();
                Ok(crate::build::make_edge_between(model, curve, domain, from.0, to.0, tol)?.shape)
            };
        let mut near_edges = Vec::with_capacity(count);
        let mut far_edges = Vec::with_capacity(count);
        let mut rails = Vec::with_capacity(count);
        for i in 0..count {
            let next = (i + 1) % count;
            near_edges.push(segment(
                model,
                (&near_vertices[i], corners_near[i]),
                (&near_vertices[next], corners_near[next]),
            )?);
            far_edges.push(segment(
                model,
                (&far_vertices[i], corners_far[i]),
                (&far_vertices[next], corners_far[next]),
            )?);
            rails.push(segment(
                model,
                (&near_vertices[i], corners_near[i]),
                (&far_vertices[i], corners_far[i]),
            )?);
        }
        for (i, edge) in edges.iter().enumerate() {
            let next = (i + 1) % count;
            // The wall's own plane: through the near edge, leaning with the
            // rails. Its normal is the in-plane away tilted by the taper,
            // which faces off the material by construction.
            let outward = {
                let lean = aways[i] * taper.cos() - up.vector() * taper.sin();
                Direction::new(lean, tol)?
            };
            let wall_plane = ogeom_math::Plane::through(corners_near[i], outward);
            let mut reach = travel + 1.0_f64;
            for p in [
                corners_near[i],
                corners_near[next],
                corners_far[i],
                corners_far[next],
            ] {
                reach = reach.max(p.distance(corners_near[i]) * 2.0);
            }
            let surface: ogeom_geom::SurfaceGeometry =
                ogeom_geom::PlaneSurface::over(wall_plane, (-reach, reach), (-reach, reach))?
                    .into();
            // Counter-clockwise about the outward normal: along the near edge
            // where the loop keeps its material on the left, against it where
            // the loop runs the other way.
            let ring = if flip > 0.0 {
                vec![
                    near_edges[i].clone(),
                    rails[next].clone(),
                    far_edges[i].reversed(),
                    rails[i].reversed(),
                ]
            } else {
                vec![
                    rails[i].clone(),
                    far_edges[i].clone(),
                    rails[next].reversed(),
                    near_edges[i].reversed(),
                ]
            };
            let wall = crate::build::make_face_with_pcurves(model, surface, &[ring], tol)?.shape;
            model.set_derived(&wall, std::slice::from_ref(edge), roles::SWEEP_SIDE)?;
            history.generate(edge, wall.clone());
            roles_of.push((wall.clone(), edge.clone(), roles::SWEEP_SIDE));
            faces.push(wall);
        }
        // The caps keep the material on the left of each ring about the
        // travel.
        let walked = |ring: &[Shape]| -> Vec<Shape> {
            if flip > 0.0 {
                ring.to_vec()
            } else {
                ring.iter().rev().map(Shape::reversed).collect()
            }
        };
        near_wires.push(make_wire(model, &walked(&near_edges), tol)?.shape);
        far_wires.push(make_wire(model, &walked(&far_edges), tol)?.shape);
    }

    // Caps: the near one facing backwards, both rebuilt over the fresh rings
    // so every wall shares its vertices.
    let near_surface: ogeom_geom::SurfaceGeometry = {
        let base = ogeom_math::Plane::through(plane.origin(), up);
        ogeom_geom::PlaneSurface::over(base, (-1e6, 1e6), (-1e6, 1e6))?.into()
    };
    let far_surface: ogeom_geom::SurfaceGeometry = {
        let lifted = ogeom_math::Plane::through(plane.origin() + vector, up);
        ogeom_geom::PlaneSurface::over(lifted, (-1e6, 1e6), (-1e6, 1e6))?.into()
    };
    let bottom = crate::build::make_face(model, near_surface, &near_wires, tol)?
        .shape
        .reversed();
    let top = crate::build::make_face(model, far_surface, &far_wires, tol)?.shape;
    attach_cap_pcurves(model, &bottom, tol)?;
    attach_cap_pcurves(model, &top, tol)?;
    model.set_derived(&bottom, std::slice::from_ref(profile), roles::SWEEP_BOTTOM)?;
    model.set_derived(&top, std::slice::from_ref(profile), roles::SWEEP_TOP)?;
    history.generate(profile, top.clone());
    roles_of.push((bottom.clone(), profile.clone(), roles::SWEEP_BOTTOM));
    roles_of.push((top.clone(), profile.clone(), roles::SWEEP_TOP));
    faces.push(bottom);
    faces.push(top);

    let sewn = crate::sew(model, &faces, tol)?;
    if sewn.shells.len() != 1 || !crate::build::is_shell_closed(model, &sewn.shells[0])? {
        ogeom_bail!(Construction, "the tapered prism did not close");
    }
    // Sewing rebuilds every face it joins: each wall and cap the solid
    // holds keeps the role and source it was built with, and the history
    // runs on to it.
    for (built, from, role) in &roles_of {
        for sewn_face in sewn.history.modified(built) {
            model.set_derived(sewn_face, std::slice::from_ref(from), *role)?;
        }
    }
    let mut history = history.then(&sewn.history);
    let solid = make_solid(model, std::slice::from_ref(&sewn.shells[0]))?.shape;
    history.generate(profile, solid.clone());
    Ok(Built::new(solid, history))
}

/// The sign that points `candidate` away from the face's material at `at`,
/// probed against the face's own trim at a few scales of `scale`.
fn away_sign(
    model: &Model,
    face: &Shape,
    at: Point,
    candidate: Vector,
    scale: f64,
    tol: Tolerances,
) -> OgeomResult<f64> {
    for factor in [1e-3, 1e-2, 5e-2] {
        let eps = scale * factor;
        let deflection = ogeom_mesh::Deflection {
            chord: eps * 0.1,
            ..ogeom_mesh::Deflection::default()
        };
        for sign in [1.0_f64, -1.0] {
            let probe = at + candidate * (sign * eps);
            if crate::classify_on_face(model, face, probe, deflection, tol)?
                == crate::Containment::In
            {
                // Material on this side: away is the other one.
                return Ok(-sign);
            }
        }
    }
    ogeom_bail!(
        Construction,
        "cannot read which side of the profile the material is on"
    )
}

/// An edge's 3D curve where its occurrence stands, and its range there.
fn edge_geometry(
    model: &Model,
    edge: &Shape,
    tol: Tolerances,
) -> OgeomResult<(ogeom_geom::Curve, (f64, f64))> {
    let Some(placed) = crate::build::placed_edge_curve(model, edge, tol)? else {
        ogeom_bail!(Construction, "an edge has no curve");
    };
    Ok(placed)
}

/// Attach exact pcurves to every edge of a planar cap that lacks one.
fn attach_cap_pcurves(model: &mut Model, cap: &Shape, tol: Tolerances) -> OgeomResult<()> {
    let cap_id = {
        let Some(node) = model.node(cap) else {
            ogeom_bail!(Dangling, "the cap just built is not in this model");
        };
        let NodeData::Face(data) = node.data() else {
            ogeom_bail!(Construction, "the cap holds no face data");
        };
        data.surface
    };
    let Some(surface) = model.geometry().surface(cap_id).cloned() else {
        ogeom_bail!(Dangling, "the cap's surface is not in this model");
    };
    for edge in ogeom_topo::explore(model, cap, ogeom_topo::Filter::OfType(ShapeType::Edge))? {
        let held = model
            .node(&edge)
            .and_then(|n| n.data().as_edge())
            .is_some_and(|d| d.pcurve_for(cap_id, edge.location()).is_some());
        if held {
            continue;
        }
        let (curve, range) = crate::build::charted_edge_curve(model, &edge, tol)?;
        let Some(pcurve) = ogeom_intersect::exact_pcurve_of(&curve, &surface, tol) else {
            ogeom_bail!(Construction, "a cap edge has no closed-form pcurve");
        };
        let at = edge.location().clone();
        crate::build::attach_pcurve(model, &edge, pcurve, cap_id, at, range)?;
    }
    Ok(())
}

/// A face swept into a solid.
fn prism_over_face(
    model: &mut Model,
    rails: &mut Rails,
    walls: &mut Walls,
    face: &Shape,
    displacement: &Location,
    vector: Vector,
    tol: Tolerances,
) -> OgeomResult<Built> {
    // Which side of the profile the material lands on is decided by the sweep,
    // not by which way the profile was handed over. A profile facing against
    // the sweep does not describe a different solid (it describes the same one
    // from the other side), so it is turned round here and everything below
    // proceeds as if it had faced along all along.
    //
    // Left unturned, both end caps present the wrong side: the mesh still
    // closes and the shell is still closed, so nothing topological notices, and
    // the volume comes back short by twice the caps' contribution.
    let (_, normal) = crate::measure::face_normal(model, face, tol)?;
    let travel = vector.magnitude();
    let along = normal.dot(vector) / travel;
    if along.abs() <= tol.angular() {
        ogeom_bail!(
            Construction,
            "the sweep runs along the profile's own surface, so it encloses no \
             volume; a face swept within its own plane is not a solid"
        );
    }
    let profile = if along < 0.0 {
        face.reversed()
    } else {
        face.clone()
    };

    let mut history = History::new();
    let mut faces = Vec::new();

    // A closed wire on a plane bounds one region however it is walked, but a
    // wall's side is read off its edge's direction: walked clockwise about
    // the travel, an outer ring sweeps every wall facing into the material
    // while the caps face out, and the solid comes back inside out. Each
    // ring's turn about the travel is measured, the ring enclosing the most
    // is the outer one and must turn positively, every other a hole turning
    // the other way.
    let wires = model.children_of(&profile)?;
    let turns: Vec<f64> = wires
        .iter()
        .map(|w| wire_turn(model, w, vector, tol))
        .collect::<OgeomResult<_>>()?;
    let outer = turns
        .iter()
        .enumerate()
        .max_by(|a, b| {
            a.1.abs()
                .partial_cmp(&b.1.abs())
                .unwrap_or(core::cmp::Ordering::Equal)
        })
        .map_or(0, |(i, _)| i);
    // A ring walked against that is turned round in the profile itself, so
    // the caps and the walls built over it agree on which way each edge is
    // walked, and each wall faces out.
    let against: Vec<bool> = turns
        .iter()
        .enumerate()
        .map(|(i, turn)| turn * if i == outer { 1.0 } else { -1.0 } < 0.0)
        .collect();
    let profile = if against.contains(&true) {
        rewound(model, &profile, &against, tol)?
    } else {
        profile
    };
    let wires = model.children_of(&profile)?;
    for wire in &wires {
        let (sides, wire_history) =
            prism_over_wire(model, rails, walls, wire, displacement, vector, tol)?;
        history = history.then(&wire_history);
        faces.extend(sides);
    }

    // The near end faces backwards, because the solid is on the far side of it.
    // Getting this wrong makes a solid that is inside out along one face, and
    // the volume comes out short by exactly that face's contribution rather
    // than obviously wrong.
    let (bottom, top) = caps(model, &profile, tol)?;
    let bottom = bottom.reversed();
    let top = top.moved(displacement);
    model.set_derived(&bottom, std::slice::from_ref(face), roles::SWEEP_BOTTOM)?;
    model.set_derived(&top, std::slice::from_ref(face), roles::SWEEP_TOP)?;
    history.generate(face, top.clone());
    faces.push(bottom);
    faces.push(top);

    let shell = make_shell(model, &faces)?.shape;
    let solid = make_solid(model, std::slice::from_ref(&shell))?.shape;
    history.generate(face, solid.clone());
    Ok(Built::new(solid, history))
}

/// The two end caps of a sweep over `profile`, each a face node of its own
/// over the profile's rings, as the profile is placed and presented.
///
/// A node carries one identity, so caps sharing a node with each other or
/// with the profile would leave a single role for all of them: the last one
/// recorded.
fn caps(model: &mut Model, profile: &Shape, tol: Tolerances) -> OgeomResult<(Shape, Shape)> {
    let rings = vec![false; model.children_of(profile)?.len()];
    Ok((
        rewound(model, profile, &rings, tol)?,
        rewound(model, profile, &rings, tol)?,
    ))
}

/// `face` again with the rings `turned` walked the other way round: a face
/// of its own on the same surface, placed and presented as `face` is.
fn rewound(
    model: &mut Model,
    face: &Shape,
    turned: &[bool],
    tol: Tolerances,
) -> OgeomResult<Shape> {
    let Some(node) = model.node(face) else {
        ogeom_bail!(Dangling, "the profile is not in this model");
    };
    let Some(data) = node.data().as_face() else {
        ogeom_bail!(Construction, "the profile holds no face data");
    };
    let mut rebuilt = ogeom_topo::FaceData::new_in(data.surface, data.location.clone(), tol);
    rebuilt.tolerance = data.tolerance;
    let stored = node.children().to_vec();
    let mut wires = Vec::with_capacity(stored.len());
    for (wire, &turn) in stored.iter().zip(turned) {
        wires.push(if turn {
            walked_back(model, wire, tol)?
        } else {
            wire.clone()
        });
    }
    let built = model.add_face(rebuilt, &wires)?;
    Ok(built.moved(face.location()).oriented(face.orientation()))
}

/// Every face a wire sweeps out.
fn prism_over_wire(
    model: &mut Model,
    rails: &mut Rails,
    walls: &mut Walls,
    wire: &Shape,
    displacement: &Location,
    vector: Vector,
    tol: Tolerances,
) -> OgeomResult<(Vec<Shape>, History)> {
    let mut faces = Vec::new();
    let mut history = History::new();
    for edge in model.ordered_children_of(wire)? {
        let (face, edge_history) = walls.sweep(model, &edge, |model| {
            prism_over_edge(model, rails, &edge, displacement, vector, tol)
                .map(|(face, history)| (Some(face), history))
        })?;
        history = history.then(&edge_history);
        faces.extend(face);
    }
    if faces.is_empty() {
        ogeom_bail!(Construction, "a wire with no edges sweeps out nothing");
    }
    Ok((faces, history))
}

/// One edge swept into one face.
///
/// The face's surface is the extrusion of the edge's own 3D curve, so the
/// lateral surface is exact for whatever the edge was (a line gives a plane, an
/// arc gives a cylinder, a spline gives an extruded spline) rather than
/// everything becoming a plane through an approximation.
fn prism_over_edge(
    model: &mut Model,
    rails: &mut Rails,
    edge: &Shape,
    displacement: &Location,
    vector: Vector,
    tol: Tolerances,
) -> OgeomResult<(Shape, History)> {
    let Some(node) = model.node(edge) else {
        ogeom_bail!(Dangling, "edge is not in this model");
    };
    let NodeData::Edge(data) = node.data() else {
        ogeom_bail!(Construction, "edge node holds no edge data");
    };
    let Some(EdgeRepr::Curve3d { curve, range, .. }) = data.curve3d() else {
        ogeom_bail!(
            Construction,
            "an edge with no curve in space has no shape to sweep; a degenerate \
             edge sweeps out nothing and has to be handled by its face, not here"
        );
    };
    let Some(geometry) = model.geometry().curve(*curve).cloned() else {
        ogeom_bail!(Dangling, "curve is not in this model");
    };

    // The surface is built from the edge's curve *where the edge actually is*.
    // Built from the stored curve instead, every side wall of a profile that
    // has been placed lands back at the placement's origin, while its two ends
    // (the profile itself, at its own location) land correctly, so
    // the mesh comes apart along every lateral face at once.
    //
    // A placement may carry a uniform scale, and a scale rescales a curve's
    // parameter with it. The edge's range is in the stored curve's parameter
    // and the surface's `u` is in the placed one's, so the range is carried
    // across by where it sits in the domain rather than by its value: left
    // as it is where the domains agree, since an affine map across a line's
    // billion-wide domain moves it by that width's rounding.
    let placement = edge.transform(model.datums())?;
    let stored = geometry.domain();
    let geometry = geometry.transformed(&placement, tol)?;
    let placed = geometry.domain();
    let (lo, hi) = (
        ogeom_geom::carried(range.0, stored, placed),
        ogeom_geom::carried(range.1, stored, placed),
    );
    let travel = vector.magnitude();
    let direction = ogeom_math::Direction::new(vector, tol)?;
    // A straight profile edge sweeps a plane, and the plane is built so its
    // chart *is* the extrusion's (origin on the line, x along it, y along
    // the travel), so every pcurve below serves either surface unchanged.
    // Naming the plane it actually made is what lets the boolean's
    // same-domain resolution meet a prism wall as the plane it is.
    // The chart the pcurves below are written in is the extrusion's (`u`
    // the curve's own parameter, `v` the travel), and a canonical surface
    // whose chart differs carries a map from that chart to its own. A line
    // swept square to itself makes a plane whose chart *is* the
    // extrusion's; swept obliquely it makes a plane still, with the
    // extrusion's chart sheared onto the plane's orthonormal one, and every
    // pcurve below is a straight line between chart points, which a shear
    // keeps straight.
    let mut chart: ChartMap = Box::new(|p| p);
    // Whether the canonical surface's own normal points the other way from
    // the extrusion's (the curve's tangent crossed with the travel).
    let mut turned = false;
    let canonical: Option<ogeom_geom::SurfaceGeometry> = if let ogeom_geom::Curve::Line(line) =
        &geometry
        && let Ok(normal) =
            ogeom_math::Direction::new(line.axis().direction.vector().cross(vector), tol)
    {
        let axis = line.axis();
        let frame = ogeom_math::Frame::new(axis.location, normal, axis.direction, tol)?;
        let plane = ogeom_math::Plane::new(frame);
        // The extrusion's `v` is a distance along the unit travel; on the
        // plane it moves `shear` along the line and `rise` across it per
        // unit of that distance.
        let along = axis.direction.vector();
        let across = frame.y().vector();
        let (shear, rise) = (
            direction.vector().dot(along),
            direction.vector().dot(across),
        );
        if shear.abs() > tol.angular() {
            chart = Box::new(move |(u, v): (f64, f64)| (u + v * shear, v * rise));
        }
        let margin = (hi - lo).abs().max(travel) * 0.1 + 1.0;
        let (u_lo, u_hi) = (lo.min(hi), lo.max(hi));
        let u_min = u_lo + travel * shear.min(0.0);
        let u_max = u_hi + travel * shear.max(0.0);
        Some(
            ogeom_geom::PlaneSurface::over(
                plane,
                (u_min - margin, u_max + margin),
                (-margin, travel * rise + margin),
            )?
            .into(),
        )
    } else if let ogeom_geom::Curve::Circle(c) = &geometry
        && !c.is_reversed()
        && c.circle()
            .frame()
            .z()
            .vector()
            .dot(direction.vector())
            .abs()
            >= 1.0 - tol.angular()
    {
        // A circular profile edge swept along its own axis is a cylinder,
        // and on the circle's own frame the chart *is* the extrusion's
        // (u the circle's angle, v the travel), so the pcurves below serve
        // either surface unchanged, and the boolean's same-domain
        // resolution meets a prism wall as the cylinder it is. Swept
        // against its axis (a tool pushed down through a block), or where
        // the circle's frame is left-handed (mirrored), it is the cylinder
        // on the right-handed frame turned to the travel. That frame's
        // angle runs the way the circle's does where the circle turns about
        // the travel (`x × y` along it), and otherwise the other way round:
        // the chart maps `u` to a turn less `u`.
        let circle = c.circle();
        let right = circle.frame().handedness() == ogeom_math::Handedness::Right;
        let spin = circle.frame().z().vector() * circle.frame().handedness().sign();
        let frame = if right && spin.dot(direction.vector()) > 0.0 {
            circle.frame()
        } else if spin.dot(direction.vector()) > 0.0 {
            ogeom_math::Frame::new(circle.centre(), direction, circle.frame().x(), tol)?
        } else {
            chart = Box::new(|(u, v): (f64, f64)| (core::f64::consts::TAU - u, v));
            // The extrusion's normal, the tangent crossed with a travel
            // against the axis, points in; the cylinder's points out.
            turned = true;
            ogeom_math::Frame::new(circle.centre(), direction, circle.frame().x(), tol)?
        };
        let margin = travel * 0.1 + 1.0;
        Some(
            ogeom_geom::CylinderSurface::new(
                ogeom_math::Cylinder::new(frame, circle.radius(), tol)?,
                (-margin, travel + margin),
            )?
            .into(),
        )
    } else {
        None
    };
    let surface = model.geometry_mut().add_surface(match canonical {
        Some(exact) => exact,
        None => ExtrusionSurface::new(geometry, direction, travel)?.into(),
    });

    // The extrusion's `u` is the *curve's* own parameter, and the curve does
    // not care which way the wire walks it. The face is built over the
    // curve's own direction, its rails standing at `u = lo` and `u = hi`,
    // and a reversed occurrence only decides which side it presents.
    let reversed = edge.orientation() == Orientation::Reversed;

    // The four sides of the extrusion's parameter rectangle: the edge along the
    // bottom, the same edge displaced along the top, and the two vertical rails
    // its endpoints sweep out.
    let bottom = edge.oriented(Orientation::Forward);
    let top = bottom.moved(displacement);
    let walk_start = rail(model, rails, edge, displacement, vector, false, tol)?;
    let walk_end = rail(model, rails, edge, displacement, vector, true, tol)?;
    let (low_rail, high_rail) = if reversed {
        (walk_end, walk_start)
    } else {
        (walk_start, walk_end)
    };

    pcurve(
        model,
        &bottom,
        surface,
        chart((lo, 0.0)),
        chart((hi, 0.0)),
        tol,
    )?;
    pcurve(
        model,
        &top,
        surface,
        chart((lo, travel)),
        chart((hi, travel)),
        tol,
    )?;
    // The ring runs counter-clockwise in the extrusion's chart: along the
    // bottom, up the rail at `hi`, back along the top, down the rail at
    // `lo`. A chart turned the other way round runs it backward, so the
    // surface's own chart always sees it counter-clockwise.
    let (up, down) = if turned { (lo, hi) } else { (hi, lo) };
    if low_rail.is_same(&high_rail) {
        // A closed profile edge (a full circle) starts and ends at one
        // vertex, so its two rails are one edge appearing at both `u = lo` and
        // `u = hi`. That is a seam, and it needs both pcurves: giving it one
        // would leave the face's boundary running up the same side twice and
        // enclosing nothing. The ring walks it up where it climbs and down
        // where it descends.
        seam_pcurves(
            model,
            &low_rail,
            surface,
            (chart((up, 0.0)), chart((up, travel))),
            (chart((down, 0.0)), chart((down, travel))),
            tol,
        )?;
    } else {
        pcurve(
            model,
            &low_rail,
            surface,
            chart((lo, 0.0)),
            chart((lo, travel)),
            tol,
        )?;
        pcurve(
            model,
            &high_rail,
            surface,
            chart((hi, 0.0)),
            chart((hi, travel)),
            tol,
        )?;
    }

    let ring = if turned {
        [
            low_rail.clone(),
            top.clone(),
            high_rail.reversed(),
            bottom.reversed(),
        ]
    } else {
        [
            bottom.clone(),
            high_rail.clone(),
            top.reversed(),
            low_rail.reversed(),
        ]
    };
    let boundary = make_wire(model, &ring, tol)?.shape;
    let built = make_face_on(model, surface, std::slice::from_ref(&boundary), tol)?.shape;

    // The extrusion's normal is the curve's tangent crossed with the sweep, so
    // it follows the *curve* and not the wire's walk of it. An edge the wire
    // walks backwards therefore makes a face whose default side points into the
    // solid, and the occurrence has to be reversed to present the other one;
    // reversed, it walks the edge as the wire does. Every profile with a mixed
    // wire (four of a box's six faces) has some of each, so this cannot be
    // decided once for the profile.
    let face = if reversed != turned {
        built.reversed()
    } else {
        built
    };
    model.set_derived(&face, std::slice::from_ref(edge), roles::SWEEP_SIDE)?;

    let mut history = History::new();
    // Both, not either. The edge survives as the bottom of the prism *and*
    // makes the lateral face; recording only one is how a reference to "that
    // edge" or to "the face from that edge" ends up resolving to nothing.
    history.generate(edge, face.clone());
    history.generate(edge, edge.moved(displacement));
    Ok((face, history))
}

/// The turn a revolution makes, carried down to every entity it builds.
struct Turn {
    /// What it turns about.
    axis: Axis,
    /// How far, in radians.
    angle: f64,
    /// Whether the turn closes on itself, so the two ends are one seam rather
    /// than two faces.
    full: bool,
    /// Where the far end sits. The identity for a full turn, because there is
    /// no far end; it is the near end again.
    displacement: Location,
}

/// Revolve a shape about `axis`, through `angle` radians.
///
/// A face becomes a solid, a wire becomes a shell, an edge becomes a face:
/// the same rule as [`make_prism`], turning instead of travelling. A full turn
/// closes on itself: its two ends are the *same* profile, meeting along a seam,
/// which is the topology [`make_cylinder`](crate::make_cylinder) produces for
/// the identical solid. A partial turn has two distinct ends and caps them.
///
/// A shell or compound of faces sweeps as [`make_prism`] sweeps one: a solid
/// per face, glued into a compsolid along the walls their shared edges turn
/// out. Its faces must lie in one plane through the axis, all on one side of
/// it.
///
/// The seam is not an implementation detail to be avoided. Building a full turn
/// as two half-turns would sidestep it and give a different face count for the
/// same solid, and a boolean later has to split along seams like any other
/// edge.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if the angle is
/// not in `(0, 2pi]`, if the shape is of a kind that cannot be swept, if an
/// edge of the profile has no 3D curve, if the profile meets the axis anywhere
/// but at its ends (it would sweep through itself), or if the profile lies in
/// a surface the turn runs along, which encloses no volume.
pub fn make_revolution(
    model: &mut Model,
    profile: &Shape,
    axis: Axis,
    angle: f64,
    tol: Tolerances,
) -> OgeomResult<Built> {
    if !angle.is_finite() || angle <= tol.angular() || angle > TAU + tol.angular() {
        ogeom_bail!(
            Construction,
            "a revolution turns through (0, 2pi]; {angle} does not"
        );
    }
    let angle = angle.min(TAU);
    let full = TAU - angle <= tol.angular();
    model.begin_operation();

    let turn = Turn {
        axis,
        angle,
        full,
        // One datum for the whole turn, so every entity at the far end shares a
        // single placement, and none at all for a full turn, whose far end is
        // its near end.
        displacement: if full {
            Location::identity()
        } else {
            Location::of(model.add_datum(Transform::rotation(axis, angle)))
        },
    };

    let baked = unmirrored(model, profile, tol)?;
    let profile = baked.as_ref().map_or(profile, |b| &b.shape);
    let rails = &mut Rails::default();
    let built = match model.kind_of(profile)? {
        ShapeType::Face => {
            revolution_over_face(model, rails, &mut Walls::default(), profile, &turn, tol)
        }
        ShapeType::Shell | ShapeType::Compound => {
            let faces = regions::profile_faces(model, profile)?;
            for face in &faces {
                if turn.full {
                    crate::build::trimmed_where_bare(model, face, tol)?;
                } else {
                    crate::build::trimmed_or_fitted_where_bare(model, face, tol)?;
                }
            }
            if faces.len() > 1 {
                let plane = regions::one_plane(model, &faces, tol)?;
                regions::beside_axis(model, &faces, plane, axis, tol)?;
                regions::apart(model, &faces, tol)?;
            }
            regions::swept_regions(model, profile, &faces, |model, walls, face| {
                revolution_over_face(model, rails, walls, face, &turn, tol)
            })
        }
        ShapeType::Wire => {
            let (faces, history) =
                revolution_over_wire(model, rails, &mut Walls::default(), profile, &turn, tol)?;
            let shell = make_shell(model, &faces)?.shape;
            Ok(Built::new(shell, history))
        }
        ShapeType::Edge => {
            let (face, history) = revolution_over_edge(model, rails, profile, &turn, tol)?;
            let Some(face) = face else {
                ogeom_bail!(
                    Construction,
                    "an edge lying along the axis turns onto itself and sweeps \
                     out no face"
                );
            };
            Ok(Built::new(face, history))
        }
        other => ogeom_bail!(
            Construction,
            "a {other:?} cannot be revolved into anything; revolve an edge, a \
             wire, a face, or a shell or compound of faces"
        ),
    }?;
    after_bake(model, baked, built)
}

/// A face revolved into a solid.
fn revolution_over_face(
    model: &mut Model,
    rails: &mut Rails,
    walls: &mut Walls,
    face: &Shape,
    turn: &Turn,
    tol: Tolerances,
) -> OgeomResult<Built> {
    // A full turn keeps no end, so nothing of it needs a trim where no
    // closed form gives one; a partial turn keeps the profile as both.
    if turn.full {
        crate::build::trimmed_where_bare(model, face, tol)?;
    } else {
        crate::build::trimmed_or_fitted_where_bare(model, face, tol)?;
    }
    // The same question the prism asks, with the sweep direction read off the
    // turn: at the profile, revolving moves it along the tangent to its circle
    // about the axis, so that tangent is what its normal is compared against.
    let (point, normal) = crate::measure::face_normal(model, face, tol)?;
    let tangent = turn
        .axis
        .direction
        .cross_with(point - turn.axis.project(point));
    let reach = tangent.magnitude();
    if reach <= tol.confusion() {
        ogeom_bail!(
            Construction,
            "the profile sits on the axis, so revolving it sweeps out nothing"
        );
    }
    let along = normal.dot(tangent) / reach;
    if along.abs() <= tol.angular() {
        ogeom_bail!(
            Construction,
            "the turn runs along the profile's own surface, so it encloses no \
             volume; a face revolved within its own plane is not a solid"
        );
    }
    // The caps face the way the profile's surface does, turned to face
    // along the sweep as the prism's do.
    let profile = if along < 0.0 {
        face.reversed()
    } else {
        face.clone()
    };
    // Each wall's material side follows its wire's walk, so the walks are
    // measured from the traversal itself, as each loop's area vector against
    // the sweep tangent, as the prism measures them. The face's stated
    // normal cannot answer this: it speaks the carrier's chart, and one loop
    // reads as either hand depending on which way the chart was laid down.
    // The loop enclosing the most is the outline and must turn positively,
    // every other a hole turning the other way; a loop wound against its
    // role is turned round in the profile itself, so the caps and the walls
    // agree on which way each edge is walked.
    let wires = model.children_of(&profile)?;
    if wires.is_empty() {
        ogeom_bail!(Construction, "the profile has no boundary to revolve");
    }
    let turns: Vec<f64> = wires
        .iter()
        .map(|w| wire_turn(model, w, tangent, tol))
        .collect::<OgeomResult<_>>()?;
    let outer = turns
        .iter()
        .enumerate()
        .max_by(|a, b| {
            a.1.abs()
                .partial_cmp(&b.1.abs())
                .unwrap_or(core::cmp::Ordering::Equal)
        })
        .map_or(0, |(i, _)| i);
    let against: Vec<bool> = turns
        .iter()
        .enumerate()
        .map(|(i, turn)| turn * if i == outer { 1.0 } else { -1.0 } < 0.0)
        .collect();
    let profile = if against.contains(&true) {
        rewound(model, &profile, &against, tol)?
    } else {
        profile
    };

    let mut history = History::new();
    let mut faces = Vec::new();
    for wire in &model.children_of(&profile)? {
        let (sides, wire_history) = revolution_over_wire(model, rails, walls, wire, turn, tol)?;
        history = history.then(&wire_history);
        faces.extend(sides);
    }

    if turn.full {
        // A full turn has no ends. The profile is an interior cross-section of
        // the result, not a face of it, so it is *deleted*, while still
        // generating everything its edges and vertices swept out. Reporting it
        // as surviving would leave a reference resolving to a face that is not
        // on the solid.
        history.delete(face);
    } else {
        let (bottom, top) = caps(model, &profile, tol)?;
        let bottom = bottom.reversed();
        let top = top.moved(&turn.displacement);
        model.set_derived(&bottom, std::slice::from_ref(face), roles::SWEEP_BOTTOM)?;
        model.set_derived(&top, std::slice::from_ref(face), roles::SWEEP_TOP)?;
        history.generate(face, top.clone());
        faces.push(bottom);
        faces.push(top);
    }

    let shell = make_shell(model, &faces)?.shape;
    let solid = make_solid(model, std::slice::from_ref(&shell))?.shape;
    history.generate(face, solid.clone());
    Ok(Built::new(solid, history))
}

/// Every face a wire revolves out.
fn revolution_over_wire(
    model: &mut Model,
    rails: &mut Rails,
    walls: &mut Walls,
    wire: &Shape,
    turn: &Turn,
    tol: Tolerances,
) -> OgeomResult<(Vec<Shape>, History)> {
    let mut faces = Vec::new();
    let mut history = History::new();
    for edge in model.ordered_children_of(wire)? {
        let (face, edge_history) = walls.sweep(model, &edge, |model| {
            revolution_over_edge(model, rails, &edge, turn, tol)
        })?;
        history = history.then(&edge_history);
        // An edge lying along the axis turns onto itself. It contributes no
        // face, which is what makes a rectangle with one side on the axis
        // revolve into a cylinder (three faces) rather than into a cylinder
        // with a fourth face of no area down its middle.
        faces.extend(face);
    }
    if faces.is_empty() {
        ogeom_bail!(
            Construction,
            "the whole wire lies along the axis, so it revolves out nothing"
        );
    }
    Ok((faces, history))
}

/// One edge revolved into one face.
///
/// The rectangle is transposed from the prism's: a revolution's `u` is the
/// angle turned and its `v` is the generating curve's own parameter, so the
/// profile edge runs up the *sides* of the parameter rectangle and the circles
/// its endpoints sweep run across the top and bottom.
fn revolution_over_edge(
    model: &mut Model,
    rails: &mut Rails,
    edge: &Shape,
    turn: &Turn,
    tol: Tolerances,
) -> OgeomResult<(Option<Shape>, History)> {
    let Some(node) = model.node(edge) else {
        ogeom_bail!(Dangling, "edge is not in this model");
    };
    let NodeData::Edge(data) = node.data() else {
        ogeom_bail!(Construction, "edge node holds no edge data");
    };
    let Some(EdgeRepr::Curve3d { curve, range, .. }) = data.curve3d() else {
        ogeom_bail!(
            Construction,
            "an edge with no curve in space has no shape to revolve; a \
             degenerate edge sweeps out nothing and has to be handled by its \
             face, not here"
        );
    };
    let Some(geometry) = model.geometry().curve(*curve).cloned() else {
        ogeom_bail!(Dangling, "curve is not in this model");
    };

    // As for the prism: the surface is the curve where the edge actually is,
    // and the range is carried across the placement's effect on the parameter.
    let placement = edge.transform(model.datums())?;
    let stored = geometry.domain();
    let geometry = geometry.transformed(&placement, tol)?;
    let placed = geometry.domain();
    let (lo, hi) = (
        ogeom_geom::carried(range.0, stored, placed),
        ogeom_geom::carried(range.1, stored, placed),
    );
    if axis_relation(&geometry, (lo, hi), turn.axis, tol)? == AxisRelation::On {
        return Ok((None, History::new()));
    }

    // A profile line perpendicular to the axis stays at one height as it
    // turns: the face it sweeps is a region of a *plane*, and naming that
    // plane, rather than dressing it as a revolution with a polar chart, a
    // seam and a degenerate centre edge, is what lets a revolved rectangle
    // match `make_cylinder` face for face and edge for edge.
    if let ogeom_geom::Curve::Line(line) = &geometry
        && line
            .axis()
            .direction
            .vector()
            .dot(turn.axis.direction.vector())
            .abs()
            <= tol.angular()
    {
        return flat_revolution(model, rails, edge, &geometry, (lo, hi), turn, tol);
    }

    // Which ends of the range stand on the axis, read off the vertices as
    // their rails read them ([`revolved_rail`]): a degenerate rail there.
    let reversed = edge.orientation() == Orientation::Reversed;
    let poles = match crate::build::edge_vertices(model, edge)? {
        Some((start, end)) => {
            let (start, end) = (
                on_axis(model, &start, turn, tol)?,
                on_axis(model, &end, turn, tol)?,
            );
            if reversed { (end, start) } else { (start, end) }
        }
        None => (false, false),
    };
    let canonical = canonical_revolution(&geometry, (lo, hi), poles, turn, tol)?;

    // Where the profile runs *against* the chart's own `v`, the canonical
    // surface's normal is the revolution's reversed. A rectangular profile has
    // one such side and one of the other, so both occur in a single ring and
    // the face's own flag has to absorb it.
    let opposed = canonical
        .as_ref()
        .is_some_and(|(_, (chart_lo, chart_hi))| chart_hi < chart_lo);
    let (lo, hi) = canonical.as_ref().map_or((lo, hi), |&(_, chart)| chart);
    let surface = match canonical {
        Some((exact, _)) => model.geometry_mut().add_surface(exact),
        None => model.geometry_mut().add_surface(
            ogeom_geom::RevolutionSurface::new(geometry, turn.axis, turn.angle)?.into(),
        ),
    };

    let (v_start, v_end) = if reversed { (hi, lo) } else { (lo, hi) };
    let (near, far) = (0.0, turn.angle);
    // Whether the walk runs down the chart's `v`: the ring is then walked
    // the other way round, so the chart always sees it counter-clockwise.
    let descending = reversed != opposed;

    // The circles the two ends sweep. A full turn brings each back to where it
    // started, so it is one closed edge; a partial turn leaves an arc between
    // the endpoint and its rotated copy.
    let start_rail = revolved_rail(model, rails, edge, turn, false, tol)?;
    let end_rail = revolved_rail(model, rails, edge, turn, true, tol)?;

    if start_rail.is_same(&end_rail) {
        // A closed profile edge (revolving a circle makes a torus) returns to
        // one vertex, so its two rails are one edge bounding the face across
        // both the bottom and the top of the parameter rectangle. That is a
        // seam in `v`, and it needs both pcurves for the same reason a seam in
        // `u` does. The ring walks it forward where it runs with the turn.
        let (forward, backward) = if descending {
            (v_end, v_start)
        } else {
            (v_start, v_end)
        };
        seam_pcurves(
            model,
            &start_rail,
            surface,
            ((near, forward), (far, forward)),
            ((near, backward), (far, backward)),
            tol,
        )?;
    } else {
        pcurve(
            model,
            &start_rail,
            surface,
            (near, v_start),
            (far, v_start),
            tol,
        )?;
        pcurve(model, &end_rail, surface, (near, v_end), (far, v_end), tol)?;
    }

    // The profile edge itself runs up the sides. Both pcurves follow the
    // curve's own parameterization, `lo` to `hi`, because a pcurve describes
    // the edge and not the wire's walk of it.
    let displaced = edge.moved(&turn.displacement);
    if turn.full {
        // The two sides are one edge appearing twice, at `u = 0` and at
        // `u = 2pi`. Which pcurve applies is decided by the occurrence's
        // orientation: the ring below walks the edge's own direction up the
        // far side and down the near one, or the other way round where it
        // runs backward.
        let (forward, reversed_side) = if reversed != descending {
            (near, far)
        } else {
            (far, near)
        };
        seam_pcurves(
            model,
            edge,
            surface,
            ((forward, lo), (forward, hi)),
            ((reversed_side, lo), (reversed_side, hi)),
            tol,
        )?;
    } else {
        pcurve(model, edge, surface, (near, lo), (near, hi), tol)?;
        pcurve(model, &displaced, surface, (far, lo), (far, hi), tol)?;
    }

    // Round the rectangle: across the bottom in the direction of the turn, up
    // the far side of the profile, back across the top, down the near side;
    // where the walk runs down the chart, the same ring the other way round.
    let ring = if descending {
        [
            edge.clone(),
            end_rail.clone(),
            displaced.reversed(),
            start_rail.reversed(),
        ]
    } else {
        [
            start_rail.clone(),
            displaced.clone(),
            end_rail.reversed(),
            edge.reversed(),
        ]
    };
    let boundary = make_wire(model, &ring, tol)?.shape;
    let built = make_face_on(model, surface, std::slice::from_ref(&boundary), tol)?.shape;

    // A revolution's normal is the *turn's* tangent crossed with the curve's,
    // because the angle is `u` and the curve is `v`. The prism's is the other
    // way round, so the two disagree by a sign for the same walk, and an
    // occurrence the wire walks forwards is the one that has to be reversed
    // here. It is not the surface that decides which side is material; it is
    // which way the profile's wire goes round.
    //
    // A cylinder's `v` climbs with the axis whichever way the profile ran, so
    // where the two disagree the chart's normal is the revolution's reversed
    // and this flag carries the difference.
    let face = if reversed != opposed {
        built
    } else {
        built.reversed()
    };
    model.set_derived(&face, std::slice::from_ref(edge), roles::SWEEP_SIDE)?;

    let mut history = History::new();
    // Both, not either, as for the prism. The edge makes the lateral face
    // *and* survives: on a partial turn as the far side, and on a full turn as
    // the seam, which is the same edge occurring twice on one face rather than
    // an edge that ceased to exist.
    history.generate(edge, face.clone());
    if !turn.full {
        history.generate(edge, displaced);
    }
    Ok((Some(face), history))
}

/// The surface a profile sweeps, named where the vocabulary has a name for
/// it, with the profile's range carried into that surface's own `v`.
///
/// Named because a revolution is a surface nothing has a closed form for:
/// no intersection answers `Same` for one, so a revolved body can
/// never melt against the cylinder or cone or torus it *is*, and every
/// surface meeting it has to be marched into a fitted curve where an exact
/// section was available.
///
/// Each frame below is built so the chart *is* the revolution's (`u` stays
/// the angle turned from the profile's own meridian), so only `v` moves, and
/// it moves affinely, which is what lets the straight pcurves the caller
/// writes stay straight. The returned pair is the profile's own `(lo, hi)`
/// read in that `v`; `hi < lo` says the profile runs against the chart, which
/// the caller folds into the face's orientation.
///
/// A profile perpendicular to the axis is not here: it sweeps a plane, and
/// [`flat_revolution`] owns that case because it builds a different face.
fn canonical_revolution(
    geometry: &ogeom_geom::Curve,
    (lo, hi): (f64, f64),
    poles: (bool, bool),
    turn: &Turn,
    tol: Tolerances,
) -> OgeomResult<Option<(ogeom_geom::SurfaceGeometry, (f64, f64))>> {
    let axis = turn.axis;
    let along = axis.direction.vector();
    let radius_of = |p: Point| p - axis.project(p);
    match geometry {
        // A straight profile sweeps a cylinder where it runs parallel to the
        // axis and a cone where it leans. Both carry `v` to height along the
        // axis, and the lean is the only difference between them.
        ogeom_geom::Curve::Line(_) => {
            let (p_lo, p_hi) = (geometry.point_at(lo, tol)?, geometry.point_at(hi, tol)?);
            let (h_lo, h_hi) = (
                (p_lo - axis.location).dot(along),
                (p_hi - axis.location).dot(along),
            );
            let rise = h_hi - h_lo;
            if rise.abs() <= tol.confusion() {
                return Ok(None);
            }
            let (r_lo, r_hi) = (radius_of(p_lo).magnitude(), radius_of(p_hi).magnitude());
            // The radial direction is the profile's own meridian, taken from
            // whichever end stands off the axis: a cone's apex end has none.
            let stem = if r_lo > r_hi { p_lo } else { p_hi };
            let Ok(radial) = Direction::new(radius_of(stem), tol) else {
                return Ok(None);
            };
            let slope = (r_hi - r_lo) / rise;
            if slope.abs() <= tol.angular() {
                let frame = Frame::new(axis.location, axis.direction, radial, tol)?;
                let margin = rise.abs() * 0.1 + 1.0;
                let surface = ogeom_geom::CylinderSurface::new(
                    ogeom_math::Cylinder::new(frame, r_lo, tol)?,
                    (h_lo.min(h_hi) - margin, h_lo.max(h_hi) + margin),
                )?;
                return Ok(Some((surface.into(), (h_lo, h_hi))));
            }
            // The cone is measured from where the profile's own low end
            // stands, so its reference radius is one the profile states and
            // cannot come out negative.
            let base = axis.project(p_lo);
            let frame = Frame::new(base, axis.direction, radial, tol)?;
            let cone = ogeom_math::Cone::new(frame, r_lo, slope.atan(), tol)?;
            let (v_lo, v_hi) = (0.0_f64, rise);
            let margin = rise.abs() * 0.1 + 1.0;
            // The window stops at the apex. Past it the radius would come back
            // negative, which is the *other* nappe: a second surface wearing
            // this one's name, and nothing downstream expects to meet it.
            let apex = -r_lo / slope;
            let (mut low, mut high) = (v_lo.min(v_hi) - margin, v_lo.max(v_hi) + margin);
            if slope > 0.0 {
                low = low.max(apex);
            } else {
                high = high.min(apex);
            }
            let surface = ogeom_geom::ConeSurface::new(cone, (low, high))?;
            Ok(Some((surface.into(), (v_lo, v_hi))))
        }
        // A circle in a meridian plane sweeps a torus, whose `v` is the angle
        // round the tube. The circle's own parameter is an angle too, so the
        // two differ by a turn and possibly a sign; affine either way.
        ogeom_geom::Curve::Circle(c) => {
            let circle = c.circle();
            let (centre, normal) = (circle.frame().origin(), circle.frame().z().vector());
            let offset = radius_of(centre);
            let (major, minor) = (offset.magnitude(), circle.radius());
            // In a meridian plane to within the angle and, at the circle's
            // reach, the distance: tilted past either, its points leave the
            // meridian the profile edge's chart line stands on.
            let tilt = normal.dot(along).abs();
            if tilt <= tol.angular() && tilt * minor <= tol.confusion() && major <= tol.confusion()
            {
                return sphere_revolution(geometry, minor, centre, (lo, hi), poles, turn, tol);
            }
            // The circle's plane must contain the axis (its normal square to
            // the axis and to the offset), or the sweep is no torus. A tube
            // that reaches its own axis is a spindle, which this vocabulary
            // does not name and the revolution still describes.
            if normal.dot(along).abs() > tol.angular()
                || normal.dot(offset).abs() > tol.confusion()
                || major <= minor + tol.confusion()
            {
                return Ok(None);
            }
            let Ok(radial) = Direction::new(offset, tol) else {
                return Ok(None);
            };
            let frame = Frame::new(axis.project(centre), axis.direction, radial, tol)?;
            let torus = ogeom_math::Torus::new(frame, major, minor, tol)?;

            // Where the profile's parameter stands round the tube, and which
            // way it runs: `v = atan2(z, radial)` about the tube's centre, so
            // the sense is the sign of that angle's derivative.
            let (at, tangent) = (geometry.point_at(lo, tol)?, geometry.d1_at(lo, tol)?);
            let spoke = at - centre;
            let (a, b) = (spoke.dot(radial.vector()), spoke.dot(along));
            let (da, db) = (tangent.dot(radial.vector()), tangent.dot(along));
            let v_lo = b.atan2(a);
            let sense = a.mul_add(db, -(b * da));
            if sense.abs() <= tol.confusion() {
                return Ok(None);
            }
            let v_hi = (hi - lo).copysign(sense) + v_lo;
            Ok(Some((
                ogeom_geom::TorusSurface::new(torus).into(),
                (v_lo, v_hi),
            )))
        }
        _ => Ok(None),
    }
}

/// The sphere a circle in a meridian plane, centred on the axis, sweeps,
/// with the profile's range read in its latitude: `v = atan2(z, radial)`
/// about the centre, which the circle's angle moves by a turn and possibly
/// a sign, as round a torus's tube. The sphere's frame takes the profile's
/// own meridian for its `x`, so its longitude is the angle turned. An end
/// on the axis (`poles`, read as its rail reads it) takes its pole's
/// latitude exactly. `None` where the profile leaves that half of its
/// meridian plane (its latitudes past a pole), where it turns too little
/// round the centre to read its sense, or where an end off the axis stands
/// within the angular tolerance of a pole: no one longitude then charts it,
/// or the chart cannot tell that end from the pole.
fn sphere_revolution(
    geometry: &ogeom_geom::Curve,
    radius: f64,
    centre: Point,
    (lo, hi): (f64, f64),
    poles: (bool, bool),
    turn: &Turn,
    tol: Tolerances,
) -> OgeomResult<Option<(ogeom_geom::SurfaceGeometry, (f64, f64))>> {
    use core::f64::consts::FRAC_PI_2;
    let axis = turn.axis;
    let along = axis.direction.vector();
    let centre = axis.project(centre);
    let middle = geometry.point_at(0.5 * (lo + hi), tol)?;
    let Ok(radial) = Direction::new(middle - axis.project(middle), tol) else {
        return Ok(None);
    };
    let (at, tangent) = (geometry.point_at(lo, tol)?, geometry.d1_at(lo, tol)?);
    let spoke = at - centre;
    let (a, b) = (spoke.dot(radial.vector()), spoke.dot(along));
    let (da, db) = (tangent.dot(radial.vector()), tangent.dot(along));
    // The spoke and the tangent are each the radius long: their cross
    // product is the sine of the angle between them, times the radius
    // squared.
    let sense = a.mul_add(db, -(b * da));
    if (sense / (radius * radius)).abs() <= tol.angular() {
        return Ok(None);
    }
    let v_lo = b.atan2(a);
    let v_hi = (hi - lo).copysign(sense) + v_lo;
    // The latitudes are exact up to rounding: past a pole by more than the
    // angular tolerance the profile has crossed the axis.
    if v_lo.min(v_hi) < -FRAC_PI_2 - tol.angular() || v_lo.max(v_hi) > FRAC_PI_2 + tol.angular() {
        return Ok(None);
    }
    // An end on the axis sweeps a degenerate rail, which the chart holds
    // at the pole's latitude exactly; the sum above can round an ulp short
    // of it, which leaves the pole a hair outside the face. An end off the
    // axis sweeps a circle, which a latitude within the angular tolerance
    // of the pole's does not chart apart from it.
    let at_pole = |v: f64, on_axis: bool| {
        if on_axis {
            Some(FRAC_PI_2.copysign(v))
        } else if FRAC_PI_2 - v.abs() <= tol.angular() {
            None
        } else {
            Some(v)
        }
    };
    let (Some(v_lo), Some(v_hi)) = (at_pole(v_lo, poles.0), at_pole(v_hi, poles.1)) else {
        return Ok(None);
    };
    let frame = Frame::new(centre, axis.direction, radial, tol)?;
    let sphere = ogeom_math::Sphere::new(frame, radius, tol)?;
    Ok(Some((
        ogeom_geom::SphereSurface::new(sphere).into(),
        (v_lo, v_hi),
    )))
}

/// The planar face a radial profile line sweeps: a disc, an annulus or a
/// pie, on the plane it actually turns in.
fn flat_revolution(
    model: &mut Model,
    rails: &mut Rails,
    edge: &Shape,
    geometry: &ogeom_geom::Curve,
    range: (f64, f64),
    turn: &Turn,
    tol: Tolerances,
) -> OgeomResult<(Option<Shape>, History)> {
    use ogeom_geom::Curve3d as _;
    let (lo, hi) = range;
    let axis_dir = turn.axis.direction;
    let at = geometry.point_at(lo, tol)?;
    let height = (at - turn.axis.location).dot(axis_dir.vector());
    let foot = turn.axis.location + axis_dir.vector() * height;
    let radius_of = |p: ogeom_math::Point| (p - foot).magnitude();
    let far = geometry.point_at(hi, tol)?;
    let reach = radius_of(at).max(radius_of(far)) * 2.0 + 1.0;
    let plane = ogeom_math::Plane::new(ogeom_math::Frame::about(foot, axis_dir));
    let plane_surface: ogeom_geom::SurfaceGeometry =
        ogeom_geom::PlaneSurface::over(plane, (-reach, reach), (-reach, reach))?.into();
    let surface = model.geometry_mut().add_surface(plane_surface.clone());

    let start_rail = revolved_rail(model, rails, edge, turn, false, tol)?;
    let end_rail = revolved_rail(model, rails, edge, turn, true, tol)?;
    let is_degenerate = |model: &Model, e: &Shape| -> bool {
        model
            .node(e)
            .and_then(|n| n.data().as_edge())
            .is_some_and(|d| d.curve3d().is_none())
    };

    // Exact Cartesian pcurves for whichever edges bound the face: a polar
    // chart's degenerate centre has no place here.
    let attach = |model: &mut Model, occurrence: &Shape| -> OgeomResult<()> {
        let Some(data) = model.node(occurrence).and_then(|n| n.data().as_edge()) else {
            ogeom_bail!(Construction, "a flat revolution edge holds no data");
        };
        let Some(EdgeRepr::Curve3d { curve, range, .. }) = data.curve3d() else {
            ogeom_bail!(Construction, "a flat revolution edge has no curve");
        };
        let (curve, range) = (*curve, *range);
        let Some(stored) = model.geometry().curve(curve) else {
            ogeom_bail!(Dangling, "curve is not in this model");
        };
        let placed = stored
            .clone()
            .transformed(&occurrence.transform(model.datums())?, tol)?;
        // The pcurve follows the placed curve's parameter, which a scale
        // rescales: the edge's range is carried across to it, as the
        // surface's is in `revolution_over_edge`.
        let (from, to) = (stored.domain(), placed.domain());
        let range = (
            ogeom_geom::carried(range.0, from, to),
            ogeom_geom::carried(range.1, from, to),
        );
        let Some(pc) = ogeom_intersect::exact_pcurve_of(&placed, &plane_surface, tol) else {
            ogeom_bail!(
                Construction,
                "a flat revolution edge has no closed-form pcurve on its plane"
            );
        };
        crate::build::attach_pcurve(
            model,
            occurrence,
            pc,
            surface,
            occurrence.location().clone(),
            range,
        )
    };

    let reversed = edge.orientation() == Orientation::Reversed;
    // Each ring runs counter-clockwise about the plane's normal, the axis,
    // where it bounds the face from outside, and clockwise round a hole.
    let wound = |model: &mut Model, ring: Vec<Shape>, outside: bool| -> OgeomResult<Shape> {
        let turning = edges_turn(model, &ring, axis_dir.vector(), tol)?;
        let ring = if (turning > 0.0) == outside {
            ring
        } else {
            ring.iter().rev().map(Shape::reversed).collect()
        };
        Ok(make_wire(model, &ring, tol)?.shape)
    };
    let built = if turn.full {
        let mut circles = Vec::new();
        for rail in [&start_rail, &end_rail] {
            if is_degenerate(model, rail) {
                continue;
            }
            attach(model, rail)?;
            let turning = edges_turn(model, std::slice::from_ref(rail), axis_dir.vector(), tol)?;
            circles.push((turning.abs(), rail.clone()));
        }
        if circles.is_empty() {
            ogeom_bail!(Construction, "a flat revolution swept out no boundary");
        }
        circles.sort_by(|a, b| b.0.total_cmp(&a.0));
        let mut wires = Vec::with_capacity(circles.len());
        for (i, (_, rail)) in circles.into_iter().enumerate() {
            wires.push(wound(model, vec![rail], i == 0)?);
        }
        make_face_on(model, surface, &wires, tol)?.shape
    } else {
        let displaced = edge.moved(&turn.displacement);
        let mut ring: Vec<Shape> = Vec::new();
        if !is_degenerate(model, &start_rail) {
            attach(model, &start_rail)?;
            ring.push(start_rail.clone());
        }
        attach(model, &displaced)?;
        ring.push(displaced.clone());
        if !is_degenerate(model, &end_rail) {
            attach(model, &end_rail)?;
            ring.push(end_rail.reversed());
        }
        attach(model, edge)?;
        ring.push(edge.reversed());
        let boundary = wound(model, ring, true)?;
        make_face_on(model, surface, std::slice::from_ref(&boundary), tol)?.shape
    };

    // The material side is the profile wire's business, as for every sweep;
    // the plane's own normal relates to the revolution's by the sign of the
    // line's outward sense.
    let outward_sense = {
        let radial = if radius_of(far) >= radius_of(at) {
            far - foot
        } else {
            at - foot
        };
        let d = (far - at).dot(radial);
        d < 0.0
    };
    let face = if reversed != outward_sense {
        built.reversed()
    } else {
        built
    };
    model.set_derived(&face, std::slice::from_ref(edge), roles::SWEEP_SIDE)?;

    let mut history = History::new();
    history.generate(edge, face.clone());
    if !turn.full {
        history.generate(edge, edge.moved(&turn.displacement));
    }
    Ok((Some(face), history))
}

/// The circle or arc one endpoint of the profile sweeps out.
///
/// Shared between the two faces that meet along it, exactly as the prism's
/// rails are; building one per face would leave every rail used once and the
/// solid open along every corner.
///
/// An endpoint *on* the axis sweeps out nothing, and gets a degenerate edge: it
/// still bounds the face across its side of the parameter rectangle, and
/// leaving it out would leave the boundary open there with nothing to trim to.
fn revolved_rail(
    model: &mut Model,
    rails: &mut Rails,
    edge: &Shape,
    turn: &Turn,
    at_end: bool,
    tol: Tolerances,
) -> OgeomResult<Shape> {
    let Some((start, end)) = crate::build::edge_vertices(model, edge)? else {
        ogeom_bail!(
            Construction,
            "an unbounded edge has no endpoints to sweep into rails"
        );
    };
    let base = if at_end { end } else { start };
    if let Some(existing) = rails.get(&SameKey(base.clone())) {
        return Ok(existing.clone());
    }

    let from = vertex_point(model, &base)?;

    // A full turn brings the endpoint back to itself, so the rail is one closed
    // edge named twice by the same vertex, which is what keeps "walk to the
    // end" meaningful all the way round.
    let raised = if turn.full {
        base.clone()
    } else {
        base.moved(&turn.displacement)
    };

    let radius = from - turn.axis.project(from);
    let built = if radius.magnitude() <= tol.confusion() {
        let mut data = ogeom_topo::EdgeData::new_in(tol);
        data.degenerate = true;
        model.add_edge(data, &[base.clone(), raised])?
    } else {
        // The circle's `x` points from the axis out to the endpoint, so its
        // angle parameter *is* the revolution's `u`: at zero it lands on the
        // endpoint exactly, rather than merely nearby.
        let frame = Frame::new(
            turn.axis.project(from),
            turn.axis.direction,
            Direction::new(radius, tol)?,
            tol,
        )?;
        let circle = Circle::new(frame, radius.magnitude(), tol)?;
        crate::build::make_edge_between(
            model,
            ogeom_geom::CircleCurve::new(circle).into(),
            (0.0, turn.angle),
            &base,
            &raised,
            tol,
        )?
        .shape
    };

    model.set_derived(&built, std::slice::from_ref(&base), roles::SWEEP_RAIL)?;
    rails.insert(SameKey(base.clone()), built.clone());
    Ok(built)
}

/// Where `vertex` stands, its placement applied.
fn vertex_point(model: &Model, vertex: &Shape) -> OgeomResult<Point> {
    let Some(node) = model.node(vertex) else {
        ogeom_bail!(Dangling, "vertex is not in this model");
    };
    let Some(data) = node.data().as_vertex() else {
        ogeom_bail!(Construction, "vertex node holds no point");
    };
    Ok(vertex.transform(model.datums())?.apply(data.point))
}

/// Whether `vertex` stands on the turn's axis, so its rail is degenerate
/// ([`revolved_rail`]).
fn on_axis(model: &Model, vertex: &Shape, turn: &Turn, tol: Tolerances) -> OgeomResult<bool> {
    let at = vertex_point(model, vertex)?;
    Ok((at - turn.axis.project(at)).magnitude() <= tol.confusion())
}

/// How many places along an edge are checked against the axis.
const AXIS_SAMPLES: usize = 32;

/// Where an edge stands in relation to the axis it is to be turned about.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum AxisRelation {
    /// Clear of it, except possibly at its ends, which sweep out poles.
    Clear,
    /// Lying along it, so it sweeps out nothing at all.
    On,
}

/// Where an edge stands in relation to the axis, refusing the case that cannot
/// be built.
///
/// An edge *crossing* the axis sweeps out a surface that passes through itself,
/// and the solid built on it is wrong in a way nothing downstream can detect:
/// its volume is finite and plausible and counts part of space twice. That is
/// refused. An edge lying *along* the axis sweeps out nothing (the inner side
/// of a rectangle that revolves into a cylinder) and gets no face. An edge
/// merely touching the axis at an end sweeps out a pole, which is ordinary.
///
/// Solved, not sampled. Watching the radial vector reverse direction across
/// a row of samples misses a profile grazing the axis *tangentially*
/// between samples, where the radial direction never reverses and no sample
/// lands on the touch. The decision is exact in two layers: the intersector
/// names every point where the curve meets the axis within tolerance, and
/// the extrema machinery names every stationary nearest approach, which is
/// what catches the tangential graze.
fn axis_relation(
    curve: &ogeom_geom::Curve,
    range: (f64, f64),
    axis: Axis,
    tol: Tolerances,
) -> OgeomResult<AxisRelation> {
    // The sampled layer answers one case exactly: an edge every one of
    // whose samples sits on the axis is a straight edge lying along it.
    let mut points = Vec::with_capacity(AXIS_SAMPLES + 1);
    for i in 0..=AXIS_SAMPLES {
        #[allow(clippy::cast_precision_loss)]
        let t = i as f64 / AXIS_SAMPLES as f64;
        let at = range.0 + (range.1 - range.0) * t;
        points.push(curve.point_at(at, tol)?);
    }
    let on_axis = |p: &ogeom_math::Point| (*p - axis.project(*p)).magnitude() <= tol.confusion();
    if points.iter().all(on_axis) {
        return Ok(AxisRelation::On);
    }

    // The axis as a bounded line covering the edge's whole extent along it,
    // with room to spare either side.
    let along = |p: &ogeom_math::Point| (*p - axis.location).dot(axis.direction.vector());
    let mut lo = f64::INFINITY;
    let mut hi = f64::NEG_INFINITY;
    for p in &points {
        lo = lo.min(along(p));
        hi = hi.max(along(p));
    }
    let margin = (hi - lo).max(1.0);
    let line: ogeom_geom::Curve =
        ogeom_geom::LineCurve::over(axis, lo - margin, hi + margin)?.into();
    let trimmed: ogeom_geom::Curve = if (range.0, range.1) == curve.domain() {
        curve.clone()
    } else {
        ogeom_geom::TrimmedCurve::new(curve.clone(), range.0, range.1, tol)?.into()
    };

    // A contact at an end is a pole and is ordinary; anywhere else the
    // revolution would pinch or pass through itself.
    let (start, end) = (points[0], points[AXIS_SAMPLES]);
    let interior = |p: ogeom_math::Point| {
        p.distance(start) > tol.confusion() && p.distance(end) > tol.confusion()
    };

    let hits = ogeom_intersect::intersect_curves(
        &trimmed,
        &line,
        ogeom_intersect::CurveCurveOptions::default(),
        tol,
    )?;
    // A stretch within tolerance of the axis that runs into an end of the
    // edge and is no longer than a curve of the edge's own length grazes a
    // tangent line within tolerance is the edge meeting the axis tangent at
    // that end (a ball's arc touching the axis it is turned about): a pole,
    // as a contact at an end is.
    let length = start
        .distance(end)
        .max(points.windows(2).map(|w| w[0].distance(w[1])).sum::<f64>());
    let graze = (2.0 * tol.confusion() * length).sqrt();
    let at_end = |o: &ogeom_intersect::Overlap| -> OgeomResult<bool> {
        let (a, b) = (
            trimmed.point_at(o.on_a.0, tol)?,
            trimmed.point_at(o.on_a.1, tol)?,
        );
        let touches = [start, end]
            .iter()
            .any(|e| e.distance(a) <= tol.confusion() || e.distance(b) <= tol.confusion());
        Ok(touches && a.distance(b) <= graze)
    };
    let mut lying = false;
    for o in &hits.overlaps {
        lying |= !at_end(o)?;
    }
    if lying {
        // Lying along the axis in part but not whole: the part that veers off
        // still meets the axis away from the ends. Whole-edge overlap was the
        // all-samples case above.
        ogeom_bail!(
            Construction,
            "the profile touches the axis away from its ends; revolving it \
             would sweep a surface through itself. Split the profile where it \
             meets the axis"
        );
    }
    if hits.crossings.iter().any(|c| interior(c.point)) {
        ogeom_bail!(
            Construction,
            "the profile passes through the axis away from its ends; \
             revolving it would sweep a surface through itself. Split the \
             profile where it meets the axis"
        );
    }

    // The tangential graze: no crossing, but a stationary nearest approach
    // reaching the axis at an interior parameter.
    let near = ogeom_intersect::extrema_curve_curve(
        &trimmed,
        &line,
        ogeom_intersect::ExtremaOptions::default(),
        tol,
    )?;
    // The nearest approach to an axis an end meets tangentially lands
    // within that graze's length of the end, not on it.
    let grazed_end = |p: ogeom_math::Point| p.distance(start) <= graze || p.distance(end) <= graze;
    if near
        .approaches
        .iter()
        .any(|a| a.distance <= tol.confusion() && interior(a.point_a) && !grazed_end(a.point_a))
    {
        ogeom_bail!(
            Construction,
            "the profile touches the axis away from its ends; revolving it \
             would sweep a surface through itself. Split the profile where it \
             meets the axis"
        );
    }
    Ok(AxisRelation::Clear)
}

/// The edge one endpoint of the profile sweeps out.
///
/// Shared between the two faces that meet along it (the previous edge's sweep
/// and this one's), which is what makes the shell close. Building a rail per
/// face instead leaves every one used once and the prism open along every
/// corner.
fn rail(
    model: &mut Model,
    rails: &mut Rails,
    edge: &Shape,
    displacement: &Location,
    vector: Vector,
    at_end: bool,
    tol: Tolerances,
) -> OgeomResult<Shape> {
    let Some((start, end)) = crate::build::edge_vertices(model, edge)? else {
        ogeom_bail!(
            Construction,
            "an unbounded edge has no endpoints to sweep into rails"
        );
    };
    let base = if at_end { end } else { start };
    let raised = base.moved(displacement);

    // A rail between the same two vertices already exists if a neighbouring
    // edge swept it. Reusing it is not an optimization: two rails between one
    // pair of vertices would leave each used once, and the shell open.
    if let Some(existing) = rails.get(&SameKey(base.clone())) {
        return Ok(existing.clone());
    }

    let Some(node) = model.node(&base) else {
        ogeom_bail!(Dangling, "vertex is not in this model");
    };
    let Some(data) = node.data().as_vertex() else {
        ogeom_bail!(Construction, "vertex node holds no point");
    };
    let from = base.transform(model.datums())?.apply(data.point);
    // The rail is where the vertex travels, and holds its doubt: a vertex
    // standing off the profile's curves by its tolerance stands off the
    // walls they sweep by as much, all along the rail.
    let doubt = data.tolerance;

    // Along the travel itself, its parameter the distance travelled: a
    // segment between `from` and `from + vector` would measure its length
    // off two far points and could come out short of the travel.
    let travel = vector.magnitude();
    let axis = Axis::new(from, Direction::new(vector, tol)?);
    let line = ogeom_geom::LineCurve::over(axis, 0.0, travel)?;
    let built =
        crate::build::make_edge_between(model, line.into(), (0.0, travel), &base, &raised, tol)?;
    model.widen(&built.shape, doubt)?;
    model.set_derived(&built.shape, std::slice::from_ref(&base), roles::SWEEP_RAIL)?;
    rails.insert(SameKey(base.clone()), built.shape.clone());
    Ok(built.shape)
}

/// The rails built so far in one sweep, keyed by the vertex each rose from.
///
/// Threaded through rather than looked up in the model, because "is there
/// already an edge between these two vertices" is a question the model cannot
/// answer without a search, and the answer is only ever about *this* sweep.
///
/// Keyed by the vertex as placed, not by its node: a prism's far edges are
/// its near edges' nodes moved, so one node stands at both ends of a side
/// face, and each place sweeps its own rail.
type Rails = FastMap<SameKey, Shape>;

/// Attach a seam edge's two pcurves, one for each side of the rectangle it
/// bounds twice, keyed by the occurrence's own placement as [`pcurve`]
/// keys its one: a placed profile edge runs along the seam where it stands,
/// not where its node's curve does.
fn seam_pcurves(
    model: &mut Model,
    edge: &Shape,
    surface: ogeom_topo::SurfaceId,
    forward: ((f64, f64), (f64, f64)),
    reversed: ((f64, f64), (f64, f64)),
    tol: Tolerances,
) -> OgeomResult<()> {
    let flat = |p: (f64, f64)| Point2::new(p.0, p.1);
    let length = flat(forward.0).distance(flat(forward.1));
    let first = model
        .geometry_mut()
        .add_pcurve(Line2d::segment(flat(forward.0), flat(forward.1), tol)?.into());
    let second = model
        .geometry_mut()
        .add_pcurve(Line2d::segment(flat(reversed.0), flat(reversed.1), tol)?.into());

    let Some(node) = model.node_mut(edge) else {
        ogeom_bail!(Dangling, "edge is not in this model");
    };
    let NodeData::Edge(data) = node.data_mut() else {
        ogeom_bail!(Construction, "edge node holds no edge data");
    };
    data.add(EdgeRepr::Seam {
        forward: first,
        reversed: second,
        surface,
        location: edge.location().clone(),
        range: (0.0, length),
    });
    Ok(())
}

/// Attach a straight pcurve between two points of a surface's parameter space.
fn pcurve(
    model: &mut Model,
    edge: &Shape,
    surface: ogeom_topo::SurfaceId,
    from: (f64, f64),
    to: (f64, f64),
    tol: Tolerances,
) -> OgeomResult<()> {
    let (a, b) = (Point2::new(from.0, from.1), Point2::new(to.0, to.1));
    let curve: PlanarCurve = Line2d::segment(a, b, tol)?.into();
    // Keyed by the occurrence's own placement. The bottom and top of a prism
    // are one edge node at two locations, running along two different lines of
    // the same parameter space; attached without the placement they would be
    // indistinguishable and the face would collapse onto one of them.
    crate::build::attach_pcurve(
        model,
        edge,
        curve,
        surface,
        edge.location().clone(),
        (0.0, a.distance(b)),
    )
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used)]
mod tests {
    use super::*;
    use crate::build::is_shell_closed;
    use crate::mass::volume_properties;
    use approx::assert_relative_eq;
    use ogeom_geom::SurfaceKind;
    use ogeom_math::{Frame, Point};
    use ogeom_mesh::{Deflection, triangulate};
    use ogeom_topo::{ShapeType, explore_unique};

    const T: Tolerances = Tolerances::millimetres();

    fn deflection(chord: f64) -> Deflection {
        Deflection {
            chord,
            ..Deflection::default()
        }
    }

    /// One face of a box of `side`, named by its role.
    fn box_face(model: &mut Model, side: f64, role: ogeom_core::Role) -> Shape {
        let built = crate::make_box(model, Frame::WORLD, (side, side, side), T).unwrap();
        explore_unique(model, &built.shape, ShapeType::Face)
            .unwrap()
            .into_iter()
            .find(|f| {
                model
                    .provenance_of(f)
                    .and_then(ogeom_core::Provenance::role)
                    == Some(role)
            })
            .expect("the box has a face with that role")
    }

    /// A square face in the xy plane, one unit on a side from the origin.
    fn square(model: &mut Model, side: f64) -> Shape {
        box_face(model, side, crate::primitive::roles::FACE_MAX_Z)
    }

    /// A 10 mm square on the xy plane with a round hole, the hole's circle
    /// walked the other way from the square's corners or the same way.
    fn holed_square(model: &mut Model, hole_like_outline: bool) -> Shape {
        let plane = ogeom_math::Plane::new(Frame::WORLD);
        let corners = [(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0)]
            .map(|(x, y)| Point::new(x, y, 0.0));
        let outer = crate::build::make_polygon(model, &corners, true, T)
            .unwrap()
            .shape;
        let frame = Frame::new(
            Point::new(4.0, 5.0, 0.0),
            ogeom_math::Direction::Z,
            ogeom_math::Direction::X,
            T,
        )
        .unwrap();
        let curve: ogeom_geom::Curve =
            ogeom_geom::CircleCurve::new(Circle::new(frame, 2.0, T).unwrap()).into();
        let domain = curve.domain();
        let ring = crate::build::make_edge(model, curve, domain, T)
            .unwrap()
            .shape;
        let ring = if hole_like_outline {
            ring
        } else {
            ring.reversed()
        };
        let surface: ogeom_geom::SurfaceGeometry =
            ogeom_geom::PlaneSurface::over(plane, (-20.0, 20.0), (-20.0, 20.0))
                .unwrap()
                .into();
        let outer_edges = model.ordered_children_of(&outer).unwrap();
        crate::build::make_face_with_pcurves(model, surface, &[outer_edges, vec![ring]], T)
            .unwrap()
            .shape
    }

    /// The one face of `solid` carrying `role`.
    fn face_with_role(model: &Model, solid: &Shape, role: ogeom_core::Role) -> Shape {
        let found: Vec<Shape> = explore_unique(model, solid, ShapeType::Face)
            .unwrap()
            .into_iter()
            .filter(|f| {
                model
                    .provenance_of(f)
                    .and_then(ogeom_core::Provenance::role)
                    == Some(role)
            })
            .collect();
        assert_eq!(found.len(), 1, "faces with role {role:?}");
        found[0].clone()
    }

    /// Each end cap of a sweep carries its own role and names the profile
    /// as its source, and the profile keeps the role it had. The caps are
    /// told apart without the roles: the bottom lies in the profile's plane
    /// and faces against the travel, the top lies one travel along and
    /// faces with it. Checked for a plain face, a face with a hole wound
    /// either way, a profile presented backwards, a slanted travel, and a
    /// part turn whose far cap is the profile turned about the axis.
    #[test]
    fn each_cap_of_a_sweep_carries_its_own_role() {
        use crate::measure::{face_normal, shape_bounds};
        let mut model = Model::new();
        let plain = square(&mut model, 2.0);
        let mut profiles = vec![plain.clone(), plain.reversed()];
        for hole_like_outline in [false, true] {
            profiles.push(holed_square(&mut model, hole_like_outline));
        }
        let mut cases = Vec::new();
        for profile in &profiles {
            for vector in [Vector::new(0.0, 0.0, 5.0), Vector::new(3.0, -2.0, 5.0)] {
                cases.push((profile.clone(), Some(vector)));
            }
        }
        cases.push((
            box_face(&mut model, 2.0, crate::primitive::roles::FACE_MIN_Y),
            None,
        ));
        for (profile, vector) in cases {
            let before = model.provenance_of(&profile).cloned();
            let source = model.identity_of(&profile);
            let solid = match vector {
                Some(vector) => make_prism(&mut model, &profile, vector, T).unwrap().shape,
                None => {
                    let axis = Axis::new(Point::new(-5.0, 0.0, 0.0), ogeom_math::Direction::Z);
                    make_revolution(&mut model, &profile, axis, 1.0, T)
                        .unwrap()
                        .shape
                }
            };
            assert_eq!(
                model.provenance_of(&profile).cloned(),
                before,
                "the profile's own role"
            );
            let bottom = face_with_role(&model, &solid, roles::SWEEP_BOTTOM);
            let top = face_with_role(&model, &solid, roles::SWEEP_TOP);
            for cap in [&bottom, &top] {
                let inputs = model.provenance_of(cap).unwrap().inputs().to_vec();
                assert_eq!(inputs, source.into_iter().collect::<Vec<_>>());
            }
            let held = shape_bounds(&model, &profile, T).unwrap();
            let (b_low, b_high) = {
                let b = shape_bounds(&model, &bottom, T).unwrap();
                (b.low().unwrap(), b.high().unwrap())
            };
            assert!(
                (b_low - held.low().unwrap()).magnitude() < 1e-9
                    && (b_high - held.high().unwrap()).magnitude() < 1e-9,
                "the bottom cap lies where the profile does"
            );
            let (_, bottom_normal) = face_normal(&model, &bottom, T).unwrap();
            let (_, top_normal) = face_normal(&model, &top, T).unwrap();
            let (_, profile_normal) = face_normal(&model, &profile, T).unwrap();
            if let Some(vector) = vector {
                let t = shape_bounds(&model, &top, T).unwrap();
                assert!(
                    (t.low().unwrap() - (held.low().unwrap() + vector)).magnitude() < 1e-9,
                    "the top cap lies one travel along"
                );
                assert!(bottom_normal.dot(vector) < 0.0, "the bottom faces back");
                assert!(top_normal.dot(vector) > 0.0, "the top faces on");
            } else {
                // A part turn of 1 rad about z: the bottom faces against
                // the turn's direction at the profile (-y side of an xz
                // face clear of the axis turns towards +y), the top along it.
                assert!(bottom_normal.dot(profile_normal).abs() > 1.0 - 1e-9);
                assert!(bottom_normal.y < 0.0, "the bottom faces back");
                assert!(
                    (top_normal - Vector::new(-(1.0_f64).sin(), 1.0_f64.cos(), 0.0)).magnitude()
                        < 1e-9,
                    "the top faces along the turn at its end"
                );
            }
        }
    }

    /// Every edge between two faces of a swept solid is walked once each
    /// way, each face keeping its material on the left of its rings: prisms
    /// along a profile's normal and against it, of a profile presented the
    /// other way round, of a hole wound either way, tapered, and turns part
    /// of the way and all the way round, clear of the axis and on it.
    #[test]
    fn every_sweep_walks_each_edge_once_each_way() {
        use crate::check::edges_walked_one_way;
        let mut model = Model::new();
        let face = square(&mut model, 2.0);
        let mut solids = Vec::new();
        for (profile, travel) in [
            (face.clone(), 3.0),
            (face.clone(), -3.0),
            (face.reversed(), 3.0),
        ] {
            let vector = Vector::new(0.0, 0.0, travel);
            solids.push(make_prism(&mut model, &profile, vector, T).unwrap().shape);
        }
        for hole_like_outline in [false, true] {
            let profile = holed_square(&mut model, hole_like_outline);
            let up = Vector::new(0.0, 0.0, 4.0);
            solids.push(make_prism(&mut model, &profile, up, T).unwrap().shape);
            solids.push(
                make_prism_tapered(&mut model, &profile, up, 0.1, T)
                    .unwrap()
                    .shape,
            );
        }
        let side = box_face(&mut model, 2.0, crate::primitive::roles::FACE_MIN_Y);
        let clear = Axis::new(Point::new(-5.0, 0.0, 0.0), ogeom_math::Direction::Z);
        let on = Axis::new(Point::ORIGIN, ogeom_math::Direction::Z);
        for (axis, angle) in [(clear, 1.0), (clear, TAU), (on, 4.0), (on, TAU)] {
            solids.push(
                make_revolution(&mut model, &side, axis, angle, T)
                    .unwrap()
                    .shape,
            );
        }
        for (i, solid) in solids.iter().enumerate() {
            assert_eq!(edges_walked_one_way(&model, solid), 0, "solid {i}");
        }
    }

    /// An edge stretching part of an unbounded line, whose domain reaches
    /// a billion either side, sweeps a wall whose pcurves end where the
    /// edge does. Carried across the line's domain by the affine map from
    /// its far end, the edge's end at 4.2987... came back 1.1e-7 along,
    /// past the edge's tolerance of 1e-7, and the wall's pcurves left the
    /// curve there.
    #[test]
    fn a_stretch_of_an_unbounded_line_sweeps_a_wall_its_pcurves_end_on() {
        let mut model = Model::new();
        let length = 4.298_734_790_813_969_5;
        let (a, b) = (Point::ORIGIN, Point::new(0.0, 0.0, length));
        let va = crate::make_vertex(&mut model, a).shape;
        let vb = crate::make_vertex(&mut model, b).shape;
        let line = ogeom_geom::LineCurve::new(ogeom_math::Axis::new(a, ogeom_math::Direction::Z));
        let edge = crate::make_edge_between(&mut model, line.into(), (0.0, length), &va, &vb, T)
            .unwrap()
            .shape;
        let wall = make_prism(&mut model, &edge, Vector::new(0.0, 2.0, 0.0), T)
            .unwrap()
            .shape;
        let diagnosis = crate::check(&model, &wall, T).unwrap();
        assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
    }

    #[test]
    fn a_segment_swept_obliquely_makes_a_plane_with_a_sheared_chart() {
        // A line swept along a vector leaning off its perpendicular still
        // sweeps a plane; the extrusion's chart is sheared onto the plane's
        // own, and the four corners land where the sweep puts them.
        use ogeom_geom::Curve3d as _;
        let mut model = Model::new();
        let (a, b) = (Point::new(0.0, 0.0, 0.0), Point::new(10.0, 0.0, 0.0));
        let va = crate::make_vertex(&mut model, a).shape;
        let vb = crate::make_vertex(&mut model, b).shape;
        let edge = crate::make_edge_between(
            &mut model,
            ogeom_geom::LineCurve::segment(a, b, T).unwrap().into(),
            (0.0, 10.0),
            &va,
            &vb,
            T,
        )
        .unwrap()
        .shape;
        let lean = Vector::new(2.0, 0.0, 5.0);
        let face = make_prism(&mut model, &edge, lean, T).unwrap().shape;
        let data = model.node(&face).unwrap().data().as_face().unwrap().clone();
        let surface = model.geometry().surface(data.surface).unwrap().clone();
        assert!(
            matches!(surface, ogeom_geom::SurfaceGeometry::Plane(_)),
            "an oblique sweep of a line is a plane"
        );
        // Every edge's pcurve on the plane evaluates to the edge's own
        // points: the sheared chart describes.
        use ogeom_geom::Surface as _;
        for e in explore_unique(&model, &face, ShapeType::Edge).unwrap() {
            let ed = model.node(&e).unwrap().data().as_edge().unwrap().clone();
            let Some(ogeom_topo::EdgeRepr::Curve3d { curve, range, .. }) = ed.curve3d() else {
                panic!("an edge has a curve");
            };
            let world = model
                .geometry()
                .curve(*curve)
                .unwrap()
                .clone()
                .transformed(&e.transform(model.datums()).unwrap(), T)
                .unwrap();
            let Some(ogeom_topo::EdgeRepr::PCurve {
                curve: pc,
                range: prange,
                ..
            }) = ed.pcurve_for(data.surface, e.location())
            else {
                panic!("an edge has a pcurve on the face");
            };
            let planar = model.geometry().pcurve(*pc).unwrap();
            for k in 0..=4 {
                let f = f64::from(k) / 4.0;
                let t = range.0 + (range.1 - range.0) * f;
                let u = prange.0 + (prange.1 - prange.0) * f;
                let on_curve = world.point_at(t, T).unwrap();
                let q = ogeom_geom::Curve2d::point_at(planar, u, T).unwrap();
                let on_surface = surface.point_at(q.x, q.y, T).unwrap();
                assert!(
                    on_curve.distance(on_surface) < 1e-9,
                    "pcurve and curve agree: {on_curve:?} vs {on_surface:?}"
                );
            }
        }
    }

    /// A disc bounded by a circle on a left-handed (mirrored) frame, swept
    /// either way along its axis: its angle turns about `-z`, so the wall
    /// is the cylinder on the right-handed frame turned to the travel, the
    /// chart flipped where the circle turns against the travel. Each prism
    /// is valid, its wall a cylinder, and holds `π r² h`.
    #[test]
    fn a_mirrored_circle_sweeps_its_cylinder_either_way() {
        let (r, h) = (2.0, 3.0);
        let frame = Frame::from_axes(
            Point::new(1.0, -1.0, 0.0),
            ogeom_math::Direction::X,
            ogeom_math::Direction::Y,
            -ogeom_math::Direction::Z,
            T,
        )
        .unwrap();
        assert_eq!(frame.handedness(), ogeom_math::Handedness::Left);
        for travel in [h, -h] {
            let mut model = Model::new();
            let curve: ogeom_geom::Curve =
                ogeom_geom::CircleCurve::new(Circle::new(frame, r, T).unwrap()).into();
            let domain = curve.domain();
            let ring = crate::build::make_edge(&mut model, curve, domain, T)
                .unwrap()
                .shape;
            let plane = ogeom_math::Plane::new(Frame::WORLD);
            let surface: ogeom_geom::SurfaceGeometry =
                ogeom_geom::PlaneSurface::over(plane, (-20.0, 20.0), (-20.0, 20.0))
                    .unwrap()
                    .into();
            let disc = crate::build::make_face_with_pcurves(&mut model, surface, &[vec![ring]], T)
                .unwrap()
                .shape;
            let built = make_prism(&mut model, &disc, Vector::new(0.0, 0.0, travel), T).unwrap();
            let diagnosis = crate::check(&model, &built.shape, T).unwrap();
            assert!(
                diagnosis.is_valid(),
                "travel {travel}: {:?}",
                diagnosis.problems
            );
            let kinds = surface_kinds(&model, &built.shape);
            assert_eq!(
                kinds,
                vec![
                    SurfaceKind::Cylinder,
                    SurfaceKind::Plane,
                    SurfaceKind::Plane
                ],
                "travel {travel}"
            );
            let v = volume_properties(&model, &built.shape, deflection(1e-3), T)
                .unwrap()
                .mass;
            let want = core::f64::consts::PI * r * r * h;
            assert_relative_eq!(v, want, max_relative = 1e-12);
        }
    }

    #[test]
    fn a_tapered_square_prism_is_the_frustum_the_closed_form_names() {
        let mut model = Model::new();
        let profile = square(&mut model, 10.0);
        let taper = 5.0_f64.to_radians();
        let built =
            crate::make_prism_tapered(&mut model, &profile, Vector::new(0.0, 0.0, 10.0), taper, T)
                .unwrap();
        let diagnosis = crate::check(&model, &built.shape, T).unwrap();
        assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);

        // The far face measures 10 plus twice the height times the tangent
        // per side: its corner vertex says so directly.
        let d = 10.0 * taper.tan();
        let has_far_corner = explore_unique(&model, &built.shape, ShapeType::Vertex)
            .unwrap()
            .into_iter()
            .any(|v| {
                model
                    .node(&v)
                    .and_then(|n| n.data().as_vertex().map(|data| data.point))
                    .is_some_and(|p| {
                        (p.z - 20.0).abs() < 1e-9
                            && (p.x + d).abs() < 1e-9
                            && (p.y + d).abs() < 1e-9
                    })
            });
        assert!(has_far_corner, "the far ring widened by the taper");

        // All-planar, so the mesh integrates the frustum exactly.
        let (a0, a1) = (100.0, (10.0 + 2.0 * d) * (10.0 + 2.0 * d));
        let expected = 10.0 / 3.0 * (a1.mul_add(1.0, a0) + (a0 * a1).sqrt());
        let measured = volume_properties(&model, &built.shape, Deflection::default(), T)
            .unwrap()
            .mass;
        assert!(
            (measured - expected).abs() < 1e-6,
            "tapered prism volume {measured} against {expected}"
        );
        assert!(!built.history.generated(&profile).is_empty());
    }

    /// A profile straight from `make_face`, with no pcurves, and the same
    /// face placed elsewhere, each taper into the frustum, the placed one
    /// where its profile stands.
    #[test]
    fn a_bare_or_placed_profile_tapers() {
        let mut model = Model::new();
        let corners = [
            Point::new(0.0, 0.0, 0.0),
            Point::new(10.0, 0.0, 0.0),
            Point::new(10.0, 10.0, 0.0),
            Point::new(0.0, 10.0, 0.0),
        ];
        let wire = crate::make_polygon(&mut model, &corners, true, T)
            .unwrap()
            .shape;
        let bare = crate::make_face(
            &mut model,
            ogeom_geom::SurfaceGeometry::Plane(ogeom_geom::PlaneSurface::new(
                ogeom_math::Plane::new(Frame::WORLD),
            )),
            &[wire],
            T,
        )
        .unwrap()
        .shape;
        let shift = Vector::new(100.0, 50.0, 7.0);
        let placed = bare.located(Location::of(
            model.add_datum(ogeom_math::Transform::translation(shift)),
        ));
        let taper = 0.1_f64;
        let d = 5.0 * taper.tan();
        let (a0, a1) = (100.0, (10.0 + 2.0 * d) * (10.0 + 2.0 * d));
        let expected = 5.0 / 3.0 * (a0 + a1 + (a0 * a1).sqrt());
        for (profile, offset) in [(bare.clone(), Vector::ZERO), (placed, shift)] {
            let built = crate::make_prism_tapered(
                &mut model,
                &profile,
                Vector::new(0.0, 0.0, 5.0),
                taper,
                T,
            )
            .unwrap();
            let diagnosis = crate::check(&model, &built.shape, T).unwrap();
            assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
            let properties =
                volume_properties(&model, &built.shape, Deflection::default(), T).unwrap();
            assert!(
                (properties.mass - expected).abs() < 1e-9 * expected,
                "{} against {expected}",
                properties.mass
            );
            let centre = Point::new(5.0, 5.0, 0.0) + offset;
            assert!((properties.centre.x - centre.x).abs() < 1e-9);
            assert!((properties.centre.y - centre.y).abs() < 1e-9);
            assert!(properties.centre.z > centre.z && properties.centre.z < centre.z + 5.0);
        }
    }

    #[test]
    fn a_hole_tapers_with_its_profile_into_a_cone() {
        let mut model = Model::new();
        // A 10 mm square with an off-centre round hole.
        let plane = ogeom_math::Plane::new(Frame::WORLD);
        let corners = [
            Point::new(0.0, 0.0, 0.0),
            Point::new(10.0, 0.0, 0.0),
            Point::new(10.0, 10.0, 0.0),
            Point::new(0.0, 10.0, 0.0),
        ];
        let outer = crate::build::make_polygon(&mut model, &corners, true, T)
            .unwrap()
            .shape;
        let hole_centre = Point::new(3.5, 6.0, 0.0);
        let hole_r = 2.0;
        let circle = Circle::new(
            Frame::new(
                hole_centre,
                ogeom_math::Direction::Z,
                ogeom_math::Direction::X,
                T,
            )
            .unwrap(),
            hole_r,
            T,
        )
        .unwrap();
        let curve: ogeom_geom::Curve = ogeom_geom::CircleCurve::new(circle).into();
        let domain = curve.domain();
        let ring = crate::build::make_edge(&mut model, curve, domain, T)
            .unwrap()
            .shape;
        let hole = make_wire(&mut model, std::slice::from_ref(&ring), T)
            .unwrap()
            .shape;
        let surface: ogeom_geom::SurfaceGeometry =
            ogeom_geom::PlaneSurface::over(plane, (-20.0, 20.0), (-20.0, 20.0))
                .unwrap()
                .into();
        let outer_edges = model.ordered_children_of(&outer).unwrap();
        let profile = crate::build::make_face_with_pcurves(
            &mut model,
            surface,
            &[outer_edges, vec![ring.clone()]],
            T,
        )
        .unwrap()
        .shape;
        let _ = hole;

        let taper = 5.0_f64.to_radians();
        let built =
            crate::make_prism_tapered(&mut model, &profile, Vector::new(0.0, 0.0, 10.0), taper, T)
                .unwrap();
        let diagnosis = crate::check(&model, &built.shape, T).unwrap();
        assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);

        // The hole's wall is a genuine cone, narrowing with height wherever
        // the hole sits in the profile.
        let cones = explore_unique(&model, &built.shape, ShapeType::Face)
            .unwrap()
            .into_iter()
            .filter(|f| {
                model
                    .node(f)
                    .and_then(|n| n.data().as_face())
                    .and_then(|d| model.geometry().surface(d.surface))
                    .is_some_and(|s| matches!(s, ogeom_geom::SurfaceGeometry::Cone(_)))
            })
            .count();
        assert_eq!(cones, 1, "the hole wall is a cone");

        let pi = core::f64::consts::PI;
        let d = 10.0 * taper.tan();
        let (a0, a1) = (100.0, (10.0 + 2.0 * d) * (10.0 + 2.0 * d));
        let outer_frustum = 10.0 / 3.0 * (a1.mul_add(1.0, a0) + (a0 * a1).sqrt());
        let r1 = hole_r - d;
        let hole_frustum = pi * 10.0 / 3.0 * (hole_r.mul_add(hole_r, hole_r * r1) + r1 * r1);
        let expected = outer_frustum - hole_frustum;
        let measured = volume_properties(&model, &built.shape, deflection(1e-3), T)
            .unwrap()
            .mass;
        assert!(
            (measured - expected).abs() < 5e-2,
            "holed tapered prism volume {measured} against {expected}"
        );
    }

    #[test]
    fn a_taper_that_collapses_a_hole_is_refused_by_name() {
        let mut model = Model::new();
        let plane = ogeom_math::Plane::new(Frame::WORLD);
        let corners = [
            Point::new(0.0, 0.0, 0.0),
            Point::new(10.0, 0.0, 0.0),
            Point::new(10.0, 10.0, 0.0),
            Point::new(0.0, 10.0, 0.0),
        ];
        let outer = crate::build::make_polygon(&mut model, &corners, true, T)
            .unwrap()
            .shape;
        let circle = Circle::new(
            Frame::new(
                Point::new(5.0, 5.0, 0.0),
                ogeom_math::Direction::Z,
                ogeom_math::Direction::X,
                T,
            )
            .unwrap(),
            1.0,
            T,
        )
        .unwrap();
        let curve: ogeom_geom::Curve = ogeom_geom::CircleCurve::new(circle).into();
        let domain = curve.domain();
        let ring = crate::build::make_edge(&mut model, curve, domain, T)
            .unwrap()
            .shape;
        let hole = make_wire(&mut model, std::slice::from_ref(&ring), T)
            .unwrap()
            .shape;
        let surface: ogeom_geom::SurfaceGeometry =
            ogeom_geom::PlaneSurface::over(plane, (-20.0, 20.0), (-20.0, 20.0))
                .unwrap()
                .into();
        let outer_edges = model.ordered_children_of(&outer).unwrap();
        let profile = crate::build::make_face_with_pcurves(
            &mut model,
            surface,
            &[outer_edges, vec![ring.clone()]],
            T,
        )
        .unwrap()
        .shape;
        let _ = hole;
        let err = crate::make_prism_tapered(
            &mut model,
            &profile,
            Vector::new(0.0, 0.0, 10.0),
            8.0_f64.to_radians(),
            T,
        )
        .unwrap_err();
        assert!(err.to_string().contains("collapses"), "{err}");
    }

    #[test]
    fn a_curved_profile_edge_is_refused_by_name() {
        let mut model = Model::new();
        let plane = ogeom_math::Plane::new(Frame::WORLD);
        let ellipse = ogeom_math::Ellipse::new(Frame::WORLD, 4.0, 2.0, T).unwrap();
        let curve: ogeom_geom::Curve = ogeom_geom::EllipseCurve::new(ellipse).into();
        let domain = curve.domain();
        let ring = crate::build::make_edge(&mut model, curve, domain, T)
            .unwrap()
            .shape;
        let wire = make_wire(&mut model, std::slice::from_ref(&ring), T)
            .unwrap()
            .shape;
        let surface: ogeom_geom::SurfaceGeometry =
            ogeom_geom::PlaneSurface::over(plane, (-10.0, 10.0), (-10.0, 10.0))
                .unwrap()
                .into();
        let profile =
            crate::build::make_face_with_pcurves(&mut model, surface, &[vec![ring.clone()]], T)
                .unwrap()
                .shape;
        let _ = wire;
        let err = crate::make_prism_tapered(
            &mut model,
            &profile,
            Vector::new(0.0, 0.0, 5.0),
            5.0_f64.to_radians(),
            T,
        )
        .unwrap_err();
        assert!(err.to_string().contains("fitted ruling"), "{err}");
    }

    #[test]
    fn a_profile_facing_away_from_the_sweep_gives_the_same_solid_as_one_facing_along_it() {
        // The defect this pins: the `-Z` face of a box has all four of its
        // edges reversed within its wire, and the `+Z` face has none. Sweeping
        // either along `+Z` describes the same solid, so the two had better
        // agree about it: in face count, in mesh closure and in volume.
        for (role, centre) in [
            // The `+Z` face sits at z = 2 and sweeps to z = 5; the `-Z` face
            // sits at z = 0 and sweeps to z = 3.
            (
                crate::primitive::roles::FACE_MAX_Z,
                Point::new(1.0, 1.0, 3.5),
            ),
            (
                crate::primitive::roles::FACE_MIN_Z,
                Point::new(1.0, 1.0, 1.5),
            ),
        ] {
            let mut model = Model::new();
            let face = box_face(&mut model, 2.0, role);
            let built = make_prism(&mut model, &face, Vector::new(0.0, 0.0, 3.0), T).unwrap();

            let counts = |kind| explore_unique(&model, &built.shape, kind).unwrap().len();
            assert_eq!(counts(ShapeType::Face), 6, "{role:?}");
            assert_eq!(counts(ShapeType::Edge), 12, "{role:?}");

            // Every face triangulates: a lateral face whose boundary ring runs
            // up the same side twice encloses nothing and fails outright.
            for face in explode(&model, &built.shape) {
                ogeom_mesh::triangulate_face(&model, &face, deflection(0.01), T)
                    .unwrap_or_else(|e| panic!("{role:?}: a face would not triangulate: {e}"));
            }

            let mesh = triangulate(&model, &built.shape, deflection(0.01), T).unwrap();
            assert!(mesh.is_closed(), "{role:?}: the mesh has a slit in it");
            // Positive, and 2 * 2 * 3. A cap left facing inward keeps the mesh
            // closed and takes its own contribution out of the volume twice,
            // which is wrong by an amount nothing else reports.
            assert_relative_eq!(mesh.volume(), 12.0, epsilon = 1e-9);

            let props = volume_properties(&model, &built.shape, deflection(0.01), T).unwrap();
            assert_relative_eq!(props.mass, 12.0, epsilon = 1e-9);
            assert!(
                props.centre.distance(centre) < 1e-9,
                "{role:?}: got {:?}",
                props.centre
            );

            assert!(
                crate::check_tessellation(&model, &built.shape, deflection(0.01), T)
                    .unwrap()
                    .is_valid(),
                "{role:?}: the mesh disagrees with the topology"
            );
        }
    }

    #[test]
    fn every_face_of_a_box_sweeps_into_a_solid_of_the_right_volume() {
        // Four of the six have their wire's edges mixed (some forward, some
        // reversed), which is the case a per-face flip would not have caught.
        use crate::primitive::roles;
        let roles = [
            (roles::FACE_MIN_X, Vector::new(-3.0, 0.0, 0.0)),
            (roles::FACE_MAX_X, Vector::new(3.0, 0.0, 0.0)),
            (roles::FACE_MIN_Y, Vector::new(0.0, -3.0, 0.0)),
            (roles::FACE_MAX_Y, Vector::new(0.0, 3.0, 0.0)),
            (roles::FACE_MIN_Z, Vector::new(0.0, 0.0, -3.0)),
            (roles::FACE_MAX_Z, Vector::new(0.0, 0.0, 3.0)),
        ];
        for (role, vector) in roles {
            let mut model = Model::new();
            let face = box_face(&mut model, 2.0, role);
            let built = make_prism(&mut model, &face, vector, T).unwrap();
            let mesh = triangulate(&model, &built.shape, deflection(0.01), T).unwrap();
            assert!(mesh.is_closed(), "{role:?}: the mesh has a slit in it");
            assert_relative_eq!(mesh.volume(), 12.0, epsilon = 1e-9);
        }
    }

    /// Every face below a shape.
    fn explode(model: &Model, shape: &Shape) -> Vec<Shape> {
        ogeom_topo::explore(model, shape, ogeom_topo::Filter::OfType(ShapeType::Face)).unwrap()
    }

    /// A square profile in the xz plane, `offset` out from the z axis, `side`
    /// on a side, built as a face so it can be revolved.
    ///
    /// The corners run counter-clockwise about `-y`, so that is the plane's
    /// normal: a face whose wire winds against its own normal is inside out,
    /// and would sweep into a solid that measures negative, which is a
    /// property of the profile, not of the sweep.
    fn ring_profile(model: &mut Model, offset: f64, side: f64) -> Shape {
        let frame = Frame::new(
            Point::new(offset, 0.0, 0.0),
            -ogeom_math::Direction::Y,
            ogeom_math::Direction::X,
            T,
        )
        .unwrap();
        let corners = [
            Point::new(offset, 0.0, 0.0),
            Point::new(offset + side, 0.0, 0.0),
            Point::new(offset + side, 0.0, side),
            Point::new(offset, 0.0, side),
        ];
        let vertices: Vec<Shape> = corners
            .iter()
            .map(|p| model.add_vertex(ogeom_topo::VertexData::new(*p)))
            .collect();
        let edges: Vec<Shape> = (0..4)
            .map(|i| {
                let (a, b) = (corners[i], corners[(i + 1) % 4]);
                crate::build::make_edge_between(
                    model,
                    ogeom_geom::LineCurve::segment(a, b, T).unwrap().into(),
                    (0.0, a.distance(b)),
                    &vertices[i],
                    &vertices[(i + 1) % 4],
                    T,
                )
                .unwrap()
                .shape
            })
            .collect();
        let wire = crate::make_wire(model, &edges, T).unwrap().shape;
        let surface = model
            .geometry_mut()
            .add_surface(ogeom_geom::PlaneSurface::new(ogeom_math::Plane::new(frame)).into());
        for (i, edge) in edges.iter().enumerate() {
            let (a, b) = (corners[i], corners[(i + 1) % 4]);
            let flat = |p: ogeom_math::Point| {
                let l = frame.to_local(p);
                Point2::new(l.x, l.y)
            };
            crate::attach_pcurve(
                model,
                edge,
                Line2d::segment(flat(a), flat(b), T).unwrap().into(),
                surface,
                ogeom_topo::Location::identity(),
                (0.0, a.distance(b)),
            )
            .unwrap();
        }
        crate::make_face_on(model, surface, std::slice::from_ref(&wire), T)
            .unwrap()
            .shape
    }

    #[test]
    fn a_square_revolved_a_full_turn_is_a_ring_that_agrees_with_itself() {
        // The failure a mishandled seam produces: correct topology, a closed
        // shell, per-face triangulations matching Pappus, and unshared
        // triangle edges at the seam, where the two sides of a face closed in
        // `u` do not weld together.
        let (offset, side) = (3.0_f64, 2.0_f64);
        let mut model = Model::new();
        let profile = ring_profile(&mut model, offset, side);
        let built = make_revolution(&mut model, &profile, Axis::Z, TAU, T).unwrap();

        let counts = |kind| explore_unique(&model, &built.shape, kind).unwrap().len();
        assert_eq!(counts(ShapeType::Face), 4, "one per profile edge, no caps");
        assert_eq!(
            counts(ShapeType::Edge),
            6,
            "a rail per profile vertex, and a seam only on the cylindrical \
             walls; the flat annuli are plane faces bounded by their rails \
             alone"
        );
        assert_eq!(counts(ShapeType::Vertex), 4, "a full turn adds none");

        let shell = explore_unique(&model, &built.shape, ShapeType::Shell).unwrap()[0].clone();
        assert!(is_shell_closed(&model, &shell).unwrap());
        assert!(
            crate::check(&model, &built.shape, T).unwrap().is_valid(),
            "{}",
            crate::check(&model, &built.shape, T).unwrap()
        );

        for face in explode(&model, &built.shape) {
            ogeom_mesh::triangulate_face(&model, &face, deflection(0.01), T)
                .unwrap_or_else(|e| panic!("a face would not triangulate: {e}"));
        }

        // Pappus: the volume is the profile's area times the distance its
        // centroid travels.
        let exact = side * side * TAU * (offset + side / 2.0);
        let found = crate::check_tessellation(&model, &built.shape, deflection(0.005), T).unwrap();
        assert!(found.is_valid(), "the mesh came apart: {found}");

        let mesh = triangulate(&model, &built.shape, deflection(0.005), T).unwrap();
        assert!(mesh.is_closed(), "the mesh has a slit in it");
        assert!(mesh.volume() > 0.0, "the solid is inside out");
        // Not bounded below by the exact value the way a convex solid's mesh
        // is: chords across the *inner* wall cut into the hole rather than into
        // the material, so they add volume where the outer wall's take it away.
        assert_relative_eq!(mesh.volume(), exact, max_relative = 1e-3);
    }

    #[test]
    fn a_square_revolved_part_way_has_two_ends_and_the_volume_of_that_wedge() {
        let (offset, side) = (3.0_f64, 2.0_f64);
        let angle = std::f64::consts::FRAC_PI_2;
        let mut model = Model::new();
        let profile = ring_profile(&mut model, offset, side);
        let built = make_revolution(&mut model, &profile, Axis::Z, angle, T).unwrap();

        let counts = |kind| explore_unique(&model, &built.shape, kind).unwrap().len();
        assert_eq!(counts(ShapeType::Face), 6, "four sides and two ends");

        let shell = explore_unique(&model, &built.shape, ShapeType::Shell).unwrap()[0].clone();
        assert!(is_shell_closed(&model, &shell).unwrap());

        let exact = side * side * angle * (offset + side / 2.0);
        let mesh = triangulate(&model, &built.shape, deflection(0.005), T).unwrap();
        assert!(mesh.is_closed(), "the mesh has a slit in it");
        assert!(mesh.volume() > 0.0, "the solid is inside out");
        assert_relative_eq!(mesh.volume(), exact, max_relative = 1e-3);
        assert!(
            crate::check_tessellation(&model, &built.shape, deflection(0.005), T)
                .unwrap()
                .is_valid()
        );
    }

    /// A narrow face far from its chart's origin, whose pcurves close only
    /// within its edges' tolerance, still reads which side of each edge it
    /// lies on. A wedge's outer wall is a strip 0.44 round and 0.036 high,
    /// its pcurves moved a whole turn along the chart (the same surface)
    /// and one of its axial pcurves starting 4e-3 short of its corner within
    /// a tolerance widened to cover it. The loop's pieces then run 0.036 down
    /// one side and 0.032 up the other, and their `x dy` taken without the
    /// step closing that corner is off by the step times the chart's
    /// distance from its origin, more than the strip's whole area and the
    /// other way.
    ///
    /// The face is still the wedge's, facing out: the walks must tie every
    /// face into one agreeing set, and the volume, the step closing the
    /// corner along the piece's own chart line, is Pappus's to rounding,
    /// closed form.
    #[test]
    fn a_narrow_face_far_from_its_charts_origin_reads_its_side_across_its_gaps() {
        let (offset, side, angle) = (1.4_f64, 0.036_f64, 0.44_f64);
        let short_by = 4e-3;
        let mut model = Model::new();
        let profile = ring_profile(&mut model, offset, side);
        let built = make_revolution(&mut model, &profile, Axis::Z, angle, T).unwrap();
        let outer = explode(&model, &built.shape)
            .into_iter()
            .find(|face| {
                let data = model.node(face).unwrap().data().as_face().unwrap();
                matches!(
                    model.geometry().surface(data.surface),
                    Some(ogeom_geom::SurfaceGeometry::Cylinder(c))
                        if (c.cylinder().radius() - (offset + side)).abs() < 1e-12
                )
            })
            .unwrap();
        let surface = model
            .node(&outer)
            .unwrap()
            .data()
            .as_face()
            .unwrap()
            .surface;
        let mut pieces = Vec::new();
        for edge in explore_unique(&model, &outer, ShapeType::Edge).unwrap() {
            let data = model.node(&edge).unwrap().data().as_edge().unwrap();
            let Some(EdgeRepr::PCurve { curve, range, .. }) =
                data.pcurve_for(surface, edge.location()).cloned()
            else {
                panic!("the wall's edges each have one pcurve on it");
            };
            pieces.push((edge, curve, range));
        }
        let turn = ogeom_math::Transform2::translation(ogeom_math::Vector2::new(TAU, 0.0));
        for (_, id, _) in &pieces {
            let held = model.geometry_mut().pcurve_mut(*id).unwrap();
            *held = held.transformed(&turn, T).unwrap();
        }
        // The axial piece at the wedge's far end, drawn from short of its
        // corner along its own line.
        let edge = pieces
            .iter()
            .filter_map(|(edge, id, range)| {
                let curve = model.geometry().pcurve(*id).unwrap();
                use ogeom_geom::Curve2d as _;
                let (a, b) = (
                    curve.point_at(range.0, T).unwrap(),
                    curve.point_at(range.1, T).unwrap(),
                );
                ((a.x - b.x).abs() < 1e-12).then_some((edge.clone(), *id, *range, a, b))
            })
            .max_by(|p, q| p.3.x.total_cmp(&q.3.x))
            .map(|(edge, id, range, a, b)| {
                let short = a + (b - a) * (short_by / a.distance(b));
                let knots =
                    ogeom_math::KnotVector::new(vec![range.0, range.0, range.1, range.1], 1)
                        .unwrap();
                *model.geometry_mut().pcurve_mut(id).unwrap() =
                    ogeom_geom::BSpline2d::new(knots, vec![short, b], T)
                        .unwrap()
                        .into();
                edge
            })
            .unwrap();
        let widened = ogeom_core::Tolerance::new(short_by * 1.25).unwrap();
        model.widen(&edge, widened).unwrap();
        for vertex in explore_unique(&model, &edge, ShapeType::Vertex).unwrap() {
            model.widen(&vertex, widened).unwrap();
        }

        let flags = crate::mass::flags_agree(&model, &built.shape, T).unwrap();
        assert!(flags.agree, "the walks tie the faces consistently");
        assert!(
            flags.sets.is_empty(),
            "every face is in one set, none turned against it: {:?}",
            flags
                .sets
                .iter()
                .map(|set| set.iter().filter(|(_, against)| *against).count())
                .collect::<Vec<_>>()
        );
        let exact = side * side * angle * (offset + side / 2.0);
        let found = crate::mass::volume_as_flagged(&model, &built.shape, deflection(1e-3), None, T)
            .unwrap();
        assert_eq!(found.deflection, 0.0, "the closed form measured it");
        assert_relative_eq!(found.mass, exact, max_relative = 1e-9);
    }

    /// A quadrilateral profile in the xz plane, wound counter-clockwise about
    /// `-y` so its wire agrees with its own normal.
    fn profile_from(model: &mut Model, corners: &[Point]) -> Shape {
        let frame = Frame::new(
            corners[0],
            -ogeom_math::Direction::Y,
            ogeom_math::Direction::X,
            T,
        )
        .unwrap();
        let n = corners.len();
        let vertices: Vec<Shape> = corners
            .iter()
            .map(|p| model.add_vertex(ogeom_topo::VertexData::new(*p)))
            .collect();
        let surface = model
            .geometry_mut()
            .add_surface(ogeom_geom::PlaneSurface::new(ogeom_math::Plane::new(frame)).into());
        let flat = |p: ogeom_math::Point| {
            let l = frame.to_local(p);
            Point2::new(l.x, l.y)
        };

        let mut edges = Vec::with_capacity(n);
        for i in 0..n {
            let (a, b) = (corners[i], corners[(i + 1) % n]);
            let edge = crate::build::make_edge_between(
                model,
                ogeom_geom::LineCurve::segment(a, b, T).unwrap().into(),
                (0.0, a.distance(b)),
                &vertices[i],
                &vertices[(i + 1) % n],
                T,
            )
            .unwrap()
            .shape;
            crate::attach_pcurve(
                model,
                &edge,
                Line2d::segment(flat(a), flat(b), T).unwrap().into(),
                surface,
                ogeom_topo::Location::identity(),
                (0.0, a.distance(b)),
            )
            .unwrap();
            edges.push(edge);
        }
        let wire = crate::make_wire(model, &edges, T).unwrap().shape;
        crate::make_face_on(model, surface, std::slice::from_ref(&wire), T)
            .unwrap()
            .shape
    }

    #[test]
    fn a_rectangle_with_a_side_on_the_axis_revolves_into_a_cylinder_face_for_face() {
        // The claim the seam decision rests on: the same solid gets the same
        // counts whichever way it was built. Each lateral face is one face
        // closed on itself at a seam rather than two halves; a side lying
        // along the axis turns onto itself and contributes no face; and a
        // radial side sweeps a *plane*: the sweep names it as one, so the
        // caps are plane faces bounded by their rim circles alone, with no
        // seam and no degenerate centre, exactly as `make_cylinder` builds
        // them. Faces, edges and vertices all agree.
        let (radius, height) = (2.0_f64, 5.0_f64);
        let mut model = Model::new();
        let profile = profile_from(
            &mut model,
            &[
                Point::new(0.0, 0.0, 0.0),
                Point::new(radius, 0.0, 0.0),
                Point::new(radius, 0.0, height),
                Point::new(0.0, 0.0, height),
            ],
        );
        let revolved = make_revolution(&mut model, &profile, Axis::Z, TAU, T).unwrap();
        let primitive = crate::make_cylinder(&mut model, Frame::WORLD, radius, height, T).unwrap();

        let counts = |shape: &Shape, kind| explore_unique(&model, shape, kind).unwrap().len();
        assert_eq!(
            counts(&revolved.shape, ShapeType::Face),
            counts(&primitive.shape, ShapeType::Face),
            "a side and two caps, the same as make_cylinder"
        );
        assert_eq!(counts(&revolved.shape, ShapeType::Face), 3);
        for kind in [ShapeType::Edge, ShapeType::Vertex] {
            assert_eq!(
                counts(&revolved.shape, kind),
                counts(&primitive.shape, kind),
                "canonical caps carry a rim circle and nothing else: {kind:?}"
            );
        }

        let shell = explore_unique(&model, &revolved.shape, ShapeType::Shell).unwrap()[0].clone();
        assert!(is_shell_closed(&model, &shell).unwrap());
        assert!(
            crate::check(&model, &revolved.shape, T).unwrap().is_valid(),
            "{}",
            crate::check(&model, &revolved.shape, T).unwrap()
        );
        assert!(
            crate::check_tessellation(&model, &revolved.shape, deflection(0.005), T)
                .unwrap()
                .is_valid()
        );

        let exact = std::f64::consts::PI * radius * radius * height;
        let mesh = triangulate(&model, &revolved.shape, deflection(0.005), T).unwrap();
        assert!(mesh.is_closed());
        assert!(mesh.volume() > 0.0, "the solid is inside out");
        assert!(
            mesh.volume() < exact,
            "an inscribed volume cannot exceed it"
        );
        // Against the primitive at the same deflection, not against a bound
        // pulled out of the air: both inscribe the same cylinder with the same
        // chord, so they should agree to far better than either agrees with the
        // exact value.
        let reference = triangulate(&model, &primitive.shape, deflection(0.005), T).unwrap();
        assert_relative_eq!(mesh.volume(), reference.volume(), max_relative = 1e-6);
        assert!(
            mesh.volume() > exact * 0.995,
            "{} against {exact}",
            mesh.volume()
        );
    }

    #[test]
    fn a_wall_parallel_to_the_axis_names_the_cylinder_it_is() {
        // A ring profile runs one side up the axis's direction and the other
        // back down it, so both senses occur in a single wire, which is what
        // makes the chart's normal disagree with the revolution's on exactly
        // one of them, and the face's own flag carry the difference. If it did
        // not, one wall would stand inside out and the volume would come back
        // wrong or the shell would not close.
        let (inner, outer, height) = (3.0_f64, 5.0_f64, 4.0_f64);
        for flip in [false, true] {
            let mut model = Model::new();
            let mut corners = [
                Point::new(inner, 0.0, 0.0),
                Point::new(outer, 0.0, 0.0),
                Point::new(outer, 0.0, height),
                Point::new(inner, 0.0, height),
            ];
            if flip {
                corners.reverse();
            }
            let profile = profile_from(&mut model, &corners);
            let revolved = make_revolution(&mut model, &profile, Axis::Z, TAU, T).unwrap();

            for face in explore_unique(&model, &revolved.shape, ShapeType::Face).unwrap() {
                let NodeData::Face(data) = model.node(&face).unwrap().data() else {
                    panic!("face data");
                };
                let surface = model.geometry().surface(data.surface).unwrap();
                assert!(
                    matches!(
                        surface,
                        ogeom_geom::SurfaceGeometry::Cylinder(_)
                            | ogeom_geom::SurfaceGeometry::Plane(_)
                    ),
                    "flip {flip}: a ring's face is a {surface:?}, not the \
                     cylinder or plane it is"
                );
            }

            assert!(
                crate::check(&model, &revolved.shape, T).unwrap().is_valid(),
                "flip {flip}: {}",
                crate::check(&model, &revolved.shape, T).unwrap()
            );
            let exact = std::f64::consts::PI * outer.mul_add(outer, -(inner * inner)) * height;
            let measured = volume_properties(&model, &revolved.shape, deflection(0.005), T)
                .unwrap()
                .mass;
            assert!(
                (measured - exact).abs() < exact * 1e-3,
                "flip {flip}: ring volume {measured} against {exact}"
            );
        }
    }

    #[test]
    fn a_triangle_touching_the_axis_revolves_into_a_cone() {
        // The endpoint on the axis sweeps out nothing, so its rail is a
        // degenerate edge: an apex. Leaving it out would leave the flank's
        // boundary open along one side of its parameter rectangle with nothing
        // for the triangulator to trim to.
        let (radius, height) = (3.0_f64, 4.0_f64);
        let mut model = Model::new();
        let profile = profile_from(
            &mut model,
            &[
                Point::new(0.0, 0.0, 0.0),
                Point::new(radius, 0.0, 0.0),
                Point::new(0.0, 0.0, height),
            ],
        );
        let built = make_revolution(&mut model, &profile, Axis::Z, TAU, T).unwrap();

        assert_eq!(
            explore_unique(&model, &built.shape, ShapeType::Face)
                .unwrap()
                .len(),
            2,
            "a flank and one cap; the side on the axis sweeps out nothing"
        );
        assert_eq!(
            surface_kinds(&model, &built.shape),
            vec![SurfaceKind::Cone, SurfaceKind::Plane],
            "the flank is the cone it sweeps, and the cap its plane"
        );
        let shell = explore_unique(&model, &built.shape, ShapeType::Shell).unwrap()[0].clone();
        assert!(is_shell_closed(&model, &shell).unwrap());
        assert!(
            crate::check_tessellation(&model, &built.shape, deflection(0.005), T)
                .unwrap()
                .is_valid()
        );

        let exact = std::f64::consts::PI * radius * radius * height / 3.0;
        let mesh = triangulate(&model, &built.shape, deflection(0.005), T).unwrap();
        assert!(mesh.volume() > 0.0, "the solid is inside out");
        assert!(mesh.volume() < exact);
        assert!(
            mesh.volume() > exact * 0.99,
            "{} against {exact}",
            mesh.volume()
        );
    }

    /// Every distinct surface a shape stands on, sorted, so two shapes can be
    /// compared by what they are made of rather than by how many faces they have.
    fn surface_kinds(model: &Model, shape: &Shape) -> Vec<ogeom_geom::SurfaceKind> {
        use ogeom_geom::Surface as _;
        let mut kinds: Vec<ogeom_geom::SurfaceKind> = explore_unique(model, shape, ShapeType::Face)
            .unwrap()
            .iter()
            .map(|face| {
                let NodeData::Face(data) = model.node(face).unwrap().data() else {
                    panic!("face data");
                };
                model.geometry().surface(data.surface).unwrap().kind()
            })
            .collect();
        kinds.sort_by_key(|k| format!("{k:?}"));
        kinds
    }

    #[test]
    fn a_frustum_profile_names_a_cone_on_each_leaning_side() {
        // A cone the profile never brings to its apex, and both walls lean:
        // one outward and one inward, so the two run opposite ways round the
        // chart and the face flag has to carry the difference for each.
        let mut model = Model::new();
        let profile = profile_from(
            &mut model,
            &[
                Point::new(3.0, 0.0, 0.0),
                Point::new(5.0, 0.0, 0.0),
                Point::new(4.0, 0.0, 4.0),
                Point::new(2.0, 0.0, 4.0),
            ],
        );
        let built = make_revolution(&mut model, &profile, Axis::Z, TAU, T).unwrap();

        assert_eq!(
            surface_kinds(&model, &built.shape),
            vec![
                SurfaceKind::Cone,
                SurfaceKind::Cone,
                SurfaceKind::Plane,
                SurfaceKind::Plane
            ],
            "two leaning walls and two flat ends"
        );
        assert!(
            crate::check(&model, &built.shape, T).unwrap().is_valid(),
            "{}",
            crate::check(&model, &built.shape, T).unwrap()
        );

        // Pappus: the annulus between the two walls, turned about the axis.
        // Outer wall 5..4 and inner 3..2 over a height of 4, so each ring
        // section is a trapezium and the solid is the difference of two
        // frusta: (pi h / 3)(R1^2 + R1 R2 + R2^2) with the inner subtracted.
        let frustum =
            |a: f64, b: f64| std::f64::consts::PI * 4.0 / 3.0 * a.mul_add(a, b.mul_add(b, a * b));
        let exact = frustum(5.0, 4.0) - frustum(3.0, 2.0);
        let measured = volume_properties(&model, &built.shape, deflection(0.005), T)
            .unwrap()
            .mass;
        assert!(
            (measured - exact).abs() < exact * 1e-3,
            "frustum volume {measured} against {exact}"
        );
    }

    #[test]
    fn a_disc_revolved_a_full_turn_is_a_torus_seamed_both_ways() {
        // The case that decides whether seam handling is general: the profile
        // edge is *closed*, so the circle its one vertex sweeps bounds the face
        // across both the top and the bottom of the parameter rectangle. That
        // is a seam in `v` on a face already seamed in `u`, and the result has
        // to come out with the same counts `make_torus` gives for the same
        // solid.
        let (major, minor) = (5.0_f64, 2.0_f64);
        let mut model = Model::new();

        let frame = Frame::new(
            Point::new(major, 0.0, 0.0),
            -ogeom_math::Direction::Y,
            ogeom_math::Direction::X,
            T,
        )
        .unwrap();
        let circle = ogeom_math::Circle::new(frame, minor, T).unwrap();
        let start = model.add_vertex(ogeom_topo::VertexData::new(Point::new(
            major + minor,
            0.0,
            0.0,
        )));
        let edge = crate::build::make_edge_between(
            &mut model,
            ogeom_geom::CircleCurve::new(circle).into(),
            (0.0, TAU),
            &start,
            &start,
            T,
        )
        .unwrap()
        .shape;
        let surface = model
            .geometry_mut()
            .add_surface(ogeom_geom::PlaneSurface::new(ogeom_math::Plane::new(frame)).into());
        crate::attach_pcurve(
            &mut model,
            &edge,
            ogeom_geom::Circle2d::new(
                ogeom_math::Circle2::new(
                    ogeom_math::Frame2::new(Point2::ORIGIN, ogeom_math::Direction2::X),
                    minor,
                    T,
                )
                .unwrap(),
            )
            .into(),
            surface,
            ogeom_topo::Location::identity(),
            (0.0, TAU),
        )
        .unwrap();
        let wire = crate::make_wire(&mut model, std::slice::from_ref(&edge), T)
            .unwrap()
            .shape;
        let profile = crate::make_face_on(&mut model, surface, std::slice::from_ref(&wire), T)
            .unwrap()
            .shape;

        let built = make_revolution(&mut model, &profile, Axis::Z, TAU, T).unwrap();
        let primitive = crate::make_torus(&mut model, Frame::WORLD, major, minor, T).unwrap();

        let counts = |shape: &Shape, kind| explore_unique(&model, shape, kind).unwrap().len();
        for kind in [ShapeType::Face, ShapeType::Edge, ShapeType::Vertex] {
            assert_eq!(
                counts(&built.shape, kind),
                counts(&primitive.shape, kind),
                "{kind:?} count differs from make_torus's"
            );
        }
        assert_eq!(
            counts(&built.shape, ShapeType::Edge),
            2,
            "one seam each way"
        );
        assert_eq!(
            surface_kinds(&model, &built.shape),
            surface_kinds(&model, &primitive.shape),
            "a revolved disc is the torus make_torus builds, and should say so"
        );

        let shell = explore_unique(&model, &built.shape, ShapeType::Shell).unwrap()[0].clone();
        assert!(is_shell_closed(&model, &shell).unwrap());
        assert!(
            crate::check_tessellation(&model, &built.shape, deflection(0.02), T)
                .unwrap()
                .is_valid()
        );

        let exact = 2.0 * std::f64::consts::PI * std::f64::consts::PI * major * minor * minor;
        let mesh = triangulate(&model, &built.shape, deflection(0.02), T).unwrap();
        assert!(mesh.is_closed(), "the mesh has a slit in it");
        assert!(mesh.volume() > 0.0, "the solid is inside out");
        assert!(
            mesh.volume() > exact * 0.99 && mesh.volume() < exact,
            "{} against {exact}",
            mesh.volume()
        );
    }

    #[test]
    fn a_half_disc_on_the_axis_revolved_a_full_turn_is_a_sphere() {
        // A circle centred on the axis is a torus whose spine has shrunk to
        // a point: the sphere `make_sphere` builds. Its arc's latitude runs
        // from pole to pole, and the diameter lying on the axis sweeps
        // nothing.
        let radius = 3.0_f64;
        let mut model = Model::new();
        let frame = Frame::new(
            Point::ORIGIN,
            -ogeom_math::Direction::Y,
            ogeom_math::Direction::X,
            T,
        )
        .unwrap();
        let circle = ogeom_math::Circle::new(frame, radius, T).unwrap();
        let [south, north] = [-radius, radius]
            .map(|z| model.add_vertex(ogeom_topo::VertexData::new(Point::new(0.0, 0.0, z))));
        let half = core::f64::consts::FRAC_PI_2;
        let arc = crate::build::make_edge_between(
            &mut model,
            ogeom_geom::CircleCurve::new(circle).into(),
            (-half, half),
            &south,
            &north,
            T,
        )
        .unwrap()
        .shape;
        let diameter = crate::build::make_edge_between(
            &mut model,
            ogeom_geom::LineCurve::segment(
                Point::new(0.0, 0.0, radius),
                Point::new(0.0, 0.0, -radius),
                T,
            )
            .unwrap()
            .into(),
            (0.0, 2.0 * radius),
            &north,
            &south,
            T,
        )
        .unwrap()
        .shape;
        let surface = model
            .geometry_mut()
            .add_surface(ogeom_geom::PlaneSurface::new(ogeom_math::Plane::new(frame)).into());
        crate::attach_pcurve(
            &mut model,
            &arc,
            ogeom_geom::Circle2d::new(
                ogeom_math::Circle2::new(
                    ogeom_math::Frame2::new(Point2::ORIGIN, ogeom_math::Direction2::X),
                    radius,
                    T,
                )
                .unwrap(),
            )
            .into(),
            surface,
            ogeom_topo::Location::identity(),
            (-half, half),
        )
        .unwrap();
        crate::attach_pcurve(
            &mut model,
            &diameter,
            Line2d::segment(Point2::new(0.0, radius), Point2::new(0.0, -radius), T)
                .unwrap()
                .into(),
            surface,
            ogeom_topo::Location::identity(),
            (0.0, 2.0 * radius),
        )
        .unwrap();
        let wire = crate::make_wire(&mut model, &[arc, diameter], T)
            .unwrap()
            .shape;
        let profile = crate::make_face_on(&mut model, surface, std::slice::from_ref(&wire), T)
            .unwrap()
            .shape;

        let built = make_revolution(&mut model, &profile, Axis::Z, TAU, T).unwrap();
        assert_eq!(
            surface_kinds(&model, &built.shape),
            vec![SurfaceKind::Sphere]
        );
        let faces = explore_unique(&model, &built.shape, ShapeType::Face).unwrap();
        let data = model.node(&faces[0]).unwrap().data().as_face().unwrap();
        let Some(ogeom_geom::SurfaceGeometry::Sphere(sphere)) =
            model.geometry().surface(data.surface)
        else {
            panic!("the face is not on a sphere");
        };
        assert!(sphere.sphere().centre().distance(Point::ORIGIN) <= T.confusion());
        assert!((sphere.sphere().radius() - radius).abs() <= T.confusion());
        assert!(
            crate::check(&model, &built.shape, T).unwrap().is_valid(),
            "{}",
            crate::check(&model, &built.shape, T).unwrap()
        );
        // The ball's volume, 4 pi r^3 / 3, to the frustum test's bound for
        // the same mesh deflection.
        let exact = 4.0 / 3.0 * std::f64::consts::PI * radius.powi(3);
        let measured = volume_properties(&model, &built.shape, deflection(0.005), T)
            .unwrap()
            .mass;
        assert!(
            (measured - exact).abs() < exact * 1e-3,
            "ball volume {measured} against {exact}"
        );
    }

    /// The face a full turn about `z` sweeps from the arc over `range` of
    /// the circle of `radius` about the origin, in the meridian plane `xz`
    /// tilted about `x` by `tilt`, under `tol`; and whether it lies on a
    /// sphere.
    fn turned_arc(
        radius: f64,
        tilt: f64,
        range: (f64, f64),
        tol: Tolerances,
    ) -> (Model, Shape, bool) {
        let mut model = Model::new();
        let normal =
            ogeom_math::Direction::new(ogeom_math::Vector::new(0.0, -tilt.cos(), tilt.sin()), tol)
                .unwrap();
        let frame = Frame::new(Point::ORIGIN, normal, ogeom_math::Direction::X, tol).unwrap();
        let circle = ogeom_math::Circle::new(frame, radius, tol).unwrap();
        let curve: ogeom_geom::Curve = ogeom_geom::CircleCurve::new(circle).into();
        let [from, to] = [range.0, range.1].map(|t| {
            let at = curve.point_at(t, tol).unwrap();
            model.add_vertex(ogeom_topo::VertexData::new(at))
        });
        let arc = crate::build::make_edge_between(&mut model, curve, range, &from, &to, tol)
            .unwrap()
            .shape;
        let built = make_revolution(&mut model, &arc, Axis::Z, TAU, tol).unwrap();
        let on_sphere = surface_kinds(&model, &built.shape).contains(&SurfaceKind::Sphere);
        (model, built.shape, on_sphere)
    }

    /// A sphere's chart holds a pole only for an end on the axis, and the
    /// profile's own meridian only for a circle in it: an end standing off
    /// the axis by more than the confusion distance at a latitude within
    /// the angular tolerance of a pole, or a plane tilted within the
    /// angular tolerance but past the confusion distance at the circle's
    /// reach, is no sphere's face. Each turned face is valid where it is
    /// built on a sphere; at a radius of a thousand kilometres in
    /// millimetres and of a kilometre in metres, the end half an angular
    /// tolerance short of the pole stands 5e-7 off the axis, five times the
    /// confusion distance, as the tilted circle's points stand off its
    /// meridian.
    #[test]
    fn a_turned_arc_near_a_pole_or_off_its_meridian_is_a_sphere_only_where_valid() {
        use core::f64::consts::{FRAC_PI_2, FRAC_PI_4};
        let half = 0.5 * T.angular();
        for (radius, tol) in [(1e6, T), (1000.0, Tolerances::metres())] {
            let cases = [
                ("short of the pole", 0.0, (-FRAC_PI_4, FRAC_PI_2 - half)),
                ("tilted", half, (-FRAC_PI_4, FRAC_PI_4)),
                ("to the pole", 0.0, (-FRAC_PI_4, FRAC_PI_2)),
            ];
            for (what, tilt, range) in cases {
                let (model, face, on_sphere) = turned_arc(radius, tilt, range, tol);
                let diagnosis = crate::check(&model, &face, tol).unwrap();
                assert!(
                    !on_sphere || diagnosis.is_valid(),
                    "radius {radius}, {what}: {diagnosis}"
                );
                if what == "to the pole" {
                    assert!(on_sphere, "radius {radius}, {what}: not a sphere");
                } else {
                    assert!(!on_sphere, "radius {radius}, {what}: a sphere");
                }
            }
        }
    }

    #[test]
    fn a_full_turn_consumes_the_profile_face_but_not_its_edges() {
        // The profile of a full turn is an interior cross-section of the
        // result: no face of the solid is it, so it is deleted. Its edges are a
        // different matter: each survives as the seam of the face it made, and
        // reporting them deleted would break a reference to an edge that is
        // still right there.
        let mut model = Model::new();
        let profile = ring_profile(&mut model, 3.0, 2.0);
        let edge = model
            .children_of(&model.children_of(&profile).unwrap()[0])
            .unwrap()[0]
            .clone();

        let built = make_revolution(&mut model, &profile, Axis::Z, TAU, T).unwrap();
        assert!(
            built.history.is_deleted(&profile),
            "the profile is interior"
        );
        assert!(!built.history.is_deleted(&edge), "its edges are not");
        assert_eq!(
            built.history.generated(&edge).len(),
            1,
            "the lateral face it made"
        );

        // A partial turn keeps the profile as its near cap, so nothing is
        // deleted at all.
        let mut model = Model::new();
        let profile = ring_profile(&mut model, 3.0, 2.0);
        let partial = make_revolution(&mut model, &profile, Axis::Z, 1.0, T).unwrap();
        assert!(!partial.history.is_deleted(&profile));
    }

    #[test]
    fn a_profile_crossing_the_axis_is_refused_rather_than_swept_through_itself() {
        // The solid would have a finite, plausible volume that counts part of
        // space twice, and nothing downstream could tell.
        let mut model = Model::new();
        let profile = profile_from(
            &mut model,
            &[
                Point::new(-1.0, 0.0, 0.0),
                Point::new(2.0, 0.0, 0.0),
                Point::new(2.0, 0.0, 1.0),
                Point::new(-1.0, 0.0, 1.0),
            ],
        );
        let err = make_revolution(&mut model, &profile, Axis::Z, TAU, T).unwrap_err();
        assert!(
            err.to_string().contains("through itself"),
            "unexpected message: {err}"
        );

        // And the crossing is a third of the way along the bottom edge, which
        // no evenly spaced sample lands on. Testing the distance to the axis
        // would have missed it; testing which side of the axis the profile is
        // on does not.
        let mut model = Model::new();
        let grazing = profile_from(
            &mut model,
            &[
                Point::new(-1.0, 0.0, 0.0),
                Point::new(2.0, 0.0, 0.0),
                Point::new(2.0, 0.0, 3.0),
                Point::new(-1.0, 0.0, 3.0),
            ],
        );
        assert!(make_revolution(&mut model, &grazing, Axis::Z, TAU, T).is_err());
    }

    #[test]
    fn a_profile_grazing_the_axis_between_samples_is_refused_exactly() {
        // The case no sampled check sees. The bottom of this profile is the
        // quadratic Bezier x(t) = (1 - 3t)^2: it dips to touch the axis
        // tangentially at t = 1/3 (not on any evenly spaced sample grid) and
        // comes back without ever changing side, so the radial direction
        // never reverses either. Sampling sees a profile clear of the axis;
        // the extrema layer sees the stationary approach that reaches it,
        // and the revolution would pinch to a point mid-face there.
        let mut model = Model::new();
        let frame = Frame::new(
            Point::new(1.0, 0.0, 0.0),
            -ogeom_math::Direction::Y,
            ogeom_math::Direction::X,
            T,
        )
        .unwrap();
        let surface = model
            .geometry_mut()
            .add_surface(ogeom_geom::PlaneSurface::new(ogeom_math::Plane::new(frame)).into());
        let flat = |p: ogeom_math::Point| {
            let l = frame.to_local(p);
            Point2::new(l.x, l.y)
        };

        let controls = [
            Point::new(1.0, 0.0, 0.0),
            Point::new(-2.0, 0.0, 0.5),
            Point::new(4.0, 0.0, 1.0),
        ];
        let corners = [
            controls[0],
            controls[2],
            Point::new(5.0, 0.0, 1.0),
            Point::new(5.0, 0.0, 0.0),
        ];
        let vertices: Vec<Shape> = corners
            .iter()
            .map(|p| model.add_vertex(ogeom_topo::VertexData::new(*p)))
            .collect();

        let knots = ogeom_math::KnotVector::new(vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0], 2).unwrap();
        let dip: ogeom_geom::Curve =
            ogeom_geom::BSplineCurve::new(knots.clone(), controls.to_vec(), T)
                .unwrap()
                .into();
        let mut edges = vec![
            crate::build::make_edge_between(
                &mut model,
                dip,
                (0.0, 1.0),
                &vertices[0],
                &vertices[1],
                T,
            )
            .unwrap()
            .shape,
        ];
        crate::attach_pcurve(
            &mut model,
            &edges[0],
            ogeom_geom::BSpline2d::new(knots, controls.iter().map(|p| flat(*p)).collect(), T)
                .unwrap()
                .into(),
            surface,
            ogeom_topo::Location::identity(),
            (0.0, 1.0),
        )
        .unwrap();
        for i in 1..corners.len() {
            let (a, b) = (corners[i], corners[(i + 1) % corners.len()]);
            let edge = crate::build::make_edge_between(
                &mut model,
                ogeom_geom::LineCurve::segment(a, b, T).unwrap().into(),
                (0.0, a.distance(b)),
                &vertices[i],
                &vertices[(i + 1) % corners.len()],
                T,
            )
            .unwrap()
            .shape;
            crate::attach_pcurve(
                &mut model,
                &edge,
                Line2d::segment(flat(a), flat(b), T).unwrap().into(),
                surface,
                ogeom_topo::Location::identity(),
                (0.0, a.distance(b)),
            )
            .unwrap();
            edges.push(edge);
        }
        let wire = crate::build::make_wire(&mut model, &edges, T)
            .unwrap()
            .shape;
        let profile = crate::build::make_face_on(&mut model, surface, &[wire], T)
            .unwrap()
            .shape;

        let err = make_revolution(&mut model, &profile, Axis::Z, TAU, T).unwrap_err();
        assert!(
            err.to_string().contains("touches the axis"),
            "unexpected message: {err}"
        );
    }

    #[test]
    fn a_profile_meeting_the_axis_tangentially_at_an_end_revolves_to_a_point() {
        // A quarter disc whose arc leaves the axis along it, as a ball's arc
        // does where the ball touches the edge it is rolled round: the arc
        // meets the axis at its end only, so the turn closes there to a point,
        // and the solid is what Pappus gives, the quarter disc's area times
        // the way its centroid travels.
        let mut model = Model::new();
        let frame = |at: Point| {
            Frame::new(at, -ogeom_math::Direction::Y, ogeom_math::Direction::X, T).unwrap()
        };
        let surface = model.geometry_mut().add_surface(
            ogeom_geom::PlaneSurface::new(ogeom_math::Plane::new(frame(Point::ORIGIN))).into(),
        );
        let flat = |p: Point| Point2::new(p.x, p.z);
        let corners = [
            Point::new(1.0, 0.0, 1.0),
            Point::ORIGIN,
            Point::new(1.0, 0.0, 0.0),
        ];
        let vertices: Vec<Shape> = corners
            .iter()
            .map(|p| model.add_vertex(ogeom_topo::VertexData::new(*p)))
            .collect();
        let quarter = (std::f64::consts::FRAC_PI_2, std::f64::consts::PI);
        let circle = ogeom_math::Circle::new(frame(corners[2]), 1.0, T).unwrap();
        let arc = crate::build::make_edge_between(
            &mut model,
            ogeom_geom::CircleCurve::new(circle).into(),
            quarter,
            &vertices[0],
            &vertices[1],
            T,
        )
        .unwrap()
        .shape;
        crate::attach_pcurve(
            &mut model,
            &arc,
            ogeom_geom::Circle2d::new(
                ogeom_math::Circle2::new(
                    ogeom_math::Frame2::new(flat(corners[2]), ogeom_math::Direction2::X),
                    1.0,
                    T,
                )
                .unwrap(),
            )
            .into(),
            surface,
            ogeom_topo::Location::identity(),
            quarter,
        )
        .unwrap();
        let mut edges = vec![arc];
        for i in 1..3 {
            let (a, b) = (corners[i], corners[(i + 1) % 3]);
            let edge = crate::build::make_edge_between(
                &mut model,
                ogeom_geom::LineCurve::segment(a, b, T).unwrap().into(),
                (0.0, a.distance(b)),
                &vertices[i],
                &vertices[(i + 1) % 3],
                T,
            )
            .unwrap()
            .shape;
            crate::attach_pcurve(
                &mut model,
                &edge,
                Line2d::segment(flat(a), flat(b), T).unwrap().into(),
                surface,
                ogeom_topo::Location::identity(),
                (0.0, a.distance(b)),
            )
            .unwrap();
            edges.push(edge);
        }
        let wire = crate::build::make_wire(&mut model, &edges, T)
            .unwrap()
            .shape;
        let profile = crate::build::make_face_on(&mut model, surface, &[wire], T)
            .unwrap()
            .shape;

        let turn = std::f64::consts::FRAC_PI_2;
        let built = make_revolution(&mut model, &profile, Axis::Z, turn, T).unwrap();
        let shell = explore_unique(&model, &built.shape, ShapeType::Shell).unwrap()[0].clone();
        assert!(is_shell_closed(&model, &shell).unwrap());
        let pi = std::f64::consts::PI;
        let exact = turn * (1.0 - 4.0 / (3.0 * pi)) * pi / 4.0;
        let measured = volume_properties(&model, &built.shape, deflection(1e-3), T)
            .unwrap()
            .mass;
        assert_relative_eq!(measured, exact, max_relative = 1e-9);
    }

    #[test]
    fn a_turn_that_goes_nowhere_or_too_far_is_refused() {
        let mut model = Model::new();
        let profile = ring_profile(&mut model, 3.0, 2.0);
        for angle in [0.0, -1.0, TAU * 1.5, f64::NAN, f64::INFINITY] {
            assert!(
                make_revolution(&mut model, &profile, Axis::Z, angle, T).is_err(),
                "accepted {angle}"
            );
        }
    }

    #[test]
    fn a_square_swept_upward_is_a_box() {
        let mut model = Model::new();
        let face = square(&mut model, 2.0);
        let built = make_prism(&mut model, &face, Vector::new(0.0, 0.0, 3.0), T).unwrap();

        let counts = |kind| explore_unique(&model, &built.shape, kind).unwrap().len();
        assert_eq!(counts(ShapeType::Face), 6);
        assert_eq!(counts(ShapeType::Edge), 12);
        assert_eq!(counts(ShapeType::Vertex), 8);

        let shell = explore_unique(&model, &built.shape, ShapeType::Shell).unwrap()[0].clone();
        assert!(is_shell_closed(&model, &shell).unwrap());

        let props = volume_properties(&model, &built.shape, deflection(0.01), T).unwrap();
        assert_relative_eq!(props.mass, 12.0, epsilon = 1e-9);
    }

    #[test]
    fn the_far_end_is_the_same_rings_at_a_different_place() {
        // One profile, two placements of its rings: a copy of the rings
        // would double the geometry and let the two ends drift apart under
        // a later edit. Each end is a face node of its own, since a node
        // carries one identity and the ends carry different roles.
        let mut model = Model::new();
        let face = square(&mut model, 1.0);
        let surface_of =
            |model: &Model, f: &Shape| model.node(f).unwrap().data().as_face().unwrap().surface;
        let surface = surface_of(&model, &face);
        let ring = model.children_of(&face).unwrap()[0].clone();
        let before = model.node_count();
        let built = make_prism(&mut model, &face, Vector::new(0.0, 0.0, 1.0), T).unwrap();

        let faces = explore_unique(&model, &built.shape, ShapeType::Face).unwrap();
        let ends: Vec<&Shape> = faces
            .iter()
            .filter(|f| surface_of(&model, f) == surface)
            .collect();
        assert_eq!(ends.len(), 2, "both ends lie on the profile's surface");
        assert!(
            !ends[0].is_partner(ends[1]),
            "each end is a node of its own"
        );
        for end in &ends {
            assert!(!end.is_partner(&face), "and neither is the profile's");
            let rings = model.children_of(end).unwrap();
            assert!(
                rings.len() == 1 && rings[0].is_partner(&ring),
                "over the profile's ring"
            );
        }

        // Four side faces, four rails, two caps, a shell and a solid, but no
        // second copy of the profile's four edges or four vertices.
        assert!(
            model.node_count() - before < 20,
            "sweeping copied more than it should have: {} new nodes",
            model.node_count() - before
        );
    }

    #[test]
    fn a_swept_edge_is_reported_as_both_surviving_and_generating() {
        // A swept edge is consumed into the bottom of the prism *and* makes the
        // lateral face. Recording one and not the other is how a reference to
        // "that edge", or to "the face it made", resolves to nothing.
        let mut model = Model::new();
        let face = square(&mut model, 1.0);
        let edge = model
            .children_of(&model.children_of(&face).unwrap()[0])
            .unwrap()[0]
            .clone();

        let built = make_prism(&mut model, &face, Vector::new(0.0, 0.0, 1.0), T).unwrap();
        let generated = built.history.generated(&edge);
        assert_eq!(
            generated.len(),
            2,
            "the lateral face and the displaced edge, got {generated:?}"
        );
        assert!(!built.history.is_deleted(&edge), "the edge survives");
    }

    #[test]
    fn an_arc_sweeps_into_a_cylindrical_face_not_a_flat_one() {
        // The lateral surface is the extrusion of the edge's own curve, so it is
        // exact for whatever the edge was. Approximating every side as a plane
        // would make a swept arc visibly faceted and its area wrong.
        let mut model = Model::new();
        let (radius, height) = (2.0_f64, 5.0);
        let cylinder = crate::make_cylinder(&mut model, Frame::WORLD, radius, 1.0, T).unwrap();
        let rim = explore_unique(&model, &cylinder.shape, ShapeType::Edge)
            .unwrap()
            .into_iter()
            .find(|e| {
                model
                    .node(e)
                    .and_then(|n| n.data().as_edge())
                    .and_then(ogeom_topo::EdgeData::curve3d)
                    .is_some_and(|r| matches!(r, EdgeRepr::Curve3d { range, .. } if range.1 > 6.0))
            })
            .expect("the cylinder has a full circular rim");

        let built = make_prism(&mut model, &rim, Vector::new(0.0, 0.0, height), T).unwrap();
        assert_eq!(model.kind_of(&built.shape).unwrap(), ShapeType::Face);

        let mesh = triangulate(&model, &built.shape, deflection(0.005), T).unwrap();
        let area = mesh.area();
        let exact = std::f64::consts::TAU * radius * height;
        assert!(
            area < exact,
            "an inscribed area cannot exceed the surface's"
        );
        assert!(area > exact * 0.999, "{area} against {exact}");
    }

    #[test]
    fn a_wire_sweeps_into_an_open_shell() {
        let mut model = Model::new();
        let face = square(&mut model, 2.0);
        let wire = model.children_of(&face).unwrap()[0].clone();

        let built = make_prism(&mut model, &wire, Vector::new(0.0, 0.0, 3.0), T).unwrap();
        assert_eq!(model.kind_of(&built.shape).unwrap(), ShapeType::Shell);
        assert_eq!(
            explore_unique(&model, &built.shape, ShapeType::Face)
                .unwrap()
                .len(),
            4,
            "one side per edge, and no ends"
        );
    }

    #[test]
    fn a_sweep_that_goes_nowhere_is_refused() {
        let mut model = Model::new();
        let face = square(&mut model, 1.0);
        for vector in [
            Vector::ZERO,
            Vector::new(f64::NAN, 0.0, 0.0),
            Vector::new(0.0, 0.0, f64::INFINITY),
        ] {
            assert!(make_prism(&mut model, &face, vector, T).is_err());
        }
    }

    #[test]
    fn a_profile_that_has_been_placed_sweeps_where_it_actually_sits() {
        // A placed profile's edges arrive at a location, and the lateral
        // surface is built from the edge's *stored* curve. Building it without
        // the placement puts every side wall back at the origin.
        let mut model = Model::new();
        let face = square(&mut model, 2.0);
        let moved = crate::transformed(
            &mut model,
            &face,
            Transform::translation(Vector::new(10.0, 0.0, 0.0)),
        )
        .unwrap()
        .shape;

        let built = make_prism(&mut model, &moved, Vector::new(0.0, 0.0, 3.0), T).unwrap();
        let mesh = triangulate(&model, &built.shape, deflection(0.01), T).unwrap();
        assert!(mesh.is_closed(), "the mesh has a slit in it");
        assert_relative_eq!(mesh.volume(), 12.0, epsilon = 1e-9);

        let props = volume_properties(&model, &built.shape, deflection(0.01), T).unwrap();
        assert!(
            props.centre.distance(Point::new(11.0, 1.0, 3.5)) < 1e-9,
            "got {:?}",
            props.centre
        );
    }

    #[test]
    fn a_profile_placed_with_a_scale_sweeps_at_the_size_it_is_now() {
        // A placement may carry a uniform scale, and a scale stretches a line's
        // parameter with it, because that parameter is a length. The edge's
        // range is in the stored curve's parameter and the lateral surface's
        // `u` is in the placed one's, so a range copied across unchanged would
        // trim the surface at the wrong place: here, at half of it.
        let mut model = Model::new();
        let face = square(&mut model, 2.0);
        let scaled = crate::transformed(
            &mut model,
            &face,
            Transform::scaling(Point::ORIGIN, 2.0, T).unwrap(),
        )
        .unwrap()
        .shape;

        let built = make_prism(&mut model, &scaled, Vector::new(0.0, 0.0, 3.0), T).unwrap();
        let mesh = triangulate(&model, &built.shape, deflection(0.01), T).unwrap();
        assert!(mesh.is_closed(), "the mesh has a slit in it");
        // A four-by-four square, three tall.
        assert_relative_eq!(mesh.volume(), 48.0, epsilon = 1e-9);
    }

    #[test]
    fn a_face_swept_within_its_own_plane_is_refused() {
        // It encloses no volume, and the two ends would land on top of each
        // other. Building it anyway gives a solid whose faces all have area and
        // which measures zero, which is the shape of answer that gets trusted.
        let mut model = Model::new();
        let face = square(&mut model, 1.0);
        let err = make_prism(&mut model, &face, Vector::new(1.0, 1.0, 0.0), T).unwrap_err();
        assert!(
            err.to_string().contains("encloses no volume"),
            "unexpected message: {err}"
        );
        // A wire has no side for the sweep to lie in, so the same vector is
        // fine there; it makes a perfectly good open shell.
        let wire = model.children_of(&face).unwrap()[0].clone();
        assert!(make_prism(&mut model, &wire, Vector::new(1.0, 1.0, 0.0), T).is_ok());
    }

    #[test]
    fn a_vertex_is_not_something_this_sweeps() {
        // A vertex sweeps into an edge, which is a real operation, but it is
        // not one this returns, and claiming otherwise by returning something
        // of the wrong kind would be worse than saying so.
        let mut model = Model::new();
        let vertex = model.add_point(Point::ORIGIN);
        assert!(make_prism(&mut model, &vertex, Vector::Z, T).is_err());
    }

    /// The circular outline encloses the polygon, but its inscribed
    /// 16-gon does not. Reversing both walls can preserve the volume
    /// while leaving the two caps facing into the material.
    #[test]
    fn thin_polygonal_bore_keeps_both_sweep_caps_facing_out() {
        use core::f64::consts::PI;

        let mut model = Model::new();
        let circle = Circle::new(Frame::WORLD, 10.0, T).unwrap();
        let rim = crate::make_edge(
            &mut model,
            ogeom_geom::CircleCurve::new(circle).into(),
            (0.0, TAU),
            T,
        )
        .unwrap()
        .shape;
        let outline = make_wire(&mut model, &[rim], T).unwrap().shape;
        let angle = TAU / 64.0;
        let corners: Vec<_> = (0..64)
            .map(|i| {
                let (s, c) = (f64::from(i) * angle).sin_cos();
                Point::new(9.9 * c, 9.9 * s, 0.0)
            })
            .collect();
        let hole = crate::make_polygon(&mut model, &corners, true, T)
            .unwrap()
            .shape;
        let profile = crate::make_face(
            &mut model,
            ogeom_geom::PlaneSurface::new(ogeom_math::Plane::new(Frame::WORLD)).into(),
            &[outline, hole],
            T,
        )
        .unwrap()
        .shape;
        let axis = Axis::new(Point::new(-20.0, 0.0, 0.0), -Direction::Y);
        let prism = make_prism(&mut model, &profile, Vector::Z * 5.0, T).unwrap();
        let turn = make_revolution(&mut model, &profile, axis, PI / 2.0, T).unwrap();
        // The disc less 64 triangles, times the distance its centroid
        // travels. Allow roundoff in summing the signed face integrals.
        let area = 100.0 * PI - 32.0 * 9.9_f64.powi(2) * angle.sin();
        for (built, travel) in [(prism, 5.0), (turn, 10.0 * PI)] {
            let diagnosis = crate::check(&model, &built.shape, T).unwrap();
            assert!(diagnosis.is_valid(), "{diagnosis}");
            let volume = volume_properties(&model, &built.shape, deflection(1e-4), T)
                .unwrap()
                .mass;
            assert_relative_eq!(volume, area * travel, max_relative = 1e-9);
        }
    }

    /// A face whose hole is wound like its outline revolves into the ring
    /// with the hole's tube taken out, as one wound the other way does.
    #[test]
    fn a_hole_wound_either_way_revolves_hollow() {
        use core::f64::consts::{PI, TAU};
        let upright = Frame::new(
            Point::ORIGIN,
            -ogeom_math::Direction::Y,
            ogeom_math::Direction::X,
            T,
        )
        .unwrap();
        for (hole_normal, turn) in [(1.0, TAU), (-1.0, TAU), (1.0, 2.0), (-1.0, 2.0)] {
            let mut model = Model::new();
            let corners: Vec<Point> = [(5.0, 0.0), (9.0, 0.0), (9.0, 4.0), (5.0, 4.0)]
                .iter()
                .map(|&(x, y)| upright.to_world(Point::new(x, y, 0.0)))
                .collect();
            let outline = crate::build::make_polygon(&mut model, &corners, true, T)
                .unwrap()
                .shape;
            let seat = Frame::new(
                upright.to_world(Point::new(7.0, 2.0, 0.0)),
                ogeom_math::Direction::new(upright.z().vector() * hole_normal, T).unwrap(),
                upright.x(),
                T,
            )
            .unwrap();
            let circle = Circle::new(seat, 1.0, T).unwrap();
            let ring = crate::build::make_edge(
                &mut model,
                ogeom_geom::CircleCurve::new(circle).into(),
                (0.0, TAU),
                T,
            )
            .unwrap()
            .shape;
            let hole = make_wire(&mut model, &[ring], T).unwrap().shape;
            let profile = crate::build::make_face(
                &mut model,
                ogeom_geom::PlaneSurface::new(ogeom_math::Plane::new(upright)).into(),
                &[outline, hole],
                T,
            )
            .unwrap()
            .shape;
            let axis = ogeom_math::Axis::new(Point::ORIGIN, ogeom_math::Direction::Z);
            let built = crate::make_revolution(&mut model, &profile, axis, turn, T).unwrap();
            let volume = volume_properties(&model, &built.shape, Deflection::default(), T)
                .unwrap()
                .mass;
            // Pappus: the section's area swept round its centroid's circle.
            let want = turn * 7.0 * (16.0 - PI);
            assert_relative_eq!(volume, want, max_relative = 1e-9);
        }
    }
}
