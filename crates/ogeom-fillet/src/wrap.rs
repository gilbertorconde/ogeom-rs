//! A convex round carried round the end of a concave round whose ball
//! rests on the far edge of the narrow face beside it.
//!
//! The concave edge's fill is tangent to its wide face `F1`. A convex edge
//! of `F1` and a side face `G`, ending where the concave edge ends, runs
//! on tangent into the arc where the fill meets `G`. Its round is the ball
//! rolling between `G` and `F1` along the edge, then between `G` and the
//! fill round the arc: where the fill is a cylinder of radius `rs` square
//! to `G`, that is the torus on the fill's axis of major radius `rs + rc`
//! and minor radius `rc`, tangent to `G` along its circle of radius
//! `rs + rc` and to the fill along its circle of radius `rs`. Where the
//! fill touches `F1` its section is the convex band's own, so the two join
//! tangent there; past the narrow face's far edge it runs on until the
//! face there trims it, as a round ending on an edge left sharp does.
//!
//! The engine rounds neither the edge and the arc as one chain nor the
//! two in turn (the edge's band runs on under the fill). The round is put
//! together from three it does build: the concave edge alone; then the
//! arc alone on what it built, which leaves a planar wall in the section
//! square to the convex edge where the arc begins, the band's section; and
//! the convex edge alone on the solid, whose band, taken on the near side
//! of that section, is cut from the second.

use crate::contact_region::{Path, Reading, lies_in};
use core::fmt::Display;
use ogeom_algo::Built;
use ogeom_core::{OgeomError, OgeomResult, Tolerances};
use ogeom_geom::SurfaceGeometry;
use ogeom_math::{Direction, Frame, Point, Vector};
use ogeom_topo::{Model, Shape, ShapeType};

/// How a step is rounded: the solid, and its edges with their radii.
pub(crate) type Rounder<'a> =
    dyn Fn(&mut Model, &Shape, &[(Shape, f64)]) -> OgeomResult<Built> + 'a;

/// A request refused because a concave round resting on the far edge of
/// the narrow face beside it meets a convex round of the request at a
/// vertex: the two edges with their radii, and the refusal's words.
pub(crate) struct RolledAtConvex {
    pub(crate) seam: (Shape, f64),
    pub(crate) convex: (Shape, f64),
    pub(crate) words: String,
}

impl RolledAtConvex {
    /// The refusal, with why the convex round is not carried round the
    /// fill's end.
    fn refused(&self, why: impl Display) -> OgeomError {
        ogeom_core::ogeom_err!(
            Construction,
            "{}: {why}; see docs/CAPABILITIES.md, fillet.edge-blends",
            self.words
        )
    }
}

/// The request rounded with the convex round carried round the fill's end
/// (see the module), or its refusal by name with why not. It is built
/// where the request is the concave edge and the convex edge, each at one
/// radius; the convex edge lies on one face of the concave edge's, `F1`,
/// and a side face `G`, both planar; rounding the concave edge leaves one
/// piece of the convex edge, from its other end to the point `p` where the
/// arc on the fill begins, and a fill there of the concave radius about an
/// axis square to `G`; the convex round's contacts lie on their faces (on
/// `F1` and `G` along the edge, on `G` and the fill round the arc); and
/// each step builds. The result must be valid, with no face left in the
/// section's plane near `p` and `p` outside it, the corner rounded away.
///
/// # Errors
///
/// The refusal, or [`OgeomError::Cancelled`].
pub(crate) fn wrapped(
    model: &mut Model,
    solid: &Shape,
    asked: &[(Shape, f64)],
    rolled: &RolledAtConvex,
    round: &Rounder<'_>,
    tol: Tolerances,
) -> OgeomResult<Built> {
    match wrap(model, solid, asked, rolled, round, tol) {
        Ok(Ok(built)) => Ok(built),
        Ok(Err(why)) => Err(rolled.refused(why)),
        Err(OgeomError::Cancelled) => Err(OgeomError::Cancelled),
        Err(other) => Err(rolled.refused(format!("reading it failed ({other})"))),
    }
}

/// [`wrapped`], `Ok(Err(why))` where it is refused.
fn wrap(
    model: &mut Model,
    solid: &Shape,
    asked: &[(Shape, f64)],
    rolled: &RolledAtConvex,
    round: &Rounder<'_>,
    tol: Tolerances,
) -> OgeomResult<Result<Built, String>> {
    let (seam, convex) = (&rolled.seam, &rolled.convex);
    for (edge, radius) in asked {
        let own = if edge.is_same(&seam.0) {
            seam.1
        } else if edge.is_same(&convex.0) {
            convex.1
        } else {
            return Ok(Err("the request holds other edges".into()));
        };
        if (*radius - own).abs() > tol.confusion() {
            return Ok(Err("an edge is asked at two radii".into()));
        }
    }
    let (rs, rc) = (seam.1, convex.1);
    let faces = |edge: &Shape| ogeom_topo::ancestors_of(model, solid, edge, ShapeType::Face);
    let (seam_faces, convex_faces) = (faces(&seam.0)?, faces(&convex.0)?);
    if seam_faces.len() != 2 || convex_faces.len() != 2 {
        return Ok(Err("an edge is not between two faces".into()));
    }
    let shared: Vec<&Shape> = convex_faces
        .iter()
        .filter(|f| seam_faces.iter().any(|s| s.is_same(f)))
        .collect();
    let ([wide], Some(side)) = (
        &shared[..],
        convex_faces
            .iter()
            .find(|f| shared.iter().all(|s| !s.is_same(f))),
    ) else {
        return Ok(Err(
            "the convex edge shares no one face with the concave edge".into(),
        ));
    };
    let (Some(wide), Some(side)) = (plane_of(model, wide, tol)?, plane_of(model, side, tol)?)
    else {
        return Ok(Err("the convex edge's faces are not both planes".into()));
    };
    let Some((far, near)) = ends_from_seam(model, &convex.0, &seam.0)? else {
        return Ok(Err(
            "the convex edge does not end at the concave edge's end".into(),
        ));
    };

    // Along the whole edge on the solid first, before any round is built:
    // below the wide face rounding the concave edge leaves the side face
    // as it is.
    let (n1, n2) = (wide.1, side.1);
    let centre = -(n1 + n2) * (rc / (1.0 + n1.dot(n2)));
    if let Some(why) = along_edge_off(model, solid, (far, near), centre, (wide, side), rc, tol)? {
        return Ok(Err(why));
    }

    let mut scratch = model.clone();
    let first = match step(round(&mut scratch, solid, std::slice::from_ref(seam)))? {
        Ok(built) => built,
        Err(why) => return Ok(Err(format!("the concave edge alone is refused ({why})"))),
    };
    let Some((p, arc)) = convex_meets_arc(&scratch, &first.shape, far, near, wide, side, tol)?
    else {
        return Ok(Err(
            "rounding the concave edge leaves the convex edge other than as one piece running \
             into an arc on the fill"
                .into(),
        ));
    };
    let Some((q, fill)) = arc_and_fill(&scratch, &first.shape, &arc, p, side, tol)? else {
        return Ok(Err(
            "the arc on the fill is not between the side face and one fill face".into(),
        ));
    };
    let Some(axis_at_g) = fill_axis_at(&scratch, &fill, side, rs, tol)? else {
        return Ok(Err(format!(
            "the fill is not a cylinder of radius {rs} about an axis square to the side face"
        )));
    };
    let contacts = Contacts {
        far,
        p,
        q,
        axis_at_g,
        centre,
        wide,
        side,
        rs,
        rc,
    };
    if let Some(why) = contacts_off(&scratch, &first.shape, &fill, contacts, tol)? {
        return Ok(Err(why));
    }
    let second = match step(round(&mut scratch, &first.shape, &[(arc, rc)]))? {
        Ok(built) => built,
        Err(why) => {
            return Ok(Err(format!(
                "the arc where the fill meets the side face is refused alone ({why})"
            )));
        }
    };
    let alone = match step(round(&mut scratch, solid, std::slice::from_ref(convex)))? {
        Ok(built) => built,
        Err(why) => return Ok(Err(format!("the convex edge alone is refused ({why})"))),
    };
    let band = ogeom_bool::cut(&mut scratch, solid, &alone.shape, tol)?.shape;
    let along = (far - p).normalized(tol)?;
    let reach = 4.0 * reach_of(&scratch, solid, tol)?;
    let near_side = half_space(&mut scratch, p, along, reach, tol)?;
    let before_p = ogeom_bool::common(&mut scratch, &band, &near_side, tol)?.shape;
    let cut = ogeom_bool::cut(&mut scratch, &second.shape, &before_p, tol)?;
    if !ogeom_algo::check(&scratch, &cut.shape, tol)?.is_valid() {
        return Ok(Err("the round fails its check".into()));
    }
    if wall_at(&scratch, &cut.shape, p, along, rs + rc, tol)? {
        return Ok(Err(
            "the convex band and the round about the fill's end do not meet whole where the \
             fill touches the wide face"
                .into(),
        ));
    }
    if ogeom_algo::classify_in_solid_exact(&scratch, &cut.shape, p, tol)?
        != ogeom_algo::Containment::Out
    {
        return Ok(Err(
            "the corner where the fill meets the side face is not rounded away".into(),
        ));
    }
    *model = scratch;
    let mut history = first.history.then(&second.history).then(&cut.history);
    for face in ogeom_topo::explore_unique(model, &cut.shape, ShapeType::Face)? {
        if is_wrap_face(model, &face, along, contacts, tol)? {
            history.generate(&convex.0, face);
        }
    }
    Ok(Ok(Built::new(cut.shape, history)))
}

/// A step's build, or why it is refused; a cancel goes on up.
fn step(built: OgeomResult<Built>) -> OgeomResult<Result<Built, OgeomError>> {
    match built {
        Ok(built) => Ok(Ok(built)),
        Err(OgeomError::Cancelled) => Err(OgeomError::Cancelled),
        Err(refused) => Ok(Err(refused)),
    }
}

/// A planar face's plane, placed: a point on it and its outward unit
/// normal; `None` on another surface.
fn plane_of(model: &Model, face: &Shape, tol: Tolerances) -> OgeomResult<Option<(Point, Vector)>> {
    let planar = model
        .node(face)
        .and_then(|n| n.data().as_face())
        .and_then(|d| model.geometry().surface(d.surface))
        .is_some_and(|s| matches!(s, SurfaceGeometry::Plane(_)));
    if !planar {
        return Ok(None);
    }
    Ok(Some(ogeom_algo::face_normal(model, face, tol)?))
}

/// Whether `face` lies on the plane through `at` square to `normal`,
/// facing the way `normal` points.
fn face_on(
    model: &Model,
    face: &Shape,
    (at, normal): (Point, Vector),
    tol: Tolerances,
) -> OgeomResult<bool> {
    let Some((origin, n)) = plane_of(model, face, tol)? else {
        return Ok(false);
    };
    Ok(n.dot(normal) > 0.0
        && n.cross(normal).magnitude() <= tol.angular()
        && (origin - at).dot(normal).abs() <= tol.confusion())
}

/// The convex edge's two end points, the one away from the concave edge
/// first; `None` where they do not share exactly one vertex.
fn ends_from_seam(
    model: &Model,
    convex: &Shape,
    seam: &Shape,
) -> OgeomResult<Option<(Point, Point)>> {
    let (Some((a, b)), Some((c, d))) = (
        ogeom_algo::edge_vertices(model, convex)?,
        ogeom_algo::edge_vertices(model, seam)?,
    ) else {
        return Ok(None);
    };
    let shared = |v: &Shape| v.is_same(&c) || v.is_same(&d);
    let (far, near) = match (shared(&a), shared(&b)) {
        (false, true) => (a, b),
        (true, false) => (b, a),
        _ => return Ok(None),
    };
    Ok(Some((
        vertex_point(model, &far)?,
        vertex_point(model, &near)?,
    )))
}

fn vertex_point(model: &Model, vertex: &Shape) -> OgeomResult<Point> {
    let Some(data) = model.node(vertex).and_then(|n| n.data().as_vertex()) else {
        ogeom_core::ogeom_bail!(Dangling, "a vertex not in this model");
    };
    Ok(vertex.transform(model.datums())?.apply(data.point))
}

/// On the solid the concave edge's round built, the point `p` where what
/// is left of the convex edge ends and the arc on the fill that runs on
/// from it there. What is left is one edge between faces on the wide and
/// side planes, from the convex edge's far end to `p`, short of its near
/// end; the rest lies under the fill. The arc is the one other edge at `p`
/// with a face on the side plane, its other face on neither plane.
fn convex_meets_arc(
    model: &Model,
    solid: &Shape,
    far: Point,
    near: Point,
    wide: (Point, Vector),
    side: (Point, Vector),
    tol: Tolerances,
) -> OgeomResult<Option<(Point, Shape)>> {
    let mut piece: Option<Point> = None;
    let mut ends_at = Vec::new();
    for edge in ogeom_topo::explore_unique(model, solid, ShapeType::Edge)? {
        let Some((a, b)) = ogeom_algo::edge_vertices(model, &edge)? else {
            continue;
        };
        let (pa, pb) = (vertex_point(model, &a)?, vertex_point(model, &b)?);
        let faces = ogeom_topo::ancestors_of(model, solid, &edge, ShapeType::Face)?;
        let [f0, f1] = &faces[..] else {
            continue;
        };
        let on_wide = [
            face_on(model, f0, wide, tol)?,
            face_on(model, f1, wide, tol)?,
        ];
        let on_side = [
            face_on(model, f0, side, tol)?,
            face_on(model, f1, side, tol)?,
        ];
        let within = |x: Point| on_segment(x, far, near, tol);
        if (on_wide[0] && on_side[1]) || (on_wide[1] && on_side[0]) {
            if !(within(pa) && within(pb)) {
                continue;
            }
            let p = if pa.distance(far) <= tol.confusion() {
                pb
            } else if pb.distance(far) <= tol.confusion() {
                pa
            } else {
                return Ok(None);
            };
            if piece.is_some() || p.distance(near) <= tol.confusion() {
                return Ok(None);
            }
            piece = Some(p);
        } else if (on_side[0] && !on_wide[1] && !on_side[1])
            || (on_side[1] && !on_wide[0] && !on_side[0])
        {
            ends_at.push((pa, pb, edge));
        }
    }
    let Some(p) = piece else {
        return Ok(None);
    };
    let mut arcs = ends_at
        .into_iter()
        .filter(|(a, b, _)| a.distance(p) <= tol.confusion() || b.distance(p) <= tol.confusion());
    match (arcs.next(), arcs.next()) {
        (Some((_, _, arc)), None) => Ok(Some((p, arc))),
        _ => Ok(None),
    }
}

/// The arc's other end `q`, on the narrow face's far edge, and its face
/// off the side plane, the fill.
fn arc_and_fill(
    model: &Model,
    solid: &Shape,
    arc: &Shape,
    p: Point,
    side: (Point, Vector),
    tol: Tolerances,
) -> OgeomResult<Option<(Point, Shape)>> {
    let Some((a, b)) = ogeom_algo::edge_vertices(model, arc)? else {
        return Ok(None);
    };
    let (pa, pb) = (vertex_point(model, &a)?, vertex_point(model, &b)?);
    let q = if pa.distance(p) <= tol.confusion() {
        pb
    } else {
        pa
    };
    let mut fills = Vec::new();
    for face in ogeom_topo::ancestors_of(model, solid, arc, ShapeType::Face)? {
        if !face_on(model, &face, side, tol)? {
            fills.push(face);
        }
    }
    match &fills[..] {
        [fill] => Ok(Some((q, fill.clone()))),
        _ => Ok(None),
    }
}

/// Where the fill's axis meets the side plane, where the fill is a
/// cylinder of radius `rs` about an axis square to that plane.
fn fill_axis_at(
    model: &Model,
    fill: &Shape,
    (at, normal): (Point, Vector),
    rs: f64,
    tol: Tolerances,
) -> OgeomResult<Option<Point>> {
    use ogeom_geom::Transformable as _;
    let Some(data) = model.node(fill).and_then(|n| n.data().as_face()) else {
        return Ok(None);
    };
    let Some(surface @ SurfaceGeometry::Cylinder(_)) =
        model.geometry().surface(data.surface).cloned()
    else {
        return Ok(None);
    };
    let SurfaceGeometry::Cylinder(placed) =
        surface.transformed(&fill.transform(model.datums())?, tol)?
    else {
        return Ok(None);
    };
    let cylinder = placed.cylinder();
    let axis = cylinder.axis();
    let along = axis.direction.vector();
    if (cylinder.radius() - rs).abs() > tol.confusion()
        || along.cross(normal).magnitude() > tol.angular()
    {
        return Ok(None);
    }
    let o = axis.location;
    Ok(Some(o - along * ((o - at).dot(normal) / along.dot(normal))))
}

/// What the convex round is read from: the convex edge's far end, the
/// points `p` and `q` where the arc on the fill begins and ends, where the
/// fill's axis meets the side plane, the ball's centre off the edge in a
/// section along it, the wide and side planes, and the two radii.
#[derive(Clone, Copy)]
struct Contacts {
    far: Point,
    p: Point,
    q: Point,
    axis_at_g: Point,
    centre: Vector,
    wide: (Point, Vector),
    side: (Point, Vector),
    rs: f64,
    rc: f64,
}

/// Why the convex round's ball does not touch its faces all the way, or
/// `None` where it does. Along the edge, from its far end to `p`, it
/// touches the wide face and the side face along lines; round the fill's
/// end, from `p` to the far edge at `q`, the side face along the circle of
/// radius `rs + rc` about the fill's axis and the fill along the circle of
/// radius `rs` a distance `rc` in from the side face. Each must lie in a
/// face of the solid on its surface.
fn contacts_off(
    model: &Model,
    solid: &Shape,
    fill: &Shape,
    c: Contacts,
    tol: Tolerances,
) -> OgeomResult<Option<String>> {
    if let Some(why) = along_edge_off(
        model,
        solid,
        (c.far, c.p),
        c.centre,
        (c.wide, c.side),
        c.rc,
        tol,
    )? {
        return Ok(Some(why));
    }
    let (n1, n2) = (c.wide.1, c.side.1);
    let down = -n1;
    if c.p.distance(c.axis_at_g + down * c.rs) > tol.confusion() {
        return Ok(Some(
            "the fill does not touch the wide face where the arc on it begins".into(),
        ));
    }
    let toward = c.q - c.axis_at_g;
    let up = toward - down * toward.dot(down);
    let turn = up.magnitude().atan2(toward.dot(down));
    let up = up.normalized(tol)?;
    let about = down.cross(up);
    // Past `q` the round about the fill's end runs on along the side face
    // until the face beyond the far edge trims it.
    let Some(beyond) = face_beyond(model, solid, fill, c.q, c.side, tol)? else {
        return Ok(Some(
            "the face beyond the narrow face's far edge at the side face is not one plane".into(),
        ));
    };
    let Some(trimmed) = trimmed_at(c.axis_at_g, (down, up), c.rs + c.rc, beyond) else {
        return Ok(Some(
            "the round about the fill's end does not run into the face beyond the far edge".into(),
        ));
    };
    let arc = |centre: Point, radius: f64, sweep: f64| Path::Arc {
        centre,
        from: down * radius,
        axis: about,
        sweep,
    };
    let on_side = on_plane(model, solid, c.side, tol)?;
    if let Some(why) = off_its_faces(
        model,
        solid,
        &on_side,
        arc(c.axis_at_g, c.rs + c.rc, trimmed.max(turn)),
        ("round the fill's end", "the side face"),
        tol,
    )? {
        return Ok(Some(why));
    }
    off_its_faces(
        model,
        solid,
        std::slice::from_ref(fill),
        arc(c.axis_at_g - n2 * c.rc, c.rs, turn),
        ("round the fill's end", "the fill"),
        tol,
    )
}

/// The one face of `solid` at `q` other than the fill and those on the
/// side plane, where it is a plane: the face beyond the narrow face's far
/// edge.
fn face_beyond(
    model: &Model,
    solid: &Shape,
    fill: &Shape,
    q: Point,
    side: (Point, Vector),
    tol: Tolerances,
) -> OgeomResult<Option<(Point, Vector)>> {
    let mut found: Vec<Shape> = Vec::new();
    for vertex in ogeom_topo::explore_unique(model, solid, ShapeType::Vertex)? {
        if vertex_point(model, &vertex)?.distance(q) > tol.confusion() {
            continue;
        }
        for face in ogeom_topo::ancestors_of(model, solid, &vertex, ShapeType::Face)? {
            if face.is_same(fill)
                || face_on(model, &face, side, tol)?
                || found.iter().any(|f| f.is_same(&face))
            {
                continue;
            }
            found.push(face);
        }
    }
    match &found[..] {
        [face] => plane_of(model, face, tol),
        _ => Ok(None),
    }
}

/// The angle from `down` toward `up` at which the circle of `radius` about
/// `centre` in their plane first passes out through the plane `beyond`
/// (a point on it and its outward normal), where it starts inside it.
fn trimmed_at(
    centre: Point,
    (down, up): (Vector, Vector),
    radius: f64,
    (origin, normal): (Point, Vector),
) -> Option<f64> {
    // Height over the plane round the circle: a + b cos t + c sin t.
    let a = (centre - origin).dot(normal);
    let (b, c) = (radius * down.dot(normal), radius * up.dot(normal));
    let m = b.hypot(c);
    if a + b >= 0.0 || m <= 0.0 || a.abs() > m {
        return None;
    }
    let phase = c.atan2(b);
    let spread = (-a / m).acos();
    [phase - spread, phase + spread]
        .into_iter()
        .map(|t| t.rem_euclid(core::f64::consts::TAU))
        .filter(|t| *t > 0.0)
        .reduce(f64::min)
}

/// The faces of `solid` on `plane`.
fn on_plane(
    model: &Model,
    solid: &Shape,
    plane: (Point, Vector),
    tol: Tolerances,
) -> OgeomResult<Vec<Shape>> {
    let mut found = Vec::new();
    for face in ogeom_topo::explore_unique(model, solid, ShapeType::Face)? {
        if face_on(model, &face, plane, tol)? {
            found.push(face);
        }
    }
    Ok(found)
}

/// Why the convex round's ball does not touch the side and wide faces
/// along the stretch `from` to `to` of the edge, or `None` where it does:
/// along lines `centre` (the ball's centre off the edge in a section)
/// and a radius `rc` out to each face, each in a face of `solid` on its
/// plane.
fn along_edge_off(
    model: &Model,
    solid: &Shape,
    (from, to): (Point, Point),
    centre: Vector,
    (wide, side): ((Point, Vector), (Point, Vector)),
    rc: f64,
    tol: Tolerances,
) -> OgeomResult<Option<String>> {
    let (n1, n2) = (wide.1, side.1);
    let line = |offset: Vector| Path::Segment(from + offset, to + offset);
    let on_side = on_plane(model, solid, side, tol)?;
    if let Some(why) = off_its_faces(
        model,
        solid,
        &on_side,
        line(centre + n2 * rc),
        ("along the edge", "the side face"),
        tol,
    )? {
        return Ok(Some(why));
    }
    let on_wide = on_plane(model, solid, wide, tol)?;
    off_its_faces(
        model,
        solid,
        &on_wide,
        line(centre + n1 * rc),
        ("along the edge", "the wide face"),
        tol,
    )
}

/// Why the convex round's contact `path` (`what` of it) does not lie in
/// the region `faces` (named `named`) cover, or `None` where it does.
fn off_its_faces(
    model: &Model,
    solid: &Shape,
    faces: &[Shape],
    path: Path,
    (what, named): (&str, &str),
    tol: Tolerances,
) -> OgeomResult<Option<String>> {
    Ok(match lies_in(model, solid, faces, path, tol)? {
        Reading::Lies => None,
        Reading::Leaves => Some(format!("the convex round's contact {what} leaves {named}")),
        Reading::Unread(why) => Some(format!(
            "the convex round's contact {what} on {named} is not read: {why}"
        )),
    })
}

/// Whether `x` lies on the segment from `a` to `b`.
fn on_segment(x: Point, a: Point, b: Point, tol: Tolerances) -> bool {
    let ab = b - a;
    let length = ab.magnitude();
    if length <= tol.confusion() {
        return false;
    }
    let t = (x - a).dot(ab) / length;
    let off = ((x - a) - ab * (t / length)).magnitude();
    off <= tol.confusion() && t >= -tol.confusion() && t <= length + tol.confusion()
}

/// The diagonal of the solid's box, which every half space here outreaches.
fn reach_of(model: &Model, solid: &Shape, tol: Tolerances) -> OgeomResult<f64> {
    let bounds = ogeom_algo::shape_bounds(model, solid, tol)?;
    match (bounds.low(), bounds.high()) {
        (Some(low), Some(high)) => Ok(low.distance(high)),
        _ => ogeom_core::ogeom_bail!(Construction, "a solid with no extent"),
    }
}

/// A box standing for the half space on the side of the plane through
/// `at` square to `along` that `along` points into, `reach` every way.
fn half_space(
    model: &mut Model,
    at: Point,
    along: Vector,
    reach: f64,
    tol: Tolerances,
) -> OgeomResult<Shape> {
    let z = Direction::new(along, tol)?;
    let x = z.any_perpendicular();
    let y = z.vector().cross(x.vector());
    let corner = at - x.vector() * reach - y * reach;
    let frame = Frame::new(corner, z, x, tol)?;
    Ok(ogeom_algo::make_box(model, frame, (2.0 * reach, 2.0 * reach, reach), tol)?.shape)
}

/// Whether a face of `solid` whose box comes within `reach` of `p` lies
/// in the plane through `p` square to `along`, facing either way: the wall the arc's round
/// leaves where the convex band does not meet it whole.
fn wall_at(
    model: &Model,
    solid: &Shape,
    p: Point,
    along: Vector,
    reach: f64,
    tol: Tolerances,
) -> OgeomResult<bool> {
    for face in ogeom_topo::explore_unique(model, solid, ShapeType::Face)? {
        if !face_on(model, &face, (p, along), tol)? && !face_on(model, &face, (p, -along), tol)? {
            continue;
        }
        let bounds = ogeom_algo::face_bounds(model, &face)?;
        let (Some(low), Some(high)) = (bounds.low(), bounds.high()) else {
            continue;
        };
        let nearest = Point::new(
            p.x.clamp(low.x, high.x),
            p.y.clamp(low.y, high.y),
            p.z.clamp(low.z, high.z),
        );
        if nearest.distance(p) <= reach {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether `face` is the convex round's own: on the cylinder of radius
/// `rc` about the line its ball's centre runs along the edge, or on the
/// torus about the fill's axis of radii `rs + rc` and `rc`, centred `rc`
/// in from the side face.
fn is_wrap_face(
    model: &Model,
    face: &Shape,
    along: Vector,
    c: Contacts,
    tol: Tolerances,
) -> OgeomResult<bool> {
    use ogeom_geom::Transformable as _;
    let Some(data) = model.node(face).and_then(|n| n.data().as_face()) else {
        return Ok(false);
    };
    let Some(surface) = model.geometry().surface(data.surface).cloned() else {
        return Ok(false);
    };
    let close = |a: f64, b: f64| (a - b).abs() <= tol.confusion();
    match surface.transformed(&face.transform(model.datums())?, tol)? {
        SurfaceGeometry::Cylinder(placed) => {
            let cylinder = placed.cylinder();
            let axis = cylinder.axis();
            let off = axis.location - (c.p + c.centre);
            Ok(close(cylinder.radius(), c.rc)
                && axis.direction.vector().cross(along).magnitude() <= tol.angular()
                && off.cross(along).magnitude() <= tol.confusion())
        }
        SurfaceGeometry::Torus(placed) => {
            let torus = placed.torus();
            Ok(close(torus.major_radius(), c.rs + c.rc)
                && close(torus.minor_radius(), c.rc)
                && torus.centre().distance(c.axis_at_g - c.side.1 * c.rc) <= tol.confusion())
        }
        _ => Ok(false),
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, reason = "test code")]
mod tests {
    use super::*;

    /// The circle of radius 2 about the origin from straight down toward
    /// +y, against the plane z = 1 facing up: its height over the plane is
    /// -1 - 2 cos t, which is 0 first at t = 2 pi / 3. Against z = 5 it
    /// never passes out; starting on the plane's far side it is not read.
    #[test]
    fn the_circle_round_the_fill_s_end_passes_out_where_its_height_turns_zero() {
        let turn = (Vector::new(0.0, 0.0, -1.0), Vector::new(0.0, 1.0, 0.0));
        let up = Vector::new(0.0, 0.0, 1.0);
        let at = trimmed_at(Point::ORIGIN, turn, 2.0, (Point::new(0.0, 0.0, 1.0), up)).unwrap();
        assert!(
            (at - 2.0 * core::f64::consts::FRAC_PI_3).abs() < 1e-15,
            "{at}"
        );
        assert!(trimmed_at(Point::ORIGIN, turn, 2.0, (Point::new(0.0, 0.0, 5.0), up)).is_none());
        assert!(trimmed_at(Point::ORIGIN, turn, 2.0, (Point::new(0.0, 0.0, -3.0), up)).is_none());
    }

    /// On a cube of side 10, its top the wide face and its side x = 10
    /// the side face, a convex round of radius 1 along the top edge from
    /// y = 0 to y = 5 touches both. Round the end it is refused: where the
    /// fill's axis stands off the wide face by other than the fill's
    /// radius; where more than one face meets the far edge's end (a
    /// corner of the cube); and where the circle of radius 3 about the
    /// axis, 5 short of the back face, never reaches it.
    #[test]
    fn the_round_about_the_fill_s_end_is_refused_by_name() {
        let tol = Tolerances::millimetres();
        let mut m = Model::new();
        let frame = Frame::new(Point::ORIGIN, Direction::Z, Direction::X, tol).unwrap();
        let cube = ogeom_algo::make_box(&mut m, frame, (10.0, 10.0, 10.0), tol)
            .unwrap()
            .shape;
        let top = ogeom_topo::explore_unique(&m, &cube, ShapeType::Face)
            .unwrap()
            .into_iter()
            .find(|f| {
                let (o, n) = ogeom_algo::face_normal(&m, f, tol).unwrap();
                n.z > 0.5 && (o.z - 10.0).abs() < 1e-9
            })
            .unwrap();
        let p = Point::new(10.0, 5.0, 10.0);
        let at = |axis_at_g: Point, q: Point| Contacts {
            far: Point::new(10.0, 0.0, 10.0),
            p,
            q,
            axis_at_g,
            centre: Vector::new(-1.0, 0.0, -1.0),
            wide: (Point::new(0.0, 0.0, 10.0), Vector::new(0.0, 0.0, 1.0)),
            side: (Point::new(10.0, 0.0, 0.0), Vector::new(1.0, 0.0, 0.0)),
            rs: 2.0,
            rc: 1.0,
        };
        let why = |c: Contacts| contacts_off(&m, &cube, &top, c, tol).unwrap().unwrap();
        let on_axis = Point::new(10.0, 5.0, 12.0);
        assert_eq!(
            why(at(
                Point::new(10.0, 5.0, 13.0),
                Point::new(10.0, 10.0, 10.0)
            )),
            "the fill does not touch the wide face where the arc on it begins"
        );
        assert_eq!(
            why(at(on_axis, Point::new(10.0, 10.0, 0.0))),
            "the face beyond the narrow face's far edge at the side face is not one plane"
        );
        assert_eq!(
            why(at(on_axis, Point::new(10.0, 10.0, 10.0))),
            "the round about the fill's end does not run into the face beyond the far edge"
        );
    }
}
