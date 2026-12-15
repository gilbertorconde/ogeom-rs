//! Faces moved past their neighbours.
//!
//! The one-for-one rebuild keeps every face, so it refuses a move that
//! needs the topology to change: a boss top pushed down to the base or
//! past it, a pocket floor pushed up past the top, a side pushed in to a
//! chamfer's far edge. Such a move is still a sweep: each moved face
//! passes through a slab between its own plane and its moved one, bounded
//! where it meets each neighbour by that neighbour's surface. Moved into
//! the solid, the result is the solid less its slabs; moved out, the solid
//! joined with them.
//!
//! The fallback runs only where the move does reach past a neighbour: a
//! moved face's plane reaches or passes a corner of a face beside it. A
//! slab is built only where it is the region swept, exactly:
//!
//! - a prism, where the moved face is planar and every neighbour contains
//!   the direction it moves in (a plane square to it, a cylinder or an
//!   extrusion along it), each neighbour then holding the prism's side;
//! - a slab of [`crate::vanishing`], where every face of the solid is
//!   planar, its sides on the neighbours' own planes. A neighbour that
//!   does not contain the move must stand whole past the moved plane or
//!   end on it, a four-sided face meeting the moved face's corners with one
//!   other face each: its strip of the slab is then the part of it the
//!   move passes;
//! - for one face moved in past a planar neighbour that does not contain
//!   the move, passed whole short of the moved plane (a chamfer, a lip):
//!   the face's prism with the column behind each such neighbour, back
//!   along the move to the moved plane. Each such neighbour must face
//!   along the move, and the faces beyond it must contain the move, so
//!   they bound the column; the column must not run into the rest of the
//!   solid. Any other neighbour passed whole or in part is refused.
//!
//! A face moves through empty space or through material, never from one
//! into the other. Moved out, its slab must not overlap the solid. Moved
//! in, no face of the solid strictly inside the slab may face against the
//! move: such a face would have empty space behind it and material ahead,
//! the moved face crossing a gap. A face moved in past the far side of the
//! solid opens a hole through it: past the faces it leaves by, there is
//! only empty space.

use crate::vanishing::{Neighbours, Slabs, slabs_with, traced};
use ogeom_algo::{Built, face_normal};
use ogeom_core::{FastSet, OgeomError, OgeomResult, Tolerances, ogeom_bail};
use ogeom_geom::SurfaceGeometry;
use ogeom_math::{Point, Vector};
use ogeom_topo::{Model, Shape, ShapeType, TShapeId, explore_unique};

/// A face to move: the face, how far along its outward normal, the normal,
/// and a point of the face.
struct Move {
    face: Shape,
    d: f64,
    normal: Vector,
    at: Point,
}

/// `solid` with each face moved by `amount` along its outward normal (zero
/// leaves it in place), built from the slabs the moved faces sweep. Where
/// no slab is exact, `refused` stands.
pub(crate) fn moved_past(
    model: &mut Model,
    solid: &Shape,
    amount: &dyn Fn(&Shape) -> f64,
    refused: OgeomError,
    tol: Tolerances,
) -> OgeomResult<Built> {
    let faces = explore_unique(model, solid, ShapeType::Face)?;
    let mut moved: Vec<Move> = Vec::new();
    for face in &faces {
        let d = amount(face);
        if d.abs() <= tol.confusion() {
            continue;
        }
        if !matches!(surface_of(model, face), Some(SurfaceGeometry::Plane(_))) {
            return Err(refused);
        }
        let (at, normal) = face_normal(model, face, tol)?;
        moved.push(Move {
            face: face.clone(),
            d,
            normal,
            at,
        });
    }
    let Some(first) = moved.first().map(|m| m.d) else {
        return Err(refused);
    };
    if moved.iter().any(|m| m.d.signum() != first.signum()) {
        ogeom_bail!(
            Construction,
            "faces moved past their neighbours both into and out of the \
             solid at once are not built"
        );
    }
    if !reaches_a_neighbour(model, &faces, &moved, tol)? {
        return Err(refused);
    }
    if explore_unique(model, solid, ShapeType::Shell)?.len() != 1 {
        ogeom_bail!(
            Construction,
            "a solid with an inner void is not swept past its faces' \
             neighbours"
        );
    }
    let mut columned = false;
    let solids = match prisms(model, &faces, &moved, tol)? {
        Some(solids) => solids,
        None => match columns(model, &faces, &moved, tol)? {
            Some(solids) => {
                columned = true;
                solids
            }
            None => match slabs_with(model, solid, amount, Neighbours::Fixed, tol)? {
                Some(slabs) => {
                    planar_neighbours_hold(model, &faces, &moved, tol)?;
                    ordered(&moved, slabs)?
                }
                None => return Err(refused),
            },
        },
    };
    let mut slabs = Slabs {
        solids,
        faces: moved.iter().map(|m| m.face.clone()).collect(),
        tops: Vec::new(),
    };
    for (m, slab) in moved.iter().zip(&slabs.solids) {
        let top = top_of(model, slab, m, tol)?;
        slabs.tops.push((m.face.clone(), top));
    }
    let union = ogeom_bool::fuse_all(model, &slabs.solids, tol)?;
    clear_of_the_rest(model, solid, &union.shape, &moved, tol)?;
    let result = if first < 0.0 {
        ogeom_bool::cut(model, solid, &union.shape, tol)?
    } else {
        ogeom_bool::fuse(model, solid, &union.shape, tol)?
    };
    match explore_unique(model, &result.shape, ShapeType::Solid)?.len() {
        0 => ogeom_bail!(
            Construction,
            "the moved faces sweep through the whole solid and leave nothing \
             of it"
        ),
        1 => {}
        n => ogeom_bail!(
            Construction,
            "the moved faces cut the solid apart into {n} solids"
        ),
    }
    // One shell: no piece cut off kept as another shell of the one solid,
    // and no void closed inside it.
    if explore_unique(model, &result.shape, ShapeType::Shell)?.len() != 1 {
        ogeom_bail!(
            Construction,
            "the moved faces cut the solid apart or close a void in it"
        );
    }
    if !ogeom_algo::check(model, &result.shape, tol)?.is_valid()
        || !ogeom_algo::check_self_intersection(model, &result.shape, tol)?.is_empty()
    {
        ogeom_bail!(
            Construction,
            "the faces moved past their neighbours do not close into a sound \
             solid"
        );
    }
    let through = union.history.then(&result.history);
    if columned {
        unnotched(model, &slabs.solids, &through, &result.shape, &moved, tol)?;
    }
    // Faces are left as the boolean makes them: a slab's face on a plane the
    // solid already has (a boss pushed flush) stays its own face, the moved
    // face's image, rather than merged into faces the input kept apart.
    let mut ours: FastSet<TShapeId> = FastSet::default();
    for kind in [ShapeType::Face, ShapeType::Edge, ShapeType::Vertex] {
        ours.extend(explore_unique(model, solid, kind)?.iter().map(Shape::node));
    }
    let gone: FastSet<TShapeId> = moved.iter().map(|m| m.face.node()).collect();
    let history = result
        .history
        .clone()
        .only_for(|s| ours.contains(&s.node()) && !gone.contains(&s.node()));
    let history = traced(model, &slabs, &through, &result.shape, history)?;
    Ok(Built::new(result.shape, history))
}

/// Refuse slabs that take a face from empty space into material. Moved
/// out (the moves' sign positive), they must not overlap the solid. Moved
/// in, every face of the solid strictly inside a slab must not face
/// against the move: behind such a face is empty space, ahead of it
/// material, and the moved face would cross the gap between. A planar
/// face is read by its normal; a curved one must contain the move.
fn clear_of_the_rest(
    model: &mut Model,
    solid: &Shape,
    slabs: &Shape,
    moved: &[Move],
    tol: Tolerances,
) -> OgeomResult<()> {
    let met = ogeom_bool::common(model, solid, slabs, tol)?;
    if moved[0].d > 0.0 {
        if !explore_unique(model, &met.shape, ShapeType::Solid)?.is_empty() {
            ogeom_bail!(
                Construction,
                "a face moved out of the solid runs into the rest of it"
            );
        }
        return Ok(());
    }
    let inside: FastSet<TShapeId> = explore_unique(model, &met.shape, ShapeType::Face)?
        .iter()
        .map(Shape::node)
        .collect();
    let gone: FastSet<TShapeId> = moved.iter().map(|m| m.face.node()).collect();
    // The slabs fused: those that touch are one solid, so a face where they
    // meet reads as inside.
    let joined = explore_unique(model, slabs, ShapeType::Solid)?;
    for face in explore_unique(model, solid, ShapeType::Face)? {
        if gone.contains(&face.node()) {
            continue;
        }
        for piece in met.history.trace(&face) {
            if !inside.contains(&piece.node()) {
                continue;
            }
            let Some(p) = inner_point(model, piece, tol)? else {
                ogeom_bail!(
                    Construction,
                    "a face of the solid inside a moved face's slab has no \
                     point clear of its edges to read it by"
                );
            };
            // On the slabs' boundary (a neighbour holding a side, a face the
            // slabs end on), the space behind is outside them. Read against
            // their union: a face where two slabs touch is inside it.
            let mut within = false;
            for slab in &joined {
                within |= ogeom_algo::classify_in_solid_exact(model, slab, p, tol)?
                    == ogeom_algo::Containment::In;
            }
            if !within {
                continue;
            }
            let planar = matches!(surface_of(model, piece), Some(SurfaceGeometry::Plane(_)));
            let against = planar && {
                let (_, n) = face_normal(model, piece, tol)?;
                moved.iter().any(|m| n.dot(-m.normal) < -tol.angular())
            };
            let mut still = true;
            for m in moved {
                still &= holds(model, piece, m.normal * m.d, tol)?;
            }
            if against || (!planar && !still) {
                ogeom_bail!(
                    Construction,
                    "a face moved into the solid would cross a gap into \
                     material beyond it"
                );
            }
        }
    }
    Ok(())
}

/// A point inside `face`, clear of its edges: the parameter middle of one
/// of its mesh triangles, the largest first, taken onto the surface and
/// kept only where the face classifies it as inside. `None` where no
/// triangle gives one.
fn inner_point(model: &Model, face: &Shape, tol: Tolerances) -> OgeomResult<Option<Point>> {
    use ogeom_geom::Surface as _;
    let mesh = ogeom_mesh::triangulate_face(model, face, ogeom_mesh::Deflection::default(), tol)?;
    if !mesh.has_parameters() {
        return Ok(None);
    }
    let surface = crate::prism_until::placed_surface(model, face, tol)?;
    let area = |i: usize| {
        let [a, b, c] = mesh.triangles[i].map(|k| mesh.positions[k as usize]);
        (b - a).cross(c - a).magnitude()
    };
    let mut order: Vec<usize> = (0..mesh.triangles.len()).collect();
    order.sort_by(|&x, &y| area(y).total_cmp(&area(x)));
    for i in order {
        let Some([p, q, r]) = mesh.triangle_parameters(i) else {
            continue;
        };
        let at = surface.point_at((p.0 + q.0 + r.0) / 3.0, (p.1 + q.1 + r.1) / 3.0, tol)?;
        if ogeom_algo::classify_on_face(model, face, at, ogeom_mesh::Deflection::default(), tol)?
            == ogeom_algo::Containment::In
        {
            return Ok(Some(at));
        }
    }
    Ok(None)
}

/// Whether some moved face's plane reaches or passes a corner of a face
/// beside it, the move changing which faces bound it.
fn reaches_a_neighbour(
    model: &Model,
    faces: &[Shape],
    moved: &[Move],
    tol: Tolerances,
) -> OgeomResult<bool> {
    for m in moved {
        for n in neighbours(model, faces, &m.face)? {
            for v in explore_unique(model, &n, ShapeType::Vertex)? {
                let depth = depth_of(model, &v, m)?;
                if depth > tol.confusion() && depth <= m.d.abs() + tol.confusion() {
                    return Ok(true);
                }
            }
        }
    }
    Ok(false)
}

/// How far `vertex` stands from `m`'s face along its move.
fn depth_of(model: &Model, vertex: &Shape, m: &Move) -> OgeomResult<f64> {
    let Some(data) = model.node(vertex).and_then(|x| x.data().as_vertex()) else {
        ogeom_bail!(Construction, "vertex node holds no vertex data");
    };
    let p = vertex.transform(model.datums())?.apply(data.point);
    Ok((p - m.at).dot(m.normal) * m.d.signum())
}

/// The slabs of `slabs` in the order of `moved`.
fn ordered(moved: &[Move], slabs: Slabs) -> OgeomResult<Vec<Shape>> {
    let mut out = Vec::new();
    for m in moved {
        let Some(i) = slabs.faces.iter().position(|f| f.node() == m.face.node()) else {
            ogeom_bail!(Construction, "a moved face has no slab");
        };
        out.push(slabs.solids[i].clone());
    }
    Ok(out)
}

/// Refuse a planar slab whose side on a neighbour that does not contain
/// the move is not the part of that neighbour the move passes: the
/// neighbour must have four sides, the moved face's corners on it must
/// each meet one other face, and none of its other corners may stand
/// between the face and its moved plane (passed whole, or in part) or
/// behind the face.
fn planar_neighbours_hold(
    model: &Model,
    faces: &[Shape],
    moved: &[Move],
    tol: Tolerances,
) -> OgeomResult<()> {
    for m in moved {
        let corners = explore_unique(model, &m.face, ShapeType::Vertex)?;
        for n in neighbours(model, faces, &m.face)? {
            if holds(model, &n, m.normal * m.d, tol)? {
                continue;
            }
            let passed = || -> OgeomResult<()> {
                ogeom_bail!(
                    Construction,
                    "a moved face passes a neighbour that does not hold the \
                     move, whole or in part; the faces beyond it would bound \
                     the slab there, which is not built"
                )
            };
            let vertices = explore_unique(model, &n, ShapeType::Vertex)?;
            if vertices.len() != 4 || explore_unique(model, &n, ShapeType::Edge)?.len() != 4 {
                passed()?;
            }
            for v in &vertices {
                let on_face = corners.iter().any(|c| c.node() == v.node());
                let depth = depth_of(model, v, m)?;
                if on_face {
                    let meeting = faces
                        .iter()
                        .filter(|f| {
                            explore_unique(model, f, ShapeType::Vertex)
                                .is_ok_and(|vs| vs.iter().any(|x| x.node() == v.node()))
                        })
                        .count();
                    if meeting != 3 {
                        passed()?;
                    }
                } else if depth < (m.d.abs() - tol.confusion()) {
                    passed()?;
                } else if depth < m.d.abs() {
                    // Short of the moved plane by less than the confusion
                    // distance. The slab's edge on this neighbour lies where
                    // the two planes meet, the shortfall over the sine of
                    // their angle from the corner: within the confusion
                    // distance there, the corner is on that edge; beyond
                    // it, a sliver would be left standing.
                    let (_, normal) = face_normal(model, &n, tol)?;
                    let sine = m.normal.cross(normal).magnitude();
                    if m.d.abs() - depth > tol.confusion() * sine {
                        passed()?;
                    }
                }
            }
        }
    }
    Ok(())
}

/// The surface `face` lies on, through any trim.
pub(crate) fn surface_of<'a>(model: &'a Model, face: &Shape) -> Option<&'a SurfaceGeometry> {
    let data = model.node(face).and_then(|n| n.data().as_face())?;
    let mut surface = model.geometry().surface(data.surface)?;
    while let SurfaceGeometry::Trimmed(t) = surface {
        surface = t.basis();
    }
    Some(surface)
}

/// The faces of `faces` sharing an edge with `face`.
fn neighbours(model: &Model, faces: &[Shape], face: &Shape) -> OgeomResult<Vec<Shape>> {
    let edges: FastSet<TShapeId> = explore_unique(model, face, ShapeType::Edge)?
        .iter()
        .map(Shape::node)
        .collect();
    let mut out = Vec::new();
    for other in faces {
        if other.node() != face.node()
            && explore_unique(model, other, ShapeType::Edge)?
                .iter()
                .any(|e| edges.contains(&e.node()))
        {
            out.push(other.clone());
        }
    }
    Ok(out)
}

/// Each moved face's prism along its move, where every neighbour of every
/// moved face stays in place and contains the direction its face moves
/// in; `None` otherwise.
fn prisms(
    model: &mut Model,
    faces: &[Shape],
    moved: &[Move],
    tol: Tolerances,
) -> OgeomResult<Option<Vec<Shape>>> {
    let moving: FastSet<TShapeId> = moved.iter().map(|m| m.face.node()).collect();
    for m in moved {
        for other in neighbours(model, faces, &m.face)? {
            if moving.contains(&other.node()) || !holds(model, &other, m.normal * m.d, tol)? {
                return Ok(None);
            }
        }
    }
    let mut out = Vec::new();
    for m in moved {
        let copy = ogeom_algo::copied(model, &m.face)?.shape;
        out.push(ogeom_algo::make_prism(model, &copy, m.normal * m.d, tol)?.shape);
    }
    Ok(Some(out))
}

/// The slab of one face moved into the solid past planar neighbours that
/// do not hold the move, at least one of them passed whole, its far edge
/// short of the moved plane; `None` where the move is not that.
///
/// Each such neighbour must face along the move, so the material behind
/// it runs back to the moved plane, and every face beside it (but the
/// moved face and the other such neighbours) must hold the move, so the
/// column swept back from it is bounded on those faces' own planes. The
/// slab is then the moved face's prism with the column behind each such
/// neighbour, back along the move, cut off at the moved plane: exactly the
/// material between the faces the move passes and the moved plane.
fn columns(
    model: &mut Model,
    faces: &[Shape],
    moved: &[Move],
    tol: Tolerances,
) -> OgeomResult<Option<Vec<Shape>>> {
    let [m] = moved else {
        return Ok(None);
    };
    if m.d >= 0.0 {
        return Ok(None);
    }
    let reach = -m.d;
    let mut tilted: Vec<(Shape, f64)> = Vec::new();
    let mut whole = false;
    for n in neighbours(model, faces, &m.face)? {
        if holds(model, &n, m.normal * m.d, tol)? {
            continue;
        }
        let (mut low, mut high) = (f64::INFINITY, f64::NEG_INFINITY);
        for v in explore_unique(model, &n, ShapeType::Vertex)? {
            let depth = depth_of(model, &v, m)?;
            low = low.min(depth);
            high = high.max(depth);
        }
        // Its far edge short of the moved plane: ending on the plane, the
        // neighbour is the planar slab's own side.
        whole |= high < reach - tol.confusion();
        // Every such neighbour must lie between the face's plane and the
        // moved one, reaching past the face's plane: one standing on that
        // plane (a coplanar part of the face's side left unmoved) or
        // leaning out behind it (a lip over the face) is not passed, and
        // its column would take material the move does not sweep.
        if low < -tol.confusion() || high <= tol.confusion() {
            return Ok(None);
        }
        tilted.push((n, low));
    }
    if !whole {
        return Ok(None);
    }
    if tilted
        .iter()
        .any(|(n, _)| !matches!(surface_of(model, n), Some(SurfaceGeometry::Plane(_))))
    {
        return Ok(None);
    }
    for (n, _) in &tilted {
        let (_, normal) = face_normal(model, n, tol)?;
        // Failing `holds` already keeps the normal's part along the move
        // clear of zero; the angular tolerance only widens the refusal.
        if normal.dot(m.normal) <= tol.angular() {
            ogeom_bail!(
                Construction,
                "a moved face passes a neighbour that does not hold the move \
                 and faces against it; the space beyond it would be swept"
            );
        }
        for beyond in neighbours(model, faces, n)? {
            let ours = beyond.node() == m.face.node()
                || tilted.iter().any(|(t, _)| t.node() == beyond.node());
            if !ours && !holds(model, &beyond, m.normal * m.d, tol)? {
                ogeom_bail!(
                    Construction,
                    "a moved face passes a neighbour that does not hold the \
                     move, and a face beyond it does not hold the move either; \
                     the faces beyond would not bound the slab"
                );
            }
        }
    }
    let copy = ogeom_algo::copied(model, &m.face)?.shape;
    let mut pieces = vec![ogeom_algo::make_prism(model, &copy, m.normal * m.d, tol)?.shape];
    for (n, low) in &tilted {
        // Run back past the moved plane, then cut off at it: the farthest
        // point of the neighbour stands `reach - low` from the plane.
        let run = 2.0 * reach - low;
        let copy = ogeom_algo::copied(model, n)?.shape;
        pieces.push(ogeom_algo::make_prism(model, &copy, m.normal * -run, tol)?.shape);
    }
    let joined = ogeom_bool::fuse_all(model, &pieces, tol)?.shape;
    let Ok(up) = ogeom_math::Direction::new(m.normal, tol) else {
        ogeom_bail!(Construction, "a moved face has no normal to move along");
    };
    let plane = ogeom_math::Plane::through(m.at + m.normal * m.d, up);
    let ground =
        ogeom_algo::make_natural_face(model, ogeom_geom::PlaneSurface::new(plane).into())?.shape;
    let near = ogeom_algo::make_half_space(model, &ground, m.at + m.normal * (0.5 * m.d), tol)?;
    let slab = ogeom_bool::common(model, &joined, &near.shape, tol)?.shape;
    // The prism's and the columns' faces on one plane (the moved plane,
    // a side on a face beyond) made one, so each is one face of the result.
    let slab = ogeom_algo::unify_same_domain(model, &slab, tol)?.0.shape;
    if explore_unique(model, &slab, ShapeType::Solid)?.len() != 1 {
        ogeom_bail!(
            Construction,
            "a moved face's slab past its neighbours is not one solid"
        );
    }
    Ok(Some(vec![slab]))
}

/// Refuse a column slab a side of which (one holding the move) gives a
/// face of the result: there the faces beyond the passed neighbour do not
/// bound the slab, whether material stands over it (a boss) or the solid
/// runs on past it (a shelf, a step out).
fn unnotched(
    model: &Model,
    slabs: &[Shape],
    through: &ogeom_algo::History,
    result: &Shape,
    moved: &[Move],
    tol: Tolerances,
) -> OgeomResult<()> {
    let kept: FastSet<TShapeId> = explore_unique(model, result, ShapeType::Face)?
        .iter()
        .map(Shape::node)
        .collect();
    for (slab, m) in slabs.iter().zip(moved) {
        for side in explore_unique(model, slab, ShapeType::Face)? {
            if !holds(model, &side, m.normal * m.d, tol)? {
                continue;
            }
            if through
                .trace(&side)
                .iter()
                .any(|f| kept.contains(&f.node()))
            {
                ogeom_bail!(
                    Construction,
                    "a moved face passes a neighbour that does not hold the \
                     move, and a side of the slab behind it would stand as a \
                     face of the result; the faces beyond the neighbour do not \
                     bound the slab there"
                );
            }
        }
    }
    Ok(())
}

/// The face of `slab` on `m`'s moved plane.
fn top_of(model: &Model, slab: &Shape, m: &Move, tol: Tolerances) -> OgeomResult<Shape> {
    let mut found: Option<Shape> = None;
    for f in explore_unique(model, slab, ShapeType::Face)? {
        let (p, n) = face_normal(model, &f, tol)?;
        if n.cross(m.normal).magnitude() <= 1e-9
            && ((p - m.at).dot(m.normal) - m.d).abs() <= 10.0 * tol.confusion()
        {
            if found.is_some() {
                ogeom_bail!(
                    Construction,
                    "a moved face's slab has more than one face on its moved \
                     plane"
                );
            }
            found = Some(f);
        }
    }
    let Some(top) = found else {
        ogeom_bail!(
            Construction,
            "a moved face's slab has no face on its moved plane"
        );
    };
    Ok(top)
}

/// Whether `face`'s surface contains the motion `by`: a plane square to
/// it, or a cylinder or an extrusion running along it, each to within the
/// confusion distance over the motion's length. Moved by `by`, such a
/// surface stands where it stood, so a face on it bounds a slab exactly.
pub(crate) fn holds(model: &Model, face: &Shape, by: Vector, tol: Tolerances) -> OgeomResult<bool> {
    let placement = face.transform(model.datums())?;
    // How far the surface leaves the motion's line over its length.
    let off = |v: Vector, across: bool| {
        let v = v / v.magnitude();
        if across {
            v.cross(by).magnitude()
        } else {
            v.dot(by).abs()
        }
    };
    let off = match surface_of(model, face) {
        Some(SurfaceGeometry::Plane(p)) => off(
            placement.apply_direction(p.plane().normal(), tol)?.vector(),
            false,
        ),
        Some(SurfaceGeometry::Cylinder(c)) => off(
            placement
                .apply_direction(c.cylinder().frame().z(), tol)?
                .vector(),
            true,
        ),
        Some(SurfaceGeometry::Extrusion(e)) => off(
            placement.apply_direction(e.direction(), tol)?.vector(),
            true,
        ),
        _ => return Ok(false),
    };
    Ok(off <= tol.confusion())
}
