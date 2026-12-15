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
//!   solid. Any other neighbour passed whole or in part is refused;
//! - for one cylinder face offset along its radius, alone: the region
//!   between its old radius and its new one, over its band of heights and
//!   its angles, where every neighbour is a plane square to the axis or
//!   through it ([`round_slab`]).
//!
//! Faces moved by different amounts (into and out of the solid at once,
//! or two beside each other) move one amount at a time, and stand only
//! where every order of the amounts gives the one solid.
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
use ogeom_math::{Axis, Frame, Plane, Point, Vector};
use ogeom_topo::{Model, Shape, ShapeType, TShapeId, explore_unique};

/// A face to move: the face, how far along its outward normal, the normal,
/// and a point of the face. A cylinder face also carries its axis and
/// which way along its radius its outward normal points (+1 away from the
/// axis): its normal is then the one at `at` only.
struct Move {
    face: Shape,
    d: f64,
    normal: Vector,
    at: Point,
    radial: Option<(Axis, f64)>,
}

impl Move {
    /// The unit direction the move carries the face at `p`.
    fn along(&self, p: Point) -> Vector {
        match self.radial {
            None => self.normal * self.d.signum(),
            Some((axis, out)) => {
                let a = axis.direction.vector();
                let q = p - axis.location;
                let r = q - a * q.dot(a);
                r / r.magnitude() * (out * self.d.signum())
            }
        }
    }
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
        let (at, normal) = face_normal(model, face, tol)?;
        let radial = match surface_of(model, face) {
            Some(SurfaceGeometry::Plane(_)) => None,
            Some(SurfaceGeometry::Cylinder(_)) => {
                let axis = cylinder_axis(model, face, tol)?.0;
                let q = at - axis.location;
                let a = axis.direction.vector();
                Some((axis, (q - a * q.dot(a)).dot(normal).signum()))
            }
            _ => ogeom_bail!(
                Construction,
                "a curved face other than a cylinder is not moved past its \
                 neighbours ({refused})"
            ),
        };
        moved.push(Move {
            face: face.clone(),
            d,
            normal,
            at,
            radial,
        });
    }
    let Some(first) = moved.first().map(|m| m.d) else {
        return Err(refused);
    };
    if moved.iter().any(|m| m.radial.is_some()) {
        if moved.len() != 1 {
            ogeom_bail!(
                Construction,
                "a cylinder face is moved past its neighbours only alone, \
                 not with other faces ({refused})"
            );
        }
        if explore_unique(model, solid, ShapeType::Shell)?.len() != 1 {
            ogeom_bail!(
                Construction,
                "a solid with an inner void is not swept past its faces' \
                 neighbours ({refused})"
            );
        }
        let (slab, top) = round_slab(model, &faces, &moved[0], tol).map_err(|e| match e {
            OgeomError::Construction(_) => {
                ogeom_core::ogeom_err!(Construction, "{e} ({refused})")
            }
            other => other,
        })?;
        return swept(model, solid, moved, vec![slab], vec![top], false, tol);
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
    let groups = amounts(&moved, tol)?;
    if groups.len() > 1
        && (moved.iter().any(|m| m.d.signum() != first.signum())
            || unequal_neighbours(model, &faces, &moved, &groups)?)
    {
        return in_turn(model, solid, &faces, &moved, &groups, tol);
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
    let mut tops = Vec::new();
    for (m, slab) in moved.iter().zip(&solids) {
        tops.push(top_of(model, slab, m, tol)?);
    }
    swept(model, solid, moved, solids, tops, columned, tol)
}

/// `solid` less the slabs `solids` of the faces `moved` in, or joined with
/// those moved out, each slab's face `tops` the image of its moved face;
/// refused where the result is not one sound solid.
fn swept(
    model: &mut Model,
    solid: &Shape,
    moved: Vec<Move>,
    solids: Vec<Shape>,
    tops: Vec<Shape>,
    columned: bool,
    tol: Tolerances,
) -> OgeomResult<Built> {
    let first = moved[0].d;
    let slabs = Slabs {
        faces: moved.iter().map(|m| m.face.clone()).collect(),
        tops: moved.iter().map(|m| m.face.clone()).zip(tops).collect(),
        solids,
    };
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

/// Whether two moved faces sharing an edge are in different `groups`.
fn unequal_neighbours(
    model: &Model,
    faces: &[Shape],
    moved: &[Move],
    groups: &[(f64, Vec<Shape>)],
) -> OgeomResult<bool> {
    let group_of = |face: &Shape| {
        groups
            .iter()
            .position(|(_, list)| list.iter().any(|f| f.node() == face.node()))
    };
    for m in moved {
        for n in neighbours(model, faces, &m.face)? {
            if let Some(other) = group_of(&n)
                && Some(other) != group_of(&m.face)
            {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// The moved faces grouped by amount, each group's amount the middle of
/// its members', in increasing order. Amounts within the confusion
/// distance of the next are one group; a group whose amounts spread
/// further, or two groups within twice the confusion distance, are
/// refused: the faces cannot be told to move alike or apart.
fn amounts(moved: &[Move], tol: Tolerances) -> OgeomResult<Vec<(f64, Vec<Shape>)>> {
    let mut sorted: Vec<&Move> = moved.iter().collect();
    sorted.sort_by(|a, b| a.d.total_cmp(&b.d));
    let mut runs: Vec<Vec<&Move>> = Vec::new();
    for m in sorted {
        match runs.last_mut() {
            Some(run) if m.d - run[run.len() - 1].d <= tol.confusion() => run.push(m),
            _ => runs.push(vec![m]),
        }
    }
    let close = || -> OgeomResult<Vec<(f64, Vec<Shape>)>> {
        ogeom_bail!(
            Construction,
            "faces moved past their neighbours by amounts within twice the \
             confusion distance of each other cannot be told to move alike or \
             apart"
        )
    };
    let mut out: Vec<(f64, Vec<Shape>)> = Vec::new();
    for run in &runs {
        let (low, high) = (run[0].d, run[run.len() - 1].d);
        if high - low > tol.confusion() {
            return close();
        }
        if let Some((last, _)) = out.last()
            && low - last <= 2.0 * tol.confusion()
        {
            return close();
        }
        out.push((
            f64::midpoint(low, high),
            run.iter().map(|m| m.face.clone()).collect(),
        ));
    }
    Ok(out)
}

/// The most different amounts [`in_turn`] moves faces by: every order of
/// them is built, 6 for 3 amounts and 24 for 4.
const MOST_AMOUNTS: usize = 3;

/// Faces moved by several amounts (into and out of the solid at once, or
/// two beside each other by different amounts), built one amount at a
/// time: each turn offsets the faces of one amount, as they stand after
/// the turns before, as one exact offset. A face an earlier turn took
/// away has nothing left to move.
///
/// What is checked, and so what the result stands for. Each order is an
/// exact run of one-amount offsets. Where no turn makes a face appear,
/// vanish or split, every face keeps its neighbours, its edges' lines move
/// with their planes, and offsets of planes with fixed neighbours commute:
/// every order is then the move of all faces at once. Where faces appear,
/// vanish or split, no such equality is claimed. The contract is only that
/// every order gives the same solid, face by face, and that every face no
/// order keeps is proved gone in closed form: its own plane and its
/// neighbours', moved as asked, leave it no area. The checks:
///
/// - every face of the solid is planar;
/// - every order builds;
/// - every order gives the same faces: on the same planes, facing the same
///   way, with the same edges, to within the confusion distance;
/// - every face of the result lies on a plane of an unmoved face or on the
///   plane a moved face asked for, and every image of a moved face lies on
///   its asked plane, facing the same way;
/// - every face of the solid, moved or not, that the result does not keep
///   is proved gone by its planes ([`proved_gone`]).
///
/// Anything else is refused by name.
fn in_turn(
    model: &mut Model,
    solid: &Shape,
    faces: &[Shape],
    moved: &[Move],
    groups: &[(f64, Vec<Shape>)],
    tol: Tolerances,
) -> OgeomResult<Built> {
    if groups.len() > MOST_AMOUNTS {
        ogeom_bail!(
            Construction,
            "faces moved past their neighbours by more than {MOST_AMOUNTS} \
             different amounts are not built"
        );
    }
    let mut planes: Vec<(Point, Vector)> = Vec::new();
    for face in faces {
        if !matches!(surface_of(model, face), Some(SurfaceGeometry::Plane(_))) {
            ogeom_bail!(
                Construction,
                "faces moved past their neighbours by different amounts are \
                 built only on a solid whose every face is planar"
            );
        }
        if !moved.iter().any(|m| m.face.node() == face.node()) {
            planes.push(face_normal(model, face, tol)?);
        }
    }
    for m in moved {
        planes.push((m.at + m.normal * m.d, m.normal));
    }
    let mut built: Vec<Built> = Vec::new();
    let mut failed: Option<OgeomError> = None;
    for order in orders(groups.len()) {
        match turns(model, solid, groups, &order, tol) {
            Ok(b) => built.push(b),
            Err(e @ OgeomError::Construction(_)) => {
                failed.get_or_insert(e);
            }
            Err(e) => return Err(e),
        }
    }
    if let Some(e) = failed {
        if built.is_empty() {
            ogeom_bail!(
                Construction,
                "faces moved past their neighbours by different amounts, \
                 one amount at a time, build in no order: {e}"
            );
        }
        ogeom_bail!(
            Construction,
            "faces moved past their neighbours by different amounts cannot \
             be built in every order, one amount at a time: {e}"
        );
    }
    let mut outlines = Vec::new();
    for b in &built {
        outlines.push(outlines_of(model, &b.shape, tol)?);
    }
    if outlines[1..].iter().any(|o| !alike(&outlines[0], o, tol)) {
        return depends();
    }
    // Every order gives the same faces. The first built is returned, with
    // its history: which faces another order would record as moved, split
    // or deleted may differ, but not the faces left.
    let Some(built) = built.into_iter().next() else {
        ogeom_bail!(Construction, "faces moved in turn built nothing");
    };
    on_asked_planes(model, &built, &planes, moved, tol)?;
    for face in faces {
        if images_of(model, &built, face)?.is_empty()
            && !proved_gone(model, faces, face, moved, tol)?
        {
            ogeom_bail!(
                Construction,
                "faces moved past their neighbours by different amounts leave \
                 a face that vanishes in every order, and the planes it is \
                 bounded by do not prove it gone"
            );
        }
    }
    Ok(built)
}

/// The refusal of results that differ between orders.
fn depends() -> OgeomResult<Built> {
    ogeom_bail!(
        Construction,
        "faces moved past their neighbours by different amounts give \
         different faces in different orders: the solid depends on the order \
         they move in"
    )
}

/// The faces `face` became in `built`.
fn images_of(model: &Model, built: &Built, face: &Shape) -> OgeomResult<Vec<Shape>> {
    let present: FastSet<TShapeId> = explore_unique(model, &built.shape, ShapeType::Face)?
        .iter()
        .map(Shape::node)
        .collect();
    Ok(built
        .history
        .trace(face)
        .iter()
        .filter(|f| present.contains(&f.node()))
        .cloned()
        .collect())
}

/// Refuse a result with a face off every plane in `planes` (unmoved faces'
/// planes and moved faces' asked-for ones), or an image of a moved face
/// off its own asked-for plane or facing the other way.
fn on_asked_planes(
    model: &Model,
    built: &Built,
    planes: &[(Point, Vector)],
    moved: &[Move],
    tol: Tolerances,
) -> OgeomResult<()> {
    let on = |p: Point, n: Vector, plane: &(Point, Vector)| {
        n.cross(plane.1).magnitude() <= tol.angular()
            && (p - plane.0).dot(plane.1).abs() <= tol.confusion()
    };
    for face in explore_unique(model, &built.shape, ShapeType::Face)? {
        let (p, n) = face_normal(model, &face, tol)?;
        if !planes.iter().any(|plane| on(p, n, plane)) {
            ogeom_bail!(
                Construction,
                "faces moved past their neighbours by different amounts leave \
                 a face on a plane no face stands on or was moved to"
            );
        }
    }
    for m in moved {
        let asked = (m.at + m.normal * m.d, m.normal);
        for image in images_of(model, built, &m.face)? {
            let (p, n) = face_normal(model, &image, tol)?;
            if !on(p, n, &asked) || n.dot(m.normal) <= 0.0 {
                ogeom_bail!(
                    Construction,
                    "faces moved past their neighbours by different amounts \
                     leave a moved face off the plane it was moved to"
                );
            }
        }
    }
    Ok(())
}

/// Whether `edge` runs along a straight line.
fn is_line(model: &Model, edge: &Shape) -> bool {
    let Some(ogeom_topo::EdgeRepr::Curve3d { curve, .. }) = model
        .node(edge)
        .and_then(|n| n.data().as_edge())
        .and_then(|d| d.curve3d())
    else {
        return false;
    };
    let mut curve = model.geometry().curve(*curve);
    while let Some(ogeom_geom::Curve::Trimmed(t)) = curve {
        curve = Some(t.basis());
    }
    matches!(curve, Some(ogeom_geom::Curve::Line(_)))
}

/// A planar face of a result as the orders are compared by: its outward
/// normal, its plane's offset along it, and its edges' ends.
struct Outline {
    normal: Vector,
    offset: f64,
    edges: Vec<(Point, Point)>,
}

/// The outlines of `shape`'s faces; refused where a face is not planar or
/// an edge is not a segment between two vertices.
fn outlines_of(model: &Model, shape: &Shape, tol: Tolerances) -> OgeomResult<Vec<Outline>> {
    let point = |v: &Shape| -> OgeomResult<Point> {
        let Some(data) = model.node(v).and_then(|x| x.data().as_vertex()) else {
            ogeom_bail!(Construction, "vertex node holds no vertex data");
        };
        Ok(v.transform(model.datums())?.apply(data.point))
    };
    let mut out = Vec::new();
    for face in explore_unique(model, shape, ShapeType::Face)? {
        if !matches!(surface_of(model, &face), Some(SurfaceGeometry::Plane(_))) {
            ogeom_bail!(
                Construction,
                "faces moved past their neighbours by different amounts leave \
                 a face that is not planar"
            );
        }
        let (p, normal) = face_normal(model, &face, tol)?;
        let mut edges = Vec::new();
        for e in explore_unique(model, &face, ShapeType::Edge)? {
            let ends = explore_unique(model, &e, ShapeType::Vertex)?;
            let ([a, b], true) = (&ends[..], is_line(model, &e)) else {
                ogeom_bail!(
                    Construction,
                    "faces moved past their neighbours by different amounts \
                     leave an edge that is not a segment to compare"
                );
            };
            edges.push((point(a)?, point(b)?));
        }
        out.push(Outline {
            normal,
            offset: normal.dot(p - Point::ORIGIN),
            edges,
        });
    }
    Ok(out)
}

/// Whether two results have the same faces: each face of one matched to
/// its own face of the other, facing the same way on the same plane, with
/// the same edges end for end, all to within the confusion distance. The
/// normals are compared to the angular tolerance, far tighter than the
/// confusion distance over a face: it can refuse faces that are alike,
/// never pass faces that differ.
fn alike(one: &[Outline], other: &[Outline], tol: Tolerances) -> bool {
    let near = |p: Point, q: Point| (p - q).magnitude() <= tol.confusion();
    let same_edges = |a: &[(Point, Point)], b: &[(Point, Point)]| {
        if a.len() != b.len() {
            return false;
        }
        let mut used = vec![false; b.len()];
        a.iter().all(|&(p, q)| {
            let found = b.iter().enumerate().position(|(i, &(r, s))| {
                !used[i] && ((near(p, r) && near(q, s)) || (near(p, s) && near(q, r)))
            });
            found.is_some_and(|i| {
                used[i] = true;
                true
            })
        })
    };
    if one.len() != other.len() {
        return false;
    }
    let mut used = vec![false; other.len()];
    one.iter().all(|f| {
        let found = other.iter().enumerate().position(|(i, g)| {
            !used[i]
                && (f.normal - g.normal).magnitude() <= tol.angular()
                && (f.offset - g.offset).abs() <= tol.confusion()
                && same_edges(&f.edges, &g.edges)
        });
        found.is_some_and(|i| {
            used[i] = true;
            true
        })
    })
}

/// Whether `face`, planar and convex, has nothing left once its own plane
/// and its neighbours' stand where the move asks (each moved face's plane
/// shifted by its amount, the others where they are).
///
/// A convex face is the part of its plane on the inner side of each
/// neighbour's plane, read from its own corners. The planes move parallel
/// to themselves, so the region they cut out stays bounded; if it is not
/// empty it is the hull of its corners, each where two of the neighbours'
/// planes meet the face's, inside every other. No such corner, or corners
/// all on one line, prove the face gone (no area left) at the asked
/// planes. Anything else, including a face with a hole or a corner not on
/// the inner side of its neighbours (a face that is not convex), is not
/// proved.
fn proved_gone(
    model: &Model,
    faces: &[Shape],
    face: &Shape,
    moved: &[Move],
    tol: Tolerances,
) -> OgeomResult<bool> {
    if !matches!(surface_of(model, face), Some(SurfaceGeometry::Plane(_)))
        || explore_unique(model, face, ShapeType::Wire)?.len() != 1
    {
        return Ok(false);
    }
    let asked = |model: &Model, f: &Shape| -> OgeomResult<(Point, Point, Vector)> {
        let (p, n) = face_normal(model, f, tol)?;
        let shift = moved
            .iter()
            .find(|m| m.face.node() == f.node())
            .map_or(0.0, |m| m.d);
        Ok((p, p + n * shift, n))
    };
    let mut corners = Vec::new();
    for v in explore_unique(model, face, ShapeType::Vertex)? {
        let Some(data) = model.node(&v).and_then(|x| x.data().as_vertex()) else {
            ogeom_bail!(Construction, "vertex node holds no vertex data");
        };
        corners.push(v.transform(model.datums())?.apply(data.point));
    }
    let Ok(count) = u32::try_from(corners.len()) else {
        return Ok(false);
    };
    if count < 3 {
        return Ok(false);
    }
    let centre = corners.iter().fold(Point::ORIGIN, |c, p| {
        c + (*p - Point::ORIGIN) / f64::from(count)
    });
    // Each neighbour's plane as it will stand, signed so the face's inner
    // side reads positive.
    let mut sides: Vec<(Point, Vector)> = Vec::new();
    for n in neighbours(model, faces, face)? {
        if !matches!(surface_of(model, &n), Some(SurfaceGeometry::Plane(_))) {
            return Ok(false);
        }
        let (was, at, normal) = asked(model, &n)?;
        let inner = (centre - was).dot(normal);
        if inner.abs() <= tol.confusion() {
            return Ok(false);
        }
        let normal = normal * inner.signum();
        if corners
            .iter()
            .any(|c| (*c - was).dot(normal) < -tol.confusion())
        {
            return Ok(false);
        }
        sides.push((at, normal));
    }
    let (_, own_at, own) = asked(model, face)?;
    let mut met = false;
    let mut inside: Vec<Point> = Vec::new();
    for i in 0..sides.len() {
        for j in i + 1..sides.len() {
            let rows = [own, sides[i].1, sides[j].1];
            let rhs = [
                own.dot(own_at - Point::ORIGIN),
                sides[i].1.dot(sides[i].0 - Point::ORIGIN),
                sides[j].1.dot(sides[j].0 - Point::ORIGIN),
            ];
            let det = rows[0].dot(rows[1].cross(rows[2]));
            if det.abs() <= tol.angular() {
                continue;
            }
            let x = (rows[1].cross(rows[2]) * rhs[0]
                + rows[2].cross(rows[0]) * rhs[1]
                + rows[0].cross(rows[1]) * rhs[2])
                / det;
            met = true;
            let p = Point::ORIGIN + x;
            if sides
                .iter()
                .all(|(at, n)| (p - *at).dot(*n) >= -tol.confusion())
            {
                inside.push(p);
            }
        }
    }
    // The region left is the hull of the corners inside every side: gone
    // where there are none, or where they all lie on one line (no area
    // left, a face pushed to meet the neighbour across it).
    let mut far = (0.0, 0, 0);
    for (i, a) in inside.iter().enumerate() {
        for (j, b) in inside.iter().enumerate() {
            let d = (*b - *a).magnitude();
            if d > far.0 {
                far = (d, i, j);
            }
        }
    }
    if far.0 <= tol.confusion() {
        return Ok(met);
    }
    let (a, b) = (inside[far.1], inside[far.2]);
    let line = (b - a) / far.0;
    Ok(inside.iter().all(|p| {
        let q = *p - a;
        (q - line * q.dot(line)).magnitude() <= tol.confusion()
    }))
}

/// Every order of `n` things.
fn orders(n: usize) -> Vec<Vec<usize>> {
    if n == 0 {
        return vec![Vec::new()];
    }
    let mut out = Vec::new();
    for rest in orders(n - 1) {
        for at in 0..=rest.len() {
            let mut order = rest.clone();
            order.insert(at, n - 1);
            out.push(order);
        }
    }
    out
}

/// `solid` with each group's faces offset by its amount, one group at a
/// time in `order`.
fn turns(
    model: &mut Model,
    solid: &Shape,
    groups: &[(f64, Vec<Shape>)],
    order: &[usize],
    tol: Tolerances,
) -> OgeomResult<Built> {
    let mut current = solid.clone();
    let mut images: Vec<Vec<Shape>> = groups.iter().map(|(_, f)| f.clone()).collect();
    let mut steps: Vec<ogeom_algo::History> = Vec::new();
    for &g in order {
        if images[g].is_empty() {
            continue;
        }
        let step = crate::shape::offset_faces(model, &current, &images[g], groups[g].0, tol)?;
        let present: FastSet<TShapeId> = explore_unique(model, &step.shape, ShapeType::Face)?
            .iter()
            .map(Shape::node)
            .collect();
        for list in &mut images {
            let mut next: Vec<Shape> = Vec::new();
            for f in list.iter() {
                for image in step.history.trace(f) {
                    if present.contains(&image.node())
                        && !next.iter().any(|n| n.node() == image.node())
                    {
                        next.push(image.clone());
                    }
                }
            }
            *list = next;
        }
        current = step.shape;
        steps.push(step.history);
    }
    Ok(Built::new(current, ogeom_algo::History::chain(&steps)))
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
            if planar {
                tilted_in_a_radial_slab(model, piece, moved, tol)?;
            }
            let against = planar && {
                let (_, n) = face_normal(model, piece, tol)?;
                moved.iter().any(|m| n.dot(m.along(p)) < -tol.angular())
            };
            // A curved face inside a cylinder face's slab is not read: no one
            // direction says what the radial move does along it.
            let mut still = true;
            for m in moved {
                still &= m.radial.is_none() && holds(model, piece, m.normal * m.d, tol)?;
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

/// Refuse a planar `piece` inside a cylinder face's slab that is neither
/// square to the axis nor along it. Moved along the radius, the slab meets
/// such a plane on the side facing its move at some points and on the
/// other side at others (the sign of its normal's part along the radius
/// turns over the plane through the axis), so no one point reads it. A
/// plane square to the axis meets every radial move edge on, and one
/// along it meets every point on one side; each is read at one point
/// exactly. Square and along are judged by the angle times the piece's
/// reach from the axis's origin, against the confusion distance.
fn tilted_in_a_radial_slab(
    model: &Model,
    piece: &Shape,
    moved: &[Move],
    tol: Tolerances,
) -> OgeomResult<()> {
    for m in moved {
        let Some((axis, _)) = m.radial else {
            continue;
        };
        let a = axis.direction.vector();
        let (_, n) = face_normal(model, piece, tol)?;
        let mut reach: f64 = 0.0;
        for v in explore_unique(model, piece, ShapeType::Vertex)? {
            let Some(data) = model.node(&v).and_then(|x| x.data().as_vertex()) else {
                ogeom_bail!(Construction, "vertex node holds no vertex data");
            };
            let p = v.transform(model.datums())?.apply(data.point);
            reach = reach.max((p - axis.location).magnitude());
        }
        let square = n.cross(a).magnitude() * reach <= tol.confusion();
        let along = n.dot(a).abs() * reach <= tol.confusion();
        if !square && !along {
            ogeom_bail!(
                Construction,
                "a flat face tilted to a cylinder face's axis lies inside the \
                 slab it is offset through; the move would meet it from both \
                 sides, which is not read"
            );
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

/// A cylinder face's axis and radius, placed where the face stands, and
/// the placed frame's `x` and `y` that angles about the axis are read by.
fn cylinder_axis(
    model: &Model,
    face: &Shape,
    tol: Tolerances,
) -> OgeomResult<(Axis, f64, Vector, Vector)> {
    let Some(SurfaceGeometry::Cylinder(c)) = surface_of(model, face) else {
        ogeom_bail!(Construction, "a cylinder face has no cylinder");
    };
    let c = c.cylinder();
    let frame = c.frame();
    let placement = face.transform(model.datums())?;
    let axis = Axis {
        location: placement.apply(frame.origin()),
        direction: placement.apply_direction(frame.z(), tol)?,
    };
    let x = placement.apply_direction(frame.x(), tol)?.vector();
    let y = axis.direction.vector().cross(x);
    Ok((axis, c.radius() * placement.scale_factor().abs(), x, y))
}

/// The slab a cylinder face sweeps offset along its radius, and the slab's
/// face on the moved radius.
///
/// The slab is the region swept exactly where every neighbour stands still
/// under the move: a plane square to the axis (a cap, holding every radial
/// direction) or a plane through it (holding the radial direction along
/// it). Each edge the face shares with a neighbour then lies on that
/// plane, an arc at one height or a line along the axis at one angle, and
/// a seam is such a line. If every corner stands at the lowest or highest
/// height and the lines stand at no more than two angles, the face's
/// boundary lies on the boundary of one rectangle in angle and height, so
/// the face is that rectangle: a whole band, or the part of one between the
/// two angles. Its slab is the rectangle's profile from the old radius to
/// the new, turned about the axis through the face's angle.
fn round_slab(
    model: &mut Model,
    faces: &[Shape],
    m: &Move,
    tol: Tolerances,
) -> OgeomResult<(Shape, Shape)> {
    use core::f64::consts::TAU;
    let (axis, r, x, y) = cylinder_axis(model, &m.face, tol)?;
    let Some((_, out)) = m.radial else {
        ogeom_bail!(Construction, "a cylinder face's move has no axis");
    };
    let to = r + out * m.d;
    if to <= tol.confusion() {
        ogeom_bail!(
            Construction,
            "a cylinder face offset to its axis or past it has no radius left \
             to move to"
        );
    }
    let a = axis.direction.vector();
    let o = axis.location;
    let read = |model: &Model, v: &Shape| -> OgeomResult<(f64, f64)> {
        let Some(data) = model.node(v).and_then(|x| x.data().as_vertex()) else {
            ogeom_bail!(Construction, "vertex node holds no vertex data");
        };
        let p = v.transform(model.datums())?.apply(data.point);
        Ok(read_point(p, o, a, x, y))
    };
    let mut heights = Vec::new();
    for v in explore_unique(model, &m.face, ShapeType::Vertex)? {
        heights.push(read(model, &v)?.1);
    }
    let low = heights.iter().copied().fold(f64::INFINITY, f64::min);
    let high = heights.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    // The slab's caps and sides are exact; a neighbour turned by an angle
    // leaves them by that angle times this far at most.
    let reach = r.max(to).max(high - low);
    for n in neighbours(model, faces, &m.face)? {
        if let Some(SurfaceGeometry::Cylinder(_)) = surface_of(model, &n) {
            let (other, radius, _, _) = cylinder_axis(model, &n, tol)?;
            let q = other.location - o;
            if other.direction.vector().cross(a).magnitude() * reach <= tol.confusion()
                && (q - a * q.dot(a)).magnitude() <= tol.confusion()
                && (radius - r).abs() <= tol.confusion()
            {
                ogeom_bail!(
                    Construction,
                    "a cylinder wall split into several faces is offset past its \
                     neighbours only as one face"
                );
            }
        }
        let held = matches!(surface_of(model, &n), Some(SurfaceGeometry::Plane(_))) && {
            let (p, normal) = face_normal(model, &n, tol)?;
            normal.cross(a).magnitude() * reach <= tol.confusion()
                || (normal.dot(a).abs() * reach <= tol.confusion()
                    && (p - o).dot(normal).abs() <= tol.confusion())
        };
        if !held {
            ogeom_bail!(
                Construction,
                "a cylinder face is offset past its neighbours only where each \
                 is a plane square to its axis or through it; another neighbour \
                 would not bound the slab"
            );
        }
    }
    let wires = explore_unique(model, &m.face, ShapeType::Wire)?.len();
    let seamless = wires == 2
        && explore_unique(model, &m.face, ShapeType::Edge)?
            .iter()
            .all(|e| !is_line(model, e));
    if seamless {
        ogeom_bail!(
            Construction,
            "a cylinder band bounded by two circles with no seam between them \
             is not offset past its neighbours"
        );
    }
    if wires != 1 {
        ogeom_bail!(
            Construction,
            "a cylinder face with a hole in it is not offset past its \
             neighbours"
        );
    }
    let stepped = || {
        ogeom_core::ogeom_err!(
            Construction,
            "a cylinder face offset past its neighbours must span one band of \
             heights between at most two angles; a stepped face is not built"
        )
    };
    if high - low <= tol.confusion() {
        return Err(stepped());
    }
    if heights
        .iter()
        .any(|&h| (h - low).abs() > tol.confusion() && (h - high).abs() > tol.confusion())
    {
        return Err(stepped());
    }
    // Lines along the axis, met once by the face (a seam is met twice).
    let mut met: Vec<(TShapeId, usize)> = Vec::new();
    for e in ogeom_topo::explore(model, &m.face, ogeom_topo::Filter::OfType(ShapeType::Edge))? {
        match met.iter_mut().find(|(id, _)| *id == e.node()) {
            Some((_, k)) => *k += 1,
            None => met.push((e.node(), 1)),
        }
    }
    let mut angles: Vec<f64> = Vec::new();
    for e in explore_unique(model, &m.face, ShapeType::Edge)? {
        if met.iter().any(|(id, k)| *id == e.node() && *k > 1) {
            continue;
        }
        let ends = explore_unique(model, &e, ShapeType::Vertex)?;
        let mut read_ends = Vec::new();
        for v in &ends {
            read_ends.push(read(model, v)?);
        }
        let [(t0, h0), (t1, h1)] = read_ends[..] else {
            continue;
        };
        if (h1 - h0).abs() <= tol.confusion() {
            continue;
        }
        if r * angle_between(t0, t1) > tol.confusion() {
            return Err(stepped());
        }
        if !angles
            .iter()
            .any(|&t| r * angle_between(t, t0) <= tol.confusion())
        {
            angles.push(t0);
        }
    }
    let (start, turn) = match angles[..] {
        [] => (0.0, TAU),
        [t0, t1] => {
            let ccw = |from: f64, to: f64| (to - from).rem_euclid(TAU);
            let Some(within) = inner_point(model, &m.face, tol)? else {
                ogeom_bail!(
                    Construction,
                    "a cylinder face has no point clear of its edges to read \
                     its angle by"
                );
            };
            let (inside, _) = read_point(within, o, a, x, y);
            if ccw(t0, inside) < ccw(t0, t1) {
                (t0, ccw(t0, t1))
            } else {
                (t1, ccw(t1, t0))
            }
        }
        _ => return Err(stepped()),
    };
    // The lines and heights fix the rectangle's corners; the arcs must run
    // its whole width at both heights, and no further, for the face to be
    // that rectangle and not one winding round past it.
    let mut spans = [0.0, 0.0];
    for e in explore_unique(model, &m.face, ShapeType::Edge)? {
        if met.iter().any(|(id, k)| *id == e.node() && *k > 1) || is_line(model, &e) {
            continue;
        }
        let Some((range, end)) = arc_of(model, &e)? else {
            ogeom_bail!(
                Construction,
                "a cylinder face's edge at one height is not an arc of a circle"
            );
        };
        let h = read(model, &end)?.1;
        spans[usize::from((h - high).abs() <= tol.confusion())] += range;
    }
    if spans.iter().any(|s| r * (s - turn).abs() > tol.confusion()) {
        ogeom_bail!(
            Construction,
            "a cylinder face's arcs do not span the angle between its lines at \
             both heights"
        );
    }
    let u = x * start.cos() + y * start.sin();
    let (inner, outer) = (r.min(to), r.max(to));
    let corners = [
        o + a * low + u * inner,
        o + a * low + u * outer,
        o + a * high + u * outer,
        o + a * high + u * inner,
    ];
    let wire = ogeom_algo::make_polygon(model, &corners, true, tol)?.shape;
    let plane = Plane::new(Frame::new(
        corners[0],
        ogeom_math::Direction::new(a.cross(u), tol)?,
        ogeom_math::Direction::new(u, tol)?,
        tol,
    )?);
    let profile = ogeom_algo::make_face(
        model,
        ogeom_geom::PlaneSurface::new(plane).into(),
        &[wire],
        tol,
    )?
    .shape;
    let slab = ogeom_algo::make_revolution(model, &profile, axis, turn, tol)?.shape;
    let mut top = None;
    for f in explore_unique(model, &slab, ShapeType::Face)? {
        if matches!(surface_of(model, &f), Some(SurfaceGeometry::Cylinder(_)))
            && (cylinder_axis(model, &f, tol)?.1 - to).abs() <= tol.confusion()
        {
            top = Some(f);
        }
    }
    let Some(top) = top else {
        ogeom_bail!(
            Construction,
            "a cylinder face's slab has no face on its moved radius"
        );
    };
    Ok((slab, top))
}

/// The angle `edge` turns through, read from its circle's parameter, and
/// one of its ends; `None` where it is not an arc of a circle.
fn arc_of(model: &Model, edge: &Shape) -> OgeomResult<Option<(f64, Shape)>> {
    let Some(ogeom_topo::EdgeRepr::Curve3d { curve, range, .. }) = model
        .node(edge)
        .and_then(|n| n.data().as_edge())
        .and_then(|d| d.curve3d())
    else {
        return Ok(None);
    };
    let mut curve = model.geometry().curve(*curve);
    while let Some(ogeom_geom::Curve::Trimmed(t)) = curve {
        curve = Some(t.basis());
    }
    if !matches!(curve, Some(ogeom_geom::Curve::Circle(_))) {
        return Ok(None);
    }
    let Some(end) = explore_unique(model, edge, ShapeType::Vertex)?
        .into_iter()
        .next()
    else {
        return Ok(None);
    };
    Ok(Some(((range.1 - range.0).abs(), end)))
}

/// The unsigned angle between two angles about an axis, at most a half
/// turn.
fn angle_between(t0: f64, t1: f64) -> f64 {
    use core::f64::consts::{PI, TAU};
    let d = (t1 - t0).rem_euclid(TAU);
    if d > PI { TAU - d } else { d }
}

/// The angle and height of `p` about the axis through `o` along `a`, read
/// in the frame `x`, `y`.
fn read_point(p: Point, o: Point, a: Vector, x: Vector, y: Vector) -> (f64, f64) {
    let q = p - o;
    (q.dot(y).atan2(q.dot(x)), q.dot(a))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, reason = "test code")]

    use super::*;
    use ogeom_math::{Direction, Frame};

    const T: Tolerances = Tolerances::millimetres();

    /// A cube 10 on a side, its top moved down by `d`, and one of its sides:
    /// pushed down 10, the top meets the bottom and the side has no area
    /// left; pushed down 5 it keeps half.
    #[test]
    fn a_side_left_no_area_is_proved_gone_and_one_left_some_is_not() {
        for (d, gone) in [(-10.0, true), (-5.0, false), (-12.0, true)] {
            let mut model = Model::new();
            let frame =
                Frame::new(Point::new(0.0, 0.0, 0.0), Direction::Z, Direction::X, T).unwrap();
            let cube = ogeom_algo::make_box(&mut model, frame, (10.0, 10.0, 10.0), T)
                .unwrap()
                .shape;
            let faces = explore_unique(&model, &cube, ShapeType::Face).unwrap();
            let pick = |want: Vector| {
                faces
                    .iter()
                    .find(|f| face_normal(&model, f, T).unwrap().1.dot(want) > 0.99)
                    .unwrap()
                    .clone()
            };
            let top = pick(Vector::new(0.0, 0.0, 1.0));
            let side = pick(Vector::new(1.0, 0.0, 0.0));
            let (at, normal) = face_normal(&model, &top, T).unwrap();
            let moved = [Move {
                face: top,
                d,
                normal,
                at,
                radial: None,
            }];
            assert_eq!(
                proved_gone(&model, &faces, &side, &moved, T).unwrap(),
                gone,
                "pushed {d}"
            );
        }
    }
}
