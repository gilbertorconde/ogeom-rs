//! Sweeping a profile of several faces that share edges: a sketch's adjacent
//! regions.
//!
//! Each face sweeps into a solid of its own, and the solids glue into one
//! compsolid along the walls their shared edges sweep. A shared edge sweeps
//! one wall, bounding the solid on each side of it, once from each side;
//! faces touching nowhere, or only at isolated points, stay separate solids
//! in a compound, whether or not they share a vertex there. The outer boundary of the result is the single solid the
//! regions make together ([`outer_solid`](crate::outer_solid)).
//!
//! The pieces may not overlap: overlapping regions would sweep solids
//! through each other, so the profile is refused before anything is built
//! if its faces are not in one plane, if two of their boundaries cross or
//! run along each other without sharing an edge, if one face holds part of
//! another, or (for a revolution) if they lie on both sides of the axis.
//! Two boundaries that meet where either edge ends only touch there: a
//! corner on a corner, or a corner on an edge. Whether the faces overlap
//! beside such a point is the containment test's to say.

use ogeom_core::{FastMap, OgeomResult, Tolerances, ogeom_bail};
use ogeom_geom::{Curve3d, Surface as _, SurfaceKind};
use ogeom_intersect::{CurveCurveOptions, intersect_curves};
use ogeom_math::{Axis, Point, Vector};
use ogeom_topo::{Filter, Model, Orientation, SameKey, Shape, ShapeType, explore};

use crate::build::{edge_vertices, make_compound, make_compsolid, placed_edge_curve};
use crate::history::{Built, History};
use crate::reshape::Reshape;

/// The faces a profile of several faces holds, in order: the faces of a
/// shell, or those of a compound of faces and shells.
///
/// # Errors
///
/// Construction if the profile holds anything but faces, holds no face, or
/// holds one face twice.
pub(super) fn profile_faces(model: &Model, profile: &Shape) -> OgeomResult<Vec<Shape>> {
    let mut faces: Vec<Shape> = Vec::new();
    let mut stack = vec![profile.clone()];
    while let Some(shape) = stack.pop() {
        match model.kind_of(&shape)? {
            ShapeType::Face => {
                if faces.iter().any(|f| f.is_same(&shape)) {
                    ogeom_bail!(
                        Construction,
                        "the profile holds one face twice; each region of a \
                         profile of several faces is swept once"
                    );
                }
                faces.push(shape);
            }
            ShapeType::Shell | ShapeType::Compound => {
                stack.extend(model.children_of(&shape)?.into_iter().rev());
            }
            other => ogeom_bail!(
                Construction,
                "a profile of several faces holds faces only; this one holds a \
                 {other:?}"
            ),
        }
    }
    if faces.is_empty() {
        ogeom_bail!(Construction, "the profile holds no face to sweep");
    }
    Ok(faces)
}

/// The plane every face lies in, as a point on it and its unit normal.
///
/// # Errors
///
/// Construction if a face is not planar or the faces are not in one plane.
pub(super) fn one_plane(
    model: &Model,
    faces: &[Shape],
    tol: Tolerances,
) -> OgeomResult<(Point, Vector)> {
    let (origin, normal) = crate::measure::face_normal(model, &faces[0], tol)?;
    let normal = normal / normal.magnitude();
    for face in faces {
        let Some(data) = model.node(face).and_then(|n| n.data().as_face()) else {
            ogeom_bail!(Dangling, "a face of the profile is not in this model");
        };
        let Some(surface) = model.geometry().surface(data.surface) else {
            ogeom_bail!(Dangling, "a face's surface is not in this model");
        };
        if surface.kind() != SurfaceKind::Plane {
            ogeom_bail!(
                Construction,
                "a profile of several faces sweeps planar faces; one face here \
                 is a {:?}",
                surface.kind()
            );
        }
        let (_, own) = crate::measure::face_normal(model, face, tol)?;
        if own.cross(normal).magnitude() > own.magnitude() * tol.angular() {
            ogeom_bail!(
                Construction,
                "the faces of the profile are not in one plane; regions swept \
                 from different planes can pass through each other"
            );
        }
        for edge in explore(model, face, Filter::OfType(ShapeType::Edge))? {
            for point in edge_samples(model, &edge, tol)? {
                if (point - origin).dot(normal).abs() > tol.confusion() * 10.0 {
                    ogeom_bail!(
                        Construction,
                        "the faces of the profile are not in one plane; regions \
                         swept from different planes can pass through each other"
                    );
                }
            }
        }
    }
    Ok((origin, normal))
}

/// Refuse faces whose regions overlap.
///
/// Two planar regions overlap only if their boundaries cross, run along each
/// other, or one region holds a point of the other's boundary. Edges both
/// faces share are their common boundary and are skipped. Two edges meeting
/// where either of them ends, at a vertex both share or at two vertices (or
/// a vertex and an edge's inside) in one place, touch there and do not
/// cross: where the boundaries go on into each other's regions from such a
/// point, the containment test below finds it.
///
/// # Errors
///
/// Construction naming how the faces overlap.
pub(super) fn apart(model: &Model, faces: &[Shape], tol: Tolerances) -> OgeomResult<()> {
    struct Bound {
        edge: Shape,
        curve: ogeom_geom::Curve,
        ends: Vec<(Shape, Point)>,
    }
    let near = tol.confusion() * 10.0;
    // Faces whose boxes miss each other cannot overlap.
    let boxes: Vec<ogeom_math::Aabb> = faces
        .iter()
        .map(|f| Ok(crate::face_bounds(model, f)?.expanded(near)))
        .collect::<OgeomResult<_>>()?;
    let mut bounds: Vec<Vec<Bound>> = Vec::with_capacity(faces.len());
    for face in faces {
        let mut own = Vec::new();
        for edge in explore(model, face, Filter::OfType(ShapeType::Edge))? {
            if own.iter().any(|b: &Bound| b.edge.is_same(&edge)) {
                continue;
            }
            let Some((curve, (lo, hi))) = placed_edge_curve(model, &edge, tol)? else {
                ogeom_bail!(Construction, "an edge of the profile has no curve");
            };
            let curve: ogeom_geom::Curve =
                ogeom_geom::TrimmedCurve::new(curve, lo, hi, tol)?.into();
            let mut ends = Vec::new();
            if let Some((start, end)) = edge_vertices(model, &edge)? {
                for vertex in [start, end] {
                    let point = vertex_point(model, &vertex)?;
                    ends.push((vertex, point));
                }
            }
            own.push(Bound { edge, curve, ends });
        }
        bounds.push(own);
    }

    let options = CurveCurveOptions {
        gap: tol.confusion(),
        ..CurveCurveOptions::for_tolerances(tol)
    };
    for (i, first) in bounds.iter().enumerate() {
        for (j, second) in bounds.iter().enumerate().skip(i + 1) {
            if !boxes[i].intersects(&boxes[j]) {
                continue;
            }
            for a in first {
                for b in second {
                    if a.edge.is_same(&b.edge) {
                        continue;
                    }
                    let met = intersect_curves(&a.curve, &b.curve, options, tol)?;
                    if !met.overlaps.is_empty() {
                        ogeom_bail!(
                            Construction,
                            "two faces of the profile have edges running along \
                             each other without sharing them; split the longer \
                             edge where the other ends so the faces share it"
                        );
                    }
                    for crossing in &met.crossings {
                        let at_end = |ends: &[(Shape, Point)]| {
                            ends.iter()
                                .any(|(_, p)| (crossing.point - *p).magnitude() <= near)
                        };
                        if !at_end(&a.ends) && !at_end(&b.ends) {
                            ogeom_bail!(
                                Construction,
                                "the boundaries of two faces of the profile cross \
                                 at {:?}, inside an edge of each: the faces overlap",
                                crossing.point
                            );
                        }
                    }
                }
            }
        }
    }

    // The boundaries cross nowhere, so each face either holds the other's
    // unshared edges whole or holds none of them, beyond the points where
    // the two touch.
    let deflection = ogeom_mesh::Deflection {
        chord: tol.confusion() * 100.0,
        ..ogeom_mesh::Deflection::for_tolerances(tol)
    };
    for (i, face) in faces.iter().enumerate() {
        for (j, other) in bounds.iter().enumerate() {
            if i == j || !boxes[i].intersects(&boxes[j]) {
                continue;
            }
            for b in other {
                if bounds[i].iter().any(|a| a.edge.is_same(&b.edge)) {
                    continue;
                }
                // An edge's points away from its ends: a point of it on the
                // face's boundary is where the two touch, and only a point
                // inside the face is held by it.
                let (lo, hi) = b.curve.domain();
                let mut held = false;
                for share in [0.25, 0.5, 0.75] {
                    let at = b.curve.point_at(lo + (hi - lo) * share, tol)?;
                    held |= crate::classify_on_face(model, face, at, deflection, tol)?
                        == crate::Containment::In;
                }
                if held {
                    ogeom_bail!(
                        Construction,
                        "one face of the profile holds part of another: the \
                         regions overlap, and their sweeps would pass through \
                         each other"
                    );
                }
            }
        }
    }
    Ok(())
}

/// Refuse a profile of several faces that a revolution about `axis` would
/// sweep through itself: the faces must lie in one plane through the axis,
/// all on one side of it.
///
/// # Errors
///
/// Construction if the axis is not in the profile's plane or the faces lie
/// on both sides of it.
pub(super) fn beside_axis(
    model: &Model,
    faces: &[Shape],
    (origin, normal): (Point, Vector),
    axis: Axis,
    tol: Tolerances,
) -> OgeomResult<()> {
    let along = axis.direction.vector();
    if along.dot(normal).abs() > tol.angular()
        || (axis.location - origin).dot(normal).abs() > tol.confusion() * 10.0
    {
        ogeom_bail!(
            Construction,
            "a profile of several faces revolves about an axis in its own plane; \
             off that plane the regions' turns can pass through each other"
        );
    }
    // Across the axis within the plane: which side a point is on.
    let across = along.cross(normal);
    let mut sides = (false, false);
    for face in faces {
        for edge in explore(model, face, Filter::OfType(ShapeType::Edge))? {
            for point in edge_samples(model, &edge, tol)? {
                let side = (point - axis.location).dot(across);
                if side > tol.confusion() * 10.0 {
                    sides.0 = true;
                } else if side < -tol.confusion() * 10.0 {
                    sides.1 = true;
                }
            }
        }
    }
    if sides.0 && sides.1 {
        ogeom_bail!(
            Construction,
            "the faces of the profile lie on both sides of the axis, so their \
             turns pass through each other"
        );
    }
    Ok(())
}

/// The walls built so far in one sweep of a profile of several faces, keyed
/// by the profile edge each rose from, so an edge two faces share sweeps one
/// wall that both solids hold.
#[derive(Default)]
pub(super) struct Walls {
    /// The face of the profile being swept.
    pub(super) region: usize,
    /// Each edge's wall: the region that built it, the edge as that region
    /// walked it, and the wall as that region's solid holds it.
    built: FastMap<SameKey, (usize, Shape, Option<Shape>)>,
    /// The edges two regions have shared.
    shared: ogeom_core::FastSet<SameKey>,
    /// The pairs of regions that share a wall.
    links: Vec<(usize, usize)>,
}

impl Walls {
    /// The wall `edge` sweeps, built by `build` unless another face of the
    /// profile already swept it; then that wall, as the solid on this side
    /// holds it, and no history: the first sweep recorded it.
    pub(super) fn sweep(
        &mut self,
        model: &mut Model,
        edge: &Shape,
        build: impl FnOnce(&mut Model) -> OgeomResult<(Option<Shape>, History)>,
    ) -> OgeomResult<(Option<Shape>, History)> {
        let key = SameKey(edge.clone());
        if let Some((region, first, wall)) = self.built.get(&key)
            && *region != self.region
        {
            if first.orientation() == edge.orientation() {
                ogeom_bail!(
                    Construction,
                    "two faces of the profile walk a shared edge the same way, \
                     so they lie on one side of it and overlap"
                );
            }
            if !self.shared.insert(key) {
                ogeom_bail!(
                    Construction,
                    "an edge of the profile bounds more than two of its faces"
                );
            }
            self.links.push((*region, self.region));
            return Ok((wall.as_ref().map(Shape::reversed), History::new()));
        }
        let (wall, history) = build(model)?;
        self.built
            .entry(key)
            .or_insert_with(|| (self.region, edge.clone(), wall.clone()));
        Ok((wall, history))
    }
}

/// Sweep each face of `faces` with `one`, the faces' shared walls through
/// one [`Walls`], and glue the solids: a compsolid for each group of solids
/// joined through shared walls, a lone solid for a face sharing no wall, and
/// a compound of those where there is more than one.
///
/// The history joins each face's and adds the profile generating the result.
pub(super) fn swept_regions(
    model: &mut Model,
    profile: &Shape,
    faces: &[Shape],
    mut one: impl FnMut(&mut Model, &mut Walls, &Shape) -> OgeomResult<Built>,
) -> OgeomResult<Built> {
    let mut walls = Walls::default();
    let mut solids = Vec::with_capacity(faces.len());
    let mut histories = Vec::with_capacity(faces.len());
    for (region, face) in faces.iter().enumerate() {
        walls.region = region;
        let built = one(model, &mut walls, face)?;
        histories.push(built.history);
        solids.push(built.shape);
    }
    glue_groups(model, profile, solids, histories, &walls.links)
}

/// Each face's solid glued to those it shares walls with (`links`, pairs of
/// regions): a compsolid for each group joined through shared walls, a lone
/// solid for a face sharing none, and a compound of those where there is
/// more than one. The history joins each face's and adds the profile
/// generating the result.
fn glue_groups(
    model: &mut Model,
    profile: &Shape,
    solids: Vec<Shape>,
    histories: Vec<History>,
    links: &[(usize, usize)],
) -> OgeomResult<Built> {
    let mut history = History::new();
    for each in histories {
        history = history.joined(each);
    }
    let count = solids.len();

    // Groups of regions joined through shared walls, by union-find.
    let mut parent: Vec<usize> = (0..count).collect();
    fn root(parent: &mut [usize], mut at: usize) -> usize {
        while parent[at] != at {
            parent[at] = parent[parent[at]];
            at = parent[at];
        }
        at
    }
    for &(a, b) in links {
        let (ra, rb) = (root(&mut parent, a), root(&mut parent, b));
        parent[ra.max(rb)] = ra.min(rb);
    }
    let mut groups: Vec<(usize, Vec<Shape>)> = Vec::new();
    for (region, solid) in solids.into_iter().enumerate() {
        let r = root(&mut parent, region);
        match groups.iter_mut().find(|(g, _)| *g == r) {
            Some((_, members)) => members.push(solid),
            None => groups.push((r, vec![solid])),
        }
    }
    let mut pieces = Vec::with_capacity(groups.len());
    for (_, members) in groups {
        if let [solid] = members.as_slice() {
            pieces.push(solid.clone());
        } else {
            let glued = make_compsolid(model, &members)?;
            history = history.joined(glued.history);
            pieces.push(glued.shape);
        }
    }
    let shape = if let [piece] = pieces.as_slice() {
        piece.clone()
    } else {
        let gathered = make_compound(model, &pieces)?;
        history = history.joined(gathered.history);
        gathered.shape
    };
    history.generate(profile, shape.clone());
    Ok(Built::new(shape, history))
}

/// Sweep a profile of one face or several with `sweep`, which sweeps one
/// face into a solid: the way any sweep of a single face takes a sketch's
/// regions.
///
/// A face is swept as it is. The faces of a shell, or of a compound of faces
/// and shells, must lie in one plane and not overlap (and, where `axis` is
/// given, lie on one side of it), as for [`make_prism`](crate::make_prism); each is swept on its
/// own, and then:
///
/// - faces touching nowhere, or only at isolated points, give solids of their
///   own, gathered in a compound;
/// - an edge two faces share sweeps a wall on each side, and where the two
///   walls coincide (the same vertices, each edge of one on an edge of the
///   other) the later solid takes the earlier's wall, reversed, with its
///   edges and vertices: the two solids glue into one compsolid along it, one
///   wall between them. Walls of a shared edge that do not coincide (the two
///   faces' sweeps run differently along their common edge) are refused.
///
/// The history joins each face's, follows each later solid through the
/// gluing, and adds the profile generating the result.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if the
/// profile holds anything but faces, its faces are not planar in one plane,
/// overlap or lie on both sides of `axis`, or a shared edge's walls do not
/// coincide; and whatever `sweep` returns.
pub fn sweep_each_face(
    model: &mut Model,
    profile: &Shape,
    axis: Option<Axis>,
    tol: Tolerances,
    mut sweep: impl FnMut(&mut Model, &Shape) -> OgeomResult<Built>,
) -> OgeomResult<Built> {
    if model.kind_of(profile)? == ShapeType::Face {
        return sweep(model, profile);
    }
    let faces = profile_faces(model, profile)?;
    if let [face] = faces.as_slice() {
        let mut built = sweep(model, face)?;
        built.history.generate(profile, built.shape.clone());
        return Ok(built);
    }
    for face in &faces {
        crate::build::trimmed_or_fitted_where_bare(model, face, tol)?;
    }
    let plane = one_plane(model, &faces, tol)?;
    if let Some(axis) = axis {
        beside_axis(model, &faces, plane, axis, tol)?;
    }
    apart(model, &faces, tol)?;

    // Each face's solid and its history so far.
    let mut solids: Vec<Shape> = Vec::with_capacity(faces.len());
    let mut histories: Vec<History> = Vec::with_capacity(faces.len());
    let mut links: Vec<(usize, usize)> = Vec::new();
    for (region, face) in faces.iter().enumerate() {
        let built = sweep(model, face)?;
        let mut solid = built.shape;
        let mut history = built.history;
        let mut reshape = Reshape::new();
        let mut glued = false;
        for edge in explore(model, face, Filter::OfType(ShapeType::Edge))? {
            for earlier in 0..region {
                let shares = explore(model, &faces[earlier], Filter::OfType(ShapeType::Edge))?
                    .iter()
                    .any(|e| e.is_same(&edge));
                if !shares {
                    continue;
                }
                let theirs =
                    walls_in(model, &solids[earlier], histories[earlier].generated(&edge))?;
                let mine = walls_in(model, &solid, history.generated(&edge))?;
                if mine.is_empty() || mine.len() != theirs.len() {
                    ogeom_bail!(
                        Construction,
                        "two faces of the profile sweep their shared edge into walls that do \
                         not coincide ({} faces against {}), so the solids cannot share them",
                        mine.len(),
                        theirs.len()
                    );
                }
                for wall in &mine {
                    let mut matched = false;
                    for other in &theirs {
                        if take_wall(model, &mut reshape, wall, other, tol)? {
                            matched = true;
                            break;
                        }
                    }
                    if !matched {
                        ogeom_bail!(
                            Construction,
                            "two faces of the profile sweep their shared edge into walls that \
                             do not coincide, so the solids cannot share them"
                        );
                    }
                }
                links.push((earlier, region));
                glued = true;
            }
        }
        if glued {
            let reshaped = reshape.apply(model, &solid)?;
            history = history.then(&reshaped.history);
            solid = reshaped.shape;
            // The edges taken carry curves on the earlier solid's faces;
            // this solid's faces along them gain theirs.
            for face in explore(model, &solid, Filter::OfType(ShapeType::Face))? {
                crate::build::trimmed_or_fitted_where_bare(model, &face, tol)?;
            }
        }
        solids.push(solid);
        histories.push(history);
    }
    // A shared edge's wall is reported by both faces' sweeps, once from
    // each side: one wall, listed once.
    let mut built = glue_groups(model, profile, solids, histories, &links)?;
    built.history = built.history.without_repeated_images();
    Ok(built)
}

/// The faces among `generated` that bound `solid`, as it holds them.
fn walls_in(model: &Model, solid: &Shape, generated: &[Shape]) -> OgeomResult<Vec<Shape>> {
    let mut walls = Vec::new();
    for face in explore(model, solid, Filter::OfType(ShapeType::Face))? {
        if generated.iter().any(|g| g.is_same(&face))
            && !walls.iter().any(|w: &Shape| w.is_same(&face))
        {
            walls.push(face);
        }
    }
    Ok(walls)
}

/// Stage `mine` (a wall of the later solid) to become `theirs` (the
/// earlier solid's wall on the same edge), reversed, with its edges and
/// vertices, where the two coincide: the same vertices, and each edge of
/// one running between the same ends through the same middle as an edge of
/// the other. Whether they did.
fn take_wall(
    model: &Model,
    reshape: &mut Reshape,
    mine: &Shape,
    theirs: &Shape,
    tol: Tolerances,
) -> OgeomResult<bool> {
    let near = tol.confusion() * 10.0;
    let my_edges = explore(model, mine, Filter::OfType(ShapeType::Edge))?;
    let their_edges = explore(model, theirs, Filter::OfType(ShapeType::Edge))?;
    if my_edges.len() != their_edges.len() {
        return Ok(false);
    }
    let mut edges: Vec<(Shape, Shape)> = Vec::with_capacity(my_edges.len());
    let mut vertices: Vec<(Shape, Shape)> = Vec::new();
    for edge in &my_edges {
        let (a, m, b) = edge_marks(model, edge, tol)?;
        let mut found = None;
        for other in &their_edges {
            let (c, n, d) = edge_marks(model, other, tol)?;
            if m.distance(n) > near {
                continue;
            }
            if a.0.distance(c.0) <= near && b.0.distance(d.0) <= near {
                found = Some((
                    other.clone(),
                    [(a.1.clone(), c.1.clone()), (b.1.clone(), d.1.clone())],
                ));
            } else if a.0.distance(d.0) <= near && b.0.distance(c.0) <= near {
                found = Some((
                    other.reversed(),
                    [(a.1.clone(), d.1.clone()), (b.1.clone(), c.1.clone())],
                ));
            }
            if found.is_some() {
                break;
            }
        }
        let Some((target, ends)) = found else {
            return Ok(false);
        };
        edges.push((edge.clone(), target));
        vertices.extend(ends);
    }
    let forward = |old: &Shape, new: Shape| {
        if old.orientation() == Orientation::Reversed {
            new.reversed()
        } else {
            new
        }
    };
    reshape.replace(mine, forward(mine, theirs.reversed()));
    for (old, new) in edges {
        if !old.is_same(&new) {
            reshape.replace(&old, forward(&old, new));
        }
    }
    for (old, new) in vertices {
        if !old.is_same(&new) {
            reshape.replace(&old, new);
        }
    }
    Ok(true)
}

/// An end of an edge: where it stands, and its vertex.
type End = (Point, Shape);

/// An edge's start, middle and end where it stands, in the sense the
/// occurrence runs, with the vertex at each end.
fn edge_marks(model: &Model, edge: &Shape, tol: Tolerances) -> OgeomResult<(End, Point, End)> {
    let Some((start, end)) = edge_vertices(model, edge)? else {
        ogeom_bail!(Construction, "an edge of a swept wall has no vertices");
    };
    let Some((curve, (lo, hi))) = placed_edge_curve(model, edge, tol)? else {
        ogeom_bail!(Construction, "an edge of a swept wall has no curve");
    };
    let middle = curve.point_at(f64::midpoint(lo, hi), tol)?;
    Ok((
        (vertex_point(model, &start)?, start),
        middle,
        (vertex_point(model, &end)?, end),
    ))
}

/// Where a vertex occurrence stands.
fn vertex_point(model: &Model, vertex: &Shape) -> OgeomResult<Point> {
    let Some(data) = model.node(vertex).and_then(|n| n.data().as_vertex()) else {
        ogeom_bail!(Dangling, "a vertex of the profile is not in this model");
    };
    Ok(vertex.transform(model.datums())?.apply(data.point))
}

/// A few points along an edge where it stands: its ends and three between.
fn edge_samples(model: &Model, edge: &Shape, tol: Tolerances) -> OgeomResult<Vec<Point>> {
    let Some((curve, (lo, hi))) = placed_edge_curve(model, edge, tol)? else {
        return Ok(Vec::new());
    };
    (0..=4)
        .map(|k| curve.point_at(lo + (hi - lo) * f64::from(k) / 4.0, tol))
        .collect()
}
