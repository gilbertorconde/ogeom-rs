//! Contract each strip across its width. Its two rails become one edge;
//! a connected set of transverse edges (including a vertex blend's entire
//! boundary) becomes one vertex. This leaves the order of every surviving
//! wire, including both occurrences of a seam, determined by the input.

mod clearance;

use super::{edge_ends, orient_like, placed_surface};
use ogeom_algo::{
    Built, History, baked_where_placed, make_edge_between, make_face_with_pcurves, on_own_nodes,
    placed_edge_curve, restore_containment, widened_to_hold,
};
use ogeom_core::{FastMap, FastSet, OgeomResult, Tolerance, Tolerances, ogeom_bail, ogeom_err};
use ogeom_geom::{CircleCurve, Curve, LineCurve, SurfaceGeometry};
use ogeom_intersect::{Meeting, exact_pcurve_over, surface_surface};
use ogeom_math::{Axis, Circle, Direction, Plane, Point};
use ogeom_topo::{
    Filter, Model, Orientation, Shape, ShapeType, TShapeId, VertexData, explore, explore_unique,
};

/// Remove selected constant rounds and chamfers, restoring sharp edges.
///
/// Pass the faces themselves, e.g. a complete chain from `find_rounds`,
/// including its corner balls. Straight bands join two planes. Circular
/// bands join a cylinder to a perpendicular plane. A straight band can
/// end on a third plane, meet a circular band tangentially or run into a
/// three-plane corner. The result retains the neighbours' own carriers.
///
/// Unlike [`super::remove_faces`], this never ranks possible sides by
/// length, picks a nearest branch, fits trims or tries another closure.
///
/// # Errors
///
/// Refuses by name if the selection does not give complete analytic bands,
/// a crease or corner is not unique, two sides or an end face cross too
/// near tangent for a bound on the corner's error to stay within the
/// confusion distance, or interference cannot be ruled out.
/// The clearance proof requires one shell bounded by supporting planes and
/// mutually separated parallel cylindrical walls with circular rims.
pub fn remove_blends(
    model: &mut Model,
    solid: &Shape,
    faces: &[Shape],
    tol: Tolerances,
) -> OgeomResult<Built> {
    if faces.is_empty() {
        ogeom_bail!(Construction, "no round or chamfer faces named for removal");
    }
    if model.kind_of(solid)? != ShapeType::Solid || model.children_of(solid)?.len() != 1 {
        ogeom_bail!(
            Construction,
            "blend removal requires one solid with one shell"
        );
    }
    let all = explore_unique(model, solid, ShapeType::Face)?;
    if faces.iter().any(|f| !all.iter().any(|s| s.is_same(f))) {
        ogeom_bail!(Construction, "a selected face is not a face of this solid");
    }
    on_own_nodes(model, solid, faces, |model, solid, faces| {
        // A prism can use the same node at both ends. Only key by node
        // after resolving such occurrences and the geometry's own placement.
        let baked = baked_where_placed(model, solid, tol)?;
        let selected = faces
            .iter()
            .flat_map(|f| baked.history.trace(f).iter().map(Shape::node))
            .collect();
        let built = contract(model, &baked.shape, &selected, tol)?;
        Ok(Built::new(built.shape, baked.history.then(&built.history)))
    })
}

struct Face {
    shape: Shape,
    surface: SurfaceGeometry,
}

struct Rail {
    edge: Shape,
    side: usize,
}

struct Band {
    rails: [Rail; 2],
    crease: Curve,
}

#[derive(Default)]
struct End {
    across: Vec<Shape>,
    sides: Vec<usize>,
    bands: Vec<usize>,
}

type Images = FastMap<TShapeId, Shape>;

fn contract(
    model: &mut Model,
    solid: &Shape,
    selected: &FastSet<TShapeId>,
    tol: Tolerances,
) -> OgeomResult<Built> {
    let mut kept = Vec::new();
    let mut removed = Vec::new();
    let mut supports = FastMap::default();
    let mut history = History::new();
    for shape in explore_unique(model, solid, ShapeType::Face)? {
        let mut surface = placed_surface(model, &shape, tol)?;
        while let SurfaceGeometry::Trimmed(t) = surface {
            surface = t.basis().clone();
        }
        if selected.contains(&shape.node()) {
            history.delete(&shape);
            removed.push(Face { shape, surface });
        } else {
            for edge in explore(model, &shape, Filter::OfType(ShapeType::Edge))? {
                supports.insert(edge.node(), kept.len());
            }
            kept.push(Face { shape, surface });
        }
    }
    let mut bands = Vec::new();
    let mut ends: FastMap<TShapeId, End> = FastMap::default();
    let mut taken = FastSet::default();
    for face in &removed {
        let mut rails = Vec::new();
        let mut neighbours = Vec::new();
        let boundary = explore_unique(model, &face.shape, ShapeType::Edge)?;
        let bevel = if matches!(face.surface, SurfaceGeometry::Plane(_)) {
            Some(bevel_rails(model, &boundary, &supports, &kept, tol)?)
        } else {
            None
        };
        for edge in boundary {
            taken.insert(edge.node());
            let (a, b) = edge_ends(model, &edge)?;
            if let Some(&side) = supports.get(&edge.node()) {
                neighbours.push(side);
                for v in [&a, &b] {
                    ends.entry(v.node()).or_default().sides.push(side);
                }
                let along = match bevel {
                    Some(pair) => pair.contains(&edge.node()),
                    None => is_rail(model, &edge, &face.surface, tol)?,
                };
                if along {
                    for v in [&a, &b] {
                        ends.entry(v.node()).or_default().bands.push(bands.len());
                    }
                    rails.push(Rail { edge, side });
                    continue;
                }
            }
            ends.entry(a.node()).or_default().across.push(b.clone());
            ends.entry(b.node()).or_default().across.push(a);
            history.delete(&edge);
        }
        if neighbours.is_empty() && matches!(face.surface, SurfaceGeometry::Sphere(_)) {
            continue;
        }
        let Ok(rails) = <[Rail; 2]>::try_from(rails) else {
            // A picked bore or a half-round between parallel walls has
            // two neighbours but no sharp edge. Report the actual obstacle.
            if let [a, b] = neighbours[..] {
                intersection(&kept[a], &kept[b], tol)?;
            }
            ogeom_bail!(Construction, "a blend needs exactly two distinct rails");
        };
        bands.push(recover(model, rails, &kept, tol)?);
    }
    if bands.is_empty() {
        ogeom_bail!(Construction, "no band connects the surviving faces");
    }
    let vertices = corners(model, &ends, &bands, &kept, &mut history, tol)?;
    let mut edges = Images::default();
    for band in &bands {
        restore_edge(model, band, &vertices, &mut edges, &mut history, tol)?;
    }
    for edge in explore_unique(model, solid, ShapeType::Edge)? {
        if taken.contains(&edge.node()) {
            continue;
        }
        let (a, b) = edge_ends(model, &edge.oriented(Orientation::Forward))?;
        if vertices.contains_key(&a.node()) || vertices.contains_key(&b.node()) {
            let (Curve::Line(line), _) = geometry(model, &edge, tol)? else {
                ogeom_bail!(
                    Construction,
                    "a corner would change another face's curved edge"
                );
            };
            let va = vertices.get(&a.node()).unwrap_or(&a);
            let vb = vertices.get(&b.node()).unwrap_or(&b);
            let extended = segment(model, line.axis(), va, vb, tol)?;
            model.widen(&extended, tolerance(model, &edge)?)?;
            history.modify(&edge, extended.clone());
            edges.insert(edge.node(), extended);
        }
    }
    let mut faces = Vec::with_capacity(kept.len());
    for face in kept {
        let new = rebuild(model, &face, &taken, &edges, tol)?;
        if !new.is_same(&face.shape) {
            history.modify(&face.shape, new.clone());
        }
        faces.push(new);
    }
    let shell = model.add_shell(&faces)?;
    clearance::certify(model, &shell, tol)?;
    let result = model.add_solid(&[shell])?;
    restore_containment(model, &result)?;
    history.modify(solid, result.clone());
    Ok(Built::new(result, history))
}

fn geometry(model: &Model, edge: &Shape, tol: Tolerances) -> OgeomResult<(Curve, (f64, f64))> {
    placed_edge_curve(model, edge, tol)?
        .ok_or_else(|| ogeom_err!(Construction, "a blend boundary has no space curve"))
}

fn point(model: &Model, vertex: &Shape) -> OgeomResult<Point> {
    let p = model
        .node(vertex)
        .and_then(|n| n.data().as_vertex())
        .map(|v| v.point)
        .ok_or_else(|| ogeom_err!(Construction, "a blend corner has no vertex point"))?;
    Ok(vertex.transform(model.datums())?.apply(p))
}

fn tolerance(model: &Model, shape: &Shape) -> OgeomResult<Tolerance> {
    model
        .tolerance_of(shape)?
        .ok_or_else(|| ogeom_err!(Construction, "a blend boundary has no tolerance"))
}

// On a bevel both rails follow the side planes' common line. A slanted
// stop also meets the bevel obliquely, but its edge runs across the band.
fn bevel_rails(
    model: &Model,
    boundary: &[Shape],
    supports: &FastMap<TShapeId, usize>,
    kept: &[Face],
    tol: Tolerances,
) -> OgeomResult<[TShapeId; 2]> {
    let mut lines = smallvec::SmallVec::<[_; 4]>::new();
    for edge in boundary {
        if let Some(&side) = supports.get(&edge.node())
            && let (Curve::Line(l), _) = geometry(model, edge, tol)?
        {
            lines.push((edge.node(), l.axis().direction, &kept[side].surface));
        }
    }
    let mut pair = None;
    for (i, &(id, direction, side)) in lines.iter().enumerate() {
        for &(other, along, neighbour) in &lines[..i] {
            if !direction.is_parallel(along, tol) {
                continue;
            }
            if let (SurfaceGeometry::Plane(a), SurfaceGeometry::Plane(b)) = (side, neighbour)
                && a.plane().normal().is_parallel(b.plane().normal(), tol)
            {
                continue;
            }
            if pair.replace([id, other]).is_some() {
                ogeom_bail!(
                    Construction,
                    "a bevel has more than one candidate rail pair"
                );
            }
        }
    }
    pair.ok_or_else(|| {
        ogeom_err!(
            Construction,
            "a bevel has no pair of parallel rails on intersecting sides"
        )
    })
}

fn is_rail(
    model: &Model,
    edge: &Shape,
    strip: &SurfaceGeometry,
    tol: Tolerances,
) -> OgeomResult<bool> {
    use SurfaceGeometry as S;
    let (curve, _) = geometry(model, edge, tol)?;
    Ok(match (strip, curve) {
        (S::Cylinder(c), Curve::Line(l)) => l
            .axis()
            .direction
            .is_parallel(c.cylinder().axis().direction, tol),
        (S::Cone(c), Curve::Circle(r)) => r
            .circle()
            .frame()
            .z()
            .is_parallel(c.cone().axis().direction, tol),
        (S::Torus(t), Curve::Circle(r)) => r
            .circle()
            .frame()
            .z()
            .is_parallel(t.torus().axis().direction, tol),
        _ => false,
    })
}

fn intersection(a: &Face, b: &Face, tol: Tolerances) -> OgeomResult<Curve> {
    match surface_surface(&a.surface, &b.surface, tol)? {
        Meeting::Along(mut curves) if curves.len() == 1 => Ok(curves.remove(0)),
        Meeting::Along(_) => ogeom_bail!(
            Construction,
            "the neighbours' extensions give more than one candidate edge"
        ),
        Meeting::Same => ogeom_bail!(Construction, "{PARALLEL}"),
        _ => ogeom_bail!(
            Construction,
            "the neighbours' extensions do not meet in an edge"
        ),
    }
}

fn recover(
    model: &Model,
    mut rails: [Rail; 2],
    kept: &[Face],
    tol: Tolerances,
) -> OgeomResult<Band> {
    // For a circular crease take the wall's rail first. Its exact angular
    // interval (not the shorter arc between two points) survives unchanged.
    if matches!(kept[rails[1].side].surface, SurfaceGeometry::Cylinder(_)) {
        rails.swap(0, 1);
    }
    let a = &kept[rails[0].side];
    let b = &kept[rails[1].side];
    if let (SurfaceGeometry::Plane(p), SurfaceGeometry::Plane(q)) = (&a.surface, &b.surface) {
        let (start, _) = edge_ends(model, &rails[0].edge)?;
        let crease = meet(p.plane(), q.plane(), point(model, &start)?, tol)?;
        crease.certain_at(crease.axis.location, tol)?;
        // The computed direction is within 8 epsilon over the sine of the
        // stored planes' common line.
        let slack = tol.angular() + 8.0 * f64::EPSILON / crease.sine;
        for rail in &rails {
            let (Curve::Line(l), _) = geometry(model, &rail.edge, tol)? else {
                ogeom_bail!(Construction, "a straight blend needs straight rails");
            };
            let turn = l.axis().direction.angle(crease.axis.direction);
            if turn.min(core::f64::consts::PI - turn) > slack {
                ogeom_bail!(
                    Construction,
                    "a blend rail is not parallel to the sharp edge"
                );
            }
        }
        let crease = Curve::Line(LineCurve::new(crease.axis));
        return Ok(Band { rails, crease });
    }
    // A cylinder's rim meets a plane square to its axis: the sides cross at
    // a right angle, and the circle is as well placed as the sides are.
    let crease = match (intersection(a, b, tol)?, &a.surface, &b.surface) {
        (Curve::Circle(r), SurfaceGeometry::Cylinder(c), SurfaceGeometry::Plane(p)) => {
            let axis = c.cylinder().axis();
            if !p.plane().normal().is_parallel(axis.direction, tol) {
                ogeom_bail!(
                    Construction,
                    "an oblique cylinder rim has no circular crease"
                );
            }
            let (Curve::Circle(wall), _) = geometry(model, &rails[0].edge, tol)? else {
                ogeom_bail!(Construction, "a cylinder rim needs a circular wall rail");
            };
            let frame = wall
                .forward(tol)?
                .circle()
                .frame()
                .with_origin(r.circle().centre());
            Curve::Circle(CircleCurve::new(Circle::new(
                frame,
                r.circle().radius(),
                tol,
            )?))
        }
        _ => ogeom_bail!(
            Construction,
            "a blend needs two planes or a cylinder and a perpendicular plane"
        ),
    };
    Ok(Band { rails, crease })
}

// Connected components of the transverse edges, not spatial clustering:
// a very short band must still have two distinct ends.
fn corners(
    model: &mut Model,
    ends: &FastMap<TShapeId, End>,
    bands: &[Band],
    kept: &[Face],
    history: &mut History,
    tol: Tolerances,
) -> OgeomResult<Images> {
    let mut vertices = Images::default();
    for band in bands {
        let (a, b) = edge_ends(model, &band.rails[0].edge)?;
        for seed in [a, b] {
            if vertices.contains_key(&seed.node()) {
                continue;
            }
            let mut group = vec![seed];
            let mut sides = Vec::new();
            let mut meeting = Vec::new();
            let mut i = 0;
            while i < group.len() {
                let end = &ends[&group[i].node()];
                for v in &end.across {
                    if !group.iter().any(|w| w.is_same(v)) {
                        group.push(v.clone());
                    }
                }
                sides.extend_from_slice(&end.sides);
                meeting.extend_from_slice(&end.bands);
                i += 1;
            }
            sides.sort_unstable();
            sides.dedup();
            meeting.sort_unstable();
            meeting.dedup();
            let p = junction(model, &group, &sides, &meeting, bands, kept, tol)?;
            let mut data = VertexData::new_in(p, tol);
            for v in &group {
                data.tolerance = data.tolerance.widen(tolerance(model, v)?);
            }
            let corner = model.add_vertex(data);
            for v in group {
                history.modify(&v, corner.clone());
                vertices.insert(v.node(), corner.clone());
            }
        }
    }
    if vertices.len() != ends.len() {
        ogeom_bail!(
            Construction,
            "a selected corner does not end a recovered edge"
        );
    }
    Ok(vertices)
}

fn junction(
    model: &Model,
    group: &[Shape],
    sides: &[usize],
    meeting: &[usize],
    bands: &[Band],
    kept: &[Face],
    tol: Tolerances,
) -> OgeomResult<Point> {
    if sides.len() > 3 || meeting.len() > 3 {
        ogeom_bail!(
            Construction,
            "recovering this corner would change other faces"
        );
    }
    let mut circular = None;
    // The wall's generator is a transversal even when the two creases
    // are tangent. It also fixes the cut of a full circle at the seam.
    for &i in meeting {
        let band = &bands[i];
        if let Curve::Circle(c) = &band.crease {
            let (a, b) = edge_ends(model, &band.rails[0].edge)?;
            let Some(v) = [a, b]
                .into_iter()
                .find(|end| group.iter().any(|v| v.is_same(end)))
            else {
                ogeom_bail!(
                    Construction,
                    "a circular junction has no wall rail endpoint"
                );
            };
            let r = c.circle();
            let axis = Axis::new(r.centre(), r.frame().z());
            let p = point(model, &v)?;
            let candidate = r.centre() + (p - axis.project(p));
            if circular.is_some_and(|q| !candidate.is_equal(q, tol)) {
                ogeom_bail!(Construction, "wall rails disagree on the recovered corner");
            }
            circular = Some(candidate);
        }
    }
    let p = match circular {
        Some(p) => p,
        None => straight_junction(model, group, sides, meeting, bands, kept, tol)?,
    };
    // One transversal fixes the candidate. Every incident carrier must
    // agree at confusion, irrespective of the input vertices' wider slop.
    for &i in meeting {
        let on_crease = match &bands[i].crease {
            Curve::Line(l) => l.axis().contains(p, tol),
            Curve::Circle(c) => c.circle().contains(p, tol),
            _ => false,
        };
        if !on_crease {
            ogeom_bail!(Construction, "the corner lies off a recovered crease");
        }
        if matches!(bands[i].crease, Curve::Line(_)) {
            meet_at(model, &bands[i], group, kept, tol)?.certain_at(p, tol)?;
        }
    }
    for &i in sides {
        match &kept[i].surface {
            SurfaceGeometry::Plane(s) if !s.plane().contains(p, tol) => {
                ogeom_bail!(Construction, "the corner lies off a side plane");
            }
            SurfaceGeometry::Cylinder(s) if !s.cylinder().contains(p, tol) => {
                ogeom_bail!(Construction, "the corner lies off a cylindrical wall");
            }
            _ => {}
        }
    }
    Ok(p)
}

fn straight_junction(
    model: &Model,
    group: &[Shape],
    sides: &[usize],
    meeting: &[usize],
    bands: &[Band],
    kept: &[Face],
    tol: Tolerances,
) -> OgeomResult<Point> {
    let band = &bands[meeting[0]];
    let crease = meet_at(model, band, group, kept, tol)?;
    let axis = crease.axis;
    if let Some(&third) = sides
        .iter()
        .find(|&&s| band.rails.iter().all(|r| r.side != s))
    {
        let SurfaceGeometry::Plane(stop) = &kept[third].surface else {
            ogeom_bail!(Construction, "a straight blend needs a planar end face");
        };
        let plane = stop.plane();
        let cosine = plane.normal().dot(axis.direction);
        let slope = cosine.abs();
        if slope == 0.0 {
            ogeom_bail!(Construction, "{STOP_TANGENT}");
        }
        let p = axis.point_at(-plane.signed_distance_to(axis.location) / cosine);
        // The crease's own error moves the corner along it by its cotangent
        // to the end face; the end face's moves it by the cosecant.
        let error = crease.error_at(p) * (1.0 + 1.0 / slope)
            + (stored(&plane, p) + 8.0 * f64::EPSILON * axis.location.distance(plane.origin()))
                / slope
            + 4.0 * f64::EPSILON * p.distance(Point::ORIGIN);
        if error.is_nan() || error > tol.confusion() {
            ogeom_bail!(Construction, "{STOP_TANGENT}");
        }
        return Ok(p);
    }
    // A split straight strip has no third plane. The entire section must
    // stand at one station along the common generator.
    let p = axis.project(point(model, &group[0])?);
    if meeting.len() == 2
        && group
            .iter()
            .all(|v| point(model, v).is_ok_and(|q| axis.project(q).is_equal(p, tol)))
    {
        crease.certain_at(p, tol)?;
        return Ok(p);
    }
    ogeom_bail!(Construction, "the recovered edge has no unique end face")
}

const PARALLEL: &str = "the sides are too nearly parallel to meet in one edge";
const TANGENT: &str = "the sides meet too near tangent to fix the sharp edge";
const STOP_TANGENT: &str = "the end face meets the sharp edge too near tangent to fix the corner";

/// Where two side planes cross, solved beside a rail end.
struct Meet {
    axis: Axis,
    near: Point,
    sine: f64,
    planes: [Plane; 2],
}

/// Both planes' offsets are taken at `near`, a rail end beside the crease,
/// so they and their rounding are small whatever the distance from the
/// world origin. In the planes' bisector and difference directions the
/// system is diagonal: the only division by a small number is the one the
/// crossing angle itself sets, and it is bounded in [`Meet::error_at`].
fn meet(a: Plane, b: Plane, near: Point, tol: Tolerances) -> OgeomResult<Meet> {
    if a.normal().is_parallel(b.normal(), tol) {
        ogeom_bail!(Construction, "{PARALLEL}");
    }
    let (na, nb) = (a.normal().vector(), b.normal().vector());
    let (sum, difference) = (na + nb, na - nb);
    let (da, db) = (a.signed_distance_to(near), b.signed_distance_to(near));
    let foot = near
        - sum * ((da + db) / sum.square_magnitude())
        - difference * ((da - db) / difference.square_magnitude());
    let across = na.cross(nb);
    let sine = across.magnitude();
    let mut meet = Meet {
        axis: Axis::new(foot, Direction::Z),
        near,
        sine,
        planes: [a, b],
    };
    // Refuse before normalizing: a cross product too short to normalize at
    // the confusion distance is far too short for a corner to be placed.
    meet.certain_at(foot, tol)?;
    meet.axis.direction = Direction::new(across / sine, tol)?;
    Ok(meet)
}

/// How far a stored plane can stand at `p` from the plane its stored
/// values round: half an ulp of each origin coordinate, plus two ulps of
/// its unit normal turned over the distance from its origin.
fn stored(plane: &Plane, p: Point) -> f64 {
    let o = plane.origin();
    f64::EPSILON * (0.5 * o.distance(Point::ORIGIN) + 2.0 * o.distance(p))
}

impl Meet {
    /// A bound on the distance from `p`, a point of [`Meet::axis`], to
    /// where the planes cross: each plane's stored rounding and the
    /// offsets' and direction's rounding, divided by the sine of the angle
    /// between them, then the rounding of `p` itself.
    fn error_at(&self, p: Point) -> f64 {
        let mut moved = 8.0 * f64::EPSILON * self.near.distance(p);
        for plane in &self.planes {
            moved += stored(plane, p) + 8.0 * f64::EPSILON * self.near.distance(plane.origin());
        }
        moved / self.sine + 4.0 * f64::EPSILON * p.distance(Point::ORIGIN)
    }

    fn certain_at(&self, p: Point, tol: Tolerances) -> OgeomResult<()> {
        let error = self.error_at(p);
        if error.is_nan() || error > tol.confusion() {
            ogeom_bail!(Construction, "{TANGENT}");
        }
        Ok(())
    }
}

/// A straight band's crease, solved beside its own rail end at this corner.
fn meet_at(
    model: &Model,
    band: &Band,
    group: &[Shape],
    kept: &[Face],
    tol: Tolerances,
) -> OgeomResult<Meet> {
    let [a, b] = &band.rails;
    let (SurfaceGeometry::Plane(p), SurfaceGeometry::Plane(q)) =
        (&kept[a.side].surface, &kept[b.side].surface)
    else {
        ogeom_bail!(Construction, "a corner has no straight crease");
    };
    let mut near = group[0].clone();
    for rail in &band.rails {
        let (start, end) = edge_ends(model, &rail.edge)?;
        if let Some(v) = [start, end]
            .into_iter()
            .find(|end| group.iter().any(|v| v.is_same(end)))
        {
            near = v;
            break;
        }
    }
    meet(p.plane(), q.plane(), point(model, &near)?, tol)
}

fn segment(
    model: &mut Model,
    axis: Axis,
    a: &Shape,
    b: &Shape,
    tol: Tolerances,
) -> OgeomResult<Shape> {
    let first = axis.parameter_of(point(model, a)?);
    let last = axis.parameter_of(point(model, b)?);
    if last <= first + tol.confusion() {
        ogeom_bail!(
            Construction,
            "extending to the corner would invert or erase another edge"
        );
    }
    let line = LineCurve::over(axis, first, last)?;
    Ok(make_edge_between(model, line.into(), (first, last), a, b, tol)?.shape)
}

fn restore_edge(
    model: &mut Model,
    band: &Band,
    vertices: &Images,
    edges: &mut Images,
    history: &mut History,
    tol: Tolerances,
) -> OgeomResult<()> {
    let [first, second] = &band.rails;
    let (start, end) = edge_ends(model, &first.edge.oriented(Orientation::Forward))?;
    let (a, b) = (&vertices[&start.node()], &vertices[&end.node()]);
    let edge = match &band.crease {
        Curve::Line(l) => {
            let mut along = l.axis().direction;
            if l.axis().parameter_of(point(model, &start)?)
                > l.axis().parameter_of(point(model, &end)?)
            {
                along = -along;
            }
            // Through both corners, each within its bound of where the sides
            // cross, rather than along a line solved beside only one of them.
            let (from, to) = (point(model, a)?, point(model, b)?);
            if (to - from).dot(along.vector()) <= tol.confusion() {
                ogeom_bail!(
                    Construction,
                    "extending to the corner would invert or erase another edge"
                );
            }
            segment(
                model,
                Axis::new(from, Direction::new(to - from, tol)?),
                a,
                b,
                tol,
            )?
        }
        Curve::Circle(_) => {
            let (_, range) = geometry(model, &first.edge, tol)?;
            make_edge_between(model, band.crease.clone(), range, a, b, tol)?.shape
        }
        _ => ogeom_bail!(Construction, "unsupported sharp edge"),
    };
    let bound = tolerance(model, &first.edge)?.widen(tolerance(model, &second.edge)?);
    model.widen(&edge, bound)?;
    // The two rails run opposite ways in the strip. This also settles
    // the sense of a closed circle whose endpoints cannot distinguish it.
    let other = if first.edge.orientation() == second.edge.orientation() {
        edge.reversed()
    } else {
        edge.clone()
    };
    let (u, v) = edge_ends(model, &second.edge.oriented(Orientation::Forward))?;
    let (s, t) = edge_ends(model, &other)?;
    if !s.is_same(&vertices[&u.node()]) || !t.is_same(&vertices[&v.node()]) {
        ogeom_bail!(Construction, "the rails do not bound the same sharp edge");
    }
    for (rail, sharp) in [(first, edge), (second, other)] {
        history.modify(&rail.edge, sharp.clone());
        edges.insert(rail.edge.node(), sharp);
    }
    Ok(())
}

fn rebuild(
    model: &mut Model,
    face: &Face,
    taken: &FastSet<TShapeId>,
    edges: &Images,
    tol: Tolerances,
) -> OgeomResult<Shape> {
    let mut wires = Vec::new();
    let mut affected = false;
    let mut changed = false;
    let mut bounds = Vec::new();
    for wire in model.ordered_children_of(&face.shape.oriented(Orientation::Forward))? {
        let mut ring = Vec::new();
        for edge in model.ordered_children_of(&wire)? {
            affected |= taken.contains(&edge.node());
            if let Some(image) = edges.get(&edge.node()) {
                changed = true;
                let (a, b) = edge_ends(model, image)?;
                bounds.extend([point(model, &a)?, point(model, &b)?]);
                if matches!(face.surface, SurfaceGeometry::Plane(_))
                    && let (Curve::Circle(c), _) = geometry(model, image, tol)?
                {
                    // Enclose the whole circle, including extrema between
                    // its ends. These are bounds, not probes of the trim.
                    let r = c.circle();
                    for axis in [r.frame().x(), r.frame().y()] {
                        let d = axis.vector() * (2.0 * r.radius());
                        bounds.extend([r.centre() + d, r.centre() - d]);
                    }
                }
                ring.push(orient_like(&edge, image.clone()));
            } else if !taken.contains(&edge.node()) {
                ring.push(edge);
            }
        }
        if ring.is_empty() {
            ogeom_bail!(
                Construction,
                "removing the blend would erase another face boundary"
            );
        }
        wires.push(ring);
    }
    if !affected {
        if changed {
            ogeom_bail!(
                Construction,
                "extending the blend would change another face"
            );
        }
        return Ok(face.shape.clone());
    }
    if !matches!(
        face.surface,
        SurfaceGeometry::Plane(_) | SurfaceGeometry::Cylinder(_)
    ) {
        ogeom_bail!(
            Construction,
            "the blend has a non-planar, non-cylindrical neighbour"
        );
    }
    let surface = widened_to_hold(&face.surface, &bounds, tol)?;
    for edge in wires.iter().flatten() {
        let (curve, range) = geometry(model, edge, tol)?;
        if exact_pcurve_over(&curve, range, &surface, tol).is_none() {
            ogeom_bail!(
                Construction,
                "a recovered edge has no exact trim on its neighbour"
            );
        }
    }
    let built = make_face_with_pcurves(model, surface, &wires, tol)?;
    model.widen(&built.shape, tolerance(model, &face.shape)?)?;
    Ok(orient_like(&face.shape, built.shape))
}

#[cfg(test)]
mod tests;
