//! Vertex setback requests and the point opening beside an edge left sharp.

use ogeom_algo::Built;
use ogeom_core::{FastMap, OgeomResult, Tolerances, ogeom_bail};
use ogeom_geom::{Curve3d as _, Reversible as _, SurfaceGeometry};
use ogeom_math::{Point, Vector};
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

use super::classify::faces_round;
use super::setbacks::{FaceTrim, SetbackCorner, SetbackEnd};
use super::vertex_read::CornerFrame;

/// Refuse foreign faces intersecting the setback region before P2 trims
/// its hosts. This reads geometry only: no preview boolean may mutate the
/// input or appear in an otherwise sheet-built feature's history.
pub(crate) fn guard(
    model: &Model,
    solid: &Shape,
    vertex: &Shape,
    frame: &CornerFrame,
    setback: &[f64],
    tol: Tolerances,
) -> OgeomResult<()> {
    let mut walls: Vec<_> = frame.m.iter().map(|m| (*m, frame.corner)).collect();
    walls.extend(
        frame
            .d
            .iter()
            .zip(setback)
            .map(|(d, s)| (-d.vector(), frame.corner + d.vector() * *s)),
    );
    let extent = setback.iter().copied().fold(1.0, f64::max) * 2.0;
    let cell = Cell {
        corner: frame.corner,
        planes: &frame.m,
        walls: &walls,
        extent,
        named: "the setback corner's cell",
        ball: None,
    };
    guard_cell_walls(model, solid, vertex, &cell, &|_| false, tol)
}

/// A convex cell a corner's tool cuts from a solid: `walls`, each an
/// inward normal and a point, the half spaces it is the common part of.
pub(crate) struct Cell<'a> {
    /// The corner's vertex.
    pub(crate) corner: Point,
    /// The inward normals of the corner's own planes through `corner`: a
    /// planar face on one of them is the corner's, not foreign.
    pub(crate) planes: &'a [Vector],
    pub(crate) walls: &'a [(Vector, Point)],
    /// Half the side of a square about each wall's point holding the
    /// cell's section by that wall.
    pub(crate) extent: f64,
    /// What the refusal calls the cell.
    pub(crate) named: &'static str,
    /// The ball's centre and radius where the cell is taken from the solid
    /// by one boolean cut of the cell less that ball, so that a face round
    /// material the solid lacks may reach in ([`around_a_pocket`]).
    pub(crate) ball: Option<(Point, f64)>,
}

/// Refused by name where a face of `solid` that does not meet `vertex`,
/// lies on none of `cell`'s planes and is not one `own` names (the
/// corner's own bands) may reach inside `cell`. A planar face is read from
/// its own vertices, edges and trim: a vertex of it inside, an edge
/// crossing a wall inside, or the cell's section by its plane inside its
/// trim. A curved face can reach in through its interior alone, its whole
/// boundary outside, so it is refused unless it is proved clear of the
/// cell: its guaranteed bound ([`ogeom_algo::shape_bounds`]) wholly past
/// one wall or, where the walls close the cell, apart from the box holding
/// the cell's corners; or a cylinder, cone, sphere or torus standing clear
/// of the corners in closed form ([`turned_clear`]). Where the cell is cut
/// whole by one boolean ([`Cell::ball`]), a face on a sphere with the
/// solid outside it, round a pocket or a void, is let through
/// ([`around_a_pocket`]). Geometry only, nothing built.
pub(crate) fn guard_cell_walls(
    model: &Model,
    solid: &Shape,
    vertex: &Shape,
    cell: &Cell<'_>,
    own: &dyn Fn(&Shape) -> bool,
    tol: Tolerances,
) -> OgeomResult<()> {
    let near = tol.confusion() * 100.0;
    let (walls, extent) = (cell.walls, cell.extent);
    let inside = |p: Point| walls.iter().all(|(n, at)| n.dot(p - *at) >= -near);
    let refused = || {
        ogeom_core::ogeom_err!(
            Construction,
            "another feature of the solid lies inside {}",
            cell.named
        )
    };
    for face in explore_unique(model, solid, ShapeType::Face)? {
        let vertices = explore_unique(model, &face, ShapeType::Vertex)?;
        if vertices.iter().any(|v| v.is_same(vertex)) || own(&face) {
            continue;
        }
        let planar = model
            .node(&face)
            .and_then(|n| n.data().as_face())
            .and_then(|d| model.geometry().surface(d.surface))
            .is_some_and(|s| matches!(s, SurfaceGeometry::Plane(_)));
        if !planar {
            // The bound holds the face's vertices and edges too.
            let bound = ogeom_algo::shape_bounds(model, &face, tol)?;
            if past_a_wall(&bound, cell, near) {
                continue;
            }
            let around = || -> OgeomResult<bool> {
                Ok(match cell.ball {
                    Some(ball) => around_a_pocket(model, &face, ball, cell.walls, near, tol)?,
                    None => false,
                })
            };
            let Some(corners) = cell_corners(cell, near) else {
                if around()? {
                    continue;
                }
                return Err(refused());
            };
            let hull: ogeom_math::Aabb = corners.iter().copied().collect();
            if hull.expanded(near).intersects(&bound.expanded(near))
                && !turned_clear(model, &face, &bound, &corners, near)?
                && !around()?
            {
                return Err(refused());
            }
            continue;
        }
        let (at, normal) = ogeom_algo::face_normal(model, &face, tol)?;
        if planar
            && cell.planes.iter().any(|m| {
                normal.cross(*m).magnitude() <= tol.angular() * 10.0
                    && m.dot(at - cell.corner).abs() <= near
            })
        {
            continue;
        }
        for v in vertices {
            if inside(crate::setback::point_of(model, &v)?) {
                return Err(refused());
            }
        }
        for edge in explore_unique(model, &face, ShapeType::Edge)? {
            let Some((curve, (lo, hi))) = ogeom_algo::placed_edge_curve(model, &edge, tol)? else {
                continue;
            };
            if matches!(curve, ogeom_geom::Curve::Line(_)) {
                let a = curve.point_at(lo, tol)?;
                let b = curve.point_at(hi, tol)?;
                let mut range = (0.0_f64, 1.0_f64);
                for (n, at) in walls {
                    let (da, db) = (n.dot(a - *at) + near, n.dot(b - *at) + near);
                    if da < 0.0 && db < 0.0 {
                        range = (1.0, 0.0);
                        break;
                    }
                    if da < 0.0 {
                        range.0 = range.0.max(da / (da - db));
                    }
                    if db < 0.0 {
                        range.1 = range.1.min(da / (da - db));
                    }
                }
                if range.0 <= range.1 {
                    return Err(refused());
                }
            } else {
                for (n, at) in walls {
                    let plane =
                        ogeom_math::Plane::through(*at, ogeom_math::Direction::new(*n, tol)?);
                    let surface = ogeom_geom::PlaneSurface::over(
                        plane,
                        (-extent, extent),
                        (-extent, extent),
                    )?
                    .into();
                    let hit = ogeom_intersect::intersect_curve_surface(
                        &curve,
                        &surface,
                        ogeom_intersect::CurveSurfaceOptions {
                            gap: near,
                            ..Default::default()
                        },
                        tol,
                    )?;
                    if hit
                        .crossings
                        .iter()
                        .any(|p| p.on_curve >= lo && p.on_curve <= hi && inside(p.point))
                    {
                        return Err(refused());
                    }
                }
            }
        }
        // A planar foreign face can cover the cell's section without any
        // of its own boundary entering it. Test the section's vertices
        // against the face's actual trim, including its holes.
        if planar {
            for i in 0..walls.len() {
                for j in i + 1..walls.len() {
                    let normals = [normal, walls[i].0, walls[j].0];
                    let offsets = [
                        normal.dot(at - cell.corner),
                        walls[i].0.dot(walls[i].1 - cell.corner),
                        walls[j].0.dot(walls[j].1 - cell.corner),
                    ];
                    let Some(p) =
                        super::vertex_geometry::solve3(&normals, offsets).map(|p| cell.corner + p)
                    else {
                        continue;
                    };
                    if inside(p)
                        && ogeom_algo::classify_on_face(
                            model,
                            &face,
                            p,
                            ogeom_mesh::Deflection::for_tolerances(tol),
                            tol,
                        )?
                        .is_inside_or_on()
                    {
                        return Err(refused());
                    }
                }
            }
        }
    }
    Ok(())
}

/// Whether `face`, a stretch of a cylinder, a cone, a sphere or a torus, is
/// proved clear of the hull of `corners` in closed form.
///
/// The surface lies within `reach` of its axis over the stretch of it the
/// face's guaranteed bound spans, or of its centre for a sphere. A torus
/// of radii `R` and `r` is read only at the heights along its axis that
/// both the face's bound and the hull span: a point of it at height `h`
/// from its centre stands `R + r cos v` from the axis with `|h| = r |sin
/// v|`, so within `R + sqrt(r^2 - d^2)` of it where every such height is
/// at least `d` from the centre's, and a face reaching no such height is
/// clear outright. Where some
/// direction square to the axis (any, from a centre) has every corner
/// farther along it than `reach`, a plane stands between the two: the hull
/// is on one side of it and the face on the other. Such a direction is
/// looked for towards the hull's corners, sides and faces; one found is a
/// proof however it was found. The face's boundary may stand off the
/// surface by its tolerances, which `reach` takes in.
fn turned_clear(
    model: &Model,
    face: &Shape,
    bound: &ogeom_math::Aabb,
    corners: &[Point],
    near: f64,
) -> OgeomResult<bool> {
    let Some(data) = model.node(face).and_then(|n| n.data().as_face()) else {
        return Ok(false);
    };
    let Some(mut surface) = model.geometry().surface(data.surface) else {
        return Ok(false);
    };
    while let SurfaceGeometry::Trimmed(t) = surface {
        surface = t.basis();
    }
    let placed = face.transform(model.datums())? * data.location.composed(model.datums())?;
    let size = placed.scale_factor().abs();
    // A torus's radii, its reach read once the heights are known.
    let mut tube = None;
    let (centre, axis, reach) = match surface {
        SurfaceGeometry::Sphere(s) => (s.sphere().centre(), None, s.sphere().radius() * size),
        SurfaceGeometry::Cylinder(c) => {
            let frame = c.cylinder().frame();
            let reach = c.cylinder().radius() * size;
            (frame.origin(), Some(frame.z()), reach)
        }
        SurfaceGeometry::Torus(t) => {
            let t = t.torus();
            let (major, minor) = (t.major_radius() * size, t.minor_radius().abs() * size);
            tube = Some((major, minor));
            (t.centre(), Some(t.frame().z()), major + minor)
        }
        SurfaceGeometry::Cone(c) => {
            let cone = c.cone();
            let frame = cone.frame();
            let (origin, along) = (
                placed.apply(frame.origin()),
                placed.apply_vector(frame.z().vector()),
            );
            // The radius is linear along the axis, so it is greatest in
            // size at an end of the stretch the bound spans.
            let reach = bound
                .corners()
                .into_iter()
                .map(|p| {
                    let height = (p - origin).dot(along) / along.dot(along);
                    cone.radius_at(height).abs() * size
                })
                .fold(0.0, f64::max);
            (frame.origin(), Some(frame.z()), reach)
        }
        _ => return Ok(false),
    };
    let mut slack = data.tolerance.get();
    for edge in explore_unique(model, face, ShapeType::Edge)? {
        if let Some(e) = model.node(&edge).and_then(|n| n.data().as_edge()) {
            slack = slack.max(e.tolerance.get());
        }
    }
    for vertex in explore_unique(model, face, ShapeType::Vertex)? {
        if let Some(v) = model.node(&vertex).and_then(|n| n.data().as_vertex()) {
            slack = slack.max(v.tolerance.get());
        }
    }
    let centre = placed.apply(centre);
    let axis = axis.map(|z| placed.apply_vector(z.vector()));
    let mut reach = reach;
    if let (Some((major, minor)), Some(z)) = (tube, axis) {
        // The heights, from the centre along the axis, of the points of
        // the surface within the slack of a point of the face in the hull.
        let length = z.magnitude();
        if !(length > 0.0 && length.is_finite()) {
            return Ok(false);
        }
        let up = z / length;
        let span = |points: &[Point]| {
            points
                .iter()
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), p| {
                    let h = (*p - centre).dot(up);
                    (lo.min(h), hi.max(h))
                })
        };
        let (hull_lo, hull_hi) = span(corners);
        let (face_lo, face_hi) = span(&bound.corners());
        let off = slack + near;
        let (lo, hi) = (hull_lo.max(face_lo) - off, hull_hi.min(face_hi) + off);
        if !(lo.is_finite() && hi.is_finite()) {
            return Ok(false);
        }
        if lo > hi {
            return Ok(true);
        }
        let least = if lo <= 0.0 && hi >= 0.0 {
            0.0
        } else {
            lo.abs().min(hi.abs())
        };
        reach = major + (minor * minor - least * least).max(0.0).sqrt();
    }
    let reach = reach + slack + near;
    if !reach.is_finite() {
        return Ok(false);
    }
    let square = |v: Vector| match axis {
        Some(z) => v - z * (v.dot(z) / z.dot(z)),
        None => v,
    };
    let from: Vec<Vector> = corners.iter().map(|p| square(*p - centre)).collect();
    let parts = |d: Vector| {
        let length = d.magnitude();
        length > reach && from.iter().all(|p| p.dot(d) > reach * length)
    };
    for (i, a) in from.iter().enumerate() {
        if parts(*a) {
            return Ok(true);
        }
        for (j, b) in from.iter().enumerate().skip(i + 1) {
            // The foot on the line through two corners.
            let side = *b - *a;
            let run = side.dot(side);
            if run > 0.0 && parts(*a - side * (a.dot(side) / run)) {
                return Ok(true);
            }
            if axis.is_some() {
                continue;
            }
            for c in &from[j + 1..] {
                // The foot on the plane through three.
                let normal = side.cross(*c - *a);
                let run = normal.dot(normal);
                if run > 0.0 && parts(normal * (a.dot(normal) / run)) {
                    return Ok(true);
                }
            }
        }
    }
    Ok(false)
}

/// Whether `face` lies on a sphere with the solid outside it, a face round
/// a pocket or a void bounding material the solid lacks, that crosses the
/// boundary of the corner's tool, `walls` less `ball` (the centre and
/// radius of the ball the cut leaves), transversally wherever it meets it.
///
/// A sphere's normal at every point is its radius from the centre, all
/// outward or all inward as its frame turns, so its sense read at any one
/// point, turned by the face's orientation, is the sense over the whole
/// face. A placement turns, scales or mirrors normal and radius alike and
/// keeps their product's sign.
///
/// This is what makes such a face harmless to a cell cut whole by one
/// boolean ([`Cell::ball`]): the tool lies inside the cell, the cell
/// inside the corner's own half spaces, and the cut takes from the solid
/// what lies in the tool. Inside a pocket there is nothing to take, so the
/// cut removes, wherever the solid has it, the material the plain
/// corner's cut removes and nothing else; what lies outside the tool stays
/// as it was. A cut that leaves a piece loose or a void gone still fails
/// the count of solids and shells taken after it.
///
/// Where the sphere touches the tool's boundary, the cut leaves the
/// solid's boundary meeting itself at that point, which is no manifold.
/// The tool's boundary is made of pieces of the walls' planes and of the
/// ball's sphere (its faces), of the circles where a wall's plane crosses
/// the ball's sphere and the lines where two walls' planes meet (its
/// edges), and of the points where three walls' planes meet or a line of
/// two crosses the ball's sphere (its vertices). The sphere of centre `c`
/// and radius `s` is the level set `|x - c| = s`, and it meets a smooth
/// piece other than transversally exactly where `s` is a critical value
/// of the distance to `c` on that piece; a vertex is met wherever its
/// distance is `s`. On the whole carriers those values are, in closed
/// form: a plane's distance to `c`; for the ball's sphere, centres
/// `delta` apart, `delta + r` and `|delta - r|`; for a circle of radius
/// `rho` about `q` in a plane `z` from `c`, `c`'s foot in the plane `a`
/// from `q`, `sqrt((a - rho)^2 + z^2)` and `sqrt((a + rho)^2 + z^2)`
/// (every point at once where `a` is zero); for a line, its distance to
/// `c`; for a point, its distance. A piece is part of its carrier, so its
/// critical values are among the carrier's, and a sphere whose radius
/// stands more than `near` from every one of them crosses every piece
/// transversally or misses it. The sphere is refused otherwise: within
/// `near` of touching any carrier. That refuses a little more than what
/// touches the tool itself, since a carrier runs past the tool's piece of
/// it, and a little more than the touching spheres by the margin `near`.
fn around_a_pocket(
    model: &Model,
    face: &Shape,
    (far, radius): (Point, f64),
    walls: &[(Vector, Point)],
    near: f64,
    tol: Tolerances,
) -> OgeomResult<bool> {
    use ogeom_geom::Surface as _;
    let Some(data) = model.node(face).and_then(|n| n.data().as_face()) else {
        return Ok(false);
    };
    let Some(mut surface) = model.geometry().surface(data.surface) else {
        return Ok(false);
    };
    while let SurfaceGeometry::Trimmed(t) = surface {
        surface = t.basis();
    }
    let SurfaceGeometry::Sphere(sphere) = surface else {
        return Ok(false);
    };
    let ((ua, ub), (va, vb)) = sphere.domain();
    let (u, v) = (f64::midpoint(ua, ub), f64::midpoint(va, vb));
    let radial = sphere.point_at(u, v, tol)? - sphere.sphere().centre();
    let outward = sphere.normal_at(u, v, tol)?.vector().dot(radial);
    let reversed = face.orientation() == ogeom_topo::Orientation::Reversed;
    // The sense is all or nothing; a reading this far from a whole radius
    // either way is no reading.
    let sure = 0.5 * radial.magnitude();
    let pocket = if reversed {
        outward > sure
    } else {
        outward < -sure
    };
    if !pocket {
        return Ok(false);
    }
    let placed = face.transform(model.datums())? * data.location.composed(model.datums())?;
    let centre = placed.apply(sphere.sphere().centre());
    let own = sphere.sphere().radius() * placed.scale_factor().abs();
    Ok(touched(centre, own, far, radius, walls) > near)
}

/// How near the sphere about `centre` of radius `own` stands to touching
/// the boundary of `walls` less the ball about `far` of radius `radius`:
/// the least gap between `own` and the distance's critical values on
/// every carrier of that boundary, as [`around_a_pocket`] reads them.
/// Zero where a wall's normal is not a direction.
fn touched(centre: Point, own: f64, far: Point, radius: f64, walls: &[(Vector, Point)]) -> f64 {
    // Each wall as a unit normal and its offset.
    let mut planes: Vec<(Vector, f64)> = Vec::with_capacity(walls.len());
    for (n, at) in walls {
        let length = n.magnitude();
        if !(length > 0.0 && length.is_finite()) {
            return 0.0;
        }
        let n = *n / length;
        planes.push((n, n.dot(at.to_vector())));
    }
    let mut gap = f64::INFINITY;
    let mut value = |v: f64| gap = gap.min((own - v).abs());
    // The ball's sphere.
    let delta = centre.distance(far);
    value(delta + radius);
    value((delta - radius).abs());
    // The points of a line through `p` along unit `u` on the ball's sphere.
    let crossings = |p: Point, u: Vector| -> Vec<Point> {
        let w = p - far;
        let b = w.dot(u);
        let disc = b * b - (w.dot(w) - radius * radius);
        if disc < 0.0 {
            return Vec::new();
        }
        let root = disc.sqrt();
        vec![p + u * (-b - root), p + u * (-b + root)]
    };
    for (i, &(n, off)) in planes.iter().enumerate() {
        // The wall's plane.
        let height = n.dot(centre.to_vector()) - off;
        value(height.abs());
        // Its circle on the ball's sphere.
        let h = n.dot(far.to_vector()) - off;
        if h.abs() <= radius {
            let rho = (radius * radius - h * h).max(0.0).sqrt();
            let foot = centre - n * height;
            let a = foot.distance(far - n * h);
            value((a - rho).hypot(height));
            value((a + rho).hypot(height));
        }
        for (j, &(m, moff)) in planes.iter().enumerate().skip(i + 1) {
            // The line two walls share, where they are not parallel.
            let u = n.cross(m);
            let length2 = u.dot(u);
            if length2 <= 1e-24 {
                continue;
            }
            let p = Point::from_vector((m.cross(u) * off + u.cross(n) * moff) / length2);
            let unit = u / length2.sqrt();
            let along = p + unit * (centre - p).dot(unit);
            value(centre.distance(along));
            for q in crossings(p, unit) {
                value(centre.distance(q));
            }
            for &(k, koff) in planes.iter().skip(j + 1) {
                // The point three walls share.
                let det = n.dot(m.cross(k));
                if det.abs() <= 1e-12 {
                    continue;
                }
                let q = (m.cross(k) * off + k.cross(n) * moff + n.cross(m) * koff) / det;
                value(centre.distance(Point::from_vector(q)));
            }
        }
    }
    gap
}

/// Whether every corner of `bound`, widened by `near`, lies more than
/// `near` past one wall of `cell`.
fn past_a_wall(bound: &ogeom_math::Aabb, cell: &Cell<'_>, near: f64) -> bool {
    let (Some(low), Some(high)) = (bound.low(), bound.high()) else {
        return true;
    };
    let finite = [low.x, low.y, low.z, high.x, high.y, high.z]
        .iter()
        .all(|c| c.is_finite());
    let corners = bound.expanded(near).corners();
    finite
        && cell.walls.iter().any(|(n, at)| {
            let reach = near * n.magnitude();
            corners.iter().all(|c| n.dot(*c - *at) < -reach)
        })
}

/// The corners of `cell`, whose hull it is where its walls close it; `None`
/// where they do not, or where a corner cannot be read.
fn cell_corners(cell: &Cell<'_>, near: f64) -> Option<Vec<Point>> {
    let walls = cell.walls;
    // The walls close the cell where no direction runs inside every one
    // of them: such a direction, were there one, would run along a line
    // two walls share, or every normal would lie in one plane. Read
    // loosely, so a cell nearly open counts as open.
    let parallel = |a: Vector, b: Vector| {
        a.cross(b).magnitude() <= f64::EPSILON.sqrt() * a.magnitude() * b.magnitude()
    };
    let mut rays = Vec::new();
    for i in 0..walls.len() {
        for j in i + 1..walls.len() {
            if !parallel(walls[i].0, walls[j].0) {
                let r = walls[i].0.cross(walls[j].0);
                rays.extend([r, -r]);
            }
        }
    }
    let open = rays.is_empty()
        || rays.iter().any(|r| {
            walls
                .iter()
                .all(|(n, _)| n.dot(*r) >= -1e-6 * n.magnitude() * r.magnitude())
        });
    if open {
        return None;
    }
    // A closed cell is the hull of its corners, each where three walls
    // meet inside the rest. Three walls no two of them parallel whose
    // meeting the solve cannot read may hide a corner: nothing is proved.
    let inside = |p: Point| {
        walls
            .iter()
            .all(|(n, at)| n.dot(p - *at) >= -near * n.magnitude())
    };
    let mut hull = vec![cell.corner];
    for i in 0..walls.len() {
        for j in i + 1..walls.len() {
            for k in j + 1..walls.len() {
                let normals = [walls[i].0, walls[j].0, walls[k].0];
                let offsets = [
                    walls[i].0.dot(walls[i].1 - cell.corner),
                    walls[j].0.dot(walls[j].1 - cell.corner),
                    walls[k].0.dot(walls[k].1 - cell.corner),
                ];
                match super::vertex_geometry::solve3(&normals, offsets) {
                    Some(p) if inside(cell.corner + p) => hull.push(cell.corner + p),
                    Some(_) => {}
                    None => {
                        let [a, b, c] = normals;
                        if !(parallel(a, b) || parallel(a, c) || parallel(b, c)) {
                            return None;
                        }
                    }
                }
            }
        }
    }
    Some(hull)
}

/// Refused by name unless the cell cut from `banded` at `vertex` holds
/// nothing of `solid`, the solid the corner was asked on, but the corner
/// itself. What is foreign is a face of `solid` that does not meet the
/// vertex and lies on none of the corner's own planes through it
/// (`planes`, each a normal and a point): the bands, the bevels and the
/// ball's own corner are made by the rounding, on surfaces of their own.
/// Refused where the cut takes a face on a foreign surface whole (every
/// corner of it inside the cell, `walls`, each an inward normal and a
/// point), where a face on a foreign surface that the cut leaves has an
/// edge on a wall inside the cell (the cut passed through it), or where the
/// cut leaves fewer shells. Any of these (a void, a hole, another feature)
/// would be left out of what is sewn back, and the solid would close
/// without it.
#[allow(
    clippy::too_many_arguments,
    reason = "one cell and what it is read against"
)]
pub(crate) fn guard_cell(
    model: &Model,
    solid: &Shape,
    banded: &Shape,
    cut: &Shape,
    vertex: &Shape,
    planes: &[(Vector, Point)],
    walls: &[(Vector, Point)],
    tol: Tolerances,
) -> OgeomResult<()> {
    let near = tol.confusion() * 100.0;
    let surface_of = |face: &Shape| {
        model
            .node(face)
            .and_then(|n| n.data().as_face())
            .map(|d| d.surface)
    };
    let on_a_plane = |face: &Shape| -> OgeomResult<bool> {
        let planar = model
            .node(face)
            .and_then(|n| n.data().as_face())
            .and_then(|d| model.geometry().surface(d.surface))
            .is_some_and(|s| matches!(s, ogeom_geom::SurfaceGeometry::Plane(_)));
        if !planar {
            return Ok(false);
        }
        let (origin, outward) = ogeom_algo::face_normal(model, face, tol)?;
        Ok(planes.iter().any(|(normal, at)| {
            outward.cross(*normal).magnitude() <= tol.angular() * 10.0
                && normal.dot(origin - *at).abs() <= near
        }))
    };
    let mut foreign = Vec::new();
    for face in explore_unique(model, solid, ShapeType::Face)? {
        let meets = explore_unique(model, &face, ShapeType::Vertex)?
            .iter()
            .any(|v| v.is_same(vertex));
        if !meets
            && !on_a_plane(&face)?
            && let Some(surface) = surface_of(&face)
        {
            foreign.push(surface);
        }
    }
    let is_foreign = |face: &Shape| surface_of(face).is_some_and(|s| foreign.contains(&s));
    let inside = |p: Point| walls.iter().all(|(n, at)| n.dot(p - *at) >= -near);
    let refused = || {
        ogeom_core::ogeom_err!(
            Construction,
            "another feature of the solid lies inside the setback corner's cell (a face \
             that is neither one of the corner's faces nor made by its bands, or a shell \
             of its own), and cutting the cell would remove it; see \
             docs/CAPABILITIES.md, fillet.setback-corners"
        )
    };
    // A face the cut takes whole.
    for face in explore_unique(model, banded, ShapeType::Face)? {
        if !is_foreign(&face) {
            continue;
        }
        let mut all_in = true;
        for v in explore_unique(model, &face, ShapeType::Vertex)? {
            if !inside(crate::setback::point_of(model, &v)?) {
                all_in = false;
                break;
            }
        }
        if all_in {
            return Err(refused());
        }
    }
    // A face the cut passes through.
    for face in explore_unique(model, cut, ShapeType::Face)? {
        if !is_foreign(&face) {
            continue;
        }
        for e in explore_unique(model, &face, ShapeType::Edge)? {
            let Some((curve, (lo, hi))) = ogeom_algo::placed_edge_curve(model, &e, tol)? else {
                continue;
            };
            let mid = curve.point_at(f64::midpoint(lo, hi), tol)?;
            if walls.iter().any(|(n, at)| n.dot(mid - *at).abs() <= near) && inside(mid) {
                return Err(refused());
            }
        }
    }
    let shells = |shape: &Shape| explore_unique(model, shape, ShapeType::Shell).map(|s| s.len());
    if shells(cut)? < shells(banded)? {
        return Err(refused());
    }
    Ok(())
}

/// P0/P1/P2 for a vertex with two circular strips and an edge of zero
/// width. P3 receives the three face trims, two end arcs and their supports.
#[allow(clippy::too_many_arguments, reason = "the validated vertex request")]
pub(crate) fn sharp(
    model: &mut Model,
    solid: &Shape,
    vertex: &Shape,
    edges: &[Shape],
    setback: &[f64],
    sharp: usize,
    radius: f64,
    tol: Tolerances,
) -> OgeomResult<Built> {
    let baked = ogeom_algo::baked_where_placed(model, solid, tol)?;
    if !baked.shape.is_same(solid) {
        let trace = |part: &Shape| -> OgeomResult<Shape> {
            let [only] = baked.history.trace(part) else {
                ogeom_bail!(Construction, "a placed setback request has no unique image");
            };
            Ok(only.clone())
        };
        let vertex = trace(vertex)?;
        let edges = edges.iter().map(trace).collect::<OgeomResult<Vec<_>>>()?;
        let built = self::sharp(
            model,
            &baked.shape,
            &vertex,
            &edges,
            setback,
            sharp,
            radius,
            tol,
        )?;
        return Ok(Built {
            shape: built.shape,
            history: baked.history.then(&built.history),
        });
    }
    let Some(planar) = super::classify::read_planar(model, solid, tol)? else {
        ogeom_bail!(Construction, "a setback corner needs planar host faces");
    };
    let Some(seats) = planar.seats() else {
        ogeom_bail!(
            Construction,
            "a setback corner's edges do not have two faces"
        );
    };
    let rounds: Vec<_> = edges
        .iter()
        .enumerate()
        .filter(|(k, _)| *k != sharp)
        .map(|(_, e)| (e.clone(), radius))
        .collect();
    let request = super::Request::from_rounds(&rounds, tol)?;
    let sections: FastMap<_, _> = request
        .blends
        .iter()
        .map(|blend| (super::id(&blend.edge), &blend.section))
        .collect();
    let mut distances = FastMap::default();
    for seat in seats.values() {
        if let Some(section) = sections.get(&seat.edge) {
            let d = super::sections::law(section).setbacks(seat, &planar)?;
            for (k, f) in seat.faces.iter().enumerate() {
                distances.insert((super::id(&planar.faces[*f].shape), seat.edge), d[k]);
            }
        }
    }
    let mut steps = FastMap::default();
    let Some(corners) = super::setbacks::setback_corners(&planar, &distances, &mut steps, tol)?
    else {
        ogeom_bail!(Construction, "the setback corner's contact curves cross");
    };
    let v = super::id(vertex);
    let Some(order) = faces_round(&planar.faces, v) else {
        ogeom_bail!(
            Construction,
            "a setback corner's faces do not close round it"
        );
    };
    let at = planar.points[&v];
    let mut ends = Vec::new();
    for k in 0..order.len() {
        let (f, g) = (order[k], order[(k + 1) % order.len()]);
        let Some(seat) = seats.values().find(|s| {
            (s.ends.0 == v || s.ends.1 == v) && s.faces.contains(&f) && s.faces.contains(&g)
        }) else {
            ogeom_bail!(Construction, "a setback corner's faces meet along no edge");
        };
        let Some(index) = edges.iter().position(|e| super::id(e) == seat.edge) else {
            ogeom_bail!(
                Construction,
                "a setback corner names no edge between its faces"
            );
        };
        let far = if seat.ends.0 == v {
            seat.ends.1
        } else {
            seat.ends.0
        };
        let along = (planar.points[&far] - at).normalized(tol)?;
        let on = at + along * setback[index];
        let (r, d) = if index == sharp {
            (0.0, [0.0; 2])
        } else {
            (
                radius,
                super::sections::law(sections[&seat.edge]).setbacks(seat, &planar)?,
            )
        };
        let mut rails = [(0, Point::ORIGIN); 2];
        for j in 0..2 {
            let fi = seat.faces[j];
            let mut inward = planar.faces[fi].normal.cross(along);
            if inward.dot(seat.normals[1 - j]) > 0.0 {
                inward = -inward;
            }
            rails[j] = (fi, on + inward.normalized(tol)? * d[j]);
        }
        let centre = rails[0].1 - seat.normals[0] * r;
        if rails[0].0 != f {
            rails.swap(0, 1);
        }
        ends.push(SetbackEnd {
            edge: seat.edge,
            at: on,
            along,
            centre,
            radius: r,
            rails,
        });
    }
    let mut trims = Vec::new();
    for k in 0..ends.len() {
        let next = (k + 1) % ends.len();
        let face = order[next];
        let (from, to) = (ends[k].rails[1].1, ends[next].rails[0].1);
        let tangent = |i: usize, p: Point, j: usize, q: Point| -> OgeomResult<Vector> {
            if ends[i].radius > 0.0 {
                return Ok(-ends[i].along);
            }
            let distance = (ends[j].at - at).magnitude();
            (q - ends[j].along * (distance / 2.0) - p).normalized(tol)
        };
        let (conic, apex) = crate::setback::trim_conic(
            (from, tangent(k, from, next, to)?),
            (to, tangent(next, to, k, from)?),
            tol,
        )?;
        let normal = planar.faces[face].normal;
        trims.push(FaceTrim {
            face,
            plane: (normal, normal.dot(from.to_vector())),
            from,
            to,
            conic,
            apex,
        });
    }
    let corner = SetbackCorner {
        vertex: v,
        ends,
        trims,
    };
    super::rounds::assemble(
        model,
        &planar,
        &seats,
        &sections,
        &corners,
        &steps,
        &[corner],
        false,
        None,
        tol,
    )?
    .ok_or_else(|| {
        ogeom_core::ogeom_err!(
            Construction,
            "the blend engine could not close the sharp setback corner"
        )
    })
}

/// The point patch and the remainder of a five-sided opening. Its trims
/// borrow the sheet's host surfaces; only the two trims meeting at the
/// sharp point are split for the point patch.
pub(super) fn opening(
    model: &mut Model,
    sides: &[crate::round::transfinite::HoleSide],
    supports: &[Shape],
    within: &[(Vector, Point)],
    tol: Tolerances,
) -> OgeomResult<Vec<Shape>> {
    let plane = |i: usize| matches!(sides[i].support, SurfaceGeometry::Plane(_));
    let Some(start) =
        (0..sides.len()).find(|i| plane(*i) && plane((*i + sides.len() - 1) % sides.len()))
    else {
        ogeom_bail!(
            Construction,
            "a sharp corner opening has no point between two face trims"
        );
    };
    let mut trims = Vec::new();
    let mut arcs = Vec::new();
    for k in 0..5 {
        let i = (start + k) % sides.len();
        let side = &sides[i];
        if k % 2 == 1 {
            arcs.push((side.edge.clone(), supports[i].clone()));
            continue;
        }
        let curve = if side.forward {
            side.curve.clone()
        } else {
            side.curve.reversed()
        };
        let Some((a, b)) = ogeom_algo::edge_vertices(model, &side.edge)? else {
            ogeom_bail!(Construction, "a face trim has no endpoints");
        };
        let start = curve.point_at(0.0, tol)?;
        let (a, b) =
            if crate::setback::point_of(model, &a)?.distance(start) <= tol.confusion() * 100.0 {
                (a, b)
            } else {
                (b, a)
            };
        let edges = super::point_corner::trim_edges(model, &curve, (&a, &b), k != 2, tol)?;
        let SurfaceGeometry::Plane(plane) = &side.support else {
            ogeom_bail!(Construction, "a setback trim needs a planar support");
        };
        let from = crate::setback::point_of(model, &a)?;
        let to = crate::setback::point_of(model, &b)?;
        let chord = ogeom_geom::LineCurve::segment(to, from, tol)?;
        let close = ogeom_algo::make_edge_between(
            model,
            chord.into(),
            (0.0, from.distance(to)),
            &b,
            &a,
            tol,
        )?
        .shape;
        let mut boundary = edges.clone();
        boundary.push(close);
        let wire = ogeom_algo::make_wire(model, &boundary, tol)?.shape;
        let filler = ogeom_algo::make_face(model, side.support.clone(), &[wire], tol)?.shape;
        trims.push(super::point_corner::Trim {
            curve,
            edges,
            normal: plane.plane().frame().z().vector(),
            filler,
        });
    }
    let held = super::point_corner::Held {
        within,
        seam: &[],
        region: None,
    };
    let (point, rest) = super::point_corner::close_through_q(
        model,
        [&trims[0], &trims[1], &trims[2]],
        [&arcs[0], &arcs[1]],
        [true; 5],
        &held,
        tol,
    )?;
    Ok(vec![point, rest])
}

/// The patch over a setback corner's opening about `vertex`: the
/// transfinite blend of its sides' ribbons over the polygon of their
/// lengths ([`setback_patch`](crate::round::transfinite::setback_patch)),
/// in a face on each side's sector, tangent to every band end and face
/// trim. The polygon and the sectors turn and mirror with the loop, so the
/// patch is the opening's own, whichever side the loop starts at. Refused
/// by name where it misses the bands' fit target, as built or as stored
/// where the solid stands, or is not proved free of folds ([`regular`]).
/// Like every corner's patch it is then proved within the corner's
/// material, its net held within the corner's planes where it is not, and
/// at a convex corner its normal proved within the narrowest cone holding
/// its faces' ([`within_cone`]).
pub(super) fn filled_opening(
    model: &mut Model,
    sides: &[crate::round::transfinite::HoleSide],
    vertex: Point,
    tol: Tolerances,
) -> OgeomResult<Vec<Shape>> {
    let fit = crate::marched::band_fit_target(tol);
    let patch = crate::round::transfinite::setback_patch(model, sides, vertex, tol)?;
    if !(patch.gap <= fit && patch.angle <= fit) {
        ogeom_bail!(
            NotDone,
            "a setback corner's patch misses the bands' fit target: {:.1e} off its \
             sides, {:.1e} rad off their supports",
            patch.gap,
            patch.angle
        );
    }
    for face in &patch.faces {
        if let Some(ogeom_geom::SurfaceGeometry::BSpline(surface)) = model
            .node(face)
            .and_then(|n| n.data().as_face())
            .and_then(|f| model.geometry().surface(f.surface))
            && !regular(surface)
        {
            ogeom_bail!(
                NotDone,
                "a setback corner's patch is not proved free of folds"
            );
        }
    }
    Ok(patch.faces)
}

/// How many times [`regular`] halves a piece of a surface its Bernstein
/// coefficients do not prove.
const HALVINGS: usize = 4;

/// How far a normal coefficient as computed may stand from the stored
/// piece's, per unit of its binomials (`C(5, i) C(5, j)` for coefficient
/// `(i, j)`, the sum of the weights of its terms) and of the square of the
/// piece's size `S`, the largest of its Bézier controls and of its
/// B-spline block's, both less the block's first (exact differences of the
/// stored controls).
/// Each control is a convex blend of the block's, off by under 36 eps S
/// after the conversion and four halvings (each a few averages); each of
/// a coefficient's terms is the cross product of two differences of them,
/// each at most 2 S long and off by under 72 eps S, so each term per unit
/// of its weight is off by under 288 eps S^2 through the controls and some
/// 40 eps S^2 through its own products, its sums and the dot product read
/// of it. 1024 eps holds both with room.
const ROUNDING: f64 = 1024.0 * f64::EPSILON;

/// The binomials of degree five, the weights a normal coefficient's terms
/// sum to along each parameter.
const BINOMIALS: [f64; 6] = [1.0, 5.0, 10.0, 10.0, 5.0, 1.0];

/// The rounding [`ROUNDING`] allows a piece's coefficients, per unit of
/// their binomials: of the stored piece's by more than this, no coefficient
/// as computed stands off.
fn slack(size: f64) -> f64 {
    ROUNDING * size * size
}

/// The largest of a net's controls.
fn size_of(net: &[[Vector; 4]; 4]) -> f64 {
    net.iter()
        .flatten()
        .map(|p| p.magnitude())
        .fold(0.0, f64::max)
}

/// Whether a polynomial bicubic (or a rational one of equal weights) is
/// proved regular away from rows collapsed to a pole, so it does not fold:
/// on each knot rectangle, its normal `du x dv` read along the rectangle's
/// own mean normal is a polynomial of degree (5, 5) whose Bernstein
/// coefficients, formed from its Bézier controls' differences, are all
/// positive but those along a pole's row, which vanish there: each past
/// the rounding its computation may carry ([`ROUNDING`]), so the stored
/// piece's are too. A rectangle whose coefficients do not prove it is
/// halved both ways by de Casteljau's rule, each quarter read along its
/// own normal, at most [`HALVINGS`] times.
pub(super) fn regular(surface: &ogeom_geom::BSplineSurface) -> bool {
    bezier_pieces(surface).is_some_and(|pieces| {
        pieces
            .iter()
            .all(|(net, pole, size)| regular_piece(net, *pole, slack(*size), HALVINGS))
    })
}

/// A bicubic Bézier piece's controls less its block's first, which of its
/// rows along `u` at `v = 0` and `v = 1` is collapsed to a pole, and its
/// size as [`ROUNDING`] takes it.
type Piece = ([[Vector; 4]; 4], [bool; 2], f64);

/// A polynomial bicubic's (or a rational one's of equal weights) Bézier
/// pieces, one per knot rectangle, each as a [`Piece`]. `None` for any other surface.
fn bezier_pieces(surface: &ogeom_geom::BSplineSurface) -> Option<Vec<Piece>> {
    let grid = surface.grid();
    let (count_u, count_v) = (grid.u_count(), grid.v_count());
    let (ku, kv) = (surface.u_knots(), surface.v_knots());
    // A net held within planes comes back rational, its weights all one.
    let first = grid.points()[0].weight;
    let polynomial = !surface.is_rational()
        || grid
            .points()
            .iter()
            .all(|c| c.weight.total_cmp(&first).is_eq());
    if !polynomial || ku.degree() != 3 || kv.degree() != 3 {
        return None;
    }
    let point = |i: usize, j: usize| grid.points()[i * count_v + j].point();
    let collapsed = |j: usize| (1..count_u).all(|i| point(i, j) == point(0, j));
    let poles = [collapsed(0), collapsed(count_v - 1)];
    let spans_u = bezier_spans(ku);
    let spans_v = bezier_spans(kv);
    let last = spans_v.len() - 1;
    let mut pieces = Vec::with_capacity(spans_u.len() * spans_v.len());
    for (iu, mu) in &spans_u {
        for (k, (iv, mv)) in spans_v.iter().enumerate() {
            let origin = point(*iu, *iv);
            let block: [[Vector; 4]; 4] =
                std::array::from_fn(|a| std::array::from_fn(|b| point(iu + a, iv + b) - origin));
            let rows: [[Vector; 4]; 4] = std::array::from_fn(|a| {
                std::array::from_fn(|b| {
                    (0..4).fold(Vector::ZERO, |sum, m| sum + block[m][b] * mu[a][m])
                })
            });
            let bezier: [[Vector; 4]; 4] = std::array::from_fn(|a| {
                std::array::from_fn(|b| {
                    (0..4).fold(Vector::ZERO, |sum, m| sum + rows[a][m] * mv[b][m])
                })
            });
            pieces.push((
                bezier,
                [k == 0 && poles[0], k == last && poles[1]],
                size_of(&bezier).max(size_of(&block)),
            ));
        }
    }
    Some(pieces)
}

/// The Bernstein coefficients of a bicubic Bézier piece's normal
/// `du x dv`, a polynomial of degree (5, 5), each times its two
/// binomials, a positive factor shared by every coefficient dropped.
fn normal_coefficients(net: &[[Vector; 4]; 4]) -> [[Vector; 6]; 6] {
    let mut out = [[Vector::ZERO; 6]; 6];
    let quadratic = [1.0, 2.0, 1.0];
    let cubic = [1.0, 3.0, 3.0, 1.0];
    for (a, qa) in quadratic.iter().enumerate() {
        for (b, cb) in cubic.iter().enumerate() {
            let du = (net[a + 1][b] - net[a][b]) * (qa * cb);
            for (c, cc) in cubic.iter().enumerate() {
                for (d, qd) in quadratic.iter().enumerate() {
                    let dv = net[c][d + 1] - net[c][d];
                    out[a + c][b + d] += du.cross(dv) * (cc * qd);
                }
            }
        }
    }
    out
}

/// A bicubic Bézier piece halved both ways by de Casteljau's rule, its four
/// quarters low `u` low `v`, low `u` high `v`, high `u` low `v`, high `u`
/// high `v`.
fn quarters(net: &[[Vector; 4]; 4]) -> [[[Vector; 4]; 4]; 4] {
    let split = |p: [Vector; 4]| -> ([Vector; 4], [Vector; 4]) {
        let a = [
            (p[0] + p[1]) * 0.5,
            (p[1] + p[2]) * 0.5,
            (p[2] + p[3]) * 0.5,
        ];
        let b = [(a[0] + a[1]) * 0.5, (a[1] + a[2]) * 0.5];
        let m = (b[0] + b[1]) * 0.5;
        ([p[0], a[0], b[0], m], [m, b[1], a[2], p[3]])
    };
    let mut halves = [[[Vector::ZERO; 4]; 4]; 2];
    for j in 0..4 {
        let (l, h) = split([net[0][j], net[1][j], net[2][j], net[3][j]]);
        for i in 0..4 {
            halves[0][i][j] = l[i];
            halves[1][i][j] = h[i];
        }
    }
    let mut out = [[[Vector::ZERO; 4]; 4]; 4];
    for (k, half) in halves.iter().enumerate() {
        for i in 0..4 {
            (out[2 * k][i], out[2 * k + 1][i]) = split(half[i]);
        }
    }
    out
}

/// The smallest circular cone holding the unit `normals`, as its axis and
/// half-angle: the narrowest of those through two of them (the axis their
/// bisector) or three (the axis equidistant from all three) that holds
/// every one. `None` where none holds them within a right angle, the
/// normals not in one open half-space.
pub(super) fn smallest_cone(normals: &[Vector]) -> Option<(Vector, f64)> {
    let n = normals.len();
    let mut best: Option<(Vector, f64)> = None;
    let mut consider = |axis: Vector| {
        let Some(size) = Some(axis.magnitude()).filter(|m| *m > 0.0) else {
            return;
        };
        let axis = axis / size;
        let half = normals
            .iter()
            .map(|m| m.cross(axis).magnitude().atan2(m.dot(axis)))
            .fold(0.0, f64::max);
        if half < core::f64::consts::FRAC_PI_2 && best.is_none_or(|(_, h)| half < h) {
            best = Some((axis, half));
        }
    };
    for i in 0..n {
        for j in i + 1..n {
            consider(normals[i] + normals[j]);
            for k in j + 1..n {
                let axis = (normals[j] - normals[i]).cross(normals[k] - normals[i]);
                let axis = if axis.dot(normals[i]) < 0.0 {
                    -axis
                } else {
                    axis
                };
                consider(axis);
            }
        }
    }
    best
}

/// Whether a bicubic's normal is proved within `half` of `axis` (or of its
/// opposite, over the whole surface), `half` under a right angle: on each
/// knot rectangle the normal is a positive blend of its Bernstein
/// coefficients ([`normal_coefficients`]), so it lies in any convex cone
/// holding them all, each held inside it by more than the rounding its
/// computation may carry ([`ROUNDING`]). A rectangle they do not prove is
/// halved both ways, at most [`HALVINGS`] times.
pub(super) fn within_cone(surface: &ogeom_geom::BSplineSurface, axis: Vector, half: f64) -> bool {
    let Some(pieces) = bezier_pieces(surface) else {
        return false;
    };
    let cos = half.cos();
    let sense = pieces
        .iter()
        .flat_map(|(net, ..)| normal_coefficients(net).into_iter().flatten())
        .fold(Vector::ZERO, |sum, w| sum + w)
        .dot(axis)
        .signum();
    let axis = axis * sense;
    pieces
        .iter()
        .all(|(net, pole, size)| cone_piece(net, *pole, (axis, cos), slack(*size), HALVINGS))
}

/// Whether one bicubic Bézier piece's normal is proved within the cone of
/// `axis` whose half-angle has cosine `cos` (see [`within_cone`]), `pole`
/// as in [`regular_piece`]: the coefficients along a pole's row, nought
/// but for the rounding of the piece's controls, are the cone's apex. A
/// coefficient off the stored one by `e` moves `w . axis` and `|w| cos` by
/// at most `e` and `e cos`, so it is held inside by `e (1 + cos)`.
fn cone_piece(
    net: &[[Vector; 4]; 4],
    pole: [bool; 2],
    (axis, cos): (Vector, f64),
    slack: f64,
    left: usize,
) -> bool {
    let start = usize::from(pole[0]);
    let end = 6 - usize::from(pole[1]);
    let inside = normal_coefficients(net).iter().enumerate().all(|(i, row)| {
        (start..end).all(|j| {
            let w = row[j];
            let e = slack * BINOMIALS[i] * BINOMIALS[j];
            w.dot(axis) - w.magnitude() * cos > e * (1.0 + cos)
        })
    });
    if inside {
        return true;
    }
    if left == 0 {
        return false;
    }
    let [a, b, c, d] = quarters(net);
    let cone = (axis, cos);
    cone_piece(&a, [pole[0], false], cone, slack, left - 1)
        && cone_piece(&b, [false, pole[1]], cone, slack, left - 1)
        && cone_piece(&c, [pole[0], false], cone, slack, left - 1)
        && cone_piece(&d, [false, pole[1]], cone, slack, left - 1)
}

/// Whether one bicubic Bézier piece is proved regular (see [`regular`]),
/// `pole` saying which of its rows along `u` at `v = 0` and `v = 1` is
/// collapsed, and `slack` the rounding its top piece's coefficients may
/// carry per unit of their binomials ([`slack`]), which its quarters keep:
/// their controls carry the top piece's rounding.
fn regular_piece(net: &[[Vector; 4]; 4], pole: [bool; 2], slack: f64, left: usize) -> bool {
    let across = (net[3][0] - net[0][0]) + (net[3][3] - net[0][3]);
    let along = (net[0][3] - net[0][0]) + (net[3][3] - net[3][0]);
    let normal = across.cross(along);
    let size = normal.magnitude();
    if size > 0.0 {
        let normal = normal / size;
        let start = usize::from(pole[0]);
        let end = 6 - usize::from(pole[1]);
        // The normal as computed is a fixed direction: what is proved is
        // the stored coefficients' positivity along it, whatever its own
        // rounding.
        if normal_coefficients(net).iter().enumerate().all(|(i, row)| {
            (start..end).all(|j| row[j].dot(normal) > slack * BINOMIALS[i] * BINOMIALS[j])
        }) {
            return true;
        }
    }
    if left == 0 {
        return false;
    }
    let [a, b, c, d] = quarters(net);
    regular_piece(&a, [pole[0], false], slack, left - 1)
        && regular_piece(&b, [false, pole[1]], slack, left - 1)
        && regular_piece(&c, [pole[0], false], slack, left - 1)
        && regular_piece(&d, [false, pole[1]], slack, left - 1)
}

/// For each knot span of a clamped cubic, the index of its first control
/// and the matrix taking its four controls to its Bézier coefficients: the
/// span's ends and the cubic Hermite handles there.
fn bezier_spans(knots: &ogeom_math::KnotVector) -> Vec<(usize, [[f64; 4]; 4])> {
    (3..knots.control_point_count())
        .filter_map(|i| {
            let (a, b) = (knots.knots()[i], knots.knots()[i + 1]);
            if b <= a {
                return None;
            }
            let start = knots.basis_derivatives(i, a, 1);
            let end = knots.basis_derivatives(i, b, 1);
            let h = (b - a) / 3.0;
            Some((
                i - 3,
                [
                    std::array::from_fn(|k| start[0][k]),
                    std::array::from_fn(|k| start[0][k] + h * start[1][k]),
                    std::array::from_fn(|k| end[0][k] - h * end[1][k]),
                    std::array::from_fn(|k| end[0][k]),
                ],
            ))
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A bicubic Bézier piece on the plane `z = 0`, its controls on the
    /// unit grid but its corner control along `u` at `pinch` from the
    /// first: there its normal `du x dv` is `pinch` long, along `z`.
    fn pinched(pinch: f64) -> [[Vector; 4]; 4] {
        let mut net: [[Vector; 4]; 4] = std::array::from_fn(|a| {
            std::array::from_fn(|b| {
                #[expect(clippy::cast_precision_loss, reason = "a grid of four")]
                Vector::new(a as f64, b as f64, 0.0)
            })
        });
        net[1][0] = Vector::new(pinch, 0.0, 0.0);
        net
    }

    /// A normal coefficient no larger than the rounding its computation may
    /// carry proves nothing, its sign or its direction: a piece pinched at
    /// a corner to a millionth of a millionth of its size there is neither
    /// proved regular nor proved within a cone round its own normal, as it
    /// is pinched only by a thousandth.
    #[test]
    fn a_coefficient_inside_its_rounding_proves_nothing() {
        let cone = (Vector::new(0.0, 0.0, 1.0), 0.5f64.cos());
        for (pinch, proved) in [(1e-12, false), (1e-3, true)] {
            let net = pinched(pinch);
            assert_eq!(
                regular_piece(&net, [false, false], slack(size_of(&net)), HALVINGS),
                proved,
                "regular at {pinch}"
            );
            assert_eq!(
                cone_piece(&net, [false, false], cone, slack(size_of(&net)), HALVINGS),
                proved,
                "within the cone at {pinch}"
            );
        }
    }
}
