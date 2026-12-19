//! P5: guards, independent of how the result was built.
//!
//! Before the solid is made: no ring crosses itself, no face is turned
//! inside out, no two rings cross, and every ring is planar (a vertex
//! facet that is not is refused by name: its corner closes with a patch).
//! After: the kernel's `check`, and no two faces folded flat along an
//! edge (one surface, facing opposite ways), which neither a volume nor a
//! check of each face alone would see; two elementary surfaces of
//! different kinds meeting so form a cusp edge, not a fold. A guard that fails is a refusal,
//! never a search for another construction.

use ogeom_core::{OgeomResult, Tolerances, ogeom_bail};
use ogeom_geom::Curve3d as _;
use ogeom_math::{Point, Vector};
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

use super::Origin;
use super::assemble::Ring;

/// A ring's normal by Newell's sum, twice its area long.
fn newell(points: &[Point], ring: &[usize]) -> Vector {
    let mut n = Vector::ZERO;
    let a = points[ring[0]];
    for k in 1..ring.len().saturating_sub(1) {
        n += (points[ring[k]] - a).cross(points[ring[k + 1]] - a);
    }
    n
}

/// A ring's plane: its normal, two axes in it, and its first point.
fn ring_frame(points: &[Point], ring: &[usize]) -> (Vector, Vector, Vector, Point) {
    let n = newell(points, ring);
    let n = n / n.magnitude();
    let a = points[ring[0]];
    let x = (points[ring[1]] - a).cross(n).cross(n);
    let x = -x / x.magnitude();
    (n, x, n.cross(x), a)
}

/// Whether a ring, or one of its holes, crosses itself or another loop of
/// the same ring, read in the ring's plane: an outline folded over itself,
/// as where one round's contact line runs across another's.
pub(crate) fn rings_cross(
    points: &[Point],
    rings: &[Ring],
    holes: &[Vec<Vec<usize>>],
    tol: Tolerances,
) -> bool {
    rings.iter().zip(holes).any(|((ring, _, _), inner)| {
        let (_, x, y, a) = ring_frame(points, ring);
        let loops: Vec<Vec<(f64, f64)>> = std::iter::once(ring)
            .chain(inner)
            .map(|l| {
                l.iter()
                    .map(|i| ((points[*i] - a).dot(x), (points[*i] - a).dot(y)))
                    .collect()
            })
            .collect();
        loops.iter().any(|l| crosses_itself(l, tol.confusion()))
            || loops.iter().enumerate().any(|(k, l)| {
                loops[k + 1..]
                    .iter()
                    .any(|m| loops_meet(l, m, tol.confusion()))
            })
    })
}

/// Whether the rings stand inside the setback domain: every vertex ring
/// planar, no face turned inside out, no ring crossing itself, no two
/// rings crossing; for rings with holes, `holes` each ring's, every hole on
/// its ring's plane and wound the other way round, no hole crossing its
/// ring or another hole, and a ring's inside the part within its outer
/// loop and outside its holes. `false` where they do not (a face the
/// setbacks consume, a corner closing with a patch): the request lies
/// outside the engine's classes as they stand, and its caller keeps its own
/// path.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) for a
/// strip or face ring off its plane, which the construction never makes.
pub(crate) fn rings_fit_holed(
    points: &[Point],
    rings: &[Ring],
    holes: &[Vec<Vec<usize>>],
    tol: Tolerances,
) -> OgeomResult<bool> {
    for ((ring, origin, _), inner) in rings.iter().zip(holes) {
        let n = newell(points, ring);
        let n = n / n.magnitude();
        let a = points[ring[0]];
        let off = ring
            .iter()
            .chain(inner.iter().flatten())
            .map(|i| (points[*i] - a).dot(n).abs())
            .fold(0.0, f64::max);
        if off > tol.confusion() * 10.0 {
            // A corner whose setback corners do not lie on one plane closes
            // with a patch through them (ADR 0001, §13), not built yet.
            if origin.iter().all(|o| matches!(o, Origin::Vertex(_))) {
                return Ok(false);
            }
            ogeom_bail!(
                Construction,
                "a chamfer face is not planar; a corner sits {off} off"
            );
        }
    }
    for ((ring, _, facing), inner) in rings.iter().zip(holes) {
        if let Some(facing) = facing
            && newell(points, ring).dot(*facing) <= 0.0
        {
            return Ok(false);
        }
        let n = newell(points, ring);
        if inner.iter().any(|h| newell(points, h).dot(n) >= 0.0) {
            return Ok(false);
        }
    }
    if rings_cross(points, rings, holes, tol) {
        return Ok(false);
    }
    let frames: Vec<(Vector, Vector, Vector, Point)> = rings
        .iter()
        .map(|(ring, _, _)| ring_frame(points, ring))
        .collect();
    let flat = |ri: usize, p: Point| -> (f64, f64) {
        let (_, x, y, a) = frames[ri];
        ((p - a).dot(x), (p - a).dot(y))
    };
    // A segment of one ring passing through another's inside: within its
    // outer loop and outside its holes.
    for (ri, (ring, _, _)) in rings.iter().enumerate() {
        let (n, _, _, a) = frames[ri];
        let pts: Vec<(f64, f64)> = ring.iter().map(|i| flat(ri, points[*i])).collect();
        let gaps: Vec<Vec<(f64, f64)>> = holes[ri]
            .iter()
            .map(|h| h.iter().map(|i| flat(ri, points[*i])).collect())
            .collect();
        for (rj, (other, _, _)) in rings.iter().enumerate() {
            if ri == rj {
                continue;
            }
            for l in std::iter::once(other).chain(&holes[rj]) {
                for k in 0..l.len() {
                    let (p, q) = (points[l[k]], points[l[(k + 1) % l.len()]]);
                    let (sp, sq) = ((p - a).dot(n), (q - a).dot(n));
                    if sp * sq >= 0.0 || sp.abs() <= tol.confusion() || sq.abs() <= tol.confusion()
                    {
                        continue;
                    }
                    let x = flat(ri, p + (q - p) * (sp / (sp - sq)));
                    if strictly_inside(&pts, x, tol.confusion())
                        && !gaps.iter().any(|g| strictly_inside(g, x, -tol.confusion()))
                    {
                        return Ok(false);
                    }
                }
            }
        }
    }
    Ok(true)
}

/// Whether faces `a` and `b` can lie on one another over an area: their
/// surfaces are of one kind, or either is not an elementary surface. Two
/// elementary surfaces of different kinds (a torus and a cone) meet
/// facing opposite ways only along a line they are tangent on, the
/// material between them narrowing to that line: a cusp edge, as a round
/// carried past a corner leaves where its band runs tangent onto a wall,
/// not a fold.
fn may_coincide(model: &Model, a: &Shape, b: &Shape) -> bool {
    use ogeom_geom::SurfaceGeometry as G;
    let kind = |face: &Shape| {
        let surface = model
            .node(face)
            .and_then(|n| n.data().as_face())
            .and_then(|d| model.geometry().surface(d.surface));
        match surface {
            Some(G::Plane(_)) => Some(0),
            Some(G::Cylinder(_)) => Some(1),
            Some(G::Cone(_)) => Some(2),
            Some(G::Sphere(_)) => Some(3),
            Some(G::Torus(_)) => Some(4),
            _ => None,
        }
    };
    match (kind(a), kind(b)) {
        (Some(x), Some(y)) => x == y,
        _ => true,
    }
}

/// The built solid's own guards: the kernel's check, and no two faces folded
/// flat along an edge.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) where
/// either fails.
pub(crate) fn solid_fits(model: &Model, solid: &Shape, tol: Tolerances) -> OgeomResult<()> {
    solid_fits_over(model, solid, None, tol)
}

/// A planar underside can also meet a rational roof in a material cusp.
/// Prove separation on the actual net, not from the angle at the edge.
pub(super) fn solid_fits_over(
    model: &Model,
    solid: &Shape,
    underside: Option<&Shape>,
    tol: Tolerances,
) -> OgeomResult<()> {
    let found = ogeom_algo::check(model, solid, tol)?;
    if !found.is_valid() {
        ogeom_bail!(
            Construction,
            "the blended solid fails its check: {:?}",
            found.problems
        );
    }
    for e in explore_unique(model, solid, ShapeType::Edge)? {
        let faces = ogeom_topo::ancestors_of(model, solid, &e, ShapeType::Face)?;
        if let [a, b] = faces.as_slice() {
            // Read at the edge: a face's normal at its own middle says
            // nothing of how it meets a neighbour (a half drum's wall faces
            // away from the flat it meets square).
            let Some((curve, (lo, hi))) = ogeom_algo::placed_edge_curve(model, &e, tol)? else {
                continue;
            };
            let at = curve.point_at(f64::midpoint(lo, hi), tol)?;
            let (na, nb) = (
                normal_near(model, a, at, tol)?,
                normal_near(model, b, at, tol)?,
            );
            if na.dot(nb) < -1.0 + tol.angular()
                && may_coincide(model, a, b)
                && !underside.is_some_and(|floor| separated_roof(model, floor, a, b, tol))
            {
                ogeom_bail!(
                    Construction,
                    "two faces of the blended solid lie folded flat on one another"
                );
            }
        }
    }
    Ok(())
}

fn separated_roof(model: &Model, floor: &Shape, a: &Shape, b: &Shape, tol: Tolerances) -> bool {
    use ogeom_geom::SurfaceGeometry;
    let roof = if floor.is_same(a) {
        b
    } else if floor.is_same(b) {
        a
    } else {
        return false;
    };
    let surface = |f: &Shape| {
        let data = model.node(f)?.data().as_face()?;
        if !f.location().is_identity() || !data.location.is_identity() {
            return None;
        }
        model.geometry().surface(data.surface)
    };
    let (Some(SurfaceGeometry::Plane(_)), Some(SurfaceGeometry::BSpline(s))) =
        (surface(floor), surface(roof))
    else {
        return false;
    };
    let Ok((origin, normal)) = ogeom_algo::face_normal(model, floor, tol) else {
        return false;
    };
    // Single span: every positive weight contributes throughout the open
    // rectangle. At least one pole strictly inside, none on the void side.
    let grid = s.grid();
    if grid.u_count() != s.u_knots().degree() + 1 || grid.v_count() != s.v_knots().degree() + 1 {
        return false;
    }
    let mut inside = false;
    for pole in grid.points() {
        let d = (pole.point() - origin).dot(normal);
        if !d.is_finite() || d > tol.confusion() {
            return false;
        }
        inside |= d < -tol.confusion();
    }
    inside
}

/// Whether the polygon `pts` crosses itself: two edges not next to each
/// other meeting, or touching within `eps`.
pub(crate) fn crosses_itself(pts: &[(f64, f64)], eps: f64) -> bool {
    let n = pts.len();
    for i in 0..n {
        for j in (i + 1)..n {
            if j == i + 1 || (i == 0 && j == n - 1) {
                continue;
            }
            if segments_meet(pts[i], pts[(i + 1) % n], pts[j], pts[(j + 1) % n], eps) {
                return true;
            }
        }
    }
    false
}

/// Whether any edge of the polygon `a` meets any edge of the polygon `b`.
pub(crate) fn loops_meet(a: &[(f64, f64)], b: &[(f64, f64)], eps: f64) -> bool {
    (0..a.len()).any(|i| {
        (0..b.len())
            .any(|j| segments_meet(a[i], a[(i + 1) % a.len()], b[j], b[(j + 1) % b.len()], eps))
    })
}

fn segments_meet(a: (f64, f64), b: (f64, f64), c: (f64, f64), d: (f64, f64), eps: f64) -> bool {
    let cross = |o: (f64, f64), p: (f64, f64), q: (f64, f64)| {
        (p.0 - o.0) * (q.1 - o.1) - (p.1 - o.1) * (q.0 - o.0)
    };
    let (d1, d2) = (cross(c, d, a), cross(c, d, b));
    let (d3, d4) = (cross(a, b, c), cross(a, b, d));
    let scale = eps * ((b.0 - a.0).hypot(b.1 - a.1) + (d.0 - c.0).hypot(d.1 - c.1)).max(1.0);
    (d1 * d2 < -scale * scale || d1.abs() <= scale || d2.abs() <= scale)
        && (d3 * d4 < -scale * scale || d3.abs() <= scale || d4.abs() <= scale)
        && {
            // The two boxes overlap.
            a.0.min(b.0) <= c.0.max(d.0) + eps
                && c.0.min(d.0) <= a.0.max(b.0) + eps
                && a.1.min(b.1) <= c.1.max(d.1) + eps
                && c.1.min(d.1) <= a.1.max(b.1) + eps
        }
}

/// Whether `p` lies inside the polygon `pts`, farther than `eps` from its
/// edges.
pub(crate) fn strictly_inside(pts: &[(f64, f64)], p: (f64, f64), eps: f64) -> bool {
    let n = pts.len();
    let mut inside = false;
    for i in 0..n {
        let (a, b) = (pts[i], pts[(i + 1) % n]);
        let (ab, ap) = ((b.0 - a.0, b.1 - a.1), (p.0 - a.0, p.1 - a.1));
        let len2 = ab.0 * ab.0 + ab.1 * ab.1;
        let t = ((ap.0 * ab.0 + ap.1 * ab.1) / len2).clamp(0.0, 1.0);
        let near = (a.0 + ab.0 * t - p.0).hypot(a.1 + ab.1 * t - p.1);
        if near <= eps {
            return false;
        }
        if (a.1 > p.1) != (b.1 > p.1) {
            let x = a.0 + (p.1 - a.1) / (b.1 - a.1) * (b.0 - a.0);
            if p.0 < x {
                inside = !inside;
            }
        }
    }
    inside
}

/// Whether `solid` touches itself along an edge: two faces meeting there
/// back to back (opposite normals at the edge's middle) that part away
/// from it with void between them, a crack closing to the edge with
/// material on both sides. Zero thickness, which SOLIDWORKS does not allow
/// ("zero-thickness geometry", non-manifold), and which the rounds refuse
/// by name.
///
/// # Errors
///
/// As reading the faces and classifying points on them.
pub(crate) fn touches_itself(model: &Model, solid: &Shape, tol: Tolerances) -> OgeomResult<bool> {
    for e in explore_unique(model, solid, ShapeType::Edge)? {
        let faces = ogeom_topo::ancestors_of(model, solid, &e, ShapeType::Face)?;
        let [a, b] = faces.as_slice() else {
            continue;
        };
        let Some((curve, (lo, hi))) = ogeom_algo::placed_edge_curve(model, &e, tol)? else {
            continue;
        };
        let mid = f64::midpoint(lo, hi);
        let at = curve.point_at(mid, tol)?;
        let (na, nb) = (
            normal_near(model, a, at, tol)?,
            normal_near(model, b, at, tol)?,
        );
        if na.dot(nb) < -1.0 + tol.angular()
            && void_between(model, (a, b), at, curve.d1_at(mid, tol)?, tol)?
        {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether faces `faces`, meeting at `at` back to back, part away from it
/// with void between them: a point a little into the first face, square to
/// the edge's tangent `along`, stands off the second's surface on the
/// first's outward side.
fn void_between(
    model: &Model,
    (a, b): (&Shape, &Shape),
    at: Point,
    along: Vector,
    tol: Tolerances,
) -> OgeomResult<bool> {
    let surface = |face: &Shape| {
        model
            .node(face)
            .and_then(|n| n.data().as_face())
            .and_then(|d| model.geometry().surface(d.surface))
    };
    let (Some(sa), Some(sb)) = (surface(a), surface(b)) else {
        return Ok(false);
    };
    if !a.location().is_identity() || !b.location().is_identity() {
        return Ok(false);
    }
    let across = normal_near(model, a, at, tol)?.cross(along);
    let m = across.magnitude();
    if m <= tol.confusion() {
        return Ok(false);
    }
    let across = across / m;
    let deflection = ogeom_mesh::Deflection::for_tolerances(tol);
    for step in [1e-1, 1e-2, 1e-3] {
        for side in [1.0, -1.0] {
            let Ok(foot) =
                ogeom_geom::project::project_on_surface(sa, at + across * (side * step), 16, tol)
            else {
                continue;
            };
            if ogeom_algo::classify_on_face(model, a, foot.point, deflection, tol)?
                == ogeom_algo::Containment::Out
            {
                continue;
            }
            let Ok(off) = ogeom_geom::project::project_on_surface(sb, foot.point, 16, tol) else {
                return Ok(false);
            };
            let outward = normal_near(model, a, foot.point, tol)?;
            return Ok(off.distance > 100.0 * tol.confusion()
                && (off.point - foot.point).dot(outward) > 0.0);
        }
    }
    Ok(false)
}

/// `face`'s unit outward normal at the foot of `at` on its surface, where
/// it has one there; else its normal at its own middle.
fn normal_near(model: &Model, face: &Shape, at: Point, tol: Tolerances) -> OgeomResult<Vector> {
    let placement = face.transform(model.datums())?;
    let surface = model
        .node(face)
        .and_then(|n| n.data().as_face())
        .and_then(|d| model.geometry().surface(d.surface));
    let local = placement.inverse().map(|back| back.apply(at));
    if let (Some(surface), Ok(local)) = (surface, local)
        && let Ok(foot) = ogeom_geom::project::project_on_surface(surface, local, 16, tol)
        && let Ok(normal) =
            ogeom_geom::Surface::normal_at(surface, foot.parameters.0, foot.parameters.1, tol)
    {
        let placed = placement.apply_vector(normal.vector());
        return Ok(if face.orientation() == ogeom_topo::Orientation::Reversed {
            -placed
        } else {
            placed
        });
    }
    Ok(ogeom_algo::face_normal(model, face, tol)?.1)
}
