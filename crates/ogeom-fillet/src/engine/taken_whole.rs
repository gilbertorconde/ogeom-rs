//! A round wider than a narrow face beside its edge takes that face off
//! whole (ADR 0001, amendment "M5d").
//!
//! At a straight edge `E` between planar faces `F` and `N`, where `N` is
//! narrower than the ball's setback on it, no ball touches both of `E`'s
//! faces: the ball touching `F` and the face `G` beyond `N`'s far edge
//! holds `N` in the corner it takes off (a convex edge) or under the fill
//! it adds (a concave one). The round is then the round of the crease `F`
//! and `G` close in once `N` is gone: `N` comes off a copy of the solid
//! ([`ogeom_bool::remove_faces`], its neighbours closing over it), that
//! crease is rounded there by the planar engine's own ball touching `F` and
//! `G` (the ball the guard below reads), and the solid less the rounded
//! copy and the rounded copy less the solid are applied to the solid as
//! given, as the general non-local route applies its differences
//! (amendment "M5c"). They are taken from the solid, not from the copy:
//! what the copy changed by losing `N` (a corner its neighbours close past
//! it, a slit under it) is the round's too. Where both of `E`'s faces are
//! such strips, `N` is the narrower. Taken only where no ball reaches what
//! taking `N` off changes: every corner of `N` within the crease's own
//! setback of it and the crease's ball clear of `N`. Built only where `N` is
//! gone from the result, wholly taken; anything else (a ball that would
//! still touch `N`) is handed back, as is a crease that runs on as an edge
//! `F` and `G` already meet along, which the round would run along too.

use ogeom_algo::Built;
use ogeom_core::{OgeomResult, Tolerances};
use ogeom_geom::{Curve, SurfaceGeometry};
use ogeom_math::{Point, Vector};
use ogeom_topo::{Model, Shape};

use super::curved::read;
use super::defeatured::Rounder;
use super::far_edge::{far_edge, into_face};
use super::trimmed::{faces_of, outward};
use super::{Id, id};

/// The rounds of `asked` on `solid` where at least one edge's ball is wider
/// than a narrow planar face beside it, that face taken off whole and the
/// edge rounded as the crease its neighbours close in, the rest as asked,
/// all by `round` on a copy of the solid without those faces. `None` where
/// no edge is of that kind, or a narrow face is not wholly taken.
///
/// # Errors
///
/// As rounding the copy, other than refusals, which decline.
pub(crate) fn rounds(
    model: &mut Model,
    solid: &Shape,
    asked: &[(Shape, f64)],
    round: Rounder,
    tol: Tolerances,
) -> OgeomResult<Option<Built>> {
    let Some(curved) = read(model, solid, tol)? else {
        return Ok(None);
    };
    let mut narrow: Vec<usize> = Vec::new();
    let mut across: Vec<(Shape, [Shape; 2])> = Vec::new();
    for (edge, radius) in asked {
        let e = id(edge);
        if !curved.edges.contains_key(&e) {
            return Ok(None);
        }
        if let Some((n, [f, g])) = narrow_beside(model, &curved, e, *radius, tol)? {
            if !narrow.contains(&n) {
                narrow.push(n);
            }
            across.push((
                edge.clone(),
                [curved.faces[f].shape.clone(), curved.faces[g].shape.clone()],
            ));
        }
    }
    if narrow.is_empty() {
        return Ok(None);
    }
    // The faces the narrow ones meet stay: only the narrow faces come off.
    let far: Vec<Shape> = narrow
        .iter()
        .map(|n| curved.faces[*n].shape.clone())
        .collect();
    let mut near: Vec<Shape> = Vec::new();
    for n in &narrow {
        for (x, _) in curved.faces[*n].loops.iter().flatten() {
            for f in faces_of(&curved, *x) {
                if !narrow.contains(&f) && !near.iter().any(|s| s.is_same(&curved.faces[f].shape)) {
                    near.push(curved.faces[f].shape.clone());
                }
            }
        }
    }
    let mut scratch = model.clone();
    let Some(tools) = super::defeatured::tools_across(
        &mut scratch,
        solid,
        asked,
        &far,
        &near,
        &across,
        true,
        round,
        tol,
    )?
    else {
        return Ok(None);
    };
    let edges: Vec<Shape> = asked.iter().map(|(e, _)| e.clone()).collect();
    let Some(built) = super::fallback::applied(&mut scratch, solid, &edges, &tools, tol)? else {
        return Ok(None);
    };
    // Each narrow face wholly taken: nothing of it is left.
    if far.iter().any(|n| !built.history.trace(n).is_empty()) {
        return Ok(None);
    }
    match super::guards::solid_fits(&scratch, &built.shape, tol) {
        Ok(()) => {
            *model = scratch;
            Ok(Some(built))
        }
        Err(e @ ogeom_core::OgeomError::Cancelled) => Err(e),
        Err(_) => Ok(None),
    }
}

/// A strip may be narrower than the nominal setback on either side of
/// the edge. Check the replacement crease's clearance and the two actual
/// rails, whose ends may be staggered by slanted end planes.
pub(crate) fn seated_across(
    model: &Model,
    solid: &Shape,
    edge: &Shape,
    radius: f64,
    built: &Built,
    tol: Tolerances,
) -> OgeomResult<bool> {
    use crate::contact_region::{Path, Reading, lies_in};
    use crate::engine::consumed_seat::segment;
    use ogeom_topo::{ShapeType, explore_unique};

    let Some(curved) = read(model, solid, tol)? else {
        return Ok(false);
    };
    let Some((strip, sides)) = narrow_beside(model, &curved, id(edge), radius, tol)? else {
        return Ok(false);
    };
    if !built.history.trace(&curved.faces[strip].shape).is_empty() {
        return Ok(false);
    }
    let [one, two] = sides.map(|i| &curved.faces[i].shape);
    let planes = [
        ogeom_algo::face_normal(model, one, tol)?,
        ogeom_algo::face_normal(model, two, tol)?,
    ];
    for band in explore_unique(model, &built.shape, ShapeType::Face)? {
        let Some(SurfaceGeometry::Cylinder(surface)) = model
            .node(&band)
            .and_then(|n| n.data().as_face())
            .and_then(|d| model.geometry().surface(d.surface))
        else {
            continue;
        };
        let cylinder = surface.cylinder();
        let axis = cylinder.axis();
        if (cylinder.radius() - radius).abs() > tol.confusion()
            || planes.iter().any(|(o, n)| {
                n.dot(axis.direction.vector()).abs() > tol.angular()
                    || (n.dot(axis.location - *o) + radius).abs() > tol.confusion()
            })
        {
            continue;
        }
        let mut held = [false; 2];
        for rail in explore_unique(model, &band, ShapeType::Edge)? {
            let Some([a, b]) = segment(model, &rail, tol)? else {
                continue;
            };
            for (i, (o, n)) in planes.iter().enumerate() {
                if n.dot(a - *o).abs() <= tol.confusion()
                    && n.dot(b - *o).abs() <= tol.confusion()
                    && lies_in(
                        model,
                        solid,
                        std::slice::from_ref([one, two][i]),
                        Path::Segment(a, b),
                        tol,
                    )? == Reading::Lies
                {
                    held[i] = true;
                }
            }
        }
        if held == [true; 2] {
            return Ok(true);
        }
    }
    Ok(false)
}

/// The narrow face beside straight `edge` that its ball at `radius` is
/// wider than, with the edge's other face and the face beyond the narrow
/// one's far edge: the narrower where both of its planar faces are such
/// strips (each one's first edge met crossing it square from the edge's
/// middle straight, nearer than the setback). `None` where neither is, or
/// where the edge's other face and the face beyond already meet along an
/// edge.
fn narrow_beside(
    model: &Model,
    curved: &super::curved::Curved,
    edge: Id,
    radius: f64,
    tol: Tolerances,
) -> OgeomResult<Option<(usize, [usize; 2])>> {
    let eps = tol.confusion();
    let c = &curved.edges[&edge];
    if c.ends.0 == c.ends.1 || !matches!(c.curve, Curve::Line(_)) {
        return Ok(None);
    }
    let (a, b) = (curved.points[&c.ends.0], curved.points[&c.ends.1]);
    let length = a.distance(b);
    if length <= eps {
        return Ok(None);
    }
    let along = (b - a) / length;
    let mid: Point = a.midpoint(b);
    let [fa, fb] = faces_of(curved, edge)[..] else {
        return Ok(None);
    };
    if [fa, fb]
        .iter()
        .any(|f| !matches!(curved.faces[*f].surface, SurfaceGeometry::Plane(_)))
    {
        return Ok(None);
    }
    let (Some(na), Some(nb)) = (outward(curved, fa, mid), outward(curved, fb, mid)) else {
        return Ok(None);
    };
    let turn = na.dot(nb).clamp(-1.0, 1.0).acos();
    let setback = radius * (0.5 * turn).tan();
    // Where the turn is near a half turn the setback is long, and both
    // faces may read as strips narrower than it: the one taken is the
    // narrower.
    let mut taken: Option<(f64, usize, [usize; 2], bool)> = None;
    for (n, f) in [(fa, fb), (fb, fa)] {
        let Some(into) = into_face(model, curved, n, (mid, along, length), tol)? else {
            continue;
        };
        let Some((far, at, _)) = far_edge(curved, n, edge, mid, into, tol)? else {
            continue;
        };
        let across = (at - mid).magnitude();
        if across >= setback - eps {
            continue;
        }
        let beyond = faces_of(curved, far);
        let [ga, gb] = beyond[..] else {
            continue;
        };
        let g = if ga == n { gb } else { ga };
        if g == f {
            continue;
        }
        if taken.is_none_or(|(narrowest, ..)| across < narrowest) {
            // Convex where the narrow face falls away from the other's
            // outward side.
            let convex = outward(curved, f, mid).is_some_and(|nf| into.dot(nf) < 0.0);
            taken = Some((across, n, [f, g], convex));
        }
    }
    let Some((_, n, [f, g], convex)) = taken else {
        return Ok(None);
    };
    // Faces that already meet along an edge close in a crease that runs on
    // as that edge, which is not asked: rounded on the copy, the round
    // would run along it too. So does a face on `g`'s plane meeting `f`,
    // which the copy merges with `g`.
    let plane = |face: usize, at: Point| {
        matches!(curved.faces[face].surface, SurfaceGeometry::Plane(_))
            .then(|| outward(curved, face, at))
            .flatten()
    };
    let g_at = curved.faces[g]
        .loops
        .iter()
        .flatten()
        .next()
        .map(|(x, _)| curved.points[&curved.edges[x].ends.0]);
    let meet = curved.faces[f].loops.iter().flatten().any(|(x, _)| {
        let on = faces_of(curved, *x);
        let at = curved.points[&curved.edges[x].ends.0];
        on.iter().filter(|o| **o != f).any(|&o| {
            o == g
                || g_at.is_some_and(|q| {
                    matches!((plane(o, at), plane(g, q)), (Some(no), Some(ng))
                        if no.dot(ng) > 0.0
                            && no.cross(ng).magnitude() <= tol.angular()
                            && ng.dot(at - q).abs() <= eps)
                })
        })
    });
    let clear = cleared(curved, n, [f, g], convex, radius, tol) == Clearance::Clear;
    Ok((!meet && clear).then_some((n, [f, g])))
}

/// What [`cleared`] reads of the ball rounding the crease two faces close
/// in once a narrow face is off.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Clearance {
    /// The ball reaches nothing that taking the face off changes.
    Clear,
    /// A corner of the face stands farther from the crease than its
    /// setback: a ball reaches past the face's far edge.
    Reached,
    /// The ball's axis comes within a radius of the face.
    Touched,
    /// Not read: the face is not one outline of straight edges, a face
    /// closing the crease is not a plane, or the two are parallel.
    Unread,
}

/// Whether the ball of `radius` rounding the crease `f` and `g` close in
/// once `n` is off reaches nothing that taking `n` off changes: every
/// corner of `n` within that crease's own setback of it, and the ball's
/// axis at least a radius from `n`. Both are read exactly on `n`'s
/// outline, `f` and `g` planes.
///
/// Taking `n` off changes the solid between `n`, `f`'s and `g`'s planes.
/// Where the crease stands beside the solid that is a sliver the copy
/// loses, open to the solid only across `g`'s plane carried on past `n`'s
/// far edge: a ball inside the solid reaches into it only where that edge
/// stands farther from the crease than the setback. Where the crease
/// stands off the solid the copy gains the sliver, and the round takes
/// back only what lies within its setback and outside its ball. The axis
/// cannot pass through `n` once its corners are within the setback: it
/// stands `radius / sin(half the crease's angle)` from the crease, farther
/// than the setback, and no point of `n` stands farther than a corner.
fn cleared(
    curved: &super::curved::Curved,
    n: usize,
    [f, g]: [usize; 2],
    convex: bool,
    radius: f64,
    tol: Tolerances,
) -> Clearance {
    let eps = tol.confusion();
    let [ring] = &curved.faces[n].loops[..] else {
        return Clearance::Unread;
    };
    let mut corners: Vec<Point> = Vec::with_capacity(ring.len());
    for (e, forward) in ring {
        let c = &curved.edges[e];
        if !matches!(c.curve, Curve::Line(_)) {
            return Clearance::Unread;
        }
        corners.push(curved.points[if *forward { &c.ends.0 } else { &c.ends.1 }]);
    }
    let on = |face: usize| -> Option<(Vector, f64)> {
        if !matches!(curved.faces[face].surface, SurfaceGeometry::Plane(_)) {
            return None;
        }
        let (e, _) = curved.faces[face].loops.first()?.first()?;
        let at = curved.points[&curved.edges[e].ends.0];
        let normal = outward(curved, face, at)?;
        Some((normal, normal.dot(at - Point::ORIGIN)))
    };
    let (Some((nf, df)), Some((ng, dg))) = (on(f), on(g)) else {
        return Clearance::Unread;
    };
    let line = nf.cross(ng);
    let sine = line.magnitude();
    if sine <= tol.angular() {
        return Clearance::Unread;
    }
    let line = line / sine;
    // The crease: on both planes, square to the line through the origin.
    let p = Point::ORIGIN + (ng.cross(line) * df + line.cross(nf) * dg) / nf.dot(ng.cross(line));
    let cosine = nf.dot(ng).clamp(-1.0, 1.0);
    let setback = radius * (0.5 * cosine.acos()).tan();
    let off = |x: Point| {
        let d = x - p;
        (d - line * d.dot(line)).magnitude()
    };
    if corners.iter().any(|x| off(*x) > setback + eps) {
        return Clearance::Reached;
    }
    // The ball's axis: a radius off both planes, inside a convex crease,
    // outside a concave one. Its distance from each of `n`'s edges, square
    // to the axis.
    let side = if convex { -radius } else { radius };
    let axis = p + (nf + ng) * (side / (1.0 + cosine));
    let from_axis = |x: Vector| x - line * x.dot(line);
    let near = corners
        .iter()
        .zip(corners.iter().cycle().skip(1))
        .map(|(a, b)| {
            let (w, u) = (from_axis(*a - axis), from_axis(*b - *a));
            let uu = u.dot(u);
            let t = if uu > 0.0 {
                (-w.dot(u) / uu).clamp(0.0, 1.0)
            } else {
                0.0
            };
            (w + u * t).magnitude()
        })
        .fold(f64::INFINITY, f64::min);
    if near < radius - eps {
        return Clearance::Touched;
    }
    Clearance::Clear
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]
    use super::{Clearance, cleared, rounds};
    use crate::engine::curved::{Curved, read};
    use crate::engine::trimmed::faces_of;
    use ogeom_core::Tolerances;
    use ogeom_geom::SurfaceGeometry;
    use ogeom_math::{Direction, Point, Vector};
    use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

    const T: Tolerances = Tolerances::millimetres();

    /// A unit-deep prism over the plan `points`, counter-clockwise.
    fn prism(m: &mut Model, points: &[[f64; 2]]) -> Shape {
        let pts: Vec<Point> = points.iter().map(|p| Point::new(p[0], p[1], 0.0)).collect();
        let wire = ogeom_algo::make_polygon(m, &pts, true, T).unwrap().shape;
        let plane: SurfaceGeometry = ogeom_geom::PlaneSurface::over(
            ogeom_math::Plane::through(Point::ORIGIN, Direction::Z),
            (-1e3, 1e3),
            (-1e3, 1e3),
        )
        .unwrap()
        .into();
        let face = ogeom_algo::make_face(m, plane, &[wire], T).unwrap().shape;
        let made = ogeom_algo::make_prism(m, &face, Vector::new(0.0, 0.0, 1.0), T)
            .unwrap()
            .shape;
        let solid = explore_unique(m, &made, ShapeType::Solid)
            .unwrap()
            .into_iter()
            .next()
            .unwrap_or(made);
        // The far end is the profile moved: read with that placement baked.
        ogeom_algo::baked_where_placed(m, &solid, T).unwrap().shape
    }

    /// The side face of the prism standing on the plan edge from `a` to `b`.
    fn side(curved: &Curved, a: [f64; 2], b: [f64; 2]) -> usize {
        let at = |p: [f64; 2]| Point::new(p[0], p[1], 0.0);
        let (pa, pb) = (at(a), at(b));
        let edge = *curved
            .edges
            .iter()
            .find(|(_, c)| {
                let (p, q) = (curved.points[&c.ends.0], curved.points[&c.ends.1]);
                (p.distance(pa) < 1e-9 && q.distance(pb) < 1e-9)
                    || (p.distance(pb) < 1e-9 && q.distance(pa) < 1e-9)
            })
            .unwrap()
            .0;
        faces_of(curved, edge)
            .into_iter()
            .find(|f| {
                let SurfaceGeometry::Plane(plane) = &curved.faces[*f].surface else {
                    return false;
                };
                plane.plane().normal().vector().z.abs() < 1e-9
            })
            .unwrap()
    }

    /// A unit square's corner at the origin chamfered `c` down each side,
    /// rounded 1 as the crease the square's sides close in: the setback is
    /// 1 and the ball's axis stands at (1, 1), `(2 - c) / sqrt 2` from the
    /// chamfer. Clear at 0.25; touched by the ball at 0.8, its corners
    /// still within the setback; reached past the setback at 1.2.
    #[test]
    fn each_clearance_is_read_on_a_chamfered_corner() {
        for (c, want) in [
            (0.25, Clearance::Clear),
            (0.8, Clearance::Touched),
            (1.2, Clearance::Reached),
        ] {
            let mut m = Model::new();
            let plan = [[c, 0.0], [3.0, 0.0], [3.0, 3.0], [0.0, 3.0], [0.0, c]];
            let solid = prism(&mut m, &plan);
            let curved = read(&m, &solid, T).unwrap().unwrap();
            let (f, n, g) = (
                side(&curved, plan[0], plan[1]),
                side(&curved, plan[4], plan[0]),
                side(&curved, plan[3], plan[4]),
            );
            assert_eq!(
                cleared(&curved, n, [f, g], true, 1.0, T),
                want,
                "chamfer {c}"
            );
        }
    }

    /// A 20 degree knife whose narrow face ends at a reflex corner, the face
    /// past it turning `turn` degrees from the wide face. The route takes the
    /// narrow face off only where its corners, the knife's and the reflex
    /// one, stand within the crease's setback, `0.2 tan(turn / 2)`: at 78
    /// degrees (0.152 and 0.052 against 0.162), not at 30 (0.230 and 0.103
    /// against 0.054), where a ball reaches past the reflex corner.
    #[test]
    fn the_route_declines_a_knife_a_ball_reaches_past() {
        let r = 0.2;
        let (s20, c20) = 20f64.to_radians().sin_cos();
        let b = [0.15 * c20, 0.15 * s20];
        for (turn, taken) in [(30.0_f64, false), (78.0, true)] {
            let (st, ct) = turn.to_radians().sin_cos();
            let d = [b[0] - 2.0 * ct, b[1] + 2.0 * st];
            let plan = [[0.0, 0.0], [3.0, 0.0], [3.0, 3.0], [d[0], 3.0], d, b];
            let mut m = Model::new();
            let solid = prism(&mut m, &plan);
            let knife = explore_unique(&m, &solid, ShapeType::Edge)
                .unwrap()
                .into_iter()
                .find(|e| {
                    let (p, q) = ogeom_algo::edge_vertices(&m, e).unwrap().unwrap();
                    let at = |v: &Shape| {
                        let d = m.node(v).unwrap().data().as_vertex().unwrap().point;
                        v.transform(m.datums()).unwrap().apply(d)
                    };
                    at(&p).x.abs() < 1e-9
                        && at(&p).y.abs() < 1e-9
                        && at(&q).x.abs() < 1e-9
                        && at(&q).y.abs() < 1e-9
                })
                .unwrap();
            let got = rounds(
                &mut m,
                &solid,
                &[(knife, r)],
                crate::fillet::rounds_by_plain_engine,
                T,
            )
            .unwrap();
            assert_eq!(got.is_some(), taken, "turn {turn}");
        }
    }
}
