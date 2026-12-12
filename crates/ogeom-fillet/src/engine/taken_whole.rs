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
//! crease is rounded there by the engine, and the solid less the rounded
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
    Ok((!meet && cleared(curved, n, [f, g], convex, radius, tol)).then_some((n, [f, g])))
}

/// Whether the ball of `radius` rounding the crease `f` and `g` close in
/// once `n` is off reaches nothing that taking `n` off changes: every
/// corner of `n` within that crease's own setback of it, and the round's
/// axis at least a radius from `n`.
///
/// Taking `n` off changes the solid between `n`, `f`'s and `g`'s planes.
/// Where the crease stands beside the solid that is a sliver the copy
/// loses, open to the solid only across the plane carried on past `n`'s far
/// edge: a ball inside the solid reaches into it across that plane exactly
/// where the far edge stands farther from the crease than the setback.
/// Where the crease stands off the solid the copy gains the sliver, and the
/// round takes back only what lies within its setback and outside its
/// ball. `false` where `n` is not one outline of straight edges, or `f` and
/// `g` are parallel.
fn cleared(
    curved: &super::curved::Curved,
    n: usize,
    [f, g]: [usize; 2],
    convex: bool,
    radius: f64,
    tol: Tolerances,
) -> bool {
    let eps = tol.confusion();
    let [ring] = &curved.faces[n].loops[..] else {
        return false;
    };
    let mut corners: Vec<Point> = Vec::with_capacity(ring.len());
    for (e, forward) in ring {
        let c = &curved.edges[e];
        if !matches!(c.curve, Curve::Line(_)) {
            return false;
        }
        corners.push(curved.points[if *forward { &c.ends.0 } else { &c.ends.1 }]);
    }
    let on = |face: usize| -> Option<(Vector, f64)> {
        let (e, _) = curved.faces[face].loops.first()?.first()?;
        let at = curved.points[&curved.edges[e].ends.0];
        let normal = outward(curved, face, at)?;
        Some((normal, normal.dot(at - Point::ORIGIN)))
    };
    let (Some((nf, df)), Some((ng, dg)), Some(&first)) = (on(f), on(g), corners.first()) else {
        return false;
    };
    let Some(nn) = outward(curved, n, first) else {
        return false;
    };
    let line = nf.cross(ng);
    let sine = line.magnitude();
    if sine <= tol.angular() {
        return false;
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
        return false;
    }
    // The round's axis: a radius off both planes, inside a convex crease,
    // outside a concave one.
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
        return false;
    }
    // The axis through `n`'s inside, clear of its edges.
    let across = line.dot(nn);
    if across.abs() > tol.angular() {
        let hit = axis + line * (nn.dot(first - axis) / across);
        let u = {
            let d = first - hit;
            let d = d - nn * d.dot(nn);
            if d.magnitude() > eps {
                d / d.magnitude()
            } else {
                return false;
            }
        };
        let v = nn.cross(u);
        let plan: Vec<(f64, f64)> = corners
            .iter()
            .map(|x| ((*x - hit).dot(u), (*x - hit).dot(v)))
            .collect();
        let crossings = plan
            .iter()
            .zip(plan.iter().cycle().skip(1))
            .filter(|((x0, y0), (x1, y1))| {
                (*y0 > 0.0) != (*y1 > 0.0) && x0 + (x1 - x0) * (-y0 / (y1 - y0)) > 0.0
            })
            .count();
        if crossings % 2 == 1 {
            return false;
        }
    }
    true
}
