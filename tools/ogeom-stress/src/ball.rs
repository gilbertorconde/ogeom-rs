//! The rolling ball read against a round of straight edges between planes,
//! from the part before the round and nothing the blend itself reports.
//!
//! Where an edge's two planes are the only faces near a station of it, the
//! ball of the round's radius rests on both planes there and nothing else
//! can bear on it, so any construction the round may take answers the
//! same: the arc between the contacts is on the result's boundary, the
//! spandrel between the arc and the edge changed sides (cut off a convex
//! edge, filled in a concave one), and the ball's inside past the arc did
//! not. Away from every rounded edge nothing changed sides at all.

use ogeom::algo::{Containment, PointDistance, classify_in_solid_exact};
use ogeom::geom::{Curve3d as _, Surface as _, Transformable as _};
use ogeom::math::{Point, Vector};
use ogeom::topo::{Model, Shape, ShapeType, explore_unique};

use crate::{Rng, T};

/// Stations read along each rounded edge.
const STATIONS: usize = 7;

/// Points of the part away from the rounds read on both sides.
const FAR_POINTS: usize = 24;

/// Wedges narrower than this, or flatter than its supplement, are not read
/// at their stations: the ball's seat runs far from the edge, or the
/// spandrel is too thin to stand a point in. They still bound how far the
/// rounds reach.
const LEAST_WEDGE: f64 = 0.26;

/// A rounded edge as the part states it: a segment between two planes.
struct Wedge {
    from: Point,
    to: Point,
    along: Vector,
    /// In each plane, square to the edge.
    across: [Vector; 2],
    /// The faces on either side.
    faces: [usize; 2],
    /// How far the ball at any station reaches from the edge, whichever
    /// side of the planes the material takes.
    reach: f64,
}

/// What the ball found: the stations it read, or the first point on the
/// wrong side.
pub(crate) enum Reading {
    Held {
        stations: usize,
    },
    Contradicted(String),
    /// An edge that is no straight line between two planes: the round's
    /// reach cannot be bounded here.
    Unread,
}

pub(crate) fn rolling_ball(
    model: &Model,
    before: &Shape,
    after: &Shape,
    edges: &[Shape],
    radius: f64,
    rng: &mut Rng,
) -> Reading {
    let Ok(faces) = explore_unique(model, before, ShapeType::Face) else {
        return Reading::Unread;
    };
    let mut wedges = Vec::new();
    for e in edges {
        match wedge(model, before, &faces, e, radius) {
            Some(w) => wedges.push(w),
            None => return Reading::Unread,
        }
    }
    let farthest = wedges.iter().map(|w| w.reach).fold(0.0, f64::max);
    let Ok(measures) = faces
        .iter()
        .map(|f| PointDistance::of(model, f, T))
        .collect::<Result<Vec<_>, _>>()
    else {
        return Reading::Unread;
    };
    let side = |shape: &Shape, p: Point| classify_in_solid_exact(model, shape, p, T).ok();
    let mut stations = 0;
    for (index, w) in wedges.iter().enumerate() {
        for k in 0..STATIONS {
            let t = (k as f64 + 0.5) / STATIONS as f64;
            let p = w.from + (w.to - w.from) * t;
            let clear = measures.iter().enumerate().all(|(i, m)| {
                w.faces.contains(&i)
                    || m.nearest(model, p, T)
                        .is_ok_and(|(d, _)| d > w.reach + farthest + 1e-3)
            });
            if !clear {
                continue;
            }
            match station(w, p, radius, &|q| side(before, q), &|q| side(after, q)) {
                Some(Ok(())) => stations += 1,
                Some(Err(why)) => {
                    return Reading::Contradicted(format!("edge {index} at {t:.3}: {why}"));
                }
                None => {}
            }
        }
    }
    let Ok(bounds) = ogeom::algo::shape_bounds(model, before, T) else {
        return Reading::Held { stations };
    };
    let (Some(low), Some(high)) = (bounds.low(), bounds.high()) else {
        return Reading::Held { stations };
    };
    let keep_off = 2.0 * (farthest + radius);
    for _ in 0..FAR_POINTS {
        let p = Point::new(
            rng.range(low.x, high.x),
            rng.range(low.y, high.y),
            rng.range(low.z, high.z),
        );
        if wedges.iter().any(|w| to_segment(p, w) <= keep_off) {
            continue;
        }
        let (Some(was), Some(is)) = (side(before, p), side(after, p)) else {
            continue;
        };
        if was != Containment::On && is != Containment::On && was != is {
            return Reading::Contradicted(format!(
                "{p:?}, {keep_off:.3} from every rounded edge, went from {was:?} to {is:?}"
            ));
        }
    }
    Reading::Held { stations }
}

/// The edge as a segment between the planes of its two faces, or nothing
/// when it is not one.
fn wedge(
    model: &Model,
    solid: &Shape,
    faces: &[Shape],
    edge: &Shape,
    radius: f64,
) -> Option<Wedge> {
    let (curve, range) = ogeom::algo::placed_edge_curve(model, edge, T).ok()??;
    let from = curve.point_at(range.0, T).ok()?;
    let to = curve.point_at(range.1, T).ok()?;
    let mid = curve.point_at(f64::midpoint(range.0, range.1), T).ok()?;
    let along = (to - from).normalized(T).ok()?;
    let off = (mid - from) - along * (mid - from).dot(along);
    if off.magnitude() > T.confusion() {
        return None;
    }
    let mut beside = ogeom::topo::ancestors_of(model, solid, edge, ShapeType::Face).ok()?;
    beside.sort_unstable_by_key(Shape::node);
    beside.dedup_by_key(|f| f.node());
    let [a, b] = beside.as_slice() else {
        return None;
    };
    let normal = |face: &Shape| -> Option<Vector> {
        let data = model.node(face)?.data().as_face()?;
        let surface = model.geometry().surface(data.surface)?.clone();
        let placed = surface
            .transformed(&face.transform(model.datums()).ok()?, T)
            .ok()?;
        if !matches!(placed, ogeom::geom::SurfaceGeometry::Plane(_)) {
            return None;
        }
        Some(placed.normal_at(0.0, 0.0, T).ok()?.vector())
    };
    let across = [
        along.cross(normal(a)?).normalized(T).ok()?,
        along.cross(normal(b)?).normalized(T).ok()?,
    ];
    let angle = across[0].dot(across[1]).abs().clamp(0.0, 1.0).acos();
    if angle < T.angular() {
        return None;
    }
    let index = |f: &Shape| faces.iter().position(|g| g.node() == f.node());
    Some(Wedge {
        from,
        to,
        along,
        across,
        faces: [index(a)?, index(b)?],
        reach: radius / (angle / 2.0).sin() + radius,
    })
}

/// The ball at station `p` of a wedge whose planes are the only faces near
/// it: nothing when the part's side of the wedge cannot be read there,
/// else whether the result has the arc, the spandrel and the ball's inside
/// where the ball puts them.
fn station(
    w: &Wedge,
    p: Point,
    radius: f64,
    before: &dyn Fn(Point) -> Option<Containment>,
    after: &dyn Fn(Point) -> Option<Containment>,
) -> Option<Result<(), String>> {
    let probe = radius * 0.2;
    let mut inside = Vec::new();
    for s0 in [1.0, -1.0] {
        for s1 in [1.0, -1.0] {
            let q = (w.across[0] * s0 + w.across[1] * s1).normalized(T).ok()?;
            match before(p + q * probe)? {
                Containment::In => inside.push((s0, s1)),
                Containment::Out => {}
                Containment::On => return None,
            }
        }
    }
    // A convex edge has one quarter of material, a concave one three: the
    // wedge the ball sits in is the lone one either way.
    let (convex, (s0, s1)) = match inside.len() {
        1 => (true, inside[0]),
        3 => {
            let all = [(1.0, 1.0), (1.0, -1.0), (-1.0, 1.0), (-1.0, -1.0)];
            (false, *all.iter().find(|q| !inside.contains(q))?)
        }
        _ => return None,
    };
    let (a, b) = (w.across[0] * s0, w.across[1] * s1);
    let wedge = a.dot(b).clamp(-1.0, 1.0).acos();
    if !(LEAST_WEDGE..=core::f64::consts::PI - LEAST_WEDGE).contains(&wedge) {
        return None;
    }
    let bisector = (a + b).normalized(T).ok()?;
    let centre = p + bisector * (radius / (wedge / 2.0).sin());
    let gap = centre.distance(p) - radius;
    let touch = radius / (wedge / 2.0).tan();
    let (ta, tb) = (p + a * touch, p + b * touch);
    let material = if convex {
        Containment::In
    } else {
        Containment::Out
    };
    let air = if convex {
        Containment::Out
    } else {
        Containment::In
    };
    let mut want = vec![
        ("the spandrel", p + bisector * (gap / 2.0), air),
        (
            "past the arc",
            p + bisector * (gap + radius / 4.0),
            material,
        ),
    ];
    for l in [0.25, 0.5, 0.75] {
        let r = ((ta - centre) * l + (tb - centre) * (1.0 - l))
            .normalized(T)
            .ok()?;
        want.push(("the arc", centre + r * radius, Containment::On));
    }
    for (what, q, side) in want {
        let got = after(q)?;
        if got != side {
            return Some(Err(format!(
                "{what} at {q:?} is {got:?}, the ball puts it {side:?} ({} edge, wedge {:.1} deg, along {:?})",
                if convex { "convex" } else { "concave" },
                wedge.to_degrees(),
                w.along,
            )));
        }
    }
    Some(Ok(()))
}

/// The distance from `p` to a wedge's edge segment.
fn to_segment(p: Point, w: &Wedge) -> f64 {
    let length = w.from.distance(w.to);
    let t = (p - w.from).dot(w.along).clamp(0.0, length);
    p.distance(w.from + w.along * t)
}
