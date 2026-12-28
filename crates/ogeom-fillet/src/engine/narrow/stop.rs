//! The corner where the ball stops (ADR 0001, amendment "the ball stopped
//! against both walls"): a corner face tighter than the radius between two
//! planar walls that are neither parallel nor in line. The ball resting on
//! the floor cannot roll round the corner face, so it rolls along each wall
//! until it touches the other wall's plane too, and stops there. Its centre
//! `c` stands the radius `r` above the floor and from both walls' planes.
//!
//! In plan, the kite `K` has corners `V` (where the walls' planes meet),
//! the foot `Fa` of `c` on the first wall, `c` itself and the foot `Fb` on
//! the second; its angles are square at the feet, `theta` (the walls'
//! angle) at `V` and `pi - theta` at `c`. Nothing reaches the part of the
//! prism `K x [floor, floor + r]` the ball leaves, so the fill there is
//! that prism less the ball, cut to the air: its faces are the sphere and
//! a flat shelf at the height of the ball's centre, where the corner face
//! stands back from the ball's equator. Each wall's straight band runs from
//! the plane through `c` square to its wall on, so the fill is the bands'
//! union with the corner's piece.
//!
//! A ball tangent to the corner face (`r` equal to a tangent arc's radius)
//! is the sphere corner of a rim's round at its wall's radius, so the fill
//! is continuous as the radius passes the arc's.

use core::f64::consts::FRAC_1_SQRT_2;

use ogeom_algo::HalfSpaces;
use ogeom_core::{OgeomResult, Tolerances, ogeom_bail};
use ogeom_geom::{PlaneSurface, SurfaceGeometry};
use ogeom_math::{Aabb, Direction, Frame, Plane, Point, Vector};
use ogeom_topo::{Model, Shape};

use super::super::Id;
use super::super::curved::Curved;
use super::{padded, round_faces};

/// A corner where the ball stops against both walls.
#[derive(Debug, Clone)]
pub(super) struct Stop {
    /// The corner face's rim edge.
    pub(super) edge: Id,
    /// The corner face, and the walls before and after it.
    pub(super) faces: [usize; 3],
    /// The ball's centre.
    pub(super) centre: Point,
    /// The kite's corners on the floor: where the walls' planes meet, the
    /// foot on the first wall, the centre's foot, the foot on the second.
    pub(super) kite: [Point; 4],
    /// The walls' normals into the air.
    pub(super) inward: [Vector; 2],
    /// How far along each wall, from the corner face's end, the ball
    /// touches it.
    pub(super) along: [f64; 2],
    /// How far the corner's piece stands behind the walls and under the
    /// floor, so none of its faces lies on the solid's own.
    pub(super) back: f64,
}

/// The ball resting on the floor (`up` its normal into the air) against
/// two walls: the first through `pa` with normal `na` into the air, the
/// second through `pb` with `nb`, each running on from that point along
/// `da` and `db`. `None` where the walls are parallel, or a foot falls
/// within the confusion distance of the corner face's end or behind it.
pub(super) fn ball(
    (pa, na, da): (Point, Vector, Vector),
    (pb, nb, db): (Point, Vector, Vector),
    up: Vector,
    r: f64,
    tol: Tolerances,
) -> Option<(Point, [Point; 4], [f64; 2])> {
    let (eps, ang) = (tol.confusion(), tol.angular());
    let cos = na.dot(nb);
    if cos <= -1.0 + ang || cos >= 1.0 - ang {
        return None;
    }
    // In the floor's plane through `pa`: `x = alpha na + beta m`, with
    // `m = up x na`, solves `na . x = r` and `nb . (pa + x - pb) = r`.
    let m = up.cross(na);
    let den = nb.dot(m);
    let beta = (r + nb.dot(pb - pa) - r * cos) / den;
    let foot = pa + na * r + m * beta;
    let fa = foot - na * r;
    let fb = foot - nb * r;
    let v = pa + m * (nb.dot(pb - pa) / den);
    let (ta, tb) = ((fa - pa).dot(da), (fb - pb).dot(db));
    // The walls run on away from their meeting point, the feet past the
    // corner face's ends.
    if ta <= eps || tb <= eps || (v - pa).dot(da) >= 0.0 || (v - pb).dot(db) >= 0.0 {
        return None;
    }
    Some((foot + up * r, [v, fa, foot, fb], [ta, tb]))
}

impl Stop {
    /// The centre's foot on the floor.
    fn foot(&self, up: Vector, r: f64) -> Point {
        self.centre - up * r
    }

    /// The kite moved out behind both walls by `s`, its corners in turn
    /// anticlockwise about `up`.
    fn grown(&self, up: Vector, s: f64) -> [Point; 4] {
        let [na, nb] = self.inward;
        let [v, fa, c, fb] = self.kite;
        let w = (na + nb) * (-s / (1.0 + na.dot(nb)));
        let mut pts = [v + w, fa - na * s, c, fb - nb * s];
        let turn = (pts[1] - pts[0]).cross(pts[3] - pts[0]).dot(up);
        if turn < 0.0 {
            pts.reverse();
        }
        pts
    }

    /// The region outside the corner's piece grown behind the walls and
    /// under the floor by `s`: under it, over it, or past any side of the
    /// grown kite.
    fn outside(&self, up: Vector, r: f64, s: f64) -> HalfSpaces {
        let pts = self.grown(up, s);
        let mut pieces = vec![
            HalfSpaces::Below {
                normal: up,
                at: pts[0] - up * s,
            },
            HalfSpaces::Below {
                normal: -up,
                at: pts[0] + up * r,
            },
        ];
        for k in 0..4 {
            let (a, b) = (pts[k], pts[(k + 1) % 4]);
            let side = b - a;
            // Anticlockwise about `up`, the kite lies left of each side.
            let out = side.cross(up) / side.magnitude();
            pieces.push(HalfSpaces::Below {
                normal: -out,
                at: a,
            });
        }
        HalfSpaces::Any(pieces)
    }

    /// The box of the corner's piece grown by `s`, padded by `margin`.
    fn room(&self, up: Vector, r: f64, s: f64, margin: f64) -> Option<Aabb> {
        let pts = self.grown(up, s);
        let mut all = Vec::with_capacity(8);
        for p in pts {
            all.push(p - up * s);
            all.push(p + up * r);
        }
        padded(&all, margin)
    }
}

/// What the stopped ball meets.
pub(super) enum Met {
    /// Nothing but the floor and its two walls.
    Nothing,
    /// Another wall of the passage: the walls stand closer than the ball,
    /// so no ball stops there and the bands meet as in any narrow passage.
    Wall,
}

/// Whether the ball stands clear of every face of the solid but the floor
/// and the two walls it touches, each face proved outside the open ball by
/// its surface's hull. A face may touch it: beside a corner arc tangent to
/// both walls the ball passes the arc's ends `sqrt(r^2 + d^2) - r` off, `d`
/// how far its feet stand past them.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction), by
/// name, where the ball enters the corner face or a face that is not a
/// wall of the passage, or passes one too close to be proved clear of it;
/// as reading the faces.
pub(super) fn ball_clear(
    model: &Model,
    curved: &Curved,
    stop: &Stop,
    floor: usize,
    walls: &[usize],
    r: f64,
    tol: Tolerances,
) -> OgeomResult<Met> {
    let fit = crate::marched::band_fit_target(tol);
    let c = stop.centre;
    let h = Vector::new(r, r, r);
    let Some(room) = padded(&[c - h, c + h], 2.0 * fit + tol.confusion() * 10.0) else {
        return Ok(Met::Wall);
    };
    let outside = HalfSpaces::Ball {
        centre: c,
        radius: r,
        inside: false,
    }
    .shrunk(fit);
    let mut met = Met::Nothing;
    for (fi, face) in curved.faces.iter().enumerate() {
        if fi == floor || fi == stop.faces[1] || fi == stop.faces[2] {
            continue;
        }
        if !room.intersects(&ogeom_algo::shape_bounds(model, &face.shape, tol)?) {
            continue;
        }
        let Err(unproved) =
            ogeom_algo::certify_face_within(model, &face.shape, &outside, fit, tol)?
        else {
            continue;
        };
        if fi != stop.faces[0] && walls.contains(&fi) {
            met = Met::Wall;
            continue;
        }
        let what = if fi == stop.faces[0] {
            "the corner face"
        } else {
            "another face of the solid"
        };
        // A point of the face found inside the ball meets it; otherwise the
        // proof ran out of halvings where the face passes too close to it
        // to tell, as beside a corner arc's ends a hair inside the feet.
        let how = if unproved.found {
            format!("meets {what}")
        } else if fi == stop.faces[0] {
            format!(
                "is not proved clear of {what} by its surface's hull: it passes the corner \
                 face's ends {:.3e} off, too close to tell from touching",
                stop.along
                    .iter()
                    .map(|d| r.hypot(*d) - r)
                    .fold(f64::INFINITY, f64::min)
            )
        } else {
            format!(
                "is not proved clear of {what} by its surface's hull: the face passes too \
                 close to the ball to tell from touching"
            )
        };
        ogeom_bail!(
            Construction,
            "a round of radius {r} stops against both walls at a corner face tighter than \
             the radius, its ball centred at ({:.6}, {:.6}, {:.6}), and that ball {how}: \
             the corner where it stops is not built; see docs/CAPABILITIES.md, \
             fillet.edge-blends",
            c.x,
            c.y,
            c.z
        );
    }
    Ok(met)
}

/// The standoff behind the walls and under the floor at which the corner's
/// piece, so grown, holds no face of the solid but the floor, the two
/// walls and the corner face, each proved by its surface's hull, and a
/// point of it under the floor is in the solid. Then all of it behind the
/// walls or under the floor is in the solid: no face crosses that part.
/// `None` where neither a quarter nor a twentieth of the radius is clear.
///
/// # Errors
///
/// As reading the faces and classifying the point.
#[allow(clippy::too_many_arguments, reason = "the stop as `stops` reads it")]
pub(super) fn room(
    model: &Model,
    solid: &Shape,
    curved: &Curved,
    stop: &Stop,
    floor: usize,
    up: Vector,
    r: f64,
    tol: Tolerances,
) -> OgeomResult<Option<f64>> {
    let fit = crate::marched::band_fit_target(tol);
    for s in [0.25 * r, 0.05 * r] {
        if s <= 2.0 * fit {
            continue;
        }
        let Some(room) = stop.room(up, r, s, 2.0 * fit + tol.confusion() * 10.0) else {
            continue;
        };
        let outside = stop.outside(up, r, s).shrunk(2.0 * fit);
        let mut clear = true;
        for (fi, face) in curved.faces.iter().enumerate() {
            if fi == floor || stop.faces.contains(&fi) {
                continue;
            }
            if !room.intersects(&ogeom_algo::shape_bounds(model, &face.shape, tol)?) {
                continue;
            }
            if ogeom_algo::certify_face_within(model, &face.shape, &outside, fit, tol)?.is_err() {
                clear = false;
                break;
            }
        }
        if !clear {
            continue;
        }
        let pts = stop.grown(up, s);
        let mid = Point::new(
            0.25 * (pts[0].x + pts[1].x + pts[2].x + pts[3].x),
            0.25 * (pts[0].y + pts[1].y + pts[2].y + pts[3].y),
            0.25 * (pts[0].z + pts[1].z + pts[2].z + pts[3].z),
        ) - up * (0.5 * s);
        if ogeom_algo::classify_in_solid_exact(model, solid, mid, tol)?
            == ogeom_algo::Containment::In
        {
            return Ok(Some(s));
        }
    }
    Ok(None)
}

/// The corner's piece: the kite grown behind the walls by the standoff,
/// from the standoff under the floor up to the ball's centre, less the
/// ball; the solid and its faces on the sphere and on the shelf. `None`
/// where the boolean refuses.
///
/// # Errors
///
/// As building the prism and the ball.
pub(super) fn piece(
    model: &mut Model,
    stop: &Stop,
    up: Vector,
    r: f64,
    tol: Tolerances,
) -> OgeomResult<Option<(Shape, Vec<Shape>)>> {
    let s = stop.back;
    let pts = stop.grown(up, s).map(|p| p - up * s);
    let wire = ogeom_algo::make_polygon(model, &pts, true, tol)?.shape;
    let along = pts[1] - pts[0];
    let plane = PlaneSurface::new(Plane::new(Frame::new(
        pts[0],
        Direction::new(up, tol)?,
        Direction::new(along, tol)?,
        tol,
    )?));
    let face = ogeom_algo::make_face(model, SurfaceGeometry::Plane(plane), &[wire], tol)?.shape;
    let prism = ogeom_algo::make_prism(model, &face, up * (r + s), tol)?.shape;
    // The sphere's poles off every edge of the piece and of the solid: its
    // axis leans from `up` toward the kite's far corner by half a right
    // angle, so its lower pole lies inside the kite above the floor, within
    // the sphere's own face, which a degenerate edge there closes.
    let toward = stop.kite[0] - stop.foot(up, r);
    let toward = toward / toward.magnitude();
    let z = (up - toward) * FRAC_1_SQRT_2;
    let x = (up + toward) * FRAC_1_SQRT_2;
    let frame = Frame::new(
        stop.centre,
        Direction::new(z, tol)?,
        Direction::new(x, tol)?,
        tol,
    )?;
    let ball = ogeom_algo::make_sphere(model, frame, r, tol)?.shape;
    let tool = match ogeom_bool::cut(model, &prism, &ball, tol) {
        Ok(cut) => cut.shape,
        Err(e @ ogeom_core::OgeomError::Cancelled) => return Err(e),
        Err(_) => return Ok(None),
    };
    let (eps, ang) = (tol.confusion(), tol.angular());
    let shelf = stop.centre;
    let faces = round_faces(model, &tool, |g| match g {
        SurfaceGeometry::Sphere(_) => true,
        SurfaceGeometry::Plane(p) => {
            let n = p.plane().normal().vector();
            n.cross(up).magnitude() <= ang
                && (p.plane().frame().origin() - shelf).dot(up).abs() <= eps
        }
        _ => false,
    })?;
    if faces.is_empty() {
        return Ok(None);
    }
    Ok(Some((tool, faces)))
}
