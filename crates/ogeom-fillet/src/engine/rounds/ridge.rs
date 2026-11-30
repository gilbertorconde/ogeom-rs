//! The ridge vertex of four planes and the ball touching a vertex's faces.

use super::*;

/// The length of a seat's edge.
/// A convex vertex of four planes rounded at one radius on every edge
/// where no one ball touches all four faces but one touches three at each
/// end of a ridge: the faces either side of the ridge and the two caps, in
/// the vertex's round order `A, B, C, D`, and each cap's ball, its centre
/// and its feet on `A`, the cap and `C`.
pub(super) struct Ridge {
    pub(super) faces: [usize; 4],
    pub(super) balls: [(Point, [Point; 3]); 2],
}

impl Ridge {
    /// Which ball an edge's strip ends on: the one of the cap it bounds.
    pub(super) fn ball_of(&self, seat: &Seat) -> Option<usize> {
        if seat.faces.contains(&self.faces[1]) {
            Some(0)
        } else if seat.faces.contains(&self.faces[3]) {
            Some(1)
        } else {
            None
        }
    }

    /// Ball `k`'s foot on face `f`, where it touches `f`.
    pub(super) fn foot(&self, k: usize, f: usize) -> Option<Point> {
        let (_, feet) = self.balls[k];
        if f == self.faces[0] {
            Some(feet[0])
        } else if f == self.faces[1 + 2 * k] {
            Some(feet[1])
        } else if f == self.faces[2] {
            Some(feet[2])
        } else {
            None
        }
    }
}

/// The [`Ridge`] at `v`, whose faces `round` are four, rounded convex at
/// `radius`: of the two ways to pair the faces opposite, the one where the
/// ball touching a pair and the cap between them stands clear of the other
/// cap at each end, apart from the other ball, its feet on the caps their
/// setback corners and on the pair within their faces. `None` where
/// neither pairing does.
pub(super) fn ridge_at(
    planar: &Planar,
    round: &[usize],
    v: Id,
    radius: f64,
    corners: &FastMap<(usize, Id), Point>,
    reach: f64,
    tol: Tolerances,
) -> Option<Ridge> {
    let [r0, r1, r2, r3] = round[..] else {
        return None;
    };
    let plane = |f: usize| (planar.faces[f].normal, planar.points[&v]);
    let inside = |centre: Point, f: usize| {
        (centre - planar.points[&v]).dot(planar.faces[f].normal) <= -radius + reach
    };
    for faces in [[r0, r1, r2, r3], [r1, r2, r3, r0]] {
        let [a, b, c, d] = faces;
        let ball = |cap: usize| {
            crate::round::sphere::corner_ball([plane(a), plane(cap), plane(c)], radius, true, tol)
        };
        let (Some((at_b, on_b)), Some((at_d, on_d))) = (ball(b), ball(d)) else {
            continue;
        };
        if at_b.distance(at_d) <= reach || !inside(at_b, d) || !inside(at_d, b) {
            continue;
        }
        let (Some(corner_b), Some(corner_d)) = (corners.get(&(b, v)), corners.get(&(d, v))) else {
            continue;
        };
        if on_b[1].distance(*corner_b) > reach || on_d[1].distance(*corner_d) > reach {
            continue;
        }
        let within = [on_b[0], on_d[0]]
            .iter()
            .all(|p| within_face(planar, a, *p, reach))
            && [on_b[2], on_d[2]]
                .iter()
                .all(|p| within_face(planar, c, *p, reach));
        if within {
            return Some(Ridge {
                faces,
                balls: [(at_b, on_b), (at_d, on_d)],
            });
        }
    }
    None
}

/// The ball of `radius` touching the planes of the faces `round` vertex
/// `v` (inside a convex vertex's material, in a concave one's open corner),
/// found from the first three: its centre and its foot on each face's
/// plane, in turn. `None` where the first three planes meet in no single
/// point; a foot off its plane where the ball misses that face.
pub(super) fn one_ball(
    planar: &Planar,
    round: &[usize],
    v: Id,
    radius: f64,
    convex: bool,
    tol: Tolerances,
) -> Option<(Point, Vec<Point>)> {
    let plane = |f: usize| (planar.faces[f].normal, planar.points[&v]);
    let three = [
        plane(*round.first()?),
        plane(*round.get(1)?),
        plane(*round.get(2)?),
    ];
    let (centre, _) = crate::round::sphere::corner_ball(three, radius, convex, tol)?;
    let off = if convex { -radius } else { radius };
    let feet = round
        .iter()
        .map(|f| centre - planar.faces[*f].normal * off)
        .collect();
    Some((centre, feet))
}
