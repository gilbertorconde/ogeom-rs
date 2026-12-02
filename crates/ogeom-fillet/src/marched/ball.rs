//! The ball's section: its arc, a bevel's chord or a conic, and the ball touching a point.

use super::*;

/// A bevel's station at a guide parameter, near the given host
/// parameters, as the march's state: both touches' parameters and the
/// guide's; `None` where no section seats there.
pub(crate) type Station<'a> = &'a dyn Fn(f64, [f64; 4]) -> Option<[f64; 5]>;

/// What crosses a band from one touch to the other: a ball of one radius
/// all along, a ball whose radius follows the seat's own curve's parameter,
/// or a bevel's chord.
#[derive(Clone, Copy)]
pub(crate) enum Ball<'a> {
    Constant(f64),
    Law(&'a dyn Fn(f64) -> OgeomResult<f64>),
    /// No ball: the chord between the touches, straight (a bevel) or a
    /// conic tangent to the hosts' sections at the touches (an asymmetric
    /// round). The station at a guide parameter, near the given host
    /// parameters, as the march's state: both touches' parameters and the
    /// guide's.
    Ruled(Station<'a>, Chord),
}

/// What a band with no ball crosses from one touch to the other.
#[derive(Clone, Copy, Debug)]
pub(crate) enum Chord {
    /// The conic arc tangent to each host's section at its touch, through
    /// the shoulder where those tangents meet, of the weight `ConicWeight`
    /// gives: an asymmetric round.
    Conic(ConicWeight),
}

/// The shoulder's weight of a [`Chord::Conic`] section.
#[derive(Clone, Copy, Debug)]
pub(crate) enum ConicWeight {
    /// The ellipse's: the sine of half the angle the tangents make at the
    /// shoulder, station by station.
    Elliptical,
    /// One weight all along.
    Fixed(f64),
}

/// The conic section of a station: the touch on the first host, the
/// shoulder, the touch on the second, and the shoulder's weight. The
/// section stands in the plane through the touches and the crease point
/// `crease`; each host's section leaves its touch along its tangent plane
/// within that plane, toward the crease; the two tangents meet at the
/// shoulder. `None` where they do not meet in front of both touches.
pub(crate) fn conic_section(
    touches: [Point; 2],
    normals: [Vector; 2],
    crease: Point,
    weight: ConicWeight,
    tol: Tolerances,
) -> Option<([Point; 3], f64)> {
    let [a, b] = touches;
    let plane = (b - a).cross(crease - a);
    let pm = plane.magnitude();
    if pm <= tol.confusion() * (b - a).magnitude() {
        return None;
    }
    let plane = plane / pm;
    let tangent = |n: Vector, from: Point| -> Option<Vector> {
        let t = n.cross(plane);
        let m = t.magnitude();
        if m <= tol.angular() {
            return None;
        }
        let t = t / m;
        Some(if t.dot(crease - from) < 0.0 { -t } else { t })
    };
    let (t1, t2) = (tangent(normals[0], a)?, tangent(normals[1], b)?);
    let c = t1.cross(t2);
    let c2 = c.dot(c);
    if c2 <= tol.angular() * tol.angular() {
        return None;
    }
    let d = b - a;
    let s = d.cross(t2).dot(c) / c2;
    let r = d.cross(t1).dot(c) / c2;
    if s <= tol.confusion() || r <= tol.confusion() {
        return None;
    }
    let shoulder = a + t1 * s;
    let w = match weight {
        ConicWeight::Fixed(w) => w,
        ConicWeight::Elliptical => {
            let (u, v) = (a - shoulder, b - shoulder);
            let cos = (u.dot(v) / (u.magnitude() * v.magnitude())).clamp(-1.0, 1.0);
            ((1.0 - cos) * 0.5).sqrt()
        }
    };
    Some(([a, shoulder, b], w))
}

/// The point of the rational quadratic arc `p`, of middle weight `w`, at
/// `t` in `[0, 1]`.
pub(crate) fn conic_point(p: [Point; 3], w: f64, t: f64) -> Point {
    let (b0, b1, b2) = ((1.0 - t) * (1.0 - t), 2.0 * t * (1.0 - t) * w, t * t);
    let sum = b0 + b1 + b2;
    Point::from_vector(
        (p[0].to_vector() * b0 + p[1].to_vector() * b1 + p[2].to_vector() * b2) / sum,
    )
}

/// Each station's conic section, as [`conic_section`] reads it off the
/// touches, the hosts' normals there and the crease.
pub(crate) fn conic_sections(
    blend: &crate::march::MarchedBlend,
    [first, second]: [&SurfaceGeometry; 2],
    guide: &Curve,
    weight: ConicWeight,
    tol: Tolerances,
) -> OgeomResult<Vec<([Point; 3], f64)>> {
    let mut out = Vec::with_capacity(blend.len());
    for at in 0..blend.len() {
        let normal =
            |s: &SurfaceGeometry, (u, v): (f64, f64)| crate::march::unit_normal(s, u, v, tol);
        let (Some(n1), Some(n2)) = (
            normal(first, blend.on_first[at]),
            normal(second, blend.on_second[at]),
        ) else {
            ogeom_bail!(
                Construction,
                "a host has no normal at an asymmetric round's touch"
            );
        };
        let crease = guide.point_at(blend.along[at], tol)?;
        let Some(section) = conic_section(
            [blend.touch_first[at], blend.touch_second[at]],
            [n1, n2],
            crease,
            weight,
            tol,
        ) else {
            ogeom_bail!(
                Construction,
                "an asymmetric round's faces leave their contacts at {:?} along tangents \
                 that do not meet in front of the crease; see docs/CAPABILITIES.md, \
                 fillet.asymmetric-rounds",
                crease
            );
        };
        out.push(section);
    }
    Ok(out)
}

/// How many samples cross each conic section: more than a ball's arc
/// takes, the conic's curvature gathering toward its shoulder.
pub(super) const ACROSS_CONIC: usize = 33;

/// The share of the band's fit target a conic band is fitted to: tighter
/// than a ball's, so its tangent planes at the rails stand within the
/// hosts' own along the contacts.
pub(super) const CONIC_AIM: f64 = 0.5;

/// The conic arc of each section sampled at `count` points along it,
/// spaced by the cosine so they gather toward both ends, first station
/// repeated at the end where `closed`: one row per station.
pub(super) fn conic_stations(
    sections: &[([Point; 3], f64)],
    count: usize,
    closed: bool,
) -> Vec<Vec<Point>> {
    conic_samples(sections, count, closed)
        .into_iter()
        .map(|row| row.into_iter().map(|(q, _)| q).collect())
        .collect()
}

/// [`conic_stations`] with each point's parameter on its conic.
pub(super) fn conic_samples(
    sections: &[([Point; 3], f64)],
    count: usize,
    closed: bool,
) -> Vec<Vec<(Point, f64)>> {
    const FINE: u32 = 512;
    let n = sections.len();
    (0..n + usize::from(closed))
        .map(|i| {
            let (p, w) = sections[i % n];
            // The arc's length from its start at each of a fine run of
            // parameters, read back at evenly spaced lengths.
            let mut run = Vec::with_capacity(FINE as usize + 1);
            let mut total = 0.0;
            let mut last = p[0];
            for k in 0..=FINE {
                let t = f64::from(k) / f64::from(FINE);
                let q = conic_point(p, w, t);
                total += q.distance(last);
                last = q;
                run.push((t, total));
            }
            (0..count)
                .map(|k| {
                    // Gathered toward both contacts, where the fit's
                    // tangent is the band's tangency with each host.
                    #[allow(clippy::cast_precision_loss)]
                    let share = (k as f64) / ((count - 1) as f64);
                    let target = total * 0.5 * (1.0 - (core::f64::consts::PI * share).cos());
                    let j = run
                        .partition_point(|(_, l)| *l < target)
                        .clamp(1, run.len() - 1);
                    let ((t0, l0), (t1, l1)) = (run[j - 1], run[j]);
                    let t = if l1 > l0 {
                        t0 + (t1 - t0) * (target - l0) / (l1 - l0)
                    } else {
                        t1
                    };
                    (conic_point(p, w, t), t)
                })
                .collect()
        })
        .collect()
}

impl Ball<'_> {
    /// The radius at the seat's parameter `t`.
    pub(super) fn at(self, t: f64) -> OgeomResult<f64> {
        match self {
            Self::Constant(radius) => Ok(radius),
            Self::Law(law) => law(t),
            Self::Ruled(..) => ogeom_bail!(Invariant, "a bevel's section has no ball"),
        }
    }

    /// The one radius, where the ball keeps one.
    pub(super) const fn constant(self) -> Option<f64> {
        match self {
            Self::Constant(radius) => Some(radius),
            Self::Law(_) | Self::Ruled(..) => None,
        }
    }
}

/// The centre of the rolling ball that touches the blend at `p`: the spine
/// point nearest it. Every point of the blend lies on the ball of some
/// station, a radius from its centre and further from every other, so the
/// nearest centre is that ball's whatever the stations' spacing. A station
/// picked by index would be the ball at a different place wherever the
/// march bunched its steps, and on a curved rim its centre can lie on the
/// wrong side of the point.
pub(crate) fn touching_ball(spine: &[Point], p: Point) -> Point {
    spine
        .iter()
        .copied()
        .min_by(|a, b| a.distance(p).total_cmp(&b.distance(p)))
        .unwrap_or(p)
}
