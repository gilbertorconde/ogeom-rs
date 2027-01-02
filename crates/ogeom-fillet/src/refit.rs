//! A ball that nearly fits the round already between two faces.
//!
//! Two balls touching the same two faces stand one inside the other's
//! corner: the lune between their arcs is deepest at the middle, where it
//! is `|r - ρ| (1 / cos(θ / 2) - 1)` deep for radii `r` and `ρ` and an arc
//! turning through `θ`. The read of an older round of radius `ρ` against
//! the lunes of a ball of radius `r` tells it apart from the ball's arcs
//! only in cells no wider than that depth; where the round's area needs
//! more of them than that read gives up at, the read cannot settle, and a
//! boolean of the new round against the old one meets faces it cannot
//! tell apart. Such a round is the old one at a new radius. A larger ball
//! is built so: the old round's faces are removed, the corner they took
//! off or filled is closed from its neighbours' own surfaces, and the
//! corner is rounded at the new radius; where the old round cannot be
//! removed or the bare corner does not round, the ball is refused: the
//! blend cannot go on with the old round as any other face of the solid,
//! since the read of it is the one that cannot settle. A smaller ball
//! touches the two faces' surfaces only where the old round took them
//! away, and is refused. Whether the ball is the larger is read from the
//! round's lines of contact: at a point of one, the ball that touches the
//! face there and the other face has the round's radius, within how far
//! the line stands off where the round's ball touched. A fitted band's
//! own surface rides its faces less closely, and is read only where the
//! lines give no radius. A ball is taken as the larger only past the
//! mean read by the reads' scatter; one within it cannot be told from the
//! old round and is refused as a smaller one is.

use ogeom_algo::Built;
use ogeom_core::{OgeomResult, Tolerances};
use ogeom_math::{Point, Vector};
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

/// How many cells across a band's trim box it is sampled at, each way.
const DENSITY: usize = 4;

/// The angle a fitted band rides its two faces within, in radians: a tenth
/// of a degree. A ball seated through a point of it may stand off by that
/// turn over its radius.
const RIDE: f64 = 0.1 * core::f64::consts::PI / 180.0;

/// An older round between two faces, as its samples read it.
pub(crate) struct OldRound {
    /// Its faces: every face of the solid sharing an edge with both.
    pub(crate) faces: Vec<Shape>,
    /// Its radius, the mean of its sampled balls'.
    pub(crate) radius: f64,
    /// How far apart its sampled balls' radii lie: a fitted band rides its
    /// faces only within [`RIDE`], so its balls' radii scatter about the
    /// one it was built at.
    pub(crate) spread: f64,
    /// The radius read from its lines of contact (see [`contact_read`]),
    /// and the standard deviation of the reads: `None` where they give
    /// none.
    pub(crate) contact: Option<(f64, f64)>,
    /// The largest turn of its arc at a sample, in radians.
    pub(crate) turn: f64,
    /// The area of its faces.
    pub(crate) area: f64,
}

impl OldRound {
    /// How deep the lune between this round and a ball of `radius`
    /// touching the same two faces is, at most.
    pub(crate) fn lune_depth(&self, radius: f64) -> f64 {
        (radius - self.radius).abs() * (1.0 / (self.turn / 2.0).cos() - 1.0)
    }

    /// Whether the lune between this round and a ball of `radius` is too
    /// thin for the ball's own read of the round: the cells telling the
    /// round from the ball's arcs, each no wider than the lune is deep,
    /// number past what that read gives up at.
    pub(crate) fn unsettled(&self, radius: f64) -> bool {
        let depth = self.lune_depth(radius);
        self.area > 2.0 * depth * depth * crate::between::HUG_STOP
    }

    /// Whether a ball of `radius` may be no larger than this round: its
    /// radius lies below the radius read, give or take the read's scatter.
    /// Only a ball past that is known to be the larger.
    pub(crate) fn not_larger(&self, radius: f64) -> bool {
        let (read, within) = self.known();
        radius < read + within
    }

    /// The round's radius as closely as it is read, and within how much:
    /// from its lines of contact where they give one, else from samples
    /// of its own surface.
    pub(crate) fn known(&self) -> (f64, f64) {
        self.contact.unwrap_or((self.radius, self.spread))
    }
}

/// The older round between `a` and `b` in `solid`, where every face that
/// shares an edge with both is a round of them: each sample of it is
/// touched there by a ball that also touches `a` and `b`, its centre along
/// the face's normal as far off as the face bends. `None` where no face
/// shares an edge with both, or one is no such round.
pub(crate) fn old_round(
    model: &Model,
    solid: &Shape,
    [a, b]: [&Shape; 2],
    tol: Tolerances,
) -> OgeomResult<Option<OldRound>> {
    let edges_of = |face: &Shape| explore_unique(model, face, ShapeType::Edge);
    let (edges_a, edges_b) = (edges_of(a)?, edges_of(b)?);
    let mut faces = Vec::new();
    for face in explore_unique(model, solid, ShapeType::Face)? {
        if face.is_same(a) || face.is_same(b) {
            continue;
        }
        let edges = edges_of(&face)?;
        let meets = |others: &[Shape]| edges.iter().any(|e| others.iter().any(|o| o.is_same(e)));
        // A plane bends by no ball: a block's end face standing across
        // both is no part of a round.
        if meets(&edges_a) && meets(&edges_b) && !crate::facepair::is_planar(model, &face)? {
            faces.push(face);
        }
    }
    old_round_among(model, faces, [a, b], tol)
}

/// [`old_round`] read from `faces`, the faces that share an edge with both
/// `a` and `b`, other than planes.
pub(crate) fn old_round_among(
    model: &Model,
    faces: Vec<Shape>,
    [a, b]: [&Shape; 2],
    tol: Tolerances,
) -> OgeomResult<Option<OldRound>> {
    if faces.is_empty() {
        return Ok(None);
    }
    let edges_of = |face: &Shape| explore_unique(model, face, ShapeType::Edge);
    let (edges_a, edges_b) = (edges_of(a)?, edges_of(b)?);
    let probes = [
        crate::analyse::FaceCurvatureProbe::new(model, a, tol)?.on_face(),
        crate::analyse::FaceCurvatureProbe::new(model, b, tol)?.on_face(),
    ];
    let held = [
        ogeom_algo::PointDistance::of(model, a, tol)?,
        ogeom_algo::PointDistance::of(model, b, tol)?,
    ];
    // The band's lines of contact are edges of it and of the two faces, and
    // its ball's feet lie on the faces within those edges' tolerance and
    // what the band's ride on them moves a foot by.
    let mut slack = tol.confusion();
    for face in &faces {
        for edge in edges_of(face)? {
            if let Some(stated) = model.tolerance_of(&edge)? {
                slack = slack.max(stated.get());
            }
        }
    }
    let (mut sum, mut count, mut turn) = (0.0, 0_u32, 0.0_f64);
    let (mut least, mut most) = (f64::INFINITY, 0.0_f64);
    for face in &faces {
        let samples = crate::analyse::face_curvature_samples(model, face, DENSITY, tol)?;
        if samples.is_empty() {
            return Ok(None);
        }
        for (p, curvature) in samples {
            // Across the band the surface bends by the ball; along it, by
            // the crease, no more sharply.
            let (bend, along) = if curvature.max.abs() >= curvature.min.abs() {
                (curvature.max, curvature.min_direction.vector())
            } else {
                (curvature.min, curvature.max_direction.vector())
            };
            if bend.abs() <= f64::EPSILON {
                return Ok(None);
            }
            let toward = curvature.normal.vector() * bend.signum();
            let guess = 1.0 / bend.abs();
            let Some(([on_a, on_b], centre)) = seated(&probes, p, along, p + toward * guess, tol)?
            else {
                return Ok(None);
            };
            // The ball the faces seat through the sample is the band's own:
            // its centre lies along the band's normal there, as far off as
            // the band bends.
            let reach = centre - p;
            let t = reach.magnitude();
            if (t - guess).abs() > guess * 0.1 || reach.dot(toward) < t * (1.0 - 1e-4) {
                return Ok(None);
            }
            let (ua, ub) = (on_a - centre, on_b - centre);
            let (la, lb) = (ua.magnitude(), ub.magnitude());
            if la <= 0.0 || lb <= 0.0 {
                return Ok(None);
            }
            turn = turn.max((ua.dot(ub) / (la * lb)).clamp(-1.0, 1.0).acos());
            for (foot, face) in [on_a, on_b].iter().zip(&held) {
                if face.nearest(model, *foot, tol)?.0 > slack + guess * RIDE.tan() + tol.confusion()
                {
                    return Ok(None);
                }
            }
            sum += t;
            count += 1;
            least = least.min(t);
            most = most.max(t);
        }
    }
    let old = sum / f64::from(count);
    let contact = contact_read(model, &faces, [&edges_a, &edges_b], &probes, old, tol)?;
    let mut area = 0.0;
    for face in &faces {
        let coarse = ogeom_mesh::Deflection {
            chord: old * 1e-2,
            ..ogeom_mesh::Deflection::default()
        };
        area += ogeom_algo::surface_properties(model, face, coarse, tol)?.mass;
    }
    Ok(Some(OldRound {
        faces,
        radius: old,
        spread: most - least,
        contact,
        turn,
        area,
    }))
}

/// Points read along each line of contact, between its ends.
const CONTACT_READS: u32 = 16;

/// The radius of a round's ball read from its lines of contact with `a`
/// and `b` (its edges shared with each), as the mean of the reads and
/// their standard deviation. At a point of a line on one face the ball
/// touches that face, so its centre stands off the face along the face's
/// normal by the radius, and touches the other face too: the radius is
/// the root of how far that centre is from the other face less the radius.
/// Each read is off by how far the line stands off where the round's ball
/// touched, along the face, and those standoffs average out over a line;
/// a fitted band's surface stands off its ball further, by its ride.
/// `None` where fewer than half the points give a read near `guess`.
fn contact_read(
    model: &Model,
    faces: &[Shape],
    edges: [&[Shape]; 2],
    probes: &[crate::analyse::FaceCurvatureProbe<'_>; 2],
    guess: f64,
    tol: Tolerances,
) -> OgeomResult<Option<(f64, f64)>> {
    let mut reads = Vec::new();
    let mut tried = 0_u32;
    for face in faces {
        for edge in explore_unique(model, face, ShapeType::Edge)? {
            for (k, on) in edges.iter().enumerate() {
                if !on.iter().any(|e| e.is_same(&edge)) {
                    continue;
                }
                let (curve, (lo, hi)) = crate::support::edge_curve(model, &edge, tol)?;
                for i in 1..CONTACT_READS {
                    tried += 1;
                    let t = lo + (hi - lo) * f64::from(i) / f64::from(CONTACT_READS);
                    let on = ogeom_geom::Curve3d::point_at(&curve, t, tol)?;
                    if let Some(read) = read_at(probes, k, on, guess, tol) {
                        reads.push(read);
                    }
                }
            }
        }
    }
    if reads.is_empty() || reads.len() * 2 < tried as usize {
        return Ok(None);
    }
    #[allow(clippy::cast_precision_loss, reason = "a count of reads")]
    let n = reads.len() as f64;
    let mean = reads.iter().sum::<f64>() / n;
    let deviation = (reads.iter().map(|r| (r - mean) * (r - mean)).sum::<f64>() / n).sqrt();
    Ok(Some((mean, deviation.max(tol.confusion()))))
}

/// The radius of the ball touching face `k` at its point nearest `on` and
/// the other face, near `guess`: `None` where the faces give no foot or
/// the root is not found within a tenth of `guess`.
fn read_at(
    probes: &[crate::analyse::FaceCurvatureProbe<'_>; 2],
    k: usize,
    on: Point,
    guess: f64,
    tol: Tolerances,
) -> Option<f64> {
    let foot = probes[k].at(on, None).ok()?;
    let normal = foot.curvature.normal.vector();
    let gap = |radius: f64, toward: Vector| -> Option<f64> {
        probes[1 - k]
            .at(foot.point + toward * radius, None)
            .ok()
            .map(|other| other.distance - radius)
    };
    // The ball stands on the side of the face where a ball of about the
    // round's radius touches the other face.
    let toward = match (gap(guess, normal), gap(guess, -normal)) {
        (Some(out), Some(back)) if out.abs() <= back.abs() => normal,
        (Some(_), Some(_)) => -normal,
        _ => return None,
    };
    let (mut r0, mut r1) = (guess, guess * (1.0 + 1e-3));
    let (mut g0, mut g1) = (gap(r0, toward)?, gap(r1, toward)?);
    for _ in 0..30 {
        if g1.abs() <= tol.confusion() * 1e-2 {
            return ((r1 - guess).abs() <= guess * 0.1).then_some(r1);
        }
        if g1 == g0 {
            return None;
        }
        let next = r1 - g1 * (r1 - r0) / (g1 - g0);
        (r0, g0) = (r1, g1);
        r1 = next;
        g1 = gap(r1, toward)?;
    }
    None
}

/// The round of `a` and `b` built over the older round between them: its
/// faces removed, the corner closed, and the closed corner rounded by
/// `round`. Why not, where the old round cannot be removed (its removal
/// would leave a face nothing to stand on, or its lines of contact do not
/// close back onto the corner) or the bare corner does not round; the
/// solid is then as it was.
///
/// # Errors
///
/// Whatever stops the work: a cancelled removal or round.
pub(crate) fn rebuilt(
    model: &mut Model,
    solid: &Shape,
    [a, b]: [&Shape; 2],
    old: &OldRound,
    round: impl FnOnce(&mut Model, &Shape, [&Shape; 2]) -> OgeomResult<Built>,
    tol: Tolerances,
) -> OgeomResult<Result<Built, String>> {
    let not_rebuilt = |why: String| Ok(Err(why));
    let bare = match ogeom_bool::remove_faces(model, solid, &old.faces, tol) {
        Ok(bare) => bare,
        Err(e @ ogeom_core::OgeomError::Cancelled) => return Err(e),
        Err(e) => return not_rebuilt(format!("it cannot be taken off: {e}")),
    };
    let image = |face: &Shape| -> Option<Shape> {
        match bare.history.trace(face) {
            [one] => Some(one.clone()),
            _ => None,
        }
    };
    let (Some(a2), Some(b2)) = (image(a), image(b)) else {
        return not_rebuilt("the faces do not come back whole".into());
    };
    match round(model, &bare.shape, [&a2, &b2]) {
        Ok(built) => Ok(Ok(Built::new(
            built.shape,
            bare.history.then(&built.history),
        ))),
        Err(e @ ogeom_core::OgeomError::Cancelled) => Err(e),
        Err(e) => not_rebuilt(format!("the bare corner does not round: {e}")),
    }
}

/// The centre of the ball through `p` touching the surfaces of both faces
/// `probes` read, in the plane through `p` square to `along`, found by
/// Newton's method from `start`, with its feet on the two surfaces; `None`
/// where it does not settle.
fn seated(
    probes: &[crate::analyse::FaceCurvatureProbe<'_>; 2],
    p: Point,
    along: Vector,
    start: Point,
    tol: Tolerances,
) -> OgeomResult<Option<([Point; 2], Point)>> {
    let mut c = start;
    let mut hints = [None, None];
    for _ in 0..30 {
        let mut feet = [Point::ORIGIN; 2];
        let mut units = [Vector::new(0.0, 0.0, 0.0); 2];
        let mut gaps = [0.0; 2];
        let to_p = c - p;
        let t = to_p.magnitude();
        if t <= tol.confusion() {
            return Ok(None);
        }
        let w = to_p * (1.0 / t);
        for k in 0..2 {
            let Ok(foot) = probes[k].at(c, hints[k]) else {
                return Ok(None);
            };
            hints[k] = Some(foot.uv);
            let d = c - foot.point;
            let size = d.magnitude();
            if size <= tol.confusion() {
                return Ok(None);
            }
            feet[k] = foot.point;
            units[k] = d * (1.0 / size);
            gaps[k] = size - t;
        }
        let rows = [units[0] - w, units[1] - w, along];
        let values = [gaps[0], gaps[1], to_p.dot(along)];
        if values.iter().all(|v| v.abs() <= tol.confusion() * 1e-2) {
            return Ok(Some((feet, c)));
        }
        let det = rows[0].dot(rows[1].cross(rows[2]));
        if det.abs() <= 1e-12 {
            return Ok(None);
        }
        let step = (rows[1].cross(rows[2]) * values[0]
            + rows[2].cross(rows[0]) * values[1]
            + rows[0].cross(rows[1]) * values[2])
            * (1.0 / det);
        c -= step;
    }
    Ok(None)
}
