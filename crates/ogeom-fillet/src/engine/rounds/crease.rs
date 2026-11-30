//! Rounds of one sense meeting beside an edge left sharp: the crease vertex and the mitre.

use super::*;

/// Two rounds of one sense meeting beside an edge left sharp other than in
/// a mitre (radii differing, or axes not meeting): the round whose corner on
/// the sharp edge stands nearer the vertex first, the face the two share,
/// the larger's other face (`near`, where its corner is) and the smaller's
/// (`far`, where the larger runs on to end flush).
#[derive(Debug, Clone, Copy)]
pub(super) struct Crease {
    pub(super) pair: [Id; 2],
    pub(super) shared: usize,
    pub(super) near: usize,
    pub(super) far: usize,
}

/// The crease vertex's reading, or `None` where it is not one this engine
/// builds.
pub(super) fn crease_at(
    sections: &FastMap<Id, (PlanarSection, f64)>,
    here: &[&Seat],
    round: &[usize],
    corners: &FastMap<(usize, Id), Point>,
    v: Id,
    planar: &Planar,
    reach: f64,
) -> Option<Crease> {
    let rounds: Vec<&&Seat> = here
        .iter()
        .filter(|s| sections.contains_key(&s.edge))
        .collect();
    let sharp = here.iter().find(|s| !sections.contains_key(&s.edge))?;
    let [a, b] = rounds.as_slice() else {
        return None;
    };
    if a.convex != b.convex || round.len() != 3 {
        return None;
    }
    let shared = a.faces.iter().copied().find(|f| b.faces.contains(f))?;
    let other = |s: &Seat| s.faces.iter().copied().find(|f| *f != shared);
    let (fa, fb) = (other(a)?, other(b)?);
    if !(sharp.faces.contains(&fa) && sharp.faces.contains(&fb)) {
        return None;
    }
    let at_v = planar.points[&v];
    let (da, db) = (
        corners[&(fa, v)].distance(at_v),
        corners[&(fb, v)].distance(at_v),
    );
    // Corners standing together on the sharp edge: the crease runs to that
    // point, the larger's flush end in the far face shrunk to it. Rounds of
    // one radius there mitre instead.
    let together = (da - db).abs() <= reach;
    if together && (sections[&a.edge].1 - sections[&b.edge].1).abs() <= reach {
        return None;
    }
    let a_first = if together {
        sections[&a.edge].1 < sections[&b.edge].1
    } else {
        da < db
    };
    Some(if a_first {
        Crease {
            pair: [a.edge, b.edge],
            shared,
            near: fb,
            far: fa,
        }
    } else {
        Crease {
            pair: [b.edge, a.edge],
            shared,
            near: fa,
            far: fb,
        }
    })
}

/// A crease vertex's curves: where the smaller strip's contact on the far
/// face meets the larger strip (`q`), the crease where the two strips cross
/// from the shared face's corner to `q` (fitted through points solved on
/// both cylinders exactly, with its range), and the larger strip's end in
/// the far face's plane with the parameters of `q` and of its corner on
/// the sharp edge.
pub(super) struct CreaseEdges {
    pub(super) q: Point,
    pub(super) crease: (Curve, (f64, f64)),
    pub(super) arc: Curve,
    pub(super) arc_ends: (f64, f64),
}

/// How many points the crease is solved at and fitted through, at first.
const CREASE_POINTS: u32 = 64;

/// The most points the crease is solved at.
const MOST_CREASE_POINTS: u32 = 512;

#[allow(
    clippy::too_many_arguments,
    reason = "one vertex's reading of the solid"
)]
pub(super) fn crease_edges(
    planar: &Planar,
    sections: &FastMap<Id, (PlanarSection, f64)>,
    edge_seat: &FastMap<Id, &Seat>,
    crease: &Crease,
    v: Id,
    level: &FastMap<(Id, Id), [f64; 2]>,
    tol: Tolerances,
) -> OgeomResult<Option<CreaseEdges>> {
    let [small, large] = crease.pair;
    let (seat_s, seat_l) = (edge_seat[&small], edge_seat[&large]);
    let ((sec_s, r_s), (sec_l, r_l)) = (&sections[&small], &sections[&large]);
    // Each strip's axis: a point on it and its unit direction.
    // The ball stands inside the material at a convex edge and in the open
    // corner at a concave one.
    let axis = |section: &PlanarSection, seat: &Seat, r: f64| -> (Point, Vector) {
        let n = planar.faces[seat.faces[0]].normal;
        let side = if seat.convex { -r } else { r };
        (section.contact(0, 0.0) + n * side, seat.along)
    };
    let ((a_s, d_s), (a_l, d_l)) = (axis(sec_s, seat_s, *r_s), axis(sec_l, seat_l, *r_l));
    // The stations `t` along `p + d t` where it stands `r_l` off the larger
    // axis: a quadratic.
    let on_large = |p: Point, d: Vector| -> Vec<f64> {
        let w = p - a_l;
        let w = w - d_l * w.dot(d_l);
        let e = d - d_l * d.dot(d_l);
        let (qa, qb, qc) = (e.dot(e), 2.0 * w.dot(e), w.dot(w) - r_l * r_l);
        if qa <= f64::EPSILON {
            return Vec::new();
        }
        let disc = qb * qb - 4.0 * qa * qc;
        if disc < -1e-12 * qb.abs().max(1.0) {
            return Vec::new();
        }
        let root = disc.max(0.0).sqrt();
        vec![(-qb - root) / (2.0 * qa), (-qb + root) / (2.0 * qa)]
    };
    let at_v = planar.points[&v];
    // `q`: the smaller's contact on the far face, nearest the vertex.
    let k_far = usize::from(seat_s.faces[1] == crease.far);
    let c0 = sec_s.contact(k_far, 0.0);
    let Some(q) = on_large(c0, d_s)
        .into_iter()
        .map(|t| c0 + d_s * t)
        .min_by(|x, y| x.distance(at_v).total_cmp(&y.distance(at_v)))
    else {
        return Ok(None);
    };
    let k_shared = usize::from(seat_s.faces[1] == crease.shared);
    let c_f = {
        let s = level[&(small, v)][k_shared];
        sec_s.contact(k_shared, s)
    };
    // The smaller's section angle from the shared face's corner to `q`.
    let radial = |p: Point| {
        let w = p - a_s;
        w - d_s * w.dot(d_s)
    };
    let e1 = radial(c_f).normalized(tol)?;
    let rq = radial(q);
    let e2 = (rq - e1 * rq.dot(e1)).normalized(tol)?;
    let sweep = rq.dot(e2).atan2(rq.dot(e1));
    // Solved from `q` back to the corner, each root the one nearest the
    // last: the two strips touch at the corner, where both roots meet. Held
    // to both cylinders between the points it was fitted through, at twice
    // the points where it is not (sharper where the corners stand together
    // on the sharp edge).
    let off = |p: Point, a: Point, d: Vector, r: f64| {
        let w = p - a;
        ((w - d * w.dot(d)).magnitude() - r).abs()
    };
    let mut count = CREASE_POINTS;
    let fitted = loop {
        let mut solved: Vec<Point> = Vec::with_capacity(count as usize + 1);
        let mut last = (q - a_s).dot(d_s);
        for k in (0..=count).rev() {
            let u = 0.5 * (1.0 - (core::f64::consts::PI * f64::from(k) / f64::from(count)).cos());
            let theta = sweep * u;
            let base = a_s + (e1 * theta.cos() + e2 * theta.sin()) * *r_s;
            let Some(t) = on_large(base, d_s)
                .into_iter()
                .min_by(|x, y| (x - last).abs().total_cmp(&(y - last).abs()))
            else {
                return Ok(None);
            };
            last = t;
            solved.push(base + d_s * t);
        }
        solved.reverse();
        if solved[0].distance(c_f) > 1e3 * tol.confusion() {
            return Ok(None);
        }
        solved[0] = c_f;
        if let Some(end) = solved.last_mut() {
            *end = q;
        }
        let fitted =
            ogeom_geom::fit::interpolate(&solved, 3, ogeom_geom::fit::Spacing::default(), tol)?;
        let (t0, t1) = ogeom_geom::Curve3d::domain(&fitted);
        let mut held = true;
        for k in 0..(4 * count) {
            let t = t0 + (t1 - t0) * (f64::from(k) + 0.5) / f64::from(4 * count);
            let p = ogeom_geom::Curve3d::point_at(&fitted, t, tol)?;
            if off(p, a_s, d_s, *r_s).max(off(p, a_l, d_l, *r_l)) > tol.confusion() {
                held = false;
                break;
            }
        }
        if held {
            break fitted;
        }
        if count >= MOST_CREASE_POINTS {
            return Ok(None);
        }
        count *= 2;
    };
    let (t0, t1) = ogeom_geom::Curve3d::domain(&fitted);
    // The larger's end in the far face's plane, from its corner on the sharp
    // edge (its contact on the near face) to its contact on the shared face.
    let normal = planar.faces[crease.far].normal;
    let k_near = usize::from(seat_l.faces[1] == crease.near);
    let k_shared_l = 1 - k_near;
    let mut stations = [0.0; 2];
    stations[k_near] = level[&(large, v)][k_near];
    let corner_b = sec_l.contact(k_near, stations[k_near]);
    let c_shared = sec_l.contact(k_shared_l, 0.0);
    let along_l = seat_l.along;
    if normal.dot(along_l).abs() <= tol.angular() {
        return Ok(None);
    }
    stations[k_shared_l] = normal.dot(corner_b - c_shared) / normal.dot(along_l);
    let order = sec_l.order();
    let (arc, _) = sec_l.plane_end(order, [stations[order[0]], stations[order[1]]], normal, tol)?;
    let t_b = if order[0] == k_near { 0.0 } else { 1.0 };
    let t_q = ogeom_algo::project_on_curve(&arc, q, 64, tol)?.parameter;
    // The far face may extend to the crease, as at a flush strip end.
    // Its section must still meet the independently fitted crossing.
    if ogeom_geom::Curve3d::point_at(&arc, t_q, tol)?.distance(q) > 1e3 * tol.confusion() {
        return Ok(None);
    }
    Ok(Some(CreaseEdges {
        q,
        crease: (Curve::BSpline(fitted), (t0, t1)),
        arc,
        arc_ends: (t_q, t_b),
    }))
}

/// `path`'s edges walked from `from` to `to`, in its order or against it.
pub(super) fn walk_path(
    edges: &[SheetEdge],
    path: &[usize],
    from: usize,
    to: usize,
) -> Option<Vec<(usize, bool)>> {
    let walk = |order: &mut dyn Iterator<Item = &usize>| -> Option<Vec<(usize, bool)>> {
        let mut at = from;
        let mut out = Vec::new();
        for &e in order {
            let (a, b) = edges[e].ends;
            if a == at {
                out.push((e, true));
                at = b;
            } else if b == at {
                out.push((e, false));
                at = a;
            } else {
                return None;
            }
        }
        (at == to).then_some(out)
    };
    walk(&mut path.iter()).or_else(|| walk(&mut path.iter().rev()))
}

/// A vertex of three edges where two rounds of one radius and one sense
/// meet beside an edge left sharp, both rounds' setback corners on the
/// sharp edge one point and their axes meeting: the two rounds in their
/// edges' order, and the normal of the mitre plane they meet in (through
/// the shared face's setback corner, the sharp edge's and where the axes
/// meet, which holds the two cylinders' crossing). `None` for any other.
#[allow(
    clippy::too_many_arguments,
    reason = "one vertex's reading of the solid"
)]
pub(super) fn mitre(
    planar: &Planar,
    sections: &FastMap<Id, (PlanarSection, f64)>,
    here: &[&Seat],
    round: &[usize],
    corners: &FastMap<(usize, Id), Point>,
    v: Id,
    reach: f64,
    tol: Tolerances,
) -> OgeomResult<Option<([Id; 2], Vector)>> {
    let mut rounds: Vec<&&Seat> = here
        .iter()
        .filter(|s| sections.contains_key(&s.edge))
        .collect();
    rounds.sort_by_key(|s| s.edge);
    let (Some(sharp), [a, b]) = (
        here.iter().find(|s| !sections.contains_key(&s.edge)),
        rounds.as_slice(),
    ) else {
        return Ok(None);
    };
    let (ra, rb) = (sections[&a.edge].1, sections[&b.edge].1);
    if ra != rb || a.convex != b.convex {
        return Ok(None);
    }
    let Some(shared) = a.faces.iter().copied().find(|f| b.faces.contains(f)) else {
        return Ok(None);
    };
    let other = |s: &Seat| s.faces.iter().copied().find(|f| *f != shared);
    let (Some(fa), Some(fb)) = (other(a), other(b)) else {
        return Ok(None);
    };
    if !(sharp.faces.contains(&fa) && sharp.faces.contains(&fb)) || round.len() != 3 {
        return Ok(None);
    }
    let on_sharp = corners[&(fa, v)];
    if on_sharp.distance(corners[&(fb, v)]) > reach {
        return Ok(None);
    }
    // Each round's axis: its ball's centre along its crease.
    let axis = |seat: &Seat| -> (Point, Vector) {
        let (section, r) = &sections[&seat.edge];
        let n = planar.faces[seat.faces[0]].normal;
        let side = if seat.convex { -*r } else { *r };
        (section.contact(0, 0.0) + n * side, seat.along)
    };
    let ((pa, da), (pb, db)) = (axis(a), axis(b));
    // Where the two axes come closest, and how close.
    let w = pa - pb;
    let (aa, ab, bb, aw, bw) = (da.dot(da), da.dot(db), db.dot(db), da.dot(w), db.dot(w));
    let det = aa * bb - ab * ab;
    if det.abs() <= tol.angular() {
        return Ok(None);
    }
    let (t, u) = ((ab * bw - bb * aw) / det, (aa * bw - ab * aw) / det);
    let (qa, qb) = (pa + da * t, pb + db * u);
    if qa.distance(qb) > reach {
        return Ok(None);
    }
    let meet = Point::from_vector((qa.to_vector() + qb.to_vector()) * 0.5);
    let on_shared = corners[&(shared, v)];
    let normal = (on_sharp - on_shared).cross(meet - on_shared);
    if normal.magnitude() <= tol.confusion() {
        return Ok(None);
    }
    Ok(Some(([a.edge, b.edge], normal)))
}
