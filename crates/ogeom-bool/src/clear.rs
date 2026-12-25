//! A face's curved boundary strands held clear of its other strands.
//!
//! A boundary strand's chords keep within sixteen strand sags of its
//! pcurve, held by the pcurve's hull. A section passing nearer the trim
//! than that (a box face standing inside a notch shallower than the
//! band) can stand on the wrong side of the chords, and the arrangement
//! reads the section's piece outside the face, or the chords cross the
//! section where the trim does not. Each chord another strand comes that
//! near is split until the hull holds it within half the other strand's
//! distance, so between chord and pcurve lies no other strand and the
//! chords bound what the pcurve bounds.

use super::*;
use box_tree::BoxTree;
use ogeom_geom::span_hull::{ChartScales, Verdict, planar_break, planar_within};
use ogeom_math::Aabb;

/// How many parameters one strand may gain.
const MOST: usize = 4096;

/// How many times one chord may be halved.
const DEEPEST: usize = 48;

/// How many chords one box of the search holds.
const RUN: usize = 16;

/// Split the chords of `strands`' curved boundary strands on `face`
/// wherever another strand stands within the band their pcurves are held
/// to, until each chord holds its pcurve within half that strand's
/// distance or `snap`, whichever is wider. Each strand's ends stay where
/// they are.
///
/// # Errors
///
/// As evaluating the pcurves.
pub(crate) fn hold_boundary_clear(
    strands: &mut [Strand<Tag>],
    face: &GFace,
    snap: f64,
    tol: Tolerances,
) -> OgeomResult<()> {
    let band = strand_sag(&face.surface, tol) * HELD_SAGS;
    let curved = |i: usize| -> bool {
        let Tag::Boundary { edge, .. } = strands[i].tag else {
            return false;
        };
        let e = &face.edges[edge];
        !matches!(e.pcurve, PlanarCurve::Line(_))
            || e.other_side
                .as_ref()
                .is_some_and(|(pc, _)| !matches!(pc, PlanarCurve::Line(_)))
    };
    let curved: Vec<bool> = (0..strands.len()).map(curved).collect();
    if !curved.contains(&true) {
        return Ok(());
    }
    let lift = |p: Point2| Point::new(p.x, p.y, 0.0);
    // A strand whose box keeps the band clear of every other strand's box
    // has no chord another comes that near: only the strands meeting a
    // curved one's grown box are looked at chord by chord.
    let whole: Vec<Aabb> = strands
        .iter()
        .map(|st| {
            st.polyline
                .iter()
                .fold(Aabb::EMPTY, |b, &p| b.with_point(lift(p)))
        })
        .collect();
    let apart = BoxTree::new(&whole);
    let mut met = Vec::new();
    let mut looked = vec![false; strands.len()];
    for i in (0..strands.len()).filter(|&i| curved[i]) {
        apart.meeting(&whole[i].expanded(band), &mut met);
        if met.iter().any(|&j| j != i) {
            for &j in &met {
                looked[j] = true;
            }
        }
    }
    if !looked.iter().zip(&curved).any(|(&l, &c)| l && c) {
        return Ok(());
    }
    // The looked strands' chords in runs, one box to a run: a run whose
    // grown box meets no other strand's is passed over whole.
    let mut runs: Vec<(usize, usize, usize)> = Vec::new();
    for (j, st) in strands.iter().enumerate() {
        let count = st.polyline.len().saturating_sub(1);
        if !looked[j] {
            continue;
        }
        let mut k = 0;
        while k < count {
            let end = (k + RUN).min(count);
            runs.push((j, k, end));
            k = end;
        }
    }
    let run_box = |&(j, s, e): &(usize, usize, usize)| {
        strands[j].polyline[s..=e]
            .iter()
            .fold(Aabb::EMPTY, |b, &p| b.with_point(lift(p)))
    };
    let boxes: Vec<Aabb> = runs.iter().map(run_box).collect();
    let tree = BoxTree::new(&boxes);
    let mut changed: Vec<(usize, Vec<Point2>)> = Vec::new();
    for i in 0..strands.len() {
        if !curved[i] || !looked[i] {
            continue;
        }
        let line = &strands[i].polyline;
        let (Some(&first), Some(&last)) = (line.first(), line.last()) else {
            continue;
        };
        // How near another strand comes to the chord from `a` to `b`, the
        // chords leaving a node of this strand's ends at that end passed
        // over: they meet it there.
        let nearest = |a: Point2, b: Point2, met: &mut Vec<usize>| -> f64 {
            let probe = Aabb::of_corners(lift(a), lift(b)).expanded(band);
            tree.meeting(&probe, met);
            let mut near = f64::INFINITY;
            for &r in met.iter() {
                let (j, s, e) = runs[r];
                if j == i {
                    continue;
                }
                for w in strands[j].polyline[s..=e].windows(2) {
                    let (c, d) = (w[0], w[1]);
                    if !probe.intersects(&Aabb::of_corners(lift(c), lift(d))) {
                        continue;
                    }
                    let touches = |end: Point2, at: Point2| {
                        at.distance(end) <= snap
                            && (c.distance(end) <= snap || d.distance(end) <= snap)
                    };
                    if touches(first, a) || touches(last, b) {
                        continue;
                    }
                    near = near.min(chord_distance((a, b), (c, d)));
                }
            }
            near
        };
        let mut crowded = false;
        for (r, run) in runs.iter().enumerate() {
            if run.0 != i {
                continue;
            }
            tree.meeting(&boxes[r].expanded(band), &mut met);
            if met.iter().all(|&k| runs[k].0 == i) {
                continue;
            }
            if line[run.1..=run.2]
                .windows(2)
                .any(|w| nearest(w[0], w[1], &mut met) <= band)
            {
                crowded = true;
                break;
            }
        }
        if !crowded {
            continue;
        }
        let Tag::Boundary { edge, range: sub } = strands[i].tag else {
            continue;
        };
        let e = &face.edges[edge];
        let plane = matches!(face.surface, SurfaceGeometry::Plane(_));
        // The pcurve this strand was drawn from: the edge's own, or its
        // other side's on a seam, told apart by where they put the
        // strand's second point.
        let mut drawn = None;
        for (pcurve, prange) in std::iter::once((&e.pcurve, e.prange))
            .chain(e.other_side.as_ref().map(|(pc, r)| (pc, *r)))
        {
            if matches!(pcurve, PlanarCurve::Line(_)) {
                continue;
            }
            let parameters =
                chart_parameters(pcurve, prange, e.crange, sub, &face.surface, plane, tol)?;
            if parameters.len() != line.len() || line.len() < 2 {
                continue;
            }
            let second = pcurve.point_at(parameters[1], tol)?;
            if line.len() > 2 && second.distance(line[1]) > snap {
                continue;
            }
            drawn = Some((pcurve, parameters));
            break;
        }
        let Some((pcurve, parameters)) = drawn else {
            continue;
        };
        let at = |t: f64| pcurve.point_at(t, tol);
        let n = parameters.len();
        let mut held = Vec::with_capacity(n);
        held.push(parameters[0]);
        let mut gained = 0_usize;
        for (k, w) in parameters.windows(2).enumerate() {
            let mut stack = vec![(w[0], w[1], 0_usize)];
            while let Some((t0, t1, depth)) = stack.pop() {
                let a = if t0 == parameters[0] { first } else { at(t0)? };
                let b = if t1 == parameters[n - 1] {
                    last
                } else {
                    at(t1)?
                };
                let near = nearest(a, b, &mut met);
                let split = near <= band
                    && depth < DEEPEST
                    && gained < MOST
                    && planar_within(
                        pcurve,
                        (t0, t1),
                        ChartScales::Fixed([1.0, 1.0]),
                        (near / 2.0).max(snap),
                        tol,
                    ) == Verdict::Beyond;
                let middle = split
                    .then(|| planar_break(pcurve, (t0, t1)).unwrap_or(f64::midpoint(t0, t1)))
                    .filter(|m| {
                        (m - t0).abs() > tol.parametric() && (t1 - m).abs() > tol.parametric()
                    });
                match middle {
                    Some(m) => {
                        gained += 1;
                        stack.push((m, t1, depth + 1));
                        stack.push((t0, m, depth + 1));
                    }
                    None => held.push(t1),
                }
            }
            debug_assert_eq!(held.last().copied(), Some(parameters[k + 1]));
        }
        if gained == 0 {
            continue;
        }
        ogeom_core::diag!(
            Channel::Strands,
            "CLEAR strand {i}: {gained} chords split where another strand runs within the band"
        );
        let mut line = Vec::with_capacity(held.len());
        for (k, &t) in held.iter().enumerate() {
            line.push(if k == 0 {
                first
            } else if k + 1 == held.len() {
                last
            } else {
                at(t)?
            });
        }
        changed.push((i, line));
    }
    for (i, line) in changed {
        strands[i].polyline = line;
    }
    Ok(())
}

/// The distance between the chart segments `(a, b)` and `(c, d)`: none
/// where they cross.
fn chord_distance((a, b): (Point2, Point2), (c, d): (Point2, Point2)) -> f64 {
    let side = |p: Point2, q: Point2, r: Point2| (q - p).cross(r - p);
    let (s1, s2) = (side(a, b, c), side(a, b, d));
    let (s3, s4) = (side(c, d, a), side(c, d, b));
    if s1 * s2 < 0.0 && s3 * s4 < 0.0 {
        return 0.0;
    }
    let to = |p: Point2, (u, v): (Point2, Point2)| {
        let uv = v - u;
        let length2 = uv.dot(uv);
        let t = if length2 > 0.0 {
            ((p - u).dot(uv) / length2).clamp(0.0, 1.0)
        } else {
            0.0
        };
        (u + uv * t).distance(p)
    };
    to(a, (c, d))
        .min(to(b, (c, d)))
        .min(to(c, (a, b)))
        .min(to(d, (a, b)))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn crossing_chords_stand_no_distance_apart_and_parallel_ones_their_gap() {
        let p = Point2::new;
        assert_eq!(
            chord_distance((p(0.0, 0.0), p(1.0, 1.0)), (p(0.0, 1.0), p(1.0, 0.0))),
            0.0
        );
        let gap = chord_distance((p(0.0, 0.0), p(1.0, 0.0)), (p(0.5, 0.25), p(2.0, 0.25)));
        assert!((gap - 0.25).abs() < 1e-15);
    }
}
