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

/// How many parameters one strand may gain, and how many more for each
/// other strand coming within the band of it.
const MOST: usize = 4096;
const MOST_EACH: usize = 256;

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
/// As evaluating the pcurves, and
/// [`NotDone`](ogeom_core::OgeomError::NotDone) where a chord stops
/// splitting at its limits with its pcurve's hull still reaching as far
/// as the strand beside it.
pub(crate) fn hold_boundary_clear(
    strands: &mut [Strand<Tag>],
    face: &GFace,
    snap: f64,
    tol: Tolerances,
) -> OgeomResult<()> {
    let band = strand_sag(&face.surface, tol) * HELD_SAGS;
    let boundary: Vec<Option<(usize, (f64, f64))>> = strands
        .iter()
        .map(|st| match st.tag {
            Tag::Boundary { edge, range } => Some((edge, range)),
            _ => None,
        })
        .collect();
    let curved: Vec<bool> = boundary
        .iter()
        .map(|b| {
            b.is_some_and(|(edge, _)| {
                let e = &face.edges[edge];
                !matches!(e.pcurve, PlanarCurve::Line(_))
                    || e.other_side
                        .as_ref()
                        .is_some_and(|(pc, _)| !matches!(pc, PlanarCurve::Line(_)))
            })
        })
        .collect();
    if !curved.contains(&true) {
        return Ok(());
    }
    let plane = matches!(face.surface, SurfaceGeometry::Plane(_));
    // The pcurve a strand was drawn from: the edge's own, or its other
    // side's on a seam, told apart by where they put the strand's second
    // point.
    let drawn = |i: usize, line: &[Point2]| -> OgeomResult<Option<(&PlanarCurve, Vec<f64>)>> {
        let Some((edge, sub)) = boundary[i] else {
            return Ok(None);
        };
        let e = &face.edges[edge];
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
            return Ok(Some((pcurve, parameters)));
        }
        Ok(None)
    };
    let mut lines: Vec<Vec<Point2>> = strands
        .iter_mut()
        .map(|st| std::mem::take(&mut st.polyline))
        .collect();
    let held = hold_clear(&mut lines, &curved, band, snap, drawn, tol);
    for (st, line) in strands.iter_mut().zip(lines) {
        st.polyline = line;
    }
    held
}

/// The pcurve a strand was drawn from and the parameters of its points.
type Drawn<'c> = Option<(&'c PlanarCurve, Vec<f64>)>;

/// [`hold_boundary_clear`] on the strands' polylines `lines`: those
/// marked `curved` are split along the pcurve and parameters `drawn`
/// gives for them (asked once each, with the polyline as drawn), and the
/// passes repeat until none splits a chord, so the chords each pass split
/// are held clear of the chords the others gained in it too.
fn hold_clear<'c>(
    lines: &mut [Vec<Point2>],
    curved: &[bool],
    band: f64,
    snap: f64,
    mut drawn: impl FnMut(usize, &[Point2]) -> OgeomResult<Drawn<'c>>,
    tol: Tolerances,
) -> OgeomResult<()> {
    let n = lines.len();
    let lift = |p: Point2| Point::new(p.x, p.y, 0.0);
    let mut sources: Vec<Option<Drawn<'c>>> = (0..n).map(|_| None).collect();
    let mut gained = vec![0_usize; n];
    let mut neighbours = vec![0_usize; n];
    // The strands the last pass changed; `None` before the first.
    let mut moved: Option<Vec<bool>> = None;
    let mut met = Vec::new();
    loop {
        // A strand whose box keeps the band clear of every other strand's
        // box has no chord another comes that near: only the strands
        // meeting a curved one's grown box are looked at chord by chord.
        // After the first pass, a curved strand is looked at again only
        // where a strand the last pass changed comes that near.
        let whole: Vec<Aabb> = lines
            .iter()
            .map(|line| line.iter().fold(Aabb::EMPTY, |b, &p| b.with_point(lift(p))))
            .collect();
        let apart = BoxTree::new(&whole);
        let mut looked = vec![false; n];
        let mut asked = vec![false; n];
        for i in (0..n).filter(|&i| curved[i]) {
            apart.meeting(&whole[i].expanded(band), &mut met);
            let changed_near = |j: usize| j != i && moved.as_ref().is_none_or(|m| m[j]);
            neighbours[i] = neighbours[i].max(met.len().saturating_sub(1));
            if met.iter().any(|&j| changed_near(j)) {
                asked[i] = true;
                for &j in &met {
                    looked[j] = true;
                }
            }
        }
        if !asked.contains(&true) {
            return Ok(());
        }
        // The looked strands' chords in runs, one box to a run: a run whose
        // grown box meets no other strand's is passed over whole.
        let mut runs: Vec<(usize, usize, usize)> = Vec::new();
        for (j, line) in lines.iter().enumerate() {
            let count = line.len().saturating_sub(1);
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
            lines[j][s..=e]
                .iter()
                .fold(Aabb::EMPTY, |b, &p| b.with_point(lift(p)))
        };
        let boxes: Vec<Aabb> = runs.iter().map(run_box).collect();
        let tree = BoxTree::new(&boxes);
        let mut changes: Vec<(usize, Vec<Point2>, Vec<f64>)> = Vec::new();
        for i in (0..n).filter(|&i| asked[i]) {
            let line = &lines[i];
            let (Some(&first), Some(&last)) = (line.first(), line.last()) else {
                continue;
            };
            // How near another strand comes to the chord from `a` to `b`,
            // read on the runs `among` (every run whose box meets the
            // chord's grown box must be among them), the chords leaving a
            // node of this strand's ends at that end passed over: they meet
            // it there.
            let near_among = |a: Point2, b: Point2, among: &[usize]| -> f64 {
                let probe = Aabb::of_corners(lift(a), lift(b)).expanded(band);
                let mut near = f64::INFINITY;
                for &r in among {
                    let (j, s, e) = runs[r];
                    if j == i || !probe.intersects(&boxes[r]) {
                        continue;
                    }
                    for w in lines[j][s..=e].windows(2) {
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
            let nearest = |a: Point2, b: Point2, met: &mut Vec<usize>| -> f64 {
                tree.meeting(&Aabb::of_corners(lift(a), lift(b)).expanded(band), met);
                near_among(a, b, met)
            };
            let mut crowded = false;
            for (r, run) in runs.iter().enumerate() {
                if run.0 != i {
                    continue;
                }
                // A chord's grown box lies in its run's, so the runs meeting
                // the run's are all its chords can come near.
                tree.meeting(&boxes[r].expanded(band), &mut met);
                met.retain(|&k| runs[k].0 != i);
                if met.is_empty() {
                    continue;
                }
                if line[run.1..=run.2]
                    .windows(2)
                    .any(|w| near_among(w[0], w[1], &met) <= band)
                {
                    crowded = true;
                    break;
                }
            }
            if !crowded {
                continue;
            }
            if sources[i].is_none() {
                sources[i] = Some(drawn(i, line)?);
            }
            let Some(Some((pcurve, parameters))) = &sources[i] else {
                continue;
            };
            let at = |t: f64| pcurve.point_at(t, tol);
            let count = parameters.len();
            let mut held = Vec::with_capacity(count);
            held.push(parameters[0]);
            let before = gained[i];
            let most = MOST + MOST_EACH * neighbours[i];
            for (k, w) in parameters.windows(2).enumerate() {
                let mut stack = vec![(w[0], w[1], 0_usize)];
                while let Some((t0, t1, depth)) = stack.pop() {
                    let a = if t0 == parameters[0] { first } else { at(t0)? };
                    let b = if t1 == parameters[count - 1] {
                        last
                    } else {
                        at(t1)?
                    };
                    let near = nearest(a, b, &mut met);
                    let within = |target: f64| {
                        planar_within(
                            pcurve,
                            (t0, t1),
                            ChartScales::Fixed([1.0, 1.0]),
                            target,
                            tol,
                        )
                    };
                    if near > band || within((near / 2.0).max(snap)) != Verdict::Beyond {
                        held.push(t1);
                        continue;
                    }
                    let middle = (depth < DEEPEST && gained[i] < most)
                        .then(|| planar_break(pcurve, (t0, t1)).unwrap_or(f64::midpoint(t0, t1)))
                        .filter(|m| {
                            (m - t0).abs() > tol.parametric() && (t1 - m).abs() > tol.parametric()
                        });
                    if let Some(m) = middle {
                        gained[i] += 1;
                        stack.push((m, t1, depth + 1));
                        stack.push((t0, m, depth + 1));
                        continue;
                    }
                    // Stopped short of the half: the chord still holds the
                    // pcurve clear where its hull keeps nearer than the
                    // other strand.
                    if within((near * 0.999).max(snap)) == Verdict::Beyond {
                        ogeom_bail!(
                            NotDone,
                            "a curved boundary strand's chord stopped splitting with another \
                             strand {near:.3e} from it and its pcurve's hull reaching as far"
                        );
                    }
                    held.push(t1);
                }
                debug_assert_eq!(held.last().copied(), Some(parameters[k + 1]));
            }
            if gained[i] == before {
                continue;
            }
            ogeom_core::diag!(
                Channel::Strands,
                "CLEAR strand {i}: {} chords split where another strand runs within the band",
                gained[i] - before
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
            changes.push((i, line, held));
        }
        if changes.is_empty() {
            return Ok(());
        }
        let mut changed = vec![false; n];
        for (i, line, held) in changes {
            lines[i] = line;
            if let Some(Some((_, parameters))) = &mut sources[i] {
                *parameters = held;
            }
            changed[i] = true;
        }
        moved = Some(changed);
    }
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
#[allow(clippy::unwrap_used)]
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

    /// The parabola `y = -4h x (1 - x) + lift` over `x` in `[0, 1]`, as a
    /// Bezier whose parameter is `x`.
    fn dip(h: f64, lift: f64) -> PlanarCurve {
        let knots = ogeom_math::KnotVector::new(vec![0., 0., 0., 1., 1., 1.], 2).unwrap();
        let points = vec![
            Point2::new(0.0, lift),
            Point2::new(0.5, lift - 2.0 * h),
            Point2::new(1.0, lift),
        ];
        ogeom_geom::BSpline2d::new(knots, points, Tolerances::default())
            .unwrap()
            .into()
    }

    /// Whether the segment `(c, d)` meets the region between the chord of
    /// `y = f(x)` from `x0` to `x1` and the curve itself, `f` the parabola
    /// `y = k2 x^2 + k1 x + k0`: in closed form, by the roots of the
    /// segment's gaps to the curve and to the chord.
    fn meets_between(
        (k2, k1, k0): (f64, f64, f64),
        (x0, x1): (f64, f64),
        (c, d): (Point2, Point2),
    ) -> bool {
        let f = |x: f64| (k2 * x + k1) * x + k0;
        let (lo, hi) = (x0.max(c.x.min(d.x)), x1.min(c.x.max(d.x)));
        if lo > hi {
            return false;
        }
        let slope = (d.y - c.y) / (d.x - c.x);
        let chord_slope = (f(x1) - f(x0)) / (x1 - x0);
        // The segment's height over the curve, a quadratic, and over the
        // chord, a line, as functions of x.
        let (u2, u1, u0) = (-k2, slope - k1, c.y - slope * c.x - k0);
        let (v1, v0) = (
            slope - chord_slope,
            c.y - slope * c.x - (f(x0) - chord_slope * x0),
        );
        let inside = |x: f64| x >= lo && x <= hi;
        let mut roots = Vec::new();
        if v1 != 0.0 {
            roots.push(-v0 / v1);
        }
        let disc = u1 * u1 - 4.0 * u2 * u0;
        if u2 != 0.0 && disc >= 0.0 {
            roots.push((-u1 + disc.sqrt()) / (2.0 * u2));
            roots.push((-u1 - disc.sqrt()) / (2.0 * u2));
        }
        if roots.into_iter().any(inside) {
            return true;
        }
        let x = f64::midpoint(lo, hi);
        ((u2 * x + u1) * x + u0) * (v1 * x + v0) <= 0.0
    }

    /// Two curved strands a little apart, the lower drawn in three chords
    /// whose middle one stands further from its arc than the upper arc
    /// does, the upper drawn as one chord far above that middle one. The
    /// upper strand's chords, split where they cross the lower's, come to
    /// lie between the lower's middle chord and its arc, which was held
    /// only against the upper's first chord. Once neither strand splits a
    /// chord more, no chord of one meets the region between a chord of the
    /// other and its arc.
    #[test]
    fn two_curved_strands_held_in_one_pass_are_held_clear_of_each_other() {
        let tol = Tolerances::default();
        let (h, g) = (0.01, 3e-4);
        let (lower, upper) = (dip(h, 0.0), dip(h, g));
        let at = |c: &PlanarCurve, ts: &[f64]| -> Vec<Point2> {
            ts.iter().map(|&t| c.point_at(t, tol).unwrap()).collect()
        };
        let mut lines = vec![
            at(&lower, &[0.0, 0.375, 0.625, 1.0]),
            at(&upper, &[0.0, 1.0]),
        ];
        let curves = [&lower, &upper];
        let starts = [vec![0.0, 0.375, 0.625, 1.0], vec![0.0, 1.0]];
        hold_clear(
            &mut lines,
            &[true, true],
            0.02,
            1e-9,
            |i, _| Ok(Some((curves[i], starts[i].clone()))),
            tol,
        )
        .unwrap();
        for (i, j, lift) in [(0, 1, 0.0), (1, 0, g)] {
            let parabola = (4.0 * h, -4.0 * h, lift);
            for chord in lines[i].windows(2) {
                for other in lines[j].windows(2) {
                    assert!(
                        !meets_between(parabola, (chord[0].x, chord[1].x), (other[0], other[1])),
                        "strand {j}'s chord {other:?} meets strand {i}'s chord {chord:?} and its arc"
                    );
                }
            }
        }
    }
}
