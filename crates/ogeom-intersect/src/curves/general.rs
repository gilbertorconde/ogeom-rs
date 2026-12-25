//! The general path: curves sampled into segments, seeded, and polished onto crossings.

use super::*;
use ogeom_math::Aabb;

// --- the general path --------------------------------------------------------

/// Sampled segments of one curve, with the parameters they span.
pub(super) struct Sampled<P> {
    pub(super) points: Vec<P>,
    pub(super) parameters: Vec<f64>,
}

/// How far a sampled segment may stand from its piece of curve, as a
/// share of the segment's length: a piece that flat runs along its
/// segment, so two pieces meet only where their segments come within the
/// share of each other's lengths, and a solve started there stays on them.
pub(super) const FLAT_SHARE: f64 = 0.125;

/// The most samples a curve is held by.
const MOST_SAMPLES: usize = 4096;

/// `n` even steps over `(lo, hi)`, with the corners `kinks` among them.
fn even_with(lo: f64, hi: f64, n: usize, kinks: Vec<f64>, tol: Tolerances) -> Vec<f64> {
    #[allow(clippy::cast_precision_loss)]
    let mut parameters: Vec<f64> = (0..=n)
        .map(|i| lo + (hi - lo) * i as f64 / n as f64)
        .collect();
    if !kinks.is_empty() {
        parameters.extend(kinks);
        parameters.sort_by(f64::total_cmp);
        parameters.dedup_by(|x, y| (*x - *y).abs() <= tol.parametric());
    }
    parameters
}

/// How many runs of a curve's samples are boxed by its hull, to tell
/// which runs come near the other curve.
const RUNS: usize = 8;

/// The curve's even samples with its corners: `n` even steps and every
/// corner between them.
fn even_2d(curve: &PlanarCurve, n: usize, tol: Tolerances) -> Vec<f64> {
    let (lo, hi) = curve.domain();
    even_with(
        lo,
        hi,
        n,
        ogeom_geom::span_hull::planar_kinks(curve, (lo, hi)),
        tol,
    )
}

/// [`even_2d`] for a curve in space.
fn even_3d(curve: &Curve, n: usize, tol: Tolerances) -> Vec<f64> {
    let (lo, hi) = curve.domain();
    even_with(
        lo,
        hi,
        n,
        ogeom_geom::span_hull::space_kinks(curve, (lo, hi)),
        tol,
    )
}

/// The index ranges of `RUNS` runs of `count` samples, each sharing its
/// last sample with the next run's first.
fn runs(count: usize) -> Vec<(usize, usize)> {
    if count < 2 {
        return Vec::new();
    }
    let steps = count - 1;
    let each = steps.div_ceil(RUNS).max(1);
    (0..steps)
        .step_by(each)
        .map(|s| (s, (s + each).min(steps)))
        .collect()
}

/// A box holding the curve over each run of `parameters`, as `bound`
/// gives it, grown by `grow`; `None`, standing for all space,
/// where it has none.
fn run_boxes(
    parameters: &[f64],
    bound: impl Fn((f64, f64)) -> Option<Aabb>,
    grow: f64,
) -> Vec<(usize, usize, Option<Aabb>)> {
    runs(parameters.len())
        .into_iter()
        .map(|(s, e)| {
            let boxed = bound((parameters[s], parameters[e])).map(|b| b.expanded(grow));
            (s, e, boxed)
        })
        .collect()
}

/// `parameters` with the steps of every run whose box meets one of
/// `other`'s split by `hold`, which holds a run's pieces flat. Pieces in
/// runs whose hulls stand apart cannot meet, so how flat they lie there
/// tells nothing.
fn held_near(
    parameters: Vec<f64>,
    mine: &[(usize, usize, Option<Aabb>)],
    other: &[(usize, usize, Option<Aabb>)],
    hold: impl Fn(&mut Vec<f64>),
) -> Vec<f64> {
    let Some(&first) = parameters.first() else {
        return parameters;
    };
    let mut held = Vec::with_capacity(parameters.len());
    held.push(first);
    for &(s, e, boxed) in mine {
        let run = &parameters[s..=e];
        let meets = |b: &Option<Aabb>| match (b, &boxed) {
            (Some(b), Some(boxed)) => b.intersects(boxed),
            _ => true,
        };
        if other.iter().any(|(_, _, b)| meets(b)) {
            let mut run = run.to_vec();
            hold(&mut run);
            held.extend_from_slice(&run[1..]);
        } else {
            held.extend_from_slice(&run[1..]);
        }
    }
    held
}

/// The points at `parameters`, those the curve gives.
fn sampled<P>(parameters: Vec<f64>, at: impl Fn(f64) -> Option<P>) -> Sampled<P> {
    let mut points = Vec::with_capacity(parameters.len());
    let mut kept = Vec::with_capacity(parameters.len());
    for t in parameters {
        if let Some(p) = at(t) {
            points.push(p);
            kept.push(t);
        }
    }
    Sampled {
        points,
        parameters: kept,
    }
}

/// Both curves' samples: `n` even steps and every corner, and where a run
/// of one comes near the other, by bounds on both, the steps split until
/// each piece of the curve lies within [`FLAT_SHARE`] of its segment's
/// length of it. Even steps alone read a lobe narrower than a step as the
/// straight segment across it.
fn sample_2d_pair(
    a: &PlanarCurve,
    b: &PlanarCurve,
    n: usize,
    tol: Tolerances,
) -> (Sampled<Point2>, Sampled<Point2>) {
    let boxes = |c: &PlanarCurve, parameters: &[f64]| {
        run_boxes(
            parameters,
            |range| {
                ogeom_geom::span_hull::chart_hull(c, range, tol).map(|points| {
                    let lifted: Vec<Point> =
                        points.iter().map(|p| Point::new(p.x, p.y, 0.0)).collect();
                    Aabb::of_points(&lifted)
                })
            },
            tol.confusion(),
        )
    };
    let hold = |c: &PlanarCurve, run: &mut Vec<f64>| {
        ogeom_geom::span_hull::hold_chart_spans_flat(
            c,
            run,
            FLAT_SHARE,
            tol.confusion(),
            MOST_SAMPLES / RUNS,
            tol,
        );
    };
    let (pa, pb) = (even_2d(a, n, tol), even_2d(b, n, tol));
    let (ba, bb) = (boxes(a, &pa), boxes(b, &pb));
    let pa = held_near(pa, &ba, &bb, |run| hold(a, run));
    let pb = held_near(pb, &bb, &ba, |run| hold(b, run));
    (
        sampled(pa, |t| a.point_at(t, tol).ok()),
        sampled(pb, |t| b.point_at(t, tol).ok()),
    )
}

/// A curve in space's samples: `n` even steps and every corner between
/// them.
pub(super) fn sample_3d(curve: &Curve, n: usize, tol: Tolerances) -> Sampled<Point> {
    sampled(even_3d(curve, n, tol), |t| curve.point_at(t, tol).ok())
}

pub(super) fn general_2d(
    a: &PlanarCurve,
    b: &PlanarCurve,
    options: CurveCurveOptions,
    tol: Tolerances,
) -> OgeomResult<CurveIntersection<Point2>> {
    let (sa, sb) = sample_2d_pair(a, b, options.samples, tol);

    let segment = |s: &Sampled<Point2>, i: usize| (s.points[i - 1], s.points[i]);
    let seed = |s: &Sampled<Point2>, i: usize, t: f64| {
        s.parameters[i - 1] + (s.parameters[i] - s.parameters[i - 1]) * t
    };
    let mut crossings: Vec<Crossing<Point2>> = Vec::new();
    for i in 1..sa.points.len() {
        for j in 1..sb.points.len() {
            let Some((ta, tb)) = segments_cross_2d(segment(&sa, i), segment(&sb, j)) else {
                continue;
            };
            if let Some(found) = polish_2d(a, b, seed(&sa, i, ta), seed(&sb, j, tb), options, tol) {
                push_unique_2d(&mut crossings, found, tol);
            }
        }
    }

    // Each piece lies within its share of its segment, so two pieces that
    // meet have segments that cross or come within the two shares of each
    // other: a crossing where the pieces bow past each other between
    // samples leaves the segments apart. Such a pair is seeded at its
    // closest approach, where that is the nearest among its neighbours and
    // no crossing found already lies within the two segments' reach.
    let slack = |s: &Sampled<Point2>, i: usize| {
        FLAT_SHARE.mul_add(s.points[i - 1].distance(s.points[i]), tol.confusion())
    };
    let lift = |p: Point2| Point::new(p.x, p.y, 0.0);
    let apart = |(a0, a1): (Point2, Point2), (b0, b1): (Point2, Point2), within: f64| {
        a0.x.max(a1.x) + within < b0.x.min(b1.x)
            || b0.x.max(b1.x) + within < a0.x.min(a1.x)
            || a0.y.max(a1.y) + within < b0.y.min(b1.y)
            || b0.y.max(b1.y) + within < a0.y.min(a1.y)
    };
    let approach = |i: usize, j: usize| -> Option<(f64, f64, f64)> {
        if i == 0 || j == 0 || i >= sa.points.len() || j >= sb.points.len() {
            return None;
        }
        let (pa, pb) = (segment(&sa, i), segment(&sb, j));
        let within = slack(&sa, i) + slack(&sb, j);
        if apart(pa, pb, within) {
            return Some((0.0, 0.0, f64::INFINITY));
        }
        if segments_cross_2d(pa, pb).is_some() {
            return Some((0.0, 0.0, 0.0));
        }
        let (ta, tb, gap) =
            segments_approach_3d((lift(pa.0), lift(pa.1)), (lift(pb.0), lift(pb.1)));
        Some((ta, tb, gap))
    };
    for i in 1..sa.points.len() {
        for j in 1..sb.points.len() {
            let Some((ta, tb, gap)) = approach(i, j) else {
                continue;
            };
            if gap == 0.0 || gap > slack(&sa, i) + slack(&sb, j) {
                continue;
            }
            let lowest = [(i - 1, j), (i + 1, j), (i, j - 1), (i, j + 1)]
                .into_iter()
                .filter_map(|(x, y)| approach(x, y))
                .all(|(_, _, other)| other >= gap);
            if !lowest {
                continue;
            }
            let (pa, pb) = (segment(&sa, i), segment(&sb, j));
            let near = pa.0.distance(pa.1) + pb.0.distance(pb.1);
            let at = pa.0 + (pa.1 - pa.0) * ta;
            if crossings.iter().any(|c| c.point.distance(at) <= near) {
                continue;
            }
            if let Some(found) = polish_2d(a, b, seed(&sa, i, ta), seed(&sb, j, tb), options, tol) {
                push_unique_2d(&mut crossings, found, tol);
            }
        }
    }
    sort_crossings(&mut crossings);
    Ok(CurveIntersection {
        crossings,
        overlaps: Vec::new(),
    })
}

pub(super) fn general_3d(
    a: &Curve,
    b: &Curve,
    options: CurveCurveOptions,
    tol: Tolerances,
) -> OgeomResult<CurveIntersection<Point>> {
    let sa = sample_3d(a, options.samples, tol);
    let sb = sample_3d(b, options.samples, tol);

    // Segment pairs whose closest approach is within reach seed the polish.
    // The threshold is the sampling sag plus the acceptable gap: what could
    // converge is seeded, what could not is skipped.
    let mut reach = options.gap;
    for s in [&sa, &sb] {
        let longest = s
            .points
            .windows(2)
            .map(|w| w[0].distance(w[1]))
            .fold(0.0_f64, f64::max);
        reach += longest;
    }

    // Where the first curve runs along the second, every segment pair near
    // the stretch is in reach, and each seeds a polish that lands on the
    // same shared support the overlap pass reports whole and removes the
    // crossings of. So the samples' feet are found first, and a segment of
    // the first curve lying wholly in such a stretch seeds nothing: a
    // section along an edge would otherwise run thousands of polishes for
    // crossings that are all discarded.
    let segments_b = Segments::of(&sb);
    let feet: Vec<Option<(f64, f64)>> = sa
        .points
        .iter()
        .map(|p| foot_via_samples(b, &sb, &segments_b, *p, tol))
        .collect();
    let overlaps = if hugging_runs(&feet, options.gap).contains(&true) {
        shared_support_3d(a, b, &sa, (&sb, &segments_b), &feet, options, tol)
    } else {
        Vec::new()
    };
    let shared = |lo: f64, hi: f64| {
        overlaps.iter().any(|o| {
            let (from, to) = order(o.on_a.0, o.on_a.1);
            lo >= from && hi <= to
        })
    };

    // Every segment pair's closest approach, then seeds only where it is a
    // local minimum among the neighbouring pairs. Each crossing sits in
    // such a basin; the pairs round it would all polish to the same place.
    // Two curves running near each other (a section beside the edge it was
    // cut along) put hundreds of pairs in reach, and polishing every one
    // finds the same few crossings over and over.
    let (na, nb) = (sa.points.len(), sb.points.len());
    // Pairs whose boxes stand further apart than the reach cannot be in
    // it: they are not measured, and read as out of reach, which is what
    // measuring them would have said, for the reach test and for the
    // basin test alike.
    let boxes = |s: &Sampled<Point>| -> Vec<(Point, Point)> {
        s.points
            .windows(2)
            .map(|w| {
                (
                    Point::new(w[0].x.min(w[1].x), w[0].y.min(w[1].y), w[0].z.min(w[1].z)),
                    Point::new(w[0].x.max(w[1].x), w[0].y.max(w[1].y), w[0].z.max(w[1].z)),
                )
            })
            .collect()
    };
    let (boxes_a, boxes_b) = (boxes(&sa), &segments_b.boxes);
    let apart = |x: &(Point, Point), y: &(Point, Point)| {
        x.0.x - y.1.x > reach
            || y.0.x - x.1.x > reach
            || x.0.y - y.1.y > reach
            || y.0.y - x.1.y > reach
            || x.0.z - y.1.z > reach
            || y.0.z - x.1.z > reach
    };
    let mut approach: Vec<(f64, f64, f64)> =
        Vec::with_capacity(na.saturating_sub(1) * nb.saturating_sub(1));
    for i in 1..na {
        for j in 1..nb {
            approach.push(if apart(&boxes_a[i - 1], &boxes_b[j - 1]) {
                (0.0, 0.0, f64::INFINITY)
            } else {
                segments_approach_3d(
                    (sa.points[i - 1], sa.points[i]),
                    (sb.points[j - 1], sb.points[j]),
                )
            });
        }
    }
    let cols = nb.saturating_sub(1);
    let gap_at = |i: usize, j: usize| approach[(i - 1) * cols + (j - 1)].2;
    // Lowest along either curve: a pair nearer than both its neighbours in
    // the first curve's direction, or in the second's.
    let basin = |i: usize, j: usize| {
        let here = gap_at(i, j);
        let along_a = (i.saturating_sub(1).max(1)..=(i + 1).min(na - 1))
            .all(|p| p == i || here <= gap_at(p, j));
        let along_b = (j.saturating_sub(1).max(1)..=(j + 1).min(nb - 1))
            .all(|q| q == j || here <= gap_at(i, q));
        along_a || along_b
    };
    let mut crossings: Vec<Crossing<Point>> = Vec::new();
    for i in 1..na {
        let (lo, hi) = order(sa.parameters[i - 1], sa.parameters[i]);
        if shared(lo, hi) {
            continue;
        }
        for j in 1..nb {
            let (ta, tb, gap) = approach[(i - 1) * cols + (j - 1)];
            if gap > reach || !basin(i, j) {
                continue;
            }
            let seed_a = sa.parameters[i - 1] + (sa.parameters[i] - sa.parameters[i - 1]) * ta;
            let seed_b = sb.parameters[j - 1] + (sb.parameters[j] - sb.parameters[j - 1]) * tb;
            if let Some(found) = polish_3d(a, b, seed_a, seed_b, options, tol) {
                push_unique_3d(a, &mut crossings, found, tol);
            }
        }
    }
    sort_crossings(&mut crossings);

    // A tangential contact is one crossing, however many the polish
    // returns. Where two curves touch, the stationarity conditions go flat
    // along the contact: every seed converges somewhere in a valley the
    // width of the gap, and an arc ending on the line it is tangent to
    // comes back as thirty crossings inside a micron or two. Consecutive
    // crossings with the first curve staying within the gap of the second
    // all the way between them are the same contact, and the nearest
    // approach among them speaks for it.
    if crossings.len() > 1 {
        let mut merged: Vec<Crossing<Point>> = Vec::with_capacity(crossings.len());
        let mut run_start: Option<Point> = None;
        for c in crossings {
            if let Some(last) = merged.last_mut()
                && contact_between_3d(a, b, last, &c, options, tol)
            {
                let start = run_start.get_or_insert(last.point);
                let reach = start.distance(c.point).max(last.reach);
                if c.gap < last.gap {
                    *last = c;
                }
                last.reach = reach;
                continue;
            }
            run_start = None;
            merged.push(c);
        }
        // A touch astride the first curve's period seam comes back as a
        // crossing at each end of the parameter range; the two are one
        // contact as well.
        if merged.len() > 1 && a.is_periodic() {
            let (lo, hi) = a.domain();
            let (first, last) = (merged[0], merged[merged.len() - 1]);
            let wrapped = Crossing {
                on_a: first.on_a + (hi - lo),
                ..first
            };
            if contact_between_3d(a, b, &last, &wrapped, options, tol) {
                let reach = last
                    .reach
                    .max(first.reach)
                    .max(last.point.distance(first.point));
                let keep = if first.gap <= last.gap {
                    0
                } else {
                    merged.len() - 1
                };
                merged[keep].reach = reach;
                if keep == 0 {
                    merged.pop();
                } else {
                    merged.remove(0);
                }
            }
        }
        crossings = merged;
    }

    // Stretches where the first curve stays within the gap of the second
    // are shared support, not a row of crossings. A fitted section tracing
    // the arc it was cut along wobbles about it by less than the gap and
    // "crosses" it at every wobble; read as crossings, those shatter the
    // curve into hundreds of pieces and pave the edge at each. So every
    // sample of the first curve asks its foot on the second, a run of
    // consecutive samples within the gap is an overlap with its ends
    // bisected to parametric resolution, and the crossings inside it are
    // the overlap's, not the caller's.
    if !overlaps.is_empty() {
        crossings.retain(|c| {
            !overlaps.iter().any(|o| {
                let (lo, hi) = order(o.on_a.0, o.on_a.1);
                c.on_a >= lo - tol.parametric() && c.on_a <= hi + tol.parametric()
            })
        });
    }
    // Every surviving crossing owns the valley it sits in: how far along the
    // first curve the second stays within the caller's gap. A transversal
    // crossing leaves the gap within a gap's length and says nothing; a
    // tangential one (a line touching a fitted rim that wobbles about its
    // circle by the fit's budget) stays inside for the root of gap times
    // radius on either side, and the polish lands on whichever wobble's
    // floor it found. The consumer placing a vertex there owns that much
    // doubt, which the spread of several polished crossings only stated
    // when there were several. A valley longer than a tangency's (the
    // radius being at most the shorter curve's length) is a shared stretch
    // the overlap pass speaks for, not a crossing's to own.
    let gap = options.gap.max(tol.confusion());
    let extent = {
        let along = |s: &Sampled<Point>| {
            s.points
                .windows(2)
                .map(|w| w[0].distance(w[1]))
                .sum::<f64>()
        };
        along(&sa).min(along(&sb))
    };
    let cap = 4.0 * (gap * extent).sqrt();
    for c in &mut crossings {
        let ends = valley_ends_3d(a, c.on_a, gap, tol, &|q| {
            distance_to_curve_3d(b, &sb, &segments_b, q, tol)
        });
        let valley = valley_span_3d(a, c, &ends, tol);
        if valley > gap * 8.0 && valley <= cap {
            c.reach = c.reach.max(valley);
        }
    }
    Ok(CurveIntersection {
        crossings,
        overlaps,
    })
}

/// Whether the first curve stays within the gap of the second all the way
/// from one crossing to the next: three stations between them, each foot
/// seeded from the crossings' own parameters.
fn contact_between_3d(
    a: &Curve,
    b: &Curve,
    from: &Crossing<Point>,
    to: &Crossing<Point>,
    options: CurveCurveOptions,
    tol: Tolerances,
) -> bool {
    if (to.on_a - from.on_a).abs() <= tol.parametric() {
        return true;
    }
    (1..=3).all(|k| {
        let f = f64::from(k) / 4.0;
        let t = from.on_a + (to.on_a - from.on_a) * f;
        let seed = from.on_b + (to.on_b - from.on_b) * f;
        a.point_at(t, tol)
            .ok()
            .and_then(|p| foot_on_3d(b, p, seed, tol))
            .is_some_and(|(_, gap)| gap <= options.gap)
    })
}

/// A sampled curve's segments boxed, for the scans for a point's nearest
/// segment: a segment whose box stands further from the point than the
/// nearest found so far, past the rounding of either distance, is not
/// nearer, and is passed over without changing what the scan finds.
pub(super) struct Segments {
    boxes: Vec<(Point, Point)>,
    blocks: smallvec::SmallVec<[ogeom_math::Aabb; 16]>,
    /// The largest coordinate among the samples.
    size: f64,
    /// The segment last found nearest, which the next scan starts from.
    last: core::cell::Cell<usize>,
}

impl Segments {
    // Eight segments per box keeps the default 128-segment scan to
    // sixteen coarse tests and a short run around the nearest segment.
    const BLOCK: usize = 8;

    pub(super) fn of(s: &Sampled<Point>) -> Self {
        let boxes: Vec<_> = s
            .points
            .windows(2)
            .map(|w| {
                (
                    Point::new(w[0].x.min(w[1].x), w[0].y.min(w[1].y), w[0].z.min(w[1].z)),
                    Point::new(w[0].x.max(w[1].x), w[0].y.max(w[1].y), w[0].z.max(w[1].z)),
                )
            })
            .collect();
        let mut blocks = smallvec::SmallVec::new();
        // A non-finite sample need not lie in the box of its neighbours.
        if s.points.iter().all(|p| p.is_finite()) {
            for start in (0..boxes.len()).step_by(Self::BLOCK) {
                let end = (start + Self::BLOCK).min(boxes.len());
                blocks.push(ogeom_math::Aabb::of_points(&s.points[start..=end]));
            }
        }
        let size = s.points.iter().fold(0.0_f64, |m, p| {
            m.max(p.x.abs()).max(p.y.abs()).max(p.z.abs())
        });
        Self {
            boxes,
            blocks,
            size,
            last: core::cell::Cell::new(0),
        }
    }

    /// Visit possible nearest segments in sample order, so ties go to the
    /// first. A block encloses each segment box, so each component of its
    /// distance is no larger. The rejection limit can only decrease.
    /// The visitor returns a distance only on a new best.
    pub(super) fn scan(
        &self,
        p: Point,
        mut bound: f64,
        mut visit: impl FnMut(usize) -> Option<f64>,
    ) {
        // A non-finite sample leaves the blocks empty. Even a leaf box
        // can lose a NaN coordinate when taking the min and max.
        if self.blocks.is_empty() || !p.is_finite() {
            for j in 1..=self.boxes.len() {
                let _ = visit(j);
            }
            return;
        }
        if !bound.is_finite() {
            bound = f64::INFINITY;
        }
        // The clamped chord fraction lies in [0, 1]. Allow 64 epsilons
        // at coordinate scale for reconstructing its point, subtracting
        // the query and rounding both three-component norms.
        const ROUNDING: f64 = 64.0 * f64::EPSILON;
        let size = self.size.max(p.x.abs()).max(p.y.abs()).max(p.z.abs());
        // Each norm accumulates three squared components. With subnormal
        // squares, even one unit of absolute error per component can move
        // a norm by sqrt(3 * min_subnormal). Four covers both norms.
        let padding = (ROUNDING * size).max(4.0 * f64::from_bits(1).sqrt());
        let mut limit = bound + padding;
        // An overflowing squared norm cannot rule out a finite segment gap.
        let beyond = |d: f64, limit: f64| d.is_finite() && d > limit;
        let out = |x: f64, l: f64, h: f64| (l - x).max(x - h).max(0.0);
        let blocks = self.blocks.iter().zip(self.boxes.chunks(Self::BLOCK));
        for (block, (bbox, boxes)) in blocks.enumerate() {
            if beyond(bbox.distance_to(p), limit) {
                continue;
            }
            for (offset, &(lo, hi)) in boxes.iter().enumerate() {
                let off = ogeom_math::Vector::new(
                    out(p.x, lo.x, hi.x),
                    out(p.y, lo.y, hi.y),
                    out(p.z, lo.z, hi.z),
                );
                if beyond(off.magnitude(), limit) {
                    continue;
                }
                if let Some(gap) = visit(block * Self::BLOCK + offset + 1) {
                    bound = bound.min(gap);
                    limit = bound + padding;
                }
            }
        }
    }
}

/// The foot of a point on the second curve, seeded from its sampled
/// polyline's nearest segment: the parameter and the distance there.
pub(super) fn foot_via_samples(
    b: &Curve,
    sb: &Sampled<Point>,
    segments: &Segments,
    p: Point,
    tol: Tolerances,
) -> Option<(f64, f64)> {
    let approach = |j: usize| segments_approach_3d((p, p), (sb.points[j - 1], sb.points[j]));
    // The segment nearest the last point asked about bounds the nearest
    // to this one, which the scan then finds in the same order as ever.
    let hint = segments.last.get();
    let bound = if hint >= 1 && hint < sb.points.len() {
        approach(hint).2
    } else {
        f64::INFINITY
    };
    let mut seed = (f64::INFINITY, 0.0);
    segments.scan(p, bound, |j| {
        let (_, tb, gap) = approach(j);
        if gap < seed.0 {
            seed = (
                gap,
                sb.parameters[j - 1] + (sb.parameters[j] - sb.parameters[j - 1]) * tb,
            );
            segments.last.set(j);
            Some(gap)
        } else {
            None
        }
    });
    if cfg!(debug_assertions) {
        let mut every = (f64::INFINITY, 0.0);
        for j in 1..sb.points.len() {
            let (_, tb, gap) = segments_approach_3d((p, p), (sb.points[j - 1], sb.points[j]));
            if gap < every.0 {
                every = (
                    gap,
                    sb.parameters[j - 1] + (sb.parameters[j] - sb.parameters[j - 1]) * tb,
                );
            }
        }
        assert!(
            every.0.to_bits() == seed.0.to_bits() && every.1.to_bits() == seed.1.to_bits(),
            "boxed scan found {seed:?}, every segment {every:?}"
        );
    }
    if !seed.0.is_finite() {
        return None;
    }
    foot_on_3d(b, p, seed.1, tol)
}

/// Which samples of the first curve lie in a run of two or more whose feet
/// on the second are within the gap: the stretches [`shared_support_3d`]
/// reports as overlaps, sample by sample.
fn hugging_runs(feet: &[Option<(f64, f64)>], gap: f64) -> Vec<bool> {
    let within = |i: usize| feet[i].is_some_and(|(_, g)| g <= gap);
    let mut out = vec![false; feet.len()];
    let mut i = 0;
    while i < feet.len() {
        if !within(i) {
            i += 1;
            continue;
        }
        let start = i;
        while i + 1 < feet.len() && within(i + 1) {
            i += 1;
        }
        if i > start {
            out[start..=i].fill(true);
        }
        i += 1;
    }
    out
}

/// Runs of the first curve's samples whose feet on the second lie within
/// the gap, each bisected to its parametric ends.
fn shared_support_3d(
    a: &Curve,
    b: &Curve,
    sa: &Sampled<Point>,
    (sb, segments_b): (&Sampled<Point>, &Segments),
    feet: &[Option<(f64, f64)>],
    options: CurveCurveOptions,
    tol: Tolerances,
) -> Vec<Overlap> {
    let hugs = |t: f64| -> Option<(f64, f64)> {
        let p = a.point_at(t, tol).ok()?;
        let (s, gap) = foot_via_samples(b, sb, segments_b, p, tol)?;
        (gap <= options.gap).then_some((s, gap))
    };
    let within = |i: usize| feet[i].is_some_and(|(_, gap)| gap <= options.gap);

    let mut overlaps = Vec::new();
    let mut i = 0;
    while i < sa.points.len() {
        if !within(i) {
            i += 1;
            continue;
        }
        let start = i;
        while i + 1 < sa.points.len() && within(i + 1) {
            i += 1;
        }
        let end = i;
        i += 1;
        if end == start {
            continue;
        }
        // The run's ends: where the samples stop hugging, bisected between
        // the last inside sample and the first outside one.
        let refine = |inside: usize, outside: Option<usize>| -> (f64, f64) {
            let (mut t_in, s_in) = (sa.parameters[inside], feet[inside].map_or(0.0, |f| f.0));
            let Some(out) = outside else {
                return (t_in, s_in);
            };
            let mut s_at = s_in;
            let mut t_out = sa.parameters[out];
            for _ in 0..48 {
                if (t_out - t_in).abs() <= tol.parametric() {
                    break;
                }
                let mid = f64::midpoint(t_in, t_out);
                match hugs(mid) {
                    Some((s, _)) => {
                        t_in = mid;
                        s_at = s;
                    }
                    None => t_out = mid,
                }
            }
            (t_in, s_at)
        };
        let (lo_a, lo_b) = refine(start, start.checked_sub(1));
        let (hi_a, mut hi_b) = refine(end, (end + 1 < sa.points.len()).then_some(end + 1));
        // On a periodic second curve the run may pass its seam: its feet
        // are followed from the start, each taken a whole turn nearest the
        // last, and the far end read beside the last of them, so the run
        // keeps the way round it goes. A trim of one holds its feet in its
        // window, which no run passes the seam of.
        if b.is_periodic() && !matches!(b, Curve::Trimmed(_)) {
            let (from, to) = b.domain();
            let period = to - from;
            let mut last = lo_b;
            for foot in feet[start..=end].iter().flatten() {
                last = foot.0 + period * ((last - foot.0) / period).round();
            }
            hi_b += period * ((last - hi_b) / period).round();
        }
        if hi_a - lo_a <= tol.parametric() || (hi_b - lo_b).abs() <= tol.parametric() {
            continue;
        }
        overlaps.push(Overlap {
            on_a: (lo_a, hi_a),
            on_b: (lo_b, hi_b),
        });
    }
    overlaps
}

/// Newton on the foot-point condition `(c(s) - p) . c'(s) = 0` from a seed,
/// clamped to the curve's domain; the parameter and the distance there.
pub(super) fn foot_on_3d(
    curve: &Curve,
    p: Point,
    seed: f64,
    tol: Tolerances,
) -> Option<(f64, f64)> {
    let mut s = clamp_3d(curve, seed);
    let mut best = (s, curve.point_at(s, tol).ok()?.distance(p));
    for _ in 0..30 {
        let d = curve.derivatives_at(s, 2, tol).ok()?;
        let zero = ogeom_math::Vector::ZERO;
        let (c, d1, d2) = (
            d.first().copied().unwrap_or(zero),
            d.get(1).copied().unwrap_or(zero),
            d.get(2).copied().unwrap_or(zero),
        );
        let gap = c - (p - Point::ORIGIN);
        let g = gap.dot(d1);
        let dg = d1.dot(d1) + gap.dot(d2);
        if dg.abs() <= f64::MIN_POSITIVE {
            break;
        }
        let next = clamp_3d(curve, s - g / dg);
        let dist = curve.point_at(next, tol).ok()?.distance(p);
        let moved = (next - s).abs();
        s = next;
        if dist < best.1 {
            best = (s, dist);
        }
        if moved <= tol.parametric() {
            break;
        }
    }
    Some(best)
}

/// Newton on `c1(t) - c2(s) = 0` in the plane.
fn polish_2d(
    a: &PlanarCurve,
    b: &PlanarCurve,
    seed_a: f64,
    seed_b: f64,
    options: CurveCurveOptions,
    tol: Tolerances,
) -> Option<Crossing<Point2>> {
    let system = |x: &[f64; 2]| {
        let (t, s) = (clamp_2d(a, x[0]), clamp_2d(b, x[1]));
        let pa = a.point_at(t, tol).unwrap_or(Point2::ORIGIN);
        let pb = b.point_at(s, tol).unwrap_or(Point2::ORIGIN);
        let da = a
            .d1_at(t, tol)
            .unwrap_or(ogeom_math::Vector2::new(0.0, 0.0));
        let db = b
            .d1_at(s, tol)
            .unwrap_or(ogeom_math::Vector2::new(0.0, 0.0));
        ([pa.x - pb.x, pa.y - pb.y], [[da.x, -db.x], [da.y, -db.y]])
    };
    let criteria = solve::Criteria {
        residual: tol.confusion() * 0.01,
        step: tol.parametric(),
        max_iterations: 40,
    };
    let found = solve::newton_system_fixed(system, [seed_a, seed_b], criteria).ok()?;
    let (t, s) = (clamp_2d(a, found.0[0]), clamp_2d(b, found.0[1]));
    let pa = a.point_at(t, tol).ok()?;
    let pb = b.point_at(s, tol).ok()?;
    let gap = pa.distance(pb);
    if gap > options.gap {
        return None;
    }
    Some(Crossing {
        on_a: t,
        on_b: s,
        point: pa,
        gap,
        reach: 0.0,
    })
}

/// Gauss-Newton on the closest approach of two space curves.
///
/// Three equations would be overdetermined for two unknowns, so the system is
/// the two *stationarity* conditions (the gap vector perpendicular to both
/// tangents), whose solutions are the local closest approaches. The gap test
/// afterwards decides whether the approach found is a crossing.
///
/// Newton damped on the stationarity residual can settle where that residual
/// is least without being zero: a fitted curve that all but stops along its
/// parameter, as a fit through a sharp turn can, holds every seed nearby at
/// such a point, short of a crossing beside it. Where the solve ends there
/// without converging, the approach is walked on by alternating feet, each
/// curve's point dropped onto the other, which never lets the gap grow, and
/// polished again from where the walk stops.
fn polish_3d(
    a: &Curve,
    b: &Curve,
    seed_a: f64,
    seed_b: f64,
    options: CurveCurveOptions,
    tol: Tolerances,
) -> Option<Crossing<Point>> {
    let (t, s, converged) = stationary_3d(a, b, seed_a, seed_b, tol)?;
    let mut found = crossing_at_3d(a, b, t, s, tol)?;
    if found.gap > options.gap && !converged {
        let (t, s) = alternating_feet_3d(a, b, t, s, found.gap, tol)?;
        let walked = crossing_at_3d(a, b, t, s, tol)?;
        let polished = stationary_3d(a, b, t, s, tol)
            .and_then(|(t, s, _)| crossing_at_3d(a, b, t, s, tol))
            .filter(|p| p.gap < walked.gap);
        found = polished.unwrap_or(walked);
    }
    (found.gap <= options.gap).then_some(found)
}

/// The two curves' points at `t` and `s` as a crossing, with their gap.
fn crossing_at_3d(
    a: &Curve,
    b: &Curve,
    t: f64,
    s: f64,
    tol: Tolerances,
) -> Option<Crossing<Point>> {
    let pa = a.point_at(t, tol).ok()?;
    let pb = b.point_at(s, tol).ok()?;
    Some(Crossing {
        on_a: t,
        on_b: s,
        point: pa,
        gap: pa.distance(pb),
        reach: 0.0,
    })
}

/// From `t` on the first curve and `s` on the second, `gap` apart, each
/// point's foot on the other curve in turn while the gap falls by more than
/// a hundredth of the confusion distance a round, at most sixty-four rounds.
/// A foot that would widen the gap is not taken, so the pair returned is
/// never further apart than the pair given.
fn alternating_feet_3d(
    a: &Curve,
    b: &Curve,
    mut t: f64,
    mut s: f64,
    mut gap: f64,
    tol: Tolerances,
) -> Option<(f64, f64)> {
    for _ in 0..64 {
        let before = gap;
        let pa = a.point_at(t, tol).ok()?;
        if let Some((next, d)) = foot_on_3d(b, pa, s, tol)
            && d < gap
        {
            (s, gap) = (next, d);
        }
        let pb = b.point_at(s, tol).ok()?;
        if let Some((next, d)) = foot_on_3d(a, pb, t, tol)
            && d < gap
        {
            (t, gap) = (next, d);
        }
        if before - gap <= tol.confusion() * 0.01 {
            break;
        }
    }
    Some((t, s))
}

/// Newton on the stationarity system from a seed: the parameters it ends
/// at, clamped to each curve's domain, and whether the residual met its
/// tolerance there.
fn stationary_3d(
    a: &Curve,
    b: &Curve,
    seed_a: f64,
    seed_b: f64,
    tol: Tolerances,
) -> Option<(f64, f64, bool)> {
    // Two unknowns: the allocation-free solver, and each curve's point
    // read from the same derivative table as its derivatives.
    let system = |x: [f64; 2]| {
        let (t, s) = (clamp_3d(a, x[0]), clamp_3d(b, x[1]));
        let (Ok(da), Ok(db)) = (a.derivatives_at(t, 2, tol), b.derivatives_at(s, 2, tol)) else {
            // A zero here would read as a root; infinite, the damped step
            // backs off instead.
            return ([f64::INFINITY; 2], [[0.0; 2]; 2]);
        };
        let zero = ogeom_math::Vector::ZERO;
        let at = |d: &[ogeom_math::Vector], k: usize| d.get(k).copied().unwrap_or(zero);
        let (pa, d1a, d2a) = (at(&da, 0), at(&da, 1), at(&da, 2));
        let (pb, d1b, d2b) = (at(&db, 0), at(&db, 1), at(&db, 2));
        let gap = pa - pb;
        (
            [gap.dot(d1a), -gap.dot(d1b)],
            [
                [d1a.dot(d1a) + gap.dot(d2a), -d1a.dot(d1b)],
                [-d1a.dot(d1b), d1b.dot(d1b) - gap.dot(d2b)],
            ],
        )
    };
    // Each residual is the gap times a tangent, a length times a length per
    // unit parameter: a hundredth of the confusion distance times a
    // millimetre, in the model's unit squared.
    let criteria = solve::Criteria {
        residual: tol.confusion() * 0.01 / tol.unit(),
        step: tol.parametric(),
        max_iterations: 40,
    };
    let ([t, s], _, convergence, _) =
        solve::newton_system_2(system, [seed_a, seed_b], criteria).ok()?;
    Some((
        clamp_3d(a, t),
        clamp_3d(b, s),
        convergence == solve::Convergence::Residual,
    ))
}

#[cfg(test)]
mod tests;
