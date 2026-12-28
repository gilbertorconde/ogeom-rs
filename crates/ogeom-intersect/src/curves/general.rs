//! The general path: curves sampled into segments, seeded, and polished onto crossings.

use super::*;

// --- the general path --------------------------------------------------------

/// Sampled segments of one curve, with the parameters they span.
pub(super) struct Sampled<P> {
    pub(super) points: Vec<P>,
    pub(super) parameters: Vec<f64>,
}

fn sample_2d(curve: &PlanarCurve, n: usize, tol: Tolerances) -> Sampled<Point2> {
    let (lo, hi) = curve.domain();
    let mut points = Vec::with_capacity(n + 1);
    let mut parameters = Vec::with_capacity(n + 1);
    for i in 0..=n {
        #[allow(clippy::cast_precision_loss)]
        let t = lo + (hi - lo) * i as f64 / n as f64;
        if let Ok(p) = curve.point_at(t, tol) {
            points.push(p);
            parameters.push(t);
        }
    }
    Sampled { points, parameters }
}

pub(super) fn sample_3d(curve: &Curve, n: usize, tol: Tolerances) -> Sampled<Point> {
    let (lo, hi) = curve.domain();
    let mut points = Vec::with_capacity(n + 1);
    let mut parameters = Vec::with_capacity(n + 1);
    for i in 0..=n {
        #[allow(clippy::cast_precision_loss)]
        let t = lo + (hi - lo) * i as f64 / n as f64;
        if let Ok(p) = curve.point_at(t, tol) {
            points.push(p);
            parameters.push(t);
        }
    }
    Sampled { points, parameters }
}

pub(super) fn general_2d(
    a: &PlanarCurve,
    b: &PlanarCurve,
    options: CurveCurveOptions,
    tol: Tolerances,
) -> OgeomResult<CurveIntersection<Point2>> {
    let sa = sample_2d(a, options.samples, tol);
    let sb = sample_2d(b, options.samples, tol);

    let mut crossings: Vec<Crossing<Point2>> = Vec::new();
    for i in 1..sa.points.len() {
        for j in 1..sb.points.len() {
            let Some((ta, tb)) = segments_cross_2d(
                (sa.points[i - 1], sa.points[i]),
                (sb.points[j - 1], sb.points[j]),
            ) else {
                continue;
            };
            let seed_a = sa.parameters[i - 1] + (sa.parameters[i] - sa.parameters[i - 1]) * ta;
            let seed_b = sb.parameters[j - 1] + (sb.parameters[j] - sb.parameters[j - 1]) * tb;
            if let Some(found) = polish_2d(a, b, seed_a, seed_b, options, tol) {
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
            } else if lacks_second(a, seed_a, tol) || lacks_second(b, seed_b, tol) {
                // The polish needs both curves' second derivatives, so it
                // could not run here: the seed is settled with first
                // derivatives alone, or refused.
                let span = (sa.parameters[i] - sa.parameters[i - 1])
                    .abs()
                    .max((sb.parameters[j] - sb.parameters[j - 1]).abs());
                if let Some(found) = settle_first_order(a, b, (seed_a, seed_b), span, options, tol)?
                {
                    push_unique_3d(a, &mut crossings, found, tol);
                }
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

/// Whether `curve` is evaluated at `t` but carries no second derivative
/// there, which the polish needs.
fn lacks_second(curve: &Curve, t: f64, tol: Tolerances) -> bool {
    may_lack_second(curve) && {
        let t = clamp_3d(curve, t);
        curve.d1_at(t, tol).is_ok() && curve.derivatives_at(t, 2, tol).is_err()
    }
}

/// Whether `curve` can carry a first derivative and no second: an offset,
/// a curve on a surface (an offset's among them), or a trim of one. A
/// closed form or a spline carries its second wherever it carries its
/// first, from the same evaluation.
fn may_lack_second(curve: &Curve) -> bool {
    match curve {
        Curve::Offset(_) | Curve::OnSurface(_) => true,
        Curve::Trimmed(t) => may_lack_second(t.basis()),
        _ => false,
    }
}

/// A seed settled with first derivatives only, for a pair one of which has
/// no second derivative there.
///
/// Levenberg-Marquardt on the gap vector `a(t) - b(s)`, each step one the
/// gap falls along. A pair of points within the gap is a crossing, the
/// nearest found. A parameter at a domain end, or within the parametric
/// tolerance of it, whose gradient pushes past that end is held: it takes
/// no step, and the other is solved for alone. Otherwise the descent ends
/// where the free part of the gap's gradient `(gap · a', -gap · b')` falls
/// within the rounding of the points and tangents it is made of, where
/// both parameters are held, or where no step lowers the gap and the
/// gradient is too small for the gap's rounding to show a descent along
/// it. Such a pair is stationary on the box of the two domains with each
/// held parameter's end moved in to where it stands: a held parameter
/// stands at its end or within the parametric tolerance of it, a move of
/// it into its domain goes against a gradient part that raises the gap to
/// first order, and the stretch on toward its end is within the
/// parametric tolerance, which the descent does not resolve. So a lower
/// pair close by keeps every held parameter where it is, to that
/// tolerance, and the free one's own reading, along its axis as below,
/// finds it. Both held at once, every move into the domains raises the gap
/// to first order. But the first-order model sees only
/// the matrix `J^T J` of the two tangents, which is singular where they run
/// together: there a pair between two crossings close by (a line just
/// inside a circle it is all but tangent to) is stationary and no closest
/// approach.
/// So the gap is read along that matrix's weakest direction, both ways, at
/// each of thirteen scales from the seed's segment down by fours,
/// and the descent goes on from the first reading lower than the
/// stationary pair's by more than the points' rounding. A stationary pair
/// no reading falls below is the local closest approach, and the seed is
/// dropped. A tangent crossing is reached by the same descent: the damping
/// keeps each step defined where the matrix is singular, and the gap falls
/// to the contact along the valley.
///
/// # Errors
///
/// [`OgeomError::NotDone`](ogeom_core::OgeomError::NotDone) where neither
/// a pair within the gap nor a closest approach beyond it is reached.
// Reached only where a polish fails on a curve with no second derivative:
// kept out of line, off the sampled scan's loop.
#[cold]
#[inline(never)]
fn settle_first_order(
    a: &Curve,
    b: &Curve,
    seed: (f64, f64),
    span: f64,
    options: CurveCurveOptions,
    tol: Tolerances,
) -> OgeomResult<Option<Crossing<Point>>> {
    let mut start = (clamp_3d(a, seed.0), clamp_3d(b, seed.1));
    for _ in 0..8 {
        match descend(a, b, start, options, tol) {
            Descent::Within(found) => return Ok(Some(found)),
            Descent::Stationary {
                t,
                s,
                gap,
                matrix,
                held,
            } => match lower_along_weakest(a, b, (t, s), gap, matrix, held, span, tol) {
                Some(lower) => start = lower,
                None => return Ok(None),
            },
            Descent::Stalled { t, s } => ogeom_bail!(
                NotDone,
                "a crossing of two curves cannot be settled near ({t}, {s}): one \
                 carries no second derivative there, and with first derivatives \
                 alone the gap reached neither the tolerance nor a stationary point"
            ),
        }
    }
    ogeom_bail!(
        NotDone,
        "a crossing of two curves cannot be settled near ({}, {}): one carries no \
         second derivative there, and with first derivatives alone the gap kept \
         falling past each stationary pair",
        start.0,
        start.1
    )
}

/// Where a first-order descent of the gap between two curves ends.
enum Descent {
    /// A pair within the gap, the nearest found.
    Within(Crossing<Point>),
    /// A stationary pair beyond the gap, with its gap, the matrix `J^T J`
    /// of its tangents, `(a' · a', -a' · b', b' · b')`, and which of its
    /// parameters are held at a domain end.
    Stationary {
        t: f64,
        s: f64,
        gap: f64,
        matrix: (f64, f64, f64),
        held: [bool; 2],
    },
    /// Neither.
    Stalled { t: f64, s: f64 },
}

/// The descent of [`settle_first_order`] from `(t, s)`.
fn descend(
    a: &Curve,
    b: &Curve,
    (mut t, mut s): (f64, f64),
    options: CurveCurveOptions,
    tol: Tolerances,
) -> Descent {
    use ogeom_math::Vector;
    let at = |t: f64, s: f64| -> Option<(Point, Vector, Vector, Vector)> {
        let pa = a.point_at(t, tol).ok()?;
        let pb = b.point_at(s, tol).ok()?;
        Some((pa, pa - pb, a.d1_at(t, tol).ok()?, b.d1_at(s, tol).ok()?))
    };
    // Which way the parameter may not move at a domain end, a parameter
    // within the parametric tolerance of it being at it: the gradient's
    // part pushing past it is no descent the pair can take.
    let blocked = |curve: &Curve, x: f64, g: f64| {
        if curve.is_periodic() {
            return false;
        }
        let (lo, hi) = curve.domain();
        (x <= lo + tol.parametric() && g > 0.0) || (x >= hi - tol.parametric() && g < 0.0)
    };
    let Some(mut here) = at(t, s) else {
        return Descent::Stalled { t, s };
    };
    let mut best: Option<Crossing<Point>> = None;
    let mut damping = 1e-3;
    for _ in 0..200 {
        let (pa, gap, da, db) = here;
        let size = gap.magnitude();
        if size <= options.gap && best.is_none_or(|c| size < c.gap) {
            best = Some(Crossing {
                on_a: t,
                on_b: s,
                point: pa,
                gap: size,
                reach: 0.0,
            });
        }
        let mut grad = [gap.dot(da), -gap.dot(db)];
        let held = [blocked(a, t, grad[0]), blocked(b, s, grad[1])];
        for (g, held) in grad.iter_mut().zip(held) {
            if held {
                *g = 0.0;
            }
        }
        let (a11, a12, a22) = (da.dot(da), -da.dot(db), db.dot(db));
        let settled = move |best: Option<Crossing<Point>>| match best {
            Some(found) => Descent::Within(found),
            None => Descent::Stationary {
                t,
                s,
                gap: size,
                matrix: (a11, a12, a22),
                held,
            },
        };
        if held == [true, true] {
            return settled(best);
        }
        // The gap vector is the difference of two points, each rounded to a
        // few units in the last place of its own coordinates, and the
        // gradient is it times the tangents, rounded to as many of their
        // own size. A gradient within two units of that rounding is
        // stationary where no step lowers the gap by more than two units
        // either: read at the least rounding the points carry, so a pair
        // still descending is not taken for one that has stopped. And a
        // step against a gradient `g` lowers the half square of the gap
        // by at most `|g|^2 / (2 |J|^2)`, which shows past that square's
        // rounding, the gap times `δ` at the most the points carry, only
        // where `|g|` passes `|J| sqrt(2 |gap| δ)`: below that no descent
        // can be read.
        let pb = pa - gap;
        let units = f64::EPSILON
            * ((pa - Point::ORIGIN).magnitude() + (pb - Point::ORIGIN).magnitude() + size);
        let delta = 16.0 * units;
        let reach = da.magnitude() + db.magnitude();
        let gradient = grad[0].hypot(grad[1]);
        let still = gradient <= 2.0 * reach * units;
        if still && best.is_some() {
            return settled(best);
        }
        let floor = f64::EPSILON * (a11 + a22);
        let mut moved = None;
        for _ in 0..40 {
            let (d11, d22) = (a11 + damping * (a11 + floor), a22 + damping * (a22 + floor));
            // A held parameter does not move, and the other's step is its
            // own damped Gauss-Newton step.
            let step = match held {
                [true, _] => Some((0.0, -grad[1] / d22)),
                [_, true] => Some((-grad[0] / d11, 0.0)),
                _ => {
                    let det = d11.mul_add(d22, -(a12 * a12));
                    (det > 0.0).then(|| {
                        (
                            (-grad[0]).mul_add(d22, grad[1] * a12) / det,
                            (-grad[1]).mul_add(d11, grad[0] * a12) / det,
                        )
                    })
                }
            };
            if let Some((step_t, step_s)) = step.filter(|(x, y)| x.is_finite() && y.is_finite()) {
                let (nt, ns) = (clamp_3d(a, t + step_t), clamp_3d(b, s + step_s));
                if let Some(next) = at(nt, ns)
                    && next.1.magnitude() < size
                {
                    moved = Some((nt, ns, next));
                    damping = (damping / 3.0).max(1e-12);
                    break;
                }
            }
            damping *= 4.0;
        }
        let Some((nt, ns, next)) = moved else {
            // No step lowers the gap: stationary to the gap's own rounding
            // where the gradient is no larger than that rounding lets a
            // descent along it be read.
            let floor = reach * (2.0 * size * delta).sqrt();
            if best.is_some() || gradient <= floor {
                return settled(best);
            }
            return Descent::Stalled { t, s };
        };
        if still && next.1.magnitude() >= 2.0f64.mul_add(-units, size) {
            return settled(best);
        }
        let step = (nt - t).hypot(ns - s);
        (t, s, here) = (nt, ns, next);
        if step <= tol.parametric() * 1e-3 && best.is_some() {
            return settled(best);
        }
    }
    match best {
        Some(found) => Descent::Within(found),
        None => Descent::Stalled { t, s },
    }
}

/// A pair along the weakest direction of the tangents' matrix from the
/// stationary pair `(t, s)`, and along the free parameter's axis where the
/// other is `held` at a domain end, either way, at the first of the scales
/// from `span` down by fours whose gap reads lower than `gap` by more than
/// the rounding of the two points; `None` where none does.
#[allow(
    clippy::too_many_arguments,
    reason = "the stationary pair as the descent left it, and the scale to read it at"
)]
fn lower_along_weakest(
    a: &Curve,
    b: &Curve,
    (t, s): (f64, f64),
    gap: f64,
    (a11, a12, a22): (f64, f64, f64),
    held: [bool; 2],
    span: f64,
    tol: Tolerances,
) -> Option<(f64, f64)> {
    // The eigenvector of the smaller eigenvalue of the symmetric matrix.
    let least = 0.5 * (a11 + a22 - (a11 - a22).hypot(2.0 * a12));
    let (p, q) = ((a12, least - a11), (least - a22, a12));
    let (wx, wy) = if p.0.hypot(p.1) >= q.0.hypot(q.1) {
        p
    } else {
        q
    };
    let length = wx.hypot(wy);
    let (wx, wy) = if length > 0.0 {
        (wx / length, wy / length)
    } else {
        (1.0, 0.0)
    };
    // The gap is the distance of two points each rounded to a few units
    // in the last place of its own coordinates.
    let rounding = |pa: Point, pb: Point| {
        16.0 * f64::EPSILON * ((pa - Point::ORIGIN).magnitude() + (pb - Point::ORIGIN).magnitude())
    };
    let (Ok(pa), Ok(pb)) = (a.point_at(t, tol), b.point_at(s, tol)) else {
        return None;
    };
    let below = gap - rounding(pa, pb);
    let free = match held {
        [true, false] => Some((0.0, 1.0)),
        [false, true] => Some((1.0, 0.0)),
        _ => None,
    };
    for (wx, wy) in std::iter::once((wx, wy)).chain(free) {
        let pair = |h: f64| (clamp_3d(a, t + h * wx), clamp_3d(b, s + h * wy));
        let gap_at = |h: f64| {
            let (pt, ps) = pair(h);
            match (a.point_at(pt, tol), b.point_at(ps, tol)) {
                (Ok(pa), Ok(pb)) => pa.distance(pb),
                _ => f64::INFINITY,
            }
        };
        let mut h = span;
        for _ in 0..13 {
            for sign in [1.0, -1.0] {
                if gap_at(sign * h) < below {
                    return Some(pair(lowest_between(&gap_at, sign * h)));
                }
            }
            h *= 0.25;
        }
    }
    None
}

/// The parameter of the lowest `gap_at` found along `[0, 2^k h]`, from `h`
/// lower than at zero: the bracket doubled while the gap keeps falling,
/// then narrowed by golden sections to the gap's rounding.
fn lowest_between(gap_at: &dyn Fn(f64) -> f64, h: f64) -> f64 {
    let (mut low, mut mid, mut high) = (0.0, h, 2.0 * h);
    let mut at_mid = gap_at(mid);
    for _ in 0..40 {
        let at_high = gap_at(high);
        if at_high >= at_mid {
            break;
        }
        (low, mid, high, at_mid) = (mid, high, 2.0 * high, at_high);
    }
    let ratio = 0.5 * (5.0_f64.sqrt() - 1.0);
    let (mut x0, mut x1) = (low, high);
    let mut best = (mid, at_mid);
    for _ in 0..80 {
        let (p, q) = (x1 - ratio * (x1 - x0), x0 + ratio * (x1 - x0));
        let (gp, gq) = (gap_at(p), gap_at(q));
        for (x, g) in [(p, gp), (q, gq)] {
            if g < best.1 {
                best = (x, g);
            }
        }
        if gp <= gq {
            x1 = q;
        } else {
            x0 = p;
        }
        if (x1 - x0).abs() <= f64::EPSILON * x0.abs().max(x1.abs()) {
            break;
        }
    }
    best.0
}

/// Whether the first curve stays within the gap of the second all the way
/// from one crossing to the next: three stations between them, each foot
/// seeded from the crossings' own parameters. Each station's distance is
/// the difference of two points rounded to a few units in the last place
/// of their own coordinates, and one within that of the gap is not told
/// from one inside it.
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
    // A crossing the polish found sits at its root, and two copies of one
    // root stand at one point. One settled with first derivatives stops
    // anywhere within the gap, so where either curve has no second
    // derivative the second curve's parameters are taken the short way
    // round its period, and a contact astride its seam is seeded along the
    // contact. Polished crossings astride the seam are left apart: a run
    // of them can be a stretch the curves share that the overlap pass did
    // not catch, and its end at the seam a vertex the caller needs.
    let mut run_b = to.on_b - from.on_b;
    if b.is_periodic()
        && [(from.on_a, from.on_b), (to.on_a, to.on_b)]
            .iter()
            .any(|&(t, s)| lacks_second(a, t, tol) || lacks_second(b, s, tol))
    {
        let (lo, hi) = b.domain();
        let period = hi - lo;
        if run_b.abs() > 0.5 * period {
            run_b -= period.copysign(run_b);
        }
    }
    (1..=3).all(|k| {
        let f = f64::from(k) / 4.0;
        let t = from.on_a + (to.on_a - from.on_a) * f;
        let seed = clamp_3d(b, from.on_b + run_b * f);
        a.point_at(t, tol).ok().is_some_and(|p| {
            let rounding = 4.0 * f64::EPSILON * (p - Point::ORIGIN).magnitude();
            foot_on_3d(b, p, seed, tol).is_some_and(|(_, gap)| gap <= options.gap + rounding)
        })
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
    // Where the curve has no second derivative the step is Gauss-Newton's,
    // the curvature term dropped: slower, still a step the foot condition
    // falls along.
    let mut rounds = 30;
    for round in 0..100 {
        if round >= rounds {
            break;
        }
        let d = match curve.derivatives_at(s, 2, tol) {
            Ok(d) => d,
            Err(_) => {
                rounds = 100;
                curve.derivatives_at(s, 1, tol).ok()?
            }
        };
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
