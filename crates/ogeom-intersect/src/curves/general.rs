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

/// One run of a curve's samples: the box holding the curve over it
/// (`None`, standing for all space, where it has none), and whether each
/// of its pieces is held within its share of its segment.
#[derive(Clone, Copy)]
struct Run {
    boxed: Option<Aabb>,
    held: bool,
}

/// A curve's samples for the pair: the points, the run each segment
/// (named by its end) lies in, and the runs.
struct Held {
    sampled: Sampled<Point2>,
    run_of: Vec<usize>,
    whole: Vec<bool>,
    runs: Vec<Run>,
}

/// `parameters` with the steps of every run whose box meets one of
/// `other`'s split by `hold`, which holds a run's pieces flat and says
/// whether it could, each tagged with the run of the step it ends. Pieces
/// in runs whose hulls stand apart cannot meet, so how flat they lie there
/// tells nothing.
fn held_near(
    parameters: &[f64],
    mine: &[(usize, usize, Option<Aabb>)],
    other: &[(usize, usize, Option<Aabb>)],
    hold: impl Fn(&mut Vec<f64>) -> bool,
) -> (Vec<(f64, usize)>, Vec<Run>) {
    let Some(&first) = parameters.first() else {
        return (Vec::new(), Vec::new());
    };
    let mut held = Vec::with_capacity(parameters.len());
    held.push((first, 0));
    let mut runs = Vec::with_capacity(mine.len());
    for (r, &(s, e, boxed)) in mine.iter().enumerate() {
        let mut run = parameters[s..=e].to_vec();
        let meets = |b: &Option<Aabb>| match (b, &boxed) {
            (Some(b), Some(boxed)) => b.intersects(boxed),
            _ => true,
        };
        let held_flat = !other.iter().any(|(_, _, b)| meets(b)) || hold(&mut run);
        runs.push(Run {
            boxed,
            held: held_flat,
        });
        held.extend(run[1..].iter().map(|&t| (t, r)));
    }
    (held, runs)
}

/// The points at `parameters`, those the curve gives, with each kept
/// point's tag and whether the segment it ends joins two neighbouring
/// parameters.
fn sampled<P, T: Copy>(
    parameters: Vec<(f64, T)>,
    at: impl Fn(f64) -> Option<P>,
) -> (Sampled<P>, Vec<T>, Vec<bool>) {
    let mut points = Vec::with_capacity(parameters.len());
    let mut kept = Vec::with_capacity(parameters.len());
    let mut tags = Vec::with_capacity(parameters.len());
    let mut whole = Vec::with_capacity(parameters.len());
    let mut last = None;
    for (k, (t, tag)) in parameters.into_iter().enumerate() {
        if let Some(p) = at(t) {
            points.push(p);
            kept.push(t);
            tags.push(tag);
            whole.push(last.is_some_and(|l| l + 1 == k));
            last = Some(k);
        }
    }
    (
        Sampled {
            points,
            parameters: kept,
        },
        tags,
        whole,
    )
}

/// Both curves' samples: `n` even steps and every corner, and where a run
/// of one comes near the other, by bounds on both, the steps split until
/// each piece of the curve lies within [`FLAT_SHARE`] of its segment's
/// length of it. Even steps alone read a lobe narrower than a step as the
/// straight segment across it.
fn sample_2d_pair(a: &PlanarCurve, b: &PlanarCurve, n: usize, tol: Tolerances) -> (Held, Held) {
    let boxes = |c: &PlanarCurve, parameters: &[f64]| {
        run_boxes(
            parameters,
            |range| {
                ogeom_geom::span_hull::chart_curve_hull(c, range, tol).map(|points| {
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
        )
    };
    let (pa, pb) = (even_2d(a, n, tol), even_2d(b, n, tol));
    let (ba, bb) = (boxes(a, &pa), boxes(b, &pb));
    let held = |c: &PlanarCurve, (parameters, runs): (Vec<(f64, usize)>, Vec<Run>)| {
        let (sampled, run_of, whole) = sampled(parameters, |t| c.point_at(t, tol).ok());
        Held {
            sampled,
            run_of,
            whole,
            runs,
        }
    };
    (
        held(a, held_near(&pa, &ba, &bb, |run| hold(a, run))),
        held(b, held_near(&pb, &bb, &ba, |run| hold(b, run))),
    )
}

/// A curve's samples: `n` even steps and every corner between them.
pub(super) fn sample_3d(curve: &Curve, n: usize, tol: Tolerances) -> Sampled<Point> {
    let parameters = even_3d(curve, n, tol)
        .into_iter()
        .map(|t| (t, ()))
        .collect();
    sampled(parameters, |t| curve.point_at(t, tol).ok()).0
}

/// How near two planar curves come, as a share of the confusion distance,
/// before the pieces' chords can no longer tell their crossings apart: the
/// polish's own residual. Within it they touch.
const TOUCH_SHARE: f64 = 0.01;

/// Where a piece with no knot inside is split, as a share of its span.
const SPLIT_AT: f64 = 0.5 + 1.0 / 77.0;

/// The most pairs of pieces one intersection splits and tests: for each
/// sample of the two curves, for each of their splines' knot spans, and at
/// least. Splitting cuts at the knots inside a segment first, so where the
/// curves run along each other every span takes its own share.
const CELLS_PER_SAMPLE: usize = 32;
const CELLS_PER_SPAN: usize = 4 * CELLS_PER_SAMPLE;
const MOST_CELLS: usize = 1 << 14;

/// How many knot spans the curve has: one where it is no spline.
fn knot_spans(curve: &PlanarCurve) -> usize {
    match curve {
        PlanarCurve::BSpline(s) => {
            let knots = s.knots().knots();
            knots.windows(2).filter(|w| w[0] < w[1]).count().max(1)
        }
        PlanarCurve::Trimmed(t) => knot_spans(t.basis()),
        PlanarCurve::Offset(o) => knot_spans(o.basis()),
        _ => 1,
    }
}

/// A piece of a planar curve between two parameters: its ends, how far
/// from the segment between them its hull lets it stand, and its curve's
/// [`weight_spread`].
#[derive(Clone, Copy)]
struct Piece {
    span: (f64, f64),
    ends: (Point2, Point2),
    sag: f64,
    spread: f64,
}

/// How much a curve's weights magnify the rounding of its points: the
/// largest weight over the smallest for a rational spline, whose point is
/// a blend of poles scaled by their weights divided by the blend of the
/// weights, and one for any other curve.
fn weight_spread(curve: &PlanarCurve) -> f64 {
    match curve {
        PlanarCurve::BSpline(s) => {
            let weights = s.control_points().iter().map(|w| w.weight);
            let (lo, hi) = weights.fold((f64::INFINITY, 0.0_f64), |(lo, hi), w| {
                (lo.min(w), hi.max(w))
            });
            if lo > 0.0 && hi.is_finite() {
                hi / lo
            } else {
                1.0
            }
        }
        PlanarCurve::Trimmed(t) => weight_spread(t.basis()),
        PlanarCurve::Offset(o) => weight_spread(o.basis()),
        _ => 1.0,
    }
}

impl Piece {
    /// The piece of `curve` over `span` with its ends `ends`; its sag is
    /// infinite where the curve has no hull there.
    fn of(
        curve: &PlanarCurve,
        span: (f64, f64),
        ends: (Point2, Point2),
        spread: f64,
        tol: Tolerances,
    ) -> Self {
        let sag =
            ogeom_geom::span_hull::chart_curve_hull(curve, span, tol).map_or(f64::INFINITY, |h| {
                h.iter()
                    .map(|q| point_segment_distance_2d(*q, ends))
                    .fold(0.0, f64::max)
            });
        Self {
            span,
            ends,
            sag,
            spread,
        }
    }

    /// The two parts at the curve's knot nearest the middle, or a little
    /// past the middle: `None` where the span will not divide. Off the
    /// middle, so a crossing where even steps put it (halfway along a
    /// span, as a symmetric curve does) does not keep landing on the ends
    /// of the parts, where no part shows it.
    fn halves(&self, curve: &PlanarCurve, tol: Tolerances) -> Option<(Self, Self)> {
        let (t0, t1) = self.span;
        let m = ogeom_geom::span_hull::planar_break(curve, (t0, t1))
            .unwrap_or_else(|| (t1 - t0).mul_add(SPLIT_AT, t0));
        if !(m > t0.min(t1) && m < t0.max(t1)) {
            return None;
        }
        let at = curve.point_at(m, tol).ok()?;
        Some((
            Self::of(curve, (t0, m), (self.ends.0, at), self.spread, tol),
            Self::of(curve, (m, t1), (at, self.ends.1), self.spread, tol),
        ))
    }

    /// Whether `t` lies on this piece, to parametric resolution.
    fn holds(&self, t: f64, tol: Tolerances) -> bool {
        let (lo, hi) = order(self.span.0, self.span.1);
        t >= lo - tol.parametric() && t <= hi + tol.parametric()
    }

    /// The parameter `f` of the way along the piece's segment.
    fn at(&self, f: f64) -> f64 {
        self.span.0 + (self.span.1 - self.span.0) * f
    }
}

/// Two pieces, one of each curve, whose chords come within their sags of
/// each other but cannot be split further: the curves touch there.
#[derive(Clone, Copy)]
struct Cell {
    on_a: (f64, f64),
    on_b: (f64, f64),
    seed: (f64, f64),
    gap: f64,
}

impl Cell {
    fn of(p: &Piece, q: &Piece) -> Self {
        let lift = |x: Point2| Point::new(x.x, x.y, 0.0);
        let (u, v, gap) = segments_approach_3d(
            (lift(p.ends.0), lift(p.ends.1)),
            (lift(q.ends.0), lift(q.ends.1)),
        );
        Self {
            on_a: order(p.span.0, p.span.1),
            on_b: order(q.span.0, q.span.1),
            seed: (p.at(u), q.at(v)),
            gap,
        }
    }
}

/// What splitting pairs of pieces found: one crossing for each pair shown
/// to cross, and the cells where the curves touch.
#[derive(Default)]
struct Resolved {
    crossings: Vec<Crossing<Point2>>,
    touches: Vec<Cell>,
}

/// The rounding of a test on the four ends of two segments, each point
/// rounded to its size times its curve's [`weight_spread`].
fn rounding_of(p: &Piece, q: &Piece) -> f64 {
    [p.ends.0, p.ends.1, q.ends.0, q.ends.1]
        .iter()
        .map(|e| e.x.abs().max(e.y.abs()))
        .fold(0.0, f64::max)
        * p.spread.max(q.spread)
        * 64.0
        * f64::EPSILON
}

/// How near two planar curves come before their pieces can no longer tell
/// their crossings apart: [`TOUCH_SHARE`] of the confusion distance, or
/// `rounding` where the points are rounded more coarsely than that.
fn touch_floor(rounding: f64, tol: Tolerances) -> f64 {
    (tol.confusion() * TOUCH_SHARE).max(rounding)
}

/// Whether the pieces `p` and `q` are shown to cross: each one's ends
/// stand on opposite sides of the other's chord, clear of the band its
/// sag allows the other piece. Each piece then runs inside its own band
/// from one side of the other's to the other side, so the two cross an odd
/// number of times.
fn shown_to_cross(p: &Piece, q: &Piece, rounding: f64) -> bool {
    let clear = |x: &Piece, y: &Piece| {
        let along = y.ends.1 - y.ends.0;
        let length = along.magnitude();
        if length.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
            return false;
        }
        let side = |e: Point2| along.cross(e - y.ends.0) / length;
        let (s0, s1) = (side(x.ends.0), side(x.ends.1));
        let band = y.sag + rounding;
        s0.signum() != s1.signum() && s0.abs() > band && s1.abs() > band
    };
    clear(p, q) && clear(q, p)
}

/// The lines a piece of `curve` over `span` runs along, either way: the
/// start, as an angle in `[0, π)`, and the width of the turn from there
/// that holds every tangent of the piece. `None` where its tangents have
/// no bound, or turn half a turn or more.
fn turn(curve: &PlanarCurve, span: (f64, f64), tol: Tolerances) -> Option<(f64, f64)> {
    use core::f64::consts::PI;
    let tangents = ogeom_geom::span_hull::chart_tangents(curve, span, tol)?;
    let mut angles = tangents
        .iter()
        .filter(|t| t.x != 0.0 || t.y != 0.0)
        .map(|t| t.y.atan2(t.x));
    let first = angles.next()?;
    let (mut lo, mut hi) = (0.0_f64, 0.0_f64);
    for angle in angles {
        let off = (angle - first + PI).rem_euclid(2.0 * PI) - PI;
        lo = lo.min(off);
        hi = hi.max(off);
    }
    (hi - lo < PI).then(|| ((first + lo).rem_euclid(PI), hi - lo))
}

/// Whether [`chart_tangents`](ogeom_geom::span_hull::chart_tangents)
/// bounds every piece of `curve` short enough: lines, conic arcs and
/// splines with positive weights. A hyperbola, a trig trace or an offset
/// has a hull but no such bound, so no pair of its pieces is shown to
/// cross once.
fn tangent_bounded(curve: &PlanarCurve) -> bool {
    match curve {
        PlanarCurve::Line(_) | PlanarCurve::Circle(_) | PlanarCurve::Ellipse(_) => true,
        PlanarCurve::BSpline(s) => s.control_points().iter().all(|w| w.weight > 0.0),
        PlanarCurve::Trimmed(t) => tangent_bounded(t.basis()),
        _ => false,
    }
}

/// Whether the pieces `p` and `q` meet at most once: the lines their
/// tangents run along share none, so no chord between two meetings could
/// run along both.
fn shown_once(a: &PlanarCurve, b: &PlanarCurve, p: &Piece, q: &Piece, tol: Tolerances) -> bool {
    use core::f64::consts::PI;
    let (Some((s, w)), Some((t, v))) = (turn(a, p.span, tol), turn(b, q.span, tol)) else {
        return false;
    };
    let margin = 64.0 * f64::EPSILON;
    let d = (t - s).rem_euclid(PI);
    w + v < PI && d > w + margin && d + v < PI - margin
}

/// The level function of the circle through three points, `start`,
/// `middle` and `end`: `G(X) = n·(X − middle) + κ/2 |X − middle|²`, `κ`
/// the circle's curvature and `n` its normal at `middle` pointing away
/// from its centre. That is `(|X − C|² − R²) / 2R` for the circle about
/// `C` of radius `R`, and the signed distance to the line through the
/// points where they stand in one, `κ` nothing.
#[derive(Clone, Copy)]
struct Level {
    at: Point2,
    normal: ogeom_math::Vector2,
    curvature: f64,
}

impl Level {
    fn through(start: Point2, middle: Point2, end: Point2) -> Option<Self> {
        let (u, w) = (start - middle, end - middle);
        let cross = u.x.mul_add(w.y, -(u.y * w.x));
        // The centre stands at `-towards / 2 cross` from `middle`.
        let towards = ogeom_math::Vector2::new(
            u.y.mul_add(w.dot(w), -(w.y * u.dot(u))),
            w.x.mul_add(u.dot(u), -(u.x * w.dot(w))),
        );
        let size = towards.magnitude();
        if size.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) || !size.is_finite() {
            return None;
        }
        Some(Self {
            at: middle,
            normal: towards * (cross.signum() / size),
            curvature: 2.0 * cross.abs() / size,
        })
    }

    /// The least and greatest of `G` over the rational Bezier piece `net`
    /// (homogeneous, weights positive): `G` on it is `N / D`, with
    /// `D = (Σ Bᵢ wᵢ)²` and `N = (Σ Bᵢ wᵢ)(Σ Bⱼ n·Uⱼ) + κ/2 |Σ Bᵢ Uᵢ|²`,
    /// `Uᵢ` the pole less `middle`, times its weight. Both are polynomials
    /// of twice the degree, `Bᵢ Bⱼ` the Bernstein polynomial of `i + j` times
    /// `C(n, i) C(n, j) / C(2n, i + j)`, and `D`'s coefficients are positive,
    /// so `G` is a blend of the ratios of their coefficients and lies between
    /// the least and the greatest. `None` where a weight is not positive.
    fn range(&self, net: &[(Point2, f64)]) -> Option<(f64, f64)> {
        let n = net.len().checked_sub(1)?;
        let poles: Vec<(ogeom_math::Vector2, f64)> = net
            .iter()
            .map(|&(q, w)| {
                (
                    ogeom_math::Vector2::new(
                        w.mul_add(-self.at.x, q.x),
                        w.mul_add(-self.at.y, q.y),
                    ),
                    w,
                )
            })
            .collect();
        let choose = |m: usize, k: usize| -> f64 {
            #[allow(clippy::cast_precision_loss, reason = "a small degree")]
            (0..k).fold(1.0, |acc, i| acc * (m - i) as f64 / (i + 1) as f64)
        };
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for k in 0..=2 * n {
            let (mut num, mut den) = (0.0, 0.0);
            for i in k.saturating_sub(n)..=k.min(n) {
                let j = k - i;
                let c = choose(n, i) * choose(n, j);
                let (ui, wi) = poles[i];
                let (uj, wj) = poles[j];
                num += c * (0.5 * self.curvature).mul_add(ui.dot(uj), wi * self.normal.dot(uj));
                den += c * wi * wj;
            }
            if den.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
                return None;
            }
            let g = num / den;
            lo = lo.min(g);
            hi = hi.max(g);
        }
        Some((lo, hi))
    }
}

/// Whether the pieces `p` and `q` are shown apart by a circle's level
/// function ([`Level`]): the one through each piece's ends and middle
/// takes values on that piece within a band about nothing that closes on
/// it as the cube of the piece's length, and where the other piece's
/// values all stand clear of the band, no point lies on both. Two curves
/// running along each other a little apart (two arcs about one centre,
/// a curve and its copy moved off) are told apart this way by pieces whose
/// length goes with the cube root of the gap, where chords and sags need
/// the square root. `false` where either curve has no Bezier pieces
/// ([`chart_nets`](ogeom_geom::span_hull::chart_nets)).
fn levels_apart(a: &PlanarCurve, b: &PlanarCurve, p: &Piece, q: &Piece, tol: Tolerances) -> bool {
    use ogeom_geom::span_hull::chart_nets;
    let (Some(nets_a), Some(nets_b)) = (chart_nets(a, p.span, tol), chart_nets(b, q.span, tol))
    else {
        return false;
    };
    let middle =
        |c: &PlanarCurve, x: &Piece| c.point_at(f64::midpoint(x.span.0, x.span.1), tol).ok();
    let (Some(ma), Some(mb)) = (middle(a, p), middle(b, q)) else {
        return false;
    };
    let poles = || {
        nets_a
            .iter()
            .chain(&nets_b)
            .flatten()
            .map(|&(w, weight)| Point2::new(w.x / weight, w.y / weight))
    };
    let size = poles()
        .chain([ma, mb])
        .map(|x| x.x.abs().max(x.y.abs()))
        .fold(0.0, f64::max);
    let degree = nets_a
        .iter()
        .chain(&nets_b)
        .map(Vec::len)
        .max()
        .unwrap_or(1);
    let spread = p.spread.max(q.spread);
    let apart = |level: Option<Level>,
                 mine: &[ogeom_geom::span_hull::ChartNet],
                 other: &[ogeom_geom::span_hull::ChartNet]| {
        let Some(level) = level else {
            return false;
        };
        let range = |nets: &[ogeom_geom::span_hull::ChartNet]| {
            nets.iter()
                .try_fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), net| {
                    level.range(net).map(|(l, h)| (lo.min(l), hi.max(h)))
                })
        };
        let (Some(m), Some(o)) = (range(mine), range(other)) else {
            return false;
        };
        let reach = poles().map(|x| x.distance(level.at)).fold(0.0, f64::max);
        // Each pole is rounded to its size times the weights' spread, and
        // every coefficient is a sum of `degree` squared such products.
        #[allow(clippy::cast_precision_loss, reason = "a small degree")]
        let slack = 64.0
            * f64::EPSILON
            * spread
            * spread
            * (size + reach)
            * level.curvature.mul_add(reach, 1.0)
            * (degree * degree) as f64;
        o.0 > m.1 + slack || o.1 < m.0 - slack
    };
    apart(Level::through(p.ends.0, ma, p.ends.1), &nets_a, &nets_b)
        || apart(Level::through(q.ends.0, mb, q.ends.1), &nets_b, &nets_a)
}

/// Whether the chords of `p` and `q` run within half a right angle of
/// each other, where pieces near each other may run along each other.
fn chords_along(p: &Piece, q: &Piece) -> bool {
    let (u, w) = (p.ends.1 - p.ends.0, q.ends.1 - q.ends.0);
    let size = u.magnitude() * w.magnitude();
    size > 0.0 && u.x.mul_add(w.y, -(u.y * w.x)).abs() < size * core::f64::consts::FRAC_1_SQRT_2
}

/// One crossing for the pair `p`, `q` shown to cross: the polish from
/// where their chords cross where it lands on the two pieces, or, once
/// both lie within the touch floor of their chords, where the chords
/// cross.
fn crossing_in(
    a: &PlanarCurve,
    b: &PlanarCurve,
    (p, q): (&Piece, &Piece),
    flat: bool,
    options: CurveCurveOptions,
    tol: Tolerances,
) -> Option<Crossing<Point2>> {
    let (u, v) = segments_cross_2d(p.ends, q.ends)?;
    let (t, s) = (p.at(u), q.at(v));
    if let Some(found) = polish_2d(a, b, t, s, options, tol)
        && p.holds(found.on_a, tol)
        && q.holds(found.on_b, tol)
    {
        return Some(found);
    }
    if !flat {
        return None;
    }
    let (pa, pb) = (a.point_at(t, tol).ok()?, b.point_at(s, tol).ok()?);
    Some(Crossing {
        on_a: t,
        on_b: s,
        point: pa,
        gap: pa.distance(pb),
        reach: 0.0,
    })
}

/// A crossing near the flat pair `p`, `q`: the polish from the chords'
/// nearest approach, where it lands within a span's length of the pair,
/// and the pieces about it, each as long as its piece on either side of it
/// and holding all of it, either shown to cross once or meeting only
/// there ([`meets_only_at`]). A crossing at a curve's end, or across a
/// closed curve's join, is shown by no pair of pieces crossing, the end
/// standing on the other curve.
fn crossing_about(
    a: &PlanarCurve,
    b: &PlanarCurve,
    (p, q): (&Piece, &Piece),
    options: CurveCurveOptions,
    tol: Tolerances,
) -> Option<Crossing<Point2>> {
    let seed = Cell::of(p, q).seed;
    let found = polish_2d(a, b, seed.0, seed.1, options, tol)?;
    let around = |curve: &PlanarCurve, piece: &Piece, at: f64| -> Option<Piece> {
        let (lo, hi) = order(piece.span.0, piece.span.1);
        let half = hi - lo;
        if at < lo - half || at > hi + half {
            return None;
        }
        let (d0, d1) = curve.domain();
        let span = ((at - half).min(lo).max(d0), (at + half).max(hi).min(d1));
        let ends = (
            curve.point_at(span.0, tol).ok()?,
            curve.point_at(span.1, tol).ok()?,
        );
        Some(Piece::of(curve, span, ends, piece.spread, tol))
    };
    let (pc, qc) = (around(a, p, found.on_a)?, around(b, q, found.on_b)?);
    let crosses_once = pc.sag.is_finite()
        && qc.sag.is_finite()
        && shown_to_cross(&pc, &qc, rounding_of(&pc, &qc))
        && shown_once(a, b, &pc, &qc, tol);
    (crosses_once || meets_only_at(a, b, (&pc, &qc), &found, tol)).then_some(found)
}

/// The arc of directions a stretch of `curve` over `span` heads in, away
/// from its start (or, `back`, from its end): the start of the arc, as an
/// angle, and its width, under half a turn. `None` where the curve's
/// tangents have no bound there, or turn half a turn.
fn heading(
    curve: &PlanarCurve,
    span: (f64, f64),
    back: bool,
    tol: Tolerances,
) -> Option<(f64, f64)> {
    use core::f64::consts::PI;
    // A reversed trim's tangents come back along its basis.
    let mut flip = back;
    let mut inner = curve;
    while let PlanarCurve::Trimmed(t) = inner {
        flip ^= t.is_reversed();
        inner = t.basis();
    }
    let sign = if flip { -1.0 } else { 1.0 };
    let tangents = ogeom_geom::span_hull::chart_tangents(curve, span, tol)?;
    let mut angles = tangents
        .iter()
        .filter(|t| t.x != 0.0 || t.y != 0.0)
        .map(|t| (sign * t.y).atan2(sign * t.x));
    let first = angles.next()?;
    let (mut lo, mut hi) = (0.0_f64, 0.0_f64);
    for angle in angles {
        let off = (angle - first + PI).rem_euclid(2.0 * PI) - PI;
        lo = lo.min(off);
        hi = hi.max(off);
    }
    (hi - lo < PI).then(|| ((first + lo).rem_euclid(2.0 * PI), hi - lo))
}

/// A stretch of a curve from a point: its span, whether it runs back
/// from the point, and how far its start stands from the point.
type Stretch = ((f64, f64), bool, f64);

/// The stretches of the piece `piece` of `curve` on either side of `at`,
/// each with whether it runs back from `at`, and how far its start stands
/// from the curve's point at `at`: before and after it, and past a closed
/// curve's join where `at` is one of its ends.
fn stretches_from(
    curve: &PlanarCurve,
    piece: &Piece,
    at: f64,
    tol: Tolerances,
) -> Option<Vec<Stretch>> {
    let (lo, hi) = order(piece.span.0, piece.span.1);
    let (d0, d1) = curve.domain();
    let slack = tol.parametric();
    let mut out = Vec::with_capacity(2);
    if at - lo > slack {
        out.push(((lo, at.min(hi)), true, 0.0));
    }
    if hi - at > slack {
        out.push(((at.max(lo), hi), false, 0.0));
    }
    if curve.is_closed(tol) {
        let width = (hi - lo).min(d1 - d0);
        let join = curve
            .point_at(d0, tol)
            .ok()?
            .distance(curve.point_at(d1, tol).ok()?);
        if at - d0 <= slack {
            out.push(((d1 - width, d1), true, join));
        }
        if d1 - at <= slack {
            out.push(((d0, d0 + width), false, join));
        }
    }
    Some(out)
}

/// Whether the pieces `p` of `a` and `q` of `b` meet only at `found` (the
/// same crossing within a hundred confusion distances): every stretch of
/// one from `found` heads in directions apart from every stretch of the
/// other's. A stretch from a point heading within an arc of directions
/// stays within the cone of that arc from the point, its every point the
/// start plus a blend of its tangents, so two stretches whose arcs stand
/// an angle `δ` apart, starting a gap `g` apart, can only meet within
/// `g / sin δ` of their starts. Shown at a curve's end, a crossing whose
/// pieces cannot cross the other's chord with both ends, and across a
/// closed curve's join.
fn meets_only_at(
    a: &PlanarCurve,
    b: &PlanarCurve,
    (p, q): (&Piece, &Piece),
    found: &Crossing<Point2>,
    tol: Tolerances,
) -> bool {
    use core::f64::consts::{FRAC_PI_2, PI};
    let (Some(on_a), Some(on_b)) = (
        stretches_from(a, p, found.on_a, tol),
        stretches_from(b, q, found.on_b, tol),
    ) else {
        return false;
    };
    if on_a.is_empty() || on_b.is_empty() {
        return false;
    }
    let heads = |curve: &PlanarCurve, stretches: &[Stretch]| {
        stretches
            .iter()
            .map(|&(span, back, join)| heading(curve, span, back, tol).map(|h| (h, join)))
            .collect::<Option<Vec<_>>>()
    };
    let (Some(heads_a), Some(heads_b)) = (heads(a, &on_a), heads(b, &on_b)) else {
        return false;
    };
    let near = tol.confusion() * 100.0;
    heads_a.iter().all(|&((s, w), join_a)| {
        heads_b.iter().all(|&((t, v), join_b)| {
            let d = (t - s).rem_euclid(2.0 * PI);
            let apart = (d - w).min(2.0 * PI - d - v);
            apart > 0.0 && (found.gap + join_a + join_b) <= near * apart.min(FRAC_PI_2).sin()
        })
    })
}

/// Split the pieces `p` of the first curve and `q` of the second until
/// every pair of their pieces is shown apart (its chords further from each
/// other than the two sags, or its pieces on either side of a circle's
/// level set, [`levels_apart`]), or shown to cross ([`shown_to_cross`])
/// with a crossing found on it, or both pieces lie within the touch floor
/// of their chords, where the pair is a crossing ([`crossing_about`]) or a
/// touch.
///
/// # Errors
///
/// [`NotDone`](ogeom_core::OgeomError::NotDone) where a pair still
/// neither shown apart nor settled is left when `budget` runs out, or a
/// piece has no hull: the pair may hold crossings it cannot tell.
fn resolve_2d(
    a: &PlanarCurve,
    b: &PlanarCurve,
    (p, q): (Piece, Piece),
    options: CurveCurveOptions,
    budget: &mut usize,
    out: &mut Resolved,
    tol: Tolerances,
) -> OgeomResult<()> {
    let mut stack = vec![(p, q)];
    while let Some((p, q)) = stack.pop() {
        if !(p.sag.is_finite() && q.sag.is_finite()) {
            ogeom_bail!(
                NotDone,
                "a piece of a planar curve near another has no hull to tell their crossings by"
            );
        }
        let rounding = rounding_of(&p, &q);
        if segments_gap_2d(p.ends, q.ends) > p.sag + q.sag + rounding {
            continue;
        }
        let flat = p.sag + q.sag <= touch_floor(rounding, tol);
        let crosses = shown_to_cross(&p, &q, rounding);
        if !crosses && !flat && chords_along(&p, &q) && levels_apart(a, b, &p, &q, tol) {
            continue;
        }
        if *budget == 0 {
            ogeom_bail!(
                NotDone,
                "two planar curves come near each other over more pairs of pieces than one \
                 intersection splits, and a pair was neither shown apart nor shown to cross"
            );
        }
        *budget -= 1;
        let once = crosses && shown_once(a, b, &p, &q, tol);
        if once && let Some(found) = crossing_in(a, b, (&p, &q), flat, options, tol) {
            out.crossings.push(found);
            continue;
        }
        if flat {
            match crossing_about(a, b, (&p, &q), options, tol) {
                Some(found) => out.crossings.push(found),
                None => out.touches.push(Cell::of(&p, &q)),
            }
            continue;
        }
        let split = if p.sag >= q.sag {
            p.halves(a, tol).map(|(l, r)| [(l, q), (r, q)])
        } else {
            q.halves(b, tol).map(|(l, r)| [(p, l), (p, r)])
        };
        match split {
            Some(pairs) => stack.extend(pairs),
            None => match once
                .then(|| crossing_in(a, b, (&p, &q), true, options, tol))
                .flatten()
                .or_else(|| crossing_about(a, b, (&p, &q), options, tol))
            {
                Some(found) => out.crossings.push(found),
                None => out.touches.push(Cell::of(&p, &q)),
            },
        }
    }
    Ok(())
}

/// The parameter halfway between `x` and `y` along `curve`, the short way
/// round across a closed curve's join.
fn halfway(curve: &PlanarCurve, x: f64, y: f64, tol: Tolerances) -> f64 {
    let middle = f64::midpoint(x, y);
    if !curve.is_closed(tol) {
        return middle;
    }
    let (d0, d1) = curve.domain();
    let period = d1 - d0;
    if (x - y).abs() <= 0.5 * period {
        return middle;
    }
    let across = middle + 0.5 * period;
    if across > d1 { across - period } else { across }
}

/// Whether the parameter spans `x` and `y` of `curve` meet, to `slack`:
/// overlapping, or one ending at a closed curve's join where the other
/// starts.
fn spans_meet(
    curve: &PlanarCurve,
    x: (f64, f64),
    y: (f64, f64),
    slack: f64,
    tol: Tolerances,
) -> bool {
    if x.0 <= y.1 + slack && y.0 <= x.1 + slack {
        return true;
    }
    if !curve.is_closed(tol) {
        return false;
    }
    let (d0, d1) = curve.domain();
    let at_start = |s: (f64, f64)| s.0 <= d0 + slack;
    let at_end = |s: (f64, f64)| s.1 >= d1 - slack;
    (at_start(x) && at_end(y)) || (at_end(x) && at_start(y))
}

/// Keep `found` among `crossings` unless it is one already held: within
/// a hundred confusion distances of it, with the curves staying within
/// the touch floor ([`touch_floor`], at the rounding of the points there)
/// of each other halfway between the two, the short way round a closed
/// curve. Two crossings with the curves parting more than that between
/// them are two. Where the two kept as one stand further apart than the
/// floor, the curves touch along the stretch between them, or cross twice
/// too near together to tell, and the crossing's reach grows to hold it:
/// one root found from two cells polishes to within rounding of itself.
fn keep_2d(
    a: &PlanarCurve,
    b: &PlanarCurve,
    crossings: &mut Vec<Crossing<Point2>>,
    found: Crossing<Point2>,
    spread: f64,
    tol: Tolerances,
) {
    let floor = |at: Point2| {
        touch_floor(
            at.x.abs().max(at.y.abs()) * spread * 64.0 * f64::EPSILON,
            tol,
        )
    };
    let near = tol.confusion() * 100.0;
    let same = |c: &Crossing<Point2>| {
        if c.point.distance(found.point) > near {
            return false;
        }
        let mid = (
            halfway(a, c.on_a, found.on_a, tol),
            halfway(b, c.on_b, found.on_b, tol),
        );
        match (a.point_at(mid.0, tol), b.point_at(mid.1, tol)) {
            (Ok(pa), Ok(pb)) => pa.distance(pb) <= floor(pa),
            _ => true,
        }
    };
    if let Some(held) = crossings.iter_mut().find(|c| same(c)) {
        let apart = held.point.distance(found.point);
        if apart > floor(found.point) {
            held.reach = held.reach.max(apart);
        }
        return;
    }
    crossings.push(found);
}

/// The length of a stretch of `curve`: the chords of `spans`, overlapping
/// spans taken once. Infinite where a chord's end does not evaluate.
fn stretch_length(
    curve: &PlanarCurve,
    spans: impl Iterator<Item = (f64, f64)>,
    tol: Tolerances,
) -> f64 {
    let mut spans: Vec<(f64, f64)> = spans.collect();
    spans.sort_by(|x, y| x.0.total_cmp(&y.0));
    let mut merged: Vec<(f64, f64)> = Vec::with_capacity(spans.len());
    for span in spans {
        match merged.last_mut() {
            Some(last) if span.0 <= last.1 => last.1 = last.1.max(span.1),
            _ => merged.push(span),
        }
    }
    merged
        .iter()
        .map(
            |m| match (curve.point_at(m.0, tol), curve.point_at(m.1, tol)) {
                (Ok(p), Ok(q)) => p.distance(q),
                _ => f64::INFINITY,
            },
        )
        .sum()
}

/// The touches among `cells` as contacts: cells whose spans on both curves
/// meet (across a closed curve's join too) are one stretch, answered by
/// one crossing at its nearest cell's approach, its reach the stretch's
/// length on the curve where it is the shorter. A crossing polished inside
/// a stretch is the touch's, and leaves the list.
fn touches_2d(
    a: &PlanarCurve,
    b: &PlanarCurve,
    mut cells: Vec<Cell>,
    crossings: &mut Vec<Crossing<Point2>>,
    tol: Tolerances,
) {
    if cells.is_empty() {
        return;
    }
    cells.sort_by(|x, y| x.on_a.0.total_cmp(&y.on_a.0));
    let slack = tol.parametric();
    let meets = |x: &Cell, y: &Cell| {
        spans_meet(a, x.on_a, y.on_a, slack, tol) && spans_meet(b, x.on_b, y.on_b, slack, tol)
    };
    // Each stretch: its nearest cell, and its cells.
    let mut stretches: Vec<(Cell, Vec<Cell>)> = Vec::new();
    for cell in cells {
        if let Some((best, members)) = stretches.last_mut()
            && members.iter().rev().any(|m| meets(m, &cell))
        {
            if cell.gap < best.gap {
                *best = cell;
            }
            members.push(cell);
            continue;
        }
        stretches.push((cell, vec![cell]));
    }
    // The last stretch along the first curve may meet the first across its
    // join.
    if stretches.len() > 1 {
        let last = stretches.len() - 1;
        let wraps = stretches[last]
            .1
            .iter()
            .any(|m| stretches[0].1.iter().any(|f| meets(m, f)));
        if wraps && let Some((best, members)) = stretches.pop() {
            let first = &mut stretches[0];
            if best.gap < first.0.gap {
                first.0 = best;
            }
            first.1.extend(members);
        }
    }
    for (best, members) in stretches {
        let inside = |c: &Crossing<Point2>| {
            let at = Cell {
                on_a: (c.on_a, c.on_a),
                on_b: (c.on_b, c.on_b),
                seed: (c.on_a, c.on_b),
                gap: c.gap,
            };
            members.iter().any(|m| meets(m, &at))
        };
        // The stretch's length: the curves meet only within the cells on
        // both, so the shorter of its lengths on the two. A straight curve
        // is within the floor of its chords at any length, and its cells
        // are cut no finer than its samples.
        let mut reach = stretch_length(a, members.iter().map(|m| m.on_a), tol).min(stretch_length(
            b,
            members.iter().map(|m| m.on_b),
            tol,
        ));
        let (Ok(pa), Ok(pb)) = (a.point_at(best.seed.0, tol), b.point_at(best.seed.1, tol)) else {
            continue;
        };
        for c in crossings.iter().filter(|c| inside(c)) {
            reach = reach.max(c.point.distance(pa) * 2.0);
        }
        crossings.retain(|c| !inside(c));
        crossings.push(Crossing {
            on_a: best.seed.0,
            on_b: best.seed.1,
            point: pa,
            gap: pa.distance(pb),
            reach: reach.max(tol.confusion()),
        });
    }
}

/// Where two planar curves cross, by their samples.
///
/// Two pieces that meet have segments within the pieces' sags of each
/// other, so every pair of segments that comes that near is split by the
/// pieces' hulls ([`resolve_2d`]) until each pair of its pieces is shown
/// apart, by its chords or by a circle's level function
/// ([`levels_apart`]), or shown to cross once, and that crossing is
/// polished from where the chords cross. Most pairs that cross are shown
/// so on their first bounds and never split. A pair whose pieces both lie
/// within the touch floor of their chords is one crossing where the
/// pieces about the polish meet only there ([`crossing_about`]: a curve's
/// end on the other, a closed curve's join), and otherwise a touch: one
/// crossing for the stretch, its `reach` the stretch's length, which a
/// reader counting crossings for parity cannot count. A piece with no
/// hull, or of a curve with no tangent bound ([`tangent_bounded`]), is
/// read by its segments alone: where they cross, the polish from there is
/// kept.
///
/// # Errors
///
/// [`NotDone`](ogeom_core::OgeomError::NotDone) where pairs are left that
/// splitting has not settled when its budget runs out, or where a split
/// leaves a piece with no hull: the curves may cross there in ways the
/// pieces have not told, and no answer is guessed.
pub(super) fn general_2d(
    a: &PlanarCurve,
    b: &PlanarCurve,
    options: CurveCurveOptions,
    tol: Tolerances,
) -> OgeomResult<CurveIntersection<Point2>> {
    let (ha, hb) = sample_2d_pair(a, b, options.samples, tol);
    let (sa, sb) = (&ha.sampled, &hb.sampled);
    let bounded = tangent_bounded(a) && tangent_bounded(b);
    let (spread_a, spread_b) = (weight_spread(a), weight_spread(b));

    // How far each segment's piece may stand from it, as a bound: its
    // share where its run was held flat, what its hull says where the hold
    // stopped short, and nothing known where it has no hull.
    let bounds = |c: &PlanarCurve, h: &Held, spread: f64| -> Vec<Piece> {
        let s = &h.sampled;
        (0..s.points.len())
            .map(|i| {
                let k = i.max(1).min(s.points.len().saturating_sub(1));
                if k == 0 {
                    return Piece {
                        span: (s.parameters[0], s.parameters[0]),
                        ends: (s.points[0], s.points[0]),
                        sag: f64::INFINITY,
                        spread,
                    };
                }
                let span = (s.parameters[k - 1], s.parameters[k]);
                let ends = (s.points[k - 1], s.points[k]);
                if h.whole[k] && h.runs[h.run_of[k]].held {
                    let sag = FLAT_SHARE.mul_add(ends.0.distance(ends.1), tol.confusion());
                    Piece {
                        span,
                        ends,
                        sag,
                        spread,
                    }
                } else {
                    Piece::of(c, span, ends, spread, tol)
                }
            })
            .collect()
    };
    let near_runs =
        |i: usize, j: usize| match (ha.runs[ha.run_of[i]].boxed, hb.runs[hb.run_of[j]].boxed) {
            (Some(x), Some(y)) => x.intersects(&y),
            _ => true,
        };
    let (mut bound_a, mut bound_b) = (None, None);
    let (mut hulled_a, mut hulled_b) = (vec![None; sa.points.len()], vec![None; sb.points.len()]);
    let hulled = |c: &PlanarCurve, cache: &mut Vec<Option<Piece>>, p: Piece, i: usize| {
        *cache[i].get_or_insert_with(|| Piece::of(c, p.span, p.ends, p.spread, tol))
    };
    let mut budget = MOST_CELLS.max(
        CELLS_PER_SAMPLE * (sa.points.len() + sb.points.len())
            + CELLS_PER_SPAN * (knot_spans(a) + knot_spans(b)),
    );
    let mut resolved = Resolved::default();
    // Crossings of segments whose pieces have no hull, or whose curves no
    // tangent bound, polished from where the segments cross and kept as
    // the samples find them.
    let mut loose: Vec<Crossing<Point2>> = Vec::new();
    for i in 1..sa.points.len() {
        for j in 1..sb.points.len() {
            if !near_runs(i, j) {
                continue;
            }
            let (pa, pb) = (sa.points[i - 1], sa.points[i]);
            let (qa, qb) = (sb.points[j - 1], sb.points[j]);
            let (p, q) = (
                bound_a.get_or_insert_with(|| bounds(a, &ha, spread_a))[i],
                bound_b.get_or_insert_with(|| bounds(b, &hb, spread_b))[j],
            );
            let within = p.sag + q.sag;
            let boxed_apart = pa.x.max(pb.x) + within < qa.x.min(qb.x)
                || qa.x.max(qb.x) + within < pa.x.min(pb.x)
                || pa.y.max(pb.y) + within < qa.y.min(qb.y)
                || qa.y.max(qb.y) + within < pa.y.min(pb.y);
            if boxed_apart || segments_gap_2d(p.ends, q.ends) > within {
                continue;
            }
            // Most crossings are shown on the bounds alone.
            if within.is_finite()
                && shown_to_cross(&p, &q, rounding_of(&p, &q))
                && shown_once(a, b, &p, &q, tol)
                && let Some(found) = crossing_in(a, b, (&p, &q), false, options, tol)
            {
                resolved.crossings.push(found);
                continue;
            }
            // A held piece's share is a bound on its sag; its hull says
            // how far it stands.
            let p = hulled(a, &mut hulled_a, p, i);
            let q = hulled(b, &mut hulled_b, q, j);
            if !(bounded && p.sag.is_finite() && q.sag.is_finite()) {
                if let Some((u, v)) = segments_cross_2d(p.ends, q.ends)
                    && let Some(found) = polish_2d(a, b, p.at(u), q.at(v), options, tol)
                {
                    keep_2d(a, b, &mut loose, found, spread_a.max(spread_b), tol);
                }
                continue;
            }
            resolve_2d(a, b, (p, q), options, &mut budget, &mut resolved, tol)?;
        }
    }
    let mut crossings = Vec::with_capacity(resolved.crossings.len());
    for found in resolved.crossings.into_iter().chain(loose) {
        keep_2d(a, b, &mut crossings, found, spread_a.max(spread_b), tol);
    }
    touches_2d(a, b, resolved.touches, &mut crossings, tol);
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
    // The residual met is a hundredth of the confusion distance; where the
    // curves meet at an angle `θ`, the crossing stands up to that over
    // `sin θ` along them. Full steps while the residual falls settle a
    // shallow crossing too.
    let mut x = found.0;
    let mut residual = found.1;
    for _ in 0..8 {
        let (r, j) = system(&x);
        let det = j[0][0] * j[1][1] - j[0][1] * j[1][0];
        if residual == 0.0 || det == 0.0 || !det.is_finite() {
            break;
        }
        let step = [
            (r[0] * j[1][1] - r[1] * j[0][1]) / det,
            (j[0][0] * r[1] - j[1][0] * r[0]) / det,
        ];
        let next = [x[0] - step[0], x[1] - step[1]];
        let (rn, _) = system(&next);
        let norm = rn[0].hypot(rn[1]);
        if norm.partial_cmp(&residual) != Some(core::cmp::Ordering::Less) {
            break;
        }
        (x, residual) = (next, norm);
    }
    let (t, s) = (clamp_2d(a, x[0]), clamp_2d(b, x[1]));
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
