//! Whether a chart point lies outside a face's trim, proved from the
//! pcurves themselves rather than read off a drawn ring.
//!
//! The trim of a face on a sphere or a torus is the region its wires wind
//! round in the chart, a whole period over. The winding number of a closed
//! chart path about a point is the turn the path makes as seen from it, and
//! a stretch of path held in a box that leaves the point out turns through
//! less than half a turn: the box is convex, so every direction from the
//! point to it lies within one half-plane, and the turn is the angle between
//! the stretch's two ends, read in the principal range. Each pcurve is
//! split until every piece's certified hull leaves the point out; the sum
//! of the pieces' angles is then the winding number to rounding, and a
//! point the wires wind round no copy of is outside the face.
//!
//! A hull is certified for its piece over its parameter range: a segment by
//! its ends, a conic, hyperbola or trigonometric trace by its ends widened
//! by its speed over half the range (every point of the piece lies within
//! that of one end), a spline by its control net cut down to the range
//! (positive weights only), a trim by its basis, an offset by its basis
//! widened by its distance. Each is widened again by the face's tolerance
//! read in the chart and by rounding. Wherever a hull cannot be made to
//! leave the point out (an offset hugging it, a point on the boundary, a
//! split budget spent), or the wires do not close in the chart, nothing is
//! proved and the caller keeps the point.

use ogeom_core::Tolerances;
use ogeom_geom::{Curve2d as _, PlanarCurve, Surface as _, SurfaceGeometry};
use ogeom_math::{Point2, Vector2, Weighted};
use ogeom_topo::{EdgeRepr, Model, Orientation, PCurveId, Shape, SurfaceId};

/// The most pieces one point's winding number may be split into.
const PIECES: usize = 1 << 14;

/// The deepest a pcurve is halved for one point.
const DEPTH: u32 = 48;

/// The size, in the chart, below which a piece still holding the point
/// is not halved again: the boundary passes that close to it, and the
/// point is kept.
const RESOLVE: f64 = 1e-6;

/// The most period copies of a point the trim is asked about.
const COPIES: i64 = 64;

/// How far apart, in the chart, two consecutive pcurves may end and still
/// be read as meeting: the straight stretch closing the gap must itself
/// leave the point out.
const GAP: f64 = 1e-4;

/// One stretch of a face's chart boundary, walked in the wire's direction.
#[derive(Debug, Clone)]
enum Stretch {
    /// A pcurve from `from` to `to` of its own parameter, moved by `shift`
    /// (whole periods) to continue the stretch before it.
    Curve {
        id: PCurveId,
        from: f64,
        to: f64,
        shift: Vector2,
    },
    /// One Bezier piece of a spline pcurve, its net in the walk's order,
    /// already moved by its whole periods.
    Bezier(Vec<Weighted<Point2>>),
    /// The straight closure between two pcurves' ends.
    Gap(Point2, Point2),
}

/// A face's wires as closed chart paths, with the box they span.
#[derive(Debug)]
pub(crate) struct ChartLoops {
    stretches: Vec<Stretch>,
    low: Point2,
    high: Point2,
    periods: (Option<f64>, Option<f64>),
    /// The latitudes a sphere's chart is a chart over; `None` on a torus.
    latitudes: Option<(f64, f64)>,
    /// The largest tolerance of the edges: how far the face may reach past
    /// its pcurves.
    pub(crate) edge_tolerance: f64,
}

impl ChartLoops {
    /// The wires of `face` on the sphere or torus `surface` as closed chart
    /// paths, or `None` where an edge has no pcurve there or a wire does not
    /// close in the chart (it winds a period, or its pcurves do not meet).
    pub(crate) fn of(
        model: &Model,
        face: &Shape,
        surface_id: SurfaceId,
        surface: &SurfaceGeometry,
        tol: Tolerances,
    ) -> ogeom_core::OgeomResult<Option<Self>> {
        let turn = core::f64::consts::TAU;
        let latitudes = match surface {
            SurfaceGeometry::Sphere(_) => {
                Some((-0.5 * core::f64::consts::PI, 0.5 * core::f64::consts::PI))
            }
            SurfaceGeometry::Torus(_) => None,
            _ => return Ok(None),
        };
        let periods = (
            surface.is_periodic_u().then_some(turn),
            surface.is_periodic_v().then_some(turn),
        );
        let mut stretches = Vec::new();
        let mut edge_tolerance = 0.0_f64;
        let (mut low, mut high) = (
            Point2::new(f64::INFINITY, f64::INFINITY),
            Point2::new(f64::NEG_INFINITY, f64::NEG_INFINITY),
        );
        for wire in model.children_of(face)? {
            let mut edges = model.ordered_children_of(&wire)?;
            let is_seam = |e: &Shape| {
                model
                    .node(e)
                    .and_then(|n| n.data().as_edge())
                    .and_then(|d| d.pcurve_for(surface_id, e.location()))
                    .is_some_and(|r| matches!(r, EdgeRepr::Seam { .. }))
            };
            // A seam's side is the one continuing the walk, so the walk
            // starts off a seam.
            let Some(start) = edges.iter().position(|e| !is_seam(e)) else {
                return Ok(None);
            };
            edges.rotate_left(start);
            let mut first: Option<Point2> = None;
            let mut last: Option<Point2> = None;
            for edge in &edges {
                let Some(data) = model.node(edge).and_then(|n| n.data().as_edge()) else {
                    return Ok(None);
                };
                edge_tolerance = edge_tolerance.max(data.tolerance.get());
                let Some(repr) = data.pcurve_for(surface_id, edge.location()) else {
                    return Ok(None);
                };
                let (sides, range) = match repr {
                    EdgeRepr::PCurve { curve, range, .. } => ([Some(*curve), None], *range),
                    EdgeRepr::Seam {
                        forward,
                        reversed,
                        range,
                        ..
                    } => ([Some(*forward), Some(*reversed)], *range),
                    _ => return Ok(None),
                };
                let (from, to) = if edge.orientation() == Orientation::Reversed {
                    (range.1, range.0)
                } else {
                    range
                };
                // The side and the whole-period shift whose start lies
                // nearest the walk's end so far.
                let mut best: Option<(f64, PCurveId, Vector2, Point2, Point2)> = None;
                for id in sides.into_iter().flatten() {
                    let Some(curve) = model.geometry().pcurve(id) else {
                        return Ok(None);
                    };
                    let (Ok(a), Ok(b)) = (curve.point_at(from, tol), curve.point_at(to, tol))
                    else {
                        return Ok(None);
                    };
                    let shift = last.map_or(Vector2::new(0.0, 0.0), |end| {
                        let whole = |d: f64, p: Option<f64>| p.map_or(0.0, |p| (d / p).round() * p);
                        Vector2::new(whole(end.x - a.x, periods.0), whole(end.y - a.y, periods.1))
                    });
                    let (a, b) = (a + shift, b + shift);
                    let gap = last.map_or(0.0, |end| sup(end, a));
                    if best.is_none_or(|(g, ..)| gap < g) {
                        best = Some((gap, id, shift, a, b));
                    }
                }
                let Some((gap, id, shift, a, b)) = best else {
                    return Ok(None);
                };
                if gap.is_nan() || gap > GAP {
                    return Ok(None);
                }
                let Some(curve) = model.geometry().pcurve(id) else {
                    return Ok(None);
                };
                // A spline is split into its Bezier pieces once, and each
                // piece halved by de Casteljau; its ends are its nets'.
                let (a, b, own) = match bezier_nets(curve, from, to, shift, tol) {
                    Nets::Failed => return Ok(None),
                    Nets::Pieces(nets) if !nets.is_empty() => {
                        let (Some(head), Some(tail)) = (
                            nets.first().and_then(|n| n.first()),
                            nets.last().and_then(|n| n.last()),
                        ) else {
                            return Ok(None);
                        };
                        let (a, b) = (head.point(), tail.point());
                        let mut own = Vec::with_capacity(nets.len());
                        for net in nets {
                            for w in &net {
                                let q = w.point();
                                low = Point2::new(low.x.min(q.x), low.y.min(q.y));
                                high = Point2::new(high.x.max(q.x), high.y.max(q.y));
                            }
                            own.push(Stretch::Bezier(net));
                        }
                        (a, b, own)
                    }
                    Nets::Pieces(_) | Nets::NotSpline => {
                        let Ok(Some((lo, hi))) = piece_hull(curve, from.min(to), from.max(to), tol)
                        else {
                            return Ok(None);
                        };
                        low = Point2::new(low.x.min(lo.x + shift.x), low.y.min(lo.y + shift.y));
                        high = Point2::new(high.x.max(hi.x + shift.x), high.y.max(hi.y + shift.y));
                        (
                            a,
                            b,
                            vec![Stretch::Curve {
                                id,
                                from,
                                to,
                                shift,
                            }],
                        )
                    }
                };
                if let Some(end) = last {
                    stretches.push(Stretch::Gap(end, a));
                }
                stretches.extend(own);
                first.get_or_insert(a);
                last = Some(b);
            }
            // Closed in the chart itself, not a period over: a wire that
            // closes only a period over winds round the surface, and the
            // region it bounds is no winding number's.
            let (Some(head), Some(tail)) = (first, last) else {
                return Ok(None);
            };
            let closing = sup(tail, head);
            if closing.is_nan() || closing > GAP {
                return Ok(None);
            }
            stretches.push(Stretch::Gap(tail, head));
        }
        if stretches.is_empty()
            || !(low.x.is_finite() && high.x.is_finite() && low.y.is_finite() && high.y.is_finite())
        {
            return Ok(None);
        }
        Ok(Some(Self {
            stretches,
            low,
            high,
            periods,
            latitudes,
            edge_tolerance,
        }))
    }

    /// Whether no copy of `at`, a whole period over, lies within the trim
    /// or within `margin` (chart units) of its boundary. `false` wherever
    /// that is not proved.
    pub(crate) fn leaves_out(
        &self,
        model: &Model,
        at: Point2,
        margin: f64,
        tol: Tolerances,
    ) -> bool {
        if !(margin.is_finite() && margin >= 0.0) {
            return false;
        }
        // A sphere's chart past its latitudes folds back over itself: a
        // path there names points the copies below do not.
        if let Some((south, north)) = self.latitudes
            && (self.low.y < south - margin || self.high.y > north + margin)
        {
            return false;
        }
        let copies = |x: f64, lo: f64, hi: f64, period: Option<f64>| -> Option<Vec<f64>> {
            let (lo, hi) = (lo - margin, hi + margin);
            let Some(p) = period else {
                return Some(if x >= lo && x <= hi {
                    vec![x]
                } else {
                    Vec::new()
                });
            };
            let (first, last) = (((lo - x) / p).ceil(), ((hi - x) / p).floor());
            if !(first.is_finite() && last.is_finite()) {
                return None;
            }
            #[allow(
                clippy::cast_possible_truncation,
                reason = "checked finite, compared with COPIES"
            )]
            let (first, last) = (first as i64, last as i64);
            if last - first > COPIES {
                return None;
            }
            #[allow(clippy::cast_precision_loss, reason = "at most COPIES turns")]
            Some((first..=last).map(|k| (k as f64).mul_add(p, x)).collect())
        };
        let (Some(us), Some(vs)) = (
            copies(at.x, self.low.x, self.high.x, self.periods.0),
            copies(at.y, self.low.y, self.high.y, self.periods.1),
        ) else {
            return false;
        };
        // Copies beyond the box the paths span are wound round by nothing.
        for &u in &us {
            for &v in &vs {
                let Some(turn) = self.turn_about(model, Point2::new(u, v), margin, tol) else {
                    return false;
                };
                // A closed path turns a whole number of times; half a turn
                // is far wider than the rounding of the sum.
                if turn.abs() >= core::f64::consts::PI {
                    return false;
                }
            }
        }
        true
    }

    /// The whole turn the paths make about `p`, or `None` where a piece
    /// cannot be held off it.
    fn turn_about(&self, model: &Model, p: Point2, margin: f64, tol: Tolerances) -> Option<f64> {
        let mut budget = PIECES;
        let mut total = 0.0;
        for stretch in &self.stretches {
            total += match *stretch {
                Stretch::Bezier(ref net) => net_turn(net, p, margin, DEPTH, &mut budget)?,
                Stretch::Gap(a, b) => {
                    let (lo, hi) = corners(a, b);
                    if !clear_of(lo, hi, p, margin) {
                        return None;
                    }
                    angle(a - p, b - p)
                }
                Stretch::Curve {
                    id,
                    from,
                    to,
                    shift,
                } => {
                    let curve = model.geometry().pcurve(id)?;
                    let a = curve.point_at(from, tol).ok()? + shift;
                    let b = curve.point_at(to, tol).ok()? + shift;
                    let piece = Piece {
                        curve,
                        shift,
                        p,
                        margin,
                        tol,
                    };
                    piece.turn(from, a, to, b, DEPTH, &mut budget)?
                }
            };
        }
        Some(total)
    }
}

/// One pcurve, moved by `shift`, read about the point `p`.
struct Piece<'a> {
    curve: &'a PlanarCurve,
    shift: Vector2,
    p: Point2,
    margin: f64,
    tol: Tolerances,
}

impl Piece<'_> {
    /// The turn about `p` of the curve from `s` (at `a`) to `e` (at `b`),
    /// halving the range until each half's hull leaves `p` out.
    fn turn(
        &self,
        s: f64,
        a: Point2,
        e: f64,
        b: Point2,
        depth: u32,
        budget: &mut usize,
    ) -> Option<f64> {
        *budget = budget.checked_sub(1)?;
        let (lo, hi) = piece_hull(self.curve, s.min(e), s.max(e), self.tol).ok()??;
        let (lo, hi) = (lo + self.shift, hi + self.shift);
        // The ends are evaluated, not taken from the hull: keep them in it.
        let (lo, hi) = (
            Point2::new(lo.x.min(a.x).min(b.x), lo.y.min(a.y).min(b.y)),
            Point2::new(hi.x.max(a.x).max(b.x), hi.y.max(a.y).max(b.y)),
        );
        if clear_of(lo, hi, self.p, self.margin) {
            return Some(angle(a - self.p, b - self.p));
        }
        let mid = f64::midpoint(s, e);
        if depth == 0 || mid == s || mid == e || sup(lo, hi) <= RESOLVE.max(2.0 * self.margin) {
            return None;
        }
        let m = self.curve.point_at(mid, self.tol).ok()? + self.shift;
        Some(
            self.turn(s, a, mid, m, depth - 1, budget)?
                + self.turn(mid, m, e, b, depth - 1, budget)?,
        )
    }
}

/// The turn about `p` of the Bezier piece with control net `net`, every
/// weight positive, so that the piece lies in the hull of its net's
/// points: halved at its middle until each half's hull leaves `p` out.
fn net_turn(
    net: &[Weighted<Point2>],
    p: Point2,
    margin: f64,
    depth: u32,
    budget: &mut usize,
) -> Option<f64> {
    use ogeom_math::bspline::Blend as _;
    *budget = budget.checked_sub(1)?;
    let (a, b) = (net.first()?.point(), net.last()?.point());
    let (mut lo, mut hi) = corners(a, b);
    for w in net {
        let q = w.point();
        lo = Point2::new(lo.x.min(q.x), lo.y.min(q.y));
        hi = Point2::new(hi.x.max(q.x), hi.y.max(q.y));
    }
    if clear_of(lo, hi, p, margin) {
        return Some(angle(a - p, b - p));
    }
    if depth == 0 || sup(lo, hi) <= RESOLVE.max(2.0 * margin) {
        return None;
    }
    // De Casteljau at the middle: the two halves share the point there.
    let mut row = net.to_vec();
    let mut left = Vec::with_capacity(net.len());
    let mut right = Vec::with_capacity(net.len());
    while let Some(&head) = row.first() {
        left.push(head);
        right.push(*row.last()?);
        row = row.windows(2).map(|w| w[0].lerp(w[1], 0.5)).collect();
    }
    right.reverse();
    Some(
        net_turn(&left, p, margin, depth - 1, budget)?
            + net_turn(&right, p, margin, depth - 1, budget)?,
    )
}

/// What [`bezier_nets`] makes of a pcurve.
enum Nets {
    /// Not a spline, nor a trim of one.
    NotSpline,
    /// A spline whose pieces cannot be read: a weight not positive, a range
    /// past its domain.
    Failed,
    /// The Bezier nets over the range, in the walk's order.
    Pieces(Vec<Vec<Weighted<Point2>>>),
}

/// The Bezier pieces of a spline pcurve, or a trim of one, from `from` to
/// `to` of its own parameter, cut to that range and moved by `shift`.
fn bezier_nets(curve: &PlanarCurve, from: f64, to: f64, shift: Vector2, tol: Tolerances) -> Nets {
    use ogeom_math::bspline::Blend as _;
    match curve {
        PlanarCurve::Trimmed(t) if matches!(t.basis(), PlanarCurve::BSpline(_)) => {
            let (a, b) = curve.domain();
            let on = |x: f64| if t.is_reversed() { a + b - x } else { x };
            bezier_nets(t.basis(), on(from), on(to), shift, tol)
        }
        PlanarCurve::BSpline(spline) => {
            let (lo, hi) = (from.min(to), from.max(to));
            let (start, end) = spline.knots().domain();
            let slack = tol.parametric();
            if !(lo >= start - slack && hi <= end + slack) {
                return Nets::Failed;
            }
            let (lo, hi) = (lo.max(start), hi.min(end));
            let Ok(segments) = ogeom_math::bspline::to_bezier_segments(
                spline.knots(),
                spline.control_points(),
                tol,
            ) else {
                return Nets::Failed;
            };
            // De Casteljau at `t`: the net's two halves.
            let cut = |net: &[Weighted<Point2>], t: f64| {
                let mut row = net.to_vec();
                let (mut left, mut right) = (Vec::new(), Vec::new());
                while let (Some(&head), Some(&tail)) = (row.first(), row.last()) {
                    left.push(head);
                    right.push(tail);
                    row = row.windows(2).map(|w| w[0].lerp(w[1], t)).collect();
                }
                right.reverse();
                (left, right)
            };
            let mut nets = Vec::new();
            for ((a, b), net) in segments {
                if !(b > lo && a < hi && b > a) {
                    continue;
                }
                let mut net = net;
                let mut a0 = a;
                if lo > a {
                    net = cut(&net, (lo - a) / (b - a)).1;
                    a0 = lo;
                }
                if hi < b {
                    net = cut(&net, (hi - a0) / (b - a0)).0;
                }
                if net.iter().any(|w| w.weight.is_nan() || w.weight <= 0.0) {
                    return Nets::Failed;
                }
                let moved: Vec<Weighted<Point2>> = net
                    .iter()
                    .map(|w| Weighted {
                        scaled: w.scaled.add(Point2::from_vector(shift * w.weight)),
                        weight: w.weight,
                    })
                    .collect();
                nets.push(moved);
            }
            if from > to {
                nets.reverse();
                for net in &mut nets {
                    net.reverse();
                }
            }
            Nets::Pieces(nets)
        }
        _ => Nets::NotSpline,
    }
}

/// The signed angle from `a` to `b`, in `(-pi, pi]`.
fn angle(a: Vector2, b: Vector2) -> f64 {
    (a.x * b.y - a.y * b.x).atan2(a.x * b.x + a.y * b.y)
}

/// The larger coordinate difference of two chart points.
fn sup(a: Point2, b: Point2) -> f64 {
    (a.x - b.x).abs().max((a.y - b.y).abs())
}

fn corners(a: Point2, b: Point2) -> (Point2, Point2) {
    (
        Point2::new(a.x.min(b.x), a.y.min(b.y)),
        Point2::new(a.x.max(b.x), a.y.max(b.y)),
    )
}

/// Whether the box `[lo, hi]`, widened by `margin` and by rounding, leaves
/// `p` out.
fn clear_of(lo: Point2, hi: Point2, p: Point2, margin: f64) -> bool {
    let size =
        lo.x.abs()
            .max(lo.y.abs())
            .max(hi.x.abs())
            .max(hi.y.abs())
            .max(p.x.abs())
            .max(p.y.abs());
    let widen = margin + 16.0 * f64::EPSILON * (1.0 + size);
    p.x < lo.x - widen || p.x > hi.x + widen || p.y < lo.y - widen || p.y > hi.y + widen
}

/// A certified bound, as its low and high corners, of `curve` over
/// `[lo, hi]` of its own parameter, shrinking with the range; `None` where
/// none is known (a spline with a weight not positive).
fn piece_hull(
    curve: &PlanarCurve,
    lo: f64,
    hi: f64,
    tol: Tolerances,
) -> ogeom_core::OgeomResult<Option<(Point2, Point2)>> {
    let ends = || -> ogeom_core::OgeomResult<(Point2, Point2)> {
        Ok(corners(curve.point_at(lo, tol)?, curve.point_at(hi, tol)?))
    };
    // Every point of a curve of speed at most `(sx, sy)` along each axis
    // lies within that speed times half the range of one of its ends.
    let swung = |sx: f64, sy: f64| -> ogeom_core::OgeomResult<Option<(Point2, Point2)>> {
        let (l, h) = ends()?;
        let half = 0.5 * (hi - lo);
        let (wx, wy) = (sx * half, sy * half);
        Ok((wx.is_finite() && wy.is_finite()).then(|| {
            (
                Point2::new(l.x - wx, l.y - wy),
                Point2::new(h.x + wx, h.y + wy),
            )
        }))
    };
    Ok(match curve {
        PlanarCurve::Line(_) => Some(ends()?),
        // `centre + r (cos t x + sin t y)`, unit axes: speed `r`.
        PlanarCurve::Circle(c) => {
            let r = c.circle().radius().abs();
            swung(r, r)?
        }
        // `centre + a cos t x + b sin t y`: speed at most the larger radius.
        PlanarCurve::Ellipse(e) => {
            let r = e
                .ellipse()
                .major_radius()
                .abs()
                .max(e.ellipse().minor_radius().abs());
            swung(r, r)?
        }
        // `centre + a cosh t x + b sinh t y`, read at `t` or mirrored
        // across the domain: speed at most `(a + b) cosh` of the largest
        // `|t|` either reading reaches.
        PlanarCurve::Hyperbola(h) => {
            let (d0, d1) = curve.domain();
            let reach = [lo, hi, d0 + d1 - lo, d0 + d1 - hi]
                .iter()
                .fold(0.0_f64, |m, t| m.max(t.abs()));
            let s = (h.hyperbola().major_radius().abs() + h.hyperbola().minor_radius().abs())
                * reach.cosh();
            swung(s, s)?
        }
        // `c + d t + a cos t + b sin t`: along each axis the speed is at
        // most `|d| + |a| + |b|` there.
        PlanarCurve::Trig(t) => {
            let (d, a, b) = (t.linear(), t.cosine(), t.sine());
            swung(
                d.x.abs() + a.x.abs() + b.x.abs(),
                d.y.abs() + a.y.abs() + b.y.abs(),
            )?
        }
        PlanarCurve::BSpline(spline) => spline_net_over(spline, lo, hi, tol),
        // A trim runs on its basis's parameter, mirrored across its own
        // domain where it runs backwards.
        PlanarCurve::Trimmed(t) => {
            let (a, b) = curve.domain();
            let (l, h) = if t.is_reversed() {
                (a + b - hi, a + b - lo)
            } else {
                (lo, hi)
            };
            piece_hull(t.basis(), l, h, tol)?
        }
        // An offset runs on its basis's parameter, its distance off it.
        PlanarCurve::Offset(o) => piece_hull(o.basis(), lo, hi, tol)?.map(|(l, h)| {
            let d = o.distance().abs();
            (Point2::new(l.x - d, l.y - d), Point2::new(h.x + d, h.y + d))
        }),
    })
}

/// A spline's control net cut down to `[lo, hi]`, as a box; the net of a
/// rational spline bounds it only where every weight is positive.
fn spline_net_over(
    spline: &ogeom_geom::BSpline2d,
    lo: f64,
    hi: f64,
    tol: Tolerances,
) -> Option<(Point2, Point2)> {
    let (start, end) = spline.knots().domain();
    let mut knots = spline.knots().clone();
    let mut net: Vec<Weighted<Point2>> = spline.control_points().to_vec();
    if lo > start + tol.parametric() && lo < end - tol.parametric() {
        let (_, (k, n)) = ogeom_math::bspline::split(&knots, &net, lo, tol).ok()?;
        knots = k;
        net = n;
    }
    let end = knots.domain().1;
    if hi > knots.domain().0 + tol.parametric() && hi < end - tol.parametric() {
        let ((_, n), _) = ogeom_math::bspline::split(&knots, &net, hi, tol).ok()?;
        net = n;
    }
    if net.iter().any(|w| w.weight.is_nan() || w.weight <= 0.0) {
        return None;
    }
    let mut out: Option<(Point2, Point2)> = None;
    for w in &net {
        let q = w.point();
        out = Some(out.map_or((q, q), |(l, h)| {
            (
                Point2::new(l.x.min(q.x), l.y.min(q.y)),
                Point2::new(h.x.max(q.x), h.y.max(q.y)),
            )
        }));
    }
    out
}
