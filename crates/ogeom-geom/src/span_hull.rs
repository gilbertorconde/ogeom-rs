//! How far a curve can stand from the chord between two of its points.
//!
//! A polyline read off a curve at a few parameters says nothing about the
//! curve between them: a spline can leave its chord and come back between
//! two readings, and a test at the middle and the quarters of a span sees a
//! straight line where the curve makes a lobe. Here every span is bounded
//! by a set of points whose convex hull holds the curve over it, built from
//! the curve's own structure, and the chord is compared with the farthest
//! of them. Distance to a segment is convex, so no point of the hull, and
//! so no point of the curve, stands farther from the chord than the
//! farthest hull point does.
//!
//! The hulls:
//!
//! - a line is its chord;
//! - a circle arc under half a turn, read at one scale both ways, stands
//!   from its chord by its sagitta, at its middle, with no hull needed;
//! - a circle, ellipse or hyperbola arc lies between its chord and the
//!   tangent at its parametric middle, which an affine image of a circle or
//!   of the unit hyperbola keeps parallel to the chord, and inside the
//!   triangle of its chord and its end tangents: the four corners of that
//!   trapezoid, the arc cut into pieces of at most `MAX_TURN` first and
//!   halved where that is not tight enough;
//! - a parabola is a quadratic Bezier piece, its middle control point
//!   where its end tangents meet;
//! - a spline is cut at its knots, each piece's Bezier net found from the
//!   blossom of its span (positive weights only), and a net standing past
//!   the target halved by de Casteljau a few times before the span is
//!   given up as too coarse;
//! - a trig trace and a helix stand within `(b - a)^2 / 8 * M` of the
//!   point their chord is at the same share, `M` bounding the second
//!   derivative's length;
//! - a trim is its basis over the mapped range, clamped to its domain as
//!   its evaluation clamps;
//! - an offset of a line is a line, and in the plane an offset of a circle
//!   a circle. Any other offset point is its basis point moved `d` along a
//!   unit normal, so it lies in the basis's hull plus `d` times the hull of
//!   the arc of normals the piece can have (`offset_hull`). That arc is
//!   bounded by the cone the piece's tangents lie in: the differences of a
//!   polynomial net's control points (its hodograph), every difference of
//!   a later control point less an earlier one for a rational net, the two
//!   end tangents for a conic piece, whose tangent turns one way by less
//!   than half a turn, and the hull of the hodograph's own ellipse arc for
//!   a trig trace.
//!
//! A chart curve is read in space through the surface's tangent lengths,
//! bounded over the box of each piece's hull and its chord (see
//! `bounds`): between a point of the curve and a point of the chord the
//! surface moves at most `|S_u| du + |S_v| dv`, which is the scaled
//! distance itself on a chart whose tangents stand at right angles, and
//! within `sqrt(2)` times it on any other.
//!
//! Anything else has no hull here and is answered [`Verdict::Unknown`].

mod bounds;

use crate::{Curve, Curve2d as _, Curve3d as _, PlanarCurve, SurfaceGeometry};
use ogeom_core::Tolerances;
use ogeom_math::{Point, Point2, Vector2, Weighted};

pub(crate) use bounds::tangent_scales;

/// The most a conic piece turns before it is cut again.
const MAX_TURN: f64 = 0.5;

/// How many times a spline piece's net, or a conic piece, is halved before
/// the span is called too coarse.
const NET_HALVINGS: u32 = 4;

/// How many times an offset's piece is halved: its hull closes on the
/// curve only linearly in the piece's turn.
const OFFSET_HALVINGS: u32 = 8;

/// The most conic pieces one span is cut into.
const MAX_ARCS: usize = 64;

/// What the hull says of one span against a target distance.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Verdict {
    /// Every point of the curve over the span lies within the target of
    /// its chord.
    Within,
    /// The hull reaches past the target: the span is to be split.
    Beyond,
    /// The curve, or the surface a chart curve is read through, has no
    /// bound here.
    Unknown,
}

/// A point in `N` dimensions.
type P<const N: usize> = [f64; N];

/// The plane an offset's normals lie in, with the turn that takes a
/// tangent to its normal: a tangent with coordinates `(c, s)` along `e1`
/// and `e2` has the unit normal `turn * (-s e1 + c e2)`.
#[derive(Clone, Copy)]
struct Normals<const N: usize> {
    e1: P<N>,
    e2: P<N>,
    turn: f64,
}

/// An offset by `distance` along the normals of `normals`.
#[derive(Clone, Copy)]
struct Offset<const N: usize> {
    distance: f64,
    normals: Normals<N>,
}

/// A hull of one piece of a span.
enum Piece<const N: usize> {
    /// A polynomial or rational Bezier net, in homogeneous form (`w * p`,
    /// `w`), whose hull holds the piece and which halves to tighten.
    Net(WeightedNet<N>, u32),
    /// The offset of a Bezier net, polynomial or (with `true`) rational.
    OffsetNet(WeightedNet<N>, bool, Offset<N>, u32),
    /// A piece of a curve over a parameter range, its hull given by the
    /// span's arc function, halved to tighten.
    Arc(f64, f64, u32),
    /// Every point of the piece within this distance of the chord's point
    /// at the same share of the span.
    Radius(f64),
}

/// The hull of a curve's piece over a parameter range, `None` where the
/// piece is too long to have one.
type ArcHull<'c, const N: usize> = Box<dyn Fn(f64, f64) -> Option<Vec<P<N>>> + 'c>;

/// A span's pieces, with the hull function its [`Piece::Arc`]s read.
struct Pieces<'c, const N: usize> {
    pieces: Vec<Piece<N>>,
    arc: Option<ArcHull<'c, N>>,
}

impl<const N: usize> Pieces<'_, N> {
    /// The pieces of a span the chord holds exactly.
    fn none() -> Self {
        Self {
            pieces: Vec::new(),
            arc: None,
        }
    }

    fn of(pieces: Vec<Piece<N>>) -> Self {
        Self { pieces, arc: None }
    }
}

/// What the chord is measured in: the span's two ends, with each axis
/// scaled before distances are read.
#[derive(Clone, Copy)]
struct Chord<const N: usize> {
    a: P<N>,
    b: P<N>,
    scale: P<N>,
}

impl<const N: usize> Chord<N> {
    fn scaled(&self, p: P<N>) -> P<N> {
        core::array::from_fn(|i| p[i] * self.scale[i])
    }

    /// The scaled distance from `p` to the chord, read on the points
    /// divided by their largest coordinate so that no square leaves the
    /// range of a float.
    fn distance(&self, p: P<N>) -> f64 {
        let (a, b, p) = (self.scaled(self.a), self.scaled(self.b), self.scaled(p));
        let reach = a
            .iter()
            .chain(&b)
            .chain(&p)
            .fold(0.0_f64, |m, x| m.max(x.abs()));
        if !(reach > 0.0 && reach.is_finite()) {
            return if reach == 0.0 { 0.0 } else { f64::NAN };
        }
        let unit = |q: P<N>| -> P<N> { core::array::from_fn(|i| q[i] / reach) };
        let (a, b, p) = (unit(a), unit(b), unit(p));
        let d: P<N> = core::array::from_fn(|i| b[i] - a[i]);
        let ap: P<N> = core::array::from_fn(|i| p[i] - a[i]);
        let dd: f64 = d.iter().map(|x| x * x).sum();
        let w = if dd > 0.0 {
            (d.iter().zip(&ap).map(|(x, y)| x * y).sum::<f64>() / dd).clamp(0.0, 1.0)
        } else {
            0.0
        };
        ap.iter()
            .zip(&d)
            .map(|(x, y)| (x - w * y).powi(2))
            .sum::<f64>()
            .sqrt()
            * reach
    }

    /// Rounding in a distance read at points about as far out as `p`.
    fn rounding(&self, p: P<N>) -> f64 {
        let reach = (0..N)
            .map(|i| (p[i].abs() + self.a[i].abs() + self.b[i].abs()) * self.scale[i].abs())
            .fold(0.0_f64, f64::max);
        64.0 * f64::EPSILON * reach
    }
}

/// The scales a piece's distances are read in, from the points of its hull
/// and its chord, `None` where none can be bounded there.
type ScaleOf<'s, const N: usize> = &'s dyn Fn(&[P<N>]) -> Option<P<N>>;

/// The corners of the box of half-width `r` about `a` and about `b`.
fn boxed_ends<const N: usize>(a: P<N>, b: P<N>, r: f64) -> Vec<P<N>> {
    let mut out = Vec::with_capacity(2 << N);
    for end in [a, b] {
        for corner in 0..1usize << N {
            out.push(core::array::from_fn(|i| {
                if corner >> i & 1 == 1 {
                    end[i] + r
                } else {
                    end[i] - r
                }
            }));
        }
    }
    out
}

/// What one leaf piece with hull `points` says against the chord: `None`
/// where its scales cannot be bounded.
fn leaf<const N: usize>(
    points: &[P<N>],
    (a, b): (P<N>, P<N>),
    scale: ScaleOf<'_, N>,
    target: f64,
) -> Option<bool> {
    let mut reach = Vec::with_capacity(points.len() + 2);
    reach.extend_from_slice(points);
    reach.push(a);
    reach.push(b);
    let chord = Chord {
        a,
        b,
        scale: scale(&reach)?,
    };
    Some(points.iter().all(|&p| within(chord, p, target)))
}

/// Whether every point of `pieces` stands within `target` of the chord
/// from `a` to `b`, each piece's distances read in the scales `scale`
/// gives over the box of its hull and the chord.
fn judge<const N: usize>(
    pieces: Pieces<'_, N>,
    ends: (P<N>, P<N>),
    scale: ScaleOf<'_, N>,
    target: f64,
) -> Verdict {
    let Pieces { pieces, arc } = pieces;
    let mut pending = pieces;
    while let Some(piece) = pending.pop() {
        // Each arm gives the piece's hull, or `None` where it has none at
        // this size, and how to halve it.
        let (hull, halves): (Option<Vec<P<N>>>, Option<(Piece<N>, Piece<N>)>) = match piece {
            Piece::Radius(r) => {
                let corners = boxed_ends(ends.0, ends.1, r);
                let mut box_points = corners;
                box_points.push(ends.0);
                box_points.push(ends.1);
                let Some(s) = scale(&box_points) else {
                    return Verdict::Unknown;
                };
                let largest = s.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
                if !(r.is_finite() && r * largest <= target) {
                    return Verdict::Beyond;
                }
                continue;
            }
            Piece::Net(net, halvings) => {
                let Some(points) = dehomogenized(&net) else {
                    return Verdict::Unknown;
                };
                let halves = (halvings > 0).then(|| {
                    let (l, r) = halve_weighted(&net);
                    (Piece::Net(l, halvings - 1), Piece::Net(r, halvings - 1))
                });
                (Some(points), halves)
            }
            Piece::OffsetNet(net, rational, offset, halvings) => {
                let Some(points) = dehomogenized(&net) else {
                    return Verdict::Unknown;
                };
                let hull = offset_hull(&points, &net_tangents(&points, rational), offset);
                let halves = (halvings > 0).then(|| {
                    let (l, r) = halve_weighted(&net);
                    (
                        Piece::OffsetNet(l, rational, offset, halvings - 1),
                        Piece::OffsetNet(r, rational, offset, halvings - 1),
                    )
                });
                (hull, halves)
            }
            Piece::Arc(s, e, halvings) => {
                let Some(arc) = arc.as_ref() else {
                    return Verdict::Unknown;
                };
                let m = f64::midpoint(s, e);
                let halves = (halvings > 0 && m > s.min(e) && m < s.max(e)).then(|| {
                    (
                        Piece::Arc(s, m, halvings - 1),
                        Piece::Arc(m, e, halvings - 1),
                    )
                });
                (arc(s, e), halves)
            }
        };
        match hull.map(|points| leaf(&points, ends, scale, target)) {
            Some(Some(true)) => {}
            Some(Some(false)) => match halves {
                Some((l, r)) => {
                    pending.push(l);
                    pending.push(r);
                }
                None => return Verdict::Beyond,
            },
            // No hull, or no scales over it: a smaller piece may have one.
            Some(None) | None => match halves {
                Some((l, r)) => {
                    pending.push(l);
                    pending.push(r);
                }
                None => return Verdict::Unknown,
            },
        }
    }
    Verdict::Within
}

/// Points whose hull holds every piece, the chord running from `a` to `b`;
/// `None` where a piece has no hull at the finest halving.
fn hull_points<const N: usize>(pieces: Pieces<'_, N>, (a, b): (P<N>, P<N>)) -> Option<Vec<P<N>>> {
    let Pieces { pieces, arc } = pieces;
    let mut out = vec![a, b];
    let mut pending = pieces;
    while let Some(piece) = pending.pop() {
        match piece {
            Piece::Radius(r) => {
                if !r.is_finite() {
                    return None;
                }
                out.extend(boxed_ends(a, b, r));
            }
            Piece::Net(net, _) => out.extend(dehomogenized(&net)?),
            Piece::OffsetNet(net, rational, offset, halvings) => {
                let points = dehomogenized(&net)?;
                if let Some(hull) = offset_hull(&points, &net_tangents(&points, rational), offset) {
                    out.extend(hull);
                } else if halvings > 0 {
                    let (l, r) = halve_weighted(&net);
                    pending.push(Piece::OffsetNet(l, rational, offset, halvings - 1));
                    pending.push(Piece::OffsetNet(r, rational, offset, halvings - 1));
                } else {
                    return None;
                }
            }
            Piece::Arc(s, e, halvings) => {
                if let Some(hull) = arc.as_ref()?(s, e) {
                    out.extend(hull);
                } else {
                    let m = f64::midpoint(s, e);
                    if halvings == 0 || !(m > s.min(e) && m < s.max(e)) {
                        return None;
                    }
                    pending.push(Piece::Arc(s, m, halvings - 1));
                    pending.push(Piece::Arc(m, e, halvings - 1));
                }
            }
        }
    }
    Some(out)
}

fn within<const N: usize>(chord: Chord<N>, p: P<N>, target: f64) -> bool {
    let d = chord.distance(p);
    d.is_finite() && d + chord.rounding(p) <= target
}

/// A Bezier net's poles with their weights.
type WeightedNet<const N: usize> = Vec<(P<N>, f64)>;

/// A net's control points, `None` where a weight is not positive.
fn dehomogenized<const N: usize>(net: &[(P<N>, f64)]) -> Option<Vec<P<N>>> {
    net.iter()
        .map(|&(q, w)| (w > 0.0).then(|| core::array::from_fn(|i| q[i] / w)))
        .collect()
}

/// Vectors whose cone holds every tangent of a Bezier piece with control
/// points `points`.
///
/// A polynomial piece's derivative is a positive combination of its
/// consecutive differences. A rational one's, with positive weights, is
/// `sum_{i<j} w_i w_j B_i B_j (j - i) (1/t + 1/(1 - t)) / w^2 (P_j - P_i)`:
/// with `D_ji = B_j' B_i - B_i' B_j`, the quotient rule gives
/// `C' w^2 = sum_{i<j} w_i w_j D_ji (P_j - P_i)`, and
/// `D_ji = B_i B_j (B_j'/B_j - B_i'/B_i) = B_i B_j (j - i) (1/t + 1/(1 - t))`,
/// never negative for `j > i`. So every later point less an earlier one.
fn net_tangents<const N: usize>(points: &[P<N>], rational: bool) -> Vec<P<N>> {
    let difference =
        |i: usize, j: usize| -> P<N> { core::array::from_fn(|c| points[j][c] - points[i][c]) };
    if rational {
        let mut out = Vec::with_capacity(points.len() * points.len() / 2);
        for i in 0..points.len() {
            for j in i + 1..points.len() {
                out.push(difference(i, j));
            }
        }
        out
    } else {
        (1..points.len()).map(|j| difference(j - 1, j)).collect()
    }
}

/// A Bezier net halved at its middle by de Casteljau, in homogeneous form.
fn halve_weighted<const N: usize>(net: &[(P<N>, f64)]) -> (WeightedNet<N>, WeightedNet<N>) {
    let mut row = net.to_vec();
    let mut left = Vec::with_capacity(net.len());
    let mut right = Vec::with_capacity(net.len());
    left.push(row[0]);
    right.push(row[row.len() - 1]);
    for level in 1..net.len() {
        for j in 0..net.len() - level {
            let (p, q) = (row[j], row[j + 1]);
            row[j] = (
                core::array::from_fn(|i| 0.5 * (p.0[i] + q.0[i])),
                0.5 * (p.1 + q.1),
            );
        }
        left.push(row[0]);
        right.push(row[net.len() - 1 - level]);
    }
    right.reverse();
    (left, right)
}

/// The hull of a piece whose basis lies in the hull of `base` and whose
/// tangents lie in the cone of `tangents`, moved `offset.distance` along
/// its unit normals; `None` where the tangents' cone, seen in the normals'
/// plane, is half a turn or more wide (or empty) and no normal can be
/// bounded.
///
/// The offset point is `p + d n` with `p` in the basis's hull and `n` a
/// unit vector of the arc the cone's normals sweep, so it lies in the hull
/// of `base` plus `d` times the hull of that arc: the arc's two ends and the
/// meeting of their tangents, `1 / cos(w / 2)` out along its middle for an
/// arc of angle `w`.
fn offset_hull<const N: usize>(
    base: &[P<N>],
    tangents: &[P<N>],
    offset: Offset<N>,
) -> Option<Vec<P<N>>> {
    let Normals { e1, e2, turn } = offset.normals;
    let dot = |x: &P<N>, y: &P<N>| x.iter().zip(y).map(|(p, q)| p * q).sum::<f64>();
    let flat: Vec<(f64, f64)> = tangents
        .iter()
        .map(|t| (dot(t, &e1), dot(t, &e2)))
        .filter(|&(x, y)| x != 0.0 || y != 0.0)
        .collect();
    let (gx, gy) = flat.iter().fold((0.0, 0.0), |(x, y), (dx, dy)| {
        let l = dx.hypot(*dy);
        (x + dx / l, y + dy / l)
    });
    let g = gx.hypot(gy);
    if g.is_nan() || g <= 0.0 {
        return None;
    }
    let (gx, gy) = (gx / g, gy / g);
    // Each tangent's angle from `g`; the tangent's direction lies in the
    // cone they span, a zero vector adding nothing to it.
    let mut low = f64::INFINITY;
    let mut high = f64::NEG_INFINITY;
    for &(dx, dy) in &flat {
        let angle = (gx * dy - gy * dx).atan2(gx * dx + gy * dy);
        low = low.min(angle);
        high = high.max(angle);
    }
    let width = high - low;
    if !(width.is_finite() && low > -1.4 && high < 1.4 && width < 2.6) {
        return None;
    }
    let heading = gy.atan2(gx);
    let normal = |angle: f64, stretch: f64| -> P<N> {
        let (s, c) = (heading + angle).sin_cos();
        core::array::from_fn(|i| turn * stretch * (-s * e1[i] + c * e2[i]))
    };
    let mid = 0.5 * (low + high);
    let normals = [
        normal(low, 1.0),
        normal(high, 1.0),
        normal(mid, 1.0 / (0.5 * width).cos()),
    ];
    let d = offset.distance;
    let mut points = Vec::with_capacity(base.len() * 3);
    for p in base {
        for n in &normals {
            points.push(core::array::from_fn(|i| d.mul_add(n[i], p[i])));
        }
    }
    Some(points)
}

/// How far past its domain a curve's evaluation takes a parameter, and
/// clamps it: the parametric confusion, or the rounding of the domain's
/// ends where they stand far from zero.
fn evaluation_slack((lo, hi): (f64, f64), tol: Tolerances) -> f64 {
    tol.parametric()
        .max(lo.abs().max(hi.abs()) * 4.0 * f64::EPSILON)
}

/// `(a, b)` clamped into `domain` as a curve's evaluation clamps each
/// parameter, `None` where either leaves it by more than that slack.
fn clamped_range((a, b): (f64, f64), domain: (f64, f64), tol: Tolerances) -> Option<(f64, f64)> {
    let slack = evaluation_slack(domain, tol);
    let (lo, hi) = domain;
    let fits = |t: f64| t >= lo - slack && t <= hi + slack;
    (fits(a) && fits(b)).then(|| (a.clamp(lo, hi), b.clamp(lo, hi)))
}

/// The most periods a range along a periodic curve is carried through.
const MOST_TURNS: f64 = 64.0;

/// `(a, b)` along a periodic curve, as its evaluation wraps each
/// parameter into `domain`: the pieces of the range within each period,
/// each carried into the domain by whole periods. The range itself where
/// it stays within the domain by the evaluation's slack; `None` where it
/// is not finite or crosses more than [`MOST_TURNS`] periods.
fn periodic_windows(
    (a, b): (f64, f64),
    (lo, hi): (f64, f64),
    tol: Tolerances,
) -> Option<Vec<(f64, f64)>> {
    let period = hi - lo;
    if !(a.is_finite() && b.is_finite() && a <= b && period > 0.0 && period.is_finite()) {
        return None;
    }
    if let Some(inside) = clamped_range((a, b), (lo, hi), tol) {
        return Some(vec![inside]);
    }
    let first = ((a - lo) / period).floor();
    let last = ((b - lo) / period).ceil();
    if (last - first).is_nan() || last - first > MOST_TURNS {
        return None;
    }
    let mut out = Vec::new();
    let mut k = first;
    while k < last {
        let start = k.mul_add(period, lo);
        let (s, e) = (a.max(start), b.min(start + period));
        if e > s {
            let shift = k * period;
            out.push(((s - shift).clamp(lo, hi), (e - shift).clamp(lo, hi)));
        }
        k += 1.0;
    }
    Some(out)
}

/// A range along a trim, increasing, carried onto its basis: clamped to
/// the trim's domain as its evaluation clamps, and mirrored where it runs
/// backwards along the basis.
fn trim_range(
    range: (f64, f64),
    (d0, d1): (f64, f64),
    reversed: bool,
    tol: Tolerances,
) -> Option<(f64, f64)> {
    let (a, b) = clamped_range(range, (d0, d1), tol)?;
    Some(if reversed {
        (d0 + d1 - b, d0 + d1 - a)
    } else {
        (a, b)
    })
}

/// The Bezier nets of a spline over `(a, b)`, one per knot span it
/// crosses, in homogeneous form, `pole(i)` its `i`-th of `poles` control
/// points; `None` where the range leaves the knots' domain by more than
/// the evaluation clamps.
fn spline_nets<const N: usize>(
    knots: &ogeom_math::KnotVector,
    poles: usize,
    pole: impl Fn(usize) -> (P<N>, f64),
    range: (f64, f64),
    tol: Tolerances,
) -> Option<Vec<WeightedNet<N>>> {
    let p = knots.degree();
    let t = knots.knots();
    if range.0.is_nan() || range.1.is_nan() || range.0 > range.1 || poles + p + 1 != t.len() {
        return None;
    }
    let (a, b) = clamped_range(range, knots.domain(), tol)?;
    let mut breaks = vec![a];
    breaks.extend(knots_within(t, (a, b)));
    breaks.push(b);
    let mut nets = Vec::with_capacity(breaks.len() - 1);
    for pair in breaks.windows(2) {
        let (s, e) = (pair[0], pair[1]);
        if e.is_nan() || s.is_nan() || e <= s {
            continue;
        }
        let span = knots.span_unchecked(f64::midpoint(s, e));
        if span < p || span + 1 >= t.len() || span >= poles {
            return None;
        }
        let net: WeightedNet<N> = (0..=p)
            .map(|j| blossom(t, &pole, p, span, s, e, j))
            .collect();
        nets.push(net);
    }
    Some(nets)
}

/// The distinct knots of the sorted `t` strictly inside `(a, b)`.
fn knots_within(t: &[f64], (a, b): (f64, f64)) -> impl Iterator<Item = f64> + '_ {
    let from = t.partition_point(|&k| k <= a);
    let to = t.partition_point(|&k| k < b);
    let inside = t.get(from..to.max(from)).unwrap_or(&[]);
    inside
        .iter()
        .enumerate()
        .filter(move |&(i, k)| i == 0 || inside[i - 1] != *k)
        .map(|(_, &k)| k)
}

/// The spline's blossom at `s` taken `p - j` times and `e` taken `j`
/// times, over the knot span `span`: the `j`-th control point of the
/// Bezier piece from `s` to `e`.
fn blossom<const N: usize>(
    t: &[f64],
    pole: &impl Fn(usize) -> (P<N>, f64),
    p: usize,
    span: usize,
    s: f64,
    e: f64,
    j: usize,
) -> (P<N>, f64) {
    const ON_STACK: usize = 16;
    let mut stack = [([0.0; N], 0.0); ON_STACK];
    let mut heap = Vec::new();
    let row: &mut [(P<N>, f64)] = if p < ON_STACK {
        &mut stack[..=p]
    } else {
        heap.resize(p + 1, ([0.0; N], 0.0));
        &mut heap
    };
    for (k, slot) in row.iter_mut().enumerate() {
        *slot = pole(span - p + k);
    }
    for r in 1..=p {
        let u = if r <= p - j { s } else { e };
        for k in (r..=p).rev() {
            let i = span - p + k;
            let denom = t[i + p + 1 - r] - t[i];
            let alpha = if denom > 0.0 { (u - t[i]) / denom } else { 0.0 };
            let (lo, hi) = (row[k - 1], row[k]);
            row[k] = (
                core::array::from_fn(|c| (1.0 - alpha) * lo.0[c] + alpha * hi.0[c]),
                (1.0 - alpha) * lo.1 + alpha * hi.1,
            );
        }
    }
    row[p]
}

/// The trapezoid holding a conic arc from `start` to `end` whose
/// parametric middle is `middle`, the tangent there parallel to the chord,
/// and whose end tangents meet at `apex`.
fn trapezoid<const N: usize>(start: P<N>, end: P<N>, middle: P<N>, apex: P<N>) -> Vec<P<N>> {
    let height = |p: P<N>| {
        // Distance to the whole line, not the segment.
        let d: P<N> = core::array::from_fn(|i| end[i] - start[i]);
        let ap: P<N> = core::array::from_fn(|i| p[i] - start[i]);
        let dd: f64 = d.iter().map(|x| x * x).sum();
        let w = if dd > 0.0 {
            d.iter().zip(&ap).map(|(x, y)| x * y).sum::<f64>() / dd
        } else {
            0.0
        };
        ap.iter()
            .zip(&d)
            .map(|(x, y)| (x - w * y).powi(2))
            .sum::<f64>()
            .sqrt()
    };
    let (h, top) = (height(middle), height(apex));
    let share = if top > 0.0 { (h / top).min(1.0) } else { 1.0 };
    let toward =
        |from: P<N>| -> P<N> { core::array::from_fn(|i| from[i] + (apex[i] - from[i]) * share) };
    vec![start, end, toward(start), toward(end), middle]
}

/// Which family a conic about a centre is in, for where its end tangents
/// meet: on the ray from the centre through the arc's middle, `1 / cos` of
/// the half-turn out for an ellipse (a circle's affine image) and
/// `1 / cosh` for a hyperbola.
#[derive(Clone, Copy)]
enum Conic {
    Elliptic,
    Hyperbolic,
}

/// The trapezoid of a conic arc over `(s, e)`, evaluated by `at`, about
/// `centre`; `None` where it does not evaluate or turns half a turn.
fn conic_hull<const N: usize>(
    at: &dyn Fn(f64) -> Option<P<N>>,
    centre: P<N>,
    family: Conic,
    (s, e): (f64, f64),
) -> Option<Vec<P<N>>> {
    let half = 0.5 * (e - s).abs();
    let factor = match family {
        Conic::Elliptic if half < core::f64::consts::FRAC_PI_2 => 1.0 / half.cos(),
        Conic::Elliptic => return None,
        Conic::Hyperbolic => 1.0 / half.cosh(),
    };
    let (start, end, middle) = (at(s)?, at(e)?, at(f64::midpoint(s, e))?);
    Some(trapezoid(
        start,
        end,
        middle,
        scale_about(centre, middle, factor),
    ))
}

/// The pieces of a conic over `(a, b)`, cut so none turns more than
/// [`MAX_TURN`], each halved up to `halvings` times by `arc`.
fn conic_arcs<'c, const N: usize>(
    (a, b): (f64, f64),
    arc: ArcHull<'c, N>,
    halvings: u32,
) -> Option<Pieces<'c, N>> {
    let turn = (b - a).abs();
    if !turn.is_finite() {
        return None;
    }
    #[allow(
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        clippy::cast_precision_loss,
        reason = "a small positive count"
    )]
    let count = ((turn / MAX_TURN).ceil() as usize).max(1);
    if count > MAX_ARCS {
        return None;
    }
    #[allow(clippy::cast_precision_loss, reason = "a small count")]
    let pieces = (0..count)
        .map(|i| {
            Piece::Arc(
                a + (b - a) * (i as f64 / count as f64),
                a + (b - a) * ((i + 1) as f64 / count as f64),
                halvings,
            )
        })
        .collect();
    Some(Pieces {
        pieces,
        arc: Some(arc),
    })
}

fn p2(p: Point2) -> P<2> {
    [p.x, p.y]
}

fn p3(p: Point) -> P<3> {
    [p.x, p.y, p.z]
}

/// The plane's own normals: the left normal of a tangent.
const PLANE_NORMALS: Normals<2> = Normals {
    e1: [1.0, 0.0],
    e2: [0.0, 1.0],
    turn: 1.0,
};

/// The pieces of a planar curve over `(a, b)`.
fn planar_pieces(
    curve: &PlanarCurve,
    (a, b): (f64, f64),
    tol: Tolerances,
) -> Option<Pieces<'_, 2>> {
    match curve {
        PlanarCurve::Line(_) => Some(Pieces::none()),
        PlanarCurve::Circle(c) => {
            let centre = p2(c.circle().centre());
            let at = move |t: f64| curve.point_at(t, tol).ok().map(p2);
            conic_arcs(
                (a, b),
                Box::new(move |s, e| conic_hull(&at, centre, Conic::Elliptic, (s, e))),
                NET_HALVINGS,
            )
        }
        PlanarCurve::Ellipse(c) => {
            let centre = p2(c.ellipse().centre());
            let at = move |t: f64| curve.point_at(t, tol).ok().map(p2);
            conic_arcs(
                (a, b),
                Box::new(move |s, e| conic_hull(&at, centre, Conic::Elliptic, (s, e))),
                NET_HALVINGS,
            )
        }
        PlanarCurve::Hyperbola(c) => {
            let centre = p2(c.hyperbola().centre());
            let at = move |t: f64| curve.point_at(t, tol).ok().map(p2);
            conic_arcs(
                (a, b),
                Box::new(move |s, e| conic_hull(&at, centre, Conic::Hyperbolic, (s, e))),
                NET_HALVINGS,
            )
        }
        PlanarCurve::Trig(c) => Some(Pieces::of(vec![Piece::Radius(
            (b - a).powi(2) / 8.0 * trig_curvature(c),
        )])),
        PlanarCurve::BSpline(s) => {
            let poles = s.control_points();
            let pole = |i: usize| {
                let w: &Weighted<Point2> = &poles[i];
                (p2(w.scaled), w.weight)
            };
            let nets = spline_nets(s.knots(), poles.len(), pole, (a, b), tol)?;
            Some(Pieces::of(
                nets.into_iter()
                    .map(|net| Piece::Net(net, NET_HALVINGS))
                    .collect(),
            ))
        }
        PlanarCurve::Trimmed(t) => {
            let range = trim_range((a, b), t.domain(), t.is_reversed(), tol)?;
            planar_pieces(t.basis(), range, tol)
        }
        PlanarCurve::Offset(o) => planar_offset_pieces(curve, o.basis(), o.distance(), (a, b), tol),
    }
}

/// A bound on the length of a trig trace's second derivative,
/// `-a cos t - b sin t`: at most `sqrt(|a|^2 + |b|^2)` by Cauchy-Schwarz.
fn trig_curvature(c: &crate::Trig2d) -> f64 {
    let (ca, cb) = (c.cosine(), c.sine());
    (ca.x * ca.x + ca.y * ca.y + cb.x * cb.x + cb.y * cb.y).sqrt()
}

/// The pieces of `outer`, the offset by `distance` of `basis`, over
/// `(a, b)`.
fn planar_offset_pieces<'c>(
    outer: &'c PlanarCurve,
    basis: &'c PlanarCurve,
    distance: f64,
    (a, b): (f64, f64),
    tol: Tolerances,
) -> Option<Pieces<'c, 2>> {
    // Down through the trims to the curve they cut, the range mapped onto
    // it; a reversed trim's left normal is its basis's right one.
    let (mut inner, mut range, mut sign) = (basis, (a, b), 1.0);
    while let PlanarCurve::Trimmed(t) = inner {
        range = trim_range(range, t.domain(), t.is_reversed(), tol)?;
        if t.is_reversed() {
            sign = -sign;
        }
        inner = t.basis();
    }
    let offset = Offset {
        distance: sign * distance,
        normals: PLANE_NORMALS,
    };
    let at = move |t: f64| inner.point_at(t, tol).ok().map(p2);
    let tangent = move |t: f64| inner.d1_at(t, tol).ok().map(|v| [v.x, v.y]);
    let offset_arc = move |centre: P<2>, family: Conic| -> ArcHull<'c, 2> {
        Box::new(move |s, e| {
            let base = conic_hull(&at, centre, family, (s, e))?;
            offset_hull(&base, &[tangent(s)?, tangent(e)?], offset)
        })
    };
    match inner {
        PlanarCurve::Line(_) => Some(Pieces::none()),
        // A circle's offset is an arc of a circle about the same centre,
        // at the offset's own parameters.
        PlanarCurve::Circle(c) => {
            let centre = p2(c.circle().centre());
            let at = move |t: f64| outer.point_at(t, tol).ok().map(p2);
            conic_arcs(
                (a, b),
                Box::new(move |s, e| conic_hull(&at, centre, Conic::Elliptic, (s, e))),
                NET_HALVINGS,
            )
        }
        PlanarCurve::Ellipse(c) => conic_arcs(
            range,
            offset_arc(p2(c.ellipse().centre()), Conic::Elliptic),
            OFFSET_HALVINGS,
        ),
        PlanarCurve::Hyperbola(c) => conic_arcs(
            range,
            offset_arc(p2(c.hyperbola().centre()), Conic::Hyperbolic),
            OFFSET_HALVINGS,
        ),
        PlanarCurve::Trig(c) => {
            trig_offset_pieces(c, clamped_range(range, c.domain(), tol)?, offset)
        }
        PlanarCurve::BSpline(s) => {
            let poles = s.control_points();
            let pole = |i: usize| (p2(poles[i].scaled), poles[i].weight);
            let nets = spline_nets(s.knots(), poles.len(), pole, range, tol)?;
            let rational = s.is_rational();
            Some(Pieces::of(
                nets.into_iter()
                    .map(|net| Piece::OffsetNet(net, rational, offset, OFFSET_HALVINGS))
                    .collect(),
            ))
        }
        // An offset of an offset does not evaluate: its normal needs its
        // basis's second derivative, which an offset does not give.
        PlanarCurve::Trimmed(_) | PlanarCurve::Offset(_) => None,
    }
}

/// The pieces of the offset of a trig trace `p(t) = c + d t + a cos t +
/// b sin t` over `range`.
///
/// Over a piece `(s, e)` the trace stands within `(e - s)^2 / 8 * M` of
/// its chord's point at the same share (the box of that reach about the
/// chord's ends holds it), and its tangent `d - a sin t + b cos t` runs
/// along an arc of the ellipse `-a sin t + b cos t` moved by `d`, held by
/// that arc's trapezoid while the piece is under half a turn.
fn trig_offset_pieces(
    c: &crate::Trig2d,
    range: (f64, f64),
    offset: Offset<2>,
) -> Option<Pieces<'_, 2>> {
    let (d0, d1) = c.domain();
    let (range, offset) = if c.is_reversed() {
        (
            (d0 + d1 - range.1, d0 + d1 - range.0),
            Offset {
                distance: -offset.distance,
                ..offset
            },
        )
    } else {
        (range, offset)
    };
    let (k, lin, ca, cb) = (c.constant(), c.linear(), c.cosine(), c.sine());
    let raw = move |t: f64| -> P<2> {
        let (s, co) = t.sin_cos();
        [
            k.x + lin.x * t + ca.x * co + cb.x * s,
            k.y + lin.y * t + ca.y * co + cb.y * s,
        ]
    };
    let turning = move |t: f64| -> Option<P<2>> {
        let (s, co) = t.sin_cos();
        Some([-ca.x * s + cb.x * co, -ca.y * s + cb.y * co])
    };
    let m = trig_curvature(c);
    conic_arcs(
        range,
        Box::new(move |s, e| {
            let r = (e - s).powi(2) / 8.0 * m;
            if !r.is_finite() {
                return None;
            }
            let base = boxed_ends(raw(s), raw(e), r);
            let arc = conic_hull(&turning, [0.0, 0.0], Conic::Elliptic, (s, e))?;
            let tangents: Vec<P<2>> = arc
                .into_iter()
                .map(|q| [q[0] + lin.x, q[1] + lin.y])
                .collect();
            offset_hull(&base, &tangents, offset)
        }),
        OFFSET_HALVINGS,
    )
}

/// `p` moved away from `centre` by `factor`.
fn scale_about<const N: usize>(centre: P<N>, p: P<N>, factor: f64) -> P<N> {
    core::array::from_fn(|i| centre[i] + (p[i] - centre[i]) * factor)
}

/// The pieces of a curve in space over `(a, b)`.
fn space_pieces(curve: &Curve, (a, b): (f64, f64), tol: Tolerances) -> Option<Pieces<'_, 3>> {
    let at = move |t: f64| curve.point_at(t, tol).ok().map(p3);
    match curve {
        Curve::Line(_) => Some(Pieces::none()),
        Curve::Circle(c) => {
            let centre = p3(c.circle().centre());
            conic_arcs(
                (a, b),
                Box::new(move |s, e| conic_hull(&at, centre, Conic::Elliptic, (s, e))),
                NET_HALVINGS,
            )
        }
        Curve::Ellipse(c) => {
            let centre = p3(c.ellipse().centre());
            conic_arcs(
                (a, b),
                Box::new(move |s, e| conic_hull(&at, centre, Conic::Elliptic, (s, e))),
                NET_HALVINGS,
            )
        }
        Curve::Hyperbola(c) => {
            let centre = p3(c.hyperbola().centre());
            conic_arcs(
                (a, b),
                Box::new(move |s, e| conic_hull(&at, centre, Conic::Hyperbolic, (s, e))),
                NET_HALVINGS,
            )
        }
        Curve::Parabola(_) => Some(Pieces::of(vec![Piece::Net(
            parabola_net(curve, (a, b), tol)?,
            NET_HALVINGS,
        )])),
        Curve::Helix(h) => {
            let (d0, d1) = h.domain();
            let (s, e) = if h.is_reversed() {
                (d0 + d1 - b, d0 + d1 - a)
            } else {
                (a, b)
            };
            let slope = h.taper() / core::f64::consts::TAU;
            let r = slope
                .mul_add(s, h.radius())
                .abs()
                .max(slope.mul_add(e, h.radius()).abs());
            Some(Pieces::of(vec![Piece::Radius(
                (b - a).powi(2) / 8.0 * 2.0f64.mul_add(slope.abs(), r),
            )]))
        }
        Curve::BSpline(s) => {
            let poles = s.control_points();
            let pole = |i: usize| {
                let w: &Weighted<Point> = &poles[i];
                (p3(w.scaled), w.weight)
            };
            // A periodic spline evaluates past its knots a period over:
            // the range's share of each period is read in the domain.
            let windows = if s.is_periodic() {
                periodic_windows((a, b), s.knots().domain(), tol)?
            } else {
                vec![(a, b)]
            };
            let mut nets = Vec::new();
            for window in windows {
                nets.extend(spline_nets(s.knots(), poles.len(), pole, window, tol)?);
            }
            Some(Pieces::of(
                nets.into_iter()
                    .map(|net| Piece::Net(net, NET_HALVINGS))
                    .collect(),
            ))
        }
        Curve::Trimmed(t) => {
            let range = trim_range((a, b), t.domain(), t.is_reversed(), tol)?;
            space_pieces(t.basis(), range, tol)
        }
        Curve::Offset(o) => space_offset_pieces(o, (a, b), tol),
        Curve::OnSurface(_) => None,
    }
}

/// A parabola over `(a, b)` as its quadratic Bezier net: its middle control
/// point is where the end tangents meet.
fn parabola_net(curve: &Curve, (a, b): (f64, f64), tol: Tolerances) -> Option<WeightedNet<3>> {
    let start = curve.point_at(a, tol).ok()?;
    let end = curve.point_at(b, tol).ok()?;
    let d = curve.d1_at(a, tol).ok()?;
    let middle = start + d * (0.5 * (b - a));
    Some(vec![(p3(start), 1.0), (p3(middle), 1.0), (p3(end), 1.0)])
}

/// The pieces of an offset curve in space over `(a, b)`.
///
/// Its point at `t` is the basis's moved `d` along the unit vector of
/// `c'(t) x V`, `V` its reference. In a frame `e1`, `e2` of the plane
/// across `V` with `e1 x e2 = V`, a tangent with coordinates `(x, y)` there
/// gives `c' x V = y e1 - x e2`, the plane's left normal turned over: only
/// the tangent's part across `V` counts, and the cone of those parts is the
/// cone of the tangents' cone seen there.
fn space_offset_pieces(
    offset: &crate::OffsetCurve,
    (a, b): (f64, f64),
    tol: Tolerances,
) -> Option<Pieces<'_, 3>> {
    let (mut inner, mut range, mut sign) = (offset.basis(), (a, b), 1.0);
    while let Curve::Trimmed(t) = inner {
        range = trim_range(range, t.domain(), t.is_reversed(), tol)?;
        if t.is_reversed() {
            sign = -sign;
        }
        inner = t.basis();
    }
    let reference = offset.reference();
    let e1 = reference.any_perpendicular();
    let e2 = reference.cross_with(e1.vector());
    let offset = Offset {
        distance: sign * offset.distance(),
        normals: Normals {
            e1: [e1.vector().x, e1.vector().y, e1.vector().z],
            e2: [e2.x, e2.y, e2.z],
            turn: -1.0,
        },
    };
    let at = move |t: f64| inner.point_at(t, tol).ok().map(p3);
    let tangent = move |t: f64| inner.d1_at(t, tol).ok().map(|v| [v.x, v.y, v.z]);
    let offset_arc = move |centre: P<3>, family: Conic| -> ArcHull<'_, 3> {
        Box::new(move |s, e| {
            let base = conic_hull(&at, centre, family, (s, e))?;
            offset_hull(&base, &[tangent(s)?, tangent(e)?], offset)
        })
    };
    match inner {
        Curve::Line(_) => Some(Pieces::none()),
        Curve::Circle(c) => conic_arcs(
            range,
            offset_arc(p3(c.circle().centre()), Conic::Elliptic),
            OFFSET_HALVINGS,
        ),
        Curve::Ellipse(c) => conic_arcs(
            range,
            offset_arc(p3(c.ellipse().centre()), Conic::Elliptic),
            OFFSET_HALVINGS,
        ),
        Curve::Hyperbola(c) => conic_arcs(
            range,
            offset_arc(p3(c.hyperbola().centre()), Conic::Hyperbolic),
            OFFSET_HALVINGS,
        ),
        Curve::Parabola(_) => Some(Pieces::of(vec![Piece::OffsetNet(
            parabola_net(inner, range, tol)?,
            false,
            offset,
            OFFSET_HALVINGS,
        )])),
        Curve::BSpline(s) => {
            let poles = s.control_points();
            let pole = |i: usize| (p3(poles[i].scaled), poles[i].weight);
            let windows = if s.is_periodic() {
                periodic_windows(range, s.knots().domain(), tol)?
            } else {
                vec![range]
            };
            let mut nets = Vec::new();
            for window in windows {
                nets.extend(spline_nets(s.knots(), poles.len(), pole, window, tol)?);
            }
            let rational = s.is_rational();
            Some(Pieces::of(
                nets.into_iter()
                    .map(|net| Piece::OffsetNet(net, rational, offset, OFFSET_HALVINGS))
                    .collect(),
            ))
        }
        // A helix's and a surface curve's tangents have no cone here, and
        // an offset of an offset does not evaluate.
        Curve::Helix(_) | Curve::Trimmed(_) | Curve::Offset(_) | Curve::OnSurface(_) => None,
    }
}

/// The scales a chart span is read in space through.
#[derive(Debug, Clone, Copy)]
pub enum ChartScales<'s> {
    /// The same scales everywhere.
    Fixed([f64; 2]),
    /// The surface's tangent lengths bounded over each piece's box, times
    /// `factor`, the scale of the placement distances are read in.
    Surface(&'s SurfaceGeometry, f64),
}

impl ChartScales<'_> {
    /// The scales where they do not depend on where the span lies.
    fn constant(self, tol: Tolerances) -> Option<[f64; 2]> {
        match self {
            Self::Fixed(scale) => Some(scale),
            Self::Surface(surface, factor) => {
                if !matches!(
                    surface,
                    SurfaceGeometry::Plane(_) | SurfaceGeometry::Cylinder(_)
                ) {
                    return None;
                }
                tangent_scales(surface, (Point2::ORIGIN, Point2::ORIGIN), factor, tol)
            }
        }
    }

    /// The scales over the box of `points`.
    fn over(self, points: &[P<2>], tol: Tolerances) -> Option<[f64; 2]> {
        match self {
            Self::Fixed(scale) => Some(scale),
            Self::Surface(surface, factor) => {
                let (mut lo, mut hi) = (
                    Point2::new(f64::INFINITY, f64::INFINITY),
                    Point2::new(f64::NEG_INFINITY, f64::NEG_INFINITY),
                );
                for p in points {
                    lo = Point2::new(lo.x.min(p[0]), lo.y.min(p[1]));
                    hi = Point2::new(hi.x.max(p[0]), hi.y.max(p[1]));
                }
                tangent_scales(surface, (lo, hi), factor, tol)
            }
        }
    }
}

/// The verdict for a circle read at the same scale both ways over a span
/// of less than half a turn, with no point read: see [`sagitta_within`].
/// `None` for any other curve or span.
fn circle_within(
    curve: &PlanarCurve,
    (a, b): (f64, f64),
    scale: [f64; 2],
    target: f64,
) -> Option<Verdict> {
    let mut inner = curve;
    while let PlanarCurve::Trimmed(t) = inner {
        inner = t.basis();
    }
    let PlanarCurve::Circle(c) = inner else {
        return None;
    };
    if scale[0] != scale[1] {
        return None;
    }
    let s = scale[0].abs();
    let r = c.circle().radius() * s;
    let centre = c.circle().centre();
    sagitta_within(
        r,
        (b - a).abs(),
        centre.x.abs().max(centre.y.abs()) * s + r,
        target,
    )
}

/// Whether an arc of radius `r` turning `turn`, less than half a turn,
/// keeps within `target` of its chord: its farthest point from the chord
/// is its middle, `r (1 - cos(θ/2)) = 2 r sin²(θ/4)` from it, read with
/// the rounding of coordinates as far out as `reach`. `None` for a turn
/// of half a turn or more.
fn sagitta_within(r: f64, turn: f64, reach: f64, target: f64) -> Option<Verdict> {
    if turn.is_nan() || turn >= core::f64::consts::PI {
        return None;
    }
    let sag = 2.0 * r * (0.25 * turn).sin().powi(2);
    let rounding = reach * 64.0 * f64::EPSILON;
    if !(sag.is_finite() && rounding.is_finite()) {
        return None;
    }
    Some(if sag + rounding <= target {
        Verdict::Within
    } else {
        Verdict::Beyond
    })
}

/// Whether the planar `curve` over `(a, b)` keeps within `target` of the
/// chord between its points at `a` and `b`, distances read in `scales`.
pub fn planar_within(
    curve: &PlanarCurve,
    (a, b): (f64, f64),
    scales: ChartScales<'_>,
    target: f64,
    tol: Tolerances,
) -> Verdict {
    let (a, b) = if a <= b { (a, b) } else { (b, a) };
    if matches!(curve, PlanarCurve::Line(_)) {
        return Verdict::Within;
    }
    let constant = scales.constant(tol);
    if let Some(verdict) = constant.and_then(|scale| circle_within(curve, (a, b), scale, target)) {
        return verdict;
    }
    let (Ok(start), Ok(end)) = (curve.point_at(a, tol), curve.point_at(b, tol)) else {
        return Verdict::Unknown;
    };
    let Some(pieces) = planar_pieces(curve, (a, b), tol) else {
        return Verdict::Unknown;
    };
    let scale = |points: &[P<2>]| match constant {
        Some(scale) => Some(scale),
        None => scales.over(points, tol),
    };
    judge(pieces, (p2(start), p2(end)), &scale, target)
}

/// Whether `curve` over `(a, b)` keeps within `target` of the chord
/// between its points at `a` and `b`.
///
/// A surface curve is read as its chart curve through the surface's
/// tangent lengths: what is bounded is how far it stands from the image of
/// its chart chord, not from the straight chord in space.
pub fn space_within(curve: &Curve, (a, b): (f64, f64), target: f64, tol: Tolerances) -> Verdict {
    let (a, b) = if a <= b { (a, b) } else { (b, a) };
    if matches!(curve, Curve::Line(_)) {
        return Verdict::Within;
    }
    let mut inner = curve;
    while let Curve::Trimmed(t) = inner {
        inner = t.basis();
    }
    if let Curve::Circle(c) = inner {
        let (centre, r) = (c.circle().centre(), c.circle().radius());
        let reach = centre.x.abs().max(centre.y.abs()).max(centre.z.abs()) + r;
        if let Some(verdict) = sagitta_within(r, (b - a).abs(), reach, target) {
            return verdict;
        }
    }
    if let Curve::OnSurface(on) = curve {
        return planar_within(
            on.pcurve(),
            (a, b),
            ChartScales::Surface(on.surface(), 1.0),
            target,
            tol,
        );
    }
    let (Ok(start), Ok(end)) = (curve.point_at(a, tol), curve.point_at(b, tol)) else {
        return Verdict::Unknown;
    };
    let Some(pieces) = space_pieces(curve, (a, b), tol) else {
        return Verdict::Unknown;
    };
    judge(pieces, (p3(start), p3(end)), &|_| Some([1.0; 3]), target)
}

/// Points whose convex hull holds `curve` over `(a, b)`, built as the
/// spans' hulls are; `None` where the curve has none there.
///
/// Every point of the curve over the range lies in their hull, so a linear
/// function is no larger anywhere on it than its largest value at them:
/// what a box of the curve needs and a few samples cannot give.
pub fn curve_hull(curve: &Curve, (a, b): (f64, f64), tol: Tolerances) -> Option<Vec<Point>> {
    let (a, b) = if a <= b { (a, b) } else { (b, a) };
    if let Curve::OnSurface(on) = curve {
        return bounds::surface_curve_hull(on, (a, b), tol);
    }
    let start = curve.point_at(a, tol).ok()?;
    let end = curve.point_at(b, tol).ok()?;
    let points = hull_points(space_pieces(curve, (a, b), tol)?, (p3(start), p3(end)))?;
    Some(
        points
            .into_iter()
            .map(|p| Point::new(p[0], p[1], p[2]))
            .collect(),
    )
}

/// Points whose hull holds the planar `curve` over `(a, b)`, as
/// [`curve_hull`] gives them for a curve in space.
pub(crate) fn planar_hull(
    curve: &PlanarCurve,
    (a, b): (f64, f64),
    tol: Tolerances,
) -> Option<Vec<P<2>>> {
    let (a, b) = if a <= b { (a, b) } else { (b, a) };
    let start = curve.point_at(a, tol).ok()?;
    let end = curve.point_at(b, tol).ok()?;
    hull_points(planar_pieces(curve, (a, b), tol)?, (p2(start), p2(end)))
}

/// Points whose convex hull holds the chart curve `curve` over `(a, b)`,
/// as [`curve_hull`] gives them for a curve in space; `None` where the
/// curve has none there.
pub fn chart_curve_hull(
    curve: &PlanarCurve,
    range: (f64, f64),
    tol: Tolerances,
) -> Option<Vec<Point2>> {
    planar_hull(curve, range, tol).map(|points| {
        points
            .into_iter()
            .map(|p| Point2::new(p[0], p[1]))
            .collect()
    })
}

/// Vectors whose cone holds every tangent of the planar `curve` over
/// `(a, b)`, either way along it: a line's direction, an arc of a circle
/// or an ellipse under half a turn of parameter by its end tangents (its
/// tangent turns one way, by less than half a turn), a spline by its
/// Bezier nets' [`net_tangents`]. `None` for any other curve, or a net
/// with a weight that is not positive.
///
/// Two pieces whose tangents' double cones share no line meet at most
/// once: two meetings would put the chord between them in both.
#[must_use]
pub fn chart_tangents(
    curve: &PlanarCurve,
    (a, b): (f64, f64),
    tol: Tolerances,
) -> Option<Vec<Vector2>> {
    let (a, b) = if a <= b { (a, b) } else { (b, a) };
    match curve {
        PlanarCurve::Line(_) => Some(vec![curve.d1_at(a, tol).ok()?]),
        PlanarCurve::Circle(_) | PlanarCurve::Ellipse(_) => {
            if b - a >= core::f64::consts::FRAC_PI_2 * 1.9 {
                return None;
            }
            Some(vec![curve.d1_at(a, tol).ok()?, curve.d1_at(b, tol).ok()?])
        }
        PlanarCurve::BSpline(s) => {
            let poles = s.control_points();
            let pole = |i: usize| {
                let w: &Weighted<Point2> = &poles[i];
                (p2(w.scaled), w.weight)
            };
            let rational = poles.iter().any(|w| w.weight != poles[0].weight);
            let mut out = Vec::new();
            for net in spline_nets(s.knots(), poles.len(), pole, (a, b), tol)? {
                let points = dehomogenized(&net)?;
                out.extend(
                    net_tangents(&points, rational)
                        .into_iter()
                        .map(|t| Vector2::new(t[0], t[1])),
                );
            }
            Some(out)
        }
        PlanarCurve::Trimmed(t) => {
            let range = trim_range((a, b), t.domain(), t.is_reversed(), tol)?;
            chart_tangents(t.basis(), range, tol)
        }
        _ => None,
    }
}

/// A rational Bezier net in homogeneous form: each pole times its weight,
/// with the weight.
pub type ChartNet = Vec<(Point2, f64)>;

/// Rational Bezier nets, every weight positive, whose pieces together are
/// the planar `curve` over `(a, b)`: a line's chord; a circle or an
/// ellipse arc cut into pieces of at most [`MAX_TURN`], each the quadratic
/// whose middle pole is where its end tangents meet, weighted by the
/// cosine of its half turn (an affine image of a circle's arc); a spline's
/// Bezier nets. `None` for any other curve, or a net with a weight that is
/// not positive.
#[must_use]
pub fn chart_nets(
    curve: &PlanarCurve,
    (a, b): (f64, f64),
    tol: Tolerances,
) -> Option<Vec<ChartNet>> {
    let (a, b) = if a <= b { (a, b) } else { (b, a) };
    match curve {
        PlanarCurve::Line(_) => Some(vec![vec![
            (curve.point_at(a, tol).ok()?, 1.0),
            (curve.point_at(b, tol).ok()?, 1.0),
        ]]),
        PlanarCurve::Circle(_) | PlanarCurve::Ellipse(_) => {
            let centre = match curve {
                PlanarCurve::Circle(c) => c.circle().centre(),
                PlanarCurve::Ellipse(e) => e.ellipse().centre(),
                _ => return None,
            };
            let turn = b - a;
            if !turn.is_finite() {
                return None;
            }
            #[allow(
                clippy::cast_possible_truncation,
                clippy::cast_sign_loss,
                clippy::cast_precision_loss,
                reason = "a small positive count"
            )]
            let count = ((turn / MAX_TURN).ceil() as usize).max(1);
            if count > MAX_ARCS {
                return None;
            }
            #[allow(clippy::cast_precision_loss, reason = "a small count")]
            (0..count)
                .map(|i| {
                    let s = a + turn * (i as f64 / count as f64);
                    let e = a + turn * ((i + 1) as f64 / count as f64);
                    let w = (0.5 * (e - s)).cos();
                    let middle = curve.point_at(f64::midpoint(s, e), tol).ok()?;
                    let apex = centre + (middle - centre) * (1.0 / w);
                    Some(vec![
                        (curve.point_at(s, tol).ok()?, 1.0),
                        (Point2::new(apex.x * w, apex.y * w), w),
                        (curve.point_at(e, tol).ok()?, 1.0),
                    ])
                })
                .collect()
        }
        PlanarCurve::BSpline(s) => {
            let poles = s.control_points();
            let pole = |i: usize| {
                let w: &Weighted<Point2> = &poles[i];
                (p2(w.scaled), w.weight)
            };
            spline_nets(s.knots(), poles.len(), pole, (a, b), tol)?
                .into_iter()
                .map(|net| {
                    net.into_iter()
                        .map(|(q, w)| (w > 0.0).then(|| (Point2::new(q[0], q[1]), w)))
                        .collect()
                })
                .collect()
        }
        PlanarCurve::Trimmed(t) => {
            let range = trim_range((a, b), t.domain(), t.is_reversed(), tol)?;
            chart_nets(t.basis(), range, tol)
        }
        _ => None,
    }
}

/// The knot of a planar curve strictly inside `(a, b)` nearest the
/// middle, where a span the hull finds too coarse is best split: the
/// curve's pieces meet there.
pub fn planar_break(curve: &PlanarCurve, (a, b): (f64, f64)) -> Option<f64> {
    let (a, b) = if a <= b { (a, b) } else { (b, a) };
    match curve {
        PlanarCurve::BSpline(s) => nearest_knot(s.knots(), (a, b)),
        PlanarCurve::Trimmed(t) => {
            let (d0, d1) = t.domain();
            if t.is_reversed() {
                planar_break(t.basis(), (d0 + d1 - b, d0 + d1 - a)).map(|k| d0 + d1 - k)
            } else {
                planar_break(t.basis(), (a, b))
            }
        }
        PlanarCurve::Offset(o) => planar_break(o.basis(), (a, b)),
        _ => None,
    }
}

/// [`planar_break`] for a curve in space.
pub fn space_break(curve: &Curve, (a, b): (f64, f64)) -> Option<f64> {
    let (a, b) = if a <= b { (a, b) } else { (b, a) };
    match curve {
        Curve::BSpline(s) => nearest_knot(s.knots(), (a, b)),
        Curve::Trimmed(t) => {
            let (d0, d1) = t.domain();
            if t.is_reversed() {
                space_break(t.basis(), (d0 + d1 - b, d0 + d1 - a)).map(|k| d0 + d1 - k)
            } else {
                space_break(t.basis(), (a, b))
            }
        }
        Curve::Offset(o) => space_break(o.basis(), (a, b)),
        Curve::OnSurface(s) => planar_break(s.pcurve(), (a, b)),
        _ => None,
    }
}

fn nearest_knot(knots: &ogeom_math::KnotVector, (a, b): (f64, f64)) -> Option<f64> {
    let mid = f64::midpoint(a, b);
    // Clear of the ends by a little, so a split always divides the span.
    let margin = (b - a) * 1e-6;
    knots_within(knots.knots(), (a + margin, b - margin))
        .min_by(|x, y| (x - mid).abs().total_cmp(&(y - mid).abs()))
}

/// Split the spans of `parameters` along the chart curve `curve` until
/// its hull holds each within `target` of its chord, distances read with
/// the chart axes scaled by `scale`: at the curve's knot nearest a span's
/// middle where it crosses one, at the middle otherwise, and no more than
/// `most` parameters in all. The parameters may run either way along the
/// curve.
///
/// A polyline sampled at chosen parameters keeps to its curve only at the
/// samples; this makes it keep to the curve everywhere, which a test of
/// which side of the outline a point lies on needs. `false` where a span
/// stays beyond the target because `most` or the resolution of `f64`
/// stopped the splitting, or where the curve has no hull to bound it with
/// (those spans are left as they are).
pub fn hold_chart_spans(
    curve: &PlanarCurve,
    parameters: &mut Vec<f64>,
    scale: [f64; 2],
    target: f64,
    most: usize,
    tol: Tolerances,
) -> bool {
    hold_spans(
        parameters,
        most,
        |span| planar_within(curve, span, ChartScales::Fixed(scale), target, tol),
        |span| planar_break(curve, span),
    )
}

/// [`hold_chart_spans`] for a curve in space: the spans of `parameters`
/// along `curve` split until its hull holds each within `target` of its
/// chord, no more than `most` parameters in all.
pub fn hold_curve_spans(
    curve: &Curve,
    parameters: &mut Vec<f64>,
    target: f64,
    most: usize,
    tol: Tolerances,
) -> bool {
    hold_spans(
        parameters,
        most,
        |span| space_within(curve, span, target, tol),
        |span| space_break(curve, span),
    )
}

/// The knots of the planar `curve` strictly inside `(a, b)` where it may
/// turn a corner: those repeated as often as its degree, where the
/// pieces either side meet with no shared tangent. A degree-one spline's
/// every corner is one.
#[must_use]
pub fn planar_kinks(curve: &PlanarCurve, (a, b): (f64, f64)) -> Vec<f64> {
    let (a, b) = if a <= b { (a, b) } else { (b, a) };
    match curve {
        PlanarCurve::BSpline(s) => kinks_within(s.knots(), (a, b)),
        PlanarCurve::Trimmed(t) => {
            let (d0, d1) = t.domain();
            if t.is_reversed() {
                let mut kinks: Vec<f64> = planar_kinks(t.basis(), (d0 + d1 - b, d0 + d1 - a))
                    .into_iter()
                    .map(|k| d0 + d1 - k)
                    .collect();
                kinks.reverse();
                kinks
            } else {
                planar_kinks(t.basis(), (a, b))
            }
        }
        PlanarCurve::Offset(o) => planar_kinks(o.basis(), (a, b)),
        _ => Vec::new(),
    }
}

/// [`planar_kinks`] for a curve in space.
#[must_use]
pub fn space_kinks(curve: &Curve, (a, b): (f64, f64)) -> Vec<f64> {
    let (a, b) = if a <= b { (a, b) } else { (b, a) };
    match curve {
        Curve::BSpline(s) => kinks_within(s.knots(), (a, b)),
        Curve::Trimmed(t) => {
            let (d0, d1) = t.domain();
            if t.is_reversed() {
                let mut kinks: Vec<f64> = space_kinks(t.basis(), (d0 + d1 - b, d0 + d1 - a))
                    .into_iter()
                    .map(|k| d0 + d1 - k)
                    .collect();
                kinks.reverse();
                kinks
            } else {
                space_kinks(t.basis(), (a, b))
            }
        }
        Curve::Offset(o) => space_kinks(o.basis(), (a, b)),
        Curve::OnSurface(s) => planar_kinks(s.pcurve(), (a, b)),
        _ => Vec::new(),
    }
}

/// Whether the chart point `(u, v)` of `surface` lies within `ru` in `u`
/// or `rv` in `v` of a crease: a parameter line where two pieces of the
/// surface meet with no shared tangent plane, at a knot of its curve or
/// patch repeated as often as its degree. The surface's normal there is
/// one piece's, and says nothing of the other's.
#[must_use]
pub fn near_crease(surface: &SurfaceGeometry, (u, v): (f64, f64), (ru, rv): (f64, f64)) -> bool {
    let near = |kinks: Vec<f64>| !kinks.is_empty();
    match surface {
        SurfaceGeometry::Extrusion(e) => near(space_kinks(e.curve(), (u - ru, u + ru))),
        SurfaceGeometry::Revolution(r) => near(space_kinks(r.curve(), (v - rv, v + rv))),
        SurfaceGeometry::BSpline(s) => {
            near(kinks_within(s.u_knots(), (u - ru, u + ru)))
                || near(kinks_within(s.v_knots(), (v - rv, v + rv)))
        }
        SurfaceGeometry::Trimmed(t) => near_crease(t.basis(), (u, v), (ru, rv)),
        SurfaceGeometry::Offset(o) => near_crease(o.basis(), (u, v), (ru, rv)),
        _ => false,
    }
}

/// The distinct knots strictly inside `(a, b)` repeated at least as often
/// as the degree.
fn kinks_within(knots: &ogeom_math::KnotVector, (a, b): (f64, f64)) -> Vec<f64> {
    let degree = knots.degree();
    knots
        .distinct()
        .into_iter()
        .filter(|&(k, m)| k > a && k < b && m >= degree)
        .map(|(k, _)| k)
        .collect()
}

/// Split the spans of `parameters` along the planar `curve` until its hull
/// holds each within `share` of the straight chord between the span's
/// ends, or within `floor` where that is wider, no more than `most`
/// parameters in all, distances read in the curve's own plane.
///
/// Each span is then a flat piece of the curve: every point of it lies
/// within that distance of its segment, however the curve runs between
/// the two parameters, so a test of how near two curves come can be read
/// off their segments with that slack. `false` where a span stays beyond
/// because `most` or the resolution of `f64` stopped the splitting, or
/// where the curve has no hull there (those spans are left as they are).
pub fn hold_chart_spans_flat(
    curve: &PlanarCurve,
    parameters: &mut Vec<f64>,
    share: f64,
    floor: f64,
    most: usize,
    tol: Tolerances,
) -> bool {
    hold_spans(
        parameters,
        most,
        |(a, b)| {
            let (Ok(start), Ok(end)) = (curve.point_at(a, tol), curve.point_at(b, tol)) else {
                return Verdict::Unknown;
            };
            let target = floor.max(share * start.distance(end));
            planar_within(curve, (a, b), ChartScales::Fixed([1.0, 1.0]), target, tol)
        },
        |span| planar_break(curve, span),
    )
}

/// The splitting [`hold_chart_spans`] and [`hold_curve_spans`] share.
fn hold_spans(
    parameters: &mut Vec<f64>,
    most: usize,
    judge: impl Fn((f64, f64)) -> Verdict,
    split: impl Fn((f64, f64)) -> Option<f64>,
) -> bool {
    let mut met = true;
    let mut i = 0;
    while i + 1 < parameters.len() {
        let (a, b) = (parameters[i], parameters[i + 1]);
        match judge((a, b)) {
            Verdict::Within => {
                i += 1;
                continue;
            }
            Verdict::Unknown => {
                met = false;
                i += 1;
                continue;
            }
            Verdict::Beyond => {}
        }
        let (lo, hi) = if a <= b { (a, b) } else { (b, a) };
        let at = split((lo, hi)).unwrap_or_else(|| f64::midpoint(lo, hi));
        if !(at > lo && at < hi) || parameters.len() >= most {
            met = false;
            i += 1;
            continue;
        }
        parameters.insert(i + 1, at);
    }
    met
}

#[cfg(test)]
#[allow(clippy::unwrap_used, reason = "test fixtures")]
mod tests;
