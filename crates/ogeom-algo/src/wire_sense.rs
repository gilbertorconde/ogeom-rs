//! Which way a face's wires run round the region they bound, read from the
//! exact signed area each encloses in the face's chart.
//!
//! A face is a region of its surface's `(u, v)` chart, and it faces the way
//! `du x dv` does when it is used forward. Walked as that face uses them,
//! its outer wire keeps the region on its left and each hole keeps it on
//! its right. Where the chart does not wrap (it is neither periodic nor
//! closed along either direction), every wire of a valid face is a simple
//! closed curve of the chart, the holes lie inside the outer wire and
//! apart, and so:
//!
//! - the signed area a wire encloses (Green's theorem over its pcurves) is
//!   positive for the outer wire and negative for every hole;
//! - the outer wire encloses strictly more area than any hole, by the
//!   face's own area at least, so it is the wire of the largest area,
//!   whatever order the face stores its wires in.
//!
//! A wire that breaks the first rule, by more than the bound on its area's
//! error, runs against the face: an outer wire walked clockwise makes the
//! face the outside of its boundary, an inside-out trim.
//!
//! The areas are read in the chart, so the face's placement does not enter:
//! a placed, mirrored or scaled face reads as the unplaced one does. A face
//! used reversed is read as its forward self, since reversing a face
//! reverses both its normal and every wire's walk. Each pcurve contributes
//! in closed form (a segment, a circle or an ellipse sweeps a constant rate
//! about its centre), by the ten-point Gauss rule on each knot span (a
//! polynomial spline up to degree ten, for which the rule is exact), or by
//! an enclosure (any other spline, rational ones included: each Bezier
//! piece sweeps the triangle on its ends plus the signed area between it
//! and its chord, and that closed path lies in its control hull and winds
//! at most `degree + 1` times round any point, since a line meets a
//! rational Bezier of degree `p` in at most `p` points). Pieces of the
//! enclosure are halved until it decides, a few times at most.
//!
//! The bound adds four parts: the enclosures; a generous a priori bound on
//! the rounding of each term, from the size of the coordinates and of the
//! wire; the band the wire's tolerance leaves, its length times twice the
//! tolerance read in the chart, inside which a wire of a valid face may
//! turn the other way (a sliver narrower than its tolerance has no sense);
//! and the area each joint's chord may sweep where the pieces' ends lie
//! farther apart than that band, as a vertex's tolerance lets them. The
//! tolerance is read in the chart through a lower bound of how much the
//! chart stretches lengths, which is known on a plane and on a polynomial
//! B-spline patch, from its derivative's control net; every other surface
//! is left unread.
//!
//! Wherever the bound does not decide, nothing is read; so too on a chart
//! that wraps, where a wire may close by a period and its area says
//! nothing of its sense, on a wire with an edge that has no pcurve on the
//! face (a seam among them: on a chart that does not wrap, an edge the face
//! walks twice) or whose pcurve is neither a segment, a conic nor a spline,
//! and on a face or wire used internally or externally.

use ogeom_core::{OgeomResult, Tolerances};
use ogeom_geom::{Curve2d as _, PlanarCurve, Surface as _, SurfaceGeometry};
use ogeom_math::{Point2, Weighted};
use ogeom_topo::{EdgeRepr, Model, Orientation, Shape, SurfaceId};

/// A wire of a face that runs against it, by its index among the face's
/// wires as stored.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Sense {
    /// The outer wire keeps the region it bounds on its right: the face is
    /// the outside of its boundary.
    Outer(usize),
    /// A hole keeps the region it cuts away on its left, as an outer wire
    /// does.
    Hole(usize),
}

/// How many times each Bezier piece of an enclosure is halved, tried in
/// turn until the reading decides.
const HALVINGS: [u32; 3] = [0, 3, 6];

/// The rounding of one term against the size of the numbers it is made of,
/// in units of the machine epsilon: far above what a de Boor evaluation of
/// degree ten, a trigonometric evaluation and a sum of ten products lose.
/// The proof needs this term; no reading is known to lose enough to it to
/// turn, so no test shows it.
const ROUNDING: f64 = 1e3 * f64::EPSILON;

/// The wires of `face` that run against it, decided on the exact signed
/// areas they enclose in its chart (see the module documentation). Empty
/// wherever that is not decided.
///
/// # Errors
///
/// [`OgeomError::Dangling`](ogeom_core::OgeomError::Dangling) if the face
/// or anything below it does not resolve in `model`.
pub(crate) fn sense_faults(
    model: &Model,
    face: &Shape,
    tol: Tolerances,
) -> OgeomResult<Vec<Sense>> {
    if !matches!(
        face.orientation(),
        Orientation::Forward | Orientation::Reversed
    ) {
        return Ok(Vec::new());
    }
    let Some(data) = model.node(face).and_then(|n| n.data().as_face()) else {
        return Ok(Vec::new());
    };
    let Some(surface) = model.geometry().surface(data.surface) else {
        return Ok(Vec::new());
    };
    if data.natural_restriction || wraps(surface, tol) {
        return Ok(Vec::new());
    }
    let face = face.oriented(Orientation::Forward);
    let wires = model.children_of(&face)?;
    if wires.is_empty()
        || wires.iter().any(|w| {
            !matches!(
                w.orientation(),
                Orientation::Forward | Orientation::Reversed
            )
        })
    {
        return Ok(Vec::new());
    }
    // The chart's lengths against the world's: one on a plane, whose
    // parameters are lengths along unit axes, times the placement's scale.
    let scale = (face.transform(model.datums())? * data.location.composed(model.datums())?)
        .scale_factor()
        .abs();
    for halvings in HALVINGS {
        let mut read = Vec::with_capacity(wires.len());
        let mut enclosed = false;
        for wire in &wires {
            // A pcurve that cannot be evaluated leaves the face unread; the
            // checks of each edge on its face report it.
            match turned(model, wire, data.surface, surface, scale, halvings, tol) {
                Ok(Some(t)) => {
                    enclosed |= t.enclosed;
                    read.push(t);
                }
                Err(e @ ogeom_core::OgeomError::Dangling(_)) => return Err(e),
                Ok(None) | Err(_) => return Ok(Vec::new()),
            }
        }
        if let Some(found) = decide(&read) {
            return Ok(found);
        }
        if !enclosed {
            break;
        }
    }
    Ok(Vec::new())
}

/// Whether `surface`'s chart wraps: periodic or closed along a direction.
///
/// The proof's condition, stated outright. On the charts read here a chart
/// that wraps is never read anyway: a plane does not wrap, and along a
/// direction in which a patch closes its derivative averages to zero, so
/// its net's hull holds zero and [`least_stretch`] finds no bound.
fn wraps(surface: &SurfaceGeometry, tol: Tolerances) -> bool {
    surface.is_periodic_u()
        || surface.is_periodic_v()
        || surface.is_closed_u(tol)
        || surface.is_closed_v(tol)
}

/// The faults the readings prove, or `None` where they do not decide which
/// wire is the outer one or which way one runs.
fn decide(read: &[Turned]) -> Option<Vec<Sense>> {
    let outer =
        (0..read.len()).max_by(|&a, &b| read[a].twice.abs().total_cmp(&read[b].twice.abs()))?;
    let o = &read[outer];
    let apart = read
        .iter()
        .enumerate()
        .all(|(i, w)| i == outer || o.twice.abs() - o.doubt > w.twice.abs() + w.doubt);
    if !apart || o.twice.abs() <= o.doubt {
        return None;
    }
    let mut found = Vec::new();
    if o.twice < 0.0 {
        found.push(Sense::Outer(outer));
    }
    for (i, w) in read.iter().enumerate() {
        if i == outer {
            continue;
        }
        // A hole of no area, a slit walked out and back, turns neither way.
        if w.twice > w.doubt {
            found.push(Sense::Hole(i));
        }
    }
    Some(found)
}

/// Twice the signed area a wire encloses in the chart, walked as the face
/// uses it, and a bound on that figure's error.
#[derive(Debug, Clone, Copy)]
struct Turned {
    twice: f64,
    doubt: f64,
    /// Whether some piece was read by an enclosure, which halving tightens.
    enclosed: bool,
}

/// What one pcurve sweeps about the anchor.
#[derive(Debug, Default)]
struct Swept {
    /// Twice the signed area swept, from the start of the range to its end.
    twice: f64,
    /// A bound on what an enclosure leaves undecided of `twice`.
    enclosure: f64,
    /// A bound on the piece's length in the chart.
    length: f64,
    /// How many terms were summed into `twice`.
    terms: f64,
    /// A box holding the piece.
    low: Option<Point2>,
    high: Option<Point2>,
}

impl Swept {
    fn hold(&mut self, p: Point2) {
        self.low = Some(
            self.low
                .map_or(p, |l| Point2::new(l.x.min(p.x), l.y.min(p.y))),
        );
        self.high = Some(
            self.high
                .map_or(p, |h| Point2::new(h.x.max(p.x), h.y.max(p.y))),
        );
    }
}

/// [`Turned`] for `wire`, or `None` where it is not read.
#[allow(clippy::too_many_arguments, reason = "one reading's inputs")]
fn turned(
    model: &Model,
    wire: &Shape,
    surface_id: SurfaceId,
    surface: &SurfaceGeometry,
    scale: f64,
    halvings: u32,
    tol: Tolerances,
) -> OgeomResult<Option<Turned>> {
    let mut walk = Vec::new();
    let mut tolerance = tol.confusion();
    for edge in model.ordered_children_of(wire)? {
        let reversed = match edge.orientation() {
            Orientation::Forward => false,
            Orientation::Reversed => true,
            Orientation::Internal | Orientation::External => return Ok(None),
        };
        let Some(data) = model.node(&edge).and_then(|n| n.data().as_edge()) else {
            return Ok(None);
        };
        tolerance = tolerance.max(data.tolerance.get());
        let Some(EdgeRepr::PCurve {
            curve: id, range, ..
        }) = data.pcurve_for(surface_id, edge.location())
        else {
            return Ok(None);
        };
        let (id, range) = (*id, *range);
        let Some(pcurve) = model.geometry().pcurve(id) else {
            return Ok(None);
        };
        let from_to = if reversed { (range.1, range.0) } else { range };
        walk.push((pcurve, from_to));
    }
    let Some(&(first, (start, _))) = walk.first() else {
        return Ok(None);
    };
    let anchor = first.point_at(start, tol)?;
    let (mut twice, mut enclosure, mut length, mut terms) = (0.0, 0.0, 0.0, 0.0);
    let mut gaps = 0.0;
    let mut far_gaps = 0.0;
    let mut box_of = Swept::default();
    box_of.hold(anchor);
    let mut last: Option<Point2> = None;
    let mut ends = Vec::with_capacity(walk.len());
    for &(pcurve, (from, to)) in &walk {
        let Some(piece) = swept(pcurve, from, to, anchor, halvings, tol)? else {
            return Ok(None);
        };
        let begin = pcurve.point_at(from, tol)?;
        let end = pcurve.point_at(to, tol)?;
        if let Some(previous) = last {
            twice += (previous - anchor).cross(begin - anchor);
            gaps += previous.distance(begin);
        }
        ends.push((begin, end));
        twice += piece.twice;
        enclosure += piece.enclosure;
        length += piece.length;
        terms += piece.terms + 1.0;
        for p in [piece.low, piece.high].into_iter().flatten() {
            box_of.hold(p);
        }
        last = Some(end);
    }
    // The closing joint, back to the anchor, sweeps nothing about it.
    if let Some(previous) = last {
        gaps += previous.distance(anchor);
    }
    let (Some(low), Some(high)) = (box_of.low, box_of.high) else {
        return Ok(None);
    };
    let reach = (high - low).magnitude();
    let size = low
        .x
        .abs()
        .max(low.y.abs())
        .max(high.x.abs())
        .max(high.y.abs());
    // The tolerance read in the chart: the world's, through the chart's
    // smallest stretch where the wire runs.
    let Some(stretch) = least_stretch(surface, low, high) else {
        return Ok(None);
    };
    let band = 2.0 * tolerance / (stretch * scale);
    for (k, (_, end)) in ends.iter().enumerate() {
        let next = ends[(k + 1) % ends.len()].0;
        far_gaps += (end.distance(next) - band).max(0.0);
    }
    let rounding = ROUNDING * (size + reach) * (length + gaps + reach * terms);
    let doubt = enclosure + rounding + band * (length + gaps) + far_gaps * reach;
    if !(twice.is_finite() && doubt.is_finite()) {
        return Ok(None);
    }
    Ok(Some(Turned {
        twice,
        doubt,
        enclosed: enclosure > 0.0,
    }))
}

/// A lower bound of how much `surface`'s chart stretches lengths anywhere
/// over the box `low` to `high` of it: one on a plane, whose parameters are
/// lengths along unit axes; on a polynomial B-spline patch holding the box,
/// read off its derivatives' control nets; `None` on any other surface and
/// where the bound is not positive.
///
/// Over a patch's domain each derivative is a convex blend of its net's
/// points, so it lies within `e` of the middle `c` of their box, `e` the
/// farthest of them from it. The chart's least stretch at a point is the
/// smaller singular value of `[du dv]`, which differs from that of
/// `[c_u c_v]` by at most `|[du dv] - [c_u c_v]| <= (e_u^2 + e_v^2)^(1/2)`.
fn least_stretch(surface: &SurfaceGeometry, low: Point2, high: Point2) -> Option<f64> {
    let patch = match surface {
        SurfaceGeometry::Plane(_) => return Some(1.0),
        SurfaceGeometry::BSpline(patch) if !patch.is_rational() => patch,
        _ => return None,
    };
    let (u, v) = (patch.u_knots(), patch.v_knots());
    let ((u0, u1), (v0, v1)) = (u.domain(), v.domain());
    if low.x < u0 || high.x > u1 || low.y < v0 || high.y > v1 {
        return None;
    }
    let grid = patch.grid();
    let (nu, nv) = (grid.u_count(), grid.v_count());
    let at = |i: usize, j: usize| grid.get(i, j).map(|w| w.point());
    let along_u = derivative_net(u, nu, nv, at)?;
    let along_v = derivative_net(v, nv, nu, |j, i| at(i, j))?;
    let (cu, eu) = centred(&along_u)?;
    let (cv, ev) = centred(&along_v)?;
    // The smaller singular value of `[cu cv]`, from its Gram matrix: the
    // product of the two is `|cu x cv|`, their squares sum to the trace.
    let (a, c, b) = (cu.square_magnitude(), cv.square_magnitude(), cu.dot(cv));
    let larger = 0.5 * (a + c) + (0.25 * (a - c) * (a - c) + b * b).sqrt();
    if larger <= 0.0 {
        return None;
    }
    let smaller = (cu.cross(cv).square_magnitude() / larger).sqrt();
    // What the products and roots above can lose, held generously.
    let slack = 1e-9 * (cu.magnitude() + cv.magnitude() + eu + ev);
    let least = smaller - eu.hypot(ev) - slack;
    (least.is_finite() && least > 0.0).then_some(least)
}

/// The control net of a patch's derivative along one direction, its knots
/// `t` of degree `p` and `along` by `across` controls `at(i, j)`, `i`
/// along it: `p (P[i+1] - P[i]) / (t[i+p+1] - t[i+1])`. A span of no
/// length gives no point; its blend vanishes.
fn derivative_net(
    knots: &ogeom_math::KnotVector,
    along: usize,
    across: usize,
    at: impl Fn(usize, usize) -> Option<ogeom_math::Point>,
) -> Option<Vec<ogeom_math::Vector>> {
    let p = knots.degree();
    let t = knots.knots();
    let rate = f64::from(u32::try_from(p).ok()?);
    let mut net = Vec::new();
    for i in 0..along.checked_sub(1)? {
        let span = t.get(i + p + 1)? - t.get(i + 1)?;
        if span <= 0.0 {
            continue;
        }
        for j in 0..across {
            net.push((at(i + 1, j)? - at(i, j)?) * (rate / span));
        }
    }
    (p > 0 && !net.is_empty()).then_some(net)
}

/// The middle of the box over `net`, and the farthest any point of it lies
/// from that middle.
fn centred(net: &[ogeom_math::Vector]) -> Option<(ogeom_math::Vector, f64)> {
    let first = *net.first()?;
    let (mut low, mut high) = (first, first);
    for w in net {
        low = ogeom_math::Vector::new(low.x.min(w.x), low.y.min(w.y), low.z.min(w.z));
        high = ogeom_math::Vector::new(high.x.max(w.x), high.y.max(w.y), high.z.max(w.z));
    }
    let middle = (low + high) * 0.5;
    let reach = net
        .iter()
        .map(|w| (*w - middle).magnitude())
        .fold(0.0, f64::max);
    Some((middle, reach))
}

/// What `curve` sweeps about `anchor` from `from` to `to` of its own
/// parameter, or `None` where it has no closed form, exact rule or
/// enclosure here.
fn swept(
    curve: &PlanarCurve,
    from: f64,
    to: f64,
    anchor: Point2,
    halvings: u32,
    tol: Tolerances,
) -> OgeomResult<Option<Swept>> {
    let mut out = Swept::default();
    match curve {
        PlanarCurve::Trimmed(t) => {
            let (a, b) = curve.domain();
            let on = |x: f64| if t.is_reversed() { a + b - x } else { x };
            return swept(t.basis(), on(from), on(to), anchor, halvings, tol);
        }
        PlanarCurve::Line(_) => {
            let (p0, p1) = (curve.point_at(from, tol)?, curve.point_at(to, tol)?);
            out.twice = (p0 - anchor).cross(p1 - anchor);
            out.length = p0.distance(p1);
            out.terms = 1.0;
            out.hold(p0);
            out.hold(p1);
        }
        PlanarCurve::Circle(_) | PlanarCurve::Ellipse(_) => {
            let (centre, radius) = match curve {
                PlanarCurve::Circle(c) => (c.circle().centre(), c.circle().radius()),
                PlanarCurve::Ellipse(e) => (e.ellipse().centre(), e.ellipse().major_radius()),
                _ => return Ok(None),
            };
            // About its centre a conic sweeps at the constant rate
            // `(P - c) x P'`, the product of its radii signed by the way it
            // runs.
            let (p0, p1) = (curve.point_at(from, tol)?, curve.point_at(to, tol)?);
            let rate = (p0 - centre).cross(curve.d1_at(from, tol)?);
            out.twice = (centre - anchor).cross(p1 - p0) + rate * (to - from);
            out.length = radius * (to - from).abs();
            out.terms = 2.0;
            out.hold(Point2::new(centre.x - radius, centre.y - radius));
            out.hold(Point2::new(centre.x + radius, centre.y + radius));
        }
        PlanarCurve::BSpline(spline) => {
            let (lo, hi) = (from.min(to), from.max(to));
            let (start, end) = spline.knots().domain();
            if lo < start - tol.parametric() || hi > end + tol.parametric() {
                return Ok(None);
            }
            if spline.is_rational() || spline.knots().degree() > 10 {
                return Ok(enclosed(
                    curve,
                    from,
                    to,
                    anchor,
                    halvings,
                    spline.knots().degree(),
                    tol,
                ));
            }
            let control = spline.control_points();
            for w in control {
                out.hold(w.point());
            }
            out.length = control
                .windows(2)
                .map(|w| w[0].point().distance(w[1].point()))
                .sum();
            // On each knot span the integrand `(P - anchor) x P'` is a
            // polynomial of degree at most `2p - 1`, which the ten-point
            // rule integrates exactly up to degree ten.
            let (lo, hi) = (lo.max(start), hi.min(end));
            let knots = spline.knots().knots();
            let mut a = lo;
            let mut total = 0.0;
            for b in knots[knots.partition_point(|&k| k <= lo)..]
                .iter()
                .copied()
                .take_while(|&k| k < hi)
                .chain([hi])
            {
                if b <= a {
                    continue;
                }
                for (t, w) in ogeom_math::integrate::gauss_legendre_rule(a, b) {
                    total += w * (curve.point_at(t, tol)? - anchor).cross(curve.d1_at(t, tol)?);
                    out.terms += 1.0;
                }
                a = b;
            }
            out.twice = if from > to { -total } else { total };
        }
        PlanarCurve::Hyperbola(_) | PlanarCurve::Offset(_) | PlanarCurve::Trig(_) => {
            return Ok(None);
        }
    }
    Ok(Some(out))
}

/// [`swept`] for a spline read by its Bezier pieces' hulls, each halved
/// `halvings` times.
fn enclosed(
    curve: &PlanarCurve,
    from: f64,
    to: f64,
    anchor: Point2,
    halvings: u32,
    degree: usize,
    tol: Tolerances,
) -> Option<Swept> {
    let crate::trim_winding::Nets::Pieces(nets) =
        crate::trim_winding::bezier_nets(curve, from, to, ogeom_math::Vector2::ZERO, tol)
    else {
        return None;
    };
    // A line meets the piece at most `degree` times and its chord once.
    let winds = f64::from(u32::try_from(degree + 1).ok()?);
    let mut out = Swept::default();
    let mut pieces = nets;
    for _ in 0..halvings {
        pieces = pieces.iter().flat_map(|net| halved(net)).collect();
    }
    for net in &pieces {
        let (Some(head), Some(tail)) = (net.first(), net.last()) else {
            return None;
        };
        let (s, e) = (head.point(), tail.point());
        out.twice += (s - anchor).cross(e - anchor);
        out.terms += 1.0;
        let points: Vec<Point2> = net.iter().map(|w| w.point()).collect();
        out.length += points.windows(2).map(|w| w[0].distance(w[1])).sum::<f64>();
        for &p in &points {
            out.hold(p);
        }
        // The hull lies in the box the chord's direction and its normal
        // span over the control points.
        let along = e - s;
        let (x, y) = if along.magnitude() > 0.0 {
            let x = along * (1.0 / along.magnitude());
            (x, x.perpendicular())
        } else {
            (
                ogeom_math::Vector2::new(1.0, 0.0),
                ogeom_math::Vector2::new(0.0, 1.0),
            )
        };
        let (mut a0, mut a1, mut b0, mut b1) = (0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64);
        for &p in &points {
            let d = p - s;
            let (a, b) = (d.dot(x), d.dot(y));
            (a0, a1, b0, b1) = (a0.min(a), a1.max(a), b0.min(b), b1.max(b));
        }
        out.enclosure += 2.0 * winds * (a1 - a0) * (b1 - b0);
    }
    Some(out)
}

/// A Bezier net's two halves, by de Casteljau at its middle.
fn halved(net: &[Weighted<Point2>]) -> [Vec<Weighted<Point2>>; 2] {
    use ogeom_math::bspline::Blend as _;
    let mut row = net.to_vec();
    let (mut left, mut right) = (Vec::with_capacity(net.len()), Vec::with_capacity(net.len()));
    while let (Some(&head), Some(&tail)) = (row.first(), row.last()) {
        left.push(head);
        right.push(tail);
        row = row.windows(2).map(|w| w[0].lerp(w[1], 0.5)).collect();
    }
    right.reverse();
    [left, right]
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, reason = "test code")]
    use super::*;
    use ogeom_geom::BSpline2d;
    use ogeom_math::KnotVector;

    const T: Tolerances = Tolerances::millimetres();

    /// A rational quadratic quarter of a circle of radius two sweeps a
    /// quarter of its disc about its centre: twice that is `pi`, held by
    /// every enclosure, and halving the pieces tightens it.
    #[test]
    fn a_rational_arc_s_enclosure_holds_its_sector_and_tightens() {
        let r = 2.0;
        let control = [
            (r, 0.0, 1.0),
            (r, r, core::f64::consts::FRAC_1_SQRT_2),
            (0.0, r, 1.0),
        ]
        .map(|(x, y, w)| Weighted::new(Point2::new(x, y), w, T).unwrap())
        .to_vec();
        let knots = KnotVector::clamped_uniform(2, 3).unwrap();
        let arc = PlanarCurve::BSpline(BSpline2d::rational(knots, control).unwrap());
        let sector = 0.5 * r * r * core::f64::consts::FRAC_PI_2;
        let mut widths = Vec::new();
        for halvings in HALVINGS {
            for (from, to, sign) in [(0.0, 1.0, 1.0), (1.0, 0.0, -1.0)] {
                let read = swept(&arc, from, to, Point2::ORIGIN, halvings, T)
                    .unwrap()
                    .unwrap();
                assert!(
                    (read.twice - sign * 2.0 * sector).abs() <= read.enclosure,
                    "{halvings} halvings from {from}: {} +- {}",
                    read.twice,
                    read.enclosure
                );
                widths.push(read.enclosure);
            }
        }
        assert!(widths[4] < 1e-3 * widths[0], "{widths:?}");
    }

    /// A Bezier piece of degree `n` whose controls run twice round the unit
    /// circle, `exp(4 pi i k / n)`, is `(1 - t + t exp(i a))^n` for `a = 4
    /// pi / n`: it winds twice round its centre, out to the circle and in
    /// to `cos(a / 2)^n`. Twice the area it sweeps about its start is `n sin
    /// a` times the integral of `(1 - 2 (1 - cos a) t (1 - t))^(n - 1)`,
    /// summed term by term. That is more than twice the box over its
    /// controls, so only an enclosure that counts the windings holds it.
    #[test]
    fn a_piece_winding_twice_round_its_centre_is_held_by_its_enclosure() {
        let n = 100_usize;
        let nf = 100.0_f64;
        let a = 4.0 * core::f64::consts::PI / nf;
        let control = (0..=n)
            .map(|k| {
                let angle = a * f64::from(u32::try_from(k).unwrap());
                Weighted::new(Point2::new(angle.cos(), angle.sin()), 1.0, T).unwrap()
            })
            .collect();
        let knots = KnotVector::clamped_uniform(n, n + 1).unwrap();
        let piece = PlanarCurve::BSpline(BSpline2d::rational(knots, control).unwrap());
        // The sum of `C(n - 1, k) (-2 c)^k (k!)^2 / (2k + 1)!` for `c = 1 -
        // cos a`, each term from the last.
        let c = 1.0 - a.cos();
        let (mut term, mut sum) = (1.0_f64, 1.0_f64);
        for k in 0..n - 1 {
            let k = f64::from(u32::try_from(k).unwrap());
            term *= (nf - 1.0 - k) / (k + 1.0) * (-2.0 * c) * (k + 1.0) * (k + 1.0)
                / ((2.0 * k + 2.0) * (2.0 * k + 3.0));
            sum += term;
        }
        let exact = nf * a.sin() * sum;
        assert!(exact > 2.0 * 4.0, "{exact}");
        let start = Point2::new(1.0, 0.0);
        let read = swept(&piece, 0.0, 1.0, start, 0, T).unwrap().unwrap();
        assert!(
            (read.twice - exact).abs() <= read.enclosure,
            "{} +- {} against {exact}",
            read.twice,
            read.enclosure
        );
    }
}
