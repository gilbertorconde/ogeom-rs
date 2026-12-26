//! P3's general vertex blend for rounds: a three- or four-sided
//! transfinite patch through the strips' ends (ADR 0001, §4.4, as amended).
//!
//! Each side of the hole is a strip's end curve, and the strip's surface
//! its support. Its ribbon leaves the curve along a cross tangent in the
//! support's tangent plane and bends as the support does that way, so that
//! near its side it keeps to the support's own continuation to second
//! order (a straight ribbon off a strip tangent to a face crosses that
//! face). The cross tangent's ends are fixed by the corners: at the side's
//! start the previous side's tangent turned back, at its end the next
//! side's tangent, so each ribbon agrees to first order with its
//! neighbours' curves. Between them its components are cubic, their slopes
//! at each corner making the two ribbons' twists there agree in the face
//! both strips touch; only the strips' curvatures across that face, which
//! nothing mends, still differ. The patch over the triangle of
//! barycentrics `l` is Kato's blend of the ribbons,
//!
//! ```text
//! S(l) = sum_i mu_i R_i(s_i, d_i),  mu_i = prod_{j != i} d_j^2 / sum_k prod_{j != k} d_j^2,
//! ```
//!
//! with `d_i = l_{i+2}` (nought on side `i`) and `s_i = l_{i+1} / (l_i + l_{i+1})`
//! the side's parameter. Near side `i` every other weight falls as `d_i^2`,
//! so `S = R_i + O(d_i^2)`: the patch takes each side's curve and its cross
//! tangent, so it is tangent to the support all along the side, however
//! the supports' twists at a corner disagree. This is what a least-squares
//! fill through such corners cannot do. Four sides blend over the unit
//! square with `d = (v, 1 - u, 1 - v, u)` and `s = (u, v, 1 - u, 1 - v)`,
//! their distances cubed in the weights: at a corner the two ribbons of the
//! sides not meeting there stand off it, and squared their weights let
//! that enter the patch at second order, where the two ribbons meeting
//! there keep to their strips and so to the faces those touch (at a
//! pyramid's apex the exact patch stood past a face beside a corner);
//! cubed, it enters at third. Five or more sides blend over the regular
//! polygon with as many corners, `d_i = 1 - l_i - l_{i+1}` and
//! `s_i = l_{i+1} / (l_i + l_{i+1})` from its Wachspress coordinates `l`
//! (for a triangle and a square these are the formulas above), their
//! distances to the fourth: a setback corner's face trims are planar
//! sides, whose ribbons are their faces' planes running on past the
//! corner's other faces, and cubed those entered beside a neighbouring
//! trim at second order, the exact patch standing 2e-4 past its face. A
//! setback corner's opening ([`setback_patch`]) takes them to the sixth:
//! to the fourth they still entered at third order across the middle of a
//! trim set back far beyond the radius, the patch standing past its face
//! there (1e-3 at a cube's corner of radius 1 set back 9); to the sixth
//! they enter at fifth.
//!
//! The patch is not a tensor product, so the face carries it interpolated:
//! a clamped bicubic B-spline taking it at [`NET`] by [`NET`] points of the
//! unit square, and its derivatives across the square's sides at each,
//! three sides' square mapped onto the triangle with its third corner as a
//! pole, four sides' square taken as it is. Five or more sides' polygon is
//! cut from its centre into a triangle on each side, each carried on its own
//! face as three sides' are, its pole at the centre; neighbours take the
//! line between them from the same points and derivatives along it, so
//! they share it exactly, and the derivatives across it and at the centre
//! come from the one exact patch. A patch that misses the bands' fit
//! target on its net is fitted again on finer ones, whatever its sides.
//! A setback corner's patch is built in coordinates relative to its
//! vertex and moved back, as a signed corner's is: the differences its
//! derivatives are read by, and its net's points crowding towards the
//! centre, are spoiled by the rounding of coordinates far from the origin
//! (a cube's corner moved ten thousand away missed the angle target by
//! twice). What the interpolated surface
//! achieves is measured on it, never assumed from the exact patch: its gap
//! to each side's curve, its angle to each side's support, and how far it
//! stands from the exact patch inside.
//!
//! A side may run over several edges, each on its own support (an S side:
//! a convex round's end running on tangent into a concave one's, the two
//! bending opposite ways); its normal's sign is carried across each join,
//! and its bend eased across it. Four sides whose second and fourth sides
//! each make such a join at one `v` are fitted as two faces split along
//! that line, which one smooth surface cannot follow, on a finer net.
//! Four sides' weights read each distance in the hole's extent across it
//! (the mean length of the two sides it runs between, to the fourth), so
//! a long hole's short sides reach only near their own ends: their ribbons,
//! carried half the hole's length, are not the surface there. Each cross
//! tangent's part into the hole is lifted at its side's middle to the
//! distance across to the opposite side, so the two meet rather than
//! overshoot, and a corner's slope reaches along its side only as far as
//! lowers that part by a quarter at most, so the patch never folds over
//! its side; on a square-like hole both leave the patch as it was.

use ogeom_core::{OgeomResult, Tolerance, Tolerances, ogeom_bail};
use ogeom_geom::{
    BSpline2d, BSplineSurface, Curve, Curve3d as _, Surface as _, SurfaceGeometry,
    Transformable as _,
};
use ogeom_math::{ControlGrid, KnotVector, Point, Point2, Transform, Vector};
use ogeom_topo::{EdgeData, Location, Model, Shape};

mod cap;
pub(crate) use cap::Cap;
mod seat;
pub(crate) use seat::Wall;

/// The interpolation points along each direction of the unit square.
pub(crate) const NET: usize = 33;

/// One side of a hole: an edge's curve walked from one corner
/// to the next, and the surface the patch meets tangent along it.
#[derive(Debug, Clone)]
pub(crate) struct HoleSide {
    /// The edge, as a node (its own orientation forward).
    pub edge: Shape,
    /// The edge's curve, and the range of it the edge covers.
    pub curve: Curve,
    /// The range the edge covers.
    pub range: (f64, f64),
    /// Whether the walk runs with the curve's parameter.
    pub forward: bool,
    /// The surface across the side.
    pub support: SurfaceGeometry,
    /// Where the side runs over more than one edge (an S side, a strip's
    /// end running on into another's through a point both are tangent at):
    /// each edge in the walk's order with its own surface, and `curve` the
    /// whole side's; empty for a side of one edge, `edge` and `support`.
    pub pieces: Vec<SidePiece>,
}

/// One edge of a side running over several.
#[derive(Debug, Clone)]
pub(crate) struct SidePiece {
    /// The edge, as a node (its own orientation forward).
    pub edge: Shape,
    /// The range of its own curve it covers.
    pub range: (f64, f64),
    /// Whether the walk runs with its own curve's parameter.
    pub forward: bool,
    /// Where along the side it starts and ends, between nought and one.
    pub along: (f64, f64),
    /// The surface across it.
    pub support: SurfaceGeometry,
}

/// An edge of a side: the edge, its own range, whether the walk runs with
/// it, and where along the side it starts and ends.
type SideEdge = (Shape, (f64, f64), bool, (f64, f64));

/// How far either side of a join of two pieces on different surfaces the
/// ribbon's bend is carried from the one's to the other's, along the side.
const JOIN_REACH: f64 = 0.05;

impl HoleSide {
    /// The surface across the side at `s` along it.
    fn support_at(&self, s: f64) -> &SurfaceGeometry {
        self.pieces
            .iter()
            .find(|p| s <= p.along.1)
            .or(self.pieces.last())
            .map_or(&self.support, |p| &p.support)
    }

    /// Whether the side runs from one kind of surface onto another.
    fn bends(&self) -> bool {
        self.pieces.windows(2).any(|w| {
            core::mem::discriminant(&w[0].support) != core::mem::discriminant(&w[1].support)
        })
    }

    /// The side's edges in the walk's order: each with its own range,
    /// whether the walk runs with it, and where along the side it stands.
    fn edges(&self) -> Vec<SideEdge> {
        if self.pieces.is_empty() {
            return vec![(self.edge.clone(), self.range, self.forward, (0.0, 1.0))];
        }
        self.pieces
            .iter()
            .map(|p| (p.edge.clone(), p.range, p.forward, p.along))
            .collect()
    }
}

/// A side's ribbon: its curve over `[0, 1]` and its cross tangent.
#[derive(Debug, Clone)]
struct Ribbon {
    side: HoleSide,
    /// Into the hole, the support's tangent plane's direction square to
    /// the curve, as `+1` or `-1` times `normal x tangent`.
    sign: f64,
    /// The cross tangent's components along the curve's tangent and the
    /// direction into the hole, at the side's start and end.
    ends: [(f64, f64); 2],
    /// Those components' derivatives in `s` at the side's start and end.
    slopes: [(f64, f64); 2],
    /// How far along the side from each corner its slope reaches: the whole
    /// side, or, where the slopes carried over it turn the cross tangent's
    /// part into the hole back out between the corners (a long side between
    /// sharply turning corners, the patch folding over its side), as far as
    /// lowers that part by a quarter at most.
    reach: [f64; 2],
    /// For a side of four, how far the part into the hole is lowered at the
    /// side's middle, by a bump nought with its slope at both corners, where
    /// it reaches past the opposite side there: to that distance, so the two
    /// sides' ribbons meet across a long hole rather than overshoot (a short
    /// side's speed at the corners, carried along, can be far more).
    lift: f64,
    /// Each piece's normal's sign, where the side runs over several: each
    /// turned to agree with the last's at their join (a convex round's
    /// normal faces out of the solid, a concave one's torus's into it).
    turns: Vec<f64>,
    /// A point side: a corner whose two sides' tangent planes differ (a
    /// crease ending in the patch) opened into a side of no length.
    fan: Option<Fan>,
    /// The normal curvature added to the support's across the side at its
    /// start and end, carried between them by a cubic of no slope at
    /// either: at each corner the neighbour's curve's own less the
    /// support's in its direction, so the ribbon bends there as the curve
    /// it runs onto does. Nought but on a setback corner's opening.
    corner_bends: [f64; 2],
    /// What carries the curve's start and end onto the corners it shares
    /// with its neighbours, added along the side in proportion: nought but
    /// on a setback corner's opening (see [`close_corners`]).
    closing: [Vector; 2],
}

/// A point side's ribbon: the point, and its cross tangent turning from
/// back along the side before (`d[0]`) to on along the side after
/// (`d[1]`), its rates there (`v`) each in that side's support's tangent
/// plane, so the patch's tangent plane turns from the one to the other
/// round the point.
#[derive(Debug, Clone, Copy)]
struct Fan {
    at: Point,
    d: [Vector; 2],
    v: [Vector; 2],
}

/// How far two sides' tangent planes at their corner may stand apart and
/// still meet there: past it the corner is opened into a point side.
const FAN_ANGLE: f64 = 1e-2;

impl Ribbon {
    fn parameter(&self, s: f64) -> f64 {
        let (a, b) = self.side.range;
        if self.side.forward {
            a + (b - a) * s
        } else {
            b - (b - a) * s
        }
    }

    fn point(&self, s: f64, tol: Tolerances) -> OgeomResult<Point> {
        if let Some(fan) = &self.fan {
            return Ok(fan.at);
        }
        let [a, b] = self.closing;
        Ok(self.side.curve.point_at(self.parameter(s), tol)? + a * (1.0 - s) + b * s)
    }

    /// The curve's second derivative in `s`.
    fn acceleration(&self, s: f64, tol: Tolerances) -> OgeomResult<Vector> {
        if self.fan.is_some() {
            return Ok(Vector::ZERO);
        }
        let (a, b) = self.side.range;
        let d = self.side.curve.derivatives_at(self.parameter(s), 2, tol)?;
        Ok(d[2] * ((b - a) * (b - a)))
    }

    /// The curve's derivative in `s`.
    fn tangent(&self, s: f64, tol: Tolerances) -> OgeomResult<Vector> {
        if self.fan.is_some() {
            return Ok(Vector::ZERO);
        }
        let (a, b) = self.side.range;
        let scale = if self.side.forward { b - a } else { a - b };
        let [start, end] = self.closing;
        Ok(self.side.curve.d1_at(self.parameter(s), tol)? * scale + (end - start))
    }

    /// The unit tangent and the unit direction into the hole in the
    /// support's tangent plane, the latter of sign `sign`.
    fn frame(&self, s: f64, sign: f64, tol: Tolerances) -> OgeomResult<(Vector, Vector)> {
        if self.fan.is_some() {
            ogeom_bail!(Construction, "a point side has no frame");
        }
        let p = self.point(s, tol)?;
        let t = self.tangent(s, tol)?.normalized(tol)?;
        let n = support_normal(self.side.support_at(s), p, tol)? * self.turn(s);
        let across = n.cross(t).normalized(tol)? * sign;
        Ok((t, across))
    }

    /// The cross tangent's part into the hole at `s`, as [`Ribbon::cross`]
    /// carries it, without the bump of a side of four.
    fn inward(&self, s: f64) -> f64 {
        let [(_, b0), (_, b1)] = self.ends;
        let [(_, db0), (_, db1)] = self.slopes;
        let h = self.hermite(s);
        h[0] * b0 + h[1] * db0 + h[2] * b1 + h[3] * db1
    }

    /// The four bases [`Ribbon::cross`] carries the components with: the
    /// cubic Hermite values', and the slopes' over their reach.
    fn hermite(&self, s: f64) -> [f64; 4] {
        let (s2, s3) = (s * s, s * s * s);
        // A slope's basis `x (1 - x)^2` over its reach from its corner: its
        // value nought and its slope one there, both nought where it ends.
        let slope = |x: f64, reach: f64| {
            let x = x / reach;
            if x < 1.0 {
                reach * x * (1.0 - x) * (1.0 - x)
            } else {
                0.0
            }
        };
        [
            2.0 * s3 - 3.0 * s2 + 1.0,
            slope(s, self.reach[0]),
            -2.0 * s3 + 3.0 * s2,
            -slope(1.0 - s, self.reach[1]),
        ]
    }

    /// The cross tangent at `s`: its components carried between the
    /// corners' by cubic Hermite interpolation of their values and slopes,
    /// in the frame there.
    fn cross(&self, s: f64, tol: Tolerances) -> OgeomResult<Vector> {
        if let Some(fan) = &self.fan {
            let (s2, s3) = (s * s, s * s * s);
            return Ok(fan.d[0] * (2.0 * s3 - 3.0 * s2 + 1.0)
                + fan.v[0] * (s3 - 2.0 * s2 + s)
                + fan.d[1] * (-2.0 * s3 + 3.0 * s2)
                + fan.v[1] * (s3 - s2));
        }
        let (t, across) = self.frame(s, self.sign, tol)?;
        let [(a0, _), (a1, _)] = self.ends;
        let [(da0, _), (da1, _)] = self.slopes;
        let h = self.hermite(s);
        let along = h[0] * a0 + h[1] * da0 + h[2] * a1 + h[3] * da1;
        let bump = 16.0 * s * s * (1.0 - s) * (1.0 - s);
        let into = self.inward(s) + bump * self.lift;
        Ok(t * along + across * into)
    }

    /// The ribbon `d` across from the side at `s`: off the curve along the
    /// cross tangent, bending as the support does that way, so that near
    /// its side it keeps to the support's own continuation to second
    /// order.
    fn at(&self, s: f64, d: f64, tol: Tolerances) -> OgeomResult<Point> {
        if self.fan.is_some() {
            return Ok(self.point(s, tol)? + self.cross(s, tol)? * d);
        }
        let p = self.point(s, tol)?;
        let t = self.cross(s, tol)?;
        let bend = self.bend(s, p, t, tol)?;
        Ok(p + t * d + bend * (0.5 * d * d))
    }

    /// The sign [`Ribbon::turns`] gives the piece at `s`.
    fn turn(&self, s: f64) -> f64 {
        self.side
            .pieces
            .iter()
            .position(|p| s <= p.along.1)
            .or_else(|| self.side.pieces.len().checked_sub(1))
            .and_then(|k| self.turns.get(k).copied())
            .unwrap_or(1.0)
    }

    /// How the ribbon bends at `s`, from `p` along `t`: as the support does,
    /// and within [`JOIN_REACH`] of a join of two pieces on different
    /// surfaces carried evenly from the one's bend to the other's, so the
    /// ribbon holds together across it.
    fn bend(&self, s: f64, p: Point, t: Vector, tol: Tolerances) -> OgeomResult<Vector> {
        let support = self.own_bend(s, p, t, tol)?;
        let [k0, k1] = self.corner_bends;
        if k0 == 0.0 && k1 == 0.0 {
            return Ok(support);
        }
        let x = 1.0 - s;
        let kappa =
            k0 * (2.0 * s * s * s - 3.0 * s * s + 1.0) + k1 * (2.0 * x * x * x - 3.0 * x * x + 1.0);
        let n = support_normal(self.side.support_at(s), p, tol)?;
        Ok(support + n * (kappa * t.dot(t)))
    }

    /// The support's own bend at `s` along `t`: as [`Ribbon::bend`] without
    /// [`Ribbon::corner_bends`].
    fn own_bend(&self, s: f64, p: Point, t: Vector, tol: Tolerances) -> OgeomResult<Vector> {
        for pair in self.side.pieces.windows(2) {
            let at = pair[0].along.1;
            if (s - at).abs() < JOIN_REACH {
                let x = (s - at + JOIN_REACH) / (2.0 * JOIN_REACH);
                let w = x * x * (3.0 - 2.0 * x);
                let (a, b) = (
                    support_bend(&pair[0].support, p, t, tol)?,
                    support_bend(&pair[1].support, p, t, tol)?,
                );
                return Ok(a * (1.0 - w) + b * w);
            }
        }
        support_bend(self.side.support_at(s), p, t, tol)
    }

    /// The derivative in `s` of the frame's two directions, by differences
    /// a hundred-thousandth apart, to second order (one-sided at the ends).
    fn frame_rate(&self, s: f64, tol: Tolerances) -> OgeomResult<(Vector, Vector)> {
        let h = 1e-5;
        let at = |x: f64| self.frame(x, self.sign, tol);
        let (steps, scale) = if s <= 0.0 {
            ([0.0, h, 2.0 * h], 1.0)
        } else {
            ([1.0, 1.0 - h, 1.0 - 2.0 * h], -1.0)
        };
        let (f0, f1, f2) = (at(steps[0])?, at(steps[1])?, at(steps[2])?);
        let d = |a: Vector, b: Vector, c: Vector| (b * 4.0 - a * 3.0 - c) * (scale / (2.0 * h));
        Ok((d(f0.0, f1.0, f2.0), d(f0.1, f1.1, f2.1)))
    }
}

/// Where a ribbon's part into the hole, carried with its slopes over the
/// whole side, turns back out of the hole between the corners (the patch
/// folding over its side), each slope reaches only as far as its basis,
/// lowering the part by at most 4/27 of its reach times the slope, takes a
/// quarter of it off.
fn limit_reach(ribbons: &mut [Ribbon]) {
    for r in ribbons {
        if r.fan.is_some() {
            continue;
        }
        r.reach = [1.0; 2];
        let (b0, b1) = (r.ends[0].1, r.ends[1].1);
        let mut folds = false;
        for i in 1..32 {
            let s = f64::from(i) / 32.0;
            let (s2, s3) = (s * s, s * s * s);
            let into = (2.0 * s3 - 3.0 * s2 + 1.0) * b0
                + (s3 - 2.0 * s2 + s) * r.slopes[0].1
                + (-2.0 * s3 + 3.0 * s2) * b1
                + (s3 - s2) * r.slopes[1].1;
            if into * b0.signum() < 0.0 && b0 * b1 > 0.0 {
                folds = true;
            }
        }
        if !folds {
            continue;
        }
        for k in 0..2 {
            let (into, rate) = (r.ends[k].1.abs(), r.slopes[k].1.abs());
            if rate > 0.0 {
                r.reach[k] = (27.0 / 16.0 * into / rate).min(1.0);
            }
        }
    }
}

/// The point side opening the corner where `before` ends and `after` starts,
/// where their supports' tangent planes there stand more than [`FAN_ANGLE`]
/// apart; `None` where they meet.
///
/// # Errors
///
/// As reading the supports' normals.
fn fan_between(
    before: &Ribbon,
    after: &Ribbon,
    middle: Point,
    tol: Tolerances,
) -> OgeomResult<Option<Fan>> {
    if before.fan.is_some() || after.fan.is_some() {
        return Ok(None);
    }
    // Only a crease running into the patch along a straight side (an edge
    // left sharp between the corners): two strips' ends meeting at a corner
    // on the sharp edge itself the blend takes as it is, its tangent plane
    // there between theirs.
    if !matches!(before.side.curve, Curve::Line(_)) && !matches!(after.side.curve, Curve::Line(_)) {
        return Ok(None);
    }
    let at = before.point(1.0, tol)?;
    let (a, b) = (
        support_normal(before.side.support_at(1.0), at, tol)?,
        support_normal(after.side.support_at(0.0), at, tol)?,
    );
    if a.cross(b).magnitude().min(1.0).asin() <= FAN_ANGLE {
        return Ok(None);
    }
    let (d0, d1) = (-before.tangent(1.0, tol)?, after.tangent(0.0, tol)?);
    // Each end's rate in its side's tangent plane, square to that end's
    // direction, of the turn's size, so the fan leaves `d0` and reaches
    // `d1` from inside the hole (toward its middle).
    let size = (d1 - d0).magnitude();
    let inward = |n: Vector, d: Vector| -> OgeomResult<Vector> {
        let w = n.cross(d).normalized(tol)?;
        Ok(if w.dot(middle - at) >= 0.0 { w } else { -w })
    };
    let (w0, w1) = (inward(a, d0)?, inward(b, d1)?);
    Ok(Some(Fan {
        at,
        d: [d0, d1],
        v: [w0 * size, -w1 * size],
    }))
}

/// How a curve on `support` through `p` with velocity `t` (tangent to it)
/// accelerates across it: the normal curvature in `t`'s direction times
/// `|t|^2`, toward the side the support curves to. A plane does not.
fn support_bend(
    support: &SurfaceGeometry,
    p: Point,
    t: Vector,
    tol: Tolerances,
) -> OgeomResult<Vector> {
    match support {
        SurfaceGeometry::Plane(_) => Ok(Vector::ZERO),
        SurfaceGeometry::Cylinder(c) => {
            let frame = c.cylinder().frame();
            let z = frame.z().vector();
            let off = p - frame.origin();
            let radial = (off - z * off.dot(z)).normalized(tol)?;
            let round = t.dot(t) - t.dot(z).powi(2);
            Ok(radial * (-round / c.cylinder().radius()))
        }
        SurfaceGeometry::Sphere(sp) => {
            let radial = (p - sp.sphere().frame().origin()).normalized(tol)?;
            Ok(radial * (-t.dot(t) / sp.sphere().radius()))
        }
        SurfaceGeometry::Torus(to) => {
            // Off the tube's core: the meridian's curvature is the tube's,
            // the parallel's `cos phi / (R + a cos phi)`, `phi` the angle
            // round the tube from the outer equator.
            let torus = to.torus();
            let frame = torus.frame();
            let (o, z) = (frame.origin(), frame.z().vector());
            let (big, small) = (torus.major_radius(), torus.minor_radius());
            let off = p - o;
            let radial = (off - z * off.dot(z)).normalized(tol)?;
            let core = o + radial * big;
            let out = (p - core).normalized(tol)?;
            let cos_phi = out.dot(radial);
            let parallel = z.cross(radial);
            let meridian = out.cross(parallel);
            let (tm, tp) = (t.dot(meridian), t.dot(parallel));
            let bend = tm * tm / small + tp * tp * cos_phi / small.mul_add(cos_phi, big);
            Ok(out * -bend)
        }
        // Any other surface (a spline, an extruded conic): the second
        // fundamental form in `t`'s direction, `t` written in the chart's
        // tangents, its normal part of the second derivatives.
        _ => {
            let foot = ogeom_geom::project::project_on_surface(support, p, 16, tol)?;
            let (u, v) = foot.parameters;
            let (su, sv) = ogeom_geom::Surface::d1_at(support, u, v, tol)?;
            let (suu, suv, svv) = ogeom_geom::Surface::d2_at(support, u, v, tol)?;
            let n = su.cross(sv).normalized(tol)?;
            let (e, f, g) = (su.dot(su), su.dot(sv), sv.dot(sv));
            let det = e * g - f * f;
            if det.abs() <= f64::EPSILON {
                ogeom_bail!(
                    Construction,
                    "a vertex patch's side runs where its support's chart folds"
                );
            }
            let (tu, tv) = (t.dot(su), t.dot(sv));
            let a = (g * tu - f * tv) / det;
            let b = (e * tv - f * tu) / det;
            let second = (suu * (a * a) + suv * (2.0 * a * b) + svv * (b * b)).dot(n);
            Ok(n * second)
        }
    }
}

/// The unit normal of `support` at `p`, a point on it, up to sign.
fn support_normal(support: &SurfaceGeometry, p: Point, tol: Tolerances) -> OgeomResult<Vector> {
    match support {
        SurfaceGeometry::Plane(plane) => Ok(plane.plane().normal().vector()),
        SurfaceGeometry::Cylinder(c) => {
            let frame = c.cylinder().frame();
            let off = p - frame.origin();
            let z = frame.z().vector();
            (off - z * off.dot(z)).normalized(tol)
        }
        SurfaceGeometry::Sphere(s) => (p - s.sphere().frame().origin()).normalized(tol),
        SurfaceGeometry::Cone(c) => {
            // Off the axis, leaning back against the cone's opening.
            let cone = c.cone();
            let frame = cone.frame();
            let off = p - frame.origin();
            let z = frame.z().vector();
            let radial = (off - z * off.dot(z)).normalized(tol)?;
            (radial - z * cone.half_angle().tan()).normalized(tol)
        }
        SurfaceGeometry::Torus(to) => {
            let torus = to.torus();
            let frame = torus.frame();
            let (o, z) = (frame.origin(), frame.z().vector());
            let off = p - o;
            let radial = (off - z * off.dot(z)).normalized(tol)?;
            (p - (o + radial * torus.major_radius())).normalized(tol)
        }
        // Any other surface: its chart's normal at the foot of `p`.
        _ => {
            let foot = ogeom_geom::project::project_on_surface(support, p, 16, tol)?;
            let (u, v) = foot.parameters;
            let (du, dv) = ogeom_geom::Surface::d1_at(support, u, v, tol)?;
            du.cross(dv).normalized(tol)
        }
    }
}

/// The exact patch over a hole of three sides or more: Kato's blend of its
/// sides' ribbons, or, over four sides or more, the corners blended by the
/// polygon's Wachspress coordinates ([`corner_patch_through_corners`]).
#[derive(Debug, Clone)]
pub(crate) struct Transfinite {
    ribbons: Vec<Ribbon>,
    /// The hole's corners, where the patch is their Wachspress blend.
    through: Option<Vec<Point>>,
    /// For four sides, the hole's extent along the square's `u` and `v`:
    /// the mean length of the first and third sides, and of the second and
    /// fourth.
    extent: [f64; 2],
    /// For five sides or more, the power of the distances in the weights.
    power: i32,
    /// For a setback corner's opening, the polygon its ribbons and weights
    /// read their coordinates on, each point of the regular polygon carried
    /// there by Wachspress's coordinates.
    shaped: Option<Shaped>,
}

/// The convex polygon a setback corner's opening blends over: inscribed in
/// the unit circle, its sides in proportion to the opening's sides'
/// lengths. Side `i` runs from corner `i` to corner `i + 1`.
///
/// The patch's sectors stay on the regular polygon, one per side, each
/// point of it carried onto this one by its Wachspress coordinates (which
/// map one convex polygon onto another one to one, each side onto its
/// side in proportion). There the ribbons and the weights read this
/// polygon's coordinates. On the regular polygon every side reaches as
/// far into the hole as every other, so the plane of a short face trim
/// beside a long band end closes as much of it as the band does and dents
/// the patch; here a side's reach into the hole grows with its length. On side
/// `i + 1` the distance `1 - l_i - l_{i+1}` reads `s_{i+1}`, the parameter
/// along it, on any convex polygon, so neighbouring ribbons still agree at
/// their corners whatever the polygon's angles.
#[derive(Debug, Clone)]
struct Shaped {
    corners: Vec<Point2>,
    /// At each corner, twice the area of the triangle it makes with its
    /// two neighbours: Wachspress's constant factor there, `l_i l_{i-1}`
    /// times its angle's sine.
    spans: Vec<f64>,
}

impl Shaped {
    /// The polygon inscribed in a circle whose sides are in proportion to
    /// `lengths`, all positive, scaled into the unit circle. It exists and is
    /// unique for any lengths whose longest is shorter than the others
    /// together; a side so long that the circle's centre would fall outside
    /// the polygon is shortened until the centre lies on it, the side then a
    /// diameter, so the polygon never flattens. Its sides turned round, or
    /// walked the other way, give the same polygon turned or mirrored.
    fn inscribed(lengths: &[f64]) -> OgeomResult<Self> {
        let n = lengths.len();
        if n < 3 || lengths.iter().any(|l| !(l.is_finite() && *l > 0.0)) {
            ogeom_bail!(
                Construction,
                "a setback corner's opening has a side of no length"
            );
        }
        // Summed in one order whatever side the walk starts at.
        let mut sorted = lengths.to_vec();
        sorted.sort_by(f64::total_cmp);
        let longest = sorted[n - 1];
        let turn = |r: f64, of: &[f64]| -> f64 {
            of.iter()
                .map(|l| 2.0 * (l / (2.0 * r)).min(1.0).asin())
                .sum::<f64>()
        };
        // The radius at which `of` subtends `angle`, between `low` (where it
        // subtends more) and the radius where it subtends less.
        let radius = |of: &[f64], angle: f64, low: f64| -> f64 {
            let mut lo = low;
            let mut hi = of.iter().sum::<f64>();
            for _ in 0..200 {
                let mid = 0.5 * (lo + hi);
                if mid <= lo || mid >= hi {
                    break;
                }
                if turn(mid, of) > angle {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            0.5 * (lo + hi)
        };
        let tau = core::f64::consts::TAU;
        let mut lengths = lengths.to_vec();
        let r = if turn(0.5 * longest, &sorted) >= tau {
            radius(&sorted, tau, 0.5 * longest)
        } else {
            // The others alone subtend half the circle at the radius sought.
            let others = &sorted[..n - 1];
            let low = 0.5 * others[n - 2];
            let r = radius(others, core::f64::consts::PI, low);
            let k = lengths
                .iter()
                .position(|l| *l == longest)
                .unwrap_or_default();
            lengths[k] = 2.0 * r;
            r
        };
        let mut at = 0.0f64;
        let mut corners = Vec::with_capacity(n);
        for l in &lengths {
            corners.push(Point2::new(at.cos(), at.sin()));
            at += 2.0 * (l / (2.0 * r)).min(1.0).asin();
        }
        let spans: Vec<f64> = (0..n)
            .map(|k| {
                let (a, b, c) = (corners[(k + n - 1) % n], corners[k], corners[(k + 1) % n]);
                (b.x - a.x) * (c.y - b.y) - (b.y - a.y) * (c.x - b.x)
            })
            .collect();
        if spans.iter().any(|s| s.is_nan() || *s <= 0.0) {
            ogeom_bail!(Construction, "a setback corner's polygon is not convex");
        }
        Ok(Self { corners, spans })
    }
}

/// Wachspress's coordinates of `p` in the convex polygon `corners`: each
/// corner's constant factor (`factors`, all one on a regular polygon) times
/// the product of the areas `p` makes with the sides not meeting at it,
/// normalised.
fn wachspress(corners: &[Point2], factors: Option<&[f64]>, p: Point2) -> Vec<f64> {
    let n = corners.len();
    // Twice the area of the triangle `p` makes with side `j`: nought on that
    // side, positive inside.
    let areas: Vec<f64> = (0..n)
        .map(|j| {
            let (a, b) = (corners[j], corners[(j + 1) % n]);
            ((a.x - p.x) * (b.y - p.y) - (a.y - p.y) * (b.x - p.x)).max(0.0)
        })
        .collect();
    let mut l: Vec<f64> = (0..n)
        .map(|i| {
            factors.map_or(1.0, |f| f[i])
                * (0..n)
                    .filter(|j| *j != i && *j != (i + n - 1) % n)
                    .map(|j| areas[j])
                    .product::<f64>()
        })
        .collect();
    let sum: f64 = l.iter().sum();
    for x in &mut l {
        *x /= sum;
    }
    l
}

impl Transfinite {
    /// The patch over the hole `sides`, walked corner to corner, each side
    /// ending where the next starts.
    ///
    /// # Errors
    ///
    /// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction)
    /// where there are fewer than three sides, the sides do not close, or a
    /// support's normal cannot be read.
    pub(crate) fn new(sides: &[HoleSide], tol: Tolerances) -> OgeomResult<Self> {
        Self::opening(sides, false, tol)
    }

    /// [`Transfinite::new`], each corner whose two sides' tangent planes
    /// stand apart opened into a point side where `open`.
    ///
    /// # Errors
    ///
    /// As [`Transfinite::new`].
    fn opening(sides: &[HoleSide], open: bool, tol: Tolerances) -> OgeomResult<Self> {
        let n = sides.len();
        if n < 3 {
            ogeom_bail!(
                Construction,
                "a vertex patch takes three sides or more, not {n}"
            );
        }
        let mut ribbons: Vec<Ribbon> = sides
            .iter()
            .map(|side| Ribbon {
                side: side.clone(),
                sign: 1.0,
                ends: [(0.0, 0.0); 2],
                slopes: [(0.0, 0.0); 2],
                reach: [1.0; 2],
                lift: 0.0,
                turns: Vec::new(),
                fan: None,
                corner_bends: [0.0; 2],
                closing: [Vector::ZERO; 2],
            })
            .collect();
        for r in &mut ribbons {
            let mut turns = Vec::with_capacity(r.side.pieces.len());
            for (k, piece) in r.side.pieces.iter().enumerate() {
                if k == 0 {
                    turns.push(1.0);
                    continue;
                }
                let at = r.point(piece.along.0, tol)?;
                let before = support_normal(&r.side.pieces[k - 1].support, at, tol)?;
                let after = support_normal(&piece.support, at, tol)?;
                turns.push(turns[k - 1] * before.dot(after).signum());
            }
            r.turns = turns;
        }
        let reach = tol.confusion() * 100.0;
        for i in 0..n {
            let next = (i + 1) % n;
            if ribbons[i]
                .point(1.0, tol)?
                .distance(ribbons[next].point(0.0, tol)?)
                > reach
            {
                ogeom_bail!(Construction, "a vertex patch's sides do not close");
            }
        }
        // A corner whose two sides' tangent planes stand apart is opened
        // into a point side between them.
        let mut middle = Vector::ZERO;
        for r in &ribbons {
            middle += r.point(0.5, tol)?.to_vector();
        }
        #[expect(clippy::cast_precision_loss, reason = "a few sides")]
        let middle = Point::from_vector(middle / n as f64);
        let mut opened: Vec<Ribbon> = Vec::with_capacity(n + 1);
        for i in 0..n {
            let next = (i + 1) % n;
            opened.push(ribbons[i].clone());
            if !open {
                continue;
            }
            if let Some(fan) = fan_between(&ribbons[i], &ribbons[next], middle, tol)? {
                let mut point = ribbons[i].clone();
                point.fan = Some(fan);
                opened.push(point);
            }
        }
        let mut ribbons = opened;
        let n = ribbons.len();
        // The hole's middle, for each side's way into it: read at the
        // side's middle, not at a corner, where the hole may turn straight
        // on and its cross tangent run along the side.
        let mut middle = Vector::ZERO;
        for r in &ribbons {
            middle += r.point(0.0, tol)?.to_vector();
        }
        #[expect(clippy::cast_precision_loss, reason = "three or four sides")]
        let middle = Point::from_vector(middle / n as f64);
        for i in 0..n {
            if ribbons[i].fan.is_some() {
                continue;
            }
            let (prev, next) = ((i + n - 1) % n, (i + 1) % n);
            let start = -ribbons[prev].tangent(1.0, tol)?;
            let end = ribbons[next].tangent(0.0, tol)?;
            let (_, inward) = ribbons[i].frame(0.5, 1.0, tol)?;
            let towards = middle - ribbons[i].point(0.5, tol)?;
            let sign = if inward.dot(towards) >= 0.0 {
                1.0
            } else {
                -1.0
            };
            let (t0, across0) = ribbons[i].frame(0.0, sign, tol)?;
            let (t1, across1) = ribbons[i].frame(1.0, sign, tol)?;
            ribbons[i].sign = sign;
            ribbons[i].ends = [
                (start.dot(t0), start.dot(across0)),
                (end.dot(t1), end.dot(across1)),
            ];
        }
        // The twists at each corner, from the side ending there and the side
        // starting there, agree in the face both strips touch: with `a`
        // along the next side and `b` back along this one, the patch's
        // mixed derivative is `-T_i'(1)` by one ribbon and `T_{i+1}'(0)` by
        // the other. Their parts in the face are the components' slopes and
        // the frames' turning; the slopes take half each of what the
        // turning leaves. What remains is the two strips' curvatures across
        // the face, which no slope mends.
        for i in 0..n {
            let next = (i + 1) % n;
            if ribbons[i].fan.is_some() || ribbons[next].fan.is_some() {
                continue;
            }
            let (t_end, across_end) = ribbons[i].frame(1.0, ribbons[i].sign, tol)?;
            let (t_start, across_start) = ribbons[next].frame(0.0, ribbons[next].sign, tol)?;
            let turning = |r: &Ribbon, k: usize, rate: (Vector, Vector)| {
                let (a, b) = r.ends[k];
                rate.0 * a + rate.1 * b
            };
            let q = turning(&ribbons[i], 1, ribbons[i].frame_rate(1.0, tol)?)
                + turning(&ribbons[next], 0, ribbons[next].frame_rate(0.0, tol)?);
            let normal = t_end.cross(across_end).normalized(tol)?;
            let in_face = q - normal * normal.dot(q);
            let half = in_face * -0.5;
            ribbons[i].slopes[1] = (half.dot(t_end), half.dot(across_end));
            ribbons[next].slopes[0] = (half.dot(t_start), half.dot(across_start));
        }
        limit_reach(&mut ribbons);
        if n == 4 {
            for i in 0..4 {
                let r = &ribbons[i];
                if r.fan.is_some() || ribbons[(i + 2) % 4].fan.is_some() {
                    continue;
                }
                let (_, across) = r.frame(0.5, r.sign, tol)?;
                let opposite = ribbons[(i + 2) % 4].point(0.5, tol)?;
                let wanted = (opposite - r.point(0.5, tol)?).dot(across);
                let into = r.cross(0.5, tol)?.dot(across);
                if wanted > 0.0 && into > wanted {
                    ribbons[i].lift = wanted - into;
                }
            }
        }
        let mut extent = [1.0; 2];
        if n == 4 {
            let mut lengths = [0.0; 4];
            for (length, r) in lengths.iter_mut().zip(&ribbons) {
                let mut last = r.point(0.0, tol)?;
                for k in 1..=16 {
                    let p = r.point(f64::from(k) / 16.0, tol)?;
                    *length += p.distance(last);
                    last = p;
                }
            }
            extent = [
                0.5 * (lengths[0] + lengths[2]),
                0.5 * (lengths[1] + lengths[3]),
            ];
        }
        Ok(Self {
            ribbons,
            through: None,
            extent,
            power: FOURTH,
            shaped: None,
        })
    }

    /// A three-sided patch at barycentrics `l` (summing to one, each in
    /// `[0, 1]`).
    ///
    /// # Errors
    ///
    /// As evaluating the sides' curves.
    pub(crate) fn point(&self, l: [f64; 3], tol: Tolerances) -> OgeomResult<Point> {
        let d = [l[2], l[0], l[1]];
        let weight = |k: usize| -> f64 {
            (0..3)
                .filter(|j| *j != k)
                .map(|j| d[j] * d[j])
                .product::<f64>()
        };
        let w = [weight(0), weight(1), weight(2)];
        let total: f64 = w.iter().sum();
        if total <= f64::MIN_POSITIVE {
            // A corner: the side starting there.
            let corner = (0..3).fold(0, |best, k| if l[k] > l[best] { k } else { best });
            return self.ribbons[corner].point(0.0, tol);
        }
        let mut sum = Vector::ZERO;
        for i in 0..3 {
            if w[i] == 0.0 {
                continue;
            }
            let along = l[i] + l[(i + 1) % 3];
            let s = if along > 0.0 {
                l[(i + 1) % 3] / along
            } else {
                0.0
            };
            let ribbon = &self.ribbons[i];
            let r = ribbon.at(s, d[i], tol)?;
            sum += r.to_vector() * (w[i] / total);
        }
        Ok(Point::from_vector(sum))
    }

    /// A four-sided patch at `(u, v)` of the unit square, its sides in turn
    /// along `v = 0`, `u = 1`, `v = 1` and `u = 0`.
    ///
    /// # Errors
    ///
    /// As evaluating the sides' curves.
    pub(crate) fn point_square(&self, u: f64, v: f64, tol: Tolerances) -> OgeomResult<Point> {
        let d = [v, 1.0 - u, 1.0 - v, u];
        // The weights read each distance in the hole's extent across it, so
        // a long hole's short sides reach only near their own ends.
        let [across_u, across_v] = self.extent.map(|e| e.powi(4));
        let far = [
            v * across_v,
            (1.0 - u) * across_u,
            (1.0 - v) * across_v,
            u * across_u,
        ];
        let s = [u, v, 1.0 - u, 1.0 - v];
        let weight = |k: usize| -> f64 {
            (0..4)
                .filter(|j| *j != k)
                .map(|j| far[j].abs().powi(3))
                .product::<f64>()
        };
        let w = [weight(0), weight(1), weight(2), weight(3)];
        let total: f64 = w.iter().sum();
        if total <= f64::MIN_POSITIVE {
            // A corner: the side starting there.
            let corner = match (u > 0.5, v > 0.5) {
                (false, false) => 0,
                (true, false) => 1,
                (true, true) => 2,
                (false, true) => 3,
            };
            return self.ribbons[corner].point(0.0, tol);
        }
        let mut sum = Vector::ZERO;
        for i in 0..4 {
            if w[i] == 0.0 {
                continue;
            }
            let r = self.ribbons[i].at(s[i], d[i], tol)?;
            sum += r.to_vector() * (w[i] / total);
        }
        Ok(Point::from_vector(sum))
    }
}

impl Transfinite {
    /// The corners of the regular polygon a patch of five sides or more
    /// blends over, side `i` running from corner `i` to corner `i + 1`.
    fn polygon(&self) -> Vec<Point2> {
        let n = self.ribbons.len();
        (0..n)
            .map(|k| {
                #[expect(clippy::cast_precision_loss, reason = "a handful of sides")]
                let t = core::f64::consts::TAU * k as f64 / n as f64;
                Point2::new(t.cos(), t.sin())
            })
            .collect()
    }

    /// A patch of five sides or more at `p` of its polygon.
    ///
    /// # Errors
    ///
    /// As evaluating the sides' curves.
    fn point_polygon(&self, p: Point2, tol: Tolerances) -> OgeomResult<Point> {
        let mut l = wachspress(&self.polygon(), None, p);
        let n = l.len();
        if let Some(shaped) = &self.shaped {
            // Carried onto the shaped polygon by the same coordinates.
            let q = shaped
                .corners
                .iter()
                .zip(&l)
                .fold(Point2::new(0.0, 0.0), |q, (c, w)| {
                    Point2::new(q.x + c.x * w, q.y + c.y * w)
                });
            l = wachspress(&shaped.corners, Some(&shaped.spans), q);
        }
        if let Some(corners) = &self.through {
            // The corners' blend, and each side's departure from its chord
            // weighted by its two corners' coordinates: on side `i` the
            // blend is the chord and the departure the curve's, while the
            // sides beside it stand at an end of theirs, where a curve meets
            // its chord.
            let mut blend = corners
                .iter()
                .zip(&l)
                .fold(Vector::ZERO, |acc, (c, w)| acc + c.to_vector() * *w);
            for i in 0..n {
                let j = (i + 1) % n;
                let along = l[i] + l[j];
                if along <= 0.0 {
                    continue;
                }
                let t = l[j] / along;
                let chord = corners[i].to_vector() * (1.0 - t) + corners[j].to_vector() * t;
                let curve = self.ribbons[i].point(t, tol)?.to_vector();
                blend += (curve - chord) * along;
            }
            return Ok(Point::from_vector(blend));
        }
        let d: Vec<f64> = (0..n)
            .map(|i| (1.0 - l[i] - l[(i + 1) % n]).max(0.0))
            .collect();
        let w: Vec<f64> = (0..n)
            .map(|k| {
                (0..n)
                    .filter(|j| *j != k)
                    .map(|j| d[j].powi(self.power))
                    .product::<f64>()
            })
            .collect();
        let total: f64 = w.iter().sum();
        if total <= f64::MIN_POSITIVE {
            // A corner: the side starting there.
            let corner = (0..n).fold(0, |best, k| if l[k] > l[best] { k } else { best });
            return self.ribbons[corner].point(0.0, tol);
        }
        let mut sum = Vector::ZERO;
        for i in 0..n {
            if w[i] == 0.0 {
                continue;
            }
            let along = l[i] + l[(i + 1) % n];
            let s = if along > 0.0 {
                l[(i + 1) % n] / along
            } else {
                0.0
            };
            let r = self.ribbons[i].at(s, d[i], tol)?;
            sum += r.to_vector() * (w[i] / total);
        }
        Ok(Point::from_vector(sum))
    }
}

/// The barycentrics of `(u, v)` of the unit square, its top row the third
/// corner.
fn barycentrics(u: f64, v: f64) -> [f64; 3] {
    [(1.0 - u) * (1.0 - v), u * (1.0 - v), v]
}

/// A vertex patch's face and what its interpolated surface achieved.
#[derive(Debug, Clone)]
pub(crate) struct CornerPatch {
    /// The faces: one bounded by the sides' edges, with a pole where there
    /// are three; for five sides or more, one on each side, bounded by it
    /// and the lines from its ends to the centre, its pole there.
    pub faces: Vec<Shape>,
    /// The widest gap between the surface and a side's curve, or between
    /// two of its faces along the line they share.
    pub gap: f64,
    /// The widest angle between the surface and a side's support, or
    /// between two of its faces along the line they share.
    pub angle: f64,
    /// The farthest the surface stands from the exact patch at the middles
    /// of its interpolation cells; `None` for five sides or more where
    /// nothing reads it (only a corner fitted by projection and a patch
    /// through its corners are held to it).
    pub off: Option<f64>,
}

/// The vertex patch over the hole `sides` (walked corner to corner, wound
/// counter-clockwise seen from outside the solid), its faces built on the
/// sides' edges (see [`CornerPatch::faces`]), and what it achieved.
///
/// # Errors
///
/// As [`Transfinite::new`], and as building the face.
pub(crate) fn corner_patch(
    model: &mut Model,
    sides: &[HoleSide],
    tol: Tolerances,
) -> OgeomResult<CornerPatch> {
    // Among three, the first side alone, away from the pole the second and
    // third close on (a cusp's lobe, its two feet meeting at the cusp).
    let pieced = |s: &HoleSide| !s.pieces.is_empty();
    if sides.len() != 4
        && !(sides.len() == 3 && !sides[1..].iter().any(pieced))
        && sides.iter().any(pieced)
    {
        ogeom_bail!(
            Construction,
            "a vertex patch takes a side of several edges only among four, or \
             first among three"
        );
    }
    // Sides running from one surface onto another second and fourth,
    // where they are.
    let turned: Vec<HoleSide>;
    let sides = if sides.len() == 4 && (sides[0].bends() || sides[2].bends()) {
        turned = sides[1..].iter().chain(&sides[..1]).cloned().collect();
        &turned[..]
    } else {
        sides
    };
    let exact = Transfinite::opening(sides, true, tol)?;
    let fans = exact.ribbons.iter().filter(|r| r.fan.is_some()).count();
    // Three sides and a point side: the point side the square's collapsed
    // top, as a three-sided patch's pole is.
    let rotated: Vec<HoleSide>;
    let (sides, exact) = if sides.len() == 3 && fans == 1 {
        let k = exact
            .ribbons
            .iter()
            .position(|r| r.fan.is_some())
            .unwrap_or(2);
        // The point side follows side `k - 1`; it is wanted after side 1.
        let shift = (k + 3 - 1 - 1) % 3;
        rotated = (0..3).map(|j| sides[(j + shift) % 3].clone()).collect();
        let exact = Transfinite::opening(&rotated, true, tol)?;
        if exact.ribbons.get(2).is_none_or(|r| r.fan.is_none()) {
            ogeom_bail!(
                Construction,
                "a three-sided patch's point side is not where its pole is"
            );
        }
        (&rotated[..], exact)
    } else {
        (sides, exact)
    };
    if fans > 1 && sides.len() == 3 {
        ogeom_bail!(
            Construction,
            "a three-sided patch with more than one point side"
        );
    }
    if fans == 0
        && let Some(at) = split_at(sides)
    {
        return split_patch(model, sides, &exact, at, tol);
    }
    // Three sides, the first running from one surface onto another that
    // bends the other way (a cusp's lobe: a convex round's end on into a
    // concave one's): one face, fitted on each side of the line from that
    // join to the pole and joined there, so the join falls on a knot line.
    if fans == 0
        && sides.len() == 3
        && sides[0].bends()
        && let [first, _] = sides[0].pieces.as_slice()
    {
        return knotted_patch(model, sides, &exact, first.along.1, tol);
    }
    if exact.ribbons.len() >= 5 {
        return sector_patch(model, sides, &exact, None, None, None, tol);
    }
    // A patch its net cannot follow to the bands' target (a side whose
    // support turns fast along it) is fitted again on finer nets, each
    // twice as fine across as the last.
    let fit = crate::marched::band_fit_target(tol);
    let mut net = NET;
    let (surface, gap, angle) = loop {
        let surface = interpolated_on(&Across { exact: &exact, tol }, net, tol)?;
        let (gap, angle) = measured(&exact, &surface, net, tol)?;
        if (gap <= fit && angle <= fit) || net >= FINEST_NET {
            break (surface, gap, angle);
        }
        net = 2 * (net - 1) + 1;
    };
    let mut off = 0.0f64;
    #[expect(clippy::cast_precision_loss, reason = "a net of thirty-three")]
    let step = 1.0 / (NET - 1) as f64;
    for i in 0..NET - 1 {
        for j in 0..NET - 1 {
            #[expect(clippy::cast_precision_loss, reason = "a net of thirty-three")]
            let (u, v) = ((i as f64 + 0.5) * step, (j as f64 + 0.5) * step);
            let p = surface.point_at(u, v, tol)?;
            off = off.max(p.distance(Across { exact: &exact, tol }.point(u, v)?));
        }
    }
    let face = face_on(model, sides, surface, gap, tol)?;
    Ok(CornerPatch {
        faces: vec![face],
        gap,
        angle,
        off: Some(off),
    })
}

/// The power of the distances in the weights of a patch of five sides or
/// more.
const FOURTH: i32 = 4;

/// [`corner_patch`] over a setback corner's opening about `vertex`: five
/// sides or more, blended over the polygon of their lengths
/// ([`setback_exact`]) and fitted in a face on each side's sector. The
/// patch is built in coordinates relative to the vertex and its surfaces
/// moved to where the solid stands, where its fit is measured again on the
/// surfaces as stored.
///
/// # Errors
///
/// As [`corner_patch`];
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction)
/// where the opening has fewer than five sides or a side runs over
/// several edges; [`OgeomError::NotDone`](ogeom_core::OgeomError::NotDone)
/// where the patch meets the fit target as built but not as stored,
/// rounding where the solid stands turning it.
pub(crate) fn setback_patch(
    model: &mut Model,
    sides: &[HoleSide],
    vertex: Point,
    tol: Tolerances,
) -> OgeomResult<CornerPatch> {
    if sides.len() < 5 || sides.iter().any(|s| !s.pieces.is_empty()) {
        ogeom_bail!(
            Construction,
            "a setback corner's opening takes five sides or more, each of one edge"
        );
    }
    let back = Transform::translation(-vertex.to_vector());
    let moved = sides
        .iter()
        .map(|side| {
            Ok(HoleSide {
                curve: side.curve.transformed(&back, tol)?,
                support: side.support.transformed(&back, tol)?,
                ..side.clone()
            })
        })
        .collect::<OgeomResult<Vec<_>>>()?;
    let exact = setback_exact(&moved, tol)?;
    let placed = Placed {
        origin: vertex,
        wall: None,
    };
    sector_patch(model, &moved, &exact, None, None, Some(placed), tol)
}

/// The exact patch over a setback corner's opening `moved`, relative to
/// its vertex: its sides' ribbons, their reach held to the opening's depth
/// ([`limit_depth`]), blended over the polygon whose sides are in
/// proportion to their lengths ([`Shaped`]) with their distances to the
/// sixth power in the weights. Each ribbon bends across its side, at each
/// corner, as its neighbour's curve does there (its normal curvature
/// along the neighbour's tangent, less the ribbon's own bend that way),
/// eased to nothing along the side: the patch then meets each corner to
/// second order. Without it the flat ribbon of a short face trim beside a
/// band's end dents the patch there.
fn setback_exact(moved: &[HoleSide], tol: Tolerances) -> OgeomResult<Transfinite> {
    let mut exact = Transfinite::opening(moved, true, tol)?;
    if exact.ribbons.iter().any(|r| r.fan.is_some()) {
        ogeom_bail!(
            Construction,
            "a setback corner's opening turns its tangent plane at a corner"
        );
    }
    close_corners(&mut exact.ribbons, tol)?;
    let lengths = exact
        .ribbons
        .iter()
        .map(|r| length(r, tol))
        .collect::<OgeomResult<Vec<_>>>()?;
    let shaped = Shaped::inscribed(&lengths)?;
    limit_depth(&mut exact.ribbons, &shaped, tol)?;
    let n = exact.ribbons.len();
    let mut bends = Vec::with_capacity(n);
    for i in 0..n {
        let r = &exact.ribbons[i];
        let mut at = [0.0; 2];
        for (k, (s, next, from)) in [(0.0, (i + n - 1) % n, 1.0), (1.0, (i + 1) % n, 0.0)]
            .into_iter()
            .enumerate()
        {
            let other = &exact.ribbons[next];
            let p = r.point(s, tol)?;
            let normal = support_normal(r.side.support_at(s), p, tol)?;
            let speed = other.tangent(from, tol)?;
            let along = speed.normalized(tol)?;
            let curve = normal.dot(other.acceleration(from, tol)?) / speed.dot(speed);
            let own = normal.dot(r.own_bend(s, p, along, tol)?);
            at[k] = curve - own;
        }
        bends.push(at);
    }
    for (r, at) in exact.ribbons.iter_mut().zip(bends) {
        r.corner_bends = at;
    }
    exact.shaped = Some(shaped);
    exact.power = SETBACK_POWER;
    Ok(exact)
}

/// Carries each side's ends onto one corner shared with its neighbour, the
/// mean of the two curves' ends there. Edges meet within their tolerance,
/// and far from the origin the rounding of each curve's coordinates parts
/// them by many units in the last place. The blend passes from one side's
/// ribbon to the next within a distance of the corner of the order of that
/// distance, so a gap `g` between their ends enters its derivatives `k`
/// from the corner as `g / k`, its twist there as `g / k^2`: the twists
/// read from it would carry the gap in place of the patch's.
///
/// # Errors
///
/// As evaluating the sides' curves.
fn close_corners(ribbons: &mut [Ribbon], tol: Tolerances) -> OgeomResult<()> {
    let n = ribbons.len();
    for i in 0..n {
        let next = (i + 1) % n;
        let (end, start) = (ribbons[i].point(1.0, tol)?, ribbons[next].point(0.0, tol)?);
        let corner = end + (start - end) * 0.5;
        ribbons[i].closing[1] += corner - end;
        ribbons[next].closing[0] += corner - start;
    }
    Ok(())
}

/// Where a setback corner's ribbon, carried to the patch's centre, would
/// stand past the opening's middle: its part into the hole times its
/// distance there (`1 - l_i - l_{i+1}` at the polygon's centre, the image
/// of the regular polygon's) more than the side's middle stands from the
/// opening's (the mean of its corners). A short neighbour's twist, carried
/// over a long side by the slopes, can raise the part to many times the
/// opening across. Both slopes' reach is then shortened by the one factor,
/// found by halving, that brings the part's peak there; the slopes at the
/// corners, and so the twists they match, are kept.
///
/// # Errors
///
/// As evaluating the sides' curves.
fn limit_depth(ribbons: &mut [Ribbon], shaped: &Shaped, tol: Tolerances) -> OgeomResult<()> {
    let n = ribbons.len();
    let mut middle = Vector::ZERO;
    for r in ribbons.iter() {
        middle += r.point(0.0, tol)?.to_vector();
    }
    #[expect(clippy::cast_precision_loss, reason = "a handful of sides")]
    let middle = Point::from_vector(middle / n as f64);
    #[expect(clippy::cast_precision_loss, reason = "a handful of sides")]
    let centre = shaped.corners.iter().fold(Point2::new(0.0, 0.0), |c, p| {
        Point2::new(c.x + p.x / n as f64, c.y + p.y / n as f64)
    });
    let l = wachspress(&shaped.corners, Some(&shaped.spans), centre);
    for (i, r) in ribbons.iter_mut().enumerate() {
        let across = 1.0 - l[i] - l[(i + 1) % n];
        let bound = r.point(0.5, tol)?.distance(middle) / across;
        let peak = |r: &Ribbon| {
            (0..=64)
                .map(|k| r.inward(f64::from(k) / 64.0).abs())
                .fold(0.0, f64::max)
        };
        if peak(r) <= bound {
            continue;
        }
        let full = r.reach;
        let (mut lo, mut hi) = (0.0, 1.0);
        for _ in 0..40 {
            let mid = 0.5 * (lo + hi);
            r.reach = [full[0] * mid, full[1] * mid];
            if peak(r) > bound {
                hi = mid;
            } else {
                lo = mid;
            }
        }
        r.reach = [full[0] * lo, full[1] * lo];
    }
    Ok(())
}

/// The power of the distances in the weights of a setback corner's patch.
const SETBACK_POWER: i32 = 6;

/// The length of a ribbon's side, by Simpson's rule on its speed over 64
/// spans.
fn length(r: &Ribbon, tol: Tolerances) -> OgeomResult<f64> {
    let spans = 64;
    let mut sum = 0.0;
    for k in 0..=spans {
        let weight = if k == 0 || k == spans {
            1.0
        } else if k % 2 == 1 {
            4.0
        } else {
            2.0
        };
        sum += weight * r.tangent(f64::from(k) / f64::from(spans), tol)?.magnitude();
    }
    Ok(sum / (3.0 * f64::from(spans)))
}

/// The signed corner whose sharp side changes neighbours. The walk
/// faces out, so the material normals of the two planes give the fan's
/// inward rates even where the hole's middle projects outside one side.
pub(crate) fn split_signed_patch(
    model: &mut Model,
    sides: &[HoleSide],
    normals: [Vector; 2],
    out: Vector,
    tol: Tolerances,
) -> OgeomResult<CornerPatch> {
    let mut exact = Transfinite::opening(sides, true, tol)?;
    let [_, before, point, after, _] = exact.ribbons.as_mut_slice() else {
        ogeom_bail!(Construction, "the sharp seam does not open one fan");
    };
    let Some(fan) = &mut point.fan else {
        ogeom_bail!(
            Construction,
            "the sharp seam's planes do not meet at the fan"
        );
    };
    let size = (fan.d[1] - fan.d[0]).magnitude();
    for (k, (line, normal)) in [before, after].into_iter().zip(normals).enumerate() {
        // The line runs into the fan on the first side and out on the
        // second. The Hermite rate at the second end points back out.
        fan.v[k] = fan.d[k].cross(normal).normalized(tol)? * size;
        // The transverse cubic vanishes twice at the fan. Its remaining
        // linear factor must keep its sign from the arc to the fan.
        let speed = line.ends[k].1;
        let rate = line.slopes[k].1 * if k == 0 { 1.0 } else { -1.0 };
        if speed * (3.0 * speed + rate) <= 0.0 || normal.dot(out) <= 0.0 {
            ogeom_bail!(
                Construction,
                "the signed corner turns back along its sharp line"
            );
        }
    }
    sector_patch(model, sides, &exact, Some(out), None, None, tol)
}

/// The patch through a hole of four sides or more, its corners off one
/// plane, wound counter-clockwise seen from outside the solid: the corners
/// blended by the regular polygon's Wachspress coordinates, with each
/// side's departure from its chord added, weighted by its two corners'
/// coordinates; a face on each side's sector as [`corner_patch`] builds
/// them. On each side of the polygon the coordinates are those of its two
/// corners alone and linear between them, and the sides beside it stand at
/// an end of theirs, so the patch takes each side exactly, straight or
/// curved; it meets its sides' supports at whatever angle they stand (a
/// chamfer's bevels share no tangent plane at a corner), and lies on one
/// plane where the corners and sides do. On a square the coordinates are
/// bilinear and the blend is the bilinearly blended Coons patch: four
/// straight sides give the bilinear patch.
///
/// # Errors
///
/// As [`corner_patch`], and
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction)
/// where there are fewer than four sides.
pub(crate) fn corner_patch_through_corners(
    model: &mut Model,
    sides: &[HoleSide],
    tol: Tolerances,
) -> OgeomResult<CornerPatch> {
    if sides.len() < 4 {
        ogeom_bail!(
            Construction,
            "a patch through its corners takes four sides or more, not {}",
            sides.len()
        );
    }
    let mut exact = Transfinite::new(sides, tol)?;
    let mut corners = Vec::with_capacity(sides.len());
    for ribbon in &exact.ribbons {
        corners.push(ribbon.point(0.0, tol)?);
    }
    exact.through = Some(corners);
    sector_patch(model, sides, &exact, None, None, None, tol)
}

/// The parameters of the interpolation points along each direction:
/// spaced by the cosine of the cosine, closest at the ends. Where a
/// corner's two supports curve differently, their twists there disagree in
/// the normal, which no choice of cross tangents mends; the exact patch
/// takes both, a polynomial only one, and it misses the other's tangent
/// plane over about its first span. The spans there fall as the square of
/// the cosine's.
fn net_parameters() -> Vec<f64> {
    net_parameters_of(NET)
}

/// [`net_parameters`] for a net of `net` points.
fn net_parameters_of(net: usize) -> Vec<f64> {
    #[expect(clippy::cast_precision_loss, reason = "a net of thirty-three")]
    let last = (net - 1) as f64;
    (0..net)
        .map(|k| {
            #[expect(clippy::cast_precision_loss, reason = "a net of thirty-three")]
            let t = k as f64 / last;
            if k == 0 {
                0.0
            } else if k == net - 1 {
                1.0
            } else {
                {
                    let once = 0.5 * (1.0 - (core::f64::consts::PI * t).cos());
                    0.5 * (1.0 - (core::f64::consts::PI * once).cos())
                }
            }
        })
        .collect()
}

/// The exact patch over the unit square, and its derivatives across the
/// square's sides, from its ribbons: `S = R_i + O(d_i^2)` near side `i`, so
/// the first derivatives there are the ribbon's. Four sides: along `v = 0`,
/// `dS/dv = T_0(u)`; along `u = 1`, `dS/du = -T_1(v)`; along `v = 1`,
/// `dS/dv = -T_2(1 - u)`; along `u = 0`, `dS/du = T_3(1 - v)`. Three sides,
/// with `l = ((1 - u)(1 - v), u (1 - v), v)`: along
/// `v = 0`, `dS/dv = T_0(u)`; along `u = 1`,
/// `dS/du = -v (1 - v) C_1'(v) - (1 - v) T_1(v)`; along `u = 0`,
/// `dS/du = -v (1 - v) C_2'(1 - v) + (1 - v) T_2(1 - v)`; and at the pole
/// `v = 1`, where the patch is to first order the plane of the two sides
/// meeting there, `dS/dv = u C_1'(1) - (1 - u) C_2'(0)`.
struct Across<'a> {
    exact: &'a Transfinite,
    tol: Tolerances,
}

/// What a patch's interpolation takes over the unit square: its points and
/// its derivatives across the square's four sides.
trait Data {
    fn point(&self, u: f64, v: f64) -> OgeomResult<Point>;
    /// A collapsed row must have identical controls, including the last
    /// bit. Otherwise tiny spans at the pole can acquire a false tangent.
    fn poles(&self) -> [Option<Point>; 2] {
        [None; 2]
    }
    fn dv_bottom(&self, u: f64) -> OgeomResult<Vector>;
    fn dv_top(&self, u: f64) -> OgeomResult<Vector>;
    fn du_left(&self, v: f64) -> OgeomResult<Vector>;
    fn du_right(&self, v: f64) -> OgeomResult<Vector>;

    /// The twist at a corner of the square: where the two sides' data
    /// agree (a pole's corners) their common value, and at the hole's own
    /// corners, where they need not, the mean of the two.
    fn twist(&self, u: f64, v: f64) -> OgeomResult<Vector> {
        self.twist_by_differences(u, v)
    }

    /// [`Data::twist`] read by differences of the sides' derivatives.
    fn twist_by_differences(&self, u: f64, v: f64) -> OgeomResult<Vector> {
        let h = 1e-6;
        let along_u = |f: &dyn Fn(f64) -> OgeomResult<Vector>, at: f64| -> OgeomResult<Vector> {
            let (a, b) = if at <= 0.0 { (0.0, h) } else { (1.0 - h, 1.0) };
            Ok((f(b)? - f(a)?) / h)
        };
        let from_v = if v <= 0.0 {
            along_u(&|x| self.dv_bottom(x), u)?
        } else {
            along_u(&|x| self.dv_top(x), u)?
        };
        let from_u = if u <= 0.0 {
            along_u(&|x| self.du_left(x), v)?
        } else {
            along_u(&|x| self.du_right(x), v)?
        };
        Ok((from_v + from_u) * 0.5)
    }
}

impl Across<'_> {
    fn square(&self) -> bool {
        self.exact.ribbons.len() == 4
    }
}

impl Data for Across<'_> {
    fn point(&self, u: f64, v: f64) -> OgeomResult<Point> {
        if self.square() {
            self.exact.point_square(u, v, self.tol)
        } else {
            self.exact.point(barycentrics(u, v), self.tol)
        }
    }

    fn dv_bottom(&self, u: f64) -> OgeomResult<Vector> {
        self.exact.ribbons[0].cross(u, self.tol)
    }

    fn dv_top(&self, u: f64) -> OgeomResult<Vector> {
        let r = &self.exact.ribbons;
        if self.square() {
            return Ok(-r[2].cross(1.0 - u, self.tol)?);
        }
        Ok(r[1].tangent(1.0, self.tol)? * u - r[2].tangent(0.0, self.tol)? * (1.0 - u))
    }

    fn du_right(&self, v: f64) -> OgeomResult<Vector> {
        let r = &self.exact.ribbons[1];
        if self.square() {
            return Ok(-r.cross(v, self.tol)?);
        }
        Ok(r.tangent(v, self.tol)? * (-v * (1.0 - v)) - r.cross(v, self.tol)? * (1.0 - v))
    }

    fn du_left(&self, v: f64) -> OgeomResult<Vector> {
        if self.square() {
            return self.exact.ribbons[3].cross(1.0 - v, self.tol);
        }
        let r = &self.exact.ribbons[2];
        Ok(r.tangent(1.0 - v, self.tol)? * (-v * (1.0 - v))
            + r.cross(1.0 - v, self.tol)? * (1.0 - v))
    }
}

/// The clamped bicubic B-spline taking the exact patch at [`NET`] by
/// [`NET`] points of the unit square and its derivatives across the
/// square's sides at each of them, its twists at the corners as
/// [`Data::twist`] gives them.
fn interpolated(across: &dyn Data, tol: Tolerances) -> OgeomResult<BSplineSurface> {
    interpolated_on(across, NET, tol)
}

/// [`interpolated`] on a net of `net` by `net` points.
fn interpolated_on(across: &dyn Data, net: usize, tol: Tolerances) -> OgeomResult<BSplineSurface> {
    let params = net_parameters_of(net);
    interpolated_at(across, &params, &params, tol)
}

fn interpolated_at(
    across: &dyn Data,
    params_u: &[f64],
    params_v: &[f64],
    tol: Tolerances,
) -> OgeomResult<BSplineSurface> {
    // The knots and the collocation solve along one direction.
    let solver = |params: &[f64]| -> OgeomResult<(KnotVector, Collocation)> {
        let net = params.len();
        let mut knots = vec![0.0; 4];
        knots.extend_from_slice(&params[1..net - 1]);
        knots.extend_from_slice(&[1.0; 4]);
        let knots = KnotVector::new(knots, 3)?;
        let count = net + 2;
        // Rows: the point at the first parameter, the derivative there, the
        // points between, the derivative at the last, the point there.
        let mut a = vec![vec![0.0; count]; count];
        let mut rows: Vec<(f64, usize)> = Vec::with_capacity(count);
        rows.push((0.0, 0));
        rows.push((0.0, 1));
        for &t in &params[1..net - 1] {
            rows.push((t, 0));
        }
        rows.push((1.0, 1));
        rows.push((1.0, 0));
        for (row, &(t, order)) in a.iter_mut().zip(&rows) {
            let span = knots.span(t, tol)?;
            let values = knots.basis_derivatives(span, t, 1);
            for k in 0..=3 {
                row[span - 3 + k] = values[order][k];
            }
        }
        Ok((knots, Collocation::factor(a)?))
    };
    let (knots_u, solve_u) = solver(params_u)?;
    let (knots_v, solve_v) = solver(params_v)?;
    let (count_u, count_v) = (params_u.len() + 2, params_v.len() + 2);
    // The right-hand side along one line: its points at the parameters and
    // the derivatives at its two ends, in the rows' order.
    let line = |solve: &Collocation, points: Vec<Point>, start: Vector, end: Vector| {
        let net = points.len();
        let mut rhs = Vec::with_capacity(net + 2);
        rhs.push(points[0]);
        rhs.push(Point::from_vector(start));
        rhs.extend_from_slice(&points[1..net - 1]);
        rhs.push(Point::from_vector(end));
        rhs.push(points[net - 1]);
        solve.apply(&rhs)
    };
    // Along `u` at each sampled `v`, the derivatives across `u = 0` and
    // `u = 1` at its ends.
    let mut along_u: Vec<Vec<Point>> = Vec::with_capacity(count_v);
    for &v in params_v {
        let points = params_u
            .iter()
            .map(|&u| across.point(u, v))
            .collect::<OgeomResult<Vec<_>>>()?;
        along_u.push(line(
            &solve_u,
            points,
            across.du_left(v)?,
            across.du_right(v)?,
        ));
    }
    // The derivatives across `v = 0` and `v = 1`, carried along `u` the
    // same way, the twists at their ends.
    let bottom = line(
        &solve_u,
        params_u
            .iter()
            .map(|&u| across.dv_bottom(u).map(Point::from_vector))
            .collect::<OgeomResult<Vec<_>>>()?,
        across.twist(0.0, 0.0)?,
        across.twist(1.0, 0.0)?,
    );
    let top = line(
        &solve_u,
        params_u
            .iter()
            .map(|&u| across.dv_top(u).map(Point::from_vector))
            .collect::<OgeomResult<Vec<_>>>()?,
        across.twist(0.0, 1.0)?,
        across.twist(1.0, 1.0)?,
    );
    // Then along `v` for each control column.
    let mut control = vec![Point::ORIGIN; count_u * count_v];
    let poles = across.poles();
    for i in 0..count_u {
        let column: Vec<Point> = along_u.iter().map(|row| row[i]).collect();
        let solved = line(&solve_v, column, bottom[i].to_vector(), top[i].to_vector());
        for (j, p) in solved.into_iter().enumerate() {
            control[i * count_v + j] = p;
        }
        for (j, pole) in [0, count_v - 1].into_iter().zip(poles) {
            if let Some(p) = pole {
                control[i * count_v + j] = p;
            }
        }
    }
    BSplineSurface::new(
        knots_u,
        knots_v,
        &ControlGrid::new(control, count_u, count_v)?,
        tol,
    )
}

/// The interpolation points along each direction of each sector of a
/// patch of five sides or more: twice as fine as [`NET`], a sector's exact
/// patch turning faster across its narrow triangle.
const SECTOR_NET: usize = 2 * NET - 1;

/// The step of the differences a sector's derivatives are read by.
const STEP: f64 = 1e-5;

/// One triangle of a patch of five sides or more, from side `k`'s corners
/// `c_k` and `c_{k+1}` of the polygon to its centre: `(u, v)` of the unit
/// square at `(1 - v) ((1 - u) c_k + u c_{k+1})`, `v = 0` along the side and
/// `v = 1` the centre, a pole. Its derivatives are read from the exact
/// patch by differences of second order, one-sided into the square, and at
/// the centre from the exact patch's own derivatives there, which every
/// sector shares.
struct Sector<'a> {
    exact: &'a Transfinite,
    corners: [Point2; 2],
    /// The exact patch's derivatives at the centre along the polygon's `x`
    /// and `y`.
    centre: (Vector, Vector),
    poles: [Option<Point>; 2],
    lift: [Vector; 2],
    tol: Tolerances,
}

impl Sector<'_> {
    // The transverse speed dies quadratically at the fan. A cubic fit
    // can reverse it within the first few spans. Lift the two spokes by
    // one knot interval of the inward rate, shared with their neighbours.
    // The cubic in v vanishes on the side and twice at the centre.
    fn inward(&self, u: f64) -> Vector {
        let t = u * u * (3.0 - 2.0 * u);
        self.lift[0] * (1.0 - t) + self.lift[1] * t
    }

    /// The point of the polygon at `(u, v)`. On a side of the square, a
    /// corner's share is nought exactly, so neighbours read one line alike.
    fn at(&self, u: f64, v: f64) -> Point2 {
        let [a, b] = self.corners;
        Point2::new(
            ((1.0 - u) * a.x + u * b.x) * (1.0 - v),
            ((1.0 - u) * a.y + u * b.y) * (1.0 - v),
        )
    }

    fn exact_at(&self, u: f64, v: f64) -> OgeomResult<Vector> {
        Ok(self
            .exact
            .point_polygon(self.at(u, v), self.tol)?
            .to_vector())
    }

    /// The derivative at `from` stepping `+1` or `-1` along `u` (`along`)
    /// or `v`, one-sided, to second order.
    fn rate(&self, (u, v): (f64, f64), along: bool, sign: f64) -> OgeomResult<Vector> {
        let h = STEP * sign;
        let step = |k: f64| {
            if along {
                self.exact_at(u + h * k, v)
            } else {
                self.exact_at(u, v + h * k)
            }
        };
        Ok((step(1.0)? * 4.0 - step(0.0)? * 3.0 - step(2.0)?) / (2.0 * h))
    }
}

impl Data for Sector<'_> {
    fn poles(&self) -> [Option<Point>; 2] {
        self.poles
    }

    fn point(&self, u: f64, v: f64) -> OgeomResult<Point> {
        let p = self.exact.point_polygon(self.at(u, v), self.tol)?;
        Ok(p + self.inward(u) * (v * (1.0 - v) * (1.0 - v)))
    }

    fn dv_bottom(&self, u: f64) -> OgeomResult<Vector> {
        Ok(self.rate((u, 0.0), false, 1.0)? + self.inward(u))
    }

    fn dv_top(&self, u: f64) -> OgeomResult<Vector> {
        let [a, b] = self.corners;
        let (x, y) = ((1.0 - u) * a.x + u * b.x, (1.0 - u) * a.y + u * b.y);
        Ok(-(self.centre.0 * x + self.centre.1 * y))
    }

    fn du_left(&self, v: f64) -> OgeomResult<Vector> {
        self.rate((0.0, v), true, 1.0)
    }

    fn du_right(&self, v: f64) -> OgeomResult<Vector> {
        self.rate((1.0, v), true, -1.0)
    }

    /// At the pole the twist is the centre's derivative along the side,
    /// `dv_top` being linear in `u`: read by differences there, `du_left`
    /// a millionth from the pole is the difference of points a millionth
    /// of a step apart, and its rounding, over that millionth, would stand
    /// in for it. A setback corner's rows stand nearly evenly spaced at the
    /// pole, where it would reach the nearest controls a whole span out.
    fn twist(&self, u: f64, v: f64) -> OgeomResult<Vector> {
        if v >= 1.0 && self.exact.shaped.is_some() {
            let [a, b] = self.corners;
            return Ok(-(self.centre.0 * (b.x - a.x) + self.centre.1 * (b.y - a.y)));
        }
        Data::twist_by_differences(self, u, v)
    }
}

/// A bicubic sector's projected Jacobian has degree (5,5). Positive
/// Bernstein coefficients on each knot rectangle certify the orientation
/// throughout, except on the rows collapsed to a pole. The extraction
/// matrices are the cubic basis at the span ends and its Hermite handles.
fn faces_out(surface: &BSplineSurface, out: Vector, poles: [Option<Point>; 2]) -> bool {
    let knots = surface.u_knots();
    let spans: Vec<[[f64; 4]; 4]> = (3..knots.control_point_count())
        .map(|i| {
            let (a, b) = (knots.knots()[i], knots.knots()[i + 1]);
            let start = knots.basis_derivatives(i, a, 1);
            let end = knots.basis_derivatives(i, b, 1);
            let h = (b - a) / 3.0;
            [
                std::array::from_fn(|k| start[0][k]),
                std::array::from_fn(|k| start[0][k] + h * start[1][k]),
                std::array::from_fn(|k| end[0][k] - h * end[1][k]),
                std::array::from_fn(|k| end[0][k]),
            ]
        })
        .collect();
    let grid = surface.grid();
    let p = |i: usize, j: usize| grid.points()[i * grid.v_count() + j].scaled;
    let mix = |basis: &[f64; 4], controls: [Vector; 4]| {
        controls
            .into_iter()
            .zip(basis)
            .fold(Vector::ZERO, |sum, (v, b)| sum + v * *b)
    };
    for (i, u) in spans.iter().enumerate() {
        for (j, v) in spans.iter().enumerate() {
            let origin = p(i, j);
            let rows: [[Vector; 4]; 4] = std::array::from_fn(|a| {
                let row = std::array::from_fn(|b| p(i + a, j + b) - origin);
                v.map(|basis| mix(&basis, row))
            });
            let net: [[Vector; 4]; 4] =
                u.map(|basis| std::array::from_fn(|b| mix(&basis, rows.map(|row| row[b]))));
            // Products of the two derivative nets. The positive common
            // factor 9 and the degree-five binomial divisors drop out.
            let mut jac = [[0.0; 6]; 6];
            let quadratic = [1.0, 2.0, 1.0];
            let cubic = [1.0, 3.0, 3.0, 1.0];
            for (a, qa) in quadratic.iter().enumerate() {
                for (b, cb) in cubic.iter().enumerate() {
                    let du = (net[a + 1][b] - net[a][b]) * (qa * cb);
                    for (c, cc) in cubic.iter().enumerate() {
                        for (d, qd) in quadratic.iter().enumerate() {
                            let dv = net[c][d + 1] - net[c][d];
                            jac[a + c][b + d] += du.cross(dv).dot(out) * cc * qd;
                        }
                    }
                }
            }
            let start = usize::from(j == 0 && poles[0].is_some());
            let end = 6 - usize::from(j + 1 == spans.len() && poles[1].is_some());
            if !jac
                .iter()
                .all(|row| row[start..end].iter().all(|x| *x > 0.0))
            {
                return false;
            }
        }
    }
    true
}

/// The signed opening with its first corner beyond the common end plane.
/// The two bounding conics carry their full range for interpolation, but
/// their topological edges stop at the plane.
pub(crate) fn capped_patch(
    model: &mut Model,
    sides: &[HoleSide],
    cap: &mut Cap,
    tol: Tolerances,
) -> OgeomResult<CornerPatch> {
    let exact = Transfinite::opening(sides, true, tol)?;
    if exact.ribbons.len() != 5 || exact.ribbons[2].fan.is_none() {
        ogeom_bail!(Construction, "a capped corner needs a single straight fan");
    }
    sector_patch(model, sides, &exact, None, Some(cap), None, tol)
}

/// The signed opening in coordinates relative to its sharp vertex.
/// A split on the carrier is topological only: fit one straight ribbon.
pub(crate) fn signed_patch(
    model: &mut Model,
    sides: &[HoleSide],
    origin: Point,
    wall: Option<Wall>,
    tol: Tolerances,
) -> OgeomResult<CornerPatch> {
    let exact = Transfinite::opening(sides, true, tol)?;
    if exact.ribbons.len() != sides.len() + 1 || sides.len() != 4 {
        ogeom_bail!(Construction, "the signed corner has no single point fan");
    }
    let placed = Placed { origin, wall };
    sector_patch(model, sides, &exact, None, None, Some(placed), tol)
}

/// A patch built relative to `origin` and moved there once fitted: a
/// signed corner's, with its underside `wall` to prove material above, or
/// a setback corner's.
struct Placed {
    origin: Point,
    wall: Option<Wall>,
}

/// The patch of five sides or more: a face on each side's sector, and
/// what they achieved, measured on the faces: each against its side's
/// curve and support, and each against its neighbour along the line they
/// share. A patch that misses the bands' fit target on [`SECTOR_NET`] is
/// fitted again on finer nets, each twice as fine as the last, up to
/// [`FINEST_SECTOR_NET`], as a patch of three or four sides is; one through
/// its corners, which meets its supports at whatever angle they stand,
/// only where it misses its sides.
fn sector_patch(
    model: &mut Model,
    sides: &[HoleSide],
    exact: &Transfinite,
    projection: Option<Vector>,
    cap: Option<&mut Cap>,
    placed: Option<Placed>,
    tol: Tolerances,
) -> OgeomResult<CornerPatch> {
    let fit = crate::marched::band_fit_target(tol);
    let wall = placed.as_ref().and_then(|p| p.wall);
    let mut net = SECTOR_NET;
    let Fitted {
        mut surfaces,
        mut gap,
        mut angle,
        off,
    } = loop {
        let fitted = sectors_on(exact, projection, wall, net, tol)?;
        let met = fitted.gap <= fit && (exact.through.is_some() || fitted.angle <= fit);
        if met || net >= FINEST_SECTOR_NET {
            break fitted;
        }
        net = 2 * (net - 1) + 1;
    };
    if projection.is_some()
        && let Some(off) = off.filter(|off| *off > fit)
    {
        ogeom_bail!(
            Construction,
            "the fitted signed corner stands {off:.1e} off its ribbons"
        );
    }
    if let Some(Placed { origin, wall }) = placed {
        for s in &mut surfaces {
            let g = s.grid();
            let points = g
                .points()
                .iter()
                .map(|q| origin + q.point().to_vector())
                .collect();
            *s = BSplineSurface::new(
                s.u_knots().clone(),
                s.v_knots().clone(),
                &ControlGrid::new(points, g.u_count(), g.v_count())?,
                tol,
            )?;
            if wall.is_some_and(|w| !w.above(s, tol)) {
                ogeom_bail!(
                    Construction,
                    "the signed corner cannot prove material above the underside"
                );
            }
        }
        // A setback corner's fit read again on the surfaces as stored,
        // where rounding their coordinates may turn them.
        if wall.is_none() {
            let (world_gap, world_angle) = fit_of(exact, &surfaces, origin.to_vector(), net, tol)?;
            if gap <= fit && angle <= fit && !(world_gap <= fit && world_angle <= fit) {
                ogeom_bail!(
                    NotDone,
                    "a setback corner's patch, moved to where the solid stands, misses the \
                     bands' fit target: rounding there leaves {world_gap:.1e} off its sides, \
                     {world_angle:.1e} rad off their supports"
                );
            }
            (gap, angle) = (gap.max(world_gap), angle.max(world_angle));
        }
    }
    let faces = sector_faces(model, sides, exact, &surfaces, gap, cap, tol)?;
    Ok(CornerPatch {
        faces,
        gap,
        angle,
        off,
    })
}

/// The finest net each sector of a patch of five sides or more is fitted
/// on where [`SECTOR_NET`] misses.
const FINEST_SECTOR_NET: usize = 4 * (SECTOR_NET - 1) + 1;

/// A patch's sector surfaces as fitted, and what they achieved.
struct Fitted {
    surfaces: Vec<BSplineSurface>,
    gap: f64,
    angle: f64,
    off: Option<f64>,
}

/// The sector surfaces of a patch of five sides or more, each interpolated
/// on `net` by `net` points, and what they achieve (see [`sector_patch`]).
fn sectors_on(
    exact: &Transfinite,
    projection: Option<Vector>,
    wall: Option<Wall>,
    net: usize,
    tol: Tolerances,
) -> OgeomResult<Fitted> {
    let n = exact.ribbons.len();
    // How far the fit stands off the exact patch, read only where it
    // decides.
    let read_off = projection.is_some() || exact.through.is_some();
    let corners = exact.polygon();
    let h = STEP;
    let at = |x: f64, y: f64| exact.point_polygon(Point2::new(x, y), tol);
    let centre = (
        (at(h, 0.0)? - at(-h, 0.0)?) / (2.0 * h),
        (at(0.0, h)? - at(0.0, -h)?) / (2.0 * h),
    );
    let mut off = 0.0f64;
    // At a sector's pole the cross derivative vanishes. With double
    // cosine spacing the first span is O(h⁴), so the first two poles
    // across a spoke differ by only O(h⁵) one sample from the centre.
    // Rounding their world coordinates can then turn the normal. The
    // quintic with zero slope and curvature at both ends clusters as
    // O(h³), still resolving the different twists at the outer corners.
    let params: Vec<f64> = (0..net)
        .map(|i| {
            #[expect(clippy::cast_precision_loss, reason = "a net of a few hundred")]
            let t = i as f64 / (net - 1) as f64;
            t * t * t * (10.0 + t * (-15.0 + 6.0 * t))
        })
        .collect();
    // A setback corner's sectors are moved to where the solid stands after
    // they are fitted, and each coordinate is rounded there. Their nets are
    // spaced so that the controls beside the pole and the spokes stay far
    // enough apart for that rounding not to turn the tangent plane they
    // carry. Across `v`, rows cluster as the square at the side,
    // `t^2 (3 - 3 t + t^2)`, the row next to it `3 / (net - 1)^2` of the way
    // across, close enough to resolve the corners' twists and far enough
    // apart beside a short face trim; at the pole they stand evenly, a
    // whole span from it, where the sector's width shrinks to nothing and
    // its tangent plane is the centre's derivatives, given as the end
    // condition. Across `u`, half the spacing is even and
    // half clusters as `3 t^2 - 2 t^3`, so each spoke's first span is at
    // least half an even one, which keeps the spoke's tangent beside the
    // pole clear of rounding.
    let params_v: Vec<f64> = if exact.shaped.is_some() {
        (0..net)
            .map(|i| {
                #[expect(clippy::cast_precision_loss, reason = "a net of a few hundred")]
                let t = i as f64 / (net - 1) as f64;
                t * t * (3.0 + t * (t - 3.0))
            })
            .collect()
    } else {
        params.clone()
    };
    let params_u: Vec<f64> = if exact.shaped.is_some() {
        (0..net)
            .map(|i| {
                #[expect(clippy::cast_precision_loss, reason = "a net of a few hundred")]
                let t = i as f64 / (net - 1) as f64;
                0.5 * (t + t * t * (3.0 - 2.0 * t))
            })
            .collect()
    } else {
        params.clone()
    };
    let mut surfaces = Vec::with_capacity(n);
    let pole = at(0.0, 0.0)?;
    // Only a fan between straight sides has two fixed tangent planes.
    // A lift across a curved side would leave its turning tangent plane.
    let line_fan = |i: usize| {
        let fan = exact.ribbons[i].fan?;
        [i + n - 1, i + 1]
            .iter()
            .all(|j| matches!(exact.ribbons[j % n].side.curve, Curve::Line(_)))
            .then_some(fan)
    };
    let spoke = |i: usize| match (line_fan(i), line_fan((i + n - 1) % n)) {
        (Some(fan), _) => fan.v[0] * params[1],
        (_, Some(fan)) => -fan.v[1] * params[1],
        _ => Vector::ZERO,
    };
    for k in 0..n {
        let sector = Sector {
            exact,
            corners: [corners[k], corners[(k + 1) % n]],
            centre,
            poles: [exact.ribbons[k].fan.map(|f| f.at), Some(pole)],
            lift: [spoke(k), spoke((k + 1) % n)],
            tol,
        };
        let mut surface = interpolated_at(&sector, &params_u, &params_v, tol)?;
        if projection.is_some_and(|out| !faces_out(&surface, out, sector.poles)) {
            ogeom_bail!(
                Construction,
                "the signed corner's sector {k} is not proved free of folds"
            );
        }
        if let Some(wall) = wall
            && exact.ribbons[k].fan.is_none()
            && exact.ribbons[k].side.pieces.len() > 1
        {
            surface = wall.lift(surface, tol)?;
        }
        #[expect(clippy::cast_precision_loss, reason = "a net of sixty-five")]
        let step = 1.0 / (SECTOR_NET - 1) as f64;
        let cells = if read_off { SECTOR_NET - 1 } else { 0 };
        for i in 0..cells {
            for j in 0..cells {
                #[expect(clippy::cast_precision_loss, reason = "a net of sixty-five")]
                let (u, v) = ((i as f64 + 0.5) * step, (j as f64 + 0.5) * step);
                let p = surface.point_at(u, v, tol)?;
                off = off.max(p.distance(exact.point_polygon(sector.at(u, v), tol)?));
            }
        }
        surfaces.push(surface);
    }
    let (gap, angle) = fit_of(exact, &surfaces, Vector::ZERO, net, tol)?;
    Ok(Fitted {
        surfaces,
        gap,
        angle,
        off: read_off.then_some(off),
    })
}

/// How far the sector surfaces `surfaces`, standing `shift` off the exact
/// patch's coordinates, miss it (see [`sectors_on`]): the widest gap to a
/// side's curve, where the exact patch is the curve at the same parameter,
/// or between two sectors along the line from their shared corner to the
/// centre; and the widest angle to a side's support, read short of the
/// corners, or between two sectors there, read off the corner and short of
/// the pole.
///
/// # Errors
///
/// As evaluating the surfaces and the ribbons.
fn fit_of(
    exact: &Transfinite,
    surfaces: &[BSplineSurface],
    shift: Vector,
    net: usize,
    tol: Tolerances,
) -> OgeomResult<(f64, f64)> {
    let n = exact.ribbons.len();
    let count = 8 * (SECTOR_NET - 1);
    #[expect(clippy::cast_precision_loss, reason = "a few hundred samples")]
    let sample = |i: usize| i as f64 / count as f64;
    let (mut gap, mut angle) = (0.0f64, 0.0f64);
    let sine = |a: Vector, b: Vector| {
        (a.cross(b).magnitude() / (a.magnitude() * b.magnitude()))
            .clamp(0.0, 1.0)
            .asin()
    };
    for k in 0..n {
        // Along its side, where the exact patch is the side's curve at the
        // same parameter; the angle read short of the corners.
        let (surface, ribbon) = (&surfaces[k], &exact.ribbons[k]);
        for i in 0..=count {
            let t = sample(i);
            let on = ribbon.point(t, tol)?;
            gap = gap.max(surface.point_at(t, 0.0, tol)?.distance(on + shift));
            if i == 0 || i == count {
                continue;
            }
            if ribbon.fan.is_some() {
                continue;
            }
            // Beside a point side the tangent plane turns at the corner:
            // the net's first span there cannot follow it, read past it.
            #[expect(clippy::cast_precision_loss, reason = "a net of a few hundred")]
            let first = 1.0 / (net - 1) as f64;
            if (exact.ribbons[(k + n - 1) % n].fan.is_some() && t < first)
                || (exact.ribbons[(k + 1) % n].fan.is_some() && t > 1.0 - first)
            {
                continue;
            }
            let (du, dv) = surface.d1_at(t, 0.0, tol)?;
            let support = support_normal(ribbon.side.support_at(t), on, tol)?;
            angle = angle.max(sine(du.cross(dv), support));
        }
    }
    // Each sector against the next along the line from their shared corner
    // to the centre, the angle read off the corner and short of the pole.
    for k in 0..n {
        let (a, b) = (&surfaces[k], &surfaces[(k + 1) % n]);
        for i in 0..count {
            let v = sample(i);
            gap = gap.max(a.point_at(1.0, v, tol)?.distance(b.point_at(0.0, v, tol)?));
            if i == 0 {
                continue;
            }
            let (du, dv) = a.d1_at(1.0, v, tol)?;
            let (eu, ev) = b.d1_at(0.0, v, tol)?;
            angle = angle.max(sine(du.cross(dv), eu.cross(ev)));
        }
    }
    Ok((gap, angle))
}

/// The faces on `surfaces`, one on each side's sector: bounded by the
/// side's edge, the line from its last corner to the centre, a pole there,
/// and the line back from the centre to its first corner, each line one
/// edge shared by the two sectors beside it, on the first's `u = 0` and the
/// other's `u = 1`. The edges are widened to the gap measured.
fn sector_faces(
    model: &mut Model,
    sides: &[HoleSide],
    exact: &Transfinite,
    surfaces: &[BSplineSurface],
    gap: f64,
    mut cap: Option<&mut Cap>,
    tol: Tolerances,
) -> OgeomResult<Vec<Shape>> {
    // Each sector's side, `None` for a point side.
    let mut real = sides.iter();
    let of: Vec<Option<&HoleSide>> = exact
        .ribbons
        .iter()
        .map(|r| if r.fan.is_some() { None } else { real.next() })
        .collect();
    let n = of.len();
    let widened = Tolerance::new_in(gap + tol.confusion(), tol)?;
    let line = |from: Point2, to: Point2, (a, b): (f64, f64)| -> OgeomResult<BSpline2d> {
        BSpline2d::new(KnotVector::new(vec![a, a, b, b], 1)?, vec![from, to], tol)
    };
    let (o, x, y, xy) = (
        Point2::new(0.0, 0.0),
        Point2::new(1.0, 0.0),
        Point2::new(0.0, 1.0),
        Point2::new(1.0, 1.0),
    );
    let mut starts: Vec<Option<Shape>> = Vec::with_capacity(n);
    for side in &of {
        let Some(side) = side else {
            starts.push(None);
            continue;
        };
        let (edge, forward) = side
            .pieces
            .first()
            .map_or((&side.edge, side.forward), |p| (&p.edge, p.forward));
        let Some((p, q)) = ogeom_algo::edge_vertices(model, edge)? else {
            ogeom_bail!(Construction, "a vertex patch's side has no vertices");
        };
        starts.push(Some(if forward { p } else { q }));
    }
    // A point side starts where the side after it does.
    let starts: Vec<Shape> = (0..n)
        .map(|k| starts[k].clone().or_else(|| starts[(k + 1) % n].clone()))
        .collect::<Option<_>>()
        .ok_or_else(|| ogeom_core::OgeomError::Construction("two point sides in a row".into()))?;
    let ids: Vec<_> = surfaces
        .iter()
        .map(|s| model.geometry_mut().add_surface(s.clone().into()))
        .collect();
    let centre = ogeom_algo::make_vertex(model, surfaces[0].point_at(0.0, 1.0, tol)?).shape;
    model.widen(&centre, widened)?;
    let first_v = if let Some(cut) = cap.as_deref_mut() {
        cut.prepare(surfaces, tol)?
    } else {
        0.0
    };
    let mut spokes = Vec::with_capacity(n);
    for k in 0..n {
        let curve = surfaces[k].iso_u_curve(0.0, tol)?;
        let v = if k == 0 { first_v } else { 0.0 };
        let start = if v > 0.0 {
            ogeom_algo::make_vertex(model, curve.point_at(v, tol)?).shape
        } else {
            starts[k].clone()
        };
        let edge = ogeom_algo::make_edge_between(
            model,
            Curve::BSpline(curve),
            (v, 1.0),
            &start,
            &centre,
            tol,
        )?
        .shape;
        let before = (k + n - 1) % n;
        for (id, (from, to)) in [
            (ids[k], (Point2::new(0.0, v), y)),
            (ids[before], (Point2::new(1.0, v), xy)),
        ] {
            ogeom_algo::attach_pcurve(
                model,
                &edge,
                line(from, to, (v, 1.0))?.into(),
                id,
                Location::identity(),
                (v, 1.0),
            )?;
        }
        model.widen(&edge, widened)?;
        spokes.push(edge);
    }
    let mut faces = Vec::with_capacity(n);
    for (k, side) in of.iter().enumerate() {
        let degenerate = |model: &mut Model, at: &Shape| -> OgeomResult<Shape> {
            let mut data = EdgeData::new_in(tol);
            data.degenerate = true;
            model.add_edge(data, &[at.clone(), at.clone()])
        };
        let Some(side) = side else {
            // A point side's sector: the two spokes from the point, the
            // pole at the centre, and the point's own collapsed edge.
            let point = degenerate(model, &starts[k])?;
            ogeom_algo::attach_pcurve(
                model,
                &point,
                line(o, x, (0.0, 1.0))?.into(),
                ids[k],
                Location::identity(),
                (0.0, 1.0),
            )?;
            let pole = degenerate(model, &centre)?;
            ogeom_algo::attach_pcurve(
                model,
                &pole,
                line(xy, y, (0.0, 1.0))?.into(),
                ids[k],
                Location::identity(),
                (0.0, 1.0),
            )?;
            let walked = vec![
                point,
                spokes[(k + 1) % n].clone(),
                pole,
                spokes[k].reversed(),
            ];
            let wire = ogeom_algo::make_wire(model, &walked, tol)?.shape;
            faces.push(
                ogeom_algo::make_face_on(model, ids[k], std::slice::from_ref(&wire), tol)?.shape,
            );
            continue;
        };
        let mut range = side.range;
        let (mut from, mut to) = if side.forward { (o, x) } else { (x, o) };
        let mut trace = None;
        if let Some(cut) = cap.as_deref_mut().filter(|_| k == 0 || k + 1 == n) {
            let first = k == 0;
            let (p, q) = ogeom_algo::edge_vertices(model, &side.edge)?.ok_or_else(|| {
                ogeom_core::ogeom_err!(Construction, "a trimmed side has no vertices")
            })?;
            (_, range) =
                ogeom_algo::placed_edge_curve(model, &side.edge, tol)?.ok_or_else(|| {
                    ogeom_core::ogeom_err!(Construction, "a trimmed side has no curve")
                })?;
            let (tip, u) = if side.forward == first {
                (p, range.0)
            } else {
                (q, range.1)
            };
            let u = if side.forward { u } else { 1.0 - u };
            if side.forward == first {
                from.x = u;
            } else {
                to.x = u;
            }
            let (seam, _) = ogeom_algo::edge_vertices(model, &spokes[0])?.ok_or_else(|| {
                ogeom_core::ogeom_err!(Construction, "a clipped spoke has no start")
            })?;
            let edge = cut.edge(
                model,
                &surfaces[k],
                ids[k],
                (&tip, u),
                (&seam, first_v),
                first,
                tol,
            )?;
            cut.trace
                .push(if first { edge.clone() } else { edge.reversed() });
            trace = Some(edge);
        }
        let mut walked =
            Vec::with_capacity(3 + side.pieces.len().max(1) + usize::from(trace.is_some()));
        let mut attach = |edge: &Shape, range, forward, start, end| -> OgeomResult<()> {
            ogeom_algo::attach_pcurve(
                model,
                edge,
                line(start, end, range)?.into(),
                ids[k],
                Location::identity(),
                range,
            )?;
            model.widen(edge, widened)?;
            walked.push(if forward {
                edge.clone()
            } else {
                edge.reversed()
            });
            Ok(())
        };
        if side.pieces.is_empty() {
            attach(&side.edge, range, side.forward, from, to)?;
        } else {
            for p in &side.pieces {
                let (lo, hi) = p.along;
                let (a, b) = if p.forward { (lo, hi) } else { (hi, lo) };
                attach(
                    &p.edge,
                    p.range,
                    p.forward,
                    Point2::new(a, 0.),
                    Point2::new(b, 0.),
                )?;
            }
        }
        let pole = {
            let mut data = EdgeData::new_in(tol);
            data.degenerate = true;
            model.add_edge(data, &[centre.clone(), centre.clone()])?
        };
        ogeom_algo::attach_pcurve(
            model,
            &pole,
            line(xy, y, (0.0, 1.0))?.into(),
            ids[k],
            Location::identity(),
            (0.0, 1.0),
        )?;
        walked.extend([spokes[(k + 1) % n].clone(), pole, spokes[k].reversed()]);
        if let Some(edge) = trace {
            if k == 0 {
                walked.push(edge.reversed());
            } else {
                walked.insert(1, edge);
            }
        }
        let wire = ogeom_algo::make_wire(model, &walked, tol)?.shape;
        faces
            .push(ogeom_algo::make_face_on(model, ids[k], std::slice::from_ref(&wire), tol)?.shape);
    }
    for v in &starts {
        model.widen(v, widened)?;
    }
    Ok(faces)
}

/// A square collocation matrix factored by Gaussian elimination with
/// partial pivoting.
struct Collocation {
    lu: Vec<Vec<f64>>,
    pivots: Vec<usize>,
}

impl Collocation {
    fn factor(mut a: Vec<Vec<f64>>) -> OgeomResult<Self> {
        let n = a.len();
        let mut pivots = Vec::with_capacity(n);
        for k in 0..n {
            let p = (k..n)
                .max_by(|x, y| a[*x][k].abs().total_cmp(&a[*y][k].abs()))
                .unwrap_or(k);
            if a[p][k].abs() <= f64::EPSILON {
                ogeom_bail!(Construction, "a vertex patch's interpolation is singular");
            }
            a.swap(k, p);
            pivots.push(p);
            let (upper, lower) = a.split_at_mut(k + 1);
            let pivot = &upper[k];
            for row in lower.iter_mut() {
                let factor = row[k] / pivot[k];
                row[k] = factor;
                for (x, p) in row[k + 1..].iter_mut().zip(&pivot[k + 1..]) {
                    *x -= factor * p;
                }
            }
        }
        Ok(Self { lu: a, pivots })
    }

    /// The solution for the right-hand side `b`, its points read as
    /// vectors.
    fn apply(&self, b: &[Point]) -> Vec<Point> {
        let n = self.lu.len();
        let mut x: Vec<Vector> = b.iter().map(|p| p.to_vector()).collect();
        for (k, &p) in self.pivots.iter().enumerate() {
            x.swap(k, p);
        }
        for r in 0..n {
            for c in 0..r {
                let sub = x[c] * self.lu[r][c];
                x[r] -= sub;
            }
        }
        for r in (0..n).rev() {
            for c in r + 1..n {
                let sub = x[c] * self.lu[r][c];
                x[r] -= sub;
            }
            x[r] /= self.lu[r][r];
        }
        x.into_iter().map(Point::from_vector).collect()
    }
}

/// The widest gap between `surface`'s sides and the exact sides' curves,
/// and the widest angle between its normal there and the supports', read
/// at eight points per interpolation span along each side, the angle
/// read short of the corners.
fn measured(
    exact: &Transfinite,
    surface: &BSplineSurface,
    net: usize,
    tol: Tolerances,
) -> OgeomResult<(f64, f64)> {
    let n = exact.ribbons.len();
    #[expect(clippy::cast_precision_loss, reason = "a net of a few hundred")]
    let first = 1.0 / (net - 1) as f64;
    let count = 8 * (NET - 1);
    let (mut gap, mut angle) = (0.0f64, 0.0f64);
    for (i, ribbon) in exact.ribbons.iter().enumerate() {
        for k in 0..=count {
            #[expect(clippy::cast_precision_loss, reason = "a few hundred samples")]
            let s = k as f64 / count as f64;
            let (u, v) = match (exact.ribbons.len(), i) {
                (_, 0) => (s, 0.0),
                (_, 1) => (1.0, s),
                (4, 2) => (1.0 - s, 1.0),
                _ => (0.0, 1.0 - s),
            };
            if exact.ribbons.len() == 3 && v >= 1.0 {
                continue;
            }
            let p = surface.point_at(u, v, tol)?;
            let on = ribbon.point(s, tol)?;
            gap = gap.max(p.distance(on));
            // At the hole's corners the surface's two tangents are the
            // sides' own, taken exactly from the derivatives it
            // interpolates, both in the face both strips touch there: its
            // tangent plane is that face's, and where the hole runs
            // straight on the chart has no normal to read. The samples
            // beside each corner read the surface's.
            if k == 0 || k == count {
                continue;
            }
            // Beside a point side the tangent plane turns at the corner:
            // the net's first span there cannot follow it, read past it.
            if ribbon.fan.is_some()
                || (exact.ribbons[(i + n - 1) % n].fan.is_some() && s < first)
                || (exact.ribbons[(i + 1) % n].fan.is_some() && s > 1.0 - first)
            {
                continue;
            }
            let (du, dv) = surface.d1_at(u, v, tol)?;
            let n = du.cross(dv);

            let support = support_normal(ribbon.side.support_at(s), on, tol)?;
            let sine = n.cross(support).magnitude() / n.magnitude();
            angle = angle.max(sine.clamp(0.0, 1.0).asin());
        }
    }
    Ok((gap, angle))
}

/// The finest net a single patch is refitted on where [`NET`] misses.
const FINEST_NET: usize = 8 * (NET - 1) + 1;

/// The interpolation points along each direction of each part of a split
/// patch: twice as fine as [`NET`], each part's exact patch turning faster.
const SPLIT_NET: usize = 4 * (NET - 1) + 1;

/// Where across the square a patch of four sides is split in two: where
/// its second and fourth sides each run from one edge into another, a
/// join of two surfaces bending opposite ways (a convex round's end running
/// on into a concave one's) that one smooth surface cannot follow, both at
/// the same `v`. `None` for any other.
fn split_at(sides: &[HoleSide]) -> Option<f64> {
    if sides.len() != 4 || sides[0].bends() || sides[2].bends() {
        return None;
    }
    let join = |s: &HoleSide| match s.pieces.as_slice() {
        [a, _] if s.bends() => Some(a.along.1),
        _ => None,
    };
    let (right, left) = (join(&sides[1])?, join(&sides[3])?);
    ((right - (1.0 - left)).abs() <= 1e-9).then_some(right)
}

/// The exact patch over `lo..hi` of the square's `v`, taken onto a square
/// of its own.
struct Part<'a> {
    across: &'a Across<'a>,
    lo: f64,
    hi: f64,
}

impl Part<'_> {
    /// The exact patch's derivative in `v` at `(u, v)`: the sides' own at
    /// the square's bottom and top, by differences a millionth apart
    /// between.
    fn rate(&self, u: f64, v: f64) -> OgeomResult<Vector> {
        if v <= 0.0 {
            return self.across.dv_bottom(u);
        }
        if v >= 1.0 {
            return self.across.dv_top(u);
        }
        let h = 1e-6;
        Ok((self.across.point(u, v + h)? - self.across.point(u, v - h)?) / (2.0 * h))
    }

    fn at(&self, w: f64) -> f64 {
        self.lo + (self.hi - self.lo) * w
    }
}

impl Data for Part<'_> {
    fn point(&self, u: f64, w: f64) -> OgeomResult<Point> {
        self.across.point(u, self.at(w))
    }

    fn dv_bottom(&self, u: f64) -> OgeomResult<Vector> {
        Ok(self.rate(u, self.lo)? * (self.hi - self.lo))
    }

    fn dv_top(&self, u: f64) -> OgeomResult<Vector> {
        Ok(self.rate(u, self.hi)? * (self.hi - self.lo))
    }

    fn du_left(&self, w: f64) -> OgeomResult<Vector> {
        self.across.du_left(self.at(w))
    }

    fn du_right(&self, w: f64) -> OgeomResult<Vector> {
        self.across.du_right(self.at(w))
    }
}

/// The exact patch over `lo..hi` of the square's `u`, taken onto a square
/// of its own.
struct AcrossU<'a> {
    across: &'a Across<'a>,
    lo: f64,
    hi: f64,
}

impl AcrossU<'_> {
    fn at(&self, w: f64) -> f64 {
        (self.hi - self.lo).mul_add(w, self.lo)
    }

    /// The exact patch's derivative in `u` at `(u, v)`: the sides' own at
    /// the square's left and right, by differences a millionth apart
    /// between.
    fn rate(&self, u: f64, v: f64) -> OgeomResult<Vector> {
        if u <= 0.0 {
            return self.across.du_left(v);
        }
        if u >= 1.0 {
            return self.across.du_right(v);
        }
        let h = 1e-6;
        let (a, b) = (self.across.point(u - h, v)?, self.across.point(u + h, v)?);
        Ok((b - a) / (2.0 * h))
    }
}

impl Data for AcrossU<'_> {
    fn point(&self, w: f64, v: f64) -> OgeomResult<Point> {
        self.across.point(self.at(w), v)
    }

    fn dv_bottom(&self, w: f64) -> OgeomResult<Vector> {
        self.across.dv_bottom(self.at(w))
    }

    fn dv_top(&self, w: f64) -> OgeomResult<Vector> {
        self.across.dv_top(self.at(w))
    }

    fn du_left(&self, v: f64) -> OgeomResult<Vector> {
        Ok(self.rate(self.lo, v)? * (self.hi - self.lo))
    }

    fn du_right(&self, v: f64) -> OgeomResult<Vector> {
        Ok(self.rate(self.hi, v)? * (self.hi - self.lo))
    }
}

/// The patch of three sides fitted on each side of the line `u = at` (from
/// its first side's join to the pole), the two joined there into one
/// surface with a knot line: each part's derivative across the line is
/// the exact patch's, so the two meet C1. One face, and what it achieved.
fn knotted_patch(
    model: &mut Model,
    sides: &[HoleSide],
    exact: &Transfinite,
    at: f64,
    tol: Tolerances,
) -> OgeomResult<CornerPatch> {
    let across = Across { exact, tol };
    let mut parts = Vec::with_capacity(2);
    for (lo, hi) in [(0.0, at), (at, 1.0)] {
        parts.push(interpolated_on(
            &AcrossU {
                across: &across,
                lo,
                hi,
            },
            SPLIT_NET,
            tol,
        )?);
    }
    let [left, right] = [&parts[0], &parts[1]];
    let (lu, ru) = (left.u_knots().knots(), right.u_knots().knots());
    let mut knots: Vec<f64> = vec![0.0; 4];
    knots.extend(lu[4..lu.len() - 4].iter().map(|k| k * at));
    knots.extend([at; 3]);
    knots.extend(
        ru[4..ru.len() - 4]
            .iter()
            .map(|k| (1.0 - at).mul_add(*k, at)),
    );
    knots.extend([1.0; 4]);
    let (lg, rg) = (left.grid(), right.grid());
    let (nl, nr, nv) = (lg.u_count(), rg.u_count(), lg.v_count());
    if rg.v_count() != nv {
        ogeom_core::ogeom_bail!(Construction, "a knotted patch's parts differ across");
    }
    let mut control = Vec::with_capacity((nl + nr - 1) * nv);
    for i in 0..nl {
        for j in 0..nv {
            control.push(lg.points()[i * nv + j].point());
        }
    }
    for i in 1..nr {
        for j in 0..nv {
            control.push(rg.points()[i * nv + j].point());
        }
    }
    let surface = BSplineSurface::new(
        KnotVector::new(knots, 3)?,
        left.v_knots().clone(),
        &ControlGrid::new(control, nl + nr - 1, nv)?,
        tol,
    )?;
    let (gap, angle) = measured(exact, &surface, SPLIT_NET, tol)?;
    let mut off = 0.0f64;
    #[expect(clippy::cast_precision_loss, reason = "a net of thirty-three")]
    let step = 1.0 / (NET - 1) as f64;
    for i in 0..NET - 1 {
        for j in 0..NET - 1 {
            #[expect(clippy::cast_precision_loss, reason = "a net of thirty-three")]
            let (u, v) = ((i as f64 + 0.5) * step, (j as f64 + 0.5) * step);
            off = off.max(surface.point_at(u, v, tol)?.distance(across.point(u, v)?));
        }
    }
    let face = face_on(model, sides, surface, gap, tol)?;
    Ok(CornerPatch {
        faces: vec![face],
        gap,
        angle,
        off: Some(off),
    })
}

/// The patch of four sides split at `at` across the square: a face on each
/// part, below and above, each fitted on its own, so the join its second
/// and fourth sides run through falls on the line between them; and what
/// they achieved, each measured against its sides and the two against each
/// other along that line.
fn split_patch(
    model: &mut Model,
    sides: &[HoleSide],
    exact: &Transfinite,
    at: f64,
    tol: Tolerances,
) -> OgeomResult<CornerPatch> {
    let across = Across { exact, tol };
    let parts = [(0.0, at), (at, 1.0)];
    let mut surfaces = Vec::with_capacity(2);
    for (lo, hi) in parts {
        surfaces.push(interpolated_on(
            &Part {
                across: &across,
                lo,
                hi,
            },
            SPLIT_NET,
            tol,
        )?);
    }
    let sine = |a: Vector, b: Vector| {
        (a.cross(b).magnitude() / (a.magnitude() * b.magnitude()))
            .clamp(0.0, 1.0)
            .asin()
    };
    let chart = |v: f64| -> (usize, f64) {
        if v <= at {
            (0, v / at)
        } else {
            (1, (v - at) / (1.0 - at))
        }
    };
    let count = 8 * (NET - 1);
    #[expect(clippy::cast_precision_loss, reason = "a few hundred samples")]
    let sample = |i: usize| i as f64 / count as f64;
    let (mut gap, mut angle, mut off) = (0.0f64, 0.0f64, 0.0f64);
    for (i, ribbon) in exact.ribbons.iter().enumerate() {
        for k in 0..=count {
            let s = sample(k);
            let (u, v) = match i {
                0 => (s, 0.0),
                1 => (1.0, s),
                2 => (1.0 - s, 1.0),
                _ => (0.0, 1.0 - s),
            };
            let (part, w) = chart(v);
            let on = ribbon.point(s, tol)?;
            gap = gap.max(surfaces[part].point_at(u, w, tol)?.distance(on));
            if k == 0 || k == count {
                continue;
            }
            let (du, dv) = surfaces[part].d1_at(u, w, tol)?;
            let support = support_normal(ribbon.side.support_at(s), on, tol)?;
            angle = angle.max(sine(du.cross(dv), support));
        }
    }
    for k in 0..=count {
        let u = sample(k);
        let (a, b) = (&surfaces[0], &surfaces[1]);
        gap = gap.max(a.point_at(u, 1.0, tol)?.distance(b.point_at(u, 0.0, tol)?));
        if k == 0 || k == count {
            continue;
        }
        let (du, dv) = a.d1_at(u, 1.0, tol)?;
        let (eu, ev) = b.d1_at(u, 0.0, tol)?;
        angle = angle.max(sine(du.cross(dv), eu.cross(ev)));
    }
    #[expect(clippy::cast_precision_loss, reason = "a net of thirty-three")]
    let step = 1.0 / (SPLIT_NET - 1) as f64;
    for (surface, (lo, hi)) in surfaces.iter().zip(parts) {
        for i in 0..SPLIT_NET - 1 {
            for j in 0..SPLIT_NET - 1 {
                #[expect(clippy::cast_precision_loss, reason = "a net of thirty-three")]
                let (u, w) = ((i as f64 + 0.5) * step, (j as f64 + 0.5) * step);
                let p = surface.point_at(u, w, tol)?;
                off = off.max(p.distance(across.point(u, lo + (hi - lo) * w)?));
            }
        }
    }
    let faces = split_faces(model, sides, &surfaces, at, gap, tol)?;
    Ok(CornerPatch {
        faces,
        gap,
        angle,
        off: Some(off),
    })
}

/// The faces of [`split_patch`] on `surfaces`, below and above `at`: the
/// lower bounded by the first side, the second's edges up to its join, the
/// line across between the joins (one edge on the lower's top and the
/// upper's bottom) and the fourth's edges from its join; the upper by that
/// line, the rest of the second's edges, the third side and the rest of the
/// fourth's. The edges are widened to the gap measured.
fn split_faces(
    model: &mut Model,
    sides: &[HoleSide],
    surfaces: &[BSplineSurface],
    at: f64,
    gap: f64,
    tol: Tolerances,
) -> OgeomResult<Vec<Shape>> {
    let widened = Tolerance::new_in(gap + tol.confusion(), tol)?;
    let line = |from: Point2, to: Point2, (a, b): (f64, f64)| -> OgeomResult<BSpline2d> {
        BSpline2d::new(KnotVector::new(vec![a, a, b, b], 1)?, vec![from, to], tol)
    };
    let ids: Vec<_> = surfaces
        .iter()
        .map(|s| model.geometry_mut().add_surface(s.clone().into()))
        .collect();
    // Each join's vertex: where the side's first edge ends.
    let mut joins = Vec::with_capacity(2);
    for side in [&sides[1], &sides[3]] {
        let first = &side.pieces[0];
        let Some((p, q)) = ogeom_algo::edge_vertices(model, &first.edge)? else {
            ogeom_bail!(Construction, "a vertex patch's side has no vertices");
        };
        let join = if first.forward { q } else { p };
        model.widen(&join, widened)?;
        joins.push(join);
    }
    let across = ogeom_algo::make_edge_between(
        model,
        Curve::BSpline(surfaces[0].iso_v_curve(1.0, tol)?),
        (0.0, 1.0),
        &joins[1],
        &joins[0],
        tol,
    )?
    .shape;
    for (id, v) in [(ids[0], 1.0), (ids[1], 0.0)] {
        ogeom_algo::attach_pcurve(
            model,
            &across,
            line(Point2::new(0.0, v), Point2::new(1.0, v), (0.0, 1.0))?.into(),
            id,
            Location::identity(),
            (0.0, 1.0),
        )?;
    }
    model.widen(&across, widened)?;
    // Where a side's point `s` along it stands on the square.
    let square = |i: usize, s: f64| match i {
        0 => (s, 0.0),
        1 => (1.0, s),
        2 => (1.0 - s, 1.0),
        _ => (0.0, 1.0 - s),
    };
    let reach = 1e-9;
    let mut faces = Vec::with_capacity(2);
    for (k, (lo, hi)) in [(0.0, at), (at, 1.0)].into_iter().enumerate() {
        let mut walked = Vec::new();
        if k == 1 {
            walked.push(across.clone());
        }
        for (i, side) in sides.iter().enumerate() {
            for (edge, (a, b), forward, (s0, s1)) in side.edges() {
                let (v0, v1) = (square(i, s0).1, square(i, s1).1);
                if v0.min(v1) < lo - reach || v0.max(v1) > hi + reach {
                    continue;
                }
                let chart = |s: f64| {
                    let (u, v) = square(i, s);
                    Point2::new(u, (v - lo) / (hi - lo))
                };
                let (start, end) = if forward {
                    (chart(s0), chart(s1))
                } else {
                    (chart(s1), chart(s0))
                };
                ogeom_algo::attach_pcurve(
                    model,
                    &edge,
                    line(start, end, (a, b))?.into(),
                    ids[k],
                    Location::identity(),
                    (a, b),
                )?;
                model.widen(&edge, widened)?;
                if let Some((p, q)) = ogeom_algo::edge_vertices(model, &edge)? {
                    model.widen(&p, widened)?;
                    model.widen(&q, widened)?;
                }
                walked.push(if forward { edge } else { edge.reversed() });
            }
            if k == 0 && i == 1 {
                walked.push(across.reversed());
            }
        }
        let wire = ogeom_algo::make_wire(model, &walked, tol)?.shape;
        faces
            .push(ogeom_algo::make_face_on(model, ids[k], std::slice::from_ref(&wire), tol)?.shape);
    }
    Ok(faces)
}

/// The face on `surface` bounded by the sides' edges, and a pole at the
/// third corner where there are three sides, each edge's pcurve the
/// straight side of the unit square it maps onto, the edges widened to the
/// gap measured.
fn face_on(
    model: &mut Model,
    sides: &[HoleSide],
    surface: BSplineSurface,
    gap: f64,
    tol: Tolerances,
) -> OgeomResult<Shape> {
    let id = model.geometry_mut().add_surface(surface.into());
    // Each side's ends in the unit square, in the walk's order.
    let (o, x, y, xy) = (
        Point2::new(0.0, 0.0),
        Point2::new(1.0, 0.0),
        Point2::new(0.0, 1.0),
        Point2::new(1.0, 1.0),
    );
    let corners: &[(Point2, Point2)] = if sides.len() == 4 {
        &[(o, x), (x, xy), (xy, y), (y, o)]
    } else {
        &[(o, x), (x, xy), (y, o)]
    };
    let widened = Tolerance::new_in(gap + tol.confusion(), tol)?;
    let mut walked = Vec::with_capacity(4);
    // How many edges the walk holds after each side.
    let mut after = Vec::with_capacity(sides.len());
    for (side, &(from, to)) in sides.iter().zip(corners) {
        let at = |x: f64| Point2::new(from.x + (to.x - from.x) * x, from.y + (to.y - from.y) * x);
        for (edge, (a, b), forward, (s0, s1)) in side.edges() {
            let (start, end) = if forward {
                (at(s0), at(s1))
            } else {
                (at(s1), at(s0))
            };
            let line =
                BSpline2d::new(KnotVector::new(vec![a, a, b, b], 1)?, vec![start, end], tol)?;
            ogeom_algo::attach_pcurve(model, &edge, line.into(), id, Location::identity(), (a, b))?;
            model.widen(&edge, widened)?;
            if let Some((p, q)) = ogeom_algo::edge_vertices(model, &edge)? {
                model.widen(&p, widened)?;
                model.widen(&q, widened)?;
            }
            walked.push(if forward { edge } else { edge.reversed() });
        }
        after.push(walked.len());
    }
    if sides.len() == 4 {
        let wire = ogeom_algo::make_wire(model, &walked, tol)?.shape;
        return Ok(ogeom_algo::make_face_on(model, id, std::slice::from_ref(&wire), tol)?.shape);
    }
    // The pole: the walk's third corner, where the second side ends.
    let Some((_, pole)) = ogeom_algo::edge_vertices(model, &walked[after[1] - 1])? else {
        ogeom_bail!(Construction, "a vertex patch's side has no vertices");
    };
    let collapsed = {
        let mut data = EdgeData::new_in(tol);
        data.degenerate = true;
        model.add_edge(data, &[pole.clone(), pole])?
    };
    let top = BSpline2d::new(
        KnotVector::new(vec![0.0, 0.0, 1.0, 1.0], 1)?,
        vec![Point2::new(1.0, 1.0), Point2::new(0.0, 1.0)],
        tol,
    )?;
    ogeom_algo::attach_pcurve(
        model,
        &collapsed,
        top.into(),
        id,
        Location::identity(),
        (0.0, 1.0),
    )?;
    walked.insert(after[1], collapsed);
    let wire = ogeom_algo::make_wire(model, &walked, tol)?.shape;
    Ok(ogeom_algo::make_face_on(model, id, std::slice::from_ref(&wire), tol)?.shape)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, reason = "test code")]
mod tests {
    use super::*;
    use crate::round::section::{PlanarSection, RoundSpec};
    use crate::support::Seat;
    use ogeom_algo::HalfSpaces;

    const T: Tolerances = Tolerances::millimetres();
    const FIT: f64 = 2e-4;

    /// One strip of a hole: its seat, radius, the face of its seat each of
    /// its ends lies on in the walk's order, and each face's station.
    struct Strip {
        seat: Seat,
        radius: f64,
        walk_from: usize,
        stations: [f64; 2],
    }

    fn seat(m: &mut Model, end: Point, normals: [Vector; 2], convex: bool) -> Seat {
        let face = ogeom_algo::make_vertex(m, Point::ORIGIN).shape;
        Seat {
            start: Point::ORIGIN,
            end,
            along: (end - Point::ORIGIN) / end.distance(Point::ORIGIN),
            normals,
            faces: [face.clone(), face],
            convex,
        }
    }

    /// The hole bounded by `strips`' skew ends, walked through `corners`.
    fn hole(m: &mut Model, corners: [Point; 3], strips: [Strip; 3]) -> [HoleSide; 3] {
        let vertices: Vec<Shape> = corners
            .iter()
            .map(|p| ogeom_algo::make_vertex(m, *p).shape)
            .collect();
        let sides: Vec<HoleSide> = strips
            .iter()
            .enumerate()
            .map(|(i, strip)| {
                let section =
                    PlanarSection::new(&strip.seat, &RoundSpec::Circular(strip.radius), T).unwrap();
                let order = section.order();
                let at = [strip.stations[order[0]], strip.stations[order[1]]];
                let (curve, range) = section.skew_end(order, at, T).unwrap();
                let forward = order[0] == strip.walk_from;
                let (from, to) = (&vertices[i], &vertices[(i + 1) % 3]);
                let (a, b) = if forward { (from, to) } else { (to, from) };
                let edge = ogeom_algo::make_edge_between(m, curve.clone(), range, a, b, T)
                    .unwrap()
                    .shape;
                let support = section.surface((-20.0, 20.0), T).unwrap();
                HoleSide {
                    edge,
                    curve,
                    range,
                    forward,
                    support,
                    pieces: Vec::new(),
                }
            })
            .collect();
        [sides[0].clone(), sides[1].clone(), sides[2].clone()]
    }

    /// A convex box corner at the origin, its material the positive octant,
    /// its edges along `x`, `y` and `z` rounded at `r[0]`, `r[1]`, `r[2]`.
    /// Each face's setback corner stands each of its edges' radii in from
    /// them: `(r1, r0, 0)` on `z = 0`, `(r2, 0, r0)` on `y = 0`, `(0, r2,
    /// r1)` on `x = 0`.
    fn box_corner(m: &mut Model, r: [f64; 3]) -> [HoleSide; 3] {
        let (x, y, z) = (
            Vector::new(1.0, 0.0, 0.0),
            Vector::new(0.0, 1.0, 0.0),
            Vector::new(0.0, 0.0, 1.0),
        );
        let corners = [
            Point::new(r[1], r[0], 0.0),
            Point::new(r[2], 0.0, r[0]),
            Point::new(0.0, r[2], r[1]),
        ];
        let strips = [
            // Along x, faces y = 0 and z = 0: from z = 0 to y = 0.
            Strip {
                seat: seat(m, Point::new(10.0, 0.0, 0.0), [-y, -z], true),
                radius: r[0],
                walk_from: 1,
                stations: [r[2], r[1]],
            },
            // Along z, faces y = 0 and x = 0: from y = 0 to x = 0.
            Strip {
                seat: seat(m, Point::new(0.0, 0.0, 10.0), [-y, -x], true),
                radius: r[2],
                walk_from: 0,
                stations: [r[0], r[1]],
            },
            // Along y, faces x = 0 and z = 0: from x = 0 to z = 0.
            Strip {
                seat: seat(m, Point::new(0.0, 10.0, 0.0), [-x, -z], true),
                radius: r[1],
                walk_from: 0,
                stations: [r[2], r[0]],
            },
        ];
        hole(m, corners, strips)
    }

    fn octant() -> HalfSpaces {
        let side = |n: Vector| HalfSpaces::Below {
            normal: n,
            at: Point::ORIGIN,
        };
        HalfSpaces::Every(vec![
            side(Vector::new(-1.0, 0.0, 0.0)),
            side(Vector::new(0.0, -1.0, 0.0)),
            side(Vector::new(0.0, 0.0, -1.0)),
        ])
    }

    /// The exact patch takes each side's curve and is tangent to its
    /// support all along it, at a corner of three different radii whose
    /// supports' twists disagree at every corner: on each side, to
    /// rounding; its normal there, read by central differences, to a
    /// millionth of a radian.
    #[test]
    fn the_exact_patch_takes_each_side_and_its_support_s_tangent_plane() {
        let mut m = Model::new();
        let sides = box_corner(&mut m, [1.0, 1.5, 2.0]);
        let patch = Transfinite::new(&sides, T).unwrap();
        for (i, side) in sides.iter().enumerate() {
            let ribbon = &patch.ribbons[i];
            for k in 1..20 {
                let s = f64::from(k) / 20.0;
                let mut l = [0.0; 3];
                l[i] = 1.0 - s;
                l[(i + 1) % 3] = s;
                let on = patch.point(l, T).unwrap();
                assert!(on.distance(ribbon.point(s, T).unwrap()) < 1e-12);
                // Two directions at the side, a hundred-thousandth apart:
                // along it centrally, into the patch one-sided.
                let h = 1e-5;
                let shifted = |by: [f64; 3], k: f64| {
                    let q = [l[0] + by[0] * k, l[1] + by[1] * k, l[2] + by[2] * k];
                    patch.point(q, T).unwrap()
                };
                let mut along = [0.0; 3];
                along[i] = -1.0;
                along[(i + 1) % 3] = 1.0;
                let mut inward = [0.0; 3];
                inward[i] = -0.5;
                inward[(i + 1) % 3] = -0.5;
                inward[(i + 2) % 3] = 1.0;
                let a = shifted(along, h) - shifted(along, -h);
                // Inward one-sided, to second order: the curves end at the
                // side.
                let b = (shifted(inward, h) - on) * 4.0 - (shifted(inward, 2.0 * h) - on);
                let n = a.cross(b);
                let support = support_normal(&side.support, on, T).unwrap();
                let angle = (n.cross(support).magnitude() / n.magnitude()).asin();
                assert!(angle < 1e-6, "side {i} at {s}: {angle}");
            }
        }
    }

    /// Three straight sides on the plane `z = 0`, each supported by that
    /// plane: every ribbon lies in it, so the patch does, exactly.
    #[test]
    fn a_flat_hole_is_patched_flat() {
        let mut m = Model::new();
        let corners = [
            Point::new(0.0, 0.0, 0.0),
            Point::new(4.0, 0.0, 0.0),
            Point::new(1.0, 3.0, 0.0),
        ];
        let plane: SurfaceGeometry =
            ogeom_geom::PlaneSurface::new(ogeom_math::Plane::new(ogeom_math::Frame::WORLD)).into();
        let vertices: Vec<Shape> = corners
            .iter()
            .map(|p| ogeom_algo::make_vertex(&mut m, *p).shape)
            .collect();
        let sides: Vec<HoleSide> = (0..3)
            .map(|i| {
                let (a, b) = (corners[i], corners[(i + 1) % 3]);
                let line = ogeom_geom::LineCurve::segment(a, b, T).unwrap();
                let range = (0.0, a.distance(b));
                let edge = ogeom_algo::make_edge_between(
                    &mut m,
                    Curve::Line(line),
                    range,
                    &vertices[i],
                    &vertices[(i + 1) % 3],
                    T,
                )
                .unwrap()
                .shape;
                HoleSide {
                    edge,
                    curve: Curve::Line(line),
                    range,
                    forward: true,
                    support: plane.clone(),
                    pieces: Vec::new(),
                }
            })
            .collect();
        let patch =
            Transfinite::new(&[sides[0].clone(), sides[1].clone(), sides[2].clone()], T).unwrap();
        for i in 0..=10 {
            for j in 0..=(10 - i) {
                let l = [
                    f64::from(i) / 10.0,
                    f64::from(j) / 10.0,
                    f64::from(10 - i - j) / 10.0,
                ];
                let p = patch.point(l, T).unwrap();
                assert!(p.z.abs() < 1e-12, "{l:?}: {p:?}");
            }
        }
    }

    /// Four straight sides of a quadrilateral on `z = 0`, each supported by
    /// that plane: the four-sided patch lies in it, exactly, and takes each
    /// side.
    #[test]
    fn a_flat_four_sided_hole_is_patched_flat() {
        let mut m = Model::new();
        let corners = [
            Point::new(0.0, 0.0, 0.0),
            Point::new(5.0, 0.0, 0.0),
            Point::new(4.0, 3.0, 0.0),
            Point::new(1.0, 4.0, 0.0),
        ];
        let plane: SurfaceGeometry =
            ogeom_geom::PlaneSurface::new(ogeom_math::Plane::new(ogeom_math::Frame::WORLD)).into();
        let vertices: Vec<Shape> = corners
            .iter()
            .map(|p| ogeom_algo::make_vertex(&mut m, *p).shape)
            .collect();
        let sides: Vec<HoleSide> = (0..4)
            .map(|i| {
                let (a, b) = (corners[i], corners[(i + 1) % 4]);
                let line = ogeom_geom::LineCurve::segment(a, b, T).unwrap();
                let range = (0.0, a.distance(b));
                let edge = ogeom_algo::make_edge_between(
                    &mut m,
                    Curve::Line(line),
                    range,
                    &vertices[i],
                    &vertices[(i + 1) % 4],
                    T,
                )
                .unwrap()
                .shape;
                HoleSide {
                    edge,
                    curve: Curve::Line(line),
                    range,
                    forward: true,
                    support: plane.clone(),
                    pieces: Vec::new(),
                }
            })
            .collect();
        let patch = Transfinite::new(&sides, T).unwrap();
        for i in 0..=10 {
            for j in 0..=10 {
                let (u, v) = (f64::from(i) / 10.0, f64::from(j) / 10.0);
                let p = patch.point_square(u, v, T).unwrap();
                assert!(p.z.abs() < 1e-12, "{u} {v}: {p:?}");
            }
            let s = f64::from(i) / 10.0;
            let on = patch.point_square(s, 0.0, T).unwrap();
            assert!(on.distance(corners[0].lerp(corners[1], s)) < 1e-12);
        }
        let built = corner_patch(&mut m, &sides, T).unwrap();
        assert!(built.gap <= FIT && built.angle <= FIT, "{built:?}");
    }

    /// Five straight sides of a pentagon on `z = 0`, each supported by that
    /// plane: the five-sided patch lies in it, exactly, takes each side at
    /// its own parameter, and its five faces meet their sides and each
    /// other within the fit target.
    #[test]
    fn a_flat_five_sided_hole_is_patched_flat_on_five_faces() {
        let mut m = Model::new();
        let corners = [
            Point::new(0.0, 0.0, 0.0),
            Point::new(4.0, -0.5, 0.0),
            Point::new(5.0, 2.5, 0.0),
            Point::new(2.0, 4.5, 0.0),
            Point::new(-0.5, 3.0, 0.0),
        ];
        let plane: SurfaceGeometry =
            ogeom_geom::PlaneSurface::new(ogeom_math::Plane::new(ogeom_math::Frame::WORLD)).into();
        let vertices: Vec<Shape> = corners
            .iter()
            .map(|p| ogeom_algo::make_vertex(&mut m, *p).shape)
            .collect();
        let sides: Vec<HoleSide> = (0..5)
            .map(|i| {
                let (a, b) = (corners[i], corners[(i + 1) % 5]);
                let line = ogeom_geom::LineCurve::segment(a, b, T).unwrap();
                let range = (0.0, a.distance(b));
                let edge = ogeom_algo::make_edge_between(
                    &mut m,
                    Curve::Line(line),
                    range,
                    &vertices[i],
                    &vertices[(i + 1) % 5],
                    T,
                )
                .unwrap()
                .shape;
                HoleSide {
                    edge,
                    curve: Curve::Line(line),
                    range,
                    forward: true,
                    support: plane.clone(),
                    pieces: Vec::new(),
                }
            })
            .collect();
        let patch = Transfinite::new(&sides, T).unwrap();
        let polygon = patch.polygon();
        for i in 0..=10 {
            for j in 0..=10 {
                let p = Point2::new(-1.0 + 0.2 * f64::from(i), -1.0 + 0.2 * f64::from(j));
                // Inside the polygon: on the inner side of every side.
                let inside = (0..5).all(|k| {
                    let (a, b) = (polygon[k], polygon[(k + 1) % 5]);
                    (b.x - a.x) * (p.y - a.y) - (b.y - a.y) * (p.x - a.x) >= 0.0
                });
                if inside {
                    let q = patch.point_polygon(p, T).unwrap();
                    assert!(q.z.abs() < 1e-12, "{p:?}: {q:?}");
                }
            }
        }
        for k in 0..5 {
            let (a, b) = (polygon[k], polygon[(k + 1) % 5]);
            for i in 0..=10 {
                let t = f64::from(i) / 10.0;
                let on = Point2::new(a.x + (b.x - a.x) * t, a.y + (b.y - a.y) * t);
                let q = patch.point_polygon(on, T).unwrap();
                let want = corners[k].lerp(corners[(k + 1) % 5], t);
                assert!(q.distance(want) < 1e-12, "side {k} at {t}: {q:?}");
            }
        }
        let built = corner_patch(&mut m, &sides, T).unwrap();
        assert_eq!(built.faces.len(), 5);
        assert!(built.gap <= FIT && built.angle <= FIT, "{built:?}");
    }

    /// At a convex box corner of three different radii, the corner patch's
    /// interpolated surface meets each strip's end within the bands' fit
    /// target, in position and tangent plane, and is proved inside the
    /// corner's three planes.
    #[test]
    fn a_corner_of_three_radii_patches_within_the_fit_target() {
        let mut m = Model::new();
        let sides = box_corner(&mut m, [1.0, 1.5, 2.0]);
        let patch = corner_patch(&mut m, &sides, T).unwrap();
        assert!(patch.gap <= FIT, "gap {}", patch.gap);
        assert!(patch.angle <= FIT, "angle {}", patch.angle);
        let proved =
            ogeom_algo::certify_face_within(&m, &patch.faces[0], &octant(), FIT, T).unwrap();
        assert_eq!(proved, Ok(()), "off the exact patch {:?}", patch.off);
    }

    /// A corner rounded at 1, 3 and 2 along `x`, `y` and `z`: the strips'
    /// curvatures differ threefold, and a patch of straight ribbons stands
    /// past a face beside a corner of the hole, where a strip tangent to
    /// that face curves away from the straight line. With ribbons bending as
    /// their strips do, the patch meets its strips within the fit target and
    /// is proved inside the corner's three planes.
    #[test]
    fn a_corner_of_radii_one_three_and_two_stays_inside_its_planes() {
        let mut m = Model::new();
        let sides = box_corner(&mut m, [1.0, 3.0, 2.0]);
        let patch = corner_patch(&mut m, &sides, T).unwrap();
        assert!(patch.gap <= FIT, "gap {}", patch.gap);
        assert!(patch.angle <= FIT, "angle {}", patch.angle);
        let proved =
            ogeom_algo::certify_face_within(&m, &patch.faces[0], &octant(), FIT, T).unwrap();
        assert_eq!(proved, Ok(()), "off the exact patch {:?}", patch.off);
    }

    /// The inner vertex of an L-shaped prism, its cap `z = 0` (material
    /// above), its two sides `x = 0` (material `x >= 0` beyond `y < 0`) and
    /// `y = 0`, the edge between the sides concave and the cap's two edges
    /// convex, all rounded at 1: the convex strips' contacts on the cap run
    /// on past the vertex to the cap's setback corner `(1, 1, 0)`, their ends
    /// skew, the concave strip's end square. The patch meets every strip
    /// within the fit target and is proved inside the corner's material,
    /// the concave round's fill added.
    #[test]
    fn a_mixed_corner_patches_within_the_fit_target() {
        let mut m = Model::new();
        let r = 1.0;
        let (x, y, z) = (
            Vector::new(1.0, 0.0, 0.0),
            Vector::new(0.0, 1.0, 0.0),
            Vector::new(0.0, 0.0, 1.0),
        );
        let corners = [
            Point::new(0.0, -r, r),
            Point::new(-r, 0.0, r),
            Point::new(r, r, 0.0),
        ];
        let strips = [
            // The concave edge along z, faces x = 0 and y = 0.
            Strip {
                seat: seat(&mut m, Point::new(0.0, 0.0, 10.0), [-x, -y], false),
                radius: r,
                walk_from: 0,
                stations: [r, r],
            },
            // The cap's edge along -x, faces y = 0 and z = 0.
            Strip {
                seat: seat(&mut m, Point::new(-10.0, 0.0, 0.0), [-y, -z], true),
                radius: r,
                walk_from: 0,
                stations: [r, -r],
            },
            // The cap's edge along -y, faces x = 0 and z = 0.
            Strip {
                seat: seat(&mut m, Point::new(0.0, -10.0, 0.0), [-x, -z], true),
                radius: r,
                walk_from: 1,
                stations: [r, -r],
            },
        ];
        let sides = hole(&mut m, corners, strips);
        let patch = corner_patch(&mut m, &sides, T).unwrap();
        assert!(patch.gap <= FIT, "gap {}", patch.gap);
        assert!(patch.angle <= FIT, "angle {}", patch.angle);
        let below = |n: Vector, rise: f64| HalfSpaces::Below {
            normal: n,
            at: Point::ORIGIN + n * rise,
        };
        let region = HalfSpaces::Every(vec![
            below(-z, 0.0),
            HalfSpaces::Any(vec![
                below(-x, 0.0),
                below(-y, 0.0),
                HalfSpaces::Every(vec![below(-x, r), below(-y, r)]),
            ]),
        ]);
        let proved = ogeom_algo::certify_face_within(&m, &patch.faces[0], &region, FIT, T).unwrap();
        assert_eq!(proved, Ok(()), "off the exact patch {:?}", patch.off);
    }
}
