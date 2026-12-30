//! Whether an edge's curves are shown to agree at each parameter of its
//! curve in space's range, for the writer's same-parameter flag and the
//! claim the reader makes.
//!
//! A file's flag tells the application that reads it that it need not
//! measure the edge, and the claim read tells every algorithm here the
//! same, so [`proven`] says yes only where a closed form shows it, never
//! from samples. `D(t)` is the edge's curve in space less a chart
//! curve lifted through its surface, both in the edge's frame, where the
//! edge's tolerance is stated: the curve placed by its own record, the
//! lifted chart by each placement the file writes it at. The two are
//! matched end to end, which is the file's reading where the writer states
//! the chart over its curve's range to the bit. Each side is cut, along
//! its parameter, into pieces in one of two forms:
//!
//! - A polynomial piece in Bezier form: a line, a span of a polynomial
//!   spline (by its polar form at the span's ends), or such a chart lifted
//!   where the lift is affine: through a plane, or along a ruling of a
//!   cylinder, a cone or an extrusion.
//! - A ring, `c + x cos a + y sin a` with the angle `a` affine in the
//!   parameter: a circle, an ellipse, either charted on a plane, and a
//!   chart line of constant `u` or `v` on a cylinder, a cone, a sphere, a
//!   torus or a revolution that lifts to one.
//!
//! A chart line of constant `u` on a revolution, of constant `v` on an
//! extrusion, and of either on a polynomial spline surface (its iso
//! curve), lifts to its basis curve's pieces. On a cylinder, a cone, a
//! sphere or a torus a chart within a hair of such a line is lifted as the
//! line through the middle of its hull, plus the surface's speed across it
//! times half the hull's width; anywhere else the line must be exact. A
//! chart on a trim lifts through the surface trimmed, and one on an offset
//! of an analytic surface through the analytic surface the offset is over
//! the chart's reach, its frame and radii a rounding of the offset's size
//! off.
//!
//! Both sides are then cut at each other's breaks. On each cut, two
//! polynomial pieces raised to one degree differ by the polynomial of
//! their control points' differences, within those points' hull, which is
//! halved, up to [`SPLITS`] times, while it misses the tolerance and no end
//! shows the two apart. Two rings differ by `A + B cos a + C sin a` plus
//! what their angular rates part by, at most `|A|` plus the largest
//! singular value of `[B C]` plus that part, and a ring of no size is a
//! point. Any other pair (a ring against a polynomial), a rational spline,
//! an offset curve, any other offset surface, a hyperbola, a number that
//! is not finite, or a parameter past a domain that does not repeat, shows
//! nothing, and the edge is not proven. A line, and the closed `v` window
//! of a cylinder, a cone or a sphere, may be read up to the parametric
//! tolerance past its end, which an evaluation clamps: the bound adds the
//! step times the speed there.
//!
//! Arithmetic is trusted to a rounding. Each bound adds sixty-four units
//! of rounding on the size and the speed of what it compares, on the
//! parameters its lifts read and on what a placement moves; eight units
//! on the size for each level of de Casteljau's or de Boor's algorithm
//! the points went through, which grows with the degree and the halvings
//! ([`levels`]); and each map of one parameter onto another the rounding
//! of its ends. A placement that scales scales what the maps blur.

use ogeom_core::Tolerances;
use ogeom_geom::{
    Curve, Curve3d as _, PlanarCurve, Surface as _, SurfaceGeometry, Trimmed2d, TrimmedCurve,
};
use ogeom_math::{Point, Transform, TransformKind, Vector};
use ogeom_topo::{EdgeData, EdgeRepr, Location, Model};

/// Units of rounding each bound allows on the size of what it compares,
/// for what a lift and a placement compute; see [`levels`] for the rest.
const ROUNDING: f64 = 64.0 * f64::EPSILON;

/// Units of rounding one level of de Casteljau's or de Boor's algorithm
/// may move a point by, on the size of the largest point it reads. A lerp
/// `a + t (b - a)`, `t` in `[0, 1]`, rounds its ratio `t` (two subtractions
/// and a division, a unit and a half of `t`, so up to three units of that
/// point, `|b - a|` being at most twice it), the difference (one unit) and
/// the fused multiply and add (half a unit): four and a half units on each
/// coordinate, under eight across three. A level's points are convex
/// combinations of the last's, so what earlier levels moved them by does
/// not grow, and the levels add.
const PER_LEVEL: f64 = 8.0 * f64::EPSILON;

/// Whether every chart curve of the edge is shown to stay within the
/// edge's tolerance of its curve in space at each parameter over the
/// curve's range, read in the edge's own frame: the curve placed where
/// its record puts it, each chart lifted through its surface and placed
/// at each placement `placements` gives for the representation at that
/// index, as the file writes a line for each. An edge with no curve in
/// space is not shown; one with no chart has nothing to disagree.
///
/// The caller must write each chart over the range its curve in space is
/// written over, to the bit: the chart is read here over its own range,
/// matched to the curve's end to end, which is the file's reading only
/// then.
pub(super) fn proven(
    model: &Model,
    data: &EdgeData,
    tol: Tolerances,
    placements: &dyn Fn(usize) -> Vec<Location>,
) -> bool {
    let Some(EdgeRepr::Curve3d {
        curve,
        range,
        location,
    }) = data.curve3d()
    else {
        return false;
    };
    let Some(space) = model.geometry().curve(*curve) else {
        return false;
    };
    // The edge's tolerance is a length in the frame its records place
    // its curves in, which is where the two are compared.
    let allowed = data.tolerance.get();
    let slack = tol.parametric();
    let Ok(at) = location.composed(model.datums()) else {
        return false;
    };
    let Some(own) = space_pieces(space, *range, slack) else {
        return false;
    };
    let own: Vec<Piece<3>> = own.iter().map(|p| p.transformed(&at)).collect();
    for (index, representation) in data.representations.iter().enumerate() {
        let (charts, prange, surface) = match representation {
            EdgeRepr::PCurve {
                curve,
                range,
                surface,
                ..
            } => ([Some(*curve), None], *range, *surface),
            EdgeRepr::Seam {
                forward,
                reversed,
                range,
                surface,
                ..
            } => ([Some(*forward), Some(*reversed)], *range, *surface),
            _ => continue,
        };
        let Some(on) = model.geometry().surface(surface) else {
            return false;
        };
        let seen = placements(index);
        if seen.is_empty() {
            return false;
        }
        for chart in charts.into_iter().flatten() {
            let Some(geometry) = model.geometry().pcurve(chart) else {
                return false;
            };
            let Some(lifted) = chart_pieces(geometry, prange, slack)
                .and_then(|pieces| lift(on, &pieces, slack, tol))
                .and_then(|pieces| mapped(pieces, prange, *range))
            else {
                return false;
            };
            for placement in &seen {
                let Ok(by) = placement.composed(model.datums()) else {
                    return false;
                };
                let placed: Vec<Piece<3>> = lifted.iter().map(|p| p.transformed(&by)).collect();
                if !apart(&own, &placed, allowed).is_some_and(|bound| bound <= allowed) {
                    return false;
                }
            }
        }
    }
    true
}

/// The largest of some sizes, or NaN where one is NaN: a NaN in a fold
/// by `f64::max` would be dropped.
fn most(sizes: impl IntoIterator<Item = f64>) -> f64 {
    sizes.into_iter().fold(0.0, |m, x| {
        if m.is_nan() || x.is_nan() {
            f64::NAN
        } else {
            m.max(x)
        }
    })
}

// --- pieces ------------------------------------------------------------------

/// A stretch of a curve over `[lo, hi]` of some parameter, its shape over
/// `lambda` in `[0, 1]` running from `lo` to `hi`.
#[derive(Debug, Clone)]
struct Piece<const N: usize> {
    lo: f64,
    hi: f64,
    shape: Form<N>,
    /// How far rounding in the maps that brought it here may have moved
    /// its points.
    blur: f64,
}

#[derive(Debug, Clone)]
enum Form<const N: usize> {
    /// A polynomial in Bezier form.
    Bezier(Vec<[f64; N]>),
    /// `c + x cos a + y sin a`, `a` running from `from` to `to`.
    Ring {
        c: [f64; N],
        x: [f64; N],
        y: [f64; N],
        from: f64,
        to: f64,
    },
}

fn sub<const N: usize>(a: [f64; N], b: [f64; N]) -> [f64; N] {
    core::array::from_fn(|k| a[k] - b[k])
}

fn norm<const N: usize>(a: [f64; N]) -> f64 {
    a.iter().map(|x| x * x).sum::<f64>().sqrt()
}

/// `a + t (b - a)`, exact in a coordinate the two share.
fn lerp<const N: usize>(a: [f64; N], b: [f64; N], t: f64) -> [f64; N] {
    core::array::from_fn(|k| t.mul_add(b[k] - a[k], a[k]))
}

fn dot<const N: usize>(a: [f64; N], b: [f64; N]) -> f64 {
    a.iter().zip(&b).map(|(x, y)| x * y).sum()
}

fn scaled<const N: usize>(a: [f64; N], s: f64) -> [f64; N] {
    core::array::from_fn(|k| a[k] * s)
}

fn added<const N: usize>(a: [f64; N], b: [f64; N]) -> [f64; N] {
    core::array::from_fn(|k| a[k] + b[k])
}

const fn p3(p: Point) -> [f64; 3] {
    [p.x, p.y, p.z]
}

const fn v3(v: Vector) -> [f64; 3] {
    [v.x, v.y, v.z]
}

impl<const N: usize> Form<N> {
    /// The largest size of a point, plus what rounding of the parameter
    /// moves it by.
    fn size(&self) -> f64 {
        match self {
            Self::Bezier(points) => most(points.iter().map(|p| norm(*p))),
            Self::Ring { c, x, y, from, to } => {
                (norm(*x) + norm(*y)).mul_add(1.0 + from.abs().max(to.abs()), norm(*c))
            }
        }
    }

    /// A bound on the speed along `lambda`.
    fn speed(&self) -> f64 {
        match self {
            Self::Bezier(points) => {
                let legs = most(points.windows(2).map(|w| norm(sub(w[1], w[0]))));
                legs * f64::from(u32::try_from(points.len().saturating_sub(1)).unwrap_or(u32::MAX))
            }
            Self::Ring { x, y, from, to, .. } => (to - from).abs() * (norm(*x) + norm(*y)),
        }
    }

    /// The shape run the other way.
    fn reversed(self) -> Self {
        match self {
            Self::Bezier(mut points) => {
                points.reverse();
                Self::Bezier(points)
            }
            Self::Ring { c, x, y, from, to } => Self::Ring {
                c,
                x,
                y,
                from: to,
                to: from,
            },
        }
    }

    /// The shape over `lambda` in `[a, b]`, stretched onto `[0, 1]`.
    fn restricted(&self, a: f64, b: f64) -> Self {
        match self {
            Self::Bezier(points) => {
                let degree = points.len() - 1;
                Self::Bezier(
                    (0..=degree)
                        .map(|i| {
                            let mut args = vec![a; degree - i];
                            args.extend(core::iter::repeat_n(b, i));
                            bezier_blossom(points, &args)
                        })
                        .collect(),
                )
            }
            Self::Ring { c, x, y, from, to } => Self::Ring {
                c: *c,
                x: *x,
                y: *y,
                from: a.mul_add(to - from, *from),
                to: b.mul_add(to - from, *from),
            },
        }
    }
}

impl<const N: usize> Piece<N> {
    /// Whether every number the piece holds is finite. A bound read off
    /// one that is not would mean nothing.
    fn finite(&self) -> bool {
        let all = |p: &[f64; N]| p.iter().all(|x| x.is_finite());
        self.lo.is_finite()
            && self.hi.is_finite()
            && self.blur.is_finite()
            && match &self.shape {
                Form::Bezier(points) => points.iter().all(all),
                Form::Ring { c, x, y, from, to } => {
                    all(c) && all(x) && all(y) && from.is_finite() && to.is_finite()
                }
            }
    }

    /// The piece with its parameter carried onto another by the affine map
    /// `map`, increasing or not.
    fn remapped(self, map: impl Fn(f64) -> f64) -> Option<Self> {
        let (lo, hi) = (map(self.lo), map(self.hi));
        if !lo.is_finite() || !hi.is_finite() || lo == hi {
            return None;
        }
        let rounding = 8.0
            * f64::EPSILON
            * (self.lo.abs().max(self.hi.abs()) / (self.hi - self.lo)
                + lo.abs().max(hi.abs()) / (hi - lo).abs()
                + 1.0);
        let blur = rounding.mul_add(self.shape.speed(), self.blur);
        Some(if lo < hi {
            Self {
                lo,
                hi,
                shape: self.shape,
                blur,
            }
        } else {
            Self {
                lo: hi,
                hi: lo,
                shape: self.shape.reversed(),
                blur,
            }
        })
    }

    /// The piece over `[a, b]` within its own range.
    fn restricted(&self, a: f64, b: f64) -> Self {
        let width = self.hi - self.lo;
        let (la, lb) = ((a - self.lo) / width, (b - self.lo) / width);
        let rounding = 8.0 * f64::EPSILON * (a.abs().max(b.abs()).max(self.lo.abs()) / width + 1.0);
        Self {
            lo: a,
            hi: b,
            shape: self.shape.restricted(la, lb),
            blur: rounding.mul_add(self.shape.speed(), self.blur),
        }
    }
}

impl Piece<3> {
    fn transformed(&self, by: &Transform) -> Self {
        if by.kind() == TransformKind::Identity {
            return self.clone();
        }
        let point = |p: [f64; 3]| p3(by.apply(Point::new(p[0], p[1], p[2])));
        let vector = |v: [f64; 3]| v3(by.apply_vector(Vector::new(v[0], v[1], v[2])));
        let shape = match &self.shape {
            Form::Bezier(points) => Form::Bezier(points.iter().map(|p| point(*p)).collect()),
            Form::Ring { c, x, y, from, to } => Form::Ring {
                c: point(*c),
                x: vector(*x),
                y: vector(*y),
                from: *from,
                to: *to,
            },
        };
        // Lengths scale by the factor's size, and applying the transform
        // rounds on the size of the scaled point and of the move.
        let scale = by.scale_factor().abs();
        let moved = norm(v3(by.translation_vector()));
        let rounding = ROUNDING * scale.mul_add(self.shape.size(), moved);
        Self {
            shape,
            blur: self.blur.mul_add(scale, rounding),
            ..*self
        }
    }
}

/// Pieces carried from parameter `from` onto `onto` end to end, the ends
/// landing on the ends to the digit, sorted along `onto`.
fn mapped<const N: usize>(
    pieces: Vec<Piece<N>>,
    from: (f64, f64),
    onto: (f64, f64),
) -> Option<Vec<Piece<N>>> {
    if from.0 == from.1 || onto.0 == onto.1 {
        return None;
    }
    let rate = (onto.1 - onto.0) / (from.1 - from.0);
    let map = |w: f64| {
        if w == from.0 {
            onto.0
        } else if w == from.1 {
            onto.1
        } else {
            (w - from.0).mul_add(rate, onto.0)
        }
    };
    let mut out = pieces
        .into_iter()
        .map(|p| p.remapped(map))
        .collect::<Option<Vec<_>>>()?;
    out.sort_by(|a, b| a.lo.total_cmp(&b.lo));
    Some(out)
}

/// How far a range runs past a domain, nought for a periodic one.
fn past((lo, hi): (f64, f64), (a, b): (f64, f64), periodic: bool) -> f64 {
    if periodic {
        0.0
    } else {
        (a - lo).max(hi - b).max(0.0)
    }
}

// --- splines -------------------------------------------------------------------

/// The polar form of a polynomial spline's span `span` at `args`, one per
/// degree: de Boor's algorithm, each level at its own argument.
fn blossom<const N: usize>(
    knots: &[f64],
    degree: usize,
    points: &[[f64; N]],
    span: usize,
    args: &[f64],
) -> Option<[f64; N]> {
    let mut d: Vec<[f64; N]> = (0..=degree)
        .map(|i| points.get((span + i).checked_sub(degree)?).copied())
        .collect::<Option<_>>()?;
    for r in 1..=degree {
        let u = args[r - 1];
        for i in (r..=degree).rev() {
            let left = *knots.get(span + i - degree)?;
            let right = *knots.get(span + 1 + i - r)?;
            if right <= left {
                return None;
            }
            d[i] = lerp(d[i - 1], d[i], (u - left) / (right - left));
        }
    }
    Some(d[degree])
}

/// The polar form of a Bezier polynomial at `args`: de Casteljau's
/// algorithm, each level at its own argument.
fn bezier_blossom<const N: usize>(points: &[[f64; N]], args: &[f64]) -> [f64; N] {
    let mut d = points.to_vec();
    for (r, t) in args.iter().enumerate() {
        for i in 0..d.len() - 1 - r {
            d[i] = lerp(d[i], d[i + 1], *t);
        }
    }
    d[0]
}

/// A polynomial spline over `(a, b)` as Bezier pieces, cut at its knots:
/// each piece's control points the span's polar form at its ends. `None`
/// where `(a, b)` leaves the knots' domain, which an evaluation would
/// clamp.
fn spline_pieces<const N: usize>(
    knots: &[f64],
    degree: usize,
    points: &[[f64; N]],
    (a, b): (f64, f64),
) -> Option<Vec<Piece<N>>> {
    let (Some(&start), Some(&end)) = (
        knots.get(degree),
        knots
            .len()
            .checked_sub(degree + 1)
            .and_then(|i| knots.get(i)),
    ) else {
        return None;
    };
    // A NaN is not less than anything.
    if a.partial_cmp(&b) != Some(core::cmp::Ordering::Less)
        || a < start
        || b > end
        || points.len() <= degree
    {
        return None;
    }
    let mut cuts = vec![a];
    for &knot in knots {
        if knot > a && knot < b && cuts.last() != Some(&knot) {
            cuts.push(knot);
        }
    }
    cuts.push(b);
    let mut out = Vec::with_capacity(cuts.len() - 1);
    for pair in cuts.windows(2) {
        let (c, d) = (pair[0], pair[1]);
        // The last span starting at or before `c`, among the spans of the
        // domain.
        let span = knots
            .partition_point(|k| *k <= c)
            .checked_sub(1)?
            .clamp(degree, points.len() - 1);
        let bezier = (0..=degree)
            .map(|i| {
                let mut args = vec![c; degree - i];
                args.extend(core::iter::repeat_n(d, i));
                blossom(knots, degree, points, span, &args)
            })
            .collect::<Option<Vec<_>>>()?;
        out.push(Piece {
            lo: c,
            hi: d,
            shape: Form::Bezier(bezier),
            blur: 0.0,
        });
    }
    Some(out)
}

/// A curve in space over `range`, in pieces.
fn space_pieces(curve: &Curve, range: (f64, f64), slack: f64) -> Option<Vec<Piece<3>>> {
    let (lo, hi) = range;
    if lo.partial_cmp(&hi) != Some(core::cmp::Ordering::Less) {
        return None;
    }
    match curve {
        Curve::Line(l) => {
            // A step past the domain is clamped, which moves the point by
            // the step: the direction is a unit.
            let over = past(range, l.domain(), false);
            if over > slack {
                return None;
            }
            let axis = l.axis();
            Some(vec![Piece {
                lo,
                hi,
                shape: Form::Bezier(vec![p3(axis.point_at(lo)), p3(axis.point_at(hi))]),
                blur: over,
            }])
        }
        Curve::Circle(c) => {
            let circle = c.circle();
            let (frame, r) = (circle.frame(), circle.radius());
            Some(vec![ring(
                p3(circle.centre()),
                v3(frame.x().vector() * r),
                v3(frame.y().vector() * r),
                range,
                c.is_reversed(),
            )])
        }
        Curve::Ellipse(e) => {
            let ellipse = e.ellipse();
            let frame = ellipse.frame();
            Some(vec![ring(
                p3(ellipse.centre()),
                v3(frame.x().vector() * ellipse.major_radius()),
                v3(frame.y().vector() * ellipse.minor_radius()),
                range,
                e.is_reversed(),
            )])
        }
        Curve::BSpline(s) if !s.is_rational() => {
            let points: Vec<[f64; 3]> = s
                .control_points()
                .iter()
                .map(|w| p3(Point::from_vector(w.scaled.to_vector() * (1.0 / w.weight))))
                .collect();
            spline_pieces(s.knots().knots(), s.degree(), &points, range)
        }
        Curve::Trimmed(t) => trimmed_space(t, range, slack),
        _ => None,
    }
}

/// A ring over `range` of a conic's parameter, its angle the parameter or,
/// run backwards, the parameter's negative.
fn ring<const N: usize>(
    c: [f64; N],
    x: [f64; N],
    y: [f64; N],
    (lo, hi): (f64, f64),
    reversed: bool,
) -> Piece<N> {
    let sign = if reversed { -1.0 } else { 1.0 };
    Piece {
        lo,
        hi,
        shape: Form::Ring {
            c,
            x,
            y,
            from: sign * lo,
            to: sign * hi,
        },
        blur: 0.0,
    }
}

fn trimmed_space(t: &TrimmedCurve, range: (f64, f64), slack: f64) -> Option<Vec<Piece<3>>> {
    let (a, b) = t.domain();
    if past(range, (a, b), false) > 0.0 {
        return None;
    }
    if !t.is_reversed() {
        return space_pieces(t.basis(), range, slack);
    }
    let mirrored = (a + b - range.1, a + b - range.0);
    mapped(
        space_pieces(t.basis(), mirrored, slack)?,
        mirrored,
        (range.1, range.0),
    )
}

/// A chart curve over `range`, in pieces.
fn chart_pieces(chart: &PlanarCurve, range: (f64, f64), slack: f64) -> Option<Vec<Piece<2>>> {
    use ogeom_geom::Curve2d as _;
    let (lo, hi) = range;
    if lo.partial_cmp(&hi) != Some(core::cmp::Ordering::Less) {
        return None;
    }
    let p2 = |p: ogeom_math::Point2| [p.x, p.y];
    let w2 = |v: ogeom_math::Vector2| [v.x, v.y];
    match chart {
        PlanarCurve::Line(l) => {
            let over = past(range, l.domain(), false);
            if over > slack {
                return None;
            }
            let axis = l.axis();
            Some(vec![Piece {
                lo,
                hi,
                shape: Form::Bezier(vec![p2(axis.point_at(lo)), p2(axis.point_at(hi))]),
                blur: over,
            }])
        }
        PlanarCurve::Circle(c) => {
            let circle = c.circle();
            let (frame, r) = (circle.frame(), circle.radius());
            Some(vec![ring(
                p2(circle.centre()),
                w2(frame.x().vector() * r),
                w2(frame.y().vector() * r),
                range,
                c.is_reversed(),
            )])
        }
        PlanarCurve::Ellipse(e) => {
            let ellipse = e.ellipse();
            let frame = ellipse.frame();
            Some(vec![ring(
                p2(ellipse.centre()),
                w2(frame.x().vector() * ellipse.major_radius()),
                w2(frame.y().vector() * ellipse.minor_radius()),
                range,
                e.is_reversed(),
            )])
        }
        PlanarCurve::BSpline(s) if !s.is_rational() => {
            let points: Vec<[f64; 2]> = s
                .control_points()
                .iter()
                .map(|w| [w.scaled.x / w.weight, w.scaled.y / w.weight])
                .collect();
            spline_pieces(s.knots().knots(), s.knots().degree(), &points, range)
        }
        PlanarCurve::Trimmed(t) => trimmed_chart(t, range, slack),
        _ => None,
    }
}

fn trimmed_chart(t: &Trimmed2d, range: (f64, f64), slack: f64) -> Option<Vec<Piece<2>>> {
    use ogeom_geom::Curve2d as _;
    let (a, b) = t.domain();
    if past(range, (a, b), false) > 0.0 {
        return None;
    }
    if !t.is_reversed() {
        return chart_pieces(t.basis(), range, slack);
    }
    let mirrored = (a + b - range.1, a + b - range.0);
    mapped(
        chart_pieces(t.basis(), mirrored, slack)?,
        mirrored,
        (range.1, range.0),
    )
}

// --- lifting -------------------------------------------------------------------

/// The least and greatest of each coordinate a chart piece reaches, by its
/// control points' hull or a ring's reach.
fn hull(piece: &Piece<2>) -> [(f64, f64); 2] {
    match &piece.shape {
        Form::Bezier(points) => core::array::from_fn(|k| {
            points
                .iter()
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), p| {
                    (lo.min(p[k]), hi.max(p[k]))
                })
        }),
        Form::Ring { c, x, y, .. } => core::array::from_fn(|k| {
            let reach = x[k].abs() + y[k].abs();
            (c[k] - reach, c[k] + reach)
        }),
    }
}

/// A chart piece that is a line along `v` (`u` fixed, any degree) or along
/// `u` (`v` fixed, degree one), by its control points to the digit.
enum Iso {
    /// `u` fixed: the `v` control values.
    AlongV(f64, Vec<f64>),
    /// `v` fixed: `u` from the first value to the second.
    AlongU(f64, (f64, f64)),
}

fn iso(piece: &Piece<2>) -> Option<Iso> {
    let Form::Bezier(points) = &piece.shape else {
        return None;
    };
    let first = points.first()?;
    if points.iter().all(|p| p[0] == first[0]) {
        return Some(Iso::AlongV(first[0], points.iter().map(|p| p[1]).collect()));
    }
    match points.as_slice() {
        [p, q] if p[1] == q[1] => Some(Iso::AlongU(p[1], (p[0], q[0]))),
        _ => None,
    }
}

/// The `v` control values of a line along `v` of degree one.
fn segment(values: &[f64]) -> Option<(f64, f64)> {
    match values {
        [a, b] => Some((*a, *b)),
        _ => None,
    }
}

/// Chart pieces lifted through `surface` into space, over the chart's
/// parameter; `None` for a piece no form here lifts.
fn lift(
    surface: &SurfaceGeometry,
    chart: &[Piece<2>],
    slack: f64,
    tol: Tolerances,
) -> Option<Vec<Piece<3>>> {
    let mut out = Vec::with_capacity(chart.len());
    for piece in chart {
        out.extend(lift_piece(surface, piece, slack, tol)?);
    }
    Some(out)
}

/// A ring in space, `c + x cos a + y sin a`, before its angles.
type Ring3 = ([f64; 3], [f64; 3], [f64; 3]);

/// A surface's point at `(u, v)`, affine in `v` at each `u`.
type Ruling<'a> = Box<dyn Fn(f64, f64) -> [f64; 3] + 'a>;

/// What a cylinder, a cone, a sphere or a torus traces at a fixed
/// parameter, with bounds on its speeds over a chart piece's hull.
struct Traced<'a> {
    /// Bounds on `|dS/du|` and `|dS/dv|` over the hull.
    speed: (f64, f64),
    /// The size of the surface's frame and radii.
    size: f64,
    /// The point at `(u, v)`, where the surface is affine in `v` at each
    /// `u`: a ruling.
    ruling: Option<Ruling<'a>>,
    /// The ring traced along `v` at a fixed `u`.
    meridian: Option<Box<dyn Fn(f64) -> Ring3 + 'a>>,
    /// The ring traced along `u` at a fixed `v`.
    parallel: Box<dyn Fn(f64) -> Ring3 + 'a>,
}

/// A chart piece within a hair of a line of fixed `u` or of fixed `v`,
/// lifted as that line is: the line at the middle of the piece's hull,
/// which the lift leaves by at most the surface's speed across it times
/// half the hull's width. Along `v` a ruling takes any degree, a meridian
/// a line; along `u` the angle must be affine, so a line.
fn traced(traced: &Traced<'_>, piece: &Piece<2>, clamp: f64) -> Option<Piece<3>> {
    let Form::Bezier(points) = &piece.shape else {
        return None;
    };
    let [(u_lo, u_hi), (v_lo, v_hi)] = hull(piece);
    let (speed_u, speed_v) = traced.speed;
    let line = points.len() == 2;
    let along_v = (traced.ruling.is_some() || (traced.meridian.is_some() && line))
        .then_some(speed_u * 0.5 * (u_hi - u_lo));
    let along_u = line.then_some(speed_v * 0.5 * (v_hi - v_lo));
    let across_u = |off: f64| {
        let u = 0.5 * (u_lo + u_hi);
        let shape = if let Some(ruling) = &traced.ruling {
            Form::Bezier(points.iter().map(|p| ruling(u, p[1])).collect())
        } else {
            let (c, x, y) = traced.meridian.as_ref()?(u);
            Form::Ring {
                c,
                x,
                y,
                from: points[0][1],
                to: points[1][1],
            }
        };
        Some((shape, off))
    };
    let across_v = |off: f64| {
        let (c, x, y) = (traced.parallel)(0.5 * (v_lo + v_hi));
        Some((
            Form::Ring {
                c,
                x,
                y,
                from: points[0][0],
                to: points[1][0],
            },
            off,
        ))
    };
    let (shape, off) = match (along_v, along_u) {
        (Some(a), Some(b)) if b < a => across_v(b)?,
        (Some(a), _) => across_u(a)?,
        (None, Some(b)) => across_v(b)?,
        (None, None) => return None,
    };
    let reach_u = u_lo.abs().max(u_hi.abs());
    let reach_v = v_lo.abs().max(v_hi.abs());
    let rounding = ROUNDING * speed_v.mul_add(reach_v, speed_u.mul_add(reach_u, traced.size));
    let blur = piece.blur + clamp + off + rounding;
    blur.is_finite().then_some(Piece {
        lo: piece.lo,
        hi: piece.hi,
        shape,
        blur,
    })
}

fn lift_piece(
    surface: &SurfaceGeometry,
    piece: &Piece<2>,
    slack: f64,
    tol: Tolerances,
) -> Option<Vec<Piece<3>>> {
    let [(u_lo, u_hi), (v_lo, v_hi)] = hull(piece);
    let reach = u_lo.abs().max(u_hi.abs()) + v_lo.abs().max(v_hi.abs());
    // A step in `v` past a closed window is clamped, which moves the point
    // by the step times the surface's speed along `v` at most.
    let ((ua, ub), (va, vb)) = surface.domain();
    let over_u = past((u_lo, u_hi), (ua, ub), surface.is_periodic_u());
    let over_v = past((v_lo, v_hi), (va, vb), surface.is_periodic_v());
    let clamped = |speed: f64| (over_u == 0.0 && over_v <= slack).then_some(over_v * speed);
    // Elsewhere the chart is held inside the window.
    let inside = || (over_u == 0.0 && over_v == 0.0).then_some(());
    // The lift's points are rounded on the scale of the surface and of
    // the parameters, each a length here.
    let made = |shape: Form<3>, scale: f64| Piece {
        lo: piece.lo,
        hi: piece.hi,
        blur: ROUNDING.mul_add(scale + reach, piece.blur),
        shape,
    };
    let in_frame = |frame: ogeom_math::Frame| {
        (
            p3(frame.origin()),
            v3(frame.x().vector()),
            v3(frame.y().vector()),
            v3(frame.z().vector()),
        )
    };
    let round = |u: f64, x: [f64; 3], y: [f64; 3]| {
        let (sin, cos) = u.sin_cos();
        added(scaled(x, cos), scaled(y, sin))
    };
    match surface {
        SurfaceGeometry::Plane(p) => {
            // Evaluated anywhere, and affine.
            let (o, x, y, _) = in_frame(p.plane().frame());
            let at = |q: [f64; 2]| added(o, added(scaled(x, q[0]), scaled(y, q[1])));
            let along = |q: [f64; 2]| added(scaled(x, q[0]), scaled(y, q[1]));
            let shape = match &piece.shape {
                Form::Bezier(points) => Form::Bezier(points.iter().map(|q| at(*q)).collect()),
                Form::Ring {
                    c,
                    x: a,
                    y: b,
                    from,
                    to,
                } => Form::Ring {
                    c: at(*c),
                    x: along(*a),
                    y: along(*b),
                    from: *from,
                    to: *to,
                },
            };
            Some(vec![made(shape, norm(o))])
        }
        SurfaceGeometry::Cylinder(s) => {
            let cylinder = s.cylinder();
            let r = cylinder.radius();
            let (o, x, y, z) = in_frame(cylinder.frame());
            let surface = Traced {
                speed: (r.abs(), 1.0),
                size: norm(o) + r.abs(),
                ruling: Some(Box::new(move |u, v| {
                    added(o, added(scaled(round(u, x, y), r), scaled(z, v)))
                })),
                meridian: None,
                parallel: Box::new(move |v| (added(o, scaled(z, v)), scaled(x, r), scaled(y, r))),
            };
            Some(vec![traced(&surface, piece, clamped(1.0)?)?])
        }
        SurfaceGeometry::Cone(s) => {
            let cone = s.cone();
            let (o, x, y, z) = in_frame(cone.frame());
            let along = cone.half_angle().tan().hypot(1.0);
            let widest = cone.radius_at(v_lo).abs().max(cone.radius_at(v_hi).abs());
            let surface = Traced {
                speed: (widest, along),
                size: norm(o) + widest,
                // The radius is affine in `v`, and so is the ruling.
                ruling: Some(Box::new(move |u, v| {
                    added(
                        o,
                        added(scaled(round(u, x, y), cone.radius_at(v)), scaled(z, v)),
                    )
                })),
                meridian: None,
                parallel: Box::new(move |v| {
                    let r = cone.radius_at(v);
                    (added(o, scaled(z, v)), scaled(x, r), scaled(y, r))
                }),
            };
            Some(vec![traced(&surface, piece, clamped(along)?)?])
        }
        SurfaceGeometry::Sphere(s) => {
            let sphere = s.sphere();
            let r = sphere.radius();
            let (_, x, y, z) = in_frame(sphere.frame());
            let o = p3(sphere.centre());
            let surface = Traced {
                speed: (r.abs(), r.abs()),
                size: norm(o) + r.abs(),
                ruling: None,
                meridian: Some(Box::new(move |u| {
                    (o, scaled(round(u, x, y), r), scaled(z, r))
                })),
                parallel: Box::new(move |v| {
                    let (sin, cos) = v.sin_cos();
                    (
                        added(o, scaled(z, r * sin)),
                        scaled(x, r * cos),
                        scaled(y, r * cos),
                    )
                }),
            };
            Some(vec![traced(&surface, piece, clamped(r.abs())?)?])
        }
        SurfaceGeometry::Torus(s) => {
            let torus = s.torus();
            let (major, minor) = (torus.major_radius(), torus.minor_radius());
            let (o, x, y, z) = in_frame(torus.frame());
            let surface = Traced {
                speed: (major.abs() + minor.abs(), minor.abs()),
                size: norm(o) + major.abs() + minor.abs(),
                ruling: None,
                meridian: Some(Box::new(move |u| {
                    let out = round(u, x, y);
                    (
                        added(o, scaled(out, major)),
                        scaled(out, minor),
                        scaled(z, minor),
                    )
                })),
                parallel: Box::new(move |v| {
                    let (sin, cos) = v.sin_cos();
                    let radius = minor.mul_add(cos, major);
                    (
                        added(o, scaled(z, minor * sin)),
                        scaled(x, radius),
                        scaled(y, radius),
                    )
                }),
            };
            Some(vec![traced(&surface, piece, clamped(minor.abs())?)?])
        }
        SurfaceGeometry::Extrusion(e) => {
            inside()?;
            let d = v3(e.direction().vector());
            match iso(piece)? {
                Iso::AlongV(u, values) => {
                    let base = p3(e.curve().point_at(u, tol).ok()?);
                    let shape =
                        Form::Bezier(values.iter().map(|v| added(base, scaled(d, *v))).collect());
                    Some(vec![made(shape, norm(base))])
                }
                Iso::AlongU(v, (from, to)) => {
                    let along = Transform::translation(Vector::new(d[0], d[1], d[2]) * v);
                    basis_over(e.curve(), (from, to), &along, piece, slack)
                }
            }
        }
        SurfaceGeometry::Revolution(r) => {
            inside()?;
            let axis = r.axis();
            match iso(piece)? {
                Iso::AlongV(u, values) => {
                    let (from, to) = segment(&values)?;
                    basis_over(
                        r.curve(),
                        (from, to),
                        &Transform::rotation(axis, u),
                        piece,
                        slack,
                    )
                }
                Iso::AlongU(v, (from, to)) => {
                    // About the axis, by the right-hand rule.
                    let p = r.curve().point_at(v, tol).ok()?;
                    let centre = axis.project(p);
                    let out = p - centre;
                    let shape = Form::Ring {
                        c: p3(centre),
                        x: v3(out),
                        y: v3(axis.direction.cross_with(out)),
                        from,
                        to,
                    };
                    Some(vec![made(shape, norm(p3(p)))])
                }
            }
        }
        SurfaceGeometry::BSpline(s) => {
            inside()?;
            let (curve, (from, to)) = match iso(piece)? {
                Iso::AlongV(u, values) => (s.iso_u_curve(u, tol).ok()?, segment(&values)?),
                Iso::AlongU(v, along) => (s.iso_v_curve(v, tol).ok()?, along),
            };
            // A polynomial patch's iso curve has every weight one.
            if curve.control_points().iter().any(|w| w.weight != 1.0) {
                return None;
            }
            basis_over(
                &curve.into(),
                (from, to),
                &Transform::IDENTITY,
                piece,
                slack,
            )
        }
        SurfaceGeometry::Trimmed(t) => {
            inside()?;
            lift_piece(t.basis(), piece, slack, tol)
        }
        // An offset of an analytic surface is the analytic surface it
        // spells at every parameter the piece reaches. The spelling's frame
        // and radii are the basis's moved by the distance, each a rounding
        // off.
        SurfaceGeometry::Offset(o) => {
            let spelled = o.analytic_over((v_lo, v_hi), tol).ok()??;
            let mut lifted = lift_piece(&spelled, piece, slack, tol)?;
            for p in &mut lifted {
                p.blur += ROUNDING * (o.distance().abs() + p.shape.size());
            }
            Some(lifted)
        }
    }
}

/// A curve's pieces over its parameter from `from` to `to`, moved by
/// `by`, carried onto a chart piece's parameter: the chart runs that
/// parameter affinely over the piece.
fn basis_over(
    curve: &Curve,
    (from, to): (f64, f64),
    by: &Transform,
    piece: &Piece<2>,
    slack: f64,
) -> Option<Vec<Piece<3>>> {
    let pieces = space_pieces(curve, (from.min(to), from.max(to)), slack)?;
    let moved = pieces.iter().map(|p| p.transformed(by)).collect();
    let mut out = mapped(moved, (from, to), (piece.lo, piece.hi))?;
    for p in &mut out {
        p.blur += piece.blur;
    }
    Some(out)
}

// --- the bound ---------------------------------------------------------------

/// An upper bound on `|D|` over the range both piece lists cover, cut at
/// both lists' breaks, sought down to `goal`; `None` where the two do not
/// cover one range, a pair of pieces has no bound here, or a number either
/// holds is not finite.
fn apart(a: &[Piece<3>], b: &[Piece<3>], goal: f64) -> Option<f64> {
    if !a.iter().chain(b).all(Piece::finite) {
        return None;
    }
    let (first, last) = (a.first()?, a.last()?);
    if b.first()?.lo != first.lo || b.last()?.hi != last.hi {
        return None;
    }
    let mut cuts: Vec<f64> = a.iter().chain(b).flat_map(|p| [p.lo, p.hi]).collect();
    cuts.sort_by(f64::total_cmp);
    cuts.dedup();
    let within = |list: &[Piece<3>], c: f64, d: f64| {
        list.iter()
            .find(|p| p.lo <= c && d <= p.hi)
            .map(|p| p.restricted(c, d))
    };
    let mut bound = 0.0_f64;
    for pair in cuts.windows(2) {
        let (c, d) = (pair[0], pair[1]);
        let (p, q) = (within(a, c, d)?, within(b, c, d)?);
        let near = goal - p.blur - q.blur;
        let (apart, depth) = between(&p.shape, &q.shape, near)?;
        let sizes = p.shape.size() + q.shape.size();
        let speeds = p.shape.speed() + q.shape.speed();
        let rounding = ROUNDING.mul_add(
            sizes + speeds,
            PER_LEVEL * levels(&p.shape, &q.shape, depth) * sizes,
        );
        let total = apart + rounding + p.blur + q.blur;
        if !total.is_finite() {
            return None;
        }
        bound = bound.max(total);
    }
    Some(bound)
}

/// How many levels of de Casteljau's or de Boor's algorithm may have
/// moved the points a bound between `a` and `b` reads, after `depth`
/// halvings: at degree `d`, `d` each to cut a piece from its spline, to
/// restrict it to a cut and to raise it, and `d` for each halving, with
/// one more of each for the lerps around them. A ring is evaluated in
/// closed form and counts as degree one.
fn levels<const N: usize>(a: &Form<N>, b: &Form<N>, depth: u32) -> f64 {
    let order = |f: &Form<N>| match f {
        Form::Bezier(points) => points.len(),
        Form::Ring { .. } => 2,
    };
    let order = f64::from(u32::try_from(order(a).max(order(b))).unwrap_or(u32::MAX));
    (3.0 + f64::from(depth)) * order
}

/// An upper bound on the distance between two shapes over `lambda` in
/// `[0, 1]`, sought down to `goal`, with how many times a hull was halved
/// to reach it.
fn between(a: &Form<3>, b: &Form<3>, goal: f64) -> Option<(f64, u32)> {
    match (a, b) {
        (Form::Bezier(p), Form::Bezier(q)) => {
            let degree = p.len().max(q.len()) - 1;
            let (p, q) = (raised(p, degree), raised(q, degree));
            let difference: Vec<[f64; 3]> = p.iter().zip(&q).map(|(a, b)| sub(*a, *b)).collect();
            Some(hull_bound(&difference, goal, SPLITS))
        }
        (Form::Ring { .. }, Form::Ring { .. }) => Some((rings(a, b), 0)),
        (Form::Bezier(p), Form::Ring { c, x, y, .. })
        | (Form::Ring { c, x, y, .. }, Form::Bezier(p))
            if norm(*x) == 0.0 && norm(*y) == 0.0 =>
        {
            Some((most(p.iter().map(|q| norm(sub(*q, *c)))), 0))
        }
        _ => None,
    }
}

/// How many times a polynomial's hull is halved, at most, to bring its
/// bound down to a goal.
const SPLITS: u32 = 8;

/// The largest control point of a Bezier polynomial bounds it. Where that
/// misses `goal` and neither end shows the polynomial past it, the halves
/// are bounded instead, each hull nearer the curve. With the bound, how
/// deep the halving went.
fn hull_bound(points: &[[f64; 3]], goal: f64, splits: u32) -> (f64, u32) {
    let largest = most(points.iter().map(|p| norm(*p)));
    let ends = norm(points[0]).max(norm(points[points.len() - 1]));
    // A NaN fails every comparison and is returned as it stands.
    if largest.is_nan() || largest <= goal || ends > goal || splits == 0 || points.len() < 3 {
        return (largest, 0);
    }
    let half = |a: f64, b: f64| {
        let degree = points.len() - 1;
        (0..=degree)
            .map(|i| {
                let mut args = vec![a; degree - i];
                args.extend(core::iter::repeat_n(b, i));
                bezier_blossom(points, &args)
            })
            .collect::<Vec<_>>()
    };
    let (left, deep_left) = hull_bound(&half(0.0, 0.5), goal, splits - 1);
    let (right, deep_right) = hull_bound(&half(0.5, 1.0), goal, splits - 1);
    (most([left, right]), 1 + deep_left.max(deep_right))
}

/// A Bezier polynomial written at a higher degree, the same polynomial.
fn raised(points: &[[f64; 3]], degree: usize) -> Vec<[f64; 3]> {
    let mut out = points.to_vec();
    while out.len() - 1 < degree {
        let n = out.len();
        let order = f64::from(u32::try_from(n).unwrap_or(u32::MAX));
        let mut next = Vec::with_capacity(n + 1);
        next.push(out[0]);
        for i in 1..n {
            let t = f64::from(u32::try_from(i).unwrap_or(u32::MAX)) / order;
            next.push(lerp(out[i], out[i - 1], t));
        }
        next.push(out[n - 1]);
        out = next;
    }
    out
}

/// The bound between two rings over `lambda` in `[0, 1]`: written about
/// the middle of the range, `theta_i = m_i + w_i mu` with `mu` in
/// `[-1/2, 1/2]` and each rate made non-negative (a ring run backwards is
/// the ring with `y` and its angles turned round), the second read at the
/// first's angle plus `m_2 - m_1` is off by at most what the rates part by
/// over half the range times its speed, and the rest is `A + B cos theta_1
/// + C sin theta_1`.
fn rings(a: &Form<3>, b: &Form<3>) -> f64 {
    let forward = |f: &Form<3>| match f {
        Form::Ring { c, x, y, from, to } if to >= from => (*c, *x, *y, *from, *to),
        Form::Ring { c, x, y, from, to } => (*c, *x, scaled(*y, -1.0), -*from, -*to),
        Form::Bezier(_) => unreachable!("rings are compared only with rings"),
    };
    let (c1, x1, y1, a1, b1) = forward(a);
    let (c2, x2, y2, a2, b2) = forward(b);
    let (m1, m2) = (0.5 * (a1 + b1), 0.5 * (a2 + b2));
    let parted = 0.5 * ((b2 - a2) - (b1 - a1)).abs() * (norm(x2) + norm(y2));
    let (sin, cos) = (m2 - m1).sin_cos();
    let bb = sub(x1, added(scaled(x2, cos), scaled(y2, sin)));
    let cc = sub(y1, sub(scaled(y2, cos), scaled(x2, sin)));
    let (gbb, gbc, gcc) = (dot(bb, bb), dot(bb, cc), dot(cc, cc));
    let half = 0.5 * (gbb - gcc);
    // The square of the largest singular value, which rounding may leave
    // a hair below nought; a NaN is kept, not floored away.
    let square = 0.5f64.mul_add(gbb + gcc, half.hypot(gbc));
    let largest = if square.is_nan() {
        f64::NAN
    } else {
        square.max(0.0).sqrt()
    };
    norm(sub(c1, c2)) + largest + parted
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, reason = "test code")]

    use super::{Form, Piece, apart, bezier_blossom};

    /// A seeded stream of numbers in `[-1, 1)`, the same on every run.
    struct Stream(u64);

    impl Stream {
        fn next(&mut self) -> f64 {
            self.0 = self
                .0
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            let bits = self.0 >> 11;
            #[allow(clippy::cast_precision_loss)]
            let unit = bits as f64 / (1u64 << 53) as f64;
            2.0f64.mul_add(unit, -1.0)
        }

        fn point(&mut self, scale: f64) -> [f64; 3] {
            [
                self.next() * scale,
                self.next() * scale,
                self.next() * scale,
            ]
        }

        fn near(&mut self, p: [f64; 3], by: f64) -> [f64; 3] {
            let q = self.point(by);
            [p[0] + q[0], p[1] + q[1], p[2] + q[2]]
        }
    }

    fn at(form: &Form<3>, lambda: f64) -> [f64; 3] {
        match form {
            Form::Bezier(points) => bezier_blossom(points, &vec![lambda; points.len() - 1]),
            Form::Ring { c, x, y, from, to } => {
                let (sin, cos) = lambda.mul_add(to - from, *from).sin_cos();
                core::array::from_fn(|k| c[k] + x[k] * cos + y[k] * sin)
            }
        }
    }

    fn whole(shape: Form<3>) -> Piece<3> {
        Piece {
            lo: 0.0,
            hi: 1.0,
            shape,
            blur: 0.0,
        }
    }

    /// The bound guards the flag; this guards the bound. Over seeded pairs
    /// of polynomials of degree one to four and of rings, each the other
    /// moved by up to a fixed amount, the bound is never below the widest
    /// distance read at a thousand evenly spaced parameters, the second
    /// list cut at a seeded break so the bound reads across cuts. Reading
    /// at points cannot show a bound sound; it shows one that is not.
    #[test]
    fn the_bound_is_never_below_the_distance_read_densely() {
        let mut stream = Stream(0x2076);
        for case in 0..2000 {
            let moved = [1e-3, 1e-6, 1e-9][case % 3];
            let (a, b) = if case % 2 == 0 {
                let degree = 1 + case / 2 % 4;
                let p: Vec<[f64; 3]> = (0..=degree).map(|_| stream.point(10.0)).collect();
                let raise = case / 8 % 2;
                let q: Vec<[f64; 3]> = if raise == 1 && degree > 1 {
                    // The same polynomial, written a degree lower by its
                    // ends, and moved: a pair of two degrees.
                    vec![stream.near(p[0], moved), stream.near(p[degree], moved)]
                } else {
                    p.iter().map(|x| stream.near(*x, moved)).collect()
                };
                (Form::Bezier(p), Form::Bezier(q))
            } else {
                let (c, x, y) = (stream.point(10.0), stream.point(5.0), stream.point(5.0));
                let (from, to) = (stream.next() * 4.0, stream.next() * 4.0);
                let a = Form::Ring { c, x, y, from, to };
                let b = Form::Ring {
                    c: stream.near(c, moved),
                    x: stream.near(x, moved),
                    y: stream.near(y, moved),
                    from: from + stream.next() * moved,
                    to: to + stream.next() * moved,
                };
                (a, b)
            };
            let widest = (0..=1000)
                .map(|i| {
                    let lambda = f64::from(i) / 1000.0;
                    let (p, q) = (at(&a, lambda), at(&b, lambda));
                    (0..3).map(|k| (p[k] - q[k]).powi(2)).sum::<f64>().sqrt()
                })
                .fold(0.0, f64::max);
            let cut = 0.5f64.mul_add(stream.next(), 0.5).clamp(0.1, 0.9);
            let second = whole(b);
            let list = [second.restricted(0.0, cut), second.restricted(cut, 1.0)];
            for goal in [widest * 0.5, widest * 2.0, 0.0] {
                let bound = apart(&[whole(a.clone())], &list, goal).unwrap();
                assert!(
                    bound >= widest,
                    "case {case}: bound {bound} below the distance {widest} read"
                );
            }
        }
    }
}
