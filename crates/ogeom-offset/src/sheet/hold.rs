//! A bound on how far a tangent end's skin leans off its face's tangent
//! plane along a section edge, over every knot span of the edge rather
//! than at points of it.
//!
//! On a span the edge is `A / W` and the skin's slope across it is
//! `s / W`, `s` the column derivatives blended with the edge's weights:
//! `A`, `W` and `s` are polynomials there, held as Bernstein
//! coefficients. The face's normal is read as a polynomial `N` too:
//!
//! - on a plane, cylinder, cone, sphere or torus (or an offset of one,
//!   itself one), the gradient of the surface's implicit equation at the
//!   edge's own points, `N(A, W)`. Where the edge lies off the face that
//!   is the normal of the level surface through the point: on a plane,
//!   cylinder or sphere the foot's normal, on a cone or torus off it by
//!   an angle bounded over the piece from the edge's distance to the face,
//!   itself bounded by the implicit equation read along the piece over a
//!   factor of it bounded below, and that slack is taken out of the angle
//!   allowed. The piece is read about its middle;
//! - on any other face, through the face's exact spline form: the edge,
//!   which must lie within a confusion of the face, is followed on it by
//!   a cubic path `q` through four feet of the piece, `S(q)` is proved
//!   within a confusion of the edge, and `N` is the patch's normal along
//!   the path, `W (A_u x A_v) - W_v (A_u x A) - W_u (A x A_v)` composed
//!   with it, exactly in Bernstein form. The edge's foot lies within twice
//!   the path's proved stray of `S(q)`, so the normal there may turn from
//!   the one read by the face's curvature, bounded on a box about the
//!   path, times the arc between them; that turn is taken out of the
//!   angle allowed. A path along the line between two
//!   patches is read on both; on a face closed on itself the feet are
//!   taken on one side of the seam and the edge is split where it crosses
//!   it, as at any knot line.
//!
//! The sine of the angle between the slope and the tangent plane is then
//! `|N . s| / (|N| |s|)`: the numerator is bounded by its coefficients,
//! each length from below by its coefficients' dot with its unit at the
//! piece's middle. A piece the bound does not settle is halved (or split
//! where its path crosses a knot line of the face), down to a depth, and
//! the span is left unproved past it. A bound that is not a number
//! settles nothing.

use ogeom_core::{OgeomResult, Tolerances, ogeom_bail};
use ogeom_geom::{
    BSplineCurve, BSplineSurface, Curve3d as _, Surface as _, SurfaceGeometry, project_on_surface,
    project_on_surface_from,
};
use ogeom_math::bspline::{Blend, to_bezier_segments};
use ogeom_math::{Point, Transform, Vector, Weighted};

/// How deep a span is split before it is left unproved.
const MOST_DEPTH: usize = 24;

/// How many pieces one edge is read in before it is left unproved.
const MOST_PIECES: usize = 20_000;

/// The rounding allowed on a bound's coefficients, relative to the
/// largest products that formed them.
const ROUNDING: f64 = 1e-10;

/// Whether an edge's slope was proved to hold its face's tangent plane.
pub(super) enum Hold {
    /// Within the angle everywhere along the edge.
    Held,
    /// A piece near this point could not be shown within it.
    Unsure(Point),
    /// The edge lies this far off a spline face near this point, more
    /// than a confusion, so the face's tangent plane under it is not
    /// read from it.
    Off(Point, f64),
}

/// A face's normal, in the face's own frame, as the bound reads it.
pub(super) struct Field {
    kind: Kind,
    local: Transform,
}

enum Kind {
    Plane(Vector),
    Cylinder {
        origin: Point,
        axis: Vector,
    },
    Cone {
        apex: Point,
        axis: Vector,
        cos2: f64,
        sin2: f64,
    },
    Sphere(Point),
    Torus {
        centre: Point,
        axis: Vector,
        major2: f64,
        minor2: f64,
    },
    Charted(Charted),
}

/// A spline face cut into its Bézier patches.
struct Charted {
    surface: SurfaceGeometry,
    /// The patches' bounds along `u` and `v`.
    breaks: [Vec<f64>; 2],
    /// `cells[i][j]` spans `breaks[0][i..=i+1]` by `breaks[1][j..=j+1]`,
    /// its net indexed along `u`, then `v`.
    cells: Vec<Vec<Vec<Vec<Weighted<Point>>>>>,
    /// The period along `u` and `v` where the face closes on itself.
    period: [Option<f64>; 2],
}

impl Field {
    /// The normal field of `surface`, a face's surface in its own frame;
    /// `local` takes placed points into that frame. Refused by name where
    /// the surface has no exact spline form and is no offset of an
    /// analytic surface.
    pub(super) fn of(
        surface: &SurfaceGeometry,
        local: Transform,
        which: &str,
        tol: Tolerances,
    ) -> OgeomResult<Self> {
        Ok(Self {
            kind: Kind::of(surface, which, tol)?,
            local,
        })
    }
}

impl Kind {
    fn of(surface: &SurfaceGeometry, which: &str, tol: Tolerances) -> OgeomResult<Self> {
        use SurfaceGeometry as S;
        Ok(match surface {
            S::Plane(p) => Self::Plane(p.plane().normal().vector()),
            S::Cylinder(c) => {
                let frame = c.cylinder().frame();
                Self::Cylinder {
                    origin: frame.origin(),
                    axis: frame.z().vector(),
                }
            }
            S::Cone(c) => {
                let cone = c.cone();
                let (sin, cos) = cone.half_angle().sin_cos();
                Self::Cone {
                    apex: cone.apex(),
                    axis: cone.frame().z().vector(),
                    cos2: cos * cos,
                    sin2: sin * sin,
                }
            }
            S::Sphere(s) => Self::Sphere(s.sphere().centre()),
            S::Torus(t) => {
                let torus = t.torus();
                Self::Torus {
                    centre: torus.centre(),
                    axis: torus.frame().z().vector(),
                    major2: torus.major_radius().powi(2),
                    minor2: torus.minor_radius().powi(2),
                }
            }
            S::Trimmed(t) => Self::of(t.basis(), which, tol)?,
            S::Offset(o) => match Self::offset(o.basis(), o.distance(), tol)? {
                Some(kind) => kind,
                None => ogeom_bail!(
                    Construction,
                    "the {which} section's tangent face is an offset of a free-form surface, \
                     which has no exact spline form to bound the skin's slope against"
                ),
            },
            S::BSpline(b) => Self::Charted(Charted::of(b.clone(), tol)?),
            other => match other.to_bspline(tol) {
                Ok(b) => Self::Charted(Charted::of(b, tol)?),
                Err(why) => ogeom_bail!(
                    Construction,
                    "the {which} section's tangent face has no exact spline form to bound the \
                     skin's slope against: {why}"
                ),
            },
        })
    }

    /// The analytic surface `basis` offset by `distance` along its normal
    /// is the same kind of surface: a plane, cylinder or sphere keeps its
    /// normal field, a torus its tube's centres with the tube's radius
    /// moved, a cone its axis and angle with the apex moved along the axis.
    /// `None` for any other basis.
    fn offset(
        basis: &SurfaceGeometry,
        distance: f64,
        tol: Tolerances,
    ) -> OgeomResult<Option<Self>> {
        use SurfaceGeometry as S;
        let basis = match basis {
            S::Trimmed(t) => t.basis(),
            other => other,
        };
        // A point of the basis, its normal, and the point offset from it.
        let probe = |u: f64, v: f64| -> OgeomResult<(Point, Vector, Point)> {
            let p = basis.point_at(u, v, tol)?;
            let n = basis.normal_at(u, v, tol)?.vector();
            Ok((p, n, p + n * distance))
        };
        Ok(Some(match basis {
            S::Plane(_) | S::Cylinder(_) | S::Sphere(_) => Self::of(basis, "", tol)?,
            S::Offset(o) => match Self::offset(o.basis(), o.distance(), tol)? {
                Some(kind) => {
                    return Ok(Some(kind.offset_by(distance, probe)?));
                }
                None => return Ok(None),
            },
            S::Cone(_) | S::Torus(_) => Self::of(basis, "", tol)?.offset_by(distance, probe)?,
            _ => return Ok(None),
        }))
    }

    /// This analytic surface offset by `distance` along the normal
    /// `probe` reads at a point of it.
    fn offset_by(
        self,
        distance: f64,
        probe: impl Fn(f64, f64) -> OgeomResult<(Point, Vector, Point)>,
    ) -> OgeomResult<Self> {
        Ok(match self {
            Self::Cone {
                apex,
                axis,
                cos2,
                sin2,
            } => {
                // The offset's ruling through the offset point runs
                // parallel to the basis's ruling, and meets the axis at
                // the new apex. Read where the basis stands off its apex.
                let mut best = None;
                for v in [-1.0, 1.0] {
                    let (p, _, q) = probe(0.0, v)?;
                    let rho = (p - apex) - axis * axis.dot(p - apex);
                    if best
                        .as_ref()
                        .is_none_or(|(r, ..): &(f64, Point, Point)| rho.magnitude() > *r)
                    {
                        best = Some((rho.magnitude(), p, q));
                    }
                }
                let Some((size, p, q)) = best.filter(|b| b.0 > 0.0) else {
                    ogeom_bail!(
                        Construction,
                        "an offset cone's basis has no point off its apex"
                    );
                };
                let radial = ((p - apex) - axis * axis.dot(p - apex)) / size;
                let out = (q - apex) - axis * axis.dot(q - apex);
                let scale = out.dot(radial) / size;
                Self::Cone {
                    apex: q - (p - apex) * scale,
                    axis,
                    cos2,
                    sin2,
                }
            }
            Self::Torus {
                centre,
                axis,
                major2,
                minor2,
            } => {
                let (p, n, _) = probe(0.0, 0.0)?;
                let g = p - centre;
                let rho = g - axis * axis.dot(g);
                let tube = centre + rho * (major2.sqrt() / rho.magnitude());
                let minor = minor2.sqrt() + distance * n.dot(p - tube).signum();
                if minor <= 0.0 {
                    ogeom_bail!(
                        Construction,
                        "an offset torus's tube closes up: radius {minor}"
                    );
                }
                Self::Torus {
                    centre,
                    axis,
                    major2,
                    minor2: minor * minor,
                }
            }
            other => other,
        })
    }

    /// This surface moved by `by`.
    fn moved(&self, by: Vector) -> Self {
        match *self {
            Self::Cylinder { origin, axis } => Self::Cylinder {
                origin: origin + by,
                axis,
            },
            Self::Cone {
                apex,
                axis,
                cos2,
                sin2,
            } => Self::Cone {
                apex: apex + by,
                axis,
                cos2,
                sin2,
            },
            Self::Sphere(centre) => Self::Sphere(centre + by),
            Self::Torus {
                centre,
                axis,
                major2,
                minor2,
            } => Self::Torus {
                centre: centre + by,
                axis,
                major2,
                minor2,
            },
            Self::Plane(n) => Self::Plane(n),
            Self::Charted(_) => unreachable!("a spline face is read on its patches"),
        }
    }

    /// How far, as a sine, the gradient read at the edge `a / w` can turn
    /// from the normal at the edge's foot, over the piece; none on a
    /// plane, cylinder or sphere, whose level surfaces share their
    /// normals. On a cone or torus it grows with the edge's distance from
    /// the face, which is bounded over the piece from the surface's
    /// implicit equation `f` read along it: `|f|` over a factor of it
    /// bounded below. Infinite where a bound cannot be read.
    fn slack(&self, a: &[Vector], w: &[f64]) -> f64 {
        let shifted = |o: Point| -> Vec<Vector> {
            a.iter()
                .zip(w)
                .map(|(&a, &w)| a - o.to_vector() * w)
                .collect()
        };
        let (w_low, w_high) = (least(w), most(w));
        if w_low.is_nan() || w_low <= 0.0 {
            return f64::INFINITY;
        }
        let along =
            |g: &[Vector], axis: Vector| -> Vec<f64> { g.iter().map(|g| g.dot(axis)).collect() };
        let radial = |g: &[Vector], h: &[f64], axis: Vector| -> Vec<Vector> {
            g.iter().zip(h).map(|(&g, &h)| g - axis * h).collect()
        };
        // A lower bound on |x| over the piece, x = c / w.
        let low_abs = |c: &[f64]| -> f64 {
            let (lo, hi) = (least(c), -least(&c.iter().map(|x| -x).collect::<Vec<_>>()));
            if lo > 0.0 {
                lo / w_high
            } else if hi < 0.0 {
                -hi / w_high
            } else {
                0.0
            }
        };
        let slack = match *self {
            // With rho the distance from the axis and h along it, f =
            // cos^2 rho^2 - sin^2 h^2 = (rho cos - |h| sin)(rho cos + |h|
            // sin), the first factor the distance d to the nearer ruling,
            // so d <= |f| / (rho cos + |h| sin). At x = y + d n, y the
            // foot, grad f moves from grad f(y), of length 2 |g_y| sin cos,
            // by at most 2 d max(cos^2, sin^2); the sine of its turn is at
            // most the ratio, |g_y| >= |g_x| - d.
            Self::Cone {
                apex,
                axis,
                cos2,
                sin2,
            } => {
                let g = shifted(apex);
                let h = along(&g, axis);
                let rho = radial(&g, &h, axis);
                let first = product(&rho, &rho, Vector::dot);
                let second = product(&h, &h, |x, y| x * y);
                let f = sum(
                    &first.iter().map(|x| x * cos2).collect::<Vec<_>>(),
                    &second.iter().map(|x| -x * sin2).collect::<Vec<_>>(),
                );
                let rounding = ROUNDING * (cos2 * most(&first) + sin2 * most(&second));
                let f_high = (most(&f) + rounding) / (w_low * w_low);
                let (cos, sin) = (cos2.sqrt(), sin2.sqrt());
                let factor = shortest(&rho) / w_high * cos + low_abs(&h) * sin;
                let d = f_high / factor;
                let g_low = shortest(&g) / w_high - d;
                // Within a ten-thousandth of a radian of flat or of a
                // line the rounding of `f` outgrows what it bounds.
                let settled = cos * sin >= 1e-4 && factor > 0.0 && d >= 0.0 && g_low > 0.0;
                if settled {
                    d * cos2.max(sin2) / (g_low * cos * sin)
                } else {
                    f64::INFINITY
                }
            }
            // f = (|g|^2 + R^2 - r^2)^2 - 4 R^2 rho^2 = (D^2 - r^2)(D'^2 -
            // r^2), D and D' the distances to the nearer and farther points
            // of the tube's centre circle in the meridian, D' >= R + rho:
            // so |d| = |D - r| <= |f| / (((R + rho)^2 - r^2) r). The gradient
            // is 2 R rho D n + e g with e = D^2 - r^2 (n the foot's normal),
            // so the sine of its turn is at most |e| |g| / (2 R rho (r - d)).
            // On a spindle torus, r > R, the factor can vanish or turn
            // negative near the axis, and nothing is bounded there.
            Self::Torus {
                centre,
                axis,
                major2,
                minor2,
            } => {
                let g = shifted(centre);
                let h = along(&g, axis);
                let rho = radial(&g, &h, axis);
                let ww = product(w, w, |x, y| x * y);
                let gg = product(&g, &g, Vector::dot);
                let q = sum(
                    &gg,
                    &ww.iter().map(|x| x * (major2 - minor2)).collect::<Vec<_>>(),
                );
                let first = product(&q, &q, |x, y| x * y);
                let rr = product(&rho, &rho, Vector::dot);
                let second = product(&ww, &rr, |x, y| -4.0 * major2 * x * y);
                let f = sum(&first, &second);
                let rounding = ROUNDING * (most(&first) + most(&second));
                let f_high = (most(&f) + rounding) / w_low.powi(4);
                let (major, minor) = (major2.sqrt(), minor2.sqrt());
                let rho_low = shortest(&rho) / w_high;
                let factor = ((major + rho_low).powi(2) - minor2) * minor;
                let d = f_high / factor;
                let e = 2.0 * minor * d + d * d;
                let g_high = largest(&g) / w_low;
                if factor > 0.0 && d >= 0.0 && d < minor && rho_low > 0.0 {
                    e * g_high / (2.0 * major * rho_low * (minor - d))
                } else {
                    f64::INFINITY
                }
            }
            _ => 0.0,
        };
        if slack >= 0.0 && slack.is_finite() {
            slack
        } else {
            f64::INFINITY
        }
    }

    /// The normal along a piece of edge `a / w`, as Bernstein
    /// coefficients: the implicit equation's gradient there, with the size
    /// of the terms it was formed from.
    fn gradient(&self, a: &[Vector], w: &[f64]) -> Option<(Vec<Vector>, f64)> {
        let shifted = |o: Point| -> Vec<Vector> {
            a.iter()
                .zip(w)
                .map(|(&a, &w)| a - o.to_vector() * w)
                .collect()
        };
        let radial = |g: &[Vector], axis: Vector| -> Vec<Vector> {
            g.iter().map(|&g| g - axis * axis.dot(g)).collect()
        };
        let sized = |c: Vec<Vector>| {
            let size = largest(&c);
            (c, size)
        };
        Some(match *self {
            Self::Plane(n) => (vec![n], 1.0),
            Self::Cylinder { origin, axis } => sized(radial(&shifted(origin), axis)),
            Self::Cone {
                apex,
                axis,
                cos2,
                sin2,
            } => sized(
                shifted(apex)
                    .iter()
                    .map(|&g| (g - axis * axis.dot(g)) * cos2 - axis * (axis.dot(g) * sin2))
                    .collect(),
            ),
            Self::Sphere(centre) => sized(shifted(centre)),
            Self::Torus {
                centre,
                axis,
                major2,
                minor2,
            } => {
                // (|g|^2 + R^2 - r^2) g - 2 R^2 w^2 rho, a quarter of the
                // gradient of (|g|^2 + R^2 - r^2)^2 - 4 R^2 |rho|^2.
                let g = shifted(centre);
                let rho = radial(&g, axis);
                let ww = product(w, w, |x, y| x * y);
                let gg = product(&g, &g, Vector::dot);
                let ww_scaled: Vec<f64> = ww.iter().map(|x| x * (major2 - minor2)).collect();
                let q = sum(&gg, &ww_scaled);
                let first = product(&q, &g, |x, v| v * x);
                let second = product(&ww, &rho, |x, v| v * (-2.0 * major2 * x));
                let size = largest(&first) + largest(&second);
                (sum(&first, &second), size)
            }
            Self::Charted(_) => return None,
        })
    }
}

impl Charted {
    fn of(surface: BSplineSurface, tol: Tolerances) -> OgeomResult<Self> {
        let grid = surface.grid();
        let (nu, nv) = (grid.u_count(), grid.v_count());
        let mut by_u = Vec::with_capacity(nv);
        for j in 0..nv {
            let line: Vec<Weighted<Point>> = (0..nu).filter_map(|i| grid.get(i, j)).collect();
            by_u.push(to_bezier_segments(surface.u_knots(), &line, tol)?);
        }
        let mut breaks_u = vec![by_u[0][0].0.0];
        let mut breaks_v = Vec::new();
        let mut cells = Vec::with_capacity(by_u[0].len());
        for (piece, (u_range, first)) in by_u[0].iter().enumerate() {
            breaks_u.push(u_range.1);
            let mut columns = Vec::with_capacity(first.len());
            for i in 0..first.len() {
                let line: Vec<Weighted<Point>> = by_u.iter().map(|row| row[piece].1[i]).collect();
                columns.push(to_bezier_segments(surface.v_knots(), &line, tol)?);
            }
            if breaks_v.is_empty() {
                breaks_v.push(columns[0][0].0.0);
                breaks_v.extend(columns[0].iter().map(|(range, _)| range.1));
            }
            cells.push(
                (0..columns[0].len())
                    .map(|along| columns.iter().map(|c| c[along].1.clone()).collect())
                    .collect(),
            );
        }
        // Closed along a direction where its first and last lines of
        // control points are one.
        let size = {
            let points: Vec<Point> = (0..nu)
                .flat_map(|i| (0..nv).filter_map(move |j| grid.get(i, j)))
                .map(Weighted::point)
                .collect();
            points
                .iter()
                .map(|p| p.distance(points[0]))
                .fold(0.0, f64::max)
        };
        let same = |x: Option<Weighted<Point>>, y: Option<Weighted<Point>>| match (x, y) {
            (Some(x), Some(y)) => x.point().distance(y.point()) <= 1e-12 * size,
            _ => false,
        };
        let closed_u = (0..nv).all(|j| same(grid.get(0, j), grid.get(nu - 1, j)));
        let closed_v = (0..nu).all(|i| same(grid.get(i, 0), grid.get(i, nv - 1)));
        let width = |b: &[f64]| b[b.len() - 1] - b[0];
        let period = [
            closed_u.then(|| width(&breaks_u)),
            closed_v.then(|| width(&breaks_v)),
        ];
        Ok(Self {
            surface: SurfaceGeometry::BSpline(surface),
            breaks: [breaks_u, breaks_v],
            cells,
            period,
        })
    }

    /// The whole periods to add along one direction to bring `lo` into
    /// the face's own range, where it is closed along it.
    fn wrap(&self, axis: usize, lo: f64) -> f64 {
        let breaks = &self.breaks[axis];
        let margin = 1e-9 * (breaks[breaks.len() - 1] - breaks[0]);
        self.period[axis].map_or(0.0, |p| -((lo - breaks[0] + margin) / p).floor() * p)
    }

    /// The cells along one direction holding `lo..hi` within a margin
    /// (two where it runs along the line between them); otherwise the
    /// line strictly inside it that it crosses, if any, the seam of a
    /// closed face counted.
    fn cells(&self, axis: usize, lo: f64, hi: f64) -> Result<Vec<usize>, Option<f64>> {
        let breaks = &self.breaks[axis];
        let last = breaks.len() - 1;
        let margin = 1e-9 * (breaks[last] - breaks[0]);
        let holding: Vec<usize> = (0..last)
            .filter(|&i| breaks[i] - margin <= lo && hi <= breaks[i + 1] + margin)
            .collect();
        if !holding.is_empty() {
            return Ok(holding);
        }
        let inner = if self.period[axis].is_some() {
            &breaks[1..]
        } else {
            &breaks[1..last]
        };
        Err(inner
            .iter()
            .copied()
            .find(|&k| lo + margin < k && k < hi - margin))
    }
}

/// One piece of a span still to be read: its share `(a, b)` of the span,
/// how deep it lies, and on a spline face a guess at the foot of its
/// start.
struct Piece {
    a: f64,
    b: f64,
    depth: usize,
    start: Option<(f64, f64)>,
}

/// Whether the slope `vectors` (the column derivatives a tangent end sets
/// on `curve`, blended with its weights) stays within `angle` of the
/// field's tangent plane along all of `curve`.
pub(super) fn hold(
    field: &Field,
    curve: &BSplineCurve,
    vectors: &[Vector],
    angle: f64,
    tol: Tolerances,
) -> OgeomResult<Hold> {
    let knots = curve.knots();
    let control = curve.control_points();
    let mut a_line = Vec::with_capacity(control.len());
    let mut w_line = Vec::with_capacity(control.len());
    let mut s_line = Vec::with_capacity(control.len());
    for (c, &v) in control.iter().zip(vectors) {
        let w = c.weight;
        let p = Point::ORIGIN + c.scaled.to_vector() / w;
        a_line.push(field.local.apply(p).to_vector() * w);
        w_line.push(w);
        s_line.push(field.local.apply_vector(v) * w);
    }
    let a_spans = to_bezier_segments(knots, &a_line, tol)?;
    let w_spans = to_bezier_segments(knots, &w_line, tol)?;
    let s_spans = to_bezier_segments(knots, &s_line, tol)?;
    let mut read = 0;
    for ((range, a_span), ((_, w_span), (_, s_span))) in
        a_spans.iter().zip(w_spans.iter().zip(&s_spans))
    {
        let unsure = |x: f64| -> OgeomResult<Hold> {
            Ok(Hold::Unsure(
                curve.point_at(range.0 + (range.1 - range.0) * x, tol)?,
            ))
        };
        let mut stack = vec![Piece {
            a: 0.0,
            b: 1.0,
            depth: 0,
            start: None,
        }];
        while let Some(piece) = stack.pop() {
            read += 1;
            let middle = f64::midpoint(piece.a, piece.b);
            if read > MOST_PIECES || piece.depth > MOST_DEPTH {
                return unsure(middle);
            }
            let a = restricted(a_span, piece.a, piece.b);
            let w = restricted(w_span, piece.a, piece.b);
            let s = restricted(s_span, piece.a, piece.b);
            let (split, path) = match &field.kind {
                Kind::Charted(charted) => {
                    let (read, path) = on_patch(charted, (&a, &w, &s), piece.start, angle, tol)?;
                    match read {
                        Read::Held => continue,
                        Read::Halve => (0.5, Some(path)),
                        Read::Split(x) => (x, Some(path)),
                        Read::Off(distance) => {
                            let t = range.0 + (range.1 - range.0) * middle;
                            return Ok(Hold::Off(curve.point_at(t, tol)?, distance));
                        }
                    }
                }
                kind => {
                    // Read about the piece's middle, so that rounding
                    // scales with the piece and not with where the
                    // surface's frame lies.
                    let centre = at(&a, 0.5) / at(&w, 0.5);
                    let kind = kind.moved(-centre);
                    let a: Vec<Vector> = a.iter().zip(&w).map(|(&a, &w)| a - centre * w).collect();
                    let (normal, size) = kind.gradient(&a, &w).unwrap_or_default();
                    let slack = kind.slack(&a, &w);
                    if slack < angle && within((&normal, size), &s, angle - slack) {
                        continue;
                    }
                    (0.5, None)
                }
            };
            let cut = piece.a + (piece.b - piece.a) * split;
            let guess = |x: f64| {
                path.as_ref()
                    .filter(|p| !p[0].is_empty())
                    .map(|p| (at(&p[0], x), at(&p[1], x)))
            };
            stack.push(Piece {
                a: piece.a,
                b: cut,
                depth: piece.depth + 1,
                start: guess(0.0),
            });
            stack.push(Piece {
                a: cut,
                b: piece.b,
                depth: piece.depth + 1,
                start: guess(split),
            });
        }
    }
    Ok(Hold::Held)
}

/// What one piece read on a spline face settled.
enum Read {
    Held,
    Halve,
    /// Split at this share of the piece, where its path crosses a knot
    /// line of the face.
    Split(f64),
    /// The edge lies this far off the face, more than a confusion.
    Off(f64),
}

/// Read a piece of edge `a / w`, slope `s`, against a spline face, the
/// foot of its start near `start` where given; with the path it followed
/// on the face.
fn on_patch(
    charted: &Charted,
    (a, w, s): (&[Vector], &[f64], &[Vector]),
    start: Option<(f64, f64)>,
    angle: f64,
    tol: Tolerances,
) -> OgeomResult<(Read, [Vec<f64>; 2])> {
    // Four feet, each found from the one before.
    let mut feet = [(0.0, 0.0); 4];
    let mut guess = start;
    for (i, foot) in feet.iter_mut().enumerate() {
        #[allow(clippy::cast_precision_loss)]
        let x = i as f64 / 3.0;
        let p = Point::ORIGIN + at(a, x) / at(w, x);
        let found = match guess {
            None => project_on_surface(&charted.surface, p, 32, tol)?,
            Some(g) => project_on_surface_from(&charted.surface, p, g, tol)?,
        };
        if found.distance > tol.confusion() {
            return Ok((Read::Off(found.distance), [Vec::new(), Vec::new()]));
        }
        *foot = found.parameters;
        guess = Some(found.parameters);
    }
    // On a closed face, each foot taken on the side of the seam the one
    // before it lies on.
    for (axis, period) in charted.period.iter().enumerate() {
        if let Some(period) = *period {
            for i in 1..4 {
                let before = if axis == 0 {
                    feet[i - 1].0
                } else {
                    feet[i - 1].1
                };
                let here = if axis == 0 {
                    &mut feet[i].0
                } else {
                    &mut feet[i].1
                };
                *here += ((before - *here) / period).round() * period;
            }
        }
    }
    let followed = [
        cubic_through(feet.map(|f| f.0)),
        cubic_through(feet.map(|f| f.1)),
    ];
    let read = read_path(charted, (a, w, s), followed.clone(), angle, tol.confusion());
    Ok((read, followed))
}

/// Read a piece of edge `a / w`, slope `s`, against a spline face along
/// `path` on it, the path's image to be proved within `reach` of the edge.
/// A path along the line between two patches is read on both, and holds
/// only where it holds on both: along a crease of the face's spline the
/// two disagree and the piece is not settled.
fn read_path(
    charted: &Charted,
    (a, w, s): (&[Vector], &[f64], &[Vector]),
    mut path: [Vec<f64>; 2],
    angle: f64,
    reach: f64,
) -> Read {
    let mut cells: [Vec<usize>; 2] = [Vec::new(), Vec::new()];
    for axis in 0..2 {
        let lo = path[axis].iter().copied().fold(f64::INFINITY, f64::min);
        let shift = charted.wrap(axis, lo);
        for x in &mut path[axis] {
            *x += shift;
        }
        let lo = lo + shift;
        let hi = path[axis].iter().copied().fold(f64::NEG_INFINITY, f64::max);
        match charted.cells(axis, lo, hi) {
            Ok(found) => cells[axis] = found,
            Err(Some(k)) => {
                let (first, last) = (path[axis][0] - k, path[axis][3] - k);
                if first * last < 0.0 {
                    return Read::Split(crossing(&path[axis], k));
                }
                return Read::Halve;
            }
            Err(None) => return Read::Halve,
        }
    }
    // The edge's middle, from which the patch and the edge are both read,
    // so that rounding scales with the piece and not with where it lies.
    let centre = at(a, 0.5) / at(w, 0.5);
    let a: Vec<Vector> = a.iter().zip(w).map(|(&a, &w)| a - centre * w).collect();
    // The path's feet are not the edge's own: the normal is read where
    // they are and may turn on the way to the foot.
    let bend = bend_near(charted, &path, centre, reach);
    if !bend.is_finite() {
        return Read::Halve;
    }
    for &i in &cells[0] {
        for &j in &cells[1] {
            if !on_cell(
                charted,
                (i, j),
                &path,
                (&a, w, s),
                centre,
                (angle, bend),
                reach,
            ) {
                return Read::Halve;
            }
        }
    }
    Read::Held
}

/// Whether a piece holds on patch `(i, j)` of a spline face, read along
/// `path`, with the edge `a / w` moved by `-centre` and the patch with it.
/// The path's image strays from the edge by `stray`, and the edge's foot
/// lies within twice that of it, over an arc of at most `pi` times
/// `stray` along the face: there the normal turns by at most `bend`
/// times that arc.
fn on_cell(
    charted: &Charted,
    (i, j): (usize, usize),
    path: &[Vec<f64>; 2],
    (a, w, s): (&[Vector], &[f64], &[Vector]),
    centre: Vector,
    (angle, bend): (f64, f64),
    reach: f64,
) -> bool {
    // The path in the cell's own parameters, held inside it.
    let mut path = path.clone();
    for (axis, cell) in [(0, i), (1, j)] {
        let breaks = &charted.breaks[axis];
        let (lo, hi) = (breaks[cell], breaks[cell + 1]);
        for x in &mut path[axis] {
            *x = (x.clamp(lo, hi) - lo) / (hi - lo);
        }
    }
    let net = &charted.cells[i][j];
    let (m, n) = (net.len() - 1, net[0].len() - 1);
    if m == 0 || n == 0 {
        return false;
    }
    let homogeneous: Vec<Vec<Vector>> = net
        .iter()
        .map(|row| {
            row.iter()
                .map(|c| c.scaled.to_vector() - centre * c.weight)
                .collect()
        })
        .collect();
    let weights: Vec<Vec<f64>> = net
        .iter()
        .map(|row| row.iter().map(|c| c.weight).collect())
        .collect();
    let along_u = |grid: &[Vec<Vector>], weights: &[Vec<f64>]| {
        let d: Vec<Vec<Vector>> = (0..m)
            .map(|i| (0..=n).map(|j| grid[i + 1][j] - grid[i][j]).collect())
            .collect();
        let dw: Vec<Vec<f64>> = (0..m)
            .map(|i| (0..=n).map(|j| weights[i + 1][j] - weights[i][j]).collect())
            .collect();
        (d, dw)
    };
    let (a_u, w_u) = along_u(&homogeneous, &weights);
    let (a_v, w_v): (Vec<Vec<Vector>>, Vec<Vec<f64>>) = (
        homogeneous
            .iter()
            .map(|row| row.windows(2).map(|p| p[1] - p[0]).collect())
            .collect(),
        weights
            .iter()
            .map(|row| row.windows(2).map(|p| p[1] - p[0]).collect())
            .collect(),
    );
    let bu = basis(m, &path[0]);
    let bv = basis(n, &path[1]);
    let bu1 = basis(m - 1, &path[0]);
    let bv1 = basis(n - 1, &path[1]);
    let pa = compose(&homogeneous, &bu, &bv);
    let pw = compose(&weights, &bu, &bv);
    let pa_u = compose(&a_u, &bu1, &bv);
    let pw_u = compose(&w_u, &bu1, &bv);
    let pa_v = compose(&a_v, &bu, &bv1);
    let pw_v = compose(&w_v, &bu, &bv1);
    // How far the path's image strays from the edge.
    let low_w = least(&pw).min(least(w));
    if low_w <= 0.0 {
        return false;
    }
    let apart = sum(
        &product(&pa, w, |v, x| v * x),
        &product(a, &pw, |v, x| v * (-x)),
    );
    let scale = largest(&pa) * most(w) + largest(a) * most(&pw);
    let stray = (largest(&apart) + ROUNDING * scale) / (least(&pw) * least(w));
    let turn = bend * std::f64::consts::PI * stray;
    if stray.is_nan() || stray > reach || turn.is_nan() || turn >= angle {
        return false;
    }
    let cross = |x: &[Vector], y: &[Vector]| product(x, y, Vector::cross);
    let terms = [
        product(&pw, &cross(&pa_u, &pa_v), |x, v| v * x),
        product(&pw_v, &cross(&pa_u, &pa), |x, v| v * (-x)),
        product(&pw_u, &cross(&pa, &pa_v), |x, v| v * (-x)),
    ];
    let size = terms.iter().map(|t| largest(t)).sum();
    let normal = sum(&terms[0], &sum(&terms[1], &terms[2]));
    within((&normal, size), s, angle - turn)
}

/// A bound on the curvature of a spline face over every arc along it
/// from a point of `path` of at most `pi` times `reach`: such an arc
/// joins two points of the face at most twice `reach` apart where the
/// curvature `k` keeps `2 k reach` within one. The curvature is bounded
/// on a box about the path, which the arc cannot leave while the box's
/// least stretch keeps its margin farther than the arc. Infinite where it
/// cannot be bounded.
fn bend_near(charted: &Charted, path: &[Vec<f64>; 2], centre: Vector, reach: f64) -> f64 {
    let arc = std::f64::consts::PI * reach;
    let mut spans: [Vec<(usize, f64, f64, f64)>; 2] = [Vec::new(), Vec::new()];
    let mut margins = [0.0; 2];
    for axis in 0..2 {
        let breaks = &charted.breaks[axis];
        let narrowest = breaks
            .windows(2)
            .map(|b| b[1] - b[0])
            .fold(f64::INFINITY, f64::min);
        let margin = 1e-3 * narrowest;
        margins[axis] = margin;
        let lo = path[axis].iter().copied().fold(f64::INFINITY, f64::min) - margin;
        let hi = path[axis].iter().copied().fold(f64::NEG_INFINITY, f64::max) + margin;
        let shifts: &[f64] = match charted.period[axis] {
            Some(p) => &[-p, 0.0, p],
            None => &[0.0],
        };
        for &shift in shifts {
            for (k, b) in breaks.windows(2).enumerate() {
                let (x0, x1) = ((lo + shift).max(b[0]), (hi + shift).min(b[1]));
                if x1 > x0 {
                    let width = b[1] - b[0];
                    spans[axis].push((k, (x0 - b[0]) / width, (x1 - b[0]) / width, x1 - x0));
                }
            }
        }
    }
    let mut stretch = f64::INFINITY;
    let mut bend = 0.0_f64;
    for &(i, u0, u1, wu) in &spans[0] {
        for &(j, v0, v1, wv) in &spans[1] {
            let Some((sigma, kappa)) = bend_on(&charted.cells[i][j], (u0, u1), (v0, v1), centre)
            else {
                return f64::INFINITY;
            };
            stretch = stretch.min(sigma / wu.max(wv));
            bend = larger(bend, kappa);
        }
    }
    let fits = 2.0 * bend * reach <= 1.0 && arc < stretch * margins[0].min(margins[1]);
    if fits { bend } else { f64::INFINITY }
}

/// Over the box `u0..u1` by `v0..v1` of a patch's net, a lower bound on
/// the least stretch of its parametrisation and an upper bound on its
/// curvature, both in the box's own parameters; none where either
/// cannot be read.
fn bend_on(
    net: &[Vec<Weighted<Point>>],
    (u0, u1): (f64, f64),
    (v0, v1): (f64, f64),
    centre: Vector,
) -> Option<(f64, f64)> {
    let (m, n) = (net.len() - 1, net[0].len() - 1);
    if m == 0 || n == 0 {
        return None;
    }
    let box_of = |grid: Vec<Vec<Weighted<Vector>>>| -> Vec<Vec<Weighted<Vector>>> {
        let columns: Vec<Vec<Weighted<Vector>>> = (0..=n)
            .map(|j| restricted(&grid.iter().map(|r| r[j]).collect::<Vec<_>>(), u0, u1))
            .collect();
        (0..=m)
            .map(|i| restricted(&columns.iter().map(|c| c[i]).collect::<Vec<_>>(), v0, v1))
            .collect()
    };
    let grid = box_of(
        net.iter()
            .map(|row| {
                row.iter()
                    .map(|c| Weighted {
                        scaled: c.scaled.to_vector() - centre * c.weight,
                        weight: c.weight,
                    })
                    .collect()
            })
            .collect(),
    );
    let a: Vec<Vec<Vector>> = grid
        .iter()
        .map(|r| r.iter().map(|c| c.scaled).collect())
        .collect();
    let w: Vec<Vec<f64>> = grid
        .iter()
        .map(|r| r.iter().map(|c| c.weight).collect())
        .collect();
    let (a_u, w_u) = (across(&a), across(&w));
    let (a_v, w_v) = (down(&a), down(&w));
    let terms = [
        product2(&w, &product2(&a_u, &a_v, Vector::cross), |x, v| v * x),
        product2(&w_v, &product2(&a_u, &a, Vector::cross), |x, v| v * (-x)),
        product2(&w_u, &product2(&a, &a_v, Vector::cross), |x, v| v * (-x)),
    ];
    let normal: Vec<Vec<Vector>> = (0..terms[0].len())
        .map(|i| {
            (0..terms[0][0].len())
                .map(|j| terms[0][i][j] + terms[1][i][j] + terms[2][i][j])
                .collect()
        })
        .collect();
    let flat = |g: &[Vec<Vector>]| -> Vec<Vector> { g.iter().flatten().copied().collect() };
    let rounding = ROUNDING * terms.iter().map(|t| largest(&flat(t))).sum::<f64>();
    let all = flat(&normal);
    let mean = all.iter().fold(Vector::ZERO, |s, &v| s + v);
    if mean.magnitude().is_nan() || mean.magnitude() <= 0.0 {
        return None;
    }
    let e = mean / mean.magnitude();
    let n_low = -all
        .iter()
        .fold(f64::NEG_INFINITY, |m, v| larger(m, -v.dot(e)))
        - rounding;
    let flat_w: Vec<f64> = w.iter().flatten().copied().collect();
    let (w_low, w_high) = (least(&flat_w), most(&flat_w));
    if !(n_low > 0.0 && w_low > 0.0) {
        return None;
    }
    #[allow(clippy::cast_precision_loss)]
    let (fm, fn_) = (m as f64, n as f64);
    let a_high = largest(&flat(&a));
    let reach_u = fm * (largest(&flat(&a_u)) * w_high + a_high * most(&w_u.concat()));
    let reach_v = fn_ * (largest(&flat(&a_v)) * w_high + a_high * most(&w_v.concat()));
    let cross_low = fm * fn_ * n_low / w_high.powi(3);
    let sigma = cross_low * w_low * w_low / reach_u.hypot(reach_v);
    // The normal's own hodographs, over its degrees.
    #[allow(clippy::cast_precision_loss)]
    let (du, dv) = ((normal.len() - 1) as f64, (normal[0].len() - 1) as f64);
    let rate_u = du * largest(&flat(&across(&normal))) + rounding;
    let rate_v = dv * largest(&flat(&down(&normal))) + rounding;
    let kappa = rate_u.hypot(rate_v) / (n_low * sigma);
    (sigma > 0.0 && kappa.is_finite()).then_some((sigma, kappa))
}

/// The differences of a net along its first index.
fn across<P: Blend + std::ops::Sub<Output = P>>(g: &[Vec<P>]) -> Vec<Vec<P>> {
    g.windows(2)
        .map(|p| p[1].iter().zip(&p[0]).map(|(&x, &y)| x - y).collect())
        .collect()
}

/// The differences of a net along its second index.
fn down<P: Blend + std::ops::Sub<Output = P>>(g: &[Vec<P>]) -> Vec<Vec<P>> {
    g.iter()
        .map(|r| r.windows(2).map(|p| p[1] - p[0]).collect())
        .collect()
}

/// The product of two tensor nets in Bernstein form, its terms `f`.
fn product2<A: Copy, B: Copy, C: Blend>(
    a: &[Vec<A>],
    b: &[Vec<B>],
    f: impl Fn(A, B) -> C,
) -> Vec<Vec<C>> {
    let (m1, n1, m2, n2) = (a.len() - 1, a[0].len() - 1, b.len() - 1, b[0].len() - 1);
    let (ru1, ru2, ru) = (binomials(m1), binomials(m2), binomials(m1 + m2));
    let (rv1, rv2, rv) = (binomials(n1), binomials(n2), binomials(n1 + n2));
    let mut out = vec![vec![C::zero(); n1 + n2 + 1]; m1 + m2 + 1];
    for (i, row) in a.iter().enumerate() {
        for (j, &x) in row.iter().enumerate() {
            for (k, other) in b.iter().enumerate() {
                for (l, &y) in other.iter().enumerate() {
                    let c = ru1[i] * ru2[k] / ru[i + k] * rv1[j] * rv2[l] / rv[j + l];
                    out[i + k][j + l] = out[i + k][j + l].add(f(x, y).scale(c));
                }
            }
        }
    }
    out
}

/// Whether the slope `s` is proved within `angle` of the plane square to
/// `normal`, both Bernstein coefficients over one piece, `size` the
/// largest terms `normal` was formed from.
fn within((normal, size): (&[Vector], f64), s: &[Vector], angle: f64) -> bool {
    if normal.is_empty() {
        return false;
    }
    let lean = product(normal, s, Vector::dot);
    let top = lean.iter().fold(0.0_f64, |m, x| m.max(x.abs())) + ROUNDING * size * largest(s);
    let bottom = shortest(normal) * shortest(s);
    bottom > 0.0 && top.is_finite() && top <= angle * bottom
}

/// The cubic, as Bernstein coefficients, through `q` at 0, 1/3, 2/3 and 1.
fn cubic_through(q: [f64; 4]) -> Vec<f64> {
    let r1 = 27.0 * q[1] - 8.0 * q[0] - q[3];
    let r2 = 27.0 * q[2] - q[0] - 8.0 * q[3];
    vec![q[0], (2.0 * r1 - r2) / 18.0, (2.0 * r2 - r1) / 18.0, q[3]]
}

/// Where `c`, running from one side of `k` to the other, crosses it, by
/// bisection.
fn crossing(c: &[f64], k: f64) -> f64 {
    let rising = c[c.len() - 1] > c[0];
    let (mut lo, mut hi) = (0.0, 1.0);
    for _ in 0..60 {
        let mid = f64::midpoint(lo, hi);
        if (at(c, mid) < k) == rising {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    f64::midpoint(lo, hi)
}

/// The Bernstein polynomials of degree `d` composed with `x`, itself in
/// Bernstein form with values in `[0, 1]`.
fn basis(d: usize, x: &[f64]) -> Vec<Vec<f64>> {
    let one_less: Vec<f64> = x.iter().map(|x| 1.0 - x).collect();
    let mut up = vec![vec![1.0]];
    let mut down = vec![vec![1.0]];
    for k in 0..d {
        up.push(product(&up[k], x, |a, b| a * b));
        down.push(product(&down[k], &one_less, |a, b| a * b));
    }
    let row = binomials(d);
    (0..=d)
        .map(|i| {
            product(&up[i], &down[d - i], |a, b| a * b)
                .iter()
                .map(|c| c * row[i])
                .collect()
        })
        .collect()
}

/// A tensor Bézier net composed with a path whose `u` and `v` Bernstein
/// bases are `bu` and `bv`.
fn compose<P: Blend>(net: &[Vec<P>], bu: &[Vec<f64>], bv: &[Vec<f64>]) -> Vec<P> {
    let mut out: Vec<P> = Vec::new();
    for (j, v) in bv.iter().enumerate() {
        let mut row = vec![P::zero(); bu[0].len()];
        for (i, u) in bu.iter().enumerate() {
            for (r, &x) in row.iter_mut().zip(u) {
                *r = r.add(net[i][j].scale(x));
            }
        }
        let term = product(v, &row, |x, p: P| p.scale(x));
        out = if out.is_empty() {
            term
        } else {
            out.iter().zip(&term).map(|(a, b)| a.add(*b)).collect()
        };
    }
    out
}

/// The binomial coefficients of degree `d`.
fn binomials(d: usize) -> Vec<f64> {
    let mut row = vec![1.0];
    for k in 0..d {
        #[allow(clippy::cast_precision_loss)]
        let next = row[k] * (d - k) as f64 / (k + 1) as f64;
        row.push(next);
    }
    row
}

/// The product of two polynomials in Bernstein form, its terms `f`.
fn product<A: Copy, B: Copy, C: Blend>(a: &[A], b: &[B], f: impl Fn(A, B) -> C) -> Vec<C> {
    let (m, n) = (a.len() - 1, b.len() - 1);
    let (rm, rn, rmn) = (binomials(m), binomials(n), binomials(m + n));
    let mut out = vec![C::zero(); m + n + 1];
    for (i, &x) in a.iter().enumerate() {
        for (j, &y) in b.iter().enumerate() {
            out[i + j] = out[i + j].add(f(x, y).scale(rm[i] * rn[j] / rmn[i + j]));
        }
    }
    out
}

/// The sum of two polynomials in Bernstein form, the lower raised.
fn sum<P: Blend>(a: &[P], b: &[P]) -> Vec<P> {
    let d = a.len().max(b.len()) - 1;
    let (a, b) = (elevated(a, d), elevated(b, d));
    a.iter().zip(&b).map(|(x, y)| x.add(*y)).collect()
}

/// `c` raised to degree `d`.
fn elevated<P: Blend>(c: &[P], d: usize) -> Vec<P> {
    let mut c = c.to_vec();
    while c.len() - 1 < d {
        let k = c.len();
        #[allow(clippy::cast_precision_loss)]
        let next: Vec<P> = (0..=k)
            .map(|i| {
                let f = i as f64 / k as f64;
                let before = if i > 0 { c[i - 1].scale(f) } else { P::zero() };
                let here = if i < k {
                    c[i].scale(1.0 - f)
                } else {
                    P::zero()
                };
                before.add(here)
            })
            .collect();
        c = next;
    }
    c
}

/// `c` at `x`, by de Casteljau.
fn at<P: Blend>(c: &[P], x: f64) -> P {
    let mut c = c.to_vec();
    for k in (1..c.len()).rev() {
        for i in 0..k {
            c[i] = c[i].scale(1.0 - x).add(c[i + 1].scale(x));
        }
    }
    c[0]
}

/// `c` over `a..b` of its parameter, as a polynomial over `0..1`.
fn restricted<P: Blend>(c: &[P], a: f64, b: f64) -> Vec<P> {
    let left = split(c, b).0;
    if a <= 0.0 {
        left
    } else {
        split(&left, a / b).1
    }
}

/// `c` split at `x` into its two halves, each over `0..1`.
fn split<P: Blend>(c: &[P], x: f64) -> (Vec<P>, Vec<P>) {
    let mut work = c.to_vec();
    let d = work.len();
    let mut left = Vec::with_capacity(d);
    let mut right = Vec::with_capacity(d);
    for k in (0..d).rev() {
        left.push(work[0]);
        right.push(work[k]);
        for i in 0..k {
            work[i] = work[i].scale(1.0 - x).add(work[i + 1].scale(x));
        }
    }
    right.reverse();
    (left, right)
}

// The bounds below carry a NaN through rather than drop it, and each
// check that reads them passes only on a comparison a NaN fails.

/// The larger of two bounds, NaN where either is.
fn larger(m: f64, x: f64) -> f64 {
    if m.is_nan() || x.is_nan() {
        f64::NAN
    } else {
        m.max(x)
    }
}

fn largest(c: &[Vector]) -> f64 {
    c.iter().fold(0.0, |m, v| larger(m, v.magnitude()))
}

fn most(c: &[f64]) -> f64 {
    c.iter().fold(0.0, |m, x| larger(m, x.abs()))
}

fn least(c: &[f64]) -> f64 {
    -c.iter().fold(f64::NEG_INFINITY, |m, x| larger(m, -x))
}

/// A lower bound on the length of the polynomial `c` over its piece: its
/// coefficients' least reach along its own unit at the middle; zero
/// where that cannot be read.
fn shortest(c: &[Vector]) -> f64 {
    let middle = at(c, 0.5);
    let size = middle.magnitude();
    if !(size > 0.0 && size.is_finite()) {
        return 0.0;
    }
    let e = middle / size;
    let low = -c
        .iter()
        .fold(f64::NEG_INFINITY, |m, v| larger(m, -v.dot(e)));
    if low.is_finite() { low } else { 0.0 }
}

#[cfg(test)]
mod tests {
    use super::*;
    use ogeom_geom::{ConeSurface, CylinderSurface, OffsetSurface, TorusSurface};
    use ogeom_math::{Cone, ControlGrid, Cylinder, Direction, Frame, KnotVector, Torus};

    const T: Tolerances = Tolerances::millimetres();

    #[test]
    fn bernstein_products_splits_and_raises_agree_with_their_values() {
        let a = [1.0, -2.0, 0.5, 3.0];
        let b = [0.25, 4.0, -1.0];
        let ab = product(&a, &b, |x, y| x * y);
        let raised = elevated(&a, 6);
        let (left, right) = split(&a, 0.3);
        let piece = restricted(&a, 0.2, 0.7);
        for i in 0..=10 {
            let x = f64::from(i) / 10.0;
            assert!((at(&ab, x) - at(&a, x) * at(&b, x)).abs() < 1e-12);
            assert!((at(&raised, x) - at(&a, x)).abs() < 1e-12);
            assert!((at(&left, x) - at(&a, 0.3 * x)).abs() < 1e-12);
            assert!((at(&right, x) - at(&a, 0.3 + 0.7 * x)).abs() < 1e-12);
            assert!((at(&piece, x) - at(&a, 0.2 + 0.5 * x)).abs() < 1e-12);
        }
        // B_1^2 composed with the cubic through 0.1, 0.3, 0.6, 0.8.
        let path = cubic_through([0.1, 0.3, 0.6, 0.8]);
        let composed = basis(2, &path);
        for (x, q) in [(0.0, 0.1), (1.0 / 3.0, 0.3), (2.0 / 3.0, 0.6), (1.0, 0.8)] {
            assert!((at(&path, x) - q).abs() < 1e-12);
            assert!((at(&composed[1], x) - 2.0 * q * (1.0 - q)).abs() < 1e-12);
        }
    }

    #[test]
    fn each_implicit_gradient_is_its_surfaces_normal() {
        // Points and outward normals in closed form; each point given in
        // homogeneous form with weight 2.
        let (u, v) = (0.7_f64, -0.4_f64);
        let (su, cu) = u.sin_cos();
        let (sv, cv) = v.sin_cos();
        let z = Vector::new(0.0, 0.0, 1.0);
        let alpha = 0.3_f64;
        let cases = [
            (
                Kind::Torus {
                    centre: Point::ORIGIN,
                    axis: z,
                    major2: 9.0,
                    minor2: 1.0,
                },
                Vector::new((3.0 + cv) * cu, (3.0 + cv) * su, sv),
                Vector::new(cv * cu, cv * su, sv),
            ),
            (
                Kind::Cone {
                    apex: Point::ORIGIN,
                    axis: z,
                    cos2: alpha.cos().powi(2),
                    sin2: alpha.sin().powi(2),
                },
                Vector::new(2.0 * alpha.tan() * cu, 2.0 * alpha.tan() * su, 2.0),
                Vector::new(alpha.cos() * cu, alpha.cos() * su, -alpha.sin()),
            ),
            (
                Kind::Sphere(Point::ORIGIN),
                Vector::new(cv * cu, cv * su, sv),
                Vector::new(cv * cu, cv * su, sv),
            ),
            (
                Kind::Cylinder {
                    origin: Point::ORIGIN,
                    axis: z,
                },
                Vector::new(cu, su, 5.0),
                Vector::new(cu, su, 0.0),
            ),
            (Kind::Plane(z), Vector::new(1.0, 2.0, 0.0), z),
        ];
        for (kind, p, normal) in cases {
            let g = kind.gradient(&[p * 2.0], &[2.0]).unwrap_or_default().0[0];
            assert!(g.dot(normal) > 0.0, "{g:?} against {normal:?}");
            assert!(g.cross(normal).magnitude() < 1e-12 * g.magnitude());
        }
    }

    /// The quarter of the unit circle in `z = 0` from `x` to `y`, rational
    /// quadratic, and a cylinder round it.
    fn arc_on_cylinder() -> OgeomResult<(BSplineCurve, SurfaceGeometry)> {
        let r = std::f64::consts::FRAC_1_SQRT_2;
        let control = vec![
            Weighted::new(Point::new(1.0, 0.0, 0.0), 1.0, T)?,
            Weighted::new(Point::new(1.0, 1.0, 0.0), r, T)?,
            Weighted::new(Point::new(0.0, 1.0, 0.0), 1.0, T)?,
        ];
        let knots = KnotVector::new(vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0], 2)?;
        let arc = BSplineCurve::rational(knots, control)?;
        let cylinder = Cylinder::new(Frame::WORLD, 1.0, T)?;
        let face = SurfaceGeometry::Cylinder(CylinderSurface::new(cylinder, (-1.0, 1.0))?);
        Ok((arc, face))
    }

    #[test]
    fn a_slope_along_a_cylinders_rulings_is_proved_and_one_leaning_off_is_not() -> OgeomResult<()> {
        // Along the arc the cylinder's tangent plane holds z: a slope of z
        // at every column is in it exactly, and one leaning out by a
        // thousandth is off it by that much at every point.
        let (arc, face) = arc_on_cylinder()?;
        let up = vec![Vector::new(0.0, 0.0, 1.0); 3];
        let leaning: Vec<Vector> = arc
            .control_points()
            .iter()
            .map(|c| {
                let p = c.point();
                Vector::new(p.x, p.y, 0.0) * 1e-3 + Vector::new(0.0, 0.0, 1.0)
            })
            .collect();
        let spline = face.to_bspline(T)?;
        for surface in [face, SurfaceGeometry::BSpline(spline)] {
            let field = Field::of(&surface, Transform::IDENTITY, "first", T)?;
            assert!(matches!(hold(&field, &arc, &up, 1e-6, T)?, Hold::Held));
            assert!(matches!(
                hold(&field, &arc, &leaning, 1e-6, T)?,
                Hold::Unsure(_)
            ));
        }
        Ok(())
    }

    #[test]
    fn a_spline_cylinders_curvature_bound_covers_its_curvature() -> OgeomResult<()> {
        // A cylinder of radius 2 in its exact spline form curves by 1/2
        // across its rulings and not at all along them: the bound read
        // about a point of it is at least 1/2.
        let cylinder = Cylinder::new(Frame::WORLD, 2.0, T)?;
        let face = SurfaceGeometry::Cylinder(CylinderSurface::new(cylinder, (-1.0, 1.0))?);
        let spline = face.to_bspline(T)?;
        let ((u0, u1), (v0, v1)) = spline.domain();
        let charted = Charted::of(spline, T)?;
        let (u, v) = (u0 + 0.3 * (u1 - u0), f64::midpoint(v0, v1));
        let bend = bend_near(&charted, &[vec![u; 4], vec![v; 4]], Vector::ZERO, 1e-7);
        assert!((0.5..=10.0).contains(&bend), "{bend}");
        Ok(())
    }

    #[test]
    fn a_section_a_little_off_a_spline_face_is_named_off_it() -> OgeomResult<()> {
        // The arc at radius 1 + 1e-5 about the axis of a unit cylinder
        // stands that far off it everywhere, a hundred confusions.
        let (arc, face) = arc_on_cylinder()?;
        let grown = 1.0 + 1e-5;
        let control = arc
            .control_points()
            .iter()
            .map(|c| {
                let p = c.point();
                Weighted::new(Point::new(p.x * grown, p.y * grown, p.z), c.weight, T)
            })
            .collect::<OgeomResult<Vec<_>>>()?;
        let knots = KnotVector::new(vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0], 2)?;
        let off = BSplineCurve::rational(knots, control)?;
        let field = Field::of(
            &SurfaceGeometry::BSpline(face.to_bspline(T)?),
            Transform::IDENTITY,
            "first",
            T,
        )?;
        let up = vec![Vector::new(0.0, 0.0, 1.0); 3];
        let Hold::Off(_, distance) = hold(&field, &off, &up, 1e-6, T)? else {
            panic!("the arc is not named off the face");
        };
        assert!((distance - 1e-5).abs() < 1e-9, "{distance}");
        Ok(())
    }

    #[test]
    fn along_a_crease_a_slope_holds_only_where_both_sides_hold_it() -> OgeomResult<()> {
        // Two flat patches meeting along x = 0: z = 0 for x < 0 and z = x
        // for x > 0. Along the crease the slope y is in both tangent
        // planes; -x is in the first and leans off the second by 45°.
        let grid = ControlGrid::new(
            vec![
                Point::new(-1.0, 0.0, 0.0),
                Point::new(-1.0, 2.0, 0.0),
                Point::new(0.0, 0.0, 0.0),
                Point::new(0.0, 2.0, 0.0),
                Point::new(1.0, 0.0, 1.0),
                Point::new(1.0, 2.0, 1.0),
            ],
            3,
            2,
        )?;
        let u = KnotVector::new(vec![0.0, 0.0, 0.5, 1.0, 1.0], 1)?;
        let v = KnotVector::new(vec![0.0, 0.0, 1.0, 1.0], 1)?;
        let creased = SurfaceGeometry::BSpline(BSplineSurface::new(u, v, &grid, T)?);
        let field = Field::of(&creased, Transform::IDENTITY, "first", T)?;
        let line = BSplineCurve::new(
            KnotVector::new(vec![0.0, 0.0, 1.0, 1.0], 1)?,
            vec![Point::new(0.0, 0.5, 0.0), Point::new(0.0, 1.5, 0.0)],
            T,
        )?;
        let along = vec![Vector::new(0.0, 1.0, 0.0); 2];
        let across = vec![Vector::new(-1.0, 0.0, 0.0); 2];
        assert!(matches!(hold(&field, &line, &along, 1e-6, T)?, Hold::Held));
        assert!(matches!(
            hold(&field, &line, &across, 1e-6, T)?,
            Hold::Unsure(_)
        ));
        Ok(())
    }

    /// The quarter of the circle about `centre` of radius `r` from
    /// `centre + r x` to `centre + r y`, as a rational quadratic Bézier:
    /// its homogeneous points and weights, weights not all one.
    fn quarter(centre: Point, x: Vector, y: Vector, r: f64) -> (Vec<Vector>, Vec<f64>) {
        let h = std::f64::consts::FRAC_1_SQRT_2;
        let points = [centre + x * r, centre + (x + y) * r, centre + y * r];
        let w = vec![1.0, h, 1.0];
        let a = points
            .iter()
            .zip(&w)
            .map(|(p, w)| p.to_vector() * *w)
            .collect();
        (a, w)
    }

    /// Whether `kind`'s gradient along the arc `(a, w)` lies along
    /// `normal` of each point of it.
    fn along_arc(kind: &Kind, (a, w): (Vec<Vector>, Vec<f64>), normal: impl Fn(Point) -> Vector) {
        let (g, _) = kind.gradient(&a, &w).unwrap_or_default();
        for i in 0..=8 {
            let x = f64::from(i) / 8.0;
            let p = Point::ORIGIN + at(&a, x) / at(&w, x);
            let (g, n) = (at(&g, x), normal(p));
            assert!(
                g.cross(n).magnitude() <= 1e-12 * g.magnitude() && g.magnitude() > 0.0,
                "at {p:?} the gradient {g:?} is off the normal {n:?}"
            );
        }
    }

    #[test]
    fn cone_and_torus_gradients_follow_rational_arcs_on_them() {
        let z = Vector::new(0.0, 0.0, 1.0);
        let (x, y) = (Vector::new(1.0, 0.0, 0.0), Vector::new(0.0, 1.0, 0.0));
        // A tube circle of the torus R = 3, r = 1: the normal points from
        // the tube's centre (3, 0, 0).
        let torus = Kind::Torus {
            centre: Point::ORIGIN,
            axis: z,
            major2: 9.0,
            minor2: 1.0,
        };
        let tube = Point::new(3.0, 0.0, 0.0);
        along_arc(&torus, quarter(tube, x, z, 1.0), |p| p - tube);
        // A circle of the cone about z, apex the origin, half angle 0.3,
        // at height 2: the normal is (cos a cos u, cos a sin u, -sin a).
        let alpha = 0.3_f64;
        let cone = Kind::Cone {
            apex: Point::ORIGIN,
            axis: z,
            cos2: alpha.cos().powi(2),
            sin2: alpha.sin().powi(2),
        };
        let ring = Point::new(0.0, 0.0, 2.0);
        along_arc(&cone, quarter(ring, x, y, 2.0 * alpha.tan()), |p| {
            let radial = Vector::new(p.x, p.y, 0.0);
            radial / radial.magnitude() * alpha.cos() - z * alpha.sin()
        });
    }

    #[test]
    fn an_offset_cone_or_torus_is_read_as_the_cone_or_torus_it_is() -> OgeomResult<()> {
        // The offset's own points and normals, read by the surface, against
        // the gradient of the kind the offset is read as.
        let frame = Frame::new(Point::new(1.0, 2.0, 3.0), Direction::Z, Direction::X, T)?;
        let cone = ConeSurface::new(Cone::new(frame, 1.5, 0.4, T)?, (-1.0, 2.0))?;
        let torus = TorusSurface::new(Torus::new(frame, 3.0, 1.0, T)?);
        for basis in [SurfaceGeometry::Cone(cone), SurfaceGeometry::Torus(torus)] {
            for distance in [0.25, -0.25] {
                let offset =
                    SurfaceGeometry::Offset(Box::new(OffsetSurface::new(basis.clone(), distance)?));
                let kind = Kind::of(&offset, "first", T)?;
                for (u, v) in [(0.3, 0.5), (2.0, -0.7), (4.0, 1.2)] {
                    let p = offset.point_at(u, v, T)?;
                    let n = offset.normal_at(u, v, T)?.vector();
                    let (g, _) = kind.gradient(&[p.to_vector()], &[1.0]).unwrap_or_default();
                    assert!(
                        g[0].cross(n).magnitude() <= 1e-9 * g[0].magnitude(),
                        "offset {distance} at {p:?}: {:?} against {n:?}",
                        g[0]
                    );
                }
            }
        }
        Ok(())
    }

    /// The sine of the angle between `u` and `v`.
    fn sine(u: Vector, v: Vector) -> f64 {
        u.cross(v).magnitude() / (u.magnitude() * v.magnitude())
    }

    /// The largest sine, over a segment, between the gradient `gradient`
    /// and the normal `normal` at the nearest point of the face, both
    /// closed forms.
    fn worst_turn(
        ends: [Vector; 2],
        gradient: impl Fn(Vector) -> Vector,
        normal: impl Fn(Vector) -> Vector,
    ) -> f64 {
        (0..=64)
            .map(|k| {
                let x = ends[0] + (ends[1] - ends[0]) * (f64::from(k) / 64.0);
                sine(gradient(x), normal(x))
            })
            .fold(0.0, f64::max)
    }

    #[test]
    fn a_cone_or_torus_slack_covers_the_turn_of_its_gradient_off_the_face() {
        let z = Vector::new(0.0, 0.0, 1.0);
        let off = 1e-4;
        // A segment along a ruling, `off` from it along the cone's normal.
        for degrees in [20.0_f64, 70.0] {
            let (sin, cos) = degrees.to_radians().sin_cos();
            let cone = Kind::Cone {
                apex: Point::ORIGIN,
                axis: z,
                cos2: cos * cos,
                sin2: sin * sin,
            };
            let ruling = Vector::new(sin, 0.0, cos);
            let n = Vector::new(cos, 0.0, -sin);
            let ends = [ruling + n * off, ruling * 2.0 + n * off];
            let gradient = |x: Vector| {
                let radial = Vector::new(x.x, x.y, 0.0);
                radial * (cos * cos) - z * (sin * sin * x.z)
            };
            let normal = |x: Vector| {
                let radial = Vector::new(x.x, x.y, 0.0);
                radial / radial.magnitude() * cos - z * sin
            };
            let worst = worst_turn(ends, gradient, normal);
            let slack = cone.slack(&ends, &[1.0, 1.0]);
            assert!(
                worst > 0.0 && worst <= slack && slack <= 8.0 * worst,
                "{degrees}: {worst} {slack}"
            );
        }
        // A segment square to a meridian, starting `off` from the tube.
        let (major, minor) = (3.0, 1.0);
        let torus = Kind::Torus {
            centre: Point::ORIGIN,
            axis: z,
            major2: major * major,
            minor2: minor * minor,
        };
        let (sin, cos) = 60.0_f64.to_radians().sin_cos();
        let start = Vector::new(major + (minor + off) * cos, 0.0, (minor + off) * sin);
        let ends = [
            start - Vector::new(0.0, 0.1, 0.0),
            start + Vector::new(0.0, 0.1, 0.0),
        ];
        let gradient = |x: Vector| {
            let radial = Vector::new(x.x, x.y, 0.0);
            x * (4.0 * (x.dot(x) + major * major - minor * minor)) - radial * (8.0 * major * major)
        };
        let normal = |x: Vector| {
            let radial = Vector::new(x.x, x.y, 0.0);
            x - radial / radial.magnitude() * major
        };
        let worst = worst_turn(ends, gradient, normal);
        let slack = torus.slack(&ends, &[1.0, 1.0]);
        assert!(
            worst > 0.0 && worst <= slack && slack <= 8.0 * worst,
            "torus: {worst} {slack}"
        );
        // A spindle torus, R = 1 < r = 3, read near its axis: (R + rho)^2
        // - r^2 is negative there, so no distance is bounded and the piece
        // is refused, never held on a negative distance.
        let spindle = Kind::Torus {
            centre: Point::ORIGIN,
            axis: z,
            major2: 1.0,
            minor2: 9.0,
        };
        let near_axis = [Vector::new(0.5, 0.0, 2.0), Vector::new(0.5, 0.1, 2.0)];
        assert!(spindle.slack(&near_axis, &[1.0, 1.0]).is_infinite());
        // A cone a hundred-thousandth of a radian from flat is refused.
        let (sin, cos) = 1e-5_f64.sin_cos();
        let flat = Kind::Cone {
            apex: Point::ORIGIN,
            axis: z,
            cos2: cos * cos,
            sin2: sin * sin,
        };
        assert!(
            flat.slack(&[Vector::new(1.0, 0.0, 0.0)], &[1.0])
                .is_infinite()
        );
        let cylinder = Kind::Cylinder {
            origin: Point::ORIGIN,
            axis: z,
        };
        assert!(cylinder.slack(&[Vector::new(1.0, 0.0, 0.0)], &[1.0]) == 0.0);
    }
}
