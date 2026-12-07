//! A sheet laid along a surface of revolution's parallels and meridians.
//!
//! Every surface handled is charted with `u` the angle about its axis, in
//! radians, and `v` running along its meridians, so a parallel is a row of
//! constant `v` and its length per unit of `u` is its distance from the
//! axis. The sheet point `(x, y)` lands at `u0 + x / r0` (the sign of `x`
//! read against `+u`) and at the `v` reached by going a length `y` along
//! the meridian from `v0`. A cylinder, a cone, a sphere and a torus run
//! their meridians at a constant speed in `v`, read in closed form. A
//! revolved curve, and a trimmed or offset surface of revolution, have the
//! meridian's length integrated by adaptive Gauss-Legendre quadrature,
//! split at the chart's knot lines, and inverted by Newton steps held
//! inside a bracket.

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use ogeom_core::{OgeomResult, ogeom_bail};
use ogeom_geom::{Surface as _, SurfaceGeometry};
use ogeom_math::{Point, Point2, Vector2};

use super::{SurfaceSheet, knot_lines, nearest};

/// The most bracket widenings, or Newton steps, taken.
const MOST_STEPS: usize = 100;

/// The most halvings of one span of the quadrature.
const MOST_HALVINGS: u32 = 48;

/// The five-point Gauss-Legendre rule on `[-1, 1]`: nodes and weights.
const GAUSS: [(f64, f64); 5] = [
    (0.0, 0.568_888_888_888_888_9),
    (-0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
    (0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
    (-0.906_179_845_938_664, 0.236_926_885_056_189_1),
    (0.906_179_845_938_664, 0.236_926_885_056_189_1),
];

/// How a surface's meridians are measured.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum Meridian {
    /// `v` is the height along the axis; the radius is fixed.
    Cylinder,
    /// `v` is the height along the axis; the signed radius is
    /// `reference + tan v`.
    Cone { tan: f64, reference: f64 },
    /// `v` is the latitude.
    Sphere { radius: f64 },
    /// `v` is the angle round the tube.
    Torus { major: f64, minor: f64 },
    /// Measured on the chart's derivatives, the length integrated.
    Integrated,
}

impl Meridian {
    /// How `surface`'s meridians are measured; `None` where it is not a
    /// surface of revolution charted by its angle about the axis.
    pub(super) fn of(surface: &SurfaceGeometry) -> Option<Self> {
        Some(match surface {
            SurfaceGeometry::Cylinder(_) => Self::Cylinder,
            SurfaceGeometry::Cone(c) => {
                let cone = c.cone();
                Self::Cone {
                    tan: cone.half_angle().tan(),
                    reference: cone.reference_radius(),
                }
            }
            SurfaceGeometry::Sphere(s) => Self::Sphere {
                radius: s.sphere().radius(),
            },
            SurfaceGeometry::Torus(t) => {
                let torus = t.torus();
                Self::Torus {
                    major: torus.major_radius(),
                    minor: torus.minor_radius(),
                }
            }
            SurfaceGeometry::Revolution(_) => Self::Integrated,
            // Both share their basis's chart.
            SurfaceGeometry::Trimmed(t) => Self::of(t.basis()).map(|_| Self::Integrated)?,
            SurfaceGeometry::Offset(o) => Self::of(o.basis()).map(|_| Self::Integrated)?,
            _ => return None,
        })
    }

    /// The meridian's length per unit of `v`, where it is constant.
    fn speed(self) -> Option<f64> {
        match self {
            Self::Cylinder => Some(1.0),
            Self::Cone { tan, .. } => Some(tan.hypot(1.0)),
            Self::Sphere { radius } => Some(radius),
            Self::Torus { minor, .. } => Some(minor),
            Self::Integrated => None,
        }
    }
}

/// A sheet laid along parallels.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct Parallels {
    /// The origin's distance from the axis.
    pub(super) r0: f64,
    /// `1` where the sheet's `+x` runs along the chart's `+u` at the
    /// origin, `-1` where against it.
    pub(super) sx: f64,
    /// `1` where the sheet's `+y` runs along the chart's `+v` at the
    /// origin, `-1` where against it.
    pub(super) sy: f64,
    pub(super) meridian: Meridian,
}

impl SurfaceSheet {
    /// The chart position the sheet point `p` lands on along parallels, to
    /// `accuracy` in space, and the stretch along its parallel, `r / r0`.
    pub(super) fn along_parallels(
        &self,
        par: &Parallels,
        p: Point2,
        accuracy: f64,
    ) -> OgeomResult<(Point2, f64)> {
        let tol = self.tol;
        let length = par.sy * p.y;
        let v = match par.meridian.speed() {
            Some(speed) => self.origin.y + length / speed,
            None => self.meridian_reach(length, accuracy, p)?,
        };
        let Some(r) = self.clear_of_axis(par, v)? else {
            ogeom_bail!(
                Construction,
                "the meridian through the sheet's origin reaches the surface's axis, a \
                 pole of its chart, before the sheet point {p:?}"
            );
        };
        let u = self.origin.x + par.sx * p.x / par.r0;
        if par.meridian == Meridian::Integrated && !self.surface.is_periodic_u() {
            let ((ua, ub), _) = self.surface.domain();
            let slack = tol.parametric();
            if u < ua - slack || u > ub + slack {
                ogeom_bail!(
                    Construction,
                    "the sheet point {p:?} runs off the surface's domain at chart \
                     position ({u}, {v})"
                );
            }
        }
        Ok((Point2::new(u, v), r / par.r0))
    }

    /// The sheet point along parallels that lands on `p`, whose projection
    /// on the surface is the chart position `uv`: of the turns of a
    /// periodic chart, the angle nearest the origin's and, on a closed
    /// meridian, the shortest way along it that keeps off the axis. `None` where every way along the meridian
    /// reaches the axis first, as on a cone's other nappe.
    pub(super) fn parallels_back(
        &self,
        par: &Parallels,
        uv: Point2,
        p: Point,
    ) -> OgeomResult<Option<Point2>> {
        let tol = self.tol;
        let accuracy = tol.confusion() * 1e-3;
        let (u0, v0) = (self.origin.x, self.origin.y);
        // The projection's own tolerance kept out of the result: Gauss-Newton
        // steps from `uv` on `p`'s offset along the surface. The chart's
        // derivatives are square to each other on a surface of revolution,
        // so each step reads its two parts on them apart.
        let mut uv = uv;
        for _ in 0..8 {
            let (su, sv) = self.surface.d1_at(uv.x, uv.y, tol)?;
            let miss = p - self.surface.point_at(uv.x, uv.y, tol)?;
            let step = Vector2::new(miss.dot(su) / su.dot(su), miss.dot(sv) / sv.dot(sv));
            if !(step.x.is_finite() && step.y.is_finite()) {
                break;
            }
            uv += step;
            if (su * step.x + sv * step.y).magnitude() <= accuracy * 1e-3 {
                break;
            }
        }
        let ((ua, ub), (va, vb)) = self.surface.domain();
        let periods = [
            self.surface.is_periodic_u().then_some(ub - ua),
            self.surface.is_periodic_v().then_some(vb - va),
        ];
        let near = nearest(uv, self.origin, periods);
        let x = par.sx * par.r0 * (near.x - u0);
        let length = |a: f64, b: f64| match par.meridian.speed() {
            Some(speed) => Ok(speed * (b - a)),
            None => self.meridian_length(a, b, accuracy),
        };
        let to_near = length(v0, near.y)?;
        let ways: Vec<(f64, f64)> = match periods[1] {
            Some(period) => {
                let whole = length(va, vb)?;
                [0.0_f64, -1.0, 1.0]
                    .into_iter()
                    .map(|k| (k.mul_add(period, near.y), k.mul_add(whole, to_near)))
                    .collect()
            }
            None => vec![(near.y, to_near)],
        };
        let mut best: Option<f64> = None;
        for (v, along) in ways {
            if self.clear_of_axis(par, v)?.is_some() && best.is_none_or(|b| along.abs() < b.abs()) {
                best = Some(along);
            }
        }
        Ok(best.map(|along| Point2::new(x, par.sy * along)))
    }

    /// The distance from the axis at `v` on the origin's meridian; `None`
    /// where the meridian from the origin to `v` comes within the
    /// confusion distance of the axis.
    fn clear_of_axis(&self, par: &Parallels, v: f64) -> OgeomResult<Option<f64>> {
        let tol = self.tol;
        let (u0, v0) = (self.origin.x, self.origin.y);
        let r = match par.meridian {
            Meridian::Cylinder => par.r0,
            Meridian::Cone { tan, reference } => {
                // Linear in `v`: off the axis at both ends is off it between.
                let (from, to) = (tan.mul_add(v0, reference), tan.mul_add(v, reference));
                if from * to <= 0.0 {
                    return Ok(None);
                }
                to.abs()
            }
            Meridian::Sphere { radius } => {
                if v.abs() >= FRAC_PI_2 {
                    return Ok(None);
                }
                radius * v.cos()
            }
            Meridian::Torus { major, minor } => {
                // The least of `cos` between `v0` and `v`: -1 where an odd
                // multiple of pi lies between them, else the lesser end.
                let (lo, hi) = (v0.min(v), v0.max(v));
                let odd = ((lo - PI) / TAU).ceil().mul_add(TAU, PI);
                let least = if odd <= hi {
                    -1.0
                } else {
                    lo.cos().min(hi.cos())
                };
                if minor.mul_add(least, major) <= tol.confusion() {
                    return Ok(None);
                }
                minor.mul_add(v.cos(), major)
            }
            Meridian::Integrated => {
                // The signed distance from the axis: the `u` tangent's part
                // along the origin's, whose length is the distance and which
                // turns round where the meridian crosses the axis. Sampled
                // evenly, so a meridian that touches the axis and comes back
                // between two samples is not seen.
                const SAMPLES: u32 = 16;
                let (su0, _) = self.surface.d1_at(u0, v0, tol)?;
                let along = su0 * (1.0 / su0.magnitude());
                let mut signed = par.r0;
                for k in 1..=SAMPLES {
                    let t = (v - v0).mul_add(f64::from(k) / f64::from(SAMPLES), v0);
                    let (su, _) = self.surface.d1_at(u0, t, tol)?;
                    signed = su.dot(along);
                    if signed <= tol.confusion() {
                        return Ok(None);
                    }
                }
                signed
            }
        };
        Ok((r > tol.confusion()).then_some(r))
    }

    /// The `v` a length `length` along the origin's meridian reaches from
    /// the origin, signed along `+v`, to `accuracy`: a bracket widened from
    /// the origin's own speed, then Newton steps on the integrated length,
    /// bisecting where one leaves the bracket.
    fn meridian_reach(&self, length: f64, accuracy: f64, p: Point2) -> OgeomResult<f64> {
        let tol = self.tol;
        let (u0, v0) = (self.origin.x, self.origin.y);
        if length == 0.0 {
            return Ok(v0);
        }
        let speed = |t: f64| -> OgeomResult<f64> {
            let speed = self.surface.d1_at(u0, t, tol)?.1.magnitude();
            if speed.is_nan() || speed <= 0.0 {
                ogeom_bail!(
                    Construction,
                    "the meridian through the sheet's origin stalls in the surface's \
                     chart at ({u0}, {t})"
                );
            }
            Ok(speed)
        };
        let dir = length.signum();
        let target = length.abs();
        let (_, (va, vb)) = self.surface.domain();
        let end = if dir > 0.0 { vb } else { va };
        let bounded = !self.surface.is_periodic_v();
        // Each length measured is held to a share of the accuracy, so that
        // the few measured on the way, added up, stay within half of it.
        let share = accuracy / 32.0;
        // `low` falls short of the length, `high` reaches it, each with its
        // length from the origin.
        let mut low = (v0, 0.0);
        let mut high = None;
        let mut step = target / speed(v0)?;
        for _ in 0..MOST_STEPS {
            let mut t = dir.mul_add(step, low.0);
            let ended = bounded && (t - end) * dir >= 0.0;
            if ended {
                t = end;
            }
            let reached = dir.mul_add(self.meridian_length(low.0, t, share)?, low.1);
            if reached >= target {
                high = Some((t, reached));
                break;
            }
            if ended {
                ogeom_bail!(
                    Construction,
                    "the sheet point {p:?} runs off the surface's domain along the \
                     meridian through the sheet's origin, at chart position ({u0}, {end})"
                );
            }
            low = (t, reached);
            step *= 2.0;
        }
        let Some(mut high) = high else {
            ogeom_bail!(
                Construction,
                "the meridian through the sheet's origin does not reach the sheet point {p:?}"
            );
        };
        let mut now = if high.1 - target < target - low.1 {
            high
        } else {
            low
        };
        for _ in 0..MOST_STEPS {
            let miss = target - now.1;
            if miss.abs() <= accuracy / 2.0 {
                return Ok(now.0);
            }
            let mut next = (dir * miss).mul_add(1.0 / speed(now.0)?, now.0);
            let inside = (next - low.0) * dir > 0.0 && (high.0 - next) * dir > 0.0;
            if !inside {
                next = f64::midpoint(low.0, high.0);
                if next == low.0 || next == high.0 {
                    // The bracket is as narrow as the parameter resolves.
                    return Ok(now.0);
                }
            }
            let reached = dir.mul_add(self.meridian_length(now.0, next, share)?, now.1);
            if reached < target {
                low = (next, reached);
            } else {
                high = (next, reached);
            }
            now = (next, reached);
        }
        ogeom_bail!(
            Construction,
            "the length along the meridian through the sheet's origin to the sheet point \
             {p:?} does not settle"
        )
    }

    /// The length of the origin's meridian from `v = a` to `v = b`, signed
    /// along `+v`, to `tolerance`: cut at the chart's knot lines in `v`,
    /// where the speed's derivatives may jump, each piece held to its share
    /// of the tolerance.
    fn meridian_length(&self, a: f64, b: f64, tolerance: f64) -> OgeomResult<f64> {
        if a == b {
            return Ok(0.0);
        }
        let (lo, hi) = (a.min(b), a.max(b));
        let (_, (va, vb)) = self.surface.domain();
        let period = self.surface.is_periodic_v().then_some(vb - va);
        let mut cuts = vec![lo, hi];
        for &knot in &knot_lines(&self.surface).0[1] {
            match period {
                Some(period) if period > 0.0 => {
                    let mut k = ((lo - knot) / period).ceil();
                    loop {
                        let line = k.mul_add(period, knot);
                        if line >= hi {
                            break;
                        }
                        if line > lo {
                            cuts.push(line);
                        }
                        k += 1.0;
                    }
                }
                _ => {
                    if knot > lo && knot < hi {
                        cuts.push(knot);
                    }
                }
            }
        }
        cuts.sort_by(f64::total_cmp);
        let mut total = 0.0;
        for pair in cuts.windows(2) {
            total += self.speed_integral(
                pair[0],
                pair[1],
                tolerance * (pair[1] - pair[0]) / (hi - lo),
            )?;
        }
        Ok(if b > a { total } else { -total })
    }

    /// The integral of the meridian's speed over `[a, b]`, `a < b`, to
    /// `tolerance`: five-point Gauss-Legendre on each span, a span halved
    /// until its halves agree with it within its share.
    fn speed_integral(&self, a: f64, b: f64, tolerance: f64) -> OgeomResult<f64> {
        let tol = self.tol;
        let u0 = self.origin.x;
        let rule = |lo: f64, hi: f64| -> OgeomResult<f64> {
            let (middle, half) = (f64::midpoint(lo, hi), (hi - lo) / 2.0);
            let mut sum = 0.0;
            for (node, weight) in GAUSS {
                let t = half.mul_add(node, middle);
                sum += weight * self.surface.d1_at(u0, t, tol)?.1.magnitude();
            }
            Ok(sum * half)
        };
        let mut total = 0.0;
        let mut spans = vec![(a, b, rule(a, b)?, tolerance, 0)];
        while let Some((lo, hi, whole, share, depth)) = spans.pop() {
            let middle = f64::midpoint(lo, hi);
            let (left, right) = (rule(lo, middle)?, rule(middle, hi)?);
            if (left + right - whole).abs() <= share || middle <= lo || middle >= hi {
                total += left + right;
            } else if depth >= MOST_HALVINGS {
                ogeom_bail!(
                    Construction,
                    "the length of the meridian through the sheet's origin cannot be \
                     measured to {tolerance:.3e} near chart position ({u0}, {middle})"
                );
            } else {
                spans.push((lo, middle, left, share / 2.0, depth + 1));
                spans.push((middle, hi, right, share / 2.0, depth + 1));
            }
        }
        Ok(total)
    }
}
