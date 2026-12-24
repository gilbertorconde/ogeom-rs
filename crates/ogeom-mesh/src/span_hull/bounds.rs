//! Bounds on a surface's derivatives over a box of its chart, and on a
//! curve's, over a range of its parameter.
//!
//! Each is found from the geometry's structure, never from where it was
//! evaluated:
//!
//! - on the elementary surfaces, closed forms: a plane's tangents are its
//!   frame's axes, a drum's are `r` and its axis; a sphere's `|S_u|` is
//!   `r |cos v|`, a torus's `|R + r cos v|` and a cone's `|r(v)|`, each
//!   monotone between the turning points of `cos` or linear, so its largest
//!   value over an interval is at an end or at a turning point inside it;
//! - on a revolution, `|S_u|` is the profile's distance from the axis,
//!   convex, so no larger than at the corners of the profile's box, and
//!   `|S_v|` the profile's speed; on an extrusion, `|S_u|` the curve's speed
//!   and `|S_v|` one;
//! - on a B-spline patch, the derivative is itself a spline whose control
//!   points are the differences of the patch's, scaled by their knot spans,
//!   and over the box it is a convex combination of the ones whose support
//!   meets the box; a rational patch `S = A / w` has
//!   `S_u = (A_u - (S - c) w_u) / w`, bounded with `|S - c|` by the control
//!   points' reach from `c` and `w` by the least weight, all positive;
//! - on an offset `S + d N`, `|S_u + d N_u| <= |S_u| + |d| |N_u|`, with the
//!   normal's derivative a closed form on the elementary surfaces and on any
//!   other `|N_u| <= |n_u| / |n|` for `n = S_u x S_v`, its derivative bounded
//!   from the second derivatives and its length from below by its length
//!   at the box's middle less what the derivative can take off across it;
//! - on a profile or swept curve, closed forms on lines, conics and
//!   helices, a B-spline's derivative nets as on a patch, and on an offset
//!   curve its basis's speed plus the distance times its normal's turning,
//!   bounded as an offset surface's is; on a surface curve, the surface's
//!   tangent bounds over its chart curve's box times the chart curve's
//!   speed, bounded as a curve's is, with no bound on its acceleration.
//!
//! Elsewhere (the second derivatives of a sweep of a surface curve, an
//! offset of an offset surface, an offset surface whose normal cannot be
//! held off zero over the box, a weight that is not positive) there is no
//! bound, and `None` is answered.

use ogeom_core::Tolerances;
use ogeom_geom::{Curve, Curve3d as _, CurveOnSurface, PlanarCurve, Surface as _, SurfaceGeometry};
use ogeom_math::{KnotVector, Point, Point2, Vector};

/// Bounds on a surface's tangent lengths over a box, and whether its two
/// tangents may stand off a right angle there.
#[derive(Clone, Copy, Debug)]
struct Tangents {
    u: f64,
    v: f64,
    skewed: bool,
}

/// Bounds on a surface's second derivatives' lengths over a box.
#[derive(Clone, Copy, Debug)]
struct Second {
    uu: f64,
    uv: f64,
    vv: f64,
}

/// A chart box: its `u` and its `v` interval.
type ChartBox = ((f64, f64), (f64, f64));

/// The scales a chart span is read in space through over the box from
/// `lo` to `hi`: bounds on the surface's tangent lengths there, times
/// `factor`, and times `sqrt(2)` where the tangents may stand off a right
/// angle. Between two points of the box the surface moves at most
/// `|S_u| du + |S_v| dv`, at most `sqrt(2)` times the distance read in
/// these scales, and exactly that distance where the tangents are at right
/// angles. `None` where the surface has no bound there.
pub(crate) fn tangent_scales(
    surface: &SurfaceGeometry,
    (lo, hi): (Point2, Point2),
    factor: f64,
    tol: Tolerances,
) -> Option<[f64; 2]> {
    let chart = ((lo.x, hi.x), (lo.y, hi.y));
    if !(chart.0.0 <= chart.0.1 && chart.1.0 <= chart.1.1) {
        return None;
    }
    let t = tangent_bounds(surface, chart, tol)?;
    // A little over, for the rounding of the bounds themselves.
    let k = factor.abs()
        * if t.skewed {
            core::f64::consts::SQRT_2
        } else {
            1.0
        }
        * (1.0 + 1e-12);
    let scales = [t.u * k, t.v * k];
    scales.iter().all(|s| s.is_finite()).then_some(scales)
}

/// The interval `(a, b)` of a surface direction as its evaluation reads
/// it: unchanged where the direction repeats (every closed form here
/// repeats with it), the whole domain where it closes without repeating
/// and the interval leaves the domain, and otherwise clamped into the
/// domain, as evaluation clamps a parameter within its slack and refuses
/// one past it.
fn as_read((a, b): (f64, f64), (lo, hi): (f64, f64), periodic: bool, closed: bool) -> (f64, f64) {
    if periodic {
        (a, b)
    } else if closed && (a < lo || b > hi) {
        (lo, hi)
    } else {
        (a.clamp(lo, hi), b.clamp(lo, hi))
    }
}

/// The chart box as `surface`'s evaluation reads it, direction by
/// direction.
fn read_box(surface: &SurfaceGeometry, (u, v): ChartBox, tol: Tolerances) -> ChartBox {
    let (du, dv) = surface.domain();
    (
        as_read(u, du, surface.is_periodic_u(), surface.is_closed_u(tol)),
        as_read(v, dv, surface.is_periodic_v(), surface.is_closed_v(tol)),
    )
}

/// The largest and least `cos` over `(a, b)`: at an end, or at a multiple
/// of a turn (largest) or an odd multiple of half a turn (least) inside.
fn cos_range((a, b): (f64, f64)) -> (f64, f64) {
    use core::f64::consts::{PI, TAU};
    let holds = |at: f64| ((a - at) / TAU).ceil().mul_add(TAU, at) <= b;
    let (ca, cb) = (a.cos(), b.cos());
    let high = if holds(0.0) { 1.0 } else { ca.max(cb) };
    let low = if holds(PI) { -1.0 } else { ca.min(cb) };
    (low, high)
}

/// The largest `|cos|` over `(a, b)`.
fn cos_reach(interval: (f64, f64)) -> f64 {
    let (low, high) = cos_range(interval);
    low.abs().max(high.abs())
}

/// The largest `|sin|` over `(a, b)`.
fn sin_reach((a, b): (f64, f64)) -> f64 {
    let half = core::f64::consts::FRAC_PI_2;
    cos_reach((a - half, b - half))
}

fn tangent_bounds(surface: &SurfaceGeometry, chart: ChartBox, tol: Tolerances) -> Option<Tangents> {
    let (u, v) = read_box(surface, chart, tol);
    let upright = |u: f64, v: f64| Tangents {
        u,
        v,
        skewed: false,
    };
    match surface {
        SurfaceGeometry::Plane(p) => {
            let f = p.plane().frame();
            Some(upright(
                f.x().vector().magnitude(),
                f.y().vector().magnitude(),
            ))
        }
        SurfaceGeometry::Cylinder(c) => Some(upright(c.cylinder().radius().abs(), 1.0)),
        SurfaceGeometry::Cone(c) => {
            let cone = c.cone();
            let slope = cone.half_angle().tan();
            let r = cone.radius_at(v.0).abs().max(cone.radius_at(v.1).abs());
            Some(upright(r, slope.hypot(1.0)))
        }
        SurfaceGeometry::Sphere(s) => {
            let r = s.sphere().radius().abs();
            Some(upright(r * cos_reach(v), r))
        }
        SurfaceGeometry::Torus(t) => {
            let torus = t.torus();
            let (major, minor) = (torus.major_radius(), torus.minor_radius());
            let (low, high) = cos_range(v);
            let ring = minor
                .mul_add(low, major)
                .abs()
                .max(minor.mul_add(high, major).abs());
            Some(upright(ring, minor.abs()))
        }
        SurfaceGeometry::BSpline(s) => {
            let (mut su, mut sv) = (0.0_f64, 0.0_f64);
            for net in SurfaceNet::pieces(s, (u, v))? {
                let (pu, pv) = net.first()?;
                (su, sv) = (su.max(pu), sv.max(pv));
            }
            Some(Tangents {
                u: su,
                v: sv,
                skewed: true,
            })
        }
        SurfaceGeometry::Revolution(r) => {
            let profile = r.curve();
            Some(Tangents {
                u: axis_reach(profile, v, r.axis(), tol)?,
                v: curve_bounds(profile, v, tol)?.speed,
                skewed: true,
            })
        }
        SurfaceGeometry::Extrusion(e) => Some(Tangents {
            u: curve_bounds(e.curve(), u, tol)?.speed,
            v: e.direction().vector().magnitude(),
            skewed: true,
        }),
        SurfaceGeometry::Trimmed(t) => tangent_bounds(t.basis(), (u, v), tol),
        SurfaceGeometry::Offset(o) => offset_tangents(o.basis(), o.distance(), (u, v), tol),
    }
}

/// The tangent bounds of the offset by `d` of `basis` over a box.
fn offset_tangents(
    basis: &SurfaceGeometry,
    d: f64,
    chart: ChartBox,
    tol: Tolerances,
) -> Option<Tangents> {
    let t = tangent_bounds(basis, chart, tol)?;
    let (u, v) = read_box(basis, chart, tol);
    let d = d.abs();
    // The unit normal's derivatives on the elementary surfaces: a drum's
    // turns with `u` at unit rate and not at all along its rulings, as a
    // cone's does at `cos` of its half-angle; a sphere's is `S_u / r` and
    // `S_v / r`; a torus's turns at `cos v` round the axis and at unit
    // rate round the tube.
    let (nu, nv, skewed) = match basis {
        SurfaceGeometry::Plane(_) => (0.0, 0.0, false),
        SurfaceGeometry::Cylinder(_) | SurfaceGeometry::Cone(_) => (1.0, 0.0, false),
        SurfaceGeometry::Sphere(s) => {
            let r = s.sphere().radius().abs();
            (t.u / r, t.v / r, false)
        }
        SurfaceGeometry::Torus(_) => (cos_reach(v), 1.0, false),
        SurfaceGeometry::Trimmed(inner) => {
            return offset_tangents(inner.basis(), d, (u, v), tol);
        }
        _ => {
            let (nu, nv) = normal_turning(basis, (u, v), t, tol)?;
            (nu, nv, true)
        }
    };
    let bound = Tangents {
        u: d.mul_add(nu, t.u),
        v: d.mul_add(nv, t.v),
        skewed: skewed || t.skewed,
    };
    (bound.u.is_finite() && bound.v.is_finite()).then_some(bound)
}

/// Bounds on `|N_u|` and `|N_v|` of a surface's unit normal over a box,
/// from `n = S_u x S_v`: `N_u` is `n_u`'s part across `N` over `|n|`, so
/// `|N_u| <= |n_u| / |n|`, with
/// `|n_u| <= |S_uu| |S_v| + |S_u| |S_uv|` and
/// `|n_v| <= |S_uv| |S_v| + |S_u| |S_vv|`. `|n|` is bounded from below by
/// its length at the box's middle less `|n_u| du + |n_v| dv` across the
/// half-box. `None` where that leaves nothing.
fn normal_turning(
    surface: &SurfaceGeometry,
    (u, v): ChartBox,
    t: Tangents,
    tol: Tolerances,
) -> Option<(f64, f64)> {
    let s = second_bounds(surface, (u, v), tol)?;
    let nu = s.uu.mul_add(t.v, t.u * s.uv);
    let nv = s.uv.mul_add(t.v, t.u * s.vv);
    let (mu, mv) = (f64::midpoint(u.0, u.1), f64::midpoint(v.0, v.1));
    let (du, dv) = surface.d1_at(mu, mv, tol).ok()?;
    let middle = du.cross(dv).magnitude();
    let least = middle * (1.0 - 1e-9) - nu.mul_add(0.5 * (u.1 - u.0), nv * 0.5 * (v.1 - v.0));
    if !(least > 0.0 && least.is_finite()) {
        return None;
    }
    Some((nu / least, nv / least))
}

/// Bounds on a surface's second derivatives over a box, as read.
fn second_bounds(surface: &SurfaceGeometry, chart: ChartBox, tol: Tolerances) -> Option<Second> {
    let (u, v) = read_box(surface, chart, tol);
    match surface {
        SurfaceGeometry::Plane(_) => Some(Second {
            uu: 0.0,
            uv: 0.0,
            vv: 0.0,
        }),
        SurfaceGeometry::Cylinder(c) => Some(Second {
            uu: c.cylinder().radius().abs(),
            uv: 0.0,
            vv: 0.0,
        }),
        SurfaceGeometry::Cone(c) => {
            let cone = c.cone();
            Some(Second {
                uu: cone.radius_at(v.0).abs().max(cone.radius_at(v.1).abs()),
                uv: cone.half_angle().tan().abs(),
                vv: 0.0,
            })
        }
        SurfaceGeometry::Sphere(s) => {
            let r = s.sphere().radius().abs();
            Some(Second {
                uu: r * cos_reach(v),
                uv: r * sin_reach(v),
                vv: r,
            })
        }
        SurfaceGeometry::Torus(t) => {
            let torus = t.torus();
            let (major, minor) = (torus.major_radius(), torus.minor_radius());
            let (low, high) = cos_range(v);
            Some(Second {
                uu: minor
                    .mul_add(low, major)
                    .abs()
                    .max(minor.mul_add(high, major).abs()),
                uv: minor.abs() * sin_reach(v),
                vv: minor.abs(),
            })
        }
        SurfaceGeometry::BSpline(s) => {
            let mut most = Second {
                uu: 0.0,
                uv: 0.0,
                vv: 0.0,
            };
            for net in SurfaceNet::pieces(s, (u, v))? {
                let piece = net.second()?;
                most = Second {
                    uu: most.uu.max(piece.uu),
                    uv: most.uv.max(piece.uv),
                    vv: most.vv.max(piece.vv),
                };
            }
            Some(most)
        }
        SurfaceGeometry::Revolution(r) => {
            let profile = r.curve();
            let c = curve_bounds(profile, v, tol)?;
            Some(Second {
                uu: axis_reach(profile, v, r.axis(), tol)?,
                uv: c.speed,
                vv: c.accel?,
            })
        }
        SurfaceGeometry::Extrusion(e) => Some(Second {
            uu: curve_bounds(e.curve(), u, tol)?.accel?,
            uv: 0.0,
            vv: 0.0,
        }),
        SurfaceGeometry::Trimmed(t) => second_bounds(t.basis(), (u, v), tol),
        SurfaceGeometry::Offset(_) => None,
    }
}

/// The farthest `profile` stands from `axis` over `range`: distance from a
/// line is convex, so no farther than at a corner of its hull's box.
fn axis_reach(
    profile: &Curve,
    range: (f64, f64),
    axis: ogeom_math::Axis,
    tol: Tolerances,
) -> Option<f64> {
    let hull = super::curve_hull(profile, range, tol)?;
    let d = axis.direction.vector();
    hull.iter()
        .map(|p| {
            let r = *p - axis.location;
            (r - d * r.dot(d)).magnitude()
        })
        .try_fold(0.0_f64, |m, r| r.is_finite().then(|| m.max(r)))
}

/// Bounds on a curve's speed and, where found, its acceleration.
#[derive(Clone, Copy)]
struct CurveBounds {
    speed: f64,
    accel: Option<f64>,
}

/// Bounds on `|c'|` and `|c''|` over `range`, as the curve evaluates
/// there.
fn curve_bounds(curve: &Curve, range: (f64, f64), tol: Tolerances) -> Option<CurveBounds> {
    let (a, b) = if range.0 <= range.1 {
        range
    } else {
        (range.1, range.0)
    };
    let ends = |order: usize| -> Option<f64> {
        let at = |t: f64| -> Option<f64> {
            let d = curve.derivatives_at(t, order, tol).ok()?;
            Some(d.get(order)?.magnitude())
        };
        Some(at(a)?.max(at(b)?))
    };
    match curve {
        Curve::Line(_) => Some(CurveBounds {
            speed: ends(1)?,
            accel: Some(0.0),
        }),
        Curve::Circle(c) => {
            let r = c.circle().radius().abs();
            Some(CurveBounds {
                speed: r,
                accel: Some(r),
            })
        }
        Curve::Ellipse(c) => {
            let e = c.ellipse();
            let r = e.major_radius().abs().max(e.minor_radius().abs());
            Some(CurveBounds {
                speed: r,
                accel: Some(r),
            })
        }
        // `|c'|^2 = a^2 sinh^2 t + b^2 cosh^2 t` and
        // `|c''|^2 = a^2 cosh^2 t + b^2 sinh^2 t` grow with `|t|`, so both
        // lead at an end; a parabola's `c'` is linear and its `c''`
        // constant.
        Curve::Hyperbola(_) | Curve::Parabola(_) => Some(CurveBounds {
            speed: ends(1)?,
            accel: Some(ends(2)?),
        }),
        Curve::BSpline(s) => {
            let poles = s.control_points();
            let windows = if s.is_periodic() {
                super::periodic_windows((a, b), s.knots().domain(), tol)?
            } else {
                vec![(a, b)]
            };
            let mut most: Option<CurveBounds> = None;
            for window in windows {
                let net = CurveNet::over(
                    s.knots(),
                    poles.len(),
                    |i| (poles[i].point(), poles[i].weight),
                    window,
                    tol,
                )?
                .bounds()?;
                most = Some(match most {
                    None => net,
                    Some(m) => CurveBounds {
                        speed: m.speed.max(net.speed),
                        accel: m.accel.zip(net.accel).map(|(x, y)| x.max(y)),
                    },
                });
            }
            most
        }
        Curve::Trimmed(t) => {
            let range = super::trim_range((a, b), t.domain(), t.is_reversed(), tol)?;
            curve_bounds(t.basis(), range, tol)
        }
        // `r(t) (cos t x + sin t y) + rise t z` with `r` linear in `t`:
        // `|c'|^2 = r'^2 + r^2 + rise^2` and `|c''| <= 2 |r'| + |r|`, `|r|`
        // largest at an end.
        Curve::Helix(h) => {
            let (d0, d1) = h.domain();
            let (s, e) = super::clamped_range((a, b), (d0, d1), tol)?;
            let (s, e) = if h.is_reversed() {
                (d0 + d1 - e, d0 + d1 - s)
            } else {
                (s, e)
            };
            let slope = h.taper() / core::f64::consts::TAU;
            let rise = h.pitch() / core::f64::consts::TAU;
            let r = slope
                .mul_add(s, h.radius())
                .abs()
                .max(slope.mul_add(e, h.radius()).abs());
            Some(CurveBounds {
                speed: slope.hypot(r).hypot(rise),
                accel: Some(2.0f64.mul_add(slope.abs(), r)),
            })
        }
        Curve::Offset(o) => offset_bounds(o, (a, b), tol),
        Curve::OnSurface(on) => surface_curve_bounds(on, (a, b), tol),
    }
}

/// Bounds on the speed of a surface curve `S(p(t))`: `c' = S_u p_u' +
/// S_v p_v'`, so `|c'| <= |S_u| |p_u'| + |S_v| |p_v'|`, at most
/// `sqrt(|S_u|^2 + |S_v|^2) |p'|` by Cauchy-Schwarz, the tangent bounds
/// read over the box of the chart curve's hull as [`surface_curve_hull`]
/// reads it. No bound on its acceleration.
fn surface_curve_bounds(
    on: &CurveOnSurface,
    range: (f64, f64),
    tol: Tolerances,
) -> Option<CurveBounds> {
    let chart = super::planar_hull(on.pcurve(), range, tol)?;
    let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
    for p in &chart {
        for i in 0..2 {
            lo[i] = lo[i].min(p[i]);
            hi[i] = hi[i].max(p[i]);
        }
    }
    if !(lo[0] <= hi[0] && lo[1] <= hi[1]) {
        return None;
    }
    let t = tangent_bounds(on.surface(), ((lo[0], hi[0]), (lo[1], hi[1])), tol)?;
    let speed = t.u.hypot(t.v) * planar_bounds(on.pcurve(), range, tol)?.speed;
    speed
        .is_finite()
        .then_some(CurveBounds { speed, accel: None })
}

/// [`curve_bounds`] for a chart curve.
fn planar_bounds(curve: &PlanarCurve, range: (f64, f64), tol: Tolerances) -> Option<CurveBounds> {
    use ogeom_geom::Curve2d as _;
    let (a, b) = if range.0 <= range.1 {
        range
    } else {
        (range.1, range.0)
    };
    let ends = |order: usize| -> Option<f64> {
        let at = |t: f64| -> Option<f64> {
            let d = curve.derivatives_at(t, order, tol).ok()?;
            Some(d.get(order)?.magnitude())
        };
        Some(at(a)?.max(at(b)?))
    };
    match curve {
        PlanarCurve::Line(_) => Some(CurveBounds {
            speed: ends(1)?,
            accel: Some(0.0),
        }),
        PlanarCurve::Circle(c) => {
            let r = c.circle().radius().abs();
            Some(CurveBounds {
                speed: r,
                accel: Some(r),
            })
        }
        PlanarCurve::Ellipse(c) => {
            let e = c.ellipse();
            let r = e.major_radius().abs().max(e.minor_radius().abs());
            Some(CurveBounds {
                speed: r,
                accel: Some(r),
            })
        }
        // As a hyperbola in space: both lead at an end.
        PlanarCurve::Hyperbola(_) => Some(CurveBounds {
            speed: ends(1)?,
            accel: Some(ends(2)?),
        }),
        // `p' = d - a sin t + b cos t` and `p'' = -a cos t - b sin t`, each
        // trigonometric part at most `sqrt(|a|^2 + |b|^2)` long.
        PlanarCurve::Trig(c) => {
            let (ca, cb) = (c.cosine(), c.sine());
            let m = ca.magnitude().hypot(cb.magnitude());
            Some(CurveBounds {
                speed: c.linear().magnitude() + m,
                accel: Some(m),
            })
        }
        PlanarCurve::BSpline(s) => {
            let poles = s.control_points();
            let net = CurveNet::over(
                s.knots(),
                poles.len(),
                |i| {
                    let q = poles[i].point();
                    (Point::new(q.x, q.y, 0.0), poles[i].weight)
                },
                (a, b),
                tol,
            )?;
            net.bounds()
        }
        PlanarCurve::Trimmed(t) => {
            let range = super::trim_range((a, b), t.domain(), t.is_reversed(), tol)?;
            planar_bounds(t.basis(), range, tol)
        }
        // `c + d N` with `N` the left normal: `|N'| <= |c''| / |c'|`, `|c'|`
        // held off zero as [`offset_bounds`] holds it.
        PlanarCurve::Offset(o) => {
            let inner = planar_bounds(o.basis(), (a, b), tol)?;
            let accel = inner.accel?;
            let middle = o.basis().d1_at(f64::midpoint(a, b), tol).ok()?.magnitude();
            let least = middle * (1.0 - 1e-9) - accel * 0.5 * (b - a);
            if !(least > 0.0 && least.is_finite()) {
                return None;
            }
            let speed = o.distance().abs().mul_add(accel / least, inner.speed);
            speed
                .is_finite()
                .then_some(CurveBounds { speed, accel: None })
        }
    }
}

/// Bounds on the speed of an offset curve `c + d N`, `N` the unit vector
/// of `m = c' x V`: `|N'| <= |m'| / |m|` with `|m'| = |c'' x V| <= |c''|`,
/// and `|m|` bounded from below by its length at the range's middle less
/// `|c''|` times the half-range. No bound on its acceleration.
fn offset_bounds(
    offset: &ogeom_geom::OffsetCurve,
    (a, b): (f64, f64),
    tol: Tolerances,
) -> Option<CurveBounds> {
    let basis = offset.basis();
    let inner = curve_bounds(basis, (a, b), tol)?;
    let accel = inner.accel?;
    let tangent = basis.d1_at(f64::midpoint(a, b), tol).ok()?;
    let middle = tangent.cross(offset.reference().vector()).magnitude();
    let least = middle * (1.0 - 1e-9) - accel * 0.5 * (b - a);
    if !(least > 0.0 && least.is_finite()) {
        return None;
    }
    let speed = offset.distance().abs().mul_add(accel / least, inner.speed);
    speed
        .is_finite()
        .then_some(CurveBounds { speed, accel: None })
}

/// Points whose hull holds a surface curve over `(a, b)`.
///
/// Its chart curve lies in the hull of its chart points `h`; about the
/// middle `c` of their box the surface is `S(c) + J (p - c)` within
/// `(|S_uu| du^2 + 2 |S_uv| du dv + |S_vv| dv^2) / 2` (Taylor with the
/// remainder bounded along the segment from `c`), `du` and `dv` the
/// half-box. The first part of every chart point lies in the hull of the
/// images of the `h`, so the curve lies in that hull grown by the
/// remainder: the corners of the grown box are given.
pub(super) fn surface_curve_hull(
    on: &CurveOnSurface,
    range: (f64, f64),
    tol: Tolerances,
) -> Option<Vec<Point>> {
    let surface = on.surface();
    let chart = super::planar_hull(on.pcurve(), range, tol)?;
    let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
    for p in &chart {
        for i in 0..2 {
            lo[i] = lo[i].min(p[i]);
            hi[i] = hi[i].max(p[i]);
        }
    }
    let raw = ((lo[0], hi[0]), (lo[1], hi[1]));
    let (u, v) = read_box(surface, raw, tol);
    // Where evaluation clamps, the chart points are read at the box's
    // clamped corners, and the linear part is taken over those.
    let corners;
    let chart: &[[f64; 2]] = if (u, v) == raw {
        &chart
    } else {
        corners = [[u.0, v.0], [u.1, v.0], [u.0, v.1], [u.1, v.1]];
        &corners
    };
    let s = second_bounds(surface, (u, v), tol)?;
    let (mu, mv) = (f64::midpoint(u.0, u.1), f64::midpoint(v.0, v.1));
    let (hu, hv) = (0.5 * (u.1 - u.0), 0.5 * (v.1 - v.0));
    let remainder = 0.5 * (s.uu * hu * hu + 2.0 * s.uv * hu * hv + s.vv * hv * hv);
    let centre = surface.point_at(mu, mv, tol).ok()?;
    let (su, sv) = surface.d1_at(mu, mv, tol).ok()?;
    let (mut low, mut high) = (centre, centre);
    for p in chart {
        let q = centre + su * (p[0] - mu) + sv * (p[1] - mv);
        low = Point::new(low.x.min(q.x), low.y.min(q.y), low.z.min(q.z));
        high = Point::new(high.x.max(q.x), high.y.max(q.y), high.z.max(q.z));
    }
    let reach = centre.to_vector().magnitude() + (high - low).magnitude();
    let grow = remainder + 64.0 * f64::EPSILON * reach;
    if !grow.is_finite() {
        return None;
    }
    let (low, high) = (
        low - Vector::new(grow, grow, grow),
        high + Vector::new(grow, grow, grow),
    );
    Some(
        (0..8)
            .map(|k| {
                Point::new(
                    if k & 1 == 0 { low.x } else { high.x },
                    if k & 2 == 0 { low.y } else { high.y },
                    if k & 4 == 0 { low.z } else { high.z },
                )
            })
            .collect(),
    )
}

/// The control points of a B-spline whose support meets an interval, with
/// the knots they need: indices `from..=to` of the whole spline's.
fn window(
    knots: &[f64],
    degree: usize,
    count: usize,
    (a, b): (f64, f64),
) -> Option<(usize, usize)> {
    // Point `i` reaches over [t_i, t_{i+p+1}].
    let from = (0..count).find(|&i| knots[i + degree + 1] >= a)?;
    let to = (0..count).rev().find(|&i| knots[i] <= b)?;
    (from <= to).then_some((from, to))
}

/// A spline's control values over a window, homogeneous: `w (P - c)` and
/// `w`, with the window's knots and degree, differentiated as often as
/// asked.
#[derive(Clone)]
struct Net1 {
    degree: usize,
    knots: Vec<f64>,
    values: Vec<[f64; 4]>,
}

impl Net1 {
    /// The derivative's net: `p (Q_{i+1} - Q_i) / (t_{i+p+1} - t_{i+1})`
    /// over the knots less their first and last; a term over a span of no
    /// length is zero, its basis function vanishing everywhere.
    fn derivative(&self) -> Self {
        let p = self.degree;
        if p == 0 || self.values.len() < 2 {
            return Self {
                degree: 0,
                knots: Vec::new(),
                values: Vec::new(),
            };
        }
        #[allow(clippy::cast_precision_loss, reason = "a small degree")]
        let scale = p as f64;
        let values = (0..self.values.len() - 1)
            .map(|i| {
                let span = self.knots[i + p + 1] - self.knots[i + 1];
                if span > 0.0 {
                    core::array::from_fn(|c| {
                        scale * (self.values[i + 1][c] - self.values[i][c]) / span
                    })
                } else {
                    [0.0; 4]
                }
            })
            .collect();
        Self {
            degree: p - 1,
            knots: self.knots[1..self.knots.len() - 1].to_vec(),
            values,
        }
    }

    /// The largest `|w (P - c)|` and `|w|` over the net.
    fn reach(&self) -> (f64, f64) {
        self.values.iter().fold((0.0_f64, 0.0_f64), |(m, w), q| {
            (
                m.max((q[0] * q[0] + q[1] * q[1] + q[2] * q[2]).sqrt()),
                w.max(q[3].abs()),
            )
        })
    }
}

/// A curve's B-spline net over the window a range needs, about its first
/// control point there.
struct CurveNet {
    net: Net1,
    /// The farthest control point from the centre, and the least weight.
    reach: f64,
    least: f64,
    rational: bool,
}

impl CurveNet {
    fn over(
        knots: &KnotVector,
        count: usize,
        pole: impl Fn(usize) -> (Point, f64),
        range: (f64, f64),
        tol: Tolerances,
    ) -> Option<Self> {
        let p = knots.degree();
        let t = knots.knots();
        if count + p + 1 != t.len() {
            return None;
        }
        let range = super::clamped_range(range, knots.domain(), tol)?;
        let (from, to) = window(t, p, count, range)?;
        let centre = pole(from).0;
        let (mut reach, mut least, mut first) = (0.0_f64, f64::INFINITY, None);
        let mut rational = false;
        let values = (from..=to)
            .map(|i| {
                let (q, w) = pole(i);
                let r = q - centre;
                reach = reach.max(r.magnitude());
                least = least.min(w);
                rational |= first.is_some_and(|f| f != w);
                first.get_or_insert(w);
                [w * r.x, w * r.y, w * r.z, w]
            })
            .collect();
        if least.is_nan() || least <= 0.0 {
            return None;
        }
        Some(Self {
            net: Net1 {
                degree: p,
                knots: t[from..=to + p + 1].to_vec(),
                values,
            },
            reach,
            least,
            rational,
        })
    }

    /// `|C'|` from `C' = (A' - (C - c) w') / w`, and `|C''|` from
    /// `C'' = (A'' - 2 C' w' - (C - c) w'') / w`.
    fn bounds(&self) -> Option<CurveBounds> {
        let d1 = self.net.derivative();
        let d2 = d1.derivative();
        let ((a1, w1), (a2, w2)) = (d1.reach(), d2.reach());
        if !self.rational {
            let w = self.least;
            return Some(CurveBounds {
                speed: a1 / w,
                accel: Some(a2 / w),
            });
        }
        let speed = self.reach.mul_add(w1, a1) / self.least;
        let accel = (2.0 * speed).mul_add(w1, self.reach.mul_add(w2, a2)) / self.least;
        Some(CurveBounds {
            speed,
            accel: Some(accel),
        })
    }
}

/// A patch's net over the window of a box, about its first control point
/// there, rows along `u`.
struct SurfaceNet {
    p: usize,
    q: usize,
    ku: Vec<f64>,
    kv: Vec<f64>,
    rows: usize,
    columns: usize,
    values: Vec<[f64; 4]>,
    reach: f64,
    least: f64,
    rational: bool,
    /// What rounding may have moved the net's values by, absolutely.
    noise: f64,
}

/// The most Bezier pieces a box is cut into; a box covering more pairs of
/// knot spans reads the patch's net over its whole window.
const MOST_PIECES: usize = 256;

impl SurfaceNet {
    /// The patch restricted to the box: its Bezier net over each pair of
    /// knot spans the box covers, from the blossoms of the patch's
    /// homogeneous control points, so that the nets' derivatives close on
    /// the patch's as the box shrinks. A box of no width in a direction is
    /// widened by a millionth of the domain there, both sides of a knot it
    /// stands on read. The window's own net ([`SurfaceNet::over`]) where
    /// the box covers more than [`MOST_PIECES`] pairs of spans.
    fn pieces(s: &ogeom_geom::BSplineSurface, (u, v): ChartBox) -> Option<Vec<Self>> {
        let (uk, vk) = (s.u_knots(), s.v_knots());
        let (p, q) = (uk.degree(), vk.degree());
        let grid = s.grid();
        let (nu, nv) = (grid.u_count(), grid.v_count());
        let (tu, tv) = (uk.knots(), vk.knots());
        if nu + p + 1 != tu.len() || nv + q + 1 != tv.len() {
            return None;
        }
        let widened = |(a, b): (f64, f64), (lo, hi): (f64, f64)| {
            let reach = 1e-6 * (hi - lo);
            if b - a < reach {
                ((a - reach).max(lo), (b + reach).min(hi))
            } else {
                (a, b)
            }
        };
        // An end piece narrower than the widening, as where the box ends a
        // rounding past a knot, is widened away from its knot: the net over
        // a sliver reads its derivatives from differences over it. It stays
        // in its own knot span, whose polynomial is the one read.
        let breaks = |(a, b): (f64, f64), t: &[f64], (lo, hi): (f64, f64)| -> Vec<(f64, f64)> {
            let reach = 1e-6 * (hi - lo);
            let mut at = vec![a];
            at.extend(super::knots_within(t, (a, b)));
            at.push(b);
            let mut pieces: Vec<(f64, f64)> = at
                .windows(2)
                .map(|w| (w[0], w[1]))
                .filter(|(x, y)| y > x)
                .collect();
            if pieces.len() > 1 {
                if let Some(first) = pieces.first_mut().filter(|(x, y)| y - x < reach) {
                    let below = t.iter().copied().filter(|k| *k <= a).fold(lo, f64::max);
                    first.0 = (first.1 - reach).max(below);
                }
                if let Some(last) = pieces.last_mut().filter(|(x, y)| y - x < reach) {
                    let above = t.iter().copied().filter(|k| *k >= b).fold(hi, f64::min);
                    last.1 = (last.0 + reach).min(above);
                }
            }
            pieces
        };
        let (u, v) = (widened(u, uk.domain()), widened(v, vk.domain()));
        let (us, vs) = (breaks(u, tu, uk.domain()), breaks(v, tv, vk.domain()));
        if us.is_empty() || vs.is_empty() || us.len() * vs.len() > MOST_PIECES {
            return Some(vec![Self::over(s, (u, v))?]);
        }
        let pole = |i: usize, j: usize| -> Option<([f64; 3], f64)> {
            let w = grid.get(i, j)?;
            Some(([w.scaled.x, w.scaled.y, w.scaled.z], w.weight))
        };
        // A blossom over span `k` reads only the control points `k - p`
        // to `k`: the columns the box's `v` spans read.
        let mut columns = (usize::MAX, 0);
        for &(sv, ev) in &vs {
            let span_v = vk.span_unchecked(f64::midpoint(sv, ev));
            if span_v < q || span_v >= nv {
                return None;
            }
            columns = (columns.0.min(span_v - q), columns.1.max(span_v));
        }
        let mut out = Vec::with_capacity(us.len() * vs.len());
        for &(su, eu) in &us {
            let span_u = uk.span_unchecked(f64::midpoint(su, eu));
            if span_u < p || span_u >= nu {
                return None;
            }
            // Each column's Bezier points along `u` over the span, from
            // `columns.0` on.
            let mut along: Vec<Vec<([f64; 3], f64)>> =
                vec![Vec::with_capacity(columns.1 + 1 - columns.0); p + 1];
            for j in columns.0..=columns.1 {
                let column: Vec<([f64; 3], f64)> = (span_u - p..=span_u)
                    .map(|i| pole(i, j))
                    .collect::<Option<_>>()?;
                for (k, row) in along.iter_mut().enumerate() {
                    row.push(super::blossom(
                        tu,
                        &|i: usize| column[i + p - span_u],
                        p,
                        span_u,
                        su,
                        eu,
                        k,
                    ));
                }
            }
            for &(sv, ev) in &vs {
                let span_v = vk.span_unchecked(f64::midpoint(sv, ev));
                let mut net = Vec::with_capacity((p + 1) * (q + 1));
                for row in &along {
                    for k in 0..=q {
                        net.push(super::blossom(
                            tv,
                            &|j: usize| row[j - columns.0],
                            q,
                            span_v,
                            sv,
                            ev,
                            k,
                        ));
                    }
                }
                let ku = [vec![su; p + 1], vec![eu; p + 1]].concat();
                let kv = [vec![sv; q + 1], vec![ev; q + 1]].concat();
                out.push(Self::of(p, q, ku, kv, p + 1, q + 1, &net)?);
            }
        }
        Some(out)
    }

    /// A net from its homogeneous values, rows along `u`, about its first
    /// point; `None` where a weight is not positive.
    #[allow(clippy::too_many_arguments, reason = "the net's own parts")]
    fn of(
        p: usize,
        q: usize,
        ku: Vec<f64>,
        kv: Vec<f64>,
        rows: usize,
        columns: usize,
        net: &[([f64; 3], f64)],
    ) -> Option<Self> {
        let (first, w0) = *net.first()?;
        if w0.is_nan() || w0 <= 0.0 {
            return None;
        }
        let centre = [first[0] / w0, first[1] / w0, first[2] / w0];
        let (mut reach, mut least, mut rational, mut size) =
            (0.0_f64, f64::INFINITY, false, 0.0_f64);
        let mut values = Vec::with_capacity(net.len());
        for &(a, w) in net {
            if w.is_nan() || w <= 0.0 {
                return None;
            }
            let r = [
                a[0] / w - centre[0],
                a[1] / w - centre[1],
                a[2] / w - centre[2],
            ];
            reach = reach.max((r[0] * r[0] + r[1] * r[1] + r[2] * r[2]).sqrt());
            least = least.min(w);
            rational |= w != w0;
            size = size.max(a.iter().fold(w.abs(), |m, x| m.max(x.abs())));
            values.push([w * r[0], w * r[1], w * r[2], w]);
        }
        size = size.max(centre.iter().fold(0.0, |m: f64, x| m.max(x.abs())) * least.max(1.0));
        Some(Self {
            p,
            q,
            ku,
            kv,
            rows,
            columns,
            values,
            reach,
            least,
            rational,
            noise: 64.0
                * f64::EPSILON
                * size
                * f64::from(u32::try_from(p + q + 1).unwrap_or(u32::MAX)),
        })
    }

    fn over(s: &ogeom_geom::BSplineSurface, (u, v): ChartBox) -> Option<Self> {
        let (uk, vk) = (s.u_knots(), s.v_knots());
        let (p, q) = (uk.degree(), vk.degree());
        let grid = s.grid();
        let (nu, nv) = (grid.u_count(), grid.v_count());
        let (tu, tv) = (uk.knots(), vk.knots());
        if nu + p + 1 != tu.len() || nv + q + 1 != tv.len() {
            return None;
        }
        let (i0, i1) = window(tu, p, nu, u)?;
        let (j0, j1) = window(tv, q, nv, v)?;
        let centre = grid.get(i0, j0)?.point();
        let (mut reach, mut least, mut first) = (0.0_f64, f64::INFINITY, None);
        let mut rational = false;
        let mut values = Vec::with_capacity((i1 - i0 + 1) * (j1 - j0 + 1));
        for i in i0..=i1 {
            for j in j0..=j1 {
                let w = grid.get(i, j)?;
                let (point, weight) = (w.point(), w.weight);
                let r = point - centre;
                reach = reach.max(r.magnitude());
                least = least.min(weight);
                rational |= first.is_some_and(|f| f != weight);
                first.get_or_insert(weight);
                values.push([weight * r.x, weight * r.y, weight * r.z, weight]);
            }
        }
        if least.is_nan() || least <= 0.0 {
            return None;
        }
        Some(Self {
            p,
            q,
            ku: tu[i0..=i1 + p + 1].to_vec(),
            kv: tv[j0..=j1 + q + 1].to_vec(),
            rows: i1 - i0 + 1,
            columns: j1 - j0 + 1,
            values,
            reach,
            least,
            rational,
            noise: 0.0,
        })
    }

    /// The row `i`'s or the column `j`'s values as a curve net.
    fn line(&self, along_u: bool, k: usize) -> Net1 {
        if along_u {
            Net1 {
                degree: self.p,
                knots: self.ku.clone(),
                values: (0..self.rows)
                    .map(|i| self.values[i * self.columns + k])
                    .collect(),
            }
        } else {
            Net1 {
                degree: self.q,
                knots: self.kv.clone(),
                values: self.values[k * self.columns..(k + 1) * self.columns].to_vec(),
            }
        }
    }

    /// The patch differentiated `du` times along `u` and `dv` along `v`:
    /// the largest `|A|` and `|w|` of that derivative's net. Each
    /// derivative's net is the tensor of the one-way nets, so every
    /// column is differentiated along `u`, then every row of that along
    /// `v`.
    fn derivative_reach(&self, du: usize, dv: usize) -> (f64, f64) {
        // Along u, column by column.
        let columns: Vec<Net1> = (0..self.columns)
            .map(|j| {
                let mut net = self.line(true, j);
                for _ in 0..du {
                    net = net.derivative();
                }
                net
            })
            .collect();
        let rows = columns.first().map_or(0, |n| n.values.len());
        let mut reach = (0.0_f64, 0.0_f64);
        for i in 0..rows {
            let mut row = Net1 {
                degree: self.q,
                knots: self.kv.clone(),
                values: columns.iter().map(|c| c.values[i]).collect(),
            };
            for _ in 0..dv {
                row = row.derivative();
            }
            let (a, w) = row.reach();
            reach = (reach.0.max(a), reach.1.max(w));
        }
        // Each differentiation divides the net's differences by a span of
        // the knots: rounding in the values grows by twice the degree over
        // the narrowest span.
        let narrowest = |k: &[f64]| {
            k.windows(2)
                .map(|w| w[1] - w[0])
                .filter(|d| *d > 0.0)
                .fold(f64::INFINITY, f64::min)
        };
        #[allow(clippy::cast_precision_loss, reason = "small degrees")]
        let growth = (2.0 * self.p as f64 / narrowest(&self.ku))
            .powi(i32::try_from(du).unwrap_or(i32::MAX))
            * (2.0 * self.q as f64 / narrowest(&self.kv))
                .powi(i32::try_from(dv).unwrap_or(i32::MAX));
        let slack = if self.noise > 0.0 {
            self.noise * growth
        } else {
            0.0
        };
        (reach.0 + slack, reach.1 + slack)
    }

    /// Bounds on `|S_u|` and `|S_v|`, from `S_u = (A_u - (S - c) w_u) / w`.
    fn first(&self) -> Option<(f64, f64)> {
        let (au, wu) = self.derivative_reach(1, 0);
        let (av, wv) = self.derivative_reach(0, 1);
        let su = self.reach.mul_add(wu, au) / self.least;
        let sv = self.reach.mul_add(wv, av) / self.least;
        let (su, sv) = if self.rational {
            (su, sv)
        } else {
            (au / self.least, av / self.least)
        };
        (su.is_finite() && sv.is_finite()).then_some((su, sv))
    }

    /// Bounds on the second derivatives, from `A = S w` differentiated:
    /// `S_uu = (A_uu - 2 S_u w_u - (S - c) w_uu) / w`,
    /// `S_uv = (A_uv - S_u w_v - S_v w_u - (S - c) w_uv) / w` and
    /// `S_vv = (A_vv - 2 S_v w_v - (S - c) w_vv) / w`.
    fn second(&self) -> Option<Second> {
        let (su, sv) = self.first()?;
        let (_, wu) = self.derivative_reach(1, 0);
        let (_, wv) = self.derivative_reach(0, 1);
        let (auu, wuu) = self.derivative_reach(2, 0);
        let (auv, wuv) = self.derivative_reach(1, 1);
        let (avv, wvv) = self.derivative_reach(0, 2);
        let w = self.least;
        let r = self.reach;
        let bound = if self.rational {
            Second {
                uu: (2.0 * su).mul_add(wu, r.mul_add(wuu, auu)) / w,
                uv: su.mul_add(wv, sv.mul_add(wu, r.mul_add(wuv, auv))) / w,
                vv: (2.0 * sv).mul_add(wv, r.mul_add(wvv, avv)) / w,
            }
        } else {
            Second {
                uu: auu / w,
                uv: auv / w,
                vv: avv / w,
            }
        };
        (bound.uu.is_finite() && bound.uv.is_finite() && bound.vv.is_finite()).then_some(bound)
    }
}
