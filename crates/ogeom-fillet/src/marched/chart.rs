//! Host charts: ruled hosts run on, windows, periods and closed-form inversion.

use super::*;

/// `host` run on along its rulings by `pad` past each end where it is a
/// cylinder or a cone over a height range, a cone short of its apex. Any
/// other host is its whole self.
pub(crate) fn ruled_on(host: &SurfaceGeometry, pad: f64) -> OgeomResult<SurfaceGeometry> {
    use ogeom_geom::Surface as _;
    Ok(match host {
        SurfaceGeometry::Cylinder(c) => {
            let (lo, hi) = c.domain().1;
            ogeom_geom::CylinderSurface::new(c.cylinder(), (lo - pad, hi + pad))?.into()
        }
        SurfaceGeometry::Cone(c) => {
            let (lo, hi) = c.domain().1;
            let apex = c.apex_height();
            let (lo, hi) = if apex < lo {
                ((lo - pad).max(f64::midpoint(apex, lo)), hi + pad)
            } else if apex > hi {
                (lo - pad, (hi + pad).min(f64::midpoint(apex, hi)))
            } else {
                (lo, hi)
            };
            ogeom_geom::ConeSurface::new(c.cone(), (lo, hi))?.into()
        }
        other => other.clone(),
    })
}

/// The host surface cut down to the window the leg actually spans, padded a
/// little, so the leg's bound stays near the seat.
pub(super) fn windowed(
    host: &SurfaceGeometry,
    apex_chart: &[Point2],
    rail_chart: &[Point2],
    tol: Tolerances,
) -> OgeomResult<SurfaceGeometry> {
    let mut u = (f64::INFINITY, f64::NEG_INFINITY);
    let mut v = (f64::INFINITY, f64::NEG_INFINITY);
    for p in apex_chart.iter().chain(rail_chart) {
        u = (u.0.min(p.x), u.1.max(p.x));
        v = (v.0.min(p.y), v.1.max(p.y));
    }
    let pad = |(lo, hi): (f64, f64)| {
        let span = (hi - lo).max(tol.confusion() * 1e3);
        (span.mul_add(-0.25, lo), span.mul_add(0.25, hi))
    };
    Ok(match host {
        SurfaceGeometry::Cylinder(c) => {
            let (lo, hi) = pad(v);
            ogeom_geom::CylinderSurface::new(c.cylinder(), (lo, hi))?.into()
        }
        SurfaceGeometry::Cone(c) => {
            let (lo, hi) = pad(v);
            ogeom_geom::ConeSurface::new(c.cone(), (lo, hi))?.into()
        }
        SurfaceGeometry::Plane(p) => {
            let (ulo, uhi) = pad(u);
            let (vlo, vhi) = pad(v);
            ogeom_geom::PlaneSurface::over(p.plane(), (ulo, uhi), (vlo, vhi))?.into()
        }
        // A sphere or a torus is its whole self: neither has a window to
        // cut, and a leg on one pairs with what its rings bound.
        other => other.clone(),
    })
}

/// The chart period in `u`, for surfaces that have one.
pub(super) fn period_of(surface: &SurfaceGeometry) -> Option<f64> {
    use ogeom_geom::Surface as _;
    match surface {
        SurfaceGeometry::Cylinder(_)
        | SurfaceGeometry::Cone(_)
        | SurfaceGeometry::Sphere(_)
        | SurfaceGeometry::Torus(_) => Some(core::f64::consts::TAU),
        // A patch that meets itself at its seam without being periodic (a
        // converted cylinder's) wraps like one: the march wraps its
        // parameter there, and the rail's image must unwrap it back.
        other if other.is_periodic_u() || other.is_closed_u(Tolerances::millimetres()) => {
            let ((ua, ub), _) = other.domain();
            Some(ub - ua)
        }
        _ => None,
    }
}

/// The chart period in `v`, for the one surface that has one.
pub(super) fn period_v_of(surface: &SurfaceGeometry) -> Option<f64> {
    use ogeom_geom::Surface as _;
    match surface {
        SurfaceGeometry::Torus(_) => Some(core::f64::consts::TAU),
        other if other.is_periodic_v() || other.is_closed_v(Tolerances::millimetres()) => {
            let (_, (va, vb)) = other.domain();
            Some(vb - va)
        }
        _ => None,
    }
}

/// Closed-form chart inversion, unwrapped against the previous sample.
pub(crate) fn chart_of(
    surface: &SurfaceGeometry,
    p: Point,
    prev: Option<Point2>,
    tol: Tolerances,
) -> OgeomResult<Point2> {
    let raw = match surface {
        SurfaceGeometry::Plane(pl) => {
            let local = pl.plane().frame().to_local(p);
            Point2::new(local.x, local.y)
        }
        SurfaceGeometry::Cylinder(c) => {
            let local = c.cylinder().frame().to_local(p);
            Point2::new(local.y.atan2(local.x), local.z)
        }
        SurfaceGeometry::Cone(c) => {
            let (u, v) = ogeom_math::elementary::cone_parameters(&c.cone(), p, tol)?;
            Point2::new(u, v)
        }
        SurfaceGeometry::Sphere(s) => {
            let (u, v) = ogeom_math::elementary::sphere_parameters(&s.sphere(), p, tol)?;
            Point2::new(u, v)
        }
        SurfaceGeometry::Torus(t) => {
            let (u, v) = ogeom_math::elementary::torus_parameters(&t.torus(), p, tol)?;
            Point2::new(u, v)
        }
        // No closed form: the foot by projection, warm-started from the
        // last station where there is one (consecutive stations are
        // neighbours on the surface) and seeded from a grid otherwise, or
        // where the warm start wandered off.
        _ => {
            let near = prev.and_then(|q| {
                ogeom_algo::project_on_surface_from(surface, p, (q.x, q.y), tol).ok()
            });
            let found = match near {
                Some(close) if close.distance <= tol.confusion() * 1e3 => close,
                _ => ogeom_algo::project_on_surface(surface, p, 32, tol)?,
            };
            Point2::new(found.parameters.0, found.parameters.1)
        }
    };
    let Some(prev) = prev else {
        return Ok(raw);
    };
    let unwrap = |x: f64, from: f64, period: Option<f64>| -> f64 {
        let Some(period) = period else {
            return x;
        };
        let mut x = x;
        while x - from > period / 2.0 {
            x -= period;
        }
        while from - x > period / 2.0 {
            x += period;
        }
        x
    };
    Ok(Point2::new(
        unwrap(raw.x, prev.x, period_of(surface)),
        unwrap(raw.y, prev.y, period_v_of(surface)),
    ))
}

/// The signed area a closed chart image encloses, by the shoelace: its last
/// point is its first again.
///
/// Summed about the first point: the same sum as about the chart's origin,
/// which may stand far off, where it is a difference of huge products.
pub(super) fn chart_area(points: &[Point2]) -> f64 {
    let Some(&anchor) = points.first() else {
        return 0.0;
    };
    let mut sum = 0.0;
    for pair in points.windows(2) {
        let (a, b) = (pair[0] - anchor, pair[1] - anchor);
        sum += a.x.mul_add(b.y, -(b.x * a.y));
    }
    sum / 2.0
}

/// The fit's own u-parameters: averaged centripetal across the rows, the
/// last pinned to one, exactly as the surface fit assigns them.
pub(super) fn averaged_chordal(rows: &[Vec<Point>]) -> Vec<f64> {
    let len = rows[0].len();
    let mut sums = vec![0.0_f64; len];
    for row in rows {
        let mut partial = Vec::with_capacity(len);
        partial.push(0.0);
        let mut total = 0.0;
        for pair in row.windows(2) {
            total += pair[0].distance(pair[1]);
            partial.push(total);
        }
        if total > 0.0 {
            for p in &mut partial {
                *p /= total;
            }
        }
        if let Some(last) = partial.last_mut() {
            *last = 1.0;
        }
        for (s, p) in sums.iter_mut().zip(partial) {
            *s += p;
        }
    }
    #[allow(clippy::cast_precision_loss)]
    let count = rows.len() as f64;
    sums.iter().map(|s| s / count).collect()
}
