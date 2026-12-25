//! Exact pcurves of curves lying on a surface, where the projection has a closed form.

use super::*;

/// The exact pcurve of a curve lying on a surface, where the projection has
/// a closed form; `None` where it does not.
///
/// Public because the boolean's same-domain handling needs it: two faces on
/// one geometric surface may still carry different charts, and the other
/// face's boundary edges have to be spoken in this face's parameters before
/// they can split it.
#[must_use]
pub fn exact_pcurve_of(
    curve: &Curve,
    surface: &SurfaceGeometry,
    tol: Tolerances,
) -> Option<PlanarCurve> {
    exact_pcurve(curve, curve.domain(), surface, tol)
}

/// As [`exact_pcurve_of`], with the parameter range the caller actually
/// uses.
///
/// A curve's chart image can depend on *which part* of the curve is meant: a
/// ruling on a cone crosses the apex, and its angle on the far nappe is half
/// a turn from its angle on the near one. The curve's own domain may span
/// both (an imported line's usually does), so a caller that knows its edge's
/// range must say so, or the exact projection may answer for the wrong side.
#[must_use]
pub fn exact_pcurve_over(
    curve: &Curve,
    range: (f64, f64),
    surface: &SurfaceGeometry,
    tol: Tolerances,
) -> Option<PlanarCurve> {
    exact_pcurve(curve, range, surface, tol)
}

/// The exact pcurve of an analytic curve on an analytic surface, where the
/// projection has a closed form.
///
/// Same-parameter by construction: each 2D curve inherits the 3D curve's own
/// parameterization, so the two evaluate to the same point of the intersection
/// at the same `t`. The cases are the ones where that inheritance is exact;
/// anything else returns `None` rather than a fit, because an *exact* result
/// with a fitted pcurve would be a curve whose descriptions disagree by an
/// amount nothing on it records.
pub(super) fn exact_pcurve(
    curve: &Curve,
    range: (f64, f64),
    surface: &SurfaceGeometry,
    tol: Tolerances,
) -> Option<PlanarCurve> {
    // A trim is a statement about *where* on a curve, not about what it is:
    // the basis carries the shape and the trim shares its parameter, so the
    // pcurve is the basis's own pcurve trimmed the same way. Answered here
    // rather than in every surface's own case, because the answer does not
    // depend on the surface at all. A *reversed* trim reads its basis at
    // `s + e - u` over its window `[s, e]`, and so does the planar trim
    // reversed, so the range the caller uses is mirrored the same way
    // before it reaches the basis.
    if let Curve::Trimmed(trimmed) = curve {
        let window = ogeom_geom::Curve3d::domain(&**trimmed);
        let range = if trimmed.is_reversed() {
            let sum = window.0 + window.1;
            (sum - range.1, sum - range.0)
        } else {
            range
        };
        let basis = exact_pcurve(trimmed.basis(), range, surface, tol)?;
        let pcurve: PlanarCurve = ogeom_geom::Trimmed2d::new(basis, window.0, window.1, tol)
            .ok()?
            .into();
        return Some(if trimmed.is_reversed() {
            ogeom_geom::Reversible::reversed(&pcurve)
        } else {
            pcurve
        });
    }
    // The cases below read a circle's or an ellipse's frame as the way its
    // parameter runs, so one running backwards is read as its forward
    // spelling, the same point at every parameter.
    let forward = match curve {
        Curve::Circle(c) if c.is_reversed() => Some(Curve::Circle(c.forward(tol).ok()?)),
        Curve::Ellipse(e) if e.is_reversed() => Some(Curve::Ellipse(e.forward(tol).ok()?)),
        _ => None,
    };
    if let Some(forward) = forward {
        return exact_pcurve(&forward, range, surface, tol);
    }
    // The circle cases read the frame's `z` as the axis the parameter turns
    // about, which holds on a right-handed frame only. A mirrored circle
    // stands on a left-handed one, its parameter turning from `x` towards a
    // `y` that runs clockwise about `z`, and is read as its right-handed
    // spelling: the same `x` and `y`, `z` reversed, the same point at every
    // parameter.
    if let Curve::Circle(c) = curve
        && c.circle().frame().handedness() == ogeom_math::Handedness::Left
    {
        let frame = c.circle().frame();
        let right =
            ogeom_math::Frame::from_axes(frame.origin(), frame.x(), frame.y(), -frame.z(), tol)
                .ok()?;
        let circle = ogeom_math::Circle::new(right, c.circle().radius(), tol).ok()?;
        return exact_pcurve(
            &Curve::Circle(ogeom_geom::CircleCurve::new(circle)),
            range,
            surface,
            tol,
        );
    }
    if let (Curve::Offset(offset), SurfaceGeometry::Plane(p)) = (curve, surface) {
        return offset_on_plane(offset, range, surface, p.plane(), tol);
    }
    if let SurfaceGeometry::Offset(_) = surface {
        let spelled = crate::surface::spelled(surface, tol);
        return match spelled {
            std::borrow::Cow::Owned(analytic) => exact_pcurve(curve, range, &analytic, tol),
            std::borrow::Cow::Borrowed(_) => None,
        };
    }
    match surface {
        SurfaceGeometry::Plane(p) => on_plane(curve, p.plane(), tol),
        SurfaceGeometry::Cylinder(c) => on_cylinder(curve, range, c.cylinder(), tol),
        SurfaceGeometry::Sphere(s) => on_sphere(curve, range, s.sphere(), tol),
        SurfaceGeometry::Torus(t) => on_torus(curve, range, t.torus(), tol),
        SurfaceGeometry::Cone(c) => on_cone(curve, range, c.cone(), tol),
        SurfaceGeometry::BSpline(s) => on_bspline_boundary(curve, s, tol),
        _ => None,
    }
}

/// The pcurve of a B-spline surface's own boundary iso-curve: the chart's
/// straight edge at that end of the domain, which the curve's parameter
/// runs along unchanged. Only a curve identical to the iso-curve the
/// surface gives there is read so; that holds where the surface degenerates
/// along the boundary too (a fitted patch closing to a point), where a
/// projection has no one foot to find.
fn on_bspline_boundary(
    curve: &Curve,
    surface: &ogeom_geom::BSplineSurface,
    tol: Tolerances,
) -> Option<PlanarCurve> {
    let Curve::BSpline(given) = curve else {
        return None;
    };
    let ((u0, u1), (v0, v1)) = surface.domain();
    for u in [u0, u1] {
        if surface.iso_u_curve(u, tol).ok().as_ref() == Some(given) {
            return Line2d::over(
                ogeom_math::Axis2::new(Point2::new(u, 0.0), ogeom_math::Direction2::Y),
                v0,
                v1,
            )
            .ok()
            .map(Into::into);
        }
    }
    for v in [v0, v1] {
        if surface.iso_v_curve(v, tol).ok().as_ref() == Some(given) {
            return Line2d::over(
                ogeom_math::Axis2::new(Point2::new(0.0, v), ogeom_math::Direction2::X),
                u0,
                u1,
            )
            .ok()
            .map(Into::into);
        }
    }
    None
}

/// The parameter window of a circle's pcurve that inherits the circle's own
/// parameter: the whole turn, widened to the range the edge uses. An arc
/// whose range runs past the turn's end (its start late in the turn, its
/// end past the circle's origin) is read on the same straight chart line
/// continued, not wrapped.
fn circle_window(range: (f64, f64)) -> (f64, f64) {
    let tau = core::f64::consts::TAU;
    if range.0.is_finite() && range.1.is_finite() {
        (range.0.min(range.1).min(0.0), range.0.max(range.1).max(tau))
    } else {
        (0.0, tau)
    }
}

/// The axis an analytic surface's angle `u` turns about: `x × y`, which is
/// the frame's `z` on a right-handed frame and `-z` on a left-handed
/// (mirrored) one. A circle round the axis runs up `u` where it turns about
/// this axis and down `u` where it turns against it.
fn spin(frame: &ogeom_math::Frame) -> ogeom_math::Vector {
    frame.z().vector() * frame.handedness().sign()
}

/// The pcurve of a curve on a cone, for the two straight-line families.
///
/// A ruling (through the apex, on the surface) runs at constant `u`; a
/// circle perpendicular to the axis, centred on it, with the radius the cone
/// has at that height, runs at constant `v`. Both inherit the 3D curve's own
/// parameter, the circle with phase and winding exactly as the cylinder case.
/// The ruling's angle is measured over `range`, because the same line has
/// the opposite angle on the other side of the apex.
fn on_cone(
    curve: &Curve,
    range: (f64, f64),
    cone: ogeom_math::Cone,
    tol: Tolerances,
) -> Option<PlanarCurve> {
    let frame = cone.frame();
    let axis_z = frame.z().vector();
    let tau = core::f64::consts::TAU;
    match curve {
        Curve::Circle(c) => {
            let circle = c.circle();
            if circle.frame().z().vector().cross(axis_z).magnitude() > tol.angular() {
                return None;
            }
            let local = frame.to_local(circle.centre());
            if local.x.hypot(local.y) > tol.confusion() {
                return None;
            }
            // The cone's radius at the circle's height must be the circle's,
            // or (past the apex, on the far nappe, where the radius runs
            // negative) its negative: the same parallel half a turn round.
            let expected = cone
                .half_angle()
                .tan()
                .mul_add(local.z, cone.reference_radius());
            let turned = if (expected - circle.radius()).abs() <= tol.confusion() * 10.0 {
                0.0
            } else if (expected + circle.radius()).abs() <= tol.confusion() * 10.0 {
                core::f64::consts::PI
            } else {
                return None;
            };
            let start = circle.centre() + circle.frame().x().vector() * circle.radius();
            let at = frame.to_local(start);
            let phase = at.y.atan2(at.x) + turned;
            let winding = circle.frame().z().vector().dot(spin(&frame)).signum();
            let towards =
                ogeom_math::Direction2::new(ogeom_math::Vector2::new(winding, 0.0), tol).ok()?;
            Some(
                Line2d::over(
                    ogeom_math::Axis2::new(Point2::new(phase, local.z), towards),
                    circle_window(range).0,
                    circle_window(range).1,
                )
                .ok()?
                .into(),
            )
        }
        Curve::Line(line) => {
            // A ruling: verified by sample, not assumed: three points on
            // the surface pin a line to it.
            let axis = line.axis();
            let on = |t: f64| {
                let p = axis.location + axis.direction.vector() * t;
                cone.distance_to(p) <= tol.confusion() * 10.0
            };
            if !on(0.0) || !on(1.0) || !on(-1.0) {
                return None;
            }
            // A ruling reaching the tip may be *stated* from the apex
            // itself (where the angle is atan2(0, 0), garbage) and its
            // own domain usually spans both nappes, where the angles differ
            // by half a turn. Measure the angle at whichever end of the
            // *used* range stands farthest from the axis: that is the side
            // the caller means.
            let (lo, hi) = if range.0.is_finite() && range.1.is_finite() && range.0 != range.1 {
                range
            } else {
                line.domain()
            };
            // Only the used range votes. The line's own origin is stated
            // wherever the file likes (some writers park it hundreds of
            // kilometres down the infinite line, past the apex on the other
            // nappe), and letting it compete reads the angle half a turn
            // from the side the edge actually uses.
            let mut local: Option<ogeom_math::Point> = None;
            for t in [lo, hi] {
                if !t.is_finite() {
                    continue;
                }
                let candidate = frame.to_local(axis.location + axis.direction.vector() * t);
                if local.is_none_or(|held| candidate.x.hypot(candidate.y) > held.x.hypot(held.y)) {
                    local = Some(candidate);
                }
            }
            let local = local?;
            if local.x.hypot(local.y) <= tol.confusion() {
                return None;
            }
            // The chart's point at angle `u` and height `z` stands at the
            // radius `radius_at(z)` along `u`'s direction, and past the apex
            // that radius runs negative: a point on the far nappe is on the
            // column half a turn from its own bearing. The whole ruling,
            // through the apex or not, is that one column.
            let side = cone.radius_at(local.z).signum();
            let u = (local.y * side).atan2(local.x * side).rem_euclid(tau);
            // Same-parameter exactly: a degree-one spline over the used
            // range maps t linearly onto the chart column, whatever rate
            // the slant climbs at.
            let v_at = |t: f64| {
                frame
                    .to_local(axis.location + axis.direction.vector() * t)
                    .z
            };
            let knots = ogeom_math::KnotVector::new(vec![lo, lo, hi, hi], 1).ok()?;
            Some(
                ogeom_geom::BSpline2d::new(
                    knots,
                    vec![Point2::new(u, v_at(lo)), Point2::new(u, v_at(hi))],
                    tol,
                )
                .ok()?
                .into(),
            )
        }
        _ => None,
    }
}

/// The pcurve of a circle on a torus, for the two families that are straight
/// lines in `(u, v)`.
///
/// A *parallel* (centred on the axis, in a plane perpendicular to it) runs
/// at constant `v`; a *tube circle* (minor radius, centred on the tube's
/// spine, in a plane through the axis) runs at constant `u`. Both inherit
/// the circle's own angle, phase and winding included, exactly as the
/// cylinder case does. Fillet faces are tori more often than not, so the
/// STEP reader is the chief consumer.
fn on_torus(
    curve: &Curve,
    range: (f64, f64),
    torus: ogeom_math::Torus,
    tol: Tolerances,
) -> Option<PlanarCurve> {
    let Curve::Circle(c) = curve else {
        return None;
    };
    let circle = c.circle();
    let frame = torus.frame();
    let axis_z = frame.z().vector();
    let normal = circle.frame().z().vector();
    let local = frame.to_local(circle.centre());

    // A parallel of the sweep.
    if normal.cross(axis_z).magnitude() <= tol.angular()
        && local.x.hypot(local.y) <= tol.confusion()
    {
        let sin_v = local.z / torus.minor_radius();
        // On its own side of the axis, or (on a spindle, whose tube swallows
        // the axis) on the tube's folded half past it, where the sweep's
        // radius runs negative: the same parallel half a turn round.
        let (cos_v, turned) = [
            (circle.radius() - torus.major_radius(), 0.0),
            (
                -circle.radius() - torus.major_radius(),
                core::f64::consts::PI,
            ),
        ]
        .into_iter()
        .map(|(reach, turned)| (reach / torus.minor_radius(), turned))
        .find(|(cos_v, _)| (sin_v.hypot(*cos_v) - 1.0).abs() <= tol.confusion())?;
        let v = sin_v.atan2(cos_v);
        let start = circle.centre() + circle.frame().x().vector() * circle.radius();
        let at = frame.to_local(start);
        let phase = at.y.atan2(at.x) + turned;
        let winding = normal.dot(spin(&frame)).signum();
        let towards =
            ogeom_math::Direction2::new(ogeom_math::Vector2::new(winding, 0.0), tol).ok()?;
        return Some(
            Line2d::over(
                ogeom_math::Axis2::new(Point2::new(phase, v), towards),
                circle_window(range).0,
                circle_window(range).1,
            )
            .ok()?
            .into(),
        );
    }

    // A circle of the tube.
    if (circle.radius() - torus.minor_radius()).abs() <= tol.confusion()
        && normal.dot(axis_z).abs() <= tol.angular()
        && (local.x.hypot(local.y) - torus.major_radius()).abs() <= tol.confusion()
        && local.z.abs() <= tol.confusion()
    {
        let u = local.y.atan2(local.x);
        let radial = frame.x().vector() * u.cos() + frame.y().vector() * u.sin();
        let xc = circle.frame().x().vector();
        let phase = xc.dot(axis_z).atan2(xc.dot(radial));
        let winding = normal.dot(radial.cross(axis_z)).signum();
        let towards =
            ogeom_math::Direction2::new(ogeom_math::Vector2::new(0.0, winding), tol).ok()?;
        return Some(
            Line2d::over(
                ogeom_math::Axis2::new(Point2::new(u, phase), towards),
                circle_window(range).0,
                circle_window(range).1,
            )
            .ok()?
            .into(),
        );
    }
    None
}

/// The pcurve of an offset curve on a plane its reference stands square
/// to: the basis's own pcurve, offset in the chart.
///
/// The offset moves each point along the tangent crossed with the
/// reference. Within the plane, the tangent crossed with the chart's
/// `x × y` is the tangent turned a quarter right, so the chart offset is
/// the distance along the left normal with the sign flipped, and flipped
/// again where the reference runs against `x × y`. A reference leaning `ε`
/// off the normal turns the offset direction by at most `ε`, moving the
/// point by at most `2 |d| sin(ε / 2)`, under `|d| tan ε`; the offset is
/// read in the plane only where that stays within the confusion distance.
/// Same-parameter as the basis's pcurve is.
fn offset_on_plane(
    offset: &ogeom_geom::OffsetCurve,
    range: (f64, f64),
    surface: &SurfaceGeometry,
    plane: ogeom_math::Plane,
    tol: Tolerances,
) -> Option<PlanarCurve> {
    let frame = plane.frame();
    let up = frame.x().vector().cross(frame.y().vector());
    let reference = offset.reference().vector();
    let (cos, sin) = (reference.dot(up), reference.cross(up).magnitude());
    if cos == 0.0 || offset.distance().abs() * sin > tol.confusion() * cos.abs() {
        return None;
    }
    let basis = exact_pcurve(offset.basis(), range, surface, tol)?;
    Offset2d::new(basis, -cos.signum() * offset.distance())
        .ok()
        .map(|o| PlanarCurve::Offset(Box::new(o)))
}

/// Project a curve lying in a plane into the plane's own coordinates.
///
/// Exact for a line, a circle, an ellipse, a hyperbola, a B-spline, a
/// parabola and a curve drawn on this plane under another chart: the
/// plane's frame is orthonormal, so lengths and the curves' own
/// parameterizations survive the projection unchanged.
fn on_plane(curve: &Curve, plane: ogeom_math::Plane, tol: Tolerances) -> Option<PlanarCurve> {
    let frame = plane.frame();
    let flat = |p: Point| {
        let local = frame.to_local(p);
        Point2::new(local.x, local.y)
    };
    // A direction is turned into the plane's axes alone: carried to a
    // point off the frame's origin and back, it would pick up the
    // rounding of the origin's coordinates, which far from the world's
    // origin tips it past the angular tolerance.
    let flat_direction = |d: ogeom_math::Direction| {
        let local = frame.vector_to_local(d.vector());
        ogeom_math::Direction2::new(ogeom_math::Vector2::new(local.x, local.y), tol).ok()
    };
    match curve {
        Curve::Line(line) => {
            let axis = line.axis();
            let through = flat(axis.location);
            let direction = flat_direction(axis.direction)?;
            let (lo, hi) = line.domain();
            Some(
                Line2d::over(ogeom_math::Axis2::new(through, direction), lo, hi)
                    .ok()?
                    .into(),
            )
        }
        Curve::Circle(c) => {
            let circle = c.circle();
            let frame2 = Frame2::from_axes(
                flat(circle.centre()),
                flat_direction(circle.frame().x())?,
                flat_direction(circle.frame().y())?,
                tol,
            )
            .ok()?;
            Some(Circle2d::new(Circle2::new(frame2, circle.radius(), tol).ok()?).into())
        }
        Curve::Ellipse(e) => {
            let ellipse = e.ellipse();
            let frame2 = Frame2::from_axes(
                flat(ellipse.centre()),
                flat_direction(ellipse.frame().x())?,
                flat_direction(ellipse.frame().y())?,
                tol,
            )
            .ok()?;
            Some(
                Ellipse2d::new(
                    Ellipse2::new(frame2, ellipse.major_radius(), ellipse.minor_radius(), tol)
                        .ok()?,
                )
                .into(),
            )
        }
        Curve::Hyperbola(h) => {
            // Run backwards over a domain symmetric about zero, the branch
            // is the forward one with `y` turned round: `cosh` is even and
            // `sinh` odd, and the chart image runs forward, as the `.brep`
            // format can state it. Over any other
            // domain the reversal reads the branch at `lo + hi - u`, a
            // shift no frame states, and the chart image is reversed over
            // the same domain, which reads it there too.
            let hyperbola = h.hyperbola();
            let (lo, hi) = h.domain();
            let turned = h.is_reversed() && lo + hi == 0.0;
            let y = if turned {
                -hyperbola.frame().y()
            } else {
                hyperbola.frame().y()
            };
            let frame2 = Frame2::from_axes(
                flat(hyperbola.centre()),
                flat_direction(hyperbola.frame().x())?,
                flat_direction(y)?,
                tol,
            )
            .ok()?;
            let flat_hyperbola = ogeom_math::Hyperbola2::new(
                frame2,
                hyperbola.major_radius(),
                hyperbola.minor_radius(),
                tol,
            )
            .ok()?;
            let image: PlanarCurve = ogeom_geom::Hyperbola2d::over(flat_hyperbola, lo, hi)
                .ok()?
                .into();
            Some(if h.is_reversed() && !turned {
                ogeom_geom::Reversible::reversed(&image)
            } else {
                image
            })
        }
        Curve::BSpline(b) => {
            // Affine invariance: a (rational) B-spline in the plane projects
            // into the plane's own coordinates control point by control
            // point, knots and weights untouched: exact, and same-parameter
            // by construction.
            let control = b
                .control_points()
                .iter()
                .map(|w| ogeom_math::Weighted::new(flat((*w).point()), w.weight, tol))
                .collect::<Result<Vec<_>, _>>()
                .ok()?;
            Some(
                ogeom_geom::BSpline2d::rational(b.knots().clone(), control)
                    .ok()?
                    .into(),
            )
        }
        Curve::Parabola(parabola) => {
            // Quadratic in its own parameter, run either way: the one
            // quadratic Bézier over its domain from end to end, its middle
            // control point where the end tangents meet, is the same curve
            // at every parameter.
            let (lo, hi) = parabola.domain();
            let start = parabola.point_at(lo, tol).ok()?;
            let middle = start + parabola.d1_at(lo, tol).ok()? * ((hi - lo) / 2.0);
            let end = parabola.point_at(hi, tol).ok()?;
            let knots = ogeom_math::KnotVector::new(vec![lo, lo, lo, hi, hi, hi], 2).ok()?;
            Some(
                ogeom_geom::BSpline2d::new(knots, vec![flat(start), flat(middle), flat(end)], tol)
                    .ok()?
                    .into(),
            )
        }
        Curve::OnSurface(on) => {
            // Drawn on this plane under another chart: the other chart's
            // origin and axes, read in this one, are a frame, and the
            // pcurve moved by it is the same point at every parameter. A
            // chart on a plane tipped or standing off this one is not this
            // plane's, and is left alone.
            let chart = chart_plane(on.surface())?.frame();
            if !chart.z().is_parallel(frame.z(), tol)
                || plane.distance_to(chart.origin()) > tol.confusion()
            {
                return None;
            }
            let frame2 = Frame2::from_axes(
                flat(chart.origin()),
                flat_direction(chart.x())?,
                flat_direction(chart.y())?,
                tol,
            )
            .ok()?;
            on.pcurve()
                .transformed(&ogeom_math::Transform2::from_frame(&frame2), tol)
                .ok()
        }
        _ => None,
    }
}

/// The plane whose frame's `x` and `y` are a surface's chart, where it has
/// one: a plane, or a plane trimmed, which keeps its basis's chart.
fn chart_plane(surface: &SurfaceGeometry) -> Option<ogeom_math::Plane> {
    match surface {
        SurfaceGeometry::Plane(p) => Some(p.plane()),
        SurfaceGeometry::Trimmed(t) => chart_plane(t.basis()),
        _ => None,
    }
}

/// The pcurve of a curve on a cylinder, where it is a straight line in
/// parameter space.
///
/// A line along the axis runs at constant `u`; a full circle around it runs at
/// constant `v`. Both are lines in `(u, v)`, exactly, and both inherit the 3D
/// curve's own parameter: height for the line, angle for the circle.
fn on_cylinder(
    curve: &Curve,
    range: (f64, f64),
    cylinder: ogeom_math::Cylinder,
    tol: Tolerances,
) -> Option<PlanarCurve> {
    let axis = cylinder.axis();
    let frame = cylinder.frame();
    match curve {
        Curve::Line(line) => {
            // Parallel to the axis, on the surface.
            let direction = line.axis().direction;
            let along = direction.dot(axis.direction);
            if !direction.is_parallel(axis.direction, tol) {
                return None;
            }
            let through = line.axis().location;
            if (axis.distance_to(through) - cylinder.radius()).abs() > tol.confusion() {
                return None;
            }
            let local = frame.to_local(through);
            let u = local.y.atan2(local.x).rem_euclid(core::f64::consts::TAU);
            // The 3D line's parameter is length from its origin; at constant u
            // the pcurve's `v` runs at the same rate, signed by whether the
            // line runs with the axis or against it.
            let (lo, hi) = line.domain();
            let start = Point2::new(u, local.z);
            let towards =
                ogeom_math::Direction2::new(ogeom_math::Vector2::new(0.0, along.signum()), tol)
                    .ok()?;
            Some(
                Line2d::over(ogeom_math::Axis2::new(start, towards), lo, hi)
                    .ok()?
                    .into(),
            )
        }
        Curve::Circle(c) => {
            let circle = c.circle();
            // Perpendicular to the axis, centred on it, of the same radius.
            if circle
                .frame()
                .z()
                .cross_with(axis.direction.vector())
                .magnitude()
                > tol.angular()
            {
                return None;
            }
            if axis.distance_to(circle.centre()) > tol.confusion() {
                return None;
            }
            if (circle.radius() - cylinder.radius()).abs() > tol.confusion() {
                return None;
            }
            let local = frame.to_local(circle.centre());
            // Where the circle's own angle zero sits in the cylinder's angle,
            // and which way its parameter runs around the axis. A section
            // circle inherits its winding from the pair that made it, and one
            // wound against the cylinder's `u` (a circle cut by a plane whose
            // normal opposes the axis) runs its pcurve in `-u`. Written `+u`
            // unconditionally, the pcurve evaluates half a turn away from the
            // curve, and the face's arrangement tears along a seam that is
            // not there.
            let start = circle.centre() + circle.frame().x().vector() * circle.radius();
            let at = frame.to_local(start);
            let phase = at.y.atan2(at.x);
            let winding = circle.frame().z().vector().dot(spin(&frame)).signum();
            let towards =
                ogeom_math::Direction2::new(ogeom_math::Vector2::new(winding, 0.0), tol).ok()?;
            Some(
                Line2d::over(
                    ogeom_math::Axis2::new(Point2::new(phase, local.z), towards),
                    circle_window(range).0,
                    circle_window(range).1,
                )
                .ok()?
                .into(),
            )
        }
        Curve::Ellipse(_) => {
            // An oblique plane's section: its plan projection is the
            // cylinder's own cross-section circle traced *uniformly*, so
            // the chart trace is u = s·t + φ, v = c₀ + a·cos t + b·sin t:
            // the trig-affine family. Derived from the curve's own
            // evaluations and verified by sample, never assumed.
            use ogeom_geom::Curve3d as _;
            let tau = core::f64::consts::TAU;
            let local = |t: f64| -> Option<ogeom_math::Point> {
                Some(frame.to_local(curve.point_at(t, tol).ok()?))
            };
            let l0 = local(0.0)?;
            let lq = local(tau / 4.0)?;
            let lh = local(tau / 2.0)?;
            // On the surface at all: plan radius must be the cylinder's.
            let r = cylinder.radius();
            for l in [&l0, &lq, &lh] {
                if (l.x.hypot(l.y) - r).abs() > tol.confusion() * 10.0 {
                    return None;
                }
            }
            let phase = l0.y.atan2(l0.x);
            // Winding from the quarter-turn sample: uniform tracing puts it
            // a quarter turn away, one side or the other.
            let uq = lq.y.atan2(lq.x);
            let step = (uq - phase).rem_euclid(tau);
            let winding = if (step - tau / 4.0).abs() < 1e-6 {
                1.0
            } else if (step - 3.0 * tau / 4.0).abs() < 1e-6 {
                -1.0
            } else {
                return None;
            };
            // Height coefficients from three samples.
            let c0 = f64::midpoint(l0.z, lh.z);
            let a = (l0.z - lh.z) / 2.0;
            let b = lq.z - c0;
            // The trig formula is global (cosine wraps, the linear angle
            // unwraps the chart), so the pcurve lives on whatever range the
            // edge actually spans, a loop crossing the period included.
            let candidate = ogeom_geom::Trig2d::new(
                Point2::new(phase, c0),
                ogeom_math::Vector2::new(winding, 0.0),
                ogeom_math::Vector2::new(0.0, a),
                ogeom_math::Vector2::new(0.0, b),
                range,
            )
            .ok()?;
            // The same-parameter law, verified at points the derivation
            // never touched, inside the range the edge will use.
            use ogeom_geom::Curve2d as _;
            for i in 0..7 {
                let t = range.0 + (range.1 - range.0) * (0.09 + 0.13 * f64::from(i)) / 0.91;
                let l = local(t)?;
                let chart = candidate.point_at(t, tol).ok()?;
                let du = (chart.x - l.y.atan2(l.x)).rem_euclid(tau);
                if du.min(tau - du) > 1e-9 {
                    return None;
                }
                if (chart.y - l.z).abs() > tol.confusion() * 10.0 {
                    return None;
                }
            }
            Some(PlanarCurve::Trig(candidate))
        }
        _ => None,
    }
}

/// The pcurve of half a meridian: a great circle through both poles,
/// restricted to one side of them.
///
/// The whole circle has no chart image a single curve can carry (its
/// longitude jumps by half a turn at each pole), but each *half* does, and it
/// is a straight line. Writing the circle's own parameter as `t` and the
/// sphere's axis as `Z = cos α·X + sin α·Y` in the circle's own frame, the
/// point's height above the equator is `r·cos(t − α)`, so the latitude is
/// `asin(cos(t − α))`, which on `t − α ∈ [0, π]` is exactly `π/2 − (t − α)`,
/// affine in `t`, with slope one. The longitude is constant on that half and
/// half a turn away on the other. So the pcurve is a vertical line in the
/// chart, sharing the circle's parameter exactly, and the caller's `range` is
/// what says which half is meant.
///
/// The half is not assumed: the returned line is lifted back through the
/// sphere at stations along the range and compared against the circle, so a
/// misread orientation is caught here rather than downstream.
fn on_meridian(
    curve: &ogeom_geom::CircleCurve,
    range: (f64, f64),
    sphere: ogeom_math::Sphere,
    tol: Tolerances,
) -> Option<PlanarCurve> {
    let circle = curve.circle();
    // A reversed circle runs its own angle backwards, and the shifted angle
    // below is measured in the *curve's* parameter, so the sign travels with
    // it: the sweep flips and so do both the latitude's slope and which half
    // of the circle a range names.
    let sweep = if curve.is_reversed() { -1.0 } else { 1.0 };
    let frame = sphere.frame();
    let z = frame.z().vector();
    // A great circle: the sphere's own centre and radius, in a plane holding
    // the axis. Anything else is not a meridian.
    if circle.centre().distance(sphere.centre()) > tol.confusion() {
        return None;
    }
    if (circle.radius() - sphere.radius()).abs() > tol.confusion() {
        return None;
    }
    let (cx, cy) = (circle.frame().x().vector(), circle.frame().y().vector());
    let (xz, yz) = (cx.dot(z), cy.dot(z));
    // The axis must lie *in* the circle's plane, or the circle is neither a
    // parallel nor a meridian and has no closed-form chart image at all.
    if xz.hypot(yz) < 1.0 - tol.angular() {
        return None;
    }
    let raw_alpha = yz.atan2(xz);
    // `w` is the circle's own horizontal direction: the axis turned a quarter
    // turn within the circle's plane.
    let w = cx * -raw_alpha.sin() + cy * raw_alpha.cos();
    let local = frame.to_local(sphere.centre() + w);
    let longitude = local.y.atan2(local.x);

    let half = core::f64::consts::PI;
    let mid = f64::midpoint(range.0, range.1);
    // Where the range sits relative to the poles, in the shifted angle
    // `x = sweep·t − α` that measures the descent from the north pole.
    let x_mid = (sweep * mid - raw_alpha).rem_euclid(core::f64::consts::TAU);
    let x_mid = if x_mid > half {
        x_mid - core::f64::consts::TAU
    } else {
        x_mid
    };
    let span = sweep * (range.1 - range.0);
    let (mut x0, mut x1) = (x_mid - span / 2.0, x_mid + span / 2.0);
    if x0 > x1 {
        core::mem::swap(&mut x0, &mut x1);
    }
    // The turn count `α` was written with is what decides whether the
    // latitude comes out inside the chart or a whole turn away from it, so
    // the branch the range actually sits on is the one the line is built
    // from.
    let alpha = sweep.mul_add(mid, -x_mid);
    // A range read off points found by projection overshoots a pole by
    // what that projection leaves: an angle the radius turns into the
    // confusion distance is no overshoot, and the lift below measures it.
    let slack = tol
        .parametric()
        .max(1e-9)
        .max(tol.confusion() / sphere.radius());
    let (axis_point, towards) = if x0 >= -slack && x1 <= half + slack {
        // The descending half: latitude π/2 − (sweep·t − α), longitude
        // constant.
        (
            Point2::new(longitude, half.mul_add(0.5, alpha)),
            ogeom_math::Vector2::new(0.0, -sweep),
        )
    } else if x0 >= -half - slack && x1 <= slack {
        // The ascending half, half a turn round the chart.
        (
            Point2::new(longitude + half, half.mul_add(0.5, -alpha)),
            ogeom_math::Vector2::new(0.0, sweep),
        )
    } else {
        // The range straddles a pole: no one line covers it.
        return None;
    };
    let towards = ogeom_math::Direction2::new(towards, tol).ok()?;
    let margin = (range.1 - range.0) * 0.25;
    let line: PlanarCurve = Line2d::over(
        ogeom_math::Axis2::new(axis_point, towards),
        range.0 - margin,
        range.1 + margin,
    )
    .ok()?
    .into();

    // Measured, not assumed: the chart line lifted back through the sphere is
    // the circle it claims to be.
    for k in 0..=4 {
        let t = (range.1 - range.0).mul_add(f64::from(k) / 4.0, range.0);
        let uv = line.point_at(t, tol).ok()?;
        let lifted = ogeom_math::elementary::sphere_at(&sphere, uv.x, uv.y).point;
        let want = curve.point_at(t, tol).ok()?;
        if lifted.distance(want) > tol.confusion() {
            return None;
        }
    }
    Some(line)
}

/// The pcurve of a circle on a sphere: a parallel of latitude, or one half of
/// a meridian.
fn on_sphere(
    curve: &Curve,
    range: (f64, f64),
    sphere: ogeom_math::Sphere,
    tol: Tolerances,
) -> Option<PlanarCurve> {
    let Curve::Circle(c) = curve else {
        return None;
    };
    let circle = c.circle();
    let frame = sphere.frame();
    // Perpendicular to the sphere's axis and centred on it: a parallel of
    // latitude, which is a horizontal line in (longitude, latitude).
    if circle
        .frame()
        .z()
        .cross_with(frame.z().vector())
        .magnitude()
        > tol.angular()
    {
        return on_meridian(c, range, sphere, tol);
    }
    let local = frame.to_local(circle.centre());
    if local.x.abs() > tol.confusion() || local.y.abs() > tol.confusion() {
        return None;
    }
    let latitude = (local.z / sphere.radius()).clamp(-1.0, 1.0).asin();
    // Sanity: the circle's radius must be the parallel's.
    if (circle.radius() - sphere.radius() * latitude.cos()).abs() > tol.confusion() {
        return None;
    }
    let start = circle.centre() + circle.frame().x().vector() * circle.radius();
    let at = frame.to_local(start);
    let phase = at.y.atan2(at.x);
    // Phase and winding exactly as the cylinder case: a parallel whose own
    // axis opposes the sphere's marches its angle *down* the longitude.
    let winding = circle.frame().z().vector().dot(spin(&frame)).signum();
    let towards = ogeom_math::Direction2::new(ogeom_math::Vector2::new(winding, 0.0), tol).ok()?;
    Some(
        Line2d::over(
            ogeom_math::Axis2::new(Point2::new(phase, latitude), towards),
            circle_window(range).0,
            circle_window(range).1,
        )
        .ok()?
        .into(),
    )
}
