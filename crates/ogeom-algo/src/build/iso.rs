//! Charts and iso-curves of periodic analytic surfaces.

use super::*;

/// The chart coordinates of a point on a periodic analytic surface, by
/// closed-form inversion, folded into the surface's own stated window.
///
/// The band synthesis needs the *row* each ring stands on and the *column*
/// the seam anchors to; iterative projection over an imported surface's
/// enormous stated extents can converge to a clamped boundary and place a
/// seam whole units from the vertex it must meet, so the analytic kinds
/// invert exactly instead.
pub(super) fn analytic_chart_of(
    surface: &SurfaceGeometry,
    p: ogeom_math::Point,
) -> Option<ogeom_math::Point2> {
    use ogeom_geom::Surface as _;
    let tau = core::f64::consts::TAU;
    let raw = match surface {
        SurfaceGeometry::Cylinder(s) => {
            let l = s.cylinder().frame().to_local(p);
            ogeom_math::Point2::new(l.y.atan2(l.x), l.z)
        }
        SurfaceGeometry::Cone(s) => {
            // Past the apex the radius runs negative, and a point stands
            // half a turn round from its angle.
            let cone = s.cone();
            let l = cone.frame().to_local(p);
            let radius = cone
                .half_angle()
                .tan()
                .mul_add(l.z, cone.reference_radius());
            let turn = if radius < 0.0 {
                core::f64::consts::PI
            } else {
                0.0
            };
            ogeom_math::Point2::new(l.y.atan2(l.x) + turn, l.z)
        }
        SurfaceGeometry::Sphere(s) => {
            let sphere = s.sphere();
            let l = sphere.frame().to_local(p);
            let lat = (l.z / sphere.radius()).clamp(-1.0, 1.0).asin();
            ogeom_math::Point2::new(l.y.atan2(l.x), lat)
        }
        SurfaceGeometry::Torus(s) => {
            let torus = s.torus();
            let l = torus.frame().to_local(p);
            let radial = l.x.hypot(l.y) - torus.major_radius();
            ogeom_math::Point2::new(l.y.atan2(l.x), l.z.atan2(radial))
        }
        _ => return None,
    };
    let ((ua, _), (va, vb)) = surface.domain();
    let u = ua + (raw.x - ua).rem_euclid(tau);
    let v = if surface.is_periodic_v() {
        va + (raw.y - va).rem_euclid(vb - va)
    } else {
        raw.y
    };
    Some(ogeom_math::Point2::new(u, v))
}

/// The revolution axis direction of a periodic analytic surface, the way
/// its angle `u` turns about: [`spin`] of its frame.
pub(super) fn surface_iso_axis(
    surface: &ogeom_geom::SurfaceGeometry,
) -> Option<ogeom_math::Vector> {
    match surface {
        ogeom_geom::SurfaceGeometry::Cylinder(c) => Some(spin(&c.cylinder().frame())),
        ogeom_geom::SurfaceGeometry::Cone(c) => Some(spin(&c.cone().frame())),
        ogeom_geom::SurfaceGeometry::Torus(t) => Some(spin(&t.torus().frame())),
        ogeom_geom::SurfaceGeometry::Sphere(s) => Some(spin(&s.sphere().frame())),
        _ => None,
    }
}

/// The axis a frame's angle turns about: `x × y`, which is `z` on a
/// right-handed frame and `-z` on a left-handed one.
pub(super) fn spin(frame: &ogeom_math::Frame) -> ogeom_math::Vector {
    frame.z().vector() * frame.handedness().sign()
}

/// The surface's `u = at` iso-curve, parameterized by `v` exactly.
///
/// A ruling on a cylinder, a tube circle on a torus: the curve a seam runs
/// along. `None` where no closed form exists. Shared by the STEP reader's
/// seam synthesis and the healer's ring re-anchoring, so the two cannot
/// disagree about what a seam is.
pub fn surface_iso_u_curve(
    surface: &SurfaceGeometry,
    at: f64,
    tol: Tolerances,
) -> Option<ogeom_geom::Curve> {
    match surface {
        ogeom_geom::SurfaceGeometry::Cylinder(c) => {
            let cylinder = c.cylinder();
            let frame = cylinder.frame();
            let radial = frame.x().vector() * at.cos() + frame.y().vector() * at.sin();
            let location = frame.origin() + radial * cylinder.radius();
            let axis = ogeom_math::Axis {
                location,
                direction: frame.z(),
            };
            Some(ogeom_geom::LineCurve::new(axis).into())
        }
        ogeom_geom::SurfaceGeometry::Torus(t) => {
            let torus = t.torus();
            let frame = torus.frame();
            let radial = frame.x().vector() * at.cos() + frame.y().vector() * at.sin();
            let centre = frame.origin() + radial * torus.major_radius();
            // The tube circle framed so its own angle *is* the surface's v:
            // x toward the outer equator, y along the axis, which makes
            // z = x cross y the tangential direction.
            let circle_frame = ogeom_math::Frame::new(
                centre,
                ogeom_math::Direction::new(radial.cross(frame.z().vector()), tol).ok()?,
                ogeom_math::Direction::new(radial, tol).ok()?,
                tol,
            )
            .ok()?;
            let circle = ogeom_math::Circle::new(circle_frame, torus.minor_radius(), tol).ok()?;
            Some(ogeom_geom::CircleCurve::new(circle).into())
        }
        ogeom_geom::SurfaceGeometry::Cone(c) => {
            let cone = c.cone();
            let frame = cone.frame();
            let radial = frame.x().vector() * at.cos() + frame.y().vector() * at.sin();
            // The ruling through v = 0, arc-length parameterized: the chart's
            // v maps onto it linearly, by t = v / cos(half angle), which the
            // seam construction recovers through `iso_curve_parameter_at`.
            let location = frame.origin() + radial * cone.radius_at(0.0);
            let direction = ogeom_math::Direction::new(
                frame.z().vector() + radial * cone.half_angle().tan(),
                tol,
            )
            .ok()?;
            Some(
                ogeom_geom::LineCurve::new(ogeom_math::Axis {
                    location,
                    direction,
                })
                .into(),
            )
        }
        ogeom_geom::SurfaceGeometry::BSpline(b) => {
            Some(ogeom_geom::Curve::BSpline(b.iso_u_curve(at, tol).ok()?))
        }
        ogeom_geom::SurfaceGeometry::Sphere(sp) => {
            let sphere = sp.sphere();
            let frame = sphere.frame();
            let radial = frame.x().vector() * at.cos() + frame.y().vector() * at.sin();
            // The meridian framed so its own angle is the latitude exactly:
            // x one radius out along the parallel, y toward the north pole.
            let circle_frame = ogeom_math::Frame::new(
                frame.origin(),
                ogeom_math::Direction::new(radial.cross(frame.z().vector()), tol).ok()?,
                ogeom_math::Direction::new(radial, tol).ok()?,
                tol,
            )
            .ok()?;
            let circle = ogeom_math::Circle::new(circle_frame, sphere.radius(), tol).ok()?;
            Some(ogeom_geom::CircleCurve::new(circle).into())
        }
        _ => None,
    }
}

/// The iso-curve a band's seam runs along at column `at`: the closed forms
/// [`surface_iso_u_curve`] names, and an extrusion's generator, the line
/// through its profile's point at `at` along the sweep, on which the
/// chart's `v` is the distance swept.
pub(super) fn seam_iso_u_curve(
    surface: &SurfaceGeometry,
    at: f64,
    tol: Tolerances,
) -> Option<ogeom_geom::Curve> {
    surface_iso_u_curve(surface, at, tol).or_else(|| match surface {
        ogeom_geom::SurfaceGeometry::Extrusion(swept) => {
            use ogeom_geom::Curve3d as _;
            let location = swept.curve().point_at(at, tol).ok()?;
            Some(
                ogeom_geom::LineCurve::new(ogeom_math::Axis {
                    location,
                    direction: swept.direction(),
                })
                .into(),
            )
        }
        _ => None,
    })
}

/// The parameter on a surface's iso-curve that lands at chart row `v`.
///
/// Identity for the kinds whose iso-curve is parameterized by `v` itself
/// (a cylinder ruling, a torus tube circle, a sphere meridian, an
/// extrusion's generator) and the slant
/// rescale for a cone, whose ruling is arc-length parameterized while the
/// chart's `v` is the height.
pub(super) fn iso_curve_parameter_at(surface: &SurfaceGeometry, v: f64) -> f64 {
    match surface {
        ogeom_geom::SurfaceGeometry::Cone(c) => v / c.cone().half_angle().cos(),
        _ => v,
    }
}
