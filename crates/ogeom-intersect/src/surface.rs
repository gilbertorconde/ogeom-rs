//! Surface/surface intersection: the analytic cases.
//!
//! Where two surfaces meet has a closed form for a specific and well-known set
//! of pairs, and a general answer that needs a marching intersector with a
//! fitting stage after it. This module is the first of those. It is deliberately
//! *not* a partial implementation of the second: a pair it cannot solve exactly
//! is reported as needing the general path, never approximated.
//!
//! # The exact cases
//!
//! They are common: plane against plane, plane against cylinder, sphere
//! against sphere. A mechanical part is mostly these, and running a marching
//! intersector over a pair whose answer is a circle is slower and less accurate
//! than writing down the circle.
//!
//! They are fast. No stepping, no refinement, no approximation stage.
//!
//! And they are exact. Every result here can be checked without reference to
//! anything but the two surfaces themselves: sample the curve, ask each
//! surface how far away it is, and the answer should be zero. That check is
//! the accuracy instrument in `tests/support/`.
//!
//! # What it reports
//!
//! Not just curves. Two surfaces can miss, touch at a point, meet along curves,
//! or be the same surface, and those are four different answers that downstream
//! code has to distinguish. A boolean that treats coincidence as "no
//! intersection" produces a solid with a face missing.

use std::borrow::Cow;

use ogeom_core::{OgeomResult, Tolerances, ogeom_bail};
use ogeom_geom::{Curve, SurfaceGeometry};
use ogeom_math::{Circle, Direction, Ellipse, Frame, Point, Vector};

/// What two surfaces do where they meet.
#[derive(Debug, Clone, PartialEq)]
pub enum Meeting {
    /// They do not meet at all.
    Apart,
    /// They touch at isolated points, without crossing.
    ///
    /// A sphere resting on a plane. Distinguished from a curve because a
    /// tangential contact has no length to walk along, and an algorithm that
    /// treated it as a degenerate curve would divide by that length.
    Touching(Vec<Point>),
    /// They meet along these curves.
    Along(Vec<Curve>),
    /// They are the same surface wherever they overlap.
    ///
    /// A separate answer from every other, because it is the one where "the
    /// intersection curve" does not exist: the overlap is two-dimensional. A
    /// boolean has to detect this and unify the faces rather than look for a
    /// seam between them.
    Same,
}

/// Where two surfaces meet, when that has a closed form.
///
/// # Errors
///
/// [`OgeomError::NotDone`](ogeom_core::OgeomError::NotDone) if this pair has no closed
/// form, which is a statement about the pair, not a failure to compute. The
/// general marching intersector is what answers those.
pub fn surface_surface(
    a: &SurfaceGeometry,
    b: &SurfaceGeometry,
    tol: Tolerances,
) -> OgeomResult<Meeting> {
    use SurfaceGeometry as S;
    let (a, b) = (&*spelled(a, tol), &*spelled(b, tol));
    match (a, b) {
        (S::Plane(p), S::Plane(q)) => Ok(plane_plane(
            p.plane(),
            q.plane(),
            window_reach(p).min(window_reach(q)),
            tol,
        )),
        (S::Plane(p), S::Sphere(s)) => Ok(plane_sphere(p.plane(), s.sphere(), tol)),
        (S::Sphere(s), S::Plane(p)) => Ok(plane_sphere(p.plane(), s.sphere(), tol)),
        (S::Plane(p), S::Cylinder(c)) => plane_cylinder(p.plane(), c.cylinder(), tol),
        (S::Cylinder(c), S::Plane(p)) => plane_cylinder(p.plane(), c.cylinder(), tol),
        (S::Sphere(x), S::Sphere(y)) => Ok(sphere_sphere(x.sphere(), y.sphere(), tol)),
        (S::Cylinder(x), S::Cylinder(y)) => coaxial_cylinders(x.cylinder(), y.cylinder(), tol),
        (S::Cylinder(c), S::Sphere(s)) => cylinder_sphere(c, s.sphere(), tol),
        (S::Sphere(s), S::Cylinder(c)) => cylinder_sphere(c, s.sphere(), tol),
        (S::Plane(p), S::Torus(t)) => axial_plane_torus(p.plane(), t.torus(), tol),
        (S::Torus(t), S::Plane(p)) => axial_plane_torus(p.plane(), t.torus(), tol),
        (S::Cylinder(c), S::Torus(t)) => coaxial_cylinder_torus(c.cylinder(), t.torus(), tol),
        (S::Torus(t), S::Cylinder(c)) => coaxial_cylinder_torus(c.cylinder(), t.torus(), tol),
        (S::Torus(x), S::Torus(y)) => coaxial_tori(x.torus(), y.torus(), tol),
        (S::Sphere(s), S::Torus(t)) => axial_sphere_torus(s.sphere(), t.torus(), tol),
        (S::Torus(t), S::Sphere(s)) => axial_sphere_torus(s.sphere(), t.torus(), tol),
        (S::Plane(p), S::Cone(c)) => plane_cone(p.plane(), c.cone(), heights(c), tol),
        (S::Cone(c), S::Plane(p)) => plane_cone(p.plane(), c.cone(), heights(c), tol),
        (S::Cylinder(x), S::Cone(c)) => {
            coaxial_cylinder_cone(x.cylinder(), c.cone(), heights(c), tol)
        }
        (S::Cone(c), S::Cylinder(x)) => {
            coaxial_cylinder_cone(x.cylinder(), c.cone(), heights(c), tol)
        }
        (S::Cone(x), S::Cone(y)) => coaxial_cones(x.cone(), y.cone(), heights(x), tol),
        (S::Cone(c), S::Sphere(s)) => axial_cone_sphere(c.cone(), heights(c), s.sphere(), tol),
        (S::Sphere(s), S::Cone(c)) => axial_cone_sphere(c.cone(), heights(c), s.sphere(), tol),
        (S::Cone(c), S::Torus(t)) => coaxial_cone_torus(c.cone(), heights(c), t.torus(), tol),
        (S::Torus(t), S::Cone(c)) => coaxial_cone_torus(c.cone(), heights(c), t.torus(), tol),
        _ => ogeom_bail!(
            NotDone,
            "this pair of surfaces has no closed-form intersection; it needs \
             the general marching intersector, which is gated on the benchmark \
             these cases provide the ground truth for"
        ),
    }
}

/// `surface` as the analytic surface it is where it is an offset of one
/// that [`ogeom_geom::OffsetSurface::analytic`] spells, and as it is
/// otherwise. A spelling is one surface with the offset chart for chart
/// over the whole window, so a pcurve or a window means on the one what it
/// means on the other, and the pair finds its closed form. An offset with
/// no spelling (its basis's normal turning over inside the window, as past
/// a cone's apex, or a free-form basis) keeps the general path.
pub(crate) fn spelled(surface: &SurfaceGeometry, tol: Tolerances) -> Cow<'_, SurfaceGeometry> {
    match surface {
        SurfaceGeometry::Offset(o) => match o.analytic(tol) {
            Ok(Some(analytic)) => Cow::Owned(analytic),
            Ok(None) | Err(_) => Cow::Borrowed(surface),
        },
        _ => Cow::Borrowed(surface),
    }
}

/// How far across a plane surface's window reaches: its diagonal, or a
/// billion units for one stated unbounded, which leaves the angle alone to
/// decide.
fn window_reach(plane: &ogeom_geom::PlaneSurface) -> f64 {
    let ((u0, u1), (v0, v1)) = ogeom_geom::Surface::domain(plane);
    let reach = (u1 - u0).hypot(v1 - v0);
    if reach.is_finite() && reach > 0.0 {
        reach.min(1e9)
    } else {
        1e9
    }
}

/// Whether a plane whose normal meets an axis at cosine `along` stands
/// square to it, for a section of a surface of revolution about that axis.
///
/// Looser than an angle test on purpose. Tilted by an angle t, the section
/// taken as square is off by the radius times t squared over two: a
/// micro-radian tilt costs a millionth of a micron on a unit radius, while
/// a plane a composed placement left a rounding error off square would
/// otherwise have no closed form at all. Two planes are the opposite case,
/// where the error grows with the extent, and [`plane_plane`] tests the
/// angle itself.
fn square_to_axis(along: f64, tol: Tolerances) -> bool {
    (along.abs() - 1.0).abs() <= tol.angular()
}

/// Two planes: apart, the same, or a line.
///
/// Parallel is decided across `reach`, the size of the region the two
/// stand over: planes whose normals differ by an angle t part by t times
/// the distance, so across the region they are one plane (or two parallel
/// ones) when that stays within the confusion distance. Planes built by
/// different routes to be coplanar differ by rounding, a hundred-billionth
/// of a radian, and across a part that is nothing; a microradian across a
/// hundred millimetres is a thousand times the confusion, and a line.
fn plane_plane(a: ogeom_math::Plane, b: ogeom_math::Plane, reach: f64, tol: Tolerances) -> Meeting {
    plane_plane_apart_by(a, b, reach, a.distance_to(b.origin()), tol)
}

/// Two planes standing over the windows `windows` of their own charts:
/// [`plane_plane`] across the smaller window, the gap between the two
/// measured at its centre, or at the nearer centre of two windows of one
/// size. A plane's chart runs along its frame's unit
/// axes, so a window's diagonal is the reach of what stands in it, however
/// far the carrier's stated domain runs.
pub(crate) fn plane_plane_over(
    a: &ogeom_geom::PlaneSurface,
    b: &ogeom_geom::PlaneSurface,
    windows: (crate::ParameterWindow, crate::ParameterWindow),
    tol: Tolerances,
) -> Meeting {
    let reach = |((u0, u1), (v0, v1)): crate::ParameterWindow| (u1 - u0).hypot(v1 - v0);
    let centre = |plane: ogeom_math::Plane, ((u0, u1), (v0, v1)): crate::ParameterWindow| {
        let frame = plane.frame();
        frame.origin()
            + frame.x().vector() * (0.5 * (u0 + u1))
            + frame.y().vector() * (0.5 * (v0 + v1))
    };
    let (ra, rb) = (reach(windows.0), reach(windows.1));
    if !(ra.is_finite() && rb.is_finite() && ra > 0.0 && rb > 0.0) {
        return plane_plane(
            a.plane(),
            b.plane(),
            window_reach(a).min(window_reach(b)),
            tol,
        );
    }
    let (a, b) = (a.plane(), b.plane());
    let (at_a, at_b) = (
        || b.distance_to(centre(a, windows.0)),
        || a.distance_to(centre(b, windows.1)),
    );
    // Windows of one size are measured at both centres, the nearer taken,
    // so the order the two are given in cannot decide.
    let gap = if ra < rb {
        at_a()
    } else if rb < ra {
        at_b()
    } else {
        at_a().min(at_b())
    };
    plane_plane_apart_by(a, b, ra.min(rb), gap, tol)
}

/// [`plane_plane`], the planes, where parallel, standing `gap` apart where
/// they stand over what they bound.
fn plane_plane_apart_by(
    a: ogeom_math::Plane,
    b: ogeom_math::Plane,
    reach: f64,
    gap: f64,
    tol: Tolerances,
) -> Meeting {
    let turn = a.normal().angle(b.normal());
    let turn = turn.min(core::f64::consts::PI - turn);
    if turn <= tol.angular().max(tol.confusion() / reach) {
        // Parallel. Either the same plane or two that never meet, decided by
        // the gap between them.
        return if gap <= tol.confusion() {
            Meeting::Same
        } else {
            Meeting::Apart
        };
    }
    // The line of intersection runs along both normals' cross product, and
    // passes through the point nearest the first plane's origin that
    // satisfies both. Measured from that origin rather than from the world's:
    // the planes' own offsets from the world origin cancel to a few digits
    // when divided by the square of a small angle between them (two faces a
    // few hundredths of a milliradian apart would meet a third of a micron
    // off their true line), where the second plane's distance from a point
    // on the first is known to rounding.
    let Ok(direction) = Direction::from_cross(a.normal().vector(), b.normal().vector(), tol) else {
        return Meeting::Apart;
    };
    let (na, nb) = (a.normal().vector(), b.normal().vector());
    let dot = na.dot(nb);
    // sin² of the angle between the normals, from the cross product: one
    // minus the dot squared loses every digit of a small angle.
    let denominator = na.cross(nb).square_magnitude();
    if denominator <= 0.0 {
        return Meeting::Apart;
    }
    let origin = a.origin();
    let off = b.signed_distance_to(origin);
    let through = origin + (na * (off * dot) - nb * off) / denominator;
    Meeting::Along(vec![line_through(through, direction)])
}

/// A plane and a sphere: apart, a point of tangency, or a circle.
fn plane_sphere(plane: ogeom_math::Plane, sphere: ogeom_math::Sphere, tol: Tolerances) -> Meeting {
    let gap = plane.signed_distance_to(sphere.centre());
    let reach = gap.abs();
    if reach > sphere.radius() + tol.confusion() {
        return Meeting::Apart;
    }
    let foot = plane.project(sphere.centre());
    if (reach - sphere.radius()).abs() <= tol.confusion() {
        return Meeting::Touching(vec![foot]);
    }
    // The chord half-length: the leg of a right triangle whose hypotenuse is
    // the radius and whose other leg is the distance from the centre.
    let radius = sphere
        .radius()
        .mul_add(sphere.radius(), -(gap * gap))
        .max(0.0)
        .sqrt();
    match circle_on(foot, plane.normal(), radius, tol) {
        Some(circle) => Meeting::Along(vec![circle]),
        None => Meeting::Touching(vec![foot]),
    }
}

/// The move across a drum's axis that lays its wall on a plane, where the
/// two touch along a line to within the confusion distance: the axis
/// parallel to the plane, and its distance from the plane within the
/// confusion distance of the radius, either side, to the rounding that
/// distance is read with. `None` otherwise.
///
/// Within that distance the drum and the plane are one configuration, the
/// tangent one: the wall either side of the touching line stands off the
/// plane by no more than the drum's own depth past it, so a drum raised
/// through the plane by a hair and one lowered short of it by a hair are
/// told apart by nothing the tolerance can see. Every decision about the
/// line reads this one answer: [`surface_surface`] meets the two along the
/// one line, and a boolean computes the drum's other sections on the drum
/// moved by it, so that they end where the line does.
#[must_use]
pub fn drum_onto_plane(
    plane: &ogeom_math::Plane,
    cylinder: &ogeom_math::Cylinder,
    tol: Tolerances,
) -> Option<Vector> {
    let axis = cylinder.axis();
    if plane.normal().dot(axis.direction).abs() > tol.angular() {
        return None;
    }
    let gap = plane.signed_distance_to(axis.location);
    let r = cylinder.radius();
    // The distance is a difference of coordinates: a drum placed a
    // confusion distance off the plane reads that far to their rounding.
    let rounding = 4.0
        * f64::EPSILON
        * (axis.location.to_vector().magnitude() + plane.origin().to_vector().magnitude() + r);
    if (gap.abs() - r).abs() > tol.confusion() + rounding {
        return None;
    }
    Some(plane.normal().vector() * (r.copysign(gap) - gap))
}

/// A plane and a cylinder.
///
/// Three genuinely different answers depending on the angle between them, and
/// the whole reason a closed form is worth having: a circle, an ellipse, or a
/// pair of straight lines, each exact.
fn plane_cylinder(
    plane: ogeom_math::Plane,
    cylinder: ogeom_math::Cylinder,
    tol: Tolerances,
) -> OgeomResult<Meeting> {
    let axis = cylinder.axis();
    let along = plane.normal().dot(axis.direction);

    // The plane contains the axis direction: the section is straight lines,
    // one for each side the plane cuts, or none if it misses.
    if along.abs() <= tol.angular() {
        let gap = plane.signed_distance_to(axis.location);
        let reach = gap.abs();
        let foot = plane.project(axis.location);
        if drum_onto_plane(&plane, &cylinder, tol).is_some() {
            // Tangent along one line.
            return Ok(Meeting::Along(vec![line_through(foot, axis.direction)]));
        }
        if reach > cylinder.radius() {
            return Ok(Meeting::Apart);
        }
        // How far along the plane, from the foot of the axis, each line sits.
        let offset = cylinder
            .radius()
            .mul_add(cylinder.radius(), -(gap * gap))
            .max(0.0)
            .sqrt();
        let sideways =
            Direction::from_cross(plane.normal().vector(), axis.direction.vector(), tol)?;
        return Ok(Meeting::Along(vec![
            line_through(foot + sideways.vector() * offset, axis.direction),
            line_through(foot - sideways.vector() * offset, axis.direction),
        ]));
    }

    // Perpendicular to the axis: a circle of the cylinder's own radius.
    let centre = intersect_axis_plane(axis, plane, tol)?;
    if square_to_axis(along, tol) {
        return Ok(
            match circle_on(centre, plane.normal(), cylinder.radius(), tol) {
                Some(circle) => Meeting::Along(vec![circle]),
                None => Meeting::Apart,
            },
        );
    }

    // Oblique: an ellipse. Its minor axis is the cylinder's radius, across the
    // slope; its major is that divided by the cosine of the tilt, along it.
    let minor = cylinder.radius();
    let major = minor / along.abs();
    // The minor axis runs where the plane and a plane perpendicular to the axis
    // agree: the cross of the two normals.
    let minor_direction =
        Direction::from_cross(plane.normal().vector(), axis.direction.vector(), tol)?;
    let major_direction =
        Direction::from_cross(minor_direction.vector(), plane.normal().vector(), tol)?;
    let frame = Frame::from_axes(
        centre,
        major_direction,
        minor_direction,
        plane.normal(),
        tol,
    )?;
    Ok(Meeting::Along(vec![
        ogeom_geom::EllipseCurve::new(Ellipse::new(frame, major, minor, tol)?).into(),
    ]))
}

/// Two spheres: apart, tangent at a point, the same, or a circle.
fn sphere_sphere(a: ogeom_math::Sphere, b: ogeom_math::Sphere, tol: Tolerances) -> Meeting {
    let between = b.centre() - a.centre();
    let distance = between.magnitude();
    if distance <= tol.confusion() {
        return if (a.radius() - b.radius()).abs() <= tol.confusion() {
            Meeting::Same
        } else {
            // Concentric and different: one inside the other, never meeting.
            Meeting::Apart
        };
    }
    let (ra, rb) = (a.radius(), b.radius());
    if distance > ra + rb + tol.confusion() || distance < (ra - rb).abs() - tol.confusion() {
        return Meeting::Apart;
    }
    let Ok(direction) = Direction::new(between, tol) else {
        return Meeting::Apart;
    };
    // Where the plane of the intersection circle crosses the line of centres.
    let reach = distance.mul_add(distance, ra.mul_add(ra, -(rb * rb))) / (2.0 * distance);
    let centre = a.centre() + direction.vector() * reach;
    let squared = ra.mul_add(ra, -(reach * reach));
    if squared <= tol.confusion() * tol.confusion() {
        return Meeting::Touching(vec![centre]);
    }
    match circle_on(centre, direction, squared.max(0.0).sqrt(), tol) {
        Some(circle) => Meeting::Along(vec![circle]),
        None => Meeting::Touching(vec![centre]),
    }
}

/// Two cylinders sharing an axis.
///
/// The only cylinder pair with a closed form worth writing down. Two general
/// cylinders meet in a quartic space curve, which is what the marching
/// intersector is for.
fn coaxial_cylinders(
    a: ogeom_math::Cylinder,
    b: ogeom_math::Cylinder,
    tol: Tolerances,
) -> OgeomResult<Meeting> {
    if !a.axis().is_collinear(b.axis(), tol) {
        // Equal radii with intersecting axes: the one crossing whose quartic
        // factors, into the two ellipses in the axes' bisector planes, each
        // an oblique plane section the plane machinery already speaks. The
        // ellipses cross at the two points where the cylinders are tangent;
        // that is the crossing's geometry, stated exactly rather than
        // marched through.
        if (a.radius() - b.radius()).abs() <= tol.confusion() {
            let (da, db) = (a.axis().direction.vector(), b.axis().direction.vector());
            let normal = da.cross(db);
            if normal.magnitude() > tol.angular() {
                let (pa, pb) = (a.axis().location, b.axis().location);
                // Closest points of the two axis lines; coincident when the
                // axes genuinely intersect.
                let w = pb - pa;
                let dd = da.dot(db);
                let denom = dd.mul_add(-dd, 1.0);
                let s = dd.mul_add(-db.dot(w), da.dot(w)) / denom;
                let t = dd.mul_add(da.dot(w), -db.dot(w)) / denom;
                let on_a = pa + da * s;
                let on_b = pb + db * t;
                if on_a.distance(on_b) <= tol.confusion() {
                    let centre = on_a;
                    let mut curves = Vec::new();
                    for m in [da - db, da + db] {
                        if m.magnitude() <= tol.angular() {
                            continue;
                        }
                        let plane =
                            ogeom_math::Plane::through(centre, ogeom_math::Direction::new(m, tol)?);
                        if let Meeting::Along(mut found) = plane_cylinder(plane, a, tol)? {
                            curves.append(&mut found);
                        }
                    }
                    if !curves.is_empty() {
                        return Ok(Meeting::Along(curves));
                    }
                }
            }
        }
        ogeom_bail!(
            NotDone,
            "two cylinders that do not share an axis meet in a quartic space \
             curve, which needs the general marching intersector"
        );
    }
    Ok(if (a.radius() - b.radius()).abs() <= tol.confusion() {
        Meeting::Same
    } else {
        // Same axis, different radii: one inside the other, touching nowhere.
        Meeting::Apart
    })
}

/// A cylinder and a sphere: the circles of a sphere centred on the axis, or
/// a sphere off the axis that stands clear of the cylinder or touches it
/// at one point.
fn cylinder_sphere(
    drum: &ogeom_geom::CylinderSurface,
    sphere: ogeom_math::Sphere,
    tol: Tolerances,
) -> OgeomResult<Meeting> {
    let cylinder = drum.cylinder();
    if cylinder.axis().distance_to(sphere.centre()) <= tol.confusion() {
        return coaxial_cylinder_sphere(cylinder, sphere, tol);
    }
    match sphere_beside_cylinder(drum, sphere, tol) {
        Some(meeting) => Ok(meeting),
        None => ogeom_bail!(
            NotDone,
            "a sphere off a cylinder's axis and crossing it meets it in a \
             quartic space curve, which needs the general marching intersector"
        ),
    }
}

/// A sphere off a cylinder's axis, where it does not cross the cylinder:
/// inside or outside it and clear, or resting against its wall from inside
/// or outside at one point. `None` where it crosses.
///
/// A sphere whose centre stands `d` off the axis reaches from `d - ρ` to
/// `d + ρ` of it, and the cylinder's radius against those two is the whole
/// story: within the confusion distance of either, the sphere touches the
/// wall at the point of it nearest or furthest from the axis, and the
/// surfaces part on every side of it, by `2d` across the axis from an
/// inner touch, which is past the confusion distance since the centre is
/// off the axis by more. A touch beyond the drum's height touches nothing.
fn sphere_beside_cylinder(
    drum: &ogeom_geom::CylinderSurface,
    sphere: ogeom_math::Sphere,
    tol: Tolerances,
) -> Option<Meeting> {
    let cylinder = drum.cylinder();
    let axis = cylinder.axis();
    let (centre, radius) = (sphere.centre(), sphere.radius());
    let outward = centre - axis.project(centre);
    let off = outward.magnitude();
    let outward = Direction::new(outward, tol).ok()?;
    let r = cylinder.radius();
    // How far the sphere stands clear of the wall from inside, and from
    // outside.
    let inner = r - (off + radius);
    let outer = (off - radius) - r;
    if inner > tol.confusion() || outer > tol.confusion() {
        return Some(Meeting::Apart);
    }
    let touch = if inner.abs() <= tol.confusion() {
        centre + outward.vector() * radius
    } else if outer.abs() <= tol.confusion() {
        centre - outward.vector() * radius
    } else {
        return None;
    };
    let (h0, h1) = ogeom_geom::Surface::domain(drum).1;
    let height = (touch - axis.location).dot(axis.direction.vector());
    Some(
        if height < h0.min(h1) - tol.confusion() || height > h0.max(h1) + tol.confusion() {
            Meeting::Apart
        } else {
            Meeting::Touching(vec![touch])
        },
    )
}

/// A cylinder and a sphere whose centre is on the cylinder's axis.
fn coaxial_cylinder_sphere(
    cylinder: ogeom_math::Cylinder,
    sphere: ogeom_math::Sphere,
    tol: Tolerances,
) -> OgeomResult<Meeting> {
    let axis = cylinder.axis();
    let (r, radius) = (cylinder.radius(), sphere.radius());
    if r > radius + tol.confusion() {
        return Ok(Meeting::Apart);
    }
    if (r - radius).abs() <= tol.confusion() {
        // The sphere's equator lies on the cylinder, and they are tangent
        // along it rather than crossing.
        let centre = sphere.centre();
        return about_one_axis(
            circle_on(centre, axis.direction, r, tol)
                .into_iter()
                .collect(),
            axis,
            Meridian::Line(0.0),
            None,
            tol,
        );
    }
    // Two circles, symmetric about the sphere's centre.
    let reach = radius.mul_add(radius, -(r * r)).max(0.0).sqrt();
    let mut out = Vec::with_capacity(2);
    for side in [reach, -reach] {
        let centre = sphere.centre() + axis.direction.vector() * side;
        if let Some(circle) = circle_on(centre, axis.direction, r, tol) {
            out.push(circle);
        }
    }
    about_one_axis(out, axis, Meridian::Line(0.0), None, tol)
}

/// A plane perpendicular to a torus's axis: apart, one tangent circle, or two
/// parallels. A plane through the axis: two meridians.
///
/// Those are the plane/torus configurations with a closed form worth the
/// name: an oblique plane, or one parallel to the axis and off it, crossing
/// a torus meets it in a quartic (with Villarceau's circles at exactly one
/// magic tilt), and that is the marching intersector's business; one that
/// does not cross it is clear of it or rests on it at one point
/// ([`plane_beside_torus`]). A plane through the axis often holds the
/// torus's seam, and a fitted section there never meets the seam's own
/// vertices. The blend machinery lives on this case:
/// a rolling ball's toroidal envelope is tangent to the plane it rolls on
/// along a circle, and that tangency must be *reported as the circle it is*,
/// the way a tangent plane reports its line on a cylinder; a tangential
/// answer with no curve in it would send the boolean above into a refusal.
fn axial_plane_torus(
    plane: ogeom_math::Plane,
    torus: ogeom_math::Torus,
    tol: Tolerances,
) -> OgeomResult<Meeting> {
    let axis = torus.axis();
    let along = plane.normal().dot(axis.direction);
    if along.abs() <= tol.angular()
        && plane.signed_distance_to(axis.location).abs() <= tol.confusion()
    {
        return Ok(meridians(plane, torus, tol));
    }
    if !square_to_axis(along, tol) {
        if let Some(meeting) = plane_beside_torus(plane, torus, along, tol) {
            return Ok(meeting);
        }
        ogeom_bail!(
            NotDone,
            "a plane oblique to a torus's axis, or parallel to it and off it, \
             crossing it meets it in a quartic, which needs the general \
             marching intersector"
        );
    }
    // The plane's height above the tube's centre plane.
    let height = -plane.signed_distance_to(axis.location) * along.signum();
    let minor = torus.minor_radius();
    if height.abs() > minor + tol.confusion() {
        return Ok(Meeting::Apart);
    }
    let centre = axis.location + axis.direction.vector() * height;
    if (height.abs() - minor).abs() <= tol.confusion() {
        // Tangent along the parallel at the tube's top or bottom.
        return Ok(
            match circle_on(centre, axis.direction, torus.major_radius(), tol) {
                Some(circle) => Meeting::Along(vec![circle]),
                None => Meeting::Apart,
            },
        );
    }
    // Two parallels, one either side of the tube. A spindle's tube swallows
    // the axis, and its inner parallel then lies on the tube's other half,
    // past the axis: the same circle, at the radius's size.
    let spread = minor.mul_add(minor, -(height * height)).max(0.0).sqrt();
    let circles: Vec<Curve> = [
        torus.major_radius() + spread,
        (torus.major_radius() - spread).abs(),
    ]
    .into_iter()
    .filter_map(|radius| circle_on(centre, axis.direction, radius, tol))
    .collect();
    Ok(if circles.is_empty() {
        Meeting::Apart
    } else {
        Meeting::Along(circles)
    })
}

/// A plane not square to a torus's axis, where it does not cross the torus:
/// clear of it, or resting against it at one point. `None` where it crosses,
/// or where it lies so nearly square that the whole parallel it rests on is
/// within the confusion distance of it.
///
/// The torus is its centre circle swept by a ball of the minor radius, so
/// along the plane's normal `n` it reaches `R·s + r` either side of its
/// centre, `s` being the sine of the normal's angle to the axis. That reach
/// is attained at one point, on the tube's outer side under the normal's
/// turn about the axis. Within the confusion distance of it, the plane
/// touches there. Every other point stands further off the plane, by up to
/// `2·R·s` across the axis, so the touch is isolated once that is past the
/// confusion distance; short of it the plane lies along the parallel, which
/// is the march's business.
fn plane_beside_torus(
    plane: ogeom_math::Plane,
    torus: ogeom_math::Torus,
    along: f64,
    tol: Tolerances,
) -> Option<Meeting> {
    let axis = torus.axis();
    let normal = plane.normal().vector();
    let across = normal - axis.direction.vector() * along;
    let sine = across.magnitude();
    let (major, minor) = (torus.major_radius(), torus.minor_radius());
    if 2.0 * major * sine <= tol.confusion() {
        return None;
    }
    let reach = major.mul_add(sine, minor);
    // How far the torus's centre stands off the plane, and how far the
    // torus stands clear of it.
    let offset = plane.signed_distance_to(axis.location);
    let gap = offset.abs() - reach;
    if gap > tol.confusion() {
        return Some(Meeting::Apart);
    }
    if gap.abs() > tol.confusion() {
        return None;
    }
    // Towards the plane: against the normal from a centre on its positive
    // side.
    let toward = -offset.signum();
    let touch = axis.location + (across * (major / sine) + normal * minor) * toward;
    Some(Meeting::Touching(vec![touch]))
}

/// A plane through a torus's axis: the two tube circles either side of the
/// axis, each starting on the outer equator as the torus's own meridians
/// do, so a section lying on the torus's seam starts where the seam does.
fn meridians(plane: ogeom_math::Plane, torus: ogeom_math::Torus, tol: Tolerances) -> Meeting {
    let axis = torus.axis();
    let normal = plane.normal();
    let Ok(out) = Direction::from_cross(axis.direction.vector(), normal.vector(), tol) else {
        return Meeting::Apart;
    };
    let circles: Vec<Curve> = [out.vector(), -out.vector()]
        .into_iter()
        .filter_map(|radial| {
            let centre = axis.location + radial * torus.major_radius();
            let x = Direction::new(radial, tol).ok()?;
            let frame = Frame::new(centre, normal, x, tol).ok()?;
            let circle = Circle::new(frame, torus.minor_radius(), tol).ok()?;
            Some(ogeom_geom::CircleCurve::new(circle).into())
        })
        .collect();
    Meeting::Along(circles)
}

/// A cylinder sharing a torus's axis: apart, one tangent circle, or two
/// parallels at mirrored heights.
fn coaxial_cylinder_torus(
    cylinder: ogeom_math::Cylinder,
    torus: ogeom_math::Torus,
    tol: Tolerances,
) -> OgeomResult<Meeting> {
    if !cylinder.axis().is_collinear(torus.axis(), tol) {
        ogeom_bail!(
            NotDone,
            "a cylinder off a torus's axis meets it in a quartic space curve, \
             which needs the general marching intersector"
        );
    }
    let axis = torus.axis();
    let minor = torus.minor_radius();
    // In a meridian plane the tube is two circles, centred the major radius
    // either side of the axis; the far one reaches this side only on a
    // spindle, whose tube swallows the axis. The cylinder's line meets each
    // it reaches: tangent at the tube's equator, or at mirrored heights.
    let mut heights: Vec<f64> = Vec::new();
    for reach in [
        (cylinder.radius() - torus.major_radius()).abs(),
        cylinder.radius() + torus.major_radius(),
    ] {
        if reach > minor + tol.confusion() {
            continue;
        }
        if (reach - minor).abs() <= tol.confusion() {
            heights.push(0.0);
            continue;
        }
        let rise = minor.mul_add(minor, -(reach * reach)).max(0.0).sqrt();
        heights.extend([rise, -rise]);
    }
    let mut kept: Vec<f64> = Vec::new();
    for height in heights {
        if kept.iter().all(|k| (k - height).abs() > tol.confusion()) {
            kept.push(height);
        }
    }
    let circles: Vec<Curve> = kept
        .into_iter()
        .filter_map(|height| {
            circle_on(
                axis.location + axis.direction.vector() * height,
                axis.direction,
                cylinder.radius(),
                tol,
            )
        })
        .collect();
    about_one_axis(circles, cylinder.axis(), Meridian::Line(0.0), None, tol)
}

/// A plane square to a cone's axis: the parallel at that height, or the apex.
///
/// The perpendicular slice is the configuration the rebuilds lean on (a
/// drafted wall's cap, a chamfer cone against the face it melts into), and
/// the answer is a circle framed on the cone's own frame, so a caller
/// re-deriving an edge finds its parameters where the old ones were. An
/// oblique plane meets a cone in a conic ([`conic_of`]).
fn plane_cone(
    plane: ogeom_math::Plane,
    cone: ogeom_math::Cone,
    heights: (f64, f64),
    tol: Tolerances,
) -> OgeomResult<Meeting> {
    let axis = cone.axis();
    let along = plane.normal().dot(axis.direction);
    if !square_to_axis(along, tol) && plane.signed_distance_to(cone.apex()).abs() <= tol.confusion()
    {
        return Ok(rulings_in(plane, &cone, heights, tol));
    }
    if !square_to_axis(along, tol) {
        return conic_of(plane, &cone, heights, tol);
    }
    // The plane's height along the axis, from the cone frame's origin.
    let height = -plane.signed_distance_to(axis.location) * along.signum();
    let radius = cone.radius_at(height);
    if radius.abs() <= tol.confusion() {
        // The plane passes through the apex, where the parallel has no
        // length: a touch, not a curve.
        return Ok(Meeting::Touching(vec![cone.apex()]));
    }
    // Past the apex, on the far nappe, the radius runs negative: the
    // parallel is the circle of its size, which the chart places half a
    // turn round.
    let centre = axis.location + axis.direction.vector() * height;
    Ok(match cone_parallel(&cone, centre, radius.abs(), tol) {
        Some(circle) => Meeting::Along(vec![circle]),
        None => Meeting::Apart,
    })
}

/// An oblique plane clear of a cone's apex: the conic it cuts, exactly.
///
/// In the plane's own frame (`e2` the axis's direction within the plane,
/// `e1` across it, the apex standing `k` off the plane along its normal)
/// the cone `((p - apex) . a)^2 = |p - apex|^2 cos^2(alpha)` reads
/// `C u^2 + D v^2 - 2 k c1 c2 v + (C - c1^2) k^2 = 0`, with `C = cos^2(alpha)`,
/// `c1 = a . n`, `c2 = a . e2` and `D = c1^2 - sin^2(alpha)`: an ellipse
/// where the plane is steeper to the axis than the cone's wall (`D > 0`),
/// a hyperbola where it is shallower, one branch on each nappe, and a
/// parabola where it runs parallel to a ruling. Only what lies on the
/// nappe the cone's window reaches is stated, the open conics over a span
/// that carries them past the window's far end.
fn conic_of(
    plane: ogeom_math::Plane,
    cone: &ogeom_math::Cone,
    heights: (f64, f64),
    tol: Tolerances,
) -> OgeomResult<Meeting> {
    let a = cone.axis().direction.vector();
    let n = plane.normal().vector();
    let apex = cone.apex();
    let half = cone.half_angle().abs();
    let (sin, cos) = half.sin_cos();
    let c1 = a.dot(n);
    let Ok(e2) = Direction::new(a - n * c1, tol) else {
        return Ok(Meeting::Apart);
    };
    let e2 = e2.vector();
    let e1 = n.cross(e2);
    let c2 = a.dot(e2);
    let k = (plane.project(apex) - apex).dot(n);
    let foot = apex + n * k;
    let big_c = cos * cos;
    let d = c1.mul_add(c1, -(sin * sin));
    // Which nappes the window holds: heights measured from the apex along
    // the axis.
    let apex_height = cone.frame().to_local(apex).z;
    let (lo, hi) = (
        heights.0.min(heights.1) - apex_height,
        heights.0.max(heights.1) - apex_height,
    );
    let reach = lo.abs().max(hi.abs());
    let on_window_nappe = |p: Point| {
        let h = (p - apex).dot(a);
        (h >= 0.0 && hi > tol.confusion()) || (h <= 0.0 && lo < -tol.confusion())
    };
    if !reach.is_finite() {
        ogeom_bail!(NotDone, "an unbounded cone window carries no conic span");
    }
    // A span over which an open conic's points climb past the window's far
    // end, both ways.
    let span = |at: &dyn Fn(f64) -> Point| -> f64 {
        let mut t = 1.0_f64;
        for _ in 0..64 {
            let far = [at(t), at(-t)]
                .iter()
                .all(|p| (*p - apex).dot(a).abs() > reach + tol.confusion());
            if far {
                break;
            }
            t *= 2.0;
        }
        t
    };
    let frame = |origin: Point, x: Vector| -> OgeomResult<Frame> {
        let x = Direction::new(x, tol)?;
        Frame::new(origin, Direction::new(n, tol)?, x, tol)
    };
    let mut out: Vec<Curve> = Vec::new();
    if d.abs() <= 1e-9 {
        // Parallel to a ruling: v = q u^2 + v_apex in the plane.
        let q = big_c / (2.0 * k * c1 * c2);
        if !q.is_finite() {
            return Ok(Meeting::Apart);
        }
        let v_apex = (big_c - c1 * c1) * k / (2.0 * c1 * c2);
        let vertex = foot + e2 * v_apex;
        if !on_window_nappe(vertex) {
            return Ok(Meeting::Apart);
        }
        let opening = if q > 0.0 { e2 } else { -e2 };
        let parabola =
            ogeom_math::Parabola::new(frame(vertex, opening)?, 1.0 / (4.0 * q.abs()), tol)?;
        let extent = span(&|t| ogeom_math::elementary::parabola_at(&parabola, t).point);
        out.push(ogeom_geom::ParabolaCurve::new(parabola, extent)?.into());
        return Ok(Meeting::Along(out));
    }
    let v0 = k * c1 * c2 / d;
    let r = d * v0 * v0 - (big_c - c1 * c1) * k * k;
    let centre = foot + e2 * v0;
    if d > 0.0 {
        if r <= tol.confusion() * tol.confusion() {
            return Ok(Meeting::Apart);
        }
        let (along_u, along_v) = ((r / big_c).sqrt(), (r / d).sqrt());
        if !on_window_nappe(centre + e2 * along_v) {
            return Ok(Meeting::Apart);
        }
        let ellipse = if along_v >= along_u {
            Ellipse::new(frame(centre, e2)?, along_v, along_u, tol)?
        } else {
            Ellipse::new(frame(centre, e1)?, along_u, along_v, tol)?
        };
        out.push(ogeom_geom::EllipseCurve::new(ellipse).into());
        return Ok(Meeting::Along(out));
    }
    // A hyperbola: its branches open along e1 where r > 0, along e2 where
    // r < 0, one on each nappe.
    let (major_dir, major, minor) = if r > 0.0 {
        (e1, (r / big_c).sqrt(), (r / -d).sqrt())
    } else {
        (e2, (-r / -d).sqrt(), (-r / big_c).sqrt())
    };
    if !(major > tol.confusion() && minor > tol.confusion()) {
        return Ok(Meeting::Touching(vec![apex]));
    }
    for toward in [major_dir, -major_dir] {
        if !on_window_nappe(centre + toward * major) {
            continue;
        }
        let hyperbola = ogeom_math::Hyperbola::new(frame(centre, toward)?, major, minor, tol)?;
        let extent = span(&|t| ogeom_math::elementary::hyperbola_at(&hyperbola, t).point);
        out.push(ogeom_geom::HyperbolaCurve::new(hyperbola, extent)?.into());
    }
    Ok(if out.is_empty() {
        Meeting::Apart
    } else {
        Meeting::Along(out)
    })
}

/// A cone surface's window along its axis.
fn heights(cone: &ogeom_geom::ConeSurface) -> (f64, f64) {
    ogeom_geom::Surface::domain(cone).1
}

/// A plane through a cone's apex: the rulings it holds. A plane steeper
/// than the cone holds two, one tangent to it holds the one it touches
/// along, and one shallower meets the cone at the apex alone. Each ruling
/// is stated over the cone's window of `heights`, one segment for each
/// nappe the window reaches.
fn rulings_in(
    plane: ogeom_math::Plane,
    cone: &ogeom_math::Cone,
    heights: (f64, f64),
    tol: Tolerances,
) -> Meeting {
    let apex = cone.apex();
    let apex_height = cone.frame().to_local(apex).z;
    // A ruling from the apex along `direction`, cut to the window: the
    // stretch on each side of the apex the window holds.
    let stated = |direction: Direction| -> Vec<Curve> {
        let climb = direction.vector().dot(cone.axis().direction.vector());
        if climb.abs() <= tol.angular() {
            return Vec::new();
        }
        let (lo, hi) = (heights.0.min(heights.1), heights.0.max(heights.1));
        let mut out = Vec::new();
        for (from, to) in [(lo.max(apex_height), hi), (lo, hi.min(apex_height))] {
            if !(from.is_finite() && to.is_finite()) || to - from <= tol.confusion() {
                continue;
            }
            let (a, b) = ((from - apex_height) / climb, (to - apex_height) / climb);
            if let Ok(line) = ogeom_geom::LineCurve::over(
                ogeom_math::Axis::new(apex, direction),
                a.min(b),
                a.max(b),
            ) {
                out.push(line.into());
            }
        }
        out
    };
    let a = cone.axis().direction.vector();
    let n = plane.normal().vector();
    let half = cone.half_angle().abs();
    let across = n.dot(a);
    // How far the plane leans off tangency: tangent planes make the cone's
    // half angle with the axis's perpendicular.
    let lean = across.abs().clamp(0.0, 1.0).asin() - half;
    if lean.abs() <= 1e-10 {
        // The ruling the plane touches along: the plane's own direction
        // nearest the axis.
        let toward = a - n * across;
        return match Direction::new(toward, tol).map(stated) {
            Ok(lines) if !lines.is_empty() => Meeting::Along(lines),
            _ => Meeting::Touching(vec![apex]),
        };
    }
    if lean > 0.0 {
        return Meeting::Touching(vec![apex]);
    }
    // Two rulings: a direction `cos a + sin (cos t e + sin t f)` lies in the
    // plane where `cos t` takes the value below.
    let side = n - a * across;
    let Ok(e) = Direction::new(side, tol) else {
        return Meeting::Touching(vec![apex]);
    };
    let e = e.vector();
    let f = a.cross(e);
    let (sin, cos) = half.sin_cos();
    let k = (-across * cos / (side.magnitude() * sin)).clamp(-1.0, 1.0);
    let s = (1.0 - k * k).max(0.0).sqrt();
    let lines: Vec<Curve> = [s, -s]
        .into_iter()
        .filter_map(|t| {
            let d = a * cos + (e * k + f * t) * sin;
            Direction::new(d, tol).ok()
        })
        .flat_map(stated)
        .collect();
    if lines.is_empty() {
        Meeting::Touching(vec![apex])
    } else {
        Meeting::Along(lines)
    }
}

/// A cylinder sharing a cone's axis: the parallels where the slant crosses
/// the cylinder's radius, one on each nappe.
///
/// The radius function is linear in height, so it reaches the cylinder's
/// radius once on the chart's own nappe and once on the far one, past the
/// apex, where it runs negative; each crossing is a parallel, and the chart
/// places the far one half a turn round. A cone face stopping short of its
/// apex keeps only the near one: the far one's image lies outside its
/// window.
fn coaxial_cylinder_cone(
    cylinder: ogeom_math::Cylinder,
    cone: ogeom_math::Cone,
    window: (f64, f64),
    tol: Tolerances,
) -> OgeomResult<Meeting> {
    if !cylinder.axis().is_collinear(cone.axis(), tol) {
        ogeom_bail!(
            NotDone,
            "a cylinder off a cone's axis meets it in a curve only the \
             general marching intersector can trace"
        );
    }
    let axis = cone.axis();
    let slope = cone.half_angle().tan();
    let circles: Vec<Curve> = [cylinder.radius(), -cylinder.radius()]
        .into_iter()
        .filter_map(|radius| {
            let height = (radius - cone.reference_radius()) / slope;
            cone_parallel(
                &cone,
                axis.location + axis.direction.vector() * height,
                cylinder.radius(),
                tol,
            )
        })
        .collect();
    // The cylinder's meridian is the axis's parallel, the cone's leans its
    // half angle off it: at `s` along the cone's from a crossing the two
    // stand `s sin(a)` apart.
    let crossing = cone.half_angle().sin().abs();
    let reach = |_: f64, _: f64, budget: f64| (crossing > 0.0).then_some(budget / crossing);
    about_one_axis(
        circles,
        cylinder.axis(),
        Meridian::Line(0.0),
        Some(Window {
            cone: &cone,
            heights: window,
            reach: &reach,
        }),
        tol,
    )
}

/// Two cones sharing an axis: the same surface, the shared apex, or the
/// parallel where the slants cross.
///
/// In height and radius coordinates along the shared axis each cone is a line,
/// and the crossing is one linear equation; the parallel there is a circle
/// unless it lands on the apex, which is a touch.
fn coaxial_cones(
    a: ogeom_math::Cone,
    b: ogeom_math::Cone,
    window: (f64, f64),
    tol: Tolerances,
) -> OgeomResult<Meeting> {
    if !a.axis().is_collinear(b.axis(), tol) {
        ogeom_bail!(
            NotDone,
            "two cones that do not share an axis meet in a curve only the \
             general marching intersector can trace"
        );
    }
    let axis = a.axis();
    // Both radius functions expressed against `a`'s height origin and
    // sense: `b`'s height runs against `a`'s where its axis points the
    // other way, and its slope reads negated.
    let sense = axis.direction.dot(b.axis().direction).signum();
    let lift = (b.axis().location - a.axis().location).dot(axis.direction.vector());
    let (slope_a, slope_b) = (a.half_angle().tan(), sense * b.half_angle().tan());
    let (ref_a, ref_b) = (
        a.reference_radius(),
        slope_b.mul_add(-lift, b.reference_radius()),
    );
    // A radius line and its negative are one cone, the far nappe's
    // radius running negative.
    if ((slope_a - slope_b).abs() <= tol.angular() && (ref_a - ref_b).abs() <= tol.confusion())
        || ((slope_a + slope_b).abs() <= tol.angular() && (ref_a + ref_b).abs() <= tol.confusion())
    {
        return Ok(Meeting::Same);
    }
    // Where the radius lines cross, on the same nappes or (one radius the
    // other's negative) on opposite ones, past an apex: each crossing is a
    // parallel, or a shared apex where the radius there is zero.
    // Each crossing with the angle the radius lines cross at there.
    let lean_b = sense * b.half_angle();
    let mut crossings: Vec<(f64, f64)> = Vec::new();
    if (slope_a - slope_b).abs() > tol.angular() {
        crossings.push((
            (ref_b - ref_a) / (slope_a - slope_b),
            (a.half_angle() - lean_b).sin().abs(),
        ));
    }
    if (slope_a + slope_b).abs() > tol.angular() {
        crossings.push((
            -(ref_a + ref_b) / (slope_a + slope_b),
            (a.half_angle() + lean_b).sin().abs(),
        ));
    }
    let heights: Vec<f64> = crossings.iter().map(|&(height, _)| height).collect();
    let mut circles: Vec<Curve> = Vec::new();
    let mut touches: Vec<Point> = Vec::new();
    for height in heights {
        let radius = a.radius_at(height).abs();
        let centre = axis.location + axis.direction.vector() * height;
        if radius <= tol.confusion() {
            if touches.iter().all(|t| t.distance(centre) > tol.confusion()) {
                touches.push(centre);
            }
            continue;
        }
        let repeated = circles.iter().any(|c| {
            matches!(c, Curve::Circle(k) if k.circle().centre().distance(centre) <= tol.confusion())
        });
        if !repeated && let Some(circle) = cone_parallel(&a, centre, radius, tol) {
            circles.push(circle);
        }
    }
    if !circles.is_empty() {
        // At `s` along `a`'s radius line from a crossing the lines stand
        // `s sin` of the angle they cross at apart.
        let reach = |height: f64, _: f64, budget: f64| {
            let near = |&(h, _): &(f64, f64)| (h - height).abs();
            let &(_, crossing) = crossings
                .iter()
                .min_by(|x, y| near(x).total_cmp(&near(y)))?;
            (crossing > 0.0).then_some(budget / crossing)
        };
        about_one_axis(
            circles,
            b.axis(),
            Meridian::Line(b.half_angle()),
            Some(Window {
                cone: &a,
                heights: window,
                reach: &reach,
            }),
            tol,
        )
    } else if !touches.is_empty() {
        Ok(Meeting::Touching(touches))
    } else {
        Ok(Meeting::Apart)
    }
}

/// A sphere centred on a cone's axis: where the cone's radius line meets
/// the sphere's circle in a meridian plane, each meeting a parallel, or the
/// apex where it lands there. A sphere off the axis meets the cone in a
/// curve only the marcher traces.
fn axial_cone_sphere(
    cone: ogeom_math::Cone,
    window: (f64, f64),
    sphere: ogeom_math::Sphere,
    tol: Tolerances,
) -> OgeomResult<Meeting> {
    let axis = cone.axis();
    if axis.distance_to(sphere.centre()) > tol.confusion() {
        ogeom_bail!(
            NotDone,
            "a sphere off a cone's axis meets it in a curve only the general \
             marching intersector can trace"
        );
    }
    let lift = (sphere.centre() - axis.location).dot(axis.direction.vector());
    cone_meets_profile(
        &cone,
        window,
        &[(ogeom_math::Point2::new(0.0, lift), sphere.radius())],
        ogeom_math::Axis::new(sphere.centre(), axis.direction),
        tol,
    )
}

/// A torus sharing a cone's axis: where the cone's radius line meets the
/// tube's circles in a meridian plane, each meeting a parallel.
fn coaxial_cone_torus(
    cone: ogeom_math::Cone,
    window: (f64, f64),
    torus: ogeom_math::Torus,
    tol: Tolerances,
) -> OgeomResult<Meeting> {
    let axis = cone.axis();
    if !axis.is_collinear(torus.axis(), tol) {
        ogeom_bail!(
            NotDone,
            "a torus off a cone's axis meets it in a curve only the general \
             marching intersector can trace"
        );
    }
    let lift = (torus.axis().location - axis.location).dot(axis.direction.vector());
    let (major, minor) = (torus.major_radius(), torus.minor_radius());
    cone_meets_profile(
        &cone,
        window,
        &[
            (ogeom_math::Point2::new(major, lift), minor),
            (ogeom_math::Point2::new(-major, lift), minor),
        ],
        torus.axis(),
        tol,
    )
}

/// Where a cone meets a surface of revolution about its axis whose
/// meridian is `circles`, each a centre `(radius, height)` in the cone's
/// meridian plane and a radius, the height read along the cone's axis
/// from its location: the parallels at the points the cone's radius line
/// `r(h) = r0 + h tan(a)` meets them, or the apex where a meeting lands
/// there. `other` is that surface's axis, against which the parallels
/// are held ([`about_one_axis`]).
///
/// The full meridian plane holds the cone as the radius line and its
/// mirror across the axis, and the surface as `circles` and their mirrors;
/// the line meeting a circle's mirror is the mirror of the mirror line
/// meeting the circle, so the one line met with every circle given finds
/// every parallel, a point past the apex (a negative radius) the parallel
/// of its size on the far nappe. A line within the confusion distance of
/// tangent to a circle, counting what the axes' offset can add at the
/// foot ([`axis_error`]), touches it along the parallel at the foot.
fn cone_meets_profile(
    cone: &ogeom_math::Cone,
    window: (f64, f64),
    circles: &[(ogeom_math::Point2, f64)],
    other: ogeom_math::Axis,
    tol: Tolerances,
) -> OgeomResult<Meeting> {
    let axis = cone.axis();
    let slope = cone.half_angle().tan();
    let start = ogeom_math::Point2::new(cone.reference_radius(), 0.0);
    let run = ogeom_math::Vector2::new(slope, 1.0);
    let run = run * (1.0 / run.magnitude());
    // What the axes' offset can move a parallel of the cone at a height off
    // the surface about `other`, and the most it can anywhere in the
    // window: the bound is convex along the axis, so it is greatest at the
    // window's ends.
    let error_at = |height: f64| {
        axis_error(
            axis.location + axis.direction.vector() * height,
            cone.radius_at(height).abs(),
            axis.direction,
            other,
            Meridian::Round,
        )
    };
    let spread = error_at(window.0).max(error_at(window.1));
    let mut points: Vec<ogeom_math::Point2> = Vec::new();
    for &(centre, radius) in circles {
        let to = centre - start;
        let along = to.x.mul_add(run.x, to.y * run.y);
        let foot = start + run * along;
        let off = foot.distance(centre);
        // The line stands `gap` outside the circle at its foot, inside
        // where negative, and no nearer anywhere: each point of the line
        // is at least `off` from the circle's centre. A tangent is stated
        // only where the gap and what the axes can add at the foot stay
        // within the confusion distance together; a miss only where the
        // gap is past what the axes can close anywhere in the window; and
        // a gap between is a touch or a near miss only the marcher tells
        // apart.
        let gap = off - radius;
        let slack = error_at(foot.y);
        let found = if gap.abs() + slack <= tol.confusion() {
            vec![foot]
        } else if gap > tol.confusion() + spread {
            continue;
        } else if gap < -(tol.confusion() + slack) {
            let half = radius.mul_add(radius, -(off * off)).max(0.0).sqrt();
            vec![foot + run * half, foot - run * half]
        } else {
            ogeom_bail!(
                NotDone,
                "a cone's radius line passes {gap:.3e} from a meridian circle of a \
                 surface about an axis a rounding apart, within what the axes' \
                 offset can close: a touch or a near miss only the general \
                 marching intersector can tell apart"
            );
        };
        for p in found {
            let seen = points.iter().any(|q| {
                (q.x.abs() - p.x.abs()).abs() <= tol.confusion()
                    && (q.y - p.y).abs() <= tol.confusion()
            });
            if !seen {
                points.push(p);
            }
        }
    }
    let mut parallels: Vec<Curve> = Vec::new();
    let mut touches: Vec<Point> = Vec::new();
    for p in points {
        let centre = axis.location + axis.direction.vector() * p.y;
        if p.x.abs() <= tol.confusion() {
            touches.push(centre);
        } else if let Some(circle) = cone_parallel(cone, centre, p.x.abs(), tol) {
            parallels.push(circle);
        }
    }
    if parallels.is_empty() {
        return Ok(if touches.is_empty() {
            Meeting::Apart
        } else {
            Meeting::Touching(touches)
        });
    }
    // From the crossing at a height, along the radius line toward the
    // window (`toward` the sign of the way up the axis), to where the line
    // stands `budget` off that crossing's circle. With `u` the run's
    // component along the crossing less the circle's centre and `D` their
    // distance, the line at `s` stands `sqrt(D^2 + 2us + s^2) - R` off, a
    // convex function of `s` that is zero at the crossing: climbing (`u`
    // positive) it passes `budget` at the nearer root of
    // `s^2 + 2us + D^2 - (R + budget)^2`; falling into the circle it passes
    // `-budget` at the nearer root of `s^2 + 2us + D^2 - (R - budget)^2`,
    // and where that has none the line never goes that deep and runs on to
    // the circle's other crossing.
    let reach = |height: f64, toward: f64, budget: f64| -> Option<f64> {
        let p = ogeom_math::Point2::new(slope.mul_add(height, cone.reference_radius()), height);
        let miss = |&(c, r): &(ogeom_math::Point2, f64)| (p.distance(c) - r).abs();
        let &(c, r) = circles.iter().min_by(|x, y| miss(x).total_cmp(&miss(y)))?;
        let to = p - c;
        let u = toward * to.x.mul_add(run.x, to.y * run.y);
        let distance = to.x.hypot(to.y);
        if u > 0.0 {
            let room = (r + budget).mul_add(r + budget, -(distance * distance));
            Some(u.mul_add(u, room).max(0.0).sqrt() - u)
        } else {
            let deep = r - budget;
            if deep <= 0.0 {
                return None;
            }
            let room = u.mul_add(u, deep.mul_add(deep, -(distance * distance)));
            (room >= 0.0).then(|| -u - room.sqrt())
        }
    };
    about_one_axis(
        parallels,
        other,
        Meridian::Round,
        Some(Window {
            cone,
            heights: window,
            reach: &reach,
        }),
        tol,
    )
}

/// The meridian of the surface a parallel is held against
/// ([`about_one_axis`]), in its half plane.
#[derive(Debug, Clone, Copy)]
enum Meridian {
    /// A line leaning this angle off the axis: a cylinder's at zero, a
    /// cone's at its half angle.
    Line(f64),
    /// A circle: a sphere's, or a torus's tube.
    Round,
}

/// The cone face a closed form worked its parallels on: its window of
/// heights, and how far from a parallel the two meridians, as worked, stay
/// within a distance of each other ([`about_one_axis`]).
struct Window<'a> {
    cone: &'a ogeom_math::Cone,
    heights: (f64, f64),
    /// From the parallel at a height, along the cone's radius line toward
    /// the window (up the axis where the second argument is positive), the
    /// length to where the meridians as worked stand the third argument
    /// apart; `None` where they never do on that side.
    reach: &'a dyn Fn(f64, f64, f64) -> Option<f64>,
}

/// How far a parallel of `radius` centred at `centre`, square to `normal`,
/// can stand off the surface about `other` whose meridian is `meridian`,
/// where it lies on that surface as read off the axis it was worked on.
///
/// Against `other` through `q` at an angle `t` to `normal` in either sense,
/// every point of the parallel is within `e_r = d + r (1 - cos t)` of the
/// radius it was worked at, read from `other`, `d` the centre's distance
/// from `other`, and within `e_h = |c - q| t + r sin t` of the height, read
/// along it. Moved that far in its half plane, a point stands off a
/// meridian line leaning `a` off the axis by at most
/// `e_r cos a + e_h |sin a|`, and off a meridian circle by at most the
/// two's hypotenuse. Along an axis each of `d`, `|c - q|` and the radius
/// of a cone's parallels is convex, and so is the bound.
fn axis_error(
    centre: Point,
    radius: f64,
    normal: ogeom_math::Direction,
    other: ogeom_math::Axis,
    meridian: Meridian,
) -> f64 {
    let turn = normal.angle(other.direction);
    let turn = turn.min(core::f64::consts::PI - turn);
    let across = other.distance_to(centre) + radius * (1.0 - turn.cos());
    let along = (centre - other.location)
        .magnitude()
        .mul_add(turn, radius * turn.sin());
    match meridian {
        Meridian::Line(lean) => across.mul_add(lean.cos().abs(), along * lean.sin().abs()),
        Meridian::Round => across.hypot(along),
    }
}

/// The parallels a closed form for two surfaces about one axis found, as
/// the meeting they make, where each holds on the surface whose axis it
/// was not worked on to within the confusion distance. The pair is left
/// to the marcher where one does not.
///
/// The closed forms work on one surface's axis and read the other's
/// meridian off it: exact where the two axes are one line, and off by
/// [`axis_error`] where a placement left them a rounding apart.
/// [`Axis::is_collinear`](ogeom_math::Axis::is_collinear) at the axes'
/// locations, which each form asks first, bounds the offset there, but a
/// parallel far along the axis from both locations can stand further off.
///
/// Such a parallel outside `window`, the heights of the cone face it was
/// worked on, is left out where no meeting of the surfaces as stated can
/// reach the window from it. A point of the cone meets the other surface
/// only where, as worked, it stands within the bound of the other's
/// meridian; along the cone's radius line from the parallel to the
/// window's further end the bound is at most the greater of its values at
/// the two, by its convexity, and the window's reach
/// ([`Window::reach`]) says how far from the parallel the meridians stay
/// that close. Only a parallel further from the window than that, by more
/// than the confusion distance, is left out: every meeting near it then
/// lies outside the window, as the section leaves out every parallel
/// outside a face's window. One nearer is left to the marcher.
fn about_one_axis(
    parallels: Vec<Curve>,
    other: ogeom_math::Axis,
    meridian: Meridian,
    window: Option<Window<'_>>,
    tol: Tolerances,
) -> OgeomResult<Meeting> {
    let mut held: Vec<Curve> = Vec::with_capacity(parallels.len());
    for parallel in parallels {
        let Curve::Circle(circle) = &parallel else {
            held.push(parallel);
            continue;
        };
        let circle = circle.circle();
        let centre = circle.centre();
        let off = axis_error(centre, circle.radius(), circle.frame().z(), other, meridian);
        if off <= tol.confusion() {
            held.push(parallel);
            continue;
        }
        let beyond = window.as_ref().is_some_and(|w| {
            let (lo, hi) = (w.heights.0.min(w.heights.1), w.heights.0.max(w.heights.1));
            let height = w.cone.frame().to_local(centre).z;
            let (end, toward) = if height > hi {
                (hi, -1.0)
            } else if height < lo {
                (lo, 1.0)
            } else {
                return false;
            };
            let axis = w.cone.axis();
            let further = if toward < 0.0 { lo } else { hi };
            let at_further = axis_error(
                axis.location + axis.direction.vector() * further,
                w.cone.radius_at(further).abs(),
                axis.direction,
                other,
                meridian,
            );
            (w.reach)(height, toward, off.max(at_further))
                .is_some_and(|reach| (height - end).abs() > reach + tol.confusion())
        });
        if !beyond {
            ogeom_bail!(
                NotDone,
                "two surfaces about axes a rounding apart meet in a parallel \
                 {off:.3e} off the one it was not worked on, past the \
                 confusion distance: a curve only the general marching \
                 intersector can trace"
            );
        }
    }
    Ok(if held.is_empty() {
        Meeting::Apart
    } else {
        Meeting::Along(held)
    })
}

/// A parallel of a cone, framed on the cone's own frame so parameters carry.
fn cone_parallel(
    cone: &ogeom_math::Cone,
    centre: Point,
    radius: f64,
    tol: Tolerances,
) -> Option<Curve> {
    if radius <= tol.confusion() {
        return None;
    }
    let frame = cone.frame();
    let placed = Frame::new(centre, frame.z(), frame.x(), tol).ok()?;
    Some(ogeom_geom::CircleCurve::new(Circle::new(placed, radius, tol).ok()?).into())
}

/// Two tori sharing an axis: the same surface, apart, or circles where the
/// tube profiles cross.
///
/// In the shared meridian half-plane the two tubes are two circles, and
/// revolving their meetings gives the answer: radical-line algebra in the
/// `(distance-from-axis, height)` plane, each solution a parallel.
fn coaxial_tori(
    a: ogeom_math::Torus,
    b: ogeom_math::Torus,
    tol: Tolerances,
) -> OgeomResult<Meeting> {
    if !a.axis().is_collinear(b.axis(), tol) {
        ogeom_bail!(
            NotDone,
            "two tori that do not share an axis meet in a curve only the \
             general marching intersector can trace"
        );
    }
    let axis = a.axis();
    let lift = (b.axis().location - a.axis().location).dot(axis.direction.vector());
    if (a.major_radius() - b.major_radius()).abs() <= tol.confusion()
        && lift.abs() <= tol.confusion()
        && (a.minor_radius() - b.minor_radius()).abs() <= tol.confusion()
    {
        return Ok(Meeting::Same);
    }
    // Profile circles in a meridian plane: each tube is two circles, centred
    // its major radius either side of the axis at its height, radii the
    // minors. A spindle's far circle reaches past the axis onto this side,
    // so every pairing is met.
    let (ra, rb) = (a.minor_radius(), b.minor_radius());
    let profile_points = profile_meetings(
        &[
            (ogeom_math::Point2::new(a.major_radius(), 0.0), ra),
            (ogeom_math::Point2::new(-a.major_radius(), 0.0), ra),
        ],
        &[
            (ogeom_math::Point2::new(b.major_radius(), lift), rb),
            (ogeom_math::Point2::new(-b.major_radius(), lift), rb),
        ],
        tol,
    );
    let circles: Vec<Curve> = profile_points
        .into_iter()
        .filter_map(|p| {
            circle_on(
                axis.location + axis.direction.vector() * p.y,
                axis.direction,
                p.x,
                tol,
            )
        })
        .collect();
    about_one_axis(circles, b.axis(), Meridian::Round, None, tol)
}

/// Where circles in a meridian plane meet, on the plane's own side of the
/// axis (a positive distance from it): each meeting revolves into a
/// parallel. Every circle of `a` is met with every circle of `b`; the
/// meetings come back once each.
fn profile_meetings(
    a: &[(ogeom_math::Point2, f64)],
    b: &[(ogeom_math::Point2, f64)],
    tol: Tolerances,
) -> Vec<ogeom_math::Point2> {
    let mut points: Vec<ogeom_math::Point2> = Vec::new();
    for &(ca, ra) in a {
        for &(cb, rb) in b {
            let between = cb - ca;
            let distance = between.magnitude();
            // Concentric circles of different radii never meet; the same
            // circle is the callers' `Same`.
            if distance <= tol.confusion()
                || distance > ra + rb + tol.confusion()
                || distance < (ra - rb).abs() - tol.confusion()
            {
                continue;
            }
            let along = distance.mul_add(distance, ra.mul_add(ra, -(rb * rb))) / (2.0 * distance);
            let squared = ra.mul_add(ra, -(along * along));
            let direction = between * (1.0 / distance);
            let foot = ca + direction * along;
            let found = if squared <= tol.confusion() * tol.confusion() {
                vec![foot]
            } else {
                let offset =
                    ogeom_math::Vector2::new(-direction.y, direction.x) * squared.max(0.0).sqrt();
                vec![foot + offset, foot - offset]
            };
            for p in found {
                if p.x > tol.confusion() && points.iter().all(|q| q.distance(p) > tol.confusion()) {
                    points.push(p);
                }
            }
        }
    }
    points
}

/// A sphere centred on a torus's axis: in a meridian plane the sphere is a
/// circle on the axis and the tube two circles beside it, and each place
/// they meet revolves into a parallel; a sphere seated in the tube touches
/// it along one. A sphere off the axis meets the torus in a curve only the
/// marcher traces.
fn axial_sphere_torus(
    sphere: ogeom_math::Sphere,
    torus: ogeom_math::Torus,
    tol: Tolerances,
) -> OgeomResult<Meeting> {
    let axis = torus.axis();
    let lift = (sphere.centre() - axis.location).dot(axis.direction.vector());
    let foot = axis.location + axis.direction.vector() * lift;
    if foot.distance(sphere.centre()) > tol.confusion() {
        ogeom_bail!(
            NotDone,
            "a sphere off a torus's axis meets it in a curve only the general \
             marching intersector can trace"
        );
    }
    let tube = torus.minor_radius();
    let points = profile_meetings(
        &[(ogeom_math::Point2::new(0.0, lift), sphere.radius())],
        &[
            (ogeom_math::Point2::new(torus.major_radius(), 0.0), tube),
            (ogeom_math::Point2::new(-torus.major_radius(), 0.0), tube),
        ],
        tol,
    );
    let circles: Vec<Curve> = points
        .into_iter()
        .filter_map(|p| {
            circle_on(
                axis.location + axis.direction.vector() * p.y,
                axis.direction,
                p.x,
                tol,
            )
        })
        .collect();
    about_one_axis(
        circles,
        ogeom_math::Axis::new(sphere.centre(), axis.direction),
        Meridian::Round,
        None,
        tol,
    )
}

/// Where an axis crosses a plane.
fn intersect_axis_plane(
    axis: ogeom_math::Axis,
    plane: ogeom_math::Plane,
    tol: Tolerances,
) -> OgeomResult<Point> {
    let along = plane.normal().dot(axis.direction);
    if along.abs() <= tol.angular() {
        ogeom_bail!(Domain, "the axis runs along the plane and never crosses it");
    }
    let t = -plane.signed_distance_to(axis.location) / along;
    Ok(axis.location + axis.direction.vector() * t)
}

/// A full circle in the plane through `centre` with the given normal.
fn circle_on(centre: Point, normal: Direction, radius: f64, tol: Tolerances) -> Option<Curve> {
    if radius <= tol.confusion() {
        return None;
    }
    // Any perpendicular will do for where the parameterization starts.
    let reference = if normal.vector().cross(Vector::X).magnitude() > 0.5 {
        Vector::X
    } else {
        Vector::Y
    };
    let x = Direction::from_cross(normal.vector(), reference, tol).ok()?;
    let frame = Frame::new(centre, normal, x, tol).ok()?;
    Some(ogeom_geom::CircleCurve::new(Circle::new(frame, radius, tol).ok()?).into())
}

/// An unbounded line through a point.
fn line_through(through: Point, direction: Direction) -> Curve {
    ogeom_geom::LineCurve::new(ogeom_math::Axis::new(through, direction)).into()
}
