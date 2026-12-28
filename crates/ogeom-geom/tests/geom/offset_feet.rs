//! The foot of a point on an offset surface, on and near the axis of a
//! surface of revolution, is the closed form's. On the axis the full
//! Newton system of the foot conditions is singular (the gap along the
//! normal cancels the speed round the axis), and near it the full step
//! can climb; the foot is still found.
#![allow(clippy::unwrap_used, reason = "test code")]

use ogeom_core::Tolerances;
use ogeom_geom::{
    BSplineCurve, ConeSurface, Curve, CylinderSurface, OffsetSurface, RevolutionSurface,
    SphereSurface, SurfaceGeometry, TorusSurface, project_on_surface,
};
use ogeom_math::{
    Axis, Cone, Cylinder, Direction, Frame, KnotVector, Point, Sphere, Torus, Vector,
};

const T: Tolerances = Tolerances::millimetres();

fn offset(basis: SurfaceGeometry, d: f64) -> SurfaceGeometry {
    SurfaceGeometry::Offset(Box::new(OffsetSurface::new(basis, d).unwrap()))
}

/// The grid the STEP reader projects a vertex with.
const SAMPLES: usize = 32;

/// `surface`'s foot of each target is at the distance `want` gives it.
/// The foot is found to a tangential gap under the confusion, so its
/// distance is within that of the closed form's, however near the target.
fn feet(name: &str, surface: &SurfaceGeometry, targets: &[Point], want: impl Fn(Point) -> f64) {
    for &target in targets {
        let found = project_on_surface(surface, target, SAMPLES, T).unwrap();
        let expected = want(target);
        assert!(
            (found.distance - expected).abs() <= T.confusion(),
            "{name}: {target:?} projected to {:?} at {:e}, the closed form at {expected:e}",
            found.parameters,
            found.distance,
        );
        assert!((found.point.distance(target) - found.distance).abs() <= 1e-12);
    }
}

/// The distance from `p` to the whole cone of apex `apex`, axis `w` and
/// half-angle `a`: the cone meets the plane through its axis and `p` in
/// two lines through the apex, and a surface of revolution's nearest point
/// lies in that plane.
fn cone_distance(p: Point, apex: Point, w: Vector, a: f64) -> f64 {
    let gap = p - apex;
    let h = gap.dot(w);
    let rho = (gap - w * h).magnitude();
    let (sin, cos) = a.sin_cos();
    rho.mul_add(cos, -h * sin)
        .abs()
        .min(rho.mul_add(cos, h * sin).abs())
}

/// A frame tilted off the world's axes, right-handed.
fn tilted(origin: Point) -> Frame {
    let z = Direction::new(Vector::new(0.3, -0.2, 1.0), T).unwrap();
    Frame::new(origin, z, Direction::X, T).unwrap()
}

/// Points on the axis through `origin` along `w` at `heights`, and the
/// same moved off it by `1e-3` and `1e-6` along `across`.
fn on_and_near(origin: Point, w: Vector, across: Vector, heights: &[f64]) -> Vec<Point> {
    let mut out = Vec::new();
    for &h in heights {
        for off in [0.0, 1e-6, 1e-3] {
            out.push(origin + w * h + across * off);
        }
    }
    out
}

#[test]
fn a_point_on_or_near_the_axis_of_an_offset_cone_projects_to_the_closed_form_foot() {
    // A wall of half-angle `a` about the world's z, apex at height 6 and
    // radius 4 at 0, as the offset by -3 of the cone of reference radius 2
    // about -z whose apex stands `3 / sin a` higher: its near nappe's
    // offset lies on the wall's cone, past whose apex it runs on.
    let a = (2.0_f64 / 3.0).atan();
    let w = Vector::new(0.0, 0.0, 1.0);
    let frame = Frame::new(
        Point::new(0.0, 0.0, 6.0 + 3.0 / a.sin() - 2.0 / a.tan()),
        -Direction::Z,
        Direction::X,
        T,
    )
    .unwrap();
    let basis: SurfaceGeometry =
        ConeSurface::new(Cone::new(frame, 2.0, a, T).unwrap(), (-2.9, 20.0))
            .unwrap()
            .into();
    let wall = offset(basis, -3.0);
    let apex = Point::new(0.0, 0.0, 6.0);
    feet(
        "offset by -3",
        &wall,
        &on_and_near(
            apex,
            w,
            Vector::new(0.6, 0.8, 0.0),
            &[0.0, -0.5, -1.0, -3.0, 0.5],
        ),
        |p| cone_distance(p, apex, w, a),
    );
    // The same placed off the world's axes, the offset by -2.5.
    let frame = tilted(Point::new(1.0, -2.0, 0.5));
    let basis: SurfaceGeometry =
        ConeSurface::new(Cone::new(frame, 2.0, a, T).unwrap(), (-2.9, 20.0))
            .unwrap()
            .into();
    // On the near nappe the offset by `d` lies on the cone of the basis's
    // half-angle whose apex stands `-d / sin a` along the axis from the
    // basis's own, at `-2 / tan a`.
    let w = frame.z().vector();
    let apex = frame.origin() + w * (-2.0 / a.tan() + 2.5 / a.sin());
    feet(
        "tilted offset by -2.5",
        &offset(basis, -2.5),
        &on_and_near(apex, w, frame.x().vector(), &[0.0, 0.5, 1.0, 3.0, -0.5]),
        |p| cone_distance(p, apex, w, a),
    );
}

#[test]
fn a_point_on_or_near_the_axis_of_an_offset_ball_projects_to_the_closed_form_foot() {
    let frame = tilted(Point::new(1.0, -2.0, 0.5));
    let w = frame.z().vector();
    let ball: SurfaceGeometry = SphereSurface::new(Sphere::new(frame, 2.0, T).unwrap()).into();
    let targets = on_and_near(
        frame.origin(),
        w,
        frame.x().vector(),
        &[1.0, -1.5, 0.3, 2.6, 4.0, -1.5001, -3.0],
    );
    for d in [0.6, -0.5, 1.5] {
        feet(
            &format!("ball offset by {d}"),
            &offset(ball.clone(), d),
            &targets,
            |p| (p.distance(frame.origin()) - (2.0 + d)).abs(),
        );
    }
}

#[test]
fn a_point_on_or_near_the_axis_of_an_offset_ring_projects_to_the_closed_form_foot() {
    let frame = tilted(Point::new(1.0, -2.0, 0.5));
    let w = frame.z().vector();
    let ring: SurfaceGeometry = TorusSurface::new(Torus::new(frame, 5.0, 1.0, T).unwrap()).into();
    let targets = on_and_near(
        frame.origin(),
        w,
        frame.y().vector(),
        &[0.0, 1.0, -2.0, 0.4],
    );
    for d in [0.5, -0.4] {
        // The nearest point of the tube's centre circle is the one in the
        // target's meridian, at its own height.
        feet(
            &format!("ring offset by {d}"),
            &offset(ring.clone(), d),
            &targets,
            |p| {
                let gap = p - frame.origin();
                let h = gap.dot(w);
                let rho = (gap - w * h).magnitude();
                ((rho - 5.0).hypot(h) - (1.0 + d)).abs()
            },
        );
    }
}

#[test]
fn a_point_on_or_near_the_axis_of_an_offset_drum_projects_to_the_closed_form_foot() {
    let frame = tilted(Point::new(1.0, -2.0, 0.5));
    let w = frame.z().vector();
    let drum: SurfaceGeometry =
        CylinderSurface::new(Cylinder::new(frame, 1.5, T).unwrap(), (-0.5, 5.5))
            .unwrap()
            .into();
    let targets = on_and_near(frame.origin(), w, frame.x().vector(), &[0.0, 2.0, 5.0]);
    for d in [0.5, -0.4] {
        feet(
            &format!("drum offset by {d}"),
            &offset(drum.clone(), d),
            &targets,
            |p| {
                let gap = p - frame.origin();
                let rho = (gap - w * gap.dot(w)).magnitude();
                (1.5 + d - rho).abs()
            },
        );
    }
}

#[test]
fn a_point_on_or_near_the_axis_of_an_offset_spline_revolution_projects_to_the_closed_form_foot() {
    // A straight cubic from (2, 0, 0) to (1, 0, 3) revolved about z: a
    // frustum of the cone of half-angle `atan(1 / 3)` whose apex stands at
    // 6, with no analytic spelling of its offset. At angle 0, `Su = rho y`
    // and `Sv` leads along `(-1, 0, 3)`, so `Su x Sv` leads along
    // `(3, 0, 1)`, out from the axis: the offset by `d` is the line moved
    // `d` that way, on the cone whose apex stands at `6 + d / sin a`.
    let a = (1.0_f64 / 3.0).atan();
    let line: Vec<Point> = (0..4)
        .map(|i| {
            let t = f64::from(i) / 3.0;
            Point::new(2.0 - t, 0.0, 3.0 * t)
        })
        .collect();
    let knots = KnotVector::new(vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0], 3).unwrap();
    let profile: Curve = BSplineCurve::new(knots, line, T).unwrap().into();
    let z = Axis::new(Point::ORIGIN, Direction::Z);
    let basis: SurfaceGeometry = RevolutionSurface::over(profile, z, (0.0, core::f64::consts::TAU))
        .unwrap()
        .into();
    let w = Vector::new(0.0, 0.0, 1.0);
    // Heights whose foot on the moved line stays on the stretch the
    // profile covers.
    for (d, heights) in [(0.5, [0.0, 1.0, 2.0, 2.5]), (-0.5, [0.0, 0.5, 1.0, 2.0])] {
        let apex = Point::new(0.0, 0.0, 6.0 + d / a.sin());
        let targets = on_and_near(Point::ORIGIN, w, Vector::new(0.8, -0.6, 0.0), &heights);
        feet(
            &format!("spline revolution offset by {d}"),
            &offset(basis.clone(), d),
            &targets,
            |p| cone_distance(p, apex, w, a),
        );
    }
}
