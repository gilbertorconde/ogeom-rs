//! Sweeps that leave their profile, or reach their far end, along a
//! chosen direction, running in to the rigid sweep, measured against
//! closed forms.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom::algo::{
    Severity, check, make_box, make_cylinder, make_edge, make_face, make_polygon, make_revolution,
    make_wire_welded,
};
use ogeom::core::Tolerances;
use ogeom::geom::{BSplineCurve, CircleCurve, Curve, PlaneSurface, Surface as _, SurfaceGeometry};
use ogeom::math::{Axis, Circle, Direction, Frame, KnotVector, Plane, Point, Vector, Weighted};
use ogeom::offset::{LoftContact, LoftEnd, PipeLaw, make_sweep_surface_with_contacts};
use ogeom::topo::{Model, NodeData, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();
const PI: f64 = core::f64::consts::PI;

/// A full circle of `radius` about `normal` through `centre`.
fn circle(model: &mut Model, centre: Point, normal: Direction, x: Direction, radius: f64) -> Shape {
    let frame = Frame::new(centre, normal, x, T).unwrap();
    let circle = Circle::new(frame, radius, T).unwrap();
    make_edge(model, CircleCurve::new(circle).into(), (0.0, 2.0 * PI), T)
        .unwrap()
        .shape
}

/// The straight spine from `a` to `b`.
fn line(model: &mut Model, a: Point, b: Point) -> Shape {
    make_polygon(model, &[a, b], false, T).unwrap().shape
}

/// The sheet's faces with their surfaces.
fn faces(model: &Model, shape: &Shape) -> Vec<SurfaceGeometry> {
    explore_unique(model, shape, ShapeType::Face)
        .unwrap()
        .into_iter()
        .map(|f| {
            let NodeData::Face(d) = model.node(&f).unwrap().data() else {
                unreachable!("a face");
            };
            model.geometry().surface(d.surface).unwrap().clone()
        })
        .collect()
}

/// The one face of `all` whose surface `pick` accepts, and the others.
fn split(
    all: Vec<SurfaceGeometry>,
    pick: impl Fn(&SurfaceGeometry) -> bool,
) -> (SurfaceGeometry, Vec<SurfaceGeometry>) {
    let (picked, rest): (Vec<_>, Vec<_>) = all.into_iter().partition(|s| pick(s));
    assert_eq!(picked.len(), 1, "one face picked");
    (picked.into_iter().next().unwrap(), rest)
}

/// Parameters across a surface's chart.
fn chart(s: &SurfaceGeometry, steps: u32) -> Vec<(f64, f64)> {
    let ((u0, u1), (v0, v1)) = s.domain();
    let mut out = Vec::new();
    for i in 0..=steps {
        for j in 0..=steps {
            out.push((
                u0 + (u1 - u0) * f64::from(i) / f64::from(steps),
                v0 + (v1 - v0) * f64::from(j) / f64::from(steps),
            ));
        }
    }
    out
}

/// Parameters along one end of a surface's chart, its first `v` or last.
fn rim(s: &SurfaceGeometry, last: bool, steps: u32) -> Vec<(f64, f64)> {
    let ((u0, u1), (v0, v1)) = s.domain();
    let v = if last { v1 } else { v0 };
    (0..steps)
        .map(|i| (u0 + (u1 - u0) * f64::from(i) / f64::from(steps), v))
        .collect()
}

/// The unit disc closing a unit cylinder standing on `z = base`, its rim
/// the unit circle there.
fn disc(model: &mut Model, base: f64) -> Shape {
    let frame = Frame::new(Point::new(0.0, 0.0, base), Direction::Z, Direction::X, T).unwrap();
    let cylinder = make_cylinder(model, frame, 1.0, 1.0, T).unwrap().shape;
    explore_unique(model, &cylinder, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| {
            let NodeData::Face(d) = model.node(f).unwrap().data() else {
                return false;
            };
            let s = model.geometry().surface(d.surface).unwrap();
            let placed = f
                .transform(model.datums())
                .unwrap()
                .apply(s.point_at(0.0, 0.0, T).unwrap());
            matches!(s, SurfaceGeometry::Plane(_)) && (placed.z - base).abs() < 1e-12
        })
        .unwrap()
}

/// `check` finds nothing broken in a sheet: its shell is open, along its
/// two end sections, and nothing else.
fn sound(model: &Model, sheet: &Shape) {
    let diagnosis = check(model, sheet, T).unwrap();
    let broken = diagnosis.of(Severity::Broken);
    assert!(broken.is_empty(), "{broken:?}");
}

fn tangent(face: &Shape, magnitude: f64) -> LoftContact {
    LoftContact::Tangent {
        face: face.clone(),
        magnitude,
    }
}

fn unit(v: Vector) -> Vector {
    v / v.magnitude()
}

#[test]
fn a_sweep_tangent_to_a_disc_flares_off_its_rim_and_runs_in_to_the_cylinder() {
    // The unit circle on the disc closing a cylinder standing on z = 0,
    // swept straight down 10 and left tangent to the disc with magnitude
    // 0.2: the skin leaves the rim along the outward radius, level, as
    // the disc continued past its rim would, 0.2 x 10 = 2 long, and from
    // z = -2 down is the unit cylinder, the joining circle shared with a
    // tangent plane on both sides that is the cylinder's.
    let mut model = Model::new();
    let disc = disc(&mut model, 0.0);
    let profile = circle(&mut model, Point::ORIGIN, Direction::Z, Direction::X, 1.0);
    let spine = line(&mut model, Point::ORIGIN, Point::new(0.0, 0.0, -10.0));
    let free = LoftContact::End(LoftEnd::Free);
    let sheet = make_sweep_surface_with_contacts(
        &mut model,
        &profile,
        &spine,
        &PipeLaw::Fixed,
        &tangent(&disc, 0.2),
        &free,
        T,
    )
    .unwrap()
    .shape;
    sound(&model, &sheet);
    let (run_in, rigid) = split(faces(&model, &sheet), |s| {
        s.point_at(0.0, 0.0, T).unwrap().z.abs() < 1e-9
            || s.point_at(0.0, 1.0, T).unwrap().z.abs() < 1e-9
    });
    let ((_, _), (v0, v1)) = run_in.domain();
    let at_rim = run_in.point_at(0.0, v0, T).unwrap().z.abs() < 1e-9;
    for (u, v) in rim(&run_in, !at_rim, 32) {
        let p = run_in.point_at(u, v, T).unwrap();
        assert!(
            (p.x.hypot(p.y) - 1.0).abs() <= 1e-12 && p.z.abs() <= 1e-12,
            "{p:?}"
        );
        let n = run_in.normal_at(u, v, T).unwrap().vector();
        assert!(
            n.x.hypot(n.y) <= 1e-9,
            "the skin leans off the disc at {p:?}"
        );
        let d = run_in.d1_at(u, v, T).unwrap().1 * if at_rim { 1.0 } else { -1.0 };
        let radial = Vector::new(p.x, p.y, 0.0);
        assert!(
            (d - radial * 2.0).magnitude() <= 1e-9 / (v1 - v0),
            "the skin leaves {p:?} along {d:?}, not outwards along the radius, 2 long"
        );
    }
    // The joining circle, on the cylinder at z = -2, where the run-in's
    // tangent plane is the cylinder's: its normal radial.
    for (u, v) in rim(&run_in, at_rim, 32) {
        let p = run_in.point_at(u, v, T).unwrap();
        assert!(
            (p.x.hypot(p.y) - 1.0).abs() <= 1e-9 && (p.z + 2.0).abs() <= 1e-9,
            "{p:?}"
        );
        let n = run_in.normal_at(u, v, T).unwrap().vector();
        assert!(
            n.z.abs() <= 1e-9,
            "the run-in creases off the cylinder at {p:?}"
        );
    }
    // Inside, the run-in is the rigid sweep down the cylinder, z = -2 s
    // over its fraction s, bent by the Hermite blend s (1 - s)^2 of the
    // difference between the slope asked for, 2 out along the radius, and
    // the cylinder's own, 2 down: r(s) = 1 + 2 (s^3 - 2 s^2 + s) and
    // z(s) = -2 (2 s^2 - s^3).
    for (u, v) in chart(&run_in, 16) {
        let s = if at_rim { v - v0 } else { v1 - v } / (v1 - v0);
        let p = run_in.point_at(u, v, T).unwrap();
        let r = 1.0 + 2.0 * (s * s * s - 2.0 * s * s + s);
        let z = -2.0 * (2.0 * s * s - s * s * s);
        assert!(
            (p.x.hypot(p.y) - r).abs() <= 1e-9 && (p.z - z).abs() <= 1e-9,
            "at s = {s} the run-in is at {p:?}, not radius {r} at height {z}"
        );
    }
    assert!(!rigid.is_empty());
    for s in &rigid {
        for (u, v) in chart(s, 16) {
            let p = s.point_at(u, v, T).unwrap();
            assert!(
                (p.x.hypot(p.y) - 1.0).abs() <= 1e-9,
                "{p:?} is off the cylinder"
            );
            assert!((-10.0 - 1e-9..=-2.0 + 1e-9).contains(&p.z), "{p:?}");
        }
    }
}

#[test]
fn a_sweep_held_square_at_both_ends_of_a_straight_spine_is_the_cylinder() {
    // Square to the profile at both ends is the way the rigid sweep of a
    // circle up a straight spine already runs: the run-ins, a quarter of
    // the spine each, stay on the cylinder.
    let mut model = Model::new();
    let profile = circle(&mut model, Point::ORIGIN, Direction::Z, Direction::X, 1.0);
    let spine = line(&mut model, Point::ORIGIN, Point::new(0.0, 0.0, 8.0));
    let square = LoftContact::End(LoftEnd::Normal(0.25));
    let sheet = make_sweep_surface_with_contacts(
        &mut model,
        &profile,
        &spine,
        &PipeLaw::Fixed,
        &square,
        &square,
        T,
    )
    .unwrap()
    .shape;
    sound(&model, &sheet);
    let all = faces(&model, &sheet);
    assert_eq!(all.len(), 3, "two run-ins and the rigid sweep");
    let mut run_ins = 0;
    for s in &all {
        let ((_, _), (v0, v1)) = s.domain();
        let (z0, z1) = (
            s.point_at(0.0, v0, T).unwrap().z,
            s.point_at(0.0, v1, T).unwrap().z,
        );
        // A run-in, 2 long at either end, climbs at its slope 2 all the
        // way: z = z0 + 2 s, its derivative across 2 long and upwards.
        let run_in = (z1 - z0).abs() < 2.0 + 1e-9;
        run_ins += usize::from(run_in);
        for (u, v) in chart(s, 16) {
            let p = s.point_at(u, v, T).unwrap();
            assert!(
                (p.x.hypot(p.y) - 1.0).abs() <= 1e-9,
                "{p:?} is off the cylinder"
            );
            let n = s.normal_at(u, v, T).unwrap().vector();
            assert!(n.z.abs() <= 1e-9, "{p:?} leans off the cylinder");
            let d = s.d1_at(u, v, T).unwrap().1 * (v1 - v0);
            assert!(
                d.dot(Vector::new(0.0, 0.0, z1 - z0)) > 0.0,
                "{p:?} runs back"
            );
            if run_in {
                let fraction = (v - v0) / (v1 - v0);
                assert!((p.z - (z0 + 2.0 * fraction)).abs() <= 1e-9, "{p:?}");
                assert!((d.magnitude() - 2.0).abs() <= 1e-9, "{d:?}");
            }
        }
    }
    assert_eq!(run_ins, 2, "both run-ins read");
}

#[test]
fn a_sweep_leaving_along_a_leaning_direction_runs_in_to_the_torus() {
    // A unit circle swept round a quarter of the circle of radius 10 about
    // (10, 0, 0) in the plane z = 0, from the origin heading -y, under
    // rotation-minimizing frames: the rigid sweep is the torus of tube
    // radius 1. Leaving along a direction leaning 30 degrees off the
    // spine towards +x with magnitude 0.1, the skin leaves every point of
    // the profile along that vector times 0.1 of the spine's 5 pi, and
    // past the run-in lies on the torus.
    let mut model = Model::new();
    let frame = Frame::new(Point::new(10.0, 0.0, 0.0), Direction::Z, Direction::X, T).unwrap();
    let path = Circle::new(frame, 10.0, T).unwrap();
    let spine = make_edge(&mut model, CircleCurve::new(path).into(), (PI, 1.5 * PI), T)
        .unwrap()
        .shape;
    let profile = circle(&mut model, Point::ORIGIN, Direction::Y, Direction::X, 1.0);
    let lean = Vector::new(0.5, -(3.0f64.sqrt()) / 2.0, 0.0) * 0.1;
    let sheet = make_sweep_surface_with_contacts(
        &mut model,
        &profile,
        &spine,
        &PipeLaw::RotationMinimizing,
        &LoftContact::End(LoftEnd::Direction(lean)),
        &LoftContact::End(LoftEnd::Free),
        T,
    )
    .unwrap()
    .shape;
    sound(&model, &sheet);
    let on_profile = |p: Point| p.y.abs() < 1e-9 && (p.x.hypot(p.z) - 1.0).abs() < 1e-9;
    let (run_in, rigid) = split(faces(&model, &sheet), |s| {
        let ((_, _), (v0, v1)) = s.domain();
        on_profile(s.point_at(0.3, v0, T).unwrap()) || on_profile(s.point_at(0.3, v1, T).unwrap())
    });
    let ((_, _), (v0, v1)) = run_in.domain();
    let at_profile = on_profile(run_in.point_at(0.3, v0, T).unwrap());
    let reach = 0.1 * 5.0 * PI;
    let expected = unit(lean) * reach;
    for (u, v) in rim(&run_in, !at_profile, 32) {
        let d = run_in.d1_at(u, v, T).unwrap().1 * if at_profile { 1.0 } else { -1.0 };
        assert!(
            (d - expected).magnitude() <= 1e-9 * reach / (v1 - v0),
            "the skin leaves the profile along {d:?}, not {expected:?}"
        );
    }
    // The torus: every point one from the spine's circle.
    let tube = |p: Point| ((p.x - 10.0).hypot(p.y) - 10.0).hypot(p.z);
    assert!(!rigid.is_empty());
    for s in &rigid {
        for (u, v) in chart(s, 16) {
            let p = s.point_at(u, v, T).unwrap();
            assert!(
                (tube(p) - 1.0).abs() <= 2e-6,
                "{p:?} is {} off the torus",
                tube(p) - 1.0
            );
        }
    }
    // The joining copy: one tangent plane on both sides. The run-in and
    // the rigid sweep share the profile's parameter along it.
    let next = rigid
        .iter()
        .find(|s| {
            let ((_, _), (w0, _)) = s.domain();
            let a = s.point_at(0.3, w0, T).unwrap();
            let b = run_in
                .point_at(0.3, if at_profile { v1 } else { v0 }, T)
                .unwrap();
            a.distance(b) < 1e-9
        })
        .expect("the rigid sweep starts on the joining copy");
    let ((_, _), (w0, _)) = next.domain();
    for (u, _) in rim(&run_in, at_profile, 32) {
        let v = if at_profile { v1 } else { v0 };
        let a = run_in.normal_at(u, v, T).unwrap().vector();
        let b = next.normal_at(u, w0, T).unwrap().vector();
        assert!(
            a.cross(b).magnitude() <= 1e-9 && a.dot(b) > 0.0,
            "a crease at u = {u}"
        );
        // The torus's own normal there: from the nearest point of the
        // spine's circle out to the point.
        let p = run_in.point_at(u, v, T).unwrap();
        let out = Vector::new(p.x - 10.0, p.y, 0.0);
        let centre = Point::new(10.0, 0.0, 0.0) + out * (10.0 / out.magnitude());
        let torus = unit(p - centre);
        assert!(
            a.cross(torus).magnitude() <= 1e-5,
            "at {p:?} the run-in's normal {a:?} is not the torus's {torus:?}"
        );
    }
}

#[test]
fn a_sweep_ending_tangent_to_a_disc_runs_into_it_square_to_its_rim() {
    // The unit circle at z = 0 swept straight up 10 to the disc closing a
    // cylinder standing on z = 10: tangent to it with magnitude 0.3, the
    // skin arrives at the rim level and heading inwards along the radius,
    // 3 long.
    let mut model = Model::new();
    let disc = disc(&mut model, 10.0);
    let profile = circle(&mut model, Point::ORIGIN, Direction::Z, Direction::X, 1.0);
    let spine = line(&mut model, Point::ORIGIN, Point::new(0.0, 0.0, 10.0));
    let sheet = make_sweep_surface_with_contacts(
        &mut model,
        &profile,
        &spine,
        &PipeLaw::Fixed,
        &LoftContact::End(LoftEnd::Free),
        &tangent(&disc, 0.3),
        T,
    )
    .unwrap()
    .shape;
    sound(&model, &sheet);
    let at_top =
        |s: &SurfaceGeometry, v: f64| (s.point_at(0.0, v, T).unwrap().z - 10.0).abs() < 1e-9;
    let (run_in, _) = split(faces(&model, &sheet), |s| {
        let ((_, _), (v0, v1)) = s.domain();
        at_top(s, v0) || at_top(s, v1)
    });
    let ((_, _), (v0, v1)) = run_in.domain();
    let last = at_top(&run_in, v1);
    for (u, v) in rim(&run_in, last, 32) {
        let p = run_in.point_at(u, v, T).unwrap();
        let n = run_in.normal_at(u, v, T).unwrap().vector();
        assert!(
            n.x.hypot(n.y) <= 1e-9,
            "the skin leans off the disc at {p:?}"
        );
        let d = run_in.d1_at(u, v, T).unwrap().1 * if last { 1.0 } else { -1.0 };
        let inwards = Vector::new(-p.x, -p.y, 0.0);
        assert!(
            (d - inwards * 3.0).magnitude() <= 1e-9 / (v1 - v0),
            "the skin arrives at {p:?} along {d:?}, not inwards along the radius, 3 long"
        );
    }
}

#[test]
fn run_ins_that_fill_the_spine_or_a_bad_condition_are_refused_by_name() {
    let mut model = Model::new();
    let profile = circle(&mut model, Point::ORIGIN, Direction::Z, Direction::X, 1.0);
    let spine = line(&mut model, Point::ORIGIN, Point::new(0.0, 0.0, 8.0));
    let mut refused = |start: &LoftContact, end: &LoftContact| {
        make_sweep_surface_with_contacts(
            &mut model,
            &profile,
            &spine,
            &PipeLaw::Fixed,
            start,
            end,
            T,
        )
        .unwrap_err()
        .to_string()
    };
    let half = LoftContact::End(LoftEnd::Normal(0.5));
    let free = LoftContact::End(LoftEnd::Free);
    let message = refused(&half, &half);
    assert!(
        message.contains("leave under ten confusions of"),
        "{message}"
    );
    let message = refused(&LoftContact::End(LoftEnd::Normal(-0.1)), &free);
    assert!(message.contains("must be finite and positive"), "{message}");
    let not_a_face = tangent(&spine, 0.1);
    let message = refused(&not_a_face, &free);
    assert!(message.contains("not a face"), "{message}");
    assert!(
        message.contains("sweep") && !message.contains("loft"),
        "the sweep's refusal names the sweep: {message}"
    );
    for magnitude in [0.0, f64::NAN] {
        let message = refused(&LoftContact::End(LoftEnd::Normal(magnitude)), &free);
        assert!(message.contains("must be finite and positive"), "{message}");
    }
    let message = refused(
        &LoftContact::End(LoftEnd::Direction(Vector::new(0.0, 0.0, 0.0))),
        &free,
    );
    assert!(message.contains("must be finite and positive"), "{message}");
    // Leaning 0.1 along +x in the profile's plane: 0.8 of run-in, but the
    // skin would never leave the profile.
    let message = refused(
        &LoftContact::End(LoftEnd::Direction(Vector::new(0.1, 0.0, 0.0))),
        &free,
    );
    assert!(message.contains("lies in the section's plane"), "{message}");
    assert!(!message.contains("loft"), "{message}");
    // An end run-in of 8e-9, under ten confusions: its join would sit on
    // the far copy.
    let message = refused(&free, &LoftContact::End(LoftEnd::Normal(1e-9)));
    assert!(message.contains("under ten confusions"), "{message}");
}

/// Straight down 1 from the origin, then round a quarter of the circle
/// of radius 5 about `(5, 0, -1)` in the plane `y = 0`, to `(5, 0, -6)`.
fn down_and_bend(model: &mut Model) -> Shape {
    let straight = make_polygon(
        model,
        &[Point::ORIGIN, Point::new(0.0, 0.0, -1.0)],
        false,
        T,
    )
    .unwrap()
    .shape;
    let straight = explore_unique(model, &straight, ShapeType::Edge).unwrap()[0].clone();
    let frame = Frame::new(
        Point::new(5.0, 0.0, -1.0),
        Direction::new(Vector::new(0.0, -1.0, 0.0), T).unwrap(),
        Direction::new(Vector::new(-1.0, 0.0, 0.0), T).unwrap(),
        T,
    )
    .unwrap();
    let bend = make_edge(
        model,
        CircleCurve::new(Circle::new(frame, 5.0, T).unwrap()).into(),
        (0.0, 0.5 * PI),
        T,
    )
    .unwrap()
    .shape;
    make_wire_welded(model, &[straight, bend], 1e-9, T)
        .unwrap()
        .shape
}

#[test]
fn a_run_in_past_the_spines_first_edge_rejoins_the_rigid_sweep_on_the_next() {
    // A spine of two edges, straight down 1 from the origin and on round a
    // quarter of the circle of radius 5 about (5, 0, -1) in the plane
    // y = 0, 1 + 5 pi / 2 long. Held square at the start with magnitude
    // 0.3, the run-in runs past the straight edge into the bend, a face on
    // each, and the rigid sweep beyond is the torus of tube radius 1 about
    // the bend's circle.
    let mut model = Model::new();
    let profile = circle(&mut model, Point::ORIGIN, Direction::Z, Direction::X, 1.0);
    let spine = down_and_bend(&mut model);
    let sheet = make_sweep_surface_with_contacts(
        &mut model,
        &profile,
        &spine,
        &PipeLaw::RotationMinimizing,
        &LoftContact::End(LoftEnd::Normal(0.3)),
        &LoftContact::End(LoftEnd::Free),
        T,
    )
    .unwrap()
    .shape;
    sound(&model, &sheet);
    let all = faces(&model, &sheet);
    assert_eq!(
        all.len(),
        3,
        "the run-in, a face on each spine edge, and the rigid sweep"
    );
    // The rigid sweep ends on the copy about the bend's end, (5, 0, -6).
    let (rigid, _) = split(all, |s| {
        let ((_, _), (v0, v1)) = s.domain();
        [v0, v1].iter().any(|v| {
            let p = s.point_at(0.3, *v, T).unwrap();
            (p.distance(Point::new(5.0, 0.0, -6.0)) - 1.0).abs() < 1e-6
        })
    });
    let tube = |p: Point| ((p.x - 5.0).hypot(p.z + 1.0) - 5.0).hypot(p.y);
    for (u, v) in chart(&rigid, 16) {
        let p = rigid.point_at(u, v, T).unwrap();
        assert!(
            p.z < -1.0,
            "the rigid sweep starts past the straight edge: {p:?}"
        );
        assert!(
            (tube(p) - 1.0).abs() <= 2e-6,
            "{p:?} is {} off the torus",
            tube(p) - 1.0
        );
    }
}

/// The face on `z = 0` between the circles of radius 1 and 3 about the
/// `z` axis: the top of a ring turned from the rectangle `1 <= x <= 3`,
/// `-1 <= z <= 0`.
fn holed_plate(model: &mut Model) -> Shape {
    let corners = [
        Point::new(1.0, 0.0, -1.0),
        Point::new(3.0, 0.0, -1.0),
        Point::new(3.0, 0.0, 0.0),
        Point::new(1.0, 0.0, 0.0),
    ];
    let wire = make_polygon(model, &corners, true, T).unwrap().shape;
    let plane = Plane::through(Point::ORIGIN, Direction::Y);
    let section = make_face(model, PlaneSurface::new(plane).into(), &[wire], T)
        .unwrap()
        .shape;
    let ring = make_revolution(model, &section, Axis::Z, 2.0 * PI, T)
        .unwrap()
        .shape;
    explore_unique(model, &ring, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| {
            let NodeData::Face(d) = model.node(f).unwrap().data() else {
                return false;
            };
            let s = model.geometry().surface(d.surface).unwrap();
            let placed = f
                .transform(model.datums())
                .unwrap()
                .apply(s.point_at(0.0, 0.0, T).unwrap());
            matches!(s, SurfaceGeometry::Plane(_)) && placed.z.abs() < 1e-12
        })
        .unwrap()
}

#[test]
fn a_run_in_pinching_its_profile_through_the_axis_is_refused_by_name() {
    // The hole's rim swept straight up 10, tangent to the plate with
    // magnitude 0.7: the skin leaves the rim inwards, away from the
    // plate, 7 long. Its radius is 1 - 7 (s^3 - 2 s^2 + s), below zero
    // from s about 0.2: the slices run backwards round the axis.
    let mut model = Model::new();
    let plate = holed_plate(&mut model);
    let profile = circle(&mut model, Point::ORIGIN, Direction::Z, Direction::X, 1.0);
    let spine = line(&mut model, Point::ORIGIN, Point::new(0.0, 0.0, 10.0));
    let message = make_sweep_surface_with_contacts(
        &mut model,
        &profile,
        &spine,
        &PipeLaw::Fixed,
        &tangent(&plate, 0.7),
        &LoftContact::End(LoftEnd::Free),
        T,
    )
    .unwrap_err()
    .to_string();
    assert!(
        message.contains("runs backwards across itself") && message.contains("sweep"),
        "{message}"
    );
}

#[test]
fn a_run_in_leaving_against_its_spine_is_refused_by_name() {
    // Leaving 1 down a spine running 10 up: the run-in starts back over
    // the sweep's own surface.
    let mut model = Model::new();
    let profile = circle(&mut model, Point::ORIGIN, Direction::Z, Direction::X, 1.0);
    let spine = line(&mut model, Point::ORIGIN, Point::new(0.0, 0.0, 10.0));
    let message = make_sweep_surface_with_contacts(
        &mut model,
        &profile,
        &spine,
        &PipeLaw::Fixed,
        &LoftContact::End(LoftEnd::Direction(Vector::new(0.0, 0.0, -0.1))),
        &LoftContact::End(LoftEnd::Free),
        T,
    )
    .unwrap_err()
    .to_string();
    assert!(message.contains("runs back against its spine"), "{message}");
}

/// A U-shaped spine in the plane `y = 0`: up 10 from the origin, over the
/// half circle of `radius` about `(radius, 0, 10)`, down 10.
fn u_spine(model: &mut Model, radius: f64) -> Shape {
    u_spine_legs(model, radius, 10.0, 10.0)
}

/// A U-shaped spine in the plane `y = 0`: up `up` from the origin, over
/// the half circle of `radius` about `(radius, 0, up)`, down `down`.
fn u_spine_legs(model: &mut Model, radius: f64, up: f64, down: f64) -> Shape {
    let edge = |model: &mut Model, a: Point, b: Point| {
        let wire = line(model, a, b);
        explore_unique(model, &wire, ShapeType::Edge).unwrap()[0].clone()
    };
    let rise = up;
    let up = edge(model, Point::ORIGIN, Point::new(0.0, 0.0, rise));
    let frame = Frame::new(
        Point::new(radius, 0.0, rise),
        Direction::Y,
        Direction::new(Vector::new(-1.0, 0.0, 0.0), T).unwrap(),
        T,
    )
    .unwrap();
    let over = make_edge(
        model,
        CircleCurve::new(Circle::new(frame, radius, T).unwrap()).into(),
        (0.0, PI),
        T,
    )
    .unwrap()
    .shape;
    let down = edge(
        model,
        Point::new(2.0 * radius, 0.0, rise),
        Point::new(2.0 * radius, 0.0, rise - down),
    );
    make_wire_welded(model, &[up, over, down], 1e-9, T)
        .unwrap()
        .shape
}

#[test]
fn a_run_in_round_a_u_turn_stays_on_the_tube() {
    // Square to the profile with magnitude 0.7 round a U of radius 3, the
    // run-in 0.7 (20 + 3 pi) long runs past the first leg into the turn.
    // Square is the way the rigid sweep already leaves, so the run-in is
    // the rigid tube: every point one from the spine, the profile round
    // all the way, not pinched across the turn.
    let mut model = Model::new();
    let profile = circle(&mut model, Point::ORIGIN, Direction::Z, Direction::X, 1.0);
    let spine = u_spine(&mut model, 3.0);
    let sheet = make_sweep_surface_with_contacts(
        &mut model,
        &profile,
        &spine,
        &PipeLaw::RotationMinimizing,
        &LoftContact::End(LoftEnd::Normal(0.7)),
        &LoftContact::End(LoftEnd::Free),
        T,
    )
    .unwrap()
    .shape;
    sound(&model, &sheet);
    let from_spine = |p: Point| {
        let leg = |x: f64| {
            if (0.0..=10.0).contains(&p.z) {
                (p.x - x).hypot(p.y)
            } else {
                f64::INFINITY
            }
        };
        let turn = if p.z >= 10.0 {
            ((p.x - 3.0).hypot(p.z - 10.0) - 3.0).hypot(p.y)
        } else {
            f64::INFINITY
        };
        leg(0.0).min(leg(6.0)).min(turn)
    };
    for s in &faces(&model, &sheet) {
        for (u, v) in chart(s, 24) {
            let p = s.point_at(u, v, T).unwrap();
            assert!(
                (from_spine(p) - 1.0).abs() <= 1e-4,
                "{p:?} is {} from the spine",
                from_spine(p)
            );
        }
    }
}

#[test]
fn a_flare_reaching_the_sweeps_other_leg_is_refused_by_name() {
    // The unit circle on the disc at z = 0, swept round a U of radius 1.5
    // (its legs 3 apart, the tubes 1 apart) and left tangent to the disc
    // with magnitude 0.35: the flare, 0.35 (20 + 1.5 pi) long, reaches
    // 1 + 8.6 x 4 / 27 from the first leg at its widest, past the second
    // leg's tube. No slice folds; the walls collide.
    let mut model = Model::new();
    let disc = disc(&mut model, 0.0);
    let profile = circle(&mut model, Point::ORIGIN, Direction::Z, Direction::X, 1.0);
    let spine = u_spine(&mut model, 1.5);
    let message = make_sweep_surface_with_contacts(
        &mut model,
        &profile,
        &spine,
        &PipeLaw::RotationMinimizing,
        &tangent(&disc, 0.35),
        &LoftContact::End(LoftEnd::Free),
        T,
    )
    .unwrap_err()
    .to_string();
    assert!(message.contains("passes through itself"), "{message}");
}

#[test]
fn a_sweep_arriving_along_a_leaning_direction_meets_it_at_the_far_copy() {
    // The unit circle swept straight up 10, arriving along the direction
    // leaning 30 degrees off the spine towards +x with magnitude 0.2: the
    // skin reaches every point of the far copy along that unit vector
    // times 2, and leaves the rigid cylinder at z = 8 with the cylinder's
    // tangent plane.
    let mut model = Model::new();
    let profile = circle(&mut model, Point::ORIGIN, Direction::Z, Direction::X, 1.0);
    let spine = line(&mut model, Point::ORIGIN, Point::new(0.0, 0.0, 10.0));
    let lean = Vector::new(0.5, 0.0, 3.0f64.sqrt() / 2.0) * 0.2;
    let sheet = make_sweep_surface_with_contacts(
        &mut model,
        &profile,
        &spine,
        &PipeLaw::Fixed,
        &LoftContact::End(LoftEnd::Free),
        &LoftContact::End(LoftEnd::Direction(lean)),
        T,
    )
    .unwrap()
    .shape;
    sound(&model, &sheet);
    let at =
        |s: &SurfaceGeometry, v: f64, z: f64| (s.point_at(0.3, v, T).unwrap().z - z).abs() < 1e-9;
    let (run_in, _) = split(faces(&model, &sheet), |s| {
        let ((_, _), (v0, v1)) = s.domain();
        at(s, v0, 10.0) || at(s, v1, 10.0)
    });
    let ((_, _), (v0, v1)) = run_in.domain();
    let last = at(&run_in, v1, 10.0);
    let expected = unit(lean) * 2.0;
    for (u, v) in rim(&run_in, last, 32) {
        let d = run_in.d1_at(u, v, T).unwrap().1 * if last { 1.0 } else { -1.0 };
        assert!(
            (d - expected).magnitude() <= 1e-9 * 2.0 / (v1 - v0),
            "the skin arrives along {d:?}, not {expected:?}"
        );
    }
    for (u, v) in rim(&run_in, !last, 32) {
        let p = run_in.point_at(u, v, T).unwrap();
        assert!((p.z - 8.0).abs() <= 1e-9, "{p:?}");
        let n = run_in.normal_at(u, v, T).unwrap().vector();
        assert!(
            n.z.abs() <= 1e-9,
            "the run-in creases off the cylinder at {p:?}"
        );
    }
}

#[test]
fn a_square_swept_tangent_to_a_boxs_top_leaves_its_corners_along_the_mitre() {
    // The rim of the box's top, z = 1 over [0, 2]^2, swept straight up 10
    // and left tangent to the top with magnitude 0.1: the skin continues
    // the top outwards, level, 1 long. At each corner both walls take the
    // mitre of their outward normals, (a + b) / (1 + a . b) = a + b, so
    // they leave along the diagonal, sqrt 2 long, and meet along one
    // corner curve.
    let mut model = Model::new();
    let block = make_box(&mut model, Frame::WORLD, (2.0, 2.0, 1.0), T)
        .unwrap()
        .shape;
    let top = explore_unique(&model, &block, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| {
            let NodeData::Face(d) = model.node(f).unwrap().data() else {
                return false;
            };
            let s = model.geometry().surface(d.surface).unwrap();
            let placed = f
                .transform(model.datums())
                .unwrap()
                .apply(s.point_at(0.0, 0.0, T).unwrap());
            matches!(s, SurfaceGeometry::Plane(_)) && (placed.z - 1.0).abs() < 1e-12
        })
        .unwrap();
    let rim_points = [
        Point::new(0.0, 0.0, 1.0),
        Point::new(2.0, 0.0, 1.0),
        Point::new(2.0, 2.0, 1.0),
        Point::new(0.0, 2.0, 1.0),
    ];
    let profile = make_polygon(&mut model, &rim_points, true, T)
        .unwrap()
        .shape;
    let spine = line(
        &mut model,
        Point::new(1.0, 1.0, 1.0),
        Point::new(1.0, 1.0, 11.0),
    );
    let sheet = make_sweep_surface_with_contacts(
        &mut model,
        &profile,
        &spine,
        &PipeLaw::Fixed,
        &tangent(&top, 0.1),
        &LoftContact::End(LoftEnd::Free),
        T,
    )
    .unwrap()
    .shape;
    sound(&model, &sheet);
    let run_ins: Vec<SurfaceGeometry> = faces(&model, &sheet)
        .into_iter()
        .filter(|s| {
            let ((u0, _), (v0, v1)) = s.domain();
            [v0, v1]
                .iter()
                .any(|v| (s.point_at(u0, *v, T).unwrap().z - 1.0).abs() < 1e-9)
        })
        .collect();
    assert_eq!(run_ins.len(), 4, "a run-in per side");
    let mut corners = 0;
    for s in &run_ins {
        let ((u0, u1), (v0, v1)) = s.domain();
        let first = (s.point_at(u0, v0, T).unwrap().z - 1.0).abs() < 1e-9;
        let v = if first { v0 } else { v1 };
        for (u, v) in rim(s, !first, 32) {
            let n = s.normal_at(u, v, T).unwrap().vector();
            assert!(
                n.x.hypot(n.y) <= 1e-9,
                "the wall leans off the top at u = {u}"
            );
        }
        for u in [u0, u1] {
            let p = s.point_at(u, v, T).unwrap();
            let d = s.d1_at(u, v, T).unwrap().1 * if first { 1.0 } else { -1.0 };
            let mitre = Vector::new((p.x - 1.0).signum(), (p.y - 1.0).signum(), 0.0);
            assert!(
                (d - mitre).magnitude() <= 1e-9 / (v1 - v0),
                "at {p:?} the wall leaves along {d:?}, not the mitre {mitre:?}"
            );
            corners += 1;
        }
    }
    assert_eq!(corners, 8);
    // Adjacent walls share their corner curves: each corner curve of one
    // wall is the corner curve of another.
    let corner_curve = |s: &SurfaceGeometry, u: f64| -> Vec<Point> {
        let ((_, _), (v0, v1)) = s.domain();
        let mut out: Vec<Point> = (0..=16)
            .map(|j| {
                s.point_at(u, v0 + (v1 - v0) * f64::from(j) / 16.0, T)
                    .unwrap()
            })
            .collect();
        if out[0].z > out[16].z {
            out.reverse();
        }
        out
    };
    for (i, s) in run_ins.iter().enumerate() {
        let ((u0, u1), _) = s.domain();
        for u in [u0, u1] {
            let mine = corner_curve(s, u);
            let shared = run_ins.iter().enumerate().any(|(j, o)| {
                let ((w0, w1), _) = o.domain();
                j != i
                    && [w0, w1].iter().any(|w| {
                        corner_curve(o, *w)
                            .iter()
                            .zip(&mine)
                            .all(|(a, b)| a.distance(*b) <= 1e-9)
                    })
            });
            assert!(shared, "wall {i}'s corner at u = {u} is no other wall's");
        }
    }
}

/// Up `rise` from the origin, then a quarter of the circle of radius 2
/// toward `+x` in the plane `y = 0`, the two meeting tangent.
fn crook(model: &mut Model, rise: f64) -> Shape {
    let wire = line(model, Point::ORIGIN, Point::new(0.0, 0.0, rise));
    let up = explore_unique(model, &wire, ShapeType::Edge).unwrap()[0].clone();
    let frame = Frame::new(
        Point::new(2.0, 0.0, rise),
        Direction::Y,
        Direction::new(Vector::new(-1.0, 0.0, 0.0), T).unwrap(),
        T,
    )
    .unwrap();
    let bend = make_edge(
        model,
        CircleCurve::new(Circle::new(frame, 2.0, T).unwrap()).into(),
        (0.0, 0.5 * PI),
        T,
    )
    .unwrap()
    .shape;
    make_wire_welded(model, &[up, bend], 1e-9, T).unwrap().shape
}

/// How far `p` is from the spine [`crook`] makes with `rise`.
fn from_crook(p: Point, rise: f64) -> f64 {
    let leg = if (0.0..=rise).contains(&p.z) {
        p.x.hypot(p.y)
    } else {
        f64::INFINITY
    };
    let bend = if p.z >= rise && p.x <= 2.0 {
        ((p.x - 2.0).hypot(p.z - rise) - 2.0).hypot(p.y)
    } else {
        f64::INFINITY
    };
    leg.min(bend)
}

#[test]
fn a_run_in_leaving_the_tangent_plane_where_the_spine_starts_to_bend_is_refused_by_name() {
    // Up 0.414, then round a quarter circle of radius 2: the spine stays
    // tangent at the vertex, but its curvature jumps from 0 to 1/2, and
    // so does the rigid tube's speed across, faster on the outside of
    // the bend than on the inside. Tangent to the disc with magnitude
    // 0.5625, the run-in is 0.5625 (0.414 + pi) = 2.0 long and crosses
    // the vertex while its correction, leaving the rim outwards, has a
    // radial part: the skin either side of the vertex's copy meets at an
    // angle.
    let mut model = Model::new();
    let disc = disc(&mut model, 0.0);
    let profile = circle(&mut model, Point::ORIGIN, Direction::Z, Direction::X, 1.0);
    let spine = crook(&mut model, 0.414);
    let message = make_sweep_surface_with_contacts(
        &mut model,
        &profile,
        &spine,
        &PipeLaw::RotationMinimizing,
        &tangent(&disc, 0.5625),
        &LoftContact::End(LoftEnd::Free),
        T,
    )
    .unwrap_err()
    .to_string();
    assert!(
        message.contains("start run-in creases where it crosses the spine's vertex"),
        "{message}"
    );
}

#[test]
fn a_run_in_held_square_across_a_change_of_curvature_stays_on_the_tube() {
    // The same spine held square at the start: square is the way the
    // rigid tube leaves, so the run-in is the tube, smooth across the
    // vertex, every point one from the spine.
    let mut model = Model::new();
    let profile = circle(&mut model, Point::ORIGIN, Direction::Z, Direction::X, 1.0);
    let spine = crook(&mut model, 0.414);
    let sheet = make_sweep_surface_with_contacts(
        &mut model,
        &profile,
        &spine,
        &PipeLaw::RotationMinimizing,
        &LoftContact::End(LoftEnd::Normal(0.5625)),
        &LoftContact::End(LoftEnd::Free),
        T,
    )
    .unwrap()
    .shape;
    sound(&model, &sheet);
    for s in &faces(&model, &sheet) {
        for (u, v) in chart(s, 24) {
            let p = s.point_at(u, v, T).unwrap();
            let off = from_crook(p, 0.414) - 1.0;
            assert!(off.abs() <= 1e-4, "{p:?} is {off} off the tube");
        }
    }
}

#[test]
fn a_run_in_square_to_a_profile_takes_its_sense_from_the_spine() {
    // Up 1, over the half circle of radius 1.5, down 10: held square with
    // magnitude 0.5, the run-in, 0.5 (11 + 1.5 pi) long, joins the rigid
    // sweep on the way down, below the profile. Square means along the
    // way the spine leaves, up, not towards the joining copy; the skin is
    // the tube, every point one from the spine.
    let mut model = Model::new();
    let profile = circle(&mut model, Point::ORIGIN, Direction::Z, Direction::X, 1.0);
    let spine = u_spine_legs(&mut model, 1.5, 1.0, 10.0);
    let sheet = make_sweep_surface_with_contacts(
        &mut model,
        &profile,
        &spine,
        &PipeLaw::RotationMinimizing,
        &LoftContact::End(LoftEnd::Normal(0.5)),
        &LoftContact::End(LoftEnd::Free),
        T,
    )
    .unwrap()
    .shape;
    sound(&model, &sheet);
    let from_spine = |p: Point| {
        let up = if (0.0..=1.0).contains(&p.z) {
            p.x.hypot(p.y)
        } else {
            f64::INFINITY
        };
        let down = if (-9.0 - 1e-9..=1.0).contains(&p.z) {
            (p.x - 3.0).hypot(p.y)
        } else {
            f64::INFINITY
        };
        let over = if p.z >= 1.0 {
            ((p.x - 1.5).hypot(p.z - 1.0) - 1.5).hypot(p.y)
        } else {
            f64::INFINITY
        };
        up.min(down).min(over)
    };
    for s in &faces(&model, &sheet) {
        for (u, v) in chart(s, 24) {
            let p = s.point_at(u, v, T).unwrap();
            let off = from_spine(p) - 1.0;
            assert!(off.abs() <= 1e-4, "{p:?} is {off} off the tube");
        }
    }
}

#[test]
fn a_run_in_ending_a_few_confusions_past_a_spine_vertex_ends_at_the_vertex() {
    // The spine of the run-in past the first edge, straight down 1 and
    // round a quarter of the circle of radius 5. A run-in reaching 5
    // confusions past the vertex would leave a sliver of the bend to a
    // face of its own; it is taken to end at the vertex, a face on the
    // straight edge, the rigid sweep the torus round the whole bend.
    let mut model = Model::new();
    let profile = circle(&mut model, Point::ORIGIN, Direction::Z, Direction::X, 1.0);
    let spine = down_and_bend(&mut model);
    let magnitude = (1.0 + 5.0 * T.confusion()) / (1.0 + 2.5 * PI);
    let sheet = make_sweep_surface_with_contacts(
        &mut model,
        &profile,
        &spine,
        &PipeLaw::RotationMinimizing,
        &LoftContact::End(LoftEnd::Normal(magnitude)),
        &LoftContact::End(LoftEnd::Free),
        T,
    )
    .unwrap()
    .shape;
    sound(&model, &sheet);
    let all = faces(&model, &sheet);
    assert_eq!(all.len(), 2, "the run-in on the straight edge, the torus");
    let (rigid, _) = split(all, |s| {
        let ((_, _), (v0, v1)) = s.domain();
        [v0, v1]
            .iter()
            .any(|v| (s.point_at(0.3, *v, T).unwrap().z + 6.0).abs() < 1.0)
    });
    let tube = |p: Point| ((p.x - 5.0).hypot(p.z + 1.0) - 5.0).hypot(p.y);
    let ((_, _), (v0, v1)) = rigid.domain();
    for v in [v0, v1] {
        let p = rigid.point_at(0.0, v, T).unwrap();
        assert!(
            (p.z + 1.0).abs() <= 1e-9 || (p.x - 5.0).abs() <= 1e-6,
            "the torus ends at the vertex's copy and the bend's end: {p:?}"
        );
    }
    for (u, v) in chart(&rigid, 16) {
        let p = rigid.point_at(u, v, T).unwrap();
        assert!((tube(p) - 1.0).abs() <= 2e-6, "{p:?}");
    }
}

/// The side of the unit cylinder standing on `z = 0`, 1 high.
fn cylinder_side(model: &mut Model) -> Shape {
    let frame = Frame::new(Point::ORIGIN, Direction::Z, Direction::X, T).unwrap();
    let cylinder = make_cylinder(model, frame, 1.0, 1.0, T).unwrap().shape;
    explore_unique(model, &cylinder, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| {
            let NodeData::Face(d) = model.node(f).unwrap().data() else {
                return false;
            };
            matches!(
                model.geometry().surface(d.surface).unwrap(),
                SurfaceGeometry::Cylinder(_)
            )
        })
        .unwrap()
}

#[test]
fn a_sweep_tangent_to_a_cylinders_side_continues_the_cylinder() {
    // The unit cylinder's top rim swept straight up 10, tangent to its
    // curved side with magnitude 0.2: the side's direction square to the
    // rim, away from its material, is up, 0.2 x 10 = 2 long, the rigid
    // sweep's own slope. The run-in is the cylinder continued: radius 1,
    // its normal radial, at every point.
    let mut model = Model::new();
    let side = cylinder_side(&mut model);
    let profile = circle(
        &mut model,
        Point::new(0.0, 0.0, 1.0),
        Direction::Z,
        Direction::X,
        1.0,
    );
    let spine = line(
        &mut model,
        Point::new(0.0, 0.0, 1.0),
        Point::new(0.0, 0.0, 11.0),
    );
    let sheet = make_sweep_surface_with_contacts(
        &mut model,
        &profile,
        &spine,
        &PipeLaw::Fixed,
        &tangent(&side, 0.2),
        &LoftContact::End(LoftEnd::Free),
        T,
    )
    .unwrap()
    .shape;
    sound(&model, &sheet);
    for s in &faces(&model, &sheet) {
        for (u, v) in chart(s, 16) {
            let p = s.point_at(u, v, T).unwrap();
            assert!((p.x.hypot(p.y) - 1.0).abs() <= 1e-9, "{p:?}");
            assert!((1.0 - 1e-9..=11.0 + 1e-9).contains(&p.z), "{p:?}");
            let n = s.normal_at(u, v, T).unwrap().vector();
            assert!(n.z.abs() <= 1e-9, "the normal at {p:?} is {n:?}");
        }
    }
}

/// A stadium in the plane `z = 0` as one closed edge: the sides
/// `y = +-r` for `-1 <= x <= 1` and the half circles of radius `r` about
/// `(+-1, 0)`, a rational quadratic B-spline whose knots run with its
/// length, so the caps' spans are short beside the sides'.
fn stadium(model: &mut Model, r: f64) -> Shape {
    let half = core::f64::consts::FRAC_1_SQRT_2;
    let at = |x: f64, y: f64, w: f64| Weighted::new(Point::new(x, y, 0.0), w, T).unwrap();
    let control = vec![
        at(1.0, -r, 1.0),
        at(1.0 + r, -r, half),
        at(1.0 + r, 0.0, 1.0),
        at(1.0 + r, r, half),
        at(1.0, r, 1.0),
        at(0.0, r, 1.0),
        at(-1.0, r, 1.0),
        at(-1.0 - r, r, half),
        at(-1.0 - r, 0.0, 1.0),
        at(-1.0 - r, -r, half),
        at(-1.0, -r, 1.0),
        at(0.0, -r, 1.0),
        at(1.0, -r, 1.0),
    ];
    let q = 0.5 * PI * r;
    let breaks = [
        0.0,
        q,
        2.0 * q,
        2.0 * q + 2.0,
        3.0 * q + 2.0,
        4.0 * q + 2.0,
        4.0 * q + 4.0,
    ];
    let mut knots = vec![0.0; 3];
    for b in &breaks[1..breaks.len() - 1] {
        knots.extend([*b, *b]);
    }
    knots.extend([breaks[6]; 3]);
    let curve = BSplineCurve::rational(KnotVector::new(knots, 2).unwrap(), control).unwrap();
    let edge = make_edge(model, Curve::BSpline(curve), (0.0, breaks[6]), T)
        .unwrap()
        .shape;
    make_wire_welded(model, &[edge], 1e-9, T).unwrap().shape
}

#[test]
fn a_run_in_creasing_only_round_a_stadiums_small_caps_is_refused_by_name() {
    // The stadium with caps of radius 0.01, one edge, up the spine that
    // turns from straight to a bend of radius 2 at 0.414, leaving along
    // (0.2, 0, 0.5): the correction leans along x, in the plane of the
    // flat sides, which take it smoothly across the vertex, but across
    // the caps' tangent planes, which it creases. The caps are 0.03 of
    // the edge's 4.06 length; the bound reads every span.
    let mut model = Model::new();
    let profile = stadium(&mut model, 0.01);
    let spine = crook(&mut model, 0.414);
    let message = make_sweep_surface_with_contacts(
        &mut model,
        &profile,
        &spine,
        &PipeLaw::RotationMinimizing,
        &LoftContact::End(LoftEnd::Direction(Vector::new(0.2, 0.0, 0.5))),
        &LoftContact::End(LoftEnd::Free),
        T,
    )
    .unwrap_err()
    .to_string();
    assert!(
        message.contains("start run-in creases where it crosses the spine's vertex"),
        "{message}"
    );
}
