//! A thread cut on a cylindrical or conical face, and a face's exact
//! extent along an axis. Each measure is held to a closed form: the
//! volume a groove of constant section takes (its section's first moment
//! about the axis, times a turn, per pitch of length), the pitch between crossings of one flank
//! along a generator, the flank's lean, the radii of the groove's floor and
//! of the crest, and the hand.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use core::f64::consts::{FRAC_PI_6, PI, TAU};

use ogeom::algo::{
    Containment, check, classify_in_solid_exact, extent_along, make_box, make_cone, make_cylinder,
    tight_bounds, transformed, volume_properties,
};
use ogeom::core::Tolerances;
use ogeom::geom::{Curve3d as _, Surface as _, SurfaceGeometry};
use ogeom::math::{Axis, Direction, Frame, Point, Transform, Vector};
use ogeom::mesh::Deflection;
use ogeom::offset::{ThreadForm, make_thread};
use ogeom::topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// The volumes compared are measured on the exact faces at a chord of a
/// micrometre, which holds a few millimetres cubed to a few parts in 1e8;
/// 1e-6 relative leaves that margin for the fitted thread walls.
const VOLUME: f64 = 1e-6;

/// The thread's walls are fitted through their exact screw images, within
/// the sweep's fitting tolerance of a hundredth of a micrometre; the radii
/// measured on them have come within 3e-7 of the form.
const FITTED: f64 = 1e-6;

/// A rounded root's wall bends far more tightly than a flank, and is held
/// only to the sweep's stated fit, a hundred times the confusion: its
/// floor has come within 3e-6 of the form.
const ROUNDED: f64 = 1e-5;

/// The angle by which two fitted walls' normals may part along an edge
/// where the exact walls are tangent: each wall is fitted through its own
/// screw images, its slope across the edge not held, and they have come
/// within 4.4e-4 of each other.
const SMOOTH: f64 = 1e-3;

fn volume(model: &Model, shape: &Shape) -> f64 {
    volume_properties(model, shape, Deflection::with_chord(1e-3).unwrap(), T)
        .unwrap()
        .mass
}

fn z_axis() -> Axis {
    Axis {
        location: Point::ORIGIN,
        direction: Direction::Z,
    }
}

/// The face of `shape` on a cylinder of `radius`.
fn cylindrical_face(model: &Model, shape: &Shape, radius: f64) -> Shape {
    explore_unique(model, shape, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| on_cylinder(model, f, radius))
        .expect("a cylindrical face")
}

fn on_cylinder(model: &Model, face: &Shape, radius: f64) -> bool {
    let data = model.node(face).unwrap().data().as_face().unwrap();
    let mut surface = model.geometry().surface(data.surface).unwrap();
    while let SurfaceGeometry::Trimmed(t) = surface {
        surface = t.basis();
    }
    matches!(
        surface,
        SurfaceGeometry::Cylinder(c) if (c.cylinder().radius() - radius).abs() < 1e-9
    )
}

/// `int_0^h u^k (a + sigma u)(root + u (tan a + tan b)) du` for k = 0 and
/// 1, the flanks leaning `a` and `b`: the
/// groove's width along the axis times the radius, over the height `u`
/// above its floor at radius `a`, `sigma` the way the radius grows with
/// `u`.
fn moments(form: &ThreadForm, a: f64, sigma: f64) -> (f64, f64) {
    let far = form.far_flank_angle.unwrap_or(form.flank_angle);
    let (h, w, t2) = (form.depth, form.root, form.flank_angle.tan() + far.tan());
    let g0 = a * w * h + (a * t2 + sigma * w) * h * h / 2.0 + sigma * t2 * h.powi(3) / 3.0;
    let g1 =
        a * w * h * h / 2.0 + (a * t2 + sigma * w) * h.powi(3) / 3.0 + sigma * t2 * h.powi(4) / 4.0;
    (g0, g1)
}

/// The volume a thread of `form` over `length` takes from a face of
/// `radius`, its run-out included. Per unit length a full groove takes
/// `2 pi / pitch` times its section's first moment about the axis; over
/// the run-out the depth falls evenly, so each height `u` above the floor
/// is cut over the share `u / depth` of it.
fn removed(form: &ThreadForm, radius: f64, length: f64, external: bool) -> f64 {
    let (a, sigma) = if external {
        (radius - form.depth, 1.0)
    } else {
        (radius + form.depth, -1.0)
    };
    let (g0, g1) = moments(form, a, sigma);
    TAU / form.pitch * ((length - form.run_out) * g0 + form.run_out / form.depth * g1)
}

/// A point `rho` from the Z axis, at angle `theta`, height `z`.
fn at(rho: f64, theta: f64, z: f64) -> Point {
    Point::new(rho * theta.cos(), rho * theta.sin(), z)
}

fn inside(model: &Model, solid: &Shape, p: Point) -> bool {
    classify_in_solid_exact(model, solid, p, T).unwrap() == Containment::In
}

/// Where along `f` on `[a, b]` the answer turns from `f(a)`, to 1e-10.
fn bisect(mut a: f64, mut b: f64, f: impl Fn(f64) -> bool) -> f64 {
    let start = f(a);
    while (b - a).abs() > 1e-10 {
        let mid = f64::midpoint(a, b);
        if f(mid) == start {
            a = mid;
        } else {
            b = mid;
        }
    }
    f64::midpoint(a, b)
}

/// Along the generator `rho` out at `theta`, the heights in `[z0, z1]`
/// where the material starts going up: a groove's upper flank. The steps
/// of a twentieth of a millimetre are finer than any groove or land
/// measured here.
fn entries(model: &Model, solid: &Shape, rho: f64, theta: f64, z0: f64, z1: f64) -> Vec<f64> {
    let is_in = |z: f64| inside(model, solid, at(rho, theta, z));
    #[allow(clippy::cast_possible_truncation, reason = "a small positive count")]
    let steps = ((z1 - z0) / 0.05).ceil() as i32;
    let dz = (z1 - z0) / f64::from(steps);
    let mut found = Vec::new();
    let mut was = is_in(z0);
    for k in 1..=steps {
        let z = z0 + dz * f64::from(k);
        let now = is_in(z);
        if now && !was {
            found.push(bisect(z - dz, z, is_in));
        }
        was = now;
    }
    found
}

/// The faces of `result` that none of the solid's own surfaces carry: the
/// thread's walls.
fn walls(model: &Model, result: &Shape) -> Vec<Shape> {
    explore_unique(model, result, ShapeType::Face)
        .unwrap()
        .into_iter()
        .filter(|f| {
            let data = model.node(f).unwrap().data().as_face().unwrap();
            let mut s = model.geometry().surface(data.surface).unwrap();
            while let SurfaceGeometry::Trimmed(t) = s {
                s = t.basis();
            }
            !matches!(
                s,
                SurfaceGeometry::Plane(_) | SurfaceGeometry::Cylinder(_) | SurfaceGeometry::Cone(_)
            )
        })
        .collect()
}

/// The interval of `faces` along Z.
fn span_of(model: &Model, faces: &[Shape]) -> (f64, f64) {
    faces
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), f| {
            let (a, b) = extent_along(model, f, z_axis(), T).unwrap();
            (lo.min(a), hi.max(b))
        })
}

/// What one generator of an external thread on a face of `radius` shows:
/// the upper flank recurring every `pitch`, leaning at the form's angle,
/// the floor `depth` in and the crest on the face, and the groove moving
/// up the axis as the angle grows for a right hand, down for a left.
fn measures_its_form(
    model: &Model,
    threaded: &Shape,
    form: &ThreadForm,
    radius: f64,
    z0: f64,
    z1: f64,
) {
    let (h, p) = (form.depth, form.pitch);
    let theta = 0.3;
    let mid = entries(model, threaded, radius - h / 2.0, theta, z0, z1);
    assert!(mid.len() >= 2, "{mid:?}");
    for pair in mid.windows(2) {
        assert!(
            (pair[1] - pair[0] - p).abs() < FITTED,
            "flank crossings {pair:?} against a pitch of {p}"
        );
    }
    // The flank's lean: where it crosses a quarter and three quarters of
    // the way down.
    let (r1, r2) = (radius - h / 4.0, radius - 3.0 * h / 4.0);
    let near = |rho: f64| {
        let found = entries(
            model,
            threaded,
            rho,
            theta,
            mid[0] - p / 2.0,
            mid[0] + p / 2.0,
        );
        assert_eq!(found.len(), 1, "{rho}: {found:?}");
        found[0]
    };
    let lean = ((near(r1) - near(r2)) / (r1 - r2)).atan();
    assert!(
        (lean - form.flank_angle).abs() < 1e-6,
        "a flank leans {lean} against {}",
        form.flank_angle
    );
    // The groove's middle, half a groove's floor width below the flank at
    // its floor, and the crest's, half a pitch on.
    let floor_flank = mid[0] - h / 2.0 * form.flank_angle.tan();
    let groove = floor_flank - form.root / 2.0;
    let floor = bisect(radius - h - 0.05, radius - h + 0.05, |rho| {
        inside(model, threaded, at(rho, theta, groove))
    });
    assert!(
        (floor - (radius - h)).abs() < FITTED,
        "the floor stands {floor} out, against {}",
        radius - h
    );
    let crest = groove + p / 2.0;
    let face = bisect(radius - 0.05, radius + 0.05, |rho| {
        inside(model, threaded, at(rho, theta, crest))
    });
    assert!(
        (face - radius).abs() < FITTED,
        "the crest stands {face} out"
    );
    // A tenth of a turn on, the flank has moved a tenth of the lead.
    let lead = p * f64::from(form.starts);
    let turned = entries(
        model,
        threaded,
        radius - h / 2.0,
        theta + TAU / 10.0,
        mid[0] - p,
        mid[0] + p,
    );
    let sense = if form.left_handed { -1.0 } else { 1.0 };
    let want = mid[0] + sense * lead / 10.0;
    assert!(
        turned
            .iter()
            .any(|z| ((z - want) / p).round().mul_add(-p, z - want).abs() < FITTED),
        "{turned:?}: no crossing a pitch from {want}"
    );
}

/// M8 x 1.25 external over a whole 6 mm shaft: valid, the closed form's
/// volume, the groove running out of both ends, and the form on a
/// generator.
#[test]
fn an_m8_thread_over_a_whole_shaft_measures_its_closed_form() {
    let mut model = Model::new();
    let shaft = make_cylinder(&mut model, Frame::WORLD, 4.0, 6.0, T)
        .unwrap()
        .shape;
    let side = cylindrical_face(&model, &shaft, 4.0);
    let form = ThreadForm::metric(1.25);
    let threaded = make_thread(&mut model, &shaft, &side, &form, T)
        .unwrap()
        .shape;
    let diagnosis = check(&model, &threaded, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    let want = removed(&form, 4.0, 6.0, true);
    let got = PI * 16.0 * 6.0 - volume(&model, &threaded);
    assert!(
        (got - want).abs() < want * VOLUME,
        "removed {got} against {want}"
    );
    let (lo, hi) = span_of(&model, &walls(&model, &threaded));
    assert!(
        lo.abs() < 1e-9 && (hi - 6.0).abs() < 1e-9,
        "walls over {lo}..{hi}"
    );
    measures_its_form(&model, &threaded, &form, 4.0, 1.0, 3.6);
}

/// M8 x 1.25 external, 15 mm up a 20 mm shaft from its base with a 2 mm
/// run-out: valid; the closed form's volume; the walls exactly 15 mm along
/// the axis; the form on a generator; and over the run-out the floor
/// rising linearly to the face at 15 mm.
#[test]
#[ignore = "heavy"]
fn an_m8_thread_with_a_run_out_measures_its_closed_form() {
    let mut model = Model::new();
    let shaft = make_cylinder(&mut model, Frame::WORLD, 4.0, 20.0, T)
        .unwrap()
        .shape;
    let side = cylindrical_face(&model, &shaft, 4.0);
    let form = ThreadForm {
        length: Some(15.0),
        run_out: 2.0,
        ..ThreadForm::metric(1.25)
    };
    let threaded = make_thread(&mut model, &shaft, &side, &form, T)
        .unwrap()
        .shape;
    let diagnosis = check(&model, &threaded, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    let want = removed(&form, 4.0, 15.0, true);
    let got = PI * 16.0 * 20.0 - volume(&model, &threaded);
    assert!(
        (got - want).abs() < want * VOLUME,
        "removed {got} against {want}"
    );
    // The run-out's cone ends on the face along the section the boolean
    // traces between the two, which it holds to the fitted walls' measure.
    let (lo, hi) = span_of(&model, &walls(&model, &threaded));
    assert!(
        lo.abs() < 1e-9 && (hi - 15.0).abs() < FITTED,
        "walls over {lo}..{hi}"
    );
    measures_its_form(&model, &threaded, &form, 4.0, 1.0, 10.0);
    // The groove's middle on this generator, each pitch up the run-out:
    // its floor where the cone from 4 - depth at 13 to 4 at 15 says.
    let (h, p) = (form.depth, form.pitch);
    let theta = 0.3;
    let first = entries(&model, &threaded, 4.0 - h / 2.0, theta, 1.0, 1.0 + p)[0];
    let groove = first - h / 2.0 * FRAC_PI_6.tan() - form.root / 2.0;
    let mut seen = 0;
    for k in 0..20 {
        let z = groove + p * f64::from(k);
        if !(13.05..14.95).contains(&z) {
            continue;
        }
        let floor = bisect(4.0 - h - 0.05, 4.0, |rho| {
            inside(&model, &threaded, at(rho, theta, z))
        });
        let want = 4.0 - h * (15.0 - z) / 2.0;
        assert!(
            (floor - want).abs() < FITTED,
            "at {z} the floor is {floor}, against {want}"
        );
        seen += 1;
    }
    assert!(seen >= 1);
}

/// A left-hand thread of two starts: the same volume per length as one
/// start (two grooves, each over twice the lead), and its grooves moving
/// down the axis as the angle grows.
#[test]
fn a_two_start_left_hand_thread_measures_its_closed_form() {
    let mut model = Model::new();
    let shaft = make_cylinder(&mut model, Frame::WORLD, 5.0, 3.0, T)
        .unwrap()
        .shape;
    let side = cylindrical_face(&model, &shaft, 5.0);
    let form = ThreadForm {
        left_handed: true,
        starts: 2,
        ..ThreadForm::metric(1.5)
    };
    let threaded = make_thread(&mut model, &shaft, &side, &form, T)
        .unwrap()
        .shape;
    let diagnosis = check(&model, &threaded, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    let want = removed(&form, 5.0, 3.0, true);
    let got = PI * 25.0 * 3.0 - volume(&model, &threaded);
    assert!(
        (got - want).abs() < want * VOLUME,
        "removed {got} against {want}"
    );
    measures_its_form(&model, &threaded, &form, 5.0, 0.2, 2.8);
}

/// An internal M8 thread in a 6.8 mm bore through a 10 mm plate, cut
/// 0.6 deep to the major diameter: valid, the closed form's volume, the
/// plate's box unchanged and the bore clear.
#[test]
fn an_internal_thread_stays_inside_the_plate() {
    let mut model = Model::new();
    let plate = make_box(
        &mut model,
        Frame::new(Point::new(-10.0, -10.0, 0.0), Direction::Z, Direction::X, T).unwrap(),
        (20.0, 20.0, 10.0),
        T,
    )
    .unwrap()
    .shape;
    let hole = make_cylinder(
        &mut model,
        Frame::about(Point::new(0.0, 0.0, -1.0), Direction::Z),
        3.4,
        12.0,
        T,
    )
    .unwrap()
    .shape;
    let bored = ogeom::boolean::cut(&mut model, &plate, &hole, T)
        .unwrap()
        .shape;
    let bore = cylindrical_face(&model, &bored, 3.4);
    let form = ThreadForm::metric_internal(1.25).with_depth(0.6);
    let threaded = make_thread(&mut model, &bored, &bore, &form, T)
        .unwrap()
        .shape;
    let diagnosis = check(&model, &threaded, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    let whole = 4000.0 - PI * 3.4 * 3.4 * 10.0;
    let want = removed(&form, 3.4, 10.0, false);
    let got = whole - volume(&model, &threaded);
    assert!(
        (got - want).abs() < want * VOLUME,
        "removed {got} against {want}"
    );
    let bound = tight_bounds(&model, &threaded, T).unwrap();
    let (lo, hi) = (bound.low().unwrap(), bound.high().unwrap());
    assert!(
        (lo - Point::new(-10.0, -10.0, 0.0)).magnitude() < 1e-9
            && (hi - Point::new(10.0, 10.0, 10.0)).magnitude() < 1e-9,
        "{lo:?} {hi:?}"
    );
    for k in 0..40 {
        let (theta, z) = (f64::from(k) * 0.7, 0.1 + f64::from(k) * 0.245);
        assert!(
            !inside(&model, &threaded, at(3.399, theta, z)),
            "material in the bore"
        );
        assert!(
            inside(&model, &threaded, at(4.001, theta, z)),
            "the groove reached past 4"
        );
    }
    // Along a generator the material starts again every pitch, a groove
    // floor's width below the next groove.
    let ups = entries(&model, &threaded, 3.7, 0.3, 1.0, 9.0);
    for pair in ups.windows(2) {
        assert!((pair[1] - pair[0] - 1.25).abs() < FITTED, "{pair:?}");
    }
}

/// A 45 degree lead-in off the end the thread starts from: the thread's
/// volume and the chamfer's cone, less what the two share (each height
/// `u` above the floor the cone takes over `u` of the axis).
#[test]
fn a_chamfered_thread_measures_its_closed_form() {
    let mut model = Model::new();
    let shaft = make_cylinder(&mut model, Frame::WORLD, 4.0, 5.0, T)
        .unwrap()
        .shape;
    let side = cylindrical_face(&model, &shaft, 4.0);
    let form = ThreadForm {
        chamfer: true,
        from_far_end: true,
        ..ThreadForm::metric(1.25)
    };
    let threaded = make_thread(&mut model, &shaft, &side, &form, T)
        .unwrap()
        .shape;
    let diagnosis = check(&model, &threaded, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    let (r, h) = (4.0_f64, form.depth);
    let cone = PI * (r * r * h - (r.powi(3) - (r - h).powi(3)) / 3.0);
    let (_, g1) = moments(&form, r - h, 1.0);
    let want = cone + removed(&form, r, 5.0, true) - TAU / form.pitch * g1;
    let got = PI * 16.0 * 5.0 - volume(&model, &threaded);
    assert!(
        (got - want).abs() < want * VOLUME,
        "removed {got} against {want}"
    );
    // The chamfer is at the top, where the thread starts.
    assert!(!inside(&model, &threaded, at(3.99, 1.0, 4.99)));
}

/// A shaft standing on a wider shoulder: a thread from the shoulder's end
/// of the face ends square in the shoulder's plane, and a chamfer there
/// is refused, since the solid carries on past that end.
#[test]
fn a_thread_against_a_shoulder_ends_in_its_plane() {
    let mut model = Model::new();
    let shoulder = make_cylinder(&mut model, Frame::WORLD, 6.0, 2.0, T)
        .unwrap()
        .shape;
    let pin = make_cylinder(
        &mut model,
        Frame::about(Point::new(0.0, 0.0, 2.0), Direction::Z),
        4.0,
        4.0,
        T,
    )
    .unwrap()
    .shape;
    let stepped = ogeom::boolean::fuse(&mut model, &shoulder, &pin, T)
        .unwrap()
        .shape;
    let side = cylindrical_face(&model, &stepped, 4.0);
    let form = ThreadForm {
        length: Some(3.0),
        ..ThreadForm::metric(1.25)
    };
    let threaded = make_thread(&mut model, &stepped, &side, &form, T)
        .unwrap()
        .shape;
    let diagnosis = check(&model, &threaded, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    let whole = PI * (36.0 * 2.0 + 16.0 * 4.0);
    let want = removed(&form, 4.0, 3.0, true);
    let got = whole - volume(&model, &threaded);
    assert!(
        (got - want).abs() < want * VOLUME,
        "removed {got} against {want}"
    );
    let (lo, hi) = span_of(&model, &walls(&model, &threaded));
    assert!(
        (lo - 2.0).abs() < FITTED && (hi - 5.0).abs() < 1e-9,
        "walls over {lo}..{hi}"
    );
    // The shoulder is untouched.
    assert!(inside(&model, &threaded, at(5.9, 0.4, 1.99)));
    let chamfered = ThreadForm {
        chamfer: true,
        ..form
    };
    assert!(make_thread(&mut model, &stepped, &side, &chamfered, T).is_err());
}

/// A thread run from the pin's free top down its whole length to the
/// shoulder, fading out over the last 1.5 mm: its run-out cone meets the
/// face in the shoulder's plane and takes nothing of the shoulder, so the
/// volume removed is the closed form's.
#[test]
fn a_run_out_against_a_shoulder_leaves_the_shoulder_whole() {
    let mut model = Model::new();
    let shoulder = make_cylinder(&mut model, Frame::WORLD, 6.0, 2.0, T)
        .unwrap()
        .shape;
    let pin = make_cylinder(
        &mut model,
        Frame::about(Point::new(0.0, 0.0, 2.0), Direction::Z),
        4.0,
        4.0,
        T,
    )
    .unwrap()
    .shape;
    let stepped = ogeom::boolean::fuse(&mut model, &shoulder, &pin, T)
        .unwrap()
        .shape;
    let side = cylindrical_face(&model, &stepped, 4.0);
    let form = ThreadForm {
        from_far_end: true,
        run_out: 1.5,
        ..ThreadForm::metric(1.25)
    };
    let threaded = make_thread(&mut model, &stepped, &side, &form, T)
        .unwrap()
        .shape;
    let diagnosis = check(&model, &threaded, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    let whole = PI * (36.0 * 2.0 + 16.0 * 4.0);
    let want = removed(&form, 4.0, 4.0, true);
    let got = whole - volume(&model, &threaded);
    assert!(
        (got - want).abs() < want * VOLUME,
        "removed {got} against {want}"
    );
}

/// What is refused: a form that does not close one pitch, a thread longer
/// than its face, a run-out longer than the thread, a face that is not a
/// cylinder's, and a face of another solid.
#[test]
fn a_thread_that_cannot_be_cut_is_refused() {
    let mut model = Model::new();
    let shaft = make_cylinder(&mut model, Frame::WORLD, 4.0, 6.0, T)
        .unwrap()
        .shape;
    let side = cylindrical_face(&model, &shaft, 4.0);
    let metric = ThreadForm::metric(1.25);
    for form in [
        ThreadForm {
            crest: 0.3,
            ..metric
        },
        ThreadForm {
            length: Some(6.5),
            ..metric
        },
        ThreadForm {
            length: Some(3.0),
            run_out: 3.5,
            ..metric
        },
        ThreadForm {
            starts: 0,
            ..metric
        },
        ThreadForm {
            flank_angle: 0.0,
            depth: 4.5,
            crest: 0.625,
            root: 0.625,
            ..metric
        },
    ] {
        assert!(
            make_thread(&mut model, &shaft, &side, &form, T).is_err(),
            "{form:?}"
        );
    }
    let flat = explore_unique(&model, &shaft, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| !on_cylinder(&model, f, 4.0))
        .unwrap();
    assert!(make_thread(&mut model, &shaft, &flat, &metric, T).is_err());
    let other = make_cylinder(&mut model, Frame::WORLD, 4.0, 6.0, T)
        .unwrap()
        .shape;
    let foreign = cylindrical_face(&model, &other, 4.0);
    assert!(make_thread(&mut model, &shaft, &foreign, &metric, T).is_err());
}

/// A cylinder's side runs its height along its axis; tilted by `a` from
/// the axis it covers its height times `cos a` plus its radius times
/// `sin a` at each end.
#[test]
fn a_cylinder_face_extends_its_height_along_its_axis() {
    let mut model = Model::new();
    let base = Point::new(1.0, -2.0, 3.0);
    let shaft = make_cylinder(&mut model, Frame::about(base, Direction::Z), 4.0, 20.0, T)
        .unwrap()
        .shape;
    let side = cylindrical_face(&model, &shaft, 4.0);
    let (lo, hi) = extent_along(&model, &side, z_axis(), T).unwrap();
    assert!(
        (lo - 3.0).abs() < 1e-12 && (hi - 23.0).abs() < 1e-12,
        "{lo} {hi}"
    );

    let tilt: f64 = 0.4;
    let dir = Direction::new(Vector::new(tilt.sin(), 0.0, tilt.cos()), T).unwrap();
    let tilted = make_cylinder(&mut model, Frame::about(base, dir), 4.0, 20.0, T)
        .unwrap()
        .shape;
    let side = cylindrical_face(&model, &tilted, 4.0);
    let (lo, hi) = extent_along(&model, &side, z_axis(), T).unwrap();
    let (want_lo, want_hi) = (
        3.0 - 4.0 * tilt.sin(),
        3.0 + 20.0 * tilt.cos() + 4.0 * tilt.sin(),
    );
    assert!(
        (lo - want_lo).abs() < 1e-9 && (hi - want_hi).abs() < 1e-9,
        "{lo} {hi} against {want_lo} {want_hi}"
    );
    // Along an axis that is not through the origin and points down, the
    // interval is the same one read from the other end.
    let down = Axis {
        location: Point::new(5.0, 7.0, 10.0),
        direction: -Direction::Z,
    };
    let (dlo, dhi) = extent_along(&model, &side, down, T).unwrap();
    assert!(
        (dlo - (10.0 - hi)).abs() < 1e-9 && (dhi - (10.0 - lo)).abs() < 1e-9,
        "{dlo} {dhi}"
    );
}

/// A cone's side tilted by `a`: each end circle covers its centre's
/// height plus or minus its radius times `sin a`, and the side holds both.
#[test]
fn a_cone_face_extends_between_its_end_circles() {
    let mut model = Model::new();
    let tilt: f64 = 0.7;
    let dir = Direction::new(Vector::new(0.0, tilt.sin(), tilt.cos()), T).unwrap();
    let cone = make_cone(
        &mut model,
        Frame::about(Point::ORIGIN, dir),
        3.0,
        1.0,
        5.0,
        T,
    )
    .unwrap()
    .shape;
    let side = explore_unique(&model, &cone, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| {
            let data = model.node(f).unwrap().data().as_face().unwrap();
            matches!(
                model.geometry().surface(data.surface).unwrap(),
                SurfaceGeometry::Cone(_)
            )
        })
        .unwrap();
    let (lo, hi) = extent_along(&model, &side, z_axis(), T).unwrap();
    let top = 5.0 * tilt.cos();
    let want_lo = (-3.0 * tilt.sin()).min(top - tilt.sin());
    let want_hi = (3.0 * tilt.sin()).max(top + tilt.sin());
    assert!(
        (lo - want_lo).abs() < 1e-9 && (hi - want_hi).abs() < 1e-9,
        "{lo} {hi} against {want_lo} {want_hi}"
    );
}

/// A cylinder of radius 2 cut by the plane `z = 6 + x tan b`: its side
/// runs from 0 up to `6 + 2 tan b`, the top of the ellipse the plane
/// leaves on it.
#[test]
fn a_slanted_cut_cylinder_extends_to_its_ellipse() {
    let mut model = Model::new();
    let rod = make_cylinder(&mut model, Frame::WORLD, 2.0, 10.0, T)
        .unwrap()
        .shape;
    let slant: f64 = 0.5;
    let block = make_box(&mut model, Frame::WORLD, (20.0, 20.0, 20.0), T)
        .unwrap()
        .shape;
    let lift = Transform::translation(Vector::new(-10.0, -10.0, 0.0));
    let turn = Transform::rotation(
        Axis {
            location: Point::ORIGIN,
            direction: Direction::Y,
        },
        -slant,
    );
    let to = Transform::translation(Vector::new(0.0, 0.0, 6.0));
    let cutter = transformed(&mut model, &block, to * turn * lift)
        .unwrap()
        .shape;
    let cut = ogeom::boolean::cut(&mut model, &rod, &cutter, T)
        .unwrap()
        .shape;
    let side = cylindrical_face(&model, &cut, 2.0);
    let (lo, hi) = extent_along(&model, &side, z_axis(), T).unwrap();
    let want = 6.0 + 2.0 * slant.tan();
    assert!(
        lo.abs() < 1e-9 && (hi - want).abs() < 1e-9,
        "{lo} {hi} against {want}"
    );
    // The plane crosses the axis at 6, so the rod keeps 6 of its height on
    // average: the cut is the one asked for.
    let kept = volume(&model, &cut);
    assert!((kept - PI * 4.0 * 6.0).abs() < 1e-6, "{kept}");
}

/// The conical face of `shape`.
fn conical_face(model: &Model, shape: &Shape) -> Shape {
    explore_unique(model, shape, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| {
            let data = model.node(f).unwrap().data().as_face().unwrap();
            let mut surface = model.geometry().surface(data.surface).unwrap();
            while let SurfaceGeometry::Trimmed(t) = surface {
                surface = t.basis();
            }
            matches!(surface, SurfaceGeometry::Cone(_))
        })
        .expect("a conical face")
}

/// A 1:16 taper on the diameter, as the pipe-thread standards cut: the
/// radius changes by 1/32 per unit along the axis.
const TAPER: f64 = 1.0 / 32.0;

/// A tapered external thread over a whole frustum. The groove's section
/// keeps to the cone, so at each height it takes the cylinder's measure
/// at the cone's radius there: `2 pi / pitch` times the section's first
/// moment about the axis, which is linear in that radius. Over the length
/// the removed volume is the length times the measure at the mid-height
/// radius.
#[test]
#[ignore = "heavy"]
fn a_tapered_thread_over_a_frustum_measures_its_closed_form() {
    let mut model = Model::new();
    let (r0, h) = (8.0, 12.0);
    let r1 = r0 - TAPER * h;
    let frustum = make_cone(&mut model, Frame::WORLD, r0, r1, h, T)
        .unwrap()
        .shape;
    let side = conical_face(&model, &frustum);
    let form = ThreadForm::metric(1.5);
    let threaded = make_thread(&mut model, &frustum, &side, &form, T)
        .unwrap()
        .shape;
    let diagnosis = check(&model, &threaded, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    let whole = PI * h / 3.0 * (r0 * r0 + r0 * r1 + r1 * r1);
    let want = removed(&form, f64::midpoint(r0, r1), h, true);
    let got = whole - volume(&model, &threaded);
    assert!(
        (got - want).abs() < want * VOLUME,
        "removed {got} against {want}"
    );
    // The groove's floor follows the cone: a quarter and three quarters up,
    // the material starts `depth` in from the cone's radius there, square to
    // the axis, on the generator where a groove's floor crosses.
    for z in [h / 4.0, 3.0 * h / 4.0] {
        let cone = r0 - TAPER * z;
        let floor = cone - form.depth;
        let deepest = (0..60)
            .map(|k| {
                let zk = z + form.pitch * f64::from(k) / 60.0;
                bisect(floor - 0.2, cone + 0.1, |rho| {
                    !inside(&model, &threaded, at(rho, 0.0, zk))
                })
            })
            .fold(f64::INFINITY, f64::min);
        // Within a pitch the floor moves by the taper times a pitch.
        assert!(
            (deepest - floor).abs() < TAPER * form.pitch + FITTED,
            "at {z}: floor at {deepest}, cone's floor at {floor}"
        );
    }
}

/// A tapered internal thread in a plate's tapered bore: valid, the closed
/// form's volume, and the plate's outline untouched.
#[test]
#[ignore = "heavy"]
fn a_tapered_internal_thread_measures_its_closed_form() {
    let mut model = Model::new();
    let plate = make_box(
        &mut model,
        Frame::new(Point::new(-12.0, -12.0, 0.0), Direction::Z, Direction::X, T).unwrap(),
        (24.0, 24.0, 10.0),
        T,
    )
    .unwrap()
    .shape;
    // The tool runs a millimetre past each face of the plate: its radius
    // is 6 where it enters the plate at z = 0 and 6 - 10/32 where it leaves.
    let (r0, h) = (6.0, 10.0);
    let tool = make_cone(
        &mut model,
        Frame::about(Point::new(0.0, 0.0, -1.0), Direction::Z),
        r0 + TAPER,
        r0 - TAPER * (h + 1.0),
        h + 2.0,
        T,
    )
    .unwrap()
    .shape;
    let bored = ogeom::boolean::cut(&mut model, &plate, &tool, T)
        .unwrap()
        .shape;
    let bore = conical_face(&model, &bored);
    let form = ThreadForm::metric_internal(1.5).with_depth(0.7);
    let threaded = make_thread(&mut model, &bored, &bore, &form, T)
        .unwrap()
        .shape;
    let diagnosis = check(&model, &threaded, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    let r1 = r0 - TAPER * h;
    let whole = 24.0 * 24.0 * h - PI * h / 3.0 * (r0 * r0 + r0 * r1 + r1 * r1);
    let want = removed(&form, f64::midpoint(r0, r1), h, false);
    let got = whole - volume(&model, &threaded);
    assert!(
        (got - want).abs() < want * VOLUME,
        "removed {got} against {want}"
    );
    let bound = tight_bounds(&model, &threaded, T).unwrap();
    let (lo, hi) = (bound.low().unwrap(), bound.high().unwrap());
    assert!(
        (lo - Point::new(-12.0, -12.0, 0.0)).magnitude() < 1e-9
            && (hi - Point::new(12.0, 12.0, 10.0)).magnitude() < 1e-9,
        "{lo:?} {hi:?}"
    );
}

#[test]
fn a_thread_on_a_sphere_is_refused_by_name() {
    let mut model = Model::new();
    let ball = ogeom::algo::make_sphere(&mut model, Frame::WORLD, 5.0, T)
        .unwrap()
        .shape;
    let face = explore_unique(&model, &ball, ShapeType::Face).unwrap()[0].clone();
    let refused = make_thread(&mut model, &ball, &face, &ThreadForm::metric(1.0), T)
        .unwrap_err()
        .to_string();
    assert!(refused.contains("cylindrical or conical face"), "{refused}");
}

/// The first moment about the axis, `int rho dA`, of what an arc of radius
/// `r` rounding a floor corner leaves of the groove's sharp section: the
/// corner's kite (the corner, the two tangent points and the arc's centre)
/// less the arc's sector, the flank leaning `lean`, the floor at radius
/// `a` and the radius growing by `sigma` per unit of height above it.
/// Each triangle's moment is its area times the radius at its centroid;
/// the sector's centroid stands `4 r sin(phi / 2) / (3 phi)` from the
/// centre along the kite's diagonal, `phi` the sector's angle.
fn root_sliver(r: f64, lean: f64, a: f64, sigma: f64) -> f64 {
    let phi = core::f64::consts::FRAC_PI_2 - lean;
    // The tangent points' distance from the corner.
    let d = r * (phi / 2.0).tan();
    let rho = |u: f64| sigma.mul_add(u, a);
    let triangles = d * r / 2.0 * (rho(r / 3.0) + rho((r + d * lean.cos()) / 3.0));
    let reach = 4.0 * r * (phi / 2.0).sin() / (3.0 * phi);
    let sector = r * r * phi / 2.0 * rho(r - r / r.hypot(d) * reach);
    triangles - sector
}

/// The moments `int rho dA` and `int rho y dA` of the corner [`root_sliver`]
/// measures, `y` the height above the corner's flat (the floor, or the face
/// for a crest corner): its two triangles by their edges' middles, exact
/// for the quadratic `rho y`, and the arc's sector by Gauss-Legendre rules
/// about its centre, two points along the radius and twelve across the
/// angle.
fn sliver_moments(r: f64, lean: f64, a: f64, sigma: f64) -> (f64, f64) {
    let phi = core::f64::consts::FRAC_PI_2 - lean;
    let d = r * (phi / 2.0).tan();
    let rho = |y: f64| sigma.mul_add(y, a);
    let corner = (0.0, 0.0);
    let on_flat = (d, 0.0);
    let centre = (d, r);
    let on_flank = (-d * lean.sin(), d * lean.cos());
    let triangle = |p: (f64, f64), q: (f64, f64), w: (f64, f64)| -> (f64, f64) {
        let area = ((q.0 - p.0) * (w.1 - p.1) - (w.0 - p.0) * (q.1 - p.1)).abs() / 2.0;
        let mids = [(p.1 + q.1) / 2.0, (q.1 + w.1) / 2.0, (w.1 + p.1) / 2.0];
        mids.iter().fold((0.0, 0.0), |(m0, m1), &y| {
            (m0 + area / 3.0 * rho(y), m1 + area / 3.0 * rho(y) * y)
        })
    };
    let (a0, a1) = triangle(corner, on_flat, centre);
    let (b0, b1) = triangle(corner, centre, on_flank);
    // The sector runs from straight down the centre, to the flat, round to
    // the flank.
    let start = -core::f64::consts::FRAC_PI_2;
    let (radial, angular) = (gauss(2), gauss(12));
    let (mut s0, mut s1) = (0.0, 0.0);
    for &(xa, wa) in &angular {
        let theta = start - phi * (xa + 1.0) / 2.0;
        for &(xr, wr) in &radial {
            let t = r * (xr + 1.0) / 2.0;
            let y = centre.1 + t * theta.sin();
            let weight = wa * wr * phi / 2.0 * r / 2.0 * t;
            s0 += weight * rho(y);
            s1 += weight * rho(y) * y;
        }
    }
    (a0 + b0 - s0, a1 + b1 - s1)
}

/// The Gauss-Legendre nodes and weights on `[-1, 1]`, by Newton's method
/// on the Legendre polynomial.
fn gauss(n: usize) -> Vec<(f64, f64)> {
    (0..n)
        .map(|i| {
            #[allow(clippy::cast_precision_loss, reason = "a small count")]
            let (k, m) = (i as f64, n as f64);
            let mut x = (PI * (k + 0.75) / (m + 0.5)).cos();
            let mut dp = 1.0;
            for _ in 0..100 {
                let (mut p0, mut p1) = (1.0, x);
                for j in 2..=n {
                    #[allow(clippy::cast_precision_loss, reason = "a small count")]
                    let j = j as f64;
                    let p2 = ((2.0 * j - 1.0) * x * p1 - (j - 1.0) * p0) / j;
                    p0 = p1;
                    p1 = p2;
                }
                dp = m * (x * p1 - p0) / (x * x - 1.0);
                let step = p1 / dp;
                x -= step;
                if step.abs() < 1e-16 {
                    break;
                }
            }
            (x, 2.0 / ((1.0 - x * x) * dp * dp))
        })
        .collect()
}

/// The two rounded-off corners of a groove's land over `length`, the
/// share of each height cut over a run-out or under a chamfer `share`
/// gives from the corner's moments: `2 pi / pitch` times both corners.
fn crest_corners(
    form: &ThreadForm,
    radius: f64,
    sigma: f64,
    share: impl Fn(f64, f64) -> f64,
) -> f64 {
    let (m0, m1) = sliver_moments(form.crest_radius, form.flank_angle, radius, sigma);
    assert!((m0 - root_sliver(form.crest_radius, form.flank_angle, radius, sigma)).abs() < 1e-15);
    TAU / form.pitch * 2.0 * share(m0, m1)
}

/// The rounded crest over a run-out: each height `u = depth - y` above the
/// floor is cut over the run-out's share `u / depth`, so the corners take
/// `length m0 - run_out m1 / depth`, `y` the depth under the face.
#[test]
#[ignore = "heavy"]
fn a_rounded_crest_thread_with_a_run_out_measures_its_closed_form() {
    let mut model = Model::new();
    let shaft = make_cylinder(&mut model, Frame::WORLD, 4.0, 20.0, T)
        .unwrap()
        .shape;
    let side = cylindrical_face(&model, &shaft, 4.0);
    let form = ThreadForm {
        length: Some(15.0),
        run_out: 2.0,
        ..rounded_crest(1.25)
    };
    let threaded = make_thread(&mut model, &shaft, &side, &form, T)
        .unwrap()
        .shape;
    let diagnosis = check(&model, &threaded, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    let corners = crest_corners(&form, 4.0, -1.0, |m0, m1| {
        15.0 * m0 - form.run_out * m1 / form.depth
    });
    let want = removed(&form, 4.0, 15.0, true) + corners;
    let got = PI * 16.0 * 20.0 - volume(&model, &threaded);
    assert!(
        (got - want).abs() < want * VOLUME,
        "removed {got} against {want}"
    );
}

/// The rounded crest run over the whole shaft, fading out over the last
/// 1.5 mm to the free end: the land would fade out on the shaft's rim, so
/// the thread is refused by name before anything is cut.
#[test]
fn a_rounded_crest_run_out_to_a_free_end_is_refused_by_name() {
    let mut model = Model::new();
    let shaft = make_cylinder(&mut model, Frame::WORLD, 4.0, 6.0, T)
        .unwrap()
        .shape;
    let side = cylindrical_face(&model, &shaft, 4.0);
    let form = ThreadForm {
        run_out: 1.5,
        ..rounded_crest(1.25)
    };
    let err = make_thread(&mut model, &shaft, &side, &form, T)
        .expect_err("a rounded crest running out to a free end");
    assert!(
        err.to_string()
            .contains("rounded crest's run-out ends at the face's end"),
        "{err}"
    );
}

/// The rounded crest under a chamfer: the cone takes each height `u` above
/// the floor over `u` of the axis, so the corners take
/// `(length - depth) m0 + m1`, on top of the sharp chamfered thread.
#[test]
#[ignore = "heavy"]
fn a_chamfered_rounded_crest_thread_measures_its_closed_form() {
    let mut model = Model::new();
    let shaft = make_cylinder(&mut model, Frame::WORLD, 4.0, 5.0, T)
        .unwrap()
        .shape;
    let side = cylindrical_face(&model, &shaft, 4.0);
    let form = ThreadForm {
        chamfer: true,
        from_far_end: true,
        ..rounded_crest(1.25)
    };
    let threaded = make_thread(&mut model, &shaft, &side, &form, T)
        .unwrap()
        .shape;
    let diagnosis = check(&model, &threaded, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    let (r, h) = (4.0_f64, form.depth);
    let cone = PI * (r * r * h - (r.powi(3) - (r - h).powi(3)) / 3.0);
    let (_, g1) = moments(&form, r - h, 1.0);
    let corners = crest_corners(&form, r, -1.0, |m0, m1| (5.0 - h) * m0 + m1);
    let want = cone + removed(&form, r, 5.0, true) - TAU / form.pitch * g1 + corners;
    let got = PI * 16.0 * 5.0 - volume(&model, &threaded);
    assert!(
        (got - want).abs() < want * VOLUME,
        "removed {got} against {want}"
    );
}

/// A shaft already chamfered at its top, 45 degrees and a thread's depth
/// deep: the groove runs on over the chamfer, and the teeth are rounded
/// there under the cone as a die leaves them, so the solid matches the
/// thread whose own chamfer is turned off a plain shaft.
#[test]
#[ignore = "heavy"]
fn a_rounded_crest_thread_on_a_pre_chamfered_shaft_measures_its_closed_form() {
    let mut model = Model::new();
    let form = ThreadForm {
        from_far_end: true,
        ..rounded_crest(1.25)
    };
    let (r, h) = (4.0_f64, form.depth);
    let pin = make_cylinder(&mut model, Frame::WORLD, r, 5.0 - h, T)
        .unwrap()
        .shape;
    let top = make_cone(
        &mut model,
        Frame::about(Point::new(0.0, 0.0, 5.0 - h), Direction::Z),
        r,
        r - h,
        h,
        T,
    )
    .unwrap()
    .shape;
    let shaft = ogeom::boolean::fuse(&mut model, &pin, &top, T)
        .unwrap()
        .shape;
    let side = cylindrical_face(&model, &shaft, r);
    let threaded = make_thread(&mut model, &shaft, &side, &form, T)
        .unwrap()
        .shape;
    let diagnosis = check(&model, &threaded, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    let cone = PI * (r * r * h - (r.powi(3) - (r - h).powi(3)) / 3.0);
    let (_, g1) = moments(&form, r - h, 1.0);
    let corners = crest_corners(&form, r, -1.0, |m0, m1| (5.0 - h) * m0 + m1);
    let want = removed(&form, r, 5.0, true) - TAU / form.pitch * g1 + corners;
    let got = PI * r * r * 5.0 - cone - volume(&model, &threaded);
    assert!(
        (got - want).abs() < want * VOLUME,
        "removed {got} against {want}"
    );
}

/// A hole across the threaded stretch: the teeth put back for a rounded
/// crest would fill it, so the thread is refused by name before anything
/// is cut.
#[test]
fn a_rounded_crest_across_a_cross_hole_is_refused_by_name() {
    let mut model = Model::new();
    let shaft = make_cylinder(&mut model, Frame::WORLD, 4.0, 6.0, T)
        .unwrap()
        .shape;
    let bar = make_cylinder(
        &mut model,
        Frame::about(Point::new(-5.0, 0.0, 3.0), Direction::X),
        1.0,
        10.0,
        T,
    )
    .unwrap()
    .shape;
    let drilled = ogeom::boolean::cut(&mut model, &shaft, &bar, T)
        .unwrap()
        .shape;
    let side = cylindrical_face(&model, &drilled, 4.0);
    let err = make_thread(&mut model, &drilled, &side, &rounded_crest(1.25), T)
        .expect_err("a rounded crest across a hole");
    assert!(
        err.to_string().contains("plain stretch of the face"),
        "{err}"
    );
}

/// A hole a millimetre across in a shaft fifty in radius and 200 long: it
/// takes under a cubic millimetre of the turned-down band, far less than a
/// sheet a hundred confusion distances thick over the band's surface, and
/// the teeth put back would still fill its mouth, so it is refused by name
/// as any hole is.
#[test]
fn a_rounded_crest_over_a_small_hole_in_a_large_shaft_is_refused_by_name() {
    let mut model = Model::new();
    let shaft = make_cylinder(&mut model, Frame::WORLD, 50.0, 200.0, T)
        .unwrap()
        .shape;
    let bar = make_cylinder(
        &mut model,
        Frame::about(Point::new(-60.0, 0.0, 100.0), Direction::X),
        0.5,
        120.0,
        T,
    )
    .unwrap()
    .shape;
    let drilled = ogeom::boolean::cut(&mut model, &shaft, &bar, T)
        .unwrap()
        .shape;
    let side = cylindrical_face(&model, &drilled, 50.0);
    let form = ThreadForm {
        crest_radius: 0.1,
        ..ThreadForm::metric(2.0)
    };
    let err = make_thread(&mut model, &drilled, &side, &form, T)
        .expect_err("a rounded crest over a hole");
    assert!(
        err.to_string().contains("plain stretch of the face"),
        "{err}"
    );
}

/// A flat a thousandth deep milled across part of the threaded stretch,
/// taking a few ten-thousandths of a cubic millimetre: refused by name,
/// its plane bounding the band.
#[test]
fn a_rounded_crest_over_a_shallow_flat_is_refused_by_name() {
    let mut model = Model::new();
    let shaft = make_cylinder(&mut model, Frame::WORLD, 4.0, 6.0, T)
        .unwrap()
        .shape;
    let cutter = make_box(
        &mut model,
        Frame::new(Point::new(3.999, -5.0, 2.0), Direction::Z, Direction::X, T).unwrap(),
        (2.0, 10.0, 2.0),
        T,
    )
    .unwrap()
    .shape;
    let milled = ogeom::boolean::cut(&mut model, &shaft, &cutter, T)
        .unwrap()
        .shape;
    let side = cylindrical_face(&model, &milled, 4.0);
    let err = make_thread(&mut model, &milled, &side, &rounded_crest(1.25), T)
        .expect_err("a rounded crest over a flat");
    assert!(
        err.to_string().contains("plain stretch of the face"),
        "{err}"
    );
}

/// A shaft ending in a flange counterbored from behind just inside the
/// shaft's radius, so the thread's end reads free and its run-out's cone
/// runs on past the end into the flange's back face: the teeth turned
/// down there would take a ring off the flange that nothing puts back, so
/// it is refused by name.
#[test]
fn a_rounded_crest_run_out_into_a_flange_is_refused_by_name() {
    let mut model = Model::new();
    let shaft = make_cylinder(&mut model, Frame::WORLD, 4.0, 4.0, T)
        .unwrap()
        .shape;
    let at_end = Frame::about(Point::new(0.0, 0.0, 4.0), Direction::Z);
    let disc = make_cylinder(&mut model, at_end, 6.0, 1.0, T)
        .unwrap()
        .shape;
    let bore = make_cylinder(&mut model, at_end, 3.9, 1.0, T)
        .unwrap()
        .shape;
    let ring = ogeom::boolean::cut(&mut model, &disc, &bore, T)
        .unwrap()
        .shape;
    let flanged = ogeom::boolean::fuse(&mut model, &shaft, &ring, T)
        .unwrap()
        .shape;
    let side = cylindrical_face(&model, &flanged, 4.0);
    let form = ThreadForm {
        run_out: 1.5,
        ..rounded_crest(1.25)
    };
    let err = make_thread(&mut model, &flanged, &side, &form, T)
        .expect_err("a rounded crest running out into a flange");
    assert!(
        err.to_string().contains("plain stretch of the face"),
        "{err}"
    );
}

/// A shaft whose drum is cut into two half faces, as an import may give
/// it: the other half lies on the threaded face's own drum, bounds the
/// band as the face does, and the thread measures as on a whole drum.
#[test]
#[ignore = "heavy"]
fn a_rounded_crest_thread_on_a_shaft_split_in_halves_measures_its_closed_form() {
    let mut model = Model::new();
    let whole = make_cylinder(&mut model, Frame::WORLD, 4.0, 6.0, T)
        .unwrap()
        .shape;
    let shaft = ogeom::heal::divide_by_angle(&mut model, &whole, PI, T)
        .unwrap()
        .shape;
    let halves = explore_unique(&model, &shaft, ShapeType::Face)
        .unwrap()
        .into_iter()
        .filter(|f| on_cylinder(&model, f, 4.0))
        .count();
    assert_eq!(halves, 2);
    let side = cylindrical_face(&model, &shaft, 4.0);
    let form = rounded_crest(1.5);
    let threaded = make_thread(&mut model, &shaft, &side, &form, T)
        .unwrap()
        .shape;
    let diagnosis = check(&model, &threaded, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    let sliver = root_sliver(form.crest_radius, form.flank_angle, 4.0, -1.0);
    let want = removed(&form, 4.0, 6.0, true) + TAU / form.pitch * 6.0 * 2.0 * sliver;
    let got = PI * 16.0 * 6.0 - volume(&model, &threaded);
    assert!(
        (got - want).abs() < want * VOLUME,
        "removed {got} against {want}"
    );
}

/// The rounded crest run down to a shoulder, fading out over the last
/// 1.5 mm: the run-out's cone meets the face in the shoulder's plane, and
/// the corners take their run-out share as over a free end.
#[test]
#[ignore = "heavy"]
fn a_rounded_crest_run_out_against_a_shoulder_measures_its_closed_form() {
    let mut model = Model::new();
    let shoulder = make_cylinder(&mut model, Frame::WORLD, 6.0, 2.0, T)
        .unwrap()
        .shape;
    let pin = make_cylinder(
        &mut model,
        Frame::about(Point::new(0.0, 0.0, 2.0), Direction::Z),
        4.0,
        4.0,
        T,
    )
    .unwrap()
    .shape;
    let stepped = ogeom::boolean::fuse(&mut model, &shoulder, &pin, T)
        .unwrap()
        .shape;
    let side = cylindrical_face(&model, &stepped, 4.0);
    let form = ThreadForm {
        from_far_end: true,
        run_out: 1.5,
        ..rounded_crest(1.25)
    };
    let threaded = make_thread(&mut model, &stepped, &side, &form, T)
        .unwrap()
        .shape;
    let diagnosis = check(&model, &threaded, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    let whole = PI * (36.0 * 2.0 + 16.0 * 4.0);
    let corners = crest_corners(&form, 4.0, -1.0, |m0, m1| {
        4.0 * m0 - form.run_out * m1 / form.depth
    });
    let want = removed(&form, 4.0, 4.0, true) + corners;
    let got = whole - volume(&model, &threaded);
    assert!(
        (got - want).abs() < want * VOLUME,
        "removed {got} against {want}"
    );
    // The shoulder is untouched.
    assert!(inside(&model, &threaded, at(5.9, 0.4, 1.99)));
}

/// The rounded crest on a left-hand thread of two starts: the same volume
/// per length as one start.
#[test]
#[ignore = "heavy"]
fn a_two_start_left_hand_rounded_crest_thread_measures_its_closed_form() {
    let mut model = Model::new();
    let shaft = make_cylinder(&mut model, Frame::WORLD, 4.0, 5.0, T)
        .unwrap()
        .shape;
    let side = cylindrical_face(&model, &shaft, 4.0);
    let form = ThreadForm {
        left_handed: true,
        starts: 2,
        ..rounded_crest(1.25)
    };
    let threaded = make_thread(&mut model, &shaft, &side, &form, T)
        .unwrap()
        .shape;
    let diagnosis = check(&model, &threaded, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    assert_flanks_shared(&model, &threaded);
    let corners = crest_corners(&form, 4.0, -1.0, |m0, _| 5.0 * m0);
    let want = removed(&form, 4.0, 5.0, true) + corners;
    let got = PI * 16.0 * 5.0 - volume(&model, &threaded);
    assert!(
        (got - want).abs() < want * VOLUME,
        "removed {got} against {want}"
    );
}

/// A buttress form, its flank on the start's side leaning 3 degrees and
/// the far one 45, over a whole shaft: valid, and the volume the section's
/// first moment gives.
#[test]
fn a_buttress_thread_measures_its_closed_form() {
    let mut model = Model::new();
    let shaft = make_cylinder(&mut model, Frame::WORLD, 4.0, 6.0, T)
        .unwrap()
        .shape;
    let side = cylindrical_face(&model, &shaft, 4.0);
    let (pitch, depth, crest) = (1.5, 0.8, 0.35);
    let (near, far) = (3.0_f64.to_radians(), 45.0_f64.to_radians());
    let form = ThreadForm {
        depth,
        flank_angle: near,
        far_flank_angle: Some(far),
        crest,
        root: pitch - crest - depth * (near.tan() + far.tan()),
        ..ThreadForm::metric(pitch)
    };
    let threaded = make_thread(&mut model, &shaft, &side, &form, T)
        .unwrap()
        .shape;
    let diagnosis = check(&model, &threaded, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    let want = removed(&form, 4.0, 6.0, true);
    let got = PI * 16.0 * 6.0 - volume(&model, &threaded);
    assert!(
        (got - want).abs() < want * VOLUME,
        "removed {got} against {want}"
    );
    // Along a generator the near flank rises 3 degrees from square to the
    // axis and the far one 45: halfway down, the groove is as wide as the
    // sharp section says.
    let rho = 4.0 - depth / 2.0;
    let is_in = |z: f64| inside(&model, &threaded, at(rho, 0.3, z));
    let rises = entries(&model, &threaded, rho, 0.3, 1.0, 4.0);
    assert!(rises.len() >= 2, "{rises:?}");
    let falls = bisect(rises[0] - pitch + 1e-3, rises[0] - 1e-3, |z| !is_in(z));
    let width = form.root + depth / 2.0 * (near.tan() + far.tan());
    assert!(
        (rises[0] - falls - width).abs() < FITTED,
        "a groove {} wide halfway down, against {width}",
        rises[0] - falls
    );
}

/// The normal of `face`'s surface at its point nearest `p`.
fn normal_near(model: &Model, face: &Shape, p: Point) -> Vector {
    let data = model.node(face).unwrap().data().as_face().unwrap();
    let surface = model.geometry().surface(data.surface).unwrap();
    let foot = ogeom::geom::project_on_surface(surface, p, 16, T).unwrap();
    assert!(foot.distance < ROUNDED, "{p:?} is {} off", foot.distance);
    let (u, v) = foot.parameters;
    surface.normal_at(u, v, T).unwrap().vector()
}

/// A 55 degree form whose floor is one arc of radius `0.137329 p` tangent
/// to both flanks, as a Whitworth root: valid, the volume the sharp
/// section's moment less the two corners the arc rounds off, and every
/// edge between two of the groove's walls smooth.
#[test]
fn a_rounded_root_thread_measures_its_closed_form_and_is_smooth() {
    let mut model = Model::new();
    let shaft = make_cylinder(&mut model, Frame::WORLD, 4.0, 6.0, T)
        .unwrap()
        .shape;
    let side = cylindrical_face(&model, &shaft, 4.0);
    let pitch = 1.5;
    let lean = 27.5_f64.to_radians();
    // The fundamental triangle's height, a sixth of it cut off at each end.
    let h = pitch / (2.0 * lean.tan());
    let radius = h / 6.0 * lean.sin() / (1.0 - lean.sin());
    assert!((radius / pitch - 0.137_329).abs() < 1e-6);
    let form = ThreadForm {
        depth: 2.0 * h / 3.0,
        flank_angle: lean,
        crest: pitch / 6.0,
        root: pitch / 6.0,
        root_radius: radius,
        ..ThreadForm::metric(pitch)
    };
    let threaded = make_thread(&mut model, &shaft, &side, &form, T)
        .unwrap()
        .shape;
    let diagnosis = check(&model, &threaded, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    let floor = 4.0 - form.depth;
    let sliver = root_sliver(radius, lean, floor, 1.0);
    let want = removed(&form, 4.0, 6.0, true) - TAU / pitch * 6.0 * 2.0 * sliver;
    let got = PI * 16.0 * 6.0 - volume(&model, &threaded);
    assert!(
        (got - want).abs() < want * VOLUME,
        "removed {got} against {want}"
    );
    // The floor is the arc's lowest point, `depth` below the face.
    let rises = entries(&model, &threaded, 4.0 - form.depth / 2.0, 0.3, 1.0, 4.0);
    let middle = rises[0] - form.depth / 2.0 * lean.tan() - form.root / 2.0;
    let found = bisect(floor - 0.05, floor + 0.05, |rho| {
        inside(&model, &threaded, at(rho, 0.3, middle))
    });
    assert!((found - floor).abs() < ROUNDED, "the floor at {found}");

    // Each edge two walls share, flank to arc, is smooth: the section is
    // tangent there exactly, and the walls' normals agree along it within
    // what their fit keeps of that, against the 62.5 degree crease a sharp
    // floor corner leaves.
    assert_walls_smooth(&model, &threaded, 2);
}

/// Each edge two of the groove's walls share is smooth: the walls' normals
/// agree along it within what their fit keeps of the section's tangency.
/// At least `least` such edges.
fn assert_walls_smooth(model: &Model, threaded: &Shape, least: usize) {
    let walls = walls(model, threaded);
    let mut shared = 0;
    for (i, a) in walls.iter().enumerate() {
        let a_edges = explore_unique(model, a, ShapeType::Edge).unwrap();
        for b in &walls[i + 1..] {
            for edge in explore_unique(model, b, ShapeType::Edge).unwrap() {
                if !a_edges.iter().any(|e| e.is_same(&edge)) {
                    continue;
                }
                shared += 1;
                for p in along(model, &edge, 6) {
                    let (na, nb) = (normal_near(model, a, p), normal_near(model, b, p));
                    assert!(
                        na.cross(nb).magnitude() < SMOOTH,
                        "a crease of {} at {p:?}",
                        na.cross(nb).magnitude()
                    );
                }
            }
        }
    }
    assert!(shared >= least, "{shared} edges between walls");
}

/// Each edge two walls share within half the groove's depth of the face,
/// where the crest's arcs meet the land and the flanks, is smooth, as
/// [`assert_walls_smooth`]; `depth_at` is how far a point lies under the
/// face. The floor may be sharp. At least `least` such edges.
fn assert_crest_smooth(
    model: &Model,
    threaded: &Shape,
    depth_at: impl Fn(Point) -> f64,
    half: f64,
    least: usize,
) {
    let walls = walls(model, threaded);
    let mut shared = 0;
    for (i, a) in walls.iter().enumerate() {
        let a_edges = explore_unique(model, a, ShapeType::Edge).unwrap();
        for b in &walls[i + 1..] {
            for edge in explore_unique(model, b, ShapeType::Edge).unwrap() {
                if !a_edges.iter().any(|e| e.is_same(&edge)) {
                    continue;
                }
                let points = along(model, &edge, 6);
                if points.iter().any(|p| depth_at(*p) > half) {
                    continue;
                }
                shared += 1;
                for p in points {
                    let (na, nb) = (normal_near(model, a, p), normal_near(model, b, p));
                    assert!(
                        na.cross(nb).magnitude() < SMOOTH,
                        "a crease of {} at {p:?}",
                        na.cross(nb).magnitude()
                    );
                }
            }
        }
    }
    assert!(shared >= least, "{shared} edges between the crest's walls");
}

/// Points along an edge's curve over its range.
fn along(model: &Model, edge: &Shape, steps: u32) -> Vec<Point> {
    let ogeom::topo::NodeData::Edge(data) = model.node(edge).unwrap().data() else {
        panic!("not an edge");
    };
    let Some(ogeom::topo::EdgeRepr::Curve3d { curve, range, .. }) = data.curve3d() else {
        panic!("no curve");
    };
    let curve = model.geometry().curve(*curve).unwrap();
    (0..=steps)
        .map(|k| {
            let t = range.0 + (range.1 - range.0) * f64::from(k) / f64::from(steps);
            curve.point_at(t, T).unwrap()
        })
        .collect()
}

#[test]
fn root_arcs_wider_than_the_floor_are_refused_by_name() {
    let mut model = Model::new();
    let shaft = make_cylinder(&mut model, Frame::WORLD, 4.0, 6.0, T)
        .unwrap()
        .shape;
    let side = cylindrical_face(&model, &shaft, 4.0);
    let form = ThreadForm {
        root_radius: 0.5,
        ..ThreadForm::metric(1.25)
    };
    let refused = make_thread(&mut model, &shaft, &side, &form, T)
        .unwrap_err()
        .to_string();
    assert!(refused.contains("wider than its"), "{refused}");
}

/// The Whitworth form of the rounded-root test on a 1:16 taper, as the
/// taper pipe threads cut it. The section is drawn with its heights square
/// to the axis and sheared along the cone, so its root arc is an
/// elliptical arc; the shear keeps areas and, along the cone, carries
/// each point of the section to the cone's radius at its height plus its
/// own height. So the removed volume is the length times the cylinder's
/// measure at the mid-height radius, the rounded-off corners included, as
/// for a sharp tapered thread. Valid, and every edge between two of the
/// groove's walls smooth: a shear keeps the arc tangent to the flanks.
#[test]
#[ignore = "heavy"]
fn a_tapered_rounded_root_thread_measures_its_closed_form_and_is_smooth() {
    let mut model = Model::new();
    let (r0, h) = (8.0, 12.0);
    let r1 = r0 - TAPER * h;
    let frustum = make_cone(&mut model, Frame::WORLD, r0, r1, h, T)
        .unwrap()
        .shape;
    let side = conical_face(&model, &frustum);
    let pitch = 1.5;
    let lean = 27.5_f64.to_radians();
    let tall = pitch / (2.0 * lean.tan());
    let radius = tall / 6.0 * lean.sin() / (1.0 - lean.sin());
    let form = ThreadForm {
        depth: 2.0 * tall / 3.0,
        flank_angle: lean,
        crest: pitch / 6.0,
        root: pitch / 6.0,
        root_radius: radius,
        ..ThreadForm::metric(pitch)
    };
    let threaded = make_thread(&mut model, &frustum, &side, &form, T)
        .unwrap()
        .shape;
    let diagnosis = check(&model, &threaded, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    let middle = f64::midpoint(r0, r1);
    let sliver = root_sliver(radius, lean, middle - form.depth, 1.0);
    let want = removed(&form, middle, h, true) - TAU / pitch * h * 2.0 * sliver;
    let whole = PI * h / 3.0 * (r0 * r0 + r0 * r1 + r1 * r1);
    let got = whole - volume(&model, &threaded);
    assert!(
        (got - want).abs() < want * VOLUME,
        "removed {got} against {want}"
    );
    assert_walls_smooth(&model, &threaded, 2);
}

/// An ISO metric 1.5 pitch form whose land is rounded into each flank by
/// an arc of radius `0.1`, leaving part of the land flat.
/// That a rounded crest's put-back teeth took the grooves' flank surfaces:
/// some of `solid`'s faces lie on a spline surface equal, to the bit, to
/// another face's. Two fits of one wall are never equal to the bit, so
/// with each sweep fitting its own walls there are none.
fn assert_flanks_shared(model: &Model, solid: &Shape) {
    let splines: Vec<_> = explore_unique(model, solid, ShapeType::Face)
        .unwrap()
        .iter()
        .filter_map(|face| {
            let data = model.node(face).unwrap().data().as_face().unwrap();
            let mut surface = model.geometry().surface(data.surface).unwrap();
            while let SurfaceGeometry::Trimmed(t) = surface {
                surface = t.basis();
            }
            match surface {
                SurfaceGeometry::BSpline(spline) => Some((data.surface, spline.clone())),
                _ => None,
            }
        })
        .collect();
    let shared = splines
        .iter()
        .filter(|(id, spline)| splines.iter().any(|(other, s)| other != id && s == spline))
        .count();
    assert!(shared > 0, "no flank face on a surface the grooves share");
}

fn rounded_crest(pitch: f64) -> ThreadForm {
    ThreadForm {
        crest_radius: 0.1,
        ..ThreadForm::metric(pitch)
    }
}

/// The rounded-off corners of the land: each the same kite less sector as
/// a root corner ([`root_sliver`]), standing in the material from the face
/// rather than in the groove from its floor, so its radius falls with
/// depth on a shaft and grows on a bore.
#[test]
#[ignore = "heavy"]
fn a_rounded_crest_thread_measures_its_closed_form_and_is_smooth() {
    let mut model = Model::new();
    let shaft = make_cylinder(&mut model, Frame::WORLD, 4.0, 6.0, T)
        .unwrap()
        .shape;
    let side = cylindrical_face(&model, &shaft, 4.0);
    let form = rounded_crest(1.5);
    let threaded = make_thread(&mut model, &shaft, &side, &form, T)
        .unwrap()
        .shape;
    let diagnosis = check(&model, &threaded, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    assert_flanks_shared(&model, &threaded);
    let sliver = root_sliver(form.crest_radius, form.flank_angle, 4.0, -1.0);
    let want = removed(&form, 4.0, 6.0, true) + TAU / form.pitch * 6.0 * 2.0 * sliver;
    let got = PI * 16.0 * 6.0 - volume(&model, &threaded);
    assert!(
        (got - want).abs() < want * VOLUME,
        "removed {got} against {want}"
    );
    // A little under the face the material is the land left flat between
    // the two arcs, the crest less each arc's reach along it, and the way
    // each arc has run on past its end at that depth. The arc falls
    // steeply there, so a fitted wall's error widens a few times.
    let under = 0.02;
    let rho = 4.0 - under;
    let ups = entries(&model, &threaded, rho, 0.3, 1.0, 4.0);
    assert!(!ups.is_empty());
    let downs = bisect(ups[0] + 1e-4, ups[0] + 2.0 * form.crest, |z| {
        !inside(&model, &threaded, at(rho, 0.3, z))
    });
    let r = form.crest_radius;
    let reach = r * (FRAC_PI_6.cos() / (1.0 + FRAC_PI_6.sin()));
    let beyond = (r * r - (r - under).powi(2)).sqrt();
    let width = form.crest - 2.0 * (reach - beyond);
    assert!(
        (downs - ups[0] - width).abs() < 5.0 * ROUNDED,
        "land {} wide just under the face, against {width}",
        downs - ups[0]
    );
    let depth_at = |p: Point| 4.0 - p.x.hypot(p.y);
    assert_crest_smooth(&model, &threaded, depth_at, form.depth / 2.0, 2);
}

/// The rounded crest on a bore, as the internal metric form cuts it.
#[test]
#[ignore = "heavy"]
fn an_internal_rounded_crest_thread_measures_its_closed_form() {
    let mut model = Model::new();
    let plate = make_box(
        &mut model,
        Frame::new(Point::new(-10.0, -10.0, 0.0), Direction::Z, Direction::X, T).unwrap(),
        (20.0, 20.0, 6.0),
        T,
    )
    .unwrap()
    .shape;
    let hole = make_cylinder(
        &mut model,
        Frame::about(Point::new(0.0, 0.0, -1.0), Direction::Z),
        3.4,
        8.0,
        T,
    )
    .unwrap()
    .shape;
    let bored = ogeom::boolean::cut(&mut model, &plate, &hole, T)
        .unwrap()
        .shape;
    let bore = cylindrical_face(&model, &bored, 3.4);
    let form = ThreadForm {
        crest_radius: 0.15,
        ..ThreadForm::metric_internal(1.25).with_depth(0.6)
    };
    let threaded = make_thread(&mut model, &bored, &bore, &form, T)
        .unwrap()
        .shape;
    let diagnosis = check(&model, &threaded, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    let sliver = root_sliver(form.crest_radius, form.flank_angle, 3.4, 1.0);
    let want = removed(&form, 3.4, 6.0, false) + TAU / form.pitch * 6.0 * 2.0 * sliver;
    let got = 2400.0 - PI * 3.4 * 3.4 * 6.0 - volume(&model, &threaded);
    assert!(
        (got - want).abs() < want * VOLUME,
        "removed {got} against {want}"
    );
}

#[test]
fn crest_arcs_that_take_the_whole_land_or_meet_the_roots_are_refused_by_name() {
    let mut model = Model::new();
    let shaft = make_cylinder(&mut model, Frame::WORLD, 4.0, 6.0, T)
        .unwrap()
        .shape;
    let side = cylindrical_face(&model, &shaft, 4.0);
    // The metric crest is an eighth of the pitch; arcs of radius `p / 8`
    // reach `0.577 p / 8` each along it, more than half of it.
    let whole = ThreadForm {
        crest_radius: 1.5 / 8.0,
        ..ThreadForm::metric(1.5)
    };
    let refused = make_thread(&mut model, &shaft, &side, &whole, T)
        .unwrap_err()
        .to_string();
    assert!(refused.contains("along the land, past its"), "{refused}");
    // A wide land and a wide floor on a shallow groove: each pair of arcs
    // fits its own flat, but together they take more than the flank.
    let shallow = ThreadForm {
        pitch: 2.0,
        depth: 0.2,
        crest: 0.9,
        root: 2.0 - 0.9 - 0.4 * FRAC_PI_6.tan(),
        crest_radius: 0.3,
        root_radius: 0.3,
        ..ThreadForm::metric(2.0)
    };
    let refused = make_thread(&mut model, &shaft, &side, &shallow, T)
        .unwrap_err()
        .to_string();
    assert!(refused.contains("meet on"), "{refused}");
}

/// The rounded crest in a tapered bore: as on the tapered shaft, the
/// length times the bore's measure at the mid-height radius, the corners
/// standing in the material outside the bore.
#[test]
#[ignore = "heavy"]
fn a_tapered_internal_rounded_crest_thread_measures_its_closed_form() {
    let mut model = Model::new();
    let plate = make_box(
        &mut model,
        Frame::new(Point::new(-12.0, -12.0, 0.0), Direction::Z, Direction::X, T).unwrap(),
        (24.0, 24.0, 10.0),
        T,
    )
    .unwrap()
    .shape;
    let (r0, h) = (6.0, 10.0);
    let tool = make_cone(
        &mut model,
        Frame::about(Point::new(0.0, 0.0, -1.0), Direction::Z),
        r0 + TAPER,
        r0 - TAPER * (h + 1.0),
        h + 2.0,
        T,
    )
    .unwrap()
    .shape;
    let bored = ogeom::boolean::cut(&mut model, &plate, &tool, T)
        .unwrap()
        .shape;
    let bore = conical_face(&model, &bored);
    let form = ThreadForm {
        crest_radius: 0.1,
        ..ThreadForm::metric_internal(1.5).with_depth(0.7)
    };
    let threaded = make_thread(&mut model, &bored, &bore, &form, T)
        .unwrap()
        .shape;
    let diagnosis = check(&model, &threaded, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    let r1 = r0 - TAPER * h;
    let middle = f64::midpoint(r0, r1);
    let whole = 24.0 * 24.0 * h - PI * h / 3.0 * (r0 * r0 + r0 * r1 + r1 * r1);
    let sliver = root_sliver(form.crest_radius, form.flank_angle, middle, 1.0);
    let want = removed(&form, middle, h, false) + TAU / form.pitch * h * 2.0 * sliver;
    let got = whole - volume(&model, &threaded);
    assert!(
        (got - want).abs() < want * VOLUME,
        "removed {got} against {want}"
    );
}

/// The rounded crest on the 1:32 taper of the tapered thread: the shear
/// along the cone keeps areas and carries each point to the cone's radius
/// at its height plus its own height, so the removed volume is the length
/// times the cylinder's measure at the mid-height radius, the land's
/// rounded-off corners included.
#[test]
#[ignore = "heavy"]
fn a_tapered_rounded_crest_thread_measures_its_closed_form_and_is_smooth() {
    let mut model = Model::new();
    let (r0, h) = (8.0, 12.0);
    let r1 = r0 - TAPER * h;
    let frustum = make_cone(&mut model, Frame::WORLD, r0, r1, h, T)
        .unwrap()
        .shape;
    let side = conical_face(&model, &frustum);
    let form = rounded_crest(1.5);
    let threaded = make_thread(&mut model, &frustum, &side, &form, T)
        .unwrap()
        .shape;
    let diagnosis = check(&model, &threaded, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    assert_flanks_shared(&model, &threaded);
    let middle = f64::midpoint(r0, r1);
    let sliver = root_sliver(form.crest_radius, form.flank_angle, middle, -1.0);
    let want = removed(&form, middle, h, true) + TAU / form.pitch * h * 2.0 * sliver;
    let whole = PI * h / 3.0 * (r0 * r0 + r0 * r1 + r1 * r1);
    let got = whole - volume(&model, &threaded);
    assert!(
        (got - want).abs() < want * VOLUME,
        "removed {got} against {want}"
    );
    let depth_at = |p: Point| r0 - TAPER * p.z - p.x.hypot(p.y);
    assert_crest_smooth(&model, &threaded, depth_at, form.depth / 2.0, 2);
}

/// A shaft of radius 4, 6 tall, its top edge chamfered 0.75 by 45 degrees:
/// the cylinder from its base to 5.25 and the chamfer's cone above it.
fn chamfered_shaft(model: &mut Model) -> Shape {
    let body = make_cylinder(model, Frame::WORLD, 4.0, 5.25, T)
        .unwrap()
        .shape;
    let tip = make_cone(
        model,
        Frame::about(Point::new(0.0, 0.0, 5.25), Direction::Z),
        4.0,
        3.25,
        0.75,
        T,
    )
    .unwrap()
    .shape;
    ogeom::boolean::fuse(model, &body, &tip, T).unwrap().shape
}

/// M8 x 1.25 from the free base of a shaft whose top is chamfered, over
/// the cylinder's whole length: the groove runs on through the chamfer and
/// out of the top, as a die cuts it, rather than ending square where the
/// cylinder meets the chamfer. Cutting the groove and turning the chamfer
/// commute, so the result is the plain 6 tall shaft threaded over its
/// whole length, its top then turned to the chamfer: the same volume, and
/// a groove in the chamfer where the plain shaft's groove passes it.
#[test]
fn a_thread_runs_on_through_a_chamfer_past_its_face() {
    let form = ThreadForm::metric(1.25);
    let mut model = Model::new();
    let shaft = chamfered_shaft(&mut model);
    let side = cylindrical_face(&model, &shaft, 4.0);
    let threaded = make_thread(&mut model, &shaft, &side, &form, T)
        .unwrap()
        .shape;
    let diagnosis = check(&model, &threaded, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");

    let plain = make_cylinder(&mut model, Frame::WORLD, 4.0, 6.0, T)
        .unwrap()
        .shape;
    let plain_side = cylindrical_face(&model, &plain, 4.0);
    let plain_threaded = make_thread(&mut model, &plain, &plain_side, &form, T)
        .unwrap()
        .shape;
    let blank = chamfered_shaft(&mut model);
    let turned = ogeom::boolean::common(&mut model, &plain_threaded, &blank, T)
        .unwrap()
        .shape;
    let (got, want) = (volume(&model, &threaded), volume(&model, &turned));
    let taken = volume(&model, &blank) - want;
    assert!(
        (got - want).abs() < taken * VOLUME,
        "{got} against {want}, {taken} taken"
    );
    // On its own geometry: the groove's floor, `depth` in from the face,
    // leaves the 45 degree chamfer where the chamfer comes `depth` in, as
    // far up as the groove reaches; the walls start at the free base.
    let (lo, hi) = span_of(&model, &walls(&model, &threaded));
    assert!(
        lo.abs() < 1e-9 && (hi - (5.25 + form.depth)).abs() < FITTED,
        "walls over {lo}..{hi}, the floor leaving the chamfer at {}",
        5.25 + form.depth
    );
    // Halfway down the groove where it crosses the chamfer's middle, the
    // plain shaft threaded and turned holds no material: neither does the
    // thread run on.
    let z = 5.625;
    let rho = 4.0 - 0.375 - 0.2;
    let groove = (0..360)
        .map(|k| f64::from(k) * TAU / 360.0)
        .find(|&theta| !inside(&model, &turned, at(rho, theta, z)))
        .expect("the turned thread's groove crosses the chamfer");
    assert!(!inside(&model, &threaded, at(rho, groove, z)));
}

/// A thread from the free base of an M8 shaft over its whole 5 long face,
/// with what the solid carries on with past the face's top end: the groove
/// stops square there, its walls reaching 5, unless the solid stays
/// within the face's surface run on. Returns the threaded solid.
fn threaded_to_five(model: &mut Model, part: &Shape) -> Shape {
    threaded_to_five_on(model, part, 4.0)
}

/// [`threaded_to_five`] on the face of `radius`.
fn threaded_to_five_on(model: &mut Model, part: &Shape, radius: f64) -> Shape {
    let side = cylindrical_face(model, part, radius);
    let form = ThreadForm::metric(1.25);
    let threaded = make_thread(model, part, &side, &form, T).unwrap().shape;
    let diagnosis = check(model, &threaded, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    let (lo, hi) = span_of(model, &walls(model, &threaded));
    assert!(
        lo.abs() < 1e-9 && (hi - 5.0).abs() < FITTED,
        "walls over {lo}..{hi}"
    );
    threaded
}

fn fused(model: &mut Model, parts: &[Shape]) -> Shape {
    let mut whole = parts[0].clone();
    for part in &parts[1..] {
        whole = ogeom::boolean::fuse(model, &whole, part, T).unwrap().shape;
    }
    whole
}

fn cylinder_from(model: &mut Model, z: f64, radius: f64, height: f64) -> Shape {
    make_cylinder(
        model,
        Frame::about(Point::new(0.0, 0.0, z), Direction::Z),
        radius,
        height,
        T,
    )
    .unwrap()
    .shape
}

/// Past the threaded face a pin a little narrower than the face, above the
/// groove's floor, runs 15 on, and a collar 0.05 thick stands on it 7
/// along. Any sampling of the pin's length thinner than that misses the
/// collar; the collar stops the groove at the face's end, and stays whole.
#[test]
fn a_thin_collar_far_past_the_face_stops_the_thread() {
    let mut model = Model::new();
    let parts = [
        cylinder_from(&mut model, 0.0, 4.0, 5.0),
        cylinder_from(&mut model, 5.0, 3.8, 15.0),
        cylinder_from(&mut model, 12.0, 6.0, 0.05),
    ];
    let part = fused(&mut model, &parts);
    let threaded = threaded_to_five(&mut model, &part);
    for k in 0..12 {
        let theta = f64::from(k) * TAU / 12.0;
        assert!(inside(&model, &threaded, at(3.9, theta, 12.025)));
    }
}

/// A lug standing on the chamfer of the shaft's top, at one place round
/// the axis: it stands over the face's surface run on, so the groove stops
/// at the face's end however the lug lies to any one section, and the lug
/// stays whole.
#[test]
fn a_lug_past_the_face_stops_the_thread_wherever_it_stands() {
    let mut model = Model::new();
    let shaft = make_cylinder(&mut model, Frame::WORLD, 4.0, 5.0, T)
        .unwrap()
        .shape;
    let tip = make_cone(
        &mut model,
        Frame::about(Point::new(0.0, 0.0, 5.0), Direction::Z),
        4.0,
        3.0,
        1.0,
        T,
    )
    .unwrap()
    .shape;
    let lug = make_box(
        &mut model,
        Frame::new(Point::new(-0.3, 3.0, 5.2), Direction::Z, Direction::X, T).unwrap(),
        (0.6, 1.6, 0.5),
        T,
    )
    .unwrap()
    .shape;
    let part = fused(&mut model, &[shaft, tip, lug]);
    let threaded = threaded_to_five(&mut model, &part);
    assert!(inside(&model, &threaded, at(4.4, PI / 2.0, 5.45)));
}

/// A shaft split across its length into two faces on one cylinder: the
/// lower face bounds its thread, though nothing stands over the cylinder
/// past it.
#[test]
fn a_thread_stops_where_its_cylinder_carries_on_as_another_face() {
    let mut model = Model::new();
    let parts = [
        cylinder_from(&mut model, 0.0, 4.0, 5.0),
        cylinder_from(&mut model, 5.0, 4.0, 3.0),
    ];
    let part = fused(&mut model, &parts);
    let sides = explore_unique(&model, &part, ShapeType::Face)
        .unwrap()
        .into_iter()
        .filter(|f| on_cylinder(&model, f, 4.0))
        .count();
    assert_eq!(sides, 2, "the cylinder in two faces");
    let lower = explore_unique(&model, &part, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| {
            on_cylinder(&model, f, 4.0) && extent_along(&model, f, z_axis(), T).unwrap().0 < 1.0
        })
        .unwrap();
    let form = ThreadForm::metric(1.25);
    let threaded = make_thread(&mut model, &part, &lower, &form, T)
        .unwrap()
        .shape;
    let diagnosis = check(&model, &threaded, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    let (lo, hi) = span_of(&model, &walls(&model, &threaded));
    assert!(
        lo.abs() < 1e-9 && (hi - 5.0).abs() < FITTED,
        "walls over {lo}..{hi}"
    );
}

/// An internal thread up a bore 4 in radius from the plate's free base,
/// the bore's top countersunk 0.75 at 45 degrees: the groove runs on
/// through the countersink and out of the top, its floor, `depth` out
/// from the bore, leaving the countersink where it widens by `depth`.
#[test]
fn an_internal_thread_runs_on_through_a_countersink() {
    let mut model = Model::new();
    let plate = make_box(
        &mut model,
        Frame::new(Point::new(-10.0, -10.0, 0.0), Direction::Z, Direction::X, T).unwrap(),
        (20.0, 20.0, 6.0),
        T,
    )
    .unwrap()
    .shape;
    let hole = cylinder_from(&mut model, -1.0, 4.0, 8.0);
    let sink = make_cone(
        &mut model,
        Frame::about(Point::new(0.0, 0.0, 5.25), Direction::Z),
        4.0,
        5.0,
        1.0,
        T,
    )
    .unwrap()
    .shape;
    let bored = ogeom::boolean::cut(&mut model, &plate, &hole, T)
        .unwrap()
        .shape;
    let sunk = ogeom::boolean::cut(&mut model, &bored, &sink, T)
        .unwrap()
        .shape;
    let bore = cylindrical_face(&model, &sunk, 4.0);
    let form = ThreadForm::metric_internal(1.25);
    let threaded = make_thread(&mut model, &sunk, &bore, &form, T)
        .unwrap()
        .shape;
    let diagnosis = check(&model, &threaded, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    let (lo, hi) = span_of(&model, &walls(&model, &threaded));
    assert!(
        lo.abs() < 1e-9 && (hi - (5.25 + form.depth)).abs() < FITTED,
        "walls over {lo}..{hi}, the floor leaving the countersink at {}",
        5.25 + form.depth
    );
}

/// Past the threaded face, 3.99 in radius, a shank 4 in radius: it stands
/// a hundredth over the face's surface run on, thinner than any band
/// started above that surface, and stops the groove at the face's end. A
/// shank a thousandth under the surface stops it too: the groove would
/// run on into it all but whole. Either shank stays whole.
#[test]
fn a_shank_stepped_up_or_down_a_hair_stops_the_thread() {
    for shank in [4.0, 3.989] {
        let mut model = Model::new();
        let parts = [
            cylinder_from(&mut model, 0.0, 3.99, 5.0),
            cylinder_from(&mut model, 5.0, shank, 5.0),
        ];
        let part = fused(&mut model, &parts);
        let threaded = threaded_to_five_on(&mut model, &part, 3.99);
        for k in 0..12 {
            let theta = f64::from(k) * TAU / 12.0;
            assert!(
                inside(&model, &threaded, at(shank - 0.3, theta, 7.0)),
                "the shank of radius {shank} cut at {theta}"
            );
        }
    }
}

/// Past the threaded face an undercut narrower than the groove's floor and
/// shorter than the groove's run past an end, then a shank flush with the
/// face, on the face's own cylinder but no
/// neighbour of the face: the band over the surface run on only touches
/// the shank, and the shank bounds the thread at the face's end.
#[test]
fn a_flush_shank_past_an_undercut_stops_the_thread() {
    let mut model = Model::new();
    let parts = [
        cylinder_from(&mut model, 0.0, 4.0, 5.0),
        cylinder_from(&mut model, 5.0, 3.0, 0.2),
        cylinder_from(&mut model, 5.2, 4.0, 4.8),
    ];
    let part = fused(&mut model, &parts);
    let lower = explore_unique(&model, &part, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| {
            on_cylinder(&model, f, 4.0) && extent_along(&model, f, z_axis(), T).unwrap().0 < 1.0
        })
        .unwrap();
    let form = ThreadForm::metric(1.25);
    let threaded = make_thread(&mut model, &part, &lower, &form, T)
        .unwrap()
        .shape;
    let diagnosis = check(&model, &threaded, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    let (lo, hi) = span_of(&model, &walls(&model, &threaded));
    assert!(
        lo.abs() < 1e-9 && (hi - 5.0).abs() < FITTED,
        "walls over {lo}..{hi}"
    );
    for k in 0..12 {
        let theta = f64::from(k) * TAU / 12.0;
        assert!(inside(&model, &threaded, at(3.7, theta, 8.0)));
    }
}

/// Past the threaded face a tip tapering in by one in a thousand over 1000,
/// and halfway along it a lug standing 0.1 over the face's surface run on:
/// far smaller than the band over that tip, it still stops the groove at
/// the face's end, and stays whole.
#[test]
fn a_small_lug_far_along_a_long_tip_stops_the_thread() {
    let mut model = Model::new();
    let shaft = cylinder_from(&mut model, 0.0, 4.0, 5.0);
    let tip = make_cone(
        &mut model,
        Frame::about(Point::new(0.0, 0.0, 5.0), Direction::Z),
        4.0,
        3.0,
        1000.0,
        T,
    )
    .unwrap()
    .shape;
    let lug = make_box(
        &mut model,
        Frame::new(Point::new(-0.05, 3.4, 505.0), Direction::Z, Direction::X, T).unwrap(),
        (0.1, 0.7, 0.1),
        T,
    )
    .unwrap()
    .shape;
    let part = fused(&mut model, &[shaft, tip, lug]);
    let threaded = threaded_to_five(&mut model, &part);
    assert!(inside(&model, &threaded, at(4.05, PI / 2.0, 505.05)));
}

/// A shaft split across its length into two faces of one radius whose
/// axes stand 2e-7 apart: the upper face is the lower one's surface
/// carried on, and bounds its thread.
#[test]
fn a_split_face_a_hair_off_the_axis_stops_the_thread() {
    let mut model = Model::new();
    let lower = cylinder_from(&mut model, 0.0, 4.0, 5.0);
    let upper = make_cylinder(
        &mut model,
        Frame::about(Point::new(2e-7, 0.0, 5.0), Direction::Z),
        4.0,
        3.0,
        T,
    )
    .unwrap()
    .shape;
    let part = fused(&mut model, &[lower, upper]);
    let face = explore_unique(&model, &part, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| {
            on_cylinder(&model, f, 4.0) && extent_along(&model, f, z_axis(), T).unwrap().0 < 1.0
        })
        .unwrap();
    let form = ThreadForm::metric(1.25);
    let threaded = make_thread(&mut model, &part, &face, &form, T)
        .unwrap()
        .shape;
    let diagnosis = check(&model, &threaded, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    let (lo, hi) = span_of(&model, &walls(&model, &threaded));
    assert!(
        lo.abs() < 1e-9 && (hi - 5.0).abs() < FITTED,
        "walls over {lo}..{hi}"
    );
}

/// Past the threaded face a tip tapering in at 5 degrees, inside the
/// face's surface run on: the groove runs on through it and out, its floor
/// leaving the taper where the taper has come in by the groove's depth.
#[test]
fn a_thread_runs_on_through_a_gentle_taper() {
    let lean = 5.0_f64.to_radians();
    let mut model = Model::new();
    let shaft = cylinder_from(&mut model, 0.0, 4.0, 5.0);
    let tip = make_cone(
        &mut model,
        Frame::about(Point::new(0.0, 0.0, 5.0), Direction::Z),
        4.0,
        4.0 - 10.0 * lean.tan(),
        10.0,
        T,
    )
    .unwrap()
    .shape;
    let part = fused(&mut model, &[shaft, tip]);
    let side = cylindrical_face(&model, &part, 4.0);
    let form = ThreadForm::metric(1.25);
    let threaded = make_thread(&mut model, &part, &side, &form, T)
        .unwrap()
        .shape;
    let diagnosis = check(&model, &threaded, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    let (lo, hi) = span_of(&model, &walls(&model, &threaded));
    let leaves = 5.0 + form.depth / lean.tan();
    assert!(
        lo.abs() < 1e-9 && (hi - leaves).abs() < 1e-4,
        "walls over {lo}..{hi}, the floor leaving the taper at {leaves}"
    );
}

/// Past the threaded face a tip tapering in at 5 degrees, and on it a
/// spherical boss of radius 2 whose cap stands 0.01 over the face's
/// surface run on, lower than the cap's mesh sags: low and smooth, it still stops the groove at the
/// face's end, and stays whole. (The boss's sphere is no wall of the
/// groove, so the walls' span is not read here.)
#[test]
fn a_low_spherical_boss_past_the_face_stops_the_thread() {
    let lean = 5.0_f64.to_radians();
    let mut model = Model::new();
    let shaft = cylinder_from(&mut model, 0.0, 4.0, 5.0);
    let tip = make_cone(
        &mut model,
        Frame::about(Point::new(0.0, 0.0, 5.0), Direction::Z),
        4.0,
        4.0 - 10.0 * lean.tan(),
        10.0,
        T,
    )
    .unwrap()
    .shape;
    let boss = ogeom::algo::make_sphere(
        &mut model,
        Frame::about(Point::new(0.0, 2.01, 8.0), Direction::Z),
        2.0,
        T,
    )
    .unwrap()
    .shape;
    let part = fused(&mut model, &[shaft, tip, boss]);
    let side = cylindrical_face(&model, &part, 4.0);
    let form = ThreadForm::metric(1.25);
    let threaded = make_thread(&mut model, &part, &side, &form, T)
        .unwrap()
        .shape;
    let diagnosis = check(&model, &threaded, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    // Halfway down a groove's depth, the tip past the face's end is whole
    // all round: no groove ran on into it. The boss is whole too.
    for k in 0..24 {
        let theta = f64::from(k) * TAU / 24.0;
        for z in [5.3, 5.9, 6.5] {
            assert!(
                inside(&model, &threaded, at(4.0 - form.depth / 2.0, theta, z)),
                "grooved past the end at {theta}, {z}"
            );
        }
    }
    assert!(inside(&model, &threaded, at(4.005, PI / 2.0, 8.0)));
}

/// A Whitworth form, its 55 degree flanks rounded at crest and root by
/// arcs of `0.137329 p`, which take the whole land and floor: the arcs
/// leave less than a micrometre of either, narrower than the walls are
/// fitted to, and each pair is drawn as one arc ([`one_arc`]). The rounded teeth put
/// back on the turned-down band meet the end plane square to the axis,
/// and measure the closed form, the crest's corners taken away and the
/// root's left standing.
#[test]
#[ignore = "heavy"]
fn a_whitworth_form_rounds_its_whole_crest_and_root() {
    let (radius, length) = (6.35, 4.0);
    let (pitch, lean) = (1.27, 27.5f64.to_radians());
    let depth = 0.640_327 * pitch;
    // The crest and the root share what the flanks leave of the pitch.
    let flat = 2.0f64.mul_add(-depth * lean.tan(), pitch) / 2.0;
    let form = ThreadForm {
        pitch,
        depth,
        flank_angle: lean,
        far_flank_angle: None,
        crest: flat,
        root: flat,
        root_radius: 0.137_329 * pitch,
        crest_radius: 0.137_329 * pitch,
        left_handed: false,
        starts: 1,
        length: None,
        from_far_end: false,
        run_out: 0.0,
        chamfer: false,
    };
    let mut model = Model::new();
    let shaft = make_cylinder(&mut model, Frame::WORLD, radius, length, T)
        .unwrap()
        .shape;
    let side = cylindrical_face(&model, &shaft, radius);
    let threaded = make_thread(&mut model, &shaft, &side, &form, T)
        .unwrap()
        .shape;
    let diagnosis = check(&model, &threaded, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    let crest = root_sliver(one_arc(flat, lean, lean), lean, radius, -1.0);
    let root = root_sliver(one_arc(flat, lean, lean), lean, radius - form.depth, 1.0);
    let want = removed(&form, radius, length, true) + TAU / pitch * length * 2.0 * (crest - root);
    let got = PI * radius * radius * length - volume(&model, &threaded);
    assert!(
        (got - want).abs() < want * VOLUME,
        "removed {got} against {want}"
    );
}

/// The radius of the one circle tangent to a flat `width` wide and to the
/// two flanks leaning `a` and `b` off square to it: from each corner the
/// two tangent points stand `r tan(pi/4 - lean/2)` along the flat, and the
/// two reaches meet.
fn one_arc(width: f64, a: f64, b: f64) -> f64 {
    let per = |lean: f64| (core::f64::consts::FRAC_PI_4 - lean / 2.0).tan();
    width / (per(a) + per(b))
}

/// The radius whose arcs, rounding a flat `width` wide into flanks leaning
/// `a` and `b`, leave `left` of it flat.
fn leaving(width: f64, left: f64, a: f64, b: f64) -> f64 {
    one_arc(width - left, a, b)
}

/// A buttress form, its near flank leaning 3 degrees and its far one 45,
/// rounded at crest and root by arcs that leave five thousandths of a
/// micrometre of each flat, under the walls' fit: each pair is drawn as
/// the one arc tangent to the flat and both flanks, and the solid is
/// valid and measures the closed form, each corner by its own flank.
#[test]
#[ignore = "heavy"]
fn a_buttress_form_draws_arcs_that_nearly_take_their_flats_as_one() {
    let mut model = Model::new();
    let shaft = make_cylinder(&mut model, Frame::WORLD, 4.0, 6.0, T)
        .unwrap()
        .shape;
    let side = cylindrical_face(&model, &shaft, 4.0);
    let (pitch, depth, crest) = (1.5, 0.8, 0.35);
    let (near, far) = (3.0_f64.to_radians(), 45.0_f64.to_radians());
    let root = pitch - crest - depth * (near.tan() + far.tan());
    let form = ThreadForm {
        depth,
        flank_angle: near,
        far_flank_angle: Some(far),
        crest,
        root,
        crest_radius: leaving(crest, 5e-6, near, far),
        root_radius: leaving(root, 5e-6, near, far),
        ..ThreadForm::metric(pitch)
    };
    let threaded = make_thread(&mut model, &shaft, &side, &form, T)
        .unwrap()
        .shape;
    let diagnosis = check(&model, &threaded, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    let (rc, rr) = (one_arc(crest, near, far), one_arc(root, near, far));
    let floor = 4.0 - depth;
    let corners = [near, far]
        .iter()
        .map(|&lean| root_sliver(rc, lean, 4.0, -1.0) - root_sliver(rr, lean, floor, 1.0))
        .sum::<f64>();
    let want = removed(&form, 4.0, 6.0, true) + TAU / pitch * 6.0 * corners;
    let got = PI * 16.0 * 6.0 - volume(&model, &threaded);
    assert!(
        (got - want).abs() < want * VOLUME,
        "removed {got} against {want}"
    );
    assert_walls_smooth(&model, &threaded, 2);
}

/// On a tapered shaft, crest arcs leaving five thousandths of a micrometre
/// of the land are one arc, sheared along the cone as the others are: the
/// solid is valid and measures the closed form at the mid-height radius.
#[test]
#[ignore = "heavy"]
fn a_tapered_crest_whose_arcs_nearly_take_the_land_is_one_arc() {
    let mut model = Model::new();
    let (r0, h) = (8.0, 12.0);
    let r1 = r0 - TAPER * h;
    let frustum = make_cone(&mut model, Frame::WORLD, r0, r1, h, T)
        .unwrap()
        .shape;
    let side = conical_face(&model, &frustum);
    let metric = ThreadForm::metric(1.5);
    let lean = metric.flank_angle;
    let form = ThreadForm {
        crest_radius: leaving(metric.crest, 5e-6, lean, lean),
        ..metric
    };
    let threaded = make_thread(&mut model, &frustum, &side, &form, T)
        .unwrap()
        .shape;
    let diagnosis = check(&model, &threaded, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    let middle = f64::midpoint(r0, r1);
    let sliver = root_sliver(one_arc(form.crest, lean, lean), lean, middle, -1.0);
    let want = removed(&form, middle, h, true) + TAU / form.pitch * h * 2.0 * sliver;
    let whole = PI * h / 3.0 * (r0 * r0 + r0 * r1 + r1 * r1);
    let got = whole - volume(&model, &threaded);
    assert!(
        (got - want).abs() < want * VOLUME,
        "removed {got} against {want}"
    );
}

/// Crest arcs that nearly take the land, on a shaft chamfered before it is
/// threaded: the teeth are put back as one arc each under the chamfer's
/// cone too, and the solid matches the closed form.
#[test]
#[ignore = "heavy"]
fn a_crest_whose_arcs_nearly_take_the_land_runs_on_under_a_chamfer() {
    let mut model = Model::new();
    let metric = ThreadForm::metric(1.25);
    let lean = metric.flank_angle;
    let form = ThreadForm {
        from_far_end: true,
        crest_radius: leaving(metric.crest, 5e-6, lean, lean),
        ..metric
    };
    let (r, h) = (4.0_f64, form.depth);
    let pin = make_cylinder(&mut model, Frame::WORLD, r, 5.0 - h, T)
        .unwrap()
        .shape;
    let top = make_cone(
        &mut model,
        Frame::about(Point::new(0.0, 0.0, 5.0 - h), Direction::Z),
        r,
        r - h,
        h,
        T,
    )
    .unwrap()
    .shape;
    let shaft = ogeom::boolean::fuse(&mut model, &pin, &top, T)
        .unwrap()
        .shape;
    let side = cylindrical_face(&model, &shaft, r);
    let threaded = make_thread(&mut model, &shaft, &side, &form, T)
        .unwrap()
        .shape;
    let diagnosis = check(&model, &threaded, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    let drawn = ThreadForm {
        crest_radius: one_arc(form.crest, lean, lean),
        ..form
    };
    let cone = PI * (r * r * h - (r.powi(3) - (r - h).powi(3)) / 3.0);
    let (_, g1) = moments(&form, r - h, 1.0);
    let corners = crest_corners(&drawn, r, -1.0, |m0, m1| (5.0 - h) * m0 + m1);
    let want = removed(&form, r, 5.0, true) - TAU / form.pitch * g1 + corners;
    let got = PI * r * r * 5.0 - cone - volume(&model, &threaded);
    assert!(
        (got - want).abs() < want * VOLUME,
        "removed {got} against {want}"
    );
}

/// A flat milled deeper than the band the teeth are turned down over but
/// within the depth they are put back to: the teeth put back would fill
/// it, so it is refused by name.
#[test]
fn a_rounded_crest_over_a_flat_under_the_turned_down_band_is_refused_by_name() {
    let mut model = Model::new();
    let shaft = make_cylinder(&mut model, Frame::WORLD, 4.0, 6.0, T)
        .unwrap()
        .shape;
    let form = rounded_crest(1.25);
    // The teeth are turned down halfway from the crest arcs' ends to the
    // floor, and put back halfway on from there.
    let reach = form.crest_radius * (core::f64::consts::FRAC_PI_4 - form.flank_angle / 2.0).tan();
    let crest_drop = reach * form.flank_angle.cos();
    let under = f64::midpoint(crest_drop, form.depth);
    let deep = f64::midpoint(under, f64::midpoint(under, form.depth));
    let cutter = make_box(
        &mut model,
        Frame::new(
            Point::new(4.0 - deep, -5.0, 2.0),
            Direction::Z,
            Direction::X,
            T,
        )
        .unwrap(),
        (2.0, 10.0, 2.0),
        T,
    )
    .unwrap()
    .shape;
    let milled = ogeom::boolean::cut(&mut model, &shaft, &cutter, T)
        .unwrap()
        .shape;
    let side = cylindrical_face(&model, &milled, 4.0);
    let err = make_thread(&mut model, &milled, &side, &form, T)
        .expect_err("a rounded crest over a flat under the band");
    assert!(
        err.to_string().contains("plain stretch of the face"),
        "{err}"
    );
}

/// A shallow wide groove, its crest and root rounded by arcs of nearly
/// its depth, so the straight flank left between them is under a
/// micrometre: under sixty-four times the walls' fit it is refused by
/// name; a little over, it builds valid, measuring the closed form.
#[test]
#[ignore = "heavy"]
fn a_straight_flank_shorter_than_sixty_four_fits_is_refused_and_one_longer_builds() {
    let mut model = Model::new();
    let shaft = make_cylinder(&mut model, Frame::WORLD, 4.0, 6.0, T)
        .unwrap()
        .shape;
    let side = cylindrical_face(&model, &shaft, 4.0);
    let (pitch, depth) = (2.0, 0.3);
    let flat = (pitch - 2.0 * depth * FRAC_PI_6.tan()) / 2.0;
    // Each arc ends `r cos(30) tan(30)` = `r / 2` off its flat along the
    // flank's height, so two of radius `depth - left` leave `left`.
    let with_left = |left: f64| ThreadForm {
        pitch,
        depth,
        crest: flat,
        root: flat,
        crest_radius: depth - left,
        root_radius: depth - left,
        ..ThreadForm::metric(pitch)
    };
    let fit = 100.0 * T.confusion();
    let refused = make_thread(&mut model, &shaft, &side, &with_left(63.9 * fit), T)
        .expect_err("a straight flank under sixty-four fits")
        .to_string();
    assert!(refused.contains("of straight flank"), "{refused}");
    let form = with_left(66.0 * fit);
    let threaded = make_thread(&mut model, &shaft, &side, &form, T)
        .unwrap()
        .shape;
    let diagnosis = check(&model, &threaded, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    let lean = form.flank_angle;
    let sliver = root_sliver(form.crest_radius, lean, 4.0, -1.0)
        - root_sliver(form.root_radius, lean, 4.0 - depth, 1.0);
    let want = removed(&form, 4.0, 6.0, true) + TAU / pitch * 6.0 * 2.0 * sliver;
    let got = PI * 16.0 * 6.0 - volume(&model, &threaded);
    assert!(
        (got - want).abs() < want * VOLUME,
        "removed {got} against {want}"
    );
}

/// `base` with crest and root arcs of one radius, sized so the straight
/// flank left between them on the steeper flank is `left`: an arc tangent
/// to a flat and a flank leaning `a` ends `r (1 - sin a)` off the flat
/// along the depth.
fn with_straight_flank(base: ThreadForm, left: f64) -> ThreadForm {
    let lean = base
        .flank_angle
        .min(base.far_flank_angle.unwrap_or(base.flank_angle));
    let radius = (base.depth - left) / (2.0 * (1.0 - lean.sin()));
    ThreadForm {
        crest_radius: radius,
        root_radius: radius,
        ..base
    }
}

/// A rounded crest on `base` over `side` of `solid`, its straight flank
/// just under sixty-four fits, refused by name; just over, one valid solid.
fn assert_straight_flank_bound(model: &mut Model, solid: &Shape, side: &Shape, base: ThreadForm) {
    let fit = 100.0 * T.confusion();
    let refused = make_thread(
        model,
        solid,
        side,
        &with_straight_flank(base, 63.9 * fit),
        T,
    )
    .expect_err("a straight flank under sixty-four fits")
    .to_string();
    assert!(refused.contains("of straight flank"), "{refused}");
    let threaded = make_thread(
        model,
        solid,
        side,
        &with_straight_flank(base, 66.0 * fit),
        T,
    )
    .unwrap()
    .shape;
    let diagnosis = check(model, &threaded, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    assert_eq!(
        explore_unique(model, &threaded, ShapeType::Solid)
            .unwrap()
            .len(),
        1
    );
}

/// A shallow buttress form, its near flank leaning 3 degrees and its far
/// one 45, the straight flank on the near one at the bound.
#[test]
#[ignore = "heavy"]
fn a_buttress_straight_flank_at_sixty_four_fits_is_refused_under_and_builds_over() {
    let mut model = Model::new();
    let shaft = make_cylinder(&mut model, Frame::WORLD, 4.0, 6.0, T)
        .unwrap()
        .shape;
    let side = cylindrical_face(&model, &shaft, 4.0);
    let (pitch, depth) = (2.0, 0.3);
    let (near, far) = (3.0_f64.to_radians(), 45.0_f64.to_radians());
    let flat = (pitch - depth * (near.tan() + far.tan())) / 2.0;
    let base = ThreadForm {
        depth,
        flank_angle: near,
        far_flank_angle: Some(far),
        crest: flat,
        root: flat,
        ..ThreadForm::metric(pitch)
    };
    assert_straight_flank_bound(&mut model, &shaft, &side, base);
}

/// The metric form's shallow wide groove over a frustum, the straight
/// flank at the bound.
#[test]
#[ignore = "heavy"]
fn a_tapered_straight_flank_at_sixty_four_fits_is_refused_under_and_builds_over() {
    let mut model = Model::new();
    let (r0, h) = (4.0, 6.0);
    let frustum = make_cone(&mut model, Frame::WORLD, r0, r0 - TAPER * h, h, T)
        .unwrap()
        .shape;
    let side = conical_face(&model, &frustum);
    let (pitch, depth) = (2.0, 0.3);
    let flat = (pitch - 2.0 * depth * FRAC_PI_6.tan()) / 2.0;
    let base = ThreadForm {
        depth,
        crest: flat,
        root: flat,
        ..ThreadForm::metric(pitch)
    };
    assert_straight_flank_bound(&mut model, &frustum, &side, base);
}
