//! Shelling a square-to-circle loft whose sections start a quarter turn and
//! more apart: each side face twists until its chart pinches to a point
//! with no normal, and no wall of any thickness is offset from it. The
//! refusal names the fold there, though the curvature probes step over it.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use core::f64::consts::{FRAC_1_SQRT_2, PI};

use ogeom_core::{OgeomError, Tolerances};
use ogeom_math::{Circle, Direction, Frame, Point, Vector};
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// A 30 square at z = 0 lofted to a circle of radius 10 at z = 30, the
/// circle starting on +x while the square starts at its (-15, -15) corner.
fn twisted_loft(model: &mut Model) -> Shape {
    let square = ogeom_algo::make_polygon(
        model,
        &[
            Point::new(-15.0, -15.0, 0.0),
            Point::new(15.0, -15.0, 0.0),
            Point::new(15.0, 15.0, 0.0),
            Point::new(-15.0, 15.0, 0.0),
        ],
        true,
        T,
    )
    .unwrap()
    .shape;
    let top = Frame::new(Point::new(0.0, 0.0, 30.0), Direction::Z, Direction::X, T).unwrap();
    let circle = Circle::new(top, 10.0, T).unwrap();
    let edge = ogeom_algo::make_edge(
        model,
        ogeom_geom::CircleCurve::new(circle).into(),
        (0.0, 2.0 * PI),
        T,
    )
    .unwrap()
    .shape;
    let ring = ogeom_algo::make_wire(model, &[edge], T).unwrap().shape;
    ogeom_offset::make_loft_solid(model, &[square, ring], &[], false, T)
        .unwrap()
        .shape
}

/// Where on the side from the square's (15, -15) corner to the circle's
/// (0, 10) the face's chart has no normal, by hand. The face is the ruled
/// rational surface between the side (weights 1) and the quarter arc from
/// (10, 0) to (0, 10) (weights 1, √½, 1). On that side, its u-derivative is
/// `(1-v)·(30, 0, 0) + v·2·((0, 10, 30) - √½·(10, 10, 30)) - S·v·2·(1 - √½)`
/// with `S` the side's point, and its v-derivative is the ruling
/// (-15, 25, 30). The chart pinches where they run parallel.
fn pinch() -> f64 {
    let ruling = Vector::new(-15.0, 25.0, 30.0);
    let sine = |v: f64| {
        let s = Vector::new(15.0, -15.0, 0.0) * (1.0 - v) + Vector::new(0.0, 10.0, 30.0) * v;
        let arc =
            (Vector::new(0.0, 10.0, 30.0) - Vector::new(10.0, 10.0, 30.0) * FRAC_1_SQRT_2) * 2.0;
        let du = Vector::new(30.0, 0.0, 0.0) * (1.0 - v) + arc * v
            - s * (v * 2.0 * (1.0 - FRAC_1_SQRT_2));
        du.cross(ruling).magnitude() / (du.magnitude() * ruling.magnitude())
    };
    let n = 100_000;
    (1..n)
        .map(|i| f64::from(i) / f64::from(n))
        .min_by(|a, b| sine(*a).total_cmp(&sine(*b)))
        .unwrap()
}

/// The twisted loft shelled 0.5 thick, open at the top: the chart's pinch
/// folds every parallel, which the probes, a sixteenth of the face apart,
/// step over. The refusal names a fold beside the pinch.
#[test]
fn a_twisted_loft_is_refused_its_shell_by_the_fold_at_its_pinch() {
    let mut m = Model::new();
    let loft = twisted_loft(&mut m);
    let top = explore_unique(&m, &loft, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| {
            let b = ogeom_algo::tight_bounds(&m, f, T).unwrap();
            (b.low().unwrap().z - 30.0).abs() < 1e-9
        })
        .expect("the top face");
    let Err(OgeomError::Construction(why)) =
        ogeom_offset::make_thick_solid(&mut m, &loft, &[top], 0.5, T)
    else {
        panic!("a shell off a pinched face is refused as a construction");
    };
    let why = why.to_string();
    assert!(why.contains("fold over itself"), "{why}");
    // The fold is reported at its chart point, "at (u, v)".
    let at = why
        .split(" at (")
        .nth(1)
        .and_then(|rest| rest.split(')').next())
        .expect("a chart point");
    let (u, v) = at.split_once(", ").expect("two coordinates");
    let (u, v): (f64, f64) = (u.parse().unwrap(), v.parse().unwrap());
    let corner = (u - 1.0).abs() < 0.02 || u.abs() < 0.02;
    assert!(corner, "the fold at ({u}, {v}) is on a side ruling");
    let want = pinch();
    assert!(
        (v - want).abs() < 0.02,
        "the fold at v = {v}, the pinch at {want}"
    );
}

/// Walls thicker than the twisted face's radius of curvature, which the
/// probes do see: a millimetre and a half reach past the 0.94 radius
/// behind the side's corner, and each is refused by name rather than
/// fitted or left to fail in the fit.
#[test]
fn a_twisted_loft_is_refused_walls_past_its_curvature() {
    for thickness in [1.0, 1.5] {
        let mut m = Model::new();
        let loft = twisted_loft(&mut m);
        let top = explore_unique(&m, &loft, ShapeType::Face)
            .unwrap()
            .into_iter()
            .find(|f| {
                let b = ogeom_algo::tight_bounds(&m, f, T).unwrap();
                (b.low().unwrap().z - 30.0).abs() < 1e-9
            })
            .expect("the top face");
        let Err(OgeomError::Construction(why)) =
            ogeom_offset::make_thick_solid(&mut m, &loft, &[top], thickness, T)
        else {
            panic!("a {thickness} wall past the face's curvature is refused as a construction");
        };
        let why = why.to_string();
        assert!(
            why.contains("radius of curvature") && why.contains("fold over itself"),
            "{thickness}: {why}"
        );
    }
}
