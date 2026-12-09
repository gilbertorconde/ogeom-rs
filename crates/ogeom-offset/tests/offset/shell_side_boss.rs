//! Shelling a drum with a round boss on its side: the boss's foot on the
//! moved drum is a closed section, and the rebuilt foot edge keeps the arc
//! of it that the old edge ran along.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]
#![allow(clippy::cast_precision_loss, reason = "quadrature node counts")]

use core::f64::consts::PI;

use ogeom_core::Tolerances;
use ogeom_math::{Direction, Frame, Point};
use ogeom_topo::{Model, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// The volume of a cylinder of radius `r` and length `length`, its axis
/// square to and through the axis of a drum of radius `big` and starting
/// on that axis, that lies outside the drum. The part inside is
/// `∫ 2·√(r²−y²)·√(big²−y²) dy` over `|y| <= r`, read with `y = r·sin θ`,
/// a smooth periodic integrand the midpoint rule takes to rounding.
fn boss_outside(big: f64, r: f64, length: f64) -> f64 {
    let n = 4000;
    let step = PI / f64::from(n);
    let inside: f64 = (0..n)
        .map(|i| {
            let theta = -PI / 2.0 + (f64::from(i) + 0.5) * step;
            let y = r * theta.sin();
            2.0 * (r * theta.cos()).powi(2) * (big * big - y * y).sqrt()
        })
        .sum::<f64>()
        * step;
    length * PI * r * r - inside
}

/// A drum of radius 15 and height 30 with a boss of radius 4 fused on its
/// side, its axis along x at half height and reaching 25 out, shelled 1
/// thick with the top open. The cavity is each primitive moved in by 1, a
/// drum of radius 14 from z = 1 to the top and a boss of radius 3 reaching
/// 24 out, fused with their sharp foot.
#[test]
fn a_drum_with_a_side_boss_shells_open_at_the_top() {
    let mut m = Model::new();
    let drum = ogeom_algo::make_cylinder(&mut m, Frame::WORLD, 15.0, 30.0, T)
        .unwrap()
        .shape;
    let side = Frame::new(Point::new(0.0, 0.0, 15.0), Direction::X, Direction::Y, T).unwrap();
    let boss = ogeom_algo::make_cylinder(&mut m, side, 4.0, 25.0, T)
        .unwrap()
        .shape;
    let part = ogeom_bool::fuse(&mut m, &drum, &boss, T).unwrap().shape;
    let top = explore_unique(&m, &part, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| {
            let b = ogeom_algo::tight_bounds(&m, f, T).unwrap();
            (b.low().unwrap().z - 30.0).abs() < 1e-9
        })
        .expect("the top face");

    let shell = ogeom_offset::make_thick_solid(&mut m, &part, &[top], 1.0, T)
        .unwrap()
        .shape;
    let diagnosis = ogeom_algo::check(&m, &shell, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);

    let outer = PI * 15.0 * 15.0 * 30.0 + boss_outside(15.0, 4.0, 25.0);
    let cavity = PI * 14.0 * 14.0 * 29.0 + boss_outside(14.0, 3.0, 24.0);
    let volume = ogeom_algo::volume_properties(
        &m,
        &shell,
        ogeom_mesh::Deflection::with_chord(1e-4).unwrap(),
        T,
    )
    .unwrap()
    .mass;
    let want = outer - cavity;
    assert!(
        (volume - want).abs() < 1e-6 * want,
        "shell volume {volume}, want {want}"
    );
}
