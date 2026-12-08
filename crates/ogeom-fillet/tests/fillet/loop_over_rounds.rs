//! A second round asked over a loop of edges that runs along earlier
//! rounds: a box's upright edges rounded at `R`, then its bottom loop
//! (four straight edges and the four quarter arcs at the feet of the
//! upright rounds) rounded at `r` in a later call.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use core::f64::consts::{FRAC_PI_4, PI};
use ogeom_core::Tolerances;
use ogeom_fillet::BlendRequest;
use ogeom_geom::Curve3d as _;
use ogeom_math::{Frame, Point};
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// The edges of `s` whose start, middle and end points all satisfy `keep`.
fn edges_where(m: &Model, s: &Shape, keep: impl Fn(&[Point; 3]) -> bool) -> Vec<Shape> {
    explore_unique(m, s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            let (c, (a, b)) = ogeom_algo::placed_edge_curve(m, e, T).unwrap().unwrap();
            let at = |t: f64| c.point_at(t, T).unwrap();
            keep(&[at(a), at(0.5 * (a + b)), at(b)])
        })
        .collect()
}

fn volume(m: &Model, s: &Shape) -> f64 {
    ogeom_algo::volume_properties(m, s, ogeom_mesh::Deflection::default(), T)
        .unwrap()
        .mass
}

/// The 40 x 30 x 20 box with its four upright edges rounded at `big`, then
/// its bottom loop rounded at `small` in a second call.
fn rounded_twice(m: &mut Model, big: f64, small: f64) -> ogeom_core::OgeomResult<Shape> {
    let b = ogeom_algo::make_box(m, Frame::WORLD, (40.0, 30.0, 20.0), T)
        .unwrap()
        .shape;
    let upright = edges_where(m, &b, |q| (q[0].z - q[2].z).abs() > 1.0);
    assert_eq!(upright.len(), 4);
    let f = BlendRequest::new()
        .round(upright, big)
        .build(m, &b, T)?
        .shape;
    let bottom = edges_where(m, &f, |q| q.iter().all(|p| p.z.abs() < 1e-9));
    assert_eq!(bottom.len(), 8);
    Ok(BlendRequest::new()
        .round(bottom, small)
        .build(m, &f, T)?
        .shape)
}

/// The volume by hand. Each upright round takes `R^2 (1 - pi/4)` per unit
/// of height. Along the bottom loop the round takes the corner region of
/// a square of side `r` less its quarter disc, of area
/// `A = r^2 (1 - pi/4)`, whose centroid stands
/// `x = r (5/6 - pi/4) / (1 - pi/4)` in from the walls. The straight edges
/// sweep it along their lengths; the four quarter arcs together turn it
/// once about the upright axes at radius `R - x` (Pappus).
fn by_hand(big: f64, small: f64) -> f64 {
    let (w, d, h) = (40.0, 30.0, 20.0);
    let upright = 4.0 * big * big * (1.0 - FRAC_PI_4) * h;
    let a = small * small * (1.0 - FRAC_PI_4);
    let x = small * (5.0 / 6.0 - FRAC_PI_4) / (1.0 - FRAC_PI_4);
    let straight = 2.0 * (w - 2.0 * big) + 2.0 * (d - 2.0 * big);
    w * d * h - upright - a * straight - 2.0 * PI * (big - x) * a
}

/// Rounds past half the earlier radius sweep a spindle-shaped torus over
/// the arcs, its tube wider than its spine circle; the patch the ball
/// rolls stays on the tube's outer side and closes the loop. Each radius
/// builds a valid solid with the hand-computed volume.
#[test]
fn a_bottom_loop_rounded_after_its_upright_edges_builds_past_half_their_radius() {
    for (big, small) in [(4.0, 2.0), (4.0, 2.5), (4.0, 3.5), (2.0, 1.25), (10.0, 6.0)] {
        let mut m = Model::new();
        let s = rounded_twice(&mut m, big, small)
            .unwrap_or_else(|e| panic!("R {big} then r {small}: {e}"));
        let diagnosis = ogeom_algo::check(&m, &s, T).unwrap();
        assert!(
            diagnosis.is_valid(),
            "R {big} then r {small}: {:?}",
            diagnosis.problems
        );
        let (got, want) = (volume(&m, &s), by_hand(big, small));
        assert!(
            (got - want).abs() < 1e-4 * want,
            "R {big} then r {small}: volume {got}, by hand {want}"
        );
    }
}
