//! A block with a dome fused on its top face: rounding the block's edges
//! rebuilds the dome, a sphere's face closed at its pole and walked both
//! ways along its seam, and the junction circle rounds with them in one
//! request.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use core::f64::consts::PI;
use ogeom_core::Tolerances;
use ogeom_fillet::BlendRequest;
use ogeom_geom::Curve3d as _;
use ogeom_math::{Direction, Frame, Point};
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();
/// The block: 40 x 40 x 10, its top face in z = 0.
const SIDE: f64 = 40.0;
const HIGH: f64 = 10.0;
/// The dome's sphere.
const BALL: f64 = 8.0;
/// The rounds' radius.
const R: f64 = 0.5;

/// The edges of `s` whose start, middle and end points all satisfy `keep`.
fn edges_where(m: &Model, s: &Shape, keep: impl Fn(&[Point; 3]) -> bool) -> Vec<Shape> {
    explore_unique(m, s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            let Some((c, (a, b))) = ogeom_algo::placed_edge_curve(m, e, T).unwrap() else {
                return false;
            };
            let at = |t: f64| c.point_at(t, T).unwrap();
            keep(&[at(a), at(0.5 * (a + b)), at(b)])
        })
        .collect()
}

/// A straight edge of the block: its middle point halfway between its ends.
fn straight(q: &[Point; 3]) -> bool {
    let (d, mid) = (q[2] - q[0], q[0] + (q[2] - q[0]) * 0.5);
    (q[1] - mid).magnitude() < 1e-9 && d.magnitude() > 1.0
}

/// An arc of the circle where the dome meets the block's top face.
fn junction(q: &[Point; 3], radius: f64) -> bool {
    q.iter()
        .all(|p| p.z.abs() < 1e-9 && (p.x.hypot(p.y) - radius).abs() < 1e-6)
}

/// The block with the dome's sphere, its centre `rise` above the top face,
/// fused on.
fn domed(m: &mut Model, rise: f64) -> Shape {
    let corner = Frame::new(
        Point::new(-0.5 * SIDE, -0.5 * SIDE, -HIGH),
        Direction::Z,
        Direction::X,
        T,
    )
    .unwrap();
    let block = ogeom_algo::make_box(m, corner, (SIDE, SIDE, HIGH), T)
        .unwrap()
        .shape;
    let centre = Frame::new(Point::new(0.0, 0.0, rise), Direction::Z, Direction::X, T).unwrap();
    let ball = ogeom_algo::make_sphere(m, centre, BALL, T).unwrap().shape;
    ogeom_bool::fuse(m, &block, &ball, T).unwrap().shape
}

fn valid_volume(m: &Model, s: &Shape) -> f64 {
    let diagnosis = ogeom_algo::check(m, s, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
    ogeom_algo::volume_properties(m, s, ogeom_mesh::Deflection::default(), T)
        .unwrap()
        .mass
}

/// The block with its twelve edges rounded at `R`: the box shrunk by `R`
/// on every side, swept by a ball of radius `R` (faces, quarter cylinders
/// along the edges, eighth balls at the corners).
fn rounded_block() -> f64 {
    let (a, c) = (SIDE - 2.0 * R, HIGH - 2.0 * R);
    a * a * c
        + 2.0 * R * (a * a + 2.0 * a * c)
        + PI * R * R * (2.0 * a + c)
        + 4.0 / 3.0 * PI * R * R * R
}

/// The cap of the dome's sphere above the top face, its centre `rise`
/// above it.
fn cap(rise: f64) -> f64 {
    let h = BALL + rise;
    PI * h * h * (3.0 * BALL - h) / 3.0
}

/// What the junction's round adds, the dome's centre on the top face. In
/// the half plane through the axis, `rho` out and `z` up, the ball rolls
/// on the plane `z = 0` and on the sphere's circle of radius `B`, its
/// centre at `(a, R)` with `a = sqrt((B + R)^2 - R^2)`. The section it
/// fills runs along the plane from `(B, 0)` to `(a, 0)`, round the ball
/// from `theta = -pi/2` to `theta_s = atan2(-R, -a)`, and down the sphere
/// from latitude `phi_s = asin(R / (B + R))` to the equator. By Green's
/// theorem its moment about the axis is the loop integral of
/// `rho^2 / 2 dz`, and Pappus turns it once round.
fn junction_round() -> f64 {
    let b = BALL;
    let a = ((b + R) * (b + R) - R * R).sqrt();
    let theta_s = (-R).atan2(-a);
    let along = |f: fn(f64) -> f64| f(theta_s) - f(-PI / 2.0);
    let cos1 = |t: f64| t.sin();
    let cos2 = |t: f64| t / 2.0 + (2.0 * t).sin() / 4.0;
    let cos3 = |t: f64| t.sin() - t.sin().powi(3) / 3.0;
    let ball = R / 2.0 * (a * a * along(cos1) + 2.0 * a * R * along(cos2) + R * R * along(cos3));
    let s = R / (b + R);
    let sphere = -(b * b * b / 2.0) * (s - s * s * s / 3.0);
    2.0 * PI * (ball + sphere)
}

/// The block's edges round under a dome whatever latitude the dome meets
/// the top face at: above the sphere's equator, on it, or below it, where
/// the dome's face reaches past the equator. Each rebuilds the dome whole,
/// its pole closed.
#[test]
fn a_block_s_edges_round_under_a_dome_met_above_on_or_below_its_equator() {
    for rise in [-0.5, 0.0, 0.5] {
        let mut m = Model::new();
        let part = domed(&mut m, rise);
        let block = edges_where(&m, &part, straight);
        assert_eq!(block.len(), 12);
        let built = BlendRequest::new()
            .round(block, R)
            .build(&mut m, &part, T)
            .unwrap_or_else(|e| panic!("dome centre {rise} above the top: {e}"));
        let (got, want) = (valid_volume(&m, &built.shape), rounded_block() + cap(rise));
        assert!(
            (got - want).abs() < 1e-6 * want,
            "dome centre {rise} above the top: volume {got}, by hand {want}"
        );
    }
}

/// The block's twelve edges and the three arcs of the dome's junction in
/// one request: the two sets of rounds stand far apart, and the volume is
/// the block's rounds and the junction's round taken separately.
#[test]
#[ignore = "heavy"]
fn a_block_s_edges_and_its_dome_s_junction_round_in_one_request() {
    let mut m = Model::new();
    let part = domed(&mut m, 0.0);
    let edges = edges_where(&m, &part, |q| straight(q) || junction(q, BALL));
    assert_eq!(edges.len(), 15);
    let built = BlendRequest::new()
        .round(edges, R)
        .build(&mut m, &part, T)
        .unwrap();
    let got = valid_volume(&m, &built.shape);
    let want = rounded_block() + cap(0.0) + junction_round();
    assert!(
        (got - want).abs() < 1e-6 * want,
        "volume {got}, by hand {want}"
    );
}
