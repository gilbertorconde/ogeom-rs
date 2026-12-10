//! Rounds on the arcs a ball cut into a box's corner leaves: a 30 mm cube
//! less the ball of radius 10 about its corner (30, 30, 30), its three
//! quarter arcs each between a face of the cube and the ball's pocket.
//! Two of them are meridians of the ball's chart, meeting at its pole.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use core::f64::consts::FRAC_PI_2;
use ogeom_core::Tolerances;
use ogeom_fillet::BlendRequest;
use ogeom_geom::Curve3d as _;
use ogeom_math::{Direction, Frame, Point};
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();
const BALL: f64 = 10.0;
const ROUND: f64 = 1.0;

fn volume(m: &Model, s: &Shape) -> f64 {
    ogeom_algo::volume_properties(m, s, ogeom_mesh::Deflection::default(), T)
        .unwrap()
        .mass
}

/// The cube less the ball, and its three arcs.
fn pocketed(m: &mut Model) -> (Shape, Vec<Shape>) {
    let cube = ogeom_algo::make_box(m, Frame::WORLD, (30.0, 30.0, 30.0), T)
        .unwrap()
        .shape;
    let corner = Point::new(30.0, 30.0, 30.0);
    let at = Frame::new(corner, Direction::Z, Direction::X, T).unwrap();
    let ball = ogeom_algo::make_sphere(m, at, BALL, T).unwrap().shape;
    let solid = ogeom_bool::cut(m, &cube, &ball, T).unwrap().shape;
    let arcs: Vec<Shape> = explore_unique(m, &solid, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            // The ball's pole edge has no curve.
            let Some((c, (a, b))) = ogeom_algo::placed_edge_curve(m, e, T).unwrap() else {
                return false;
            };
            [a, 0.5 * (a + b), b]
                .iter()
                .all(|t| (c.point_at(*t, T).unwrap().distance(corner) - BALL).abs() < 1e-6)
        })
        .collect();
    assert_eq!(arcs.len(), 3);
    (solid, arcs)
}

/// `int rho^2 / 2 dz` along the circle of radius `s` in the meridian plane
/// whose centre stands `a` from the axis, from angle `t0` to `t1`; the
/// centre's height drops out, `dz` being `s cos t dt` wherever it stands.
fn along_circle(a: f64, s: f64, (t0, t1): (f64, f64)) -> f64 {
    let f = |t: f64| {
        let (sin, cos) = t.sin_cos();
        a * a * sin + a * s * (t + sin * cos) + s * s * (sin - sin.powi(3) / 3.0)
    };
    0.5 * s * (f(t1) - f(t0))
}

/// What one arc's round takes, by hand. In the meridian plane through the
/// arc's axis (the face's normal through the ball's centre, `rho` off it,
/// `z` along it into the cube, the face at `z = 0`), the round's ball of
/// radius `r` touches the face and the pocket from outside: its centre
/// at `z = -r`, `rho_c = sqrt((R + r)^2 - r^2)`. The section is bounded by
/// the face from the rim `(R, 0)` to `(rho_c, 0)`, the round's arc down to
/// the pocket's contact `R / (R + r)` of the way to its centre, and the
/// pocket's arc back to the rim. The arc meets the cube's faces at its
/// ends square, so the round turns it through a quarter: by Pappus and
/// Green, `pi/2` times the integral of `rho^2 / 2 dz` round the section
/// (nothing along the face, where `z` stands still).
fn one_arc() -> f64 {
    let (big, r) = (BALL, ROUND);
    let rho_c = ((big + r).powi(2) - r * r).sqrt();
    let contact = (big * rho_c / (big + r), -big * r / (big + r));
    // The round's arc, from the face's contact (straight up from the
    // centre) clockwise to the pocket's (towards the ball's centre).
    let to_pocket = (contact.1 + r).atan2(contact.0 - rho_c);
    let round = along_circle(rho_c, r, (FRAC_PI_2, to_pocket));
    // The pocket's arc from its contact up to the rim, about the ball's
    // centre at the origin.
    let pocket = along_circle(0.0, big, (contact.1.atan2(contact.0), 0.0));
    FRAC_PI_2 * (round + pocket).abs()
}

/// The most two arcs' rounds can share near the vertex they meet at:
/// each round reaches the other arc's face, a distance `r` off it, only
/// within the turn `asin(r / rho)` of its end, `rho` the section's least,
/// at the pocket's contact; it takes as much per radian of turn as over
/// its quarter.
fn shared_bound() -> f64 {
    let (big, r) = (BALL, ROUND);
    let rho_c = ((big + r).powi(2) - r * r).sqrt();
    let least = big * rho_c / (big + r);
    one_arc() * (r / least).asin() / FRAC_PI_2
}

fn rounded(m: &mut Model, solid: &Shape, arcs: Vec<Shape>) -> f64 {
    let built = BlendRequest::new()
        .round(arcs, ROUND)
        .build(m, solid, T)
        .unwrap()
        .shape;
    let diagnosis = ogeom_algo::check(m, &built, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
    volume(m, &built)
}

/// Each arc rounds alone to the hand volume, the two meridians, which end
/// at the ball's pole, as the equator does.
#[test]
fn each_arc_of_a_ball_cut_into_a_corner_rounds_alone() {
    let mut m = Model::new();
    let (solid, arcs) = pocketed(&mut m);
    let before = volume(&m, &solid);
    let want = one_arc();
    for arc in arcs {
        let taken = before - rounded(&mut m, &solid, vec![arc]);
        assert!(
            (taken - want).abs() < 1e-6 * want,
            "taken {taken}, by hand {want}"
        );
    }
}

/// All three arcs rounded in one request meet across convex turns at the
/// cube's edges, each band run out as alone and the cuts taking their
/// union: less than three single rounds, by at most what each pair can
/// share at its vertex.
#[test]
#[ignore = "heavy"]
fn all_three_arcs_of_a_ball_cut_into_a_corner_round_together() {
    let mut m = Model::new();
    let (solid, arcs) = pocketed(&mut m);
    let before = volume(&m, &solid);
    let taken = before - rounded(&mut m, &solid, arcs);
    let (alone, shared) = (3.0 * one_arc(), 3.0 * shared_bound());
    assert!(
        taken < alone - 1e-3 && taken > alone - shared,
        "taken {taken}, alone {alone}, shared at most {shared}"
    );
}

/// Every pair of arcs, the two meridians meeting at the pole among them,
/// rounds the same way.
#[test]
#[ignore = "heavy"]
fn each_pair_of_arcs_of_a_ball_cut_into_a_corner_rounds_together() {
    let mut m = Model::new();
    let (solid, arcs) = pocketed(&mut m);
    let before = volume(&m, &solid);
    let (alone, shared) = (2.0 * one_arc(), shared_bound());
    for (i, j) in [(0, 1), (0, 2), (1, 2)] {
        let taken = before - rounded(&mut m, &solid, vec![arcs[i].clone(), arcs[j].clone()]);
        assert!(
            taken < alone - 1e-3 && taken > alone - shared,
            "arcs {i} and {j}: taken {taken}, alone {alone}, shared at most {shared}"
        );
    }
}
