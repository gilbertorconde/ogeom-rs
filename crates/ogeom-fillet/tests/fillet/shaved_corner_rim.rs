//! A rim arc at one corner of a cube cut down by a coaxial drum, its ends
//! on the cube's sides, rounded wider than the gap between the sides and
//! the drum's rim circle: the ball's touch on the cap never leaves the cap
//! across a side, so its run on past the arc's ends is not taken. The
//! round is the arc's own band, its ends in the planes through the axis at
//! its vertices, and the drum's other corners are left as they are (ADR
//! 0001, amendment "a rim arc ending obliquely on a flat").
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use core::f64::consts::PI;

use ogeom_core::Tolerances;
use ogeom_fillet::BlendRequest;
use ogeom_geom::Curve3d as _;
use ogeom_math::{Direction, Frame, Point};
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// The drum's radius; the cube is 10 on a side, the drum on its centre.
const DRUM: f64 = 6.0;

/// Wider than `DRUM - 5`, the gap between the sides and the rim circle.
const RADIUS: f64 = 1.023_655_258_966_961;

fn volume(m: &Model, s: &Shape) -> f64 {
    let deflection = ogeom_mesh::Deflection {
        chord: 1e-6,
        ..ogeom_mesh::Deflection::default()
    };
    ogeom_algo::volume_properties(m, s, deflection, T)
        .unwrap()
        .mass
}

/// The cube from the origin to 10 cut down to the drum of radius `DRUM`
/// about its vertical centre line: each vertical corner shaved to a strip
/// of the drum.
fn shaved_cube(m: &mut Model) -> Shape {
    let block = ogeom_algo::make_box(
        m,
        Frame::new(Point::ORIGIN, Direction::Z, Direction::X, T).unwrap(),
        (10.0, 10.0, 10.0),
        T,
    )
    .unwrap()
    .shape;
    let drum = ogeom_algo::make_cylinder(
        m,
        Frame::new(Point::new(5.0, 5.0, -1.0), Direction::Z, Direction::X, T).unwrap(),
        DRUM,
        12.0,
        T,
    )
    .unwrap()
    .shape;
    ogeom_bool::common(m, &block, &drum, T).unwrap().shape
}

/// The edge of `s` from `a` to `b`, either way round.
fn edge_between(m: &Model, s: &Shape, a: Point, b: Point) -> Option<Shape> {
    explore_unique(m, s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .find(|e| {
            let Some((c, (lo, hi))) = ogeom_algo::placed_edge_curve(m, e, T).unwrap() else {
                return false;
            };
            let (p, q) = (c.point_at(lo, T).unwrap(), c.point_at(hi, T).unwrap());
            (p.distance(a) < 1e-7 && q.distance(b) < 1e-7)
                || (p.distance(b) < 1e-7 && q.distance(a) < 1e-7)
        })
}

/// Where the rim circle meets the sides at the corner `(cx, cy)` of the
/// top, `inset` along each side from that corner.
fn corner_arc(cx: f64, cy: f64) -> (Point, Point) {
    let inset = 5.0 - (DRUM * DRUM - 25.0).sqrt();
    let toward = |c: f64| if c > 5.0 { c - inset } else { c + inset };
    (
        Point::new(toward(cx), cy, 10.0),
        Point::new(cx, toward(cy), 10.0),
    )
}

/// What the round on one corner arc takes off: the rim's corner section,
/// `r^2 (1 - pi/4)` with its centroid `r (5/6 - pi/4) / (1 - pi/4)` in
/// from the corner, turned over the arc's angle (Pappus).
fn arc_band(radius: f64) -> f64 {
    let half_chord = (5.0 - (DRUM * DRUM - 25.0).sqrt()) * core::f64::consts::FRAC_1_SQRT_2;
    let turn = 2.0 * (half_chord / DRUM).asin();
    let area = radius * radius * (1.0 - PI / 4.0);
    let centroid = radius * (5.0 / 6.0 - PI / 4.0) / (1.0 - PI / 4.0);
    area * (DRUM - centroid) * turn
}

/// The drum's other three top arcs and the top's straight edges are still
/// edges of `built`, end to end.
fn rest_of_top_kept(m: &Model, built: &Shape, except: (f64, f64)) {
    for corner in [(0.0, 0.0), (10.0, 0.0), (0.0, 10.0), (10.0, 10.0)] {
        if corner == except {
            continue;
        }
        let (a, b) = corner_arc(corner.0, corner.1);
        assert!(
            edge_between(m, built, a, b).is_some(),
            "the top arc at {corner:?} is kept"
        );
    }
}

/// The arc at one corner alone. Before, the rim's section was turned a
/// whole turn and cut only past the two sides it ends on: the drum's other
/// three corners were rounded too, and a sliver taken off the top of every
/// side.
#[test]
fn a_corner_arc_is_rounded_alone() {
    let mut m = Model::new();
    let solid = shaved_cube(&mut m);
    let (a, b) = corner_arc(10.0, 10.0);
    let arc = edge_between(&m, &solid, a, b).unwrap();
    let built = BlendRequest::new()
        .round([arc], RADIUS)
        .build(&mut m, &solid, T)
        .unwrap()
        .shape;
    assert!(ogeom_algo::check(&m, &built, T).unwrap().is_valid());
    let taken = volume(&m, &solid) - volume(&m, &built);
    let expected = arc_band(RADIUS);
    assert!(
        (taken - expected).abs() < 1e-6,
        "took {taken}, expected {expected}"
    );
    rest_of_top_kept(&m, &built, (10.0, 10.0));
}

/// The arc at one corner and the top's edge along the far side, apart:
/// each takes off what it takes alone. This request was refused, since
/// rounding the arc first changed the far side's edge.
#[test]
fn a_corner_arc_and_a_far_edge_are_rounded_apart() {
    let mut m = Model::new();
    let solid = shaved_cube(&mut m);
    let (a, b) = corner_arc(10.0, 10.0);
    let arc = edge_between(&m, &solid, a, b).unwrap();
    let (c, _) = corner_arc(0.0, 0.0);
    let (d, _) = corner_arc(10.0, 0.0);
    let side = edge_between(&m, &solid, c, d).unwrap();
    let alone = {
        let mut m = m.clone();
        let built = BlendRequest::new()
            .round([side.clone()], RADIUS)
            .build(&mut m, &solid, T)
            .unwrap()
            .shape;
        volume(&m, &solid) - volume(&m, &built)
    };
    let built = BlendRequest::new()
        .round([arc, side], RADIUS)
        .build(&mut m, &solid, T)
        .unwrap()
        .shape;
    assert!(ogeom_algo::check(&m, &built, T).unwrap().is_valid());
    let taken = volume(&m, &solid) - volume(&m, &built);
    let expected = arc_band(RADIUS) + alone;
    assert!(
        (taken - expected).abs() < 1e-6,
        "took {taken}, expected {expected}"
    );
}
