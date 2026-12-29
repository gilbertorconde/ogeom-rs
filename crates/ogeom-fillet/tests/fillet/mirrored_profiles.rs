//! Blends on solids swept from a profile placed by a reflection. A mirror
//! is an isometry, so each blend's solid holds exactly the volume of the
//! same blend on the solid swept from the profile unplaced.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use core::f64::consts::{FRAC_PI_2, TAU};

use ogeom_core::Tolerances;
use ogeom_fillet::BlendRequest;
use ogeom_geom::{CircleCurve, Curve, PlaneSurface, SurfaceGeometry};
use ogeom_math::{Axis, Circle, Direction, Frame, Plane, Point, Transform, Vector};
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

fn volume(m: &Model, s: &Shape) -> f64 {
    ogeom_algo::volume_properties(m, s, ogeom_mesh::Deflection::default(), T)
        .unwrap()
        .mass
}

/// The circle of radius `r` about `(2, 1, 0)`, counterclockwise about `+z`.
fn ring(m: &mut Model, r: f64) -> Shape {
    let frame = Frame::new(Point::new(2.0, 1.0, 0.0), Direction::Z, Direction::X, T).unwrap();
    let circle = Curve::Circle(CircleCurve::new(Circle::new(frame, r, T).unwrap()));
    let edge = ogeom_algo::make_edge(m, circle, (0.0, TAU), T)
        .unwrap()
        .shape;
    ogeom_algo::make_wire(m, &[edge], T).unwrap().shape
}

/// The square `[1, 3] x [0, 2]` on `z = 0`, with a hole of radius 0.4
/// about `(2, 1)`.
fn holed(m: &mut Model) -> Shape {
    let corners =
        [(1.0, 0.0), (3.0, 0.0), (3.0, 2.0), (1.0, 2.0)].map(|(x, y)| Point::new(x, y, 0.0));
    let outer = ogeom_algo::make_polygon(m, &corners, true, T)
        .unwrap()
        .shape;
    let hole = ring(m, 0.4);
    let plane = SurfaceGeometry::from(PlaneSurface::new(Plane::new(Frame::WORLD)));
    ogeom_algo::make_face(m, plane, &[outer, hole], T)
        .unwrap()
        .shape
}

/// The disc of radius 0.8 about `(2, 1)` on `z = 0`.
fn disc(m: &mut Model) -> Shape {
    let outer = ring(m, 0.8);
    let plane = SurfaceGeometry::from(PlaneSurface::new(Plane::new(Frame::WORLD)));
    ogeom_algo::make_face(m, plane, &[outer], T).unwrap().shape
}

/// The edges of `s` whose bounding boxes are centred on `p`.
fn edges_about(m: &Model, s: &Shape, p: Point) -> Vec<Shape> {
    explore_unique(m, s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            let b = ogeom_algo::shape_bounds(m, e, T).unwrap();
            let (low, high) = (b.low().unwrap(), b.high().unwrap());
            low.midpoint(high).distance(p) < 1e-6
        })
        .collect()
}

/// Mirrors in planes through the origin: square to `x`, to `y`, to `z`,
/// and to a slanted normal.
fn mirrors() -> Vec<Transform> {
    let slant = Direction::new(Vector::new(1.0, 1.0, 1.0), T).unwrap();
    [Direction::X, Direction::Y, Direction::Z, slant]
        .into_iter()
        .map(|normal| Transform::plane_mirror(Point::ORIGIN, normal))
        .collect()
}

type Sweep = fn(&mut Model, &Shape, Transform) -> Shape;

/// `profile` placed by `t`, swept 3 along `t`'s image of `+z`.
fn prism(m: &mut Model, profile: &Shape, t: Transform) -> Shape {
    let placed = ogeom_algo::transformed(m, profile, t).unwrap().shape;
    let travel = t.apply_vector(Vector::new(0.0, 0.0, 3.0));
    ogeom_algo::make_prism(m, &placed, travel, T).unwrap().shape
}

/// `profile` placed by `t`, turned a quarter about `t`'s image of the `y`
/// axis.
fn turned(m: &mut Model, profile: &Shape, t: Transform) -> Shape {
    let placed = ogeom_algo::transformed(m, profile, t).unwrap().shape;
    let axis = Axis::new(
        t.apply(Point::ORIGIN),
        t.apply_direction(Direction::Y, T).unwrap(),
    );
    ogeom_algo::make_revolution(m, &placed, axis, FRAC_PI_2, T)
        .unwrap()
        .shape
}

/// The volume of `blend` applied to the edges about `at` of `profile`
/// swept by `sweep` after placing it by `t`, and of the solid before it.
fn blended(
    profile: fn(&mut Model) -> Shape,
    sweep: Sweep,
    t: Transform,
    at: Point,
    blend: impl Fn(BlendRequest, Vec<Shape>) -> BlendRequest,
) -> (f64, f64) {
    let mut m = Model::new();
    let face = profile(&mut m);
    let solid = sweep(&mut m, &face, t);
    assert!(ogeom_algo::check(&m, &solid, T).unwrap().is_valid());
    let edges = edges_about(&m, &solid, t.apply(at));
    assert!(!edges.is_empty(), "no edge about {at:?}");
    let built = blend(BlendRequest::new(), edges)
        .build(&mut m, &solid, T)
        .unwrap();
    assert!(
        ogeom_algo::check(&m, &built.shape, T).unwrap().is_valid(),
        "the blend about {at:?} is not valid"
    );
    (volume(&m, &solid), volume(&m, &built.shape))
}

/// Each blend on each mirrored sweep holds the volume of the same blend on
/// the unmirrored one, and takes some volume off.
fn as_unmirrored(
    profile: fn(&mut Model) -> Shape,
    sweep: Sweep,
    at: Point,
    blend: impl Fn(BlendRequest, Vec<Shape>) -> BlendRequest + Copy,
) {
    let (whole, plain) = blended(profile, sweep, Transform::IDENTITY, at, blend);
    assert!(
        (whole - plain).abs() > 1e-4,
        "the blend took nothing: {whole} {plain}"
    );
    for t in mirrors() {
        let (solid, mirrored) = blended(profile, sweep, t, at, blend);
        assert!(
            (solid - whole).abs() <= 1e-9 * whole,
            "{solid} against {whole}"
        );
        assert!(
            (mirrored - plain).abs() <= 1e-9 * plain,
            "{mirrored} against {plain}"
        );
    }
}

/// The hole's top and bottom rims in a mirrored prism round, at radii
/// either side of a tenth of the hole's.
#[test]
fn a_hole_s_rims_in_a_mirrored_prism_round_as_unmirrored() {
    for r in [0.05, 0.1, 0.2] {
        for z in [3.0, 0.0] {
            as_unmirrored(holed, prism, Point::new(2.0, 1.0, z), |b, e| b.round(e, r));
        }
    }
}

/// A boss's top rim in a mirrored prism rounds, and the hole's rim
/// chamfers.
#[test]
fn a_boss_s_rim_rounds_and_a_hole_s_rim_chamfers_in_a_mirrored_prism() {
    as_unmirrored(disc, prism, Point::new(2.0, 1.0, 3.0), |b, e| {
        b.round(e, 0.2)
    });
    as_unmirrored(holed, prism, Point::new(2.0, 1.0, 3.0), |b, e| {
        b.chamfer(e, 0.1)
    });
}

/// The start cap's edge farthest from the axis of a mirrored quarter
/// revolution, between the cap and the cylinder it sweeps, rounds and
/// chamfers. It protects the baked profile's cap; the edge is a line, so
/// how a mirrored circle is stated does not reach it. (The hole's rim
/// there, between the cap and a torus, is not a kind the engine rounds.)
#[test]
fn a_cap_s_edge_in_a_mirrored_revolution_rounds_and_chamfers_as_unmirrored() {
    as_unmirrored(holed, turned, Point::new(3.0, 1.0, 0.0), |b, e| {
        b.round(e, 0.1)
    });
    as_unmirrored(holed, turned, Point::new(3.0, 1.0, 0.0), |b, e| {
        b.chamfer(e, 0.1)
    });
}
