//! A round's surface reaches every point of its ends: ends that run into
//! caps leaning steeply across the crease, each a long arc of the cap's
//! section through the round bulging along the crease past the round's
//! corners, and an end standing only a hair past its corner.
#![allow(clippy::unwrap_used, reason = "test constructions")]

use core::f64::consts::FRAC_PI_4;

use ogeom_core::Tolerances;
use ogeom_fillet::BlendRequest;
use ogeom_geom::{Curve3d as _, PlaneSurface};
use ogeom_math::{Direction, Frame, Plane, Point, Vector};
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// The section's sides across `y` and `z`, and the prism's length along `x`.
const A: f64 = 3.0;
const B: f64 = 2.0;
const LENGTH: f64 = 6.0;

fn volume(m: &Model, s: &Shape) -> f64 {
    ogeom_algo::volume_properties(m, s, ogeom_mesh::Deflection::with_chord(1e-4).unwrap(), T)
        .unwrap()
        .mass
}

/// The edge of `s` whose middle lies nearest `q`.
fn edge_near(m: &Model, s: &Shape, q: Point) -> Shape {
    let d = |e: &Shape| {
        let (c, (a, b)) = ogeom_algo::placed_edge_curve(m, e, T).unwrap().unwrap();
        c.point_at(0.5 * (a + b), T).unwrap().distance(q)
    };
    explore_unique(m, s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .min_by(|a, b| d(a).total_cmp(&d(b)))
        .unwrap()
}

/// The prism over `0 <= y <= A`, `0 <= z <= B` between the parallel caps
/// `x = p y + q z` and `x = LENGTH + p y + q z`, its edge along `x` at
/// `y = z = 0` rounded at `radius`. The caps lean `atan(hypot(p, q))` off
/// square to the edge, toward the edge's outside, so each end of the round
/// is an arc whose station along `x` peaks inside it, `radius` times
/// `hypot(p, q) - max(p, q)` past its corners.
///
/// Every line along `x` crosses the prism over `LENGTH`, so the round, a
/// right-angled crease's, takes `radius^2 (1 - pi/4)` times `LENGTH` off
/// its `A B LENGTH`.
fn rounded_on_leaning_caps(p: f64, q: f64, radius: f64) {
    let mut m = Model::new();
    let at = |y: f64, z: f64| Point::new(p * y + q * z, y, z);
    let outline = [at(0.0, 0.0), at(A, 0.0), at(A, B), at(0.0, B)];
    let wire = ogeom_algo::make_polygon(&mut m, &outline, true, T)
        .unwrap()
        .shape;
    let normal = Direction::new(Vector::new(1.0, -p, -q), T).unwrap();
    let plane = PlaneSurface::new(Plane::through(Point::ORIGIN, normal));
    let face = ogeom_algo::make_face(&mut m, plane.into(), &[wire], T)
        .unwrap()
        .shape;
    let prism = ogeom_algo::make_prism(&mut m, &face, Vector::new(LENGTH, 0.0, 0.0), T)
        .unwrap()
        .shape;
    let edge = edge_near(&m, &prism, Point::new(LENGTH / 2.0, 0.0, 0.0));

    let rounded = BlendRequest::new()
        .round([edge], radius)
        .build(&mut m, &prism, T)
        .unwrap_or_else(|e| panic!("p {p}, q {q}, radius {radius}: {e}"))
        .shape;
    let diagnosis = ogeom_algo::check(&m, &rounded, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis:?}");
    let want = (A * B - radius * radius * (1.0 - FRAC_PI_4)) * LENGTH;
    let got = volume(&m, &rounded);
    // The exact integral over the result's surfaces, against a closed form
    // of a few tens: a billionth is rounding, and a round mis-trimmed at an
    // end by its chart's reach would be off by far more.
    assert!(
        (got - want).abs() <= 1e-9 * want,
        "p {p}, q {q}, radius {radius}: volume {got} against {want}"
    );
}

/// Caps leaning 82.9 degrees: each end's peak, 2.2 radii past its
/// corners, falls between the stations the strip's end is read at.
#[test]
fn a_round_reaches_the_peak_of_an_end_on_a_steeply_leaning_cap() {
    let (dir, steep) = (44.0_f64.to_radians(), 8.0);
    rounded_on_leaning_caps(steep * dir.cos(), steep * dir.sin(), 0.5);
}

/// Steeper still, the peak off the arc's middle.
#[test]
fn a_round_reaches_an_off_centre_peak_on_a_steeper_cap() {
    let (dir, steep) = (55.0_f64.to_radians(), 12.0);
    rounded_on_leaning_caps(steep * dir.cos(), steep * dir.sin(), 0.5);
}

/// The cap turned until each end's peak sits beside the arc's end, between
/// its first two stations and an eighth of a radius past the corner there.
#[test]
fn a_round_reaches_a_peak_beside_its_end() {
    let (dir, steep) = (0.008_f64, 8.0);
    rounded_on_leaning_caps(steep * dir.cos(), steep * dir.sin(), 0.5);
}

fn oblique_box(m: &mut Model, size: (f64, f64, f64), at: Point, z: Vector, x: Vector) -> Shape {
    let z = Direction::new(z, T).unwrap();
    let x = Direction::new(x, T).unwrap();
    ogeom_algo::make_box(m, Frame::new(at, z, x, T).unwrap(), size, T)
        .unwrap()
        .shape
}

/// The edge of `s` running from `p` to `q`, either way.
fn edge_between(m: &Model, s: &Shape, p: Point, q: Point) -> Shape {
    explore_unique(m, s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .find(|e| {
            let (c, (a, b)) = ogeom_algo::placed_edge_curve(m, e, T).unwrap().unwrap();
            let (u, w) = (c.point_at(a, T).unwrap(), c.point_at(b, T).unwrap());
            (u.distance(p) < 1e-9 && w.distance(q) < 1e-9)
                || (u.distance(q) < 1e-9 && w.distance(p) < 1e-9)
        })
        .unwrap()
}

/// Two oblique boxes fused, and two edges of one rounded: a convex edge,
/// and the concave crease where another of its edges enters the other box.
/// An end of the pair's rounds, cut by a face leaning across its crease,
/// stands 7.5e-6 past its corner. The two rounds lie apart, so rounding
/// both takes off what each takes off alone.
#[test]
fn a_round_reaches_an_end_a_hair_past_its_corner() {
    let mut m = Model::new();
    let a = oblique_box(
        &mut m,
        (4.47805102695426, 3.869852097984947, 2.5969164835076755),
        Point::new(-0.6818624876307635, 0.8012951009718154, 1.4324355546589569),
        Vector::new(-0.7044530542537212, 0.43945351372719993, -0.557338769174926),
        Vector::new(-0.7097505860177953, -0.4361734615600498, 0.5531788292027454),
    );
    let b = oblique_box(
        &mut m,
        (3.4953291706735556, 4.12370470018399, 2.4218094338250578),
        Point::new(1.287458299497008, -1.362340622906514, -0.1263879984257219),
        Vector::new(0.17741904672368886, 0.5567391601464373, -0.8115195557835294),
        Vector::new(
            -0.9841353981336397,
            0.10036843634956302,
            -0.14630001751567298,
        ),
    );
    let fused = ogeom_bool::fuse(&mut m, &a, &b, T).unwrap().shape;
    let edges = [
        edge_between(
            &m,
            &fused,
            Point::new(1.287458299497008, -1.362340622906514, -0.1263879984257219),
            Point::new(
                -2.1524188654919363,
                -1.0115198995189945,
                -0.6377547173183058,
            ),
        ),
        edge_between(
            &m,
            &fused,
            Point::new(-1.1866207879386512, 1.1161745770616143, 1.033088333256886),
            Point::new(-2.1524188654919363, 1.2242175360070051, 0.8960623956419652),
        ),
    ];
    let radius = 0.29884119726782765;
    let before = volume(&m, &fused);
    let rounded = |m: &mut Model, edges: &[Shape]| {
        let shape = BlendRequest::new()
            .round(edges.iter().cloned(), radius)
            .build(m, &fused, T)
            .unwrap_or_else(|e| panic!("{} edges: {e}", edges.len()))
            .shape;
        let diagnosis = ogeom_algo::check(m, &shape, T).unwrap();
        assert!(diagnosis.is_valid(), "{diagnosis:?}");
        before - volume(m, &shape)
    };
    let alone: f64 = edges
        .iter()
        .map(|e| rounded(&mut m, core::slice::from_ref(e)))
        .sum();
    let both = rounded(&mut m, &edges);
    // Two exact integrals over a part of eighty: their difference holds to
    // rounding, far under the round's own hundredths.
    assert!(
        (both - alone).abs() <= 1e-9 * before,
        "both rounds take off {both}, each alone {alone} together"
    );
}
