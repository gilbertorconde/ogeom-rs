//! Chamfers on the rim of a lens, two balls taken in common: each leg runs
//! round its ball's great circle and the bevel is the cone (here a
//! cylinder, the legs equal) through the two contact rings. The volumes
//! are the lens's own less what lies beyond the bevel, turned about the
//! line through the centres. The measure is a fine mesh's, good to a
//! few parts in a million.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_core::Tolerances;
use ogeom_fillet::{BlendRequest, Chamfer};
use ogeom_math::{Direction, Frame, Point};
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};
use std::f64::consts::PI;

const T: Tolerances = Tolerances::millimetres();
const R: f64 = 5.0;

fn vol(m: &Model, s: &Shape) -> f64 {
    ogeom_algo::volume_properties(
        m,
        s,
        ogeom_mesh::Deflection {
            chord: 1e-4,
            ..ogeom_mesh::Deflection::default()
        },
        T,
    )
    .unwrap()
    .mass
}

/// Two balls of radius `R`, centred on z at 0 and at `d`, in common; the
/// rim's edges, and the lens's face on the first ball.
fn lens(m: &mut Model, d: f64) -> (Shape, Vec<Shape>, Shape) {
    let a = ogeom_algo::make_sphere(m, Frame::WORLD, R, T)
        .unwrap()
        .shape;
    let at = Frame::new(Point::new(0.0, 0.0, d), Direction::Z, Direction::X, T).unwrap();
    let b = ogeom_algo::make_sphere(m, at, R, T).unwrap().shape;
    let lens = ogeom_bool::common(m, &a, &b, T).unwrap().shape;
    let rim: Vec<Shape> = explore_unique(m, &lens, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            let Ok(Some((c, (lo, hi)))) = ogeom_algo::placed_edge_curve(m, e, T) else {
                return false;
            };
            use ogeom_geom::Curve3d as _;
            [lo, hi]
                .iter()
                .all(|&t| (c.point_at(t, T).unwrap().z - d / 2.0).abs() < 1e-9)
        })
        .collect();
    assert!(!rim.is_empty(), "the rim");
    let first = explore_unique(m, &lens, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| {
            ogeom_algo::classify_on_face(
                m,
                f,
                Point::new(0.0, R * 0.3_f64.sin(), R * 0.3_f64.cos()),
                ogeom_mesh::Deflection::default(),
                T,
            )
            .unwrap()
                == ogeom_algo::Containment::In
        })
        .expect("the first ball's face");
    (lens, rim, first)
}

fn whole(d: f64) -> f64 {
    PI * (4.0 * R + d) * (2.0 * R - d).powi(2) / 12.0
}

/// The contact `leg` round the ball centred at height `centre` from the
/// rim at height `d / 2`, toward that ball's pole beyond the other's
/// centre: `(rho, z)`.
fn contact(d: f64, centre: f64, leg: f64) -> (f64, f64) {
    let up = if centre == 0.0 { 1.0 } else { -1.0 };
    let phi = (up * (d / 2.0 - centre)).atan2((R * R - d * d / 4.0).sqrt()) + leg / R;
    (R * phi.cos(), centre + up * R * phi.sin())
}

/// What lies beyond the chord between the two contacts, turned about z:
/// the integral over the chord's span in z of the ring between the chord
/// and the lens's surface, by Simpson's rule.
fn beyond(d: f64, (r0, z0): (f64, f64), (r1, z1): (f64, f64)) -> f64 {
    let outer = |z: f64| {
        let h = if z >= d / 2.0 { z } else { z - d };
        R * R - h * h
    };
    let chord = |z: f64| r1 + (r0 - r1) * (z - z1) / (z0 - z1);
    let n = 2000;
    let h = (z0 - z1) / f64::from(n);
    let f = |z: f64| PI * (outer(z) - chord(z).powi(2));
    let mut total = f(z1) + f(z0);
    for i in 1..n {
        let w = if i % 2 == 1 { 4.0 } else { 2.0 };
        total += w * f(z1 + h * f64::from(i));
    }
    total * h / 3.0
}

fn bevelled(m: &mut Model, lens: &Shape, rim: Vec<Shape>, spec: Chamfer) -> f64 {
    let request = rim.into_iter().fold(BlendRequest::new(), |request, edge| {
        request.edge(edge, ogeom_fillet::BlendSection::Chamfer(spec.clone()))
    });
    let built = request.build(m, lens, T).unwrap().shape;
    let diagnosis = ogeom_algo::check(m, &built, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    vol(m, &built)
}

#[test]
fn a_lens_rim_chamfers_to_a_cylinder_band() {
    for d in [6.0, 8.0] {
        let mut m = Model::new();
        let (lens, rim, _) = lens(&mut m, d);
        let got = bevelled(&mut m, &lens, rim, Chamfer::Symmetric(0.5));
        // The legs equal, the bevel is a cylinder of the contacts' radius:
        // the lens loses the ring beyond it, by Pappus.
        let rim_rho = (R * R - d * d / 4.0).sqrt();
        let rho = contact(d, 0.0, 0.5).0;
        let lost = |r: f64| -2.0 * PI * (2.0 / 3.0) * (R * R - r * r).powf(1.5) - PI * d * r * r;
        let by_hand = whole(d) - (lost(rim_rho) - lost(rho));
        assert!(
            (got - by_hand).abs() < by_hand * 1e-5,
            "d {d}: {got} against {by_hand}"
        );
    }
}

#[test]
fn a_lens_rim_chamfers_unequally_to_a_cone_band() {
    let d = 6.0;
    let mut m = Model::new();
    let (lens, rim, first) = lens(&mut m, d);
    let got = bevelled(
        &mut m,
        &lens,
        rim,
        Chamfer::Distances {
            face: first,
            on_face: 0.8,
            on_other: 0.4,
        },
    );
    let by_hand = whole(d) - beyond(d, contact(d, 0.0, 0.8), contact(d, d, 0.4));
    assert!(
        (got - by_hand).abs() < by_hand * 1e-5,
        "{got} against {by_hand}"
    );
}
