//! A pipe-and-branch tee's closed crease rounded where the round's band,
//! tangent to each wall along its contact, grazes the wall past the
//! contact's vertex at the band's seam.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_core::Tolerances;
use ogeom_geom::Curve3d as _;
use ogeom_math::{Point, Vector};
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

use super::refused_once::{BuiltTee, Tee};

const T: Tolerances = Tolerances::millimetres();

/// The unit direction from the axis through `at` along `along` out to `p`.
fn radial((at, along): (Point, Vector), p: Point) -> Vector {
    let d = p - at;
    let out = d - along * d.dot(along);
    out * (1.0 / out.magnitude())
}

/// The fill a ball of radius `rho` leaves rolling along `crease`, read as
/// the section square to the crease summed along it: where the walls'
/// outward normals stand `theta` apart, the opening between the walls is
/// `beta = pi - theta`, and the section between the ball and the walls is
/// `rho^2 (cot(beta / 2) - (pi - beta) / 2)`. The crease's own bend, a
/// branch's radius across, moves the section's centre off the crease by a
/// fifth of the ball and the sum by that over the radius.
fn fill_along(m: &Model, crease: &[Shape], walls: [(Point, Vector); 2], rho: f64) -> f64 {
    let mut fill = 0.0;
    for edge in crease {
        let (curve, (lo, hi)) = ogeom_algo::placed_edge_curve(m, edge, T).unwrap().unwrap();
        let n = 4000;
        let at = |k: u32| {
            curve
                .point_at(lo + (hi - lo) * f64::from(k) / f64::from(n), T)
                .unwrap()
        };
        for k in 0..n {
            let (a, b) = (at(k), at(k + 1));
            let mid = a.midpoint(b);
            let theta = radial(walls[0], mid)
                .dot(radial(walls[1], mid))
                .clamp(-1.0, 1.0)
                .acos();
            let beta = core::f64::consts::PI - theta;
            let section =
                rho * rho * (1.0 / (beta * 0.5).tan() - (core::f64::consts::PI - beta) * 0.5);
            fill += section * a.distance(b);
        }
    }
    fill
}

/// Three tees on leaning frames, each a pipe with a branch fused into it
/// slanted and off its axis, the closed crease between them rounded small.
/// Each round's band, fitted through the ball's sections, crosses the wall
/// it is tangent to within the contact's tolerance beside the vertex where
/// its seam meets the contact. Each builds one valid solid, gaining the
/// fill the ball's sections sum to along the crease, within the crease's
/// bend.
#[test]
#[ignore = "heavy: three marched rounds"]
fn a_tee_crease_round_whose_band_grazes_a_wall_beside_its_seam_builds() {
    let tees = [
        (
            Tee {
                origin: [2.7662431848527227, 0.3237555596925086, 0.5207111201821206],
                z: [0.6823050332464846, 0.7251662545496832, -0.09270245341358344],
                x: [
                    -0.7310676039919383,
                    0.6767973067306187,
                    -0.08651915392366809,
                ],
                r1: 2.185726163965329,
                r2: 0.7707838465933111,
                slant: 0.39996615002749814,
                off: 0.02498090098634183,
                reach: 6.95651001055864,
                tall: 6.359283749733452,
            },
            0.05176541272498258,
        ),
        (
            Tee {
                origin: [-1.4616090249094527, -2.949239947992518, -0.9011449170705275],
                z: [0.18898595248125102, 0.7252360328473618, -0.6620551385077943],
                x: [
                    -0.981979790914637,
                    0.13957458565794154,
                    -0.12741516893078159,
                ],
                r1: 3.059955460882346,
                r2: 1.0382682244070516,
                slant: 0.25121860065024904,
                off: -0.6255811717016767,
                reach: 8.098223685289398,
                tall: 8.268284806239329,
            },
            0.1395780753434124,
        ),
        (
            Tee {
                origin: [-1.7427605969098712, 1.6138536596759039, -2.2512840302052326],
                z: [
                    -0.8569281033237938,
                    -0.32942378171721026,
                    0.39642678740596854,
                ],
                x: [
                    -4.07016697935529e-18,
                    0.7691096867574535,
                    0.6391168044542812,
                ],
                r1: 3.125605199577822,
                r2: 1.006226846811248,
                slant: 0.2345693698951487,
                off: -0.38668727932691194,
                reach: 8.13183204638907,
                tall: 8.701707423133064,
            },
            0.04041013981939117,
        ),
    ];
    let chord = ogeom_mesh::Deflection::with_chord(1e-4).unwrap();
    for (tee, rho) in tees {
        let BuiltTee {
            mut model,
            sharp,
            crease,
            pipe,
            branch,
        } = tee.built();
        let rounded = ogeom_fillet::BlendRequest::new()
            .round(crease.iter().cloned(), rho)
            .build(&mut model, &sharp, T)
            .unwrap()
            .shape;
        let found = ogeom_algo::check(&model, &rounded, T).unwrap();
        assert!(found.is_valid(), "{:?}", found.problems);
        assert_eq!(
            explore_unique(&model, &rounded, ShapeType::Solid)
                .unwrap()
                .len(),
            1
        );
        assert_eq!(
            explore_unique(&model, &rounded, ShapeType::Shell)
                .unwrap()
                .len(),
            1
        );
        let volume = |s: &Shape| {
            ogeom_algo::volume_properties(&model, s, chord, T)
                .unwrap()
                .mass
        };
        let gained = volume(&rounded) - volume(&sharp);
        let want = fill_along(&model, &crease, [pipe, branch], rho);
        let bend = 0.2 * rho / tee.r2;
        assert!(
            (gained - want).abs() <= want * bend,
            "the round gained {gained:e} against {want:e} along the crease"
        );
    }
}
