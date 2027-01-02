//! A pipe-and-branch tee's closed crease rounded: where the round's band,
//! tangent to each wall along its contact, grazes the wall past the
//! contact's vertex at the band's seam, and where its closed fit strays past
//! a wall beside its seam.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_algo::{PointDistance, make_cylinder};
use ogeom_core::Tolerances;
use ogeom_geom::Curve3d as _;
use ogeom_math::{Direction, Frame, Point, Vector};
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// The face of `solid` nearest `at`.
fn face_at(model: &Model, solid: &Shape, at: Point) -> Shape {
    explore_unique(model, solid, ShapeType::Face)
        .unwrap()
        .into_iter()
        .map(|f| {
            let d = PointDistance::of(model, &f, T)
                .unwrap()
                .nearest(model, at, T)
                .unwrap()
                .0;
            (d, f)
        })
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap()
        .1
}

/// A tee as the stress sweep builds one: a pipe of radius `r1` along the
/// frame's x axis, `2 reach` long and centred on its origin, fused with a
/// branch of radius `r2` standing from the frame's origin moved `off` along
/// its y axis, its axis leaning `slant` radians from the frame's z axis
/// towards its x axis, `tall` long.
struct Tee {
    origin: [f64; 3],
    z: [f64; 3],
    x: [f64; 3],
    r1: f64,
    r2: f64,
    slant: f64,
    off: f64,
    reach: f64,
    tall: f64,
}

/// What [`Tee::built`] makes: the fused tee, the edges of its closed
/// crease, and the two walls' axes as a point and a unit direction each.
struct BuiltTee {
    model: Model,
    sharp: Shape,
    crease: Vec<Shape>,
    pipe: (Point, Vector),
    branch: (Point, Vector),
}

impl Tee {
    fn built(&self) -> BuiltTee {
        let mut model = Model::new();
        let v = |c: [f64; 3]| Vector::new(c[0], c[1], c[2]);
        let g = Frame::new(
            Point::new(self.origin[0], self.origin[1], self.origin[2]),
            Direction::new(v(self.z), T).unwrap(),
            Direction::new(v(self.x), T).unwrap(),
            T,
        )
        .unwrap();
        let (gx, gy, gz) = (g.x().vector(), g.y().vector(), g.z().vector());
        let pipe_frame = Frame::new(
            g.origin() - gx * self.reach,
            Direction::new(gx, T).unwrap(),
            Direction::new(-gz, T).unwrap(),
            T,
        )
        .unwrap();
        let pipe = make_cylinder(&mut model, pipe_frame, self.r1, 2.0 * self.reach, T)
            .unwrap()
            .shape;
        let (s, c) = self.slant.sin_cos();
        let axis = gx * s + gz * c;
        let across = gx * c - gz * s;
        let start = g.origin() + gy * self.off;
        let branch_frame = Frame::new(
            start,
            Direction::new(axis, T).unwrap(),
            Direction::new(-across, T).unwrap(),
            T,
        )
        .unwrap();
        let branch = make_cylinder(&mut model, branch_frame, self.r2, self.tall, T)
            .unwrap()
            .shape;
        let sharp = ogeom_bool::fuse(&mut model, &pipe, &branch, T)
            .unwrap()
            .shape;
        let pipe_wall = face_at(
            &model,
            &sharp,
            g.origin() + gx * (self.reach * 0.8) + gy * self.r1,
        );
        let branch_wall = face_at(
            &model,
            &sharp,
            start + axis * (self.tall * 0.85) + gy * self.r2,
        );
        let theirs = explore_unique(&model, &branch_wall, ShapeType::Edge).unwrap();
        let crease: Vec<Shape> = explore_unique(&model, &pipe_wall, ShapeType::Edge)
            .unwrap()
            .into_iter()
            .filter(|e| theirs.iter().any(|t| t.node() == e.node()))
            .collect();
        assert!(!crease.is_empty());
        BuiltTee {
            model,
            sharp,
            crease,
            pipe: (g.origin(), gx),
            branch: (start, axis),
        }
    }
}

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

/// A tee: a pipe of radius 2.727 with a branch of radius 1.096 fused into
/// it, the branch's axis slanted 20.2 degrees and off the pipe's by 0.620,
/// their closed concave crease rounded at 0.0532. The round's closed band,
/// fitted to its target alone, stands past the pipe beside its seam and
/// crosses it at a hair's angle, and its tool boolean refuses; held to its
/// seats it closes against both walls. It builds one valid solid, gaining
/// the fill the ball's sections sum to along the crease, within the
/// crease's bend.
#[test]
#[ignore = "heavy: a refused tool boolean, then the band held to its seats"]
fn a_tee_crease_round_whose_closed_band_is_held_to_its_seats_builds() {
    let tee = Tee {
        origin: [2.5914708784962857, -2.200762690028047, 2.873839924694173],
        z: [0.4704997309185812, 0.6966187754504207, 0.5416200558468076],
        x: [
            -2.879936767247759e-17,
            0.6138032312546787,
            -0.7894590510604813,
        ],
        r1: 2.726661323681121,
        r2: 1.0964642494975803,
        slant: 0.3530991379310561,
        off: -0.619847906123462,
        reach: 7.823125573178701,
        tall: 7.090386519262651,
    };
    let rho = 0.053160476314268304;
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
    let chord = ogeom_mesh::Deflection::with_chord(1e-4).unwrap();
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
