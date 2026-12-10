//! A rod standing half out of a block's top, the concave crease between
//! its wall and the top rounded by a ball wider than the rod, on the world
//! frame and on a frame turned off every axis. The ball overhangs the
//! block's side, so the round is closed into a tool and applied by a
//! boolean; its end caps hold the crease square to the end faces.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_core::Tolerances;
use ogeom_fillet::BlendRequest;
use ogeom_math::{Direction, Frame, Point, Vector};
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

const RADIUS: f64 = 2.7;
const YC: f64 = -0.18;
const WIDTH: f64 = 12.0;
const DEPTH: f64 = 3.4;
const LENGTH: f64 = 5.4;
const BALL: f64 = 3.0;

fn volume(m: &Model, s: &Shape) -> f64 {
    ogeom_algo::volume_properties(m, s, ogeom_mesh::Deflection::default(), T)
        .unwrap()
        .mass
}

fn face_at(m: &Model, s: &Shape, p: Point) -> Shape {
    let d = ogeom_mesh::Deflection::with_chord(1e-3).unwrap();
    explore_unique(m, s, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| {
            matches!(
                ogeom_algo::classify_on_face(m, f, p, d, T),
                Ok(ogeom_algo::Containment::In)
            )
        })
        .unwrap()
}

/// The block `WIDTH` by `DEPTH` below the plane y = 0 of `frame`, fused
/// with the rod of radius `RADIUS` about the line x = 0, y = `YC`, both
/// `LENGTH` long along z; with the rod's wall and the top beside it at
/// positive x.
fn rod_in_block(m: &mut Model, frame: &Frame) -> (Shape, Shape, Shape) {
    let (x, y, z) = (frame.x().vector(), frame.y().vector(), frame.z().vector());
    let at = |a: f64, b: f64, c: f64| frame.origin() + x * a + y * b + z * c;
    let dir = |v: Vector| Direction::new(v, T).unwrap();
    let block = Frame::new(at(-WIDTH / 2.0, -DEPTH, 0.0), dir(z), dir(x), T).unwrap();
    let block = ogeom_algo::make_box(m, block, (WIDTH, DEPTH, LENGTH), T)
        .unwrap()
        .shape;
    let axis = Frame::new(at(0.0, YC, 0.0), dir(z), dir(-y), T).unwrap();
    let rod = ogeom_algo::make_cylinder(m, axis, RADIUS, LENGTH, T)
        .unwrap()
        .shape;
    let solid = ogeom_bool::fuse(m, &block, &rod, T).unwrap().shape;
    let xv = (RADIUS * RADIUS - YC * YC).sqrt();
    let wall = face_at(m, &solid, at(0.0, YC + RADIUS, LENGTH / 2.0));
    let top = face_at(m, &solid, at((xv + WIDTH / 2.0) / 2.0, 0.0, LENGTH / 2.0));
    (solid, wall, top)
}

/// The sharp solid's volume: the block and the rod's segment above the
/// top.
fn sharp() -> f64 {
    let d = -YC;
    let cap = RADIUS * RADIUS * (d / RADIUS).acos() - d * (RADIUS * RADIUS - d * d).sqrt();
    (WIDTH * DEPTH + cap) * LENGTH
}

/// The material the round adds, by hand, as its section times the length.
/// The ball's centre stands `BALL` above the top and `RADIUS + BALL` from
/// the rod's axis. The section is the quadrilateral from the ball's
/// centre through its contact on the top, the crease and its contact on
/// the wall, less the ball's sector between its contacts and the rod's
/// segment between the crease and the wall contact.
fn added() -> f64 {
    let reach = RADIUS + BALL;
    let xc = (reach * reach - (BALL - YC) * (BALL - YC)).sqrt();
    let centre = (xc, BALL);
    let top = (xc, 0.0);
    let crease = ((RADIUS * RADIUS - YC * YC).sqrt(), 0.0);
    let wall = (xc * RADIUS / reach, YC + (BALL - YC) * RADIUS / reach);
    let quad = [centre, top, crease, wall];
    let mut twice = 0.0;
    for k in 0..4 {
        let (p, q) = (quad[k], quad[(k + 1) % 4]);
        twice += p.0 * q.1 - q.0 * p.1;
    }
    let angle = |o: (f64, f64), a: (f64, f64), b: (f64, f64)| {
        let (u, v) = ((a.0 - o.0, a.1 - o.1), (b.0 - o.0, b.1 - o.1));
        (u.0 * v.1 - u.1 * v.0).atan2(u.0 * v.0 + u.1 * v.1).abs()
    };
    let sector = 0.5 * BALL * BALL * angle(centre, top, wall);
    let phi = angle((0.0, YC), crease, wall);
    let segment = 0.5 * RADIUS * RADIUS * (phi - phi.sin());
    (0.5 * twice.abs() - sector - segment) * LENGTH
}

/// A frame turned off every axis of the model.
fn turned() -> Frame {
    let z = Vector::new(0.574_692, 0.783_221, -0.237_263);
    let x = Vector::new(-0.818_370, 0.550_009, -0.166_616);
    let z = z.normalized(T).unwrap();
    let x = (x - z * x.dot(z)).normalized(T).unwrap();
    Frame::new(
        Point::new(-0.3, -1.8, -0.15),
        Direction::new(z, T).unwrap(),
        Direction::new(x, T).unwrap(),
        T,
    )
    .unwrap()
}

/// The crease rounded by its edge and by its two faces gives the hand
/// volume on either frame.
#[test]
fn a_rod_crease_rounded_by_a_wide_ball_closes_on_any_frame() {
    let want = sharp() + added();
    for frame in [Frame::WORLD, turned()] {
        let mut m = Model::new();
        let (solid, wall, top) = rod_in_block(&mut m, &frame);
        assert!((volume(&m, &solid) - sharp()).abs() < 1e-6 * sharp());
        let shared = explore_unique(&m, &wall, ShapeType::Edge).unwrap();
        let crease: Vec<Shape> = explore_unique(&m, &top, ShapeType::Edge)
            .unwrap()
            .into_iter()
            .filter(|e| shared.iter().any(|w| w.is_same(e)))
            .collect();
        assert_eq!(crease.len(), 1);
        let round = BlendRequest::new()
            .round(crease, BALL)
            .build(&mut m, &solid, T)
            .unwrap()
            .shape;
        let got = volume(&m, &round);
        assert!(
            (got - want).abs() < 1e-6 * want,
            "round: {got} against {want} by hand"
        );
        let blend = ogeom_fillet::blend_faces(&mut m, &solid, &wall, &top, BALL, T)
            .unwrap()
            .shape;
        let got = volume(&m, &blend);
        assert!(
            (got - want).abs() < 1e-6 * want,
            "blend_faces: {got} against {want} by hand"
        );
    }
}
