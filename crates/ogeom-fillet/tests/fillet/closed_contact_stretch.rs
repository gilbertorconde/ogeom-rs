//! A round between two separate faces round a loop, where one face holds
//! the ball the whole way round and the other only over part of it.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_core::Tolerances;
use ogeom_geom::Curve3d as _;
use ogeom_math::{Direction, Frame, Plane, Point, Vector};
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// The drum's radius, its lean toward `+x` from upright in degrees, the
/// height its wall is split at over the block's top, and the round's
/// radius.
const R: f64 = 2.0;
const LEAN: f64 = 20.0;
const SPLIT: f64 = 0.2;
const ROUND: f64 = 0.2;

fn axis() -> Vector {
    let lean = LEAN.to_radians();
    Vector::new(lean.sin(), 0.0, lean.cos())
}

/// A 20 by 20 block whose top is `z = 0`, and on it a drum of radius [`R`]
/// whose axis through the origin leans [`LEAN`] toward `+x`, its wall's
/// seam on that side, the wall split by the plane `z = SPLIT`: the model,
/// the wall's piece under the split and the block's top.
///
/// The ball's contact on the wall stands highest where the drum leans
/// over the top (about 0.27 up) and lowest across from it (about 0.13), so
/// the piece under the split holds it only on the side away from the lean,
/// clear of the seam, and the top holds it all the way round.
fn leaning_drum() -> (Model, Shape, Shape) {
    let mut m = Model::new();
    let block = Frame::new(
        Point::new(-10.0, -10.0, -3.0),
        Direction::Z,
        Direction::X,
        T,
    )
    .unwrap();
    let block = ogeom_algo::make_box(&mut m, block, (20.0, 20.0, 3.0), T)
        .unwrap()
        .shape;
    let a = axis();
    let sunk = (R * LEAN.to_radians().sin() + 0.3) / a.z;
    let seam = Direction::new(Vector::new(a.z, 0.0, -a.x), T).unwrap();
    let drum = Frame::new(
        Point::ORIGIN - a * sunk,
        Direction::new(a, T).unwrap(),
        seam,
        T,
    )
    .unwrap();
    let drum = ogeom_algo::make_cylinder(&mut m, drum, R, sunk + 4.0, T)
        .unwrap()
        .shape;
    let solid = ogeom_bool::fuse(&mut m, &block, &drum, T).unwrap().shape;
    let wall = pick(&m, &solid, ogeom_geom::SurfaceKind::Cylinder, on_wall(1.0));
    // The wall cut along the plane `z = SPLIT`.
    let plane: ogeom_geom::SurfaceGeometry = ogeom_geom::PlaneSurface::over(
        Plane::through(Point::new(0.0, 0.0, SPLIT), Direction::Z),
        (-50.0, 50.0),
        (-50.0, 50.0),
    )
    .unwrap()
    .into();
    let surface = {
        let data = m.node(&wall).unwrap().data().as_face().unwrap();
        m.geometry().surface(data.surface).unwrap().clone()
    };
    let ogeom_intersect::SurfaceIntersection::Along(curves) = ogeom_intersect::intersect_surfaces(
        &plane,
        &surface,
        ogeom_intersect::IntersectOptions::default(),
        T,
    )
    .unwrap() else {
        panic!("the plane misses the wall");
    };
    let edges: Vec<Shape> = curves
        .into_iter()
        .map(|c| {
            let range = c.curve.domain();
            ogeom_algo::make_edge(&mut m, c.curve, range, T)
                .unwrap()
                .shape
        })
        .collect();
    let solid = ogeom_heal::split_face(
        &mut m,
        &solid,
        &wall,
        &edges,
        ogeom_heal::Projection::OnFace,
        T,
    )
    .unwrap()
    .shape;
    let under = pick(
        &m,
        &solid,
        ogeom_geom::SurfaceKind::Cylinder,
        on_wall(SPLIT / 2.0),
    );
    let top = pick(
        &m,
        &solid,
        ogeom_geom::SurfaceKind::Plane,
        Point::new(5.0, 5.0, 0.0),
    );
    (m, under, top)
}

/// The point of the wall at height `z` on its line through `-x`, the side
/// away from the lean.
fn on_wall(z: f64) -> Point {
    let a = axis();
    let out = Vector::new(-a.z, 0.0, a.x);
    let at = Point::ORIGIN + out * R;
    at + a * ((z - at.z) / a.z)
}

fn pick(m: &Model, solid: &Shape, want: ogeom_geom::SurfaceKind, at: Point) -> Shape {
    use ogeom_geom::Surface as _;
    let found: Vec<Shape> = explore_unique(m, solid, ShapeType::Face)
        .unwrap()
        .into_iter()
        .filter(|f| {
            let data = m.node(f).unwrap().data().as_face().unwrap();
            m.geometry().surface(data.surface).unwrap().kind() == want
        })
        .filter(|f| {
            ogeom_algo::classify_on_face(m, f, at, ogeom_mesh::Deflection::default(), T).unwrap()
                == ogeom_algo::Containment::In
        })
        .collect();
    let [face] = found.as_slice() else {
        panic!("{} faces of {want:?} at {at:?}", found.len());
    };
    face.clone()
}

fn area(m: &Model, s: &Shape) -> f64 {
    ogeom_algo::surface_properties(m, s, ogeom_mesh::Deflection::default(), T)
        .unwrap()
        .mass
}

/// The ball's centre runs a radius over the top and a radius off the
/// wall: where the plane `z = ROUND` cuts the cylinder of radius
/// `R + ROUND` about the axis, the ellipse about the axis's point at that
/// height with half axes `(R + ROUND) / cos(LEAN)` along `x` and
/// `R + ROUND` along `y`.
fn centre_at(t: f64) -> Point {
    let rho = R + ROUND;
    let a = axis();
    Point::new(
        ROUND * a.x / a.z + rho / a.z * t.cos(),
        rho * t.sin(),
        ROUND,
    )
}

/// How far `p` stands from the ball's centre line: the least distance to
/// [`centre_at`], read over a fine sweep of its angle and refined by
/// halving round the best.
fn to_centre_line(p: Point) -> f64 {
    let d = |t: f64| p.distance(centre_at(t));
    let n = 1024;
    let step = core::f64::consts::TAU / f64::from(n);
    let mut best = (0..n)
        .map(|k| f64::from(k) * step)
        .min_by(|x, y| d(*x).total_cmp(&d(*y)))
        .unwrap();
    let mut h = step;
    for _ in 0..60 {
        for t in [best - h, best + h] {
            if d(t) < d(best) {
                best = t;
            }
        }
        h /= 2.0;
    }
    d(best)
}

/// The wall under the split and the top rounded: the top holds the ball
/// all the way round, its line of contact a closed loop on it, and the
/// wall's piece only on the side away from the lean, where the ball's
/// contact stands under the split. The round runs over that stretch,
/// capped where the contact crosses the split.
///
/// Every point of the round must stand [`ROUND`] from the ball's centre
/// line within 1e-5; its edge on the top must lie under that line within
/// 1e-5, and its edge on the wall a radius [`R`] from the axis within
/// 1e-5, both its ends on the split within 1e-6. Read as a stretch of no length, the
/// loop on the top overlaps none of the wall's, and the request is
/// refused.
#[test]
fn a_round_between_separate_faces_runs_where_one_holds_the_ball_round_the_loop() {
    let (mut m, wall, top) = leaning_drum();
    let round = ogeom_fillet::fillet_faces(&mut m, &wall, &top, ROUND, false, T)
        .unwrap()
        .shape;
    let faces = explore_unique(&m, &round, ShapeType::Face).unwrap();
    assert_eq!(faces.len(), 1, "the round is one face");
    let mesh =
        ogeom_mesh::triangulate_face(&m, &faces[0], ogeom_mesh::Deflection::default(), T).unwrap();
    let worst = mesh
        .positions
        .iter()
        .map(|p| (to_centre_line(*p) - ROUND).abs())
        .fold(0.0, f64::max);
    assert!(
        worst < 1e-5,
        "the round stands {worst} off the ball's sweep"
    );
    let fine = ogeom_mesh::Deflection {
        chord: 1e-4,
        ..ogeom_mesh::Deflection::default()
    };
    let a = axis();
    let off_axis = |p: Point| {
        let q = p - Point::ORIGIN;
        (q - a * q.dot(a)).magnitude()
    };
    let (mut on_top, mut on_wall) = (0, 0);
    for edge in explore_unique(&m, &round, ShapeType::Edge).unwrap() {
        let line = ogeom_mesh::polyline_of_edge(&m, &edge, fine, T).unwrap();
        if line.iter().all(|p| p.z.abs() < 1e-6) {
            on_top += 1;
            for p in &line {
                let off = to_centre_line(*p + Vector::new(0.0, 0.0, ROUND));
                assert!(
                    off < 1e-5,
                    "the contact on the top stands {off} off its line"
                );
            }
        } else if line.iter().all(|p| (off_axis(*p) - R).abs() < 1e-5) {
            on_wall += 1;
            for end in [line[0], line[line.len() - 1]] {
                assert!(
                    (end.z - SPLIT).abs() < 1e-6,
                    "the contact on the wall ends at {end:?}, off the split"
                );
            }
        }
    }
    assert_eq!(
        (on_top, on_wall),
        (1, 1),
        "the round's edges on the top and the wall"
    );
}

/// The same round with the two faces trimmed to it. The top, cut round
/// the whole loop along its line of contact, keeps what lies outside it:
/// that line lies under the ball's centre line, an ellipse of half axes
/// `(R + ROUND) / cos(LEAN)` and `R + ROUND`, so the top keeps
/// `400 - pi (R + ROUND)^2 / cos(LEAN)`, within 1e-6 of it. The sheet is
/// open along its rims and nowhere else wrong, and holds the wall's piece,
/// the round and the top.
#[test]
fn a_trimmed_round_cuts_the_face_holding_the_ball_round_the_whole_loop() {
    let (mut m, wall, top) = leaning_drum();
    let sheet = ogeom_fillet::fillet_faces(&mut m, &wall, &top, ROUND, true, T)
        .unwrap()
        .shape;
    let diagnosis = ogeom_algo::check(&m, &sheet, T).unwrap();
    assert!(
        diagnosis
            .problems
            .iter()
            .all(|p| p.what.contains("so the shell is open along them")),
        "{diagnosis:?}"
    );
    let faces = explore_unique(&m, &sheet, ShapeType::Face).unwrap();
    assert_eq!(faces.len(), 3, "the sheet's faces");
    let rho = R + ROUND;
    let want = 400.0 - core::f64::consts::PI * rho * rho / axis().z;
    let got = faces.iter().map(|f| area(&m, f)).fold(0.0, f64::max);
    assert!(
        (got - want).abs() <= 1e-6 * want,
        "the top keeps {got}, the block's top outside the contact's ellipse {want}"
    );
}
