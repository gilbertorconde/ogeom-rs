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
    leaning_drum_seamed(0.0)
}

/// [`leaning_drum`] with the wall's seam turned `turn` about the axis from
/// `+x` toward `+y`.
fn leaning_drum_seamed(turn: f64) -> (Model, Shape, Shape) {
    leaning_drum_pocketed(turn, &[])
}

/// A slot cut into the block's top beside the drum's foot: a box
/// [`POCKET_WIDE`] wide about the vertical plane through the axis's foot at
/// `at` radians from `+x` toward `+y`, from `inside` out along that plane
/// past the block's side, [`POCKET_DEEP`] deep. It stands clear of the drum and holds the ball's
/// line of contact on the top where it crosses it.
struct Pocket {
    at: f64,
    inside: f64,
}

const POCKET_WIDE: f64 = 0.4;
const POCKET_DEEP: f64 = 0.1;

/// The pocket's way out from the axis's foot and its way across.
fn pocket_frame(at: f64) -> (Vector, Vector) {
    (
        Vector::new(at.cos(), at.sin(), 0.0),
        Vector::new(-at.sin(), at.cos(), 0.0),
    )
}

/// The block and the drum of [`leaning_drum`], the wall's seam turned
/// `turn` about the axis from `+x` toward `+y`, fused.
fn block_and_drum(turn: f64) -> (Model, Shape) {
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
    let seam = Direction::new(
        Vector::new(a.z, 0.0, -a.x) * turn.cos() + Vector::new(0.0, 1.0, 0.0) * turn.sin(),
        T,
    )
    .unwrap();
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
    (m, solid)
}

/// [`leaning_drum_seamed`] with `pockets` cut into the block's top.
fn leaning_drum_pocketed(turn: f64, pockets: &[Pocket]) -> (Model, Shape, Shape) {
    let (mut m, mut solid) = block_and_drum(turn);
    for pocket in pockets {
        let (out, across) = pocket_frame(pocket.at);
        let corner =
            Point::new(0.0, 0.0, -POCKET_DEEP) + out * pocket.inside - across * (POCKET_WIDE / 2.0);
        let frame = Frame::new(corner, Direction::Z, Direction::new(out, T).unwrap(), T).unwrap();
        let cutter = ogeom_algo::make_box(&mut m, frame, (15.0, POCKET_WIDE, 1.0), T)
            .unwrap()
            .shape;
        solid = ogeom_bool::cut(&mut m, &solid, &cutter, T).unwrap().shape;
    }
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
    // The wall's piece under the split: the one cylinder face that stands
    // no higher than the split.
    let under: Vec<Shape> = explore_unique(&m, &solid, ShapeType::Face)
        .unwrap()
        .into_iter()
        .filter(|f| {
            use ogeom_geom::Surface as _;
            let data = m.node(f).unwrap().data().as_face().unwrap();
            let high = ogeom_algo::shape_bounds(&m, f, T)
                .unwrap()
                .high()
                .unwrap()
                .z;
            m.geometry().surface(data.surface).unwrap().kind() == ogeom_geom::SurfaceKind::Cylinder
                && high < SPLIT + 1e-3
        })
        .collect();
    let [under] = under.as_slice() else {
        panic!("{} pieces of the wall under the split", under.len());
    };
    let under = under.clone();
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
/// 1e-5, both its ends on the split within 1e-6. Read as a stretch of no
/// length, the loop on the top overlaps none of the wall's, and the
/// request is refused.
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

/// The angle about the axis from `+x` leaned over (`(cos, 0, -sin)` of
/// the lean) toward `+y`, in `0..2 pi`.
fn about_axis(p: Point) -> f64 {
    let lean = LEAN.to_radians();
    let q = p - Point::ORIGIN;
    let x = q.dot(Vector::new(lean.cos(), 0.0, -lean.sin()));
    q.y.atan2(x).rem_euclid(core::f64::consts::TAU)
}

/// Where the ball touches the top with its centre over the wall at angle
/// `phi` about the axis: its centre a radius over the top and `R + ROUND`
/// from the axis, `ROUND` straight under it.
fn on_top_at(phi: f64) -> Point {
    let lean = LEAN.to_radians();
    let rho = R + ROUND;
    let along = (ROUND + rho * lean.sin() * phi.cos()) / lean.cos();
    let out =
        Vector::new(lean.cos(), 0.0, -lean.sin()) * phi.cos() + Vector::new(0.0, phi.sin(), 0.0);
    Point::ORIGIN + axis() * along + out * rho - Vector::new(0.0, 0.0, ROUND)
}

/// The angle about the axis where the ball's contact on the top crosses
/// a side of the pocket at `at`, `side` -1 for the side it meets first
/// going round toward `+y`, 1 for the other: halving on a radian either
/// side of `at`, the contact moving across the pocket that way there.
fn crossing(at: f64, side: f64) -> f64 {
    let (_, across) = pocket_frame(at);
    let f = |phi: f64| (on_top_at(phi) - Point::ORIGIN).dot(across) - side * POCKET_WIDE / 2.0;
    let (mut lo, mut hi) = (at - 0.5, at + 0.5);
    assert!(f(lo) < 0.0 && f(hi) > 0.0, "no crossing about {at}");
    for _ in 0..80 {
        let mid = f64::midpoint(lo, hi);
        if f(mid) < 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    f64::midpoint(lo, hi)
}

/// The wall's piece a trimmed round keeps over the stretches `runs`
/// (angles about the axis): the wall between the ball's contact and the
/// split. A
/// point of the wall at angle `phi` stands `(z + R sin(LEAN) cos(phi)) /
/// cos(LEAN)` along the axis at height `z`, and the contact stands where
/// the ball's centre does, at `ROUND` over the top and `R + ROUND` out; so
/// over a run the piece is `R / cos(LEAN)` times `(SPLIT - ROUND) (phi1 -
/// phi0) - ROUND sin(LEAN) (sin phi1 - sin phi0)`.
fn wall_kept(runs: &[(f64, f64)]) -> f64 {
    let lean = LEAN.to_radians();
    runs.iter()
        .map(|&(p0, p1)| {
            R / lean.cos()
                * ((SPLIT - ROUND) * (p1 - p0) - ROUND * lean.sin() * (p1.sin() - p0.sin()))
        })
        .sum()
}

/// A trimmed sheet's faces checked against the runs `runs` it rounds
/// (angles about the axis, in order): open along its rims and nowhere else
/// wrong; one round a run, each standing [`ROUND`] from the ball's centre
/// line within 1e-5, its rail on the wall each an edge of the wall's piece
/// standing [`R`] from the axis within 1e-5, end to end, its two ends at
/// the run's ends within 1e-5 of a radian; the wall's piece of
/// [`wall_kept`]'s area over the stretch it holds the ball, a quarter turn
/// either side of `-x`, within what its line's fit allows (1e-5 of the
/// line's length, twice over); and the top, where given, one piece of area
/// `top` within 1e-6 of it (slots across it leave it in several pieces). Back come the rails' edge counts, in run order.
fn trimmed_holds(m: &Model, sheet: &Shape, runs: &[(f64, f64)], top: Option<f64>) -> Vec<usize> {
    let diagnosis = ogeom_algo::check(m, sheet, T).unwrap();
    assert!(
        diagnosis
            .problems
            .iter()
            .all(|p| p.what.contains("so the shell is open along them")),
        "{diagnosis:?}"
    );
    let kind = |f: &Shape| {
        use ogeom_geom::Surface as _;
        let data = m.node(f).unwrap().data().as_face().unwrap();
        m.geometry().surface(data.surface).unwrap().kind()
    };
    let faces = explore_unique(m, sheet, ShapeType::Face).unwrap();
    let walls: Vec<&Shape> = faces
        .iter()
        .filter(|f| kind(f) == ogeom_geom::SurfaceKind::Cylinder)
        .collect();
    let tops: Vec<&Shape> = faces
        .iter()
        .filter(|f| kind(f) == ogeom_geom::SurfaceKind::Plane)
        .collect();
    let [wall] = walls.as_slice() else {
        panic!("{} pieces of the wall", walls.len());
    };
    let rounds: Vec<&Shape> = faces
        .iter()
        .filter(|f| !f.is_same(wall) && !tops.iter().any(|t| t.is_same(f)))
        .collect();
    assert_eq!(rounds.len(), runs.len(), "one round a run");
    let a = axis();
    let off_axis = |p: Point| {
        let q = p - Point::ORIGIN;
        (q - a * q.dot(a)).magnitude()
    };
    let of_wall = explore_unique(m, wall, ShapeType::Edge).unwrap();
    let fine = ogeom_mesh::Deflection {
        chord: 1e-4,
        ..ogeom_mesh::Deflection::default()
    };
    let mut found: Vec<(f64, f64, usize)> = Vec::new();
    for round in rounds {
        let mesh =
            ogeom_mesh::triangulate_face(m, round, ogeom_mesh::Deflection::default(), T).unwrap();
        let worst = mesh
            .positions
            .iter()
            .map(|p| (to_centre_line(*p) - ROUND).abs())
            .fold(0.0, f64::max);
        assert!(worst < 1e-5, "a round stands {worst} off the ball's sweep");
        let mut ends = Vec::new();
        let mut rail = 0;
        for edge in explore_unique(m, round, ShapeType::Edge).unwrap() {
            if !of_wall.iter().any(|e| e.is_same(&edge)) {
                continue;
            }
            rail += 1;
            let line = ogeom_mesh::polyline_of_edge(m, &edge, fine, T).unwrap();
            let worst = line
                .iter()
                .map(|p| (off_axis(*p) - R).abs())
                .fold(0.0, f64::max);
            assert!(
                worst < 1e-5,
                "a rail stands {worst} off the wall's cylinder"
            );
            ends.push(line[0]);
            ends.push(line[line.len() - 1]);
        }
        // The rail's ends: the points only one of its edges ends at.
        let mut lone: Vec<f64> = ends
            .iter()
            .filter(|p| ends.iter().filter(|q| q.distance(**p) < 1e-6).count() == 1)
            .map(|p| about_axis(*p))
            .collect();
        assert_eq!(
            lone.len(),
            2,
            "a rail's edges do not run end to end: {ends:?}"
        );
        lone.sort_by(f64::total_cmp);
        found.push((lone[0], lone[1], rail));
    }
    found.sort_by(|x, y| x.0.total_cmp(&y.0));
    for (&(p0, p1), &(g0, g1, _)) in runs.iter().zip(&found) {
        assert!(
            (g0 - p0).abs() < 1e-5 && (g1 - p1).abs() < 1e-5,
            "a rail runs {g0}..{g1} about the axis, its run {p0}..{p1}"
        );
    }
    // The wall is cut along its whole line of contact, which it holds over
    // a quarter turn either side of `-x` (`SPLIT` being `ROUND`), runs or
    // gaps between them.
    let half = core::f64::consts::FRAC_PI_2;
    let want = wall_kept(&[(half, 3.0 * half)]);
    let length = R * core::f64::consts::PI;
    let got = area(m, wall);
    assert!(
        (got - want).abs() <= 2.0 * 1e-5 * length,
        "the wall keeps {got}, between the contact and the split {want}"
    );
    if let Some(want) = top {
        let [plane] = tops.as_slice() else {
            panic!("{} pieces of the top", tops.len());
        };
        let got = area(m, plane);
        assert!(
            (got - want).abs() <= 1e-6 * want,
            "the top keeps {got}, outside the contact's ellipse {want}"
        );
    }
    found.into_iter().map(|(_, _, rail)| rail).collect()
}

/// The trimmed round with the wall's seam turned 0.3 off `-x` toward `+y`,
/// inside the stretch the wall's piece holds the ball over: the line of
/// contact on the wall crosses the seam, and the face is cut along it in
/// two edges meeting there. The round's rail on the wall runs along both,
/// its ends where the line enters and leaves the wall's piece, so neither
/// edge is cut.
///
/// The sheet must hold as [`trimmed_holds`] reads it over the run a
/// quarter turn either side of `-x` (where the contact stands under the
/// split, `SPLIT` being `ROUND`), its rail two edges, and the top keeping
/// `400 - pi (R + ROUND)^2 / cos(LEAN)`. Cut along one edge only, the face
/// is refused.
#[test]
fn a_trimmed_round_runs_its_rail_across_the_face_s_seam() {
    let (mut m, wall, top) = leaning_drum_seamed(core::f64::consts::PI - 0.3);
    let sheet = ogeom_fillet::fillet_faces(&mut m, &wall, &top, ROUND, true, T)
        .unwrap()
        .shape;
    let rho = R + ROUND;
    let top = 400.0 - core::f64::consts::PI * rho * rho / axis().z;
    let half = core::f64::consts::FRAC_PI_2;
    let rails = trimmed_holds(&m, &sheet, &[(half, 3.0 * half)], Some(top));
    assert_eq!(rails, [2], "the rail's edges");
}

/// The same round with two pockets in the top across its contact, at 130
/// and 210 degrees, either side of the seam at about 163: three runs on
/// the wall's one line of contact, the middle one across the seam. Each
/// pocket's sides end a run where the ball's contact on the top crosses
/// them, inside an edge of the line on the wall, so both edges are cut,
/// one either side of the seam, and the middle run's rail is a piece of
/// each.
///
/// The sheet must hold as [`trimmed_holds`] reads it over the three runs,
/// each pocket's crossings read in closed form, the middle rail two edges
/// and the others one.
#[test]
fn a_trimmed_round_cuts_its_line_of_contact_inside_each_edge_across_the_seam() {
    let pockets = [
        Pocket {
            at: 130f64.to_radians(),
            inside: 2.13,
        },
        Pocket {
            at: 210f64.to_radians(),
            inside: 2.17,
        },
    ];
    let (mut m, wall, top) = leaning_drum_pocketed(core::f64::consts::PI - 0.3, &pockets);
    let sheet = ogeom_fillet::fillet_faces(&mut m, &wall, &top, ROUND, true, T)
        .unwrap()
        .shape;
    let half = core::f64::consts::FRAC_PI_2;
    let runs = [
        (half, crossing(pockets[0].at, -1.0)),
        (crossing(pockets[0].at, 1.0), crossing(pockets[1].at, -1.0)),
        (crossing(pockets[1].at, 1.0), 3.0 * half),
    ];
    let rails = trimmed_holds(&m, &sheet, &runs, None);
    assert_eq!(rails, [1, 2, 1], "the rails' edges");
}

/// The same round with one slot whose near side crosses the ball's
/// contact on the top just where its contact on the wall crosses the
/// wall's seam (the slot's angle found by halving on [`crossing`]): the
/// first run ends at the seam's vertex on the wall's line of contact,
/// within the vertex's tolerance of it. The run's end is taken at that
/// vertex, so the edge beyond it is not cut a sliver short.
///
/// The sheet must hold as [`trimmed_holds`] reads it over the two runs,
/// each rail one edge, and no edge the cut leaves on the wall's piece (one
/// the wall did not have) may be shorter than 1e-3.
#[test]
fn a_trimmed_round_ending_at_the_seam_s_vertex_leaves_no_sliver() {
    let seam = core::f64::consts::PI - 0.3;
    let (mut lo, mut hi) = (seam - 0.3, seam + 0.3);
    for _ in 0..80 {
        let mid = f64::midpoint(lo, hi);
        if crossing(mid, -1.0) < seam {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let at = f64::midpoint(lo, hi);
    let pockets = [Pocket { at, inside: 2.18 }];
    let (mut m, wall, top) = leaning_drum_pocketed(seam, &pockets);
    let given = explore_unique(&m, &wall, ShapeType::Edge).unwrap();
    let sheet = ogeom_fillet::fillet_faces(&mut m, &wall, &top, ROUND, true, T)
        .unwrap()
        .shape;
    let half = core::f64::consts::FRAC_PI_2;
    let runs = [(half, seam), (crossing(at, 1.0), 3.0 * half)];
    let rails = trimmed_holds(&m, &sheet, &runs, None);
    assert_eq!(rails, [1, 1], "the rails' edges");
    let faces = explore_unique(&m, &sheet, ShapeType::Face).unwrap();
    for face in faces {
        use ogeom_geom::Surface as _;
        let data = m.node(&face).unwrap().data().as_face().unwrap();
        if m.geometry().surface(data.surface).unwrap().kind() != ogeom_geom::SurfaceKind::Cylinder {
            continue;
        }
        for edge in explore_unique(&m, &face, ShapeType::Edge).unwrap() {
            if given.iter().any(|e| e.is_same(&edge)) {
                continue;
            }
            let line =
                ogeom_mesh::polyline_of_edge(&m, &edge, ogeom_mesh::Deflection::default(), T)
                    .unwrap();
            let length: f64 = line.windows(2).map(|w| w[0].distance(w[1])).sum();
            assert!(length > 1e-3, "the cut leaves an edge {length} long");
        }
    }
}

/// [`block_and_drum`] with a step fused against the drum's foot where it
/// leans, `-0.5 < y < 0.5` and `1.2 < x < 3.5`, 0.5 over the top, its wall
/// left whole: the model, the wall and the block's top. The step stands
/// over the ball's contact on both faces there, so both lose the ball
/// between its sides, and the wall's piece over its line of contact runs
/// on round the drum to its rim, its seam with it.
fn leaning_drum_stepped(turn: f64) -> (Model, Shape, Shape) {
    let (mut m, solid) = block_and_drum(turn);
    let frame = Frame::new(Point::new(1.2, -0.5, -0.1), Direction::Z, Direction::X, T).unwrap();
    let step = ogeom_algo::make_box(&mut m, frame, (2.3, 1.0, 0.6), T)
        .unwrap()
        .shape;
    let solid = ogeom_bool::fuse(&mut m, &solid, &step, T).unwrap().shape;
    let wall = pick(&m, &solid, ogeom_geom::SurfaceKind::Cylinder, on_wall(1.0));
    let top = pick(
        &m,
        &solid,
        ogeom_geom::SurfaceKind::Plane,
        Point::new(5.0, 5.0, 0.0),
    );
    (m, wall, top)
}

/// The trimmed round where a step at the drum's foot on the side it leans
/// toward takes the ball off both faces, the wall left whole and its seam
/// turned 0.3 off `-x` toward `+y`: one run round the far side, its line of
/// contact on the wall crossing the seam. The wall's piece kept over the
/// line runs on round to the rim and keeps the seam, which its ring walks
/// out from the line's vertex there and back; the rail runs on through
/// that vertex from one edge to the other.
///
/// The sheet must be open along its rims and nowhere else wrong; the
/// wall's piece one face whose ring walks an edge twice; one round,
/// standing [`ROUND`] from the ball's centre line within 1e-5; its rail on
/// the wall two edges of the wall's piece end to end, standing [`R`] from
/// the axis within 1e-5, ending where the ball's contact on the wall meets
/// the step's sides `y = -0.5` and `y = 0.5` (the wall's contact, `R` from
/// the axis, meets them before the top's, `R + ROUND` out), within 1e-5.
#[test]
fn a_trimmed_round_runs_its_rail_through_the_seam_the_kept_piece_walks() {
    let (mut m, wall, top) = leaning_drum_stepped(core::f64::consts::PI - 0.3);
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
    let kind = |f: &Shape| {
        use ogeom_geom::Surface as _;
        let data = m.node(f).unwrap().data().as_face().unwrap();
        m.geometry().surface(data.surface).unwrap().kind()
    };
    let faces = explore_unique(&m, &sheet, ShapeType::Face).unwrap();
    let walls: Vec<&Shape> = faces
        .iter()
        .filter(|f| kind(f) == ogeom_geom::SurfaceKind::Cylinder)
        .collect();
    let [wall] = walls.as_slice() else {
        panic!("{} pieces of the wall", walls.len());
    };
    let mut seamed = false;
    for ring in m
        .children_of(&wall.oriented(ogeom_topo::Orientation::Forward))
        .unwrap()
    {
        let edges = m
            .children_of(&ring.oriented(ogeom_topo::Orientation::Forward))
            .unwrap();
        seamed |= edges
            .iter()
            .any(|e| edges.iter().filter(|x| x.is_same(e)).count() == 2);
    }
    assert!(seamed, "the wall's piece keeps no seam");
    let rounds: Vec<&Shape> = faces
        .iter()
        .filter(|f| {
            !matches!(
                kind(f),
                ogeom_geom::SurfaceKind::Cylinder | ogeom_geom::SurfaceKind::Plane
            )
        })
        .collect();
    let [round] = rounds.as_slice() else {
        panic!("{} rounds", rounds.len());
    };
    let mesh =
        ogeom_mesh::triangulate_face(&m, round, ogeom_mesh::Deflection::default(), T).unwrap();
    let worst = mesh
        .positions
        .iter()
        .map(|p| (to_centre_line(*p) - ROUND).abs())
        .fold(0.0, f64::max);
    assert!(
        worst < 1e-5,
        "the round stands {worst} off the ball's sweep"
    );
    let a = axis();
    let off_axis = |p: Point| {
        let q = p - Point::ORIGIN;
        (q - a * q.dot(a)).magnitude()
    };
    let of_wall = explore_unique(&m, wall, ShapeType::Edge).unwrap();
    let fine = ogeom_mesh::Deflection {
        chord: 1e-4,
        ..ogeom_mesh::Deflection::default()
    };
    let mut ends = Vec::new();
    let mut rail = 0;
    for edge in explore_unique(&m, round, ShapeType::Edge).unwrap() {
        if !of_wall.iter().any(|e| e.is_same(&edge)) {
            continue;
        }
        rail += 1;
        let line = ogeom_mesh::polyline_of_edge(&m, &edge, fine, T).unwrap();
        let worst = line
            .iter()
            .map(|p| (off_axis(*p) - R).abs())
            .fold(0.0, f64::max);
        assert!(
            worst < 1e-5,
            "the rail stands {worst} off the wall's cylinder"
        );
        ends.push(line[0]);
        ends.push(line[line.len() - 1]);
    }
    assert_eq!(rail, 2, "the rail's edges");
    let mut lone: Vec<f64> = ends
        .iter()
        .filter(|p| ends.iter().filter(|q| q.distance(**p) < 1e-6).count() == 1)
        .map(|p| p.y)
        .collect();
    lone.sort_by(f64::total_cmp);
    assert_eq!(
        lone.len(),
        2,
        "the rail's edges do not run end to end: {ends:?}"
    );
    assert!(
        (lone[0] + 0.5).abs() < 1e-5 && (lone[1] - 0.5).abs() < 1e-5,
        "the rail ends at y {lone:?}, off the step's sides"
    );
}
