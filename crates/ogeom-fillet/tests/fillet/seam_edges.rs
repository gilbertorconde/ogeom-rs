//! Edges between two faces on one surface (the seams a fuse leaves where
//! coplanar faces meet) have no corner: a blend asked on them skips them.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_core::Tolerances;
use ogeom_fillet::BlendRequest;
use ogeom_math::{Direction, Frame, Point};
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

fn volume(m: &Model, s: &Shape) -> f64 {
    ogeom_algo::volume_properties(m, s, ogeom_mesh::Deflection::default(), T)
        .unwrap()
        .mass
}

/// An L bracket, a 40 x 30 x 4 foot and a 4 x 30 x 40 upright, fused from
/// two boxes: the fuse splits the faces the two share a plane on.
fn fused_l(m: &mut Model) -> Shape {
    let a = ogeom_algo::make_box(m, Frame::WORLD, (40.0, 30.0, 4.0), T)
        .unwrap()
        .shape;
    let b = ogeom_algo::make_box(m, Frame::WORLD, (4.0, 30.0, 40.0), T)
        .unwrap()
        .shape;
    ogeom_bool::fuse(m, &a, &b, T).unwrap().shape
}

/// The same L as one prism of its outline, with no seams.
fn prism_l(m: &mut Model) -> Shape {
    let outline = [
        (0.0, 0.0),
        (40.0, 0.0),
        (40.0, 4.0),
        (4.0, 4.0),
        (4.0, 40.0),
        (0.0, 40.0),
    ]
    .map(|(x, z)| Point::new(x, 0.0, z));
    let wire = ogeom_algo::make_polygon(m, &outline, true, T)
        .unwrap()
        .shape;
    let plane = ogeom_geom::PlaneSurface::over(
        ogeom_math::Plane::through(Point::new(0.0, 0.0, 0.0), Direction::Y),
        (-100.0, 100.0),
        (-100.0, 100.0),
    )
    .unwrap();
    let face = ogeom_algo::make_face(m, plane.into(), &[wire], T)
        .unwrap()
        .shape;
    ogeom_algo::make_prism(m, &face, ogeom_math::Vector::new(0.0, 30.0, 0.0), T)
        .unwrap()
        .shape
}

fn rounded_all(m: &mut Model, s: &Shape) -> Shape {
    let all = explore_unique(m, s, ShapeType::Edge).unwrap();
    let built = BlendRequest::new()
        .round(all, 1.0)
        .build(m, s, T)
        .unwrap_or_else(|e| panic!("{e}"));
    let diagnosis = ogeom_algo::check(m, &built.shape, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
    built.shape
}

/// Every edge of the fused L rounded at 1 is the prism's L rounded at 1:
/// the seams the fuse left are skipped, the real edges rounded.
#[test]
fn rounding_every_edge_of_a_fused_bracket_skips_its_seams() {
    let mut m = Model::new();
    let fused = fused_l(&mut m);
    let prism = prism_l(&mut m);
    assert!(
        explore_unique(&m, &fused, ShapeType::Face).unwrap().len()
            > explore_unique(&m, &prism, ShapeType::Face).unwrap().len(),
        "the fuse leaves seams"
    );
    let (got, want) = (rounded_all(&mut m, &fused), rounded_all(&mut m, &prism));
    let (got, want) = (volume(&m, &got), volume(&m, &want));
    assert!(
        (got - want).abs() < 1e-6 * want,
        "fused {got}, prism {want}"
    );
}

/// A request of seams alone rounds nothing and hands the solid back.
#[test]
fn a_round_on_seams_alone_leaves_the_solid() {
    let mut m = Model::new();
    let fused = fused_l(&mut m);
    let seams: Vec<Shape> = explore_unique(&m, &fused, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            let faces = ogeom_topo::ancestors_of(&m, &fused, e, ShapeType::Face).unwrap();
            let [a, b] = faces.as_slice() else {
                return false;
            };
            let n = |f: &Shape| ogeom_algo::face_normal(&m, f, T).unwrap().1;
            n(a).dot(n(b)) > 1.0 - 1e-12
        })
        .collect();
    assert!(!seams.is_empty());
    let built = BlendRequest::new()
        .round(seams, 1.0)
        .build(&mut m, &fused, T)
        .unwrap();
    assert!(built.shape.is_same(&fused));
}

fn at(x: f64, y: f64, z: f64) -> Frame {
    Frame::new(Point::new(x, y, z), Direction::Z, Direction::X, T).unwrap()
}

/// The edges of `s` whose start, middle and end points satisfy `keep`.
fn edges_where(m: &Model, s: &Shape, keep: impl Fn(&[Point; 3]) -> bool) -> Vec<Shape> {
    use ogeom_geom::Curve3d as _;
    explore_unique(m, s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            let Some((c, (a, b))) = ogeom_algo::placed_edge_curve(m, e, T).unwrap() else {
                return false;
            };
            let p = |t: f64| c.point_at(t, T).unwrap();
            keep(&[p(a), p(0.5 * (a + b)), p(b)])
        })
        .collect()
}

/// A 60 x 40 x 5 plate with four through holes of radius 3, every edge
/// chamfered 0.5, the holes' seam lines among them. The box's chamfer
/// takes `d^2 / 2` per unit of its twelve edges, less, at each corner, the
/// three edges' wedges overlapping pairwise by `d^3 / 3` and all three by
/// `d^3 / 4`, and the corner's facet takes `d^3 / 12` more:
/// `2 (a + b + c) d^2 - 6 d^3 + 8 d^3 / 12`. Each rim takes the
/// triangle of `d^2 / 2` turned about the hole's axis at its centroid,
/// `3 + d / 3` out (Pappus).
#[test]
fn chamfering_every_edge_of_a_plate_with_holes_skips_their_seams() {
    use core::f64::consts::PI;
    let mut m = Model::new();
    let mut plate = ogeom_algo::make_box(&mut m, Frame::WORLD, (60.0, 40.0, 5.0), T)
        .unwrap()
        .shape;
    for (x, y) in [(10.0, 10.0), (50.0, 10.0), (10.0, 30.0), (50.0, 30.0)] {
        let hole = ogeom_algo::make_cylinder(&mut m, at(x, y, -1.0), 3.0, 7.0, T)
            .unwrap()
            .shape;
        plate = ogeom_bool::cut(&mut m, &plate, &hole, T).unwrap().shape;
    }
    let all = explore_unique(&m, &plate, ShapeType::Edge).unwrap();
    let d = 0.5;
    let built = BlendRequest::new()
        .chamfer(all, d)
        .build(&mut m, &plate, T)
        .unwrap_or_else(|e| panic!("{e}"));
    let diagnosis = ogeom_algo::check(&m, &built.shape, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
    let want = 60.0 * 40.0 * 5.0
        - 4.0 * PI * 9.0 * 5.0
        - (2.0 * (60.0 + 40.0 + 5.0) * d * d - 6.0 * d * d * d + 8.0 * d * d * d / 12.0)
        - 8.0 * 2.0 * PI * (3.0 + d / 3.0) * (d * d / 2.0);
    let got = ogeom_algo::volume_properties(
        &m,
        &built.shape,
        ogeom_mesh::Deflection::with_chord(1e-4).unwrap(),
        T,
    )
    .unwrap()
    .mass;
    assert!((got - want).abs() < 1e-6 * want, "{got} by hand {want}");
}

/// `request` on every edge of `solid` and on `cornered` alone build the
/// same solid: the edges left out have no corner.
fn same_as_cornered(m: &mut Model, solid: &Shape, cornered: Vec<Shape>, r: f64) {
    let all = explore_unique(m, solid, ShapeType::Edge).unwrap();
    assert!(cornered.len() < all.len());
    let every = BlendRequest::new()
        .round(all, r)
        .build(m, solid, T)
        .unwrap_or_else(|e| panic!("every edge: {e}"));
    let diagnosis = ogeom_algo::check(m, &every.shape, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
    let only = BlendRequest::new()
        .round(cornered, r)
        .build(m, solid, T)
        .unwrap_or_else(|e| panic!("cornered edges: {e}"));
    let (a, b) = (volume(m, &every.shape), volume(m, &only.shape));
    assert!(
        (a - b).abs() < 1e-9 * b,
        "every edge {a}, cornered edges {b}"
    );
}

/// A plate with a slot (two drills joined by a block, cut through): the
/// slot's flat sides run into its round ends tangentially along four
/// upright lines, and each round end has its seam. Rounding every edge
/// skips those and rounds the rest.
#[test]
fn rounding_every_edge_of_a_slotted_plate_skips_its_tangent_lines() {
    let mut m = Model::new();
    let plate = ogeom_algo::make_box(&mut m, Frame::WORLD, (60.0, 30.0, 6.0), T)
        .unwrap()
        .shape;
    let a = ogeom_algo::make_cylinder(&mut m, at(20.0, 15.0, -1.0), 4.0, 8.0, T)
        .unwrap()
        .shape;
    let b = ogeom_algo::make_cylinder(&mut m, at(40.0, 15.0, -1.0), 4.0, 8.0, T)
        .unwrap()
        .shape;
    let k = ogeom_algo::make_box(&mut m, at(20.0, 11.0, -1.0), (20.0, 8.0, 8.0), T)
        .unwrap()
        .shape;
    let slot = ogeom_bool::fuse_all(&mut m, &[a, b, k], T).unwrap().shape;
    let part = ogeom_bool::cut(&mut m, &plate, &slot, T).unwrap().shape;
    // Every edge but the upright lines inside the slot.
    let cornered = edges_where(&m, &part, |q| {
        let upright = (q[0].x - q[2].x).abs() < 1e-9 && (q[0].y - q[2].y).abs() < 1e-9;
        let in_slot = (12.0..=48.0).contains(&q[0].x) && (8.0..=22.0).contains(&q[0].y);
        !(upright && in_slot)
    });
    same_as_cornered(&mut m, &part, cornered, 0.5);
}

/// A half ball, a ball cut by a block below its equator: its pole is a
/// degenerate edge and its meridian a seam of its own face. Rounding every
/// edge skips both and rounds the rim.
#[test]
fn rounding_every_edge_of_a_half_ball_skips_the_pole_and_the_seam() {
    let mut m = Model::new();
    let ball = ogeom_algo::make_sphere(&mut m, Frame::WORLD, 10.0, T)
        .unwrap()
        .shape;
    let below = ogeom_algo::make_box(&mut m, at(-20.0, -20.0, -20.0), (40.0, 40.0, 20.0), T)
        .unwrap()
        .shape;
    let half = ogeom_bool::cut(&mut m, &ball, &below, T).unwrap().shape;
    let rim = edges_where(&m, &half, |q| q.iter().all(|p| p.z.abs() < 1e-9));
    same_as_cornered(&mut m, &half, rim, 1.0);
}
