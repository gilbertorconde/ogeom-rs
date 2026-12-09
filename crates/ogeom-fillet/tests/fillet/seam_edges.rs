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
