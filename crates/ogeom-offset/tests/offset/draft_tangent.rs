//! Draft carried along tangent edges: rounds between drafted walls turn
//! with them.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_core::Tolerances;
use ogeom_geom::SurfaceGeometry;
use ogeom_math::{Direction, Frame, Plane, Point};
use ogeom_offset::{DraftOptions, apply_draft, apply_draft_with};
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

fn volume(model: &Model, shape: &Shape) -> f64 {
    ogeom_algo::volume_properties(model, shape, ogeom_mesh::Deflection::default(), T)
        .unwrap()
        .mass
}

/// A 20 x 20 x 10 box on the origin with its four vertical edges rounded
/// to `r`.
fn rounded_box(r: f64) -> (Model, Shape) {
    let mut model = Model::new();
    let block = ogeom_algo::make_box(&mut model, Frame::WORLD, (20.0, 20.0, 10.0), T)
        .unwrap()
        .shape;
    let verticals: Vec<Shape> = explore_unique(&model, &block, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            let ends: Vec<Point> = explore_unique(&model, e, ShapeType::Vertex)
                .unwrap()
                .iter()
                .map(|v| model.node(v).unwrap().data().as_vertex().unwrap().point)
                .collect();
            (ends[0].x - ends[1].x).abs() < 1e-9 && (ends[0].y - ends[1].y).abs() < 1e-9
        })
        .collect();
    assert_eq!(verticals.len(), 4);
    let rounded = ogeom_fillet::BlendRequest::new()
        .round(verticals, r)
        .build(&mut model, &block, T)
        .unwrap()
        .shape;
    (model, rounded)
}

/// The planar faces of `solid` square to the base (its walls).
fn walls(model: &Model, solid: &Shape) -> Vec<Shape> {
    explore_unique(model, solid, ShapeType::Face)
        .unwrap()
        .into_iter()
        .filter(|f| {
            let d = model.node(f).unwrap().data().as_face().unwrap();
            matches!(
                model.geometry().surface(d.surface),
                Some(SurfaceGeometry::Plane(p)) if p.plane().normal().z().abs() < 1e-9
            )
        })
        .collect()
}

/// The volume of the rounded box drafted inward by `angle` about its base:
/// the section at height z is the rounded square offset in by `z tan(angle)`,
/// sides `20 - 2d` and corner radius `r - d`, so its area is
/// `(20 - 2d)² - (4 - π)(r - d)²`, a quadratic in z that Simpson's rule
/// integrates exactly.
fn drafted_volume(r: f64, angle: f64) -> f64 {
    let t = angle.tan();
    let area = |z: f64| {
        let d = z * t;
        (20.0 - 2.0 * d).powi(2) - (4.0 - core::f64::consts::PI) * (r - d).powi(2)
    };
    10.0 / 6.0 * (area(0.0) + 4.0 * area(5.0) + area(10.0))
}

#[test]
fn one_wall_drafts_its_whole_tangent_chain() {
    let (mut model, solid) = rounded_box(3.0);
    let seed = walls(&model, &solid)[0].clone();
    let angle = 5.0_f64.to_radians();
    let drafted = apply_draft_with(
        &mut model,
        &solid,
        &[seed],
        Plane::through(Point::ORIGIN, Direction::Z),
        Direction::Z,
        angle,
        DraftOptions::default(),
        T,
    )
    .unwrap()
    .shape;
    let exact = drafted_volume(3.0, angle);
    let measured = volume(&model, &drafted);
    assert!(
        (measured - exact).abs() <= exact * 1e-9,
        "walls and rounds all drafted: {measured} against {exact}"
    );
    assert!(ogeom_algo::check(&model, &drafted, T).unwrap().is_valid());
    // Every side face leans: no face but the base and top stays square to
    // the base, and the rounds are cones.
    let faces = explore_unique(&model, &drafted, ShapeType::Face).unwrap();
    assert_eq!(faces.len(), 10);
    let cones = faces
        .iter()
        .filter(|f| {
            let d = model.node(f).unwrap().data().as_face().unwrap();
            matches!(
                model.geometry().surface(d.surface),
                Some(SurfaceGeometry::Cone(_))
            )
        })
        .count();
    assert_eq!(cones, 4, "each round drafts into a cone");
    assert!(
        walls(&model, &drafted).is_empty(),
        "no wall stays square to the base"
    );
}

#[test]
fn walls_drafted_without_their_rounds_are_refused_by_name() {
    let (model, solid) = rounded_box(3.0);
    let picked = walls(&model, &solid);
    assert_eq!(picked.len(), 4);
    let neutral = Plane::through(Point::ORIGIN, Direction::Z);
    let angle = 5.0_f64.to_radians();
    let mut plain = model.clone();
    let refused = apply_draft(&mut plain, &solid, &picked, neutral, Direction::Z, angle, T)
        .unwrap_err()
        .to_string();
    assert!(
        refused.contains("4 face(s) meeting a drafted face tangent are not drafted"),
        "{refused}"
    );
    let mut off = model.clone();
    let refused = apply_draft_with(
        &mut off,
        &solid,
        &picked,
        neutral,
        Direction::Z,
        angle,
        DraftOptions::default().with_tangent_propagation(false),
        T,
    )
    .unwrap_err()
    .to_string();
    assert!(refused.contains("not drafted with it"), "{refused}");
}

#[test]
fn propagation_on_a_plain_box_drafts_only_the_picked_wall() {
    // A sharp box has no tangent edge: the propagated draft of one wall is
    // the draft of that wall, a prism under a sloped side.
    let mut model = Model::new();
    let block = ogeom_algo::make_box(&mut model, Frame::WORLD, (20.0, 20.0, 10.0), T)
        .unwrap()
        .shape;
    let seed = walls(&model, &block)[0].clone();
    let angle = 5.0_f64.to_radians();
    let drafted = apply_draft_with(
        &mut model,
        &block,
        &[seed],
        Plane::through(Point::ORIGIN, Direction::Z),
        Direction::Z,
        angle,
        DraftOptions::default(),
        T,
    )
    .unwrap()
    .shape;
    // The wall leans in by 10 tan(angle) at the top: a wedge of
    // 20 * (10 * 10 tan(angle)) / 2 comes off.
    let exact = 4000.0 - 20.0 * 100.0 * angle.tan() / 2.0;
    let measured = volume(&model, &drafted);
    assert!(
        (measured - exact).abs() <= exact * 1e-9,
        "{measured} against {exact}"
    );
}
