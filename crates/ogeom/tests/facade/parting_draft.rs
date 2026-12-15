//! Faces drafted away from a parting line on both sides, measured against
//! the double frustums and cones they bound in closed form.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom::algo::{
    check, face_normal, make_box, make_cylinder, make_half_space, make_natural_face,
    volume_properties,
};
use ogeom::core::Tolerances;
use ogeom::geom::PlaneSurface;
use ogeom::math::{Direction, Frame, Plane, Point, Vector};
use ogeom::mesh::Deflection;
use ogeom::offset::apply_parting_draft;
use ogeom::topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

fn neutral_at(z: f64) -> Plane {
    Plane::through(Point::new(0.0, 0.0, z), Direction::Z)
}

/// A valid solid of one shell, of volume `want` integrated exactly.
fn sound(model: &Model, shape: &Shape, want: f64) {
    let diagnosis = check(model, shape, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    assert_eq!(
        explore_unique(model, shape, ShapeType::Shell)
            .unwrap()
            .len(),
        1
    );
    let p = volume_properties(model, shape, Deflection::default(), T).unwrap();
    assert!(p.deflection == 0.0, "measured from a mesh");
    assert!(
        (p.mass - want).abs() < want * 1e-9,
        "{} against {want}",
        p.mass
    );
}

/// The faces of `shape` whose outward normal is square to z.
fn sides(model: &Model, shape: &Shape) -> Vec<Shape> {
    explore_unique(model, shape, ShapeType::Face)
        .unwrap()
        .into_iter()
        .filter(|f| face_normal(model, f, T).unwrap().1.z.abs() < 1e-9)
        .collect()
}

/// A 20 x 20 x 20 box, its four sides drafted 3 degrees away from z = 10
/// both ways: each half is a frustum whose section `h` from the line is
/// `(20 - 2 h tan a)^2`, so each holds `4000 - 4000 t + 4000 t^2 / 3`.
/// Each side maps to two pieces, the upper leaning up and the lower down,
/// and the solid has ten faces.
#[test]
fn a_box_drafted_both_ways_from_its_middle_is_a_double_frustum() {
    let mut model = Model::new();
    let block = make_box(&mut model, Frame::WORLD, (20.0, 20.0, 20.0), T)
        .unwrap()
        .shape;
    let walls = sides(&model, &block);
    assert_eq!(walls.len(), 4);
    let a = 3.0_f64.to_radians();
    let built = apply_parting_draft(
        &mut model,
        &block,
        &walls,
        neutral_at(10.0),
        Direction::Z,
        a,
        T,
    )
    .unwrap();
    let t = a.tan();
    sound(
        &model,
        &built.shape,
        2.0 * (4000.0 - 4000.0 * t + 4000.0 * t * t / 3.0),
    );
    assert_eq!(
        explore_unique(&model, &built.shape, ShapeType::Face)
            .unwrap()
            .len(),
        10
    );
    for wall in &walls {
        let pieces = built.history.modified(wall);
        assert_eq!(pieces.len(), 2, "{pieces:?}");
        let mut leans: Vec<(f64, f64)> = pieces
            .iter()
            .map(|p| {
                let (at, n) = face_normal(&model, p, T).unwrap();
                (at.z, n.z)
            })
            .collect();
        leans.sort_by(|x, y| x.0.total_cmp(&y.0));
        assert!(
            leans[0].0 < 10.0 && (leans[0].1 + a.sin()).abs() < 1e-9,
            "{leans:?}"
        );
        assert!(
            leans[1].0 > 10.0 && (leans[1].1 - a.sin()).abs() < 1e-9,
            "{leans:?}"
        );
    }
}

/// A cylinder of radius 10 from z = 0 to 20, its wall drafted 3 degrees
/// away from z = 10 both ways: two cones, each holding
/// `pi (1000 - 1000 t + 1000 t^2 / 3)`.
#[test]
fn a_cylinder_drafted_both_ways_from_its_middle_is_two_cones() {
    let mut model = Model::new();
    let drum = make_cylinder(&mut model, Frame::WORLD, 10.0, 20.0, T)
        .unwrap()
        .shape;
    let wall = sides(&model, &drum);
    assert_eq!(wall.len(), 1);
    let a = 3.0_f64.to_radians();
    let built = apply_parting_draft(
        &mut model,
        &drum,
        &wall,
        neutral_at(10.0),
        Direction::Z,
        a,
        T,
    )
    .unwrap();
    let t = a.tan();
    let half = core::f64::consts::PI * (1000.0 - 1000.0 * t + 1000.0 * t * t / 3.0);
    sound(&model, &built.shape, 2.0 * half);
    assert_eq!(built.history.modified(&wall[0]).len(), 2);
}

/// Sides wholly above the neutral plane narrow going up, and sides wholly
/// below it narrow going down: either way one frustum of
/// `8000 - 16000 t + 32000 t^2 / 3`. A face lying in the neutral plane is
/// refused by name.
#[test]
fn faces_to_one_side_draft_away_from_the_plane_and_a_face_in_it_is_refused() {
    let a = 3.0_f64.to_radians();
    let t = a.tan();
    let frustum = 8000.0 - 16000.0 * t + 32000.0 * t * t / 3.0;
    for z in [0.0, 20.0] {
        let mut model = Model::new();
        let block = make_box(&mut model, Frame::WORLD, (20.0, 20.0, 20.0), T)
            .unwrap()
            .shape;
        let walls = sides(&model, &block);
        let built = apply_parting_draft(
            &mut model,
            &block,
            &walls,
            neutral_at(z),
            Direction::Z,
            a,
            T,
        )
        .unwrap();
        sound(&model, &built.shape, frustum);
    }

    let mut model = Model::new();
    let block = make_box(&mut model, Frame::WORLD, (20.0, 20.0, 20.0), T)
        .unwrap()
        .shape;
    let bottom: Vec<Shape> = explore_unique(&model, &block, ShapeType::Face)
        .unwrap()
        .into_iter()
        .filter(|f| face_normal(&model, f, T).unwrap().1.z < -0.99)
        .collect();
    let err = apply_parting_draft(
        &mut model,
        &block,
        &bottom,
        neutral_at(0.0),
        Direction::Z,
        a,
        T,
    )
    .unwrap_err()
    .to_string();
    assert!(err.contains("in the neutral plane"), "{err}");
}

/// The box with a boss of radius 3 standing on its top from z = 20 to 25,
/// the sides and the boss's wall drafted 3 degrees away from z = 10. The
/// boss lies wholly above the line and turns about where its wall, run
/// on, crosses it: a cone of radius `3 - h t` at `h` from the line, holding
/// `pi (45 - 375 t + 2375 t^2 / 3)` between 10 and 15 above it.
#[test]
fn a_face_wholly_to_one_side_drafts_beside_faces_split_by_the_line() {
    let mut model = Model::new();
    let block = make_box(&mut model, Frame::WORLD, (20.0, 20.0, 20.0), T)
        .unwrap()
        .shape;
    let at = Frame::new(Point::new(10.0, 10.0, 20.0), Direction::Z, Direction::X, T).unwrap();
    let boss = make_cylinder(&mut model, at, 3.0, 5.0, T).unwrap().shape;
    let part = ogeom::boolean::fuse(&mut model, &block, &boss, T)
        .unwrap()
        .shape;
    let walls = sides(&model, &part);
    assert_eq!(walls.len(), 5);
    let a = 3.0_f64.to_radians();
    let built = apply_parting_draft(
        &mut model,
        &part,
        &walls,
        neutral_at(10.0),
        Direction::Z,
        a,
        T,
    )
    .unwrap();
    let t = a.tan();
    let frustums = 2.0 * (4000.0 - 4000.0 * t + 4000.0 * t * t / 3.0);
    let cone = core::f64::consts::PI * (45.0 - 375.0 * t + 2375.0 * t * t / 3.0);
    sound(&model, &built.shape, frustums + cone);
}

/// A drum of radius 10 cut below by the plane z = 5 + 0.5 (x cos p + y sin p),
/// p = 22.5 degrees: its foot ellipse runs at z = 5 + 5 cos(t - p), down
/// to 0 at t = 202.5 degrees and 0.38 at 180 and 225, so samples at
/// even steps round it miss the dip. The neutral plane at z = 0.05
/// crosses the wall only there, and the wall still comes back in two: a
/// long piece leaning up and a sliver leaning down.
#[test]
fn a_wall_crossed_only_where_its_edge_dips_between_samples_is_split() {
    let mut model = Model::new();
    let frame = Frame::new(Point::new(0.0, 0.0, -5.0), Direction::Z, Direction::X, T).unwrap();
    let drum = make_cylinder(&mut model, frame, 10.0, 25.0, T)
        .unwrap()
        .shape;
    let phi = 22.5_f64.to_radians();
    let tilt = Direction::new(Vector::new(-0.5 * phi.cos(), -0.5 * phi.sin(), 1.0), T).unwrap();
    let ground = make_natural_face(
        &mut model,
        PlaneSurface::new(Plane::through(Point::new(0.0, 0.0, 5.0), tilt)).into(),
    )
    .unwrap()
    .shape;
    let above = make_half_space(&mut model, &ground, Point::new(0.0, 0.0, 15.0), T)
        .unwrap()
        .shape;
    let cut = ogeom::boolean::common(&mut model, &drum, &above, T)
        .unwrap()
        .shape;
    let wall = sides(&model, &cut);
    assert_eq!(wall.len(), 1);
    let built = apply_parting_draft(
        &mut model,
        &cut,
        &wall,
        neutral_at(0.05),
        Direction::Z,
        3.0_f64.to_radians(),
        T,
    )
    .unwrap();
    let diagnosis = check(&model, &built.shape, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    let pieces = built.history.modified(&wall[0]);
    assert_eq!(pieces.len(), 2);
    let mut leans: Vec<f64> = pieces
        .iter()
        .map(|p| face_normal(&model, p, T).unwrap().1.z)
        .collect();
    leans.sort_by(f64::total_cmp);
    assert!(leans[0] < 0.0 && leans[1] > 0.0, "{leans:?}");
}
