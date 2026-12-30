//! A cone face bounded by one rim and closing over its apex, with no seam
//! and no edge at the apex: every ruling runs from the rim to a point no
//! edge or vertex holds. Its bound holds the apex under every placing, a
//! band's bound still holds no more than its rims, and a cap whose apex
//! pierces a box wall is no cavity of the box, however little it pierces.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use std::f64::consts::{PI, TAU};

use ogeom_algo::build::nested_solids;
use ogeom_core::Tolerances;
use ogeom_geom::{CircleCurve, ConeSurface, PlaneSurface, SurfaceGeometry};
use ogeom_math::{Aabb, Axis, Circle, Cone, Direction, Frame, Plane, Point, Transform, Vector};
use ogeom_mesh::Deflection;
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// A pointed cone of base radius `r` on the plane `z = 0` with its apex
/// at `z = h`, its lateral face bounded by the base circle alone.
fn capped_cone(m: &mut Model, r: f64, h: f64) -> Shape {
    let f = Frame::about(Point::ORIGIN, Direction::Z);
    let circle = CircleCurve::new(Circle::new(f, r, T).unwrap());
    let rim = ogeom_algo::make_edge(m, circle.into(), (0.0, TAU), T)
        .unwrap()
        .shape;
    let cone: SurfaceGeometry =
        ConeSurface::new(Cone::new(f, r, -(r / h).atan(), T).unwrap(), (0.0, h))
            .unwrap()
            .into();
    let disk: SurfaceGeometry = PlaneSurface::new(Plane::new(f)).into();
    let lateral = ogeom_algo::make_face_with_pcurves(m, cone, &[vec![rim.clone()]], T)
        .unwrap()
        .shape;
    let base = ogeom_algo::make_face_with_pcurves(m, disk, &[vec![rim]], T)
        .unwrap()
        .shape;
    let shell = ogeom_algo::make_shell(m, &[lateral, base.reversed()])
        .unwrap()
        .shape;
    let solid = ogeom_algo::make_solid(m, &[shell]).unwrap().shape;
    let volume = ogeom_algo::volume_properties(m, &solid, Deflection::default(), T)
        .unwrap()
        .mass;
    // Measured off its mesh: a closed shell facing out, of about the
    // cone's volume.
    let want = PI * r * r * h / 3.0;
    assert!(
        (volume - want).abs() < 5e-2 * want,
        "volume {volume}, want {want}"
    );
    assert!(ogeom_algo::check(m, &solid, T).unwrap().is_valid());
    solid
}

fn shell_of(m: &Model, solid: &Shape) -> Shape {
    explore_unique(m, solid, ShapeType::Shell).unwrap()[0].clone()
}

/// The face of `shape` on a cone.
fn cone_face(m: &Model, shape: &Shape) -> Shape {
    explore_unique(m, shape, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| {
            let id = m.node(f).unwrap().data().as_face().unwrap().surface;
            matches!(m.geometry().surface(id), Some(SurfaceGeometry::Cone(_)))
        })
        .unwrap()
}

/// Unplaced, turned, mirrored, and turned, scaled and mirrored at once.
fn placings() -> Vec<(&'static str, Transform)> {
    let axis = Axis::new(
        Point::new(1.0, 2.0, 3.0),
        Direction::new(Vector::new(1.0, 2.0, -0.5), T).unwrap(),
    );
    let turn = Transform::rotation(axis, 1.1);
    let mirror = Transform::plane_mirror(
        Point::new(0.3, 0.0, 0.0),
        Direction::new(Vector::new(1.0, 0.2, 0.1), T).unwrap(),
    );
    let scale = Transform::scaling(Point::new(0.2, -0.1, 0.4), 1.3, T).unwrap();
    vec![
        ("unplaced", Transform::IDENTITY),
        ("turned", turn),
        ("mirrored", mirror),
        ("turned, scaled and mirrored", turn * scale * mirror),
    ]
}

#[test]
fn a_cone_face_closing_over_its_apex_is_bounded_with_the_apex_under_every_placing() {
    for (name, placing) in placings() {
        let mut m = Model::new();
        let solid = capped_cone(&mut m, 1.0, 3.0);
        let placed = m.placed(&solid, placing);
        let apex = placing.apply(Point::new(0.0, 0.0, 3.0));
        for (what, shape) in [("face", cone_face(&m, &placed)), ("solid", placed.clone())] {
            let bound = ogeom_algo::shape_bounds(&m, &shape, T).unwrap();
            assert!(
                bound.distance_to(apex) == 0.0,
                "{name}: the {what}'s bound {bound:?} leaves out the apex {apex:?}"
            );
        }
    }
}

#[test]
fn a_cone_band_is_bounded_by_its_rims_alone_under_every_placing() {
    for (name, placing) in placings() {
        let mut m = Model::new();
        let frustum = ogeom_algo::make_cone(
            &mut m,
            Frame::about(Point::ORIGIN, Direction::Z),
            2.0,
            1.0,
            1.0,
            T,
        )
        .unwrap()
        .shape;
        let placed = m.placed(&frustum, placing);
        let face = cone_face(&m, &placed);
        let mut rims = Aabb::EMPTY;
        for edge in explore_unique(&m, &face, ShapeType::Edge).unwrap() {
            rims = rims.union(&ogeom_algo::shape_bounds(&m, &edge, T).unwrap());
        }
        let bound = ogeom_algo::shape_bounds(&m, &face, T).unwrap();
        assert!(
            rims.expanded(1e-9).contains_box(&bound),
            "{name}: the band's bound {bound:?} reaches past its rims' {rims:?}"
        );
    }
}

#[test]
fn a_cone_whose_apex_pierces_a_box_wall_is_no_cavity_of_the_box_under_every_placing() {
    for (name, placing) in placings() {
        // Past the wall by a millionth of its size up to a hundredth, and,
        // to show a cap is told a cavity at all, short of it by a sixth.
        for (past, nests) in [(1e-6, false), (1e-4, false), (1e-2, false), (-0.5, true)] {
            let mut m = Model::new();
            let corner =
                Frame::new(Point::new(-3.0, -3.0, -3.0), Direction::Z, Direction::X, T).unwrap();
            let block = ogeom_algo::make_box(&mut m, corner, (6.0, 6.0, 6.0), T)
                .unwrap()
                .shape;
            let wall = shell_of(&m, &block);
            let cap = capped_cone(&mut m, 1.0, 3.0 + past);
            let hollow = shell_of(&m, &cap).reversed();
            let shells = [m.placed(&wall, placing), m.placed(&hollow, placing)];
            let solids = nested_solids(&mut m, &shells, T).unwrap();
            let nested = solids.iter().any(|s| s.shells.len() > 1);
            assert_eq!(
                nested,
                nests,
                "{name}: apex {past} past the wall: {:?}",
                solids.iter().map(|s| s.shells.clone()).collect::<Vec<_>>()
            );
        }
    }
}
