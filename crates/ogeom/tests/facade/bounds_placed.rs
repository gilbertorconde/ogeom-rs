//! A curved face's bound under a placement that turns it: the extremes
//! are read along the world's axes, not the surface's own.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use core::f64::consts::FRAC_PI_4;
use ogeom::core::Tolerances;
use ogeom::math::{Axis, Direction, Frame, Point, Transform};
use ogeom::topo::{Model, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// A ball of radius 5 cut to its cap `x >= 2.5`, 60 degrees about its own
/// x, then turned an eighth of a turn about z. The cap's apex along the
/// world's x is the ball's point 45 degrees off its own x, inside the cap:
/// the bound reaches x = 5. The cap's rim reaches only 5 cos(15 degrees),
/// and its own extreme along its x, turned, 5 cos(45 degrees).
#[test]
fn a_turned_domes_bound_reaches_its_apex_along_the_worlds_axes() {
    let mut model = Model::new();
    let ball = ogeom::algo::make_sphere(&mut model, Frame::WORLD, 5.0, T)
        .unwrap()
        .shape;
    let back = Frame::new(
        Point::new(-10.0, -10.0, -10.0),
        Direction::Z,
        Direction::X,
        T,
    )
    .unwrap();
    let block = ogeom::algo::make_box(&mut model, back, (12.5, 20.0, 20.0), T)
        .unwrap()
        .shape;
    let dome = ogeom::boolean::cut(&mut model, &ball, &block, T)
        .unwrap()
        .shape;
    let turn = Transform::rotation(Axis::new(Point::ORIGIN, Direction::Z), FRAC_PI_4);
    let turned = model.placed(&dome, turn);
    let curved = explore_unique(&model, &turned, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| {
            let data = model.node(f).unwrap().data().as_face().unwrap();
            matches!(
                model.geometry().surface(data.surface),
                Some(ogeom::geom::SurfaceGeometry::Sphere(_))
            )
        })
        .unwrap();
    for shape in [&curved, &turned] {
        let high = ogeom::algo::shape_bounds(&model, shape, T)
            .unwrap()
            .high()
            .unwrap();
        assert!(high.x >= 5.0, "the bound stops at x = {}", high.x);
        assert!(high.x <= 5.0 + 1e-6, "the bound reaches x = {}", high.x);
    }
}
