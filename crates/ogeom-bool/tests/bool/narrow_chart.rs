//! A face whose chart shrinks one direction a hundredfold.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_core::Tolerances;
use ogeom_geom::{Curve2d as _, Curve3d as _, PlanarCurve, Surface as _};
use ogeom_math::{Direction, Frame, KnotVector, Point, Point2};
use ogeom_topo::{EdgeRepr, Filter, Model, Shape, ShapeType, explore};

const T: Tolerances = Tolerances::millimetres();

/// The face of `solid` whose surface passes through `at`, and its
/// surface's id.
fn face_through(model: &Model, solid: &Shape, at: Point) -> (Shape, ogeom_topo::SurfaceId) {
    explore(model, solid, Filter::OfType(ShapeType::Face))
        .unwrap()
        .into_iter()
        .find_map(|f| {
            let id = model.node(&f)?.data().as_face()?.surface;
            let surface = model.geometry().surface(id)?;
            let near = ogeom_algo::project_on_surface(surface, at, 16, T).ok()?;
            // The face the point lies on, to the rounding of its
            // construction, far below the cylinder's 1e-2 radius.
            (near.distance <= 1e-9).then_some((f, id))
        })
        .expect("a face through the point")
}

#[test]
fn two_ends_at_one_vertex_a_narrow_chart_holds_apart_are_welded() {
    // A pin of radius 0.01: its wall's chart runs a radian of angle to a
    // hundredth of a unit in space. Its top circle's pcurve on the wall
    // stops 3e-6 short of the seam in the chart, 3e-8 in space: within
    // the vertex, as a file's pcurves stop either side of a vertex within
    // its radius, yet past the chart's weld. Welded only in the chart, the
    // circle would hang off the seam and every boolean on the wall would
    // be refused.
    let mut model = Model::new();
    let pin = ogeom_algo::make_cylinder(&mut model, Frame::WORLD, 0.01, 1.0, T)
        .unwrap()
        .shape;
    let (wall, wall_id) = face_through(&model, &pin, Point::new(0.01, 0.0, 0.5));
    let corner = Point::new(0.01, 0.0, 1.0);
    let surface = model.geometry().surface(wall_id).unwrap().clone();
    // The wall's edge round its top.
    let across = explore(&model, &wall, Filter::OfType(ShapeType::Edge))
        .unwrap()
        .into_iter()
        .find(|e| {
            let (c, (a, b)) = ogeom_algo::placed_edge_curve(&model, e, T)
                .unwrap()
                .unwrap();
            let mid = c.point_at(0.5 * (a + b), T).unwrap();
            // The edge through this point, to rounding (see above).
            mid.distance(Point::new(-0.01, 0.0, 1.0)) <= 1e-9
        })
        .expect("the circle round the top");
    let data = model.node(&across).unwrap().data().as_edge().unwrap();
    let Some(EdgeRepr::PCurve { curve, range, .. }) =
        data.pcurve_for(wall_id, across.location()).cloned()
    else {
        panic!("the edge has a pcurve on the top");
    };
    let old = model.geometry().pcurve(curve).unwrap().clone();
    let (p, q) = (
        old.point_at(range.0, T).unwrap(),
        old.point_at(range.1, T).unwrap(),
    );
    // The pcurve end at the corner, to the rounding of its construction.
    let at_corner = |c: Point2| surface.point_at(c.x, c.y, T).unwrap().distance(corner) <= 1e-9;
    let short = |from: Point2, to: Point2| {
        let d = from.distance(to);
        Point2::new(
            to.x + (from.x - to.x) * 3e-6 / d,
            to.y + (from.y - to.y) * 3e-6 / d,
        )
    };
    let (p, q) = if at_corner(q) {
        (p, short(p, q))
    } else {
        assert!(at_corner(p));
        (short(q, p), q)
    };
    let knots = KnotVector::clamped_uniform(1, 2)
        .unwrap()
        .reparameterized(range.0, range.1)
        .unwrap();
    let line = ogeom_geom::BSpline2d::new(knots, vec![p, q], T).unwrap();
    *model.geometry_mut().pcurve_mut(curve).unwrap() = PlanarCurve::BSpline(line);

    // A plate through the pin's middle, clear of its top.
    let plate = ogeom_algo::make_box(
        &mut model,
        Frame::new(Point::new(-1.0, -1.0, 0.3), Direction::Z, Direction::X, T).unwrap(),
        (2.0, 2.0, 0.2),
        T,
    )
    .unwrap()
    .shape;
    let joined = ogeom_bool::fuse(&mut model, &pin, &plate, T).unwrap();
    let solids = explore(&model, &joined.shape, Filter::OfType(ShapeType::Solid)).unwrap();
    assert_eq!(solids.len(), 1, "one solid");
    let found = ogeom_algo::check(&model, &joined.shape, T).unwrap();
    assert!(found.is_valid(), "{:?}", found.problems);
}
