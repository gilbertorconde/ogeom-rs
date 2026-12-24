//! A sheet edge drawn on a drum of radius 20, the segment from (-6, -3) to
//! (6, 3) of a sheet laid by parallels at (0, -20, 20): the curve
//! `(20 sin a, -20 cos a, 20 + 10 a)` for `a` in [-0.3, 0.3], a surface
//! curve. Swept by (0, -8, 0) it bounds a face whose surface has that
//! curve as its profile. A ball of radius 1.5 about (0, -23.553, 20), on
//! the face, cuts a hole in it.
#![allow(clippy::unwrap_used, reason = "test code")]

use ogeom::algo::{
    Containment, SheetMethod, SheetPlacement, SurfaceSheet, classify_on_face, make_cylinder,
    make_prism, make_revolution, make_sphere, tight_bounds,
};
use ogeom::core::Tolerances;
use ogeom::geom::{Curve, Line2d, PlanarCurve, SurfaceGeometry};
use ogeom::math::{Axis, Direction, Frame, Point, Point2, Vector};
use ogeom::mesh::Deflection;
use ogeom::topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// The sheet edge, in a model holding the drum it is drawn on.
fn sheet_edge() -> (Model, Shape) {
    let mut model = Model::new();
    let drum = make_cylinder(&mut model, Frame::WORLD, 20.0, 40.0, T)
        .unwrap()
        .shape;
    let wall = explore_unique(&model, &drum, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| {
            let surface = model.node(f).unwrap().data().as_face().unwrap().surface;
            matches!(
                model.geometry().surface(surface),
                Some(SurfaceGeometry::Cylinder(_))
            )
        })
        .unwrap();
    let sheet = SurfaceSheet::new(
        &model,
        &wall,
        &SheetPlacement {
            at: Point::new(0.0, -20.0, 20.0),
            x_direction: Direction::X,
            method: SheetMethod::Parallels,
        },
        30.0,
        T,
    )
    .unwrap();
    let (a, b) = (Point2::new(-6.0, -3.0), Point2::new(6.0, 3.0));
    let side = PlanarCurve::Line(Line2d::segment(a, b, T).unwrap());
    let edges = sheet
        .chart_edges(&mut model, &side, (0.0, a.distance(b)), 1e-4)
        .unwrap();
    let edge = edges[0].clone();
    (model, edge)
}

/// The feet on the swept surface of the ball's centre and of the points
/// 1.6 and 2.8 above it are about `a` = 0, 0.032 and 0.056, minimising
/// `(20 sin a)^2 + (10 a - h)^2`: 0, 0.72 and 1.25 from the centre, all
/// inside the ball, so in the hole.
#[test]
fn a_hole_in_a_face_swept_from_a_surface_curve_is_out_of_it() {
    let (mut model, edge) = sheet_edge();
    let strip = make_prism(&mut model, &edge, Vector::new(0.0, -8.0, 0.0), T)
        .unwrap()
        .shape;
    let centre = Point::new(0.0, -23.553, 20.0);
    let ball = make_sphere(
        &mut model,
        Frame::new(centre, Direction::Z, Direction::X, T).unwrap(),
        1.5,
        T,
    )
    .unwrap()
    .shape;
    let holed = ogeom::boolean::cut(&mut model, &strip, &ball, T)
        .unwrap()
        .shape;
    let faces = explore_unique(&model, &holed, ShapeType::Face).unwrap();
    assert_eq!(faces.len(), 1);
    let face = &faces[0];
    let surface = model.node(face).unwrap().data().as_face().unwrap().surface;
    let surface = model.geometry().surface(surface).unwrap().clone();
    let SurfaceGeometry::Extrusion(swept) = &surface else {
        panic!("the strip is not an extrusion: {surface:?}");
    };
    assert!(matches!(swept.curve(), Curve::OnSurface(_)));
    for h in [0.0, 1.6, 2.8] {
        let foot =
            ogeom::geom::project_on_surface(&surface, centre + Vector::new(0.0, 0.0, h), 16, T)
                .unwrap()
                .point;
        assert!(foot.distance(centre) < 1.4, "foot {foot:?}");
        let read = classify_on_face(&model, face, foot, Deflection::default(), T).unwrap();
        assert_eq!(read, Containment::Out, "{h} above the centre");
    }
}

/// The strip swept by (0, -8, 0) reaches down to y = -20 cos 0 - 8 = -28,
/// and the curve revolved by a radian about the line along x through
/// (0, -40, 0) reaches down to `(40 - 20 cos 0.3) cos 1 - 23 sin 1 - 40` at
/// its far end: `y' = r cos t - z sin t` falls with `t` while `r` and `z`
/// are positive, and with `a` at `t` = 1 while `20 sin a cos 1 < 10 sin 1`.
#[test]
fn the_tight_boxes_of_sweeps_of_a_surface_curve_reach_their_closed_forms() {
    let (mut model, edge) = sheet_edge();
    let strip = make_prism(&mut model, &edge, Vector::new(0.0, -8.0, 0.0), T)
        .unwrap()
        .shape;
    let low = tight_bounds(&model, &strip, T).unwrap().low().unwrap();
    assert!(
        (low.y + 28.0).abs() < 1e-9,
        "the strip reaches down to {}",
        low.y
    );
    let turned = make_revolution(
        &mut model,
        &edge,
        Axis {
            location: Point::new(0.0, -40.0, 0.0),
            direction: Direction::X,
        },
        1.0,
        T,
    )
    .unwrap()
    .shape;
    let low = tight_bounds(&model, &turned, T).unwrap().low().unwrap();
    let want = (40.0 - 20.0 * 0.3f64.cos()).mul_add(1.0f64.cos(), -23.0 * 1.0f64.sin()) - 40.0;
    assert!(
        (low.y - want).abs() <= T.confusion(),
        "the sweep reaches down to {}, {} past {want}",
        low.y,
        want - low.y
    );
}
