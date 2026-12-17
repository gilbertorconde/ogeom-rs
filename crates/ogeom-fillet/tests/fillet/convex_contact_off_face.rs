//! A convex round along one straight edge between planes whose ball would
//! touch a face beside it past where that face reaches is refused by name,
//! not built as a band cut off by the face beyond.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use core::f64::consts::FRAC_PI_4;
use ogeom_core::Tolerances;
use ogeom_fillet::BlendRequest;
use ogeom_geom::{Curve3d as _, SurfaceGeometry, Transformable as _};
use ogeom_math::{Direction, Frame, Plane, Point, Vector};
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// The edge of `s` from `a` to `b`, either way round.
fn edge_between(m: &Model, s: &Shape, a: Point, b: Point) -> Shape {
    explore_unique(m, s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .find(|e| {
            let Some((c, (lo, hi))) = ogeom_algo::placed_edge_curve(m, e, T).unwrap() else {
                return false;
            };
            let (p, q) = (c.point_at(lo, T).unwrap(), c.point_at(hi, T).unwrap());
            (p.distance(a) < 1e-7 && q.distance(b) < 1e-7)
                || (p.distance(b) < 1e-7 && q.distance(a) < 1e-7)
        })
        .expect("the edge")
}

/// A block 30 deep (y) and 20 tall (z), stepped down to a floor 10 over
/// its base from y = 15 on, swept 25 along x. The floor's edge on the end
/// face x = 0 runs from (0, 15, 10) to (0, 30, 10), convex; under it the
/// end face stands 10 tall.
fn stepped(m: &mut Model) -> Shape {
    let points: Vec<Point> = [
        (0.0, 0.0),
        (30.0, 0.0),
        (30.0, 10.0),
        (15.0, 10.0),
        (15.0, 20.0),
        (0.0, 20.0),
    ]
    .iter()
    .map(|&(y, z)| Point::new(0.0, y, z))
    .collect();
    let wire = ogeom_algo::make_polygon(m, &points, true, T).unwrap().shape;
    let plane = ogeom_geom::PlaneSurface::over(
        Plane::through(Point::ORIGIN, Direction::X),
        (-1000.0, 1000.0),
        (-1000.0, 1000.0),
    )
    .unwrap();
    let face = ogeom_algo::make_face(m, plane.into(), &[wire], T)
        .unwrap()
        .shape;
    let swept = ogeom_algo::make_prism(m, &face, Vector::new(25.0, 0.0, 0.0), T)
        .unwrap()
        .shape;
    ogeom_algo::baked_shape(m, &swept, T).unwrap().shape
}

fn floor_side(m: &Model, s: &Shape) -> Shape {
    edge_between(
        m,
        s,
        Point::new(0.0, 15.0, 10.0),
        Point::new(0.0, 30.0, 10.0),
    )
}

/// The volume of `s`. Its faces are planes and cylinders, which the volume
/// integrates in closed form, so the chord asked for does not enter it.
fn volume(m: &Model, s: &Shape) -> f64 {
    let at = |chord| {
        let deflection = ogeom_mesh::Deflection {
            chord,
            ..ogeom_mesh::Deflection::default()
        };
        ogeom_algo::volume_properties(m, s, deflection, T)
            .unwrap()
            .mass
    };
    let (fine, coarse) = (at(1e-6), at(1e-3));
    assert!(
        (fine - coarse).abs() < 1e-9,
        "a volume read from a mesh: {fine} at a fine chord, {coarse} at a coarse one"
    );
    fine
}

/// Up to the end face's height the round builds as the band along the
/// edge: the cylinder of radius `r` about the line a radius in from the
/// end face and under the floor, touching the end face at height
/// `10 - r` over the base, taking `(1 - pi / 4) r^2` off each of the
/// edge's 15 units.
#[test]
fn a_convex_round_within_its_side_face_builds_its_band() {
    for r in [6.0, 10.0] {
        let mut m = Model::new();
        let solid = stepped(&mut m);
        let edge = floor_side(&m, &solid);
        let before = volume(&m, &solid);
        let built = BlendRequest::new()
            .round([edge], r)
            .build(&mut m, &solid, T)
            .unwrap_or_else(|e| panic!("radius {r}: {e}"))
            .shape;
        assert!(ogeom_algo::check(&m, &built, T).unwrap().is_valid());
        let taken = before - volume(&m, &built);
        let want = (1.0 - FRAC_PI_4) * r * r * 15.0;
        assert!(
            (taken - want).abs() < 1e-9,
            "radius {r}: takes {taken}, not {want}"
        );
        let band = explore_unique(&m, &built, ShapeType::Face)
            .unwrap()
            .into_iter()
            .find_map(|f| {
                let data = m.node(&f).unwrap().data().as_face().unwrap();
                let surface = m.geometry().surface(data.surface).unwrap().clone();
                match surface.transformed(&f.transform(m.datums()).unwrap(), T) {
                    Ok(SurfaceGeometry::Cylinder(c)) => Some((f, c.cylinder())),
                    _ => None,
                }
            });
        let (face, cylinder) = band.expect("the band");
        let axis = cylinder.axis();
        assert!((cylinder.radius() - r).abs() < 1e-9);
        assert!(axis.direction.vector().cross(Vector::Y).magnitude() < 1e-9);
        let off = axis.location - Point::new(r, 0.0, 10.0 - r);
        assert!(off.cross(Vector::Y).magnitude() < 1e-9, "axis at {axis:?}");
        let low = ogeom_algo::shape_bounds(&m, &face, T)
            .unwrap()
            .low()
            .unwrap();
        assert!(
            (low.z - (10.0 - r)).abs() < 1e-6 && low.z > -1e-6,
            "radius {r}: the band reaches down to {}",
            low.z
        );
    }
}

/// Past the end face's height the ball would touch the end face under the
/// base, off it all along the edge: the round is refused by name.
#[test]
fn a_convex_round_deeper_than_its_side_face_is_refused_by_name() {
    for r in [10.0 * (1.0 + 1e-3), 12.0] {
        let mut m = Model::new();
        let solid = stepped(&mut m);
        let edge = floor_side(&m, &solid);
        let refused = BlendRequest::new()
            .round([edge], r)
            .build(&mut m, &solid, T)
            .map(|_| ())
            .expect_err("a band off its side face")
            .to_string();
        assert!(
            refused.contains(
                "would touch the plane of a face beside it only along a line past that face, \
                 cut off by what lies beyond"
            ),
            "radius {r}: {refused}"
        );
    }
}

/// A plate 2 thick: its top edge's round past the plate's thickness is
/// refused as before, its ball touching the side under the plate.
#[test]
fn a_plate_edge_past_its_thickness_is_still_refused() {
    let mut m = Model::new();
    let frame = Frame::new(Point::ORIGIN, Direction::Z, Direction::X, T).unwrap();
    let solid = ogeom_algo::make_box(&mut m, frame, (20.0, 20.0, 2.0), T)
        .unwrap()
        .shape;
    let edge = edge_between(
        &m,
        &solid,
        Point::new(0.0, 0.0, 2.0),
        Point::new(20.0, 0.0, 2.0),
    );
    let refused = BlendRequest::new()
        .round([edge], 3.0)
        .build(&mut m, &solid, T)
        .map(|_| ())
        .expect_err("a band off its side face")
        .to_string();
    assert!(refused.contains("does not reach so far"), "{refused}");
}
