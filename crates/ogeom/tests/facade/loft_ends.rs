//! Lofts that leave their first section, or reach their last, along a
//! chosen direction, measured against closed forms.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom::algo::{check, make_edge, volume_properties};
use ogeom::core::Tolerances;
use ogeom::geom::{CircleCurve, Surface as _, SurfaceGeometry};
use ogeom::math::{Circle, Direction, Frame, Point, Vector};
use ogeom::mesh::Deflection;
use ogeom::offset::{LoftEnd, LoftEnds, make_loft_solid_with_ends, make_loft_surface_with_ends};
use ogeom::topo::{Model, NodeData, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();
const PI: f64 = core::f64::consts::PI;

/// A full circle of `radius` about the `z` axis at height `z`.
fn circle(model: &mut Model, radius: f64, z: f64) -> Shape {
    let frame = Frame::new(Point::new(0.0, 0.0, z), Direction::Z, Direction::X, T).unwrap();
    let circle = Circle::new(frame, radius, T).unwrap();
    make_edge(model, CircleCurve::new(circle).into(), (0.0, 2.0 * PI), T)
        .unwrap()
        .shape
}

/// The volume, integrated over the exact walls: far below 1e-9 of the
/// closed forms these tests hold it to.
fn volume(model: &Model, solid: &Shape) -> f64 {
    volume_properties(
        model,
        solid,
        Deflection {
            chord: 1e-3,
            ..Deflection::default()
        },
        T,
    )
    .unwrap()
    .mass
}

/// The loft's one B-spline wall.
fn wall(model: &Model, shape: &Shape) -> ogeom::geom::BSplineSurface {
    let walls: Vec<_> = explore_unique(model, shape, ShapeType::Face)
        .unwrap()
        .into_iter()
        .filter_map(|f| {
            let NodeData::Face(d) = model.node(&f).unwrap().data() else {
                return None;
            };
            match model.geometry().surface(d.surface) {
                Some(SurfaceGeometry::BSpline(s)) => Some(s.clone()),
                _ => None,
            }
        })
        .collect();
    assert_eq!(walls.len(), 1, "one skinned wall");
    walls.into_iter().next().unwrap()
}

#[test]
fn equal_circles_held_square_at_both_ends_loft_the_cylinder() {
    // Every column of the skin runs straight up through its two section
    // points and leaves and arrives along z, so each rail is a segment of
    // the line through them whatever the magnitude: the wall is the unit
    // cylinder, a magnitude of 2 only respacing it along z.
    let mut model = Model::new();
    let sections = [circle(&mut model, 1.0, 0.0), circle(&mut model, 1.0, 1.0)];
    let ends = LoftEnds::new(LoftEnd::Normal(2.0), LoftEnd::Normal(2.0));
    let solid = make_loft_solid_with_ends(&mut model, &sections, ends, T)
        .unwrap()
        .shape;
    assert!(check(&model, &solid, T).unwrap().is_valid());
    let measured = volume(&model, &solid);
    assert!(
        (measured - PI).abs() <= PI * 1e-9,
        "{measured} against {PI}"
    );
    let skin = wall(&model, &solid);
    let ((u0, u1), (v0, v1)) = skin.domain();
    for i in 0..=8 {
        for j in 0..=8 {
            let u = u0 + (u1 - u0) * f64::from(i) / 8.0;
            let v = v0 + (v1 - v0) * f64::from(j) / 8.0;
            let p = skin.point_at(u, v, T).unwrap();
            assert!(
                (p.x.hypot(p.y) - 1.0).abs() <= 1e-9,
                "a point of the wall off the cylinder: {p:?}"
            );
        }
    }
}

#[test]
fn a_disc_swept_along_a_leaning_start_and_end_keeps_its_volume() {
    // Both ends along one leaning vector: every column gets the same
    // derivatives and the same two end points, so the wall is the circle
    // translated along one cubic, and the solid's slices at each height
    // are the unit disc. Cavalieri: the volume is the disc's area times
    // the height, however far the cubic leans.
    let mut model = Model::new();
    let sections = [circle(&mut model, 1.0, 0.0), circle(&mut model, 1.0, 1.0)];
    let lean = LoftEnd::Direction(Vector::new(0.3, 0.0, 1.0));
    let solid = make_loft_solid_with_ends(&mut model, &sections, LoftEnds::new(lean, lean), T)
        .unwrap()
        .shape;
    assert!(check(&model, &solid, T).unwrap().is_valid());
    let measured = volume(&model, &solid);
    assert!(
        (measured - PI).abs() <= PI * 1e-9,
        "{measured} against {PI}"
    );
    // And it does lean: a quarter of the way up, the wall's points stand off the axis
    // by the cubic's shift, not on the unit circle round it.
    let skin = wall(&model, &solid);
    let ((u0, _), (v0, v1)) = skin.domain();
    let mid = skin.point_at(u0, 0.25f64.mul_add(v1 - v0, v0), T).unwrap();
    assert!((mid.x.hypot(mid.y) - 1.0).abs() > 1e-3, "{mid:?}");
}

#[test]
fn a_start_square_to_its_section_leaves_it_along_the_axis() {
    let mut model = Model::new();
    let sections = [
        circle(&mut model, 1.0, 0.0),
        circle(&mut model, 1.5, 0.5),
        circle(&mut model, 1.0, 1.0),
    ];
    let slope_at_start = |model: &mut Model, ends: LoftEnds| -> Vec<Vector> {
        let sheet = make_loft_surface_with_ends(model, &sections, ends, T)
            .unwrap()
            .shape;
        let skin = wall(model, &sheet);
        let ((u0, u1), (v0, _)) = skin.domain();
        assert!(
            skin.point_at(u0, v0, T).unwrap().z.abs() <= 1e-12,
            "v starts at z = 0"
        );
        (0..8)
            .map(|i| {
                let u = u0 + (u1 - u0) * f64::from(i) / 8.0;
                skin.d1_at(u, v0, T).unwrap().1
            })
            .collect()
    };
    let held = slope_at_start(
        &mut model,
        LoftEnds::new(LoftEnd::Normal(1.0), LoftEnd::Free),
    );
    for d in &held {
        assert!(d.z > 0.0, "the wall leaves upwards: {d:?}");
        assert!(
            d.x.hypot(d.y) <= 1e-9 * d.z,
            "the wall leaves square to its section: {d:?}"
        );
    }
    // Free, the same sections flare out from the start towards the
    // wider middle circle.
    let free = slope_at_start(&mut model, LoftEnds::default());
    assert!(free.iter().all(|d| d.x.hypot(d.y) > 1e-2), "{free:?}");

    // Held or free, the skin runs through the middle circle exactly.
    let sheet = make_loft_surface_with_ends(
        &mut model,
        &sections,
        LoftEnds::new(LoftEnd::Normal(1.0), LoftEnd::Free),
        T,
    )
    .unwrap()
    .shape;
    let skin = wall(&model, &sheet);
    for i in 0..12 {
        let a = 2.0 * PI * f64::from(i) / 12.0;
        let p = Point::new(1.5 * a.cos(), 1.5 * a.sin(), 0.5);
        let foot =
            ogeom::algo::project_on_surface(&SurfaceGeometry::BSpline(skin.clone()), p, 24, T)
                .unwrap();
        assert!(
            foot.distance <= T.confusion(),
            "{p:?} is {} off",
            foot.distance
        );
    }
}

#[test]
fn a_direction_in_the_sections_plane_is_refused_by_name() {
    let mut model = Model::new();
    let sections = [circle(&mut model, 1.0, 0.0), circle(&mut model, 1.0, 1.0)];
    let flat = LoftEnd::Direction(Vector::new(1.0, 0.0, 0.0));
    let refused =
        make_loft_solid_with_ends(&mut model, &sections, LoftEnds::new(flat, LoftEnd::Free), T)
            .unwrap_err()
            .to_string();
    assert!(refused.contains("lies in the section's plane"), "{refused}");
    let refused = make_loft_solid_with_ends(
        &mut model,
        &sections,
        LoftEnds::new(LoftEnd::Normal(0.0), LoftEnd::Free),
        T,
    )
    .unwrap_err()
    .to_string();
    assert!(refused.contains("must be finite and positive"), "{refused}");
}
