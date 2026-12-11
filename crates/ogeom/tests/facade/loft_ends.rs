//! Lofts that leave their first section, or reach their last, along a
//! chosen direction, measured against closed forms.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom::algo::{
    check, make_box, make_cone, make_cylinder, make_edge, make_polygon, volume_properties,
};
use ogeom::core::Tolerances;
use ogeom::geom::{CircleCurve, EllipseCurve, Surface as _, SurfaceGeometry};
use ogeom::math::{Circle, Direction, Ellipse, Frame, Point, Vector};
use ogeom::mesh::Deflection;
use ogeom::offset::{
    LoftContact, LoftEnd, LoftEnds, make_loft_solid_with_contacts, make_loft_solid_with_ends,
    make_loft_surface, make_loft_surface_with_contacts, make_loft_surface_with_ends,
};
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

/// The faces of `shape` with their surfaces.
fn faces(model: &Model, shape: &Shape) -> Vec<(Shape, SurfaceGeometry)> {
    explore_unique(model, shape, ShapeType::Face)
        .unwrap()
        .into_iter()
        .map(|f| {
            let NodeData::Face(d) = model.node(&f).unwrap().data() else {
                unreachable!("a face");
            };
            let surface = model.geometry().surface(d.surface).unwrap().clone();
            (f, surface)
        })
        .collect()
}

/// The face of `shape` whose surface `pick` accepts; exactly one.
fn face_where(model: &Model, shape: &Shape, pick: impl Fn(&SurfaceGeometry) -> bool) -> Shape {
    let found: Vec<Shape> = faces(model, shape)
        .into_iter()
        .filter(|(_, s)| pick(s))
        .map(|(f, _)| f)
        .collect();
    assert_eq!(found.len(), 1, "one face picked");
    found.into_iter().next().unwrap()
}

/// The disc closing a unit cylinder standing on the plane `z = 0`, and the
/// cylinder: the disc's rim is the unit circle there.
fn disc(model: &mut Model) -> Shape {
    let cylinder = make_cylinder(model, Frame::WORLD, 1.0, 1.0, T)
        .unwrap()
        .shape;
    face_where(model, &cylinder, |s| {
        matches!(s, SurfaceGeometry::Plane(_)) && s.point_at(0.0, 0.0, T).unwrap().z.abs() < 1e-12
    })
}

/// The skin's derivative across its sections at `count` points round its
/// first (`at_end` false) or last section, with the point it is read at.
fn slopes(skin: &ogeom::geom::BSplineSurface, at_end: bool, count: u32) -> Vec<(Point, Vector)> {
    let ((u0, u1), (v0, v1)) = skin.domain();
    let v = if at_end { v1 } else { v0 };
    (0..count)
        .map(|i| {
            let u = u0 + (u1 - u0) * f64::from(i) / f64::from(count);
            (
                skin.point_at(u, v, T).unwrap(),
                skin.d1_at(u, v, T).unwrap().1,
            )
        })
        .collect()
}

fn tangent(face: &Shape, magnitude: f64) -> LoftContact {
    LoftContact::Tangent {
        face: face.clone(),
        magnitude,
    }
}

#[test]
fn a_skin_tangent_to_a_disc_flares_off_its_rim_radially() {
    // The disc continued past its rim runs on outwards in its own plane:
    // the skin leaves the unit circle along the outward radius at every
    // point, level, so its normal there is the disc's, the z axis.
    let mut model = Model::new();
    let disc = disc(&mut model);
    let sections = [circle(&mut model, 1.0, 0.0), circle(&mut model, 0.5, -1.0)];
    let free = LoftContact::End(LoftEnd::Free);
    let mut sizes = Vec::new();
    for magnitude in [0.5, 1.0] {
        let sheet = make_loft_surface_with_contacts(
            &mut model,
            &sections,
            &tangent(&disc, magnitude),
            &free,
            T,
        )
        .unwrap()
        .shape;
        let skin = wall(&model, &sheet);
        let read = slopes(&skin, false, 16);
        let size = read[0].1.magnitude();
        for (p, d) in &read {
            assert!(
                (p.x.hypot(p.y) - 1.0).abs() <= 1e-12 && p.z.abs() <= 1e-12,
                "{p:?}"
            );
            let radial = Vector::new(p.x, p.y, 0.0);
            assert!(
                (*d - radial * size).magnitude() <= 1e-9 * size,
                "the skin leaves {p:?} along {d:?}, not outwards along the radius"
            );
        }
        sizes.push(size);
    }
    // The magnitude scales the slope and nothing else.
    assert!(
        (sizes[1] - 2.0 * sizes[0]).abs() <= 1e-9 * sizes[1],
        "{sizes:?}"
    );
}

#[test]
fn a_skin_continuing_a_cone_leaves_along_its_rulings_and_closes_a_solid() {
    // A frustum from radius 2 at z = 0 to radius 1 at z = 2: its rulings
    // run inwards one for every two up, so past its top circle the cone
    // continues along (-1, 0, 2) / sqrt(5) in each radial plane, and the
    // skin's normal along that circle is the cone's.
    let mut model = Model::new();
    let frustum = make_cone(&mut model, Frame::WORLD, 2.0, 1.0, 2.0, T)
        .unwrap()
        .shape;
    let wall_of_cone = face_where(&model, &frustum, |s| matches!(s, SurfaceGeometry::Cone(_)));
    let sections = [circle(&mut model, 1.0, 2.0), circle(&mut model, 0.8, 3.0)];
    let free = LoftContact::End(LoftEnd::Free);
    let start = tangent(&wall_of_cone, 1.0);
    let solid = make_loft_solid_with_contacts(&mut model, &sections, &start, &free, T)
        .unwrap()
        .shape;
    assert!(check(&model, &solid, T).unwrap().is_valid());
    let skin = wall(&model, &solid);
    let root5 = 5.0f64.sqrt();
    for (p, d) in slopes(&skin, false, 16) {
        // On the unit circle, (x, y) is the outward radius itself.
        let ruling = Vector::new(-p.x / root5, -p.y / root5, 2.0 / root5);
        let size = d.magnitude();
        assert!(
            (d - ruling * size).magnitude() <= 1e-9 * size,
            "the skin leaves {p:?} along {d:?}, not along the cone's ruling {ruling:?}"
        );
    }
}

#[test]
fn a_skin_ending_tangent_to_a_disc_runs_into_it_square_to_its_rim() {
    // Arriving at the disc's rim and running on into the disc: the slope
    // at the last section points inwards along the radius.
    let mut model = Model::new();
    let disc = disc(&mut model);
    let sections = [circle(&mut model, 0.5, -1.0), circle(&mut model, 1.0, 0.0)];
    let free = LoftContact::End(LoftEnd::Free);
    let sheet =
        make_loft_surface_with_contacts(&mut model, &sections, &free, &tangent(&disc, 1.0), T)
            .unwrap()
            .shape;
    let skin = wall(&model, &sheet);
    for (p, d) in slopes(&skin, true, 16) {
        let size = d.magnitude();
        let inwards = Vector::new(-p.x, -p.y, 0.0);
        assert!(
            (d - inwards * size).magnitude() <= 1e-9 * size,
            "the skin arrives at {p:?} along {d:?}, not inwards along the radius"
        );
    }
}

#[test]
fn a_skin_continuing_a_lofted_wall_of_ellipses_keeps_its_tangent_plane() {
    // A wall lofted free through ellipses of changing shape is no surface
    // of revolution: the direction square to its top ellipse in its
    // tangent plane is no affine image of the ellipse. The second loft,
    // tangent to that wall, holds the wall's tangent plane all round its
    // top: the two skins' normals agree there to a microradian.
    let mut model = Model::new();
    let lower = [
        ellipse(&mut model, 1.0, 0.6, 0.0),
        ellipse(&mut model, 1.4, 1.0, 1.0),
        ellipse(&mut model, 1.2, 0.5, 2.0),
    ];
    let below = make_loft_surface(&mut model, &lower, false, &[], false, T)
        .unwrap()
        .shape;
    let face = face_where(&model, &below, |s| matches!(s, SurfaceGeometry::BSpline(_)));
    let base = wall(&model, &below);
    let upper = [
        ellipse(&mut model, 1.2, 0.5, 2.0),
        circle(&mut model, 0.4, 3.0),
    ];
    let free = LoftContact::End(LoftEnd::Free);
    let sheet = make_loft_surface_with_contacts(&mut model, &upper, &tangent(&face, 1.0), &free, T)
        .unwrap()
        .shape;
    let skin = wall(&model, &sheet);
    let ((u0, u1), (v0, _)) = skin.domain();
    let base_surface = SurfaceGeometry::BSpline(base);
    for i in 0..64 {
        let u = u0 + (u1 - u0) * f64::from(i) / 64.0;
        let p = skin.point_at(u, v0, T).unwrap();
        let ours = skin.normal_at(u, v0, T).unwrap().vector();
        let foot = ogeom::algo::project_on_surface(&base_surface, p, 24, T).unwrap();
        assert!(
            foot.distance <= T.confusion(),
            "{p:?} is {} off the wall",
            foot.distance
        );
        let (bu, bv) = foot.parameters;
        let theirs = base_surface.normal_at(bu, bv, T).unwrap().vector();
        let off = ours.cross(theirs).magnitude();
        assert!(off <= 1e-6, "at {p:?} the skins' normals part by {off} rad");
    }
}

#[test]
fn a_tangent_end_off_its_face_or_inside_it_is_refused_by_name() {
    let mut model = Model::new();
    let disc = disc(&mut model);
    let free = LoftContact::End(LoftEnd::Free);
    // A circle above the disc does not lie on it.
    let above = [circle(&mut model, 1.0, 0.5), circle(&mut model, 0.5, 1.5)];
    let refused =
        make_loft_surface_with_contacts(&mut model, &above, &tangent(&disc, 1.0), &free, T)
            .unwrap_err()
            .to_string();
    assert!(refused.contains("strays"), "{refused}");
    // A circle inside the disc lies on it but is no edge of it: the disc
    // stands on both its sides.
    let inside = [circle(&mut model, 0.5, 0.0), circle(&mut model, 0.5, -1.0)];
    let refused =
        make_loft_surface_with_contacts(&mut model, &inside, &tangent(&disc, 1.0), &free, T)
            .unwrap_err()
            .to_string();
    assert!(refused.contains("does not border"), "{refused}");
    // A zero magnitude, as for the other conditions.
    let rim = [circle(&mut model, 1.0, 0.0), circle(&mut model, 0.5, -1.0)];
    let refused = make_loft_surface_with_contacts(&mut model, &rim, &tangent(&disc, 0.0), &free, T)
        .unwrap_err()
        .to_string();
    assert!(refused.contains("must be finite and positive"), "{refused}");
}

/// An ellipse with radii `a` along `x` and `b` along `y` at height `z`.
fn ellipse(model: &mut Model, a: f64, b: f64, z: f64) -> Shape {
    let frame = Frame::new(Point::new(0.0, 0.0, z), Direction::Z, Direction::X, T).unwrap();
    let ellipse = Ellipse::new(frame, a, b, T).unwrap();
    make_edge(model, EllipseCurve::new(ellipse).into(), (0.0, 2.0 * PI), T)
        .unwrap()
        .shape
}

/// A square at height `z`, its corners at `lo` and `hi` along `x` and `y`.
fn square(model: &mut Model, lo: f64, hi: f64, z: f64) -> Shape {
    let corners = [
        Point::new(lo, lo, z),
        Point::new(hi, lo, z),
        Point::new(hi, hi, z),
        Point::new(lo, hi, z),
    ];
    make_polygon(model, &corners, true, T).unwrap().shape
}

#[test]
fn a_skin_tangent_to_a_boxs_top_along_its_square_rim_meets_at_the_corners() {
    // The box's top, z = 1 over [0, 2]^2, and a loft from its rim up to
    // the square over [0.5, 1.5]^2 at z = 2, leaving the top tangent to
    // it. Each wall's own slope at a corner would be square to that wall,
    // and the walls would part along the edge between them; both take the
    // diagonal there instead. With two sections and one condition each
    // corner's column is the quadratic from the rim corner, leaving it
    // level along the outward diagonal at the loft's length, sqrt(1.5),
    // to the upper corner: its height is 1 + v^2 and its distance from
    // the axis along x and y is a(v) = (1 - v)^2 + 2 v (1 - v)
    // (1 + sqrt(1.5) / (2 sqrt 2)) + 0.5 v^2. Every wall is straight
    // between its corners at one v, so the solid's slice at the height of
    // v is the square of half-width a(v), and its volume is the integral
    // of 4 a(v)^2 times 2 v over v.
    let mut model = Model::new();
    let block = make_box(&mut model, Frame::WORLD, (2.0, 2.0, 1.0), T)
        .unwrap()
        .shape;
    let top = face_where(&model, &block, |s| {
        matches!(s, SurfaceGeometry::Plane(_))
            && (s.point_at(0.0, 0.0, T).unwrap().z - 1.0).abs() < 1e-12
    });
    let sections = [
        square(&mut model, 0.0, 2.0, 1.0),
        square(&mut model, 0.5, 1.5, 2.0),
    ];
    let free = LoftContact::End(LoftEnd::Free);
    let solid = make_loft_solid_with_contacts(&mut model, &sections, &tangent(&top, 1.0), &free, T)
        .unwrap()
        .shape;
    let diagnosis = check(&model, &solid, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
    let reach = 1.5f64.sqrt() / (2.0 * 2.0f64.sqrt());
    let a = |v: f64| (1.0 - v).powi(2) + 2.0 * v * (1.0 - v) * (1.0 + reach) + 0.5 * v * v;
    // Five-point Gauss-Legendre on [0, 1]: exact for the quintic.
    let nodes = [
        (0.0, 128.0 / 225.0),
        (-0.538_469_310_105_683, 0.478_628_670_499_366_5),
        (0.538_469_310_105_683, 0.478_628_670_499_366_5),
        (-0.906_179_845_938_664, 0.236_926_885_056_189_1),
        (0.906_179_845_938_664, 0.236_926_885_056_189_1),
    ];
    let exact: f64 = nodes
        .iter()
        .map(|(x, w)| {
            let v = 0.5 * (x + 1.0);
            0.5 * w * 4.0 * a(v).powi(2) * 2.0 * v
        })
        .sum();
    let measured = volume(&model, &solid);
    assert!(
        (measured - exact).abs() <= exact * 1e-9,
        "{measured} against {exact}"
    );
}
