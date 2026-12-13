//! Lofts that leave their first section, or reach their last, along a
//! chosen direction, measured against closed forms.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom::algo::{
    check, make_box, make_cone, make_cylinder, make_edge, make_face, make_polygon, make_prism,
    make_wire_welded, volume_properties,
};
use ogeom::core::Tolerances;
use ogeom::geom::{
    BSplineCurve, CircleCurve, Curve, EllipseCurve, PlaneSurface, Surface as _, SurfaceGeometry,
};
use ogeom::math::{Circle, Direction, Ellipse, Frame, KnotVector, Plane, Point, Vector};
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
        // And on the right side: the skin carries on where the wall was
        // heading, up past its top, not folding back down over it. The
        // normals agreeing up to sign cannot tell those apart; the slopes
        // across can.
        let slope = skin.d1_at(u, v0, T).unwrap().1;
        let heading = base_surface.d1_at(bu, bv, T).unwrap().1;
        assert!(
            slope.z > 0.0 && slope.dot(heading) > 0.0,
            "at {p:?} the skin leaves along {slope:?}, back over the wall heading {heading:?}"
        );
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
    // corner's mitre there instead, (1, 1) slopes along the outward
    // diagonal, and each wall's slope runs linearly between its corners'.
    // The construction's own closed form: with two sections and one
    // condition each column is the quadratic from the rim, leaving it
    // level at the loft's length, sqrt(1.5), to the upper square: its
    // height is 1 + v^2 and the slice at that height the square offset by
    // v (1 - v) sqrt(1.5), of half-width a(v) = (1 - v)^2 +
    // 2 v (1 - v) (1 + sqrt(1.5) / 2) + 0.5 v^2, the volume the integral of
    // 4 a(v)^2 times 2 v over v.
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
    // Read off the walls themselves, whatever their construction: along
    // the whole rim each wall is tangent to the top, its normal vertical;
    // and at the rim's corners each wall leaves level along the outward
    // diagonal, the one slope both walls there share.
    let walls: Vec<_> = faces(&model, &solid)
        .into_iter()
        .filter_map(|(_, s)| match s {
            SurfaceGeometry::BSpline(b) => Some(b),
            _ => None,
        })
        .collect();
    assert_eq!(walls.len(), 4, "four walls");
    let mut corners = 0;
    for skin in &walls {
        let ((u0, u1), (v0, v1)) = skin.domain();
        let v = if skin.point_at(u0, v0, T).unwrap().z < 1.5 {
            v0
        } else {
            v1
        };
        for i in 0..=32 {
            let u = u0 + (u1 - u0) * f64::from(i) / 32.0;
            let n = skin.normal_at(u, v, T).unwrap().vector();
            let lean = n.x.hypot(n.y);
            assert!(lean <= 1e-6, "the wall leans {lean} off the top at u = {u}");
        }
        for u in [u0, u1] {
            let p = skin.point_at(u, v, T).unwrap();
            let d = skin.d1_at(u, v, T).unwrap().1;
            let d = if v == v0 { d } else { -d };
            let out = Vector::new((p.x - 1.0).signum(), (p.y - 1.0).signum(), 0.0) / 2.0f64.sqrt();
            let size = d.magnitude();
            assert!(
                (d / size - out).magnitude() <= 1e-9,
                "at the corner {p:?} the wall leaves along {d:?}, not the diagonal"
            );
            corners += 1;
        }
    }
    assert_eq!(corners, 8);
    walls_meet_at_their_corners(&walls);
    let reach = 1.5f64.sqrt() / 2.0;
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

/// Every wall's end column, read at the same `v` steps, lies on another
/// wall's end column: the walls meet along the curves rising from the
/// rim's corners, read off the walls themselves.
fn walls_meet_at_their_corners(walls: &[ogeom::geom::BSplineSurface]) {
    let ends: Vec<(usize, Vec<Point>)> = walls
        .iter()
        .enumerate()
        .flat_map(|(k, skin)| {
            let ((u0, u1), (v0, v1)) = skin.domain();
            [u0, u1].map(|u| {
                let column = (0..=8)
                    .map(|j| {
                        skin.point_at(u, v0 + (v1 - v0) * f64::from(j) / 8.0, T)
                            .unwrap()
                    })
                    .collect();
                (k, column)
            })
        })
        .collect();
    for (k, column) in &ends {
        let partner = ends.iter().any(|(other, theirs)| {
            other != k
                && column
                    .iter()
                    .zip(theirs)
                    .all(|(a, b)| a.distance(*b) <= 1e-9)
        });
        assert!(partner, "wall {k}'s corner column meets no other wall's");
    }
}

/// A straight edge from `a` to `b` as a clamped cubic of `spans` even
/// spans, its control points at their Greville abscissae so its
/// parameter runs evenly along it.
fn straight_spline(model: &mut Model, a: Point, b: Point, spans: u32) -> Shape {
    let mut knots = vec![0.0; 4];
    knots.extend((1..spans).map(|k| f64::from(k) / f64::from(spans)));
    knots.extend([1.0; 4]);
    let count = knots.len() - 4;
    let points: Vec<Point> = (0..count)
        .map(|j| {
            let g = (knots[j + 1] + knots[j + 2] + knots[j + 3]) / 3.0;
            a + (b - a) * g
        })
        .collect();
    let curve = BSplineCurve::new(KnotVector::new(knots, 3).unwrap(), points, T).unwrap();
    make_edge(model, Curve::BSpline(curve), (0.0, 1.0), T)
        .unwrap()
        .shape
}

#[test]
fn a_skin_tangent_round_an_l_shaped_rim_does_not_fold_at_its_inner_corner() {
    // An L-shaped face at z = 0, [0, 20] x [0, 10] with [0, 10] x [0, 20],
    // lofted 10 up to the same L, its two edges into the inner corner
    // (10, 10) cubic splines of 16 spans each, so the rim's edges there
    // carry 16 spans too. Left tangent to the face, the walls leave the
    // rim along its mitred offset: at the inner corner both leave along
    // (1, 1), into the notch, and neither wall folds back on itself.
    let mut model = Model::new();
    let l = |z: f64| {
        [
            Point::new(0.0, 0.0, z),
            Point::new(20.0, 0.0, z),
            Point::new(20.0, 10.0, z),
            Point::new(10.0, 10.0, z),
            Point::new(10.0, 20.0, z),
            Point::new(0.0, 20.0, z),
        ]
    };
    let face = plate(&mut model, &l(0.0));
    let rim = make_polygon(&mut model, &l(0.0), true, T).unwrap().shape;
    let up = l(10.0);
    let mut edges = Vec::new();
    for k in 0..6 {
        let (a, b) = (up[k], up[(k + 1) % 6]);
        let spans = if k == 2 || k == 3 { 16 } else { 1 };
        edges.push(straight_spline(&mut model, a, b, spans));
    }
    let upper = make_wire_welded(&mut model, &edges, 1e-9, T).unwrap().shape;
    let free = LoftContact::End(LoftEnd::Free);
    let solid =
        make_loft_solid_with_contacts(&mut model, &[rim, upper], &tangent(&face, 1.0), &free, T)
            .unwrap()
            .shape;
    held_tangent_without_folds(&model, &solid, 6, 5.0);
    // The construction's own closed form: each column the quadratic
    // from the rim to the upper L, height 10 v^2, the slice there the L
    // offset by d = 10 v (1 - v) with mitred corners, of area
    // 300 + 80 d + 4 d^2 (five outer corners adding d^2 each, the inner
    // one taking it away).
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
            let d = 10.0 * v * (1.0 - v);
            0.5 * w * (300.0 + 80.0 * d + 4.0 * d * d) * 20.0 * v
        })
        .sum();
    let measured = volume(&model, &solid);
    assert!(
        (measured - exact).abs() <= exact * 1e-9,
        "{measured} against {exact}"
    );
}

#[test]
fn a_tangent_end_on_a_sharp_corner_or_a_shape_not_a_face_is_refused_by_name() {
    let mut model = Model::new();
    // A thin triangle, its corner at the origin 4 degrees across.
    let a = 4f64.to_radians();
    let tip = |z: f64| {
        [
            Point::new(0.0, 0.0, z),
            Point::new(20.0, 0.0, z),
            Point::new(20.0 * a.cos(), 20.0 * a.sin(), z),
        ]
    };
    let face = plate(&mut model, &tip(0.0));
    let rim = make_polygon(&mut model, &tip(0.0), true, T).unwrap().shape;
    let upper = make_polygon(&mut model, &tip(5.0), true, T).unwrap().shape;
    let free = LoftContact::End(LoftEnd::Free);
    let sections = [rim.clone(), upper];
    let refused =
        make_loft_surface_with_contacts(&mut model, &sections, &tangent(&face, 1.0), &free, T)
            .unwrap_err()
            .to_string();
    assert!(refused.contains("too sharp"), "{refused}");
    // An edge is no face to be tangent to.
    let refused =
        make_loft_surface_with_contacts(&mut model, &sections, &tangent(&rim, 1.0), &free, T)
            .unwrap_err()
            .to_string();
    assert!(refused.contains("not a face"), "{refused}");
}

/// The top of a plate one deep under the polygon `outline`, which lies in
/// a level plane: a planar face bounded by the outline, built by
/// extrusion so its trim is charted.
fn plate(model: &mut Model, outline: &[Point]) -> Shape {
    let z = outline[0].z;
    let below: Vec<Point> = outline
        .iter()
        .map(|p| Point::new(p.x, p.y, z - 1.0))
        .collect();
    let wire = make_polygon(model, &below, true, T).unwrap().shape;
    let plane = Plane::through(Point::new(0.0, 0.0, z - 1.0), Direction::Z);
    let base = make_face(model, PlaneSurface::new(plane).into(), &[wire], T)
        .unwrap()
        .shape;
    let solid = make_prism(model, &base, Vector::new(0.0, 0.0, 1.0), T)
        .unwrap()
        .shape;
    // The cap may carry the base's plane moved by its placement: read
    // where each plane face's surface lands.
    let tops: Vec<Shape> = faces(model, &solid)
        .into_iter()
        .filter(|(f, surface)| {
            matches!(surface, SurfaceGeometry::Plane(_)) && {
                let placed = f
                    .transform(model.datums())
                    .unwrap()
                    .apply(surface.point_at(0.0, 0.0, T).unwrap());
                (placed.z - z).abs() < 1e-12
            }
        })
        .map(|(f, _)| f)
        .collect();
    assert_eq!(tops.len(), 1, "one top");
    tops.into_iter().next().unwrap()
}

/// The checks read off a finished solid lofted tangent to a level face
/// below it, independent of how the loft is built: the solid is valid,
/// its `count` walls meet along their corner curves, every wall's normal
/// is level-square (vertical) all round the rim, so tangent to the face,
/// and no normal across a wall turns over against the one at its middle,
/// as it would where the wall folds back over itself. `mid` is a height
/// between the rim and the far section.
fn held_tangent_without_folds(model: &Model, solid: &Shape, count: usize, mid: f64) {
    let diagnosis = check(model, solid, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
    let walls: Vec<_> = faces(model, solid)
        .into_iter()
        .filter_map(|(_, s)| match s {
            SurfaceGeometry::BSpline(b) => Some(b),
            _ => None,
        })
        .collect();
    assert_eq!(walls.len(), count, "one wall to every edge");
    walls_meet_at_their_corners(&walls);
    for skin in &walls {
        let ((u0, u1), (v0, v1)) = skin.domain();
        let v = if skin.point_at(u0, v0, T).unwrap().z < mid {
            v0
        } else {
            v1
        };
        for i in 0..=256 {
            let u = u0 + (u1 - u0) * f64::from(i) / 256.0;
            let n = skin.normal_at(u, v, T).unwrap().vector();
            assert!(
                n.x.hypot(n.y) <= 1e-6,
                "a wall leans off the face at u = {u}"
            );
        }
        let middle = skin
            .normal_at(0.5 * (u0 + u1), 0.5 * (v0 + v1), T)
            .unwrap()
            .vector();
        for i in 0..=256 {
            for j in 1..=32 {
                let u = u0 + (u1 - u0) * f64::from(i) / 256.0;
                let v = v0 + (v1 - v0) * f64::from(j) / 32.0;
                let n = skin.normal_at(u, v, T).unwrap().vector();
                assert!(n.dot(middle) > 0.0, "a wall folds at ({u}, {v})");
            }
        }
    }
}

/// A U-shaped outline at height `z`, `width` across and 20 deep, its slot
/// running from `x = a` to `x = b` and down to `y = 10`, open at `y = 20`.
fn u_outline(width: f64, a: f64, b: f64, z: f64) -> [Point; 8] {
    [
        Point::new(0.0, 0.0, z),
        Point::new(width, 0.0, z),
        Point::new(width, 20.0, z),
        Point::new(b, 20.0, z),
        Point::new(b, 10.0, z),
        Point::new(a, 10.0, z),
        Point::new(a, 20.0, z),
        Point::new(0.0, 20.0, z),
    ]
}

#[test]
fn a_tangent_end_whose_walls_collide_across_a_narrow_slot_is_refused_by_name() {
    // A U 24 across with a slot 4 wide, x from 10 to 14, lofted 10 up to
    // the same U tangent to the face it bounds with magnitude 1: the walls
    // leave the rim as its mitred offset, 2.5 out halfway up, and the
    // slot's two sides, leaning in from 10 and 14, would pass each other
    // at 12, the slot's floor turned inside out between them.
    let mut model = Model::new();
    let face = plate(&mut model, &u_outline(24.0, 10.0, 14.0, 0.0));
    let rim = make_polygon(&mut model, &u_outline(24.0, 10.0, 14.0, 0.0), true, T)
        .unwrap()
        .shape;
    let upper = make_polygon(&mut model, &u_outline(24.0, 10.0, 14.0, 10.0), true, T)
        .unwrap()
        .shape;
    let free = LoftContact::End(LoftEnd::Free);
    let refused =
        make_loft_solid_with_contacts(&mut model, &[rim, upper], &tangent(&face, 1.0), &free, T)
            .unwrap_err()
            .to_string();
    assert!(
        refused.contains("runs backwards across itself"),
        "{refused}"
    );
}

#[test]
fn a_slot_floor_edge_running_slowly_at_its_ends_leaves_as_the_mitred_offset() {
    // A U 30 across with a slot 10 wide, x from 10 to 20: halfway up the
    // walls lean 2.5 out and the slot keeps 5 of its width. The slot's
    // floor is a straight cubic from (20, 10) to (10, 10) with control
    // points at x = 20, 19.5, 10.5, 10: speed 1.5 at its ends against 30
    // in its middle. Its wall leaves the rim as the floor's mitred offset,
    // whatever the edge's pace, and so does not fold back past the corner
    // columns at either end.
    let mut model = Model::new();
    let lower = u_outline(30.0, 10.0, 20.0, 0.0);
    let face = plate(&mut model, &lower);
    let outline = |model: &mut Model, z: f64| {
        let corners = u_outline(30.0, 10.0, 20.0, z);
        let mut edges = Vec::new();
        for k in 0..8 {
            let (a, b) = (corners[k], corners[(k + 1) % 8]);
            edges.push(if k == 4 {
                let knots =
                    KnotVector::new(vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0], 3).unwrap();
                let points = [20.0, 19.5, 10.5, 10.0]
                    .iter()
                    .map(|x| Point::new(*x, 10.0, z))
                    .collect();
                let curve = BSplineCurve::new(knots, points, T).unwrap();
                make_edge(model, Curve::BSpline(curve), (0.0, 1.0), T)
                    .unwrap()
                    .shape
            } else {
                straight_spline(model, a, b, 1)
            });
        }
        make_wire_welded(model, &edges, 1e-9, T).unwrap().shape
    };
    let rim = outline(&mut model, 0.0);
    let upper = outline(&mut model, 10.0);
    let free = LoftContact::End(LoftEnd::Free);
    let solid =
        make_loft_solid_with_contacts(&mut model, &[rim, upper], &tangent(&face, 1.0), &free, T)
            .unwrap()
            .shape;
    held_tangent_without_folds(&model, &solid, 8, 5.0);
    // The floor's wall halfway up: the floor offset 2.5 towards y = 12.5
    // (into the slot, away from the face) between its corner columns,
    // which lean in to x = 17.5 and 12.5; every point of that slice lies
    // between them.
    let floor = faces(&model, &solid)
        .into_iter()
        .filter_map(|(_, s)| match s {
            SurfaceGeometry::BSpline(b) => Some(b),
            _ => None,
        })
        .find(|s| {
            let ((u0, u1), (v0, _)) = s.domain();
            let p = s.point_at(0.5 * (u0 + u1), v0, T).unwrap();
            (p.y - 10.0).abs() < 1e-9 && (p.x - 15.0).abs() < 5.0 - 1e-6
        })
        .expect("the slot floor's wall");
    let ((u0, u1), (v0, v1)) = floor.domain();
    let v = 0.5 * (v0 + v1);
    let ends = (
        floor.point_at(u0, v, T).unwrap(),
        floor.point_at(u1, v, T).unwrap(),
    );
    let (lo, hi) = (ends.0.x.min(ends.1.x), ends.0.x.max(ends.1.x));
    for i in 0..=512 {
        let u = u0 + (u1 - u0) * f64::from(i) / 512.0;
        let p = floor.point_at(u, v, T).unwrap();
        assert!(
            (lo - 1e-9..=hi + 1e-9).contains(&p.x),
            "the floor's slice reaches {p:?}, past its corner columns at x = {lo} and {hi}"
        );
    }
}

#[test]
fn a_slot_that_turns_inside_out_between_sampled_heights_is_refused_by_name() {
    // The U 24 across with a slot 4 wide, lofted 10 up to the same U,
    // tangent to the plate below it with magnitude 1 and to a plate above
    // with magnitude 0.58. The two lean rows make the walls' offset
    // 10 (H10(v) + 0.58 (v^2 - v^3)), H10 = v^3 - 2 v^2 + v, which peaks
    // at 2.0087 at v = 0.4367 and exceeds half the slot's floor, 2, only
    // for v between 0.4053 and 0.4687: no eighth of the height falls in
    // that band, and there the floor turns inside out and the slot's
    // sides pass each other.
    let mut model = Model::new();
    let lower = plate(&mut model, &u_outline(24.0, 10.0, 14.0, 0.0));
    let upper = plate(&mut model, &u_outline(24.0, 10.0, 14.0, 10.0));
    let rim = make_polygon(&mut model, &u_outline(24.0, 10.0, 14.0, 0.0), true, T)
        .unwrap()
        .shape;
    let top = make_polygon(&mut model, &u_outline(24.0, 10.0, 14.0, 10.0), true, T)
        .unwrap()
        .shape;
    let refused = make_loft_solid_with_contacts(
        &mut model,
        &[rim, top],
        &tangent(&lower, 1.0),
        &tangent(&upper, 0.58),
        T,
    )
    .unwrap_err()
    .to_string();
    assert!(
        refused.contains("runs backwards across itself"),
        "{refused}"
    );
}

#[test]
fn walls_leaning_into_each_other_across_a_gap_are_refused_by_name() {
    // A square ring 20 across round a hole 10 across, cut through its
    // bottom side by a gap 4 wide, x from 8 to 12: a C. Lofted 10 up to
    // the same C tangent to the face with magnitude 1, its walls lean out
    // 2.5 halfway up. The gap's two sides each run between two outward
    // corners, so neither collapses and no slice runs backwards, but they
    // lean towards each other 2.5 apiece across 4 and pass through each
    // other.
    let c = c_outline;
    let mut model = Model::new();
    let face = plate(&mut model, &c(0.0));
    let rim = make_polygon(&mut model, &c(0.0), true, T).unwrap().shape;
    let top = make_polygon(&mut model, &c(10.0), true, T).unwrap().shape;
    let free = LoftContact::End(LoftEnd::Free);
    let refused =
        make_loft_solid_with_contacts(&mut model, &[rim, top], &tangent(&face, 1.0), &free, T)
            .unwrap_err()
            .to_string();
    assert!(refused.contains("passes through itself"), "{refused}");
}

#[test]
fn a_section_running_partly_through_its_face_is_refused_by_name() {
    // A half disc's outline on the unit disc: its arc is the disc's rim,
    // but its diameter runs through the disc's middle, with the disc on
    // both sides. The disc borders the section only in part.
    let mut model = Model::new();
    let disc = disc(&mut model);
    let half = |model: &mut Model, r: f64, z: f64| {
        let frame = Frame::new(Point::new(0.0, 0.0, z), Direction::Z, Direction::X, T).unwrap();
        let arc = make_edge(
            model,
            CircleCurve::new(Circle::new(frame, r, T).unwrap()).into(),
            (0.0, PI),
            T,
        )
        .unwrap()
        .shape;
        let across = straight_spline(model, Point::new(-r, 0.0, z), Point::new(r, 0.0, z), 1);
        make_wire_welded(model, &[arc, across], 1e-9, T)
            .unwrap()
            .shape
    };
    let sections = [half(&mut model, 1.0, 0.0), half(&mut model, 0.5, -1.0)];
    let free = LoftContact::End(LoftEnd::Free);
    let refused =
        make_loft_surface_with_contacts(&mut model, &sections, &tangent(&disc, 1.0), &free, T)
            .unwrap_err()
            .to_string();
    assert!(refused.contains("does not border all of"), "{refused}");
}

#[test]
fn a_face_whose_tangent_plane_turns_faster_than_refinement_holds_is_refused_by_name() {
    // The ruled sheet between (0, 0, 0)-(10, 0, 0) and (0, 10, 0)-(10, 10,
    // 1000), the hyperbolic paraboloid z = 10 x y: along its edge y = 0
    // its normal turns from the z axis to within a degree of level, and
    // the direction square to the edge in its tangent plane,
    // (0, 1, 100 s) / sqrt(1 + 10^4 s^2), is no affine image of the edge.
    // Six halvings leave 64 spans, between whose sites that direction
    // still bends by far more than a microradian.
    let mut model = Model::new();
    let edge = straight_spline(&mut model, Point::ORIGIN, Point::new(10.0, 0.0, 0.0), 1);
    let far = straight_spline(
        &mut model,
        Point::new(0.0, 10.0, 0.0),
        Point::new(10.0, 10.0, 1000.0),
        1,
    );
    let sheet = ogeom::offset::make_ruled(&mut model, &edge, &far, T)
        .unwrap()
        .shape;
    let face = faces(&model, &sheet).into_iter().next().unwrap().0;
    let below = straight_spline(
        &mut model,
        Point::new(0.0, -5.0, -5.0),
        Point::new(10.0, -5.0, -5.0),
        1,
    );
    let free = LoftContact::End(LoftEnd::Free);
    let refused =
        make_loft_surface_with_contacts(&mut model, &[edge, below], &tangent(&face, 1.0), &free, T)
            .unwrap_err()
            .to_string();
    assert!(refused.contains("cannot be held tangent"), "{refused}");
}

#[test]
fn a_face_whose_tangent_plane_bends_only_between_the_checked_points_is_refused_by_name() {
    // The ruled sheet from the x axis, (0, 0, 0)-(10, 0, 0), to a cubic
    // at y = 1 whose height f(x) is zero but for one bump over x in
    // (5.5, 6.3): along its edge on the x axis the sheet's normal is
    // (0, -f, 1), level but for the bump. The loft's section there is one
    // span, set at x = 0, 10/3, 20/3 and 10 and once read at its quarter
    // points, x = 2.5, 5 and 7.5, none of them on the bump. Over the bump
    // the face's tangent plane tilts by up to about a third of a radian, and a
    // cubic slope following it to a microradian takes spans far finer
    // than six halvings leave, so the loft is refused.
    let mut model = Model::new();
    let edge = straight_spline(&mut model, Point::ORIGIN, Point::new(10.0, 0.0, 0.0), 1);
    let knots = vec![
        0.0, 0.0, 0.0, 0.0, 0.55, 0.57, 0.59, 0.61, 0.63, 1.0, 1.0, 1.0, 1.0,
    ];
    let points: Vec<Point> = (0..9)
        .map(|j| {
            let g = (knots[j + 1] + knots[j + 2] + knots[j + 3]) / 3.0;
            Point::new(10.0 * g, 1.0, if j == 4 { 0.5 } else { 0.0 })
        })
        .collect();
    let bumped = BSplineCurve::new(KnotVector::new(knots, 3).unwrap(), points, T).unwrap();
    let far = make_edge(&mut model, Curve::BSpline(bumped), (0.0, 1.0), T)
        .unwrap()
        .shape;
    let sheet = ogeom::offset::make_ruled(&mut model, &edge, &far, T)
        .unwrap()
        .shape;
    let face = faces(&model, &sheet).into_iter().next().unwrap().0;
    let below = straight_spline(
        &mut model,
        Point::new(0.0, -5.0, -5.0),
        Point::new(10.0, -5.0, -5.0),
        1,
    );
    let free = LoftContact::End(LoftEnd::Free);
    let refused =
        make_loft_surface_with_contacts(&mut model, &[edge, below], &tangent(&face, 1.0), &free, T)
            .unwrap_err()
            .to_string();
    // Refused where the face bends: the point the refusal names starts
    // the piece left unproved, on the bump or within a few units of it
    // where the slope, fitted through it, still rings; away from both
    // ends of the section.
    assert!(
        refused.contains("held tangent to its end face"),
        "{refused}"
    );
    let at = named_point(&refused);
    assert!(at.x > 3.0 && at.x < 8.5 && at.y.abs() < 1e-6, "{refused}");
}

/// The point a refusal names, `near Point { x: .., y: .., z: .. }`.
fn named_point(message: &str) -> Point {
    assert!(message.contains("near Point"), "{message}");
    let coordinate = |name: &str| -> f64 {
        let start = message.find(&format!("{name}: ")).unwrap() + name.len() + 2;
        let rest = &message[start..];
        let end = rest.find([',', ' ', '}']).unwrap();
        rest[..end].parse().unwrap()
    };
    Point::new(coordinate("x"), coordinate("y"), coordinate("z"))
}

/// The C of the gap tests at height `z`: a square ring 20 across round a
/// hole 10 across, cut through its bottom side by a gap 4 wide, x from 8
/// to 12.
fn c_outline(z: f64) -> [Point; 12] {
    [
        Point::new(0.0, 0.0, z),
        Point::new(8.0, 0.0, z),
        Point::new(8.0, 5.0, z),
        Point::new(5.0, 5.0, z),
        Point::new(5.0, 15.0, z),
        Point::new(15.0, 15.0, z),
        Point::new(15.0, 5.0, z),
        Point::new(12.0, 5.0, z),
        Point::new(12.0, 0.0, z),
        Point::new(20.0, 0.0, z),
        Point::new(20.0, 20.0, z),
        Point::new(0.0, 20.0, z),
    ]
}

/// The C lofted 10 up to itself, tangent to the plate under it with
/// magnitude `below` and, given `above`, to a plate over it, as the loft
/// refuses it.
fn c_gap_refused(below: f64, above: Option<f64>) -> String {
    let mut model = Model::new();
    let face = plate(&mut model, &c_outline(0.0));
    let end = match above {
        Some(m) => tangent(&plate(&mut model, &c_outline(10.0)), m),
        None => LoftContact::End(LoftEnd::Free),
    };
    let rim = make_polygon(&mut model, &c_outline(0.0), true, T)
        .unwrap()
        .shape;
    let top = make_polygon(&mut model, &c_outline(10.0), true, T)
        .unwrap()
        .shape;
    make_loft_solid_with_contacts(&mut model, &[rim, top], &tangent(&face, below), &end, T)
        .unwrap_err()
        .to_string()
}

#[test]
fn walls_crossing_at_a_shallow_angle_across_a_gap_are_refused_by_name() {
    // The C at magnitude 0.80003: each side of the gap leans in by
    // 10 m v (1 - v), 2.000075 halfway up, so the sides pass through each
    // other by 1.5e-4 for z in [2.4695, 2.5307], meeting at a sine of
    // about 0.01.
    let refused = c_gap_refused(0.80003, None);
    assert!(refused.contains("passes through itself"), "{refused}");
}

#[test]
fn walls_crossing_off_the_middle_of_a_gap_are_refused_by_name() {
    // The C tangent to a plate below with magnitude 1 and above with 0.58,
    // both scaled by k = 2.003 / 2.008745: each side of the gap leans in by
    // 10 k (H10(v) + 0.58 (v^2 - v^3)), H10 = v^3 - 2 v^2 + v, which
    // peaks at 2.003 at v = 0.43674, off any halving of the height, so
    // the sides pass through each other by 0.006 there.
    let k = 2.003 / 2.008_745_308_518_047;
    let refused = c_gap_refused(k, Some(0.58 * k));
    assert!(refused.contains("passes through itself"), "{refused}");
}

#[test]
fn a_slot_floor_shrinking_to_within_rounding_of_nothing_is_refused_by_name() {
    // The U slot 4 wide tangent below with magnitude 1 and above with
    // 0.58, both scaled so the walls' offset peaks at 2 - 1e-6 at
    // v = 0.43674: the floor between the slot's inward corners shrinks to
    // 4e-6 of its 4 there and grows again, never reversing. That is too
    // near to tell from rounding after eight quarterings, and the loft
    // says so.
    let k = (2.0 - 2e-6) / 2.008_745_308_518_047;
    let mut model = Model::new();
    let lower = plate(&mut model, &u_outline(24.0, 10.0, 14.0, 0.0));
    let upper = plate(&mut model, &u_outline(24.0, 10.0, 14.0, 10.0));
    let rim = make_polygon(&mut model, &u_outline(24.0, 10.0, 14.0, 0.0), true, T)
        .unwrap()
        .shape;
    let top = make_polygon(&mut model, &u_outline(24.0, 10.0, 14.0, 10.0), true, T)
        .unwrap()
        .shape;
    let refused = make_loft_solid_with_contacts(
        &mut model,
        &[rim, top],
        &tangent(&lower, k),
        &tangent(&upper, 0.58 * k),
        T,
    )
    .unwrap_err()
    .to_string();
    assert!(refused.contains("cannot be shown not to fold"), "{refused}");
}

#[test]
fn a_section_edge_standing_still_at_an_end_is_refused_by_name() {
    // The box's top rim, one side the quadratic through (0, 0), (0, 0),
    // (2, 0): straight, but its speed falls to zero at its start, so the
    // slices of a skin through it have no direction to read there.
    let mut model = Model::new();
    let block = make_box(&mut model, Frame::WORLD, (2.0, 2.0, 1.0), T)
        .unwrap()
        .shape;
    let top = face_where(&model, &block, |s| {
        matches!(s, SurfaceGeometry::Plane(_))
            && (s.point_at(0.0, 0.0, T).unwrap().z - 1.0).abs() < 1e-12
    });
    let corner = |x: f64, y: f64| Point::new(x, y, 1.0);
    let slow = BSplineCurve::new(
        KnotVector::new(vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0], 2).unwrap(),
        vec![corner(0.0, 0.0), corner(0.0, 0.0), corner(2.0, 0.0)],
        T,
    )
    .unwrap();
    let mut edges = vec![
        make_edge(&mut model, Curve::BSpline(slow), (0.0, 1.0), T)
            .unwrap()
            .shape,
    ];
    for (a, b) in [
        (corner(2.0, 0.0), corner(2.0, 2.0)),
        (corner(2.0, 2.0), corner(0.0, 2.0)),
        (corner(0.0, 2.0), corner(0.0, 0.0)),
    ] {
        let wire = make_polygon(&mut model, &[a, b], false, T).unwrap().shape;
        edges.push(explore_unique(&model, &wire, ShapeType::Edge).unwrap()[0].clone());
    }
    let rim = make_wire_welded(&mut model, &edges, 1e-9, T).unwrap().shape;
    let upper = square(&mut model, 0.5, 1.5, 2.0);
    let refused = make_loft_solid_with_contacts(
        &mut model,
        &[rim, upper],
        &tangent(&top, 1.0),
        &LoftContact::End(LoftEnd::Free),
        T,
    )
    .unwrap_err()
    .to_string();
    assert!(refused.contains("stands still"), "{refused}");
}

#[test]
fn walls_just_clear_of_each_other_across_a_gap_are_built() {
    // The C at magnitude 0.79997: each side of the gap leans in by at most
    // 1.999925, so the sides stay 1.5e-4 apart. The check proves them
    // apart on their surfaces and builds the loft.
    let mut model = Model::new();
    let face = plate(&mut model, &c_outline(0.0));
    let rim = make_polygon(&mut model, &c_outline(0.0), true, T)
        .unwrap()
        .shape;
    let top = make_polygon(&mut model, &c_outline(10.0), true, T)
        .unwrap()
        .shape;
    let solid = make_loft_solid_with_contacts(
        &mut model,
        &[rim, top],
        &tangent(&face, 0.79997),
        &LoftContact::End(LoftEnd::Free),
        T,
    )
    .unwrap()
    .shape;
    let diagnosis = check(&model, &solid, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
}

/// The top, at `z = 0`, of a plate 1 thick on the square `[-4, 4]^2`
/// with a hole through it bounded by the wire `hole` makes at a height.
fn holed_top(model: &mut Model, hole: impl Fn(&mut Model, f64) -> Shape) -> Shape {
    let outline = [
        Point::new(-4.0, -4.0, -1.0),
        Point::new(4.0, -4.0, -1.0),
        Point::new(4.0, 4.0, -1.0),
        Point::new(-4.0, 4.0, -1.0),
    ];
    let outer = make_polygon(model, &outline, true, T).unwrap().shape;
    let inner = hole(model, -1.0);
    let plane = Plane::through(Point::new(0.0, 0.0, -1.0), Direction::Z);
    let base = make_face(model, PlaneSurface::new(plane).into(), &[outer, inner], T)
        .unwrap()
        .shape;
    let solid = make_prism(model, &base, Vector::new(0.0, 0.0, 1.0), T)
        .unwrap()
        .shape;
    let tops: Vec<Shape> = faces(model, &solid)
        .into_iter()
        .filter(|(f, surface)| {
            matches!(surface, SurfaceGeometry::Plane(_)) && {
                let placed = f
                    .transform(model.datums())
                    .unwrap()
                    .apply(surface.point_at(0.0, 0.0, T).unwrap());
                placed.z.abs() < 1e-12
            }
        })
        .map(|(f, _)| f)
        .collect();
    assert_eq!(tops.len(), 1, "one top");
    tops.into_iter().next().unwrap()
}

/// The hole `hole` makes, lofted from the plate's top 10 up to itself,
/// tangent to the top with magnitude `magnitude`, as the loft refuses it.
fn hole_refused(hole: impl Fn(&mut Model, f64) -> Shape, magnitude: f64) -> String {
    let mut model = Model::new();
    let top = holed_top(&mut model, &hole);
    let rim = hole(&mut model, 0.0);
    let far = hole(&mut model, 10.0);
    make_loft_solid_with_contacts(
        &mut model,
        &[rim, far],
        &tangent(&top, magnitude),
        &LoftContact::End(LoftEnd::Free),
        T,
    )
    .unwrap_err()
    .to_string()
}

/// A peanut at height `z`, one closed edge: the clamped uniform cubic
/// B-spline on a polygon round two lobes about `x = -1.4` and `x = 1.4`,
/// pinched at `x = 0` by the points `(+-0.3, +-0.2)`, its seam at the
/// right lobe's tip between two vertical legs of equal length, so smooth
/// there.
fn peanut(model: &mut Model, z: f64) -> Shape {
    let half = [
        (2.0, 0.0),
        (2.0, 0.8),
        (1.6, 1.3),
        (0.8, 1.3),
        (0.3, 0.2),
        (-0.3, 0.2),
        (-0.8, 1.3),
        (-1.6, 1.3),
        (-2.0, 0.8),
    ];
    let mut points: Vec<Point> = half.iter().map(|&(x, y)| Point::new(x, y, z)).collect();
    points.extend(half.iter().map(|&(x, y)| Point::new(-x, -y, z)));
    points.push(points[0]);
    let n = points.len();
    let mut knots = vec![0.0; 4];
    #[allow(clippy::cast_precision_loss)]
    knots.extend((1..n - 3).map(|k| k as f64));
    #[allow(clippy::cast_precision_loss)]
    knots.extend([(n - 3) as f64; 4]);
    let curve = BSplineCurve::new(KnotVector::new(knots, 3).unwrap(), points, T).unwrap();
    #[allow(clippy::cast_precision_loss)]
    let end = (n - 3) as f64;
    let edge = make_edge(model, Curve::BSpline(curve), (0.0, end), T)
        .unwrap()
        .shape;
    make_wire_welded(model, &[edge], 1e-9, T).unwrap().shape
}

#[test]
fn a_hole_whose_waist_closes_as_its_one_wall_leans_in_is_refused_by_name() {
    // The peanut's waist, the middle of the span on (0.8, 1.3),
    // (0.3, 0.2), (-0.3, 0.2), (-0.8, 1.3), is at
    // y = (1.3 + 23 x 0.2 x 2 + 1.3) / 48 = 0.24583 each side. Tangent to
    // the plate with magnitude 0.16, the wall leans into the hole by
    // 10 x 0.16 v (1 - v), 0.4 halfway up: the waist's two sides, both
    // on the one face of the one edge, pass through each other.
    let waist = (1.3 + 23.0 * 0.2 * 2.0 + 1.3) / 48.0;
    assert!(10.0 * 0.16 * 0.25 > waist);
    let refused = hole_refused(peanut, 0.16);
    assert!(refused.contains("passes through itself"), "{refused}");
}

/// A D at height `z`: the half of the circle of radius 2 about the `z`
/// axis on `y >= 0`, closed by its diameter.
fn d_shape(model: &mut Model, z: f64) -> Shape {
    let frame = Frame::new(Point::new(0.0, 0.0, z), Direction::Z, Direction::X, T).unwrap();
    let arc = make_edge(
        model,
        CircleCurve::new(Circle::new(frame, 2.0, T).unwrap()).into(),
        (0.0, PI),
        T,
    )
    .unwrap()
    .shape;
    let wire = make_polygon(
        model,
        &[Point::new(-2.0, 0.0, z), Point::new(2.0, 0.0, z)],
        false,
        T,
    )
    .unwrap()
    .shape;
    let line = explore_unique(model, &wire, ShapeType::Edge).unwrap()[0].clone();
    make_wire_welded(model, &[arc, line], 1e-9, T)
        .unwrap()
        .shape
}

#[test]
fn a_d_hole_lofted_tangent_to_its_plate_leaves_it_level_all_round_its_arc() {
    // The D of radius 2 tangent to the plate with magnitude 0.3. Each
    // corner is square, its mitre (-1, 1) or (1, 1): along the arc the
    // corners' lean runs along the arc, turning with it, so at the arc's
    // top, (0, 2), the wall still leaves the plate inward, along (0, -1).
    // (Near twice that magnitude the arc's wall, drawn in and pulled
    // together along itself by the lean, runs backwards across itself,
    // and is refused as such.)
    // Oracle: the plate is z = 0, so every wall's normal along the rim is
    // the z axis, and at the top the wall's slope across is level and
    // points down y into the hole.
    let mut model = Model::new();
    let top = holed_top(&mut model, d_shape);
    let rim = d_shape(&mut model, 0.0);
    let far = d_shape(&mut model, 10.0);
    let solid = make_loft_solid_with_contacts(
        &mut model,
        &[rim, far],
        &tangent(&top, 0.3),
        &LoftContact::End(LoftEnd::Free),
        T,
    )
    .unwrap()
    .shape;
    // A valid solid, and (the walls' own fold check reads one wall's
    // normal against its middle's, which the half turn of the arc's wall
    // defeats) every wall's normal along the rim the z axis.
    let diagnosis = check(&model, &solid, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
    let mut seen = false;
    for (_, surface) in faces(&model, &solid) {
        let SurfaceGeometry::BSpline(skin) = surface else {
            continue;
        };
        let ((u0, u1), (v0, v1)) = skin.domain();
        let v = if skin.point_at(u0, v0, T).unwrap().z < 5.0 {
            v0
        } else {
            v1
        };
        for i in 0..=256 {
            let u = u0 + (u1 - u0) * f64::from(i) / 256.0;
            let p = skin.point_at(u, v, T).unwrap();
            let n = skin.normal_at(u, v, T).unwrap().vector();
            assert!(
                n.x.hypot(n.y) <= 1e-6,
                "the wall leans off the plate at {p:?}"
            );
            if p.x.abs() < 5e-2 && p.y > 1.9 {
                let slope = skin.d1_at(u, v, T).unwrap().1 * if v == v0 { 1.0 } else { -1.0 };
                assert!(
                    slope.y < 0.0 && slope.z.abs() <= 1e-6 * slope.magnitude(),
                    "at {p:?} the wall leaves along {slope:?}"
                );
                seen = true;
            }
        }
    }
    assert!(seen, "no wall reached the arc's top");
}
