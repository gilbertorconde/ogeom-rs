//! Lofts that continue a face's curvature across their end section,
//! measured against the face's closed form at many points round it.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom::algo::make_revolution;
use ogeom::algo::{
    make_box, make_cone, make_cylinder, make_edge, make_polygon, make_sphere, make_wire_welded,
};
use ogeom::boolean::cut;
use ogeom::core::Tolerances;
use ogeom::geom::{BSplineSurface, CircleCurve, Curve3d as _, Surface as _, SurfaceGeometry};
use ogeom::math::{Axis, Circle, Direction, Frame, Point, Vector};
use ogeom::offset::{
    LoftContact, LoftEnd, PipeLaw, make_loft_surface, make_loft_surface_with_contacts,
    make_sweep_surface_with_contacts,
};
use ogeom::topo::{EdgeRepr, Model, NodeData, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();
const PI: f64 = core::f64::consts::PI;

/// A circle of `radius` about the `z` axis at height `z`, from angle `from`
/// to `to`.
fn arc(model: &mut Model, radius: f64, z: f64, from: f64, to: f64) -> Shape {
    let frame = Frame::new(Point::new(0.0, 0.0, z), Direction::Z, Direction::X, T).unwrap();
    let circle = Circle::new(frame, radius, T).unwrap();
    make_edge(model, CircleCurve::new(circle).into(), (from, to), T)
        .unwrap()
        .shape
}

/// A full circle of `radius` about the `z` axis at height `z`.
fn circle(model: &mut Model, radius: f64, z: f64) -> Shape {
    arc(model, radius, z, 0.0, 2.0 * PI)
}

/// The faces of `shape` whose surface `pick` accepts.
fn faces_where(
    model: &Model,
    shape: &Shape,
    pick: impl Fn(&SurfaceGeometry) -> bool,
) -> Vec<Shape> {
    explore_unique(model, shape, ShapeType::Face)
        .unwrap()
        .into_iter()
        .filter(|f| {
            let NodeData::Face(d) = model.node(f).unwrap().data() else {
                return false;
            };
            pick(model.geometry().surface(d.surface).unwrap())
        })
        .collect()
}

/// The one face of `shape` whose surface `pick` accepts.
fn face_where(model: &Model, shape: &Shape, pick: impl Fn(&SurfaceGeometry) -> bool) -> Shape {
    let found = faces_where(model, shape, pick);
    assert_eq!(found.len(), 1, "one face picked");
    found.into_iter().next().unwrap()
}

/// The world frame moved to `(x, y, z)`.
fn frame_at(x: f64, y: f64, z: f64) -> Frame {
    Frame::new(Point::new(x, y, z), Direction::Z, Direction::X, T).unwrap()
}

/// The edges of `face` whose midpoints `pick` accepts.
fn edges_where(model: &Model, face: &Shape, pick: impl Fn(Point) -> bool) -> Vec<Shape> {
    explore_unique(model, face, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            let data = model.node(e).unwrap().data().as_edge().unwrap();
            let Some(EdgeRepr::Curve3d { curve, range, .. }) = data.curve3d() else {
                return false;
            };
            let at = model
                .geometry()
                .curve(*curve)
                .unwrap()
                .point_at(f64::midpoint(range.0, range.1), T)
                .unwrap();
            pick(e.transform(model.datums()).unwrap().apply(at))
        })
        .collect()
}

/// The loft's one B-spline wall.
fn wall(model: &Model, shape: &Shape) -> BSplineSurface {
    let found = faces_where(model, shape, |s| matches!(s, SurfaceGeometry::BSpline(_)));
    assert_eq!(found.len(), 1, "one skinned wall");
    let NodeData::Face(d) = model.node(&found[0]).unwrap().data() else {
        unreachable!("a face");
    };
    match model.geometry().surface(d.surface) {
        Some(SurfaceGeometry::BSpline(s)) => s.clone(),
        _ => unreachable!("a B-spline wall"),
    }
}

fn curvature(face: &Shape) -> LoftContact {
    LoftContact::Curvature {
        face: face.clone(),
        magnitude: 1.0,
    }
}

fn tangent(face: &Shape) -> LoftContact {
    LoftContact::Tangent {
        face: face.clone(),
        magnitude: 1.0,
    }
}

const FREE: LoftContact = LoftContact::End(LoftEnd::Free);

/// The worst of what the skin's end section reads against the face there:
/// how far a point strays off it, how far the slope across leans off its
/// tangent plane relative to the slope's length, and how far the skin's
/// second fundamental form differs from the face's across the section and
/// between along and across it, relative to the lengths it is read with.
struct Misfit {
    off: f64,
    lean: f64,
    across: f64,
    mixed: f64,
}

/// The [`Misfit`] of `skin`'s first or last section (`at_end`) at many
/// points: `on(p)` is the face's signed distance at `p`, `normal(p)` its
/// unit normal and `form(p, a, b)` its second fundamental form against that
/// normal, all closed forms.
fn misfit(
    skin: &BSplineSurface,
    at_end: bool,
    on: impl Fn(Point) -> f64,
    normal: impl Fn(Point) -> Vector,
    form: impl Fn(Point, Vector, Vector) -> f64,
) -> Misfit {
    let ((u0, u1), (v0, v1)) = skin.domain();
    let v = if at_end { v1 } else { v0 };
    let mut worst = Misfit {
        off: 0.0,
        lean: 0.0,
        across: 0.0,
        mixed: 0.0,
    };
    // Many more points than the section has control points, most of them
    // between its Greville sites.
    for i in 0..97 {
        let u = u0 + (u1 - u0) * f64::from(i) / 97.0;
        let p = skin.point_at(u, v, T).unwrap();
        let (su, sv) = skin.d1_at(u, v, T).unwrap();
        let (_, suv, svv) = skin.d2_at(u, v, T).unwrap();
        let n = normal(p);
        let size = sv.magnitude();
        worst.off = worst.off.max(on(p).abs());
        worst.lean = worst.lean.max(sv.dot(n).abs() / size);
        worst.across = worst
            .across
            .max((svv.dot(n) - form(p, sv, sv)).abs() / (size * size));
        worst.mixed = worst
            .mixed
            .max((suv.dot(n) - form(p, su, sv)).abs() / (su.magnitude() * size));
    }
    worst
}

fn assert_g2(m: &Misfit) {
    assert!(m.off <= 1e-9, "the section strays {} off the face", m.off);
    assert!(m.lean <= 1e-9, "the skin leans {} off the face", m.lean);
    assert!(
        m.across <= 1e-9 && m.mixed <= 1e-9,
        "the skin's curvature differs from the face's by {} across and {} along the section",
        m.across,
        m.mixed
    );
}

/// A sphere of radius 2 about the origin with its top above `z = 1` cut
/// away: its face is bounded by the circle of radius `sqrt 3` there.
fn sphere_below_one(model: &mut Model) -> Shape {
    let sphere = make_sphere(model, Frame::WORLD, 2.0, T).unwrap().shape;
    let lid = make_box(model, frame_at(-3.0, -3.0, 1.0), (6.0, 6.0, 3.0), T)
        .unwrap()
        .shape;
    let cut = cut(model, &sphere, &lid, T).unwrap().shape;
    face_where(model, &cut, |s| matches!(s, SurfaceGeometry::Sphere(_)))
}

fn sphere_misfit(skin: &BSplineSurface, at_end: bool) -> Misfit {
    // The outward normal is p / 2, and the sphere curves by 1 / 2 toward
    // its centre every way: II(a, b) = -a.b / 2 against that normal.
    misfit(
        skin,
        at_end,
        |p| (p - Point::ORIGIN).magnitude() - 2.0,
        |p| (p - Point::ORIGIN) / 2.0,
        |_, a, b| -a.dot(b) / 2.0,
    )
}

#[test]
fn a_skin_continuing_a_sphere_curves_with_it_round_the_whole_circle() {
    let mut model = Model::new();
    let face = sphere_below_one(&mut model);
    let rim = 3.0f64.sqrt();
    let sections = [circle(&mut model, rim, 1.0), circle(&mut model, 1.0, 2.5)];
    let sheet = make_loft_surface_with_contacts(&mut model, &sections, &curvature(&face), &FREE, T)
        .unwrap()
        .shape;
    assert_g2(&sphere_misfit(&wall(&model, &sheet), false));
    // Arriving at the sphere instead, with the sections the other way.
    let back = [sections[1].clone(), sections[0].clone()];
    let sheet = make_loft_surface_with_contacts(&mut model, &back, &FREE, &curvature(&face), T)
        .unwrap()
        .shape;
    assert_g2(&sphere_misfit(&wall(&model, &sheet), true));
    // Tangency alone leaves the skin's bend free: the measure tells the two
    // apart.
    let sheet = make_loft_surface_with_contacts(&mut model, &sections, &tangent(&face), &FREE, T)
        .unwrap()
        .shape;
    let loose = sphere_misfit(&wall(&model, &sheet), false);
    assert!(loose.lean <= 1e-9, "{}", loose.lean);
    assert!(loose.across > 1e-3, "{}", loose.across);
}

#[test]
fn a_skin_from_a_sphere_into_a_drum_curves_with_each_at_its_end() {
    // Leaving the sphere's rim at z = 1 and arriving at the foot of a drum
    // of radius 1 standing on z = 3: each end holds its own face's bend.
    let mut model = Model::new();
    let face = sphere_below_one(&mut model);
    let foot = Frame::new(Point::new(0.0, 0.0, 3.0), Direction::Z, Direction::X, T).unwrap();
    let drum = make_cylinder(&mut model, foot, 1.0, 1.0, T).unwrap().shape;
    let side = face_where(&model, &drum, |s| matches!(s, SurfaceGeometry::Cylinder(_)));
    let sections = [
        circle(&mut model, 3.0f64.sqrt(), 1.0),
        circle(&mut model, 1.0, 3.0),
    ];
    let sheet = make_loft_surface_with_contacts(
        &mut model,
        &sections,
        &curvature(&face),
        &curvature(&side),
        T,
    )
    .unwrap()
    .shape;
    let skin = wall(&model, &sheet);
    assert_g2(&sphere_misfit(&skin, false));
    assert_g2(&misfit(
        &skin,
        true,
        |p| p.x.hypot(p.y) - 1.0,
        |p| Vector::new(p.x, p.y, 0.0) / p.x.hypot(p.y),
        |p, a, b| {
            let r = p.x.hypot(p.y);
            let t = Vector::new(-p.y, p.x, 0.0) / r;
            -a.dot(t) * b.dot(t) / r
        },
    ));
}

#[test]
fn a_skin_continuing_a_cylinder_or_a_cone_runs_straight_off_it() {
    let mut model = Model::new();
    let drum = make_cylinder(&mut model, Frame::WORLD, 1.0, 1.0, T)
        .unwrap()
        .shape;
    let side = face_where(&model, &drum, |s| matches!(s, SurfaceGeometry::Cylinder(_)));
    let sections = [circle(&mut model, 1.0, 1.0), circle(&mut model, 0.6, 2.0)];
    let sheet = make_loft_surface_with_contacts(&mut model, &sections, &curvature(&side), &FREE, T)
        .unwrap()
        .shape;
    let radial = |p: Point| Vector::new(p.x, p.y, 0.0) / p.x.hypot(p.y);
    // The cylinder's normal is radial; it bends only round the axis:
    // II(a, b) = -(a.t)(b.t) with t the unit tangent round it.
    let round = |p: Point, a: Vector, b: Vector| {
        let t = Vector::new(-p.y, p.x, 0.0) / p.x.hypot(p.y);
        -a.dot(t) * b.dot(t) / p.x.hypot(p.y)
    };
    assert_g2(&misfit(
        &wall(&model, &sheet),
        false,
        |p| p.x.hypot(p.y) - 1.0,
        radial,
        round,
    ));

    // A frustum from radius 2 at z = 0 to radius 1 at z = 2, its rulings
    // running in one for every two up: its outward normal is
    // (2 radial + z) / sqrt 5, and it bends round the axis only, by the
    // normal's radial share over the radius.
    let frustum = make_cone(&mut model, Frame::WORLD, 2.0, 1.0, 2.0, T)
        .unwrap()
        .shape;
    let cone = face_where(&model, &frustum, |s| matches!(s, SurfaceGeometry::Cone(_)));
    let sections = [circle(&mut model, 1.0, 2.0), circle(&mut model, 0.8, 3.0)];
    let sheet = make_loft_surface_with_contacts(&mut model, &sections, &curvature(&cone), &FREE, T)
        .unwrap()
        .shape;
    let root5 = 5.0f64.sqrt();
    let normal = move |p: Point| (radial(p) * 2.0 + Vector::new(0.0, 0.0, 1.0)) / root5;
    let bend = move |p: Point, a: Vector, b: Vector| {
        let r = p.x.hypot(p.y);
        let t = Vector::new(-p.y, p.x, 0.0) / r;
        -a.dot(t) * b.dot(t) * (2.0 / root5) / r
    };
    assert_g2(&misfit(
        &wall(&model, &sheet),
        false,
        // Distance off the cone: radius 2 - z / 2 at height z.
        |p| p.x.hypot(p.y) - (2.0 - p.z / 2.0),
        normal,
        bend,
    ));
}

#[test]
fn a_skin_continuing_a_disc_stays_flat_across_its_rim() {
    let mut model = Model::new();
    let drum = make_cylinder(&mut model, Frame::WORLD, 1.0, 1.0, T)
        .unwrap()
        .shape;
    let disc = face_where(&model, &drum, |s| {
        matches!(s, SurfaceGeometry::Plane(_)) && s.point_at(0.0, 0.0, T).unwrap().z.abs() < 1e-12
    });
    let sections = [circle(&mut model, 1.0, 0.0), circle(&mut model, 0.5, -1.0)];
    let sheet = make_loft_surface_with_contacts(&mut model, &sections, &curvature(&disc), &FREE, T)
        .unwrap()
        .shape;
    assert_g2(&misfit(
        &wall(&model, &sheet),
        false,
        |p| p.z,
        |_| Vector::new(0.0, 0.0, 1.0),
        |_, _, _| 0.0,
    ));
}

/// The torus about the `z` axis with major radius 2 and minor radius 0.5,
/// its tube turned from angle `from` to `to` round its own centre (zero at
/// the outer equator, a quarter turn at the top).
fn torus_band(model: &mut Model, from: f64, to: f64) -> Shape {
    let frame = Frame::new(
        Point::new(2.0, 0.0, 0.0),
        Direction::new(Vector::new(0.0, -1.0, 0.0), T).unwrap(),
        Direction::X,
        T,
    )
    .unwrap();
    let circle = Circle::new(frame, 0.5, T).unwrap();
    let profile = make_edge(model, CircleCurve::new(circle).into(), (from, to), T)
        .unwrap()
        .shape;
    let axis = Axis::new(Point::ORIGIN, Direction::Z);
    let sheet = make_revolution(model, &profile, axis, 2.0 * PI, T)
        .unwrap()
        .shape;
    face_where(model, &sheet, |s| matches!(s, SurfaceGeometry::Torus(_)))
}

#[test]
fn a_skin_continuing_a_torus_past_its_equator_curves_with_its_tube() {
    let mut model = Model::new();
    let band = torus_band(&mut model, 0.0, PI);
    let sections = [circle(&mut model, 2.5, 0.0), circle(&mut model, 2.2, -1.0)];
    let sheet = make_loft_surface_with_contacts(&mut model, &sections, &curvature(&band), &FREE, T)
        .unwrap()
        .shape;
    // The tube's outward normal at p is p less the nearest point of its
    // centre circle, over the minor radius; on the outer equator the tube
    // bends by 2 across it and by 1 / 2.5 round the axis.
    let core = |p: Point| {
        let r = p.x.hypot(p.y);
        Point::new(2.0 * p.x / r, 2.0 * p.y / r, 0.0)
    };
    let form = |p: Point, a: Vector, b: Vector| {
        let r = p.x.hypot(p.y);
        let t = Vector::new(-p.y, p.x, 0.0) / r;
        let up = Vector::new(0.0, 0.0, 1.0);
        -a.dot(up) * b.dot(up) / 0.5 - a.dot(t) * b.dot(t) / r
    };
    assert_g2(&misfit(
        &wall(&model, &sheet),
        false,
        |p| (p - core(p)).magnitude() - 0.5,
        |p| (p - core(p)) / 0.5,
        form,
    ));
}

#[test]
fn a_curvature_end_on_a_face_of_no_listed_kind_is_refused_by_name() {
    let mut model = Model::new();
    let lower = [circle(&mut model, 1.0, 0.0), circle(&mut model, 1.5, 1.0)];
    let skinned = make_loft_surface(&mut model, &lower, false, &[], false, T)
        .unwrap()
        .shape;
    let face = face_where(&model, &skinned, |s| {
        matches!(s, SurfaceGeometry::BSpline(_))
    });
    let upper = [circle(&mut model, 1.5, 1.0), circle(&mut model, 1.0, 2.0)];
    let refused = make_loft_surface_with_contacts(&mut model, &upper, &curvature(&face), &FREE, T)
        .unwrap_err()
        .to_string();
    assert!(
        refused.contains("not a plane, cylinder, cone, sphere or torus"),
        "{refused}"
    );
}

#[test]
fn a_curvature_end_off_a_cylinders_axis_circles_is_refused_by_name() {
    // The drum's side, cut by a leaning box, is bounded by an ellipse.
    let mut model = Model::new();
    let drum = make_cylinder(&mut model, Frame::WORLD, 1.0, 2.0, T)
        .unwrap()
        .shape;
    let frame = Frame::new(
        Point::new(0.0, 0.0, 1.0),
        Direction::new(Vector::new(0.3, 0.0, 1.0), T).unwrap(),
        Direction::Y,
        T,
    )
    .unwrap();
    let corner = Point::new(0.0, 0.0, 1.0) - frame.x().vector() * 3.0 - frame.y().vector() * 3.0;
    let frame = Frame::new(corner, frame.z(), frame.x(), T).unwrap();
    let lid = make_box(&mut model, frame, (6.0, 6.0, 3.0), T)
        .unwrap()
        .shape;
    let cut = cut(&mut model, &drum, &lid, T).unwrap().shape;
    let side = face_where(&model, &cut, |s| matches!(s, SurfaceGeometry::Cylinder(_)));
    let rim = edges_where(&model, &side, |p| p.z > 0.5);
    let section = make_wire_welded(&mut model, &rim, 1e-6, T).unwrap().shape;
    let sections = [section, circle(&mut model, 0.6, 3.0)];
    let refused =
        make_loft_surface_with_contacts(&mut model, &sections, &curvature(&side), &FREE, T)
            .unwrap_err()
            .to_string();
    assert!(
        refused.contains("is not on one circle about the face's axis"),
        "{refused}"
    );
}

#[test]
fn a_curvature_end_off_a_torus_equator_is_refused_by_name() {
    // The tube turned from an eighth of a turn above its outer equator: its
    // lower rim is a circle about the axis, but not an equator.
    let mut model = Model::new();
    let band = torus_band(&mut model, PI / 4.0, PI);
    let (c, s) = ((PI / 4.0).cos(), (PI / 4.0).sin());
    let sections = [
        circle(&mut model, 2.0 + 0.5 * c, 0.5 * s),
        circle(&mut model, 2.0, -1.0),
    ];
    let refused =
        make_loft_surface_with_contacts(&mut model, &sections, &curvature(&band), &FREE, T)
            .unwrap_err()
            .to_string();
    assert!(
        refused.contains("is not on one of the torus's two equators"),
        "{refused}"
    );
}

#[test]
fn a_curvature_end_on_a_sphere_off_any_one_circle_is_refused_by_name() {
    // A drum through the sphere's side, its axis passing beside the
    // centre, leaves a hole bounded by a curve on no plane, so on no
    // circle.
    let mut model = Model::new();
    let sphere = make_sphere(&mut model, Frame::WORLD, 2.0, T).unwrap().shape;
    let frame = Frame::new(Point::new(0.0, 0.0, 0.5), Direction::X, Direction::Y, T).unwrap();
    let drum = make_cylinder(&mut model, frame, 0.6, 3.0, T).unwrap().shape;
    let holed = cut(&mut model, &sphere, &drum, T).unwrap().shape;
    let face = face_where(&model, &holed, |s| matches!(s, SurfaceGeometry::Sphere(_)));
    let hole = edges_where(&model, &face, |p| (p.y.hypot(p.z - 0.5) - 0.6).abs() < 1e-6);
    let section = make_wire_welded(&mut model, &hole, 1e-6, T).unwrap().shape;
    let far = {
        let frame = Frame::new(Point::new(3.0, 0.0, 0.5), Direction::X, Direction::Y, T).unwrap();
        let circle = Circle::new(frame, 0.4, T).unwrap();
        make_edge(
            &mut model,
            CircleCurve::new(circle).into(),
            (0.0, 2.0 * PI),
            T,
        )
        .unwrap()
        .shape
    };
    let refused =
        make_loft_surface_with_contacts(&mut model, &[section, far], &curvature(&face), &FREE, T)
            .unwrap_err()
            .to_string();
    assert!(refused.contains("is not on one circle:"), "{refused}");
}

#[test]
fn a_sweep_holding_a_faces_curvature_is_refused_by_name() {
    let mut model = Model::new();
    let drum = make_cylinder(&mut model, Frame::WORLD, 1.0, 1.0, T)
        .unwrap()
        .shape;
    let side = face_where(&model, &drum, |s| matches!(s, SurfaceGeometry::Cylinder(_)));
    let section = circle(&mut model, 1.0, 1.0);
    let spine = {
        let wire = make_polygon(
            &mut model,
            &[Point::new(0.0, 0.0, 1.0), Point::new(0.0, 0.0, 2.0)],
            false,
            T,
        )
        .unwrap()
        .shape;
        explore_unique(&model, &wire, ShapeType::Edge).unwrap()[0].clone()
    };
    let refused = make_sweep_surface_with_contacts(
        &mut model,
        &section,
        &spine,
        &PipeLaw::Fixed,
        &curvature(&side),
        &FREE,
        T,
    )
    .unwrap_err()
    .to_string();
    assert!(
        refused.contains("takes tangency to a face, not curvature"),
        "{refused}"
    );
}
