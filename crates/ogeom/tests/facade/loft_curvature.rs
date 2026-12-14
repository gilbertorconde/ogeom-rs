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

/// The loft's B-spline walls.
fn walls(model: &Model, shape: &Shape) -> Vec<BSplineSurface> {
    faces_where(model, shape, |s| matches!(s, SurfaceGeometry::BSpline(_)))
        .iter()
        .map(|f| {
            let NodeData::Face(d) = model.node(f).unwrap().data() else {
                unreachable!("a face");
            };
            match model.geometry().surface(d.surface) {
                Some(SurfaceGeometry::BSpline(s)) => s.clone(),
                _ => unreachable!("a B-spline wall"),
            }
        })
        .collect()
}

/// A closed square over `[lo, hi]^2` at height `z`.
fn square(model: &mut Model, lo: f64, hi: f64, z: f64) -> Shape {
    let corners = [
        Point::new(lo, lo, z),
        Point::new(hi, lo, z),
        Point::new(hi, hi, z),
        Point::new(lo, hi, z),
    ];
    make_polygon(model, &corners, true, T).unwrap().shape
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
/// the outer equator, a quarter turn at the top) and swept `turn` about
/// the axis from the `x` axis.
fn torus_band(model: &mut Model, from: f64, to: f64, turn: f64) -> Shape {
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
    let sheet = make_revolution(model, &profile, axis, turn, T)
        .unwrap()
        .shape;
    face_where(model, &sheet, |s| matches!(s, SurfaceGeometry::Torus(_)))
}

/// [`misfit`] against the torus of [`torus_band`]. Its outward normal at
/// `p` is `p` less the nearest point of the tube's centre circle, over the
/// minor radius; it bends by 2 along the tube's meridians and, round the
/// axis, by the normal's share toward the axis over the distance from it,
/// with no twist between the two.
fn torus_misfit(skin: &BSplineSurface, at_end: bool) -> Misfit {
    let core = |p: Point| {
        let r = p.x.hypot(p.y);
        Point::new(2.0 * p.x / r, 2.0 * p.y / r, 0.0)
    };
    let normal = move |p: Point| (p - core(p)) / 0.5;
    let form = move |p: Point, a: Vector, b: Vector| {
        let r = p.x.hypot(p.y);
        let round = Vector::new(-p.y, p.x, 0.0) / r;
        let outward = Vector::new(p.x, p.y, 0.0) / r;
        let n = normal(p);
        let meridian = n.cross(round);
        -a.dot(meridian) * b.dot(meridian) / 0.5 - a.dot(round) * b.dot(round) * n.dot(outward) / r
    };
    misfit(
        skin,
        at_end,
        |p| (p - core(p)).magnitude() - 0.5,
        normal,
        form,
    )
}

#[test]
fn a_skin_continuing_a_torus_past_a_circle_about_its_axis_curves_with_its_tube() {
    let mut model = Model::new();
    let (c, s) = ((PI / 4.0).cos(), (PI / 4.0).sin());
    // The upper half's outer equator, its inner equator, and the lower rim
    // of the tube turned from an eighth of a turn up, each continued on
    // past it, down and away from the band.
    for (from, rim, below) in [
        (0.0, (2.5, 0.0), (2.2, -1.0)),
        (0.0, (1.5, 0.0), (1.8, -1.0)),
        (PI / 4.0, (2.0 + 0.5 * c, 0.5 * s), (2.6, -0.5)),
    ] {
        let band = torus_band(&mut model, from, PI, 2.0 * PI);
        let sections = [
            circle(&mut model, rim.0, rim.1),
            circle(&mut model, below.0, below.1),
        ];
        let sheet =
            make_loft_surface_with_contacts(&mut model, &sections, &curvature(&band), &FREE, T)
                .unwrap()
                .shape;
        assert_g2(&torus_misfit(&wall(&model, &sheet), false));
    }
}

#[test]
fn a_skin_continuing_a_boxs_top_from_its_square_rim_stays_flat_across_it() {
    // A section of four lines on a plane, its walls meeting at the
    // corners: each wall's second derivative across is level with the top.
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
    let sheet = make_loft_surface_with_contacts(&mut model, &sections, &curvature(&top), &FREE, T)
        .unwrap()
        .shape;
    let walls = walls(&model, &sheet);
    assert_eq!(walls.len(), 4);
    for skin in &walls {
        assert_g2(&misfit(
            skin,
            false,
            |p| p.z - 1.0,
            |_| Vector::new(0.0, 0.0, 1.0),
            |_, _, _| 0.0,
        ));
    }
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
    // The drum's side, cut by a leaning box, is bounded by an ellipse: no
    // circle at all. A circle bordering a cylinder or a cone is always
    // about its axis, so the axis check itself is not reached from a
    // cylinder; the torus's meridian reaches it.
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

#[test]
fn a_curvature_end_on_a_torus_meridian_is_refused_by_name() {
    // A quarter turn of the upper half tube is bounded at its start by a
    // meridian: a circle on the torus, but not about its axis.
    let mut model = Model::new();
    let band = torus_band(&mut model, 0.0, PI, PI / 2.0);
    let meridian = edges_where(&model, &band, |p| p.y.abs() < 1e-9 && p.x > 1.0);
    assert_eq!(meridian.len(), 1);
    let beside = {
        let frame = Frame::new(
            Point::new(2.0, -1.0, 0.0),
            Direction::new(Vector::new(0.0, -1.0, 0.0), T).unwrap(),
            Direction::X,
            T,
        )
        .unwrap();
        let circle = Circle::new(frame, 0.5, T).unwrap();
        make_edge(&mut model, CircleCurve::new(circle).into(), (0.0, PI), T)
            .unwrap()
            .shape
    };
    let sections = [meridian[0].clone(), beside];
    let refused =
        make_loft_surface_with_contacts(&mut model, &sections, &curvature(&band), &FREE, T)
            .unwrap_err()
            .to_string();
    assert!(
        refused.contains("is not on one circle about the torus's axis"),
        "{refused}"
    );
}

#[test]
fn a_curvature_end_on_a_sphere_along_two_circles_is_refused_by_name() {
    // A box over the corner x > 1, z > 1 cut from the sphere leaves a hole
    // bounded by arcs of two circles, on the planes x = 1 and z = 1.
    let mut model = Model::new();
    let sphere = make_sphere(&mut model, Frame::WORLD, 2.0, T).unwrap().shape;
    let corner = make_box(&mut model, frame_at(1.0, -3.0, 1.0), (3.0, 6.0, 3.0), T)
        .unwrap()
        .shape;
    let holed = cut(&mut model, &sphere, &corner, T).unwrap().shape;
    let face = face_where(&model, &holed, |s| matches!(s, SurfaceGeometry::Sphere(_)));
    let rim = edges_where(&model, &face, |p| p.x > 1.0 - 1e-9 && p.z > 1.0 - 1e-9);
    let section = make_wire_welded(&mut model, &rim, 1e-6, T).unwrap().shape;
    let lid = {
        let frame = Frame::new(
            Point::new(2.5, 0.0, 2.5),
            Direction::new(Vector::new(1.0, 0.0, 1.0), T).unwrap(),
            Direction::Y,
            T,
        )
        .unwrap();
        let circle = Circle::new(frame, 0.5, T).unwrap();
        // As many arcs as the hole's rim has edges, so no edge is cut.
        let count = rim.len();
        let arcs: Vec<Shape> = (0..count)
            .map(|k| {
                #[allow(clippy::cast_precision_loss, reason = "a handful of arcs")]
                let at = |k: usize| 2.0 * PI * k as f64 / count as f64;
                make_edge(
                    &mut model,
                    CircleCurve::new(circle).into(),
                    (at(k), at(k + 1)),
                    T,
                )
                .unwrap()
                .shape
            })
            .collect();
        make_wire_welded(&mut model, &arcs, 1e-9, T).unwrap().shape
    };
    let refused =
        make_loft_surface_with_contacts(&mut model, &[section, lid], &curvature(&face), &FREE, T)
            .unwrap_err()
            .to_string();
    // Each arc is a circle; the first is taken and a later one, on the
    // other circle, refused.
    assert!(refused.contains("is not on one circle:"), "{refused}");
    assert!(!refused.contains("edge 0 "), "{refused}");
}

#[test]
fn a_curvature_end_on_a_section_cut_to_match_the_others_is_refused_by_name() {
    // The sphere's whole rim against a section of two half circles: the
    // rim is cut in two to match, and the pieces keep no exact curve.
    let mut model = Model::new();
    let face = sphere_below_one(&mut model);
    let halves = [
        arc(&mut model, 1.0, 2.5, 0.0, PI),
        arc(&mut model, 1.0, 2.5, PI, 2.0 * PI),
    ];
    let upper = make_wire_welded(&mut model, &halves, 1e-9, T)
        .unwrap()
        .shape;
    let sections = [circle(&mut model, 3.0f64.sqrt(), 1.0), upper];
    let refused =
        make_loft_surface_with_contacts(&mut model, &sections, &curvature(&face), &FREE, T)
            .unwrap_err()
            .to_string();
    assert!(refused.contains("keeps no exact curve"), "{refused}");
}
