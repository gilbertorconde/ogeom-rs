//! Guided lofts held tangent, or curving, to a face along a side rail,
//! measured against closed forms.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom::algo::{
    make_box, make_cone, make_cylinder, make_edge, make_face, make_polygon, make_sphere,
    make_torus, make_wire_welded,
};
use ogeom::boolean::cut;
use ogeom::core::Tolerances;
use ogeom::geom::{
    BSplineCurve, BSplineSurface, CircleCurve, Curve, Curve3d as _, Surface as _, SurfaceGeometry,
    project_on_surface,
};
use ogeom::math::{Circle, ControlGrid, Direction, Frame, KnotVector, Point, Vector, Weighted};
use ogeom::offset::{LoftContact, LoftEnd, RailContact, make_guided_loft_surface_with_rails};
use ogeom::topo::{Model, NodeData, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();
const FREE: LoftContact = LoftContact::End(LoftEnd::Free);
const NONE: RailContact = RailContact::Free;

/// The Bezier curve through `points` as its control points, and its edge.
fn bezier(model: &mut Model, points: &[Point]) -> (BSplineCurve, Shape) {
    let degree = points.len() - 1;
    let mut knots = vec![0.0; degree + 1];
    knots.extend(vec![1.0; degree + 1]);
    let curve =
        BSplineCurve::new(KnotVector::new(knots, degree).unwrap(), points.to_vec(), T).unwrap();
    let edge = make_edge(model, Curve::BSpline(curve.clone()), (0.0, 1.0), T)
        .unwrap()
        .shape;
    (curve, edge)
}

/// The quadratic Bezier through `a` and `c` that passes through the
/// middle of the two pushed out by `bulge` at its own middle.
fn bulging(model: &mut Model, a: Point, c: Point, bulge: Vector) -> (BSplineCurve, Shape) {
    let middle = a + (c - a) * 0.5 + bulge * 2.0;
    bezier(model, &[a, middle, c])
}

/// The world frame moved to `origin`.
fn at(origin: Point) -> Frame {
    Frame::new(origin, Direction::Z, Direction::X, T).unwrap()
}

fn tangent(face: &Shape) -> RailContact {
    RailContact::Tangent(face.clone())
}

fn curvature(face: &Shape) -> RailContact {
    RailContact::Curvature(face.clone())
}

/// The faces of `shape` whose surface `pick` accepts, exactly one.
fn face_where(model: &Model, shape: &Shape, pick: impl Fn(&SurfaceGeometry) -> bool) -> Shape {
    let found: Vec<Shape> = explore_unique(model, shape, ShapeType::Face)
        .unwrap()
        .into_iter()
        .filter(|f| {
            let NodeData::Face(d) = model.node(f).unwrap().data() else {
                return false;
            };
            pick(model.geometry().surface(d.surface).unwrap())
        })
        .collect();
    assert_eq!(found.len(), 1, "one face picked");
    found.into_iter().next().unwrap()
}

/// The plane face of `shape` through `p` with normal `n` (either way).
fn plane_face(model: &Model, shape: &Shape, p: Point, n: Vector) -> Shape {
    face_where(model, shape, |s| match s {
        SurfaceGeometry::Plane(plane) => {
            let plane = plane.plane();
            plane.distance_to(p) < 1e-12 && plane.normal().vector().cross(n).magnitude() < 1e-12
        }
        _ => false,
    })
}

/// The loft's B-spline walls.
fn walls(model: &Model, shape: &Shape) -> Vec<BSplineSurface> {
    explore_unique(model, shape, ShapeType::Face)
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
        .collect()
}

/// How far `curve`'s points stray from the nearest of `walls`.
fn off(walls: &[BSplineSurface], curve: &BSplineCurve) -> f64 {
    (0..=48)
        .map(|i| {
            let p = curve.point_at(f64::from(i) / 48.0, T).unwrap();
            walls
                .iter()
                .map(|w| {
                    project_on_surface(&SurfaceGeometry::BSpline(w.clone()), p, 24, T)
                        .unwrap()
                        .distance
                })
                .fold(f64::INFINITY, f64::min)
        })
        .fold(0.0, f64::max)
}

/// A point of the skin along a rail: the point, the slope across the
/// rail (along the sections), the skin's unit normal, and its normal
/// curvature across the rail, `n . S_uu / |S_u|^2`.
struct Read {
    p: Point,
    su: Vector,
    n: Vector,
    bend: f64,
}

/// The skin read at 97 points along its first (`last` false) or last
/// rail, the sections crossing it at the first and the last only.
fn along(skin: &BSplineSurface, last: bool) -> Vec<Read> {
    let ((u0, u1), (v0, v1)) = skin.domain();
    let u = if last { u1 } else { u0 };
    (0..=96)
        .map(|i| {
            let v = v0 + (v1 - v0) * f64::from(i) / 96.0;
            let p = skin.point_at(u, v, T).unwrap();
            let (su, sv) = skin.d1_at(u, v, T).unwrap();
            let (suu, _, _) = skin.d2_at(u, v, T).unwrap();
            let n = su.cross(sv);
            let n = n / n.magnitude();
            Read {
                p,
                su,
                n,
                bend: n.dot(suu) / su.dot(su),
            }
        })
        .collect()
}

/// The largest angle between the skin's normal and the face's, `face`
/// at each point, either way, along the rail.
fn worst_lean(reads: &[Read], face: impl Fn(Point) -> Vector) -> f64 {
    reads
        .iter()
        .map(|r| {
            let f = face(r.p);
            r.n.cross(f).magnitude().atan2(r.n.dot(f).abs())
        })
        .fold(0.0, f64::max)
}

/// A plate's top face at `z = 0` over `x` in `[-1, 0]`, its material
/// toward `-x` from its edge on `x = 0`; and a wall's face on `x = 3`
/// over `z` in `[1, 3]`, its material above its edge at `z = 1`. Both
/// run over `y` in `[0, 2]`.
fn plate_and_wall(model: &mut Model) -> (Shape, Shape) {
    let plate = make_box(model, at(Point::new(-1.0, 0.0, -1.0)), (1.0, 2.0, 1.0), T)
        .unwrap()
        .shape;
    let wall = make_box(model, at(Point::new(3.0, 0.0, 1.0)), (1.0, 2.0, 2.0), T)
        .unwrap()
        .shape;
    (
        plane_face(model, &plate, Point::ORIGIN, Vector::Z),
        plane_face(model, &wall, Point::new(3.0, 0.0, 1.0), Vector::X),
    )
}

/// A quartic section at `y` from the plate's edge to the wall's: it
/// leaves `(0, y, 0)` along `+x` with its first three control points
/// level (so it leaves curving in the plate's plane) and reaches
/// `(3, y, 1)` rising along `+z`, `a` and `b` its legs.
fn hung(y: f64, a: f64, b: f64, rise: f64) -> [Point; 5] {
    [
        Point::new(0.0, y, 0.0),
        Point::new(a, y, rise),
        Point::new(2.0 * a, y, rise * 2.0),
        Point::new(3.0, y, 1.0 - b),
        Point::new(3.0, y, 1.0),
    ]
}

/// The skin hung between the plate and the wall: two sections at
/// `y = 0.5` and `y = 1.5`, the rails along the plate's and the wall's
/// edges, and a guide between them bulging off both faces, the first
/// section's legs leaning `rise` off the plate. Returns the skin, the
/// curves of the sections and guides, and whatever the loft refused.
#[allow(clippy::type_complexity)]
fn hang(
    rails: impl Fn(&Shape, &Shape) -> [RailContact; 2],
    rise: f64,
) -> Result<(BSplineSurface, Vec<BSplineCurve>), String> {
    hang_reaching(rails, rise, 1.0)
}

/// [`hang`] with the sections' last legs `b` times `reach`: from below
/// the wall's edge where `reach` is positive, from above it, inside the
/// wall's face, where it is negative.
#[allow(clippy::type_complexity)]
fn hang_reaching(
    rails: impl Fn(&Shape, &Shape) -> [RailContact; 2],
    rise: f64,
    reach: f64,
) -> Result<(BSplineSurface, Vec<BSplineCurve>), String> {
    let mut model = Model::new();
    let (plate, wall) = plate_and_wall(&mut model);
    let first = hung(0.5, 0.6, 0.8 * reach, rise);
    let last = hung(1.5, 0.9, 0.5 * reach, 0.0);
    let (s0, e0) = bezier(&mut model, &first);
    let (s1, e1) = bezier(&mut model, &last);
    let (g0, r0) = bezier(&mut model, &[first[0], last[0]]);
    let (g1, r1) = bezier(&mut model, &[first[4], last[4]]);
    let (g2, r2) = bulging(
        &mut model,
        s0.point_at(0.5, T).unwrap(),
        s1.point_at(0.5, T).unwrap(),
        Vector::new(0.3, 0.0, 0.4),
    );
    let [a, b] = rails(&plate, &wall);
    let sheet = make_guided_loft_surface_with_rails(
        &mut model,
        &[e0, e1],
        &[r0, r2, r1],
        &FREE,
        &FREE,
        [&a, &b],
        T,
    )
    .map_err(|e| e.to_string())?
    .shape;
    let skins = walls(&model, &sheet);
    assert_eq!(skins.len(), 1);
    Ok((skins[0].clone(), vec![s0, s1, g0, g1, g2]))
}

/// The sections and guides lie on the skin.
fn follows(skin: &BSplineSurface, curves: &[BSplineCurve]) {
    for curve in curves {
        let d = off(core::slice::from_ref(skin), curve);
        assert!(d <= 1e-6, "a section or guide strays {d:.3e} off the skin");
    }
}

#[test]
fn a_skin_hung_between_a_plate_and_a_wall_is_tangent_to_both_along_its_rails() {
    let (skin, curves) = hang(|p, w| [tangent(p), tangent(w)], 0.0).unwrap();
    follows(&skin, &curves);
    let first = along(&skin, false);
    let last = along(&skin, true);
    let lean = (
        worst_lean(&first, |_| Vector::Z),
        worst_lean(&last, |_| Vector::X),
    );
    assert!(lean.0 <= 1e-9 && lean.1 <= 1e-9, "{lean:?}");
    // Away from the plate's material, into the wall's.
    assert!(first.iter().all(|r| r.su.x > 0.0) && last.iter().all(|r| r.su.z > 0.0));

    // The same skin with free rails: the bulging guide's departure turns
    // its normal off the faces' between the sections.
    let (free, _) = hang(|_, _| [NONE, NONE], 0.0).unwrap();
    let lean = (
        worst_lean(&along(&free, false), |_| Vector::Z),
        worst_lean(&along(&free, true), |_| Vector::X),
    );
    assert!(lean.0 > 1e-3 && lean.1 > 1e-3, "{lean:?}");
}

#[test]
fn a_skin_curving_with_a_plate_holds_its_normal_curvature_naught_along_the_rail() {
    let (skin, curves) = hang(|p, w| [curvature(p), tangent(w)], 0.0).unwrap();
    follows(&skin, &curves);
    let first = along(&skin, false);
    assert!(worst_lean(&first, |_| Vector::Z) <= 1e-9);
    let bend = first.iter().map(|r| r.bend.abs()).fold(0.0, f64::max);
    assert!(bend <= 1e-9, "{bend:.3e}");

    // Tangent only: the sections leave level to second order, but between
    // them the skin curves off the plate.
    let (tangent_only, _) = hang(|p, w| [tangent(p), tangent(w)], 0.0).unwrap();
    let bend = along(&tangent_only, false)
        .iter()
        .map(|r| r.bend.abs())
        .fold(0.0, f64::max);
    assert!(bend > 1e-3, "{bend:.3e}");
}

/// A circular arc of radius `radius` about `centre` in the plane square
/// to `normal`, from angle `from` to `to` measured from `x`.
fn arc(
    model: &mut Model,
    centre: Point,
    normal: Direction,
    x: Direction,
    radius: f64,
    (from, to): (f64, f64),
) -> (BSplineCurve, Shape) {
    let frame = Frame::new(centre, normal, x, T).unwrap();
    let circle = Circle::new(frame, radius, T).unwrap();
    let edge = make_edge(model, CircleCurve::new(circle).into(), (from, to), T)
        .unwrap()
        .shape;
    let curve = Curve::Circle(CircleCurve::new(circle))
        .to_bspline_over((from, to), T)
        .unwrap();
    (curve, edge)
}

/// The face of `solid` on `pick`'s surface, the solid cut to `x >= 0`.
fn halved(model: &mut Model, solid: &Shape, pick: impl Fn(&SurfaceGeometry) -> bool) -> Shape {
    let knife = make_box(model, at(Point::new(-3.0, -3.0, -3.0)), (3.0, 6.0, 6.0), T)
        .unwrap()
        .shape;
    let half = cut(model, solid, &knife, T).unwrap().shape;
    face_where(model, &half, pick)
}

#[test]
fn a_skin_rolling_off_a_half_cylinder_along_a_ruling_holds_its_radial_normal() {
    // The unit drum about `z`, cut to `x >= 0`: its side's edge on the
    // ruling `(0, 1, z)` with its material toward `+x`. Sections leave the
    // ruling along `-x`, round the axis, at `z = 0.5` and `z = 1.5`.
    let build = |rail: bool| {
        let mut model = Model::new();
        let drum = make_cylinder(&mut model, Frame::WORLD, 1.0, 2.0, T)
            .unwrap()
            .shape;
        let side = halved(&mut model, &drum, |s| {
            matches!(s, SurfaceGeometry::Cylinder(_))
        });
        let section = |z: f64, lift: f64| {
            [
                Point::new(0.0, 1.0, z),
                Point::new(-1.0, 1.0, z),
                Point::new(-2.0, 1.5 + lift, z + lift),
                Point::new(-3.0, 2.0, z),
            ]
        };
        let (s0, e0) = bezier(&mut model, &section(0.5, 0.0));
        let (s1, e1) = bezier(&mut model, &section(1.5, 0.4));
        let (g0, r0) = bezier(
            &mut model,
            &[Point::new(0.0, 1.0, 0.5), Point::new(0.0, 1.0, 1.5)],
        );
        let (g1, r1) = bezier(
            &mut model,
            &[Point::new(-3.0, 2.0, 0.5), Point::new(-3.0, 2.0, 1.5)],
        );
        let (g2, r2) = bulging(
            &mut model,
            s0.point_at(0.5, T).unwrap(),
            s1.point_at(0.5, T).unwrap(),
            Vector::new(0.2, 0.4, 0.0),
        );
        let condition = if rail { tangent(&side) } else { NONE };
        let sheet = make_guided_loft_surface_with_rails(
            &mut model,
            &[e0, e1],
            &[r0, r2, r1],
            &FREE,
            &FREE,
            [&condition, &NONE],
            T,
        )
        .unwrap()
        .shape;
        let skin = walls(&model, &sheet)[0].clone();
        (skin, vec![s0, s1, g0, g1, g2])
    };
    let radial = |p: Point| Vector::new(p.x, p.y, 0.0);
    let (skin, curves) = build(true);
    follows(&skin, &curves);
    let reads = along(&skin, false);
    let lean = worst_lean(&reads, radial);
    assert!(lean <= 1e-9, "{lean:.3e}");
    assert!(reads.iter().all(|r| r.su.x < 0.0), "away from the material");
    let (free, _) = build(false);
    let lean = worst_lean(&along(&free, false), radial);
    assert!(lean > 1e-3, "{lean:.3e}");
}

#[test]
fn a_skin_rolling_off_a_hemisphere_along_a_meridian_holds_its_radial_normal() {
    // The unit ball cut to `x >= 0`: its rim the great circle on `x = 0`,
    // its material toward `+x`. Sections leave the rim along `-x` at the
    // arc's ends, a quarter turn apart about `x`.
    let build = |rail: &dyn Fn(&Shape) -> RailContact| {
        let mut model = Model::new();
        let ball = make_sphere(&mut model, Frame::WORLD, 1.0, T).unwrap().shape;
        let half = halved(&mut model, &ball, |s| {
            matches!(s, SurfaceGeometry::Sphere(_))
        });
        let quarter = core::f64::consts::FRAC_PI_4;
        let (g0, r0) = arc(
            &mut model,
            Point::ORIGIN,
            Direction::X,
            Direction::Y,
            1.0,
            (-quarter, quarter),
        );
        let (g1, r1) = arc(
            &mut model,
            Point::new(-3.0, 0.0, 0.0),
            Direction::X,
            Direction::Y,
            1.0,
            (-quarter, quarter),
        );
        let section = |p: Point, lift: f64| {
            [
                p,
                p + Vector::new(-1.0, 0.0, 0.0),
                p + Vector::new(-2.0, lift, 0.5 * lift),
                p + Vector::new(-3.0, 0.0, 0.0),
            ]
        };
        let (a, b) = (g0.point_at(0.0, T).unwrap(), g0.point_at(1.0, T).unwrap());
        let (s0, e0) = bezier(&mut model, &section(a, 0.0));
        let (s1, e1) = bezier(&mut model, &section(b, 0.3));
        let (g2, r2) = bulging(
            &mut model,
            s0.point_at(0.5, T).unwrap(),
            s1.point_at(0.5, T).unwrap(),
            Vector::new(0.2, 0.3, 0.0),
        );
        let condition = rail(&half);
        let sheet = make_guided_loft_surface_with_rails(
            &mut model,
            &[e0, e1],
            &[r0, r2, r1],
            &FREE,
            &FREE,
            [&condition, &NONE],
            T,
        )
        .map_err(|e| e.to_string())?
        .shape;
        let skin = walls(&model, &sheet)[0].clone();
        Ok::<_, String>((skin, vec![s0, s1, g0, g1, g2]))
    };
    let radial = |p: Point| p - Point::ORIGIN;
    let (skin, curves) = build(&tangent).unwrap();
    follows(&skin, &curves);
    let reads = along(&skin, false);
    let lean = worst_lean(&reads, radial);
    assert!(lean <= 1e-9, "{lean:.3e}");
    assert!(reads.iter().all(|r| r.su.x < 0.0), "away from the material");
    let (free, _) = build(&|_| NONE).unwrap();
    let lean = worst_lean(&along(&free, false), radial);
    assert!(lean > 1e-3, "{lean:.3e}");
    // The sphere curves across the rail every way: curvature is refused.
    let message = build(&curvature).expect_err("refused");
    assert!(
        message.contains("is to hold the curvature of a sphere"),
        "{message}"
    );
}

#[test]
fn rails_the_construction_cannot_hold_are_refused_by_name() {
    let refused = |rails: &dyn Fn(&Shape, &Shape) -> [RailContact; 2], rise: f64, words: &str| {
        let message = hang(rails, rise).expect_err("refused");
        assert!(message.contains(words), "{message}");
    };
    // A section leaving the plate a little upward, off its plane.
    refused(
        &|p, w| [tangent(p), tangent(w)],
        0.05,
        "does not cross guide 0 with its slope along the face's tangent plane",
    );
    // The plate's face given for the wall's rail: the guide is not on it.
    refused(&|p, _| [NONE, tangent(p)], 0.0, "the last guide strays");
}

#[test]
fn sections_crossing_a_rail_into_its_faces_material_are_refused_by_name() {
    // Reaching the wall's edge from above, inside the wall's face.
    let message = hang_reaching(|_, w| [NONE, tangent(w)], 0.0, -1.0).expect_err("refused");
    assert!(
        message.contains("reaches the last guide from inside the face's material"),
        "{message}"
    );
    // Leaving the half drum's ruling along `+x`, into its material.
    let mut model = Model::new();
    let drum = make_cylinder(&mut model, Frame::WORLD, 1.0, 2.0, T)
        .unwrap()
        .shape;
    let side = halved(&mut model, &drum, |s| {
        matches!(s, SurfaceGeometry::Cylinder(_))
    });
    let section = |z: f64| {
        [
            Point::new(0.0, 1.0, z),
            Point::new(1.0, 1.0, z),
            Point::new(2.0, 1.5, z),
            Point::new(3.0, 2.0, z),
        ]
    };
    let (_, e0) = bezier(&mut model, &section(0.5));
    let (_, e1) = bezier(&mut model, &section(1.5));
    let (_, r0) = bezier(
        &mut model,
        &[Point::new(0.0, 1.0, 0.5), Point::new(0.0, 1.0, 1.5)],
    );
    let (_, r1) = bezier(
        &mut model,
        &[Point::new(3.0, 2.0, 0.5), Point::new(3.0, 2.0, 1.5)],
    );
    let message = make_guided_loft_surface_with_rails(
        &mut model,
        &[e0, e1],
        &[r0, r1],
        &FREE,
        &FREE,
        [&tangent(&side), &NONE],
        T,
    )
    .expect_err("refused")
    .to_string();
    assert!(
        message.contains("leaves the first guide into the face's material"),
        "{message}"
    );
}

#[test]
fn rails_off_a_side_with_end_conditions_or_on_a_torus_are_refused_by_name() {
    let mut model = Model::new();
    let (plate, _) = plate_and_wall(&mut model);
    let ring = make_torus(&mut model, Frame::WORLD, 2.0, 0.5, T)
        .unwrap()
        .shape;
    let ring = face_where(&model, &ring, |s| matches!(s, SurfaceGeometry::Torus(_)));
    let first = hung(0.5, 0.6, 0.8, 0.0);
    let last = hung(1.5, 0.9, 0.5, 0.0);
    let (s0, e0) = bezier(&mut model, &first);
    let (s1, e1) = bezier(&mut model, &last);
    let (_, r0) = bezier(&mut model, &[first[0], last[0]]);
    let (_, r1) = bezier(&mut model, &[first[4], last[4]]);
    let (_, r2) = bulging(
        &mut model,
        s0.point_at(0.5, T).unwrap(),
        s1.point_at(0.5, T).unwrap(),
        Vector::new(0.3, 0.0, 0.4),
    );
    // A free-form face: the plate's top as a flat B-spline patch.
    let patch = BSplineSurface::new(
        KnotVector::clamped_uniform(1, 2).unwrap(),
        KnotVector::clamped_uniform(1, 2).unwrap(),
        &ControlGrid::new(
            vec![
                Point::new(-1.0, 0.0, 0.0),
                Point::new(-1.0, 2.0, 0.0),
                Point::new(0.0, 0.0, 0.0),
                Point::new(0.0, 2.0, 0.0),
            ],
            2,
            2,
        )
        .unwrap(),
        T,
    )
    .unwrap();
    let outline = make_polygon(
        &mut model,
        &[
            Point::new(-1.0, 0.0, 0.0),
            Point::new(0.0, 0.0, 0.0),
            Point::new(0.0, 2.0, 0.0),
            Point::new(-1.0, 2.0, 0.0),
        ],
        true,
        T,
    )
    .unwrap()
    .shape;
    let free_form = make_face(&mut model, SurfaceGeometry::BSpline(patch), &[outline], T)
        .unwrap()
        .shape;
    let sections = [e0, e1];
    let mut refused = |guides: &[Shape], start: &LoftContact, rail: &RailContact, words: &str| {
        let message = make_guided_loft_surface_with_rails(
            &mut model,
            &sections,
            guides,
            start,
            &FREE,
            [rail, &NONE],
            T,
        )
        .expect_err("refused")
        .to_string();
        assert!(message.contains(words), "{message}");
    };
    // The first guide crosses the sections inside them.
    refused(
        &[r2.clone(), r1.clone()],
        &FREE,
        &tangent(&plate),
        "no guide runs there",
    );
    refused(
        &[r0.clone(), r2.clone(), r1.clone()],
        &LoftContact::End(LoftEnd::Normal(1.0)),
        &tangent(&plate),
        "both an end condition and a rail condition",
    );
    refused(
        &[r0.clone(), r2.clone(), r1.clone()],
        &FREE,
        &tangent(&ring),
        "is on a torus",
    );
    refused(&[], &FREE, &tangent(&plate), "needs guides");
    refused(
        &[r0, r2, r1],
        &FREE,
        &tangent(&free_form),
        "is on a face that is not a plane, cylinder, cone or sphere",
    );
}

#[test]
fn rails_along_closed_sections_or_off_a_cylinders_rulings_with_curvature_are_refused() {
    // Closed sections: two circles about `z` and two straight guides.
    let mut model = Model::new();
    let (plate, _) = plate_and_wall(&mut model);
    let circle = |model: &mut Model, z: f64| {
        let frame = Frame::new(Point::new(0.0, 0.0, z), Direction::Z, Direction::X, T).unwrap();
        let circle = Circle::new(frame, 1.0, T).unwrap();
        make_edge(
            model,
            CircleCurve::new(circle).into(),
            (0.0, 2.0 * core::f64::consts::PI),
            T,
        )
        .unwrap()
        .shape
    };
    let sections = [circle(&mut model, 0.0), circle(&mut model, 1.0)];
    let (_, a) = bezier(
        &mut model,
        &[Point::new(1.0, 0.0, 0.0), Point::new(1.0, 0.0, 1.0)],
    );
    let (_, b) = bezier(
        &mut model,
        &[Point::new(-1.0, 0.0, 0.0), Point::new(-1.0, 0.0, 1.0)],
    );
    let message = make_guided_loft_surface_with_rails(
        &mut model,
        &sections,
        &[a, b],
        &FREE,
        &FREE,
        [&tangent(&plate), &NONE],
        T,
    )
    .expect_err("refused")
    .to_string();
    assert!(message.contains("has no side rails"), "{message}");

    // Curvature off the half drum's ruling, which the sections cross round
    // the axis, where the drum curves.
    let mut model = Model::new();
    let drum = make_cylinder(&mut model, Frame::WORLD, 1.0, 2.0, T)
        .unwrap()
        .shape;
    let side = halved(&mut model, &drum, |s| {
        matches!(s, SurfaceGeometry::Cylinder(_))
    });
    let section = |z: f64| {
        [
            Point::new(0.0, 1.0, z),
            Point::new(-1.0, 1.0, z),
            Point::new(-2.0, 1.5, z),
            Point::new(-3.0, 2.0, z),
        ]
    };
    let (_, e0) = bezier(&mut model, &section(0.5));
    let (_, e1) = bezier(&mut model, &section(1.5));
    let (_, r0) = bezier(
        &mut model,
        &[Point::new(0.0, 1.0, 0.5), Point::new(0.0, 1.0, 1.5)],
    );
    let (_, r1) = bezier(
        &mut model,
        &[Point::new(-3.0, 2.0, 0.5), Point::new(-3.0, 2.0, 1.5)],
    );
    let message = make_guided_loft_surface_with_rails(
        &mut model,
        &[e0, e1],
        &[r0, r1],
        &FREE,
        &FREE,
        [&curvature(&side), &NONE],
        T,
    )
    .expect_err("refused")
    .to_string();
    assert!(
        message.contains("along the face's axis or ruling"),
        "{message}"
    );
}

/// The side of a face of revolution about `z` whose top rim is the circle
/// of `radius` at `height`, its meridian rising there at `rise` (`dr/dz`):
/// a cylinder (`rise` naught) or a cone widening upward.
fn rimmed(model: &mut Model, rise: f64) -> (Shape, f64, f64) {
    if rise == 0.0 {
        let drum = make_cylinder(model, Frame::WORLD, 1.0, 2.0, T)
            .unwrap()
            .shape;
        let side = face_where(model, &drum, |s| matches!(s, SurfaceGeometry::Cylinder(_)));
        (side, 1.0, 2.0)
    } else {
        let cone = make_cone(model, Frame::WORLD, 1.0, 1.0 + rise, 1.0, T)
            .unwrap()
            .shape;
        let side = face_where(model, &cone, |s| matches!(s, SurfaceGeometry::Cone(_)));
        (side, 1.0 + rise, 1.0)
    }
}

/// A skin leaving a face of revolution's top rim (see [`rimmed`]) along
/// its meridians: two sections in the half planes at angles 0.3 and 1.2
/// about `z`, each a cubic whose first three control points lie on the
/// ruling up from the rim (so it leaves along the ruling and curves along
/// it), out to radius `radius + 1.5` two higher; the rails the rim's arc
/// between them and the matching arc there, and a guide between them
/// bulging out and up. The first rail is held to `rail(face)`.
fn off_rim(
    rise: f64,
    rail: impl Fn(&Shape) -> RailContact,
) -> Result<(BSplineSurface, Vec<BSplineCurve>), String> {
    off_rim_slanting(rise, 0.0, rail)
}

/// [`off_rim`] with the sections leaving the rim `slant` round the axis
/// for each unit up the ruling, still in the face's tangent plane.
fn off_rim_slanting(
    rise: f64,
    slant: f64,
    rail: impl Fn(&Shape) -> RailContact,
) -> Result<(BSplineSurface, Vec<BSplineCurve>), String> {
    let mut model = Model::new();
    let (face, radius, height) = rimmed(&mut model, rise);
    let (from, to) = (0.3_f64, 1.2_f64);
    let section = |angle: f64| {
        let (s, c) = angle.sin_cos();
        let out = Vector::new(c, s, 0.0);
        let rim = Point::new(0.0, 0.0, height) + out * radius;
        let up = out * rise + Vector::Z + Vector::new(-s, c, 0.0) * slant;
        [
            rim,
            rim + up * 0.4,
            rim + up * 0.8,
            Point::new(0.0, 0.0, height + 2.0) + out * (radius + 1.5),
        ]
    };
    let (s0, e0) = bezier(&mut model, &section(from));
    let (s1, e1) = bezier(&mut model, &section(to));
    let (g0, r0) = arc(
        &mut model,
        Point::new(0.0, 0.0, height),
        Direction::Z,
        Direction::X,
        radius,
        (from, to),
    );
    let (g1, r1) = arc(
        &mut model,
        Point::new(0.0, 0.0, height + 2.0),
        Direction::Z,
        Direction::X,
        radius + 1.5,
        (from, to),
    );
    let middle = f64::midpoint(from, to);
    let (s, c) = middle.sin_cos();
    let (g2, r2) = bulging(
        &mut model,
        s0.point_at(0.5, T).unwrap(),
        s1.point_at(0.5, T).unwrap(),
        Vector::new(0.3 * c, 0.3 * s, 0.2),
    );
    let sheet = make_guided_loft_surface_with_rails(
        &mut model,
        &[e0, e1],
        &[r0, r2, r1],
        &FREE,
        &FREE,
        [&rail(&face), &NONE],
        T,
    )
    .map_err(|e| e.to_string())?
    .shape;
    let skins = walls(&model, &sheet);
    assert_eq!(skins.len(), 1);
    Ok((skins[0].clone(), vec![s0, s1, g0, g1, g2]))
}

/// The unit outward normal of a face of revolution about `z` at `p`, its
/// meridian rising at `rise` (`dr/dz`): `(r_hat, -rise)` normalised.
fn revolved_normal(p: Point, rise: f64) -> Vector {
    let r = p.x.hypot(p.y);
    let n = Vector::new(p.x / r, p.y / r, -rise);
    n / n.magnitude()
}

#[test]
fn a_skin_leaving_a_cylinders_or_cones_rim_along_its_rulings_holds_its_curvature_along_the_rail() {
    // The cylinder and the cone do not curve along their rulings, so a
    // skin leaving the rim along them and curving with the face has normal
    // curvature across the rail naught at every point, its normal the
    // face's. Tangent only, the bulging guide bends it between the
    // sections; free, its normal leaves the face's too.
    for rise in [0.0, 1.0] {
        let (skin, curves) = off_rim(rise, curvature).unwrap();
        follows(&skin, &curves);
        let reads = along(&skin, false);
        let lean = worst_lean(&reads, |p| revolved_normal(p, rise));
        assert!(lean <= 1e-9, "rise {rise}: {lean:.3e}");
        for r in &reads {
            let up = revolved_normal(r.p, rise).cross(Vector::new(-r.p.y, r.p.x, 0.0));
            assert!(r.su.dot(up) * up.z.signum() > 0.0, "{:?}", r.su);
        }
        let bend = reads.iter().map(|r| r.bend.abs()).fold(0.0, f64::max);
        assert!(bend <= 1e-9, "rise {rise}: {bend:.3e}");

        let (tangent_only, _) = off_rim(rise, tangent).unwrap();
        let reads = along(&tangent_only, false);
        let lean = worst_lean(&reads, |p| revolved_normal(p, rise));
        assert!(lean <= 1e-9, "rise {rise}: {lean:.3e}");
        let bend = reads.iter().map(|r| r.bend.abs()).fold(0.0, f64::max);
        assert!(bend > 1e-3, "rise {rise}: {bend:.3e}");

        let (free, _) = off_rim(rise, |_| NONE).unwrap();
        let lean = worst_lean(&along(&free, false), |p| revolved_normal(p, rise));
        assert!(lean > 1e-3, "rise {rise}: {lean:.3e}");
    }
}

#[test]
fn a_skin_leaving_a_cones_rim_round_its_axis_holds_its_normal_along_the_rail() {
    // The sections leave the cone's rim slanting round the axis as well as
    // up the ruling, still in its tangent plane, so the slope row carries
    // the field round the axis too.
    let rise = 1.0;
    let (skin, curves) = off_rim_slanting(rise, 0.5, tangent).unwrap();
    follows(&skin, &curves);
    let lean = worst_lean(&along(&skin, false), |p| revolved_normal(p, rise));
    assert!(lean <= 1e-9, "{lean:.3e}");
    let (free, _) = off_rim_slanting(rise, 0.5, |_| NONE).unwrap();
    let lean = worst_lean(&along(&free, false), |p| revolved_normal(p, rise));
    assert!(lean > 1e-3, "{lean:.3e}");
}

/// A rational quadratic Bezier from `a` to `c` with control `b`, its
/// middle weight `w`, and its edge.
fn conic(model: &mut Model, [a, b, c]: [Point; 3], w: f64) -> (BSplineCurve, Shape) {
    let knots = KnotVector::new(vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0], 2).unwrap();
    let control = vec![
        Weighted::new(a, 1.0, T).unwrap(),
        Weighted::new(b, w, T).unwrap(),
        Weighted::new(c, 1.0, T).unwrap(),
    ];
    let curve = BSplineCurve::rational(knots, control).unwrap();
    let edge = make_edge(model, Curve::BSpline(curve.clone()), (0.0, 1.0), T)
        .unwrap()
        .shape;
    (curve, edge)
}

#[test]
fn rational_sections_hung_between_a_plate_and_a_wall_hold_both_tangents() {
    // Conic sections, leaving the plate along `+x` and reaching the wall
    // rising: their weights move along them, so each section's slope has a
    // weight part at the rails as well as a direction.
    let build = |held: bool| {
        let mut model = Model::new();
        let (plate, wall) = plate_and_wall(&mut model);
        let corner = |y: f64| {
            [
                Point::new(0.0, y, 0.0),
                Point::new(3.0, y, 0.0),
                Point::new(3.0, y, 1.0),
            ]
        };
        let (s0, e0) = conic(&mut model, corner(0.5), 0.6);
        let (s1, e1) = conic(&mut model, corner(1.5), 1.7);
        let (g0, r0) = bezier(
            &mut model,
            &[Point::new(0.0, 0.5, 0.0), Point::new(0.0, 1.5, 0.0)],
        );
        let (g1, r1) = bezier(
            &mut model,
            &[Point::new(3.0, 0.5, 1.0), Point::new(3.0, 1.5, 1.0)],
        );
        let (g2, r2) = bulging(
            &mut model,
            s0.point_at(0.5, T).unwrap(),
            s1.point_at(0.5, T).unwrap(),
            Vector::new(0.3, 0.0, 0.4),
        );
        let pick = |face: &Shape| if held { tangent(face) } else { NONE };
        let sheet = make_guided_loft_surface_with_rails(
            &mut model,
            &[e0, e1],
            &[r0, r2, r1],
            &FREE,
            &FREE,
            [&pick(&plate), &pick(&wall)],
            T,
        )
        .unwrap()
        .shape;
        let skin = walls(&model, &sheet)[0].clone();
        (skin, vec![s0, s1, g0, g1, g2])
    };
    let (skin, curves) = build(true);
    follows(&skin, &curves);
    let lean = (
        worst_lean(&along(&skin, false), |_| Vector::Z),
        worst_lean(&along(&skin, true), |_| Vector::X),
    );
    assert!(lean.0 <= 1e-9 && lean.1 <= 1e-9, "{lean:?}");
    let (free, _) = build(false);
    let lean = (
        worst_lean(&along(&free, false), |_| Vector::Z),
        worst_lean(&along(&free, true), |_| Vector::X),
    );
    assert!(lean.0 > 1e-3 && lean.1 > 1e-3, "{lean:?}");
}

#[test]
fn walls_of_two_edge_sections_hold_their_outer_rails_on_the_plate_and_the_wall() {
    // Sections of two edges each, the first leaving the plate along `+x`,
    // the second reaching the wall rising; a guide through the corner where
    // they meet and one bulging inside each edge. The first edge's wall
    // holds the plate along its first side, the second edge's the wall
    // along its last.
    let build = |held: bool| {
        let mut model = Model::new();
        let (plate, wall) = plate_and_wall(&mut model);
        let section = |model: &mut Model, y: f64, a: f64, h: f64, b: f64| {
            let corner = Point::new(1.5, y, h);
            let (first, e0) = bezier(
                model,
                &[Point::new(0.0, y, 0.0), Point::new(a, y, 0.0), corner],
            );
            let (second, e1) = bezier(
                model,
                &[
                    corner,
                    Point::new(2.2, y, h + 0.1),
                    Point::new(3.0, y, 1.0 - b),
                    Point::new(3.0, y, 1.0),
                ],
            );
            let wire = make_wire_welded(model, &[e0, e1], 1e-9, T).unwrap().shape;
            (first, second, wire)
        };
        let (a0, b0, w0) = section(&mut model, 0.5, 0.7, 0.3, 0.6);
        let (a1, b1, w1) = section(&mut model, 1.5, 0.5, 0.2, 0.4);
        let line = |model: &mut Model, p: Point, q: Point| bezier(model, &[p, q]);
        let (g0, r0) = line(
            &mut model,
            Point::new(0.0, 0.5, 0.0),
            Point::new(0.0, 1.5, 0.0),
        );
        let (gc, rc) = line(
            &mut model,
            Point::new(1.5, 0.5, 0.3),
            Point::new(1.5, 1.5, 0.2),
        );
        let (g1, r1) = line(
            &mut model,
            Point::new(3.0, 0.5, 1.0),
            Point::new(3.0, 1.5, 1.0),
        );
        let (ga, ra) = bulging(
            &mut model,
            a0.point_at(0.5, T).unwrap(),
            a1.point_at(0.5, T).unwrap(),
            Vector::new(0.1, 0.0, 0.3),
        );
        let (gb, rb) = bulging(
            &mut model,
            b0.point_at(0.5, T).unwrap(),
            b1.point_at(0.5, T).unwrap(),
            Vector::new(0.3, 0.0, 0.1),
        );
        let pick = |face: &Shape| if held { tangent(face) } else { NONE };
        let sheet = make_guided_loft_surface_with_rails(
            &mut model,
            &[w0, w1],
            &[r0, ra, rc, rb, r1],
            &FREE,
            &FREE,
            [&pick(&plate), &pick(&wall)],
            T,
        )
        .unwrap()
        .shape;
        let skins = walls(&model, &sheet);
        assert_eq!(skins.len(), 2);
        let starts_at = |skin: &BSplineSurface, x: f64| {
            let ((u0, _), (v0, _)) = skin.domain();
            (skin.point_at(u0, v0, T).unwrap().x - x).abs() < 1e-9
        };
        let first = skins.iter().find(|w| starts_at(w, 0.0)).unwrap().clone();
        let second = skins.iter().find(|w| starts_at(w, 1.5)).unwrap().clone();
        ([first, second], vec![a0, b0, a1, b1, g0, gc, g1, ga, gb])
    };
    let ([first, second], curves) = build(true);
    for curve in &curves {
        let d = off(&[first.clone(), second.clone()], curve);
        assert!(d <= 1e-6, "a section or guide strays {d:.3e} off the walls");
    }
    let lean = (
        worst_lean(&along(&first, false), |_| Vector::Z),
        worst_lean(&along(&second, true), |_| Vector::X),
    );
    assert!(lean.0 <= 1e-9 && lean.1 <= 1e-9, "{lean:?}");
    let ([first, second], _) = build(false);
    let lean = (
        worst_lean(&along(&first, false), |_| Vector::Z),
        worst_lean(&along(&second, true), |_| Vector::X),
    );
    assert!(lean.0 > 1e-3 && lean.1 > 1e-3, "{lean:?}");
}

/// The disc closing a unit drum on `z = 0`, and a loft fanning out of its
/// rim between the angles `from` and `to` about `z`: two cubic sections
/// leaving the rim radially outward, level, at those angles, out to the
/// circle of radius 4 a unit higher; the rails the rim's arc and that
/// circle's. The first rail is held tangent to the disc.
fn fan(from: f64, to: f64) -> Result<(), String> {
    let mut model = Model::new();
    let drum = make_cylinder(&mut model, Frame::WORLD, 1.0, 1.0, T)
        .unwrap()
        .shape;
    let disc = plane_face(&model, &drum, Point::ORIGIN, Vector::Z);
    let section = |angle: f64| {
        let (s, c) = angle.sin_cos();
        let out = Vector::new(c, s, 0.0);
        let rim = Point::ORIGIN + out;
        [
            rim,
            rim + out,
            rim + out * 2.0 + Vector::Z * 0.5,
            rim + out * 3.0 + Vector::Z,
        ]
    };
    let (_, e0) = bezier(&mut model, &section(from));
    let (_, e1) = bezier(&mut model, &section(to));
    let (_, r0) = arc(
        &mut model,
        Point::ORIGIN,
        Direction::Z,
        Direction::X,
        1.0,
        (from, to),
    );
    let (_, r1) = arc(
        &mut model,
        Point::new(0.0, 0.0, 1.0),
        Direction::Z,
        Direction::X,
        4.0,
        (from, to),
    );
    make_guided_loft_surface_with_rails(
        &mut model,
        &[e0, e1],
        &[r0, r1],
        &FREE,
        &FREE,
        [&tangent(&disc), &NONE],
        T,
    )
    .map(|_| ())
    .map_err(|e| e.to_string())
}

#[test]
fn a_fan_off_a_discs_rim_whose_slope_turns_over_the_rail_is_refused_by_name() {
    // A plane's fields are its two constant axes, so the slope across the
    // rim blends the sections' radial slopes in fixed components. Two
    // hundred degrees apart, their blend at the middle of the arc points
    // back into the disc: the slope turns over the rail.
    let half = core::f64::consts::PI;
    let wide = 100_f64.to_radians();
    let message = fan(half - wide, half + wide).expect_err("refused");
    assert!(message.contains("turns over the rail"), "{message}");
    // A half turn apart, the blend vanishes at the middle: the slope lies
    // along the rail there, refused as turning over it.
    let right = core::f64::consts::FRAC_PI_2;
    let message = fan(half - right, half + right).expect_err("refused");
    assert!(
        message.contains("it lies along the rail there or leaves to the other side"),
        "{message}"
    );
}

#[test]
fn sections_square_to_the_face_or_crossing_on_a_cones_apex_are_refused_by_name() {
    // A section leaving the plate's edge straight up.
    let mut model = Model::new();
    let (plate, _) = plate_and_wall(&mut model);
    let up = |y: f64| {
        [
            Point::new(0.0, y, 0.0),
            Point::new(0.0, y, 1.0),
            Point::new(2.0, y, 1.5),
            Point::new(3.0, y, 1.0),
        ]
    };
    let (_, e0) = bezier(&mut model, &up(0.5));
    let (_, e1) = bezier(&mut model, &up(1.5));
    let (_, r0) = bezier(
        &mut model,
        &[Point::new(0.0, 0.5, 0.0), Point::new(0.0, 1.5, 0.0)],
    );
    let (_, r1) = bezier(
        &mut model,
        &[Point::new(3.0, 0.5, 1.0), Point::new(3.0, 1.5, 1.0)],
    );
    // Doubling the plate leaves the guide on its edge and the sections
    // perpendicular to it, with no component in the tangent plane.
    let twice = ogeom::math::Transform::scaling(Point::ORIGIN, 2.0, T).unwrap();
    let place = ogeom::topo::Location::of(model.add_datum(twice));
    let sections = [e0, e1];
    let guides = [r0, r1];
    for face in [&plate, &plate.moved(&place)] {
        let message = make_guided_loft_surface_with_rails(
            &mut model,
            &sections,
            &guides,
            &FREE,
            &FREE,
            [&tangent(face), &NONE],
            T,
        )
        .expect_err("refused")
        .to_string();
        assert!(message.contains("square to the face"), "{message}");
    }

    // The cone with its apex at the origin, widening up at 45 degrees,
    // cut to `x >= 0`: its cut edge runs up the ruling `(0, t, t)` from the
    // apex. A section crossing that ruling a hundredth of a confusion off
    // the apex meets the face where it has no tangent plane.
    let mut model = Model::new();
    let cone = make_cone(&mut model, Frame::WORLD, 0.0, 1.0, 1.0, T)
        .unwrap()
        .shape;
    let side = halved(&mut model, &cone, |s| matches!(s, SurfaceGeometry::Cone(_)));
    let near = T.confusion() * 1e-2;
    let leaving = |p: Point| {
        [
            p,
            p + Vector::new(-1.0, 0.0, 0.0),
            p + Vector::new(-2.0, 0.0, 0.5),
            p + Vector::new(-3.0, 0.0, 1.0),
        ]
    };
    let (low, high) = (Point::new(0.0, near, near), Point::new(0.0, 1.0, 1.0));
    let (_, e0) = bezier(&mut model, &leaving(low));
    let (_, e1) = bezier(&mut model, &leaving(high));
    let (_, r0) = bezier(&mut model, &[low, high]);
    let (_, r1) = bezier(&mut model, &[leaving(low)[3], leaving(high)[3]]);
    let message = make_guided_loft_surface_with_rails(
        &mut model,
        &[e0, e1],
        &[r0, r1],
        &FREE,
        &FREE,
        [&tangent(&side), &NONE],
        T,
    )
    .expect_err("refused")
    .to_string();
    assert!(
        message.contains("meets its face's axis or apex"),
        "{message}"
    );
}

/// A loft leaving the `y = 0` face of a box over `x` in `[-10, 0]` and
/// `z` in `[0, 10]`, its material toward `-x` from its edge on `x = 0`:
/// quartic sections at heights `z0` and `z1` leaving `(x, 0, z)` along
/// `+x` and level, straight guides joining their first points and their
/// last, `rail` of the face held on the first guide. Returns the skin and
/// the curves of the sections and guides, or the refusal.
#[allow(clippy::type_complexity)]
fn off_a_box_side(
    x: f64,
    (z0, z1): (f64, f64),
    rail: impl Fn(&Shape) -> RailContact,
) -> Result<(BSplineSurface, Vec<BSplineCurve>), String> {
    let mut model = Model::new();
    let block = make_box(
        &mut model,
        at(Point::new(-10.0, -1.0, 0.0)),
        (10.0, 1.0, 10.0),
        T,
    )
    .unwrap()
    .shape;
    let side = plane_face(&model, &block, Point::ORIGIN, Vector::Y);
    let section = |z: f64| {
        [
            Point::new(x, 0.0, z),
            Point::new(x + 3.0, 0.0, z),
            Point::new(x + 6.0, 0.0, z),
            Point::new(x + 10.0, 7.0, z),
            Point::new(x + 10.0, 10.0, z),
        ]
    };
    let (first, last) = (section(z0), section(z1));
    let (s0, e0) = bezier(&mut model, &first);
    let (s1, e1) = bezier(&mut model, &last);
    let (g0, r0) = bezier(&mut model, &[first[0], last[0]]);
    let (g1, r1) = bezier(&mut model, &[first[4], last[4]]);
    let condition = rail(&side);
    let sheet = make_guided_loft_surface_with_rails(
        &mut model,
        &[e0, e1],
        &[r0, r1],
        &FREE,
        &FREE,
        [&condition, &NONE],
        T,
    )
    .map_err(|e| e.to_string())?
    .shape;
    let skins = walls(&model, &sheet);
    assert_eq!(skins.len(), 1);
    Ok((skins[0].clone(), vec![s0, s1, g0, g1]))
}

#[test]
fn a_guide_running_a_faces_whole_edge_corner_to_corner_holds_the_skin_tangent() {
    let (skin, curves) = off_a_box_side(0.0, (0.0, 10.0), tangent).unwrap();
    follows(&skin, &curves);
    let reads = along(&skin, false);
    // The rail's ends are the face's corners.
    assert!(reads[0].p.distance(Point::ORIGIN) <= 1e-9);
    assert!(reads[96].p.distance(Point::new(0.0, 0.0, 10.0)) <= 1e-9);
    let lean = worst_lean(&reads, |_| Vector::Y);
    assert!(lean <= 1e-9, "{lean:.3e}");
    assert!(reads.iter().all(|r| r.su.x > 0.0), "away from the material");
}

#[test]
fn a_guide_running_a_faces_whole_edge_holds_the_curvature_across_naught() {
    let (skin, curves) = off_a_box_side(0.0, (0.0, 10.0), curvature).unwrap();
    follows(&skin, &curves);
    let reads = along(&skin, false);
    assert!(worst_lean(&reads, |_| Vector::Y) <= 1e-9);
    let bend = reads.iter().map(|r| r.bend.abs()).fold(0.0, f64::max);
    assert!(bend <= 1e-9, "{bend:.3e}");
}

#[test]
fn guides_past_a_faces_corner_or_inside_it_are_refused_and_part_of_its_edge_builds() {
    let (skin, _) = off_a_box_side(0.0, (2.0, 8.0), tangent).unwrap();
    let lean = worst_lean(&along(&skin, false), |_| Vector::Y);
    assert!(lean <= 1e-9, "{lean:.3e}");
    // Past the corner at `(0, 0, 10)`, off the face's boundary.
    let message = off_a_box_side(0.0, (0.0, 12.0), tangent).expect_err("refused");
    assert!(
        message.contains("does not border all of the first guide's edge"),
        "{message}"
    );
    // On `x = -5`, across the face's inside.
    let message = off_a_box_side(-5.0, (0.0, 10.0), tangent).expect_err("refused");
    assert!(
        message.contains("does not border all of the first guide's edge"),
        "{message}"
    );
}
