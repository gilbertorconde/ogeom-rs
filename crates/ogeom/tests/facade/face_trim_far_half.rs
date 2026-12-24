//! A face on a surface that covers its points twice: a half circle from
//! pole to pole turned a whole turn about the axis through its centre, on
//! the surface of revolution of its whole circle.
//!
//! The surface's chart is periodic both ways, and its profile is the whole
//! circle: the point at `(u, v)` is also at `(u + pi, pi - v)`, on the far
//! half of the circle, with the opposite normal. The face covers the half
//! `cos v >= 0`. Its trim holds only that half's chart places, in every
//! period copy; asked about a point of space, it finds the place the face
//! covers, and readings taken through it see one side of the face.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom::algo::Containment;
use ogeom::algo::classify::FaceTrim;
use ogeom::core::Tolerances;
use ogeom::geom::{Surface as _, SurfaceGeometry};
use ogeom::math::{Direction, Frame, Point, Point2, Vector};
use ogeom::mesh::Deflection;
use ogeom::topo::{Model, NodeData, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();
const R: f64 = 4.0;
/// Farther than this from the face's boundary in space, a point is
/// clear of the band its trim reads On within: the default rings' chord
/// of a tenth, and as much again for the chart's stretch across it.
const CLEAR: f64 = 0.25;

/// A ball of radius `R` about the origin: the half circle from the south
/// pole up to the north turned a whole turn about Z, one face. The turn
/// names that face's surface a sphere; the surface of revolution of the
/// circle charts it the same way (`u` the turn, `v` the circle's angle,
/// its latitude), so put in its place it keeps the face's pcurves.
fn turned_ball(model: &mut Model) -> Shape {
    use ogeom::geom::{CircleCurve, RevolutionSurface};
    use ogeom::math::{Axis, Circle};
    let frame = Frame::new(Point::ORIGIN, -Direction::Y, Direction::X, T).unwrap();
    let arc = CircleCurve::new(Circle::new(frame, R, T).unwrap());
    let half = core::f64::consts::FRAC_PI_2;
    let edge = ogeom::algo::make_edge(model, arc.into(), (-half, half), T)
        .unwrap()
        .shape;
    let axis = Axis {
        location: Point::ORIGIN,
        direction: Direction::Z,
    };
    let turned = ogeom::algo::make_revolution(model, &edge, axis, core::f64::consts::TAU, T)
        .unwrap()
        .shape;
    let faces = explore_unique(model, &turned, ShapeType::Face).unwrap();
    assert_eq!(faces.len(), 1);
    let Some(NodeData::Face(data)) = model.node(&faces[0]).map(|n| n.data()) else {
        panic!("not a face");
    };
    let id = data.surface;
    let revolution = RevolutionSurface::new(arc.into(), axis, core::f64::consts::TAU).unwrap();
    *model.geometry_mut().surface_mut(id).unwrap() = revolution.into();
    faces[0].clone()
}

fn surface_of<'m>(model: &'m Model, face: &Shape) -> &'m SurfaceGeometry {
    let Some(NodeData::Face(data)) = model.node(face).map(|n| n.data()) else {
        panic!("not a face");
    };
    let surface = model.geometry().surface(data.surface).unwrap();
    assert!(surface.is_periodic_u() && surface.is_periodic_v());
    surface
}

/// The sign the face's own mesh gives its normal against the outward
/// direction from the ball's centre: every triangle's winding, which must
/// agree.
fn mesh_side(model: &Model, face: &Shape) -> f64 {
    let mesh = ogeom::mesh::triangulate_face(model, face, Deflection::default(), T).unwrap();
    let (mut out, mut inward) = (0_usize, 0_usize);
    for t in &mesh.triangles {
        let [a, b, c] = t.map(|i| mesh.positions[i as usize]);
        let n = (b - a).cross(c - a);
        let middle = Point::new(
            (a.x + b.x + c.x) / 3.0,
            (a.y + b.y + c.y) / 3.0,
            (a.z + b.z + c.z) / 3.0,
        );
        if n.dot(middle - Point::ORIGIN) > 0.0 {
            out += 1;
        } else {
            inward += 1;
        }
    }
    assert!(out == 0 || inward == 0, "{out} out, {inward} in");
    if out > 0 { 1.0 } else { -1.0 }
}

#[test]
fn a_face_trim_holds_only_the_chart_places_a_doubly_covering_face_covers() {
    let mut model = Model::new();
    let face = turned_ball(&mut model);
    let surface = surface_of(&model, &face);
    let trim = FaceTrim::of(&model, &face, Deflection::for_tolerances(T), T).unwrap();

    // The points of the report: one on the face, its twin, three more on
    // the far half.
    for (uv, wanted) in [
        ((0.393, -0.785), Containment::In),
        ((3.534, 3.927), Containment::Out),
        ((0.0, 3.0), Containment::Out),
        ((1.0, 2.0), Containment::Out),
        ((1.0, -2.0), Containment::Out),
    ] {
        assert_eq!(trim.holds(&model, uv, 1e-7, T).unwrap(), wanted, "{uv:?}");
    }

    // A grid over three periods each way, against the closed form: the
    // face covers `cos v >= 0`. The chart's ring lines lie in space on the
    // circle in the XZ plane (the seam) and at the poles; a point nearer
    // them than the rings' chord and a margin may read On, and is only
    // asked not to read the wrong side.
    let tau = core::f64::consts::TAU;
    let n = 61;
    let (mut inside, mut outside) = (0, 0);
    for i in 0..n {
        for j in 0..n {
            let u = -tau + 3.0 * tau * (f64::from(i) + 0.5) / f64::from(n);
            let v = -tau + 3.0 * tau * (f64::from(j) + 0.37) / f64::from(n);
            let held = trim.holds(&model, (u, v), 1e-7, T).unwrap();
            let at = surface.point_at(u, v, T).unwrap();
            let clear = at.y.abs() > CLEAR
                && at.distance(Point::new(0.0, 0.0, R)) > CLEAR
                && at.distance(Point::new(0.0, 0.0, -R)) > CLEAR;
            let c = v.cos();
            if c > 0.0 {
                assert_ne!(held, Containment::Out, "({u}, {v})");
            } else {
                assert_ne!(held, Containment::In, "({u}, {v})");
            }
            if clear && c > 0.0 {
                assert_eq!(held, Containment::In, "({u}, {v})");
                inside += 1;
            } else if clear {
                assert_eq!(held, Containment::Out, "({u}, {v})");
                outside += 1;
            }

            // Asked in space, every point of the ball is the face's, at
            // the chart place it covers: the same point, on the near half.
            let (in_space, (pu, pv)) = trim.holds_in_space(&model, (u, v), 1e-7, T).unwrap();
            assert!(in_space.is_inside_or_on(), "({u}, {v}): {in_space:?}");
            assert!(pv.cos() >= -1e-9, "({u}, {v}) placed at ({pu}, {pv})");
            let placed = surface.point_at(pu, pv, T).unwrap();
            assert!(at.distance(placed) < 1e-9, "({u}, {v}) -> ({pu}, {pv})");
            if clear {
                assert_eq!(in_space, Containment::In, "({u}, {v})");
            }
            // The face classifier, projecting the point itself, agrees.
            let classified =
                ogeom::algo::classify_on_face(&model, &face, at, Deflection::default(), T).unwrap();
            assert!(classified.is_inside_or_on(), "({u}, {v}): {classified:?}");
        }
    }
    assert!(
        inside > 1200 && outside > 1200,
        "{inside} in, {outside} out"
    );
}

#[test]
fn curvature_readings_see_one_side_of_a_doubly_covering_face() {
    use ogeom::fillet::FaceCurvatureProbe;
    let mut model = Model::new();
    let face = turned_ball(&mut model);
    let surface = surface_of(&model, &face);
    let side = mesh_side(&model, &face);
    let (_, normal) = ogeom::algo::face_normal(&model, &face, T).unwrap();
    let (at, _) = ogeom::algo::face_normal(&model, &face, T).unwrap();
    let face_side = normal.dot(at - Point::ORIGIN).signum();
    assert_eq!(side, face_side);

    let mesh = ogeom::mesh::triangulate_face(&model, &face, Deflection::default(), T).unwrap();
    assert!(mesh.positions.len() > 100, "{}", mesh.positions.len());
    let probe = FaceCurvatureProbe::new(&model, &face, T).unwrap();
    let check = |p: Point, c: &ogeom::fillet::FaceCurvature| {
        let out = (p - Point::ORIGIN) * (1.0 / (p - Point::ORIGIN).magnitude());
        let facing = c.curvature.normal.vector().dot(out);
        assert!((facing - side).abs() < 1e-9, "{p:?}: {c:?}");
        assert!((c.curvature.mean() + side / R).abs() < 1e-9, "{p:?}: {c:?}");
        assert!(c.uv.y.cos() > -1e-9, "{p:?}: {c:?}");
    };
    // Chained hints, no hints, and a hint on the far half: the twin of
    // the vertex's own chart place, from which the projection lands there.
    let mut hint = None;
    for &p in &mesh.positions {
        let chained = probe.at(p, hint).unwrap();
        check(p, &chained);
        check(p, &probe.at(p, None).unwrap());
        let (u, v) = (chained.uv.x, chained.uv.y);
        let twin = Point2::new(u + core::f64::consts::PI, core::f64::consts::PI - v);
        let local = |q: Point2| surface.point_at(q.x, q.y, T).unwrap();
        assert!(local(twin).distance(local(chained.uv)) < 1e-9);
        let far = probe.at(p, Some(twin)).unwrap();
        check(p, &far);
        assert!(far.point.distance(chained.point) < 1e-9);
        hint = Some(chained.uv);
    }
}

#[test]
fn curve_hits_find_a_doubly_covering_face_wherever_the_crossing_lands_in_its_chart() {
    use ogeom::algo::Hit;
    use ogeom::geom::LineCurve;
    use ogeom::math::Axis;
    let mut model = Model::new();
    let face = turned_ball(&mut model);
    // Lines from far off through points scattered inside the ball: each
    // meets the sphere twice, first at the root of |o + t d| = R nearer o.
    let mut state = 0x2545_f491_4f6c_dd1d_u64;
    let mut unit = || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        f64::from(u32::try_from(state >> 40).unwrap()) / f64::from(1_u32 << 24) * 2.0 - 1.0
    };
    for _ in 0..40 {
        let d = Vector::new(unit(), unit(), unit());
        let d = d * (1.0 / d.magnitude());
        let through = Point::ORIGIN + Vector::new(unit(), unit(), unit()) * (0.6 * R);
        let origin = through - d * (3.0 * R);
        let line = LineCurve::new(Axis {
            location: origin,
            direction: Direction::new(d, T).unwrap(),
        });
        let o = origin - Point::ORIGIN;
        let (b, c) = (o.dot(d), o.dot(o) - R * R);
        let near = -b - b.mul_add(b, -c).sqrt();
        let far = -b + b.mul_add(b, -c).sqrt();
        for (which, wanted) in [(Hit::First, near), (Hit::Last, far)] {
            let hit = ogeom::algo::curve_hit(&model, &face, &line.into(), (0.0, 6.0 * R), which, T)
                .unwrap()
                .unwrap_or_else(|| panic!("no hit through {through:?} along {d:?}"));
            assert!((hit.parameter - wanted).abs() < 1e-6, "{hit:?} vs {wanted}");
        }
    }
}
