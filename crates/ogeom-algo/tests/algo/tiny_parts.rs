//! Parts from a few millimetres across down to a few tenths of a
//! micrometre, in a model in millimetres: a whole turn of a holed face,
//! placed at the size and built at it, a half ball and a ball placed at the
//! size and baked, and a parallelepiped, a frustum and a tetrahedron built
//! at it. Each is valid and holds the volume, area and centre worked in
//! closed form, to rounding, at every size: the measures are integrated on
//! the exact surfaces, and nothing on the way reads a length, area or
//! volume fixed in millimetres where the part's own size should set it.
#![allow(clippy::unwrap_used, reason = "test code")]

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use ogeom_algo::{MassProperties, check, make_edge, make_edge_between, make_face, make_wire};
use ogeom_core::Tolerances;
use ogeom_geom::{CircleCurve, LineCurve, PlaneSurface};
use ogeom_math::{Axis, Circle, Direction, Frame, Plane, Point, Transform};
use ogeom_mesh::Deflection;
use ogeom_topo::{Model, Shape};

const T: Tolerances = Tolerances::millimetres();

/// The sizes, as scales of parts a few millimetres across: down to parts
/// a few tenths of a micrometre across.
const SCALES: [f64; 7] = [1.0, 1e-1, 1e-2, 3e-3, 1e-3, 3e-4, 1e-4];

/// The square `[1, 3] x [0, 2]` on `z = 0` less the disc of radius 0.4
/// about `(2, 1)`, at the scale `s` about the origin.
fn holed_face(model: &mut Model, s: f64) -> Shape {
    let p = |x: f64, y: f64| Point::new(x * s, y * s, 0.0);
    let outer = ogeom_algo::make_polygon(
        model,
        &[p(1.0, 0.0), p(3.0, 0.0), p(3.0, 2.0), p(1.0, 2.0)],
        true,
        T,
    )
    .unwrap()
    .shape;
    let frame = Frame::new(p(2.0, 1.0), Direction::Z, Direction::X, T).unwrap();
    let circle = CircleCurve::new(Circle::new(frame, 0.4 * s, T).unwrap());
    let circle = make_edge(model, circle.into(), (0.0, TAU), T)
        .unwrap()
        .shape;
    let hole = make_wire(model, &[circle], T).unwrap().shape;
    let plane = PlaneSurface::new(Plane::new(Frame::WORLD)).into();
    make_face(model, plane, &[outer, hole], T).unwrap().shape
}

/// The quarter disc of radius `r` in the plane `y = 0`, between the
/// positive `x` and `z` axes.
fn quarter_disc(model: &mut Model, r: f64) -> Shape {
    let (o, a, b) = (
        Point::ORIGIN,
        Point::new(r, 0.0, 0.0),
        Point::new(0.0, 0.0, r),
    );
    let [vo, va, vb] = [o, a, b].map(|q| ogeom_algo::make_vertex(model, q).shape);
    let frame = Frame::new(o, -Direction::Y, Direction::X, T).unwrap();
    let arc = CircleCurve::new(Circle::new(frame, r, T).unwrap()).into();
    let arc = make_edge_between(model, arc, (0.0, FRAC_PI_2), &va, &vb, T)
        .unwrap()
        .shape;
    let down = LineCurve::segment(b, o, T).unwrap().into();
    let down = make_edge_between(model, down, (0.0, r), &vb, &vo, T)
        .unwrap()
        .shape;
    let out = LineCurve::segment(o, a, T).unwrap().into();
    let out = make_edge_between(model, out, (0.0, r), &vo, &va, T)
        .unwrap()
        .shape;
    let wire = make_wire(model, &[arc, down, out], T).unwrap().shape;
    let plane = PlaneSurface::new(Plane::new(frame)).into();
    make_face(model, plane, &[wire], T).unwrap().shape
}

/// The closed forms a solid is held to.
struct Exact {
    volume: f64,
    area: f64,
    centre: Point,
}

/// Checks `shape` valid and of the volume, area and centre `exact`, each
/// to rounding: a part in a thousand million, and the centre within a
/// thousand-millionth of the part's size `size`.
fn holds(case: &str, model: &Model, shape: &Shape, exact: &Exact, size: f64) {
    let report = check(model, shape, T).unwrap();
    assert!(report.is_valid(), "{case}: {report}");
    let deflection = Deflection::default();
    let volume = ogeom_algo::volume_properties(model, shape, deflection, T).unwrap();
    let area = ogeom_algo::surface_properties(model, shape, deflection, T).unwrap();
    let close = |found: &MassProperties, want: f64| {
        found.deflection == 0.0 && (found.mass - want).abs() <= 1e-9 * want
    };
    assert!(
        close(&volume, exact.volume),
        "{case}: volume {} against {}, at a deflection of {}",
        volume.mass,
        exact.volume,
        volume.deflection
    );
    assert!(
        close(&area, exact.area),
        "{case}: area {} against {}, at a deflection of {}",
        area.mass,
        exact.area,
        area.deflection
    );
    assert!(
        volume.centre.distance(exact.centre) <= 1e-9 * size,
        "{case}: centre {:?} against {:?}",
        volume.centre,
        exact.centre
    );
}

#[test]
fn a_whole_turn_of_a_tiny_holed_face_holds_its_closed_forms() {
    // By Pappus, about the `y` axis, the region's centroid and the
    // centroid of each of its boundary loops standing 2 from it: the
    // volume is the region's area times 4 pi, and the area the boundary's
    // length times 4 pi.
    let region = 4.0 - PI * 0.16;
    let boundary = 8.0 + TAU * 0.4;
    for s in SCALES {
        let exact = Exact {
            volume: region * 2.0 * TAU * s.powi(3),
            area: boundary * 2.0 * TAU * s * s,
            centre: Point::new(0.0, s, 0.0),
        };
        let axis = Axis::new(Point::ORIGIN, Direction::Y);
        for built_at_size in [false, true] {
            let mut model = Model::new();
            let profile = if built_at_size {
                holed_face(&mut model, s)
            } else {
                let face = holed_face(&mut model, 1.0);
                let at = Transform::scaling(Point::ORIGIN, s, T).unwrap();
                model.placed(&face, at)
            };
            let turned = ogeom_algo::make_revolution(&mut model, &profile, axis, TAU, T)
                .unwrap()
                .shape;
            let case = format!("scale {s}, built at the size: {built_at_size}");
            holds(&case, &model, &turned, &exact, 3.0 * s);
        }
    }
}

#[test]
fn a_tiny_half_ball_and_ball_baked_hold_their_closed_forms() {
    let r = 1.5_f64;
    for s in SCALES {
        let mut model = Model::new();
        let disc = quarter_disc(&mut model, r);
        let up = Axis::new(Point::ORIGIN, Direction::Z);
        let half = ogeom_algo::make_revolution(&mut model, &disc, up, TAU, T)
            .unwrap()
            .shape;
        let ball = ogeom_algo::make_sphere(&mut model, Frame::WORLD, r, T)
            .unwrap()
            .shape;
        let (rs, a) = (r * s, PI * r * r * s * s);
        let cases = [
            (
                "half ball",
                half,
                Exact {
                    volume: 2.0 / 3.0 * PI * rs.powi(3),
                    area: 3.0 * a,
                    centre: Point::new(0.0, 0.0, 3.0 * rs / 8.0),
                },
            ),
            (
                "ball",
                ball,
                Exact {
                    volume: 4.0 / 3.0 * PI * rs.powi(3),
                    area: 4.0 * a,
                    centre: Point::ORIGIN,
                },
            ),
        ];
        let at = Transform::scaling(Point::ORIGIN, s, T).unwrap();
        for (name, solid, exact) in cases {
            let placed = model.placed(&solid, at);
            holds(
                &format!("{name} placed at {s}"),
                &model,
                &placed,
                &exact,
                rs,
            );
            let baked = ogeom_algo::baked_shape(&mut model, &placed, T)
                .unwrap()
                .shape;
            holds(&format!("{name} baked at {s}"), &model, &baked, &exact, rs);
        }
    }
}

#[test]
fn tiny_flat_sided_primitives_are_built_and_hold_their_closed_forms() {
    for s in SCALES {
        let mut model = Model::new();
        let edges = [
            ogeom_math::Vector::new(4.0 * s, 0.0, 0.0),
            ogeom_math::Vector::new(s, 3.0 * s, 0.0),
            ogeom_math::Vector::new(0.0, s, 2.0 * s),
        ];
        let sheared = ogeom_algo::make_parallelepiped(&mut model, Point::ORIGIN, edges, T)
            .unwrap()
            .shape;
        // The determinant of the edges, the six faces in pairs of the
        // edges' cross products, and the centre half their sum.
        let exact = Exact {
            volume: 24.0 * s.powi(3),
            area: 2.0 * (12.0 + 41.0_f64.sqrt() + 80.0_f64.sqrt()) * s * s,
            centre: Point::new(2.5 * s, 2.0 * s, s),
        };
        holds(
            &format!("parallelepiped at {s}"),
            &model,
            &sheared,
            &exact,
            4.0 * s,
        );
        // A frustum of the pyramid over the 4 x 3 base with its apex at a
        // height of 4: the top, at a height of 2, is the base halved.
        let p = |x: f64, y: f64, z: f64| Point::new(x * s, y * s, z * s);
        let corners = [
            p(0.0, 0.0, 0.0),
            p(4.0, 0.0, 0.0),
            p(4.0, 3.0, 0.0),
            p(0.0, 3.0, 0.0),
            p(1.0, 0.75, 2.0),
            p(3.0, 0.75, 2.0),
            p(3.0, 2.25, 2.0),
            p(1.0, 2.25, 2.0),
        ];
        let frustum = ogeom_algo::make_hexahedron(&mut model, corners, T)
            .unwrap()
            .shape;
        // Volume h (A + a + sqrt(A a)) / 3 and centroid height
        // h (A + 2 sqrt(A a) + 3 a) / (4 (A + sqrt(A a) + a)), with A = 12,
        // a = 3, h = 2; the four sides trapezoids of slant heights
        // sqrt(4 + 0.75^2) and sqrt(4 + 1).
        let exact = Exact {
            volume: 14.0 * s.powi(3),
            area: (15.0 + 6.0 * 4.5625_f64.sqrt() + 4.5 * 5.0_f64.sqrt()) * s * s,
            centre: p(2.0, 1.5, 66.0 / 84.0),
        };
        holds(
            &format!("frustum at {s}"),
            &model,
            &frustum,
            &exact,
            4.0 * s,
        );
        // The corner of a box cut off by the plane through (4, 0, 0),
        // (0, 3, 0) and (0, 0, 2), its rings wound outward.
        let points = [
            p(0.0, 0.0, 0.0),
            p(4.0, 0.0, 0.0),
            p(0.0, 3.0, 0.0),
            p(0.0, 0.0, 2.0),
        ];
        let rings = [vec![0, 2, 1], vec![0, 1, 3], vec![0, 3, 2], vec![1, 2, 3]];
        let corner = ogeom_algo::make_polyhedron(&mut model, &points, &rings, T)
            .unwrap()
            .shape;
        // A sixth of the edges' product; three right triangles and the cut,
        // half the length of (6, 8, 12); the centre the corners' mean.
        let exact = Exact {
            volume: 4.0 * s.powi(3),
            area: (6.0 + 4.0 + 3.0 + 244.0_f64.sqrt() / 2.0) * s * s,
            centre: p(1.0, 0.75, 0.5),
        };
        holds(
            &format!("tetrahedron at {s}"),
            &model,
            &corner,
            &exact,
            4.0 * s,
        );
    }
}

#[test]
fn a_flat_bipyramid_a_millimetre_across_is_refused_whichever_point_comes_first() {
    // A bipyramid over the unit square, its apexes 2e-7 apart: a volume of
    // l^2 h / 3, under a slab one confusion distance thick across the
    // square. Each of its faces is a triangle a millimetre long.
    let (l, h) = (1.0, 2e-7);
    let top = Point::new(0.0, 0.0, h / 2.0);
    let bottom = Point::new(0.0, 0.0, -h / 2.0);
    let square = [
        Point::new(l / 2.0, -l / 2.0, 0.0),
        Point::new(l / 2.0, l / 2.0, 0.0),
        Point::new(-l / 2.0, l / 2.0, 0.0),
        Point::new(-l / 2.0, -l / 2.0, 0.0),
    ];
    let mut points = vec![top];
    points.extend(square);
    points.push(bottom);
    let mut rings = Vec::new();
    for i in 0..4 {
        let (p, q) = (1 + i, 1 + (i + 1) % 4);
        rings.push(vec![0, p, q]);
        rings.push(vec![5, q, p]);
    }
    let mut model = Model::new();
    assert!(ogeom_algo::make_polyhedron(&mut model, &points, &rings, T).is_err());
    // The same with an equator corner first.
    points.rotate_left(1);
    let rings: Vec<Vec<usize>> = rings
        .iter()
        .map(|ring| ring.iter().map(|i| (i + 5) % 6).collect())
        .collect();
    assert!(ogeom_algo::make_polyhedron(&mut model, &points, &rings, T).is_err());
}
