//! Parts from a few millimetres across down to a few tenths of a
//! micrometre, in a model in millimetres: a whole turn of a holed face,
//! placed at the size and built at it, a half ball and a ball placed at the
//! size and baked, and a parallelepiped, a frustum and a tetrahedron built
//! at it. Each is valid and holds the volume, area and centre worked in
//! closed form, to rounding, at every size: the measures are integrated on
//! the exact surfaces, and nothing on the way reads a length, area or
//! volume fixed in millimetres where the part's own size should set it.
//! Points against a ball and a cylinder classify where the closed form
//! places them, and the ball is as thick as its diameter.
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

/// Points at known places against a ball of radius `1.5 s` and a cylinder
/// of radius `s` and height `2 s`, placed at every scale: the centre, half
/// way out and a hundredth of the radius in, a hundredth of the radius out
/// and half as far again as the radius, on the wall, and the same across
/// the cylinder's top. Each is read as the closed form places it. A
/// crossing within the chord the trims are drawn at is not counted, and a
/// chord fixed at ten thousand confusion distances, a micrometre, is wider
/// than the smallest ball and cylinder: every ray is turned away there.
#[test]
fn points_against_a_tiny_ball_and_cylinder_classify_as_their_closed_forms() {
    use ogeom_algo::{Containment, classify_in_solid_exact};
    // A unit direction clear of the axes and of the seam.
    let (a, b, c) = (0.6, 0.48, 0.64);
    for s in SCALES {
        let mut model = Model::new();
        let r = 1.5 * s;
        let ball = ogeom_algo::make_sphere(&mut model, Frame::WORLD, r, T)
            .unwrap()
            .shape;
        for (k, want) in [
            (0.0, Containment::In),
            (0.5, Containment::In),
            (0.99, Containment::In),
            (1.0, Containment::On),
            (1.01, Containment::Out),
            (1.5, Containment::Out),
        ] {
            let at = Point::new(a * k * r, b * k * r, c * k * r);
            let found = classify_in_solid_exact(&model, &ball, at, T).unwrap();
            assert_eq!(found, want, "ball at scale {s}, {k} of the radius");
        }
        let drum = ogeom_algo::make_cylinder(&mut model, Frame::WORLD, s, 2.0 * s, T)
            .unwrap()
            .shape;
        for (at, want) in [
            ((0.6 * 0.99, 0.8 * 0.99, 1.0), Containment::In),
            ((0.6 * 1.01, 0.8 * 1.01, 1.0), Containment::Out),
            ((0.6, 0.8, 1.0), Containment::On),
            ((0.3, 0.4, 1.99), Containment::In),
            ((0.3, 0.4, 2.0), Containment::On),
            ((0.3, 0.4, 2.01), Containment::Out),
        ] {
            let point = Point::new(at.0 * s, at.1 * s, at.2 * s);
            let found = classify_in_solid_exact(&model, &drum, point, T).unwrap();
            assert_eq!(
                found, want,
                "cylinder at scale {s}, at {at:?} of the radius"
            );
        }
    }
}

/// A ball's thickness read by a ray from its wall along the inward normal
/// is its diameter, at every scale: the ray's far crossing is counted
/// where a chord fixed at a micrometre, wider than the ball, turns it away.
#[test]
fn a_tiny_ball_is_as_thick_as_its_diameter() {
    use ogeom_algo::thickness::{Method, Thickness, thickness_of_shape};
    use ogeom_math::Vector;
    let (a, b, c) = (0.6, 0.48, 0.64);
    for s in SCALES {
        let mut model = Model::new();
        let r = 1.5 * s;
        let ball = ogeom_algo::make_sphere(&mut model, Frame::WORLD, r, T)
            .unwrap()
            .shape;
        let options = Thickness {
            method: Method::Ray { cone: 0.0, rays: 1 },
            ..Thickness::default()
        };
        let found = thickness_of_shape(
            &model,
            &ball,
            &[Point::new(a * r, b * r, c * r)],
            &[Vector::new(a, b, c)],
            &options,
        )
        .unwrap();
        let found = found[0].unwrap();
        assert!(
            (found - 2.0 * r).abs() <= 1e-9 * r,
            "scale {s}: {found} against {}",
            2.0 * r
        );
    }
}

/// Points within a loose edge's tolerance of it, or of its end, off the
/// trims of the faces beside it, on a box 10 µm and 2 µm across and on one
/// a millimetre across: each is on the boundary. A hundredth of a small
/// box is finer than the edge's tolerance, and the chord its trims are read
/// within is held at that tolerance, so a point that far off them is still
/// within it.
#[test]
fn points_within_a_loose_edge_s_tolerance_are_on_a_small_box() {
    use ogeom_algo::{Containment, classify_in_solid_exact};
    use ogeom_core::Tolerance;
    use ogeom_topo::{ShapeType, explore_unique};
    for (a, w, d) in [
        (0.01, 5e-4, 3e-4),
        (0.01, 2e-4, 1.8e-4),
        (0.002, 1e-4, 9e-5),
        (1.0, 5e-4, 4.5e-4),
    ] {
        let mut model = Model::new();
        let block = ogeom_algo::make_box(&mut model, Frame::WORLD, (a, a, a), T)
            .unwrap()
            .shape;
        // The edge along x at y = 0, z = a.
        let edge = explore_unique(&model, &block, ShapeType::Edge)
            .unwrap()
            .into_iter()
            .find(|e| {
                explore_unique(&model, e, ShapeType::Vertex)
                    .unwrap()
                    .iter()
                    .all(|v| {
                        let p = model.node(v).unwrap().data().as_vertex().unwrap().point;
                        p.y.abs() <= 1e-12 && (p.z - a).abs() <= 1e-12
                    })
            })
            .unwrap();
        model.widen(&edge, Tolerance::new(w).unwrap()).unwrap();
        for (what, at) in [
            ("past the top's trim", Point::new(0.37 * a, -d, a)),
            ("past the front's trim", Point::new(0.37 * a, 0.0, a + d)),
            ("past the edge's end", Point::new(-d, 0.0, a)),
        ] {
            let found = classify_in_solid_exact(&model, &block, at, T).unwrap();
            assert_eq!(
                found,
                Containment::On,
                "box {a} across, edge at {w}, {d} {what}"
            );
        }
    }
}
