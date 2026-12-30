//! Parts from a few millimetres across down to a few tenths of a
//! micrometre, in a model in millimetres, written to IGES and STEP and
//! read back: a whole turn of a holed face, a half ball and a whole turn
//! of a region bounded by a cubic, each placed at the size and baked at
//! it. Each read-back solid is valid and holds the volume and centre
//! worked in closed form, to rounding, at every size.
#![allow(clippy::unwrap_used, reason = "test code")]

use core::f64::consts::{FRAC_PI_2, PI, TAU};
use ogeom_core::Tolerances;
use ogeom_doc::Document;
use ogeom_geom::{BSplineCurve, CircleCurve, Curve, LineCurve, PlaneSurface};
use ogeom_math::{Axis, Circle, Direction, Frame, KnotVector, Plane, Point, Transform, Weighted};
use ogeom_mesh::Deflection;
use ogeom_topo::{Model, Shape};

const T: Tolerances = Tolerances::millimetres();

/// The sizes, as scales of parts a few millimetres across.
const SCALES: [f64; 7] = [1.0, 1e-1, 1e-2, 3e-3, 1e-3, 3e-4, 1e-4];

/// A solid at unit scale, its volume and its centre, worked in closed form.
type Exact = (Shape, f64, Point);

/// The square `[1, 3] x [0, 2]` on `z = 0` less the disc of radius 0.4
/// about `(2, 1)`, turned a whole turn about the `y` axis: by Pappus, the
/// region's area times 4 pi, centred at `(0, 1, 0)`.
fn holed_turn(model: &mut Model) -> Exact {
    let p = |x, y| Point::new(x, y, 0.0);
    let outer = ogeom_algo::make_polygon(
        model,
        &[p(1.0, 0.0), p(3.0, 0.0), p(3.0, 2.0), p(1.0, 2.0)],
        true,
        T,
    )
    .unwrap()
    .shape;
    let frame = Frame::new(p(2.0, 1.0), Direction::Z, Direction::X, T).unwrap();
    let circle = CircleCurve::new(Circle::new(frame, 0.4, T).unwrap()).into();
    let circle = ogeom_algo::make_edge(model, circle, (0.0, TAU), T)
        .unwrap()
        .shape;
    let hole = ogeom_algo::make_wire(model, &[circle], T).unwrap().shape;
    let plane = PlaneSurface::new(Plane::new(Frame::WORLD)).into();
    let face = ogeom_algo::make_face(model, plane, &[outer, hole], T)
        .unwrap()
        .shape;
    let axis = Axis::new(Point::ORIGIN, Direction::Y);
    let shape = ogeom_algo::make_revolution(model, &face, axis, TAU, T)
        .unwrap()
        .shape;
    (shape, (4.0 - PI * 0.16) * 2.0 * TAU, p(0.0, 1.0))
}

/// The quarter disc of radius 1.5 between the positive `x` and `z` axes,
/// turned a whole turn about `z`: a half ball, centred `3r / 8` above its
/// base.
fn half_ball(model: &mut Model) -> Exact {
    let r = 1.5;
    let (o, a, b) = (
        Point::ORIGIN,
        Point::new(r, 0.0, 0.0),
        Point::new(0.0, 0.0, r),
    );
    let [vo, va, vb] = [o, a, b].map(|q| ogeom_algo::make_vertex(model, q).shape);
    let frame = Frame::new(o, -Direction::Y, Direction::X, T).unwrap();
    let arc = CircleCurve::new(Circle::new(frame, r, T).unwrap()).into();
    let arc = ogeom_algo::make_edge_between(model, arc, (0.0, FRAC_PI_2), &va, &vb, T)
        .unwrap()
        .shape;
    let down = LineCurve::segment(b, o, T).unwrap().into();
    let down = ogeom_algo::make_edge_between(model, down, (0.0, r), &vb, &vo, T)
        .unwrap()
        .shape;
    let out = LineCurve::segment(o, a, T).unwrap().into();
    let out = ogeom_algo::make_edge_between(model, out, (0.0, r), &vo, &va, T)
        .unwrap()
        .shape;
    let wire = ogeom_algo::make_wire(model, &[arc, down, out], T)
        .unwrap()
        .shape;
    let plane = PlaneSurface::new(Plane::new(frame)).into();
    let face = ogeom_algo::make_face(model, plane, &[wire], T)
        .unwrap()
        .shape;
    let up = Axis::new(Point::ORIGIN, Direction::Z);
    let shape = ogeom_algo::make_revolution(model, &face, up, TAU, T)
        .unwrap()
        .shape;
    (
        shape,
        2.0 / 3.0 * PI * r * r * r,
        Point::new(0.0, 0.0, 3.0 * r / 8.0),
    )
}

/// `p · q` for polynomials in the power basis.
fn times(p: &[f64], q: &[f64]) -> Vec<f64> {
    let mut out = vec![0.0; p.len() + q.len() - 1];
    for (i, a) in p.iter().enumerate() {
        for (j, b) in q.iter().enumerate() {
            out[i + j] += a * b;
        }
    }
    out
}

/// `∫₀¹ p(t) dt`.
fn integral(p: &[f64]) -> f64 {
    p.iter().zip(1_u32..).map(|(a, n)| a / f64::from(n)).sum()
}

/// The region in `z = 0` between the `x` axis and the cubic Bézier arc
/// over (3, 0), (2, 1), (1, 1.5), (0, 0), turned a whole turn about the
/// line `y = -1` along `x`. The arc's power form is `x = 3 - 3t`,
/// `y = 3t - 1.5t² - 1.5t³`, and Green's theorem over the arc (the axis
/// adds nothing, `y` being zero on it) gives each moment `∫∫ w dA` of the
/// region as `∫ (w integrated in y) 3 dt`. By Pappus the volume is 2 pi
/// times the moment of the distance `y + 1` from the axis.
fn spline_turn(model: &mut Model) -> Exact {
    let pts = [
        Point::new(3.0, 0.0, 0.0),
        Point::new(2.0, 1.0, 0.0),
        Point::new(1.0, 1.5, 0.0),
        Point::new(0.0, 0.0, 0.0),
    ];
    let knots = KnotVector::clamped_uniform(3, 4).unwrap();
    let weighted = pts
        .iter()
        .map(|q| Weighted::new(*q, 1.0, T).unwrap())
        .collect();
    let arc = Curve::BSpline(BSplineCurve::rational(knots, weighted).unwrap());
    let a = ogeom_algo::make_vertex(model, pts[0]).shape;
    let b = ogeom_algo::make_vertex(model, pts[3]).shape;
    let arc = ogeom_algo::make_edge_between(model, arc, (0.0, 1.0), &a, &b, T)
        .unwrap()
        .shape;
    let chord = LineCurve::segment(pts[3], pts[0], T).unwrap().into();
    let chord = ogeom_algo::make_edge_between(model, chord, (0.0, 3.0), &b, &a, T)
        .unwrap()
        .shape;
    let wire = ogeom_algo::make_wire(model, &[arc, chord], T)
        .unwrap()
        .shape;
    let plane = PlaneSurface::new(Plane::new(Frame::WORLD)).into();
    let face = ogeom_algo::make_face(model, plane, &[wire], T)
        .unwrap()
        .shape;
    let x = [3.0, -3.0];
    let y = [0.0, 3.0, -1.5, -1.5];
    let y2 = times(&y, &y);
    let area = 3.0 * integral(&y);
    let mx = 3.0 * integral(&times(&x, &y));
    let my = 3.0 * integral(&y2) / 2.0;
    let mxy = 3.0 * integral(&times(&x, &y2)) / 2.0;
    let axis = Axis::new(Point::new(0.0, -1.0, 0.0), Direction::X);
    let shape = ogeom_algo::make_revolution(model, &face, axis, TAU, T)
        .unwrap()
        .shape;
    let turned = my + area;
    (
        shape,
        TAU * turned,
        Point::new((mxy + mx) / turned, -1.0, 0.0),
    )
}

type Solid = fn(&mut Model) -> Exact;

const SOLIDS: [(&str, Solid); 3] = [
    ("holed turn", holed_turn),
    ("half ball", half_ball),
    ("spline turn", spline_turn),
];

/// Checks a read-back solid valid and of `volume` and `centre`, each to
/// rounding: a part in a thousand million, and the centre within a
/// thousand-millionth of the scale.
fn holds(case: &str, model: &Model, shape: &Shape, volume: f64, centre: Point, scale: f64) {
    let report = ogeom_algo::check(model, shape, T).unwrap();
    assert!(report.is_valid(), "{case}: {report}");
    let mass = ogeom_algo::volume_properties(model, shape, Deflection::default(), T).unwrap();
    assert!(
        mass.deflection == 0.0 && (mass.mass - volume).abs() <= 1e-9 * volume,
        "{case}: volume {} against {volume}, at a deflection of {}",
        mass.mass,
        mass.deflection
    );
    assert!(
        mass.centre.distance(centre) <= 1e-9 * scale,
        "{case}: centre {:?} against {centre:?}",
        mass.centre
    );
}

#[test]
fn a_tiny_part_reads_back_from_iges_and_step_whole() {
    for (name, solid) in SOLIDS {
        for s in SCALES {
            let mut model = Model::new();
            let (shape, volume, centre) = solid(&mut model);
            let at = Transform::scaling(Point::ORIGIN, s, T).unwrap();
            let placed = model.placed(&shape, at);
            let baked = ogeom_algo::baked_shape(&mut model, &placed, T)
                .unwrap()
                .shape;
            let (volume, centre) = (volume * s.powi(3), at.apply(centre));
            for (how, part) in [("placed", placed), ("baked", baked)] {
                let mut document = Document::over(model.clone());
                document.add_part("part", part);
                let case = format!("{name} {how} at {s}");
                let text = ogeom_io::write_iges(&document, T).unwrap();
                let import = ogeom_io::read_iges(&text, T).unwrap();
                assert_eq!(import.solids.len(), 1, "IGES {case}");
                let read = import.document.model();
                holds(
                    &format!("IGES {case}"),
                    read,
                    &import.solids[0],
                    volume,
                    centre,
                    s,
                );
                let text = ogeom_io::write_step(&document, T).unwrap();
                let import = ogeom_io::read_step(&text, T).unwrap();
                assert_eq!(import.solids.len(), 1, "STEP {case}");
                let read = import.document.model();
                holds(
                    &format!("STEP {case}"),
                    read,
                    &import.solids[0],
                    volume,
                    centre,
                    s,
                );
            }
        }
    }
}
