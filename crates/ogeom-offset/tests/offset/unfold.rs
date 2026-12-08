//! Bent sheets laid flat, against the flat pattern's closed form: each
//! flange's length plus each bend's allowance `θ (r + k t)`, the width and
//! the thickness.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use core::f64::consts::{FRAC_PI_2, PI};

use ogeom_core::{OgeomError, Tolerances};
use ogeom_geom::{CircleCurve, Curve, LineCurve};
use ogeom_math::{Circle, Direction, Frame, Plane, Point, Vector};
use ogeom_topo::{Model, Shape, ShapeType};

const T: Tolerances = Tolerances::millimetres();

fn volume(model: &Model, shape: &Shape) -> f64 {
    let fine = ogeom_mesh::Deflection {
        chord: 1e-4,
        ..ogeom_mesh::Deflection::default()
    };
    ogeom_algo::volume_properties(model, shape, fine, T)
        .unwrap()
        .mass
}

/// A profile in the `xz` plane drawn as straight runs and arcs about
/// centres, prismed `width` along `y`.
enum Run {
    To(f64, f64),
    /// An arc about `(cx, cz)` of `radius` from angle `from` to `to`, the
    /// angle measured from `+x` toward `+z`.
    Arc {
        centre: (f64, f64),
        radius: f64,
        from: f64,
        to: f64,
    },
}

fn sheet(model: &mut Model, start: (f64, f64), runs: &[Run], width: f64) -> Shape {
    let xz = Frame::new(Point::ORIGIN, -Direction::Y, Direction::X, T).unwrap();
    let mut at = Point::new(start.0, 0.0, start.1);
    let mut edges = Vec::new();
    for run in runs {
        match *run {
            Run::To(x, z) => {
                let to = Point::new(x, 0.0, z);
                let line = LineCurve::segment(at, to, T).unwrap();
                let range = (0.0, at.distance(to));
                edges.push(
                    ogeom_algo::make_edge(model, Curve::Line(line), range, T)
                        .unwrap()
                        .shape,
                );
                at = to;
            }
            Run::Arc {
                centre,
                radius,
                from,
                to,
            } => {
                let frame = Frame::new(
                    Point::new(centre.0, 0.0, centre.1),
                    -Direction::Y,
                    Direction::X,
                    T,
                )
                .unwrap();
                let circle = CircleCurve::new(Circle::new(frame, radius, T).unwrap());
                let range = (from.min(to), from.max(to));
                edges.push(
                    ogeom_algo::make_edge(model, Curve::Circle(circle), range, T)
                        .unwrap()
                        .shape,
                );
                at = Point::new(
                    centre.0 + radius * to.cos(),
                    0.0,
                    centre.1 + radius * to.sin(),
                );
            }
        }
    }
    let wire = ogeom_algo::make_wire_welded(model, &edges, 1e-6, T)
        .unwrap()
        .shape;
    let faces = ogeom_algo::faces_from_planar_wires(model, Plane::new(xz), &[wire], T).unwrap();
    let solid = ogeom_algo::make_prism(model, &faces.faces[0], Vector::new(0.0, width, 0.0), T)
        .unwrap()
        .shape;
    let diagnosis = ogeom_algo::check(model, &solid, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
    solid
}

/// The face of `solid` lying in the plane `z = 0`.
fn bottom(model: &Model, solid: &Shape) -> Shape {
    ogeom_topo::explore_unique(model, solid, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| {
            let b = ogeom_algo::shape_bounds(model, f, T).unwrap();
            b.low().unwrap().z.abs() < 1e-6 && b.high().unwrap().z.abs() < 1e-6
        })
        .expect("a face on z = 0")
}

/// An L bracket: a flange `a` long on `z = 0`, a quarter bend of inner
/// radius `r` up, a flange `b` long standing on it, `t` thick and `w`
/// wide. The flat pattern is `a + b + (π/2)(r + k t)` long, starting where
/// the first flange starts, with its bend lines across the width at the
/// bend's start and its allowance past it.
#[test]
fn an_l_bracket_unfolds_to_its_flanges_and_bend_allowance() {
    let (a, b, r, t, w) = (10.0, 6.0, 2.0, 1.0, 5.0);
    let mut model = Model::new();
    let c = r + t;
    let runs = [
        Run::To(0.0, 0.0),
        Run::Arc {
            centre: (0.0, c),
            radius: r + t,
            from: 1.5 * PI,
            to: 2.0 * PI,
        },
        Run::To(c, c + b),
        Run::To(r, c + b),
        Run::To(r, c),
        Run::Arc {
            centre: (0.0, c),
            radius: r,
            from: 2.0 * PI,
            to: 1.5 * PI,
        },
        Run::To(-a, t),
        Run::To(-a, 0.0),
    ];
    let part = sheet(&mut model, (-a, 0.0), &runs, w);
    let fixed = bottom(&model, &part);
    for k in [0.0, 0.33, 0.5] {
        let flat = ogeom_offset::unfold_sheet(&mut model, &part, &fixed, k, T).unwrap();
        let diagnosis = ogeom_algo::check(&model, &flat.shape, T).unwrap();
        assert!(diagnosis.is_valid(), "k {k}: {:?}", diagnosis.problems);
        assert!((flat.thickness - t).abs() < 1e-12);
        let allowance = FRAC_PI_2 * (r + k * t);
        let length = a + b + allowance;
        let (got, want) = (volume(&model, &flat.shape), length * w * t);
        assert!(
            (got - want).abs() < 1e-9 * want,
            "k {k}: {got} against {want}"
        );
        let bounds = ogeom_algo::shape_bounds(&model, &flat.shape, T).unwrap();
        let (lo, hi) = (bounds.low().unwrap(), bounds.high().unwrap());
        for (got, want) in [
            (lo.x, -a),
            (hi.x, b + allowance),
            (lo.y, 0.0),
            (hi.y, w),
            (lo.z, 0.0),
            (hi.z, t),
        ] {
            assert!((got - want).abs() < 1e-6, "k {k}: {lo:?} {hi:?}");
        }
        let [bend] = flat.bends.as_slice() else {
            panic!("one bend");
        };
        assert!((bend.angle - FRAC_PI_2).abs() < 1e-9);
        assert!((bend.inner_radius - r).abs() < 1e-9);
        for (line, x) in bend.lines.iter().zip([0.0, allowance]) {
            for p in [line.0, line.1] {
                assert!(
                    (p.x - x).abs() < 1e-7 && p.z.abs() < 1e-9,
                    "{line:?} at {x}"
                );
            }
            assert!((line.0.distance(line.1) - w).abs() < 1e-9);
        }
    }
}

/// A U channel: a base `l` long between two quarter bends up, each
/// leading to a side `h` high. Flat, it is `l + 2 h + π (r + k t)` long.
#[test]
fn a_u_channel_unfolds_to_one_strip() {
    let (l, h, r, t, w, k) = (8.0, 4.0, 1.5, 0.8, 3.0, 0.4);
    let c = r + t;
    let mut model = Model::new();
    let runs = [
        Run::To(l, 0.0),
        Run::Arc {
            centre: (l, c),
            radius: c,
            from: 1.5 * PI,
            to: 2.0 * PI,
        },
        Run::To(l + c, c + h),
        Run::To(l + r, c + h),
        Run::To(l + r, c),
        Run::Arc {
            centre: (l, c),
            radius: r,
            from: 2.0 * PI,
            to: 1.5 * PI,
        },
        Run::To(0.0, t),
        Run::Arc {
            centre: (0.0, c),
            radius: r,
            from: 1.5 * PI,
            to: PI,
        },
        Run::To(-r, c + h),
        Run::To(-c, c + h),
        Run::To(-c, c),
        Run::Arc {
            centre: (0.0, c),
            radius: c,
            from: PI,
            to: 1.5 * PI,
        },
    ];
    let part = sheet(&mut model, (0.0, 0.0), &runs, w);
    let fixed = bottom(&model, &part);
    let flat = ogeom_offset::unfold_sheet(&mut model, &part, &fixed, k, T).unwrap();
    let diagnosis = ogeom_algo::check(&model, &flat.shape, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
    let length = l + 2.0 * h + PI * (r + k * t);
    let (got, want) = (volume(&model, &flat.shape), length * w * t);
    assert!((got - want).abs() < 1e-9 * want, "{got} against {want}");
    assert_eq!(flat.bends.len(), 2);
}

/// A flat plate is its own flat pattern.
#[test]
fn a_plate_unfolds_to_itself() {
    let mut model = Model::new();
    let plate = ogeom_algo::make_box(&mut model, Frame::WORLD, (7.0, 3.0, 0.5), T)
        .unwrap()
        .shape;
    let fixed = bottom(&model, &plate);
    let flat = ogeom_offset::unfold_sheet(&mut model, &plate, &fixed, 0.5, T).unwrap();
    assert!((flat.thickness - 0.5).abs() < 1e-12);
    assert!(flat.bends.is_empty());
    let (got, want) = (volume(&model, &flat.shape), 7.0 * 3.0 * 0.5);
    assert!((got - want).abs() < 1e-9 * want, "{got} against {want}");
}

/// A block with one bottom edge rounded is no sheet: the round, tangent to
/// the bottom, has no coaxial face a thickness across it. A K-factor
/// outside `[0, 1]` is refused too.
#[test]
fn a_part_that_is_not_one_sheet_is_refused_by_name() {
    let mut model = Model::new();
    let block = ogeom_algo::make_box(&mut model, Frame::WORLD, (6.0, 4.0, 3.0), T)
        .unwrap()
        .shape;
    let edge = ogeom_topo::explore_unique(&model, &block, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .find(|e| {
            let b = ogeom_algo::shape_bounds(&model, e, T).unwrap();
            let (lo, hi) = (b.low().unwrap(), b.high().unwrap());
            hi.z.abs() < 1e-6 && lo.x.abs() < 1e-6 && hi.x.abs() < 1e-6
        })
        .unwrap();
    let rounded = ogeom_fillet::BlendRequest::new()
        .round([edge], 1.0)
        .build(&mut model, &block, T)
        .unwrap()
        .shape;
    let fixed = bottom(&model, &rounded);
    let refused = ogeom_offset::unfold_sheet(&mut model, &rounded, &fixed, 0.5, T);
    let Err(OgeomError::Construction(cause)) = &refused else {
        panic!("{refused:?}");
    };
    assert!(
        cause.to_string().contains("not a sheet of one thickness"),
        "{cause}"
    );
    let under = bottom(&model, &block);
    let refused = ogeom_offset::unfold_sheet(&mut model, &block, &under, 1.5, T);
    assert!(
        matches!(refused, Err(OgeomError::Construction(_))),
        "{refused:?}"
    );
}
