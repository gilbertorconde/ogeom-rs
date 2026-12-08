//! Shells and inward offsets moved past a convex round's radius: the round
//! has no place in the cavity, which takes the sharp edge's corner, while
//! the outer skin keeps the round.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use core::f64::consts::PI;

use ogeom_core::Tolerances;
use ogeom_math::{Frame, Point};
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

fn volume(model: &Model, shape: &Shape) -> f64 {
    ogeom_algo::volume_properties(
        model,
        shape,
        ogeom_mesh::Deflection::with_chord(1e-4).unwrap(),
        T,
    )
    .unwrap()
    .mass
}

fn valid(model: &Model, shape: &Shape) {
    let diagnosis = ogeom_algo::check(model, shape, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
}

/// A 40 x 30 x 20 box with the edges `pick` chooses rounded at `r`.
fn rounded(model: &mut Model, r: f64, pick: impl Fn(Point, Point) -> bool) -> Shape {
    let block = ogeom_algo::make_box(model, Frame::WORLD, (40.0, 30.0, 20.0), T)
        .unwrap()
        .shape;
    let edges: Vec<Shape> = explore_unique(model, &block, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            let (a, b) = ogeom_algo::edge_vertices(model, e).unwrap().unwrap();
            let at = |v: &Shape| {
                let d = model.node(v).unwrap().data().as_vertex().unwrap().point;
                v.transform(model.datums()).unwrap().apply(d)
            };
            pick(at(&a), at(&b))
        })
        .collect();
    ogeom_fillet::BlendRequest::new()
        .round(edges, r)
        .build(model, &block, T)
        .unwrap()
        .shape
}

/// The box's top face.
fn top(model: &Model, shape: &Shape) -> Shape {
    explore_unique(model, shape, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| {
            let b = ogeom_algo::tight_bounds(model, f, T).unwrap();
            (b.low().unwrap().z - 20.0).abs() < 1e-9 && (b.high().unwrap().z - 20.0).abs() < 1e-9
        })
        .expect("the top face")
}

fn on_bottom(a: Point, b: Point) -> bool {
    a.z.abs() < 1e-9 && b.z.abs() < 1e-9
}

/// The bottom loop rounded at radius 1 and the box hollowed 1.5 thick,
/// open at the top: the shell is the rounded part less the sharp box's
/// cavity, `[1.5, 38.5] x [1.5, 28.5] x [1.5, 20]`, which the rounds do
/// not reach. A wall as thick as the radius gives the sharp cavity too.
#[test]
fn a_shell_thicker_than_a_bottom_round_takes_the_sharp_cavity() {
    for (wall, cavity) in [(1.5, 37.0 * 27.0 * 18.5), (1.0, 38.0 * 28.0 * 19.0)] {
        let mut model = Model::new();
        let part = rounded(&mut model, 1.0, on_bottom);
        let open = top(&model, &part);
        let shell =
            ogeom_offset::make_thick_solid(&mut model, &part, std::slice::from_ref(&open), wall, T)
                .unwrap();
        valid(&model, &shell.shape);
        let want = volume(&model, &part) - cavity;
        let got = volume(&model, &shell.shape);
        assert!(
            (got - want).abs() < 1e-6 * want,
            "wall {wall}: {got} against {want}"
        );
        assert!(shell.history.is_deleted(&open));
    }
}

/// Every edge rounded at radius 1 and the box hollowed 2 thick, open at
/// the top: the outer skin is the rounded box, the box shrunk by its
/// radius and swept by a ball, and the cavity the sharp box's.
#[test]
fn a_shell_thicker_than_every_round_takes_the_sharp_cavity() {
    let mut model = Model::new();
    let part = rounded(&mut model, 1.0, |_, _| true);
    let open = top(&model, &part);
    let shell =
        ogeom_offset::make_thick_solid(&mut model, &part, std::slice::from_ref(&open), 2.0, T)
            .unwrap();
    valid(&model, &shell.shape);
    let (a, b, c, r) = (38.0_f64, 28.0_f64, 18.0_f64, 1.0_f64);
    let solid = a * b * c
        + 2.0 * r * (a * b + b * c + a * c)
        + PI * r * r * (a + b + c)
        + 4.0 / 3.0 * PI * r.powi(3);
    let want = solid - 36.0 * 26.0 * 18.0;
    let got = volume(&model, &shell.shape);
    assert!((got - want).abs() < 1e-6 * want, "{got} against {want}");
}

/// Offset inward 1.5, the bottom round of radius 1 vanishes: the offset
/// is the sharp box's, `[1.5, 38.5] x [1.5, 28.5] x [1.5, 18.5]`.
#[test]
fn an_inward_offset_past_a_round_is_the_sharp_offset() {
    let mut model = Model::new();
    let part = rounded(&mut model, 1.0, on_bottom);
    let shrunk = ogeom_offset::offset_shape(&mut model, &part, -1.5, T).unwrap();
    valid(&model, &shrunk.shape);
    let want = 37.0 * 27.0 * 17.0;
    let got = volume(&model, &shrunk.shape);
    assert!((got - want).abs() < 1e-6 * want, "{got} against {want}");
}

/// A base 4 x 3 x 1 with an upright 0.4 x 3 x 3 flush with its end at
/// x = 4, the base's upright edge at the origin rounded at 0.2, hollowed
/// 0.3 thick open at the base's top. The wall is thicker than the round,
/// and the upright is too thin to hold a cavity and stays solid. The
/// cavity is the sharp base's inside, [0.3, 3.7] x [0.3, 2.7] x [0.3, 1],
/// and the outer skin keeps the round, which takes `r^2 (1 - pi/4)` per
/// unit of its unit height.
#[test]
fn a_shell_past_a_round_and_through_a_thin_upright_takes_both() {
    let mut model = Model::new();
    let base = ogeom_algo::make_box(&mut model, Frame::WORLD, (4.0, 3.0, 1.0), T)
        .unwrap()
        .shape;
    let at = Frame::new(
        Point::new(3.6, 0.0, 0.0),
        ogeom_math::Direction::Z,
        ogeom_math::Direction::X,
        T,
    )
    .unwrap();
    let upright = ogeom_algo::make_box(&mut model, at, (0.4, 3.0, 3.0), T)
        .unwrap()
        .shape;
    let l = ogeom_bool::fuse(&mut model, &base, &upright, T)
        .unwrap()
        .shape;
    let corner: Vec<Shape> = explore_unique(&model, &l, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            let b = ogeom_algo::tight_bounds(&model, e, T).unwrap();
            let (lo, hi) = (b.low().unwrap(), b.high().unwrap());
            hi.x.abs() < 1e-9 && hi.y.abs() < 1e-9 && (hi.z - lo.z) > 0.5
        })
        .collect();
    assert_eq!(corner.len(), 1);
    let r = 0.2;
    let part = ogeom_fillet::BlendRequest::new()
        .round(corner, r)
        .build(&mut model, &l, T)
        .unwrap()
        .shape;
    let open = explore_unique(&model, &part, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| {
            let b = ogeom_algo::tight_bounds(&model, f, T).unwrap();
            let (lo, hi) = (b.low().unwrap(), b.high().unwrap());
            (lo.z - 1.0).abs() < 1e-9 && (hi.z - 1.0).abs() < 1e-9
        })
        .unwrap();
    let shell =
        ogeom_offset::make_thick_solid(&mut model, &part, std::slice::from_ref(&open), 0.3, T)
            .unwrap();
    valid(&model, &shell.shape);
    let whole = 4.0 * 3.0 * 1.0 + 0.4 * 3.0 * 2.0 - r * r * (1.0 - PI / 4.0);
    let want = whole - 3.4 * 2.4 * 0.7;
    let got = volume(&model, &shell.shape);
    assert!((got - want).abs() < 1e-6 * want, "{got} against {want}");
    assert!(shell.history.is_deleted(&open));
    let inside =
        ogeom_algo::classify_in_solid_exact(&model, &shell.shape, Point::new(2.0, 1.5, 0.9), T)
            .unwrap();
    assert_eq!(inside, ogeom_algo::Containment::Out);
}
