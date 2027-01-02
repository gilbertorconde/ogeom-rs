//! Blends on faces whose wires are stated another way: a wire held turned
//! over, its edges listed from last to first, and a hole listed before the
//! outer boundary. The boundary is the same, so the blend is.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use core::f64::consts::{PI, TAU};
use ogeom_core::Tolerances;
use ogeom_fillet::BlendRequest;
use ogeom_geom::Curve3d as _;
use ogeom_math::{Direction, Frame, Point, Vector};
use ogeom_topo::{Model, Orientation, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// The ways to state a face's wires: each turned over in its face, and the
/// last listed first.
const STATED: [(bool, bool); 4] = [(false, false), (true, false), (false, true), (true, true)];

fn volume(model: &Model, shape: &Shape) -> f64 {
    ogeom_algo::volume_properties(model, shape, ogeom_mesh::Deflection::default(), T)
        .unwrap()
        .mass
}

/// `solid` with every face built again on the same edges, its wires turned
/// over and listed last to first as asked.
fn restated(model: &mut Model, solid: &Shape, (turned, last_first): (bool, bool)) -> Shape {
    let forward = |s: &Shape| s.oriented(Orientation::Forward);
    let mut shells = Vec::new();
    for shell in model.children_of(&forward(solid)).unwrap() {
        let mut faces = Vec::new();
        for face in model.children_of(&forward(&shell)).unwrap() {
            let data = model.node(&face).unwrap().data().as_face().unwrap().clone();
            let mut wires = model.children_of(&forward(&face)).unwrap();
            if turned {
                for wire in &mut wires {
                    let mut edges = model.children_of(&forward(wire)).unwrap();
                    edges.reverse();
                    let edges: Vec<Shape> = edges.iter().map(Shape::reversed).collect();
                    let sense = wire.orientation().reversed();
                    *wire = model.add_wire(&edges).unwrap().oriented(sense);
                }
            }
            if last_first {
                wires.reverse();
            }
            let built = model.add_face(data, &wires).unwrap();
            faces.push(built.oriented(face.orientation()));
        }
        let built = model.add_shell(&faces).unwrap();
        shells.push(built.oriented(shell.orientation()));
    }
    let built = model.add_solid(&shells).unwrap();
    assert!(ogeom_algo::check(model, &built, T).unwrap().is_valid());
    built
}

/// The edges of `solid` whose ends and middle all pass `on`.
fn edges_where(model: &Model, solid: &Shape, on: impl Fn(Point) -> bool) -> Vec<Shape> {
    let mut found = explore_unique(model, solid, ShapeType::Edge).unwrap();
    found.retain(|e| {
        let (c, (a, b)) = ogeom_algo::placed_edge_curve(model, e, T).unwrap().unwrap();
        [a, f64::midpoint(a, b), b]
            .iter()
            .all(|t| on(c.point_at(*t, T).unwrap()))
    });
    found
}

/// An upright frame at `(x, y, z)`.
fn upright(x: f64, y: f64, z: f64) -> Frame {
    Frame::new(Point::new(x, y, z), Direction::Z, Direction::X, T).unwrap()
}

/// A plate `10 s` by `8 s` by `3 s` with a drum of radius `1.5 s` cut
/// through it, or standing on it two high.
fn plate(model: &mut Model, s: f64, boss: bool) -> Shape {
    let block = ogeom_algo::make_box(model, Frame::WORLD, (10.0 * s, 8.0 * s, 3.0 * s), T)
        .unwrap()
        .shape;
    let foot = if boss { s } else { -s };
    let drum = ogeom_algo::make_cylinder(
        model,
        upright(4.0 * s, 4.0 * s, foot),
        1.5 * s,
        if boss { 4.0 * s } else { 6.0 * s },
        T,
    )
    .unwrap()
    .shape;
    if boss {
        ogeom_bool::fuse(model, &block, &drum, T).unwrap().shape
    } else {
        ogeom_bool::cut(model, &block, &drum, T).unwrap().shape
    }
}

/// The edges where the drum meets the plate's top.
fn mouth(model: &Model, solid: &Shape, s: f64) -> Vec<Shape> {
    let on = |p: Point| {
        let r = (p.x - 4.0 * s).hypot(p.y - 4.0 * s);
        (p.z - 3.0 * s).abs() < 1e-6 * s && (r - 1.5 * s).abs() < 1e-6 * s
    };
    let found = edges_where(model, solid, on);
    assert!(!found.is_empty());
    found
}

#[test]
fn a_bore_s_mouth_and_a_boss_s_foot_round_however_the_wires_are_stated() {
    for s in [0.01, 1.0, 100.0] {
        for boss in [false, true] {
            for stated in STATED {
                let mut model = Model::new();
                let solid = plate(&mut model, s, boss);
                let solid = restated(&mut model, &solid, stated);
                let before = volume(&model, &solid);
                let (wall, r) = (1.5 * s, 0.4 * s);
                let edges = mouth(&model, &solid, s);
                let built = BlendRequest::new()
                    .round(edges, r)
                    .build(&mut model, &solid, T)
                    .unwrap_or_else(|e| panic!("scale {s}, boss {boss}, {stated:?}: {e}"));
                assert!(
                    ogeom_algo::check(&model, &built.shape, T)
                        .unwrap()
                        .is_valid()
                );
                // The corner's square less the ball's quarter disc, both
                // outside the drum, turned about its axis: taken from a
                // bore's mouth, added at a boss's foot.
                let square = r * r * (wall + r / 2.0);
                let quarter = PI * r * r / 4.0 * (wall + r) - r * r * r / 3.0;
                let ring = TAU * (square - quarter);
                let exact = if boss { ring } else { -ring };
                let off = (volume(&model, &built.shape) - before - exact).abs() / before;
                assert!(off < 1e-9, "scale {s}, boss {boss}, {stated:?}: {off:e}");
            }
        }
    }
}

#[test]
fn a_bore_s_mouth_and_the_plate_s_rim_round_together_however_the_wires_are_stated() {
    let r = 0.4;
    for stated in STATED {
        let mut model = Model::new();
        let solid = plate(&mut model, 1.0, false);
        let solid = restated(&mut model, &solid, stated);
        let before = volume(&model, &solid);
        let edges = edges_where(&model, &solid, |p| (p.z - 3.0).abs() < 1e-9);
        let built = BlendRequest::new()
            .round(edges, r)
            .build(&mut model, &solid, T)
            .unwrap_or_else(|e| panic!("{stated:?}: {e}"));
        assert!(
            ogeom_algo::check(&model, &built.shape, T)
                .unwrap()
                .is_valid()
        );
        // The bore's ring as above. Of the four straight rounds, the corner
        // section `(1 - pi/4) r^2` along each side; two meet over each
        // plate corner, where the four pieces of their overlap make the
        // square's `4 t^2` over the height, `t = r - sqrt(r^2 - h^2)`.
        let square = r * r * (1.5 + r / 2.0);
        let quarter = PI * r * r / 4.0 * (1.5 + r) - r * r * r / 3.0;
        let along = (1.0 - PI / 4.0) * r * r * 36.0;
        let shared = 4.0 * r * r * r * (1.0 - PI / 2.0 + 2.0 / 3.0);
        let exact = shared - along - TAU * (square - quarter);
        let off = (volume(&model, &built.shape) - before - exact).abs() / before;
        assert!(off < 1e-9, "{stated:?}: {off:e}");
    }
}

/// A block with a step cut out of one top corner, 3 high and 4 deep, its
/// riser bored through: the riser's face ends on the step's floor below and
/// holds the bore's mouth.
fn stepped(model: &mut Model) -> Shape {
    let block = ogeom_algo::make_box(model, Frame::WORLD, (12.0, 10.0, 8.0), T)
        .unwrap()
        .shape;
    let step = ogeom_algo::make_box(model, upright(8.0, -1.0, 5.0), (9.0, 12.0, 9.0), T)
        .unwrap()
        .shape;
    let along = Frame::new(Point::new(-1.0, 5.0, 6.5), Direction::X, Direction::Y, T).unwrap();
    let drum = ogeom_algo::make_cylinder(model, along, 0.5, 20.0, T)
        .unwrap()
        .shape;
    let block = ogeom_bool::cut(model, &block, &step, T).unwrap().shape;
    ogeom_bool::cut(model, &block, &drum, T).unwrap().shape
}

#[test]
fn a_bevel_past_the_floor_is_refused_however_the_wires_are_stated() {
    for stated in STATED {
        let mut model = Model::new();
        let solid = stepped(&mut model);
        let solid = restated(&mut model, &solid, stated);
        let crest = edges_where(&model, &solid, |p| {
            (p.x - 8.0).abs() < 1e-9 && (p.z - 8.0).abs() < 1e-9
        });
        assert_eq!(crest.len(), 1);
        let refusal = BlendRequest::new()
            .chamfer(crest, 3.5)
            .build(&mut model, &solid, T)
            .unwrap_err()
            .to_string();
        assert!(
            refusal.contains("cut below the floor"),
            "{stated:?}: {refusal}"
        );
    }
}

/// A slit three hundredths wide goes slantwise through a drum's wall, far
/// from its chart's origin: the area its rim encloses there is below what
/// the integration settles. The drum's rim rounds to the closed form all
/// the same, the spandrel of the ball's arc turned about the drum's axis.
#[test]
fn a_hole_too_small_for_its_area_to_settle_leaves_the_rim_to_round() {
    let (radius, ball, slit) = (10.0, 1.0, 0.03);
    for tilt in [0.1_f64, 0.2] {
        let mut m = Model::new();
        let drum = ogeom_algo::make_cylinder(&mut m, upright(0.0, 0.0, -20.0), radius, 60.0, T)
            .unwrap()
            .shape;
        let along = Direction::new(Vector::new(0.0, -tilt.sin(), tilt.cos()), T).unwrap();
        let across = Frame::new(Point::new(-15.0, 0.0, 10.0), along, Direction::X, T).unwrap();
        let bar = ogeom_algo::make_box(&mut m, across, (10.0, slit, slit), T)
            .unwrap()
            .shape;
        let solid = ogeom_bool::cut(&mut m, &drum, &bar, T).unwrap().shape;
        let rim = edges_where(&m, &solid, |p| (p.z - 40.0).abs() < 1e-6);
        let before = volume(&m, &solid);
        let built = BlendRequest::new()
            .round(rim, ball)
            .build(&mut m, &solid, T)
            .unwrap_or_else(|e| panic!("tilt {tilt}: {e}"));
        let spandrel = ball * ball * (1.0 - PI / 4.0);
        let corner = ball * (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI));
        let taken = TAU * (radius - corner) * spandrel;
        let got = before - volume(&m, &built.shape);
        // Of a solid of 1.9e4, to the integration's own rounding.
        assert!((got - taken).abs() < 1e-7, "tilt {tilt}: {got} for {taken}");
    }
}
