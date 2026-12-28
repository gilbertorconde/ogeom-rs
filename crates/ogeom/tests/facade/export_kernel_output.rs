//! Ordinary kernel output through both exchange formats: a filleted solid
//! and a boolean result write to IGES and STEP with nothing refused or
//! left out, and read back with the volume each has in closed form.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom::core::Tolerances;
use ogeom::geom::Curve3d as _;
use ogeom::math::{Direction, Frame, Point};
use ogeom::mesh::Deflection;
use ogeom::topo::{EdgeRepr, Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

fn volume(model: &Model, shape: &Shape) -> f64 {
    ogeom::algo::volume_properties(model, shape, Deflection::default(), T)
        .unwrap()
        .mass
}

/// Write `solid` to IGES and to STEP, read each back, and check that the
/// writers report nothing left out and that the one solid each reads has
/// `expected` volume.
fn both_ways(model: Model, solid: Shape, expected: f64) {
    let before = volume(&model, &solid);
    assert!(
        (before - expected).abs() <= 1e-9 * expected,
        "{before} for {expected}"
    );
    let mut document = ogeom::doc::Document::over(model);
    document.add_part("part", solid);
    let written = ogeom::io::write_iges_reported(&document, T).unwrap();
    assert!(written.warnings.is_empty(), "{:?}", written.warnings);
    let iges = ogeom::io::read_iges(&written.text, T).unwrap();
    assert!(
        iges.report.warnings.is_empty(),
        "{:?}",
        iges.report.warnings
    );
    assert_eq!(iges.solids.len(), 1);
    let step = ogeom::io::read_step(&ogeom::io::write_step(&document, T).unwrap(), T).unwrap();
    assert!(
        step.report.warnings.is_empty(),
        "{:?}",
        step.report.warnings
    );
    assert_eq!(step.solids.len(), 1);
    for (format, back, solid) in [
        ("IGES", &iges.document, &iges.solids[0]),
        ("STEP", &step.document, &step.solids[0]),
    ] {
        let after = volume(back.model(), solid);
        assert!(
            (after - expected).abs() <= 1e-9 * expected,
            "{format}: {after} for {expected}"
        );
    }
}

/// The edge of `shape` whose midpoint is nearest `near`.
fn edge_near(model: &Model, shape: &Shape, near: Point) -> Shape {
    let mid = |e: &Shape| {
        let data = model.node(e).unwrap().data().as_edge().unwrap();
        let Some(EdgeRepr::Curve3d { curve, range, .. }) = data.curve3d() else {
            return f64::INFINITY;
        };
        model
            .geometry()
            .curve(*curve)
            .unwrap()
            .point_at(f64::midpoint(range.0, range.1), T)
            .unwrap()
            .distance(near)
    };
    explore_unique(model, shape, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .min_by(|a, b| mid(a).total_cmp(&mid(b)))
        .unwrap()
}

/// A 40 by 30 by 12 block with one 40-long top edge rounded to radius 2:
/// the round takes `r^2 - pi r^2 / 4` of section along the edge.
#[test]
fn a_filleted_block_goes_out_whole_either_way() {
    let mut model = Model::new();
    let block = ogeom::algo::make_box(&mut model, Frame::WORLD, (40.0, 30.0, 12.0), T)
        .unwrap()
        .shape;
    let edge = edge_near(&model, &block, Point::new(20.0, 0.0, 12.0));
    let rounded = ogeom::fillet::BlendRequest::new()
        .round([edge], 2.0)
        .build(&mut model, &block, T)
        .unwrap()
        .shape;
    let r: f64 = 2.0;
    let expected = 40.0 * 30.0 * 12.0 - 40.0 * (r * r - std::f64::consts::PI * r * r / 4.0);
    both_ways(model, rounded, expected);
}

/// A 30 by 20 by 10 block drilled through by a cylinder of radius 4.
#[test]
fn a_drilled_block_goes_out_whole_either_way() {
    let mut model = Model::new();
    let block = ogeom::algo::make_box(&mut model, Frame::WORLD, (30.0, 20.0, 10.0), T)
        .unwrap()
        .shape;
    let frame = Frame::new(Point::new(15.0, 10.0, -1.0), Direction::Z, Direction::X, T).unwrap();
    let drill = ogeom::algo::make_cylinder(&mut model, frame, 4.0, 12.0, T)
        .unwrap()
        .shape;
    let drilled = ogeom::boolean::cut(&mut model, &block, &drill, T)
        .unwrap()
        .shape;
    let expected = 30.0 * 20.0 * 10.0 - std::f64::consts::PI * 16.0 * 10.0;
    both_ways(model, drilled, expected);
}
