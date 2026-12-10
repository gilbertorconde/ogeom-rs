//! A drill whose wall runs beside an edge of the part within the hug
//! width, crossing the edge only between its vertices.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_core::Tolerances;
use ogeom_math::{Direction, Frame, Point};
use ogeom_topo::{Model, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// A drill of radius 1 lying along a 10 block's top edge, four long and
/// clear of the block's corners, its axis raised so its wall runs a
/// thousandth inside the top face and 5e-7 inside the side. Its sections
/// hug the edge and cross it only between its vertices: no crossing is
/// kept apart from a corner, so no section states the hug's stand-off.
/// The cut is valid and its edges carry the sections' own tolerance,
/// 6.0e-7 at most; a section stating the stand-off reads 7.25e-7.
#[test]
fn a_hug_with_no_corner_keeps_its_section_s_tolerance() {
    let mut m = Model::new();
    let block = ogeom_algo::make_box(&mut m, Frame::WORLD, (10.0, 10.0, 10.0), T)
        .unwrap()
        .shape;
    let inside: f64 = 1e-3;
    let raised = (1.0 - inside * inside).sqrt();
    let axis = Frame::new(
        Point::new(10.0, 3.0, 10.0 + raised),
        Direction::Y,
        Direction::X,
        T,
    )
    .unwrap();
    let drill = ogeom_algo::make_cylinder(&mut m, axis, 1.0, 4.0, T)
        .unwrap()
        .shape;
    let cut = ogeom_bool::cut(&mut m, &block, &drill, T).unwrap();
    let found = ogeom_algo::check(&m, &cut.shape, T).unwrap();
    assert!(found.is_valid(), "{found}");
    let widest = explore_unique(&m, &cut.shape, ShapeType::Edge)
        .unwrap()
        .iter()
        .map(|e| {
            m.node(e)
                .unwrap()
                .data()
                .tolerance()
                .map_or(0.0, |t| t.get())
        })
        .fold(0.0, f64::max);
    assert!(widest <= 6.002e-7, "an edge carries {widest:e}");
}
