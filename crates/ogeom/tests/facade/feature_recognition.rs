//! Rounds, chamfers and holes found by their size, and removed by the
//! sets found: each removal measured against the block's closed-form
//! volume less the features left.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use core::f64::consts::PI;
use ogeom::core::Tolerances;
use ogeom::geom::{Curve3d as _, SurfaceGeometry};
use ogeom::heal::{FoundFeature, find_chamfers, find_holes, find_rounds};
use ogeom::math::{Direction, Frame, Point};
use ogeom::mesh::Deflection;
use ogeom::topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

fn volume(model: &Model, shape: &Shape) -> f64 {
    ogeom::algo::volume_properties(model, shape, Deflection::default(), T)
        .unwrap()
        .mass
}

/// The edge of `solid` whose curve's midpoint is nearest `at`.
fn edge_near(model: &Model, solid: &Shape, at: Point) -> Shape {
    let mut best: Option<(f64, Shape)> = None;
    for edge in explore_unique(model, solid, ShapeType::Edge).unwrap() {
        let data = model.node(&edge).unwrap().data().as_edge().unwrap();
        let Some(ogeom::topo::EdgeRepr::Curve3d { curve, range, .. }) = data.curve3d() else {
            continue;
        };
        let p = model
            .geometry()
            .curve(*curve)
            .unwrap()
            .point_at(f64::midpoint(range.0, range.1), T)
            .unwrap();
        if best.as_ref().is_none_or(|(d, _)| p.distance(at) < *d) {
            best = Some((p.distance(at), edge));
        }
    }
    best.unwrap().1
}

/// The basis surface of `face`.
fn surface_of<'m>(model: &'m Model, face: &Shape) -> &'m SurfaceGeometry {
    let data = model.node(face).unwrap().data().as_face().unwrap();
    let mut s = model.geometry().surface(data.surface).unwrap();
    while let SurfaceGeometry::Trimmed(t) = s {
        s = t.basis();
    }
    s
}

fn all_faces(found: &[FoundFeature]) -> Vec<Shape> {
    found.iter().flat_map(|f| f.faces.iter().cloned()).collect()
}

/// A 30 x 20 x 10 block, its four vertical edges rounded to radius 1, a
/// 4 mm hole drilled through its middle.
fn rounded_drilled_block(model: &mut Model) -> Shape {
    let block = ogeom::algo::make_box(model, Frame::WORLD, (30.0, 20.0, 10.0), T)
        .unwrap()
        .shape;
    let verticals: Vec<Shape> = [(0.0, 0.0), (30.0, 0.0), (0.0, 20.0), (30.0, 20.0)]
        .iter()
        .map(|&(x, y)| edge_near(model, &block, Point::new(x, y, 5.0)))
        .collect();
    let rounded = ogeom::fillet::BlendRequest::new()
        .round(verticals, 1.0)
        .build(model, &block, T)
        .unwrap()
        .shape;
    let at = Frame::new(Point::new(15.0, 10.0, -1.0), Direction::Z, Direction::X, T).unwrap();
    let drill = ogeom::algo::make_cylinder(model, at, 2.0, 12.0, T)
        .unwrap()
        .shape;
    ogeom::boolean::cut(model, &rounded, &drill, T)
        .unwrap()
        .shape
}

/// Each corner round leaves `(1 - pi/4) r^2` of the block's section
/// uncut; the hole takes `pi 2^2` of it, both over the 10 mm height.
const BLOCK: f64 = 6000.0;
const ROUNDS: f64 = 4.0 * (1.0 - PI / 4.0) * 10.0;
const HOLE: f64 = PI * 4.0 * 10.0;

#[test]
fn rounds_and_a_hole_are_found_by_size_and_removed() {
    let mut model = Model::new();
    let part = rounded_drilled_block(&mut model);
    assert!((volume(&model, &part) - (BLOCK - ROUNDS - HOLE)).abs() < 1e-6);

    // Four rounds, each its own tangent chain: they meet the lid and base
    // square, not each other.
    let rounds = find_rounds(&model, &part, 2.0, T).unwrap();
    assert_eq!(rounds.len(), 4, "{rounds:?}");
    for round in &rounds {
        assert_eq!(round.faces.len(), 1);
        assert!((round.size - 1.0).abs() < 1e-12, "{}", round.size);
        assert!(matches!(
            surface_of(&model, &round.faces[0]),
            SurfaceGeometry::Cylinder(c) if (c.cylinder().radius() - 1.0).abs() < 1e-12
        ));
    }
    assert!(find_rounds(&model, &part, 0.9, T).unwrap().is_empty());

    // The hole's wall, its radius 2: no round, since it meets its rims
    // square.
    let holes = find_holes(&model, &part, 5.0, T).unwrap();
    assert_eq!(holes.len(), 1, "{holes:?}");
    assert!((holes[0].size - 4.0).abs() < 1e-9, "{}", holes[0].size);
    for wall in &holes[0].faces {
        assert!(matches!(
            surface_of(&model, wall),
            SurfaceGeometry::Cylinder(c) if (c.cylinder().radius() - 2.0).abs() < 1e-12
        ));
    }
    assert!(find_holes(&model, &part, 3.9, T).unwrap().is_empty());
    assert!(find_chamfers(&model, &part, 5.0, T).unwrap().is_empty());

    let unrounded =
        ogeom::boolean::remove_faces(&mut model, &part, &all_faces(&rounds), T).unwrap();
    let got = volume(&model, &unrounded.shape);
    assert!((got - (BLOCK - HOLE)).abs() < 1e-6, "{got}");
    let filled = ogeom::boolean::remove_faces(&mut model, &part, &all_faces(&holes), T).unwrap();
    let got = volume(&model, &filled.shape);
    assert!((got - (BLOCK - ROUNDS)).abs() < 1e-6, "{got}");
}

#[test]
fn a_chamfer_is_found_by_its_width_and_removed() {
    let mut model = Model::new();
    let block = ogeom::algo::make_box(&mut model, Frame::WORLD, (30.0, 20.0, 10.0), T)
        .unwrap()
        .shape;
    let edge = edge_near(&model, &block, Point::new(15.0, 0.0, 10.0));
    let part = ogeom::fillet::BlendRequest::new()
        .chamfer([edge], 0.5)
        .build(&mut model, &block, T)
        .unwrap()
        .shape;
    // Cut 0.5 along both faces, the band is 0.5 sqrt 2 wide.
    let width = 0.5 * 2.0_f64.sqrt();
    let chamfers = find_chamfers(&model, &part, 1.0, T).unwrap();
    assert_eq!(chamfers.len(), 1, "{chamfers:?}");
    assert_eq!(chamfers[0].faces.len(), 1);
    assert!(
        (chamfers[0].size - width).abs() < 1e-9,
        "{}",
        chamfers[0].size
    );
    assert!(find_chamfers(&model, &part, 0.7, T).unwrap().is_empty());
    assert!(find_rounds(&model, &part, 5.0, T).unwrap().is_empty());
    assert!(find_holes(&model, &part, 50.0, T).unwrap().is_empty());

    let sharp = ogeom::boolean::remove_faces(&mut model, &part, &chamfers[0].faces, T).unwrap();
    let got = volume(&model, &sharp.shape);
    assert!((got - BLOCK).abs() < 1e-6, "{got}");
}

/// A blind hole's floor comes with its wall; a thin plate's sides, square
/// to both faces, are no chamfers.
#[test]
fn a_blind_hole_brings_its_floor_and_a_thin_plate_has_no_chamfer() {
    let mut model = Model::new();
    let plate = ogeom::algo::make_box(&mut model, Frame::WORLD, (20.0, 20.0, 0.5), T)
        .unwrap()
        .shape;
    assert!(find_chamfers(&model, &plate, 1.0, T).unwrap().is_empty());

    let block = ogeom::algo::make_box(&mut model, Frame::WORLD, (20.0, 20.0, 10.0), T)
        .unwrap()
        .shape;
    let at = Frame::new(Point::new(10.0, 10.0, 6.0), Direction::Z, Direction::X, T).unwrap();
    let drill = ogeom::algo::make_cylinder(&mut model, at, 1.5, 5.0, T)
        .unwrap()
        .shape;
    let part = ogeom::boolean::cut(&mut model, &block, &drill, T)
        .unwrap()
        .shape;
    let holes = find_holes(&model, &part, 3.0, T).unwrap();
    assert_eq!(holes.len(), 1, "{holes:?}");
    let floors = holes[0]
        .faces
        .iter()
        .filter(|f| matches!(surface_of(&model, f), SurfaceGeometry::Plane(_)))
        .count();
    assert_eq!(floors, 1, "the floor comes with the wall");
    let filled = ogeom::boolean::remove_faces(&mut model, &part, &holes[0].faces, T).unwrap();
    let got = volume(&model, &filled.shape);
    assert!((got - 4000.0).abs() < 1e-6, "{got}");
}
