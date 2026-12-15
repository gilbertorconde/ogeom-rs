//! Slots and keyways found by their width, and removed by the sets found:
//! each removal measured against the solid's closed-form volume before the
//! slot was cut.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use core::f64::consts::PI;
use ogeom::core::Tolerances;
use ogeom::heal::{FoundFeature, find_slots};
use ogeom::math::{Direction, Frame, Point, Vector};
use ogeom::mesh::Deflection;
use ogeom::topo::{Model, Shape};

const T: Tolerances = Tolerances::millimetres();

fn volume(model: &Model, shape: &Shape) -> f64 {
    ogeom::algo::volume_properties(model, shape, Deflection::default(), T)
        .unwrap()
        .mass
}

fn at(x: f64, y: f64, z: f64) -> Frame {
    Frame::new(Point::new(x, y, z), Direction::Z, Direction::X, T).unwrap()
}

fn cuboid(model: &mut Model, (x, y, z): (f64, f64, f64), size: (f64, f64, f64)) -> Shape {
    ogeom::algo::make_box(model, at(x, y, z), size, T)
        .unwrap()
        .shape
}

fn cut(model: &mut Model, from: &Shape, tool: &Shape) -> Shape {
    ogeom::boolean::cut(model, from, tool, T).unwrap().shape
}

/// A shaft of radius 10 and length 40 along x.
fn shaft(model: &mut Model) -> Shape {
    let frame = Frame::new(Point::ORIGIN, Direction::X, Direction::Y, T).unwrap();
    ogeom::algo::make_cylinder(model, frame, 10.0, 40.0, T)
        .unwrap()
        .shape
}

const SHAFT: f64 = PI * 100.0 * 40.0;

/// The one slot found, of `faces` faces and width `width`; removing it
/// gives back `whole`.
fn found_and_removed(
    model: &mut Model,
    part: &Shape,
    bound: f64,
    (faces, width): (usize, f64),
    whole: f64,
) -> FoundFeature {
    let slots = find_slots(model, part, bound, T).unwrap();
    assert_eq!(slots.len(), 1, "{slots:?}");
    let slot = slots[0].clone();
    assert_eq!(slot.faces.len(), faces, "{slot:?}");
    assert!((slot.size - width).abs() < 1e-9, "{}", slot.size);
    let filled = ogeom::boolean::remove_faces(model, part, &slot.faces, T).unwrap();
    let got = volume(model, &filled.shape);
    assert!((got - whole).abs() < whole * 1e-9, "{got} against {whole}");
    slot
}

/// A stadium prism standing on `base`: a rectangle `length` long along x
/// with semicircular ends of radius `r` about `base` and `base + length x`,
/// extruded `height` up.
fn stadium(model: &mut Model, base: Point, length: f64, r: f64, height: f64) -> Shape {
    use ogeom::geom::{CircleCurve, Curve, Curve3d as _, LineCurve, PlaneSurface};
    use ogeom::math::{Circle, Plane};
    let at = |x: f64, y: f64| Point::new(base.x + x, base.y + y, base.z);
    let tl = ogeom::algo::make_vertex(model, at(0.0, r)).shape;
    let tr = ogeom::algo::make_vertex(model, at(length, r)).shape;
    let br = ogeom::algo::make_vertex(model, at(length, -r)).shape;
    let bl = ogeom::algo::make_vertex(model, at(0.0, -r)).shape;
    let arc = |model: &mut Model, centre: Point, x: Direction, from: &Shape, to: &Shape| {
        let frame = Frame::new(centre, Direction::Z, x, T).unwrap();
        let curve = Curve::Circle(CircleCurve::new(Circle::new(frame, r, T).unwrap()));
        ogeom::algo::make_edge_between(model, curve, (0.0, PI), from, to, T)
            .unwrap()
            .shape
    };
    let seg = |model: &mut Model, from: (&Shape, Point), to: (&Shape, Point)| {
        let curve = Curve::Line(LineCurve::segment(from.1, to.1, T).unwrap());
        let domain = curve.domain();
        ogeom::algo::make_edge_between(model, curve, domain, from.0, to.0, T)
            .unwrap()
            .shape
    };
    let top = seg(model, (&tl, at(0.0, r)), (&tr, at(length, r)));
    let down = Direction::new(Vector::new(0.0, -1.0, 0.0), T).unwrap();
    let right = arc(model, at(length, 0.0), down, &br, &tr);
    let bottom = seg(model, (&br, at(length, -r)), (&bl, at(0.0, -r)));
    let left = arc(model, at(0.0, 0.0), Direction::Y, &tl, &bl);
    let plane = PlaneSurface::over(
        Plane::through(base, Direction::Z),
        (-100.0, 100.0),
        (-100.0, 100.0),
    )
    .unwrap();
    let face = ogeom::algo::make_face_with_pcurves(
        model,
        plane.into(),
        &[vec![left, bottom.reversed(), right, top.reversed()]],
        T,
    )
    .unwrap()
    .shape;
    ogeom::algo::make_prism(model, &face, Vector::new(0.0, 0.0, height), T)
        .unwrap()
        .shape
}

/// A milled keyway 4 wide and 2.5 deep in the shaft's top, its ends half
/// cylinders of radius 2 about x = 16 and x = 24: two walls, the floor and
/// two round ends. Removing them gives back the whole shaft.
#[test]
fn a_closed_keyway_with_round_ends_is_found_and_removed() {
    let mut model = Model::new();
    let shaft = shaft(&mut model);
    let cutter = stadium(&mut model, Point::new(16.0, 0.0, 7.5), 8.0, 2.0, 5.0);
    let part = cut(&mut model, &shaft, &cutter);
    found_and_removed(&mut model, &part, 5.0, (5, 4.0), SHAFT);
    assert!(find_slots(&model, &part, 3.9, T).unwrap().is_empty());
}

/// A racetrack slot 6 wide through a plate 40 x 20 x 10, its round ends of
/// radius 3 about x = 12 and x = 28: two walls and two round ends, no
/// floor.
#[test]
fn a_racetrack_slot_through_a_plate_is_found_and_removed() {
    let mut model = Model::new();
    let plate = cuboid(&mut model, (0.0, 0.0, 0.0), (40.0, 20.0, 10.0));
    let cutter = stadium(&mut model, Point::new(12.0, 10.0, -1.0), 16.0, 3.0, 12.0);
    let part = cut(&mut model, &plate, &cutter);
    found_and_removed(&mut model, &part, 6.0, (4, 6.0), 8000.0);
}

/// A keyway 4 wide and 2.5 deep run out of the shaft's far end, its near
/// end flat at x = 30: two walls, the floor and the one end.
#[test]
fn an_end_keyway_open_at_one_end_is_found_and_removed() {
    let mut model = Model::new();
    let shaft = shaft(&mut model);
    let cutter = cuboid(&mut model, (30.0, -2.0, 7.5), (12.0, 4.0, 5.0));
    let part = cut(&mut model, &shaft, &cutter);
    found_and_removed(&mut model, &part, 5.0, (4, 4.0), SHAFT);
}

/// A groove 4 wide and 4 deep across a plate 40 x 20 x 10, open at both
/// ends: two walls and the floor. Wider than the bound, it is not found.
#[test]
fn a_through_groove_in_a_plate_is_found_by_its_width_and_removed() {
    let mut model = Model::new();
    let plate = cuboid(&mut model, (0.0, 0.0, 0.0), (40.0, 20.0, 10.0));
    let cutter = cuboid(&mut model, (-1.0, 8.0, 6.0), (42.0, 4.0, 5.0));
    let part = cut(&mut model, &plate, &cutter);
    assert!(find_slots(&model, &part, 3.9, T).unwrap().is_empty());
    found_and_removed(&mut model, &part, 4.0, (3, 4.0), 8000.0);
}

/// A pocket 6 x 6 x 3 in a block 20 x 20 x 10: both pairs of walls are 6
/// apart, and the pocket is found once, its four walls and floor.
#[test]
fn a_pocket_square_in_plan_is_found_once() {
    let mut model = Model::new();
    let block = cuboid(&mut model, (0.0, 0.0, 0.0), (20.0, 20.0, 10.0));
    let cutter = cuboid(&mut model, (7.0, 7.0, 7.0), (6.0, 6.0, 4.0));
    let part = cut(&mut model, &block, &cutter);
    found_and_removed(&mut model, &part, 6.0, (5, 6.0), 4000.0);
}

/// A step has one wall, and a dovetail groove's walls lean: neither is a
/// slot.
#[test]
fn a_step_and_a_dovetail_are_not_slots() {
    let mut model = Model::new();
    let block = cuboid(&mut model, (0.0, 0.0, 0.0), (20.0, 20.0, 10.0));
    let step = cuboid(&mut model, (10.0, -1.0, 5.0), (11.0, 22.0, 6.0));
    let stepped = cut(&mut model, &block, &step);
    assert!(find_slots(&model, &stepped, 50.0, T).unwrap().is_empty());

    // A dovetail along x, 4 wide at the top face and 6 at its floor 3 down,
    // its walls carried on past the top.
    let ring = [
        (8.0 + 1.0 / 3.0, 11.0),
        (7.0, 7.0),
        (13.0, 7.0),
        (12.0 - 1.0 / 3.0, 11.0),
    ]
    .map(|(y, z)| Point::new(-1.0, y, z));
    let wire = ogeom::algo::make_polygon(&mut model, &ring, true, T)
        .unwrap()
        .shape;
    let profile = ogeom::algo::make_face(
        &mut model,
        ogeom::geom::PlaneSurface::new(ogeom::math::Plane::new(
            Frame::new(Point::new(-1.0, 0.0, 0.0), Direction::X, Direction::Y, T).unwrap(),
        ))
        .into(),
        &[wire],
        T,
    )
    .unwrap()
    .shape;
    let tool = ogeom::algo::make_prism(&mut model, &profile, Vector::new(22.0, 0.0, 0.0), T)
        .unwrap()
        .shape;
    let tool = if volume(&model, &tool) < 0.0 {
        tool.reversed()
    } else {
        tool
    };
    let dovetailed = cut(&mut model, &block, &tool);
    let want = 4000.0 - 20.0 * (4.0 + 6.0) / 2.0 * 3.0;
    assert!((volume(&model, &dovetailed) - want).abs() < 1e-6);
    assert!(find_slots(&model, &dovetailed, 50.0, T).unwrap().is_empty());
}
