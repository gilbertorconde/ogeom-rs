//! Pockets, cut-outs and pads of any outline found by the face loops that
//! hold them, and removed by the sets found: each removal measured against
//! the block's closed-form volume.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use core::f64::consts::PI;
use ogeom::core::Tolerances;
use ogeom::heal::{FoundFeature, find_loop_features};
use ogeom::math::{Direction, Frame, Plane, Point, Vector};
use ogeom::mesh::Deflection;
use ogeom::topo::{Model, Shape, ShapeType};

const T: Tolerances = Tolerances::millimetres();

fn volume(model: &Model, shape: &Shape) -> f64 {
    ogeom::algo::volume_properties(model, shape, Deflection::default(), T)
        .unwrap()
        .mass
}

fn boxed(model: &mut Model, corner: Point, size: (f64, f64, f64)) -> Shape {
    let at = Frame::new(corner, Direction::Z, Direction::X, T).unwrap();
    ogeom::algo::make_box(model, at, size, T).unwrap().shape
}

/// A prism over the polygon `corners`, all at one height, standing
/// `height` up.
fn prism(model: &mut Model, corners: &[Point], height: f64) -> Shape {
    let wire = ogeom::algo::make_polygon(model, corners, true, T)
        .unwrap()
        .shape;
    let edges =
        ogeom::topo::explore(model, &wire, ogeom::topo::Filter::OfType(ShapeType::Edge)).unwrap();
    let plane = ogeom::geom::PlaneSurface::new(Plane::through(corners[0], Direction::Z));
    let face = ogeom::algo::make_face_with_pcurves(model, plane.into(), &[edges], T)
        .unwrap()
        .shape;
    ogeom::algo::make_prism(model, &face, Vector::new(0.0, 0.0, height), T)
        .unwrap()
        .shape
}

/// The feature found of size `size`.
fn sized(found: &[FoundFeature], size: f64) -> &FoundFeature {
    found
        .iter()
        .find(|f| (f.size - size).abs() < 1e-6)
        .unwrap_or_else(|| panic!("no feature of size {size} in {found:?}"))
}

fn sizes(found: &[FoundFeature]) -> Vec<f64> {
    let mut s: Vec<f64> = found.iter().map(|f| f.size).collect();
    s.sort_by(f64::total_cmp);
    s
}

/// A 40 x 30 x 10 block with, from its lid, a rectangular pocket 8 x 6
/// sunk 4, a hexagonal hole through it, its corners 3 from its axis, and
/// a rectangular pad 6 x 6 standing 3 high.
const BLOCK: f64 = 12_000.0;
const POCKET: f64 = 8.0 * 6.0 * 4.0;
const PAD: f64 = 6.0 * 6.0 * 3.0;
/// A regular hexagon's area, its corners `r` from the middle.
fn hexagon(r: f64) -> f64 {
    1.5 * 3.0_f64.sqrt() * r * r
}

fn featured_block(model: &mut Model) -> Shape {
    let block = boxed(model, Point::ORIGIN, (40.0, 30.0, 10.0));
    let pocket = boxed(model, Point::new(5.0, 5.0, 6.0), (8.0, 6.0, 5.0));
    let part = ogeom::boolean::cut(model, &block, &pocket, T)
        .unwrap()
        .shape;
    let corners: Vec<Point> = (0..6)
        .map(|k| {
            let a = f64::from(k) * PI / 3.0;
            Point::new(30.0 + 3.0 * a.cos(), 15.0 + 3.0 * a.sin(), -1.0)
        })
        .collect();
    let bar = prism(model, &corners, 12.0);
    let part = ogeom::boolean::cut(model, &part, &bar, T).unwrap().shape;
    let pad = boxed(model, Point::new(5.0, 20.0, 10.0), (6.0, 6.0, 3.0));
    ogeom::boolean::fuse(model, &part, &pad, T).unwrap().shape
}

#[test]
fn a_pocket_a_hexagonal_hole_and_a_pad_are_found_by_size_and_removed() {
    let mut model = Model::new();
    let part = featured_block(&mut model);
    let hole = 10.0 * hexagon(3.0);
    let whole = BLOCK - POCKET - hole + PAD;
    assert!((volume(&model, &part) - whole).abs() < 1e-6);

    // Each size is its tight box's diagonal: the hexagon spans 6 across
    // its corners and 3 sqrt 3 across its flats.
    let pocket_size = (8.0_f64 * 8.0 + 6.0 * 6.0 + 4.0 * 4.0).sqrt();
    let hole_size = (6.0_f64 * 6.0 + 27.0 + 10.0 * 10.0).sqrt();
    let pad_size = (6.0_f64 * 6.0 + 6.0 * 6.0 + 3.0 * 3.0).sqrt();
    let found = find_loop_features(&model, &part, 20.0, T).unwrap();
    // The hole, held by the lid and the base, is found once.
    assert_eq!(found.len(), 3, "{found:?}");
    assert_eq!(sized(&found, pocket_size).faces.len(), 5, "walls and floor");
    assert_eq!(sized(&found, hole_size).faces.len(), 6, "six walls");
    assert_eq!(sized(&found, pad_size).faces.len(), 5, "walls and top");

    // The bound leaves out what is larger.
    assert_eq!(
        sizes(&find_loop_features(&model, &part, 10.0, T).unwrap()),
        [pad_size]
    );
    assert_eq!(
        sizes(&find_loop_features(&model, &part, 11.0, T).unwrap()),
        [pad_size, pocket_size]
    );

    for (size, change) in [(pocket_size, POCKET), (hole_size, hole), (pad_size, -PAD)] {
        let faces = &sized(&found, size).faces;
        let left = ogeom::boolean::remove_faces(&mut model, &part, faces, T).unwrap();
        let got = volume(&model, &left.shape);
        assert!((got - (whole + change)).abs() < 1e-6, "{size}: {got}");
    }
}

/// A hole sunk into a pad's top is found on its own, and among the pad's
/// faces: removing the pad takes the hole with it.
#[test]
fn a_hole_in_a_pads_top_is_found_alone_and_with_the_pad() {
    let mut model = Model::new();
    let block = boxed(&mut model, Point::ORIGIN, (40.0, 30.0, 10.0));
    let pad = boxed(&mut model, Point::new(10.0, 10.0, 10.0), (10.0, 10.0, 4.0));
    let part = ogeom::boolean::fuse(&mut model, &block, &pad, T)
        .unwrap()
        .shape;
    let at = Frame::new(Point::new(15.0, 15.0, 12.0), Direction::Z, Direction::X, T).unwrap();
    let drill = ogeom::algo::make_cylinder(&mut model, at, 1.0, 3.0, T)
        .unwrap()
        .shape;
    let part = ogeom::boolean::cut(&mut model, &part, &drill, T)
        .unwrap()
        .shape;
    let hole = PI * 2.0;
    let whole = BLOCK + 400.0 - hole;
    assert!((volume(&model, &part) - whole).abs() < 1e-6);

    let hole_size = 12.0_f64.sqrt();
    let pad_size = (100.0_f64 + 100.0 + 16.0).sqrt();
    let found = find_loop_features(&model, &part, 20.0, T).unwrap();
    assert_eq!(found.len(), 2, "{found:?}");
    let drilled = sized(&found, hole_size);
    assert_eq!(drilled.faces.len(), 2, "wall and floor");
    let pad = sized(&found, pad_size);
    assert_eq!(pad.faces.len(), 7, "walls, top, and the hole in it");

    let left = ogeom::boolean::remove_faces(&mut model, &part, &drilled.faces, T).unwrap();
    let got = volume(&model, &left.shape);
    assert!((got - (whole + hole)).abs() < 1e-6, "{got}");
    let left = ogeom::boolean::remove_faces(&mut model, &part, &pad.faces, T).unwrap();
    let got = volume(&model, &left.shape);
    assert!((got - BLOCK).abs() < 1e-6, "{got}");
}

/// A notch open at the block's side has its rim in the side's outer wire,
/// held by no inner loop: not found.
#[test]
fn a_notch_open_at_a_side_is_no_loop_feature() {
    let mut model = Model::new();
    let block = boxed(&mut model, Point::ORIGIN, (40.0, 30.0, 10.0));
    let notch = boxed(&mut model, Point::new(10.0, -1.0, 6.0), (5.0, 6.0, 5.0));
    let part = ogeom::boolean::cut(&mut model, &block, &notch, T)
        .unwrap()
        .shape;
    assert!(
        find_loop_features(&model, &part, 50.0, T)
            .unwrap()
            .is_empty()
    );
    assert!(find_loop_features(&model, &part, 0.0, T).is_err());
}

/// A hole across a drum, square to its axis and clear of its seam: its
/// rims are inner loops of the drum's side, its wall spans the drum's
/// diameter, and its removal gives back the drum.
#[test]
fn a_cross_hole_through_a_drum_is_found_and_removed() {
    let mut model = Model::new();
    let drum = ogeom::algo::make_cylinder(&mut model, Frame::WORLD, 10.0, 20.0, T)
        .unwrap()
        .shape;
    let at = Frame::new(Point::new(0.0, -12.0, 10.0), Direction::Y, Direction::Z, T).unwrap();
    let drill = ogeom::algo::make_cylinder(&mut model, at, 2.0, 24.0, T)
        .unwrap()
        .shape;
    let part = ogeom::boolean::cut(&mut model, &drum, &drill, T)
        .unwrap()
        .shape;

    // The wall spans 4 across and 4 up, and the drum's diameter along
    // the drill, where it passes the axis.
    let size = (16.0_f64 + 16.0 + 400.0).sqrt();
    let found = find_loop_features(&model, &part, 25.0, T).unwrap();
    assert_eq!(found.len(), 1, "{found:?}");
    assert!((found[0].size - size).abs() < 1e-6, "{}", found[0].size);
    assert!(
        find_loop_features(&model, &part, 20.0, T)
            .unwrap()
            .is_empty()
    );

    let left = ogeom::boolean::remove_faces(&mut model, &part, &found[0].faces, T).unwrap();
    let got = volume(&model, &left.shape);
    assert!((got - PI * 100.0 * 20.0).abs() < 1e-6, "{got}");
}

/// The side face of `solid` on a cylinder of `radius`.
fn wall(model: &Model, solid: &Shape, radius: f64) -> Shape {
    ogeom::topo::explore_unique(model, solid, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| {
            let data = model.node(f).unwrap().data().as_face().unwrap();
            matches!(
                model.geometry().surface(data.surface).unwrap(),
                ogeom::geom::SurfaceGeometry::Cylinder(c)
                    if (c.cylinder().radius() - radius).abs() < 1e-9
            )
        })
        .expect("a wall of that radius")
}

/// A spool: two flanges of radius 10 and thickness 2, 10 apart overall,
/// joined by a hub of radius 4, with a bore of radius 2 through all three
/// where `bored`.
fn spool(model: &mut Model, bored: bool) -> Shape {
    let at = |z: f64| Frame::new(Point::new(0.0, 0.0, z), Direction::Z, Direction::X, T).unwrap();
    let low = ogeom::algo::make_cylinder(model, at(0.0), 10.0, 2.0, T)
        .unwrap()
        .shape;
    let hub = ogeom::algo::make_cylinder(model, at(2.0), 4.0, 6.0, T)
        .unwrap()
        .shape;
    let high = ogeom::algo::make_cylinder(model, at(8.0), 10.0, 2.0, T)
        .unwrap()
        .shape;
    let part = ogeom::boolean::fuse(model, &low, &hub, T).unwrap().shape;
    let part = ogeom::boolean::fuse(model, &part, &high, T).unwrap().shape;
    if !bored {
        return part;
    }
    let bore = ogeom::algo::make_cylinder(model, at(-1.0), 2.0, 12.0, T)
        .unwrap()
        .shape;
    ogeom::boolean::cut(model, &part, &bore, T).unwrap().shape
}

/// The spool's flanges and hub, `pi (100 2 2 + 16 6)`, and its bore,
/// `pi 4 10`.
const SPOOL: f64 = PI * 496.0;
const BORE: f64 = PI * 40.0;

/// The bore through a spool meets both flanges' outer faces on outside
/// corners: found, and its removal gives back the solid spool. The hub
/// stands between the flanges' inner faces on inside corners: not found,
/// and removing it is refused, since both flanges would grow over its
/// foot and the bore would pass through them.
#[test]
fn a_bored_spools_hub_is_no_feature_and_its_bore_is() {
    let mut model = Model::new();
    let part = spool(&mut model, true);
    assert!((volume(&model, &part) - (SPOOL - BORE)).abs() < 1e-6);

    let found = find_loop_features(&model, &part, 50.0, T).unwrap();
    assert_eq!(found.len(), 1, "{found:?}");
    assert!(
        (found[0].size - 132.0_f64.sqrt()).abs() < 1e-6,
        "{}",
        found[0].size
    );
    let filled = ogeom::boolean::remove_faces(&mut model, &part, &found[0].faces, T).unwrap();
    let got = volume(&model, &filled.shape);
    assert!((got - SPOOL).abs() < 1e-6, "{got}");

    let hub = wall(&model, &part, 4.0);
    let refused = ogeom::boolean::remove_faces(&mut model, &part, &[hub], T).unwrap_err();
    assert!(
        refused.to_string().contains("pass through itself"),
        "{refused}"
    );
}

/// Without the bore, the hub is still no feature: removing it would leave
/// the flanges apart, which `remove_faces` refuses.
#[test]
fn a_spools_hub_is_no_feature() {
    let mut model = Model::new();
    let part = spool(&mut model, false);
    assert!((volume(&model, &part) - SPOOL).abs() < 1e-6);
    assert!(
        find_loop_features(&model, &part, 50.0, T)
            .unwrap()
            .is_empty()
    );
    let hub = wall(&model, &part, 4.0);
    let refused = ogeom::boolean::remove_faces(&mut model, &part, &[hub], T).unwrap_err();
    assert!(refused.to_string().contains("shells"), "{refused}");
}

/// A hole drilled from the lid at 45 degrees out through the block's
/// bottom edge: its far rim runs across the side and the base, in their
/// outer wires, and the walls reach the lid again round the side: no
/// feature.
#[test]
fn a_hole_leaving_through_an_edge_reaches_back_to_its_face() {
    let mut model = Model::new();
    let block = boxed(&mut model, Point::ORIGIN, (20.0, 20.0, 10.0));
    let along = Direction::new(Vector::new(1.0, 0.0, -1.0), T).unwrap();
    let at = Frame::new(Point::new(5.0, 10.0, 15.0), along, Direction::Y, T).unwrap();
    let drill = ogeom::algo::make_cylinder(&mut model, at, 2.0, 30.0, T)
        .unwrap()
        .shape;
    let part = ogeom::boolean::cut(&mut model, &block, &drill, T)
        .unwrap()
        .shape;
    assert!(volume(&model, &part) < 4000.0);
    assert!(
        find_loop_features(&model, &part, 100.0, T)
            .unwrap()
            .is_empty()
    );
}

/// A box's shell with its lid left out has edges one face bounds: refused.
#[test]
fn an_open_shell_is_refused() {
    let mut model = Model::new();
    let block = boxed(&mut model, Point::ORIGIN, (20.0, 20.0, 10.0));
    let mut faces = ogeom::topo::explore_unique(&model, &block, ShapeType::Face).unwrap();
    faces.pop();
    let shell = model.add_shell(&faces).unwrap();
    let refused = find_loop_features(&model, &shell, 100.0, T).unwrap_err();
    assert!(refused.to_string().contains("open shell"), "{refused}");
}

/// A drum whose wall is a band bounded by its two rims and no seam: both
/// rims wind round the wall's chart and are its outer boundary together,
/// no hole, so neither the floor nor the roof is a feature.
#[test]
fn a_bands_two_rims_hold_no_feature() {
    use ogeom::geom::{CircleCurve, Curve, CylinderSurface, PlaneSurface};
    let mut model = Model::new();
    let ring = |model: &mut Model, z: f64| {
        let at = Frame::new(Point::new(0.0, 0.0, z), Direction::Z, Direction::X, T).unwrap();
        let circle = ogeom::math::Circle::new(at, 10.0, T).unwrap();
        ogeom::algo::make_edge(
            model,
            Curve::Circle(CircleCurve::new(circle)),
            (0.0, 2.0 * PI),
            T,
        )
        .unwrap()
        .shape
    };
    let (bottom, top) = (ring(&mut model, 0.0), ring(&mut model, 30.0));
    let cylinder = ogeom::math::Cylinder::new(Frame::WORLD, 10.0, T).unwrap();
    let wall = CylinderSurface::new(cylinder, (0.0, 30.0)).unwrap();
    let band = ogeom::algo::make_face_with_pcurves(
        &mut model,
        wall.into(),
        &[vec![bottom.clone()], vec![top.reversed()]],
        T,
    )
    .unwrap()
    .shape;
    let plane = |z: f64| PlaneSurface::new(Plane::through(Point::new(0.0, 0.0, z), Direction::Z));
    let base = ogeom::algo::make_face_with_pcurves(
        &mut model,
        plane(0.0).into(),
        &[vec![bottom.reversed()]],
        T,
    )
    .unwrap()
    .shape;
    let roof = ogeom::algo::make_face_with_pcurves(&mut model, plane(30.0).into(), &[vec![top]], T)
        .unwrap()
        .shape;
    assert_eq!(model.children_of(&band).unwrap().len(), 2, "a two-rim band");
    let shell = model.add_shell(&[band, base, roof]).unwrap();
    assert!(
        find_loop_features(&model, &shell, 1000.0, T)
            .unwrap()
            .is_empty()
    );
    assert!(
        ogeom::heal::find_holes(&model, &shell, 1000.0, T)
            .unwrap()
            .is_empty()
    );
}
