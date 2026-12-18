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

/// A single circular edge surrounds 64 straight ones. The inscribed
/// 16-gon of the outer circle has less area than the inner polygon.
#[test]
fn a_thin_annulus_holds_the_polygon_not_the_outer_wall() {
    use ogeom::topo::explore_unique;

    let mut model = Model::new();
    let drum = ogeom::algo::make_cylinder(&mut model, Frame::WORLD, 10.0, 5.0, T)
        .unwrap()
        .shape;
    let corners: Vec<_> = (0..64)
        .map(|i| {
            let angle = f64::from(i) * PI / 32.0;
            Point::new(9.9 * angle.cos(), 9.9 * angle.sin(), 0.0)
        })
        .collect();
    // Use the primitive's unsplit rims: a Boolean cut can split each
    // circle at another seam, changing the geometry under test.
    let bar = prism(&mut model, &corners, 5.0);
    let bar = ogeom::algo::baked_shape(&mut model, &bar, T).unwrap().shape;
    let outer = wall(&model, &drum, 10.0);
    let mut walls = vec![outer.clone()];
    let mut polygons = Vec::new();
    for face in explore_unique(&model, &bar, ShapeType::Face).unwrap() {
        let wire = model.children_of(&face).unwrap().remove(0);
        if model.children_of(&wire).unwrap().len() == 64 {
            let z = ogeom::algo::tight_bounds(&model, &wire, T)
                .unwrap()
                .low()
                .unwrap()
                .z;
            polygons.push((z, wire.reversed()));
        } else {
            walls.push(face.reversed());
        }
    }
    let mut caps = Vec::new();
    for face in explore_unique(&model, &drum, ShapeType::Face).unwrap() {
        if face.is_same(&outer) {
            continue;
        }
        let id = model.node(&face).unwrap().data().as_face().unwrap().surface;
        let surface = model.geometry().surface(id).unwrap().clone();
        let z = ogeom::algo::tight_bounds(&model, &face, T)
            .unwrap()
            .low()
            .unwrap()
            .z;
        let (_, polygon) = polygons
            .iter()
            .find(|(h, _)| (h - z).abs() < T.confusion())
            .unwrap();
        let rim = model.children_of(&face).unwrap().remove(0);
        let circle = model.ordered_children_of(&rim).unwrap();
        assert_eq!(circle.len(), 1);
        let edges = [circle, model.ordered_children_of(polygon).unwrap()];
        let cap = ogeom::algo::make_face_with_pcurves(&mut model, surface, &edges, T)
            .unwrap()
            .shape;
        caps.push(cap);
    }
    assert_eq!(caps.len(), 2);
    for hole_first in [false, true] {
        let mut rebuilt = walls.clone();
        for cap in &caps {
            let mut wires = model.children_of(cap).unwrap();
            let hole = wires[1].clone();
            if hole_first {
                wires.reverse();
            }
            let surface = model.node(cap).unwrap().data().as_face().unwrap().surface;
            let lid = ogeom::algo::make_face_on(&mut model, surface, &wires, T)
                .unwrap()
                .shape;
            let holes = ogeom_algo::hole_wires(&model, &lid, T).unwrap().unwrap();
            assert_eq!(holes.len(), 1);
            assert!(holes[0].is_same(&hole), "hole first: {hole_first}");
            rebuilt.push(lid);
        }
        let shell = model.add_shell(&rebuilt).unwrap();
        let solid = model.add_solid(&[shell]).unwrap();
        let found = find_loop_features(&model, &solid, 40.0, T).unwrap();
        assert_eq!(found.len(), 1, "{found:?}");
        assert_eq!(found[0].faces.len(), 64);
        assert!(!found[0].faces.iter().any(|f| f.is_same(&outer)));
        let filled = ogeom::boolean::remove_faces(&mut model, &solid, &found[0].faces, T).unwrap();
        // The restored cylinder has analytic caps and wall; allow integration roundoff.
        assert!((volume(&model, &filled.shape) - 500.0 * PI).abs() < 1e-6);
        let check = ogeom::algo::check(&model, &filled.shape, T).unwrap();
        assert!(check.is_valid(), "{check}");
    }
}

/// A pad fused over a hole through a plate: the hole keeps a floor, the
/// pad's underside, in the plate's top plane. The pad is found, standing
/// in one hole of the top, but taking it out would grow the top over that
/// floor, a face of no thickness: refused by name. The hole and its floor
/// are found from below, and their removal leaves a valid solid, the plate
/// and pad whole.
#[test]
fn a_pad_over_a_through_hole_is_refused_where_the_top_would_cover_its_floor() {
    pad_over_hole(1.0, T);
    pad_over_hole(0.001, Tolerances::metres());
    // Same coordinates in millimetres: even a unit-scaled display chord
    // exceeds the width of this entire part.
    pad_over_hole(0.001, T);
}

fn pad_over_hole(s: f64, tol: Tolerances) {
    let mut model = Model::with_tolerances(tol);
    let frame = |x, y, z| {
        Frame::new(
            Point::new(x * s, y * s, z * s),
            Direction::Z,
            Direction::X,
            tol,
        )
        .unwrap()
    };
    let plate = ogeom::algo::make_box(&mut model, Frame::WORLD, (40.0 * s, 30.0 * s, 5.0 * s), tol)
        .unwrap()
        .shape;
    let drill =
        ogeom::algo::make_cylinder(&mut model, frame(20.0, 15.0, -1.0), 3.0 * s, 7.0 * s, tol)
            .unwrap()
            .shape;
    let part = ogeom::boolean::cut(&mut model, &plate, &drill, tol)
        .unwrap()
        .shape;
    let pad = ogeom::algo::make_box(
        &mut model,
        frame(15.0, 10.0, 5.0),
        (10.0 * s, 10.0 * s, 3.0 * s),
        tol,
    )
    .unwrap()
    .shape;
    let part = ogeom::boolean::fuse(&mut model, &part, &pad, tol)
        .unwrap()
        .shape;
    let whole = 6000.0 + 300.0;
    let hole = PI * 9.0 * 5.0;
    // Compare all three integrals in the reference part's cubic units.
    let volume = |model: &Model, shape: &Shape| {
        ogeom::algo::volume_properties(model, shape, Deflection::for_tolerances(tol), tol)
            .unwrap()
            .mass
            / s.powi(3)
    };
    assert!((volume(&model, &part) - (whole - hole)).abs() < 1e-6);

    let found = find_loop_features(&model, &part, 50.0 * s, tol).unwrap();
    assert_eq!(found.len(), 2, "{found:?}");
    let pad_size = (100.0_f64 + 100.0 + 9.0).sqrt() * s;
    let hole_size = (36.0_f64 + 36.0 + 25.0).sqrt() * s;
    let refused =
        ogeom::boolean::remove_faces(&mut model, &part, &sized(&found, pad_size).faces, tol)
            .unwrap_err();
    assert!(refused.to_string().contains("no thickness"), "{refused}");

    let drilled = sized(&found, hole_size);
    assert_eq!(drilled.faces.len(), 2, "wall and floor");
    let filled = ogeom::boolean::remove_faces(&mut model, &part, &drilled.faces, tol).unwrap();
    let got = volume(&model, &filled.shape);
    assert!((got - whole).abs() < 1e-6, "{got}");
    let diagnosis = ogeom::algo::check(&model, &filled.shape, tol).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");

    // The pad can go first if the same call also removes the floor.
    let mut both = sized(&found, pad_size).faces.clone();
    both.extend_from_slice(&drilled.faces);
    let restored = ogeom::boolean::remove_faces(&mut model, &part, &both, tol).unwrap();
    let diagnosis = ogeom::algo::check(&model, &restored.shape, tol).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    let got = volume(&model, &restored.shape);
    // Only planar faces remain; allow roundoff in the volume integral.
    assert!((got - 6000.0).abs() < 1e-6, "{got}");
}

/// A pin across a tube's bore, both its feet in the bore's wall, with a
/// cross bore through the tube and along the pin: the pin stands in two
/// holes of one face and meets them on inside corners, so it is no
/// feature on its own, and removing it is refused, the bore wall grown
/// over both feet crossed by the cross bore. The bore with the pin in it
/// is a hole through the tube, and taking it out leaves a valid solid.
#[test]
fn a_pin_across_a_tubes_bore_is_no_feature() {
    let mut model = Model::new();
    let at = |o: Point, z: Direction, x: Direction| Frame::new(o, z, x, T).unwrap();
    let tube = ogeom::algo::make_cylinder(&mut model, Frame::WORLD, 10.0, 40.0, T)
        .unwrap()
        .shape;
    let bore = ogeom::algo::make_cylinder(
        &mut model,
        // The seam must miss both feet, leaving two distinct inner wires.
        at(Point::new(0.0, 0.0, -1.0), Direction::Z, Direction::Y),
        6.0,
        42.0,
        T,
    )
    .unwrap()
    .shape;
    let tube = ogeom::boolean::cut(&mut model, &tube, &bore, T)
        .unwrap()
        .shape;
    let pin = ogeom::algo::make_cylinder(
        &mut model,
        at(Point::new(-8.0, 0.0, 20.0), Direction::X, Direction::Y),
        2.0,
        16.0,
        T,
    )
    .unwrap()
    .shape;
    let part = ogeom::boolean::fuse(&mut model, &tube, &pin, T)
        .unwrap()
        .shape;
    let cross = ogeom::algo::make_cylinder(
        &mut model,
        at(Point::new(-12.0, 0.0, 20.0), Direction::X, Direction::Y),
        1.0,
        24.0,
        T,
    )
    .unwrap()
    .shape;
    let part = ogeom::boolean::cut(&mut model, &part, &cross, T)
        .unwrap()
        .shape;

    // The pin is never a feature on its own: it stands in two holes of the
    // bore's wall. The bore's wall with the pin in it is a hole through the
    // tube, meeting the tube's ends on outside corners.
    let pin = wall(&model, &part, 2.0);
    let bore = wall(&model, &part, 6.0);
    assert_eq!(model.children_of(&bore).unwrap().len(), 3, "two pin seats");
    let found = find_loop_features(&model, &part, 100.0, T).unwrap();
    assert!(
        found
            .iter()
            .all(|f| !f.faces.iter().any(|g| g.is_same(&pin))
                || f.faces.iter().any(|g| g.is_same(&bore))),
        "{found:?}"
    );
    let filled = found
        .iter()
        .find(|f| f.faces.iter().any(|g| g.is_same(&bore)))
        .expect("the bore with its pin");
    let left = ogeom::boolean::remove_faces(&mut model, &part, &filled.faces, T).unwrap();
    let diagnosis = ogeom::algo::check(&model, &left.shape, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    let refused = ogeom::boolean::remove_faces(&mut model, &part, &[pin], T).unwrap_err();
    assert!(
        refused.to_string().contains("pass through itself"),
        "{refused}"
    );
}

/// A drilled block whose lid stores its hole before its outer boundary:
/// the hole is read from the lid's chart, where the outer boundary encloses
/// the most, so it is still the one hole, found and removed.
#[test]
fn a_face_storing_its_hole_first_still_holds_the_hole() {
    let mut model = Model::new();
    let block = boxed(&mut model, Point::ORIGIN, (30.0, 20.0, 10.0));
    let at = Frame::new(Point::new(15.0, 10.0, -1.0), Direction::Z, Direction::X, T).unwrap();
    let drill = ogeom::algo::make_cylinder(&mut model, at, 4.0, 12.0, T)
        .unwrap()
        .shape;
    let part = ogeom::boolean::cut(&mut model, &block, &drill, T)
        .unwrap()
        .shape;
    let faces = ogeom::topo::explore_unique(&model, &part, ShapeType::Face).unwrap();
    let mut rebuilt = Vec::new();
    let mut cap = None;
    for face in faces {
        let wires = model.children_of(&face).unwrap();
        let data = model.node(&face).unwrap().data().as_face().unwrap().clone();
        let lid = matches!(
            model.geometry().surface(data.surface).unwrap(),
            ogeom::geom::SurfaceGeometry::Plane(p) if (p.plane().frame().origin().z - 10.0).abs() < 1e-9
        );
        if lid && wires.len() == 2 {
            let swapped = [wires[1].clone(), wires[0].clone()];
            cap = Some((data.surface, swapped[0].reversed()));
            let built = ogeom::algo::make_face_on(&mut model, data.surface, &swapped, T)
                .unwrap()
                .shape;
            rebuilt.push(built.oriented(face.orientation()));
        } else {
            rebuilt.push(face);
        }
    }
    let shell = model.add_shell(&rebuilt).unwrap();
    let solid = model.add_solid(&[shell]).unwrap();
    assert!((volume(&model, &solid) - (6000.0 - PI * 160.0)).abs() < 1e-6);

    let found = find_loop_features(&model, &solid, 50.0, T).unwrap();
    assert_eq!(found.len(), 1, "{found:?}");
    assert!(
        (found[0].size - 228.0_f64.sqrt()).abs() < 1e-6,
        "{}",
        found[0].size
    );
    assert_eq!(
        ogeom::heal::find_holes(&model, &solid, 10.0, T)
            .unwrap()
            .len(),
        1
    );
    let filled = ogeom::boolean::remove_faces(&mut model, &solid, &found[0].faces, T).unwrap();
    let got = volume(&model, &filled.shape);
    assert!((got - 6000.0).abs() < 1e-6, "{got}");

    // A disc on the upper rim gives that edge three owners. The lower
    // rim still starts a flood, but the wall is no longer a feature.
    let (surface, wire) = cap.expect("a lid with the hole first");
    let disc = ogeom::algo::make_face_on(&mut model, surface, &[wire], T)
        .unwrap()
        .shape;
    rebuilt.push(disc);
    let crowded = model.add_shell(&rebuilt).unwrap();
    assert!(
        find_loop_features(&model, &crowded, 50.0, T)
            .unwrap()
            .is_empty()
    );
}
