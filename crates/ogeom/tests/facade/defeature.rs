//! Removing a set of faces, the wound closed from the
//! neighbours' own geometry, measured against the solids the features were
//! cut from, not against plausibility.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use crate::walks;

use core::f64::consts::TAU;
use ogeom::core::Tolerances;
use ogeom::geom::SurfaceGeometry;
use ogeom::math::{Circle, Direction, Frame, Point, Vector};
use ogeom::mesh::Deflection;
use ogeom::topo::{Model, Orientation, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

fn volume(model: &Model, shape: &Shape) -> f64 {
    ogeom::algo::volume_properties(model, shape, Deflection::default(), T)
        .unwrap()
        .mass
}

/// Faces of `solid` whose surface satisfies the predicate.
fn faces_where(
    model: &Model,
    solid: &Shape,
    pred: impl Fn(&SurfaceGeometry) -> bool,
) -> Vec<Shape> {
    explore_unique(model, solid, ShapeType::Face)
        .unwrap()
        .into_iter()
        .filter(|f| {
            model
                .node(f)
                .and_then(|n| n.data().as_face())
                .and_then(|d| model.geometry().surface(d.surface))
                .is_some_and(&pred)
        })
        .collect()
}

/// A through bore's wall removed: the rims are inner loops of the lid and
/// base, and the block comes back to the last bit of its exact volume:
/// no overshoot, because nothing is filled. The boundary is resewn.
#[test]
fn removing_a_bores_wall_makes_the_block_whole() {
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

    let walls = faces_where(&model, &drilled, |s| {
        matches!(s, SurfaceGeometry::Cylinder(_))
    });
    assert_eq!(walls.len(), 1, "one bore wall");
    let built = ogeom::boolean::remove_faces(&mut model, &drilled, &walls, T).unwrap();

    let healed = volume(&model, &built.shape);
    // Within float accumulation, not within a modelling tolerance: the lid
    // and base come from the boolean's rebuild and carry its arithmetic. A
    // wrong closure would miss by the bore's volume, eight hundred times the
    // bound.
    assert!((healed - 6000.0).abs() < 1e-6, "the block, whole: {healed}");
    assert!(built.history.is_deleted(&walls[0]));
}

/// A through bore cut into a plate extruded from a profile, its wall
/// removed: the plate comes back whole. The bore is drilled from below
/// through both faces, or sunk from a disc on the lid, the way a pocket is.
/// Every face of the cut lists its outer boundary first, the bore's rim
/// after it.
#[test]
fn removing_a_bores_wall_from_an_extruded_plate_makes_it_whole() {
    use ogeom::topo::{Filter, explore};
    let flat = |model: &mut Model, z: f64, wire: Shape| {
        let surface = ogeom::geom::PlaneSurface::over(
            ogeom::math::Plane::through(Point::new(0.0, 0.0, z), Direction::Z),
            (-100.0, 100.0),
            (-100.0, 100.0),
        )
        .unwrap();
        ogeom::algo::make_face(model, surface.into(), &[wire], T)
            .unwrap()
            .shape
    };
    for sunk in [false, true] {
        let mut model = Model::new();
        let corners = [(0.0, 0.0), (20.0, 0.0), (20.0, 10.0), (0.0, 10.0)]
            .map(|(x, y)| Point::new(x, y, 0.0));
        let outline = ogeom::algo::make_polygon(&mut model, &corners, true, T)
            .unwrap()
            .shape;
        let profile = flat(&mut model, 0.0, outline);
        let plate = ogeom::algo::make_prism(&mut model, &profile, Vector::Z * 5.0, T)
            .unwrap()
            .shape;
        let drill = if sunk {
            let seat =
                Frame::new(Point::new(10.0, 5.0, 5.0), Direction::Z, Direction::X, T).unwrap();
            let circle = ogeom::geom::CircleCurve::new(Circle::new(seat, 2.0, T).unwrap());
            let rim = ogeom::algo::make_edge(&mut model, circle.into(), (0.0, TAU), T)
                .unwrap()
                .shape;
            let ring = ogeom::algo::make_wire(&mut model, &[rim], T).unwrap().shape;
            let disc = flat(&mut model, 5.0, ring);
            ogeom::algo::make_prism(&mut model, &disc, Vector::Z * -8.3, T)
                .unwrap()
                .shape
        } else {
            let frame =
                Frame::new(Point::new(10.0, 5.0, -1.0), Direction::Z, Direction::X, T).unwrap();
            ogeom::algo::make_cylinder(&mut model, frame, 2.0, 7.0, T)
                .unwrap()
                .shape
        };
        let drilled = ogeom::boolean::cut(&mut model, &plate, &drill, T)
            .unwrap()
            .shape;

        // The extruded plate's base is used reversed: its rings read in walk
        // order come hole first, so the removal has to read them as stored.
        let mut reversed = 0;
        for cap in faces_where(&model, &drilled, |s| matches!(s, SurfaceGeometry::Plane(_))) {
            let wires = explore(&model, &cap, Filter::OfType(ShapeType::Wire)).unwrap();
            let edges = explore_unique(&model, &wires[0], ShapeType::Edge).unwrap();
            assert_eq!(edges.len(), 4, "sunk {sunk}: the outer wire first");
            if wires.len() == 2 && cap.orientation() == Orientation::Reversed {
                reversed += 1;
            }
        }
        assert_eq!(reversed, 1, "sunk {sunk}: the base is used reversed");

        let walls = faces_where(&model, &drilled, |s| {
            matches!(s, SurfaceGeometry::Cylinder(_))
        });
        assert_eq!(walls.len(), 1, "sunk {sunk}: one bore wall");
        let built = ogeom::boolean::remove_faces(&mut model, &drilled, &walls, T)
            .unwrap_or_else(|e| panic!("sunk {sunk}: {e}"));
        let healed = volume(&model, &built.shape);
        assert!(
            (healed - 1000.0).abs() < 1e-6,
            "sunk {sunk}: the plate, whole: {healed}"
        );
    }
}

/// A bore half its radius from the thin end of a plate whose top slopes
/// down toward that end, its wall removed. The top and base planes meet
/// along a line 1.6 past the plate's end, which the bore's mouths face
/// across the end, halfway there already past it: that line is not the
/// edge the bore replaced, the mouths are dropped, and the plate comes
/// back whole.
#[test]
fn removing_a_bore_near_a_tapered_plates_end_makes_it_whole() {
    let mut model = Model::new();
    let corners =
        [(0.0, 0.0), (20.0, 0.0), (20.0, 0.6), (0.0, 8.0)].map(|(x, z)| Point::new(x, 0.0, z));
    let outline = ogeom::algo::make_polygon(&mut model, &corners, true, T)
        .unwrap()
        .shape;
    let surface = ogeom::geom::PlaneSurface::over(
        ogeom::math::Plane::through(Point::ORIGIN, Direction::Y),
        (-100.0, 100.0),
        (-100.0, 100.0),
    )
    .unwrap();
    let profile = ogeom::algo::make_face(&mut model, surface.into(), &[outline], T)
        .unwrap()
        .shape;
    let plate = ogeom::algo::make_prism(&mut model, &profile, Vector::Y * 10.0, T)
        .unwrap()
        .shape;
    let frame = Frame::new(Point::new(19.0, 5.0, -1.0), Direction::Z, Direction::X, T).unwrap();
    let drill = ogeom::algo::make_cylinder(&mut model, frame, 0.5, 12.0, T)
        .unwrap()
        .shape;
    let drilled = ogeom::boolean::cut(&mut model, &plate, &drill, T)
        .unwrap()
        .shape;
    let walls = faces_where(&model, &drilled, |s| {
        matches!(s, SurfaceGeometry::Cylinder(_))
    });
    assert_eq!(walls.len(), 1, "one bore wall");

    let built = ogeom::boolean::remove_faces(&mut model, &drilled, &walls, T).unwrap();

    let diagnosis = ogeom::algo::check(&model, &built.shape, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    let healed = volume(&model, &built.shape);
    assert!((healed - 860.0).abs() < 1e-6, "the plate, whole: {healed}");
}

/// A chamfer band removed: the band interrupts the top and side faces, whose
/// planes re-intersect in the edge the chamfer replaced, and the end caps'
/// edges extend to the recovered corners.
#[test]
fn removing_a_chamfer_restores_the_sharp_box() {
    let mut model = Model::new();
    let block = ogeom::algo::make_box(&mut model, Frame::WORLD, (20.0, 15.0, 10.0), T)
        .unwrap()
        .shape;
    let edge = edge_near(&model, &block, Point::new(10.0, 0.0, 10.0));
    let chamfered = ogeom::fillet::BlendRequest::new()
        .chamfer([edge.clone()], 3.0)
        .build(&mut model, &block, T)
        .unwrap()
        .shape;
    let before = volume(&model, &chamfered);
    assert!(before < 3000.0, "the chamfer took material: {before}");

    // The chamfer band is the one plane that is neither axis-aligned wall
    // nor lid: its normal has both y and z.
    let bands = faces_where(&model, &chamfered, |s| {
        if let SurfaceGeometry::Plane(p) = s {
            let n = p.plane().frame().z().vector();
            n.y.abs() > 0.1 && n.z.abs() > 0.1
        } else {
            false
        }
    });
    assert_eq!(bands.len(), 1, "one chamfer band");
    let built = ogeom::boolean::remove_faces(&mut model, &chamfered, &bands, T).unwrap();

    let healed = volume(&model, &built.shape);
    assert!(
        (healed - 3000.0).abs() < 1e-9,
        "the sharp box, exactly: {healed}"
    );
    // And it is a box again: six faces, twelve edges, eight vertices.
    let counts = |kind| explore_unique(&model, &built.shape, kind).unwrap().len();
    assert_eq!(counts(ShapeType::Face), 6);
    assert_eq!(counts(ShapeType::Edge), 12);
    assert_eq!(counts(ShapeType::Vertex), 8);
}

/// A fillet band removed: the same wound with a cylindrical band, and the
/// caps' arcs replaced by their own straight edges extended to the corner.
#[test]
fn removing_a_fillet_restores_the_sharp_box() {
    let mut model = Model::new();
    let block = ogeom::algo::make_box(&mut model, Frame::WORLD, (20.0, 15.0, 10.0), T)
        .unwrap()
        .shape;
    let edge = edge_near(&model, &block, Point::new(10.0, 0.0, 10.0));
    let filleted = ogeom::fillet::BlendRequest::new()
        .round([edge.clone()], 3.0)
        .build(&mut model, &block, T)
        .unwrap()
        .shape;

    let bands = faces_where(&model, &filleted, |s| {
        matches!(s, SurfaceGeometry::Cylinder(_))
    });
    assert_eq!(bands.len(), 1, "one fillet band");
    let built = ogeom::boolean::remove_faces(&mut model, &filleted, &bands, T).unwrap();

    let healed = volume(&model, &built.shape);
    assert!(
        (healed - 3000.0).abs() < 1e-9,
        "the sharp box, exactly: {healed}"
    );
}

/// Each face the removal keeps traces to a face the result holds, through
/// the sewing that rebuilds the faces closing the wound: a pocket cut
/// through a boss's top just inside its rim.
#[test]
fn a_removals_history_names_the_faces_the_result_holds() {
    let at = |x, y, z| Frame::new(Point::new(x, y, z), Direction::Z, Direction::X, T).unwrap();
    let mut model = Model::new();
    let plate = ogeom::algo::make_box(&mut model, at(-20.0, -20.0, 0.0), (40.0, 40.0, 4.0), T)
        .unwrap()
        .shape;
    let boss = ogeom::algo::make_cylinder(&mut model, at(0.0, 0.0, 4.0), 5.0, 5.0, T)
        .unwrap()
        .shape;
    let solid = ogeom::boolean::fuse(&mut model, &plate, &boss, T)
        .unwrap()
        .shape;
    let pocket = ogeom::algo::make_box(&mut model, at(4.3, -0.25, 6.0), (0.5, 0.5, 4.0), T)
        .unwrap()
        .shape;
    let solid = ogeom::boolean::cut(&mut model, &solid, &pocket, T)
        .unwrap()
        .shape;
    let room = ogeom::math::Aabb::of_corners(Point::new(4.2, -0.3, 5.9), Point::new(5.1, 0.3, 9.1));
    let walls: Vec<Shape> = explore_unique(&model, &solid, ShapeType::Face)
        .unwrap()
        .into_iter()
        .filter(|f| room.contains_box(&ogeom::algo::shape_bounds(&model, f, T).unwrap()))
        .collect();
    assert!(!walls.is_empty());
    let built = ogeom::boolean::remove_faces(&mut model, &solid, &walls, T).unwrap();
    let held = explore_unique(&model, &built.shape, ShapeType::Face).unwrap();
    for face in explore_unique(&model, &solid, ShapeType::Face).unwrap() {
        if walls.iter().any(|w| w.is_same(&face)) {
            continue;
        }
        let images = built.history.trace(&face);
        assert_eq!(images.len(), 1);
        assert!(held.iter().any(|h| h.is_same(&images[0])));
    }
}

/// The refusals, by name.
#[test]
fn impossible_removals_are_refused_by_name() {
    let mut model = Model::new();
    let block = ogeom::algo::make_box(&mut model, Frame::WORLD, (10.0, 10.0, 10.0), T)
        .unwrap()
        .shape;
    let faces = explore_unique(&model, &block, ShapeType::Face).unwrap();

    let err = ogeom::boolean::remove_faces(&mut model, &block, &[], T).unwrap_err();
    assert!(err.to_string().contains("nothing to remove"), "{err}");

    let err = ogeom::boolean::remove_faces(&mut model, &block, &faces, T).unwrap_err();
    assert!(err.to_string().contains("nothing remains"), "{err}");

    // Removing one wall of a plain box: the wound has no feature geometry to
    // close it: the neighbours meet at right angles already, and nothing
    // stands in for the missing face.
    let err = ogeom::boolean::remove_faces(&mut model, &block, &faces[..1], T).unwrap_err();
    assert!(
        !err.to_string().is_empty(),
        "a wall removal fails with a reason, not silently"
    );
}

/// The box edge whose midpoint is nearest `at`.
fn edge_near(model: &Model, solid: &Shape, at: Point) -> Shape {
    use ogeom::geom::Curve3d as _;
    let mut best: Option<(f64, Shape)> = None;
    for edge in explore_unique(model, solid, ShapeType::Edge).unwrap() {
        let Some(data) = model.node(&edge).and_then(|n| n.data().as_edge()) else {
            continue;
        };
        let Some(ogeom::topo::EdgeRepr::Curve3d { curve, range, .. }) = data.curve3d() else {
            continue;
        };
        let Some(geometry) = model.geometry().curve(*curve) else {
            continue;
        };
        let p = geometry
            .point_at(f64::midpoint(range.0, range.1), T)
            .unwrap();
        let d = p.distance(at);
        if best.as_ref().is_none_or(|(held, _)| d < *held) {
            best = Some((d, edge));
        }
    }
    best.unwrap().1
}

/// Two separate features named in one call remove as two wounds.
///
/// Two fillets on opposite edges share nothing. Classified together, their
/// ring edges would elect "the sides" across both features and the recovery
/// would chase a nonsense edge. Grouped by shared edges, each feature runs
/// the whole machinery on the previous result, and the box comes back
/// sharp: exactly, both wounds.
#[test]
fn two_separate_fillets_remove_in_one_call() {
    let mut model = Model::new();
    let block = ogeom::algo::make_box(&mut model, Frame::WORLD, (10.0, 10.0, 10.0), T)
        .unwrap()
        .shape;
    let mut solid = block;
    for target in [Point::new(10.0, 5.0, 10.0), Point::new(0.0, 5.0, 0.0)] {
        let edge = edge_near(&model, &solid, target);
        solid = ogeom::fillet::BlendRequest::new()
            .round([edge.clone()], 2.0)
            .build(&mut model, &solid, T)
            .unwrap()
            .shape;
    }
    // The two blend faces: the cylindrical ones.
    let mut blends = Vec::new();
    for face in explore_unique(&model, &solid, ShapeType::Face).unwrap() {
        let data = model.node(&face).unwrap().data().as_face().unwrap();
        let surface = model.geometry().surface(data.surface).unwrap();
        if matches!(surface, ogeom::geom::SurfaceGeometry::Cylinder(_)) {
            blends.push(face);
        }
    }
    assert_eq!(blends.len(), 2, "two fillets leave two cylindrical faces");
    let restored = ogeom::boolean::remove_faces(&mut model, &solid, &blends, T)
        .unwrap()
        .shape;
    assert!(
        ogeom::algo::check(&model, &restored, T).unwrap().is_valid(),
        "the restored box is a valid solid"
    );
    let volume =
        ogeom::algo::volume_properties(&model, &restored, ogeom::mesh::Deflection::default(), T)
            .unwrap()
            .mass;
    assert!(
        (volume - 1000.0).abs() < 1e-6,
        "both wounds close exactly: {volume} against 1000"
    );
}

/// Two blends meeting at a box corner (one request of rounds on two top edges,
/// the later band trimmed against the earlier) removed in one call: each
/// band recovers its own crease from its side planes, the two creases meet
/// where one pierces the other's side, that corner is one vertex for both,
/// and the box comes back to the last bit.
#[test]
fn two_meeting_fillets_remove_in_one_call() {
    let mut model = Model::new();
    let block = ogeom::algo::make_box(&mut model, Frame::WORLD, (20.0, 20.0, 10.0), T)
        .unwrap()
        .shape;
    let a = edge_near(&model, &block, Point::new(10.0, 20.0, 10.0));
    let b = edge_near(&model, &block, Point::new(20.0, 10.0, 10.0));
    let met = ogeom::fillet::BlendRequest::new()
        .round([a.clone(), b.clone()], 2.0)
        .build(&mut model, &block, T)
        .unwrap()
        .shape;
    let bands: Vec<Shape> = explore_unique(&model, &met, ShapeType::Face)
        .unwrap()
        .into_iter()
        .filter(|f| {
            let data = model.node(f).unwrap().data().as_face().unwrap();
            matches!(
                model.geometry().surface(data.surface),
                Some(SurfaceGeometry::Cylinder(_))
            )
        })
        .collect();
    assert_eq!(bands.len(), 2);
    let restored = ogeom::boolean::remove_faces(&mut model, &met, &bands, T)
        .unwrap()
        .shape;
    assert!(ogeom::algo::check(&model, &restored, T).unwrap().is_valid());
    assert_eq!(walks::edges_walked_one_way(&model, &restored), 0);
    assert_eq!(
        explore_unique(&model, &restored, ShapeType::Face)
            .unwrap()
            .len(),
        6
    );
    assert!((volume(&model, &restored) - 4000.0).abs() < 1e-6);
}

/// The same corner blended one edge at a time: the second band runs on
/// into the first, which trims it (ADR 0001, amendment "a later round
/// reaching an earlier band at its end"), so the two bands meet as they
/// do in one call, with no cap between them, and the feature is the two
/// bands.
#[test]
fn two_fillets_one_at_a_time_remove_in_one_call() {
    let mut model = Model::new();
    let block = ogeom::algo::make_box(&mut model, Frame::WORLD, (20.0, 20.0, 10.0), T)
        .unwrap()
        .shape;
    let a = edge_near(&model, &block, Point::new(10.0, 20.0, 10.0));
    let first = ogeom::fillet::BlendRequest::new()
        .round([a.clone()], 2.0)
        .build(&mut model, &block, T)
        .unwrap()
        .shape;
    let b = edge_near(&model, &first, Point::new(20.0, 10.0, 10.0));
    let later = ogeom::fillet::BlendRequest::new()
        .round([b.clone()], 2.0)
        .build(&mut model, &first, T)
        .unwrap()
        .shape;
    let faces = explore_unique(&model, &later, ShapeType::Face).unwrap();
    assert_eq!(faces.len(), 8, "six walls and two bands, no cap");
    let feature: Vec<Shape> = faces
        .into_iter()
        .filter(|f| {
            let data = model.node(f).unwrap().data().as_face().unwrap();
            matches!(
                model.geometry().surface(data.surface),
                Some(SurfaceGeometry::Cylinder(_))
            )
        })
        .collect();
    assert_eq!(feature.len(), 2);
    let restored = ogeom::boolean::remove_faces(&mut model, &later, &feature, T)
        .unwrap()
        .shape;
    assert!(ogeom::algo::check(&model, &restored, T).unwrap().is_valid());
    assert_eq!(walks::edges_walked_one_way(&model, &restored), 0);
    assert_eq!(
        explore_unique(&model, &restored, ShapeType::Face)
            .unwrap()
            .len(),
        6
    );
    assert!((volume(&model, &restored) - 4000.0).abs() < 1e-6);
}

/// Two chamfers meeting at a box corner, removed in one call. One at a
/// time they stand flush, the second's triangular cap against the first's
/// plane, and the feature is both chamfer planes and the cap.
#[test]
fn two_chamfers_meeting_at_a_corner_remove_in_one_call() {
    let mut model = Model::new();
    let block = ogeom::algo::make_box(&mut model, Frame::WORLD, (20.0, 20.0, 10.0), T)
        .unwrap()
        .shape;
    let a = edge_near(&model, &block, Point::new(10.0, 20.0, 10.0));
    let first = ogeom::fillet::BlendRequest::new()
        .chamfer([a.clone()], 2.0)
        .build(&mut model, &block, T)
        .unwrap()
        .shape;
    let b = edge_near(&model, &first, Point::new(20.0, 10.0, 10.0));
    let both = ogeom::fillet::BlendRequest::new()
        .chamfer([b.clone()], 2.0)
        .build(&mut model, &first, T)
        .unwrap()
        .shape;
    // The second bevel runs to the first's plane and the two mitre along
    // the line they share: six walls and the two bevels.
    let faces = explore_unique(&model, &both, ShapeType::Face).unwrap();
    assert_eq!(faces.len(), 8, "six walls, two chamfer planes");
    let feature: Vec<Shape> = faces
        .into_iter()
        .filter(|f| {
            let data = model.node(f).unwrap().data().as_face().unwrap();
            let Some(SurfaceGeometry::Plane(p)) = model.geometry().surface(data.surface) else {
                return true;
            };
            let n = p.plane().normal().vector();
            let off_axis = !(n.x.abs() > 0.999 || n.y.abs() > 0.999 || n.z.abs() > 0.999);
            off_axis || explore_unique(&model, f, ShapeType::Edge).unwrap().len() == 3
        })
        .collect();
    assert_eq!(feature.len(), 2);
    let restored = ogeom::boolean::remove_faces(&mut model, &both, &feature, T)
        .unwrap()
        .shape;
    assert!(ogeom::algo::check(&model, &restored, T).unwrap().is_valid());
    assert_eq!(walks::edges_walked_one_way(&model, &restored), 0);
    assert_eq!(
        explore_unique(&model, &restored, ShapeType::Face)
            .unwrap()
            .len(),
        6
    );
    assert!((volume(&model, &restored) - 4000.0).abs() < 1e-6);
}

/// A rim blend's wound is the whole ring it took out of each neighbour,
/// and it closes on the circle those neighbours meet along.
///
/// Three rims, each blended and then taken away again: a drum's top, where
/// the cap's *whole outer boundary* was the wound and the cap must grow
/// back; a bore's mouth in a plate, where the wound is an inner ring of
/// the top and the whole bottom of the bore's wall; and a boss's seat,
/// where the blend is additive and the wound sits between the plate's top
/// and the post. Each comes back to the solid it was cut from, face for
/// face and to the volume the mesh can measure.
///
/// Each with a fillet and with a chamfer, since the wound is the same
/// whether the band is a torus or a cone.
///
/// A whole ring taken out of a neighbour is closed one of two ways, and
/// only the neighbours' surfaces say which: a bore's two mouths sit in
/// faces that never meet, so the rings are dropped and the faces grow
/// over them, while a rim blend's neighbours meet along the very circle
/// it replaced. The wall's own seam then reaches that circle, which is
/// where the circle is cut, and the seam extends to meet it.
#[test]
fn a_rim_blend_removes_and_its_rim_comes_back() {
    for (case, bevel) in [
        ("drum", false),
        ("drum", true),
        ("mouth", false),
        ("mouth", true),
        ("boss", false),
        ("boss", true),
    ] {
        let mut model = Model::new();
        let r = 1.0;
        let (sharp, rim_at) = match case {
            "drum" => {
                let drum = ogeom::algo::make_cylinder(&mut model, Frame::WORLD, 5.0, 10.0, T)
                    .unwrap()
                    .shape;
                (drum, Point::new(0.0, 5.0, 10.0))
            }
            "mouth" => {
                let block = ogeom::algo::make_box(
                    &mut model,
                    Frame::new(Point::new(-10.0, -10.0, 0.0), Direction::Z, Direction::X, T)
                        .unwrap(),
                    (20.0, 20.0, 10.0),
                    T,
                )
                .unwrap()
                .shape;
                let seat =
                    Frame::new(Point::new(0.0, 0.0, -1.0), Direction::Z, Direction::X, T).unwrap();
                let drill = ogeom::algo::make_cylinder(&mut model, seat, 4.0, 12.0, T)
                    .unwrap()
                    .shape;
                let bored = ogeom::boolean::cut(&mut model, &block, &drill, T)
                    .unwrap()
                    .shape;
                (bored, Point::new(0.0, 4.0, 10.0))
            }
            _ => {
                let plate = ogeom::algo::make_box(
                    &mut model,
                    Frame::new(Point::new(-10.0, -10.0, 0.0), Direction::Z, Direction::X, T)
                        .unwrap(),
                    (20.0, 20.0, 5.0),
                    T,
                )
                .unwrap()
                .shape;
                let seat =
                    Frame::new(Point::new(0.0, 0.0, 5.0), Direction::Z, Direction::X, T).unwrap();
                let post = ogeom::algo::make_cylinder(&mut model, seat, 4.0, 6.0, T)
                    .unwrap()
                    .shape;
                let boss = ogeom::boolean::fuse(&mut model, &plate, &post, T)
                    .unwrap()
                    .shape;
                (boss, Point::new(0.0, 4.0, 5.0))
            }
        };
        // Measured off the mesh at a fine chord, because the blend's own
        // boolean leaves the faces it did not touch split at their seams,
        // and a solid whose discs are two arcs apiece does not take the
        // exact integrator's path. The reach quoted below is the mesh's,
        // and it is two orders finer than the feature being removed.
        let fine = Deflection::with_chord(1e-4).unwrap();
        let measure = |model: &Model, shape: &Shape| {
            ogeom::algo::volume_properties(model, shape, fine, T)
                .unwrap()
                .mass
        };
        let was = measure(&model, &sharp);
        let faces_before = explore_unique(&model, &sharp, ShapeType::Face)
            .unwrap()
            .len();

        let rim = edge_near(&model, &sharp, rim_at);
        let made = if bevel {
            ogeom::fillet::BlendRequest::new()
                .chamfer([rim.clone()], r)
                .build(&mut model, &sharp, T)
        } else {
            ogeom::fillet::BlendRequest::new()
                .round([rim.clone()], r)
                .build(&mut model, &sharp, T)
        };
        let blended = made
            .unwrap_or_else(|e| panic!("{case} bevel {bevel}: {e}"))
            .shape;
        let band = faces_where(&model, &blended, |s| {
            if bevel {
                matches!(s, SurfaceGeometry::Cone(_))
            } else {
                matches!(s, SurfaceGeometry::Torus(_))
            }
        });
        assert_eq!(band.len(), 1, "{case} bevel {bevel}: one band");

        let back = ogeom::boolean::remove_faces(&mut model, &blended, &band, T)
            .unwrap_or_else(|e| panic!("{case} bevel {bevel}: {e}"))
            .shape;
        let diagnosis = ogeom::algo::check(&model, &back, T).unwrap();
        assert!(
            diagnosis.is_valid(),
            "{case} bevel {bevel}: {:?}",
            diagnosis.problems
        );
        assert_eq!(
            walks::edges_walked_one_way(&model, &back),
            0,
            "{case} bevel {bevel}"
        );
        assert_eq!(
            explore_unique(&model, &back, ShapeType::Face)
                .unwrap()
                .len(),
            faces_before,
            "{case} bevel {bevel}: the faces the feature interrupted are whole again"
        );
        let now = measure(&model, &back);
        assert!(
            (now - was).abs() < was * 1e-4,
            "{case} bevel {bevel}: {now} against the solid it was cut from, {was}"
        );
    }
}

/// A stadium prism: a rectangle with semicircular ends, extruded up.
fn stadium(model: &mut Model, length: f64, r: f64, height: f64) -> Shape {
    use ogeom::geom::{CircleCurve, Curve, Curve3d as _, LineCurve, PlaneSurface};
    use ogeom::math::{Circle, Plane, Vector};
    let tl = ogeom::algo::make_vertex(model, Point::new(0.0, r, 0.0)).shape;
    let tr = ogeom::algo::make_vertex(model, Point::new(length, r, 0.0)).shape;
    let br = ogeom::algo::make_vertex(model, Point::new(length, -r, 0.0)).shape;
    let bl = ogeom::algo::make_vertex(model, Point::new(0.0, -r, 0.0)).shape;
    let arc = |model: &mut Model, centre: Point, x: Direction, from: &Shape, to: &Shape| {
        let frame = Frame::new(centre, Direction::Z, x, T).unwrap();
        let curve = Curve::Circle(CircleCurve::new(Circle::new(frame, r, T).unwrap()));
        ogeom::algo::make_edge_between(model, curve, (0.0, core::f64::consts::PI), from, to, T)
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
    let top = seg(
        model,
        (&tl, Point::new(0.0, r, 0.0)),
        (&tr, Point::new(length, r, 0.0)),
    );
    let right = arc(
        model,
        Point::new(length, 0.0, 0.0),
        Direction::new(Vector::new(0.0, -1.0, 0.0), T).unwrap(),
        &br,
        &tr,
    );
    let bottom = seg(
        model,
        (&br, Point::new(length, -r, 0.0)),
        (&bl, Point::new(0.0, -r, 0.0)),
    );
    let left = arc(model, Point::new(0.0, 0.0, 0.0), Direction::Y, &tl, &bl);
    let plane = PlaneSurface::over(
        Plane::through(Point::ORIGIN, Direction::Z),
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

/// The edges of `solid` whose every vertex stands at `height`.
fn edges_at_height(model: &Model, solid: &Shape, height: f64) -> Vec<Shape> {
    use ogeom::topo::{Filter, explore};
    explore_unique(model, solid, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            explore(model, e, Filter::OfType(ShapeType::Vertex))
                .unwrap()
                .iter()
                .all(|v| {
                    model
                        .node(v)
                        .and_then(|n| n.data().as_vertex().map(|d| d.point))
                        .zip(v.transform(model.datums()).ok())
                        .is_some_and(|(p, placed)| (placed.apply(p).z - height).abs() < 1e-9)
                })
        })
        .collect()
}

/// A tangent chain of blends (a stadium's whole top rim rounded in one
/// call, two straight bands and two semicircular ones meeting flush)
/// removed in one call. At a tangent junction neither band's crease
/// pierces the other's wall: the straight crease grazes the round wall,
/// and the round crease grazes the flat one. The corner is where the two
/// creases touch, and the cross-section edge the two bands share says
/// exactly where: its foot on either crease. The round creases are
/// circles, and a band standing across a circle's seam is read as one run
/// about its own centre rather than its complement, so each end wall grows
/// back its outer half and not its inner.
#[test]
fn a_tangent_chain_of_blends_removes_in_one_call() {
    let mut model = Model::new();
    let (length, r, height) = (10.0, 5.0, 4.0);
    let solid = stadium(&mut model, length, r, height);
    let before = volume(&model, &solid);
    let rim = edges_at_height(&model, &solid, height);
    assert_eq!(rim.len(), 4, "the stadium's top rim has four edges");
    let blended = ogeom::fillet::BlendRequest::new()
        .round(rim.iter().cloned(), 1.0)
        .build(&mut model, &solid, T)
        .unwrap()
        .shape;
    let bands = faces_where(&model, &blended, |s| match s {
        SurfaceGeometry::Torus(_) => true,
        SurfaceGeometry::Cylinder(c) => (c.cylinder().radius() - 1.0).abs() < 1e-9,
        _ => false,
    });
    assert_eq!(bands.len(), 4, "two straight bands and two round ones");
    let restored = ogeom::boolean::remove_faces(&mut model, &blended, &bands, T)
        .unwrap()
        .shape;
    assert!(ogeom::algo::check(&model, &restored, T).unwrap().is_valid());
    assert_eq!(walks::edges_walked_one_way(&model, &restored), 0);
    assert_eq!(
        explore_unique(&model, &restored, ShapeType::Face)
            .unwrap()
            .len(),
        6,
        "the top, the bottom and four walls"
    );
    let shell = explore_unique(&model, &restored, ShapeType::Shell)
        .unwrap()
        .remove(0);
    assert!(ogeom::algo::is_shell_closed(&model, &shell).unwrap());
    assert!((volume(&model, &restored) - before).abs() < 1e-6);
}

/// The whole rim of a box top rounded in one call (four bands meeting at
/// four corners) and removed in one call: every corner is where one
/// crease pierces the wall of the next, and the box comes back sharp.
#[test]
fn a_loop_of_four_fillets_removes_in_one_call() {
    let mut model = Model::new();
    let block = ogeom::algo::make_box(&mut model, Frame::WORLD, (20.0, 20.0, 10.0), T)
        .unwrap()
        .shape;
    let rim = edges_at_height(&model, &block, 10.0);
    assert_eq!(rim.len(), 4);
    let blended = ogeom::fillet::BlendRequest::new()
        .round(rim.iter().cloned(), 2.0)
        .build(&mut model, &block, T)
        .unwrap()
        .shape;
    let bands = faces_where(&model, &blended, |s| {
        matches!(s, SurfaceGeometry::Cylinder(_))
    });
    assert_eq!(bands.len(), 4);
    let restored = ogeom::boolean::remove_faces(&mut model, &blended, &bands, T)
        .unwrap()
        .shape;
    assert!(ogeom::algo::check(&model, &restored, T).unwrap().is_valid());
    assert_eq!(walks::edges_walked_one_way(&model, &restored), 0);
    assert_eq!(
        explore_unique(&model, &restored, ShapeType::Face)
            .unwrap()
            .len(),
        6
    );
    assert!((volume(&model, &restored) - 4000.0).abs() < 1e-6);
}

/// The faces of `solid` that do not lie on one of the sides of the box
/// `size` at the origin: what a cut took out of it.
fn faces_off_the_box(model: &Model, solid: &Shape, size: (f64, f64, f64)) -> Vec<Shape> {
    faces_where(model, solid, |s| {
        let SurfaceGeometry::Plane(p) = s else {
            return true;
        };
        let (o, n) = (p.plane().frame().origin(), p.plane().normal().vector());
        let sides = [
            (Vector::new(1.0, 0.0, 0.0), 0.0),
            (Vector::new(1.0, 0.0, 0.0), size.0),
            (Vector::new(0.0, 1.0, 0.0), 0.0),
            (Vector::new(0.0, 1.0, 0.0), size.1),
            (Vector::new(0.0, 0.0, 1.0), 0.0),
            (Vector::new(0.0, 0.0, 1.0), size.2),
        ];
        !sides.iter().any(|(axis, at)| {
            n.cross(*axis).magnitude() <= 1e-9 && (o.to_vector().dot(*axis) - at).abs() <= 1e-9
        })
    })
}

/// A 20 x 15 x 10 box with a block cut out where `cut` stands, the cut's
/// faces removed again: the box back exactly, six faces on its own six
/// planes, valid, drawing closed, and its edges merged back to a box's
/// twelve.
fn removing_the_cut_restores_the_box(cut: (Point, (f64, f64, f64)), faces_cut: usize) {
    let size = (20.0, 15.0, 10.0);
    let mut model = Model::new();
    let block = ogeom::algo::make_box(&mut model, Frame::WORLD, size, T)
        .unwrap()
        .shape;
    let at = Frame::new(cut.0, Direction::Z, Direction::X, T).unwrap();
    let tool = ogeom::algo::make_box(&mut model, at, cut.1, T)
        .unwrap()
        .shape;
    let cut_block = ogeom::boolean::cut(&mut model, &block, &tool, T)
        .unwrap()
        .shape;
    let feature = faces_off_the_box(&model, &cut_block, size);
    assert_eq!(feature.len(), faces_cut, "the cut's own faces");
    let healed = ogeom::boolean::remove_faces(&mut model, &cut_block, &feature, T)
        .unwrap()
        .shape;
    let diagnosis = ogeom::algo::check(&model, &healed, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    let mesh = ogeom::mesh::triangulate(&model, &healed, Deflection::default(), T).unwrap();
    assert!(mesh.is_closed(), "the box draws closed");
    // Every face is planar and the integrals exact: the box's own volume
    // to rounding.
    let measured = volume(&model, &healed);
    assert!(
        (measured - 3000.0).abs() < 3000.0 * 1e-12,
        "the box, exactly: {measured}"
    );
    assert_eq!(
        explore_unique(&model, &healed, ShapeType::Face)
            .unwrap()
            .len(),
        6
    );
    assert!(
        faces_off_the_box(&model, &healed, size).is_empty(),
        "every face on the box's planes"
    );
    let merged = ogeom::heal::merge_edges(&mut model, &healed, T)
        .unwrap()
        .0
        .shape;
    assert_eq!(
        explore_unique(&model, &merged, ShapeType::Edge)
            .unwrap()
            .len(),
        12
    );
}

/// A step cut along a box's top front edge: its floor borders the front
/// alone and its wall the top alone, so neither is a band between the two
/// faces that must meet. The top and the front meet again along the edge
/// the step took, from the left end to the right.
#[test]
fn removing_a_step_restores_the_box() {
    removing_the_cut_restores_the_box((Point::new(-1.0, -1.0, 7.0), (22.0, 4.0, 4.0)), 2);
}

/// A notch cut from a box's corner: no two of its neighbours lost the
/// edge between them, only a stretch of it. Each of the three edges the
/// notch cut short runs on to the corner where the top, the front and the
/// side meet.
#[test]
fn removing_a_corner_notch_restores_the_box() {
    removing_the_cut_restores_the_box((Point::new(17.0, -1.0, 7.0), (4.0, 4.0, 4.0)), 3);
}

/// A pocket cut into a box's top, open to its front: the edge between the
/// top and the front survives either side of it, and its two halves meet
/// again across the pocket's mouth.
#[test]
fn removing_a_pocket_open_at_an_edge_restores_the_box() {
    removing_the_cut_restores_the_box((Point::new(5.0, -1.0, 6.0), (6.0, 6.0, 5.0)), 4);
}

/// A slot cut right across a box's top, through its front and back: the
/// top is left in two halves on one plane, which come back as one face,
/// and the top's front and back edges run on across the slot's mouths.
#[test]
fn removing_a_slot_across_the_top_restores_the_box() {
    removing_the_cut_restores_the_box((Point::new(5.0, -1.0, 6.0), (6.0, 17.0, 5.0)), 3);
}

/// A rebate cut round a drum's top rim: the cap shrinks to a smaller disc
/// and the wall stops short of the top. With the rebate's wall and ledge
/// removed, the cap and the wall meet again along the rim's whole circle,
/// which no other face stops, and the drum comes back: three faces on its
/// own surfaces and its exact volume.
#[test]
fn removing_a_rebate_round_a_drums_rim_restores_the_drum() {
    let (radius, height) = (5.0, 10.0);
    let mut model = Model::new();
    let drum = ogeom::algo::make_cylinder(&mut model, Frame::WORLD, radius, height, T)
        .unwrap()
        .shape;
    let seat = Frame::new(Point::new(0.0, 0.0, 8.0), Direction::Z, Direction::X, T).unwrap();
    let outer = ogeom::algo::make_cylinder(&mut model, seat, 6.0, 3.0, T)
        .unwrap()
        .shape;
    let inner = ogeom::algo::make_cylinder(&mut model, seat, 4.0, 3.0, T)
        .unwrap()
        .shape;
    let ring = ogeom::boolean::cut(&mut model, &outer, &inner, T)
        .unwrap()
        .shape;
    let rebated = ogeom::boolean::cut(&mut model, &drum, &ring, T)
        .unwrap()
        .shape;
    let on_the_drum = |s: &SurfaceGeometry| match s {
        SurfaceGeometry::Cylinder(c) => (c.cylinder().radius() - radius).abs() <= 1e-9,
        SurfaceGeometry::Plane(p) => {
            let z = p.plane().frame().origin().z;
            z.abs() <= 1e-9 || (z - height).abs() <= 1e-9
        }
        _ => false,
    };
    let feature = faces_where(&model, &rebated, |s| !on_the_drum(s));
    assert_eq!(feature.len(), 2, "the rebate's wall and ledge");
    let healed = ogeom::boolean::remove_faces(&mut model, &rebated, &feature, T)
        .unwrap()
        .shape;
    let diagnosis = ogeom::algo::check(&model, &healed, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    assert_eq!(walks::edges_walked_one_way(&model, &healed), 0);
    let faces = explore_unique(&model, &healed, ShapeType::Face).unwrap();
    assert_eq!(faces.len(), 3, "a wall and two discs");
    assert!(faces_where(&model, &healed, |s| !on_the_drum(s)).is_empty());
    let want = core::f64::consts::PI * radius * radius * height;
    let measured = volume(&model, &healed);
    assert!(
        (measured - want).abs() < want * 1e-12,
        "the drum, exactly: {measured} against {want}"
    );
}

/// A feature on a drum of radius 10 and height 40 (or a frustum narrowing
/// from 10 to 6 over 40), its faces removed: what was cut or fused is
/// `tool`, standing across the wall's seam, which a primitive puts at its
/// frame's x axis. The rim crosses the seam, so it is no inner loop of the
/// wall but runs between two pieces of the seam in the wall's outer wire.
/// The pieces join again and the wall grows over the wound: the drum or
/// frustum back to its closed-form volume, three faces, valid, drawing
/// closed, and the wall seamed by one edge.
fn removing_across_the_seam(
    top: f64,
    tool: impl Fn(&mut Model) -> Shape,
    fused: bool,
    named: usize,
) {
    use core::f64::consts::PI;
    let (radius, height) = (10.0, 40.0);
    let mut model = Model::new();
    let body = if top == radius {
        ogeom::algo::make_cylinder(&mut model, Frame::WORLD, radius, height, T)
    } else {
        ogeom::algo::make_cone(&mut model, Frame::WORLD, radius, top, height, T)
    }
    .unwrap()
    .shape;
    let feature_tool = tool(&mut model);
    let featured = if fused {
        ogeom::boolean::fuse(&mut model, &body, &feature_tool, T)
    } else {
        ogeom::boolean::cut(&mut model, &body, &feature_tool, T)
    }
    .unwrap()
    .shape;
    let on_the_body = |s: &SurfaceGeometry| match s {
        SurfaceGeometry::Cylinder(c) => (c.cylinder().radius() - radius).abs() <= 1e-9,
        SurfaceGeometry::Cone(_) => true,
        SurfaceGeometry::Plane(p) => {
            let n = p.plane().normal().vector();
            let z = p.plane().frame().origin().z;
            n.z.abs() >= 1.0 - 1e-12 && (z.abs() <= 1e-9 || (z - height).abs() <= 1e-9)
        }
        _ => false,
    };
    let feature = faces_where(&model, &featured, |s| !on_the_body(s));
    assert_eq!(feature.len(), named, "the feature's own faces");
    let built = ogeom::boolean::remove_faces(&mut model, &featured, &feature, T).unwrap();
    let healed = built.shape;
    let diagnosis = ogeom::algo::check(&model, &healed, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    assert_eq!(walks::edges_walked_one_way(&model, &healed), 0);
    let mesh = ogeom::mesh::triangulate(&model, &healed, Deflection::default(), T).unwrap();
    assert!(mesh.is_closed(), "the body draws closed");
    let faces = explore_unique(&model, &healed, ShapeType::Face).unwrap();
    assert_eq!(faces.len(), 3, "a wall and two discs");
    for face in feature {
        assert!(built.history.is_deleted(&face));
    }
    let walls = faces_where(&model, &healed, |s| {
        matches!(s, SurfaceGeometry::Cylinder(_) | SurfaceGeometry::Cone(_))
    });
    let [wall] = walls.as_slice() else {
        panic!("one wall, not {}", walls.len());
    };
    let mut walked: Vec<Shape> = Vec::new();
    for wire in model
        .ordered_children_of(&wall.oriented(Orientation::Forward))
        .unwrap()
    {
        walked.extend(model.ordered_children_of(&wire).unwrap());
    }
    let seams = walked
        .iter()
        .filter(|e| walked.iter().filter(|o| o.node() == e.node()).count() == 2)
        .count();
    assert_eq!(seams, 2, "one seam edge, walked up and down");
    let want = PI * height / 3.0 * (radius * radius + radius * top + top * top);
    let measured = volume(&model, &healed);
    assert!(
        (measured - want).abs() < want * 1e-12,
        "the body, exactly: {measured} against {want}"
    );
}

/// The frame of a cylinder standing at `at` along `axis`.
fn standing(at: Point, axis: Direction) -> Frame {
    let across = if axis == Direction::Z {
        Direction::X
    } else {
        Direction::Z
    };
    Frame::new(at, axis, across, T).unwrap()
}

/// A cross hole of radius 2 right through the drum along its seam's
/// radius: one rim across the seam, the other an inner loop opposite.
#[test]
fn removing_a_cross_hole_across_a_drums_seam_restores_the_drum() {
    removing_across_the_seam(
        10.0,
        |m| {
            let at = standing(Point::new(-12.0, 0.0, 20.0), Direction::X);
            ogeom::algo::make_cylinder(m, at, 2.0, 24.0, T)
                .unwrap()
                .shape
        },
        false,
        1,
    );
}

/// A blind hole of radius 2 drilled 5 deep into the drum across its seam:
/// its wall and its floor.
#[test]
fn removing_a_blind_hole_across_a_drums_seam_restores_the_drum() {
    removing_across_the_seam(
        10.0,
        |m| {
            let at = standing(Point::new(5.0, 0.0, 20.0), Direction::X);
            ogeom::algo::make_cylinder(m, at, 2.0, 10.0, T)
                .unwrap()
                .shape
        },
        false,
        2,
    );
}

/// A boss of radius 3 fused on the drum's side across its seam: its wall
/// and its cap.
#[test]
fn removing_a_boss_across_a_drums_seam_restores_the_drum() {
    removing_across_the_seam(
        10.0,
        |m| {
            let at = standing(Point::new(5.0, 0.0, 20.0), Direction::X);
            ogeom::algo::make_cylinder(m, at, 3.0, 10.0, T)
                .unwrap()
                .shape
        },
        true,
        2,
    );
}

/// A cross hole right through a frustum across its seam: the seam is a
/// ruling of the cone, and the frustum comes back exactly.
#[test]
fn removing_a_cross_hole_across_a_frustums_seam_restores_it() {
    removing_across_the_seam(
        6.0,
        |m| {
            let at = standing(Point::new(-12.0, 0.0, 20.0), Direction::X);
            ogeom::algo::make_cylinder(m, at, 2.0, 24.0, T)
                .unwrap()
                .shape
        },
        false,
        1,
    );
}

/// `feature` removed from `solid`: valid, no edge walked one way, drawing
/// closed, `faces` faces, and `want` as its volume within 1e-12 relative.
fn removes_to(model: &mut Model, solid: &Shape, feature: &[Shape], faces: usize, want: f64) {
    let healed = ogeom::boolean::remove_faces(model, solid, feature, T)
        .unwrap()
        .shape;
    let diagnosis = ogeom::algo::check(model, &healed, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    assert_eq!(walks::edges_walked_one_way(model, &healed), 0);
    let mesh = ogeom::mesh::triangulate(model, &healed, Deflection::default(), T).unwrap();
    assert!(mesh.is_closed(), "draws closed");
    assert_eq!(
        explore_unique(model, &healed, ShapeType::Face)
            .unwrap()
            .len(),
        faces
    );
    let measured = volume(model, &healed);
    assert!(
        (measured - want).abs() < want * 1e-12,
        "exactly: {measured} against {want}"
    );
}

/// A cylinder of radius `r` along x through `(x, 0, z)`, 24 long from x.
fn drill_along_x(model: &mut Model, x: f64, z: f64, r: f64) -> Shape {
    let at = standing(Point::new(x, 0.0, z), Direction::X);
    ogeom::algo::make_cylinder(model, at, r, 24.0, T)
        .unwrap()
        .shape
}

/// A tube (radius 10, bore 6, height 40) whose outer and inner walls both
/// have their seams at the frame's x axis, a cross hole of radius 2 right
/// through it there: each wall's seam is cut by one of the hole's two
/// walls, and the hole removes from both, the tube back exactly.
#[test]
fn removing_a_cross_hole_across_both_seams_of_a_tube_restores_it() {
    use core::f64::consts::PI;
    let mut model = Model::new();
    let drum = ogeom::algo::make_cylinder(&mut model, Frame::WORLD, 10.0, 40.0, T)
        .unwrap()
        .shape;
    let bore = ogeom::algo::make_cylinder(
        &mut model,
        standing(Point::new(0.0, 0.0, -1.0), Direction::Z),
        6.0,
        42.0,
        T,
    )
    .unwrap()
    .shape;
    let tube = ogeom::boolean::cut(&mut model, &drum, &bore, T)
        .unwrap()
        .shape;
    let drill = drill_along_x(&mut model, -12.0, 20.0, 2.0);
    let drilled = ogeom::boolean::cut(&mut model, &tube, &drill, T)
        .unwrap()
        .shape;
    let holes = faces_where(
        &model,
        &drilled,
        |s| matches!(s, SurfaceGeometry::Cylinder(c) if (c.cylinder().radius() - 2.0).abs() <= 1e-9),
    );
    assert_eq!(holes.len(), 2, "the hole's wall through each side");
    removes_to(&mut model, &drilled, &holes, 4, PI * (100.0 - 36.0) * 40.0);
}

/// Two blind holes on the drum's seam, one above the other, removed in one
/// call: the seam is cut into three pieces, and the second removal joins
/// the first's joined edge to the last piece.
#[test]
fn removing_two_holes_along_a_drums_seam_restores_the_drum() {
    use core::f64::consts::PI;
    let mut model = Model::new();
    let mut solid = ogeom::algo::make_cylinder(&mut model, Frame::WORLD, 10.0, 40.0, T)
        .unwrap()
        .shape;
    for z in [12.0, 28.0] {
        let drill = drill_along_x(&mut model, 5.0, z, 2.0);
        solid = ogeom::boolean::cut(&mut model, &solid, &drill, T)
            .unwrap()
            .shape;
    }
    let holes = faces_where(&model, &solid, |s| match s {
        SurfaceGeometry::Cylinder(c) => (c.cylinder().radius() - 2.0).abs() <= 1e-9,
        SurfaceGeometry::Plane(p) => p.plane().normal().vector().x.abs() >= 1.0 - 1e-12,
        _ => false,
    });
    assert_eq!(holes.len(), 4, "two walls and two floors");
    removes_to(&mut model, &solid, &holes, 3, PI * 100.0 * 40.0);
}

/// A cross hole of radius 2 through a ball of radius 10 at its equator,
/// across its seam: the seam is a meridian, a circle whose pcurves are
/// lines, and the ball comes back exactly.
#[test]
fn removing_a_cross_hole_across_a_balls_seam_restores_the_ball() {
    use core::f64::consts::PI;
    let mut model = Model::new();
    let ball = ogeom::algo::make_sphere(&mut model, Frame::WORLD, 10.0, T)
        .unwrap()
        .shape;
    let drill = drill_along_x(&mut model, -12.0, 0.0, 2.0);
    let drilled = ogeom::boolean::cut(&mut model, &ball, &drill, T)
        .unwrap()
        .shape;
    let hole = faces_where(&model, &drilled, |s| {
        matches!(s, SurfaceGeometry::Cylinder(_))
    });
    assert_eq!(hole.len(), 1);
    removes_to(&mut model, &drilled, &hole, 1, 4.0 / 3.0 * PI * 1000.0);
}

/// A hole across the drum's seam at its bottom rim: the wound also takes a
/// notch out of the bottom disc, so the wall's rim runs end on the bottom
/// circle as well as on the seam. That is no rim closed over the seam: the
/// extension closes the bottom circle across the notch, cut where the seam
/// reaches it, and the drum comes back exactly.
#[test]
fn removing_a_hole_across_a_drums_seam_at_its_rim_restores_it() {
    let mut model = Model::new();
    let drum = ogeom::algo::make_cylinder(&mut model, Frame::WORLD, 10.0, 40.0, T)
        .unwrap()
        .shape;
    let drill = drill_along_x(&mut model, 5.0, 0.0, 2.0);
    let drilled = ogeom::boolean::cut(&mut model, &drum, &drill, T)
        .unwrap()
        .shape;
    let hole = faces_where(&model, &drilled, |s| match s {
        SurfaceGeometry::Cylinder(c) => (c.cylinder().radius() - 2.0).abs() <= 1e-9,
        SurfaceGeometry::Plane(p) => p.plane().normal().vector().x.abs() >= 1.0 - 1e-12,
        _ => false,
    });
    assert_eq!(hole.len(), 2, "the hole's wall and floor");
    removing_restores_the_shaft(&mut model, &drilled, &hole);
}

/// A shaft of radius 10 and height 40 with a 5 x 5 keyway cut along it
/// from `z0` to `z1`, its middle at angle `at` from the x axis, where the
/// wall's seam stands.
fn keyed_shaft(model: &mut Model, at: f64, z: (f64, f64)) -> Shape {
    let shaft = ogeom::algo::make_cylinder(model, Frame::WORLD, 10.0, 40.0, T)
        .unwrap()
        .shape;
    let (c, s) = (at.cos(), at.sin());
    let frame = Frame::new(
        Point::new(7.0 * c - 2.5 * s, 7.0 * s + 2.5 * c, z.0),
        Direction::Z,
        Direction::new(Vector::new(s, -c, 0.0), T).unwrap(),
        T,
    )
    .unwrap();
    let key = ogeom::algo::make_box(model, frame, (5.0, 5.0, z.1 - z.0), T)
        .unwrap()
        .shape;
    ogeom::boolean::cut(model, &shaft, &key, T).unwrap().shape
}

/// The keyway's own faces: every face of `keyed` off the shaft's wall and
/// its two ends.
fn keyway_faces(model: &Model, keyed: &Shape) -> Vec<Shape> {
    faces_where(model, keyed, |s| match s {
        SurfaceGeometry::Cylinder(c) => (c.cylinder().radius() - 10.0).abs() > 1e-9,
        SurfaceGeometry::Plane(p) => {
            let z = p.plane().frame().origin().z;
            p.plane().normal().vector().z.abs() < 0.5 || (z.abs() > 1e-9 && (z - 40.0).abs() > 1e-9)
        }
        _ => true,
    })
}

/// A keyway at angle `at` from `z.0` to `z.1` removed: the shaft back,
/// valid, drawing closed, a wall and two ends, the wall seamed by one edge,
/// and 4000 pi as its volume within 1e-12 relative.
fn removing_a_keyway_restores_the_shaft(at: f64, z: (f64, f64), named: usize) {
    let mut model = Model::new();
    let keyed = keyed_shaft(&mut model, at, z);
    let feature = keyway_faces(&model, &keyed);
    assert_eq!(feature.len(), named, "the keyway's own faces");
    removing_restores_the_shaft(&mut model, &keyed, &feature);
}

/// The feature cut from the shaft of radius 10 and height 40, its faces
/// removed: the shaft back, valid, drawing closed, a wall and two ends,
/// the wall seamed by one edge, and 4000 pi as its volume within 1e-12
/// relative.
fn removing_restores_the_shaft(model: &mut Model, keyed: &Shape, feature: &[Shape]) {
    use core::f64::consts::PI;
    let healed = ogeom::boolean::remove_faces(model, keyed, feature, T)
        .unwrap()
        .shape;
    let diagnosis = ogeom::algo::check(model, &healed, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    assert_eq!(walks::edges_walked_one_way(model, &healed), 0);
    let mesh = ogeom::mesh::triangulate(model, &healed, Deflection::default(), T).unwrap();
    assert!(mesh.is_closed(), "the shaft draws closed");
    let faces = explore_unique(model, &healed, ShapeType::Face).unwrap();
    assert_eq!(faces.len(), 3, "a wall and two ends");
    let walls = faces_where(model, &healed, |s| {
        matches!(s, SurfaceGeometry::Cylinder(_))
    });
    let [wall] = walls.as_slice() else {
        panic!("one wall, not {}", walls.len());
    };
    let mut walked: Vec<Shape> = Vec::new();
    for wire in model
        .ordered_children_of(&wall.oriented(Orientation::Forward))
        .unwrap()
    {
        walked.extend(model.ordered_children_of(&wire).unwrap());
    }
    let seams = walked
        .iter()
        .filter(|e| walked.iter().filter(|o| o.node() == e.node()).count() == 2)
        .count();
    assert_eq!(seams, 2, "one seam edge, walked up and down");
    let want = PI * 100.0 * 40.0;
    let measured = volume(model, &healed);
    assert!(
        (measured - want).abs() < want * 1e-12,
        "the shaft, exactly: {measured} against {want}"
    );
}

/// A keyway along the shaft's whole length, a quarter turn from the wall's
/// seam: the wall meets itself across the slot and grows back over it as a
/// band between its two rings, and each end's notch closes with the arc of
/// its circle between the slot's sides.
#[test]
fn removing_a_keyway_along_a_whole_shaft_restores_it() {
    removing_a_keyway_restores_the_shaft(core::f64::consts::FRAC_PI_2, (-1.0, 41.0), 3);
}

/// The same keyway over the wall's seam: the wall has no seam left, and the
/// band grows back with one of its own.
#[test]
fn removing_a_keyway_along_a_whole_shaft_over_its_seam_restores_it() {
    removing_a_keyway_restores_the_shaft(0.0, (-1.0, 41.0), 3);
}

/// A keyway open at the top end only, stopping 10 short of the bottom: its
/// sides, floor and end. The wall's run is bridged by the top circle's arc
/// across the slot, the same arc that closes the top's notch.
#[test]
fn removing_a_keyway_open_at_one_end_restores_the_shaft() {
    removing_a_keyway_restores_the_shaft(core::f64::consts::FRAC_PI_2, (10.0, 41.0), 4);
}

/// The same, over the wall's seam.
#[test]
fn removing_a_keyway_open_at_one_end_over_the_seam_restores_the_shaft() {
    removing_a_keyway_restores_the_shaft(0.0, (10.0, 41.0), 4);
}

/// A keyway along the whole shaft with a hole drilled into the wall
/// elsewhere, the keyway alone removed: the wall to grow back as a band
/// holds the hole's rim as a second wire, which the band is not built
/// with, and the removal is refused by name.
#[test]
fn a_whole_keyway_beside_a_hole_in_the_wall_is_refused_by_name() {
    let mut model = Model::new();
    let keyed = keyed_shaft(&mut model, core::f64::consts::FRAC_PI_2, (-1.0, 41.0));
    let feature = keyway_faces(&model, &keyed);
    let at = Frame::new(
        Point::new(0.0, -5.0, 20.0),
        Direction::new(Vector::new(0.0, -1.0, 0.0), T).unwrap(),
        Direction::X,
        T,
    )
    .unwrap();
    let drill = ogeom::algo::make_cylinder(&mut model, at, 2.0, 10.0, T)
        .unwrap()
        .shape;
    let drilled = ogeom::boolean::cut(&mut model, &keyed, &drill, T)
        .unwrap()
        .shape;
    let mut kept = Vec::new();
    for face in keyway_faces(&model, &drilled) {
        let bounds = ogeom::algo::shape_bounds(&model, &face, T).unwrap();
        if bounds.high().unwrap().y > 0.0 {
            kept.push(face);
        }
    }
    assert_eq!(kept.len(), feature.len(), "the keyway's faces");
    let err = ogeom::boolean::remove_faces(&mut model, &drilled, &kept, T).unwrap_err();
    assert!(
        err.to_string()
            .contains("cut right across holds 1 more wires"),
        "{err}"
    );
}

/// A keyway along the whole shaft at 45 degrees from the wall's seam.
#[test]
fn removing_a_keyway_along_a_whole_shaft_at_an_angle_restores_it() {
    removing_a_keyway_restores_the_shaft(core::f64::consts::FRAC_PI_4, (-1.0, 41.0), 3);
}

/// A screwdriver slot 3 wide and 4 deep right across the shaft's top end,
/// along y and then along x, over the wall's seam: the top comes back as
/// one disc through both halves' arcs and the two recovered across the
/// slot, the wall's two notches bridged by those arcs, and the seam run on
/// to the cut where it reaches one of them.
#[test]
fn removing_a_slot_across_a_shafts_end_restores_it() {
    for along_x in [false, true] {
        let mut model = Model::new();
        let shaft = ogeom::algo::make_cylinder(&mut model, Frame::WORLD, 10.0, 40.0, T)
            .unwrap()
            .shape;
        let (at, size) = if along_x {
            (Point::new(-11.0, -1.5, 36.0), (22.0, 3.0, 5.0))
        } else {
            (Point::new(-1.5, -11.0, 36.0), (3.0, 22.0, 5.0))
        };
        let frame = Frame::new(at, Direction::Z, Direction::X, T).unwrap();
        let tool = ogeom::algo::make_box(&mut model, frame, size, T)
            .unwrap()
            .shape;
        let slotted = ogeom::boolean::cut(&mut model, &shaft, &tool, T)
            .unwrap()
            .shape;
        let feature = keyway_faces(&model, &slotted);
        assert_eq!(feature.len(), 3, "the slot's own faces");
        removing_restores_the_shaft(&mut model, &slotted, &feature);
    }
}

/// A drum r = 10, h = 20 with a cut 3 deep across its end, the cut's
/// faces picked off the drum: the slab of the end standing `lo..hi` along
/// the horizontal `u` at `degrees` from x, running right across.
fn drum_cut_across_its_end(
    model: &mut Model,
    degrees: f64,
    (lo, hi): (f64, f64),
) -> (Shape, Vec<Shape>) {
    let (radius, height, depth) = (10.0, 20.0, 3.0);
    let drum = ogeom::algo::make_cylinder(model, Frame::WORLD, radius, height, T)
        .unwrap()
        .shape;
    let (sin, cos) = degrees.to_radians().sin_cos();
    let u = Vector::new(cos, sin, 0.0);
    let across = Vector::new(-sin, cos, 0.0);
    let corner = Point::new(0.0, 0.0, height - depth) + u * lo - across * (radius + 2.0);
    let at = Frame::new(corner, Direction::Z, Direction::new(u, T).unwrap(), T).unwrap();
    let tool = ogeom::algo::make_box(model, at, (hi - lo, 2.0 * radius + 4.0, 5.0), T)
        .unwrap()
        .shape;
    let cut = ogeom::boolean::cut(model, &drum, &tool, T).unwrap().shape;
    let on_the_drum = |s: &SurfaceGeometry| match s {
        SurfaceGeometry::Cylinder(c) => (c.cylinder().radius() - radius).abs() <= 1e-9,
        SurfaceGeometry::Plane(p) => {
            let z = p.plane().frame().origin().z;
            p.plane().normal().vector().z.abs() > 1.0 - 1e-12
                && (z.abs() <= 1e-9 || (z - height).abs() <= 1e-9)
        }
        _ => false,
    };
    let feature = faces_where(model, &cut, |s| !on_the_drum(s));
    (cut, feature)
}

/// A slot or a step cut right across a drum's end removed:
/// the end's circle crosses the wound on both sides of the drum for a
/// slot, once the long way round for a step, each stretch the wound took
/// closes, and the drum comes back whole, its end one disc of area pi r^2
/// and its volume pi r^2 h. Square to x and at 45 degrees, centred and
/// off centre, and through the wall's seam at x = 10.
#[test]
fn a_slot_or_step_across_a_drums_end_removes_and_the_drum_comes_back() {
    let (radius, height) = (10.0, 20.0);
    let cases = [
        (0.0, (-2.0, 2.0), 3),
        (0.0, (3.0, 6.0), 3),
        (45.0, (-2.0, 2.0), 3),
        (45.0, (3.0, 6.0), 3),
        (45.0, (-12.0, 3.0), 2),
        (90.0, (-2.0, 2.0), 3),
    ];
    for (degrees, span, faces_cut) in cases {
        let mut model = Model::new();
        let (cut, feature) = drum_cut_across_its_end(&mut model, degrees, span);
        assert_eq!(
            feature.len(),
            faces_cut,
            "{degrees} {span:?}: the cut's own faces"
        );
        let healed = ogeom::boolean::remove_faces(&mut model, &cut, &feature, T)
            .unwrap()
            .shape;
        let diagnosis = ogeom::algo::check(&model, &healed, T).unwrap();
        assert!(diagnosis.is_valid(), "{degrees} {span:?}: {diagnosis}");
        assert_eq!(walks::edges_walked_one_way(&model, &healed), 0);
        let faces = explore_unique(&model, &healed, ShapeType::Face).unwrap();
        assert_eq!(faces.len(), 3, "{degrees} {span:?}: a wall and two discs");
        let ends = faces_where(
            &model,
            &healed,
            |s| matches!(s, SurfaceGeometry::Plane(p) if (p.plane().frame().origin().z - height).abs() <= 1e-9),
        );
        assert_eq!(
            ends.len(),
            1,
            "{degrees} {span:?}: the end is one disc again"
        );
        let area = ogeom::algo::surface_properties(&model, &ends[0], Deflection::default(), T)
            .unwrap()
            .mass;
        let disc = core::f64::consts::PI * radius * radius;
        assert!(
            (area - disc).abs() < disc * 1e-9,
            "{degrees} {span:?}: the end's disc, {area} against {disc}"
        );
        let want = disc * height;
        let measured = volume(&model, &healed);
        assert!(
            (measured - want).abs() < want * 1e-12,
            "{degrees} {span:?}: the drum, exactly: {measured} against {want}"
        );
    }
}

/// A block 20 x 10 x 10 with slots 2 wide and 1 deep down its front face
/// from the top edge to z = 5, one at each of `slots` along x, joined by a
/// groove 2 tall along the front face at their feet: one feature. With
/// `kept`, a notch 1 wide and 1 deep across the top edge at that x, apart
/// from the slots and not removed. Gives the part and the feature's faces,
/// every face off the block's own six planes and off the kept notch; there
/// must be `named` of them.
fn slotted_block(
    model: &mut Model,
    slots: &[f64],
    kept: Option<f64>,
    named: usize,
) -> (Shape, Vec<Shape>) {
    let block = |model: &mut Model, at: (f64, f64, f64), size: (f64, f64, f64)| {
        let frame =
            Frame::new(Point::new(at.0, at.1, at.2), Direction::Z, Direction::X, T).unwrap();
        ogeom::algo::make_box(model, frame, size, T).unwrap().shape
    };
    let (Some(first), Some(last)) = (slots.first(), slots.last()) else {
        panic!("no slots");
    };
    let body = block(model, (0.0, 0.0, 0.0), (20.0, 10.0, 10.0));
    let mut tool = block(model, (*first, -1.0, 5.0), (last + 2.0 - first, 2.0, 2.0));
    for at in slots {
        let slot = block(model, (*at, -1.0, 5.0), (2.0, 2.0, 6.0));
        tool = ogeom::boolean::fuse(model, &tool, &slot, T).unwrap().shape;
    }
    let mut part = ogeom::boolean::cut(model, &body, &tool, T).unwrap().shape;
    if let Some(x) = kept {
        let notch = block(model, (x, -1.0, 9.0), (1.0, 2.0, 2.0));
        part = ogeom::boolean::cut(model, &part, &notch, T).unwrap().shape;
    }
    let feature: Vec<Shape> = faces_where(model, &part, |s| {
        let SurfaceGeometry::Plane(p) = s else {
            return false;
        };
        let n = p.plane().normal().vector();
        let o = p.plane().origin();
        let off = |c: f64, hi: f64| c.abs() > 1e-9 && (c - hi).abs() > 1e-9;
        if n.x.abs() > 0.5 {
            off(o.x, 20.0)
        } else if n.y.abs() > 0.5 {
            off(o.y, 10.0)
        } else {
            off(o.z, 10.0)
        }
    })
    .into_iter()
    .filter(|f| {
        let at = ogeom::algo::face_normal(model, f, T).unwrap().0;
        !kept.is_some_and(|x| at.x >= x - 1e-9 && at.x <= x + 1.0 + 1e-9 && at.z >= 9.0 - 1e-9)
    })
    .collect();
    assert_eq!(
        feature.len(),
        named,
        "the feature's faces as the cuts leave them"
    );
    (part, feature)
}

#[test]
fn removing_slots_on_an_edge_joined_by_a_groove_restores_the_block() {
    // The faces' centre falls at x = 10 on the surviving stretch of the
    // top edge between the slots, and at x = 5 on the short stretch
    // between two slots off to one side. Three slots leave two surviving
    // stretches between them. Each slot closes on its own: the block
    // back, six faces and 2000 exactly.
    for (slots, named) in [
        (&[2.0, 16.0][..], 15),
        (&[2.0, 6.0][..], 15),
        (&[2.0, 6.0, 16.0][..], 23),
    ] {
        let mut model = Model::new();
        let (part, feature) = slotted_block(&mut model, slots, None, named);
        removes_to(&mut model, &part, &feature, 6, 2000.0);
    }
}

#[test]
fn removing_two_slots_beside_a_kept_notch_on_their_edge_keeps_the_notch() {
    // A notch across the top edge at x 5..6, between the slots and not
    // removed, breaks the surviving stretch of the edge into two edges.
    // The slots close and the notch stays: ten faces, 2000 less the notch.
    let mut model = Model::new();
    let (part, feature) = slotted_block(&mut model, &[2.0, 16.0], Some(5.0), 15);
    removes_to(&mut model, &part, &feature, 10, 1999.0);
}

#[test]
fn slots_beside_a_kept_notch_at_a_held_stretchs_middle_are_refused_by_name() {
    // Slots at 2, 12 and 16 and a kept notch at x 14.5..15.5, right at the
    // middle of the surviving stretch 14..16: that stretch reads open next
    // to the open stretch 16..18, so which stretches the wound took is not
    // determined, and the removal is refused rather than built over what
    // survived.
    let mut model = Model::new();
    let (part, feature) = slotted_block(&mut model, &[2.0, 12.0, 16.0], Some(14.5), 23);
    let err = ogeom::boolean::remove_faces(&mut model, &part, &feature, T).unwrap_err();
    assert!(
        err.to_string().contains("4 of its 5 stretches open"),
        "{err}"
    );
}

fn sharp_solid(model: &Model, solid: &Shape, count: usize, expected: f64) {
    let diagnosis = ogeom::algo::check(model, solid, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    let shells = explore_unique(model, solid, ShapeType::Shell).unwrap();
    assert_eq!(shells.len(), 1);
    assert!(ogeom::algo::is_shell_closed(model, &shells[0]).unwrap());
    assert_eq!(walks::edges_walked_one_way(model, solid), 0);
    let faces = explore_unique(model, solid, ShapeType::Face).unwrap();
    assert_eq!(faces.len(), count);
    for (i, face) in faces.iter().enumerate() {
        for other in &faces[..i] {
            for sense in [other.clone(), other.reversed()] {
                assert!(!ogeom::algo::same_domain(model, face, &sense, T).unwrap());
            }
        }
    }
    // Closed-form planar and circular integration, allowing only accumulated
    // floating-point roundoff in chart changes and the boundary sums.
    let mass = volume(model, solid);
    assert!(
        (mass - expected).abs() <= 1e-12 * expected,
        "{mass} vs {expected}"
    );
}

fn sharp_vertices(model: &Model, solid: &Shape, expected: &[Point]) {
    let vertices = explore_unique(model, solid, ShapeType::Vertex).unwrap();
    assert_eq!(vertices.len(), expected.len());
    for p in expected {
        // A corner must coincide at the model's own vertex resolution.
        assert!(
            vertices.iter().any(|v| {
                let q = model.node(v).unwrap().data().as_vertex().unwrap().point;
                v.transform(model.datums())
                    .unwrap()
                    .apply(q)
                    .is_equal(*p, T)
            }),
            "missing {p:?}"
        );
    }
}

#[test]
fn exact_removal_recovers_box_vertices_at_end_faces_and_corner_balls() {
    // The 0.6-long rails are shorter than the end arcs or bevel ends:
    // edge length cannot distinguish a side plane from an end plane.
    for (length, bevel, all) in [(0.6, false, false), (0.6, true, false), (17.0, false, true)] {
        let mut m = Model::new();
        let block = ogeom::algo::make_box(&mut m, Frame::WORLD, (length, 9.0, 6.0), T)
            .unwrap()
            .shape;
        let edges = if all {
            explore_unique(&m, &block, ShapeType::Edge).unwrap()
        } else {
            vec![edge_near(&m, &block, Point::new(length / 2.0, 0.0, 6.0))]
        };
        let request = ogeom::fillet::BlendRequest::new();
        let request = if bevel {
            request.chamfer(edges, 1.0)
        } else {
            request.round(edges, 1.0)
        };
        let part = request.build(&mut m, &block, T).unwrap().shape;
        let found = if bevel {
            ogeom::heal::find_chamfers(&m, &part, 1.5, T)
        } else {
            ogeom::heal::find_rounds(&m, &part, 1.0, T)
        }
        .unwrap();
        let faces: Vec<_> = found.into_iter().flat_map(|f| f.faces).collect();
        let back = ogeom::boolean::remove_blends(&mut m, &part, &faces, T).unwrap();
        assert!(faces.iter().all(|f| back.history.is_deleted(f)));
        sharp_solid(&m, &back.shape, 6, length * 9.0 * 6.0);
        let mut corners = Vec::new();
        for x in [0.0, length] {
            for y in [0.0, 9.0] {
                for z in [0.0, 6.0] {
                    corners.push(Point::new(x, y, z));
                }
            }
        }
        sharp_vertices(&m, &back.shape, &corners);
    }
}

#[test]
fn exact_removal_recovers_cylinder_rims_and_one_seam() {
    use core::f64::consts::PI;
    for (bevel, both, radius) in [
        (true, true, 1.0),
        (false, true, 1.0),
        (false, false, 1.0),
        (false, true, 2.0),
    ] {
        let mut m = Model::new();
        let drum = ogeom::algo::make_cylinder(&mut m, Frame::WORLD, 5.0, 10.0, T)
            .unwrap()
            .shape;
        let mut rims = vec![edge_near(&m, &drum, Point::new(-5.0, 0.0, 10.0))];
        if both {
            rims.push(edge_near(&m, &drum, Point::new(-5.0, 0.0, 0.0)));
        }
        let request = ogeom::fillet::BlendRequest::new();
        let request = if bevel {
            request.chamfer(rims, radius)
        } else {
            request.round(rims, radius)
        };
        let part = request.build(&mut m, &drum, T).unwrap().shape;
        // Restating the same carriers tightens the wall's window to the
        // rounded part, so each rim lies outside it by the blend's width.
        let tight =
            ogeom::algo::restate_geometry(&mut m, &part, &|_| Ok(None), &|_, _| Ok(None), T)
                .unwrap()
                .shape;
        for solid in [&part, &tight] {
            let bands = faces_where(&m, solid, |s| {
                matches!(s, SurfaceGeometry::Cone(_) | SurfaceGeometry::Torus(_))
            });
            let back = ogeom::boolean::remove_blends(&mut m, solid, &bands, T).unwrap();
            assert!(bands.iter().all(|f| back.history.is_deleted(f)));
            sharp_solid(&m, &back.shape, 3, PI * 25.0 * 10.0);
            sharp_vertices(
                &m,
                &back.shape,
                &[Point::new(5.0, 0.0, 0.0), Point::new(5.0, 0.0, 10.0)],
            );
        }
    }
}

// Turning the frame about x and reversing the angle cancel at every t.
fn reversed_wall_rails(m: &mut Model, part: &Shape, height: f64) -> Shape {
    use ogeom::geom::{CircleCurve, Curve, Reversible};
    use ogeom::topo::EdgeRepr;
    // Keep the pcurves and both trim parameters untouched. The only
    // difference between the two inputs is the wall rails' space curves.
    let mut change = ogeom::algo::Reshape::new();
    for edge in edges_at_height(m, part, height) {
        let mut data = m.node(&edge).unwrap().data().as_edge().unwrap().clone();
        for repr in &mut data.representations {
            let EdgeRepr::Curve3d { curve, .. } = repr else {
                continue;
            };
            let Curve::Circle(c) = m.geometry().curve(*curve).unwrap() else {
                continue;
            };
            let r = c.forward(T).unwrap().circle();
            let f = r.frame();
            let turned = Frame::from_axes(f.origin(), f.x(), -f.y(), -f.z(), T).unwrap();
            let circle = Circle::new(turned, r.radius(), T).unwrap();
            let reversed = Curve::Circle(CircleCurve::new(circle)).reversed();
            *curve = m.geometry_mut().add_curve(reversed);
            let bounds = m.children_of(&edge.oriented(Orientation::Forward)).unwrap();
            let rail = m.add_edge(data, &bounds).unwrap();
            change.replace(&edge, rail);
            break;
        }
    }
    assert_eq!(change.len(), 2);
    change.apply(m, part).unwrap().shape
}

#[test]
fn exact_chain_keeps_the_outer_semicircles_at_tangent_joins() {
    let mut m = Model::new();
    let prism = stadium(&mut m, 14.0, 4.0, 6.0);
    let rim = edges_at_height(&m, &prism, 6.0);
    let part = ogeom::fillet::BlendRequest::new()
        .round(rim, 1.0)
        .build(&mut m, &prism, T)
        .unwrap()
        .shape;
    let reversed = reversed_wall_rails(&mut m, &part, 5.);
    // Restating the same carriers tightens the wall windows to the rounded part.
    let tight = ogeom::algo::restate_geometry(&mut m, &part, &|_| Ok(None), &|_, _| Ok(None), T)
        .unwrap()
        .shape;
    for solid in [&part, &reversed, &tight] {
        let bands: Vec<_> = ogeom::heal::find_rounds(&m, solid, 1.0, T)
            .unwrap()
            .into_iter()
            .flat_map(|f| f.faces)
            .collect();
        let back = ogeom::boolean::remove_blends(&mut m, solid, &bands, T).unwrap();
        assert!(bands.iter().all(|f| back.history.is_deleted(f)));
        sharp_solid(
            &m,
            &back.shape,
            6,
            (14.0 * 8.0 + core::f64::consts::PI * 16.0) * 6.0,
        );
        let mut corners = Vec::new();
        for x in [0., 14.] {
            for y in [-4., 4.] {
                for z in [0., 6.] {
                    corners.push(Point::new(x, y, z));
                }
            }
        }
        sharp_vertices(&m, &back.shape, &corners);
    }
}

fn rounded_box(m: &mut Model) -> Shape {
    let block = ogeom::algo::make_box(m, Frame::WORLD, (12., 9., 6.), T)
        .unwrap()
        .shape;
    let edge = edge_near(m, &block, Point::new(6., 0., 6.));
    ogeom::fillet::BlendRequest::new()
        .round([edge], 1.)
        .build(m, &block, T)
        .unwrap()
        .shape
}

#[test]
fn exact_removal_keeps_widened_images_and_contains_looser_edges() {
    use ogeom::core::Tolerance;
    let mut m = Model::new();
    let part = rounded_box(&mut m);
    let bands = faces_where(&m, &part, |s| matches!(s, SurfaceGeometry::Cylinder(_)));
    // Separate floors for the operation, faces, edges and vertices expose a
    // lost bound even if containment propagates a lower one to its children.
    let loose = Tolerances::with_scale(0.1).unwrap();
    for (kind, factor) in [
        (ShapeType::Face, 2.),
        (ShapeType::Edge, 3.),
        (ShapeType::Vertex, 4.),
    ] {
        for s in explore_unique(&m, &part, kind).unwrap() {
            m.widen(&s, Tolerance::new(factor * loose.confusion()).unwrap())
                .unwrap();
        }
    }
    let back = ogeom::boolean::remove_blends(&mut m, &part, &bands, loose).unwrap();
    sharp_solid(&m, &back.shape, 6, 12. * 9. * 6.);
    for kind in [ShapeType::Face, ShapeType::Edge, ShapeType::Vertex] {
        for old in explore_unique(&m, &part, kind).unwrap() {
            for new in back.history.trace(&old) {
                let bound = |s| m.tolerance_of(s).unwrap().unwrap().get();
                assert!(bound(new) >= bound(&old), "{kind:?} tolerance shrank");
            }
        }
    }
}

#[test]
fn exact_removal_reads_vertex_only_placements_in_world_space() {
    use ogeom::math::Transform;
    let mut m = Model::new();
    let part = rounded_box(&mut m);
    let mut reshape = ogeom::algo::Reshape::new();
    let shift = Vector::new(20., 30., 40.);
    for v in explore_unique(&m, &part, ShapeType::Vertex).unwrap() {
        let p = m.node(&v).unwrap().data().as_vertex().unwrap().point;
        let local = m.add_point(p - shift);
        reshape.replace(&v, m.placed(&local, Transform::translation(shift)));
    }
    let placed = reshape.apply(&mut m, &part).unwrap().shape;
    let reflected = ogeom::algo::transformed(
        &mut m,
        &part,
        Transform::translation(shift) * Transform::plane_mirror(Point::ORIGIN, Direction::X),
    )
    .unwrap()
    .shape;
    for solid in [&placed, &reflected] {
        let bands = faces_where(&m, solid, |s| matches!(s, SurfaceGeometry::Cylinder(_)));
        let back = ogeom::boolean::remove_blends(&mut m, solid, &bands, T).unwrap();
        assert!(bands.iter().all(|f| back.history.is_deleted(f)));
        sharp_solid(&m, &back.shape, 6, 12. * 9. * 6.);
    }
}

#[test]
fn exact_removal_ends_a_bevel_on_slanted_planes() {
    use ogeom::geom::PlaneSurface;
    use ogeom::math::Plane;
    let mut m = Model::new();
    // The caps are z = x tan(30 degrees) and its translate by 8.
    let slope = 1. / 3_f64.sqrt();
    let p = |x, y| Point::new(x, y, x * slope);
    let points = [p(0., 0.), p(9., 0.), p(10., 1.), p(10., 6.), p(0., 6.)];
    let wire = ogeom::algo::make_polygon(&mut m, &points, true, T)
        .unwrap()
        .shape;
    let edges = m.ordered_children_of(&wire).unwrap();
    let normal = Direction::new(Vector::new(-slope, 0., 1.), T).unwrap();
    let base = PlaneSurface::new(Plane::through(Point::ORIGIN, normal));
    let face = ogeom::algo::make_face_with_pcurves(&mut m, base.into(), &[edges], T)
        .unwrap()
        .shape;
    let part = ogeom::algo::make_prism(&mut m, &face, Vector::new(0., 0., 8.), T)
        .unwrap()
        .shape;
    let bevel = faces_where(&m, &part, |s| {
        matches!(s, SurfaceGeometry::Plane(q)
        if q.plane().contains(Point::new(9.5, 0.5, 9.), T))
    });
    let back = ogeom::boolean::remove_blends(&mut m, &part, &bevel, T).unwrap();
    // Every vertical fibre over the 10 by 6 rectangle has length 8.
    sharp_solid(&m, &back.shape, 6, 10. * 6. * 8.);
    let mut corners = Vec::new();
    for x in [0., 10.] {
        for y in [0., 6.] {
            corners.extend([p(x, y), p(x, y) + Vector::new(0., 0., 8.)]);
        }
    }
    sharp_vertices(&m, &back.shape, &corners);
}

#[test]
fn exact_removal_refuses_absent_and_double_intersections() {
    let mut m = Model::new();
    let drum = ogeom::algo::make_cylinder(&mut m, Frame::WORLD, 3.0, 10.0, T)
        .unwrap()
        .shape;
    let wall = faces_where(&m, &drum, |s| matches!(s, SurfaceGeometry::Cylinder(_)));
    let err = ogeom::boolean::remove_blends(&mut m, &drum, &wall, T).unwrap_err();
    assert!(err.to_string().contains("do not meet"), "{err}");

    // The flat of a half drum cuts the cylinder in two generators. Even
    // though one is much closer to this bevel, the supports alone give two.
    let frame = Frame::new(Point::new(-4.0, -4.0, -1.0), Direction::Z, Direction::X, T).unwrap();
    let tool = ogeom::algo::make_box(&mut m, frame, (4.0, 8.0, 12.0), T)
        .unwrap()
        .shape;
    let half = ogeom::boolean::cut(&mut m, &drum, &tool, T).unwrap().shape;
    let edge = edge_near(&m, &half, Point::new(0.0, 3.0, 5.0));
    let part = ogeom::fillet::BlendRequest::new()
        .chamfer([edge.clone()], 0.5)
        .build(&mut m, &half, T)
        .unwrap();
    let band = part.history.generated(&edge);
    let err = ogeom::boolean::remove_blends(&mut m, &part.shape, band, T).unwrap_err();
    assert!(
        err.to_string().contains("more than one candidate edge"),
        "{err}"
    );
}

#[test]
fn exact_removal_refuses_a_corner_occupied_by_another_wall() {
    use ogeom::geom::PlaneSurface;
    use ogeom::math::Plane;
    let mut m = Model::new();
    // The bevel joins (8, 0) to (10, 2). The hooked return reaches
    // (9.5, 0.5), strictly inside the triangle the sharp corner would add.
    let profile = [
        (0., 0.),
        (8., 0.),
        (10., 2.),
        (10., 6.),
        (-1., 6.),
        (-1., -2.),
        (11., -2.),
        (11., 0.5),
        (9.5, 0.5),
        (9.5, -1.),
        (0., -1.),
    ];
    let points: Vec<_> = profile
        .into_iter()
        .map(|(x, y)| Point::new(x, y, 0.))
        .collect();
    let wire = ogeom::algo::make_polygon(&mut m, &points, true, T)
        .unwrap()
        .shape;
    let edges = m.ordered_children_of(&wire).unwrap();
    let face = ogeom::algo::make_face_with_pcurves(
        &mut m,
        PlaneSurface::new(Plane::XY).into(),
        &[edges],
        T,
    )
    .unwrap()
    .shape;
    let part = ogeom::algo::make_prism(&mut m, &face, Vector::new(0., 0., 8.), T)
        .unwrap()
        .shape;
    let bevel = faces_where(
        &m,
        &part,
        |s| matches!(s, SurfaceGeometry::Plane(p) if p.plane().contains(Point::new(9., 1., 4.), T)),
    );
    let err = ogeom::boolean::remove_blends(&mut m, &part, &bevel, T).unwrap_err();
    assert!(err.to_string().contains("another face"), "{err}");
}

const TOO_NEAR: &str = "too near tangent";

/// Corners of the prism over a closed profile `outline` from z = 0 to 5.
fn prism_corners(outline: &[Point]) -> Vec<Point> {
    let up = Vector::new(0., 0., 5.);
    outline.iter().flat_map(|&p| [p, p + up]).collect()
}

/// The prism over `outline` from z = 0 to 5, and the side its edge from
/// point `i` to point `i + 1` swept out.
fn prism_over(m: &mut Model, outline: &[Point], i: usize) -> (Shape, Shape) {
    use ogeom::geom::PlaneSurface;
    use ogeom::math::Plane;
    let wire = ogeom::algo::make_polygon(m, outline, true, T)
        .unwrap()
        .shape;
    let edges = m.ordered_children_of(&wire).unwrap();
    let face =
        ogeom::algo::make_face_with_pcurves(m, PlaneSurface::new(Plane::XY).into(), &[edges], T)
            .unwrap()
            .shape;
    let prism = ogeom::algo::make_prism(m, &face, Vector::new(0., 0., 5.), T)
        .unwrap()
        .shape;
    let side = swept_side(m, &prism, outline[i], outline[(i + 1) % outline.len()]);
    (prism, side)
}

/// The planar face of `prism`, extruded along z, that the profile edge from
/// `a` to `b` swept out: its normal is nearest square to the edge and to z,
/// closer than its neighbours' however small the turn between them.
fn swept_side(m: &Model, prism: &Shape, a: Point, b: Point) -> Shape {
    let normal = Direction::from_cross(b - a, Vector::new(0., 0., 1.), T).unwrap();
    let mut best: Option<(f64, Shape)> = None;
    for side in explore_unique(m, prism, ShapeType::Face).unwrap() {
        let id = m.node(&side).unwrap().data().as_face().unwrap().surface;
        let Some(SurfaceGeometry::Plane(q)) = m.geometry().surface(id) else {
            continue;
        };
        let turn = q.plane().normal().angle(normal);
        let turn = turn.min(core::f64::consts::PI - turn);
        if best.as_ref().is_none_or(|(held, _)| turn < *held) {
            best = Some((turn, side));
        }
    }
    best.unwrap().1
}

/// Removing a bevel between two sides that turn by `kink` either brings
/// back every corner of the sharp prism within the confusion distance or
/// is refused because the sides meet too near tangent: `Ok(true)` and
/// `Ok(false)`, and anything else an error naming the case. The profile runs
/// (0, 0), (len, 0), the kinked side out to len (1 + cos), len sin and up
/// to len, turned by `turn` about the origin and moved out to (off, off).
/// The bevel joins the points 1 along either side of the corner (len, 0).
fn kinked_bevel_removal(off: f64, len: f64, kink: f64, turn: f64) -> Result<bool, String> {
    let (c, s) = (kink.cos(), kink.sin());
    let place = |x: f64, y: f64| {
        let (ct, st) = (turn.cos(), turn.sin());
        Point::new(off + ct * x - st * y, off + st * x + ct * y, 0.)
    };
    let far = (len + len * c, len * s);
    let sharp = [
        place(0., 0.),
        place(len, 0.),
        place(far.0, far.1),
        place(far.0, len),
        place(0., len),
    ];
    let bevelled = [
        place(0., 0.),
        place(len - 1., 0.),
        place(len + c, s),
        place(far.0, far.1),
        place(far.0, len),
        place(0., len),
    ];
    let mut m = Model::new();
    let (part, bevel) = prism_over(&mut m, &bevelled, 1);
    let label = format!("off {off:e}, length {len}, kink {kink:e}, turn {turn}");
    let back = match ogeom::boolean::remove_blends(&mut m, &part, core::slice::from_ref(&bevel), T)
    {
        Ok(back) => back,
        Err(err) if err.to_string().contains(TOO_NEAR) => return Ok(false),
        Err(err) => return Err(format!("{label}: {err}")),
    };
    assert!(back.history.is_deleted(&bevel), "{label}");
    let diagnosis = ogeom::algo::check(&m, &back.shape, T).unwrap();
    if !diagnosis.is_valid() {
        return Err(format!("{label}: {diagnosis}"));
    }
    let vertices = explore_unique(&m, &back.shape, ShapeType::Vertex).unwrap();
    let faces = explore_unique(&m, &back.shape, ShapeType::Face).unwrap();
    if vertices.len() != 10 || faces.len() != 7 {
        return Err(format!(
            "{label}: {} vertices, {} faces",
            vertices.len(),
            faces.len()
        ));
    }
    for p in prism_corners(&sharp) {
        let off = vertices
            .iter()
            .map(|v| {
                let q = m.node(v).unwrap().data().as_vertex().unwrap().point;
                v.transform(m.datums()).unwrap().apply(q).distance(p)
            })
            .fold(f64::INFINITY, f64::min);
        if off > T.confusion() {
            return Err(format!(
                "{label}: the corner at {p:?} came back {off:.1e} off"
            ));
        }
    }
    Ok(true)
}

#[test]
fn a_bevel_between_nearly_tangent_sides_comes_back_exact_or_is_refused() {
    let table = [
        (0., 10., 1e-3, 0.),
        (0., 10., 1e-5, 0.),
        (0., 100., 1e-6, 0.7),
        (0., 1000., 1e-9, 0.3),
        (1e3, 1000., 1e-8, 1.1),
        (1e4, 100., 1e-6, 0.7),
        (1e4, 100., 1e-5, 0.7),
        (1e4, 1000., 1e-8, 0.3),
        (1e5, 100., 1e-8, 0.7),
        (1e5, 100., 1e-7, 0.7),
        (1e5, 100., 1e-6, 0.7),
        (1e5, 100., 1e-5, 0.7),
        (1e5, 100., 1e-4, 0.7),
        (1e5, 100., 1e-3, 0.7),
        (1e5, 1000., 1e-9, 0.3),
        (1e6, 100., 1e-4, 0.7),
        (1e6, 100., 1e-3, 0.7),
    ];
    let mut kept = Vec::new();
    let mut wrong = Vec::new();
    for (off, len, kink, turn) in table {
        match kinked_bevel_removal(off, len, kink, turn) {
            Ok(true) => kept.push((off, kink)),
            Ok(false) => {}
            Err(failure) => wrong.push(failure),
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
    // Sides a thousandth of a radian apart still give their corner within
    // the confusion distance at the origin and a hundred metres out.
    for well in [(0., 1e-3), (0., 1e-5), (1e5, 1e-3)] {
        assert!(kept.contains(&well), "{well:?} refused; kept {kept:?}");
    }
}

/// Whether the ends of `edge` stand at different heights.
fn edge_rises(m: &Model, edge: &Shape) -> bool {
    let heights: Vec<f64> = m
        .children_of(edge)
        .unwrap()
        .iter()
        .map(|v| {
            let p = m.node(v).unwrap().data().as_vertex().unwrap().point;
            v.transform(m.datums()).unwrap().apply(p).z
        })
        .collect();
    heights.iter().any(|z| (z - heights[0]).abs() > 1.)
}

#[test]
fn builder_rounds_and_chamfers_remove_exactly_far_from_the_origin() {
    for off in [0., 1e5, 1e6] {
        for bevel in [false, true] {
            let mut m = Model::new();
            let at = Point::new(off, off, off);
            let frame = Frame::new(at, Direction::Z, Direction::X, T).unwrap();
            let block = ogeom::algo::make_box(&mut m, frame, (17., 9., 6.), T)
                .unwrap()
                .shape;
            // Rounds on every edge, with balls at the corners; chamfers on
            // the four upright edges, which share no corner.
            let edges: Vec<_> = explore_unique(&m, &block, ShapeType::Edge)
                .unwrap()
                .into_iter()
                .filter(|e| !bevel || edge_rises(&m, e))
                .collect();
            let request = ogeom::fillet::BlendRequest::new();
            let request = if bevel {
                request.chamfer(edges.clone(), 1.)
            } else {
                request.round(edges.clone(), 1.)
            };
            let built = request.build(&mut m, &block, T).unwrap();
            let part = built.shape;
            let faces: Vec<_> = if bevel {
                assert_eq!(edges.len(), 4);
                edges
                    .iter()
                    .flat_map(|e| built.history.generated(e).to_vec())
                    .collect()
            } else {
                ogeom::heal::find_rounds(&m, &part, 1., T)
                    .unwrap()
                    .into_iter()
                    .flat_map(|f| f.faces)
                    .collect()
            };
            let back = ogeom::boolean::remove_blends(&mut m, &part, &faces, T)
                .unwrap_or_else(|e| panic!("off {off:e}, bevel {bevel}: {e}"));
            let diagnosis = ogeom::algo::check(&m, &back.shape, T).unwrap();
            assert!(diagnosis.is_valid(), "{diagnosis}");
            let mut corners = Vec::new();
            for x in [0., 17.] {
                for y in [0., 9.] {
                    for z in [0., 6.] {
                        corners.push(at + Vector::new(x, y, z));
                    }
                }
            }
            sharp_vertices(&m, &back.shape, &corners);
        }
    }
}

/// A bevel's end faces z = x tan(a) + c turn towards the vertical crease as
/// a grows: each corner comes back within the confusion distance or the
/// removal is refused because the end face meets the edge too near tangent.
#[test]
fn a_bevel_ending_on_steep_end_faces_comes_back_exact_or_is_refused() {
    use ogeom::geom::PlaneSurface;
    use ogeom::math::Plane;
    let mut kept = Vec::new();
    for off in [0., 1e5] {
        for steep in [1. / 3_f64.sqrt(), 1e2, 1e4, 1e6] {
            let mut m = Model::new();
            let p = |x: f64, y: f64| Point::new(off + x, off + y, x * steep);
            let points = [p(0., 0.), p(9., 0.), p(10., 1.), p(10., 6.), p(0., 6.)];
            let wire = ogeom::algo::make_polygon(&mut m, &points, true, T)
                .unwrap()
                .shape;
            let edges = m.ordered_children_of(&wire).unwrap();
            let normal = Direction::new(Vector::new(-steep, 0., 1.), T).unwrap();
            let base = PlaneSurface::new(Plane::through(points[0], normal));
            let face = ogeom::algo::make_face_with_pcurves(&mut m, base.into(), &[edges], T)
                .unwrap()
                .shape;
            let prism = ogeom::algo::make_prism(&mut m, &face, Vector::new(0., 0., 8.), T).unwrap();
            let bevel = [swept_side(&m, &prism.shape, points[1], points[2])];
            let label = format!("off {off:e}, steep {steep:e}");
            match ogeom::boolean::remove_blends(&mut m, &prism.shape, &bevel, T) {
                Ok(back) => {
                    let diagnosis = ogeom::algo::check(&m, &back.shape, T).unwrap();
                    assert!(diagnosis.is_valid(), "{label}: {diagnosis}");
                    let mut corners = Vec::new();
                    for x in [0., 10.] {
                        for y in [0., 6.] {
                            corners.extend([p(x, y), p(x, y) + Vector::new(0., 0., 8.)]);
                        }
                    }
                    sharp_vertices(&m, &back.shape, &corners);
                    kept.push((off, steep));
                }
                Err(err) => assert!(err.to_string().contains(TOO_NEAR), "{label}: {err}"),
            }
        }
    }
    assert!(kept.contains(&(1e5, 1. / 3_f64.sqrt())), "{kept:?}");
}

/// Blends between a plane and a cylinder, cone or torus that meet nearly
/// tangent: the sides' common curve is not a crease this removal recovers,
/// and each is refused by name rather than rebuilt off the true edge.
#[test]
fn blends_between_a_plane_and_a_nearly_tangent_curved_side_are_refused() {
    let named = |label: &str, err: ogeom::core::OgeomError| {
        let text = err.to_string();
        eprintln!("{label}: {text}");
        assert!(
            [
                "more than one candidate edge",
                "two planes or a cylinder",
                "two distinct rails",
                TOO_NEAR,
                "parallel"
            ]
            .iter()
            .any(|n| text.contains(n)),
            "{label}: {text}"
        );
    };
    // A drum cut by the plane x = 10 cos(d) keeps a flat that meets the
    // wall at the angle d along two lines.
    for d in [1e-2, 1e-3] {
        let mut m = Model::new();
        let drum = ogeom::algo::make_cylinder(&mut m, Frame::WORLD, 10., 6., T)
            .unwrap()
            .shape;
        let at = Point::new(10. * f64::cos(d), -20., -1.);
        let tool = ogeom::algo::make_box(
            &mut m,
            Frame::new(at, Direction::Z, Direction::X, T).unwrap(),
            (20., 40., 8.),
            T,
        )
        .unwrap()
        .shape;
        let flat = ogeom::boolean::cut(&mut m, &drum, &tool, T).unwrap().shape;
        let edge = edge_near(&m, &flat, Point::new(10. * d.cos(), 10. * d.sin(), 3.));
        for bevel in [false, true] {
            let request = ogeom::fillet::BlendRequest::new();
            let width = 10. * d.sin() / 4.;
            let request = if bevel {
                request.chamfer([edge.clone()], width)
            } else {
                request.round([edge.clone()], width)
            };
            let Ok(part) = request.build(&mut m, &flat, T) else {
                eprintln!("plane/cylinder d {d:e} bevel {bevel}: the builder refused");
                continue;
            };
            let band = part.history.generated(&edge).to_vec();
            let label = format!("plane/cylinder d {d:e} bevel {bevel}");
            named(
                &label,
                ogeom::boolean::remove_blends(&mut m, &part.shape, &band, T).unwrap_err(),
            );
        }
    }
    // A frustum whose wall rises 0.01 over 9: its top rim meets the cap
    // a thousandth of a radian off flat.
    {
        let mut m = Model::new();
        let cone = ogeom::algo::make_cone(&mut m, Frame::WORLD, 10., 1., 0.01, T)
            .unwrap()
            .shape;
        let rim = edge_near(&m, &cone, Point::new(-1., 0., 0.01));
        for bevel in [false, true] {
            let request = ogeom::fillet::BlendRequest::new();
            let request = if bevel {
                request.chamfer([rim.clone()], 0.5)
            } else {
                request.round([rim.clone()], 0.5)
            };
            let Ok(part) = request.build(&mut m, &cone, T) else {
                eprintln!("plane/cone bevel {bevel}: the builder refused");
                continue;
            };
            let band = part.history.generated(&rim).to_vec();
            let label = format!("plane/cone bevel {bevel}");
            named(
                &label,
                ogeom::boolean::remove_blends(&mut m, &part.shape, &band, T).unwrap_err(),
            );
        }
    }
    // A drum's rim rounded into a torus, then cut by z = 10 - h just under
    // the round's top: the cut meets the torus nearly tangent.
    for h in [1e-3, 1e-5] {
        let mut m = Model::new();
        let drum = ogeom::algo::make_cylinder(&mut m, Frame::WORLD, 5., 10., T)
            .unwrap()
            .shape;
        let rim = edge_near(&m, &drum, Point::new(-5., 0., 10.));
        let rounded = ogeom::fillet::BlendRequest::new()
            .round([rim], 1.)
            .build(&mut m, &drum, T)
            .unwrap()
            .shape;
        let at = Point::new(-10., -10., 10. - h);
        let tool = ogeom::algo::make_box(
            &mut m,
            Frame::new(at, Direction::Z, Direction::X, T).unwrap(),
            (20., 20., 5.),
            T,
        )
        .unwrap()
        .shape;
        let Ok(cut) = ogeom::boolean::cut(&mut m, &rounded, &tool, T) else {
            eprintln!("plane/torus h {h:e}: the cut refused");
            continue;
        };
        let cut = cut.shape;
        let r = 4. + (1. - (1. - h) * (1. - h)).sqrt();
        let edge = edge_near(&m, &cut, Point::new(-r, 0., 10. - h));
        for bevel in [false, true] {
            let request = ogeom::fillet::BlendRequest::new();
            let request = if bevel {
                request.chamfer([edge.clone()], 0.01)
            } else {
                request.round([edge.clone()], 0.01)
            };
            let Ok(part) = request.build(&mut m, &cut, T) else {
                eprintln!("plane/torus h {h:e} bevel {bevel}: the builder refused");
                continue;
            };
            let band = part.history.generated(&edge).to_vec();
            let label = format!("plane/torus h {h:e} bevel {bevel}");
            named(
                &label,
                ogeom::boolean::remove_blends(&mut m, &part.shape, &band, T).unwrap_err(),
            );
        }
    }
}
