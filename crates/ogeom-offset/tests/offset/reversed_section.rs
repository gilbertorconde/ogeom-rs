//! A closed wire reached reversed, such as the boundary of a face used
//! against its stored sense, is still closed, and a loft takes it as a
//! section whichever way it is reached. A loft to a point takes a section
//! walked either way round about its apex, and a face brought onto a
//! spine faces as it did, whichever way round its plane was fitted.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_core::Tolerances;
use ogeom_math::{Frame, Point};
use ogeom_topo::{Filter, Model, Shape, ShapeType, explore};

const T: Tolerances = Tolerances::millimetres();

fn point_of(model: &Model, vertex: &Shape) -> Point {
    let data = model
        .node(vertex)
        .and_then(|n| n.data().as_vertex())
        .unwrap();
    vertex.transform(model.datums()).unwrap().apply(data.point)
}

fn z_of(model: &Model, vertex: &Shape) -> f64 {
    point_of(model, vertex).z
}

/// The section's corners in its walk, from its start, drawn half size
/// about (5, 10) and 10 below: a loft takes each section in its own sense
/// from its own start, so the far section follows the near one's walk.
fn shrunk_below(model: &mut Model, section: &Shape) -> Shape {
    let corners: Vec<Point> = model
        .ordered_children_of(section)
        .unwrap()
        .iter()
        .map(|edge| {
            let (start, _) = ogeom_algo::edge_vertices(model, edge).unwrap().unwrap();
            let p = point_of(model, &start);
            Point::new(5.0 + (p.x - 5.0) / 2.0, 10.0 + (p.y - 10.0) / 2.0, -10.0)
        })
        .collect();
    ogeom_algo::make_polygon(model, &corners, true, T)
        .unwrap()
        .shape
}

/// The wire of a 10 x 20 x 5 box's face at z = 0, as the shell reaches it.
/// Its edges are stored in one order; reversed, the walk runs the other way.
fn bottom_wire(model: &mut Model) -> Shape {
    let block = ogeom_algo::make_box(model, Frame::WORLD, (10.0, 20.0, 5.0), T)
        .unwrap()
        .shape;
    let bottom = explore(model, &block, Filter::OfType(ShapeType::Face))
        .unwrap()
        .into_iter()
        .find(|face| {
            explore(model, face, Filter::OfType(ShapeType::Vertex))
                .unwrap()
                .iter()
                .all(|v| z_of(model, v).abs() < 1e-9)
        })
        .unwrap();
    model
        .children_of(&bottom)
        .unwrap()
        .into_iter()
        .find(|c| model.kind_of(c) == Ok(ShapeType::Wire))
        .unwrap()
}

#[test]
fn a_face_s_wire_is_closed_either_way() {
    let mut model = Model::new();
    let wire = bottom_wire(&mut model);
    for wire in [wire.clone(), wire.reversed()] {
        assert!(
            ogeom_algo::is_wire_closed(&model, &wire, T).unwrap(),
            "{:?}",
            wire.orientation()
        );
    }
}

#[test]
fn a_loft_from_a_face_s_wire_either_way_is_the_frustum() {
    let mut model = Model::new();
    let wire = bottom_wire(&mut model);
    for (section, ruled) in [
        (wire.clone(), true),
        (wire.clone(), false),
        (wire.reversed(), true),
        (wire.reversed(), false),
    ] {
        let sense = section.orientation();
        let rectangle = shrunk_below(&mut model, &section);
        let result =
            ogeom_offset::make_loft_solid(&mut model, &[section, rectangle], &[], ruled, T)
                .unwrap_or_else(|e| panic!("{sense:?} ruled {ruled}: {e}"));
        let diagnosis = ogeom_algo::check(&model, &result.shape, T).unwrap();
        assert!(
            diagnosis.is_valid(),
            "{sense:?} ruled {ruled}: {:?}",
            diagnosis.problems
        );
        // The pyramidal frustum: h/3 (A1 + A2 + sqrt(A1 A2)).
        let expected = 10.0 / 3.0 * (200.0 + 50.0 + 100.0);
        let measured = ogeom_algo::volume_properties(
            &model,
            &result.shape,
            ogeom_mesh::Deflection::default(),
            T,
        )
        .unwrap()
        .mass;
        assert!(
            (measured - expected).abs() < 1e-6 * expected,
            "{sense:?} ruled {ruled}: loft volume {measured} against {expected}"
        );
    }
}

#[test]
fn a_loft_to_a_point_from_a_section_either_way_round_is_the_pyramid() {
    // A 2 by 2 square lofted to a point 3 above its centre, walked either
    // way round about the apex: the pyramid, valid, of volume 2² 3 / 3,
    // its faces closed form, so to rounding.
    for clockwise in [false, true] {
        let mut model = Model::new();
        let mut corners = vec![
            Point::new(-1.0, -1.0, 0.0),
            Point::new(1.0, -1.0, 0.0),
            Point::new(1.0, 1.0, 0.0),
            Point::new(-1.0, 1.0, 0.0),
        ];
        if clockwise {
            corners.reverse();
        }
        let section = ogeom_algo::make_polygon(&mut model, &corners, true, T)
            .unwrap()
            .shape;
        let apex = ogeom_algo::make_vertex(&mut model, Point::new(0.0, 0.0, 3.0)).shape;
        let built = ogeom_offset::make_loft(&mut model, &section, &apex, T).unwrap();
        let diagnosis = ogeom_algo::check(&model, &built.shape, T).unwrap();
        assert!(diagnosis.is_valid(), "clockwise {clockwise}: {diagnosis}");
        let volume = ogeom_algo::volume_properties(
            &model,
            &built.shape,
            ogeom_mesh::Deflection::default(),
            T,
        )
        .unwrap()
        .mass;
        assert!(
            (volume - 4.0).abs() <= 1e-9 * 4.0,
            "clockwise {clockwise}: {volume}"
        );
    }
}

/// The outward normal of a planar face: its plane's, turned where the
/// face is used reversed.
fn facing(model: &Model, face: &Shape) -> ogeom_math::Vector {
    let data = model.node(face).unwrap().data().as_face().unwrap();
    let Some(ogeom_geom::SurfaceGeometry::Plane(plane)) = model.geometry().surface(data.surface)
    else {
        panic!("a planar face");
    };
    let normal = plane.plane().frame().z().vector();
    if face.orientation() == ogeom_topo::Orientation::Reversed {
        -normal
    } else {
        normal
    }
}

#[test]
fn a_face_brought_onto_a_spine_faces_as_it_did_either_way_round() {
    // The same square on the plane `z = 0`, facing `+z` and facing `-z`,
    // brought onto a spine starting 5 above it: the same points either
    // way, so the plane fitted through them is the same, and the face
    // still faces as it did, valid, of area 4.
    for up in [1.0, -1.0] {
        let mut model = Model::new();
        let corners = [
            Point::new(-1.0, -1.0, 0.0),
            Point::new(1.0, -1.0, 0.0),
            Point::new(1.0, 1.0, 0.0),
            Point::new(-1.0, 1.0, 0.0),
        ];
        let ring = ogeom_algo::make_polygon(&mut model, &corners, true, T)
            .unwrap()
            .shape;
        let normal = ogeom_math::Direction::new(ogeom_math::Vector::new(0.0, 0.0, up), T).unwrap();
        let plane = ogeom_math::Plane::through(Point::ORIGIN, normal);
        let surface = ogeom_geom::PlaneSurface::new(plane).into();
        let face = ogeom_algo::make_face(&mut model, surface, &[ring], T)
            .unwrap()
            .shape;
        let start = Point::new(0.0, 0.0, 5.0);
        let spine =
            ogeom_algo::make_polygon(&mut model, &[start, Point::new(0.0, 0.0, 9.0)], false, T)
                .unwrap()
                .shape;
        let placement = ogeom_offset::PipePlacement {
            contact: true,
            correction: false,
        };
        let brought = ogeom_offset::place_on_spine(&mut model, &face, &spine, placement, T)
            .unwrap()
            .shape;
        let diagnosis = ogeom_algo::check(&model, &brought, T).unwrap();
        assert!(diagnosis.is_valid(), "facing {up}: {diagnosis}");
        let turned = facing(&model, &brought).dot(facing(&model, &face));
        assert!((turned - 1.0).abs() <= 1e-12, "facing {up}: {turned}");
        let area =
            ogeom_algo::surface_properties(&model, &brought, ogeom_mesh::Deflection::default(), T)
                .unwrap()
                .mass;
        assert!((area - 4.0).abs() <= 1e-9 * 4.0, "facing {up}: {area}");
    }
}
