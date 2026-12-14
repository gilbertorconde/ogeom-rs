//! A face of a solid, revolved about an axis in its own plane or extruded,
//! sweeps as a fresh face with the same boundary does.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom::algo::Built;
use ogeom::algo::{check, make_face, make_polygon, make_prism, make_revolution, volume_properties};
use ogeom::core::Tolerances;
use ogeom::geom::{PlaneSurface, SurfaceGeometry};
use ogeom::math::{Axis, Direction, Plane, Point, Vector};
use ogeom::mesh::Deflection;
use ogeom::topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// A 40 x 30 x 10 block and its side face on `x = at`.
fn block_side(model: &mut Model, at: f64) -> Shape {
    let pts =
        [(0.0, 0.0), (40.0, 0.0), (40.0, 30.0), (0.0, 30.0)].map(|(x, y)| Point::new(x, y, 0.0));
    let wire = make_polygon(model, &pts, true, T).unwrap().shape;
    let surface = PlaneSurface::over(Plane::XY, (-1e3, 1e3), (-1e3, 1e3)).unwrap();
    let face = make_face(model, SurfaceGeometry::Plane(surface), &[wire], T)
        .unwrap()
        .shape;
    let block = make_prism(model, &face, Vector::new(0.0, 0.0, 10.0), T)
        .unwrap()
        .shape;
    explore_unique(model, &block, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| {
            let p = ogeom::algo::face_normal(model, f, T).unwrap().0;
            (p.x - at).abs() <= 1e-9
        })
        .unwrap()
}

#[test]
fn a_prisms_side_face_revolves_about_an_axis_in_its_plane() {
    for at in [40.0, 0.0] {
        let mut model = Model::new();
        let side = block_side(&mut model, at);
        let axis = Axis::new(
            Point::new(at, 0.0, 14.0),
            Direction::new(Vector::new(0.0, 1.0, 0.0), T).unwrap(),
        );
        let turned = make_revolution(&mut model, &side, axis, 1.0, T).unwrap();
        let d = check(&model, &turned.shape, T).unwrap();
        assert!(d.is_valid(), "{:?}", d.problems);
        walls_from_the_profile_edges(&model, &side, &turned);
        let v = volume_properties(&model, &turned.shape, Deflection::default(), T)
            .unwrap()
            .mass;
        assert!((v - 2700.0).abs() <= 2700.0 * 1e-6, "{v}");
    }
}

/// Where a vertex stands, its placement applied.
fn placed_point(model: &Model, vertex: &Shape) -> Point {
    let point = model
        .node(vertex)
        .unwrap()
        .data()
        .as_vertex()
        .unwrap()
        .point;
    vertex.transform(model.datums()).unwrap().apply(point)
}

/// The face's surface id.
fn surface_id(model: &Model, face: &Shape) -> ogeom::topo::SurfaceId {
    model.node(face).unwrap().data().as_face().unwrap().surface
}

/// Each of the profile's four edges generates exactly one face of the
/// result, the wall its own line sweeps: the bottom edge (z = 0) the
/// cylinder of radius 14, the top edge (z = 10) the one of radius 4, and
/// the ends (y = 0, y = 30) the planes there. Each wall is found in the
/// result by its geometry and matched to the history's face by surface id.
fn walls_from_the_profile_edges(model: &Model, side: &Shape, turned: &Built) {
    let faces = explore_unique(model, &turned.shape, ShapeType::Face).unwrap();
    let wall = |want: &dyn Fn(&SurfaceGeometry, Point) -> bool| -> Shape {
        let found: Vec<&Shape> = faces
            .iter()
            .filter(|f| {
                let surface = model.geometry().surface(surface_id(model, f)).unwrap();
                let at = ogeom::algo::face_normal(model, f, T).unwrap().0;
                want(surface, at)
            })
            .collect();
        assert_eq!(found.len(), 1, "one wall of that kind");
        found[0].clone()
    };
    let cylinder = |radius: f64| {
        wall(&move |s, _| match s {
            SurfaceGeometry::Cylinder(c) => (c.cylinder().radius() - radius).abs() <= 1e-9,
            _ => false,
        })
    };
    let plane = |y: f64| {
        wall(&move |s, at| matches!(s, SurfaceGeometry::Plane(_)) && (at.y - y).abs() <= 1e-9)
    };
    let edges = explore_unique(model, side, ShapeType::Edge).unwrap();
    assert_eq!(edges.len(), 4);
    for edge in &edges {
        let ends: Vec<Point> = model
            .ordered_children_of(edge)
            .unwrap()
            .iter()
            .map(|v| placed_point(model, v))
            .collect();
        let both = |f: &dyn Fn(Point) -> bool| ends.iter().all(|p| f(*p));
        let expected = if both(&|p| p.z.abs() <= 1e-9) {
            cylinder(14.0)
        } else if both(&|p| (p.z - 10.0).abs() <= 1e-9) {
            cylinder(4.0)
        } else if both(&|p| p.y.abs() <= 1e-9) {
            plane(0.0)
        } else {
            assert!(both(&|p| (p.y - 30.0).abs() <= 1e-9), "{ends:?}");
            plane(30.0)
        };
        // The edge also generates its turned copy at the far end.
        let generated: Vec<&Shape> = turned
            .history
            .generated(edge)
            .iter()
            .filter(|g| model.kind_of(g).unwrap() == ShapeType::Face)
            .collect();
        assert_eq!(generated.len(), 1, "one wall from the edge at {ends:?}");
        assert_eq!(
            surface_id(model, generated[0]),
            surface_id(model, &expected),
            "the edge at {ends:?} generates its own wall"
        );
        assert!(faces.iter().any(|f| f.is_same(generated[0])));
    }
}

/// The same face extruded along its normal: the prism's rails rise from
/// each placed vertex too, and the block 5 deep comes out at 30 x 10 x 5.
#[test]
fn a_prisms_side_face_extrudes() {
    for at in [40.0, 0.0] {
        let mut model = Model::new();
        let side = block_side(&mut model, at);
        let out = if at > 0.0 { 5.0 } else { -5.0 };
        let block = make_prism(&mut model, &side, Vector::new(out, 0.0, 0.0), T).unwrap();
        let d = check(&model, &block.shape, T).unwrap();
        assert!(d.is_valid(), "{:?}", d.problems);
        let v = volume_properties(&model, &block.shape, Deflection::default(), T)
            .unwrap()
            .mass;
        assert!((v - 1500.0).abs() <= 1500.0 * 1e-9, "{v}");
    }
}
