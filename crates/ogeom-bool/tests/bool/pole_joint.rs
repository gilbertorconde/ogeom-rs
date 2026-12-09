//! A face whose boundary runs into a pole at two places of its chart.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_core::{Tolerance, Tolerances};
use ogeom_geom::{PlaneSurface, SurfaceGeometry};
use ogeom_math::{Axis, Direction, Frame, Plane, Point};
use ogeom_topo::{Model, Shape, ShapeType};

const T: Tolerances = Tolerances::millimetres();

/// A wedge of a cone, its apex on the axis: the triangle (0,0,0), (1,0,0),
/// (0,0,1) in the XZ plane turned `angle` about Z. Its cone face runs into
/// its apex along two generators, which end there at chart points `angle`
/// apart on the pole's line.
fn cone_wedge(model: &mut Model, angle: f64) -> Shape {
    let wire = ogeom_algo::make_polygon(
        model,
        &[
            Point::ORIGIN,
            Point::new(1.0, 0.0, 0.0),
            Point::new(0.0, 0.0, 1.0),
        ],
        true,
        T,
    )
    .unwrap()
    .shape;
    let plane = Plane::new(Frame::new(Point::ORIGIN, Direction::Y, Direction::X, T).unwrap());
    let surface =
        SurfaceGeometry::Plane(PlaneSurface::over(plane, (-5.0, 5.0), (-5.0, 5.0)).unwrap());
    let triangle = ogeom_algo::make_face(model, surface, &[wire], T)
        .unwrap()
        .shape;
    let axis = Axis {
        location: Point::ORIGIN,
        direction: Direction::Z,
    };
    ogeom_algo::make_revolution(model, &triangle, axis, angle, T)
        .unwrap()
        .shape
}

/// The vertex of `solid` at `at`.
fn vertex_at(model: &Model, solid: &Shape, at: Point) -> Shape {
    ogeom_topo::explore_unique(model, solid, ShapeType::Vertex)
        .unwrap()
        .into_iter()
        .find(|v| {
            model
                .node(v)
                .and_then(|n| n.data().as_vertex())
                // The vertex built at `at`, to the rounding of its
                // construction.
                .is_some_and(|d| d.point.distance(at) <= 1e-9)
        })
        .expect("the apex is a vertex")
}

#[test]
fn a_pole_s_piece_between_two_ends_its_weld_reaches_keeps_them_apart() {
    // The apex vertex is loose, so the cone face's
    // chart welds ends within its radius: the two generators' ends at the
    // apex stand a twentieth of a radian apart on the pole's line, well
    // within it, and the pole's piece joins them. Welded together, the
    // second generator would meet the first past the pole and the pole's
    // piece hang from one end: the face's boundary would not close, and
    // every boolean touching the solid would be refused.
    let mut model = Model::new();
    let wedge = cone_wedge(&mut model, 0.05);
    let apex = vertex_at(&model, &wedge, Point::new(0.0, 0.0, 1.0));
    model.widen(&apex, Tolerance::new(0.1).unwrap()).unwrap();
    // A block through the wedge's foot, well clear of the apex.
    let block = ogeom_algo::make_box(
        &mut model,
        Frame::new(Point::new(0.5, -1.0, -0.5), Direction::Z, Direction::X, T).unwrap(),
        (2.0, 2.0, 0.7),
        T,
    )
    .unwrap()
    .shape;
    let joined = ogeom_bool::fuse(&mut model, &wedge, &block, T).unwrap();
    let solids = ogeom_topo::explore_unique(&model, &joined.shape, ShapeType::Solid).unwrap();
    assert_eq!(solids.len(), 1, "one solid");
    // The cone face is kept above the block, the apex with it.
    let faces = ogeom_topo::explore_unique(&model, &joined.shape, ShapeType::Face).unwrap();
    let on_cone = faces
        .iter()
        .filter(|f| {
            model
                .node(f)
                .and_then(|n| n.data().as_face())
                .and_then(|d| model.geometry().surface(d.surface))
                .is_some_and(|s| matches!(s, SurfaceGeometry::Cone(_)))
        })
        .count();
    assert!(on_cone >= 1, "the cone face survives the fuse");
    let found = ogeom_algo::check(&model, &joined.shape, T).unwrap();
    assert!(found.is_valid(), "{:?}", found.problems);
    // The block, 2.8, and the wedge, 0.05 / 6, less where they overlap:
    // over each turn θ of the wedge, the cone from radius 0.5 / cos θ out,
    // under the block's top at 0.2 up to radius 0.8 and under the cone
    // beyond, 0.064 − 0.025 / cos² θ + 0.052 / 3.
    let overlap = 0.05 * (0.064 + 0.052 / 3.0) - 0.025 * 0.05_f64.tan();
    let want = 2.8 + 0.05 / 6.0 - overlap;
    let got =
        ogeom_algo::volume_properties(&model, &joined.shape, ogeom_mesh::Deflection::default(), T)
            .unwrap()
            .mass;
    // Integrated over the exact surfaces: rounding only (1e-15 measured).
    assert!((got - want).abs() <= 1e-12 * want, "{got} for {want}");
}

#[test]
fn a_section_ending_beside_the_pole_does_not_join_the_pole_s_two_ends() {
    // A block over the wedge's tip, its side 0.05 off the axis: the
    // section along its foot ends within the apex's radius of 0.1, and
    // within reach of both generators' ends at the apex. Joined through it,
    // they would leave the pole's piece hanging from one end, as joined
    // directly, and the fuse and the cut be refused.
    let mut volumes = Vec::new();
    for fuse in [true, false] {
        let mut model = Model::new();
        let wedge = cone_wedge(&mut model, 0.05);
        let apex = vertex_at(&model, &wedge, Point::new(0.0, 0.0, 1.0));
        model.widen(&apex, Tolerance::new(0.1).unwrap()).unwrap();
        let block = ogeom_algo::make_box(
            &mut model,
            Frame::new(Point::new(-1.0, -1.0, 0.93), Direction::Z, Direction::X, T).unwrap(),
            (1.05, 2.0, 1.0),
            T,
        )
        .unwrap()
        .shape;
        let done = if fuse {
            ogeom_bool::fuse(&mut model, &wedge, &block, T)
        } else {
            ogeom_bool::cut(&mut model, &wedge, &block, T)
        }
        .unwrap();
        let found = ogeom_algo::check(&model, &done.shape, T).unwrap();
        assert!(found.is_valid(), "{:?}", found.problems);
        volumes.push(
            ogeom_algo::volume_properties(
                &model,
                &done.shape,
                ogeom_mesh::Deflection::default(),
                T,
            )
            .unwrap()
            .mass,
        );
    }
    // The tip the block takes lies within the apex's radius: the two
    // meet within that one vertex, and how much of the tip each keeps is
    // the vertex's to say. Whatever it says, the fuse is what the cut
    // leaves and the block, 2.1, to rounding.
    let (fused, cut) = (volumes[0], volumes[1]);
    assert!(cut > 0.0 && cut <= 0.05 / 6.0, "{cut}");
    assert!((fused - cut - 2.1).abs() <= 1e-12, "{fused} less {cut}");
}
