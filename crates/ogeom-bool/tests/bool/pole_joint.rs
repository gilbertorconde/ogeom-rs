//! A face whose boundary runs into a pole at two places of its chart.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_core::{Tolerance, Tolerances};
use ogeom_geom::{Curve2d as _, PlanarCurve, PlaneSurface, Surface as _, SurfaceGeometry};
use ogeom_math::{Axis, Direction, Frame, KnotVector, Plane, Point, Point2};
use ogeom_topo::{EdgeRepr, Model, Shape, ShapeType};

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

#[test]
fn a_pole_s_piece_keeps_its_ends_apart_where_the_neighbouring_pcurves_stop_short() {
    // As above, but the two generators' pcurves on the cone face stop 1e-4
    // short of the pole's line in the chart, 1e-4 in space: within the
    // apex's radius of 0.1, as a file's pcurves stop short of a loose
    // vertex, yet far past the chart's snap. Each end of the pole's piece
    // still has its generator's end beside it, and the two stay apart.
    let mut model = Model::new();
    let wedge = cone_wedge(&mut model, 0.05);
    let apex_at = Point::new(0.0, 0.0, 1.0);
    let apex = vertex_at(&model, &wedge, apex_at);
    model.widen(&apex, Tolerance::new(0.1).unwrap()).unwrap();
    let cone = ogeom_topo::explore_unique(&model, &wedge, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| {
            model
                .node(f)
                .and_then(|n| n.data().as_face())
                .and_then(|d| model.geometry().surface(d.surface))
                .is_some_and(|s| matches!(s, SurfaceGeometry::Cone(_)))
        })
        .expect("the cone face");
    let cone_id = model.node(&cone).unwrap().data().as_face().unwrap().surface;
    let surface = model.geometry().surface(cone_id).unwrap().clone();
    let at_apex = |c: Point2| surface.point_at(c.x, c.y, T).unwrap().distance(apex_at) <= 1e-9;
    let mut shortened = 0;
    for edge in ogeom_topo::explore_unique(&model, &cone, ShapeType::Edge).unwrap() {
        let data = model.node(&edge).unwrap().data().as_edge().unwrap();
        let Some(EdgeRepr::PCurve { curve, range, .. }) =
            data.pcurve_for(cone_id, edge.location()).cloned()
        else {
            continue;
        };
        let old = model.geometry().pcurve(curve).unwrap().clone();
        let (p, q) = (
            old.point_at(range.0, T).unwrap(),
            old.point_at(range.1, T).unwrap(),
        );
        // A generator: one end at the apex, the other on the foot.
        if at_apex(p) == at_apex(q) {
            continue;
        }
        let short = |from: Point2, to: Point2| {
            let d = from.distance(to);
            Point2::new(
                to.x + (from.x - to.x) * 1e-4 / d,
                to.y + (from.y - to.y) * 1e-4 / d,
            )
        };
        let (p, q) = if at_apex(q) {
            (p, short(p, q))
        } else {
            (short(q, p), q)
        };
        let knots = KnotVector::clamped_uniform(1, 2)
            .unwrap()
            .reparameterized(range.0, range.1)
            .unwrap();
        let line = ogeom_geom::BSpline2d::new(knots, vec![p, q], T).unwrap();
        *model.geometry_mut().pcurve_mut(curve).unwrap() = PlanarCurve::BSpline(line);
        shortened += 1;
    }
    assert_eq!(shortened, 2, "the two generators");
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
    let found = ogeom_algo::check(&model, &joined.shape, T).unwrap();
    assert!(found.is_valid(), "{:?}", found.problems);
    // As the test above: the pcurves move by 1e-4 in the chart only.
    let overlap = 0.05 * (0.064 + 0.052 / 3.0) - 0.025 * 0.05_f64.tan();
    let want = 2.8 + 0.05 / 6.0 - overlap;
    let got =
        ogeom_algo::volume_properties(&model, &joined.shape, ogeom_mesh::Deflection::default(), T)
            .unwrap()
            .mass;
    assert!((got - want).abs() <= 1e-9 * want, "{got} for {want}");
}

/// The vertex of `shape` nearest `at`, and its radius.
fn nearest_vertex(model: &Model, shape: &Shape, at: Point) -> (Point, f64) {
    ogeom_topo::explore_unique(model, shape, ShapeType::Vertex)
        .unwrap()
        .iter()
        .filter_map(|v| model.node(v).and_then(|n| n.data().as_vertex()))
        .map(|d| (d.point, d.tolerance.get()))
        .min_by(|x, y| x.0.distance(at).total_cmp(&y.0.distance(at)))
        .expect("a vertex")
}

/// The volume of `shape`, checked against the volume of each of its solids
/// measured alone, summed: the two meet only within a loose vertex.
fn solids_volume(model: &Model, shape: &Shape) -> f64 {
    let measure = |s: &Shape| {
        ogeom_algo::volume_properties(model, s, ogeom_mesh::Deflection::default(), T)
            .unwrap()
            .mass
    };
    let each: f64 = ogeom_topo::explore_unique(model, shape, ShapeType::Solid)
        .unwrap()
        .iter()
        .map(measure)
        .sum();
    let whole = measure(shape);
    assert!((whole - each).abs() <= 1e-12 * each, "{whole} for {each}");
    whole
}

/// A block over the wedge's tip, its foot 0.07 below the apex and its side
/// 0.09 off the axis, `y` its near side, fused or cut from the wedge whose
/// apex, of radius 0.1, stands `off` along x from the cone's own: each
/// result's volume, after checking that it is valid and
/// that the apex stands where the wedge's did, on the cone's axis within
/// its radius.
fn tip_block(y: f64, off: f64) -> [f64; 2] {
    [true, false].map(|fuse| {
        let mut model = Model::new();
        let wedge = cone_wedge(&mut model, 0.05);
        let apex = vertex_at(&model, &wedge, Point::new(0.0, 0.0, 1.0));
        model.widen(&apex, Tolerance::new(0.1).unwrap()).unwrap();
        let apex_at = Point::new(off, 0.0, 1.0);
        if let Some(node) = model.node_mut(&apex)
            && let ogeom_topo::NodeData::Vertex(data) = node.data_mut()
        {
            data.point = apex_at;
        }
        let block = ogeom_algo::make_box(
            &mut model,
            Frame::new(Point::new(-1.0, y, 0.93), Direction::Z, Direction::X, T).unwrap(),
            (1.09, 2.0, 1.0),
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
        assert!(found.is_valid(), "{y} {off}: {:?}", found.problems);
        let (at, radius) = nearest_vertex(&model, &done.shape, apex_at);
        assert_eq!(at, apex_at, "{y} {off}: the apex moved");
        assert!(at.x.hypot(at.y) <= radius, "{y} {off}: {at:?} off the axis");
        solids_volume(&model, &done.shape)
    })
}

#[test]
fn a_loose_apex_stays_on_its_pole_when_a_section_end_welded_to_it_stands_beyond_it() {
    // The sections along the block's foot and side cross the generators
    // just beyond the apex's radius of 0.1, near enough that their ends
    // join the apex's junction. Merged at the centroid of its members, the
    // apex would stand off the pole, off the cone, where the chart reads it
    // at no finite parameter, and the cone face would not mesh. The second
    // block, its near side 5e-4 off the wedge's first wall, adds a section
    // there. Kept on the pole, each fuse and cut is valid, and with the
    // block across the whole wedge the fuse is what the cut leaves and the
    // block, 2.18, to rounding.
    for (y, across) in [(-1.0, true), (5e-4, false)] {
        let [fused, cut] = tip_block(y, 0.0);
        assert!(cut > 0.0 && cut <= 0.05 / 6.0 + 1e-12, "{y}: {cut}");
        if across {
            assert!((fused - cut - 2.18).abs() <= 1e-12, "{fused} less {cut}");
        }
    }
}

#[test]
fn a_loose_apex_off_the_cone_s_own_stays_where_it_stands() {
    // As above, the apex vertex standing 1e-4 off the cone's own apex,
    // well within its radius: the faces' poles stand on the cone's apex,
    // the vertex beside it, and the vertex is still read as their pole.
    // The fuse is two solids, the wedge and the block, and at these
    // offsets the closed forms cannot take the wedge's cone face: the
    // shape's volume is still the sum of the two.
    for off in [6e-5, 8e-5, 1e-4, 1.2e-4] {
        let [fused, cut] = tip_block(-1.0, off);
        assert!(cut > 0.0 && cut <= 0.05 / 6.0 + 1e-12, "{off}: {cut}");
        assert!(
            (fused - cut - 2.18).abs() <= 1e-12,
            "{off}: {fused} less {cut}"
        );
    }
}

#[test]
fn the_block_beside_a_loose_apex_meshes_to_its_own_volume() {
    // The fuse of the tip block with the wedge whose apex stands 1e-4 off
    // the cone's: two solids meeting within the apex vertex, of radius
    // 0.116 after the fuse. The block's foot and its side at x = 0.09 run
    // through that vertex, 0.07 above the foot's plane and 0.09 beside the
    // side's. Drawn through it, each face leaves its plane only beside the
    // vertex: the block's mesh encloses its volume of 2.18 but for what the
    // vertex's ball holds.
    let mut model = Model::new();
    let wedge = cone_wedge(&mut model, 0.05);
    let apex = vertex_at(&model, &wedge, Point::new(0.0, 0.0, 1.0));
    model.widen(&apex, Tolerance::new(0.1).unwrap()).unwrap();
    let apex_at = Point::new(1e-4, 0.0, 1.0);
    if let Some(node) = model.node_mut(&apex)
        && let ogeom_topo::NodeData::Vertex(data) = node.data_mut()
    {
        data.point = apex_at;
    }
    let block = ogeom_algo::make_box(
        &mut model,
        Frame::new(Point::new(-1.0, -1.0, 0.93), Direction::Z, Direction::X, T).unwrap(),
        (1.09, 2.0, 1.0),
        T,
    )
    .unwrap()
    .shape;
    let done = ogeom_bool::fuse(&mut model, &wedge, &block, T).unwrap();
    let (_, radius) = nearest_vertex(&model, &done.shape, apex_at);
    let solids = ogeom_topo::explore_unique(&model, &done.shape, ShapeType::Solid).unwrap();
    assert_eq!(solids.len(), 2, "the wedge and the block");
    // The block is the solid holding the box's far corner, which the fuse
    // leaves as it was.
    let corner = Point::new(-1.0, -1.0, 1.93);
    let block = solids
        .iter()
        .find(|solid| {
            ogeom_topo::explore_unique(&model, solid, ShapeType::Vertex)
                .unwrap()
                .iter()
                .any(|v| {
                    let data = model.node(v).unwrap().data().as_vertex().unwrap();
                    let at = v.transform(model.datums()).unwrap().apply(data.point);
                    at.distance(corner) <= 1e-9
                })
        })
        .expect("the block");
    for solid in &solids {
        let mesh =
            ogeom_mesh::triangulate(&model, solid, ogeom_mesh::Deflection::default(), T).unwrap();
        assert!(mesh.is_closed(), "a solid's mesh is open");
    }
    let mesh =
        ogeom_mesh::triangulate(&model, block, ogeom_mesh::Deflection::default(), T).unwrap();
    let o = mesh.positions[0];
    let volume: f64 = mesh
        .triangles
        .iter()
        .map(|t| {
            let [a, b, c] = t.map(|i| mesh.positions[i as usize]);
            (a - o).dot((b - o).cross(c - o)) / 6.0
        })
        .sum();
    // Within the cube of the vertex's radius (1.6e-3); drawn tilted
    // across the whole foot, it was 0.062 short.
    assert!(
        (volume - 2.18).abs() <= radius.powi(3),
        "{volume} for 2.18 (radius {radius})"
    );
}
