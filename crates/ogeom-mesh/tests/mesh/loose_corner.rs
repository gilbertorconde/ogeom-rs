//! A box whose corner vertex stands off the planes it bounds, within its
//! widened tolerance. Each face's mesh is drawn through that vertex, so the
//! faces still meet there; only triangles beside the vertex may leave
//! their planes.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use std::f64::consts::TAU;

use ogeom_core::{Tolerance, Tolerances};
use ogeom_math::{Direction, Frame, Point, Vector};
use ogeom_mesh::Deflection;
use ogeom_topo::{Model, NodeData, Shape, ShapeType, Triangulation};

const T: Tolerances = Tolerances::millimetres();

/// The unit box at the origin, its corner (1, 1, 1) moved by `by` and
/// widened to `radius`.
fn loose_box(by: Vector, radius: f64) -> (Model, Shape) {
    let mut model = Model::new();
    let block = ogeom_algo::make_box(
        &mut model,
        Frame::new(Point::ORIGIN, Direction::Z, Direction::X, T).unwrap(),
        (1.0, 1.0, 1.0),
        T,
    )
    .unwrap()
    .shape;
    loosen(
        &mut model,
        &block,
        &[(Point::new(1.0, 1.0, 1.0), by)],
        radius,
    );
    (model, block)
}

/// Each of `corners` of `shape` moved by its offset and widened to
/// `radius`.
fn loosen(model: &mut Model, shape: &Shape, corners: &[(Point, Vector)], radius: f64) {
    for &(corner, by) in corners {
        let vertex = ogeom_topo::explore_unique(model, shape, ShapeType::Vertex)
            .unwrap()
            .into_iter()
            .find(|v| {
                model
                    .node(v)
                    .and_then(|n| n.data().as_vertex())
                    .is_some_and(|d| {
                        let place = v.transform(model.datums()).unwrap();
                        place.apply(d.point).distance(corner) <= 1e-12
                    })
            })
            .unwrap();
        // The vertex keeps its placement: a slab's far end is placed by
        // the sweep, so the offset moves it in its own frame.
        let place = vertex.transform(model.datums()).unwrap();
        model
            .widen(&vertex, Tolerance::new(radius).unwrap())
            .unwrap();
        if let Some(node) = model.node_mut(&vertex)
            && let NodeData::Vertex(data) = node.data_mut()
        {
            data.point = place.inverse().unwrap().apply(corner + by);
        }
    }
}

/// The sides of the faces' meshes, drawn one face at a time, that are not
/// used by exactly two triangles across them all: none where the faces
/// meet side for side.
fn unmet_sides(faces: &[ogeom_mesh::FaceMesh]) -> usize {
    let key = |p: &Point| (p.x.to_bits(), p.y.to_bits(), p.z.to_bits());
    let mut uses: ogeom_core::FastMap<_, usize> = ogeom_core::FastMap::default();
    for (_, face) in faces {
        let face = face.as_ref().unwrap();
        for t in &face.triangles {
            for k in 0..3 {
                let (a, b) = (
                    key(&face.positions[t[k] as usize]),
                    key(&face.positions[t[(k + 1) % 3] as usize]),
                );
                *uses.entry((a.min(b), a.max(b))).or_insert(0) += 1;
            }
        }
    }
    uses.values().filter(|&&n| n != 2).count()
}

/// The volume a closed mesh encloses.
fn enclosed(mesh: &Triangulation) -> f64 {
    let o = mesh.positions[0];
    mesh.triangles
        .iter()
        .map(|t| {
            let [a, b, c] = t.map(|i| mesh.positions[i as usize]);
            (a - o).dot((b - o).cross(c - o)) / 6.0
        })
        .sum()
}

#[test]
fn a_box_meshed_through_a_loose_corner_stays_on_its_planes_beside_it() {
    // The edges' curves still end at the old corner, and the vertex stands
    // up to 0.085 off it, under the default chord of 0.1. Each edge takes a
    // point on its curve as far in from the corner as the vertex stands off
    // it, so only the steps from those points to the vertex leave the
    // planes: every other point of the mesh lies on the box, and the mesh
    // encloses the box's volume of 1 but for the corner the vertex cuts or
    // adds, within the cube of its offset.
    let corner = Point::new(1.0, 1.0, 1.0);
    for by in [
        Vector::new(0.0, 0.0, 0.07),
        Vector::new(0.05, -0.03, 0.04),
        Vector::new(-0.06, 0.0, -0.06),
    ] {
        let (model, block) = loose_box(by, 0.1);
        let (mesh, _, faces) = ogeom_mesh::triangulate_with_face_meshes(
            &model,
            &block,
            Deflection::default(),
            None,
            T,
        )
        .unwrap();
        assert!(mesh.is_closed(), "{by:?}: the welded mesh is open");
        let off = by.magnitude();
        let volume = enclosed(&mesh);
        assert!(
            (volume - 1.0).abs() <= off.powi(3),
            "{by:?}: {volume} for 1"
        );
        // Every triangle not at the vertex lies in one of the box's planes.
        let loose = corner + by;
        for (_, face) in &faces {
            let face = face.as_ref().unwrap();
            for t in &face.triangles {
                let [a, b, c] = t.map(|i| face.positions[i as usize]);
                if [a, b, c].iter().any(|p| p.distance(loose) <= 1e-12) {
                    continue;
                }
                let in_plane = (0..3).any(|k| {
                    let coord = |p: Point| [p.x, p.y, p.z][k];
                    [0.0, 1.0]
                        .iter()
                        .any(|&w| [a, b, c].iter().all(|&p| (coord(p) - w).abs() <= 1e-12))
                });
                assert!(in_plane, "{by:?}: {a:?} {b:?} {c:?} off the box");
            }
        }
    }
}

#[test]
fn faces_meshed_one_by_one_meet_beside_loose_vertices_along_straight_sides() {
    // A slab over a 4 by 1 rectangle whose long sides run through vertices
    // at every unit, and the top's vertices along them stand off it, each by
    // a different amount. A vertex part way along a straight side has no
    // corner to cut off, so the top's triangles fan from it across the face
    // to the vertices opposite, and a triangle may have two of them as
    // corners. Each side split there is split alike for the triangles on
    // both sides of it. A side face's outline starts at such a vertex along
    // one edge stepped short of it and ends along another reaching it
    // unstepped, and is closed there once. The faces drawn one at a time
    // meet side for side. Straight up, the vertices stand on their upright
    // edges' lines, off those edges' ends but not their curves; leaning
    // outward, off both.
    for lean in [0.0, 0.03] {
        let (model, slab) = loose_slab(lean);
        let (mesh, _, faces) =
            ogeom_mesh::triangulate_with_face_meshes(&model, &slab, Deflection::default(), None, T)
                .unwrap();
        assert!(mesh.is_closed(), "{lean}: the welded mesh is open");
        assert_eq!(unmet_sides(&faces), 0, "{lean}: sides not met by one other");
        // Each loose vertex adds at most the cone over its offset to the
        // slab's volume of 4.
        let volume = enclosed(&mesh);
        assert!((volume - 4.0).abs() <= 0.02, "{lean}: {volume} for 4");
    }
}

/// A slab over a 4 by 1 rectangle, its long sides through vertices at every
/// unit, those at x = 1, 2, 3 raised by 0.03 to 0.08, each by its own
/// amount, and leaned out of the long sides by `lean`. The far end shares
/// its vertices' nodes with the near end, placed by the sweep, so both
/// ends' vertices move alike.
fn loose_slab(lean: f64) -> (Model, Shape) {
    use ogeom_geom::{PlaneSurface, SurfaceGeometry};
    use ogeom_math::Plane;
    let mut model = Model::new();
    let mut outline: Vec<Point> = (0..=4)
        .map(|x| Point::new(f64::from(x), 0.0, 0.0))
        .collect();
    outline.extend((0..=4).rev().map(|x| Point::new(f64::from(x), 1.0, 0.0)));
    let wire = ogeom_algo::make_polygon(&mut model, &outline, true, T)
        .unwrap()
        .shape;
    let edges =
        ogeom_topo::explore(&model, &wire, ogeom_topo::Filter::OfType(ShapeType::Edge)).unwrap();
    let face = ogeom_algo::make_face_with_pcurves(
        &mut model,
        SurfaceGeometry::Plane(PlaneSurface::new(Plane::new(Frame::WORLD))),
        &[edges],
        T,
    )
    .unwrap()
    .shape;
    let slab = ogeom_algo::make_prism(&mut model, &face, Vector::new(0.0, 0.0, 1.0), T)
        .unwrap()
        .shape;
    let mut corners = Vec::new();
    for x in 1..=3 {
        for (y, rise) in [(0.0, 0.02), (1.0, 0.05)] {
            let by = Vector::new(0.0, lean * (2.0 * y - 1.0), rise + 0.01 * f64::from(x));
            corners.push((Point::new(f64::from(x), y, 1.0), by));
        }
    }
    loosen(&mut model, &slab, &corners, 0.1);
    (model, slab)
}

#[test]
fn a_large_drum_meets_its_cap_beside_a_rim_vertex_loose_under_the_chord() {
    // A drum of radius 500 drawn to a chord of 0.02, its top rim's vertex
    // 0.0025 out from the circle. The vertex stands off by more than a
    // tenth of the chord, so the rim takes a point 0.0025 along the circle
    // from it. That is a millionth of the side's chart (a full turn) but
    // more than a millionth of the cap's (a disc 1000 across): each face
    // keeps the point, and the faces drawn one at a time meet.
    let mut model = Model::new();
    let drum = ogeom_algo::make_cylinder(&mut model, Frame::WORLD, 500.0, 10.0, T)
        .unwrap()
        .shape;
    loosen(
        &mut model,
        &drum,
        &[(Point::new(500.0, 0.0, 10.0), Vector::new(0.0025, 0.0, 0.0))],
        0.003,
    );
    let chord = Deflection::with_chord(0.02).unwrap();
    let (mesh, _, faces) =
        ogeom_mesh::triangulate_with_face_meshes(&model, &drum, chord, None, T).unwrap();
    assert!(mesh.is_closed(), "the welded mesh is open");
    assert_eq!(unmet_sides(&faces), 0, "sides not met by one other");
}

#[test]
fn a_seamless_band_keeps_a_rim_vertex_loose_along_the_rim() {
    // A drum's side with no seam: two full rims, each one edge closing on
    // one vertex, and a window cut through the wall so the two rims are
    // joined across it. The top rim's vertex is moved 0.02 along the rim,
    // so the rim's start steps in from it and its end, which the vertex
    // now stands beside, does not. The vertex still bounds the face: the
    // rim's two ends are a turn apart in the chart, not one point drawn
    // twice.
    use ogeom_geom::{CircleCurve, CylinderSurface, LineCurve, SurfaceGeometry};
    use ogeom_math::{Circle, Cylinder};
    let (r, h) = (10.0, 10.0);
    let mut model = Model::new();
    let level =
        |z: f64| Frame::new(Point::new(0.0, 0.0, z), Direction::Z, Direction::X, T).unwrap();
    let rim = |model: &mut Model, z: f64| {
        let circle = CircleCurve::new(Circle::new(level(z), r, T).unwrap());
        ogeom_algo::make_edge(model, circle.into(), (0.0, std::f64::consts::TAU), T)
            .unwrap()
            .shape
    };
    let (bottom, top) = (rim(&mut model, 0.0), rim(&mut model, h));
    let at = |a: f64, z: f64| Point::new(r * a.cos(), r * a.sin(), z);
    let (a0, a1, z0, z1) = (2.5, 3.5, 3.0, 7.0);
    let corners: Vec<Shape> = [at(a0, z0), at(a1, z0), at(a1, z1), at(a0, z1)]
        .into_iter()
        .map(|p| model.add_vertex(ogeom_topo::VertexData::new_in(p, T)))
        .collect();
    let arc = |model: &mut Model, z: f64, from: &Shape, to: &Shape| {
        let circle = CircleCurve::new(Circle::new(level(z), r, T).unwrap());
        ogeom_algo::make_edge_between(model, circle.into(), (a0, a1), from, to, T)
            .unwrap()
            .shape
    };
    let ruling = |model: &mut Model, a: f64, from: &Shape, to: &Shape| {
        let line = LineCurve::segment(at(a, z0), at(a, z1), T).unwrap();
        ogeom_algo::make_edge_between(model, line.into(), (0.0, z1 - z0), from, to, T)
            .unwrap()
            .shape
    };
    // The window runs against the rims, clockwise in the chart.
    let window = vec![
        ruling(&mut model, a0, &corners[0], &corners[3]),
        arc(&mut model, z1, &corners[3], &corners[2]),
        ruling(&mut model, a1, &corners[1], &corners[2]).reversed(),
        arc(&mut model, z0, &corners[0], &corners[1]).reversed(),
    ];
    let side = SurfaceGeometry::from(
        CylinderSurface::new(Cylinder::new(level(0.0), r, T).unwrap(), (0.0, h)).unwrap(),
    );
    let face = ogeom_algo::make_face_with_pcurves(
        &mut model,
        side,
        &[vec![bottom], vec![top.reversed()], window],
        T,
    )
    .unwrap()
    .shape;
    let loose = Point::new(r, 0.02, h);
    loosen(
        &mut model,
        &face,
        &[(Point::new(r, 0.0, h), loose - Point::new(r, 0.0, h))],
        0.03,
    );
    let mesh = ogeom_mesh::triangulate_face(&model, &face, Deflection::default(), T).unwrap();
    let area: f64 = mesh
        .triangles
        .iter()
        .map(|t| {
            let [a, b, c] = t.map(|i| mesh.positions[i as usize]);
            (b - a).cross(c - a).magnitude() / 2.0
        })
        .sum();
    assert!(
        (area - (std::f64::consts::TAU * r * h - r * (a1 - a0) * (z1 - z0))).abs() < 1.0,
        "area {area}"
    );
    assert!(
        mesh.positions.iter().any(|p| p.distance(loose) <= 1e-12),
        "the loose vertex is not on the band's outline"
    );
}

#[test]
fn a_drum_whose_rim_is_cut_in_short_arcs_meets_its_cap_beside_a_loose_vertex() {
    // A drum of radius 500 drawn to a chord of 0.02: one side face round
    // the full turn, its top rim cut into sixteen arcs shared with the
    // cap, and the rim's vertex at 45 degrees 0.0025 out from the circle.
    // The step beside the vertex is a millionth of the side's chart, the
    // vertex and the step are two points of the edge all the same, and
    // the side and the cap, drawn one at a time, keep them both.
    use ogeom_geom::{CircleCurve, CylinderSurface, PlaneSurface, SurfaceGeometry};
    use ogeom_math::{Circle, Cylinder, Plane};
    let (r, h) = (500.0, 10.0);
    let mut model = Model::new();
    let level =
        |z: f64| Frame::new(Point::new(0.0, 0.0, z), Direction::Z, Direction::X, T).unwrap();
    let circle = |z: f64| CircleCurve::new(Circle::new(level(z), r, T).unwrap());
    let bottom = ogeom_algo::make_edge(&mut model, circle(0.0).into(), (0.0, TAU), T)
        .unwrap()
        .shape;
    let step = TAU / 16.0;
    let vertices: Vec<Shape> = (0..16_u32)
        .map(|k| {
            let a = step * f64::from(k);
            model.add_vertex(ogeom_topo::VertexData::new_in(
                Point::new(r * a.cos(), r * a.sin(), h),
                T,
            ))
        })
        .collect();
    let arcs: Vec<Shape> = (0..16_usize)
        .zip((0..16_u32).map(|k| step * f64::from(k)))
        .map(|(k, a)| {
            ogeom_algo::make_edge_between(
                &mut model,
                circle(h).into(),
                (a, a + step),
                &vertices[k],
                &vertices[(k + 1) % 16],
                T,
            )
            .unwrap()
            .shape
        })
        .collect();
    let side = SurfaceGeometry::from(
        CylinderSurface::new(Cylinder::new(level(0.0), r, T).unwrap(), (0.0, h)).unwrap(),
    );
    let against: Vec<Shape> = arcs.iter().rev().map(Shape::reversed).collect();
    let side =
        ogeom_algo::make_face_with_pcurves(&mut model, side, &[vec![bottom.clone()], against], T)
            .unwrap()
            .shape;
    // Each cap faces out of the drum and runs its rim the other way from
    // the side.
    let disc = |model: &mut Model, frame: Frame, edges: Vec<Shape>| {
        let plane = SurfaceGeometry::Plane(PlaneSurface::new(Plane::new(frame)));
        ogeom_algo::make_face_with_pcurves(model, plane, &[edges], T)
            .unwrap()
            .shape
    };
    let down = Frame::new(Point::ORIGIN, -Direction::Z, Direction::X, T).unwrap();
    let floor = disc(&mut model, down, vec![bottom.reversed()]);
    let cap = disc(&mut model, level(h), arcs);
    let drum = ogeom_algo::make_shell(&mut model, &[side, floor, cap])
        .unwrap()
        .shape;
    let half = std::f64::consts::FRAC_1_SQRT_2;
    loosen(
        &mut model,
        &drum,
        &[(
            Point::new(r * half, r * half, h),
            Vector::new(0.0025 * half, 0.0025 * half, 0.0),
        )],
        0.003,
    );
    let chord = Deflection::with_chord(0.02).unwrap();
    let (mesh, _, faces) =
        ogeom_mesh::triangulate_with_face_meshes(&model, &drum, chord, None, T).unwrap();
    assert_eq!(unmet_sides(&faces), 0, "sides not met by one other");
    assert!(mesh.is_closed(), "the welded mesh is open");
}
