//! Faces split along curves on them or projected onto them, measured
//! against closed-form areas and against quadrature of the surface.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use core::f64::consts::{PI, TAU};

use ogeom_algo::{make_box, make_edge, make_face, make_polygon, surface_properties};
use ogeom_core::Tolerances;
use ogeom_geom::{
    BSplineSurface, CircleCurve, Curve, LineCurve, PlaneSurface, Surface as _, SurfaceGeometry,
};
use ogeom_geom::{Curve2d as _, Curve3d as _};
use ogeom_heal::{Projection, SplitOptions, split_face, split_face_with};
use ogeom_math::{Axis, Circle, ControlGrid, Direction, Frame, KnotVector, Plane, Point, Vector};
use ogeom_mesh::Deflection;
use ogeom_topo::{EdgeRepr, Model, NodeData, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

fn fine() -> Deflection {
    Deflection {
        chord: 1e-4,
        angular: 0.01,
        ..Deflection::default()
    }
}

fn faces(model: &Model, shape: &Shape) -> Vec<Shape> {
    explore_unique(model, shape, ShapeType::Face).unwrap()
}

fn area(model: &Model, face: &Shape) -> f64 {
    surface_properties(model, face, fine(), T).unwrap().mass
}

fn edge_nodes(model: &Model, face: &Shape) -> Vec<ogeom_topo::TShapeId> {
    explore_unique(model, face, ShapeType::Edge)
        .unwrap()
        .iter()
        .map(Shape::node)
        .collect()
}

fn wires(model: &Model, face: &Shape) -> usize {
    explore_unique(model, face, ShapeType::Wire).unwrap().len()
}

/// The square `[0, 10] x [0, 10]` in the plane `z = 0`.
fn square(model: &mut Model) -> Shape {
    let corners = [
        Point::new(0.0, 0.0, 0.0),
        Point::new(10.0, 0.0, 0.0),
        Point::new(10.0, 10.0, 0.0),
        Point::new(0.0, 10.0, 0.0),
    ];
    let wire = make_polygon(model, &corners, true, T).unwrap().shape;
    let plane: SurfaceGeometry = PlaneSurface::new(Plane::new(Frame::WORLD)).into();
    make_face(model, plane, &[wire], T).unwrap().shape
}

fn segment(model: &mut Model, from: Point, to: Point) -> Shape {
    let along = to - from;
    let line = LineCurve::new(Axis {
        location: from,
        direction: Direction::new(along, T).unwrap(),
    });
    make_edge(model, Curve::from(line), (0.0, along.magnitude()), T)
        .unwrap()
        .shape
}

/// A full circle in a plane parallel to `z = 0`, its parameter starting on
/// the `x` side the frame names.
fn circle(model: &mut Model, centre: Point, x: Vector, radius: f64) -> Shape {
    let frame = Frame::new(
        centre,
        Direction::new(Vector::new(0.0, 0.0, 1.0), T).unwrap(),
        Direction::new(x, T).unwrap(),
        T,
    )
    .unwrap();
    let curve = CircleCurve::new(Circle::new(frame, radius, T).unwrap());
    make_edge(model, Curve::from(curve), (0.0, TAU), T)
        .unwrap()
        .shape
}

fn refusal(result: ogeom_core::OgeomResult<ogeom_algo::Built>) -> String {
    match result {
        Ok(_) => panic!("the split should have been refused"),
        Err(e) => e.to_string(),
    }
}

#[test]
fn a_square_split_across_its_middle_gives_two_halves_sharing_one_edge() {
    let mut model = Model::new();
    let face = square(&mut model);
    let line = segment(
        &mut model,
        Point::new(0.0, 5.0, 0.0),
        Point::new(10.0, 5.0, 0.0),
    );
    let built = split_face(
        &mut model,
        &face,
        &face,
        std::slice::from_ref(&line),
        Projection::OnFace,
        T,
    )
    .unwrap();
    let pieces = faces(&model, &built.shape);
    assert_eq!(pieces.len(), 2);
    for piece in &pieces {
        assert!(
            (area(&model, piece) - 50.0).abs() <= 1e-9,
            "{}",
            area(&model, piece)
        );
    }
    let (a, b) = (
        edge_nodes(&model, &pieces[0]),
        edge_nodes(&model, &pieces[1]),
    );
    let shared: Vec<_> = a.iter().filter(|e| b.contains(e)).collect();
    assert_eq!(shared.len(), 1, "one edge between the halves");
    // The history names the halves and the edge cut along the line.
    let mut images: Vec<_> = built
        .history
        .modified(&face)
        .iter()
        .map(Shape::node)
        .collect();
    images.sort();
    let mut found: Vec<_> = pieces.iter().map(Shape::node).collect();
    found.sort();
    assert_eq!(images, found);
    assert_eq!(built.history.generated(&line).len(), 1);
    assert_eq!(built.history.generated(&line)[0].node(), *shared[0]);
}

#[test]
fn a_circle_inside_the_square_cuts_out_a_disk_and_leaves_a_hole() {
    let mut model = Model::new();
    let face = square(&mut model);
    let ring = circle(
        &mut model,
        Point::new(5.0, 5.0, 0.0),
        Vector::new(1.0, 0.0, 0.0),
        2.0,
    );
    let built = split_face(&mut model, &face, &face, &[ring], Projection::OnFace, T).unwrap();
    let pieces = faces(&model, &built.shape);
    assert_eq!(pieces.len(), 2);
    let disk = pieces.iter().find(|f| wires(&model, f) == 1).unwrap();
    let holed = pieces.iter().find(|f| wires(&model, f) == 2).unwrap();
    let band = 1e-5;
    assert!((area(&model, disk) - 4.0 * PI).abs() <= 4.0 * PI * band);
    assert!((area(&model, holed) - (100.0 - 4.0 * PI)).abs() <= 100.0 * band);
    let shared: Vec<_> = edge_nodes(&model, disk)
        .into_iter()
        .filter(|e| edge_nodes(&model, holed).contains(e))
        .collect();
    assert_eq!(shared.len(), 1, "the circle bounds both");
}

#[test]
fn a_closed_curve_starting_outside_is_cut_where_it_leaves_the_face() {
    // A circle about the middle of the left side, starting outside: the
    // half inside cuts a half disk off the square.
    let mut model = Model::new();
    let face = square(&mut model);
    let ring = circle(
        &mut model,
        Point::new(0.0, 5.0, 0.0),
        Vector::new(-1.0, 0.0, 0.0),
        2.0,
    );
    let built = split_face(&mut model, &face, &face, &[ring], Projection::OnFace, T).unwrap();
    let mut areas: Vec<f64> = faces(&model, &built.shape)
        .iter()
        .map(|f| area(&model, f))
        .collect();
    areas.sort_by(f64::total_cmp);
    assert_eq!(areas.len(), 2);
    assert!((areas[0] - 2.0 * PI).abs() <= 2.0 * PI * 1e-5, "{areas:?}");
    assert!(
        (areas[1] - (100.0 - 2.0 * PI)).abs() <= 100.0 * 1e-5,
        "{areas:?}"
    );
}

#[test]
fn two_crossing_lines_quarter_the_square() {
    let mut model = Model::new();
    let face = square(&mut model);
    let across = segment(
        &mut model,
        Point::new(0.0, 5.0, 0.0),
        Point::new(10.0, 5.0, 0.0),
    );
    let up = segment(
        &mut model,
        Point::new(5.0, 0.0, 0.0),
        Point::new(5.0, 10.0, 0.0),
    );
    let built = split_face(
        &mut model,
        &face,
        &face,
        &[across.clone(), up.clone()],
        Projection::OnFace,
        T,
    )
    .unwrap();
    let pieces = faces(&model, &built.shape);
    assert_eq!(pieces.len(), 4);
    for piece in &pieces {
        assert!((area(&model, piece) - 25.0).abs() <= 1e-9);
    }
    assert_eq!(built.history.modified(&face).len(), 4);
    // Each line ends as two edges, halved where the other crosses it, and
    // every one of them bounds two quarters.
    for line in [&across, &up] {
        let made = built.history.generated(line);
        assert_eq!(made.len(), 2, "{line:?}");
        for edge in made {
            let holders = pieces
                .iter()
                .filter(|p| edge_nodes(&model, p).contains(&edge.node()))
                .count();
            assert_eq!(holders, 2);
        }
    }
}

#[test]
fn a_line_ending_on_an_earlier_cut_divides_a_half() {
    // The second line starts on the first: a T, three pieces.
    let mut model = Model::new();
    let face = square(&mut model);
    let across = segment(
        &mut model,
        Point::new(0.0, 5.0, 0.0),
        Point::new(10.0, 5.0, 0.0),
    );
    let up = segment(
        &mut model,
        Point::new(4.0, 5.0, 0.0),
        Point::new(4.0, 10.0, 0.0),
    );
    // Given in the order that makes the second wait for the first.
    let built = split_face(
        &mut model,
        &face,
        &face,
        &[up, across],
        Projection::OnFace,
        T,
    )
    .unwrap();
    let mut areas: Vec<f64> = faces(&model, &built.shape)
        .iter()
        .map(|f| area(&model, f))
        .collect();
    areas.sort_by(f64::total_cmp);
    let expected = [20.0, 30.0, 50.0];
    assert_eq!(areas.len(), 3);
    for (got, want) in areas.iter().zip(expected) {
        assert!((got - want).abs() <= 1e-9, "{areas:?}");
    }
}

#[test]
fn a_box_face_split_across_keeps_the_box_closed() {
    let mut model = Model::new();
    let block = make_box(&mut model, Frame::WORLD, (10.0, 10.0, 10.0), T)
        .unwrap()
        .shape;
    let top = faces(&model, &block)
        .into_iter()
        .find(|f| {
            let Some(NodeData::Face(data)) = model.node(f).map(|n| n.data()) else {
                return false;
            };
            let s = model.geometry().surface(data.surface).unwrap();
            s.point_at(0.0, 0.0, T).unwrap().z > 9.0 && s.point_at(1.0, 1.0, T).unwrap().z > 9.0
        })
        .unwrap();
    let line = segment(
        &mut model,
        Point::new(-1.0, 3.0, 10.0),
        Point::new(11.0, 3.0, 10.0),
    );
    let built = split_face(&mut model, &block, &top, &[line], Projection::OnFace, T).unwrap();
    assert_eq!(faces(&model, &built.shape).len(), 7);
    let diagnosis = ogeom_algo::check(&model, &built.shape, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
    let volume = ogeom_algo::volume_properties(&model, &built.shape, fine(), T)
        .unwrap()
        .mass;
    assert!((volume - 1000.0).abs() <= 1e-6, "{volume}");
    let mut areas: Vec<f64> = built
        .history
        .modified(&top)
        .iter()
        .map(|f| area(&model, f))
        .collect();
    areas.sort_by(f64::total_cmp);
    assert_eq!(areas.len(), 2);
    assert!((areas[0] - 30.0).abs() <= 1e-9 && (areas[1] - 70.0).abs() <= 1e-9);
}

/// A bicubic patch over `[0, 10] x [0, 10]` whose `x` and `y` run with its
/// parameters, `x = 10 u` and `y = 10 v`, rising and falling in `z`.
fn bump() -> BSplineSurface {
    bump_in(1.0, T)
}

/// [`bump`] in a model of `mm_per_unit`.
fn bump_in(mm_per_unit: f64, tol: Tolerances) -> BSplineSurface {
    let heights = [
        [0.0, 1.0, 0.5, 0.0],
        [0.5, 3.0, 2.0, 1.0],
        [1.0, 2.0, 4.0, 0.5],
        [0.0, 0.5, 1.0, 0.0],
    ];
    let mut points = Vec::new();
    for (i, row) in heights.iter().enumerate() {
        for (j, z) in row.iter().enumerate() {
            points.push(Point::new(
                10.0 * f64::from(u8::try_from(i).unwrap()) / 3.0 / mm_per_unit,
                10.0 * f64::from(u8::try_from(j).unwrap()) / 3.0 / mm_per_unit,
                *z / mm_per_unit,
            ));
        }
    }
    let knots = KnotVector::new(vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0], 3).unwrap();
    let grid = ControlGrid::new(points, 4, 4).unwrap();
    BSplineSurface::new(knots.clone(), knots, &grid, tol).unwrap()
}

/// The area of the patch over `v` in `[v0, v1]`, by Gauss-Legendre
/// quadrature of `|Su x Sv|` on a grid of cells.
fn quadrature(surface: &SurfaceGeometry, v0: f64, v1: f64) -> f64 {
    let nodes = [
        (-0.906_179_845_938_664, 0.236_926_885_056_189),
        (-0.538_469_310_105_683, 0.478_628_670_499_366),
        (0.0, 0.568_888_888_888_889),
        (0.538_469_310_105_683, 0.478_628_670_499_366),
        (0.906_179_845_938_664, 0.236_926_885_056_189),
    ];
    let cells = 16;
    let mut total = 0.0;
    for a in 0..cells {
        for b in 0..cells {
            let (ua, ub) = (f64::from(a) / 16.0, f64::from(a + 1) / 16.0);
            let (va, vb) = (
                v0 + (v1 - v0) * f64::from(b) / 16.0,
                v0 + (v1 - v0) * f64::from(b + 1) / 16.0,
            );
            for (x, wx) in nodes {
                for (y, wy) in nodes {
                    let u = 0.5 * (ub - ua).mul_add(x, ua + ub);
                    let v = 0.5 * (vb - va).mul_add(y, va + vb);
                    let (su, sv) = surface.d1_at(u, v, T).unwrap();
                    total += wx * wy * su.cross(sv).magnitude() * 0.25 * (ub - ua) * (vb - va);
                }
            }
        }
    }
    total
}

#[test]
fn a_spline_face_split_by_a_line_dropped_along_z_halves_its_area() {
    let mut model = Model::new();
    let surface: SurfaceGeometry = bump().into();
    let face = ogeom_algo::make_natural_face(&mut model, surface.clone())
        .unwrap()
        .shape;
    let whole = area(&model, &face);
    let full = quadrature(&surface, 0.0, 1.0);
    assert!(
        (whole - full).abs() <= full * 1e-5,
        "{whole} against {full}"
    );
    // Overshooting both sides; dropped straight down it lands on y = 5,
    // the patch's line v = 1/2.
    let line = segment(
        &mut model,
        Point::new(-2.0, 5.0, 20.0),
        Point::new(12.0, 5.0, 20.0),
    );
    let down = Direction::new(Vector::new(0.0, 0.0, -1.0), T).unwrap();
    let built = split_face(
        &mut model,
        &face,
        &face,
        &[line],
        Projection::Along(down),
        T,
    )
    .unwrap();
    let pieces = faces(&model, &built.shape);
    assert_eq!(pieces.len(), 2);
    let areas: Vec<f64> = pieces.iter().map(|f| area(&model, f)).collect();
    assert!(
        (areas[0] + areas[1] - whole).abs() <= whole * 1e-5,
        "{areas:?} against {whole}"
    );
    let low = quadrature(&surface, 0.0, 0.5);
    let high = quadrature(&surface, 0.5, 1.0);
    let (small, large) = (areas[0].min(areas[1]), areas[0].max(areas[1]));
    assert!(
        (small - low.min(high)).abs() <= low * 1e-5,
        "{small} against {low}, {high}"
    );
    assert!(
        (large - low.max(high)).abs() <= high * 1e-5,
        "{large} against {low}, {high}"
    );
}

#[test]
fn a_spline_face_split_by_a_line_dropped_along_its_normals_keeps_its_area() {
    let mut model = Model::new();
    let surface: SurfaceGeometry = bump().into();
    let face = ogeom_algo::make_natural_face(&mut model, surface.clone())
        .unwrap()
        .shape;
    let whole = area(&model, &face);
    // Far past the patch both ways, so the ends land on its edges.
    let line = segment(
        &mut model,
        Point::new(-30.0, 4.0, 5.0),
        Point::new(40.0, 6.0, 5.0),
    );
    let built = split_face(
        &mut model,
        &face,
        &face,
        std::slice::from_ref(&line),
        Projection::AlongNormals,
        T,
    )
    .unwrap();
    let pieces = faces(&model, &built.shape);
    assert_eq!(pieces.len(), 2);
    let sum: f64 = pieces.iter().map(|f| area(&model, f)).sum();
    assert!((sum - whole).abs() <= whole * 1e-5, "{sum} against {whole}");
    // The edge cut along the projection: its curve and the surface along
    // its trace agree within the edge's tolerance, and each point of it is
    // where the normal through the line meets the surface.
    let cut = built.history.generated(&line)[0].clone();
    let data = model.node(&cut).unwrap().data().as_edge().unwrap().clone();
    let Some(EdgeRepr::Curve3d { curve, range, .. }) = data.curve3d().cloned() else {
        panic!("the cut edge has a curve");
    };
    let curve = model.geometry().curve(curve).unwrap().clone();
    let Some(EdgeRepr::PCurve { curve: trace, .. }) = data
        .representations
        .iter()
        .find(|r| matches!(r, EdgeRepr::PCurve { .. }))
        .cloned()
    else {
        panic!("the cut edge has a trace");
    };
    let trace = model.geometry().pcurve(trace).unwrap().clone();
    let (a, b) = (Point::new(-30.0, 4.0, 5.0), Point::new(40.0, 6.0, 5.0));
    let along = (b - a) * (1.0 / (b - a).magnitude());
    for k in 0..=50 {
        let t = (range.1 - range.0).mul_add(f64::from(k) / 50.0, range.0);
        let p = curve.point_at(t, T).unwrap();
        let uv = trace.point_at(t, T).unwrap();
        let on = surface.point_at(uv.x, uv.y, T).unwrap();
        assert!(p.distance(on) <= data.tolerance.get(), "{}", p.distance(on));
        // The normal at `p` meets the line: their distance apart is zero.
        let (su, sv) = surface.d1_at(uv.x, uv.y, T).unwrap();
        let across = su.cross(sv).cross(along);
        let skew = across.dot(p - a).abs() / across.magnitude();
        assert!(
            skew <= 1e-5,
            "the normal at {p:?} misses the line by {skew}"
        );
    }
}

#[test]
fn a_line_ending_inside_the_face_is_refused() {
    let mut model = Model::new();
    let face = square(&mut model);
    let line = segment(
        &mut model,
        Point::new(0.0, 5.0, 0.0),
        Point::new(5.0, 5.0, 0.0),
    );
    let why = refusal(split_face(
        &mut model,
        &face,
        &face,
        &[line],
        Projection::OnFace,
        T,
    ));
    assert!(why.contains("ends inside the face"), "{why}");
}

#[test]
fn a_line_off_the_face_is_refused_unless_projected() {
    let mut model = Model::new();
    let face = square(&mut model);
    let line = segment(
        &mut model,
        Point::new(0.0, 5.0, 1.0),
        Point::new(10.0, 5.0, 1.0),
    );
    let why = refusal(split_face(
        &mut model,
        &face,
        &face,
        std::slice::from_ref(&line),
        Projection::OnFace,
        T,
    ));
    assert!(why.contains("does not lie on the face"), "{why}");
    let built = split_face(
        &mut model,
        &face,
        &face,
        &[line],
        Projection::AlongNormals,
        T,
    )
    .unwrap();
    for piece in faces(&model, &built.shape) {
        assert!((area(&model, &piece) - 50.0).abs() <= 1e-6);
    }
}

#[test]
fn a_line_missing_the_face_is_refused() {
    let mut model = Model::new();
    let face = square(&mut model);
    let line = segment(
        &mut model,
        Point::new(20.0, 0.0, 0.0),
        Point::new(20.0, 10.0, 0.0),
    );
    let why = refusal(split_face(
        &mut model,
        &face,
        &face,
        &[line],
        Projection::OnFace,
        T,
    ));
    assert!(why.contains("does not cross the face"), "{why}");
}

#[test]
fn a_projection_that_never_lands_is_refused() {
    let mut model = Model::new();
    let face = square(&mut model);
    let line = segment(
        &mut model,
        Point::new(0.0, 5.0, 1.0),
        Point::new(10.0, 5.0, 1.0),
    );
    let sideways = Direction::new(Vector::new(0.0, 1.0, 0.0), T).unwrap();
    let why = refusal(split_face(
        &mut model,
        &face,
        &face,
        &[line],
        Projection::Along(sideways),
        T,
    ));
    assert!(why.contains("misses the face"), "{why}");
}

#[test]
fn a_line_along_the_boundary_misses_the_face() {
    let mut model = Model::new();
    let face = square(&mut model);
    let line = segment(
        &mut model,
        Point::new(-1.0, 0.0, 0.0),
        Point::new(11.0, 0.0, 0.0),
    );
    let why = refusal(split_face(
        &mut model,
        &face,
        &face,
        &[line],
        Projection::OnFace,
        T,
    ));
    assert!(why.contains("does not cross the face"), "{why}");
}

#[test]
fn a_line_from_the_outside_to_a_hole_is_refused() {
    let mut model = Model::new();
    let (shell, holed) = holed_square(&mut model);
    let line = segment(
        &mut model,
        Point::new(0.0, 5.0, 0.0),
        Point::new(3.0, 5.0, 0.0),
    );
    let why = refusal(split_face(
        &mut model,
        &shell,
        &holed,
        &[line],
        Projection::OnFace,
        T,
    ));
    assert!(why.contains("from one boundary loop"), "{why}");
}

#[test]
fn a_closed_curve_starting_inside_is_walked_from_where_it_meets_the_boundary() {
    // The circle about the middle of the left side again, its start now
    // inside the square: the same half disk comes off.
    let mut model = Model::new();
    let face = square(&mut model);
    let ring = circle(
        &mut model,
        Point::new(0.0, 5.0, 0.0),
        Vector::new(1.0, 0.0, 0.0),
        2.0,
    );
    let built = split_face(&mut model, &face, &face, &[ring], Projection::OnFace, T).unwrap();
    let mut areas: Vec<f64> = faces(&model, &built.shape)
        .iter()
        .map(|f| area(&model, f))
        .collect();
    areas.sort_by(f64::total_cmp);
    assert_eq!(areas.len(), 2);
    assert!((areas[0] - 2.0 * PI).abs() <= 2.0 * PI * 1e-5, "{areas:?}");
    assert!(
        (areas[1] - (100.0 - 2.0 * PI)).abs() <= 100.0 * 1e-5,
        "{areas:?}"
    );
}

#[test]
fn a_split_without_edges_or_of_a_foreign_face_is_refused() {
    let mut model = Model::new();
    let face = square(&mut model);
    let other = square(&mut model);
    let why = refusal(split_face(
        &mut model,
        &face,
        &face,
        &[],
        Projection::OnFace,
        T,
    ));
    assert!(why.contains("at least one edge"), "{why}");
    let line = segment(
        &mut model,
        Point::new(0.0, 5.0, 0.0),
        Point::new(10.0, 5.0, 0.0),
    );
    let why = refusal(split_face(
        &mut model,
        &face,
        &other,
        &[line],
        Projection::OnFace,
        T,
    ));
    assert!(why.contains("not a face of the shape"), "{why}");
}

#[test]
fn a_polyline_wire_is_followed_corner_to_corner() {
    // Two segments joined inside the square, given as one open wire.
    let mut model = Model::new();
    let face = square(&mut model);
    let corners = [
        Point::new(0.0, 2.0, 0.0),
        Point::new(4.0, 8.0, 0.0),
        Point::new(10.0, 3.0, 0.0),
    ];
    let wire = make_polygon(&mut model, &corners, false, T).unwrap().shape;
    let built = split_face(&mut model, &face, &face, &[wire], Projection::OnFace, T).unwrap();
    let mut areas: Vec<f64> = faces(&model, &built.shape)
        .iter()
        .map(|f| area(&model, f))
        .collect();
    areas.sort_by(f64::total_cmp);
    // Below the polyline: the pentagon (0,0) (10,0) (10,3) (4,8) (0,2),
    // 53 by the shoelace formula.
    assert_eq!(areas.len(), 2);
    assert!((areas[0] - 47.0).abs() <= 1e-9, "{areas:?}");
    assert!((areas[1] - 53.0).abs() <= 1e-9, "{areas:?}");
}

/// The drum of radius 2 and height 5 on the world frame, and its wall.
fn drum(model: &mut Model) -> (Shape, Shape) {
    let drum = ogeom_algo::make_cylinder(model, Frame::WORLD, 2.0, 5.0, T)
        .unwrap()
        .shape;
    let wall = faces(model, &drum)
        .into_iter()
        .find(|f| {
            let Some(NodeData::Face(data)) = model.node(f).map(|n| n.data()) else {
                return false;
            };
            matches!(
                model.geometry().surface(data.surface).unwrap(),
                SurfaceGeometry::Cylinder(_)
            )
        })
        .unwrap();
    (drum, wall)
}

/// The solid is valid and holds the drum's volume.
fn holds_the_drum(model: &Model, shape: &Shape) {
    let diagnosis = ogeom_algo::check(model, shape, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
    let volume = ogeom_algo::volume_properties(model, shape, fine(), T)
        .unwrap()
        .mass;
    assert!((volume - 20.0 * PI).abs() <= 20.0 * PI * 1e-5, "{volume}");
}

/// The areas of the pieces `face` became, smallest first.
fn piece_areas(model: &Model, built: &ogeom_algo::Built, face: &Shape) -> Vec<f64> {
    let mut areas: Vec<f64> = built
        .history
        .modified(face)
        .iter()
        .map(|f| area(model, f))
        .collect();
    areas.sort_by(f64::total_cmp);
    areas
}

#[test]
fn a_circle_dropped_onto_the_drum_wall_cuts_it_in_two() {
    let mut model = Model::new();
    let (drum, wall) = drum(&mut model);
    let whole = area(&model, &wall);
    // A circle of radius 3 about the axis, dropped onto the wall.
    let ring = circle(
        &mut model,
        Point::new(0.0, 0.0, 1.5),
        Vector::new(1.0, 0.0, 0.0),
        3.0,
    );
    let built = split_face(
        &mut model,
        &drum,
        &wall,
        &[ring],
        Projection::AlongNormals,
        T,
    )
    .unwrap();
    assert_eq!(faces(&model, &built.shape).len(), 4);
    holds_the_drum(&model, &built.shape);
    let areas = piece_areas(&model, &built, &wall);
    assert_eq!(areas.len(), 2);
    let (low, high) = (2.0 * PI * 2.0 * 1.5, 2.0 * PI * 2.0 * 3.5);
    assert!((whole - (low + high)).abs() <= whole * 1e-5);
    assert!((areas[0] - low).abs() <= low * 1e-5, "{areas:?}");
    assert!((areas[1] - high).abs() <= high * 1e-5, "{areas:?}");
}

#[test]
fn a_circle_round_the_drum_across_its_seam_cuts_the_wall_in_two() {
    // The circle starts a quarter turn from the wall's seam, so its trace
    // leaves the chart's window there and comes back a period on.
    let mut model = Model::new();
    let (drum, wall) = drum(&mut model);
    let ring = circle(
        &mut model,
        Point::new(0.0, 0.0, 2.0),
        Vector::new(0.0, 1.0, 0.0),
        2.0,
    );
    let built = split_face(&mut model, &drum, &wall, &[ring], Projection::OnFace, T).unwrap();
    assert_eq!(faces(&model, &built.shape).len(), 4);
    holds_the_drum(&model, &built.shape);
    let areas = piece_areas(&model, &built, &wall);
    let (low, high) = (2.0 * PI * 2.0 * 2.0, 2.0 * PI * 2.0 * 3.0);
    assert_eq!(areas.len(), 2);
    assert!((areas[0] - low).abs() <= low * 1e-5, "{areas:?}");
    assert!((areas[1] - high).abs() <= high * 1e-5, "{areas:?}");
}

#[test]
fn a_ruling_halves_the_drum_wall_with_its_seam() {
    // Bottom to top opposite the seam: with the seam, the wall's halves.
    let mut model = Model::new();
    let (drum, wall) = drum(&mut model);
    let line = segment(
        &mut model,
        Point::new(-2.0, 0.0, 0.0),
        Point::new(-2.0, 0.0, 5.0),
    );
    let built = split_face(&mut model, &drum, &wall, &[line], Projection::OnFace, T).unwrap();
    holds_the_drum(&model, &built.shape);
    let areas = piece_areas(&model, &built, &wall);
    assert_eq!(areas.len(), 2);
    for a in areas {
        assert!((a - 10.0 * PI).abs() <= 10.0 * PI * 1e-5, "{a}");
    }
}

#[test]
fn a_slanted_line_dropped_across_the_drum_seam_cuts_two_corners() {
    // The line x = 3 from (y, z) = (-3, 0) to (3, 5), dropped along the
    // normals, lands at angle a = atan(y / 3) and height z, so on
    // v(a) = 2.5 (tan a + 1), running from the bottom at a = -pi/4 to the
    // top at a = pi/4 through the seam at a = 0. With the seam it cuts off
    // the region under it on the seam's one side and over it on the other,
    // each 5 (pi/4 - ln sqrt 2) by integrating 2 v(a) and 2 (5 - v(a)).
    let mut model = Model::new();
    let (drum, wall) = drum(&mut model);
    let line = segment(
        &mut model,
        Point::new(3.0, -3.0, 0.0),
        Point::new(3.0, 3.0, 5.0),
    );
    let built = split_face(
        &mut model,
        &drum,
        &wall,
        &[line],
        Projection::AlongNormals,
        T,
    )
    .unwrap();
    holds_the_drum(&model, &built.shape);
    let areas = piece_areas(&model, &built, &wall);
    let corner = 5.0 * (PI / 4.0 - 2.0_f64.sqrt().ln());
    assert_eq!(areas.len(), 3);
    assert!((areas[0] - corner).abs() <= corner * 1e-5, "{areas:?}");
    assert!((areas[1] - corner).abs() <= corner * 1e-5, "{areas:?}");
    let rest = 20.0 * PI - 2.0 * corner;
    assert!((areas[2] - rest).abs() <= rest * 1e-5, "{areas:?}");
}

/// The square with the disk of radius 2 about its middle cut out: the
/// shell of the two, and the holed piece.
fn holed_square(model: &mut Model) -> (Shape, Shape) {
    let face = square(model);
    let ring = circle(
        model,
        Point::new(5.0, 5.0, 0.0),
        Vector::new(1.0, 0.0, 0.0),
        2.0,
    );
    let built = split_face(model, &face, &face, &[ring], Projection::OnFace, T).unwrap();
    let holed = faces(model, &built.shape)
        .into_iter()
        .find(|f| wires(model, f) == 2)
        .unwrap();
    (built.shape, holed)
}

#[test]
fn a_circle_round_a_hole_cuts_out_a_ring() {
    let mut model = Model::new();
    let (shell, holed) = holed_square(&mut model);
    let ring = circle(
        &mut model,
        Point::new(5.0, 5.0, 0.0),
        Vector::new(1.0, 0.0, 0.0),
        3.0,
    );
    let built = split_face(&mut model, &shell, &holed, &[ring], Projection::OnFace, T).unwrap();
    let areas = piece_areas(&model, &built, &holed);
    assert_eq!(areas.len(), 2);
    let annulus = 9.0 * PI - 4.0 * PI;
    assert!((areas[0] - annulus).abs() <= annulus * 1e-5, "{areas:?}");
    let rest = 100.0 - 9.0 * PI;
    assert!((areas[1] - rest).abs() <= rest * 1e-5, "{areas:?}");
    for piece in built.history.modified(&holed) {
        assert_eq!(wires(&model, piece), 2, "both pieces hold a hole");
    }
}

#[test]
fn a_circle_crossing_a_hole_cuts_off_the_part_outside_it() {
    // A circle of radius 2 two above the hole's middle crosses the hole's
    // edge twice; its part outside the hole is a new piece, the disk less
    // the lens the two disks share, 8 pi / 3 - sqrt 12.
    let mut model = Model::new();
    let (shell, holed) = holed_square(&mut model);
    let ring = circle(
        &mut model,
        Point::new(5.0, 7.0, 0.0),
        Vector::new(1.0, 0.0, 0.0),
        2.0,
    );
    let built = split_face(&mut model, &shell, &holed, &[ring], Projection::OnFace, T).unwrap();
    let areas = piece_areas(&model, &built, &holed);
    let lens = 8.0 * PI / 3.0 - 12.0_f64.sqrt();
    let crescent = 4.0 * PI - lens;
    let rest = 100.0 - 4.0 * PI - crescent;
    assert_eq!(areas.len(), 2);
    assert!((areas[0] - crescent).abs() <= crescent * 1e-5, "{areas:?}");
    assert!((areas[1] - rest).abs() <= rest * 1e-5, "{areas:?}");
}

/// The edges a split makes on a drum's wall, a circle dropped onto it
/// along the wall's normals and fitted there, stand within their own stated
/// tolerance of each pcurve they carry, measured along their whole length.
#[test]
fn a_split_states_its_edges_pcurves_gaps() {
    let mut model = Model::new();
    let (drum, wall) = drum(&mut model);
    let ring = circle(
        &mut model,
        Point::new(0.0, 0.0, 1.5),
        Vector::new(1.0, 0.0, 0.0),
        3.0,
    );
    let built = split_face(
        &mut model,
        &drum,
        &wall,
        &[ring],
        Projection::AlongNormals,
        T,
    )
    .unwrap();
    for edge in explore_unique(&model, &built.shape, ShapeType::Edge).unwrap() {
        let stated = model
            .node(&edge)
            .unwrap()
            .data()
            .as_edge()
            .unwrap()
            .tolerance
            .get();
        if let Some(gap) = ogeom_algo::edge_pcurve_gap(&model, &edge, T).unwrap() {
            assert!(
                gap <= stated,
                "a pcurve stands {gap:e} off an edge stating {stated:e}"
            );
        }
    }
}

/// A rectangle facing a cylinder's seam, projected onto it, crosses the
/// seam. A closed path walked from where it meets the seam meets the
/// seam's other side a hair further on, and that hair is no stretch to
/// cut: the face splits as it does anywhere else, the piece inside the
/// rectangle covering the arc the rectangle faces, the piece outside
/// wrapping round, and the solid stays sound.
#[test]
fn a_closed_curve_across_a_cylinders_seam_splits_it() {
    let mut model = Model::new();
    let cylinder = ogeom_algo::make_cylinder(&mut model, Frame::WORLD, 15.0, 30.0, T)
        .unwrap()
        .shape;
    let rectangle = make_polygon(
        &mut model,
        &[
            Point::new(25.0, -5.0, 9.0),
            Point::new(25.0, 5.0, 9.0),
            Point::new(25.0, 5.0, 21.0),
            Point::new(25.0, -5.0, 21.0),
        ],
        true,
        T,
    )
    .unwrap()
    .shape;
    let side = faces(&model, &cylinder)
        .into_iter()
        .find(|f| {
            let data = model.node(f).unwrap().data().as_face().unwrap();
            matches!(
                model.geometry().surface(data.surface),
                Some(SurfaceGeometry::Cylinder(_))
            )
        })
        .unwrap();
    let split = split_face(
        &mut model,
        &cylinder,
        &side,
        &[rectangle],
        Projection::Along(Direction::X),
        T,
    )
    .unwrap()
    .shape;
    assert!(ogeom_algo::check(&model, &split, T).unwrap().is_valid());
    let sides: Vec<f64> = faces(&model, &split)
        .iter()
        .filter(|f| {
            let data = model.node(f).unwrap().data().as_face().unwrap();
            matches!(
                model.geometry().surface(data.surface),
                Some(SurfaceGeometry::Cylinder(_))
            )
        })
        .map(|f| area(&model, f))
        .collect();
    let whole = TAU * 15.0 * 30.0;
    let faced = 2.0 * (5.0_f64 / 15.0).asin() * 15.0 * 12.0;
    let total: f64 = sides.iter().sum();
    let largest = sides.iter().copied().fold(0.0, f64::max);
    assert!(
        (total - whole).abs() < whole * 1e-6,
        "{sides:?} against {whole}"
    );
    assert!(
        (whole - largest - faced).abs() < faced * 1e-4,
        "inside the rectangle {} against {faced}",
        whole - largest
    );
}

/// A diamond whose top and bottom corners stand on a cylinder's seam,
/// projected onto it: the seam is crossed exactly at those corners, so the
/// path is cut there and nowhere a hair off them. No edge of the result is
/// a sliver, the region inside the diamond is one face across the seam,
/// and the solid stays sound.
#[test]
fn a_diamond_with_its_corners_on_a_cylinders_seam_leaves_no_sliver() {
    let mut model = Model::new();
    let cylinder = ogeom_algo::make_cylinder(&mut model, Frame::WORLD, 15.0, 30.0, T)
        .unwrap()
        .shape;
    let diamond = make_polygon(
        &mut model,
        &[
            Point::new(25.0, 0.0, 9.0),
            Point::new(25.0, 1.0, 15.0),
            Point::new(25.0, 0.0, 21.0),
            Point::new(25.0, -1.0, 15.0),
        ],
        true,
        T,
    )
    .unwrap()
    .shape;
    let side = faces(&model, &cylinder)
        .into_iter()
        .find(|f| {
            let data = model.node(f).unwrap().data().as_face().unwrap();
            matches!(
                model.geometry().surface(data.surface),
                Some(SurfaceGeometry::Cylinder(_))
            )
        })
        .unwrap();
    let split = split_face(
        &mut model,
        &cylinder,
        &side,
        &[diamond],
        Projection::Along(Direction::X),
        T,
    )
    .unwrap()
    .shape;
    assert!(ogeom_algo::check(&model, &split, T).unwrap().is_valid());
    for edge in explore_unique(&model, &split, ShapeType::Edge).unwrap() {
        let data = model.node(&edge).unwrap().data().as_edge().unwrap();
        let Some(EdgeRepr::Curve3d { curve, range, .. }) = data.curve3d() else {
            continue;
        };
        let curve = model.geometry().curve(*curve).unwrap();
        let length = ogeom_algo::curve_length(curve, *range, T).unwrap();
        assert!(length > 1e-3, "an edge {length:e} long");
    }
    let sides = faces(&model, &split)
        .iter()
        .filter(|f| {
            let data = model.node(f).unwrap().data().as_face().unwrap();
            matches!(
                model.geometry().surface(data.surface),
                Some(SurfaceGeometry::Cylinder(_))
            )
        })
        .count();
    assert_eq!(sides, 2, "the wall inside and outside the diamond");
}

/// A cylinder whose side is two half faces, the arcs (10,0)→(0,10)→(−10,0)
/// and back padded 20 along z.
fn halved_cylinder(model: &mut Model) -> Shape {
    let circle = |x: Vector| {
        let frame = Frame::new(
            Point::ORIGIN,
            Direction::Z,
            Direction::new(x, T).unwrap(),
            T,
        )
        .unwrap();
        Curve::from(CircleCurve::new(Circle::new(frame, 10.0, T).unwrap()))
    };
    let upper = make_edge(model, circle(Vector::new(1.0, 0.0, 0.0)), (0.0, PI), T)
        .unwrap()
        .shape;
    let ends = explore_unique(model, &upper, ShapeType::Vertex).unwrap();
    let lower = ogeom_algo::make_edge_between(
        model,
        circle(Vector::new(-1.0, 0.0, 0.0)),
        (0.0, PI),
        &ends[1],
        &ends[0],
        T,
    )
    .unwrap()
    .shape;
    let wire = ogeom_algo::make_wire(model, &[upper, lower], T)
        .unwrap()
        .shape;
    let plane = SurfaceGeometry::Plane(PlaneSurface::new(Plane::new(Frame::WORLD)));
    let disc = make_face(model, plane, &[wire], T).unwrap().shape;
    ogeom_algo::make_prism(model, &disc, Vector::new(0.0, 0.0, 20.0), T)
        .unwrap()
        .shape
}

/// A rectangle facing the junction of a halved cylinder's two side faces,
/// projected onto the half whose angle range starts at that junction: it
/// enters the face across the low end of its range and splits it as it
/// does across the high end.
#[test]
fn a_closed_curve_across_the_low_end_of_a_periodic_faces_range_splits_it() {
    for (x, name) in [(15.0, "low"), (-15.0, "high")] {
        let mut model = Model::new();
        let solid = halved_cylinder(&mut model);
        let rectangle = make_polygon(
            &mut model,
            &[
                Point::new(x, -3.0, 8.0),
                Point::new(x, 3.0, 8.0),
                Point::new(x, 3.0, 12.0),
                Point::new(x, -3.0, 12.0),
            ],
            true,
            T,
        )
        .unwrap()
        .shape;
        let upper = faces(&model, &solid)
            .into_iter()
            .find(|f| {
                let data = model.node(f).unwrap().data().as_face().unwrap();
                matches!(
                    model.geometry().surface(data.surface),
                    Some(SurfaceGeometry::Cylinder(_))
                ) && ogeom_algo::tight_bounds(&model, f, T)
                    .unwrap()
                    .low()
                    .unwrap()
                    .y
                    > -1e-6
            })
            .unwrap();
        let before = area(&model, &upper);
        let along = Direction::new(Vector::new(-x.signum(), 0.0, 0.0), T).unwrap();
        let split = split_face(
            &mut model,
            &solid,
            &upper,
            &[rectangle],
            Projection::Along(along),
            T,
        )
        .unwrap_or_else(|e| panic!("{name} end: {e}"))
        .shape;
        assert!(
            ogeom_algo::check(&model, &split, T).unwrap().is_valid(),
            "{name}"
        );
        let pieces: Vec<f64> = faces(&model, &split)
            .iter()
            .filter(|f| {
                let data = model.node(f).unwrap().data().as_face().unwrap();
                matches!(
                    model.geometry().surface(data.surface),
                    Some(SurfaceGeometry::Cylinder(_))
                )
            })
            .map(|f| area(&model, f))
            .collect();
        assert_eq!(pieces.len(), 3, "{name}: {pieces:?}");
        let covered = (3.0_f64 / 10.0).asin() * 10.0 * 4.0;
        let total: f64 = pieces.iter().sum();
        assert!(
            (total - 2.0 * before).abs() < before * 1e-6,
            "{name}: {pieces:?}"
        );
        assert!(
            pieces.iter().any(|p| (p - covered).abs() < covered * 1e-4),
            "{name}: {pieces:?} against {covered}"
        );
    }
}

#[test]
fn a_circle_through_a_spheres_pole_cuts_off_its_cap() {
    // The small circle 10 degrees about a point 10 degrees from the north
    // pole runs through the pole, its trace jumping there from the
    // longitude it arrives along to the one it leaves along: cut at the
    // pole, as one edge or as two arcs meeting there, it cuts off the cap
    // 2 pi R^2 (1 - cos 10 degrees).
    let angle = 10.0_f64.to_radians();
    let axis = Vector::new(0.0, -angle.sin(), angle.cos());
    let centre = Point::from_vector(axis * (10.0 * angle.cos()));
    let frame = Frame::new(
        centre,
        Direction::new(axis, T).unwrap(),
        Direction::new(Vector::new(1.0, 0.0, 0.0), T).unwrap(),
        T,
    )
    .unwrap();
    let circle = Circle::new(frame, 10.0 * angle.sin(), T).unwrap();
    let cap = 2.0 * PI * 100.0 * (1.0 - angle.cos());
    for ranges in [vec![(0.0, TAU)], vec![(0.0, TAU / 4.0), (TAU / 4.0, TAU)]] {
        let mut model = Model::new();
        let sphere = ogeom_algo::make_sphere(&mut model, Frame::WORLD, 10.0, T)
            .unwrap()
            .shape;
        let face = faces(&model, &sphere)[0].clone();
        let whole = area(&model, &face);
        let edges: Vec<Shape> = ranges
            .iter()
            .map(|r| {
                make_edge(&mut model, Curve::from(CircleCurve::new(circle)), *r, T)
                    .unwrap()
                    .shape
            })
            .collect();
        let built = split_face(&mut model, &sphere, &face, &edges, Projection::OnFace, T).unwrap();
        assert!(
            ogeom_algo::check(&model, &built.shape, T)
                .unwrap()
                .is_usable()
        );
        let mut areas: Vec<f64> = built
            .history
            .trace(&face)
            .iter()
            .map(|p| area(&model, p))
            .collect();
        areas.sort_by(f64::total_cmp);
        assert_eq!(areas.len(), 2, "{areas:?}");
        assert!(
            (areas[0] - cap).abs() <= cap * 1e-9,
            "{areas:?} against {cap}"
        );
        assert!(
            (areas[0] + areas[1] - whole).abs() <= whole * 1e-9,
            "{areas:?}"
        );
    }
}

#[test]
fn a_circle_through_a_spheres_pole_lands_on_the_sphere_within_the_confusion() {
    // The chart a pcurve is projected into read a point at the pole a root
    // of the rounding off the sphere: a projected pcurve of a circle
    // through the pole stood 2.1e-7 off at radius 10, past the confusion,
    // and was refused at that cap.
    let angle = 10.0_f64.to_radians();
    let axis = Vector::new(0.0, -angle.sin(), angle.cos());
    let centre = Point::from_vector(axis * (10.0 * angle.cos()));
    let frame = Frame::new(
        centre,
        Direction::new(axis, T).unwrap(),
        Direction::new(Vector::new(1.0, 0.0, 0.0), T).unwrap(),
        T,
    )
    .unwrap();
    let circle = Curve::from(CircleCurve::new(
        Circle::new(frame, 10.0 * angle.sin(), T).unwrap(),
    ));
    let sphere: SurfaceGeometry =
        ogeom_geom::SphereSurface::new(ogeom_math::Sphere::new(Frame::WORLD, 10.0, T).unwrap())
            .into();
    let (_, _, _, off, _) = ogeom_algo::pcurve_fit::fit_projected_pcurve_capped(
        &circle,
        (0.0, TAU),
        &sphere,
        T.confusion(),
        T,
    )
    .unwrap();
    assert!(off <= T.confusion(), "{off}");
}

// --- skipping misses and placing pieces ------------------------------------------

fn holds(model: &Model, piece: &Shape, p: Point) -> bool {
    ogeom_algo::classify_on_face(model, piece, p, fine(), T).unwrap() == ogeom_algo::Containment::In
}

fn skipping() -> SplitOptions {
    SplitOptions { skip_misses: true }
}

/// The top face of the box `[0, 10]^3`.
fn block_top(model: &mut Model) -> (Shape, Shape) {
    let block = make_box(model, Frame::WORLD, (10.0, 10.0, 10.0), T)
        .unwrap()
        .shape;
    let top = faces(model, &block)
        .into_iter()
        .find(|f| {
            let Some(NodeData::Face(data)) = model.node(f).map(|n| n.data()) else {
                return false;
            };
            let s = model.geometry().surface(data.surface).unwrap();
            s.point_at(0.0, 0.0, T).unwrap().z > 9.0 && s.point_at(1.0, 1.0, T).unwrap().z > 9.0
        })
        .unwrap();
    (block, top)
}

#[test]
fn a_circle_off_the_face_is_skipped_and_listed_as_missed() {
    let mut model = Model::new();
    let (block, top) = block_top(&mut model);
    let x = Vector::new(1.0, 0.0, 0.0);
    let on = circle(&mut model, Point::new(5.0, 5.0, 10.0), x, 2.0);
    let off = circle(&mut model, Point::new(55.0, 5.0, 10.0), x, 2.0);
    let curves = [on, off];
    let along = Projection::Along(Direction::Z);
    let refused = split_face(&mut model, &block, &top, &curves, along, T);
    assert!(refusal(refused).contains("does not cross the face"));
    let kept = split_face_with(
        &mut model,
        &block,
        &top,
        &curves,
        along,
        SplitOptions::default(),
        T,
    );
    assert!(kept.is_err(), "without the option a miss is still refused");

    let split = split_face_with(&mut model, &block, &top, &curves, along, skipping(), T).unwrap();
    assert_eq!(split.missed, [1]);
    assert_eq!(split.pieces.len(), 2);
    assert_eq!(faces(&model, &split.built.shape).len(), 7);
    let volume = ogeom_algo::volume_properties(&model, &split.built.shape, fine(), T)
        .unwrap()
        .mass;
    assert!((volume - 1000.0).abs() <= 1e-6, "{volume}");
    let (disc, rest) = (4.0 * PI, 100.0 - 4.0 * PI);
    for origin in &split.pieces {
        let a = area(&model, &origin.piece);
        if origin.inside_of == [0] {
            assert!((a - disc).abs() <= disc * 1e-6, "{a} against {disc}");
            assert!(holds(&model, &origin.piece, Point::new(5.0, 5.0, 10.0)));
        } else {
            assert!(origin.inside_of.is_empty(), "{:?}", origin.inside_of);
            assert!((a - rest).abs() <= rest * 1e-6, "{a} against {rest}");
            assert!(holds(&model, &origin.piece, Point::new(1.0, 1.0, 10.0)));
        }
    }
}

#[test]
fn each_piece_of_nested_circles_lists_the_circles_round_it() {
    // Radii 4, 2 and 3 about the square's middle, given in that order: the
    // annulus between 4 and 3 lies inside circle 0 alone, the one between
    // 3 and 2 inside 0 and 2, the disc inside all three.
    let mut model = Model::new();
    let face = square(&mut model);
    let x = Vector::new(1.0, 0.0, 0.0);
    let c = Point::new(5.0, 5.0, 0.0);
    let curves: Vec<Shape> = [4.0, 2.0, 3.0]
        .into_iter()
        .map(|r| circle(&mut model, c, x, r))
        .collect();
    let split = split_face_with(
        &mut model,
        &face,
        &face,
        &curves,
        Projection::OnFace,
        SplitOptions::default(),
        T,
    )
    .unwrap();
    assert!(split.missed.is_empty());
    // The region's loops, its closed-form area and a point inside it.
    let expected: [(&[usize], f64, f64); 4] = [
        (&[], 100.0 - 16.0 * PI, -4.5),
        (&[0], 7.0 * PI, 3.5),
        (&[0, 2], 5.0 * PI, 2.5),
        (&[0, 1, 2], 4.0 * PI, 0.0),
    ];
    assert_eq!(split.pieces.len(), 4);
    let mut total = 0.0;
    for (loops, closed_form, dx) in expected {
        let found: Vec<_> = split
            .pieces
            .iter()
            .filter(|o| o.inside_of == loops)
            .collect();
        assert_eq!(found.len(), 1, "one piece inside {loops:?}");
        let a = area(&model, &found[0].piece);
        total += a;
        assert!(
            (a - closed_form).abs() <= closed_form * 1e-6,
            "{a} against {closed_form}"
        );
        assert!(holds(
            &model,
            &found[0].piece,
            Point::new(5.0 + dx, 5.0, 0.0)
        ));
    }
    assert!((total - 100.0).abs() <= 1e-6, "{total}");
}

#[test]
fn a_loop_round_the_whole_face_misses_it_and_holds_every_piece() {
    let mut model = Model::new();
    let face = square(&mut model);
    let round = circle(
        &mut model,
        Point::new(5.0, 5.0, 0.0),
        Vector::new(1.0, 0.0, 0.0),
        20.0,
    );
    let across = segment(
        &mut model,
        Point::new(5.0, -1.0, 0.0),
        Point::new(5.0, 11.0, 0.0),
    );
    let beside = segment(
        &mut model,
        Point::new(20.0, 0.0, 0.0),
        Point::new(20.0, 10.0, 0.0),
    );
    let split = split_face_with(
        &mut model,
        &face,
        &face,
        &[round, across, beside],
        Projection::OnFace,
        skipping(),
        T,
    )
    .unwrap();
    assert_eq!(split.missed, [0, 2]);
    assert_eq!(split.pieces.len(), 2);
    for origin in &split.pieces {
        assert_eq!(origin.inside_of, [0]);
        let a = area(&model, &origin.piece);
        assert!((a - 50.0).abs() <= 1e-9, "{a}");
    }
}

#[test]
fn a_face_every_curve_misses_comes_back_whole() {
    let mut model = Model::new();
    let face = square(&mut model);
    let beside = segment(
        &mut model,
        Point::new(20.0, 0.0, 0.0),
        Point::new(20.0, 10.0, 0.0),
    );
    let split = split_face_with(
        &mut model,
        &face,
        &face,
        &[beside],
        Projection::OnFace,
        skipping(),
        T,
    )
    .unwrap();
    assert_eq!(split.missed, [0]);
    assert_eq!(split.pieces.len(), 1);
    assert!(split.pieces[0].inside_of.is_empty());
    assert!((area(&model, &split.pieces[0].piece) - 100.0).abs() <= 1e-9);
}

#[test]
fn stretches_along_the_boundary_or_an_earlier_cut_are_passed_over() {
    // A line along the bottom edge, a polyline along it and then up the
    // middle, the square's own outline, and the middle line again: only
    // the middle divides the face, once.
    let mut model = Model::new();
    let face = square(&mut model);
    let bottom = segment(
        &mut model,
        Point::new(-2.0, 0.0, 0.0),
        Point::new(12.0, 0.0, 0.0),
    );
    let corner = [
        Point::new(-1.0, 0.0, 0.0),
        Point::new(5.0, 0.0, 0.0),
        Point::new(5.0, 11.0, 0.0),
    ];
    let bend = make_polygon(&mut model, &corner, false, T).unwrap().shape;
    let outline = [
        Point::new(0.0, 0.0, 0.0),
        Point::new(10.0, 0.0, 0.0),
        Point::new(10.0, 10.0, 0.0),
        Point::new(0.0, 10.0, 0.0),
    ];
    let outline = make_polygon(&mut model, &outline, true, T).unwrap().shape;
    let again = segment(
        &mut model,
        Point::new(5.0, -2.0, 0.0),
        Point::new(5.0, 12.0, 0.0),
    );

    let halved = split_face(
        &mut model,
        &face,
        &face,
        std::slice::from_ref(&bend),
        Projection::OnFace,
        T,
    )
    .unwrap();
    let areas = piece_areas(&model, &halved, &face);
    assert_eq!(areas.len(), 2);
    assert!(areas.iter().all(|a| (a - 50.0).abs() <= 1e-9), "{areas:?}");
    let alone = split_face(
        &mut model,
        &face,
        &face,
        std::slice::from_ref(&outline),
        Projection::OnFace,
        T,
    );
    assert!(refusal(alone).contains("does not cross the face"));

    let split = split_face_with(
        &mut model,
        &face,
        &face,
        &[bottom, bend, outline, again],
        Projection::OnFace,
        skipping(),
        T,
    )
    .unwrap();
    // Of the climb and the middle line, whichever is cut first divides the
    // face, and the other runs along its cut.
    assert!(
        split.missed == [0, 1, 2] || split.missed == [0, 2, 3],
        "{:?}",
        split.missed
    );
    assert_eq!(split.pieces.len(), 2);
    for origin in &split.pieces {
        assert_eq!(origin.inside_of, [2], "the outline holds both halves");
        let a = area(&model, &origin.piece);
        assert!((a - 50.0).abs() <= 1e-9, "{a}");
    }
}

#[test]
fn a_rectangle_dropped_across_a_cylinders_seam_bounds_its_piece() {
    // The rectangle lands across the seam, so its piece is joined from the
    // two sides of the chart's window.
    let mut model = Model::new();
    let cylinder = ogeom_algo::make_cylinder(&mut model, Frame::WORLD, 15.0, 30.0, T)
        .unwrap()
        .shape;
    let rectangle = make_polygon(
        &mut model,
        &[
            Point::new(25.0, -5.0, 9.0),
            Point::new(25.0, 5.0, 9.0),
            Point::new(25.0, 5.0, 21.0),
            Point::new(25.0, -5.0, 21.0),
        ],
        true,
        T,
    )
    .unwrap()
    .shape;
    let side = faces(&model, &cylinder)
        .into_iter()
        .find(|f| {
            let data = model.node(f).unwrap().data().as_face().unwrap();
            matches!(
                model.geometry().surface(data.surface),
                Some(SurfaceGeometry::Cylinder(_))
            )
        })
        .unwrap();
    let split = split_face_with(
        &mut model,
        &cylinder,
        &side,
        &[rectangle],
        Projection::Along(Direction::X),
        SplitOptions::default(),
        T,
    )
    .unwrap();
    assert_eq!(split.pieces.len(), 2);
    let whole = TAU * 15.0 * 30.0;
    let faced = 2.0 * (5.0_f64 / 15.0).asin() * 15.0 * 12.0;
    for origin in &split.pieces {
        let a = area(&model, &origin.piece);
        if origin.inside_of == [0] {
            assert!((a - faced).abs() <= faced * 1e-4, "{a} against {faced}");
            assert!(holds(&model, &origin.piece, Point::new(15.0, 0.0, 15.0)));
        } else {
            assert!(origin.inside_of.is_empty(), "{:?}", origin.inside_of);
            let rest = whole - faced;
            assert!((a - rest).abs() <= rest * 1e-5, "{a} against {rest}");
            assert!(holds(&model, &origin.piece, Point::new(-15.0, 0.0, 15.0)));
        }
    }
}

#[test]
fn a_circle_round_a_drum_bounds_no_piece() {
    let mut model = Model::new();
    let (drum, wall) = drum(&mut model);
    let ring = circle(
        &mut model,
        Point::new(0.0, 0.0, 2.0),
        Vector::new(0.0, 1.0, 0.0),
        2.0,
    );
    let split = split_face_with(
        &mut model,
        &drum,
        &wall,
        &[ring],
        Projection::OnFace,
        SplitOptions::default(),
        T,
    )
    .unwrap();
    assert_eq!(split.pieces.len(), 2);
    assert!(split.pieces.iter().all(|o| o.inside_of.is_empty()));
}

/// The edge cut along a projection, as a fit came to: its curve's and
/// trace's control counts, and points along both, the curve's read in
/// millimetres.
struct Cut {
    controls: (usize, usize),
    points: Vec<(Point, ogeom_math::Point2)>,
}

/// [`bump`] in a model of `mm_per_unit` cut along a line dropped along its
/// normals, and how long the split took.
fn bump_cut_in(mm_per_unit: f64) -> (Cut, f64) {
    let tol = Tolerances::with_scale(mm_per_unit).unwrap();
    let u = |mm: f64| mm / mm_per_unit;
    let surface: SurfaceGeometry = bump_in(mm_per_unit, tol).into();
    let mut model = Model::new();
    let face = ogeom_algo::make_natural_face(&mut model, surface)
        .unwrap()
        .shape;
    let (a, b) = (
        Point::new(u(-30.0), u(4.0), u(5.0)),
        Point::new(u(40.0), u(6.0), u(5.0)),
    );
    let along = b - a;
    let line = LineCurve::new(Axis {
        location: a,
        direction: Direction::new(along, tol).unwrap(),
    });
    let line = make_edge(&mut model, Curve::from(line), (0.0, along.magnitude()), tol)
        .unwrap()
        .shape;
    let start = ogeom_core::clock::Instant::now();
    let built = split_face(
        &mut model,
        &face,
        &face,
        std::slice::from_ref(&line),
        Projection::AlongNormals,
        tol,
    )
    .unwrap();
    let took = start.elapsed().as_secs_f64();
    let cut = built.history.generated(&line)[0].clone();
    let data = model.node(&cut).unwrap().data().as_edge().unwrap().clone();
    let Some(EdgeRepr::Curve3d { curve, range, .. }) = data.curve3d().cloned() else {
        panic!("the cut edge has a curve");
    };
    let Some(EdgeRepr::PCurve { curve: trace, .. }) = data
        .representations
        .iter()
        .find(|r| matches!(r, EdgeRepr::PCurve { .. }))
        .cloned()
    else {
        panic!("the cut edge has a trace");
    };
    let (Curve::BSpline(curve), ogeom_geom::PlanarCurve::BSpline(trace)) = (
        model.geometry().curve(curve).unwrap().clone(),
        model.geometry().pcurve(trace).unwrap().clone(),
    ) else {
        panic!("the cut edge is fitted");
    };
    let points = (0..=64)
        .map(|k| {
            let t = (range.1 - range.0).mul_add(f64::from(k) / 64.0, range.0);
            let p = curve.point_at(t, tol).unwrap();
            let p = Point::new(p.x * mm_per_unit, p.y * mm_per_unit, p.z * mm_per_unit);
            (p, trace.point_at(t, tol).unwrap())
        })
        .collect();
    let controls = (curve.control_points().len(), trace.control_points().len());
    (Cut { controls, points }, took)
}

// Before the projection's fit weighed a chart parameter as a millimetre in
// every unit, the cut in metres held the patch's parameters a thousand
// times finer than in millimetres, and fitted a control to each of its 97
// samples where millimetres fits 44.

#[test]
fn a_projected_cut_is_the_same_in_metres_as_in_millimetres() {
    // Timed alternately and the fastest of each kept, so a busy machine
    // slows both alike.
    let (mut mm, mut m) = (f64::MAX, f64::MAX);
    let mut cuts = None;
    for _ in 0..5 {
        let (in_mm, took_mm) = bump_cut_in(1.0);
        let (in_m, took_m) = bump_cut_in(1e3);
        (mm, m) = (mm.min(took_mm), m.min(took_m));
        cuts = Some((in_mm, in_m));
    }
    let (in_mm, in_m) = cuts.unwrap();
    assert_eq!(in_m.controls, in_mm.controls);
    // Both fits are held to the confusion, 1e-7 mm in space and 1e-7 in
    // the patch's parameters, which weigh a millimetre each.
    for ((p, uv), (q, st)) in in_mm.points.iter().zip(&in_m.points) {
        assert!(p.distance(*q) <= 1e-7, "{p:?} against {q:?}");
        assert!(uv.distance(*st) <= 1e-7, "{uv:?} against {st:?}");
    }
    assert!(
        m <= 2.0 * mm,
        "{m} s in metres against {mm} s in millimetres"
    );
}

/// A drum of radius 10 and height 20 on the z axis, and its wall.
fn tall_drum(model: &mut Model) -> (Shape, Shape) {
    let drum = ogeom_algo::make_cylinder(model, Frame::WORLD, 10.0, 20.0, T)
        .unwrap()
        .shape;
    let wall = faces(model, &drum)
        .into_iter()
        .find(|f| {
            let data = model.node(f).unwrap().data().as_face().unwrap();
            matches!(
                model.geometry().surface(data.surface),
                Some(SurfaceGeometry::Cylinder(_))
            )
        })
        .unwrap();
    (drum, wall)
}

/// The rectangle `x` in `[-3, 3]`, `z` from 8 to `top`, in the plane
/// `y = -15`.
fn window(model: &mut Model, top: f64) -> Shape {
    let p = |x: f64, z: f64| Point::new(x, -15.0, z);
    make_polygon(
        model,
        &[p(-3.0, 8.0), p(3.0, 8.0), p(3.0, top), p(-3.0, top)],
        true,
        T,
    )
    .unwrap()
    .shape
}

/// A closed loop dropped along Y onto a drum's wall and running on past
/// its rim bounds the piece of the wall between its bottom and the rim, as
/// one wholly on the wall bounds the piece it encloses: what lands past the
/// surface's height bounds nothing on the face. The piece's area is the
/// arc `2 asin(3/10)` of radius 10 times its height, measured by
/// quadrature.
#[test]
fn a_loop_run_past_a_drums_rim_bounds_the_piece_below_the_rim() {
    let arc = 2.0 * (0.3_f64).asin() * 10.0;
    for (top, height) in [(30.0, 12.0), (12.0, 4.0)] {
        let mut model = Model::new();
        let (drum, wall) = tall_drum(&mut model);
        let outline = window(&mut model, top);
        let split = split_face_with(
            &mut model,
            &drum,
            &wall,
            &[outline],
            Projection::Along(Direction::Y),
            skipping(),
            T,
        )
        .unwrap();
        assert_eq!(split.pieces.len(), 2, "up to {top}");
        let inside: Vec<_> = split.pieces.iter().filter(|o| o.inside_of == [0]).collect();
        assert_eq!(inside.len(), 1, "up to {top}: {:?}", split.pieces);
        let piece = &inside[0].piece;
        let a = area(&model, piece);
        let want = arc * height;
        assert!(
            (a - want).abs() <= want * 1e-5,
            "up to {top}: {a} against {want}"
        );
        assert!(holds(
            &model,
            piece,
            Point::new(0.0, -10.0, 8.0 + height / 2.0)
        ));
        let rest = split
            .pieces
            .iter()
            .find(|o| o.inside_of.is_empty())
            .unwrap();
        assert!(holds(&model, &rest.piece, Point::new(0.0, 10.0, 10.0)));
    }
}

/// The same past the edge of a box's top, a plane: the piece inside the
/// loop is listed inside it.
#[test]
fn a_loop_run_past_a_blocks_edge_bounds_the_piece_inside_the_edge() {
    let mut model = Model::new();
    let (block, top) = block_top(&mut model);
    let p = |x: f64, y: f64| Point::new(x, y, 12.0);
    let outline = make_polygon(
        &mut model,
        &[p(5.0, 3.0), p(15.0, 3.0), p(15.0, 7.0), p(5.0, 7.0)],
        true,
        T,
    )
    .unwrap()
    .shape;
    let split = split_face_with(
        &mut model,
        &block,
        &top,
        &[outline],
        Projection::Along(Direction::Z),
        skipping(),
        T,
    )
    .unwrap();
    let inside: Vec<_> = split.pieces.iter().filter(|o| o.inside_of == [0]).collect();
    assert_eq!(inside.len(), 1, "{:?}", split.pieces);
    let a = area(&model, &inside[0].piece);
    assert!((a - 20.0).abs() <= 1e-6, "{a}");
}

/// A 48-gon of radius 2 about `centre` in the plane `y = centre.y`.
fn ring48(model: &mut Model, centre: Point) -> Shape {
    let points: Vec<Point> = (0..48)
        .map(|k| {
            let (s, c) = (f64::from(k) * TAU / 48.0).sin_cos();
            Point::new(
                2.0f64.mul_add(c, centre.x),
                centre.y,
                2.0f64.mul_add(s, centre.z),
            )
        })
        .collect();
    make_polygon(model, &points, true, T).unwrap().shape
}

/// The drum's wall, an 8 × 6 rectangle and a 48-gon dropped onto it along
/// Y, a 48-gon beside the drum and one above it.
fn wall_scene(model: &mut Model) -> (Shape, Shape, Vec<Shape>) {
    let (drum, wall) = tall_drum(model);
    let p = |x: f64, z: f64| Point::new(x, -15.0, z);
    let rectangle = make_polygon(
        model,
        &[p(-7.0, 2.0), p(1.0, 2.0), p(1.0, 8.0), p(-7.0, 8.0)],
        true,
        T,
    )
    .unwrap()
    .shape;
    let on = ring48(model, Point::new(4.0, -15.0, 14.0));
    let beside = ring48(model, Point::new(40.0, -15.0, 10.0));
    let above = ring48(model, Point::new(0.0, -15.0, 60.0));
    (drum, wall, vec![rectangle, on, beside, above])
}

/// Curves beside a drum and above it miss it and are listed so, and the
/// split is the one the two landing curves make alone: the same pieces,
/// each the same area and inside the same curve.
#[test]
fn curves_beside_and_above_a_drum_miss_and_change_nothing() {
    let mut model = Model::new();
    let (drum, wall, curves) = wall_scene(&mut model);
    let along = Projection::Along(Direction::Y);
    let all = split_face_with(&mut model, &drum, &wall, &curves, along, skipping(), T).unwrap();
    assert_eq!(all.missed, [2, 3]);
    let landing = split_face_with(
        &mut model,
        &drum,
        &wall,
        &curves[..2],
        along,
        SplitOptions::default(),
        T,
    )
    .unwrap();
    let measured = |split: &ogeom_heal::Split, model: &Model| {
        let mut out: Vec<(Vec<usize>, f64)> = split
            .pieces
            .iter()
            .map(|o| (o.inside_of.clone(), area(model, &o.piece)))
            .collect();
        out.sort_by(|a, b| a.0.cmp(&b.0));
        out
    };
    let (a, b) = (measured(&all, &model), measured(&landing, &model));
    assert_eq!(a.len(), 3, "{a:?}");
    for ((ia, aa), (ib, ab)) in a.iter().zip(&b) {
        assert_eq!(ia, ib);
        assert!((aa - ab).abs() <= 1e-9 * ab, "{aa} against {ab}");
    }
}

/// Skipping the misses costs about what splitting along the landing
/// curves alone does: a curve whose box, swept along the projection,
/// misses the surface's box is never projected. The acceptance is 1.2
/// times; the bound leaves room for a loaded machine.
#[test]
#[ignore = "heavy: a timing comparison of repeated splits"]
fn skipping_curves_that_miss_costs_about_nothing() {
    let along = Projection::Along(Direction::Y);
    let (mut with_misses, mut landing_only) = (f64::INFINITY, f64::INFINITY);
    for _ in 0..5 {
        let mut model = Model::new();
        let (drum, wall, curves) = wall_scene(&mut model);
        let started = ogeom_core::clock::Instant::now();
        split_face_with(&mut model, &drum, &wall, &curves, along, skipping(), T).unwrap();
        with_misses = with_misses.min(started.elapsed().as_secs_f64());

        let mut model = Model::new();
        let (drum, wall, curves) = wall_scene(&mut model);
        let started = ogeom_core::clock::Instant::now();
        split_face(&mut model, &drum, &wall, &curves[..2], along, T).unwrap();
        landing_only = landing_only.min(started.elapsed().as_secs_f64());
    }
    eprintln!("with misses {with_misses:.4} s, landing only {landing_only:.4} s");
    assert!(
        with_misses <= 2.0 * landing_only,
        "with misses {with_misses} s, landing only {landing_only} s"
    );
}
