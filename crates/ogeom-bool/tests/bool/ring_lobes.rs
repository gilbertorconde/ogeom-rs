//! A face whose boundary makes a narrow lobe over a short stretch of one
//! edge's parameter: a spline that leaves its line and comes back between
//! two of the points an even or a bisected reading would take.
//! Classification, the boolean, the mesh and the mass properties each have
//! to see the lobe; each answer is checked against the lobe's closed form.

#![allow(clippy::unwrap_used)]

use ogeom_algo::Containment;
use ogeom_core::{Tolerance, Tolerances};
use ogeom_geom::{
    BSpline2d, BSplineCurve, BSplineSurface, Curve, CurveOnSurface, CylinderSurface, Offset2d,
    PlanarCurve, PlaneSurface, SphereSurface, Surface as _, SurfaceGeometry, Trimmed2d,
};
use ogeom_math::{
    ControlGrid, Cylinder, Direction, Frame, KnotVector, Plane, Point, Point2, Sphere, Vector,
};
use ogeom_topo::{EdgeData, EdgeRepr, Filter, Location, Model, Shape, ShapeType, VertexData};

const T: Tolerances = Tolerances::millimetres();

/// The knot vector of a clamped spline of `degree` with these interior
/// knots over `[0, 1]`.
fn clamped(degree: usize, interior: &[f64]) -> KnotVector {
    let mut knots = vec![0.0; degree + 1];
    knots.extend_from_slice(interior);
    knots.extend(std::iter::repeat_n(1.0, degree + 1));
    KnotVector::new(knots, degree).unwrap()
}

/// A degree-1 spline through `points`, the `i`-th at `knots[i]`.
fn polyline(points: &[Point2], knots: &[f64]) -> PlanarCurve {
    let interior = &knots[1..knots.len() - 1];
    BSpline2d::new(clamped(1, interior), points.to_vec(), T)
        .unwrap()
        .into()
}

/// How an edge's chart curve is stated.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Chart {
    /// The spline itself.
    Plain,
    /// The spline inside a trim of itself.
    Trimmed,
}

/// A face on `surface` bounded by the chart loops `loops`, each edge a
/// chart curve over `[0, 1]`. On a plane a degree-1 chart spline is the
/// same spline in space; any other edge is its chart curve on the surface.
fn face_of(model: &mut Model, surface: &SurfaceGeometry, loops: &[Vec<PlanarCurve>]) -> Shape {
    use ogeom_geom::Curve2d as _;
    let lift = |p: Point2| surface.point_at(p.x, p.y, T).unwrap();
    let id = model.geometry_mut().add_surface(surface.clone());
    let mut wires = Vec::new();
    for edges in loops {
        let corners: Vec<Shape> = edges
            .iter()
            .map(|c| model.add_vertex(VertexData::new(lift(c.point_at(0.0, T).unwrap()))))
            .collect();
        let mut shapes = Vec::new();
        for (i, pcurve) in edges.iter().enumerate() {
            let flat_polyline = match (surface, pcurve) {
                (SurfaceGeometry::Plane(_), PlanarCurve::BSpline(s)) => {
                    (s.knots().degree() == 1).then_some(s)
                }
                _ => None,
            };
            let curve: Curve = match flat_polyline {
                Some(s) => {
                    let lifted: Vec<Point> =
                        s.control_points().iter().map(|w| lift(w.point())).collect();
                    BSplineCurve::new(s.knots().clone(), lifted, T)
                        .unwrap()
                        .into()
                }
                None => Curve::OnSurface(Box::new(CurveOnSurface::new(
                    pcurve.clone(),
                    surface.clone(),
                ))),
            };
            let mut data = EdgeData::new();
            data.tolerance = Tolerance::new(2e-4).unwrap();
            let curve = model.geometry_mut().add_curve(curve);
            let pcurve = model.geometry_mut().add_pcurve(pcurve.clone());
            data.representations.push(EdgeRepr::Curve3d {
                curve,
                location: Location::identity(),
                range: (0.0, 1.0),
            });
            data.representations.push(EdgeRepr::PCurve {
                curve: pcurve,
                surface: id,
                location: Location::identity(),
                range: (0.0, 1.0),
            });
            let ends = [corners[i].clone(), corners[(i + 1) % corners.len()].clone()];
            shapes.push(model.add_edge(data, &ends).unwrap());
        }
        wires.push(ogeom_algo::make_wire(model, &shapes, T).unwrap().shape);
    }
    ogeom_algo::make_face_on(model, id, &wires, T)
        .unwrap()
        .shape
}

/// The chart square [0.2, 0.8] x [-0.3, 0.3], walked anticlockwise, its
/// left side `left` (from (0.2, 0.3) down to (0.2, -0.3)).
fn square_with(left: PlanarCurve) -> Vec<PlanarCurve> {
    let p = Point2::new;
    let side = |a: Point2, b: Point2| polyline(&[a, b], &[0.0, 1.0]);
    vec![
        side(p(0.2, -0.3), p(0.8, -0.3)),
        side(p(0.8, -0.3), p(0.8, 0.3)),
        side(p(0.8, 0.3), p(0.2, 0.3)),
        left,
    ]
}

/// The issue's left side: down to (0.2, 0.15), out along v = 0.15 by
/// `depth`, down to v = -0.15, back to u = 0.2 and down to the corner, the
/// lobe over `lobe` of its parameter. A `depth` of 0.5 is the issue's
/// lobe, out to u = -0.3.
fn lobed_side(lobe: (f64, f64), depth: f64, chart: Chart) -> PlanarCurve {
    let p = Point2::new;
    let third = (lobe.1 - lobe.0) / 3.0;
    let tip = 0.2 - depth;
    let spline = polyline(
        &[
            p(0.2, 0.3),
            p(0.2, 0.15),
            p(tip, 0.15),
            p(tip, -0.15),
            p(0.2, -0.15),
            p(0.2, -0.3),
        ],
        &[
            0.0,
            lobe.0,
            lobe.0 + third,
            lobe.0 + 2.0 * third,
            lobe.1,
            1.0,
        ],
    );
    match chart {
        Chart::Plain => spline,
        Chart::Trimmed => Trimmed2d::new(spline, 0.0, 1.0, T).unwrap().into(),
    }
}

/// The lobed square's chart area: the square's 0.36 and the lobe's
/// 0.5 x 0.3.
const CHART_AREA: f64 = 0.36 + 0.15;

const LOBES: [(f64, f64); 3] = [(0.6, 0.62), (0.51, 0.52), (0.4, 0.6)];

fn ball() -> SurfaceGeometry {
    SphereSurface::new(Sphere::new(Frame::WORLD, 10.0, T).unwrap()).into()
}

fn drum() -> SurfaceGeometry {
    CylinderSurface::new(Cylinder::new(Frame::WORLD, 5.0, T).unwrap(), (-10.0, 10.0))
        .unwrap()
        .into()
}

fn flat() -> SurfaceGeometry {
    PlaneSurface::new(Plane::new(Frame::WORLD)).into()
}

/// The flat bilinear patch `(2u, 3v, 0)` over `[-1, 1]^2`: six times the
/// chart's area in space.
fn patch() -> SurfaceGeometry {
    let k = KnotVector::new(vec![-1.0, -1.0, 1.0, 1.0], 1).unwrap();
    let grid = ControlGrid::new(
        vec![
            Point::new(-2.0, -3.0, 0.0),
            Point::new(-2.0, 3.0, 0.0),
            Point::new(2.0, -3.0, 0.0),
            Point::new(2.0, 3.0, 0.0),
        ],
        2,
        2,
    )
    .unwrap();
    BSplineSurface::new(k.clone(), k, &grid, T).unwrap().into()
}

/// The lobed square's area on the ball of radius 10: `R^2` times
/// `du (sin v1 - sin v0)` over the square and over the lobe.
fn ball_area() -> f64 {
    100.0 * (0.6 * 2.0 * 0.3_f64.sin() + 0.5 * 2.0 * 0.15_f64.sin())
}

/// The chord the meshes below are drawn to.
const FINE: f64 = 1e-3;

fn fine() -> ogeom_mesh::Deflection {
    ogeom_mesh::Deflection {
        chord: FINE,
        ..ogeom_mesh::Deflection::default()
    }
}

/// The area of the face's mesh, drawn to the chord [`FINE`].
fn mesh_area(model: &Model, face: &Shape) -> f64 {
    let mesh = ogeom_mesh::triangulate_face(model, face, fine(), T).unwrap();
    mesh.triangles
        .iter()
        .map(|t| {
            let [a, b, c] = t.map(|i| mesh.positions[i as usize]);
            (b - a).cross(c - a).magnitude() * 0.5
        })
        .sum()
}

/// Each surface with the area the lobed square covers on it.
fn cases() -> Vec<(&'static str, SurfaceGeometry, f64)> {
    vec![
        ("ball", ball(), ball_area()),
        ("drum", drum(), 5.0 * CHART_AREA),
        ("plane", flat(), CHART_AREA),
        ("patch", patch(), 6.0 * CHART_AREA),
    ]
}

/// (0, 0) in the chart is inside the lobe, (0.5, 0) inside the square and
/// (-0.5, 0) past the lobe's tip: on the ball and the drum the lobe runs
/// across u = 0, where the chart's period joins.
const PROBES: [((f64, f64), Containment); 3] = [
    ((0.0, 0.0), Containment::In),
    ((0.5, 0.0), Containment::In),
    ((-0.5, 0.0), Containment::Out),
];

/// Where the chart point `(u, v)` of `surface` stands against `face`,
/// read to the chord [`FINE`]: a point nearer a chord than that is
/// undecided, and the lobes here are a few tenths across.
fn probe(
    model: &Model,
    face: &Shape,
    surface: &SurfaceGeometry,
    (u, v): (f64, f64),
) -> Containment {
    let at = surface.point_at(u, v, T).unwrap();
    ogeom_algo::classify_on_face(model, face, at, fine(), T).unwrap()
}

#[test]
fn a_point_in_a_narrow_lobe_is_inside_the_face() {
    for (name, surface, _) in cases() {
        for lobe in LOBES {
            for chart in [Chart::Plain, Chart::Trimmed] {
                let mut model = Model::new();
                let left = lobed_side(lobe, 0.5, chart);
                let face = face_of(&mut model, &surface, &[square_with(left)]);
                let check = ogeom_algo::check(&model, &face, T).unwrap();
                assert!(check.is_valid(), "{name} {lobe:?} {chart:?}: {check}");
                for (at, want) in PROBES {
                    let got = probe(&model, &face, &surface, at);
                    assert_eq!(got, want, "{name} {lobe:?} {chart:?} at {at:?}");
                }
            }
        }
    }
}

/// Every triangle stands within the chord of the surface and the mesh's
/// rim within it of the trim, so the mesh's area is off by at most the
/// chord times the rim's length, plus twice the chord over the radius of
/// the area on the ball and the drum: under half a percent here. The lobe
/// alone is over a quarter of each face.
#[test]
fn the_mesh_of_a_face_with_a_narrow_lobe_covers_the_lobe() {
    for (name, surface, want) in cases() {
        for lobe in LOBES {
            let mut model = Model::new();
            let face = face_of(
                &mut model,
                &surface,
                &[square_with(lobed_side(lobe, 0.5, Chart::Plain))],
            );
            let area = mesh_area(&model, &face);
            assert!(
                (area - want).abs() < 5e-3 * want,
                "{name} {lobe:?}: mesh area {area} against {want}"
            );
        }
    }
}

/// The box `[9.95, 10.95] x [-1, 1] x [-1, 1]` cuts the ball of radius
/// 10 in the cap past x = 9.95, which lies inside the lobe: a cap of
/// height 0.05, area `2 pi R h = pi`.
#[test]
fn a_box_over_a_narrow_lobe_of_a_ball_face_keeps_the_cap_inside_it() {
    for lobe in LOBES {
        let mut model = Model::new();
        let face = face_of(
            &mut model,
            &ball(),
            &[square_with(lobed_side(lobe, 0.5, Chart::Plain))],
        );
        let corner =
            Frame::new(Point::new(9.95, -1.0, -1.0), Direction::Z, Direction::X, T).unwrap();
        let block = ogeom_algo::make_box(&mut model, corner, (1.0, 2.0, 2.0), T)
            .unwrap()
            .shape;
        let common = ogeom_bool::common(&mut model, &face, &block, T)
            .unwrap()
            .shape;
        let faces = ogeom_topo::explore(&model, &common, Filter::OfType(ShapeType::Face)).unwrap();
        assert!(!faces.is_empty(), "{lobe:?}: the common lost the lobe");
        let area =
            ogeom_algo::surface_properties(&model, &common, ogeom_mesh::Deflection::default(), T)
                .unwrap()
                .mass;
        let want = core::f64::consts::PI;
        assert!(
            (area - want).abs() < 1e-6 * want,
            "{lobe:?}: cap area {area} against {want}"
        );
    }
}

/// The plane's lobed square cut by the box over the middle of the lobe,
/// `[-0.25, 0.1] x [-0.1, 0.1]`: that rectangle, area 0.07.
#[test]
fn a_box_over_a_narrow_lobe_of_a_plane_face_keeps_the_lobe() {
    for lobe in LOBES {
        let mut model = Model::new();
        let face = face_of(
            &mut model,
            &flat(),
            &[square_with(lobed_side(lobe, 0.5, Chart::Plain))],
        );
        let corner =
            Frame::new(Point::new(-0.25, -0.1, -1.0), Direction::Z, Direction::X, T).unwrap();
        let block = ogeom_algo::make_box(&mut model, corner, (0.35, 0.2, 2.0), T)
            .unwrap()
            .shape;
        let common = ogeom_bool::common(&mut model, &face, &block, T)
            .unwrap()
            .shape;
        let area =
            ogeom_algo::surface_properties(&model, &common, ogeom_mesh::Deflection::default(), T)
                .unwrap()
                .mass;
        assert!(
            (area - 0.07).abs() < 1e-9,
            "{lobe:?}: common area {area} against 0.07"
        );
    }
}

/// A prism of height 2 over the lobed plane square: volume `2 * 0.51`,
/// read from its mass properties and from its mesh.
#[test]
fn a_prism_over_a_face_with_a_narrow_lobe_holds_the_lobe() {
    for lobe in LOBES {
        let mut model = Model::new();
        let face = face_of(
            &mut model,
            &flat(),
            &[square_with(lobed_side(lobe, 0.5, Chart::Plain))],
        );
        let solid = ogeom_algo::make_prism(&mut model, &face, Vector::new(0.0, 0.0, 2.0), T)
            .unwrap()
            .shape;
        let want = 2.0 * CHART_AREA;
        let exact =
            ogeom_algo::volume_properties(&model, &solid, ogeom_mesh::Deflection::default(), T)
                .unwrap()
                .mass;
        assert!(
            (exact - want).abs() < 1e-9,
            "{lobe:?}: volume {exact} against {want}"
        );
        let meshed =
            ogeom_mesh::triangulate(&model, &solid, ogeom_mesh::Deflection::default(), T).unwrap();
        assert!(meshed.is_closed(), "{lobe:?}: the prism's mesh is open");
        let mut volume = 0.0;
        for t in &meshed.triangles {
            let [a, b, c] = t.map(|i| meshed.positions[i as usize].to_vector());
            volume += a.dot(b.cross(c)) / 6.0;
        }
        assert!(
            (volume - want).abs() < 1e-9,
            "{lobe:?}: mesh volume {volume} against {want}"
        );
    }
}

/// The lobed square as a hole in the chart square [-1, 1] x [-1, 1]: a
/// point in the hole's lobe is outside the face, and the face's area is
/// the outer square's 4 less the lobed square's, its lobe 0.15 of it.
#[test]
fn a_narrow_lobe_of_a_hole_is_out_of_the_face() {
    use ogeom_geom::Reversible as _;
    let p = Point2::new;
    let side = |a: Point2, b: Point2| polyline(&[a, b], &[0.0, 1.0]);
    let outer = vec![
        side(p(-1.0, -1.0), p(1.0, -1.0)),
        side(p(1.0, -1.0), p(1.0, 1.0)),
        side(p(1.0, 1.0), p(-1.0, 1.0)),
        side(p(-1.0, 1.0), p(-1.0, -1.0)),
    ];
    for lobe in LOBES {
        // The hole walked clockwise: each side reversed, in reverse order.
        let hole: Vec<PlanarCurve> = square_with(lobed_side(lobe, 0.5, Chart::Plain))
            .into_iter()
            .rev()
            .map(|c| c.reversed())
            .collect();
        for (name, surface, scale) in [("plane", flat(), 1.0), ("patch", patch(), 6.0)] {
            let mut model = Model::new();
            let face = face_of(&mut model, &surface, &[outer.clone(), hole.clone()]);
            for (at, want) in [
                ((0.0, 0.0), Containment::Out),
                ((0.5, 0.0), Containment::Out),
                ((-0.5, 0.0), Containment::In),
                ((0.9, 0.0), Containment::In),
            ] {
                let got = probe(&model, &face, &surface, at);
                assert_eq!(got, want, "{name} {lobe:?} at {at:?}");
            }
            let want = scale * (4.0 - CHART_AREA);
            let area = mesh_area(&model, &face);
            assert!(
                (area - want).abs() < 1e-6 * want,
                "{name} {lobe:?}: area {area} against {want}"
            );
        }
    }
}

/// The lobe drawn as the offset by 0.01 of a quadratic spline whose
/// control polygon makes the lobe over [0.6, 0.62]: the offset still
/// reaches past u = -0.28 and stands more than 0.1 from (0, 0).
#[test]
fn a_narrow_lobe_of_an_offset_chart_curve_is_inside_the_face() {
    let p = Point2::new;
    let basis: PlanarCurve = BSpline2d::new(
        clamped(2, &[0.6, 0.605, 0.61, 0.615, 0.62]),
        vec![
            p(0.19, 0.3),
            p(0.19, 0.2),
            p(0.19, 0.15),
            p(-0.31, 0.15),
            p(-0.31, -0.15),
            p(0.19, -0.15),
            p(0.19, -0.2),
            p(0.19, -0.3),
        ],
        T,
    )
    .unwrap()
    .into();
    let left = PlanarCurve::Offset(Box::new(Offset2d::new(basis, 0.01).unwrap()));
    for (name, surface) in [("plane", flat()), ("drum", drum())] {
        let mut model = Model::new();
        let face = face_of(&mut model, &surface, &[square_with(left.clone())]);
        for (at, want) in [
            ((0.0, 0.0), Containment::In),
            ((-0.2, 0.0), Containment::In),
            ((-0.5, 0.0), Containment::Out),
        ] {
            let got = probe(&model, &face, &surface, at);
            assert_eq!(got, want, "{name} at {at:?}");
        }
    }
}

/// A lobe a nanometre deep, under the confusion distance: no point lies
/// in it farther than the tolerance from the boundary, so the lobe may be
/// read as the boundary itself. A point in it is on the boundary, and the
/// face's area is the square's to within the lobe's own area.
#[test]
fn a_lobe_under_the_tolerance_may_be_read_as_boundary() {
    let mut model = Model::new();
    let surface = flat();
    let face = face_of(
        &mut model,
        &surface,
        &[square_with(lobed_side((0.6, 0.62), 1e-9, Chart::Plain))],
    );
    let got = probe(&model, &face, &surface, (0.2 - 5e-10, 0.0));
    assert_eq!(got, Containment::On);
    let area = mesh_area(&model, &face);
    assert!((area - 0.36).abs() < 1e-9, "area {area}");
}

/// A round hole of radius 10 through a plate, classified at a chord of
/// 1e-7. The hole's ring takes some 22,000 chords to hold its circle to
/// that chord, against a mesh's ceiling of 4096; a ring stopped at the
/// ceiling sags up to 3e-6 inside the circle, and a point a micron inside
/// the hole would stand outside the ring and off its band, on the plate.
/// Each point a micron in from the circle is out of the face, and each a
/// micron out from it is in.
#[test]
fn a_point_just_inside_a_wide_hole_is_out_of_the_plate_at_a_fine_chord() {
    let mut m = Model::new();
    let corner = Frame::new(Point::new(-15.0, -15.0, 0.0), Direction::Z, Direction::X, T).unwrap();
    let plate = ogeom_algo::make_box(&mut m, corner, (30.0, 30.0, 2.0), T)
        .unwrap()
        .shape;
    let axis = Frame::new(Point::new(0.0, 0.0, -1.0), Direction::Z, Direction::X, T).unwrap();
    let drill = ogeom_algo::make_cylinder(&mut m, axis, 10.0, 4.0, T)
        .unwrap()
        .shape;
    let cut = ogeom_bool::cut(&mut m, &plate, &drill, T).unwrap().shape;
    let corner_of_top = Point::new(12.0, 12.0, 2.0);
    let top = ogeom_topo::explore_unique(&m, &cut, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| {
            ogeom_algo::classify_on_face(&m, f, corner_of_top, ogeom_mesh::Deflection::default(), T)
                .unwrap()
                == Containment::In
        })
        .unwrap();
    let chord = ogeom_mesh::Deflection {
        chord: T.confusion(),
        ..ogeom_mesh::Deflection::default()
    };
    for k in 0..64 {
        let turn = std::f64::consts::TAU * (f64::from(k) + 0.5) / 64.0;
        for (radius, want) in [
            (10.0 - 1e-6, Containment::Out),
            (10.0 + 1e-6, Containment::In),
        ] {
            let at = Point::new(radius * turn.cos(), radius * turn.sin(), 2.0);
            let got = ogeom_algo::classify_on_face(&m, &top, at, chord, T).unwrap();
            assert_eq!(got, want, "at radius {radius}, turn {turn}");
        }
    }
}

/// The plane z = 0 as a degree-1 patch whose chart runs ten times as fast
/// below u = 0.19: `x = u` above, `0.19 - 10 (0.19 - u)` below, `y = v`.
/// The lobed square's left side stands at u = 0.2, in the slow part, and a
/// lobe 0.09 deep reaches u = 0.11, x = -0.61, in the fast part.
fn stretched() -> SurfaceGeometry {
    let ku = KnotVector::new(vec![0.0, 0.0, 0.19, 1.0, 1.0], 1).unwrap();
    let kv = KnotVector::new(vec![-1.0, -1.0, 1.0, 1.0], 1).unwrap();
    let grid = ControlGrid::new(
        vec![
            Point::new(-1.71, -1.0, 0.0),
            Point::new(-1.71, 1.0, 0.0),
            Point::new(0.19, -1.0, 0.0),
            Point::new(0.19, 1.0, 0.0),
            Point::new(1.0, -1.0, 0.0),
            Point::new(1.0, 1.0, 0.0),
        ],
        3,
        2,
    )
    .unwrap();
    BSplineSurface::new(ku, kv, &grid, T).unwrap().into()
}

/// The lobed square on [`stretched`]: in space the square
/// [0.2, 0.8] x [-0.3, 0.3] and the lobe [-0.61, 0.2] x [-0.15, 0.15],
/// area 0.36 + 0.243. A reading of the surface's tangents at the ring's
/// samples, all in the slow part, sees a lobe a tenth as deep as it is.
#[test]
fn a_lobe_where_the_chart_runs_fast_is_held_by_the_surfaces_tangent_bounds() {
    let surface = stretched();
    let mut model = Model::new();
    let face = face_of(
        &mut model,
        &surface,
        &[square_with(lobed_side((0.6, 0.62), 0.09, Chart::Plain))],
    );
    let at = Point::new(-0.25, 0.0, 0.0);
    for deflection in [ogeom_mesh::Deflection::default(), fine()] {
        let got = ogeom_algo::classify_on_face(&model, &face, at, deflection, T).unwrap();
        assert_eq!(got, Containment::In, "at {deflection:?}");
    }
    let want = 0.36 + 0.81 * 0.3;
    let area = mesh_area(&model, &face);
    assert!(
        (area - want).abs() < 1e-9,
        "mesh area {area} against {want}"
    );
    // The box [-0.448, -0.124] x [-0.1, 0.1] over the lobe's middle.
    let corner = Frame::new(
        Point::new(-0.448, -0.1, -1.0),
        Direction::Z,
        Direction::X,
        T,
    )
    .unwrap();
    let block = ogeom_algo::make_box(&mut model, corner, (0.324, 0.2, 2.0), T)
        .unwrap()
        .shape;
    let common = ogeom_bool::common(&mut model, &face, &block, T)
        .unwrap()
        .shape;
    let area =
        ogeom_algo::surface_properties(&model, &common, ogeom_mesh::Deflection::default(), T)
            .unwrap()
            .mass;
    assert!(
        (area - 0.0648).abs() < 1e-9,
        "common area {area} against 0.0648"
    );
    let solid = ogeom_algo::make_prism(&mut model, &face, Vector::new(0.0, 0.0, 2.0), T)
        .unwrap()
        .shape;
    let volume =
        ogeom_algo::volume_properties(&model, &solid, ogeom_mesh::Deflection::default(), T)
            .unwrap()
            .mass;
    assert!(
        (volume - 2.0 * want).abs() < 1e-9,
        "volume {volume} against {}",
        2.0 * want
    );
    let inside = ogeom_algo::classify_in_solid(
        &model,
        &solid,
        Point::new(-0.25, 0.0, 1.0),
        ogeom_mesh::Deflection::default(),
        T,
    )
    .unwrap();
    assert_eq!(inside, Containment::In);
}

/// A smooth quadratic patch of the plane z = 0 whose chart speeds up
/// sixfold from u = 0.2 to u = 0: `x(u)` the spline through the control
/// abscissae -3, 0, 0.6 and 1 with a knot at 0.19, `y = v`. The lobe 0.08
/// deep reaches u = 0.12, and (0.16, 0) in the chart lies in it.
#[test]
fn a_lobe_where_a_smooth_chart_speeds_up_is_inside_the_face() {
    let ku = KnotVector::new(vec![0.0, 0.0, 0.0, 0.19, 1.0, 1.0, 1.0], 2).unwrap();
    let kv = KnotVector::new(vec![-1.0, -1.0, 1.0, 1.0], 1).unwrap();
    let mut poles = Vec::new();
    for x in [-3.0, 0.0, 0.6, 1.0] {
        poles.push(Point::new(x, -1.0, 0.0));
        poles.push(Point::new(x, 1.0, 0.0));
    }
    let surface: SurfaceGeometry =
        BSplineSurface::new(ku, kv, &ControlGrid::new(poles, 4, 2).unwrap(), T)
            .unwrap()
            .into();
    let mut model = Model::new();
    let face = face_of(
        &mut model,
        &surface,
        &[square_with(lobed_side((0.6, 0.62), 0.08, Chart::Plain))],
    );
    let at = surface.point_at(0.16, 0.0, T).unwrap();
    for deflection in [ogeom_mesh::Deflection::default(), fine()] {
        let got = ogeom_algo::classify_on_face(&model, &face, at, deflection, T).unwrap();
        assert_eq!(got, Containment::In, "at {deflection:?}");
    }
}

/// The square [0.2, 0.8] x [-0.3, 0.3] on the plane, its left side the
/// quadratic spline through (0.2, 0.3), (0.1, 0.1), (0.1, -0.1) and
/// (0.2, -0.3) with a knot at 0.5, its pcurve stated over `range`: the
/// spline's own, `trim`med to it where asked.
fn plate_with_left_over(range: (f64, f64), trim: bool) -> (Model, Shape) {
    let control = [(0.2, 0.3), (0.1, 0.1), (0.1, -0.1), (0.2, -0.3)];
    let knots = clamped(2, &[0.5]);
    let spline: PlanarCurve = BSpline2d::new(
        knots.clone(),
        control.iter().map(|&(x, y)| Point2::new(x, y)).collect(),
        T,
    )
    .unwrap()
    .into();
    let pcurve = if trim {
        Trimmed2d::new(spline, range.0, range.1, T).unwrap().into()
    } else {
        spline
    };
    let left: Curve = BSplineCurve::new(
        knots,
        control
            .iter()
            .map(|&(x, y)| Point::new(x, y, 0.0))
            .collect(),
        T,
    )
    .unwrap()
    .into();
    let mut model = Model::new();
    let surface = flat();
    let id = model.geometry_mut().add_surface(surface.clone());
    let p = Point2::new;
    let corners = [p(0.2, -0.3), p(0.8, -0.3), p(0.8, 0.3), p(0.2, 0.3)];
    let vertices: Vec<Shape> = corners
        .iter()
        .map(|c| model.add_vertex(VertexData::new(Point::new(c.x, c.y, 0.0))))
        .collect();
    let mut edges = Vec::new();
    for i in 0..4 {
        let (curve, pcurve, crange, prange) = if i == 3 {
            (left.clone(), pcurve.clone(), (0.0, 1.0), range)
        } else {
            let (a, b) = (corners[i], corners[i + 1]);
            let side = polyline(&[a, b], &[0.0, 1.0]);
            let lifted: Curve = BSplineCurve::new(
                clamped(1, &[]),
                vec![Point::new(a.x, a.y, 0.0), Point::new(b.x, b.y, 0.0)],
                T,
            )
            .unwrap()
            .into();
            (lifted, side, (0.0, 1.0), (0.0, 1.0))
        };
        let mut data = EdgeData::new();
        data.tolerance = Tolerance::new(2e-4).unwrap();
        let curve = model.geometry_mut().add_curve(curve);
        let pcurve = model.geometry_mut().add_pcurve(pcurve);
        data.representations.push(EdgeRepr::Curve3d {
            curve,
            location: Location::identity(),
            range: crange,
        });
        data.representations.push(EdgeRepr::PCurve {
            curve: pcurve,
            surface: id,
            location: Location::identity(),
            range: prange,
        });
        let ends = [vertices[i].clone(), vertices[(i + 1) % 4].clone()];
        edges.push(model.add_edge(data, &ends).unwrap());
    }
    let wire = ogeom_algo::make_wire(&mut model, &edges, T).unwrap().shape;
    let face = ogeom_algo::make_face_on(&mut model, id, &[wire], T)
        .unwrap()
        .shape;
    (model, face)
}

/// A pcurve stated over a range past its spline's knots by less than the
/// parametric confusion, at either end, plain or through a trim, is read
/// as its evaluation clamps it. The face is the square and the region
/// between the spline and the side x = 0.2: two parabolic segments on the
/// triangle (0.2, 0.3), (0.1, 0), (0.2, -0.3), each 2/3 of its control
/// triangle of area 0.005, so 0.36 + 0.03 + 2/3 * 0.01.
#[test]
fn a_pcurve_range_past_its_knots_by_rounding_is_read_as_evaluation_clamps_it() {
    let want = 0.36 + 0.03 + 0.01 * 2.0 / 3.0;
    for over in [1e-11, 5e-10] {
        for range in [(-over, 1.0), (0.0, 1.0 + over)] {
            for trim in [false, true] {
                let (model, face) = plate_with_left_over(range, trim);
                for deflection in [ogeom_mesh::Deflection::default(), fine()] {
                    let got = ogeom_algo::classify_on_face(
                        &model,
                        &face,
                        Point::new(0.5, 0.0, 0.0),
                        deflection,
                        T,
                    )
                    .unwrap();
                    assert_eq!(got, Containment::In, "{range:?} trim {trim}");
                }
                let area = mesh_area(&model, &face);
                assert!(
                    (area - want).abs() < 5e-3 * want,
                    "{range:?} trim {trim}: area {area} against {want}"
                );
            }
        }
    }
}

/// The lobed square on the drum of radius 5, its lobe across u = 0, cut
/// by the cube of side 0.12 about (5, 0, 0): the face's part inside is
/// the strip |u| <= asin(0.012), |v| <= 0.06, of area
/// `5 * 2 asin(0.012) * 0.12`. The cube stands inside the lobe alone, so
/// a box of the face drawn short of the lobe meets nothing of it.
#[test]
fn a_cube_over_a_lobe_across_a_drums_seam_keeps_the_lobe() {
    let want = 5.0 * 2.0 * 0.012_f64.asin() * 0.12;
    let mut model = Model::new();
    let face = face_of(
        &mut model,
        &drum(),
        &[square_with(lobed_side((0.6, 0.62), 0.5, Chart::Plain))],
    );
    let corner = Frame::new(
        Point::new(4.94, -0.06, -0.06),
        Direction::Z,
        Direction::X,
        T,
    )
    .unwrap();
    for swapped in [false, true] {
        let block = ogeom_algo::make_box(&mut model, corner, (0.12, 0.12, 0.12), T)
            .unwrap()
            .shape;
        let (a, b) = if swapped {
            (&block, &face)
        } else {
            (&face, &block)
        };
        let common = ogeom_bool::common(&mut model, a, b, T).unwrap().shape;
        let area =
            ogeom_algo::surface_properties(&model, &common, ogeom_mesh::Deflection::default(), T)
                .unwrap()
                .mass;
        assert!(
            (area - want).abs() < 1e-6 * want,
            "swapped {swapped}: common area {area} against {want}"
        );
    }
}

/// A wedge of a drum whose wall is a spline patch closing on itself in `u`
/// without repeating, its trim running across the patch's join: the walk
/// draws the wall's ring from `u` = 0.835 to 1.165 of the patch's [0, 1].
/// A point of the wall a little past the join is projected at `u` near
/// 0.05 and is the ring's at 1.05.
#[test]
fn a_wedge_whose_spline_wall_runs_across_its_join_holds_both_sides() {
    use ogeom_geom::Transformable as _;
    let mut model = Model::with_tolerances(T);
    let drum = ogeom_algo::make_cylinder(&mut model, Frame::WORLD, 2.0, 5.0, T)
        .unwrap()
        .shape;
    let block = ogeom_algo::make_box(
        &mut model,
        Frame::new(Point::new(-3.0, -3.0, -1.0), Direction::Z, Direction::X, T).unwrap(),
        (4.0, 6.0, 7.0),
        T,
    )
    .unwrap()
    .shape;
    let wedge = ogeom_bool::cut(&mut model, &drum, &block, T).unwrap().shape;
    let wedge = ogeom_algo::to_nurbs(&mut model, &wedge, T).unwrap().shape;
    // The conversion seats the wall in the middle of its patch. Turned a
    // half turn about the axis, the patch at `u` is the old one at
    // `u + 1/2` (its four quarter arcs span equal knots), so the wall's
    // pcurves move back by a half and its trim crosses the join.
    let mut walls = 0;
    for face in ogeom_topo::explore_unique(&model, &wedge, ShapeType::Face).unwrap() {
        let id = model.node(&face).unwrap().data().as_face().unwrap().surface;
        let patch = model.geometry().surface(id).unwrap().clone();
        if !patch.is_closed_u(T) {
            continue;
        }
        walls += 1;
        assert!(matches!(patch, SurfaceGeometry::BSpline(_)) && !patch.is_periodic_u());
        let axis = ogeom_math::Axis {
            location: Point::new(0.0, 0.0, 0.0),
            direction: Direction::Z,
        };
        let turned = patch
            .transformed(
                &ogeom_math::Transform::rotation(axis, core::f64::consts::PI),
                T,
            )
            .unwrap();
        for (u, v) in [(0.1, 0.3), (0.4, 0.6), (0.77, 0.2)] {
            let moved = turned.point_at(u, v, T).unwrap();
            assert!(moved.distance(patch.point_at(u + 0.5, v, T).unwrap()) < 1e-12);
        }
        *model.geometry_mut().surface_mut(id).unwrap() = turned;
        let back = ogeom_math::Transform2::translation(ogeom_math::Vector2::new(-0.5, 0.0));
        for edge in ogeom_topo::explore_unique(&model, &face, ShapeType::Edge).unwrap() {
            let repr = model.node(&edge).unwrap().data().as_edge().unwrap();
            let curves = match repr.pcurve_for(id, edge.location()).cloned() {
                Some(EdgeRepr::Seam {
                    forward, reversed, ..
                }) => vec![forward, reversed],
                Some(EdgeRepr::PCurve { curve, .. }) => vec![curve],
                _ => continue,
            };
            for curve in curves {
                let moved = model
                    .geometry()
                    .pcurve(curve)
                    .unwrap()
                    .transformed(&back, T)
                    .unwrap();
                *model.geometry_mut().pcurve_mut(curve).unwrap() = moved;
            }
        }
        let rings = ogeom_mesh::face_boundary_in_chart(&model, &face, fine(), T).unwrap();
        let (lo, hi) = rings
            .iter()
            .flatten()
            .fold((f64::MAX, f64::MIN), |(lo, hi), q| {
                (lo.min(q.x), hi.max(q.x))
            });
        assert!(
            lo < 1.0 && hi > 1.0 + 0.1,
            "the ring runs from {lo} to {hi}"
        );
        for a in [0.3f64, -0.3, 0.9, -0.9] {
            let on = Point::new(2.0 * a.cos(), 2.0 * a.sin(), 2.5);
            let read = ogeom_algo::classify_on_face(
                &model,
                &face,
                on,
                ogeom_mesh::Deflection::default(),
                T,
            )
            .unwrap();
            assert_eq!(read, Containment::In, "at angle {a}");
        }
        let off = Point::new(2.0 * 2.0f64.cos(), 2.0 * 2.0f64.sin(), 2.5);
        let read =
            ogeom_algo::classify_on_face(&model, &face, off, ogeom_mesh::Deflection::default(), T)
                .unwrap();
        assert_eq!(read, Containment::Out);
    }
    assert_eq!(walls, 1);
    for a in [0.3f64, -0.3] {
        let inside = Point::new(1.8 * a.cos(), 1.8 * a.sin(), 2.5);
        let read = ogeom_algo::classify_in_solid_exact(&model, &wedge, inside, T).unwrap();
        assert_eq!(read, Containment::In, "at angle {a}");
    }
    assert!(ogeom_algo::check(&model, &wedge, T).unwrap().is_valid());
}

/// A face on an offset of a cubic patch with knots at the quarters,
/// bounded by the chart square `[0.1, 0.9]^2` with a hole: a closed cubic
/// whose poles stand on the circle of radius 0.18 round (0.5, 0.5), so
/// the hole lies within that circle and holds (0.5, 0.5). Halving the
/// square's sides puts samples on the patch's knots at 0.5 and 0.75, a
/// rounding to either side: the boxes there end a rounding past a knot.
#[test]
fn a_face_on_an_offset_spline_patch_with_a_hole_classifies_and_meshes() {
    use ogeom_geom::OffsetSurface;
    let p = Point2::new;
    let mut poles = Vec::new();
    for i in 0..7 {
        for j in 0..7 {
            let (u, v) = (f64::from(i) / 6.0, f64::from(j) / 6.0);
            let z = 0.6 * (3.0 * u).sin() * (2.0 * v).cos() + 0.2 * f64::from((i * j) % 3);
            poles.push(Point::new(4.0 * u, 4.0 * v, z));
        }
    }
    let knots = clamped(3, &[0.25, 0.5, 0.75]);
    let grid = ControlGrid::new(poles, 7, 7).unwrap();
    let patch: SurfaceGeometry = BSplineSurface::new(knots.clone(), knots, &grid, T)
        .unwrap()
        .into();
    let surface = SurfaceGeometry::Offset(Box::new(OffsetSurface::new(patch, 0.5).unwrap()));
    let side = |a: Point2, b: Point2| polyline(&[a, b], &[0.0, 1.0]);
    let outer = vec![
        side(p(0.1, 0.1), p(0.9, 0.1)),
        side(p(0.9, 0.1), p(0.9, 0.9)),
        side(p(0.9, 0.9), p(0.1, 0.9)),
        side(p(0.1, 0.9), p(0.1, 0.1)),
    ];
    let mut ring: Vec<Point2> = (0..8)
        .map(|i| {
            let a = -f64::from(i) * core::f64::consts::FRAC_PI_4;
            p(0.18f64.mul_add(a.cos(), 0.5), 0.18f64.mul_add(a.sin(), 0.5))
        })
        .collect();
    ring.push(ring[0]);
    let hole: PlanarCurve = BSpline2d::new(
        clamped(3, &[1.0 / 6.0, 2.0 / 6.0, 0.5, 4.0 / 6.0, 5.0 / 6.0]),
        ring,
        T,
    )
    .unwrap()
    .into();
    let mut model = Model::new();
    let face = face_of(&mut model, &surface, &[outer, vec![hole]]);
    let check = ogeom_algo::check(&model, &face, T).unwrap();
    assert!(check.is_valid(), "{check}");
    for (at, want) in [
        ((0.2, 0.2), Containment::In),
        ((0.5, 0.75), Containment::In),
        ((0.5, 0.5), Containment::Out),
        ((0.95, 0.5), Containment::Out),
    ] {
        assert_eq!(probe(&model, &face, &surface, at), want, "at {at:?}");
    }
    let mesh = ogeom_mesh::triangulate_face(&model, &face, fine(), T).unwrap();
    assert!(!mesh.triangles.is_empty());
}
