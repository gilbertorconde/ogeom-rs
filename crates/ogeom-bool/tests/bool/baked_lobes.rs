//! A face with a narrow lobe in its trim, on every kind of surface, under
//! placements that scale, mirror, turn and move it: baked into world
//! space, as the boolean bakes every placed input, it keeps the lobe.
//! Each answer is checked against the lobe's closed form and against the
//! same face unbaked.

#![allow(clippy::unwrap_used)]

use core::f64::consts::{FRAC_PI_2, TAU};

use ogeom_algo::Containment;
use ogeom_core::{Tolerance, Tolerances};
use ogeom_geom::{
    BSpline2d, BSplineCurve, BSplineSurface, CircleCurve, ConeSurface, Curve, CurveOnSurface,
    CylinderSurface, ExtrusionSurface, LineCurve, OffsetSurface, PlanarCurve, PlaneSurface,
    RevolutionSurface, SphereSurface, Surface as _, SurfaceGeometry, TorusSurface, TrimmedSurface,
};
use ogeom_math::{
    Axis, Circle, Cone, ControlGrid, Cylinder, Direction, Frame, KnotVector, Plane, Point, Point2,
    Sphere, Torus, Transform, Vector,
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

/// A chart segment over `[0, 1]`.
fn side(a: (f64, f64), b: (f64, f64)) -> PlanarCurve {
    polyline(&[Point2::new(a.0, a.1), Point2::new(b.0, b.1)], &[0.0, 1.0])
}

/// The polyline through `points` that makes its lobe, the middle three
/// of its six points, over `(0.6, 0.62)` of its parameter: two of the
/// hundredths an even reading at fifty points would take.
fn lobed(points: [(f64, f64); 6]) -> PlanarCurve {
    let (a, b) = (0.6, 0.62);
    let third = (b - a) / 3.0;
    polyline(
        &points.map(|(u, v)| Point2::new(u, v)),
        &[0.0, a, a + third, a + 2.0 * third, b, 1.0],
    )
}

/// An edge of `surface` along the chart curve `pcurve` over `[0, 1]`: on
/// a plane a degree-1 spline in space through the lifted control points,
/// elsewhere the chart curve on the surface.
fn edge_data(
    model: &mut Model,
    surface: &SurfaceGeometry,
    id: ogeom_topo::SurfaceId,
    pcurve: &PlanarCurve,
) -> EdgeData {
    let lift = |p: Point2| surface.point_at(p.x, p.y, T).unwrap();
    let curve: Curve = match (surface, pcurve) {
        (SurfaceGeometry::Plane(_), PlanarCurve::BSpline(s)) => {
            let lifted: Vec<Point> = s.control_points().iter().map(|w| lift(w.point())).collect();
            BSplineCurve::new(s.knots().clone(), lifted, T)
                .unwrap()
                .into()
        }
        _ => Curve::OnSurface(Box::new(CurveOnSurface::new(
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
    data
}

/// A face on `surface` bounded by one chart loop, each edge a chart curve
/// over `[0, 1]` from the end of the one before.
fn face_of(model: &mut Model, surface: &SurfaceGeometry, edges: &[PlanarCurve]) -> Shape {
    use ogeom_geom::Curve2d as _;
    let lift = |p: Point2| surface.point_at(p.x, p.y, T).unwrap();
    let id = model.geometry_mut().add_surface(surface.clone());
    let corners: Vec<Shape> = edges
        .iter()
        .map(|c| model.add_vertex(VertexData::new(lift(c.point_at(0.0, T).unwrap()))))
        .collect();
    let mut shapes = Vec::new();
    for (i, pcurve) in edges.iter().enumerate() {
        let data = edge_data(model, surface, id, pcurve);
        let ends = [corners[i].clone(), corners[(i + 1) % corners.len()].clone()];
        shapes.push(model.add_edge(data, &ends).unwrap());
    }
    let wire = ogeom_algo::make_wire(model, &shapes, T).unwrap().shape;
    ogeom_algo::make_face_on(model, id, &[wire], T)
        .unwrap()
        .shape
}

/// The chart square [0.2, 0.8] x [-0.3, 0.3] walked anticlockwise, its
/// left side making the lobe [-0.3, 0.2] x [-0.15, 0.15], all moved by
/// `shift` along `u`.
fn lobed_square(shift: f64) -> Vec<PlanarCurve> {
    let p = |u: f64, v: f64| (u + shift, v);
    vec![
        side(p(0.2, -0.3), p(0.8, -0.3)),
        side(p(0.8, -0.3), p(0.8, 0.3)),
        side(p(0.8, 0.3), p(0.2, 0.3)),
        lobed([
            p(0.2, 0.3),
            p(0.2, 0.15),
            p(-0.3, 0.15),
            p(-0.3, -0.15),
            p(0.2, -0.15),
            p(0.2, -0.3),
        ]),
    ]
}

/// A chart rectangle `[u0, u1] x [v0, v1]`.
type Rect = ((f64, f64), (f64, f64));

/// The lobed square as rectangles.
const FACE: [Rect; 2] = [((0.2, 0.8), (-0.3, 0.3)), ((-0.3, 0.2), (-0.15, 0.15))];
/// The part of it at `u >= -0.25`, which [`Tool`] keeps.
const KEPT: [Rect; 2] = [((0.2, 0.8), (-0.3, 0.3)), ((-0.25, 0.2), (-0.15, 0.15))];
/// The part at `u < -0.25`, a strip of the lobe a twentieth wide.
const STRIP: [Rect; 1] = [((-0.3, -0.25), (-0.15, 0.15))];

/// (0, 0) in the chart is inside the lobe, (0.5, 0) inside the square and
/// (-0.5, 0) past the lobe's tip.
const PROBES: [((f64, f64), Containment); 3] = [
    ((0.0, 0.0), Containment::In),
    ((0.5, 0.0), Containment::In),
    ((-0.5, 0.0), Containment::Out),
];

/// What cuts the lobe across at `u = -0.25`: a box over `x >= -0.25` on
/// the plane, `x >= -0.5` on the patch, whose `x` is twice its `u`; on a
/// surface turned about `z`, the quarter wedge from the angle -0.25.
#[derive(Clone, Copy)]
enum Tool {
    Plane,
    Patch,
    Wedge,
}

/// A surface the lobed square is drawn on, moved by `shift` along `u`,
/// and the area of a chart rectangle on it in closed form, which reads
/// only the rectangle's width in `u`.
struct Kind {
    name: &'static str,
    surface: SurfaceGeometry,
    area: fn(Rect) -> f64,
    tool: Tool,
    shift: f64,
}

fn width(((u0, u1), _): Rect) -> f64 {
    u1 - u0
}

fn kinds() -> Vec<Kind> {
    let line = |at: Point, d: Vector| {
        Curve::Line(
            LineCurve::over(Axis::new(at, Direction::new(d, T).unwrap()), -1.0, 1.0).unwrap(),
        )
    };
    let drum: SurfaceGeometry =
        CylinderSurface::new(Cylinder::new(Frame::WORLD, 5.0, T).unwrap(), (-10.0, 10.0))
            .unwrap()
            .into();
    let ball: SurfaceGeometry =
        SphereSurface::new(Sphere::new(Frame::WORLD, 10.0, T).unwrap()).into();
    // The flat bilinear patch `(2u, 3v, 0)` over `[-1, 1]^2`.
    let patch: SurfaceGeometry = {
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
    };
    // A line in the `xz` plane through (6, 0, 0), leaning out by 0.4 from
    // the vertical, turned about `z`: its parameter is a length.
    let lean = 0.4_f64;
    let profile = line(
        Point::new(6.0, 0.0, 0.0),
        Vector::new(lean.sin(), 0.0, lean.cos()),
    );
    let (r0, half) = (4.0, 0.3_f64);
    vec![
        Kind {
            name: "plane",
            surface: PlaneSurface::new(Plane::new(Frame::WORLD)).into(),
            area: |r| width(r) * (r.1.1 - r.1.0),
            tool: Tool::Plane,
            shift: 0.0,
        },
        Kind {
            name: "drum",
            surface: drum.clone(),
            area: |r| 5.0 * width(r) * (r.1.1 - r.1.0),
            tool: Tool::Wedge,
            shift: 0.0,
        },
        // The radius at height `v` is `4 + v tan 0.3`, the chart's rate
        // along `v` a slant `1 / cos 0.3`.
        Kind {
            name: "cone",
            surface: ConeSurface::new(Cone::new(Frame::WORLD, r0, half, T).unwrap(), (-1.0, 1.0))
                .unwrap()
                .into(),
            area: |((u0, u1), (v0, v1))| {
                let (r0, half) = (4.0, 0.3_f64);
                (u1 - u0) * (r0 * (v1 - v0) + half.tan() * (v1 * v1 - v0 * v0) / 2.0) / half.cos()
            },
            tool: Tool::Wedge,
            shift: 0.0,
        },
        Kind {
            name: "ball",
            surface: ball.clone(),
            area: |r| 100.0 * width(r) * (r.1.1.sin() - r.1.0.sin()),
            tool: Tool::Wedge,
            shift: 0.0,
        },
        // `r (R + r cos v)` per unit of chart, R = 8 and r = 2.
        Kind {
            name: "torus",
            surface: TorusSurface::new(Torus::new(Frame::WORLD, 8.0, 2.0, T).unwrap()).into(),
            area: |r| 2.0 * width(r) * (8.0 * (r.1.1 - r.1.0) + 2.0 * (r.1.1.sin() - r.1.0.sin())),
            tool: Tool::Wedge,
            shift: 0.0,
        },
        // The profile's distance from the axis is `6 + v sin 0.4`.
        Kind {
            name: "revolution",
            surface: RevolutionSurface::new(profile, Axis::Z, TAU)
                .unwrap()
                .into(),
            area: |((u0, u1), (v0, v1))| {
                (u1 - u0) * (6.0 * (v1 - v0) + 0.4_f64.sin() * (v1 * v1 - v0 * v0) / 2.0)
            },
            tool: Tool::Wedge,
            shift: 0.0,
        },
        // The circle of radius 5 about `z`, swept along it.
        Kind {
            name: "extrusion",
            surface: ExtrusionSurface::over(
                Curve::Circle(CircleCurve::new(Circle::new(Frame::WORLD, 5.0, T).unwrap())),
                Direction::Z,
                (-1.0, 1.0),
            )
            .unwrap()
            .into(),
            area: |r| 5.0 * width(r) * (r.1.1 - r.1.0),
            tool: Tool::Wedge,
            shift: 0.0,
        },
        // The drum offset outward by 1, a drum of radius 6. This face and
        // the next stand a radian on, clear of their basis chart's join,
        // which the exact area and the boolean read wrongly there unbaked.
        Kind {
            name: "offset",
            surface: SurfaceGeometry::Offset(Box::new(OffsetSurface::new(drum, 1.0).unwrap())),
            area: |r| 6.0 * width(r) * (r.1.1 - r.1.0),
            tool: Tool::Wedge,
            shift: 1.0,
        },
        Kind {
            name: "trimmed_ball",
            surface: TrimmedSurface::new(ball, (0.3, 2.5), (-1.0, 1.0), T)
                .unwrap()
                .into(),
            area: |r| 100.0 * width(r) * (r.1.1.sin() - r.1.0.sin()),
            tool: Tool::Wedge,
            shift: 1.0,
        },
        Kind {
            name: "patch",
            surface: patch,
            area: |r| 6.0 * width(r) * (r.1.1 - r.1.0),
            tool: Tool::Patch,
            shift: 0.0,
        },
    ]
}

fn area_of(kind: &Kind, rects: &[Rect]) -> f64 {
    rects.iter().map(|&r| (kind.area)(r)).sum()
}

/// The tool for `kind`, unplaced, its wedge turned on by `shift`.
fn tool(model: &mut Model, kind: Tool, shift: f64) -> Shape {
    let (frame, size) = match kind {
        Tool::Plane => (
            Frame::new(Point::new(-0.25, -5.0, -1.0), Direction::Z, Direction::X, T).unwrap(),
            (5.0, 10.0, 2.0),
        ),
        Tool::Patch => (
            Frame::new(Point::new(-0.5, -5.0, -1.0), Direction::Z, Direction::X, T).unwrap(),
            (5.0, 10.0, 2.0),
        ),
        Tool::Wedge => {
            let x = Direction::new(
                Vector::new((shift - 0.25).cos(), (shift - 0.25).sin(), 0.0),
                T,
            )
            .unwrap();
            (
                Frame::new(Point::new(0.0, 0.0, -50.0), Direction::Z, x, T).unwrap(),
                (50.0, 50.0, 100.0),
            )
        }
    };
    ogeom_algo::make_box(model, frame, size, T).unwrap().shape
}

/// The placements: scales 3 and 0.5, an oblique mirror, the mirror and a
/// scale together, a point mirror scaled by a half, and each scale and
/// mirror turned and moved as well, all about a point off the origin.
fn placements() -> Vec<(&'static str, Transform)> {
    let c = Point::new(0.3, -0.2, 0.1);
    let mirror = Transform::plane_mirror(c, Direction::new(Vector::new(1.0, 1.0, 0.5), T).unwrap());
    let turn = Transform::translation(Vector::new(1.0, -2.0, 0.5))
        * Transform::rotation(
            Axis::new(
                Point::new(0.1, 0.2, 0.3),
                Direction::new(Vector::new(1.0, 2.0, 2.0), T).unwrap(),
            ),
            0.7,
        );
    let scaled = |k: f64| Transform::scaling(c, k, T).unwrap();
    vec![
        ("scaled by 3", scaled(3.0)),
        ("scaled by 0.5", scaled(0.5)),
        ("mirrored", mirror),
        ("mirrored and scaled by 3", mirror * scaled(3.0)),
        ("point-mirrored and scaled by 0.5", scaled(-0.5)),
        ("turned, moved and scaled by 3", turn * scaled(3.0)),
        (
            "turned, moved, mirrored and scaled by 0.5",
            turn * mirror * scaled(0.5),
        ),
    ]
}

/// `shape` under each placement: once, and nested, as the inner of two
/// placements whose composition is `t`.
fn placed_all(model: &mut Model, shape: &Shape) -> Vec<(String, Transform, Shape)> {
    let mut out = Vec::new();
    for (name, t) in placements() {
        out.push((name.to_owned(), t, model.placed(shape, t)));
    }
    let inner = Transform::scaling(Point::new(1.0, 1.0, 1.0), 3.0, T).unwrap();
    let outer = Transform::rotation(Axis::new(Point::ORIGIN, Direction::Y), 2.0)
        * Transform::plane_mirror(Point::new(0.0, 0.5, 0.0), Direction::Y);
    let once = model.placed(shape, inner);
    let nested = model.placed(&once, outer);
    out.push(("nested".to_owned(), outer * inner, nested));
    out
}

/// The chord the meshes and probes are drawn to.
fn fine() -> ogeom_mesh::Deflection {
    ogeom_mesh::Deflection {
        chord: 1e-3,
        ..ogeom_mesh::Deflection::default()
    }
}

/// The area of `face`'s mesh, drawn to the chord of [`fine`] times
/// `scale`: the same mesh, relative to the face, whatever its size.
fn mesh_area(model: &Model, face: &Shape, scale: f64) -> f64 {
    let chord = ogeom_mesh::Deflection {
        chord: fine().chord * scale,
        ..fine()
    };
    let mesh = ogeom_mesh::triangulate_face(model, face, chord, T).unwrap();
    mesh.triangles
        .iter()
        .map(|t| {
            let [a, b, c] = t.map(|i| mesh.positions[i as usize]);
            (b - a).cross(c - a).magnitude() * 0.5
        })
        .sum()
}

/// The area of `shape`, placed with scale `scale`, and how closely it is
/// known, relatively: to the exact integration's few parts in 1e9 where it
/// answers, and where it falls back to a mesh (on an offset or a trimmed
/// surface) to the half percent a chord of 1e-4 times the scale allows
/// the smallest of these faces, every triangle within the chord of the
/// surface and the rim within it of the trim: the rim's length times the
/// chord, under a thousandth of the area.
fn exact_area(model: &Model, shape: &Shape, scale: f64) -> (f64, f64) {
    let chord = ogeom_mesh::Deflection {
        chord: 1e-4 * scale,
        ..ogeom_mesh::Deflection::default()
    };
    let p = ogeom_algo::surface_properties(model, shape, chord, T).unwrap();
    (p.mass, if p.deflection == 0.0 { 1e-9 } else { 5e-3 })
}

fn exact_volume(model: &Model, shape: &Shape) -> f64 {
    ogeom_algo::volume_properties(model, shape, ogeom_mesh::Deflection::default(), T)
        .unwrap()
        .mass
}

fn baked(model: &mut Model, shape: &Shape) -> Shape {
    let baked = ogeom_algo::baked_shape(model, shape, T).unwrap().shape;
    let check = ogeom_algo::check(model, &baked, T).unwrap();
    assert!(check.is_valid(), "{check}");
    baked
}

fn the_face(model: &Model, shape: &Shape) -> Shape {
    let faces = ogeom_topo::explore(model, shape, Filter::OfType(ShapeType::Face)).unwrap();
    assert_eq!(faces.len(), 1);
    faces[0].clone()
}

/// Where the image under `t` of `surface`'s chart point `at` stands
/// against `face`, read to the chord of [`fine`].
fn probe(
    model: &Model,
    face: &Shape,
    surface: &SurfaceGeometry,
    t: Transform,
    at: (f64, f64),
) -> Containment {
    let p = t.apply(surface.point_at(at.0, at.1, T).unwrap());
    ogeom_algo::classify_on_face(model, face, p, fine(), T).unwrap()
}

/// Whether `shape`'s area is `want`, as closely as [`exact_area`] knows it.
fn area_is(model: &Model, shape: &Shape, want: f64) -> bool {
    let (area, within) = exact_area(model, shape, 1.0);
    near(area, want, within)
}

/// Relative agreement.
fn near(found: f64, want: f64, within: f64) -> bool {
    (found - want).abs() <= within * want.abs()
}

/// The kind of surface named `name`.
fn kind(name: &str) -> Kind {
    kinds().into_iter().find(|k| k.name == name).unwrap()
}

/// One test of a check per kind of surface: `check::kind` runs `check`
/// on the kind named `kind`.
macro_rules! per_kind {
    ($check:ident: $($kind:ident),* $(,)?) => {
        mod $check {
            $(
                #[test]
                fn $kind() {
                    super::$check(stringify!($kind));
                }
            )*
        }
    };
}

per_kind!(baked_face_keeps_lobe: plane, drum, cone, ball, torus, revolution, extrusion, offset, trimmed_ball, patch);
// A box cuts nothing off a face on an offset surface, placed or not.
per_kind!(boolean_keeps_lobe: plane, drum, cone, ball, torus, revolution, extrusion, trimmed_ball, patch);

/// The baked face classifies points and measures as the placed one does,
/// by [`lobe_point_inside`] and [`measured_as_placed`].
fn baked_face_keeps_lobe(name: &str) {
    lobe_point_inside(name);
    measured_as_placed(name);
}

/// Every probe reads the same of the baked face as of the placed one, and
/// as the chart says: the lobe's point inside, its tip's beyond outside.
fn lobe_point_inside(name: &str) {
    let kind = kind(name);
    let mut model = Model::new();
    let face = face_of(&mut model, &kind.surface, &lobed_square(kind.shift));
    for sense in [face.clone(), face.reversed()] {
        for (name, t, placed) in placed_all(&mut model, &sense) {
            let baked = baked(&mut model, &placed);
            let baked = the_face(&model, &baked);
            for ((u, v), want) in PROBES {
                let at = (u + kind.shift, v);
                let unbaked = probe(&model, &placed, &kind.surface, t, at);
                let got = probe(&model, &baked, &kind.surface, t, at);
                assert_eq!(unbaked, want, "{} {name} unbaked at {at:?}", kind.name);
                assert_eq!(got, want, "{} {name} baked at {at:?}", kind.name);
            }
        }
    }
}

/// The baked face's area is `s^2` times the lobed square's on its
/// surface, as closely as [`exact_area`] knows it, and so is its mesh, to
/// the half percent a chord of 1e-3 (times the scale) allows these faces;
/// the lobe is over a quarter of each. The baked mesh agrees with the
/// placed face's to the same half percent.
fn measured_as_placed(name: &str) {
    let kind = kind(name);
    let mut model = Model::new();
    let face = face_of(&mut model, &kind.surface, &lobed_square(kind.shift));
    let want = area_of(&kind, &FACE);
    for sense in [face.clone(), face.reversed()] {
        for (name, t, placed) in placed_all(&mut model, &sense) {
            let s2 = t.scale_factor().powi(2);
            let baked = baked(&mut model, &placed);
            let (exact, within) = exact_area(&model, &baked, t.scale_factor().abs());
            assert!(
                near(exact, s2 * want, within),
                "{} {name}: area {exact} against {}",
                kind.name,
                s2 * want
            );
            let s = t.scale_factor().abs();
            let meshed = mesh_area(&model, &the_face(&model, &baked), s);
            let unbaked = mesh_area(&model, &placed, s);
            assert!(
                near(meshed, s2 * want, 5e-3),
                "{} {name}: mesh area {meshed} against {}",
                kind.name,
                s2 * want
            );
            assert!(
                near(meshed, unbaked, 5e-3),
                "{} {name}: mesh area {meshed} against unbaked {unbaked}",
                kind.name
            );
        }
    }
}

/// The face and its tool placed alike: `common` keeps the lobed square
/// past `u = -0.25`, `cut` the strip of the lobe short of it, each `s^2`
/// times its closed form, as the unplaced face gives them. A sheet bounds
/// no volume, so the other orders and `fuse` are refused, placed or not.
fn boolean_keeps_lobe(name: &str) {
    let kind = kind(name);
    let mut model = Model::new();
    let face = face_of(&mut model, &kind.surface, &lobed_square(kind.shift));
    let block = tool(&mut model, kind.tool, kind.shift);
    let (kept, strip) = (area_of(&kind, &KEPT), area_of(&kind, &STRIP));
    let common = ogeom_bool::common(&mut model, &face, &block, T)
        .unwrap()
        .shape;
    let cut = ogeom_bool::cut(&mut model, &face, &block, T).unwrap().shape;
    assert!(
        area_is(&model, &common, kept),
        "{} unplaced common",
        kind.name
    );
    assert!(area_is(&model, &cut, strip), "{} unplaced cut", kind.name);
    for (name, t, placed) in placed_all(&mut model, &face) {
        let s2 = t.scale_factor().powi(2);
        let block = model.placed(&block, t);
        let common = ogeom_bool::common(&mut model, &placed, &block, T)
            .unwrap()
            .shape;
        let cut = ogeom_bool::cut(&mut model, &placed, &block, T)
            .unwrap()
            .shape;
        for (label, result, want) in [("common", &common, kept), ("cut", &cut, strip)] {
            let (area, within) = exact_area(&model, result, t.scale_factor().abs());
            assert!(
                near(area, s2 * want, within),
                "{} {name}: {label} {area} against {}",
                kind.name,
                s2 * want
            );
        }
    }
}

/// The placements of [`placements`] that keep `-x` where it is: scales,
/// a mirror in a plane along `x`, turns about an axis along it, moves,
/// and the nested pair. The boolean reads a solid's trims at samples, and
/// with its lobe facing another way the unplaced prism below loses the
/// lobe already, spanning so little of its edge's parameter.
fn along_x(model: &mut Model, shape: &Shape) -> Vec<(String, Transform, Shape)> {
    let c = Point::new(0.3, -0.2, 0.1);
    let mirror = Transform::plane_mirror(c, Direction::new(Vector::new(0.0, 1.0, 0.5), T).unwrap());
    let turn = Transform::translation(Vector::new(1.0, -2.0, 0.5))
        * Transform::rotation(Axis::new(Point::new(0.1, 0.2, 0.3), Direction::X), 0.7);
    let scaled = |k: f64| Transform::scaling(c, k, T).unwrap();
    let inner = scaled(3.0);
    let outer = Transform::rotation(Axis::new(Point::ORIGIN, Direction::X), 2.0)
        * Transform::plane_mirror(Point::new(0.0, 0.5, 0.0), Direction::Y);
    let mut out = Vec::new();
    for (name, t) in [
        ("scaled by 3", scaled(3.0)),
        ("scaled by 0.5", scaled(0.5)),
        ("mirrored", mirror),
        ("mirrored and scaled by 3", mirror * scaled(3.0)),
        ("turned, moved and scaled by 3", turn * scaled(3.0)),
        (
            "turned, moved, mirrored and scaled by 0.5",
            turn * mirror * scaled(0.5),
        ),
    ] {
        out.push((name.to_owned(), t, model.placed(shape, t)));
    }
    let once = model.placed(shape, inner);
    out.push((
        "nested".to_owned(),
        outer * inner,
        model.placed(&once, outer),
    ));
    out
}

/// The lobed face on `name`'s surface, placed by each of [`placements`]
/// and rebuilt by [`ogeom_algo::restate_geometry`] with every surface and
/// curve kept, classifies its probes and measures as the placed face
/// does.
fn restated_keeps_lobe(name: &str) {
    let kind = kind(name);
    let mut model = Model::new();
    let face = face_of(&mut model, &kind.surface, &lobed_square(kind.shift));
    let want = area_of(&kind, &FACE);
    let surface: ogeom_algo::SurfaceRestatement<'_> = &|_| Ok(None);
    let keep: ogeom_algo::CurveRestatement<'_> = &|_, _| Ok(None);
    for (name, t) in placements() {
        let placed = model.placed(&face, t);
        let rebuilt = ogeom_algo::restate_geometry(&mut model, &placed, surface, keep, T)
            .unwrap()
            .shape;
        let check = ogeom_algo::check(&model, &rebuilt, T).unwrap();
        assert!(check.is_valid(), "{} {name}: {check}", kind.name);
        let rebuilt = the_face(&model, &rebuilt);
        for ((u, v), want) in PROBES {
            let at = (u + kind.shift, v);
            let got = probe(&model, &rebuilt, &kind.surface, t, at);
            assert_eq!(got, want, "{} {name} at {at:?}", kind.name);
        }
        let s = t.scale_factor().abs();
        let (area, within) = exact_area(&model, &rebuilt, s);
        assert!(
            near(area, s * s * want, within),
            "{} {name}: area {area} against {}",
            kind.name,
            s * s * want
        );
    }
}

#[test]
fn a_placed_lobed_face_rebuilt_on_its_own_surfaces_keeps_the_lobe() {
    for name in ["plane", "drum", "ball", "torus"] {
        restated_keeps_lobe(name);
    }
}

/// A prism of height 2 over the lobed square on the plane, and a box
/// inside the lobe `[-0.25, 0.1] x [-0.1, 0.1] x [-1, 1]`, half in the
/// prism: placed alike by each of [`along_x`] and unplaced, `op` gives
/// `s^3` times `want`, of the prism and the box or, `swapped`, of the box
/// and the prism.
fn prism_boolean(op: Op, swapped: bool, want: f64) {
    let mut model = Model::new();
    let plane = PlaneSurface::new(Plane::new(Frame::WORLD)).into();
    let face = face_of(&mut model, &plane, &lobed_square(0.0));
    let prism = ogeom_algo::make_prism(&mut model, &face, Vector::new(0.0, 0.0, 2.0), T)
        .unwrap()
        .shape;
    let corner = Frame::new(Point::new(-0.25, -0.1, -1.0), Direction::Z, Direction::X, T).unwrap();
    let block = ogeom_algo::make_box(&mut model, corner, (0.35, 0.2, 2.0), T)
        .unwrap()
        .shape;
    let mut cases = vec![(
        "unplaced".to_owned(),
        Transform::IDENTITY,
        prism.clone(),
        block.clone(),
    )];
    for (name, t, placed) in along_x(&mut model, &prism) {
        let tool = model.placed(&block, t);
        cases.push((name, t, placed, tool));
    }
    for (name, t, a, b) in cases {
        let s3 = t.scale_factor().abs().powi(3);
        let solid = baked(&mut model, &a);
        let volume = exact_volume(&model, &solid);
        assert!(
            near(volume, s3 * PRISM, 1e-9),
            "{name}: prism volume {volume}"
        );
        let (x, y) = if swapped { (&b, &a) } else { (&a, &b) };
        let result = op(&mut model, x, y, T).unwrap().shape;
        let v = exact_volume(&model, &result);
        assert!(
            near(v, s3 * want, 1e-9),
            "{name}: volume {v} against {}",
            s3 * want
        );
    }
}

type Op = fn(&mut Model, &Shape, &Shape, Tolerances) -> ogeom_core::OgeomResult<ogeom_algo::Built>;

/// The prism's volume, the box's, and what they share.
const PRISM: f64 = 2.0 * 0.51;
const BLOCK: f64 = 0.14;
const SHARED: f64 = 0.07;

#[test]
fn common_of_a_placed_prism_and_a_box_keeps_the_lobe() {
    prism_boolean(ogeom_bool::common, false, SHARED);
}

#[test]
fn common_of_a_box_and_a_placed_prism_keeps_the_lobe() {
    prism_boolean(ogeom_bool::common, true, SHARED);
}

#[test]
fn cut_of_a_box_from_a_placed_prism_keeps_the_lobe() {
    prism_boolean(ogeom_bool::cut, false, PRISM - SHARED);
}

#[test]
fn cut_of_a_placed_prism_from_a_box_keeps_the_lobe() {
    prism_boolean(ogeom_bool::cut, true, BLOCK - SHARED);
}

#[test]
fn fuse_of_a_placed_prism_and_a_box_keeps_the_lobe() {
    prism_boolean(ogeom_bool::fuse, false, PRISM + BLOCK - SHARED);
}

#[test]
fn fuse_of_a_box_and_a_placed_prism_keeps_the_lobe() {
    prism_boolean(ogeom_bool::fuse, true, PRISM + BLOCK - SHARED);
}

/// The ball of radius 10 over `[0.2, 0.8] x [0.9, pi/2]` of its chart, up
/// to the pole, its left side making the lobe `[-0.3, 0.2] x [1.0, 1.3]`.
fn polar_face(model: &mut Model, ball: &SurfaceGeometry) -> Shape {
    let lift = |u: f64, v: f64| ball.point_at(u, v, T).unwrap();
    let id = model.geometry_mut().add_surface(ball.clone());
    let a = model.add_vertex(VertexData::new(lift(0.2, 0.9)));
    let b = model.add_vertex(VertexData::new(lift(0.8, 0.9)));
    let pole = model.add_vertex(VertexData::new(lift(0.0, FRAC_PI_2)));
    let top = FRAC_PI_2;
    let edge = |model: &mut Model, pcurve: PlanarCurve, ends: [&Shape; 2]| {
        let data = edge_data(model, ball, id, &pcurve);
        model
            .add_edge(data, &[ends[0].clone(), ends[1].clone()])
            .unwrap()
    };
    let bottom = edge(model, side((0.2, 0.9), (0.8, 0.9)), [&a, &b]);
    let right = edge(model, side((0.8, 0.9), (0.8, top)), [&b, &pole]);
    let left = edge(
        model,
        lobed([
            (0.2, top),
            (0.2, 1.3),
            (-0.3, 1.3),
            (-0.3, 1.0),
            (0.2, 1.0),
            (0.2, 0.9),
        ]),
        [&pole, &a],
    );
    let row = model
        .geometry_mut()
        .add_pcurve(side((0.8, top), (0.2, top)));
    let mut degenerate = EdgeData::new();
    degenerate.degenerate = true;
    degenerate.representations.push(EdgeRepr::PCurve {
        curve: row,
        surface: id,
        location: Location::identity(),
        range: (0.0, 1.0),
    });
    let at_pole = model.add_edge(degenerate, &[pole.clone(), pole]).unwrap();
    let wire = ogeom_algo::make_wire(model, &[bottom, right, at_pole, left], T)
        .unwrap()
        .shape;
    ogeom_algo::make_face_on(model, id, &[wire], T)
        .unwrap()
        .shape
}

/// The ball's chart area `R^2 du (sin v1 - sin v0)` over rectangles.
fn on_ball(rects: &[Rect]) -> f64 {
    rects
        .iter()
        .map(|&((u0, u1), (v0, v1))| 100.0 * (u1 - u0) * (v1.sin() - v0.sin()))
        .sum()
}

/// A face of the ball reaching its pole, with a lobe: baked under every
/// placement and either way round, its probes, its area and its mesh are
/// the placed face's; a box under `z = 10 sin 1.2` keeps the face below
/// that latitude, the lobe's lower part with it.
#[test]
fn a_baked_lobed_face_reaching_a_pole_keeps_the_lobe() {
    let ball: SurfaceGeometry =
        SphereSurface::new(Sphere::new(Frame::WORLD, 10.0, T).unwrap()).into();
    let mut model = Model::new();
    let face = polar_face(&mut model, &ball);
    let top = FRAC_PI_2;
    let want = on_ball(&[((0.2, 0.8), (0.9, top)), ((-0.3, 0.2), (1.0, 1.3))]);
    let below = on_ball(&[((0.2, 0.8), (0.9, 1.2)), ((-0.3, 0.2), (1.0, 1.2))]);
    let probes = [
        ((-0.05, 1.15), Containment::In),
        ((0.5, 1.2), Containment::In),
        ((0.5, 1.5), Containment::In),
        ((-0.5, 1.15), Containment::Out),
    ];
    let corner = Frame::new(
        Point::new(-20.0, -20.0, -20.0),
        Direction::Z,
        Direction::X,
        T,
    )
    .unwrap();
    let block = ogeom_algo::make_box(
        &mut model,
        corner,
        (40.0, 40.0, 20.0 + 10.0 * 1.2_f64.sin()),
        T,
    )
    .unwrap()
    .shape;
    let common = ogeom_bool::common(&mut model, &face, &block, T)
        .unwrap()
        .shape;
    assert!(area_is(&model, &common, below), "unplaced common");
    for sense in [face.clone(), face.reversed()] {
        for (name, t, placed) in placed_all(&mut model, &sense) {
            let s2 = t.scale_factor().powi(2);
            let baked = baked(&mut model, &placed);
            let baked = the_face(&model, &baked);
            for (at, want) in probes {
                assert_eq!(
                    probe(&model, &placed, &ball, t, at),
                    want,
                    "{name} unbaked at {at:?}"
                );
                assert_eq!(
                    probe(&model, &baked, &ball, t, at),
                    want,
                    "{name} baked at {at:?}"
                );
            }
            let (exact, within) = exact_area(&model, &baked, t.scale_factor().abs());
            assert!(
                near(exact, s2 * want, within),
                "{name}: area {exact} against {}",
                s2 * want
            );
            let meshed = mesh_area(&model, &baked, t.scale_factor().abs());
            assert!(
                near(meshed, s2 * want, 5e-3),
                "{name}: mesh area {meshed} against {}",
                s2 * want
            );
            let tool = model.placed(&block, t);
            let common = ogeom_bool::common(&mut model, &placed, &tool, T)
                .unwrap()
                .shape;
            let (c, within) = exact_area(&model, &common, t.scale_factor().abs());
            assert!(
                near(c, s2 * below, within),
                "{name}: common {c} against {}",
                s2 * below
            );
        }
    }
}

/// The whole band `|v| <= 0.3` of the drum of radius 5, its seam at
/// `u = 0`, its top rim making the lobe `[1.0, 1.1] x [0.3, 0.6]` along
/// the axis.
fn band(model: &mut Model, drum: &SurfaceGeometry) -> Shape {
    let lift = |u: f64, v: f64| drum.point_at(u, v, T).unwrap();
    let id = model.geometry_mut().add_surface(drum.clone());
    let low = model.add_vertex(VertexData::new(lift(0.0, -0.3)));
    let high = model.add_vertex(VertexData::new(lift(0.0, 0.3)));
    let bottom = {
        let data = edge_data(model, drum, id, &side((0.0, -0.3), (TAU, -0.3)));
        model.add_edge(data, &[low.clone(), low.clone()]).unwrap()
    };
    let top = {
        let rim = lobed([
            (TAU, 0.3),
            (1.1, 0.3),
            (1.1, 0.6),
            (1.0, 0.6),
            (1.0, 0.3),
            (0.0, 0.3),
        ]);
        let data = edge_data(model, drum, id, &rim);
        model.add_edge(data, &[high.clone(), high.clone()]).unwrap()
    };
    let seam = {
        let mut data = edge_data(model, drum, id, &side((0.0, -0.3), (0.0, 0.3)));
        data.representations
            .retain(|r| matches!(r, EdgeRepr::Curve3d { .. }));
        let forward = model
            .geometry_mut()
            .add_pcurve(side((TAU, -0.3), (TAU, 0.3)));
        let reversed = model
            .geometry_mut()
            .add_pcurve(side((0.0, -0.3), (0.0, 0.3)));
        data.representations.push(EdgeRepr::Seam {
            forward,
            reversed,
            surface: id,
            location: Location::identity(),
            range: (0.0, 1.0),
        });
        model.add_edge(data, &[low, high]).unwrap()
    };
    let wire = ogeom_algo::make_wire(model, &[bottom, seam.clone(), top, seam.reversed()], T)
        .unwrap()
        .shape;
    ogeom_algo::make_face_on(model, id, &[wire], T)
        .unwrap()
        .shape
}

/// The drum's band across its seam, its lobe along the axis: baked, its
/// probes, area and mesh are the placed band's, and a box over `z >=
/// 0.35` keeps the lobe's top, `5 x 0.1 x 0.25`.
#[test]
fn a_baked_band_across_a_seam_keeps_a_lobe_along_the_axis() {
    let drum: SurfaceGeometry =
        CylinderSurface::new(Cylinder::new(Frame::WORLD, 5.0, T).unwrap(), (-10.0, 10.0))
            .unwrap()
            .into();
    let mut model = Model::new();
    let face = band(&mut model, &drum);
    let want = 5.0 * (TAU * 0.6 + 0.1 * 0.3);
    let top = 5.0 * 0.1 * 0.25;
    let probes = [
        ((1.05, 0.45), Containment::In),
        ((3.0, 0.0), Containment::In),
        ((1.05, 0.7), Containment::Out),
        ((1.2, 0.45), Containment::Out),
    ];
    let corner = Frame::new(
        Point::new(-10.0, -10.0, 0.35),
        Direction::Z,
        Direction::X,
        T,
    )
    .unwrap();
    let block = ogeom_algo::make_box(&mut model, corner, (20.0, 20.0, 5.0), T)
        .unwrap()
        .shape;
    let common = ogeom_bool::common(&mut model, &face, &block, T)
        .unwrap()
        .shape;
    assert!(area_is(&model, &common, top), "unplaced common");
    for sense in [face.clone(), face.reversed()] {
        for (name, t, placed) in placed_all(&mut model, &sense) {
            let s2 = t.scale_factor().powi(2);
            let baked = baked(&mut model, &placed);
            let baked = the_face(&model, &baked);
            for (at, want) in probes {
                assert_eq!(
                    probe(&model, &placed, &drum, t, at),
                    want,
                    "{name} unbaked at {at:?}"
                );
                assert_eq!(
                    probe(&model, &baked, &drum, t, at),
                    want,
                    "{name} baked at {at:?}"
                );
            }
            let (exact, within) = exact_area(&model, &baked, t.scale_factor().abs());
            assert!(
                near(exact, s2 * want, within),
                "{name}: area {exact} against {}",
                s2 * want
            );
            let meshed = mesh_area(&model, &baked, t.scale_factor().abs());
            assert!(
                near(meshed, s2 * want, 5e-3),
                "{name}: mesh area {meshed} against {}",
                s2 * want
            );
            let tool = model.placed(&block, t);
            let common = ogeom_bool::common(&mut model, &placed, &tool, T)
                .unwrap()
                .shape;
            let (c, within) = exact_area(&model, &common, t.scale_factor().abs());
            assert!(
                near(c, s2 * top, within),
                "{name}: common {c} against {}",
                s2 * top
            );
        }
    }
}
