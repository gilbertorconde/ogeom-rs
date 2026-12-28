//! A solid whose flat face holds slits beside a sphere's face that holds
//! its pole: a pocket's floor loop filled by hand where the ball stops
//! against both walls at each corner, the straight bands and the corners'
//! pieces fused in and the pieces' faces merged across what the fuses
//! split. A corner arc ending a hair inside the ball's feet leaves each
//! flat at the ball's centre's height running out along the wall to the
//! foot and straight back, and the sphere beside it holds its pole, which
//! no walk of its boundary reads. The volume is still the faces' own
//! integral, not the mesh's.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, FRAC_PI_4, PI};

use ogeom_algo::{
    make_edge_between, make_face, make_face_with_pcurves, make_polygon, make_prism, make_sphere,
    make_vertex, make_wire, volume_properties,
};
use ogeom_core::Tolerances;
use ogeom_geom::{CircleCurve, Curve, Curve3d as _, LineCurve, PlaneSurface, SurfaceGeometry};
use ogeom_math::{Circle, Direction, Frame, Plane, Point, Vector};
use ogeom_mesh::Deflection;
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// The ball's radius, and the corners' rounds a two-hundredth under it.
const R: f64 = 4.0;
const RC: f64 = 3.995;

fn plane_at(z: f64) -> SurfaceGeometry {
    PlaneSurface::over(
        Plane::through(Point::new(0.0, 0.0, z), Direction::Z),
        (-1000.0, 1000.0),
        (-1000.0, 1000.0),
    )
    .unwrap()
    .into()
}

/// The 20 by 14 rectangle at `(10, 10)` with its corners rounded at `RC`,
/// at height `z`, swept `height` up.
fn rounded_prism(m: &mut Model, z: f64, height: f64) -> Shape {
    let (x0, y0, x1, y1) = (10.0, 10.0, 30.0, 24.0);
    // Each side from one arc's end to the next, and each corner's centre.
    let sides = [
        ([x0 + RC, y0], [x1 - RC, y0], [x1 - RC, y0 + RC]),
        ([x1, y0 + RC], [x1, y1 - RC], [x1 - RC, y1 - RC]),
        ([x1 - RC, y1], [x0 + RC, y1], [x0 + RC, y1 - RC]),
        ([x0, y1 - RC], [x0, y0 + RC], [x0 + RC, y0 + RC]),
    ];
    let p = |q: [f64; 2]| Point::new(q[0], q[1], z);
    let mut points = Vec::new();
    for (a, b, _) in sides {
        points.push(p(a));
        points.push(p(b));
    }
    let vertices: Vec<Shape> = points.iter().map(|q| make_vertex(m, *q).shape).collect();
    let mut edges = Vec::new();
    for (k, (_, _, centre)) in sides.iter().enumerate() {
        let (a, b) = (2 * k, 2 * k + 1);
        let line = Curve::Line(LineCurve::segment(points[a], points[b], T).unwrap());
        let range = line.domain();
        edges.push(
            make_edge_between(m, line, range, &vertices[a], &vertices[b], T)
                .unwrap()
                .shape,
        );
        // The arc from this side's end to the next side's start, a quarter
        // turn anticlockwise about the corner's centre.
        let next = (b + 1) % points.len();
        let o = p(*centre);
        let x = Direction::new(points[b] - o, T).unwrap();
        let circle = Circle::new(Frame::new(o, Direction::Z, x, T).unwrap(), RC, T).unwrap();
        let arc = Curve::Circle(CircleCurve::new(circle));
        edges.push(
            make_edge_between(m, arc, (0.0, FRAC_PI_2), &vertices[b], &vertices[next], T)
                .unwrap()
                .shape,
        );
    }
    let face = make_face_with_pcurves(m, plane_at(z), &[edges], T)
        .unwrap()
        .shape;
    make_prism(m, &face, Vector::new(0.0, 0.0, height), T)
        .unwrap()
        .shape
}

/// The box `[x0, x1] x [y0, y1] x [z0, z1]` as a prism.
fn block(m: &mut Model, (x0, x1, y0, y1): (f64, f64, f64, f64), z0: f64, z1: f64) -> Shape {
    let pts = [
        Point::new(x0, y0, z0),
        Point::new(x1, y0, z0),
        Point::new(x1, y1, z0),
        Point::new(x0, y1, z0),
    ];
    let wire = make_polygon(m, &pts, true, T).unwrap().shape;
    let face = make_face(m, plane_at(z0), &[wire], T).unwrap().shape;
    make_prism(m, &face, Vector::new(0.0, 0.0, z1 - z0), T)
        .unwrap()
        .shape
}

/// The spandrel of radius `R` between the floor at 12 and the wall through
/// `e`, the air along `inward`, swept `len` along `along`.
fn band(m: &mut Model, e: Point, along: Vector, len: f64, inward: Vector) -> Shape {
    let up = Vector::new(0.0, 0.0, 1.0);
    let (on_floor, on_wall) = (e + inward * R, e + up * R);
    let v: Vec<Shape> = [e, on_floor, on_wall]
        .iter()
        .map(|q| make_vertex(m, *q).shape)
        .collect();
    let first = Curve::Line(LineCurve::segment(e, on_floor, T).unwrap());
    let range = first.domain();
    let first = make_edge_between(m, first, range, &v[0], &v[1], T)
        .unwrap()
        .shape;
    let frame = Frame::new(
        on_floor + up * R,
        Direction::new(up.cross(inward), T).unwrap(),
        Direction::new(-up, T).unwrap(),
        T,
    )
    .unwrap();
    let arc = Curve::Circle(CircleCurve::new(Circle::new(frame, R, T).unwrap()));
    let arc = make_edge_between(m, arc, (0.0, FRAC_PI_2), &v[1], &v[2], T)
        .unwrap()
        .shape;
    let last = Curve::Line(LineCurve::segment(on_wall, e, T).unwrap());
    let range = last.domain();
    let last = make_edge_between(m, last, range, &v[2], &v[0], T)
        .unwrap()
        .shape;
    let wire = make_wire(m, &[first, arc, last], T).unwrap().shape;
    let plane = PlaneSurface::new(Plane::new(
        Frame::new(e, Direction::new(along, T).unwrap(), Direction::Z, T).unwrap(),
    ));
    let face = make_face(m, SurfaceGeometry::Plane(plane), &[wire], T)
        .unwrap()
        .shape;
    make_prism(m, &face, along * len, T).unwrap().shape
}

/// A corner's piece: the square `[x0, x1] x [y0, y1]` from 11 up to the
/// ball's centre at `c`, less the ball, its pole leaning toward the
/// corner along `toward` so that the lower pole lies on its face.
fn piece(m: &mut Model, square: (f64, f64, f64, f64), c: Point, toward: Vector) -> Shape {
    let prism = block(m, square, 11.0, c.z);
    let up = Vector::new(0.0, 0.0, 1.0);
    let t = toward / toward.magnitude();
    let frame = Frame::new(
        c,
        Direction::new((up - t) * FRAC_1_SQRT_2, T).unwrap(),
        Direction::new((up + t) * FRAC_1_SQRT_2, T).unwrap(),
        T,
    )
    .unwrap();
    let ball = make_sphere(m, frame, R, T).unwrap().shape;
    ogeom_bool::cut(m, &prism, &ball, T).unwrap().shape
}

/// The fill: each band `R^2 (1 - pi / 4)` in section between the planes
/// through the balls' centres, `2 R` shorter than its wall, and each
/// corner the kite in the air, `(R^2 - RC^2) + pi RC^2 / 4`, times `R`,
/// less the quarter of the lower half ball, `pi R^3 / 6`.
fn fill() -> f64 {
    let section = R * R * (1.0 - FRAC_PI_4);
    let air = R.mul_add(R, -RC * RC) + PI * RC * RC / 4.0;
    section * 2.0f64.mul_add(14.0 - 2.0 * R, 2.0 * (20.0 - 2.0 * R))
        + 4.0 * R.mul_add(air, -PI * R.powi(3) / 6.0)
}

#[test]
fn a_slit_beside_a_sphere_holding_its_pole_measures_on_the_faces() {
    let mut m = Model::new();
    let stock = block(&mut m, (0.0, 60.0, 0.0, 60.0), 0.0, 20.0);
    let pocket = rounded_prism(&mut m, 12.0, 18.0);
    let p = ogeom_bool::cut(&mut m, &stock, &pocket, T).unwrap().shape;
    let p = explore_unique(&m, &p, ShapeType::Solid).unwrap()[0].clone();
    let before: Vec<_> = explore_unique(&m, &p, ShapeType::Face)
        .unwrap()
        .iter()
        .map(Shape::node)
        .collect();
    let (x, y) = (Vector::new(1.0, 0.0, 0.0), Vector::new(0.0, 1.0, 0.0));
    let at = |x: f64, y: f64| Point::new(x, y, 12.0);
    let mut tools = vec![
        band(&mut m, at(10.0 + RC, 10.0), x, 20.0 - 2.0 * RC, y),
        band(&mut m, at(30.0, 10.0 + RC), y, 14.0 - 2.0 * RC, -x),
        band(&mut m, at(30.0 - RC, 24.0), -x, 20.0 - 2.0 * RC, -y),
        band(&mut m, at(10.0, 24.0 - RC), -y, 14.0 - 2.0 * RC, x),
    ];
    for (square, c, toward) in [
        ((9.0, 14.0, 9.0, 14.0), (14.0, 14.0), -x - y),
        ((26.0, 31.0, 9.0, 14.0), (26.0, 14.0), x - y),
        ((26.0, 31.0, 20.0, 25.0), (26.0, 20.0), x + y),
        ((9.0, 14.0, 20.0, 25.0), (14.0, 20.0), y - x),
    ] {
        let c = Point::new(c.0, c.1, 12.0 + R);
        tools.push(piece(&mut m, square, c, toward));
    }
    let mut s = p.clone();
    for tool in &tools {
        s = ogeom_bool::fuse(&mut m, &s, tool, T).unwrap().shape;
    }
    let made: Vec<Shape> = explore_unique(&m, &s, ShapeType::Face)
        .unwrap()
        .into_iter()
        .filter(|f| !before.contains(&f.node()))
        .collect();
    let (unified, _) = ogeom_algo::unify_same_domain_around(&mut m, &s, &made, T).unwrap();
    let s = unified.shape;
    assert!(ogeom_algo::check(&m, &s, T).unwrap().is_valid());
    // The pocket less its corners' material, `RC^2 (1 - pi / 4)` each.
    let pocket = 8.0 * (4.0 * RC * RC).mul_add(-(1.0 - FRAC_PI_4), 20.0 * 14.0);
    let want = 60.0f64.mul_add(60.0 * 20.0, -pocket) + fill();
    for chord in [Deflection::default(), Deflection::with_chord(1e-3).unwrap()] {
        let got = volume_properties(&m, &s, chord, T).unwrap();
        assert!(
            got.deflection == 0.0,
            "measured on a mesh at {}",
            got.deflection
        );
        assert!(
            (got.mass - want).abs() < 1e-6,
            "{} against {want}",
            got.mass
        );
    }
}
