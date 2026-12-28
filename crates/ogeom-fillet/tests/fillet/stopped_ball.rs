//! A pocket's floor loop rounded wider than the pocket's corner rounds: the
//! ball rolling along the floor cannot pass round a corner face tighter
//! than itself, so it rolls along each wall until it touches the next wall
//! too, and stops there, its centre `r` above the floor and from both
//! walls' planes.
//!
//! The closed form of each corner: in plan, the kite `K` with corners at
//! the walls' meeting point `V`, the ball's feet on both walls and the
//! centre's foot has area `r^2 cot(theta / 2)` for walls `theta` apart.
//! The fill there is `K` times `[floor, floor + r]` less the ball, in the
//! air: `r A - (pi - theta) r^3 / 3`, `A` the area of `K` in the air (the
//! ball's part under its centre's height takes the solid angle `(pi -
//! theta)` of the half ball). A corner arc of radius `R` tangent to both
//! walls leaves `A = (r^2 - R^2) cot(theta / 2) + (pi - theta) R^2 / 2`
//! in the air. Each wall's band, `r^2 (1 - pi / 4)` in section, runs
//! between the planes through the two balls' centres square to it, `r
//! cot(theta / 2)` from each corner's `V`.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI};

use ogeom_core::Tolerances;
use ogeom_fillet::{BlendRequest, Overflow, Vary};
use ogeom_geom::{CircleCurve, Curve, Curve3d as _, LineCurve, SurfaceGeometry};
use ogeom_math::{Axis, Circle, Direction, Frame, Plane, Point, Transform, Vector};
use ogeom_topo::{Location, Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

fn volume(m: &Model, s: &Shape) -> f64 {
    ogeom_algo::volume_properties(m, s, ogeom_mesh::Deflection::default(), T)
        .unwrap()
        .mass
}

/// A piece of a floor outline in plan.
#[derive(Clone, Copy)]
enum Seg {
    Line([f64; 2], [f64; 2]),
    /// From, centre, to, anticlockwise about +z.
    Arc([f64; 2], [f64; 2], [f64; 2]),
}

impl Seg {
    const fn start(self) -> [f64; 2] {
        match self {
            Self::Line(a, _) | Self::Arc(a, _, _) => a,
        }
    }
}

/// The closed outline `segs` at height `z0`, swept `height` up.
fn prism(m: &mut Model, segs: &[Seg], z0: f64, height: f64) -> Shape {
    let p = |q: [f64; 2]| Point::new(q[0], q[1], z0);
    let vertices: Vec<Shape> = segs
        .iter()
        .map(|s| ogeom_algo::make_vertex(m, p(s.start())).shape)
        .collect();
    let n = segs.len();
    let mut edges = Vec::with_capacity(n);
    for (i, seg) in segs.iter().enumerate() {
        let (from, to) = (&vertices[i], &vertices[(i + 1) % n]);
        let edge = match *seg {
            Seg::Line(a, b) => {
                let curve = Curve::Line(LineCurve::segment(p(a), p(b), T).unwrap());
                let range = curve.domain();
                ogeom_algo::make_edge_between(m, curve, range, from, to, T).unwrap()
            }
            Seg::Arc(a, o, c) => {
                let r = (a[0] - o[0]).hypot(a[1] - o[1]);
                let x = Direction::new(Vector::new(a[0] - o[0], a[1] - o[1], 0.0), T).unwrap();
                let frame = Frame::new(p(o), Direction::Z, x, T).unwrap();
                let circle = Circle::new(frame, r, T).unwrap();
                let curve = Curve::Circle(CircleCurve::new(circle));
                let to_end = Vector::new(c[0] - o[0], c[1] - o[1], 0.0);
                let xv = x.vector();
                let yv = Vector::new(0.0, 0.0, 1.0).cross(xv);
                let sweep = to_end.dot(yv).atan2(to_end.dot(xv)).rem_euclid(2.0 * PI);
                ogeom_algo::make_edge_between(m, curve, (0.0, sweep), from, to, T).unwrap()
            }
        };
        edges.push(edge.shape);
    }
    let plane = ogeom_geom::PlaneSurface::over(
        Plane::through(Point::new(0.0, 0.0, z0), Direction::Z),
        (-1000.0, 1000.0),
        (-1000.0, 1000.0),
    )
    .unwrap();
    let face = ogeom_algo::make_face_with_pcurves(m, plane.into(), &[edges], T)
        .unwrap()
        .shape;
    let swept = ogeom_algo::make_prism(m, &face, Vector::new(0.0, 0.0, height), T)
        .unwrap()
        .shape;
    ogeom_algo::baked_shape(m, &swept, T).unwrap().shape
}

fn rect(x0: f64, y0: f64, x1: f64, y1: f64) -> Vec<Seg> {
    vec![
        Seg::Line([x0, y0], [x1, y0]),
        Seg::Line([x1, y0], [x1, y1]),
        Seg::Line([x1, y1], [x0, y1]),
        Seg::Line([x0, y1], [x0, y0]),
    ]
}

/// A rounded corner's arc ends, on the wall before it and the one after.
type Arc = ([f64; 2], [f64; 2]);

/// The polygon `corners` (anticlockwise), each corner rounded on the arc
/// of its radius tangent to both walls, or left sharp at radius nought.
fn rounded_outline(corners: &[([f64; 2], f64)]) -> Vec<Seg> {
    let n = corners.len();
    let unit = |a: [f64; 2], b: [f64; 2]| {
        let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
        let l = dx.hypot(dy);
        [dx / l, dy / l]
    };
    // Each corner and, where it is rounded, its arc's ends on its walls.
    let mut ends: Vec<([f64; 2], Option<Arc>)> = Vec::new();
    for i in 0..n {
        let (p, rc) = corners[i];
        if rc == 0.0 {
            ends.push((p, None));
            continue;
        }
        let a = unit(p, corners[(i + n - 1) % n].0);
        let b = unit(p, corners[(i + 1) % n].0);
        let theta = a[0].mul_add(b[0], a[1] * b[1]).clamp(-1.0, 1.0).acos();
        let t = rc / (theta / 2.0).tan();
        let bis = unit([0.0, 0.0], [a[0] + b[0], a[1] + b[1]]);
        let d = rc / (theta / 2.0).sin();
        let pin = [a[0].mul_add(t, p[0]), a[1].mul_add(t, p[1])];
        let pout = [b[0].mul_add(t, p[0]), b[1].mul_add(t, p[1])];
        let o = [bis[0].mul_add(d, p[0]), bis[1].mul_add(d, p[1])];
        ends.push((pin, Some((o, pout))));
    }
    let mut segs = Vec::new();
    for i in 0..n {
        let (start, arc) = ends[i];
        let from = match arc {
            Some((o, out)) => {
                segs.push(Seg::Arc(start, o, out));
                out
            }
            None => start,
        };
        segs.push(Seg::Line(from, ends[(i + 1) % n].0));
    }
    segs
}

/// The rectangle `(x0, y0)` .. `(x1, y1)` with each corner on an arc of
/// radius `rc` meeting both walls `foot` from the corner: tangent to them
/// at `foot == rc`, at a kink inside that.
fn kinked_outline(x0: f64, y0: f64, x1: f64, y1: f64, rc: f64, foot: f64) -> Vec<Seg> {
    let c = kinked_centre(rc, foot);
    vec![
        Seg::Line([x0 + foot, y0], [x1 - foot, y0]),
        Seg::Arc([x1 - foot, y0], [x1 - c, y0 + c], [x1, y0 + foot]),
        Seg::Line([x1, y0 + foot], [x1, y1 - foot]),
        Seg::Arc([x1, y1 - foot], [x1 - c, y1 - c], [x1 - foot, y1]),
        Seg::Line([x1 - foot, y1], [x0 + foot, y1]),
        Seg::Arc([x0 + foot, y1], [x0 + c, y1 - c], [x0, y1 - foot]),
        Seg::Line([x0, y1 - foot], [x0, y0 + foot]),
        Seg::Arc([x0, y0 + foot], [x0 + c, y0 + c], [x0 + foot, y0]),
    ]
}

/// How far the centre of an arc of radius `rc` through both walls' points
/// `foot` from a square corner stands from each wall: on the bisector,
/// `(c - foot)^2 + c^2 = rc^2`.
fn kinked_centre(rc: f64, foot: f64) -> f64 {
    (2.0 * rc)
        .mul_add(rc, -(foot * foot))
        .sqrt()
        .mul_add(0.5, 0.5 * foot)
}

/// The `w` by `h` by 20 block less the outline `segs` from `floor` up.
fn block_less(m: &mut Model, segs: &[Seg], floor: f64, (w, h): (f64, f64)) -> Shape {
    let block = prism(m, &rect(0.0, 0.0, w, h), 0.0, 20.0);
    let tool = prism(m, segs, floor, 30.0 - floor);
    let cut = ogeom_bool::cut(m, &block, &tool, T).unwrap().shape;
    explore_unique(m, &cut, ShapeType::Solid).unwrap()[0].clone()
}

/// The edges of `s` on the plane `z = floor` whose start, middle and end
/// satisfy `inside`.
fn loop_at(m: &Model, s: &Shape, floor: f64, inside: impl Fn(Point) -> bool) -> Vec<Shape> {
    explore_unique(m, s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            let (c, (a, b)) = ogeom_algo::placed_edge_curve(m, e, T).unwrap().unwrap();
            [a, 0.5 * (a + b), b].iter().all(|&t| {
                let p = c.point_at(t, T).unwrap();
                (p.z - floor).abs() < 1e-9 && inside(p)
            })
        })
        .collect()
}

/// Faces by kind: planes, cylinders, and the spheres' centres and radii.
fn faces_by_kind(m: &Model, s: &Shape) -> (usize, usize, Vec<(Point, f64)>) {
    let (mut planes, mut cylinders, mut spheres) = (0, 0, Vec::new());
    for f in explore_unique(m, s, ShapeType::Face).unwrap() {
        let data = m.node(&f).unwrap().data().as_face().unwrap();
        match m.geometry().surface(data.surface).unwrap() {
            SurfaceGeometry::Plane(_) => planes += 1,
            SurfaceGeometry::Cylinder(_) => cylinders += 1,
            SurfaceGeometry::Sphere(b) => spheres.push((b.sphere().centre(), b.sphere().radius())),
            // A pivot's turned spandrel.
            SurfaceGeometry::Revolution(_) => {}
            other => panic!("a face on {other:?}"),
        }
    }
    (planes, cylinders, spheres)
}

/// The corners' interior angles.
fn angles(corners: &[([f64; 2], f64)]) -> Vec<f64> {
    let n = corners.len();
    (0..n)
        .map(|i| {
            let p = corners[i].0;
            let (a, b) = (corners[(i + n - 1) % n].0, corners[(i + 1) % n].0);
            let (ax, ay) = (a[0] - p[0], a[1] - p[1]);
            let (bx, by) = (b[0] - p[0], b[1] - p[1]);
            (ax.mul_add(bx, ay * by) / (ax.hypot(ay) * bx.hypot(by))).acos()
        })
        .collect()
}

/// The section of a straight band.
fn section(r: f64) -> f64 {
    r * r * (1.0 - FRAC_PI_4)
}

/// The fill at one stopped corner whose walls stand `theta` apart and
/// leave `air` of the kite in the air: `r air - (pi - theta) r^3 / 3`.
fn stopped_piece(r: f64, theta: f64, air: f64) -> f64 {
    r.mul_add(air, -(PI - theta) * r.powi(3) / 3.0)
}

/// The kite's area in the air beside a corner arc of radius `rc` tangent
/// to walls `theta` apart.
fn tangent_air(r: f64, rc: f64, theta: f64) -> f64 {
    (r * r - rc * rc) / (theta / 2.0).tan() + (PI - theta) * rc * rc / 2.0
}

/// Where two sharp square corners' bands cross, outside both rounds: the
/// two spandrels' common part, `int_0^r (r - sqrt(r^2 - u^2))^2 du`.
fn mitre(r: f64) -> f64 {
    r.powi(3) * (5.0 / 3.0 - FRAC_PI_2)
}

/// The fill of a floor loop at radius `r` round the convex polygon
/// `corners`: each rounded corner stopped, each sharp square corner
/// mitred, each band run between its ends.
fn fill_of(corners: &[([f64; 2], f64)], r: f64) -> f64 {
    let n = corners.len();
    let theta = angles(corners);
    let mut fill = 0.0;
    for i in 0..n {
        let j = (i + 1) % n;
        let (p, w) = (corners[i].0, corners[j].0);
        let cut = |k: usize| {
            if corners[k].1 == 0.0 {
                0.0
            } else {
                r / (theta[k] / 2.0).tan()
            }
        };
        fill += section(r) * ((w[0] - p[0]).hypot(w[1] - p[1]) - cut(i) - cut(j));
        if corners[i].1 == 0.0 {
            assert!(
                (theta[i] - FRAC_PI_2).abs() < 1e-12,
                "a sharp corner off square"
            );
            fill -= mitre(r);
        } else {
            fill += stopped_piece(r, theta[i], tangent_air(r, corners[i].1, theta[i]));
        }
    }
    fill
}

/// Each stopped ball's centre: on the corner's bisector `r / sin(theta /
/// 2)` from it, `r` above the floor at `floor`.
fn centres(corners: &[([f64; 2], f64)], r: f64, floor: f64) -> Vec<Point> {
    let n = corners.len();
    let theta = angles(corners);
    (0..n)
        .filter(|&i| corners[i].1 > 0.0)
        .map(|i| {
            let p = corners[i].0;
            let unit = |q: [f64; 2]| {
                let (dx, dy) = (q[0] - p[0], q[1] - p[1]);
                let l = dx.hypot(dy);
                [dx / l, dy / l]
            };
            let (a, b) = (
                unit(corners[(i + n - 1) % n].0),
                unit(corners[(i + 1) % n].0),
            );
            let bis = [a[0] + b[0], a[1] + b[1]];
            let l = bis[0].hypot(bis[1]);
            let d = r / (theta[i] / 2.0).sin();
            Point::new(p[0] + bis[0] / l * d, p[1] + bis[1] / l * d, floor + r)
        })
        .collect()
}

/// The pocket `corners` cut 8 deep into the top of a 60 by 60 by 20 block,
/// and its floor loop.
fn pocketed(m: &mut Model, corners: &[([f64; 2], f64)]) -> (Shape, Vec<Shape>) {
    let p = block_less(m, &rounded_outline(corners), 12.0, (60.0, 60.0));
    let floor = loop_at(m, &p, 12.0, |q| {
        q.x > 0.5 && q.x < 59.5 && q.y > 0.5 && q.y < 59.5
    });
    (p, floor)
}

/// A valid solid `fill` more than `base`, within 1e-6 of the block's
/// volume (every face is a closed form, and a ball misplaced or a corner
/// left open moves the volume by a share of `r^3`, far past that), with a
/// sphere of radius `r` about each of `balls`, once each.
fn stops_as_by_hand(
    what: &str,
    m: &Model,
    s: &Shape,
    base: f64,
    fill: f64,
    r: f64,
    balls: &[Point],
) {
    fills_as_by_hand(what, m, s, base, fill);
    let (_, _, spheres) = faces_by_kind(m, s);
    assert_eq!(spheres.len(), balls.len(), "{what}: spheres {spheres:?}");
    for c in balls {
        let on = spheres
            .iter()
            .filter(|(at, radius)| at.distance(*c) < 1e-6 && (radius - r).abs() < 1e-9)
            .count();
        assert_eq!(on, 1, "{what}: one ball about {c:?} in {spheres:?}");
    }
}

/// A valid solid `fill` more than `base`, its volume integrated on its
/// faces' own surfaces, not on a mesh: a deflection of nought at the
/// default chord and at a fine one, the two alike and within 1e-6 of the
/// block's volume of `fill`. A face whose trim the closed forms do not
/// take leaves the volume to the mesh, off by the chord over the faces.
fn fills_as_by_hand(what: &str, m: &Model, s: &Shape, base: f64, fill: f64) {
    let found = ogeom_algo::check(m, s, T).unwrap();
    assert!(found.is_valid(), "{what}: {found}");
    let fine = ogeom_mesh::Deflection {
        chord: 1e-3,
        ..ogeom_mesh::Deflection::default()
    };
    let mut got = Vec::new();
    for at in [ogeom_mesh::Deflection::default(), fine] {
        let measured = ogeom_algo::volume_properties(m, s, at, T).unwrap();
        assert!(
            measured.deflection == 0.0,
            "{what}: measured on a mesh at {}",
            measured.deflection
        );
        got.push(measured.mass - base);
    }
    assert!(
        (got[0] - fill).abs() < 1e-6 * base && (got[1] - got[0]).abs() < 1e-9 * base,
        "{what}: fill {got:?}, by hand {fill}"
    );
}

/// The square-cornered 20 by 14 pocket at `(10, 10)` with every corner
/// rounded at `rc`.
fn rectangle(rc: [f64; 4]) -> Vec<([f64; 2], f64)> {
    vec![
        ([10.0, 10.0], rc[0]),
        ([30.0, 10.0], rc[1]),
        ([30.0, 24.0], rc[2]),
        ([10.0, 24.0], rc[3]),
    ]
}

fn builds_as_by_hand(what: &str, corners: &[([f64; 2], f64)], r: f64) {
    let mut m = Model::new();
    let (p, floor) = pocketed(&mut m, corners);
    let base = volume(&m, &p);
    let s = BlendRequest::new()
        .round(floor, r)
        .build(&mut m, &p, T)
        .unwrap_or_else(|e| panic!("{what}: {e}"))
        .shape;
    stops_as_by_hand(
        what,
        &m,
        &s,
        base,
        fill_of(corners, r),
        r,
        &centres(corners, r, 12.0),
    );
}

/// Corner rounds from a hair above nought to a hair under the radius: each
/// ball stops against both walls, its sphere about `(10 + r, 10 + r, 12 +
/// r)` and the like, and the pocket fills as by hand.
#[test]
fn a_floor_loop_wider_than_its_corner_rounds_stops_the_ball_against_both_walls() {
    for rc in [0.01, 1.0, 2.0, 3.0, 3.99] {
        builds_as_by_hand(&format!("rc {rc}"), &rectangle([rc; 4]), 4.0);
    }
}

/// Corner rounds a thousandth under the ball's radius: the stopped ball
/// passes each arc's end `sqrt(r^2 + d^2) - r` off, 1.25e-7 for feet `d =
/// 0.001` past it, and the flat at its centre's height pinches to that.
/// The fill does not build there and is refused by name, the pinch given.
#[test]
fn a_corner_round_a_hair_under_the_radius_is_refused_by_name() {
    let mut m = Model::new();
    let (p, floor) = pocketed(&mut m, &rectangle([3.999; 4]));
    let got = BlendRequest::new().round(floor, 4.0).build(&mut m, &p, T);
    let Err(e) = got else {
        panic!("built");
    };
    assert!(
        e.to_string()
            .contains("the width of the flat at its centre's height"),
        "{e}"
    );
}

/// Walls at 63.4 and 116.6 degrees: the kite at the acute corners is long
/// and at the obtuse ones short; each band runs between the planes through
/// the balls' centres.
#[test]
fn walls_at_acute_and_obtuse_angles_stop_the_ball_alike() {
    let corners = vec![
        ([10.0, 10.0], 2.0),
        ([34.0, 10.0], 2.0),
        ([44.0, 30.0], 2.0),
        ([20.0, 30.0], 2.0),
    ];
    builds_as_by_hand("parallelogram", &corners, 4.0);
}

/// Corners rounded at four radii, each under the ball's.
#[test]
fn corners_of_different_radii_each_stop_the_ball() {
    builds_as_by_hand("mixed", &rectangle([1.0, 2.0, 3.0, 3.5]), 4.0);
}

/// One corner rounded and three sharp: the rounded one stops the ball, and
/// at each sharp one the two bands run on to the far wall and cross.
#[test]
fn one_rounded_corner_stops_the_ball_and_the_sharp_ones_mitre() {
    builds_as_by_hand("one rounded", &rectangle([2.0, 0.0, 0.0, 0.0]), 4.0);
}

/// An L-shaped pocket: five rounded corners stop the ball, and at the
/// sharp reflex corner the ball pivots on the walls' edge, the spandrel
/// turned a quarter about it (`pi / 2` times its first moment about the
/// wall, `r^3 (5 / 6 - pi / 4)`, by Pappus).
#[test]
fn an_l_shaped_pocket_pivots_at_its_reflex_corner_and_stops_at_the_others() {
    let r = 4.0_f64;
    let corners = vec![
        ([10.0, 10.0], 2.0),
        ([40.0, 10.0], 2.0),
        ([40.0, 25.0], 2.0),
        ([25.0, 25.0], 0.0),
        ([25.0, 45.0], 2.0),
        ([10.0, 45.0], 2.0),
    ];
    let mut m = Model::new();
    let (p, floor) = pocketed(&mut m, &corners);
    let base = volume(&m, &p);
    let s = BlendRequest::new()
        .round(floor, r)
        .build(&mut m, &p, T)
        .unwrap()
        .shape;
    // Bands: 30 - 8, 15 - 8, 15 - 4, 20 - 4, 15 - 8, 35 - 8.
    let bands = section(r) * 90.0;
    let stopped = 5.0 * stopped_piece(r, FRAC_PI_2, tangent_air(r, 2.0, FRAC_PI_2));
    let pivot = FRAC_PI_2 * r.powi(3) * (5.0 / 6.0 - FRAC_PI_4);
    let balls = [
        Point::new(14.0, 14.0, 16.0),
        Point::new(36.0, 14.0, 16.0),
        Point::new(36.0, 21.0, 16.0),
        Point::new(21.0, 41.0, 16.0),
        Point::new(14.0, 41.0, 16.0),
    ];
    stops_as_by_hand("L", &m, &s, base, bands + stopped + pivot, r, &balls);
}

/// The kinked corner's fill: the arc of radius `rc` meets each wall
/// `foot` from the square corner at a kink, its centre `c` from both walls;
/// the material between it and the walls is the square `foot` by `c`
/// twice less the sector, `foot c - phi rc^2 / 2`, with `cos(phi) = -2 c
/// (foot - c) / rc^2`.
fn kinked_fill(rc: f64, foot: f64, r: f64) -> f64 {
    let c = kinked_centre(rc, foot);
    let phi = (-2.0 * c * (foot - c) / (rc * rc)).acos();
    let material = foot.mul_add(c, -phi * rc * rc / 2.0);
    section(r) * 2.0f64.mul_add(14.0 - 2.0 * r, 2.0 * (20.0 - 2.0 * r))
        + 4.0 * stopped_piece(r, FRAC_PI_2, r.mul_add(r, -material))
}

/// Corner arcs meeting the walls at kinks 5e-5 and 5e-3 rad off tangent
/// stop the ball as the tangent arc does, and their fill closes on the
/// tangent corner's as the kink closes.
#[test]
fn a_kinked_corner_stops_the_ball_as_the_tangent_one_does() {
    let r = 4.0;
    let tangent = fill_of(&rectangle([2.0; 4]), r);
    for foot in [1.9999, 1.99] {
        let mut m = Model::new();
        let p = block_less(
            &mut m,
            &kinked_outline(10.0, 10.0, 30.0, 24.0, 2.0, foot),
            12.0,
            (40.0, 34.0),
        );
        let base = volume(&m, &p);
        let floor = loop_at(&m, &p, 12.0, |q| {
            q.x > 9.0 && q.x < 31.0 && q.y > 9.0 && q.y < 25.0
        });
        assert_eq!(floor.len(), 8);
        let s = BlendRequest::new()
            .round(floor, r)
            .build(&mut m, &p, T)
            .unwrap_or_else(|e| panic!("foot {foot}: {e}"))
            .shape;
        let want = kinked_fill(2.0, foot, r);
        let balls = centres(&rectangle([2.0; 4]), r, 12.0);
        stops_as_by_hand(&format!("foot {foot}"), &m, &s, base, want, r, &balls);
        assert!(
            (want - tangent).abs() < 20.0 * (2.0 - foot),
            "foot {foot}: {want} against the tangent corner's {tangent}"
        );
    }
}

/// Corner rounds of 4 and floor loops at 3.99, 4, 4.01 and 4.1: under
/// the corners' radius each corner is a torus band (Pappus on the floor's
/// spandrel about the corner's axis), at it an eighth of a ball, over it
/// the stopped corner; the fill runs on through all three.
#[test]
fn the_fill_runs_on_as_the_radius_passes_the_corners() {
    let rc = 4.0_f64;
    let corners = rectangle([rc; 4]);
    let mut last: Option<(f64, f64)> = None;
    for r in [3.99, 4.0, 4.01, 4.1] {
        let mut m = Model::new();
        let (p, floor) = pocketed(&mut m, &corners);
        let base = volume(&m, &p);
        let s = BlendRequest::new()
            .round(floor, r)
            .build(&mut m, &p, T)
            .unwrap_or_else(|e| panic!("r {r}: {e}"))
            .shape;
        let found = ogeom_algo::check(&m, &s, T).unwrap();
        assert!(found.is_valid(), "r {r}: {found}");
        let fill = volume(&m, &s) - base;
        let want = if r < rc {
            let centroid = r * 3.0_f64.mul_add(-PI, 10.0) / (3.0 * (4.0 - PI));
            section(r) * (2.0 * (20.0 - 2.0 * rc) + 2.0 * (14.0 - 2.0 * rc))
                + 4.0 * FRAC_PI_2 * section(r) * (rc - centroid)
        } else {
            fill_of(&corners, r)
        };
        assert!(
            (fill - want).abs() < 1e-6 * base,
            "r {r}: fill {fill}, by hand {want}"
        );
        if let Some((r0, f0)) = last {
            // The fill grows no faster than the floor's whole rim sweeps.
            assert!(
                (fill - f0).abs() < 200.0 * (r - r0),
                "from r {r0} to {r}: {f0} to {fill}"
            );
        }
        last = Some((r, fill));
    }
}

/// A hole through the floor clear of every band and corner leaves the
/// stops as they are; one under a corner's fill is refused by name, so no
/// piece is fused into it.
#[test]
fn a_floor_hole_under_a_corners_fill_is_refused_and_one_clear_of_it_is_not() {
    let r = 4.0;
    let corners = rectangle([2.0; 4]);
    for (at, builds) in [
        ([20.0, 17.0], true),
        ([12.0, 12.0], false),
        ([14.0, 14.0], false),
    ] {
        let mut m = Model::new();
        let (p, _) = pocketed(&mut m, &corners);
        let disc = [
            Seg::Arc([at[0] + 0.5, at[1]], at, [at[0] - 0.5, at[1]]),
            Seg::Arc([at[0] - 0.5, at[1]], at, [at[0] + 0.5, at[1]]),
        ];
        let drill = prism(&mut m, &disc, -1.0, 30.0);
        let p = ogeom_bool::cut(&mut m, &p, &drill, T).unwrap().shape;
        let p = explore_unique(&m, &p, ShapeType::Solid).unwrap()[0].clone();
        let base = volume(&m, &p);
        let floor = loop_at(&m, &p, 12.0, |q| {
            (q.x - at[0]).hypot(q.y - at[1]) > 1.0
                && q.x > 0.5
                && q.x < 59.5
                && q.y > 0.5
                && q.y < 59.5
        });
        assert_eq!(floor.len(), 8);
        let got = BlendRequest::new().round(floor, r).build(&mut m, &p, T);
        if builds {
            let s = got.unwrap().shape;
            stops_as_by_hand(
                "clear",
                &m,
                &s,
                base,
                fill_of(&corners, r),
                r,
                &centres(&corners, r, 12.0),
            );
        } else {
            let Err(e) = got else {
                panic!("hole at {at:?}: built");
            };
            assert!(
                e.to_string()
                    .contains("stops against both walls at a corner face tighter than the radius"),
                "hole at {at:?}: {e}"
            );
        }
    }
}

/// The pocket placed: turned a third of a turn about a slanted axis,
/// mirrored, and moved 1e5 off the origin. Each is read where it stands,
/// and fills as by hand about the balls carried with it.
#[test]
fn a_placed_pocket_stops_the_ball_where_it_stands() {
    let r = 4.0;
    let corners = rectangle([2.0; 4]);
    let turn = Transform::rotation(
        Axis {
            location: Point::new(3.0, -2.0, 1.0),
            direction: Direction::new(Vector::new(1.0, 2.0, 2.0), T).unwrap(),
        },
        2.0 * PI / 3.0,
    );
    let mirror = Transform::plane_mirror(Point::new(5.0, 0.0, 0.0), Direction::X);
    let far = Transform::translation(Vector::new(1e5, -1e5, 1e5));
    for (what, place) in [("mirrored", mirror), ("far", far), ("turned", turn)] {
        let mut m = Model::new();
        let (p, _) = pocketed(&mut m, &corners);
        let base = volume(&m, &p);
        let datum = m.add_datum(place);
        let placed = p.located(Location::of(datum));
        let floor: Vec<Shape> = explore_unique(&m, &placed, ShapeType::Edge)
            .unwrap()
            .into_iter()
            .filter(|e| {
                let (c, (a, b)) = ogeom_algo::placed_edge_curve(&m, e, T).unwrap().unwrap();
                [a, 0.5 * (a + b), b].iter().all(|&t| {
                    let q = place.inverse().unwrap().apply(c.point_at(t, T).unwrap());
                    (q.z - 12.0).abs() < 1e-6 && q.x > 0.5 && q.x < 59.5 && q.y > 0.5 && q.y < 59.5
                })
            })
            .collect();
        assert_eq!(floor.len(), 8, "{what}");
        let s = BlendRequest::new()
            .round(floor, r)
            .build(&mut m, &placed, T)
            .unwrap_or_else(|e| panic!("{what}: {e}"))
            .shape;
        let balls: Vec<Point> = centres(&corners, r, 12.0)
            .into_iter()
            .map(|c| place.apply(c))
            .collect();
        stops_as_by_hand(what, &m, &s, base, fill_of(&corners, r), r, &balls);
    }
}

/// A pocket 7 wide under a ball of radius 4: a ball stopped at a corner
/// would stand in the facing wall, so none stops, and the tangent corners
/// are refused by name. A loop whose narrow-passage strategies are all off
/// is refused by name where a ball stops.
#[test]
fn a_ball_that_cannot_stop_clear_is_refused_by_name() {
    let mut m = Model::new();
    let (p, floor) = pocketed(
        &mut m,
        &[
            ([10.0, 10.0], 2.0),
            ([30.0, 10.0], 2.0),
            ([30.0, 17.0], 2.0),
            ([10.0, 17.0], 2.0),
        ],
    );
    let got = BlendRequest::new()
        .round(floor, 4.0)
        .build(&mut m.clone(), &p, T);
    let Err(e) = got else {
        panic!("narrow pocket built");
    };
    assert!(
        e.to_string().contains("is wider than the corner's round"),
        "{e}"
    );
    let (p, floor) = pocketed(&mut m, &rectangle([2.0; 4]));
    let got = BlendRequest::new()
        .round(floor, 4.0)
        .overflow(Overflow::none())
        .build(&mut m, &p, T);
    let Err(e) = got else {
        panic!("built with every narrow-passage strategy off");
    };
    assert!(
        e.to_string()
            .contains("every narrow-passage strategy is off"),
        "{e}"
    );
}

/// The 60 x 40 x 20 block less the 30 x 20 pocket `depth` deep at (15, 10),
/// its upright corners rounded at `corner`, and its floor loop, less any
/// edge within 1 of `hole`.
fn deep(m: &mut Model, depth: f64, corner: f64, hole: Option<[f64; 2]>) -> (Shape, Vec<Shape>) {
    let segs = rounded_outline(&[
        ([15.0, 10.0], corner),
        ([45.0, 10.0], corner),
        ([45.0, 30.0], corner),
        ([15.0, 30.0], corner),
    ]);
    let mut p = block_less(m, &segs, 20.0 - depth, (60.0, 40.0));
    if let Some(at) = hole {
        let disc = [
            Seg::Arc([at[0] + 0.5, at[1]], at, [at[0] - 0.5, at[1]]),
            Seg::Arc([at[0] - 0.5, at[1]], at, [at[0] + 0.5, at[1]]),
        ];
        let drill = prism(m, &disc, -1.0, 30.0);
        p = ogeom_bool::cut(m, &p, &drill, T).unwrap().shape;
        p = explore_unique(m, &p, ShapeType::Solid).unwrap()[0].clone();
    }
    let floor = loop_at(m, &p, 20.0 - depth, |q| {
        q.x > 14.5
            && q.x < 45.5
            && q.y > 9.5
            && q.y < 30.5
            && hole.is_none_or(|h| (q.x - h[0]).hypot(q.y - h[1]) > 1.0)
    });
    (p, floor)
}

/// A pocket exactly as deep as the radius, its loop asked at its corners'
/// radius or past it: the ball touches the walls at their top edges, the
/// rounds would take the whole walls, and that is refused by name.
#[test]
fn a_pocket_as_deep_as_the_radius_is_refused_by_name() {
    for (depth, corner, r) in [(5.0, 5.0, 5.0), (4.0, 2.0, 4.0), (8.0, 5.0, 8.0)] {
        let mut m = Model::new();
        let (p, floor) = deep(&mut m, depth, corner, None);
        assert_eq!(floor.len(), 8);
        let got = BlendRequest::new().round(floor, r).build(&mut m, &p, T);
        let Err(e) = got else {
            panic!("depth {depth} r {r}: built");
        };
        assert!(
            e.to_string().contains("no taller than the radius"),
            "depth {depth} r {r}: {e}"
        );
    }
}

/// A hole through the floor at the foot of a corner's ball, the loop at
/// the corners' radius: the ball would rest on the hole's mouth, and the
/// refusal names the contact falling in an opening of the floor, the
/// setback read to six places.
#[test]
fn a_hole_under_a_corners_ball_is_refused_naming_the_opening() {
    let mut m = Model::new();
    let (p, floor) = deep(&mut m, 8.0, 5.0, Some([20.0, 15.0]));
    assert_eq!(floor.len(), 8);
    let got = BlendRequest::new().round(floor, 5.0).build(&mut m, &p, T);
    let Err(e) = got else {
        panic!("built");
    };
    assert!(
        e.to_string().contains("sets back 5.000000 across a face that does not reach so far (its contact falls past the face's side or in an opening of it)"),
        "{e}"
    );
}

/// The largest radius the pocket rounded at 2 reads agrees with what
/// builds: the size it reports builds, the size it found refused does not,
/// and a size it found building again does. Each corner is a torus band
/// under 2, an eighth of a ball at 2 and stops the ball past it; just past
/// 2 the flat at the ball's centre's height pinches and the loop is
/// refused, and past 7 the stopped ball stands in the facing wall.
#[test]
#[ignore = "heavy: about 40 builds"]
fn the_largest_radius_reading_agrees_with_what_builds() {
    let mut m = Model::new();
    let (p, floor) = pocketed(&mut m, &rectangle([2.0; 4]));
    let request = BlendRequest::new().round(floor.clone(), 1.0);
    let found = request.limit(&m, &p, Vary::Scale, 7.5, T).unwrap();
    let builds = |r: f64| {
        BlendRequest::new()
            .round(floor.clone(), r)
            .build(&mut m.clone(), &p, T)
            .is_ok()
    };
    let size = found.size.expect("a size builds");
    assert!(builds(size), "{found:?}");
    if let Some(refused) = found.refused {
        assert!(!builds(refused), "{found:?}");
    }
    if let Some(again) = found.builds_again {
        assert!(builds(again), "{found:?}");
    }
    assert_eq!(
        request.seat(&m, &p, Vary::Scale, 7.5, T).unwrap(),
        found.seat
    );
    assert!(builds(4.0) && builds(6.9) && !builds(7.1), "{found:?}");
}

/// The fill of a floor loop at radius `r` round the convex polygon
/// `corners`, every corner rounded at or past `r`: each corner a torus
/// band turned `pi - theta` about its axis, the spandrel's first moment
/// about the wall `r^3 (5 / 6 - pi / 4)` (Pappus), each band run between
/// the arcs' ends.
fn turned_fill(corners: &[([f64; 2], f64)], r: f64) -> f64 {
    let n = corners.len();
    let theta = angles(corners);
    let mut fill = 0.0;
    for i in 0..n {
        let j = (i + 1) % n;
        let (p, w) = (corners[i].0, corners[j].0);
        let cut = |k: usize| corners[k].1 / (theta[k] / 2.0).tan();
        fill += section(r) * ((w[0] - p[0]).hypot(w[1] - p[1]) - cut(i) - cut(j));
        let moment = r.powi(3) * (5.0 / 6.0 - FRAC_PI_4);
        fill += (PI - theta[i]) * corners[i].1.mul_add(section(r), -moment);
    }
    fill
}

/// The parallelogram pocket with walls at 63.4 and 116.6 degrees, every
/// corner rounded at `rc`.
fn parallelogram(rc: f64) -> Vec<([f64; 2], f64)> {
    vec![
        ([10.0, 10.0], rc),
        ([34.0, 10.0], rc),
        ([44.0, 30.0], rc),
        ([20.0, 30.0], rc),
    ]
}

/// How far under the radius the sweep below rounds the corners: down to a
/// tenth, through each thousandth to one, on to a ten millionth, at the
/// radius, and past it.
const UNDER: [f64; 18] = [
    0.1, 0.01, 0.009, 0.008, 0.007, 0.006, 0.005, 0.004, 0.003, 0.002, 0.001, 1e-4, 1e-5, 1e-6,
    1e-7, 0.0, -1e-7, -1e-3,
];

/// The refusal where the boolean fusing a band or a corner's piece into
/// the solid declines: what it reads as a contact over a region of faces
/// it does not recognise as coincident, where a corner face's end stands a
/// hair inside the ball's feet.
const BOOLEAN_DECLINES: &str =
    "the boolean fusing a band or the corner's piece into the solid refuses";

/// The refusal where the stopped ball passes a corner face's ends too
/// close for its surface's hull to prove it clear.
const NOT_PROVED_CLEAR: &str = "is not proved clear of the corner face by its surface's hull";

/// Corner rounds swept from a tenth under the radius to a thousandth past
/// it, under radii 4 and 2 and with walls at 63.4 and 116.6 degrees: each
/// round builds, its volume integrated on its exact surfaces at the
/// default chord and a fine one, as by hand (the stopped corner under the
/// radius, the turned band at it and past it), or is refused naming why.
/// Past the radius by a ten millionth the engine builds no round of that
/// kind (as before the stopped corner); with the feet within the
/// confusion distance of the arc's ends no ball stops, and the loop is
/// read as wider than its corners; otherwise a hair under the radius the
/// boolean declines or the ball is not proved clear of the corner face.
/// A tenth and a hundredth under build in every case.
#[test]
#[ignore = "heavy: 54 builds"]
fn corner_rounds_swept_up_to_the_radius_build_as_by_hand_or_are_refused_by_name() {
    let rectangle_of = |rc: f64| rectangle([rc; 4]);
    for (what, corners_of, r) in [
        (
            "square r 4",
            &rectangle_of as &dyn Fn(f64) -> Vec<([f64; 2], f64)>,
            4.0,
        ),
        ("square r 2", &rectangle_of, 2.0),
        ("slanted r 4", &parallelogram, 4.0),
    ] {
        for under in UNDER {
            let rc: f64 = r - under;
            let corners = corners_of(rc);
            let case = format!("{what} rc {rc}");
            let mut m = Model::new();
            let (p, floor) = pocketed(&mut m, &corners);
            let base = volume(&m, &p);
            let got = BlendRequest::new().round(floor, r).build(&mut m, &p, T);
            let theta = angles(&corners);
            // How far the ball's feet stand past the arcs' ends, at least.
            let past = theta
                .iter()
                .map(|t| under / (t / 2.0).tan())
                .fold(f64::INFINITY, f64::min);
            match got {
                Ok(built) if rc < r => stops_as_by_hand(
                    &case,
                    &m,
                    &built.shape,
                    base,
                    fill_of(&corners, r),
                    r,
                    &centres(&corners, r, 12.0),
                ),
                Ok(built) => {
                    fills_as_by_hand(&case, &m, &built.shape, base, turned_fill(&corners, r))
                }
                Err(e) => {
                    let e = e.to_string();
                    assert!(under < 0.01, "{case}: {e}");
                    let named = if rc > r {
                        e.contains("builds no round of this kind")
                    } else if past <= 2.0 * T.confusion() {
                        e.contains("is wider than the corner's round")
                    } else {
                        e.contains(BOOLEAN_DECLINES) || e.contains(NOT_PROVED_CLEAR)
                    };
                    assert!(named, "{case}: {e}");
                    println!("{case}: refused: {e}");
                    continue;
                }
            }
            println!("{case}: built");
        }
    }
}

/// An L whose arm is 7 wide under a ball of radius 4, its corners rounded
/// at 2 but the reflex one: the balls stop at the three corners of the
/// wide arm, but one stopped at either corner of the narrow end would
/// stand in the facing wall. Those corners are refused by name, as the
/// narrow end alone is, not mitred beside the stopped ones.
#[test]
fn an_l_whose_narrow_end_stops_no_ball_is_refused_by_name() {
    let narrow_l = [
        ([10.0, 10.0], 2.0),
        ([40.0, 10.0], 2.0),
        ([40.0, 17.0], 2.0),
        ([25.0, 17.0], 0.0),
        ([25.0, 40.0], 2.0),
        ([10.0, 40.0], 2.0),
    ];
    let alone = [
        ([25.0, 10.0], 2.0),
        ([40.0, 10.0], 2.0),
        ([40.0, 17.0], 2.0),
        ([25.0, 17.0], 2.0),
    ];
    for (what, corners) in [("L", &narrow_l[..]), ("narrow end", &alone[..])] {
        let mut m = Model::new();
        let (p, floor) = pocketed(&mut m, corners);
        let got = BlendRequest::new().round(floor, 4.0).build(&mut m, &p, T);
        let Err(e) = got else {
            panic!("{what}: built");
        };
        assert!(
            e.to_string().contains("is wider than the corner's round"),
            "{what}: {e}"
        );
    }
}

/// Triangles with corners of 30, 60 and 90 degrees and of 45, 45 and 90,
/// each rounded at 1 under a ball of radius 4: each ball stops against
/// both walls, the bands along the slanted walls standing clear of the far
/// corners their rooms' boxes square to the axes would reach.
#[test]
fn triangles_stop_the_ball_at_every_corner() {
    let t30 = (PI / 6.0).tan();
    builds_as_by_hand(
        "30 60 90",
        &[
            ([10.0, 10.0], 1.0),
            ([50.0, 10.0], 1.0),
            ([50.0, 40.0f64.mul_add(t30, 10.0)], 1.0),
        ],
        4.0,
    );
    builds_as_by_hand(
        "45 45 90",
        &[
            ([10.0, 10.0], 1.0),
            ([50.0, 10.0], 1.0),
            ([50.0, 50.0], 1.0),
        ],
        4.0,
    );
}

/// Corner rounds a millionth under the ball's radius: the stopped ball
/// passes each arc's end `d^2 / 8` off for feet `d = 1e-6` past it, which
/// the corner face's hull cannot tell from touching, and that is the
/// refusal's reason, the gap given. The gap, 1.25e-13, is a difference of
/// lengths near 4, so it is read to a few of their roundings.
#[test]
fn a_ball_too_near_the_corner_face_to_prove_clear_is_refused_by_name() {
    let mut m = Model::new();
    let (p, floor) = pocketed(&mut m, &rectangle([3.999_999; 4]));
    let got = BlendRequest::new().round(floor, 4.0).build(&mut m, &p, T);
    let Err(e) = got else {
        panic!("built");
    };
    let e = e.to_string();
    assert!(e.contains(NOT_PROVED_CLEAR), "{e}");
    let gap: f64 = e
        .split_once("ends ")
        .and_then(|(_, rest)| rest.split_once(" off"))
        .and_then(|(gap, _)| gap.parse().ok())
        .unwrap_or_else(|| panic!("no gap given: {e}"));
    let rounding = 16.0 * f64::EPSILON * 4.0;
    assert!((gap - 1.25e-13).abs() < rounding, "{gap:e}: {e}");
}

/// Each floor edge names the faces made from it: a wall's edge its band's
/// round, a corner's arc the stopped ball's sphere and the flat at its
/// centre's height, and no band's round, as no band runs over the corner.
#[test]
fn each_floor_edge_names_the_faces_made_from_it() {
    let mut m = Model::new();
    let (p, floor) = pocketed(&mut m, &rectangle([2.0; 4]));
    let built = BlendRequest::new()
        .round(floor.clone(), 4.0)
        .build(&mut m, &p, T)
        .unwrap();
    for e in &floor {
        let (curve, _) = ogeom_algo::placed_edge_curve(&m, e, T).unwrap().unwrap();
        let mut kinds: Vec<&str> = built
            .history
            .generated(e)
            .iter()
            .map(|f| {
                let data = m.node(f).unwrap().data().as_face().unwrap();
                match m.geometry().surface(data.surface).unwrap() {
                    SurfaceGeometry::Plane(_) => "flat",
                    SurfaceGeometry::Cylinder(_) => "round",
                    SurfaceGeometry::Sphere(_) => "sphere",
                    _ => "other",
                }
            })
            .collect();
        kinds.sort_unstable();
        let want: &[&str] = match curve {
            Curve::Line(_) => &["round"],
            _ => &["flat", "sphere"],
        };
        assert_eq!(kinds, want, "{curve:?}");
        assert!(built.history.is_deleted(e));
    }
}

/// A pocket whose corners are kinked arcs, turned a third of a turn about
/// a slanted axis: read where it stands, it stops the ball as unturned.
#[test]
fn a_turned_kinked_pocket_stops_the_ball_where_it_stands() {
    let r = 4.0;
    let turn = Transform::rotation(
        Axis {
            location: Point::new(3.0, -2.0, 1.0),
            direction: Direction::new(Vector::new(1.0, 2.0, 2.0), T).unwrap(),
        },
        2.0 * PI / 3.0,
    );
    let mut m = Model::new();
    let p = block_less(
        &mut m,
        &kinked_outline(10.0, 10.0, 30.0, 24.0, 2.0, 1.99),
        12.0,
        (40.0, 34.0),
    );
    let base = volume(&m, &p);
    let datum = m.add_datum(turn);
    let placed = p.located(Location::of(datum));
    let floor: Vec<Shape> = explore_unique(&m, &placed, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            let (c, (a, b)) = ogeom_algo::placed_edge_curve(&m, e, T).unwrap().unwrap();
            [a, 0.5 * (a + b), b].iter().all(|&t| {
                let q = turn.inverse().unwrap().apply(c.point_at(t, T).unwrap());
                (q.z - 12.0).abs() < 1e-6 && q.x > 9.0 && q.x < 31.0 && q.y > 9.0 && q.y < 25.0
            })
        })
        .collect();
    assert_eq!(floor.len(), 8);
    let s = BlendRequest::new()
        .round(floor, r)
        .build(&mut m, &placed, T)
        .unwrap()
        .shape;
    let balls: Vec<Point> = centres(&rectangle([2.0; 4]), r, 12.0)
        .into_iter()
        .map(|c| turn.apply(c))
        .collect();
    stops_as_by_hand(
        "turned kinked",
        &m,
        &s,
        base,
        kinked_fill(2.0, 1.99, r),
        r,
        &balls,
    );
}

/// An island standing 3 tall on the floor, a cylinder of radius `rad`
/// about `at`, and the floor loop of the pocket round it, the island's foot
/// left out.
fn islanded(m: &mut Model, at: [f64; 2], rad: f64) -> (Shape, Vec<Shape>) {
    let (p, _) = pocketed(m, &rectangle([2.0; 4]));
    let disc = [
        Seg::Arc([at[0] + rad, at[1]], at, [at[0] - rad, at[1]]),
        Seg::Arc([at[0] - rad, at[1]], at, [at[0] + rad, at[1]]),
    ];
    let island = prism(m, &disc, 11.0, 4.0);
    let p = ogeom_bool::fuse(m, &p, &island, T).unwrap().shape;
    let p = explore_unique(m, &p, ShapeType::Solid).unwrap()[0].clone();
    let floor = loop_at(m, &p, 12.0, |q| {
        (q.x - at[0]).hypot(q.y - at[1]) > rad + 0.01
            && q.x > 0.5
            && q.x < 59.5
            && q.y > 0.5
            && q.y < 59.5
    });
    (p, floor)
}

/// An island in the pocket. Clear of the bands and the stopped corners it
/// changes nothing. One standing in the ball at a corner but clear of the
/// fill makes that ball meet another face, which the stopped corner
/// refuses; the request then builds on a copy with the island set aside,
/// and the island is put back where the fill provably stays clear of it
/// (amendment "features standing apart"), so it fills as without it. One in
/// the air of a corner's kite outside that ball, where the corner's piece
/// would be fused, is refused by name.
#[test]
fn an_island_beside_a_stopped_ball_is_set_aside_or_refused_by_name() {
    let r = 4.0;
    let corners = rectangle([2.0; 4]);
    for at in [[20.0, 17.0], [15.5, 15.5]] {
        let mut m = Model::new();
        let (p, floor) = islanded(&mut m, at, 0.5);
        assert_eq!(floor.len(), 8, "{at:?}");
        let base = volume(&m, &p);
        let s = BlendRequest::new()
            .round(floor, r)
            .build(&mut m, &p, T)
            .unwrap_or_else(|e| panic!("island at {at:?}: {e}"))
            .shape;
        let what = format!("island at {at:?}");
        stops_as_by_hand(
            &what,
            &m,
            &s,
            base,
            fill_of(&corners, r),
            r,
            &centres(&corners, r, 12.0),
        );
    }
    let mut m = Model::new();
    let (p, floor) = islanded(&mut m, [10.9, 10.9], 0.15);
    assert_eq!(floor.len(), 8);
    let got = BlendRequest::new().round(floor, r).build(&mut m, &p, T);
    let Err(e) = got else {
        panic!("island in the kite: built");
    };
    assert!(
        e.to_string().contains(
            "other faces of the solid stand where the fill between the ball and the corner"
        ),
        "{e}"
    );
}

/// A pocket 8.5 wide under a ball of radius 4, its corners rounded at 2:
/// the two balls stopped at each short wall's ends touch it 4 apart along
/// its 4.5 between the arcs, and a band half a unit long runs between
/// them; each corner's piece and the short band fuse alike.
#[test]
fn two_balls_stopped_at_one_short_wall_each_fill_as_by_hand() {
    builds_as_by_hand(
        "8.5 wide",
        &[
            ([10.0, 10.0], 2.0),
            ([30.0, 10.0], 2.0),
            ([30.0, 18.5], 2.0),
            ([10.0, 18.5], 2.0),
        ],
        4.0,
    );
}
