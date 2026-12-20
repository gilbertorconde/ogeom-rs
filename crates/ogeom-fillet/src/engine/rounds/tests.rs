#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]
use super::super::{Request, run};
use ogeom_core::Tolerances;
use ogeom_math::Frame;
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

fn volume(m: &Model, s: &Shape) -> f64 {
    let fine = ogeom_mesh::Deflection {
        chord: 1e-5,
        ..ogeom_mesh::Deflection::default()
    };
    ogeom_algo::volume_properties(m, s, fine, T).unwrap().mass
}

fn rounded(edges: impl Fn(&[Shape]) -> Vec<Shape>, r: f64) -> (Model, Option<Shape>) {
    let mut m = Model::new();
    let s = ogeom_algo::make_box(&mut m, Frame::WORLD, (10.0, 8.0, 6.0), T)
        .unwrap()
        .shape;
    let all = explore_unique(&m, &s, ShapeType::Edge).unwrap();
    let asked: Vec<(Shape, f64)> = edges(&all).into_iter().map(|e| (e, r)).collect();
    let request = Request::from_rounds(&asked, T).unwrap();
    let built = run(&mut m, &s, &request, T).unwrap().map(|b| b.shape);
    if let Some(b) = &built {
        let found = ogeom_algo::check(&m, b, T).unwrap();
        assert!(found.is_valid(), "{:?}", found.problems);
    }
    (m, built)
}

/// A box with one edge rounded: two flush ends, the box less the
/// round's section `(1 - pi/4) r^2` along the edge.
#[test]
fn one_round_ends_flush_in_the_box() {
    let (m, built) = rounded(|all| vec![all[0].clone()], 1.5);
    let built = built.unwrap();
    assert_eq!(
        explore_unique(&m, &built, ShapeType::Edge).unwrap().len(),
        15
    );
    let v = volume(&m, &built);
    let lost = (1.0 - core::f64::consts::FRAC_PI_4) * 1.5 * 1.5;
    let edge_lengths = [10.0, 8.0, 6.0];
    let want: Vec<f64> = edge_lengths.iter().map(|l| 480.0 - lost * l).collect();
    assert!(
        want.iter().any(|w| (v - w).abs() < 1e-6),
        "{v} not one of {want:?}"
    );
}

/// An L-shaped prism, its profile in the plane x = 0 swept 10 along
/// +x and stated in place, with its six sweep edges rounded: flush ends
/// on both caps, the concave edge's strip filling what the convex five
/// take off, the profile's area less `(1 - pi/4) r^2` per convex corner
/// and more per concave one, along the 10.
#[test]
fn sweep_rounds_end_flush_on_the_caps_convex_or_concave() {
    use ogeom_math::{Direction, Plane, Point, Vector};
    let mut m = Model::new();
    let profile = [
        (0.0, 0.0),
        (6.0, 0.0),
        (6.0, 2.0),
        (2.0, 2.0),
        (2.0, 5.0),
        (0.0, 5.0),
    ];
    let points: Vec<Point> = profile
        .iter()
        .map(|&(y, z)| Point::new(0.0, y, z))
        .collect();
    let wire = ogeom_algo::make_polygon(&mut m, &points, true, T)
        .unwrap()
        .shape;
    let plane = ogeom_geom::PlaneSurface::over(
        Plane::through(Point::ORIGIN, Direction::X),
        (-100.0, 100.0),
        (-100.0, 100.0),
    )
    .unwrap();
    let face = ogeom_algo::make_face(&mut m, plane.into(), &[wire], T)
        .unwrap()
        .shape;
    let swept = ogeom_algo::make_prism(&mut m, &face, Vector::new(10.0, 0.0, 0.0), T)
        .unwrap()
        .shape;
    let s = ogeom_algo::baked_shape(&mut m, &swept, T).unwrap().shape;
    let r = 0.5;
    let along: Vec<(Shape, f64)> = explore_unique(&m, &s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            let (a, b) = ogeom_algo::edge_vertices(&m, e).unwrap().unwrap();
            let at = |v: &Shape| {
                m.node(v)
                    .and_then(|n| n.data().as_vertex().map(|d| d.point))
                    .unwrap()
            };
            ((at(&a).x - at(&b).x).abs() - 10.0).abs() < 1e-9
        })
        .map(|e| (e, r))
        .collect();
    assert_eq!(along.len(), 6);
    let request = Request::from_rounds(&along, T).unwrap();
    let built = run(&mut m, &s, &request, T).unwrap().unwrap().shape;
    let corner = (1.0 - core::f64::consts::FRAC_PI_4) * r * r;
    let want = (18.0 - 5.0 * corner + corner) * 10.0;
    let v = volume(&m, &built);
    assert!((v - want).abs() < 1e-6, "{v} against {want}");
}

/// A 10 by 8 by 6 box rounded at half its least side has the four faces
/// 6 tall set back to lines, consumed, its upright strips over no length;
/// a hair less keeps them. Each is the exact rounded box, its inner box
/// `(10 - 2r, 8 - 2r, 6 - 2r)` swept by the ball.
#[test]
fn a_box_rounded_at_half_its_least_side_consumes_the_faces_across_it() {
    for r in [3.0, 2.9] {
        let (m, built) = rounded(<[Shape]>::to_vec, r);
        let (a, b, c) = (10.0 - 2.0 * r, 8.0 - 2.0 * r, 6.0 - 2.0 * r);
        let pi = core::f64::consts::PI;
        let want = a * b * c
            + 2.0 * r * (a * b + b * c + c * a)
            + pi * r * r * (a + b + c)
            + 4.0 / 3.0 * pi * r * r * r;
        let v = volume(&m, &built.unwrap());
        assert!((v - want).abs() < 1e-6, "r {r}: {v} against {want}");
    }
}

/// A 10 by 8 by 6 box's corner (10, 0, 6), its three edges rounded at
/// 1 and set back 1.5, 2 or 3 there (ADR 0001, §13 question 2): each
/// strip stops square to its edge at its setback, each face is trimmed
/// on its conic from one strip's rail to the next, and one patch closes
/// the six-sided opening, within the corner's faces. Valid, each edge
/// generating its strip; each strip exact clear of the corner's box (the
/// setback each way), so the volume lies between the box less them and
/// that less the corner box.
#[test]
fn a_box_corner_set_back_closes_its_opening_on_one_patch() {
    for setback in [1.5, 2.0, 3.0] {
        let mut m = Model::new();
        let s = ogeom_algo::make_box(&mut m, Frame::WORLD, (10.0, 8.0, 6.0), T)
            .unwrap()
            .shape;
        let corner = ogeom_math::Point::new(10.0, 0.0, 6.0);
        let vertex = explore_unique(&m, &s, ShapeType::Vertex)
            .unwrap()
            .into_iter()
            .find(|v| {
                m.node(v)
                    .and_then(|n| n.data().as_vertex().map(|d| d.point))
                    .is_some_and(|p| p.distance(corner) < 1e-9)
            })
            .unwrap();
        let edges: Vec<Shape> = explore_unique(&m, &s, ShapeType::Edge)
            .unwrap()
            .into_iter()
            .filter(|e| {
                let (a, b) = ogeom_algo::edge_vertices(&m, e).unwrap().unwrap();
                a.is_same(&vertex) || b.is_same(&vertex)
            })
            .collect();
        assert_eq!(edges.len(), 3);
        let asked: Vec<(Shape, f64)> = edges.iter().map(|e| (e.clone(), 1.0)).collect();
        let mut request = Request::from_rounds(&asked, T).unwrap();
        request.corners.push((
            vertex,
            crate::Setbacks {
                per_edge: Vec::new(),
                default: setback,
                continuity: ogeom_geom::Continuity::G1,
            },
        ));
        let built = run(&mut m, &s, &request, T)
            .unwrap()
            .expect("built by the engine");
        let found = ogeom_algo::check(&m, &built.shape, T).unwrap();
        assert!(found.is_valid(), "{:?}", found.problems);
        for e in &edges {
            assert!(!built.history.generated(e).is_empty(), "each strip");
        }
        let section = 1.0 - core::f64::consts::FRAC_PI_4;
        let strips = section * (10.0 + 8.0 + 6.0 - 3.0 * setback);
        let (hi, lo) = (480.0 - strips, 480.0 - strips - setback.powi(3));
        let v = volume(&m, &built.shape);
        assert!(
            v < hi && v > lo,
            "setback {setback}: {v} outside ({lo}, {hi})"
        );
    }
}

/// A 20 by 20 by 2 plate rounded on every edge a hair under half its
/// thickness: its sides set back to slivers `2 - 2r` wide (1.1e-7 and
/// 2e-6), within the sheet's reach but past the confusion distance, so
/// their points are merged and the curves meeting them widened to the
/// gap. Valid, and the exact rounded plate's volume within what the
/// slivers hold.
#[test]
fn a_plate_rounded_a_hair_under_half_its_thickness_keeps_its_sides_as_slivers() {
    for r in [0.999_999_943_436_093_7, 0.999_999] {
        let mut m = Model::new();
        let s = ogeom_algo::make_box(&mut m, Frame::WORLD, (20.0, 20.0, 2.0), T)
            .unwrap()
            .shape;
        let asked: Vec<(Shape, f64)> = explore_unique(&m, &s, ShapeType::Edge)
            .unwrap()
            .into_iter()
            .map(|e| (e, r))
            .collect();
        let request = Request::from_rounds(&asked, T).unwrap();
        let built = run(&mut m, &s, &request, T).unwrap().unwrap().shape;
        let found = ogeom_algo::check(&m, &built, T).unwrap();
        assert!(found.is_valid(), "{:?}", found.problems);
        let (a, c) = (20.0 - 2.0 * r, 2.0 - 2.0 * r);
        let pi = core::f64::consts::PI;
        let want = a * a * c
            + 2.0 * r * (a * a + 2.0 * a * c)
            + pi * r * r * (2.0 * a + c)
            + 4.0 / 3.0 * pi * r * r * r;
        let v = volume(&m, &built);
        assert!((v - want).abs() < 1e-6, "r {r}: {v} against {want}");
    }
}

/// The request's order is not the solid's: every edge of the box asked
/// backwards builds the same points, bit for bit, and the same volume.
#[test]
fn the_request_s_order_does_not_change_the_rounded_box() {
    let bits = |m: &Model, s: &Shape| {
        let mut out: Vec<[u64; 3]> = explore_unique(m, s, ShapeType::Vertex)
            .unwrap()
            .iter()
            .map(|v| {
                let p = m
                    .node(v)
                    .and_then(|n| n.data().as_vertex().map(|d| d.point))
                    .unwrap();
                [p.x.to_bits(), p.y.to_bits(), p.z.to_bits()]
            })
            .collect();
        out.sort_unstable();
        (volume(m, s).to_bits(), out)
    };
    let (m, forward) = rounded(<[Shape]>::to_vec, 1.5);
    let (n, backward) = rounded(|all| all.iter().rev().cloned().collect(), 1.5);
    assert_eq!(bits(&m, &forward.unwrap()), bits(&n, &backward.unwrap()));
}

/// The faces of `s` on a surface of `kind`, counted.
fn count_of(m: &Model, s: &Shape, kind: ogeom_geom::SurfaceKind) -> usize {
    use ogeom_geom::Surface as _;
    explore_unique(m, s, ShapeType::Face)
        .unwrap()
        .iter()
        .filter(|f| {
            let d = m.node(f).unwrap().data().as_face().unwrap();
            m.geometry().surface(d.surface).unwrap().kind() == kind
        })
        .count()
}

/// The vertices of `s` as bits, sorted, and its volume's bits.
fn bits(m: &Model, s: &Shape) -> (u64, Vec<[u64; 3]>) {
    let mut out: Vec<[u64; 3]> = explore_unique(m, s, ShapeType::Vertex)
        .unwrap()
        .iter()
        .map(|v| {
            let p = m
                .node(v)
                .and_then(|n| n.data().as_vertex().map(|d| d.point))
                .unwrap();
            [p.x.to_bits(), p.y.to_bits(), p.z.to_bits()]
        })
        .collect();
    out.sort_unstable();
    (volume(m, s).to_bits(), out)
}

/// Every edge of `s` rounded at `radius(edge)`, in the order given and
/// reversed: built by the engine both ways, valid, the same to the bit.
fn rounded_both_ways(m: &mut Model, s: &Shape, radius: impl Fn(&Model, &Shape) -> f64) -> Shape {
    let all = explore_unique(m, s, ShapeType::Edge).unwrap();
    let asked: Vec<(Shape, f64)> = all.iter().map(|e| (e.clone(), radius(m, e))).collect();
    let mut built = Vec::new();
    for order in [asked.clone(), asked.iter().rev().cloned().collect()] {
        let request = Request::from_rounds(&order, T).unwrap();
        let b = run(m, s, &request, T).unwrap().unwrap().shape;
        let found = ogeom_algo::check(m, &b, T).unwrap();
        assert!(found.is_valid(), "{:?}", found.problems);
        built.push(b);
    }
    assert_eq!(bits(m, &built[0]), bits(m, &built[1]));
    built.remove(0)
}

/// A 20 by 14 by 9 box, its edges along `x`, `y` and `z` rounded at 1,
/// 1.5 and 2: no ball fits any corner, so each is a patch through the
/// three strips' ends, skew where two radii differ on a face. The
/// solid is valid, its patches pass the engine's measures and P5, and
/// it holds less than the box less the strips short of the corners and
/// more than the box less the whole strips and a corner cell each.
#[test]
fn a_box_of_three_radii_closes_each_corner_with_a_patch() {
    let (a, b, c) = (20.0, 14.0, 9.0);
    let mut m = Model::new();
    let s = ogeom_algo::make_box(&mut m, Frame::WORLD, (a, b, c), T)
        .unwrap()
        .shape;
    let radius = |m: &Model, e: &Shape| {
        let (p, q) = ogeom_algo::edge_vertices(m, e).unwrap().unwrap();
        let at = |v: &Shape| {
            m.node(v)
                .and_then(|n| n.data().as_vertex().map(|d| d.point))
                .unwrap()
        };
        let d = at(&q) - at(&p);
        if d.x.abs() > 1e-9 {
            1.0
        } else if d.y.abs() > 1e-9 {
            1.5
        } else {
            2.0
        }
    };
    let built = rounded_both_ways(&mut m, &s, radius);
    assert_eq!(count_of(&m, &built, ogeom_geom::SurfaceKind::BSpline), 8);
    assert_eq!(count_of(&m, &built, ogeom_geom::SurfaceKind::Cylinder), 12);
    let corner = |r: f64| (1.0 - core::f64::consts::FRAC_PI_4) * r * r;
    let edges = [(1.0, a), (1.5, b), (2.0, c)];
    let whole: f64 = edges.iter().map(|(r, l)| 4.0 * corner(*r) * l).sum();
    let short: f64 = edges
        .iter()
        .map(|(r, l)| 4.0 * corner(*r) * (l - 4.0))
        .sum();
    let v = volume(&m, &built);
    assert!(
        v < a * b * c - short && v > a * b * c - whole - 8.0 * 8.0,
        "{v}"
    );
}

/// An L-shaped prism with every edge rounded at 0.5: its two vertices
/// at the concave edge's ends meet two convex rounds and one concave,
/// where no ball fits, and close with patches across the caps' reflex
/// corners; the rest are spheres. Valid, and the same to the bit in
/// either order.
#[test]
fn an_l_prism_s_mixed_corners_close_with_patches() {
    use ogeom_math::{Direction, Plane, Point, Vector};
    let mut m = Model::new();
    let profile = [
        (0.0, 0.0),
        (6.0, 0.0),
        (6.0, 2.0),
        (2.0, 2.0),
        (2.0, 5.0),
        (0.0, 5.0),
    ];
    let points: Vec<Point> = profile
        .iter()
        .map(|&(y, z)| Point::new(0.0, y, z))
        .collect();
    let wire = ogeom_algo::make_polygon(&mut m, &points, true, T)
        .unwrap()
        .shape;
    let plane = ogeom_geom::PlaneSurface::over(
        Plane::through(Point::ORIGIN, Direction::X),
        (-100.0, 100.0),
        (-100.0, 100.0),
    )
    .unwrap();
    let face = ogeom_algo::make_face(&mut m, plane.into(), &[wire], T)
        .unwrap()
        .shape;
    let swept = ogeom_algo::make_prism(&mut m, &face, Vector::new(10.0, 0.0, 0.0), T)
        .unwrap()
        .shape;
    let s = ogeom_algo::baked_shape(&mut m, &swept, T).unwrap().shape;
    let built = rounded_both_ways(&mut m, &s, |_, _| 0.5);
    assert_eq!(count_of(&m, &built, ogeom_geom::SurfaceKind::BSpline), 2);
    assert_eq!(count_of(&m, &built, ogeom_geom::SurfaceKind::Sphere), 10);
}

/// The corpus's L channel (walls 5 thick, swept 30) with every edge
/// rounded at 1: at each end of its concave edge the two convex strips'
/// skew ends meet on the cap at its setback corner running straight on,
/// a corner of the hole where the patch's chart has no normal; the
/// patch is still tangent to every strip within the fit target, and
/// the solid valid, the same in either order.
#[test]
fn an_l_channel_s_corners_patch_where_the_hole_runs_straight_on() {
    use ogeom_math::{Direction, Plane, Point, Vector};
    let mut m = Model::new();
    let profile = [
        (0.0, 0.0),
        (20.0, 0.0),
        (20.0, 5.0),
        (5.0, 5.0),
        (5.0, 20.0),
        (0.0, 20.0),
    ];
    let points: Vec<Point> = profile
        .iter()
        .map(|&(y, z)| Point::new(0.0, y, z))
        .collect();
    let wire = ogeom_algo::make_polygon(&mut m, &points, true, T)
        .unwrap()
        .shape;
    let plane = ogeom_geom::PlaneSurface::over(
        Plane::through(Point::ORIGIN, Direction::X),
        (-100.0, 100.0),
        (-100.0, 100.0),
    )
    .unwrap();
    let face = ogeom_algo::make_face(&mut m, plane.into(), &[wire], T)
        .unwrap()
        .shape;
    let swept = ogeom_algo::make_prism(&mut m, &face, Vector::new(30.0, 0.0, 0.0), T)
        .unwrap()
        .shape;
    let s = ogeom_algo::baked_shape(&mut m, &swept, T).unwrap().shape;
    let built = rounded_both_ways(&mut m, &s, |_, _| 1.0);
    assert_eq!(count_of(&m, &built, ogeom_geom::SurfaceKind::BSpline), 2);
}

/// A box with one edge rounded: every edge left sharp comes through the
/// history as one edge of the result between two of its faces, on its
/// own line; every vertex left sharp as a vertex at its own point.
#[test]
fn edges_and_vertices_left_sharp_come_through_the_history() {
    let mut m = Model::new();
    let s = ogeom_algo::make_box(&mut m, Frame::WORLD, (10.0, 8.0, 6.0), T)
        .unwrap()
        .shape;
    let all = explore_unique(&m, &s, ShapeType::Edge).unwrap();
    let request = Request::from_rounds(&[(all[0].clone(), 1.5)], T).unwrap();
    let built = run(&mut m, &s, &request, T).unwrap().unwrap();
    let point = |v: &Shape| {
        m.node(v)
            .and_then(|n| n.data().as_vertex().map(|d| d.point))
            .unwrap()
    };
    for e in &all[1..] {
        let images = built.history.trace(e);
        assert_eq!(images.len(), 1);
        let faces =
            ogeom_topo::ancestors_of(&m, &built.shape, &images[0], ShapeType::Face).unwrap();
        assert_eq!(faces.len(), 2);
        let (a, b) = ogeom_algo::edge_vertices(&m, e).unwrap().unwrap();
        let (x, y) = ogeom_algo::edge_vertices(&m, &images[0]).unwrap().unwrap();
        let d = point(&b) - point(&a);
        for p in [point(&x), point(&y)] {
            assert!((p - point(&a)).cross(d).magnitude() < 1e-9);
        }
    }
    let (a, b) = ogeom_algo::edge_vertices(&m, &all[0]).unwrap().unwrap();
    for v in explore_unique(&m, &s, ShapeType::Vertex).unwrap() {
        if v.is_same(&a) || v.is_same(&b) {
            continue;
        }
        let images = built.history.trace(&v);
        assert_eq!(images.len(), 1);
        assert!(point(&images[0]).distance(point(&v)) < 1e-12);
    }
}

/// Two top edges at `(0, 0, 6)` rounded alike, the upright left sharp.
/// The strips run to the mitre plane `x = y` and meet along its ellipse,
/// the crease carried on from the sharp edge. The box less each strip's
/// spandrel along its whole edge, less what the two would both take at
/// the corner, `r^3 (5/3 - pi/2)` (the integral of the two spandrels'
/// common square over the corner's height).
#[test]
fn two_rounds_beside_a_sharp_edge_meet_in_their_mitre() {
    check_mitre(10.0, 1.5);
    // The top contact is shorter than the sliver merge radius, but
    // resolvable. Its opposite contact still spans the whole width.
    for gap in [10.0, 50.0] {
        check_mitre(0.5, 0.5 - gap * T.confusion());
    }
}

fn check_mitre(width: f64, r: f64) {
    let mut m = Model::new();
    let s = ogeom_algo::make_box(&mut m, Frame::WORLD, (width, 8.0, 6.0), T)
        .unwrap()
        .shape;
    let point = |m: &Model, v: &Shape| {
        m.node(v)
            .and_then(|n| n.data().as_vertex().map(|d| d.point))
            .unwrap()
    };
    let top_at_origin = |m: &Model, e: &Shape| {
        let (a, b) = ogeom_algo::edge_vertices(m, e).unwrap().unwrap();
        let (p, q) = (point(m, &a), point(m, &b));
        (p.z - 6.0).abs() < 1e-9
            && (q.z - 6.0).abs() < 1e-9
            && (p.x.abs() + p.y.abs() < 1e-9 || q.x.abs() + q.y.abs() < 1e-9)
    };
    let pair: Vec<(Shape, f64)> = explore_unique(&m, &s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| top_at_origin(&m, e))
        .map(|e| (e, r))
        .collect();
    assert_eq!(pair.len(), 2);
    let mut built = Vec::new();
    for order in [pair.clone(), pair.iter().rev().cloned().collect()] {
        let request = Request::from_rounds(&order, T).unwrap();
        let b = run(&mut m, &s, &request, T).unwrap().unwrap().shape;
        let found = ogeom_algo::check(&m, &b, T).unwrap();
        assert!(found.is_valid(), "{:?}", found.problems);
        built.push(b);
    }
    assert_eq!(bits(&m, &built[0]), bits(&m, &built[1]));
    let pi = core::f64::consts::PI;
    let spandrel = (1.0 - pi / 4.0) * r * r;
    let want = width * 8.0 * 6.0 - spandrel * (width + 8.0) + r * r * r * (5.0 / 3.0 - pi / 2.0);
    let v = volume(&m, &built[0]);
    // The analytic surfaces leave only integration and roundoff error.
    assert!((v - want).abs() < 1e-6, "{v} against {want}");
    // The mitre starts at (r,r) on the lid. The exact contact reaches
    // the cap without losing either vertex to the other within tolerance.
    let start = ogeom_math::Point::new(r, r, 6.0);
    let end = ogeom_math::Point::new(width, r, 6.0);
    assert!(
        explore_unique(&m, &built[0], ShapeType::Edge)
            .unwrap()
            .iter()
            .any(|e| {
                let Some((a, b)) = ogeom_algo::edge_vertices(&m, e).unwrap() else {
                    return false;
                };
                let (p, q) = (point(&m, &a), point(&m, &b));
                (p.distance(start) + q.distance(end)).min(p.distance(end) + q.distance(start))
                    <= T.confusion()
            })
    );
}

/// The pyramid over the rectangle `|x| <= a`, `|y| <= b` at `z = 0`
/// with its apex at `(0, 0, h)`.
fn pyramid(m: &mut Model, a: f64, b: f64, h: f64) -> Shape {
    use ogeom_math::Point;
    let points = [
        Point::new(-a, -b, 0.0),
        Point::new(a, -b, 0.0),
        Point::new(a, b, 0.0),
        Point::new(-a, b, 0.0),
        Point::new(0.0, 0.0, h),
    ];
    let rings = vec![
        vec![0, 3, 2, 1],
        vec![0, 1, 4],
        vec![1, 2, 4],
        vec![2, 3, 4],
        vec![3, 0, 4],
    ];
    ogeom_algo::make_polyhedron(m, &points, &rings, T)
        .unwrap()
        .shape
}

/// The edges of `s` through the point `p`.
fn edges_through(m: &Model, s: &Shape, p: ogeom_math::Point) -> Vec<Shape> {
    explore_unique(m, s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            let (a, b) = ogeom_algo::edge_vertices(m, e).unwrap().unwrap();
            [a, b].iter().any(|v| {
                let q = m.node(v).unwrap().data().as_vertex().unwrap().point;
                q.distance(p) < 1e-9
            })
        })
        .collect()
}

/// The square pyramid of side 6 and height 4 has an insphere of radius
/// 3/2, its four sides at the apex tangent to one ball as at every
/// corner. Every edge rounded at 1/2, each vertex closes on a sphere,
/// the apex's a spherical quadrilateral, and the solid is the inner
/// parallel body at 1/2 (the pyramid scaled by 2/3 about the insphere's
/// centre) swept by the ball, whose volume is Steiner's
/// `V' + S' r + M' r^2 + 4/3 pi r^3`, `M'` the sum over the edges of
/// their lengths times their outer angles over two: the base edges'
/// `pi - atan(4/3)`, the slant edges' (of length `sqrt 34`)
/// `acos(9/25)`, between their sides' normals `(0, -4, 3)/5` and
/// `(4, 0, 3)/5`.
#[test]
fn a_square_pyramid_s_apex_rounds_on_the_ball_its_four_sides_touch() {
    use core::f64::consts::PI;
    let mut m = Model::new();
    let s = pyramid(&mut m, 3.0, 3.0, 4.0);
    let r = 0.5;
    let edges = explore_unique(&m, &s, ShapeType::Edge).unwrap();
    assert_eq!(edges.len(), 8);
    let request =
        Request::from_rounds(&edges.iter().map(|e| (e.clone(), r)).collect::<Vec<_>>(), T).unwrap();
    let built = run(&mut m, &s, &request, T).unwrap().unwrap().shape;
    let found = ogeom_algo::check(&m, &built, T).unwrap();
    assert!(found.is_valid(), "{:?}", found.problems);
    assert_eq!(count_of(&m, &built, ogeom_geom::SurfaceKind::Sphere), 5);
    let k = (1.5 - r) / 1.5;
    let (v, area) = (48.0, 96.0);
    let mean = 4.0 * 6.0 * (PI - 4.0f64.atan2(3.0)) / 2.0
        + 4.0 * 34.0f64.sqrt() * (9.0f64 / 25.0).acos() / 2.0;
    let want = k.powi(3) * v + k * k * area * r + k * mean * r * r + 4.0 / 3.0 * PI * r.powi(3);
    let got = volume(&m, &built);
    assert!((got - want).abs() < 1e-6, "{got} against {want}");
}

/// The right pyramid over a regular hexagon of circumradius 3, height
/// 4: its six sides at the apex touch one ball.
/// Every edge rounded at 1/2, every vertex closes on a sphere, the
/// apex's a spherical hexagon, and the volume is Steiner's.
#[test]
fn a_hexagonal_pyramid_s_apex_of_six_edges_rounds_on_one_sphere() {
    use ogeom_math::Point;
    let mut points: Vec<Point> = (0..6)
        .map(|k| {
            let t = f64::from(k) * core::f64::consts::PI / 3.0;
            Point::new(3.0 * t.cos(), 3.0 * t.sin(), 0.0)
        })
        .collect();
    points.push(Point::new(0.0, 0.0, 4.0));
    let mut rings = vec![vec![5, 4, 3, 2, 1, 0]];
    rings.extend((0..6).map(|k| vec![k, (k + 1) % 6, 6]));
    let mut m = Model::new();
    let s = ogeom_algo::make_polyhedron(&mut m, &points, &rings, T)
        .unwrap()
        .shape;
    let r = 0.5;
    let edges = explore_unique(&m, &s, ShapeType::Edge).unwrap();
    assert_eq!(edges.len(), 12);
    let request =
        Request::from_rounds(&edges.iter().map(|e| (e.clone(), r)).collect::<Vec<_>>(), T).unwrap();
    let built = run(&mut m, &s, &request, T).unwrap().unwrap().shape;
    let found = ogeom_algo::check(&m, &built, T).unwrap();
    assert!(found.is_valid(), "{:?}", found.problems);
    assert_eq!(count_of(&m, &built, ogeom_geom::SurfaceKind::Sphere), 7);
    let want = steiner(&points, &rings, r);
    let got = volume(&m, &built);
    assert!((got - want).abs() < 1e-6, "{got} against {want}");
}

/// The rectangular pyramid's apex `edges` rounded at `r`, through the
/// engine: valid, its two spheres and the cylinder between them the
/// ball rolling along the ridge (every point of each the contact of a
/// ball of radius `r` inside the four slant planes, touching two of them
/// or more), no patch, and the pyramid's two mirrors kept (its centroid
/// on the axis).
fn rolls_along_its_ridge(a: f64, b: f64, h: f64, r: f64) {
    use ogeom_math::{Point, Vector};
    let mut m = Model::new();
    let s = pyramid(&mut m, a, b, h);
    let apex = Point::new(0.0, 0.0, h);
    let slant = edges_through(&m, &s, apex);
    assert_eq!(slant.len(), 4);
    let request =
        Request::from_rounds(&slant.iter().map(|e| (e.clone(), r)).collect::<Vec<_>>(), T).unwrap();
    let built = run(&mut m, &s, &request, T).unwrap().unwrap().shape;
    let found = ogeom_algo::check(&m, &built, T).unwrap();
    assert!(found.is_valid(), "{:?}", found.problems);
    assert_eq!(count_of(&m, &built, ogeom_geom::SurfaceKind::BSpline), 0);
    assert_eq!(count_of(&m, &built, ogeom_geom::SurfaceKind::Sphere), 2);
    assert_eq!(count_of(&m, &built, ogeom_geom::SurfaceKind::Cylinder), 5);
    // The slant planes, each an outward unit normal through the apex.
    let base = [
        Point::new(-a, -b, 0.0),
        Point::new(a, -b, 0.0),
        Point::new(a, b, 0.0),
        Point::new(-a, b, 0.0),
    ];
    let planes: Vec<Vector> = (0..4)
        .map(|k| {
            let n = (base[(k + 1) % 4] - base[k]).cross(apex - base[k]);
            n / n.magnitude()
        })
        .collect();
    let fine = ogeom_mesh::Deflection {
        chord: 1e-3,
        ..ogeom_mesh::Deflection::default()
    };
    let mut checked = 0;
    for face in explore_unique(&m, &built, ShapeType::Face).unwrap() {
        let d = m.node(&face).unwrap().data().as_face().unwrap();
        let surface = m.geometry().surface(d.surface).unwrap();
        let apex_side = matches!(surface, ogeom_geom::SurfaceGeometry::Sphere(_))
            || matches!(surface, ogeom_geom::SurfaceGeometry::Cylinder(c)
                if c.cylinder().axis().direction.vector().z.abs() < 1e-9);
        if !apex_side {
            continue;
        }
        let mesh = ogeom_mesh::triangulate_face(&m, &face, fine, T).unwrap();
        for (p, n) in mesh.positions.iter().zip(&mesh.normals) {
            // To the mesh's own normals' accuracy.
            let centre = *p - *n * r;
            let gaps: Vec<f64> = planes.iter().map(|q| -(centre - apex).dot(*q)).collect();
            assert!(
                gaps.iter().all(|g| *g >= r - 1e-5),
                "a ball past a side: {gaps:?}"
            );
            let touching = gaps.iter().filter(|g| (**g - r).abs() <= 1e-5).count();
            assert!(touching >= 2, "a ball touching {touching} sides at {p:?}");
            checked += 1;
        }
    }
    assert!(checked > 0);
    let centre = ogeom_algo::volume_properties(
        &m,
        &built,
        ogeom_mesh::Deflection {
            chord: 1e-5,
            ..ogeom_mesh::Deflection::default()
        },
        T,
    )
    .unwrap()
    .centre;
    assert!(centre.x.abs() < 1e-6 && centre.y.abs() < 1e-6, "{centre:?}");
}

/// The pyramid over an 8 by 6 rectangle, height 4: its long sides lean
/// at `atan(4/3)`, its short ones at 45 degrees, so no one ball touches
/// the four at the apex; one touches the long sides and a short one at
/// each end of the ridge along `x`. Its four slant edges rounded at 1/2,
/// the apex rounds as the ball rolls along that ridge: a sphere at each
/// end and the cylinder between ([`rolls_along_its_ridge`]).
#[test]
fn a_rectangular_pyramid_s_apex_rounds_as_the_ball_rolls_along_its_ridge() {
    rolls_along_its_ridge(4.0, 3.0, 4.0, 0.5);
}

/// The pyramid over a 20 by 10 rectangle, height 15, its slant edges
/// rounded at 1.5: the hole the strips leave at the apex has corners
/// turning back on themselves, which no patch over a square takes
/// soundly; the ball rolling along the ridge rounds it exactly
/// ([`rolls_along_its_ridge`]), as `edge_chains.rs` asks of the public
/// call.
#[test]
fn an_elongated_pyramid_s_apex_rounds_as_the_ball_rolls_along_its_ridge() {
    rolls_along_its_ridge(10.0, 5.0, 15.0, 1.5);
}

/// A roof whose ridge rises along `x` through a saddle where a valley
/// falls along `y`: four triangles round the vertex at the origin, its
/// edges to `(+-2, 0, 1)` convex and to `(0, +-2, -1)` concave, walled
/// down to `z = -3`. Every edge rounded at 0.25: the saddle, a vertex of
/// four edges of mixed convexity, closes on one patch (ADR 0001, §13,
/// question 7), held to the bands' fit target and proved within the
/// solid's own material there (the ridge's sides meet across the
/// convex edges, the runs between unite across the concave ones) by the
/// engine. No closed form: valid, the same solid in either order, and
/// its two mirrors kept (the centroid on the axis).
#[test]
fn a_saddle_vertex_of_four_edges_of_mixed_convexity_closes_on_one_patch() {
    use ogeom_math::Point;
    let points = [
        Point::new(0.0, 0.0, 0.0),
        Point::new(2.0, 0.0, 1.0),
        Point::new(0.0, 2.0, -1.0),
        Point::new(-2.0, 0.0, 1.0),
        Point::new(0.0, -2.0, -1.0),
        Point::new(2.0, 0.0, -3.0),
        Point::new(0.0, 2.0, -3.0),
        Point::new(-2.0, 0.0, -3.0),
        Point::new(0.0, -2.0, -3.0),
    ];
    let rings = vec![
        vec![0, 1, 2],
        vec![0, 2, 3],
        vec![0, 3, 4],
        vec![0, 4, 1],
        vec![1, 5, 6, 2],
        vec![2, 6, 7, 3],
        vec![3, 7, 8, 4],
        vec![4, 8, 5, 1],
        vec![5, 8, 7, 6],
    ];
    let mut m = Model::new();
    let s = ogeom_algo::make_polyhedron(&mut m, &points, &rings, T)
        .unwrap()
        .shape;
    let edges = explore_unique(&m, &s, ShapeType::Edge).unwrap();
    let mut built = Vec::new();
    for order in [edges.clone(), edges.iter().rev().cloned().collect()] {
        let request = Request::from_rounds(
            &order.iter().map(|e| (e.clone(), 0.25)).collect::<Vec<_>>(),
            T,
        )
        .unwrap();
        let b = run(&mut m, &s, &request, T).unwrap().unwrap().shape;
        let found = ogeom_algo::check(&m, &b, T).unwrap();
        assert!(found.is_valid(), "{:?}", found.problems);
        built.push(b);
    }
    assert_eq!(bits(&m, &built[0]), bits(&m, &built[1]));
    assert!(count_of(&m, &built[0], ogeom_geom::SurfaceKind::BSpline) >= 1);
    let centre = ogeom_algo::volume_properties(
        &m,
        &built[0],
        ogeom_mesh::Deflection {
            chord: 1e-5,
            ..ogeom_mesh::Deflection::default()
        },
        T,
    )
    .unwrap()
    .centre;
    assert!(centre.x.abs() < 1e-6 && centre.y.abs() < 1e-6, "{centre:?}");
}

/// An L-bracket in one piece: a base 20 by 20 by 5 and an upright 5 by
/// 20 by 20 fused, the seams the fuse leaves between coplanar faces
/// dissolved.
fn bracket(m: &mut Model) -> Shape {
    let at = Frame::new(
        ogeom_math::Point::ORIGIN,
        ogeom_math::Direction::Z,
        ogeom_math::Direction::X,
        T,
    )
    .unwrap();
    let base = ogeom_algo::make_box(m, at, (20.0, 20.0, 5.0), T)
        .unwrap()
        .shape;
    let upright = ogeom_algo::make_box(m, at, (5.0, 20.0, 20.0), T)
        .unwrap()
        .shape;
    let fused = ogeom_bool::fuse(m, &base, &upright, T).unwrap().shape;
    ogeom_heal::unify_same_domain(m, &fused, T).unwrap().0.shape
}

/// The bracket's front edge along the base's top (convex) and its
/// re-entrant edge (concave) rounded at 1, 1.5 and 2, the upright's
/// front edge between them left sharp: the strips end through their
/// faces' setback corners and one patch closes the corner, its sides
/// along the sharp edge's line through the vertex tangent to the front
/// below it and to the upright above (ADR 0001, §13, question 6). No
/// closed form: valid, the same solid in either order, and within 2e-4
/// of the bracket with the concave round's fill near the vertex (a
/// convex round only takes material off).
#[test]
fn a_convex_and_a_concave_round_beside_an_edge_left_sharp_close_on_one_patch() {
    use ogeom_math::Point;
    for r in [1.0, 1.5, 2.0] {
        let mut m = Model::new();
        let s = bracket(&mut m);
        let front = edges_through(&m, &s, Point::new(20.0, 0.0, 5.0))
            .into_iter()
            .chain(edges_through(&m, &s, Point::new(5.0, 20.0, 5.0)))
            .filter(|e| {
                let (a, b) = ogeom_algo::edge_vertices(&m, e).unwrap().unwrap();
                [a, b].iter().any(|v| {
                    let q = m.node(v).unwrap().data().as_vertex().unwrap().point;
                    q.distance(Point::new(5.0, 0.0, 5.0)) < 1e-9
                })
            })
            .collect::<Vec<_>>();
        assert_eq!(front.len(), 2);
        let mut built = Vec::new();
        for order in [front.clone(), front.iter().rev().cloned().collect()] {
            let request =
                Request::from_rounds(&order.iter().map(|e| (e.clone(), r)).collect::<Vec<_>>(), T)
                    .unwrap();
            let b = run(&mut m, &s, &request, T).unwrap().unwrap().shape;
            let found = ogeom_algo::check(&m, &b, T).unwrap();
            assert!(found.is_valid(), "r {r}: {:?}", found.problems);
            built.push(b);
        }
        assert_eq!(bits(&m, &built[0]), bits(&m, &built[1]), "r {r}");
        assert!(count_of(&m, &built[0], ogeom_geom::SurfaceKind::BSpline) >= 1);
        let out = |p: Point| -> f64 {
            let in_box = |lo: [f64; 3], hi: [f64; 3]| {
                let q = [p.x, p.y, p.z];
                (0..3)
                    .map(|i| (lo[i] - q[i]).max(q[i] - hi[i]))
                    .fold(f64::NEG_INFINITY, f64::max)
            };
            let base = in_box([0.0, 0.0, 0.0], [20.0, 20.0, 5.0]);
            let upright = in_box([0.0, 0.0, 0.0], [5.0, 20.0, 20.0]);
            let fill = in_box([5.0, 0.0, 5.0], [5.0 + r, 20.0, 5.0 + r])
                .max(r - (p.x - 5.0 - r).hypot(p.z - 5.0 - r));
            base.min(upright).min(fill)
        };
        let mut worst = f64::NEG_INFINITY;
        for f in explore_unique(&m, &built[0], ShapeType::Face).unwrap() {
            let mesh = ogeom_mesh::triangulate_face(
                &m,
                &f,
                ogeom_mesh::Deflection {
                    chord: 1e-3,
                    ..ogeom_mesh::Deflection::default()
                },
                T,
            )
            .unwrap();
            for p in mesh.positions {
                if p.distance(Point::new(5.0, 0.0, 5.0)) <= 10.0 {
                    worst = worst.max(out(p));
                }
            }
        }
        assert!(
            worst <= 2e-4,
            "r {r}: {worst} past the bracket and its fill"
        );
    }
}

/// A 10 by 6 by 4 box with a wedge fused along the front of its right
/// half, leaning the front out to `y = -2` at the foot from `x = 5`
/// on: at `(5, 0, 4)` the top's front edge runs on in one line, set back
/// by a 0.5 round 0.5 from it on the left and less on the right, where
/// the front leans, and two edges run down, the wedge's end between
/// them. The four edges there rounded at 0.5, the strips along the
/// front end level where their front faces' corners stand and one
/// patch closes the hole, its fifth side on the top between them (ADR
/// 0001, §13, question 5). No closed form: valid, the same solid in
/// either order, and every point within the box, the wedge or the
/// fill of the concave edge down between the box's front and the
/// wedge's end.
#[test]
fn rounds_running_on_in_one_line_set_back_differently_close_on_one_patch() {
    use ogeom_math::Point;
    let mut m = Model::new();
    let at = Frame::new(
        Point::ORIGIN,
        ogeom_math::Direction::Z,
        ogeom_math::Direction::X,
        T,
    )
    .unwrap();
    let block = ogeom_algo::make_box(&mut m, at, (10.0, 6.0, 4.0), T)
        .unwrap()
        .shape;
    let points = [
        Point::new(5.0, 0.0, 4.0),
        Point::new(5.0, 0.0, 0.0),
        Point::new(5.0, -2.0, 0.0),
        Point::new(10.0, 0.0, 4.0),
        Point::new(10.0, 0.0, 0.0),
        Point::new(10.0, -2.0, 0.0),
    ];
    let rings = vec![
        vec![1, 2, 0],
        vec![5, 4, 3],
        vec![2, 1, 4, 5],
        vec![1, 0, 3, 4],
        vec![0, 2, 5, 3],
    ];
    let wedge = ogeom_algo::make_polyhedron(&mut m, &points, &rings, T)
        .unwrap()
        .shape;
    let fused = ogeom_bool::fuse(&mut m, &block, &wedge, T).unwrap().shape;
    let s = ogeom_heal::unify_same_domain(&mut m, &fused, T)
        .unwrap()
        .0
        .shape;
    let here = edges_through(&m, &s, Point::new(5.0, 0.0, 4.0));
    assert_eq!(here.len(), 4);
    let mut built = Vec::new();
    for order in [here.clone(), here.iter().rev().cloned().collect()] {
        let request = Request::from_rounds(
            &order.iter().map(|e| (e.clone(), 0.5)).collect::<Vec<_>>(),
            T,
        )
        .unwrap();
        let b = run(&mut m, &s, &request, T).unwrap().unwrap().shape;
        let found = ogeom_algo::check(&m, &b, T).unwrap();
        assert!(found.is_valid(), "{:?}", found.problems);
        built.push(b);
    }
    assert_eq!(bits(&m, &built[0]), bits(&m, &built[1]));
    assert!(count_of(&m, &built[0], ogeom_geom::SurfaceKind::BSpline) >= 1);
    let inside = |p: Point| {
        let e = 2e-4;
        let in_block = p.x >= -e
            && p.x <= 10.0 + e
            && p.y >= -e
            && p.y <= 6.0 + e
            && p.z >= -e
            && p.z <= 4.0 + e;
        // Below the slope from (y, z) = (0, 4) to (-2, 0): 2 y - z >= -4.
        let in_wedge = p.x >= 5.0 - e
            && p.x <= 10.0 + e
            && p.y <= e
            && p.z >= -e
            && (2.0 * p.y - p.z) >= -4.0 - e * 3.0;
        // The concave round's fill where the block's front meets the
        // wedge's end, down from the vertex.
        let fill = p.x <= 5.0 + e
            && p.y <= e
            && p.x >= 4.5 - e
            && p.y >= -0.5 - e
            && (p.x - 4.5).hypot(p.y + 0.5) >= 0.5 - e;
        in_block || in_wedge || fill
    };
    for f in explore_unique(&m, &built[0], ShapeType::Face).unwrap() {
        let mesh = ogeom_mesh::triangulate_face(
            &m,
            &f,
            ogeom_mesh::Deflection {
                chord: 1e-3,
                ..ogeom_mesh::Deflection::default()
            },
            T,
        )
        .unwrap();
        for p in mesh.positions {
            assert!(inside(p), "outside the solid at {p:?}");
        }
    }
}

/// The stepped corner of `rounds_running_on_in_one_line_..._one_patch`
/// (a box with a wedge fused along the front of its right half, at
/// `(5, 0, 4)` the top's front edge running on in one line set back
/// differently), with each of its four edges there left sharp in turn
/// and the other three rounded at 1/2. The hole is the strips' ends,
/// the step's line on the top and the sharp edge's piece between its
/// faces' corners, the crease ending at a point side; where the sharp
/// edge is the top's own, its corner on the top is the vertex. No
/// closed form: valid, the same solid in either order, and every point
/// within the box, the wedge or (where the concave edge down between
/// them is rounded) its fill.
#[test]
fn a_stepped_corner_with_one_edge_left_sharp_closes_on_one_patch() {
    use ogeom_math::Point;
    let mut m = Model::new();
    let at = Frame::new(
        Point::ORIGIN,
        ogeom_math::Direction::Z,
        ogeom_math::Direction::X,
        T,
    )
    .unwrap();
    let block = ogeom_algo::make_box(&mut m, at, (10.0, 6.0, 4.0), T)
        .unwrap()
        .shape;
    let points = [
        Point::new(5.0, 0.0, 4.0),
        Point::new(5.0, 0.0, 0.0),
        Point::new(5.0, -2.0, 0.0),
        Point::new(10.0, 0.0, 4.0),
        Point::new(10.0, 0.0, 0.0),
        Point::new(10.0, -2.0, 0.0),
    ];
    let rings = vec![
        vec![1, 2, 0],
        vec![5, 4, 3],
        vec![2, 1, 4, 5],
        vec![1, 0, 3, 4],
        vec![0, 2, 5, 3],
    ];
    let wedge = ogeom_algo::make_polyhedron(&mut m, &points, &rings, T)
        .unwrap()
        .shape;
    let fused = ogeom_bool::fuse(&mut m, &block, &wedge, T).unwrap().shape;
    let s = ogeom_heal::unify_same_domain(&mut m, &fused, T)
        .unwrap()
        .0
        .shape;
    let here = edges_through(&m, &s, Point::new(5.0, 0.0, 4.0));
    assert_eq!(here.len(), 4);
    for skip in 0..here.len() {
        let (a, b) = ogeom_algo::edge_vertices(&m, &here[skip]).unwrap().unwrap();
        let point = |v: &Shape| m.node(v).unwrap().data().as_vertex().unwrap().point;
        // The concave edge down between the box's front and the wedge's
        // end: its fill is material only where it is rounded.
        let concave_sharp = [point(&a), point(&b)]
            .iter()
            .all(|p| (p.x - 5.0).abs() < 1e-9 && p.y.abs() < 1e-9);
        let asked: Vec<Shape> = here
            .iter()
            .enumerate()
            .filter(|(k, _)| *k != skip)
            .map(|(_, e)| e.clone())
            .collect();
        let mut built = Vec::new();
        for order in [asked.clone(), asked.iter().rev().cloned().collect()] {
            let request = Request::from_rounds(
                &order.iter().map(|e| (e.clone(), 0.5)).collect::<Vec<_>>(),
                T,
            )
            .unwrap();
            let b = run(&mut m, &s, &request, T)
                .unwrap()
                .unwrap_or_else(|| panic!("edge {skip} left sharp: handed back"))
                .shape;
            let found = ogeom_algo::check(&m, &b, T).unwrap();
            assert!(
                found.is_valid(),
                "edge {skip} left sharp: {:?}",
                found.problems
            );
            built.push(b);
        }
        assert_eq!(
            bits(&m, &built[0]),
            bits(&m, &built[1]),
            "edge {skip} left sharp"
        );
        let inside = |p: Point| {
            let e = 2e-4;
            let in_block = p.x >= -e
                && p.x <= 10.0 + e
                && p.y >= -e
                && p.y <= 6.0 + e
                && p.z >= -e
                && p.z <= 4.0 + e;
            let in_wedge = p.x >= 5.0 - e
                && p.x <= 10.0 + e
                && p.y <= e
                && p.z >= -e
                && (2.0 * p.y - p.z) >= -4.0 - e * 3.0;
            let fill = !concave_sharp
                && p.x <= 5.0 + e
                && p.y <= e
                && p.x >= 4.5 - e
                && p.y >= -0.5 - e
                && (p.x - 4.5).hypot(p.y + 0.5) >= 0.5 - e;
            in_block || in_wedge || fill
        };
        for f in explore_unique(&m, &built[0], ShapeType::Face).unwrap() {
            let mesh = ogeom_mesh::triangulate_face(
                &m,
                &f,
                ogeom_mesh::Deflection {
                    chord: 1e-3,
                    ..ogeom_mesh::Deflection::default()
                },
                T,
            )
            .unwrap();
            for p in mesh.positions {
                assert!(
                    inside(p),
                    "edge {skip} left sharp: outside the solid at {p:?}"
                );
            }
        }
    }
}

/// A 20 by 12 by 6 plate with a 6 by 4 hole through its middle, its top
/// face holding the hole: its four outer top edges rounded at 1 through
/// the engine, each corner the mitre of two rounds beside an upright
/// edge left sharp, the top face rebuilt with its hole. The box less
/// each edge's spandrel `(1 - pi/4) r^2` along it, plus each corner's
/// overlap `r^3 (5/3 - pi/2)` taken off twice, less the hole. With the
/// hole's four top edges rounded too, at 1/2 like the rest, each of its
/// corners is the mitre of two rounds beside a re-entrant upright edge:
/// each strip runs on past the corner to the plane bisecting it, every
/// point of its section by its offset into the top, which takes off the
/// spandrel's area times its centroid's offset `r (10 - 3 pi)/(12 - 3 pi)`
/// twice more at each.
#[test]
fn a_holed_plate_s_top_edges_round_with_its_hole_kept() {
    use core::f64::consts::PI;
    use ogeom_math::Point;
    let mut m = Model::new();
    let at = |x: f64, y: f64, z: f64| {
        Frame::new(
            Point::new(x, y, z),
            ogeom_math::Direction::Z,
            ogeom_math::Direction::X,
            T,
        )
        .unwrap()
    };
    let plate = ogeom_algo::make_box(&mut m, at(0.0, 0.0, 0.0), (20.0, 12.0, 6.0), T)
        .unwrap()
        .shape;
    let hole = ogeom_algo::make_box(&mut m, at(7.0, 4.0, -1.0), (6.0, 4.0, 8.0), T)
        .unwrap()
        .shape;
    let s = ogeom_bool::cut(&mut m, &plate, &hole, T).unwrap().shape;
    let top: Vec<Shape> = explore_unique(&m, &s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            let (a, b) = ogeom_algo::edge_vertices(&m, e).unwrap().unwrap();
            let (p, q) = (
                m.node(&a).unwrap().data().as_vertex().unwrap().point,
                m.node(&b).unwrap().data().as_vertex().unwrap().point,
            );
            let outer = |p: Point| {
                p.x.abs() < 1e-9
                    || (p.x - 20.0).abs() < 1e-9
                    || p.y.abs() < 1e-9
                    || (p.y - 12.0).abs() < 1e-9
            };
            (p.z - 6.0).abs() < 1e-9 && (q.z - 6.0).abs() < 1e-9 && outer(p) && outer(q)
        })
        .collect();
    assert_eq!(top.len(), 4);
    let all_top: Vec<Shape> = explore_unique(&m, &s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            let (a, b) = ogeom_algo::edge_vertices(&m, e).unwrap().unwrap();
            [a, b].iter().all(|v| {
                (m.node(v).unwrap().data().as_vertex().unwrap().point.z - 6.0).abs() < 1e-9
            })
        })
        .collect();
    assert_eq!(all_top.len(), 8);
    let mut built = Vec::new();
    for order in [all_top.clone(), all_top.iter().rev().cloned().collect()] {
        let request = Request::from_rounds(
            &order.iter().map(|e| (e.clone(), 0.5)).collect::<Vec<_>>(),
            T,
        )
        .unwrap();
        let b = run(&mut m, &s, &request, T).unwrap().unwrap().shape;
        let found = ogeom_algo::check(&m, &b, T).unwrap();
        assert!(found.is_valid(), "{:?}", found.problems);
        built.push(b);
    }
    assert_eq!(bits(&m, &built[0]), bits(&m, &built[1]));
    let r = 0.5;
    let spandrel = (1.0 - PI / 4.0) * r * r;
    let offset = r * (10.0 - 3.0 * PI) / (12.0 - 3.0 * PI);
    let want = 20.0 * 12.0 * 6.0 - spandrel * (2.0 * 20.0 + 2.0 * 12.0)
        + 4.0 * r * r * r * (5.0 / 3.0 - PI / 2.0)
        - 6.0 * 4.0 * 6.0
        - spandrel * (2.0 * 6.0 + 2.0 * 4.0)
        - 4.0 * 2.0 * spandrel * offset;
    let got = volume(&m, &built[0]);
    assert!(
        (got - want).abs() < 1e-6,
        "every top edge: {got} against {want}"
    );
    let r = 1.0;
    let mut built = Vec::new();
    for order in [top.clone(), top.iter().rev().cloned().collect()] {
        let request =
            Request::from_rounds(&order.iter().map(|e| (e.clone(), r)).collect::<Vec<_>>(), T)
                .unwrap();
        let b = run(&mut m, &s, &request, T).unwrap().unwrap().shape;
        let found = ogeom_algo::check(&m, &b, T).unwrap();
        assert!(found.is_valid(), "{:?}", found.problems);
        built.push(b);
    }
    assert_eq!(bits(&m, &built[0]), bits(&m, &built[1]));
    let spandrel = (1.0 - PI / 4.0) * r * r;
    let want = 20.0 * 12.0 * 6.0 - spandrel * (2.0 * 20.0 + 2.0 * 12.0)
        + 4.0 * r * r * r * (5.0 / 3.0 - PI / 2.0)
        - 6.0 * 4.0 * 6.0;
    let got = volume(&m, &built[0]);
    assert!((got - want).abs() < 1e-6, "{got} against {want}");
}

/// A slab 10 long, 4 deep and 2 thick, its top and bottom front edges
/// rounded at 1, half its thickness: the two strips' contacts on the
/// front meet on its middle line, the front is consumed, and the strips
/// meet along that line in one half cylinder. The box less the two
/// spandrels along the 10, the same solid in either order.
#[test]
fn a_slab_rounded_at_half_its_thickness_loses_its_front_to_one_half_cylinder() {
    use core::f64::consts::PI;
    use ogeom_math::Point;
    let mut m = Model::new();
    let s = ogeom_algo::make_box(&mut m, Frame::WORLD, (10.0, 4.0, 2.0), T)
        .unwrap()
        .shape;
    let front: Vec<Shape> = explore_unique(&m, &s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            let (a, b) = ogeom_algo::edge_vertices(&m, e).unwrap().unwrap();
            let (p, q): (Point, Point) = (
                m.node(&a).unwrap().data().as_vertex().unwrap().point,
                m.node(&b).unwrap().data().as_vertex().unwrap().point,
            );
            p.y.abs() < 1e-9 && q.y.abs() < 1e-9 && (p.z - q.z).abs() < 1e-9
        })
        .collect();
    assert_eq!(front.len(), 2);
    let mut built = Vec::new();
    for order in [front.clone(), front.iter().rev().cloned().collect()] {
        let request = Request::from_rounds(
            &order.iter().map(|e| (e.clone(), 1.0)).collect::<Vec<_>>(),
            T,
        )
        .unwrap();
        let b = run(&mut m, &s, &request, T).unwrap().unwrap().shape;
        let found = ogeom_algo::check(&m, &b, T).unwrap();
        assert!(found.is_valid(), "{:?}", found.problems);
        built.push(b);
    }
    assert_eq!(bits(&m, &built[0]), bits(&m, &built[1]));
    let want = 10.0 * 4.0 * 2.0 - 2.0 * (1.0 - PI / 4.0) * 10.0;
    let got = volume(&m, &built[0]);
    assert!((got - want).abs() < 1e-6, "{got} against {want}");
}

/// The slab of the last test with every edge rounded at 1: its four
/// sides consumed to lines and its four upright edges' strips to nothing,
/// each corner's sphere meeting the one below on the upright strip's end
/// at the middle. The solid is the 8 by 2 rectangle swept by the ball:
/// the rounded box `abc + 2r(ab + bc + ca) + pi r^2 (a + b + c) +
/// 4/3 pi r^3` at `(a, b, c) = (8, 2, 0)`.
#[test]
fn a_slab_rounded_on_every_edge_at_half_its_thickness_is_its_middle_swept_by_the_ball() {
    use core::f64::consts::PI;
    let mut m = Model::new();
    let s = ogeom_algo::make_box(&mut m, Frame::WORLD, (10.0, 4.0, 2.0), T)
        .unwrap()
        .shape;
    let edges = explore_unique(&m, &s, ShapeType::Edge).unwrap();
    let mut built = Vec::new();
    for order in [edges.clone(), edges.iter().rev().cloned().collect()] {
        let request = Request::from_rounds(
            &order.iter().map(|e| (e.clone(), 1.0)).collect::<Vec<_>>(),
            T,
        )
        .unwrap();
        let b = run(&mut m, &s, &request, T).unwrap().unwrap().shape;
        let found = ogeom_algo::check(&m, &b, T).unwrap();
        assert!(found.is_valid(), "{:?}", found.problems);
        built.push(b);
    }
    assert_eq!(bits(&m, &built[0]), bits(&m, &built[1]));
    let (a, b, r) = (8.0, 2.0, 1.0);
    let want = 2.0 * r * a * b + PI * r * r * (a + b) + 4.0 / 3.0 * PI * r.powi(3);
    let got = volume(&m, &built[0]);
    assert!((got - want).abs() < 1e-6, "{got} against {want}");
}

/// The 8 by 6 by 4 pyramid and the 6 by 6 by 4 one, three of their four
/// slant edges rounded at 1/2 and the fourth left sharp: the sharp edge's
/// faces' corners stand apart on it (the square one's not, its strips'
/// ends meeting there), and one patch closes the apex: along the sharp
/// edge between the corners tangent to the far face's plane, the crease
/// ending at the near corner, where the patch opens a point side. No
/// closed form: valid, the same solid in either order, every point
/// within the pyramid (convex rounds only take material off).
#[test]
fn a_pyramid_s_apex_with_one_slant_edge_left_sharp_closes_on_one_patch() {
    use ogeom_math::Point;
    for (a, b) in [(4.0, 3.0), (3.0, 3.0)] {
        let mut m = Model::new();
        let s = pyramid(&mut m, a, b, 4.0);
        let apex = Point::new(0.0, 0.0, 4.0);
        let mut slant = edges_through(&m, &s, apex);
        assert_eq!(slant.len(), 4);
        slant.sort_by_key(|e| e.node());
        slant.pop();
        let mut built = Vec::new();
        for order in [slant.clone(), slant.iter().rev().cloned().collect()] {
            let request = Request::from_rounds(
                &order.iter().map(|e| (e.clone(), 0.5)).collect::<Vec<_>>(),
                T,
            )
            .unwrap();
            let got = run(&mut m, &s, &request, T).unwrap().unwrap().shape;
            let found = ogeom_algo::check(&m, &got, T).unwrap();
            assert!(found.is_valid(), "{a} by {b}: {:?}", found.problems);
            built.push(got);
        }
        assert_eq!(bits(&m, &built[0]), bits(&m, &built[1]), "{a} by {b}");
        let base = [
            Point::new(-a, -b, 0.0),
            Point::new(a, -b, 0.0),
            Point::new(a, b, 0.0),
            Point::new(-a, b, 0.0),
        ];
        let planes: Vec<ogeom_math::Vector> = (0..4)
            .map(|k| {
                let n = (base[(k + 1) % 4] - base[k]).cross(apex - base[k]);
                n / n.magnitude()
            })
            .collect();
        for f in explore_unique(&m, &built[0], ShapeType::Face).unwrap() {
            let mesh = ogeom_mesh::triangulate_face(
                &m,
                &f,
                ogeom_mesh::Deflection {
                    chord: 1e-3,
                    ..ogeom_mesh::Deflection::default()
                },
                T,
            )
            .unwrap();
            for p in mesh.positions {
                let past = planes
                    .iter()
                    .map(|q| (p - apex).dot(*q))
                    .fold(-p.z, f64::max);
                assert!(past <= 2e-4, "{a} by {b}: {past} outside at {p:?}");
            }
        }
    }
}

/// The pyramid over the pentagon `(-3, -2)`, `(3, -2)`, `(3.5, 1.5)`,
/// `(0, 3.5)`, `(-3.5, 1.5)`, height 4: no one ball touches its five
/// sides at the apex. Its five slant edges rounded at 1/2, the apex
/// closes on one five-sided patch, a face on each side's sector, held
/// to the bands' fit target on its strips and between its faces and
/// proved inside the five planes by the engine. The solid is valid and
/// keeps the pyramid's mirror `x = 0`: its centroid stands on it.
#[test]
fn a_pentagonal_pyramid_s_apex_closes_on_one_five_sided_patch() {
    use ogeom_math::Point;
    let points = [
        Point::new(-3.0, -2.0, 0.0),
        Point::new(3.0, -2.0, 0.0),
        Point::new(3.5, 1.5, 0.0),
        Point::new(0.0, 3.5, 0.0),
        Point::new(-3.5, 1.5, 0.0),
        Point::new(0.0, 0.0, 4.0),
    ];
    let mut rings = vec![vec![4, 3, 2, 1, 0]];
    rings.extend((0..5).map(|k| vec![k, (k + 1) % 5, 5]));
    let mut m = Model::new();
    let s = ogeom_algo::make_polyhedron(&mut m, &points, &rings, T)
        .unwrap()
        .shape;
    let slant = edges_through(&m, &s, points[5]);
    assert_eq!(slant.len(), 5);
    let request = Request::from_rounds(
        &slant.iter().map(|e| (e.clone(), 0.5)).collect::<Vec<_>>(),
        T,
    )
    .unwrap();
    let built = run(&mut m, &s, &request, T).unwrap().unwrap().shape;
    let found = ogeom_algo::check(&m, &built, T).unwrap();
    assert!(found.is_valid(), "{:?}", found.problems);
    assert_eq!(count_of(&m, &built, ogeom_geom::SurfaceKind::BSpline), 5);
    let fine = ogeom_mesh::Deflection {
        chord: 1e-5,
        ..ogeom_mesh::Deflection::default()
    };
    let centre = ogeom_algo::volume_properties(&m, &built, fine, T)
        .unwrap()
        .centre;
    assert!(centre.x.abs() < 1e-6, "{centre:?}");
}

/// The edge of `s` whose ends' midpoint is `mid`.
fn edge_at(m: &Model, s: &Shape, mid: ogeom_math::Point) -> Shape {
    explore_unique(m, s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .find(|e| {
            let (a, b) = ogeom_algo::edge_vertices(m, e).unwrap().unwrap();
            let p = |v: &Shape| m.node(v).unwrap().data().as_vertex().unwrap().point;
            p(&a).lerp(p(&b), 0.5).distance(mid) < 1e-9
        })
        .unwrap()
}

/// The overlap of two rounds' corner regions at a box corner, the round
/// along `x` of radius `r1` and the one along `y` of `r2`, with
/// `r1 <= r2`: over the first's section angle `phi`, the first's region
/// stands `r1 (1 - sin phi)` deep in `y` at height `z = r1 (1 - cos phi)`
/// and the second's `r2 - sqrt(z (2 r2 - z))` deep in `x` there, so the
/// overlap is the integral of their product over `dz`. Smooth in `phi`,
/// so 64-point Gauss–Legendre takes it to rounding.
fn corner_overlap(r1: f64, r2: f64) -> f64 {
    // Nodes and weights by Newton's method on the Legendre polynomial.
    let n = 64;
    let mut sum = 0.0;
    let half = core::f64::consts::FRAC_PI_4;
    for i in 0..n {
        let mut x = (core::f64::consts::PI * (f64::from(i) + 0.75) / (f64::from(n) + 0.5)).cos();
        let mut dp = 0.0;
        for _ in 0..100 {
            let (mut p0, mut p1) = (1.0, x);
            for k in 2..=n {
                let p2 = ((2.0 * f64::from(k) - 1.0) * x * p1 - (f64::from(k) - 1.0) * p0)
                    / f64::from(k);
                p0 = p1;
                p1 = p2;
            }
            dp = f64::from(n) * (x * p1 - p0) / (x * x - 1.0);
            let step = p1 / dp;
            x -= step;
            if step.abs() < 1e-16 {
                break;
            }
        }
        let w = 2.0 / ((1.0 - x * x) * dp * dp);
        let phi = half * (x + 1.0);
        let z = r1 * (1.0 - phi.cos());
        let y1 = r1 * (1.0 - phi.sin());
        let x2 = r2 - (z * (2.0 * r2 - z)).sqrt();
        sum += w * half * y1 * x2 * r1 * phi.sin();
    }
    sum
}

/// The overlap at equal radii is the mitre's, `r^3 (5/3 - pi/2)`: the
/// quadrature checked against the closed form it generalises.
#[test]
fn the_corner_overlap_at_equal_radii_is_the_mitre_s() {
    let r: f64 = 1.5;
    let want = r.powi(3) * (5.0 / 3.0 - core::f64::consts::FRAC_PI_2);
    assert!(
        (corner_overlap(r, r) - want).abs() < 1e-13,
        "{}",
        corner_overlap(r, r)
    );
}

/// A 10 by 8 by 6 box, the corner at the origin's edge along `x` rounded
/// at 1 and its edge along `y` at 2, the edge along `z` left sharp: the
/// larger round runs on to the face `y = 0` and ends flush there on its
/// section, and the smaller ends on the larger along the curve the two
/// cylinders cross in. The solid is the box less each round's corner
/// region along its edge, plus their overlap at the corner (the union
/// of the two regions removed), in either order.
#[test]
fn two_rounds_of_different_radii_beside_a_sharp_edge_meet_in_their_crease() {
    let (r1, r2) = (1.0, 2.0);
    let corner = 1.0 - core::f64::consts::FRAC_PI_4;
    let want = 480.0 - corner * (r1 * r1 * 10.0 + r2 * r2 * 8.0) + corner_overlap(r1, r2);
    let mut volumes = Vec::new();
    for flip in [false, true] {
        let mut m = Model::new();
        let s = ogeom_algo::make_box(&mut m, Frame::WORLD, (10.0, 8.0, 6.0), T)
            .unwrap()
            .shape;
        let along_x = edge_at(&m, &s, ogeom_math::Point::new(5.0, 0.0, 0.0));
        let along_y = edge_at(&m, &s, ogeom_math::Point::new(0.0, 4.0, 0.0));
        let mut asked = vec![(along_x, r1), (along_y, r2)];
        if flip {
            asked.reverse();
        }
        let request = Request::from_rounds(&asked, T).unwrap();
        let built = run(&mut m, &s, &request, T).unwrap().unwrap().shape;
        let found = ogeom_algo::check(&m, &built, T).unwrap();
        assert!(found.is_valid(), "{:?}", found.problems);
        volumes.push(volume(&m, &built));
    }
    for v in &volumes {
        assert!((v - want).abs() < 1e-6, "{v} against {want}");
    }
}

/// A 10 cube whose face `y = 10` is drafted 20 degrees in toward the top
/// (`y <= 10 - z tan 20`), its top edges at the corner `x = 10`, `y =
/// 10 - 10 tan 20` rounded: the one along `y` (on the upright face `x =
/// 10`) at `r_a`, the one along `x` (on the drafted face) at 2, the
/// drafted face's edge with `x = 10` left sharp. At `r_a = 2 cos 20
/// cot 55` the two rounds' corners on that sharp edge stand together:
/// the larger's flush end in the upright face shrinks to that point, and
/// the two meet along their cylinders' crease from the top's corner to
/// it. The solid is valid either way round, and its volume lies on the
/// line through the volumes the crease gives at `r_a` a hundredth either
/// side, within the line's own curvature.
#[test]
fn two_rounds_whose_corners_stand_together_on_a_sharp_edge_meet_in_their_crease() {
    use ogeom_math::{Direction, Vector};
    let draft = 20f64.to_radians();
    let y0 = 10.0 - 10.0 * draft.tan();
    let together = 2.0 * draft.cos() / (core::f64::consts::FRAC_PI_4 + 0.5 * draft).tan();
    let build = |r_a: f64, flip: bool| -> f64 {
        let mut m = Model::new();
        let cube = ogeom_algo::make_box(&mut m, Frame::WORLD, (10.0, 10.0, 10.0), T)
            .unwrap()
            .shape;
        // The tool beyond the drafted plane `y + z tan 20 = 10`.
        let up = Vector::new(0.0, -draft.sin(), draft.cos());
        let origin = ogeom_math::Point::new(-1.0, 10.0, 0.0) - up * 15.0;
        let frame = Frame::new(
            origin,
            Direction::new(up, T).unwrap(),
            Direction::new(Vector::X, T).unwrap(),
            T,
        )
        .unwrap();
        let tool = ogeom_algo::make_box(&mut m, frame, (12.0, 10.0, 30.0), T)
            .unwrap()
            .shape;
        let s = ogeom_bool::cut(&mut m, &cube, &tool, T).unwrap().shape;
        let along_y = edge_at(&m, &s, ogeom_math::Point::new(10.0, 0.5 * y0, 10.0));
        let along_x = edge_at(&m, &s, ogeom_math::Point::new(5.0, y0, 10.0));
        let mut asked = vec![(along_y, r_a), (along_x, 2.0)];
        if flip {
            asked.reverse();
        }
        let request = Request::from_rounds(&asked, T).unwrap();
        let built = run(&mut m, &s, &request, T).unwrap().unwrap().shape;
        let found = ogeom_algo::check(&m, &built, T).unwrap();
        assert!(found.is_valid(), "r {r_a}: {:?}", found.problems);
        volume(&m, &built)
    };
    let at = build(together, false);
    assert!((build(together, true) - at).abs() < 1e-9, "either order");
    let h = 1e-2;
    let (below, above) = (build(together - h, false), build(together + h, false));
    let (further_below, further_above) = (
        build(together - 2.0 * h, false),
        build(together + 2.0 * h, false),
    );
    // The line through the two either side, and how far the volume
    // bends off a line over that step, from the pairs a step further.
    let line = 0.5 * (below + above);
    let bend = (0.5 * (further_below + further_above) - line).abs();
    assert!(
        (at - line).abs() <= bend + 1e-6,
        "{at} against {line}, bending {bend}"
    );
}

/// A 10 by 8 by 6 block with the corner `x < 4`, `y < 3`, `z > 3` cut
/// away: at the notch's inner floor corner the floor's edges along the
/// walls `y = 3` (along `x`, 4 long) and `x = 4` (along `y`, 3 long)
/// are concave, rounded at 1/2 and 1, and the walls' own edge is left
/// sharp. The larger fill runs on to the wall `y = 3` and ends flush in
/// it, the smaller ends on the larger along their cylinders' crease, and
/// each fill's other end is flush in the block's side. The solid is the
/// notched block plus each fill's corner region along its edge, less
/// their overlap at the corner (the union of the two fills), in either
/// order.
#[test]
fn two_concave_rounds_of_different_radii_beside_a_sharp_edge_meet_in_their_crease() {
    use ogeom_math::Point;
    let p = Point::new;
    let points = [
        p(0.0, 0.0, 0.0),
        p(10.0, 0.0, 0.0),
        p(10.0, 8.0, 0.0),
        p(0.0, 8.0, 0.0),
        p(10.0, 0.0, 6.0),
        p(10.0, 8.0, 6.0),
        p(0.0, 8.0, 6.0),
        p(0.0, 3.0, 6.0),
        p(4.0, 3.0, 6.0),
        p(4.0, 0.0, 6.0),
        p(0.0, 0.0, 3.0),
        p(4.0, 0.0, 3.0),
        p(4.0, 3.0, 3.0),
        p(0.0, 3.0, 3.0),
    ];
    let rings = vec![
        vec![0, 3, 2, 1],
        vec![9, 4, 5, 6, 7, 8],
        vec![10, 11, 12, 13],
        vec![0, 1, 4, 9, 11, 10],
        vec![3, 6, 5, 2],
        vec![0, 10, 13, 7, 6, 3],
        vec![1, 2, 5, 4],
        vec![11, 9, 8, 12],
        vec![13, 12, 8, 7],
    ];
    let (ra, rb) = (0.5, 1.0);
    let corner = 1.0 - core::f64::consts::FRAC_PI_4;
    let want = 444.0 + corner * (ra * ra * 4.0 + rb * rb * 3.0) - corner_overlap(ra, rb);
    for flip in [false, true] {
        let mut m = Model::new();
        let (s, _) = ogeom_algo::make_faceted_solid(&mut m, &points, &rings, &[], T).unwrap();
        let s = s.shape;
        let along_x = edge_at(&m, &s, p(2.0, 3.0, 3.0));
        let along_y = edge_at(&m, &s, p(4.0, 1.5, 3.0));
        let mut asked = vec![(along_x, ra), (along_y, rb)];
        if flip {
            asked.reverse();
        }
        let request = Request::from_rounds(&asked, T).unwrap();
        let built = run(&mut m, &s, &request, T).unwrap().unwrap().shape;
        let found = ogeom_algo::check(&m, &built, T).unwrap();
        assert!(found.is_valid(), "{:?}", found.problems);
        let v = volume(&m, &built);
        assert!((v - want).abs() < 1e-6, "{v} against {want}");
    }
}

/// A 4 by 3 rectangle at `x = 0` swept along `(10, 3, 0)`: its caps
/// meet the sweep edges leaning, and each sweep edge's two side faces
/// stand square to each other (both hold the sweep and the rectangle's
/// sides are square). One sweep edge rounded at 1: its strip ends in
/// each cap on the ellipse the cap's plane cuts, and the prism less the
/// round's square corner along the edge's length between the caps,
/// `sqrt 109`, is the volume (Cavalieri).
#[test]
fn a_round_ends_on_the_ellipse_a_leaning_cap_cuts() {
    use ogeom_math::{Direction, Plane, Point, Vector};
    let mut m = Model::new();
    let points = [
        Point::new(0.0, 0.0, 0.0),
        Point::new(0.0, 4.0, 0.0),
        Point::new(0.0, 4.0, 3.0),
        Point::new(0.0, 0.0, 3.0),
    ];
    let wire = ogeom_algo::make_polygon(&mut m, &points, true, T)
        .unwrap()
        .shape;
    let plane = ogeom_geom::PlaneSurface::over(
        Plane::through(Point::ORIGIN, Direction::X),
        (-100.0, 100.0),
        (-100.0, 100.0),
    )
    .unwrap();
    let face = ogeom_algo::make_face(&mut m, plane.into(), &[wire], T)
        .unwrap()
        .shape;
    let swept = ogeom_algo::make_prism(&mut m, &face, Vector::new(10.0, 3.0, 0.0), T)
        .unwrap()
        .shape;
    let s = ogeom_algo::baked_shape(&mut m, &swept, T).unwrap().shape;
    let point = |m: &Model, v: &Shape| {
        m.node(v)
            .and_then(|n| n.data().as_vertex().map(|d| d.point))
            .unwrap()
    };
    let edge = explore_unique(&m, &s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .find(|e| {
            let (a, b) = ogeom_algo::edge_vertices(&m, e).unwrap().unwrap();
            let (p, q) = (point(&m, &a), point(&m, &b));
            let start = if p.x < q.x { p } else { q };
            start.distance(Point::ORIGIN) < 1e-9 && (p.x - q.x).abs() > 1.0
        })
        .unwrap();
    let r = 1.0;
    let request = Request::from_rounds(&[(edge, r)], T).unwrap();
    let built = run(&mut m, &s, &request, T).unwrap().unwrap().shape;
    let found = ogeom_algo::check(&m, &built, T).unwrap();
    assert!(found.is_valid(), "{:?}", found.problems);
    let pi = core::f64::consts::PI;
    let want = 120.0 - (1.0 - pi / 4.0) * r * r * 109.0f64.sqrt();
    let v = volume(&m, &built);
    assert!((v - want).abs() < 1e-6, "{v} against {want}");
}

/// A box with every edge rounded: the exact rounded box,
/// `(a-2r)(b-2r)(c-2r) + 2r(sum of pairs) + pi r^2 (sum) + 4/3 pi r^3`
/// over the shrunk sides.
#[test]
fn every_round_meets_in_eight_spheres() {
    let r = 1.5;
    let (m, built) = rounded(<[Shape]>::to_vec, r);
    let built = built.unwrap();
    let (a, b, c) = (10.0 - 2.0 * r, 8.0 - 2.0 * r, 6.0 - 2.0 * r);
    let pi = core::f64::consts::PI;
    let want = a * b * c
        + 2.0 * r * (a * b + b * c + c * a)
        + pi * r * r * (a + b + c)
        + 4.0 / 3.0 * pi * r * r * r;
    let v = volume(&m, &built);
    assert!((v - want).abs() < 1e-6, "{v} against {want}");
    let kinds: Vec<String> = explore_unique(&m, &built, ShapeType::Face)
        .unwrap()
        .iter()
        .map(|f| {
            let Some(ogeom_topo::NodeData::Face(d)) = m.node(f).map(|n| n.data()) else {
                return String::new();
            };
            use ogeom_geom::Surface as _;
            format!("{:?}", m.geometry().surface(d.surface).unwrap().kind())
        })
        .collect();
    let count = |k: &str| kinds.iter().filter(|s| *s == k).count();
    assert_eq!(
        [count("Plane"), count("Cylinder"), count("Sphere")],
        [6, 12, 8]
    );
}

/// The volume of the convex polytope of `points` and `rings` (wound
/// outward) with every edge and corner rounded at `r`, where its faces
/// moved in by `r` still meet as it does, each vertex's at one point:
/// that inner parallel body swept by the ball, by Steiner,
/// `V' + S' r + M' r^2 + 4/3 pi r^3`, `M'` the sum over its edges of
/// their lengths times the angles between their faces' outward normals,
/// over two.
fn steiner(points: &[ogeom_math::Point], rings: &[Vec<usize>], r: f64) -> f64 {
    use ogeom_math::{Point, Vector};
    let normal = |ring: &Vec<usize>, at: &[Point]| {
        let mut n = Vector::ZERO;
        for k in 1..ring.len() - 1 {
            let (a, b, c) = (at[ring[0]], at[ring[k]], at[ring[k + 1]]);
            n += (b - a).cross(c - a);
        }
        n / n.magnitude()
    };
    let normals: Vec<Vector> = rings.iter().map(|ring| normal(ring, points)).collect();
    // Each vertex moved to where three of its faces' planes, moved in
    // by `r`, meet.
    let inner: Vec<Point> = (0..points.len())
        .map(|i| {
            let faces: Vec<usize> = (0..rings.len())
                .filter(|f| rings[*f].contains(&i))
                .collect();
            let n = [normals[faces[0]], normals[faces[1]], normals[faces[2]]];
            let d = n.map(|n| n.dot(points[i].to_vector()) - r);
            let det = n[0].dot(n[1].cross(n[2]));
            Point::from_vector(
                (n[1].cross(n[2]) * d[0] + n[2].cross(n[0]) * d[1] + n[0].cross(n[1]) * d[2]) / det,
            )
        })
        .collect();
    let o = inner[0];
    let (mut volume, mut area, mut mean) = (0.0, 0.0, 0.0);
    for (i, ring) in rings.iter().enumerate() {
        let mut n = Vector::ZERO;
        for k in 1..ring.len() - 1 {
            let (a, b, c) = (inner[ring[0]], inner[ring[k]], inner[ring[k + 1]]);
            n += (b - a).cross(c - a) * 0.5;
            volume += (a - o).dot((b - o).cross(c - o)) / 6.0;
        }
        area += n.magnitude();
        for k in 0..ring.len() {
            let (a, b) = (ring[k], ring[(k + 1) % ring.len()]);
            // The other face holds the edge walked the other way.
            let j = rings
                .iter()
                .position(|q| (0..q.len()).any(|m| q[m] == b && q[(m + 1) % q.len()] == a))
                .unwrap();
            if i < j {
                let angle = normals[i].dot(normals[j]).clamp(-1.0, 1.0).acos();
                mean += inner[a].distance(inner[b]) * angle / 2.0;
            }
        }
    }
    volume + area * r + mean * r * r + 4.0 / 3.0 * core::f64::consts::PI * r.powi(3)
}

/// A frustum of a hexagonal pyramid, a regular hexagon of circumradius
/// 3 at `z = 0` narrowing to one of 1.5 at `z = 2`: every vertex joins
/// three edges, the base's at an obtuse corner whose ball's foot on the
/// base stands nearly a quarter turn from the middle of its triangle.
/// Every edge rounded at 1/2, every vertex closes on a sphere and the
/// volume is Steiner's; a sphere charted with a pole beside that foot
/// leaves the solid unsound.
#[test]
fn a_hexagonal_frustum_s_obtuse_corners_round_on_their_spheres() {
    use ogeom_math::Point;
    let ring = |radius: f64, z: f64| {
        (0..6).map(move |k| {
            let t = f64::from(k) * core::f64::consts::PI / 3.0;
            Point::new(radius * t.cos(), radius * t.sin(), z)
        })
    };
    let points: Vec<Point> = ring(3.0, 0.0).chain(ring(1.5, 2.0)).collect();
    let mut rings = vec![vec![5, 4, 3, 2, 1, 0], vec![6, 7, 8, 9, 10, 11]];
    rings.extend((0..6).map(|k| vec![k, (k + 1) % 6, 6 + (k + 1) % 6, 6 + k]));
    let mut m = Model::new();
    let s = ogeom_algo::make_polyhedron(&mut m, &points, &rings, T)
        .unwrap()
        .shape;
    let r = 0.5;
    let edges = explore_unique(&m, &s, ShapeType::Edge).unwrap();
    assert_eq!(edges.len(), 18);
    let request =
        Request::from_rounds(&edges.iter().map(|e| (e.clone(), r)).collect::<Vec<_>>(), T).unwrap();
    let built = run(&mut m, &s, &request, T).unwrap().unwrap().shape;
    let found = ogeom_algo::check(&m, &built, T).unwrap();
    assert!(found.is_valid(), "{:?}", found.problems);
    assert_eq!(count_of(&m, &built, ogeom_geom::SurfaceKind::Sphere), 12);
    let want = steiner(&points, &rings, r);
    let got = volume(&m, &built);
    assert!((got - want).abs() < 1e-6, "{got} against {want}");
}
