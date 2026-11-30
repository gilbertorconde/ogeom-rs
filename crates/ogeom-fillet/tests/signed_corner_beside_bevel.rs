//! A convex and a concave band beside an edge left sharp, in a request
//! that also bevels an edge apart from them: the bevels first, then the
//! rounds as a request of rounds alone on what the bevels left.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_core::Tolerances;
use ogeom_fillet::{BlendRequest, BlendSection, Chamfer, RoundProfile};
use ogeom_math::{Direction, Frame, Point};
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

fn fine() -> ogeom_mesh::Deflection {
    ogeom_mesh::Deflection {
        chord: 1e-4,
        ..ogeom_mesh::Deflection::default()
    }
}

fn point_of(m: &Model, v: &Shape) -> Point {
    let p = m
        .node(v)
        .and_then(|n| n.data().as_vertex().map(|d| d.point))
        .unwrap();
    v.transform(m.datums()).unwrap().apply(p)
}

/// The edge of `s` whose two ends satisfy `on`.
fn edge_where(m: &Model, s: &Shape, on: impl Fn(Point) -> bool) -> Shape {
    explore_unique(m, s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .find(|e| {
            ogeom_algo::edge_vertices(m, e)
                .unwrap()
                .is_some_and(|(a, b)| on(point_of(m, &a)) && on(point_of(m, &b)))
        })
        .expect("the edge")
}

/// The face of `s` holding `p` inside it.
fn face_at(m: &Model, s: &Shape, p: Point) -> Shape {
    explore_unique(m, s, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| {
            ogeom_algo::classify_on_face(m, f, p, fine(), T)
                .is_ok_and(|c| c == ogeom_algo::Containment::In)
        })
        .expect("the face")
}

fn volume(m: &Model, s: &Shape) -> f64 {
    ogeom_algo::volume_properties(m, s, fine(), T).unwrap().mass
}

/// The conic profile's weight for `rho`.
fn conic(rho: f64) -> f64 {
    rho / (1.0 - rho)
}

/// The area a conic section of weight `w < 1` takes off (or adds to) a
/// square corner between legs `d1` and `d2`: the control triangle less the
/// segment between the arc and its chord, whose share of the triangle is
/// affine-invariant and read on the unit circle.
fn corner_area(d1: f64, d2: f64, w: f64) -> f64 {
    let t = w.acos();
    let share = (t - t.sin() * t.cos()) * t.cos() / t.sin().powi(3);
    0.5 * d1 * d2 * (1.0 - share)
}

/// The depth below the wall's line `u` along the floor of the conic of
/// weight `w < 1` with legs `a` (along the floor) and `b` (up the wall) on
/// a square corner, read in the affine image of the unit circle's arc.
fn conic_depth(a: f64, b: f64, w: f64, u: f64) -> f64 {
    if u >= a {
        return 0.0;
    }
    // The rational quadratic from (a, 0) through the shoulder (0, 0) to
    // (0, b); solve for its parameter at `u` along the floor by bisection.
    let at = |t: f64| {
        let (b0, b1, b2) = ((1.0 - t) * (1.0 - t), 2.0 * t * (1.0 - t) * w, t * t);
        let d = b0 + b1 + b2;
        (a * b0 / d, b * b2 / d)
    };
    let (mut lo, mut hi) = (0.0, 1.0);
    for _ in 0..80 {
        let mid = f64::midpoint(lo, hi);
        if at(mid).0 > u {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    at(f64::midpoint(lo, hi)).1
}

/// An L: a 20 x 20 x 20 block with the corner above z = 8 and past x = 8
/// taken out. Its re-entrant edge along y through (8, y, 8), the floor's
/// front edge (y = 0, z = 8), the upright's top back edge (x = 0, z = 20),
/// and the floor, front and top faces.
fn l_bracket(m: &mut Model) -> (Shape, [Shape; 3], [Shape; 3]) {
    let block = ogeom_algo::make_box(m, Frame::WORLD, (20.0, 20.0, 20.0), T)
        .unwrap()
        .shape;
    let corner = Frame::new(Point::new(8.0, -1.0, 8.0), Direction::Z, Direction::X, T).unwrap();
    let notch = ogeom_algo::make_box(m, corner, (20.0, 22.0, 20.0), T)
        .unwrap()
        .shape;
    let s = ogeom_bool::cut(m, &block, &notch, T).unwrap().shape;
    let crease = edge_where(m, &s, |p| {
        (p.x - 8.0).abs() < 1e-9 && (p.z - 8.0).abs() < 1e-9
    });
    let front_edge = edge_where(m, &s, |p| {
        p.y.abs() < 1e-9 && (p.z - 8.0).abs() < 1e-9 && p.x >= 8.0 - 1e-9
    });
    let back_top = edge_where(m, &s, |p| p.x.abs() < 1e-9 && (p.z - 20.0).abs() < 1e-9);
    let floor = face_at(m, &s, Point::new(14.0, 10.0, 8.0));
    let front = face_at(m, &s, Point::new(14.0, 0.0, 4.0));
    let top = face_at(m, &s, Point::new(4.0, 10.0, 20.0));
    (s, [crease, front_edge, back_top], [floor, front, top])
}

fn asym(face: &Shape, a: f64, b: f64) -> BlendSection {
    BlendSection::RoundDistances {
        face: face.clone(),
        on_face: a,
        on_other: b,
        profile: RoundProfile::Conic(0.4),
    }
}

fn bevel(face: &Shape, a: f64, b: f64) -> BlendSection {
    BlendSection::Chamfer(Chamfer::Distances {
        face: face.clone(),
        on_face: a,
        on_other: b,
    })
}

fn build(
    m: &mut Model,
    s: &Shape,
    request: &[(Shape, BlendSection)],
) -> ogeom_core::OgeomResult<ogeom_algo::Built> {
    request
        .iter()
        .fold(BlendRequest::new(), |r, (e, section)| {
            r.edge(e.clone(), section.clone())
        })
        .build(m, s, T)
}

/// Builds `request` in its order and reversed: each valid, every edge
/// generating its band, the same solid either way; the first build.
fn either_order(
    m: &mut Model,
    s: &Shape,
    request: &[(Shape, BlendSection)],
) -> (ogeom_algo::Built, f64) {
    let mut reversed = request.to_vec();
    reversed.reverse();
    let mut found = Vec::new();
    for asked in [request.to_vec(), reversed] {
        let built = build(m, s, &asked).unwrap();
        let check = ogeom_algo::check(m, &built.shape, T).unwrap();
        assert!(check.is_valid(), "{:?}", check.problems);
        for (e, _) in &asked {
            assert!(!built.history.generated(e).is_empty(), "each band");
        }
        let v = volume(m, &built.shape);
        found.push((built, v));
    }
    assert!(
        (found[0].1 - found[1].1).abs() <= 1e-9 * found[0].1,
        "either order: {} and {}",
        found[0].1,
        found[1].1
    );
    found.swap_remove(0)
}

/// How far any point of `shape`'s mesh within `radius` of `centre` stands
/// outside `inside`, which is negative within the solid's reference.
fn outside_near(
    m: &Model,
    shape: &Shape,
    centre: Point,
    radius: f64,
    inside: impl Fn(Point) -> f64,
) -> f64 {
    let deflection = ogeom_mesh::Deflection {
        chord: 1e-3,
        ..ogeom_mesh::Deflection::default()
    };
    let mut worst = f64::NEG_INFINITY;
    for f in explore_unique(m, shape, ShapeType::Face).unwrap() {
        for p in ogeom_mesh::triangulate_face(m, &f, deflection, T)
            .unwrap()
            .positions
        {
            if p.distance(centre) <= radius {
                worst = worst.max(inside(p));
            }
        }
    }
    worst
}

/// How far `p` stands outside the box from `lo` to `hi`; negative inside.
fn out_of_box(p: Point, lo: [f64; 3], hi: [f64; 3]) -> f64 {
    let q = [p.x, p.y, p.z];
    (0..3)
        .map(|i| (lo[i] - q[i]).max(q[i] - hi[i]))
        .fold(f64::NEG_INFINITY, f64::max)
}

/// The L-bracket's front corner (8, 0, 8): the floor's front edge convex
/// and cut by an asymmetric round, the re-entrant edge concave and filled,
/// the upright's front edge left sharp; and a bevel on the upright's top
/// back edge, which meets neither band. The bevel is cut first and the
/// pair then closes on one patch as it does with no bevel asked.
///
/// The oracle, none of it the construction:
/// - the bevel's prism, `20 p q / 2`, comes off whole: the bevel stands
///   more than ten from the corner and its prism holds nothing of either
///   band;
/// - away from the corner the bracket loses the convex conic corner along
///   the floor's 12 and gains the fill along the re-entrant edge's 20, each
///   section's area a closed form; what the corner adds or takes stays
///   within the cube of the widest leg;
/// - every point of the result near the corner lies in the bracket or the
///   fill, and every point near the bevel behind the bevel's plane.
#[test]
fn a_convex_and_a_concave_band_beside_an_edge_left_sharp_close_beside_a_bevel() {
    let w = conic(0.4);
    let (a, b) = (2.0, 1.0);
    let r = 1.5;
    let (p, q) = (1.2, 0.8);
    let mut m = Model::new();
    let (s, [crease, front_edge, back_top], [floor, front, top]) = l_bracket(&mut m);
    let request = [
        (front_edge.clone(), asym(&floor, a, b)),
        (crease.clone(), BlendSection::Round(r)),
        (back_top.clone(), bevel(&top, p, q)),
    ];
    let (built, v) = either_order(&mut m, &s, &request);

    // Naming the other faces builds the same solid.
    let other = [
        (front_edge.clone(), asym(&front, b, a)),
        (crease.clone(), BlendSection::Round(r)),
        (back_top.clone(), bevel(&top, p, q)),
    ];
    let again = build(&mut m, &s, &other).unwrap();
    assert_eq!(volume(&m, &again.shape).to_bits(), v.to_bits());

    // The bevel's prism off whole: against the pair asked with no bevel.
    let pair = build(&mut m, &s, &request[..2]).unwrap();
    let prism = 20.0 * 0.5 * p * q;
    let bevel_gap = (volume(&m, &pair.shape) - prism - v).abs();
    assert!(
        bevel_gap <= 1e-10,
        "the bevel takes {bevel_gap} off its prism"
    );

    // Away from the corner: each section along its edge.
    let taken = corner_area(a, b, w);
    let filled = r * r * (1.0 - core::f64::consts::FRAC_PI_4);
    let near = v - (5120.0 - prism - 12.0 * taken + 20.0 * filled);
    let cube = a.max(b).max(r).powi(3);
    assert!(near.abs() <= cube, "{near} at the corner, past {cube}");

    // Near the corner the result lies in the bracket or the fill.
    let fill = |pt: Point| {
        let floor = out_of_box(pt, [0.0; 3], [20.0, 20.0, 8.0]);
        let upright = out_of_box(pt, [0.0; 3], [8.0, 20.0, 20.0]);
        let (u, h) = (pt.x - 8.0, pt.z - 8.0);
        let under = if u < r && pt.y >= -1e-9 {
            // The concave round's ball at (8 + r, ., 8 + r).
            let (du, dh) = (r - u.max(0.0), r - h);
            if dh > 0.0 && du > 0.0 {
                r - du.hypot(dh)
            } else {
                h
            }
        } else {
            f64::INFINITY
        };
        floor.min(upright).min(under)
    };
    let past = outside_near(&m, &built.shape, Point::new(8.0, 0.0, 8.0), 6.0, fill);
    assert!(
        past <= 1e-6,
        "the corner stands {past} outside its reference"
    );
    // The bevel's face: its corners where the legs put them, and the
    // upright's top back corners gone.
    let corners: Vec<Point> = explore_unique(&m, &built.shape, ShapeType::Vertex)
        .unwrap()
        .iter()
        .map(|v| point_of(&m, v))
        .collect();
    let has = |at: Point| corners.iter().any(|c| c.distance(at) <= 1e-9);
    for y in [0.0, 20.0] {
        assert!(has(Point::new(p, y, 20.0)) && has(Point::new(0.0, y, 20.0 - q)));
        assert!(!has(Point::new(0.0, y, 20.0)));
    }

    // Along the floor's front edge past the corner, nothing of the result
    // stands inside the convex band's conic: `y` in along the floor, the
    // depth below it read on the section.
    let conic_out = |pt: Point| {
        if pt.y < a && pt.z > 8.0 - b - 1e-9 {
            conic_depth(a, b, w, pt.y.max(0.0)) - (8.0 - pt.z)
        } else {
            f64::NEG_INFINITY
        }
    };
    let past = outside_near(&m, &built.shape, Point::new(16.0, 0.0, 8.0), 3.0, conic_out);
    assert!(
        past <= 1e-9,
        "the convex band stands {past} inside its conic"
    );
}

fn refusal(m: &mut Model, s: &Shape, request: &[(Shape, BlendSection)]) -> String {
    build(m, s, request).expect_err("refused").to_string()
}

/// What stays refused by name beside a bevel, each pinned: a bevel meeting
/// one of the pair's edges at its far end (that corner and the signed one
/// are then read together, and the signed one is not closed among bevels),
/// and a concave edge left sharp, refused with a bevel apart as it is with
/// none.
#[test]
fn a_signed_pair_whose_edge_meets_a_bevel_or_whose_sharp_edge_is_concave_is_refused_by_name() {
    let mut m = Model::new();
    let (s, [crease, front_edge, _], [floor, front, _]) = l_bracket(&mut m);
    let right_front = edge_where(&m, &s, |p| (p.x - 20.0).abs() < 1e-9 && p.y.abs() < 1e-9);
    let request = [
        (front_edge.clone(), asym(&floor, 2.0, 1.0)),
        (crease.clone(), BlendSection::Round(1.5)),
        (right_front, bevel(&front, 0.8, 0.6)),
    ];
    let message = refusal(&mut m, &s, &request);
    assert!(message.contains("both cut or both fill"), "{message}");

    // The L-bracket with a block standing on its floor against its wall:
    // the block's top front edge convex, its top's crease against the wall
    // concave, and its upright against the wall, left sharp, concave too.
    let mut m = Model::new();
    let (s, ..) = l_bracket(&mut m);
    let step = ogeom_algo::make_box(
        &mut m,
        Frame::new(Point::new(8.0, 0.0, 8.0), Direction::Z, Direction::X, T).unwrap(),
        (6.0, 6.0, 4.0),
        T,
    )
    .unwrap()
    .shape;
    let s = ogeom_bool::fuse(&mut m, &s, &step, T).unwrap().shape;
    let block_front = edge_where(&m, &s, |p| {
        (p.y - 6.0).abs() < 1e-9 && (p.z - 12.0).abs() < 1e-9
    });
    let block_back = edge_where(&m, &s, |p| {
        (p.x - 8.0).abs() < 1e-9 && (p.z - 12.0).abs() < 1e-9
    });
    let back_top = edge_where(&m, &s, |p| p.x.abs() < 1e-9 && (p.z - 20.0).abs() < 1e-9);
    let block_top = face_at(&m, &s, Point::new(11.0, 3.0, 12.0));
    let top = face_at(&m, &s, Point::new(4.0, 10.0, 20.0));
    let request = [
        (block_front, asym(&block_top, 1.5, 1.0)),
        (block_back, BlendSection::Round(1.0)),
        (back_top, bevel(&top, 1.2, 0.8)),
    ];
    let message = refusal(&mut m, &s, &request);
    assert!(message.contains("both cut or both fill"), "{message}");
}

/// Setback corners standing on one side of the vertex: at three planes the
/// convex band's corner and the concave band's on the sharp edge's line
/// always stand either side (ADR 0001), so this takes the first vertex
/// where they need not, one face curved. The L-bracket's front cut to a
/// cylinder along x: the floor's front edge a ruling, still straight, the
/// upright's front edge an arc. The pair is refused by name there, with a
/// bevel apart and with none.
#[test]
fn a_signed_pair_at_a_vertex_with_a_curved_face_is_refused_by_name() {
    let mut m = Model::new();
    let (s, ..) = l_bracket(&mut m);
    let drum = ogeom_algo::make_cylinder(
        &mut m,
        Frame::new(Point::new(-1.0, 30.0, 10.0), Direction::X, Direction::Y, T).unwrap(),
        30.0,
        22.0,
        T,
    )
    .unwrap()
    .shape;
    let s = ogeom_bool::common(&mut m, &s, &drum, T).unwrap().shape;
    let y8 = 30.0 - (900.0_f64 - 4.0).sqrt();
    let front_edge = edge_where(&m, &s, |p| {
        (p.y - y8).abs() < 1e-9 && (p.z - 8.0).abs() < 1e-9 && p.x >= 8.0 - 1e-9
    });
    let crease = edge_where(&m, &s, |p| {
        (p.x - 8.0).abs() < 1e-9 && (p.z - 8.0).abs() < 1e-9
    });
    // The upright's top back edge, its ends on planes.
    let back_top = edge_where(&m, &s, |p| {
        (p.y - 20.0).abs() < 1e-9 && (p.z - 20.0).abs() < 1e-9
    });
    let floor = face_at(&m, &s, Point::new(14.0, 10.0, 8.0));
    let top = face_at(&m, &s, Point::new(4.0, 10.0, 20.0));
    let pair = [
        (front_edge, asym(&floor, 1.5, 1.0)),
        (crease, BlendSection::Round(1.0)),
    ];
    let mut beside = pair.to_vec();
    beside.push((back_top, bevel(&top, 1.2, 0.8)));
    for request in [&pair[..], &beside[..]] {
        let message = refusal(&mut m, &s, request);
        assert!(
            message.contains("each is a round or a bevel on a straight edge between planes"),
            "{message}"
        );
    }
}
