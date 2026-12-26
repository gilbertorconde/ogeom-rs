//! Setback corners: the bands at a vertex stopped a chosen distance along
//! their edges, and one patch over the opening between them.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_core::Tolerances;
use ogeom_fillet::{BlendRequest, Setbacks, analyse_blend, round_vertex_setback};
use ogeom_geom::{Continuity, Curve3d as _};
use ogeom_math::{Direction, Frame, Point, Vector};
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// How far apart two builds' patch controls may stand and be the same
/// patch: a tenth of the confusion tolerance, within which the kernel takes
/// two points as one. Built in another order or turned, the patch's nets
/// differ by the rounding of their fit, a few billionths on a 20 cube.
const SAME: f64 = 1e-8;

fn at(x: f64, y: f64, z: f64) -> Frame {
    Frame::new(Point::new(x, y, z), Direction::Z, Direction::X, T).unwrap()
}

/// The edge of `s` passing nearest `p`, 64 samples along each.
fn edge_near(m: &Model, s: &Shape, p: [f64; 3]) -> Shape {
    let q = Point::new(p[0], p[1], p[2]);
    let d = |e: &Shape| {
        let (c, (a, b)) = ogeom_algo::placed_edge_curve(m, e, T).unwrap().unwrap();
        (0..=64)
            .map(|i| {
                c.point_at(a + (b - a) * f64::from(i) / 64.0, T)
                    .unwrap()
                    .distance(q)
            })
            .fold(f64::INFINITY, f64::min)
    };
    explore_unique(m, s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .min_by(|a, b| d(a).total_cmp(&d(b)))
        .unwrap()
}

/// The vertex of `s` standing at `p`.
fn vertex_at(m: &Model, s: &Shape, p: [f64; 3]) -> Shape {
    let q = Point::new(p[0], p[1], p[2]);
    explore_unique(m, s, ShapeType::Vertex)
        .unwrap()
        .into_iter()
        .find(|v| {
            m.node(v)
                .and_then(|n| n.data().as_vertex().map(|d| d.point))
                .is_some_and(|x| x.distance(q) < 1e-9)
        })
        .expect("a vertex there")
}

fn volume(m: &Model, s: &Shape) -> f64 {
    let deflection = ogeom_mesh::Deflection {
        chord: 1e-3,
        ..ogeom_mesh::Deflection::default()
    };
    ogeom_algo::volume_properties(m, s, deflection, T)
        .unwrap()
        .mass
}

fn valid(m: &Model, s: &Shape) {
    let diagnosis = ogeom_algo::check(m, s, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
}

/// A 20 x 20 x 10 block and its corner at the origin's top, (0, 0, 10),
/// with the three edges leaving it.
fn block() -> (Model, Shape, Shape, Vec<Shape>) {
    let mut m = Model::new();
    let b = ogeom_algo::make_box(&mut m, at(0.0, 0.0, 0.0), (20.0, 20.0, 10.0), T)
        .unwrap()
        .shape;
    let edges: Vec<Shape> = [[10.0, 0.0, 10.0], [0.0, 10.0, 10.0], [0.0, 0.0, 5.0]]
        .iter()
        .map(|p| edge_near(&m, &b, *p))
        .collect();
    let v = vertex_at(&m, &b, [0.0, 0.0, 10.0]);
    (m, b, v, edges)
}

fn even(setback: f64, continuity: Continuity) -> Setbacks {
    Setbacks {
        per_edge: Vec::new(),
        default: setback,
        continuity,
    }
}

#[test]
fn a_setback_of_the_radius_is_the_ball_s_corner() {
    let (mut m, b, v, edges) = block();
    let setback = round_vertex_setback(&mut m, &b, &v, 2.0, &even(2.0, Continuity::G1), T)
        .unwrap()
        .shape;
    let ball = BlendRequest::new()
        .round(edges.iter().cloned(), 2.0)
        .build(&mut m, &b, T)
        .unwrap()
        .shape;
    valid(&m, &setback);
    let (a, c) = (volume(&m, &setback), volume(&m, &ball));
    assert!((a - c).abs() < 1e-12, "{a} against {c}");
}

/// The patch a setback corner of `continuity` builds at the block's
/// corner, its bands stopped 5 from the vertex: its faces, one on each
/// side of the opening, and the patch's worst tangency against the faces
/// round it and between its own faces.
fn five_back(continuity: Continuity) -> (Model, Shape, Vec<Shape>, f64) {
    let (mut m, b, v, _) = block();
    let rounded = round_vertex_setback(&mut m, &b, &v, 2.0, &even(5.0, continuity), T).unwrap();
    valid(&m, &rounded.shape);
    let patch = rounded.history.generated(&v).to_vec();
    assert_eq!(patch.len(), 6, "a face on each side of the opening");
    let mut outside = 0;
    let mut tangency = 0.0_f64;
    for face in &patch {
        for c in analyse_blend(&m, &rounded.shape, face, 17, T).unwrap() {
            if !patch.iter().any(|f| f.is_same(&c.neighbour)) {
                outside += 1;
            }
            tangency = tangency.max(c.tangency_error);
        }
    }
    assert_eq!(outside, 6, "three band ends and three faces");
    (m, rounded.shape, patch, tangency)
}

#[test]
fn a_setback_corner_stops_each_band_at_its_setback_tangent_to_the_patch() {
    let (m, rounded, patch, tangency) = five_back(Continuity::G1);
    assert!(
        tangency < 1e-3,
        "the patch meets its neighbours within {tangency} rad"
    );
    // Every point of the patch's boundary on a band's end lies 5 along
    // that band's edge from the vertex: on x = 5, y = 5 or z = 10 - 5.
    let edges: Vec<Shape> = patch
        .iter()
        .flat_map(|f| explore_unique(&m, f, ShapeType::Edge).unwrap())
        .collect();
    for e in &edges {
        if edges.iter().filter(|x| x.is_same(e)).count() > 1 {
            // Between two of the patch's own faces.
            continue;
        }
        let Some((c, (lo, hi))) = ogeom_algo::placed_edge_curve(&m, e, T).unwrap() else {
            // A face's pole, at the patch's centre.
            continue;
        };
        let p = c.point_at(f64::midpoint(lo, hi), T).unwrap();
        let on_face = p.x.abs() < 1e-6 || p.y.abs() < 1e-6 || (p.z - 10.0).abs() < 1e-6;
        let on_end =
            (p.x - 5.0).abs() < 1e-6 || (p.y - 5.0).abs() < 1e-6 || (p.z - 5.0).abs() < 1e-6;
        assert!(on_face || on_end, "a patch edge at {p:?}");
    }
    // The setback corner takes off more than the ball's corner does.
    let (mut m2, b, v, edges) = block();
    let ball = BlendRequest::new()
        .round(edges.iter().cloned(), 2.0)
        .build(&mut m2, &b, T)
        .unwrap()
        .shape;
    let _ = v;
    assert!(volume(&m, &rounded) < volume(&m2, &ball));
}

#[test]
fn a_setback_corner_asked_g2_is_refused_by_name_while_bands_are_circular() {
    // At a band's arc end on a face the arc bends the patch at 1/r along
    // itself; the face asks no bend across its trim, which runs along
    // the arc's direction there.
    let (mut m, b, v, _) = block();
    let refused = round_vertex_setback(&mut m, &b, &v, 2.0, &even(5.0, Continuity::G2), T);
    let Err(e) = refused else {
        panic!("a G2 setback corner built against circular bands");
    };
    assert!(
        e.to_string()
            .contains("curvature continuous with their faces"),
        "{e}"
    );
}

/// A square pyramid cut from a 20 cube by four planes leaning in from its
/// top edges to the apex at (0, 0, 10): four edges meet there.
fn pyramid(m: &mut Model) -> Shape {
    let base = ogeom_algo::make_box(m, at(-10.0, -10.0, -10.0), (20.0, 20.0, 20.0), T)
        .unwrap()
        .shape;
    let mut solid = base;
    // Four planes leaning in from the base's top edges to the apex at
    // (0, 0, 10), each cutting a half-space off.
    for (nx, ny) in [(1.0, 0.0), (-1.0, 0.0), (0.0, 1.0), (0.0, -1.0)] {
        let normal = ogeom_math::Vector::new(nx, ny, 1.0);
        let across = ogeom_math::Vector::new(-ny, nx, 0.0);
        let side = normal.cross(across) / normal.cross(across).magnitude();
        let corner = Point::new(0.0, 0.0, 10.0) - across * 40.0 - side * 40.0;
        let frame = Frame::new(
            corner,
            Direction::new(normal, T).unwrap(),
            Direction::new(across, T).unwrap(),
            T,
        )
        .unwrap();
        let away = ogeom_algo::make_box(m, frame, (80.0, 80.0, 40.0), T)
            .unwrap()
            .shape;
        solid = ogeom_bool::cut(m, &solid, &away, T).unwrap().shape;
    }
    solid
}

#[test]
fn a_setback_corner_rounds_a_square_pyramid_s_apex() {
    let mut m = Model::new();
    let solid = pyramid(&mut m);
    let apex = vertex_at(&m, &solid, [0.0, 0.0, 10.0]);
    let rounded =
        round_vertex_setback(&mut m, &solid, &apex, 1.0, &even(4.0, Continuity::G1), T).unwrap();
    valid(&m, &rounded.shape);
}

#[test]
fn a_setback_shorter_than_the_ball_s_is_refused() {
    let (mut m, b, v, _) = block();
    let refused = round_vertex_setback(&mut m, &b, &v, 2.0, &even(1.5, Continuity::G1), T);
    let Err(e) = refused else {
        panic!("a setback inside the ball's corner rounded");
    };
    assert!(
        e.to_string().contains("inside the ball's own corner"),
        "{e}"
    );
}

/// A sharp corner's case: the edge left sharp, the radius, the setbacks
/// named by edge index, and the default.
type SharpCase = (usize, f64, &'static [(usize, f64)], f64);

/// The block's corner with edge `sharp` of [`block`]'s left sharp and the
/// other two rounded at `radius`, set back as `per_edge` names by index
/// and `default` otherwise: valid, two patches, the
/// worst tangency of either against its neighbours, and, along the shrunk
/// side of the patch at the sharp edge, how its normal turns.
fn sharp_corner(
    sharp: usize,
    radius: f64,
    per_edge: &[(usize, f64)],
    default: f64,
) -> (f64, Vec<f64>, f64) {
    use ogeom_geom::Surface as _;
    let (mut m, b, v, edges) = block();
    let setbacks = Setbacks {
        per_edge: per_edge
            .iter()
            .map(|(k, s)| (edges[*k].clone(), *s))
            .collect(),
        default,
        continuity: Continuity::G1,
    };
    let rounded = ogeom_fillet::round_vertex_setback_sharp(
        &mut m,
        &b,
        &v,
        &edges[sharp],
        radius,
        &setbacks,
        T,
    )
    .unwrap();
    valid(&m, &rounded.shape);
    // Nothing of it stands outside the block.
    let past = farthest_out(&m, &rounded.shape, |p| {
        [-p.x, -p.y, -p.z, p.x - 20.0, p.y - 20.0, p.z - 10.0]
            .into_iter()
            .fold(f64::NEG_INFINITY, f64::max)
    });
    assert!(past <= 2e-4, "the corner stands {past} outside the block");
    let patches = rounded.history.generated(&v);
    assert_eq!(
        patches.len(),
        2,
        "a patch at the sharp edge and one over the rest"
    );
    let mut worst = 0.0_f64;
    for patch in patches {
        for c in analyse_blend(&m, &rounded.shape, patch, 17, T).unwrap() {
            worst = worst.max(c.tangency_error);
        }
    }
    let data = m.node(&patches[0]).unwrap().data().as_face().unwrap();
    let ogeom_geom::SurfaceGeometry::BSpline(surface) = m.geometry().surface(data.surface).unwrap()
    else {
        panic!("the patch at the sharp edge is a B-spline");
    };
    let turns: Vec<f64> = (0..=32)
        .map(|j| {
            let (du, dv) = surface.d1_at(1e-7, f64::from(j) / 32.0, T).unwrap();
            let n = du.cross(dv);
            let n = n / n.magnitude();
            let (start, _) = surface.d1_at(1e-7, 0.0, T).unwrap();
            let (_, dv0) = surface.d1_at(1e-7, 0.0, T).unwrap();
            let n0 = start.cross(dv0);
            (n.dot(n0 / n0.magnitude())).clamp(-1.0, 1.0).acos()
        })
        .collect();
    (worst, turns, volume(&m, &rounded.shape))
}

/// The block's corner with two edges rounded and the third left sharp: the
/// patch runs into the sharp edge at its setback, a three-sided patch there
/// turning its normal from one of the edge's faces to the other's, and
/// both patches meet every band end and face tangent.
#[test]
fn a_setback_corner_leaving_an_edge_sharp_runs_its_patch_into_that_edge() {
    let cases: [SharpCase; 6] = [
        // The top edges rounded, the upright left sharp, all set back 5.
        (2, 2.0, &[], 5.0),
        // The sharp edge cut farther off.
        (2, 2.0, &[(2, 8.0)], 5.0),
        // Uneven bands: at 6 and 4.
        (2, 2.0, &[(0, 6.0), (1, 4.0)], 5.0),
        // A top edge left sharp, the other top edge and the upright rounded.
        (0, 1.5, &[], 4.0),
        // A smaller and a larger radius.
        (2, 1.0, &[], 3.0),
        (2, 3.0, &[], 8.0),
    ];
    for (sharp, radius, per_edge, default) in cases {
        let (worst, turns, volume) = sharp_corner(sharp, radius, per_edge, default);
        eprintln!(
            "MEASURE sharp {sharp} worst {worst} volume {volume} turns {:?}",
            turns.iter().step_by(8).collect::<Vec<_>>()
        );
        assert!(
            worst < 2e-4,
            "the patches meet their neighbours within {worst} rad"
        );
        // The normal turns from one face's to the other's, a right angle,
        // one way all along the shrunk side.
        let last = turns[turns.len() - 1];
        assert!(
            (last - core::f64::consts::FRAC_PI_2).abs() < 1e-6,
            "turns {last}"
        );
        assert!(turns.windows(2).all(|w| w[1] >= w[0] - 1e-9), "{turns:?}");
        assert!(volume < 4000.0);
    }
}

/// Corners whose patch, tangent to every band end and face and fitted
/// freely, stands past a face of the block (by 0.01 to 0.11): each is
/// either closed with its patches held inside the vertex's planes, valid,
/// tangent to every neighbour and within the block, or refused by name;
/// never built outside the solid.
#[test]
fn a_sharp_corner_whose_free_patch_would_leave_the_block_closes_within_it_or_is_refused() {
    let cases: [SharpCase; 4] = [
        (2, 2.0, &[(2, 3.0)], 5.0),
        (2, 2.0, &[(0, 6.0), (1, 4.0), (2, 3.0)], 5.0),
        (1, 1.0, &[(0, 3.0), (2, 5.0)], 4.0),
        (0, 2.0, &[(1, 7.0)], 5.0),
    ];
    let mut built = 0;
    for (sharp, radius, per_edge, default) in cases {
        let (mut m, b, v, edges) = block();
        let setbacks = Setbacks {
            per_edge: per_edge
                .iter()
                .map(|(k, s)| (edges[*k].clone(), *s))
                .collect(),
            default,
            continuity: Continuity::G1,
        };
        let got = ogeom_fillet::round_vertex_setback_sharp(
            &mut m,
            &b,
            &v,
            &edges[sharp],
            radius,
            &setbacks,
            T,
        );
        match got {
            Ok(rounded) => {
                valid(&m, &rounded.shape);
                let mut worst = 0.0_f64;
                let mut past = f64::NEG_INFINITY;
                for patch in rounded.history.generated(&v) {
                    for c in analyse_blend(&m, &rounded.shape, patch, 17, T).unwrap() {
                        worst = worst.max(c.tangency_error);
                    }
                    let mesh = ogeom_mesh::triangulate_face(
                        &m,
                        patch,
                        ogeom_mesh::Deflection {
                            chord: 2e-5,
                            ..ogeom_mesh::Deflection::default()
                        },
                        T,
                    )
                    .unwrap();
                    for p in &mesh.positions {
                        past = past.max((-p.x).max(-p.y).max(p.z - 10.0));
                    }
                }
                eprintln!(
                    "{sharp} {radius} {per_edge:?}: built, tangent within {worst} rad, {past} past the block"
                );
                assert!(
                    worst < 2e-4,
                    "{sharp} {radius} {per_edge:?}: tangent within {worst}"
                );
                assert!(
                    past <= 2e-4,
                    "{sharp} {radius} {per_edge:?}: {past} outside the block"
                );
                built += 1;
            }
            Err(ogeom_core::OgeomError::NotDone(why)) => {
                eprintln!("{sharp} {radius} {per_edge:?}: refused: {why}");
            }
            Err(e) => panic!("{sharp} {radius} {per_edge:?}: refused otherwise: {e}"),
        }
    }
    eprintln!("{built} of 4 built within the block");
}

/// A sharp edge cut no farther from the vertex than the bands' rails stand
/// from its faces leaves no room for the trims from it: refused by name.
#[test]
fn a_sharp_edge_cut_inside_the_bands_is_refused_by_name() {
    let (mut m, b, v, edges) = block();
    let setbacks = Setbacks {
        per_edge: vec![(edges[2].clone(), 1.5)],
        default: 5.0,
        continuity: Continuity::G1,
    };
    let err =
        ogeom_fillet::round_vertex_setback_sharp(&mut m, &b, &v, &edges[2], 2.0, &setbacks, T)
            .unwrap_err()
            .to_string();
    assert!(err.contains("edge left sharp"), "{err}");
}

/// The block with all twelve edges to round, and its two top corners on
/// the edge y = 0, z = 10: (0, 0, 10) and (20, 0, 10).
fn two_corners() -> (Model, Shape, Vec<Shape>, [Shape; 2]) {
    let (m, b, _, _) = block();
    let edges = explore_unique(&m, &b, ShapeType::Edge).unwrap();
    let corners = [
        vertex_at(&m, &b, [0.0, 0.0, 10.0]),
        vertex_at(&m, &b, [20.0, 0.0, 10.0]),
    ];
    (m, b, edges, corners)
}

#[test]
fn two_setback_corners_on_one_edge_each_take_off_what_it_does_alone() {
    let (mut m, b, edges, [v0, v1]) = two_corners();
    let ball = BlendRequest::new()
        .round(edges.iter().cloned(), 2.0)
        .build(&mut m, &b, T)
        .unwrap()
        .shape;
    let cornered = |m: &mut Model, at: &[&Shape]| {
        let corners: Vec<(Shape, Setbacks)> = at
            .iter()
            .map(|v| ((*v).clone(), even(5.0, Continuity::G1)))
            .collect();
        corners
            .iter()
            .fold(
                BlendRequest::new().round(edges.iter().cloned(), 2.0),
                |r, (v, k)| r.setback(v.clone(), k.clone()),
            )
            .build(m, &b, T)
            .unwrap()
    };
    let first = cornered(&mut m, &[&v0]).shape;
    let second = cornered(&mut m, &[&v1]).shape;
    let both = cornered(&mut m, &[&v0, &v1]);
    let swapped = cornered(&mut m, &[&v1, &v0]).shape;
    valid(&m, &both.shape);
    valid(&m, &swapped);
    // Each corner's patch, one face or one per side, meets its three bands
    // and three faces, and its own faces, tangent.
    for v in [&v0, &v1] {
        let patch = both.history.generated(v);
        assert!(!patch.is_empty(), "the corner's patch");
        let mut neighbours: Vec<Shape> = Vec::new();
        let mut tangency = 0.0_f64;
        for face in patch {
            for c in analyse_blend(&m, &both.shape, face, 17, T).unwrap() {
                tangency = tangency.max(c.tangency_error);
                if !patch.iter().any(|f| f.is_same(&c.neighbour))
                    && !neighbours.iter().any(|n| n.is_same(&c.neighbour))
                {
                    neighbours.push(c.neighbour.clone());
                }
            }
        }
        assert_eq!(neighbours.len(), 6, "three bands and three faces");
        assert!(
            tangency < 1e-3,
            "a patch meets its neighbours within {tangency} rad"
        );
    }
    // The cells lie 10 apart along the shared edge, so each corner takes
    // off what it takes off alone, in either order.
    let vb = volume(&m, &ball);
    let alone = [vb - volume(&m, &first), vb - volume(&m, &second)];
    assert!(alone.iter().all(|a| *a > 0.0), "{alone:?}");
    for together in [vb - volume(&m, &both.shape), vb - volume(&m, &swapped)] {
        assert!(
            (together - alone[0] - alone[1]).abs() < 1e-9 * vb,
            "two corners take off {together}, each alone {alone:?}"
        );
    }
}

#[test]
fn setback_corners_at_the_radius_are_the_balls_corners() {
    let (mut m, b, edges, [v0, v1]) = two_corners();
    let ball = BlendRequest::new()
        .round(edges.iter().cloned(), 2.0)
        .build(&mut m, &b, T)
        .unwrap()
        .shape;
    let cornered = BlendRequest::new()
        .round(edges.iter().cloned(), 2.0)
        .setback(v0, even(2.0, Continuity::G1))
        .setback(v1, even(2.0, Continuity::G1))
        .build(&mut m, &b, T)
        .unwrap()
        .shape;
    valid(&m, &cornered);
    let (a, c) = (volume(&m, &cornered), volume(&m, &ball));
    assert!((a - c).abs() < 1e-12, "{a} against {c}");
}

#[test]
fn setback_corners_meeting_along_an_edge_or_missing_an_edge_are_refused_by_name() {
    let (mut m, b, edges, _) = two_corners();
    // (0, 0, 10) and (0, 0, 0) share the vertical edge, 10 long.
    let top = vertex_at(&m, &b, [0.0, 0.0, 10.0]);
    let bottom = vertex_at(&m, &b, [0.0, 0.0, 0.0]);
    let err = BlendRequest::new()
        .round(edges.iter().cloned(), 2.0)
        .setback(top.clone(), even(5.0, Continuity::G1))
        .setback(bottom, even(5.0, Continuity::G1))
        .build(&mut m, &b, T)
        .unwrap_err();
    assert!(err.to_string().contains("meet"), "{err}");
    // A setback corner rounds every edge at its vertex.
    let (mut m2, b2, v2, _) = block();
    let only_two: Vec<Shape> = [[10.0, 0.0, 10.0], [0.0, 10.0, 10.0]]
        .iter()
        .map(|p| edge_near(&m2, &b2, *p))
        .collect();
    let err = BlendRequest::new()
        .round(only_two.iter().cloned(), 2.0)
        .setback(v2.clone(), even(5.0, Continuity::G1))
        .build(&mut m2, &b2, T)
        .unwrap_err();
    assert!(err.to_string().contains("not among the edges"), "{err}");
    let err = BlendRequest::new()
        .round(edges.iter().cloned(), 2.0)
        .setback(top.clone(), even(5.0, Continuity::G1))
        .setback(top, even(5.0, Continuity::G1))
        .build(&mut m, &b, T)
        .unwrap_err();
    assert!(err.to_string().contains("named twice"), "{err}");
}

/// The farthest any point of `shape`'s mesh stands by `out`, a signed
/// distance outside the original solid.
fn farthest_out(m: &Model, shape: &Shape, out: impl Fn(Point) -> f64) -> f64 {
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
            worst = worst.max(out(p));
        }
    }
    worst
}

/// A prism on a parallelogram of sides 20, its second side at `angle`
/// degrees from x, raised along (`tilt`, 0, 10): the solid, the top of the
/// origin's edge, that vertex's edges (along x, along the slanted side, the
/// raised one), and how far a point stands outside the prism.
#[allow(clippy::type_complexity, reason = "test helper")]
fn prism(
    m: &mut Model,
    angle: f64,
    tilt: f64,
) -> (Shape, Shape, [Shape; 3], Box<dyn Fn(Point) -> f64>) {
    use ogeom_math::Vector;
    let a = angle.to_radians();
    let side = Vector::new(a.cos(), a.sin(), 0.0) * 20.0;
    let x = Vector::new(20.0, 0.0, 0.0);
    let pts = [
        Point::ORIGIN,
        Point::ORIGIN + x,
        Point::ORIGIN + x + side,
        Point::ORIGIN + side,
    ];
    let wire = ogeom_algo::make_polygon(m, &pts, true, T).unwrap().shape;
    let plane: ogeom_geom::SurfaceGeometry = ogeom_geom::PlaneSurface::over(
        ogeom_math::Plane::through(Point::ORIGIN, Direction::Z),
        (-1e3, 1e3),
        (-1e3, 1e3),
    )
    .unwrap()
    .into();
    let face = ogeom_algo::make_face(m, plane, &[wire], T).unwrap().shape;
    let up = Vector::new(tilt, 0.0, 10.0);
    let made = ogeom_algo::make_prism(m, &face, up, T).unwrap().shape;
    let solid = explore_unique(m, &made, ShapeType::Solid)
        .unwrap()
        .into_iter()
        .next()
        .unwrap_or(made);
    let top = Point::ORIGIN + up;
    let vertex = explore_unique(m, &solid, ShapeType::Vertex)
        .unwrap()
        .into_iter()
        .find(|v| {
            let p = m.node(v).unwrap().data().as_vertex().unwrap().point;
            v.transform(m.datums()).unwrap().apply(p).distance(top) < 1e-7
        })
        .expect("the prism's corner");
    let edges = [
        edge_near(m, &solid, [top.x + 5.0, top.y, top.z]),
        edge_near(
            m,
            &solid,
            [top.x + side.x / 4.0, top.y + side.y / 4.0, top.z],
        ),
        edge_near(m, &solid, [tilt / 2.0, 0.0, 5.0]),
    ];
    // The prism's six planes, each by a point and its outward normal.
    let inner = Point::ORIGIN + x * 0.5 + side * 0.5 + up * 0.5;
    let mut planes: Vec<(Point, Vector)> = vec![
        (Point::ORIGIN, Vector::new(0.0, 0.0, -1.0)),
        (top, Vector::new(0.0, 0.0, 1.0)),
    ];
    for (on, along) in [
        (Point::ORIGIN, x),
        (Point::ORIGIN + side, x),
        (Point::ORIGIN, side),
        (Point::ORIGIN + x, side),
    ] {
        let n = along.cross(up);
        let mut n = n / n.magnitude();
        if (inner - on).dot(n) > 0.0 {
            n = -n;
        }
        planes.push((on, n));
    }
    let out = move |p: Point| {
        planes
            .iter()
            .map(|(o, n)| (p - *o).dot(*n))
            .fold(f64::NEG_INFINITY, f64::max)
    };
    (solid, vertex, edges, Box::new(out))
}

/// The two corners whose patch stood farthest outside its solid: a setback
/// corner on a prism raised aslant, radius 0.5 set back 1, 4 and 2 (0.153
/// out), and one with its upright left sharp where the walls meet at 60
/// degrees, radius 2 set back 5 (0.096 out). Each is refused by name or
/// built with no point of it outside the solid past the bands' target.
#[test]
fn a_setback_corner_never_stands_outside_its_solid() {
    let check = |name: &str,
                 built: ogeom_core::OgeomResult<ogeom_algo::Built>,
                 m: &Model,
                 out: &dyn Fn(Point) -> f64| {
        match built {
            Ok(b) => {
                valid(m, &b.shape);
                let past = farthest_out(m, &b.shape, out);
                assert!(
                    past <= 2e-4,
                    "{name}: the corner stands {past} outside its solid"
                );
            }
            Err(ogeom_core::OgeomError::NotDone(why)) => eprintln!("{name}: refused: {why}"),
            Err(e) => panic!("{name}: refused otherwise: {e}"),
        }
    };
    let mut m = Model::new();
    let (solid, vertex, edges, out) = prism(&mut m, 90.0, 3.0);
    let setbacks = Setbacks {
        per_edge: edges.iter().cloned().zip([1.0, 4.0, 2.0]).collect(),
        default: 5.0,
        continuity: Continuity::G1,
    };
    let built = round_vertex_setback(&mut m, &solid, &vertex, 0.5, &setbacks, T);
    check("aslant", built, &m, &out);

    let mut m = Model::new();
    let (solid, vertex, edges, out) = prism(&mut m, 60.0, 0.0);
    let built = ogeom_fillet::round_vertex_setback_sharp(
        &mut m,
        &solid,
        &vertex,
        &edges[2],
        2.0,
        &even(5.0, Continuity::G1),
        T,
    );
    check("sixty", built, &m, &out);
}

/// A request with setback corners goes through the blend engine (ADR 0001,
/// §13 question 2): the block's corner (0, 0, 10), its three edges rounded 2 and
/// set back 5, builds with no boolean. Each strip ends square to its edge 5
/// from the corner: the solid has a vertex at each end's rail, 2 in from the
/// edge on each of its faces, and the corner generates its patch.
#[test]
fn a_setback_corner_rounds_through_the_engine_its_strips_ending_at_the_setbacks() {
    let (mut m, b, v, edges) = block();
    let corners = [(v.clone(), even(5.0, Continuity::G1))];
    let (built, work) = ogeom_bool::work::counted(|| {
        corners
            .iter()
            .fold(
                BlendRequest::new().round(edges.iter().cloned(), 2.0),
                |r, (v, k)| r.setback(v.clone(), k.clone()),
            )
            .build(&mut m, &b, T)
            .unwrap()
    });
    assert_eq!(work.face_pairs, 0, "built by the engine, no boolean");
    valid(&m, &built.shape);
    assert!(!built.history.generated(&v).is_empty(), "the patch");
    let points: Vec<Point> = explore_unique(&m, &built.shape, ShapeType::Vertex)
        .unwrap()
        .iter()
        .map(|x| m.node(x).unwrap().data().as_vertex().unwrap().point)
        .collect();
    let rails = [
        [5.0, 2.0, 10.0],
        [5.0, 0.0, 8.0],
        [2.0, 5.0, 10.0],
        [0.0, 5.0, 8.0],
        [2.0, 0.0, 5.0],
        [0.0, 2.0, 5.0],
    ];
    for [x, y, z] in rails {
        let want = Point::new(x, y, z);
        assert!(
            points.iter().any(|p| p.distance(want) < 1e-7),
            "a strip's end at {want:?}"
        );
    }
}

/// A rounded solid's corner patch: each of its B-spline faces' control net,
/// where it stands, its counts along `u` and `v`. A setback corner's bands
/// are cylinders and its face trims lie on planes, so these are its patch.
type Net = (usize, usize, Vec<Point>);

fn patch_nets(m: &Model, s: &Shape) -> Vec<Net> {
    let mut nets = Vec::new();
    for f in explore_unique(m, s, ShapeType::Face).unwrap() {
        let data = m.node(&f).unwrap().data().as_face().unwrap();
        let Some(ogeom_geom::SurfaceGeometry::BSpline(surface)) =
            m.geometry().surface(data.surface)
        else {
            continue;
        };
        let placed = f.transform(m.datums()).unwrap();
        let grid = surface.grid();
        let points = grid
            .points()
            .iter()
            .map(|c| placed.apply(c.point()))
            .collect();
        nets.push((grid.u_count(), grid.v_count(), points));
    }
    nets
}

/// How far patch `a`, carried by `g`, stands from patch `b`: each face of
/// `a` against the face of `b` whose controls' centroid is nearest, control
/// by control, its net read either way along `u` and `v` (a mirror walks a
/// face's side the other way); infinite where the faces or their nets do
/// not pair off. Nought to rounding where the two are one patch.
fn apart(a: &[Net], g: &ogeom_math::Transform, b: &[Net]) -> f64 {
    if a.len() != b.len() || a.is_empty() {
        return f64::INFINITY;
    }
    let centroid = |p: &[Point]| Point::centroid(p).unwrap();
    let mut worst = 0.0_f64;
    for (nu, nv, pa) in a {
        let pa: Vec<Point> = pa.iter().map(|p| g.apply(*p)).collect();
        let c = centroid(&pa);
        let (mu, mv, pb) = b
            .iter()
            .min_by(|x, y| {
                centroid(&x.2)
                    .distance(c)
                    .total_cmp(&centroid(&y.2).distance(c))
            })
            .unwrap();
        if (nu, nv) != (mu, mv) {
            return f64::INFINITY;
        }
        let read = |flip_u: bool, flip_v: bool| {
            let mut far = 0.0_f64;
            for i in 0..*nu {
                for j in 0..*nv {
                    let (k, l) = (
                        if flip_u { nu - 1 - i } else { i },
                        if flip_v { nv - 1 - j } else { j },
                    );
                    far = far.max(pa[i * nv + j].distance(pb[k * nv + l]));
                }
            }
            far
        };
        let best = [(false, false), (true, false), (false, true), (true, true)]
            .into_iter()
            .map(|(u, v)| read(u, v))
            .fold(f64::INFINITY, f64::min);
        worst = worst.max(best);
    }
    worst
}

/// `s` rebuilt from its own faces in `order` (indices into its faces as
/// explored): the same geometry, stored in another order.
fn refaced(m: &mut Model, s: &Shape, order: &[usize]) -> Shape {
    let faces = explore_unique(m, s, ShapeType::Face).unwrap();
    let faces: Vec<Shape> = order.iter().map(|i| faces[*i].clone()).collect();
    let shell = ogeom_algo::make_shell(m, &faces).unwrap().shape;
    ogeom_algo::make_solid(m, &[shell]).unwrap().shape
}

/// Orders of `s`'s faces that matter at the vertex standing at `corner`:
/// its faces first in every order (each cyclic order, each way round,
/// where more than three meet), then the rest; and the rest first.
fn face_orders(m: &Model, s: &Shape, corner: Point) -> Vec<Vec<usize>> {
    let faces = explore_unique(m, s, ShapeType::Face).unwrap();
    let (mut at, mut rest) = (Vec::new(), Vec::new());
    for (i, f) in faces.iter().enumerate() {
        let meets = explore_unique(m, f, ShapeType::Vertex)
            .unwrap()
            .iter()
            .any(|v| {
                let p = m.node(v).unwrap().data().as_vertex().unwrap().point;
                v.transform(m.datums()).unwrap().apply(p).distance(corner) < 1e-7
            });
        if meets { at.push(i) } else { rest.push(i) }
    }
    let k = at.len();
    let mut firsts: Vec<Vec<usize>> = Vec::new();
    if k == 3 {
        for a in 0..3 {
            for b in 0..3 {
                if a != b {
                    firsts.push(vec![at[a], at[b], at[3 - a - b]]);
                }
            }
        }
    } else {
        for start in 0..k {
            let turn: Vec<usize> = (0..k).map(|j| at[(start + j) % k]).collect();
            let mut back = turn.clone();
            back.reverse();
            firsts.push(turn);
            firsts.push(back);
        }
    }
    let mut orders: Vec<Vec<usize>> = firsts
        .iter()
        .map(|f| f.iter().chain(&rest).copied().collect())
        .collect();
    orders.push(rest.iter().rev().chain(&firsts[1]).copied().collect());
    orders
}

/// The vertex of `s` standing at `p`, where it stands.
fn placed_vertex(m: &Model, s: &Shape, p: Point) -> Shape {
    explore_unique(m, s, ShapeType::Vertex)
        .unwrap()
        .into_iter()
        .find(|v| {
            let q = m.node(v).unwrap().data().as_vertex().unwrap().point;
            v.transform(m.datums()).unwrap().apply(q).distance(p) < 1e-7
        })
        .expect("a vertex there")
}

/// A setback corner: how the solid is made, the vertex's point, the
/// radius, a point on each edge named and its setback, and the default.
struct Case {
    name: &'static str,
    solid: fn(&mut Model) -> Shape,
    corner: Point,
    radius: f64,
    named: &'static [([f64; 3], f64)],
    default: f64,
}

/// What a case builds on `s` placed by `g`: the rounded solid, or the
/// refusal's message.
fn corner_on(
    m: &mut Model,
    s: &Shape,
    g: &ogeom_math::Transform,
    case: &Case,
) -> Result<Shape, String> {
    let at = |p: [f64; 3]| g.apply(Point::new(p[0], p[1], p[2]));
    let v = placed_vertex(m, s, g.apply(case.corner));
    let setbacks = Setbacks {
        per_edge: case
            .named
            .iter()
            .map(|(p, d)| {
                let q = at(*p);
                (edge_near(m, s, [q.x, q.y, q.z]), *d)
            })
            .collect(),
        default: case.default,
        continuity: Continuity::G1,
    };
    round_vertex_setback(m, s, &v, case.radius, &setbacks, T)
        .map(|b| b.shape)
        .map_err(|e| e.to_string())
}

/// Turned about a slanted axis, moved, and mirrored in a slanted plane.
fn placements() -> Vec<(&'static str, ogeom_math::Transform)> {
    use ogeom_math::{Axis, Transform, Vector};
    let slant = Direction::new(Vector::new(1.0, 2.0, 3.0), T).unwrap();
    vec![
        (
            "turned",
            Transform::rotation(Axis::new(Point::new(3.0, -2.0, 1.0), slant), 0.7),
        ),
        (
            "moved",
            Transform::translation(Vector::new(13.0, -7.0, 5.5)),
        ),
        (
            "mirrored",
            Transform::plane_mirror(Point::new(1.0, 2.0, -3.0), slant),
        ),
    ]
}

/// The case's corner built on its solid as made, and the same corner on
/// that solid's faces stored in every order that matters and on the solid
/// turned, moved and mirrored: control for control the same patch, carried
/// along, to rounding, or the same refusal; with `every` false, two of
/// those orders and the mirror alone. The corner as made.
fn one_corner_every_way(case: &Case, every: bool) -> Result<(Model, Shape, Vec<Net>), String> {
    const ROUNDING: f64 = SAME;
    let identity = ogeom_math::Transform::IDENTITY;
    let mut m = Model::new();
    let s = (case.solid)(&mut m);
    let built = corner_on(&mut m, &s, &identity, case);
    let nets = built.as_ref().map(|r| patch_nets(&m, r)).ok();
    let compare =
        |what: &str, m: &Model, got: Result<Shape, String>, g: &ogeom_math::Transform| match (
            &built, &nets, got,
        ) {
            (Ok(_), Some(nets), Ok(r)) => {
                valid(m, &r);
                let off = apart(nets, g, &patch_nets(m, &r));
                assert!(
                    off <= ROUNDING,
                    "{}, {what}: the patch moved by {off:e}",
                    case.name
                );
            }
            (Err(want), _, Err(got)) => {
                assert_eq!(want, &got, "{}, {what}: refused otherwise", case.name);
            }
            (want, _, got) => panic!(
                "{}, {what}: {:?} where the solid as made gave {:?}",
                case.name,
                got.err(),
                want.as_ref().err()
            ),
        };
    let mut orders = face_orders(&m, &s, case.corner);
    if !every {
        // The corner's faces turned and walked the other way, and the
        // rest first.
        orders = vec![orders[1].clone(), orders[orders.len() - 1].clone()];
    }
    for order in orders {
        let again = refaced(&mut m, &s, &order);
        let got = corner_on(&mut m, &again, &identity, case);
        compare(&format!("faces {order:?}"), &m, got, &identity);
    }
    for (what, g) in placements() {
        if !every && what != "mirrored" {
            continue;
        }
        let placed = ogeom_algo::transformed(&mut m, &s, g).unwrap().shape;
        let got = corner_on(&mut m, &placed, &g, case);
        compare(what, &m, got, &g);
    }
    built.map(|r| (m, r, nets.unwrap_or_default()))
}

fn cube(m: &mut Model) -> Shape {
    ogeom_algo::make_box(m, at(0.0, 0.0, 0.0), (20.0, 20.0, 20.0), T)
        .unwrap()
        .shape
}

/// The 20 cube's corner (20, 0, 20) at radius 2, each band set back 5 (the
/// corner of the report): the patch is the opening's own, the same
/// control for control whatever order the cube stores its faces in and
/// wherever the cube stands, turned or mirrored.
#[test]
fn a_cube_s_setback_corner_is_the_same_whatever_its_faces_order() {
    let case = Case {
        name: "cube",
        solid: cube,
        corner: Point::new(20.0, 0.0, 20.0),
        radius: 2.0,
        named: &[],
        default: 5.0,
    };
    one_corner_every_way(&case, true).unwrap();
}

/// The symmetries of a corner of the cube that keep the corner: the turns
/// by a third about its diagonal and the mirrors in the three planes
/// through that diagonal and one of its edges.
fn cube_corner_symmetries(corner: Point, edges: [Vector; 3]) -> Vec<ogeom_math::Transform> {
    use ogeom_math::{Axis, Transform};
    let diagonal = Direction::new(edges[0] + edges[1] + edges[2], T).unwrap();
    let third = 2.0 * std::f64::consts::PI / 3.0;
    let mut out = vec![
        Transform::rotation(Axis::new(corner, diagonal), third),
        Transform::rotation(Axis::new(corner, diagonal), -third),
    ];
    for k in 0..3 {
        // The plane through the diagonal and edge k swaps the other two.
        let (a, b) = (edges[(k + 1) % 3], edges[(k + 2) % 3]);
        out.push(Transform::plane_mirror(
            corner,
            Direction::new(a - b, T).unwrap(),
        ));
    }
    out
}

/// A cube's corner with equal radii and setbacks has the corner's own
/// symmetries: a third of a turn about the diagonal and the mirrors
/// through it carry the patch onto itself, control for control, at a
/// setback of 5 and of 9 (where a blend of the face trims' planes squared
/// less steeply stood past the faces), and on the 20 by 20 by 10 block,
/// whose corner is the cube's though its edges differ in length.
#[test]
fn a_cube_s_setback_corner_has_the_corner_s_symmetry() {
    let cases = [
        (
            Case {
                name: "cube, 5 back",
                solid: cube,
                corner: Point::new(20.0, 0.0, 20.0),
                radius: 2.0,
                named: &[],
                default: 5.0,
            },
            [
                Vector::new(-1.0, 0.0, 0.0),
                Vector::new(0.0, 1.0, 0.0),
                Vector::new(0.0, 0.0, -1.0),
            ],
        ),
        (
            Case {
                name: "cube, 9 back",
                solid: cube,
                corner: Point::new(20.0, 0.0, 20.0),
                radius: 2.0,
                named: &[],
                default: 9.0,
            },
            [
                Vector::new(-1.0, 0.0, 0.0),
                Vector::new(0.0, 1.0, 0.0),
                Vector::new(0.0, 0.0, -1.0),
            ],
        ),
        (
            Case {
                name: "block",
                solid: |m| block_solid(m),
                corner: Point::new(0.0, 0.0, 10.0),
                radius: 2.0,
                named: &[],
                default: 5.0,
            },
            [
                Vector::new(1.0, 0.0, 0.0),
                Vector::new(0.0, 1.0, 0.0),
                Vector::new(0.0, 0.0, -1.0),
            ],
        ),
    ];
    for (case, edges) in cases {
        let mut m = Model::new();
        let s = (case.solid)(&mut m);
        let rounded = corner_on(&mut m, &s, &ogeom_math::Transform::IDENTITY, &case).unwrap();
        valid(&m, &rounded);
        let nets = patch_nets(&m, &rounded);
        for g in cube_corner_symmetries(case.corner, edges) {
            let off = apart(&nets, &g, &nets);
            assert!(
                off <= SAME,
                "{}: a symmetry of the corner moves its patch by {off:e}",
                case.name
            );
        }
    }
}

fn block_solid(m: &mut Model) -> Shape {
    ogeom_algo::make_box(m, at(0.0, 0.0, 0.0), (20.0, 20.0, 10.0), T)
        .unwrap()
        .shape
}

fn wedge(m: &mut Model) -> Shape {
    prism(m, 60.0, 0.0).0
}

fn aslant(m: &mut Model) -> Shape {
    prism(m, 90.0, 3.0).0
}

fn oblique(m: &mut Model) -> Shape {
    prism(m, 70.0, 4.0).0
}

/// Setback corners other than the cube's: the block's corner set back
/// unequally, named in two orders, a wedge's 60 degree corner, a prism
/// raised aslant set back 1, 4 and 2 at radius 0.5 (the corner that once
/// stood farthest outside its solid), an oblique prism's corner, and a
/// square pyramid's apex, where four edges meet.
const OTHER_CORNERS: [Case; 6] = [
    Case {
        name: "block, set back 3, 5 and 7",
        solid: block_solid,
        corner: Point::new(0.0, 0.0, 10.0),
        radius: 2.0,
        named: &[([10.0, 0.0, 10.0], 3.0), ([0.0, 10.0, 10.0], 7.0)],
        default: 5.0,
    },
    Case {
        name: "block, set back 3, 5 and 7, named the other way",
        solid: block_solid,
        corner: Point::new(0.0, 0.0, 10.0),
        radius: 2.0,
        named: &[
            ([0.0, 0.0, 5.0], 5.0),
            ([0.0, 10.0, 10.0], 7.0),
            ([10.0, 0.0, 10.0], 3.0),
        ],
        default: 1.0,
    },
    Case {
        name: "wedge",
        solid: wedge,
        corner: Point::new(0.0, 0.0, 10.0),
        radius: 2.0,
        named: &[],
        default: 5.0,
    },
    Case {
        name: "aslant",
        solid: aslant,
        corner: Point::new(3.0, 0.0, 10.0),
        radius: 0.5,
        named: &[
            ([8.0, 0.0, 10.0], 1.0),
            ([3.0, 5.0, 10.0], 4.0),
            ([1.5, 0.0, 5.0], 2.0),
        ],
        default: 5.0,
    },
    Case {
        name: "oblique",
        solid: oblique,
        corner: Point::new(4.0, 0.0, 10.0),
        radius: 1.0,
        named: &[([9.0, 0.0, 10.0], 4.0)],
        default: 3.0,
    },
    Case {
        name: "pyramid",
        solid: pyramid,
        corner: Point::new(0.0, 0.0, 10.0),
        radius: 1.0,
        named: &[],
        default: 4.0,
    },
];

/// The block's corner set back unequally, named in two orders, and the
/// wedge's corner, each the same on its solid's faces in two other orders
/// and on its mirror image; the two namings of the block's corner one
/// corner.
#[test]
fn setback_corners_of_a_block_and_a_wedge_are_the_same_whatever_their_faces_order() {
    let mut blocks = Vec::new();
    for case in &OTHER_CORNERS[..3] {
        let (m, rounded, nets) =
            one_corner_every_way(case, false).unwrap_or_else(|e| panic!("{}: {e}", case.name));
        valid(&m, &rounded);
        if case.name.starts_with("block") {
            blocks.push(nets);
        }
    }
    let off = apart(&blocks[0], &ogeom_math::Transform::IDENTITY, &blocks[1]);
    assert!(
        off <= SAME,
        "the block's corner named the other way moved by {off:e}"
    );
}

/// The prism raised aslant and the oblique prism's corners, each the same
/// on its solid's faces in two other orders and on its mirror image.
#[test]
fn setback_corners_of_slanted_prisms_are_the_same_whatever_their_faces_order() {
    for case in &OTHER_CORNERS[3..5] {
        let (m, rounded, _) =
            one_corner_every_way(case, false).unwrap_or_else(|e| panic!("{}: {e}", case.name));
        valid(&m, &rounded);
    }
}

/// A square pyramid's apex, where four edges meet, the same on its faces in
/// two other orders and on its mirror image.
#[test]
fn a_pyramid_s_setback_apex_is_the_same_whatever_its_faces_order() {
    one_corner_every_way(&OTHER_CORNERS[5], false).unwrap();
}

/// Each of [`OTHER_CORNERS`] the same on its solid's faces in every order
/// that matters at the corner, and turned, moved and mirrored.
#[test]
#[ignore = "heavy: six corners, each built a dozen times"]
fn setback_corners_of_other_solids_are_the_same_every_way() {
    for case in &OTHER_CORNERS {
        one_corner_every_way(case, true).unwrap_or_else(|e| panic!("{}: {e}", case.name));
    }
}

/// The cube's corner of the report on its faces in all 720 orders: one
/// patch, control for control.
#[test]
#[ignore = "heavy: the corner built 720 times"]
fn a_cube_s_setback_corner_is_the_same_on_every_order_of_its_faces() {
    let corner = Point::new(20.0, 0.0, 20.0);
    let mut m = Model::new();
    let s = cube(&mut m);
    let mine = |m: &mut Model, s: &Shape| {
        let v = placed_vertex(m, s, corner);
        let r = round_vertex_setback(m, s, &v, 2.0, &even(5.0, Continuity::G1), T)
            .unwrap()
            .shape;
        patch_nets(m, &r)
    };
    let first = mine(&mut m, &s);
    let mut order: Vec<usize> = (0..6).collect();
    // Heap's algorithm: every order of the six, each one swap from the last.
    let mut count = [0usize; 6];
    let mut seen = 1;
    let mut i = 0;
    while i < 6 {
        if count[i] < i {
            if i % 2 == 0 {
                order.swap(0, i);
            } else {
                order.swap(count[i], i);
            }
            let again = refaced(&mut m, &s, &order);
            let off = apart(
                &first,
                &ogeom_math::Transform::IDENTITY,
                &mine(&mut m, &again),
            );
            assert!(off <= SAME, "faces {order:?}: the patch moved by {off:e}");
            seen += 1;
            count[i] += 1;
            i = 0;
        } else {
            count[i] = 0;
            i += 1;
        }
    }
    assert_eq!(seen, 720);
}

/// The wedge's corner, its two top edges meeting at 60 degrees set back
/// alike: the mirror in the plane halving that angle, through the upright,
/// carries the patch onto itself.
#[test]
fn a_wedge_s_setback_corner_has_its_mirror_symmetry() {
    let mut m = Model::new();
    let s = wedge(&mut m);
    let case = &OTHER_CORNERS[2];
    let rounded = corner_on(&mut m, &s, &ogeom_math::Transform::IDENTITY, case).unwrap();
    let nets = patch_nets(&m, &rounded);
    let half = 30.0_f64.to_radians();
    let across = Direction::new(Vector::new(-half.sin(), half.cos(), 0.0), T).unwrap();
    let mirror = ogeom_math::Transform::plane_mirror(case.corner, across);
    let off = apart(&nets, &mirror, &nets);
    assert!(off <= SAME, "the mirror moves the patch by {off:e}");
}

/// An L-shaped block's inner top corner, where a concave upright meets two
/// convex edges: refused by name, the same whatever order the block stores
/// its faces in.
#[test]
fn a_setback_corner_with_a_concave_edge_is_refused_alike_on_every_order() {
    let ell = |m: &mut Model| {
        let pts = [
            Point::ORIGIN,
            Point::new(20.0, 0.0, 0.0),
            Point::new(20.0, 10.0, 0.0),
            Point::new(10.0, 10.0, 0.0),
            Point::new(10.0, 20.0, 0.0),
            Point::new(0.0, 20.0, 0.0),
        ];
        let wire = ogeom_algo::make_polygon(m, &pts, true, T).unwrap().shape;
        let plane: ogeom_geom::SurfaceGeometry = ogeom_geom::PlaneSurface::over(
            ogeom_math::Plane::through(Point::ORIGIN, Direction::Z),
            (-1e3, 1e3),
            (-1e3, 1e3),
        )
        .unwrap()
        .into();
        let face = ogeom_algo::make_face(m, plane, &[wire], T).unwrap().shape;
        let made = ogeom_algo::make_prism(m, &face, Vector::new(0.0, 0.0, 10.0), T)
            .unwrap()
            .shape;
        explore_unique(m, &made, ShapeType::Solid)
            .unwrap()
            .into_iter()
            .next()
            .unwrap_or(made)
    };
    let case = Case {
        name: "ell",
        solid: ell,
        corner: Point::new(10.0, 10.0, 10.0),
        radius: 1.0,
        named: &[],
        default: 3.0,
    };
    let Err(refused) = one_corner_every_way(&case, true) else {
        panic!("the corner with a concave edge built");
    };
    assert!(refused.contains("convex"), "{refused}");
}

/// Rounds of two radii meeting at a setback corner: refused by name, the
/// same whatever order the block stores its faces in and the request names
/// its edges in.
#[test]
fn setback_corners_on_rounds_of_two_radii_are_refused_alike_on_every_order() {
    let mut m = Model::new();
    let b = block_solid(&mut m);
    let mut messages = Vec::new();
    for (k, order) in face_orders(&m, &b, Point::new(0.0, 0.0, 10.0))
        .into_iter()
        .enumerate()
    {
        let s = refaced(&mut m, &b, &order);
        let v = placed_vertex(&m, &s, Point::new(0.0, 0.0, 10.0));
        let mut edges: Vec<Shape> = [[10.0, 0.0, 10.0], [0.0, 10.0, 10.0], [0.0, 0.0, 5.0]]
            .iter()
            .map(|p| edge_near(&m, &s, *p))
            .collect();
        edges.rotate_left(k % 3);
        let Err(refused) = BlendRequest::new()
            .round(edges[..2].iter().cloned(), 2.0)
            .round(edges[2..].iter().cloned(), 3.0)
            .setback(v, even(5.0, Continuity::G1))
            .build(&mut m, &s, T)
        else {
            panic!("faces {order:?}: rounds of two radii with a setback corner built");
        };
        messages.push(refused.to_string());
    }
    assert!(messages.iter().all(|e| *e == messages[0]), "{messages:?}");
    assert!(messages[0].contains("setback"), "{}", messages[0]);
}

/// Edges named to a request in any order: a request rounding the block's
/// three corner edges with a setback corner builds one patch, whichever
/// order it names them in.
#[test]
fn a_setback_request_builds_one_corner_whatever_order_it_names_its_edges() {
    let mut nets = Vec::new();
    for k in 0..3 {
        let (mut m, b, v, mut edges) = block();
        edges.rotate_left(k);
        if k == 2 {
            edges.reverse();
        }
        let built = BlendRequest::new()
            .round(edges, 2.0)
            .setback(v, even(5.0, Continuity::G1))
            .build(&mut m, &b, T)
            .unwrap()
            .shape;
        valid(&m, &built);
        nets.push(patch_nets(&m, &built));
    }
    for other in &nets[1..] {
        let off = apart(&nets[0], &ogeom_math::Transform::IDENTITY, other);
        assert!(off <= SAME, "the patch moved by {off:e}");
    }
}

/// The cube's corner (20, 0, 20) at radius 2 set back 5 and radius 1 set
/// back 9, on the cube moved ten thousand and a hundred thousand away: the
/// corner built where the cube was made, moved along, control for control
/// to the rounding of where it stands.
#[test]
fn a_setback_corner_far_from_the_origin_is_the_one_near_it_moved() {
    use ogeom_math::Transform;
    for (radius, setback) in [(2.0, 5.0), (1.0, 9.0)] {
        let case = Case {
            name: "cube",
            solid: cube,
            corner: Point::new(20.0, 0.0, 20.0),
            radius,
            named: &[],
            default: setback,
        };
        let mut m = Model::new();
        let s = cube(&mut m);
        let near = corner_on(&mut m, &s, &Transform::IDENTITY, &case).unwrap();
        let nets = patch_nets(&m, &near);
        for by in [
            Vector::new(1e4, -1e4, 5e3),
            Vector::new(1e5, -1e5, 5e4),
            Vector::new(1e5, 0.0, 0.0),
        ] {
            let g = Transform::translation(by);
            let placed = ogeom_algo::transformed(&mut m, &s, g).unwrap().shape;
            let far = corner_on(&mut m, &placed, &g, &case)
                .unwrap_or_else(|e| panic!("r {radius} s {setback} moved {by:?}: {e}"));
            valid(&m, &far);
            let off = apart(&nets, &g, &patch_nets(&m, &far));
            assert!(
                off <= SAME,
                "r {radius} s {setback} moved {by:?}: the patch moved by {off:e}"
            );
        }
    }
}

/// A prism on a parallelogram whose second side stands at 120 degrees,
/// raised aslant, radius 1: corners whose patch, as fitted, leans past the
/// slanted face by up to three times the bands' fit target. Each builds,
/// and no point of it stands past the prism's planes by more than that
/// target.
#[test]
fn setback_corners_leaning_past_a_face_build_within_it() {
    for (tilt, setback) in [(3.0, 6.0), (5.0, 4.0), (5.0, 6.0), (6.0, 5.0)] {
        let mut m = Model::new();
        let (solid, vertex, _, out) = prism(&mut m, 120.0, tilt);
        let rounded = round_vertex_setback(
            &mut m,
            &solid,
            &vertex,
            1.0,
            &even(setback, Continuity::G1),
            T,
        )
        .unwrap_or_else(|e| panic!("tilt {tilt} s {setback}: {e}"))
        .shape;
        valid(&m, &rounded);
        let past = farthest_out(&m, &rounded, &out);
        assert!(
            past <= 2e-4,
            "tilt {tilt} s {setback}: the corner stands {past} outside its prism"
        );
    }
}

/// The cube's corner set back a hundredth beyond its radius, so the face
/// trims are short beside the band ends: at radius 1 and 4 it builds, the
/// corner's own symmetries carry its patch onto itself, and no point of it
/// stands outside the cube past the bands' fit target.
#[test]
fn a_setback_corner_set_back_just_past_its_radius_builds_with_its_symmetry() {
    let edges = [
        Vector::new(-1.0, 0.0, 0.0),
        Vector::new(0.0, 1.0, 0.0),
        Vector::new(0.0, 0.0, -1.0),
    ];
    for radius in [1.0, 4.0] {
        let case = Case {
            name: "cube",
            solid: cube,
            corner: Point::new(20.0, 0.0, 20.0),
            radius,
            named: &[],
            default: 1.01 * radius,
        };
        let mut m = Model::new();
        let s = cube(&mut m);
        let rounded = corner_on(&mut m, &s, &ogeom_math::Transform::IDENTITY, &case)
            .unwrap_or_else(|e| panic!("r {radius}: {e}"));
        valid(&m, &rounded);
        let nets = patch_nets(&m, &rounded);
        for g in cube_corner_symmetries(case.corner, edges) {
            let off = apart(&nets, &g, &nets);
            assert!(
                off <= SAME,
                "r {radius}: a symmetry moves the patch by {off:e}"
            );
        }
        let past = farthest_out(&m, &rounded, |p: Point| {
            [-p.x, p.x - 20.0, -p.y, p.y - 20.0, -p.z, p.z - 20.0]
                .into_iter()
                .fold(f64::NEG_INFINITY, f64::max)
        });
        assert!(
            past <= 2e-4,
            "r {radius}: the corner stands {past} outside the cube"
        );
    }
}

/// A pyramid cut from a 20 cube by `n` planes leaning in to the apex at
/// (0, 0, 10), each falling one for every `up` units across: its side
/// faces' outward normals, in turn round the apex.
fn steep_pyramid(m: &mut Model, n: usize, up: f64) -> (Shape, Vec<Vector>) {
    let mut solid = ogeom_algo::make_box(m, at(-10.0, -10.0, -10.0), (20.0, 20.0, 20.0), T)
        .unwrap()
        .shape;
    let mut normals = Vec::with_capacity(n);
    for k in 0..n {
        #[allow(clippy::cast_precision_loss, reason = "a few sides")]
        let t = std::f64::consts::TAU * k as f64 / n as f64;
        let normal = Vector::new(t.cos(), t.sin(), up);
        let across = Vector::new(-t.sin(), t.cos(), 0.0);
        let side = normal.cross(across) / normal.cross(across).magnitude();
        let corner = Point::new(0.0, 0.0, 10.0) - across * 40.0 - side * 40.0;
        let frame = Frame::new(
            corner,
            Direction::new(normal, T).unwrap(),
            Direction::new(across, T).unwrap(),
            T,
        )
        .unwrap();
        let away = ogeom_algo::make_box(m, frame, (80.0, 80.0, 40.0), T)
            .unwrap()
            .shape;
        solid = ogeom_bool::cut(m, &solid, &away, T).unwrap().shape;
        normals.push(normal / normal.magnitude());
    }
    (solid, normals)
}

/// A convex corner to round with a setback: its solid, its vertex's point,
/// and its faces' outward normals in turn round it, each meeting the next
/// along one of its edges.
struct Convex {
    name: String,
    solid: Shape,
    corner: Point,
    normals: Vec<Vector>,
    /// The setbacks over the radius the corner builds at, a thousandth past
    /// it up.
    from: f64,
}

/// The cube's corner (20, 0, 20), the upright prism's 120 degree corner on
/// its top, and the apexes of pyramids of four, five and six sides falling
/// one for every one or two units across: corners of three to six edges. The
/// prism's corner set back within a hundredth of its radius is refused by
/// name: its face trims beside the upright's band end shrink to nothing
/// and the patch misses the fit target there.
fn convex_corners(m: &mut Model) -> Vec<Convex> {
    let mut out = vec![Convex {
        name: "cube".into(),
        solid: cube(m),
        corner: Point::new(20.0, 0.0, 20.0),
        normals: vec![Vector::X, -Vector::Y, Vector::Z],
        from: 1.001,
    }];
    let (solid, _, _, _) = prism(m, 120.0, 0.0);
    let a = 120.0_f64.to_radians();
    out.push(Convex {
        name: "prism at 120 degrees".into(),
        solid,
        corner: Point::new(0.0, 0.0, 10.0),
        normals: vec![Vector::Z, -Vector::Y, Vector::new(-a.sin(), a.cos(), 0.0)],
        from: 1.05,
    });
    for (n, up) in [(4, 1.0), (5, 1.0), (6, 2.0)] {
        let (solid, normals) = steep_pyramid(m, n, up);
        out.push(Convex {
            name: format!("pyramid of {n} falling 1 in {up}"),
            solid,
            corner: Point::new(0.0, 0.0, 10.0),
            normals,
            from: 1.001,
        });
    }
    out
}

/// The smallest circular cone holding the unit vectors `normals`: its axis
/// and half-angle, the narrowest of the cones through two of them about
/// their bisector and through three about the axis equidistant from them
/// that holds them all.
fn narrowest_cone(normals: &[Vector]) -> (Vector, f64) {
    let mut axes = Vec::new();
    for (i, a) in normals.iter().enumerate() {
        for (j, b) in normals.iter().enumerate().skip(i + 1) {
            axes.push(*a + *b);
            for c in &normals[j + 1..] {
                let w = (*b - *a).cross(*c - *a);
                axes.push(if w.dot(*a) < 0.0 { -w } else { w });
            }
        }
    }
    axes.into_iter()
        .map(|w| {
            let w = w / w.magnitude();
            let half = normals
                .iter()
                .map(|n| n.dot(w).clamp(-1.0, 1.0).acos())
                .fold(0.0, f64::max);
            (w, half)
        })
        .min_by(|x, y| x.1.total_cmp(&y.1))
        .unwrap()
}

/// The rounded solid's patch: each B-spline face's surface as stored, its
/// controls moved by `-to` (exact where they stand near `to`).
fn patch_from(m: &Model, s: &Shape, to: Point) -> Vec<ogeom_geom::BSplineSurface> {
    let mut out = Vec::new();
    for f in explore_unique(m, s, ShapeType::Face).unwrap() {
        let data = m.node(&f).unwrap().data().as_face().unwrap();
        let Some(ogeom_geom::SurfaceGeometry::BSpline(surface)) =
            m.geometry().surface(data.surface)
        else {
            continue;
        };
        let placed = f.transform(m.datums()).unwrap();
        let grid = surface.grid();
        let moved = grid
            .points()
            .iter()
            .map(|c| {
                let p = placed.apply(c.point()) - to.to_vector();
                ogeom_math::Weighted::new(p, c.weight, T).unwrap()
            })
            .collect();
        out.push(
            ogeom_geom::BSplineSurface::rational(
                surface.u_knots().clone(),
                surface.v_knots().clone(),
                ogeom_math::ControlGrid::new(moved, grid.u_count(), grid.v_count()).unwrap(),
            )
            .unwrap(),
        );
    }
    out
}

/// The unit normal of `s` at `(u, v)` of its domain's unit square.
fn unit_normal(s: &ogeom_geom::BSplineSurface, u: f64, v: f64) -> Vector {
    use ogeom_geom::Surface as _;
    let ((u0, u1), (v0, v1)) = s.domain();
    let (du, dv) = s.d1_at(u0 + (u1 - u0) * u, v0 + (v1 - v0) * v, T).unwrap();
    let n = du.cross(dv);
    n / n.magnitude()
}

/// The widest angle by which the patch's normal, at 65 by 65 points of each
/// face short of its pole, leaves the cone about `axis` of half-angle
/// `half`, read either way along the normal (each face its own sense).
fn past_cone(patch: &[ogeom_geom::BSplineSurface], axis: Vector, half: f64) -> f64 {
    let mut worst = f64::NEG_INFINITY;
    for s in patch {
        let sense = unit_normal(s, 0.5, 0.5).dot(axis).signum();
        for i in 0..=64 {
            for j in 0..64 {
                let n = unit_normal(s, f64::from(i) / 64.0, f64::from(j) / 64.0) * sense;
                worst = worst.max(n.dot(axis).clamp(-1.0, 1.0).acos() - half);
            }
        }
    }
    worst
}

/// The length of the shortest straight edge of `solid` meeting its vertex
/// at `p`.
fn shortest_edge(m: &Model, solid: &Shape, p: Point) -> f64 {
    let at = |v: &Shape| {
        let q = m.node(v).unwrap().data().as_vertex().unwrap().point;
        v.transform(m.datums()).unwrap().apply(q)
    };
    explore_unique(m, solid, ShapeType::Edge)
        .unwrap()
        .iter()
        .filter_map(|e| {
            let ends: Vec<Point> = explore_unique(m, e, ShapeType::Vertex)
                .unwrap()
                .iter()
                .map(at)
                .collect();
            let near = ends.iter().position(|q| q.distance(p) < 1e-7)?;
            Some(ends[near].distance(ends[1 - near]))
        })
        .fold(f64::INFINITY, f64::min)
}

/// At convex corners of three to six edges, set back a thousandth, a
/// hundredth, a twentieth and a tenth past the radius and twice it, at
/// radii 0.5, 1 and 4, each setback within half the corner's shortest edge
/// (past that the corner's cell takes in the solid's other features): every
/// corner builds (the prism's from a twentieth), and its patch's normal
/// stays within the narrowest cone holding its faces' normals to the bands'
/// fit target, so the patch nowhere turns past a face. A setback just past
/// the radius leaves the face trims short beside the band ends.
#[test]
fn setback_corners_just_past_their_radius_stay_within_their_faces_normals() {
    let mut m = Model::new();
    for corner in convex_corners(&mut m) {
        let (axis, half) = narrowest_cone(&corner.normals);
        let room = 0.5 * shortest_edge(&m, &corner.solid, corner.corner);
        for radius in [0.5, 1.0, 4.0] {
            for k in [1.001, 1.01, 1.05, 1.1, 2.0] {
                if k < corner.from || k * radius > room {
                    continue;
                }
                let v = placed_vertex(&m, &corner.solid, corner.corner);
                let what = format!("{} r {radius} s/r {k}", corner.name);
                let rounded = round_vertex_setback(
                    &mut m,
                    &corner.solid,
                    &v,
                    radius,
                    &even(k * radius, Continuity::G1),
                    T,
                )
                .unwrap_or_else(|e| panic!("{what}: {e}"))
                .shape;
                let past = past_cone(&patch_from(&m, &rounded, corner.corner), axis, half);
                assert!(
                    past <= 2e-4,
                    "{what}: the normal leaves the cone by {past:e}"
                );
            }
        }
    }
}

/// The patch's worst tangency, on its surfaces as stored moved exactly to
/// its vertex at the origin: between two faces along the line they share,
/// and between each face and the cube's plane or band's cylinder its side
/// lies on (each band's axis `r` inside both planes of its edge, `normals`
/// in turn round the vertex).
fn worst_tangency(patch: &[ogeom_geom::BSplineSurface], normals: &[Vector], r: f64) -> f64 {
    use ogeom_geom::Surface as _;
    let at = |s: &ogeom_geom::BSplineSurface, u: f64, v: f64| {
        let ((u0, u1), (v0, v1)) = s.domain();
        s.point_at(u0 + (u1 - u0) * u, v0 + (v1 - v0) * v, T)
            .unwrap()
    };
    let turn = |a: Vector, b: Vector| a.cross(b).magnitude().min(1.0).asin();
    let mut worst = 0.0f64;
    let stations: Vec<f64> = (0..157).map(|k| (f64::from(k) + 0.37) / 157.0).collect();
    for a in patch {
        for b in patch {
            if at(a, 1.0, 0.5).distance(at(b, 0.0, 0.5)) > 1e-6 {
                continue;
            }
            for v in &stations {
                worst = worst.max(turn(unit_normal(a, 1.0, *v), unit_normal(b, 0.0, *v)));
            }
        }
    }
    let n = normals.len();
    for s in patch {
        for u in &stations {
            let q = at(s, *u, 0.0).to_vector();
            // The plane or cylinder the point lies nearest, by its residual.
            let mut best = (f64::INFINITY, Vector::Z);
            let mut nearer = |residual: f64, normal: Vector| {
                if residual < best.0 {
                    best = (residual, normal);
                }
            };
            for (k, a) in normals.iter().enumerate() {
                nearer(a.dot(q).abs(), *a);
                let b = normals[(k + 1) % n];
                let axis = a.cross(b);
                let axis = axis / axis.magnitude();
                let centre = (*a + b) * (-r / (1.0 + a.dot(b)));
                let d = q - centre;
                let radial = d - axis * axis.dot(d);
                nearer((radial.magnitude() - r).abs(), radial / radial.magnitude());
            }
            worst = worst.max(turn(unit_normal(s, *u, 0.0), best.1));
        }
    }
    worst
}

/// Setback corners built near the origin and far from it: the cube's
/// corner set back a thousandth past radius 1 at the origin and moved ten
/// thousand away, the 120 degree prism's corner at radius 1 set back 4
/// moved a million away, and the apex of a pyramid of six sides falling one
/// for every two units across, set back 1.02 at radius 1, turned about an
/// axis a hundred thousand away. Each builds, and on its surfaces as
/// stored, moved exactly back to its vertex, its faces meet one another
/// and the bands and faces round it within the bands' fit target.
#[test]
fn setback_corners_near_and_far_stay_tangent_as_stored() {
    use ogeom_math::{Axis, Transform};
    let mut m = Model::new();
    let corners = convex_corners(&mut m);
    let far_axis = Axis::new(
        Point::new(1e5, 2e5, -5e4),
        Direction::new(Vector::new(-3.0, 1.0, 0.5), T).unwrap(),
    );
    // Which corner, the radius and setback, and where it stands.
    for (which, r, s, g) in [
        (0, 1.0, 1.001, Transform::IDENTITY),
        (
            0,
            1.0,
            1.001,
            Transform::translation(Vector::new(1e4, -2e4, 3e4)),
        ),
        (1, 1.0, 4.0, Transform::IDENTITY),
        (
            1,
            1.0,
            4.0,
            Transform::translation(Vector::new(1e6, 1e6, -1e6)),
        ),
        (4, 1.0, 1.02, Transform::IDENTITY),
        (4, 1.0, 1.02, Transform::rotation(far_axis, 2.1)),
    ] {
        let corner = &corners[which];
        let placed = ogeom_algo::transformed(&mut m, &corner.solid, g)
            .unwrap()
            .shape;
        let at = g.apply(corner.corner);
        let v = placed_vertex(&m, &placed, at);
        let what = format!("{} r {r} s {s} at {at:?}", corner.name);
        let rounded = round_vertex_setback(&mut m, &placed, &v, r, &even(s, Continuity::G1), T)
            .unwrap_or_else(|e| panic!("{what}: {e}"))
            .shape;
        let normals: Vec<Vector> = corner.normals.iter().map(|n| g.apply_vector(*n)).collect();
        let worst = worst_tangency(&patch_from(&m, &rounded, at), &normals, r);
        assert!(worst <= 2e-4, "{what}: the patch turns {worst:e} at a seam");
    }
}

/// The edges of `s` on the face of the 20 cube across from its corner
/// (20, 20, 20), `z = 0`, that end at the foot of the corner's upright
/// band: the arc where that band meets the face and the line either side
/// of it.
fn upright_band_foot(m: &Model, s: &Shape) -> Vec<Shape> {
    explore_unique(m, s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            let ends: Vec<Point> = explore_unique(m, e, ShapeType::Vertex)
                .unwrap()
                .iter()
                .map(|v| m.node(v).unwrap().data().as_vertex().unwrap().point)
                .collect();
            ends.iter().all(|q| q.z.abs() < 1e-9) && ends.iter().any(|q| q.x > 18.0 && q.y > 18.0)
        })
        .collect()
}

/// A later round on a cube with a setback corner, of the arc where the
/// corner's upright band meets the face across from it and the two lines
/// either side, builds and checks. The round rebuilds every face of the
/// solid, the patch's sectors too, and finds each edge on its face by
/// projection; beside a sector's pole its two parameter directions stand a
/// sixth of a turn apart, and a projection that read the gap along each
/// alone stopped past the edge's tolerance, so the round was refused.
#[test]
fn a_later_round_at_the_foot_of_a_setback_corner_s_band_builds() {
    let mut m = Model::new();
    let c = cube(&mut m);
    let v = vertex_at(&m, &c, [20.0, 20.0, 20.0]);
    let rounded = round_vertex_setback(&mut m, &c, &v, 1.0, &even(1.01, Continuity::G1), T)
        .unwrap()
        .shape;
    let foot = upright_band_foot(&m, &rounded);
    assert_eq!(foot.len(), 3);
    let built = BlendRequest::new()
        .round(foot, 0.5)
        .build(&mut m, &rounded, T)
        .unwrap()
        .shape;
    valid(&m, &built);
}
