//! The culprits of a checked request's refusal: the edges its error
//! describes, beside the removal set in `edges`, read off the geometry.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_core::Tolerances;
use ogeom_fillet::{BlendRequest, ChamferCorner, Overflow};
use ogeom_geom::Curve3d as _;
use ogeom_math::{Direction, Frame, Point};
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

fn at(x: f64, y: f64, z: f64) -> Frame {
    Frame::new(Point::new(x, y, z), Direction::Z, Direction::X, T).unwrap()
}

fn bx(m: &mut Model, o: [f64; 3], s: [f64; 3]) -> Shape {
    ogeom_algo::make_box(m, at(o[0], o[1], o[2]), (s[0], s[1], s[2]), T)
        .unwrap()
        .shape
}

/// Eleven points along the edge, ends included.
fn samples(m: &Model, e: &Shape) -> Vec<Point> {
    let (c, (a, b)) = ogeom_algo::placed_edge_curve(m, e, T).unwrap().unwrap();
    (0..=10)
        .map(|i| c.point_at(a + (b - a) * f64::from(i) / 10.0, T).unwrap())
        .collect()
}

/// An upper bound on the distance between two edges: the least distance
/// between their samples.
fn apart(m: &Model, e: &Shape, f: &Shape) -> f64 {
    let (p, q) = (samples(m, e), samples(m, f));
    p.iter()
        .flat_map(|a| q.iter().map(move |b| a.distance(*b)))
        .fold(f64::INFINITY, f64::min)
}

/// Whether every sample of the edge stands at height `z`.
fn at_height(m: &Model, e: &Shape, z: f64) -> bool {
    samples(m, e).iter().all(|p| (p.z - z).abs() < 1e-9)
}

/// The faces of `solid` that hold every edge of `edges`.
fn common_faces(m: &Model, solid: &Shape, edges: &[&Shape]) -> Vec<Shape> {
    let mut faces = ogeom_topo::ancestors_of(m, solid, edges[0], ShapeType::Face).unwrap();
    for e in &edges[1..] {
        let theirs = ogeom_topo::ancestors_of(m, solid, e, ShapeType::Face).unwrap();
        faces.retain(|f| theirs.iter().any(|g| g.is_same(f)));
    }
    faces
}

/// The plate 20 by 20 by 2, every edge rounded 1.5: the top and bottom
/// bands of a side reach 1.5 down and up a side 2 tall, so they overlap.
/// The culprits are one bottom edge and one top edge holding that side,
/// closer than the two radii; no upright is one. The removal set still
/// lets the rest build, and the plate rounded 1.0 builds.
#[test]
fn a_thin_plate_s_overlap_names_the_two_edges_whose_bands_overlap() {
    let r = 1.5;
    let mut m = Model::new();
    let plate = bx(&mut m, [0.0; 3], [20.0, 20.0, 2.0]);
    let all = explore_unique(&m, &plate, ShapeType::Edge).unwrap();
    let refusal = BlendRequest::new()
        .round(all.iter().cloned(), r)
        .build_checked(&mut m.clone(), &plate, T)
        .unwrap_err();
    let [i, j] = refusal.culprits[..] else {
        panic!("two culprits: {refusal}, {:?}", refusal.culprits);
    };
    assert!(i < j, "request order");
    let (e, f) = (&all[i], &all[j]);
    let bottom_and_top = (at_height(&m, e, 0.0) && at_height(&m, f, 2.0))
        || (at_height(&m, e, 2.0) && at_height(&m, f, 0.0));
    assert!(bottom_and_top, "one bottom edge and one top edge");
    let side = common_faces(&m, &plate, &[e, f]);
    assert_eq!(side.len(), 1, "one side face holds both");
    let d = apart(&m, e, f);
    assert!(d < 2.0 * r, "{d} apart against bands of {r}");
    // The removal set: the request without it builds.
    let kept: Vec<Shape> = (0..all.len())
        .filter(|k| !refusal.edges.contains(k))
        .map(|k| all[k].clone())
        .collect();
    BlendRequest::new()
        .round(kept, r)
        .build(&mut m.clone(), &plate, T)
        .unwrap();
    BlendRequest::new()
        .round(all.iter().cloned(), 1.0)
        .build_checked(&mut m, &plate, T)
        .unwrap();
}

/// A top edge of a plate 2 thick rounded 2.5, after an upright clear of
/// it: the ball sets back 2.5 down a side 2 tall. The culprit is the top
/// edge alone, a face of it narrower than the radius.
#[test]
fn a_ball_off_its_face_names_its_edge_alone() {
    let r = 2.5;
    let mut m = Model::new();
    let plate = bx(&mut m, [0.0; 3], [20.0, 20.0, 2.0]);
    let all = explore_unique(&m, &plate, ShapeType::Edge).unwrap();
    let top = all.iter().position(|e| at_height(&m, e, 2.0)).unwrap();
    let upright = all
        .iter()
        .position(|e| {
            !at_height(&m, e, 0.0) && !at_height(&m, e, 2.0) && apart(&m, e, &all[top]) > 2.0 * r
        })
        .unwrap();
    let refusal = BlendRequest::new()
        .round([all[upright].clone(), all[top].clone()], r)
        .build_checked(&mut m.clone(), &plate, T)
        .unwrap_err();
    assert_eq!(refusal.culprits, vec![1], "{refusal}");
    let narrow = ogeom_topo::ancestors_of(&m, &plate, &all[top], ShapeType::Face)
        .unwrap()
        .iter()
        .any(|face| {
            explore_unique(&m, face, ShapeType::Edge)
                .unwrap()
                .iter()
                .any(|e| at_height(&m, e, 0.0) && apart(&m, e, &all[top]) < r)
        });
    assert!(narrow, "a face of the culprit is narrower than {r}");
}

/// A block 30 by 20 by 15 under `z = 0`, a pocket of radius 5 sunk into
/// its top about `(15, 7)`, 2 from the front top edge.
fn pocketed(m: &mut Model) -> (Shape, Vec<Shape>) {
    let block = bx(m, [0.0, 0.0, -15.0], [30.0, 20.0, 15.0]);
    let pocket = ogeom_algo::make_cylinder(m, at(15.0, 7.0, -8.0), 5.0, 9.0, T)
        .unwrap()
        .shape;
    let s = ogeom_bool::cut(m, &block, &pocket, T).unwrap().shape;
    let all = explore_unique(m, &s, ShapeType::Edge).unwrap();
    (s, all)
}

/// The index of the one edge of `all` every sample of which `on` holds.
fn edge_on(m: &Model, all: &[Shape], on: impl Fn(Point) -> bool) -> usize {
    let found: Vec<usize> = (0..all.len())
        .filter(|&i| samples(m, &all[i]).into_iter().all(&on))
        .collect();
    assert_eq!(found.len(), 1, "one edge");
    found[0]
}

/// Rolling corners on the pocketed block with a ball-shaped void sunk in
/// it: the build refuses the corner where two bottom edges meet, the void
/// keeping the pocket from being set aside, and an edge far from it is no
/// culprit. The culprits are the two edges meeting there. Without the void
/// the pocket stands apart from the corner, and the checked reading builds
/// as the plain one does.
#[test]
fn a_rolling_corner_refused_by_the_build_names_the_edges_meeting_there() {
    let r = 2.0;
    let mut m = Model::new();
    let (pocketed, _) = pocketed(&mut m);
    let ball = ogeom_algo::make_sphere(&mut m, at(6.0, 10.0, -8.0), 2.0, T)
        .unwrap()
        .shape;
    let voided = ogeom_bool::cut(&mut m, &pocketed, &ball, T).unwrap().shape;
    for s in [&voided, &pocketed] {
        // The ball's poles are edges of no curve.
        let all: Vec<Shape> = explore_unique(&m, s, ShapeType::Edge)
            .unwrap()
            .into_iter()
            .filter(|e| ogeom_algo::placed_edge_curve(&m, e, T).unwrap().is_some())
            .collect();
        let far = edge_on(&m, &all, |p| p.x.abs() < 1e-9 && p.y.abs() < 1e-9);
        let x = edge_on(&m, &all, |p| {
            (p.y - 20.0).abs() < 1e-9 && (p.z + 15.0).abs() < 1e-9
        });
        let y = edge_on(&m, &all, |p| {
            (p.x - 30.0).abs() < 1e-9 && (p.z + 15.0).abs() < 1e-9
        });
        let asked = [all[far].clone(), all[x].clone(), all[y].clone()];
        let request = BlendRequest::new()
            .round(asked.iter().cloned(), r)
            .round_corner(ogeom_fillet::FilletCorner::Rolling);
        let checked = request.build_checked(&mut m.clone(), s, T);
        if s.is_same(&voided) {
            let refusal = checked.unwrap_err();
            assert_eq!(refusal.culprits, vec![1, 2], "{refusal}");
            assert!(apart(&m, &asked[1], &asked[2]) < 1e-9, "they meet");
            assert!(apart(&m, &asked[0], &asked[1]).min(apart(&m, &asked[0], &asked[2])) > 2.0 * r);
        } else {
            let mut plain = m.clone();
            let built = request.build(&mut plain, s, T).unwrap();
            let mut checking = m.clone();
            let checked = request.build_checked(&mut checking, s, T).unwrap();
            let volume = |m: &Model, s: &Shape| {
                ogeom_algo::volume_properties(m, s, ogeom_mesh::Deflection::default(), T)
                    .unwrap()
                    .mass
            };
            assert!(
                ogeom_algo::check(&checking, &checked.shape, T)
                    .unwrap()
                    .is_valid()
            );
            assert!(
                (volume(&plain, &built.shape) - volume(&checking, &checked.shape)).abs() <= 1e-9
            );
        }
    }
}

/// The pocketed block's front top edge rounded 4 with every overflow
/// behaviour off, after a bottom edge: its band reaches the pocket's rim,
/// 2 away, which no option off builds over. The culprit is the front edge
/// alone; the bottom edge, further than the radius from the rim, is not.
#[test]
fn a_round_refused_by_its_options_names_the_edge_reaching_the_pocket() {
    let r = 4.0;
    let mut m = Model::new();
    let (s, all) = pocketed(&mut m);
    let front = edge_on(&m, &all, |p| p.y.abs() < 1e-9 && p.z.abs() < 1e-9);
    let back = edge_on(&m, &all, |p| {
        (p.y - 20.0).abs() < 1e-9 && (p.z + 15.0).abs() < 1e-9
    });
    let rim: Vec<Shape> = all
        .iter()
        .filter(|e| {
            samples(&m, e)
                .iter()
                .all(|p| p.z.abs() < 1e-9 && ((p.x - 15.0).hypot(p.y - 7.0) - 5.0).abs() < 1e-9)
        })
        .cloned()
        .collect();
    assert!(!rim.is_empty());
    let near = |e: &Shape| {
        rim.iter()
            .map(|c| apart(&m, e, c))
            .fold(f64::INFINITY, f64::min)
    };
    let refusal = BlendRequest::new()
        .round([all[back].clone(), all[front].clone()], r)
        .overflow(Overflow::none())
        .build_checked(&mut m.clone(), &s, T)
        .unwrap_err();
    assert_eq!(refusal.culprits, vec![1], "{refusal}");
    assert!(near(&all[front]) < r && near(&all[back]) > r);
}

/// A plate's bevels with an edge of another solid among them, under
/// either corner: the culprit is that edge, which stands outside the
/// plate.
#[test]
fn a_bevel_of_an_edge_not_of_the_solid_names_that_edge() {
    let mut m = Model::new();
    let plate = bx(&mut m, [0.0; 3], [20.0, 20.0, 2.0]);
    let all = explore_unique(&m, &plate, ShapeType::Edge).unwrap();
    let other = bx(&mut m, [40.0, 0.0, 0.0], [1.0, 1.0, 1.0]);
    let stray = explore_unique(&m, &other, ShapeType::Edge).unwrap()[0].clone();
    let asked = [all[0].clone(), stray, all[1].clone()];
    for corner in [ChamferCorner::Facet, ChamferCorner::Point] {
        let refusal = BlendRequest::new()
            .chamfer(asked.iter().cloned(), 0.5)
            .chamfer_corner(corner)
            .build_checked(&mut m.clone(), &plate, T)
            .unwrap_err();
        assert_eq!(refusal.culprits, vec![1], "{corner:?}: {refusal}");
        let outside = samples(&m, &asked[1]).iter().all(|p| p.x > 20.0);
        assert!(outside, "the culprit stands outside the plate");
    }
}

/// A refusal that is no edge's names no culprit: a checked reading the
/// request does not build, refused by name before any build.
#[test]
fn a_refusal_of_no_edge_names_no_culprit() {
    let mut m = Model::new();
    let plate = bx(&mut m, [0.0; 3], [20.0, 20.0, 2.0]);
    let all = explore_unique(&m, &plate, ShapeType::Edge).unwrap();
    let refusal = BlendRequest::new()
        .round(all[..1].iter().cloned(), 0.5)
        .chamfer(all[1..2].iter().cloned(), 0.5)
        .build_checked(&mut m, &plate, T)
        .unwrap_err();
    assert!(
        refusal.edges.is_empty() && refusal.culprits.is_empty(),
        "{refusal}"
    );
}

/// The pocketed block's back and right bottom edges, meeting at its far
/// bottom corner, then its front top edge, 2 from the pocket's rim, all
/// at radius 3 with rolling corners: the front top edge's band reaches the
/// pocket. The two bottom edges build together, the pocket set aside as
/// the whole request would set it aside, so the checked reading names the
/// front top edge alone, and the request without it builds.
#[test]
fn a_corner_beside_a_pocket_is_no_culprit_of_an_edge_reaching_it() {
    let r = 3.0;
    let mut m = Model::new();
    let (s, all) = pocketed(&mut m);
    let back = edge_on(&m, &all, |p| {
        (p.y - 20.0).abs() < 1e-9 && (p.z + 15.0).abs() < 1e-9
    });
    let right = edge_on(&m, &all, |p| {
        (p.x - 30.0).abs() < 1e-9 && (p.z + 15.0).abs() < 1e-9
    });
    let front = edge_on(&m, &all, |p| p.y.abs() < 1e-9 && p.z.abs() < 1e-9);
    let asked = [all[back].clone(), all[right].clone(), all[front].clone()];
    let rolling = |edges: &[Shape]| {
        BlendRequest::new()
            .round(edges.iter().cloned(), r)
            .round_corner(ogeom_fillet::FilletCorner::Rolling)
    };
    let refusal = rolling(&asked)
        .build_checked(&mut m.clone(), &s, T)
        .unwrap_err();
    assert_eq!(refusal.culprits, vec![2], "{refusal}");
    assert_eq!(refusal.edges, vec![2], "{refusal}");
    rolling(&asked[..2]).build(&mut m.clone(), &s, T).unwrap();
}
