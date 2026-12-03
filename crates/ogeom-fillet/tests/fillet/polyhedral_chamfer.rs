//! Chamfers of solids bounded by planes, built by setbacks in one pass:
//! every face shrunk to its setback corners, every bevelled edge a quad,
//! every vertex of three bevels a facet. Checked against closed forms that
//! do not share the construction, and against every order of the request.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_core::Tolerances;
use ogeom_fillet::{Chamfer, ChamferCorner};
use ogeom_math::Point;
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// A prism: the polygon `profile` in (y, z), wound counter-clockwise seen
/// from +x, swept from x = 0 to x = `length`.
fn prism(m: &mut Model, profile: &[(f64, f64)], length: f64) -> Shape {
    let n = profile.len();
    let mut points: Vec<Point> = profile
        .iter()
        .map(|&(y, z)| Point::new(0.0, y, z))
        .collect();
    points.extend(profile.iter().map(|&(y, z)| Point::new(length, y, z)));
    let mut rings: Vec<Vec<usize>> = vec![(0..n).rev().collect(), (n..2 * n).collect()];
    for i in 0..n {
        let j = (i + 1) % n;
        rings.push(vec![i, j, n + j, n + i]);
    }
    ogeom_algo::make_faceted_solid(m, &points, &rings, &[], T)
        .unwrap()
        .0
        .shape
}

/// A part of the corpus: its name, its profile and its length.
type Part = (&'static str, Vec<(f64, f64)>, f64);

/// The corpus: each part's name, its profile (rectilinear) and its length.
fn corpus() -> Vec<Part> {
    vec![
        (
            "box",
            vec![(0.0, 0.0), (40.0, 0.0), (40.0, 20.0), (0.0, 20.0)],
            30.0,
        ),
        (
            "L",
            vec![
                (0.0, 0.0),
                (40.0, 0.0),
                (40.0, 8.0),
                (8.0, 8.0),
                (8.0, 30.0),
                (0.0, 30.0),
            ],
            50.0,
        ),
        (
            "T",
            vec![
                (12.0, 0.0),
                (18.0, 0.0),
                (18.0, 24.0),
                (30.0, 24.0),
                (30.0, 30.0),
                (0.0, 30.0),
                (0.0, 24.0),
                (12.0, 24.0),
            ],
            40.0,
        ),
        (
            "U",
            vec![
                (0.0, 0.0),
                (40.0, 0.0),
                (40.0, 25.0),
                (34.0, 25.0),
                (34.0, 6.0),
                (6.0, 6.0),
                (6.0, 25.0),
                (0.0, 25.0),
            ],
            45.0,
        ),
        (
            "stepped block",
            vec![
                (0.0, 0.0),
                (50.0, 0.0),
                (50.0, 30.0),
                (35.0, 30.0),
                (35.0, 20.0),
                (20.0, 20.0),
                (20.0, 10.0),
                (0.0, 10.0),
            ],
            35.0,
        ),
        (
            "stepped bracket",
            vec![
                (0.0, 0.0),
                (60.0, 0.0),
                (60.0, 30.0),
                (45.0, 30.0),
                (45.0, 16.0),
                (30.0, 16.0),
                (30.0, 6.0),
                (0.0, 6.0),
            ],
            80.0,
        ),
    ]
}

/// The polygon's area, perimeter, and its convex and concave corners, for
/// a counter-clockwise ring.
fn profile_measures(profile: &[(f64, f64)]) -> (f64, f64, f64, f64) {
    let n = profile.len();
    let (mut area, mut perimeter, mut convex, mut concave) = (0.0, 0.0, 0.0, 0.0);
    for i in 0..n {
        let (a, b, c) = (profile[(i + n - 1) % n], profile[i], profile[(i + 1) % n]);
        area += b.0 * c.1 - c.0 * b.1;
        perimeter += (c.0 - b.0).hypot(c.1 - b.1);
        let turn = (b.0 - a.0) * (c.1 - b.1) - (b.1 - a.1) * (c.0 - b.0);
        if turn > 0.0 {
            convex += 1.0;
        } else {
            concave += 1.0;
        }
    }
    (area / 2.0, perimeter, convex, concave)
}

/// The volume of a rectilinear prism with every edge chamfered `d` and a
/// facet at every vertex, by sections across x. Farther than `d` from both
/// ends each section is the profile with every corner bevelled `d`: less
/// `d²/2` at a convex corner, more at a concave one. Within `d` of an end,
/// at `x` from it, the end's bevels have set the section back `d - x` all
/// round (area `A - P s + (convex - concave) s²` for a rectilinear profile
/// set back `s`), and the side edges' bevels with the corner facets bevel
/// its corners `x`.
fn chamfered_prism_volume(profile: &[(f64, f64)], length: f64, d: f64) -> f64 {
    let (a, p, convex, concave) = profile_measures(profile);
    let (cx, cc) = (convex, concave);
    let middle = a - cx * d * d / 2.0 + cc * d * d / 2.0;
    // The integral over 0..d of A - P (d - x) + (cx - cc)(d - x)² - (cx - cc) x²/2.
    let end = a * d - p * d * d / 2.0 + (cx - cc) * d * d * d / 3.0 - (cx - cc) * d * d * d / 6.0;
    middle * (length - 2.0 * d) + 2.0 * end
}

/// Whether two faces of `s` meet along an edge folded flat: one plane,
/// facing opposite ways, the one lying over the other. A volume, and a
/// check of each face alone, would not see it.
fn folded(m: &Model, s: &Shape) -> bool {
    for e in explore_unique(m, s, ShapeType::Edge).unwrap() {
        let faces = ogeom_topo::ancestors_of(m, s, &e, ShapeType::Face).unwrap();
        if let [a, b] = faces.as_slice() {
            let (_, na) = ogeom_algo::face_normal(m, a, T).unwrap();
            let (_, nb) = ogeom_algo::face_normal(m, b, T).unwrap();
            if na.dot(nb) < -1.0 + 1e-9 {
                return true;
            }
        }
    }
    false
}

fn volume(m: &Model, s: &Shape) -> f64 {
    ogeom_algo::volume_properties(m, s, ogeom_mesh::Deflection::default(), T)
        .unwrap()
        .mass
}

/// Every vertex's point, sorted, as bits; with the volume's bits.
fn key(m: &Model, s: &Shape) -> (u64, Vec<[u64; 3]>) {
    let mut out: Vec<[u64; 3]> = explore_unique(m, s, ShapeType::Vertex)
        .unwrap()
        .iter()
        .map(|v| {
            let p = m.node(v).unwrap().data().as_vertex().unwrap().point;
            [p.x.to_bits(), p.y.to_bits(), p.z.to_bits()]
        })
        .collect();
    out.sort_unstable();
    (volume(m, s).to_bits(), out)
}

fn all_edges(m: &Model, s: &Shape, d: f64) -> Vec<(Shape, Chamfer)> {
    explore_unique(m, s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .map(|e| (e, Chamfer::Symmetric(d)))
        .collect()
}

/// A permutation of `0..n` from a seed, without a random number crate.
fn shuffled(n: usize, seed: u64) -> Vec<usize> {
    let mut order: Vec<usize> = (0..n).collect();
    let mut state = seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1;
    for i in (1..n).rev() {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        let j = usize::try_from(state % (i as u64 + 1)).unwrap();
        order.swap(i, j);
    }
    order
}

/// Every edge of every part of the corpus, at three distances: valid, a
/// face for every face, edge and vertex of the part, the volume of the
/// sections' closed form, and the same solid to the bit under five orders
/// of the request.
#[test]
fn every_edge_of_a_prismatic_part_chamfers_exactly_in_any_order() {
    for (name, profile, length) in corpus() {
        for d in [0.5, 1.0, 2.0] {
            let want = chamfered_prism_volume(&profile, length, d);
            let mut first: Option<(u64, Vec<[u64; 3]>)> = None;
            for seed in 0..5_u64 {
                let mut m = Model::new();
                let s = prism(&mut m, &profile, length);
                let (f, e, v) = (
                    explore_unique(&m, &s, ShapeType::Face).unwrap().len(),
                    explore_unique(&m, &s, ShapeType::Edge).unwrap().len(),
                    explore_unique(&m, &s, ShapeType::Vertex).unwrap().len(),
                );
                let specs = all_edges(&m, &s, d);
                let order = shuffled(specs.len(), seed);
                let specs: Vec<(Shape, Chamfer)> =
                    order.iter().map(|i| specs[*i].clone()).collect();
                let built = specs
                    .iter()
                    .fold(ogeom_fillet::BlendRequest::new(), |r, (e, s)| {
                        r.edge(e.clone(), s.clone())
                    })
                    .chamfer_corner(ChamferCorner::Facet)
                    .build(&mut m, &s, T)
                    .unwrap_or_else(|err| panic!("{name}, d {d}: {err}"));
                let found = ogeom_algo::check(&m, &built.shape, T).unwrap();
                assert!(found.is_valid(), "{name}, d {d}: {:?}", found.problems);
                assert!(!folded(&m, &built.shape), "folded");
                let faces = explore_unique(&m, &built.shape, ShapeType::Face)
                    .unwrap()
                    .len();
                assert_eq!(faces, f + e + v, "{name}, d {d}: faces");
                let got = volume(&m, &built.shape);
                assert!(
                    (got - want).abs() <= 1e-9 * want,
                    "{name}, d {d}: volume {got} against {want}"
                );
                let k = key(&m, &built.shape);
                match &first {
                    None => first = Some(k),
                    Some(held) => assert!(*held == k, "{name}, d {d}: order {seed} differs"),
                }
            }
        }
    }
}

/// The stepped bracket, every edge at 2: every edge of the part has its
/// bevel, the side profiles' edges among them, and every vertex a
/// triangular facet, the mixed vertices at the step's inside corners too.
/// The concave bevel at the step ends on the side faces' facets, within
/// the part.
#[test]
fn the_stepped_bracket_bevels_every_edge_and_closes_every_vertex_with_a_facet() {
    let (_, profile, length) = corpus().pop().unwrap();
    let mut m = Model::new();
    let s = prism(&mut m, &profile, length);
    let edges = explore_unique(&m, &s, ShapeType::Edge).unwrap();
    let vertices = explore_unique(&m, &s, ShapeType::Vertex).unwrap();
    let specs = all_edges(&m, &s, 2.0);
    let built = specs
        .iter()
        .fold(ogeom_fillet::BlendRequest::new(), |r, (e, s)| {
            r.edge(e.clone(), s.clone())
        })
        .chamfer_corner(ChamferCorner::Facet)
        .build(&mut m, &s, T)
        .unwrap();
    for e in &edges {
        assert_eq!(
            built.history.generated(e).len(),
            1,
            "an edge without its bevel"
        );
    }
    for v in &vertices {
        let facet = built.history.generated(v);
        assert_eq!(facet.len(), 1, "a vertex without its facet");
        let corners = explore_unique(&m, &facet[0], ShapeType::Vertex).unwrap();
        assert_eq!(corners.len(), 3, "a facet that is not a triangle");
    }
    // Nothing stands outside the part's box: no bevel hangs past a side.
    for v in explore_unique(&m, &built.shape, ShapeType::Vertex).unwrap() {
        let p = m.node(&v).unwrap().data().as_vertex().unwrap().point;
        assert!(
            (-1e-9..=length + 1e-9).contains(&p.x)
                && (-1e-9..=60.0 + 1e-9).contains(&p.y)
                && (-1e-9..=30.0 + 1e-9).contains(&p.z),
            "a corner outside the part: {p:?}"
        );
    }
}

/// The concave edge at the step's inside corner alone: its bevel adds its
/// triangle's section all along and ends flush with both side faces.
#[test]
fn a_concave_bevel_alone_ends_flush_with_the_side_faces() {
    let (_, profile, length) = corpus().pop().unwrap();
    let mut m = Model::new();
    let s = prism(&mut m, &profile, length);
    let before = volume(&m, &s);
    let inside = explore_unique(&m, &s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .find(|e| {
            let (c, (a, b)) = ogeom_algo::placed_edge_curve(&m, e, T).unwrap().unwrap();
            use ogeom_geom::Curve3d as _;
            let (p, q) = (c.point_at(a, T).unwrap(), c.point_at(b, T).unwrap());
            (p.y - 45.0).abs() < 1e-9
                && (q.y - 45.0).abs() < 1e-9
                && (p.z - 16.0).abs() < 1e-9
                && (q.z - 16.0).abs() < 1e-9
        })
        .unwrap();
    let d = 2.0;
    let built = ogeom_fillet::BlendRequest::new()
        .edge(inside, Chamfer::Symmetric(d))
        .chamfer_corner(ChamferCorner::Facet)
        .build(&mut m, &s, T)
        .unwrap();
    let found = ogeom_algo::check(&m, &built.shape, T).unwrap();
    assert!(found.is_valid(), "{:?}", found.problems);
    assert!(!folded(&m, &built.shape), "folded");
    let got = volume(&m, &built.shape);
    let want = before + d * d / 2.0 * length;
    assert!((got - want).abs() <= 1e-9 * want, "{got} against {want}");
    for v in explore_unique(&m, &built.shape, ShapeType::Vertex).unwrap() {
        let p = m.node(&v).unwrap().data().as_vertex().unwrap().point;
        assert!((-1e-9..=length + 1e-9).contains(&p.x), "past a side: {p:?}");
    }
}

/// The side edges (along x) and the end outlines (in the end planes) of a
/// prism, by where their two vertices stand.
fn sides_and_ends(m: &Model, s: &Shape, length: f64) -> (Vec<Shape>, Vec<Shape>, Vec<Shape>) {
    let (mut sides, mut near, mut far) = (Vec::new(), Vec::new(), Vec::new());
    for e in explore_unique(m, s, ShapeType::Edge).unwrap() {
        let (a, b) = ogeom_algo::edge_vertices(m, &e).unwrap().unwrap();
        let p = m.node(&a).unwrap().data().as_vertex().unwrap().point;
        let q = m.node(&b).unwrap().data().as_vertex().unwrap().point;
        if (p.x - q.x).abs() > 1e-9 {
            sides.push(e);
        } else if p.x.abs() < 1e-9 {
            near.push(e);
        } else {
            assert!((p.x - length).abs() < 1e-9);
            far.push(e);
        }
    }
    (sides, near, far)
}

/// Partial requests on every part of the corpus, against closed forms that
/// do not share the construction:
/// - one end's outline: within `d` of that end each section is the profile
///   set back `d - x` all round, mitred at every corner, reflex ones too
///   (`A - P s + (convex - concave) s²`), so the volume is
///   `A L - P d²/2 + (convex - concave) d³/3`;
/// - both ends' outlines: twice that taken off;
/// - the side edges only: every section the profile with its corners
///   bevelled, `L (A - convex d²/2 + concave d²/2)`.
///
/// Each in two orders of the request, the same solid to the bit.
#[test]
fn partial_requests_chamfer_to_the_sections_closed_forms() {
    let d = 1.5;
    for (name, profile, length) in corpus() {
        let (a, p, convex, concave) = profile_measures(&profile);
        let k = convex - concave;
        let one_end = a * length - p * d * d / 2.0 + k * d * d * d / 3.0;
        let cases = [
            ("one end", one_end),
            ("both ends", one_end - (a * length - one_end)),
            (
                "the sides",
                length * (a - convex * d * d / 2.0 + concave * d * d / 2.0),
            ),
        ];
        for (case, want) in cases {
            let mut first: Option<(u64, Vec<[u64; 3]>)> = None;
            for flip in [false, true] {
                let mut m = Model::new();
                let s = prism(&mut m, &profile, length);
                let (sides, near, far) = sides_and_ends(&m, &s, length);
                let mut edges = match case {
                    "one end" => near,
                    "both ends" => [near, far].concat(),
                    _ => sides,
                };
                if flip {
                    edges.reverse();
                }
                let specs: Vec<(Shape, Chamfer)> = edges
                    .into_iter()
                    .map(|e| (e, Chamfer::Symmetric(d)))
                    .collect();
                let built = specs
                    .iter()
                    .fold(ogeom_fillet::BlendRequest::new(), |r, (e, s)| {
                        r.edge(e.clone(), s.clone())
                    })
                    .chamfer_corner(ChamferCorner::Facet)
                    .build(&mut m, &s, T)
                    .unwrap_or_else(|err| panic!("{name}, {case}: {err}"));
                let found = ogeom_algo::check(&m, &built.shape, T).unwrap();
                assert!(found.is_valid(), "{name}, {case}: {:?}", found.problems);
                assert!(!folded(&m, &built.shape), "folded");
                let got = volume(&m, &built.shape);
                assert!(
                    (got - want).abs() <= 1e-9 * want,
                    "{name}, {case}: volume {got} against {want}"
                );
                let k = key(&m, &built.shape);
                match &first {
                    None => first = Some(k),
                    Some(held) => assert!(*held == k, "{name}, {case}: the orders differ"),
                }
            }
        }
    }
}

/// On a box, whose faces have no reflex corner, the setback chamfer and
/// the wedge chamfer (built by booleans, mitred) agree wherever no vertex
/// holds three bevels, for many subsets of its edges.
#[test]
fn on_a_box_the_setback_chamfer_agrees_with_the_wedge_chamfer_below_three_bevels() {
    let (_, profile, length) = corpus().remove(0);
    for seed in 0..12_u64 {
        let mut m = Model::new();
        let s = prism(&mut m, &profile, length);
        let edges = explore_unique(&m, &s, ShapeType::Edge).unwrap();
        let mut held: ogeom_core::FastMap<u32, usize> = ogeom_core::FastMap::default();
        let mut taken = Vec::new();
        for i in shuffled(edges.len(), seed + 11) {
            let (a, b) = ogeom_algo::edge_vertices(&m, &edges[i]).unwrap().unwrap();
            let (ka, kb) = (a.node().index(), b.node().index());
            if held.get(&ka).copied().unwrap_or(0) < 2 && held.get(&kb).copied().unwrap_or(0) < 2 {
                *held.entry(ka).or_default() += 1;
                *held.entry(kb).or_default() += 1;
                taken.push((edges[i].clone(), Chamfer::Symmetric(1.5)));
            }
        }
        let setback = taken
            .iter()
            .fold(ogeom_fillet::BlendRequest::new(), |r, (e, s)| {
                r.edge(e.clone(), s.clone())
            })
            .chamfer_corner(ChamferCorner::Facet)
            .build(&mut m, &s, T)
            .unwrap_or_else(|err| panic!("seed {seed}: {err}"));
        let found = ogeom_algo::check(&m, &setback.shape, T).unwrap();
        assert!(found.is_valid(), "seed {seed}: {:?}", found.problems);
        assert!(!folded(&m, &setback.shape), "folded");
        let wedged = taken
            .iter()
            .fold(ogeom_fillet::BlendRequest::new(), |r, (e, s)| {
                r.edge(e.clone(), s.clone())
            })
            .chamfer_corner(ChamferCorner::Point)
            .build(&mut m, &s, T)
            .unwrap_or_else(|err| panic!("seed {seed}, wedges: {err}"));
        let (a, b) = (volume(&m, &setback.shape), volume(&m, &wedged.shape));
        assert!(
            (a - b).abs() <= 1e-6 * b,
            "seed {seed}: setbacks {a}, wedges {b}"
        );
    }
}

/// A distance past what the part holds (the bracket's plate is 6 thick, so
/// its two bevels meet at 3) is refused by name, not built: the bevels'
/// setbacks cross on the plate's faces.
#[test]
fn a_chamfer_past_what_the_part_holds_is_refused_by_name() {
    let (_, profile, length) = corpus().pop().unwrap();
    let mut m = Model::new();
    let s = prism(&mut m, &profile, length);
    let specs = all_edges(&m, &s, 4.9);
    let refused = specs
        .iter()
        .fold(ogeom_fillet::BlendRequest::new(), |r, (e, s)| {
            r.edge(e.clone(), s.clone())
        })
        .chamfer_corner(ChamferCorner::Facet)
        .build(&mut m, &s, T);
    let Err(why) = refused else {
        panic!("built");
    };
    assert!(
        matches!(why, ogeom_core::OgeomError::Construction(_))
            && why.to_string().contains("more than the part holds"),
        "{why}"
    );
}

/// The L's end face, its two outline edges that meet at the face's reflex
/// corner (y = 8, z = 8), chamfered at `d`: the bevels mitre across the
/// corner, the end face's outline set back round it.
///
/// At `x` from that end each section loses the two strips the edges set
/// back by `s = d - x`: along the edge at z = 8 (32 long) the strip from
/// y = 8 - s, along the edge at y = 8 (22 long) the strip from z = 8 - s,
/// both running into the corner square `s x s` they share, so their union
/// is `54 s + s²` and the volume lost `27 d² + d³/3`. A wedge stopped at
/// each edge's end loses only `27 d²` and leaves the corner's `d³/3`
/// standing as a notch: a wrong solid, which the wedge chamfer built.
#[test]
fn bevels_meeting_at_a_face_s_reflex_corner_mitre_without_a_notch() {
    let (_, profile, length) = corpus().remove(1);
    let d = 1.5;
    let mut m = Model::new();
    let s = prism(&mut m, &profile, length);
    let before = volume(&m, &s);
    let (_, near, _) = sides_and_ends(&m, &s, length);
    let at_reflex: Vec<(Shape, Chamfer)> = near
        .into_iter()
        .filter(|e| {
            let (a, b) = ogeom_algo::edge_vertices(&m, e).unwrap().unwrap();
            [a, b].iter().any(|v| {
                let p = m.node(v).unwrap().data().as_vertex().unwrap().point;
                (p.y - 8.0).abs() < 1e-9 && (p.z - 8.0).abs() < 1e-9
            })
        })
        .map(|e| (e, Chamfer::Symmetric(d)))
        .collect();
    assert_eq!(at_reflex.len(), 2, "the reflex corner's two outline edges");
    let built = at_reflex
        .iter()
        .fold(ogeom_fillet::BlendRequest::new(), |r, (e, s)| {
            r.edge(e.clone(), s.clone())
        })
        .build(&mut m, &s, T)
        .unwrap();
    let found = ogeom_algo::check(&m, &built.shape, T).unwrap();
    assert!(found.is_valid(), "{:?}", found.problems);
    assert!(!folded(&m, &built.shape), "folded");
    let got = volume(&m, &built.shape);
    let want = before - 27.0 * d * d - d * d * d / 3.0;
    assert!(
        (got - want).abs() <= 1e-9 * want,
        "volume {got} against {want} (a notch would leave {})",
        want + d * d * d / 3.0
    );
}

/// A box at `(x, y, z)` of `size`.
fn block(m: &mut Model, (x, y, z): (f64, f64, f64), size: (f64, f64, f64)) -> Shape {
    let at = ogeom_math::Frame::new(
        Point::new(x, y, z),
        ogeom_math::Direction::Z,
        ogeom_math::Direction::X,
        T,
    )
    .unwrap();
    ogeom_algo::make_box(m, at, size, T).unwrap().shape
}

/// The stepped bracket as an application models it: a plate, a step and a
/// block fused, which leaves the end faces and the back face split along
/// seams where the boxes met, and the back's two upright edges each split
/// in three.
fn fused_bracket(m: &mut Model) -> Shape {
    let plate = block(m, (0.0, 0.0, 0.0), (80.0, 60.0, 6.0));
    let step = block(m, (0.0, 30.0, 6.0), (80.0, 30.0, 10.0));
    let top = block(m, (0.0, 45.0, 16.0), (80.0, 15.0, 14.0));
    let s = ogeom_bool::fuse(m, &plate, &step, T).unwrap().shape;
    ogeom_bool::fuse(m, &s, &top, T).unwrap().shape
}

/// The fused stepped bracket with every edge chamfered, the seams the
/// fuse left among the request, is the bracket built as one prism chamfered
/// alike: the same corners to the bit, under three orders of the request,
/// and the closed form's volume. A seam names nothing: it leaves no bevel
/// and no facet, and its faces come out one face, as the part's form has
/// them. Every edge of the form is bevelled, the split upright edges as
/// one bevel each, and every corner of the form closed by a triangle.
#[test]
fn the_fused_stepped_bracket_chamfers_as_the_prism_with_its_seams_naming_nothing() {
    let (_, profile, length) = corpus().pop().unwrap();
    for d in [1.0, 2.0] {
        let mut m = Model::new();
        let p = prism(&mut m, &profile, length);
        let prism_edges = explore_unique(&m, &p, ShapeType::Edge).unwrap();
        let from_prism = ogeom_fillet::BlendRequest::new()
            .chamfer(prism_edges.iter().cloned(), d)
            .build(&mut m, &p, T)
            .unwrap();
        let (want_faces, want) = (
            explore_unique(&m, &from_prism.shape, ShapeType::Face)
                .unwrap()
                .len(),
            key(&m, &from_prism.shape).1,
        );
        let closed = chamfered_prism_volume(&profile, length, d);
        for seed in 0..3_u64 {
            let mut m = Model::new();
            let s = fused_bracket(&mut m);
            let edges = explore_unique(&m, &s, ShapeType::Edge).unwrap();
            let vertices = explore_unique(&m, &s, ShapeType::Vertex).unwrap();
            let faces = explore_unique(&m, &s, ShapeType::Face).unwrap();
            assert_eq!(
                (faces.len(), edges.len(), vertices.len()),
                (16, 34, 20),
                "the fuse left no seams to test"
            );
            let specs = all_edges(&m, &s, d);
            let specs: Vec<(Shape, Chamfer)> = shuffled(specs.len(), seed)
                .iter()
                .map(|i| specs[*i].clone())
                .collect();
            let built = specs
                .iter()
                .fold(ogeom_fillet::BlendRequest::new(), |r, (e, s)| {
                    r.edge(e.clone(), s.clone())
                })
                .build(&mut m, &s, T)
                .unwrap_or_else(|err| panic!("d {d}, order {seed}: {err}"));
            let found = ogeom_algo::check(&m, &built.shape, T).unwrap();
            assert!(found.is_valid(), "d {d}: {:?}", found.problems);
            assert!(!folded(&m, &built.shape), "folded");
            let got = volume(&m, &built.shape);
            assert!(
                (got - closed).abs() <= 1e-9 * closed,
                "d {d}: volume {got} against {closed}"
            );
            assert_eq!(
                explore_unique(&m, &built.shape, ShapeType::Face)
                    .unwrap()
                    .len(),
                want_faces,
                "d {d}: faces"
            );
            assert!(
                key(&m, &built.shape).1 == want,
                "d {d}, order {seed}: corners differ from the prism's"
            );
            // A seam is an edge whose two faces lie on one plane facing one
            // way: read here from the faces' normals, not the kernel's test.
            let seam = |e: &Shape| {
                let around = ogeom_topo::ancestors_of(&m, &s, e, ShapeType::Face).unwrap();
                let (_, a) = ogeom_algo::face_normal(&m, &around[0], T).unwrap();
                let (_, b) = ogeom_algo::face_normal(&m, &around[1], T).unwrap();
                a.dot(b) > 1.0 - 1e-12
            };
            let (seams, form): (Vec<&Shape>, Vec<&Shape>) = edges.iter().partition(|e| seam(e));
            assert_eq!(seams.len(), 6, "seams");
            let mut bevels: Vec<Shape> = Vec::new();
            for e in &form {
                let made = built.history.generated(e);
                assert_eq!(made.len(), 1, "an edge of the form without its bevel");
                if !bevels.iter().any(|b| b.is_same(&made[0])) {
                    bevels.push(made[0].clone());
                }
            }
            assert_eq!(bevels.len(), 24, "one bevel per edge of the form");
            for e in &seams {
                assert!(built.history.generated(e).is_empty(), "a seam bevelled");
                assert!(built.history.is_deleted(e), "a seam left standing");
            }
            let mut triangles = 0;
            for v in &vertices {
                match built.history.generated(v) {
                    [] => assert!(built.history.is_deleted(v), "a seam's vertex left"),
                    [facet] => {
                        let corners = explore_unique(&m, facet, ShapeType::Vertex).unwrap();
                        assert_eq!(corners.len(), 3, "a facet that is not a triangle");
                        triangles += 1;
                    }
                    more => panic!("a vertex with {} facets", more.len()),
                }
            }
            assert_eq!(triangles, 16, "a facet at every corner of the form");
            let mut kept: Vec<Shape> = Vec::new();
            for f in &faces {
                let into = built.history.modified(f);
                assert_eq!(into.len(), 1, "a face not carried to one face");
                if !kept.iter().any(|k| k.is_same(&into[0])) {
                    kept.push(into[0].clone());
                }
            }
            assert_eq!(kept.len(), 10, "the split faces come out one face each");
        }
    }
}

/// A request naming nothing but seams leaves the solid as it is: alone,
/// in a set, and in each corner's spelling.
#[test]
fn a_chamfer_naming_only_seams_leaves_the_solid_as_it_is() {
    let mut m = Model::new();
    let s = fused_bracket(&mut m);
    let seams: Vec<Shape> = explore_unique(&m, &s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            let around = ogeom_topo::ancestors_of(&m, &s, e, ShapeType::Face).unwrap();
            let (_, a) = ogeom_algo::face_normal(&m, &around[0], T).unwrap();
            let (_, b) = ogeom_algo::face_normal(&m, &around[1], T).unwrap();
            a.dot(b) > 1.0 - 1e-12
        })
        .collect();
    assert_eq!(seams.len(), 6);
    // The solid as it stood: its corners and its volume to the bit, its
    // faces as many (a solid shared with the fuse's inputs comes back a
    // copy).
    let as_given = (
        key(&m, &s),
        explore_unique(&m, &s, ShapeType::Face).unwrap().len(),
    );
    let same = |m: &Model, built: &Shape| {
        (
            key(m, built),
            explore_unique(m, built, ShapeType::Face).unwrap().len(),
        ) == as_given
    };
    let alone = ogeom_fillet::BlendRequest::new()
        .chamfer([seams[0].clone()], 1.0)
        .build(&mut m, &s, T)
        .unwrap();
    assert!(same(&m, &alone.shape), "a seam alone changed the solid");
    let specs: Vec<(Shape, Chamfer)> = seams
        .iter()
        .map(|e| (e.clone(), Chamfer::Symmetric(1.0)))
        .collect();
    for corner in [ChamferCorner::Facet, ChamferCorner::Point] {
        let built = specs
            .iter()
            .fold(ogeom_fillet::BlendRequest::new(), |r, (e, s)| {
                r.edge(e.clone(), s.clone())
            })
            .chamfer_corner(corner)
            .build(&mut m, &s, T)
            .unwrap();
        assert!(
            same(&m, &built.shape),
            "{corner:?}: seams changed the solid"
        );
    }
}

/// Two plates fused where they touch along one line, the upper one's
/// underside on the lower one's top plane: across that line the plane
/// holds material below on one side and above on the other. The faces are
/// coplanar but the edge is real, so a chamfer naming it is judged as one
/// (refused: four faces meet there), never passed over as a seam.
#[test]
fn coplanar_faces_with_the_material_on_opposite_sides_meet_at_a_real_edge() {
    let mut m = Model::new();
    let lower = block(&mut m, (0.0, 0.0, 0.0), (80.0, 30.0, 6.0));
    let upper = block(&mut m, (0.0, 30.0, 6.0), (80.0, 30.0, 6.0));
    let s = ogeom_bool::fuse(&mut m, &lower, &upper, T).unwrap().shape;
    let touching = explore_unique(&m, &s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .find(|e| {
            let (a, b) = ogeom_algo::edge_vertices(&m, e).unwrap().unwrap();
            [a, b].iter().all(|v| {
                let p = m.node(v).unwrap().data().as_vertex().unwrap().point;
                (p.y - 30.0).abs() < 1e-9 && (p.z - 6.0).abs() < 1e-9
            })
        })
        .unwrap();
    let around = ogeom_topo::ancestors_of(&m, &s, &touching, ShapeType::Face).unwrap();
    let flat: Vec<&Shape> = around
        .iter()
        .filter(|f| {
            let (_, n) = ogeom_algo::face_normal(&m, f, T).unwrap();
            n.z.abs() > 1.0 - 1e-12
        })
        .collect();
    let [top, underside] = flat.as_slice() else {
        panic!("{} faces on the plane at the line", flat.len());
    };
    assert!(!ogeom_heal::same_domain(&m, top, underside, T).unwrap());
    let err = ogeom_fillet::BlendRequest::new()
        .chamfer([touching.clone()], 1.0)
        .build(&mut m, &s, T)
        .unwrap_err();
    assert!(err.to_string().contains("exactly two faces"), "{err}");
}

/// The volume of the convex polytope `{x : n·x <= c}` over `planes`, each
/// an outward normal and its offset, with the count of its faces: every
/// point where three planes meet inside all the others is a corner; each
/// face's corners, in turn about its centroid, give its area; the volume
/// is the sum over faces of a third of area times offset. Shares nothing
/// with the engine.
fn convex_polytope(planes: &[(ogeom_math::Vector, f64)]) -> (f64, usize) {
    use ogeom_math::Vector;
    let mut corners: Vec<Vector> = Vec::new();
    for i in 0..planes.len() {
        for j in i + 1..planes.len() {
            for k in j + 1..planes.len() {
                let (a, b, c) = (planes[i], planes[j], planes[k]);
                let det = a.0.dot(b.0.cross(c.0));
                if det.abs() < 1e-12 {
                    continue;
                }
                let x = (b.0.cross(c.0) * a.1 + c.0.cross(a.0) * b.1 + a.0.cross(b.0) * c.1) / det;
                if planes.iter().all(|(n, o)| n.dot(x) <= o + 1e-9)
                    && !corners.iter().any(|y| (*y - x).magnitude() < 1e-9)
                {
                    corners.push(x);
                }
            }
        }
    }
    let (mut volume, mut faces) = (0.0, 0);
    for (n, o) in planes {
        let on: Vec<Vector> = corners
            .iter()
            .copied()
            .filter(|x| (n.dot(*x) - o).abs() < 1e-9)
            .collect();
        if on.len() < 3 {
            continue;
        }
        let (sum, count) = on
            .iter()
            .fold((Vector::ZERO, 0.0), |(s, c), x| (s + *x, c + 1.0));
        let centre = sum / count;
        let u = (on[0] - centre) / (on[0] - centre).magnitude();
        let w = n.cross(u);
        let mut turn: Vec<(f64, Vector)> = on
            .iter()
            .map(|x| ((*x - centre).dot(w).atan2((*x - centre).dot(u)), *x))
            .collect();
        turn.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut area = 0.0;
        for k in 0..turn.len() {
            let (p, q) = (turn[k].1 - centre, turn[(k + 1) % turn.len()].1 - centre);
            area += p.cross(q).dot(*n) / 2.0;
        }
        if area > 1e-9 {
            faces += 1;
            volume += area * o / 3.0;
        }
    }
    (volume, faces)
}

/// A plate 20 by 20 by 2, its front edges top and bottom chamfered 1.9
/// and every edge of its back, its sides' top and bottom and its back
/// uprights 0.5; the front uprights stay sharp. The front face's setback
/// lines cross: it goes, and its two bevels meet along a ridge at half
/// height, the side faces notched up one bevel and down the other. Each
/// back corner of three bevels is a facet, as a convex plate cut by every
/// one of its planes is: the result is the polytope of the plate's, the
/// bevels' and the facets' planes, its volume and its face count, under
/// three orders of the request. The front face and its sharp uprights are
/// gone from the history. Before, the band sent the whole request down the
/// wedge path, its back corners mitred.
#[test]
fn a_thin_wall_chamfered_on_both_edges_meets_in_a_ridge() {
    use ogeom_math::Vector;
    let (front, rest) = (1.9, 0.5);
    let mut planes: Vec<(Vector, f64)> = vec![
        (Vector::new(-1.0, 0.0, 0.0), 0.0),
        (Vector::new(1.0, 0.0, 0.0), 20.0),
        (Vector::new(0.0, -1.0, 0.0), 0.0),
        (Vector::new(0.0, 1.0, 0.0), 20.0),
        (Vector::new(0.0, 0.0, -1.0), 0.0),
        (Vector::new(0.0, 0.0, 1.0), 2.0),
    ];
    // A bevel of `d` on both faces along the edge where the outward
    // normals `a` and `b` meet, `at` a point of the edge: through the line
    // `d` in along the face of normal `a`, away from the other face.
    let bevel = |a: Vector, b: Vector, at: Vector, d: f64| {
        let n = (a + b) / (a + b).magnitude();
        (n, n.dot(at - b * d))
    };
    let (x, y, z) = (Vector::X, Vector::Y, Vector::Z);
    planes.push(bevel(-y, -z, Vector::ZERO, front));
    planes.push(bevel(-y, z, 2.0 * z, front));
    for (a, b, at) in [
        (y, -z, 20.0 * y),
        (y, z, 20.0 * y + 2.0 * z),
        (-x, -z, Vector::ZERO),
        (-x, z, 2.0 * z),
        (x, -z, 20.0 * x),
        (x, z, 20.0 * x + 2.0 * z),
        (-x, y, 20.0 * y),
        (x, y, 20.0 * x + 20.0 * y),
    ] {
        planes.push(bevel(a, b, at, rest));
    }
    // Each back corner's facet, through its three setback corners: on each
    // face, `rest` in from both bevelled edges.
    for (corner, sx, sz) in [
        (20.0 * y, -1.0, -1.0),
        (20.0 * y + 2.0 * z, -1.0, 1.0),
        (20.0 * x + 20.0 * y, 1.0, -1.0),
        (20.0 * x + 20.0 * y + 2.0 * z, 1.0, 1.0),
    ] {
        let (ix, iy, iz) = (-sx * rest * x, -rest * y, -sz * rest * z);
        let (p, q, r) = (corner + iy + iz, corner + ix + iz, corner + ix + iy);
        let mut n = (q - p).cross(r - p);
        n = n / n.magnitude();
        if n.dot(Vector::new(sx, 1.0, sz)) < 0.0 {
            n = -n;
        }
        planes.push((n, n.dot(p)));
    }
    let (want, want_faces) = convex_polytope(&planes);
    let mut first: Option<Vec<[u64; 3]>> = None;
    for seed in 0..3_u64 {
        let mut m = Model::new();
        let s = block(&mut m, (0.0, 0.0, 0.0), (20.0, 20.0, 2.0));
        let front_face = explore_unique(&m, &s, ShapeType::Face)
            .unwrap()
            .into_iter()
            .find(|f| {
                let (_, n) = ogeom_algo::face_normal(&m, f, T).unwrap();
                n.y < -0.5
            })
            .unwrap();
        let mut sharp: Vec<Shape> = Vec::new();
        let specs: Vec<(Shape, Chamfer)> = explore_unique(&m, &s, ShapeType::Edge)
            .unwrap()
            .into_iter()
            .filter_map(|e| {
                let (a, b) = ogeom_algo::edge_vertices(&m, &e).unwrap().unwrap();
                let point = |v: &Shape| m.node(v).unwrap().data().as_vertex().unwrap().point;
                let (p, q) = (point(&a), point(&b));
                let on_front = p.y.max(q.y) < 1e-9;
                let upright = (p.z - q.z).abs() > 1.0;
                match (on_front, upright) {
                    (true, true) => {
                        sharp.push(e);
                        None
                    }
                    (true, false) => Some((e, Chamfer::Symmetric(front))),
                    _ => Some((e, Chamfer::Symmetric(rest))),
                }
            })
            .collect();
        assert_eq!(specs.len(), 10);
        let specs: Vec<(Shape, Chamfer)> = shuffled(specs.len(), seed)
            .iter()
            .map(|i| specs[*i].clone())
            .collect();
        // Built by the rings, with no boolean: the one-boolean fallback's
        // pieces miss this ridge (forced, it takes 0.525 too little), so
        // it must never be routed here (ADR 0001, amendment "M5a").
        let (built, work) = ogeom_bool::work::counted(|| {
            specs
                .iter()
                .fold(ogeom_fillet::BlendRequest::new(), |r, (e, s)| {
                    r.edge(e.clone(), s.clone())
                })
                .build(&mut m, &s, T)
                .unwrap()
        });
        assert_eq!(work.face_pairs, 0, "built by the rings, not the booleans");
        let found = ogeom_algo::check(&m, &built.shape, T).unwrap();
        assert!(found.is_valid(), "{:?}", found.problems);
        assert!(!folded(&m, &built.shape), "folded");
        let got = volume(&m, &built.shape);
        assert!(
            (got - want).abs() <= 1e-9 * want,
            "volume {got} against {want}"
        );
        let faces = explore_unique(&m, &built.shape, ShapeType::Face)
            .unwrap()
            .len();
        assert_eq!(faces, want_faces, "faces");
        assert!(built.history.is_deleted(&front_face), "the front face left");
        for e in &sharp {
            assert!(built.history.is_deleted(e), "a front upright left");
        }
        let k = key(&m, &built.shape).1;
        match &first {
            None => first = Some(k),
            Some(held) => assert!(*held == k, "order {seed} differs"),
        }
    }
}

/// A plate 60 by 40 by 6 with a 20 by 10 hole through it, cut by a
/// boolean: its top and bottom faces each hold the hole as an inner ring.
fn holed_plate(m: &mut Model) -> Shape {
    let plate = block(m, (0.0, 0.0, 0.0), (60.0, 40.0, 6.0));
    let hole = block(m, (20.0, 15.0, -1.0), (20.0, 10.0, 8.0));
    ogeom_bool::cut(m, &plate, &hole, T).unwrap().shape
}

/// [`chamfered_prism_volume`] for a profile with holes: the outer ring
/// counter-clockwise and each hole clockwise, so their areas and corners
/// sum as one region's (a hole's corners are the region's concave ones).
fn chamfered_holed_prism_volume(loops: &[Vec<(f64, f64)>], length: f64, d: f64) -> f64 {
    let (mut a, mut p, mut cx, mut cc) = (0.0, 0.0, 0.0, 0.0);
    for ring in loops {
        let (ra, rp, rx, rc) = profile_measures(ring);
        (a, p, cx, cc) = (a + ra, p + rp, cx + rx, cc + rc);
    }
    let middle = a - cx * d * d / 2.0 + cc * d * d / 2.0;
    let end = a * d - p * d * d / 2.0 + (cx - cc) * d * d * d / 3.0 - (cx - cc) * d * d * d / 6.0;
    middle * (length - 2.0 * d) + 2.0 * end
}

/// The holed plate with every edge chamfered, the hole's too: valid,
/// nothing folded, the volume of the holed profile's sections in closed
/// form, a face for every face, edge and vertex of the plate, and the same
/// corners to the bit under three orders. The top and bottom faces come
/// out holed, the hole's rim set back outward.
#[test]
fn a_plate_with_a_hole_chamfers_every_edge_exactly_in_any_order() {
    // The profile across z: the plate's outline and the hole's, the hole
    // walked the other way.
    let loops = vec![
        vec![(0.0, 0.0), (60.0, 0.0), (60.0, 40.0), (0.0, 40.0)],
        vec![(20.0, 15.0), (20.0, 25.0), (40.0, 25.0), (40.0, 15.0)],
    ];
    for d in [0.5, 1.0, 2.0] {
        let want = chamfered_holed_prism_volume(&loops, 6.0, d);
        let mut first: Option<Vec<[u64; 3]>> = None;
        for seed in 0..3_u64 {
            let mut m = Model::new();
            let s = holed_plate(&mut m);
            let (f, e, v) = (
                explore_unique(&m, &s, ShapeType::Face).unwrap().len(),
                explore_unique(&m, &s, ShapeType::Edge).unwrap().len(),
                explore_unique(&m, &s, ShapeType::Vertex).unwrap().len(),
            );
            assert_eq!(
                (f, e, v),
                (10, 24, 16),
                "the cut left no holed faces to test"
            );
            let specs = all_edges(&m, &s, d);
            let specs: Vec<(Shape, Chamfer)> = shuffled(specs.len(), seed)
                .iter()
                .map(|i| specs[*i].clone())
                .collect();
            let built = specs
                .iter()
                .fold(ogeom_fillet::BlendRequest::new(), |r, (e, s)| {
                    r.edge(e.clone(), s.clone())
                })
                .build(&mut m, &s, T)
                .unwrap_or_else(|err| panic!("d {d}: {err}"));
            let found = ogeom_algo::check(&m, &built.shape, T).unwrap();
            assert!(found.is_valid(), "d {d}: {:?}", found.problems);
            assert!(!folded(&m, &built.shape), "folded");
            let got = volume(&m, &built.shape);
            assert!(
                (got - want).abs() <= 1e-9 * want,
                "d {d}: volume {got} against {want}"
            );
            let faces = explore_unique(&m, &built.shape, ShapeType::Face).unwrap();
            assert_eq!(faces.len(), f + e + v, "d {d}: faces");
            let holed = faces
                .iter()
                .filter(|face| m.children_of(face).unwrap().len() == 2)
                .count();
            assert_eq!(holed, 2, "d {d}: the top and bottom keep their hole");
            let k = key(&m, &built.shape).1;
            match &first {
                None => first = Some(k),
                Some(held) => assert!(*held == k, "d {d}: order {seed} differs"),
            }
        }
    }
}

/// The hole's top rim alone, bevelled `d`: the four bevels mitre at the
/// top face's reflex corners round the hole, so at depth `z` the hole is
/// widened by `d - z` all round, and the plate loses
/// `d²(a + b) + 4d³/3` for a hole `a` by `b`.
#[test]
fn a_hole_s_rim_alone_bevels_to_its_closed_form() {
    let d = 1.5;
    let mut m = Model::new();
    let s = holed_plate(&mut m);
    let rim: Vec<(Shape, Chamfer)> = explore_unique(&m, &s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            let (a, b) = ogeom_algo::edge_vertices(&m, e).unwrap().unwrap();
            [a, b].iter().all(|v| {
                let p = m.node(v).unwrap().data().as_vertex().unwrap().point;
                (p.z - 6.0).abs() < 1e-9
                    && (20.0..=40.0).contains(&p.x)
                    && (15.0..=25.0).contains(&p.y)
            })
        })
        .map(|e| (e, Chamfer::Symmetric(d)))
        .collect();
    assert_eq!(rim.len(), 4);
    let built = rim
        .iter()
        .fold(ogeom_fillet::BlendRequest::new(), |r, (e, s)| {
            r.edge(e.clone(), s.clone())
        })
        .build(&mut m, &s, T)
        .unwrap();
    let found = ogeom_algo::check(&m, &built.shape, T).unwrap();
    assert!(found.is_valid(), "{:?}", found.problems);
    assert!(!folded(&m, &built.shape), "folded");
    let lost = 60.0 * 40.0 * 6.0 - 20.0 * 10.0 * 6.0 - volume(&m, &built.shape);
    let want = d * d * (20.0 + 10.0) + 4.0 * d * d * d / 3.0;
    assert!(
        (lost - want).abs() <= 1e-9 * want,
        "lost {lost} against {want}"
    );
    for (e, _) in &rim {
        assert_eq!(
            built.history.generated(e).len(),
            1,
            "a rim edge without its bevel"
        );
    }
}

/// The plane of a bevel along a convex edge through `at` with direction
/// `u`, between faces of outward normals `na` and `nb`, set back `da` on
/// the first face and `db` on the second, measured in each face square to
/// the edge: an outward normal and its offset. Independent of the engine:
/// each contact line is the edge moved into its face, away from the other.
fn bevel_plane(
    at: ogeom_math::Vector,
    u: ogeom_math::Vector,
    (na, da): (ogeom_math::Vector, f64),
    (nb, db): (ogeom_math::Vector, f64),
) -> (ogeom_math::Vector, f64) {
    let inward = |n: ogeom_math::Vector, other: ogeom_math::Vector| {
        let m = n.cross(u);
        let m = m / m.magnitude();
        if m.dot(other) > 0.0 { -m } else { m }
    };
    let (ca, cb) = (at + inward(na, nb) * da, at + inward(nb, na) * db);
    let mut n = u.cross(cb - ca);
    n = n / n.magnitude();
    if n.dot(na + nb) < 0.0 {
        n = -n;
    }
    (n, n.dot(ca))
}

/// A box's six planes, outward, for a box from the origin of `size`.
fn box_planes((x, y, z): (f64, f64, f64)) -> Vec<(ogeom_math::Vector, f64)> {
    use ogeom_math::Vector;
    vec![
        (-Vector::X, 0.0),
        (Vector::X, x),
        (-Vector::Y, 0.0),
        (Vector::Y, y),
        (-Vector::Z, 0.0),
        (Vector::Z, z),
    ]
}

/// Two bottom edges of a box meeting at a corner beside its sharp upright,
/// bevelled unequally: the bevels mitre along the line their planes share,
/// the larger running on over the corner to the side face, with no facet
/// between them. The result is the box cut
/// by both bevels' planes: its volume and its face count, for symmetric
/// and per-face spellings, either distance the larger.
#[test]
fn two_unequal_bevels_at_a_convex_corner_mitre_without_a_cap() {
    use ogeom_math::Vector;
    let size = (20.0, 20.0, 2.0);
    for (front, side) in [(1.9, 0.5), (0.5, 1.9), (1.2, 0.3), (1.0, 1.0)] {
        let mut planes = box_planes(size);
        planes.push(bevel_plane(
            Vector::ZERO,
            Vector::X,
            (-Vector::Y, front),
            (-Vector::Z, front),
        ));
        planes.push(bevel_plane(
            Vector::ZERO,
            Vector::Y,
            (-Vector::X, side),
            (-Vector::Z, side),
        ));
        let (want, want_faces) = convex_polytope(&planes);
        let mut m = Model::new();
        let s = block(&mut m, (0.0, 0.0, 0.0), size);
        let point = |m: &Model, v: &Shape| m.node(v).unwrap().data().as_vertex().unwrap().point;
        let specs: Vec<(Shape, Chamfer)> = explore_unique(&m, &s, ShapeType::Edge)
            .unwrap()
            .into_iter()
            .filter_map(|e| {
                let (a, b) = ogeom_algo::edge_vertices(&m, &e).unwrap().unwrap();
                let (p, q) = (point(&m, &a), point(&m, &b));
                let bottom = p.z.max(q.z) < 1e-9;
                if bottom && p.y.max(q.y) < 1e-9 {
                    Some((e, Chamfer::Symmetric(front)))
                } else if bottom && p.x.max(q.x) < 1e-9 {
                    Some((e, Chamfer::Symmetric(side)))
                } else {
                    None
                }
            })
            .collect();
        assert_eq!(specs.len(), 2);
        let built = specs
            .iter()
            .fold(ogeom_fillet::BlendRequest::new(), |r, (e, s)| {
                r.edge(e.clone(), s.clone())
            })
            .build(&mut m, &s, T)
            .unwrap();
        let found = ogeom_algo::check(&m, &built.shape, T).unwrap();
        assert!(found.is_valid(), "{front}, {side}: {:?}", found.problems);
        let got = volume(&m, &built.shape);
        assert!(
            (got - want).abs() <= 1e-9 * want,
            "{front}, {side}: volume {got} against {want}"
        );
        let faces = explore_unique(&m, &built.shape, ShapeType::Face)
            .unwrap()
            .len();
        assert_eq!(faces, want_faces, "{front}, {side}: faces");
    }
}

/// A plate 20 by 20 by 2 with every edge bevelled past half its thickness:
/// each side face's setback lines cross, so all four go, their top and
/// bottom bevels meeting in ridges that end on the upright bevels, and
/// each corner of three bevels keeps the part of its facet inside them.
/// The plate is convex and every bevel convex, so the result is the plate
/// cut by the planes of its faces, its bevels and its corner facets (each
/// facet through the setback corners `d` in from both edges on each face),
/// its volume and face count, the same corners to the bit in any order.
#[test]
fn a_plate_bevelled_all_round_past_half_its_thickness_keeps_the_polytope() {
    use ogeom_math::Vector;
    let size = (20.0, 20.0, 2.0);
    for d in [1.2, 1.9] {
        let mut planes = box_planes(size);
        let (x, y, z) = (Vector::X, Vector::Y, Vector::Z);
        let (sx, sy, sz) = (size.0 * x, size.1 * y, size.2 * z);
        // The twelve edges: a point, a direction and the two faces.
        let edges = [
            (Vector::ZERO, x, -y, -z),
            (sy, x, y, -z),
            (sz, x, -y, z),
            (sy + sz, x, y, z),
            (Vector::ZERO, y, -x, -z),
            (sx, y, x, -z),
            (sz, y, -x, z),
            (sx + sz, y, x, z),
            (Vector::ZERO, z, -x, -y),
            (sx, z, x, -y),
            (sy, z, -x, y),
            (sx + sy, z, x, y),
        ];
        for (at, u, na, nb) in edges {
            planes.push(bevel_plane(at, u, (na, d), (nb, d)));
        }
        for (cx, cy, cz) in [
            (0.0, 0.0, 0.0),
            (1.0, 0.0, 0.0),
            (0.0, 1.0, 0.0),
            (1.0, 1.0, 0.0),
        ]
        .into_iter()
        .flat_map(|(a, b, _)| [(a, b, 0.0), (a, b, 1.0)])
        {
            let corner = Vector::new(cx * size.0, cy * size.1, cz * size.2);
            let inward = Vector::new(1.0 - 2.0 * cx, 1.0 - 2.0 * cy, 1.0 - 2.0 * cz) * d;
            let (ix, iy, iz) = (inward.x * x, inward.y * y, inward.z * z);
            let (p, q, r) = (corner + iy + iz, corner + ix + iz, corner + ix + iy);
            let mut n = (q - p).cross(r - p);
            n = n / n.magnitude();
            if n.dot(-inward) < 0.0 {
                n = -n;
            }
            planes.push((n, n.dot(p)));
        }
        let (want, want_faces) = convex_polytope(&planes);
        let mut first: Option<Vec<[u64; 3]>> = None;
        for seed in 0..3_u64 {
            let mut m = Model::new();
            let s = block(&mut m, (0.0, 0.0, 0.0), size);
            let specs = all_edges(&m, &s, d);
            let specs: Vec<(Shape, Chamfer)> = shuffled(specs.len(), seed)
                .iter()
                .map(|i| specs[*i].clone())
                .collect();
            let built = specs
                .iter()
                .fold(ogeom_fillet::BlendRequest::new(), |r, (e, s)| {
                    r.edge(e.clone(), s.clone())
                })
                .build(&mut m, &s, T)
                .unwrap_or_else(|err| panic!("d {d}: {err}"));
            let found = ogeom_algo::check(&m, &built.shape, T).unwrap();
            assert!(found.is_valid(), "d {d}: {:?}", found.problems);
            assert!(!folded(&m, &built.shape), "folded");
            let got = volume(&m, &built.shape);
            assert!(
                (got - want).abs() <= 1e-9 * want,
                "d {d}: volume {got} against {want}"
            );
            let faces = explore_unique(&m, &built.shape, ShapeType::Face)
                .unwrap()
                .len();
            assert_eq!(faces, want_faces, "d {d}: faces");
            let k = key(&m, &built.shape).1;
            match &first {
                None => first = Some(k),
                Some(held) => assert!(*held == k, "d {d}: order {seed} differs"),
            }
        }
    }
}

/// A plate tapered towards its top, its front a trapezoid between two
/// slanted edges. Both slanted front edges bevelled 4: their setback lines
/// cross on the front face below its top, so the front keeps the triangle
/// below the crossing and the bevels meet in a ridge above it up to the
/// top. The tapered plate is convex, so the result is it cut by the two
/// bevels' planes: its volume and face count.
#[test]
fn bevels_crossing_on_a_face_at_an_angle_leave_it_the_part_below() {
    use ogeom_math::Vector;
    let mut points: Vec<Point> = [
        (0.0, 0.0, 0.0),
        (20.0, 0.0, 0.0),
        (20.0, 10.0, 0.0),
        (0.0, 10.0, 0.0),
        (5.0, 0.0, 4.0),
        (15.0, 0.0, 4.0),
        (15.0, 10.0, 4.0),
        (5.0, 10.0, 4.0),
    ]
    .iter()
    .map(|&(x, y, z)| Point::new(x, y, z))
    .collect();
    let rings: Vec<Vec<usize>> = vec![
        vec![3, 2, 1, 0],
        vec![4, 5, 6, 7],
        vec![0, 1, 5, 4],
        vec![2, 3, 7, 6],
        vec![3, 0, 4, 7],
        vec![1, 2, 6, 5],
    ];
    let plane_of = |ring: &[usize], points: &[Point]| {
        let (a, b, c) = (points[ring[0]], points[ring[1]], points[ring[2]]);
        let n = (b - a).cross(c - b);
        let n = n / n.magnitude();
        (n, n.dot(a.to_vector()))
    };
    let mut planes: Vec<(Vector, f64)> = rings.iter().map(|r| plane_of(r, &points)).collect();
    let d = 4.0;
    let (front, left, right) = (planes[2].0, planes[4].0, planes[5].0);
    let along = |a: usize, b: usize, points: &[Point]| {
        let u = points[b] - points[a];
        u / u.magnitude()
    };
    planes.push(bevel_plane(
        points[0].to_vector(),
        along(0, 4, &points),
        (front, d),
        (left, d),
    ));
    planes.push(bevel_plane(
        points[1].to_vector(),
        along(1, 5, &points),
        (front, d),
        (right, d),
    ));
    let (want, want_faces) = convex_polytope(&planes);
    let mut m = Model::new();
    let s = ogeom_algo::make_faceted_solid(&mut m, &points, &rings, &[], T)
        .unwrap()
        .0
        .shape;
    points.clear();
    let specs: Vec<(Shape, Chamfer)> = explore_unique(&m, &s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            let (a, b) = ogeom_algo::edge_vertices(&m, e).unwrap().unwrap();
            let pa = m.node(&a).unwrap().data().as_vertex().unwrap().point;
            let pb = m.node(&b).unwrap().data().as_vertex().unwrap().point;
            pa.y.max(pb.y) < 1e-9 && (pa.z - pb.z).abs() > 1.0
        })
        .map(|e| (e, Chamfer::Symmetric(d)))
        .collect();
    assert_eq!(specs.len(), 2);
    let built = specs
        .iter()
        .fold(ogeom_fillet::BlendRequest::new(), |r, (e, s)| {
            r.edge(e.clone(), s.clone())
        })
        .build(&mut m, &s, T)
        .unwrap();
    let found = ogeom_algo::check(&m, &built.shape, T).unwrap();
    assert!(found.is_valid(), "{:?}", found.problems);
    assert!(!folded(&m, &built.shape), "folded");
    let got = volume(&m, &built.shape);
    assert!(
        (got - want).abs() <= 1e-9 * want,
        "volume {got} against {want}"
    );
    let faces = explore_unique(&m, &built.shape, ShapeType::Face)
        .unwrap()
        .len();
    assert_eq!(faces, want_faces, "faces");
}

/// A slab: the polygon `outline` in (x, y), wound counter-clockwise seen
/// from +z, from z = 0 to z = `height`.
fn slab(m: &mut Model, outline: &[(f64, f64)], height: f64) -> Shape {
    let n = outline.len();
    let mut points: Vec<Point> = outline
        .iter()
        .map(|&(x, y)| Point::new(x, y, 0.0))
        .collect();
    points.extend(outline.iter().map(|&(x, y)| Point::new(x, y, height)));
    let mut rings: Vec<Vec<usize>> = vec![(0..n).rev().collect(), (n..2 * n).collect()];
    for i in 0..n {
        let j = (i + 1) % n;
        rings.push(vec![i, j, n + j, n + i]);
    }
    ogeom_algo::make_faceted_solid(m, &points, &rings, &[], T)
        .unwrap()
        .0
        .shape
}

/// A web's section once both its top edges are bevelled past half its
/// width: `(u, z)` with `u` across the web from its outer face, the web
/// `w` wide and `t` thick, each bevel `d` on both its faces, meeting in a
/// ridge at mid-web. Its area and its first moment about `u = 0`.
fn ridged_web(w: f64, t: f64, d: f64) -> (f64, f64) {
    assert!(
        2.0 * d > w && d < t,
        "the bevels meet above the web's sides"
    );
    let ring = [
        (0.0, 0.0),
        (w, 0.0),
        (w, t - d),
        (w / 2.0, t - d + w / 2.0),
        (0.0, t - d),
    ];
    let (mut area, mut moment) = (0.0, 0.0);
    for k in 0..ring.len() {
        let (a, b) = (ring[k], ring[(k + 1) % ring.len()]);
        let cross = a.0 * b.1 - b.0 * a.1;
        area += cross / 2.0;
        moment += (a.0 + b.0) * cross / 6.0;
    }
    (area, moment)
}

/// The top edges of `s` at height `top`, each bevelled `d`.
fn top_edges(m: &Model, s: &Shape, top: f64, d: f64) -> Vec<(Shape, Chamfer)> {
    explore_unique(m, s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            let (a, b) = ogeom_algo::edge_vertices(m, e).unwrap().unwrap();
            [a, b].iter().all(|v| {
                let p = m.node(v).unwrap().data().as_vertex().unwrap().point;
                (p.z - top).abs() < 1e-9
            })
        })
        .map(|e| (e, Chamfer::Symmetric(d)))
        .collect()
}

/// A frame 24 by 16 by 4, its 18 by 10 hole leaving webs 3 wide all
/// round, its top edges outside and in the hole bevelled 2: past half the
/// web, so the bevels consume the holed top face and meet in a ridge. At
/// each corner the outer corner and the hole's stand on one diagonal, so
/// the frame is four webs mitred there, each the ridged section swept
/// along its length: a web `L` long outside is `L - 2u` long at `u` in,
/// and holds `A L - 2 ∫u dA`.
#[test]
fn a_frame_bevelled_past_half_its_webs_meets_in_a_mitred_ridge() {
    let (w, t, d) = (3.0, 4.0, 2.0);
    let (area, moment) = ridged_web(w, t, d);
    let want = 2.0 * (area * 24.0 - 2.0 * moment) + 2.0 * (area * 16.0 - 2.0 * moment);
    let mut first: Option<Vec<[u64; 3]>> = None;
    for seed in 0..3_u64 {
        let mut m = Model::new();
        let outer = block(&mut m, (0.0, 0.0, 0.0), (24.0, 16.0, t));
        let hole = block(&mut m, (w, w, -1.0), (18.0, 10.0, t + 2.0));
        let s = ogeom_bool::cut(&mut m, &outer, &hole, T).unwrap().shape;
        let top = explore_unique(&m, &s, ShapeType::Face)
            .unwrap()
            .into_iter()
            .find(|f| ogeom_algo::face_normal(&m, f, T).unwrap().1.z > 0.5)
            .unwrap();
        assert_eq!(
            m.children_of(&top).unwrap().len(),
            2,
            "the top holds the hole"
        );
        let specs = top_edges(&m, &s, t, d);
        assert_eq!(specs.len(), 8);
        let specs: Vec<(Shape, Chamfer)> = shuffled(specs.len(), seed)
            .iter()
            .map(|i| specs[*i].clone())
            .collect();
        let built = specs
            .iter()
            .fold(ogeom_fillet::BlendRequest::new(), |r, (e, s)| {
                r.edge(e.clone(), s.clone())
            })
            .build(&mut m, &s, T)
            .unwrap();
        let found = ogeom_algo::check(&m, &built.shape, T).unwrap();
        assert!(found.is_valid(), "{:?}", found.problems);
        assert!(!folded(&m, &built.shape), "folded");
        let got = volume(&m, &built.shape);
        assert!(
            (got - want).abs() <= 1e-9 * want,
            "volume {got} against {want}"
        );
        // The bottom, the eight walls and the eight bevels.
        let faces = explore_unique(&m, &built.shape, ShapeType::Face)
            .unwrap()
            .len();
        assert_eq!(faces, 17, "faces");
        assert!(built.history.is_deleted(&top), "the top face left");
        for (e, _) in &specs {
            assert_eq!(
                built.history.generated(e).len(),
                1,
                "an edge without its bevel"
            );
        }
        let k = key(&m, &built.shape).1;
        match &first {
            None => first = Some(k),
            Some(held) => assert!(*held == k, "order {seed} differs"),
        }
    }
}

/// An L-shaped slab 4 thick, legs 20 long and 3 wide, its long top edges
/// bevelled 2 on both sides of each leg, its two end edges left sharp: the
/// bevels consume the top face, reflex corner and all, and meet in a
/// ridge that turns on the diagonal through the outline's corner and its
/// reflex corner. Each leg is the ridged section swept from that diagonal
/// to its square end: `20 - u` long at `u` in from its outer side.
#[test]
fn an_l_slab_bevelled_past_half_its_legs_turns_its_ridge_at_the_reflex_corner() {
    let (w, t, d) = (3.0, 4.0, 2.0);
    let (area, moment) = ridged_web(w, t, d);
    let want = 2.0 * (area * 20.0 - moment);
    let outline = [
        (0.0, 0.0),
        (20.0, 0.0),
        (20.0, w),
        (w, w),
        (w, 20.0),
        (0.0, 20.0),
    ];
    let mut first: Option<Vec<[u64; 3]>> = None;
    for seed in 0..3_u64 {
        let mut m = Model::new();
        let s = slab(&mut m, &outline, t);
        let top = explore_unique(&m, &s, ShapeType::Face)
            .unwrap()
            .into_iter()
            .find(|f| ogeom_algo::face_normal(&m, f, T).unwrap().1.z > 0.5)
            .unwrap();
        let specs: Vec<(Shape, Chamfer)> = top_edges(&m, &s, t, d)
            .into_iter()
            .filter(|(e, _)| {
                let (a, b) = ogeom_algo::edge_vertices(&m, e).unwrap().unwrap();
                let point = |v: &Shape| m.node(v).unwrap().data().as_vertex().unwrap().point;
                let (p, q) = (point(&a), point(&b));
                // Not an end: the ends lie at x = 20 or y = 20.
                !((p.x - 20.0).abs() < 1e-9 && (q.x - 20.0).abs() < 1e-9
                    || (p.y - 20.0).abs() < 1e-9 && (q.y - 20.0).abs() < 1e-9)
            })
            .collect();
        assert_eq!(specs.len(), 4);
        let specs: Vec<(Shape, Chamfer)> = shuffled(specs.len(), seed)
            .iter()
            .map(|i| specs[*i].clone())
            .collect();
        let built = specs
            .iter()
            .fold(ogeom_fillet::BlendRequest::new(), |r, (e, s)| {
                r.edge(e.clone(), s.clone())
            })
            .build(&mut m, &s, T)
            .unwrap();
        let found = ogeom_algo::check(&m, &built.shape, T).unwrap();
        assert!(found.is_valid(), "{:?}", found.problems);
        assert!(!folded(&m, &built.shape), "folded");
        let got = volume(&m, &built.shape);
        assert!(
            (got - want).abs() <= 1e-9 * want,
            "volume {got} against {want}"
        );
        // The bottom, the six sides and the four bevels.
        let faces = explore_unique(&m, &built.shape, ShapeType::Face)
            .unwrap()
            .len();
        assert_eq!(faces, 11, "faces");
        assert!(built.history.is_deleted(&top), "the top face left");
        let k = key(&m, &built.shape).1;
        match &first {
            None => first = Some(k),
            Some(held) => assert!(*held == k, "order {seed} differs"),
        }
    }
}

/// Where three planes meet.
fn meet(
    (a, da): (ogeom_math::Vector, f64),
    (b, db): (ogeom_math::Vector, f64),
    (c, dc): (ogeom_math::Vector, f64),
) -> ogeom_math::Vector {
    (b.cross(c) * da + c.cross(a) * db + a.cross(b) * dc) / a.dot(b.cross(c))
}

/// The pyramid over the quadrilateral `base` (counter-clockwise seen from
/// above, on z = 0) up to `apex`, its four slant edges bevelled `d`, where
/// the apex's four corners (each where a face's two bevels' contacts
/// cross) lie off one plane, so no facet closes the apex. It closes on the
/// bilinear patch through them, its sides the bevels' ends: valid,
/// nothing folded, a face for each face, bevel and the patch, one of them
/// a B-spline, the apex generating the patch. The bilinear patch through a
/// tetrahedron's four corners halves it, so the solid holds the corner
/// closed by the two triangles that keep it convex (the polytope of the
/// faces', the bevels' and those triangles' planes) less half the
/// tetrahedron of the corners. The solid's centroid, returned.
fn chamfered_apex(
    base: [ogeom_math::Vector; 4],
    apex: ogeom_math::Vector,
    d: f64,
) -> ogeom_math::Point {
    use ogeom_math::Vector;
    let h = apex.z;
    let centre = (base.iter().fold(apex, |s, p| s + *p)) / 5.0;
    // Side `k` through base corners `k` and `k + 1` and the apex.
    let side = |k: usize| {
        let (p, q) = (base[k], base[(k + 1) % 4]);
        let mut n = (q - p).cross(apex - p);
        n = n / n.magnitude();
        if n.dot(p - centre) < 0.0 {
            n = -n;
        }
        (n, n.dot(p))
    };
    // Slant edge `k`, from the apex to base corner `k`, between sides
    // `k - 1` and `k`.
    let bevel = |k: usize| {
        let u = base[k] - apex;
        bevel_plane(
            apex,
            u / u.magnitude(),
            (side((k + 3) % 4).0, d),
            (side(k).0, d),
        )
    };
    let mut planes: Vec<(Vector, f64)> = vec![(Vector::new(0.0, 0.0, -1.0), 0.0)];
    planes.extend((0..4).map(side));
    planes.extend((0..4).map(bevel));
    let corners: Vec<Vector> = (0..4)
        .map(|k| meet(side(k), bevel(k), bevel((k + 1) % 4)))
        .collect();
    let low = corners.iter().map(|c| c.z).fold(f64::INFINITY, f64::min);
    let high = corners
        .iter()
        .map(|c| c.z)
        .fold(f64::NEG_INFINITY, f64::max);
    assert!(
        high - low > 1e-3,
        "the corners lie off one plane: {corners:?}"
    );
    // Closed by the triangles on either diagonal, each facing away from
    // the solid: the convex closure holds more.
    let outward = |p: Vector, q: Vector, r: Vector| {
        let mut n = (q - p).cross(r - p);
        n = n / n.magnitude();
        if n.dot(p - centre) < 0.0 {
            n = -n;
        }
        (n, n.dot(p))
    };
    let closed = |i: usize| {
        let c = |k: usize| corners[(i + k) % 4];
        let mut with = planes.clone();
        with.push(outward(c(0), c(1), c(2)));
        with.push(outward(c(0), c(2), c(3)));
        convex_polytope(&with).0
    };
    let convex = closed(0).max(closed(1));
    let tetra = (corners[1] - corners[0])
        .dot((corners[2] - corners[0]).cross(corners[3] - corners[0]))
        .abs()
        / 6.0;
    let want = convex - tetra / 2.0;

    let mut m = Model::new();
    let points: Vec<Point> = base
        .iter()
        .chain([&apex])
        .map(|v| Point::new(v.x, v.y, v.z))
        .collect();
    let rings = vec![
        vec![0, 3, 2, 1],
        vec![0, 1, 4],
        vec![1, 2, 4],
        vec![2, 3, 4],
        vec![3, 0, 4],
    ];
    let s = ogeom_algo::make_polyhedron(&mut m, &points, &rings, T)
        .unwrap()
        .shape;
    let top = explore_unique(&m, &s, ShapeType::Vertex)
        .unwrap()
        .into_iter()
        .find(|v| (m.node(v).unwrap().data().as_vertex().unwrap().point.z - h).abs() < 1e-9)
        .unwrap();
    let specs: Vec<(Shape, Chamfer)> = explore_unique(&m, &s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            let (p, q) = ogeom_algo::edge_vertices(&m, e).unwrap().unwrap();
            p.is_same(&top) || q.is_same(&top)
        })
        .map(|e| (e, Chamfer::Symmetric(d)))
        .collect();
    assert_eq!(specs.len(), 4);
    let built = specs
        .iter()
        .fold(ogeom_fillet::BlendRequest::new(), |r, (e, s)| {
            r.edge(e.clone(), s.clone())
        })
        .build(&mut m, &s, T)
        .unwrap();
    let found = ogeom_algo::check(&m, &built.shape, T).unwrap();
    assert!(found.is_valid(), "{:?}", found.problems);
    assert!(!folded(&m, &built.shape), "folded");
    let faces = explore_unique(&m, &built.shape, ShapeType::Face).unwrap();
    assert_eq!(faces.len(), 10, "faces");
    let patches = faces
        .iter()
        .filter(|f| {
            let data = m.node(f).unwrap().data().as_face().unwrap();
            matches!(
                m.geometry().surface(data.surface),
                Some(ogeom_geom::SurfaceGeometry::BSpline(_))
            )
        })
        .count();
    assert_eq!(patches, 1, "one patch");
    assert_eq!(built.history.generated(&top).len(), 1, "the apex's patch");
    let fine = ogeom_mesh::Deflection {
        chord: 1e-5,
        ..ogeom_mesh::Deflection::default()
    };
    let props = ogeom_algo::volume_properties(&m, &built.shape, fine, T).unwrap();
    assert!(
        (props.mass - want).abs() <= 1e-7 * want,
        "volume {} against {want}",
        props.mass
    );
    props.centre
}

/// The pyramid over the rectangle 8 by 6, height 4, its slant edges
/// bevelled 1/2 ([`chamfered_apex`]): the long faces' corners and the
/// short faces' stand at two heights. It keeps the pyramid's two mirrors:
/// its centroid stands on the axis.
#[test]
fn a_rectangular_pyramid_s_apex_chamfered_closes_on_one_patch() {
    use ogeom_math::Vector;
    let (a, b) = (4.0, 3.0);
    let base = [
        Vector::new(-a, -b, 0.0),
        Vector::new(a, -b, 0.0),
        Vector::new(a, b, 0.0),
        Vector::new(-a, b, 0.0),
    ];
    let centre = chamfered_apex(base, Vector::new(0.0, 0.0, 4.0), 0.5);
    assert!(centre.x.abs() < 1e-6 && centre.y.abs() < 1e-6, "{centre:?}");
}

/// The pyramid over the square 20 by 20 with its apex moved off the middle
/// to (5, 8, 12), its slant edges bevelled 2 ([`chamfered_apex`]): no two
/// of the apex's corners mirror each other.
#[test]
fn a_leaning_pyramid_s_apex_chamfered_closes_on_one_patch() {
    use ogeom_math::Vector;
    let base = [
        Vector::new(0.0, 0.0, 0.0),
        Vector::new(20.0, 0.0, 0.0),
        Vector::new(20.0, 20.0, 0.0),
        Vector::new(0.0, 20.0, 0.0),
    ];
    chamfered_apex(base, Vector::new(5.0, 8.0, 12.0), 2.0);
}

/// The volume of the pyramid over the polygon `base` (counter-clockwise
/// seen from above, on z = 0) up to `apex`, its slant edges bevelled `d`
/// and the apex closed by the corners' Wachspress blend over the regular
/// polygon of as many corners: by the divergence theorem about the solid's
/// middle, each planar face's polygon from the planes meeting at its
/// corners, the patch's part summed over `grid` by `grid` cells of each of
/// its sectors.
fn wachspress_apex_volume(
    base: &[ogeom_math::Vector],
    apex: ogeom_math::Vector,
    d: f64,
    grid: usize,
) -> f64 {
    use ogeom_math::Vector;
    let n = base.len();
    #[expect(clippy::cast_precision_loss, reason = "a handful of corners")]
    let centre = base.iter().fold(apex, |s, p| s + *p) / (n + 1) as f64;
    let side = |k: usize| {
        let (p, q) = (base[k], base[(k + 1) % n]);
        let mut m = (q - p).cross(apex - p);
        m = m / m.magnitude();
        if m.dot(p - centre) < 0.0 {
            m = -m;
        }
        (m, m.dot(p))
    };
    let bevel = |k: usize| {
        let u = base[k] - apex;
        bevel_plane(
            apex,
            u / u.magnitude(),
            (side((k + n - 1) % n).0, d),
            (side(k).0, d),
        )
    };
    let floor = (Vector::new(0.0, 0.0, -1.0), 0.0);
    let corner = |k: usize| meet(side(k), bevel(k), bevel((k + 1) % n));
    let low = |k: usize| meet(floor, side(k), bevel(k));
    let high = |k: usize| meet(floor, side(k), bevel((k + 1) % n));
    // A polygon's share, turned to face away from the middle.
    let share = |ring: Vec<Vector>| {
        let mut newell = Vector::ZERO;
        let mut mid = Vector::ZERO;
        for k in 0..ring.len() {
            newell += ring[k].cross(ring[(k + 1) % ring.len()]);
            mid += ring[k];
        }
        #[expect(clippy::cast_precision_loss, reason = "a few corners")]
        let mid = mid / ring.len() as f64;
        let sign = if newell.dot(mid - centre) < 0.0 {
            -1.0
        } else {
            1.0
        };
        let mut sum = 0.0;
        for k in 1..ring.len() - 1 {
            sum += (ring[0] - centre).dot((ring[k] - centre).cross(ring[k + 1] - centre));
        }
        sign * sum / 6.0
    };
    let mut volume = share((0..n).flat_map(|k| [low(k), high(k)]).collect());
    for k in 0..n {
        volume += share(vec![low(k), high(k), corner(k)]);
        volume += share(vec![
            high((k + n - 1) % n),
            low(k),
            corner(k),
            corner((k + n - 1) % n),
        ]);
    }
    // The patch: the corners blended by Wachspress's coordinates.
    #[expect(clippy::cast_precision_loss, reason = "a handful of corners")]
    let polygon: Vec<(f64, f64)> = (0..n)
        .map(|k| {
            let t = core::f64::consts::TAU * k as f64 / n as f64;
            (t.cos(), t.sin())
        })
        .collect();
    let corners: Vec<Vector> = (0..n).map(corner).collect();
    let patch = |x: (f64, f64)| -> Vector {
        let area = |j: usize| {
            let (a, b) = (polygon[j], polygon[(j + 1) % n]);
            ((a.0 - x.0) * (b.1 - x.1) - (a.1 - x.1) * (b.0 - x.0)).max(0.0)
        };
        let w: Vec<f64> = (0..n)
            .map(|i| {
                (0..n)
                    .filter(|j| *j != i && *j != (i + n - 1) % n)
                    .map(area)
                    .product()
            })
            .collect();
        let total: f64 = w.iter().sum();
        corners
            .iter()
            .zip(&w)
            .fold(Vector::ZERO, |s, (c, wi)| s + *c * (wi / total))
    };
    let mut cells = 0.0;
    #[expect(clippy::cast_precision_loss, reason = "a fine grid")]
    let g = grid as f64;
    for k in 0..n {
        let (a, b) = (polygon[k], polygon[(k + 1) % n]);
        // The sector from the polygon's middle to side `k`, in barycentric
        // cells: `x = (i a + j b) / grid` over the triangle.
        let at = |i: usize, j: usize| {
            #[expect(clippy::cast_precision_loss, reason = "a fine grid")]
            let (s, t) = (i as f64 / g, j as f64 / g);
            patch((s * a.0 + t * b.0, s * a.1 + t * b.1))
        };
        for i in 0..grid {
            for j in 0..grid - i {
                let tri = |p: Vector, q: Vector, r: Vector| {
                    (p - centre).dot((q - centre).cross(r - centre)) / 6.0
                };
                cells += tri(at(i, j), at(i + 1, j), at(i, j + 1));
                if i + j + 1 < grid {
                    cells += tri(at(i + 1, j), at(i + 1, j + 1), at(i, j + 1));
                }
            }
        }
    }
    // The patch faces away from the base, toward the apex.
    let up = (patch((0.0, 0.0)) - centre).dot(apex - centre);
    volume
        + if up * cells < 0.0 {
            -cells.abs()
        } else {
            cells.abs()
        }
}

/// [`wachspress_apex_volume`] on a square's corners is the bilinear
/// patch's, so it agrees with [`chamfered_apex`]'s exact oracle on the
/// rectangular pyramid; the oracle checked, the pyramid over an uneven
/// pentagon with its apex off the middle, its five slant edges bevelled
/// 1/2, closes on the five corners' patch, a face on each side's sector:
/// valid, nothing folded, a face for each face and bevel and five for the
/// patch, all five B-splines generated by the apex, the volume the
/// oracle's.
#[test]
fn a_pentagonal_pyramid_s_apex_chamfered_closes_on_one_patch_of_five_sectors() {
    use ogeom_math::Vector;
    // The oracle against the exact one, on four corners.
    let rectangle = [
        Vector::new(-4.0, -3.0, 0.0),
        Vector::new(4.0, -3.0, 0.0),
        Vector::new(4.0, 3.0, 0.0),
        Vector::new(-4.0, 3.0, 0.0),
    ];
    let exact = {
        let mut m = Model::new();
        let _ = chamfered_apex(rectangle, Vector::new(0.0, 0.0, 4.0), 0.5);
        let points: Vec<Point> = rectangle
            .iter()
            .chain([&Vector::new(0.0, 0.0, 4.0)])
            .map(|v| Point::new(v.x, v.y, v.z))
            .collect();
        let rings = vec![
            vec![0, 3, 2, 1],
            vec![0, 1, 4],
            vec![1, 2, 4],
            vec![2, 3, 4],
            vec![3, 0, 4],
        ];
        let s = ogeom_algo::make_polyhedron(&mut m, &points, &rings, T)
            .unwrap()
            .shape;
        let specs: Vec<(Shape, Chamfer)> = explore_unique(&m, &s, ShapeType::Edge)
            .unwrap()
            .into_iter()
            .filter(|e| {
                let (p, q) = ogeom_algo::edge_vertices(&m, e).unwrap().unwrap();
                let z = |v: &Shape| m.node(v).unwrap().data().as_vertex().unwrap().point.z;
                z(&p) > 1.0 || z(&q) > 1.0
            })
            .map(|e| (e, Chamfer::Symmetric(0.5)))
            .collect();
        let built = specs
            .iter()
            .fold(ogeom_fillet::BlendRequest::new(), |r, (e, s)| {
                r.edge(e.clone(), s.clone())
            })
            .build(&mut m, &s, T)
            .unwrap();
        volume(&m, &built.shape)
    };
    let oracle = wachspress_apex_volume(&rectangle, Vector::new(0.0, 0.0, 4.0), 0.5, 400);
    assert!(
        (oracle - exact).abs() <= 1e-7 * exact,
        "oracle {oracle} against {exact}"
    );

    let base = [
        Vector::new(-3.0, -2.0, 0.0),
        Vector::new(3.0, -2.0, 0.0),
        Vector::new(4.0, 1.5, 0.0),
        Vector::new(0.0, 4.0, 0.0),
        Vector::new(-4.0, 1.5, 0.0),
    ];
    let apex = Vector::new(0.5, 0.3, 5.0);
    let d = 0.5;
    let want = wachspress_apex_volume(&base, apex, d, 400);
    let mut m = Model::new();
    let points: Vec<Point> = base
        .iter()
        .chain([&apex])
        .map(|v| Point::new(v.x, v.y, v.z))
        .collect();
    let rings = vec![
        vec![0, 4, 3, 2, 1],
        vec![0, 1, 5],
        vec![1, 2, 5],
        vec![2, 3, 5],
        vec![3, 4, 5],
        vec![4, 0, 5],
    ];
    let s = ogeom_algo::make_polyhedron(&mut m, &points, &rings, T)
        .unwrap()
        .shape;
    let top = explore_unique(&m, &s, ShapeType::Vertex)
        .unwrap()
        .into_iter()
        .find(|v| (m.node(v).unwrap().data().as_vertex().unwrap().point.z - apex.z).abs() < 1e-9)
        .unwrap();
    let specs: Vec<(Shape, Chamfer)> = explore_unique(&m, &s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            let (p, q) = ogeom_algo::edge_vertices(&m, e).unwrap().unwrap();
            p.is_same(&top) || q.is_same(&top)
        })
        .map(|e| (e, Chamfer::Symmetric(d)))
        .collect();
    assert_eq!(specs.len(), 5);
    let built = specs
        .iter()
        .fold(ogeom_fillet::BlendRequest::new(), |r, (e, s)| {
            r.edge(e.clone(), s.clone())
        })
        .build(&mut m, &s, T)
        .unwrap();
    let found = ogeom_algo::check(&m, &built.shape, T).unwrap();
    assert!(found.is_valid(), "{:?}", found.problems);
    assert!(!folded(&m, &built.shape), "folded");
    let faces = explore_unique(&m, &built.shape, ShapeType::Face).unwrap();
    assert_eq!(faces.len(), 16, "faces");
    let splines: Vec<&Shape> = faces
        .iter()
        .filter(|f| {
            let data = m.node(f).unwrap().data().as_face().unwrap();
            matches!(
                m.geometry().surface(data.surface),
                Some(ogeom_geom::SurfaceGeometry::BSpline(_))
            )
        })
        .collect();
    assert_eq!(splines.len(), 5, "the patch's sectors");
    assert_eq!(built.history.generated(&top).len(), 5, "the apex's patch");
    let fine = ogeom_mesh::Deflection {
        chord: 1e-5,
        ..ogeom_mesh::Deflection::default()
    };
    let got = ogeom_algo::volume_properties(&m, &built.shape, fine, T)
        .unwrap()
        .mass;
    assert!(
        (got - want).abs() <= 1e-7 * want,
        "volume {got} against {want}"
    );
}

/// The prism of [`prism`]'s profile built as a sweep: the profile's face
/// in x = 0 swept by `make_prism`, unbaked, so its sides are the profile's
/// lines swept along x (flat faces on extrusion surfaces) and its far cap
/// is the near one placed.
fn swept_prism(m: &mut Model, profile: &[(f64, f64)], length: f64) -> Shape {
    let corners: Vec<Shape> = profile
        .iter()
        .map(|&(y, z)| ogeom_algo::make_vertex(m, Point::new(0.0, y, z)).shape)
        .collect();
    let n = corners.len();
    let edges: Vec<Shape> = (0..n)
        .map(|k| {
            let (p, q) = (profile[k], profile[(k + 1) % n]);
            let (a, b) = (Point::new(0.0, p.0, p.1), Point::new(0.0, q.0, q.1));
            let line = ogeom_geom::LineCurve::segment(a, b, T).unwrap();
            let range = ogeom_geom::Curve3d::domain(&line);
            ogeom_algo::make_edge_between(
                m,
                line.into(),
                range,
                &corners[k],
                &corners[(k + 1) % n],
                T,
            )
            .unwrap()
            .shape
        })
        .collect();
    let wire = ogeom_algo::make_wire(m, &edges, T).unwrap().shape;
    let plane = ogeom_geom::PlaneSurface::over(
        ogeom_math::Plane::through(Point::ORIGIN, ogeom_math::Direction::X),
        (-1000.0, 1000.0),
        (-1000.0, 1000.0),
    )
    .unwrap();
    let face = ogeom_algo::make_face(m, plane.into(), &[wire], T)
        .unwrap()
        .shape;
    ogeom_algo::make_prism(m, &face, ogeom_math::Vector::new(length, 0.0, 0.0), T)
        .unwrap()
        .shape
}

/// The corpus's parts built as unbaked sweeps, every edge chamfered:
/// valid, a face for every face, edge and vertex, the sections' closed
/// form, every edge of the sweep as named (the far cap's through its
/// placement) generating its bevel.
#[test]
fn a_swept_prism_with_its_far_cap_placed_chamfers_every_edge_exactly() {
    for (name, profile, length) in corpus() {
        let d = 1.0;
        let want = chamfered_prism_volume(&profile, length, d);
        let mut m = Model::new();
        let s = swept_prism(&mut m, &profile, length);
        let (f, e, v) = (
            explore_unique(&m, &s, ShapeType::Face).unwrap().len(),
            explore_unique(&m, &s, ShapeType::Edge).unwrap().len(),
            explore_unique(&m, &s, ShapeType::Vertex).unwrap().len(),
        );
        let specs = all_edges(&m, &s, d);
        let built = specs
            .iter()
            .fold(ogeom_fillet::BlendRequest::new(), |r, (e, s)| {
                r.edge(e.clone(), s.clone())
            })
            .build(&mut m, &s, T)
            .unwrap_or_else(|err| panic!("{name}: {err}"));
        let found = ogeom_algo::check(&m, &built.shape, T).unwrap();
        assert!(found.is_valid(), "{name}: {:?}", found.problems);
        assert!(!folded(&m, &built.shape), "{name}: folded");
        let faces = explore_unique(&m, &built.shape, ShapeType::Face)
            .unwrap()
            .len();
        assert_eq!(faces, f + e + v, "{name}: faces");
        let got = volume(&m, &built.shape);
        assert!(
            (got - want).abs() <= 1e-9 * want,
            "{name}: volume {got} against {want}"
        );
        for (edge, _) in &specs {
            assert_eq!(
                built.history.generated(edge).len(),
                1,
                "{name}: an edge without its bevel"
            );
        }
    }
}

/// A box's every edge chamfered with the mitre corner: at each corner the
/// three bevels run on to the point their planes share, so the box keeps,
/// past the facet chamfer's closed form, each corner's tetrahedron between
/// that point and the facet's three corners, `d³ / 12`; no corner has a
/// facet, a face for every face and edge of the box. The same solid to the
/// bit under three orders.
#[test]
fn a_box_mitred_on_every_edge_keeps_each_corner_s_tetrahedron() {
    let profile = vec![(0.0, 0.0), (40.0, 0.0), (40.0, 20.0), (0.0, 20.0)];
    for d in [0.5, 2.0] {
        let want = chamfered_prism_volume(&profile, 30.0, d) + 8.0 * d * d * d / 12.0;
        let mut first: Option<(u64, Vec<[u64; 3]>)> = None;
        for seed in 0..3_u64 {
            let mut m = Model::new();
            let s = prism(&mut m, &profile, 30.0);
            let specs = all_edges(&m, &s, d);
            let specs: Vec<(Shape, Chamfer)> = shuffled(specs.len(), seed)
                .iter()
                .map(|i| specs[*i].clone())
                .collect();
            let built = specs
                .iter()
                .fold(ogeom_fillet::BlendRequest::new(), |r, (e, s)| {
                    r.edge(e.clone(), s.clone())
                })
                .chamfer_corner(ChamferCorner::Point)
                .build(&mut m, &s, T)
                .unwrap();
            let found = ogeom_algo::check(&m, &built.shape, T).unwrap();
            assert!(found.is_valid(), "d {d}: {:?}", found.problems);
            assert!(!folded(&m, &built.shape), "d {d}: folded");
            let faces = explore_unique(&m, &built.shape, ShapeType::Face)
                .unwrap()
                .len();
            assert_eq!(faces, 6 + 12, "d {d}: faces");
            let got = volume(&m, &built.shape);
            assert!(
                (got - want).abs() <= 1e-9 * want,
                "d {d}: volume {got} against {want}"
            );
            let k = key(&m, &built.shape);
            match &first {
                None => first = Some(k),
                Some(held) => assert!(*held == k, "d {d}: order {seed} differs"),
            }
        }
    }
}

/// A compound of two solids apart, a box and an L prism, every edge
/// chamfered: each solid chamfered as it would be alone, the result a
/// compound of the two, valid, a face for every face, edge and vertex of
/// each, the two closed forms summed, every edge generating its bevel.
#[test]
fn a_compound_of_two_solids_chamfers_each_as_alone() {
    let parts = corpus();
    let (_, box_profile, box_length) = parts.iter().find(|p| p.0 == "box").unwrap().clone();
    let (_, l_profile, l_length) = parts.iter().find(|p| p.0 == "L").unwrap().clone();
    let d = 1.0;
    let want = chamfered_prism_volume(&box_profile, box_length, d)
        + chamfered_prism_volume(&l_profile, l_length, d);
    let mut m = Model::new();
    let a = prism(&mut m, &box_profile, box_length);
    // The L moved clear of the box, 100 up.
    let l: Vec<(f64, f64)> = l_profile.iter().map(|&(y, z)| (y, z + 100.0)).collect();
    let b = prism(&mut m, &l, l_length);
    let counts = |m: &Model, s: &Shape| {
        explore_unique(m, s, ShapeType::Face).unwrap().len()
            + explore_unique(m, s, ShapeType::Edge).unwrap().len()
            + explore_unique(m, s, ShapeType::Vertex).unwrap().len()
    };
    let expected_faces = counts(&m, &a) + counts(&m, &b);
    let compound = ogeom_algo::make_compound(&mut m, &[a, b]).unwrap().shape;
    let specs = all_edges(&m, &compound, d);
    let built = specs
        .iter()
        .fold(ogeom_fillet::BlendRequest::new(), |r, (e, s)| {
            r.edge(e.clone(), s.clone())
        })
        .build(&mut m, &compound, T)
        .unwrap();
    assert_eq!(
        m.kind_of(&built.shape).unwrap(),
        ShapeType::Compound,
        "a compound back"
    );
    let found = ogeom_algo::check(&m, &built.shape, T).unwrap();
    assert!(found.is_valid(), "{:?}", found.problems);
    assert!(!folded(&m, &built.shape), "folded");
    let faces = explore_unique(&m, &built.shape, ShapeType::Face)
        .unwrap()
        .len();
    assert_eq!(faces, expected_faces, "faces");
    let got = volume(&m, &built.shape);
    assert!(
        (got - want).abs() <= 1e-9 * want,
        "volume {got} against {want}"
    );
    for (edge, _) in &specs {
        assert_eq!(
            built.history.generated(edge).len(),
            1,
            "an edge without its bevel"
        );
    }
}

/// A box 30 by 40 by 20 holding a void 10 by 6 by 8 well inside it, cut by
/// the boolean (a solid of two shells), every edge of its outer shell
/// chamfered: the outer shell as the box alone, the void kept as it was.
/// Valid, two shells, a face for every face, edge and vertex of the box
/// and the void's six, the box's closed form less the void, every edge
/// generating its bevel.
#[test]
fn a_box_with_a_void_chamfers_its_outside_and_keeps_the_void() {
    let profile = vec![(0.0, 0.0), (40.0, 0.0), (40.0, 20.0), (0.0, 20.0)];
    let d = 1.0;
    let want = chamfered_prism_volume(&profile, 30.0, d) - 10.0 * 6.0 * 8.0;
    let mut m = Model::new();
    let outside = prism(&mut m, &profile, 30.0);
    let edges = explore_unique(&m, &outside, ShapeType::Edge).unwrap();
    let (f, e, v) = (
        explore_unique(&m, &outside, ShapeType::Face).unwrap().len(),
        edges.len(),
        explore_unique(&m, &outside, ShapeType::Vertex)
            .unwrap()
            .len(),
    );
    let void = block(&mut m, (10.0, 15.0, 7.0), (10.0, 6.0, 8.0));
    let s = ogeom_bool::cut(&mut m, &outside, &void, T).unwrap().shape;
    assert_eq!(m.children_of(&s).unwrap().len(), 2, "a solid of two shells");
    let outer_edges: Vec<Shape> = explore_unique(&m, &s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|edge| {
            let b = ogeom_algo::shape_bounds(&m, edge, T).unwrap();
            let (lo, hi) = (b.low().unwrap(), b.high().unwrap());
            // On the box's outside: some coordinate at its bounds.
            [lo.x, hi.x]
                .iter()
                .any(|x| x.abs() < 1e-6 || (x - 30.0).abs() < 1e-6)
                || [lo.y, hi.y]
                    .iter()
                    .any(|y| y.abs() < 1e-6 || (y - 40.0).abs() < 1e-6)
                || [lo.z, hi.z]
                    .iter()
                    .any(|z| z.abs() < 1e-6 || (z - 20.0).abs() < 1e-6)
        })
        .collect();
    assert_eq!(outer_edges.len(), e, "the box's own edges");
    let specs: Vec<(Shape, Chamfer)> = outer_edges
        .into_iter()
        .map(|edge| (edge, Chamfer::Symmetric(d)))
        .collect();
    let built = specs
        .iter()
        .fold(ogeom_fillet::BlendRequest::new(), |r, (e, s)| {
            r.edge(e.clone(), s.clone())
        })
        .build(&mut m, &s, T)
        .unwrap();
    let found = ogeom_algo::check(&m, &built.shape, T).unwrap();
    assert!(found.is_valid(), "{:?}", found.problems);
    assert_eq!(
        m.children_of(&built.shape).unwrap().len(),
        2,
        "the void kept"
    );
    let faces = explore_unique(&m, &built.shape, ShapeType::Face)
        .unwrap()
        .len();
    assert_eq!(faces, f + e + v + 6, "faces");
    let got = volume(&m, &built.shape);
    assert!(
        (got - want).abs() <= 1e-9 * want,
        "volume {got} against {want}"
    );
    for (edge, _) in &specs {
        assert_eq!(
            built.history.generated(edge).len(),
            1,
            "an edge without its bevel"
        );
    }
}

/// The bevel plane along an edge through `at` of unit direction `u`
/// between faces of outward normals `na` and `nb`, set back `d` square to
/// it in each, convex or concave: into each face from the edge goes under
/// the other face at a convex edge and over it at a concave one.
fn bevel_plane_either(
    at: ogeom_math::Vector,
    u: ogeom_math::Vector,
    na: ogeom_math::Vector,
    nb: ogeom_math::Vector,
    d: f64,
    convex: bool,
) -> (ogeom_math::Vector, f64) {
    let inward = |n: ogeom_math::Vector, other: ogeom_math::Vector| {
        let m = n.cross(u);
        let m = m / m.magnitude();
        if (m.dot(other) > 0.0) == convex {
            -m
        } else {
            m
        }
    };
    let (ca, cb) = (at + inward(na, nb) * d, at + inward(nb, na) * d);
    let n = u.cross(cb - ca);
    let n = n / n.magnitude();
    (n, n.dot(ca))
}

/// The mitre's volume for a prism of [`prism`]'s profile, every edge
/// chamfered `d`: the facet chamfer's closed form with, at each vertex,
/// the tetrahedron between the point the three bevel planes share and the
/// facet's three corners (each where a face's plane meets its two bevels),
/// counted in where that point stands past the facet, away from the solid,
/// and out where it stands within.
fn mitred_prism_volume(profile: &[(f64, f64)], length: f64, d: f64) -> f64 {
    use ogeom_math::Vector;
    let n = profile.len();
    let point = |k: usize, x: f64| Vector::new(x, profile[k % n].0, profile[k % n].1);
    let side = |k: usize| {
        let (a, b) = (profile[k % n], profile[(k + 1) % n]);
        let e = Vector::new(0.0, b.0 - a.0, b.1 - a.1);
        let m = Vector::new(0.0, e.z, -e.y);
        m / m.magnitude()
    };
    let unit = |w: Vector| w / w.magnitude();
    let mut extra = 0.0;
    for k in 0..n {
        let (prev, next) = (side(k + n - 1), side(k));
        let (a, b, c) = (profile[(k + n - 1) % n], profile[k], profile[(k + 1) % n]);
        let turn = (b.0 - a.0) * (c.1 - b.1) - (b.1 - a.1) * (c.0 - b.0);
        let convex_corner = turn > 0.0;
        for (x, cap) in [
            (0.0, Vector::new(-1.0, 0.0, 0.0)),
            (length, Vector::new(1.0, 0.0, 0.0)),
        ] {
            let v = point(k, x);
            let along_prev = unit(point(k + n - 1, x) - v);
            let along_next = unit(point(k + 1, x) - v);
            let bevel_prev = bevel_plane_either(v, along_prev, cap, prev, d, true);
            let bevel_next = bevel_plane_either(v, along_next, cap, next, d, true);
            let bevel_long = bevel_plane_either(v, Vector::X, prev, next, d, convex_corner);
            let plane = |nrm: Vector| (nrm, nrm.dot(v));
            let c_cap = meet(plane(cap), bevel_prev, bevel_next);
            let c_prev = meet(plane(prev), bevel_prev, bevel_long);
            let c_next = meet(plane(next), bevel_next, bevel_long);
            let tip = meet(bevel_prev, bevel_next, bevel_long);
            let mut normal = (c_prev - c_cap).cross(c_next - c_cap);
            if normal.dot(cap + prev + next) < 0.0 {
                normal = -normal;
            }
            extra += (tip - c_cap).dot(normal) / 6.0;
        }
    }
    chamfered_prism_volume(profile, length, d) + extra
}

/// Every edge of every part of the corpus chamfered with the mitre
/// corner, convex, concave and mixed vertices alike: at each the bevels run
/// on to the point their three planes share, so no corner has a facet.
/// Valid, nothing folded, a face for every face and edge of the part, the
/// volume [`mitred_prism_volume`]'s.
#[test]
fn every_edge_of_a_prismatic_part_mitres_to_its_bevels_shared_points() {
    for (name, profile, length) in corpus() {
        let d = 1.0;
        let want = mitred_prism_volume(&profile, length, d);
        let mut m = Model::new();
        let s = prism(&mut m, &profile, length);
        let (f, e) = (
            explore_unique(&m, &s, ShapeType::Face).unwrap().len(),
            explore_unique(&m, &s, ShapeType::Edge).unwrap().len(),
        );
        let specs = all_edges(&m, &s, d);
        let built = specs
            .iter()
            .fold(ogeom_fillet::BlendRequest::new(), |r, (e, s)| {
                r.edge(e.clone(), s.clone())
            })
            .chamfer_corner(ChamferCorner::Point)
            .build(&mut m, &s, T)
            .unwrap_or_else(|err| panic!("{name}: {err}"));
        let found = ogeom_algo::check(&m, &built.shape, T).unwrap();
        assert!(found.is_valid(), "{name}: {:?}", found.problems);
        assert!(!folded(&m, &built.shape), "{name}: folded");
        let faces = explore_unique(&m, &built.shape, ShapeType::Face)
            .unwrap()
            .len();
        assert_eq!(faces, f + e, "{name}: faces");
        let got = volume(&m, &built.shape);
        assert!(
            (got - want).abs() <= 1e-9 * want,
            "{name}: volume {got} against {want}"
        );
    }
}

/// [`a_box_with_a_void_chamfers_its_outside_and_keeps_the_void`]'s box and
/// void, the void's twelve edges chamfered 1 (concave in the solid: each
/// bevel fills a wedge of the cavity), then every edge of both: the void
/// comes out as the void block chamfered alone, its every corner a facet,
/// and the solid is the box (or the chamfered box) less it. Valid, two
/// shells, every edge generating its bevel.
#[test]
fn a_void_s_own_edges_chamfer_as_the_void_block_would_alone() {
    let profile = vec![(0.0, 0.0), (40.0, 0.0), (40.0, 20.0), (0.0, 20.0)];
    let void_profile = vec![(15.0, 7.0), (21.0, 7.0), (21.0, 15.0), (15.0, 15.0)];
    let d = 1.0;
    let void_chamfered = chamfered_prism_volume(&void_profile, 10.0, d);
    for outer_too in [false, true] {
        let outside = if outer_too {
            chamfered_prism_volume(&profile, 30.0, d)
        } else {
            30.0 * 40.0 * 20.0
        };
        let want = outside - void_chamfered;
        let mut m = Model::new();
        let solid = prism(&mut m, &profile, 30.0);
        let void = block(&mut m, (10.0, 15.0, 7.0), (10.0, 6.0, 8.0));
        let s = ogeom_bool::cut(&mut m, &solid, &void, T).unwrap().shape;
        let on_void = |m: &Model, e: &Shape| {
            let b = ogeom_algo::shape_bounds(m, e, T).unwrap();
            let (lo, hi) = (b.low().unwrap(), b.high().unwrap());
            lo.x > 9.0 && hi.x < 21.0 && lo.y > 14.0 && hi.y < 22.0 && lo.z > 6.0 && hi.z < 16.0
        };
        let specs: Vec<(Shape, Chamfer)> = explore_unique(&m, &s, ShapeType::Edge)
            .unwrap()
            .into_iter()
            .filter(|e| outer_too || on_void(&m, e))
            .map(|e| (e, Chamfer::Symmetric(d)))
            .collect();
        assert_eq!(specs.len(), if outer_too { 24 } else { 12 });
        let built = specs
            .iter()
            .fold(ogeom_fillet::BlendRequest::new(), |r, (e, s)| {
                r.edge(e.clone(), s.clone())
            })
            .build(&mut m, &s, T)
            .unwrap();
        let found = ogeom_algo::check(&m, &built.shape, T).unwrap();
        assert!(found.is_valid(), "{outer_too}: {:?}", found.problems);
        assert_eq!(
            m.children_of(&built.shape).unwrap().len(),
            2,
            "the void kept"
        );
        let got = volume(&m, &built.shape);
        assert!(
            (got - want).abs() <= 1e-9 * want,
            "{outer_too}: volume {got} against {want}"
        );
        for (edge, _) in &specs {
            assert_eq!(
                built.history.generated(edge).len(),
                1,
                "an edge without its bevel"
            );
        }
    }
}

/// The pyramid over the square 20 by 20 with its apex moved off the middle
/// to (5, 8, 12), its four slant edges bevelled 2 and mitred: no point lies
/// on all four bevels' planes, so each bevel runs on until the others cut
/// it, as the pyramid cut by each of their planes is. The result is the
/// polytope of the base's, the sides' and the bevels' planes, its volume
/// and its face count, in both orders; the apex generates nothing.
#[test]
fn a_leaning_pyramid_s_apex_mitres_where_its_four_bevels_share_no_point() {
    use ogeom_math::Vector;
    let d = 2.0;
    let base = [
        Vector::new(0.0, 0.0, 0.0),
        Vector::new(20.0, 0.0, 0.0),
        Vector::new(20.0, 20.0, 0.0),
        Vector::new(0.0, 20.0, 0.0),
    ];
    let apex = Vector::new(5.0, 8.0, 12.0);
    let centre = (base.iter().fold(apex, |s, p| s + *p)) / 5.0;
    let side = |k: usize| {
        let (p, q) = (base[k], base[(k + 1) % 4]);
        let mut n = (q - p).cross(apex - p);
        n = n / n.magnitude();
        if n.dot(p - centre) < 0.0 {
            n = -n;
        }
        (n, n.dot(p))
    };
    let bevel = |k: usize| {
        let u = base[k] - apex;
        bevel_plane(
            apex,
            u / u.magnitude(),
            (side((k + 3) % 4).0, d),
            (side(k).0, d),
        )
    };
    let mut planes: Vec<(Vector, f64)> = vec![(Vector::new(0.0, 0.0, -1.0), 0.0)];
    planes.extend((0..4).map(side));
    planes.extend((0..4).map(bevel));
    let x = meet(bevel(0), bevel(1), bevel(2));
    let (n, o) = bevel(3);
    assert!(
        (n.dot(x) - o).abs() > 1e-3,
        "the four bevels share no point"
    );
    let (want, faces) = convex_polytope(&planes);

    let mut m = Model::new();
    let points: Vec<Point> = base
        .iter()
        .chain([&apex])
        .map(|v| Point::new(v.x, v.y, v.z))
        .collect();
    let rings = vec![
        vec![0, 3, 2, 1],
        vec![0, 1, 4],
        vec![1, 2, 4],
        vec![2, 3, 4],
        vec![3, 0, 4],
    ];
    let s = ogeom_algo::make_polyhedron(&mut m, &points, &rings, T)
        .unwrap()
        .shape;
    let top = explore_unique(&m, &s, ShapeType::Vertex)
        .unwrap()
        .into_iter()
        .find(|v| (m.node(v).unwrap().data().as_vertex().unwrap().point.z - 12.0).abs() < 1e-9)
        .unwrap();
    let specs: Vec<(Shape, Chamfer)> = explore_unique(&m, &s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            let (p, q) = ogeom_algo::edge_vertices(&m, e).unwrap().unwrap();
            p.is_same(&top) || q.is_same(&top)
        })
        .map(|e| (e, Chamfer::Symmetric(d)))
        .collect();
    assert_eq!(specs.len(), 4);
    let back: Vec<(Shape, Chamfer)> = specs.iter().rev().cloned().collect();
    for asked in [&specs, &back] {
        let built = asked
            .iter()
            .fold(ogeom_fillet::BlendRequest::new(), |r, (e, s)| {
                r.edge(e.clone(), s.clone())
            })
            .chamfer_corner(ChamferCorner::Point)
            .build(&mut m, &s, T)
            .unwrap();
        let found = ogeom_algo::check(&m, &built.shape, T).unwrap();
        assert!(found.is_valid(), "{:?}", found.problems);
        assert!(!folded(&m, &built.shape), "folded");
        assert_eq!(
            explore_unique(&m, &built.shape, ShapeType::Face)
                .unwrap()
                .len(),
            faces,
            "faces"
        );
        assert!(built.history.generated(&top).is_empty(), "a facet");
        let got = volume(&m, &built.shape);
        assert!(
            (got - want).abs() <= 1e-9 * want,
            "volume {got} against {want}"
        );
    }
}

/// A square pyramid (base 20 by 20, apex 12 over its middle), three of its
/// slant edges bevelled 2, 1.5 and 1 and the fourth left sharp, with, where
/// `drilled`, a pocket of radius 1 and depth 1 in its base, so that it has
/// a curved face. The sharp edge's two faces end at different points on it,
/// one where each of its neighbours' bevels sets it back, and the four
/// corners round the apex leave one plane: the apex closes on the bilinear
/// patch through them, its side along the sharp edge the piece of that
/// edge between the two. Valid, nothing folded, a face for each face,
/// bevel and the patch (one a B-spline), the apex generating the patch;
/// the volume as [`chamfered_apex`] reads it, less the pocket's `π`.
fn three_bevels_and_a_sharp_edge_at_the_apex(drilled: bool) {
    use ogeom_math::Vector;
    let base = [
        Vector::new(0.0, 0.0, 0.0),
        Vector::new(20.0, 0.0, 0.0),
        Vector::new(20.0, 20.0, 0.0),
        Vector::new(0.0, 20.0, 0.0),
    ];
    let apex = Vector::new(10.0, 10.0, 12.0);
    let d = [2.0, 1.5, 1.0];
    let centre = (base.iter().fold(apex, |s, p| s + *p)) / 5.0;
    let side = |k: usize| {
        let (p, q) = (base[k % 4], base[(k + 1) % 4]);
        let mut n = (q - p).cross(apex - p);
        n = n / n.magnitude();
        if n.dot(p - centre) < 0.0 {
            n = -n;
        }
        (n, n.dot(p))
    };
    // Slant edge `k`, from the apex to base corner `k`, between sides
    // `k - 1` and `k`.
    let bevel = |k: usize| {
        let u = base[k] - apex;
        bevel_plane(
            apex,
            u / u.magnitude(),
            (side((k + 3) % 4).0, d[k]),
            (side(k).0, d[k]),
        )
    };
    let corners = [
        meet(side(0), bevel(0), bevel(1)),
        meet(side(1), bevel(1), bevel(2)),
        meet(side(2), bevel(2), side(3)),
        meet(side(3), side(2), bevel(0)),
    ];
    assert!(
        (corners[2] - corners[3]).magnitude() > 1e-3,
        "the sharp edge's corners stand apart"
    );
    let normal = (corners[1] - corners[0]).cross(corners[2] - corners[0]);
    assert!(
        (corners[3] - corners[0])
            .dot(normal / normal.magnitude())
            .abs()
            > 1e-3,
        "the corners lie off one plane"
    );
    // By the divergence theorem, a third of each face's area times its
    // plane's offset, each face's polygon from the planes meeting at its
    // corners: the base's offset is nought; each side a triangle (its base
    // segment between its bevels' or the sharp edge's feet, up to its
    // corner); each bevel the quadrilateral between its feet on the base
    // and its corners. The bilinear patch through the corners counts as
    // the mean of its two triangulations, which it is for a bilinear patch.
    let base_plane = (Vector::new(0.0, 0.0, -1.0), 0.0);
    let foot = |k: usize, j: usize| meet(side(j), bevel(k), base_plane);
    let flux = |ring: &[Vector], (_, o): (Vector, f64)| {
        let mut area = Vector::ZERO;
        for k in 0..ring.len() {
            area += ring[k].cross(ring[(k + 1) % ring.len()]);
        }
        area.magnitude() / 2.0 * o / 3.0
    };
    let mut total = 0.0;
    total += flux(&[foot(0, 0), foot(1, 0), corners[0]], side(0));
    total += flux(&[foot(1, 1), foot(2, 1), corners[1]], side(1));
    total += flux(&[foot(2, 2), base[3], corners[2]], side(2));
    total += flux(&[base[3], foot(0, 3), corners[3]], side(3));
    total += flux(&[foot(0, 3), foot(0, 0), corners[0], corners[3]], bevel(0));
    total += flux(&[foot(1, 0), foot(1, 1), corners[1], corners[0]], bevel(1));
    total += flux(&[foot(2, 1), foot(2, 2), corners[2], corners[1]], bevel(2));
    // The patch's corners in turn, one way round for both triangulations,
    // the sign from which way that turns about the outside.
    let cone = |p: Vector, q: Vector, r: Vector| p.dot(q.cross(r)) / 6.0;
    let c = |k: usize| corners[k % 4];
    let mut newell = Vector::ZERO;
    for k in 0..4 {
        newell += c(k).cross(c(k + 1));
    }
    let middle = (c(0) + c(1) + c(2) + c(3)) / 4.0;
    let sign = if newell.dot(middle - centre) < 0.0 {
        -1.0
    } else {
        1.0
    };
    total += sign
        * 0.5
        * (cone(c(0), c(1), c(2))
            + cone(c(0), c(2), c(3))
            + cone(c(1), c(2), c(3))
            + cone(c(1), c(3), c(0)));
    let pocket = if drilled { core::f64::consts::PI } else { 0.0 };
    let want = total - pocket;

    let mut m = Model::new();
    let points: Vec<Point> = base
        .iter()
        .chain([&apex])
        .map(|v| Point::new(v.x, v.y, v.z))
        .collect();
    let rings = vec![
        vec![0, 3, 2, 1],
        vec![0, 1, 4],
        vec![1, 2, 4],
        vec![2, 3, 4],
        vec![3, 0, 4],
    ];
    let mut s = ogeom_algo::make_polyhedron(&mut m, &points, &rings, T)
        .unwrap()
        .shape;
    if drilled {
        let frame = ogeom_math::Frame::new(
            Point::new(5.0, 10.0, -1.0),
            ogeom_math::Direction::Z,
            ogeom_math::Direction::X,
            T,
        )
        .unwrap();
        let tool = ogeom_algo::make_cylinder(&mut m, frame, 1.0, 2.0, T)
            .unwrap()
            .shape;
        s = ogeom_bool::cut(&mut m, &s, &tool, T).unwrap().shape;
    }
    let top = explore_unique(&m, &s, ShapeType::Vertex)
        .unwrap()
        .into_iter()
        .find(|v| (m.node(v).unwrap().data().as_vertex().unwrap().point.z - 12.0).abs() < 1e-9)
        .unwrap();
    let specs: Vec<(Shape, Chamfer)> = explore_unique(&m, &s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter_map(|e| {
            let (p, q) = ogeom_algo::edge_vertices(&m, &e).unwrap()?;
            let far = if p.is_same(&top) {
                q
            } else if q.is_same(&top) {
                p
            } else {
                return None;
            };
            let at = m.node(&far).unwrap().data().as_vertex().unwrap().point;
            let k = base
                .iter()
                .position(|b| (Point::new(b.x, b.y, b.z) - at).magnitude() < 1e-9)?;
            (k < 3).then(|| (e, Chamfer::Symmetric(d[k])))
        })
        .collect();
    assert_eq!(specs.len(), 3);
    let built = specs
        .iter()
        .fold(ogeom_fillet::BlendRequest::new(), |r, (e, s)| {
            r.edge(e.clone(), s.clone())
        })
        .build(&mut m, &s, T)
        .unwrap();
    let found = ogeom_algo::check(&m, &built.shape, T).unwrap();
    assert!(found.is_valid(), "{:?}", found.problems);
    assert!(!folded(&m, &built.shape), "folded");
    let faces = explore_unique(&m, &built.shape, ShapeType::Face).unwrap();
    let pocket_faces = if drilled { 2 } else { 0 };
    assert_eq!(faces.len(), 9 + pocket_faces, "faces");
    assert_eq!(built.history.generated(&top).len(), 1, "the apex's patch");
    let fine = ogeom_mesh::Deflection {
        chord: 1e-6,
        ..ogeom_mesh::Deflection::default()
    };
    let got = ogeom_algo::volume_properties(&m, &built.shape, fine, T)
        .unwrap()
        .mass;
    assert!((got - want).abs() <= 2e-5, "volume {got} against {want}");
}

#[test]
fn a_pyramid_s_apex_of_three_bevels_and_a_sharp_edge_closes_on_one_patch() {
    three_bevels_and_a_sharp_edge_at_the_apex(false);
}

#[test]
fn a_drilled_pyramid_s_apex_of_three_bevels_and_a_sharp_edge_closes_on_one_patch() {
    three_bevels_and_a_sharp_edge_at_the_apex(true);
}

/// A box 10 by 6 by 4 with one top corner raised 5e-7 off its three faces'
/// planes, held there by its tolerance (and its edges' and faces'), 1e-6:
/// inexact planar input, its four top edges chamfered 0.5. The planar
/// engine reads exact planes only; the curved path builds each edge to how
/// far it stands off its faces. Valid, the box's six faces and four bevels
/// (each top corner two bevels mitred across its sharp upright), each edge
/// generating its bevel; the volume the exact box's polytope cut by each
/// bevel's plane holds, to the raised corner's share.
#[test]
fn an_inexact_box_s_top_edges_chamfer_through_the_engine() {
    use ogeom_math::Vector;
    let (off, d) = (5e-7_f64, 0.5_f64);
    let mut m = Model::new();
    let points = [
        Point::new(0.0, 0.0, 0.0),
        Point::new(10.0, 0.0, 0.0),
        Point::new(10.0, 6.0, 0.0),
        Point::new(0.0, 6.0, 0.0),
        Point::new(0.0, 0.0, 4.0),
        Point::new(10.0, 0.0, 4.0),
        Point::new(10.0, 6.0, 4.0 + off),
        Point::new(0.0, 6.0, 4.0),
    ];
    let rings = vec![
        vec![0, 3, 2, 1],
        vec![4, 5, 6, 7],
        vec![0, 1, 5, 4],
        vec![1, 2, 6, 5],
        vec![2, 3, 7, 6],
        vec![3, 0, 4, 7],
    ];
    let s = ogeom_algo::make_polyhedron(&mut m, &points, &rings, T)
        .unwrap()
        .shape;
    let raised = explore_unique(&m, &s, ShapeType::Vertex)
        .unwrap()
        .into_iter()
        .find(|v| m.node(v).unwrap().data().as_vertex().unwrap().point.z > 4.0 + 1e-7)
        .unwrap();
    let wide = ogeom_core::Tolerance::new(1e-6).unwrap();
    m.widen(&raised, wide).unwrap();
    for kind in [ShapeType::Edge, ShapeType::Face] {
        for x in explore_unique(&m, &s, kind).unwrap() {
            if explore_unique(&m, &x, ShapeType::Vertex)
                .unwrap()
                .iter()
                .any(|v| v.is_same(&raised))
            {
                m.widen(&x, wide).unwrap();
            }
        }
    }
    let found = ogeom_algo::check(&m, &s, T).unwrap();
    assert!(found.is_valid(), "{:?}", found.problems);
    let top: Vec<Shape> = explore_unique(&m, &s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            let b = ogeom_algo::shape_bounds(&m, e, T).unwrap();
            b.low().unwrap().z > 3.9
        })
        .collect();
    assert_eq!(top.len(), 4);
    let built = ogeom_fillet::BlendRequest::new()
        .chamfer(top.iter().cloned(), d)
        .build(&mut m, &s, T)
        .unwrap();
    let found = ogeom_algo::check(&m, &built.shape, T).unwrap();
    assert!(found.is_valid(), "{:?}", found.problems);
    assert_eq!(
        explore_unique(&m, &built.shape, ShapeType::Face)
            .unwrap()
            .len(),
        10,
        "the box's faces and four bevels"
    );
    for e in &top {
        assert_eq!(
            built.history.generated(e).len(),
            1,
            "an edge without its bevel"
        );
    }
    let up = Vector::new(0.0, 0.0, 1.0);
    let mut planes = box_planes((10.0, 6.0, 4.0));
    for (at, u, side) in [
        (
            Vector::new(0.0, 0.0, 4.0),
            Vector::X,
            Vector::new(0.0, -1.0, 0.0),
        ),
        (Vector::new(10.0, 0.0, 4.0), Vector::Y, Vector::X),
        (
            Vector::new(10.0, 6.0, 4.0),
            Vector::new(-1.0, 0.0, 0.0),
            Vector::Y,
        ),
        (
            Vector::new(0.0, 6.0, 4.0),
            Vector::new(0.0, -1.0, 0.0),
            Vector::new(-1.0, 0.0, 0.0),
        ),
    ] {
        planes.push(bevel_plane(at, u, (up, d), (side, d)));
    }
    let (want, faces) = convex_polytope(&planes);
    assert_eq!(faces, 10);
    // The raised corner lifts the top by at most its rise over its area.
    let got = volume(&m, &built.shape);
    assert!(
        (got - want).abs() <= 10.0 * 6.0 * off,
        "volume {got} against {want}"
    );
}

/// Two blocks fused end to end: their top front edge is one edge of the
/// form in two pieces. Asked alike, the pieces bevel as the one edge.
/// Asked apart, each piece bevels as asked and the bevels step at the
/// vertex between them, each ending square to the edge there, as two
/// chamfer features on the pieces would (ADR 0001, amendment "what M6
/// refuses by name"): the step is the deeper bevel's end triangle less
/// the shallower's. Two distances swapped between the pieces cross there,
/// the step a triangle on each face's side of the crossing, facing the
/// side whose bevel is deeper. Valid, nothing folded, each part less what
/// its own bevel takes, the faces and the history, in two orders.
#[test]
fn pieces_of_one_edge_asked_with_different_chamfers_step_between_them() {
    let mut m = Model::new();
    let a = block(&mut m, (0.0, 0.0, 0.0), (10.0, 6.0, 4.0));
    let b = block(&mut m, (10.0, 0.0, 0.0), (10.0, 6.0, 4.0));
    let s = ogeom_bool::fuse(&mut m, &a, &b, T).unwrap().shape;
    let mut pieces: Vec<Shape> = explore_unique(&m, &s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            let bb = ogeom_algo::shape_bounds(&m, e, T).unwrap();
            let (l, h) = (bb.low().unwrap(), bb.high().unwrap());
            l.z > 4.0 - 1e-6 && h.y < 1e-6 && h.x - l.x > 1.0
        })
        .collect();
    assert_eq!(pieces.len(), 2, "the front top edge's two pieces");
    // The piece on the first block first.
    pieces.sort_by(|x, y| {
        let lo = |e: &Shape| ogeom_algo::shape_bounds(&m, e, T).unwrap().low().unwrap().x;
        lo(x).total_cmp(&lo(y))
    });
    let alike: Vec<(Shape, Chamfer)> = pieces
        .iter()
        .map(|e| (e.clone(), Chamfer::Symmetric(0.5)))
        .collect();
    let built = alike
        .iter()
        .fold(ogeom_fillet::BlendRequest::new(), |r, (e, s)| {
            r.edge(e.clone(), s.clone())
        })
        .build(&mut m, &s, T)
        .unwrap();
    let found = ogeom_algo::check(&m, &built.shape, T).unwrap();
    assert!(found.is_valid(), "{:?}", found.problems);
    let want = 20.0 * 6.0 * 4.0 - 0.5 * 0.5 / 2.0 * 20.0;
    let got = volume(&m, &built.shape);
    assert!(
        (got - want).abs() < 1e-9 * want,
        "volume {got} against {want}"
    );

    let top = explore_unique(&m, &s, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| ogeom_algo::face_normal(&m, f, T).unwrap().1.z > 0.5)
        .unwrap();
    let crossed = |on_top: f64, on_front: f64| Chamfer::Distances {
        face: top.clone(),
        on_face: on_top,
        on_other: on_front,
    };
    // Each request: the two pieces' chamfers, what each takes per unit
    // length, and the faces the result keeps (the six of the box, the two
    // bevels and the step's one or two).
    let cases = [
        (
            Chamfer::Symmetric(0.5),
            Chamfer::Symmetric(0.8),
            0.125,
            0.32,
            9,
        ),
        (crossed(0.5, 0.8), crossed(0.8, 0.5), 0.2, 0.2, 10),
    ];
    for (first, second, a_first, a_second, faces) in cases {
        let apart = vec![(pieces[0].clone(), first), (pieces[1].clone(), second)];
        let want = 480.0 - 10.0 * (a_first + a_second);
        let back: Vec<(Shape, Chamfer)> = apart.iter().rev().cloned().collect();
        for asked in [&apart, &back] {
            let built = asked
                .iter()
                .fold(ogeom_fillet::BlendRequest::new(), |r, (e, s)| {
                    r.edge(e.clone(), s.clone())
                })
                .build(&mut m, &s, T)
                .unwrap();
            let found = ogeom_algo::check(&m, &built.shape, T).unwrap();
            assert!(found.is_valid(), "{:?}", found.problems);
            assert!(!folded(&m, &built.shape), "folded");
            let got = volume(&m, &built.shape);
            assert!(
                (got - want).abs() < 1e-9 * want,
                "volume {got} against {want}"
            );
            assert_eq!(
                explore_unique(&m, &built.shape, ShapeType::Face)
                    .unwrap()
                    .len(),
                faces,
                "faces"
            );
            for piece in &pieces {
                assert_eq!(built.history.generated(piece).len(), 1, "a piece's bevel");
            }
        }
    }
}

/// Two blocks touching along one upright edge, fused: one solid whose
/// shared edge four faces bound. Its topology is degenerate, and a
/// chamfer of any of its edges is refused by name (ADR 0001, the M6
/// refusals), as the mainstream applications refuse to model such a body.
#[test]
fn a_solid_with_an_edge_four_faces_bound_is_refused_by_name() {
    let mut m = Model::new();
    let a = block(&mut m, (0.0, 0.0, 0.0), (1.0, 1.0, 1.0));
    let b = block(&mut m, (1.0, 1.0, 0.0), (1.0, 1.0, 1.0));
    let s = ogeom_bool::fuse(&mut m, &a, &b, T).unwrap().shape;
    let far: Vec<(Shape, Chamfer)> = explore_unique(&m, &s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            let bb = ogeom_algo::shape_bounds(&m, e, T).unwrap();
            bb.low().unwrap().z > 0.99 && bb.high().unwrap().x < 0.5
        })
        .map(|e| (e, Chamfer::Symmetric(0.1)))
        .collect();
    assert_eq!(far.len(), 1);
    let refused = far
        .iter()
        .fold(ogeom_fillet::BlendRequest::new(), |r, (e, s)| {
            r.edge(e.clone(), s.clone())
        })
        .build(&mut m, &s, T)
        .unwrap_err();
    assert!(refused.to_string().contains("degenerate"), "{refused}");
}

/// Two unit cubes sharing one corner, built as one solid of one shell:
/// round the shared vertex its faces close twice, two cones meeting at a
/// point. Its topology is degenerate, and a chamfer of a far edge is
/// refused by name. (The boolean keeps two cubes touching so as two
/// solids, which chamfer one by one.)
#[test]
fn a_solid_whose_faces_close_twice_round_a_vertex_is_refused_by_name() {
    use ogeom_math::Point;
    let mut m = Model::new();
    let mut points: Vec<Point> = Vec::new();
    let mut rings: Vec<Vec<usize>> = Vec::new();
    for at in [0.0, 1.0] {
        let base = points.len();
        let corner = |x: usize, y: usize, z: usize| base + x * 4 + y * 2 + z;
        for x in 0..2 {
            for y in 0..2 {
                for z in 0..2 {
                    points.push(Point::new(at + x as f64, at + y as f64, at + z as f64));
                }
            }
        }
        rings.extend([
            vec![
                corner(0, 0, 0),
                corner(0, 0, 1),
                corner(0, 1, 1),
                corner(0, 1, 0),
            ],
            vec![
                corner(1, 0, 0),
                corner(1, 1, 0),
                corner(1, 1, 1),
                corner(1, 0, 1),
            ],
            vec![
                corner(0, 0, 0),
                corner(1, 0, 0),
                corner(1, 0, 1),
                corner(0, 0, 1),
            ],
            vec![
                corner(0, 1, 0),
                corner(0, 1, 1),
                corner(1, 1, 1),
                corner(1, 1, 0),
            ],
            vec![
                corner(0, 0, 0),
                corner(0, 1, 0),
                corner(1, 1, 0),
                corner(1, 0, 0),
            ],
            vec![
                corner(0, 0, 1),
                corner(1, 0, 1),
                corner(1, 1, 1),
                corner(0, 1, 1),
            ],
        ]);
    }
    // The second cube's first corner is the first's last.
    let shared = 7;
    points.remove(8);
    for r in rings.iter_mut().skip(6) {
        for i in r.iter_mut() {
            *i = if *i == 8 { shared } else { *i - 1 };
        }
    }
    let s = ogeom_algo::make_faceted_solid(&mut m, &points, &rings, &[None; 12], T)
        .unwrap()
        .0
        .shape;
    let solids = explore_unique(&m, &s, ShapeType::Solid).unwrap().len();
    let far: Vec<(Shape, Chamfer)> = explore_unique(&m, &s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            let bb = ogeom_algo::shape_bounds(&m, e, T).unwrap();
            bb.high().unwrap().z < 0.01 && bb.high().unwrap().x < 0.5
        })
        .map(|e| (e, Chamfer::Symmetric(0.1)))
        .collect();
    assert_eq!(far.len(), 1);
    let refused = far
        .iter()
        .fold(ogeom_fillet::BlendRequest::new(), |r, (e, s)| {
            r.edge(e.clone(), s.clone())
        })
        .build(&mut m, &s, T);
    assert!(
        matches!(&refused, Err(e) if e.to_string().contains("more than once")),
        "{solids} solids: {:?}",
        refused.map(|b| b.shape)
    );
}

/// A compound of a block and a loose face: a chamfer cuts solids, so a
/// chamfer of the block's edge within it is refused by name.
#[test]
fn a_compound_holding_a_face_is_refused_by_name() {
    let mut m = Model::new();
    let a = block(&mut m, (0.0, 0.0, 0.0), (2.0, 2.0, 2.0));
    let other = block(&mut m, (5.0, 0.0, 0.0), (1.0, 1.0, 1.0));
    let loose = explore_unique(&m, &other, ShapeType::Face).unwrap()[0].clone();
    let both = ogeom_algo::make_compound(&mut m, &[a.clone(), loose])
        .unwrap()
        .shape;
    let edge = explore_unique(&m, &a, ShapeType::Edge).unwrap()[0].clone();
    let refused = ogeom_fillet::BlendRequest::new()
        .edge(edge, Chamfer::Symmetric(0.2))
        .build(&mut m, &both, T)
        .unwrap_err();
    assert!(
        refused.to_string().contains("other than solids"),
        "{refused}"
    );
}

/// A plate 20 by 20 by 4 with an L-shaped hole through it, the union of
/// [3, 17] by [3, 8] and [3, 8] by [8, 17]: webs 3 wide all round. Every
/// top edge, the hole's and the outline's, chamfered 2: across each web the
/// two bevels meet in a ridge, so the top face is consumed there, and the
/// hole is not convex, its corner at (8, 8) the material's convex corner.
/// The hole's bevels mitre at every corner, so what they take is the
/// sum of their sides' bands (convex polytopes meeting only on their
/// sides). Valid, nothing folded, and the exact volume over convex
/// polytopes (the plate cut by the outline's bevels, less the hole's two
/// blocks, less the bands), in two orders: 990 2/3 less 110.
#[test]
fn a_consumed_face_round_a_hole_that_is_not_convex_loses_its_sides_bands() {
    use ogeom_math::Vector;
    let d = 2.0_f64;
    let mut m = Model::new();
    let plate = block(&mut m, (0.0, 0.0, 0.0), (20.0, 20.0, 4.0));
    let a = block(&mut m, (3.0, 3.0, -1.0), (14.0, 5.0, 6.0));
    let b = block(&mut m, (3.0, 8.0, -1.0), (5.0, 9.0, 6.0));
    let s = ogeom_bool::cut(&mut m, &plate, &a, T).unwrap().shape;
    let s = ogeom_bool::cut(&mut m, &s, &b, T).unwrap().shape;
    let top: Vec<(Shape, Chamfer)> = explore_unique(&m, &s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            let bb = ogeom_algo::shape_bounds(&m, e, T).unwrap();
            bb.low().unwrap().z > 4.0 - 1e-6
        })
        .map(|e| (e, Chamfer::Symmetric(d)))
        .collect();
    assert!(top.len() >= 10, "the hole's and the outline's top edges");
    let back: Vec<(Shape, Chamfer)> = top.iter().rev().cloned().collect();

    // Each side's bevel plane, outward: through the line `d` in from the
    // side on the top and the line `d` down the wall.
    let up = Vector::new(0.0, 0.0, 1.0);
    let side = |at: (f64, f64), u: Vector, wall: Vector| {
        bevel_plane(Vector::new(at.0, at.1, 4.0), u, (up, d), (wall, d))
    };
    let (x, y) = (Vector::X, Vector::Y);
    let mut outline = box_planes((20.0, 20.0, 4.0));
    outline.push(side((0.0, 0.0), x, -y));
    outline.push(side((20.0, 0.0), y, x));
    outline.push(side((0.0, 20.0), x, y));
    outline.push(side((0.0, 0.0), y, -x));
    let left = side((3.0, 3.0), y, x);
    let bottom = side((3.0, 3.0), x, y);
    let right_a = side((17.0, 3.0), y, -x);
    let top_a = side((8.0, 8.0), x, -y);
    let right_b = side((8.0, 8.0), y, -x);
    let top_b = side((3.0, 17.0), x, -y);
    // The solid: the bevelled plate less the hole's two blocks, which
    // meet in a face.
    let vol = |sets: &[&[(Vector, f64)]]| {
        let all: Vec<(Vector, f64)> = sets.iter().flat_map(|s| s.iter().copied()).collect();
        convex_polytope(&all).0
    };
    let block_planes = |x0: f64, x1: f64, y0: f64, y1: f64| {
        [
            (-Vector::X, -x0),
            (Vector::X, x1),
            (-Vector::Y, -y0),
            (Vector::Y, y1),
        ]
    };
    let solid = vol(&[&outline])
        - vol(&[&outline, &block_planes(3.0, 17.0, 3.0, 8.0)])
        - vol(&[&outline, &block_planes(3.0, 8.0, 8.0, 17.0)]);
    // What the hole's bevels take, as each side's band: past its bevel,
    // behind its wall, and on its side of the plane through its bevel's
    // and each neighbour's meeting line. At (8, 8), where the material is
    // convex, a side's band holds what its bevel takes deeper than the
    // neighbour's; at every other corner, what it takes less deep. The
    // bands lie in the material and meet only on their sides.
    let split = |e: (Vector, f64), f: (Vector, f64), convex: bool| {
        let (n, o) = if convex {
            (f.0 - e.0, f.1 - e.1)
        } else {
            (e.0 - f.0, e.1 - f.1)
        };
        (n / n.magnitude(), o / n.magnitude())
    };
    // The hole's sides in turn round from (3, 3), each with its bevel and
    // the material side of its wall; the material is convex only at the
    // corner after the third.
    let sides = [
        (bottom, (Vector::Y, 3.0)),
        (right_a, (-Vector::X, -17.0)),
        (top_a, (-Vector::Y, -8.0)),
        (right_b, (-Vector::X, -8.0)),
        (top_b, (-Vector::Y, -17.0)),
        (left, (Vector::X, 3.0)),
    ];
    let convex = |corner: usize| corner == 3;
    let taken: f64 = (0..6)
        .map(|k| {
            let (e, wall) = sides[k];
            let (before, after) = (sides[(k + 5) % 6].0, sides[(k + 1) % 6].0);
            let band = [
                (-e.0, -e.1),
                wall,
                split(e, before, convex(k)),
                split(e, after, convex((k + 1) % 6)),
            ];
            vol(&[&outline, &band])
        })
        .sum();
    let want = solid - taken;
    for asked in [&top, &back] {
        let built = asked
            .iter()
            .fold(ogeom_fillet::BlendRequest::new(), |r, (e, s)| {
                r.edge(e.clone(), s.clone())
            })
            .build(&mut m, &s, T)
            .unwrap();
        let found = ogeom_algo::check(&m, &built.shape, T).unwrap();
        assert!(found.is_valid(), "{:?}", found.problems);
        assert!(!folded(&m, &built.shape), "folded");
        let got = volume(&m, &built.shape);
        assert!(
            (got - want).abs() <= 1e-9 * want,
            "volume {got} against {want}"
        );
        // The bottom, the ten walls, the twelve bevels and what the top
        // keeps past the hole's corner at (8, 8): the square [10, 18]².
        let faces = explore_unique(&m, &built.shape, ShapeType::Face)
            .unwrap()
            .len();
        assert_eq!(faces, 22, "faces");
        for (e, _) in asked.iter() {
            assert_eq!(
                built.history.generated(e).len(),
                1,
                "an edge without its bevel"
            );
        }
    }
}

/// A box 5 × 4 × 4 fused with a wedge beside it whose front leans out
/// (from the top front line to 2 forward at the floor): their top front
/// edges run on in one line through the vertex where the wedge's exposed
/// side steps out. Both chamfered 1/2: the two bevels share their top
/// contact line but leave their fronts at different heights, so neither
/// ends at a corner the other shares; each ends on the step's plane, the
/// step's face gaining what lies between their traces. Valid, nothing
/// folded, ten faces, and the exact volume: each part less what its own
/// bevel takes, in two orders. Set back differently on the top (the
/// wedge's bevel 3/4, or its edge left sharp), the top steps across the
/// wedge's side, which the assembly's rings cannot place: the engine's
/// one-boolean fallback builds it (ADR 0001, amendment "M5a"), each part
/// less its own bevel, each edge generating its bevel.
#[test]
fn two_bevels_running_on_in_one_line_leaving_their_fronts_apart_end_on_the_step() {
    use ogeom_math::{Point, Vector};
    let d = 0.5;
    let mut m = Model::new();
    let base = block(&mut m, (0.0, 0.0, 0.0), (5.0, 4.0, 4.0));
    let mut points = Vec::new();
    for x in [5.0, 10.0] {
        for (y, z) in [(0.0, 4.0), (4.0, 4.0), (4.0, 0.0), (-2.0, 0.0)] {
            points.push(Point::new(x, y, z));
        }
    }
    let rings = vec![
        vec![0, 4, 5, 1],
        vec![1, 5, 6, 2],
        vec![2, 6, 7, 3],
        vec![3, 7, 4, 0],
        vec![0, 1, 2, 3],
        vec![4, 7, 6, 5],
    ];
    let wedge = ogeom_algo::make_faceted_solid(&mut m, &points, &rings, &[None; 6], T)
        .unwrap()
        .0
        .shape;
    let s = ogeom_bool::fuse(&mut m, &base, &wedge, T).unwrap().shape;
    let front: Vec<(Shape, Chamfer)> = explore_unique(&m, &s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            let bb = ogeom_algo::shape_bounds(&m, e, T).unwrap();
            let (lo, hi) = (bb.low().unwrap(), bb.high().unwrap());
            lo.z > 4.0 - 1e-6 && lo.y > -1e-6 && hi.y < 1e-6
        })
        .map(|e| (e, Chamfer::Symmetric(d)))
        .collect();
    assert_eq!(front.len(), 2, "the two top front edges");
    let back: Vec<(Shape, Chamfer)> = front.iter().rev().cloned().collect();

    let leaning = Vector::new(0.0, -2.0, 1.0) / 5.0_f64.sqrt();
    let wedge_planes = vec![
        (-Vector::X, -5.0),
        (Vector::X, 10.0),
        (Vector::Y, 4.0),
        (-Vector::Z, 0.0),
        (Vector::Z, 4.0),
        (leaning, 4.0 / 5.0_f64.sqrt()),
    ];
    let box_part = box_planes((5.0, 4.0, 4.0));
    let first = bevel_plane(
        Vector::new(0.0, 0.0, 4.0),
        Vector::X,
        (Vector::Z, d),
        (-Vector::Y, d),
    );
    let second = bevel_plane(
        Vector::new(5.0, 0.0, 4.0),
        Vector::X,
        (Vector::Z, d),
        (leaning, d),
    );
    let past = |p: (Vector, f64)| (-p.0, -p.1);
    let vol = |sets: &[&[(Vector, f64)]]| {
        let all: Vec<(Vector, f64)> = sets.iter().flat_map(|s| s.iter().copied()).collect();
        convex_polytope(&all).0
    };
    let want = vol(&[&box_part]) + vol(&[&wedge_planes])
        - vol(&[&box_part, &[past(first)]])
        - vol(&[&wedge_planes, &[past(second)]]);
    for asked in [&front, &back] {
        let built = asked
            .iter()
            .fold(ogeom_fillet::BlendRequest::new(), |r, (e, s)| {
                r.edge(e.clone(), s.clone())
            })
            .build(&mut m, &s, T)
            .unwrap();
        let found = ogeom_algo::check(&m, &built.shape, T).unwrap();
        assert!(found.is_valid(), "{:?}", found.problems);
        assert!(!folded(&m, &built.shape), "folded");
        let got = volume(&m, &built.shape);
        assert!(
            (got - want).abs() <= 1e-9 * want,
            "volume {got} against {want}"
        );
        // The top, back and floor the fuse joins, the two fronts, the two
        // ends, the step and the two bevels.
        let faces = explore_unique(&m, &built.shape, ShapeType::Face)
            .unwrap()
            .len();
        assert_eq!(faces, 10, "faces");
    }
    // Set back differently on the top (the box's 1/2, the wedge's 3/4, or
    // its edge left sharp): the top steps where they meet, across the
    // wedge's side. Each part less what its own bevel takes.
    let on_box: Vec<bool> = front
        .iter()
        .map(|(e, _)| {
            ogeom_algo::shape_bounds(&m, e, T)
                .unwrap()
                .high()
                .unwrap()
                .x
                < 5.0 + 1e-6
        })
        .collect();
    for wedge_d in [Some(0.75), None] {
        let mut asked: Vec<(Shape, Chamfer)> = Vec::new();
        for ((e, _), boxed) in front.iter().zip(&on_box) {
            if *boxed {
                asked.push((e.clone(), Chamfer::Symmetric(d)));
            } else if let Some(w) = wedge_d {
                asked.push((e.clone(), Chamfer::Symmetric(w)));
            }
        }
        let mut want =
            vol(&[&box_part]) + vol(&[&wedge_planes]) - vol(&[&box_part, &[past(first)]]);
        if let Some(w) = wedge_d {
            let second = bevel_plane(
                Vector::new(5.0, 0.0, 4.0),
                Vector::X,
                (Vector::Z, w),
                (leaning, w),
            );
            want -= vol(&[&wedge_planes, &[past(second)]]);
        }
        let back: Vec<(Shape, Chamfer)> = asked.iter().rev().cloned().collect();
        for asked in [&asked, &back] {
            let (built, work) = ogeom_bool::work::counted(|| {
                asked
                    .iter()
                    .fold(ogeom_fillet::BlendRequest::new(), |r, (e, s)| {
                        r.edge(e.clone(), s.clone())
                    })
                    .build(&mut m, &s, T)
                    .unwrap()
            });
            let found = ogeom_algo::check(&m, &built.shape, T).unwrap();
            assert!(found.is_valid(), "{:?}", found.problems);
            assert!(!folded(&m, &built.shape), "folded");
            let got = volume(&m, &built.shape);
            assert!(
                (got - want).abs() <= 1e-9 * want,
                "volume {got} against {want} ({wedge_d:?})"
            );
            assert!(work.face_pairs > 0, "built by the booleans");
            for (e, _) in asked.iter() {
                assert_eq!(built.history.generated(e).len(), 1, "an edge's bevel");
            }
        }
    }
}

/// The L slab of the reflex-corner test (legs 20 × 3, 4 thick), its two
/// outer long top edges and one inner one at d = 2, the other inner edge
/// left sharp: the inner bevel runs into the reflex corner and stops on the
/// sharp edge's wall plane, its end a triangle in that wall. Valid,
/// nothing folded, eleven faces, the same corners to the bit in three
/// orders, and the exact volume: over the two legs as convex boxes, each
/// less the union of what the outer bevels take and what the inner one
/// takes on its side of the sharp wall's plane.
#[test]
fn an_l_slab_s_reflex_corner_beside_a_sharp_edge_ends_its_bevel_on_that_wall() {
    use ogeom_math::Vector;
    let (w, t, d) = (3.0, 4.0, 2.0);
    let outline = [
        (0.0, 0.0),
        (20.0, 0.0),
        (20.0, w),
        (w, w),
        (w, 20.0),
        (0.0, 20.0),
    ];
    let piece = |x0: f64, x1: f64, y0: f64, y1: f64| {
        vec![
            (-Vector::X, -x0),
            (Vector::X, x1),
            (-Vector::Y, -y0),
            (Vector::Y, y1),
            (-Vector::Z, 0.0),
            (Vector::Z, t),
        ]
    };
    let top = Vector::new(0.0, 0.0, t);
    let past = |p: (Vector, f64)| (-p.0, -p.1);
    let out_a = past(bevel_plane(top, Vector::X, (Vector::Z, d), (-Vector::Y, d)));
    let out_b = past(bevel_plane(top, Vector::Y, (Vector::Z, d), (-Vector::X, d)));
    let inner = past(bevel_plane(
        Vector::new(w, w, t),
        Vector::X,
        (Vector::Z, d),
        (Vector::Y, d),
    ));
    let taken: [Vec<(Vector, f64)>; 3] = [vec![out_a], vec![out_b], vec![inner, (-Vector::X, -w)]];
    let vol = |sets: &[&[(Vector, f64)]]| {
        let all: Vec<(Vector, f64)> = sets.iter().flat_map(|s| s.iter().copied()).collect();
        convex_polytope(&all).0
    };
    let mut want = 0.0;
    for leg in [piece(0.0, 20.0, 0.0, w), piece(0.0, w, w, 20.0)] {
        want += vol(&[&leg]);
        for mask in 1..8_u32 {
            let mut sets: Vec<&[(Vector, f64)]> = vec![&leg];
            for (k, set) in taken.iter().enumerate() {
                if mask & (1 << k) != 0 {
                    sets.push(set);
                }
            }
            let sign = if mask.count_ones() % 2 == 1 {
                -1.0
            } else {
                1.0
            };
            want += sign * vol(&sets);
        }
    }
    let mut first: Option<Vec<[u64; 3]>> = None;
    for seed in 0..3_u64 {
        let mut m = Model::new();
        let s = slab(&mut m, &outline, t);
        let specs: Vec<(Shape, Chamfer)> = top_edges(&m, &s, t, d)
            .into_iter()
            .filter(|(e, _)| {
                let (a, b) = ogeom_algo::edge_vertices(&m, e).unwrap().unwrap();
                let point = |v: &Shape| m.node(v).unwrap().data().as_vertex().unwrap().point;
                let (p, q) = (point(&a), point(&b));
                let along = |f: fn(&ogeom_math::Point) -> f64, at: f64| {
                    (f(&p) - at).abs() < 1e-9 && (f(&q) - at).abs() < 1e-9
                };
                // Not an end (at x = 20 or y = 20), nor the inner edge on
                // x = w.
                !(along(|p| p.x, 20.0) || along(|p| p.y, 20.0) || along(|p| p.x, w))
            })
            .collect();
        assert_eq!(specs.len(), 3);
        let specs: Vec<(Shape, Chamfer)> = shuffled(specs.len(), seed)
            .iter()
            .map(|i| specs[*i].clone())
            .collect();
        let built = specs
            .iter()
            .fold(ogeom_fillet::BlendRequest::new(), |r, (e, s)| {
                r.edge(e.clone(), s.clone())
            })
            .build(&mut m, &s, T)
            .unwrap();
        let found = ogeom_algo::check(&m, &built.shape, T).unwrap();
        assert!(found.is_valid(), "{:?}", found.problems);
        assert!(!folded(&m, &built.shape), "folded");
        let got = volume(&m, &built.shape);
        assert!(
            (got - want).abs() <= 1e-9 * want,
            "volume {got} against {want}"
        );
        // The bottom, the six sides (the sharp wall holding the inner
        // bevel's end), the three bevels and what the top keeps of the leg
        // with one bevel.
        let faces = explore_unique(&m, &built.shape, ShapeType::Face)
            .unwrap()
            .len();
        assert_eq!(faces, 11, "faces");
        let k = key(&m, &built.shape).1;
        match &first {
            None => first = Some(k),
            Some(held) => assert!(*held == k, "order {seed} differs"),
        }
    }
}

/// A plate 20 × 10 × 4 with a block 4 × 3 × 2 standing on its top, 1 back
/// from the front: the front top edge chamfered 2 reaches under the
/// block's foot, a face it does not touch at its ends. The non-local test
/// sends it to the one-boolean fallback (ADR 0001, amendment "M5a"): the
/// bevel runs on under the block, which stands over it, its foot's front
/// strip now a face of its own looking down. Valid, nothing folded, the
/// plate less the bevel's prism (the block untouched above the top), the
/// edge generating its bevel.
#[test]
fn a_bevel_reaching_under_a_block_on_the_top_goes_through_the_one_boolean() {
    let mut m = Model::new();
    let plate = block(&mut m, (0.0, 0.0, 0.0), (20.0, 10.0, 4.0));
    let boss = block(&mut m, (8.0, 1.0, 4.0), (4.0, 3.0, 2.0));
    let s = ogeom_bool::fuse(&mut m, &plate, &boss, T).unwrap().shape;
    let front: Vec<(Shape, Chamfer)> = explore_unique(&m, &s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            let bb = ogeom_algo::shape_bounds(&m, e, T).unwrap();
            let (l, h) = (bb.low().unwrap(), bb.high().unwrap());
            (l.z - 4.0).abs() < 1e-6 && (h.z - 4.0).abs() < 1e-6 && h.y < 1e-6
        })
        .map(|e| (e, Chamfer::Symmetric(2.0)))
        .collect();
    assert_eq!(front.len(), 1, "the plate's top front edge");
    let built = front
        .iter()
        .fold(ogeom_fillet::BlendRequest::new(), |r, (e, s)| {
            r.edge(e.clone(), s.clone())
        })
        .build(&mut m, &s, T)
        .unwrap();
    let found = ogeom_algo::check(&m, &built.shape, T).unwrap();
    assert!(found.is_valid(), "{:?}", found.problems);
    assert!(!folded(&m, &built.shape), "folded");
    let want = 20.0 * 10.0 * 4.0 + 4.0 * 3.0 * 2.0 - 2.0 * 20.0;
    let got = volume(&m, &built.shape);
    assert!(
        (got - want).abs() <= 1e-9 * want,
        "volume {got} against {want}"
    );
    assert_eq!(built.history.generated(&front[0].0).len(), 1, "the bevel");
    // The block's foot over the bevel: a face on z = 4 looking down.
    let under = explore_unique(&m, &built.shape, ShapeType::Face)
        .unwrap()
        .into_iter()
        .filter(|f| {
            let (at, n) = ogeom_algo::face_normal(&m, f, T).unwrap();
            n.z < -0.5 && (at.z - 4.0).abs() < 1e-6
        })
        .count();
    assert_eq!(under, 1, "the block's foot over the bevel");
}

/// Each bevelled side of a loop of a face on z = 4 (its corners in turn,
/// the material on the left), as the convex region its bevel takes: past
/// its bevel (`d` on the face and down its wall), behind its wall, and at
/// each end on its own side of the plane where its bevel and a bevelled
/// neighbour's take alike deep (the side taking deeper where the material
/// is convex there, less deep where it is reflex), or of the wall plane of
/// a neighbour left sharp. Independent of the engine: what the mainstream
/// chamfer takes, side by side.
fn loop_takes(
    ring: &[(f64, f64)],
    bevelled: &[bool],
    d: f64,
) -> Vec<Vec<(ogeom_math::Vector, f64)>> {
    use ogeom_math::Vector;
    let n = ring.len();
    let up = Vector::new(0.0, 0.0, 4.0);
    // Each side's bevel plane, its wall plane and its middle.
    type Side = ((Vector, f64), (Vector, f64), Vector);
    let sides: Vec<Side> = (0..n)
        .map(|k| {
            let (a, b) = (ring[k], ring[(k + 1) % n]);
            let u = Vector::new(b.0 - a.0, b.1 - a.1, 0.0);
            let u = u / u.magnitude();
            let out = Vector::new(u.y, -u.x, 0.0);
            let at = Vector::new(a.0, a.1, 0.0);
            let bevel = bevel_plane(at + up, u, (Vector::Z, d), (out, d));
            let middle = Vector::new((a.0 + b.0) / 2.0, (a.1 + b.1) / 2.0, 3.9);
            (bevel, (out, out.dot(at)), middle)
        })
        .collect();
    let convex = |k: usize| {
        let (p, c, q) = (ring[(k + n - 1) % n], ring[k], ring[(k + 1) % n]);
        (c.0 - p.0) * (q.1 - p.1) - (c.1 - p.1) * (q.0 - p.0) > 0.0
    };
    let mut takes = Vec::new();
    for k in 0..n {
        if !bevelled[k] {
            continue;
        }
        let ((ne, oe), wall, middle) = sides[k];
        let mut planes = vec![(-ne, -oe), wall];
        for (f, v) in [((k + n - 1) % n, k), ((k + 1) % n, (k + 1) % n)] {
            let plane = if bevelled[f] {
                let (nf, of) = sides[f].0;
                let (m, o) = if convex(v) {
                    (nf - ne, of - oe)
                } else {
                    (ne - nf, oe - of)
                };
                (m / m.magnitude(), o / m.magnitude())
            } else {
                let (m, o) = sides[f].1;
                if m.dot(middle) > o { (-m, -o) } else { (m, o) }
            };
            planes.push(plane);
        }
        takes.push(planes);
    }
    takes
}

/// The frame of the mitred-ridge test (24 × 16 × 4, an 18 × 10 hole, webs
/// 3), every top edge chamfered 2 but the hole's back one, left sharp: the
/// hole is not bevelled all round, which the rings cannot place, and the
/// one-boolean fallback builds it (ADR 0001, amendment "M5a"). The bevel
/// beside the sharp side ends on its wall. Valid, nothing folded, the same
/// corners to the bit in three orders, and the frame less the union of
/// what the seven bevels take, by inclusion and exclusion over convex
/// polytopes (`loop_takes`; with every edge bevelled it gives the ridged
/// webs' 561).
#[test]
fn a_frame_whose_hole_is_not_bevelled_all_round_goes_through_the_one_boolean() {
    use ogeom_math::Vector;
    let (w, t, d) = (3.0, 4.0, 2.0);
    let outline = [(0.0, 0.0), (24.0, 0.0), (24.0, 16.0), (0.0, 16.0)];
    let hole = [(w, w), (w, 13.0), (21.0, 13.0), (21.0, w)];
    let mut takes = loop_takes(&outline, &[true; 4], d);
    takes.extend(loop_takes(&hole, &[true, false, true, true], d));
    let frame = box_planes((24.0, 16.0, t));
    let room = [
        (-Vector::X, -w),
        (Vector::X, 21.0),
        (-Vector::Y, -w),
        (Vector::Y, 13.0),
    ];
    let within = |extra: &[(Vector, f64)]| {
        let with = |more: &[(Vector, f64)]| {
            // Each plane once: a wall's is the frame's own.
            let mut all: Vec<(Vector, f64)> = Vec::new();
            for (n, o) in frame.iter().chain(more).chain(extra) {
                if !all
                    .iter()
                    .any(|(m, p)| (*m - *n).magnitude() < 1e-12 && (p - o).abs() < 1e-12)
                {
                    all.push((*n, *o));
                }
            }
            convex_polytope(&all).0
        };
        with(&[]) - with(&room)
    };
    let union = |takes: &[Vec<(Vector, f64)>]| {
        let mut taken = 0.0;
        for mask in 1..(1_u32 << takes.len()) {
            let planes: Vec<(Vector, f64)> = (0..takes.len())
                .filter(|k| mask & (1 << k) != 0)
                .flat_map(|k| takes[k].iter().copied())
                .collect();
            let sign = if mask.count_ones() % 2 == 1 {
                1.0
            } else {
                -1.0
            };
            taken += sign * within(&planes);
        }
        taken
    };
    // The oracle with every edge bevelled is the ridged webs'.
    let mut every = loop_takes(&outline, &[true; 4], d);
    every.extend(loop_takes(&hole, &[true; 4], d));
    let (area, moment) = ridged_web(w, t, d);
    let ridged = 2.0 * (area * 24.0 - 2.0 * moment) + 2.0 * (area * 16.0 - 2.0 * moment);
    assert!(
        (within(&[]) - union(&every) - ridged).abs() < 1e-9,
        "the oracle"
    );
    let want = within(&[]) - union(&takes);
    let mut first: Option<Vec<[u64; 3]>> = None;
    for seed in 0..3_u64 {
        let mut m = Model::new();
        let outer = block(&mut m, (0.0, 0.0, 0.0), (24.0, 16.0, t));
        let cut = block(&mut m, (w, w, -1.0), (18.0, 10.0, t + 2.0));
        let s = ogeom_bool::cut(&mut m, &outer, &cut, T).unwrap().shape;
        let specs: Vec<(Shape, Chamfer)> = top_edges(&m, &s, t, d)
            .into_iter()
            .filter(|(e, _)| {
                let bb = ogeom_algo::shape_bounds(&m, e, T).unwrap();
                let (l, h) = (bb.low().unwrap(), bb.high().unwrap());
                // Not the hole's back side, on y = 13 from x = 3 to 21.
                !((l.y - 13.0).abs() < 1e-6 && (h.y - 13.0).abs() < 1e-6 && l.x > 1.0)
            })
            .collect();
        assert_eq!(specs.len(), 7);
        let specs: Vec<(Shape, Chamfer)> = shuffled(specs.len(), seed)
            .iter()
            .map(|i| specs[*i].clone())
            .collect();
        let built = specs
            .iter()
            .fold(ogeom_fillet::BlendRequest::new(), |r, (e, s)| {
                r.edge(e.clone(), s.clone())
            })
            .build(&mut m, &s, T)
            .unwrap();
        let found = ogeom_algo::check(&m, &built.shape, T).unwrap();
        assert!(found.is_valid(), "{:?}", found.problems);
        assert!(!folded(&m, &built.shape), "folded");
        let got = volume(&m, &built.shape);
        assert!(
            (got - want).abs() <= 1e-9 * want,
            "volume {got} against {want}"
        );
        for (e, _) in &specs {
            assert_eq!(built.history.generated(e).len(), 1, "an edge's bevel");
        }
        let k = key(&m, &built.shape).1;
        match &first {
            None => first = Some(k),
            Some(held) => assert!(*held == k, "order {seed} differs"),
        }
    }
}

/// The frame of the mitred-ridge test, every top edge chamfered 2 (the top
/// consumed, its webs ridged) and the hole's four upright edges, concave,
/// chamfered 1: each hole corner mixes the top's convex bevels with the
/// upright's fill, which the rings cannot place against the hole's group,
/// and the one-boolean fallback builds it (ADR 0001, amendment "M5a"),
/// each fill closed under its corner's facet. Valid, nothing folded, every
/// edge generating its bevel, the same corners to the bit in three orders.
/// The volume, 566 17/54, is pinned: no closed form holds the ridged webs
/// and the fills together, but the fallback's pieces are the rings' (on
/// the same frame chamfered 1 on top, unconsumed, the rings and the
/// fallback both give 754 2/3), and the bounds hold: more than the 561 the
/// top's bevels leave, less than that with the four fills whole.
#[test]
fn a_frame_with_its_hole_s_uprights_chamfered_goes_through_the_one_boolean() {
    let (w, t, d) = (3.0, 4.0, 2.0);
    let want = 566.0 + 17.0 / 54.0;
    let mut first: Option<Vec<[u64; 3]>> = None;
    for seed in 0..3_u64 {
        let mut m = Model::new();
        let outer = block(&mut m, (0.0, 0.0, 0.0), (24.0, 16.0, t));
        let cut = block(&mut m, (w, w, -1.0), (18.0, 10.0, t + 2.0));
        let s = ogeom_bool::cut(&mut m, &outer, &cut, T).unwrap().shape;
        let mut specs: Vec<(Shape, Chamfer)> = top_edges(&m, &s, t, d);
        for e in explore_unique(&m, &s, ShapeType::Edge).unwrap() {
            let bb = ogeom_algo::shape_bounds(&m, &e, T).unwrap();
            let (l, h) = (bb.low().unwrap(), bb.high().unwrap());
            if h.z - l.z > 3.0 && l.x > 1.0 && h.x < 23.0 && l.y > 1.0 && h.y < 15.0 {
                specs.push((e, Chamfer::Symmetric(1.0)));
            }
        }
        assert_eq!(
            specs.len(),
            12,
            "the eight top edges and the hole's four uprights"
        );
        let specs: Vec<(Shape, Chamfer)> = shuffled(specs.len(), seed)
            .iter()
            .map(|i| specs[*i].clone())
            .collect();
        let built = specs
            .iter()
            .fold(ogeom_fillet::BlendRequest::new(), |r, (e, s)| {
                r.edge(e.clone(), s.clone())
            })
            .build(&mut m, &s, T)
            .unwrap();
        let found = ogeom_algo::check(&m, &built.shape, T).unwrap();
        assert!(found.is_valid(), "{:?}", found.problems);
        assert!(!folded(&m, &built.shape), "folded");
        let got = volume(&m, &built.shape);
        assert!(
            got > 561.0 && got < 561.0 + 4.0 * 2.0,
            "volume {got} outside its bounds"
        );
        assert!(
            (got - want).abs() <= 1e-9 * want,
            "volume {got} against {want}"
        );
        for (e, _) in &specs {
            assert_eq!(built.history.generated(e).len(), 1, "an edge's bevel");
        }
        let k = key(&m, &built.shape).1;
        match &first {
            None => first = Some(k),
            Some(held) => assert!(*held == k, "order {seed} differs"),
        }
    }
}

/// A plate 10 × 10 × 2, its top front edge chamfered 1 on the top and 3
/// down the 2 mm front: the bevel's contact runs past the front's far side
/// and the bevel rolls over onto the floor as a notch, its plane carrying
/// on (ADR 0001, amendment "M5b"). The plate is the box less the region
/// past that plane, z > 3 y - 1: 4/3 of section along its 10. Valid,
/// nothing folded, built by the rings with no boolean, the front gone and
/// the edge generating its bevel.
#[test]
fn a_bevel_past_its_face_rolls_over_as_a_notch() {
    let mut m = Model::new();
    let s = block(&mut m, (0.0, 0.0, 0.0), (10.0, 10.0, 2.0));
    let faces = explore_unique(&m, &s, ShapeType::Face).unwrap();
    let normal = |f: &Shape| ogeom_algo::face_normal(&m, f, T).unwrap().1;
    let top = faces.iter().find(|f| normal(f).z > 0.5).unwrap().clone();
    let front = faces.iter().find(|f| normal(f).y < -0.5).unwrap().clone();
    let edge = explore_unique(&m, &s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .find(|e| {
            let bb = ogeom_algo::shape_bounds(&m, e, T).unwrap();
            let (l, h) = (bb.low().unwrap(), bb.high().unwrap());
            l.z > 2.0 - 1e-6 && h.y < 1e-6 && h.x - l.x > 1.0
        })
        .unwrap();
    let spec = Chamfer::Distances {
        face: top,
        on_face: 1.0,
        on_other: 3.0,
    };
    let (built, work) = ogeom_bool::work::counted(|| {
        ogeom_fillet::BlendRequest::new()
            .edge(edge.clone(), spec)
            .build(&mut m, &s, T)
            .unwrap()
    });
    assert_eq!(work.face_pairs, 0, "built by the rings");
    let found = ogeom_algo::check(&m, &built.shape, T).unwrap();
    assert!(found.is_valid(), "{:?}", found.problems);
    assert!(!folded(&m, &built.shape), "folded");
    let want = 200.0 - 10.0 * 4.0 / 3.0;
    let got = volume(&m, &built.shape);
    assert!(
        (got - want).abs() <= 1e-9 * want,
        "volume {got} against {want}"
    );
    assert!(built.history.is_deleted(&front), "the front gone");
    assert_eq!(built.history.generated(&edge).len(), 1, "the bevel");
}

/// A box 20 × 20 × 6 with a void 10 × 1 × 1 inside it near its top front
/// edge, at x in [5, 15], y in [1, 2], z in [4, 5]: the edge chamfered 3
/// reaches into the void, a face it does not end at (non-local, ADR 0001,
/// amendment "M5a"). What the bevel takes there is already empty, so the
/// solid is the box chamfered alone less the void, by one boolean: the box
/// less the void and the bevel's prism (20 x 4.5), plus the part of the
/// void the bevel's prism holds (past z = y + 3: 10 x 1/2). Valid, nothing
/// folded, the edge generating its bevel.
#[test]
fn a_bevel_reaching_into_a_void_goes_through_the_one_boolean() {
    let mut m = Model::new();
    let outside = block(&mut m, (0.0, 0.0, 0.0), (20.0, 20.0, 6.0));
    let void = block(&mut m, (5.0, 1.0, 4.0), (10.0, 1.0, 1.0));
    let s = ogeom_bool::cut(&mut m, &outside, &void, T).unwrap().shape;
    assert_eq!(m.children_of(&s).unwrap().len(), 2, "a solid of two shells");
    let edge = explore_unique(&m, &s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .find(|e| {
            let bb = ogeom_algo::shape_bounds(&m, e, T).unwrap();
            let (l, h) = (bb.low().unwrap(), bb.high().unwrap());
            l.z > 6.0 - 1e-6 && h.y < 1e-6 && h.x - l.x > 19.0
        })
        .unwrap();
    let built = ogeom_fillet::BlendRequest::new()
        .edge(edge.clone(), Chamfer::Symmetric(3.0))
        .build(&mut m, &s, T)
        .unwrap();
    let found = ogeom_algo::check(&m, &built.shape, T).unwrap();
    assert!(found.is_valid(), "{:?}", found.problems);
    assert!(!folded(&m, &built.shape), "folded");
    let want = 2400.0 - 10.0 - 20.0 * 4.5 + 10.0 * 0.5;
    let got = volume(&m, &built.shape);
    assert!(
        (got - want).abs() <= 1e-9 * want,
        "volume {got} against {want}"
    );
    assert_eq!(built.history.generated(&edge).len(), 1, "the bevel");
}

/// The plate with a block standing on its top, its front top edge chamfered
/// 2 under the block's foot, asked mitred (`ChamferCorner::Point`): the
/// non-local test sends it to the one boolean too, each bevel its edge's
/// whole prism (amendment "M5a"). One bevel, so the plate less its prism
/// plus the block, exactly; the edge generating its bevel.
#[test]
fn a_mitred_bevel_reaching_under_a_block_goes_through_the_one_boolean() {
    let mut m = Model::new();
    let plate = block(&mut m, (0.0, 0.0, 0.0), (20.0, 10.0, 4.0));
    let boss = block(&mut m, (8.0, 1.0, 4.0), (4.0, 3.0, 2.0));
    let s = ogeom_bool::fuse(&mut m, &plate, &boss, T).unwrap().shape;
    let front: Vec<(Shape, Chamfer)> = explore_unique(&m, &s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            let bb = ogeom_algo::shape_bounds(&m, e, T).unwrap();
            let (l, h) = (bb.low().unwrap(), bb.high().unwrap());
            (l.z - 4.0).abs() < 1e-6 && (h.z - 4.0).abs() < 1e-6 && h.y < 1e-6
        })
        .map(|e| (e, Chamfer::Symmetric(2.0)))
        .collect();
    assert_eq!(front.len(), 1);
    let (built, work) = ogeom_bool::work::counted(|| {
        front
            .iter()
            .fold(ogeom_fillet::BlendRequest::new(), |r, (e, s)| {
                r.edge(e.clone(), s.clone())
            })
            .chamfer_corner(ChamferCorner::Point)
            .build(&mut m, &s, T)
            .unwrap()
    });
    assert!(work.face_pairs > 0, "built by the booleans");
    let found = ogeom_algo::check(&m, &built.shape, T).unwrap();
    assert!(found.is_valid(), "{:?}", found.problems);
    let want = 20.0 * 10.0 * 4.0 + 4.0 * 3.0 * 2.0 - 2.0 * 20.0;
    let got = volume(&m, &built.shape);
    assert!(
        (got - want).abs() <= 1e-9 * want,
        "volume {got} against {want}"
    );
    assert_eq!(built.history.generated(&front[0].0).len(), 1, "the bevel");
}

/// The top front edge of `s` (on y = 0 at height `z`, spanning x from `x0`
/// to `x1`) and the top face beside it.
fn front_top(m: &Model, s: &Shape, z: f64, (x0, x1): (f64, f64)) -> (Shape, Shape) {
    let edge = explore_unique(m, s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .find(|e| {
            let bb = ogeom_algo::shape_bounds(m, e, T).unwrap();
            let (l, h) = (bb.low().unwrap(), bb.high().unwrap());
            (l.z - z).abs() < 1e-6
                && (h.z - z).abs() < 1e-6
                && h.y.abs() < 1e-6
                && (l.x - x0).abs() < 1e-6
                && (h.x - x1).abs() < 1e-6
        })
        .unwrap();
    let top = explore_unique(m, s, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| {
            let (at, n) = ogeom_algo::face_normal(m, f, T).unwrap();
            n.z > 0.5
                && (at.z - z).abs() < 1e-6
                && explore_unique(m, f, ShapeType::Edge)
                    .unwrap()
                    .iter()
                    .any(|x| x.is_same(&edge))
        })
        .unwrap();
    (edge, top)
}

/// Guard, a wall rising at an edge's end: a plate 8 × 10 × 2 with a wall
/// 2 × 10 × 6 rising at its x = 8 end, the plate's top front edge chamfered
/// 1 along the top and 3 down the 2 mm front, so the bevel rolls over onto
/// the floor (ADR 0001, amendment "M5b"). The chamfer takes the material
/// between the edge and its bevel, its tool bounded by the bevel, the top's
/// and front's planes and the planes square to the edge at its ends, the
/// wall's face x = 8 among them: the wall is not cut. The plate loses its
/// section, the trapezoid 1 wide at the top and 1/3 at the floor, along 8.
#[test]
fn a_rolling_bevel_ending_at_a_rising_wall_leaves_the_wall() {
    let mut m = Model::new();
    let plate = block(&mut m, (0.0, 0.0, 0.0), (8.0, 10.0, 2.0));
    let wall = block(&mut m, (8.0, 0.0, 0.0), (2.0, 10.0, 6.0));
    let s = ogeom_bool::fuse(&mut m, &plate, &wall, T).unwrap().shape;
    let (edge, top) = front_top(&m, &s, 2.0, (0.0, 8.0));
    let spec = Chamfer::Distances {
        face: top,
        on_face: 1.0,
        on_other: 3.0,
    };
    let built = ogeom_fillet::BlendRequest::new()
        .edge(edge.clone(), spec)
        .build(&mut m, &s, T)
        .unwrap();
    let found = ogeom_algo::check(&m, &built.shape, T).unwrap();
    assert!(found.is_valid(), "{:?}", found.problems);
    let want = 160.0 + 120.0 - 8.0 * 4.0 / 3.0;
    let got = volume(&m, &built.shape);
    assert!(
        (got - want).abs() <= 1e-9 * want,
        "volume {got} against {want}"
    );
    assert_eq!(built.history.generated(&edge).len(), 1, "the bevel");
}

/// A block 20 × 20 × 10, its top front edge chamfered 12: past the 10 mm
/// front, whose foot is the block's convex bottom edge, so the bevel rolls
/// over it as a notch (ADR 0001, amendments "M5b" and "a bevel stops at a
/// concave floor"), not a refusal. What goes is the bevel's triangle, 12
/// along the top and 12 down, less the part of it below the bottom (2 by
/// 2), along 20: `20 (72 - 2) = 1400`.
#[test]
fn a_chamfer_wider_than_the_block_s_front_rolls_over_its_foot_as_a_notch() {
    let mut m = Model::new();
    let s = block(&mut m, (0.0, 0.0, 0.0), (20.0, 20.0, 10.0));
    let (edge, _) = front_top(&m, &s, 10.0, (0.0, 20.0));
    let specs = [(edge, Chamfer::Symmetric(12.0))];
    let built = specs
        .iter()
        .fold(ogeom_fillet::BlendRequest::new(), |r, (e, s)| {
            r.edge(e.clone(), s.clone())
        })
        .build_checked(&mut m, &s, T)
        .unwrap();
    let found = ogeom_algo::check(&m, &built.shape, T).unwrap();
    assert!(found.is_valid(), "{:?}", found.problems);
    let got = 4000.0 - volume(&m, &built.shape);
    assert!((got - 1400.0).abs() <= 1e-9 * 1400.0, "took {got}");
}

/// A slab 10 × 18 × 1 (y from -8) with a block 10 × 10 × 2 on it at y in
/// [0, 10]: the block's top front edge chamfered 1 along its top and 4
/// down its 2 mm front runs past the front's foot, a concave edge on the
/// slab, and its bevel would cut below the slab's top. That is refused by
/// name, naming the edge (ADR 0001, amendment "a bevel stops at a concave
/// floor"), where a front ending on a convex edge rolls over as a notch.
#[test]
fn a_bevel_running_down_its_front_past_a_floor_is_refused_by_name() {
    let mut m = Model::new();
    let slab = block(&mut m, (0.0, -8.0, 0.0), (10.0, 18.0, 1.0));
    let step = block(&mut m, (0.0, 0.0, 1.0), (10.0, 10.0, 2.0));
    let s = ogeom_bool::fuse(&mut m, &slab, &step, T).unwrap().shape;
    let (edge, top) = front_top(&m, &s, 3.0, (0.0, 10.0));
    let spec = Chamfer::Distances {
        face: top,
        on_face: 1.0,
        on_other: 4.0,
    };
    let refused = ogeom_fillet::BlendRequest::new()
        .edge(edge, spec)
        .build_checked(&mut m, &s, T)
        .unwrap_err();
    assert_eq!(refused.culprits, vec![0]);
    assert!(
        refused.error.to_string().contains("below the floor"),
        "{}",
        refused.error
    );
}

/// A block 20 × 20 × 10 with a step 20 × 5 × 1 on its top at its front:
/// the block's top back edge, the step's top back edge and an upright
/// chamfered 1.5 together. The step's back wall is 1 high and meets the
/// block's top at a concave edge, so its bevel would cut below that floor:
/// refused, naming that spec alone. At 1, the step's bevel reaches the
/// floor exactly and builds, taking `20 · 1²/2` alone.
#[test]
fn a_chamfer_wider_than_the_wall_under_it_is_refused_naming_its_edge() {
    let mut m = Model::new();
    let base = block(&mut m, (0.0, 0.0, 0.0), (20.0, 20.0, 10.0));
    let step = block(&mut m, (0.0, 0.0, 10.0), (20.0, 5.0, 1.0));
    let s = ogeom_bool::fuse(&mut m, &base, &step, T).unwrap().shape;
    let s = ogeom_heal::unify_same_domain(&mut m, &s, T)
        .unwrap()
        .0
        .shape;
    let s = ogeom_heal::merge_edges(&mut m, &s, T).unwrap().0.shape;
    let s = explore_unique(&m, &s, ShapeType::Solid).unwrap()[0].clone();
    let edges = explore_unique(&m, &s, ShapeType::Edge).unwrap();
    let find = |want: &dyn Fn(Point, Point) -> bool| {
        edges
            .iter()
            .find(|e| {
                let bb = ogeom_algo::shape_bounds(&m, e, T).unwrap();
                want(bb.low().unwrap(), bb.high().unwrap())
            })
            .unwrap()
            .clone()
    };
    let near = |a: f64, b: f64| (a - b).abs() < 1e-6;
    let back = find(&|l, h| near(l.y, 20.0) && near(h.z, 10.0) && near(l.z, 10.0));
    let wall = find(&|l, h| near(l.y, 5.0) && near(h.y, 5.0) && near(l.z, 11.0));
    let upright = find(&|l, h| near(l.x, 20.0) && near(l.y, 20.0) && h.z - l.z > 9.0);
    let specs = |d: f64| {
        [&back, &wall, &upright]
            .iter()
            .map(|e| ((*e).clone(), Chamfer::Symmetric(d)))
            .collect::<Vec<_>>()
    };
    let refused = specs(1.5)
        .iter()
        .fold(ogeom_fillet::BlendRequest::new(), |r, (e, s)| {
            r.edge(e.clone(), s.clone())
        })
        .build_checked(&mut m.clone(), &s, T)
        .unwrap_err();
    assert_eq!(refused.culprits, vec![1], "{}", refused.error);
    let before = volume(&m, &s);
    let built = ogeom_fillet::BlendRequest::new()
        .edge(wall, Chamfer::Symmetric(1.0))
        .build(&mut m, &s, T)
        .unwrap();
    let found = ogeom_algo::check(&m, &built.shape, T).unwrap();
    assert!(found.is_valid(), "{:?}", found.problems);
    let got = before - volume(&m, &built.shape);
    assert!((got - 10.0).abs() <= 1e-9 * 10.0, "took {got}");
}

/// An L-shaped plate 1 thick (the union of 10 × 4 and 4 × 10), the two top
/// edges at its reflex corner chamfered 1.5, past the 1 mm walls: each
/// tool takes, at height z, its edge's strip z + 0.5 wide (the bevel
/// y + z = 3.5, and x + z = 3.5), and at the reflex corner the two tools
/// run on past the vertex until they meet, taking the corner square
/// between the strips (ADR 0001, amendment "M5b"; as the rings mitre a
/// reflex corner without a notch). The plate less 6 of each strip and the
/// square: 64 - 12 - ∫(z + 0.5)² dz.
#[test]
fn rolling_bevels_meeting_at_a_reflex_corner_take_the_corner_square() {
    let mut m = Model::new();
    let a = block(&mut m, (0.0, 0.0, 0.0), (10.0, 4.0, 1.0));
    let b = block(&mut m, (0.0, 0.0, 0.0), (4.0, 10.0, 1.0));
    let s = ogeom_bool::fuse(&mut m, &a, &b, T).unwrap().shape;
    let asked: Vec<Shape> = explore_unique(&m, &s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            let bb = ogeom_algo::shape_bounds(&m, e, T).unwrap();
            let (l, h) = (bb.low().unwrap(), bb.high().unwrap());
            let along_x = (l.y - 4.0).abs() < 1e-6 && (h.y - 4.0).abs() < 1e-6 && l.x > 3.9;
            let along_y = (l.x - 4.0).abs() < 1e-6 && (h.x - 4.0).abs() < 1e-6 && l.y > 3.9;
            l.z > 0.5 && (along_x || along_y)
        })
        .collect();
    assert_eq!(asked.len(), 2, "the reflex corner's two top edges");
    let built = ogeom_fillet::BlendRequest::new()
        .chamfer(asked.iter().cloned(), 1.5)
        .build(&mut m, &s, T)
        .unwrap();
    let found = ogeom_algo::check(&m, &built.shape, T).unwrap();
    assert!(found.is_valid(), "{:?}", found.problems);
    assert!(!folded(&m, &built.shape), "folded");
    let want = 64.0 - 12.0 - (1.5_f64.powi(3) - 0.5_f64.powi(3)) / 3.0;
    let got = volume(&m, &built.shape);
    assert!(
        (got - want).abs() <= 1e-9 * want,
        "volume {got} against {want}"
    );
    for e in &asked {
        assert!(!built.history.generated(e).is_empty(), "its bevel");
    }
}

/// Three bevels at one vertex, one rolling, close with the facet through
/// their setback corners (ADR 0001, amendment "M5b"): an L-shaped prism,
/// its front x = 0 4 high for y in [0, 5] and 1 high (z in [3, 4]) beyond,
/// 10 deep. The corner (0, 0, 4) and its three edges are chamfered: the
/// front's top edge 1 along the top and 2 down the front, past the short
/// part of the front (it rolls over there); the left top edge and the
/// upright 1. Each tool is the region between its edge, its bevel and its
/// faces' planes, capped square at its ends. The facet is the plane through
/// the corners (1, 1, 4), (0, 1, 2) and (1, 0, 3), 2x + y - z = -1, and its
/// piece the tetrahedron it cuts from inside all three bevels on the
/// vertex's side. What goes is the union of the four, in common with the
/// prism's two boxes (which share only a face), by inclusion and exclusion
/// over convex polytopes: the prism less it, exactly.
#[test]
fn three_bevels_at_a_vertex_one_rolling_close_with_their_facet() {
    three_bevels_one_rolling(false, false);
}

/// The same corner with a ledge 13 × 5 × 3 under the short part of the
/// prism and 3 out in front of it (x in [-3, 10], y in [5, 10], z in
/// [0, 3]): the front's bevel runs past the short part's foot, a concave
/// edge on the ledge, and would cut below the ledge's top. Refused by name,
/// naming the front's spec (ADR 0001, amendment "a bevel stops at a
/// concave floor").
#[test]
fn three_bevels_at_a_vertex_rolling_onto_a_ledge_are_refused_by_name() {
    three_bevels_one_rolling(true, false);
}

/// The same corner on the prism with a boss of radius 1 and height 1
/// standing on its top at (7, 2), far from the corner: a solid with a
/// curved face, whose rings decline a rolling bevel. The corner goes to the
/// union of the tools and the facet's piece in one boolean: the same
/// material goes, exactly, and the boss (pi) stays whole.
#[test]
fn three_bevels_at_a_vertex_rolling_on_a_curved_solid_close_with_their_facet() {
    three_bevels_one_rolling(false, true);
}

/// [`three_bevels_at_a_vertex_one_rolling_close_with_their_facet`], with
/// a ledge under its short part (refused) or a boss on its top, or
/// neither.
fn three_bevels_one_rolling(ledge: bool, boss: bool) {
    use ogeom_math::Vector;
    let mut m = Model::new();
    let profile = [
        (0.0, 0.0),
        (5.0, 0.0),
        (5.0, 3.0),
        (10.0, 3.0),
        (10.0, 4.0),
        (0.0, 4.0),
    ];
    // The profile in (y, z), swept along x: the front is its face x = 0.
    let mut s = prism(&mut m, &profile, 10.0);
    if ledge {
        let shelf = block(&mut m, (-3.0, 5.0, 0.0), (13.0, 5.0, 3.0));
        s = ogeom_bool::fuse(&mut m, &s, &shelf, T).unwrap().shape;
    }
    if boss {
        let at = ogeom_math::Frame::new(
            Point::new(7.0, 2.0, 4.0),
            ogeom_math::Direction::Z,
            ogeom_math::Direction::X,
            T,
        )
        .unwrap();
        let post = ogeom_algo::make_cylinder(&mut m, at, 1.0, 1.0, T)
            .unwrap()
            .shape;
        s = ogeom_bool::fuse(&mut m, &s, &post, T).unwrap().shape;
    }
    let edges = explore_unique(&m, &s, ShapeType::Edge).unwrap();
    let find = |want: &dyn Fn(Point, Point) -> bool| {
        edges
            .iter()
            .find(|e| {
                let bb = ogeom_algo::shape_bounds(&m, e, T).unwrap();
                want(bb.low().unwrap(), bb.high().unwrap())
            })
            .unwrap()
            .clone()
    };
    let front = find(&|l, h| h.x.abs() < 1e-6 && l.z > 4.0 - 1e-6 && h.y > 9.0);
    let left = find(&|l, h| h.y.abs() < 1e-6 && l.z > 4.0 - 1e-6 && h.x > 9.0);
    let upright = find(&|l, h| h.x.abs() < 1e-6 && h.y.abs() < 1e-6 && h.z - l.z > 3.0);
    let top = explore_unique(&m, &s, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| {
            let (at, n) = ogeom_algo::face_normal(&m, f, T).unwrap();
            n.z > 0.5 && (at.z - 4.0).abs() < 1e-6
        })
        .unwrap();
    let specs = vec![
        (
            front.clone(),
            Chamfer::Distances {
                face: top,
                on_face: 1.0,
                on_other: 2.0,
            },
        ),
        (left.clone(), Chamfer::Symmetric(1.0)),
        (upright.clone(), Chamfer::Symmetric(1.0)),
    ];
    if ledge {
        let refused = specs
            .iter()
            .fold(ogeom_fillet::BlendRequest::new(), |r, (e, s)| {
                r.edge(e.clone(), s.clone())
            })
            .build_checked(&mut m, &s, T)
            .unwrap_err();
        assert_eq!(refused.culprits, vec![0], "{}", refused.error);
        return;
    }
    let built = specs
        .iter()
        .fold(ogeom_fillet::BlendRequest::new(), |r, (e, s)| {
            r.edge(e.clone(), s.clone())
        })
        .build(&mut m, &s, T)
        .unwrap();
    let found = ogeom_algo::check(&m, &built.shape, T).unwrap();
    assert!(found.is_valid(), "{:?}", found.problems);
    // Unit normals: the polytope's volume reads offsets as distances.
    let p = |x: f64, y: f64, z: f64, o: f64| {
        let n = Vector::new(x, y, z);
        (n / n.magnitude(), o / n.magnitude())
    };
    let near = vec![
        p(-1.0, 0.0, 0.0, 0.0),
        p(1.0, 0.0, 0.0, 10.0),
        p(0.0, -1.0, 0.0, 0.0),
        p(0.0, 1.0, 0.0, 5.0),
        p(0.0, 0.0, -1.0, 0.0),
        p(0.0, 0.0, 1.0, 4.0),
    ];
    let far = vec![
        p(-1.0, 0.0, 0.0, 0.0),
        p(1.0, 0.0, 0.0, 10.0),
        p(0.0, -1.0, 0.0, -5.0),
        p(0.0, 1.0, 0.0, 10.0),
        p(0.0, 0.0, -1.0, -3.0),
        p(0.0, 0.0, 1.0, 4.0),
    ];
    // The front's tool: x >= 0, z <= 4, x <= (z - 2) / 2, y in [0, 10].
    let front_tool = vec![
        p(-1.0, 0.0, 0.0, 0.0),
        p(0.0, 0.0, 1.0, 4.0),
        p(2.0, 0.0, -1.0, -2.0),
        p(0.0, -1.0, 0.0, 0.0),
        p(0.0, 1.0, 0.0, 10.0),
    ];
    // The left's: y >= 0, z <= 4, y <= z - 3, x in [0, 10].
    let left_tool = vec![
        p(0.0, -1.0, 0.0, 0.0),
        p(0.0, 0.0, 1.0, 4.0),
        p(0.0, 1.0, -1.0, -3.0),
        p(-1.0, 0.0, 0.0, 0.0),
        p(1.0, 0.0, 0.0, 10.0),
    ];
    // The upright's: x, y >= 0, x + y <= 1, z in [0, 4].
    let upright_tool = vec![
        p(-1.0, 0.0, 0.0, 0.0),
        p(0.0, -1.0, 0.0, 0.0),
        p(1.0, 1.0, 0.0, 1.0),
        p(0.0, 0.0, -1.0, 0.0),
        p(0.0, 0.0, 1.0, 4.0),
    ];
    // The facet's piece: 2x + y - z <= -1, inside each bevel.
    let facet = vec![
        p(2.0, 1.0, -1.0, -1.0),
        p(-2.0, 0.0, 1.0, 2.0),
        p(0.0, -1.0, 1.0, 3.0),
        p(-1.0, -1.0, 0.0, -1.0),
    ];
    let tools = [front_tool, left_tool, upright_tool, facet];
    let mut taken = 0.0;
    for mask in 1_u32..16 {
        let mut planes: Vec<(Vector, f64)> = Vec::new();
        for (k, tool) in tools.iter().enumerate() {
            if mask & (1 << k) != 0 {
                planes.extend(tool.iter().copied());
            }
        }
        let sign = if mask.count_ones() % 2 == 1 {
            1.0
        } else {
            -1.0
        };
        for solid in [&near, &far] {
            let mut all = planes.clone();
            all.extend(solid.iter().copied());
            // Each plane once: the polytope counts a face per plane.
            let mut once: Vec<(Vector, f64)> = Vec::new();
            for (n, o) in all {
                if !once
                    .iter()
                    .any(|(m, q)| (*m - n).magnitude() < 1e-12 && (q - o).abs() < 1e-12)
                {
                    once.push((n, o));
                }
            }
            taken += sign * convex_polytope(&once).0;
        }
    }
    let post = if boss { std::f64::consts::PI } else { 0.0 };
    let want = 250.0 + post - taken;
    let got = ogeom_algo::volume_properties(
        &m,
        &built.shape,
        ogeom_mesh::Deflection {
            chord: 1e-6,
            ..ogeom_mesh::Deflection::default()
        },
        T,
    )
    .unwrap()
    .mass;
    let bar = if boss { 1e-7 } else { 1e-9 };
    assert!(
        (got - want).abs() <= bar * want,
        "volume {got} against {want}"
    );
    for (e, _) in &specs {
        assert!(!built.history.generated(e).is_empty(), "its bevel");
    }
}

/// Concave bevels meeting at reflex corners, rolling (ADR 0001, amendment
/// "M5b"): a box 10 × 4 × 1 standing on a plate 20 × 20 × 1, its four foot
/// edges chamfered 1.5, up past the box's 1 mm walls. Each fill's tool is
/// the room between its two faces' planes and its bevel, fused; at each of
/// the box's corners the plate's top turns three quarters round it, and the
/// two tools run on past the vertex until they meet, the corner piece
/// mitring them. At height z in [1, 2.5] the fills hold the box's footprint
/// grown by 2.5 - z, its corners square, less the footprint: the integral
/// of (10 + 2d)(4 + 2d) - 40 over d in [0, 1.5], 36, exactly.
#[test]
fn concave_rolling_bevels_at_reflex_corners_meet_in_their_corner_pieces() {
    let mut m = Model::new();
    let plate = block(&mut m, (0.0, 0.0, 0.0), (20.0, 20.0, 1.0));
    let boss = block(&mut m, (5.0, 5.0, 1.0), (10.0, 4.0, 1.0));
    let s = ogeom_bool::fuse(&mut m, &plate, &boss, T).unwrap().shape;
    let feet: Vec<Shape> = explore_unique(&m, &s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            let bb = ogeom_algo::shape_bounds(&m, e, T).unwrap();
            let (l, h) = (bb.low().unwrap(), bb.high().unwrap());
            (l.z - 1.0).abs() < 1e-6
                && (h.z - 1.0).abs() < 1e-6
                && l.x > 5.0 - 1e-6
                && h.x < 15.0 + 1e-6
                && l.y > 5.0 - 1e-6
                && h.y < 9.0 + 1e-6
        })
        .collect();
    assert_eq!(feet.len(), 4, "the box's four foot edges");
    let built = ogeom_fillet::BlendRequest::new()
        .chamfer(feet.iter().cloned(), 1.5)
        .build(&mut m, &s, T)
        .unwrap();
    let found = ogeom_algo::check(&m, &built.shape, T).unwrap();
    assert!(found.is_valid(), "{:?}", found.problems);
    let want = 400.0 + 40.0 + 36.0;
    let got = volume(&m, &built.shape);
    assert!(
        (got - want).abs() <= 1e-9 * want,
        "volume {got} against {want}"
    );
    for e in &feet {
        assert!(!built.history.generated(e).is_empty(), "its fill");
    }
}

/// The edges of `s` with an end at `v`.
fn edges_at_point(m: &Model, s: &Shape, v: Point) -> Vec<Shape> {
    explore_unique(m, s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            let (a, b) = ogeom_algo::edge_vertices(m, e).unwrap().unwrap();
            [a, b].iter().any(|x| {
                m.node(x)
                    .unwrap()
                    .data()
                    .as_vertex()
                    .unwrap()
                    .point
                    .distance(v)
                    < 1e-9
            })
        })
        .collect()
}

/// A slab 20 × 20 × 1 carrying a rib x in [3, 7], y in [3, 6], 3 high,
/// and, where `lip`, a lip 6 × 3 × 0.3 out of its front at x in [12, 18],
/// y in [-3, 0], z in [0.7, 1].
fn ribbed_slab(m: &mut Model, lip: bool) -> Shape {
    let mut s = block(m, (0.0, 0.0, 0.0), (20.0, 20.0, 1.0));
    let rib = block(m, (3.0, 3.0, 1.0), (4.0, 3.0, 3.0));
    s = ogeom_bool::fuse(m, &s, &rib, T).unwrap().shape;
    if lip {
        let l = block(m, (12.0, -3.0, 0.7), (6.0, 3.0, 0.3));
        s = ogeom_bool::fuse(m, &s, &l, T).unwrap().shape;
    }
    s
}

/// A corner of bevels of both kinds through the rolling route (ADR 0001,
/// amendment "mixed rolling corners"): at the rib's foot (7, 3, 1) its
/// upright edge (convex) and its two foot edges (concave) chamfered 0.5,
/// with the lip's top front edge, which rolls over the lip's 0.3 front as a
/// notch, so the request goes to the union of local tools. The corner
/// closes as the rings close it on the slab without the lip: the facet
/// through the setback corners, the vertex's side of it kept (as two of
/// its three bevels keep), the upright's tool sparing that side and the
/// foot's tools the far one. Within a box round the corner the two results
/// differ by nothing either way, and what the request takes is what the
/// corner takes alone plus what the lip's edge takes alone. Before, the
/// corner was refused by name ("some convex and some concave").
#[test]
fn a_rolling_corner_of_two_concave_bevels_and_a_convex_one_closes_as_the_rings_close_it() {
    let d = 0.5;
    let v = Point::new(7.0, 3.0, 1.0);
    let lip_edge = |m: &Model, s: &Shape| -> Shape {
        explore_unique(m, s, ShapeType::Edge)
            .unwrap()
            .into_iter()
            .find(|e| {
                let bb = ogeom_algo::shape_bounds(m, e, T).unwrap();
                let (l, h) = (bb.low().unwrap(), bb.high().unwrap());
                (l.y + 3.0).abs() < 1e-6
                    && (h.y + 3.0).abs() < 1e-6
                    && (l.z - 1.0).abs() < 1e-6
                    && (h.z - 1.0).abs() < 1e-6
                    && h.x - l.x > 5.0
            })
            .unwrap()
    };
    let mut m = Model::new();
    // The corner alone, by the rings.
    let plain = ribbed_slab(&mut m, false);
    let corner = edges_at_point(&m, &plain, v);
    assert_eq!(corner.len(), 3);
    let rings = ogeom_fillet::BlendRequest::new()
        .chamfer(corner.iter().cloned(), d)
        .build(&mut m, &plain, T)
        .unwrap()
        .shape;
    let corner_takes = volume(&m, &plain) - volume(&m, &rings);
    // The lip's edge alone.
    let lipped = ribbed_slab(&mut m, true);
    let lip = lip_edge(&m, &lipped);
    let alone = ogeom_fillet::BlendRequest::new()
        .chamfer(std::slice::from_ref(&lip).iter().cloned(), d)
        .build(&mut m, &lipped, T)
        .unwrap()
        .shape;
    let lip_takes = volume(&m, &lipped) - volume(&m, &alone);
    // Both, through the rolling route.
    let mut asked = edges_at_point(&m, &lipped, v);
    asked.push(lip);
    let built = ogeom_fillet::BlendRequest::new()
        .chamfer(asked.iter().cloned(), d)
        .build(&mut m, &lipped, T)
        .unwrap();
    let found = ogeom_algo::check(&m, &built.shape, T).unwrap();
    assert!(found.is_valid(), "{:?}", found.problems);
    let takes = volume(&m, &lipped) - volume(&m, &built.shape);
    let want = corner_takes + lip_takes;
    assert!(
        (takes - want).abs() <= 1e-9 * volume(&m, &lipped),
        "{takes} against {want}"
    );
    let round = block(&mut m, (5.0, 1.0, 0.0), (4.0, 4.0, 3.0));
    let here = ogeom_bool::common(&mut m, &built.shape, &round, T)
        .unwrap()
        .shape;
    let there = ogeom_bool::common(&mut m, &rings, &round, T).unwrap().shape;
    for (a, b) in [(&here, &there), (&there, &here)] {
        let apart = ogeom_bool::cut(&mut m, a, b, T).unwrap().shape;
        assert!(
            volume(&m, &apart) <= 1e-9,
            "the corners differ by {}",
            volume(&m, &apart)
        );
    }
    for e in &asked {
        assert!(!built.history.generated(e).is_empty(), "its bevel");
    }
}

/// The convex polytope `{x : n·x <= c}` over `planes`, as
/// [`convex_polytope`] reads it: its volume and the mean of its corners, a
/// point inside it. `None` where it holds no volume.
fn polytope_cell(planes: &[(ogeom_math::Vector, f64)]) -> Option<(f64, ogeom_math::Vector)> {
    use ogeom_math::Vector;
    let (volume, _) = convex_polytope(planes);
    if volume <= 1e-12 {
        return None;
    }
    let mut corners: Vec<Vector> = Vec::new();
    for i in 0..planes.len() {
        for j in i + 1..planes.len() {
            for k in j + 1..planes.len() {
                let (a, b, c) = (planes[i], planes[j], planes[k]);
                let det = a.0.dot(b.0.cross(c.0));
                if det.abs() < 1e-12 {
                    continue;
                }
                let x = (b.0.cross(c.0) * a.1 + c.0.cross(a.0) * b.1 + a.0.cross(b.0) * c.1) / det;
                if planes.iter().all(|(n, o)| n.dot(x) <= o + 1e-9)
                    && !corners.iter().any(|y| (*y - x).magnitude() < 1e-9)
                {
                    corners.push(x);
                }
            }
        }
    }
    #[allow(clippy::cast_precision_loss)]
    let n = corners.len() as f64;
    let inside = corners.iter().fold(Vector::ZERO, |s, x| s + *x) / n;
    Some((volume, inside))
}

/// The volume of what `keep` holds within the box `bound`: the box cut
/// into convex cells by every plane of `cuts`, each cell kept or not as its
/// inside point is. Exact where `keep` is constant on each cell (every face
/// it reads among `cuts`). Normals need not be unit.
fn kept_volume(
    bound: &[(ogeom_math::Vector, f64)],
    cuts: &[(ogeom_math::Vector, f64)],
    keep: &dyn Fn(ogeom_math::Vector) -> bool,
) -> f64 {
    // The helper reads offsets as distances: every normal a unit one.
    let unit = |(n, c): (ogeom_math::Vector, f64)| (n / n.magnitude(), c / n.magnitude());
    let mut cells: Vec<Vec<(ogeom_math::Vector, f64)>> =
        vec![bound.iter().copied().map(unit).collect()];
    for (n, c) in cuts.iter().copied().map(unit) {
        let mut split = Vec::with_capacity(cells.len() * 2);
        for cell in cells {
            for side in [(n, c), (-n, -c)] {
                let mut child = cell.clone();
                child.push(side);
                if polytope_cell(&child).is_some() {
                    split.push(child);
                }
            }
        }
        cells = split;
    }
    cells
        .iter()
        .filter_map(|cell| polytope_cell(cell))
        .filter(|(_, inside)| keep(*inside))
        .map(|(volume, _)| volume)
        .sum()
}

/// The corner of [`a_rolling_corner_of_two_concave_bevels_and_a_convex_one_closes_as_the_rings_close_it`]
/// rolling itself: a slab 10 × 10 × 1, a rib x in [3, 7], y in [3, 4], 3
/// high, the upright at (7, 3) and the two foot edges there chamfered 1.5,
/// so the upright's bevel x - y = 2.5 runs past the rib's 1 wide end. The
/// result against the rule of ADR 0001's amendment "mixed rolling corners",
/// read by half-spaces alone:
/// - the foot bevels' fills, between their faces and z - y = -0.5 over
///   x in [3, 7], and x + z = 9.5 over y in [3, 4];
/// - the upright's cut, between x = 7, y = 3, its bevel and its caps z = 1
///   and z = 4;
/// - the facet through the setback corners (8.5, 1.5, 1), (5.5, 3, 2.5)
///   and (7, 4.5, 2.5), x - y + 3z = 10, and its cells inside every bevel:
///   the vertex's side fused where it lies outside the solid (two of the
///   three bevels fill), the cut sparing it, the fills sparing the far one.
///
/// What the solid keeps within a box round the rib is summed over the cells
/// of every plane involved, exactly: the result's volume is the solid's
/// less what it held there plus that. Each edge generates its bevel.
#[test]
fn a_corner_of_rolling_bevels_of_both_kinds_keeps_what_the_facet_rule_keeps() {
    use ogeom_math::Vector;
    let mut m = Model::new();
    let slab = block(&mut m, (0.0, 0.0, 0.0), (10.0, 10.0, 1.0));
    let rib = block(&mut m, (3.0, 3.0, 1.0), (4.0, 1.0, 3.0));
    let thin = ogeom_bool::fuse(&mut m, &slab, &rib, T).unwrap().shape;
    let asked = edges_at_point(&m, &thin, Point::new(7.0, 3.0, 1.0));
    assert_eq!(asked.len(), 3);
    let built = ogeom_fillet::BlendRequest::new()
        .chamfer(asked.iter().cloned(), 1.5)
        .build(&mut m, &thin, T)
        .unwrap();
    let found = ogeom_algo::check(&m, &built.shape, T).unwrap();
    assert!(found.is_valid(), "{:?}", found.problems);
    for e in &asked {
        assert!(!built.history.generated(e).is_empty(), "its bevel");
    }
    let v = |x: f64, y: f64, z: f64| Vector::new(x, y, z);
    let in_solid = |p: Vector| {
        let slab = (0.0..=10.0).contains(&p.x)
            && (0.0..=10.0).contains(&p.y)
            && (0.0..=1.0).contains(&p.z);
        let rib =
            (3.0..=7.0).contains(&p.x) && (3.0..=4.0).contains(&p.y) && (1.0..=4.0).contains(&p.z);
        slab || rib
    };
    let facet = |p: Vector| p.x - p.y + 3.0 * p.z;
    let inside_bevels = |p: Vector| p.x - p.y >= 2.5 && p.z - p.y <= -0.5 && p.x + p.z <= 9.5;
    let near = |p: Vector| inside_bevels(p) && facet(p) <= 10.0;
    let far = |p: Vector| inside_bevels(p) && facet(p) >= 10.0;
    let fill_x =
        |p: Vector| p.y <= 3.0 && p.z >= 1.0 && p.z - p.y <= -0.5 && (3.0..=7.0).contains(&p.x);
    let fill_y =
        |p: Vector| p.x >= 7.0 && p.z >= 1.0 && p.x + p.z <= 9.5 && (3.0..=4.0).contains(&p.y);
    let cut =
        |p: Vector| p.x <= 7.0 && p.y >= 3.0 && p.x - p.y >= 2.5 && (1.0..=4.0).contains(&p.z);
    let kept = |p: Vector| {
        let filled = in_solid(p) || ((fill_x(p) || fill_y(p)) && !far(p)) || near(p);
        filled && !(cut(p) && !near(p))
    };
    let bound = [
        (v(-1.0, 0.0, 0.0), -2.0),
        (v(1.0, 0.0, 0.0), 10.0),
        (v(0.0, -1.0, 0.0), 0.0),
        (v(0.0, 1.0, 0.0), 6.0),
        (v(0.0, 0.0, -1.0), 0.0),
        (v(0.0, 0.0, 1.0), 5.0),
    ];
    let cuts = [
        (v(1.0, 0.0, 0.0), 3.0),
        (v(1.0, 0.0, 0.0), 7.0),
        (v(0.0, 1.0, 0.0), 3.0),
        (v(0.0, 1.0, 0.0), 4.0),
        (v(0.0, 0.0, 1.0), 1.0),
        (v(0.0, 0.0, 1.0), 4.0),
        (v(1.0, -1.0, 0.0), 2.5),
        (v(0.0, -1.0, 1.0), -0.5),
        (v(1.0, 0.0, 1.0), 9.5),
        (v(1.0, -1.0, 3.0), 10.0),
    ];
    let before = kept_volume(&bound, &cuts, &in_solid);
    let after = kept_volume(&bound, &cuts, &kept);
    let want = volume(&m, &thin) - before + after;
    let got = volume(&m, &built.shape);
    assert!((got - want).abs() <= 1e-9 * want, "{got} against {want}");
}

/// A bevel beside a rolling one on a face that is not convex: a block
/// 20 × 20 × 4 with a slot 4 wide and 2 deep from its front (x in [3, 7],
/// y < 3, z > 2), and a lip 6 × 3 × 0.3 out of its front flush with its
/// top (x in [12, 18], y in [-3, 0], z in [3.7, 4]), so the top is one face
/// round the slot and over the lip. The slot's top back edge (y = 3) and
/// the lip's top front edge (y = -3) chamfered 0.5: the lip's rolls over
/// its 0.3 front as a notch, so the request takes the union of local tools.
/// The top's other vertices stand either side of the slot's back edge's
/// line, and read from them its bevel ran the wrong way and the request was
/// refused ("runs past its face"); each strip now reads the way into its
/// face on the face. What goes is the slot edge's 0.5²/2 × 4 = 0.5 and the
/// lip's notch, 6 × ∫ (z - 3.5) dz over [3.7, 4] = 0.63.
#[test]
fn a_bevel_on_a_face_round_a_slot_beside_a_rolling_bevel_runs_into_its_face() {
    let mut m = Model::new();
    let solid = block(&mut m, (0.0, 0.0, 0.0), (20.0, 20.0, 4.0));
    let slot = block(&mut m, (3.0, -1.0, 2.0), (4.0, 4.0, 3.0));
    let s = ogeom_bool::cut(&mut m, &solid, &slot, T).unwrap().shape;
    let lip = block(&mut m, (12.0, -3.0, 3.7), (6.0, 3.0, 0.3));
    let s = ogeom_bool::fuse(&mut m, &s, &lip, T).unwrap().shape;
    let along = |m: &Model, y: f64, x0: f64, x1: f64| -> Shape {
        explore_unique(m, &s, ShapeType::Edge)
            .unwrap()
            .into_iter()
            .find(|e| {
                let bb = ogeom_algo::shape_bounds(m, e, T).unwrap();
                let (l, h) = (bb.low().unwrap(), bb.high().unwrap());
                (l.y - y).abs() < 1e-6
                    && (h.y - y).abs() < 1e-6
                    && (l.z - 4.0).abs() < 1e-6
                    && (h.z - 4.0).abs() < 1e-6
                    && (l.x - x0).abs() < 1e-6
                    && (h.x - x1).abs() < 1e-6
            })
            .unwrap()
    };
    let asked = [along(&m, 3.0, 3.0, 7.0), along(&m, -3.0, 12.0, 18.0)];
    let built = ogeom_fillet::BlendRequest::new()
        .chamfer(asked.iter().cloned(), 0.5)
        .build(&mut m, &s, T)
        .unwrap();
    let found = ogeom_algo::check(&m, &built.shape, T).unwrap();
    assert!(found.is_valid(), "{:?}", found.problems);
    let want = volume(&m, &s) - 0.5 - 0.63;
    let got = volume(&m, &built.shape);
    assert!((got - want).abs() <= 1e-9 * want, "{got} against {want}");
    for e in &asked {
        assert!(!built.history.generated(e).is_empty(), "its bevel");
    }
}

/// A corner of rolling bevels of both kinds, two of them cutting: a block
/// 7.4 × 10 × 4 with a slot x in [3, 7], y < 3, z > 2 from its front, the
/// slot's top back corner (7, 3, 4) and its three edges chamfered 0.5. The
/// top's strip beside the slot is 0.4 wide, so the top side edge's bevel
/// z - x = -3.5 rolls over the block's side x = 7.4; the top back edge's
/// bevel is z - y = 0.5, the slot's upright (concave) fills to
/// x + y = 9.5. The facet through the setback corners (7.5, 3.5, 4),
/// (6.5, 3, 3.5) and (7, 2.5, 3.5) is -x - y + 3z = 1; its vertex's side
/// inside every bevel is cut within the solid (two of the three bevels
/// cut), the fill sparing it, the cuts sparing the far side (ADR 0001,
/// amendment "mixed rolling corners"). What the block keeps within a box
/// round the corner, summed over the convex cells of every plane
/// involved, gives the result's volume exactly. Through the union of local
/// tools (booleans counted).
#[test]
fn a_corner_of_rolling_bevels_two_cutting_keeps_what_the_facet_rule_keeps() {
    use ogeom_math::Vector;
    let mut m = Model::new();
    let solid = block(&mut m, (0.0, 0.0, 0.0), (7.4, 10.0, 4.0));
    let slot = block(&mut m, (3.0, -1.0, 2.0), (4.0, 4.0, 3.0));
    let s = ogeom_bool::cut(&mut m, &solid, &slot, T).unwrap().shape;
    let asked = edges_at_point(&m, &s, Point::new(7.0, 3.0, 4.0));
    assert_eq!(asked.len(), 3);
    let (built, work) = ogeom_bool::work::counted(|| {
        ogeom_fillet::BlendRequest::new()
            .chamfer(asked.iter().cloned(), 0.5)
            .build(&mut m, &s, T)
            .unwrap()
    });
    assert!(work.face_pairs > 0, "through the union of local tools");
    let found = ogeom_algo::check(&m, &built.shape, T).unwrap();
    assert!(found.is_valid(), "{:?}", found.problems);
    for e in &asked {
        assert!(!built.history.generated(e).is_empty(), "its bevel");
    }
    let v = |x: f64, y: f64, z: f64| Vector::new(x, y, z);
    let in_solid = |p: Vector| {
        let block =
            (0.0..=7.4).contains(&p.x) && (0.0..=10.0).contains(&p.y) && (0.0..=4.0).contains(&p.z);
        let slot = (3.0..=7.0).contains(&p.x) && p.y <= 3.0 && p.z >= 2.0;
        block && !slot
    };
    let facet = |p: Vector| -p.x - p.y + 3.0 * p.z;
    let inside_bevels = |p: Vector| p.z - p.y >= 0.5 && p.z - p.x >= -3.5 && p.x + p.y >= 9.5;
    let near = |p: Vector| inside_bevels(p) && facet(p) >= 1.0;
    let far = |p: Vector| inside_bevels(p) && facet(p) <= 1.0;
    let back =
        |p: Vector| p.y >= 3.0 && p.z <= 4.0 && p.z - p.y >= 0.5 && (3.0..=7.0).contains(&p.x);
    let side =
        |p: Vector| p.x >= 7.0 && p.z <= 4.0 && p.z - p.x >= -3.5 && (0.0..=3.0).contains(&p.y);
    let fill =
        |p: Vector| p.x <= 7.0 && p.y <= 3.0 && p.x + p.y >= 9.5 && (2.0..=4.0).contains(&p.z);
    let kept = |p: Vector| {
        let filled = in_solid(p) || (fill(p) && !near(p));
        let cut = ((back(p) || side(p)) && !far(p)) || (near(p) && in_solid(p));
        filled && !cut
    };
    let bound = [
        (v(-1.0, 0.0, 0.0), -2.0),
        (v(1.0, 0.0, 0.0), 7.4),
        (v(0.0, -1.0, 0.0), 0.0),
        (v(0.0, 1.0, 0.0), 6.0),
        (v(0.0, 0.0, -1.0), -1.0),
        (v(0.0, 0.0, 1.0), 4.0),
    ];
    let cuts = [
        (v(1.0, 0.0, 0.0), 3.0),
        (v(1.0, 0.0, 0.0), 7.0),
        (v(0.0, 1.0, 0.0), 3.0),
        (v(0.0, 0.0, 1.0), 2.0),
        (v(0.0, -1.0, 1.0), 0.5),
        (v(-1.0, 0.0, 1.0), -3.5),
        (v(1.0, 1.0, 0.0), 9.5),
        (v(-1.0, -1.0, 3.0), 1.0),
    ];
    let before = kept_volume(&bound, &cuts, &in_solid);
    let after = kept_volume(&bound, &cuts, &kept);
    let want = volume(&m, &s) - before + after;
    let got = volume(&m, &built.shape);
    assert!((got - want).abs() <= 1e-9 * want, "{got} against {want}");
}

/// A slab 10 high whose top, in plan, narrows from 12 deep at x = 0 to
/// `end` deep at x = 20 (its back the line between), its top front edge
/// chamfered 6. Where the top is less than 6 deep the bevel's leg runs off
/// it over the back's top edge, a convex edge, so the bevel rolls over as
/// a notch (ADR 0001, amendment "M5b"); with `end` 0 the top ends in a
/// point. The slab is convex, so what goes is all of it above the bevel
/// plane `z = y + 4`: at depth `w` a section of `6w − w²/2` while `w < 6`,
/// 18 past it, with `w` running linearly in `x`.
#[test]
fn a_chamfer_wider_than_a_top_that_narrows_or_ends_rolls_over_its_back() {
    for end in [4.0_f64, 0.0] {
        let mut m = Model::new();
        let mut outline = vec![(0.0, 0.0), (20.0, 0.0)];
        if end > 0.0 {
            outline.push((20.0, end));
        }
        outline.push((0.0, 12.0));
        let s = slab(&mut m, &outline, 10.0);
        let (edge, _) = front_top(&m, &s, 10.0, (0.0, 20.0));
        let specs = [(edge, Chamfer::Symmetric(6.0))];
        let built = specs
            .iter()
            .fold(ogeom_fillet::BlendRequest::new(), |r, (e, s)| {
                r.edge(e.clone(), s.clone())
            })
            .build_checked(&mut m, &s, T)
            .unwrap();
        let found = ogeom_algo::check(&m, &built.shape, T).unwrap();
        assert!(found.is_valid(), "end {end}: {:?}", found.problems);
        // `w = 12 − k x`; deeper than 6 up to x = 6 / k, then the section's
        // antiderivative in `w` from 6 down to `end`, over `dx = dw / k`.
        let k = (12.0 - end) / 20.0;
        let section = |w: f64| 3.0 * w * w - w * w * w / 6.0;
        let want = 18.0 * 6.0 / k + (section(6.0) - section(end)) / k;
        let got = 10.0 * 0.5 * (12.0 + end) * 20.0 - volume(&m, &built.shape);
        assert!(
            (got - want).abs() <= 1e-9 * want,
            "end {end}: took {got} against {want}"
        );
    }
}

/// A slab 20 × 12 × 10 with a block 10 × 8 × 5 standing on its top at the
/// back of its right half (x in [10, 20], y in [4, 12]): there the top
/// ends 4 deep at the block's foot, a concave edge. The top front edge
/// chamfered 6 would have its leg cross that foot and its bevel cut under
/// the block, so it is refused by name (ADR 0001, amendment "a bevel stops
/// at a concave floor"). At 4 the leg reaches the foot exactly and the
/// bevel builds, taking its prism `20 · 4²/2 = 160`.
#[test]
fn a_chamfer_wider_than_a_top_that_ends_at_a_wall_s_foot_is_refused_by_name() {
    let part = |m: &mut Model| {
        let base = block(m, (0.0, 0.0, 0.0), (20.0, 12.0, 10.0));
        let boss = block(m, (10.0, 4.0, 10.0), (10.0, 8.0, 5.0));
        ogeom_bool::fuse(m, &base, &boss, T).unwrap().shape
    };
    let mut m = Model::new();
    let s = part(&mut m);
    let (edge, _) = front_top(&m, &s, 10.0, (0.0, 20.0));
    let refused = ogeom_fillet::BlendRequest::new()
        .edge(edge, Chamfer::Symmetric(6.0))
        .build_checked(&mut m, &s, T)
        .unwrap_err();
    assert_eq!(refused.culprits, vec![0]);
    assert!(
        refused.error.to_string().contains("below the floor"),
        "{}",
        refused.error
    );

    let mut m = Model::new();
    let s = part(&mut m);
    let before = volume(&m, &s);
    let (edge, _) = front_top(&m, &s, 10.0, (0.0, 20.0));
    let built = ogeom_fillet::BlendRequest::new()
        .edge(edge, Chamfer::Symmetric(4.0))
        .build_checked(&mut m, &s, T)
        .unwrap();
    let found = ogeom_algo::check(&m, &built.shape, T).unwrap();
    assert!(found.is_valid(), "{:?}", found.problems);
    let got = before - volume(&m, &built.shape);
    assert!((got - 160.0).abs() <= 1e-9 * 160.0, "took {got}");
}
