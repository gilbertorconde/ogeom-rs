//! Tangent chains (ADR 0001, amendments "tangent chains stop at a kink"
//! and "tangent chains through fading creases"): which edges a pick runs
//! on to, and what a round ending at a kink takes.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use core::f64::consts::PI;

use ogeom_core::Tolerances;
use ogeom_fillet::{
    BlendRequest, ChainRules, TANGENT_CHAIN_ANGLE, tangent_chain, tangent_chain_with,
};
use ogeom_geom::Curve3d as _;
use ogeom_math::{Circle, Direction, Frame, Plane, Point, Vector};
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

fn volume(m: &Model, s: &Shape) -> f64 {
    ogeom_algo::volume_properties(m, s, ogeom_mesh::Deflection::default(), T)
        .unwrap()
        .mass
}

/// The prism of `profile` in the plane z = 0, `height` up.
fn prism(m: &mut Model, profile: &[(f64, f64)], height: f64) -> Shape {
    let swept = swept_prism(m, profile, height);
    ogeom_algo::baked_shape(m, &swept, T).unwrap().shape
}

/// [`prism`] as the sweep leaves it, not baked: its top edges and vertices
/// are its bottom's nodes under the sweep's translation.
fn swept_prism(m: &mut Model, profile: &[(f64, f64)], height: f64) -> Shape {
    let points: Vec<Point> = profile
        .iter()
        .map(|&(x, y)| Point::new(x, y, 0.0))
        .collect();
    let wire = ogeom_algo::make_polygon(m, &points, true, T).unwrap().shape;
    let plane = ogeom_geom::PlaneSurface::over(
        Plane::through(Point::ORIGIN, Direction::Z),
        (-1000.0, 1000.0),
        (-1000.0, 1000.0),
    )
    .unwrap();
    let face = ogeom_algo::make_face(m, plane.into(), &[wire], T)
        .unwrap()
        .shape;
    ogeom_algo::make_prism(m, &face, Vector::new(0.0, 0.0, height), T)
        .unwrap()
        .shape
}

/// The edge of `s` whose middle stands nearest `p`.
fn edge_near(m: &Model, s: &Shape, p: Point) -> Shape {
    let middle = |e: &Shape| {
        let (c, (a, b)) = ogeom_algo::placed_edge_curve(m, e, T).unwrap().unwrap();
        c.point_at(0.5 * (a + b), T).unwrap()
    };
    explore_unique(m, s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .min_by(|a, b| middle(a).distance(p).total_cmp(&middle(b).distance(p)))
        .unwrap()
}

/// A block 10 high whose front y = 0 runs from x = 0 to 20 and then turns
/// `kink` radians into the material, on to x = `far`; its back is y = 10.
/// With the front's two top edges.
fn kinked(m: &mut Model, kink: f64, far: f64) -> (Shape, Shape, Shape) {
    let s = prism(
        m,
        &[
            (0.0, 0.0),
            (20.0, 0.0),
            (far, (far - 20.0) * kink.tan()),
            (far, 10.0),
            (0.0, 10.0),
        ],
        10.0,
    );
    let first = edge_near(m, &s, Point::new(10.0, 0.0, 10.0));
    let second = edge_near(
        m,
        &s,
        Point::new(0.5 * (20.0 + far), 0.5 * (far - 20.0) * kink.tan(), 10.0),
    );
    (s, first, second)
}

fn same(a: &[Shape], b: &[Shape]) -> bool {
    a.len() == b.len() && a.iter().zip(b).all(|(x, y)| x.is_same(y))
}

/// A 4 degree kink stops the chain at the default angle, as it stops it in
/// every mainstream system's documented tangency tolerance (one degree at
/// most); a 5 degree angle carries it on, and a half-degree kink is within
/// the default. The front's top edges meet the uprights square, so nothing
/// else joins.
#[test]
fn a_kink_wider_than_the_angle_stops_the_chain() {
    let mut m = Model::new();
    let (s, first, second) = kinked(&mut m, 4.0_f64.to_radians(), 40.0);
    let chain =
        tangent_chain(&m, &s, std::slice::from_ref(&first), TANGENT_CHAIN_ANGLE, T).unwrap();
    assert!(
        same(&chain, std::slice::from_ref(&first)),
        "{} edges",
        chain.len()
    );
    let wide = tangent_chain(
        &m,
        &s,
        std::slice::from_ref(&first),
        5.0_f64.to_radians(),
        T,
    )
    .unwrap();
    assert!(same(&wide, &[first, second]), "{} edges", wide.len());

    let mut m = Model::new();
    let (s, first, second) = kinked(&mut m, 0.5_f64.to_radians(), 40.0);
    let chain =
        tangent_chain(&m, &s, std::slice::from_ref(&first), TANGENT_CHAIN_ANGLE, T).unwrap();
    assert!(same(&chain, &[first, second]), "{} edges", chain.len());
}

/// A block 30 × 20 × 10 with its four uprights rounded 4: one straight
/// edge of its top brings the whole top loop, four sides and four arcs,
/// and nothing of the bottom or the uprights' seams.
#[test]
fn a_rounded_outline_s_side_brings_its_whole_loop() {
    let mut m = Model::new();
    let block = ogeom_algo::make_box(
        &mut m,
        Frame::new(Point::ORIGIN, Direction::Z, Direction::X, T).unwrap(),
        (30.0, 20.0, 10.0),
        T,
    )
    .unwrap()
    .shape;
    let uprights: Vec<Shape> = [(0.0, 0.0), (30.0, 0.0), (30.0, 20.0), (0.0, 20.0)]
        .iter()
        .map(|&(x, y)| edge_near(&m, &block, Point::new(x, y, 5.0)))
        .collect();
    let rounded = BlendRequest::new()
        .round(uprights.iter().cloned(), 4.0)
        .build(&mut m, &block, T)
        .unwrap()
        .shape;
    let side = edge_near(&m, &rounded, Point::new(15.0, 0.0, 10.0));
    let chain = tangent_chain(&m, &rounded, &[side], TANGENT_CHAIN_ANGLE, T).unwrap();
    assert_eq!(chain.len(), 8, "the top loop");
    for e in &chain {
        let bb = ogeom_algo::shape_bounds(&m, e, T).unwrap();
        let (l, h) = (bb.low().unwrap(), bb.high().unwrap());
        assert!(
            (l.z - 10.0).abs() < 1e-6 && (h.z - 10.0).abs() < 1e-6,
            "{l:?} {h:?}"
        );
    }
}

/// `∫₀^m A(s) ds` for the unit round's spandrel section `A(s)`: what of
/// it lies at `s` or more from the face its band leaves (the area between
/// the quarter circle and its corner square, over `y ≥ s`).
fn spandrel_integral(m: f64) -> f64 {
    let a = 1.0 - m;
    let disc = 0.5 * (a * (1.0 - a * a).sqrt() + a.asin());
    0.5 * (1.0 - a * a) - PI / 4.0 + a * disc + (1.0 - a * a).powf(1.5) / 3.0
}

/// The first top edge alone rounded 1, ending at the kink (ADR 0001,
/// amendment "corners where a round's rail misses"): the band runs on past
/// the vertex while the turned front trims it, until the trim reaches its
/// contact on the top, `cot(kink)` past the vertex, or the block's far end
/// stops it first. At `x` past the vertex the band takes what of its
/// spandrel lies at `x tan(kink)` or more from the front, so it takes
/// `20 (1 − π/4) + cot(kink) ∫₀^m A(s) ds`, `m` the lesser of 1 and
/// `(far − 20) tan(kink)`. The same whether the far end stops it or not.
#[test]
fn a_round_ending_at_a_kink_runs_on_until_the_turned_front_trims_it() {
    for (degrees, far) in [(4.0_f64, 40.0), (4.0, 30.0), (2.0, 40.0), (0.9, 40.0)] {
        let kink = degrees.to_radians();
        let mut m = Model::new();
        let (s, first, _) = kinked(&mut m, kink, far);
        let before = volume(&m, &s);
        let built = BlendRequest::new()
            .round([first.clone()], 1.0)
            .build(&mut m, &s, T)
            .unwrap();
        let found = ogeom_algo::check(&m, &built.shape, T).unwrap();
        assert!(found.is_valid(), "{degrees}°, {far}: {:?}", found.problems);
        let reach = ((far - 20.0) * kink.tan()).min(1.0);
        let want = 20.0 * (1.0 - PI / 4.0) + spandrel_integral(reach) / kink.tan();
        let got = before - volume(&m, &built.shape);
        assert!(
            (got - want).abs() <= 1e-6 * want,
            "{degrees}°, {far}: took {got} against {want}"
        );
    }
}

/// At a 4 degree kink with the far end at 40, the first top edge picked
/// with tangent propagation brings no other edge, and the
/// round of that chain takes `20 (1 − π/4) + cot(4°)(5/6 − π/4)`,
/// 4.977542, not the 4.292037 of a band capped square at the kink.
#[test]
fn a_tangent_pick_at_a_four_degree_kink_rounds_its_first_edge_alone() {
    let kink = 4.0_f64.to_radians();
    let mut m = Model::new();
    let (s, first, _) = kinked(&mut m, kink, 40.0);
    let chain = tangent_chain(&m, &s, &[first], TANGENT_CHAIN_ANGLE, T).unwrap();
    assert_eq!(chain.len(), 1);
    let before = volume(&m, &s);
    let built = BlendRequest::new()
        .round(chain.iter().cloned(), 1.0)
        .build(&mut m, &s, T)
        .unwrap();
    let want = 20.0 * (1.0 - PI / 4.0) + (5.0 / 6.0 - PI / 4.0) / kink.tan();
    assert!((want - 4.977542).abs() < 5e-7, "{want}");
    let got = before - volume(&m, &built.shape);
    assert!((got - want).abs() <= 1e-6 * want, "took {got}");
}

/// `a` and `b` hold the same edges, in any order.
fn same_set(a: &[Shape], b: &[Shape]) -> bool {
    a.len() == b.len() && a.iter().all(|x| b.iter().any(|y| x.is_same(y)))
}

/// 33 points along `e`, ends included.
fn samples(m: &Model, e: &Shape) -> Vec<Point> {
    let (c, (a, b)) = ogeom_algo::placed_edge_curve(m, e, T).unwrap().unwrap();
    (0..=32)
        .map(|i| c.point_at(a + (b - a) * f64::from(i) / 32.0, T).unwrap())
        .collect()
}

/// The unit direction `e` leaves its end at `p` in.
fn leaving(m: &Model, e: &Shape, p: Point) -> Vector {
    let (c, (a, b)) = ogeom_algo::placed_edge_curve(m, e, T).unwrap().unwrap();
    let (u, sign) = if c.point_at(a, T).unwrap().distance(p) < 1e-6 {
        (a, 1.0)
    } else {
        assert!(c.point_at(b, T).unwrap().distance(p) < 1e-6, "{p:?}");
        (b, -1.0)
    };
    let d = c.d1_at(u, T).unwrap() * sign;
    d / d.magnitude()
}

fn angle(a: Vector, b: Vector) -> f64 {
    a.dot(b).clamp(-1.0, 1.0).acos()
}

/// Two drums of radius 5 crossing at right angles, about the x and y axes,
/// 30 long, fused: their seam is the two ellipses where the drums meet, in
/// the planes `y = x` and `y = -x`, crossing at `(0, 0, ±5)` where the
/// drums touch tangentially.
fn crossed_drums(m: &mut Model) -> Shape {
    let x = Frame::new(Point::new(-15.0, 0.0, 0.0), Direction::X, Direction::Y, T).unwrap();
    let y = Frame::new(Point::new(0.0, -15.0, 0.0), Direction::Y, Direction::Z, T).unwrap();
    let a = ogeom_algo::make_cylinder(m, x, 5.0, 30.0, T).unwrap().shape;
    let b = ogeom_algo::make_cylinder(m, y, 5.0, 30.0, T).unwrap().shape;
    ogeom_bool::fuse(m, &a, &b, T).unwrap().shape
}

/// Picking one arc of the drums' seam takes its ellipse by default, and
/// the whole seam through fading creases. The oracle is the drums' own
/// equations: the seam is every edge lying on both `y² + z² = 25` and
/// `x² + z² = 25`, an ellipse the part of it in its plane. At the two
/// points the ellipses cross, the arcs of the two ellipses meet at a right
/// angle (measured from the edges' tangents), and each drum's outward
/// normal, `(0, y, z)/5` and `(x, 0, z)/5`, agrees with the other's within
/// the bound (measured at the vertex the edges share).
#[test]
fn a_seam_through_fading_creases_is_one_chain_with_through_fading() {
    let mut m = Model::new();
    let s = crossed_drums(&mut m);
    let edges = explore_unique(&m, &s, ShapeType::Edge).unwrap();
    let on = |e: &Shape, f: &dyn Fn(Point) -> bool| samples(&m, e).into_iter().all(f);
    let drums =
        |p: Point| (p.y.hypot(p.z) - 5.0).abs() < 1e-6 && (p.x.hypot(p.z) - 5.0).abs() < 1e-6;
    let seam: Vec<Shape> = edges.iter().filter(|e| on(e, &drums)).cloned().collect();
    let rising: Vec<Shape> = seam
        .iter()
        .filter(|e| on(e, &|p: Point| (p.x - p.y).abs() < 1e-6))
        .cloned()
        .collect();
    assert!(
        seam.len() > rising.len() && !rising.is_empty(),
        "{} {}",
        seam.len(),
        rising.len()
    );

    let picked = edge_near(&m, &s, Point::new(3.535_533_9, 3.535_533_9, 3.535_533_9));
    assert!(rising.iter().any(|e| e.is_same(&picked)));
    let default = tangent_chain(
        &m,
        &s,
        std::slice::from_ref(&picked),
        TANGENT_CHAIN_ANGLE,
        T,
    )
    .unwrap();
    assert!(same_set(&default, &rising), "{} edges", default.len());
    let rules = ChainRules {
        through_fading: true,
        ..ChainRules::default()
    };
    let all = tangent_chain_with(&m, &s, std::slice::from_ref(&picked), rules, T).unwrap();
    assert!(
        same_set(&all, &seam),
        "{} of {} edges",
        all.len(),
        seam.len()
    );

    for z in [5.0, -5.0] {
        let p = Point::new(0.0, 0.0, z);
        let normals = [
            Vector::new(0.0, p.y, p.z) / 5.0,
            Vector::new(p.x, 0.0, p.z) / 5.0,
        ];
        let fade = angle(normals[0], normals[1]);
        eprintln!("z = {z}: drums' normals {fade} rad apart, bound {TANGENT_CHAIN_ANGLE}");
        assert!(fade <= TANGENT_CHAIN_ANGLE);
        let at: Vec<&Shape> = seam
            .iter()
            .filter(|e| samples(&m, e).iter().any(|q| q.distance(p) < 1e-6))
            .collect();
        assert_eq!(at.len(), 4, "four arcs meet at {p:?}");
        let across: Vec<f64> = at
            .iter()
            .filter(|e| !rising.iter().any(|r| r.is_same(e)))
            .map(|e| {
                angle(leaving(&m, e, p), leaving(&m, &rising[0], p))
                    .min(angle(leaving(&m, e, p), -leaving(&m, &rising[0], p)))
            })
            .collect();
        // The other ellipse's arcs leave square to this one's: a turn of
        // π/2, far past the bound, so they join by fading alone.
        for turn in across {
            eprintln!("z = {z}: arcs across turn {turn} rad");
            assert!((turn - PI / 2.0).abs() < 1e-6, "{turn}");
        }
    }
}

/// A box's top edge meets its neighbours square, creased all along: no
/// rule takes another edge.
#[test]
fn a_box_edge_stops_at_its_corners_under_every_rule() {
    let mut m = Model::new();
    let block = ogeom_algo::make_box(
        &mut m,
        Frame::new(Point::ORIGIN, Direction::Z, Direction::X, T).unwrap(),
        (30.0, 20.0, 10.0),
        T,
    )
    .unwrap()
    .shape;
    let edge = edge_near(&m, &block, Point::new(15.0, 0.0, 10.0));
    let rules = ChainRules {
        through_fading: true,
        through_cusps: true,
        ..ChainRules::default()
    };
    let chain = tangent_chain_with(&m, &block, std::slice::from_ref(&edge), rules, T).unwrap();
    assert!(same(&chain, &[edge]), "{} edges", chain.len());
}

/// A line from (-10, 0, 0) and an arc of radius 10 meeting at one vertex
/// at the origin of tolerance 1e-7, the arc turned `kink` radians about z
/// there. The arc's curve starts 1e-6 past the vertex along +x, as a
/// sloppy exporter writes it, the vertex's tolerance not widened. Returns
/// the wire of the two, the line and the arc.
fn sloppy_pair(m: &mut Model, kink: f64) -> (Shape, Shape, Shape) {
    let v = m.add_vertex(ogeom_topo::VertexData::with_tolerance(Point::ORIGIN, 1e-7).unwrap());
    let a = m.add_vertex(ogeom_topo::VertexData::new_in(
        Point::new(-10.0, 0.0, 0.0),
        T,
    ));
    let line = ogeom_geom::Curve::Line(
        ogeom_geom::LineCurve::segment(Point::new(-10.0, 0.0, 0.0), Point::ORIGIN, T).unwrap(),
    );
    let line_range = ogeom_geom::Curve3d::domain(&line);
    // The arc leaves its start along `ahead`, its centre 10 to the left.
    let ahead = Vector::new(kink.cos(), kink.sin(), 0.0);
    let start = Point::new(1e-6, 0.0, 0.0);
    let centre = start + Vector::new(-ahead.y, ahead.x, 0.0) * 10.0;
    let x = Direction::new(start - centre, T).unwrap();
    let frame = Frame::new(centre, Direction::Z, x, T).unwrap();
    let circle = ogeom_geom::Curve::Circle(ogeom_geom::CircleCurve::new(
        Circle::new(frame, 10.0, T).unwrap(),
    ));
    let far = circle.point_at(0.5 * PI, T).unwrap();
    let b = m.add_vertex(ogeom_topo::VertexData::new_in(far, T));
    let edge = |m: &mut Model, curve: ogeom_geom::Curve, range, from: &Shape, to: &Shape| {
        let id = m.geometry_mut().add_curve(curve);
        let data =
            ogeom_topo::EdgeData::on_curve_in(id, ogeom_topo::Location::identity(), range, T);
        m.add_edge(data, &[from.clone(), to.clone()]).unwrap()
    };
    let line = edge(m, line, line_range, &a, &v);
    let arc = edge(m, circle, (0.0, 0.5 * PI), &v, &b);
    let wire = m.add_wire(&[line.clone(), arc.clone()]).unwrap();
    (wire, line, arc)
}

/// Two ends at one vertex meet whatever the distance between their
/// curves' end points: the vertex is the topology. The arc's curve starts
/// 1e-6 from the vertex, ten times its tolerance, and leaves it the way the
/// line arrives (measured from the curves' tangents, by construction), so
/// the chain from either edge is both. Turned 5 degrees at the vertex, the
/// arc stays out: the angle still decides.
#[test]
fn ends_at_one_vertex_meet_beyond_the_vertex_s_tolerance() {
    let mut m = Model::new();
    let (wire, line, arc) = sloppy_pair(&mut m, 0.0);
    let (lc, (_, l1)) = ogeom_algo::placed_edge_curve(&m, &line, T)
        .unwrap()
        .unwrap();
    let (ac, (a0, _)) = ogeom_algo::placed_edge_curve(&m, &arc, T).unwrap().unwrap();
    let gap = lc
        .point_at(l1, T)
        .unwrap()
        .distance(ac.point_at(a0, T).unwrap());
    let arrive = lc.d1_at(l1, T).unwrap();
    let leave = ac.d1_at(a0, T).unwrap();
    let turn = angle(arrive, leave);
    eprintln!("curve ends {gap:e} apart at a vertex of tolerance 1e-7, turn {turn:e} rad");
    assert!((gap - 1e-6).abs() < 1e-12 && turn < 1e-12, "{gap} {turn}");
    for pick in [&line, &arc] {
        let chain = tangent_chain(
            &m,
            &wire,
            std::slice::from_ref(pick),
            TANGENT_CHAIN_ANGLE,
            T,
        )
        .unwrap();
        assert!(
            same_set(&chain, &[line.clone(), arc.clone()]),
            "{} edges",
            chain.len()
        );
    }

    let mut m = Model::new();
    let (wire, line, _) = sloppy_pair(&mut m, 5.0_f64.to_radians());
    let chain = tangent_chain(
        &m,
        &wire,
        std::slice::from_ref(&line),
        TANGENT_CHAIN_ANGLE,
        T,
    )
    .unwrap();
    assert!(same(&chain, &[line]), "{} edges", chain.len());
}

/// A prism 5 high on a profile with a cusp at the origin: the line from it
/// to `(10, 0)`, a line on to `(6, 2)`, and back to the origin the arc of
/// the circle about `(0, 10)` of radius 10, which leaves the origin along
/// `+x` as the first line does. With the prism's top edges on the first
/// line and the arc.
fn cusp_prism(m: &mut Model) -> (Shape, Shape, Shape) {
    let tip = ogeom_algo::make_vertex(m, Point::new(0.0, 0.0, 0.0)).shape;
    let foot = ogeom_algo::make_vertex(m, Point::new(10.0, 0.0, 0.0)).shape;
    let top = ogeom_algo::make_vertex(m, Point::new(6.0, 2.0, 0.0)).shape;
    let seg = |m: &mut Model, from: (&Shape, Point), to: (&Shape, Point)| {
        let curve =
            ogeom_geom::Curve::Line(ogeom_geom::LineCurve::segment(from.1, to.1, T).unwrap());
        let domain = ogeom_geom::Curve3d::domain(&curve);
        ogeom_algo::make_edge_between(m, curve, domain, from.0, to.0, T)
            .unwrap()
            .shape
    };
    let base = seg(
        m,
        (&tip, Point::ORIGIN),
        (&foot, Point::new(10.0, 0.0, 0.0)),
    );
    let slope = seg(
        m,
        (&foot, Point::new(10.0, 0.0, 0.0)),
        (&top, Point::new(6.0, 2.0, 0.0)),
    );
    let frame = Frame::new(Point::new(0.0, 10.0, 0.0), Direction::Z, -Direction::Y, T).unwrap();
    let circle = ogeom_geom::Curve::Circle(ogeom_geom::CircleCurve::new(
        Circle::new(frame, 10.0, T).unwrap(),
    ));
    let arc = ogeom_algo::make_edge_between(m, circle, (0.0, 0.6_f64.asin()), &tip, &top, T)
        .unwrap()
        .shape;
    let plane = ogeom_geom::PlaneSurface::over(
        Plane::through(Point::ORIGIN, Direction::Z),
        (-100.0, 100.0),
        (-100.0, 100.0),
    )
    .unwrap();
    let face = ogeom_algo::make_face_with_pcurves(
        m,
        plane.into(),
        &[vec![base, slope, arc.reversed()]],
        T,
    )
    .unwrap()
    .shape;
    let swept = ogeom_algo::make_prism(m, &face, Vector::new(0.0, 0.0, 5.0), T)
        .unwrap()
        .shape;
    let s = ogeom_algo::baked_shape(m, &swept, T).unwrap().shape;
    let line = edge_near(m, &s, Point::new(5.0, 0.0, 5.0));
    let arc = edge_near(m, &s, Point::new(3.0, 10.0 - 91.0_f64.sqrt(), 5.0));
    (s, line, arc)
}

/// The cusp pair joins only with `through_cusps`: at the cusp the two
/// edges leave the same way (measured from their tangents, within the
/// bound), and each crease stays square there, so fading takes neither.
#[test]
fn a_cusp_pair_is_one_chain_only_with_through_cusps() {
    let mut m = Model::new();
    let (s, line, arc) = cusp_prism(&mut m);
    let tip = Point::new(0.0, 0.0, 5.0);
    let turn = angle(leaving(&m, &line, tip), leaving(&m, &arc, tip));
    eprintln!("cusp: the edges leave {turn} rad apart, bound {TANGENT_CHAIN_ANGLE}");
    assert!(turn <= TANGENT_CHAIN_ANGLE, "{turn}");

    let pick = std::slice::from_ref(&line);
    let default = tangent_chain(&m, &s, pick, TANGENT_CHAIN_ANGLE, T).unwrap();
    assert!(same(&default, pick), "{} edges", default.len());
    let fading = ChainRules {
        through_fading: true,
        ..ChainRules::default()
    };
    let faded = tangent_chain_with(&m, &s, pick, fading, T).unwrap();
    assert!(same(&faded, pick), "{} edges", faded.len());
    let cusps = ChainRules {
        through_cusps: true,
        ..ChainRules::default()
    };
    let both = tangent_chain_with(&m, &s, pick, cusps, T).unwrap();
    assert!(same(&both, &[line, arc]), "{} edges", both.len());
}

/// A 140 x 140 x 5 plate with 14 x 14 through holes of radius 2: 992
/// edges. The chain from a hole's rim edge is its rim, under either rule:
/// the plate's top meets each hole's wall square all round, so no crease
/// fades. Testing fading creases only at the ends the walk reaches keeps
/// the walk with `through_fading` within three times the plain walk (the
/// best of five runs of each), where testing every edge of the solid first
/// costs over a hundred times as much.
#[test]
fn fading_is_tested_only_where_the_walk_reaches() {
    let mut m = Model::new();
    let plate = ogeom_algo::make_box(&mut m, Frame::WORLD, (140.0, 140.0, 5.0), T)
        .unwrap()
        .shape;
    let pins: Vec<Shape> = (0..14)
        .flat_map(|i| (0..14).map(move |j| (i, j)))
        .map(|(i, j)| {
            let at = Point::new(5.0 + 10.0 * f64::from(i), 5.0 + 10.0 * f64::from(j), -1.0);
            let f = Frame::new(at, Direction::Z, Direction::X, T).unwrap();
            ogeom_algo::make_cylinder(&mut m, f, 2.0, 7.0, T)
                .unwrap()
                .shape
        })
        .collect();
    let pins = ogeom_bool::fuse_all(&mut m, &pins, T).unwrap().shape;
    let s = ogeom_bool::cut(&mut m, &plate, &pins, T).unwrap().shape;
    let edges = explore_unique(&m, &s, ShapeType::Edge).unwrap();
    assert_eq!(edges.len(), 992);

    // The rim of the hole about (5, 5) on the top: every edge whose
    // samples all lie on its circle at z = 5.
    let rim: Vec<Shape> = edges
        .iter()
        .filter(|e| {
            samples(&m, e).iter().all(|p| {
                (p.z - 5.0).abs() < 1e-9 && ((p.x - 5.0).hypot(p.y - 5.0) - 2.0).abs() < 1e-9
            })
        })
        .cloned()
        .collect();
    assert!(!rim.is_empty());
    let pick = std::slice::from_ref(&rim[0]);
    let fading = ChainRules {
        through_fading: true,
        ..ChainRules::default()
    };
    let best = |rules: ChainRules| {
        let mut chain = Vec::new();
        let mut best = f64::INFINITY;
        for _ in 0..5 {
            let (found, took) =
                crate::cpu_time::cpu_time(|| tangent_chain_with(&m, &s, pick, rules, T).unwrap());
            chain = found;
            best = best.min(took.as_secs_f64());
        }
        (chain, best)
    };
    let (plain_chain, plain) = best(ChainRules::default());
    let (fading_chain, faded) = best(fading);
    eprintln!(
        "{} edges: plain {:.3} ms, through fading {:.3} ms, ratio {:.2}",
        edges.len(),
        plain * 1e3,
        faded * 1e3,
        faded / plain
    );
    assert!(same_set(&plain_chain, &rim), "{} edges", plain_chain.len());
    assert!(
        same(&fading_chain, &plain_chain),
        "{} edges",
        fading_chain.len()
    );
    assert!(faded <= 3.0 * plain, "{faded} s against {plain} s");
}

/// The prism, 5 high and not baked, of a 20 x 10 rounded rectangle in
/// z = 0 with corners of radius 2: four lines and four quarter arcs.
fn rounded_prism(m: &mut Model) -> Shape {
    let (w, h, r) = (20.0, 10.0, 2.0);
    // The rectangle's corner points, anticlockwise from (r, 0).
    let p = [
        Point::new(r, 0.0, 0.0),
        Point::new(w - r, 0.0, 0.0),
        Point::new(w, r, 0.0),
        Point::new(w, h - r, 0.0),
        Point::new(w - r, h, 0.0),
        Point::new(r, h, 0.0),
        Point::new(0.0, h - r, 0.0),
        Point::new(0.0, r, 0.0),
    ];
    let v: Vec<Shape> = p
        .iter()
        .map(|&q| ogeom_algo::make_vertex(m, q).shape)
        .collect();
    let centres = [(w - r, r), (w - r, h - r), (r, h - r), (r, r)];
    let mut edges = Vec::new();
    for (k, &(cx, cy)) in centres.iter().enumerate() {
        let (a, b) = (2 * k, 2 * k + 1);
        let curve = ogeom_geom::Curve::Line(ogeom_geom::LineCurve::segment(p[a], p[b], T).unwrap());
        let domain = ogeom_geom::Curve3d::domain(&curve);
        edges.push(
            ogeom_algo::make_edge_between(m, curve, domain, &v[a], &v[b], T)
                .unwrap()
                .shape,
        );
        // The quarter arc from p[b] about its corner's centre to the next
        // line's start, anticlockwise.
        let x = Direction::new(p[b] - Point::new(cx, cy, 0.0), T).unwrap();
        let frame = Frame::new(Point::new(cx, cy, 0.0), Direction::Z, x, T).unwrap();
        let circle = ogeom_geom::Curve::Circle(ogeom_geom::CircleCurve::new(
            Circle::new(frame, r, T).unwrap(),
        ));
        let next = (b + 1) % 8;
        edges.push(
            ogeom_algo::make_edge_between(m, circle, (0.0, 0.5 * PI), &v[b], &v[next], T)
                .unwrap()
                .shape,
        );
    }
    let plane = ogeom_geom::PlaneSurface::over(
        Plane::through(Point::ORIGIN, Direction::Z),
        (-100.0, 100.0),
        (-100.0, 100.0),
    )
    .unwrap();
    let face = ogeom_algo::make_face_with_pcurves(m, plane.into(), &[edges], T)
        .unwrap()
        .shape;
    ogeom_algo::make_prism(m, &face, Vector::new(0.0, 0.0, 5.0), T)
        .unwrap()
        .shape
}

/// The edges of `s` whose samples all stand at height `z`.
fn edges_at(m: &Model, s: &Shape, z: f64) -> Vec<Shape> {
    explore_unique(m, s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| samples(m, e).iter().all(|p| (p.z - z).abs() < 1e-9))
        .collect()
}

/// A swept prism reuses each bottom edge and vertex node for the top,
/// under the sweep's translation. Its top and bottom loops share nodes
/// but no vertex, so a top edge's chain is the top loop, read from the
/// edges' sampled heights, under every rule.
#[test]
fn a_swept_prism_s_top_loop_does_not_run_on_into_its_bottom_loop() {
    let mut m = Model::new();
    let s = rounded_prism(&mut m);
    let top = edges_at(&m, &s, 5.0);
    assert_eq!(top.len(), 8);
    assert_eq!(edges_at(&m, &s, 0.0).len(), 8);
    let all = ChainRules {
        through_fading: true,
        through_cusps: true,
        ..ChainRules::default()
    };
    for pick in &top {
        for rules in [ChainRules::default(), all] {
            let chain = tangent_chain_with(&m, &s, std::slice::from_ref(pick), rules, T).unwrap();
            assert!(
                same_set(&chain, &top),
                "{} edges under {rules:?}",
                chain.len()
            );
        }
    }
}

/// On a swept prism of a polygon with a 10 degree turn, the top side along
/// y = 0 and the bottom side below it are one node, parallel: they would
/// read as a cusp if they shared a vertex. They share none, so even with
/// `through_cusps` the side comes back alone.
#[test]
fn a_swept_prism_s_top_side_is_no_cusp_with_the_side_below_it() {
    let mut m = Model::new();
    let (c, s10) = (10.0_f64.to_radians().cos(), 10.0_f64.to_radians().sin());
    let s = swept_prism(
        &mut m,
        &[
            (0.0, 0.0),
            (10.0, 0.0),
            (10.0 + 10.0 * c, 10.0 * s10),
            (10.0, 10.0),
            (0.0, 10.0),
        ],
        5.0,
    );
    let side = edge_near(&m, &s, Point::new(5.0, 0.0, 5.0));
    assert!(
        samples(&m, &side)
            .iter()
            .all(|p| p.y.abs() < 1e-9 && (p.z - 5.0).abs() < 1e-9)
    );
    let rules = ChainRules {
        through_cusps: true,
        ..ChainRules::default()
    };
    let chain = tangent_chain_with(&m, &s, std::slice::from_ref(&side), rules, T).unwrap();
    assert!(same(&chain, &[side]), "{} edges", chain.len());
}
