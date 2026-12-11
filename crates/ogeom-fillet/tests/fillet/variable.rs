//! Variable-radius rounds under a radius law: the straight planar seat's
//! exact envelope, and closed curved seats marched with the law's radius.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_core::Tolerances;
use ogeom_fillet::{BlendRequest, BlendSection, RadiusLaw, analyse_blend};
use ogeom_geom::Curve3d as _;
use ogeom_math::{Direction, Frame, Point};
use ogeom_topo::{Model, Orientation, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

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

fn volume(m: &Model, s: &Shape, chord: f64) -> f64 {
    let deflection = ogeom_mesh::Deflection {
        chord,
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

/// The law `(0, 1), (0.5, 2), (1, 1)` in closed form: on an open chain
/// the end slopes are the secants (2 and -2), the middle one level where
/// the secants change sign, so each half is the Hermite cubic between.
fn hump_open(s: f64) -> f64 {
    let (t, m0, m1, y0, y1) = if s <= 0.5 {
        (s / 0.5, 2.0, 0.0, 1.0, 2.0)
    } else {
        ((s - 0.5) / 0.5, 0.0, -2.0, 2.0, 1.0)
    };
    let h = 0.5;
    let (t2, t3) = (t * t, t * t * t);
    (2.0 * t3 - 3.0 * t2 + 1.0) * y0
        + (t3 - 2.0 * t2 + t) * m0 * h
        + (3.0 * t2 - 2.0 * t3) * y1
        + (t3 - t2) * m1 * h
}

/// The same points on a closed chain: 0 and 1 are one point, and every
/// slope is level, the secants either side of each point changing sign.
fn hump_closed(s: f64) -> f64 {
    let t = if s <= 0.5 { s / 0.5 } else { (s - 0.5) / 0.5 };
    let (y0, y1) = if s <= 0.5 { (1.0, 2.0) } else { (2.0, 1.0) };
    let (t2, t3) = (t * t, t * t * t);
    (2.0 * t3 - 3.0 * t2 + 1.0) * y0 + (3.0 * t2 - 2.0 * t3) * y1
}

fn hump() -> RadiusLaw {
    RadiusLaw::Points(vec![(0.0, 1.0), (0.5, 2.0), (1.0, 1.0)])
}

#[test]
fn a_linear_law_on_a_straight_edge_is_the_linear_fillet() {
    let mut model = Model::new();
    let block = ogeom_algo::make_box(&mut model, at(0.0, 0.0, 0.0), (20.0, 20.0, 10.0), T)
        .unwrap()
        .shape;
    let edge = edge_near(&model, &block, [10.0, 0.0, 10.0]);
    let law = RadiusLaw::Linear {
        start: 1.0,
        end: 2.0,
    };
    let by_law = BlendRequest::new()
        .chain(
            std::slice::from_ref(&edge).iter().cloned(),
            BlendSection::RoundLaw(law.clone()),
        )
        .build(&mut model, &block, T)
        .unwrap()
        .shape;
    // The chain starts where the edge, as oriented, does.
    let (from, to) = if edge.orientation() == Orientation::Reversed {
        (2.0, 1.0)
    } else {
        (1.0, 2.0)
    };
    let linear = BlendRequest::new()
        .edge(
            edge.clone(),
            BlendSection::RoundLaw(RadiusLaw::Linear {
                start: from,
                end: to,
            }),
        )
        .build(&mut model, &block, T)
        .unwrap()
        .shape;
    valid(&model, &by_law);
    let (a, b) = (volume(&model, &by_law, 1e-3), volume(&model, &linear, 1e-3));
    assert!((a - b).abs() < 1e-12, "{a} against {b}");
}

#[test]
fn a_law_of_points_on_a_straight_edge_is_its_exact_envelope() {
    // A 20 x 20 x 10 block, its top front edge from x = 0 to x = 20,
    // rounded by the hump law: the removed sliver is (1 - pi/4) times the
    // integral of the radius squared along the edge, and each section's
    // arc touches both faces at the law's radius from the edge.
    let mut model = Model::new();
    let block = ogeom_algo::make_box(&mut model, at(0.0, 0.0, 0.0), (20.0, 20.0, 10.0), T)
        .unwrap()
        .shape;
    let edge = edge_near(&model, &block, [10.0, 0.0, 10.0]);
    let rounded = BlendRequest::new()
        .chain(
            std::slice::from_ref(&edge).iter().cloned(),
            BlendSection::RoundLaw(hump().clone()),
        )
        .build(&mut model, &block, T)
        .unwrap();
    valid(&model, &rounded.shape);
    assert!(rounded.history.is_deleted(&edge));

    // The chain's fraction at x, by the edge's orientation.
    let reversed = {
        let (c, (lo, _)) = ogeom_algo::placed_edge_curve(&model, &edge, T)
            .unwrap()
            .unwrap();
        let start_x = c.point_at(lo, T).unwrap().x;
        (start_x > 10.0) != (edge.orientation() == Orientation::Reversed)
    };
    let fraction = |x: f64| if reversed { 1.0 - x / 20.0 } else { x / 20.0 };

    let n = 2000;
    let mut integral = 0.0;
    for i in 0..n {
        let s = (f64::from(i) + 0.5) / f64::from(n);
        integral += hump_open(s).powi(2) / f64::from(n);
    }
    let exact = 4000.0 - 20.0 * (1.0 - core::f64::consts::PI / 4.0) * integral;
    let measured = volume(&model, &rounded.shape, 1e-4);
    assert!(
        (measured - exact).abs() < 2e-3,
        "{measured} against {exact}"
    );

    // The blend face: the one B-spline face, its section at each x the
    // quarter arc about (x, r, 10 - r) of radius r.
    let blend = explore_unique(&model, &rounded.shape, ShapeType::Face)
        .unwrap()
        .into_iter()
        .find(|f| {
            model
                .node(f)
                .and_then(|n| n.data().as_face())
                .and_then(|d| model.geometry().surface(d.surface))
                .is_some_and(|s| matches!(s, ogeom_geom::SurfaceGeometry::BSpline(_)))
        })
        .expect("the blend face");
    let surface = model
        .node(&blend)
        .and_then(|n| n.data().as_face())
        .and_then(|d| model.geometry().surface(d.surface))
        .cloned()
        .unwrap();
    for i in 0..=16 {
        let x = 20.0 * f64::from(i) / 16.0;
        let r = hump_open(fraction(x));
        for k in 0..=4 {
            let a = core::f64::consts::FRAC_PI_2 * f64::from(k) / 4.0;
            let p = Point::new(x, r - r * a.cos(), 10.0 - r + r * a.sin());
            let off = ogeom_algo::project_on_surface(&surface, p, 24, T)
                .unwrap()
                .point
                .distance(p);
            assert!(off < 1e-9, "{p:?} is {off} off the blend");
        }
    }
    for contact in analyse_blend(&model, &rounded.shape, &blend, 33, T).unwrap() {
        if contact.tangency_error < 1.0 {
            assert!(contact.tangency_error < 1e-9, "{contact:?}");
        }
    }
}

/// A contact's fraction along the chain and its distance from the rim.
type Setback = (f64, f64);

/// The two rails of a rim's round on a drum of radius `drum` and height
/// `height`: the points on edges of `shape` on the top inside the rim,
/// and on the wall below it, each with the chain's fraction it stands at.
fn rim_contacts(
    model: &Model,
    shape: &Shape,
    drum: f64,
    height: f64,
    fraction: impl Fn(Point) -> f64,
) -> (Vec<Setback>, Vec<Setback>) {
    let (mut top, mut wall) = (Vec::new(), Vec::new());
    for e in explore_unique(model, shape, ShapeType::Edge).unwrap() {
        let Some((c, (a, b))) = ogeom_algo::placed_edge_curve(model, &e, T).unwrap() else {
            continue;
        };
        // A rail lies wholly on the top inside the rim, or wholly on the
        // wall below it.
        let points: Vec<Point> = (0..=64)
            .map(|i| c.point_at(a + (b - a) * f64::from(i) / 64.0, T).unwrap())
            .collect();
        let on_top = |p: &Point| {
            let rho = p.x.hypot(p.y);
            (p.z - height).abs() < 1e-3 && rho < drum - 1e-3 && rho > drum - 3.0
        };
        let on_wall = |p: &Point| {
            (p.x.hypot(p.y) - drum).abs() < 1e-3 && p.z < height - 1e-3 && p.z > height - 3.0
        };
        if points.iter().all(on_top) {
            top.extend(points.iter().map(|p| (fraction(*p), drum - p.x.hypot(p.y))));
        } else if points.iter().all(on_wall) {
            wall.extend(points.iter().map(|p| (fraction(*p), height - p.z)));
        }
    }
    (top, wall)
}

#[test]
fn a_law_of_points_rounds_a_drum_s_rim() {
    let mut model = Model::new();
    let drum = ogeom_algo::make_cylinder(&mut model, at(0.0, 0.0, 0.0), 10.0, 20.0, T)
        .unwrap()
        .shape;
    let rim = edge_near(&model, &drum, [0.0, -10.0, 20.0]);
    let rounded = BlendRequest::new()
        .chain(
            std::slice::from_ref(&rim).iter().cloned(),
            BlendSection::RoundLaw(hump().clone()),
        )
        .build(&mut model, &drum, T)
        .unwrap();
    valid(&model, &rounded.shape);
    assert!(rounded.history.is_deleted(&rim));

    // The chain's fraction at a point: its angle round the axis from the
    // rim's start, the way the rim runs.
    let (start, ahead) = {
        let (c, (lo, hi)) = ogeom_algo::placed_edge_curve(&model, &rim, T)
            .unwrap()
            .unwrap();
        let (t, sense) = if rim.orientation() == Orientation::Reversed {
            (hi, -1.0)
        } else {
            (lo, 1.0)
        };
        (c.point_at(t, T).unwrap(), c.d1_at(t, T).unwrap() * sense)
    };
    let fraction = |p: Point| {
        let a0 = start.y.atan2(start.x);
        let turn = if (start.x * ahead.y - start.y * ahead.x) > 0.0 {
            1.0
        } else {
            -1.0
        };
        let a = p.y.atan2(p.x);
        ((a - a0) * turn).rem_euclid(core::f64::consts::TAU) / core::f64::consts::TAU
    };
    let (top, wall) = rim_contacts(&model, &rounded.shape, 10.0, 20.0, fraction);
    assert!(
        top.len() > 16 && wall.len() > 16,
        "{} and {}",
        top.len(),
        wall.len()
    );
    for (s, setback) in top.iter().chain(&wall) {
        let law = hump_closed(*s);
        assert!(
            (setback - law).abs() < 1e-3,
            "at {s} the contact stands {setback} from the rim, the law {law}"
        );
    }

    // Between the constant rims of the law's least and largest radii.
    let mut constant = |r: f64| {
        let d = ogeom_algo::make_cylinder(&mut model, at(0.0, 0.0, 0.0), 10.0, 20.0, T)
            .unwrap()
            .shape;
        let e = edge_near(&model, &d, [0.0, -10.0, 20.0]);
        BlendRequest::new()
            .round([e.clone()], r)
            .build(&mut model, &d, T)
            .unwrap()
            .shape
    };
    let (one, two) = (constant(1.0), constant(2.0));
    let v = volume(&model, &rounded.shape, 1e-3);
    let (v1, v2) = (volume(&model, &one, 1e-3), volume(&model, &two, 1e-3));
    assert!(v2 < v && v < v1, "{v2} < {v} < {v1}");
}

#[test]
fn a_law_of_points_rounds_a_marched_seat_tangent_to_both_faces() {
    // A drum cut by a plane leaning twenty degrees: its top's rim is an
    // oblique ellipse, closed, which only the march rounds.
    let mut model = Model::new();
    let drum = ogeom_algo::make_cylinder(&mut model, at(0.0, 0.0, 0.0), 5.0, 20.0, T)
        .unwrap()
        .shape;
    let lean = 20.0_f64.to_radians();
    let normal = ogeom_math::Vector::new(lean.sin(), 0.0, lean.cos());
    let across = ogeom_math::Vector::new(lean.cos(), 0.0, -lean.sin());
    let side = normal.cross(across);
    let corner = Point::new(0.0, 0.0, 15.0) - across * 20.0 - side * 20.0;
    let frame = Frame::new(
        corner,
        Direction::new(normal, T).unwrap(),
        Direction::new(across, T).unwrap(),
        T,
    )
    .unwrap();
    let above = ogeom_algo::make_box(&mut model, frame, (40.0, 40.0, 20.0), T)
        .unwrap()
        .shape;
    let joined = ogeom_bool::cut(&mut model, &drum, &above, T).unwrap().shape;
    // The rim: the two arcs the boolean split it into, end to end.
    let arcs: Vec<Shape> = explore_unique(&model, &joined, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            let (c, (lo, hi)) = ogeom_algo::placed_edge_curve(&model, e, T)
                .unwrap()
                .unwrap();
            c.point_at(lo, T).unwrap().z > 10.0 && c.point_at(hi, T).unwrap().z > 10.0
        })
        .collect();
    assert_eq!(arcs.len(), 2, "the oblique rim is two arcs");
    let ends = |e: &Shape| ogeom_algo::edge_vertices(&model, e).unwrap().unwrap();
    let chain = if ends(&arcs[0]).1.is_same(&ends(&arcs[1]).0) {
        vec![arcs[0].clone(), arcs[1].clone()]
    } else {
        vec![arcs[0].clone(), arcs[1].reversed()]
    };
    let seat = chain[0].clone();

    let law = RadiusLaw::Points(vec![(0.0, 0.5), (0.5, 1.0)]);
    // One arc alone is a crease that closes through the other: the law
    // stands over that arc and the round runs on round the rest of the
    // loop, so the band it leaves takes off more than the constant round
    // of the law's least radius over that arc and less than its largest's.
    let one = BlendRequest::new()
        .chain(
            chain[..1].iter().cloned(),
            BlendSection::RoundLaw(law.clone()),
        )
        .build(&mut model, &joined, T)
        .unwrap();
    valid(&model, &one.shape);
    assert!(one.history.is_deleted(&seat));
    let base = volume(&model, &joined, 1e-3);
    let taken = base - volume(&model, &one.shape, 1e-3);
    let mut constant = |r: f64| {
        let s = BlendRequest::new()
            .round([seat.clone()], r)
            .build(&mut model, &joined, T)
            .unwrap()
            .shape;
        base - volume(&model, &s, 1e-3)
    };
    let (least, most) = (constant(0.5), constant(1.0));
    assert!(least < taken && taken < most, "{least} < {taken} < {most}");
    let rounded = BlendRequest::new()
        .chain(chain.iter().cloned(), BlendSection::RoundLaw(law.clone()))
        .build(&mut model, &joined, T)
        .unwrap();
    valid(&model, &rounded.shape);
    assert!(rounded.history.is_deleted(&seat));

    let blends: Vec<Shape> = rounded
        .history
        .generated(&seat)
        .iter()
        .filter(|f| model.kind_of(f).is_ok_and(|k| k == ShapeType::Face))
        .cloned()
        .collect();
    assert_eq!(blends.len(), 1, "one band");
    // Tangent to the top and the wall along every piece of its rails, as
    // closely as the constant round's fitted band is.
    let worst = |model: &Model, shape: &Shape, band: &Shape| -> (usize, f64) {
        let contacts = analyse_blend(model, shape, band, 33, T).unwrap();
        let meets: Vec<_> = contacts.iter().filter(|c| c.tangency_error < 1.0).collect();
        let mut faces: Vec<Shape> = Vec::new();
        for c in &meets {
            if !faces.iter().any(|f| f.is_same(&c.neighbour)) {
                faces.push(c.neighbour.clone());
            }
        }
        let error = meets.iter().map(|c| c.tangency_error).fold(0.0, f64::max);
        (faces.len(), error)
    };
    let (faces, error) = worst(&model, &rounded.shape, &blends[0]);
    assert_eq!(faces, 2, "the band meets the top and the wall");

    // Taken off, and less than the round at the law's largest radius
    // takes.
    let before = volume(&model, &joined, 1e-3);
    let removed = before - volume(&model, &rounded.shape, 1e-3);
    let largest = BlendRequest::new()
        .round([seat.clone()], 1.0)
        .build(&mut model, &joined, T)
        .unwrap();
    let band: Vec<Shape> = largest
        .history
        .generated(&seat)
        .iter()
        .filter(|f| model.kind_of(f).is_ok_and(|k| k == ShapeType::Face))
        .cloned()
        .collect();
    let (_, constant) = worst(&model, &largest.shape, &band[0]);
    assert!(
        error <= constant * 1.001,
        "tangent within {error} rad, the constant band within {constant}"
    );
    let most = before - volume(&model, &largest.shape, 1e-3);
    assert!(
        removed > 0.0 && removed < most,
        "removed {removed} of at most {most}"
    );
}

/// A drum of radius 5 cut in half through its axis: its top's rim is an
/// open half circle, a crease that ends where the cut meets it, so the
/// round runs out through the cut at both ends.
fn half_drum(model: &mut Model) -> (Shape, Shape) {
    let drum = ogeom_algo::make_cylinder(model, at(0.0, 0.0, 0.0), 5.0, 10.0, T)
        .unwrap()
        .shape;
    let away = ogeom_algo::make_box(model, at(-10.0, -10.0, -1.0), (20.0, 10.0, 12.0), T)
        .unwrap()
        .shape;
    let half = ogeom_bool::cut(model, &drum, &away, T).unwrap().shape;
    let rim = edge_near(model, &half, [0.0, 5.0, 10.0]);
    (half, rim)
}

/// An open curved edge under a law of points: the law is laid along the
/// edge's own arc length and held at its end radius past each end, where
/// the ball runs out at that one radius, as a constant round's does. Every
/// contact on both rails stands at the law's setback for its place along
/// the arc, and the round removes more than the constant round of the
/// law's least radius and less than its largest's.
#[test]
fn a_law_of_points_rounds_an_open_arc_running_out_at_both_ends() {
    let mut model = Model::new();
    let (half, rim) = half_drum(&mut model);
    let rounded = BlendRequest::new()
        .chain(
            std::slice::from_ref(&rim).iter().cloned(),
            BlendSection::RoundLaw(hump().clone()),
        )
        .build(&mut model, &half, T)
        .unwrap();
    valid(&model, &rounded.shape);
    assert!(rounded.history.is_deleted(&rim));

    // The arc's fraction at a point: its angle round the axis from the
    // rim's start, the way the rim runs, over the half turn.
    let (start, ahead) = {
        let (c, (lo, hi)) = ogeom_algo::placed_edge_curve(&model, &rim, T)
            .unwrap()
            .unwrap();
        let (t, sense) = if rim.orientation() == Orientation::Reversed {
            (hi, -1.0)
        } else {
            (lo, 1.0)
        };
        (c.point_at(t, T).unwrap(), c.d1_at(t, T).unwrap() * sense)
    };
    let fraction = |p: Point| {
        let a0 = start.y.atan2(start.x);
        let turn = if (start.x * ahead.y - start.y * ahead.x) > 0.0 {
            1.0
        } else {
            -1.0
        };
        let a = p.y.atan2(p.x);
        ((a - a0) * turn).rem_euclid(core::f64::consts::TAU) / core::f64::consts::PI
    };
    let (top, wall) = rim_contacts(&model, &rounded.shape, 5.0, 10.0, fraction);
    assert!(
        top.len() > 16 && wall.len() > 16,
        "{} and {}",
        top.len(),
        wall.len()
    );
    for (s, setback) in top.iter().chain(&wall) {
        let law = hump_open(s.clamp(0.0, 1.0));
        assert!(
            (setback - law).abs() < 1e-3,
            "at {s} the contact stands {setback} from the rim, the law {law}"
        );
    }

    let mut constant = |r: f64| {
        let (d, e) = half_drum(&mut model);
        BlendRequest::new()
            .round([e.clone()], r)
            .build(&mut model, &d, T)
            .unwrap()
            .shape
    };
    let (one, two) = (constant(1.0), constant(2.0));
    let v = volume(&model, &rounded.shape, 1e-3);
    let (v1, v2) = (volume(&model, &one, 1e-3), volume(&model, &two, 1e-3));
    assert!(v2 < v && v < v1, "{v2} < {v} < {v1}");
}

/// An open chain of arcs of one curve, a crease split at a vertex, under a
/// law of points: the half of a radius-5 drum across its seam, whose top
/// rim is two arcs of one circle meeting at the seam's vertex. It is
/// rounded as the one seat it is, the law laid along both arcs' length
/// and the ball running out through the cut at both ends.
#[test]
fn a_law_of_points_rounds_an_open_chain_of_arcs_of_one_circle() {
    let mut model = Model::new();
    let drum = ogeom_algo::make_cylinder(&mut model, at(0.0, 0.0, 0.0), 5.0, 10.0, T)
        .unwrap()
        .shape;
    let away = ogeom_algo::make_box(&mut model, at(-10.0, -10.0, -1.0), (10.0, 20.0, 12.0), T)
        .unwrap()
        .shape;
    let half = ogeom_bool::cut(&mut model, &drum, &away, T).unwrap().shape;
    let arcs: Vec<Shape> = explore_unique(&model, &half, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            let (c, (lo, hi)) = ogeom_algo::placed_edge_curve(&model, e, T)
                .unwrap()
                .unwrap();
            let mid = c.point_at(f64::midpoint(lo, hi), T).unwrap();
            (mid.z - 10.0).abs() < 1e-6 && (mid.x.hypot(mid.y) - 5.0).abs() < 1e-6
        })
        .collect();
    assert_eq!(arcs.len(), 2, "the rim is two arcs, split at the seam");
    let ends = |e: &Shape| ogeom_algo::edge_vertices(&model, e).unwrap().unwrap();
    let chain = if ends(&arcs[0]).1.is_same(&ends(&arcs[1]).0) {
        vec![arcs[0].clone(), arcs[1].clone()]
    } else {
        vec![arcs[1].clone(), arcs[0].clone()]
    };
    let rounded = BlendRequest::new()
        .chain(
            chain.iter().cloned(),
            BlendSection::RoundLaw(hump().clone()),
        )
        .build(&mut model, &half, T)
        .unwrap();
    valid(&model, &rounded.shape);
    assert!(chain.iter().all(|e| rounded.history.is_deleted(e)));

    // The chain's fraction at a point: its angle round the axis from the
    // chain's start, the way it runs, over the half turn.
    let (start, ahead) = {
        let (c, (lo, hi)) = ogeom_algo::placed_edge_curve(&model, &chain[0], T)
            .unwrap()
            .unwrap();
        let (t, sense) = if chain[0].orientation() == Orientation::Reversed {
            (hi, -1.0)
        } else {
            (lo, 1.0)
        };
        (c.point_at(t, T).unwrap(), c.d1_at(t, T).unwrap() * sense)
    };
    let fraction = |p: Point| {
        let a0 = start.y.atan2(start.x);
        let turn = if (start.x * ahead.y - start.y * ahead.x) > 0.0 {
            1.0
        } else {
            -1.0
        };
        let a = p.y.atan2(p.x);
        ((a - a0) * turn).rem_euclid(core::f64::consts::TAU) / core::f64::consts::PI
    };
    let (top, wall) = rim_contacts(&model, &rounded.shape, 5.0, 10.0, fraction);
    assert!(
        top.len() > 16 && wall.len() > 16,
        "{} and {}",
        top.len(),
        wall.len()
    );
    for (s, setback) in top.iter().chain(&wall) {
        let law = hump_open(s.clamp(0.0, 1.0));
        assert!(
            (setback - law).abs() < 1e-3,
            "at {s} the contact stands {setback} from the rim, the law {law}"
        );
    }
}

/// A straight edge along a drum's ruling under a law of points: a drum of
/// radius 5, 10 tall, cut flat at x = 3, its flat meeting it along a ruling
/// at y = 4. The ball of radius `r` seated on the flat and inside the drum
/// has its centre at x = 3 - r, 5 - r from the axis, so its contact on the
/// flat stands at y = sqrt((5 - r)^2 - (3 - r)^2) and on the drum at
/// x = 5 (3 - r) / (5 - r); every contact on both rails is held there at
/// the law's radius for its height.
#[test]
fn a_law_of_points_rounds_a_flat_meeting_a_drum_along_its_ruling() {
    let mut model = Model::new();
    let drum = ogeom_algo::make_cylinder(&mut model, at(0.0, 0.0, 0.0), 5.0, 10.0, T)
        .unwrap()
        .shape;
    let away = ogeom_algo::make_box(&mut model, at(3.0, -10.0, -1.0), (10.0, 20.0, 12.0), T)
        .unwrap()
        .shape;
    let flat = ogeom_bool::cut(&mut model, &drum, &away, T).unwrap().shape;
    let ruling = edge_near(&model, &flat, [3.0, 4.0, 5.0]);
    let rounded = BlendRequest::new()
        .chain(
            std::slice::from_ref(&ruling).iter().cloned(),
            BlendSection::RoundLaw(hump().clone()),
        )
        .build(&mut model, &flat, T)
        .unwrap();
    valid(&model, &rounded.shape);
    assert!(rounded.history.is_deleted(&ruling));

    // The fraction along the ruling at a height, the way it runs.
    let upward = {
        let (c, (lo, hi)) = ogeom_algo::placed_edge_curve(&model, &ruling, T)
            .unwrap()
            .unwrap();
        let rises = c.point_at(hi, T).unwrap().z > c.point_at(lo, T).unwrap().z;
        rises != (ruling.orientation() == Orientation::Reversed)
    };
    let fraction = |z: f64| if upward { z / 10.0 } else { 1.0 - z / 10.0 };
    let (mut on_flat, mut on_drum) = (0, 0);
    for e in explore_unique(&model, &rounded.shape, ShapeType::Edge).unwrap() {
        let Some((c, (a, b))) = ogeom_algo::placed_edge_curve(&model, &e, T).unwrap() else {
            continue;
        };
        let points: Vec<Point> = (0..=32)
            .map(|i| c.point_at(a + (b - a) * f64::from(i) / 32.0, T).unwrap())
            .collect();
        // Rails run up the ruling's side from end face to end face: on the
        // flat beside it, or on the drum beside it (a fitted curve, held to
        // the drum within the band's fit).
        let (low, high) = points
            .iter()
            .fold((f64::MAX, f64::MIN), |(l, h), p| (l.min(p.z), h.max(p.z)));
        if high - low < 5.0 || points.iter().any(|p| p.y < 0.5) {
            continue;
        }
        if points
            .iter()
            .all(|p| (p.x - 3.0).abs() < 1e-6 && p.y < 4.0 - 1e-3)
        {
            for p in &points {
                let r = hump_open(fraction(p.z));
                let want = ((5.0 - r).powi(2) - (3.0 - r).powi(2)).sqrt();
                assert!(
                    (p.y - want).abs() < 1e-3,
                    "on the flat at z {}: y {} against {want}",
                    p.z,
                    p.y
                );
                on_flat += 1;
            }
        } else if points
            .iter()
            .all(|p| (p.x.hypot(p.y) - 5.0).abs() < 1e-3 && p.x < 3.0 - 1e-3)
        {
            for p in &points {
                let r = hump_open(fraction(p.z));
                let want = 5.0 * (3.0 - r) / (5.0 - r);
                assert!(
                    (p.x - want).abs() < 1e-3,
                    "on the drum at z {}: x {} against {want}",
                    p.z,
                    p.x
                );
                on_drum += 1;
            }
        }
    }
    assert!(on_flat > 16 && on_drum > 16, "{on_flat} and {on_drum}");
}

/// Two drums of radius 5 crossing square, the upright one about z and the
/// other about the line y = 0, z = 10, fused, and an edge of their seam:
/// an arc of an ellipse `z = 10 ± x` on the upright drum, ending at a pole
/// (0, ±5, 10) where the drums turn tangent.
///
/// The ball rolls outside both drums, its centre 5 + r from both axes; a
/// touch on the upright drum at (x, y, z) then puts it at radius
/// `5 |z - 10| / |x| - 5`, a touch on the other at `5 |x| / |z - 10| - 5`.
/// Each station's section stands square to the seam at its first touch,
/// so every rail point is held to the law at the seam's arc fraction of
/// its own foot there or of its ball's other touch's.
#[test]
fn a_law_of_points_rounds_a_seam_pinched_where_two_drums_turn_tangent() {
    let mut model = Model::new();
    let upright = ogeom_algo::make_cylinder(&mut model, at(0.0, 0.0, 0.0), 5.0, 20.0, T)
        .unwrap()
        .shape;
    let across_frame =
        Frame::new(Point::new(-20.0, 0.0, 10.0), Direction::X, Direction::Y, T).unwrap();
    let across = ogeom_algo::make_cylinder(&mut model, across_frame, 5.0, 40.0, T)
        .unwrap()
        .shape;
    let joined = ogeom_bool::fuse(&mut model, &upright, &across, T)
        .unwrap()
        .shape;
    let seam = explore_unique(&model, &joined, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .find(|e| {
            let (c, (a, b)) = ogeom_algo::placed_edge_curve(&model, e, T)
                .unwrap()
                .unwrap();
            [a, b].iter().any(|t| {
                let p = c.point_at(*t, T).unwrap();
                p.x.abs() < 1e-6 && (p.z - 10.0).abs() < 1e-6
            }) && (0..=8).all(|i| {
                let p = c.point_at(a + (b - a) * f64::from(i) / 8.0, T).unwrap();
                (p.x.hypot(p.y) - 5.0).abs() < 1e-6 && (p.y.hypot(p.z - 10.0) - 5.0).abs() < 1e-6
            })
        })
        .unwrap();

    // The seam sampled by arc length, the way the edge runs.
    let samples: Vec<(Point, f64)> = {
        let (c, (a, b)) = ogeom_algo::placed_edge_curve(&model, &seam, T)
            .unwrap()
            .unwrap();
        let mut points: Vec<Point> = (0..=20_000)
            .map(|i| {
                c.point_at(a + (b - a) * f64::from(i) / 20_000.0, T)
                    .unwrap()
            })
            .collect();
        if seam.orientation() == Orientation::Reversed {
            points.reverse();
        }
        let mut run = vec![0.0];
        for w in points.windows(2) {
            run.push(run[run.len() - 1] + w[0].distance(w[1]));
        }
        let total = run[run.len() - 1];
        points
            .into_iter()
            .zip(run.into_iter().map(|l| l / total))
            .collect()
    };
    let fraction = |p: Point| {
        samples
            .iter()
            .min_by(|a, b| a.0.distance(p).total_cmp(&b.0.distance(p)))
            .unwrap()
            .1
    };

    let rounded = BlendRequest::new()
        .chain(
            std::slice::from_ref(&seam).iter().cloned(),
            BlendSection::RoundLaw(hump().clone()),
        )
        .build(&mut model, &joined, T)
        .unwrap();
    valid(&model, &rounded.shape);
    assert!(rounded.history.is_deleted(&seam));

    let on_upright = |p: &Point| (p.x.hypot(p.y) - 5.0).abs() < 1e-3;
    let on_across = |p: &Point| (p.y.hypot(p.z - 10.0) - 5.0).abs() < 1e-3;
    let near_a_pole = |p: &Point| p.x.hypot(p.z - 10.0) < 1.5;
    let (mut held, mut largest) = (0, 0.0_f64);
    for e in explore_unique(&model, &rounded.shape, ShapeType::Edge).unwrap() {
        let Some((c, (a, b))) = ogeom_algo::placed_edge_curve(&model, &e, T).unwrap() else {
            continue;
        };
        let points: Vec<Point> = (0..=32)
            .map(|i| c.point_at(a + (b - a) * f64::from(i) / 32.0, T).unwrap())
            .collect();
        // A rail lies on one drum, a little off the other along all its run,
        // and bends with the seam: a drum's own seam line is straight.
        let (first, last) = (points[0], points[points.len() - 1]);
        let chord = (last - first) / first.distance(last).max(1e-12);
        if points
            .iter()
            .all(|p| ((*p - first) - chord * (*p - first).dot(chord)).magnitude() < 1e-6)
        {
            continue;
        }
        let upright_rail = points.iter().all(on_upright)
            && points
                .iter()
                .all(|p| (p.y.hypot(p.z - 10.0) - 5.0).abs() < 3.0)
            && points.iter().any(|p| !on_across(p));
        let across_rail = points.iter().all(on_across)
            && points.iter().all(|p| (p.x.hypot(p.y) - 5.0).abs() < 3.0)
            && points.iter().any(|p| !on_upright(p));
        if !upright_rail && !across_rail {
            continue;
        }
        for p in points.iter().filter(|p| !near_a_pole(p)) {
            let (r, other) = if upright_rail {
                let k = (p.z - 10.0).abs() / p.x.abs();
                let centre = Point::new(p.x * k, p.y * k, p.z);
                let s = 5.0 / (5.0 * k);
                let other = Point::new(centre.x, centre.y * s, 10.0 + (centre.z - 10.0) * s);
                (5.0 * k - 5.0, other)
            } else {
                let k = p.x.abs() / (p.z - 10.0).abs();
                let centre = Point::new(p.x, p.y * k, 10.0 + (p.z - 10.0) * k);
                let s = 1.0 / k;
                (
                    5.0 * k - 5.0,
                    Point::new(centre.x * s, centre.y * s, centre.z),
                )
            };
            let off = (r - hump_open(fraction(*p)))
                .abs()
                .min((r - hump_open(fraction(other))).abs());
            assert!(
                off < 1e-3,
                "a rail point {p:?} holds radius {r}, {off} off the law"
            );
            largest = largest.max(r);
            held += 1;
        }
    }
    assert!(held > 32, "{held} rail points");
    assert!(largest > 1.5, "the ball grows to {largest} along the seam");
}

/// Where a point stands against the rounded square a 10 mm block's top
/// makes once its verticals are rounded at 2, the square [2, 8]^2 grown by
/// 2: its distance from the square's border, and the arc length of its
/// foot there from (2, 0) going round anticlockwise. Its foot is the
/// nearest point of the inner square grown out along the way to the point.
fn on_rounded_square(x: f64, y: f64) -> (f64, f64) {
    use core::f64::consts::{FRAC_PI_2, PI};
    let (cx, cy) = (x.clamp(2.0, 8.0), y.clamp(2.0, 8.0));
    let (qx, qy) = (x - cx, y - cy);
    let turned = (qy.atan2(qx) + FRAC_PI_2).rem_euclid(2.0 * PI);
    let walked = if turned < FRAC_PI_2 {
        cx - 2.0
    } else if turned < PI {
        6.0 + cy - 2.0
    } else if turned < 3.0 * FRAC_PI_2 {
        12.0 + 8.0 - cx
    } else {
        18.0 + 8.0 - cy
    };
    ((qx.hypot(qy) - 2.0).abs(), walked + 2.0 * turned)
}

/// The top loop of a rounded-rectangle pad, four
/// sides between two planes and four quarter turns between the top and a
/// drum, each continuing the next, rounded as one chain under a law of
/// points that closes round the loop. The law `(0, 0.5), (0.5, 1)` on a
/// closed chain is level at both points and reads the same either way
/// round, so only where the run starts places it: at the first edge's own
/// start. Each band's contact on a wall stands the law's radius below the
/// top, straight under the crease, and its contact on the top the law's
/// radius in from the crease; both are held to the law at the arc fraction
/// of their foot on the crease, within the two tenths of a micron a
/// marched band is fitted to. The round lies between the loop's
/// constant rounds at the law's least and largest radius.
#[test]
fn a_law_of_points_rounds_the_top_loop_of_a_rounded_rectangle_pad() {
    let mut model = Model::new();
    let block = ogeom_algo::make_box(&mut model, at(0.0, 0.0, 0.0), (10.0, 10.0, 10.0), T)
        .unwrap()
        .shape;
    let ends = |m: &Model, e: &Shape| {
        let (c, (a, b)) = ogeom_algo::placed_edge_curve(m, e, T).unwrap().unwrap();
        (c.point_at(a, T).unwrap(), c.point_at(b, T).unwrap())
    };
    let verticals: Vec<Shape> = explore_unique(&model, &block, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            let (a, b) = ends(&model, e);
            (a.z - b.z).abs() > 5.0
        })
        .collect();
    let pad = ogeom_fillet::BlendRequest::new()
        .round(verticals.iter().cloned(), 2.0)
        .build(&mut model, &block, T)
        .unwrap()
        .shape;
    let top_loop: Vec<Shape> = explore_unique(&model, &pad, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            let (a, b) = ends(&model, e);
            (a.z - 10.0).abs() < 1e-9 && (b.z - 10.0).abs() < 1e-9
        })
        .collect();
    assert_eq!(top_loop.len(), 8, "four sides and four quarter turns");
    let law = RadiusLaw::Points(vec![(0.0, 0.5), (0.5, 1.0)]);
    let closed_law = |s: f64| {
        let (t, y0, y1) = if s <= 0.5 {
            (s / 0.5, 0.5, 1.0)
        } else {
            ((s - 0.5) / 0.5, 1.0, 0.5)
        };
        (2.0 * t * t * t - 3.0 * t * t + 1.0) * y0 + (3.0 * t * t - 2.0 * t * t * t) * y1
    };
    let rounded = BlendRequest::new()
        .chain(
            top_loop.iter().cloned(),
            BlendSection::RoundLaw(law.clone()),
        )
        .build(&mut model, &pad, T)
        .unwrap();
    valid(&model, &rounded.shape);
    for e in &top_loop {
        assert!(rounded.history.is_deleted(e));
    }

    let perimeter = 24.0 + 4.0 * core::f64::consts::PI;
    let foot = on_rounded_square;
    let start = {
        let (c, (a, b)) = ogeom_algo::placed_edge_curve(&model, &top_loop[0], T)
            .unwrap()
            .unwrap();
        let t = if top_loop[0].orientation() == Orientation::Reversed {
            b
        } else {
            a
        };
        let p = c.point_at(t, T).unwrap();
        foot(p.x, p.y).1
    };
    let fraction = |l: f64| ((l - start) / perimeter).rem_euclid(1.0);
    let (mut on_top, mut on_wall, mut worst) = (0, 0, 0.0_f64);
    for e in explore_unique(&model, &rounded.shape, ShapeType::Edge).unwrap() {
        let Some((c, (a, b))) = ogeom_algo::placed_edge_curve(&model, &e, T).unwrap() else {
            continue;
        };
        let points: Vec<Point> = (0..=24)
            .map(|i| c.point_at(a + (b - a) * f64::from(i) / 24.0, T).unwrap())
            .collect();
        let top_rail = points.iter().all(|p| {
            let (d, _) = foot(p.x, p.y);
            (p.z - 10.0).abs() < 1e-6 && d > 0.4 && d < 1.1
        });
        let wall_rail = points.iter().all(|p| {
            let (d, _) = foot(p.x, p.y);
            d < 1e-3 && 10.0 - p.z > 0.4 && 10.0 - p.z < 1.1
        });
        for p in &points {
            let (d, l) = foot(p.x, p.y);
            let off = if top_rail {
                on_top += 1;
                // The crease point the contact stands in from is a radius
                // away along the inward normal; its foot is the contact's.
                (d - closed_law(fraction(l))).abs()
            } else if wall_rail {
                on_wall += 1;
                (10.0 - p.z - closed_law(fraction(l))).abs()
            } else {
                break;
            };
            assert!(off < 2e-4, "a contact at {p:?} stands {off} off the law");
            worst = worst.max(off);
        }
    }
    assert!(
        on_top > 100 && on_wall > 100,
        "{on_top} on the top, {on_wall} on the walls"
    );

    let v = volume(&model, &rounded.shape, 1e-3);
    let mut constant = |r: f64| {
        let built = ogeom_fillet::BlendRequest::new()
            .round(top_loop.iter().cloned(), r)
            .build(&mut model, &pad, T)
            .unwrap();
        volume(&model, &built.shape, 1e-3)
    };
    let (thin, thick) = (constant(0.5), constant(1.0));
    assert!(thick < v && v < thin, "{thick} < {v} < {thin}");
}

/// The contacts of a law's round along a block's top edges, each held to
/// the law at its place along the run away from the corners, where bands
/// meet: on the top, the law's radius in from the crease; on the wall,
/// the law's radius below the top. `crease` reads a point's distance from
/// the nearest crease of the run in plan, and its place along the run.
fn top_contacts(
    model: &Model,
    shape: &Shape,
    height: f64,
    crease: impl Fn(Point) -> Option<(f64, f64)>,
    law: impl Fn(f64) -> f64,
) -> (usize, usize, f64) {
    let (mut on_top, mut on_wall, mut worst) = (0, 0, 0.0_f64);
    for e in explore_unique(model, shape, ShapeType::Edge).unwrap() {
        let Some((c, (a, b))) = ogeom_algo::placed_edge_curve(model, &e, T).unwrap() else {
            continue;
        };
        let points: Vec<Point> = (0..=32)
            .map(|i| c.point_at(a + (b - a) * f64::from(i) / 32.0, T).unwrap())
            .collect();
        // The points of it away from the corners, read against the run.
        let (points, read): (Vec<Point>, Vec<(f64, f64)>) = points
            .iter()
            .filter_map(|p| crease(*p).map(|r| (*p, r)))
            .unzip();
        if points.len() < 8 {
            continue;
        }
        let top_rail = points
            .iter()
            .zip(&read)
            .all(|(p, (d, _))| (p.z - height).abs() < 1e-9 && *d > 0.5 && *d < 2.5);
        let wall_rail = points
            .iter()
            .zip(&read)
            .all(|(p, (d, _))| d.abs() < 1e-9 && height - p.z > 0.5 && height - p.z < 2.5);
        for (p, (d, s)) in points.iter().zip(&read) {
            let off = if top_rail {
                on_top += 1;
                (d - law(*s)).abs()
            } else if wall_rail {
                on_wall += 1;
                (height - p.z - law(*s)).abs()
            } else {
                break;
            };
            assert!(off < 1e-6, "a contact at {p:?} stands {off} off the law");
            worst = worst.max(off);
        }
    }
    (on_top, on_wall, worst)
}

/// Two top edges of a block meeting square at a corner, one open chain
/// under a law: each straight band's envelope exact under the law over its
/// own stretch, the two meeting at the corner at the law's one radius
/// there, the cuts taking their union as two constant bands' do. Away from
/// the corner every contact stands at the law's radius for its place along
/// the run; the round lies between the constant rounds of the chain at
/// the law's least and largest radius.
#[test]
fn a_law_of_points_rounds_two_edges_turning_at_a_convex_corner() {
    let mut model = Model::new();
    let block = ogeom_algo::make_box(&mut model, at(0.0, 0.0, 0.0), (20.0, 20.0, 10.0), T)
        .unwrap()
        .shape;
    let two = [
        edge_near(&model, &block, [10.0, 0.0, 10.0]),
        edge_near(&model, &block, [0.0, 10.0, 10.0]),
    ];
    let rounded = BlendRequest::new()
        .chain(two.iter().cloned(), BlendSection::RoundLaw(hump().clone()))
        .build(&mut model, &block, T)
        .unwrap();
    valid(&model, &rounded.shape);
    for e in &two {
        assert!(rounded.history.is_deleted(e));
    }
    // Along the run from the first edge's far end, through the corner, to
    // the second's: the law reads the same either way along it.
    let crease = |p: Point| -> Option<(f64, f64)> {
        if p.x < 2.5 && p.y < 2.5 {
            None
        } else if p.y < p.x {
            Some((p.y, (20.0 - p.x) / 40.0))
        } else {
            Some((p.x, (20.0 + p.y) / 40.0))
        }
    };
    let (on_top, on_wall, worst) = top_contacts(&model, &rounded.shape, 10.0, crease, hump_open);
    assert!(
        on_top > 32 && on_wall > 32,
        "{on_top} and {on_wall}, worst {worst}"
    );

    let v = volume(&model, &rounded.shape, 1e-3);
    let mut constant = |r: f64| {
        let built = ogeom_fillet::BlendRequest::new()
            .round(two.iter().cloned(), r)
            .build(&mut model, &block, T)
            .unwrap();
        volume(&model, &built.shape, 1e-3)
    };
    let (one, two) = (constant(1.0), constant(2.0));
    assert!(two < v && v < one, "{two} < {v} < {one}");
}

/// A block's whole top loop, four edges turning square at four convex
/// corners, under a law of points that closes round it: `(0, 1), (0.5,
/// 2)` on a closed chain is level at both points and reads the same either
/// way round, so only the run's start, the first edge's own start, places
/// it. Away from the corners every contact stands at the law's radius.
#[test]
fn a_law_of_points_rounds_a_block_s_top_loop_turning_at_its_corners() {
    let mut model = Model::new();
    let block = ogeom_algo::make_box(&mut model, at(0.0, 0.0, 0.0), (20.0, 20.0, 10.0), T)
        .unwrap()
        .shape;
    let top: Vec<Shape> = [[10.0, 0.0], [20.0, 10.0], [10.0, 20.0], [0.0, 10.0]]
        .iter()
        .map(|[x, y]| edge_near(&model, &block, [*x, *y, 10.0]))
        .collect();
    let law = RadiusLaw::Points(vec![(0.0, 1.0), (0.5, 2.0)]);
    let rounded = BlendRequest::new()
        .chain(top.iter().cloned(), BlendSection::RoundLaw(law.clone()))
        .build(&mut model, &block, T)
        .unwrap();
    valid(&model, &rounded.shape);
    let start = {
        let (c, (a, b)) = ogeom_algo::placed_edge_curve(&model, &top[0], T)
            .unwrap()
            .unwrap();
        let t = if top[0].orientation() == Orientation::Reversed {
            b
        } else {
            a
        };
        c.point_at(t, T).unwrap()
    };
    // Place round the square anticlockwise from (0, 0), and the start's.
    let round = |x: f64, y: f64| -> f64 {
        if y <= x.min(20.0 - x) {
            x
        } else if 20.0 - x <= y.min(20.0 - y) {
            20.0 + y
        } else if 20.0 - y <= x.min(20.0 - x) {
            40.0 + 20.0 - x
        } else {
            60.0 + 20.0 - y
        }
    };
    let from = round(start.x, start.y);
    let crease = |p: Point| -> Option<(f64, f64)> {
        let near_corner = [(0.0, 0.0), (20.0, 0.0), (20.0, 20.0), (0.0, 20.0)]
            .iter()
            .any(|(cx, cy)| (p.x - cx).abs() < 2.5 && (p.y - cy).abs() < 2.5);
        if near_corner {
            return None;
        }
        let d = p.x.min(p.y).min(20.0 - p.x).min(20.0 - p.y);
        Some((d, ((round(p.x, p.y) - from) / 80.0).rem_euclid(1.0)))
    };
    let closed_law = |s: f64| {
        let (t, y0, y1) = if s <= 0.5 {
            (s / 0.5, 1.0, 2.0)
        } else {
            ((s - 0.5) / 0.5, 2.0, 1.0)
        };
        (2.0 * t * t * t - 3.0 * t * t + 1.0) * y0 + (3.0 * t * t - 2.0 * t * t * t) * y1
    };
    let (on_top, on_wall, worst) = top_contacts(&model, &rounded.shape, 10.0, crease, closed_law);
    assert!(
        on_top > 64 && on_wall > 64,
        "{on_top} and {on_wall}, worst {worst}"
    );
}

/// A block with one vertical corner cut off at 45 degrees, its top loop
/// of five edges under a law of points that closes round it. At the cut's
/// two corners the turns are oblique: each band, carried past the vertex
/// at the law's radius there, runs out as the constant band of that
/// radius alone does, and the cuts take their union. The round is valid,
/// takes the material at each oblique corner's crease, and lies between
/// the loop's constant rounds at the law's least and largest radius.
#[test]
fn a_law_of_points_rounds_a_top_loop_turning_obliquely_at_a_cut_corner() {
    let mut model = Model::new();
    let block = ogeom_algo::make_box(&mut model, at(0.0, 0.0, 0.0), (20.0, 20.0, 10.0), T)
        .unwrap()
        .shape;
    let slant = ogeom_math::Vector::new(1.0, -1.0, 0.0) / 2.0_f64.sqrt();
    let along = ogeom_math::Vector::new(1.0, 1.0, 0.0) / 2.0_f64.sqrt();
    let origin = Point::new(14.0, 0.0, -1.0) - along * 20.0;
    let away = ogeom_algo::make_box(
        &mut model,
        Frame::new(origin, Direction::Z, Direction::new(slant, T).unwrap(), T).unwrap(),
        (20.0, 40.0, 12.0),
        T,
    )
    .unwrap()
    .shape;
    let cut = ogeom_bool::cut(&mut model, &block, &away, T).unwrap().shape;
    let top: Vec<Shape> = [
        [7.0, 0.0],
        [17.0, 3.0],
        [20.0, 13.0],
        [10.0, 20.0],
        [0.0, 10.0],
    ]
    .iter()
    .map(|[x, y]| edge_near(&model, &cut, [*x, *y, 10.0]))
    .collect();
    let law = RadiusLaw::Points(vec![(0.0, 1.0), (0.5, 2.0)]);
    let rounded = BlendRequest::new()
        .chain(top.iter().cloned(), BlendSection::RoundLaw(law.clone()))
        .build(&mut model, &cut, T)
        .unwrap();
    valid(&model, &rounded.shape);
    // A point a fifth in from both walls and below the top at each oblique
    // corner: in the block, and outside every ball of radius one or more
    // rolled along there, so the round takes it.
    for (corner, inward) in [
        (
            Point::new(14.0, 0.0, 10.0),
            ogeom_math::Vector::new(-0.3827, 0.9239, 0.0),
        ),
        (
            Point::new(20.0, 6.0, 10.0),
            ogeom_math::Vector::new(-0.9239, 0.3827, 0.0),
        ),
    ] {
        let probe = corner + inward * 0.2 - ogeom_math::Vector::new(0.0, 0.0, 0.2);
        let given = ogeom_algo::classify_in_solid_exact(&model, &cut, probe, T).unwrap();
        let left = ogeom_algo::classify_in_solid_exact(&model, &rounded.shape, probe, T).unwrap();
        assert_eq!(given, ogeom_algo::Containment::In, "{probe:?}");
        assert_eq!(left, ogeom_algo::Containment::Out, "{probe:?}");
    }
    let v = volume(&model, &rounded.shape, 1e-3);
    let mut constant = |r: f64| {
        let built = ogeom_fillet::BlendRequest::new()
            .round(top.iter().cloned(), r)
            .build(&mut model, &cut, T)
            .unwrap();
        volume(&model, &built.shape, 1e-3)
    };
    let (one, two) = (constant(1.0), constant(2.0));
    assert!(two < v && v < one, "{two} < {v} < {one}");
}

/// A rounded-rectangle pad with one vertical left sharp: its top loop runs
/// through three quarter turns tangent to the sides and turns square at
/// the sharp corner, under a law of points that closes round it. The
/// tangent junctions join the bands into one run from one side of the
/// sharp corner round to the other, which is opened in the middle of a
/// side, built in two halves meeting flush; the square turn takes the two
/// bands' union. The round is valid and lies between the loop's constant
/// rounds at the law's least and largest radius.
#[test]
fn a_law_of_points_rounds_a_pad_s_top_loop_with_one_corner_left_sharp() {
    let mut model = Model::new();
    let block = ogeom_algo::make_box(&mut model, at(0.0, 0.0, 0.0), (10.0, 10.0, 10.0), T)
        .unwrap()
        .shape;
    let ends = |m: &Model, e: &Shape| {
        let (c, (a, b)) = ogeom_algo::placed_edge_curve(m, e, T).unwrap().unwrap();
        (c.point_at(a, T).unwrap(), c.point_at(b, T).unwrap())
    };
    let verticals: Vec<Shape> = explore_unique(&model, &block, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            let (a, b) = ends(&model, e);
            (a.z - b.z).abs() > 5.0 && !(a.x > 5.0 && a.y > 5.0)
        })
        .collect();
    assert_eq!(verticals.len(), 3);
    let pad = ogeom_fillet::BlendRequest::new()
        .round(verticals.iter().cloned(), 2.0)
        .build(&mut model, &block, T)
        .unwrap()
        .shape;
    let top_loop: Vec<Shape> = explore_unique(&model, &pad, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            let (a, b) = ends(&model, e);
            (a.z - 10.0).abs() < 1e-9 && (b.z - 10.0).abs() < 1e-9
        })
        .collect();
    assert_eq!(top_loop.len(), 7, "four sides and three quarter turns");
    let law = RadiusLaw::Points(vec![(0.0, 0.5), (0.5, 1.0)]);
    let rounded = BlendRequest::new()
        .chain(
            top_loop.iter().cloned(),
            BlendSection::RoundLaw(law.clone()),
        )
        .build(&mut model, &pad, T)
        .unwrap();
    valid(&model, &rounded.shape);
    let v = volume(&model, &rounded.shape, 1e-3);
    let mut constant = |r: f64| {
        let built = ogeom_fillet::BlendRequest::new()
            .round(top_loop.iter().cloned(), r)
            .build(&mut model, &pad, T)
            .unwrap();
        volume(&model, &built.shape, 1e-3)
    };
    let (thin, thick) = (constant(0.5), constant(1.0));
    assert!(thick < v && v < thin, "{thick} < {v} < {thin}");
}

/// An L-shaped block's top loop, its six edges turning at five convex
/// corners and one re-entrant one, under a law of points that closes
/// round it: across the re-entrant turn each band is carried on at the
/// law's radius there to the plane bisecting the turn and the two are
/// joined in it, as two constant bands of that radius are. The round is
/// valid and lies between the loop's constant rounds at the law's least
/// and largest radius.
#[test]
fn a_law_of_points_rounds_an_l_block_s_top_loop_across_its_re_entrant_corner() {
    let mut model = Model::new();
    let block = ogeom_algo::make_box(&mut model, at(0.0, 0.0, 0.0), (20.0, 20.0, 10.0), T)
        .unwrap()
        .shape;
    let notch = ogeom_algo::make_box(&mut model, at(10.0, 10.0, -1.0), (20.0, 20.0, 12.0), T)
        .unwrap()
        .shape;
    let l = ogeom_bool::cut(&mut model, &block, &notch, T)
        .unwrap()
        .shape;
    let top: Vec<Shape> = [
        [10.0, 0.0],
        [20.0, 5.0],
        [15.0, 10.0],
        [10.0, 15.0],
        [5.0, 20.0],
        [0.0, 10.0],
    ]
    .iter()
    .map(|[x, y]| edge_near(&model, &l, [*x, *y, 10.0]))
    .collect();
    let law = RadiusLaw::Points(vec![(0.0, 1.0), (0.5, 2.0)]);
    let rounded = BlendRequest::new()
        .chain(top.iter().cloned(), BlendSection::RoundLaw(law.clone()))
        .build(&mut model, &l, T)
        .unwrap();
    valid(&model, &rounded.shape);
    let v = volume(&model, &rounded.shape, 1e-3);
    let mut constant = |r: f64| {
        let built = ogeom_fillet::BlendRequest::new()
            .round(top.iter().cloned(), r)
            .build(&mut model, &l, T)
            .unwrap();
        volume(&model, &built.shape, 1e-3)
    };
    let (one, two) = (constant(1.0), constant(2.0));
    assert!(two < v && v < one, "{two} < {v} < {one}");
}

/// An L-shaped block whose inner wall along y leans 10 degrees off
/// upright, its foot out under the notch: the wall through `x = 10` beside
/// the notch, the square one through `y = 10`. The two bands meeting at
/// the re-entrant corner `(10, 10, 10)` have sections no reflection
/// carries onto each other.
fn drafted_l(model: &mut Model) -> Shape {
    let block = ogeom_algo::make_box(model, at(0.0, 0.0, 0.0), (20.0, 20.0, 10.0), T)
        .unwrap()
        .shape;
    let lean = 10.0_f64.to_radians();
    let normal = ogeom_math::Vector::new(lean.cos(), 0.0, lean.sin());
    let up = ogeom_math::Vector::new(-lean.sin(), 0.0, lean.cos());
    let origin = Point::new(10.0, 10.0, 10.0) - up * 15.0;
    let notch = ogeom_algo::make_box(
        model,
        Frame::new(
            origin,
            Direction::new(up, T).unwrap(),
            Direction::new(normal, T).unwrap(),
            T,
        )
        .unwrap(),
        (20.0, 20.0, 30.0),
        T,
    )
    .unwrap()
    .shape;
    ogeom_bool::cut(model, &block, &notch, T).unwrap().shape
}

/// The drafted L-block's two top edges meeting at its re-entrant corner,
/// one chain under a linear law from 1 to 2. Each band follows the law to
/// the vertex and holds level past it, and the corner takes what lies
/// above both. The round is valid and lies between the constant rounds at
/// 1 and 2. Away from the corner every contact on the top stands at the
/// law's radius for its place along the run: on the square wall's band a
/// radius off the crease, on the drafted one `tan 40°` of it, the walls
/// standing 90 and 80 degrees off the top's normal.
#[test]
fn a_linear_law_rounds_a_re_entrant_corner_beside_a_drafted_wall() {
    let mut model = Model::new();
    let l = drafted_l(&mut model);
    let chain = [
        edge_near(&model, &l, [15.0, 10.0, 10.0]),
        edge_near(&model, &l, [10.0, 15.0, 10.0]),
    ];
    let law = RadiusLaw::Linear {
        start: 1.0,
        end: 2.0,
    };
    let rounded = BlendRequest::new()
        .chain(chain.iter().cloned(), BlendSection::RoundLaw(law.clone()))
        .build(&mut model, &l, T)
        .unwrap();
    valid(&model, &rounded.shape);
    let v = volume(&model, &rounded.shape, 1e-3);
    let mut constant = |r: f64| {
        let built = ogeom_fillet::BlendRequest::new()
            .round(chain.iter().cloned(), r)
            .build(&mut model, &l, T)
            .unwrap();
        volume(&model, &built.shape, 1e-3)
    };
    let (one, two) = (constant(1.0), constant(2.0));
    assert!(two < v && v < one, "{two} < {v} < {one}");
    // The run starts at the first edge's start: at (20, 10) where it runs
    // into the corner, else at (10, 20), the second edge's far end.
    let first_start = {
        let (c, (a, b)) = ogeom_algo::placed_edge_curve(&model, &chain[0], T)
            .unwrap()
            .unwrap();
        let t = if chain[0].orientation() == Orientation::Reversed {
            b
        } else {
            a
        };
        c.point_at(t, T).unwrap()
    };
    let from_square_end = first_start.x > 15.0;
    let draft = 40.0_f64.to_radians().tan();
    let mut read = 0;
    for e in explore_unique(&model, &rounded.shape, ShapeType::Edge).unwrap() {
        let Some((c, (a, b))) = ogeom_algo::placed_edge_curve(&model, &e, T).unwrap() else {
            continue;
        };
        for i in 0..=128 {
            let p = c.point_at(a + (b - a) * f64::from(i) / 128.0, T).unwrap();
            if (p.z - 10.0).abs() > 1e-9 || p.distance(Point::new(10.0, 10.0, 10.0)) < 4.0 {
                continue;
            }
            // Along the run from the square wall's far end, and the
            // contact's offset from its crease over the law's radius.
            let (along, off, scale) = if p.x > 10.0 && p.y < 10.0 && p.x < 19.5 {
                (20.0 - p.x, 10.0 - p.y, 1.0)
            } else if p.y > 10.0 && p.x < 10.0 && p.y < 19.5 {
                (p.y, 10.0 - p.x, draft)
            } else {
                continue;
            };
            if !(0.3..3.0).contains(&off) {
                continue;
            }
            let s = if from_square_end {
                along / 20.0
            } else {
                1.0 - along / 20.0
            };
            let miss = (off - (1.0 + s) * scale).abs();
            assert!(miss < 1e-6, "a contact at {p:?} stands {miss} off the law");
            read += 1;
        }
    }
    assert!(read > 64, "{read} contacts read");
}

/// The drafted L-block's drafted top edge and the top edge it turns into
/// at the outside corner `(10, 20, 10)`, one chain under a linear law from
/// 1 to 1.5. The drafted wall's foot leans out under the far face there,
/// so the far edge's band runs on past the vertex below the top, inside
/// the material, before it leaves through the drafted wall. The round is
/// valid and lies between the constant rounds at 1 and 1.5, and away from
/// the corners every contact on the top stands at the law's radius for its
/// place along the run: a radius off the crease on the square face's band,
/// `tan 40°` of it on the drafted one.
#[test]
fn a_linear_law_rounds_a_convex_turn_beside_a_drafted_wall() {
    let mut model = Model::new();
    let l = drafted_l(&mut model);
    let chain = [
        edge_near(&model, &l, [10.0, 15.0, 10.0]),
        edge_near(&model, &l, [5.0, 20.0, 10.0]),
    ];
    let law = RadiusLaw::Linear {
        start: 1.0,
        end: 1.5,
    };
    let rounded = BlendRequest::new()
        .chain(chain.iter().cloned(), BlendSection::RoundLaw(law.clone()))
        .build(&mut model, &l, T)
        .unwrap();
    valid(&model, &rounded.shape);
    let v = volume(&model, &rounded.shape, 1e-3);
    let mut constant = |r: f64| {
        let built = ogeom_fillet::BlendRequest::new()
            .round(chain.iter().cloned(), r)
            .build(&mut model, &l, T)
            .unwrap();
        volume(&model, &built.shape, 1e-3)
    };
    let (one, most) = (constant(1.0), constant(1.5));
    assert!(most < v && v < one, "{most} < {v} < {one}");
    // The run starts at the first edge's start: at (10, 10) where it runs
    // into the corner, else at (0, 20), the second edge's far end.
    let first_start = {
        let (c, (a, b)) = ogeom_algo::placed_edge_curve(&model, &chain[0], T)
            .unwrap()
            .unwrap();
        let t = if chain[0].orientation() == Orientation::Reversed {
            b
        } else {
            a
        };
        c.point_at(t, T).unwrap()
    };
    let from_drafted_end = first_start.y < 15.0;
    let draft = 40.0_f64.to_radians().tan();
    let mut read = 0;
    for e in explore_unique(&model, &rounded.shape, ShapeType::Edge).unwrap() {
        let Some((c, (a, b))) = ogeom_algo::placed_edge_curve(&model, &e, T).unwrap() else {
            continue;
        };
        for i in 0..=128 {
            let p = c.point_at(a + (b - a) * f64::from(i) / 128.0, T).unwrap();
            let corner = p.distance(Point::new(10.0, 20.0, 10.0)) < 4.0
                || p.distance(Point::new(10.0, 10.0, 10.0)) < 4.0;
            if (p.z - 10.0).abs() > 1e-9 || corner {
                continue;
            }
            // Along the run from the drafted edge's far end, and the
            // contact's offset from its crease over the law's radius.
            let (along, off, scale) = if p.x < 10.0 && p.x > 7.0 && p.y > 10.0 && p.y < 17.0 {
                (p.y - 10.0, 10.0 - p.x, draft)
            } else if p.y < 20.0 && p.y > 17.0 && p.x > 0.5 && p.x < 7.0 {
                (20.0 - p.x, 20.0 - p.y, 1.0)
            } else {
                continue;
            };
            if !(0.3..3.0).contains(&off) {
                continue;
            }
            let s = if from_drafted_end {
                along / 20.0
            } else {
                1.0 - along / 20.0
            };
            let miss = (off - 0.5f64.mul_add(s, 1.0) * scale).abs();
            assert!(miss < 1e-6, "a contact at {p:?} stands {miss} off the law");
            read += 1;
        }
    }
    assert!(read > 64, "{read} contacts read");
}

/// The drafted L-block's whole top loop under a law of points that closes
/// round it: across its re-entrant corner and its
/// convex turn beside the drafted wall, valid, and between the loop's
/// constant rounds at the law's least and largest radius.
#[test]
fn a_law_of_points_rounds_a_drafted_l_block_s_top_loop() {
    let mut model = Model::new();
    let l = drafted_l(&mut model);
    let top: Vec<Shape> = [
        [10.0, 0.0],
        [20.0, 5.0],
        [15.0, 10.0],
        [10.0, 15.0],
        [5.0, 20.0],
        [0.0, 10.0],
    ]
    .iter()
    .map(|[x, y]| edge_near(&model, &l, [*x, *y, 10.0]))
    .collect();
    let law = RadiusLaw::Points(vec![(0.0, 1.0), (0.5, 2.0)]);
    let rounded = BlendRequest::new()
        .chain(top.iter().cloned(), BlendSection::RoundLaw(law.clone()))
        .build(&mut model, &l, T)
        .unwrap();
    valid(&model, &rounded.shape);
    let v = volume(&model, &rounded.shape, 1e-3);
    let mut constant = |r: f64| {
        let built = ogeom_fillet::BlendRequest::new()
            .round(top.iter().cloned(), r)
            .build(&mut model, &l, T)
            .unwrap();
        volume(&model, &built.shape, 1e-3)
    };
    let (one, two) = (constant(1.0), constant(2.0));
    assert!(two < v && v < one, "{two} < {v} < {one}");
}

/// A block with a groove 1 wide and 1 deep cut beside its front top edge,
/// a strip 0.5 wide left on top between them.
fn grooved(model: &mut Model) -> (Shape, Shape) {
    let block = ogeom_algo::make_box(model, at(0.0, 0.0, 0.0), (20.0, 20.0, 10.0), T)
        .unwrap()
        .shape;
    let groove = ogeom_algo::make_box(model, at(-1.0, 0.5, 9.0), (22.0, 1.0, 2.0), T)
        .unwrap()
        .shape;
    let grooved = ogeom_bool::cut(model, &block, &groove, T).unwrap().shape;
    let front = edge_near(model, &grooved, [10.0, 0.0, 10.0]);
    (grooved, front)
}

/// What a round of radius `r` on the grooved block's front edge takes off
/// in its section: the square corner's `r² (1 - π/4)` less the groove's
/// air inside it, where the ball's arc, about `(r, 10 - r)`, runs over the
/// groove between `y = 0.5` and `1.5`.
fn grooved_section(r: f64) -> f64 {
    let (a, b) = (0.5_f64, 1.5_f64.min(r));
    let mut air = 0.0;
    if b > a {
        let n = 2000;
        let h = (b - a) / f64::from(n);
        for k in 0..n {
            let y = h.mul_add(f64::from(k) + 0.5, a);
            let arc = 10.0 - r + (y - r).mul_add(-(y - r), r * r).max(0.0).sqrt();
            air += (10.0 - arc.max(9.0)).max(0.0) * h;
        }
    }
    r * r * (1.0 - core::f64::consts::FRAC_PI_4) - air
}

/// A law's radius at a fraction of its edge, in closed form.
type Radius = fn(f64) -> f64;

/// Under radii from 1 to 2 the ball's contact on the grooved block's top
/// stands past the strip: over the groove, where the solid is open, up to
/// 1.5, and on the block beyond it past that. The constant round reads
/// such a contact so (on any face of the solid it holds; in the open the
/// band runs on over it and is cut off there), and so does a law, station
/// by station at its own radius. Every section of the straight band under
/// a law is the ball's exact arc at the law's radius there, so the round
/// takes off the section area at that radius integrated along the edge.
#[test]
fn a_law_whose_ball_runs_off_a_narrow_face_is_cut_off_as_the_constant_round() {
    let along = |radius: &dyn Fn(f64) -> f64| {
        let n = 4000;
        (0..n)
            .map(|k| grooved_section(radius((f64::from(k) + 0.5) / f64::from(n))))
            .sum::<f64>()
            * 20.0
            / f64::from(n)
    };
    let linear = |s: f64, e: f64| RadiusLaw::Linear { start: s, end: e };
    let laws: [(RadiusLaw, Radius); 4] = [
        (hump(), hump_open),
        (linear(1.5, 2.5), |f| 1.5 + f),
        (linear(2.5, 1.5), |f| 2.5 - f),
        // From the strip, over the groove, onto the block beyond.
        (linear(0.3, 2.0), |f| 1.7f64.mul_add(f, 0.3)),
    ];
    for (law, radius) in laws {
        let mut model = Model::new();
        let (solid, front) = grooved(&mut model);
        let before = volume(&model, &solid, 1e-4);
        let built = BlendRequest::new()
            .chain(
                std::slice::from_ref(&front).iter().cloned(),
                BlendSection::RoundLaw(law.clone()),
            )
            .build(&mut model, &solid, T)
            .unwrap_or_else(|e| panic!("{law:?}: {e}"));
        valid(&model, &built.shape);
        let taken = before - volume(&model, &built.shape, 1e-4);
        let expected = along(&radius);
        assert!(
            (taken - expected).abs() <= 1e-6 * expected,
            "{law:?}: {taken} against {expected}"
        );
    }
    // A law level at 2 is the constant round at 2, and between the
    // constant rounds' sections at its least and largest radius lies the
    // hump's.
    let mut model = Model::new();
    let (solid, front) = grooved(&mut model);
    let before = volume(&model, &solid, 1e-4);
    let level = BlendRequest::new()
        .chain(
            std::slice::from_ref(&front).iter().cloned(),
            BlendSection::RoundLaw(linear(2.0, 2.0).clone()),
        )
        .build(&mut model, &solid, T)
        .unwrap();
    let constant = BlendRequest::new()
        .round([front.clone()], 2.0)
        .build(&mut model, &solid, T)
        .unwrap();
    let (a, b) = (
        volume(&model, &level.shape, 1e-4),
        volume(&model, &constant.shape, 1e-4),
    );
    assert!((a - b).abs() <= 1e-9 * b, "{a} against {b}");
    assert!((before - b - 20.0 * grooved_section(2.0)).abs() <= 1e-6 * b);
    let hump_taken = along(&hump_open);
    assert!(20.0 * grooved_section(1.0) < hump_taken && hump_taken < 20.0 * grooved_section(2.0));
}

/// A block with a step raised beside its front top edge, a strip 0.5 wide
/// left on top below it: past the strip the ball's contact on the top's
/// plane stands in the step's material. A law reaching past the strip
/// anywhere along the edge is refused by name. The constant round keeps
/// its surface and cuts under the step (ADR 0001, amendment "M5c, non-local
/// rounds keep their surfaces"): the block loses its spandrel whole along
/// the edge's 20.
#[test]
fn a_law_whose_ball_runs_off_a_narrow_face_into_the_material_is_refused_by_name() {
    let mut model = Model::new();
    let block = ogeom_algo::make_box(&mut model, at(0.0, 0.0, 0.0), (20.0, 20.0, 10.0), T)
        .unwrap()
        .shape;
    let step = ogeom_algo::make_box(&mut model, at(0.0, 0.5, 10.0), (20.0, 19.5, 2.0), T)
        .unwrap()
        .shape;
    let stepped = ogeom_bool::fuse(&mut model, &block, &step, T)
        .unwrap()
        .shape;
    let front = edge_near(&model, &stepped, [10.0, 0.0, 10.0]);
    let says = |r: ogeom_core::OgeomResult<ogeom_algo::Built>| {
        let why = r.err().map(|e| e.to_string()).unwrap_or_default();
        assert!(
            why.contains("across a face that does not reach so far"),
            "{why}"
        );
    };
    for law in [
        hump(),
        RadiusLaw::Linear {
            start: 0.3,
            end: 2.0,
        },
        RadiusLaw::Linear {
            start: 1.5,
            end: 2.5,
        },
    ] {
        says(
            BlendRequest::new()
                .chain(
                    std::slice::from_ref(&front).iter().cloned(),
                    BlendSection::RoundLaw(law.clone()),
                )
                .build(&mut model, &stepped, T),
        );
    }
    says(
        BlendRequest::new()
            .edge(
                front.clone(),
                BlendSection::RoundLaw(RadiusLaw::Linear {
                    start: 0.3,
                    end: 2.0,
                }),
            )
            .build(&mut model, &stepped, T),
    );
    let before = volume(&model, &stepped, 1e-4);
    let constant = BlendRequest::new()
        .round([front.clone()], 1.5)
        .build(&mut model, &stepped, T)
        .unwrap()
        .shape;
    assert!(ogeom_algo::check(&model, &constant, T).unwrap().is_valid());
    let taken = before - volume(&model, &constant, 1e-4);
    let spandrel = 1.5 * 1.5 * (1.0 - core::f64::consts::FRAC_PI_4) * 20.0;
    assert!(
        (taken - spandrel).abs() <= 1e-6 * spandrel,
        "{taken} against {spandrel}"
    );
}

/// A block with its front top edge bevelled 0.3 back, the bevel a strip
/// too narrow for a ball of the law's least radius to sit on. Rounded
/// under the hump along the edge between the bevel and the front wall,
/// the strip is taken off whole at every radius of the law, as the
/// constant round takes it off at one: the band is the law's exact
/// envelope between the front wall and the top, so the round is the plain
/// block's front top edge rounded under the same law, the bevel inside
/// the corner it takes. By points and linearly, the two volumes agree.
#[test]
fn a_law_takes_a_narrow_strip_beside_its_edge_off_whole() {
    let mut model = Model::new();
    let plain = ogeom_algo::make_box(&mut model, at(0.0, 0.0, 0.0), (20.0, 20.0, 10.0), T)
        .unwrap()
        .shape;
    let top_front = edge_near(&model, &plain, [10.0, 0.0, 10.0]);
    let bevelled = ogeom_fillet::BlendRequest::new()
        .chamfer([top_front.clone()], 0.3)
        .build(&mut model, &plain, T)
        .unwrap()
        .shape;
    let beside = edge_near(&model, &bevelled, [10.0, 0.0, 9.7]);
    // From 1.2 the ball no longer sits on the bevel, whose width is 0.424
    // against a setback of 0.414 r.
    let high_hump = RadiusLaw::Points(vec![(0.0, 1.2), (0.5, 2.0), (1.0, 1.2)]);
    let plain_round = BlendRequest::new()
        .chain(
            std::slice::from_ref(&top_front).iter().cloned(),
            BlendSection::RoundLaw(high_hump.clone()),
        )
        .build(&mut model, &plain, T)
        .unwrap();
    let bevel_round = BlendRequest::new()
        .chain(
            std::slice::from_ref(&beside).iter().cloned(),
            BlendSection::RoundLaw(high_hump.clone()),
        )
        .build(&mut model, &bevelled, T)
        .unwrap();
    valid(&model, &bevel_round.shape);
    let (a, b) = (
        volume(&model, &plain_round.shape, 1e-3),
        volume(&model, &bevel_round.shape, 1e-3),
    );
    assert!(
        (a - b).abs() < 1e-4,
        "the plain round takes {a}, the bevelled {b}"
    );
    let plain_linear = BlendRequest::new()
        .edge(
            top_front.clone(),
            BlendSection::RoundLaw(RadiusLaw::Linear {
                start: 1.2,
                end: 2.0,
            }),
        )
        .build(&mut model, &plain, T)
        .unwrap();
    let bevel_linear = BlendRequest::new()
        .edge(
            beside.clone(),
            BlendSection::RoundLaw(RadiusLaw::Linear {
                start: 1.2,
                end: 2.0,
            }),
        )
        .build(&mut model, &bevelled, T)
        .unwrap();
    valid(&model, &bevel_linear.shape);
    let (a, b) = (
        volume(&model, &plain_linear.shape, 1e-3),
        volume(&model, &bevel_linear.shape, 1e-3),
    );
    assert!(
        (a - b).abs() < 1e-4,
        "linearly, the plain round takes {a}, the bevelled {b}"
    );
}

/// A block's front top edge bevelled 0.3 back, and the edge between the
/// bevel and the front wall: the bevel is 0.424 wide, and a ball of
/// radius r on that edge touches it 0.414 r back, so it sits on the bevel
/// up to r = 1.024 and takes it off whole past that.
fn bevelled_block(model: &mut Model) -> (Shape, Shape) {
    let plain = ogeom_algo::make_box(model, at(0.0, 0.0, 0.0), (20.0, 20.0, 10.0), T)
        .unwrap()
        .shape;
    let top_front = edge_near(model, &plain, [10.0, 0.0, 10.0]);
    let bevelled = ogeom_fillet::BlendRequest::new()
        .chamfer([top_front.clone()], 0.3)
        .build(model, &plain, T)
        .unwrap()
        .shape;
    let beside = edge_near(model, &bevelled, [10.0, 0.0, 9.7]);
    (bevelled, beside)
}

/// What a law of points rising from `r` to `r + raise` at the middle of
/// the bevelled block's edge and back takes off, less what the constant
/// round at `r` takes off.
fn raised_beyond_constant(r: f64, raise: f64) -> f64 {
    let mut model = Model::new();
    let (bevelled, beside) = bevelled_block(&mut model);
    let constant = BlendRequest::new()
        .round([beside.clone()], r)
        .build(&mut model, &bevelled, T)
        .unwrap();
    let law = RadiusLaw::Points(vec![(0.0, r), (0.5, r + raise), (1.0, r)]);
    let lawful = BlendRequest::new()
        .chain(
            std::slice::from_ref(&beside).iter().cloned(),
            BlendSection::RoundLaw(law.clone()),
        )
        .build(&mut model, &bevelled, T)
        .unwrap();
    valid(&model, &lawful.shape);
    volume(&model, &constant.shape, 1e-3) - volume(&model, &lawful.shape, 1e-3)
}

#[test]
fn a_law_whose_ball_sits_on_a_narrow_strip_rounds_the_edge_beside_it() {
    // Level laws raised a little at r = 1, where the ball sits on the
    // bevel, and at r = 1.2, where it takes it off: either way the law's
    // extra take-off shrinks with the raise, ten times less for a raise
    // ten times less, as a law tending to the constant round does.
    for r in [1.0, 1.2] {
        let (small, large) = (
            raised_beyond_constant(r, 1e-3),
            raised_beyond_constant(r, 1e-2),
        );
        assert!(
            small > 0.0 && large > 0.0,
            "at {r}, raises take off {small} and {large} more"
        );
        let ratio = large / small;
        assert!(
            (ratio - 10.0).abs() < 1.0,
            "at {r}, raises of 1e-3 and 1e-2 take off {small} and {large} more: {ratio}"
        );
    }
    // A law from 0.9 to 1, the ball on the bevel throughout, takes off
    // between what the constant rounds at its ends take off.
    let mut model = Model::new();
    let (bevelled, beside) = bevelled_block(&mut model);
    let given = volume(&model, &bevelled, 1e-3);
    let taken = |model: &Model, s: &Shape| given - volume(model, s, 1e-3);
    let low = BlendRequest::new()
        .round([beside.clone()], 0.9)
        .build(&mut model, &bevelled, T)
        .unwrap();
    let high = BlendRequest::new()
        .round([beside.clone()], 1.0)
        .build(&mut model, &bevelled, T)
        .unwrap();
    let linear = BlendRequest::new()
        .edge(
            beside.clone(),
            BlendSection::RoundLaw(RadiusLaw::Linear {
                start: 0.9,
                end: 1.0,
            }),
        )
        .build(&mut model, &bevelled, T)
        .unwrap();
    valid(&model, &linear.shape);
    let (low, high, linear) = (
        taken(&model, &low.shape),
        taken(&model, &high.shape),
        taken(&model, &linear.shape),
    );
    assert!(
        low < linear && linear < high,
        "0.9 takes off {low}, 1 {high}, the law between them {linear}"
    );
}

#[test]
fn a_law_sitting_on_a_narrow_strip_at_one_end_and_taking_it_off_at_the_other_is_refused() {
    let mut model = Model::new();
    let (bevelled, beside) = bevelled_block(&mut model);
    let refusal = BlendRequest::new()
        .edge(
            beside.clone(),
            BlendSection::RoundLaw(RadiusLaw::Linear {
                start: 1.0,
                end: 1.5,
            }),
        )
        .build(&mut model, &bevelled, T)
        .map(|_| ())
        .unwrap_err()
        .to_string();
    assert!(
        refusal.contains("sits on a narrow face beside the edge"),
        "{refusal}"
    );
}

/// A drum cut flat at x = 3: the ruling where the flat meets the drum and
/// the drum's top rim, turning where they meet, under the hump law. The
/// ruling's band is marched under its window of the law (a flat beside a
/// drum has one section only at one radius); the two meet in rounds. The
/// round is valid, takes at least what the rim alone takes at the law's
/// least radius and at most what both edges alone take at its largest.
#[test]
fn a_law_of_points_rounds_a_drum_s_ruling_turning_into_its_rim() {
    let mut model = Model::new();
    let drum = ogeom_algo::make_cylinder(&mut model, at(0.0, 0.0, 0.0), 5.0, 10.0, T)
        .unwrap()
        .shape;
    let away = ogeom_algo::make_box(&mut model, at(3.0, -10.0, -1.0), (10.0, 20.0, 12.0), T)
        .unwrap()
        .shape;
    let flat = ogeom_bool::cut(&mut model, &drum, &away, T).unwrap().shape;
    let chain = [
        edge_near(&model, &flat, [3.0, 4.0, 5.0]),
        edge_near(&model, &flat, [-5.0, 0.0, 10.0]),
    ];
    let rounded = BlendRequest::new()
        .chain(
            chain.iter().cloned(),
            BlendSection::RoundLaw(hump().clone()),
        )
        .build(&mut model, &flat, T)
        .unwrap();
    valid(&model, &rounded.shape);
    // The run is the ruling and the rim's arc round the far side, from
    // (3, -4) to (3, 4): the hump reads the same either way along it, so a
    // height z up the ruling stands at z / length of the run. On the flat
    // beside the ruling, away from the corner, the contact stands at
    // y = sqrt((5 - r)^2 - (3 - r)^2) for the law's radius there.
    let run = 10.0 + 5.0 * (core::f64::consts::TAU - 2.0 * 4.0_f64.atan2(3.0));
    let mut on_flat = 0;
    for e in explore_unique(&model, &rounded.shape, ShapeType::Edge).unwrap() {
        let Some((c, (a, b))) = ogeom_algo::placed_edge_curve(&model, &e, T).unwrap() else {
            continue;
        };
        let points: Vec<Point> = (0..=32)
            .map(|i| c.point_at(a + (b - a) * f64::from(i) / 32.0, T).unwrap())
            .filter(|p| p.z > 0.5 && p.z < 7.0)
            .collect();
        if points.len() < 8
            || !points
                .iter()
                .all(|p| (p.x - 3.0).abs() < 1e-6 && p.y > 0.5 && p.y < 4.0 - 1e-3)
        {
            continue;
        }
        for p in &points {
            let r = hump_open(p.z / run);
            let want = ((5.0 - r).powi(2) - (3.0 - r).powi(2)).sqrt();
            assert!(
                (p.y - want).abs() < 1e-3,
                "on the flat at z {}: y {} against {want}",
                p.z,
                p.y
            );
            on_flat += 1;
        }
    }
    assert!(on_flat > 8, "{on_flat} contacts on the flat");
    // What the chain takes is at least what its rim alone takes at the
    // law's least radius, and at most what both edges alone take at its
    // largest, as any round of the two together is.
    let given = volume(&model, &flat, 1e-3);
    let mut alone = |edge: &Shape, r: f64| {
        let built = BlendRequest::new()
            .round([edge.clone()], r)
            .build(&mut model, &flat, T)
            .unwrap();
        given - volume(&model, &built.shape, 1e-3)
    };
    let least = alone(&chain[1], 1.0);
    let most = alone(&chain[0], 2.0) + alone(&chain[1], 2.0);
    let taken = given - volume(&model, &rounded.shape, 1e-3);
    assert!(least < taken && taken < most, "{least} < {taken} < {most}");
}

#[test]
fn a_variable_radius_refuses_by_name_what_it_does_not_round() {
    let mut model = Model::new();
    let drum = ogeom_algo::make_cylinder(&mut model, at(0.0, 0.0, 0.0), 10.0, 20.0, T)
        .unwrap()
        .shape;
    let rim = edge_near(&model, &drum, [0.0, -10.0, 20.0]);
    let linear = RadiusLaw::Linear {
        start: 1.0,
        end: 2.0,
    };
    let refusal = |r: ogeom_core::OgeomResult<ogeom_algo::Built>| match r {
        Err(e) => e.to_string(),
        Ok(_) => panic!("rounded what it should refuse"),
    };
    let jump = refusal(
        BlendRequest::new()
            .chain(
                std::slice::from_ref(&rim).iter().cloned(),
                BlendSection::RoundLaw(linear.clone()),
            )
            .build(&mut model, &drum, T),
    );
    assert!(
        jump.contains("jumps where a closed chain meets its start"),
        "{jump}"
    );

    let (half, rim) = half_drum(&mut model);
    let two = [rim, edge_near(&model, &half, [0.0, 0.0, 10.0])];
    let mixed = refusal(
        BlendRequest::new()
            .chain(two.iter().cloned(), BlendSection::RoundLaw(hump().clone()))
            .build(&mut model, &half, T),
    );
    assert!(
        mixed.contains("a marched band meets a straight one"),
        "{mixed}"
    );
    for (law, says) in [
        (RadiusLaw::Points(vec![]), "no points"),
        (
            RadiusLaw::Points(vec![(0.5, 1.0), (0.25, 2.0)]),
            "must increase",
        ),
        (RadiusLaw::Points(vec![(1.5, 1.0)]), "off its chain"),
        (
            RadiusLaw::Points(vec![(0.0, 1.0), (1.0, -1.0)]),
            "rounds nothing",
        ),
    ] {
        let why = refusal(
            BlendRequest::new()
                .chain(
                    two[..1].iter().cloned(),
                    BlendSection::RoundLaw(law.clone()),
                )
                .build(&mut model, &half, T),
        );
        assert!(why.contains(says), "{why}");
    }
}

/// The half drum's rim under laws steep at one end of the arc or the
/// other. The crease ends on the cut, whose plane holds the ball's section
/// at the vertex at every radius (the touches square to the rim there), so
/// the band stops at the vertex capped in the cut's own plane rather than
/// running a step past it with a cap a hair off the cut. Each builds, valid;
/// the two laws are mirror images over a half drum symmetric about the
/// plane x = 0, and their rounds take the same volume; every contact
/// stands at the law's setback for its place along the arc; each lies
/// between the constant rounds of the law's least and largest radius.
#[test]
fn a_law_steep_at_an_open_arc_s_end_caps_in_the_cut_it_ends_on() {
    let mut model = Model::new();
    let mut volumes = Vec::new();
    for law in [
        RadiusLaw::Points(vec![(0.0, 1.0), (0.15, 2.0), (1.0, 2.0)]),
        RadiusLaw::Points(vec![(0.0, 2.0), (0.85, 2.0), (1.0, 1.0)]),
    ] {
        let (half, rim) = half_drum(&mut model);
        let rounded = BlendRequest::new()
            .chain(
                std::slice::from_ref(&rim).iter().cloned(),
                BlendSection::RoundLaw(law.clone()),
            )
            .build(&mut model, &half, T)
            .unwrap();
        valid(&model, &rounded.shape);
        let (start, ahead) = {
            let (c, (lo, hi)) = ogeom_algo::placed_edge_curve(&model, &rim, T)
                .unwrap()
                .unwrap();
            let (t, sense) = if rim.orientation() == Orientation::Reversed {
                (hi, -1.0)
            } else {
                (lo, 1.0)
            };
            (c.point_at(t, T).unwrap(), c.d1_at(t, T).unwrap() * sense)
        };
        let fraction = |p: Point| {
            let a0 = start.y.atan2(start.x);
            let turn = if (start.x * ahead.y - start.y * ahead.x) > 0.0 {
                1.0
            } else {
                -1.0
            };
            ((p.y.atan2(p.x) - a0) * turn).rem_euclid(core::f64::consts::TAU)
                / core::f64::consts::PI
        };
        let profile = |s: f64| {
            let RadiusLaw::Points(points) = &law else {
                unreachable!()
            };
            // Fritsch-Butland over three points, as the law reads them.
            let (x, y): (Vec<f64>, Vec<f64>) = points.iter().copied().unzip();
            let secant = [(y[1] - y[0]) / (x[1] - x[0]), (y[2] - y[1]) / (x[2] - x[1])];
            let middle = if secant[0] * secant[1] > 0.0 {
                let (h0, h1) = (x[1] - x[0], x[2] - x[1]);
                let (w0, w1) = (2.0 * h1 + h0, 2.0 * h0 + h1);
                (w0 + w1) / (w0 / secant[0] + w1 / secant[1])
            } else {
                0.0
            };
            let slopes = [secant[0], middle, secant[1]];
            let i = usize::from(s > x[1]);
            let h = x[i + 1] - x[i];
            let t = ((s - x[i]) / h).clamp(0.0, 1.0);
            let (t2, t3) = (t * t, t * t * t);
            (2.0 * t3 - 3.0 * t2 + 1.0) * y[i]
                + (t3 - 2.0 * t2 + t) * slopes[i] * h
                + (3.0 * t2 - 2.0 * t3) * y[i + 1]
                + (t3 - t2) * slopes[i + 1] * h
        };
        let (top, wall) = rim_contacts(&model, &rounded.shape, 5.0, 10.0, fraction);
        assert!(
            top.len() > 16 && wall.len() > 16,
            "{} and {}",
            top.len(),
            wall.len()
        );
        for (s, setback) in top.iter().chain(&wall) {
            let want = profile(s.clamp(0.0, 1.0));
            assert!(
                (setback - want).abs() < 1e-3,
                "at {s} the contact stands {setback} from the rim, the law {want}"
            );
        }
        let v = volume(&model, &rounded.shape, 1e-3);
        let mut constant = |r: f64| {
            let (d, e) = half_drum(&mut model);
            let built = BlendRequest::new()
                .round([e.clone()], r)
                .build(&mut model, &d, T)
                .unwrap()
                .shape;
            volume(&model, &built, 1e-3)
        };
        let (one, two) = (constant(1.0), constant(2.0));
        assert!(two < v && v < one, "{two} < {v} < {one}");
        volumes.push(v);
    }
    assert!(
        (volumes[0] - volumes[1]).abs() < 1e-6,
        "mirror laws take {} and {}",
        volumes[0],
        volumes[1]
    );
}

/// The law `(0.2, 1.6), (0.5, 2.4), (0.8, 1.6)` in closed form: level at
/// 1.6 before 0.2 and past 0.8, where it is held, and each half a cubic
/// level at both ends, the secants changing sign at the middle.
fn rise_and_fall(s: f64) -> f64 {
    let t = ((0.5 - (s - 0.5).abs() - 0.2) / 0.3).clamp(0.0, 1.0);
    0.8f64.mul_add(t * t * 2.0f64.mul_add(-t, 3.0), 1.6)
}

fn rise_and_fall_law() -> RadiusLaw {
    RadiusLaw::Points(vec![(0.2, 1.6), (0.5, 2.4), (0.8, 1.6)])
}

/// What the grooved front band takes off over the first `length` of the
/// edge, its radius at `x` the law at fraction `x / whole`, less the
/// section at `level`, where given, over the same stretch.
fn grooved_along(law: Radius, whole: f64, length: f64, level: Option<f64>) -> f64 {
    let n = 8000;
    let h = length / f64::from(n);
    (0..n)
        .map(|k| {
            let x = h * (f64::from(k) + 0.5);
            grooved_section(law(x / whole)) - level.map_or(0.0, grooved_section)
        })
        .sum::<f64>()
        * h
}

/// The grooved block's front edge in two pieces: two blocks fused side by
/// side, then grooved, leave the edge split at `x = 10` where the pieces
/// continue each other. Under a law across the tangent junction the round
/// is the one edge's: the section at the law's radius, cut off over the
/// groove and resting on the block beyond, integrated along both pieces.
#[test]
fn a_law_over_a_chain_beside_a_narrow_face_is_cut_off_across_a_tangent_junction() {
    let mut model = Model::new();
    let a = ogeom_algo::make_box(&mut model, at(0.0, 0.0, 0.0), (10.0, 20.0, 10.0), T)
        .unwrap()
        .shape;
    let b = ogeom_algo::make_box(&mut model, at(10.0, 0.0, 0.0), (10.0, 20.0, 10.0), T)
        .unwrap()
        .shape;
    let both = ogeom_bool::fuse(&mut model, &a, &b, T).unwrap().shape;
    let groove = ogeom_algo::make_box(&mut model, at(-1.0, 0.5, 9.0), (22.0, 1.0, 2.0), T)
        .unwrap()
        .shape;
    let solid = ogeom_bool::cut(&mut model, &both, &groove, T)
        .unwrap()
        .shape;
    let pieces = [
        edge_near(&model, &solid, [5.0, 0.0, 10.0]),
        edge_near(&model, &solid, [15.0, 0.0, 10.0]),
    ];
    assert!(!pieces[0].is_same(&pieces[1]));
    let before = volume(&model, &solid, 1e-4);
    let built = BlendRequest::new()
        .chain(
            pieces.iter().cloned(),
            BlendSection::RoundLaw(rise_and_fall_law().clone()),
        )
        .build(&mut model, &solid, T)
        .unwrap_or_else(|e| panic!("{e}"));
    valid(&model, &built.shape);
    let taken = before - volume(&model, &built.shape, 1e-4);
    let expected = grooved_along(rise_and_fall, 20.0, 20.0, None);
    assert!(
        (taken - expected).abs() <= 1e-6 * expected,
        "{taken} against {expected}"
    );
}

/// The grooved block's front edge turning into the strip's end edge at
/// `x = 20`, 0.5 long, under a law level at 1.6 over the end edge and the
/// last 4.1 of the front: the corner is the constant chain's at 1.6, and
/// along the front the law's section takes off what it does past that,
/// cut off over the groove. A law reaching past the strip into a raised
/// step's material is refused, as the constant round is.
#[test]
fn a_law_over_a_chain_beside_a_narrow_face_is_cut_off_across_a_convex_turn() {
    let mut model = Model::new();
    let (solid, front) = grooved(&mut model);
    let side = edge_near(&model, &solid, [20.0, 0.25, 10.0]);
    let before = volume(&model, &solid, 1e-4);
    let chain = [front, side];
    let constant = ogeom_fillet::BlendRequest::new()
        .round(chain.iter().cloned(), 1.6)
        .build(&mut model, &solid, T)
        .unwrap();
    let corner = before - volume(&model, &constant.shape, 1e-4);
    let built = BlendRequest::new()
        .chain(
            chain.iter().cloned(),
            BlendSection::RoundLaw(rise_and_fall_law().clone()),
        )
        .build(&mut model, &solid, T)
        .unwrap_or_else(|e| panic!("{e}"));
    valid(&model, &built.shape);
    let taken = before - volume(&model, &built.shape, 1e-4);
    let expected = corner + grooved_along(rise_and_fall, 20.5, 20.0, Some(1.6));
    assert!(
        (taken - expected).abs() <= 1e-6 * expected,
        "{taken} against {expected}"
    );

    let block = ogeom_algo::make_box(&mut model, at(0.0, 0.0, 0.0), (20.0, 20.0, 10.0), T)
        .unwrap()
        .shape;
    let step = ogeom_algo::make_box(&mut model, at(0.0, 0.5, 10.0), (20.0, 19.5, 2.0), T)
        .unwrap()
        .shape;
    let stepped = ogeom_bool::fuse(&mut model, &block, &step, T)
        .unwrap()
        .shape;
    let chain = [
        edge_near(&model, &stepped, [10.0, 0.0, 10.0]),
        edge_near(&model, &stepped, [20.0, 0.25, 10.0]),
    ];
    let why = BlendRequest::new()
        .chain(
            chain.iter().cloned(),
            BlendSection::RoundLaw(rise_and_fall_law().clone()),
        )
        .build(&mut model, &stepped, T)
        .err()
        .map(|e| e.to_string())
        .unwrap_or_default();
    assert!(
        why.contains("across a face that does not reach so far"),
        "{why}"
    );
}

/// A drum of radius 10 and height 10 with a ring groove 1 wide and 1 deep
/// cut into its top, from radius 8.5 to 9.5, leaving a ring 0.5 wide on
/// the cap beside the rim; and the rim's arcs.
fn ringed_drum(model: &mut Model) -> (Shape, Vec<Shape>) {
    let drum = ogeom_algo::make_cylinder(model, at(0.0, 0.0, 0.0), 10.0, 10.0, T)
        .unwrap()
        .shape;
    let outer = ogeom_algo::make_cylinder(model, at(0.0, 0.0, 9.0), 9.5, 2.0, T)
        .unwrap()
        .shape;
    let inner = ogeom_algo::make_cylinder(model, at(0.0, 0.0, 9.0), 8.5, 2.0, T)
        .unwrap()
        .shape;
    let ring = ogeom_bool::cut(model, &outer, &inner, T).unwrap().shape;
    let solid = ogeom_bool::cut(model, &drum, &ring, T).unwrap().shape;
    let rim = rim_arcs(model, &solid);
    (solid, rim)
}

/// The edges of `solid` on the circle of radius 10 at height 10.
fn rim_arcs(model: &Model, solid: &Shape) -> Vec<Shape> {
    explore_unique(model, solid, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            let Some((c, (a, b))) = ogeom_algo::placed_edge_curve(model, e, T).unwrap() else {
                return false;
            };
            (0..=8).all(|i| {
                let p = c
                    .point_at((b - a).mul_add(f64::from(i) / 8.0, a), T)
                    .unwrap();
                (p.z - 10.0).abs() < 1e-9 && (p.x.hypot(p.y) - 10.0).abs() < 1e-9
            })
        })
        .collect()
}

/// What a round of radius `r` on the ringed drum's rim takes off, turned
/// once round the axis, per unit angle: the moment about the axis of its
/// section, the corner between the cap and the wall outside the ball's
/// arc about `(10 - r, 10 - r)`, less the groove's air inside it.
fn ringed_moment(r: f64) -> f64 {
    let n = 4000;
    let h = r / f64::from(n);
    let a = 10.0 - r;
    (0..n)
        .map(|k| {
            let rho = h.mul_add(f64::from(k) + 0.5, a);
            let arc = a + (rho - a).mul_add(-(rho - a), r * r).max(0.0).sqrt();
            let mut top = 10.0 - arc;
            if (8.5..=9.5).contains(&rho) {
                top -= (10.0 - arc.max(9.0)).max(0.0);
            }
            rho * top * h
        })
        .sum()
}

/// The law `(0, 1.6), (0.5, 2.4)` round a closed chain in closed form:
/// every slope level, the secants either side of each point changing sign.
fn ring_law(s: f64) -> f64 {
    let t = (0.5 - (s - 0.5).abs()) / 0.5;
    0.8f64.mul_add(t * t * 2.0f64.mul_add(-t, 3.0), 1.6)
}

/// The ringed drum's rim under a closed law from 1.6 to 2.4: past the ring
/// the ball's contact on the cap stands over the groove, then on the cap
/// beyond it, and the marched band is cut off over the groove as the
/// constant torus band is. The section at the law's radius in each plane
/// through the axis, turned round it, is what the round takes off, within
/// the march's fit (measured 1.5e-6), between the constant rounds at the
/// law's least and largest radius. A ring raised beside the rim's strip,
/// where the contact stands in the material, is refused under the law. The
/// constant round there keeps its surface and notches the ring's underside
/// (ADR 0001, amendment "M5c, non-local rounds keep their surfaces"): it
/// takes off the whole spandrel, its section turned about the axis at its
/// centroid.
#[test]
fn a_law_round_a_marched_rim_beside_a_narrow_face_is_cut_off_as_the_constant_round() {
    let law = RadiusLaw::Points(vec![(0.0, 1.6), (0.5, 2.4)]);
    let mut model = Model::new();
    let (solid, rim) = ringed_drum(&mut model);
    let before = volume(&model, &solid, 1e-4);
    let built = BlendRequest::new()
        .chain(rim.iter().cloned(), BlendSection::RoundLaw(law.clone()))
        .build(&mut model, &solid, T)
        .unwrap_or_else(|e| panic!("{e}"));
    valid(&model, &built.shape);
    let taken = before - volume(&model, &built.shape, 1e-4);
    let n = 400;
    let expected = core::f64::consts::TAU
        * (0..n)
            .map(|k| ringed_moment(ring_law((f64::from(k) + 0.5) / f64::from(n))))
            .sum::<f64>()
        / f64::from(n);
    assert!(
        (taken - expected).abs() <= 1e-5 * expected,
        "{taken} against {expected}"
    );
    let (least, largest) = (
        core::f64::consts::TAU * ringed_moment(1.6),
        core::f64::consts::TAU * ringed_moment(2.4),
    );
    assert!(
        least < taken && taken < largest,
        "{least} < {taken} < {largest}"
    );

    let drum = ogeom_algo::make_cylinder(&mut model, at(0.0, 0.0, 0.0), 10.0, 10.0, T)
        .unwrap()
        .shape;
    let raised = ogeom_algo::make_cylinder(&mut model, at(0.0, 0.0, 10.0), 9.5, 2.0, T)
        .unwrap()
        .shape;
    let stepped = ogeom_bool::fuse(&mut model, &drum, &raised, T)
        .unwrap()
        .shape;
    let rim = rim_arcs(&model, &stepped);
    let why = BlendRequest::new()
        .chain(rim.iter().cloned(), BlendSection::RoundLaw(law.clone()))
        .build(&mut model, &stepped, T)
        .err()
        .map(|e| e.to_string())
        .unwrap_or_default();
    assert!(
        why.contains("across a face that does not reach so far"),
        "{why}"
    );
    let before =
        ogeom_algo::volume_properties(&model, &stepped, ogeom_mesh::Deflection::default(), T)
            .unwrap()
            .mass;
    let notched = ogeom_fillet::BlendRequest::new()
        .round(rim.iter().cloned(), 1.6)
        .build(&mut model, &stepped, T)
        .unwrap();
    assert!(
        ogeom_algo::check(&model, &notched.shape, T)
            .unwrap()
            .is_valid()
    );
    let after =
        ogeom_algo::volume_properties(&model, &notched.shape, ogeom_mesh::Deflection::default(), T)
            .unwrap()
            .mass;
    let (r, pi) = (1.6_f64, core::f64::consts::PI);
    let section = (1.0 - pi / 4.0) * r * r;
    let centroid = r * (10.0 - 3.0 * pi) / (3.0 * (4.0 - pi));
    let spandrel = core::f64::consts::TAU * (10.0 - centroid) * section;
    assert!(
        (before - after - spandrel).abs() <= 1e-5 * spandrel,
        "{} against {spandrel}",
        before - after
    );
}

/// A drum's rim bevelled 0.3, the edge between the bevel and the wall
/// rounded under a closed law from 1 to 1.15: at 1 the ball sits on the
/// bevel, setting back 0.414 against its 0.424, and past about 1.02 it
/// runs off it over the cap at every station, where the constant round
/// would take the bevel off whole or refuse (at 1.15 it refuses), not cut
/// the band off under the cap. The law is refused by name, at its largest
/// radius, as the constant round is there.
#[test]
fn a_law_round_a_rim_crossing_a_bevel_s_width_is_refused_by_name() {
    let mut model = Model::new();
    let drum = ogeom_algo::make_cylinder(&mut model, at(0.0, 0.0, 0.0), 10.0, 10.0, T)
        .unwrap()
        .shape;
    let rim = rim_arcs(&model, &drum);
    let bevelled = ogeom_fillet::BlendRequest::new()
        .chamfer(rim.iter().cloned(), 0.3)
        .build(&mut model, &drum, T)
        .unwrap()
        .shape;
    let low: Vec<Shape> = explore_unique(&model, &bevelled, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            let Some((c, (u, v))) = ogeom_algo::placed_edge_curve(&model, e, T).unwrap() else {
                return false;
            };
            (0..=8).all(|i| {
                let p = c
                    .point_at((v - u).mul_add(f64::from(i) / 8.0, u), T)
                    .unwrap();
                (p.z - 9.7).abs() < 1e-6 && (p.x.hypot(p.y) - 10.0).abs() < 1e-6
            })
        })
        .collect();
    assert!(!low.is_empty());
    let law = RadiusLaw::Points(vec![(0.0, 1.0), (0.5, 1.15)]);
    let why = BlendRequest::new()
        .chain(low.iter().cloned(), BlendSection::RoundLaw(law.clone()))
        .build(&mut model, &bevelled, T)
        .err()
        .map(|e| e.to_string())
        .unwrap_or_default();
    assert!(
        why.contains("across a face that does not reach so far"),
        "{why}"
    );
}

/// Variable laws and conic distances, on a box's edge, a drum's rim and a
/// cut drum's chain, each build a valid solid that deletes the edges it
/// rounds; a chain of no edges is refused by name.
#[test]
#[ignore = "heavy"]
fn variable_laws_and_conic_tools_build_valid_rounds_that_delete_their_edges() {
    use ogeom_fillet::RoundProfile;
    let mut model = Model::new();
    let block = ogeom_algo::make_box(&mut model, at(0.0, 0.0, 0.0), (10.0, 10.0, 10.0), T)
        .unwrap()
        .shape;
    let edge = edge_near(&model, &block, [0.0, 0.0, 5.0]);
    let face = ogeom_topo::ancestors_of(&model, &block, &edge, ShapeType::Face).unwrap()[0].clone();
    for (start, end) in [(1.0, 2.0), (2.0, 2.0)] {
        let built = BlendRequest::new()
            .edge(
                edge.clone(),
                BlendSection::RoundLaw(RadiusLaw::Linear { start, end }),
            )
            .build(&mut model, &block, T)
            .unwrap();
        valid(&model, &built.shape);
        assert!(built.history.is_deleted(&edge));
    }
    let linear = RadiusLaw::Linear {
        start: 1.0,
        end: 2.0,
    };
    let built = BlendRequest::new()
        .edge(
            edge.clone(),
            BlendSection::DistanceLaws {
                face: face.clone(),
                on_face: linear.clone(),
                on_other: linear.clone(),
                profile: RoundProfile::Elliptical,
            },
        )
        .build(&mut model, &block, T)
        .unwrap();
    valid(&model, &built.shape);
    assert!(built.history.is_deleted(&edge));

    let drum = ogeom_algo::make_cylinder(&mut model, at(0.0, 0.0, 0.0), 5.0, 10.0, T)
        .unwrap()
        .shape;
    let rim = edge_near(&model, &drum, [-5.0, 0.0, 10.0]);
    let face = ogeom_topo::ancestors_of(&model, &drum, &rim, ShapeType::Face).unwrap()[0].clone();
    let built = BlendRequest::new()
        .chain(
            std::slice::from_ref(&rim).iter().cloned(),
            BlendSection::RoundLaw(hump().clone()),
        )
        .build(&mut model, &drum, T)
        .unwrap();
    valid(&model, &built.shape);
    assert!(built.history.is_deleted(&rim));
    let built = BlendRequest::new()
        .edge(
            rim.clone(),
            BlendSection::RoundDistances {
                face: face.clone(),
                on_face: 1.0,
                on_other: 2.0,
                profile: RoundProfile::Elliptical,
            },
        )
        .build(&mut model, &drum, T)
        .unwrap();
    valid(&model, &built.shape);
    assert!(built.history.is_deleted(&rim));
    let built = BlendRequest::new()
        .edge(
            rim.clone(),
            BlendSection::RoundDistances {
                face,
                on_face: 1.0,
                on_other: 2.0,
                profile: RoundProfile::Elliptical,
            },
        )
        .chamfer_corner(ogeom_fillet::ChamferCorner::Point)
        .build(&mut model, &drum, T)
        .unwrap();
    valid(&model, &built.shape);
    assert!(built.history.is_deleted(&rim));
    let away = ogeom_algo::make_box(&mut model, at(3.0, -10.0, -1.0), (10.0, 20.0, 12.0), T)
        .unwrap()
        .shape;
    let flat = ogeom_bool::cut(&mut model, &drum, &away, T).unwrap().shape;
    let chain = [
        edge_near(&model, &flat, [3.0, 4.0, 5.0]),
        edge_near(&model, &flat, [-5.0, 0.0, 10.0]),
    ];
    let built = BlendRequest::new()
        .chain(
            chain.iter().cloned(),
            BlendSection::RoundLaw(hump().clone()),
        )
        .build(&mut model, &flat, T)
        .unwrap();
    valid(&model, &built.shape);
    assert!(chain.iter().all(|edge| built.history.is_deleted(edge)));
    let why = ogeom_fillet::BlendRequest::new()
        .round([], 1.0)
        .build(&mut model, &block, T)
        .unwrap_err()
        .to_string();
    assert!(why.contains("a chain of no edges rounds nothing"), "{why}");
}

/// A boss stood on a plate meets it along a circle the boolean splits in
/// arcs. A linear law over one arc rounds that arc and runs on round the
/// rest of the junction, a concave crease, so the round adds more than the
/// constant round of the law's least radius over the arc and less than
/// its largest's.
#[test]
fn a_linear_law_rounds_one_arc_of_a_boss_s_junction() {
    let mut model = Model::new();
    let plate = ogeom_algo::make_box(&mut model, at(0.0, 0.0, 0.0), (6.0, 6.0, 1.0), T)
        .unwrap()
        .shape;
    let boss = ogeom_algo::make_cylinder(&mut model, at(3.0, 3.0, 0.5), 1.0, 2.5, T)
        .unwrap()
        .shape;
    let joined = ogeom_bool::fuse(&mut model, &plate, &boss, T)
        .unwrap()
        .shape;
    let arcs: Vec<Shape> = explore_unique(&model, &joined, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            let (c, (lo, hi)) = ogeom_algo::placed_edge_curve(&model, e, T)
                .unwrap()
                .unwrap();
            [lo, 0.5 * (lo + hi), hi].iter().all(|&t| {
                let p = c.point_at(t, T).unwrap();
                (p.z - 1.0).abs() < 1e-9 && ((p.x - 3.0).hypot(p.y - 3.0) - 1.0).abs() < 1e-9
            })
        })
        .collect();
    assert!(arcs.len() >= 2, "the junction is {} arcs", arcs.len());
    let seat = arcs[0].clone();
    let law = RadiusLaw::Linear {
        start: 0.2,
        end: 0.4,
    };
    let rounded = BlendRequest::new()
        .chain([seat.clone()], BlendSection::RoundLaw(law))
        .build(&mut model, &joined, T)
        .unwrap();
    valid(&model, &rounded.shape);
    assert!(rounded.history.is_deleted(&seat));
    let base = volume(&model, &joined, 1e-3);
    let added = volume(&model, &rounded.shape, 1e-3) - base;
    let mut constant = |r: f64| {
        let s = BlendRequest::new()
            .round([seat.clone()], r)
            .build(&mut model, &joined, T)
            .unwrap()
            .shape;
        volume(&model, &s, 1e-3) - base
    };
    let (least, most) = (constant(0.2), constant(0.4));
    assert!(least < added && added < most, "{least} < {added} < {most}");
}
