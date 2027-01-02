//! Rounds asked on several arcs of one closed crease: the march of any arc
//! runs the whole loop, so the arcs are one band, marched once.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_algo::{PointDistance, make_box, make_cylinder};
use ogeom_core::Tolerances;
use ogeom_math::{Direction, Frame, Point, Vector};
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// The face of `solid` nearest `at`.
fn face_at(model: &Model, solid: &Shape, at: Point) -> Shape {
    explore_unique(model, solid, ShapeType::Face)
        .unwrap()
        .into_iter()
        .map(|f| {
            let d = PointDistance::of(model, &f, T)
                .unwrap()
                .nearest(model, at, T)
                .unwrap()
                .0;
            (d, f)
        })
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap()
        .1
}

/// The edges `a` and `b` share.
fn shared(model: &Model, a: &Shape, b: &Shape) -> Vec<Shape> {
    let theirs = explore_unique(model, b, ShapeType::Edge).unwrap();
    explore_unique(model, a, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| theirs.iter().any(|t| t.node() == e.node()))
        .collect()
}

fn frame(origin: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    let v = |c: [f64; 3]| Vector::new(c[0], c[1], c[2]);
    Frame::new(
        Point::new(origin[0], origin[1], origin[2]),
        Direction::new(v(z), T).unwrap(),
        Direction::new(v(x), T).unwrap(),
        T,
    )
    .unwrap()
}

/// A drum of radius 3.19 cut off by a plane tilted 15.1 degrees off its
/// axis, its rim (an ellipse its wall's seam splits into two arcs) rounded
/// at 0.19. Each arc's march runs the whole rim, so the two arcs are one
/// band: the round builds without a boolean refused on the way, where one
/// band per arc cut the second into the first and every attempt left a
/// sliver with nothing inside it.
#[test]
fn a_tilted_drum_rim_of_two_arcs_is_one_band() {
    let mut model = Model::new();
    let g = frame(
        [2.1208386600342592, -0.4936798675979768, 2.829257391876247],
        [
            0.20421415719351194,
            -0.5957383565315336,
            -0.7767833601196997,
        ],
        [
            -0.9789262372629226,
            -0.12427719449740296,
            -0.16204505832055194,
        ],
    );
    let radius = 3.1861861174441932;
    let n = Vector::new(
        -0.04257693157090803,
        -0.5359482731350823,
        -0.8431765256584944,
    );
    let ux = Vector::new(
        -0.9990931912979921,
        0.022839744229637787,
        0.03593245309630991,
    );
    let p = Point::new(3.1967824496947346, -3.6324484710168496, -1.2633836067613382);
    let height = 8.127312671996126;
    let drum = make_cylinder(&mut model, g, radius, height, T)
        .unwrap()
        .shape;
    let size = 4.0 * radius + height + 4.0;
    let uy = n.cross(ux);
    let lid = Frame::new(
        p - ux * (size / 2.0) - uy * (size / 2.0),
        Direction::new(n, T).unwrap(),
        Direction::new(ux, T).unwrap(),
        T,
    )
    .unwrap();
    let lid = make_box(&mut model, lid, (size, size, size), T)
        .unwrap()
        .shape;
    let sharp = ogeom_bool::cut(&mut model, &drum, &lid, T).unwrap().shape;
    let (gx, gy, gz) = (g.x().vector(), g.y().vector(), g.z().vector());
    let wall = face_at(
        &model,
        &sharp,
        g.origin() + gx * (radius * 2.0_f64.cos()) + gy * (radius * 2.0_f64.sin()) + gz * 0.5,
    );
    let cap = face_at(&model, &sharp, p);
    let rim = shared(&model, &wall, &cap);
    assert_eq!(rim.len(), 2, "the wall's seam splits the rim in two");
    let (built, work) = ogeom_bool::work::counted(|| {
        ogeom_fillet::BlendRequest::new()
            .round(rim.iter().cloned(), 0.1900289364969302)
            .build(&mut model, &sharp, T)
    });
    let built = built.expect("the rim rounds");
    assert!(
        ogeom_algo::check(&model, &built.shape, T)
            .unwrap()
            .is_valid()
    );
    let left = explore_unique(&model, &built.shape, ShapeType::Edge).unwrap();
    for arc in &rim {
        assert!(!left.iter().any(|e| e.node() == arc.node()));
    }
    assert_eq!(work.stated_retries, 0, "{work:?}");
}

/// The edge of `solid` whose ends stand at `a` and `b`.
fn edge_between(model: &Model, solid: &Shape, a: Point, b: Point) -> Shape {
    explore_unique(model, solid, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .find(|e| {
            let Some((v, w)) = ogeom_algo::edge_vertices(model, e).unwrap() else {
                return false;
            };
            let at = |v: &Shape| {
                model
                    .node(v)
                    .and_then(|n| n.data().as_vertex().map(|v| v.point))
                    .unwrap()
            };
            let (p, q) = (at(&v), at(&w));
            (p.distance(a) < 1e-6 && q.distance(b) < 1e-6)
                || (p.distance(b) < 1e-6 && q.distance(a) < 1e-6)
        })
        .expect("an edge between the two points")
}

/// A block bored through along x (radius 4) and along y (radius 3, 2 above
/// the first's axis), the smaller bore crossing the larger right through:
/// two closed creases, each split into arcs. Two arcs running on from one
/// another along one of them, rounded at 0.314, round that whole crease as
/// one band, as one of its arcs asked alone does, and neither crease nor
/// boolean is tried once per arc.
#[test]
fn two_arcs_of_a_bore_crossing_are_one_band() {
    let mut model = Model::new();
    let block = make_box(&mut model, Frame::WORLD, (20.0, 20.0, 20.0), T)
        .unwrap()
        .shape;
    let a = make_cylinder(
        &mut model,
        frame([-1.0, 10.0, 10.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        4.0,
        22.0,
        T,
    )
    .unwrap()
    .shape;
    let b = make_cylinder(
        &mut model,
        frame([10.0, -1.0, 12.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]),
        3.0,
        22.0,
        T,
    )
    .unwrap()
    .shape;
    let once = ogeom_bool::cut(&mut model, &block, &a, T).unwrap().shape;
    let bored = ogeom_bool::cut(&mut model, &once, &b, T).unwrap().shape;
    let joint = Point::new(12.236068517785602, 14.0, 10.0);
    let arcs = [
        edge_between(
            &model,
            &bored,
            Point::new(7.162783178773779, 13.866384467935266, 11.025217609148875),
            joint,
        ),
        edge_between(
            &model,
            &bored,
            joint,
            Point::new(7.763932498550638, 14.0, 10.0),
        ),
    ];
    let (built, work) = ogeom_bool::work::counted(|| {
        ogeom_fillet::BlendRequest::new()
            .round(arcs.iter().cloned(), 0.31388101199732205)
            .build(&mut model, &bored, T)
    });
    let built = built.expect("the crease rounds");
    assert!(
        ogeom_algo::check(&model, &built.shape, T)
            .unwrap()
            .is_valid()
    );
    let left = explore_unique(&model, &built.shape, ShapeType::Edge).unwrap();
    for arc in &arcs {
        assert!(!left.iter().any(|e| e.node() == arc.node()));
    }
    assert_eq!(work.stated_retries, 0, "{work:?}");
}
