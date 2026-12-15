//! A concave round whose ball rests on the far edge of the narrow face
//! beside it, meeting a convex round of the request at a vertex, is refused
//! by name: the fill is tangent to the wide face, so the convex edge runs on
//! into the arc where the fill meets the side face, and the corner the two
//! need is the convex round carried round the fill's end, which is not built.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_core::Tolerances;
use ogeom_fillet::BlendRequest;
use ogeom_geom::Curve3d as _;
use ogeom_math::{Direction, Frame, Point, Vector};
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// The seam's radius, the narrow face's width up its slope, and its lean
/// back from upright.
const R: f64 = 0.6;
const WIDE: f64 = 0.25;
const LEAN: f64 = core::f64::consts::FRAC_PI_6;

const REFUSAL: &str = "meets a convex round of the request at a vertex, a corner of both \
                       kinds past a narrow face not built";

/// The edge of `s` from `a` to `b`, either way round.
fn edge_between(m: &Model, s: &Shape, a: Point, b: Point) -> Shape {
    explore_unique(m, s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .find(|e| {
            let Some((c, (lo, hi))) = ogeom_algo::placed_edge_curve(m, e, T).unwrap() else {
                return false;
            };
            let (p, q) = (c.point_at(lo, T).unwrap(), c.point_at(hi, T).unwrap());
            (p.distance(a) < 1e-7 && q.distance(b) < 1e-7)
                || (p.distance(b) < 1e-7 && q.distance(a) < 1e-7)
        })
        .expect("the edge")
}

fn block(m: &mut Model, at: Point, z: Vector, x: Vector, size: (f64, f64, f64)) -> Shape {
    let frame = Frame::new(
        at,
        Direction::new(z, T).unwrap(),
        Direction::new(x, T).unwrap(),
        T,
    )
    .unwrap();
    ogeom_algo::make_box(m, frame, size, T).unwrap().shape
}

/// A block 10 by 10 by 2 whose top `F1` is crossed along y = 5 by a slab
/// leaning back `LEAN` from upright, standing out of it `WIDE` up its
/// front face before its top edge, which runs level, parallel to `F1`.
/// The slab overhangs both of the block's sides x = 0 and x = 10, so the
/// seam runs the block's width and ends at x = 10 in a vertex where the
/// block's top edge on that side, convex, meets it.
fn leaning_slab(m: &mut Model) -> Shape {
    let a = block(
        m,
        Point::ORIGIN,
        Vector::new(0.0, 0.0, 1.0),
        Vector::new(1.0, 0.0, 0.0),
        (10.0, 10.0, 2.0),
    );
    let up = Vector::new(0.0, LEAN.sin(), LEAN.cos());
    let below = 1.5;
    let at = Point::new(-1.0, 5.0, 2.0) - up * below;
    let b = block(
        m,
        at,
        up,
        Vector::new(1.0, 0.0, 0.0),
        (12.0, 3.0, below + WIDE),
    );
    ogeom_bool::fuse(m, &a, &b, T).unwrap().shape
}

/// The block's seam with the slab and its convex top edge at x = 10.
fn seam_and_convex(m: &Model, solid: &Shape) -> (Shape, Shape) {
    let seam = edge_between(
        m,
        solid,
        Point::new(0.0, 5.0, 2.0),
        Point::new(10.0, 5.0, 2.0),
    );
    let convex = edge_between(
        m,
        solid,
        Point::new(10.0, 0.0, 2.0),
        Point::new(10.0, 5.0, 2.0),
    );
    (seam, convex)
}

/// The seam's ball touches `F1` and rests on the narrow face's level far
/// edge, a round the seam alone gets. Asked with the block's convex top
/// edge at x = 10, which ends at the seam's end, the request is refused by
/// name, at one radius and at a radius for each edge.
#[test]
fn a_rolled_round_meeting_a_convex_round_is_refused_by_name() {
    let mut m = Model::new();
    let solid = leaning_slab(&mut m);
    let (seam, convex) = seam_and_convex(&m, &solid);

    let mut alone = m.clone();
    let built = BlendRequest::new()
        .round([seam.clone()], R)
        .build(&mut alone, &solid, T)
        .unwrap();
    assert!(
        ogeom_algo::check(&alone, &built.shape, T)
            .unwrap()
            .is_valid()
    );

    for (convex_radius, path) in [(R, "one radius"), (0.5, "a radius each")] {
        let refused = BlendRequest::new()
            .round([seam.clone()], R)
            .round([convex.clone()], convex_radius)
            .build(&mut m.clone(), &solid, T)
            .map(|_| ())
            .expect_err(path)
            .to_string();
        assert!(refused.contains(REFUSAL), "{path}: {refused}");
    }
}
