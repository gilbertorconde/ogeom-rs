//! A round the blend engine refuses by name after more than one route has
//! tried it: each tool boolean the request saw refused is not asked again
//! on the same operands.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_algo::{PointDistance, make_cylinder};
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
                .nearest(at, T)
                .unwrap()
                .0;
            (d, f)
        })
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap()
        .1
}

/// A tee as the stress sweep builds one: a pipe of radius `r1` along the
/// frame's x axis, `2 reach` long and centred on its origin, fused with a
/// branch of radius `r2` standing from the frame's origin moved `off` along
/// its y axis, its axis leaning `slant` radians from the frame's z axis
/// towards its x axis, `tall` long.
pub(crate) struct Tee {
    pub(crate) origin: [f64; 3],
    pub(crate) z: [f64; 3],
    pub(crate) x: [f64; 3],
    pub(crate) r1: f64,
    pub(crate) r2: f64,
    pub(crate) slant: f64,
    pub(crate) off: f64,
    pub(crate) reach: f64,
    pub(crate) tall: f64,
}

/// What [`Tee::built`] makes: the fused tee, the edges of its closed
/// crease, and the two walls' axes as a point and a unit direction each.
pub(crate) struct BuiltTee {
    pub(crate) model: Model,
    pub(crate) sharp: Shape,
    pub(crate) crease: Vec<Shape>,
    pub(crate) pipe: (Point, Vector),
    pub(crate) branch: (Point, Vector),
}

impl Tee {
    pub(crate) fn built(&self) -> BuiltTee {
        let mut model = Model::new();
        let v = |c: [f64; 3]| Vector::new(c[0], c[1], c[2]);
        let g = Frame::new(
            Point::new(self.origin[0], self.origin[1], self.origin[2]),
            Direction::new(v(self.z), T).unwrap(),
            Direction::new(v(self.x), T).unwrap(),
            T,
        )
        .unwrap();
        let (gx, gy, gz) = (g.x().vector(), g.y().vector(), g.z().vector());
        let pipe_frame = Frame::new(
            g.origin() - gx * self.reach,
            Direction::new(gx, T).unwrap(),
            Direction::new(-gz, T).unwrap(),
            T,
        )
        .unwrap();
        let pipe = make_cylinder(&mut model, pipe_frame, self.r1, 2.0 * self.reach, T)
            .unwrap()
            .shape;
        let (s, c) = self.slant.sin_cos();
        let axis = gx * s + gz * c;
        let across = gx * c - gz * s;
        let start = g.origin() + gy * self.off;
        let branch_frame = Frame::new(
            start,
            Direction::new(axis, T).unwrap(),
            Direction::new(-across, T).unwrap(),
            T,
        )
        .unwrap();
        let branch = make_cylinder(&mut model, branch_frame, self.r2, self.tall, T)
            .unwrap()
            .shape;
        let sharp = ogeom_bool::fuse(&mut model, &pipe, &branch, T)
            .unwrap()
            .shape;
        let pipe_wall = face_at(
            &model,
            &sharp,
            g.origin() + gx * (self.reach * 0.8) + gy * self.r1,
        );
        let branch_wall = face_at(
            &model,
            &sharp,
            start + axis * (self.tall * 0.85) + gy * self.r2,
        );
        let theirs = explore_unique(&model, &branch_wall, ShapeType::Edge).unwrap();
        let crease: Vec<Shape> = explore_unique(&model, &pipe_wall, ShapeType::Edge)
            .unwrap()
            .into_iter()
            .filter(|e| theirs.iter().any(|t| t.node() == e.node()))
            .collect();
        assert!(!crease.is_empty());
        BuiltTee {
            model,
            sharp,
            crease,
            pipe: (g.origin(), gx),
            branch: (start, axis),
        }
    }
}

/// A tee: a pipe of radius 2.727 with a branch of radius 1.096 fused into
/// it, the branch's axis slanted 20.2 degrees and off the pipe's by 0.620,
/// their closed concave crease rounded at 0.0532: a round two routes try
/// over the same bands, whose two tool booleans against the tee both
/// refuse. The request is refused by name, and the boolean reaches its last
/// retry once for each of the two, not once per route as well.
#[test]
#[ignore = "heavy"]
fn a_tee_crease_round_tried_by_two_routes_asks_its_refused_boolean_once() {
    let BuiltTee {
        mut model,
        sharp,
        crease,
        ..
    } = Tee {
        origin: [2.5914708784962857, -2.200762690028047, 2.873839924694173],
        z: [0.4704997309185812, 0.6966187754504207, 0.5416200558468076],
        x: [
            -2.879936767247759e-17,
            0.6138032312546787,
            -0.7894590510604813,
        ],
        r1: 2.726661323681121,
        r2: 1.0964642494975803,
        slant: 0.3530991379310561,
        off: -0.619847906123462,
        reach: 7.823125573178701,
        tall: 7.090386519262651,
    }
    .built();
    assert_eq!(crease.len(), 2);
    let (refused, work) = ogeom_bool::work::counted(|| {
        ogeom_fillet::BlendRequest::new()
            .round(crease, 0.053160476314268304)
            .build(&mut model, &sharp, T)
    });
    let refusal = refused
        .expect_err("the engine builds no round here")
        .to_string();
    assert!(
        refusal.contains("builds no round of this kind"),
        "{refusal}"
    );
    assert_eq!(work.stated_retries, 2, "{work:?}");
}
