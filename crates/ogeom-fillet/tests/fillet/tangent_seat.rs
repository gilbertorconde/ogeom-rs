//! A rolling ball resting on an edge that passes on tangent into the next:
//! a plate's straight edge running into the half-disc that ends it.
//!
//! A pin of radius 0.6 stands on the plate, its foot rounded at 1.4, close
//! enough to the plate's edge that the ball leaves the plate's top and rests
//! on the edge, across the joint where the line meets its arc. There the
//! seat's offset passes from a cylinder onto a torus tangent to it, and the
//! ball's centre turns its curvature at once.
//!
//! Every ball is known in closed form: its centre stands 2 from the pin's
//! axis (its radius plus the ball's), and `sqrt(1.4^2 - h^2)` over the
//! plate, `h` its horizontal distance from the plate's top (zero over the
//! top itself, where the ball rests on the face). The round is right where
//! each such ball stands exactly its radius from the rounded solid.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    reason = "test constructions"
)]

use ogeom_core::Tolerances;
use ogeom_math::{Direction, Frame, Point};
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

const BALL: f64 = 1.4;

/// The plate's top: a rectangle for `x <= 0`, between `y = d - 2 rc` and
/// `y = d`, ended at `x = 0` by the half-disc of radius `rc`.
struct Plate {
    d: f64,
    rc: f64,
}

impl Plate {
    /// The horizontal distance from `(x, y)` to the plate's top.
    fn off_top(&self, x: f64, y: f64) -> f64 {
        let (low, high) = (self.d - 2.0 * self.rc, self.d);
        let dx = x.max(-10.0 - x).max(0.0);
        let dy = (y - high).max(low - y).max(0.0);
        let disc = (x.hypot(y - (self.d - self.rc)) - self.rc).max(0.0);
        dx.hypot(dy).min(disc)
    }
}

/// The pin at `(x, 0)` on the plate, and the foot's edges.
fn pin_by_a_tangent_joint(model: &mut Model, plate: &Plate, x: f64) -> (Shape, Vec<Shape>) {
    let at = |x: f64, y: f64, z: f64| {
        Frame::new(Point::new(x, y, z), Direction::Z, Direction::X, T).unwrap()
    };
    let (d, rc) = (plate.d, plate.rc);
    let block = ogeom_algo::make_box(
        model,
        at(-10.0, d - 2.0 * rc, -2.0),
        (10.0, 2.0 * rc, 2.0),
        T,
    )
    .unwrap()
    .shape;
    let end = ogeom_algo::make_cylinder(model, at(0.0, d - rc, -2.0), rc, 2.0, T)
        .unwrap()
        .shape;
    let top = ogeom_bool::fuse(model, &block, &end, T).unwrap().shape;
    let pin = ogeom_algo::make_cylinder(model, at(x, 0.0, 0.0), 0.6, 5.0, T)
        .unwrap()
        .shape;
    let solid = ogeom_bool::fuse(model, &top, &pin, T).unwrap().shape;
    let foot = explore_unique(model, &solid, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            ogeom_algo::edge_vertices(model, e)
                .unwrap()
                .is_some_and(|(a, b)| {
                    [a, b].iter().all(|v| {
                        let p = model.node(v).unwrap().data().as_vertex().unwrap().point;
                        // The foot circle's vertices: on the plate's top
                        // exactly, and on the pin's radius to the fit of the
                        // fuse's section. The plate's own vertices stand far
                        // off that circle.
                        p.z.abs() < 1e-9 && ((p.x - x).hypot(p.y) - 0.6).abs() < 1e-6
                    })
                })
        })
        .collect();
    (solid, foot)
}

/// Two pins whose balls rest on the plate's edge across the joint of its
/// line and its arc, by a half-disc of radius 2 and one of radius 4: the
/// round is built, valid, and holds every ball to its radius.
#[test]
fn a_ball_resting_across_a_line_into_its_tangent_arc_holds_its_balls() {
    for (plate, x) in [
        (Plate { d: 1.3, rc: 2.0 }, -1.0),
        (Plate { d: 1.3, rc: 4.0 }, -1.5),
    ] {
        let mut model = Model::new();
        let (solid, foot) = pin_by_a_tangent_joint(&mut model, &plate, x);
        let rounded = ogeom_fillet::BlendRequest::new()
            .round(foot.iter().cloned(), BALL)
            .build(&mut model, &solid, T)
            .unwrap();
        let check = ogeom_algo::check(&model, &rounded.shape, T).unwrap();
        assert!(check.is_valid(), "rc {}: {:?}", plate.rc, check.problems);
        let boundary = ogeom_algo::PointDistance::of(&model, &rounded.shape, T).unwrap();
        let mut on_the_edge = 0;
        for k in 0..240 {
            let turn = std::f64::consts::TAU * f64::from(k) / 240.0;
            let (cx, cy) = (x + 2.0 * turn.cos(), 2.0 * turn.sin());
            let h = plate.off_top(cx, cy);
            assert!(h < BALL, "every ball reaches the plate");
            if h > 0.0 {
                on_the_edge += 1;
            }
            let centre = Point::new(cx, cy, (BALL * BALL - h * h).sqrt());
            let (gap, _) = boundary.nearest(&model, centre, T).unwrap();
            // The round is a fit: the rounds this engine builds on a pin
            // beside a straight edge stand 1.4e-6 off their balls, and a
            // spline smooth across the joint stands 1e-5 off them.
            assert!(
                (gap - BALL).abs() <= 4e-6,
                "rc {}: the ball at {centre:?} stands {gap} from the round",
                plate.rc
            );
        }
        // About 70 of the 240 balls rest on the edge, across the joint.
        assert!(on_the_edge > 40, "rc {}: {on_the_edge}", plate.rc);
    }
}
