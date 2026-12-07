//! A rolling ball whose centre turns tighter than its radius where it
//! comes to rest on an edge: the envelope of its balls turns back on itself
//! (a swallowtail), and the round is refused by name until it is cut.
//!
//! A pin of radius `R` on a plate whose straight edge passes `d` from the
//! pin's axis, its foot rounded at `r`: the contact on the plate (a circle
//! of radius `rho = R + r`) leaves over the edge and the ball rests on it.
//! Just past the crossing the centre runs where the pin's offset (a
//! cylinder of radius `rho`) meets the pipe of radius `r` about the edge,
//! their normals square there, so its curvature is
//! `k^2 = (1 / rho)^2 + (sin^2 t / r)^2`, `cos t = d / rho`, pointing
//! between the two contacts: the sweep folds where
//! `(r / rho)^2 + (1 - d^2 / rho^2)^2 >= 1`.
//! With `R = 0.6`, `r = 1.4`: folds for `d < 1.0693` (`r k` = 1.0259 at
//! `d = 1`, 1.1225 at `d = 0.7`), regular beyond (0.9485 at `d = 1.2`).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    reason = "test constructions"
)]

use ogeom_core::Tolerances;
use ogeom_math::{Direction, Frame, Point};
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// The pin on its plate, the plate's edge `d` from the axis, and the foot's
/// edges.
fn pin_near_an_edge(model: &mut Model, d: f64) -> (Shape, Vec<Shape>) {
    let at = |x: f64, y: f64, z: f64| {
        Frame::new(Point::new(x, y, z), Direction::Z, Direction::X, T).unwrap()
    };
    let plate = ogeom_algo::make_box(model, at(-10.0, -8.0, -2.0), (20.0, 8.0 + d, 2.0), T)
        .unwrap()
        .shape;
    let pin = ogeom_algo::make_cylinder(model, at(0.0, 0.0, 0.0), 0.6, 5.0, T)
        .unwrap()
        .shape;
    let solid = ogeom_bool::fuse(model, &plate, &pin, T).unwrap().shape;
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
                        // fuse's section. The plate's own corners stand far
                        // off that circle.
                        p.z.abs() < 1e-9 && (p.x.hypot(p.y) - 0.6).abs() < 1e-6
                    })
                })
        })
        .collect();
    (solid, foot)
}

/// Folded, mildly (`r k` = 1.026 at `d = 1`), plainly, and just inside the
/// fold (`r k` = 1.0005 at `d = 1.068`): refused by name.
#[test]
fn a_rolling_ball_whose_sweep_folds_is_refused_by_name() {
    for d in [0.7, 0.9, 0.95, 1.0, 1.05, 1.068] {
        let mut model = Model::new();
        let (solid, foot) = pin_near_an_edge(&mut model, d);
        let refused = ogeom_fillet::BlendRequest::new()
            .round(foot.iter().cloned(), 1.4)
            .build(&mut model, &solid, T)
            .expect_err("a folded sweep is not built");
        assert!(
            refused.to_string().contains("folds over itself"),
            "d {d}: {refused}"
        );
    }
}

/// The same pin a little farther from the edge: the centre turns no
/// tighter than the radius, and the round is built.
#[test]
fn a_rolling_ball_turning_no_tighter_than_its_radius_is_built() {
    for d in [1.1, 1.2] {
        let mut model = Model::new();
        let (solid, foot) = pin_near_an_edge(&mut model, d);
        let built = ogeom_fillet::BlendRequest::new()
            .round(foot.iter().cloned(), 1.4)
            .build(&mut model, &solid, T)
            .unwrap();
        let check = ogeom_algo::check(&model, &built.shape, T).unwrap();
        assert!(check.is_valid(), "d {d}: {:?}", check.problems);
    }
}
