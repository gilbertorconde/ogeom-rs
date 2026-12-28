//! A pocket whose upright corners are rounded at 2, written to STEP and
//! read back, its floor loop then rounded at 4: the ball stops against both
//! walls at each corner as on the pocket never written, and the fill is the
//! closed form, `r^2 (1 - pi / 4)` per unit of each band between the
//! stopped balls' planes and, per corner, `r^3 - pi r^3 / 6 - (1 - pi / 4)
//! R^2 r` (the `r` by `r` kite less the corner's material, `r` tall, less
//! the quarter of the ball's lower half).
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use core::f64::consts::{FRAC_PI_4, PI};

use ogeom::core::Tolerances;
use ogeom::fillet::BlendRequest;
use ogeom::geom::Curve3d as _;
use ogeom::math::{Direction, Frame, Point};
use ogeom::topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

fn volume(m: &Model, s: &Shape) -> f64 {
    ogeom::algo::volume_properties(m, s, ogeom::mesh::Deflection::default(), T)
        .unwrap()
        .mass
}

/// The edges of `s` whose start, middle and end satisfy `keep`.
fn edges_where(m: &Model, s: &Shape, keep: impl Fn(&[Point; 3]) -> bool) -> Vec<Shape> {
    explore_unique(m, s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            let (c, (a, b)) = ogeom::algo::placed_edge_curve(m, e, T).unwrap().unwrap();
            let at = |t: f64| c.point_at(t, T).unwrap();
            keep(&[at(a), at(0.5 * (a + b)), at(b)])
        })
        .collect()
}

fn in_pocket(p: Point) -> bool {
    p.x > 9.9 && p.x < 30.1 && p.y > 9.9 && p.y < 24.1 && p.z > 11.9
}

#[test]
fn a_pocket_through_step_stops_the_ball_at_its_corners() {
    let (rc, r) = (2.0_f64, 4.0_f64);
    let mut m = Model::new();
    let block = ogeom::algo::make_box(&mut m, Frame::WORLD, (40.0, 34.0, 20.0), T)
        .unwrap()
        .shape;
    let at = Frame::new(Point::new(10.0, 10.0, 12.0), Direction::Z, Direction::X, T).unwrap();
    let cavity = ogeom::algo::make_box(&mut m, at, (20.0, 14.0, 10.0), T)
        .unwrap()
        .shape;
    let pocket = ogeom::boolean::cut(&mut m, &block, &cavity, T)
        .unwrap()
        .shape;
    let uprights = edges_where(&m, &pocket, |q| {
        q.iter().all(|p| in_pocket(*p)) && (q[0].z - q[2].z).abs() > 1.0
    });
    assert_eq!(uprights.len(), 4);
    let rounded = BlendRequest::new()
        .round(uprights, rc)
        .build(&mut m, &pocket, T)
        .unwrap()
        .shape;

    let mut document = ogeom::doc::Document::over(m.clone());
    document.add_part("pocket", rounded);
    let text = ogeom::io::write_step(&document, T).unwrap();
    let import = ogeom::io::read_step(&text, T).unwrap();
    assert_eq!(import.solids.len(), 1);
    let mut back = import.document.model().clone();
    let solid = import.solids[0].clone();
    let base = volume(&back, &solid);
    let floor = edges_where(&back, &solid, |q| {
        q.iter().all(|p| in_pocket(*p) && (p.z - 12.0).abs() < 1e-9)
    });
    assert_eq!(floor.len(), 8);
    let s = BlendRequest::new()
        .round(floor, r)
        .build(&mut back, &solid, T)
        .unwrap()
        .shape;
    let found = ogeom::algo::check(&back, &s, T).unwrap();
    assert!(found.is_valid(), "{found}");
    let section = r * r * (1.0 - FRAC_PI_4);
    let bands = section * 2.0f64.mul_add(14.0 - 2.0 * r, 2.0 * (20.0 - 2.0 * r));
    let corner = r.powi(3) - PI * r.powi(3) / 6.0 - (1.0 - FRAC_PI_4) * rc * rc * r;
    let fill = volume(&back, &s) - base;
    let want = 4.0f64.mul_add(corner, bands);
    assert!(
        (fill - want).abs() < 1e-6 * base,
        "fill {fill}, by hand {want}"
    );
}
