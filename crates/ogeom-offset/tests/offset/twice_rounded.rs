//! A box rounded in two requests, its upright edges at `R` and then its
//! bottom loop at `r`, shelled and offset. Where the bottom band meets the
//! earlier band's torus at a corner the two meet tangentially along a
//! circle, and their moved supports still touch along a circle there.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use core::f64::consts::{FRAC_PI_4, PI};
use ogeom_core::Tolerances;
use ogeom_fillet::BlendRequest;
use ogeom_geom::Curve3d as _;
use ogeom_math::{Frame, Point};
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();
const BIG: f64 = 4.0;
const SMALL: f64 = 2.0;

/// The edges of `s` whose start, middle and end points all satisfy `keep`.
fn edges_where(m: &Model, s: &Shape, keep: impl Fn(&[Point; 3]) -> bool) -> Vec<Shape> {
    explore_unique(m, s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            let (c, (a, b)) = ogeom_algo::placed_edge_curve(m, e, T).unwrap().unwrap();
            let at = |t: f64| c.point_at(t, T).unwrap();
            keep(&[at(a), at(0.5 * (a + b)), at(b)])
        })
        .collect()
}

fn volume(m: &Model, s: &Shape) -> f64 {
    ogeom_algo::volume_properties(m, s, ogeom_mesh::Deflection::default(), T)
        .unwrap()
        .mass
}

/// The 40 x 30 x 20 box, upright edges at `BIG`, then its bottom loop at
/// `SMALL` in a second request.
fn rounded_twice(m: &mut Model) -> Shape {
    let b = ogeom_algo::make_box(m, Frame::WORLD, (40.0, 30.0, 20.0), T)
        .unwrap()
        .shape;
    let upright = edges_where(m, &b, |q| (q[0].z - q[2].z).abs() > 1.0);
    let f = BlendRequest::new()
        .round(upright, BIG)
        .build(m, &b, T)
        .unwrap()
        .shape;
    let bottom = edges_where(m, &f, |q| q.iter().all(|p| p.z.abs() < 1e-9));
    BlendRequest::new()
        .round(bottom, SMALL)
        .build(m, &f, T)
        .unwrap()
        .shape
}

/// A `w x d x h` block with its upright edges rounded at `big` and its
/// bottom loop at `small < big`, by hand. Each upright round takes
/// `big^2 (1 - pi/4)` per unit of height. The bottom round takes the
/// corner region of a square of side `small` less its quarter disc, area
/// `A`, centroid `x` in from the walls: swept along the straight edges and
/// turned once about the upright axes at radius `big - x` (Pappus).
fn block(w: f64, d: f64, h: f64, big: f64, small: f64) -> f64 {
    let upright = 4.0 * big * big * (1.0 - FRAC_PI_4) * h;
    let a = small * small * (1.0 - FRAC_PI_4);
    let x = small * (5.0 / 6.0 - FRAC_PI_4) / (1.0 - FRAC_PI_4);
    let straight = 2.0 * (w - 2.0 * big) + 2.0 * (d - 2.0 * big);
    w * d * h - upright - a * straight - 2.0 * PI * (big - x) * a
}

/// Shelled open at the top by `t`: the cavity is the part's inward parallel
/// at `t` (Steiner: the same block `2t` narrower, its radii `t` smaller)
/// run up through the open top, `t` lower overall.
#[test]
fn a_box_rounded_in_two_requests_shells_open_at_the_top() {
    for t in [0.5, 1.0, 1.5] {
        let mut m = Model::new();
        let s = rounded_twice(&mut m);
        let top = explore_unique(&m, &s, ShapeType::Face)
            .unwrap()
            .into_iter()
            .find(|f| {
                ogeom_algo::classify_on_face(
                    &m,
                    f,
                    Point::new(20.0, 15.0, 20.0),
                    ogeom_mesh::Deflection::default(),
                    T,
                )
                .is_ok_and(|c| c == ogeom_algo::Containment::In)
            })
            .unwrap();
        let shell = ogeom_offset::make_thick_solid(&mut m, &s, &[top], t, T)
            .unwrap_or_else(|e| panic!("shell at {t}: {e}"))
            .shape;
        let diagnosis = ogeom_algo::check(&m, &shell, T).unwrap();
        assert!(
            diagnosis.is_valid(),
            "shell at {t}: {:?}",
            diagnosis.problems
        );
        let want = block(40.0, 30.0, 20.0, BIG, SMALL)
            - block(40.0 - 2.0 * t, 30.0 - 2.0 * t, 20.0 - t, BIG - t, SMALL - t);
        let got = volume(&m, &shell);
        assert!(
            (got - want).abs() < 1e-4 * want,
            "shell at {t}: volume {got}, by hand {want}"
        );
    }
}

/// Offset either way by `d`: the block `2d` larger each way, its radii
/// `d` larger.
#[test]
fn a_box_rounded_in_two_requests_offsets_both_ways() {
    for d in [1.0, -0.5] {
        let mut m = Model::new();
        let s = rounded_twice(&mut m);
        let moved = ogeom_offset::offset_shape(&mut m, &s, d, T)
            .unwrap_or_else(|e| panic!("offset {d}: {e}"))
            .shape;
        let diagnosis = ogeom_algo::check(&m, &moved, T).unwrap();
        assert!(diagnosis.is_valid(), "offset {d}: {:?}", diagnosis.problems);
        let want = block(
            40.0 + 2.0 * d,
            30.0 + 2.0 * d,
            20.0 + 2.0 * d,
            BIG + d,
            SMALL + d,
        );
        let got = volume(&m, &moved);
        assert!(
            (got - want).abs() < 1e-4 * want,
            "offset {d}: volume {got}, by hand {want}"
        );
    }
}
