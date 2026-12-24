//! A concave round between a pocket's floor and wall whose band covers a
//! hole in one of them: the band fills over the hole's mouth, and the hole
//! ends under it.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use core::f64::consts::{FRAC_PI_4, PI};
use ogeom_core::Tolerances;
use ogeom_fillet::BlendRequest;
use ogeom_geom::Curve3d as _;
use ogeom_math::{Direction, Frame, Point};
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// The 60 x 40 x 20 block less the 30 x 20 pocket 8 deep, its corner at
/// (15, 10) and its floor at height 12.
fn pocket(m: &mut Model) -> Shape {
    let block = ogeom_algo::make_box(m, Frame::WORLD, (60.0, 40.0, 20.0), T)
        .unwrap()
        .shape;
    let at = Frame::new(Point::new(15.0, 10.0, 12.0), Direction::Z, Direction::X, T).unwrap();
    let cavity = ogeom_algo::make_box(m, at, (30.0, 20.0, 10.0), T)
        .unwrap()
        .shape;
    ogeom_bool::cut(m, &block, &cavity, T).unwrap().shape
}

/// The edge between the pocket's floor and its wall at `x = 15`.
fn floor_edge(m: &Model, s: &Shape) -> Shape {
    let found: Vec<Shape> = explore_unique(m, s, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            let (c, (a, b)) = ogeom_algo::placed_edge_curve(m, e, T).unwrap().unwrap();
            [a, 0.5 * (a + b), b].iter().all(|t| {
                let p = c.point_at(*t, T).unwrap();
                (p.x - 15.0).abs() < 1e-9 && (p.z - 12.0).abs() < 1e-9
            })
        })
        .collect();
    assert_eq!(found.len(), 1);
    found[0].clone()
}

/// A hole of radius `r` cut from `s`: its axis through `at` along `along`,
/// `length` long.
fn hole(m: &mut Model, s: &Shape, at: Point, along: Direction, r: f64, length: f64) -> Shape {
    let x = if along == Direction::Z {
        Direction::X
    } else {
        Direction::Z
    };
    let frame = Frame::new(at, along, x, T).unwrap();
    let tool = ogeom_algo::make_cylinder(m, frame, r, length, T)
        .unwrap()
        .shape;
    ogeom_bool::cut(m, s, &tool, T).unwrap().shape
}

/// Every planar face's wires within the box of the one whose box is the
/// largest, its outer wire: a hole wire outside it bounds no hole.
fn holes_within_outer_wires(what: &str, m: &Model, s: &Shape) {
    for f in explore_unique(m, s, ShapeType::Face).unwrap() {
        let data = m.node(&f).unwrap().data().as_face().unwrap();
        if !matches!(
            m.geometry().surface(data.surface),
            Some(ogeom_geom::SurfaceGeometry::Plane(_))
        ) {
            continue;
        }
        let boxes: Vec<(Point, Point)> = m
            .children_of(&f)
            .unwrap()
            .iter()
            .map(|w| {
                let b = ogeom_algo::shape_bounds(m, w, T).unwrap();
                (b.low().unwrap(), b.high().unwrap())
            })
            .collect();
        let (lo, hi) = *boxes
            .iter()
            .max_by(|a, b| (a.1 - a.0).magnitude().total_cmp(&(b.1 - b.0).magnitude()))
            .unwrap();
        for (l, h) in &boxes {
            let within = [(l.x, lo.x), (l.y, lo.y), (l.z, lo.z)]
                .iter()
                .all(|(a, b)| *a >= b - 1e-6)
                && [(h.x, hi.x), (h.y, hi.y), (h.z, hi.z)]
                    .iter()
                    .all(|(a, b)| *a <= b + 1e-6);
            assert!(
                within,
                "{what}: a wire {l:?}..{h:?} outside its face's outer wire {lo:?}..{hi:?}"
            );
        }
    }
}

/// Each hole's mouth inside the band the round at radius 5 takes up on its
/// face (between the edge and the contact 5 out), or crossing the contact:
/// the result is valid, its mesh closed, every hole wire within its face's
/// outer wire, of the block less the pocket and the part of the hole left
/// under the band, plus the fill's prism, `R^2 (1 - pi/4)` over the edge's
/// length 20. Without a hole the same volume is built.
#[test]
fn a_concave_band_over_a_hole_in_its_floor_or_wall_fills_over_it() {
    let big = 5.0;
    let base = 60.0 * 40.0 * 20.0 - 30.0 * 20.0 * 8.0;
    let fill = big * big * (1.0 - FRAC_PI_4) * 20.0;
    // The hole's place, its direction, its length and the volume it leaves
    // under the band.
    let cases = [
        ("none", None, 0.0),
        (
            "floor through hole",
            Some((Point::new(17.0, 20.0, -1.0), Direction::Z, 13.5)),
            PI * 12.0,
        ),
        (
            "floor recess",
            Some((Point::new(17.0, 20.0, 9.0), Direction::Z, 3.5)),
            PI * 3.0,
        ),
        (
            "wall bore",
            Some((Point::new(-1.0, 20.0, 14.0), Direction::X, 16.5)),
            PI * 15.0,
        ),
        // Reaching five hundredths of a micron past the floor's contact
        // line at x = 20 into the band, less than the band's fit: the
        // floor's rebuilt loop would cross the hole's under a hundredth of
        // a radian.
        (
            "floor hole across the contact",
            Some((Point::new(20.999_95, 20.0, -1.0), Direction::Z, 13.5)),
            PI * 12.0,
        ),
    ];
    for (what, cut, left) in cases {
        let mut m = Model::new();
        let mut s = pocket(&mut m);
        if let Some((at, along, length)) = cut {
            s = hole(&mut m, &s, at, along, 1.0, length);
        }
        let edge = floor_edge(&m, &s);
        let built = BlendRequest::new()
            .round(vec![edge], big)
            .build(&mut m, &s, T);
        let s = built.unwrap_or_else(|e| panic!("{what}: {e}")).shape;
        holes_within_outer_wires(what, &m, &s);
        let diagnosis = ogeom_algo::check(&m, &s, T).unwrap();
        assert!(diagnosis.is_valid(), "{what}: {:?}", diagnosis.problems);
        let mesh =
            ogeom_algo::check_tessellation(&m, &s, ogeom_mesh::Deflection::default(), T).unwrap();
        assert!(mesh.is_valid(), "{what}: {:?}", mesh.problems);
        let got = ogeom_algo::volume_properties(&m, &s, ogeom_mesh::Deflection::default(), T)
            .unwrap()
            .mass;
        let want = base - left + fill;
        assert!(
            (got - want).abs() < 1e-6 * want,
            "{what}: volume {got}, by hand {want}"
        );
    }
}
