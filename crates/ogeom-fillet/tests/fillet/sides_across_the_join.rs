//! A blend from an edge of a face whose trim the edge's pcurve states a
//! whole turn from where the rest of the trim stands: the face's side of
//! the edge is read where the trim stands, and the blend is the one the
//! same points give stated together.
#![allow(clippy::unwrap_used, reason = "test code")]

use std::f64::consts::TAU;

use ogeom_core::Tolerances;
use ogeom_fillet::make_blend_surface;
use ogeom_geom::{
    CircleCurve, Continuity, CylinderSurface, LineCurve, Surface as _, SurfaceGeometry,
};
use ogeom_math::{Circle, Cylinder, Direction, Frame, Point, Transform2, Vector2};
use ogeom_topo::{EdgeRepr, Model, NodeData, Shape};

const T: Tolerances = Tolerances::millimetres();

fn level(z: f64) -> Frame {
    Frame::new(Point::new(0.0, 0.0, z), Direction::Z, Direction::X, T).unwrap()
}

/// The wedge `-a < θ < a`, `0 < z < 1` of the wall of radius `r`, with its
/// rulings at `θ = a` and `θ = -a`; the first ruling's pcurve moved
/// `turns` whole turns along the chart's `u`.
fn wedge(m: &mut Model, r: f64, a: f64, turns: f64) -> (Shape, Shape, Shape) {
    let at = |t: f64, z: f64| Point::new(r * t.cos(), r * t.sin(), z);
    let corners: Vec<Shape> = [at(-a, 0.0), at(a, 0.0), at(a, 1.0), at(-a, 1.0)]
        .into_iter()
        .map(|p| ogeom_algo::make_vertex(m, p).shape)
        .collect();
    let arc = |m: &mut Model, z: f64, from: &Shape, to: &Shape| {
        let circle = CircleCurve::new(Circle::new(level(z), r, T).unwrap());
        ogeom_algo::make_edge_between(m, circle.into(), (-a, a), from, to, T)
            .unwrap()
            .shape
    };
    let ruling = |m: &mut Model, t: f64, from: &Shape, to: &Shape| {
        let line = LineCurve::segment(at(t, 0.0), at(t, 1.0), T).unwrap();
        ogeom_algo::make_edge_between(m, line.into(), (0.0, 1.0), from, to, T)
            .unwrap()
            .shape
    };
    let near = ruling(m, a, &corners[1], &corners[2]);
    let far = ruling(m, -a, &corners[0], &corners[3]);
    let edges = vec![
        arc(m, 0.0, &corners[0], &corners[1]),
        near.clone(),
        arc(m, 1.0, &corners[3], &corners[2]).reversed(),
        far.reversed(),
    ];
    let wall: SurfaceGeometry =
        CylinderSurface::new(Cylinder::new(level(0.0), r, T).unwrap(), (-1.0, 2.0))
            .unwrap()
            .into();
    let face = ogeom_algo::make_face_with_pcurves(m, wall, &[edges], T)
        .unwrap()
        .shape;
    let Some(NodeData::Face(data)) = m.node(&face).map(|n| n.data()) else {
        panic!("not a face");
    };
    let surface = data.surface;
    let Some(EdgeRepr::PCurve { curve, .. }) = m
        .node(&near)
        .unwrap()
        .data()
        .as_edge()
        .unwrap()
        .pcurve_for(surface, near.location())
        .cloned()
    else {
        panic!("a ruling with no pcurve");
    };
    let by = Transform2::translation(Vector2::new(turns * TAU, 0.0));
    let moved = m
        .geometry()
        .pcurve(curve)
        .unwrap()
        .transformed(&by, T)
        .unwrap();
    *m.geometry_mut().pcurve_mut(curve).unwrap() = moved;
    (face, near, far)
}

/// The blend between a wedge's two rulings, its first ruling's pcurve
/// restated `turns` whole turns, sampled on a grid of its chart.
fn blend_points(turns: f64) -> Vec<Point> {
    let mut m = Model::new();
    let (face, near, far) = wedge(&mut m, 2.0, 0.5, turns);
    let blend = make_blend_surface(
        &mut m,
        (&near, &face),
        (&far, &face),
        (Continuity::G1, Continuity::G1),
        T,
    )
    .unwrap_or_else(|e| panic!("{turns}: {e}"))
    .shape;
    let Some(NodeData::Face(data)) = m.node(&blend).map(|n| n.data()) else {
        panic!("not a face");
    };
    let surface = m.geometry().surface(data.surface).unwrap();
    let mut out = Vec::new();
    for u in [0.0, 0.3, 1.0] {
        for v in [0.0, 0.25, 0.5, 0.8, 1.0] {
            out.push(surface.point_at(u, v, T).unwrap());
        }
    }
    out
}

/// A ruling's pcurve stated a turn either way from the rest of its
/// wedge's trim, on a wall reaching half a radian either side of its
/// chart's join: the blend leaves the ruling away from the wedge as it
/// does with the pcurve stated where the trim stands.
#[test]
fn a_blend_leaves_an_edge_restated_a_turn_over_on_its_face_s_far_side() {
    let truth = blend_points(0.0);
    for turns in [1.0, -1.0, 2.0] {
        for (got, want) in blend_points(turns).iter().zip(&truth) {
            assert!(
                got.distance(*want) < 1e-9,
                "{turns}: the blend runs through {got:?}, not {want:?}"
            );
        }
    }
}
