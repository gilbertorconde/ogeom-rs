//! A wire projected onto a face whose trim runs across its chart's join,
//! or stands a whole turn past where the surface's projection answers:
//! every foot inside the trim lands, wherever the chart states it.
#![allow(clippy::unwrap_used, reason = "test code")]

use std::f64::consts::TAU;

use ogeom_core::Tolerances;
use ogeom_geom::{CircleCurve, Curve3d as _, CylinderSurface, LineCurve, SurfaceGeometry};
use ogeom_math::{Circle, Cylinder, Direction, Frame, Point, Transform2, Vector2};
use ogeom_topo::{EdgeRepr, Model, Shape};

const T: Tolerances = Tolerances::millimetres();

fn level(z: f64) -> Frame {
    Frame::new(Point::new(0.0, 0.0, z), Direction::Z, Direction::X, T).unwrap()
}

/// The wedge `-a < θ < a`, `0 < z < 1` of the wall of radius `r`, its
/// pcurves moved `turns` whole turns along the chart's `u`.
fn wedge(m: &mut Model, r: f64, a: f64, turns: f64) -> Shape {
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
    let edges = vec![
        arc(m, 0.0, &corners[0], &corners[1]),
        ruling(m, a, &corners[1], &corners[2]),
        arc(m, 1.0, &corners[3], &corners[2]).reversed(),
        ruling(m, -a, &corners[0], &corners[3]).reversed(),
    ];
    let wall: SurfaceGeometry =
        CylinderSurface::new(Cylinder::new(level(0.0), r, T).unwrap(), (-1.0, 2.0))
            .unwrap()
            .into();
    let face = ogeom_algo::make_face_with_pcurves(m, wall, std::slice::from_ref(&edges), T)
        .unwrap()
        .shape;
    let surface = m.node(&face).unwrap().data().as_face().unwrap().surface;
    let by = Transform2::translation(Vector2::new(turns * TAU, 0.0));
    for edge in &edges {
        let Some(EdgeRepr::PCurve { curve, .. }) = m
            .node(edge)
            .unwrap()
            .data()
            .as_edge()
            .unwrap()
            .pcurve_for(surface, edge.location())
            .cloned()
        else {
            panic!("an edge of the wedge with no pcurve");
        };
        let moved = m
            .geometry()
            .pcurve(curve)
            .unwrap()
            .transformed(&by, T)
            .unwrap();
        *m.geometry_mut().pcurve_mut(curve).unwrap() = moved;
    }
    face
}

/// The line `x = 3`, `z = 0.5` from `y = -2` to `y = 2` projected onto a
/// wedge of the wall of radius 2 reaching half a radian either side of
/// the chart's join, its trim stated there and a turn either way: the feet
/// at angle `θ = atan(y / 3)` land wherever `|θ| < 0.5`, on both sides of
/// the join, as one stretch on the wall between `y = -r sin 0.5` and
/// `y = r sin 0.5`.
#[test]
fn a_projection_lands_on_both_sides_of_its_face_s_chart_join() {
    let (r, a) = (2.0, 0.5_f64);
    let reach = r * a.sin();
    for turns in [0.0, 1.0, -1.0] {
        let mut m = Model::new();
        let face = wedge(&mut m, r, a, turns);
        let rings =
            ogeom_mesh::face_boundary_in_chart(&m, &face, ogeom_mesh::Deflection::default(), T)
                .unwrap();
        let (lo, hi) = rings
            .iter()
            .flatten()
            .fold((f64::MAX, f64::MIN), |(lo, hi), q| {
                (lo.min(q.x), hi.max(q.x))
            });
        let join = turns * TAU;
        assert!(
            lo < join && hi > join,
            "{turns}: the trim runs from {lo} to {hi}"
        );
        let line =
            LineCurve::segment(Point::new(3.0, -2.0, 0.5), Point::new(3.0, 2.0, 0.5), T).unwrap();
        let edge = ogeom_algo::make_edge(&mut m, line.into(), (0.0, 4.0), T)
            .unwrap()
            .shape;
        let wire = ogeom_algo::make_wire(&mut m, &[edge], T).unwrap().shape;
        let stations: u32 = 64;
        let (landed, _) =
            ogeom_offset::normal_projection(&mut m, &face, &wire, stations as usize, 1e-4, T)
                .unwrap();
        assert_eq!(landed.len(), 1, "{turns}: one stretch lands");
        let data = m.node(&landed[0].edge).unwrap().data().as_edge().unwrap();
        let Some(EdgeRepr::Curve3d { curve, range, .. }) = data.curve3d() else {
            panic!("a projected edge with no curve");
        };
        let curve = m.geometry().curve(*curve).unwrap();
        let ends = [range.0, range.1].map(|t| curve.point_at(t, T).unwrap().y);
        let (low, high) = (ends[0].min(ends[1]), ends[0].max(ends[1]));
        // The stretch ends at the foot of the last station inside, at most
        // one station's step of the line short of the trim: a foot moves
        // `r 3 / (9 + y^2)^(3/2) <= 2/3` as far as its station.
        let step = 4.0 / f64::from(stations);
        assert!(
            low <= -reach + step
                && low >= -reach - 1e-6
                && high >= reach - step
                && high <= reach + 1e-6,
            "{turns}: the stretch runs from y = {low} to {high}, not across +-{reach}"
        );
    }
}
