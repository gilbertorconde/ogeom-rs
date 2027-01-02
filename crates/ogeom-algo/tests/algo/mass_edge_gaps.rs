//! Faces on a drum of radius 5 whose edges' own curves stand off their
//! pcurves. Where a curve leaves its pcurve further than its edge states,
//! the area is not reported exact: the face is measured on its mesh, which
//! draws it to the edges' curves. Where the two agree, or stand apart no
//! further than the edge states, it is integrated in closed form.
#![allow(clippy::unwrap_used, reason = "test code")]

use ogeom_algo::surface_properties;
use ogeom_core::{Tolerance, Tolerances};
use ogeom_geom::{
    BSpline2d, Curve, Curve2d as _, CurveOnSurface, CylinderSurface, PlanarCurve, Surface as _,
    SurfaceGeometry,
};
use ogeom_math::{Cylinder, Direction, Frame, KnotVector, Point, Point2};
use ogeom_mesh::Deflection;
use ogeom_topo::{EdgeData, EdgeRepr, Location, Model, Shape, VertexData};

const T: Tolerances = Tolerances::millimetres();

/// The face's chart runs over `u` from here to `U1`, and over `v` across
/// `[-0.3, 0.3]`.
const U0: f64 = 0.2;
const U1: f64 = 0.8;

fn drum() -> SurfaceGeometry {
    let frame = Frame::new(Point::ORIGIN, Direction::Z, Direction::X, T).unwrap();
    CylinderSurface::new(Cylinder::new(frame, 5.0, T).unwrap(), (-10.0, 10.0))
        .unwrap()
        .into()
}

fn spline(knots: &[f64], degree: usize, poles: &[(f64, f64)]) -> PlanarCurve {
    BSpline2d::new(
        KnotVector::new(knots.to_vec(), degree).unwrap(),
        poles.iter().map(|&(u, v)| Point2::new(u, v)).collect(),
        T,
    )
    .unwrap()
    .into()
}

fn line(a: (f64, f64), b: (f64, f64)) -> PlanarCurve {
    spline(&[0.0, 0.0, 1.0, 1.0], 1, &[a, b])
}

/// The chart line `u = U0` from `v = 0.3` down to `v = -0.3`, bulging out
/// to `U0 - depth` over the shares `from` to `to` of the way along it: a
/// parabolic arc between double knots, of chart area `2/3 (to - from) 0.6
/// depth`. Its `v` runs evenly with the share, as the straight line's does,
/// so the two stand apart only across `u`.
fn lobe(depth: f64, from: f64, to: f64) -> PlanarCurve {
    let v = |share: f64| 0.3 - 0.6 * share;
    spline(
        &[0.0, 0.0, 0.0, from, from, to, to, 1.0, 1.0, 1.0],
        2,
        &[
            (U0, v(0.0)),
            (U0, v(from / 2.0)),
            (U0, v(from)),
            (U0 - 2.0 * depth, v(f64::midpoint(from, to))),
            (U0, v(to)),
            (U0, v(f64::midpoint(to, 1.0))),
            (U0, v(1.0)),
        ],
    )
}

/// The face of the drum bounded by `pieces`, each a pcurve and the chart
/// curve its edge's own curve is drawn on the drum from, over the same
/// range, every edge stating `stated`.
fn face(m: &mut Model, pieces: &[(PlanarCurve, PlanarCurve)], stated: f64) -> Shape {
    let surface = drum();
    let id = m.geometry_mut().add_surface(surface.clone());
    let vertices: Vec<Shape> = pieces
        .iter()
        .map(|(chart, _)| {
            let p = chart.point_at(chart.domain().0, T).unwrap();
            let at = surface.point_at(p.x, p.y, T).unwrap();
            m.add_vertex(VertexData::new(at))
        })
        .collect();
    let mut edges = Vec::new();
    for (k, (chart, own)) in pieces.iter().enumerate() {
        let curve = Curve::OnSurface(Box::new(CurveOnSurface::new(own.clone(), surface.clone())));
        let mut data = EdgeData::new();
        data.tolerance = Tolerance::new(stated).unwrap();
        let curve = m.geometry_mut().add_curve(curve);
        let pcurve = m.geometry_mut().add_pcurve(chart.clone());
        data.representations.push(EdgeRepr::Curve3d {
            curve,
            location: Location::identity(),
            range: own.domain(),
        });
        data.representations.push(EdgeRepr::PCurve {
            curve: pcurve,
            surface: id,
            location: Location::identity(),
            range: chart.domain(),
        });
        let ends = [
            vertices[k].clone(),
            vertices[(k + 1) % pieces.len()].clone(),
        ];
        edges.push(m.add_edge(data, &ends).unwrap());
    }
    let wire = ogeom_algo::make_wire(m, &edges, T).unwrap().shape;
    ogeom_algo::make_face_on(m, id, &[wire], T).unwrap().shape
}

/// The chart square's pieces, anticlockwise from its bottom, its top
/// drawn by `top` and its left edge's own curve by `left`; every other
/// edge's curve is its pcurve on the drum.
fn pieces(top: PlanarCurve, left: PlanarCurve) -> Vec<(PlanarCurve, PlanarCurve)> {
    let bottom = line((U0, -0.3), (U1, -0.3));
    let right = line((U1, -0.3), (U1, 0.3));
    vec![
        (bottom.clone(), bottom),
        (right.clone(), right),
        (top.clone(), top),
        (line((U0, 0.3), (U0, -0.3)), left),
    ]
}

/// The top as a parabolic arc rising to `v = 0.325` between its ends: a
/// face no chart rectangle covers, of chart area `0.36 + 0.01`.
fn arched_top() -> PlanarCurve {
    spline(
        &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        2,
        &[(U1, 0.3), (0.5, 0.35), (U0, 0.3)],
    )
}

/// Checks the face is not reported exact, and that measured at a chord of
/// 1e-3 it is drawn to its edges' curves: five times its chart area
/// `chart`, to the chord times eight, more than the face's boundary is
/// long on the drum (a mesh drawn within the chord of a boundary moves
/// its area by at most that).
fn meshed_to_the_curves(case: &str, m: &Model, f: &Shape, chart: f64) {
    let ordinary = surface_properties(m, f, Deflection::default(), T).unwrap();
    assert!(
        ordinary.deflection > 0.0,
        "{case}: reported exact, {}",
        ordinary.mass
    );
    let chord = 1e-3;
    let fine = surface_properties(m, f, Deflection::with_chord(chord).unwrap(), T).unwrap();
    let want = 5.0 * chart;
    assert!(
        fine.deflection == chord && (fine.mass - want).abs() <= 8.0 * chord,
        "{case}: {} against {want}, at a deflection of {}",
        fine.mass,
        fine.deflection
    );
}

/// The chart square, its left edge's curve bulging 0.05, 1e-3 and 1e-4
/// across the chart over the shares 0.3 to 0.6 of it (0.25, 5e-3 and 5e-4
/// across the drum's wall) where the edge states 1e-7: the pcurves alone
/// form a chart rectangle, which is measured in closed form. The shallowest
/// lobe's strip averages 1e-4 over the edge, ten times the hundred
/// confusion distances an edge is held to where it states less.
#[test]
fn a_rectangle_whose_edge_s_curve_leaves_its_pcurve_is_not_reported_exact() {
    for depth in [0.05, 1e-3, 1e-4] {
        let mut m = Model::new();
        let left = lobe(depth, 0.3, 0.6);
        let f = face(&mut m, &pieces(line((U1, 0.3), (U0, 0.3)), left), 1e-7);
        let chart = 0.36 + 2.0 / 3.0 * 0.3 * 0.6 * depth;
        meshed_to_the_curves(&format!("a lobe {depth} deep"), &m, &f, chart);
    }
}

/// The square with an arched top, its left edge's curve bulging over only
/// the shares 0.2 to 0.3 of its length, between points a sixth of the way
/// apart: the face is walked round its chart loops.
#[test]
fn a_narrow_lobe_of_an_edge_s_curve_is_not_reported_exact() {
    for depth in [0.05, 1e-3] {
        let mut m = Model::new();
        let left = lobe(depth, 0.2, 0.3);
        let f = face(&mut m, &pieces(arched_top(), left), 1e-7);
        let chart = 0.37 + 2.0 / 3.0 * 0.1 * 0.6 * depth;
        meshed_to_the_curves(&format!("a lobe {depth} deep"), &m, &f, chart);
    }
}

/// The two faces above with their left edges' curves on their pcurves, the
/// square with a lobe as deep as its edges state (1e-3 across the wall),
/// and the square whose edge states 1e-5 with a lobe 2e-4 deep across the
/// wall over a twenty-fifth of it, its strip averaging 5.3e-6 over the
/// edge: each is integrated, to its pcurves' region, five times its chart
/// area. The region a loose edge's pcurve bounds holds to the strip
/// between it and its curve, within the edge's tolerance times its length,
/// which deflection zero reports.
#[test]
fn faces_whose_edges_stand_within_what_they_state_keep_their_closed_forms() {
    let straight = line((U0, 0.3), (U0, -0.3));
    // A lobe `2e-4` deep in the chart stands `10 sin(1e-4)` off the
    // straight line on the drum, a hair under 1e-3.
    let cases = [
        (
            "a square",
            pieces(line((U1, 0.3), (U0, 0.3)), straight.clone()),
            1e-7,
            0.36,
        ),
        (
            "an arched square",
            pieces(arched_top(), straight),
            1e-7,
            0.37,
        ),
        (
            "a square with a loose edge",
            pieces(line((U1, 0.3), (U0, 0.3)), lobe(2e-4, 0.3, 0.6)),
            1e-3,
            0.36,
        ),
        (
            "a square with a short swing past what its edge states",
            pieces(line((U1, 0.3), (U0, 0.3)), lobe(4e-5, 0.2, 0.24)),
            1e-5,
            0.36,
        ),
    ];
    for (case, pieces, stated, chart) in cases {
        let mut m = Model::new();
        let f = face(&mut m, &pieces, stated);
        let got = surface_properties(&m, &f, Deflection::default(), T).unwrap();
        let want = 5.0 * chart;
        assert!(
            got.deflection == 0.0 && (got.mass - want).abs() <= 1e-12 * want,
            "{case}: {} against {want}, at a deflection of {}",
            got.mass,
            got.deflection
        );
    }
}
