//! [`PointDistance::nearest`] against a reading that tests the trim at
//! every local foot of a curved face, on a free-form sheet with a hole
//! whose surface's nearest point often lands in the hole.

use super::*;
use crate::{make_edge_between, make_face, make_vertex, make_wire};
use ogeom_geom::{BSplineSurface, Curve, Line2d, PlanarCurve, Surface as _};
use ogeom_math::{Axis2, ControlGrid, Direction2, KnotVector, Point2};
use ogeom_topo::{Location, NodeData};

const T: Tolerances = Tolerances::millimetres();

/// A bicubic sheet over `x` in [0, 4] and `y` in [0, 2] with two domes.
fn domes() -> BSplineSurface {
    let (nu, nv) = (9, 5);
    let mut points = Vec::with_capacity(nu * nv);
    for i in 0..nu {
        for j in 0..nv {
            #[allow(clippy::cast_precision_loss, reason = "small grid indices")]
            let (x, y) = (i as f64 * 0.5, j as f64 * 0.5);
            let z = match (i, j) {
                (2, 2) => 8.0,
                (6, 2) => 6.0,
                _ => 0.0,
            };
            points.push(Point::new(x, y, z));
        }
    }
    let grid = ControlGrid::new(points, nu, nv).unwrap();
    BSplineSurface::new(
        KnotVector::clamped_uniform(3, nu).unwrap(),
        KnotVector::clamped_uniform(3, nv).unwrap(),
        &grid,
        T,
    )
    .unwrap()
}

/// The sheet with a rectangular hole round the taller dome, as one face,
/// its edges carrying their exact chart lines.
fn holed_domes() -> (Model, Shape) {
    let surface = domes();
    let mut model = Model::new();
    let mut charted = Vec::new();
    let mut wires = Vec::new();
    for ((u0, u1), (v0, v1)) in [((0.0, 1.0), (0.0, 1.0)), ((0.1, 0.4), (0.25, 0.75))] {
        let corners = [(u0, v0), (u1, v0), (u1, v1), (u0, v1)];
        let vertices: Vec<Shape> = corners
            .iter()
            .map(|&(u, v)| make_vertex(&mut model, surface.point_at(u, v, T).unwrap()).shape)
            .collect();
        let mut edges = Vec::new();
        for k in 0..4 {
            let (ka, kb) = (k, (k + 1) % 4);
            let (a, b) = (corners[ka], corners[kb]);
            let (curve, from, to, line) = if (a.1 - b.1).abs() < 1e-12 {
                let axis = Axis2::new(Point2::new(0.0, a.1), Direction2::X);
                (surface.iso_v_curve(a.1, T).unwrap(), a.0, b.0, axis)
            } else {
                let axis = Axis2::new(Point2::new(a.0, 0.0), Direction2::Y);
                (surface.iso_u_curve(a.0, T).unwrap(), a.1, b.1, axis)
            };
            let (start, end, range) = if from < to {
                (ka, kb, (from, to))
            } else {
                (kb, ka, (to, from))
            };
            let edge = make_edge_between(
                &mut model,
                Curve::BSpline(curve),
                range,
                &vertices[start],
                &vertices[end],
                T,
            )
            .unwrap()
            .shape;
            let chart: PlanarCurve = Line2d::over(line, range.0, range.1).unwrap().into();
            charted.push((edge.clone(), chart, range));
            edges.push(if start == ka { edge } else { edge.reversed() });
        }
        wires.push(make_wire(&mut model, &edges, T).unwrap().shape);
    }
    let face = make_face(&mut model, SurfaceGeometry::BSpline(surface), &wires, T)
        .unwrap()
        .shape;
    let Some(NodeData::Face(data)) = model.node(&face).map(|n| n.data().clone()) else {
        unreachable!()
    };
    for (edge, chart, range) in charted {
        crate::attach_pcurve(
            &mut model,
            &edge,
            chart,
            data.surface,
            Location::identity(),
            range,
        )
        .unwrap();
    }
    (model, face)
}

/// The nearest point as read with the trim tested at every local foot in
/// the seeds' order, each kept where it is nearer than all kept before.
fn reading_every_foot(measure: &PointDistance, p: Point) -> (f64, Point) {
    let mut best: Option<(f64, Point)> = None;
    let mut keep = |d: f64, q: Point| {
        if d.is_finite() && best.is_none_or(|(held, _)| d < held) {
            best = Some((d, q));
        }
    };
    for element in &measure.0 {
        match element {
            Element::Vertex(_, q) => keep(p.distance(*q), *q),
            Element::Edge(_, curve) => {
                let foot = project_on_curve(curve, p, 64, T).unwrap();
                keep(foot.distance, foot.point);
            }
            Element::Face(_, face) => {
                let foot = project_on_surface(&face.world, p, 32, T).unwrap();
                if inside_trim(face, foot.point, T).unwrap() {
                    keep(foot.distance, foot.point);
                } else {
                    // The seeds are read by a first measurement.
                    for &at in face.seeds.get().unwrap() {
                        let foot =
                            ogeom_geom::project_on_surface_from(&face.world, p, at, T).unwrap();
                        if inside_trim(face, foot.point, T).unwrap() {
                            keep(foot.distance, foot.point);
                        }
                    }
                }
            }
        }
    }
    best.unwrap()
}

/// Points above the sheet, many over the hole round the taller dome.
fn points_over() -> Vec<Point> {
    let mut points = Vec::new();
    for i in 0..9 {
        for j in 0..5 {
            for k in 0..3 {
                points.push(Point::new(
                    f64::from(i).mul_add(0.5, 0.0),
                    f64::from(j).mul_add(0.5, 0.0),
                    f64::from(k).mul_add(1.5, 2.0),
                ));
            }
        }
    }
    points
}

/// Each point's distance and nearest point are the bit-for-bit ones of
/// the reading that tests the trim at every foot: a foot no nearer than
/// one already kept is never kept, so not reading its trim changes nothing.
#[test]
fn a_foot_s_trim_is_read_only_where_it_could_be_kept() {
    let (model, face) = holed_domes();
    let measure = PointDistance::of(&model, &face, T).unwrap();
    let mut outside = 0;
    for p in points_over() {
        let got = measure.nearest(&model, p, T).unwrap();
        let Element::Face(_, prepared) = measure.0.last().unwrap() else {
            unreachable!()
        };
        let foot = project_on_surface(&prepared.world, p, 32, T).unwrap();
        if !inside_trim(prepared, foot.point, T).unwrap() {
            outside += 1;
        }
        assert_eq!(got, reading_every_foot(&measure, p), "from {p:?}");
    }
    // The comparison reaches the local feet at a good share of the points.
    assert!(
        outside >= 20,
        "the surface's foot leaves the face {outside} times"
    );
}

#[path = "../../tests/support/cpu_time.rs"]
#[allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]
mod cpu_time;

/// Over the same points, the measurement takes well under the processor
/// time of the reading that tests the trim at every foot. Where the
/// surface's foot lands in the hole, that reading tests a trim, itself a
/// projection of the whole surface, at each of the face's seeds. Each side
/// takes the least of three interleaved readings. The measurement runs at
/// about 0.55 of the reference and at about 1.07 with the skip disabled;
/// the bound of 0.8 sits between them with room for noise on both sides.
#[test]
fn a_measurement_reads_few_trims_past_its_surface_s_foot() {
    let (model, face) = holed_domes();
    let measure = PointDistance::of(&model, &face, T).unwrap();
    let points = points_over();
    // A first pass reads the face's seeds for both.
    for &p in &points {
        measure.nearest(&model, p, T).unwrap();
    }
    let mut reference = std::time::Duration::MAX;
    let mut took = std::time::Duration::MAX;
    for _ in 0..3 {
        let (_, every) = cpu_time::cpu_time(|| {
            for &p in &points {
                reading_every_foot(&measure, p);
            }
        });
        reference = reference.min(every);
        let (_, kept) = cpu_time::cpu_time(|| {
            for &p in &points {
                measure.nearest(&model, p, T).unwrap();
            }
        });
        took = took.min(kept);
    }
    assert!(
        took * 5 < reference * 4,
        "{took:?} against {reference:?} reading the trim at every foot"
    );
}
