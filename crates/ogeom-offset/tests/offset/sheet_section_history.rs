//! A sheet loft's or sweep's history, edge by edge: each section or
//! profile edge the sheet keeps as its own generates exactly the faces of
//! the sheet that edge bounds, found by their surfaces, and a section
//! edge cut to match another section's breaks generates the faces skinned
//! through its pieces.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use core::f64::consts::FRAC_PI_2;

use ogeom_algo::{History, check, make_edge_between, make_polygon, make_vertex, make_wire};
use ogeom_core::Tolerances;
use ogeom_geom::{BSplineCurve, Curve3d as _, LineCurve, Surface as _};
use ogeom_math::{Axis, KnotVector, Point, Transform, Vector};
use ogeom_offset::{
    LoftEnd, LoftEnds, make_loft_surface, make_loft_surface_with_ends, make_ruled,
    make_sweep_two_rails,
};
use ogeom_topo::{
    EdgeData, Location, Model, Orientation, Shape, ShapeType, SurfaceId, explore_unique,
};

const T: Tolerances = Tolerances::millimetres();

/// The surface a face stands on, as the model stores it.
fn surface_of(model: &Model, face: &Shape) -> SurfaceId {
    model
        .node(face)
        .and_then(|n| n.data().as_face())
        .map(|d| d.surface)
        .expect("a face holds its surface")
}

/// An open zigzag of three segments at height `z`.
fn chain(model: &mut Model, z: f64) -> Shape {
    let points = [
        Point::new(-10.0, 0.0, z),
        Point::new(0.0, 5.0, z),
        Point::new(10.0, 0.0, z),
        Point::new(15.0, 8.0, z),
    ];
    make_polygon(model, &points, false, T).unwrap().shape
}

fn edges(model: &Model, shape: &Shape) -> Vec<Shape> {
    explore_unique(model, shape, ShapeType::Edge).unwrap()
}

/// The surfaces of the faces `edge` is recorded as generating, each a
/// face of `sheet`, sorted; no face twice.
fn made(model: &Model, sheet: &Shape, history: &History, edge: &Shape) -> Vec<SurfaceId> {
    let faces = explore_unique(model, sheet, ShapeType::Face).unwrap();
    let mut out: Vec<SurfaceId> = history
        .generated(edge)
        .iter()
        .filter(|s| model.kind_of(s).unwrap() == ShapeType::Face)
        .map(|s| {
            assert!(
                faces.iter().any(|f| f.node() == s.node()),
                "the history names a face of the sheet"
            );
            surface_of(model, s)
        })
        .collect();
    out.sort_unstable();
    let count = out.len();
    out.dedup();
    assert_eq!(out.len(), count, "no face is recorded twice");
    out
}

/// The surfaces of the faces of `sheet` bounded by `edge`, sorted.
fn bounded_by(model: &Model, sheet: &Shape, edge: &Shape) -> Vec<SurfaceId> {
    let mut out: Vec<SurfaceId> = explore_unique(model, sheet, ShapeType::Face)
        .unwrap()
        .iter()
        .filter(|f| edges(model, f).iter().any(|e| e.is_same(edge)))
        .map(|f| surface_of(model, f))
        .collect();
    out.sort_unstable();
    out
}

/// Each edge of each of `sections` generates the faces of `sheet` it
/// bounds, `per_edge` of them, and the edges of one section generate
/// different faces.
fn traced(
    model: &Model,
    sheet: &Shape,
    history: &History,
    sections: &[&Shape],
    per_edge: &[usize],
) {
    for (section, &want) in sections.iter().zip(per_edge) {
        let mut seen: Vec<SurfaceId> = Vec::new();
        for edge in edges(model, section) {
            let named = made(model, sheet, history, &edge);
            assert_eq!(named.len(), want, "an edge generates {want} faces");
            assert_eq!(
                named,
                bounded_by(model, sheet, &edge),
                "the faces an edge generates are those it bounds"
            );
            assert!(
                named.iter().all(|s| !seen.contains(s)),
                "a section's edges generate different faces"
            );
            seen.extend(named);
        }
    }
}

#[test]
fn a_smooth_loft_traces_each_face_to_its_section_edges() {
    let mut model = Model::new();
    let (a, b) = (chain(&mut model, 0.0), chain(&mut model, 10.0));
    let built =
        make_loft_surface(&mut model, &[a.clone(), b.clone()], false, &[], false, T).unwrap();
    assert_eq!(edges(&model, &built.shape).len(), 10);
    traced(&model, &built.shape, &built.history, &[&a, &b], &[1, 1]);
}

#[test]
fn a_ruled_loft_traces_each_span_to_the_edges_either_side() {
    let mut model = Model::new();
    let (a, b) = (chain(&mut model, 0.0), chain(&mut model, 10.0));
    let built = make_ruled(&mut model, &a, &b, T).unwrap();
    traced(&model, &built.shape, &built.history, &[&a, &b], &[1, 1]);

    // Through three sections the middle one's edges bound the span below
    // and the span above.
    let c = chain(&mut model, 25.0);
    let built = make_loft_surface(
        &mut model,
        &[a.clone(), b.clone(), c.clone()],
        false,
        &[],
        true,
        T,
    )
    .unwrap();
    traced(
        &model,
        &built.shape,
        &built.history,
        &[&a, &b, &c],
        &[1, 2, 1],
    );
}

#[test]
fn a_loft_with_end_conditions_traces_each_face_to_its_section_edges() {
    let mut model = Model::new();
    let (a, b) = (chain(&mut model, 0.0), chain(&mut model, 10.0));
    let up = LoftEnd::Direction(Vector::new(0.0, 0.0, 1.0));
    let built = make_loft_surface_with_ends(
        &mut model,
        &[a.clone(), b.clone()],
        LoftEnds::new(up, up),
        T,
    )
    .unwrap();
    traced(&model, &built.shape, &built.history, &[&a, &b], &[1, 1]);
}

#[test]
fn a_guided_loft_traces_each_leg_to_its_section_edges() {
    // An open L lofted to itself moved over and up, along straight guides
    // through its corner and its far end: one face per leg.
    let (d, h) = (1.5, 4.0);
    let mut model = Model::new();
    let l = |model: &mut Model, x: f64, z: f64| {
        make_polygon(
            model,
            &[
                Point::new(x + 2.0, 0.0, z),
                Point::new(x, 0.0, z),
                Point::new(x, 3.0, z),
            ],
            false,
            T,
        )
        .unwrap()
        .shape
    };
    let (a, b) = (l(&mut model, 0.0, 0.0), l(&mut model, d, h));
    let guide = |model: &mut Model, y: f64| {
        make_polygon(
            model,
            &[Point::new(0.0, y, 0.0), Point::new(d, y, h)],
            false,
            T,
        )
        .unwrap()
        .shape
    };
    let guides = [guide(&mut model, 0.0), guide(&mut model, 3.0)];
    let built = make_loft_surface(
        &mut model,
        &[a.clone(), b.clone()],
        false,
        &guides,
        false,
        T,
    )
    .unwrap();
    traced(&model, &built.shape, &built.history, &[&a, &b], &[1, 1]);
}

#[test]
fn a_two_rail_sweep_traces_each_strip_to_its_profile_edge() {
    let mut model = Model::new();
    let profile = make_polygon(
        &mut model,
        &[
            Point::ORIGIN,
            Point::new(4.0, 0.0, 3.0),
            Point::new(7.0, 0.0, 2.0),
            Point::new(10.0, 0.0, 0.0),
        ],
        false,
        T,
    )
    .unwrap()
    .shape;
    let rail = |model: &mut Model, x: f64, far: f64| {
        make_polygon(
            model,
            &[Point::new(x, 0.0, 0.0), Point::new(far, 20.0, 0.0)],
            false,
            T,
        )
        .unwrap()
        .shape
    };
    let (rail_a, rail_b) = (rail(&mut model, 0.0, -2.0), rail(&mut model, 10.0, 14.0));
    let built = make_sweep_two_rails(&mut model, &profile, &rail_a, &rail_b, T).unwrap();
    assert_eq!(
        explore_unique(&model, &built.shape, ShapeType::Face)
            .unwrap()
            .len(),
        3
    );
    traced(&model, &built.shape, &built.history, &[&profile], &[1]);
}

#[test]
fn a_section_cut_to_match_generates_the_faces_through_its_pieces() {
    // A straight section of one edge lofted with the zigzag is cut at the
    // zigzag's breaks by length: its one edge makes all three faces, and
    // each zigzag edge still makes only its own.
    let mut model = Model::new();
    let a = chain(&mut model, 0.0);
    let b = make_polygon(
        &mut model,
        &[Point::new(-10.0, 0.0, 10.0), Point::new(15.0, 0.0, 10.0)],
        false,
        T,
    )
    .unwrap()
    .shape;
    let built =
        make_loft_surface(&mut model, &[a.clone(), b.clone()], false, &[], false, T).unwrap();
    traced(&model, &built.shape, &built.history, &[&a], &[1]);
    let all: Vec<SurfaceId> = {
        let mut all: Vec<SurfaceId> = explore_unique(&model, &built.shape, ShapeType::Face)
            .unwrap()
            .iter()
            .map(|f| surface_of(&model, f))
            .collect();
        all.sort_unstable();
        all
    };
    assert_eq!(all.len(), 3);
    let line = edges(&model, &b);
    assert_eq!(made(&model, &built.shape, &built.history, &line[0]), all);
}

/// The middle half of y = 1 - (x - 4)^2 / 4, turned about its chord into
/// the xz plane. The turn fixes both vertices but moves the whole arch.
/// The far wire doubles its edges and stands eight units along y.
fn arch_section(model: &mut Model, far: bool, baked: bool) -> Shape {
    let (s, y) = if far && baked { (2.0, 8.0) } else { (1.0, 0.0) };
    let [a, b] = [2.0, 6.0].map(|x| make_vertex(model, Point::new(s * x, y, 0.0)).shape);
    let line = LineCurve::segment(Point::new(0.0, y, 0.0), Point::new(8.0 * s, y, 0.0), T).unwrap();
    let chord = make_edge_between(model, line.into(), (2.0 * s, 6.0 * s), &a, &b, T)
        .unwrap()
        .shape;
    let knots = KnotVector::new(vec![0.0, 0.0, 0.0, 8.0, 8.0, 8.0], 2).unwrap();
    let poles = [(0.0, -3.0), (4.0, 5.0), (8.0, -3.0)]
        .into_iter()
        .map(|(x, h)| {
            if baked {
                Point::new(s * x, y, s * h)
            } else {
                Point::new(x, h, 0.0)
            }
        })
        .collect();
    let curve = BSplineCurve::new(knots, poles, T).unwrap();
    let id = model.geometry_mut().add_curve(curve.into());
    let at = if baked {
        Location::identity()
    } else {
        Location::of(model.add_datum(Transform::rotation(Axis::X, FRAC_PI_2)))
    };
    let arch = model
        .add_edge(EdgeData::on_curve_in(id, at, (2.0, 6.0), T), &[a, b])
        .unwrap();
    let edges = [arch.reversed(), chord];
    if far && !baked {
        let scale =
            Location::of(model.add_datum(Transform::scaling(Point::ORIGIN, 2.0, T).unwrap()));
        let shift =
            Location::of(model.add_datum(Transform::translation(Vector::new(0.0, 8.0, 0.0))));
        let edges = edges.map(|edge| edge.moved(&scale));
        return make_wire(model, &edges, T).unwrap().shape.moved(&shift);
    }
    make_wire(model, &edges, T).unwrap().shape
}

#[test]
fn a_loft_places_the_section_curve_before_its_edge_and_wire() {
    for baked in [true, false] {
        for ruled in [true, false] {
            let mut model = Model::new();
            let sections = [false, true].map(|far| arch_section(&mut model, far, baked));
            for section in &sections {
                assert!(check(&model, section, T).unwrap().is_valid());
            }
            let built = make_loft_surface(&mut model, &sections, false, &[], ruled, T).unwrap();
            let [near, far] = sections.map(|wire| {
                let generated = built.history.generated(&wire);
                assert_eq!(generated.len(), 1);
                assert!(generated[0].is_same(&built.shape));
                model.ordered_children_of(&wire).unwrap()
            });
            let faces = explore_unique(&model, &built.shape, ShapeType::Face).unwrap();
            assert_eq!(faces.len(), 2);
            assert_eq!(edges(&model, &built.shape).len(), 6, "two shared rails");
            for (i, source) in near.iter().enumerate() {
                let ids = made(&model, &built.shape, &built.history, source);
                assert_eq!(ids.len(), 1);
                assert_eq!(ids, made(&model, &built.shape, &built.history, &far[i]));
                if baked {
                    assert_eq!(ids, bounded_by(&model, &built.shape, source));
                    assert_eq!(ids, bounded_by(&model, &built.shape, &far[i]));
                }
                let face = faces
                    .iter()
                    .find(|f| surface_of(&model, f) == ids[0])
                    .unwrap();
                let diagnosis = check(&model, face, T).unwrap();
                assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
                let surface = model.geometry().surface(ids[0]).unwrap();
                // Each side follows the near section and opposes the far one.
                // Exact quadratic and linear rows must agree within model confusion.
                let row = |u: f64, v: f64| {
                    let s = 1.0 + v;
                    if i == 0 {
                        Point::new(s * (6.0 - 4.0 * u), 8.0 * v, s * 4.0 * u * (1.0 - u))
                    } else {
                        Point::new(s * (2.0 + 4.0 * u), 8.0 * v, 0.0)
                    }
                };
                if i == 0 || !ruled {
                    for v in [0.0, 0.5, 1.0] {
                        for u in [0.0, 0.25, 0.5, 1.0] {
                            let p = surface.point_at(u, v, T).unwrap();
                            assert!(p.is_equal(row(u, v), T), "{p:?} != {:?}", row(u, v));
                        }
                    }
                }
                let mut borders = 0;
                for edge in edges(&model, face) {
                    let (curve, (mut a, mut b)) = ogeom_algo::placed_edge_curve(&model, &edge, T)
                        .unwrap()
                        .unwrap();
                    if edge.orientation() == Orientation::Reversed {
                        std::mem::swap(&mut a, &mut b);
                    }
                    let start = curve.point_at(a, T).unwrap();
                    let end = curve.point_at(b, T).unwrap();
                    if (start.y - end.y).abs() <= T.confusion() {
                        let v = if start.y < 4.0 { 0.0 } else { 1.0 };
                        assert!(start.is_equal(row(v, v), T));
                        assert!(end.is_equal(row(1.0 - v, v), T));
                        let mid = curve.point_at(a.midpoint(b), T).unwrap();
                        assert!(mid.is_equal(row(0.5, v), T));
                        borders += 1;
                    }
                }
                assert_eq!(borders, 2);
            }
        }
    }
}
