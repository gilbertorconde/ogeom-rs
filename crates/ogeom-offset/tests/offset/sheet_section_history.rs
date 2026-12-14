//! A sheet loft's or sweep's history, edge by edge: each section or
//! profile edge the sheet keeps as its own generates exactly the faces of
//! the sheet that edge bounds, found by their surfaces, and a section
//! edge cut to match another section's breaks generates the faces skinned
//! through its pieces.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_algo::{History, make_polygon};
use ogeom_core::Tolerances;
use ogeom_math::{Point, Vector};
use ogeom_offset::{
    LoftEnd, LoftEnds, make_loft_surface, make_loft_surface_with_ends, make_ruled,
    make_sweep_two_rails,
};
use ogeom_topo::{Model, Shape, ShapeType, SurfaceId, explore_unique};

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
