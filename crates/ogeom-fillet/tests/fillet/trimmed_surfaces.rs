//! Blends beside faces that stand on trimmed surfaces, as a file states a
//! wall by the window its face takes up: the blend is the one the surface
//! under the trim takes.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use core::f64::consts::{PI, TAU};
use ogeom_core::Tolerances;
use ogeom_fillet::{BlendRequest, Vary};
use ogeom_geom::{SurfaceGeometry, TrimmedSurface};
use ogeom_math::Frame;
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

fn volume(model: &Model, shape: &Shape) -> f64 {
    ogeom_algo::volume_properties(model, shape, ogeom_mesh::Deflection::default(), T)
        .unwrap()
        .mass
}

/// Every face of `solid` put on a trim of its surface, the window its wires
/// take up. How many faces were.
fn trim_every_face(model: &mut Model, solid: &Shape) -> usize {
    let faces = explore_unique(model, solid, ShapeType::Face).unwrap();
    for face in &faces {
        let (u, v) = ogeom_algo::face_chart_window(model, face, T)
            .unwrap()
            .expect("a bounded face");
        let id = model.node(face).unwrap().data().as_face().unwrap().surface;
        let basis = model.geometry().surface(id).unwrap().clone();
        let trim = TrimmedSurface::new(basis, u, v, T).unwrap();
        *model.geometry_mut().surface_mut(id).unwrap() = trim.into();
    }
    faces.len()
}

/// How many faces of `solid` stand on a trimmed surface.
fn trims(model: &Model, solid: &Shape) -> usize {
    explore_unique(model, solid, ShapeType::Face)
        .unwrap()
        .iter()
        .filter(|f| {
            let id = model.node(f).unwrap().data().as_face().unwrap().surface;
            matches!(
                model.geometry().surface(id),
                Some(SurfaceGeometry::Trimmed(_))
            )
        })
        .count()
}

/// The edges of `solid` on a circle: a drum's or a frustum's two rims.
fn rims(model: &Model, solid: &Shape) -> Vec<Shape> {
    explore_unique(model, solid, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            ogeom_algo::placed_edge_curve(model, e, T)
                .unwrap()
                .is_some_and(|(c, _)| matches!(c, ogeom_geom::Curve::Circle(_)))
        })
        .collect()
}

/// What a round of radius `r` takes off the rim of a drum of radius `wall`:
/// the corner's square less the ball's quarter disc, turned about the axis.
fn off_a_rim(wall: f64, r: f64) -> f64 {
    let square = r * r * (wall - r / 2.0);
    let quarter = PI * r * r / 4.0 * (wall - r) + r * r * r / 3.0;
    TAU * (square - quarter)
}

#[test]
fn a_drum_on_trimmed_surfaces_rounds_at_both_rims() {
    for (wall, height, r) in [
        (9.0, 4.0, 0.4),
        (9.0, 4.0, 1.9),
        (0.05, 0.3, 0.01),
        (100.0, 2.0, 0.5),
        (2.0, 900.0, 1.5),
    ] {
        let mut model = Model::new();
        let drum = ogeom_algo::make_cylinder(&mut model, Frame::WORLD, wall, height, T)
            .unwrap()
            .shape;
        assert_eq!(trim_every_face(&mut model, &drum), 3);
        let edges = rims(&model, &drum);
        assert_eq!(edges.len(), 2);
        let built = BlendRequest::new()
            .round(edges, r)
            .build(&mut model, &drum, T)
            .unwrap_or_else(|e| panic!("wall {wall}, height {height}, radius {r}: {e}"));
        assert!(
            ogeom_algo::check(&model, &built.shape, T)
                .unwrap()
                .is_valid()
        );
        let exact = 2.0f64.mul_add(-off_a_rim(wall, r), PI * wall * wall * height);
        let off = (volume(&model, &built.shape) - exact).abs() / exact;
        assert!(
            off < 1e-9,
            "wall {wall}, height {height}, radius {r}: {off:e}"
        );
    }
}

#[test]
fn a_box_on_trimmed_planes_rounds_every_edge() {
    let (size, r) = ((6.0, 4.0, 3.0), 0.5);
    let mut model = Model::new();
    let block = ogeom_algo::make_box(&mut model, Frame::WORLD, size, T)
        .unwrap()
        .shape;
    assert_eq!(trim_every_face(&mut model, &block), 6);
    let edges = explore_unique(&model, &block, ShapeType::Edge).unwrap();
    let built = BlendRequest::new()
        .round(edges, r)
        .build(&mut model, &block, T)
        .unwrap();
    assert!(
        ogeom_algo::check(&model, &built.shape, T)
            .unwrap()
            .is_valid()
    );
    // The ball swept over the box drawn in by its radius (Steiner).
    let (a, b, c) = (size.0 - 2.0 * r, size.1 - 2.0 * r, size.2 - 2.0 * r);
    let exact = a * b * c
        + 2.0 * r * (a * b + b * c + c * a)
        + PI * r * r * (a + b + c)
        + 4.0 / 3.0 * PI * r * r * r;
    let off = (volume(&model, &built.shape) - exact).abs() / exact;
    assert!(off < 1e-9, "{off:e}");
}

#[test]
fn a_bevel_on_a_trimmed_drum_is_the_cone_s() {
    let (wall, height, leg) = (5.0, 3.0, 0.5);
    let mut model = Model::new();
    let drum = ogeom_algo::make_cylinder(&mut model, Frame::WORLD, wall, height, T)
        .unwrap()
        .shape;
    trim_every_face(&mut model, &drum);
    let edges = rims(&model, &drum);
    let built = BlendRequest::new()
        .chamfer(edges, leg)
        .build(&mut model, &drum, T)
        .unwrap();
    // Each bevel turns a right triangle about the axis, its centroid a
    // third of the leg in from the wall.
    let bevel = TAU * (wall - leg / 3.0) * leg * leg / 2.0;
    let exact = 2.0f64.mul_add(-bevel, PI * wall * wall * height);
    let off = (volume(&model, &built.shape) - exact).abs() / exact;
    assert!(off < 1e-9, "{off:e}");
}

/// Two frustums alike, a model each, the second on trimmed surfaces.
fn frustums() -> [(Model, Shape); 2] {
    [false, true].map(|trimmed| {
        let mut model = Model::new();
        let solid = ogeom_algo::make_cone(&mut model, Frame::WORLD, 5.0, 3.0, 4.0, T)
            .unwrap()
            .shape;
        if trimmed {
            trim_every_face(&mut model, &solid);
        }
        (model, solid)
    })
}

#[test]
fn every_reading_of_a_request_reads_past_the_trims() {
    let [(mut bare, plain), (mut model, solid)] = frustums();
    let request = |m: &Model, s: &Shape| BlendRequest::new().round(rims(m, s), 0.4);
    let (own, asked) = (request(&bare, &plain), request(&model, &solid));
    let size = |m: &Model, s: &Shape, r: &BlendRequest| {
        [
            r.seat_reading(m, s, Vary::Scale, 2.0, T).unwrap(),
            r.seat(m, s, Vary::Scale, 2.0, T).unwrap(),
            r.largest(m, s, Vary::Scale, 2.0, T).unwrap(),
        ]
    };
    let read = size(&model, &solid, &asked);
    assert!(read.iter().all(Option::is_some));
    assert_eq!(read, size(&bare, &plain, &own));
    // A reading leaves the solid on its trims.
    assert_eq!(trims(&model, &solid), 3);

    let built = own.build(&mut bare, &plain, T).unwrap().shape;
    let exact = volume(&bare, &built);
    let mut copy = model.clone();
    let checked = asked.build_checked(&mut copy, &solid, T).unwrap().shape;
    assert!((volume(&copy, &checked) - exact).abs() <= 1e-12 * exact);
    let mut copy = model.clone();
    let (partial, refused) = asked.build_partial(&mut copy, &solid, T).unwrap();
    assert!(refused.is_empty());
    assert!((volume(&copy, &partial.shape) - exact).abs() <= 1e-12 * exact);
    // The rounds are traced from the edges asked.
    let whole = asked.build(&mut model, &solid, T).unwrap();
    for rim in rims(&model, &solid) {
        assert_eq!(whole.history.generated(&rim).len(), 1);
    }
}

#[test]
fn a_refused_blend_leaves_the_model_as_it_stood() {
    let [(mut bare, plain), (mut model, solid)] = frustums();
    let request = |m: &Model, s: &Shape| BlendRequest::new().round(rims(m, s), 30.0);
    let (own, asked) = (request(&bare, &plain), request(&model, &solid));
    let nodes = model.node_count();
    let refusal = asked.build_checked(&mut model, &solid, T).unwrap_err();
    let expected = own.build_checked(&mut bare, &plain, T).unwrap_err();
    assert_eq!(refusal.error.to_string(), expected.error.to_string());
    assert!(!refusal.edges.is_empty());
    assert_eq!(refusal.edges, expected.edges);
    assert!(asked.build(&mut model, &solid, T).is_err());
    assert_eq!(trims(&model, &solid), 3);
    assert_eq!(model.node_count(), nodes);
}
