//! A loose vertex the curves ending on it stop either side of.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_core::{Tolerance, Tolerances};
use ogeom_geom::Curve3d as _;
use ogeom_math::{Direction, Frame, Point};
use ogeom_topo::{EdgeRepr, Model, NodeData, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// The vertex of `solid` nearest `at`, and how far it stands from it.
fn vertex_near(model: &Model, solid: &Shape, at: Point) -> (Shape, f64) {
    explore_unique(model, solid, ShapeType::Vertex)
        .unwrap()
        .into_iter()
        .map(|v| {
            let d = model
                .node(&v)
                .unwrap()
                .data()
                .as_vertex()
                .unwrap()
                .point
                .distance(at);
            (v, d)
        })
        .min_by(|x, y| x.1.total_cmp(&y.1))
        .unwrap()
}

fn tolerance_of(model: &Model, v: &Shape) -> f64 {
    model
        .node(v)
        .unwrap()
        .data()
        .as_vertex()
        .unwrap()
        .tolerance
        .get()
}

/// A slot 1 wide and 1 deep across the top along the line x + y = `c`,
/// running out through the two sides it meets.
fn slot(model: &mut Model, c: f64) -> Shape {
    let half = core::f64::consts::FRAC_1_SQRT_2;
    let (along, across) = ((half, -half), (half, half));
    let origin = Point::new(
        c / 2.0 - 8.0 * along.0 - 0.5 * across.0,
        c / 2.0 - 8.0 * along.1 - 0.5 * across.1,
        9.0,
    );
    let x = Direction::new(ogeom_math::Vector::new(along.0, along.1, 0.0), T).unwrap();
    let frame = Frame::new(origin, Direction::Z, x, T).unwrap();
    ogeom_algo::make_box(model, frame, (16.0, 1.0, 2.0), T)
        .unwrap()
        .shape
}

/// Two slots cut in turn from `solid`, with the solid after each.
fn slotted(model: &mut Model, solid: &Shape) -> Vec<Shape> {
    let mut solid = solid.clone();
    let mut each = Vec::new();
    for c in [10.0, 12.0] {
        let tool = slot(model, c);
        solid = ogeom_bool::cut(model, &solid, &tool, T).unwrap().shape;
        each.push(solid.clone());
    }
    each
}

#[test]
fn a_loose_vertex_keeps_its_radius_through_booleans_far_from_it() {
    // A 10 mm cube whose corner (10, 10, 10) is a vertex of radius 5e-3,
    // the three edges on it stopping 1e-3, 2e-3 and 3e-3 short of it, each
    // within its radius, as a file's curves stop round a loose vertex. Two
    // slots are cut in turn across the top, through the two sides at the
    // corner, both well clear of it, so no face at the corner is set
    // aside. The corner states its radius and where it stands; each
    // boolean must keep both, not take the curves' ends for three
    // junctions merged into a ball about their centroid, wider than the
    // vertex and a little wider again on every boolean.
    let mut model = Model::new();
    let cube = ogeom_algo::make_box(&mut model, Frame::WORLD, (10.0, 10.0, 10.0), T)
        .unwrap()
        .shape;
    let corner = Point::new(10.0, 10.0, 10.0);
    let (v, _) = vertex_near(&model, &cube, corner);
    let radius = 5e-3;
    model.widen(&v, Tolerance::new(radius).unwrap()).unwrap();
    let edges: Vec<Shape> = explore_unique(&model, &cube, ShapeType::Edge)
        .unwrap()
        .into_iter()
        .filter(|e| {
            model
                .children_of(e)
                .unwrap()
                .iter()
                .any(|w| w.node() == v.node())
        })
        .collect();
    assert_eq!(edges.len(), 3);
    for (k, e) in edges.iter().enumerate() {
        #[allow(clippy::cast_precision_loss)]
        let short = 1e-3 * (k + 1) as f64;
        let NodeData::Edge(data) = model.node(e).unwrap().data().clone() else {
            panic!("an edge");
        };
        let mut data = data;
        for repr in &mut data.representations {
            if let EdgeRepr::Curve3d { curve, range, .. } = repr {
                let c = model.geometry().curve(*curve).unwrap();
                let (p, q) = (
                    c.point_at(range.0, T).unwrap(),
                    c.point_at(range.1, T).unwrap(),
                );
                let per = (range.1 - range.0) / p.distance(q);
                if q.distance(corner) < p.distance(corner) {
                    range.1 -= short * per;
                } else {
                    range.0 += short * per;
                }
            }
        }
        if let NodeData::Edge(slot) = model.node_mut(e).unwrap().data_mut() {
            *slot = data;
        }
        model.widen(e, Tolerance::new(radius).unwrap()).unwrap();
    }

    let pristine = ogeom_algo::make_box(&mut model, Frame::WORLD, (10.0, 10.0, 10.0), T)
        .unwrap()
        .shape;
    let reference = slotted(&mut model, &pristine);
    let volume = |model: &Model, s: &Shape| {
        ogeom_algo::volume_properties(model, s, ogeom_mesh::Deflection::default(), T)
            .unwrap()
            .mass
    };
    for (i, (solid, clean)) in slotted(&mut model, &cube)
        .iter()
        .zip(&reference)
        .enumerate()
    {
        let found = ogeom_algo::check(&model, solid, T).unwrap();
        assert!(found.is_valid(), "cut {i}: {:?}", found.problems);
        let (w, off) = vertex_near(&model, solid, corner);
        let tolerance = tolerance_of(&model, &w);
        assert!(off <= radius, "cut {i}: the corner moved {off:.3e}");
        // A boolean widens a stated vertex by one confusion, as it does one
        // its curves meet exactly: one per cut so far, and half a confusion
        // for the rounding of the sums. Grown as a merged ball, the corner
        // stands thousands of confusions wider.
        #[allow(clippy::cast_precision_loss, reason = "a cut count")]
        let grown = radius + (i as f64 + 1.5) * T.confusion();
        assert!(
            tolerance <= grown,
            "cut {i}: the corner grew to {tolerance:.4e} from {radius:.0e}"
        );
        let (got, want) = (volume(&model, solid), volume(&model, clean));
        // The two solids are meshed apart, at the default deflection: they
        // differ by 2e-8 of the volume. A slot lost moves it by about a
        // hundredth.
        assert!(
            (got - want).abs() <= 1e-6 * want,
            "cut {i}: {got} for {want}"
        );
    }
}
