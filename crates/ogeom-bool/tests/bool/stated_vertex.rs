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

/// A 10 mm cube whose corner (10, 10, 10) is a vertex of `radius`, the
/// three edges on it stopping `shorts` short of it, each edge as loose.
fn loose_corner(model: &mut Model, shorts: [f64; 3], radius: f64) -> (Shape, Point) {
    let cube = ogeom_algo::make_box(model, Frame::WORLD, (10.0, 10.0, 10.0), T)
        .unwrap()
        .shape;
    let corner = Point::new(10.0, 10.0, 10.0);
    let (v, _) = vertex_near(model, &cube, corner);
    model.widen(&v, Tolerance::new(radius).unwrap()).unwrap();
    let edges: Vec<Shape> = explore_unique(model, &cube, ShapeType::Edge)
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
        let short = shorts[k];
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

    (cube, corner)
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
    let radius = 5e-3;
    let (cube, corner) = loose_corner(&mut model, [1e-3, 2e-3, 3e-3], radius);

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

#[test]
fn two_operands_corners_whose_balls_overlap_but_hold_neither_stay_two() {
    // A 10 mm cube, and the same cube raised by `dz`, every vertex of both
    // of radius 1e-5. Raised 1.5e-5, each corner's twin stands within
    // the sum of the two radii but beyond either: two tolerant points are
    // one where one holds the other, so the corners are two, as they are
    // raised 1.5e-3. Each boolean builds what it builds there: the same
    // vertices, and the volume of the slab or the boxes exactly. Welded
    // into one, the top and bottom corners would leave the cut nothing.
    let mut model = Model::new();
    let raised = |model: &mut Model, dz: f64| {
        let at = Point::new(0.0, 0.0, dz);
        let frame = Frame::new(at, Direction::Z, Direction::X, T).unwrap();
        let solid = ogeom_algo::make_box(model, frame, (10.0, 10.0, 10.0), T)
            .unwrap()
            .shape;
        for v in explore_unique(model, &solid, ShapeType::Vertex).unwrap() {
            model.widen(&v, Tolerance::new(1e-5).unwrap()).unwrap();
        }
        solid
    };
    let vertices =
        |model: &Model, s: &Shape| explore_unique(model, s, ShapeType::Vertex).unwrap().len();
    let volume = |model: &Model, s: &Shape| {
        ogeom_algo::volume_properties(model, s, ogeom_mesh::Deflection::default(), T)
            .unwrap()
            .mass
    };
    for dz in [1.5e-5, 1.5e-3] {
        let a = raised(&mut model, 0.0);
        let b = raised(&mut model, dz);
        let built = [
            (
                "fuse",
                ogeom_bool::fuse(&mut model, &a, &b, T),
                1000.0 + 100.0 * dz,
                16,
            ),
            ("cut", ogeom_bool::cut(&mut model, &a, &b, T), 100.0 * dz, 8),
            (
                "common",
                ogeom_bool::common(&mut model, &a, &b, T),
                1000.0 - 100.0 * dz,
                8,
            ),
        ];
        for (op, result, want, corners) in built {
            let solid = result.unwrap_or_else(|e| panic!("{op}, {dz:e}: {e}")).shape;
            let found = ogeom_algo::check(&model, &solid, T).unwrap();
            assert!(found.is_valid(), "{op}, {dz:e}: {:?}", found.problems);
            assert_eq!(vertices(&model, &solid), corners, "{op}, {dz:e}");
            // Boxes mesh exactly: the volume is a sum of products, to its
            // rounding.
            let got = volume(&model, &solid);
            assert!((got - want).abs() <= 1e-9, "{op}, {dz:e}: {got} for {want}");
        }
    }
}

#[test]
fn a_curve_end_beyond_its_vertex_s_radius_is_still_welded_to_it() {
    // The cube's corner states 5e-3, but one of its edges stops 8e-3 short
    // of it, as a file understating a vertex's radius leaves it: the input
    // is not valid, its edge's pcurve parting from its curve there. The
    // end beyond the radius is still one point with the corner. Each slot
    // cut far from the corner is built, with the cube's vertices and
    // edges, every problem the input's own, and the second cut leaves the
    // corner as wide as the first did, within a confusion. Seeded at the
    // vertex alone, that end would be in no junction, a vertex of its own
    // with a gap to the corner.
    let mut model = Model::new();
    let (cube, corner) = loose_corner(&mut model, [1e-3, 2e-3, 8e-3], 5e-3);
    let mut widths = Vec::new();
    let pristine = ogeom_algo::make_box(&mut model, Frame::WORLD, (10.0, 10.0, 10.0), T)
        .unwrap()
        .shape;
    let count = |model: &Model, s: &Shape, kind| explore_unique(model, s, kind).unwrap().len();
    for (i, (solid, clean)) in slotted(&mut model, &cube)
        .iter()
        .zip(&slotted(&mut model, &pristine))
        .enumerate()
    {
        for kind in [ShapeType::Vertex, ShapeType::Edge] {
            assert_eq!(
                count(&model, solid, kind),
                count(&model, clean, kind),
                "cut {i}"
            );
        }
        let found = ogeom_algo::check(&model, solid, T).unwrap();
        for p in &found.problems {
            assert!(
                p.what.contains("has a pcurve that leaves its curve"),
                "cut {i}: {p:?}"
            );
        }
        widths.push(tolerance_of(&model, &vertex_near(&model, solid, corner).0));
    }
    assert!(widths[1] <= widths[0] + T.confusion() * 1.5, "{widths:?}");
}
