//! Two-rail solids against the area law of parallel sections.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_algo::sweep::roles;
use ogeom_algo::{check, edge_vertices, make_edge, make_polygon, volume_as_flagged};
use ogeom_algo::{make_edge_between, make_vertex, make_wire};
use ogeom_core::Tolerances;
use ogeom_geom::{BSplineCurve, CircleCurve, Curve, Curve3d as _, LineCurve, Surface as _};
use ogeom_math::{Circle, Frame, KnotVector, Point, Vector, Weighted};
use ogeom_offset::make_sweep_two_rails_solid;
use ogeom_topo::{Model, Shape, ShapeType};

const T: Tolerances = Tolerances::millimetres();

fn edge(model: &mut Model, curve: Curve) -> Shape {
    let range = curve.domain();
    make_edge(model, curve, range, T).unwrap().shape
}

fn rectangle(model: &mut Model) -> Shape {
    let corners = [
        Point::ORIGIN,
        Point::new(2.0, 0.0, 0.0),
        Point::new(2.0, 1.0, 0.0),
        Point::new(0.0, 1.0, 0.0),
    ];
    make_polygon(model, &corners, true, T).unwrap().shape
}

fn quadratic(model: &mut Model, points: [Point; 3], weight: f64) -> Shape {
    let knots = KnotVector::clamped_uniform(2, 3).unwrap();
    let poles = points
        .into_iter()
        .zip([1.0, weight, 1.0])
        .map(|(p, w)| Weighted::new(p, w, T).unwrap())
        .collect();
    edge(model, BSplineCurve::rational(knots, poles).unwrap().into())
}

fn assert_volume(model: &Model, shape: &Shape, expected: f64, quadrature: f64) {
    assert_volume_in(model, shape, expected, quadrature, T);
}

fn assert_volume_in(model: &Model, shape: &Shape, expected: f64, quadrature: f64, tol: Tolerances) {
    let diagnosis = check(model, shape, tol).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
    let measured = volume_as_flagged(model, shape, Default::default(), None, tol).unwrap();
    assert_eq!(measured.deflection, 0.0, "measure the charts, not a mesh");
    // Beyond the span rule's truncation, allow one part in a trillion
    // for summing the wall fluxes and the caps' adaptive chart integrals.
    assert!(
        (measured.mass - expected).abs() < quadrature + 1e-12 * expected,
        "{} vs {expected}",
        measured.mass
    );
}

#[test]
fn a_parabolic_rail_turns_and_scales_the_rectangle_at_every_height() {
    let mut model = Model::new();
    let profile = rectangle(&mut model);
    // Bare wires and vertices have no primitive identities. Give both
    // real source IDs to distinguish missing provenance from empty input.
    let sources = model.ordered_children_of(&profile).unwrap();
    for side in &sources {
        let (v, _) = edge_vertices(&model, side).unwrap().unwrap();
        model
            .set_derived(&v, std::slice::from_ref(side), ogeom_core::Role::SOLE)
            .unwrap();
    }
    model
        .set_derived(&profile, &sources, ogeom_core::Role::OUTER)
        .unwrap();
    let start = Point::new(2.0, 0.0, 0.0);
    // The first rail is stored backwards and has a different degree.
    let line = LineCurve::segment(Point::new(0.0, 0.0, 6.0), Point::ORIGIN, T).unwrap();
    let a = edge(&mut model, line.into()).reversed();
    let b = quadratic(
        &mut model,
        [start, Point::new(2.0, 1.0, 3.0), Point::new(4.0, 2.0, 6.0)],
        1.0,
    );
    let built = make_sweep_two_rails_solid(&mut model, &profile, &a, &b, T).unwrap();
    // At z=6v the long side is (2+2v², 2v). Area is half its squared
    // length, so volume is 12 times the integral of 1+3v²+v⁴ from 0 to 1.
    assert_volume(&model, &built.shape, 12.0 * (2.0 + 0.2), 0.0);

    let derived = |image: &Shape, source: &Shape, role| {
        let p = model.provenance_of(image).unwrap();
        assert_eq!(p.role(), Some(role));
        assert_eq!(p.inputs(), &[model.identity_of(source).unwrap()]);
    };
    for source in [&profile, &a, &b] {
        assert!(
            built
                .history
                .generated(source)
                .iter()
                .any(|s| s.is_same(&built.shape))
        );
    }
    let caps = built.history.generated(&profile);
    for (role, height) in [(roles::SWEEP_BOTTOM, 0.0), (roles::SWEEP_TOP, 6.0)] {
        let cap = caps
            .iter()
            .find(|s| model.provenance_of(s).and_then(|p| p.role()) == Some(role))
            .unwrap();
        derived(cap, &profile, role);
        let id = model.node(cap).unwrap().data().as_face().unwrap().surface;
        let ogeom_geom::SurfaceGeometry::Plane(plane) = model.geometry().surface(id).unwrap()
        else {
            panic!("a planar cap")
        };
        // Both origins are binary-exact rail endpoints.
        assert_eq!(plane.point_at(0.0, 0.0, T).unwrap().z, height);
    }
    for edge in model.ordered_children_of(&profile).unwrap() {
        let images = built.history.generated(&edge);
        assert_eq!(
            images
                .iter()
                .filter(|s| model.kind_of(s).unwrap() == ShapeType::Edge)
                .count(),
            2
        );
        let wall = images
            .iter()
            .find(|s| model.kind_of(s).unwrap() == ShapeType::Face)
            .unwrap();
        derived(wall, &edge, roles::SWEEP_SIDE);
        let (vertex, _) = edge_vertices(&model, &edge).unwrap().unwrap();
        let [path] = built.history.generated(&vertex) else {
            panic!("one path per vertex")
        };
        derived(path, &vertex, roles::SWEEP_RAIL);
    }
    let base = &model.ordered_children_of(&profile).unwrap()[0];
    let wall = built
        .history
        .generated(base)
        .iter()
        .find(|s| model.kind_of(s).unwrap() == ShapeType::Face)
        .unwrap();
    let id = model.node(wall).unwrap().data().as_face().unwrap().surface;
    let surface = model.geometry().surface(id).unwrap();
    // On the wall (2u(1+v²),2uv,6v) at u=1/3, v=1/2, the tangent cross
    // product is (6,-15,1). Allow only rounding in the quadratic and unit normal.
    let p = surface.point_at(1.0 / 3.0, 0.5, T).unwrap();
    let n = surface.normal_at(1.0 / 3.0, 0.5, T).unwrap().vector();
    assert!(
        p.distance(Point::new(5.0 / 6.0, 1.0 / 3.0, 3.0)) < 1e-13,
        "{p:?}"
    );
    assert!((n - Vector::new(6.0, -15.0, 1.0).normalized(T).unwrap()).magnitude() < 1e-13);
    let (left, right) = edge_vertices(&model, base).unwrap().unwrap();
    for (rail, vertex) in [(&a, &left), (&b, &right)] {
        let [path] = built.history.generated(vertex) else {
            panic!("one path per corner")
        };
        assert!(
            built
                .history
                .generated(rail)
                .iter()
                .any(|s| s.is_same(path))
        );
    }
}

#[test]
fn rational_rails_carry_a_circular_seam_down_a_cone() {
    let mut model = Model::new();
    let circle = Circle::new(Frame::WORLD, 1.0, T).unwrap();
    let rim = edge(&mut model, CircleCurve::new(circle).into());
    let centre = quadratic(
        &mut model,
        [
            Point::ORIGIN,
            Point::new(0.0, 0.0, -2.0),
            Point::new(0.0, 0.0, -4.0),
        ],
        2.0,
    );
    let side = quadratic(
        &mut model,
        [
            Point::new(1.0, 0.0, 0.0),
            Point::new(1.5, 0.0, -2.0),
            Point::new(2.0, 0.0, -4.0),
        ],
        2.0,
    );
    let solid = make_sweep_two_rails_solid(&mut model, &rim, &side, &centre, T).unwrap();
    // Both rails run at the same nonuniform pace. Radius = 1 - z/4, so
    // the frustum has radii 1 and 2 regardless of their common weight.
    let expected = 28.0 * core::f64::consts::PI / 3.0;
    // For x=2v-1 the height fraction is 1/2+x/(3-x²). The even part of
    // the wall flux after the circular integral is 4π times its derivative.
    // The ten-point Gauss rule on this one rational span misses that
    // derivative's integral by <3.2e-9: expand Σ(2k+1)x^(2k)/3^(k+1),
    // integrate each monomial less its remainder modulo Legendre P10
    // through k=31 (3.186e-9 in sum), bound the tail by its geometric sum.
    assert_volume(
        &model,
        &solid.shape,
        expected,
        4.0 * core::f64::consts::PI * 3.2e-9,
    );
    let wall = solid
        .history
        .generated(&rim)
        .iter()
        .find(|s| {
            model
                .node(s)
                .and_then(|n| n.data().as_face())
                .is_some_and(|f| {
                    matches!(
                        model.geometry().surface(f.surface),
                        Some(ogeom_geom::SurfaceGeometry::BSpline(_))
                    )
                })
        })
        .unwrap();
    let id = model.node(wall).unwrap().data().as_face().unwrap().surface;
    let surface = model.geometry().surface(id).unwrap();
    // At v=1/4 the height fraction is 7/22. Only evaluation and unit
    // normalization round the seam point and the outward cone gradient.
    let p = surface.point_at(0.0, 0.25, T).unwrap();
    let n = surface.normal_at(0.0, 0.25, T).unwrap().vector();
    assert!(p.distance(Point::new(29.0 / 22.0, 0.0, -14.0 / 11.0)) < 1e-13);
    assert_eq!(wall.orientation(), ogeom_topo::Orientation::Reversed);
    assert!((-n - Vector::new(4.0, 0.0, 1.0).normalized(T).unwrap()).magnitude() < 1e-13);

    // Inserting a knot in just one rail changes neither the geometry nor
    // the pace. Two half-span rules resolve the same integral to roundoff.
    let (Curve::BSpline(curve), _) = ogeom_algo::placed_edge_curve(&model, &side, T)
        .unwrap()
        .unwrap()
    else {
        panic!("a spline rail")
    };
    let refined = edge(
        &mut model,
        curve.with_knot_inserted(0.5, 1, T).unwrap().into(),
    );
    let split = make_sweep_two_rails_solid(&mut model, &rim, &refined, &centre, T).unwrap();
    assert_volume(&model, &split.shape, expected, 0.0);
}

#[test]
fn incompatible_rail_interiors_are_refused_even_with_matching_end_planes() {
    let mut model = Model::new();
    let profile = rectangle(&mut model);
    let start = Point::new(2.0, 0.0, 0.0);
    let end = Point::new(2.0, 0.0, 6.0);
    for (height, middle, weight, reason) in [
        // Width 2(1-3v)^2 vanishes at 1/3, not at a dyadic station.
        (3.0, Point::new(-4.0, 0.0, 3.0), 1.0, "positive width"),
        (
            3.0,
            Point::new(2.0, 0.0, 3.5),
            1.0,
            "parallel section plane",
        ),
        (-1.0, Point::new(2.0, 0.0, -1.0), 1.0, "advance strictly"),
        (3.0, Point::new(2.0, 0.0, 3.0), 2.0, "equal spline weights"),
    ] {
        let a = quadratic(
            &mut model,
            [
                Point::ORIGIN,
                Point::new(0.0, 0.0, height),
                Point::new(0.0, 0.0, 6.0),
            ],
            1.0,
        );
        let last = if middle.x < 0.0 {
            Point::new(8.0, 0.0, 6.0)
        } else {
            end
        };
        let b = quadratic(&mut model, [start, middle, last], weight);
        let error = make_sweep_two_rails_solid(&mut model, &profile, &a, &b, T).unwrap_err();
        assert!(error.to_string().contains(reason), "{error}");
    }
}

#[test]
fn a_crossed_loop_cannot_bound_a_two_rail_solid() {
    let mut model = Model::new();
    let corners = [
        Point::ORIGIN,
        Point::new(2.0, 1.0, 0.0),
        Point::new(0.0, 1.0, 0.0),
        Point::new(2.0, 0.0, 0.0),
    ];
    let profile = make_polygon(&mut model, &corners, true, T).unwrap().shape;
    let mut vertical = |p: Point| {
        edge(
            &mut model,
            LineCurve::segment(p, p + Vector::Z, T).unwrap().into(),
        )
    };
    let (a, b) = (vertical(corners[0]), vertical(corners[3]));
    let error = make_sweep_two_rails_solid(&mut model, &profile, &a, &b, T).unwrap_err();
    assert!(
        error.to_string().contains("two-rail skin crosses itself"),
        "{error}"
    );
}

fn line(model: &mut Model, a: Point, b: Point) -> Shape {
    edge(model, LineCurve::segment(a, b, T).unwrap().into())
}

fn verticals(model: &mut Model) -> [Shape; 2] {
    [Point::ORIGIN, Point::new(1.0, 0.0, 0.0)].map(|p| line(model, p, p + Vector::Z))
}

fn refused(model: &mut Model, profile: &Shape, a: &Shape, b: &Shape, why: &str) {
    let err = make_sweep_two_rails_solid(model, profile, a, b, T).unwrap_err();
    assert!(err.to_string().contains(why), "expected {why}: {err}");
}

fn wire(
    model: &mut Model,
    corners: &[Point],
    side: impl Fn(usize, Point, Point) -> Curve,
) -> Shape {
    let vertices: Vec<_> = corners
        .iter()
        .map(|&p| make_vertex(model, p).shape)
        .collect();
    let mut edges = Vec::with_capacity(corners.len());
    for i in 0..corners.len() {
        let j = (i + 1) % corners.len();
        let curve = side(i, corners[i], corners[j]);
        let domain = curve.domain();
        edges.push(
            make_edge_between(model, curve, domain, &vertices[i], &vertices[j], T)
                .unwrap()
                .shape,
        );
    }
    make_wire(model, &edges, T).unwrap().shape
}

#[test]
fn clockwise_notch_inside_coordinate_roundoff_is_not_a_support() {
    let mut m = Model::new();
    let corners = [
        Point::ORIGIN,
        Point::new(2e-5, 0.0, 0.0),
        Point::new(2e-5, 1.0, 0.0),
        Point::new(6.5e6, 1.0, 0.0),
        Point::new(2e-7, -9e-8, 0.0),
    ];
    // Store both endpoints exactly: evaluating a long line from its far
    // end would introduce a separate gap at the notch.
    let profile = wire(&mut m, &corners, |_, a, b| {
        rational(
            KnotVector::clamped_uniform(1, 2).unwrap(),
            &[(a, 1.), (b, 1.)],
        )
    });
    let [a, b] = verticals(&mut m);
    // The last vertex projects inside the first side, only 9e-8 away.
    refused(&mut m, &profile, &a, &b, "vertex approaches another edge");
}

#[test]
fn clockwise_bowed_sides_need_no_supporting_start_tangent() {
    let mut m = Model::new();
    let o = Point::ORIGIN;
    let corners = [o, o + Vector::Y, o + Vector::Y + Vector::X, o + Vector::X];
    let profile = wire(&mut m, &corners, |_, p, q| {
        // Every tangent cuts the square. The Bezier middle pole is 1/5
        // of a side in from the chord, to the right of this clockwise walk.
        let d = q - p;
        let middle = p + d * 0.5 + d.cross(Vector::Z) * 0.2;
        rational(
            KnotVector::clamped_uniform(2, 3).unwrap(),
            &[(p, 1.), (middle, 1.), (q, 1.)],
        )
    });
    let [a, b] = verticals(&mut m);
    let built = make_sweep_two_rails_solid(&mut m, &profile, &a, &b, T).unwrap();
    // Unit rise, four cutouts of area integral 2t(1-t)/5 = 1/15 each.
    assert_volume(&m, &built.shape, 11. / 15., 0.);
}

#[test]
fn scaling_a_vertex_gap_cannot_part_the_wall_columns() {
    let mut m = Model::new();
    let p = Point::new(5e5, 0.0, 0.0);
    let corners = [
        p,
        p + Vector::X * 10.0,
        p + Vector::new(10.0, 10.0, 0.0),
        p + Vector::Y * 10.0,
    ];
    let profile = wire(&mut m, &corners, |i, a, b| {
        let gap = Vector::X * 4.5e-8;
        let start = if i == 2 { a + gap } else { a };
        let end = if i == 1 { b - gap } else { b };
        LineCurve::segment(start, end, T).unwrap().into()
    });
    let a = quadratic(&mut m, [p, p + Vector::Z, p + Vector::Z * 2.0], 1.0);
    // The middle control chord triples the gap; both cap chords leave it alone.
    let q = p + Vector::X;
    let b = quadratic(
        &mut m,
        [q, p + Vector::new(3.0, 0.0, 1.0), q + Vector::Z * 2.0],
        1.0,
    );
    refused(&mut m, &profile, &a, &b, "walls part at a joint");
}

#[test]
fn a_resolved_rail_gap_does_not_guarantee_resolved_top_edges() {
    let mut m = Model::new();
    let o = Point::ORIGIN;
    let a = line(&mut m, o, Point::new(0., 0., 1000.));
    let b = line(&mut m, o + Vector::X * 10.0, Point::new(1e-6, 0.0, 1000.));
    // Scale 1e-7 leaves chords of 1e-10 and 2e-14 at the top.
    for side in [1e-3, 2e-7] {
        let profile = make_polygon(
            &mut m,
            &[o, o + Vector::X * side, o + Vector::Y * side],
            true,
            T,
        )
        .unwrap()
        .shape;
        refused(&mut m, &profile, &a, &b, "profile collapses");
    }
}

fn rational(knots: KnotVector, points: &[(Point, f64)]) -> Curve {
    let poles = points
        .iter()
        .map(|&(p, w)| Weighted::new(p, w, T).unwrap())
        .collect();
    BSplineCurve::rational(knots, poles).unwrap().into()
}

fn spline(model: &mut Model, knots: KnotVector, points: &[(Point, f64)]) -> Shape {
    edge(model, rational(knots, points))
}

fn broken_line(model: &mut Model, x: f64, knot: f64, heights: [f64; 3]) -> Shape {
    spline(
        model,
        KnotVector::new(vec![0., 0., knot, 1., 1.], 1).unwrap(),
        &heights.map(|z| (Point::new(x, 0., z), 1.)),
    )
}

#[test]
fn reversal_roundoff_is_not_a_distinct_knot() {
    let mut m = Model::new();
    let profile = rectangle(&mut m);
    let a = broken_line(&mut m, 0., 0.3, [0., 1., 2.]);
    let b = broken_line(&mut m, 1., 0.7, [2., 1., 0.]).reversed();
    let built = make_sweep_two_rails_solid(&mut m, &profile, &a, &b, T).unwrap();
    assert_volume(&m, &built.shape, 4., 0.);
    // This gap is below the sheet matcher's threshold but hundreds of ulps.
    let near = broken_line(&mut m, 1., 0.3 + 5e-13, [0., 1., 2.]);
    refused(&mut m, &profile, &a, &near, "too close to match");
}

#[test]
fn proportional_rail_weights_have_the_same_pace() {
    let mut m = Model::new();
    let profile = rectangle(&mut m);
    // 49 times its rounded reciprocal is one ulp below one.
    let [a, b] = [(0., 1.), (1., 49.)].map(|(x, w)| {
        spline(
            &mut m,
            KnotVector::clamped_uniform(2, 3).unwrap(),
            &[(0., w), (1., w * 1.1), (2., w)].map(|(z, weight)| (Point::new(x, 0., z), weight)),
        )
    });
    let built = make_sweep_two_rails_solid(&mut m, &profile, &a, &b, T).unwrap();
    // Uniform section area 2, height 2 regardless of parameter speed.
    assert_volume(&m, &built.shape, 4., 0.);
}

#[test]
fn profile_and_rail_admission_names_the_failed_condition() {
    let mut m = Model::new();
    let profile = rectangle(&mut m);
    let [a, b] = verticals(&mut m);
    refused(&mut m, &a, &a, &b, "closed profile");
    refused(&mut m, &profile, &profile, &b, "one open edge");
    let o = Point::ORIGIN;
    let multi = make_polygon(&mut m, &[o, o + Vector::Z, o + Vector::Z * 2.], false, T)
        .unwrap()
        .shape;
    refused(&mut m, &profile, &multi, &b, "one open edge");
    let free = spline(
        &mut m,
        KnotVector::new(vec![-1., 0., 1., 2.], 1).unwrap(),
        &[(o, 1.), (o + Vector::Z, 1.)],
    );
    refused(&mut m, &profile, &free, &b, "clamped splines");
    let flat = make_polygon(&mut m, &[o, o + Vector::X, o + Vector::X * 2.], true, T)
        .unwrap()
        .shape;
    refused(&mut m, &flat, &a, &b, "no width");
    let skew = make_polygon(
        &mut m,
        &[o, o + Vector::X, o + Vector::Y, o + Vector::Z],
        true,
        T,
    )
    .unwrap()
    .shape;
    refused(&mut m, &skew, &a, &b, "not planar");
    let above = line(&mut m, o + Vector::Z, o + Vector::Z * 2.);
    refused(&mut m, &profile, &above, &b, "start in the profile plane");
    let far = line(&mut m, o + Vector::X * 1e8, o + Vector::X * 1e8 + Vector::Z);
    refused(&mut m, &profile, &a, &far, "lose modelling precision");
}

#[test]
fn a_short_first_chord_does_not_set_the_plane() {
    let mut m = Model::new();
    // z=x+2y. Subtraction on the short side loses more bits in z than x.
    let p = Point::new(1., 1., 3.);
    let q = Point::new(2., 1., 4.);
    let corners = [
        p,
        Point::new(1.0001, 1., 3.0001),
        q,
        Point::new(2., 2., 6.),
        Point::new(1., 2., 5.),
    ];
    let profile = make_polygon(&mut m, &corners, true, T).unwrap().shape;
    let [a, b] = [p, q].map(|r| line(&mut m, r, r + Vector::new(-1., -2., 1.)));
    let built = make_sweep_two_rails_solid(&mut m, &profile, &a, &b, T).unwrap();
    // The area vector and translation are both (-1,-2,1).
    assert_volume(&m, &built.shape, 6., 0.);
}

#[test]
fn start_plane_rounding_includes_the_profile_scale() {
    let mut m = Model::new();
    let p = Point::new(1e4, 0., 1e-11);
    let profile = make_polygon(
        &mut m,
        &[p, p + Vector::X, p + Vector::X + Vector::Y, p + Vector::Y],
        true,
        T,
    )
    .unwrap()
    .shape;
    let [a, b] = verticals(&mut m);
    let built = make_sweep_two_rails_solid(&mut m, &profile, &a, &b, T).unwrap();
    // Unit cube; subtracting fluxes at x=10000 loses four decimal digits.
    assert_volume(&m, &built.shape, 1., 1e-11);
}

#[test]
fn chord_rise_includes_the_profile_scale() {
    let mut m = Model::new();
    let o = Point::ORIGIN;
    let u = Vector::X * 1e5;
    let v = Vector::new(0., 1., 1e-11);
    let profile = make_polygon(&mut m, &[o, o + u, o + u + v, o + v], true, T)
        .unwrap()
        .shape;
    let [a, b] = [o, o + Vector::Y].map(|p| line(&mut m, p, p + Vector::Z));
    let built = make_sweep_two_rails_solid(&mut m, &profile, &a, &b, T).unwrap();
    // The triple product (u × v) · Z is independent of the tilt.
    assert_volume(&m, &built.shape, 1e5, 0.);
}

fn rotated_prism(offset: f64, length: f64) {
    let mut m = Model::new();
    let o = Point::new(1.5, -2.5, 0.75);
    let x = Vector::new(2., 3., 6.) / 7.;
    let y = Vector::new(3., -6., 2.) / 7.;
    let z = Vector::new(6., 2., -3.) / 7.;
    let p = o + x * offset;
    let q = o + x * (offset + length);
    let profile = make_polygon(&mut m, &[p, q, q + y, p + y], true, T)
        .unwrap()
        .shape;
    let [a, b] = [o, o + x].map(|r| line(&mut m, r, r + z));
    let built = make_sweep_two_rails_solid(&mut m, &profile, &a, &b, T).unwrap();
    // Straight rails and sides make every wall bilinear and both caps
    // planar, so the eight corners fix the solid. Each lies within the
    // coordinate rounding of its exact place, and a profile away from
    // the rails also within the confusion its rounded plane is trusted
    // to there: the walls start where the first rail meets that plane.
    let round =
        64. * f64::EPSILON * (offset + length) + if offset > 0. { T.confusion() } else { 0. };
    let corners = [p, q, q + y, p + y].map(|c| [c, c + z]).concat();
    let mut found = 0u8;
    for v in ogeom_topo::explore_unique(&m, &built.shape, ShapeType::Vertex).unwrap() {
        let r = m.node(&v).unwrap().data().as_vertex().unwrap().point;
        let k = corners.iter().position(|c| c.distance(r) <= round);
        found |= 1 << k.unwrap_or_else(|| panic!("{r:?} is no corner"));
    }
    assert_eq!(found, 255);
    // The orthonormal frame gives unit width and rise. The walls are not
    // what limits the measure: it integrates a planar cap whose trim is
    // rotated against the cap's chart in strips that cancel, with O(L²ε)
    // relative rounding, about 3e-9 at this length (an extruded prism
    // with such caps measures off alike). Allow 1e-8 relative; the corners
    // above are the oracle for the shape.
    assert_volume(&m, &built.shape, length, 1e-8 * length);
}

#[test]
fn rotated_slender_profile_at_ten_thousand_to_one() {
    rotated_prism(0., 1e4);
}

#[test]
fn rotated_slender_profile_at_a_hundred_thousand_to_one() {
    rotated_prism(0., 1e5);
}

#[test]
fn rotated_unit_square_ten_thousand_widths_from_rails() {
    rotated_prism(1e4, 1.);
}

#[test]
fn rotated_unit_square_a_hundred_thousand_widths_from_rails_has_too_loose_a_normal() {
    let mut m = Model::new();
    let o = Point::new(1.5, -2.5, 0.75);
    let x = Vector::new(2., 3., 6.) / 7.;
    let y = Vector::new(3., -6., 2.) / 7.;
    let z = Vector::new(6., 2., -3.) / 7.;
    let p = o + x * 1e5;
    let q = p + x;
    let profile = make_polygon(&mut m, &[p, q, q + y, p + y], true, T)
        .unwrap()
        .shape;
    let [a, b] = [o, o + x].map(|r| line(&mut m, r, r + z));
    // Rounding the coordinates of a unit square near 1e5 can tilt its
    // plane by about 1e-11, a confusion at the rails 1e5 away.
    refused(&mut m, &profile, &a, &b, "normal is underdetermined");
}

fn vertical(model: &mut Model, start: Point) -> Shape {
    line(model, start, start + Vector::Z)
}

#[test]
fn far_rail_starts_off_the_profile_plane_cannot_tilt_it() {
    let rectangle = |x0: f64, w: f64| {
        [(0., 0.), (w, 0.), (w, 1.), (0., 1.)].map(|(x, y)| Point::new(x0 + x, y, 0.))
    };
    let x0 = 6.9e6;
    let hexagon = [
        (0., 0.),
        (1.8e-7, 0.05),
        (1.8e-7, 0.95),
        (0., 1.),
        (-1.8e-7, 0.95),
        (-1.8e-7, 0.05),
    ]
    .map(|(x, y)| Point::new(x0 + x, y, 0.));
    let o = Point::ORIGIN;
    let cases: [(&[Point], Point, Point); 7] = [
        (&rectangle(0., 2.5e-7), o, Point::new(6.5e6, 0., 2.6e6)),
        (&rectangle(0., 3e-7), o, Point::new(6.5e6, 0., 2.1e6)),
        (
            &rectangle(x0, 2.5e-7),
            Point::new(x0, 0., 0.),
            Point::new(x0 + 1., 0., 0.4),
        ),
        (
            &rectangle(x0, 3e-7),
            Point::new(x0, 0., 0.),
            Point::new(x0 + 1., 0., 0.32),
        ),
        (
            &hexagon,
            Point::new(x0 - 0.5, 0., -0.3),
            Point::new(x0 + 0.5, 0., 0.3),
        ),
        (&rectangle(0., 1.), o, Point::new(5e6, 0., 0.35)),
        (&rectangle(0., 1e-3), o, Point::new(6e6, 0., 500.)),
    ];
    for (corners, a, b) in cases {
        let mut m = Model::new();
        let profile = make_polygon(&mut m, corners, true, T).unwrap().shape;
        let [a, b] = [a, b].map(|s| vertical(&mut m, s));
        refused(&mut m, &profile, &a, &b, "start in the profile plane");
    }
}

#[test]
fn a_start_within_coordinate_rounding_cannot_shift_a_vertex_past_confusion() {
    let mut m = Model::new();
    let x0 = 6.9e6;
    let r = 9e-8;
    // One pole and the first rail start lie on opposite sides of the
    // plane, each within the rounding of coordinates near 6.9e6.
    let corners = [
        Point::new(x0, 0., 0.),
        Point::new(x0 + 10., 0., 0.),
        Point::new(x0 + 5., 5., -r),
        Point::new(x0, 10., 0.),
    ];
    let profile = make_polygon(&mut m, &corners, true, T).unwrap().shape;
    let a = vertical(&mut m, Point::new(x0 + 1., 1., r));
    let b = vertical(&mut m, Point::new(x0 + 2., 1., 0.));
    refused(&mut m, &profile, &a, &b, "normal is underdetermined");
}

#[test]
fn coplanar_rails_twist_far_across_a_rotated_square() {
    for reach in [1e4, 1e5] {
        let mut m = Model::new();
        let o = Point::new(1.5, -2.5, 0.75);
        let x = Vector::new(2., 3., 6.) / 7.;
        let y = Vector::new(3., -6., 2.) / 7.;
        let z = x.cross(y);
        let corners = [(-1., -1.), (1., -1.), (1., 1.), (-1., 1.)].map(|(s, t)| (s * 0.5, t * 0.5));
        let bottom = corners.map(|(s, t)| o + x * s + y * t);
        let profile = make_polygon(&mut m, &bottom, true, T).unwrap().shape;
        // The chord turns a quarter about z while it narrows to 1/√2
        // halfway and widens back.
        let a = line(&mut m, o - x * reach, o - y * reach + z);
        let b = line(&mut m, o + x * reach, o + y * reach + z);
        let built = make_sweep_two_rails_solid(&mut m, &profile, &a, &b, T).unwrap();
        // The top is the square turned a quarter: x to y, y to -x. Poles
        // placed from the far rails round at their scale.
        let top = corners.map(|(s, t)| o + z + y * s - x * t);
        let round = 64. * f64::EPSILON * reach;
        // The section scales by |(1 - v) x + v y|², so the volume is the
        // integral of (1 - v)² + v² over the unit rise. Bilinear walls
        // stay within `round` of their exact place where their poles do,
        // and the boundary's area is below 8.
        assert_volume(&m, &built.shape, 2. / 3., 8. * round);
        let mut found = 0u8;
        for v in ogeom_topo::explore_unique(&m, &built.shape, ShapeType::Vertex).unwrap() {
            let r = m.node(&v).unwrap().data().as_vertex().unwrap().point;
            let k = bottom
                .iter()
                .chain(&top)
                .position(|c| c.distance(r) <= round);
            found |= 1 << k.unwrap_or_else(|| panic!("{r:?} is no corner"));
        }
        assert_eq!(found, 255);
    }
}

#[test]
fn a_thin_coplanar_rectangle_reaches_a_far_rail() {
    for (w, built) in [(2.5e-7, true), (1.9e-7, false)] {
        let mut m = Model::new();
        let corners = [(0., 0.), (w, 0.), (w, 1.), (0., 1.)].map(|(x, y)| Point::new(x, y, 0.));
        let profile = make_polygon(&mut m, &corners, true, T).unwrap().shape;
        let a = vertical(&mut m, Point::ORIGIN);
        let b = vertical(&mut m, Point::new(6.5e6, 0., 0.));
        if built {
            let solid = make_sweep_two_rails_solid(&mut m, &profile, &a, &b, T).unwrap();
            // A unit rise of a w by 1 rectangle.
            assert_volume(&m, &solid.shape, w, 0.);
        } else {
            // Under half a confusion of volume per unit of boundary area,
            // the solid check refuses any such slab.
            refused(&mut m, &profile, &a, &b, "encloses no volume");
        }
    }
}

#[test]
fn a_small_lens_between_far_rails() {
    use core::f64::consts::FRAC_1_SQRT_2;

    let mut m = Model::new();
    // Two quarter circles of radius 1e-3 on the chord from -c to c.
    let c = 1e-3 * FRAC_1_SQRT_2;
    let ends = [Point::new(-c, 0., 0.), Point::new(c, 0., 0.)];
    let profile = wire(&mut m, &ends, |i, p, q| {
        let apex = if i == 0 { c } else { -c };
        rational(
            KnotVector::clamped_uniform(2, 3).unwrap(),
            &[(p, 1.), (Point::new(0., apex, 0.), FRAC_1_SQRT_2), (q, 1.)],
        )
    });
    let a = vertical(&mut m, Point::new(-1e5, 0., 0.));
    let b = vertical(&mut m, Point::new(1e5, 0., 0.));
    let built = make_sweep_two_rails_solid(&mut m, &profile, &a, &b, T).unwrap();
    let diagnosis = check(&m, &built.shape, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
    // Straight parallel rails translate the lens by the unit rise. Its
    // corners are placed from rails 1e5 away and round at that scale.
    let round = 64. * f64::EPSILON * 1e5;
    let corners = [ends, ends.map(|p| p + Vector::Z)].concat();
    let mut found = 0u8;
    for v in ogeom_topo::explore_unique(&m, &built.shape, ShapeType::Vertex).unwrap() {
        let r = m.node(&v).unwrap().data().as_vertex().unwrap().point;
        let k = corners.iter().position(|c| c.distance(r) <= round);
        found |= 1 << k.unwrap_or_else(|| panic!("{r:?} is no corner"));
    }
    assert_eq!(found, 15);
}

fn annular_sector(inner: f64, end: Vector, area: f64, reach: f64) {
    use core::f64::consts::{FRAC_1_SQRT_2, PI};

    let mut m = Model::new();
    let o = Point::ORIGIN;
    let corners = [
        o + Vector::X * 10.,
        o + end * 10.,
        o + end * inner,
        o + Vector::X * inner,
    ];
    let profile = wire(&mut m, &corners, |i, a, b| {
        if i % 2 == 1 {
            return LineCurve::segment(a, b, T).unwrap().into();
        }
        // Each right angle has its tangent intersection at weight cos(π/4).
        let w = FRAC_1_SQRT_2;
        if end == Vector::Y {
            return rational(
                KnotVector::clamped_uniform(2, 3).unwrap(),
                &[(a, 1.), (a + (b - o), w), (b, 1.)],
            );
        }
        let up = Vector::Y * a.x.abs();
        rational(
            KnotVector::new(vec![0., 0., 0., 0.5, 0.5, 1., 1., 1.], 2).unwrap(),
            &[(a, 1.), (a + up, w), (o + up, 1.), (b + up, w), (b, 1.)],
        )
    });
    let [a, b] = if reach == 0. {
        verticals(&mut m)
    } else {
        [-reach, reach].map(|x| vertical(&mut m, Point::new(x, 0., 0.)))
    };
    let built = make_sweep_two_rails_solid(&mut m, &profile, &a, &b, T).unwrap();
    // Unit rise times θ(100 - r²)/2. The opposing arc fluxes are
    // integrated separately, so apply the chart allowance before subtraction.
    assert_volume(
        &m,
        &built.shape,
        area,
        1e-12 * PI * (100. + inner * inner) / 2.,
    );
}

#[test]
fn thin_quarter_annulus() {
    annular_sector(9., Vector::Y, 19. * core::f64::consts::PI / 4., 0.);
}

#[test]
fn thin_half_annulus() {
    annular_sector(8., -Vector::X, 18. * core::f64::consts::PI, 0.);
}

#[test]
fn thin_quarter_annulus_between_far_rails() {
    annular_sector(9., Vector::Y, 19. * core::f64::consts::PI / 4., 1e5);
}

#[test]
fn unequal_chords_turn_through_an_obtuse_angle() {
    let mut m = Model::new();
    let profile = rectangle(&mut m);
    let a = line(&mut m, Point::ORIGIN, Point::new(0., 0., 12.));
    let b = line(&mut m, Point::new(2., 0., 0.), Point::new(-4., 2., 12.));
    let built = make_sweep_two_rails_solid(&mut m, &profile, &a, &b, T).unwrap();
    // Integrate 24 ((1-3v)^2 + v^2) on the unit interval.
    assert_volume(&m, &built.shape, 32., 0.);
}

#[test]
fn opposite_chords_across_a_double_knot_never_blend() {
    let mut m = Model::new();
    let profile = rectangle(&mut m);
    let [a, b] = [0., 1.].map(|r| {
        spline(
            &mut m,
            KnotVector::new(vec![0., 0., 0., 0.5, 0.5, 1., 1., 1.], 2).unwrap(),
            &[
                (r, 0., 0.),
                (r, 0., 2.),
                (0., r, 4.),
                (-r, 0., 6.),
                (-r, 0., 8.),
            ]
            .map(|(x, y, z)| (Point::new(x, y, z), 1.)),
        )
    });
    let built = make_sweep_two_rails_solid(&mut m, &profile, &a, &b, T).unwrap();
    // Each half has mean squared width integral of (1-t²)² + t⁴ = 11/15.
    assert_volume(&m, &built.shape, 16. * 11. / 15., 0.);
}

#[test]
fn small_tensor_weights_do_not_change_a_prism() {
    let mut m = Model::new();
    let straight = |p: Point, d: Vector| {
        rational(
            KnotVector::clamped_uniform(4, 5).unwrap(),
            &[(0., 1.), (0.25, 1.), (0.5, 2e-4), (0.75, 1.), (1., 1.)].map(|(t, w)| (p + d * t, w)),
        )
    };
    let o = Point::ORIGIN;
    let a = edge(&mut m, straight(o, Vector::Z));
    let b = edge(&mut m, straight(o + Vector::X, Vector::Z));
    let corners = [o, o + Vector::X, o + Vector::X + Vector::Y, o + Vector::Y];
    let profile = wire(&mut m, &corners, |_, p, q| straight(p, q - p));
    let built = make_sweep_two_rails_solid(&mut m, &profile, &a, &b, T).unwrap();
    // All four sides are straight; the two nonuniform parameters leave the
    // unit cube fixed. Its eight corners are the Cartesian binary triples.
    let diagnosis = check(&m, &built.shape, T).unwrap();
    assert!(diagnosis.is_valid(), "{:?}", diagnosis.problems);
    let vertices = ogeom_topo::explore_unique(&m, &built.shape, ShapeType::Vertex).unwrap();
    let mut corners = 0u16;
    for v in vertices {
        let p = m.node(&v).unwrap().data().as_vertex().unwrap().point;
        for k in 0..8 {
            let q = Point::new(f64::from(k & 1), f64::from((k >> 1) & 1), f64::from(k >> 2));
            if p == q {
                corners |= 1 << k;
            }
        }
    }
    assert_eq!(corners, 255);
}

/// An orthonormal frame turned off every axis: `z = x × y`.
fn turned_frame() -> [Vector; 3] {
    let x = Vector::new(2., 3., 6.) / 7.;
    let y = Vector::new(3., -6., 2.) / 7.;
    [x, y, x.cross(y)]
}

#[test]
fn a_slanted_step_cannot_carry_a_loose_normal_into_the_height() {
    let [x, y, z] = turned_frame();
    let o = Point::ORIGIN + (x + y * 0.37 + z * 0.19) * 5e6;
    let w = 1e-6;
    for (slant, rise) in [(4., 1.), (-4., 1.), (10., 10.), (-10., 10.), (0., 1.)] {
        let mut m = Model::new();
        let corners = [o, o + x * w, o + x * w + y, o + y];
        let profile = make_polygon(&mut m, &corners, true, T).unwrap().shape;
        let step = x * slant + z * rise;
        let [a, b] = [o, o + y].map(|p| line(&mut m, p, p + step));
        // Rounding corners near 5e6 tilts the plane of a 1e-6 wide profile
        // by up to about 1e-3 across its width. Along a step reaching
        // `slant` across it, that moves the height by thousands of
        // confusions, which no pole decides. Even upright, that tilt
        // shortens a unit rise by about its square over two, 5e-7.
        refused(&mut m, &profile, &a, &b, "normal is underdetermined");
    }
}

#[test]
fn a_far_slant_cannot_read_a_rounded_tilt_as_volume() {
    let mut m = Model::new();
    let x0 = 3.4e6;
    let p = Point::new(x0, 0., 0.);
    // One corner sits within the coordinate rounding of 3.4e6 above z=0.
    let corners = [
        p,
        Point::new(x0 + 1e-4, 0., 4.8e-8),
        Point::new(x0 + 1e-4, 1., 0.),
        Point::new(x0, 1., 0.),
    ];
    let profile = make_polygon(&mut m, &corners, true, T).unwrap().shape;
    let shift = Vector::new(-600., 0., 1.);
    let [a, b] = [p, p + Vector::Y * 1e-4].map(|s| line(&mut m, s, s + shift));
    // The quad's area vector is (-2.4e-8, 2.4e-12, 1e-4), so the
    // parallelepiped's volume A · shift is 1.144e-4 against 1e-4 for the
    // flat quad. The poles leave that tilt open.
    refused(&mut m, &profile, &a, &b, "normal is underdetermined");
}

/// A `width` by `depth` rectangle in a turned plane at `o`, translated by
/// `step` along two parallel straight rails at its first two corners.
fn turned_slab(o: Point, width: f64, depth: f64, step: Vector) {
    turned_slab_in(o, width, depth, step, T);
}

fn turned_slab_in(o: Point, width: f64, depth: f64, step: Vector, tol: Tolerances) {
    let [x, y, z] = turned_frame();
    let mut m = Model::new();
    let bottom = [o, o + x * width, o + x * width + y * depth, o + y * depth];
    let profile = make_polygon(&mut m, &bottom, true, tol).unwrap().shape;
    let [a, b] = [bottom[0], bottom[1]].map(|p| {
        let segment = LineCurve::segment(p, p + step, tol).unwrap();
        let range = Curve::from(segment).domain();
        make_edge(&mut m, segment.into(), range, tol).unwrap().shape
    });
    let built = make_sweep_two_rails_solid(&mut m, &profile, &a, &b, tol).unwrap();
    // Parallel rails translate every section, so the top corners are the
    // bottom ones moved by `step`, each within its coordinates' rounding.
    let size = (o - Point::ORIGIN).magnitude() + width + depth + step.magnitude();
    let round = 64. * f64::EPSILON * size;
    let corners = bottom.map(|c| [c, c + step]).concat();
    let mut found = 0u8;
    for v in ogeom_topo::explore_unique(&m, &built.shape, ShapeType::Vertex).unwrap() {
        let r = m.node(&v).unwrap().data().as_vertex().unwrap().point;
        let k = corners.iter().position(|c| c.distance(r) <= round);
        found |= 1 << k.unwrap_or_else(|| panic!("{r:?} is no corner"));
    }
    assert_eq!(found, 255);
    // The parallelepiped's volume is its base area times the rise along z.
    let volume = width * depth * step.dot(z);
    // Caps trimmed against their turned chart integrate in strips that
    // cancel, with relative rounding near size² ε (see `rotated_prism`).
    assert_volume_in(
        &m,
        &built.shape,
        volume,
        size * size * f64::EPSILON * volume,
        tol,
    );
}

#[test]
fn millimetre_slabs_sweep_upright_and_slanted_far_from_the_origin() {
    let [x, y, z] = turned_frame();
    let o = Point::new(1200., -800., 450.);
    for step in [
        z * 30.,
        x * 45. + z * 30.,
        y * -60. + z * 30.,
        (x - y) * 90. + z * 15.,
    ] {
        turned_slab(o, 40., 25., step);
    }
}

#[test]
fn a_half_millimetre_sheet_sweeps_at_two_to_one_a_metre_out() {
    let [x, y, z] = turned_frame();
    let o = Point::ORIGIN + (x + y * 0.37 + z * 0.19) * 1000.;
    // The slant runs across the thin side, where the plane is loosest.
    for step in [z * 100., x * 200. + z * 100., x * -200. + z * 100.] {
        turned_slab(o, 0.5, 40., step);
    }
}

/// A degree-one rail through `points`, uniformly knotted.
fn polyline(model: &mut Model, points: &[Point]) -> Shape {
    let poles: Vec<_> = points.iter().map(|&p| (p, 1.)).collect();
    spline(
        model,
        KnotVector::clamped_uniform(1, points.len()).unwrap(),
        &poles,
    )
}

#[test]
fn rails_wandering_out_and_back_cannot_carry_a_loose_normal_into_a_middle_height() {
    let x0 = 3.4e6;
    let mut m = Model::new();
    let p = Point::new(x0, 0., 0.);
    // One corner sits within the coordinate rounding of 3.4e6 above z=0.
    let corners = [
        p,
        Point::new(x0 + 1e-4, 0., 4.5e-8),
        Point::new(x0 + 1e-4, 1e-4, 0.),
        Point::new(x0, 1e-4, 0.),
    ];
    let profile = make_polygon(&mut m, &corners, true, T).unwrap().shape;
    // Fifty steps out along x and fifty back, rising 1e-5 each. The ends
    // share x, so the whole travel fixes its height; the middle row is
    // 2e-3 out along the loose axis, where the tilt is about 4.5e-4.
    let rail = |offset: f64| -> Vec<Point> {
        (0..=100)
            .map(|i: i32| {
                let k = f64::from(i.min(100 - i));
                Point::new(x0 - 4e-5 * k, offset, 1e-5 * f64::from(i))
            })
            .collect()
    };
    let a = polyline(&mut m, &rail(0.));
    let b = polyline(&mut m, &rail(5e-6));
    refused(&mut m, &profile, &a, &b, "normal is underdetermined");
}

#[test]
fn a_rotated_slab_cannot_arch_its_rails_along_the_loose_axis() {
    let [x, y, z] = turned_frame();
    let o = Point::ORIGIN + (x + y * 0.37 + z * 0.19) * 5e6;
    let (w, len) = (1e-3, 10.);
    let mut m = Model::new();
    let corners = [o, o + x * w, o + x * w + y * len, o + y * len];
    let profile = make_polygon(&mut m, &corners, true, T).unwrap().shape;
    let rail = |offset: Vector| -> Vec<Point> {
        (0..=200)
            .map(|i: i32| {
                let k = f64::from(i.min(200 - i));
                o + offset + x * (-6e-3 * k) + z * (0.5 * f64::from(i))
            })
            .collect()
    };
    let a = polyline(&mut m, &rail(Vector::ZERO));
    let b = polyline(&mut m, &rail(y));
    refused(&mut m, &profile, &a, &b, "normal is underdetermined");
}

#[test]
fn scaling_rails_cannot_widen_a_loose_tilt_past_confusion() {
    let x0 = 3.4e6;
    let mut m = Model::new();
    let p = Point::new(x0, 0., 0.);
    let corners = [
        p,
        Point::new(x0 + 0.05, 0., 4.5e-8),
        Point::new(x0 + 0.05, 50., 0.),
        Point::new(x0, 50., 0.),
    ];
    let profile = make_polygon(&mut m, &corners, true, T).unwrap().shape;
    // The chord grows tenfold along the tight axis, which carries the
    // thin side, loose to about 1e-6, out to half a millimetre. Even
    // with the normal read as exact, rounding coordinates near 3.4e6
    // leaves the 0.05 chord's direction open by about 2e-8, which the
    // section scaled to 500 long carries past confusion.
    let a = line(&mut m, p, p + Vector::Z * 20.);
    let b = line(
        &mut m,
        p + Vector::Y * 0.05,
        p + Vector::Y * 0.5 + Vector::Z * 20.,
    );
    refused(&mut m, &profile, &a, &b, "lose modelling precision");
}

#[test]
fn scaling_past_the_modelling_range_is_refused() {
    let mut m = Model::new();
    let s = 1e5;
    let corners = [(0., 0.), (s, 0.), (s, s), (0., s)].map(|(x, y)| Point::new(x, y, 0.));
    let profile = make_polygon(&mut m, &corners, true, T).unwrap().shape;
    // A hundredfold growth carries the far corner to 1.4e7.
    let a = line(&mut m, Point::ORIGIN, Point::new(0., 0., 5e6));
    let b = line(&mut m, Point::new(1e3, 0., 0.), Point::new(1e5, 0., 5e6));
    refused(&mut m, &profile, &a, &b, "lose modelling precision");
}

#[test]
fn a_short_rational_chord_far_out_cannot_lever_its_rounding() {
    let mut m = Model::new();
    let (x0, l) = (5e6, 1000.);
    let corners = [(0., 0.), (l, 0.), (l, l), (0., l)].map(|(x, y)| Point::new(x0 + x, y, 0.));
    let profile = make_polygon(&mut m, &corners, true, T).unwrap().shape;
    // Each middle pole rounds by about 3e-8 at weight 49, a sixth of the
    // 2e-7 chord, and the profile reaches 5e9 chords from it.
    let rail = |m: &mut Model, x: f64| {
        let points = [(0., 1.), (500., 49.), (1000., 1.)].map(|(z, w)| (Point::new(x, 0., z), w));
        spline(m, KnotVector::clamped_uniform(2, 3).unwrap(), &points)
    };
    let a = rail(&mut m, x0);
    let b = rail(&mut m, x0 + 2e-7);
    refused(&mut m, &profile, &a, &b, "lose modelling precision");
}

#[test]
fn a_short_straight_chord_cannot_lever_the_rounding_of_its_far_end() {
    let l = 1000.;
    let c = 2e-7;
    let square = |m: &mut Model, x: Vector, y: Vector| {
        let o = Point::ORIGIN;
        make_polygon(m, &[o, o + x * l, o + (x + y) * l, o + y * l], true, T)
            .unwrap()
            .shape
    };
    // Slanted along x: the far rail ends round at the scale of the slant.
    for slant in [1e6, 1e3] {
        let mut m = Model::new();
        let profile = square(&mut m, Vector::X, Vector::Y);
        let a = line(&mut m, Point::ORIGIN, Point::new(slant, 0., 1000.));
        let b = line(
            &mut m,
            Point::new(c, 0., 0.),
            Point::new(slant + c, 0., 1000.),
        );
        refused(&mut m, &profile, &a, &b, "lose modelling precision");
    }
    // Upright in a turned frame: the tops round at the scale of the rise.
    let [x, y, z] = turned_frame();
    for rise in [1e5, 1e3] {
        let mut m = Model::new();
        let profile = square(&mut m, x, y);
        let a = line(&mut m, Point::ORIGIN, Point::ORIGIN + z * rise);
        let b = line(
            &mut m,
            Point::ORIGIN + x * c,
            Point::ORIGIN + x * c + z * rise,
        );
        refused(&mut m, &profile, &a, &b, "lose modelling precision");
    }
}

/// Knots 0.5 and 0.5 + `span` on one rail, and the first moved by seven
/// ulps on the other: the two match, but moving the knot past the short
/// span beside it moves the pole jump across that span with it.
fn snapped_knots(span: f64) -> [KnotVector; 2] {
    let moved = 0.5 + 7. * f64::EPSILON / 2.;
    [0.5, moved].map(|k| KnotVector::new(vec![0., 0., k, 0.5 + span, 1., 1.], 1).unwrap())
}

#[test]
fn matching_rail_knots_beside_a_short_span_cannot_hide_a_height_step() {
    let mut m = Model::new();
    let l = 1000.;
    let corners = [(0., 0.), (l, 0.), (l, l), (0., l)].map(|(x, y)| Point::new(x, y, 0.));
    let profile = make_polygon(&mut m, &corners, true, T).unwrap().shape;
    let [ka, kb] = snapped_knots(2e-12);
    let poles = |x: f64| [0., 10., 110., 120.].map(|z| (Point::new(x, 0., z), 1.));
    let a = spline(&mut m, ka, &poles(0.));
    let b = spline(&mut m, kb, &poles(l));
    refused(&mut m, &profile, &a, &b, "moves a rail past confusion");
}

#[test]
fn matching_loft_section_knots_beside_a_short_span_is_refused() {
    let mut m = Model::new();
    let [ka, kb] = snapped_knots(2e-12);
    // The sections jump by 100 along y across the short span.
    let section = |m: &mut Model, knots: KnotVector, z: f64| {
        let poles =
            [(0., 0.), (10., 0.), (10., 100.), (20., 100.)].map(|(x, y)| (Point::new(x, y, z), 1.));
        spline(m, knots, &poles)
    };
    let low = section(&mut m, ka, 0.);
    let high = section(&mut m, kb, 10.);
    let err =
        ogeom_offset::make_loft_surface(&mut m, &[low, high], false, &[], true, T).unwrap_err();
    assert!(
        err.to_string().contains("moves a section past confusion"),
        "{err}"
    );
}

/// The realistic parts: a `width` by `depth` rectangle in a turned plane,
/// slanted 75° across its width over a rise of `height`.
fn slanted_part(o: Point, width: f64, depth: f64, height: f64, tol: Tolerances) {
    let [x, _, z] = turned_frame();
    let slant = height * 75f64.to_radians().tan();
    turned_slab_in(o, width, depth, x * slant + z * height, tol);
}

#[test]
fn millimetre_parts_sweep_slanted_seventy_five_degrees() {
    let [x, y, z] = turned_frame();
    let out = |r: f64| Point::ORIGIN + (x + y * 0.37 + z * 0.19) * r;
    for (o, width, depth, height) in [
        (Point::ORIGIN, 20., 10., 30.),
        (Point::new(1200., -800., 450.), 40., 25., 50.),
        (out(1000.), 1., 50., 100.),
        (out(1000.), 0.5, 40., 100.),
        (out(5000.), 0.5, 40., 200.),
        (out(1000.), 0.2, 20., 50.),
        (out(10000.), 2., 100., 500.),
    ] {
        slanted_part(o, width, depth, height, T);
    }
}

#[test]
fn metre_parts_sweep_slanted_seventy_five_degrees() {
    let [x, y, z] = turned_frame();
    let out = |r: f64| Point::ORIGIN + (x + y * 0.37 + z * 0.19) * r;
    for (o, width, depth, height) in [
        (Point::ORIGIN, 0.1, 0.2, 2.),
        (Point::new(1.2, -0.8, 0.45), 0.04, 0.025, 0.05),
        (out(1.), 0.001, 0.05, 0.1),
        (out(1.), 0.0005, 0.04, 0.1),
        (out(5.), 0.0005, 0.04, 0.2),
        (out(10.), 0.002, 0.1, 0.5),
        (out(50.), 0.2, 0.5, 5.),
    ] {
        slanted_part(o, width, depth, height, Tolerances::metres());
    }
}

/// A rational diamond at `z = 2^22 + 1/2` whose two side vertices carry
/// weights that `scaled * (1 / w)` reads an ulp off either way, swept by
/// a straight rail and one that opens it to 2.9 times its size over 3000.
#[test]
fn a_far_rational_diamond_is_never_returned_off_its_closed_form() {
    use ogeom_geom::SurfaceGeometry;
    use ogeom_topo::explore_unique;
    let c = 4_194_304.5;
    let (wp, wq) = (1.300_000_009_000_006_8, 3.100_000_022_000_031);
    let [s, p, r, q] =
        [(0.5, -0.05), (0., 0.), (0.5, 0.05), (1., 0.)].map(|(x, y)| Point::new(x, y, c));
    let mut m = Model::new();
    let knots = || KnotVector::new(vec![0., 0., 0.5, 1., 1.], 1).unwrap();
    let e1 = spline(&mut m, knots(), &[(s, 1.), (p, wp), (r, 1.)]);
    let e2 = spline(&mut m, knots(), &[(r, 1.), (q, wq), (s, 1.)]);
    let profile = ogeom_algo::make_wire_welded(&mut m, &[e1, e2], 1e-9, T)
        .unwrap()
        .shape;
    let (d, kappa, lambda, h) = (30., 10., 2.9, 3000.);
    let rail = |m: &mut Model, from: Point, to: Point| {
        spline(
            m,
            KnotVector::clamped_uniform(1, 2).unwrap(),
            &[(from, 1.), (to, 1.)],
        )
    };
    let a = rail(&mut m, Point::new(-d, 0., c), Point::new(-d, 0., c + h));
    let b = rail(
        &mut m,
        Point::new(-d + kappa, 0., c),
        Point::new(-d + lambda * kappa, 0., c + h),
    );
    let built = match make_sweep_two_rails_solid(&mut m, &profile, &a, &b, T) {
        Err(err) => {
            assert!(
                err.to_string().contains("normal is underdetermined"),
                "{err}"
            );
            return;
        }
        Ok(built) => built,
    };
    // The exact sweep carries (X, Y) on the base to
    // (-30 + 2.9 (X + 30), 2.9 Y, c + 3000), so the top's vertices are the
    // images of the diamond's. Every face is degree one along the profile,
    // so its top row passes through those images at its knots.
    let image = |v: Point| Point::new(-d + lambda * (v.x + d), lambda * v.y, c + h);
    let exact = [s, p, r, q].map(image);
    let mut worst = 0.0_f64;
    for f in explore_unique(&m, &built.shape, ShapeType::Face).unwrap() {
        let id = m.node(&f).unwrap().data().as_face().unwrap().surface;
        if let Some(SurfaceGeometry::BSpline(wall)) = m.geometry().surface(id) {
            let top = wall.iso_v_curve(1.0, T).unwrap();
            for (k, _) in top.knots().distinct() {
                let at = top.point_at(k, T).unwrap();
                let near = exact
                    .iter()
                    .map(|x| x.distance(at))
                    .fold(f64::INFINITY, f64::min);
                worst = worst.max(near);
            }
        }
    }
    panic!(
        "returned Ok with its top {:.3}x confusion off the closed form",
        worst / T.confusion()
    );
}

/// A circle of four rational quarters on the parameter domain [0, 2.1],
/// reversed, between straight rails on [0, 2.1] with an interior knot,
/// one of them reversed: no interior knot restates over [0, 1] exactly,
/// and the solid is still the cylinder. Each quarter is its own Bezier
/// piece, so its knots move only its pace.
#[test]
fn rounded_knots_on_a_scaled_domain_still_sweep_a_cylinder() {
    let mut m = Model::new();
    let half = core::f64::consts::FRAC_1_SQRT_2;
    let k = |x: f64| x * 2.1;
    let knots = KnotVector::new(
        [0., 0., 0., 0.2, 0.2, 0.45, 0.45, 0.7, 0.7, 1., 1., 1.]
            .map(k)
            .to_vec(),
        2,
    )
    .unwrap();
    let poles = [
        (1., 0., 1.),
        (1., 1., half),
        (0., 1., 1.),
        (-1., 1., half),
        (-1., 0., 1.),
        (-1., -1., half),
        (0., -1., 1.),
        (1., -1., half),
        (1., 0., 1.),
    ]
    .map(|(x, y, w)| (Point::new(x, y, 0.), w));
    let circle = spline(&mut m, knots, &poles).reversed();
    let profile = make_wire(&mut m, &[circle], T).unwrap().shape;
    let rail = |m: &mut Model, x: f64, knot: f64, heights: [f64; 3]| {
        let knots = KnotVector::new([0., 0., knot, 1., 1.].map(k).to_vec(), 1).unwrap();
        spline(m, knots, &heights.map(|z| (Point::new(x, 0., z), 1.)))
    };
    // Reversed, the second rail's knot lands on the first's.
    let a = rail(&mut m, 0., 0.3, [0., 0.6, 2.]);
    let b = rail(&mut m, 1., 0.7, [2., 0.6, 0.]).reversed();
    let built = make_sweep_two_rails_solid(&mut m, &profile, &a, &b, T).unwrap();
    assert_volume(&m, &built.shape, 2. * core::f64::consts::PI, 1e-9);
}
