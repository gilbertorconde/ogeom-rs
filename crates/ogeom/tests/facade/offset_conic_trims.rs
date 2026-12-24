//! A plane face bounded by the offset 0.5 of the 3 x 1 ellipse over
//! [0, pi] and the chord joining its ends: its pcurve is the offset of the
//! ellipse in the chart, which the trim's rings hold by the offset's hull.
//! The prism over it meets a box inside it, before and after a round trip
//! through STEP. The face's area is half the offset ellipse's:
//! `(pi a b + d L + pi d^2) / 2`, `L` the ellipse's perimeter.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom::core::{Tolerance, Tolerances};
use ogeom::geom::{
    Curve, Curve3d as _, EllipseCurve, LineCurve, OffsetCurve, PlanarCurve, PlaneSurface,
    SurfaceGeometry,
};
use ogeom::math::{Direction, Ellipse, Frame, Plane, Point, Vector};
use ogeom::mesh::Deflection;
use ogeom::topo::{EdgeData, EdgeRepr, Location, Model, Shape, ShapeType, VertexData};

const T: Tolerances = Tolerances::millimetres();

/// The perimeter of the 3 x 1 ellipse, by the trapezoid rule over a whole
/// period, which converges geometrically on a smooth periodic integrand.
fn perimeter() -> f64 {
    let n = 4096;
    let tau = core::f64::consts::TAU;
    (0..n)
        .map(|i| {
            let t = tau * f64::from(i) / f64::from(n);
            (9.0 * t.sin().powi(2) + t.cos().powi(2)).sqrt()
        })
        .sum::<f64>()
        * tau
        / f64::from(n)
}

fn face_area() -> f64 {
    let pi = core::f64::consts::PI;
    (pi * 3.0 + 0.5 * perimeter() + pi * 0.25) / 2.0
}

/// The face, its offset edge's pcurve the offset of the ellipse in the
/// chart.
fn offset_ellipse_face(model: &mut Model) -> Shape {
    let plane: SurfaceGeometry = PlaneSurface::new(Plane::new(Frame::WORLD)).into();
    let ellipse: Curve = EllipseCurve::new(Ellipse::new(Frame::WORLD, 3.0, 1.0, T).unwrap()).into();
    let offset = Curve::Offset(Box::new(
        OffsetCurve::new(ellipse, 0.5, Direction::Z).unwrap(),
    ));
    let pi = core::f64::consts::PI;
    let pcurve = ogeom::intersect::exact_pcurve_over(&offset, (0.0, pi), &plane, T).unwrap();
    assert!(matches!(pcurve, PlanarCurve::Offset(_)));
    let (a, b) = (
        offset.point_at(0.0, T).unwrap(),
        offset.point_at(pi, T).unwrap(),
    );
    let chord: Curve = LineCurve::segment(b, a, T).unwrap().into();
    let chord_pcurve =
        ogeom::intersect::exact_pcurve_over(&chord, chord.domain(), &plane, T).unwrap();
    let id = model.geometry_mut().add_surface(plane);
    let corners = [a, b].map(|p| model.add_vertex(VertexData::new(p)));
    let mut edges = Vec::new();
    for (i, (curve, pcurve, range)) in [
        (offset, pcurve, (0.0, pi)),
        (chord.clone(), chord_pcurve, chord.domain()),
    ]
    .into_iter()
    .enumerate()
    {
        let mut data = EdgeData::new();
        data.tolerance = Tolerance::new(1e-6).unwrap();
        let curve = model.geometry_mut().add_curve(curve);
        let pcurve = model.geometry_mut().add_pcurve(pcurve);
        data.representations.push(EdgeRepr::Curve3d {
            curve,
            location: Location::identity(),
            range,
        });
        data.representations.push(EdgeRepr::PCurve {
            curve: pcurve,
            surface: id,
            location: Location::identity(),
            range,
        });
        let ends = [corners[i].clone(), corners[1 - i].clone()];
        edges.push(model.add_edge(data, &ends).unwrap());
    }
    let wire = ogeom::algo::make_wire(model, &edges, T).unwrap().shape;
    ogeom::algo::make_face_on(model, id, &[wire], T)
        .unwrap()
        .shape
}

fn volume(model: &Model, shape: &Shape) -> f64 {
    ogeom::algo::volume_properties(model, shape, Deflection::with_chord(1e-3).unwrap(), T)
        .unwrap()
        .mass
}

/// The box [-1, 1] x [0.5, 1] x [0.5, 1.5], of volume 1, inside the prism.
fn block(model: &mut Model) -> Shape {
    let corner = Frame::new(Point::new(-1.0, 0.5, 0.5), Direction::Z, Direction::X, T).unwrap();
    ogeom::algo::make_box(model, corner, (2.0, 0.5, 1.0), T)
        .unwrap()
        .shape
}

/// Each boolean of the prism with the box, either way round, against the
/// volumes the closed form gives.
fn booleans_hold(model: &mut Model, prism: &Shape, label: &str) {
    let whole = 2.0 * face_area();
    for (name, swapped, want) in [
        ("common", false, 1.0),
        ("cut", false, whole - 1.0),
        ("fuse", false, whole),
        ("common", true, 1.0),
        ("cut", true, 0.0),
    ] {
        let box_shape = block(model);
        let (a, b) = if swapped {
            (&box_shape, prism)
        } else {
            (prism, &box_shape)
        };
        let result = match name {
            "common" => ogeom::boolean::common(model, a, b, T),
            "cut" => ogeom::boolean::cut(model, a, b, T),
            _ => ogeom::boolean::fuse(model, a, b, T),
        }
        .unwrap_or_else(|e| panic!("{label} {name} swapped {swapped}: {e}"));
        let got = if ogeom::topo::explore_unique(model, &result.shape, ShapeType::Face)
            .unwrap()
            .is_empty()
        {
            0.0
        } else {
            volume(model, &result.shape)
        };
        assert!(
            (got - want).abs() <= 1e-5 * whole,
            "{label} {name} swapped {swapped}: {got} against {want}"
        );
    }
}

#[test]
fn a_prism_over_an_offset_ellipse_meets_a_box_inside_it() {
    let mut model = Model::new();
    let face = offset_ellipse_face(&mut model);
    let at = Point::new(0.0, 1.2, 0.0);
    let got = ogeom::algo::classify_on_face(&model, &face, at, Deflection::default(), T).unwrap();
    assert_eq!(got, ogeom::algo::Containment::In);
    let prism = ogeom::algo::make_prism(&mut model, &face, Vector::new(0.0, 0.0, 2.0), T)
        .unwrap()
        .shape;
    booleans_hold(&mut model, &prism, "built");

    let mut document = ogeom::doc::Document::over(model);
    document.add_part("prism", prism);
    let text = ogeom::io::write_step(&document, T).unwrap();
    let import = ogeom::io::read_step(&text, T).unwrap();
    let mut model = import.document.model().clone();
    let solid = import.solids[0].clone();
    booleans_hold(&mut model, &solid, "read");
}
