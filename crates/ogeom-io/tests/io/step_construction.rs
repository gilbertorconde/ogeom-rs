//! Construction geometry through STEP: named points, axes, trimmed curves
//! and bounded surfaces written in a geometric set beside a part's solid,
//! and read back by name, measured against the geometry written.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_core::Tolerances;
use ogeom_doc::{Construction, ConstructionGeometry, Document};
use ogeom_geom::Curve3d as _;
use ogeom_geom::Surface as _;
use ogeom_geom::{BSplineCurve, CircleCurve, Curve, LineCurve, PlaneSurface, SurfaceGeometry};
use ogeom_math::{Axis, Circle, Direction, Frame, KnotVector, Plane, Point, Vector};
use ogeom_topo::Model;

const T: Tolerances = Tolerances::millimetres();

/// How far a read item may stand from the one written.
const CLOSE: f64 = 1e-9;

fn tilted_frame(origin: Point) -> Frame {
    let z = Direction::new(Vector::new(0.3, -0.4, 0.866), T).unwrap();
    let x = Direction::new(Vector::new(1.0, 0.2, 0.0), T).unwrap();
    Frame::new(origin, z, x, T).unwrap()
}

/// The five items of the issue and an axis, each named.
fn items() -> Vec<(&'static str, ConstructionGeometry)> {
    let line = LineCurve::new(Axis {
        location: Point::new(1.0, 2.0, 3.0),
        direction: Direction::new(Vector::new(1.0, 1.0, 0.5), T).unwrap(),
    });
    let circle =
        CircleCurve::new(Circle::new(tilted_frame(Point::new(-4.0, 5.0, 6.0)), 7.5, T).unwrap());
    let spline = BSplineCurve::new(
        KnotVector::new(vec![0.0, 0.0, 0.0, 0.0, 0.4, 1.0, 1.0, 1.0, 1.0], 3).unwrap(),
        vec![
            Point::new(0.0, 0.0, 0.0),
            Point::new(10.0, 3.0, 1.0),
            Point::new(20.0, -2.0, 4.0),
            Point::new(30.0, 5.0, -1.0),
            Point::new(40.0, 0.0, 2.0),
        ],
        T,
    )
    .unwrap();
    let plane = PlaneSurface::over(
        Plane::new(tilted_frame(Point::new(50.0, -5.0, 2.0))),
        (-1e3, 1e3),
        (-1e3, 1e3),
    )
    .unwrap();
    vec![
        (
            "datum point",
            ConstructionGeometry::Point(Point::new(12.5, -3.25, 0.125)),
        ),
        (
            "edge line",
            ConstructionGeometry::Curve {
                curve: line.into(),
                range: (-2.5, 17.75),
            },
        ),
        (
            "bore rim",
            ConstructionGeometry::Curve {
                curve: circle.into(),
                range: (0.3, 2.5),
            },
        ),
        (
            "section",
            ConstructionGeometry::Curve {
                curve: spline.into(),
                range: (0.0, 1.0),
            },
        ),
        (
            "mid plane",
            ConstructionGeometry::Surface {
                surface: plane.into(),
                u: (-12.0, 8.0),
                v: (-3.0, 4.5),
            },
        ),
        (
            "spindle axis",
            ConstructionGeometry::Axis(tilted_frame(Point::new(0.0, 0.0, 25.0))),
        ),
    ]
}

fn points_of(geometry: &ConstructionGeometry) -> Vec<Point> {
    let fractions = [0.0, 0.1, 0.25, 0.5, 0.75, 0.9, 1.0];
    match geometry {
        ConstructionGeometry::Point(p) => vec![*p],
        ConstructionGeometry::Axis(frame) => vec![
            frame.origin(),
            frame.origin() + frame.x().vector(),
            frame.origin() + frame.y().vector(),
            frame.origin() + frame.z().vector(),
        ],
        ConstructionGeometry::Curve { curve, range } => fractions
            .iter()
            .map(|f| {
                curve
                    .point_at(range.0 + f * (range.1 - range.0), T)
                    .unwrap()
            })
            .collect(),
        ConstructionGeometry::Surface { surface, u, v } => fractions
            .iter()
            .flat_map(|fu| fractions.iter().map(move |fv| (fu, fv)))
            .map(|(fu, fv)| {
                surface
                    .point_at(u.0 + fu * (u.1 - u.0), v.0 + fv * (v.1 - v.0), T)
                    .unwrap()
            })
            .collect(),
    }
}

/// The same geometry: the same kind, and the same point at every sampled
/// parameter, the stretch or window included.
fn assert_same(name: &str, written: &ConstructionGeometry, read: &ConstructionGeometry) {
    assert_eq!(
        std::mem::discriminant(written),
        std::mem::discriminant(read),
        "{name}: {read:?}"
    );
    match (written, read) {
        (
            ConstructionGeometry::Curve { range: a, .. },
            ConstructionGeometry::Curve { range: b, .. },
        ) => assert!(
            (a.0 - b.0).abs() <= CLOSE && (a.1 - b.1).abs() <= CLOSE,
            "{name}: range {a:?} read as {b:?}"
        ),
        (
            ConstructionGeometry::Surface { u: ua, v: va, .. },
            ConstructionGeometry::Surface { u: ub, v: vb, .. },
        ) => assert!(
            [ua.0 - ub.0, ua.1 - ub.1, va.0 - vb.0, va.1 - vb.1]
                .iter()
                .all(|d| d.abs() <= CLOSE),
            "{name}: window {ua:?} {va:?} read as {ub:?} {vb:?}"
        ),
        _ => {}
    }
    for (p, q) in points_of(written).iter().zip(points_of(read).iter()) {
        assert!(p.distance(*q) <= CLOSE, "{name}: {p:?} read as {q:?}");
    }
}

fn read_back(document: &Document) -> Document {
    let text = ogeom_io::write_step(document, T).unwrap();
    ogeom_io::read_step(&text, T).unwrap().document
}

#[test]
fn construction_beside_a_solid_reads_back_by_name() {
    let mut model = Model::new();
    let solid = ogeom_algo::make_box(&mut model, Frame::WORLD, (10.0, 10.0, 10.0), T)
        .unwrap()
        .shape;
    let mut document = Document::over(model);
    let part = document.add_part("bracket", solid);
    for (name, geometry) in items() {
        document.add_construction(part, name, geometry).unwrap();
    }

    let text = ogeom_io::write_step(&document, T).unwrap();
    for keyword in [
        "GEOMETRICALLY_BOUNDED_SURFACE_SHAPE_REPRESENTATION('bracket'",
        "GEOMETRIC_SET(",
        "TRIMMED_CURVE('bore rim'",
        "RECTANGULAR_TRIMMED_SURFACE('mid plane'",
        "AXIS2_PLACEMENT_3D('spindle axis'",
    ] {
        assert!(text.contains(keyword), "{keyword} written");
    }
    let import = ogeom_io::read_step(&text, T).unwrap();
    assert_eq!(import.solids.len(), 1, "the solid still reads");
    let back = import.document;
    let (id, product) = back.products().next().unwrap();
    assert_eq!(product.name, "bracket");
    let read: Vec<&Construction> = back.construction_of(id).collect();
    assert_eq!(read.len(), items().len(), "{read:?}");
    for (name, written) in items() {
        let found = read
            .iter()
            .find(|item| item.name == name)
            .unwrap_or_else(|| panic!("{name} kept its name"));
        assert_same(name, &written, &found.geometry);
    }
}

#[test]
fn a_part_of_construction_alone_reads_back_as_one() {
    let mut model = Model::new();
    let nothing = ogeom_algo::make_compound(&mut model, &[]).unwrap().shape;
    let mut document = Document::over(model);
    let part = document.add_part("datums", nothing);
    // Points and curves alone go out as wireframe.
    let wireframe: Vec<_> = items()
        .into_iter()
        .filter(|(_, g)| !matches!(g, ConstructionGeometry::Surface { .. }))
        .collect();
    for (name, geometry) in wireframe.clone() {
        document.add_construction(part, name, geometry).unwrap();
    }

    let text = ogeom_io::write_step(&document, T).unwrap();
    assert!(text.contains("GEOMETRICALLY_BOUNDED_WIREFRAME_SHAPE_REPRESENTATION('datums'"));
    assert!(text.contains("GEOMETRIC_CURVE_SET("));
    let back = read_back(&document);
    let (id, product) = back.products().next().unwrap();
    assert_eq!(product.name, "datums");
    let read: Vec<&Construction> = back.construction_of(id).collect();
    assert_eq!(read.len(), wireframe.len());
    for ((name, written), found) in wireframe.iter().zip(&read) {
        assert_eq!(found.name, *name, "file order kept");
        assert_same(name, written, &found.geometry);
    }
}

#[test]
fn a_whole_circle_and_a_reversed_one_keep_their_points() {
    let circle =
        CircleCurve::new(Circle::new(tilted_frame(Point::new(1.0, 1.0, 1.0)), 3.0, T).unwrap());
    let reversed = ogeom_geom::Reversible::reversed(&Curve::from(circle));
    let mut model = Model::new();
    let nothing = ogeom_algo::make_compound(&mut model, &[]).unwrap().shape;
    let mut document = Document::over(model);
    let part = document.add_part("rims", nothing);
    let whole = ConstructionGeometry::Curve {
        curve: circle.into(),
        range: (0.0, core::f64::consts::TAU),
    };
    let turned = ConstructionGeometry::Curve {
        curve: reversed,
        range: (0.5, 2.0),
    };
    document
        .add_construction(part, "whole", whole.clone())
        .unwrap();
    document
        .add_construction(part, "turned", turned.clone())
        .unwrap();
    let back = read_back(&document);
    let (id, _) = back.products().next().unwrap();
    let read: Vec<&Construction> = back.construction_of(id).collect();
    assert_same("whole", &whole, &read[0].geometry);
    // The reversed circle's parameter is its own; its stretch is the same
    // points from the same end.
    let ConstructionGeometry::Curve { curve, range } = &read[1].geometry else {
        panic!("a curve");
    };
    for (p, f) in points_of(&turned)
        .iter()
        .zip([0.0, 0.1, 0.25, 0.5, 0.75, 0.9, 1.0])
    {
        let q = curve
            .point_at(range.0 + f * (range.1 - range.0), T)
            .unwrap();
        let on = ogeom_algo::project_on_curve(curve, *p, 64, T).unwrap();
        assert!(on.distance <= CLOSE, "turned: {p:?} is on the curve read");
        if f == 0.0 || f == 1.0 {
            assert!(p.distance(q) <= CLOSE, "turned: end {p:?} read as {q:?}");
        }
    }
}

#[test]
fn construction_persists_in_the_native_document() {
    let mut model = Model::new();
    let nothing = ogeom_algo::make_compound(&mut model, &[]).unwrap().shape;
    let mut document = Document::over(model);
    let part = document.add_part("datums", nothing);
    for (name, geometry) in items() {
        document.add_construction(part, name, geometry).unwrap();
    }
    let text =
        ogeom_io::native::write_document(&document, ogeom_io::native::WriteOptions::default())
            .unwrap();
    let back = ogeom_io::native::read_document(&text).unwrap();
    assert_eq!(back.construction(), document.construction());
}

#[test]
fn an_unknown_product_or_an_empty_range_is_refused() {
    let mut model = Model::new();
    let nothing = ogeom_algo::make_compound(&mut model, &[]).unwrap().shape;
    let mut other = Document::new();
    let foreign = other.add_part("elsewhere", nothing.clone());
    let mut document = Document::over(model);
    let line: Curve = LineCurve::new(Axis {
        location: Point::ORIGIN,
        direction: Direction::X,
    })
    .into();
    let empty = ConstructionGeometry::Curve {
        curve: line.clone(),
        range: (1.0, 1.0),
    };
    assert!(
        document
            .add_construction(foreign, "x", empty.clone())
            .is_err()
    );
    let part = document.add_part("datums", nothing);
    assert!(document.add_construction(part, "x", empty).is_err());
    let unbounded = ConstructionGeometry::Surface {
        surface: SurfaceGeometry::from(
            PlaneSurface::over(Plane::new(Frame::WORLD), (-1.0, 1.0), (-1.0, 1.0)).unwrap(),
        ),
        u: (0.0, f64::INFINITY),
        v: (0.0, 1.0),
    };
    assert!(document.add_construction(part, "y", unbounded).is_err());
}

/// A NIST test part ties a surface representation holding a geometric set
/// of two composite curves to its product; they read as the product's
/// construction curves, and the solid reads as it did.
#[test]
fn a_geometric_set_in_a_corpus_part_reads_as_construction() {
    let path = format!(
        "{}/../../tests/corpus/nist_ctc_05_asme1_rd.stp",
        env!("CARGO_MANIFEST_DIR")
    );
    let text = std::fs::read_to_string(path).unwrap();
    let import = ogeom_io::read_step(&text, T).unwrap();
    assert_eq!(import.solids.len(), 1);
    let curves: Vec<&Construction> = import.document.construction().iter().collect();
    assert_eq!(curves.len(), 2, "{curves:?}");
    for item in &curves {
        let ConstructionGeometry::Curve { curve, range } = &item.geometry else {
            panic!("a curve: {item:?}");
        };
        assert!(range.0 < range.1);
        assert!(curve.point_at(range.0, T).is_ok());
    }
    assert!(!import.report.skipped.contains_key("GEOMETRIC_SET"));
}

/// A view with only a frame is fitted to hold every construction surface
/// over the window the file states: where the window runs past the
/// surface's own domain, and where the surface has no exact spline form.
/// Each surface exports with no view; with a tilted frame-only view it
/// exports too, and the window read back holds every point of the
/// surface's window, each worked out from the surface's definition.
#[test]
fn a_frame_only_view_holds_every_construction_surface() {
    use ogeom_geom::RevolutionSurface;
    use ogeom_geom::{CylinderSurface, ExtrusionSurface, OffsetCurve, OffsetSurface};
    use std::f64::consts::TAU;
    /// A name, a surface, its window and its point at `(u, v)`.
    type Case = (
        &'static str,
        SurfaceGeometry,
        (f64, f64),
        (f64, f64),
        Box<dyn Fn(f64, f64) -> Point>,
    );
    let line = |at: Point, along: Direction| {
        Curve::Line(LineCurve::new(Axis {
            location: at,
            direction: along,
        }))
    };
    let world_plane = || SurfaceGeometry::Plane(PlaneSurface::new(Plane::new(Frame::WORLD)));
    let offset_plane = OffsetSurface::new(world_plane(), 3.0).unwrap();
    let rim = Curve::Offset(Box::new(
        OffsetCurve::new(line(Point::ORIGIN, Direction::X), 2.0, Direction::Z).unwrap(),
    ));
    let swept = ExtrusionSurface::new(rim.clone(), Direction::Z, 10.0).unwrap();
    let wide = PlaneSurface::over(Plane::new(Frame::WORLD), (0.0, 5.0), (0.0, 5.0)).unwrap();
    let barrel = Frame::new(Point::ORIGIN, Direction::X, Direction::Y, T).unwrap();
    let long = CylinderSurface::new(
        ogeom_math::Cylinder::new(barrel, 4.0, T).unwrap(),
        (0.0, 1.0),
    )
    .unwrap();
    let spun = RevolutionSurface::new(
        line(Point::new(5.0, 0.0, 0.0), Direction::Z),
        Axis {
            location: Point::ORIGIN,
            direction: Direction::Z,
        },
        TAU,
    )
    .unwrap();
    let rim_at = {
        let rim = rim.clone();
        move |u: f64| rim.point_at(u, T).unwrap()
    };
    let cases: Vec<Case> = vec![
        (
            "offset plane",
            SurfaceGeometry::Offset(Box::new(offset_plane)),
            (0.0, 20.0),
            (0.0, 15.0),
            Box::new(|u, v| Point::new(u, v, 3.0)),
        ),
        (
            "extruded offset line",
            SurfaceGeometry::Extrusion(Box::new(swept)),
            (0.0, 10.0),
            (0.0, 10.0),
            Box::new(move |u, v| rim_at(u) + Vector::new(0.0, 0.0, v)),
        ),
        (
            "plane past its domain",
            SurfaceGeometry::Plane(wide),
            (0.0, 30.0),
            (-25.0, 30.0),
            Box::new(|u, v| Point::new(u, v, 0.0)),
        ),
        (
            "cylinder past its height",
            SurfaceGeometry::Cylinder(long),
            (0.0, TAU),
            (-35.0, 1.0),
            Box::new(|u, v| Point::new(v, 4.0 * u.cos(), 4.0 * u.sin())),
        ),
        (
            "revolved line",
            SurfaceGeometry::Revolution(Box::new(spun)),
            (0.0, TAU),
            (-2.0, 12.0),
            Box::new(|u, v| Point::new(5.0 * u.cos(), 5.0 * u.sin(), v)),
        ),
    ];
    let camera = tilted_frame(Point::new(1.0, -2.0, 0.5));
    for (name, surface, u, v, oracle) in cases {
        let document = |view: bool| {
            let mut document = Document::new();
            let empty = ogeom_algo::make_compound(document.model_mut(), &[])
                .unwrap()
                .shape;
            let part = document.add_part("rig", empty);
            document
                .add_construction(
                    part,
                    name,
                    ConstructionGeometry::Surface {
                        surface: surface.clone(),
                        u,
                        v,
                    },
                )
                .unwrap();
            if view {
                document.add_view(ogeom_doc::View {
                    name: "fit".into(),
                    frame: camera,
                    clipping: None,
                    callouts: Vec::new(),
                });
            }
            document
        };
        ogeom_io::write_step(&document(false), T).unwrap();
        let text =
            ogeom_io::write_step(&document(true), T).unwrap_or_else(|e| panic!("{name}: {e}"));
        let back = ogeom_io::read_step(&text, T).unwrap().document;
        let fitted = back.view_volume(0).unwrap();
        let half = fitted.width / 2.0;
        assert_eq!(
            fitted.window.origin(),
            Point::new(-half, -half, 0.0),
            "{name}"
        );
        for i in 0..=8 {
            for j in 0..=8 {
                let s = u.0 + (u.1 - u.0) * f64::from(i) / 8.0;
                let t = v.0 + (v.1 - v.0) * f64::from(j) / 8.0;
                let local = camera.to_local(oracle(s, t));
                assert!(
                    local.x.abs() <= half + CLOSE && local.y.abs() <= half + CLOSE,
                    "{name}: ({s}, {t}) lies at {local:?}, outside the window's half width {half}"
                );
            }
        }
    }
}

/// A surface swept from a spline over a window past the spline's ends
/// has no bound to fit a view to, and is refused by its range.
#[test]
fn a_window_past_a_splines_ends_is_refused_for_a_fitted_view() {
    use ogeom_geom::ExtrusionSurface;
    let spline = BSplineCurve::new(
        KnotVector::new(vec![0.0, 0.0, 1.0, 1.0], 1).unwrap(),
        vec![Point::ORIGIN, Point::new(10.0, 0.0, 0.0)],
        T,
    )
    .unwrap();
    let swept = ExtrusionSurface::new(spline.into(), Direction::Z, 5.0).unwrap();
    let mut document = Document::new();
    let empty = ogeom_algo::make_compound(document.model_mut(), &[])
        .unwrap()
        .shape;
    let part = document.add_part("rig", empty);
    document
        .add_construction(
            part,
            "past the ends",
            ConstructionGeometry::Surface {
                surface: SurfaceGeometry::Extrusion(Box::new(swept)),
                u: (0.0, 3.0),
                v: (0.0, 5.0),
            },
        )
        .unwrap();
    document.add_view(ogeom_doc::View {
        name: "fit".into(),
        frame: Frame::WORLD,
        clipping: None,
        callouts: Vec::new(),
    });
    let error = ogeom_io::write_step(&document, T).unwrap_err();
    assert!(
        matches!(error, ogeom_core::OgeomError::Domain(_)),
        "{error:?}"
    );
    assert!(
        error
            .to_string()
            .contains("the range [0, 3] leaves the curve's domain [0, 1]"),
        "{error}"
    );
}

/// A frame-only view is fitted to a construction surface whose window
/// runs past its own domain where the surface goes on there: a sweep of a
/// line, of a hyperbola branch or of an offset line past the curve's ends,
/// whose spelling in the file runs on, and a trim, which the file writes
/// as its basis. Each exports with no view and with one, and the window
/// read back holds every corner of the box the surface's window spans,
/// worked out from its definition.
#[test]
fn a_frame_only_view_holds_sweeps_and_trims_past_their_domains() {
    use ogeom_geom::{
        CylinderSurface, ExtrusionSurface, HyperbolaCurve, OffsetCurve, OffsetSurface,
        RevolutionSurface, TrimmedSurface,
    };
    use ogeom_math::Hyperbola;
    use std::f64::consts::{PI, TAU};
    let z_axis = |at: Point| Axis {
        location: at,
        direction: Direction::Z,
    };
    let short = || Curve::Line(LineCurve::over(Axis::X, 0.0, 5.0).unwrap());
    let along_z = |curve: Curve| {
        SurfaceGeometry::Extrusion(Box::new(
            ExtrusionSurface::new(curve, Direction::Z, 5.0).unwrap(),
        ))
    };
    let trimmed = |basis: SurfaceGeometry, u: (f64, f64), v: (f64, f64)| {
        SurfaceGeometry::Trimmed(Box::new(TrimmedSurface::new(basis, u, v, T).unwrap()))
    };
    let plane = || SurfaceGeometry::Plane(PlaneSurface::new(Plane::new(Frame::WORLD)));
    // A hyperbola of radii 3 and 2 in the world's XY plane: (3 cosh t,
    // 2 sinh t, 0), so over t in [-2, 2] x runs from 3 to 3 cosh 2 and y
    // between -2 sinh 2 and 2 sinh 2.
    let hyperbola = Curve::Hyperbola(
        HyperbolaCurve::over(
            Hyperbola::new(Frame::WORLD, 3.0, 2.0, T).unwrap(),
            -1.0,
            1.0,
        )
        .unwrap(),
    );
    // Offset 2 along the tangent X across the reference Z, which is -Y.
    let rim = Curve::Offset(Box::new(
        OffsetCurve::new(short(), 2.0, Direction::Z).unwrap(),
    ));
    let cylinder = SurfaceGeometry::Cylinder(
        CylinderSurface::new(
            ogeom_math::Cylinder::new(Frame::WORLD, 5.0, T).unwrap(),
            (0.0, 5.0),
        )
        .unwrap(),
    );
    let raised = SurfaceGeometry::Offset(Box::new(OffsetSurface::new(plane(), 3.0).unwrap()));
    /// A name, a surface, its window and the low and high corners of the
    /// box the window spans.
    type Case = (
        &'static str,
        SurfaceGeometry,
        (f64, f64),
        (f64, f64),
        Point,
        Point,
    );
    let cases: Vec<Case> = vec![
        (
            "extruded line past its end",
            along_z(short()),
            (0.0, 20.0),
            (0.0, 5.0),
            Point::ORIGIN,
            Point::new(20.0, 0.0, 5.0),
        ),
        (
            "revolved line past its end",
            SurfaceGeometry::Revolution(Box::new(
                RevolutionSurface::new(
                    Curve::Line(
                        LineCurve::over(z_axis(Point::new(5.0, 0.0, 0.0)), 0.0, 5.0).unwrap(),
                    ),
                    z_axis(Point::ORIGIN),
                    TAU,
                )
                .unwrap(),
            )),
            (0.0, TAU),
            (0.0, 20.0),
            Point::new(-5.0, -5.0, 0.0),
            Point::new(5.0, 5.0, 20.0),
        ),
        (
            "extruded hyperbola past its ends",
            along_z(hyperbola),
            (-2.0, 2.0),
            (0.0, 5.0),
            Point::new(3.0, -2.0 * 2f64.sinh(), 0.0),
            Point::new(3.0 * 2f64.cosh(), 2.0 * 2f64.sinh(), 5.0),
        ),
        (
            "extruded offset line past its end",
            along_z(rim),
            (0.0, 20.0),
            (0.0, 5.0),
            Point::new(0.0, -2.0, 0.0),
            Point::new(20.0, -2.0, 5.0),
        ),
        (
            "half cylinder over the whole turn",
            trimmed(cylinder, (0.0, PI), (0.0, 5.0)),
            (0.0, TAU),
            (0.0, 5.0),
            Point::new(-5.0, -5.0, 0.0),
            Point::new(5.0, 5.0, 5.0),
        ),
        (
            "trimmed plane past its trim",
            trimmed(plane(), (0.0, 5.0), (0.0, 5.0)),
            (0.0, 20.0),
            (0.0, 20.0),
            Point::ORIGIN,
            Point::new(20.0, 20.0, 0.0),
        ),
        (
            "trimmed offset plane past its trim",
            trimmed(raised, (0.0, 5.0), (0.0, 5.0)),
            (0.0, 20.0),
            (0.0, 20.0),
            Point::new(0.0, 0.0, 3.0),
            Point::new(20.0, 20.0, 3.0),
        ),
    ];
    let camera = tilted_frame(Point::new(1.0, -2.0, 0.5));
    for (name, surface, u, v, low, high) in cases {
        let document = |view: bool| {
            let mut document = Document::new();
            let empty = ogeom_algo::make_compound(document.model_mut(), &[])
                .unwrap()
                .shape;
            let part = document.add_part("rig", empty);
            document
                .add_construction(
                    part,
                    name,
                    ConstructionGeometry::Surface {
                        surface: surface.clone(),
                        u,
                        v,
                    },
                )
                .unwrap();
            if view {
                document.add_view(ogeom_doc::View {
                    name: "fit".into(),
                    frame: camera,
                    clipping: None,
                    callouts: Vec::new(),
                });
            }
            document
        };
        ogeom_io::write_step(&document(false), T).unwrap_or_else(|e| panic!("{name}: {e}"));
        let text =
            ogeom_io::write_step(&document(true), T).unwrap_or_else(|e| panic!("{name}: {e}"));
        let back = ogeom_io::read_step(&text, T).unwrap().document;
        let half = back.view_volume(0).unwrap().width / 2.0;
        for corner in ogeom_math::Aabb::of_corners(low, high).corners() {
            let local = camera.to_local(corner);
            assert!(
                local.x.abs() <= half + CLOSE && local.y.abs() <= half + CLOSE,
                "{name}: {corner:?} lies at {local:?}, outside the window's half width {half}"
            );
        }
    }
}

/// A colour a file gives an element of a geometric set is not read, for
/// construction geometry carries none, and the reader says so by name.
#[test]
fn a_colour_on_construction_geometry_is_reported_as_not_read() {
    let mut document = Document::new();
    let empty = ogeom_algo::make_compound(document.model_mut(), &[])
        .unwrap()
        .shape;
    let part = document.add_part("rig", empty);
    document
        .add_construction(
            part,
            "datum",
            ConstructionGeometry::Point(Point::new(1.0, 2.0, 3.0)),
        )
        .unwrap();
    let text = ogeom_io::write_step(&document, T).unwrap();
    let point = text
        .lines()
        .find_map(|l| {
            l.strip_suffix("=CARTESIAN_POINT('datum',(1.0,2.0,3.0));")
                .and_then(|id| id.strip_prefix('#'))
        })
        .unwrap();
    let styled = format!(
        "#9001=COLOUR_RGB('',1.0,0.0,0.0);\n\
         #9002=FILL_AREA_STYLE_COLOUR('',#9001);\n\
         #9003=FILL_AREA_STYLE('',(#9002));\n\
         #9004=SURFACE_STYLE_FILL_AREA(#9003);\n\
         #9005=SURFACE_SIDE_STYLE('',(#9004));\n\
         #9006=SURFACE_STYLE_USAGE(.BOTH.,#9005);\n\
         #9007=PRESENTATION_STYLE_ASSIGNMENT((#9006));\n\
         #9008=STYLED_ITEM('',(#9007),#{point});\n\
         ENDSEC;\nEND-ISO-10303-21;"
    );
    let text = text.replace("ENDSEC;\nEND-ISO-10303-21;", &styled);
    let import = ogeom_io::read_step(&text, T).unwrap();
    assert_eq!(import.document.construction().len(), 1);
    let warning = format!(
        "#9008: the colour it gives construction item #{point} is not read: \
         construction geometry carries no colour"
    );
    assert!(
        import.report.warnings.contains(&warning),
        "{:?}",
        import.report.warnings
    );
}
