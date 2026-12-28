//! Every stretch and window a writer states lies inside the domain of the
//! geometry it bounds in the file: a B-spline's knots end its curve, so a
//! range past them is refused by name, and a periodic spline's range across
//! its seam goes out as the piece of the spline over that range.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_core::Tolerances;
use ogeom_doc::{ConstructionGeometry, Document};
use ogeom_geom::Curve3d as _;
use ogeom_geom::{
    BSplineCurve, BSplineSurface, Curve, ExtrusionSurface, OffsetCurve, OffsetSurface,
    PlaneSurface, RevolutionSurface, SphereSurface, SurfaceGeometry, TrimmedCurve, TrimmedSurface,
};
use ogeom_math::{Axis, ControlGrid, Direction, Frame, KnotVector, Plane, Point, Sphere, Weighted};
use ogeom_mesh::Deflection;
use ogeom_topo::{EdgeRepr, Filter, ShapeType, explore};

const T: Tolerances = Tolerances::millimetres();

/// A cubic over [0, 1], rational where `weighted`.
fn spline(weighted: bool) -> BSplineCurve {
    let points = [
        Point::new(0.0, 0.0, 0.0),
        Point::new(10.0, 3.0, 1.0),
        Point::new(20.0, -2.0, 4.0),
        Point::new(30.0, 5.0, -1.0),
    ];
    let knots = KnotVector::new(vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0], 3).unwrap();
    if weighted {
        let weights = [1.0, 0.5, 2.0, 1.0];
        let control = points
            .iter()
            .zip(weights)
            .map(|(p, w)| Weighted::new(*p, w, T).unwrap())
            .collect();
        BSplineCurve::rational(knots, control).unwrap()
    } else {
        BSplineCurve::new(knots, points.to_vec(), T).unwrap()
    }
}

/// A bicubic patch over [0, 1] by [0, 1], rational where `weighted`.
fn patch(weighted: bool) -> BSplineSurface {
    let mut points = Vec::new();
    for i in 0..4 {
        for j in 0..4 {
            let (x, y) = (f64::from(i) * 10.0, f64::from(j) * 8.0);
            let w = if weighted && i == 1 && j == 2 {
                3.0
            } else {
                1.0
            };
            points
                .push(Weighted::new(Point::new(x, y, f64::from((i * j) % 3) * 2.0), w, T).unwrap());
        }
    }
    let knots = || KnotVector::new(vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0], 3).unwrap();
    BSplineSurface::rational(knots(), knots(), ControlGrid::new(points, 4, 4).unwrap()).unwrap()
}

/// A quadratic periodic spline through a ring of eight points in the
/// world's XY plane, which it encloses.
fn ring() -> BSplineCurve {
    let ring = [
        (10.0, 0.0),
        (7.0, 7.0),
        (0.0, 12.0),
        (-6.0, 6.0),
        (-11.0, 0.0),
        (-7.0, -8.0),
        (0.0, -10.0),
        (8.0, -6.0),
    ]
    .map(|(x, y)| Point::new(x, y, 0.0));
    BSplineCurve::periodic(&ring, 2, T).unwrap()
}

/// The area a uniform quadratic periodic spline through `ring` encloses,
/// in closed form. Each span is the quadratic Bezier piece from the
/// midpoint of two neighbours over the second to the midpoint of the next
/// pair, and over a piece from `a` through `c` to `b`, half of `x dy - y
/// dx` integrates to `(2 a x c + 2 c x b + a x b) / 6`.
fn ring_area(ring: &[Point]) -> f64 {
    let cross = |p: Point, q: Point| p.x * q.y - p.y * q.x;
    let n = ring.len();
    let mid = |i: usize, j: usize| {
        Point::new(
            f64::midpoint(ring[i].x, ring[j].x),
            f64::midpoint(ring[i].y, ring[j].y),
            0.0,
        )
    };
    let mut sum = 0.0;
    for i in 0..n {
        let (a, c, b) = (
            mid(i, (i + 1) % n),
            ring[(i + 1) % n],
            mid((i + 1) % n, (i + 2) % n),
        );
        sum += (2.0 * cross(a, c) + 2.0 * cross(c, b) + cross(a, b)) / 6.0;
    }
    sum.abs()
}

/// A document whose one part holds nothing but `geometry`, named `name`.
fn construction(name: &str, geometry: ConstructionGeometry) -> Document {
    let mut document = Document::new();
    let empty = ogeom_algo::make_compound(document.model_mut(), &[])
        .unwrap()
        .shape;
    let part = document.add_part("rig", empty);
    document.add_construction(part, name, geometry).unwrap();
    document
}

fn surface_item(surface: SurfaceGeometry, u: (f64, f64), v: (f64, f64)) -> ConstructionGeometry {
    ConstructionGeometry::Surface { surface, u, v }
}

fn curve_item(curve: Curve, range: (f64, f64)) -> ConstructionGeometry {
    ConstructionGeometry::Curve { curve, range }
}

/// Construction geometry bounded past a B-spline's knots, on every kind
/// whose spelling in a file ends where the spline does, with the reason
/// STEP and then IGES give for refusing it.
fn past_the_knots() -> Vec<(
    &'static str,
    ConstructionGeometry,
    &'static str,
    &'static str,
)> {
    let mut cases = Vec::new();
    for weighted in [false, true] {
        let surface = SurfaceGeometry::BSpline(patch(weighted));
        cases.push((
            "patch past u",
            surface_item(surface.clone(), (0.0, 2.0), (0.0, 1.0)),
            "u range [0, 2] leaves [0, 1]",
            "u range [0, 2] leaves [0, 1]",
        ));
        cases.push((
            "patch before v",
            surface_item(surface.clone(), (0.0, 1.0), (-0.5, 0.5)),
            "v range [-0.5, 0.5] leaves [0, 1]",
            "v range [-0.5, 0.5] leaves [0, 1]",
        ));
        cases.push((
            "offset patch",
            surface_item(
                SurfaceGeometry::Offset(Box::new(
                    OffsetSurface::new(surface.clone(), 2.0).unwrap(),
                )),
                (0.0, 2.0),
                (0.0, 1.0),
            ),
            "u range [0, 2] leaves [0, 1]",
            "u range [0, 2] leaves [0, 1]",
        ));
        cases.push((
            "trimmed patch",
            surface_item(
                SurfaceGeometry::Trimmed(Box::new(
                    TrimmedSurface::new(surface, (0.0, 0.5), (0.0, 1.0), T).unwrap(),
                )),
                (0.0, 2.0),
                (0.0, 1.0),
            ),
            // STEP writes a trim as its basis and holds the window to the
            // basis's domain; IGES converts the trim, whose own domain
            // holds it.
            "u range [0, 2] leaves [0, 1]",
            "u range [0, 2] leaves [0, 0.5]",
        ));
        let curve = Curve::BSpline(spline(weighted));
        cases.push((
            "extruded spline",
            surface_item(
                SurfaceGeometry::Extrusion(Box::new(
                    ExtrusionSurface::new(curve.clone(), Direction::Z, 5.0).unwrap(),
                )),
                (0.0, 3.0),
                (0.0, 5.0),
            ),
            "the range [0, 3] leaves the curve's domain [0, 1], where the B-spline's knots end",
            "u range [0, 3] leaves [0, 1]",
        ));
        cases.push((
            "revolved spline",
            surface_item(
                SurfaceGeometry::Revolution(Box::new(
                    RevolutionSurface::new(
                        curve.clone(),
                        Axis {
                            location: Point::new(0.0, -20.0, 0.0),
                            direction: Direction::X,
                        },
                        std::f64::consts::TAU,
                    )
                    .unwrap(),
                )),
                (0.0, 1.0),
                (-1.0, 1.0),
            ),
            "the range [-1, 1] leaves the curve's domain [0, 1], where the B-spline's knots end",
            "v range [-1, 1] leaves [0, 1]",
        ));
        cases.push((
            "spline",
            curve_item(curve.clone(), (0.0, 2.0)),
            "the range [0, 2] leaves the curve's domain [0, 1], where the B-spline's knots end",
            "the range [0, 2] leaves the curve's domain [0, 1], where the B-spline's knots end",
        ));
        cases.push((
            "offset spline",
            curve_item(
                Curve::Offset(Box::new(
                    OffsetCurve::new(curve.clone(), 1.5, Direction::Z).unwrap(),
                )),
                (0.0, 2.0),
            ),
            "the range [0, 2] leaves the curve's domain [0, 1], where the B-spline's knots end",
            "an offset curve has no exact B-spline form",
        ));
        cases.push((
            "trimmed spline",
            curve_item(
                Curve::Trimmed(Box::new(TrimmedCurve::new(curve, 0.25, 0.5, T).unwrap())),
                (0.0, 2.0),
            ),
            "[0, 2] is no piece of [0, 1]",
            "the range [0, 2] leaves the curve's domain [0, 1], where the B-spline's knots end",
        ));
    }
    cases
}

/// STEP refuses each item bounded past its spline's knots by name, with a
/// saved view to fit and without one.
#[test]
fn step_refuses_every_window_past_a_splines_knots() {
    for (name, geometry, why, _) in past_the_knots() {
        for view in [false, true] {
            let mut document = construction(name, geometry.clone());
            if view {
                document.add_view(ogeom_doc::View {
                    name: "fit".into(),
                    frame: Frame::WORLD,
                    clipping: None,
                    callouts: Vec::new(),
                });
            }
            let error = match ogeom_io::write_step(&document, T) {
                Ok(_) => panic!("{name} (view {view}): written past the knots"),
                Err(e) => e,
            };
            assert!(
                matches!(error, ogeom_core::OgeomError::Domain(_)),
                "{name}: {error:?}"
            );
            let message = error.to_string();
            assert!(message.contains(why), "STEP {name}: {message}");
            if !view {
                assert!(message.contains(&format!("'{name}'")), "{name}: {message}");
            }
        }
    }
}

/// IGES leaves out each item bounded past its spline's knots, naming it
/// and why (an offset curve has no exact B-spline form in range or out),
/// and writes nothing of it.
#[test]
fn iges_leaves_out_every_window_past_a_splines_knots() {
    for (name, geometry, _, why) in past_the_knots() {
        let written = ogeom_io::write_iges_reported(&construction(name, geometry), T).unwrap();
        assert_eq!(written.warnings.len(), 1, "{name}: {:?}", written.warnings);
        let warning = &written.warnings[0];
        assert!(
            warning.starts_with(&format!("construction item '{name}' ")),
            "{name}: {warning}"
        );
        assert!(warning.contains(why), "IGES {name}: {warning}");
        assert!(
            ogeom_io::read_iges(&written.text, T).is_err(),
            "{name}: something of it was written"
        );
    }
}

/// A sphere's latitude ends at its poles: a window past one is refused
/// by name, by STEP as the export's error and by IGES as a warning, with
/// nothing of the item written.
#[test]
fn a_window_past_a_spheres_pole_is_refused_by_name() {
    let globe = SphereSurface::new(Sphere::new(Frame::WORLD, 10.0, T).unwrap());
    let geometry = surface_item(SurfaceGeometry::Sphere(globe), (0.0, 1.0), (-2.0, 1.0));
    let document = construction("globe", geometry);
    let error = ogeom_io::write_step(&document, T).unwrap_err();
    assert!(
        matches!(error, ogeom_core::OgeomError::Domain(_)),
        "{error:?}"
    );
    let message = error.to_string();
    assert!(message.contains("construction item 'globe'"), "{message}");
    assert!(message.contains("v range [-2, 1] leaves ["), "{message}");
    let written = ogeom_io::write_iges_reported(&document, T).unwrap();
    assert_eq!(written.warnings.len(), 1, "{:?}", written.warnings);
    let warning = &written.warnings[0];
    assert!(
        warning.starts_with("construction item 'globe' "),
        "{warning}"
    );
    assert!(warning.contains("v range [-2, 1] leaves ["), "{warning}");
    assert!(ogeom_io::read_iges(&written.text, T).is_err());
}

/// A periodic spline's stretch across its seam goes out as the spline's
/// piece over that stretch, cut by knot insertion, whose domain the
/// stretch is: STEP and IGES both read back that piece over its whole
/// domain.
#[test]
fn a_periodic_splines_stretch_across_its_seam_reads_back_as_its_piece() {
    let ring = ring();
    let (lo, hi) = ring.domain();
    let period = hi - lo;
    for (from, to) in [
        (lo + 0.6 * period, lo + 1.3 * period),
        (lo - 0.25 * period, lo + 0.5 * period),
        (lo + 1.5 * period, lo + 2.25 * period),
    ] {
        let piece = ring.segment((from, to), T).unwrap();
        assert_eq!(piece.domain(), (from, to));
        let document = construction("lap", curve_item(Curve::BSpline(ring.clone()), (from, to)));
        let step = ogeom_io::read_step(&ogeom_io::write_step(&document, T).unwrap(), T).unwrap();
        let written = ogeom_io::write_iges_reported(&document, T).unwrap();
        assert!(written.warnings.is_empty(), "{:?}", written.warnings);
        let iges = ogeom_io::read_iges(&written.text, T).unwrap();
        assert!(
            iges.report.warnings.is_empty(),
            "{:?}",
            iges.report.warnings
        );
        for (format, back) in [("STEP", &step.document), ("IGES", &iges.document)] {
            let item = &back.construction()[0];
            let ConstructionGeometry::Curve { curve, range } = &item.geometry else {
                panic!("{format}: {item:?}");
            };
            let Curve::BSpline(read) = curve else {
                panic!("{format}: {curve:?}");
            };
            assert_eq!(*range, (from, to), "{format}");
            assert_eq!(read.domain(), (from, to), "{format}");
            assert_eq!(read.knots().knots(), piece.knots().knots(), "{format}");
            assert_eq!(read.control_points(), piece.control_points(), "{format}");
        }
    }
}

/// A stretch past a spline's end by less than the parametric tolerance is
/// the stretch to the end, as the kernel evaluates it, and goes out so.
#[test]
fn a_stretch_a_hair_past_a_splines_end_goes_out_to_the_end() {
    let hair = T.parametric() / 4.0;
    let document = construction(
        "almost",
        curve_item(Curve::BSpline(spline(false)), (0.25, 1.0 + hair)),
    );
    let step = ogeom_io::read_step(&ogeom_io::write_step(&document, T).unwrap(), T).unwrap();
    let iges = ogeom_io::read_iges(&ogeom_io::write_iges(&document, T).unwrap(), T).unwrap();
    for (format, back) in [("STEP", &step.document), ("IGES", &iges.document)] {
        let ConstructionGeometry::Curve { range, .. } = &back.construction()[0].geometry else {
            panic!("{format}");
        };
        assert_eq!(*range, (0.25, 1.0), "{format}");
    }
    let patched = construction(
        "almost",
        surface_item(
            SurfaceGeometry::BSpline(patch(false)),
            (0.25, 1.0 + hair),
            (-hair, 0.5),
        ),
    );
    let back = ogeom_io::read_step(&ogeom_io::write_step(&patched, T).unwrap(), T).unwrap();
    let ConstructionGeometry::Surface { u, v, .. } = &back.document.construction()[0].geometry
    else {
        panic!("STEP");
    };
    assert_eq!((*u, *v), ((0.25, 1.0), (0.0, 0.5)));
}

/// A planar face bounded by one edge on a periodic spline, the edge's
/// range starting partway round: IGES writes the edge's curve as the
/// spline's piece over the range, so the face reads back whole, with the
/// area the ring encloses in closed form and no end moved.
#[test]
fn a_face_bounded_across_a_periodic_splines_seam_reads_back_whole() {
    let ring = ring();
    let points: Vec<Point> = ring.control_points()[..8]
        .iter()
        .map(|c| c.point())
        .collect();
    let area = ring_area(&points);
    let (lo, hi) = ring.domain();
    let start = lo + 0.375 * (hi - lo);
    let mut model = ogeom_topo::Model::new();
    let edge = ogeom_algo::make_edge(
        &mut model,
        Curve::BSpline(ring.clone()),
        (start, start + (hi - lo)),
        T,
    )
    .unwrap()
    .shape;
    let wire = ogeom_algo::make_wire(&mut model, &[edge], T).unwrap().shape;
    let plane = SurfaceGeometry::Plane(PlaneSurface::new(Plane::new(Frame::WORLD)));
    let face = ogeom_algo::make_face(&mut model, plane, &[wire], T)
        .unwrap()
        .shape;
    let mut document = Document::over(model);
    document.add_part("disc", face);
    let written = ogeom_io::write_iges_reported(&document, T).unwrap();
    assert!(written.warnings.is_empty(), "{:?}", written.warnings);
    let import = ogeom_io::read_iges(&written.text, T).unwrap();
    assert!(
        import.report.warnings.is_empty(),
        "{:?}",
        import.report.warnings
    );
    assert_eq!(import.sheets.len(), 1);
    let model = import.document.model();
    let after = ogeom_algo::surface_properties(model, &import.sheets[0], Deflection::default(), T)
        .unwrap()
        .mass;
    assert!((after - area).abs() <= 1e-9 * area, "{after} for {area}");
    for edge in explore(model, &import.sheets[0], Filter::OfType(ShapeType::Edge)).unwrap() {
        let data = model.node(&edge).unwrap().data().as_edge().unwrap();
        let Some(EdgeRepr::Curve3d { curve, range, .. }) = data.curve3d() else {
            panic!("an edge with no curve");
        };
        let (a, b) = model.geometry().curve(*curve).unwrap().domain();
        assert!(
            range.0 >= a && range.1 <= b,
            "range {range:?} outside {a}..{b}"
        );
    }
}

/// A cubic over large knots `[lo, hi]`, where one ulp of an end is far
/// more than the parametric tolerance.
fn far_spline(lo: f64, hi: f64) -> BSplineCurve {
    let knots = KnotVector::new(vec![lo, lo, lo, lo, hi, hi, hi, hi], 3).unwrap();
    let points = vec![
        Point::new(0.0, 0.0, 0.0),
        Point::new(10.0, 8.0, 0.0),
        Point::new(20.0, -4.0, 0.0),
        Point::new(30.0, 0.0, 0.0),
    ];
    BSplineCurve::new(knots, points, T).unwrap()
}

/// A range a few ulps past large knots, which the kernel evaluates as the
/// range to them (its slack there is four ulps of the larger end, past the
/// parametric tolerance), goes out as the range to them: an edge through
/// IGES and a construction curve through STEP and IGES.
#[test]
fn a_range_ulps_past_large_knots_goes_out_to_them() {
    for (lo, hi) in [(0.0, 1e8), (1e7, 2e7)] {
        let spline = far_spline(lo, hi);
        let ulps = 2.0 * f64::EPSILON * hi;
        assert!(ulps > T.parametric());
        let range = (lo - ulps, hi + ulps);
        assert!(range.0 < lo && range.1 > hi, "{range:?}");

        let mut model = ogeom_topo::Model::new();
        let edge = ogeom_algo::make_edge(&mut model, Curve::BSpline(spline.clone()), range, T)
            .unwrap()
            .shape;
        let wire = ogeom_algo::make_wire(&mut model, &[edge], T).unwrap().shape;
        let mut document = Document::over(model);
        document.add_part("long", wire);
        let written = ogeom_io::write_iges_reported(&document, T).unwrap();
        assert!(written.warnings.is_empty(), "{:?}", written.warnings);
        let import = ogeom_io::read_iges(&written.text, T).unwrap();
        assert!(
            import.report.warnings.is_empty(),
            "{:?}",
            import.report.warnings
        );
        let model = import.document.model();
        let edge = &model.children_of(&import.wires[0]).unwrap()[0];
        let data = model.node(edge).unwrap().data().as_edge().unwrap();
        let Some(EdgeRepr::Curve3d { range: read, .. }) = data.curve3d() else {
            panic!("an edge with no curve");
        };
        assert_eq!(*read, (lo, hi));

        let document = construction("long", curve_item(Curve::BSpline(spline), range));
        let step = ogeom_io::read_step(&ogeom_io::write_step(&document, T).unwrap(), T).unwrap();
        let iges = ogeom_io::read_iges(&ogeom_io::write_iges(&document, T).unwrap(), T).unwrap();
        for (format, back) in [("STEP", &step.document), ("IGES", &iges.document)] {
            let ConstructionGeometry::Curve { range, .. } = &back.construction()[0].geometry else {
                panic!("{format}");
            };
            assert_eq!(*range, (lo, hi), "{format}");
        }
    }
}

/// A closed edge round a periodic spline a hair short of its seam: its
/// range is not the spline's period, so it goes out as the spline's piece
/// over it, which closes, rather than clamped onto the period, which would
/// open it by the hair.
#[test]
fn a_loop_a_hair_off_a_periodic_splines_seam_goes_out_as_its_piece() {
    let ring = ring();
    let (lo, hi) = ring.domain();
    let range = (lo - 1e-10, hi - 1e-10);
    let piece = ring.segment(range, T).unwrap();
    assert_eq!(piece.domain(), range);
    let mut model = ogeom_topo::Model::new();
    let edge = ogeom_algo::make_edge(&mut model, Curve::BSpline(ring.clone()), range, T)
        .unwrap()
        .shape;
    let wire = ogeom_algo::make_wire(&mut model, &[edge], T).unwrap().shape;
    let mut document = Document::over(model);
    document.add_part("loop", wire);
    let written = ogeom_io::write_iges_reported(&document, T).unwrap();
    assert!(written.warnings.is_empty(), "{:?}", written.warnings);
    let import = ogeom_io::read_iges(&written.text, T).unwrap();
    assert!(
        import.report.warnings.is_empty(),
        "{:?}",
        import.report.warnings
    );
    let model = import.document.model();
    let edge = &model.children_of(&import.wires[0]).unwrap()[0];
    let data = model.node(edge).unwrap().data().as_edge().unwrap();
    let Some(EdgeRepr::Curve3d {
        curve, range: read, ..
    }) = data.curve3d()
    else {
        panic!("an edge with no curve");
    };
    let Curve::BSpline(read_curve) = model.geometry().curve(*curve).unwrap() else {
        panic!("the loop reads as another curve");
    };
    assert_eq!(*read, range);
    assert_eq!(read_curve.knots().knots(), piece.knots().knots());
    assert_eq!(read_curve.control_points(), piece.control_points());
}

/// The ring revolved about a line it does not meet.
fn revolved_ring(curve: Curve) -> RevolutionSurface {
    RevolutionSurface::new(
        curve,
        Axis {
            location: Point::new(30.0, 0.0, 0.0),
            direction: Direction::Y,
        },
        std::f64::consts::TAU,
    )
    .unwrap()
}

/// `read` is the sweep `written`, or an offset of one, swept along `along`
/// in place of its own curve: the same kind, along the same direction or
/// about the same axis, at the same distance.
fn assert_swept_along(
    name: &str,
    read: &SurfaceGeometry,
    written: &SurfaceGeometry,
    along: &Curve,
) {
    match (read, written) {
        (SurfaceGeometry::Extrusion(r), SurfaceGeometry::Extrusion(w)) => {
            assert_eq!(r.curve(), along, "{name}");
            assert_eq!(r.direction(), w.direction(), "{name}");
        }
        (SurfaceGeometry::Revolution(r), SurfaceGeometry::Revolution(w)) => {
            assert_eq!(r.curve(), along, "{name}");
            assert_eq!(r.axis(), w.axis(), "{name}");
        }
        (SurfaceGeometry::Offset(r), SurfaceGeometry::Offset(w)) => {
            assert_eq!(r.distance(), w.distance(), "{name}");
            assert_swept_along(name, r.basis(), w.basis(), along);
        }
        (r, w) => panic!("{name}: {w:?} read back as {r:?}"),
    }
}

/// A sweep of a periodic spline, and of an offset of one, and an offset of
/// such a sweep, with a window across the spline's seam: STEP writes the
/// sweep over the spline's piece over the window, which keeps the window
/// and reads back as the same sweep of that piece.
#[test]
fn a_sweep_across_a_periodic_splines_seam_goes_out_over_its_piece() {
    let ring = ring();
    let (lo, hi) = ring.domain();
    let period = hi - lo;
    let across = (lo + 0.7 * period, lo + 1.2 * period);
    let piece = Curve::BSpline(ring.segment(across, T).unwrap());
    let offset = |curve: Curve| {
        Curve::Offset(Box::new(
            OffsetCurve::new(curve, 1.0, Direction::Z).unwrap(),
        ))
    };
    let extrusion = |curve: Curve| ExtrusionSurface::new(curve, Direction::Z, 5.0).unwrap();
    let ring_curve = Curve::BSpline(ring.clone());
    let cases = [
        (
            "extruded ring",
            SurfaceGeometry::Extrusion(Box::new(extrusion(ring_curve.clone()))),
            (across, (0.0, 5.0)),
            piece.clone(),
        ),
        (
            "extruded offset ring",
            SurfaceGeometry::Extrusion(Box::new(extrusion(offset(ring_curve.clone())))),
            (across, (0.0, 5.0)),
            offset(piece.clone()),
        ),
        (
            "revolved ring",
            SurfaceGeometry::Revolution(Box::new(revolved_ring(ring_curve.clone()))),
            ((0.0, 1.0), across),
            piece.clone(),
        ),
        (
            "offset revolved ring",
            SurfaceGeometry::Offset(Box::new(
                OffsetSurface::new(
                    SurfaceGeometry::Revolution(Box::new(revolved_ring(ring_curve))),
                    2.0,
                )
                .unwrap(),
            )),
            ((0.0, 1.0), across),
            piece,
        ),
    ];
    for (name, surface, (u, v), along) in cases {
        let document = construction(name, surface_item(surface.clone(), u, v));
        let text = ogeom_io::write_step(&document, T).unwrap();
        let back = ogeom_io::read_step(&text, T).unwrap();
        assert!(
            back.report.warnings.is_empty(),
            "{name}: {:?}",
            back.report.warnings
        );
        let ConstructionGeometry::Surface {
            surface: read,
            u: read_u,
            v: read_v,
        } = &back.document.construction()[0].geometry
        else {
            panic!("{name}");
        };
        assert_eq!((*read_u, *read_v), (u, v), "{name}");
        assert_swept_along(name, read, &surface, &along);
    }
}

/// A closed quadratic of radius 10 about the origin over `[0, 1]` with
/// doubled knots at the quarters, so its seam knot is doubled too: a
/// rational circle where `rational`, else four parabolic arcs through the
/// same points. At the quarters it passes through (10, 0), (0, 10),
/// (-10, 0) and (0, -10).
fn quartered(rational: bool) -> BSplineCurve {
    let knots = KnotVector::new(
        vec![
            0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
        ],
        2,
    )
    .unwrap();
    let corner = if rational {
        std::f64::consts::FRAC_1_SQRT_2
    } else {
        1.0
    };
    let control = [
        (10.0, 0.0, 1.0),
        (10.0, 10.0, corner),
        (0.0, 10.0, 1.0),
        (-10.0, 10.0, corner),
        (-10.0, 0.0, 1.0),
        (-10.0, -10.0, corner),
        (0.0, -10.0, 1.0),
        (10.0, -10.0, corner),
        (10.0, 0.0, 1.0),
    ]
    .map(|(x, y, w)| Weighted::new(Point::new(x, y, 0.0), w, T).unwrap())
    .to_vec();
    BSplineCurve::periodic_from_parts(knots, control, T).unwrap()
}

/// The piece the writers cut of a rational periodic spline and of one
/// whose seam knot is doubled, across the seam, from a knot on it and from
/// within a span: STEP and IGES read back exactly that piece, and at each
/// of its knots on a quarter it passes through the point the curve does
/// there.
#[test]
fn pieces_of_rational_and_doubled_seam_splines_go_out_exactly() {
    let quarter =
        [(10.0, 0.0), (0.0, 10.0), (-10.0, 0.0), (0.0, -10.0)].map(|(x, y)| Point::new(x, y, 0.0));
    for rational in [true, false] {
        let curve = quartered(rational);
        for range in [(0.5, 1.25), (1.0, 1.75), (-0.25, 0.5), (0.625, 1.125)] {
            let piece = curve.segment(range, T).unwrap();
            assert_eq!(piece.domain(), range);
            for &t in piece.knots().knots() {
                let turns = t * 4.0;
                if turns.fract() == 0.0 {
                    #[allow(clippy::cast_possible_truncation, reason = "a small whole number")]
                    let at = quarter[(turns as i64).rem_euclid(4) as usize];
                    let p = piece.point_at(t, T).unwrap();
                    assert!(
                        p.distance(at) <= 1e-12,
                        "{rational} {range:?} at {t}: {p:?}"
                    );
                }
            }
            let document =
                construction("quarters", curve_item(Curve::BSpline(curve.clone()), range));
            let step =
                ogeom_io::read_step(&ogeom_io::write_step(&document, T).unwrap(), T).unwrap();
            let written = ogeom_io::write_iges_reported(&document, T).unwrap();
            assert!(written.warnings.is_empty(), "{:?}", written.warnings);
            let iges = ogeom_io::read_iges(&written.text, T).unwrap();
            for (format, back) in [("STEP", &step.document), ("IGES", &iges.document)] {
                let ConstructionGeometry::Curve {
                    curve: read,
                    range: r,
                } = &back.construction()[0].geometry
                else {
                    panic!("{format}");
                };
                let Curve::BSpline(read) = read else {
                    panic!("{format}: {read:?}");
                };
                assert_eq!(*r, range, "{format} {rational}");
                assert_eq!(
                    read.knots().knots(),
                    piece.knots().knots(),
                    "{format} {rational}"
                );
                assert_eq!(
                    read.control_points(),
                    piece.control_points(),
                    "{format} {rational}"
                );
            }
        }
    }
}
