//! Telling which way a `.brep` file states its trimmed and offset cones'
//! trims from the file's own geometry ([`ConeTrims::Detect`]).
//!
//! The files under `brep_cone_trims/v0_27_0` are what this crate's writer
//! wrote at 0.27.0 for the shapes `brep_cone_trims/shapes.rs` builds, run
//! there against that version; the current writer writes the same shapes
//! here. Each read is measured against the frustum it stands for: its
//! volume in closed form and where its side face's boundary lies in space.

#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use crate::Refusal as _;
use ogeom_core::Tolerances;
use ogeom_geom::{ConeSurface, Surface as _, SurfaceGeometry};
use ogeom_io::brep::{ConeTrims, ConeTrimsBy, ConeTrimsRead, read_reporting_cone_trims};
use ogeom_math::{Cone, Frame};
use ogeom_mesh::Deflection;
use ogeom_topo::{EdgeRepr, Model, NodeData, Shape, ShapeType, explore_unique};

#[path = "brep_cone_trims/shapes.rs"]
mod shapes;
use shapes::{Place, Wrap};

const T: Tolerances = Tolerances::millimetres();

/// A frustum from radius `base` to `top` over `height`, its side wrapped
/// and the solid placed.
struct Case {
    name: &'static str,
    base: f64,
    top: f64,
    height: f64,
    wrap: Wrap,
    place: Place,
}

const fn case(name: &'static str, wrap: Wrap, place: Place) -> Case {
    Case {
        name,
        base: 10.0,
        top: 12.0,
        height: 4.0,
        wrap,
        place,
    }
}

/// The shapes the fixtures hold, one file each.
const CASES: [Case; 10] = [
    case("trimmed", Wrap::Trimmed, Place::None),
    Case {
        name: "steep",
        top: 17.0,
        ..case("", Wrap::Trimmed, Place::None)
    },
    case("nested", Wrap::Nested, Place::None),
    case("offset", Wrap::Offset, Place::None),
    case("trimmed_offset", Wrap::TrimmedOffset, Place::None),
    case("offset_trimmed", Wrap::OffsetTrimmed, Place::None),
    case("rotated", Wrap::Trimmed, Place::Rotated),
    case("mirrored", Wrap::Trimmed, Place::Mirrored),
    case("scaled", Wrap::Trimmed, Place::Scaled),
    Case {
        name: "apex",
        base: 6.0,
        top: 0.0,
        height: 6.0,
        ..case("", Wrap::Trimmed, Place::None)
    },
];

/// The file 0.27.0 wrote for each case, and for two compounds.
fn older(name: &str) -> &'static str {
    match name {
        "trimmed" => include_str!("brep_cone_trims/v0_27_0/trimmed.brep"),
        "steep" => include_str!("brep_cone_trims/v0_27_0/steep.brep"),
        "nested" => include_str!("brep_cone_trims/v0_27_0/nested.brep"),
        "offset" => include_str!("brep_cone_trims/v0_27_0/offset.brep"),
        "trimmed_offset" => include_str!("brep_cone_trims/v0_27_0/trimmed_offset.brep"),
        "offset_trimmed" => include_str!("brep_cone_trims/v0_27_0/offset_trimmed.brep"),
        "rotated" => include_str!("brep_cone_trims/v0_27_0/rotated.brep"),
        "mirrored" => include_str!("brep_cone_trims/v0_27_0/mirrored.brep"),
        "scaled" => include_str!("brep_cone_trims/v0_27_0/scaled.brep"),
        "apex" => include_str!("brep_cone_trims/v0_27_0/apex.brep"),
        "pair" => include_str!("brep_cone_trims/v0_27_0/pair.brep"),
        "beside_bare" => include_str!("brep_cone_trims/v0_27_0/beside_bare.brep"),
        "cut" => include_str!("brep_cone_trims/v0_27_0/cut.brep"),
        other => panic!("no fixture {other}"),
    }
}

/// A frustum's base radius, top radius, height and wrapper.
type Frustum = (f64, f64, f64, Wrap);

/// The two compounds: two frusta side by side, both wrapped, one an
/// offset of a cone of another half angle; and one wrapped beside a bare
/// one.
fn compounds() -> [(&'static str, Frustum, Frustum); 2] {
    [
        (
            "pair",
            (10.0, 17.0, 4.0, Wrap::Trimmed),
            (8.0, 10.0, 3.0, Wrap::Offset),
        ),
        (
            "beside_bare",
            (10.0, 12.0, 4.0, Wrap::Trimmed),
            (6.0, 9.0, 3.0, Wrap::Bare),
        ),
    ]
}

/// The bare cone a cone under trims and offsets is at every parameter: an
/// offset by `d` of a cone of half angle `a` is the cone moved back along
/// its axis by `d sin a`, its radius `d cos a` more.
fn bare_equal(surface: &SurfaceGeometry) -> Option<ConeSurface> {
    match surface {
        SurfaceGeometry::Cone(c) => Some(*c),
        SurfaceGeometry::Trimmed(t) => bare_equal(t.basis()),
        SurfaceGeometry::Offset(o) => {
            let under = bare_equal(o.basis())?;
            let cone = under.cone();
            let (sin, cos) = cone.half_angle().sin_cos();
            let (frame, d) = (cone.frame(), o.distance());
            let origin = frame.origin() - frame.z().vector() * (d * sin);
            let frame = Frame::new(origin, frame.z(), frame.x(), T).unwrap();
            let cone = Cone::new(
                frame,
                cos.mul_add(d, cone.reference_radius()),
                cone.half_angle(),
                T,
            )
            .unwrap();
            Some(ConeSurface::new(cone, under.domain().1).unwrap())
        }
        _ => None,
    }
}

/// The volume a shape read encloses, integrated on its exact surfaces:
/// each cone under trims and offsets put back as the bare cone it is, so
/// its face is integrated round its chart in closed form, as read.
fn exact_volume(model: &Model, shape: &Shape) -> f64 {
    let mut model = model.clone();
    let bare: Vec<_> = model
        .geometry()
        .surfaces()
        .filter_map(|(id, s)| bare_equal(s).map(|b| (id, b)))
        .collect();
    for (id, cone) in bare {
        *model.geometry_mut().surface_mut(id).unwrap() = cone.into();
    }
    let measured = ogeom_algo::volume_properties(&model, shape, Deflection::default(), T).unwrap();
    assert_eq!(measured.deflection, 0.0, "integrated on the exact surfaces");
    measured.mass
}

/// How far the side face read stands from the frustum's: every end of
/// every chart on a cone in the shape, lifted through the surface and
/// carried back by the placement, from the side between its two ends, and
/// the lowest and highest of them from those ends.
fn off_the_side(model: &Model, shape: &Shape, case: &Case) -> f64 {
    let mut off = 0.0_f64;
    let back = shapes::transform(case.place).map(|t| t.inverse().unwrap());
    let (mut low, mut high) = (f64::INFINITY, f64::NEG_INFINITY);
    for face in explore_unique(model, shape, ShapeType::Face).unwrap() {
        let NodeData::Face(data) = model.node(&face).unwrap().data() else {
            continue;
        };
        let surface = model.geometry().surface(data.surface).unwrap();
        if bare_equal(surface).is_none() {
            continue;
        }
        let placed = face.location().composed(model.datums()).unwrap();
        for edge in explore_unique(model, &face, ShapeType::Edge).unwrap() {
            let edge_data = model.node(&edge).unwrap().data().as_edge().unwrap();
            for representation in &edge_data.representations {
                let (charts, range) = match representation {
                    EdgeRepr::PCurve {
                        curve,
                        range,
                        surface,
                        ..
                    } if *surface == data.surface => (vec![*curve], *range),
                    EdgeRepr::Seam {
                        forward,
                        reversed,
                        range,
                        surface,
                        ..
                    } if *surface == data.surface => (vec![*forward, *reversed], *range),
                    _ => continue,
                };
                for chart in charts {
                    let chart = model.geometry().pcurve(chart).unwrap();
                    for t in [range.0, range.1] {
                        let uv = ogeom_geom::Curve2d::point_at(chart, t, T).unwrap();
                        let mut p = placed.apply(surface.point_at(uv.x, uv.y, T).unwrap());
                        if let Some(back) = &back {
                            p = back.apply(p);
                        }
                        let radius = (case.top - case.base).mul_add(p.z / case.height, case.base);
                        off = off
                            .max((p.x.hypot(p.y) - radius).abs())
                            .max(-p.z)
                            .max(p.z - case.height);
                        low = low.min(p.z);
                        high = high.max(p.z);
                    }
                }
            }
        }
    }
    off.max(low.abs()).max((high - case.height).abs())
}

/// That the side face read is the frustum's.
fn holds_the_side(model: &Model, shape: &Shape, case: &Case) {
    let off = off_the_side(model, shape, case);
    assert!(off < 1e-9, "{}: the side is {off} off", case.name);
}

/// Read `text` deciding its cone trims, with the report.
fn detected(text: &str) -> (Model, Shape, ConeTrimsRead) {
    let (model, shape, _, report) = read_reporting_cone_trims(text, T, ConeTrims::Detect).unwrap();
    (model, shape, report)
}

/// The refusal reading `text` deciding its cone trims.
fn refused(text: &str) -> String {
    read_reporting_cone_trims(text, T, ConeTrims::Detect)
        .unwrap_err()
        .construction()
}

/// That a report says the file's edges told `along`.
fn assert_told(report: ConeTrimsRead, along: ConeTrims, what: &str) {
    assert!(
        report.along == along && report.by == ConeTrimsBy::Edges && report.cones,
        "{what}: {report:?}"
    );
}

/// The current writer's file for a case.
fn shapes_now(name: &str) -> String {
    let case = CASES.iter().find(|c| c.name == name).unwrap();
    let (model, shape) = shapes::frustum(case.base, case.top, case.height, case.wrap, case.place);
    ogeom_io::brep::write(&model, &shape, T).unwrap()
}

fn assert_volume(got: f64, expected: f64, what: &str) {
    assert!(
        (got - expected).abs() <= 1e-9 * expected,
        "{what}: {got} against {expected}"
    );
}

#[test]
fn cones_an_older_writer_stated_along_the_axis_are_told_and_read_as_written() {
    for case in &CASES {
        let text = older(case.name);
        let (model, shape, report) = detected(text);
        assert_told(report, ConeTrims::Axis, case.name);
        let expected = shapes::volume(case.base, case.top, case.height, case.place);
        assert_volume(exact_volume(&model, &shape), expected, case.name);
        holds_the_side(&model, &shape, case);
        // Read as the format states a cone's trims, the same file has
        // another side: what the detection is for.
        let (model, shape) = ogeom_io::brep::read(text, T).unwrap();
        let off = off_the_side(&model, &shape, case);
        assert!(off > 0.1, "{}: misread, the side is {off} off", case.name);
        // The mode alone reads the same.
        let (model, shape, _) =
            ogeom_io::brep::read_with_cone_trims(text, T, ConeTrims::Detect).unwrap();
        assert_volume(exact_volume(&model, &shape), expected, case.name);
    }
    for (name, (b0, t0, h0, _), (b1, t1, h1, _)) in compounds() {
        let (model, shape, report) = detected(older(name));
        assert_told(report, ConeTrims::Axis, name);
        let expected =
            shapes::volume(b0, t0, h0, Place::None) + shapes::volume(b1, t1, h1, Place::None);
        assert_volume(exact_volume(&model, &shape), expected, name);
    }
}

#[test]
fn cones_the_current_writer_states_along_the_generator_are_told_and_read_by_it() {
    for case in &CASES {
        let text = shapes_now(case.name);
        let (model, shape, report) = detected(&text);
        assert_told(report, ConeTrims::Ruling, case.name);
        let expected = shapes::volume(case.base, case.top, case.height, case.place);
        assert_volume(exact_volume(&model, &shape), expected, case.name);
        holds_the_side(&model, &shape, case);
    }
    for (name, first, second) in compounds() {
        let (model, both) = shapes::pair(first, second);
        let text = ogeom_io::brep::write(&model, &both, T).unwrap();
        let (model, shape, report) = detected(&text);
        assert_told(report, ConeTrims::Ruling, name);
        let expected = shapes::volume(first.0, first.1, first.2, Place::None)
            + shapes::volume(second.0, second.1, second.2, Place::None);
        assert_volume(exact_volume(&model, &shape), expected, name);
    }
}

/// The 0.27.0 trimmed frustum with its top circle's chart moved to `v`.
/// Its half angle's tangent is a half: along the axis the top is at 4,
/// along the generator at the square root of 20.
fn top_charted_at(v: &str) -> String {
    let text = older("trimmed");
    let moved = text.replacen("\n1 0 4 1 0\n", &format!("\n1 0 {v} 1 0\n"), 1);
    assert_ne!(moved, text);
    moved
}

#[test]
fn edges_that_fit_different_ways_are_refused_by_name() {
    // The top circle's chart stated along the generator, the seam's still
    // along the axis: each edge fits one way and leaves the other.
    let refusal = refused(&top_charted_at("4.47213595499958"));
    assert!(refusal.contains("disagree"), "{refusal}");
    assert!(refusal.contains("ConeTrims::Axis"), "{refusal}");
}

#[test]
fn an_edge_that_fits_neither_way_is_refused_by_name() {
    let refusal = refused(&top_charted_at("3"));
    assert!(
        refusal.contains("edge") && refusal.contains("whether the cone's trims are read"),
        "{refusal}"
    );
}

#[test]
fn edges_whose_tolerance_lets_both_ways_fit_tell_nothing_and_are_refused() {
    // At a tolerance of one, every edge fits its chart both ways: the
    // top circle read the wrong way is half a unit off.
    let text = older("trimmed");
    let wide = text.replace("\n 1e-7 0 1 0\n", "\n 1 0 1 0\n");
    assert_eq!(wide.matches("\n 1 0 1 0\n").count(), 3);
    let refusal = refused(&wide);
    assert!(refusal.contains("does not tell"), "{refusal}");
    // Asked, it reads either way.
    for trims in [ConeTrims::Ruling, ConeTrims::Axis] {
        ogeom_io::brep::read_with_cone_trims(&wide, T, trims).unwrap();
    }
}

/// The 0.27.0 cone to an apex, its chart's origin moved to half its height
/// so that the apex stands at `v = -3` and tells, and its apex edge placed
/// one along `x` in its wire, its vertex placed one back: the apex stands
/// where it stood, and is weighed there.
#[test]
fn an_apex_whose_edge_is_placed_in_its_wire_is_weighed_where_it_stands() {
    let mut text = older("apex").to_string();
    for (from, to) in [
        (
            "\nLocations 0\n",
            "\nLocations 2\n1\n1 0 0 1\n0 1 0 0\n0 0 1 0\n1\n1 0 0 -1\n0 1 0 0\n0 0 1 0\n",
        ),
        ("\n1 0 0 1 0\n", "\n1 0 -3 1 0\n"),
        (
            "\n1 6.283185307179586 0 0 1\n",
            "\n1 6.283185307179586 -3 0 1\n",
        ),
        ("\n1 0 0 0 1\n", "\n1 0 -3 0 1\n"),
        ("\n1 0 6 1 0\n", "\n1 0 3 1 0\n"),
        (
            "\n10 0 6.283185307179586 0 7\n",
            "\n10 0 6.283185307179586 -3 4\n",
        ),
        (
            "\n3 0 0 6 -0 -0 -1 1 0 0 0 -1 0 0 0.7853981633974483\n",
            "\n3 0 0 3 -0 -0 -1 1 0 0 0 -1 0 3 0.7853981633974483\n",
        ),
        (
            "\n2 1 1 0 0 6.283185307179586\n",
            "\n2 1 1 2 0 6.283185307179586\n",
        ),
        ("\n+11 0 +11 0 *\n", "\n+11 2 +11 2 *\n"),
        ("\n+10 0 +8 0 -7 0 -8 0 *\n", "\n+10 1 +8 0 -7 0 -8 0 *\n"),
    ] {
        assert_eq!(text.matches(from).count(), 1, "{from}");
        text = text.replacen(from, to, 1);
    }
    let (model, shape, report) = detected(&text);
    assert_told(report, ConeTrims::Axis, "a placed apex");
    let expected = core::f64::consts::PI * 36.0 * 6.0 / 3.0;
    assert_volume(exact_volume(&model, &shape), expected, "a placed apex");
}

/// A chart that is no number shows nothing: with the top circle's so, the
/// seam alone still tells, and with every chart so the file does not.
#[test]
fn a_chart_that_is_no_number_shows_no_fit() {
    let (_, _, report) = detected(&top_charted_at("nan"));
    assert_told(report, ConeTrims::Axis, "the top's chart no number");
    let mut text = top_charted_at("nan");
    for line in [
        "\n1 0 0 1 0\n",
        "\n1 6.283185307179586 0 0 1\n",
        "\n1 0 0 0 1\n",
    ] {
        text = text.replacen(line, &line.replacen(" 0 ", " nan ", 1), 1);
    }
    let refusal = refused(&text);
    assert!(refusal.contains("does not tell"), "{refusal}");
}

#[test]
fn cones_whose_edges_state_no_curve_in_space_are_refused() {
    let text = older("trimmed");
    let mut bare = text.to_string();
    let curves = [
        "\n1 1 0 0 6.283185307179586\n",
        "\n1 2 0 0 4.47213595499958\n",
        "\n1 3 0 0 6.283185307179586\n",
    ];
    for curve in curves {
        bare = bare.replacen(curve, "\n", 1);
    }
    let removed: usize = curves.iter().map(|c| c.len() - 1).sum();
    assert_eq!(bare.len() + removed, text.len());
    let refusal = refused(&bare);
    assert!(refusal.contains("does not tell"), "{refusal}");
}

/// A file holding one face with no wire on `surface`.
fn lone_face(surface: &str) -> String {
    format!(
        "\
DBRep_DrawableShape

CASCADE Topology V1, (c) Matra-Datavision
Locations 0
Curve2ds 0
Curves 0
Polygon3D 0
PolygonOnTriangulations 0
Surfaces 1
{surface}
Triangulations 0

TShapes 1
Fa
0 1e-7 1 0

0101000
*

+1 0
"
    )
}

#[test]
fn a_natural_face_on_a_trimmed_cone_is_its_window_and_tells_nothing() {
    let cone = "3 0 0 0 0 0 1 1 0 0 0 1 0 10 0.4636476090008061";
    // Its window is the face, read further or nearer by the cosine.
    let refusal = refused(&lone_face(&format!("10 0 6.283185307179586 -1 5\n{cone}")));
    assert!(refusal.contains("does not tell"), "{refusal}");
    // Left open along the cone, the window is the cone's own either way.
    let open = lone_face(&format!("10 0 3 -2e100 2e100\n{cone}"));
    let (_, _, report) = detected(&open);
    assert_eq!(report.by, ConeTrimsBy::Format);
    assert!(report.cones);
}

#[test]
fn a_file_with_no_trimmed_or_offset_cone_reads_by_the_format() {
    let (model, shape) = shapes::frustum(6.0, 9.0, 3.0, Wrap::Bare, Place::None);
    let text = ogeom_io::brep::write(&model, &shape, T).unwrap();
    let (model, shape, report) = detected(&text);
    assert_eq!(report.along, ConeTrims::Ruling);
    assert_eq!(report.by, ConeTrimsBy::Format);
    assert!(!report.cones);
    let expected = shapes::volume(6.0, 9.0, 3.0, Place::None);
    assert_volume(exact_volume(&model, &shape), expected, "bare");
}

#[test]
fn a_half_angle_too_small_to_move_anything_reads_by_the_format() {
    // A rise of a millionth over 4: the cosine is a rounding from one,
    // and the two readings put no point a tolerance apart.
    let (model, shape) = shapes::frustum(10.0, 10.000_001, 4.0, Wrap::Trimmed, Place::None);
    let text = ogeom_io::brep::write(&model, &shape, T).unwrap();
    let (model, shape, report) = detected(&text);
    assert_eq!(report.along, ConeTrims::Ruling);
    assert_eq!(report.by, ConeTrimsBy::Format);
    assert!(report.cones);
    let expected = shapes::volume(10.0, 10.000_001, 4.0, Place::None);
    assert_volume(exact_volume(&model, &shape), expected, "tiny");
}

#[test]
fn a_way_the_caller_names_is_reported_as_named() {
    for (text, cones) in [(older("trimmed").to_string(), true), {
        let (model, shape) = shapes::frustum(6.0, 9.0, 3.0, Wrap::Bare, Place::None);
        (ogeom_io::brep::write(&model, &shape, T).unwrap(), false)
    }] {
        for along in [ConeTrims::Ruling, ConeTrims::Axis] {
            let (_, _, _, report) = read_reporting_cone_trims(&text, T, along).unwrap();
            assert_eq!(report.along, along);
            assert_eq!(report.by, ConeTrimsBy::Caller);
            assert_eq!(report.cones, cones);
        }
    }
}

/// The 0.27.0 trimmed frustum with every chart on its cone written as the
/// cubic spline of the same line, its `v` stretched by `k`: one along the
/// axis, the secant of the half angle (the square root of 5 over 2) along
/// the generator, so that `k` is 1 as 0.27.0 wrote it.
fn splined(k: f64) -> String {
    let tau = core::f64::consts::TAU;
    let cubic = |from: (f64, f64), to: (f64, f64), end: f64| {
        let pole = |i: f64| {
            let (u, v) = (
                (to.0 - from.0).mul_add(i / 3.0, from.0),
                (to.1 - from.1).mul_add(i / 3.0, from.1),
            );
            format!("{u:?} {:?}", v * k)
        };
        format!(
            "\n7 0 0 3 4 2 {} {} {} {}\n 0 4 {end:?} 4\n",
            pole(0.0),
            pole(1.0),
            pole(2.0),
            pole(3.0)
        )
    };
    let mut text = older("trimmed").to_string();
    for (line, spline) in [
        ("\n1 0 0 1 0\n", cubic((0.0, 0.0), (tau, 0.0), tau)),
        (
            "\n1 6.283185307179586 0 0 1\n",
            cubic((tau, 0.0), (tau, 4.0), 4.0),
        ),
        ("\n1 0 0 0 1\n", cubic((0.0, 0.0), (0.0, 4.0), 4.0)),
        ("\n1 0 4 1 0\n", cubic((0.0, 4.0), (tau, 4.0), tau)),
    ] {
        assert_eq!(text.matches(line).count(), 1, "{line}");
        text = text.replacen(line, &spline, 1);
    }
    text
}

/// The top circle's chart as a spline of many quadratic spans, each knot
/// inside double: every span is a stretch of its own, bounded by its own
/// control points alone. Walking all of them for each would take the
/// square of their count.
#[test]
fn a_chart_of_many_spans_is_weighed_span_by_span() {
    let spans = 20_000_u32;
    let tau = core::f64::consts::TAU;
    let step = tau / f64::from(spans);
    let mut poles = String::new();
    for i in 0..=2 * spans {
        poles.push_str(&format!("{:?} 4 ", f64::from(i) * step / 2.0));
    }
    let mut knots = String::from("0 3 ");
    for i in 1..spans {
        knots.push_str(&format!("{:?} 2 ", f64::from(i) * step));
    }
    knots.push_str(&format!("{tau:?} 3"));
    let chart = format!(
        "\n7 0 0 2 {} {} {poles}\n{knots}\n",
        2 * spans + 1,
        spans + 1
    );
    let text = older("trimmed").replacen("\n1 0 4 1 0\n", &chart, 1);
    let (model, shape, report) = detected(&text);
    assert_told(report, ConeTrims::Axis, "many spans");
    let case = &CASES[0];
    let expected = shapes::volume(case.base, case.top, case.height, case.place);
    assert_volume(exact_volume(&model, &shape), expected, "many spans");
}

#[test]
fn charts_written_as_splines_are_weighed_over_their_whole_range() {
    // A cubic is no line to the reader: each edge is weighed by the
    // bound on its second derivative, the circles' cut thousands of times.
    let case = &CASES[0];
    let expected = shapes::volume(case.base, case.top, case.height, case.place);
    for (k, along) in [
        (1.0, ConeTrims::Axis),
        (5.0_f64.sqrt() / 2.0, ConeTrims::Ruling),
    ] {
        let (model, shape, report) = detected(&splined(k));
        assert_told(report, along, "splined");
        assert_volume(exact_volume(&model, &shape), expected, "splined");
        holds_the_side(&model, &shape, case);
    }
}

/// The frustum with a slab cut off its top on a slant: an ellipse on its
/// side, charted by a spline, beside its circles and its seam. The
/// booleans come with the `iges-csg` feature.
#[cfg(feature = "iges-csg")]
#[test]
fn a_cone_cut_on_a_slant_is_told_either_way() {
    let (model, cut) = shapes::cut_frustum(Wrap::Nested);
    let expected = exact_volume(&model, &cut);
    let now = ogeom_io::brep::write(&model, &cut, T).unwrap();
    for (text, along) in [
        (now.as_str(), ConeTrims::Ruling),
        (older("cut"), ConeTrims::Axis),
    ] {
        let (model, shape, report) = detected(text);
        assert_told(report, along, "cut");
        assert_volume(exact_volume(&model, &shape), expected, "cut");
    }
}

#[test]
fn an_edge_that_leaves_its_curve_only_between_its_ends_is_refused_by_name() {
    // The top circle's chart a cubic from height 4 round to height 4, as
    // 0.27.0 states it, its middle poles at 5: on the circle at its two
    // ends, three eighths of a unit above it half way round.
    let tau = core::f64::consts::TAU;
    let bulge = format!(
        "\n7 0 0 3 4 2 0 4 {:?} 5 {:?} 5 {tau:?} 4\n 0 4 {tau:?} 4\n",
        tau / 3.0,
        2.0 * tau / 3.0
    );
    let text = older("trimmed").replacen("\n1 0 4 1 0\n", &bulge, 1);
    let refusal = refused(&text);
    assert!(
        refusal.contains("edge") && refusal.contains("whether the cone's trims are read"),
        "{refusal}"
    );
}

/// Each file 0.27.0 wrote, read deciding its cone trims and then written
/// and read again, holds the volume of its frusta in closed form either
/// time, as measured: a face on a trimmed cone, or on an offset of one, is
/// integrated on the cone it is at every parameter, whichever way its
/// charts are written.
#[test]
fn a_file_read_deciding_its_trims_and_written_again_keeps_its_volume() {
    let measured = |model: &Model, shape: &Shape, what: &str| {
        let found = ogeom_algo::volume_properties(model, shape, Deflection::default(), T).unwrap();
        assert_eq!(found.deflection, 0.0, "{what}: integrated, not meshed");
        found.mass
    };
    let mut expected: Vec<(&str, f64)> = CASES
        .iter()
        .map(|c| (c.name, shapes::volume(c.base, c.top, c.height, c.place)))
        .collect();
    for (name, (b0, t0, h0, _), (b1, t1, h1, _)) in compounds() {
        let both =
            shapes::volume(b0, t0, h0, Place::None) + shapes::volume(b1, t1, h1, Place::None);
        expected.push((name, both));
    }
    for (name, volume) in expected {
        let (model, shape, _) = detected(older(name));
        assert_volume(measured(&model, &shape, name), volume, name);
        let text = ogeom_io::brep::write(&model, &shape, T).unwrap();
        let (model, shape) = ogeom_io::brep::read(&text, T).unwrap();
        assert_volume(measured(&model, &shape, name), volume, name);
    }
}
