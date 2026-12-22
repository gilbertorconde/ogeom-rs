//! Reading DXF drawings as typed curves: arcs, circles, bulged and closed
//! polylines, units and dashed layers; and writing them back as R2000.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI, TAU};
use ogeom_core::{FastMap, FastSet};
use ogeom_io::dxf::{
    DxfCurve, DxfEntities, DxfEntity, DxfItem, DxfLabel, DxfLayer, DxfOut, DxfShape, DxfText,
    DxfUnit, read_dxf, read_dxf_entities, write_dxf_entities,
};
use ogeom_math::{Point2, Vector2};

const REPRO: &str = "0\nSECTION\n2\nENTITIES\n0\nCIRCLE\n8\n0\n10\n0.0\n20\n0.0\n40\n5.0\n0\nARC\n8\n0\n10\n20.0\n20\n0.0\n40\n4.0\n50\n0.0\n51\n90.0\n0\nLWPOLYLINE\n8\n0\n90\n2\n70\n1\n10\n40.0\n20\n0.0\n42\n1.0\n10\n50.0\n20\n0.0\n42\n1.0\n0\nPOLYLINE\n8\n0\n66\n1\n10\n0.0\n20\n0.0\n30\n0.0\n70\n0\n0\nVERTEX\n8\n0\n10\n5.0\n20\n5.0\n0\nVERTEX\n8\n0\n10\n15.0\n20\n5.0\n0\nSEQEND\n0\nENDSEC\n0\nEOF\n";

#[test]
fn circles_arcs_and_bulged_closed_polylines_read_as_written() {
    let d = read_dxf_entities(REPRO).unwrap();
    assert_eq!(d.entities.len(), 4);
    assert!(matches!(d.entities[0].curve, DxfCurve::Circle { radius, .. } if radius == 5.0));
    assert!(matches!(d.entities[1].curve,
        DxfCurve::Arc { radius, start_angle, end_angle, .. }
            if radius == 4.0 && start_angle == 0.0 && (end_angle - FRAC_PI_2).abs() < 1e-12));
    let DxfCurve::Polyline { vertices, closed } = &d.entities[2].curve else {
        panic!("{:?}", d.entities[2]);
    };
    assert!(*closed);
    assert_eq!(
        vertices.iter().map(|v| v.1).collect::<Vec<_>>(),
        vec![1.0, 1.0]
    );
    let DxfCurve::Polyline { vertices, closed } = &d.entities[3].curve else {
        panic!("{:?}", d.entities[3]);
    };
    assert!(!*closed);
    assert_eq!(
        vertices.iter().map(|v| (v.0.x, v.0.y)).collect::<Vec<_>>(),
        vec![(5.0, 5.0), (15.0, 5.0)]
    );
    // The polyline reader does not take the header's point for a vertex.
    assert_eq!(read_dxf(REPRO).unwrap().visible.last().unwrap().len(), 2);
    assert_eq!(d.insunits, None);
}

#[test]
fn the_header_names_the_units() {
    let text = format!("0\nSECTION\n2\nHEADER\n9\n$INSUNITS\n70\n1\n0\nENDSEC\n{REPRO}");
    let d = read_dxf_entities(&text).unwrap();
    assert_eq!(d.insunits, Some(1));
    assert_eq!(d.unit_mm, Some(25.4));
    assert_eq!(d.entities.len(), 4);
}

#[test]
fn a_dashed_layer_draws_hidden_lines() {
    let text = "0\nSECTION\n2\nTABLES\n0\nTABLE\n2\nLAYER\n0\nLAYER\n2\nBACK\n70\n0\n6\nDASHED\n0\nENDTAB\n0\nENDSEC\n0\nSECTION\n2\nENTITIES\n0\nLINE\n8\nBACK\n10\n0.0\n20\n0.0\n11\n1.0\n21\n0.0\n0\nLINE\n8\nFRONT\n10\n0.0\n20\n1.0\n11\n1.0\n21\n1.0\n0\nENDSEC\n0\nEOF\n";
    let d = read_dxf_entities(text).unwrap();
    assert!(d.entities[0].hidden);
    assert!(!d.entities[1].hidden);
    assert_eq!(d.entities[1].layer, "FRONT");
}

#[test]
fn an_arc_seen_from_below_is_mirrored_into_the_drawing() {
    let text = "0\nSECTION\n2\nENTITIES\n0\nARC\n8\n0\n10\n3.0\n20\n0.0\n40\n1.0\n50\n0.0\n51\n90.0\n210\n0.0\n220\n0.0\n230\n-1.0\n0\nENDSEC\n0\nEOF\n";
    let d = read_dxf_entities(text).unwrap();
    let DxfCurve::Arc {
        centre,
        start_angle,
        end_angle,
        ..
    } = d.entities[0].curve
    else {
        panic!("{:?}", d.entities[0]);
    };
    assert_eq!((centre.x, centre.y), (-3.0, 0.0));
    assert!((start_angle - FRAC_PI_2).abs() < 1e-12);
    assert!((end_angle - PI).abs() < 1e-12);
}

#[test]
fn text_seen_from_below_is_mirrored_and_its_escapes_read() {
    let text = "0\nSECTION\n2\nENTITIES\n0\nTEXT\n8\nNOTES\n10\n2.0\n20\n1.0\n40\n3.5\n1\n\\U+00D812 \\x\n50\n30.0\n210\n0.0\n220\n0.0\n230\n-1.0\n0\nENDSEC\n0\nEOF\n";
    let d = read_dxf_entities(text).unwrap();
    assert!(d.entities.is_empty());
    let label = &d.texts[0];
    assert_eq!(label.layer, "NOTES");
    assert_eq!((label.text.at.x, label.text.at.y), (-2.0, 1.0));
    assert_eq!(label.text.height, 3.5);
    assert!((label.text.angle - 5.0 * PI / 6.0).abs() < 1e-12);
    assert_eq!(label.text.text, "\u{d8}12 \\x");
}

fn layer(name: &str, dashed: bool) -> DxfLayer {
    DxfLayer {
        name: name.into(),
        dashed,
    }
}

fn curve(layer: usize, curve: DxfCurve) -> DxfItem {
    DxfItem {
        layer,
        shape: DxfShape::Curve(curve),
    }
}

/// One of every entity the writer takes, on three layers.
fn every_entity() -> (Vec<DxfLayer>, Vec<DxfItem>) {
    let layers = vec![
        layer("VISIBLE", false),
        layer("HIDDEN", true),
        layer("Notes and dims", false),
    ];
    let p = Point2::new;
    let items = vec![
        curve(
            0,
            DxfCurve::Line {
                start: p(0.1, -2.5),
                end: p(1.0 / 3.0, 7.0e5),
            },
        ),
        curve(
            0,
            DxfCurve::Circle {
                centre: p(12.0, 4.0),
                radius: 6.0,
            },
        ),
        curve(
            1,
            DxfCurve::Arc {
                centre: p(-3.0, 2.0),
                radius: 2.5,
                start_angle: 0.3,
                end_angle: 2.0 * PI / 3.0 + 1.0,
            },
        ),
        curve(
            1,
            DxfCurve::Ellipse {
                centre: p(5.0, 5.0),
                major: Vector2::new(3.0, 4.0),
                ratio: 0.4,
                start_param: 0.25,
                end_param: 4.5,
            },
        ),
        curve(
            0,
            DxfCurve::Polyline {
                vertices: vec![
                    (p(0.0, 0.0), 0.0),
                    (p(10.0, 0.0), (FRAC_PI_2 / 4.0).tan()),
                    (p(10.0, 10.0), -0.5),
                    (p(0.0, 10.0), 0.0),
                ],
                closed: true,
            },
        ),
        // A rational quadratic: a quarter circle and a line, clamped.
        curve(
            0,
            DxfCurve::Spline {
                degree: 2,
                knots: vec![0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0],
                control_points: vec![p(1.0, 0.0), p(1.0, 1.0), p(0.0, 1.0), p(-2.0, 1.0)],
                weights: Some(vec![1.0, FRAC_PI_4.cos(), 1.0, 1.0]),
                closed: false,
            },
        ),
        curve(
            1,
            DxfCurve::Spline {
                degree: 3,
                knots: Vec::new(),
                control_points: vec![p(0.0, 0.0), p(1.0, 2.0), p(3.0, -1.0), p(4.0, 0.5)],
                weights: None,
                closed: false,
            },
        ),
        DxfItem {
            layer: 2,
            shape: DxfShape::Text(DxfText {
                at: p(20.0, -4.0),
                height: 2.5,
                angle: 0.1,
                text: " \u{d8}12 \u{b1}0.1 %%d 50% \\U+0041 \u{2300} ".into(),
            }),
        },
    ];
    (layers, items)
}

fn close(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-9
}

fn points_close(a: &[Point2], b: &[Point2]) -> bool {
    a.len() == b.len() && a.iter().zip(b).all(|(p, q)| p.distance(*q) <= 1e-9)
}

fn reals_close(a: &[f64], b: &[f64]) -> bool {
    a.len() == b.len() && a.iter().zip(b).all(|(x, y)| close(*x, *y))
}

/// The same curve, to 1e-9 in every number.
fn same_curve(a: &DxfCurve, b: &DxfCurve) -> bool {
    match (a, b) {
        (DxfCurve::Line { start, end }, DxfCurve::Line { start: s, end: e }) => {
            points_close(&[*start, *end], &[*s, *e])
        }
        (
            DxfCurve::Circle { centre, radius },
            DxfCurve::Circle {
                centre: c,
                radius: r,
            },
        ) => centre.distance(*c) <= 1e-9 && close(*radius, *r),
        (
            DxfCurve::Arc {
                centre,
                radius,
                start_angle,
                end_angle,
            },
            DxfCurve::Arc {
                centre: c,
                radius: r,
                start_angle: s,
                end_angle: e,
            },
        ) => {
            centre.distance(*c) <= 1e-9
                && reals_close(&[*radius, *start_angle, *end_angle], &[*r, *s, *e])
        }
        (
            DxfCurve::Ellipse {
                centre,
                major,
                ratio,
                start_param,
                end_param,
            },
            DxfCurve::Ellipse {
                centre: c,
                major: m,
                ratio: r,
                start_param: s,
                end_param: e,
            },
        ) => {
            centre.distance(*c) <= 1e-9
                && reals_close(
                    &[major.x, major.y, *ratio, *start_param, *end_param],
                    &[m.x, m.y, *r, *s, *e],
                )
        }
        (
            DxfCurve::Polyline { vertices, closed },
            DxfCurve::Polyline {
                vertices: v,
                closed: c,
            },
        ) => {
            closed == c
                && vertices.len() == v.len()
                && vertices
                    .iter()
                    .zip(v)
                    .all(|(a, b)| a.0.distance(b.0) <= 1e-9 && close(a.1, b.1))
        }
        (
            DxfCurve::Spline {
                degree,
                knots,
                control_points,
                weights,
                closed,
            },
            DxfCurve::Spline {
                degree: d,
                knots: k,
                control_points: p,
                weights: w,
                closed: c,
            },
        ) => {
            degree == d
                && closed == c
                && reals_close(knots, k)
                && points_close(control_points, p)
                && match (weights, w) {
                    (None, None) => true,
                    (Some(a), Some(b)) => reals_close(a, b),
                    _ => false,
                }
        }
        _ => false,
    }
}

#[test]
fn every_entity_written_reads_back_as_itself() {
    let (layers, items) = every_entity();
    for (unit, insunits, mm) in [
        (DxfUnit::Millimetre, 4, Some(1.0)),
        (DxfUnit::Inch, 1, Some(25.4)),
        (DxfUnit::Unitless, 0, None),
    ] {
        let text = write_dxf_entities(&DxfOut {
            unit,
            layers: &layers,
            items: &items,
        })
        .unwrap();
        assert!(text.is_ascii());
        let d = read_dxf_entities(&text).unwrap();
        assert_eq!(d.insunits, Some(insunits));
        assert_eq!(d.unit_mm, mm);

        let curves: Vec<&DxfItem> = items
            .iter()
            .filter(|i| matches!(i.shape, DxfShape::Curve(_)))
            .collect();
        assert_eq!(d.entities.len(), curves.len());
        for (read, item) in d.entities.iter().zip(&curves) {
            let DxfShape::Curve(written) = &item.shape else {
                unreachable!()
            };
            assert!(
                same_curve(&read.curve, written),
                "{read:?}\nagainst {written:?}"
            );
            assert_eq!(read.layer, layers[item.layer].name);
            assert_eq!(read.hidden, layers[item.layer].dashed);
        }

        let DxfShape::Text(written) = &items[7].shape else {
            unreachable!()
        };
        let read = &d.texts[0];
        assert_eq!(read.layer, "Notes and dims");
        assert_eq!(read.text.text, written.text);
        assert!(read.text.at.distance(written.at) <= 1e-9);
        assert!(close(read.text.height, written.height));
        assert!(close(read.text.angle, written.angle));
    }
}

#[test]
fn a_bulge_reads_back_as_the_arc_it_was_made_from() {
    // A slot's end: a line, then a counter-clockwise half circle of radius
    // 2 about (10, 2), then a clockwise quarter of radius 3 about (10, 7).
    let p = Point2::new;
    let half = (PI / 4.0).tan();
    let quarter = -(FRAC_PI_2 / 4.0).tan();
    let written = vec![
        (p(0.0, 0.0), 0.0),
        (p(10.0, 0.0), half),
        (p(10.0, 4.0), quarter),
        (p(7.0, 7.0), 0.0),
    ];
    let text = write_dxf_entities(&DxfOut {
        unit: DxfUnit::Millimetre,
        layers: &[layer("0", false)],
        items: &[curve(
            0,
            DxfCurve::Polyline {
                vertices: written,
                closed: false,
            },
        )],
    })
    .unwrap();
    let d = read_dxf_entities(&text).unwrap();
    let DxfCurve::Polyline { vertices, closed } = &d.entities[0].curve else {
        panic!("{:?}", d.entities[0]);
    };
    assert!(!*closed);
    assert_eq!(vertices.len(), 4);

    // The arc a bulge b draws from a to c: included angle 4 atan b,
    // counter-clockwise when b > 0, centre on the chord's bisector.
    let arc = |a: Point2, c: Point2, b: f64| {
        let theta = 4.0 * b.atan();
        let chord = c - a;
        let radius = chord.magnitude() / (2.0 * (theta / 2.0).sin());
        let mid = a + chord * 0.5;
        let normal = Vector2::new(-chord.y, chord.x) * (1.0 / chord.magnitude());
        let offset = radius * (theta / 2.0).cos();
        (mid + normal * offset, radius.abs(), theta)
    };
    assert_eq!(vertices[0].1, 0.0);
    let (centre, radius, sweep) = arc(vertices[1].0, vertices[2].0, vertices[1].1);
    assert!(centre.distance(p(10.0, 2.0)) <= 1e-9, "{centre:?}");
    assert!(close(radius, 2.0) && close(sweep, PI));
    let (centre, radius, sweep) = arc(vertices[2].0, vertices[3].0, vertices[2].1);
    assert!(centre.distance(p(10.0, 7.0)) <= 1e-9, "{centre:?}");
    assert!(close(radius, 3.0) && close(sweep, -FRAC_PI_2));
    assert_eq!(vertices[3].1, 0.0);
}

/// A record: its kind and its pairs.
type Record = (String, Vec<(i32, String)>);

/// The file's records by section, each section's pairs before its first
/// record (the HEADER's variables) first.
fn sections(text: &str) -> Vec<(String, Vec<Record>)> {
    let lines: Vec<&str> = text.lines().collect();
    let pairs: Vec<(i32, String)> = lines
        .chunks(2)
        .map(|c| (c[0].trim().parse().unwrap(), c[1].to_string()))
        .collect();
    let mut out: Vec<(String, Vec<Record>)> = Vec::new();
    let mut k = 0;
    while k < pairs.len() {
        assert_eq!(pairs[k].0, 0, "every record starts with group 0");
        match pairs[k].1.as_str() {
            "SECTION" => {
                assert_eq!(pairs[k + 1].0, 2);
                out.push((pairs[k + 1].1.clone(), vec![(String::new(), Vec::new())]));
                k += 1;
            }
            "EOF" => {
                assert_eq!(k + 1, pairs.len(), "EOF ends the file");
                break;
            }
            kind => out
                .last_mut()
                .unwrap()
                .1
                .push((kind.to_string(), Vec::new())),
        }
        k += 1;
        while k < pairs.len() && pairs[k].0 != 0 {
            let record = out.last_mut().unwrap().1.last_mut().unwrap();
            record.1.push(pairs[k].clone());
            k += 1;
        }
    }
    for (_, records) in &mut out {
        assert_eq!(records.last().unwrap().0, "ENDSEC");
        records.pop();
    }
    out
}

fn group(pairs: &[(i32, String)], code: i32) -> Option<&str> {
    pairs.iter().find(|p| p.0 == code).map(|p| p.1.as_str())
}

#[test]
fn a_typed_drawing_keeps_exact_curves_and_mixed_linetypes_on_one_layer() {
    let p = Point2::new;
    let entity = |layer: &str, hidden, curve| DxfEntity {
        layer: layer.into(),
        hidden,
        curve,
    };
    let drawing = DxfEntities {
        insunits: Some(6),
        unit_mm: Some(1000.0),
        entities: vec![
            entity(
                "Cut",
                false,
                DxfCurve::Line {
                    start: p(-2.0, 1.0),
                    end: p(3.0, 4.0),
                },
            ),
            entity(
                "CUT",
                true,
                DxfCurve::Arc {
                    centre: p(3.0, -4.0),
                    radius: 2.5,
                    start_angle: 3.0 * FRAC_PI_2,
                    end_angle: FRAC_PI_4,
                },
            ),
            entity(
                "Cut",
                false,
                DxfCurve::Circle {
                    centre: p(-7.0, 2.0),
                    radius: 0.125,
                },
            ),
            entity(
                "Rim",
                false,
                DxfCurve::Ellipse {
                    centre: p(6.0, 1.0),
                    major: Vector2::new(-3.0, 4.0),
                    ratio: 0.5,
                    start_param: 0.25,
                    end_param: 2.75,
                },
            ),
            // Clamped rational quadratic spanning a quarter of the unit circle.
            entity(
                "Rim",
                false,
                DxfCurve::Spline {
                    degree: 2,
                    knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
                    control_points: vec![p(1.0, 0.0), p(1.0, 1.0), p(0.0, 1.0)],
                    weights: Some(vec![1.0, core::f64::consts::FRAC_1_SQRT_2, 1.0]),
                    closed: false,
                },
            ),
        ],
        texts: vec![DxfLabel {
            layer: "Notes".into(),
            text: DxfText {
                at: p(1.0, 2.0),
                height: 0.5,
                angle: FRAC_PI_2,
                text: "Section A".into(),
            },
        }],
    };
    let file = drawing.to_dxf().unwrap();
    assert_eq!(file, drawing.to_dxf().unwrap());
    assert_eq!(read_dxf_entities(&file).unwrap(), drawing);

    // Hand-written DXF groups, independent of the reader. Omit only handles
    // and ownership, which depend on the number of table entries.
    let sections = sections(&file);
    let layers: Vec<_> = sections[2].1.iter().filter(|r| r.0 == "LAYER").collect();
    let names: Vec<_> = layers.iter().map(|r| group(&r.1, 2).unwrap()).collect();
    assert_eq!(names, ["0", "Cut", "Rim", "Notes"]);
    assert_eq!(group(&layers[1].1, 6), Some("CONTINUOUS"));
    let record = |kind: &str| {
        let (_, pairs) = sections[4].1.iter().find(|r| r.0 == kind).unwrap();
        let mut groups = String::new();
        for (code, value) in pairs {
            if !matches!(*code, 5 | 330) {
                use std::fmt::Write;
                writeln!(groups, "{code}\n{value}").unwrap();
            }
        }
        groups
    };
    // CCW across zero: 270 to 45 degrees, not the complementary arc.
    assert_eq!(
        record("ARC"),
        "100\nAcDbEntity\n8\nCUT\n6\nDASHED\n100\nAcDbCircle\n\
         10\n3.0\n20\n-4.0\n30\n0.0\n40\n2.5\n100\nAcDbArc\n50\n270.0\n51\n45.0\n"
    );
    assert_eq!(
        record("SPLINE"),
        "100\nAcDbEntity\n8\nRim\n100\nAcDbSpline\n210\n0.0\n220\n0.0\n230\n1.0\n\
         70\n12\n71\n2\n72\n6\n73\n3\n74\n0\n\
         42\n0.0000001\n43\n0.0000001\n\
         40\n0.0\n40\n0.0\n40\n0.0\n40\n1.0\n40\n1.0\n40\n1.0\n\
         41\n1.0\n41\n0.7071067811865476\n41\n1.0\n\
         10\n1.0\n20\n0.0\n30\n0.0\n10\n1.0\n20\n1.0\n30\n0.0\n10\n0.0\n20\n1.0\n30\n0.0\n"
    );
}

#[test]
fn a_typed_drawing_refuses_unrepresentable_fields_by_name() {
    let mut drawing = read_dxf_entities(REPRO).unwrap();
    assert_eq!(
        read_dxf_entities(&drawing.to_dxf().unwrap()).unwrap(),
        drawing
    );
    drawing.insunits = Some(999);
    assert!(
        drawing
            .to_dxf()
            .unwrap_err()
            .to_string()
            .contains("$INSUNITS")
    );
    drawing.insunits = Some(4);
    assert!(
        drawing
            .to_dxf()
            .unwrap_err()
            .to_string()
            .contains("unit_mm")
    );
    drawing.insunits = None;
    drawing.unit_mm = Some(25.4);
    assert!(
        drawing
            .to_dxf()
            .unwrap_err()
            .to_string()
            .contains("unit_mm")
    );
    drawing.unit_mm = None;
    drawing.entities[0].layer = "Hidden".into();
    assert!(drawing.to_dxf().unwrap_err().to_string().contains("HIDDEN"));
    drawing.entities[0].hidden = true;
    for (curve, reason) in [
        (
            DxfCurve::Circle {
                centre: Point2::new(f64::NAN, 1.0),
                radius: 1.0,
            },
            "circle",
        ),
        (
            DxfCurve::Arc {
                centre: Point2::new(0.0, 0.0),
                radius: 1.0,
                start_angle: f64::MAX,
                end_angle: PI,
            },
            "arc",
        ),
        (
            DxfCurve::Spline {
                degree: usize::MAX,
                knots: vec![0.0, 1.0],
                control_points: vec![Point2::new(0.0, 0.0), Point2::new(1.0, 0.0)],
                weights: None,
                closed: false,
            },
            "degree",
        ),
        (
            DxfCurve::Spline {
                degree: 1,
                knots: vec![0.0; 4],
                control_points: vec![Point2::new(0.0, 0.0), Point2::new(1.0, 0.0)],
                weights: None,
                closed: false,
            },
            "knot",
        ),
    ] {
        drawing.entities[0].curve = curve;
        let error = drawing.to_dxf().unwrap_err().to_string();
        assert!(error.contains(reason), "{error}");
    }
}

fn read_records(records: &str) -> ogeom_core::OgeomResult<DxfEntities> {
    read_dxf_entities(&format!(
        "0\nSECTION\n2\nENTITIES\n{records}0\nENDSEC\n0\nEOF\n"
    ))
}

#[test]
fn skipped_entities_do_not_impose_a_plane_on_the_drawing() {
    let drawing = read_records(
        "0\nINSERT\n210\n1\n0\nMTEXT\n220\n1\n0\nDIMENSION\n230\n0\n0\nHATCH\n210\n1\n\
         0\nCIRCLE\n10\n1\n20\n2\n40\n3\n",
    )
    .unwrap();
    assert_eq!(drawing.entities.len(), 1);
    assert_eq!(
        drawing.entities[0].curve,
        DxfCurve::Circle {
            centre: Point2::new(1.0, 2.0),
            radius: 3.0,
        }
    );
}

#[test]
fn an_axial_normal_allows_roundoff_but_not_a_tilt() {
    let arc = "0\nARC\n10\n1\n20\n2\n40\n3\n50\n0\n51\n90\n";
    let noisy = read_records(&format!("{arc}210\n1e-16\n220\n-1e-16\n230\n1\n")).unwrap();
    assert_eq!(
        noisy.entities[0].curve,
        DxfCurve::Arc {
            centre: Point2::new(1.0, 2.0),
            radius: 3.0,
            start_angle: 0.0,
            end_angle: FRAC_PI_2,
        }
    );
    let tilted = read_records(&format!("{arc}210\n2e-12\n230\n1\n")).unwrap_err();
    assert!(tilted.to_string().contains("ARC"));
}

#[test]
fn line_endpoints_are_world_coordinates_regardless_of_thickness_direction() {
    for normal in ["210\n0\n220\n0\n230\n-1\n", "210\n1\n220\n0\n230\n0\n"] {
        let drawing = read_records(&format!(
            "0\nLINE\n10\n2\n20\n3\n30\n4\n11\n5\n21\n6\n31\n4\n{normal}"
        ))
        .unwrap();
        assert_eq!(
            drawing.entities[0].curve,
            DxfCurve::Line {
                start: Point2::new(2.0, 3.0),
                end: Point2::new(5.0, 6.0),
            }
        );
    }
}

#[test]
fn malformed_plane_groups_are_not_absent_groups() {
    for code in [30, 31, 210, 220, 230] {
        let error = read_records(&format!(
            "0\nLINE\n10\n0\n20\n0\n11\n2\n21\n3\n{code}\nbad\n"
        ))
        .unwrap_err()
        .to_string();
        assert!(
            error.contains("LINE") && error.contains(&code.to_string()),
            "{error}"
        );
    }
}

#[test]
fn polyline_mesh_flags_and_vertex_elevations_cannot_be_flattened() {
    let polyline = |flags, z: &str| {
        read_records(&format!(
            "0\nPOLYLINE\n70\n{flags}\n0\nVERTEX\n10\n1\n20\n0\n\
             0\nVERTEX\n10\n2\n20\n1\n30\n{z}\n0\nSEQEND\n"
        ))
    };
    for flags in [8, 16, 64] {
        let error = polyline(flags, "0").unwrap_err().to_string();
        assert!(
            error.contains("POLYLINE") && error.contains("3D"),
            "{error}"
        );
    }
    for z in ["7", "bad", "NaN"] {
        assert!(polyline(0, z).unwrap_err().to_string().contains("VERTEX"));
    }
}

#[test]
fn spline_elevation_belongs_to_the_defining_points() {
    let drawing = read_records(
        "0\nSPLINE\n71\n1\n40\n0\n40\n0\n40\n1\n40\n1\n\
         10\n1\n20\n2\n30\n5\n10\n3\n20\n4\n30\n5\n11\n1\n21\n2\n11\n3\n21\n4\n",
    )
    .unwrap();
    assert_eq!(
        drawing.entities[0].curve,
        DxfCurve::Spline {
            degree: 1,
            knots: vec![0.0, 0.0, 1.0, 1.0],
            control_points: vec![Point2::new(1.0, 2.0), Point2::new(3.0, 4.0)],
            weights: None,
            closed: false,
        }
    );
}

#[test]
fn fit_spline_tangents_must_lie_in_the_plane() {
    for tangent in ["12\n1\n22\n0\n32\n1\n", "13\n1\n23\n0\n33\n1\n"] {
        let error = read_records(&format!(
            "0\nSPLINE\n71\n3\n{tangent}11\n1\n21\n2\n11\n3\n21\n4\n"
        ))
        .unwrap_err()
        .to_string();
        assert!(error.contains("SPLINE") && error.contains("XY"), "{error}");
    }
}

#[test]
fn a_space_curve_cannot_enter_a_planar_round_trip() {
    for (kind, data) in [
        ("LINE", "10\n0\n20\n0\n11\n1\n21\n2\n31\n3\n"),
        ("ARC", "10\n0\n20\n0\n40\n2\n50\n0\n51\n90\n210\n1\n"),
        ("ELLIPSE", "10\n0\n20\n0\n11\n1\n21\n0\n31\n2\n40\n0.5\n"),
        (
            "SPLINE",
            "71\n1\n40\n0\n40\n0\n40\n1\n40\n1\n10\n0\n20\n0\n30\n1\n10\n1\n20\n1\n",
        ),
    ] {
        let file = format!("0\nSECTION\n2\nENTITIES\n0\n{kind}\n{data}0\nENDSEC\n0\nEOF\n");
        let error = read_dxf_entities(&file).unwrap_err().to_string();
        assert!(error.contains(kind) && error.contains("XY"), "{error}");
    }
}

#[test]
fn layer_plot_style_is_the_default_normal_placeholder() {
    let mut drawing = read_dxf_entities(REPRO).unwrap();
    drawing.entities[0].layer = "Contour".into();
    let file = drawing.to_dxf().unwrap();
    let parts = sections(&file);
    let objects = &parts[5].1[1..];
    let root = group(&objects[0].1, 5).unwrap();
    let styles = objects
        .iter()
        .find(|r| r.0 == "ACDBDICTIONARYWDFLT")
        .unwrap();
    let dict = group(&styles.1, 5).unwrap();
    let placeholder = objects.iter().find(|r| r.0 == "ACDBPLACEHOLDER").unwrap();
    let normal = group(&placeholder.1, 5).unwrap();
    assert!(file.contains(&format!("3\nACAD_PLOTSTYLENAME\n350\n{dict}\n")));
    assert!(file.contains(&format!(
        "330\n{root}\n100\nAcDbDictionary\n281\n1\n3\nNormal\n350\n{normal}\n\
         100\nAcDbDictionaryWithDefault\n340\n{normal}\n"
    )));
    assert_eq!(group(&placeholder.1, 330), Some(dict));
    for (_, layer) in parts[2].1.iter().filter(|r| r.0 == "LAYER") {
        assert_eq!(group(layer, 370), Some("-3"));
        assert_eq!(group(layer, 390), Some(normal));
    }
    assert!(file.contains(&format!(
        "100\nAcDbLayerTableRecord\n2\n0\n70\n0\n62\n7\n6\nCONTINUOUS\n370\n-3\n390\n{normal}\n"
    )));
}

#[test]
fn space_records_and_layouts_point_to_each_other_in_ac1015() {
    let file = DxfEntities::default().to_dxf().unwrap();
    let parts = sections(&file);
    let objects = &parts[5].1[1..];
    let root = &objects[0].1;
    let entry = root.windows(2).find(|p| p[0].1 == "ACAD_LAYOUT").unwrap();
    let dict = &entry[1].1;
    let layouts = objects
        .iter()
        .find(|r| group(&r.1, 5) == Some(dict))
        .unwrap();
    assert_eq!(layouts.0, "DICTIONARY");
    assert_eq!(group(&layouts.1, 330), group(root, 5));
    for (space, name, tab) in [("*Model_Space", "Model", 0), ("*Paper_Space", "Layout1", 1)] {
        let block = parts[2]
            .1
            .iter()
            .find(|r| group(&r.1, 2) == Some(space))
            .unwrap();
        let id = group(&block.1, 5).unwrap();
        assert_eq!(group(&block.1, 70), None);
        let layout = group(&block.1, 340).unwrap();
        assert!(file.contains(&format!(
            "100\nAcDbBlockTableRecord\n2\n{space}\n340\n{layout}\n"
        )));
        assert!(
            layouts
                .1
                .windows(2)
                .any(|p| p == [(3, name.into()), (350, layout.into())])
        );
        let object = objects
            .iter()
            .find(|r| group(&r.1, 5) == Some(layout))
            .unwrap();
        assert_eq!(object.0, "LAYOUT");
        assert_eq!(group(&object.1, 330), Some(dict.as_str()));
        assert_eq!(group(&object.1, 100), Some("AcDbPlotSettings"));
        assert!(file.contains(&format!("100\nAcDbLayout\n1\n{name}\n70\n1\n71\n{tab}\n")));
        assert_eq!(object.1.last(), Some(&(330, id.into())));
    }
}

#[test]
fn spline_degree_multiplicity_and_closure_constrain_the_written_flags() {
    let p = Point2::new;
    let write = |degree, knots, control_points, closed| {
        DxfEntities {
            entities: vec![DxfEntity {
                layer: "0".into(),
                hidden: false,
                curve: DxfCurve::Spline {
                    degree,
                    knots,
                    control_points,
                    weights: None,
                    closed,
                },
            }],
            ..Default::default()
        }
        .to_dxf()
    };
    let points = vec![p(0.0, 0.0), p(1.0, 0.0), p(0.0, 1.0), p(0.0, 0.0)];
    let split = vec![0.0, 0.0, 0.5, 0.5, 1.0, 1.0];
    let clamped = vec![0.0, 0.0, 0.5, 0.75, 1.0, 1.0];
    let open = vec![p(0.0, 0.0), p(1.0, 0.0), p(0.0, 1.0), p(2.0, 2.0)];
    for (degree, knots, controls, closed, reason) in [
        (1, split, points.clone(), false, "multiplicity"),
        (
            12,
            [vec![0.0; 13], vec![1.0; 13]].concat(),
            vec![p(1.0, 2.0); 13],
            false,
            "degree",
        ),
        (2, vec![], points.clone(), false, "cubic"),
        (1, clamped.clone(), open, true, "closed"),
        (
            1,
            vec![-1.0, 0.0, 0.5, 0.75, 1.0, 2.0],
            points.clone(),
            true,
            "clamped",
        ),
    ] {
        let error = write(degree, knots, controls, closed)
            .unwrap_err()
            .to_string();
        assert!(error.contains(reason), "{error}");
    }
    // A clamped triangle closes at a corner. It is not periodic.
    let file = write(1, clamped, points, true).unwrap();
    assert!(file.contains("70\n9\n71\n1\n72\n6\n73\n4\n74\n0\n42\n0.0000001\n43\n0.0000001\n"));
    let periodic =
        read_records("0\nSPLINE\n70\n11\n71\n1\n10\n0\n20\n0\n10\n1\n20\n0\n10\n0\n20\n0\n")
            .unwrap_err();
    assert!(periodic.to_string().contains("periodic SPLINE"));
}

#[test]
fn text_escapes_caret_and_respects_the_group_string_limit() {
    let mut drawing = read_records("0\nTEXT\n10\n0\n20\n1\n40\n2\n1\nA^JB\n").unwrap();
    let file = drawing.to_dxf().unwrap();
    assert!(file.contains("1\nA\\U+005EJB\n"));
    assert_eq!(read_dxf_entities(&file).unwrap(), drawing);
    drawing.texts[0].text.text = "x".repeat(2049);
    assert_eq!(
        read_dxf_entities(&drawing.to_dxf().unwrap()).unwrap(),
        drawing
    );
    drawing.texts[0].text.text.push('x');
    assert!(drawing.to_dxf().unwrap_err().to_string().contains("2049"));
    drawing.texts[0].text.text = "^".repeat(293);
    assert!(drawing.to_dxf().unwrap_err().to_string().contains("2049"));
}

#[test]
fn arc_angles_round_through_degrees_but_a_zero_sweep_is_refused() {
    let mut drawing = read_records("0\nARC\n10\n-0.0\n20\n1\n40\n2\n50\n0\n51\n90\n").unwrap();
    let arc = |end_angle| DxfCurve::Arc {
        centre: Point2::new(-0.0, 1.0),
        radius: 2.0,
        start_angle: 0.7,
        end_angle,
    };
    drawing.entities[0].curve = arc(2.3);
    let file = drawing.to_dxf().unwrap();
    assert!(file.contains("100\nAcDbCircle\n10\n0.0\n20\n1.0\n"));
    let DxfCurve::Arc {
        start_angle,
        end_angle,
        ..
    } = read_dxf_entities(&file).unwrap().entities[0].curve
    else {
        panic!("expected ARC")
    };
    // Each of two conversion constants and two products rounds once, at
    // most half an epsilon relative each. Allow one more for composition.
    for (actual, expected) in [(start_angle, 0.7), (end_angle, 2.3)] {
        assert!((actual - expected).abs() <= 3.0 * f64::EPSILON * expected);
    }
    for end in [0.7, 0.7 + TAU] {
        drawing.entities[0].curve = arc(end);
        assert!(
            drawing
                .to_dxf()
                .unwrap_err()
                .to_string()
                .contains("zero sweep")
        );
    }
}

#[test]
fn the_r2000_file_holds_every_section_table_and_handle_a_strict_reader_needs() {
    let (layers, items) = every_entity();
    let text = write_dxf_entities(&DxfOut {
        unit: DxfUnit::Millimetre,
        layers: &layers,
        items: &items,
    })
    .unwrap();
    let sections = sections(&text);
    let names: Vec<&str> = sections.iter().map(|s| s.0.as_str()).collect();
    assert_eq!(
        names,
        [
            "HEADER", "CLASSES", "TABLES", "BLOCKS", "ENTITIES", "OBJECTS"
        ]
    );

    let header = &sections[0].1[0].1;
    let variable = |name: &str| {
        let at = header.iter().position(|p| *p == (9, name.to_string()));
        at.map(|i| header[i + 1].1.clone())
    };
    assert_eq!(variable("$ACADVER").as_deref(), Some("AC1015"));
    assert_eq!(variable("$INSUNITS").as_deref(), Some("4"));
    let seed = u64::from_str_radix(&variable("$HANDSEED").unwrap(), 16).unwrap();

    // Every record past the HEADER has a unique handle below the seed, and
    // every owner it names is a record of the file.
    let mut handles: FastMap<u64, (String, String)> = FastMap::default();
    let mut owners: Vec<(String, u64)> = Vec::new();
    for (section, records) in &sections[1..] {
        assert!(records[0].1.is_empty(), "{section} opens with a record");
        for (kind, pairs) in &records[1..] {
            if section == "CLASSES" {
                assert_eq!(kind, "CLASS");
                continue;
            }
            if section == "TABLES" && kind == "ENDTAB" {
                continue;
            }
            let h = group(pairs, 5)
                .or_else(|| group(pairs, 105))
                .unwrap_or_else(|| panic!("a {kind} in {section} has no handle"));
            let h = u64::from_str_radix(h, 16).unwrap();
            assert!(h > 0 && h < seed, "handle {h:X} against seed {seed:X}");
            let name = group(pairs, 2).unwrap_or("").to_string();
            assert!(
                handles.insert(h, (kind.clone(), name)).is_none(),
                "handle {h:X} twice"
            );
            let owner = u64::from_str_radix(group(pairs, 330).unwrap(), 16).unwrap();
            owners.push((kind.clone(), owner));
        }
    }
    for (kind, owner) in &owners {
        assert!(
            *owner == 0 || handles.contains_key(owner),
            "a {kind} is owned by {owner:X}, no record"
        );
    }

    // The nine tables in order, each counting its entries, each entry owned
    // by its table.
    let tables = &sections[2].1;
    let mut found: Vec<(String, Vec<String>)> = Vec::new();
    for (kind, pairs) in &tables[1..] {
        match kind.as_str() {
            "TABLE" => {
                found.push((group(pairs, 2).unwrap().to_string(), Vec::new()));
                assert_eq!(group(pairs, 330), Some("0"));
                assert_eq!(group(pairs, 100), Some("AcDbSymbolTable"));
            }
            "ENDTAB" => {}
            entry => {
                let table = found.last_mut().unwrap();
                assert_eq!(*entry, table.0, "a {entry} in table {}", table.0);
                assert!(pairs.contains(&(100, "AcDbSymbolTableRecord".into())));
                table.1.push(group(pairs, 2).unwrap().to_string());
            }
        }
    }
    let table_names: Vec<&str> = found.iter().map(|t| t.0.as_str()).collect();
    assert_eq!(
        table_names,
        [
            "VPORT",
            "LTYPE",
            "LAYER",
            "STYLE",
            "VIEW",
            "UCS",
            "APPID",
            "DIMSTYLE",
            "BLOCK_RECORD"
        ]
    );
    let entries = |name: &str| &found.iter().find(|t| t.0 == name).unwrap().1;
    for (kind, pairs) in tables.iter().filter(|r| r.0 == "TABLE") {
        let name = group(pairs, 2).unwrap();
        let count: usize = group(pairs, 70).unwrap().parse().unwrap();
        assert_eq!(count, entries(name).len(), "{kind} {name}");
    }
    for linetype in ["ByBlock", "ByLayer", "CONTINUOUS", "DASHED"] {
        assert!(entries("LTYPE").iter().any(|l| l == linetype), "{linetype}");
    }
    assert!(entries("STYLE").iter().any(|s| s == "Standard"));
    assert!(entries("APPID").iter().any(|s| s == "ACAD"));
    assert!(entries("DIMSTYLE").iter().any(|s| s == "Standard"));
    assert_eq!(*entries("BLOCK_RECORD"), ["*Model_Space", "*Paper_Space"]);
    let declared: FastSet<&str> = entries("LAYER").iter().map(String::as_str).collect();
    assert!(declared.contains("0"));
    for (_, pairs) in tables.iter().filter(|r| r.0 == "LAYER") {
        assert!(
            entries("LTYPE")
                .iter()
                .any(|l| l == group(pairs, 6).unwrap())
        );
    }

    // Each space has its block, owned by its record; every entity is in
    // model space, on a declared layer.
    let record_of = |name: &str| {
        *handles
            .iter()
            .find(|(_, v)| v.0 == "BLOCK_RECORD" && v.1 == name)
            .unwrap()
            .0
    };
    let model = record_of("*Model_Space");
    let blocks = &sections[3].1;
    let kinds: Vec<&str> = blocks[1..].iter().map(|r| r.0.as_str()).collect();
    assert_eq!(kinds, ["BLOCK", "ENDBLK", "BLOCK", "ENDBLK"]);
    for (i, space) in ["*Model_Space", "*Paper_Space"].into_iter().enumerate() {
        let owner = format!("{:X}", record_of(space));
        assert_eq!(group(&blocks[1 + 2 * i].1, 2), Some(space));
        assert_eq!(group(&blocks[1 + 2 * i].1, 330), Some(owner.as_str()));
        assert_eq!(group(&blocks[2 + 2 * i].1, 330), Some(owner.as_str()));
    }
    let entities = &sections[4].1[1..];
    assert_eq!(entities.len(), items.len());
    for (kind, pairs) in entities {
        assert_eq!(
            group(pairs, 330),
            Some(format!("{model:X}").as_str()),
            "{kind}"
        );
        assert_eq!(group(pairs, 100), Some("AcDbEntity"), "{kind}");
        assert!(declared.contains(group(pairs, 8).unwrap()), "{kind}");
    }

    // The root dictionary, owned by none, names the group dictionary,
    // owned by the root.
    let objects = &sections[5].1[1..];
    let root = &objects[0];
    assert_eq!(
        (root.0.as_str(), group(&root.1, 330)),
        ("DICTIONARY", Some("0"))
    );
    let at = root
        .1
        .iter()
        .position(|p| *p == (3, "ACAD_GROUP".into()))
        .unwrap();
    let group_dict = u64::from_str_radix(&root.1[at + 1].1, 16).unwrap();
    assert_eq!(root.1[at + 1].0, 350);
    assert_eq!(handles[&group_dict].0, "DICTIONARY");
    let owned = objects
        .iter()
        .find(|o| group(&o.1, 5) == Some(format!("{group_dict:X}").as_str()))
        .unwrap();
    assert_eq!(group(&owned.1, 330), group(&root.1, 5));
}

#[test]
fn a_drawing_the_format_cannot_hold_is_refused_by_name() {
    let (layers, items) = every_entity();
    let write = |layers: &[DxfLayer], items: &[DxfItem]| {
        write_dxf_entities(&DxfOut {
            unit: DxfUnit::Millimetre,
            layers,
            items,
        })
    };
    assert!(write(&layers, &items).is_ok());
    for bad in [
        "",
        " lead",
        "a/b",
        "semi;colon",
        "a,b",
        "tab\there",
        "\u{e9}t\u{e9}",
    ] {
        let error = write(&[layer(bad, false)], &[]).unwrap_err().to_string();
        assert!(error.contains("layer name"), "{bad:?}: {error}");
    }
    assert!(write(&[layer("A", false), layer("a", true)], &[]).is_err());
    let mut on_no_layer = items[0].clone();
    on_no_layer.layer = 3;
    assert!(write(&layers, &[on_no_layer]).is_err());

    let p = Point2::new;
    let refused = [
        DxfShape::Curve(DxfCurve::Circle {
            centre: p(0.0, 0.0),
            radius: 0.0,
        }),
        DxfShape::Curve(DxfCurve::Line {
            start: p(f64::NAN, 0.0),
            end: p(1.0, 0.0),
        }),
        DxfShape::Curve(DxfCurve::Ellipse {
            centre: p(0.0, 0.0),
            major: Vector2::new(1.0, 0.0),
            ratio: 1.5,
            start_param: 0.0,
            end_param: TAU,
        }),
        DxfShape::Curve(DxfCurve::Polyline {
            vertices: vec![(p(0.0, 0.0), 0.0)],
            closed: false,
        }),
        DxfShape::Curve(DxfCurve::Spline {
            degree: 2,
            knots: vec![0.0, 0.0, 0.0, 1.0, 1.0],
            control_points: vec![p(0.0, 0.0), p(1.0, 1.0), p(2.0, 0.0)],
            weights: None,
            closed: false,
        }),
        DxfShape::Curve(DxfCurve::Spline {
            degree: 1,
            knots: vec![0.0, 0.0, 1.0, 1.0],
            control_points: vec![p(0.0, 0.0), p(1.0, 1.0)],
            weights: Some(vec![1.0, 0.0]),
            closed: false,
        }),
        DxfShape::Text(DxfText {
            at: p(0.0, 0.0),
            height: 1.0,
            angle: 0.0,
            text: "two\nlines".into(),
        }),
    ];
    for shape in refused {
        let item = DxfItem { layer: 0, shape };
        assert!(
            write(&layers, core::slice::from_ref(&item)).is_err(),
            "{item:?}"
        );
    }
}

fn pairs(groups: &[(i32, &str)]) -> Vec<(i32, String)> {
    groups.iter().map(|(c, v)| (*c, (*v).to_string())).collect()
}

#[test]
fn the_dimstyle_table_lists_its_entry_and_names_the_text_style() {
    let file = DxfEntities::default().to_dxf().unwrap();
    let parts = sections(&file);
    let tables = &parts[2].1;
    let style = tables.iter().find(|r| r.0 == "STYLE").unwrap();
    let style = group(&style.1, 5).unwrap();
    let entry = tables.iter().find(|r| r.0 == "DIMSTYLE").unwrap();
    let standard = group(&entry.1, 105).unwrap();
    let (_, table) = tables
        .iter()
        .find(|r| r.0 == "TABLE" && group(&r.1, 2) == Some("DIMSTYLE"))
        .unwrap();
    let handle = group(table, 5).unwrap();
    assert_eq!(
        *table,
        pairs(&[
            (2, "DIMSTYLE"),
            (5, handle),
            (330, "0"),
            (100, "AcDbSymbolTable"),
            (70, "1"),
            (100, "AcDbDimStyleTable"),
            (71, "1"),
            (340, standard),
        ])
    );
    assert_eq!(
        entry.1,
        pairs(&[
            (105, standard),
            (330, handle),
            (100, "AcDbSymbolTableRecord"),
            (100, "AcDbDimStyleTableRecord"),
            (2, "Standard"),
            (70, "0"),
            (340, style),
        ])
    );
}

#[test]
fn the_header_opens_the_drawing_on_model_space() {
    let file = DxfEntities::default().to_dxf().unwrap();
    let header = &sections(&file)[0].1[0].1;
    assert!(
        header
            .windows(2)
            .any(|w| w == pairs(&[(9, "$TILEMODE"), (70, "1")])),
        "{header:?}"
    );
}

fn one_curve(curve: DxfCurve) -> DxfEntities {
    DxfEntities {
        entities: vec![DxfEntity {
            layer: "0".into(),
            hidden: false,
            curve,
        }],
        ..Default::default()
    }
}

/// The written ARC's 50 and 51, parsed.
fn arc_groups(file: &str) -> (f64, f64) {
    let parts = sections(file);
    let (_, arc) = parts[4].1.iter().find(|r| r.0 == "ARC").unwrap();
    let angle = |code| group(arc, code).unwrap().parse::<f64>().unwrap();
    (angle(50), angle(51))
}

#[test]
fn arc_angles_are_written_within_one_turn_and_a_roundoff_full_turn_is_refused() {
    let arc = |start_angle, end_angle| {
        one_curve(DxfCurve::Arc {
            centre: Point2::new(0.0, 0.0),
            radius: 1.0,
            start_angle,
            end_angle,
        })
    };
    // A full turn that differs from start by roundoff is still no arc.
    for (start, end) in [(2.3, 2.3 + TAU), (2.3 + TAU, 2.3), (1.0, 1.0 + 1e-13)] {
        let error = arc(start, end).to_dxf().unwrap_err().to_string();
        assert!(error.contains("zero sweep"), "{start} {end}: {error}");
    }
    // 0 to 3 pi is the upper half circle.
    let (start, end) = arc_groups(&arc(0.0, 3.0 * PI).to_dxf().unwrap());
    assert_eq!(start, 0.0);
    assert!((end - 180.0).abs() <= 1e-12, "{end}");
    // A tiny negative start wraps to 360 in floating point: it is 0.
    let file = arc(-1e-300, FRAC_PI_2).to_dxf().unwrap();
    assert!(file.contains("50\n0.0\n51\n90.0\n"), "{file}");
    let (start, end) = arc_groups(&arc(-FRAC_PI_2, 5.0 * PI).to_dxf().unwrap());
    assert!((start - 270.0).abs() <= 1e-12 && (end - 180.0).abs() <= 1e-12);
}

/// Beyond 1e3 radians the conversion to degrees can move a sweep by more
/// than the zero-sweep guard, by whole degrees at 1e15.
#[test]
fn arc_angles_beyond_a_thousand_radians_are_refused_by_name() {
    let arc = |start_angle, end_angle| {
        one_curve(DxfCurve::Arc {
            centre: Point2::new(0.0, 0.0),
            radius: 1.0,
            start_angle,
            end_angle,
        })
    };
    for (start, end) in [
        (1e16, 1e16 + TAU),
        (1e15, 1e15 + 0.5),
        (32762.0, 32762.0 + TAU),
        (0.0, -1000.5),
    ] {
        let error = arc(start, end).to_dxf().unwrap_err().to_string();
        assert!(error.contains("arc angle beyond"), "{start} {end}: {error}");
    }
    // At the bound a quarter turn still reads back as a quarter turn.
    let (start, end) = arc_groups(&arc(-1e3, -1e3 + FRAC_PI_2).to_dxf().unwrap());
    assert!(
        ((end - start).rem_euclid(360.0) - 90.0).abs() <= 1e-10,
        "{start} {end}"
    );
}

#[test]
fn an_arc_seen_from_below_reads_within_one_turn() {
    let drawing =
        read_records("0\nARC\n10\n1\n20\n2\n40\n3\n50\n0\n51\n270\n210\n0\n220\n0\n230\n-1\n")
            .unwrap();
    let DxfCurve::Arc {
        centre,
        start_angle,
        end_angle,
        ..
    } = drawing.entities[0].curve
    else {
        panic!("{:?}", drawing.entities[0]);
    };
    assert_eq!(centre, Point2::new(-1.0, 2.0));
    // Mirrored, 0..270 degrees runs from 270 to 180.
    assert!((0.0..TAU).contains(&start_angle) && (0.0..TAU).contains(&end_angle));
    assert!(
        (start_angle - 3.0 * FRAC_PI_2).abs() <= 1e-12,
        "{start_angle}"
    );
    assert!((end_angle - PI).abs() <= 1e-12, "{end_angle}");
    let (start, end) = arc_groups(&drawing.to_dxf().unwrap());
    assert!((start - 270.0).abs() <= 1e-12 && (end - 180.0).abs() <= 1e-12);
}

#[test]
fn fit_spline_end_tangents_are_refused_not_dropped() {
    let points = "11\n1\n21\n2\n11\n3\n21\n4\n11\n5\n21\n3\n";
    for tangent in ["12\n1\n22\n0\n32\n0\n", "13\n0\n23\n-1\n33\n0\n"] {
        let error = read_records(&format!("0\nSPLINE\n71\n3\n{tangent}{points}"))
            .unwrap_err()
            .to_string();
        assert!(
            error.contains("SPLINE") && error.contains("tangent"),
            "{error}"
        );
    }
    // A zero vector names no direction: no tangent condition.
    let drawing =
        read_records(&format!("0\nSPLINE\n71\n3\n12\n0\n22\n0\n32\n0\n{points}")).unwrap();
    assert!(matches!(
        &drawing.entities[0].curve,
        DxfCurve::Spline { knots, control_points, .. }
            if knots.is_empty() && control_points.len() == 3
    ));
    // Control points define the curve; fit data beside them is not used.
    read_records(
        "0\nSPLINE\n71\n1\n40\n0\n40\n0\n40\n1\n40\n1\n10\n0\n20\n0\n10\n1\n20\n0\n\
         12\n1\n22\n0\n11\n0\n21\n0\n11\n1\n21\n0\n",
    )
    .unwrap();
}

#[test]
fn the_writer_refuses_degenerate_ellipses_closed_fits_and_a_continuous_hidden_layer() {
    let p = Point2::new;
    let fit = |control_points: Vec<Point2>, closed| DxfCurve::Spline {
        degree: 3,
        knots: Vec::new(),
        control_points,
        weights: None,
        closed,
    };
    for (curve, reason) in [
        (
            DxfCurve::Ellipse {
                centre: p(0.0, 0.0),
                major: Vector2::new(2.0, 0.0),
                ratio: 0.5,
                start_param: 1.0,
                end_param: 1.0,
            },
            "ellipse",
        ),
        (
            fit(vec![p(0.0, 0.0), p(1.0, 0.0), p(0.0, 0.0)], true),
            "distinct",
        ),
        (
            fit(
                vec![p(0.0, 0.0), p(1.0, 0.0), p(1.0, 0.0), p(0.0, 0.0)],
                true,
            ),
            "distinct",
        ),
        (fit(vec![p(0.0, 0.0), p(0.0, 0.0)], false), "coincide"),
    ] {
        let error = one_curve(curve).to_dxf().unwrap_err().to_string();
        assert!(error.contains(reason), "{error}");
    }
    let triangle = fit(
        vec![p(0.0, 0.0), p(1.0, 0.0), p(0.0, 1.0), p(0.0, 0.0)],
        true,
    );
    let file = one_curve(triangle.clone()).to_dxf().unwrap();
    assert!(
        file.contains("70\n9\n71\n3\n72\n0\n73\n0\n74\n4\n"),
        "{file}"
    );

    for name in ["HIDDEN", "hidden"] {
        let error = write_dxf_entities(&DxfOut {
            unit: DxfUnit::Millimetre,
            layers: &[layer(name, false)],
            items: &[],
        })
        .unwrap_err()
        .to_string();
        assert!(
            error.contains("HIDDEN") && error.contains("dashed"),
            "{error}"
        );
    }
}

#[test]
fn the_knot_tolerance_is_below_the_smallest_knot_span() {
    let p = Point2::new;
    let spline = |knots: Vec<f64>| {
        one_curve(DxfCurve::Spline {
            degree: 1,
            knots,
            control_points: vec![p(0.0, 0.0), p(1.0, 0.0), p(1.0, 1.0)],
            weights: None,
            closed: false,
        })
        .to_dxf()
        .unwrap()
    };
    let tolerance = |file: &str| {
        let parts = sections(file);
        let (_, spline) = parts[4].1.iter().find(|r| r.0 == "SPLINE").unwrap();
        group(spline, 42).unwrap().parse::<f64>().unwrap()
    };
    assert_eq!(tolerance(&spline(vec![0.0, 0.0, 0.5, 1.0, 1.0])), 1e-7);
    // Knots 1e-8 apart must not merge under the written tolerance.
    let close = tolerance(&spline(vec![0.0, 0.0, 1e-8, 1.0, 1.0]));
    assert!(close > 0.0 && close < 1e-8, "{close}");
    let close = tolerance(&spline(vec![0.0, 0.0, 1.0 - 1e-7, 1.0, 1.0]));
    assert!(close > 0.0 && close < 1e-7 * 0.9, "{close}");
}

#[test]
fn spline_heights_belong_to_each_point() {
    // The second control point has no 30, so it lies at zero, not five.
    for data in [
        "10\n0\n20\n0\n30\n5\n30\n5\n10\n1\n20\n1\n",
        "30\n5\n10\n0\n20\n0\n10\n1\n20\n1\n30\n5\n",
    ] {
        let error = read_records(&format!(
            "0\nSPLINE\n71\n1\n40\n0\n40\n0\n40\n1\n40\n1\n{data}"
        ))
        .unwrap_err()
        .to_string();
        assert!(error.contains("SPLINE"), "{error}");
    }
    let fit = read_records(
        "0\nSPLINE\n71\n3\n11\n0\n21\n0\n31\n2\n11\n1\n21\n1\n31\n2\n11\n2\n21\n0\n31\n2\n",
    )
    .unwrap();
    assert_eq!(fit.entities.len(), 1);
}

#[test]
fn a_polyline_header_elevation_must_match_its_vertices() {
    let polyline = |header: &str, z: &str| {
        read_records(&format!(
            "0\nPOLYLINE\n70\n0\n10\n0\n20\n0\n{header}0\nVERTEX\n10\n1\n20\n0\n{z}\
             0\nVERTEX\n10\n2\n20\n1\n{z}0\nSEQEND\n"
        ))
    };
    for (header, z) in [("30\n5\n", "30\n4\n"), ("", "30\n5\n")] {
        let error = polyline(header, z).unwrap_err().to_string();
        assert!(error.contains("POLYLINE"), "{error}");
    }
    for (header, z) in [
        ("30\n5\n", "30\n5\n"),
        ("30\n5\n", "30\n0\n"),
        ("30\n5\n", ""),
        ("", ""),
    ] {
        assert_eq!(polyline(header, z).unwrap().entities.len(), 1);
    }
    let error = polyline("30\n5\n", "30\nnan\n").unwrap_err().to_string();
    assert!(error.contains("VERTEX"), "{error}");
}

/// A 2D polyline's elevation is the header's 30; writers commonly put 0 in
/// every VERTEX 30, which the format ignores.
#[test]
fn a_2d_polyline_with_zero_vertex_heights_keeps_the_header_elevation() {
    let read = read_records(
        "0\nPOLYLINE\n70\n0\n10\n0\n20\n0\n30\n5\n0\nVERTEX\n10\n1\n20\n0\n30\n0\n\
         0\nVERTEX\n10\n2\n20\n1\n30\n0\n0\nSEQEND\n",
    )
    .unwrap();
    assert_eq!(read.entities.len(), 1);
    let DxfCurve::Polyline { vertices, closed } = &read.entities[0].curve else {
        panic!("{:?}", read.entities[0].curve);
    };
    assert!(!closed);
    assert_eq!(
        vertices,
        &[(Point2::new(1.0, 0.0), 0.0), (Point2::new(2.0, 1.0), 0.0)]
    );
}
