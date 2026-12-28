//! Part and layer names a deck cannot carry whole: the label holds
//! printable ASCII alone, a byte to a column, and a Name property plain
//! ASCII with no comma or semicolon. Whatever the name, every record keeps
//! its eighty columns and the deck reads back, and each name kept only in
//! part is reported by name.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_core::Tolerances;
use ogeom_doc::Document;
use ogeom_geom::{Curve, LineCurve};
use ogeom_math::{Frame, Point};
use ogeom_mesh::Deflection;
use ogeom_topo::{Model, Shape};

const T: Tolerances = Tolerances::millimetres();

/// A body of each kind the writer names: a solid box, a free edge and a
/// free point.
fn body(model: &mut Model, kind: &str) -> Shape {
    match kind {
        "solid" => {
            ogeom_algo::make_box(model, Frame::WORLD, (2.0, 3.0, 4.0), T)
                .unwrap()
                .shape
        }
        "curve" => {
            let to = Point::new(1.0, 2.0, 3.0);
            let line = LineCurve::segment(Point::ORIGIN, to, T).unwrap();
            ogeom_algo::make_edge(
                model,
                Curve::Line(line),
                (0.0, to.distance(Point::ORIGIN)),
                T,
            )
            .unwrap()
            .shape
        }
        _ => ogeom_algo::make_vertex(model, Point::new(1.0, 2.0, 3.0)).shape,
    }
}

#[test]
fn names_past_plain_ascii_keep_the_deck_readable_and_are_reported() {
    // Each name, its label, and what the writer reports of it.
    let cases = [
        (
            "Größe-αβ",
            "Gre-",
            "part 'Größe-αβ' keeps only its label 'Gre-': a Name property carries plain \
             ASCII with no comma or semicolon",
        ),
        (
            "日本の部品",
            "",
            "part '日本の部品' goes out unnamed: it has no visible ASCII character, and a \
             label and a Name property carry ASCII alone",
        ),
        (
            "bolt 🔩",
            "bolt",
            "part 'bolt 🔩' keeps only its label 'bolt': a Name property carries plain ASCII \
             with no comma or semicolon",
        ),
        (
            "frame, left rail",
            "frame, l",
            "part 'frame, left rail' keeps only its label 'frame, l': a Name property \
             carries plain ASCII with no comma or semicolon",
        ),
    ];
    for kind in ["solid", "curve", "point"] {
        for (name, label, warning) in cases {
            let mut model = Model::new();
            let shape = body(&mut model, kind);
            let mut document = Document::over(model);
            document.add_part(name, shape.clone());
            let layer = document.add_layer("Ebene ä");
            document.place_on_layer(&shape, layer);
            let written = ogeom_io::write_iges_reported(&document, T).unwrap();
            for line in written.text.lines() {
                assert!(line.is_ascii(), "{kind} {name}: {line}");
                assert_eq!(line.len(), 80, "{kind} {name}: {line}");
            }
            assert_eq!(
                written.warnings,
                [
                    warning.to_owned(),
                    "layer 'Ebene ä' keeps only the label 'Ebene' as its group's (402) name"
                        .to_owned()
                ],
                "{kind} {name}"
            );
            let import = ogeom_io::read_iges(&written.text, T).unwrap();
            assert!(
                import.report.warnings.is_empty(),
                "{kind} {name}: {:?}",
                import.report.warnings
            );
            let back = &import.document;
            let read = match kind {
                "solid" => &import.solids,
                "curve" => &import.wires,
                _ => &import.points,
            };
            assert_eq!(read.len(), 1, "{kind} {name}");
            let layers: Vec<_> = back
                .layers_of(&read[0])
                .iter()
                .map(|id| back.layer(*id).unwrap().name.clone())
                .collect();
            assert_eq!(layers, ["Ebene"], "{kind} {name}");
            if kind == "solid" {
                let volume =
                    ogeom_algo::volume_properties(back.model(), &read[0], Deflection::default(), T)
                        .unwrap()
                        .mass;
                assert!((volume - 24.0).abs() <= 1e-9, "{volume}");
            } else {
                let want = (!label.is_empty()).then_some(label);
                assert_eq!(back.name_of(&read[0]), want, "{kind} {name}");
            }
        }
    }
}
