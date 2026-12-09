//! Colours given to one use of a product in an assembly, through STEP and
//! the native format: each occurrence reads back the colour it was given,
//! the deepest instance colour on its path winning.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_core::Tolerances;
use ogeom_doc::{Colour, Document, ProductId, ProductKind};
use ogeom_math::{Frame, Transform, Vector};

const T: Tolerances = Tolerances::millimetres();
const GREY: Colour = Colour::rgb(0.5, 0.5, 0.5);
const RED: Colour = Colour::rgb(1.0, 0.0, 0.0);
const BLUE: Colour = Colour::rgb(0.0, 0.0, 1.0);
const GREEN: Colour = Colour::rgb(0.0, 1.0, 0.0);
const YELLOW: Colour = Colour::rgb(1.0, 1.0, 0.0);

fn shifted(x: f64) -> Transform {
    Transform::translation(Vector::new(x, 0.0, 0.0))
}

/// The document's only root.
fn root(document: &Document) -> ProductId {
    let roots = document.roots();
    assert_eq!(roots.len(), 1, "one root");
    roots[0]
}

/// Each occurrence under the root, by path, with the colour its part's
/// shape shows there.
fn shown(document: &Document) -> Vec<(String, Option<Colour>)> {
    document
        .occurrences_of(root(document))
        .unwrap()
        .into_iter()
        .map(|occurrence| {
            let Some(ProductKind::Part { shape }) = document.get(occurrence.part).map(|p| &p.kind)
            else {
                panic!("an occurrence places a part");
            };
            let colour = document.resolved_occurrence_colour(&occurrence, shape);
            (occurrence.path, colour)
        })
        .collect()
}

/// One bolt, grey, placed three times; the second placement red.
fn three_bolts() -> Document {
    let mut document = Document::new();
    let bolt = ogeom_algo::make_cylinder(document.model_mut(), Frame::WORLD, 1.0, 5.0, T)
        .unwrap()
        .shape;
    let part = document.add_part("bolt", bolt);
    document.set_product_colour(part, GREY).unwrap();
    let row = document.add_assembly("row");
    for i in 0..3 {
        document
            .add_instance(
                row,
                part,
                shifted(f64::from(i) * 4.0),
                Some(format!("bolt-{i}")),
            )
            .unwrap();
    }
    document.set_instance_colour(row, 1, RED).unwrap();
    document
}

#[test]
fn one_bolt_of_three_keeps_its_own_colour_through_step() {
    let document = three_bolts();
    let want = vec![
        ("row/bolt-0".to_owned(), Some(GREY)),
        ("row/bolt-1".to_owned(), Some(RED)),
        ("row/bolt-2".to_owned(), Some(GREY)),
    ];
    assert_eq!(shown(&document), want);
    let text = ogeom_io::write_step(&document, T).unwrap();
    let back = ogeom_io::read_step(&text, T).unwrap();
    assert!(
        back.report.warnings.is_empty(),
        "{:?}",
        back.report.warnings
    );
    assert_eq!(shown(&back.document), want);
}

/// A root placing a sub-assembly twice, the first use blue; inside it two
/// parts, the second placed green and the first yellow of its own. The
/// green placement is deeper than the blue one and wins over it; the
/// second use of the sub-assembly shows the parts' own colours but for the
/// green placement, which every use of the sub-assembly holds.
fn nested() -> Document {
    let mut document = Document::new();
    let a = ogeom_algo::make_box(document.model_mut(), Frame::WORLD, (1.0, 1.0, 1.0), T)
        .unwrap()
        .shape;
    let b = ogeom_algo::make_sphere(document.model_mut(), Frame::WORLD, 0.5, T)
        .unwrap()
        .shape;
    let a = document.add_part("a", a);
    let b = document.add_part("b", b);
    document.set_product_colour(a, YELLOW).unwrap();
    let sub = document.add_assembly("sub");
    document
        .add_instance(sub, a, shifted(0.0), Some("a".into()))
        .unwrap();
    document
        .add_instance(sub, b, shifted(2.0), Some("b".into()))
        .unwrap();
    document.set_instance_colour(sub, 1, GREEN).unwrap();
    let top = document.add_assembly("top");
    document
        .add_instance(top, sub, shifted(0.0), Some("s1".into()))
        .unwrap();
    document
        .add_instance(top, sub, shifted(10.0), Some("s2".into()))
        .unwrap();
    document.set_instance_colour(top, 0, BLUE).unwrap();
    document
}

#[test]
fn the_deepest_instance_colour_wins_through_step() {
    let document = nested();
    let want = vec![
        ("top/s1/a".to_owned(), Some(BLUE)),
        ("top/s1/b".to_owned(), Some(GREEN)),
        ("top/s2/a".to_owned(), Some(YELLOW)),
        ("top/s2/b".to_owned(), Some(GREEN)),
    ];
    assert_eq!(shown(&document), want);
    let text = ogeom_io::write_step(&document, T).unwrap();
    let back = ogeom_io::read_step(&text, T).unwrap();
    assert!(
        back.report.warnings.is_empty(),
        "{:?}",
        back.report.warnings
    );
    assert_eq!(shown(&back.document), want);
}

#[test]
fn instance_colours_survive_the_native_format() {
    for document in [three_bolts(), nested()] {
        let want = shown(&document);
        let text =
            ogeom_io::native::write_document(&document, ogeom_io::native::WriteOptions::default())
                .unwrap();
        let back = ogeom_io::native::read_document(&text).unwrap();
        assert_eq!(shown(&back), want);
    }
}

/// Without instance colours nothing overriding is written.
#[test]
fn a_document_without_instance_colours_writes_no_override() {
    let mut document = Document::new();
    let bolt = ogeom_algo::make_cylinder(document.model_mut(), Frame::WORLD, 1.0, 5.0, T)
        .unwrap()
        .shape;
    let part = document.add_part("bolt", bolt);
    document.set_product_colour(part, GREY).unwrap();
    let row = document.add_assembly("row");
    document
        .add_instance(row, part, shifted(0.0), None)
        .unwrap();
    let text = ogeom_io::write_step(&document, T).unwrap();
    assert!(!text.contains("OVER_RIDING"), "{text}");
    assert!(!text.contains("NULL_STYLE"), "{text}");
}
