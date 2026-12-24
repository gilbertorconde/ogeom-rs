//! STEP PMI output held to the schema's own rules, checked on the written
//! text: which relationships a datum feature may take part in under each
//! protocol, and how a saved view's camera is referenced.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use std::collections::BTreeMap;

use ogeom::core::Tolerances;
use ogeom::doc::{Callout, Datum, DatumTarget, DatumTargetKind, Document, View};
use ogeom::math::{Direction, Frame, Point};
use ogeom::topo::{ShapeType, TShapeId, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// Each `#n=BODY;` line of the data section, by id. The writer puts one
/// instance on a line.
fn entities(text: &str) -> BTreeMap<u64, String> {
    text.lines()
        .filter_map(|line| {
            let (id, body) = line.strip_prefix('#')?.split_once('=')?;
            Some((id.parse().ok()?, body.trim_end_matches(';').to_owned()))
        })
        .collect()
}

/// The top-level arguments of a simple instance of `keyword`, or `None`
/// when the body is another keyword.
fn args(body: &str, keyword: &str) -> Option<Vec<String>> {
    let inner = body.strip_prefix(keyword)?.strip_prefix('(')?;
    let inner = inner.strip_suffix(')')?;
    let mut out = Vec::new();
    let (mut depth, mut quoted, mut current) = (0_i32, false, String::new());
    for c in inner.chars() {
        match c {
            '\'' => quoted = !quoted,
            '(' if !quoted => depth += 1,
            ')' if !quoted => depth -= 1,
            ',' if !quoted && depth == 0 => {
                out.push(std::mem::take(&mut current));
                continue;
            }
            _ => {}
        }
        current.push(c);
    }
    out.push(current);
    Some(out)
}

fn reference(arg: &str) -> u64 {
    arg.strip_prefix('#').unwrap().parse().unwrap()
}

fn references(arg: &str) -> Vec<u64> {
    arg.trim_matches(|c| c == '(' || c == ')')
        .split(',')
        .map(reference)
        .collect()
}

/// Every instance of `keyword`, with its arguments.
fn all(entities: &BTreeMap<u64, String>, keyword: &str) -> Vec<(u64, Vec<String>)> {
    entities
        .iter()
        .filter_map(|(&id, body)| Some((id, args(body, keyword)?)))
        .collect()
}

fn block() -> (Document, Vec<TShapeId>) {
    let mut document = Document::new();
    let shape = ogeom::algo::make_box(document.model_mut(), Frame::WORLD, (20.0, 10.0, 5.0), T)
        .unwrap()
        .shape;
    let faces = explore_unique(document.model(), &shape, ShapeType::Face)
        .unwrap()
        .iter()
        .map(|f| f.node())
        .collect();
    document.add_part("block", shape);
    (document, faces)
}

/// A datum and a datum target, each on two faces, in an exchange that
/// needs nothing of AP242: written as AP214, where DATUM_FEATURE WR1,
/// DATUM_TARGET WR1 and their singular inverse let a feature relate to its
/// datum and nothing else. In AP242, each face has its own identifying
/// aspect, so no two usages share a definition (UR1).
#[test]
fn datum_features_keep_to_the_relationships_each_protocol_allows() {
    let (mut document, faces) = block();
    document.pmi_mut().datums.push(Datum {
        label: "A".into(),
        items: vec![faces[0], faces[1]],
    });
    document.pmi_mut().targets.push(DatumTarget {
        datum: "A".into(),
        index: 1,
        kind: DatumTargetKind::Point,
        at: Point::new(1.0, 2.0, 0.0),
        frame: None,
        items: vec![faces[2], faces[3]],
    });
    let text = ogeom::io::write_step(&document, T).unwrap();
    assert!(text.contains("FILE_SCHEMA(('AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }'))"));
    let e = entities(&text);
    let relationships = all(&e, "SHAPE_ASPECT_RELATIONSHIP");
    let features: Vec<u64> = all(&e, "DATUM_FEATURE")
        .into_iter()
        .chain(all(&e, "PLACED_DATUM_TARGET_FEATURE"))
        .map(|(id, _)| id)
        .collect();
    assert_eq!(features.len(), 2);
    for feature in features {
        let related: Vec<u64> = relationships
            .iter()
            .filter(|(_, a)| reference(&a[2]) == feature)
            .map(|(_, a)| reference(&a[3]))
            .collect();
        assert_eq!(related.len(), 1, "#{feature} relates to {related:?}");
        assert!(e[&related[0]].starts_with("DATUM("), "#{feature}");
        let usages = all(&e, "GEOMETRIC_ITEM_SPECIFIC_USAGE")
            .into_iter()
            .filter(|(_, a)| reference(&a[2]) == feature)
            .count();
        assert_eq!(usages, 2, "#{feature} identifies both its faces");
    }
    let back = ogeom::io::read_step(&text, T).unwrap();
    let pmi = back.document.pmi();
    assert_eq!((pmi.datums.len(), pmi.targets.len()), (1, 1));

    // A note asks for AP242.
    document.pmi_mut().callouts.push(Callout {
        name: "note".into(),
        plane: None,
        polylines: Vec::new(),
        annotates: None,
        items: Vec::new(),
        text: Some("datum faces".into()),
    });
    let text = ogeom::io::write_step(&document, T).unwrap();
    assert!(text.contains("FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF"));
    let e = entities(&text);
    let mut definitions: Vec<u64> = all(&e, "GEOMETRIC_ITEM_SPECIFIC_USAGE")
        .iter()
        .map(|(_, a)| reference(&a[2]))
        .collect();
    let count = definitions.len();
    definitions.sort_unstable();
    definitions.dedup();
    assert_eq!((count, definitions.len()), (4, 4));
}

/// CAMERA_MODEL WR1: each camera is the origin of a representation map,
/// here a CAMERA_USAGE (whose WR1 keeps it off presentation
/// representations), used by a mapped item of the view's draughting
/// model, whose WR1 asks the map's representation be a shape
/// representation. The map's representation and the model share their
/// context, as REPRESENTATION_MAP WR1 asks. The reader still finds both
/// cameras.
#[test]
fn every_camera_is_the_origin_of_a_camera_usage() {
    let (mut document, _) = block();
    for (name, z) in [("front", Direction::Y), ("top", Direction::Z)] {
        let frame = Frame::new(Point::new(10.0, 5.0, 40.0), z, Direction::X, T).unwrap();
        document.add_view(View {
            name: name.into(),
            frame,
            clipping: None,
            callouts: Vec::new(),
        });
    }
    let text = ogeom::io::write_step(&document, T).unwrap();
    let e = entities(&text);
    let cameras: Vec<u64> = e
        .iter()
        .filter(|(_, body)| body.starts_with("CAMERA_MODEL_D3"))
        .map(|(&id, _)| id)
        .collect();
    assert_eq!(cameras.len(), 2);
    let usages = all(&e, "CAMERA_USAGE");
    let mapped = all(&e, "MAPPED_ITEM");
    let models = all(&e, "DRAUGHTING_MODEL");
    for camera in cameras {
        let (usage, map) = usages
            .iter()
            .find(|(_, a)| reference(&a[0]) == camera)
            .unwrap_or_else(|| panic!("#{camera} is no mapping origin"));
        let representation = &e[&reference(&map[1])];
        assert!(
            representation.contains("SHAPE_REPRESENTATION(")
                && !representation.starts_with("DRAUGHTING_MODEL("),
            "{representation}"
        );
        let (item, _) = mapped
            .iter()
            .find(|(_, a)| reference(&a[1]) == *usage)
            .unwrap_or_else(|| panic!("#{usage} has no mapped item"));
        let (_, model) = models
            .iter()
            .find(|(_, a)| references(&a[1]).contains(&camera))
            .unwrap();
        assert!(references(&model[1]).contains(item));
        let context = representation.rsplit_once(',').unwrap().1;
        assert_eq!(model[2], context.trim_end_matches(')'));
    }
    let back = ogeom::io::read_step(&text, T).unwrap().document;
    let names: Vec<&str> = back.views().iter().map(|v| v.name.as_str()).collect();
    assert_eq!(names, ["front", "top"]);
    assert!(back.view_volume(0).is_some() && back.view_volume(1).is_some());
}
