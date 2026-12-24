//! What the STEP reader leaves out by name where an instance does not
//! read, one listing an entity twice or a placement that is no frame:
//! an assembly's usage, a tolerance and a datum target, each never read in
//! silence or in another place.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_core::Tolerances;
use ogeom_doc::{Datum, DatumTarget, DatumTargetKind, Document, ProductKind};
use ogeom_math::{Frame, Point, Transform, Vector};

const T: Tolerances = Tolerances::millimetres();

/// A unit cube placed 100 along X in an assembly, written to STEP.
fn placed_cube() -> String {
    let mut document = Document::new();
    let cube = ogeom_algo::make_box(document.model_mut(), Frame::WORLD, (1.0, 1.0, 1.0), T)
        .unwrap()
        .shape;
    let part = document.add_part("cube", cube);
    let top = document.add_assembly("top");
    let at = Transform::translation(Vector::new(100.0, 0.0, 0.0));
    document
        .add_instance(top, part, at, Some("moved".to_owned()))
        .unwrap();
    ogeom_io::write_step(&document, T).unwrap()
}

/// The text with the first line holding `needle` passed through `edit`,
/// and that line's id.
fn edit_line(text: &str, needle: &str, edit: impl Fn(&str) -> String) -> (String, String) {
    let line = text.lines().find(|l| l.contains(needle)).unwrap();
    let edited = edit(line);
    assert_ne!(edited, line);
    let id = line.split('=').next().unwrap().to_owned();
    (text.replacen(line, &edited, 1), id)
}

/// Where each occurrence under every root puts the world's origin.
fn placed_origins(text: &str) -> (Vec<Point>, Vec<String>) {
    let import = ogeom_io::read_step(text, T).unwrap();
    let document = &import.document;
    let mut origins = Vec::new();
    for root in document.roots() {
        for occurrence in document.occurrences_of(root).unwrap() {
            let placed = occurrence
                .shape
                .transform(document.model().datums())
                .unwrap();
            origins.push(placed.apply(Point::ORIGIN));
        }
    }
    (origins, import.report.warnings)
}

/// The relationship carrying an assembly's placement, or the
/// representation naming the usage it places, listing an entity twice:
/// the usage is left out with a warning naming the instance, where it
/// was read at the origin, and the part it places is not a root of its
/// own at the origin either.
#[test]
fn an_assembly_placement_listing_an_entity_twice_leaves_its_usage_out() {
    let text = placed_cube();
    let (origins, warnings) = placed_origins(&text);
    assert_eq!(origins, [Point::new(100.0, 0.0, 0.0)], "{warnings:?}");

    let relationship = |line: &str| {
        line.replacen(
            "SHAPE_REPRESENTATION_RELATIONSHIP()",
            "SHAPE_REPRESENTATION_RELATIONSHIP()SHAPE_REPRESENTATION_RELATIONSHIP()",
            1,
        )
    };
    let usage = |line: &str| {
        let (head, tail) = line.split_once('=').unwrap();
        let tail = tail.trim_end_matches(';');
        format!("{head}=({tail}{tail});")
    };
    for (needle, edit, part) in [
        (
            "REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(",
            &relationship as &dyn Fn(&str) -> String,
            "SHAPE_REPRESENTATION_RELATIONSHIP",
        ),
        (
            "=CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(",
            &usage,
            "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION",
        ),
    ] {
        let (broken, id) = edit_line(&text, needle, edit);
        let (origins, warnings) = placed_origins(&broken);
        assert!(origins.is_empty(), "{part}: {origins:?}");
        let named = format!("{id}: a complex instance with two {part} parts");
        assert_eq!(
            warnings.iter().filter(|w| w.contains(&named)).count(),
            1,
            "{part}: {warnings:?}"
        );
        assert!(
            warnings
                .iter()
                .any(|w| w.contains("an assembly usage is left out")),
            "{part}: {warnings:?}"
        );
    }
}

/// A relationship between the two representations with no transformation
/// places the part as it is, whether it stands alone or as a complex
/// instance. A mapped item of the part's representation in the assembly's
/// moves it from the mapping's origin onto the item's target; with two such
/// items nothing says which is the usage's, and it is left out.
#[test]
fn an_assembly_relationship_with_no_transformation_places_the_part_as_mapped() {
    let text = placed_cube();
    let line = text
        .lines()
        .find(|l| l.contains("REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION("))
        .unwrap();
    let (id, body) = line.split_once('=').unwrap();
    let ends = body.split_once("REPRESENTATION_RELATIONSHIP(").unwrap().1;
    let ends = ends.split_once(')').unwrap().0;
    let related: Vec<&str> = ends.split(',').filter(|a| a.starts_with('#')).collect();
    let [child, holder] = [false, true].map(|plain| {
        *related
            .iter()
            .find(|r| text.contains(&format!("\n{r}=SHAPE_REPRESENTATION(")) == plain)
            .unwrap()
    });
    let mapped = |items: &str| {
        let more = format!(
            "#9001=CARTESIAN_POINT('',(1.,0.,0.));\n\
             #9002=AXIS2_PLACEMENT_3D('',#9001,$,$);\n\
             #9003=CARTESIAN_POINT('',(8.,0.,3.));\n\
             #9004=AXIS2_PLACEMENT_3D('',#9003,$,$);\n\
             #9005=REPRESENTATION_MAP(#9002,{child});\n\
             #9006=MAPPED_ITEM('',#9005,#9004);\n\
             #9007=MAPPED_ITEM('',#9005,#9002);\nENDSEC;\nEND-ISO"
        );
        let (held, _) = edit_line(&text, &format!("{holder}=SHAPE_REPRESENTATION("), |l| {
            l.replacen(",(", &format!(",({items}"), 1)
        });
        held.replacen("ENDSEC;\nEND-ISO", &more, 1)
    };
    for (name, relationship) in [
        (
            "complex",
            format!(
                "{id}=(REPRESENTATION_RELATIONSHIP({ends})SHAPE_REPRESENTATION_RELATIONSHIP());"
            ),
        ),
        (
            "alone",
            format!("{id}=SHAPE_REPRESENTATION_RELATIONSHIP({ends});"),
        ),
    ] {
        for (text, at) in [
            (text.clone(), Point::ORIGIN),
            (mapped("#9007,"), Point::ORIGIN),
            (mapped("#9006,"), Point::new(7.0, 0.0, 3.0)),
        ] {
            let (origins, warnings) = placed_origins(&text.replacen(line, &relationship, 1));
            assert_eq!(origins, [at], "{name}: {warnings:?}");
            assert!(
                warnings.iter().all(|w| !w.contains("left out")),
                "{name}: {warnings:?}"
            );
        }
        let twice = mapped("#9006,#9007,").replacen(line, &relationship, 1);
        let (origins, warnings) = placed_origins(&twice);
        assert!(origins.is_empty(), "{name}: {origins:?}");
        assert!(
            warnings
                .iter()
                .any(|w| w.contains("#9006 and #9007 both map the representation")),
            "{name}: {warnings:?}"
        );
    }
}

/// A tolerance listing its kind twice is not read, and the report says
/// so once; the tolerance beside it reads.
#[test]
fn a_tolerance_listing_an_entity_twice_is_warned_of_once() {
    let mut document = Document::new();
    let cube = ogeom_algo::make_box(document.model_mut(), Frame::WORLD, (1.0, 1.0, 1.0), T)
        .unwrap()
        .shape;
    document.add_part("cube", cube);
    let text = ogeom_io::write_step(&document, T).unwrap();
    let tolerances = "#900=FLATNESS_TOLERANCE('kept','',$,$);\n\
                      #901=(GEOMETRIC_TOLERANCE('twice','',$,$)FLATNESS_TOLERANCE()FLATNESS_TOLERANCE());\n\
                      ENDSEC;";
    let text = text.replacen(
        "ENDSEC;\nEND-ISO-10303-21;",
        &format!("{tolerances}\nEND-ISO-10303-21;"),
        1,
    );
    let import = ogeom_io::read_step(&text, T).unwrap();
    let names: Vec<&str> = import
        .document
        .pmi()
        .tolerances
        .iter()
        .map(|t| t.name.as_str())
        .collect();
    assert_eq!(names, ["kept"]);
    let warnings = &import.report.warnings;
    let named = "#901: a complex instance with two FLATNESS_TOLERANCE parts";
    assert_eq!(
        warnings.iter().filter(|w| w.contains(named)).count(),
        1,
        "{warnings:?}"
    );
}

/// A datum target whose placement names a point the file lacks, or that
/// states no placement, is left out with a warning naming it, where it
/// was read at the origin.
#[test]
fn a_datum_target_whose_placement_does_not_read_is_left_out() {
    let mut document = Document::new();
    let cube = ogeom_algo::make_box(document.model_mut(), Frame::WORLD, (1.0, 1.0, 1.0), T)
        .unwrap()
        .shape;
    let part = document.add_part("cube", cube);
    let Some(ProductKind::Part { shape }) = document.get(part).map(|p| p.kind.clone()) else {
        panic!("a part");
    };
    let face = ogeom_topo::explore_unique(document.model(), &shape, ogeom_topo::ShapeType::Face)
        .unwrap()[0]
        .node();
    let at = Point::new(7.0, 8.0, 9.0);
    let pmi = document.pmi_mut();
    pmi.datums.push(Datum {
        label: "A".to_owned(),
        items: vec![face],
    });
    pmi.targets.push(DatumTarget {
        datum: "A".to_owned(),
        index: 1,
        kind: DatumTargetKind::Point,
        at,
        frame: Some(Frame::WORLD.with_origin(at)),
        items: vec![face],
    });
    let text = ogeom_io::write_step(&document, T).unwrap();
    let read = ogeom_io::read_step(&text, T).unwrap();
    let targets = &read.document.pmi().targets;
    assert_eq!(targets.iter().map(|t| t.at).collect::<Vec<_>>(), [at]);

    let point = text
        .lines()
        .find(|l| l.contains("CARTESIAN_POINT('',(7.0,8.0,9.0))"))
        .unwrap()
        .split('=')
        .next()
        .unwrap();
    let (unread, placement) = edit_line(&text, &format!("',{point},"), |line| {
        line.replacen(&format!("',{point},"), "',#999999,", 1)
    });
    let (unplaced, _) = edit_line(&text, &format!("',({placement}),"), |line| {
        line.replacen(&format!("',({placement}),"), "',(),", 1)
    });
    let target = text
        .lines()
        .find(|l| l.contains("PLACED_DATUM_TARGET_FEATURE("))
        .unwrap()
        .split('=')
        .next()
        .unwrap();
    for (broken, why) in [
        (
            &unread,
            "its placement is not read: construction failed: the file references #999999",
        ),
        (&unplaced, "it states no placement"),
    ] {
        let read = ogeom_io::read_step(broken, T).unwrap();
        let targets = &read.document.pmi().targets;
        assert!(targets.is_empty(), "{why}: {targets:?}");
        let named = format!("{target}: a datum target is left out, {why}");
        let warnings = &read.report.warnings;
        assert!(
            warnings.iter().any(|w| w.starts_with(&named)),
            "{warnings:?}"
        );
    }
}
