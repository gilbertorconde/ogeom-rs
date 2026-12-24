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

/// A datum target whose identifier ends in no number, `A`, or starts with
/// none and ends in a letter, `1a`, is kept as target 1 of its datum, the
/// datum the file relates it to where the identifier names none, with a
/// warning naming the identifier, where it was left out.
#[test]
fn a_datum_target_with_no_target_number_is_kept_as_target_1() {
    let mut document = Document::new();
    let cube = ogeom_algo::make_box(document.model_mut(), Frame::WORLD, (1.0, 1.0, 1.0), T)
        .unwrap()
        .shape;
    let face = ogeom_topo::explore_unique(document.model(), &cube, ogeom_topo::ShapeType::Face)
        .unwrap()[0]
        .node();
    document.add_part("cube", cube);
    let at = Point::new(7.0, 8.0, 9.0);
    let pmi = document.pmi_mut();
    pmi.datums.push(Datum {
        label: "A".to_owned(),
        items: vec![face],
    });
    pmi.targets.push(DatumTarget {
        datum: "A".to_owned(),
        index: 2,
        kind: DatumTargetKind::Point,
        at,
        frame: Some(Frame::WORLD.with_origin(at)),
        items: vec![face],
    });
    let text = ogeom_io::write_step(&document, T).unwrap();
    for identifier in ["A", "1a"] {
        let (renamed, target) = edit_line(&text, "PLACED_DATUM_TARGET_FEATURE(", |line| {
            line.replacen(",.T.,'A2')", &format!(",.T.,'{identifier}')"), 1)
        });
        let read = ogeom_io::read_step(&renamed, T).unwrap();
        let targets = &read.document.pmi().targets;
        let found: Vec<(String, Point)> = targets.iter().map(|t| (t.identifier(), t.at)).collect();
        let warnings = &read.report.warnings;
        assert_eq!(found, [("A1".to_owned(), at)], "{identifier}: {warnings:?}");
        let expected = format!(
            "{target}: datum target '{identifier}' ends in no target number; it is read as \
             target 1"
        );
        assert!(warnings.contains(&expected), "{expected}\n{warnings:?}");
    }
}

/// A placement that names no usage is this usage's where what it relates
/// is the child's and the parent's shape representation through a plain
/// shape relationship from the ones the products name: written so, the
/// cube placed by its own stands at `(100,0,0)`, and with the placement
/// naming no usage the usage is left out with a warning, where the cube
/// stood at the origin.
#[test]
fn a_placement_naming_no_usage_is_tied_to_it_through_linked_representations() {
    let mut text = placed_cube();
    let sdrs: Vec<String> = text
        .lines()
        .filter(|l| l.contains("=SHAPE_DEFINITION_REPRESENTATION("))
        .map(str::to_owned)
        .collect();
    assert_eq!(sdrs.len(), 2);
    let mut extra = String::new();
    for (i, sdr) in sdrs.iter().enumerate() {
        let (head, rep) = sdr.trim_end_matches(");").rsplit_once(',').unwrap();
        let rep_line = text
            .lines()
            .find(|l| l.starts_with(&format!("{rep}=")))
            .unwrap();
        let context = rep_line.trim_end_matches(");").rsplit_once(',').unwrap().1;
        let own = 9001 + 2 * i;
        extra.push_str(&format!(
            "#{own}=SHAPE_REPRESENTATION('',(),{context});\n\
             #{link}=SHAPE_REPRESENTATION_RELATIONSHIP('','',#{own},{rep});\n",
            link = own + 1
        ));
        text = text.replacen(sdr, &format!("{head},#{own});"), 1);
    }
    let linked = text.replacen("ENDSEC;\nEND-ISO", &format!("{extra}ENDSEC;\nEND-ISO"), 1);
    let (origins, warnings) = placed_origins(&linked);
    assert_eq!(origins, [Point::new(100.0, 0.0, 0.0)], "{warnings:?}");

    let (nauo, cdsr) = usage_and_placement(&linked, "moved");
    let cdsr_id = cdsr.split('=').next().unwrap();
    let pds = cdsr.trim_end_matches(");").rsplit_once(',').unwrap().1;
    let unowned = linked.replacen(
        &format!("{pds}=PRODUCT_DEFINITION_SHAPE('','',{nauo});"),
        &format!("{pds}=PRODUCT_DEFINITION_SHAPE('','',$);"),
        1,
    );
    assert_ne!(unowned, linked);
    let (origins, warnings) = placed_origins(&unowned);
    assert!(origins.is_empty(), "{origins:?}");
    let expected = format!(
        "{nauo}: an assembly usage is left out, its placement is not read: construction \
         failed: no CONTEXT_DEPENDENT_SHAPE_REPRESENTATION names it, and {cdsr_id} does not say \
         which usage it places, while it relates a representation of this usage's"
    );
    assert!(
        warnings.iter().any(|w| w.starts_with(&expected)),
        "{expected}\n{warnings:?}"
    );
}

/// An assembly `top` of three boxes of sides 1, 2 and 3, `a`, `b` and `c`,
/// placed at x = 10, 20 and 30 by usages named after them, written to STEP.
fn three_parts() -> String {
    let mut document = Document::new();
    let top = document.add_assembly("top");
    for (name, side, x) in [("a", 1.0, 10.0), ("b", 2.0, 20.0), ("c", 3.0, 30.0)] {
        let shape = ogeom_algo::make_box(document.model_mut(), Frame::WORLD, (side, side, side), T)
            .unwrap()
            .shape;
        let part = document.add_part(name, shape);
        let at = Transform::translation(Vector::new(x, 0.0, 0.0));
        document
            .add_instance(top, part, at, Some(format!("{name}-use")))
            .unwrap();
    }
    ogeom_io::write_step(&document, T).unwrap()
}

/// The usage named `name`'s id and its `CONTEXT_DEPENDENT_SHAPE_REPRESENTATION`'s line.
fn usage_and_placement<'a>(text: &'a str, name: &str) -> (&'a str, &'a str) {
    let nauo = text
        .lines()
        .find(|l| l.contains(&format!("=NEXT_ASSEMBLY_USAGE_OCCURRENCE('{name}'")))
        .unwrap()
        .split('=')
        .next()
        .unwrap();
    let pds = text
        .lines()
        .find(|l| l.contains(&format!("=PRODUCT_DEFINITION_SHAPE('','',{nauo})")))
        .unwrap()
        .split('=')
        .next()
        .unwrap();
    let cdsr = text
        .lines()
        .find(|l| {
            l.contains("=CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(")
                && l.ends_with(&format!(",{pds});"))
        })
        .unwrap();
    (nauo, cdsr)
}

/// A placement that does not say which usage it places, here `a`'s, leaves
/// out the usages it could be the placement of: `a`'s, whose two
/// representations it relates, and `c`'s, whose placement is gone and
/// whose parent's representation it relates, each with a warning naming
/// the usage, its part and its assembly and what goes with it. `b`, placed
/// by its own, stands where it does.
#[test]
fn a_placement_naming_no_usage_leaves_out_the_usages_it_could_place() {
    let text = three_parts();
    let (a, a_placement) = usage_and_placement(&text, "a-use");
    let (c, c_placement) = usage_and_placement(&text, "c-use");
    let (head, _) = a_placement.rsplit_once(",#").unwrap();
    let text = text
        .replacen(a_placement, &format!("{head},#99999);"), 1)
        .replacen(&format!("{c_placement}\n"), "", 1);
    let (origins, warnings) = placed_origins(&text);
    assert_eq!(origins, [Point::new(20.0, 0.0, 0.0)], "{warnings:?}");
    let left: Vec<&String> = warnings.iter().filter(|w| w.contains("left out")).collect();
    assert_eq!(left.len(), 2, "{warnings:?}");
    for (warning, usage, name) in [(left[0], a, "a"), (left[1], c, "c")] {
        let expected =
            format!("{usage}: an assembly usage is left out, its placement is not read: ");
        assert!(warning.starts_with(&expected), "{left:?}");
        for part in [
            "does not say which usage it places, while it relates a representation of this usage's"
                .to_owned(),
            format!("usage '{name}-use' places '{name}' in 'top'; left out with it: '{name}'"),
        ] {
            assert!(warning.contains(&part), "{part}: {left:?}");
        }
    }
}

/// The tolerance and the datum on a part whose one usage is left out go
/// with it, each with a warning naming it and the part, rather than stay
/// on topology no occurrence holds; written again, nothing attaches them
/// to another product.
#[test]
fn pmi_on_a_part_left_out_is_dropped_with_a_warning() {
    let mut document = Document::new();
    let cube = ogeom_algo::make_box(document.model_mut(), Frame::WORLD, (1.0, 1.0, 1.0), T)
        .unwrap()
        .shape;
    let faces =
        ogeom_topo::explore_unique(document.model(), &cube, ogeom_topo::ShapeType::Face).unwrap();
    let part = document.add_part("cube", cube);
    let top = document.add_assembly("top");
    let at = Transform::translation(Vector::new(100.0, 0.0, 0.0));
    document
        .add_instance(top, part, at, Some("moved".to_owned()))
        .unwrap();
    let pmi = document.pmi_mut();
    pmi.datums.push(Datum {
        label: "A".to_owned(),
        items: vec![faces[0].node()],
    });
    pmi.tolerances.push(ogeom_doc::GeometricTolerance {
        kind: "flatness".to_owned(),
        name: "flat".to_owned(),
        magnitude: 0.1,
        items: vec![faces[1].node()],
        ..Default::default()
    });
    let text = ogeom_io::write_step(&document, T).unwrap();
    let read = ogeom_io::read_step(&text, T).unwrap();
    assert_eq!(read.document.pmi().tolerances.len(), 1);
    assert_eq!(read.document.pmi().datums.len(), 1);

    let (broken, _) = edit_line(&text, "=ITEM_DEFINED_TRANSFORMATION(", |line| {
        let (head, _) = line.rsplit_once(",#").unwrap();
        format!("{head},#99999);")
    });
    let read = ogeom_io::read_step(&broken, T).unwrap();
    let pmi = read.document.pmi();
    assert!(pmi.tolerances.is_empty(), "{:?}", pmi.tolerances);
    assert!(pmi.datums.is_empty(), "{:?}", pmi.datums);
    let warnings = &read.report.warnings;
    for expected in [
        "tolerance 'flat' is dropped: it is on 'cube', which is left out",
        "datum 'A' is dropped: it is on 'cube', which is left out",
    ] {
        assert!(
            warnings.iter().any(|w| w == expected),
            "{expected}: {warnings:?}"
        );
    }
    assert!(
        warnings
            .iter()
            .any(|w| w.contains("usage 'moved' places 'cube' in 'top'")),
        "{warnings:?}"
    );
}

/// A datum target's size reads written as a plain measure item, its value
/// and unit its own attributes; a size that is no length, and a property
/// naming no representation, leave the target out with a warning naming
/// what did not read, where the target read without its size, a line
/// taken for a point.
#[test]
fn a_datum_target_whose_size_does_not_read_is_left_out() {
    let mut document = Document::new();
    let cube = ogeom_algo::make_box(document.model_mut(), Frame::WORLD, (1.0, 1.0, 1.0), T)
        .unwrap()
        .shape;
    let face = ogeom_topo::explore_unique(document.model(), &cube, ogeom_topo::ShapeType::Face)
        .unwrap()[0]
        .node();
    document.add_part("cube", cube);
    let at = Point::new(0.5, 0.5, 0.0);
    let pmi = document.pmi_mut();
    pmi.datums.push(Datum {
        label: "A".to_owned(),
        items: vec![face],
    });
    pmi.targets.push(DatumTarget {
        datum: "A".to_owned(),
        index: 1,
        kind: DatumTargetKind::Line { length: 5.0 },
        at,
        frame: Some(Frame::WORLD.with_origin(at)),
        items: vec![face],
    });
    let text = ogeom_io::write_step(&document, T).unwrap();
    let kinds = |text: &str| {
        let read = ogeom_io::read_step(text, T).unwrap();
        let kinds: Vec<DatumTargetKind> =
            read.document.pmi().targets.iter().map(|t| t.kind).collect();
        (kinds, read.report.warnings)
    };
    assert_eq!(kinds(&text).0, [DatumTargetKind::Line { length: 5.0 }]);

    let (size, line) = {
        let line = text
            .lines()
            .find(|l| l.contains("MEASURE_REPRESENTATION_ITEM"))
            .unwrap();
        (line.split('=').next().unwrap(), line)
    };
    let unit = line.rsplit_once(",#").unwrap().1.split(')').next().unwrap();
    let plain = text.replacen(
        line,
        &format!("{size}=MEASURE_REPRESENTATION_ITEM('target length',LENGTH_MEASURE(5.),#{unit});"),
        1,
    );
    let (found, warnings) = kinds(&plain);
    assert_eq!(
        found,
        [DatumTargetKind::Line { length: 5.0 }],
        "{warnings:?}"
    );

    let target = text
        .lines()
        .find(|l| l.contains("PLACED_DATUM_TARGET_FEATURE("))
        .unwrap()
        .split('=')
        .next()
        .unwrap();
    let angle = text.replacen(
        line,
        &format!(
            "{size}=MEASURE_REPRESENTATION_ITEM('target length',PLANE_ANGLE_MEASURE(5.),#{unit});"
        ),
        1,
    );
    let property = text
        .lines()
        .find(|l| l.contains("=PROPERTY_DEFINITION(") && l.ends_with(&format!(",{target});")))
        .unwrap()
        .split('=')
        .next()
        .unwrap();
    let sdr = text
        .lines()
        .find(|l| l.contains(&format!("=SHAPE_DEFINITION_REPRESENTATION({property},")))
        .unwrap();
    let sdr_id = sdr.split('=').next().unwrap();
    let (head, _) = sdr.rsplit_once(",#").unwrap();
    let unrepresented = text.replacen(sdr, &format!("{head},#99999);"), 1);
    for (broken, why) in [
        (angle, format!("its size {size} is no length that reads")),
        (
            unrepresented,
            format!("its property {sdr_id} names #99999, which is no representation this reads"),
        ),
    ] {
        let (found, warnings) = kinds(&broken);
        assert!(found.is_empty(), "{why}: {found:?}");
        let expected = format!("{target}: a datum target is left out, {why}");
        assert!(
            warnings.iter().any(|w| w == &expected),
            "{expected}\n{warnings:?}"
        );
    }
}
