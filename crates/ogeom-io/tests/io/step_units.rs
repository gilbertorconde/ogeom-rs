//! Each representation read in the units of its own context: a shape in
//! inches beside an empty representation in metres, whichever is numbered
//! first, an assembly whose parts are in different units, and an
//! assembly's placements in units of their own. The expected volumes and
//! places are the closed forms of boxes.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_core::Tolerances;
use ogeom_doc::Document;
use ogeom_math::{Frame, Point, Transform, Vector};
use ogeom_mesh::Deflection;

const T: Tolerances = Tolerances::millimetres();
const INCH: f64 = 25.4;

/// `text` with every instance number raised by `by`, leaving the numbers
/// under `by` free.
fn shift_ids(text: &str, by: u64) -> String {
    let mut out = String::with_capacity(text.len());
    let mut chars = text.chars().peekable();
    while let Some(c) = chars.next() {
        out.push(c);
        if c != '#' {
            continue;
        }
        let mut digits = String::new();
        while let Some(d) = chars.peek().copied().filter(char::is_ascii_digit) {
            digits.push(d);
            chars.next();
        }
        if !digits.is_empty() {
            out.push_str(&(digits.parse::<u64>().unwrap() + by).to_string());
        }
    }
    out
}

/// `text` with `extra` entities added at the end of its data.
fn with_entities(text: &str, extra: &str) -> String {
    let out = text.replacen("ENDSEC;\nEND-ISO", &format!("{extra}ENDSEC;\nEND-ISO"), 1);
    assert_ne!(out, text);
    out
}

/// The line of the entity numbered `id`.
fn line_of<'a>(text: &'a str, id: &str) -> &'a str {
    let head = format!("{id}=");
    text.lines().find(|l| l.starts_with(&head)).unwrap()
}

/// The id of the first entity whose line holds `needle`, and the line.
fn line_with<'a>(text: &'a str, needle: &str) -> (&'a str, &'a str) {
    let line = text
        .lines()
        .find(|l| l.contains(needle))
        .unwrap_or_else(|| panic!("no line holds {needle}"));
    (line.split('=').next().unwrap(), line)
}

/// A context `#{id}` in inches, its units numbered from `id + 1`.
fn inch_context(id: u64) -> String {
    format!(
        "#{id}=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#{a},#{d}))\
         REPRESENTATION_CONTEXT('',''));\n\
         #{a}=(CONVERSION_BASED_UNIT('INCH',#{b})LENGTH_UNIT()NAMED_UNIT(#{c}));\n\
         #{b}=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#{e});\n\
         #{c}=DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.);\n\
         #{d}=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));\n\
         #{e}=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));\n",
        a = id + 1,
        b = id + 2,
        c = id + 3,
        d = id + 4,
        e = id + 5,
    )
}

/// A context `#{id}` in metres, its units numbered `id + 1` and `id + 2`.
fn metre_context(id: u64) -> String {
    format!(
        "#{id}=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#{a},#{b}))\
         REPRESENTATION_CONTEXT('',''));\n\
         #{a}=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT($,.METRE.));\n\
         #{b}=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));\n",
        a = id + 1,
        b = id + 2,
    )
}

/// The representation `rep` moved to context `context`.
fn in_context(text: &str, rep: &str, context: &str) -> String {
    let line = line_of(text, rep);
    let (head, _) = line.rsplit_once(",#").unwrap();
    text.replacen(line, &format!("{head},{context});"), 1)
}

/// Every occurrence's part name, volume and centre.
fn occurrences(text: &str) -> (Vec<(String, f64, Point)>, Vec<String>) {
    let import = ogeom_io::read_step(text, T).unwrap();
    let document = &import.document;
    let mut out = Vec::new();
    for root in document.roots() {
        for occurrence in document.occurrences_of(root).unwrap() {
            let mass = ogeom_algo::volume_properties(
                document.model(),
                &occurrence.shape,
                Deflection::default(),
                T,
            )
            .unwrap();
            let name = document.get(occurrence.part).unwrap().name.clone();
            out.push((name, mass.mass, mass.centre));
        }
    }
    out.sort_by(|a, b| a.0.cmp(&b.0));
    (out, import.report.warnings)
}

fn near(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-9 * b.abs().max(1.0)
}

fn near_point(a: Point, b: Point) -> bool {
    (a - b).magnitude() <= 1e-9 * (1.0 + b.to_vector().magnitude())
}

/// A unit cube in inches, written beside an empty shape representation in
/// metres, reads as a cube of one inch whether the empty one is numbered
/// before it or after: a representation holding nothing says nothing of
/// the units the shapes are in.
#[test]
fn an_empty_representation_in_metres_leaves_a_shape_in_inches() {
    let mut document = Document::new();
    let cube = ogeom_algo::make_box(document.model_mut(), Frame::WORLD, (1.0, 1.0, 1.0), T)
        .unwrap()
        .shape;
    document.add_part("cube", cube);
    let text = shift_ids(&ogeom_io::write_step(&document, T).unwrap(), 1000);
    let (rep, _) = line_with(&text, "=ADVANCED_BREP_SHAPE_REPRESENTATION(");
    let inches = with_entities(&in_context(&text, rep, "#9000"), &inch_context(9000));
    for (first, ids) in [("before", [1, 4]), ("after", [9100, 9104])] {
        let empty = format!(
            "#{}=SHAPE_REPRESENTATION('',(),#{});\n{}",
            ids[1],
            ids[0],
            metre_context(ids[0])
        );
        let text = with_entities(&inches, &empty);
        let import = ogeom_io::read_step(&text, T).unwrap();
        let mass = ogeom_algo::volume_properties(
            import.document.model(),
            &import.solids[0],
            Deflection::default(),
            T,
        )
        .unwrap();
        assert!(
            near(mass.mass, INCH.powi(3)),
            "metres numbered {first}: {}",
            mass.mass
        );
        assert_eq!(import.report.scale_mm, INCH, "metres numbered {first}");
    }
}

/// The two parts and the assembly of [`two_units`], written in
/// millimetres: `small`, a unit cube placed at `(100,0,0)`, and `inch`, a
/// 2 by 3 by 4 box placed at `(0,50,0)`.
fn two_parts() -> String {
    let mut document = Document::new();
    let small = ogeom_algo::make_box(document.model_mut(), Frame::WORLD, (1.0, 1.0, 1.0), T)
        .unwrap()
        .shape;
    let inch = ogeom_algo::make_box(document.model_mut(), Frame::WORLD, (2.0, 3.0, 4.0), T)
        .unwrap()
        .shape;
    let small = document.add_part("small", small);
    let inch = document.add_part("inch", inch);
    let top = document.add_assembly("top");
    for (part, x, y) in [(small, 100.0, 0.0), (inch, 0.0, 50.0)] {
        let at = Transform::translation(Vector::new(x, y, 0.0));
        document.add_instance(top, part, at, None).unwrap();
    }
    ogeom_io::write_step(&document, T).unwrap()
}

/// An assembly whose parts are in different units: the box `inch` states
/// its numbers in inches, so it is 2 by 3 by 4 inches, and the placement
/// of it its usage states in its own representation, moved to `(1,0,0)`,
/// is an inch along X. The unit cube beside it stays in millimetres, and
/// so does the assembly's own placement of each.
#[test]
fn an_assembly_reads_each_part_in_its_own_units() {
    let text = two_parts();
    let (rep, _) = line_with(&text, "=ADVANCED_BREP_SHAPE_REPRESENTATION('inch'");
    let text = in_context(&text, rep, "#9000");
    // The usage of `inch` aligns the placement in its representation with
    // one in the assembly's; that one moves to (1,0,0) in inches.
    let (_, relationship) = line_with(&text, &format!("REPRESENTATION_RELATIONSHIP('','',{rep},"));
    let idt = relationship
        .split_once("REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(")
        .unwrap()
        .1
        .split_once(')')
        .unwrap()
        .0;
    let idt_line = line_of(&text, idt);
    let item_1 = idt_line.split(',').nth(2).unwrap();
    let text = text.replacen(idt_line, &idt_line.replacen(item_1, "#9011", 1), 1);
    let rep_line = line_of(&text, rep);
    let text = text.replacen(rep_line, &rep_line.replacen(",(", ",(#9011,", 1), 1);
    let (_, origin_frame) = line_with(&text, "=AXIS2_PLACEMENT_3D('',");
    let axes = origin_frame
        .split_once("',")
        .unwrap()
        .1
        .split_once(',')
        .unwrap()
        .1;
    let extra = format!(
        "{}#9010=CARTESIAN_POINT('',(1.,0.,0.));\n#9011=AXIS2_PLACEMENT_3D('',#9010,{axes}\n",
        inch_context(9000)
    );
    let text = with_entities(&text, &extra);

    let (found, warnings) = occurrences(&text);
    let names: Vec<&str> = found.iter().map(|(n, ..)| n.as_str()).collect();
    assert_eq!(names, ["inch", "small"], "{warnings:?}");
    let (_, volume, centre) = found[0];
    assert!(near(volume, 24.0 * INCH.powi(3)), "{volume}");
    // The box's centre (1, 1.5, 2) inches from its corner; its placement
    // an inch along X lands on (0, 50, 0).
    let expected = Point::new(INCH - INCH, 1.5 * INCH + 50.0, 2.0 * INCH);
    assert!(near_point(centre, expected), "{centre:?}");
    let (_, volume, centre) = found[1];
    assert!(near(volume, 1.0), "{volume}");
    assert!(
        near_point(centre, Point::new(100.5, 0.5, 0.5)),
        "{centre:?}"
    );
    assert!(
        warnings.iter().all(|w| !w.contains("left out")),
        "{warnings:?}"
    );
}

/// An assembly's own representation in metres, holding nothing but its
/// placements, places its part in metres, the part itself in millimetres:
/// the unit cube at `(100,0,0)` stands 100 metres along X.
#[test]
fn an_assembly_placement_is_read_in_its_own_representation_s_units() {
    let mut document = Document::new();
    let cube = ogeom_algo::make_box(document.model_mut(), Frame::WORLD, (1.0, 1.0, 1.0), T)
        .unwrap()
        .shape;
    let part = document.add_part("cube", cube);
    let top = document.add_assembly("top");
    let at = Transform::translation(Vector::new(100.0, 0.0, 0.0));
    document.add_instance(top, part, at, None).unwrap();
    let text = ogeom_io::write_step(&document, T).unwrap();
    let (top_rep, _) = line_with(&text, "=SHAPE_REPRESENTATION('top'");
    let text = with_entities(&in_context(&text, top_rep, "#9000"), &metre_context(9000));
    let (found, warnings) = occurrences(&text);
    assert_eq!(found.len(), 1, "{warnings:?}");
    let (_, volume, centre) = found[0];
    assert!(near(volume, 1.0), "{volume}");
    assert!(
        near_point(centre, Point::new(100_000.5, 0.5, 0.5)),
        "{centre:?}"
    );
}
