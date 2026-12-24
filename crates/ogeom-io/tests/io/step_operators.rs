//! Cartesian transformation operators as the schema states them: read in
//! its attribute order, simple or complex; their axes as its `base_axis`
//! derives them, a mirror read as a mirror and a scale as a scale; placing
//! an assembly's part through the relationship or a mapped item's target.
//! Each expected point is worked by hand from the standard's definition,
//! `p -> origin + scale * (p.x u1 + p.y u2 + p.z u3)`.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_core::Tolerances;
use ogeom_doc::Document;
use ogeom_math::{Frame, Point, Transform, Vector};
use ogeom_mesh::Deflection;

const T: Tolerances = Tolerances::millimetres();

/// A unit cube placed 100 along X in an assembly, written to STEP; with
/// `metres`, the same numbers stated in metres.
pub(crate) fn placed_cube(metres: bool) -> String {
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
    let text = ogeom_io::write_step(&document, T).unwrap();
    if metres {
        let metre = text.replacen("SI_UNIT(.MILLI.,.METRE.)", "SI_UNIT($,.METRE.)", 1);
        assert_ne!(metre, text);
        metre
    } else {
        text
    }
}

/// The id of the first entity whose line holds `needle`, and the line.
fn line_with<'a>(text: &'a str, needle: &str) -> (&'a str, &'a str) {
    let line = text
        .lines()
        .find(|l| l.contains(needle))
        .unwrap_or_else(|| panic!("no line holds {needle}"));
    (line.split('=').next().unwrap(), line)
}

/// `text` with `extra` entities added at the end of its data.
fn with_entities(text: &str, extra: &str) -> String {
    let out = text.replacen("ENDSEC;\nEND-ISO", &format!("{extra}ENDSEC;\nEND-ISO"), 1);
    assert_ne!(out, text);
    out
}

/// The child's representation, the parent's, and the placement in the
/// child's, of the written assembly's one usage.
fn usage_parts(text: &str) -> (String, String, String) {
    let (_, relationship) = line_with(text, "REPRESENTATION_RELATIONSHIP('','',");
    let ends = relationship
        .split_once("REPRESENTATION_RELATIONSHIP('','',")
        .unwrap()
        .1;
    let (child, rest) = ends.split_once(',').unwrap();
    let parent = rest.split_once(')').unwrap().0;
    let (_, idt) = line_with(text, "=ITEM_DEFINED_TRANSFORMATION(");
    let item_1 = idt.split(',').nth(2).unwrap();
    assert!(text.contains(&format!("\n{parent}=SHAPE_REPRESENTATION('top'")));
    (child.to_owned(), parent.to_owned(), item_1.to_owned())
}

/// An operator's attributes: axis1, axis2, the origin, the scale and
/// axis3, each axis its direction's ratios.
#[derive(Clone, Copy)]
struct Operator {
    axis1: Option<[f64; 3]>,
    axis2: Option<[f64; 3]>,
    origin: [f64; 3],
    scale: Option<f64>,
    axis3: Option<[f64; 3]>,
}

const AT_REST: Operator = Operator {
    axis1: None,
    axis2: None,
    origin: [0.0; 3],
    scale: None,
    axis3: None,
};

/// `x` as an exchange file's real, whose mantissa holds a point.
fn real(x: f64) -> String {
    let text = format!("{x:?}");
    match text.split_once('e') {
        Some((mantissa, exponent)) if !mantissa.contains('.') => format!("{mantissa}.E{exponent}"),
        _ => text.replace('e', "E"),
    }
}

/// The operator as entity `#9050`, written simple or complex, with the
/// entities it names from `#9051` on.
fn operator_entities(op: Operator, complex: bool) -> String {
    let mut extra = String::new();
    let mut next = 9051;
    let mut direction = |ratios: Option<[f64; 3]>, extra: &mut String| match ratios {
        None => "$".to_owned(),
        Some([x, y, z]) => {
            let id = next;
            next += 1;
            extra.push_str(&format!(
                "#{id}=DIRECTION('',({},{},{}));\n",
                real(x),
                real(y),
                real(z)
            ));
            format!("#{id}")
        }
    };
    let axis1 = direction(op.axis1, &mut extra);
    let axis2 = direction(op.axis2, &mut extra);
    let axis3 = direction(op.axis3, &mut extra);
    let [x, y, z] = op.origin;
    extra.push_str(&format!(
        "#9060=CARTESIAN_POINT('',({},{},{}));\n",
        real(x),
        real(y),
        real(z)
    ));
    let scale = op.scale.map_or_else(|| "$".to_owned(), real);
    let body = if complex {
        format!(
            "(CARTESIAN_TRANSFORMATION_OPERATOR({axis1},{axis2},#9060,{scale})\
             CARTESIAN_TRANSFORMATION_OPERATOR_3D({axis3})\
             FUNCTIONALLY_DEFINED_TRANSFORMATION('','')\
             GEOMETRIC_REPRESENTATION_ITEM()REPRESENTATION_ITEM(''))"
        )
    } else {
        format!(
            "CARTESIAN_TRANSFORMATION_OPERATOR_3D('','',$,{axis1},{axis2},#9060,{scale},{axis3})"
        )
    };
    format!("#9050={body};\n{extra}")
}

/// How the usage is placed by the operator.
#[derive(Clone, Copy, Debug)]
enum Placing {
    /// As the relationship's transformation, the child's representation first.
    Relationship,
    /// As the relationship's transformation, the parent's representation first.
    Reversed,
    /// As the target of a mapped item of the child's representation in the
    /// parent's, the relationship stating no transformation.
    Mapped,
}

/// The written assembly with its usage placed by `op`.
fn placed_by(text: &str, op: Operator, complex: bool, placing: Placing) -> String {
    let (child, parent, item_1) = usage_parts(text);
    let operator = operator_entities(op, complex);
    let (idt, idt_line) = line_with(text, "=ITEM_DEFINED_TRANSFORMATION(");
    let (rr, rr_line) = line_with(text, "REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(");
    match placing {
        Placing::Relationship | Placing::Reversed => {
            let text = text.replacen(idt_line, &format!("{idt}=SHAPE_ASPECT('','',$,.F.);"), 1);
            let text = text.replacen(&format!("({idt})"), "(#9050)", 1);
            let text = if matches!(placing, Placing::Reversed) {
                text.replacen(
                    &format!("('','',{child},{parent})"),
                    &format!("('','',{parent},{child})"),
                    1,
                )
            } else {
                text
            };
            with_entities(&text, &operator)
        }
        Placing::Mapped => {
            let plain = format!(
                "{rr}=(REPRESENTATION_RELATIONSHIP('','',{child},{parent})\
                 SHAPE_REPRESENTATION_RELATIONSHIP());"
            );
            let text = text.replacen(rr_line, &plain, 1);
            let holder = format!("{parent}=SHAPE_REPRESENTATION('top',(");
            let text = text.replacen(&holder, &format!("{holder}#9071,"), 1);
            let map = format!(
                "#9070=REPRESENTATION_MAP({item_1},{child});\n#9071=MAPPED_ITEM('',#9070,#9050);\n"
            );
            with_entities(&text, &format!("{operator}{map}"))
        }
    }
}

/// The one occurrence's placement, and the warnings.
fn occurrence(text: &str) -> (Option<(Transform, f64, Point)>, Vec<String>) {
    let import = ogeom_io::read_step(text, T).unwrap();
    let document = &import.document;
    let mut found = None;
    for root in document.roots() {
        for occurrence in document.occurrences_of(root).unwrap() {
            assert!(found.is_none(), "one occurrence");
            let placed = occurrence
                .shape
                .transform(document.model().datums())
                .unwrap();
            let mass = ogeom_algo::volume_properties(
                document.model(),
                &occurrence.shape,
                Deflection::default(),
                T,
            )
            .unwrap();
            found = Some((placed, mass.mass, mass.centre));
        }
    }
    (found, import.report.warnings)
}

/// A point and where an operator takes it, before the origin is added.
type PointPair = ([f64; 3], [f64; 3]);

fn near(a: Point, b: Point) -> bool {
    (a - b).magnitude() <= 1e-9 * (1.0 + b.to_vector().magnitude())
}

/// Each operator of the table places the cube where the standard says, in
/// a millimetre file and a metre one, simple or complex, through the
/// relationship either way round or a mapped item. `turned` is
/// `scale * (p.x u1 + p.y u2 + p.z u3)` for the point beside it, worked by
/// hand; the origin adds in the file's unit. The first three rows are the
/// ones the shorter order read wrong: a lone axis3 along -Z and a swap of
/// X and Y are mirrors, and so is axis2 along -Y.
#[test]
fn an_operator_places_the_part_as_the_standard_states() {
    let table: [(&str, Operator, [PointPair; 3]); 7] = [
        (
            "axis3 along -Z alone",
            Operator {
                axis3: Some([0.0, 0.0, -1.0]),
                ..AT_REST
            },
            [
                ([0.0, 10.0, 0.0], [0.0, 10.0, 0.0]),
                ([10.0, 0.0, 0.0], [10.0, 0.0, 0.0]),
                ([0.0, 0.0, 10.0], [0.0, 0.0, -10.0]),
            ],
        ),
        (
            "axis1 X, axis2 -Y, axis3 Z",
            Operator {
                axis1: Some([1.0, 0.0, 0.0]),
                axis2: Some([0.0, -1.0, 0.0]),
                axis3: Some([0.0, 0.0, 1.0]),
                ..AT_REST
            },
            [
                ([0.0, 10.0, 0.0], [0.0, -10.0, 0.0]),
                ([10.0, 0.0, 0.0], [10.0, 0.0, 0.0]),
                ([0.0, 0.0, 10.0], [0.0, 0.0, 10.0]),
            ],
        ),
        (
            "axis1 Y, axis2 X, no axis3",
            Operator {
                axis1: Some([0.0, 1.0, 0.0]),
                axis2: Some([1.0, 0.0, 0.0]),
                ..AT_REST
            },
            [
                ([0.0, 0.0, 10.0], [0.0, 0.0, 10.0]),
                ([10.0, 0.0, 0.0], [0.0, 10.0, 0.0]),
                ([0.0, 10.0, 0.0], [10.0, 0.0, 0.0]),
            ],
        ),
        (
            "a quarter turn about Z by ratios of other lengths",
            Operator {
                axis1: Some([0.0, 4.0, 0.0]),
                axis2: Some([-2.0, 0.0, 0.0]),
                axis3: Some([0.0, 0.0, 3.0]),
                ..AT_REST
            },
            [
                ([10.0, 0.0, 0.0], [0.0, 10.0, 0.0]),
                ([0.0, 10.0, 0.0], [-10.0, 0.0, 0.0]),
                ([0.0, 0.0, 10.0], [0.0, 0.0, 10.0]),
            ],
        ),
        (
            "axis1 leaning out of the plane square to axis3",
            Operator {
                axis1: Some([1.0, 0.0, 1.0]),
                ..AT_REST
            },
            [
                ([1.0, 2.0, 3.0], [1.0, 2.0, 3.0]),
                ([10.0, 0.0, 0.0], [10.0, 0.0, 0.0]),
                ([0.0, 10.0, 0.0], [0.0, 10.0, 0.0]),
            ],
        ),
        (
            "a scale of two from (5,0,0)",
            Operator {
                origin: [5.0, 0.0, 0.0],
                scale: Some(2.0),
                ..AT_REST
            },
            [
                ([1.0, 2.0, 3.0], [2.0, 4.0, 6.0]),
                ([0.0, 0.0, 0.0], [0.0, 0.0, 0.0]),
                ([-1.0, 0.0, 0.5], [-2.0, 0.0, 1.0]),
            ],
        ),
        (
            "the identity",
            Operator {
                scale: Some(1.0),
                ..AT_REST
            },
            [
                ([1.0, 2.0, 3.0], [1.0, 2.0, 3.0]),
                ([0.0, 0.0, 0.0], [0.0, 0.0, 0.0]),
                ([-4.0, 5.0, 6.0], [-4.0, 5.0, 6.0]),
            ],
        ),
    ];
    for metres in [false, true] {
        let unit = if metres { 1000.0 } else { 1.0 };
        let text = placed_cube(metres);
        for (name, op, points) in table {
            for complex in [false, true] {
                for placing in [Placing::Relationship, Placing::Reversed, Placing::Mapped] {
                    let case = format!("{name}, metres {metres}, complex {complex}, {placing:?}");
                    let (found, warnings) = occurrence(&placed_by(&text, op, complex, placing));
                    let Some((placed, ..)) = found else {
                        panic!("{case}: left out: {warnings:?}");
                    };
                    let [ox, oy, oz] = op.origin;
                    let origin = Vector::new(ox, oy, oz) * unit;
                    for ([px, py, pz], [tx, ty, tz]) in points {
                        let p = Point::new(px, py, pz);
                        let expected = Point::ORIGIN + origin + Vector::new(tx, ty, tz);
                        // Reversed, the operator takes the parent into the
                        // child, and the child is placed by its inverse.
                        let (from, to) = match placing {
                            Placing::Reversed => (expected, p),
                            _ => (p, expected),
                        };
                        let got = placed.apply(from);
                        assert!(near(got, to), "{case}: {from:?} -> {got:?}, not {to:?}");
                    }
                    assert!(
                        warnings.iter().all(|w| !w.contains("left out")),
                        "{case}: {warnings:?}"
                    );
                }
            }
        }
    }
}

/// A mirrored part and a scaled one have the volume, the handedness and
/// the place the closed form gives: the cube of side `L` mirrored in the
/// XY plane fills `[0,L]x[0,L]x[-L,0]`, volume `L^3` and centre
/// `(L/2, L/2, -L/2)`, its faces still facing out (a volume is refused
/// where they face in); scaled by two from `o` it fills `o + [0,2L]^3`,
/// volume `8 L^3` and centre `o + (L, L, L)`.
#[test]
fn a_mirrored_or_scaled_part_has_the_closed_form_volume_and_place() {
    let mirror = Operator {
        axis3: Some([0.0, 0.0, -1.0]),
        ..AT_REST
    };
    let scaled = Operator {
        origin: [5.0, 0.0, 0.0],
        scale: Some(2.0),
        ..AT_REST
    };
    for metres in [false, true] {
        let side: f64 = if metres { 1000.0 } else { 1.0 };
        let text = placed_cube(metres);
        for placing in [Placing::Relationship, Placing::Mapped] {
            let case = format!("metres {metres}, {placing:?}");
            let (found, warnings) = occurrence(&placed_by(&text, mirror, false, placing));
            let (placed, volume, centre) = found.unwrap_or_else(|| panic!("{case}: {warnings:?}"));
            assert!(!placed.preserves_handedness(), "{case}: a mirror");
            assert!(
                (volume - side.powi(3)).abs() <= 1e-9 * side.powi(3),
                "{case}: {volume}"
            );
            let expected = Point::new(side / 2.0, side / 2.0, -side / 2.0);
            assert!(near(centre, expected), "{case}: {centre:?}");

            let (found, warnings) = occurrence(&placed_by(&text, scaled, true, placing));
            let (placed, volume, centre) = found.unwrap_or_else(|| panic!("{case}: {warnings:?}"));
            assert!(placed.preserves_handedness(), "{case}");
            assert_eq!(placed.scale_factor(), 2.0, "{case}");
            let eight = 8.0 * side.powi(3);
            assert!((volume - eight).abs() <= 1e-9 * eight, "{case}: {volume}");
            let o = 5.0 * if metres { 1000.0 } else { 1.0 };
            let expected = Point::new(o + side, side, side);
            assert!(near(centre, expected), "{case}: {centre:?}");
        }
    }
}

/// What the standard leaves undefined, or this reader cannot hold, is
/// refused by name and the usage left out: the shorter attribute order no
/// writer was found to use, axis1 along axis3, axis2 in the plane of the
/// other two (here axis3 along Y with no axis2, which leaves Y itself), a
/// scale that is not positive, a part this reader does not know, and an
/// operator between representations in different units.
#[test]
fn an_operator_the_standard_leaves_undefined_is_refused_by_name() {
    let text = placed_cube(false);
    let refused = |text: &str, why: &str| {
        let (found, warnings) = occurrence(text);
        assert!(found.is_none(), "{why}: placed");
        assert!(
            warnings
                .iter()
                .any(|w| w.contains("an assembly usage is left out") && w.contains(why)),
            "{why}: {warnings:?}"
        );
    };
    let (idt, idt_line) = line_with(&text, "=ITEM_DEFINED_TRANSFORMATION(");
    let shorter = text
        .replacen(idt_line, &format!("{idt}=SHAPE_ASPECT('','',$,.F.);"), 1)
        .replacen(&format!("({idt})"), "(#9050)", 1);
    let shorter = with_entities(
        &shorter,
        "#9050=CARTESIAN_TRANSFORMATION_OPERATOR_3D('',$,$,#9060,1.,$);\n\
         #9060=CARTESIAN_POINT('',(0.,0.,0.));\n",
    );
    refused(
        &shorter,
        "#9050: a CARTESIAN_TRANSFORMATION_OPERATOR_3D with 6 attributes, where the schema lists 8",
    );
    for (op, why) in [
        (
            Operator {
                axis1: Some([0.0, 0.0, 2.0]),
                ..AT_REST
            },
            "whose axis1 runs along its axis3",
        ),
        (
            Operator {
                axis3: Some([0.0, 1.0, 0.0]),
                ..AT_REST
            },
            "whose axis2 (or Y, where it states none) lies in the plane of its first and third axes",
        ),
        (
            Operator {
                scale: Some(-1.0),
                ..AT_REST
            },
            "whose scale is not a positive number",
        ),
        (
            Operator {
                scale: Some(0.0),
                ..AT_REST
            },
            "whose scale is not a positive number",
        ),
    ] {
        for complex in [false, true] {
            refused(
                &placed_by(&text, op, complex, Placing::Relationship),
                &format!("#9050: a transformation operator {why}"),
            );
        }
    }
    let unknown = placed_by(&text, AT_REST, true, Placing::Relationship).replacen(
        "REPRESENTATION_ITEM(''))",
        "REPRESENTATION_ITEM('')STRETCHED_SOMEHOW())",
        1,
    );
    refused(
        &unknown,
        "#9050: a transformation operator with a STRETCHED_SOMEHOW part",
    );

    // The parent's representation in metres, the child's in millimetres.
    let (child, parent, _) = usage_parts(&text);
    let apart = placed_by(&text, AT_REST, false, Placing::Relationship);
    let (context, context_line) = line_with(&apart, "GLOBAL_UNIT_ASSIGNED_CONTEXT((");
    let metre_context = context_line.replacen(context, "#9080", 1).replacen(
        "GLOBAL_UNIT_ASSIGNED_CONTEXT((",
        "GLOBAL_UNIT_ASSIGNED_CONTEXT((#9081,",
        1,
    );
    let (_, holder) = line_with(&apart, &format!("{parent}=SHAPE_REPRESENTATION("));
    let moved = holder.replacen(&format!("),{context});"), "),#9080);", 1);
    assert_ne!(moved, holder);
    let apart = with_entities(
        &apart.replacen(holder, &moved, 1),
        &format!("{metre_context}\n#9081=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT($,.METRE.));\n"),
    );
    let why = format!(
        "#9050: a transformation operator between {child}, in 1 mm per unit, \
         and {parent}, in 1000 mm per unit"
    );
    refused(&apart, &why);
}

/// `text` with the ratios of every direction times `factor`.
fn directions_times(text: &str, factor: f64) -> String {
    text.lines()
        .map(|line| {
            let Some((head, rest)) = line.split_once("=DIRECTION('',(") else {
                return line.to_owned();
            };
            let (ratios, tail) = rest.split_once(')').unwrap();
            let ratios: Vec<String> = ratios
                .split(',')
                .map(|r| real(r.parse::<f64>().unwrap() * factor))
                .collect();
            format!("{head}=DIRECTION('',({}){tail}", ratios.join(","))
        })
        .collect::<Vec<_>>()
        .join("\n")
}

/// A direction is its ratios, whatever their length: every direction of
/// the file, the operator's axes among them, stated `1E300` times longer,
/// where their squares overflow, or `1E-310` times, where they are
/// subnormal, reads to the same bits as the file as written. Each ratio
/// is a whole number along one axis, so its product is a power of ten
/// times it and the scaled direction is exactly the one stated.
#[test]
fn directions_of_any_length_read_as_their_ratios() {
    let quarter_turn = Operator {
        axis1: Some([0.0, 4.0, 0.0]),
        axis2: Some([-2.0, 0.0, 0.0]),
        axis3: Some([0.0, 0.0, 3.0]),
        origin: [5.0, 0.0, 0.0],
        ..AT_REST
    };
    let text = placed_by(
        &placed_cube(false),
        quarter_turn,
        false,
        Placing::Relationship,
    );
    let (written, _) = occurrence(&text);
    let written = written.unwrap();
    assert!(near(
        written.0.apply(Point::new(10.0, 0.0, 0.0)),
        Point::new(5.0, 10.0, 0.0)
    ));
    for factor in [1e200, 1e300, 1e-170, 1e-310] {
        let scaled = directions_times(&text, factor);
        assert_ne!(scaled, text);
        let (found, warnings) = occurrence(&scaled);
        let found = found.unwrap_or_else(|| panic!("{factor}: {warnings:?}"));
        assert_eq!(found.0, written.0, "{factor}");
        assert_eq!(found.1.to_bits(), written.1.to_bits(), "{factor}");
        assert_eq!(found.2, written.2, "{factor}");
    }
}
