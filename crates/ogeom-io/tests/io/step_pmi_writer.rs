//! Semantic PMI written as AP214 E3 and AP242 E1 state it, from
//! hand-written text: what one schema has no valid form of is written in
//! the other, or refused naming the rule before anything is written, and
//! the reader leaves the same annotation out with a warning, so a document
//! read is one that writes.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use crate::step_pmi_reader::{AP214, AP242, DATUMS, SQUARES, T, face, rewritten, step, warned};
use ogeom_doc::{DatumReference, DatumTargetKind, Dimension, GeometricTolerance, MeasureKind};
use ogeom_io::StepImport;
use std::collections::BTreeMap;

/// The schemas a file is written in, by name.
const AUTOMOTIVE_DESIGN: &str = "AUTOMOTIVE_DESIGN";
const AP242_MIM: &str = "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF";

/// A written file's instances by number, each one's text after the `=`.
fn entities(text: &str) -> BTreeMap<u64, String> {
    text.lines()
        .filter_map(|line| {
            let (id, rest) = line.strip_prefix('#')?.split_once('=')?;
            Some((id.parse().ok()?, rest.trim_end_matches(';').to_owned()))
        })
        .collect()
}

/// The instances of `keyword` written simple, with their arguments.
fn all(e: &BTreeMap<u64, String>, keyword: &str) -> Vec<(u64, Vec<String>)> {
    let open = format!("{keyword}(");
    e.iter()
        .filter_map(|(&id, text)| {
            let inner = text.strip_prefix(&open)?.strip_suffix(')')?;
            Some((id, arguments(inner)))
        })
        .collect()
}

/// The top-level arguments of an argument list's inside.
fn arguments(inner: &str) -> Vec<String> {
    let mut out = vec![String::new()];
    let (mut depth, mut quoted) = (0_i32, false);
    for c in inner.chars() {
        match c {
            '\'' => quoted = !quoted,
            '(' if !quoted => depth += 1,
            ')' if !quoted => depth -= 1,
            ',' if !quoted && depth == 0 => {
                out.push(String::new());
                continue;
            }
            _ => {}
        }
        out.last_mut().unwrap().push(c);
    }
    out
}

/// The instance an argument `#n` names.
fn reference(arg: &str) -> u64 {
    arg.trim().trim_start_matches('#').parse().unwrap()
}

/// Every instance `text` names.
fn references(text: &str) -> Vec<u64> {
    text.split('#')
        .skip(1)
        .filter_map(|s| {
            let digits: String = s.chars().take_while(char::is_ascii_digit).collect();
            digits.parse().ok()
        })
        .collect()
}

/// Whether instance `to` is reached from `from` through the instances it
/// names: what a representation's items reach.
fn reaches(e: &BTreeMap<u64, String>, from: u64, to: u64) -> bool {
    let mut seen = std::collections::BTreeSet::new();
    let mut stack = vec![from];
    while let Some(id) = stack.pop() {
        if id == to {
            return true;
        }
        if seen.insert(id) {
            stack.extend(references(&e[&id]));
        }
    }
    false
}

/// The written header's schema line of `text`.
fn schema_line(text: &str) -> &str {
    text.lines()
        .find(|l| l.starts_with("FILE_SCHEMA"))
        .unwrap()
        .trim_end_matches(';')
}

/// The name of the schema `text` is written in.
fn schema(text: &str) -> &str {
    let line = schema_line(text);
    let name = line.split_once("(('").unwrap().1;
    name.split(' ').next().unwrap()
}

/// Why `import`'s document does not write.
fn refusal(import: &StepImport) -> String {
    match ogeom_io::write_step(&import.document, T) {
        Ok(text) => panic!("written:\n{text}"),
        Err(e) => e.to_string(),
    }
}

/// `text` with its instances renumbered by a permutation `seed` picks and
/// listed in an order it picks: the same exchange, read in another order.
fn shuffled(text: &str, seed: u64) -> String {
    let (head, rest) = text.split_once("DATA;\n").unwrap();
    let (data, tail) = rest.split_once("ENDSEC;\nEND-ISO").unwrap();
    let mut lines: Vec<&str> = data.lines().filter(|l| !l.trim().is_empty()).collect();
    let ids: Vec<u64> = lines
        .iter()
        .map(|l| l[1..].split_once('=').unwrap().0.parse().unwrap())
        .collect();
    let mut state = seed.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
    let mut next = move |bound: usize| {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        usize::try_from((state >> 33) % bound as u64).unwrap()
    };
    let mut targets = ids.clone();
    for i in (1..targets.len()).rev() {
        targets.swap(i, next(i + 1));
    }
    for i in (1..lines.len()).rev() {
        lines.swap(i, next(i + 1));
    }
    let map: BTreeMap<u64, u64> = ids.into_iter().zip(targets).collect();
    let renumber = |line: &str| {
        let mut out = String::new();
        let mut chars = line.chars().peekable();
        while let Some(c) = chars.next() {
            out.push(c);
            if c == '#' {
                let mut digits = String::new();
                while let Some(d) = chars.peek().filter(|d| d.is_ascii_digit()) {
                    digits.push(*d);
                    chars.next();
                }
                let id: u64 = digits.parse().unwrap();
                out.push_str(&map[&id].to_string());
            }
        }
        out
    };
    let lines: Vec<String> = lines.into_iter().map(renumber).collect();
    format!("{head}DATA;\n{}\nENDSEC;\nEND-ISO{tail}", lines.join("\n"))
}

/// The exchange `text` as written and in five other orders and numberings.
fn orders(text: &str) -> Vec<String> {
    std::iter::once(text.to_owned())
        .chain((1..=5).map(|seed| shuffled(text, seed)))
        .collect()
}

/// The written file's datum references checked against AP242's rules on
/// their shapes: a compartment or an element is an aspect of its datum's
/// product (`GENERAL_DATUM_REFERENCE.wr5`, a common datum's first member's
/// by `wr6`), an element of its compartment's
/// (`DATUM_REFERENCE_ELEMENT.wr3`), and no two datum systems hold equal
/// constituents (`unique_datum_system`).
fn datum_references_hold(text: &str) {
    let e = entities(text);
    let shape_of = |id: u64| -> String {
        let body = &e[&id];
        let keyword = body.split('(').next().unwrap();
        all(&e, keyword)
            .into_iter()
            .find(|(i, _)| *i == id)
            .map(|(_, args)| args[2].clone())
            .unwrap_or_else(|| panic!("#{id} is no simple aspect: {body}"))
    };
    let elements = all(&e, "DATUM_REFERENCE_ELEMENT");
    for (id, args) in &elements {
        assert_eq!(args[2], shape_of(reference(&args[4])), "#{id}\n{text}");
    }
    let mut systems: Vec<String> = Vec::new();
    for (id, args) in all(&e, "DATUM_REFERENCE_COMPARTMENT") {
        let base = &args[4];
        let first = match base.strip_prefix("COMMON_DATUM_LIST((") {
            Some(list) => {
                let members: Vec<u64> = references(list);
                for &m in &members {
                    let element = &elements.iter().find(|(i, _)| *i == m).unwrap().1;
                    assert_eq!(element[2], args[2], "#{m} in #{id}\n{text}");
                }
                let element = &elements.iter().find(|(i, _)| *i == members[0]).unwrap().1;
                reference(&element[4])
            }
            None => reference(base),
        };
        assert_eq!(args[2], shape_of(first), "#{id}\n{text}");
    }
    for (id, args) in all(&e, "DATUM_SYSTEM") {
        let constituents: Vec<String> = references(&args[4])
            .into_iter()
            .map(|c| {
                let mut body = e[&c].clone();
                for r in references(&e[&c]) {
                    body = body.replace(&format!("#{r}"), &e[&r]);
                }
                body
            })
            .collect();
        let key = constituents.join(";");
        assert!(
            !systems.contains(&key),
            "#{id} repeats a datum system\n{text}"
        );
        systems.push(key);
    }
}

/// The left square's flatness, cylindricity, roundness and straightness,
/// each written with a reference to datum `B`: no form tolerance takes a
/// datum, in either schema (`<KIND>_TOLERANCE.wr1`). The reader leaves
/// each out naming the rule, a document holding one is refused so before
/// anything is written, and the same tolerance without its datum writes.
#[test]
fn a_form_tolerance_with_a_datum_is_refused_by_name() {
    for kind in ["CYLINDRICITY", "FLATNESS", "ROUNDNESS", "STRAIGHTNESS"] {
        let mut parts = [
            format!("{kind}_TOLERANCE()"),
            "GEOMETRIC_TOLERANCE('form','',#130,#131)".to_owned(),
            "GEOMETRIC_TOLERANCE_WITH_DATUM_REFERENCE((#133))".to_owned(),
        ];
        parts.sort();
        let pmi = format!(
            "{DATUMS}#130=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.05),#3);
#131=SHAPE_ASPECT('','',#13,.T.);
#132=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#131,#15,#70);
#133=DATUM_REFERENCE(1,#112);
#134=({});
",
            parts.concat()
        );
        let rule = format!(
            "{kind}_TOLERANCE 'form' references datums, which {kind}_TOLERANCE.wr1 forbids a \
             form tolerance"
        );
        for schema in [AP214, AP242] {
            let mut import = ogeom_io::read_step(&step(schema, &pmi), T).unwrap();
            assert!(import.document.pmi().tolerances.is_empty(), "{kind}");
            let want = format!("#134: geometric tolerance 'form' is left out: {rule}");
            assert!(
                warned(&import, &want),
                "{want}\n{:?}",
                import.report.warnings
            );

            let left = face(&import, 70);
            let mut tolerance = GeometricTolerance {
                kind: kind.to_lowercase(),
                name: "form".to_owned(),
                magnitude: 0.05,
                datums: vec![DatumReference {
                    label: "B".to_owned(),
                    modifiers: Vec::new(),
                }],
                items: vec![left],
                ..GeometricTolerance::default()
            };
            import.document.pmi_mut().tolerances.push(tolerance.clone());
            assert!(
                refusal(&import).contains(&rule),
                "{kind}: {}",
                refusal(&import)
            );

            tolerance.datums.clear();
            import.document.pmi_mut().tolerances = vec![tolerance];
            let (_, again) = rewritten(&import);
            assert_eq!(again.document.pmi().tolerances.len(), 1, "{kind}");
        }
    }
}

/// A flatness of negative magnitude, and a perpendicularity without the
/// datum its kind requires: neither schema states either
/// (`GEOMETRIC_TOLERANCE.wr1`, the datum system's `SET [1:?]`), and the
/// writer refuses them. The reader leaves each out naming it, so the file
/// reads as a document that writes.
#[test]
fn a_tolerance_the_writer_refuses_is_left_out_on_reading() {
    for (tolerance, why) in [
        (
            "#134=FLATNESS_TOLERANCE('t','',#133,#131);",
            "FLATNESS_TOLERANCE needs a nonnegative magnitude and its required datums",
        ),
        (
            "#134=PERPENDICULARITY_TOLERANCE('t','',#130,#131,());",
            "PERPENDICULARITY_TOLERANCE needs a nonnegative magnitude and its required datums",
        ),
    ] {
        let pmi = format!(
            "#130=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.05),#3);
#131=SHAPE_ASPECT('','',#13,.T.);
#132=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#131,#15,#70);
#133=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(-0.05),#3);
{tolerance}
"
        );
        let import = ogeom_io::read_step(&step(AP214, &pmi), T).unwrap();
        assert!(import.document.pmi().tolerances.is_empty(), "{why}");
        let want = format!("#134: geometric tolerance 't' is left out: {why}");
        assert!(
            warned(&import, &want),
            "{want}\n{:?}",
            import.report.warnings
        );
        rewritten(&import);
    }
}

/// Four datums, `A` and `C` on the left square and `B` and `D` on the
/// right.
const FOUR_DATUMS: &str = "#120=DATUM_FEATURE('','',#13,.T.);
#121=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#120,#15,#70);
#122=DATUM('','',#13,.F.,'C');
#123=SHAPE_ASPECT_RELATIONSHIP('','',#120,#122);
#124=DATUM_FEATURE('','',#13,.T.);
#125=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#124,#15,#71);
#126=DATUM('','',#13,.F.,'D');
#127=SHAPE_ASPECT_RELATIONSHIP('','',#124,#126);
";

/// Tolerances of the left square referencing their first `n` of the
/// datums `A`, `B`, `C`, `D`. AP214 bounds the references each kind takes
/// (`wr1`: concentricity one, angularity and parallelism fewer than three,
/// the runouts and coaxiality at most two, the others at most three) and
/// asks a line profile for an affected plane the document holds no form
/// of (`LINE_PROFILE_TOLERANCE.wr2`); AP242 does neither. Within AP214's
/// bounds the file is AP214, beyond them AP242, the references read back
/// in their order either way.
#[test]
fn a_tolerance_beyond_ap214_s_references_is_written_in_ap242() {
    let datums = ["#102", "#112", "#122", "#126"];
    let cases = [
        ("concentricity", 1, false),
        ("concentricity", 2, true),
        ("angularity", 2, false),
        ("angularity", 3, true),
        ("parallelism", 2, false),
        ("parallelism", 3, true),
        ("circular_runout", 2, false),
        ("circular_runout", 3, true),
        ("coaxiality", 2, false),
        ("coaxiality", 3, true),
        ("total_runout", 2, false),
        ("total_runout", 3, true),
        ("perpendicularity", 3, false),
        ("perpendicularity", 4, true),
        ("symmetry", 3, false),
        ("symmetry", 4, true),
        ("position", 3, false),
        ("position", 4, true),
        ("surface_profile", 3, false),
        ("surface_profile", 4, true),
        ("surface_profile", 0, false),
        ("line_profile", 0, true),
        ("line_profile", 1, true),
    ];
    for (kind, n, ap242) in cases {
        let keyword = format!("{}_TOLERANCE", kind.to_uppercase());
        let mut lines = String::new();
        let mut refs = Vec::new();
        for (at, datum) in datums.iter().take(n).enumerate() {
            let id = 140 + at;
            lines.push_str(&format!("#{id}=DATUM_REFERENCE({},{datum});\n", at + 1));
            refs.push(format!("#{id}"));
        }
        let refs = refs.join(",");
        let tolerance = if n == 0 {
            format!("{keyword}('t','',#130,#131)")
        } else if matches!(kind, "position" | "surface_profile" | "line_profile") {
            format!(
                "(GEOMETRIC_TOLERANCE('t','',#130,#131)GEOMETRIC_TOLERANCE_WITH_DATUM_REFERENCE(({refs})){keyword}())"
            )
        } else {
            format!("{keyword}('t','',#130,#131,({refs}))")
        };
        let pmi = format!(
            "{DATUMS}{FOUR_DATUMS}#130=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.05),#3);
#131=SHAPE_ASPECT('','',#13,.T.);
#132=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#131,#15,#70);
{lines}#139={tolerance};
"
        );
        let import = ogeom_io::read_step(&step(AP214, &pmi), T).unwrap();
        let labels = |import: &StepImport| -> Vec<String> {
            let tolerances = &import.document.pmi().tolerances;
            assert_eq!(
                tolerances.len(),
                1,
                "{kind} {n}: {:?}",
                import.report.warnings
            );
            tolerances[0]
                .datums
                .iter()
                .map(|d| d.label.clone())
                .collect()
        };
        let want: Vec<String> = ["A", "B", "C", "D"][..n]
            .iter()
            .map(ToString::to_string)
            .collect();
        assert_eq!(labels(&import), want, "{kind} {n}");
        let (text, again) = rewritten(&import);
        let header = if ap242 { AP242_MIM } else { AUTOMOTIVE_DESIGN };
        assert_eq!(schema(&text), header, "{kind} {n}");
        assert_eq!(labels(&again), want, "{kind} {n}");
    }
}

/// A 10 long size of the left square, plus `upper` and minus `lower`.
fn sized(values: &str, bounds: Option<(&str, &str)>) -> String {
    let mut items = Vec::new();
    let mut text = String::from(
        "#160=SHAPE_ASPECT('','',#13,.T.);
#161=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#160,#15,#70);
#162=DIMENSIONAL_SIZE(#160,'length');
",
    );
    for (at, value) in values.split(',').enumerate() {
        let id = 170 + at;
        text.push_str(&format!(
            "#{id}=(LENGTH_MEASURE_WITH_UNIT()MEASURE_REPRESENTATION_ITEM()MEASURE_WITH_UNIT(LENGTH_MEASURE({value}),#3)REPRESENTATION_ITEM('nominal value'));\n"
        ));
        items.push(format!("#{id}"));
    }
    text.push_str(&format!(
        "#164=SHAPE_DIMENSION_REPRESENTATION('',({}),#7);
#165=DIMENSIONAL_CHARACTERISTIC_REPRESENTATION(#162,#164);
",
        items.join(",")
    ));
    if let Some((lower, upper)) = bounds {
        text.push_str(&format!(
            "#166=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE({lower}),#3);
#167=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE({upper}),#3);
#168=TOLERANCE_VALUE(#166,#167);
#169=PLUS_MINUS_TOLERANCE(#168,#162);
"
        ));
    }
    text
}

/// A size whose plus-minus tolerance's upper bound is below its lower, or
/// equal to it: `TOLERANCE_VALUE.wr1` asks the upper above the lower in
/// both schemas. The reader leaves the dimension out naming the rule, as
/// it leaves out one whose tolerance does not read; a document holding
/// one is refused so; bounds the right way round write and read back.
#[test]
fn a_tolerance_value_whose_upper_bound_is_not_above_its_lower_is_refused() {
    for schema in [AP214, AP242] {
        for (lower, upper) in [("0.1", "-0.1"), ("0.", "0.")] {
            let text = step(schema, &sized("10.", Some((lower, upper))));
            let import = ogeom_io::read_step(&text, T).unwrap();
            assert!(import.document.pmi().dimensions.is_empty());
            let (low, high): (f64, f64) = (lower.parse().unwrap(), upper.parse().unwrap());
            let want = format!(
                "#165: a dimension is left out: the TOLERANCE_VALUE of dimension 'length' has \
                 the upper bound {high}, not above its lower bound {low}, which \
                 TOLERANCE_VALUE.wr1 forbids"
            );
            assert!(
                warned(&import, &want),
                "{want}\n{:?}",
                import.report.warnings
            );
        }

        let text = step(schema, &sized("10.", Some(("-0.1", "0.1"))));
        let mut import = ogeom_io::read_step(&text, T).unwrap();
        let (_, again) = rewritten(&import);
        let read = &again.document.pmi().dimensions;
        assert_eq!((read[0].minus, read[0].plus), (Some(-0.1), Some(0.1)));

        // Plus alone, below the zero a missing minus stands for.
        import.document.pmi_mut().dimensions[0].plus = Some(-0.1);
        import.document.pmi_mut().dimensions[0].minus = None;
        let why = refusal(&import);
        assert!(
            why.contains(
                "the TOLERANCE_VALUE of dimension 'length' has the upper bound -0.1, not above \
                 its lower bound 0, which TOLERANCE_VALUE.wr1 forbids"
            ),
            "{why}"
        );
    }
}

/// Sizes of the left square stating a zero, a negative or four values:
/// AP214's `SHAPE_DIMENSION_REPRESENTATION` holds at most three (`wr2`),
/// each real one positive (`wr3`), AP242's any number of any sign. Each
/// is written in AP242 and reads back with its values; one positive value
/// stays AP214.
#[test]
fn a_dimension_beyond_ap214_s_values_is_written_in_ap242() {
    for (values, ap242) in [
        ("10.", false),
        ("1.,2.,3.", false),
        ("0.", true),
        ("-5.", true),
        ("1.,2.,3.,4.", true),
    ] {
        let import = ogeom_io::read_step(&step(AP214, &sized(values, None)), T).unwrap();
        let want: Vec<f64> = values.split(',').map(|v| v.parse().unwrap()).collect();
        assert_eq!(import.document.pmi().dimensions[0].values, want, "{values}");
        let (text, again) = rewritten(&import);
        let header = if ap242 { AP242_MIM } else { AUTOMOTIVE_DESIGN };
        assert_eq!(schema(&text), header, "{values}");
        assert_eq!(again.document.pmi().dimensions[0].values, want, "{values}");
    }

    // A count is no real, so AP214 states a zero count.
    let mut import = ogeom_io::read_step(&step(AP214, &sized("10.", None)), T).unwrap();
    let count = Dimension {
        kind: MeasureKind::Count,
        values: vec![0.0],
        ..import.document.pmi().dimensions[0].clone()
    };
    import.document.pmi_mut().dimensions[0] = count;
    let (text, _) = rewritten(&import);
    assert_eq!(schema(&text), AUTOMOTIVE_DESIGN);
}

/// Two parts side by side, each a product of its own: the left square
/// `#70` in `#15` of product definition shape `#13`, as in [`SQUARES`],
/// and the right square `#271` in `#215` of `#213`.
fn two_parts(schema: &str, pmi: &str) -> String {
    let left = SQUARES.replace("#18=OPEN_SHELL('',(#70,#71));", "#18=OPEN_SHELL('',(#70));");
    let left = left
        .lines()
        .filter(|l| !l.starts_with("#71=") && !l.starts_with("#68=") && !l.starts_with("#66="))
        .collect::<Vec<_>>()
        .join("\n");
    let right = "#210=PRODUCT('right','right','',(#8));
#211=PRODUCT_DEFINITION_FORMATION('','',#210);
#212=PRODUCT_DEFINITION('','',#211,#9);
#213=PRODUCT_DEFINITION_SHAPE('','',#212);
#214=SHAPE_DEFINITION_REPRESENTATION(#213,#215);
#215=MANIFOLD_SURFACE_SHAPE_REPRESENTATION('right',(#216,#217),#7);
#216=AXIS2_PLACEMENT_3D('',#220,#27,#28);
#217=SHELL_BASED_SURFACE_MODEL('',(#218));
#218=OPEN_SHELL('',(#271));
#220=CARTESIAN_POINT('',(0.,0.,0.));
#221=CARTESIAN_POINT('',(10.,0.,0.));
#222=CARTESIAN_POINT('',(20.,0.,0.));
#223=CARTESIAN_POINT('',(20.,10.,0.));
#224=CARTESIAN_POINT('',(10.,10.,0.));
#232=VERTEX_POINT('',#221);
#233=VERTEX_POINT('',#222);
#234=VERTEX_POINT('',#223);
#235=VERTEX_POINT('',#224);
#243=LINE('',#221,#38);
#244=LINE('',#222,#39);
#245=LINE('',#223,#40);
#246=LINE('',#224,#41);
#251=EDGE_CURVE('',#232,#233,#243,.T.);
#252=EDGE_CURVE('',#233,#234,#244,.T.);
#253=EDGE_CURVE('',#234,#235,#245,.T.);
#254=EDGE_CURVE('',#235,#232,#246,.T.);
#261=ORIENTED_EDGE('',*,*,#251,.T.);
#262=ORIENTED_EDGE('',*,*,#252,.T.);
#263=ORIENTED_EDGE('',*,*,#253,.T.);
#264=ORIENTED_EDGE('',*,*,#254,.T.);
#266=EDGE_LOOP('',(#261,#262,#263,#264));
#268=FACE_OUTER_BOUND('',#266,.T.);
#269=PLANE('',#216);
#271=ADVANCED_FACE('',(#268),#269,.T.);
";
    // The left part replaces the squares the header of [`step`] carries.
    step(schema, "").replace(SQUARES, &format!("{left}\n{right}{pmi}"))
}

/// Datum `A` on the left part, `B` on the right.
const DATUM_PER_PART: &str = "#100=DATUM_FEATURE('','',#13,.T.);
#101=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#100,#15,#70);
#102=DATUM('','',#13,.F.,'A');
#103=SHAPE_ASPECT_RELATIONSHIP('','',#100,#102);
#110=DATUM_FEATURE('','',#213,.T.);
#111=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#110,#215,#271);
#112=DATUM('','',#213,.F.,'B');
#113=SHAPE_ASPECT_RELATIONSHIP('','',#110,#112);
";

/// A tolerance on both parts' squares referencing datum `B` of the right
/// part, in AP242's datum system. Each usage identifying a face names the
/// representation whose items reach it
/// (`ITEM_IDENTIFIED_REPRESENTATION_USAGE.wr1`), the right square's that
/// of the right part, and the datum's compartment is an aspect of the
/// datum's product (`GENERAL_DATUM_REFERENCE.wr5`), not the tolerance's.
#[test]
fn pmi_across_two_parts_names_each_part_s_own_shape() {
    let pmi = format!(
        "{DATUM_PER_PART}#130=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.1),#3);
#131=SHAPE_ASPECT('','',#13,.T.);
#132=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#131,#15,#70);
#133=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#131,#215,#271);
#134=DATUM_REFERENCE_COMPARTMENT('','',#213,.F.,#112,$);
#135=DATUM_SYSTEM('','',#13,.F.,(#134));
#136=(GEOMETRIC_TOLERANCE('perpendicular','',#130,#131)GEOMETRIC_TOLERANCE_WITH_DATUM_REFERENCE((#135))PERPENDICULARITY_TOLERANCE());
"
    );
    let import = ogeom_io::read_step(&two_parts(AP242, &pmi), T).unwrap();
    assert_eq!(import.document.products().count(), 2);
    let tolerances = &import.document.pmi().tolerances;
    assert_eq!(tolerances.len(), 1, "{:?}", import.report.warnings);
    assert_eq!(tolerances[0].items.len(), 2);
    let (text, again) = rewritten(&import);
    assert_eq!(again.document.pmi().tolerances.len(), 1);
    let e = entities(&text);
    let usages = all(&e, "GEOMETRIC_ITEM_SPECIFIC_USAGE");
    assert_eq!(usages.len(), 4, "{text}");
    let mut representations = std::collections::BTreeSet::new();
    for (id, args) in &usages {
        let (rep, item) = (reference(&args[3]), reference(&args[4]));
        assert!(
            reaches(&e, rep, item),
            "#{id}: #{item} is not in #{rep}\n{text}"
        );
        representations.insert(rep);
    }
    assert_eq!(representations.len(), 2, "{text}");
    let compartments = all(&e, "DATUM_REFERENCE_COMPARTMENT");
    assert_eq!(compartments.len(), 1, "{text}");
    let (_, args) = &compartments[0];
    let datum = &all(&e, "DATUM")
        .into_iter()
        .find(|(id, _)| *id == reference(&args[4]))
        .unwrap()
        .1;
    assert_eq!(datum[4], "'B'");
    assert_eq!(args[2], datum[2], "{text}");
}

/// A part holding a box and, clear of it, a lone square sheet: the box's
/// faces are items of the B-rep representation and the sheet's of the
/// surface one, which the B-rep's relationship to it does not make the
/// B-rep's. A flatness on the sheet and a datum on a box face are each
/// identified through the representation holding their face
/// (`ITEM_IDENTIFIED_REPRESENTATION_USAGE.wr1`).
#[test]
fn a_sheet_beside_a_solid_is_identified_through_its_own_representation() {
    use ogeom_math::{Frame, Point, Vector};
    let mut model = ogeom_topo::Model::new();
    let solid = ogeom_algo::make_box(&mut model, Frame::WORLD, (10.0, 10.0, 10.0), T)
        .unwrap()
        .shape;
    let segment = ogeom_algo::make_polygon(
        &mut model,
        &[Point::new(30.0, 0.0, 0.0), Point::new(40.0, 0.0, 0.0)],
        false,
        T,
    )
    .unwrap()
    .shape;
    let edge = ogeom_topo::explore_unique(&model, &segment, ogeom_topo::ShapeType::Edge)
        .unwrap()
        .remove(0);
    let sheet = ogeom_algo::make_prism(&mut model, &edge, Vector::new(0.0, 0.0, 10.0), T)
        .unwrap()
        .shape;
    let boxed = ogeom_topo::explore_unique(&model, &solid, ogeom_topo::ShapeType::Face)
        .unwrap()
        .remove(0);
    let both = ogeom_algo::make_compound(&mut model, &[solid, sheet.clone()])
        .unwrap()
        .shape;
    let mut document = ogeom_doc::Document::over(model);
    document.add_part("part", both);
    let pmi = document.pmi_mut();
    pmi.datums.push(ogeom_doc::Datum {
        label: "A".to_owned(),
        items: vec![boxed.node()],
    });
    pmi.tolerances.push(GeometricTolerance {
        kind: "flatness".to_owned(),
        name: "flat".to_owned(),
        magnitude: 0.1,
        items: vec![sheet.node()],
        ..GeometricTolerance::default()
    });
    let text = ogeom_io::write_step(&document, T).unwrap();
    let e = entities(&text);
    let usages = all(&e, "GEOMETRIC_ITEM_SPECIFIC_USAGE");
    assert_eq!(usages.len(), 2, "{text}");
    let kinds: std::collections::BTreeSet<&str> = usages
        .iter()
        .map(|(id, args)| {
            let (rep, item) = (reference(&args[3]), reference(&args[4]));
            assert!(
                reaches(&e, rep, item),
                "#{id}: #{item} is not in #{rep}\n{text}"
            );
            e[&rep].split('(').next().unwrap()
        })
        .collect();
    assert_eq!(
        kinds,
        [
            "ADVANCED_BREP_SHAPE_REPRESENTATION",
            "MANIFOLD_SURFACE_SHAPE_REPRESENTATION"
        ]
        .into()
    );
    let again = ogeom_io::read_step(&text, T).unwrap();
    assert_eq!(again.document.pmi().tolerances[0].items.len(), 1);
    assert_eq!(again.document.pmi().datums[0].items.len(), 1);
}

/// A location from the left part's square to the right part's. AP214
/// states it; AP242 relates the ends of one product only
/// (`DIMENSIONAL_LOCATION.wr2`), between products naming the assembly path
/// to each, which the document does not hold. Read from AP242 it is left
/// out naming the rule, and a document holding it written in AP242 is
/// refused so.
#[test]
fn a_location_between_two_parts_is_refused_in_ap242() {
    let pmi = "#160=SHAPE_ASPECT('','',#13,.T.);
#161=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#160,#15,#70);
#162=SHAPE_ASPECT('','',#213,.T.);
#163=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#162,#215,#271);
#164=DIMENSIONAL_LOCATION('distance','',#160,#162);
#165=(LENGTH_MEASURE_WITH_UNIT()MEASURE_REPRESENTATION_ITEM()MEASURE_WITH_UNIT(LENGTH_MEASURE(10.),#3)REPRESENTATION_ITEM('nominal value'));
#166=SHAPE_DIMENSION_REPRESENTATION('',(#165),#7);
#167=DIMENSIONAL_CHARACTERISTIC_REPRESENTATION(#164,#166);
";
    let mut import = ogeom_io::read_step(&two_parts(AP214, pmi), T).unwrap();
    assert_eq!(import.document.pmi().dimensions.len(), 1);
    let (text, again) = rewritten(&import);
    assert_eq!(schema(&text), AUTOMOTIVE_DESIGN);
    assert_eq!(again.document.pmi().dimensions.len(), 1);

    import.document.set_step_schema(Some(
        "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF".to_owned(),
    ));
    let why = refusal(&import);
    assert!(
        why.contains(
            "DIMENSIONAL_LOCATION 'distance' runs between features of two products, which \
             DIMENSIONAL_LOCATION.wr2 forbids in AP242, the schema written because the \
             document was read in AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF"
        ),
        "{why}"
    );
    // Content AP214 cannot state makes the file AP242 too, and is named.
    import.document.set_step_schema(None);
    let left = face(&import, 70);
    import
        .document
        .pmi_mut()
        .tolerances
        .push(GeometricTolerance {
            kind: "line_profile".to_owned(),
            name: "profile".to_owned(),
            magnitude: 0.1,
            items: vec![left],
            ..GeometricTolerance::default()
        });
    let why = refusal(&import);
    assert!(
        why.contains(
            "forbids in AP242, the schema written because the tolerance 'profile' is one \
             AP214 cannot state"
        ),
        "{why}"
    );

    let import = ogeom_io::read_step(&two_parts(AP242, pmi), T).unwrap();
    assert!(import.document.pmi().dimensions.is_empty());
    let want = "#167: a dimension is left out: its ends are aspects of two products, #13 and \
                #213, which DIMENSIONAL_LOCATION.wr2 forbids in AP242";
    assert!(
        warned(&import, want),
        "{want}\n{:?}",
        import.report.warnings
    );
}

/// A common datum `A-B` joining the left part's datum and the right
/// part's: a common datum's elements are aspects of their compartment's
/// product (`DATUM_REFERENCE_ELEMENT.wr3`) and each of its datum's
/// (`GENERAL_DATUM_REFERENCE.wr5`), so it joins datums of one product. The
/// reader leaves the tolerance out naming the rules, and a document
/// holding it is refused so.
#[test]
fn a_common_datum_across_two_parts_is_refused_by_name() {
    let pmi = format!(
        "{DATUM_PER_PART}#150=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.1),#3);
#151=SHAPE_ASPECT('','',#13,.T.);
#152=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#151,#15,#70);
#153=DATUM_REFERENCE_ELEMENT('','',#13,.F.,#102,$);
#154=DATUM_REFERENCE_ELEMENT('','',#13,.F.,#112,$);
#155=DATUM_REFERENCE_COMPARTMENT('','',#13,.F.,COMMON_DATUM_LIST((#153,#154)),$);
#156=DATUM_SYSTEM('','',#13,.F.,(#155));
#157=(GEOMETRIC_TOLERANCE('parallel','',#150,#151)GEOMETRIC_TOLERANCE_WITH_DATUM_REFERENCE((#156))PARALLELISM_TOLERANCE());
"
    );
    let mut import = ogeom_io::read_step(&two_parts(AP242, &pmi), T).unwrap();
    assert!(import.document.pmi().tolerances.is_empty());
    let want = "#157: geometric tolerance 'parallel' is left out: its common datum joins #102 \
                and #112, datums of two products, which DATUM_REFERENCE_ELEMENT.wr3 and \
                GENERAL_DATUM_REFERENCE.wr5 forbid";
    assert!(
        warned(&import, want),
        "{want}\n{:?}",
        import.report.warnings
    );

    let left = face(&import, 70);
    import
        .document
        .pmi_mut()
        .tolerances
        .push(GeometricTolerance {
            kind: "parallelism".to_owned(),
            name: "parallel".to_owned(),
            magnitude: 0.1,
            datums: vec![DatumReference {
                label: "A-B".to_owned(),
                modifiers: Vec::new(),
            }],
            datum_system: true,
            items: vec![left],
            ..GeometricTolerance::default()
        });
    let why = refusal(&import);
    assert!(
        why.contains(
            "the common datum `A-B` joins datums of two products, which \
             DATUM_REFERENCE_ELEMENT.wr3 and GENERAL_DATUM_REFERENCE.wr5 forbid"
        ),
        "{why}"
    );
}

/// Datum `A`'s circle target on the right square, `diameter` across.
fn circle_target(diameter: &str) -> String {
    format!(
        "{DATUMS}#140=PLACED_DATUM_TARGET_FEATURE('','circle',#13,.T.,'A1');
#141=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#140,#15,#71);
#142=SHAPE_ASPECT_RELATIONSHIP('','',#140,#102);
#143=PROPERTY_DEFINITION('','',#140);
#144=SHAPE_DEFINITION_REPRESENTATION(#143,#145);
#145=SHAPE_REPRESENTATION_WITH_PARAMETERS('A1',(#146,#147),#7);
#146=AXIS2_PLACEMENT_3D('orientation',#24,#27,#28);
#147=(LENGTH_MEASURE_WITH_UNIT()MEASURE_REPRESENTATION_ITEM()MEASURE_WITH_UNIT(LENGTH_MEASURE({diameter}),#3)REPRESENTATION_ITEM('target diameter'));
"
    )
}

/// A target whose size is negative, zero or not finite is no pad. Neither
/// schema bounds the sizes, so this is the writer's own refusal, by name:
/// the reader leaves such a target out, and a document holding one is
/// refused before anything is written. A positive size writes.
#[test]
fn a_datum_target_whose_size_is_no_positive_length_is_refused() {
    for diameter in ["-2.", "0."] {
        let import = ogeom_io::read_step(&step(AP214, &circle_target(diameter)), T).unwrap();
        assert!(import.document.pmi().targets.is_empty(), "{diameter}");
        let value: f64 = diameter.parse().unwrap();
        let want = format!(
            "#140: a datum target is left out: PLACED_DATUM_TARGET_FEATURE 'A1' has the \
             diameter {value}, where a target's size is a positive length"
        );
        assert!(
            warned(&import, &want),
            "{want}\n{:?}",
            import.report.warnings
        );
    }

    let mut import = ogeom_io::read_step(&step(AP214, &circle_target("2.")), T).unwrap();
    assert_eq!(
        import.document.pmi().targets[0].kind,
        DatumTargetKind::Circle { diameter: 2.0 }
    );
    rewritten(&import);
    for (kind, size) in [
        (DatumTargetKind::Line { length: f64::NAN }, "length NaN"),
        (
            DatumTargetKind::Rectangle {
                length: 1.0,
                width: -1.0,
            },
            "width -1",
        ),
        (
            DatumTargetKind::Circle {
                diameter: f64::INFINITY,
            },
            "diameter inf",
        ),
    ] {
        import.document.pmi_mut().targets[0].kind = kind;
        let why = refusal(&import);
        let want = format!(
            "PLACED_DATUM_TARGET_FEATURE 'A1' has the {size}, where a target's size is a \
             positive length"
        );
        assert!(why.contains(&want), "{why}");
    }
}

/// A target written in AP242 is identified by its number alone, the
/// letter being its datum's, as the CAx-IF recommended practice for PMI
/// states; in AP214 by its letter and number. It reads back as `A1`
/// either way.
#[test]
fn an_ap242_target_is_identified_by_its_number() {
    for (schema, identified) in [(AP242, "'1'"), (AP214, "'A1'")] {
        let import = ogeom_io::read_step(&step(schema, &circle_target("2.")), T).unwrap();
        let (text, again) = rewritten(&import);
        let e = entities(&text);
        let targets = all(&e, "PLACED_DATUM_TARGET_FEATURE");
        assert_eq!(targets.len(), 1, "{text}");
        assert_eq!(targets[0].1[4], identified, "{text}");
        assert_eq!(again.document.pmi().targets[0].identifier(), "A1");
    }
}

/// An AP214 file is written to the third edition: the object identifier
/// its header names is that edition's.
#[test]
fn ap214_is_written_to_the_edition_its_identifier_names() {
    let import = ogeom_io::read_step(&step(AP214, ""), T).unwrap();
    let (text, _) = rewritten(&import);
    assert_eq!(
        schema_line(&text),
        "FILE_SCHEMA(('AUTOMOTIVE_DESIGN { 1 0 10303 214 3 1 1 }'))"
    );
    assert!(text.contains(
        "APPLICATION_PROTOCOL_DEFINITION('international standard','automotive_design',2010,"
    ));
}

/// Datum `A` on the right part's square and datum `C`, of the right part
/// too, marked by a feature that names no face; a parallelism of the right
/// square references the common datum `A-C`. `C` constrains nothing by its
/// faces and goes on the product of `A`, its partner, so the common datum
/// joins datums of one product, whatever order or numbering the file has.
#[test]
fn a_datum_without_faces_goes_on_its_partner_s_product() {
    let pmi = "#110=DATUM_FEATURE('','',#213,.T.);
#111=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#110,#215,#271);
#112=DATUM('','',#213,.F.,'A');
#113=SHAPE_ASPECT_RELATIONSHIP('','',#110,#112);
#120=DATUM_FEATURE('','',#213,.T.);
#122=DATUM('','',#213,.F.,'C');
#123=SHAPE_ASPECT_RELATIONSHIP('','',#120,#122);
#150=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.1),#3);
#151=SHAPE_ASPECT('','',#213,.T.);
#152=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#151,#215,#271);
#153=DATUM_REFERENCE_ELEMENT('','',#213,.F.,#112,$);
#154=DATUM_REFERENCE_ELEMENT('','',#213,.F.,#122,$);
#155=DATUM_REFERENCE_COMPARTMENT('','',#213,.F.,COMMON_DATUM_LIST((#153,#154)),$);
#156=DATUM_SYSTEM('','',#213,.F.,(#155));
#157=(GEOMETRIC_TOLERANCE('parallel','',#150,#151)GEOMETRIC_TOLERANCE_WITH_DATUM_REFERENCE((#156))PARALLELISM_TOLERANCE());
";
    for text in orders(&two_parts(AP242, pmi)) {
        let import = ogeom_io::read_step(&text, T).unwrap();
        let pmi = import.document.pmi();
        assert_eq!(pmi.tolerances.len(), 1, "{:?}", import.report.warnings);
        assert_eq!(pmi.tolerances[0].datums[0].label, "A-C");
        let (written, again) = rewritten(&import);
        datum_references_hold(&written);
        assert_eq!(again.document.pmi().tolerances[0].datums[0].label, "A-C");
        let (written, _) = rewritten(&again);
        datum_references_hold(&written);
    }
}

/// A location on the right part from its square to an aspect of the right
/// part that names no face, either way round. The end with no face
/// constrains nothing and goes on the other's product, so both ends are
/// aspects of one product (`DIMENSIONAL_LOCATION.wr2`) whatever order or
/// numbering the file has.
#[test]
fn a_location_end_without_faces_goes_on_the_other_end_s_product() {
    for (relating, related) in [("#160", "#162"), ("#162", "#160")] {
        let pmi = format!(
            "#160=SHAPE_ASPECT('','',#213,.T.);
#161=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#160,#215,#271);
#162=SHAPE_ASPECT('','',#213,.T.);
#164=DIMENSIONAL_LOCATION('distance','',{relating},{related});
#165=(LENGTH_MEASURE_WITH_UNIT()MEASURE_REPRESENTATION_ITEM()MEASURE_WITH_UNIT(LENGTH_MEASURE(10.),#3)REPRESENTATION_ITEM('nominal value'));
#166=SHAPE_DIMENSION_REPRESENTATION('',(#165),#7);
#167=DIMENSIONAL_CHARACTERISTIC_REPRESENTATION(#164,#166);
"
        );
        for text in orders(&two_parts(AP242, &pmi)) {
            let import = ogeom_io::read_step(&text, T).unwrap();
            assert_eq!(
                import.document.pmi().dimensions.len(),
                1,
                "{:?}",
                import.report.warnings
            );
            let (written, again) = rewritten(&import);
            let e = entities(&written);
            let locations = all(&e, "DIMENSIONAL_LOCATION");
            assert_eq!(locations.len(), 1, "{written}");
            let ends: Vec<String> = locations[0].1[2..4]
                .iter()
                .map(|end| {
                    let id = reference(end);
                    all(&e, "SHAPE_ASPECT")
                        .into_iter()
                        .find(|(i, _)| *i == id)
                        .unwrap()
                        .1[2]
                        .clone()
                })
                .collect();
            assert_eq!(ends[0], ends[1], "{written}");
            assert_eq!(again.document.pmi().dimensions.len(), 1);
            rewritten(&again);
        }
    }
}

/// One box shape held by two parts, each writing its own copy of the box,
/// and a flatness on one of its faces: the usage names one copy of the
/// face and the representation that holds that copy.
#[test]
fn a_face_two_parts_hold_is_identified_through_the_part_holding_it() {
    let mut document = ogeom_doc::Document::new();
    let cube = ogeom_algo::make_box(
        document.model_mut(),
        ogeom_math::Frame::WORLD,
        (1.0, 1.0, 1.0),
        T,
    )
    .unwrap()
    .shape;
    let faces =
        ogeom_topo::explore_unique(document.model(), &cube, ogeom_topo::ShapeType::Face).unwrap();
    document.add_part("first", cube.clone());
    document.add_part("second", cube);
    document.pmi_mut().tolerances.push(GeometricTolerance {
        kind: "flatness".to_owned(),
        name: "flat".to_owned(),
        magnitude: 0.1,
        items: vec![faces[0].node()],
        ..GeometricTolerance::default()
    });
    let text = ogeom_io::write_step(&document, T).unwrap();
    let e = entities(&text);
    let usages = all(&e, "GEOMETRIC_ITEM_SPECIFIC_USAGE");
    assert_eq!(usages.len(), 1, "{text}");
    let (rep, item) = (reference(&usages[0].1[3]), reference(&usages[0].1[4]));
    assert!(reaches(&e, rep, item), "#{item} is not in #{rep}\n{text}");
}

/// Two tolerances stating one datum reference frame, `B`, each through a
/// datum system of its own: on one part, and on two parts with `B` on the
/// right. AP242's `unique_datum_system` forbids two datum systems with
/// equal constituents, so both tolerances reference one.
#[test]
fn tolerances_stating_one_frame_share_one_datum_system() {
    let tolerances = |left: &str, right: &str, of_b: &str| {
        format!(
            "#130=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.1),#3);
#131=SHAPE_ASPECT('','',#13,.T.);
#132=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#131,{left});
#133=DATUM_REFERENCE_COMPARTMENT('','',{of_b},.F.,#112,$);
#134=DATUM_SYSTEM('','',{of_b},.F.,(#133));
#135=(GEOMETRIC_TOLERANCE('first','',#130,#131)GEOMETRIC_TOLERANCE_WITH_DATUM_REFERENCE((#134))PERPENDICULARITY_TOLERANCE());
#141=SHAPE_ASPECT('','',#13,.T.);
#142=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#141,{right});
#143=DATUM_REFERENCE_COMPARTMENT('','',{of_b},.F.,#112,$);
#144=DATUM_SYSTEM('','',{of_b},.F.,(#143));
#145=(GEOMETRIC_TOLERANCE('second','',#130,#141)GEOMETRIC_TOLERANCE_WITH_DATUM_REFERENCE((#144))PARALLELISM_TOLERANCE());
"
        )
    };
    let one_part = step(
        AP242,
        &format!("{DATUMS}{}", tolerances("#15,#70", "#15,#70", "#13")),
    );
    let two = two_parts(
        AP242,
        &format!(
            "{DATUM_PER_PART}{}",
            tolerances("#15,#70", "#215,#271", "#213")
        ),
    );
    for text in [one_part, two] {
        for text in orders(&text) {
            let import = ogeom_io::read_step(&text, T).unwrap();
            assert_eq!(
                import.document.pmi().tolerances.len(),
                2,
                "{:?}",
                import.report.warnings
            );
            let (written, again) = rewritten(&import);
            datum_references_hold(&written);
            assert_eq!(
                all(&entities(&written), "DATUM_SYSTEM").len(),
                1,
                "{written}"
            );
            assert_eq!(again.document.pmi().tolerances.len(), 2);
        }
    }
}

/// Two datums stating the letter `A` on one part, and a perpendicularity
/// referencing the second. A part holds one datum per letter, so they are
/// one datum: on the same face silently, on other faces with a warning,
/// the datum then holding both faces. The tolerance reads either way, and
/// the document writes one `DATUM` and reads back the same, whatever
/// order or numbering the file has.
#[test]
fn datums_stating_one_letter_on_one_part_are_one_datum() {
    let pmi = |second_face: &str| {
        format!(
            "#100=DATUM_FEATURE('','',#13,.T.);
#101=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#100,#15,#70);
#102=DATUM('','',#13,.F.,'A');
#103=SHAPE_ASPECT_RELATIONSHIP('','',#100,#102);
#110=DATUM_FEATURE('','',#13,.T.);
#111=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#110,#15,{second_face});
#112=DATUM('','',#13,.F.,'A');
#113=SHAPE_ASPECT_RELATIONSHIP('','',#110,#112);
#130=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.05),#3);
#131=SHAPE_ASPECT('','',#13,.T.);
#132=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#131,#15,#71);
#133=DATUM_REFERENCE(1,#112);
#134=PERPENDICULARITY_TOLERANCE('perpendicular','',#130,#131,(#133));
"
        )
    };
    for (at, text) in orders(&step(AP214, &pmi("#70"))).into_iter().enumerate() {
        let import = ogeom_io::read_step(&text, T).unwrap();
        let read = import.document.pmi();
        assert_eq!(read.datums.len(), 1, "{at}: {:?}", import.report.warnings);
        assert_eq!(read.datums[0].items.len(), 1);
        if at == 0 {
            assert_eq!(read.datums[0].items, vec![face(&import, 70)]);
        }
        assert_eq!(read.tolerances.len(), 1);
        let (_, again) = rewritten(&import);
        assert_eq!(again.document.pmi().datums.len(), 1);
    }

    let text = step(AP214, &pmi("#71"));
    let import = ogeom_io::read_step(&text, T).unwrap();
    let want = "#112: datum 'A' is one with #102: both lie on the part 'squares' alone, and a \
                part holds one datum per letter";
    assert_eq!(import.report.warnings, [want]);
    for (at, text) in orders(&text).into_iter().enumerate() {
        let import = ogeom_io::read_step(&text, T).unwrap();
        let read = import.document.pmi();
        assert_eq!(read.datums.len(), 1, "{at}: {:?}", import.report.warnings);
        assert_eq!(read.datums[0].items.len(), 2, "{at}");
        assert_eq!(read.tolerances.len(), 1, "{at}");
        let (written, again) = rewritten(&import);
        assert_eq!(all(&entities(&written), "DATUM").len(), 1, "{written}");
        assert_eq!(said(&again), said(&import));
        assert!(
            again.report.warnings.is_empty(),
            "{:?}",
            again.report.warnings
        );
    }
}

/// A location from the left part's square to the right's, read from
/// AP214, which states it. Alone it writes in AP214. Where the document is
/// written in AP242 it has no form (`DIMENSIONAL_LOCATION.wr2`), so the
/// reader leaves it out naming what makes the document AP242: a line
/// profile beside it, or its own value, zero, which AP214 forbids. Read
/// from AP242 with both ends stating the right part while one names the
/// left part's face, it is left out too. Each document read then writes,
/// whatever order or numbering the file has.
#[test]
fn a_location_between_parts_is_left_out_where_the_document_is_ap242() {
    let location = |value: &str, left: &str| {
        format!(
            "#180=SHAPE_ASPECT('','',{left},.T.);
#181=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#180,#15,#70);
#182=SHAPE_ASPECT('','',#213,.T.);
#183=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#182,#215,#271);
#184=DIMENSIONAL_LOCATION('distance','',#180,#182);
#185=(LENGTH_MEASURE_WITH_UNIT()MEASURE_REPRESENTATION_ITEM()MEASURE_WITH_UNIT(LENGTH_MEASURE({value}),#3)REPRESENTATION_ITEM('nominal value'));
#186=SHAPE_DIMENSION_REPRESENTATION('',(#185),#7);
#187=DIMENSIONAL_CHARACTERISTIC_REPRESENTATION(#184,#186);
"
        )
    };
    let profile = "#130=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.1),#3);
#131=SHAPE_ASPECT('','',#13,.T.);
#132=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#131,#15,#70);
#133=LINE_PROFILE_TOLERANCE('profile','',#130,#131);
";
    let alone = two_parts(AP214, &location("10.", "#13"));
    for text in orders(&alone) {
        let import = ogeom_io::read_step(&text, T).unwrap();
        assert_eq!(
            import.document.pmi().dimensions.len(),
            1,
            "{:?}",
            import.report.warnings
        );
        let (written, again) = rewritten(&import);
        assert_eq!(schema(&written), "AUTOMOTIVE_DESIGN");
        assert_eq!(again.document.pmi().dimensions.len(), 1);
    }
    let cases = [
        (
            two_parts(AP214, &format!("{}{profile}", location("10.", "#13"))),
            "the tolerance 'profile' is one AP214 cannot state",
        ),
        (
            two_parts(AP214, &location("0.", "#13")),
            "the dimension 'distance' has values AP214 cannot state",
        ),
        (
            two_parts(AP242, &location("10.", "#213")),
            "the document was read in AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
        ),
    ];
    for (text, because) in cases {
        let want = format!(
            "dimension 'distance' is left out: its ends lie on two parts, which \
             DIMENSIONAL_LOCATION.wr2 forbids in AP242, the schema the document is written in \
             because {because}"
        );
        for text in orders(&text) {
            let import = ogeom_io::read_step(&text, T).unwrap();
            assert!(import.document.pmi().dimensions.is_empty(), "{because}");
            assert!(
                warned(&import, &want),
                "{want}\n{:?}",
                import.report.warnings
            );
            let (_, again) = rewritten(&import);
            assert!(again.document.pmi().dimensions.is_empty());
        }
    }
}

/// No two datums of `text` share a letter and a product (AP242's
/// `DATUM.ur1`), and the datum references meet `wr5`, `wr3` and
/// `unique_datum_system` (see [`datum_references_hold`]).
fn datums_hold(text: &str) {
    let e = entities(text);
    let mut seen = std::collections::BTreeSet::new();
    for (id, args) in all(&e, "DATUM") {
        assert!(
            seen.insert((args[4].clone(), args[2].clone())),
            "#{id} repeats a datum's letter and product\n{text}"
        );
    }
    datum_references_hold(text);
}

/// What a read document's PMI says, in an order no numbering changes:
/// each datum's letter and face count, each tolerance's name and frame,
/// each target's identifier.
fn said(import: &StepImport) -> Vec<String> {
    let pmi = import.document.pmi();
    let mut out: Vec<String> = pmi
        .datums
        .iter()
        .map(|d| format!("datum {} {}", d.label, d.items.len()))
        .chain(pmi.tolerances.iter().map(|t| {
            let frame: Vec<&str> = t.datums.iter().map(|d| d.label.as_str()).collect();
            format!("tolerance {} {frame:?}", t.name)
        }))
        .chain(
            pmi.targets
                .iter()
                .map(|t| format!("target {}", t.identifier())),
        )
        .collect();
    out.sort();
    out
}

/// Each part states datum `A` on its own square, and a parallelism of each
/// square references its own part's `A`; the left square also carries a
/// flatness. AP214's datum has no uniqueness rule, and AP242's
/// `DATUM.ur1` makes a datum unique by letter and product, so this is
/// valid in both, and each reference names its DATUM instance. Both datums
/// and all three tolerances read, write with each frame on its own part's
/// datum, and read back the same, whatever order or numbering the file
/// has.
#[test]
fn one_letter_on_two_parts_is_two_datums() {
    let datums = "#100=DATUM_FEATURE('','',#13,.T.);
#101=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#100,#15,#70);
#102=DATUM('','',#13,.F.,'A');
#103=SHAPE_ASPECT_RELATIONSHIP('','',#100,#102);
#110=DATUM_FEATURE('','',#213,.T.);
#111=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#110,#215,#271);
#112=DATUM('','',#213,.F.,'A');
#113=SHAPE_ASPECT_RELATIONSHIP('','',#110,#112);
#119=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.02),#3);
#300=SHAPE_ASPECT('','',#13,.T.);
#301=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#300,#15,#70);
#302=FLATNESS_TOLERANCE('flat-left','',#119,#300);
#130=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.1),#3);
#131=SHAPE_ASPECT('','',#13,.T.);
#132=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#131,#15,#70);
#141=SHAPE_ASPECT('','',#213,.T.);
#142=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#141,#215,#271);
";
    let ap214 = format!(
        "{datums}#133=DATUM_REFERENCE(1,#102);
#134=PARALLELISM_TOLERANCE('par-left','',#130,#131,(#133));
#143=DATUM_REFERENCE(1,#112);
#144=PARALLELISM_TOLERANCE('par-right','',#130,#141,(#143));
"
    );
    let ap242 = format!(
        "{datums}#133=DATUM_REFERENCE_COMPARTMENT('','',#13,.F.,#102,$);
#135=DATUM_SYSTEM('','',#13,.F.,(#133));
#134=(GEOMETRIC_TOLERANCE('par-left','',#130,#131)GEOMETRIC_TOLERANCE_WITH_DATUM_REFERENCE((#135))PARALLELISM_TOLERANCE());
#143=DATUM_REFERENCE_COMPARTMENT('','',#213,.F.,#112,$);
#145=DATUM_SYSTEM('','',#213,.F.,(#143));
#144=(GEOMETRIC_TOLERANCE('par-right','',#130,#141)GEOMETRIC_TOLERANCE_WITH_DATUM_REFERENCE((#145))PARALLELISM_TOLERANCE());
"
    );
    let want = [
        "datum A 1",
        "datum A 1",
        "tolerance flat-left []",
        "tolerance par-left [\"A\"]",
        "tolerance par-right [\"A\"]",
    ];
    for text in [two_parts(AP214, &ap214), two_parts(AP242, &ap242)] {
        for text in orders(&text) {
            let import = ogeom_io::read_step(&text, T).unwrap();
            assert_eq!(said(&import), want, "{:?}", import.report.warnings);
            assert!(
                import.report.warnings.is_empty(),
                "{:?}",
                import.report.warnings
            );
            let (written, again) = rewritten(&import);
            datums_hold(&written);
            assert_eq!(all(&entities(&written), "DATUM").len(), 2, "{written}");
            assert_eq!(said(&again), want, "{:?}", again.report.warnings);
            assert!(
                again.report.warnings.is_empty(),
                "{:?}",
                again.report.warnings
            );
        }
    }
}

/// Datums `A`, `B` and `C` on part `pds`'s face `face` (in representation
/// `rep`), a circle target on its `A`, a position referencing `A|B|C` and
/// a parallelism referencing `A|B-C`, numbered from `base`.
fn full_frame(base: u64, pds: u64, rep: u64, face: u64) -> String {
    let n = |k: u64| base + k;
    let mut text = String::new();
    for (k, letter) in [(0, 'A'), (4, 'B'), (8, 'C')] {
        text.push_str(&format!(
            "#{f}=DATUM_FEATURE('','',#{pds},.T.);
#{u}=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#{f},#{rep},#{face});
#{d}=DATUM('','',#{pds},.F.,'{letter}');
#{r}=SHAPE_ASPECT_RELATIONSHIP('','',#{f},#{d});
",
            f = n(k),
            u = n(k + 1),
            d = n(k + 2),
            r = n(k + 3)
        ));
    }
    let (a, b, c) = (n(2), n(6), n(10));
    text.push_str(&format!(
        "#{t}=PLACED_DATUM_TARGET_FEATURE('','circle',#{pds},.T.,'1');
#{tu}=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#{t},#{rep},#{face});
#{tr}=SHAPE_ASPECT_RELATIONSHIP('','',#{t},#{a});
#{tp}=PROPERTY_DEFINITION('','',#{t});
#{ts}=SHAPE_DEFINITION_REPRESENTATION(#{tp},#{tw});
#{tw}=SHAPE_REPRESENTATION_WITH_PARAMETERS('1',(#{to},#{td}),#7);
#{to}=AXIS2_PLACEMENT_3D('orientation',#24,#27,#28);
#{td}=(LENGTH_MEASURE_WITH_UNIT()MEASURE_REPRESENTATION_ITEM()MEASURE_WITH_UNIT(LENGTH_MEASURE(2.),#3)REPRESENTATION_ITEM('target diameter'));
#{m}=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.1),#3);
#{s}=SHAPE_ASPECT('','',#{pds},.T.);
#{su}=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#{s},#{rep},#{face});
#{ca}=DATUM_REFERENCE_COMPARTMENT('','',#{pds},.F.,#{a},$);
#{cb}=DATUM_REFERENCE_COMPARTMENT('','',#{pds},.F.,#{b},$);
#{cc}=DATUM_REFERENCE_COMPARTMENT('','',#{pds},.F.,#{c},$);
#{sy}=DATUM_SYSTEM('','',#{pds},.F.,(#{ca},#{cb},#{cc}));
#{po}=(GEOMETRIC_TOLERANCE('position','',#{m},#{s})GEOMETRIC_TOLERANCE_WITH_DATUM_REFERENCE((#{sy}))POSITION_TOLERANCE());
#{eb}=DATUM_REFERENCE_ELEMENT('','',#{pds},.F.,#{b},$);
#{ec}=DATUM_REFERENCE_ELEMENT('','',#{pds},.F.,#{c},$);
#{ca2}=DATUM_REFERENCE_COMPARTMENT('','',#{pds},.F.,#{a},$);
#{cbc}=DATUM_REFERENCE_COMPARTMENT('','',#{pds},.F.,COMMON_DATUM_LIST((#{eb},#{ec})),$);
#{sy2}=DATUM_SYSTEM('','',#{pds},.F.,(#{ca2},#{cbc}));
#{pa}=(GEOMETRIC_TOLERANCE('parallel','',#{m},#{s})GEOMETRIC_TOLERANCE_WITH_DATUM_REFERENCE((#{sy2}))PARALLELISM_TOLERANCE());
",
        t = n(20),
        tu = n(21),
        tr = n(22),
        tp = n(23),
        ts = n(24),
        tw = n(25),
        to = n(26),
        td = n(27),
        m = n(30),
        s = n(31),
        su = n(32),
        ca = n(33),
        cb = n(34),
        cc = n(35),
        sy = n(36),
        po = n(37),
        eb = n(38),
        ec = n(39),
        ca2 = n(40),
        cbc = n(41),
        sy2 = n(42),
        pa = n(43),
    ));
    text
}

/// Both parts state a full frame `A|B|C` with a target on `A` and a common
/// datum `B-C`: six datums, two of each letter, every reference and the
/// targets on their own part. Each reads, writes with one datum per letter
/// and product and four datum systems, and reads back the same, whatever
/// order or numbering the file has.
#[test]
fn two_parts_each_with_a_full_frame_keep_their_own_datums() {
    let text = two_parts(
        AP242,
        &format!(
            "{}{}",
            full_frame(400, 13, 15, 70),
            full_frame(500, 213, 215, 271)
        ),
    );
    for text in orders(&text) {
        let import = ogeom_io::read_step(&text, T).unwrap();
        assert!(
            import.report.warnings.is_empty(),
            "{:?}",
            import.report.warnings
        );
        let read = said(&import);
        assert_eq!(read.len(), 6 + 4 + 2, "{read:?}");
        let (written, again) = rewritten(&import);
        datums_hold(&written);
        let e = entities(&written);
        assert_eq!(all(&e, "DATUM").len(), 6, "{written}");
        assert_eq!(all(&e, "DATUM_SYSTEM").len(), 4, "{written}");
        assert_eq!(said(&again), read, "{:?}", again.report.warnings);
        assert!(
            again.report.warnings.is_empty(),
            "{:?}",
            again.report.warnings
        );
    }
}

/// Each part states `A`, and a perpendicularity of the left square names
/// the right part's `A`. The document resolves the letter on the
/// tolerance's own part, to the left `A`, which is not the datum the file
/// names, so the tolerance is left out naming both; the datums stay.
#[test]
fn a_tolerance_naming_the_other_part_s_datum_is_left_out() {
    let pmi = "#100=DATUM_FEATURE('','',#13,.T.);
#101=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#100,#15,#70);
#102=DATUM('','',#13,.F.,'A');
#103=SHAPE_ASPECT_RELATIONSHIP('','',#100,#102);
#110=DATUM_FEATURE('','',#213,.T.);
#111=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#110,#215,#271);
#112=DATUM('','',#213,.F.,'A');
#113=SHAPE_ASPECT_RELATIONSHIP('','',#110,#112);
#130=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.1),#3);
#131=SHAPE_ASPECT('','',#13,.T.);
#132=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#131,#15,#70);
#133=DATUM_REFERENCE(1,#112);
#134=PERPENDICULARITY_TOLERANCE('perpendicular','',#130,#131,(#133));
";
    let text = two_parts(AP214, pmi);
    let import = ogeom_io::read_step(&text, T).unwrap();
    let want = "#134: geometric tolerance 'perpendicular' is left out: it references datum 'A' \
                as #112, where the letter on its parts is #102";
    assert!(warned(&import, want), "{:?}", import.report.warnings);
    for text in orders(&text) {
        let import = ogeom_io::read_step(&text, T).unwrap();
        assert_eq!(
            said(&import),
            ["datum A 1", "datum A 1"],
            "{:?}",
            import.report.warnings
        );
        let (written, _) = rewritten(&import);
        datums_hold(&written);
    }
}

/// The left part states `A`, the right `B`, and a perpendicularity of the
/// left square references `B`, which only the right part states: the
/// document's only datum of the letter, the one the file names. It is
/// kept, written and read back.
#[test]
fn a_letter_only_another_part_states_is_kept() {
    let pmi = format!(
        "{DATUM_PER_PART}#130=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.1),#3);
#131=SHAPE_ASPECT('','',#13,.T.);
#132=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#131,#15,#70);
#133=DATUM_REFERENCE(1,#112);
#134=PERPENDICULARITY_TOLERANCE('perpendicular','',#130,#131,(#133));
"
    );
    let want = ["datum A 1", "datum B 1", "tolerance perpendicular [\"B\"]"];
    for text in orders(&two_parts(AP214, &pmi)) {
        let import = ogeom_io::read_step(&text, T).unwrap();
        assert_eq!(said(&import), want, "{:?}", import.report.warnings);
        let (written, again) = rewritten(&import);
        datums_hold(&written);
        assert_eq!(said(&again), want, "{:?}", again.report.warnings);
    }
}

/// One box placed twice in an assembly, its datum `A` on one face and a
/// parallelism of another referencing it: one part, so one datum, written
/// once and read back the same.
#[test]
fn a_part_placed_twice_keeps_one_datum() {
    let mut document = ogeom_doc::Document::new();
    let cube = ogeom_algo::make_box(
        document.model_mut(),
        ogeom_math::Frame::WORLD,
        (1.0, 1.0, 1.0),
        T,
    )
    .unwrap()
    .shape;
    let faces =
        ogeom_topo::explore_unique(document.model(), &cube, ogeom_topo::ShapeType::Face).unwrap();
    let part = document.add_part("cube", cube);
    let row = document.add_assembly("row");
    for x in [0.0, 3.0] {
        document
            .add_instance(
                row,
                part,
                ogeom_math::Transform::translation(ogeom_math::Vector::new(x, 0.0, 0.0)),
                None,
            )
            .unwrap();
    }
    document.pmi_mut().datums.push(ogeom_doc::Datum {
        label: "A".to_owned(),
        items: vec![faces[0].node()],
    });
    document.pmi_mut().tolerances.push(GeometricTolerance {
        kind: "parallelism".to_owned(),
        name: "parallel".to_owned(),
        magnitude: 0.1,
        datums: vec![DatumReference::from("A")],
        items: vec![faces[1].node()],
        ..GeometricTolerance::default()
    });
    let text = ogeom_io::write_step(&document, T).unwrap();
    datums_hold(&text);
    assert_eq!(all(&entities(&text), "DATUM").len(), 1, "{text}");
    let import = ogeom_io::read_step(&text, T).unwrap();
    let want = ["datum A 1", "tolerance parallel [\"A\"]"];
    assert_eq!(said(&import), want, "{:?}", import.report.warnings);
    let (written, again) = rewritten(&import);
    datums_hold(&written);
    assert_eq!(said(&again), want);
}

/// Two tolerances reference datum `B` with the modifiers free state and
/// maximum material, in the two orders, the first, whose datum system is
/// written, listing free state twice. A reference's modifiers are a SET,
/// so both state one frame and share one datum system
/// (`unique_datum_system`), whose compartment lists each modifier once, in
/// word order; each reads back as that set.
#[test]
fn modifiers_in_another_order_state_one_datum_system() {
    let free = ogeom_doc::DatumModifier::Simple("free_state".to_owned());
    let mmr = ogeom_doc::DatumModifier::Simple("maximum_material_requirement".to_owned());
    let mut document = ogeom_doc::Document::new();
    let cube = ogeom_algo::make_box(
        document.model_mut(),
        ogeom_math::Frame::WORLD,
        (1.0, 1.0, 1.0),
        T,
    )
    .unwrap()
    .shape;
    let faces =
        ogeom_topo::explore_unique(document.model(), &cube, ogeom_topo::ShapeType::Face).unwrap();
    document.add_part("cube", cube);
    let pmi = document.pmi_mut();
    pmi.datums.push(ogeom_doc::Datum {
        label: "B".to_owned(),
        items: vec![faces[0].node()],
    });
    for (at, modifiers) in [
        vec![mmr.clone(), free.clone(), free.clone()],
        vec![free.clone(), mmr.clone()],
    ]
    .into_iter()
    .enumerate()
    {
        pmi.tolerances.push(GeometricTolerance {
            kind: "perpendicularity".to_owned(),
            name: format!("perpendicular-{at}"),
            magnitude: 0.1,
            datums: vec![DatumReference {
                label: "B".to_owned(),
                modifiers,
            }],
            items: vec![faces[at + 1].node()],
            ..GeometricTolerance::default()
        });
    }
    let text = ogeom_io::write_step(&document, T).unwrap();
    datums_hold(&text);
    let e = entities(&text);
    assert_eq!(all(&e, "DATUM_SYSTEM").len(), 1, "{text}");
    let compartments = all(&e, "DATUM_REFERENCE_COMPARTMENT");
    assert_eq!(compartments.len(), 1, "{text}");
    assert_eq!(
        compartments[0].1[5],
        "(SIMPLE_DATUM_REFERENCE_MODIFIER(.FREE_STATE.),\
         SIMPLE_DATUM_REFERENCE_MODIFIER(.MAXIMUM_MATERIAL_REQUIREMENT.))",
        "{text}"
    );
    let import = ogeom_io::read_step(&text, T).unwrap();
    let read = import.document.pmi();
    assert_eq!(read.tolerances.len(), 2);
    for tolerance in &read.tolerances {
        assert_eq!(tolerance.datums[0].modifiers, [free.clone(), mmr.clone()]);
    }
}

/// A location from the left square to the right, read from AP214, beside
/// two line profiles, `prof1` and `prof2`, each of which makes the
/// document AP242. The location is left out naming one cause, the same
/// one whatever order or numbering the file has: the first by name.
#[test]
fn the_cause_of_ap242_is_named_whatever_the_file_s_order() {
    let pmi = "#180=SHAPE_ASPECT('','',#13,.T.);
#181=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#180,#15,#70);
#182=SHAPE_ASPECT('','',#213,.T.);
#183=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#182,#215,#271);
#184=DIMENSIONAL_LOCATION('distance','',#180,#182);
#185=(LENGTH_MEASURE_WITH_UNIT()MEASURE_REPRESENTATION_ITEM()MEASURE_WITH_UNIT(LENGTH_MEASURE(10.),#3)REPRESENTATION_ITEM('nominal value'));
#186=SHAPE_DIMENSION_REPRESENTATION('',(#185),#7);
#187=DIMENSIONAL_CHARACTERISTIC_REPRESENTATION(#184,#186);
#130=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.1),#3);
#131=SHAPE_ASPECT('','',#13,.T.);
#132=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#131,#15,#70);
#133=LINE_PROFILE_TOLERANCE('prof2','',#130,#131);
#134=LINE_PROFILE_TOLERANCE('prof1','',#130,#131);
";
    let want = "dimension 'distance' is left out: its ends lie on two parts, which \
                DIMENSIONAL_LOCATION.wr2 forbids in AP242, the schema the document is written \
                in because the tolerance 'prof1' is one AP214 cannot state";
    for text in orders(&two_parts(AP214, pmi)) {
        let import = ogeom_io::read_step(&text, T).unwrap();
        assert!(warned(&import, want), "{:?}", import.report.warnings);
        rewritten(&import);
    }
}

/// Datum `C` names no face; its target lies on the right part's box and a
/// tolerance referencing it on the left's. A target establishes its
/// datum, so `C` goes on the target's product, not the tolerance's.
#[test]
fn a_datum_without_faces_goes_on_its_target_s_product() {
    let mut document = ogeom_doc::Document::new();
    let mut faces = Vec::new();
    for (name, x) in [("left", 0.0), ("right", 3.0)] {
        let frame = ogeom_math::Frame::about(
            ogeom_math::Point::new(x, 0.0, 0.0),
            ogeom_math::Direction::Z,
        );
        let cube = ogeom_algo::make_box(document.model_mut(), frame, (1.0, 1.0, 1.0), T)
            .unwrap()
            .shape;
        faces.push(
            ogeom_topo::explore_unique(document.model(), &cube, ogeom_topo::ShapeType::Face)
                .unwrap(),
        );
        document.add_part(name, cube);
    }
    let pmi = document.pmi_mut();
    pmi.datums.push(ogeom_doc::Datum {
        label: "C".to_owned(),
        items: Vec::new(),
    });
    pmi.targets.push(ogeom_doc::DatumTarget {
        datum: "C".to_owned(),
        index: 1,
        kind: DatumTargetKind::Point,
        at: ogeom_math::Point::new(3.5, 0.5, 0.0),
        frame: None,
        items: vec![faces[1][0].node()],
    });
    pmi.tolerances.push(GeometricTolerance {
        kind: "perpendicularity".to_owned(),
        name: "perpendicular".to_owned(),
        magnitude: 0.1,
        datums: vec![DatumReference::from("C")],
        items: vec![faces[0][1].node()],
        ..GeometricTolerance::default()
    });
    let text = ogeom_io::write_step(&document, T).unwrap();
    datums_hold(&text);
    let e = entities(&text);
    let datum = &all(&e, "DATUM")[0].1;
    let target = &all(&e, "PLACED_DATUM_TARGET_FEATURE")[0].1;
    assert_eq!(datum[2], target[2], "{text}");
    let tolerance_aspect = all(&e, "SHAPE_ASPECT")
        .into_iter()
        .map(|(_, args)| args[2].clone())
        .find(|of| *of != target[2]);
    assert!(
        tolerance_aspect.is_some(),
        "the tolerance is on the other part\n{text}"
    );
}

/// A common datum `B-C` whose datums both state the left part as their
/// product while `C`'s feature names the right part's square. The
/// document places a datum on the part holding its faces, so the common
/// datum joins datums of two parts (`DATUM_REFERENCE_ELEMENT.wr3`,
/// `GENERAL_DATUM_REFERENCE.wr5`): the tolerance is left out naming it,
/// and the datums stay.
#[test]
fn a_common_datum_whose_faces_lie_on_two_parts_is_left_out() {
    let pmi = "#100=DATUM_FEATURE('','',#13,.T.);
#101=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#100,#15,#70);
#102=DATUM('','',#13,.F.,'B');
#103=SHAPE_ASPECT_RELATIONSHIP('','',#100,#102);
#110=DATUM_FEATURE('','',#13,.T.);
#111=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#110,#215,#271);
#112=DATUM('','',#13,.F.,'C');
#113=SHAPE_ASPECT_RELATIONSHIP('','',#110,#112);
#130=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.1),#3);
#131=SHAPE_ASPECT('','',#13,.T.);
#132=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#131,#15,#70);
#133=DATUM_REFERENCE_ELEMENT('','',#13,.F.,#102,$);
#134=DATUM_REFERENCE_ELEMENT('','',#13,.F.,#112,$);
#135=DATUM_REFERENCE_COMPARTMENT('','',#13,.F.,COMMON_DATUM_LIST((#133,#134)),$);
#136=DATUM_SYSTEM('','',#13,.F.,(#135));
#137=(GEOMETRIC_TOLERANCE('position','',#130,#131)GEOMETRIC_TOLERANCE_WITH_DATUM_REFERENCE((#136))POSITION_TOLERANCE());
";
    let text = two_parts(AP242, pmi);
    let import = ogeom_io::read_step(&text, T).unwrap();
    let want = "#137: geometric tolerance 'position' is left out: its common datum `B-C` joins \
                datums of two parts, which DATUM_REFERENCE_ELEMENT.wr3 and \
                GENERAL_DATUM_REFERENCE.wr5 forbid";
    assert!(warned(&import, want), "{:?}", import.report.warnings);
    for text in orders(&text) {
        let import = ogeom_io::read_step(&text, T).unwrap();
        assert_eq!(
            said(&import),
            ["datum B 1", "datum C 1"],
            "{:?}",
            import.report.warnings
        );
        let (written, _) = rewritten(&import);
        datums_hold(&written);
    }
}

/// What a read document's PMI says with the parts each annotation is on,
/// by product name, in an order no numbering changes: each datum's letter
/// and parts, each tolerance's name, frame and parts.
fn placed(import: &StepImport) -> Vec<String> {
    let document = &import.document;
    let mut held: BTreeMap<ogeom_topo::TShapeId, Vec<String>> = BTreeMap::new();
    for (_, product) in document.products() {
        let ogeom_doc::ProductKind::Part { shape } = &product.kind else {
            continue;
        };
        let faces =
            ogeom_topo::explore_unique(document.model(), shape, ogeom_topo::ShapeType::Face)
                .unwrap();
        for face in faces {
            held.entry(face.node())
                .or_default()
                .push(product.name.clone());
        }
    }
    let on = |items: &[ogeom_topo::TShapeId]| {
        let mut names: Vec<String> = items
            .iter()
            .flat_map(|item| held.get(item).cloned().unwrap_or_default())
            .collect();
        names.sort();
        names.dedup();
        names.join(" ")
    };
    let pmi = document.pmi();
    let mut out: Vec<String> = pmi
        .datums
        .iter()
        .map(|d| format!("datum {} on {}", d.label, on(&d.items)))
        .chain(pmi.tolerances.iter().map(|t| {
            let frame: Vec<&str> = t.datums.iter().map(|d| d.label.as_str()).collect();
            format!("tolerance {} {frame:?} on {}", t.name, on(&t.items))
        }))
        .collect();
    out.sort();
    out
}

/// A datum `letter` of product `pds` on `faces` (representation, face):
/// the feature `#at`, the DATUM `#at+5`.
fn datum_on(at: u64, letter: &str, pds: &str, faces: &[(&str, &str)]) -> String {
    let mut text = format!("#{at}=DATUM_FEATURE('','',{pds},.T.);\n");
    for (k, (rep, face)) in (1..).zip(faces) {
        let usage = at + k;
        text.push_str(&format!(
            "#{usage}=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#{at},{rep},{face});\n"
        ));
    }
    let (id, relation) = (at + 5, at + 6);
    text.push_str(&format!(
        "#{id}=DATUM('','',{pds},.F.,'{letter}');\n\
         #{relation}=SHAPE_ASPECT_RELATIONSHIP('','',#{at},#{id});\n"
    ));
    text
}

/// A parallelism `name` on `on`'s faces, an aspect of its product,
/// referencing the DATUM of `datum`, of the product `datum`'s second
/// names, in the form of `schema`: the aspect `#at`, the tolerance
/// `#at+11`.
fn parallel_to(
    schema: &str,
    name: &str,
    on: (&str, &[(&str, &str)]),
    datum: (&str, &str),
    at: u64,
) -> String {
    let (pds, faces) = on;
    let mut text = format!("#{at}=SHAPE_ASPECT('','',{pds},.T.);\n");
    for (k, (rep, face)) in (1..).zip(faces) {
        let usage = at + k;
        text.push_str(&format!(
            "#{usage}=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#{at},{rep},{face});\n"
        ));
    }
    let (magnitude, reference, tolerance, system) = (at + 9, at + 10, at + 11, at + 12);
    let (id, datum_pds) = datum;
    text.push_str(&format!(
        "#{magnitude}=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.1),#3);\n"
    ));
    if schema == AP214 {
        text.push_str(&format!(
            "#{reference}=DATUM_REFERENCE(1,{id});\n\
             #{tolerance}=PARALLELISM_TOLERANCE('{name}','',#{magnitude},#{at},(#{reference}));\n"
        ));
    } else {
        text.push_str(&format!(
            "#{reference}=DATUM_REFERENCE_COMPARTMENT('','',{datum_pds},.F.,{id},$);\n\
             #{system}=DATUM_SYSTEM('','',{datum_pds},.F.,(#{reference}));\n\
             #{tolerance}=(GEOMETRIC_TOLERANCE('{name}','',#{magnitude},#{at})\
             GEOMETRIC_TOLERANCE_WITH_DATUM_REFERENCE((#{system}))PARALLELISM_TOLERANCE());\n"
        ));
    }
    text
}

/// Reads `text` in every order and numbering, checks it says `want` and
/// warns `warnings`, word for word in the order written and with each
/// instance's own number left off in the others, and that the document
/// writes, datums unique by letter and product, and reads back saying the
/// same with no warning.
fn reads_and_writes_as(text: &str, want: &[&str], warnings: &[&str]) {
    let unnumbered = |all: &[String]| -> Vec<String> {
        let mut all: Vec<String> = all
            .iter()
            .map(|w| w.split_once(": ").map_or(w.clone(), |(_, w)| w.to_owned()))
            .collect();
        all.sort();
        all
    };
    let wanted: Vec<String> = warnings.iter().map(|w| (*w).to_owned()).collect();
    for (at, text) in orders(text).into_iter().enumerate() {
        let import = ogeom_io::read_step(&text, T).unwrap();
        assert_eq!(placed(&import), want, "{at}: {:?}", import.report.warnings);
        if at == 0 {
            let mut read = import.report.warnings.clone();
            read.sort();
            let mut wanted = wanted.clone();
            wanted.sort();
            assert_eq!(read, wanted);
        } else {
            assert_eq!(
                unnumbered(&import.report.warnings),
                unnumbered(&wanted),
                "{at}"
            );
        }
        let (written, again) = rewritten(&import);
        datums_hold(&written);
        assert_eq!(placed(&again), want, "{at}: {:?}", again.report.warnings);
        assert!(
            again.report.warnings.is_empty(),
            "{at}: {:?}",
            again.report.warnings
        );
        let (twice, _) = rewritten(&again);
        assert_eq!(twice, written, "{at}");
    }
}

/// Each part states `A` on its square. A parallelism on both squares names
/// the left `A` or the right: its parts are both, and both state the
/// letter, so it resolves to neither and is left out, whichever the file
/// names. A parallelism of the left square alone keeps its own part's `A`.
#[test]
fn a_tolerance_on_two_parts_stating_its_letter_is_left_out() {
    let left = [("#15", "#70")];
    let right = [("#215", "#271")];
    let both = [("#15", "#70"), ("#215", "#271")];
    for schema in [AP214, AP242] {
        for named in [("#105", "#13"), ("#115", "#213")] {
            let pmi = format!(
                "{}{}{}{}",
                datum_on(100, "A", "#13", &left),
                datum_on(110, "A", "#213", &right),
                parallel_to(schema, "par-both", ("#13", &both), named, 130),
                parallel_to(schema, "par-left", ("#13", &left), ("#105", "#13"), 150),
            );
            reads_and_writes_as(
                &two_parts(schema, &pmi),
                &[
                    "datum A on right",
                    "datum A on squares",
                    "tolerance par-left [\"A\"] on squares",
                ],
                &[
                    "#141: geometric tolerance 'par-both' is left out: it references datum \
                     'A', which resolves to none: 2 of its parts state datum 'A'",
                ],
            );
        }
    }
}

/// The left part states `A` on faces of both parts, the right states `A`
/// and `B` on its own square. The right `A` can only be on the right part,
/// so the other is on the left: a perpendicularity of the left square
/// keeps it, one of the right square the right `A`, whatever order or
/// numbering the file has.
#[test]
fn a_datum_on_two_parts_beside_one_on_one_is_on_the_other() {
    let left = [("#15", "#70")];
    let right = [("#215", "#271")];
    let both = [("#15", "#70"), ("#215", "#271")];
    for schema in [AP214, AP242] {
        let pmi = format!(
            "{}{}{}{}{}",
            datum_on(100, "A", "#13", &both),
            datum_on(110, "B", "#213", &right),
            datum_on(120, "A", "#213", &right),
            parallel_to(schema, "par-left", ("#13", &left), ("#105", "#13"), 130),
            parallel_to(schema, "par-right", ("#213", &right), ("#125", "#213"), 150),
        );
        reads_and_writes_as(
            &two_parts(schema, &pmi),
            &[
                "datum A on right",
                "datum A on right squares",
                "datum B on right",
                "tolerance par-left [\"A\"] on squares",
                "tolerance par-right [\"A\"] on right",
            ],
            &[],
        );
    }
}

/// The right part's shell holds the left square too, so the left `A`'s
/// face lies on both parts, and the right `A` on the right alone: the left
/// `A` is on the left part. A parallelism of the shared square lies on
/// both parts, which both state `A`, and is left out. The shared square
/// is written once, in both parts' shells, so it reads back on both.
#[test]
fn a_datum_on_a_face_two_parts_hold_is_on_the_part_left_to_it() {
    let shared = [("#215", "#70")];
    for schema in [AP214, AP242] {
        let pmi = format!(
            "{}{}{}",
            datum_on(100, "A", "#13", &[("#15", "#70")]),
            datum_on(110, "A", "#213", &[("#215", "#271")]),
            parallel_to(
                schema,
                "par-shared",
                ("#213", &shared),
                ("#115", "#213"),
                130
            ),
        );
        let text = two_parts(schema, &pmi).replace(
            "#218=OPEN_SHELL('',(#271));",
            "#218=OPEN_SHELL('',(#271,#70));",
        );
        reads_and_writes_as(
            &text,
            &["datum A on right", "datum A on right squares"],
            &[
                "#141: geometric tolerance 'par-shared' is left out: it references datum \
                 'A', which resolves to none: 2 of its parts state datum 'A'",
            ],
        );
    }
}

/// Two datums `A` that name no face, as AP214 allows, and a flatness
/// referencing the second: both have the same faces, none, so they are
/// one datum, and the tolerance keeps it.
#[test]
fn two_datums_of_one_letter_without_faces_are_one() {
    let pmi = format!(
        "{}{}{}",
        datum_on(100, "A", "#13", &[]),
        datum_on(110, "A", "#13", &[]),
        parallel_to(
            AP214,
            "par",
            ("#13", &[("#15", "#70")]),
            ("#115", "#13"),
            130
        ),
    );
    for text in orders(&step(AP214, &pmi)) {
        let import = ogeom_io::read_step(&text, T).unwrap();
        assert!(
            import.report.warnings.is_empty(),
            "{:?}",
            import.report.warnings
        );
        assert_eq!(said(&import), ["datum A 0", "tolerance par [\"A\"]"]);
        let (written, again) = rewritten(&import);
        assert_eq!(all(&entities(&written), "DATUM").len(), 1, "{written}");
        assert_eq!(said(&again), said(&import));
    }
}

/// A circle target `#140` on the right square, identified as `id`, which
/// shape aspect relationships relate to each DATUM of `datums`.
fn target_related_to(id: &str, datums: &[&str]) -> String {
    let mut text = "#140=PLACED_DATUM_TARGET_FEATURE('','circle',#213,.T.,'ID');
#141=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#140,#215,#271);
#143=PROPERTY_DEFINITION('','',#140);
#144=SHAPE_DEFINITION_REPRESENTATION(#143,#145);
#145=SHAPE_REPRESENTATION_WITH_PARAMETERS('ID',(#146,#147),#7);
#146=AXIS2_PLACEMENT_3D('orientation',#24,#27,#28);
#147=(LENGTH_MEASURE_WITH_UNIT()MEASURE_REPRESENTATION_ITEM()MEASURE_WITH_UNIT(LENGTH_MEASURE(2.),#3)REPRESENTATION_ITEM('target diameter'));
"
    .replace("ID", id);
    for (relation, datum) in (160..).zip(datums) {
        text.push_str(&format!(
            "#{relation}=SHAPE_ASPECT_RELATIONSHIP('','',#140,{datum});\n"
        ));
    }
    text
}

/// Each part states `A`, and a target on the right square is related to
/// both DATUMs. The right `A` is the one the letter resolves to there and
/// is among them, so the target is kept, whatever order or numbering the
/// file has. In AP242, where a target's letter is its datum's, a target
/// related to datums of two letters states neither, and is left out.
#[test]
fn a_target_related_to_two_datums_is_the_one_its_letter_resolves_to() {
    let left = [("#15", "#70")];
    let right = [("#215", "#271")];
    for (schema, id) in [(AP214, "A1"), (AP242, "1")] {
        let pmi = format!(
            "{}{}{}",
            datum_on(100, "A", "#13", &left),
            datum_on(110, "A", "#213", &right),
            target_related_to(id, &["#105", "#115"]),
        );
        for text in orders(&two_parts(schema, &pmi)) {
            let import = ogeom_io::read_step(&text, T).unwrap();
            assert!(
                import.report.warnings.is_empty(),
                "{:?}",
                import.report.warnings
            );
            assert_eq!(said(&import), ["datum A 1", "datum A 1", "target A1"]);
            let (written, again) = rewritten(&import);
            datums_hold(&written);
            assert_eq!(said(&again), said(&import));
        }
    }
    let pmi = format!(
        "{}{}{}",
        datum_on(100, "A", "#13", &left),
        datum_on(110, "B", "#213", &right),
        target_related_to("1", &["#105", "#115"]),
    );
    for text in orders(&two_parts(AP242, &pmi)) {
        let import = ogeom_io::read_step(&text, T).unwrap();
        assert_eq!(said(&import), ["datum A 1", "datum B 1"]);
        assert_eq!(import.report.warnings.len(), 1);
        assert!(
            import.report.warnings[0].ends_with(
                "a datum target is left out: it is a target of datums of several letters, \
                 'A', 'B'"
            ),
            "{:?}",
            import.report.warnings
        );
    }
}

/// Datum `A` whose feature names no face, and a target `A1` on the left
/// square that no relationship ties to it. The target's letter resolves
/// to the only datum `A`, so the datum is on the target's face, as one the
/// file relates its targets to is. Written, the document reads back the
/// same and writes the same text again, whatever order or numbering the
/// file has.
#[test]
fn a_datum_without_faces_is_on_the_faces_of_its_letter_s_targets() {
    let pmi = format!(
        "{}{}",
        datum_on(100, "A", "#13", &[]),
        circle_target("2.")
            .replace(DATUMS, "")
            .replace("#142=SHAPE_ASPECT_RELATIONSHIP('','',#140,#102);\n", "")
            .replace("#71", "#70"),
    );
    let text = step(AP214, &pmi);
    let import = ogeom_io::read_step(&text, T).unwrap();
    assert_eq!(import.document.pmi().datums[0].items, [face(&import, 70)]);
    for text in orders(&text) {
        let import = ogeom_io::read_step(&text, T).unwrap();
        let read = import.document.pmi();
        assert!(
            import.report.warnings.is_empty(),
            "{:?}",
            import.report.warnings
        );
        assert_eq!(read.targets.len(), 1);
        assert_eq!(read.targets[0].items.len(), 1);
        assert_eq!(read.datums[0].items, read.targets[0].items);
        let (written, again) = rewritten(&import);
        assert_eq!(said(&again), said(&import));
        let (twice, _) = rewritten(&again);
        assert_eq!(twice, written);
    }
}

/// A second face on the left square's outline, `#71`.
const LEFT_SECOND: &str = "#66=EDGE_LOOP('',(#61,#62,#63,#64));
#68=FACE_OUTER_BOUND('',#66,.T.);
#71=ADVANCED_FACE('',(#68),#69,.T.);
";

/// Both parts hold both left squares, `#70` and `#71`. Datum `A` `#105`
/// is on `#70`, an aspect of the left part, and `A` `#115` on `#71`, of
/// the right: each can be on either part, so nothing tells which is on
/// which, and both are left out. A parallelism of the right square names
/// `#115`, and goes with it.
#[test]
fn two_datums_that_can_each_be_on_the_same_parts_are_left_out() {
    for schema in [AP214, AP242] {
        let pmi = format!(
            "{LEFT_SECOND}{}{}{}",
            datum_on(100, "A", "#13", &[("#15", "#70")]),
            datum_on(110, "A", "#213", &[("#215", "#71")]),
            parallel_to(
                schema,
                "par-right",
                ("#213", &[("#215", "#271")]),
                ("#115", "#213"),
                130
            ),
        );
        let text = two_parts(schema, &pmi)
            .replace("#18=OPEN_SHELL('',(#70));", "#18=OPEN_SHELL('',(#70,#71));")
            .replace(
                "#218=OPEN_SHELL('',(#271));",
                "#218=OPEN_SHELL('',(#271,#70,#71));",
            );
        let same = "is left out: 2 datums 'A' can each be on only the same parts, 'right', \
                    'squares', and nothing tells which is on which";
        reads_and_writes_as(
            &text,
            &[],
            &[
                &format!("#105: datum 'A' {same}"),
                &format!("#115: datum 'A' {same}"),
                "#141: geometric tolerance 'par-right' is left out: it references datum 'A', \
                 which the document does not hold",
            ],
        );
    }
}

/// The two-part fixture with two more parts, `third` and `fourth`, and
/// six more faces on the left square's outline, `#71` to `#76`; `shells`
/// gives each of the four parts' shells their faces.
fn four_parts(schema: &str, shells: [&str; 4], pmi: &str) -> String {
    let more = |at: u64, name: &str, shell: &str| {
        format!(
            "#{at}=PRODUCT('{name}','{name}','',(#8));
#{}=PRODUCT_DEFINITION_FORMATION('','',#{at});
#{}=PRODUCT_DEFINITION('','',#{},#9);
#{}=PRODUCT_DEFINITION_SHAPE('','',#{});
#{}=SHAPE_DEFINITION_REPRESENTATION(#{},#{});
#{}=MANIFOLD_SURFACE_SHAPE_REPRESENTATION('{name}',(#216,#{}),#7);
#{}=SHELL_BASED_SURFACE_MODEL('',(#{}));
#{}=OPEN_SHELL('',({shell}));
",
            at + 1,
            at + 2,
            at + 1,
            at + 3,
            at + 2,
            at + 4,
            at + 3,
            at + 5,
            at + 5,
            at + 7,
            at + 7,
            at + 8,
            at + 8,
        )
    };
    let faces: String = (71..=76)
        .map(|f| format!("#{f}=ADVANCED_FACE('',(#68),#69,.T.);\n"))
        .collect();
    let extra = format!(
        "#66=EDGE_LOOP('',(#61,#62,#63,#64));\n#68=FACE_OUTER_BOUND('',#66,.T.);\n{faces}{}{}{pmi}",
        more(310, "third", shells[2]),
        more(410, "fourth", shells[3]),
    );
    two_parts(schema, &extra)
        .replace(
            "#18=OPEN_SHELL('',(#70));",
            &format!("#18=OPEN_SHELL('',({}));", shells[0]),
        )
        .replace(
            "#218=OPEN_SHELL('',(#271));",
            &format!("#218=OPEN_SHELL('',({}));", shells[1]),
        )
}

/// Four datums `A`, each on a face two of four parts hold; by name the
/// parts are `fourth`, `right`, `squares` (the left part) and `third`.
/// `X` is on `fourth` and `right`, `Y` on `fourth` and `squares`, `Z` on
/// `squares` and `third`, `W` on `fourth` and `third`. Every placement
/// keeping all four puts `X` on `right`, which leaves `Y`, `Z` and `W`
/// each one way round the other three parts, and `Y`, whose parts come
/// first by name, takes `fourth`. A tolerance on each part's own face
/// names the datum on that part, and all four are kept, whatever order or
/// numbering the file has. Taking `fourth` for `X`, the first of its parts
/// by name, would leave `Z` no part.
#[test]
fn a_datum_takes_a_part_only_where_every_other_datum_keeps_one() {
    for schema in [AP214, AP242] {
        let (left, right, third, fourth) = (
            ("#13", "#15"),
            ("#213", "#215"),
            ("#313", "#315"),
            ("#413", "#415"),
        );
        let datum =
            |at: u64, (pds, rep): (&str, &str), face: &str| datum_on(at, "A", pds, &[(rep, face)]);
        let tolerance = |name: &str, (pds, rep): (&str, &str), face: &str, datum: u64, at: u64| {
            parallel_to(
                schema,
                name,
                (pds, &[(rep, face)]),
                (&format!("#{datum}"), pds),
                at,
            )
        };
        let pmi = [
            datum(1000, right, "#71"),
            datum(1010, fourth, "#72"),
            datum(1020, left, "#73"),
            datum(1030, third, "#74"),
            tolerance("par-left", left, "#70", 1025, 1100),
            tolerance("par-fourth", fourth, "#76", 1015, 1120),
            tolerance("par-right", right, "#271", 1005, 1140),
            tolerance("par-third", third, "#75", 1035, 1160),
        ]
        .concat();
        let text = four_parts(
            schema,
            ["#70,#72,#73", "#271,#71", "#73,#74,#75", "#71,#72,#74,#76"],
            &pmi,
        );
        reads_and_writes_as(
            &text,
            &[
                "datum A on fourth right",
                "datum A on fourth squares",
                "datum A on fourth third",
                "datum A on squares third",
                "tolerance par-fourth [\"A\"] on fourth",
                "tolerance par-left [\"A\"] on squares",
                "tolerance par-right [\"A\"] on right",
                "tolerance par-third [\"A\"] on third",
            ],
            &[],
        );
    }
}
