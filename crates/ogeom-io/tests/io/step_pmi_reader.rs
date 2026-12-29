//! Semantic PMI read from hand-written text where the file, not the order
//! of a SET or of its instances, says what is what: a datum reference
//! frame in the precedence each reference states, a rectangle target's
//! sizes by the names they carry, the faces of a datum feature and of a
//! datum target kept apart across the datum they share, a target numbered
//! alone taking its datum's letter, and the schema an exchange was read in
//! written back. What the document cannot hold, or the file leaves open,
//! is left out with a warning naming it. Each file is also read with its
//! instances numbered and listed backwards.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_core::Tolerances;
use ogeom_doc::{DatumTargetKind, Pmi};
use ogeom_io::StepImport;
use ogeom_topo::TShapeId;

pub(crate) const T: Tolerances = Tolerances::millimetres();

pub(crate) const AP242: &str =
    "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF { 1 0 10303 442 1 1 4 }";
pub(crate) const AP214: &str = "AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }";

/// Two 10 by 10 squares side by side in one open shell of part `#12`:
/// `#70` over x from 0 to 10, `#71` from 10 to 20, both in `#15`. The
/// product definition shape is `#13`, the millimetre `#3`, the context `#7`.
pub(crate) const SQUARES: &str = "#1=APPLICATION_CONTEXT('mechanical design');
#3=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));
#4=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));
#5=(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT());
#6=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.0E-06),#3,'distance_accuracy_value','');
#7=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#6))GLOBAL_UNIT_ASSIGNED_CONTEXT((#3,#4,#5))REPRESENTATION_CONTEXT('Context','3D'));
#8=PRODUCT_CONTEXT('',#1,'mechanical');
#9=PRODUCT_DEFINITION_CONTEXT('part definition',#1,'design');
#10=PRODUCT('squares','squares','',(#8));
#11=PRODUCT_DEFINITION_FORMATION('','',#10);
#12=PRODUCT_DEFINITION('','',#11,#9);
#13=PRODUCT_DEFINITION_SHAPE('','',#12);
#14=SHAPE_DEFINITION_REPRESENTATION(#13,#15);
#15=MANIFOLD_SURFACE_SHAPE_REPRESENTATION('squares',(#16,#17),#7);
#16=AXIS2_PLACEMENT_3D('',#20,#27,#28);
#17=SHELL_BASED_SURFACE_MODEL('',(#18));
#18=OPEN_SHELL('',(#70,#71));
#20=CARTESIAN_POINT('',(0.,0.,0.));
#21=CARTESIAN_POINT('',(10.,0.,0.));
#22=CARTESIAN_POINT('',(20.,0.,0.));
#23=CARTESIAN_POINT('',(20.,10.,0.));
#24=CARTESIAN_POINT('',(10.,10.,0.));
#25=CARTESIAN_POINT('',(0.,10.,0.));
#27=DIRECTION('',(0.,0.,1.));
#28=DIRECTION('',(1.,0.,0.));
#29=DIRECTION('',(0.,1.,0.));
#30=DIRECTION('',(-1.,0.,0.));
#31=DIRECTION('',(0.,-1.,0.));
#32=VERTEX_POINT('',#20);
#33=VERTEX_POINT('',#21);
#34=VERTEX_POINT('',#22);
#35=VERTEX_POINT('',#23);
#36=VERTEX_POINT('',#24);
#37=VERTEX_POINT('',#25);
#38=VECTOR('',#28,1.);
#39=VECTOR('',#29,1.);
#40=VECTOR('',#30,1.);
#41=VECTOR('',#31,1.);
#42=LINE('',#20,#38);
#43=LINE('',#21,#38);
#44=LINE('',#22,#39);
#45=LINE('',#23,#40);
#46=LINE('',#24,#40);
#47=LINE('',#25,#41);
#48=LINE('',#21,#39);
#50=EDGE_CURVE('',#32,#33,#42,.T.);
#51=EDGE_CURVE('',#33,#34,#43,.T.);
#52=EDGE_CURVE('',#34,#35,#44,.T.);
#53=EDGE_CURVE('',#35,#36,#45,.T.);
#54=EDGE_CURVE('',#36,#37,#46,.T.);
#55=EDGE_CURVE('',#37,#32,#47,.T.);
#56=EDGE_CURVE('',#33,#36,#48,.T.);
#57=ORIENTED_EDGE('',*,*,#50,.T.);
#58=ORIENTED_EDGE('',*,*,#56,.T.);
#59=ORIENTED_EDGE('',*,*,#54,.T.);
#60=ORIENTED_EDGE('',*,*,#55,.T.);
#61=ORIENTED_EDGE('',*,*,#51,.T.);
#62=ORIENTED_EDGE('',*,*,#52,.T.);
#63=ORIENTED_EDGE('',*,*,#53,.T.);
#64=ORIENTED_EDGE('',*,*,#56,.F.);
#65=EDGE_LOOP('',(#57,#58,#59,#60));
#66=EDGE_LOOP('',(#61,#62,#63,#64));
#67=FACE_OUTER_BOUND('',#65,.T.);
#68=FACE_OUTER_BOUND('',#66,.T.);
#69=PLANE('',#16);
#70=ADVANCED_FACE('',(#67),#69,.T.);
#71=ADVANCED_FACE('',(#68),#69,.T.);
";

/// Datum `A` on the left square, through datum feature `#100`, and datum
/// `B` on the right one, through `#110`: the datums `#102` and `#112`.
pub(crate) const DATUMS: &str = "#100=DATUM_FEATURE('','',#13,.T.);
#101=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#100,#15,#70);
#102=DATUM('','',#13,.F.,'A');
#103=SHAPE_ASPECT_RELATIONSHIP('','',#100,#102);
#110=DATUM_FEATURE('','',#13,.T.);
#111=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#110,#15,#71);
#112=DATUM('','',#13,.F.,'B');
#113=SHAPE_ASPECT_RELATIONSHIP('','',#110,#112);
";

/// The exchange in `schema` holding [`SQUARES`] and `pmi`.
pub(crate) fn step(schema: &str, pmi: &str) -> String {
    format!(
        "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\n\
         FILE_NAME('','',(''),(''),'','','');\nFILE_SCHEMA(('{schema}'));\n\
         ENDSEC;\nDATA;\n{SQUARES}{pmi}ENDSEC;\nEND-ISO-10303-21;\n"
    )
}

/// The number [`backwards`] renumbers from: every instance stays below it.
const TOP: u64 = 1000;

/// `text` with every instance `#n` renumbered `#(TOP - n)` and the data
/// section listed backwards: the same exchange, every instance read in the
/// other order.
fn backwards(text: &str) -> String {
    let (head, rest) = text.split_once("DATA;\n").unwrap();
    let (data, tail) = rest.split_once("ENDSEC;\nEND-ISO").unwrap();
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
                assert!(id < TOP);
                out.push_str(&(TOP - id).to_string());
            }
        }
        out
    };
    let lines: Vec<String> = data.lines().rev().map(renumber).collect();
    format!("{head}DATA;\n{}\nENDSEC;\nEND-ISO{tail}", lines.join("\n"))
}

/// The number a copy of a file gives the instance the written one numbers.
type Numbering = fn(u64) -> u64;

/// The file as written and backwards, each with its [`Numbering`].
fn both(text: &str) -> Vec<(String, Numbering)> {
    vec![(text.to_owned(), |id| id), (backwards(text), |id| TOP - id)]
}

/// The node of the face the file numbers `id`.
pub(crate) fn face(import: &StepImport, id: u64) -> TShapeId {
    import
        .faces
        .iter()
        .find(|(at, _)| *at == id)
        .unwrap_or_else(|| panic!("#{id} reads as a face"))
        .1
        .node()
}

/// What `import`'s document reads back as once written and read again.
pub(crate) fn rewritten(import: &StepImport) -> (String, StepImport) {
    let text = ogeom_io::write_step(&import.document, T).unwrap();
    let again = ogeom_io::read_step(&text, T).unwrap();
    (text, again)
}

/// Each tolerance's name and its datum reference frame, labels and
/// modifiers.
fn frames(pmi: &Pmi) -> Vec<(String, Vec<String>)> {
    pmi.tolerances
        .iter()
        .map(|t| {
            let frame = t
                .datums
                .iter()
                .map(|d| format!("{}{:?}", d.label, d.modifiers))
                .collect();
            (t.name.clone(), frame)
        })
        .collect()
}

/// Whether a warning starts with `want`.
pub(crate) fn warned(import: &StepImport, want: &str) -> bool {
    import.report.warnings.iter().any(|w| w.starts_with(want))
}

/// A perpendicularity in AP214's form, its datums a SET of references
/// each stating its precedence: `B` at 2 listed before `A` at 1. The frame
/// is `A`, `B` whichever way the SET or the instances are listed, with a
/// reference listed twice, or with whole precedences written as reals, and
/// it is written and read back so. Two references at one precedence, or
/// one of two at a fraction, state no order, and the tolerance is left out
/// naming them.
#[test]
fn datum_references_take_the_precedence_they_state() {
    let tolerance = |set: &str, precedences: (&str, &str)| {
        format!(
            "#130=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.05),#3);
#131=SHAPE_ASPECT('','',#13,.T.);
#132=DATUM_REFERENCE({},#102);
#133=DATUM_REFERENCE({},#112);
#134=PERPENDICULARITY_TOLERANCE('perpendicular','',#130,#131,({set}));
#135=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#131,#15,#71);
",
            precedences.0, precedences.1
        )
    };
    let frame = |labels: [&str; 2]| {
        vec![(
            "perpendicular".to_owned(),
            labels.iter().map(|l| format!("{l}[]")).collect::<Vec<_>>(),
        )]
    };
    for (set, precedences, want) in [
        ("#133,#132", ("1", "2"), ["A", "B"]),
        ("#132,#133", ("1", "2"), ["A", "B"]),
        ("#133,#132,#133", ("1", "2"), ["A", "B"]),
        ("#133,#132", ("1.", "2."), ["A", "B"]),
        // Precedences far apart order the frame as consecutive ones do.
        ("#133,#132", ("7", "3"), ["B", "A"]),
    ] {
        let text = step(AP214, &format!("{DATUMS}{}", tolerance(set, precedences)));
        for (text, _) in both(&text) {
            let import = ogeom_io::read_step(&text, T).unwrap();
            assert_eq!(
                frames(import.document.pmi()),
                frame(want),
                "{set} {precedences:?}: {:?}",
                import.report.warnings
            );
            let (written, again) = rewritten(&import);
            assert_eq!(frames(again.document.pmi()), frame(want), "{written}");
        }
    }

    let refused = [
        (("1", "1"), "and #{high} both state precedence 1"),
        (
            ("1", "1.5"),
            "and #{high} are several, and #{133} states no whole-number precedence to order \
             them by",
        ),
    ];
    for (precedences, why) in refused {
        let text = step(
            AP214,
            &format!("{DATUMS}{}", tolerance("#133,#132", precedences)),
        );
        for (text, id) in both(&text) {
            let import = ogeom_io::read_step(&text, T).unwrap();
            assert!(import.document.pmi().tolerances.is_empty());
            let (low, high) = {
                let (a, b) = (id(132), id(133));
                (a.min(b), a.max(b))
            };
            let why = why
                .replace("{high}", &high.to_string())
                .replace("{133}", &id(133).to_string());
            let want = format!(
                "#{}: geometric tolerance 'perpendicular' is left out: its datum references \
                 #{low} {why}",
                id(134)
            );
            assert!(
                warned(&import, &want),
                "{want}\n{:?}",
                import.report.warnings
            );
        }
    }
}

/// A rectangle target whose width is listed before its length, both
/// named: the length is the size named `target length` whichever way the
/// SET or the instances are listed, and so after a write and a read. One
/// size named and the other not is the other size. Two sizes that differ
/// and are named neither way leave the target out naming them; two equal
/// ones are one rectangle either way round.
#[test]
fn a_rectangle_target_takes_its_sizes_by_their_names() {
    let target = |length: (&str, f64), width: (&str, f64), order: &str| {
        format!(
            "#140=PLACED_DATUM_TARGET_FEATURE('','rectangle',#13,.T.,'A1');
#141=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#140,#15,#70);
#142=SHAPE_ASPECT_RELATIONSHIP('','',#140,#102);
#143=PROPERTY_DEFINITION('','',#140);
#144=SHAPE_DEFINITION_REPRESENTATION(#143,#145);
#145=SHAPE_REPRESENTATION_WITH_PARAMETERS('A1',(#146,{order}),#7);
#146=AXIS2_PLACEMENT_3D('orientation',#24,#27,#28);
#147=MEASURE_REPRESENTATION_ITEM('{}',LENGTH_MEASURE({:?}),#3);
#148=(LENGTH_MEASURE_WITH_UNIT()MEASURE_REPRESENTATION_ITEM()MEASURE_WITH_UNIT(LENGTH_MEASURE({:?}),#3)REPRESENTATION_ITEM('{}'));
",
            length.0, length.1, width.1, width.0
        )
    };
    let rectangle = |length, width| DatumTargetKind::Rectangle { length, width };
    let kinds = |import: &StepImport| -> Vec<DatumTargetKind> {
        import
            .document
            .pmi()
            .targets
            .iter()
            .map(|t| t.kind)
            .collect()
    };
    for (length, width) in [
        (("target length", 6.0), ("target width", 2.0)),
        (("target length", 6.0), ("", 2.0)),
        (("", 6.0), ("target width", 2.0)),
        ((" Target  Length ", 6.0), ("target width ", 2.0)),
    ] {
        for order in ["#148,#147", "#147,#148"] {
            let text = step(AP242, &format!("{DATUMS}{}", target(length, width, order)));
            for (text, _) in both(&text) {
                let import = ogeom_io::read_step(&text, T).unwrap();
                assert_eq!(
                    kinds(&import),
                    [rectangle(6.0, 2.0)],
                    "{length:?} {width:?} {order}: {:?}",
                    import.report.warnings
                );
                let (written, again) = rewritten(&import);
                assert_eq!(kinds(&again), [rectangle(6.0, 2.0)], "{written}");
            }
        }
    }

    for (length, width) in [
        (("", 6.0), ("", 2.0)),
        (("target width", 6.0), ("target width", 2.0)),
        (("depth", 6.0), ("target width", 2.0)),
    ] {
        let text = step(
            AP242,
            &format!("{DATUMS}{}", target(length, width, "#147,#148")),
        );
        for (text, id) in both(&text) {
            let import = ogeom_io::read_step(&text, T).unwrap();
            assert!(kinds(&import).is_empty(), "{length:?} {width:?}");
            let want = format!(
                "#{}: a datum target is left out: it is a rectangle target whose sizes are not \
                 named 'target length' and 'target width'",
                id(140)
            );
            assert!(
                warned(&import, &want),
                "{want}\n{:?}",
                import.report.warnings
            );
        }
    }

    let text = step(
        AP242,
        &format!("{DATUMS}{}", target(("", 4.0), ("", 4.0), "#147,#148")),
    );
    for (text, _) in both(&text) {
        let import = ogeom_io::read_step(&text, T).unwrap();
        assert_eq!(kinds(&import), [rectangle(4.0, 4.0)]);
        let (written, again) = rewritten(&import);
        assert_eq!(kinds(&again), [rectangle(4.0, 4.0)], "{written}");
    }
}

/// A datum system whose one compartment is the common datum `A-B`: read
/// as `A-B` where its elements state no modifiers, and left out naming
/// the element where one does, the document holding a common datum's
/// modifiers for the whole of it and not for each member.
#[test]
fn a_common_datum_whose_members_state_modifiers_is_left_out() {
    let system = |modifiers: &str| {
        format!(
            "#150=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.1),#3);
#151=SHAPE_ASPECT('','',#13,.T.);
#152=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#151,#15,#71);
#153=DATUM_REFERENCE_ELEMENT('','',#13,.F.,#102,{modifiers});
#154=DATUM_REFERENCE_ELEMENT('','',#13,.F.,#112,$);
#155=DATUM_REFERENCE_COMPARTMENT('','',#13,.F.,COMMON_DATUM_LIST((#153,#154)),$);
#156=DATUM_SYSTEM('','',#13,.F.,(#155));
#157=(GEOMETRIC_TOLERANCE('parallel','',#150,#151)GEOMETRIC_TOLERANCE_WITH_DATUM_REFERENCE((#156))PARALLELISM_TOLERANCE());
"
        )
    };
    for bare in ["$", "()"] {
        let text = step(AP242, &format!("{DATUMS}{}", system(bare)));
        for (text, _) in both(&text) {
            let import = ogeom_io::read_step(&text, T).unwrap();
            let want = vec![("parallel".to_owned(), vec!["A-B[]".to_owned()])];
            assert_eq!(
                frames(import.document.pmi()),
                want,
                "{:?}",
                import.report.warnings
            );
            let (written, again) = rewritten(&import);
            assert_eq!(frames(again.document.pmi()), want, "{written}");
        }
    }

    let text = step(
        AP242,
        &format!(
            "{DATUMS}{}",
            system("(SIMPLE_DATUM_REFERENCE_MODIFIER(.MAXIMUM_MATERIAL_REQUIREMENT.))")
        ),
    );
    for (text, id) in both(&text) {
        let import = ogeom_io::read_step(&text, T).unwrap();
        assert!(import.document.pmi().tolerances.is_empty());
        let want = format!(
            "#{}: geometric tolerance 'parallel' is left out: its common datum element #{} \
             states modifiers of its own, which the document holds no form of",
            id(157),
            id(153)
        );
        assert!(
            warned(&import, &want),
            "{want}\n{:?}",
            import.report.warnings
        );
    }
}

/// Datum `A`'s feature is the left square and its target `A1` the right
/// one, both related to the one datum, and a flatness controls the datum
/// feature itself. Each keeps its own face: the datum and the flatness
/// the left square, the target the right, as the file and the written
/// copy say.
#[test]
fn a_datum_feature_and_its_target_keep_their_own_faces() {
    let pmi = "#100=DATUM_FEATURE('','',#13,.T.);
#101=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#100,#15,#70);
#102=DATUM('','',#13,.F.,'A');
#103=SHAPE_ASPECT_RELATIONSHIP('','',#100,#102);
#140=PLACED_DATUM_TARGET_FEATURE('','point',#13,.T.,'A1');
#141=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#140,#15,#71);
#142=SHAPE_ASPECT_RELATIONSHIP('','',#140,#102);
#143=PROPERTY_DEFINITION('','',#140);
#144=SHAPE_DEFINITION_REPRESENTATION(#143,#145);
#145=SHAPE_REPRESENTATION_WITH_PARAMETERS('A1',(#146),#7);
#146=AXIS2_PLACEMENT_3D('orientation',#22,#27,#28);
#160=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.02),#3);
#161=FLATNESS_TOLERANCE('flat','',#160,#100);
";
    for schema in [AP214, AP242] {
        for (text, id) in both(&step(schema, pmi)) {
            let import = ogeom_io::read_step(&text, T).unwrap();
            let (left, right) = (face(&import, id(70)), face(&import, id(71)));
            let read = import.document.pmi();
            assert_eq!(read.datums.len(), 1, "{:?}", import.report.warnings);
            assert_eq!(read.datums[0].items, [left]);
            assert_eq!(read.tolerances[0].items, [left]);
            assert_eq!(read.targets.len(), 1);
            assert_eq!(read.targets[0].items, [right]);

            let (written, again) = rewritten(&import);
            let back = again.document.pmi();
            let items = |nodes: &[TShapeId]| -> Vec<u64> {
                nodes
                    .iter()
                    .map(|n| again.faces.iter().find(|(_, f)| f.node() == *n).unwrap().0)
                    .collect()
            };
            // The written copy numbers its faces afresh: the left square is
            // the one the datum names, and it is not the target's.
            let datum = items(&back.datums[0].items);
            assert_eq!(datum.len(), 1, "{written}");
            assert_eq!(items(&back.tolerances[0].items), datum, "{written}");
            let target = items(&back.targets[0].items);
            assert_eq!(target.len(), 1, "{written}");
            assert_ne!(target, datum, "{written}");
        }
    }
}

/// A target identified `1` alone, as AP242 numbers a target, related to
/// datum `A`: target 1 of `A`, on its own face, written back and read
/// again as the same. Identified `A1`, it reads the same.
#[test]
fn a_target_numbered_alone_is_its_datum_s() {
    let pmi = |identifier: &str| {
        format!(
            "#140=PLACED_DATUM_TARGET_FEATURE('','circle',#13,.T.,'{identifier}');
#141=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#140,#15,#71);
#142=SHAPE_ASPECT_RELATIONSHIP('','',#140,#102);
#143=PROPERTY_DEFINITION('','',#140);
#144=SHAPE_DEFINITION_REPRESENTATION(#143,#145);
#145=SHAPE_REPRESENTATION_WITH_PARAMETERS('',(#146,#147),#7);
#146=AXIS2_PLACEMENT_3D('orientation',#22,#27,#28);
#147=MEASURE_REPRESENTATION_ITEM('target diameter',LENGTH_MEASURE(3.),#3);
"
        )
    };
    let row = |pmi: &Pmi| -> Vec<(String, u32, DatumTargetKind, usize)> {
        pmi.targets
            .iter()
            .map(|t| (t.datum.clone(), t.index, t.kind, t.items.len()))
            .collect()
    };
    let want = vec![(
        "A".to_owned(),
        1,
        DatumTargetKind::Circle { diameter: 3.0 },
        1,
    )];
    for identifier in ["1", "A1"] {
        let text = step(AP242, &format!("{DATUMS}{}", pmi(identifier)));
        for (text, id) in both(&text) {
            let import = ogeom_io::read_step(&text, T).unwrap();
            let read = import.document.pmi();
            assert_eq!(row(read), want, "{:?}", import.report.warnings);
            assert_eq!(read.targets[0].items, [face(&import, id(71))]);
            let labels: Vec<&str> = read.datums.iter().map(|d| d.label.as_str()).collect();
            assert_eq!(labels.len(), 2);
            assert!(labels.contains(&"A") && labels.contains(&"B"), "{labels:?}");
            let (written, again) = rewritten(&import);
            assert_eq!(row(again.document.pmi()), want, "{written}");
        }
    }
}

/// An exchange read in AP242 holding nothing only AP242 states is written
/// back in AP242, and one read in AP214 in AP214, a datum and a flatness
/// in each.
#[test]
fn an_exchange_is_written_back_in_the_schema_it_was_read_in() {
    let pmi = format!(
        "{DATUMS}#160=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.02),#3);
#161=FLATNESS_TOLERANCE('flat','',#160,#100);
"
    );
    for (schema, name) in [
        (AP242, "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF"),
        (AP214, "AUTOMOTIVE_DESIGN"),
    ] {
        for (text, _) in both(&step(schema, &pmi)) {
            let import = ogeom_io::read_step(&text, T).unwrap();
            assert_eq!(import.document.step_schema(), Some(name));
            let (written, again) = rewritten(&import);
            let header = written
                .lines()
                .find(|l| l.starts_with("FILE_SCHEMA"))
                .unwrap();
            assert!(
                header.starts_with(&format!("FILE_SCHEMA(('{name} {{")),
                "{header}"
            );
            assert_eq!(again.document.step_schema(), Some(name));
            assert_eq!(again.document.pmi().tolerances.len(), 1);
        }
    }
}

/// The x of the centre of the face `node` of `import`: 5 for the left
/// square, 15 for the right.
fn centre_x(import: &StepImport, node: TShapeId) -> f64 {
    let shape = &import
        .faces
        .iter()
        .find(|(_, f)| f.node() == node)
        .expect("a face read")
        .1;
    ogeom_algo::surface_properties(
        import.document.model(),
        shape,
        ogeom_mesh::Deflection::default(),
        T,
    )
    .unwrap()
    .centre
    .x
}

/// Datum `A` established by its target alone, with no datum feature: an
/// AP242 placed target, or an AP214 datum target, its own usage on the
/// right square. The datum is on that square, and so after a write and a
/// read; in AP242 the target is on it too.
#[test]
fn a_datum_established_by_its_targets_alone_is_on_their_faces() {
    let placed = "#102=DATUM('','',#13,.F.,'A');
#140=PLACED_DATUM_TARGET_FEATURE('','point',#13,.T.,'A1');
#141=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#140,#15,#71);
#142=SHAPE_ASPECT_RELATIONSHIP('','',#140,#102);
#143=PROPERTY_DEFINITION('','',#140);
#144=SHAPE_DEFINITION_REPRESENTATION(#143,#145);
#145=SHAPE_REPRESENTATION_WITH_PARAMETERS('A1',(#146),#7);
#146=AXIS2_PLACEMENT_3D('orientation',#22,#27,#28);
";
    let plain = "#102=DATUM('','',#13,.F.,'A');
#140=DATUM_TARGET('','point',#13,.T.,'A1');
#141=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#140,#15,#71);
#142=SHAPE_ASPECT_RELATIONSHIP('','',#140,#102);
";
    for (schema, pmi, targets) in [(AP242, placed, 1), (AP214, plain, 0)] {
        for (text, id) in both(&step(schema, pmi)) {
            let import = ogeom_io::read_step(&text, T).unwrap();
            let right = face(&import, id(71));
            let read = import.document.pmi();
            assert_eq!(read.datums.len(), 1, "{:?}", import.report.warnings);
            assert_eq!(read.datums[0].items, [right]);
            assert_eq!(read.targets.len(), targets);
            if targets == 1 {
                assert_eq!(read.targets[0].items, [right]);
            }

            let (written, again) = rewritten(&import);
            let back = again.document.pmi();
            assert_eq!(back.datums[0].items.len(), 1, "{written}");
            let x = centre_x(&again, back.datums[0].items[0]);
            assert!((x - 15.0).abs() < 1e-9, "{x}\n{written}");
            assert_eq!(back.targets.len(), targets, "{written}");
        }
    }
}

/// A datum whose own usage names the left square, and a flatness on its
/// datum feature, which names no face: the flatness and the datum are on
/// the left square, the walk reading the datum's own faces where it
/// reaches it.
#[test]
fn a_datum_s_own_faces_are_read_where_the_walk_reaches_it() {
    let pmi = "#100=DATUM_FEATURE('','',#13,.T.);
#102=DATUM('','',#13,.F.,'A');
#103=SHAPE_ASPECT_RELATIONSHIP('','',#100,#102);
#104=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#102,#15,#70);
#160=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.02),#3);
#161=FLATNESS_TOLERANCE('flat','',#160,#100);
";
    for (text, id) in both(&step(AP242, pmi)) {
        let import = ogeom_io::read_step(&text, T).unwrap();
        let left = face(&import, id(70));
        let read = import.document.pmi();
        assert_eq!(read.datums[0].items, [left], "{:?}", import.report.warnings);
        assert_eq!(read.tolerances[0].items, [left]);
        let (written, again) = rewritten(&import);
        let back = again.document.pmi();
        assert_eq!(back.tolerances[0].items.len(), 1, "{written}");
        let x = centre_x(&again, back.tolerances[0].items[0]);
        assert!((x - 5.0).abs() < 1e-9, "{x}\n{written}");
    }
}

/// A datum system compartment stating a modifier word no simple datum
/// reference modifier is, typed or bare, or a modifier sized at no
/// positive length, in a datum system or named directly: the tolerance
/// is left out naming the compartment or the modifier, where it was read
/// and the document then failed to write. A modifier the schema has
/// reads, and is written and read back.
#[test]
fn a_datum_modifier_the_schema_lacks_is_left_out() {
    let tolerance = |modifiers: &str, set: &str| {
        format!(
            "#150=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.1),#3);
#151=SHAPE_ASPECT('','',#13,.T.);
#152=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#151,#15,#71);
#153=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(-1.),#3);
#154=DATUM_REFERENCE_MODIFIER_WITH_VALUE(.DISTANCE.,#153);
#155=DATUM_REFERENCE_COMPARTMENT('','',#13,.F.,#102,{modifiers});
#156=DATUM_SYSTEM('','',#13,.F.,(#155));
#157=(GEOMETRIC_TOLERANCE('parallel','',#150,#151)GEOMETRIC_TOLERANCE_WITH_DATUM_REFERENCE(({set}))PARALLELISM_TOLERANCE());
"
        )
    };
    for set in ["#156", "#155"] {
        for modifiers in [
            "(SIMPLE_DATUM_REFERENCE_MODIFIER(.FREE_STATE.))",
            "(.FREE_STATE.)",
        ] {
            let text = step(AP242, &format!("{DATUMS}{}", tolerance(modifiers, set)));
            for (text, _) in both(&text) {
                let import = ogeom_io::read_step(&text, T).unwrap();
                let want = vec![(
                    "parallel".to_owned(),
                    vec!["A[Simple(\"free_state\")]".to_owned()],
                )];
                assert_eq!(
                    frames(import.document.pmi()),
                    want,
                    "{:?}",
                    import.report.warnings
                );
                let (written, again) = rewritten(&import);
                assert_eq!(frames(again.document.pmi()), want, "{written}");
            }
        }
        for (modifiers, why) in [
            (
                "(SIMPLE_DATUM_REFERENCE_MODIFIER(.FOO.))",
                "its datum compartment #{155} states the modifier .FOO., which no simple datum \
                 reference modifier is",
            ),
            (
                "(.FOO.)",
                "its datum compartment #{155} states the modifier .FOO., which no simple datum \
                 reference modifier is",
            ),
            (
                "(#154)",
                "its datum modifier #{154} has the value #{153}, which is no positive length",
            ),
        ] {
            let text = step(AP242, &format!("{DATUMS}{}", tolerance(modifiers, set)));
            for (text, id) in both(&text) {
                let import = ogeom_io::read_step(&text, T).unwrap();
                assert!(import.document.pmi().tolerances.is_empty(), "{modifiers}");
                let why = why
                    .replace("{155}", &id(155).to_string())
                    .replace("{154}", &id(154).to_string())
                    .replace("{153}", &id(153).to_string());
                let want = format!(
                    "#{}: geometric tolerance 'parallel' is left out: {why}",
                    id(157)
                );
                assert!(
                    warned(&import, &want),
                    "{want}\n{:?}",
                    import.report.warnings
                );
                ogeom_io::write_step(&import.document, T).unwrap();
            }
        }
    }
}
