//! Measures read from hand-written AP242 text, in every form the schema
//! allows, in the unit each names: tolerance magnitudes, dimension values
//! and their plus-minus bounds, angular dimensions, datum target sizes and
//! datum modifier values. A length is the literal times 25.4 for an inch,
//! times 304.8 for a foot of twelve inches; an angle the literal times
//! pi/180 for a degree; a ratio or a count the literal itself. A measure
//! that does not read leaves its annotation out with a warning naming it.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_core::Tolerances;
use ogeom_doc::{DatumModifier, DatumModifierKind, DatumTargetKind, Pmi};

const T: Tolerances = Tolerances::millimetres();
const INCH: f64 = 25.4;
const DEGREE: f64 = 0.017_453_292_519_943_295;

/// A cone walked to its apex, the placement `#4` at the origin with the
/// world's axes; its semi-angle is `angle` in the units of its context.
fn cone(angle: &str) -> String {
    format!(
        "#1=CARTESIAN_POINT('',(0.,0.,0.));
#2=DIRECTION('',(0.,0.,1.));
#3=DIRECTION('',(1.,0.,0.));
#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);
#5=CONICAL_SURFACE('',#4,1.,{angle});
#6=PLANE('',#4);
#7=CARTESIAN_POINT('',(0.,0.,-1.));
#8=CARTESIAN_POINT('',(1.,0.,0.));
#9=VERTEX_POINT('',#7);
#10=VERTEX_POINT('',#8);
#11=DIRECTION('',(0.7071067811865476,0.,0.7071067811865476));
#12=VECTOR('',#11,1.);
#13=LINE('',#7,#12);
#14=CIRCLE('',#4,1.);
#15=EDGE_CURVE('',#9,#10,#13,.T.);
#16=EDGE_CURVE('',#10,#10,#14,.T.);
#17=ORIENTED_EDGE('',*,*,#15,.T.);
#18=ORIENTED_EDGE('',*,*,#16,.T.);
#19=ORIENTED_EDGE('',*,*,#15,.F.);
#20=EDGE_LOOP('',(#17,#18,#19));
#21=FACE_OUTER_BOUND('',#20,.T.);
#22=ADVANCED_FACE('',(#21),#5,.F.);
#23=ORIENTED_EDGE('',*,*,#16,.F.);
#24=EDGE_LOOP('',(#23));
#25=FACE_OUTER_BOUND('',#24,.T.);
#26=ADVANCED_FACE('',(#25),#6,.T.);
#27=CLOSED_SHELL('',(#22,#26));
#28=MANIFOLD_SOLID_BREP('',#27);
"
    )
}

/// The units and contexts: `#91` the millimetre, `#92` the radian, `#96`
/// the inch, `#86` the degree; context `#90` in millimetres and radians,
/// `#95` in inches and radians, `#85` in millimetres and degrees.
const UNITS: &str = "#85=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#91,#86))REPRESENTATION_CONTEXT('',''));
#86=(CONVERSION_BASED_UNIT('DEGREE',#87)NAMED_UNIT(#88)PLANE_ANGLE_UNIT());
#87=PLANE_ANGLE_MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(0.017453292519943295),#92);
#88=DIMENSIONAL_EXPONENTS(0.,0.,0.,0.,0.,0.,0.);
#90=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#91,#92))REPRESENTATION_CONTEXT('',''));
#91=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));
#92=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));
#93=(NAMED_UNIT(#88)RATIO_UNIT());
#95=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#96,#92))REPRESENTATION_CONTEXT('',''));
#96=(CONVERSION_BASED_UNIT('INCH',#98)LENGTH_UNIT()NAMED_UNIT(#97));
#97=DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.);
#98=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#91);
";

/// The file holding a cone of semi-angle `angle`, its representation `#80`
/// in `context`, [`UNITS`] and `body`.
fn step(angle: &str, context: &str, body: &str) -> String {
    format!(
        "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\n\
         FILE_NAME('','',(''),(''),'','','');\n\
         FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF {{ 1 0 10303 442 1 1 4 }}'));\n\
         ENDSEC;\nDATA;\n{}{UNITS}\
         #80=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#4,#28),{context});\n{body}ENDSEC;\n\
         END-ISO-10303-21;\n",
        cone(angle)
    )
}

/// Whether `got` is `want`, to the rounding of a product or two.
fn near(got: f64, want: f64) -> bool {
    (got - want).abs() <= 1e-12 * want.abs().max(1.0)
}

/// Every form a measure of `value` in unit `unit` may be written in, as
/// instance `id`: a length, or an angle where `angle`. Each with its name.
fn forms(id: u64, value: f64, unit: &str, angle: bool) -> Vec<(&'static str, String)> {
    let (measure, subtype) = if angle {
        ("PLANE_ANGLE_MEASURE", "PLANE_ANGLE_MEASURE_WITH_UNIT")
    } else {
        ("LENGTH_MEASURE", "LENGTH_MEASURE_WITH_UNIT")
    };
    let v = format!("{value:?}");
    let typed = format!("{measure}({v})");
    // A complex instance lists its parts in alphabetical order.
    let complex = |inner: &str, with_subtype: bool| {
        let mut parts = vec![
            "MEASURE_REPRESENTATION_ITEM()".to_owned(),
            format!("MEASURE_WITH_UNIT({inner},{unit})"),
            "REPRESENTATION_ITEM('')".to_owned(),
        ];
        if with_subtype {
            parts.push(format!("{subtype}()"));
        }
        parts.sort();
        format!("#{id}=({});\n", parts.concat())
    };
    let positive = if value > 0.0 {
        format!("POSITIVE_{measure}({v})")
    } else {
        typed.clone()
    };
    vec![
        ("complex item", complex(&typed, true)),
        ("complex item, bare", complex(&v, true)),
        ("complex general item", complex(&typed, false)),
        ("subtype", format!("#{id}={subtype}({typed},{unit});\n")),
        ("subtype, bare", format!("#{id}={subtype}({v},{unit});\n")),
        (
            "subtype, positive",
            format!("#{id}={subtype}({positive},{unit});\n"),
        ),
        (
            "general",
            format!("#{id}=MEASURE_WITH_UNIT({typed},{unit});\n"),
        ),
        (
            "general, bare",
            format!("#{id}=MEASURE_WITH_UNIT({v},{unit});\n"),
        ),
        (
            "simple item",
            format!("#{id}=MEASURE_REPRESENTATION_ITEM('',{typed},{unit});\n"),
        ),
        (
            "simple item, bare",
            format!("#{id}=MEASURE_REPRESENTATION_ITEM('',{v},{unit});\n"),
        ),
    ]
}

/// The annotations every measure test reads, in context `context`, each
/// measure written in form `form` of [`forms`], its lengths in `length`
/// and its angles in `angle`:
///
/// - `#302`, flatness `t` of magnitude 0.05;
/// - `#313`, size `d` of 10, bounded by -0.1 and 0.2;
/// - `#323`, angular size `a` of 1.5, bounded by -0.02 and 0.01;
/// - `#401`, datum target `A1`, a circle of diameter 5;
/// - `#436`, perpendicularity `p` of magnitude 0.1 to datum `A` at a
///   distance of 2.
fn annotations(form: usize, length: &str, angle: &str, context: &str) -> String {
    let m = |id: u64, value: f64, is_angle: bool| {
        let unit = if is_angle { angle } else { length };
        forms(id, value, unit, is_angle).swap_remove(form).1
    };
    [
        "#300=SHAPE_ASPECT('','',$,.T.);\n".to_owned(),
        m(301, 0.05, false),
        "#302=FLATNESS_TOLERANCE('t','',#301,#300);\n".to_owned(),
        "#310=DIMENSIONAL_SIZE(#300,'d');\n".to_owned(),
        m(311, 10.0, false),
        format!("#312=SHAPE_DIMENSION_REPRESENTATION('',(#311),{context});\n"),
        "#313=DIMENSIONAL_CHARACTERISTIC_REPRESENTATION(#310,#312);\n".to_owned(),
        m(314, -0.1, false),
        m(315, 0.2, false),
        "#316=TOLERANCE_VALUE(#314,#315);\n#317=PLUS_MINUS_TOLERANCE(#316,#310);\n".to_owned(),
        "#320=ANGULAR_SIZE(#300,'a',.EQUAL.);\n".to_owned(),
        m(321, 1.5, true),
        format!("#322=SHAPE_DIMENSION_REPRESENTATION('',(#321),{context});\n"),
        "#323=DIMENSIONAL_CHARACTERISTIC_REPRESENTATION(#320,#322);\n".to_owned(),
        m(324, -0.02, true),
        m(325, 0.01, true),
        "#326=TOLERANCE_VALUE(#324,#325);\n#327=PLUS_MINUS_TOLERANCE(#326,#320);\n".to_owned(),
        "#400=PRODUCT_DEFINITION_SHAPE('','',$);\n\
         #401=PLACED_DATUM_TARGET_FEATURE('','circle',#400,.T.,'A1');\n\
         #402=PROPERTY_DEFINITION('','',#401);\n\
         #403=CARTESIAN_POINT('',(0.,0.,0.));\n\
         #404=AXIS2_PLACEMENT_3D('orientation',#403,#2,#3);\n"
            .to_owned(),
        m(405, 5.0, false),
        format!("#406=SHAPE_REPRESENTATION_WITH_PARAMETERS('A1',(#404,#405),{context});\n"),
        "#407=SHAPE_DEFINITION_REPRESENTATION(#402,#406);\n".to_owned(),
        "#430=DATUM('','',#400,.F.,'A');\n\
         #431=DATUM_REFERENCE_MODIFIER_WITH_VALUE(.DISTANCE.,#432);\n"
            .to_owned(),
        m(432, 2.0, false),
        "#433=DATUM_REFERENCE_COMPARTMENT('',$,#400,.F.,#430,(#431));\n\
         #434=DATUM_SYSTEM('',$,#400,.F.,(#433));\n"
            .to_owned(),
        m(435, 0.1, false),
        "#436=PERPENDICULARITY_TOLERANCE('p','',#435,#300,(#434));\n".to_owned(),
    ]
    .concat()
}

/// Whether `pmi` states [`annotations`] at `length` millimetres per length
/// unit and `angle` radians per angle unit; why not where it does not.
fn states(pmi: &Pmi, length: f64, angle: f64) -> Result<(), String> {
    let tolerances: Vec<(&str, f64)> = pmi
        .tolerances
        .iter()
        .map(|t| (t.name.as_str(), t.magnitude))
        .collect();
    let want = [("t", 0.05 * length), ("p", 0.1 * length)];
    if tolerances.len() != 2
        || !tolerances
            .iter()
            .zip(want)
            .all(|(g, w)| g.0 == w.0 && near(g.1, w.1))
    {
        return Err(format!("tolerances {tolerances:?}, where {want:?}"));
    }
    let modifiers = &pmi.tolerances[1].datums;
    let distance = match modifiers.as_slice() {
        [reference] if reference.label == "A" => match reference.modifiers.as_slice() {
            [
                DatumModifier::WithValue {
                    kind: DatumModifierKind::Distance,
                    value,
                },
            ] => *value,
            _ => return Err(format!("datum reference {reference:?}")),
        },
        _ => return Err(format!("datums {modifiers:?}")),
    };
    if !near(distance, 2.0 * length) {
        return Err(format!("modifier value {distance}, where {}", 2.0 * length));
    }
    let dimensions: Vec<&ogeom_doc::Dimension> = pmi
        .dimensions
        .iter()
        .filter(|d| d.name == "d" || d.name == "a")
        .collect();
    let want = [
        ("d", 10.0 * length, -0.1 * length, 0.2 * length, "Length"),
        ("a", 1.5 * angle, -0.02 * angle, 0.01 * angle, "Angle"),
    ];
    let reads = dimensions.len() == 2
        && dimensions.iter().zip(want).all(|(g, w)| {
            g.name == w.0
                && g.values.len() == 1
                && near(g.values[0], w.1)
                && g.minus.is_some_and(|v| near(v, w.2))
                && g.plus.is_some_and(|v| near(v, w.3))
                && format!("{:?}", g.kind) == w.4
        });
    if !reads {
        return Err(format!("dimensions {dimensions:?}, where {want:?}"));
    }
    match pmi.targets.as_slice() {
        [target] => match target.kind {
            DatumTargetKind::Circle { diameter } if near(diameter, 5.0 * length) => Ok(()),
            kind => Err(format!(
                "target {kind:?}, where a circle of {}",
                5.0 * length
            )),
        },
        targets => Err(format!("targets {targets:?}")),
    }
}

/// Every form of every measure reads in the unit it names: in a file all in
/// millimetres and radians, one all in inches and radians, and one whose
/// shape is in inches beside a representation in millimetres and degrees,
/// its measures in millimetres and degrees or in inches and degrees.
#[test]
fn every_measure_form_reads_in_the_unit_it_names() {
    let mixed = "#81=SHAPE_REPRESENTATION('',(#4),#85);\n";
    let files = [
        ("millimetres", "#90", "", "#91", "#92", 1.0, 1.0),
        ("inches", "#95", "", "#96", "#92", INCH, 1.0),
        (
            "mixed, in millimetres",
            "#95",
            mixed,
            "#91",
            "#86",
            1.0,
            DEGREE,
        ),
        ("mixed, in inches", "#95", mixed, "#96", "#86", INCH, DEGREE),
    ];
    let mut wrong = Vec::new();
    for (file, context, extra, length, angle, length_scale, angle_scale) in files {
        for (form, (name, _)) in forms(0, 1.0, "", false).into_iter().enumerate() {
            let body = format!("{extra}{}", annotations(form, length, angle, context));
            let import =
                ogeom_io::read_step(&step("0.7853981633974483", context, &body), T).unwrap();
            if let Err(why) = states(import.document.pmi(), length_scale, angle_scale) {
                wrong.push(format!(
                    "{file}, {name}: {why}\n  {:?}",
                    import.report.warnings
                ));
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// A foot stated as twelve inches, each stated as 25.4 millimetres, is
/// 304.8 millimetres: a tolerance of 0.05 feet is 15.24, and a cone of
/// radius 1 in a context in feet is 304.8 wide in every direction, the
/// file's scale 304.8.
#[test]
fn a_foot_stated_in_inches_is_304_8_millimetres() {
    let body = "#60=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#61,#92))REPRESENTATION_CONTEXT('',''));
#61=(CONVERSION_BASED_UNIT('FOOT',#62)LENGTH_UNIT()NAMED_UNIT(#97));
#62=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(12.),#96);
#300=SHAPE_ASPECT('','',$,.T.);
#301=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.05),#61);
#302=FLATNESS_TOLERANCE('t','',#301,#300);
";
    let import = ogeom_io::read_step(&step("0.7853981633974483", "#60", body), T).unwrap();
    let magnitudes: Vec<f64> = import
        .document
        .pmi()
        .tolerances
        .iter()
        .map(|t| t.magnitude)
        .collect();
    assert!(
        magnitudes.len() == 1 && near(magnitudes[0], 15.24),
        "{magnitudes:?} {:?}",
        import.report.warnings
    );
    assert!(
        near(import.report.scale_mm, 304.8),
        "{}",
        import.report.scale_mm
    );
    let bounds = ogeom_algo::tight_bounds(import.document.model(), &import.solids[0], T).unwrap();
    let size = bounds.size();
    assert!(near(size.x, 2.0 * 304.8) && near(size.z, 304.8), "{size:?}");
}

/// A degree stated as ten ninths of a grad, a grad as pi/200 radians, is
/// pi/180 radians: an angular size of 90 degrees is pi/2, and a cone whose
/// semi-angle is 45 in a context in such degrees reads as the cone its
/// edges bound, with no warning.
#[test]
fn a_degree_stated_through_a_grad_is_pi_over_180() {
    let body = "#60=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#91,#61))REPRESENTATION_CONTEXT('',''));
#61=(CONVERSION_BASED_UNIT('DEGREE',#62)NAMED_UNIT(#88)PLANE_ANGLE_UNIT());
#62=PLANE_ANGLE_MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(1.1111111111111112),#63);
#63=(CONVERSION_BASED_UNIT('GRAD',#64)NAMED_UNIT(#88)PLANE_ANGLE_UNIT());
#64=PLANE_ANGLE_MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(0.015707963267948967),#92);
#300=SHAPE_ASPECT('','',$,.T.);
#320=ANGULAR_SIZE(#300,'a',.EQUAL.);
#321=(MEASURE_REPRESENTATION_ITEM()MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(90.),#61)PLANE_ANGLE_MEASURE_WITH_UNIT()REPRESENTATION_ITEM(''));
#322=SHAPE_DIMENSION_REPRESENTATION('',(#321),#60);
#323=DIMENSIONAL_CHARACTERISTIC_REPRESENTATION(#320,#322);
";
    let import = ogeom_io::read_step(&step("45.", "#60", body), T).unwrap();
    assert!(
        import.report.warnings.is_empty(),
        "{:?}",
        import.report.warnings
    );
    assert_eq!(import.solids.len(), 1);
    let values: Vec<f64> = import
        .document
        .pmi()
        .dimensions
        .iter()
        .flat_map(|d| d.values.clone())
        .collect();
    assert!(
        values.len() == 1 && near(values[0], core::f64::consts::FRAC_PI_2),
        "{values:?}"
    );
}

/// A unit converted from itself, two units each converted from the other,
/// or a chain of twenty conversions does not resolve: a tolerance in one is
/// left out with a warning naming the chain, and a shape in one refuses the
/// file, naming its context and the unit.
#[test]
fn a_unit_converted_in_a_circle_or_too_deep_does_not_resolve() {
    let mut chain = String::new();
    for i in 0..20u64 {
        let base = if i == 19 {
            "#91".to_owned()
        } else {
            format!("#{}", 702 + 2 * i)
        };
        chain.push_str(&format!(
            "#{}=(CONVERSION_BASED_UNIT('U{i}',#{})LENGTH_UNIT()NAMED_UNIT(#97));\n\
             #{}=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(2.),{base});\n",
            700 + 2 * i,
            701 + 2 * i,
            701 + 2 * i,
        ));
    }
    let units = format!(
        "#60=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#61,#92))REPRESENTATION_CONTEXT('',''));
#61=(CONVERSION_BASED_UNIT('SELF',#62)LENGTH_UNIT()NAMED_UNIT(#97));
#62=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(2.),#61);
#63=(CONVERSION_BASED_UNIT('ONE',#64)LENGTH_UNIT()NAMED_UNIT(#97));
#64=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(2.),#65);
#65=(CONVERSION_BASED_UNIT('OTHER',#66)LENGTH_UNIT()NAMED_UNIT(#97));
#66=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(3.),#63);
#300=SHAPE_ASPECT('','',$,.T.);
{chain}"
    );
    let cases = [
        (
            "#61",
            "#61 is converted from #61: #61 is converted from itself".to_owned(),
        ),
        (
            "#63",
            "#63 is converted from #65: #65 is converted from #63: #63 is converted from itself"
                .to_owned(),
        ),
        ("#700", {
            let mut why = String::new();
            for i in 0..16u64 {
                why.push_str(&format!(
                    "#{} is converted from #{}: ",
                    700 + 2 * i,
                    702 + 2 * i
                ));
            }
            why.push_str("#732 is converted through more than 16 units");
            why
        }),
    ];
    for (unit, why) in &cases {
        let body = format!(
            "{units}#301=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.05),{unit});\n\
             #302=FLATNESS_TOLERANCE('t','',#301,#300);\n"
        );
        let import = ogeom_io::read_step(&step("0.7853981633974483", "#90", &body), T).unwrap();
        assert!(import.document.pmi().tolerances.is_empty(), "{unit}");
        let expected = format!(
            "#302: geometric tolerance 't' is left out: its magnitude #301 names {unit}, which \
             does not resolve: {why}"
        );
        assert!(
            import.report.warnings.contains(&expected),
            "{expected}\n{:?}",
            import.report.warnings
        );
    }
    let refused = ogeom_io::read_step(&step("0.7853981633974483", "#60", &units), T).unwrap_err();
    assert!(
        refused
            .to_string()
            .contains("#60: its length unit #61 does not resolve: #61 is converted from #61"),
        "{refused}"
    );
}

/// Every SI prefix scales: a cone in a context in centimetres is 20 wide
/// and the file's scale is 10; an angular size of 1500 milliradians is 1.5.
/// A prefix the standard does not define refuses a shape in it by name.
#[test]
fn an_si_prefix_scales_lengths_and_angles() {
    let body = "#60=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#61,#92))REPRESENTATION_CONTEXT('',''));
#61=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.CENTI.,.METRE.));
#62=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT(.MILLI.,.RADIAN.));
#300=SHAPE_ASPECT('','',$,.T.);
#320=ANGULAR_SIZE(#300,'a',.EQUAL.);
#321=MEASURE_REPRESENTATION_ITEM('',PLANE_ANGLE_MEASURE(1500.),#62);
#322=SHAPE_DIMENSION_REPRESENTATION('',(#321),#60);
#323=DIMENSIONAL_CHARACTERISTIC_REPRESENTATION(#320,#322);
";
    let import = ogeom_io::read_step(&step("0.7853981633974483", "#60", body), T).unwrap();
    assert_eq!(import.report.scale_mm, 10.0);
    let size = ogeom_algo::tight_bounds(import.document.model(), &import.solids[0], T)
        .unwrap()
        .size();
    assert!(near(size.x, 20.0), "{size:?}");
    let values: Vec<f64> = import
        .document
        .pmi()
        .dimensions
        .iter()
        .flat_map(|d| d.values.clone())
        .collect();
    assert!(values.len() == 1 && near(values[0], 1.5), "{values:?}");

    let unknown = body.replace(".CENTI.", ".UMPTEEN.");
    let refused = ogeom_io::read_step(&step("0.7853981633974483", "#60", &unknown), T).unwrap_err();
    assert!(
        refused.to_string().contains(
            "#60: its length unit #61 does not resolve: #61 is an SI unit with the prefix \
             UMPTEEN, which the standard does not define"
        ),
        "{refused}"
    );
}

/// A ratio or a count passes through as written, of its own kind: 0.5 and
/// 4 in a file in inches are 0.5 and 4, and so where the file's contexts
/// disagree, which a length naming no unit would not survive. A ratio
/// bounded by lengths is left out.
#[test]
fn a_ratio_or_a_count_is_read_as_written() {
    let values = "#300=SHAPE_ASPECT('','',$,.T.);
#310=DIMENSIONAL_SIZE(#300,'ratio');
#311=(MEASURE_REPRESENTATION_ITEM()MEASURE_WITH_UNIT(RATIO_MEASURE(0.5),#93)RATIO_MEASURE_WITH_UNIT()REPRESENTATION_ITEM(''));
#312=SHAPE_DIMENSION_REPRESENTATION('',(#311),#95);
#313=DIMENSIONAL_CHARACTERISTIC_REPRESENTATION(#310,#312);
#320=DIMENSIONAL_SIZE(#300,'count');
#321=(MEASURE_REPRESENTATION_ITEM()MEASURE_WITH_UNIT(COUNT_MEASURE(4.),#93)REPRESENTATION_ITEM(''));
#322=SHAPE_DIMENSION_REPRESENTATION('',(#321),#95);
#323=DIMENSIONAL_CHARACTERISTIC_REPRESENTATION(#320,#322);
#330=DIMENSIONAL_SIZE(#300,'positive ratio');
#331=RATIO_MEASURE_WITH_UNIT(POSITIVE_RATIO_MEASURE(0.25),#1);
#332=SHAPE_DIMENSION_REPRESENTATION('',(#331),#95);
#333=DIMENSIONAL_CHARACTERISTIC_REPRESENTATION(#330,#332);
#340=DIMENSIONAL_SIZE(#300,'bounded');
#341=RATIO_MEASURE_WITH_UNIT(RATIO_MEASURE(0.5),#93);
#342=SHAPE_DIMENSION_REPRESENTATION('',(#341),#95);
#343=DIMENSIONAL_CHARACTERISTIC_REPRESENTATION(#340,#342);
#344=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(-0.1),#96);
#345=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.1),#96);
#346=TOLERANCE_VALUE(#344,#345);
#347=PLUS_MINUS_TOLERANCE(#346,#340);
";
    let disagree = format!("#81=SHAPE_REPRESENTATION('',(#4),#90);\n{values}");
    for (file, body) in [("inches", values.to_owned()), ("disagreeing", disagree)] {
        let import = ogeom_io::read_step(&step("0.7853981633974483", "#95", &body), T).unwrap();
        let found: Vec<(String, Vec<f64>, String)> = import
            .document
            .pmi()
            .dimensions
            .iter()
            .map(|d| (d.name.clone(), d.values.clone(), format!("{:?}", d.kind)))
            .collect();
        let want = [
            ("ratio".to_owned(), vec![0.5], "Ratio".to_owned()),
            ("count".to_owned(), vec![4.0], "Count".to_owned()),
            ("positive ratio".to_owned(), vec![0.25], "Ratio".to_owned()),
        ];
        assert_eq!(found, want, "{file}: {:?}", import.report.warnings);
        let expected = "#343: a dimension is left out: its plus-minus tolerance #347 bounds a \
                        ratio by a length";
        assert!(
            import.report.warnings.iter().any(|w| w == expected),
            "{file}: {expected}\n{:?}",
            import.report.warnings
        );
    }
}

/// `text` with the line defining `id` replaced by `line`.
fn replaced(text: &str, id: &str, line: &str) -> String {
    let prefix = format!("{id}=");
    let old = text
        .lines()
        .find(|l| l.starts_with(&prefix))
        .unwrap_or_else(|| panic!("no {id}"));
    text.replacen(old, &format!("{id}={line}"), 1)
}

/// A measure that does not read leaves the annotation it belongs to out,
/// with a warning naming it and why: none is read as zero, nor at a scale
/// made up for it.
#[test]
fn a_measure_that_does_not_read_leaves_its_annotation_out() {
    let base = step(
        "0.7853981633974483",
        "#90",
        &annotations(0, "#91", "#92", "#90"),
    );
    let flat = "#302: geometric tolerance 't' is left out: its magnitude #301";
    let size = "#313: a dimension is left out:";
    let angular = "#323: a dimension is left out:";
    let target = "#401: a datum target is left out:";
    let cases = [
        (
            "#302",
            "FLATNESS_TOLERANCE('t','',#999,#300);",
            "#302: geometric tolerance 't' is left out: its magnitude #999 does not exist"
                .to_owned(),
        ),
        (
            "#301",
            "LENGTH_MEASURE_WITH_UNIT($,#91);",
            format!("{flat} states no value"),
        ),
        (
            "#301",
            "LENGTH_MEASURE_WITH_UNIT(DESCRIPTIVE_MEASURE('fine'),#91);",
            format!("{flat} states a value typed DESCRIPTIVE_MEASURE that is no number"),
        ),
        (
            "#301",
            "MEASURE_WITH_UNIT(AREA_MEASURE(0.05),#91);",
            format!("{flat} states a value typed AREA_MEASURE, which no annotation holds"),
        ),
        (
            "#301",
            "AREA_MEASURE_WITH_UNIT(0.05,#91);",
            format!("{flat} is written as AREA_MEASURE_WITH_UNIT, which no annotation holds"),
        ),
        (
            "#301",
            "LENGTH_MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(0.05),#91);",
            format!(
                "{flat} is written as LENGTH_MEASURE_WITH_UNIT with a value typed PLANE_ANGLE_MEASURE"
            ),
        ),
        (
            "#301",
            "RATIO_MEASURE_WITH_UNIT(RATIO_MEASURE(0.05),#93);",
            format!("{flat} is a ratio, where a length was needed"),
        ),
        (
            "#301",
            "MEASURE_WITH_UNIT(0.05,#3);",
            format!(
                "{flat} states a bare number, and neither it nor its unit says what it measures"
            ),
        ),
        (
            "#301",
            "LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.05),#92);",
            format!("{flat} is a length stated in #92, which is no length unit"),
        ),
        (
            "#302",
            "FLATNESS_TOLERANCE('t','',$,#300);",
            "#302: geometric tolerance 't' is left out: it states no magnitude".to_owned(),
        ),
        (
            "#311",
            "LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE('ten'),#91);",
            format!("{size} its value #311 states a value typed LENGTH_MEASURE that is no number"),
        ),
        (
            "#315",
            "LENGTH_MEASURE_WITH_UNIT($,#91);",
            format!(
                "{size} its plus-minus tolerance #317 has the bound #315, which states no value"
            ),
        ),
        (
            "#316",
            "TOLERANCE_VALUE(#314,#998);",
            format!(
                "{size} its plus-minus tolerance #317 has the bound #998, which does not exist"
            ),
        ),
        (
            "#321",
            "LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.5),#91);",
            format!("{angular} it is an angular dimension whose values are a length"),
        ),
        (
            "#325",
            "LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.01),#91);",
            format!(
                "{angular} its plus-minus tolerance #327 has bounds measuring an angle and a length"
            ),
        ),
        (
            "#312",
            "SHAPE_DIMENSION_REPRESENTATION('',(#311,#321),#90);",
            format!("{size} its value #321 is an angle, where another is a length"),
        ),
        (
            "#405",
            "LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(5.),#999);",
            format!("{target} its size #405 names the unit #999, which does not exist"),
        ),
    ];
    let mut wrong = Vec::new();
    for (id, line, expected) in &cases {
        // Two contexts in different units, so that nothing falls back to one.
        let text = replaced(&base, id, line).replacen(
            "#80=",
            "#81=SHAPE_REPRESENTATION('',(#4),#95);\n#80=",
            1,
        );
        let import = ogeom_io::read_step(&text, T).unwrap();
        if !import.report.warnings.contains(expected) {
            wrong.push(format!(
                "{id}={line}\n  {expected}\n  {:?}",
                import.report.warnings
            ));
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// A bound or a datum modifier that does not read leaves out the whole
/// dimension or tolerance it qualifies: shown without it, the annotation
/// would state a tolerance the file does not. A unit converted by a factor
/// that does not exist is one that does not read, whether or not the file's
/// contexts agree.
#[test]
fn a_bound_or_a_modifier_that_does_not_read_leaves_its_annotation_out() {
    let broken = "#64=(CONVERSION_BASED_UNIT('BROKEN',#99999)LENGTH_UNIT()NAMED_UNIT(#97));\n";
    let base = step(
        "0.7853981633974483",
        "#90",
        &format!("{broken}{}", annotations(0, "#91", "#92", "#90")),
    );
    let cases = [
        (
            "#314",
            "LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(-0.1),#64);",
            "#313: a dimension is left out: its plus-minus tolerance #317 has the bound #314, \
             which names #64, which does not resolve: #64 is converted by #99999, which does \
             not exist",
        ),
        (
            "#432",
            "LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(2.),#64);",
            "#436: geometric tolerance 'p' is left out: its datum modifier #431 has the value \
             #432, which names #64, which does not resolve: #64 is converted by #99999, which \
             does not exist",
        ),
        (
            "#431",
            "DATUM_REFERENCE_MODIFIER_WITH_VALUE(.SIDEWAYS.,#432);",
            "#436: geometric tolerance 'p' is left out: its datum modifier #431 is of the kind \
             SIDEWAYS, which the document holds no form of",
        ),
        (
            "#433",
            "DATUM_REFERENCE_COMPARTMENT('',$,#400,.F.,#430,(#431,'free'));",
            "#436: geometric tolerance 'p' is left out: its datum compartment #433 states a \
             modifier that is no modifier",
        ),
        (
            "#433",
            "DATUM_REFERENCE_COMPARTMENT('',$,#400,.F.,#300,(#431));",
            "#436: geometric tolerance 'p' is left out: its datum compartment #433 names no \
             datum that reads",
        ),
    ];
    for (id, line, expected) in cases {
        let text = replaced(&base, id, line);
        let import = ogeom_io::read_step(&text, T).unwrap();
        let pmi = import.document.pmi();
        let names: Vec<&str> = pmi
            .dimensions
            .iter()
            .map(|d| d.name.as_str())
            .chain(pmi.tolerances.iter().map(|t| t.name.as_str()))
            .collect();
        assert_eq!(names.len(), 3, "{id}: {names:?}");
        assert!(
            import.report.warnings.iter().any(|w| w == expected),
            "{expected}\n{:?}",
            import.report.warnings
        );
    }
}

/// A tolerance stating what the document holds no form of (a unit size, a
/// maximum, an unequal displacement, a projected zone) is left out by name,
/// as one whose modifier is no word is; an older schema's material
/// condition reads as the modifier it is.
#[test]
fn a_tolerance_the_document_cannot_hold_is_left_out() {
    let base = step(
        "0.7853981633974483",
        "#90",
        &annotations(0, "#91", "#92", "#90"),
    );
    let cases = [
        (
            "(FLATNESS_TOLERANCE()GEOMETRIC_TOLERANCE('t','',#301,#300)GEOMETRIC_TOLERANCE_WITH_DEFINED_UNIT(#435));",
            "it is written as GEOMETRIC_TOLERANCE_WITH_DEFINED_UNIT, stating a unit size, which the \
             document holds no form of",
        ),
        (
            "(FLATNESS_TOLERANCE()GEOMETRIC_TOLERANCE('t','',#301,#300)GEOMETRIC_TOLERANCE_WITH_MAXIMUM_TOLERANCE(#435)GEOMETRIC_TOLERANCE_WITH_MODIFIERS((.MAXIMUM_MATERIAL_REQUIREMENT.)));",
            "it is written as GEOMETRIC_TOLERANCE_WITH_MAXIMUM_TOLERANCE, stating a maximum tolerance, \
             which the document holds no form of",
        ),
        (
            "(GEOMETRIC_TOLERANCE('t','',#301,#300)SURFACE_PROFILE_TOLERANCE()UNEQUALLY_DISPOSED_GEOMETRIC_TOLERANCE(#435));",
            "it is written as UNEQUALLY_DISPOSED_GEOMETRIC_TOLERANCE, stating an unequal displacement, \
             which the document holds no form of",
        ),
        (
            "(FLATNESS_TOLERANCE()GEOMETRIC_TOLERANCE('t','',#301,#300)GEOMETRIC_TOLERANCE_WITH_MODIFIERS((.MAXIMUM_MATERIAL_REQUIREMENT.,'any')));",
            "one of its modifiers is no enumeration word",
        ),
        (
            "(FLATNESS_TOLERANCE()GEOMETRIC_TOLERANCE('t','',#301,#300)STRAIGHTNESS_TOLERANCE());",
            "it is each of FLATNESS_TOLERANCE, STRAIGHTNESS_TOLERANCE",
        ),
    ];
    for (line, why) in cases {
        let import = ogeom_io::read_step(&replaced(&base, "#302", line), T).unwrap();
        let names: Vec<&str> = import
            .document
            .pmi()
            .tolerances
            .iter()
            .map(|t| t.name.as_str())
            .collect();
        assert_eq!(names, ["p"], "{line}");
        let expected = format!("#302: geometric tolerance 't' is left out: {why}");
        assert!(
            import.report.warnings.contains(&expected),
            "{expected}\n{:?}",
            import.report.warnings
        );
    }

    let projected = base.replacen(
        "ENDSEC;\nEND",
        "#500=TOLERANCE_ZONE('','',#400,.F.,(#302),#501);\n\
         #501=TOLERANCE_ZONE_FORM('cylindrical or circular');\n\
         #502=PROJECTED_ZONE_DEFINITION(#500,(),#300,#435);\nENDSEC;\nEND",
        1,
    );
    let import = ogeom_io::read_step(&projected, T).unwrap();
    let expected = "#302: geometric tolerance 't' is left out: its zone is defined by #502, a \
                    PROJECTED_ZONE_DEFINITION, which the document holds no form of";
    assert!(
        import.report.warnings.iter().any(|w| w == expected),
        "{expected}\n{:?}",
        import.report.warnings
    );

    let modified = replaced(
        &base,
        "#302",
        "(FLATNESS_TOLERANCE()GEOMETRIC_TOLERANCE('t','',#301,#300)MODIFIED_GEOMETRIC_TOLERANCE(.MAXIMUM_MATERIAL_CONDITION.));",
    );
    let import = ogeom_io::read_step(&modified, T).unwrap();
    let flat = &import.document.pmi().tolerances[0];
    assert_eq!(
        (flat.kind.as_str(), flat.modifiers.as_slice()),
        (
            "flatness",
            [ogeom_doc::MAXIMUM_MATERIAL.to_owned()].as_slice()
        ),
        "{:?}",
        import.report.warnings
    );
}

/// A datum target takes the sizes its form has, each where its name says:
/// a rectangle's width written before its length is still its width. A
/// circle without its diameter, or a form the document holds none of, is
/// left out with a warning.
#[test]
fn a_datum_target_takes_the_sizes_its_form_has() {
    let base = step(
        "0.7853981633974483",
        "#90",
        &annotations(0, "#91", "#92", "#90"),
    );
    let rectangle = replaced(
        &base,
        "#401",
        "PLACED_DATUM_TARGET_FEATURE('','rectangle',#400,.T.,'A1');",
    )
    .replacen(
        "#407=",
        "#409=(LENGTH_MEASURE_WITH_UNIT()MEASURE_REPRESENTATION_ITEM()MEASURE_WITH_UNIT(LENGTH_MEASURE(7.),#91)REPRESENTATION_ITEM('target length'));\n\
         #407=",
        1,
    );
    let rectangle = replaced(
        &rectangle,
        "#405",
        "(LENGTH_MEASURE_WITH_UNIT()MEASURE_REPRESENTATION_ITEM()MEASURE_WITH_UNIT(LENGTH_MEASURE(5.),#91)REPRESENTATION_ITEM('target width'));",
    );
    let rectangle = replaced(
        &rectangle,
        "#406",
        "SHAPE_REPRESENTATION_WITH_PARAMETERS('A1',(#404,#405,#409),#90);",
    );
    let import = ogeom_io::read_step(&rectangle, T).unwrap();
    let kinds: Vec<DatumTargetKind> = import
        .document
        .pmi()
        .targets
        .iter()
        .map(|t| t.kind)
        .collect();
    assert_eq!(
        kinds,
        [DatumTargetKind::Rectangle {
            length: 7.0,
            width: 5.0
        }],
        "{:?}",
        import.report.warnings
    );

    let cases = [
        (
            "#406",
            "SHAPE_REPRESENTATION_WITH_PARAMETERS('A1',(#404),#90);",
            "it is a circle target with 0 sizes, where a circle has 1",
        ),
        (
            "#401",
            "PLACED_DATUM_TARGET_FEATURE('','area',#400,.T.,'A1');",
            "its description 'area' names no target form the document holds",
        ),
    ];
    for (id, line, why) in cases {
        let import = ogeom_io::read_step(&replaced(&base, id, line), T).unwrap();
        assert!(import.document.pmi().targets.is_empty(), "{line}");
        let expected = format!("#401: a datum target is left out: {why}");
        assert!(
            import.report.warnings.contains(&expected),
            "{expected}\n{:?}",
            import.report.warnings
        );
    }
}

/// What a file in inches and degrees states reads back the same after a
/// write and a read, in the writer's millimetres and radians: lengths,
/// angles, a ratio and a count, bounds, a target's size and a modifier's
/// value.
#[test]
fn measures_read_back_as_they_were_written() {
    let ratio = "#350=DIMENSIONAL_SIZE(#300,'ratio');
#351=RATIO_MEASURE_WITH_UNIT(RATIO_MEASURE(0.5),#93);
#352=(MEASURE_REPRESENTATION_ITEM()MEASURE_WITH_UNIT(COUNT_MEASURE(4.),#93)REPRESENTATION_ITEM(''));
#353=SHAPE_DIMENSION_REPRESENTATION('',(#351),#95);
#354=DIMENSIONAL_CHARACTERISTIC_REPRESENTATION(#350,#353);
#355=DIMENSIONAL_SIZE(#300,'count');
#356=SHAPE_DIMENSION_REPRESENTATION('',(#352),#95);
#357=DIMENSIONAL_CHARACTERISTIC_REPRESENTATION(#355,#356);
";
    let body = format!("{}{ratio}", annotations(4, "#96", "#86", "#95"));
    let first = ogeom_io::read_step(&step("0.7853981633974483", "#95", &body), T).unwrap();
    states(first.document.pmi(), INCH, DEGREE).unwrap();
    let text = ogeom_io::write_step(&first.document, T).unwrap();
    let back = ogeom_io::read_step(&text, T).unwrap();
    let rows = |pmi: &Pmi| {
        let mut rows: Vec<String> = pmi
            .dimensions
            .iter()
            .map(|d| {
                format!(
                    "{} {:?} {:?} {:?} {:?}",
                    d.name, d.kind, d.values, d.minus, d.plus
                )
            })
            .chain(pmi.tolerances.iter().map(|t| {
                format!(
                    "{} {} {:?} {:?}",
                    t.name, t.magnitude, t.modifiers, t.datums
                )
            }))
            .chain(
                pmi.targets
                    .iter()
                    .map(|t| format!("{} {:?}", t.identifier(), t.kind)),
            )
            .collect();
        rows.sort();
        rows
    };
    assert_eq!(
        rows(back.document.pmi()),
        rows(first.document.pmi()),
        "{:?}",
        back.report.warnings
    );
    let kinds: Vec<String> = back
        .document
        .pmi()
        .dimensions
        .iter()
        .map(|d| format!("{:?}", d.kind))
        .collect();
    assert_eq!(kinds, ["Length", "Angle", "Ratio", "Count"]);
}

/// A camera listed in a draughting model in inches and mapped through a
/// representation in millimetres has no one unit: its view is left out
/// with a warning naming both.
#[test]
fn a_camera_listed_and_mapped_in_different_units_is_left_out() {
    let body = "#200=CARTESIAN_POINT('',(10.,20.,30.));
#201=AXIS2_PLACEMENT_3D('',#200,#2,#3);
#202=CARTESIAN_POINT('',(0.,0.,10.));
#203=CARTESIAN_POINT('',(-6.,-4.,2.));
#204=AXIS2_PLACEMENT_3D('',#203,#2,#3);
#205=PLANAR_BOX('',12.,8.,#204);
#206=VIEW_VOLUME(.CENTRAL.,#202,2.,5.,.T.,-3.,.T.,.F.,#205);
#207=CAMERA_MODEL_D3('c',#201,#206);
#208=DRAUGHTING_MODEL('',(#207),#95);
#209=SHAPE_REPRESENTATION('',(#4),#90);
#210=CAMERA_USAGE(#207,#209);
#211=MAPPED_ITEM('',#210,#4);
#212=DRAUGHTING_MODEL('v',(#211),#90);
";
    let import = ogeom_io::read_step(&step("0.7853981633974483", "#90", body), T).unwrap();
    assert!(
        import.document.views().is_empty(),
        "{:?}",
        import.document.views()
    );
    let expected = "#212: a saved view is not read: construction failed: its camera #207 has \
                    no one unit: it is held by #208, in 25.4 mm per unit, and by #209, in 1 mm \
                    per unit";
    assert!(
        import.report.warnings.iter().any(|w| w == expected),
        "{expected}\n{:?}",
        import.report.warnings
    );
}

/// A camera in millimetres mapped into a draughting model in inches through
/// a translating operator is carried by the operator's origin in inches,
/// the units of the model using the mapped item: `(1,0,0)` carries the
/// camera at `(10,20,30)` to `(35.4,20,30)`.
#[test]
fn a_camera_mapped_through_an_operator_in_other_units_reads() {
    let body = "#200=CARTESIAN_POINT('',(10.,20.,30.));
#201=AXIS2_PLACEMENT_3D('',#200,#2,#3);
#202=CAMERA_MODEL_D3('c',#201,$);
#209=SHAPE_REPRESENTATION('',(#4,#202),#90);
#213=CARTESIAN_POINT('',(1.,0.,0.));
#214=CARTESIAN_TRANSFORMATION_OPERATOR_3D('','','',$,$,#213,1.,$);
#210=CAMERA_USAGE(#202,#209);
#211=MAPPED_ITEM('',#210,#214);
#212=DRAUGHTING_MODEL('v',(#211),#95);
";
    let import = ogeom_io::read_step(&step("0.7853981633974483", "#90", body), T).unwrap();
    let views = import.document.views();
    assert_eq!(views.len(), 1, "{:?}", import.report.warnings);
    let at = views[0].frame.origin();
    assert!(
        near(at.x, 10.0 + INCH) && near(at.y, 20.0) && near(at.z, 30.0),
        "{at:?}"
    );
}

/// An annotation plane held by two models in different units, or by none in
/// a file of two units, is left out, and so is the callout it holds, even
/// where a model of one unit lists the callout itself.
#[test]
fn an_annotation_plane_in_two_units_leaves_its_callouts_out() {
    let body = "#500=COORDINATES_LIST('c',2,((0.,0.,0.),(1.,2.,3.)));
#501=TESSELLATED_CURVE_SET('c',#500,((1,2)));
#502=TESSELLATED_GEOMETRIC_SET('c',(#501));
#503=TESSELLATED_ANNOTATION_OCCURRENCE('c',(),#502);
#504=DRAUGHTING_CALLOUT('c',(#503));
#505=CARTESIAN_POINT('',(0.,0.,1.));
#506=AXIS2_PLACEMENT_3D('',#505,#2,#3);
#507=PLANE('',#506);
#508=ANNOTATION_PLANE('',(),#507,(#504));
#509=DRAUGHTING_MODEL('',(#508),#95);
#510=DRAUGHTING_MODEL('',(#508),#90);
";
    let unheld = body.replacen(
        "#509=DRAUGHTING_MODEL('',(#508),#95);\n#510=DRAUGHTING_MODEL('',(#508),#90);",
        "#509=DRAUGHTING_MODEL('',(#504),#90);\n#511=CARTESIAN_POINT('',(0.,0.,0.));\n\
         #510=DRAUGHTING_MODEL('',(#511),#95);",
        1,
    );
    for (body, why) in [
        (
            body,
            "it is held by #509, in 25.4 mm per unit, and by #510, in 1 mm per unit",
        ),
        (
            unheld.as_str(),
            "no representation holds it, and the file's contexts state different length units",
        ),
    ] {
        let import = ogeom_io::read_step(&step("0.7853981633974483", "#90", body), T).unwrap();
        assert!(import.document.pmi().callouts.is_empty(), "{why}");
        let expected = format!(
            "#508: an annotation plane is left out, and with it the callouts it holds, #504 'c': \
             {why}"
        );
        let warnings = &import.report.warnings;
        assert!(warnings.contains(&expected), "{expected}\n{warnings:?}");
    }
}

/// A callout whose stroke names a point its list does not hold, or whose
/// list holds a point of two coordinates, is left out with a warning; none
/// is drawn short or at a made-up coordinate.
#[test]
fn a_callout_whose_strokes_do_not_read_is_left_out() {
    let body = "#500=COORDINATES_LIST('c',2,((0.,0.,0.),(1.,2.,3.)));
#501=TESSELLATED_CURVE_SET('c',#500,((1,3)));
#502=TESSELLATED_GEOMETRIC_SET('c',(#501));
#503=TESSELLATED_ANNOTATION_OCCURRENCE('c',(),#502);
#504=DRAUGHTING_CALLOUT('c',(#503));
#509=DRAUGHTING_MODEL('',(#504),#90);
";
    let short = body
        .replacen("((1,3))", "((1,2))", 1)
        .replacen("(1.,2.,3.)", "(1.,2.)", 1);
    for (text, why) in [
        (
            body.to_owned(),
            "a stroke of which names a point #500 does not hold",
        ),
        (
            short,
            "draws over #500, a point of which is not three numbers",
        ),
    ] {
        let import = ogeom_io::read_step(&step("0.7853981633974483", "#90", &text), T).unwrap();
        assert!(
            import.document.pmi().callouts.is_empty(),
            "{why}\n{:?}\n{:?}",
            import.document.pmi().callouts,
            import.report.warnings
        );
        assert!(
            import.report.warnings.iter().any(|w| w
                .starts_with("#504: DRAUGHTING_CALLOUT 'c' is left out: its occurrence #503")
                && w.ends_with(why)),
            "{why}\n{:?}",
            import.report.warnings
        );
    }
}

/// A part's shape held by a shape representation with parameters in inches
/// sets the file's scale, 25.4, before a representation of placements in
/// millimetres does; a datum target's representation of a placement and a
/// size does not.
#[test]
fn a_shape_representation_with_parameters_sets_the_file_scale() {
    let text = step(
        "0.7853981633974483",
        "#95",
        "#79=SHAPE_REPRESENTATION('',(#4),#90);\n",
    )
    .replacen(
        "#80=ADVANCED_BREP_SHAPE_REPRESENTATION",
        "#80=SHAPE_REPRESENTATION_WITH_PARAMETERS",
        1,
    );
    let import = ogeom_io::read_step(&text, T).unwrap();
    assert_eq!(import.report.scale_mm, INCH, "{:?}", import.report.warnings);

    let target = step(
        "0.7853981633974483",
        "#95",
        "#400=PRODUCT_DEFINITION_SHAPE('','',$);
#401=PLACED_DATUM_TARGET_FEATURE('','line',#400,.T.,'A1');
#402=PROPERTY_DEFINITION('','',#401);
#404=AXIS2_PLACEMENT_3D('orientation',#1,#2,#3);
#405=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(5.),#91);
#406=SHAPE_REPRESENTATION_WITH_PARAMETERS('A1',(#404,#405),#90);
#407=SHAPE_DEFINITION_REPRESENTATION(#402,#406);
#408=DATUM('','',#400,.F.,'A');
",
    );
    let import = ogeom_io::read_step(&target, T).unwrap();
    assert_eq!(import.report.scale_mm, INCH, "{:?}", import.report.warnings);
    let kinds: Vec<DatumTargetKind> = import
        .document
        .pmi()
        .targets
        .iter()
        .map(|t| t.kind)
        .collect();
    assert_eq!(kinds, [DatumTargetKind::Line { length: 5.0 }]);
}

/// The dimension `#313` of [`annotations`] in millimetres, with its
/// characteristic `#310` and its representation `#312` written as `size`
/// and `representation`, and `extra` added.
fn dimension_file(size: &str, representation: &str, extra: &str) -> String {
    let base = step(
        "0.7853981633974483",
        "#90",
        &format!("{}{extra}", annotations(0, "#91", "#92", "#90")),
    );
    let base = replaced(&base, "#310", size);
    replaced(&base, "#312", representation)
}

/// The values, kind and bounds of the dimension named `name`.
fn dimension_named(pmi: &Pmi, name: &str) -> Option<(Vec<f64>, String, bool)> {
    pmi.dimensions
        .iter()
        .find(|d| d.name == name)
        .map(|d| (d.values.clone(), format!("{:?}", d.kind), d.location))
}

/// A size or a location that is also a datum feature, written simple,
/// lists the four attributes of its shape aspect before its own, as the
/// schema's supertype order gives them: `DATUM_FEATURE` first, then
/// `DIMENSIONAL_SIZE` or `DIMENSIONAL_LOCATION`. It reads with its name
/// and value, a size of 10 and a location of 10.
#[test]
fn a_size_or_location_with_a_datum_feature_reads_written_simple() {
    let size = dimension_file(
        "DIMENSIONAL_SIZE_WITH_DATUM_FEATURE('','',$,.T.,#310,'len');",
        "SHAPE_DIMENSION_REPRESENTATION('',(#311),#90);",
        "",
    );
    let import = ogeom_io::read_step(&size, T).unwrap();
    assert_eq!(
        dimension_named(import.document.pmi(), "len"),
        Some((vec![10.0], "Length".to_owned(), false)),
        "{:?}",
        import.report.warnings
    );
    let location = dimension_file(
        "DIMENSIONAL_LOCATION_WITH_DATUM_FEATURE('','',$,.T.,'dist','',#300,#300);",
        "SHAPE_DIMENSION_REPRESENTATION('',(#311),#90);",
        "",
    );
    let import = ogeom_io::read_step(&location, T).unwrap();
    assert_eq!(
        dimension_named(import.document.pmi(), "dist"),
        Some((vec![10.0], "Length".to_owned(), true)),
        "{:?}",
        import.report.warnings
    );
}

/// A location written complex carries a `SHAPE_ASPECT_RELATIONSHIP` part,
/// as the links between a composite aspect and its parts do. It measures
/// between its two aspects and joins neither to the other: one side is
/// the cone's face, the other the plane's, as where it is written simple.
#[test]
fn a_complex_location_keeps_its_two_features_apart() {
    let aspects = "#500=SHAPE_ASPECT('','',#400,.T.);
#501=SHAPE_ASPECT('','',#400,.T.);
#502=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#500,$,#22);
#503=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#501,$,#26);
";
    let forms = [
        "DIMENSIONAL_LOCATION('dist','',#500,#501);",
        "(DIMENSIONAL_LOCATION()SHAPE_ASPECT_RELATIONSHIP('dist','',#500,#501));",
        "(DATUM_FEATURE()DIMENSIONAL_LOCATION()DIMENSIONAL_LOCATION_WITH_DATUM_FEATURE()\
         SHAPE_ASPECT('','',#400,.T.)SHAPE_ASPECT_RELATIONSHIP('dist','',#500,#501));",
    ];
    for form in forms {
        let file = dimension_file(
            form,
            "SHAPE_DIMENSION_REPRESENTATION('',(#311),#90);",
            aspects,
        );
        let import = ogeom_io::read_step(&file, T).unwrap();
        let dimension = import
            .document
            .pmi()
            .dimensions
            .iter()
            .find(|d| d.name == "dist")
            .unwrap_or_else(|| panic!("{form}: {:?}", import.report.warnings));
        assert!(dimension.location, "{form}");
        let [from, to] = dimension.features.as_slice() else {
            panic!("{form}: {:?}", dimension.features);
        };
        assert_eq!((from.len(), to.len()), (1, 1), "{form}");
        assert_ne!(from, to, "{form}");
    }
}

/// A value item names no unit: it is in the units of the representation
/// it is an item of. A length of 10 in a representation in inches is 254,
/// an angle of 90 in one in degrees is pi/2, and a count of 4 is 4. One
/// whose value is a bare number, or whose representation's unit does not
/// resolve, is left out by name. A dimension with no value is left out, so
/// the document still writes.
#[test]
fn a_value_item_reads_in_its_representation_s_units() {
    let cases = [
        ("LENGTH_MEASURE(10.)", "#95", "Length", 10.0 * INCH),
        ("PLANE_ANGLE_MEASURE(90.)", "#85", "Angle", 90.0 * DEGREE),
        ("COUNT_MEASURE(4.)", "#95", "Count", 4.0),
    ];
    for (value, context, kind, want) in cases {
        let text = dimension_file(
            "DIMENSIONAL_SIZE(#300,'v');",
            &format!("SHAPE_DIMENSION_REPRESENTATION('',(#950),{context});"),
            &format!("#950=VALUE_REPRESENTATION_ITEM('nominal value',{value});\n"),
        )
        .replace("#317=PLUS_MINUS_TOLERANCE(#316,#310);\n", "");
        let import = ogeom_io::read_step(&text, T).unwrap();
        let found = dimension_named(import.document.pmi(), "v");
        assert!(
            found
                .as_ref()
                .is_some_and(|(v, k, _)| v.len() == 1 && near(v[0], want) && k == kind),
            "{value}: {found:?} {:?}",
            import.report.warnings
        );
        ogeom_io::write_step(&import.document, T).unwrap();
    }

    let broken = "#60=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#61,#92))REPRESENTATION_CONTEXT('',''));
#61=(CONVERSION_BASED_UNIT('INCH',#62)LENGTH_UNIT()NAMED_UNIT(#97));
#62=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),$);
";
    let cases = [
        (
            "VALUE_REPRESENTATION_ITEM('nominal value',10.)",
            "#90",
            "its value #950 is a value item stating a bare number, which says nothing of what \
             it measures",
        ),
        (
            "VALUE_REPRESENTATION_ITEM('nominal value',LENGTH_MEASURE(10.))",
            "#60",
            "its value #950 is in the units of #312: #60: its length unit #61 does not \
             resolve: #61 is converted by #62, which names no unit",
        ),
        (
            "DESCRIPTIVE_REPRESENTATION_ITEM('','basic')",
            "#90",
            "its representation #312 states no value this reads",
        ),
    ];
    for (item, context, why) in cases {
        let text = dimension_file(
            "DIMENSIONAL_SIZE(#300,'v');",
            &format!("SHAPE_DIMENSION_REPRESENTATION('',(#950),{context});"),
            &format!("{broken}#950={item};\n"),
        );
        let import = ogeom_io::read_step(&text, T).unwrap();
        assert!(
            dimension_named(import.document.pmi(), "v").is_none(),
            "{item}"
        );
        let expected = format!("#313: a dimension is left out: {why}");
        assert!(
            import.report.warnings.contains(&expected),
            "{expected}\n{:?}",
            import.report.warnings
        );
        ogeom_io::write_step(&import.document, T).unwrap();
    }
}

/// A measure written as a length whose value is typed an angle, in an
/// angle unit, states an angle twice over: 90 degrees reads as pi/2, with
/// a warning. In a length unit nothing agrees, and the dimension is left
/// out.
#[test]
fn an_angle_in_a_length_typed_measure_reads_where_value_and_unit_agree() {
    let angle = "LENGTH_MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(90.),#86);";
    let text = replaced(
        &dimension_file(
            "DIMENSIONAL_SIZE(#300,'d');",
            "SHAPE_DIMENSION_REPRESENTATION('',(#311),#90);",
            "",
        ),
        "#321",
        angle,
    );
    let import = ogeom_io::read_step(&text, T).unwrap();
    let found = dimension_named(import.document.pmi(), "a");
    assert!(
        found
            .as_ref()
            .is_some_and(|(v, k, _)| near(v[0], 90.0 * DEGREE) && k == "Angle"),
        "{found:?} {:?}",
        import.report.warnings
    );
    let warned = "#321: a measure written as LENGTH_MEASURE_WITH_UNIT states \
                  PLANE_ANGLE_MEASURE in the angle unit #86; it is read as an angle";
    assert!(
        import.report.warnings.iter().any(|w| w == warned),
        "{:?}",
        import.report.warnings
    );

    let text = replaced(
        &text,
        "#321",
        "LENGTH_MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(90.),#91);",
    );
    let import = ogeom_io::read_step(&text, T).unwrap();
    assert!(dimension_named(import.document.pmi(), "a").is_none());
    let expected = "#323: a dimension is left out: its value #321 is written as \
                    LENGTH_MEASURE_WITH_UNIT with a value typed PLANE_ANGLE_MEASURE";
    assert!(
        import.report.warnings.iter().any(|w| w == expected),
        "{:?}",
        import.report.warnings
    );
}

/// A unit converted through factors whose product is no positive finite
/// number gives no scale: two factors of 1e300 overflow, two of 1e-300
/// vanish. A tolerance in such a unit is left out by name, and a shape
/// context in one refuses the file. A value that overflows at a finite
/// scale is left out too.
#[test]
fn a_scale_or_a_value_that_is_no_finite_number_is_refused() {
    let units = |factor: &str| {
        format!(
            "#60=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#61,#92))REPRESENTATION_CONTEXT('',''));
#61=(CONVERSION_BASED_UNIT('A',#62)LENGTH_UNIT()NAMED_UNIT(#97));
#62=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE({factor}),#63);
#63=(CONVERSION_BASED_UNIT('B',#64)LENGTH_UNIT()NAMED_UNIT(#97));
#64=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE({factor}),#91);
"
        )
    };
    for (factor, product) in [("1.E300", "inf"), ("1.E-300", "0")] {
        let body = format!(
            "{}#300=SHAPE_ASPECT('','',$,.T.);
#301=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.05),#61);
#302=FLATNESS_TOLERANCE('t','',#301,#300);
",
            units(factor)
        );
        let import = ogeom_io::read_step(&step("0.7853981633974483", "#90", &body), T).unwrap();
        assert!(import.document.pmi().tolerances.is_empty(), "{factor}");
        let expected = format!(
            "#302: geometric tolerance 't' is left out: its magnitude #301 names #61, which \
             does not resolve: #61 is converted by #62 to {product} mm per unit, which is no \
             positive finite scale"
        );
        assert!(
            import.report.warnings.contains(&expected),
            "{expected}\n{:?}",
            import.report.warnings
        );
        let error = ogeom_io::read_step(&step("0.7853981633974483", "#60", &units(factor)), T)
            .err()
            .map(|e| e.to_string())
            .unwrap_or_default();
        assert!(
            error.contains(&format!(
                "#60: its length unit #61 does not resolve: #61 is converted by #62 to \
                 {product} mm per unit"
            )),
            "{error}"
        );
    }

    let body = "#60=(CONVERSION_BASED_UNIT('BIG',#62)LENGTH_UNIT()NAMED_UNIT(#97));
#62=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E300),#91);
#300=SHAPE_ASPECT('','',$,.T.);
#301=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E10),#60);
#302=FLATNESS_TOLERANCE('t','',#301,#300);
";
    let import = ogeom_io::read_step(&step("0.7853981633974483", "#90", body), T).unwrap();
    assert!(import.document.pmi().tolerances.is_empty());
    assert!(
        import.report.warnings.iter().any(|w| w.starts_with(
            "#302: geometric tolerance 't' is left out: its magnitude #301 states 1e10 at \
             1e300 per unit, which is no finite length"
        )),
        "{:?}",
        import.report.warnings
    );
}

/// A measure naming a unit that does not exist is refused by name, even
/// where every context agrees on the unit it would otherwise take.
#[test]
fn a_unit_that_does_not_exist_is_refused() {
    let body = "#300=SHAPE_ASPECT('','',$,.T.);
#301=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.05),#99999);
#302=FLATNESS_TOLERANCE('t','',#301,#300);
";
    let import = ogeom_io::read_step(&step("0.7853981633974483", "#90", body), T).unwrap();
    assert!(import.document.pmi().tolerances.is_empty());
    let expected = "#302: geometric tolerance 't' is left out: its magnitude #301 names the unit \
                    #99999, which does not exist";
    assert!(
        import.report.warnings.iter().any(|w| w == expected),
        "{:?}",
        import.report.warnings
    );
}

/// A degree converted by a measure naming no unit does not resolve.
const BROKEN_DEGREE: &str =
    "(CONVERSION_BASED_UNIT('DEGREE',#999990)NAMED_UNIT(*)PLANE_ANGLE_UNIT())";
const BROKEN_FACTOR: &str =
    "#999990=PLANE_ANGLE_MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(0.017453292519943295),$);\n";

/// The part `build` makes written to STEP, its angle unit replaced by
/// [`BROKEN_DEGREE`].
fn with_broken_angle_unit(
    build: impl FnOnce(&mut ogeom_topo::Model) -> ogeom_topo::Shape,
) -> String {
    let mut document = ogeom_doc::Document::new();
    let shape = build(document.model_mut());
    document.add_part("part", shape);
    let text = ogeom_io::write_step(&document, T).unwrap();
    let line = text
        .lines()
        .find(|l| l.contains("PLANE_ANGLE_UNIT()") && l.contains("SI_UNIT("))
        .unwrap();
    let id = line.split_once('=').unwrap().0;
    text.replacen(line, &format!("{id}={BROKEN_DEGREE};"), 1)
        .replacen(
            "ENDSEC;\nEND-ISO",
            &format!("{BROKEN_FACTOR}ENDSEC;\nEND-ISO"),
            1,
        )
}

/// A unit of one kind that does not resolve leaves the other kind as it
/// is. A box, which states no angle, reads in a shape context whose angle
/// unit does not resolve, and a cylinder, whose edges are trimmed by
/// angles, is refused naming that unit. An annotation in a file one of
/// whose contexts has such an angle unit keeps its length, where every
/// context agrees on it, and loses only what reads an angle.
#[test]
fn a_broken_angle_unit_refuses_only_what_reads_an_angle() {
    let cube = with_broken_angle_unit(|model| {
        ogeom_algo::make_box(model, ogeom_math::Frame::WORLD, (1.0, 2.0, 3.0), T)
            .unwrap()
            .shape
    });
    let import = ogeom_io::read_step(&cube, T).unwrap();
    assert_eq!(import.solids.len(), 1, "{:?}", import.report.warnings);
    let cylinder = with_broken_angle_unit(|model| {
        ogeom_algo::make_cylinder(model, ogeom_math::Frame::WORLD, 1.0, 2.0, T)
            .unwrap()
            .shape
    });
    let error = ogeom_io::read_step(&cylinder, T)
        .err()
        .map(|e| e.to_string())
        .unwrap_or_default();
    assert!(
        error.contains("a body that states an angle: #")
            && error.contains("its angle unit #")
            && error.contains("is converted by #999990, which names no unit"),
        "{error}"
    );

    let body = format!(
        "#60=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#91,#61))REPRESENTATION_CONTEXT('',''));
#61={BROKEN_DEGREE};
{BROKEN_FACTOR}#81=SHAPE_REPRESENTATION('',(#4),#60);
#62=(CONTEXT_DEPENDENT_UNIT('u')LENGTH_UNIT()NAMED_UNIT(#97));
#63=(CONTEXT_DEPENDENT_UNIT('u')NAMED_UNIT(#88)PLANE_ANGLE_UNIT());
#300=SHAPE_ASPECT('','',$,.T.);
#301=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.05),#62);
#302=FLATNESS_TOLERANCE('t','',#301,#300);
#320=ANGULAR_SIZE(#300,'a',.EQUAL.);
#321=PLANE_ANGLE_MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(1.5),#63);
#322=SHAPE_DIMENSION_REPRESENTATION('',(#321),#90);
#323=DIMENSIONAL_CHARACTERISTIC_REPRESENTATION(#320,#322);
"
    );
    let import = ogeom_io::read_step(&step("0.7853981633974483", "#90", &body), T).unwrap();
    let magnitudes: Vec<f64> = import
        .document
        .pmi()
        .tolerances
        .iter()
        .map(|t| t.magnitude)
        .collect();
    assert_eq!(magnitudes, [0.05], "{:?}", import.report.warnings);
    assert!(import.document.pmi().dimensions.is_empty());
    let expected = "#323: a dimension is left out: its value #321 names #63, which states no \
                    angle scale this reads, and #60: its angle unit #61 does not resolve: #61 is \
                    converted by #999990, which names no unit";
    assert!(
        import.report.warnings.iter().any(|w| w == expected),
        "{expected}\n{:?}",
        import.report.warnings
    );
}

/// A length unit whose SI name is the radian says two things, and a ratio
/// stated in millimetres is no ratio: each is left out by name, and a shape
/// context in the first refuses the file.
#[test]
fn a_unit_that_contradicts_its_measure_is_refused() {
    let body = "#60=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.RADIAN.));
#300=SHAPE_ASPECT('','',$,.T.);
#301=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.05),#60);
#302=FLATNESS_TOLERANCE('t','',#301,#300);
#303=MEASURE_WITH_UNIT(RATIO_MEASURE(0.5),#91);
#304=FLATNESS_TOLERANCE('r','',#303,#300);
";
    let import = ogeom_io::read_step(&step("0.7853981633974483", "#90", body), T).unwrap();
    assert!(import.document.pmi().tolerances.is_empty());
    for expected in [
        "#302: geometric tolerance 't' is left out: its magnitude #301 is a length stated in \
         #60, which is a unit whose part says length and whose SI name says radian, no length \
         unit",
        "#304: geometric tolerance 'r' is left out: its magnitude #303 is a ratio stated in \
         #91, which is a length unit",
    ] {
        assert!(
            import.report.warnings.iter().any(|w| w == expected),
            "{expected}\n{:?}",
            import.report.warnings
        );
    }
    let context = "#61=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#60,#92))REPRESENTATION_CONTEXT('',''));\n";
    let error = ogeom_io::read_step(
        &step("0.7853981633974483", "#61", &format!("{context}{body}")),
        T,
    )
    .err()
    .map(|e| e.to_string())
    .unwrap_or_default();
    assert!(
        error.contains(
            "#61: its length unit #60 does not resolve: #60 is a unit whose part says length \
             and whose SI name says radian, where a length unit was needed"
        ),
        "{error}"
    );
}

/// A plain zone definition states the zone's boundaries; one naming none
/// states nothing the tolerance lacks, and the tolerance reads. One naming
/// a boundary leaves it out.
#[test]
fn a_plain_zone_definition_with_no_boundary_keeps_its_tolerance() {
    let zone = "#960=TOLERANCE_ZONE('','',$,.F.,(#302),#961);
#961=TOLERANCE_ZONE_FORM('cylindrical or circular');
";
    for (boundaries, kept) in [("()", true), ("(#300)", false)] {
        let body = format!(
            "{}{zone}#962=TOLERANCE_ZONE_DEFINITION(#960,{boundaries});\n",
            annotations(0, "#91", "#92", "#90")
        );
        let import = ogeom_io::read_step(&step("0.7853981633974483", "#90", &body), T).unwrap();
        let names: Vec<&str> = import
            .document
            .pmi()
            .tolerances
            .iter()
            .map(|t| t.name.as_str())
            .collect();
        let want: &[&str] = if kept { &["t", "p"] } else { &["p"] };
        assert_eq!(names, want, "{boundaries}: {:?}", import.report.warnings);
        if !kept {
            let expected = "#302: geometric tolerance 't' is left out: its zone is defined by \
                            #962, a TOLERANCE_ZONE_DEFINITION, which the document holds no form of";
            assert!(
                import.report.warnings.iter().any(|w| w == expected),
                "{:?}",
                import.report.warnings
            );
        }
    }
}

/// Two plus-minus tolerances on one dimension leave it out, the warning
/// naming both.
#[test]
fn two_plus_minus_tolerances_on_one_dimension_are_named() {
    let body = format!(
        "{}#955=PLUS_MINUS_TOLERANCE(#316,#310);\n",
        annotations(0, "#91", "#92", "#90")
    );
    let import = ogeom_io::read_step(&step("0.7853981633974483", "#90", &body), T).unwrap();
    assert!(dimension_named(import.document.pmi(), "d").is_none());
    let expected = "#313: a dimension is left out: its plus-minus tolerance #955 is not the only \
                    one on the dimension: #317 is another";
    assert!(
        import.report.warnings.iter().any(|w| w == expected),
        "{:?}",
        import.report.warnings
    );
}

/// A value qualified as the maximum, the minimum or the average is no
/// nominal value, and its dimension is left out; a minimum of 9.9 and a
/// maximum of 10.1 together are the dimension's limits, read least first.
/// A minimum above the maximum states no limits.
#[test]
fn a_value_qualified_as_a_limit_is_no_nominal_value() {
    let qualified = |id: u64, value: f64, qualifier: &str| {
        format!(
            "#{id}=(LENGTH_MEASURE_WITH_UNIT()MEASURE_REPRESENTATION_ITEM()MEASURE_WITH_UNIT(LENGTH_MEASURE({value:?}),#91)QUALIFIED_REPRESENTATION_ITEM((#{}))REPRESENTATION_ITEM(''));\n#{}=TYPE_QUALIFIER('{qualifier}');\n",
            id + 10,
            id + 10
        )
    };
    let cases = [
        ("(#950)", qualified(950, 10.0, "maximum"), None),
        ("(#950)", qualified(950, 10.0, "average"), None),
        (
            "(#950,#951)",
            qualified(950, 10.1, "maximum") + &qualified(951, 9.9, "minimum"),
            Some(vec![9.9, 10.1]),
        ),
        (
            "(#950,#951)",
            qualified(950, 9.9, "maximum") + &qualified(951, 10.1, "minimum"),
            None,
        ),
    ];
    for (items, extra, read) in cases {
        let text = dimension_file(
            "DIMENSIONAL_SIZE(#300,'d');",
            &format!("SHAPE_DIMENSION_REPRESENTATION('',{items},#90);"),
            &extra,
        );
        let import = ogeom_io::read_step(&text, T).unwrap();
        let found = dimension_named(import.document.pmi(), "d").map(|(v, ..)| v);
        assert_eq!(found, read, "{extra}: {:?}", import.report.warnings);
        if read.is_none() {
            assert!(
                import.report.warnings.iter().any(|w| w.starts_with(
                    "#313: a dimension is left out: its value #950 is qualified as the "
                )),
                "{:?}",
                import.report.warnings
            );
        }
    }
}

/// A datum target establishes its datum: where the datum is left out, as
/// one with no letter is, the target goes with it, with a warning, and the
/// document still writes. A circular curve target is a line on the part,
/// no circle: it is left out, the document holding no such form.
#[test]
fn a_datum_target_whose_datum_is_left_out_goes_with_it() {
    let base = step(
        "0.7853981633974483",
        "#90",
        &annotations(0, "#91", "#92", "#90"),
    );
    let lettered = replaced(&base, "#430", "DATUM('','',#400,.F.,'');");
    let import = ogeom_io::read_step(&lettered, T).unwrap();
    assert!(import.document.pmi().targets.is_empty());
    let expected = "#401: a datum target is left out: no datum 'A' it is a target of reads";
    assert!(
        import.report.warnings.iter().any(|w| w == expected),
        "{:?}",
        import.report.warnings
    );
    ogeom_io::write_step(&import.document, T).unwrap();

    let curve = replaced(
        &base,
        "#401",
        "PLACED_DATUM_TARGET_FEATURE('','circular curve',#400,.T.,'A1');",
    );
    let import = ogeom_io::read_step(&curve, T).unwrap();
    assert!(import.document.pmi().targets.is_empty());
    let expected = "#401: a datum target is left out: its description 'circular curve' names a \
                    curve target, which the document holds no form of";
    assert!(
        import.report.warnings.iter().any(|w| w == expected),
        "{:?}",
        import.report.warnings
    );
}
