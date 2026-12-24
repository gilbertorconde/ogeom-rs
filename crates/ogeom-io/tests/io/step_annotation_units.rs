//! Annotations and saved views read in the units of what holds them, from
//! hand-written AP242 text: a camera, a callout, an annotation plane and a
//! datum target's placement in the units of the representations listing
//! them, and each measure in the unit it names, whatever units the shapes
//! are in. The expected values are the literals the text states times 25.4
//! for an inch, or times pi/180 for a degree. What two representations in
//! different units hold, or what nothing ties to a unit while the file's
//! contexts disagree, is left out with a warning naming it.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_core::Tolerances;
use ogeom_doc::{DatumTargetKind, MeasureKind, ViewVolume};
use ogeom_math::{Frame, Point};

const T: Tolerances = Tolerances::millimetres();
const INCH: f64 = 25.4;
const DEGREE: f64 = 0.017_453_292_519_943_295;

/// A cone walked to its apex, the placement `#4` at the origin with the
/// world's axes; the cone's own representation is written by the caller.
const CONE: &str = "#1=CARTESIAN_POINT('',(0.,0.,0.));
#2=DIRECTION('',(0.,0.,1.));
#3=DIRECTION('',(1.,0.,0.));
#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);
#5=CONICAL_SURFACE('',#4,1.,0.7853981633974483);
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
";

/// Three contexts: `#90` in millimetres and radians, `#95` in inches and
/// radians, `#85` in millimetres and degrees.
const CONTEXTS: &str = "#85=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#91,#86))REPRESENTATION_CONTEXT('',''));
#86=(CONVERSION_BASED_UNIT('DEGREE',#87)NAMED_UNIT(#88)PLANE_ANGLE_UNIT());
#87=PLANE_ANGLE_MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(0.017453292519943295),#92);
#88=DIMENSIONAL_EXPONENTS(0.,0.,0.,0.,0.,0.,0.);
#90=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#91,#92))REPRESENTATION_CONTEXT('',''));
#91=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));
#92=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));
#95=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#96,#92))REPRESENTATION_CONTEXT('',''));
#96=(CONVERSION_BASED_UNIT('INCH',#98)LENGTH_UNIT()NAMED_UNIT(#97));
#97=DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.);
#98=LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#91);
";

/// The volume `#105` states: a central projection from `(0,0,10)` through
/// a 12 by 8 window at `(-6,-4,2)`, clipped front and back.
const VOLUME: &str = "#101=CARTESIAN_POINT('',(0.,0.,10.));
#102=CARTESIAN_POINT('',(-6.,-4.,2.));
#103=AXIS2_PLACEMENT_3D('',#102,#2,#3);
#104=PLANAR_BOX('',12.,8.,#103);
#105=VIEW_VOLUME(.CENTRAL.,#101,2.,5.,.T.,-3.,.T.,.F.,#104);
";

/// The file holding [`CONE`], [`CONTEXTS`], [`VOLUME`] and `body`.
fn step(body: &str) -> String {
    format!(
        "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\n\
         FILE_NAME('','',(''),(''),'','','');\n\
         FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF {{ 1 0 10303 442 1 1 4 }}'));\n\
         ENDSEC;\nDATA;\n{CONE}{CONTEXTS}{VOLUME}{body}ENDSEC;\nEND-ISO-10303-21;\n"
    )
}

/// The cone's representation `#80`, in context `context`.
fn cone_in(context: &str) -> String {
    format!("#80=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#4,#28),{context});\n")
}

/// [`VOLUME`] read at `scale` millimetres per unit.
fn volume_at(scale: f64) -> ViewVolume {
    ViewVolume {
        central: true,
        projection_point: Point::new(0.0, 0.0, 10.0 * scale),
        window: Frame::WORLD.with_origin(Point::new(-6.0 * scale, -4.0 * scale, 2.0 * scale)),
        width: 12.0 * scale,
        height: 8.0 * scale,
        front: 5.0 * scale,
        back: -3.0 * scale,
        clip_front: true,
        clip_back: true,
        clip_sides: false,
    }
}

/// A camera at `(10,20,30)` in a draughting model in millimetres, beside a
/// cone in inches, is at `(10,20,30)` millimetres, its volume as stated;
/// the same camera in a model in inches is at `(254,508,762)`, its volume
/// 25.4 times the stated. A camera two models in different units list is
/// left out of both with a warning naming it and them.
#[test]
fn a_camera_is_read_in_its_draughting_model_s_units() {
    let body = format!(
        "{}\
#200=CARTESIAN_POINT('',(10.,20.,30.));
#201=AXIS2_PLACEMENT_3D('',#200,#2,#3);
#202=CAMERA_MODEL_D3('c',#201,#105);
#203=DRAUGHTING_MODEL('mm',(#202),#90);
#204=CAMERA_MODEL_D3('c',#201,#105);
#205=DRAUGHTING_MODEL('inch',(#204),#95);
#206=CAMERA_MODEL_D3('c',#201,#105);
#207=DRAUGHTING_MODEL('twice in mm',(#206),#90);
#208=DRAUGHTING_MODEL('twice in inches',(#206),#95);
",
        cone_in("#95")
    );
    let import = ogeom_io::read_step(&step(&body), T).unwrap();
    let document = &import.document;
    let names: Vec<&str> = document.views().iter().map(|v| v.name.as_str()).collect();
    assert_eq!(names, ["mm", "inch"], "{:?}", import.report.warnings);
    for (i, scale) in [1.0, INCH].into_iter().enumerate() {
        let view = &document.views()[i];
        let at = Point::new(10.0 * scale, 20.0 * scale, 30.0 * scale);
        assert_eq!(view.frame, Frame::WORLD.with_origin(at), "{}", view.name);
        assert_eq!(
            document.view_volume(i),
            Some(&volume_at(scale)),
            "{}",
            view.name
        );
    }
    for model in ["#207", "#208"] {
        let expected = format!(
            "{model}: a saved view is not read: construction failed: its camera #206 has no one \
             unit: it is held by #207, in 1 mm per unit, and by #208, in 25.4 mm per unit"
        );
        assert!(
            import.report.warnings.contains(&expected),
            "{expected}\n{:?}",
            import.report.warnings
        );
    }
}

/// [`CONE`] with every instance number raised by 1000.
fn cone_copy() -> String {
    let mut out = String::with_capacity(CONE.len());
    let mut chars = CONE.chars().peekable();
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
        out.push_str(&(digits.parse::<u64>().unwrap() + 1000).to_string());
    }
    out
}

/// Where the shapes are in different units, a millimetre cone and an inch
/// copy of it, or a radian cone and a degree copy of it, a camera in a
/// draughting model in millimetres and radians still reads, at
/// `(10,20,30)`.
#[test]
fn a_camera_reads_beside_shapes_in_different_units() {
    for (other, units) in [("#95", "inches"), ("#85", "degrees")] {
        let body = format!(
            "{}{}\
#82=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#1004,#1028),{other});
#200=CARTESIAN_POINT('',(10.,20.,30.));
#201=AXIS2_PLACEMENT_3D('',#200,#2,#3);
#202=CAMERA_MODEL_D3('c',#201,#105);
#203=DRAUGHTING_MODEL('v',(#202),#90);
",
            cone_in("#90"),
            cone_copy()
        );
        let import = ogeom_io::read_step(&step(&body), T).unwrap();
        let views = import.document.views();
        assert_eq!(views.len(), 1, "{units}: {:?}", import.report.warnings);
        let at = Point::new(10.0, 20.0, 30.0);
        assert_eq!(views[0].frame, Frame::WORLD.with_origin(at), "{units}");
    }
}

/// A tolerance's magnitude is in the unit its measure names: 0.1 mm is
/// 0.1 and 0.004 inches 0.1016 beside a cone in inches. An angle is in
/// the unit it names too: 90 degrees in a file in radians is pi/2.
#[test]
fn a_measure_is_read_in_the_unit_it_names() {
    let body = format!(
        "{}\
#300=SHAPE_ASPECT('','',$,.T.);
#301=(LENGTH_MEASURE_WITH_UNIT()MEASURE_REPRESENTATION_ITEM()MEASURE_WITH_UNIT(LENGTH_MEASURE(0.1),#91)REPRESENTATION_ITEM(''));
#302=FLATNESS_TOLERANCE('mm','',#301,#300);
#303=(LENGTH_MEASURE_WITH_UNIT()MEASURE_REPRESENTATION_ITEM()MEASURE_WITH_UNIT(LENGTH_MEASURE(0.004),#96)REPRESENTATION_ITEM(''));
#304=FLATNESS_TOLERANCE('inch','',#303,#300);
#310=ANGULAR_SIZE(#300,'angle',.EQUAL.);
#311=(MEASURE_REPRESENTATION_ITEM()MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(90.),#86)REPRESENTATION_ITEM(''));
#312=SHAPE_DIMENSION_REPRESENTATION('',(#311),#95);
#313=DIMENSIONAL_CHARACTERISTIC_REPRESENTATION(#310,#312);
",
        cone_in("#95")
    );
    let import = ogeom_io::read_step(&step(&body), T).unwrap();
    let pmi = import.document.pmi();
    let magnitudes: Vec<(&str, f64)> = pmi
        .tolerances
        .iter()
        .map(|t| (t.name.as_str(), t.magnitude))
        .collect();
    assert_eq!(magnitudes, [("mm", 0.1), ("inch", 0.004 * INCH)]);
    assert_eq!(pmi.dimensions.len(), 1, "{:?}", import.report.warnings);
    assert_eq!(pmi.dimensions[0].kind, MeasureKind::Angle);
    assert_eq!(pmi.dimensions[0].values, [90.0 * DEGREE]);
}

/// A measure naming no unit this reads takes the file's unit where every
/// context states the same, and is left out with a warning naming it where
/// they differ: no scale is guessed.
#[test]
fn a_measure_with_no_unit_that_reads_is_read_only_where_the_units_agree() {
    let tolerance = "\
#300=SHAPE_ASPECT('','',$,.T.);
#301=(LENGTH_MEASURE_WITH_UNIT()MEASURE_REPRESENTATION_ITEM()MEASURE_WITH_UNIT(LENGTH_MEASURE(0.1),#1)REPRESENTATION_ITEM(''));
#302=FLATNESS_TOLERANCE('loose','',#301,#300);
";
    let agree = format!("{}{tolerance}", cone_in("#95"));
    let import = ogeom_io::read_step(&step(&agree), T).unwrap();
    let magnitudes: Vec<f64> = import
        .document
        .pmi()
        .tolerances
        .iter()
        .map(|t| t.magnitude)
        .collect();
    assert_eq!(magnitudes, [0.1 * INCH], "{:?}", import.report.warnings);

    let differ = format!(
        "{}#81=SHAPE_REPRESENTATION('',(#4),#90);\n{tolerance}",
        cone_in("#95")
    );
    let import = ogeom_io::read_step(&step(&differ), T).unwrap();
    assert!(import.document.pmi().tolerances.is_empty());
    let expected = "#302: geometric tolerance 'loose' is left out: its magnitude #301 names #1, \
                    which states no length scale this reads, and the file's contexts state \
                    different length units";
    assert!(
        import.report.warnings.iter().any(|w| w == expected),
        "{expected}\n{:?}",
        import.report.warnings
    );
}

/// A datum target's placement is in the units of its own representation,
/// here inches beside a cone in millimetres: `(1,2,3)` is
/// `(25.4,50.8,76.2)`; its diameter, 5 millimetres by the unit it names,
/// is 5. A placement two representations in different units list leaves
/// its target out with a warning naming both.
#[test]
fn a_datum_target_is_placed_in_its_representation_s_units() {
    let body = format!(
        "{}\
#400=PRODUCT_DEFINITION_SHAPE('','',$);
#401=PLACED_DATUM_TARGET_FEATURE('','circle',#400,.T.,'A1');
#402=PROPERTY_DEFINITION('','',#401);
#403=CARTESIAN_POINT('',(1.,2.,3.));
#404=AXIS2_PLACEMENT_3D('orientation',#403,#2,#3);
#405=(LENGTH_MEASURE_WITH_UNIT()MEASURE_REPRESENTATION_ITEM()MEASURE_WITH_UNIT(LENGTH_MEASURE(5.),#91)REPRESENTATION_ITEM('target diameter'));
#406=SHAPE_REPRESENTATION_WITH_PARAMETERS('A1',(#404,#405),#95);
#407=SHAPE_DEFINITION_REPRESENTATION(#402,#406);
#411=PLACED_DATUM_TARGET_FEATURE('','point',#400,.T.,'B1');
#412=PROPERTY_DEFINITION('','',#411);
#413=AXIS2_PLACEMENT_3D('orientation',#403,#2,#3);
#414=SHAPE_REPRESENTATION_WITH_PARAMETERS('B1',(#413),#95);
#415=SHAPE_DEFINITION_REPRESENTATION(#412,#414);
#416=SHAPE_REPRESENTATION('',(#413),#90);
#417=DATUM('','',#400,.F.,'A');
#418=DATUM('','',#400,.F.,'B');
",
        cone_in("#90")
    );
    let import = ogeom_io::read_step(&step(&body), T).unwrap();
    let targets = &import.document.pmi().targets;
    assert_eq!(targets.len(), 1, "{:?}", import.report.warnings);
    let target = &targets[0];
    assert_eq!(target.identifier(), "A1");
    assert_eq!(target.at, Point::new(INCH, 2.0 * INCH, 3.0 * INCH));
    assert_eq!(target.kind, DatumTargetKind::Circle { diameter: 5.0 });
    let expected = "#411: a datum target is left out: its placement #413 has no one unit: it is \
                    held by #414, in 25.4 mm per unit, and by #416, in 1 mm per unit";
    assert!(
        import.report.warnings.iter().any(|w| w == expected),
        "{expected}\n{:?}",
        import.report.warnings
    );
}

/// A callout and its annotation plane in a draughting model in inches,
/// beside a cone in millimetres, draw at 25.4 times their numbers: the
/// stroke to `(1,2,3)` ends at `(25.4,50.8,76.2)` and the plane at height
/// 1 stands at 25.4. A callout two models in different units list is left
/// out with a warning naming both.
#[test]
fn a_callout_is_drawn_in_its_draughting_model_s_units() {
    let body = format!(
        "{}\
#500=COORDINATES_LIST('c',2,((0.,0.,0.),(1.,2.,3.)));
#501=TESSELLATED_CURVE_SET('c',#500,((1,2)));
#502=TESSELLATED_GEOMETRIC_SET('c',(#501));
#503=TESSELLATED_ANNOTATION_OCCURRENCE('c',(),#502);
#504=DRAUGHTING_CALLOUT('c',(#503));
#505=CARTESIAN_POINT('',(0.,0.,1.));
#506=AXIS2_PLACEMENT_3D('',#505,#2,#3);
#507=PLANE('',#506);
#508=ANNOTATION_PLANE('',(),#507,(#504));
#509=DRAUGHTING_MODEL('',(#504,#508),#95);
#513=TESSELLATED_ANNOTATION_OCCURRENCE('twice',(),#502);
#514=DRAUGHTING_CALLOUT('twice',(#513));
#515=DRAUGHTING_MODEL('',(#514),#90);
#516=DRAUGHTING_MODEL('',(#514),#95);
",
        cone_in("#90")
    );
    let import = ogeom_io::read_step(&step(&body), T).unwrap();
    let callouts = &import.document.pmi().callouts;
    let names: Vec<&str> = callouts.iter().map(|c| c.name.as_str()).collect();
    assert_eq!(names, ["c"], "{:?}", import.report.warnings);
    assert_eq!(
        callouts[0].polylines,
        [vec![
            Point::ORIGIN,
            Point::new(INCH, 2.0 * INCH, 3.0 * INCH)
        ]]
    );
    assert_eq!(
        callouts[0].plane,
        Some(Frame::WORLD.with_origin(Point::new(0.0, 0.0, INCH)))
    );
    let expected = "#514: DRAUGHTING_CALLOUT 'twice' is left out: it is held by #515, in 1 mm per \
                    unit, and by #516, in 25.4 mm per unit";
    assert!(
        import.report.warnings.iter().any(|w| w == expected),
        "{expected}\n{:?}",
        import.report.warnings
    );
}
