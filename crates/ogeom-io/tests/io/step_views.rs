//! Saved views, callouts and datum systems read from hand-written AP242
//! text: the expected values are the literals the text states, and a view
//! or callout this cannot hold is left out with a warning while the rest of
//! the file still reads.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_core::Tolerances;
use ogeom_doc::ViewVolume;
use ogeom_geom::Curve3d as _;
use ogeom_math::{Direction, Frame, Plane, Point};

const T: Tolerances = Tolerances::millimetres();

/// A cone walked to its apex: two faces, the cone `#22` and the plane `#26`,
/// over the placement `#4` at the origin, with the world's axes.
const SOLID: &str = "#1=CARTESIAN_POINT('',(0.,0.,0.));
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
#99=(GEOMETRIC_REPRESENTATION_CONTEXT(3)REPRESENTATION_CONTEXT('',''));
";

fn step(body: &str) -> String {
    format!(
        "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\n\
         FILE_NAME('','',(''),(''),'','','');\n\
         FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF {{ 1 0 10303 442 1 1 4 }}'));\n\
         ENDSEC;\nDATA;\n{SOLID}{body}ENDSEC;\nEND-ISO-10303-21;\n"
    )
}

/// The volume `#105` states: a central projection from `(0,0,10)` through
/// a 12 by 8 window at `(-6,-4,2)`, clipped front and back.
const VOLUME: &str = "#101=CARTESIAN_POINT('',(0.,0.,10.));
#102=CARTESIAN_POINT('',(-6.,-4.,2.));
#103=AXIS2_PLACEMENT_3D('',#102,#2,#3);
#104=PLANAR_BOX('',12.,8.,#103);
#105=VIEW_VOLUME(.CENTRAL.,#101,2.,5.,.T.,-3.,.T.,.F.,#104);
";

fn stated_volume() -> ViewVolume {
    ViewVolume {
        central: true,
        projection_point: Point::new(0.0, 0.0, 10.0),
        window: Frame::WORLD.with_origin(Point::new(-6.0, -4.0, 2.0)),
        width: 12.0,
        height: 8.0,
        front: 5.0,
        back: -3.0,
        clip_front: true,
        clip_back: true,
        clip_sides: false,
    }
}

/// Every legal camera form reads, and each view that cannot be read is
/// skipped on its own with a warning naming its draughting model, while
/// the solid and every other view still read.
#[test]
fn each_saved_view_reads_or_is_skipped_on_its_own() {
    let views = "\
#110=(CAMERA_MODEL()CAMERA_MODEL_D3(#4,#105)GEOMETRIC_REPRESENTATION_ITEM()REPRESENTATION_ITEM('complex'));
#111=DRAUGHTING_MODEL('complex',(#110),#99);
#112=CAMERA_MODEL_D3_WITH_HLHSR('hlhsr',#4,#105,.T.);
#113=DRAUGHTING_MODEL('hlhsr',(#112),#99);
#114=PLANE('',#4);
#115=(CAMERA_MODEL()CAMERA_MODEL_D3(#4,#105)CAMERA_MODEL_D3_MULTI_CLIPPING((#114))GEOMETRIC_REPRESENTATION_ITEM()REPRESENTATION_ITEM('section'));
#116=DRAUGHTING_MODEL('section',(#115),#99);
#117=CARTESIAN_POINT('',(0.,0.,1.));
#118=AXIS2_PLACEMENT_3D('',#117,#2,#3);
#119=PLANE('',#118);
#120=CAMERA_MODEL_D3_MULTI_CLIPPING('two planes',#4,#105,(#114,#119));
#121=DRAUGHTING_MODEL('two planes',(#120),#99);
#122=CAMERA_MODEL_D3_MULTI_CLIPPING_UNION('',(#114,#119));
#123=CAMERA_MODEL_D3_MULTI_CLIPPING('union',#4,#105,(#122));
#124=DRAUGHTING_MODEL('union',(#123),#99);
#125=CARTESIAN_POINT('',(-5.,-5.));
#126=DIRECTION('',(0.,1.));
#127=AXIS2_PLACEMENT_2D('',#125,#126);
#128=PLANAR_BOX('',10.,10.,#127);
#129=VIEW_VOLUME(.PARALLEL.,#1,3.,0.,.F.,0.,.F.,.F.,#128);
#130=CAMERA_MODEL_D3('flat',#4,#129);
#131=DRAUGHTING_MODEL('flat',(#130),#99);
#132=VIEW_VOLUME(.CENTRAL.,#101,2.0000000000000004,5.,.T.,-3.,.T.,.F.,#104);
#133=CAMERA_MODEL_D3('rounded',#4,#132);
#134=DRAUGHTING_MODEL('rounded',(#133),#99);
#135=VIEW_VOLUME(.CENTRAL.,#101,3.,5.,.T.,-3.,.T.,.F.,#104);
#136=CAMERA_MODEL_D3('apart',#4,#135);
#137=DRAUGHTING_MODEL('apart',(#136),#99);
#138=PLANAR_BOX('',-12.,8.,#103);
#139=VIEW_VOLUME(.CENTRAL.,#101,2.,5.,.T.,-3.,.T.,.F.,#138);
#140=CAMERA_MODEL_D3('negative',#4,#139);
#141=DRAUGHTING_MODEL('negative',(#140),#99);
#142=AXIS2_PLACEMENT_3D('',#102,#3,#2);
#143=PLANAR_BOX('',12.,8.,#142);
#144=VIEW_VOLUME(.CENTRAL.,#101,2.,5.,.T.,-3.,.T.,.F.,#143);
#145=CAMERA_MODEL_D3('tilted',#4,#144);
#146=DRAUGHTING_MODEL('tilted',(#145),#99);
#147=CAMERA_MODEL_D3('dangling',#4,#105);
#148=DRAUGHTING_MODEL('dangling',(#147,#999),#99);
#149=CAMERA_MODEL_D3('mapped',#4,#105);
#150=SHAPE_REPRESENTATION('',(#4),#99);
#151=CAMERA_USAGE(#149,#150);
#152=MAPPED_ITEM('',#151,#4);
#153=DRAUGHTING_MODEL('mapped',(#152),#99);
#154=CAMERA_MODEL_D3('broken',#998,#105);
#155=DRAUGHTING_MODEL('broken',(#154),#99);
#156=CAMERA_MODEL_D3_MULTI_CLIPPING('wrong clip',#4,#105,(#1));
#157=DRAUGHTING_MODEL('wrong clip',(#156),#99);
";
    let import = ogeom_io::read_step(&step(&format!("{VOLUME}{views}")), T).unwrap();
    assert_eq!(
        import.solids.len(),
        1,
        "the views never take the solid down"
    );
    let document = &import.document;
    let names: Vec<&str> = document.views().iter().map(|v| v.name.as_str()).collect();
    assert_eq!(
        names,
        [
            "complex",
            "hlhsr",
            "section",
            "two planes",
            "union",
            "flat",
            "rounded",
            "dangling",
            "mapped"
        ]
    );
    let warnings = &import.report.warnings;
    let warned = |needle: &str| warnings.iter().any(|w| w.contains(needle));
    for skipped in ["#137:", "#141:", "#146:", "#155:", "#157:"] {
        assert!(
            warned(&format!("{skipped} a saved view is not read")),
            "{skipped} {warnings:?}"
        );
    }
    assert!(
        warned("#120: view 'two planes' clips by several planes"),
        "{warnings:?}"
    );
    assert!(
        warned("#123: view 'union' clips by several planes"),
        "{warnings:?}"
    );
    assert!(warned("names #999, which does not exist"), "{warnings:?}");

    let at = |name: &str| names.iter().position(|n| *n == name).unwrap();
    for name in [
        "complex",
        "hlhsr",
        "section",
        "two planes",
        "union",
        "dangling",
        "mapped",
    ] {
        let i = at(name);
        assert_eq!(document.views()[i].frame, Frame::WORLD, "{name}");
        assert_eq!(document.view_volume(i), Some(&stated_volume()), "{name}");
    }
    assert_eq!(
        document.views()[at("section")].clipping,
        Some(Plane::new(Frame::WORLD))
    );
    for name in ["complex", "hlhsr", "two planes", "union", "mapped"] {
        assert_eq!(document.views()[at(name)].clipping, None, "{name}");
    }
    // A planar window lies in the view plane, its X along the 2D axis.
    let flat = document.view_volume(at("flat")).unwrap();
    let expected = Frame::new(Point::new(-5.0, -5.0, 3.0), Direction::Z, Direction::Y, T).unwrap();
    assert_eq!(flat.window, expected);
    assert_eq!((flat.width, flat.height, flat.central), (10.0, 10.0, false));
    // One unit in the last place apart is one coordinate; the window's own
    // literal is the one kept.
    let rounded = document.view_volume(at("rounded")).unwrap();
    assert_eq!(rounded.window.origin().z, 2.0);
}

/// A note about a parent aspect is about the aspects it is made of,
/// followed from relating to related: two children give the two faces,
/// and a note about one child is about that child's face alone, not its
/// sibling's reached back through the parent.
#[test]
fn a_note_reads_the_faces_of_its_aspects_parts() {
    let body = "\
#300=SHAPE_ASPECT('','',$,.T.);
#301=SHAPE_ASPECT('','',$,.T.);
#302=SHAPE_ASPECT('','',$,.T.);
#303=SHAPE_ASPECT_RELATIONSHIP('','',#300,#301);
#304=SHAPE_ASPECT_RELATIONSHIP('','',#300,#302);
#305=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#301,$,#22);
#306=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#302,$,#26);
#307=TEXT_LITERAL('','both faces',#4,'baseline left',.RIGHT.,$);
#308=ANNOTATION_TEXT_OCCURRENCE('',(),#307);
#309=DRAUGHTING_CALLOUT('both',(#308));
#310=DRAUGHTING_MODEL_ITEM_ASSOCIATION('','',#300,$,#309);
#311=TEXT_LITERAL('','the cone',#4,'baseline left',.RIGHT.,$);
#312=ANNOTATION_TEXT_OCCURRENCE('',(),#311);
#313=DRAUGHTING_CALLOUT('one',(#312));
#314=DRAUGHTING_MODEL_ITEM_ASSOCIATION('','',#301,$,#313);
";
    let import = ogeom_io::read_step(&step(body), T).unwrap();
    let face = |id: u64| {
        import
            .faces
            .iter()
            .find(|(entity, _)| *entity == id)
            .unwrap()
            .1
            .node()
    };
    let callouts = &import.document.pmi().callouts;
    let items = |name: &str| {
        let mut items = callouts
            .iter()
            .find(|c| c.name == name)
            .unwrap()
            .items
            .clone();
        items.sort_unstable();
        items
    };
    let mut both = vec![face(22), face(26)];
    both.sort_unstable();
    assert_eq!(items("both"), both);
    assert_eq!(items("one"), [face(22)]);
}

/// A callout that draws nothing this reads is left out with a warning,
/// on an annotation plane or not; the one beside it with words stays.
#[test]
fn a_callout_drawing_nothing_is_left_out_with_a_warning() {
    let body = "\
#200=DRAUGHTING_CALLOUT('empty',());
#201=PLANE('',#4);
#202=ANNOTATION_PLANE('',(),#201,(#200,#205));
#203=TEXT_LITERAL('','hello',#4,'baseline left',.RIGHT.,$);
#204=ANNOTATION_TEXT_OCCURRENCE('',(),#203);
#205=DRAUGHTING_CALLOUT('words',(#204));
#206=DRAUGHTING_CALLOUT('loose',(#28));
";
    let import = ogeom_io::read_step(&step(body), T).unwrap();
    let callouts = &import.document.pmi().callouts;
    assert_eq!(callouts.len(), 1);
    assert_eq!(callouts[0].text.as_deref(), Some("hello"));
    assert_eq!(callouts[0].plane, Some(Frame::WORLD));
    for id in ["#200:", "#206:"] {
        assert!(
            import
                .report
                .warnings
                .iter()
                .any(|w| w.starts_with(id) && w.contains("is left out")),
            "{id} {:?}",
            import.report.warnings
        );
    }
}

/// A common datum in a datum system's compartment keeps every element,
/// whether its typed list is written with its own parentheses or with the
/// elements as the typed value's arguments.
#[test]
fn a_common_datum_list_keeps_every_element() {
    let body = |list: &str| {
        format!(
            "\
#400=DATUM('','',$,.F.,'A');
#401=DATUM('','',$,.F.,'B');
#402=DATUM('','',$,.F.,'C');
#403=DATUM_REFERENCE_ELEMENT('',$,$,.F.,#400,$);
#404=DATUM_REFERENCE_ELEMENT('',$,$,.F.,#401,$);
#405=DATUM_REFERENCE_ELEMENT('',$,$,.F.,#402,$);
#406=DATUM_REFERENCE_COMPARTMENT('',$,$,.F.,COMMON_DATUM_LIST({list}),$);
#407=DATUM_SYSTEM('',$,$,.F.,(#406));
#408=(LENGTH_MEASURE_WITH_UNIT()MEASURE_REPRESENTATION_ITEM()MEASURE_WITH_UNIT(LENGTH_MEASURE(0.1),$)REPRESENTATION_ITEM(''));
#409=PERPENDICULARITY_TOLERANCE('perp','',#408,$,(#407));
"
        )
    };
    for list in ["(#403,#404,#405)", "#403,#404,#405"] {
        let import = ogeom_io::read_step(&step(&body(list)), T).unwrap();
        let tolerances = &import.document.pmi().tolerances;
        assert_eq!(tolerances.len(), 1, "{list}");
        let labels: Vec<&str> = tolerances[0]
            .datums
            .iter()
            .map(|d| d.label.as_str())
            .collect();
        assert_eq!(labels, ["A-B-C"], "{list}");
    }
}

/// A camera a mapped item places reads in each form the schema allows: a
/// camera image, simple or complex, scaled or not, shown in a box that
/// moves nothing, and a plain mapped item, its source and target read
/// from the mapped item's own part where it is complex. A target
/// placement carries the camera and its section plane with it: here to
/// `(1,2,3)` turned a quarter turn about Z, which takes the camera at
/// `(4,0,0)` looking along X with its X along Y to `(1,6,3)` looking along
/// Y with its X along -X, and the plane through `(0,0,1)` to `(1,2,4)`.
/// A mapping this cannot follow leaves its view out with a warning naming
/// what is wrong, a camera warning where the item maps a camera usage.
#[test]
fn a_mapped_camera_reads_in_every_form() {
    let body = "\
#300=CAMERA_MODEL_D3('cam',#4,#105);
#301=SHAPE_REPRESENTATION('',(#4),#99);
#302=CAMERA_USAGE(#300,#301);
#303=PLANAR_BOX('',10.,10.,#4);
#310=CAMERA_IMAGE('',#302,#303);
#311=DRAUGHTING_MODEL('simple image',(#310),#99);
#312=(CAMERA_IMAGE()GEOMETRIC_REPRESENTATION_ITEM()MAPPED_ITEM(#302,#303)REPRESENTATION_ITEM(''));
#313=DRAUGHTING_MODEL('complex image',(#312),#99);
#314=CAMERA_IMAGE_3D_WITH_SCALE('',#302,#303);
#315=DRAUGHTING_MODEL('simple scaled',(#314),#99);
#316=(CAMERA_IMAGE()CAMERA_IMAGE_3D_WITH_SCALE()GEOMETRIC_REPRESENTATION_ITEM()MAPPED_ITEM(#302,#303)REPRESENTATION_ITEM(''));
#317=DRAUGHTING_MODEL('complex scaled',(#316),#99);
#318=(GEOMETRIC_REPRESENTATION_ITEM()MAPPED_ITEM(#302,#4)REPRESENTATION_ITEM(''));
#319=DRAUGHTING_MODEL('complex mapped',(#318),#99);
#320=CARTESIAN_POINT('',(1.,2.,3.));
#321=DIRECTION('',(0.,1.,0.));
#322=AXIS2_PLACEMENT_3D('',#320,#2,#321);
#323=CARTESIAN_POINT('',(4.,0.,0.));
#324=AXIS2_PLACEMENT_3D('',#323,#3,#321);
#325=CARTESIAN_POINT('',(0.,0.,1.));
#326=AXIS2_PLACEMENT_3D('',#325,#2,#3);
#327=PLANE('',#326);
#328=CAMERA_MODEL_D3_MULTI_CLIPPING('moved',#324,#105,(#327));
#329=CAMERA_USAGE(#328,#301);
#330=MAPPED_ITEM('',#329,#322);
#331=DRAUGHTING_MODEL('moved',(#330),#99);
#332=AXIS2_PLACEMENT_3D('',#1,$,$);
#333=MAPPED_ITEM('',#302,#332);
#334=DRAUGHTING_MODEL('both',(#300,#333),#99);
#335=AXIS2_PLACEMENT_3D('',#320,$,$);
#336=MAPPED_ITEM('',#302,#335);
#337=DRAUGHTING_MODEL('shifted',(#336),#99);
#340=MAPPED_ITEM('',#997,#4);
#341=DRAUGHTING_MODEL('no source',(#340),#99);
#342=CAMERA_USAGE(#996,#301);
#343=MAPPED_ITEM('',#342,#4);
#344=DRAUGHTING_MODEL('no origin',(#343),#99);
#345=MAPPED_ITEM('',#302,#995);
#346=DRAUGHTING_MODEL('no target',(#345),#99);
#347=MAPPED_ITEM('',#302,#1);
#348=DRAUGHTING_MODEL('point target',(#347),#99);
#349=MAPPED_ITEM('',#302,#303);
#350=DRAUGHTING_MODEL('boxed item',(#349),#99);
#351=CAMERA_USAGE(#300,#353);
#352=MAPPED_ITEM('',#351,#4);
#353=DRAUGHTING_MODEL('cyclic',(#352),#99);
";
    let import = ogeom_io::read_step(&step(&format!("{VOLUME}{body}")), T).unwrap();
    assert_eq!(import.solids.len(), 1);
    let document = &import.document;
    let names: Vec<&str> = document.views().iter().map(|v| v.name.as_str()).collect();
    assert_eq!(
        names,
        [
            "simple image",
            "complex image",
            "simple scaled",
            "complex scaled",
            "complex mapped",
            "moved",
            "both",
            "shifted"
        ]
    );
    for (i, name) in names.iter().enumerate().take(5) {
        assert_eq!(document.views()[i].frame, Frame::WORLD, "{name}");
        assert_eq!(document.view_volume(i), Some(&stated_volume()), "{name}");
    }
    let moved = &document.views()[5];
    let expected = Frame::new(Point::new(1.0, 6.0, 3.0), Direction::Y, -Direction::X, T).unwrap();
    assert_eq!(moved.frame, expected);
    let section = Frame::new(Point::new(1.0, 2.0, 4.0), Direction::Z, Direction::Y, T).unwrap();
    assert_eq!(moved.clipping, Some(Plane::new(section)));
    assert_eq!(document.view_volume(5), Some(&stated_volume()));
    // A placement without a reference direction takes X: at the origin it
    // is the world's own, the same camera the model also holds directly,
    // and elsewhere it moves the camera without turning it.
    assert_eq!(document.views()[6].frame, Frame::WORLD);
    assert_eq!(
        document.views()[7].frame,
        Frame::WORLD.with_origin(Point::new(1.0, 2.0, 3.0))
    );

    let warnings = &import.report.warnings;
    for (id, view, why) in [
        (
            "#343",
            "no origin",
            "maps origin #996, which does not exist",
        ),
        (
            "#345",
            "no target",
            "names mapping target #995, which does not exist",
        ),
        (
            "#347",
            "point target",
            "maps its camera onto #1, a CARTESIAN_POINT",
        ),
        (
            "#349",
            "boxed item",
            "maps its camera onto #303, a PLANAR_BOX",
        ),
        (
            "#352",
            "cyclic",
            "maps its camera through #351 into the view's own model",
        ),
    ] {
        let expected =
            format!("{id}: the mapped camera of view '{view}' is not read: the item {why}");
        assert!(
            warnings.iter().any(|w| w.starts_with(&expected)),
            "{expected}\n{warnings:?}"
        );
    }
    // A plain mapped item whose source is missing is no known camera's.
    let expected = "#340: a mapped item of view 'no source' is left out: the item names \
                    mapping source #997, which does not exist";
    assert!(warnings.iter().any(|w| w == expected), "{warnings:?}");
}

/// A transformation operator a mapped item names as its target carries a
/// camera as the placement of the same motion does: axis1 `Y`, axis2 `-X`
/// and axis3 `Z` at `(1,2,3)` take the camera at `(4,0,0)` looking along X
/// with its X along Y to `(1,6,3)` looking along Y with its X along -X,
/// written as one entity or as a complex instance. An operator that
/// mirrors (axis2 `X`) or scales leaves its view out with a camera warning.
#[test]
fn a_camera_mapped_through_a_transformation_operator_reads_as_its_motion() {
    let body = "\
#301=SHAPE_REPRESENTATION('',(#4),#99);
#320=CARTESIAN_POINT('',(1.,2.,3.));
#321=DIRECTION('',(0.,1.,0.));
#323=CARTESIAN_POINT('',(4.,0.,0.));
#324=AXIS2_PLACEMENT_3D('',#323,#3,#321);
#325=CARTESIAN_POINT('',(0.,0.,1.));
#326=AXIS2_PLACEMENT_3D('',#325,#2,#3);
#327=PLANE('',#326);
#328=CAMERA_MODEL_D3_MULTI_CLIPPING('moved',#324,#105,(#327));
#329=CAMERA_USAGE(#328,#301);
#360=DIRECTION('',(-1.,0.,0.));
#361=CARTESIAN_TRANSFORMATION_OPERATOR_3D('','',$,#321,#360,#320,$,#2);
#362=MAPPED_ITEM('',#329,#361);
#363=DRAUGHTING_MODEL('operator',(#362),#99);
#364=(CARTESIAN_TRANSFORMATION_OPERATOR(#321,#360,#320,1.)CARTESIAN_TRANSFORMATION_OPERATOR_3D(#2)\
FUNCTIONALLY_DEFINED_TRANSFORMATION('','')GEOMETRIC_REPRESENTATION_ITEM()REPRESENTATION_ITEM(''));
#365=MAPPED_ITEM('',#329,#364);
#366=DRAUGHTING_MODEL('complex operator',(#365),#99);
#367=CARTESIAN_TRANSFORMATION_OPERATOR_3D('','',$,#321,#3,#320,$,#2);
#368=MAPPED_ITEM('',#329,#367);
#369=DRAUGHTING_MODEL('mirrored',(#368),#99);
#370=CARTESIAN_TRANSFORMATION_OPERATOR_3D('','',$,#321,#360,#320,2.,#2);
#371=MAPPED_ITEM('',#329,#370);
#372=DRAUGHTING_MODEL('scaled',(#371),#99);
";
    let import = ogeom_io::read_step(&step(&format!("{VOLUME}{body}")), T).unwrap();
    let document = &import.document;
    let names: Vec<&str> = document.views().iter().map(|v| v.name.as_str()).collect();
    assert_eq!(names, ["operator", "complex operator"]);
    let expected = Frame::new(Point::new(1.0, 6.0, 3.0), Direction::Y, -Direction::X, T).unwrap();
    let section = Frame::new(Point::new(1.0, 2.0, 4.0), Direction::Z, Direction::Y, T).unwrap();
    for (i, view) in document.views().iter().enumerate() {
        assert_eq!(view.frame, expected, "{}", view.name);
        assert_eq!(view.clipping, Some(Plane::new(section)), "{}", view.name);
        assert_eq!(
            document.view_volume(i),
            Some(&stated_volume()),
            "{}",
            view.name
        );
    }
    let warnings = &import.report.warnings;
    for (id, view, target) in [("#368", "mirrored", "#367"), ("#371", "scaled", "#370")] {
        let expected = format!(
            "{id}: the mapped camera of view '{view}' is not read: the item maps its camera \
             through {target}, a transformation operator that mirrors or scales, which a \
             camera's placement cannot hold"
        );
        assert!(warnings.contains(&expected), "{expected}\n{warnings:?}");
    }
}

/// A plane, a 2D placement, a planar box and an annotation plane read the
/// same written as one entity or as a complex instance of their parts,
/// whose attributes sit in the part of the entity that declares them.
#[test]
fn complex_planes_placements_and_boxes_read_as_simple_ones() {
    let body = "\
#325=CARTESIAN_POINT('',(0.,0.,1.));
#326=AXIS2_PLACEMENT_3D('',#325,#2,#3);
#327=PLANE('',#326);
#360=(ELEMENTARY_SURFACE(#326)GEOMETRIC_REPRESENTATION_ITEM()PLANE()REPRESENTATION_ITEM('')SURFACE());
#361=CAMERA_MODEL_D3_MULTI_CLIPPING('complex plane',#4,#105,(#360));
#362=DRAUGHTING_MODEL('complex plane',(#361),#99);
#363=CAMERA_MODEL_D3_MULTI_CLIPPING('simple plane',#4,#105,(#327));
#364=DRAUGHTING_MODEL('simple plane',(#363),#99);
#365=(GEOMETRIC_REPRESENTATION_ITEM()PLANAR_BOX(#103)PLANAR_EXTENT(12.,8.)REPRESENTATION_ITEM(''));
#366=VIEW_VOLUME(.CENTRAL.,#101,2.,5.,.T.,-3.,.T.,.F.,#365);
#367=CAMERA_MODEL_D3('complex box',#4,#366);
#368=DRAUGHTING_MODEL('complex box',(#367),#99);
#369=CAMERA_MODEL_D3('simple box',#4,#105);
#370=DRAUGHTING_MODEL('simple box',(#369),#99);
#371=CARTESIAN_POINT('',(-5.,-5.));
#372=DIRECTION('',(0.,1.));
#373=(AXIS2_PLACEMENT_2D(#372)GEOMETRIC_REPRESENTATION_ITEM()PLACEMENT(#371)REPRESENTATION_ITEM(''));
#374=AXIS2_PLACEMENT_2D('',#371,#372);
#375=PLANAR_BOX('',10.,10.,#373);
#376=PLANAR_BOX('',10.,10.,#374);
#377=VIEW_VOLUME(.PARALLEL.,#1,3.,0.,.F.,0.,.F.,.F.,#375);
#378=VIEW_VOLUME(.PARALLEL.,#1,3.,0.,.F.,0.,.F.,.F.,#376);
#379=CAMERA_MODEL_D3('complex 2d',#4,#377);
#380=DRAUGHTING_MODEL('complex 2d',(#379),#99);
#381=CAMERA_MODEL_D3('simple 2d',#4,#378);
#382=DRAUGHTING_MODEL('simple 2d',(#381),#99);
#383=TEXT_LITERAL('','simple',#4,'baseline left',.RIGHT.,$);
#384=ANNOTATION_TEXT_OCCURRENCE('',(),#383);
#385=DRAUGHTING_CALLOUT('simple',(#384));
#386=ANNOTATION_PLANE('',(),#327,(#385));
#387=TEXT_LITERAL('','complex',#4,'baseline left',.RIGHT.,$);
#388=(ANNOTATION_OCCURRENCE()ANNOTATION_TEXT_OCCURRENCE()GEOMETRIC_REPRESENTATION_ITEM()REPRESENTATION_ITEM('')STYLED_ITEM((),#387));
#389=DRAUGHTING_CALLOUT('complex',(#388));
#390=(ANNOTATION_OCCURRENCE()ANNOTATION_PLANE((#389))GEOMETRIC_REPRESENTATION_ITEM()REPRESENTATION_ITEM('')STYLED_ITEM((),#360));
";
    let import = ogeom_io::read_step(&step(&format!("{VOLUME}{body}")), T).unwrap();
    assert!(
        import.report.warnings.iter().all(|w| !w.contains("view")),
        "{:?}",
        import.report.warnings
    );
    let document = &import.document;
    let view = |name: &str| {
        let i = document
            .views()
            .iter()
            .position(|v| v.name == name)
            .unwrap_or_else(|| panic!("no view '{name}'"));
        (&document.views()[i], document.view_volume(i))
    };
    let raised = Frame::new(Point::new(0.0, 0.0, 1.0), Direction::Z, Direction::X, T).unwrap();
    for name in ["simple plane", "complex plane"] {
        assert_eq!(view(name).0.clipping, Some(Plane::new(raised)), "{name}");
    }
    for name in ["simple box", "complex box"] {
        assert_eq!(view(name).1, Some(&stated_volume()), "{name}");
    }
    let flat = Frame::new(Point::new(-5.0, -5.0, 3.0), Direction::Z, Direction::Y, T).unwrap();
    for name in ["simple 2d", "complex 2d"] {
        let volume = view(name).1.unwrap();
        assert_eq!(volume.window, flat, "{name}");
        assert_eq!((volume.width, volume.height), (10.0, 10.0), "{name}");
    }
    let callouts = &document.pmi().callouts;
    let texts: Vec<Option<&str>> = callouts.iter().map(|c| c.text.as_deref()).collect();
    assert_eq!(texts, [Some("simple"), Some("complex")]);
    for callout in callouts {
        assert_eq!(callout.plane, Some(raised), "{:?}", callout.text);
    }
}

/// A placement that leaves out its reference direction takes the
/// standard's: X with its part along the axis taken off, or Y where the
/// axis runs along X. One such placement read for a camera and for an
/// annotation plane gives both the same frame. A placement without a
/// location, and a complex instance listing an entity twice, are refused
/// by name; a complex instance of one part reads that part's own
/// attributes.
#[test]
fn placements_take_the_standards_defaults_and_complex_instances_are_checked() {
    let body = "\
#400=DIRECTION('',(0.31,0.52,0.8));
#401=CARTESIAN_POINT('',(1.,2.,3.));
#402=AXIS2_PLACEMENT_3D('',#401,#400,$);
#403=CAMERA_MODEL_D3('c',#402,#105);
#404=DRAUGHTING_MODEL('tilted axis',(#403),#99);
#405=DIRECTION('',(-1.,0.,0.));
#406=AXIS2_PLACEMENT_3D('',#1,#405,$);
#407=CAMERA_MODEL_D3('c',#406,#105);
#408=DRAUGHTING_MODEL('along -x',(#407),#99);
#409=AXIS2_PLACEMENT_3D('',#1,$,$);
#410=CAMERA_MODEL_D3('c',#409,#105);
#411=DRAUGHTING_MODEL('shared',(#410),#99);
#412=PLANE('',#409);
#413=TEXT_LITERAL('','shared',#4,'baseline left',.RIGHT.,$);
#414=ANNOTATION_TEXT_OCCURRENCE('',(),#413);
#415=DRAUGHTING_CALLOUT('shared',(#414));
#416=ANNOTATION_PLANE('',(),#412,(#415));
#417=AXIS2_PLACEMENT_3D('',$,#2,#3);
#418=CAMERA_MODEL_D3('c',#417,#105);
#419=DRAUGHTING_MODEL('no location',(#418),#99);
#420=(CAMERA_MODEL_D3(#4,#105));
#421=DRAUGHTING_MODEL('one part',(#420),#99);
#422=(CAMERA_MODEL()CAMERA_MODEL_D3(#4,#105)CAMERA_MODEL_D3(#402,#105)GEOMETRIC_REPRESENTATION_ITEM()REPRESENTATION_ITEM('c'));
#423=DRAUGHTING_MODEL('two cameras in one',(#422),#99);
#424=(AXIS2_PLACEMENT_3D(#2,#3)GEOMETRIC_REPRESENTATION_ITEM()PLACEMENT(#1)PLACEMENT(#401)REPRESENTATION_ITEM(''));
#425=CAMERA_MODEL_D3('c',#424,#105);
#426=DRAUGHTING_MODEL('two locations',(#425),#99);
";
    let import = ogeom_io::read_step(&step(&format!("{VOLUME}{body}")), T).unwrap();
    let document = &import.document;
    let view = |name: &str| document.views().iter().find(|v| v.name == name);
    let names: Vec<&str> = document.views().iter().map(|v| v.name.as_str()).collect();
    assert_eq!(names, ["tilted axis", "along -x", "shared", "one part"]);

    // The axis (0.31, 0.52, 0.8) over its length, and X less its part
    // along it over that part's length.
    let length = (0.31f64 * 0.31 + 0.52 * 0.52 + 0.8 * 0.8).sqrt();
    let z = [0.31 / length, 0.52 / length, 0.8 / length];
    let off = [1.0 - z[0] * z[0], -z[0] * z[1], -z[0] * z[2]];
    let rest = (off[0] * off[0] + off[1] * off[1] + off[2] * off[2]).sqrt();
    let x = Direction::new(
        ogeom_math::Vector::new(off[0] / rest, off[1] / rest, off[2] / rest),
        T,
    )
    .unwrap();
    let z = Direction::new(ogeom_math::Vector::new(z[0], z[1], z[2]), T).unwrap();
    let tilted = Frame::new(Point::new(1.0, 2.0, 3.0), z, x, T).unwrap();
    assert!(view("tilted axis").unwrap().frame.is_equal(&tilted, T));
    let along = Frame::new(Point::ORIGIN, -Direction::X, Direction::Y, T).unwrap();
    assert_eq!(view("along -x").unwrap().frame, along);
    assert_eq!(view("shared").unwrap().frame, Frame::WORLD);
    let callout = &document.pmi().callouts[0];
    assert_eq!(callout.text.as_deref(), Some("shared"));
    assert_eq!(callout.plane, Some(Frame::WORLD));
    let one = document
        .views()
        .iter()
        .position(|v| v.name == "one part")
        .unwrap();
    assert_eq!(document.views()[one].frame, Frame::WORLD);
    assert_eq!(document.view_volume(one), Some(&stated_volume()));

    let warnings = &import.report.warnings;
    for expected in [
        "#417: an AXIS2_PLACEMENT_3D without a location",
        "#422: a complex instance with two CAMERA_MODEL_D3 parts",
        "#424: a complex instance with two PLACEMENT parts",
    ] {
        assert!(
            warnings.iter().any(|w| w.contains(expected)),
            "{expected}\n{warnings:?}"
        );
    }
}

/// A mapped camera is held to the schema. A camera image is shown in a
/// planar box of a positive size with a placement that reads, and a
/// camera usage maps from a camera; each is refused with a camera warning
/// naming the item otherwise. A mapped item that maps no camera usage is a
/// symbol: one naming a missing source gets a warning that is no camera's,
/// one with no origin or a placement for one gets none, and its view
/// still reads. A target within
/// the tolerance of the world's own frame, or of the frame another item
/// carries the same camera to, places the camera once.
#[test]
fn a_mapped_camera_is_held_to_the_schema() {
    let body = "\
#500=CAMERA_MODEL_D3('cam',#4,#105);
#501=SHAPE_REPRESENTATION('',(#4),#99);
#502=CAMERA_USAGE(#500,#501);
#503=CARTESIAN_POINT('',(10.,20.,30.));
#504=AXIS2_PLACEMENT_3D('',#503,#2,#3);
#505=CAMERA_IMAGE('',#502,#504);
#506=DRAUGHTING_MODEL('image on a placement',(#505),#99);
#507=PLANAR_BOX('',-10.,-8.,#4);
#508=CAMERA_IMAGE_3D_WITH_SCALE('',#502,#507);
#509=DRAUGHTING_MODEL('negative box',(#508),#99);
#510=PLANAR_BOX('',10.,8.,#999);
#511=CAMERA_IMAGE('',#502,#510);
#512=DRAUGHTING_MODEL('dangling box',(#511),#99);
#513=PLANAR_BOX('',10.,8.,#4);
#514=CAMERA_USAGE($,#501);
#515=CAMERA_IMAGE('',#514,#513);
#516=DRAUGHTING_MODEL('image without origin',(#515),#99);
#517=MAPPED_ITEM('',#514,#4);
#518=DRAUGHTING_MODEL('usage without origin',(#517),#99);
#519=MAPPED_ITEM('symbol',#999999,#4);
#520=REPRESENTATION_MAP($,#501);
#521=MAPPED_ITEM('',#520,#4);
#536=REPRESENTATION_MAP(#4,#501);
#537=MAPPED_ITEM('',#536,#4);
#522=DRAUGHTING_MODEL('bad symbol',(#500,#519,#521,#537),#99);
#523=DIRECTION('',(1.,1.E-16,0.));
#524=AXIS2_PLACEMENT_3D('',#1,#2,#523);
#525=MAPPED_ITEM('',#502,#524);
#526=CARTESIAN_POINT('',(1.E-12,0.,0.));
#527=AXIS2_PLACEMENT_3D('',#526,#2,#3);
#528=MAPPED_ITEM('',#502,#527);
#529=DRAUGHTING_MODEL('near the world',(#500,#525,#528),#99);
#530=AXIS2_PLACEMENT_3D('',#503,#2,#523);
#531=MAPPED_ITEM('',#502,#504);
#532=MAPPED_ITEM('',#502,#530);
#533=DRAUGHTING_MODEL('placed twice',(#531,#532),#99);
#534=CAMERA_IMAGE('',#502,#513);
#535=DRAUGHTING_MODEL('good image',(#534),#99);
";
    let import = ogeom_io::read_step(&step(&format!("{VOLUME}{body}")), T).unwrap();
    let document = &import.document;
    let names: Vec<&str> = document.views().iter().map(|v| v.name.as_str()).collect();
    assert_eq!(
        names,
        ["bad symbol", "near the world", "placed twice", "good image"]
    );
    for (i, frame) in [
        Frame::WORLD,
        Frame::WORLD,
        Frame::WORLD.with_origin(Point::new(10.0, 20.0, 30.0)),
        Frame::WORLD,
    ]
    .into_iter()
    .enumerate()
    {
        let read = document.views()[i].frame;
        assert!(read.is_equal(&frame, T), "{}: {read:?}", names[i]);
        assert_eq!(
            document.view_volume(i),
            Some(&stated_volume()),
            "{}",
            names[i]
        );
    }

    let warnings = &import.report.warnings;
    for (id, view, why) in [
        (
            "#505",
            "image on a placement",
            "shows its camera in #504, a AXIS2_PLACEMENT_3D, where an image needs a PLANAR_BOX",
        ),
        (
            "#508",
            "negative box",
            "shows its camera in PLANAR_BOX #507, which is not read: construction failed: \
             #507: a PLANAR_BOX without a positive size in X",
        ),
        (
            "#511",
            "dangling box",
            "shows its camera in PLANAR_BOX #510, which is not read: construction failed: \
             the file references #999, which does not exist",
        ),
        (
            "#515",
            "image without origin",
            "maps through #514, which names no origin",
        ),
        (
            "#517",
            "usage without origin",
            "maps through #514, which names no origin",
        ),
    ] {
        let expected =
            format!("{id}: the mapped camera of view '{view}' is not read: the item {why}");
        assert!(
            warnings.iter().any(|w| w.starts_with(&expected)),
            "{expected}\n{warnings:?}"
        );
    }
    let symbol = "#519: a mapped item of view 'bad symbol' is left out: the item names \
                  mapping source #999999, which does not exist";
    assert!(warnings.iter().any(|w| w == symbol), "{warnings:?}");
    for quiet in ["#519: the mapped camera", "#521", "#537"] {
        assert!(
            warnings.iter().all(|w| !w.starts_with(quiet)),
            "{quiet}\n{warnings:?}"
        );
    }
}

/// `body` in a file whose context `#98` assigns the length unit `#30`
/// written as `length`, radians and steradians, citing it from the
/// wireframe representation `#120` of the geometric curve set `#121`
/// holding `items`.
fn with_units(length: &str, items: &str, body: &str) -> String {
    step(&format!(
        "#30={length};
#31=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));
#32=(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT());
#98=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#30,#31,#32))REPRESENTATION_CONTEXT('',''));
#120=GEOMETRICALLY_BOUNDED_WIREFRAME_SHAPE_REPRESENTATION('',(#121),#98);
#121=GEOMETRIC_CURVE_SET('',({items}));
{body}"
    ))
}

const MILLIMETRE: &str = "(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))";
const METRE: &str = "(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT($,.METRE.))";

/// A placement without a reference direction takes the standard's first
/// projected axis: X less its part along the axis, Y only where the axis
/// is exactly X or -X. However near the axis runs to X, the answer is
/// that one, in a millimetre file and a metre file alike: for an axis
/// `(1, e, 0)` it is `(e, -1, 0)` over its length, and a quarter circle
/// on that placement runs from there to `-Z`. A camera and a circle
/// trimmed by its parameters both follow it.
#[test]
fn a_placement_near_x_takes_the_standards_reference_direction() {
    let half = core::f64::consts::FRAC_1_SQRT_2;
    // The axis as written, and the standard's X for it, worked by hand.
    let cases: [([f64; 3], [f64; 3]); 10] = [
        ([1.0, 1e-8, 0.0], [1e-8, -1.0, 0.0]),
        ([1.0, 1e-13, 0.0], [1e-13, -1.0, 0.0]),
        ([1.0, 0.0, 1e-8], [1e-8, 0.0, -1.0]),
        ([1.0, -1e-9, 1e-9], [2.0f64.sqrt() * 1e-9, half, -half]),
        ([-1.0, 0.0, 1e-8], [1e-8, 0.0, 1.0]),
        ([-1.0, 1e-8, 0.0], [1e-8, 1.0, 0.0]),
        ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        ([-1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        ([0.0, 0.6, 0.8], [1.0, 0.0, 0.0]),
        ([0.6, 0.0, 0.8], [0.8, 0.0, -0.6]),
    ];
    let close = |a: ogeom_math::Vector, b: [f64; 3], what: &str| {
        let off = [a.x - b[0], a.y - b[1], a.z - b[2]];
        assert!(
            off.iter().all(|d| d.abs() <= 1e-12),
            "{what}: read {a:?}, the standard's {b:?}"
        );
    };
    for (unit, per_mm) in [(MILLIMETRE, 1.0), (METRE, 1e-3)] {
        let mut body = String::new();
        let mut items = Vec::new();
        for (i, (axis, _)) in cases.iter().enumerate() {
            let at = 600 + 10 * i;
            body.push_str(&format!(
                "#{at}=DIRECTION('',({:?},{:?},{:?}));
#{}=AXIS2_PLACEMENT_3D('',#1,#{at},$);
#{}=CAMERA_MODEL_D3('c',#{},#105);
#{}=DRAUGHTING_MODEL('axis {i}',(#{}),#99);
#{}=CIRCLE('',#{},{:?});
#{}=TRIMMED_CURVE('arc {i}',#{},(PARAMETER_VALUE(0.)),(PARAMETER_VALUE(1.5707963267948966)),.T.,.PARAMETER.);
",
                axis[0],
                axis[1],
                axis[2],
                at + 1,
                at + 2,
                at + 1,
                at + 3,
                at + 2,
                at + 4,
                at + 1,
                5.0 * per_mm,
                at + 5,
                at + 4,
            ));
            items.push(format!("#{}", at + 5));
        }
        let text = with_units(unit, &items.join(","), &format!("{VOLUME}{body}"));
        let import = ogeom_io::read_step(&text, T).unwrap();
        let document = &import.document;
        let curve = |name: &str| {
            let found = document.construction().iter().find(|c| c.name == name);
            match &found.unwrap_or_else(|| panic!("{name}")).geometry {
                ogeom_doc::ConstructionGeometry::Curve { curve, range } => (curve.clone(), *range),
                other => panic!("{name}: {other:?}"),
            }
        };
        for (i, (axis, x)) in cases.iter().enumerate() {
            let what = format!("axis {axis:?}, {} per mm", per_mm);
            let view = document
                .views()
                .iter()
                .find(|v| v.name == format!("axis {i}"))
                .unwrap_or_else(|| panic!("{what}: {:?}", import.report.warnings));
            close(view.frame.x().vector(), *x, &what);
            // The quarter point lies along the axis crossed with X.
            let length = (axis[0] * axis[0] + axis[1] * axis[1] + axis[2] * axis[2]).sqrt();
            let z = [axis[0] / length, axis[1] / length, axis[2] / length];
            let y = [
                z[1] * x[2] - z[2] * x[1],
                z[2] * x[0] - z[0] * x[2],
                z[0] * x[1] - z[1] * x[0],
            ];
            let (arc, range) = curve(&format!("arc {i}"));
            let start = arc.point_at(range.0, T).unwrap().to_vector() / 5.0;
            let quarter = arc.point_at(range.1, T).unwrap().to_vector() / 5.0;
            close(start, *x, &format!("{what}: the arc's start"));
            close(quarter, y, &format!("{what}: the arc's end"));
        }
    }
}

/// Each entity of a complex instance has one part. A length unit listing
/// `SI_UNIT` twice states two scales, in either order, an angle unit
/// listing it twice two angles, and the context the shapes cite listing
/// its units twice two sets: each is refused by name, since the scale of
/// every length or angle follows from it. A context nothing cites, and a
/// unit no length or angle is read in, change nothing, wherever the
/// context lists it; such a unit is warned of. A geometric set listing an
/// entity twice is left out with a warning. One that nothing reads leaves
/// the file reading as it did.
#[test]
fn a_unit_context_or_set_listing_an_entity_twice_is_refused_where_read() {
    let point = "#130=CARTESIAN_POINT('p',(1.,2.,3.));";
    let refused = |text: &str, named: &str| {
        let error = ogeom_io::read_step(text, T).unwrap_err().to_string();
        assert!(error.contains(named), "{named}: {error}");
    };
    for unit in [
        "(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.)SI_UNIT($,.METRE.))",
        "(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT($,.METRE.)SI_UNIT(.MILLI.,.METRE.))",
    ] {
        refused(
            &with_units(unit, "#130", point),
            "#30: a complex instance with two SI_UNIT parts",
        );
    }
    let units = |context: &str, more: &str| {
        step(&format!(
            "#30={MILLIMETRE};
#31=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));
#32=(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT());
#33=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.)SI_UNIT($,.RADIAN.));
#34=(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT()SOLID_ANGLE_UNIT());
#35=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT($,.METRE.)SI_UNIT($,.METRE.));
#36={METRE};
#98={context};
#120=GEOMETRICALLY_BOUNDED_WIREFRAME_SHAPE_REPRESENTATION('',(#121),#98);
#121=GEOMETRIC_CURVE_SET('',(#130));
{point}{more}
"
        ))
    };
    refused(
        &units(
            "(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#30,#31,#32))\
             GLOBAL_UNIT_ASSIGNED_CONTEXT((#36,#31,#32))REPRESENTATION_CONTEXT('',''))",
            "",
        ),
        "#98: a complex instance with two GLOBAL_UNIT_ASSIGNED_CONTEXT parts",
    );
    refused(
        &units(
            "(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#30,#33,#32))\
             REPRESENTATION_CONTEXT('',''))",
            "",
        ),
        "#33: a complex instance with two SI_UNIT parts",
    );

    let point_in = |text: &str| {
        let import = ogeom_io::read_step(text, T).unwrap();
        let found = import
            .document
            .construction()
            .iter()
            .find_map(|c| match c.geometry {
                ogeom_doc::ConstructionGeometry::Point(p) => Some(p),
                _ => None,
            });
        (found.unwrap(), import.report.warnings)
    };
    let uncited = "\n#140=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#36,#31,#32))\
                   GLOBAL_UNIT_ASSIGNED_CONTEXT((#36,#31,#32))REPRESENTATION_CONTEXT('','')\
                   REPRESENTATION_CONTEXT('',''));";
    for assigned in ["#30,#31,#32", "#30,#32"] {
        let context = format!(
            "(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT(({assigned}))\
             REPRESENTATION_CONTEXT('',''))"
        );
        let (p, warnings) = point_in(&units(&context, uncited));
        assert_eq!(p, Point::new(1.0, 2.0, 3.0), "{assigned}");
        assert!(warnings.iter().all(|w| !w.contains("#140")), "{warnings:?}");
    }
    for (assigned, unread) in [("#34,#30,#31", "#34"), ("#30,#35,#31", "#35")] {
        let context = format!(
            "(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT(({assigned}))\
             REPRESENTATION_CONTEXT('',''))"
        );
        let (p, warnings) = point_in(&units(&context, ""));
        assert_eq!(p, Point::new(1.0, 2.0, 3.0), "{assigned}");
        let named = format!("{unread}: a complex instance with two ");
        assert_eq!(
            warnings.iter().filter(|w| w.contains(&named)).count(),
            1,
            "{assigned}: {warnings:?}"
        );
    }

    // The shapes' context states no unit: with a broken context cited from
    // elsewhere the length still comes from the shapes' where it states one,
    // and with none it comes, warned of, from one nothing cites.
    let cited = format!("{uncited}\n#141=DRAUGHTING_MODEL('',(),#140);");
    let context = "(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#30,#32))\
                   REPRESENTATION_CONTEXT('',''))";
    let (p, warnings) = point_in(&units(context, &cited));
    assert_eq!(p, Point::new(1.0, 2.0, 3.0));
    assert!(
        warnings
            .iter()
            .any(|w| w.contains("#140: a complex instance with two ")),
        "{warnings:?}"
    );
    let bare = "(GEOMETRIC_REPRESENTATION_CONTEXT(3)REPRESENTATION_CONTEXT('',''))";
    let metres = "\n#142=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#36,#31,#32))\
                  REPRESENTATION_CONTEXT('',''));";
    let (p, warnings) = point_in(&units(bare, metres));
    assert_eq!(p, Point::new(1000.0, 2000.0, 3000.0));
    assert!(
        warnings
            .iter()
            .any(|w| w.contains("#142: no context the file cites states a length unit")),
        "{warnings:?}"
    );

    // A metre file with a broken unit nothing assigns, and a broken set
    // beside a good point: the point reads in millimetres, the set does not.
    let body = point.to_owned()
        + "\n#150=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.)SI_UNIT(.MILLI.,.METRE.));\n\
           #151=CARTESIAN_POINT('q',(4.,5.,6.));\n\
           #152=(GEOMETRIC_SET('',(#151))GEOMETRIC_SET('',(#151)));\n\
           #153=GEOMETRICALLY_BOUNDED_WIREFRAME_SHAPE_REPRESENTATION('',(#152),#98);";
    let import = ogeom_io::read_step(&with_units(METRE, "#130", &body), T).unwrap();
    let points: Vec<(&str, Point)> = import
        .document
        .construction()
        .iter()
        .filter_map(|c| match c.geometry {
            ogeom_doc::ConstructionGeometry::Point(p) => Some((c.name.as_str(), p)),
            _ => None,
        })
        .collect();
    assert_eq!(points, [("p", Point::new(1000.0, 2000.0, 3000.0))]);
    let warning = "construction is not read: construction failed: #152: a complex instance \
                   with two GEOMETRIC_SET parts";
    assert!(
        import.report.warnings.iter().any(|w| w == warning),
        "{:?}",
        import.report.warnings
    );
}

/// Cameras a view holds twice are held to the first one found: two
/// targets within the tolerance of one another place one camera, whether
/// or not either lies within it of the world's frame, the first carrying
/// it; a run of targets each near the last but drifting from the first
/// holds two cameras and is refused by name.
#[test]
fn a_camera_held_twice_is_compared_with_the_first() {
    let body = "\
#500=CAMERA_MODEL_D3('cam',#4,#105);
#501=SHAPE_REPRESENTATION('',(#4),#99);
#502=CAMERA_USAGE(#500,#501);
#510=CARTESIAN_POINT('',(0.9E-7,0.,0.));
#511=CARTESIAN_POINT('',(1.5E-7,0.,0.));
#512=CARTESIAN_POINT('',(2.4E-7,0.,0.));
#513=CARTESIAN_POINT('',(3.3E-7,0.,0.));
#520=AXIS2_PLACEMENT_3D('',#510,#2,#3);
#521=AXIS2_PLACEMENT_3D('',#511,#2,#3);
#522=AXIS2_PLACEMENT_3D('',#512,#2,#3);
#523=AXIS2_PLACEMENT_3D('',#513,#2,#3);
#530=MAPPED_ITEM('',#502,#520);
#531=MAPPED_ITEM('',#502,#521);
#532=MAPPED_ITEM('',#502,#522);
#533=MAPPED_ITEM('',#502,#523);
#540=DRAUGHTING_MODEL('near, then past',(#530,#531),#99);
#541=DRAUGHTING_MODEL('past, then near',(#531,#530),#99);
#542=DRAUGHTING_MODEL('drifting',(#531,#532,#533),#99);
";
    let import = ogeom_io::read_step(&step(&format!("{VOLUME}{body}")), T).unwrap();
    let document = &import.document;
    let names: Vec<&str> = document.views().iter().map(|v| v.name.as_str()).collect();
    assert_eq!(names, ["near, then past", "past, then near"]);
    assert_eq!(document.views()[0].frame, Frame::WORLD);
    let past = Frame::WORLD.with_origin(Point::new(1.5e-7, 0.0, 0.0));
    assert!(document.views()[1].frame.is_equal(&past, T));
    assert!(!document.views()[1].frame.is_equal(&Frame::WORLD, T));
    let warnings = &import.report.warnings;
    assert!(
        warnings
            .iter()
            .any(|w| w.contains("DRAUGHTING_MODEL 'drifting' holds two cameras")),
        "{warnings:?}"
    );
}
