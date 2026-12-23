//! Malformed and hostile files: every reader answers with an error, never
//! a panic, a stack overflow or an allocation sized by a number in the file.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use crate::Refusal as _;
use ogeom_core::Tolerances;

const T: Tolerances = Tolerances::millimetres();

fn step(body: &str) -> String {
    format!(
        "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\n\
         FILE_NAME('','',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\n\
         ENDSEC;\nDATA;\n{body}\nENDSEC;\nEND-ISO-10303-21;\n"
    )
}

/// A solid whose face, edge and vertex entities each stop short of the
/// arguments they need.
#[test]
fn a_step_entity_with_too_few_arguments_is_refused() {
    let body = "#1=CARTESIAN_POINT('',(0.,0.,0.));\n#2=VERTEX_POINT('');\n\
                #7=EDGE_CURVE('',#2);\n#8=ORIENTED_EDGE('',*,*,#7,.T.);\n\
                #9=EDGE_LOOP('',(#8));\n#10=FACE_OUTER_BOUND('',#9,.T.);\n\
                #11=PLANE('');\n#12=ADVANCED_FACE('',(#10),#11,.T.);\n\
                #13=CLOSED_SHELL('',(#12));\n#14=MANIFOLD_SOLID_BREP('',#13);";
    assert!(ogeom_io::read_step(&step(body), T).is_err());
}

#[test]
fn a_step_shell_oriented_after_itself_is_refused() {
    let body = "#5=ORIENTED_CLOSED_SHELL('',*,#5,.T.);\n#6=MANIFOLD_SOLID_BREP('',#5);";
    assert!(ogeom_io::read_step(&step(body), T).is_err());
}

#[test]
fn a_step_offset_surface_of_itself_is_refused() {
    let body = "#1=OFFSET_SURFACE('',#1,1.,.F.);\n\
                #2=CARTESIAN_POINT('',(0.,0.,0.));\n#3=VERTEX_POINT('',#2);\n\
                #9=EDGE_LOOP('',());\n#10=FACE_OUTER_BOUND('',#9,.T.);\n\
                #12=ADVANCED_FACE('',(#10),#1,.T.);\n\
                #13=CLOSED_SHELL('',(#12));\n#14=MANIFOLD_SOLID_BREP('',#13);";
    assert!(ogeom_io::read_step(&step(body), T).is_err());
}

#[test]
fn deeply_nested_step_arguments_are_refused() {
    let deep = format!(
        "#1=CARTESIAN_POINT('',{}0{});",
        "(".repeat(100_000),
        ")".repeat(100_000)
    );
    assert!(ogeom_io::read_step(&step(&deep), T).is_err());
}

/// One instance numbered in the billions: the reader's bookkeeping must
/// not be sized by the number.
#[test]
fn a_step_id_in_the_billions_is_read_without_a_table_that_size() {
    let body = "#999999999999=CARTESIAN_POINT('',(0.,0.,0.));";
    assert!(ogeom_io::read_step(&step(body), T).is_err());
}

#[test]
fn a_negative_step_id_is_refused() {
    let body = "#-1=CARTESIAN_POINT('',(0.,0.,0.));";
    assert!(ogeom_io::read_step(&step(body), T).is_err());
}

/// A knot repeated a billion billion times, and a degree past any real
/// spline's.
#[test]
fn step_spline_counts_past_any_real_spline_are_refused() {
    let points = "#1=CARTESIAN_POINT('',(0.,0.,0.));\n#2=CARTESIAN_POINT('',(1.,0.,0.));\n";
    let knots = format!(
        "{points}#3=B_SPLINE_CURVE_WITH_KNOTS('',1,(#1,#2),.UNSPECIFIED.,.F.,.F.,\
         (1000000000000000000,2),(0.,1.),.UNSPECIFIED.);\n\
         #4=VERTEX_POINT('',#1);\n#5=VERTEX_POINT('',#2);\n\
         #6=EDGE_CURVE('',#4,#5,#3,.T.);\n#7=ORIENTED_EDGE('',*,*,#6,.T.);\n\
         #8=EDGE_LOOP('',(#7));\n#9=FACE_OUTER_BOUND('',#8,.T.);\n\
         #10=AXIS2_PLACEMENT_3D('',#1,$,$);\n#11=PLANE('',#10);\n\
         #12=ADVANCED_FACE('',(#9),#11,.T.);\n#13=CLOSED_SHELL('',(#12));\n\
         #14=MANIFOLD_SOLID_BREP('',#13);"
    );
    assert!(ogeom_io::read_step(&step(&knots), T).is_err());
    let degree = knots.replace("('',1,(#1,#2)", "('',1.E30,(#1,#2)");
    assert!(ogeom_io::read_step(&step(&degree), T).is_err());
}

/// A box's file with one of its points defined a second time, elsewhere:
/// Part 21 names each instance once, so the reader refuses the file by the
/// name rather than building the box on whichever definition came last.
#[test]
fn a_step_instance_defined_twice_is_refused_by_name() {
    let mut model = ogeom_topo::Model::new();
    let block = ogeom_algo::make_box(&mut model, ogeom_math::Frame::WORLD, (4.0, 3.0, 2.0), T)
        .unwrap()
        .shape;
    let mut document = ogeom_doc::Document::over(model);
    document.add_part("block", block);
    let text = ogeom_io::write_step(&document, T).unwrap();
    assert!(ogeom_io::read_step(&text, T).is_ok());

    let point = text
        .lines()
        .find(|line| line.contains("CARTESIAN_POINT") && line.starts_with('#'))
        .unwrap();
    let name = point.split('=').next().unwrap().trim();
    let again = format!("{name}=CARTESIAN_POINT('',(40.,30.,20.));");
    let twice = text.replacen("ENDSEC;\nEND-ISO", &format!("{again}\nENDSEC;\nEND-ISO"), 1);
    assert_ne!(twice, text);
    let message = ogeom_io::read_step(&twice, T).unwrap_err().to_string();
    assert!(message.contains(&format!("{name} ")), "{message}");
}

/// A `.brep` file holding `curves` and `surfaces`, records of the two
/// tables, and one vertex.
fn brep_tables(curves: &[&str], surfaces: &[&str]) -> String {
    format!(
        "DBRep_DrawableShape\n\nCASCADE Topology V3, (c) Open Cascade\nLocations 0\n\
         Curve2ds 0\nCurves {}\n{}Polygon3D 0\nPolygonOnTriangulations 0\n\
         Surfaces {}\n{}Triangulations 0\n\nTShapes 1\nVe\n1e-07\n0 0 0\n0 0\n\n\
         0101101\n*\n\n+1 0\n",
        curves.len(),
        curves.iter().map(|c| format!("{c}\n")).collect::<String>(),
        surfaces.len(),
        surfaces
            .iter()
            .map(|s| format!("{s}\n"))
            .collect::<String>(),
    )
}

/// A spline of a degree its poles cannot carry, a periodic one of a degree
/// past what is unrolled, or a periodic one whose ends repeat past its
/// degree, is refused before anything is sized by it.
#[test]
fn a_brep_spline_past_its_bounds_is_refused() {
    let refusal = |curves: &[&str], surfaces: &[&str]| {
        ogeom_io::brep::read(&brep_tables(curves, surfaces), T)
            .unwrap_err()
            .construction()
    };
    let miscounted = |curve: &str| {
        ogeom_io::brep::read(&brep_tables(&[curve], &[]), T)
            .unwrap_err()
            .dimension()
    };
    for degree in ["1", "1000000000000", "9223372036854775807"] {
        let record = format!("7 0 0 {degree} 1 2 0 0 0 0 1 1 1");
        let message = refusal(&[&record], &[]);
        assert!(
            message.contains("needs more poles than the 1 read"),
            "{message}"
        );
    }
    // Either way of a surface, two poles by two.
    let poles = "0 0 0 0 1 0 1 0 0 1 1 0";
    for degree in ["2", "9223372036854775807"] {
        for degrees in [format!("{degree} 1"), format!("1 {degree}")] {
            let record = format!("9 0 0 0 0 {degrees} 2 2 2 2 {poles} 0 2 1 2 0 2 1 2");
            let message = refusal(&[], &[&record]);
            assert!(
                message.contains("needs more poles than the 2 read"),
                "{message}"
            );
        }
    }
    // Three poles by two, of degrees two and one, and two by three, of
    // one and two, read: each way's degree is held to its own count.
    let grid = "0 0 0 0 1 0 1 0 0 1 1 0 2 0 0 2 1 0";
    for shape in ["2 1 3 2 2 2", "1 2 2 3 2 2"] {
        let knots = if shape.starts_with('2') {
            "0 3 1 3 0 2 1 2"
        } else {
            "0 2 1 2 0 3 1 3"
        };
        let record = format!("9 0 0 0 0 {shape} {grid} {knots}");
        ogeom_io::brep::read(&brep_tables(&[], &[&record]), T).unwrap();
    }
    // A count of knots no file could hold sizes nothing: the knots are
    // read on into the next table's heading.
    let record = "7 0 0 1 2 4611686018427387904 0 0 0 1 0 0 0 2 1 2";
    let message = refusal(&[record], &[]);
    assert!(message.contains("is not a number"), "{message}");
    for degree in ["65", "1000000000000", "9223372036854775807"] {
        let record = format!("7 0 1 {degree} 1 2 0 0 0 0 1 1 1");
        let message = refusal(&[&record], &[]);
        assert!(message.contains("this reads up to 64"), "{message}");
    }
    // A knot repeated past the spline's order, so far that repeating it
    // would not fit in memory.
    for multiplicity in ["3", "4611686018427387904"] {
        let record = format!("7 0 0 1 2 2 0 0 0 1 0 0 0 {multiplicity} 1 2");
        let message = refusal(&[&record], &[]);
        assert!(
            message.contains(&format!("multiplicity {multiplicity}")),
            "{message}"
        );
    }
    // The same repeated by writing the knot again, each time within the
    // order.
    let message = refusal(&["7 0 0 1 2 3 0 0 0 1 0 0 0 2 0 2 1 2"], &[]);
    assert!(
        message.contains("a knot of multiplicity 4 on a degree 1 spline"),
        "{message}"
    );
    // A knot at no multiplicity enters no knot vector: it is refused,
    // whether a number out of order, no number at all, or a period's first.
    for record in [
        "7 0 0 1 2 3 0 0 0 1 0 0 0 2 NaN 0 1 2",
        "7 0 0 1 2 3 0 0 0 1 0 0 0 2 -5 0 1 2",
        "7 0 1 2 3 3 0 0 0 1 0 0 0 1 0 0 0 1 3 2 0",
    ] {
        let message = refusal(&[record], &[]);
        assert!(message.contains("of multiplicity 0"), "{record}: {message}");
    }
    // A period so wide that the knots a few periods on are past every
    // number, or that is itself past every number.
    for record in [
        "7 0 1 3 1 2 1 2 3 0 1 1e308 1",
        "7 0 1 4 3 3 0 0 0 4 1 0 3 5 2 -7.54e307 2 1.53e307 1 5.79e307 2",
    ] {
        let message = refusal(&[record], &[]);
        assert!(message.contains("past every number"), "{record}: {message}");
    }
    let message = refusal(&["7 0 1 1 2 3 0 0 0 1 0 0 -1e308 1 0 1 1e308 1"], &[]);
    assert!(message.contains("close a period"), "{message}");
    // And a knot that is no number, at any multiplicity.
    for knot in ["NaN", "inf", "-inf"] {
        let record = format!("7 0 0 1 2 3 0 0 0 1 0 0 0 2 {knot} 1 1 2");
        let message = refusal(&[&record], &[]);
        assert!(message.contains("of multiplicity 1"), "{record}: {message}");
    }
    // A periodic record whose knots describe another number of poles than
    // its ring holds.
    let message = miscounted("7 0 1 2 3 2 0 0 0 1 0 0 0 1 0 0 2 1 2");
    assert!(message.contains("describe 2 poles, got 3"), "{message}");
    let message = miscounted("7 0 1 2 2 4 0 0 0 1 0 0 0 1 1 1 2 1 3 1");
    assert!(message.contains("describe 3 poles, got 2"), "{message}");
    // No period: a periodic record whose first knot repeats past its
    // degree, written once or written again, whose last knot is at another
    // multiplicity than its first, or whose knots span nothing, or run
    // backwards.
    for record in [
        "7 0 1 1 2 3 0 0 0 1 0 0 0 1 0 1 1 1",
        "7 0 1 2 3 4 0 0 0 1 0 0 0 1 0 -0 2 0 1 1 1 2 3",
        "7 0 1 2 3 2 0 0 0 0 1 0 1 0 0 0 3 1 3",
        "7 0 1 2 3 3 0 0 0 1 0 0 0 1 0 0 1 1 2 2 2",
        "7 0 1 2 1 2 0 0 0 5 1 5 1",
        "7 0 1 2 1 2 0 0 0 5 1 3 1",
    ] {
        let message = refusal(&[record], &[]);
        assert!(message.contains("close a period"), "{record}: {message}");
    }
}

/// A periodic spline whose knots do not run upwards states no period: it
/// is refused, in space or as a chart, wherever the knot out of order
/// stands and whether or not the record closes on a wider one.
#[test]
fn a_brep_periodic_spline_with_knots_out_of_order_is_refused() {
    for curve in [
        "7 0 1 2 3 4 0 0 0 4 1 0 3 5 2 0 1 -10 1 -5 1 1 1",
        "7 0 1 2 3 4 0 0 0 4 1 0 3 5 2 0 1 2 1 3 1 1 1",
        "7 0 1 3 4 5 0 0 0 4 1 0 3 5 2 1 1 1 0 1 3 1 2 1 4 1 5 1",
    ] {
        let message = ogeom_io::brep::read(&brep_tables(&[curve], &[]), T)
            .unwrap_err()
            .construction();
        assert!(message.contains("must increase"), "{curve}: {message}");
    }
    let chart = "7 0 1 2 3 4 0 0 4 1 3 5 0 1 -10 1 -5 1 1 1";
    let text = brep_tables(&[], &[]).replace("Curve2ds 0\n", &format!("Curve2ds 1\n{chart}\n"));
    let message = ogeom_io::brep::read(&text, T).unwrap_err().construction();
    assert!(message.contains("must increase"), "{message}");
}

/// A placement the table composes is held to what a placement is: rows
/// as near orthonormal as one read alone, and a translation that is a
/// number. Rows a little off shear further with each product, and a
/// translation grows with each scaling; past either the file is refused.
#[test]
fn a_brep_placement_composed_past_a_placement_is_refused() {
    let placed = |table: &str, count: usize| {
        let text =
            brep_tables(&[], &[]).replace("Locations 0\n", &format!("Locations {count}\n{table}"));
        ogeom_io::brep::read(&text, T).unwrap_err().construction()
    };
    // Rows sheared by a part in ten to the tenth read as a placement; the
    // same a million times over shear by a part in ten thousand.
    let sheared = "1\n1.0000000000001 1e-10 0 0\n0 1.0000000000001 0 0\n0 0 1.0000000000001 0\n";
    ogeom_io::brep::read(
        &brep_tables(&[], &[]).replace("Locations 0\n", &format!("Locations 1\n{sheared}")),
        T,
    )
    .unwrap();
    for power in ["1000000", "-1000000"] {
        let message = placed(&format!("{sheared}2 1 {power} 0\n"), 2);
        assert!(
            message.contains("must be orthonormal"),
            "{power}: {message}"
        );
    }
    // A translation that is no number, as written or as a power of a
    // scaling carries it.
    for translation in ["inf", "-inf", "NaN"] {
        for rows in [
            format!("1 0 0 {translation}\n0 1 0 0\n0 0 1 0"),
            format!("1 0 0 0\n0 1 0 {translation}\n0 0 1 0"),
            format!("1 0 0 0\n0 1 0 0\n0 0 1 {translation}"),
        ] {
            let message = placed(&format!("1\n{rows}\n"), 1);
            assert!(message.contains("past every number"), "{rows}: {message}");
        }
    }
    let message = placed("1\n2 0 0 1e300\n0 2 0 0\n0 0 2 0\n2 1 100 0\n", 2);
    assert!(message.contains("past every number"), "{message}");
    // A placement not above the one that names it, at whatever power.
    for factors in ["9 0", "9 1", "1 0", "1 1"] {
        let message = placed(&format!("2 {factors} 0\n"), 1);
        assert!(
            message.contains("which is not above it"),
            "{factors}: {message}"
        );
    }
}
