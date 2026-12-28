//! A frustum read from a file with its wall on an offset of a cone, and the
//! wall of a frustum read from a file thickened. A cone read from a file
//! spans a hundred thousand each side of its reference circle, past its
//! apex, so the nappe an offset of it stands on is the one its face's
//! edges say.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use core::f64::consts::PI;
use ogeom::core::Tolerances;
use ogeom::geom::{Surface as _, SurfaceGeometry};
use ogeom::math::{Direction, Frame, Point, Vector};
use ogeom::mesh::Deflection;
use ogeom::topo::{Model, NodeData, Shape, ShapeType, explore_unique};

const T: Tolerances = Tolerances::millimetres();

/// The frustum of radii 4 at `z = 0` and 2 at `z = 3`, of volume 28π. Its
/// wall is the offset by 1 of the cone a unit inside it: radius
/// `2 - 3/√13` on the plane `z = 3 - 2/√13`, its axis down, and the
/// half-angle `atan(2/3)` of the wall.
const FRUSTUM: &str = r#"ISO-10303-21;
HEADER;
FILE_DESCRIPTION((''),'2;1');
FILE_NAME('frustum on an offset','2026-12-26',(''),(''),'','','');
FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));
ENDSEC;
DATA;
#13=CARTESIAN_POINT('',(0.0,0.0,0.0));
#14=DIRECTION('',(0.0,0.0,1.0));
#15=DIRECTION('',(1.0,0.0,0.0));
#17=CARTESIAN_POINT('',(0.0,0.0,3.0));
#18=DIRECTION('',(-0.0,-0.0,-1.0));
#19=AXIS2_PLACEMENT_3D('',#17,#18,#15);
#20=OFFSET_SURFACE('',#96,1.00000000000000000e0,.F.);
#94=CARTESIAN_POINT('',(0.00000000000000000e0,0.00000000000000000e0,2.44529980377477107e0));
#95=AXIS2_PLACEMENT_3D('',#94,#18,#15);
#96=CONICAL_SURFACE('',#95,1.16794970566215639e0,5.88002603547567504e-1);
#21=DIRECTION('',(0.0,0.0,-1.0));
#22=AXIS2_PLACEMENT_3D('',#17,#21,#15);
#23=CIRCLE('',#22,2.0);
#24=CARTESIAN_POINT('',(2.0,0.0,3.0));
#25=VERTEX_POINT('',#24);
#26=EDGE_CURVE('',#25,#25,#67,.T.);
#27=ORIENTED_EDGE('',*,*,#26,.T.);
#28=DIRECTION('',(0.5547001962252291,0.0,-0.8320502943378437));
#29=VECTOR('',#28,1.0);
#30=LINE('',#24,#29);
#31=CARTESIAN_POINT('',(4.0,0.0,0.0));
#32=VERTEX_POINT('',#31);
#33=EDGE_CURVE('',#25,#32,#80,.T.);
#34=ORIENTED_EDGE('',*,*,#33,.T.);
#35=AXIS2_PLACEMENT_3D('',#13,#21,#15);
#36=CIRCLE('',#35,4.0);
#37=EDGE_CURVE('',#32,#32,#93,.T.);
#38=ORIENTED_EDGE('',*,*,#37,.F.);
#39=ORIENTED_EDGE('',*,*,#33,.F.);
#40=EDGE_LOOP('',(#27,#34,#38,#39));
#41=FACE_OUTER_BOUND('',#40,.T.);
#42=ADVANCED_FACE('',(#41),#20,.T.);
#43=AXIS2_PLACEMENT_3D('',#17,#14,#15);
#44=PLANE('',#43);
#45=ORIENTED_EDGE('',*,*,#26,.F.);
#46=EDGE_LOOP('',(#45));
#47=FACE_OUTER_BOUND('',#46,.T.);
#48=ADVANCED_FACE('',(#47),#44,.T.);
#49=AXIS2_PLACEMENT_3D('',#13,#18,#15);
#50=PLANE('',#49);
#51=ORIENTED_EDGE('',*,*,#37,.T.);
#52=EDGE_LOOP('',(#51));
#53=FACE_OUTER_BOUND('',#52,.T.);
#54=ADVANCED_FACE('',(#53),#50,.T.);
#55=CLOSED_SHELL('',(#42,#48,#54));
#56=MANIFOLD_SOLID_BREP('',#55);
#60=CARTESIAN_POINT('',(0.0,0.0));
#61=DIRECTION('',(1.0,0.0));
#62=VECTOR('',#61,1.0);
#63=LINE('',#60,#62);
#64=(GEOMETRIC_REPRESENTATION_CONTEXT(2)PARAMETRIC_REPRESENTATION_CONTEXT()REPRESENTATION_CONTEXT('2D SPACE',''));
#65=DEFINITIONAL_REPRESENTATION('',(#63),#64);
#66=PCURVE('',#20,#65);
#67=SURFACE_CURVE('',#23,(#66),.PCURVE_S1.);
#68=CARTESIAN_POINT('',(6.283185307179586,0.0));
#69=DIRECTION('',(0.0,1.0));
#70=VECTOR('',#69,0.8320502943378437);
#71=LINE('',#68,#70);
#72=DEFINITIONAL_REPRESENTATION('',(#71),#64);
#73=PCURVE('',#20,#72);
#74=CARTESIAN_POINT('',(0.0,0.0));
#75=DIRECTION('',(0.0,1.0));
#76=VECTOR('',#75,0.8320502943378437);
#77=LINE('',#74,#76);
#78=DEFINITIONAL_REPRESENTATION('',(#77),#64);
#79=PCURVE('',#20,#78);
#80=SEAM_CURVE('',#30,(#73,#79),.PCURVE_S1.);
#81=CARTESIAN_POINT('',(0.0,3.0));
#82=DIRECTION('',(1.0,0.0));
#83=VECTOR('',#82,1.0);
#84=LINE('',#81,#83);
#85=DEFINITIONAL_REPRESENTATION('',(#84),#64);
#86=PCURVE('',#20,#85);
#87=CARTESIAN_POINT('',(0.0,0.0));
#88=DIRECTION('',(1.0,0.0));
#89=AXIS2_PLACEMENT_2D('',#87,#88);
#90=CIRCLE('',#89,4.0);
#91=DEFINITIONAL_REPRESENTATION('',(#90),#64);
#92=PCURVE('',#50,#91);
#93=SURFACE_CURVE('',#36,(#86,#92),.PCURVE_S1.);
ENDSEC;
END-ISO-10303-21;
"#;

/// The wall's surface as the cone itself, radius 2 on the plane `z = 3`.
const WALL_OFFSET: &str = "#20=OFFSET_SURFACE('',#96,1.00000000000000000e0,.F.);";
const WALL_CONE: &str = "#20=CONICAL_SURFACE('',#19,2.0,0.5880026035475675);";

fn read(text: &str) -> (ogeom::doc::Document, Shape) {
    let import = ogeom::io::read_step(text, T).unwrap();
    assert_eq!(import.solids.len(), 1, "{:?}", import.report.warnings);
    (import.document, import.solids[0].clone())
}

fn volume(model: &Model, shape: &Shape, chord: f64) -> f64 {
    ogeom::algo::volume_properties(model, shape, Deflection::with_chord(chord).unwrap(), T)
        .unwrap()
        .mass
}

/// The surfaces of the faces of `shape`.
fn surfaces(model: &Model, shape: &Shape) -> Vec<(Shape, SurfaceGeometry)> {
    explore_unique(model, shape, ShapeType::Face)
        .unwrap()
        .into_iter()
        .map(|f| {
            let Some(NodeData::Face(data)) = model.node(&f).map(|n| n.data()) else {
                unreachable!()
            };
            let surface = model.geometry().surface(data.surface).unwrap().clone();
            (f, surface)
        })
        .collect()
}

/// The cone face of `shape`, its other faces planes.
fn wall(model: &Model, shape: &Shape) -> (Shape, ogeom::math::Cone) {
    let mut cones = Vec::new();
    for (face, surface) in surfaces(model, shape) {
        match surface {
            SurfaceGeometry::Plane(_) => {}
            SurfaceGeometry::Cone(c) => cones.push((face, c.cone())),
            other => panic!("a face on {:?}", other.kind()),
        }
    }
    assert_eq!(cones.len(), 1);
    cones.pop().unwrap()
}

/// The box 50 x 50 x 100 with its corner at (0, 0, -50), turned 0.75 about
/// `z`: it holds a quarter turn about the frustum's axis.
fn quarter_box(model: &mut Model) -> Shape {
    let x = Direction::new(Vector::new(0.75f64.cos(), 0.75f64.sin(), 0.0), T).unwrap();
    let frame = Frame::new(Point::new(0.0, 0.0, -50.0), Direction::Z, x, T).unwrap();
    ogeom::algo::make_box(model, frame, (50.0, 50.0, 100.0), T)
        .unwrap()
        .shape
}

#[test]
fn a_frustum_read_with_its_wall_on_an_offset_of_a_cone_is_the_frustum() {
    let whole = 28.0 * PI;
    let (mut document, frustum) = read(FRUSTUM);
    let model = document.model_mut();
    // The wall reads as the cone it equals, its apex at height 6.
    let (_, cone) = wall(model, &frustum);
    assert!(
        cone.apex().distance(Point::new(0.0, 0.0, 6.0)) < 1e-12,
        "{cone:?}"
    );
    assert!((cone.half_angle().abs() - (2.0f64 / 3.0).atan()).abs() < 1e-14);
    for chord in [1e-2, 1e-5] {
        let got = volume(model, &frustum, chord);
        assert!(
            (got - whole).abs() <= 1e-12 * whole,
            "chord {chord}: volume {got}"
        );
    }
    for (op, want) in [
        ("common", whole / 4.0),
        ("cut", 0.75 * whole),
        ("fuse", 0.75f64.mul_add(whole, 50.0 * 50.0 * 100.0)),
    ] {
        let mut model = model.clone();
        let tool = quarter_box(&mut model);
        let built = match op {
            "common" => ogeom::boolean::common(&mut model, &frustum, &tool, T),
            "cut" => ogeom::boolean::cut(&mut model, &frustum, &tool, T),
            _ => ogeom::boolean::fuse(&mut model, &frustum, &tool, T),
        }
        .unwrap_or_else(|e| panic!("{op}: {e}"));
        let check = ogeom::algo::check(&model, &built.shape, T).unwrap();
        assert!(check.is_valid(), "{op}: {check}");
        let got = volume(&model, &built.shape, 1e-2);
        assert!(
            (got - want).abs() <= 1e-9 * want,
            "{op}: volume {got}, the closed form {want}"
        );
    }
    // Written again, the wall is the cone, and reads back as the frustum.
    let text = ogeom::io::write_step(&document, T).unwrap();
    assert!(
        !text.contains("OFFSET_SURFACE"),
        "the wall written as an offset"
    );
    assert!(text.contains("CONICAL_SURFACE"));
    let (mut again, frustum) = read(&text);
    let got = volume(again.model_mut(), &frustum, 1e-2);
    assert!(
        (got - whole).abs() <= 1e-12 * whole,
        "read again: volume {got}"
    );
}

#[test]
fn a_frustum_s_wall_read_from_a_file_thickens_onto_a_cone() {
    // The wall moved by `d` along its normal is the cone whose radius at
    // height `z` is `4 - 2z/3 + s`, `s = ±d/cos α` with `cos α = 3/√13`:
    // the wall's cone with its apex moved along the axis from height 6 by
    // `s / tan α = ±d/sin α`, `sin α = 2/√13`. The shell between them is
    // `A d + 3π d²` away from the axis, `A d - 3π d²` towards it, for the
    // wall's area `A = 6π√13`: the cone's mean curvature integrates to
    // `π L cos α`, `L = √13` its slant.
    let plain = FRUSTUM.replace(WALL_OFFSET, WALL_CONE);
    let (mut document, frustum) = read(&plain);
    let model = document.model_mut();
    let (face, _) = wall(model, &frustum);
    let sin = 2.0 / 13.0f64.sqrt();
    let area = 6.0 * PI * 13.0f64.sqrt();
    for d in [0.5, -0.5] {
        let mut model = model.clone();
        let thick = ogeom::offset::make_thick_sheet(&mut model, &face, d, false, T)
            .unwrap_or_else(|e| panic!("{d}: {e}"))
            .shape;
        let mut moved = Vec::new();
        for (_, surface) in surfaces(&model, &thick) {
            let SurfaceGeometry::Cone(c) = surface else {
                continue;
            };
            // The sides, swept along the wall's normals, are cones too, of
            // the other half-angle.
            let cone = c.cone();
            if (cone.half_angle().abs() - (2.0f64 / 3.0).atan()).abs() > 1e-14 {
                continue;
            }
            let apex = cone.apex();
            assert!(apex.x.hypot(apex.y) < 1e-12, "{d}: an apex off the axis");
            if (apex.z - 6.0).abs() > 1e-9 {
                moved.push(apex.z - 6.0);
            }
        }
        let [rise] = moved[..] else {
            panic!("{d}: moved cones {moved:?}, not one")
        };
        assert!(
            (rise.abs() - d.abs() / sin).abs() < 1e-12,
            "{d}: the moved wall's apex {rise} from the wall's, not {}",
            d.abs() / sin
        );
        let want = if rise > 0.0 {
            (3.0 * PI).mul_add(d * d, area * d.abs())
        } else {
            (-3.0 * PI).mul_add(d * d, area * d.abs())
        };
        let got = volume(&model, &thick, 1e-5);
        assert!(
            (got - want).abs() <= 1e-9 * want,
            "{d}: volume {got}, the closed form {want}"
        );
    }
}

/// The solid under the wall `ρ = 4 - 2z/3`, its apex at height 6, from
/// `z = 0` up to the circle of radius `top` (`top = 0` for the pointed
/// one, whose apex is a loop of one vertex), its wall on the surface `#20`
/// that `wall` states: a frustum of volume `π h/3 (16 + 4 top + top²)`,
/// `h = 6 - 3 top/2`.
fn solid_text(top: f64, wall: &str) -> String {
    let h = 1.5f64.mul_add(-top, 6.0);
    let (rim, bounds, faces) = if top == 0.0 {
        (
            "#99=CARTESIAN_POINT('',(0.0,0.0,6.0));\n\
             #100=VERTEX_POINT('',#99);\n\
             #101=VERTEX_LOOP('',#100);\n\
             #102=FACE_BOUND('',#101,.T.);\n\
             #40=EDGE_LOOP('',(#38));\n"
                .to_owned(),
            "#41,#102",
            "#42,#54",
        )
    } else {
        (
            format!(
                "#17=CARTESIAN_POINT('',(0.0,0.0,{h:.17e}));\n\
                 #22=AXIS2_PLACEMENT_3D('',#17,#18,#15);\n\
                 #23=CIRCLE('',#22,{top:.17e});\n\
                 #24=CARTESIAN_POINT('',({top:.17e},0.0,{h:.17e}));\n\
                 #25=VERTEX_POINT('',#24);\n\
                 #26=EDGE_CURVE('',#25,#25,#23,.T.);\n\
                 #27=ORIENTED_EDGE('',*,*,#26,.T.);\n\
                 #28=DIRECTION('',(0.5547001962252291,0.0,-0.8320502943378437));\n\
                 #29=VECTOR('',#28,1.0);\n\
                 #30=LINE('',#24,#29);\n\
                 #33=EDGE_CURVE('',#25,#32,#30,.T.);\n\
                 #34=ORIENTED_EDGE('',*,*,#33,.T.);\n\
                 #39=ORIENTED_EDGE('',*,*,#33,.F.);\n\
                 #40=EDGE_LOOP('',(#27,#34,#38,#39));\n\
                 #43=AXIS2_PLACEMENT_3D('',#17,#14,#15);\n\
                 #44=PLANE('',#43);\n\
                 #45=ORIENTED_EDGE('',*,*,#26,.F.);\n\
                 #46=EDGE_LOOP('',(#45));\n\
                 #47=FACE_OUTER_BOUND('',#46,.T.);\n\
                 #48=ADVANCED_FACE('',(#47),#44,.T.);\n"
            ),
            "#41",
            "#42,#48,#54",
        )
    };
    format!(
        "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\n\
         FILE_NAME('wall on an offset','2026-12-27',(''),(''),'','','');\n\
         FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n\
         #13=CARTESIAN_POINT('',(0.0,0.0,0.0));\n\
         #14=DIRECTION('',(0.0,0.0,1.0));\n\
         #15=DIRECTION('',(1.0,0.0,0.0));\n\
         #18=DIRECTION('',(0.0,0.0,-1.0));\n\
         {wall}\n\
         #31=CARTESIAN_POINT('',(4.0,0.0,0.0));\n\
         #32=VERTEX_POINT('',#31);\n\
         #35=AXIS2_PLACEMENT_3D('',#13,#18,#15);\n\
         #36=CIRCLE('',#35,4.0);\n\
         #37=EDGE_CURVE('',#32,#32,#36,.T.);\n\
         #38=ORIENTED_EDGE('',*,*,#37,.F.);\n\
         {rim}\
         #41=FACE_OUTER_BOUND('',#40,.T.);\n\
         #42=ADVANCED_FACE('',({bounds}),#20,.T.);\n\
         #49=AXIS2_PLACEMENT_3D('',#13,#18,#15);\n\
         #50=PLANE('',#49);\n\
         #51=ORIENTED_EDGE('',*,*,#37,.T.);\n\
         #52=EDGE_LOOP('',(#51));\n\
         #53=FACE_OUTER_BOUND('',#52,.T.);\n\
         #54=ADVANCED_FACE('',(#53),#50,.T.);\n\
         #55=CLOSED_SHELL('',({faces}));\n\
         #56=MANIFOLD_SOLID_BREP('',#55);\nENDSEC;\nEND-ISO-10303-21;\n"
    )
}

/// The wall as the offset by `d` of the cone of half-angle `atan(2/3)`
/// whose apex stands at height `6 - d/sin α`, `sin α = 2/√13`, on the `z`
/// axis, its axis `z` turned by `sign`, radius 2 three along it from the
/// apex: the wall stands `d` out along its own normal from that cone, on
/// the cone's near nappe where its axis is down, on its far nappe where up.
fn offset_wall(d: f64, sign: f64) -> String {
    let apex = 6.0 - d * 13f64.sqrt() / 2.0;
    let at = sign.mul_add(3.0, apex);
    format!(
        "#20=OFFSET_SURFACE('',#96,{d:.17e},.F.);\n\
         #94=CARTESIAN_POINT('',(0.0,0.0,{at:.17e}));\n\
         #97=DIRECTION('',(0.0,0.0,{sign:.1}));\n\
         #95=AXIS2_PLACEMENT_3D('',#94,#97,#15);\n\
         #96=CONICAL_SURFACE('',#95,2.0,5.88002603547567504e-1);"
    )
}

/// The solid of [`solid_text`] reads with its wall the cone `ρ = 4 - 2z/3`,
/// of its closed-form volume, valid, a quarter turn of it common with and
/// cut from it to its quarters, and written back as that cone.
fn reads_as_the_wall_cone(label: &str, text: &str, top: f64) {
    let h = 1.5f64.mul_add(-top, 6.0);
    let whole = PI * h / 3.0 * top.mul_add(top, 4.0f64.mul_add(top, 16.0));
    let (mut document, solid) = read(text);
    let model = document.model_mut();
    let (_, cone) = wall(model, &solid);
    assert!(
        cone.apex().distance(Point::new(0.0, 0.0, 6.0)) < 1e-12,
        "{label}: {cone:?}"
    );
    assert!(
        (cone.half_angle().abs() - (2.0f64 / 3.0).atan()).abs() < 1e-14,
        "{label}: {cone:?}"
    );
    let check = ogeom::algo::check(model, &solid, T).unwrap();
    assert!(check.is_valid(), "{label}: {check}");
    let got = volume(model, &solid, 1e-2);
    assert!(
        (got - whole).abs() <= 1e-12 * whole,
        "{label}: volume {got}, the closed form {whole}"
    );
    for (op, want) in [("common", whole / 4.0), ("cut", 0.75 * whole)] {
        let mut model = model.clone();
        let tool = quarter_box(&mut model);
        let built = if op == "common" {
            ogeom::boolean::common(&mut model, &solid, &tool, T)
        } else {
            ogeom::boolean::cut(&mut model, &solid, &tool, T)
        }
        .unwrap_or_else(|e| panic!("{label} {op}: {e}"));
        let check = ogeom::algo::check(&model, &built.shape, T).unwrap();
        assert!(check.is_valid(), "{label} {op}: {check}");
        let got = volume(&model, &built.shape, 1e-2);
        assert!(
            (got - want).abs() <= 1e-9 * want,
            "{label} {op}: volume {got}, the closed form {want}"
        );
    }
    let text = ogeom::io::write_step(&document, T).unwrap();
    assert!(
        !text.contains("OFFSET_SURFACE"),
        "{label}: written as an offset"
    );
    assert!(text.contains("CONICAL_SURFACE"), "{label}");
    let (mut again, solid) = read(&text);
    let got = volume(again.model_mut(), &solid, 1e-2);
    assert!(
        (got - whole).abs() <= 1e-12 * whole,
        "{label}: read again, volume {got}"
    );
}

#[test]
fn a_pointed_wall_on_an_offset_with_its_apex_a_vertex_loop_is_the_cone_on_either_nappe() {
    // A unit inside the cone it is offset from, the apex the file bounds
    // the wall by is a point of that offset. A unit outside, the offset
    // stops on a circle of radius `cos α` short of it, and the wall is
    // read on the cone the offset continues as. Ten outside, every height
    // of the wall stands short of the near nappe's offset.
    for (label, d, sign) in [
        ("near, inside", -1.0, -1.0),
        ("far, inside", -1.0, 1.0),
        ("near, outside", 1.0, -1.0),
        ("far, outside", 1.0, 1.0),
        ("near, 10 outside", 10.0, -1.0),
    ] {
        reads_as_the_wall_cone(label, &solid_text(0.0, &offset_wall(d, sign)), 0.0);
    }
}

#[test]
fn a_pointed_wall_on_a_cone_s_far_nappe_with_its_apex_a_vertex_loop_is_that_cone() {
    // Radius 2 at height 9, the axis up: the wall below the apex is the
    // far nappe, where the chart's angle stands half a turn round.
    let wall = "#20=CONICAL_SURFACE('',#95,2.0,5.88002603547567504e-1);\n\
                #94=CARTESIAN_POINT('',(0.0,0.0,9.0));\n\
                #97=DIRECTION('',(0.0,0.0,1.0));\n\
                #95=AXIS2_PLACEMENT_3D('',#94,#97,#15);";
    reads_as_the_wall_cone("plain far", &solid_text(0.0, wall), 0.0);
}

#[test]
fn a_frustum_near_the_apex_of_the_cone_its_wall_is_offset_from_reads_the_nappe_off_its_radii() {
    // Each wall a unit outside the cone it is offset from, whose apex stands
    // at `6 - √13/2 ≈ 4.197`: a top at 1.2 stands at 4.2, where the heights
    // leave the nappe open but the two nappes' offsets are 0.004 apart
    // across the axis; a top at `cos α` is where the near nappe's offset
    // ends, the offset of the apex itself.
    let cos = 3.0 / 13f64.sqrt();
    for (label, top, sign) in [
        ("near, top 1.2", 1.2, -1.0),
        ("far, top 1.2", 1.2, 1.0),
        ("near, top cos α", cos, -1.0),
    ] {
        reads_as_the_wall_cone(label, &solid_text(top, &offset_wall(1.0, sign)), top);
    }
}

#[test]
fn a_pointed_wall_whose_nappe_s_cone_has_a_negative_reference_radius_is_the_cone() {
    // At the basis's reference height the wall's cone has radius
    // `2 + s d cos α`, negative for each of these: the wall is read on the
    // same cone with its reference moved along the axis.
    for (label, d, sign) in [
        ("near, 3 inside", -3.0, -1.0),
        ("near, 2.5 inside", -2.5, -1.0),
        ("near, 5 inside", -5.0, -1.0),
        ("near, 10 inside", -10.0, -1.0),
        ("far, 3 outside", 3.0, 1.0),
    ] {
        reads_as_the_wall_cone(label, &solid_text(0.0, &offset_wall(d, sign)), 0.0);
    }
}

#[test]
fn a_frustum_ten_inside_the_cone_its_wall_is_offset_from_is_the_cone() {
    reads_as_the_wall_cone(
        "near, 10 inside, top 1",
        &solid_text(1.0, &offset_wall(-10.0, -1.0)),
        1.0,
    );
}

/// [`FRUSTUM`] made pointed, its apex a loop of one vertex and its wall the
/// offset by -3 of the cone 3 inside it, with the file's pcurve of the rim
/// on the wall's surface the line `v = row` of the offset's chart.
fn pointed_with_stated_rim(row: &str) -> String {
    FRUSTUM
        .replace(WALL_OFFSET, &offset_wall(-3.0, -1.0))
        .replace(
            "#94=CARTESIAN_POINT('',(0.00000000000000000e0,0.00000000000000000e0,2.44529980377477107e0));\n",
            "",
        )
        .replace("#95=AXIS2_PLACEMENT_3D('',#94,#18,#15);\n", "")
        .replace(
            "#96=CONICAL_SURFACE('',#95,1.16794970566215639e0,5.88002603547567504e-1);\n",
            "",
        )
        .replace("#40=EDGE_LOOP('',(#27,#34,#38,#39));", "#40=EDGE_LOOP('',(#38));")
        .replace(
            "#42=ADVANCED_FACE('',(#41),#20,.T.);",
            "#42=ADVANCED_FACE('',(#41,#102),#20,.T.);",
        )
        .replace(
            "#55=CLOSED_SHELL('',(#42,#48,#54));",
            "#55=CLOSED_SHELL('',(#42,#54));",
        )
        .replace("#81=CARTESIAN_POINT('',(0.0,3.0));", &format!("#81=CARTESIAN_POINT('',(0.0,{row}));"))
        .replace(
            "ENDSEC;\nEND-ISO",
            "#99=CARTESIAN_POINT('',(0.0,0.0,6.0));\n#100=VERTEX_POINT('',#99);\n\
             #101=VERTEX_LOOP('',#100);\n#102=FACE_BOUND('',#101,.T.);\nENDSEC;\nEND-ISO",
        )
}

#[test]
fn a_pointed_wall_on_an_offset_with_its_rim_s_pcurve_stated_is_the_cone() {
    // The basis's reference stands at `8.408` with its axis down, and its
    // point at height `v` moves `3 sin α` along that axis, so the rim at
    // `z = 0` is the row `v = 6 + 3 / sin α - 3 sin α - 3`. Read on the
    // cone moved `3 cos² α / sin α` along its axis, the file's row moves
    // with it and the rim's pcurve lifts onto the rim: it is kept, with the
    // plane's. A row of 3 is no row of the rim on the offset's chart: moved
    // with the chart it lifts off the rim, and the rim's pcurve is derived.
    let sin = 2.0 / 13f64.sqrt();
    let rim = 6.0 + 3.0 / sin - 3.0f64.mul_add(sin, 3.0);
    for (row, kept) in [(format!("{rim:.17e}"), 2), ("3.0".to_owned(), 1)] {
        let text = pointed_with_stated_rim(&row);
        reads_as_the_wall_cone(&format!("rim stated at {row}"), &text, 0.0);
        let import = ogeom::io::read_step(&text, T).unwrap();
        assert_eq!(import.report.pcurves_kept, kept, "row {row}");
    }
}

/// The pointed solid of [`solid_text`] on the plain wall cone, its apex
/// vertex at `apex`.
fn pointed_plain(apex: Point) -> String {
    solid_text(
        0.0,
        "#20=CONICAL_SURFACE('',#19,4.0,5.88002603547567504e-1);\n\
         #19=AXIS2_PLACEMENT_3D('',#13,#18,#15);",
    )
    .replace(
        "#99=CARTESIAN_POINT('',(0.0,0.0,6.0));",
        &format!(
            "#99=CARTESIAN_POINT('',({:.17e},{:.17e},{:.17e}));",
            apex.x, apex.y, apex.z
        ),
    )
}

#[test]
fn an_apex_vertex_within_the_tolerance_of_its_cone_s_apex_is_read_as_the_cone() {
    reads_as_the_wall_cone(
        "apex 1e-9 off",
        &pointed_plain(Point::new(1e-9, 0.0, 6.0 + 1e-9)),
        0.0,
    );
}

/// The solid of `text`, whose read names the wall's vertex loop as one that
/// does not collapse and still reads the wall.
fn named_and_read(label: &str, text: &str) -> (ogeom::doc::Document, Shape) {
    let import = ogeom::io::read_step(text, T).unwrap();
    assert!(
        import
            .report
            .warnings
            .iter()
            .any(|w| w.starts_with("#42: vertex loop #101 does not collapse to its vertex")),
        "{label}: {:?}",
        import.report.warnings
    );
    assert!(
        import.faces.iter().any(|(id, _)| *id == 42),
        "{label}: the wall was skipped"
    );
    let solid = import.solids[0].clone();
    (import.document, solid)
}

#[test]
fn an_apex_vertex_off_its_cone_s_apex_is_named_and_reads_as_a_broken_solid() {
    // The row each vertex projects to is a circle near the apex's, or the
    // apex's with the vertex off it: the wall is read as written, and the
    // solid does not pass for a cone.
    for apex in [
        Point::new(1e-6, 0.0, 6.0 + 1e-6),
        Point::new(1e-4, 0.0, 6.0 + 1e-4),
        Point::new(0.0, 0.0, 5.0),
    ] {
        let (document, solid) = named_and_read(&format!("{apex:?}"), &pointed_plain(apex));
        let found = ogeom::algo::check(document.model(), &solid, T).unwrap();
        assert!(!found.is_valid(), "{apex:?} reads valid");
    }
}

/// The half ball of radius 3 over `z = 0`, its cap on `ball`, bounded by the
/// equator and by a loop of one vertex at `pole`; the equator one closed
/// edge, or two arcs where `split`.
fn half_ball(ball: &str, pole: Point, split: bool) -> String {
    let whole = solid_text(0.0, ball)
        .replace("#36=CIRCLE('',#35,4.0);", "#36=CIRCLE('',#35,3.0);")
        .replace(
            "#31=CARTESIAN_POINT('',(4.0,0.0,0.0));",
            "#31=CARTESIAN_POINT('',(3.0,0.0,0.0));",
        )
        .replace(
            "#99=CARTESIAN_POINT('',(0.0,0.0,6.0));",
            &format!(
                "#99=CARTESIAN_POINT('',({:.17e},{:.17e},{:.17e}));",
                pole.x, pole.y, pole.z
            ),
        );
    if !split {
        return whole;
    }
    let halved = whole
        .replace(
            "#37=EDGE_CURVE('',#32,#32,#36,.T.);",
            "#103=CARTESIAN_POINT('',(-3.0,0.0,0.0));\n#104=VERTEX_POINT('',#103);\n\
             #37=EDGE_CURVE('',#32,#104,#36,.T.);\n\
             #105=EDGE_CURVE('',#104,#32,#36,.T.);\n\
             #106=ORIENTED_EDGE('',*,*,#105,.F.);\n\
             #107=ORIENTED_EDGE('',*,*,#105,.T.);",
        )
        .replace("#40=EDGE_LOOP('',(#38));", "#40=EDGE_LOOP('',(#38,#106));")
        .replace("#52=EDGE_LOOP('',(#51));", "#52=EDGE_LOOP('',(#51,#107));");
    assert_eq!(halved.matches("#105").count(), 3, "the rim was not split");
    assert_eq!(halved.matches("#106").count(), 2, "the cap's rim is whole");
    assert_eq!(halved.matches("#107").count(), 2, "the base's rim is whole");
    halved
}

#[test]
fn a_ball_s_pole_vertex_a_little_off_its_pole_still_bounds_the_cap() {
    // A cap short of the row through a point off the axis lacks the cone
    // from the centre to the lens past that row, `2π r² h / 3 = 6π h` for a
    // lens `h` high. With the equator one edge the row is the vertex's in
    // closed form and the volume is exact. With the equator two arcs the
    // row is the one the vertex projects to, a circle the report names, and
    // the volume is a mesh's: inscribed within the chord of the cap, it
    // falls short by no more than the cap's area, 18π, times the chord.
    let chord = 1e-3;
    let plain = "#20=SPHERICAL_SURFACE('',#19,3.0);\n#19=AXIS2_PLACEMENT_3D('',#13,#14,#15);";
    let offset = "#20=OFFSET_SURFACE('',#96,1.0,.F.);\n\
                  #96=SPHERICAL_SURFACE('',#19,2.0);\n#19=AXIS2_PLACEMENT_3D('',#13,#14,#15);";
    for (kind, ball) in [("ball", plain), ("offset", offset)] {
        for split in [false, true] {
            for off in [0.0, 3e-7, 1e-6, 1e-4, 1e-2] {
                let label = format!("{kind}, split {split}, pole {off} off");
                let pole = Point::new(off, 0.0, off.mul_add(-off, 9.0).sqrt());
                let text = half_ball(ball, pole, split);
                let (document, solid) = if split && off > 0.0 {
                    named_and_read(&label, &text)
                } else {
                    read(&text)
                };
                let found = ogeom::algo::check(document.model(), &solid, T).unwrap();
                assert!(found.is_valid(), "{label}: {found:?}");
                let short = 18.0 * PI - volume(document.model(), &solid, chord);
                let lens = 6.0 * PI * (3.0 - pole.z);
                let mesh = if split { 18.0 * PI * chord } else { 0.0 };
                assert!(
                    short > lens - 1e-9 && short < lens + mesh + 1e-9,
                    "{label}: {short:e} short, the lens {lens:e}"
                );
            }
        }
    }
}

#[test]
fn a_chord_s_range_is_carried_into_a_scaled_placement_of_its_loop() {
    // The chord from (4, 0, 0) to (0, 2.5, 2.25), both on the wall cone
    // `ρ = 4 - 2z/3`, as the range from 10 to 10 + its length of a line
    // placed 10 before its start, and the offset by 1 of the cone a unit
    // inside the wall over a window spanning both nappes, which spells
    // nothing over its own window. The chord's heights stand beyond the far
    // nappe's offset and its points reach the wall cone: it puts the
    // offset on the near nappe. Placed with a scale below and above one,
    // the chord and the offset together, which scales the line's
    // parameter, the spelling is the wall cone scaled. Read over the
    // range unscaled, the chord runs off the wall cone, and at a scale of
    // 1e-3 past the end of its line's domain.
    let (a, b) = (Point::new(4.0, 0.0, 0.0), Point::new(0.0, 2.5, 2.25));
    let along = Direction::new(b - a, T).unwrap();
    let line = ogeom::geom::LineCurve::over(
        ogeom::math::Axis::new(a - along.vector() * 10.0, along),
        -1e3,
        1e3,
    )
    .unwrap();
    let mut model = Model::new();
    let chord = ogeom::algo::make_edge(&mut model, line.into(), (10.0, 10.0 + a.distance(b)), T)
        .unwrap()
        .shape;
    let sin = 2.0 / 13f64.sqrt();
    let frame = Frame::new(
        Point::new(0.0, 0.0, 6.0 - 13f64.sqrt() / 2.0 - 3.0),
        Direction::new(Vector::new(0.0, 0.0, -1.0), T).unwrap(),
        Direction::X,
        T,
    )
    .unwrap();
    let basis: SurfaceGeometry = ogeom::geom::ConeSurface::new(
        ogeom::math::Cone::new(frame, 2.0, sin.atan2(3.0 / 13f64.sqrt()), T).unwrap(),
        (-1e5, 1e5),
    )
    .unwrap()
    .into();
    let offset = SurfaceGeometry::Offset(Box::new(
        ogeom::geom::OffsetSurface::new(basis, 1.0).unwrap(),
    ));
    for factor in [1.0, 0.5, 2.0, 1e-3] {
        let scale = ogeom::math::Transform::scaling(Point::new(0.3, -0.2, 0.1), factor, T).unwrap();
        let loops = vec![vec![model.placed(&chord, scale)]];
        let SurfaceGeometry::Offset(placed) =
            ogeom::geom::Transformable::transformed(&offset, &scale, T).unwrap()
        else {
            unreachable!()
        };
        let spelled = ogeom::algo::offset_spelling_by_loops(&model, &loops, &placed, T)
            .unwrap_or_else(|e| panic!("scale {factor}: {e}"));
        let Some(SurfaceGeometry::Cone(cone)) = spelled else {
            panic!("scale {factor}: {spelled:?}")
        };
        let apex = scale.apply(Point::new(0.0, 0.0, 6.0));
        assert!(
            cone.cone().apex().distance(apex) <= 1e-12 * 10.0 * factor.max(1.0),
            "scale {factor}: apex {:?}, not {apex:?}",
            cone.cone().apex()
        );
    }
}
