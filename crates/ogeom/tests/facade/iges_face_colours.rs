//! IGES face colours: a face's colour written on its face (510) or
//! trimmed surface (144), and read from the face, trimmed surface or
//! untrimmed surface entity, or from the surface it lies on, as exporters
//! write them. Each solid read keeps the volume its closed form gives.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom::core::Tolerances;
use ogeom::doc::{Colour, Document};
use ogeom::math::{Frame, Point};
use ogeom::mesh::Deflection;
use ogeom::topo::{Filter, Model, Shape, ShapeType, explore};

use super::iges_surface_decks::{deck, item};

const T: Tolerances = Tolerances::millimetres();

/// The specification's palette colours 2 to 4.
const RED: Colour = Colour::rgb(1.0, 0.0, 0.0);
const GREEN: Colour = Colour::rgb(0.0, 1.0, 0.0);
const BLUE: Colour = Colour::rgb(0.0, 0.0, 1.0);

fn volume(model: &Model, shape: &Shape) -> f64 {
    ogeom::algo::volume_properties(model, shape, Deflection::default(), T)
        .unwrap()
        .mass
}

fn same(a: Option<Colour>, b: Option<Colour>) -> bool {
    match (a, b) {
        (Some(a), Some(b)) => [a.r - b.r, a.g - b.g, a.b - b.b]
            .iter()
            .all(|d| d.abs() <= 1e-4),
        (None, None) => true,
        _ => false,
    }
}

/// Each face of the solid with the point its boundary centres on.
fn faces_at(model: &Model, solid: &Shape) -> Vec<(Shape, Point)> {
    explore(model, solid, Filter::OfType(ShapeType::Face))
        .unwrap()
        .into_iter()
        .map(|f| {
            let (at, _) = ogeom::algo::face_normal(model, &f, T).unwrap();
            (f, at)
        })
        .collect()
}

/// The colour each face of the import's only part shows.
fn shown(import: &ogeom::io::IgesImport) -> Vec<(Point, Option<Colour>)> {
    let document = &import.document;
    let (part, _) = document.products().next().unwrap();
    faces_at(document.model(), &import.solids[0])
        .into_iter()
        .map(|(f, at)| (at, document.resolved_colour(part, &f)))
        .collect()
}

/// A box with a colour of its own, its top red and its two ends green,
/// written as a manifold solid and as trimmed faces: read back, each face
/// shows the colour it went out with, and the box keeps its volume.
#[test]
fn face_colours_round_trip_as_a_solid_and_as_faces() {
    let mut model = Model::new();
    let solid = ogeom::algo::make_box(&mut model, Frame::WORLD, (20.0, 12.0, 8.0), T)
        .unwrap()
        .shape;
    let teal = Colour::rgb(0.2, 0.4, 0.6);
    let faces = faces_at(&model, &solid);
    let mut document = Document::over(model);
    document.add_part("box", solid.clone());
    document.set_colour(&solid, teal);
    let want = |at: Point| {
        if (at.z - 8.0).abs() < 1e-9 {
            RED
        } else if at.x.abs() < 1e-9 || (at.x - 20.0).abs() < 1e-9 {
            GREEN
        } else {
            teal
        }
    };
    for (face, at) in &faces {
        if want(*at) != teal {
            document.set_colour(face, want(*at));
        }
    }
    for as_faces in [false, true] {
        let options = ogeom::io::IgesOptions::default().with_solids_as_faces(as_faces);
        let deck = ogeom::io::write_iges_with(&document, options, T)
            .unwrap()
            .text;
        if !as_faces {
            assert_eq!(
                super::iges_roundtrip::entities_of(&deck, 314),
                3,
                "one per colour"
            );
            // Faces whose colours differ need global defer (01) on the
            // solid, and then each face states its colour.
            assert_eq!(coloured_entries(&deck, 510), 6);
            assert_eq!(hierarchies(&deck, 186), [1]);
        }
        let import = ogeom::io::read_iges(&deck, T).unwrap();
        assert_eq!(import.solids.len(), 1);
        let v = volume(import.document.model(), &import.solids[0]);
        assert!((v - 1920.0).abs() < 1e-6, "{v}");
        let read = shown(&import);
        assert_eq!(read.len(), 6);
        for (at, colour) in read {
            assert!(same(colour, Some(want(at))), "{at:?}: {colour:?}");
        }
        if !as_faces {
            // The body keeps its own colour beside its faces', so a second
            // write states it again.
            let body = import.document.colour_of(&import.solids[0]);
            assert!(same(body, Some(teal)), "{body:?}");
            let again = ogeom::io::write_iges(&import.document, T).unwrap();
            assert_eq!(hierarchies(&again, 186), [1]);
            assert_eq!(coloured_entries(&again, 186), 1);
        }
    }
}

/// The bilinear B-spline patch (128) through four corners.
fn patch(corners: [[f64; 3]; 4]) -> String {
    let points: Vec<String> = corners
        .iter()
        .flat_map(|p| p.iter().map(|c| format!("{c:?}")))
        .collect();
    format!(
        "1,1,1,1,0,0,1,0,0,0.,0.,1.,1.,0.,0.,1.,1.,1.,1.,1.,1.,{},0.,1.,0.,1.",
        points.join(",")
    )
}

/// The six faces of the cube `[0, a]³` by the corners of their bilinear
/// patches, the two horizontal ones first.
fn cube_faces(a: f64) -> [[[f64; 3]; 4]; 6] {
    [
        [[0., 0., 0.], [a, 0., 0.], [0., a, 0.], [a, a, 0.]],
        [[0., 0., a], [a, 0., a], [0., a, a], [a, a, a]],
        [[0., 0., 0.], [a, 0., 0.], [0., 0., a], [a, 0., a]],
        [[0., a, 0.], [a, a, 0.], [0., a, a], [a, a, a]],
        [[0., 0., 0.], [0., a, 0.], [0., 0., a], [0., a, a]],
        [[a, 0., 0.], [a, a, 0.], [a, 0., a], [a, a, a]],
    ]
}

/// PAIR holds a plain block and a red one, placed in BOTH by D9 at
/// global top down (00) in violet and by D11 at global defer (01) in
/// green. BOTH is placed by D15 at 00 in blue and by D17 at 01 in green.
/// A colour forced at 00 reaches everything physically below it, through
/// a 01 entity too (IGES 5.3, section 2.2.4.4.9.4), and a 01 entity's
/// own colour reaches nothing.
#[test]
fn nested_subfigures_resolve_each_link_of_the_hierarchy() {
    let items = [
        item(314, 0, false, "50.,25.,100.,6HVIOLET"),
        item(150, 0, true, "1.,1.,1.,0.,0.,0."),
        item(150, 0, true, "1.,1.,1.,2.,0.,0.").coloured(2),
        item(308, 0, true, "0,4HPAIR,2,3,5"),
        item(408, 0, true, "7,0.,0.,0.,1.").coloured(-1),
        item(408, 0, true, "7,0.,2.,0.,1.").hierarchy(1).coloured(3),
        item(308, 0, true, "1,4HBOTH,2,9,11"),
        item(408, 0, false, "13,0.,0.,0.,1.").coloured(4),
        item(408, 0, false, "13,0.,0.,2.,1.")
            .hierarchy(1)
            .coloured(3),
    ];
    let import = ogeom::io::read_iges(&deck(&items), T).unwrap();
    assert!(import.report.warnings.is_empty(), "{:?}", import.report);
    assert!(import.report.skipped.is_empty(), "{:?}", import.report);
    assert_eq!(import.solids.len(), 8);
    let doc = &import.document;
    let violet = Colour::rgb(0.5, 0.25, 1.0);
    for solid in &import.solids {
        // The planes at coordinate 1.5 separate the unit cubes.
        let at = ogeom::algo::volume_properties(doc.model(), solid, Deflection::default(), T)
            .unwrap()
            .centre;
        let red = at.x > 1.5;
        let expected = match (at.z > 1.5, at.y > 1.5) {
            (false, _) => Some(BLUE),
            (true, false) => Some(violet),
            (true, true) => red.then_some(RED),
        };
        assert_eq!(doc.colour_of(solid), expected, "{at:?}");
    }
}

/// A subfigure definition's own colour (308): at 00 it reaches its
/// uncoloured member, through an instance at 01 too; at 01 it does not.
#[test]
fn a_definition_colour_reaches_its_members_only_at_global_top_down() {
    for (definition, instance, expected) in [
        (0, (0, 0), Some(GREEN)),
        (0, (1, 2), Some(GREEN)),
        (1, (0, 0), None),
    ] {
        let items = [
            item(150, 0, true, "1.,1.,1.,0.,0.,0."),
            item(308, 0, true, "0,3HONE,1,1")
                .hierarchy(definition)
                .coloured(3),
            item(408, 0, false, "3,0.,0.,0.,1.")
                .hierarchy(instance.0)
                .coloured(instance.1),
        ];
        let import = ogeom::io::read_iges(&deck(&items), T).unwrap();
        assert!(import.report.warnings.is_empty(), "{:?}", import.report);
        assert_eq!(import.solids.len(), 1);
        let doc = &import.document;
        assert_eq!(
            doc.colour_of(&import.solids[0]),
            expected,
            "{definition} {instance:?}"
        );
    }
}

/// Two trimmed patches share the x edge of their boundary polylines; the
/// upright's surface is red. A blue network instance at 01 leaves the
/// bottom uncoloured; at 00 it paints both.
#[test]
fn network_member_colours_follow_the_instance_hierarchy_through_sewing() {
    let [bottom, _, upright, ..] = cube_faces(1.0);
    for hierarchy in [0, 1] {
        let items = [
            item(320, 0, true, "0,4HBEND,2,3,5,2,3HP01,0,0"),
            item(144, 0, true, "7,1,0,11"),
            item(144, 0, true, "9,1,0,13"),
            item(128, 0, true, &patch(bottom)),
            item(128, 0, true, &patch(upright)).coloured(2),
            item(142, 0, true, "0,7,0,15,2"),
            item(142, 0, true, "0,9,0,17,2"),
            item(
                106,
                12,
                true,
                "2,5,0.,0.,0.,1.,0.,0.,1.,1.,0.,0.,1.,0.,0.,0.,0.",
            ),
            item(
                106,
                12,
                true,
                "2,5,0.,0.,0.,1.,0.,0.,1.,0.,1.,0.,0.,1.,0.,0.,0.",
            ),
            item(420, 0, false, "1,2.,0.,0.,1.,1.,1.,2,3HP01,0,0")
                .hierarchy(hierarchy)
                .coloured(4),
        ];
        let import = ogeom::io::read_iges(&deck(&items), T).unwrap();
        assert!(import.report.warnings.is_empty(), "{:?}", import.report);
        assert_eq!(import.sheets.len(), 1);
        let doc = &import.document;
        let (part, _) = doc.products().next().unwrap();
        let faces = faces_at(doc.model(), &import.sheets[0]);
        assert_eq!(faces.len(), 2);
        for (face, at) in faces {
            // Centres lie at heights 0 and 1/2.
            let expected = match (hierarchy, at.z < 0.25) {
                (0, _) => Some(BLUE),
                (_, true) => None,
                _ => Some(RED),
            };
            assert_eq!(doc.resolved_colour(part, &face), expected, "{at:?}");
        }
    }
}

/// A green block cut through by a red cylinder under a blue tree. At 00
/// the tree's colour paints every face; at 01 each face keeps its leaf's
/// colour and the tree's is ignored.
#[test]
fn a_tree_colour_paints_its_leaves_only_at_global_top_down() {
    for hierarchy in [0, 1] {
        let items = [
            item(150, 0, true, "4.,4.,4.,0.,0.,0.").coloured(3),
            item(154, 0, true, "6.,1.,2.,2.,-1.,0.,0.,1.").coloured(2),
            item(180, 0, false, "3,-1,-3,3")
                .hierarchy(hierarchy)
                .coloured(4),
        ];
        let import = ogeom::io::read_iges(&deck(&items), T).unwrap();
        assert!(import.report.warnings.is_empty(), "{:?}", import.report);
        assert_eq!(import.solids.len(), 1);
        let doc = &import.document;
        let (part, _) = doc.products().next().unwrap();
        let mut planes = 0;
        let mut bores = 0;
        for (face, _) in faces_at(doc.model(), &import.solids[0]) {
            let leaf = match surface_of(doc, &face) {
                Surface::Plane => {
                    planes += 1;
                    GREEN
                }
                Surface::Cylinder => {
                    bores += 1;
                    RED
                }
            };
            let expected = if hierarchy == 0 { BLUE } else { leaf };
            assert_eq!(doc.resolved_colour(part, &face), Some(expected));
        }
        assert_eq!(planes, 6);
        assert!(bores > 0);
        let body = (hierarchy == 0).then_some(BLUE);
        assert_eq!(doc.colour_of(&import.solids[0]), body);
        let written = ogeom::io::write_iges(doc, T).unwrap();
        assert_eq!(coloured_entries(&written, 186), usize::from(body.is_some()));
    }
}

/// A blue tree at 00 over an inner tree at 01 that cuts a red bore in a
/// green block, and a plain box on top: the outer blue reaches through
/// the inner tree to every leaf, which a 01 entity below cannot stop.
#[test]
fn a_tree_colour_reaches_through_a_subtree_at_global_defer() {
    let items = [
        item(150, 0, true, "4.,4.,4.,0.,0.,0.").coloured(3),
        item(154, 0, true, "6.,1.,2.,2.,-1.,0.,0.,1.").coloured(2),
        item(180, 0, true, "3,-1,-3,3").hierarchy(1),
        item(150, 0, true, "4.,4.,2.,0.,0.,4."),
        item(180, 0, false, "3,-5,-7,1").coloured(4),
    ];
    let import = ogeom::io::read_iges(&deck(&items), T).unwrap();
    assert!(import.report.warnings.is_empty(), "{:?}", import.report);
    let doc = &import.document;
    let (part, _) = doc.products().next().unwrap();
    let mut bores = 0;
    for (face, at) in faces_at(doc.model(), &import.solids[0]) {
        if matches!(surface_of(doc, &face), Surface::Cylinder) {
            bores += 1;
        }
        assert_eq!(doc.resolved_colour(part, &face), Some(BLUE), "{at:?}");
    }
    assert!(bores > 0);
}

enum Surface {
    Plane,
    Cylinder,
}

fn surface_of(doc: &Document, face: &Shape) -> Surface {
    let data = doc.model().node(face).unwrap().data().as_face().unwrap();
    match doc.model().geometry().surface(data.surface).unwrap() {
        ogeom::geom::SurfaceGeometry::Plane(_) => Surface::Plane,
        ogeom::geom::SurfaceGeometry::Cylinder(_) => Surface::Cylinder,
        other => panic!("unexpected surface {other:?}"),
    }
}

/// A solid assembly (184) and a solid instance (430), blue over red
/// items: at 00 the parent's colour paints them, at 01 the items keep
/// their own.
#[test]
fn an_assembly_and_a_solid_instance_colour_at_global_top_down() {
    for hierarchy in [0, 1] {
        let expected = if hierarchy == 0 { BLUE } else { RED };
        let assembly = [
            item(150, 0, true, "1.,1.,1.,0.,0.,0.").coloured(2),
            item(150, 0, true, "1.,1.,1.,3.,0.,0.").coloured(2),
            item(184, 0, false, "2,1,3,0,0")
                .hierarchy(hierarchy)
                .coloured(4),
        ];
        let instance = [
            item(150, 0, true, "1.,1.,1.,0.,0.,0.").coloured(2),
            item(430, 0, false, "1").hierarchy(hierarchy).coloured(4),
        ];
        for (items, count) in [(&assembly[..], 2), (&instance[..], 1)] {
            let import = ogeom::io::read_iges(&deck(items), T).unwrap();
            assert!(import.report.warnings.is_empty(), "{:?}", import.report);
            assert_eq!(import.solids.len(), count);
            for solid in &import.solids {
                assert_eq!(import.document.colour_of(solid), Some(expected));
            }
        }
    }
}

/// A blue parent at hierarchy 02 over a red block, of each kind that passes
/// a colour down: a Hierarchy property (406 form 10) whose colour flag is
/// 0 paints the block blue and one whose flag is 1 leaves it red (IGES 5.3,
/// section 4.106). Without the property, or with a flag that is neither,
/// the block keeps its red and one warning names the parent.
#[test]
fn a_coloured_parent_at_hierarchy_02_reads_its_hierarchy_property() {
    let block = || item(150, 0, true, "1.,1.,1.,0.,0.,0.").coloured(2);
    let parent = |kind, owned, params: &str| item(kind, 0, owned, params).hierarchy(2).coloured(4);
    let decks: [(Vec<_>, usize); 5] = [
        (
            vec![
                block(),
                item(308, 0, true, "0,3HONE,1,1"),
                parent(408, false, "3,0.,0.,0.,1."),
            ],
            2,
        ),
        (
            vec![
                block(),
                parent(308, true, "0,3HONE,1,1"),
                item(408, 0, false, "3,0.,0.,0.,1."),
            ],
            1,
        ),
        (
            vec![
                block(),
                item(150, 0, true, "1.,1.,1.,0.5,0.,0.").coloured(2),
                parent(180, false, "3,-1,-3,1"),
            ],
            2,
        ),
        (vec![block(), parent(184, false, "1,1,0")], 1),
        (vec![block(), parent(430, false, "1")], 1),
    ];
    for (items, at) in decks {
        let de = 2 * at + 1;
        // The parent's back-pointer list is empty and its property list
        // names the hierarchy property after the deck's other entries.
        let with = |flag: &str| {
            let mut items = items.clone();
            let property = 2 * items.len() + 1;
            items[at] = items[at].clone().with_property(property);
            items.push(item(406, 10, true, &format!("6,0,0,0,0,0,{flag}")));
            items
        };
        let cases = [
            (with("0"), BLUE, None),
            (with("1"), RED, None),
            (
                items.clone(),
                RED,
                Some("without a hierarchy property (406 form 10)"),
            ),
            (
                with("2"),
                RED,
                Some("with a hierarchy property (406 form 10) whose colour flag is not 0 or 1"),
            ),
        ];
        for (items, expected, missing) in cases {
            let import = ogeom::io::read_iges(&deck(&items), T).unwrap();
            let warned: Vec<String> = missing
                .map(|m| format!("D{de}: colour hierarchy 02 {m}; its colour is not passed down"))
                .into_iter()
                .collect();
            assert_eq!(import.report.warnings, warned, "D{de}");
            assert!(import.report.skipped.is_empty(), "{:?}", import.report);
            assert!(!import.solids.is_empty());
            for solid in &import.solids {
                assert_eq!(import.document.colour_of(solid), Some(expected), "D{de}");
            }
        }
    }
}

/// A slab with a low pillar and a tall one, cut by a blue tool whose floor
/// cuts a new floor into the tall pillar and only rests on the low one's
/// top: only the new floor and the pocket's walls are blue, and a red
/// part keeps its red top without a merge warning.
#[test]
fn a_tool_resting_on_a_top_it_does_not_cut_leaves_that_top_alone() {
    for part in [0, 2] {
        let items = [
            item(150, 0, true, "10.,2.,1.,0.,0.,0.").coloured(part),
            item(150, 0, true, "2.,2.,1.,0.,0.,1.").coloured(part),
            item(150, 0, true, "2.,2.,3.,6.,0.,1.").coloured(part),
            item(150, 0, true, "7.,1.,1.,0.5,0.5,2.").coloured(4),
            item(180, 0, false, "7,-1,-3,1,-5,1,-7,3").hierarchy(1),
        ];
        let import = ogeom::io::read_iges(&deck(&items), T).unwrap();
        assert!(import.report.warnings.is_empty(), "{:?}", import.report);
        // Planar faces triangulate exactly: only rounding separates the
        // measure from 36 - 1.5.
        let v = volume(import.document.model(), &import.solids[0]);
        assert!((v - 34.5).abs() < 1e-9, "{v}");
        let own = (part != 0).then_some(RED);
        let mut floors = 0;
        for (at, colour) in shown(&import) {
            // The tunnel the tool leaves in the tall pillar, open at x = 6.
            let pocket = at.x > 6.0 + 1e-9
                && at.x < 7.5 + 1e-9
                && (0.5 - 1e-9..=1.5 + 1e-9).contains(&at.y)
                && (2.0 - 1e-9..=3.0 + 1e-9).contains(&at.z);
            if pocket && (at.z - 2.0).abs() < 1e-9 {
                floors += 1;
            }
            assert_eq!(colour, if pocket { Some(BLUE) } else { own }, "{at:?}");
        }
        assert_eq!(floors, 1);
    }
}

/// A blue manifold solid (186) over red faces (510): at 00 the solid's
/// colour paints every face, at 01 the faces keep theirs, and at 02
/// without a hierarchy property the faces keep theirs with a warning
/// naming the solid.
#[test]
fn a_solid_colour_paints_its_faces_only_at_global_top_down() {
    let mut model = Model::new();
    let solid = ogeom::algo::make_box(&mut model, Frame::WORLD, (20.0, 12.0, 8.0), T)
        .unwrap()
        .shape;
    let mut document = Document::over(model);
    document.add_part("box", solid);
    let plain = ogeom::io::write_iges(&document, T).unwrap();
    assert_eq!(hierarchies(&plain, 186), [0]);
    let painted = recolour(&recolour(&plain, 186, |_| 4), 510, |_| 2);
    for (hierarchy, expected) in [(0, BLUE), (1, RED)] {
        let deck = with_hierarchy(&painted, 186, hierarchy);
        let import = ogeom::io::read_iges(&deck, T).unwrap();
        for (at, colour) in shown(&import) {
            assert!(same(colour, Some(expected)), "{at:?}: {colour:?}");
        }
    }
    let import = ogeom::io::read_iges(&with_hierarchy(&painted, 186, 2), T).unwrap();
    for (at, colour) in shown(&import) {
        assert!(same(colour, Some(RED)), "{at:?}: {colour:?}");
    }
    let [warning] = &import.report.warnings[..] else {
        panic!("{:?}", import.report.warnings);
    };
    assert!(
        warning.ends_with(
            ": colour hierarchy 02 without a hierarchy property (406 form 10); \
             its colour is not passed down"
        ),
        "{warning}"
    );
}

#[test]
fn reflected_union_keeps_the_first_leaf_on_aligned_walls() {
    // Reflection in x=2 leaves the red cube spanning [0,4]. The green
    // block extends it to x=6. Their four sides and left end coincide.
    let items = [
        item(124, 0, true, "-1.,0.,0.,4.,0.,1.,0.,0.,0.,0.,1.,0."),
        item(150, 0, true, "4.,4.,4.,0.,0.,0.")
            .placed_by(1)
            .coloured(2),
        item(150, 0, true, "6.,4.,4.,0.,0.,0.").coloured(3),
        item(180, 0, false, "3,-3,-5,1").hierarchy(1).coloured(4),
    ];
    let import = ogeom::io::read_iges(&deck(&items), T).unwrap();
    let faces = shown(&import);
    assert_eq!(faces.iter().filter(|(_, c)| *c == Some(RED)).count(), 5);
    for (at, colour) in faces {
        assert_eq!(colour, Some(if at.x < 4. { RED } else { GREEN }), "{at:?}");
    }
    assert!(
        import
            .report
            .warnings
            .iter()
            .any(|w| w.contains("D7:") && w.contains("merges"))
    );
}

#[test]
fn a_touching_cut_neither_paints_nor_merges() {
    for (field, expected) in [(0, None), (2, Some(RED))] {
        let items = [
            item(150, 0, true, "4.,4.,4.,0.,0.,0.").coloured(field),
            item(150, 0, true, "4.,4.,4.,4.,0.,0.").coloured(3),
            item(180, 0, false, "3,-1,-3,3"),
        ];
        let import = ogeom::io::read_iges(&deck(&items), T).unwrap();
        assert!(import.report.warnings.is_empty(), "{:?}", import.report);
        let faces = shown(&import);
        assert_eq!(faces.len(), 6);
        for (at, colour) in faces {
            assert_eq!(colour, expected, "{at:?}");
        }
    }
}

#[test]
fn a_merge_and_an_invalid_tree_colour_are_both_reported_once() {
    for field in [9, -99] {
        let items = [
            item(150, 0, true, "4.,4.,4.,0.,0.,0.").coloured(2),
            item(150, 0, true, "6.,4.,4.,0.,0.,0.").coloured(3),
            item(180, 0, false, "3,-1,-3,1").coloured(field),
        ];
        let import = ogeom::io::read_iges(&deck(&items), T).unwrap();
        for kind in ["merges", &field.to_string()] {
            let warnings = &import.report.warnings;
            assert_eq!(
                warnings
                    .iter()
                    .filter(|w| w.starts_with("D5:") && w.contains(kind))
                    .count(),
                1,
                "{warnings:?}"
            );
        }
    }
}

#[test]
fn independent_lines_and_points_resolve_their_directory_colours() {
    let items = [
        item(314, 0, false, "0.,100.,0."),
        item(110, 0, false, "0.,0.,0.,1.,0.,0.").coloured(-1),
        item(116, 0, false, "2.,0.,0.,0").coloured(2),
        item(116, 0, false, "3.,0.,0.,0").coloured(9),
    ];
    let import = ogeom::io::read_iges(&deck(&items), T).unwrap();
    assert_eq!(import.document.colour_of(&import.wires[0]), Some(GREEN));
    assert_eq!(import.document.colour_of(&import.points[0]), Some(RED));
    assert_eq!(import.document.colour_of(&import.points[1]), None);
    assert!(import.report.skipped.is_empty(), "{:?}", import.report);
    assert!(
        import
            .report
            .warnings
            .iter()
            .any(|w| w.starts_with("D7:") && w.contains("palette"))
    );
}

/// A composite curve (102) red over a green piece and an uncoloured one:
/// deferring (01), the wire shows red and the green piece's edge green;
/// at global top down (00), red paints both pieces and no edge keeps a
/// colour of its own. Placed by a subfigure instance, the same holds under
/// an uncoloured instance, and a blue instance at 00 paints the whole
/// wire blue. An undefined flag on the composite is warned about, and the
/// pieces keep their own colours.
#[test]
fn a_composite_curves_pieces_show_their_colours_as_its_hierarchy_says() {
    let pieces = |owned: bool, flag: u8| {
        [
            item(110, 0, true, "0.,0.,0.,1.,0.,0.").coloured(3),
            item(110, 0, true, "1.,0.,0.,1.,1.,0."),
            item(102, 0, owned, "2,1,3").hierarchy(flag).coloured(2),
        ]
    };
    let placed = |flag: u8, instance: i64| {
        let mut items = pieces(true, flag).to_vec();
        items.push(item(308, 0, true, "0,1HD,1,5"));
        items.push(item(408, 0, false, "7,0.,0.,0.,1.").coloured(instance));
        items
    };
    for (items, wire, edges, warned) in [
        (pieces(false, 1).to_vec(), RED, [Some(GREEN), None], false),
        (pieces(false, 0).to_vec(), RED, [None, None], false),
        (pieces(false, 99).to_vec(), RED, [Some(GREEN), None], true),
        (placed(1, 0), RED, [Some(GREEN), None], false),
        (placed(1, 4), BLUE, [None, None], false),
    ] {
        let import = ogeom::io::read_iges(&deck(&items), T).unwrap();
        assert!(import.report.skipped.is_empty(), "{:?}", import.report);
        assert_eq!(
            import
                .report
                .warnings
                .iter()
                .any(|w| w.contains("colour hierarchy 99")),
            warned,
            "{:?}",
            import.report.warnings
        );
        let doc = &import.document;
        assert_eq!(import.wires.len(), 1);
        let shown = &import.wires[0];
        assert_eq!(doc.colour_of(shown), Some(wire));
        let found: Vec<_> = doc
            .model()
            .ordered_children_of(shown)
            .unwrap()
            .iter()
            .map(|e| doc.colour_of(e))
            .collect();
        assert_eq!(found, edges);
    }
}

/// A colour on a construction entity (use flag 06) is not read, for
/// construction geometry carries none, and the reader says so by name.
#[test]
fn a_colour_on_construction_geometry_is_reported_as_not_read() {
    let mut document = Document::new();
    let empty = ogeom::algo::make_compound(document.model_mut(), &[])
        .unwrap()
        .shape;
    let part = document.add_part("rig", empty);
    document
        .add_construction(
            part,
            "datum",
            ogeom::doc::ConstructionGeometry::Point(Point::new(1.0, 2.0, 3.0)),
        )
        .unwrap();
    let written = ogeom::io::write_iges(&document, T).unwrap();
    let import = ogeom::io::read_iges(&recolour(&written, 116, |_| 2), T).unwrap();
    assert_eq!(import.document.construction().len(), 1);
    assert!(import.report.skipped.is_empty(), "{:?}", import.report);
    assert_eq!(
        import.report.warnings,
        ["D1: its colour is not read: construction geometry carries no colour"]
    );
}

#[test]
fn blanked_members_and_instances_are_imported_and_named() {
    let items = [
        item(150, 0, true, "4.,4.,4.,0.,0.,0.").blanked(),
        item(308, 0, true, "0,3HBOX,1,1"),
        item(408, 0, false, "3,0.,0.,0.,1.").blanked(),
    ];
    let import = ogeom::io::read_iges(&deck(&items), T).unwrap();
    assert_eq!(import.solids.len(), 1);
    for de in ["D1:", "D5:"] {
        assert!(
            import
                .report
                .warnings
                .iter()
                .any(|w| w.starts_with(de) && w.contains("blank"))
        );
    }
}

#[test]
fn hierarchy_selects_parent_or_member_without_recolouring_other_instances() {
    let items = [
        item(150, 0, true, "4.,4.,4.,0.,0.,0.").coloured(3),
        item(154, 0, true, "6.,1.,2.,2.,-1.,0.,0.,1.").coloured(2),
        item(180, 0, true, "3,-1,-3,3"),
        item(308, 0, true, "0,4HBORE,1,5"),
        item(408, 0, false, "7,0.,0.,0.,1.").coloured(4),
        item(408, 0, false, "7,8.,0.,0.,1.")
            .hierarchy(1)
            .coloured(4),
    ];
    let import = ogeom::io::read_iges(&deck(&items), T).unwrap();
    let doc = &import.document;
    let [parent, member] = import.solids.as_slice() else {
        panic!("two placements")
    };
    assert_eq!(doc.colour_of(parent), Some(BLUE));
    assert_eq!(doc.colour_of(member), None);
    for (face, _) in faces_at(doc.model(), parent) {
        assert_eq!(doc.colour_of(&face), None);
    }
    for (face, _) in faces_at(doc.model(), member) {
        let data = doc.model().node(&face).unwrap().data().as_face().unwrap();
        let colour = match doc.model().geometry().surface(data.surface).unwrap() {
            ogeom::geom::SurfaceGeometry::Plane(_) => GREEN,
            ogeom::geom::SurfaceGeometry::Cylinder(_) => RED,
            other => panic!("unexpected surface {other:?}"),
        };
        assert_eq!(doc.colour_of(&face), Some(colour));
    }
}

/// The entities of one face as a surface exporter writes it: a trimmed
/// surface (144) over its patch, bounded by a curve on the surface (142)
/// whose model-space curve is a composite (102) of the four lines (110)
/// round the patch's corners. The items start at directory entry `de`;
/// `on_trim` and `on_surface` are the colour fields of the 144 and of the
/// patch.
fn trimmed_face(
    corners: [[f64; 3]; 4],
    de: usize,
    on_trim: i64,
    on_surface: i64,
) -> Vec<super::iges_surface_decks::Item> {
    let [p00, p10, p01, p11] = corners;
    let ring = [p00, p10, p11, p01, p00];
    let mut items: Vec<_> = ring
        .windows(2)
        .map(|w| {
            let [a, b] = [w[0], w[1]];
            let params = format!(
                "{:?},{:?},{:?},{:?},{:?},{:?}",
                a[0], a[1], a[2], b[0], b[1], b[2]
            );
            item(110, 0, true, &params)
        })
        .collect();
    let line = |k: usize| de + 2 * k;
    items.push(item(
        102,
        0,
        true,
        &format!("4,{},{},{},{}", line(0), line(1), line(2), line(3)),
    ));
    items.push(item(128, 0, true, &patch(corners)).coloured(on_surface));
    items.push(item(
        142,
        0,
        true,
        &format!("0,{},0,{},2", line(5), line(4)),
    ));
    items.push(item(144, 0, false, &format!("{},1,0,{}", line(5), line(6))).coloured(on_trim));
    items
}

/// The entities of one face as a bounded surface (143) over its patch,
/// its boundary entity (141) a composite (102) of the four lines (110)
/// round the patch's corners; eight items from directory entry `de`, as
/// [`trimmed_face`] writes. `on_bounded` and `on_surface` are the colour
/// fields of the 143 and of the patch.
fn bounded_face(
    corners: [[f64; 3]; 4],
    de: usize,
    on_bounded: i64,
    on_surface: i64,
) -> Vec<super::iges_surface_decks::Item> {
    let mut items = trimmed_face(corners, de, 0, on_surface);
    items.truncate(6);
    let at = |k: usize| de + 2 * k;
    items.push(item(
        141,
        0,
        true,
        &format!("0,1,{},1,{},1,0", at(5), at(4)),
    ));
    items.push(item(143, 0, false, &format!("0,{},1,{}", at(5), at(6))).coloured(on_bounded));
    items
}

/// A surface deck as exporters write one: a cube of five trimmed surfaces
/// and a bounded one. The two horizontal faces and the bounded face at
/// `x = a` are coloured only through their patches, pointing at a colour
/// definition (314); the other three through the trimmed surfaces, in the
/// palette's blue, one of them over a green patch, which its own colour
/// outranks. The faces sew into the cube, each showing its colour; a deck
/// whose faces are all one palette red gives the cube that colour as a
/// whole.
#[test]
fn a_surface_deck_reads_each_face_colour() {
    let a = 10.0;
    let amber = Colour::rgb(1.0, 0.5, 0.0);
    // Eight items a face; the 314 follows the six faces.
    let colour_de = 2 * 48 + 1;
    let mut items = Vec::new();
    for (k, corners) in cube_faces(a).into_iter().enumerate() {
        let de = 2 * items.len() + 1;
        let amber_de = -(colour_de as i64);
        items.extend(match k {
            0 | 1 => trimmed_face(corners, de, 0, amber_de),
            2 => trimmed_face(corners, de, 4, 3),
            5 => bounded_face(corners, de, 0, amber_de),
            _ => trimmed_face(corners, de, 4, 0),
        });
    }
    items.push(item(314, 0, false, "100.,50.,0.,5HAMBER"));
    let import = ogeom::io::read_iges(&deck(&items), T).unwrap();
    assert_eq!(
        import.solids.len(),
        1,
        "{} sheets, {:?}",
        import.sheets.len(),
        import.report.warnings
    );
    assert!(
        import.report.skipped.is_empty(),
        "{:?}",
        import.report.skipped
    );
    let v = volume(import.document.model(), &import.solids[0]);
    assert!((v - a * a * a).abs() < 1e-6, "{v}");
    assert_eq!(import.document.colour_of(&import.solids[0]), None);
    for (at, colour) in shown(&import) {
        let horizontal = at.z.abs() < 1e-9 || (at.z - a).abs() < 1e-9;
        let want = if horizontal || (at.x - a).abs() < 1e-9 {
            amber
        } else {
            BLUE
        };
        assert!(same(colour, Some(want)), "{at:?}: {colour:?}");
    }

    let mut red = Vec::new();
    for corners in cube_faces(a) {
        let de = 2 * red.len() + 1;
        red.extend(trimmed_face(corners, de, 2, 0));
    }
    let import = ogeom::io::read_iges(&deck(&red), T).unwrap();
    assert_eq!(import.solids.len(), 1);
    let document = &import.document;
    assert!(same(document.colour_of(&import.solids[0]), Some(RED)));
    for (face, _) in faces_at(document.model(), &import.solids[0]) {
        assert_eq!(
            document.colour_of(&face),
            None,
            "the body's colour, not each face's"
        );
    }
}

/// Set the colour field of every directory entry of type `kind`, the `k`th
/// of them to `colour(k)`.
fn recolour(deck: &str, kind: i64, colour: impl Fn(usize) -> i64) -> String {
    let lines: Vec<&str> = deck.lines().collect();
    let mut out = Vec::with_capacity(lines.len());
    let mut k = 0;
    let mut i = 0;
    while i < lines.len() {
        let line = lines[i];
        let directory = line.as_bytes().get(72) == Some(&b'D');
        if directory && line[..8].trim().parse::<i64>().ok() == Some(kind) {
            let second = lines[i + 1];
            out.push(line.to_owned());
            out.push(format!(
                "{}{:>8}{}",
                &second[..16],
                colour(k),
                &second[24..]
            ));
            k += 1;
            i += 2;
        } else {
            out.push(line.to_owned());
            i += 1;
        }
    }
    out.join("\n") + "\n"
}

/// How many directory entries of type `kind` give a colour.
fn coloured_entries(deck: &str, kind: i64) -> usize {
    let lines: Vec<&str> = deck
        .lines()
        .filter(|l| l.as_bytes().get(72) == Some(&b'D'))
        .collect();
    lines
        .chunks(2)
        .filter(|pair| pair[0][..8].trim().parse::<i64>().ok() == Some(kind))
        .filter(|pair| !matches!(pair[1][16..24].trim(), "" | "0"))
        .count()
}

/// The hierarchy field (the status number's last two digits) of every
/// directory entry of type `kind`.
fn hierarchies(deck: &str, kind: i64) -> Vec<u8> {
    deck.lines()
        .filter(|l| l.as_bytes().get(72) == Some(&b'D'))
        .step_by(2)
        .filter(|l| l[..8].trim().parse::<i64>().ok() == Some(kind))
        .map(|l| l[70..72].parse().unwrap())
        .collect()
}

/// `deck` with the hierarchy field of every entry of type `kind` set.
fn with_hierarchy(deck: &str, kind: i64, hierarchy: u8) -> String {
    let mut out: Vec<String> = Vec::new();
    let mut first = true;
    for line in deck.lines() {
        let directory = line.as_bytes().get(72) == Some(&b'D');
        if directory && first && line[..8].trim().parse::<i64>().ok() == Some(kind) {
            out.push(format!("{}{hierarchy:02}{}", &line[..70], &line[72..]));
        } else {
            out.push(line.to_owned());
        }
        if directory {
            first = !first;
        }
    }
    out.join("\n") + "\n"
}

/// A manifold solid as exporters colour one: by each face (510), three
/// palette colours in turn, or only by the surfaces the faces lie on.
/// The faces read their own colours, or their surfaces'; a solid whose
/// faces all show one colour shows it as a whole.
#[test]
fn a_manifold_solid_reads_its_faces_or_their_surfaces_colours() {
    let mut model = Model::new();
    let solid = ogeom::algo::make_box(&mut model, Frame::WORLD, (20.0, 12.0, 8.0), T)
        .unwrap()
        .shape;
    let mut document = Document::over(model);
    document.add_part("box", solid);
    let plain = ogeom::io::write_iges(&document, T).unwrap();

    // Change only the 186's subordinate switch. Logical membership
    // leaves the box at top level, with the same six coloured faces.
    let mut logical = plain.clone();
    let start = logical
        .lines()
        .find(|l| l.as_bytes()[72] == b'D' && l[..8].trim() == "186")
        .unwrap();
    let status = logical.find(start).unwrap() + 64;
    logical.replace_range(status..status + 8, "00020000");
    let logical = ogeom::io::read_iges(&recolour(&logical, 510, |_| 2), T).unwrap();
    assert_eq!(logical.solids.len(), 1);
    assert_eq!(logical.document.colour_of(&logical.solids[0]), Some(RED));

    let by_face = recolour(&plain, 510, |k| 2 + (k % 3) as i64);
    let import = ogeom::io::read_iges(&by_face, T).unwrap();
    let v = volume(import.document.model(), &import.solids[0]);
    assert!((v - 1920.0).abs() < 1e-6, "{v}");
    assert_eq!(import.document.colour_of(&import.solids[0]), None);
    let read = shown(&import);
    for want in [RED, GREEN, BLUE] {
        let n = read.iter().filter(|(_, c)| same(*c, Some(want))).count();
        assert_eq!(n, 2, "{want:?} in {read:?}");
    }

    let surfaces: Vec<i64> = plain
        .lines()
        .filter(|l| l.as_bytes().get(72) == Some(&b'D'))
        .step_by(2)
        .filter_map(|l| l[..8].trim().parse().ok())
        .filter(|k| matches!(k, 108 | 128 | 190))
        .collect();
    assert!(!surfaces.is_empty());
    let mut by_surface = plain.clone();
    for kind in [108, 128, 190] {
        by_surface = recolour(&by_surface, kind, |_| 4);
    }
    let import = ogeom::io::read_iges(&by_surface, T).unwrap();
    assert!(same(
        import.document.colour_of(&import.solids[0]),
        Some(BLUE)
    ));
}

/// A red solid over white surfaces, as a deck whose surfaces kept an old
/// colour: every face shows red, the solid's colour outranking its faces'
/// surfaces'.
#[test]
fn a_solid_colour_outranks_its_surfaces() {
    let mut model = Model::new();
    let solid = ogeom::algo::make_box(&mut model, Frame::WORLD, (20.0, 12.0, 8.0), T)
        .unwrap()
        .shape;
    let mut document = Document::over(model);
    document.add_part("box", solid);
    let plain = ogeom::io::write_iges(&document, T).unwrap();
    let mut stale = recolour(&plain, 186, |_| 2);
    for kind in [108, 128, 190] {
        stale = recolour(&stale, kind, |_| 8);
    }
    let import = ogeom::io::read_iges(&stale, T).unwrap();
    assert!(same(
        import.document.colour_of(&import.solids[0]),
        Some(RED)
    ));
    for (at, colour) in shown(&import) {
        assert!(same(colour, Some(RED)), "{at:?}: {colour:?}");
    }
}

/// The colour a face shows: its own, else its body's.
fn face_or_body(document: &Document, body: &Shape, face: &Shape) -> Option<Colour> {
    document
        .colour_of(face)
        .or_else(|| document.colour_of(body))
}

/// An open sheet of three trimmed faces round a cube's corner, red, green
/// and uncoloured, and an untrimmed patch standing alone in yellow: the
/// sheet keeps no colour and each face its own, and the patch's sheet
/// shows yellow as a whole. Each sheet has the area its faces give.
#[test]
fn open_sheets_read_their_face_colours() {
    let a = 10.0;
    let corner = cube_faces(a);
    let mut items = Vec::new();
    for (corners, colour) in [(corner[0], 2), (corner[2], 3), (corner[4], 0)] {
        let de = 2 * items.len() + 1;
        items.extend(trimmed_face(corners, de, colour, 0));
    }
    let far = [
        [50., 0., 0.],
        [50. + a, 0., 0.],
        [50., a, 0.],
        [50. + a, a, 0.],
    ];
    items.push(item(128, 0, false, &patch(far)).coloured(5));
    let import = ogeom::io::read_iges(&deck(&items), T).unwrap();
    assert!(import.solids.is_empty());
    assert_eq!(import.sheets.len(), 2, "{:?}", import.report.warnings);
    let document = &import.document;
    let model = document.model();
    let yellow = Colour::rgb(1.0, 1.0, 0.0);
    for sheet in &import.sheets {
        let faces = faces_at(model, sheet);
        let area = ogeom::algo::surface_properties(model, sheet, Deflection::default(), T)
            .unwrap()
            .mass;
        assert!(
            (area - f64::from(u32::try_from(faces.len()).unwrap()) * a * a).abs() < 1e-6,
            "{area}"
        );
        if faces.len() == 1 {
            assert!(same(document.colour_of(sheet), Some(yellow)));
            assert_eq!(document.colour_of(&faces[0].0), None);
            continue;
        }
        assert_eq!(faces.len(), 3);
        assert_eq!(document.colour_of(sheet), None);
        for (face, at) in &faces {
            let want = if at.z.abs() < 1e-9 {
                Some(RED)
            } else if at.y.abs() < 1e-9 {
                Some(GREEN)
            } else {
                None
            };
            assert!(same(face_or_body(document, sheet, face), want), "{at:?}");
        }
    }
}

/// Colour fields that name no colour, as damaged or careless exporters
/// write them: a definition with no components, one with text for a
/// component, one with a component that is not a number and one past 100,
/// a palette number past 8, and a pointer at a line. Each patch reads
/// uncoloured, and one warning names the entity at fault.
#[test]
fn colours_that_name_no_colour_are_ignored_by_name() {
    let a = 10.0;
    let colours = [-13, -15, 9, -17, -19, -21];
    let mut items: Vec<_> = colours
        .iter()
        .enumerate()
        .map(|(k, &c)| {
            let x = 20.0 * f64::from(u32::try_from(k).unwrap());
            let corners = [[x, 0., 0.], [x + a, 0., 0.], [x, a, 0.], [x + a, a, 0.]];
            item(128, 0, false, &patch(corners)).coloured(c)
        })
        .collect();
    items.push(item(314, 0, false, ""));
    items.push(item(314, 0, false, "5HAMBER,1.,2."));
    items.push(item(110, 0, false, "0.,0.,50.,1.,0.,50."));
    items.push(item(314, 0, false, "NaN,0.,0."));
    items.push(item(314, 0, false, "150.,0.,0."));
    let import = ogeom::io::read_iges(&deck(&items), T).unwrap();
    assert_eq!(import.sheets.len(), 6);
    let document = &import.document;
    for sheet in &import.sheets {
        assert_eq!(document.colour_of(sheet), None);
        for (face, _) in faces_at(document.model(), sheet) {
            assert_eq!(document.colour_of(&face), None);
        }
    }
    let warnings = &import.report.warnings;
    for de in [13, 15, 5, 7, 19, 21] {
        let named = format!("D{de}: ");
        let n = warnings.iter().filter(|w| w.starts_with(&named)).count();
        assert_eq!(n, 1, "{named} in {warnings:?}");
    }
}

/// How many of the import's only part's faces show each of `colours`.
fn tally(import: &ogeom::io::IgesImport, colours: &[Option<Colour>]) -> Vec<usize> {
    let read = shown(import);
    colours
        .iter()
        .map(|&want| read.iter().filter(|(_, c)| same(*c, want)).count())
        .collect()
}

/// A plain box as the writer writes it, its solid (186) red at
/// `hierarchy`, its first face (510) blue, and its surfaces green where
/// `green_surfaces` says.
fn red_solid_over_a_blue_face(hierarchy: u8, green_surfaces: bool) -> String {
    let mut model = Model::new();
    let solid = ogeom::algo::make_box(&mut model, Frame::WORLD, (20.0, 12.0, 8.0), T)
        .unwrap()
        .shape;
    let mut document = Document::over(model);
    document.add_part("box", solid);
    let plain = ogeom::io::write_iges(&document, T).unwrap();
    let mut deck = recolour(&recolour(&plain, 186, |_| 2), 510, |k| {
        if k == 0 { 4 } else { 0 }
    });
    if green_surfaces {
        for kind in [108, 128, 190] {
            deck = recolour(&deck, kind, |_| 3);
        }
    }
    with_hierarchy(&deck, 186, hierarchy)
}

/// A red solid over one blue face: at 00 the solid paints all six; at 01,
/// and at 02 without a hierarchy property, the blue face keeps its blue,
/// a face over a green surface shows green, and only a face with neither
/// shows the solid's red.
#[test]
fn a_solid_colour_below_global_top_down_shows_only_on_uncoloured_faces() {
    let colours = [Some(RED), Some(GREEN), Some(BLUE)];
    for (hierarchy, warned) in [(0, false), (1, false), (2, true)] {
        for green_surfaces in [false, true] {
            let deck = red_solid_over_a_blue_face(hierarchy, green_surfaces);
            let import = ogeom::io::read_iges(&deck, T).unwrap();
            assert_eq!(import.report.warnings.len(), usize::from(warned));
            let expected = match (hierarchy, green_surfaces) {
                (0, _) => [6, 0, 0],
                (_, false) => [5, 0, 1],
                (_, true) => [0, 5, 1],
            };
            assert_eq!(
                tally(&import, &colours),
                expected,
                "{hierarchy} {green_surfaces}"
            );
        }
    }
}

/// A blue solid at 00 over a shell at 01, its faces red, or uncoloured
/// over green surfaces: the solid's blue reaches every face through the
/// shell.
#[test]
fn a_solid_colour_at_global_top_down_reaches_through_a_deferring_shell() {
    let mut model = Model::new();
    let solid = ogeom::algo::make_box(&mut model, Frame::WORLD, (2.0, 2.0, 2.0), T)
        .unwrap()
        .shape;
    let mut document = Document::over(model);
    document.add_part("box", solid);
    let plain = recolour(&ogeom::io::write_iges(&document, T).unwrap(), 186, |_| 4);
    let mut green = plain.clone();
    for kind in [108, 128, 190] {
        green = recolour(&green, kind, |_| 3);
    }
    for deck in [
        recolour(&plain, 510, |_| 2),
        recolour(&plain, 510, |k| if k == 0 { 2 } else { 0 }),
        green,
    ] {
        let import = ogeom::io::read_iges(&with_hierarchy(&deck, 514, 1), T).unwrap();
        assert!(import.report.warnings.is_empty(), "{:?}", import.report);
        assert_eq!(tally(&import, &[Some(BLUE)]), [6]);
    }
}

/// A red array at 00 and an uncoloured one place a group (402) of a blue
/// line and a green point; two instances, one red at 00, place two
/// definitions that each list the same blue line only logically (02). A
/// group's members and a definition's logical members are not physically
/// subordinate to it, so each copy keeps its own colour, the copies the
/// uncoloured parent places included.
#[test]
fn a_forced_colour_skips_logical_members_and_leaves_shared_copies_alone() {
    let grouped = [
        item(110, 0, true, "0.,0.,0.,10.,0.,0.")
            .logically_owned()
            .coloured(4),
        item(116, 0, true, "5.,5.,0.,0")
            .logically_owned()
            .coloured(3),
        item(402, 7, false, "2,1,3"),
        item(412, 0, false, "5,1.,0.,0.,0.,1,1,0.,0.,0.,0,0"),
        item(412, 0, false, "5,1.,20.,0.,0.,1,1,0.,0.,0.,0,0").coloured(2),
    ];
    let listed = [
        item(110, 0, true, "0.,0.,0.,10.,0.,0.")
            .logically_owned()
            .coloured(4),
        item(308, 0, true, "0,2HA1,1,1"),
        item(308, 0, true, "0,2HA2,1,1"),
        item(408, 0, false, "3,0.,0.,0.,1."),
        item(408, 0, false, "5,20.,0.,0.,1.").coloured(2),
    ];
    for (items, points) in [(&grouped[..], 2), (&listed[..], 0)] {
        let import = ogeom::io::read_iges(&deck(items), T).unwrap();
        assert!(import.report.warnings.is_empty(), "{:?}", import.report);
        let doc = &import.document;
        assert_eq!(import.wires.len(), 2);
        assert_eq!(import.points.len(), points);
        for wire in &import.wires {
            assert_eq!(doc.colour_of(wire), Some(BLUE));
        }
        for point in &import.points {
            assert_eq!(doc.colour_of(point), Some(GREEN));
        }
    }
}

/// A yellow instance at 00 over a definition that defers (01), lists
/// itself as 02 without a hierarchy property, or gives the undefined
/// flag 99, holding a red block, a blue line and a green point: yellow
/// reaches every member, whatever the definition's flag, and nothing is
/// warned or refused. Without the instance's colour the members keep
/// their own, the undefined flag of the uncoloured definition included.
#[test]
fn a_forced_colour_reaches_through_any_hierarchy_flag_below() {
    let yellow = Colour::rgb(1.0, 1.0, 0.0);
    for flag in [1, 2, 99] {
        for (instance, solid, line, point) in [
            (5, Some(yellow), Some(yellow), Some(yellow)),
            (0, Some(RED), Some(BLUE), Some(GREEN)),
        ] {
            let items = [
                item(150, 0, true, "2.,2.,2.,0.,0.,0.").coloured(2),
                item(110, 0, true, "0.,0.,0.,10.,0.,0.").coloured(4),
                item(116, 0, true, "5.,5.,0.,0").coloured(3),
                item(308, 0, true, "0,1HD,3,1,3,5").hierarchy(flag),
                item(408, 0, false, "7,0.,0.,0.,1.").coloured(instance),
            ];
            let import = ogeom::io::read_iges(&deck(&items), T).unwrap();
            assert!(
                import.report.warnings.is_empty(),
                "{flag}: {:?}",
                import.report
            );
            let doc = &import.document;
            assert_eq!(doc.colour_of(&import.solids[0]), solid, "{flag}");
            assert_eq!(doc.colour_of(&import.wires[0]), line, "{flag}");
            assert_eq!(doc.colour_of(&import.points[0]), point, "{flag}");
        }
    }
    // A coloured definition whose flag is undefined is still refused.
    let items = [
        item(150, 0, true, "2.,2.,2.,0.,0.,0."),
        item(308, 0, true, "0,1HD,1,1").hierarchy(99).coloured(2),
        item(408, 0, false, "3,0.,0.,0.,1."),
    ];
    let refused = ogeom::io::read_iges(&deck(&items), T)
        .unwrap_err()
        .to_string();
    assert!(refused.contains("D3: colour hierarchy 99"), "{refused}");
}

/// A block at hierarchy 02 without a hierarchy property: alone and red it
/// shows red, and uncoloured under a red instance at 00 it shows the
/// instance's red. Nothing lies below a block for its flag to govern, so
/// neither warns.
#[test]
fn a_primitive_at_hierarchy_02_needs_no_hierarchy_property() {
    let alone = [item(150, 0, false, "1.,1.,1.,0.,0.,0.")
        .hierarchy(2)
        .coloured(2)];
    let placed = [
        item(150, 0, true, "1.,1.,1.,0.,0.,0.").hierarchy(2),
        item(308, 0, true, "0,1HA,1,1"),
        item(408, 0, false, "3,0.,0.,0.,1.").coloured(2),
    ];
    for items in [&alone[..], &placed[..]] {
        let import = ogeom::io::read_iges(&deck(items), T).unwrap();
        assert!(import.report.warnings.is_empty(), "{:?}", import.report);
        assert_eq!(import.document.colour_of(&import.solids[0]), Some(RED));
    }
}

/// Properties named by negated pointers, as the format allows: a red
/// instance at 02 whose hierarchy property (406 form 10) passes its
/// colour down, and a block named by a Name property (406 form 15). Each
/// property is read, and neither is counted as skipped.
#[test]
fn properties_named_by_negated_pointers_count_as_read() {
    let hierarchy = [
        item(150, 0, true, "2.,2.,2.,0.,0.,0.").coloured(4),
        item(308, 0, true, "0,1HA,1,1"),
        item(406, 10, true, "6,0,0,0,0,0,0"),
        item(408, 0, false, "3,0.,0.,0.,1.,0,1,-5")
            .hierarchy(2)
            .coloured(2),
    ];
    let import = ogeom::io::read_iges(&deck(&hierarchy), T).unwrap();
    assert!(import.report.warnings.is_empty(), "{:?}", import.report);
    assert!(import.report.skipped.is_empty(), "{:?}", import.report);
    assert_eq!(import.document.colour_of(&import.solids[0]), Some(RED));
    let named = [
        item(406, 15, true, "1,5HBLOCK"),
        item(150, 0, false, "1.,1.,1.,0.,0.,0.,1.,0.,0.,0.,0.,1.,0,1,-1"),
    ];
    let import = ogeom::io::read_iges(&deck(&named), T).unwrap();
    assert!(import.report.skipped.is_empty(), "{:?}", import.report);
    let names: Vec<_> = import
        .document
        .products()
        .map(|(_, p)| p.name.clone())
        .collect();
    assert_eq!(names, ["BLOCK"]);
}

/// A block stepped down to two floors side by side, cut by a blue tool
/// whose floor rests on both and cuts a new floor beyond them: the tool's
/// whole floor is blue, the patch on the far floor reached only across
/// the near one, and the floors' faces outside it are not.
#[test]
fn a_tool_floor_resting_on_a_chain_of_floors_paints_each_patch() {
    let items = [
        item(150, 0, true, "6.,2.,4.,0.,0.,0."),
        item(150, 0, true, "2.,4.,3.,0.,-1.,2."),
        item(150, 0, true, "2.,4.,3.,2.,-1.,2."),
        item(150, 0, true, "4.5,1.,1.,0.5,0.5,2.").coloured(4),
        item(180, 0, false, "7,-1,-3,3,-5,3,-7,3"),
    ];
    let import = ogeom::io::read_iges(&deck(&items), T).unwrap();
    assert!(import.report.warnings.is_empty(), "{:?}", import.report);
    let v = volume(import.document.model(), &import.solids[0]);
    assert!((v - 31.0).abs() < 1e-6, "{v}");
    let doc = &import.document;
    let (part, _) = doc.products().next().unwrap();
    let mut patches = 0;
    for (face, _) in faces_at(doc.model(), &import.solids[0]) {
        let bounds = ogeom::algo::face_bounds(doc.model(), &face).unwrap();
        let (low, high) = (bounds.low().unwrap(), bounds.high().unwrap());
        let near = |a: f64, b: f64| (a - b).abs() < 1e-6;
        if !near(low.z, 2.0) || !near(high.z, 2.0) {
            continue;
        }
        let under_tool = near(low.y, 0.5) && near(high.y, 1.5);
        patches += usize::from(under_tool);
        let colour = doc.resolved_colour(part, &face);
        assert_eq!(colour, under_tool.then_some(BLUE), "{low:?} {high:?}");
    }
    assert_eq!(patches, 3);
}
