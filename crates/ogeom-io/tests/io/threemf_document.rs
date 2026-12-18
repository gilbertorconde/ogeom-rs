//! A document written as a 3MF package and read back: each solid an
//! object, coloured as the document colours it and its faces.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom_core::Tolerances;
use ogeom_doc::{Colour, Document};
use ogeom_math::{Frame, Point};
use ogeom_mesh::Deflection;
use ogeom_topo::{Model, Shape, ShapeType};

const T: Tolerances = Tolerances::millimetres();

const RED: Colour = Colour::rgb(1.0, 0.0, 0.0);
const BLUE: Colour = Colour::rgb(0.0, 0.0, 1.0);
const GREEN: Colour = Colour::rgb(0.0, 1.0, 0.0);

/// A box 1 by 2 by 3 at the origin, in a document as the part `part`.
fn box_document() -> (Document, Shape) {
    let mut model = Model::new();
    let solid = ogeom_algo::make_box(&mut model, Frame::WORLD, (1.0, 2.0, 3.0), T)
        .unwrap()
        .shape;
    let mut document = Document::over(model);
    document.add_part("part", solid.clone());
    (document, solid)
}

/// The middle of `face`'s mesh.
fn centre(model: &Model, face: &Shape) -> Point {
    let mesh = ogeom_mesh::triangulate_face(model, face, Deflection::default(), T).unwrap();
    let n = f64::from(u32::try_from(mesh.positions.len()).unwrap());
    let sum = mesh
        .positions
        .iter()
        .fold((0.0, 0.0, 0.0), |s, p| (s.0 + p.x, s.1 + p.y, s.2 + p.z));
    Point::new(sum.0 / n, sum.1 / n, sum.2 / n)
}

/// The face of `shape` whose middle `at` picks out.
fn face_where(model: &Model, shape: &Shape, at: impl Fn(Point) -> bool) -> Shape {
    let faces: Vec<Shape> = ogeom_topo::explore_unique(model, shape, ShapeType::Face)
        .unwrap()
        .into_iter()
        .filter(|f| at(centre(model, f)))
        .collect();
    assert_eq!(faces.len(), 1, "one face is picked out");
    faces[0].clone()
}

/// The package's model part as text.
fn model_text(bytes: &[u8]) -> String {
    let parts = ogeom_io::threemf::read_package(bytes).unwrap();
    let (_, model) = parts
        .iter()
        .find(|(n, _)| n == "3D/3dmodel.model")
        .expect("a model part");
    String::from_utf8(model.clone()).unwrap()
}

/// The value of attribute `name` in the tag `tag`, if any.
fn attribute<'a>(tag: &'a str, name: &str) -> Option<&'a str> {
    let at = tag.find(&format!(" {name}=\""))? + name.len() + 3;
    Some(&tag[at..at + tag[at..].find('"')?])
}

/// Every tag named `name` in `text`, its attributes with it.
fn tags<'a>(text: &'a str, name: &str) -> Vec<&'a str> {
    let open = format!("<{name} ");
    text.match_indices(&open)
        .map(|(at, _)| &text[at..at + text[at..].find('>').unwrap()])
        .collect()
}

type Triangle = ([usize; 3], Option<(usize, usize)>);

/// The vertices and triangles of the `k`th object in `text`, with each
/// triangle's `(pid, p1)` where it names a property.
fn object_mesh(text: &str, k: usize) -> (Vec<Point>, Vec<Triangle>) {
    let object = text.split("<object ").nth(k + 1).unwrap();
    let object = &object[..object.find("</object>").unwrap()];
    let number = |tag: &str, name: &str| attribute(tag, name).unwrap().parse::<f64>().unwrap();
    let vertices = tags(object, "vertex")
        .iter()
        .map(|v| Point::new(number(v, "x"), number(v, "y"), number(v, "z")))
        .collect();
    let index = |tag: &str, name: &str| attribute(tag, name).map(|v| v.parse::<usize>().unwrap());
    let triangles = tags(object, "triangle")
        .iter()
        .map(|t| {
            let corners = ["v1", "v2", "v3"].map(|n| index(t, n).unwrap());
            (corners, index(t, "pid").zip(index(t, "p1")))
        })
        .collect();
    (vertices, triangles)
}

/// A box coloured as a whole writes, by hand, one base material that its
/// object names, and no colour group: the opening of the model part is
/// exactly this.
#[test]
fn a_coloured_box_writes_one_base_material_its_object_names() {
    let (mut document, solid) = box_document();
    document.set_colour(&solid, RED);
    let bytes = ogeom_io::write_3mf_document(&document, Deflection::default(), T).unwrap();
    let text = model_text(&bytes);
    let expected = r##"<?xml version="1.0" encoding="UTF-8"?>
<model unit="millimeter" xml:lang="en-US" xmlns="http://schemas.microsoft.com/3dmanufacturing/core/2015/02">
  <resources>
    <basematerials id="2">
      <base name="#FF0000" displaycolor="#FF0000"/>
    </basematerials>
    <object id="1" type="model" name="part" pid="2" pindex="0">
      <mesh>
"##;
    assert!(text.starts_with(expected), "{text}");
    assert!(!text.contains("colorgroup"), "{text}");
    assert!(text.ends_with(
        "  </resources>\n  <build>\n    <item objectid=\"1\"/>\n  </build>\n</model>\n"
    ));
}

/// A face coloured apart from its box writes a colour group of its one
/// colour, and exactly the triangles on that face name it: each triangle
/// is checked by where it lies, not by how the writer ordered them.
#[test]
fn a_face_coloured_apart_names_its_colour_from_its_triangles_only() {
    let (mut document, solid) = box_document();
    document.set_colour(&solid, RED);
    let top = face_where(document.model(), &solid, |c| (c.z - 3.0).abs() < 1e-9);
    document.set_colour(&top, BLUE);
    let bytes = ogeom_io::write_3mf_document(&document, Deflection::default(), T).unwrap();
    let text = model_text(&bytes);
    assert!(
        text.contains(
            "    <m:colorgroup id=\"3\">\n      <m:color color=\"#0000FF\"/>\n    </m:colorgroup>\n"
        ),
        "{text}"
    );
    let (vertices, triangles) = object_mesh(&text, 0);
    assert!(!triangles.is_empty());
    for (corners, property) in &triangles {
        let on_top = corners.iter().all(|&v| (vertices[v].z - 3.0).abs() < 1e-9);
        let want = on_top.then_some((3, 0));
        assert_eq!(*property, want, "triangle {corners:?}");
    }
}

/// A box with no colour anywhere writes no material at all.
#[test]
fn an_uncoloured_box_writes_no_material() {
    let (document, _) = box_document();
    let bytes = ogeom_io::write_3mf_document(&document, Deflection::default(), T).unwrap();
    let text = model_text(&bytes);
    assert!(!text.contains("basematerials"), "{text}");
    assert!(!text.contains("colorgroup"), "{text}");
    assert!(!text.contains(" pid="), "{text}");
}

/// The rules of the 3MF core specification and its materials extension
/// that hold of a package's text, checked without a schema validator:
/// the parts and relationship a consumer opens the package by, ids unique
/// and positive, every property named defined before it is named and
/// within its group, colours in `#RRGGBB` or `#RRGGBBAA`, triangles of
/// three distinct vertices that exist, build items naming model objects,
/// and the materials namespace declared where it is used.
pub(super) fn check_core_rules(bytes: &[u8]) {
    let parts = ogeom_io::threemf::read_package(bytes).unwrap();
    let names: Vec<&str> = parts.iter().map(|(n, _)| n.as_str()).collect();
    for required in ["[Content_Types].xml", "_rels/.rels", "3D/3dmodel.model"] {
        assert!(names.contains(&required), "{required} in {names:?}");
    }
    let part = |name: &str| {
        String::from_utf8(parts.iter().find(|(n, _)| n == name).unwrap().1.clone()).unwrap()
    };
    let types = part("[Content_Types].xml");
    assert!(types.contains(
        "Extension=\"model\" ContentType=\"application/vnd.ms-package.3dmanufacturing-3dmodel+xml\""
    ));
    assert!(types.contains("Extension=\"rels\""));
    let rels = part("_rels/.rels");
    let relationship = tags(&rels, "Relationship");
    assert!(relationship.iter().any(|r| {
        attribute(r, "Target") == Some("/3D/3dmodel.model")
            && attribute(r, "Type")
                == Some("http://schemas.microsoft.com/3dmanufacturing/2013/01/3dmodel")
    }));

    let text = part("3D/3dmodel.model");
    let model = tags(&text, "model");
    assert_eq!(model.len(), 1);
    assert!(
        [
            "micron",
            "millimeter",
            "centimeter",
            "inch",
            "foot",
            "meter"
        ]
        .contains(&attribute(model[0], "unit").unwrap_or("millimeter"))
    );
    assert_eq!(
        attribute(model[0], "xmlns"),
        Some("http://schemas.microsoft.com/3dmanufacturing/core/2015/02")
    );
    if text.contains("<m:") {
        assert_eq!(
            attribute(model[0], "xmlns:m"),
            Some("http://schemas.microsoft.com/3dmanufacturing/material/2015/02")
        );
        // A triangle naming a colour group names a resource only the
        // materials extension defines.
        assert!(
            attribute(model[0], "requiredextensions")
                .is_some_and(|r| r.split_whitespace().any(|p| p == "m")),
            "{}",
            model[0]
        );
    }
    let hex = |c: &str| {
        c.starts_with('#')
            && matches!(c.len(), 7 | 9)
            && c[1..].chars().all(|d| d.is_ascii_hexdigit())
    };

    // Resources in document order: the size of each property group, and
    // whether each id is an object, seen so far.
    let resources = &text[text.find("<resources>").unwrap()..text.find("</resources>").unwrap()];
    let mut groups: Vec<(usize, usize)> = Vec::new();
    let mut objects: Vec<usize> = Vec::new();
    let mut rest = resources;
    while let Some(at) = rest.find(['<']) {
        rest = &rest[at..];
        let end = rest.find('>').unwrap();
        let tag = &rest[..end];
        let id = || attribute(tag, "id").unwrap().parse::<usize>().unwrap();
        let close = |name: &str| &rest[..rest.find(&format!("</{name}>")).unwrap()];
        if tag.starts_with("<basematerials ") {
            let body = close("basematerials");
            let bases = tags(body, "base");
            for base in &bases {
                assert!(
                    attribute(base, "name").is_some_and(|n| !n.is_empty()),
                    "{base}"
                );
                assert!(hex(attribute(base, "displaycolor").unwrap()), "{base}");
            }
            groups.push((id(), bases.len()));
        } else if tag.starts_with("<m:colorgroup ") {
            let body = close("m:colorgroup");
            let colours = tags(body, "m:color");
            assert!(!colours.is_empty());
            for colour in &colours {
                assert!(hex(attribute(colour, "color").unwrap()), "{colour}");
            }
            groups.push((id(), colours.len()));
        } else if tag.starts_with("<object ") {
            let id = id();
            assert!(id > 0);
            assert!(
                matches!(
                    attribute(tag, "type"),
                    None | Some("model" | "solidsupport" | "support" | "surface" | "other")
                ),
                "{tag}"
            );
            let size = |pid: usize| {
                groups
                    .iter()
                    .find(|(g, _)| *g == pid)
                    .unwrap_or_else(|| panic!("property {pid} named before it is defined"))
                    .1
            };
            if let Some(pid) = attribute(tag, "pid") {
                let pindex: usize = attribute(tag, "pindex").unwrap().parse().unwrap();
                assert!(pindex < size(pid.parse().unwrap()), "{tag}");
            }
            let body = close("object");
            let vertices = tags(body, "vertex").len();
            let triangles = tags(body, "triangle");
            assert!(vertices >= 3 && !triangles.is_empty());
            for t in &triangles {
                let v =
                    ["v1", "v2", "v3"].map(|n| attribute(t, n).unwrap().parse::<usize>().unwrap());
                assert!(v.iter().all(|&i| i < vertices), "{t}");
                assert!(v[0] != v[1] && v[1] != v[2] && v[0] != v[2], "{t}");
                if let Some(pid) = attribute(t, "pid") {
                    // A triangle's property overrides its object's, which
                    // it then needs.
                    assert!(attribute(tag, "pid").is_some(), "{t} in {tag}");
                    let n = size(pid.parse().unwrap());
                    for p in ["p1", "p2", "p3"] {
                        if let Some(p) = attribute(t, p) {
                            assert!(p.parse::<usize>().unwrap() < n, "{t}");
                        }
                    }
                }
            }
            objects.push(id);
        }
        rest = &rest[end..];
    }
    let mut ids: Vec<usize> = groups
        .iter()
        .map(|(g, _)| *g)
        .chain(objects.iter().copied())
        .collect();
    let count = ids.len();
    ids.sort_unstable();
    ids.dedup();
    assert_eq!(ids.len(), count, "resource ids are unique");
    let items = tags(&text, "item");
    assert!(!items.is_empty());
    for item in items {
        let id: usize = attribute(item, "objectid").unwrap().parse().unwrap();
        assert!(objects.contains(&id), "{item}");
        // A transform is twelve finite numbers, its axes' images spanning
        // space.
        if let Some(transform) = attribute(item, "transform") {
            let m: Vec<f64> = transform
                .split(' ')
                .map(|v| v.parse::<f64>().unwrap())
                .collect();
            assert_eq!(m.len(), 12, "{item}");
            assert!(m.iter().all(|v| v.is_finite()), "{item}");
            let det = m[0] * (m[4] * m[8] - m[5] * m[7]) - m[1] * (m[3] * m[8] - m[5] * m[6])
                + m[2] * (m[3] * m[7] - m[4] * m[6]);
            assert!(det != 0.0, "{item}");
        }
    }
    // The model's metadata comes before its resources, each name one the
    // core specification lists (none is namespaced here) and given once.
    let before = &text[..text.find("<resources>").unwrap()];
    let after = &text[text.find("<resources>").unwrap()..];
    let names: Vec<&str> = tags(before, "metadata")
        .iter()
        .map(|m| attribute(m, "name").unwrap())
        .collect();
    for name in &names {
        assert!(ogeom_io::threemf::METADATA_NAMES.contains(name), "{name}");
    }
    let mut unique = names.clone();
    unique.sort_unstable();
    unique.dedup();
    assert_eq!(unique.len(), names.len(), "metadata names are unique");
    // Metadata past the resources is an object's, in its group.
    for at in after.match_indices("<metadata ").map(|(at, _)| at) {
        let open = after[..at].rfind("<metadatagroup>");
        let close = after[..at].rfind("</metadatagroup>");
        assert!(open > close, "metadata in the resources sits in a group");
    }
}

/// Packages written for a box uncoloured, coloured as a whole, and with
/// faces coloured apart all keep the core specification's rules.
#[test]
fn written_packages_keep_the_core_rules() {
    let (document, _) = box_document();
    check_core_rules(&ogeom_io::write_3mf_document(&document, Deflection::default(), T).unwrap());
    let (mut document, solid) = box_document();
    document.set_colour(&solid, RED);
    check_core_rules(&ogeom_io::write_3mf_document(&document, Deflection::default(), T).unwrap());
    let top = face_where(document.model(), &solid, |c| (c.z - 3.0).abs() < 1e-9);
    let side = face_where(document.model(), &solid, |c| c.x.abs() < 1e-9);
    document.set_colour(&top, BLUE);
    document.set_colour(&side, GREEN);
    check_core_rules(&ogeom_io::write_3mf_document(&document, Deflection::default(), T).unwrap());
}

/// Each face's colour survives the round trip: the box rebuilt from its
/// mesh as a solid of six faces, the part coloured red, the top blue, the
/// face at x = 0 green, and the other four red through the part.
#[cfg(feature = "threemf-document")]
#[test]
fn each_face_keeps_its_colour_through_a_round_trip() {
    let (mut document, solid) = box_document();
    document.set_colour(&solid, RED);
    let top = face_where(document.model(), &solid, |c| (c.z - 3.0).abs() < 1e-9);
    let side = face_where(document.model(), &solid, |c| c.x.abs() < 1e-9);
    document.set_colour(&top, BLUE);
    document.set_colour(&side, GREEN);
    let bytes = ogeom_io::write_3mf_document(&document, Deflection::default(), T).unwrap();
    let import = ogeom_io::read_3mf_document(&bytes, T).unwrap();
    assert!(import.warnings.is_empty(), "{:?}", import.warnings);
    assert!(import.dropped.is_empty(), "{:?}", import.dropped);
    assert!(import.shells.is_empty());
    assert_eq!(import.solids.len(), 1);
    let read = &import.document;
    let rebuilt = &import.solids[0];
    let model = read.model();
    let faces = ogeom_topo::explore_unique(model, rebuilt, ShapeType::Face).unwrap();
    assert_eq!(faces.len(), 6, "the box rebuilds as six planes");
    let part = read.roots()[0];
    for face in &faces {
        let c = centre(model, face);
        let want = if (c.z - 3.0).abs() < 1e-6 {
            Some(BLUE)
        } else if c.x.abs() < 1e-6 {
            Some(GREEN)
        } else {
            None
        };
        let got = read.colour_of(face);
        assert_eq!(got, want, "face at {c:?}");
        let shown = read.resolved_colour(part, face);
        assert_eq!(shown, Some(want.unwrap_or(RED)), "face at {c:?}");
    }
}

/// An object written as a modifier is dropped, with why, and an open mesh
/// is kept as a shell, next to the solid of a closed one.
#[cfg(feature = "threemf-document")]
#[test]
fn a_modifier_is_dropped_and_an_open_mesh_is_kept_as_a_shell() {
    use ogeom_io::threemf::{Object, ObjectRole};
    let (document, solid) = box_document();
    let closed =
        ogeom_mesh::triangulate(document.model(), &solid, Deflection::default(), T).unwrap();
    let mut open = closed.clone();
    for p in &mut open.positions {
        p.x += 5.0;
    }
    // Every triangle on the top goes, and the box is open there.
    let positions = open.positions.clone();
    open.triangles.retain(|t| {
        !t.iter()
            .all(|&v| (positions[v as usize].z - 3.0).abs() < 1e-9)
    });
    let mut modifier = closed.clone();
    for p in &mut modifier.positions {
        p.x -= 5.0;
    }
    let bytes = ogeom_io::write_3mf(&[
        Object {
            name: Some("closed".into()),
            ..Object::new(&closed)
        },
        Object {
            name: Some("open".into()),
            ..Object::new(&open)
        },
        Object {
            name: Some("modifier".into()),
            role: ObjectRole::Modifier,
            ..Object::new(&modifier)
        },
    ])
    .unwrap();
    let import = ogeom_io::read_3mf_document(&bytes, T).unwrap();
    assert_eq!(import.solids.len(), 1);
    assert_eq!(import.shells.len(), 1);
    assert_eq!(import.dropped.len(), 1, "{:?}", import.dropped);
    assert!(
        import.dropped[0].starts_with("modifier:"),
        "{:?}",
        import.dropped
    );
    let names: Vec<_> = import
        .document
        .products()
        .map(|(_, p)| p.name.clone())
        .collect();
    assert_eq!(names, ["closed", "open"]);
}

/// Six times the volume a mesh's triangles enclose, by the divergence
/// theorem: positive where they wind outward.
fn six_volume(vertices: &[Point], triangles: &[Triangle]) -> f64 {
    triangles
        .iter()
        .map(|(t, _)| {
            let [a, b, c] = t.map(|i| vertices[i]);
            a.x * (b.y * c.z - b.z * c.y) - a.y * (b.x * c.z - b.z * c.x)
                + a.z * (b.x * c.y - b.y * c.x)
        })
        .sum()
}

/// A part placed as it is and twice as its mirror image writes two
/// objects: the mirror images share one, placed by an item that moves
/// it, since a mirroring item would turn its triangles inside out. Both
/// objects wind outward, and no item's transform mirrors.
#[test]
fn a_part_placed_mirrored_is_meshed_again_not_mirrored_by_its_item() {
    use ogeom_math::{Direction, Transform, Vector};
    let (mut document, _) = box_document();
    let part = document.roots()[0];
    let assembly = document.add_assembly("pair");
    let mirror = Transform::plane_mirror(Point::new(-1.0, 0.0, 0.0), Direction::X);
    let moved = Transform::translation(Vector::new(0.0, 10.0, 0.0)) * mirror;
    for t in [Transform::IDENTITY, mirror, moved] {
        document.add_instance(assembly, part, t, None).unwrap();
    }
    let bytes = ogeom_io::write_3mf_document(&document, Deflection::default(), T).unwrap();
    check_core_rules(&bytes);
    let text = model_text(&bytes);
    assert_eq!(tags(&text, "object").len(), 2, "{text}");
    let items = tags(&text, "item");
    assert_eq!(items.len(), 3, "{text}");
    // Reflections in x cancel exactly; only the 10 mm move remains.
    assert_ne!(
        attribute(items[0], "objectid"),
        attribute(items[1], "objectid")
    );
    assert_eq!(
        attribute(items[1], "objectid"),
        attribute(items[2], "objectid")
    );
    assert_eq!(
        item_transform(items[2]),
        [1., 0., 0., 0., 1., 0., 0., 0., 1., 0., 10., 0.]
    );
    for item in &items[..2] {
        assert_eq!(
            item_transform(item),
            [1., 0., 0., 0., 1., 0., 0., 0., 1., 0., 0., 0.]
        );
    }
    for k in 0..2 {
        let (vertices, triangles) = object_mesh(&text, k);
        let v = six_volume(&vertices, &triangles);
        assert!((v - 36.0).abs() < 1e-6, "object {k}: {v}");
    }
}

/// A part placed again at twice its size is meshed again at that size,
/// rather than placed by an item that scales the first mesh and its
/// deviation from the surface with it: two objects, one eight times the
/// other's volume, and no item transformed.
#[test]
fn a_part_placed_scaled_is_meshed_again_at_its_size() {
    use ogeom_math::Transform;
    let (mut document, _) = box_document();
    let part = document.roots()[0];
    let assembly = document.add_assembly("pair");
    let twice = Transform::scaling(Point::new(5.0, 0.0, 0.0), 2.0, T).unwrap();
    for t in [Transform::IDENTITY, twice] {
        document.add_instance(assembly, part, t, None).unwrap();
    }
    let bytes = ogeom_io::write_3mf_document(&document, Deflection::default(), T).unwrap();
    check_core_rules(&bytes);
    let text = model_text(&bytes);
    assert_eq!(tags(&text, "object").len(), 2, "{text}");
    let items = tags(&text, "item");
    assert!(
        items.iter().all(|i| attribute(i, "transform").is_none()),
        "{text}"
    );
    let mut volumes: Vec<f64> = (0..2)
        .map(|k| {
            let (vertices, triangles) = object_mesh(&text, k);
            six_volume(&vertices, &triangles) / 6.0
        })
        .collect();
    volumes.sort_by(f64::total_cmp);
    assert!(
        (volumes[0] - 6.0).abs() < 1e-6 && (volumes[1] - 48.0).abs() < 1e-6,
        "{volumes:?}"
    );
}

/// A part placed twice in two colours writes two objects, each meshed where its instance
/// places it and coloured as that instance shows it: the second instance's
/// colour over the part's.
#[test]
fn a_part_placed_twice_writes_two_objects_each_where_and_as_placed() {
    use ogeom_math::{Transform, Vector};
    let (mut document, solid) = box_document();
    let part = document.roots()[0];
    document.set_colour(&solid, RED);
    let assembly = document.add_assembly("pair");
    for x in [0.0, 10.0] {
        document
            .add_instance(
                assembly,
                part,
                Transform::translation(Vector::new(x, 0.0, 0.0)),
                None,
            )
            .unwrap();
    }
    document.set_instance_colour(assembly, 1, BLUE).unwrap();
    let bytes = ogeom_io::write_3mf_document(&document, Deflection::default(), T).unwrap();
    check_core_rules(&bytes);
    let text = model_text(&bytes);
    let bases: Vec<&str> = tags(&text, "base")
        .iter()
        .map(|b| attribute(b, "displaycolor").unwrap())
        .collect();
    let objects = tags(&text, "object");
    assert_eq!(objects.len(), 2, "{text}");
    for (k, (x, colour)) in [(0.0, "#FF0000"), (10.0, "#0000FF")]
        .into_iter()
        .enumerate()
    {
        let pindex: usize = attribute(objects[k], "pindex").unwrap().parse().unwrap();
        assert_eq!(bases[pindex], colour, "object {k}");
        let (vertices, _) = object_mesh(&text, k);
        let (lo, hi) = vertices.iter().fold((f64::MAX, f64::MIN), |(lo, hi), p| {
            (lo.min(p.x), hi.max(p.x))
        });
        assert!(
            (lo - x).abs() < 1e-9 && (hi - x - 1.0).abs() < 1e-9,
            "object {k}: {lo}..{hi}"
        );
    }
}

/// The three placements of a part placed three times: moved along x,
/// moved further, and turned a quarter about z and moved along y.
fn three_placements() -> [ogeom_math::Transform; 3] {
    use ogeom_math::{Axis, Direction, Transform, Vector};
    let quarter = Transform::rotation(
        Axis::new(Point::ORIGIN, Direction::Z),
        std::f64::consts::FRAC_PI_2,
    );
    [
        Transform::translation(Vector::new(5.0, 0.0, 0.0)),
        Transform::translation(Vector::new(15.0, 0.0, 0.0)),
        Transform::translation(Vector::new(0.0, 20.0, 0.0)) * quarter,
    ]
}

/// The box `[0, 1] x [0, 2] x [0, 3]` carried by `t`, as the corners of
/// its bounding box.
fn placed_box(t: &ogeom_math::Transform) -> ([f64; 3], [f64; 3]) {
    let mut lo = [f64::MAX; 3];
    let mut hi = [f64::MIN; 3];
    for k in 0..8 {
        let corner = Point::new(
            f64::from(k & 1),
            2.0 * f64::from(k >> 1 & 1),
            3.0 * f64::from(k >> 2 & 1),
        );
        let p = t.apply(corner);
        for (axis, c) in [p.x, p.y, p.z].into_iter().enumerate() {
            lo[axis] = lo[axis].min(c);
            hi[axis] = hi[axis].max(c);
        }
    }
    (lo, hi)
}

/// The twelve numbers of an item's transform, a point carried as a row
/// vector: the image of each axis, then the translation.
fn item_transform(item: &str) -> [f64; 12] {
    let numbers: Vec<f64> = attribute(item, "transform")
        .map_or("1 0 0 0 1 0 0 0 1 0 0 0", |t| t)
        .split_whitespace()
        .map(|n| n.parse().unwrap())
        .collect();
    numbers.try_into().unwrap()
}

/// A red part placed three times, moved and turned, writes one object and
/// three build items: the object's mesh lies where the first instance
/// places the part, and each item carries it to where its instance does,
/// as the placements themselves carry the box.
#[test]
fn a_part_placed_three_times_writes_one_object_and_three_items() {
    let (mut document, solid) = box_document();
    let part = document.roots()[0];
    document.set_colour(&solid, RED);
    let assembly = document.add_assembly("plate");
    for t in three_placements() {
        document.add_instance(assembly, part, t, None).unwrap();
    }
    let bytes = ogeom_io::write_3mf_document(&document, Deflection::default(), T).unwrap();
    check_core_rules(&bytes);
    let text = model_text(&bytes);
    assert_eq!(tags(&text, "object").len(), 1, "{text}");
    let items = tags(&text, "item");
    assert_eq!(items.len(), 3, "{text}");
    assert_eq!(
        item_transform(items[0]),
        [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0]
    );
    let (vertices, _) = object_mesh(&text, 0);
    for (item, placement) in items.iter().zip(three_placements()) {
        let m = item_transform(item);
        let mut lo = [f64::MAX; 3];
        let mut hi = [f64::MIN; 3];
        for v in &vertices {
            let p = [
                v.x * m[0] + v.y * m[3] + v.z * m[6] + m[9],
                v.x * m[1] + v.y * m[4] + v.z * m[7] + m[10],
                v.x * m[2] + v.y * m[5] + v.z * m[8] + m[11],
            ];
            for axis in 0..3 {
                lo[axis] = lo[axis].min(p[axis]);
                hi[axis] = hi[axis].max(p[axis]);
            }
        }
        let (want_lo, want_hi) = placed_box(&placement);
        for axis in 0..3 {
            assert!((lo[axis] - want_lo[axis]).abs() < 1e-9, "{item}: {lo:?}");
            assert!((hi[axis] - want_hi[axis]).abs() < 1e-9, "{item}: {hi:?}");
        }
    }
}

/// Read back, the plate of three is one part, rebuilt once, placed three
/// times under one assembly: each occurrence where its placement puts the
/// box, with the box's volume and the part's colour.
#[cfg(feature = "threemf-document")]
#[test]
fn a_part_placed_three_times_reads_back_as_one_part_placed_three_times() {
    let (mut document, solid) = box_document();
    let part = document.roots()[0];
    document.set_colour(&solid, RED);
    let assembly = document.add_assembly("plate");
    for t in three_placements() {
        document.add_instance(assembly, part, t, None).unwrap();
    }
    let bytes = ogeom_io::write_3mf_document(&document, Deflection::default(), T).unwrap();
    let read = ogeom_io::read_3mf_document(&bytes, T).unwrap();
    assert_eq!(read.solids.len(), 1, "rebuilt once");
    let back = &read.document;
    let roots = back.roots();
    assert_eq!(roots.len(), 1);
    let occurrences = back.occurrences_of(roots[0]).unwrap();
    assert_eq!(occurrences.len(), 3);
    let mut seen: Vec<([f64; 3], [f64; 3])> = Vec::new();
    for occurrence in &occurrences {
        assert_eq!(occurrence.part, occurrences[0].part);
        let volume = ogeom_algo::volume_properties(
            back.model(),
            &occurrence.shape,
            Deflection::default(),
            T,
        )
        .unwrap()
        .mass;
        assert!((volume - 6.0).abs() < 1e-9, "{volume}");
        let colour = back
            .resolved_occurrence_colour(occurrence, &occurrence.shape)
            .unwrap();
        assert!((colour.r - 1.0).abs() < 1e-9 && colour.g.abs() < 1e-9);
        let mesh =
            ogeom_mesh::triangulate(back.model(), &occurrence.shape, Deflection::default(), T)
                .unwrap();
        let mut lo = [f64::MAX; 3];
        let mut hi = [f64::MIN; 3];
        for p in &mesh.positions {
            for (axis, c) in [p.x, p.y, p.z].into_iter().enumerate() {
                lo[axis] = lo[axis].min(c);
                hi[axis] = hi[axis].max(c);
            }
        }
        seen.push((lo, hi));
    }
    for placement in three_placements() {
        let (want_lo, want_hi) = placed_box(&placement);
        assert!(
            seen.iter().any(|(lo, hi)| (0..3)
                .all(|a| (lo[a] - want_lo[a]).abs() < 1e-9 && (hi[a] - want_hi[a]).abs() < 1e-9)),
            "{want_lo:?}..{want_hi:?} in {seen:?}"
        );
    }
}

/// A box with no colour but its top blue reads back as it was: the part
/// with no colour, the top blue, and the other five faces with none. The
/// object's default the format asks for is written as a base material
/// the reader knows stands for no colour.
#[cfg(feature = "threemf-document")]
#[test]
fn a_part_with_no_colour_but_a_face_reads_back_with_none() {
    let (mut document, solid) = box_document();
    let top = face_where(document.model(), &solid, |c| (c.z - 3.0).abs() < 1e-9);
    document.set_colour(&top, BLUE);
    let bytes = ogeom_io::write_3mf_document(&document, Deflection::default(), T).unwrap();
    check_core_rules(&bytes);
    let import = ogeom_io::read_3mf_document(&bytes, T).unwrap();
    assert!(import.warnings.is_empty(), "{:?}", import.warnings);
    let read = &import.document;
    let part = read.roots()[0];
    let model = read.model();
    let faces = ogeom_topo::explore_unique(model, &import.solids[0], ShapeType::Face).unwrap();
    assert_eq!(faces.len(), 6);
    for face in &faces {
        let c = centre(model, face);
        let want = ((c.z - 3.0).abs() < 1e-6).then_some(BLUE);
        assert_eq!(read.resolved_colour(part, face), want, "face at {c:?}");
    }
}

/// A box coloured #CCCCCC as a whole, the grey the writer gives triangles
/// of no colour: the part reads back that grey, every face through it.
#[cfg(feature = "threemf-document")]
#[test]
fn a_part_of_the_default_grey_keeps_it() {
    let grey = Colour::rgb(0.8, 0.8, 0.8);
    let (mut document, solid) = box_document();
    document.set_colour(&solid, grey);
    let bytes = ogeom_io::write_3mf_document(&document, Deflection::default(), T).unwrap();
    check_core_rules(&bytes);
    let import = ogeom_io::read_3mf_document(&bytes, T).unwrap();
    assert!(import.warnings.is_empty(), "{:?}", import.warnings);
    let read = &import.document;
    let part = read.roots()[0];
    let model = read.model();
    for face in &ogeom_topo::explore_unique(model, &import.solids[0], ShapeType::Face).unwrap() {
        assert_eq!(read.resolved_colour(part, face), Some(grey));
    }
    // Read as meshes, the part's corners all agree: its colours are held
    // one to a triangle or a vertex, not three to a triangle.
    let meshes = ogeom_io::read_3mf(&bytes, T).unwrap();
    for object in &meshes.objects {
        assert!(
            !matches!(object.colours, Some(ogeom_io::MeshColours::PerCorner(_))),
            "the grey part is held corner by corner"
        );
    }
}

/// A box with no colour, its top coloured #CCCCCC, the grey the writer
/// gives triangles of no colour: the top reads back that grey, and the
/// other faces with none.
#[cfg(feature = "threemf-document")]
#[test]
fn a_face_of_the_default_grey_on_an_uncoloured_part_keeps_it() {
    let grey = Colour::rgb(0.8, 0.8, 0.8);
    let (mut document, solid) = box_document();
    let top = face_where(document.model(), &solid, |c| (c.z - 3.0).abs() < 1e-9);
    document.set_colour(&top, grey);
    let bytes = ogeom_io::write_3mf_document(&document, Deflection::default(), T).unwrap();
    check_core_rules(&bytes);
    let import = ogeom_io::read_3mf_document(&bytes, T).unwrap();
    assert!(import.warnings.is_empty(), "{:?}", import.warnings);
    let read = &import.document;
    let part = read.roots()[0];
    let model = read.model();
    for face in &ogeom_topo::explore_unique(model, &import.solids[0], ShapeType::Face).unwrap() {
        let c = centre(model, face);
        let want = ((c.z - 3.0).abs() < 1e-6).then_some(grey);
        assert_eq!(read.resolved_colour(part, face), want, "face at {c:?}");
    }
}

/// A part of a box, a free edge and a lone vertex: the box is written,
/// and the edge and the vertex are each named as left out.
#[test]
fn what_holds_no_triangles_is_named_as_left_out() {
    let mut model = Model::new();
    let solid = ogeom_algo::make_box(&mut model, Frame::WORLD, (1.0, 2.0, 3.0), T)
        .unwrap()
        .shape;
    let line =
        ogeom_geom::LineCurve::segment(Point::new(5.0, 0.0, 0.0), Point::new(6.0, 0.0, 0.0), T)
            .unwrap();
    let edge = ogeom_algo::make_edge(&mut model, line.into(), (0.0, 1.0), T)
        .unwrap()
        .shape;
    let vertex = ogeom_algo::make_vertex(&mut model, Point::new(9.0, 0.0, 0.0)).shape;
    let all = ogeom_algo::make_compound(&mut model, &[solid, edge, vertex])
        .unwrap()
        .shape;
    let mut document = Document::over(model);
    document.add_part("part", all);
    let written =
        ogeom_io::write_3mf_document_reported(&document, Deflection::default(), T).unwrap();
    check_core_rules(&written.bytes);
    assert_eq!(tags(&model_text(&written.bytes), "object").len(), 1);
    let said = |what: &str| written.warnings.iter().filter(|w| w.contains(what)).count();
    assert_eq!(said("1 edge(s) bound no face"), 1, "{:?}", written.warnings);
    assert_eq!(
        said("1 vertex(es) lie on no edge"),
        1,
        "{:?}",
        written.warnings
    );
    assert_eq!(written.warnings.len(), 2, "{:?}", written.warnings);
}

/// A part holding a box and a sheet beside it writes both: the box as a
/// model object, and the sheet as a surface object of its two triangles,
/// which reads back as a shell.
#[test]
fn a_sheet_beside_a_solid_is_written_as_a_surface() {
    let mut model = Model::new();
    let solid = ogeom_algo::make_box(&mut model, Frame::WORLD, (1.0, 2.0, 3.0), T)
        .unwrap()
        .shape;
    let other = ogeom_algo::make_box(&mut model, Frame::WORLD, (1.0, 1.0, 1.0), T)
        .unwrap()
        .shape;
    let sheet = ogeom_topo::explore_unique(&model, &other, ShapeType::Face).unwrap()[0].clone();
    let sheet = ogeom_algo::transformed(
        &mut model,
        &sheet,
        ogeom_math::Transform::translation(ogeom_math::Vector::new(5.0, 0.0, 0.0)),
    )
    .unwrap()
    .shape;
    let both = ogeom_algo::make_compound(&mut model, &[solid, sheet])
        .unwrap()
        .shape;
    let mut document = Document::over(model);
    document.add_part("part", both);
    let bytes = ogeom_io::write_3mf_document(&document, Deflection::default(), T).unwrap();
    check_core_rules(&bytes);
    let text = model_text(&bytes);
    let objects = tags(&text, "object");
    assert_eq!(objects.len(), 2, "{text}");
    assert_eq!(attribute(objects[0], "type"), Some("model"));
    assert_eq!(attribute(objects[1], "type"), Some("surface"));
    assert_eq!(attribute(objects[1], "name"), Some("part/faces"));
    let (vertices, triangles) = object_mesh(&text, 1);
    assert_eq!(triangles.len(), 2);
    assert!(vertices.iter().all(|p| p.x >= 5.0 - 1e-9));
    #[cfg(feature = "threemf-document")]
    {
        let import = ogeom_io::read_3mf_document(&bytes, T).unwrap();
        assert_eq!(import.solids.len(), 1, "{:?}", import.dropped);
        assert_eq!(import.shells.len(), 1, "{:?}", import.dropped);
    }
}

/// A solid whose one face is the whole of a plane window 1e-200 across:
/// each occurrence meshes to no triangles and is left out by name.
#[cfg(feature = "threemf-document")]
#[test]
fn a_solid_meshing_to_nothing_is_named_as_left_out() {
    use ogeom_geom::{PlaneSurface, SurfaceGeometry};
    use ogeom_math::Plane;
    let mut model = Model::new();
    let surface = model.geometry_mut().add_surface(SurfaceGeometry::Plane(
        PlaneSurface::over(Plane::new(Frame::WORLD), (0.0, 1e-200), (0.0, 1e-200)).unwrap(),
    ));
    let face = model
        .add_face(
            ogeom_topo::FaceData::natural(surface, ogeom_topo::Location::identity()),
            &[],
        )
        .unwrap();
    let shell = model.add_shell(&[face]).unwrap();
    let solid = model.add_solid(&[shell]).unwrap();
    let mut document = Document::over(model);
    let part = document.add_part("part", solid);
    let pair = document.add_assembly("pair");
    for name in ["first", "second"] {
        document
            .add_instance(
                pair,
                part,
                ogeom_math::Transform::IDENTITY,
                Some(name.into()),
            )
            .unwrap();
    }
    let export =
        ogeom_io::write_3mf_document_reported(&document, Deflection::default(), T).unwrap();
    assert_eq!(
        export.warnings,
        [
            "pair/first: the solid meshes to no triangles and is left out",
            "pair/second: the solid meshes to no triangles and is left out",
        ]
    );
}
