//! Meshes written as a 3MF package with placements and metadata keep the
//! core specification's rules.
#![allow(clippy::unwrap_used, reason = "test code")]

use ogeom_io::ThreeMfVolume;
use ogeom_io::threemf::{Object, ObjectRole, write_3mf, write_3mf_with_metadata};
use ogeom_math::{GeneralTransform, Matrix3, Point, Vector};
use ogeom_topo::Triangulation;

use super::threemf_document::check_core_rules;

/// A tetrahedron wound outward.
fn tetrahedron() -> Triangulation {
    let mut mesh = Triangulation::new();
    mesh.positions = vec![
        Point::new(0.0, 0.0, 0.0),
        Point::new(1.0, 0.0, 0.0),
        Point::new(0.0, 1.0, 0.0),
        Point::new(0.0, 0.0, 1.0),
    ];
    mesh.triangles = vec![[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]];
    mesh
}

/// Packages of one mesh placed once, placed three times (turned,
/// mirrored, scaled and sheared), and beside another, with and without
/// metadata, all keep the core rules: items name objects, transforms are
/// twelve finite numbers spanning space, metadata names are listed and
/// unique.
#[test]
fn placed_meshes_and_metadata_keep_the_core_rules() {
    let mesh = tetrahedron();
    let placements = vec![
        GeneralTransform::new(
            Matrix3::new([[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]]),
            Vector::new(3.0, 0.0, 0.0),
        ),
        GeneralTransform::new(
            Matrix3::new([[-1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]),
            Vector::new(0.0, 3.0, 0.0),
        ),
        GeneralTransform::new(
            Matrix3::new([[2.0, 0.5, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 0.25]]),
            Vector::new(1e-3, -7.5, 1e6),
        ),
    ];
    check_core_rules(&write_3mf(&[Object::new(&mesh)]).unwrap());
    let placed = Object {
        placements,
        ..Object::new(&mesh)
    };
    check_core_rules(&write_3mf(std::slice::from_ref(&placed)).unwrap());
    let both = [placed, Object::new(&mesh)];
    check_core_rules(&write_3mf(&both).unwrap());
    let metadata = [
        ("Title", "A <plate> & its \"parts\""),
        ("Designer", "someone"),
        ("Description", ""),
        ("CreationDate", "2026-12-16"),
        ("Application", "ogeom"),
    ];
    check_core_rules(&write_3mf_with_metadata(&both, &metadata).unwrap());
}

/// Base materials named per object and per volume keep the core rules:
/// every base has a name and a display colour, and every `pindex` and
/// `p1` falls in its group.
#[test]
fn material_names_keep_the_core_rules() {
    let mesh = tetrahedron();
    let mut pair = tetrahedron();
    pair.positions.extend(
        mesh.positions
            .iter()
            .map(|p| *p + Vector::new(3.0, 0.0, 0.0)),
    );
    pair.triangles
        .extend(mesh.triangles.iter().map(|t| t.map(|v| v + 4)));
    let volume = |triangles: std::ops::Range<usize>, material: Option<&str>| ThreeMfVolume {
        name: None,
        role: ObjectRole::Model,
        material: material.map(str::to_owned),
        triangles,
    };
    let mut colours = vec![[0.0, 0.0, 1.0, 1.0]; 4];
    colours.extend([[0.0, 1.0, 0.0, 1.0]; 4]);
    let objects = [
        Object {
            colour: Some([1.0, 0.0, 0.0, 1.0]),
            material: Some("PLA \"Red\" & co".into()),
            ..Object::new(&mesh)
        },
        Object {
            colour: Some([1.0, 1.0, 1.0, 1.0]),
            material: Some("PLA White".into()),
            volumes: vec![volume(0..4, None), volume(4..8, Some("TPU"))],
            ..Object::new(&pair)
        },
        Object {
            colours: Some(colours),
            volumes: vec![
                volume(0..4, Some("PETG Blue")),
                volume(4..8, Some("PETG Green")),
            ],
            ..Object::new(&pair)
        },
    ];
    check_core_rules(&write_3mf(&objects).unwrap());
}
