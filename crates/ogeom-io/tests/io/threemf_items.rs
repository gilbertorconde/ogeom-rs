//! Meshes written as a 3MF package with placements and metadata keep the
//! core specification's rules.
#![allow(clippy::unwrap_used, reason = "test code")]

use ogeom_io::threemf::{Object, write_3mf, write_3mf_with_metadata};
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
