//! Two torus faces sharing an edge, whose vertices stand off them within
//! their widened tolerances. At a chord of 0.5 the point each edge takes
//! in beside a loose vertex folds a face's outline there, and a triangle
//! beside the vertex turns against its face on the face's last pass. The
//! faces round such a vertex are then drawn without those points.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom::core::Tolerances;
use ogeom::math::Point;
use ogeom::mesh::{Deflection, FaceMeshCache};
use ogeom::topo::{Filter, Model, Shape, ShapeType, Triangulation, explore};

const T: Tolerances = Tolerances::millimetres();

/// The two faces, and a compound holding both.
fn folding() -> (Model, Shape, Vec<Shape>) {
    let path = format!(
        "{}/../../tests/corpus/torus_faces_folding_beside_loose_vertices.ogeom",
        env!("CARGO_MANIFEST_DIR")
    );
    let (mut model, roots) =
        ogeom::io::native::read(&std::fs::read_to_string(path).unwrap()).unwrap();
    let both = ogeom::algo::make_compound(&mut model, &roots)
        .unwrap()
        .shape;
    (model, both, roots)
}

fn chord() -> Deflection {
    Deflection::with_chord(0.5).unwrap()
}

/// The sides used by one triangle only, across all the meshes with their
/// points matched to the bit: the outline the meshes leave open.
fn open_sides(meshes: &[&Triangulation]) -> Vec<(Point, Point)> {
    let key = |p: &Point| (p.x.to_bits(), p.y.to_bits(), p.z.to_bits());
    let mut uses: ogeom::core::FastMap<_, (usize, Point, Point)> = ogeom::core::FastMap::default();
    for mesh in meshes {
        for t in &mesh.triangles {
            for k in 0..3 {
                let (a, b) = (
                    mesh.positions[t[k] as usize],
                    mesh.positions[t[(k + 1) % 3] as usize],
                );
                let (ka, kb) = (key(&a), key(&b));
                uses.entry((ka.min(kb), ka.max(kb))).or_insert((0, a, b)).0 += 1;
            }
        }
    }
    uses.into_values()
        .filter(|(n, ..)| *n == 1)
        .map(|(_, a, b)| (a, b))
        .collect()
}

/// How far `p` lies from the polyline `line`.
fn off_polyline(p: Point, line: &[Point]) -> f64 {
    line.windows(2)
        .map(|w| {
            let (a, b) = (w[0], w[1]);
            let ab = b - a;
            let t = ((p - a).dot(ab) / ab.dot(ab)).clamp(0.0, 1.0);
            p.distance(a + ab * t)
        })
        .fold(f64::INFINITY, f64::min)
}

/// A polyline within a hundred-thousandth of an edge's curve.
fn fine_polyline(model: &Model, edge: &Shape) -> Vec<Point> {
    let fine = Deflection::with_chord(1e-5).unwrap();
    ogeom::mesh::polyline_of_edge(model, edge, fine, T).unwrap()
}

/// The triangles of `mesh` wound against the surface's normals at their
/// corners.
fn wound_against(mesh: &Triangulation) -> usize {
    assert_eq!(mesh.corner_normals.len(), mesh.triangles.len());
    mesh.triangles
        .iter()
        .zip(&mesh.corner_normals)
        .filter(|(t, normals)| {
            let [a, b, c] = t.map(|i| mesh.positions[i as usize]);
            let n = (b - a).cross(c - a);
            n.dot(normals[0] + normals[1] + normals[2]) <= 0.0
        })
        .count()
}

#[test]
fn faces_folding_beside_a_loose_vertex_are_drawn_without_its_steps() {
    let (model, both, faces) = folding();
    let d = chord();

    // The chords alone keep every step, and a face folds there.
    let chords = ogeom::mesh::edge_chords_for(&model, &both, d, T).unwrap();
    let refused = faces
        .iter()
        .filter(|face| {
            ogeom::mesh::triangulate_face_with(&model, face, d, &chords, T)
                .is_err_and(|e| e.to_string().contains("turn against its surface"))
        })
        .count();
    assert!(refused > 0, "no face folds with its steps kept");

    // The welded mesh draws every face, and each face drawn alone to the
    // agreement is the same mesh.
    let welded = ogeom::mesh::triangulate_with_faces(&model, &both, d, None, T).unwrap();
    let agreement = ogeom::mesh::edge_agreement_for(&model, &both, d, T).unwrap();
    let mut alone = Vec::new();
    for (face, mesh) in &welded.faces {
        let drawn = ogeom::mesh::triangulate_face_agreed(&model, face, d, &agreement, T).unwrap();
        assert_eq!(mesh.as_ref().unwrap(), &drawn);
        let from_welded =
            ogeom::mesh::triangulate_face_agreed(&model, face, d, &welded.agreement, T).unwrap();
        assert_eq!(drawn, from_welded);
        alone.push(drawn);
    }

    // The two faces meet along the edges they share: no side either
    // leaves open runs along one. A side counts as along a shared edge
    // when both its ends lie on the edge's curve, within the fine
    // polyline's chord.
    let mut uses: ogeom::core::FastMap<_, (usize, Shape)> = ogeom::core::FastMap::default();
    for face in &faces {
        for edge in explore(&model, face, Filter::OfType(ShapeType::Edge)).unwrap() {
            uses.entry(edge.node()).or_insert((0, edge.clone())).0 += 1;
        }
    }
    let inside: Vec<Vec<Point>> = uses
        .values()
        .filter(|(n, _)| *n == 2)
        .map(|(_, e)| fine_polyline(&model, e))
        .collect();
    let along = |meshes: &[&Triangulation]| -> usize {
        open_sides(meshes)
            .into_iter()
            .filter(|&(a, b)| {
                inside
                    .iter()
                    .any(|line| off_polyline(a, line) <= 2e-5 && off_polyline(b, line) <= 2e-5)
            })
            .count()
    };
    assert!(!inside.is_empty(), "the faces share no edge");
    assert_eq!(
        along(&alone.iter().collect::<Vec<_>>()),
        0,
        "a shared edge left open"
    );
    // The check sees a crack: one of the second face's points on a shared
    // edge moved a thousandth off it opens the sides beside it.
    let mut cracked = alone[1].clone();
    let on_edge = (0..cracked.positions.len())
        .find(|&i| {
            let p = cracked.positions[i];
            inside.iter().any(|line| off_polyline(p, line) <= 2e-5)
        })
        .unwrap();
    cracked.positions[on_edge] = cracked.positions[on_edge] + cracked.normals[on_edge] * 1e-3;
    assert!(
        along(&[&alone[0], &cracked]) > 0,
        "a crack the check misses"
    );

    // No triangle faces into the surface it stands for.
    for mesh in &alone {
        assert_eq!(wound_against(mesh), 0, "triangles wound against their face");
    }

    // Kept meshes answer as fresh ones, the steps dropped as before.
    let kept = FaceMeshCache::new();
    for _ in 0..2 {
        let again = ogeom::mesh::triangulate_with_faces(&model, &both, d, Some(&kept), T).unwrap();
        assert_eq!(again.mesh, welded.mesh);
        for ((_, a), (_, b)) in again.faces.iter().zip(&welded.faces) {
            assert_eq!(a.as_ref().unwrap(), b.as_ref().unwrap());
        }
    }
}
