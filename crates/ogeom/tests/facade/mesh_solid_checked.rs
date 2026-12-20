//! A mesh converted back to a solid comes back passing `check`, or is
//! refused by name: a seam shorter than the scatter its curved face is
//! fitted to, and a mesh passing through itself.
#![allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]

use ogeom::algo::{MeshSolidOptions, check, solid_from_mesh, volume_properties};
use ogeom::core::{OgeomError, Tolerances};
use ogeom::math::Point;
use ogeom::mesh::Deflection;
use ogeom::topo::{Model, ShapeType, Triangulation};

const T: Tolerances = Tolerances::millimetres();

/// A plate `THICK` thick along `y` whose outline in `(x, z)` is a 2 by 1
/// rectangle with its far top corner rounded, radius 0.3, in five
/// fifteen-degree steps from the side up to 75 degrees. From there one
/// step, a kink, runs to the top 0.06 short of where the arc would have
/// met it: its corners on the top stand 0.006 off the arc's cylinder, and
/// the kink's edge with the top is as long as the plate is thick.
fn kinked_plate() -> Triangulation {
    const THICK: f64 = 2.17e-3;
    let (radius, short) = (0.3, 0.0603);
    let (cx, cz) = (2.0 - radius, 1.0 - radius);
    let mut outline = vec![(0.0, 0.0), (2.0, 0.0)];
    for k in 0..=5 {
        let a = f64::from(k * 15).to_radians();
        outline.push((cx + radius * a.cos(), cz + radius * a.sin()));
    }
    outline.push((cx - short, 1.0));
    outline.push((0.0, 1.0));
    let n = u32::try_from(outline.len()).unwrap();
    let mut mesh = Triangulation::new();
    for y in [0.0, THICK] {
        for &(x, z) in &outline {
            mesh.positions.push(Point::new(x, y, z));
        }
    }
    let (mx, mz) = outline
        .iter()
        .fold((0.0, 0.0), |(sx, sz), &(x, z)| (sx + x, sz + z));
    let count = f64::from(n);
    mesh.positions.push(Point::new(mx / count, 0.0, mz / count));
    mesh.positions
        .push(Point::new(mx / count, THICK, mz / count));
    let (bottom, top) = (2 * n, 2 * n + 1);
    for i in 0..n {
        let j = (i + 1) % n;
        mesh.triangles.push([bottom, j, i]);
        mesh.triangles.push([top, n + i, n + j]);
        mesh.triangles.push([i, j, n + j]);
        mesh.triangles.push([i, n + j, n + i]);
    }
    mesh
}

/// The kink, two triangles flat to each other, is given to the fillet's
/// cylinder, which then meets the top along the kink's edge there: a
/// ruling of the cylinder, 0.006 below the top, whose image on the top
/// stands that far off an edge 0.00217 long. `check` reports the edge
/// suspect. The kink is given back, a face of its own, and the cylinder
/// stays.
#[test]
fn a_kink_beside_a_thin_fillet_keeps_its_pcurves_on_their_edges() {
    let mesh = kinked_plate();
    let mut model = Model::new();
    let options = MeshSolidOptions {
        coplanar_distance: Some(4e-4),
        ..MeshSolidOptions::default()
    };
    let solid = solid_from_mesh(&mut model, &mesh, &options, T).unwrap();
    let found = check(&model, &solid.shape, T).unwrap();
    assert!(found.is_valid(), "{:?}", found.problems);
    assert_eq!(
        (solid.report.curved_faces, solid.report.curved_faceted),
        (1, 0)
    );
}

/// A unit box with its top fanned to a point at height `z` over the centre.
fn indented_box(z: f64) -> Triangulation {
    let mut mesh = Triangulation::new();
    for (x, y, z) in [
        (0.0, 0.0, 0.0),
        (1.0, 0.0, 0.0),
        (1.0, 1.0, 0.0),
        (0.0, 1.0, 0.0),
        (0.0, 0.0, 1.0),
        (1.0, 0.0, 1.0),
        (1.0, 1.0, 1.0),
        (0.0, 1.0, 1.0),
        (0.5, 0.5, z),
    ] {
        mesh.positions.push(Point::new(x, y, z));
    }
    mesh.triangles.extend([
        [0, 2, 1],
        [0, 3, 2],
        [0, 1, 5],
        [0, 5, 4],
        [1, 2, 6],
        [1, 6, 5],
        [2, 3, 7],
        [2, 7, 6],
        [3, 0, 4],
        [3, 4, 7],
        [4, 5, 8],
        [5, 6, 8],
        [6, 7, 8],
        [7, 4, 8],
    ]);
    mesh
}

/// The fan cuts the bottom in the square [1/3, 2/3] on each axis.
#[test]
fn a_mesh_passing_through_itself_is_refused_where_it_crosses() {
    let mesh = indented_box(-0.5);
    let mut model = Model::new();
    let refused = solid_from_mesh(&mut model, &mesh, &MeshSolidOptions::default(), T)
        .expect_err("a mesh passing through itself bounds no solid");
    let text = refused.to_string();
    assert!(
        text.contains("the mesh passes through itself at (") && text.contains(", 0.000000)"),
        "{text}"
    );
}

fn faceted_volume(mesh: &Triangulation, options: &MeshSolidOptions) -> f64 {
    let mut model = Model::new();
    let out = solid_from_mesh(&mut model, mesh, options, T).unwrap();
    assert!(out.closed);
    let diagnosis = check(&model, &out.shape, T).unwrap();
    assert!(diagnosis.is_valid(), "{diagnosis}");
    volume_properties(&model, &out.shape, Deflection::default(), T)
        .unwrap()
        .mass
}

fn refused_crossing(mesh: &Triangulation, options: &MeshSolidOptions) {
    let error = solid_from_mesh(&mut Model::new(), mesh, options, T)
        .expect_err("crossing facets cannot bound a solid");
    assert!(matches!(error, OgeomError::Construction(_)), "{error}");
    assert!(
        error.to_string().contains("mesh passes through itself"),
        "{error}"
    );
}

#[test]
fn a_faceted_dent_may_approach_the_bottom_but_not_pierce_it() {
    for merge_coplanar in [true, false] {
        let options = MeshSolidOptions {
            recognize: false,
            merge_coplanar,
            ..MeshSolidOptions::default()
        };
        let gap = 1e-4;
        let volume = faceted_volume(&indented_box(gap), &options);
        // Unit cube less a square pyramid. Only roundoff on planar faces.
        assert!(
            (volume - (1.0 - (1.0 - gap) / 3.0)).abs() < 1e-12,
            "{volume}"
        );

        let mut open = indented_box(-0.5);
        open.triangles.pop();
        let mut model = Model::new();
        let shell = solid_from_mesh(&mut model, &open, &options, T).unwrap();
        assert!(!shell.closed);
        assert_eq!(shell.report.edges_used_once, 3);
        assert_eq!(model.kind_of(&shell.shape).unwrap(), ShapeType::Shell);

        refused_crossing(&indented_box(-0.5), &options);
    }
}

/// Two unit coordinate tetrahedra. Their boxes overlap, but the first
/// ends at x + y + z = 1 and the second starts at x + y + z = 3d.
#[test]
fn separate_faceted_shells_must_not_cross_one_another() {
    let pair = |d: f64| {
        let mut mesh = Triangulation::new();
        for (i, s) in [(0, 0.0), (4, d)] {
            mesh.positions.extend([
                Point::new(s, s, s),
                Point::new(s + 1.0, s, s),
                Point::new(s, s + 1.0, s),
                Point::new(s, s, s + 1.0),
            ]);
            for t in [[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]] {
                mesh.triangles.push(t.map(|v| i + v));
            }
        }
        mesh
    };
    let options = MeshSolidOptions {
        recognize: false,
        ..MeshSolidOptions::default()
    };
    let volume = faceted_volume(&pair(0.3334), &options);
    // Twice 1/6, to roundoff on the eight planes.
    assert!((volume - 1.0 / 3.0).abs() < 1e-12, "{volume}");
    refused_crossing(&pair(0.25), &options);
}
