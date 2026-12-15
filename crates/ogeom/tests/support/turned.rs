//! How many triangles of a face's mesh face against the face, by the exact
//! sign of each triangle's corners against the face's normal at its middle
//! in the chart: an oracle read from the mesh's own positions and
//! parameters and the face's surface, apart from the mesher's code.

use ogeom::core::{Exact, Predicates as _, Sign, Tolerances};
use ogeom::geom::Surface as _;
use ogeom::math::Point;
use ogeom::topo::{MeshFinding, Model, Orientation, Shape, Triangulation};

/// The triangles of `mesh`, drawn for `face`, that face against it.
pub fn against(model: &Model, face: &Shape, mesh: &Triangulation, tol: Tolerances) -> usize {
    let data = model.node(face).unwrap().data().as_face().unwrap();
    let surface = model.geometry().surface(data.surface).unwrap();
    let placement = face.transform(model.datums()).unwrap();
    let side = if face.orientation() == Orientation::Reversed {
        -1.0
    } else {
        1.0
    };
    let p = |q: Point| [q.x, q.y, q.z];
    (0..mesh.triangles.len())
        .filter(|&i| {
            let [a, b, c] = mesh.triangles[i].map(|k| mesh.positions[k as usize]);
            let uv = mesh.triangle_parameters(i).unwrap();
            let (u, v) = (
                (uv[0].0 + uv[1].0 + uv[2].0) / 3.0,
                (uv[0].1 + uv[1].1 + uv[2].1) / 3.0,
            );
            surface.normal_at(u, v, tol).is_ok_and(|n| {
                let above = a + placement.apply_vector(n.vector()) * side;
                // Positive where `above` sees the corners turn clockwise.
                Exact::orient3d(p(a), p(b), p(c), p(above)) == Sign::Positive
            })
        })
        .count()
}

/// How many triangles `mesh` names as facing against its face.
pub fn named(mesh: &Triangulation) -> usize {
    mesh.findings
        .iter()
        .map(|f| match f {
            MeshFinding::TurnedAgainst { triangles, .. } => *triangles,
            _ => 0,
        })
        .sum()
}
