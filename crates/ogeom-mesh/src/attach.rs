//! Storing a tessellation back onto the model.
//!
//! [`triangulate`](crate::triangulate::triangulate) computes a mesh and hands it to the
//! caller. This puts one on the shape itself, as a representation alongside the
//! exact geometry (`docs/DATA_MODEL.md` §6): a polyline on each edge, a
//! triangulation on each face.
//!
//! # Why cache at all
//!
//! A viewer redraws at sixty frames a second and cannot re-solve a NURBS patch
//! each time. Data exchange writes the mesh, not the surface. Both want the
//! same answer every time they ask, which a cache guarantees and recomputation
//! does not: two calls with the same deflection can differ in their last bits,
//! and a display that flickers along a shared edge is the visible result.
//!
//! # Why the polyline keeps its parameters
//!
//! An edge's cached polyline and the boundary of a face's cached triangulation
//! have to be the same points, or the stored form has gaps where the exact
//! geometry has none. They agree because both come from the edge's 3D curve at
//! one set of parameters, so the parameters are stored, not just the points.

use ogeom_core::{OgeomResult, Tolerances, ogeom_bail};
use ogeom_topo::{
    EdgeRepr, Filter, Model, NodeData, Shape, ShapeType, Triangulation, explore_unique,
};

use crate::discretize::{Deflection, Polyline};

/// What a tessellation pass produced.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Tessellated {
    /// How many faces received a triangulation.
    pub faces: usize,
    /// How many edges received a polyline.
    pub edges: usize,
    /// How many triangles were produced in total.
    pub triangles: usize,
    /// Whether every face and edge met the requested deflection.
    ///
    /// `false` says the stored mesh is coarser than asked for, which a caller
    /// about to quote a tolerance needs to know.
    pub deflection_met: bool,
}

/// Tessellate every face and edge below `shape`, storing the result on the
/// model.
///
/// Replaces any tessellation already stored: a cache built to a different
/// deflection is not the one that was asked for. Faces, edges and vertices
/// below `shape` that other shapes hold as well are copied first
/// ([`Model::unshare`]), so their stored tessellations stay as they are.
///
/// # Errors
///
/// As [`triangulate_face`](crate::triangulate::triangulate_face), plus
/// [`OgeomError::Dangling`](ogeom_core::OgeomError::Dangling) if a handle fails to
/// resolve, and [`OgeomError::NotDone`](ogeom_core::OgeomError::NotDone) where
/// edge sizing needs different polylines for two placements of one edge.
/// Every polyline and mesh is drawn before any is stored, so a refusal
/// stores none of them.
pub fn tessellate(
    model: &mut Model,
    shape: &Shape,
    deflection: Deflection,
    tol: Tolerances,
) -> OgeomResult<Tessellated> {
    deflection.validate()?;
    model.unshare(shape)?;
    let mut done = Tessellated {
        faces: 0,
        edges: 0,
        triangles: 0,
        deflection_met: true,
    };

    // Every face drawn to the chords the faces agree to draw their shared
    // edges to (a narrow face's edges finer than asked, and the faces
    // across them the same) in one pass that yields the meshes and the
    // chords together, the chords then serving the polylines too.
    ogeom_core::progress::stage("tessellate: faces");
    let faces: Vec<Shape> = ogeom_topo::explore(model, shape, Filter::OfType(ShapeType::Face))?
        .into_iter()
        .collect();
    let (meshes, chords, _) =
        crate::triangulate::face_meshes(model, &faces, deflection, None, tol)?;
    let along = |edge: &Shape| -> Deflection {
        match chords.get(&edge.node().index()) {
            Some(chord) => Deflection {
                chord: *chord,
                ..deflection
            },
            None => deflection,
        }
    };

    // Edges first. A face's triangulation is built from its boundary edges, so
    // doing them in the other order would store a face mesh whose boundary the
    // edge polylines then contradict.
    ogeom_core::progress::stage("tessellate: edges");
    // Each edge's polyline is kept by node for the faces' paths below: the
    // discretization is deterministic, so a face asking again would get
    // these same points.
    let edges = explore_unique(model, shape, ShapeType::Edge)?;
    let edge_total = edges.len() as u64;
    let mut lines: ogeom_core::FastMap<u32, Polyline> = ogeom_core::FastMap::default();
    // Stored only once every edge and face has been drawn: a refusal on
    // the way leaves the model as it was.
    let mut drawn_edges: Vec<(Shape, Polyline, Deflection)> = Vec::new();
    for (at, edge) in edges.into_iter().enumerate() {
        ogeom_core::progress::checkpoint()?;
        ogeom_core::progress::stage_at("tessellate: edges", at as u64 + 1, edge_total);
        let deflection = along(&edge);
        if let Some(line) = edge_line(model, &edge, deflection, tol)? {
            if deflection.sized() {
                done.deflection_met &= line.deflection_met;
                // One stored polyline belongs to the node, not its occurrences.
                if let Some(other) = lines.get(&edge.node().index())
                    && other.parameters != line.parameters
                {
                    ogeom_bail!(
                        NotDone,
                        "edge sizing requires different polylines for placements of one edge"
                    );
                }
            }
            lines
                .entry(edge.node().index())
                .or_insert_with(|| line.clone());
            drawn_edges.push((edge, line, deflection));
        }
    }

    // Faces in two phases: the expensive computation (triangulation and the
    // edge paths through it) reads the model immutably and runs in parallel,
    // one result slot per face in face order; the attachment then mutates
    // sequentially in that same order. The split is what makes the output
    // bit-identical at any thread count: nothing about scheduling can reach
    // the model.
    let read_model: &Model = model;
    // Counted with an atomic because the workers finish in their own order:
    // each announcement carries a distinct `done`, all of them reach the
    // sink exactly once, and the consumer's bar may briefly see them out of
    // sequence, which is what completion order means.
    let face_total = faces.len() as u64;
    let faces_done = std::sync::atomic::AtomicU64::new(0);
    type FaceWork = (Triangulation, Vec<(Shape, Vec<u32>)>);
    // The meshes are handed over by the job that matches their edges; a
    // shared slice cannot give them away, so each sits behind a lock it is
    // taken from once.
    let jobs: Vec<(&Shape, std::sync::Mutex<Option<OgeomResult<Triangulation>>>)> = faces
        .iter()
        .zip(meshes)
        .map(|(face, mesh)| (face, std::sync::Mutex::new(Some(mesh))))
        .collect();
    let computed: Vec<OgeomResult<FaceWork>> =
        ogeom_core::parallel::map_ordered(&jobs, |_, (face, slot)| {
            ogeom_core::progress::checkpoint()?;
            let face: &Shape = face;
            let mesh = slot
                .lock()
                .ok()
                .and_then(|mut held| held.take())
                .unwrap_or_else(|| {
                    Err(ogeom_core::ogeom_err!(
                        Construction,
                        "a face's mesh was taken twice"
                    ))
                })?;
            ogeom_core::progress::stage_at(
                "tessellate: faces",
                faces_done.fetch_add(1, std::sync::atomic::Ordering::Relaxed) + 1,
                face_total,
            );

            // Each boundary edge's path through this mesh, as node indices:
            // the PolygonOnTriangulation representation. Matched while the
            // mesh is still owned, attached after it is stored.
            let mut paths: Vec<(Shape, Vec<u32>)> = Vec::new();
            let mut seen: Vec<(ogeom_topo::TShapeId, ogeom_topo::Location)> = Vec::new();
            let index = MeshIndex::of(&mesh);
            for edge in ogeom_topo::explore(read_model, face, Filter::OfType(ShapeType::Edge))? {
                let key = (edge.node(), edge.location().clone());
                if seen.contains(&key) {
                    continue;
                }
                seen.push(key);
                // An edge with no 3D curve has no polyline and no path.
                let Some(line) = lines.get(&edge.node().index()) else {
                    continue;
                };
                if line.points.len() < 2 {
                    continue;
                }
                let placement = edge.transform(read_model.datums())?;
                let mut points: Vec<ogeom_math::Point> =
                    line.points.iter().map(|p| placement.apply(*p)).collect();
                if edge.orientation() == ogeom_topo::Orientation::Reversed {
                    points.reverse();
                }
                if let Some(indices) =
                    index.path(&mesh, &points, edge_reach(read_model, &edge, tol))
                {
                    paths.push((edge, indices));
                }
            }
            Ok((mesh, paths))
        });

    let computed: Vec<FaceWork> = computed.into_iter().collect::<OgeomResult<_>>()?;

    for (edge, line, deflection) in drawn_edges {
        store_polyline(model, &edge, line, deflection)?;
        done.edges += 1;
    }
    for (face, (mesh, paths)) in faces.iter().zip(computed) {
        let face = face.clone();
        done.triangles += mesh.triangle_count();
        done.deflection_met &= mesh.deflection_met;

        let id = model.geometry_mut().add_triangulation(mesh);
        for (edge, indices) in paths {
            let Some(node) = model.node_mut(&edge) else {
                continue;
            };
            let NodeData::Edge(data) = node.data_mut() else {
                continue;
            };
            data.representations.push(EdgeRepr::PolygonOnTriangulation {
                triangulation: id,
                indices,
                location: edge.location().clone(),
            });
        }

        let Some(node) = model.node_mut(&face) else {
            ogeom_bail!(Dangling, "face is not in this model");
        };
        let NodeData::Face(data) = node.data_mut() else {
            ogeom_bail!(Construction, "face node holds no face data");
        };
        data.triangulation = Some(id);
        done.faces += 1;
    }
    Ok(done)
}

/// How far a polyline point may sit from its mesh node and still be it:
/// the edge's own recorded tolerance, floored at a resolution the weld uses.
fn edge_reach(model: &Model, edge: &Shape, tol: Tolerances) -> f64 {
    let recorded = model
        .node(edge)
        .and_then(|n| n.data().as_edge())
        .map_or(0.0, |d| d.tolerance.get());
    recorded.max(tol.confusion() * 1e3)
}

/// A face mesh's nodes by position and its triangle edges, for walking
/// the face's edges through it.
struct MeshIndex {
    /// Every node at each position, by the bits of its coordinates, in
    /// node order.
    by_bits: ogeom_core::FastMap<[u64; 3], Vec<u32>>,
    /// Every triangle edge, as (smaller, larger) node index.
    adjacent: ogeom_core::FastSet<(u32, u32)>,
}

impl MeshIndex {
    fn of(mesh: &Triangulation) -> Self {
        let mut by_bits: ogeom_core::FastMap<[u64; 3], Vec<u32>> = ogeom_core::FastMap::default();
        by_bits.reserve(mesh.positions.len());
        for (i, p) in mesh.positions.iter().enumerate() {
            #[allow(clippy::cast_possible_truncation)]
            by_bits.entry(bits(*p)).or_default().push(i as u32);
        }
        let mut adjacent: ogeom_core::FastSet<(u32, u32)> = ogeom_core::FastSet::default();
        adjacent.reserve(mesh.triangles.len() * 3 / 2);
        for t in &mesh.triangles {
            for i in 0..3 {
                let (a, b) = (t[i], t[(i + 1) % 3]);
                adjacent.insert((a.min(b), a.max(b)));
            }
        }
        Self { by_bits, adjacent }
    }

    /// The nodes standing for `p`: those at exactly its position, else
    /// every node within `reach`, nearest first.
    fn candidates<'a>(
        &'a self,
        mesh: &Triangulation,
        p: ogeom_math::Point,
        reach: f64,
    ) -> std::borrow::Cow<'a, [u32]> {
        if let Some(exact) = self.by_bits.get(&bits(p)) {
            return std::borrow::Cow::Borrowed(exact);
        }
        let mut near: Vec<(f64, u32)> = Vec::new();
        for (i, q) in mesh.positions.iter().enumerate() {
            let d = q.distance(p);
            if d <= reach {
                #[allow(clippy::cast_possible_truncation)]
                near.push((d, i as u32));
            }
        }
        near.sort_by(|a, b| a.0.total_cmp(&b.0));
        std::borrow::Cow::Owned(near.into_iter().map(|(_, i)| i).collect())
    }

    /// The polyline's node indices in the mesh, chosen so consecutive
    /// indices are triangle edges.
    ///
    /// A position may name several nodes (a seam's two chart columns lift
    /// to the same points), so matching by position alone can jump between
    /// the copies. Candidates come from position (exact bits, else within
    /// `reach`), and the walk picks, at each step, a candidate adjacent in
    /// the mesh to the one before it; the first point tries each of its
    /// candidates as a start. `None` if no adjacency-respecting path exists.
    fn path(
        &self,
        mesh: &Triangulation,
        points: &[ogeom_math::Point],
        reach: f64,
    ) -> Option<Vec<u32>> {
        let walk = |start: u32| -> Option<Vec<u32>> {
            let mut out = Vec::with_capacity(points.len());
            out.push(start);
            for p in &points[1..] {
                let previous = *out.last()?;
                let next = self
                    .candidates(mesh, *p, reach)
                    .iter()
                    .copied()
                    .find(|&c| self.adjacent.contains(&(previous.min(c), previous.max(c))))?;
                out.push(next);
            }
            Some(out)
        };
        self.candidates(mesh, *points.first()?, reach)
            .iter()
            .copied()
            .find_map(walk)
    }
}

/// A position's coordinates as bits, the key exact matching uses.
fn bits(p: ogeom_math::Point) -> [u64; 3] {
    [p.x.to_bits(), p.y.to_bits(), p.z.to_bits()]
}

/// The triangulation stored on a face, if one has been built.
#[must_use]
pub fn triangulation_of<'a>(model: &'a Model, face: &Shape) -> Option<&'a Triangulation> {
    let NodeData::Face(data) = model.node(face)?.data() else {
        return None;
    };
    model.geometry().triangulation(data.triangulation?)
}

/// The polyline stored on an edge, if one has been built.
#[must_use]
pub fn polyline_of(model: &Model, edge: &Shape) -> Option<(Vec<ogeom_math::Point>, Vec<f64>)> {
    let NodeData::Edge(data) = model.node(edge)?.data() else {
        return None;
    };
    data.representations.iter().find_map(|repr| match repr {
        EdgeRepr::Polyline {
            points, parameters, ..
        } => Some((points.clone(), parameters.clone())),
        _ => None,
    })
}

/// An edge's polyline, the points its faces draw it through
/// ([`edge_polyline`](crate::triangulate::edge_polyline)), or `None` for
/// an edge with no 3D curve (a degenerate edge at a cone's apex has nothing
/// to discretize).
fn edge_line(
    model: &Model,
    edge: &Shape,
    deflection: Deflection,
    tol: Tolerances,
) -> OgeomResult<Option<Polyline>> {
    let Some(node) = model.node(edge) else {
        ogeom_bail!(Dangling, "edge is not in this model");
    };
    let NodeData::Edge(data) = node.data() else {
        ogeom_bail!(Construction, "edge node holds no edge data");
    };
    let line = crate::triangulate::edge_polyline(model, edge, data, deflection, tol)?
        .map(|(line, _)| line);
    if let Some(line) = &line
        && deflection.max_edge.is_some()
    {
        let placement = edge.transform(model.datums())?;
        for pair in line.points.windows(2) {
            deflection.check_lengths(&[placement.apply(pair[0]), placement.apply(pair[1])])?;
        }
    }
    Ok(line)
}

/// Store a polyline on an edge, replacing any earlier one and the paths
/// through face meshes that came with it.
fn store_polyline(
    model: &mut Model,
    edge: &Shape,
    line: Polyline,
    deflection: Deflection,
) -> OgeomResult<()> {
    let Some(node) = model.node_mut(edge) else {
        ogeom_bail!(Dangling, "edge is not in this model");
    };
    let NodeData::Edge(data) = node.data_mut() else {
        ogeom_bail!(Construction, "edge node holds no edge data");
    };
    data.representations.retain(|repr| {
        !matches!(
            repr,
            EdgeRepr::Polyline { .. } | EdgeRepr::PolygonOnTriangulation { .. }
        )
    });
    data.add(EdgeRepr::Polyline {
        points: line.points,
        parameters: line.parameters,
        location: ogeom_topo::Location::identity(),
        deflection: deflection.chord,
    });
    Ok(())
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used)]
mod tests {
    use super::*;
    use ogeom_algo::make_box;
    use ogeom_math::Frame;

    const T: Tolerances = Tolerances::millimetres();

    fn fine() -> Deflection {
        Deflection {
            chord: 1e-3,
            angular: 0.05,
            ..Deflection::default()
        }
    }

    #[test]
    fn tessellating_a_box_stores_a_mesh_on_every_face_and_edge() {
        let mut model = Model::new();
        let built = make_box(&mut model, Frame::WORLD, (2.0, 3.0, 4.0), T).unwrap();

        let done = tessellate(&mut model, &built.shape, fine(), T).unwrap();
        assert_eq!(done.faces, 6);
        assert_eq!(done.edges, 12);
        assert_eq!(done.triangles, 12);
        assert!(done.deflection_met);

        for face in explore_unique(&model, &built.shape, ShapeType::Face).unwrap() {
            let mesh = triangulation_of(&model, &face).expect("face has no triangulation");
            assert_eq!(mesh.triangle_count(), 2);
        }
        for edge in explore_unique(&model, &built.shape, ShapeType::Edge).unwrap() {
            let (points, parameters) = polyline_of(&model, &edge).expect("edge has no polyline");
            assert_eq!(points.len(), parameters.len());
            assert_eq!(points.len(), 2, "a straight edge is its own polyline");
        }
    }

    #[test]
    fn the_cached_boundary_agrees_with_the_cached_faces() {
        // The point of storing the polyline's parameters. If the two caches
        // were built independently they would disagree by a hair along every
        // shared edge, and the stored form would have gaps the exact geometry
        // does not.
        let mut model = Model::new();
        let built = make_box(&mut model, Frame::WORLD, (1.0, 2.0, 3.0), T).unwrap();
        tessellate(&mut model, &built.shape, fine(), T).unwrap();

        for edge in explore_unique(&model, &built.shape, ShapeType::Edge).unwrap() {
            let (points, _) = polyline_of(&model, &edge).unwrap();
            for face in
                ogeom_topo::ancestors_of(&model, &built.shape, &edge, ShapeType::Face).unwrap()
            {
                let mesh = triangulation_of(&model, &face).unwrap();
                for p in &points {
                    assert!(
                        mesh.positions.iter().any(|q| q.is_equal(*p, T)),
                        "the face's mesh has no vertex at {p:?}, which its edge's \
                         polyline passes through"
                    );
                }
            }
        }
    }

    #[test]
    fn a_narrow_face_draws_its_edges_finer_and_its_neighbours_agree() {
        // A disc a fraction of a chord thick: its rim is narrower than the
        // chord, so it draws its circles finer than asked. The two flat
        // faces share those circles and must draw them to the same points,
        // or the stored meshes, assembled face by face, crack along the
        // rim, and the stored polylines would side with one face or the
        // other.
        let mut model = Model::new();
        let coarse = Deflection {
            chord: 1.0,
            ..Deflection::default()
        };
        let disc = ogeom_algo::make_cylinder(&mut model, Frame::WORLD, 10.0, 0.5, T).unwrap();
        tessellate(&mut model, &disc.shape, coarse, T).unwrap();

        let mut refined = 0;
        for edge in explore_unique(&model, &disc.shape, ShapeType::Edge).unwrap() {
            let (points, _) = polyline_of(&model, &edge).unwrap();
            let alone = crate::triangulate::polyline_of_edge(&model, &edge, coarse, T).unwrap();
            if points.len() > alone.len() {
                refined += 1;
            }
            for face in
                ogeom_topo::ancestors_of(&model, &disc.shape, &edge, ShapeType::Face).unwrap()
            {
                let mesh = triangulation_of(&model, &face).unwrap();
                for p in &points {
                    assert!(
                        mesh.positions.iter().any(|q| q.is_equal(*p, T)),
                        "the face's mesh has no vertex at {p:?}, which its edge's \
                         polyline passes through"
                    );
                }
            }
        }
        assert!(
            refined >= 2,
            "the rim's circles are drawn finer than the coarse chord asks"
        );
    }

    #[test]
    fn tessellating_again_replaces_rather_than_accumulates() {
        // A cache built to a different deflection is not the one that was
        // asked for, and keeping both would leave the reader picking.
        let mut model = Model::new();
        let built = make_box(&mut model, Frame::WORLD, (1.0, 1.0, 1.0), T).unwrap();

        tessellate(&mut model, &built.shape, Deflection::default(), T).unwrap();
        tessellate(&mut model, &built.shape, fine(), T).unwrap();

        for edge in explore_unique(&model, &built.shape, ShapeType::Edge).unwrap() {
            let NodeData::Edge(data) = model.node(&edge).unwrap().data() else {
                unreachable!()
            };
            let polylines = data
                .representations
                .iter()
                .filter(|r| matches!(r, EdgeRepr::Polyline { .. }))
                .count();
            assert_eq!(polylines, 1, "the earlier polyline was left behind");
        }
    }

    #[test]
    fn a_shape_with_no_faces_tessellates_to_nothing_rather_than_failing() {
        let mut model = Model::new();
        let vertex = model.add_point(ogeom_math::Point::ORIGIN);
        let done = tessellate(&mut model, &vertex, fine(), T).unwrap();
        assert_eq!(done.faces, 0);
        assert_eq!(done.edges, 0);
        assert_eq!(done.triangles, 0);
        assert!(done.deflection_met);
        assert!(triangulation_of(&model, &vertex).is_none());
        assert!(polyline_of(&model, &vertex).is_none());
    }

    #[test]
    fn an_unusable_deflection_is_refused_before_anything_is_stored() {
        let mut model = Model::new();
        let built = make_box(&mut model, Frame::WORLD, (1.0, 1.0, 1.0), T).unwrap();
        let bad = Deflection {
            chord: 0.0,
            ..Deflection::default()
        };
        assert!(tessellate(&mut model, &built.shape, bad, T).is_err());

        let face = explore_unique(&model, &built.shape, ShapeType::Face).unwrap()[0].clone();
        assert!(triangulation_of(&model, &face).is_none());
    }
}
#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod polygon_on_tests {
    use super::*;
    use ogeom_core::Tolerances;
    use ogeom_math::Frame;
    use ogeom_topo::{EdgeRepr, Filter, ShapeType, explore};

    const T: Tolerances = Tolerances::millimetres();

    fn fine() -> Deflection {
        Deflection {
            chord: 1e-2,
            ..Deflection::default()
        }
    }

    #[test]
    fn every_edge_walks_its_faces_triangulations_by_index() {
        let mut model = Model::new();
        let solid = ogeom_algo::make_cylinder(&mut model, Frame::WORLD, 2.0, 5.0, T).unwrap();
        tessellate(&mut model, &solid.shape, fine(), T).unwrap();

        let mut checked = 0;
        for face in explore(&model, &solid.shape, Filter::OfType(ShapeType::Face)).unwrap() {
            let mesh_id = {
                let ogeom_topo::NodeData::Face(data) = model.node(&face).unwrap().data() else {
                    panic!("face data");
                };
                data.triangulation.unwrap()
            };
            let mesh = model.geometry().triangulation(mesh_id).unwrap();
            // Triangle edge set for the adjacency check.
            let mut edges_of = ogeom_core::FastSet::default();
            for t in &mesh.triangles {
                for i in 0..3 {
                    let (a, b) = (t[i], t[(i + 1) % 3]);
                    edges_of.insert((a.min(b), a.max(b)));
                }
            }
            for edge in explore(&model, &face, Filter::OfType(ShapeType::Edge)).unwrap() {
                let data = model.node(&edge).unwrap().data().as_edge().unwrap();
                if data.degenerate {
                    continue;
                }
                let paths: Vec<&Vec<u32>> = data
                    .representations
                    .iter()
                    .filter_map(|r| match r {
                        EdgeRepr::PolygonOnTriangulation {
                            triangulation,
                            indices,
                            ..
                        } if *triangulation == mesh_id => Some(indices),
                        _ => None,
                    })
                    .collect();
                assert!(
                    !paths.is_empty(),
                    "an edge of a tessellated face walks its triangulation"
                );
                for indices in paths {
                    assert!(indices.len() >= 2);
                    for pair in indices.windows(2) {
                        let key = (pair[0].min(pair[1]), pair[0].max(pair[1]));
                        assert!(
                            edges_of.contains(&key),
                            "consecutive indices are a triangle edge of the mesh: \
                             {:?} at {:?} and {:?}",
                            pair,
                            mesh.positions[pair[0] as usize],
                            mesh.positions[pair[1] as usize]
                        );
                    }
                    checked += 1;
                }
            }
        }
        assert!(checked >= 6, "rings, seam sides and rims all walked");
    }

    #[test]
    fn each_path_runs_through_the_points_the_edge_draws_on_its_own() {
        // A face's path is matched from the polyline stored on the edge,
        // carried into the face's placement and direction. It must name
        // the same positions, bit for bit, the edge discretized alone in
        // that occurrence gives, or the stored path and the stored
        // polyline describe two different boundaries.
        let mut model = Model::new();
        let solid = ogeom_algo::make_cylinder(&mut model, Frame::WORLD, 2.0, 5.0, T).unwrap();
        tessellate(&mut model, &solid.shape, fine(), T).unwrap();

        let mut compared = 0;
        for face in explore(&model, &solid.shape, Filter::OfType(ShapeType::Face)).unwrap() {
            let mesh_id = model
                .node(&face)
                .unwrap()
                .data()
                .as_face()
                .unwrap()
                .triangulation;
            let mesh = model.geometry().triangulation(mesh_id.unwrap()).unwrap();
            for edge in explore(&model, &face, Filter::OfType(ShapeType::Edge)).unwrap() {
                let alone = crate::triangulate::polyline_of_edge(&model, &edge, fine(), T).unwrap();
                let data = model.node(&edge).unwrap().data().as_edge().unwrap();
                for repr in &data.representations {
                    let EdgeRepr::PolygonOnTriangulation {
                        triangulation,
                        indices,
                        ..
                    } = repr
                    else {
                        continue;
                    };
                    if Some(*triangulation) != mesh_id {
                        continue;
                    }
                    let walked: Vec<_> = indices
                        .iter()
                        .map(|&i| mesh.positions[i as usize])
                        .collect();
                    let forward = walked == alone;
                    let backward = walked.iter().rev().eq(alone.iter());
                    assert!(forward || backward, "a stored path left its edge's points");
                    compared += 1;
                }
            }
        }
        assert!(compared >= 6, "every face's edges compared");
    }
}
