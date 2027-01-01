//! Triangulating a face.
//!
//! The second half of tessellation. A face is a trimmed region of a surface, so
//! the triangulation is built in the surface's `(u, v)` parameter space (where
//! the region is an ordinary polygon with holes) and then lifted back into
//! space by evaluating the surface at each vertex.
//!
//! # Why parameter space
//!
//! Triangulating in 3D would mean deciding which side of a curved boundary a
//! point falls on, in space, which is the point-in-solid problem. In parameter
//! space the boundary is a closed 2D polygon and the question is a winding
//! count. The surface does the rest.
//!
//! The cost is that parameter space is distorted: equal steps in `(u, v)` cover
//! very different distances near a sphere's pole than near its equator. So the
//! interior points are chosen by measuring deflection *in space* and the
//! triangulation is done in parameter space: measuring where the answer
//! matters, connecting where it is easy.
//!
//! # Watertightness
//!
//! A face's boundary points come from discretizing the *edge's* 3D curve and
//! evaluating the pcurve at those same parameters. Two faces sharing an edge
//! therefore place their boundary vertices at identical spatial positions, and
//! the join has no gap. Discretizing each face's pcurve independently would
//! give each face its own idea of where the edge runs, and the seams would show.

use ogeom_core::clock::Instant;
use ogeom_core::diag::{self, Channel};
use ogeom_core::{Exact, OgeomResult, Predicates, Tolerances, ogeom_bail};
use ogeom_geom::Curve3d as _;
use ogeom_geom::{Curve2d, Surface, SurfaceGeometry};
use ogeom_math::{Direction, Point, Point2, Vector};
use ogeom_topo::{
    EdgeRepr, MeshFinding, Model, NodeData, Orientation, Shape, ShapeType, Triangulation,
};
use spade::handles::FixedVertexHandle;
use spade::{
    ConstrainedDelaunayTriangulation, Point2 as SpadePoint, Triangulation as _, mitigate_underflow,
};

use crate::discretize::Deflection;
use crate::sphere_trim::SphereTrim;

mod boundary;
mod cache;
mod chords;
mod face;
mod fixups;
mod grid;
mod inside;
mod region;
mod rings;
mod samples;
mod sizing;

pub(crate) use boundary::edge_polyline;
use boundary::{boundary_ring, close_wound_ring, domain_ring};
use cache::{Store, mesh_key};
use chords::{
    FirstPass, SETTLING_ROUNDS, edges_already_at, face_chords, first_pass, narrow_chord,
    refine_short,
};
use face::{
    Pass, Rows, Verdict, Walked, in_own_frame, limit_normal, reporting_kept, rim_holds,
    triangulate_reporting, triangulate_with,
};
use fixups::{
    apex_corners, join_collapsed_sides, open_edge_ears, orient_pieces, split_flat_triangles,
    toward_others,
};
use grid::{
    GridSample, REFINEMENT_ROUNDS, REPAIR_SAG, add_interior_points, chord_sag, joining_run,
    refine_line,
};
use inside::{RingBands, crosses_odd_times};
pub(crate) use region::segments_cross;
use region::{
    ChartScale, PlanarMesh, Upto, chart_extent, lands_on_the_mesh, region_mesh,
    region_mesh_admitted,
};
pub use rings::RingShortfall;
use rings::{
    Shortfalls, Trimming, WalkedRing, chart_reach, collapse_close_points, is_slit,
    merge_near_duplicates, remove_spikes, sliver_fan, trimming_rings,
};
pub use samples::EdgeSamples;

/// Triangulate one face.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if `face` is not a
/// face or its geometry is missing;
/// [`OgeomError::Dangling`](ogeom_core::OgeomError::Dangling) if a handle fails to
/// resolve; [`OgeomError::NotDone`](ogeom_core::OgeomError::NotDone) if the boundary
/// cannot be triangulated or refinement cannot meet [`Deflection::max_edge`].
pub fn triangulate_face(
    model: &Model,
    face: &Shape,
    deflection: Deflection,
    tol: Tolerances,
) -> OgeomResult<Triangulation> {
    // One pass at the caller's chord, and a second only where the first
    // came back short, the same shape as the whole-shape path, so a caller
    // meshing face by face pays for one triangulation per face, not two.
    let nothing = EdgeChords::new();
    let (mesh, verdict) = triangulate_reporting(model, face, deflection, Some(&nothing), tol)?;
    if verdict != Verdict::Short {
        return Ok(mesh);
    }
    triangulate_with(
        model,
        face,
        deflection,
        None,
        &Unstepped::default(),
        None,
        tol,
    )
}

/// As [`triangulate_face`], taking the face from `kept` where it drew this
/// face at this deflection before, and keeping what it draws there.
///
/// # Errors
///
/// As [`triangulate_face`].
pub fn triangulate_face_kept(
    model: &Model,
    face: &Shape,
    deflection: Deflection,
    kept: &FaceMeshCache,
    tol: Tolerances,
) -> OgeomResult<Triangulation> {
    let nothing = EdgeChords::new();
    let (mesh, verdict) = reporting_kept(
        model,
        face,
        deflection,
        Some(&nothing),
        &Unstepped::default(),
        None,
        Some(kept),
        Pass::Agreeing,
        tol,
    )?;
    if verdict != Verdict::Short {
        return Ok(mesh);
    }
    triangulate_with(
        model,
        face,
        deflection,
        None,
        &Unstepped::default(),
        Some(kept),
        tol,
    )
}

/// Face meshes kept by what each face is, for a caller that meshes a run of
/// models in which most faces recur unchanged, as a construction retried
/// after a few of its faces changed does.
///
/// A face is known by everything its mesh reads: its content as
/// [`ogeom_topo::face_content`] writes it out, then the deflection, the
/// tolerances, and the chord each of its edges was asked to be drawn to.
/// A face matches a kept one only where every one of these is the same to
/// the bit, and the kept mesh is the one drawing it again gives. A face
/// whose content cannot be read is drawn and not kept.
///
/// An edited face reads differently, so its old mesh is never handed back
/// for it; what an edit leaves behind is the meshes of faces that no
/// longer exist. Two ways keep that bounded:
///
/// - [`Self::retain_used`] after each mesh of a body drops every face not
///   asked for since the call before, so a cache serving one build chain
///   holds the faces of the body meshed last;
/// - [`Self::with_byte_limit`] and [`Self::with_face_limit`] cap what is
///   held, dropping the least recently used face first once a store would
///   pass either cap.
///
/// Entries are per face: a face drawn at several deflections, or in both
/// passes of the shape-wide mesher, is one entry holding each mesh, and is
/// used, counted and dropped as one. [`Self::bytes`] is the heap the
/// entries own (keys, meshes, chords, and the hash table and recency order
/// that index them), which is what the byte cap bounds. A mesh larger than
/// the cap on its own is drawn and not kept.
///
/// Recency is an access counter, not a clock, and the cache is one mutex,
/// so it behaves alike on targets with no clock or threads. Meshes are
/// drawn outside the lock: two threads missing the same face both draw it,
/// and the second store replaces the first with the same mesh.
#[derive(Debug, Default)]
pub struct FaceMeshCache {
    store: std::sync::Mutex<Store>,
}

/// What a [`FaceMeshCache`] holds and has done, as [`FaceMeshCache::stats`]
/// reads it.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
#[non_exhaustive]
pub struct FaceMeshCacheStats {
    /// Faces held.
    pub faces: usize,
    /// The heap the held faces own, as the byte cap counts it.
    pub bytes: usize,
    /// Mesh lookups answered from the cache.
    pub hits: u64,
    /// Mesh lookups that drew the face.
    pub misses: u64,
    /// Faces dropped to stay under a cap (a mesh refused for being larger
    /// than the cap on its own counts as one).
    pub evicted: u64,
    /// Faces dropped by [`FaceMeshCache::retain_used`],
    /// [`FaceMeshCache::forget`] or [`FaceMeshCache::clear`].
    pub dropped: u64,
}

/// Triangulate every face below a shape, welded into one mesh.
///
/// # Errors
///
/// As [`triangulate_face`].
pub fn triangulate(
    model: &Model,
    shape: &Shape,
    deflection: Deflection,
    tol: Tolerances,
) -> OgeomResult<Triangulation> {
    Ok(triangulate_with_chords(model, shape, deflection, tol)?.0)
}

/// As [`triangulate`], with the edge chords the faces agreed on: what
/// [`edge_chords_for`] answers for the same shape and deflection, without
/// drawing every face a second time to find it.
///
/// # Errors
///
/// As [`triangulate_face`].
pub fn triangulate_with_chords(
    model: &Model,
    shape: &Shape,
    deflection: Deflection,
    tol: Tolerances,
) -> OgeomResult<(Triangulation, EdgeChords)> {
    let (mesh, chords, _) = triangulate_with_face_meshes(model, shape, deflection, None, tol)?;
    Ok((mesh, chords))
}

/// As [`triangulate_with_chords`], with every face's own mesh beside the
/// welded whole: each face below `shape` in exploration order, and what
/// [`triangulate_face_with`] answers for it with the returned chords, or
/// beside a loose vertex drawn without its edges' steps, what
/// [`triangulate_face_agreed`] answers with [`edge_agreement_for`]'s. The
/// whole is welded from those same meshes, so they are drawn once. A face
/// `kept` has drawn before to the same chords is taken from it.
///
/// # Errors
///
/// As [`triangulate_face`].
pub fn triangulate_with_face_meshes(
    model: &Model,
    shape: &Shape,
    deflection: Deflection,
    kept: Option<&FaceMeshCache>,
    tol: Tolerances,
) -> OgeomResult<(Triangulation, EdgeChords, Vec<FaceMesh>)> {
    let welded = triangulate_with_faces(model, shape, deflection, kept, tol)?;
    Ok((welded.mesh, welded.chords, welded.faces))
}

/// A shape's welded mesh with the face each of its triangles lies on.
///
/// What [`triangulate_with_faces`] answers.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub struct WeldedMesh {
    /// Every face below the shape welded into one mesh, as
    /// [`triangulate_with_face_meshes`] answers it.
    pub mesh: Triangulation,
    /// For each triangle of [`Self::mesh`], the index in [`Self::faces`]
    /// (the shape's faces in exploration order) of the face it lies on.
    ///
    /// A triangle the weld kept or split is its face's. A triangle added to
    /// seal a crack between two faces' meshes is the face's across the
    /// crack side it closes, so it sits against a triangle of that face.
    pub triangle_faces: Vec<u32>,
    /// The edge chords the faces agreed on.
    pub chords: EdgeChords,
    /// What the faces were drawn to, for [`triangulate_face_agreed`]: each
    /// face of [`Self::faces`] is what it answers for that face.
    pub agreement: EdgeAgreement,
    /// Every face below the shape in exploration order, with its own mesh.
    pub faces: Vec<FaceMesh>,
}

/// As [`triangulate_with_face_meshes`], with the face each welded triangle
/// lies on: what a writer colouring triangles by face, or picking a face
/// from a hit triangle, needs without searching the face meshes.
///
/// # Errors
///
/// As [`triangulate_face`].
pub fn triangulate_with_faces(
    model: &Model,
    shape: &Shape,
    deflection: Deflection,
    kept: Option<&FaceMeshCache>,
    tol: Tolerances,
) -> OgeomResult<WeldedMesh> {
    // Faces in two phases, as `tessellate` does: each face is meshed from a
    // model nothing is writing to, in parallel; the pieces are then appended
    // sequentially in face order. The split is what keeps the answer
    // bit-identical at any thread count: scheduling decides only who does
    // which face, never where its triangles land.
    let (faces, chords, agreement) = face_meshes_with_chords(model, shape, deflection, kept, tol)?;

    let mut mesh = Triangulation::new();
    let mut pieces: Vec<(usize, usize)> = Vec::with_capacity(faces.len());
    let mut triangle_faces: Vec<u32> = Vec::new();
    for (index, (_, piece)) in faces.iter().enumerate() {
        let piece = piece.as_ref().map_err(Clone::clone)?;
        let t0 = mesh.triangles.len();
        mesh.append(piece);
        pieces.push((t0, mesh.triangles.len()));
        #[allow(clippy::cast_possible_truncation)]
        triangle_faces.resize(mesh.triangles.len(), index as u32);
    }
    orient_pieces(&mut mesh, &pieces);
    // Each pass names the triangle it took each of its own from, so the
    // faces follow the triangles through every pass.
    let follow = |faces: &[u32], sources: &[usize]| -> Vec<u32> {
        sources.iter().map(|&s| faces[s]).collect()
    };
    // Sized, a vertex moved by even the confusion distance can stretch a
    // side past the ceiling or fold a small face away: only vertices at
    // one point join here, and nearer ones are left to the border weld
    // below, which joins only different faces' vertices and keeps to the
    // ceiling.
    let sized = deflection.sized();
    let (mesh, sources) = if sized {
        mesh.welded_coincident_with_sources()
    } else {
        mesh.welded_with_sources(tol)
    };
    let triangle_faces = follow(&triangle_faces, &sources);

    // A second, border-only pass at the tolerance the model itself recorded:
    // imported edges carry the file's slop in their widened tolerances, and
    // two faces lifting the same edge through disagreeing geometry land that
    // far apart. Interior edges are already manifold and are not touched.
    let mut reach = 0.0_f64;
    for kind in [ShapeType::Edge, ShapeType::Vertex] {
        for shape in ogeom_topo::explore(model, shape, ogeom_topo::Filter::OfType(kind))? {
            let recorded = model.node(&shape).map_or(0.0, |n| match n.data() {
                NodeData::Edge(d) => d.tolerance.get(),
                NodeData::Vertex(d) => d.tolerance.get(),
                _ => 0.0,
            });
            reach = reach.max(recorded);
        }
    }
    // Floored at a tenth of the chord the caller asked for: a border gap
    // smaller than that is below the resolution of the mesh they accepted,
    // whether or not the model recorded the slop that caused it. A
    // ceiling on edge lengths is a resolution too, and the finer rules.
    let resolution = deflection
        .max_edge
        .map_or(deflection.chord, |max| deflection.chord.min(max));
    let reach = reach.max(resolution * 0.1);
    // Sized, a face's border can be drawn finer than the reach, and faces
    // sharing an edge already draw it at the same points: only vertices of
    // different faces are welded or stitched, and a lone face's border is
    // its own.
    let lone = sized && pieces.len() <= 1;
    let (mesh, triangle_faces) = if reach > tol.confusion() && !lone {
        let reach = reach + tol.confusion();
        let (mesh, sources) = if sized {
            mesh.border_welded_between_with_sources(reach, &triangle_faces, deflection.max_edge)
        } else {
            mesh.border_welded_with_sources(reach)
        };
        let triangle_faces = follow(&triangle_faces, &sources);
        let (mesh, sources) = if sized {
            mesh.border_stitched_between_with_sources(reach, &triangle_faces, deflection.max_edge)
        } else {
            mesh.border_stitched_with_sources(reach)
        };
        (mesh, follow(&triangle_faces, &sources))
    } else {
        (mesh, triangle_faces)
    };
    // What is left open narrower than the chord asked for is two faces
    // sampling a shared corner differently, below the mesh's own
    // resolution, and is sealed; a wider opening is the shape's. Sized, no
    // weld, stitch or seal draws a side past the ceiling: a crack that
    // cannot be closed within it stays open.
    let faces = faces
        .into_iter()
        .map(|(face, piece)| {
            let piece = piece
                .and_then(|piece| own_answer(model, &face, piece, deflection, &agreement, tol));
            (face, piece)
        })
        .collect();
    let (mesh, sources) = if lone {
        mesh.sealed_with_sources(0.0)
    } else {
        mesh.sealed_within_with_sources(resolution, deflection.max_edge)
    };
    if !pieces.is_empty() {
        // Every face drew triangles and the floor left them too coarse to
        // survive the weld: what came back has none.
        if deflection.min_edge.is_some() && mesh.triangles.is_empty() {
            ogeom_bail!(NotDone, "min_edge collapsed the shape to an empty mesh");
        }
        sizing::check_mesh(&mesh, deflection)?;
    }
    Ok(WeldedMesh {
        triangle_faces: follow(&triangle_faces, &sources),
        mesh,
        chords,
        agreement,
        faces,
    })
}

/// A face and its mesh, or why it would not draw.
pub type FaceMesh = (Shape, OgeomResult<Triangulation>);

/// Every face below `shape` in exploration order, each with what
/// [`triangulate_face_with`] answers for it with the chords the faces agree
/// on (what [`edge_chords_for`] answers; beside a loose vertex drawn
/// without its edges' steps, what [`triangulate_face_agreed`] answers with
/// [`edge_agreement_for`]'s), and those chords: the agreement and the
/// meshes drawn in one pass. A face `kept` has drawn before to the
/// same chords is taken from it.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if the
/// deflection is unusable; a face that will not draw carries its own error.
pub fn face_meshes_for(
    model: &Model,
    shape: &Shape,
    deflection: Deflection,
    kept: Option<&FaceMeshCache>,
    tol: Tolerances,
) -> OgeomResult<(Vec<FaceMesh>, EdgeChords)> {
    deflection.validate()?;
    let (faces, chords, _) = face_meshes_agreed_for(model, shape, deflection, kept, tol)?;
    Ok((faces, chords))
}

/// As [`face_meshes_for`], with the agreement the faces were drawn to:
/// each face's mesh is what [`triangulate_face_agreed`] answers for it with
/// that agreement, beside a loose vertex too.
///
/// # Errors
///
/// As [`face_meshes_for`].
pub fn face_meshes_agreed_for(
    model: &Model,
    shape: &Shape,
    deflection: Deflection,
    kept: Option<&FaceMeshCache>,
    tol: Tolerances,
) -> OgeomResult<(Vec<FaceMesh>, EdgeChords, EdgeAgreement)> {
    deflection.validate()?;
    let (faces, chords, agreement) = face_meshes_with_chords(model, shape, deflection, kept, tol)?;
    let faces = faces
        .into_iter()
        .map(|(face, piece)| {
            let piece = piece
                .and_then(|piece| own_answer(model, &face, piece, deflection, &agreement, tol));
            (face, piece)
        })
        .collect();
    Ok((faces, chords, agreement))
}

/// The faces below `shape` paired with [`face_meshes`]' answers for them.
fn face_meshes_with_chords(
    model: &Model,
    shape: &Shape,
    deflection: Deflection,
    kept: Option<&FaceMeshCache>,
    tol: Tolerances,
) -> OgeomResult<(Vec<FaceMesh>, EdgeChords, EdgeAgreement)> {
    let faces: Vec<Shape> =
        ogeom_topo::explore(model, shape, ogeom_topo::Filter::OfType(ShapeType::Face))?;
    let (computed, chords, agreement) = face_meshes(model, &faces, deflection, kept, tol)?;
    Ok((faces.into_iter().zip(computed).collect(), chords, agreement))
}

/// A face's mesh from the shape-wide pass as [`triangulate_face_agreed`]
/// answers it: the pass keeps a face that drew nothing, where the face
/// asked alone is refused, so such a face is asked again.
fn own_answer(
    model: &Model,
    face: &Shape,
    piece: Triangulation,
    deflection: Deflection,
    agreement: &EdgeAgreement,
    tol: Tolerances,
) -> OgeomResult<Triangulation> {
    if piece.triangles.is_empty() {
        triangulate_face_agreed(model, face, deflection, agreement, tol)
    } else {
        Ok(piece)
    }
}

/// Every face below a shape drawn to the chords the faces agree on, in face
/// order, and those chords.
///
/// The first pass draws each face at the caller's chord on top of the
/// narrow faces' asks; a face whose boundary crossed itself folds finer
/// chords into the agreement, and only the faces touching an edge whose
/// chord changed are drawn again. A face still short after that is drawn
/// once more at the same chords as its last pass ([`Pass::Last`]). The
/// whole-shape mesh welds these, and the stored tessellation keeps them
/// face by face: the same meshes, drawn once.
pub(crate) fn face_meshes(
    read_model: &Model,
    faces: &[Shape],
    deflection: Deflection,
    kept: Option<&FaceMeshCache>,
    tol: Tolerances,
) -> OgeomResult<(Vec<OgeomResult<Triangulation>>, EdgeChords, EdgeAgreement)> {
    let FirstPass {
        mut finer,
        mut computed,
        mut changed,
        short,
        mut drawn,
    } = first_pass(read_model, faces, deflection, kept, tol)?;
    let mut still = vec![false; faces.len()];
    for index in short {
        still[index] = true;
    }
    // Every face across a changed edge is drawn again at the new chords,
    // and asked again whether its rings crossed: a narrow strip drawn whole
    // with both its rims coarse can cross once one rim is drawn finer by
    // the face across it, the coarse rim's chords sagging over the fine
    // one. Its edges are then drawn finer in turn, and so on until no face
    // comes up short, or the rounds run out; the last round's meshes stand.
    for _ in 0..SETTLING_ROUNDS {
        if changed.is_empty() {
            break;
        }
        let again: Vec<usize> = (0..faces.len())
            .filter(|&i| {
                ogeom_topo::explore(
                    read_model,
                    &faces[i],
                    ogeom_topo::Filter::OfType(ShapeType::Edge),
                )
                .is_ok_and(|es| es.iter().any(|e| changed.contains(&e.node().index())))
            })
            .collect();
        let redone: Vec<OgeomResult<(Triangulation, Verdict)>> =
            ogeom_core::parallel::map_ordered(&again, |_, &index| {
                ogeom_core::progress::checkpoint()?;
                reporting_kept(
                    read_model,
                    &faces[index],
                    deflection,
                    Some(&finer),
                    &Unstepped::default(),
                    None,
                    kept,
                    Pass::Agreeing,
                    tol,
                )
            });
        let mut short: Vec<usize> = Vec::new();
        for (index, one) in again.into_iter().zip(redone) {
            still[index] = matches!(one, Ok((_, Verdict::Short)));
            computed[index] = match one {
                Ok((mesh, Verdict::Short)) if mesh.triangles.is_empty() => {
                    Err(ogeom_core::ogeom_err!(
                        NotDone,
                        "the face's boundary enclosed no triangulable region"
                    ))
                }
                Ok((mesh, verdict)) => {
                    if verdict == Verdict::Short {
                        short.push(index);
                    }
                    Ok(mesh)
                }
                Err(e) => Err(e),
            };
        }
        drawn = finer.clone();
        changed = refine_short(read_model, faces, &short, &mut finer, deflection, kept, tol)?;
    }
    // A face still short is drawn once more at the chords it was drawn to,
    // as its last pass. The chords stay as they are, and so do its
    // neighbours. Its mesh is taken only where that pass comes out whole.
    let last: Vec<usize> = (0..faces.len()).filter(|&i| still[i]).collect();
    let redone: Vec<OgeomResult<(Triangulation, Verdict)>> =
        ogeom_core::parallel::map_ordered(&last, |_, &index| {
            ogeom_core::progress::checkpoint()?;
            reporting_kept(
                read_model,
                &faces[index],
                deflection,
                Some(&drawn),
                &Unstepped::default(),
                None,
                kept,
                Pass::Last,
                tol,
            )
        });
    // A last pass that fails leaves the settling round's mesh standing; one
    // that turns a triangle against the face sends it to be drawn unstepped.
    let mut turned: Vec<usize> = Vec::new();
    for (index, one) in last.into_iter().zip(redone) {
        match one {
            Ok((mesh, Verdict::Whole)) => computed[index] = Ok(mesh),
            Ok((_, Verdict::Short)) | Err(_) => {}
            Ok((_, Verdict::Turned(_))) => turned.push(index),
        }
    }
    let unstepped = if turned.is_empty() {
        Unstepped::default()
    } else {
        unstep(
            read_model,
            faces,
            (&turned, &still),
            deflection,
            &drawn,
            kept,
            &mut computed,
            tol,
        )?
    };
    let agreement = EdgeAgreement {
        chords: drawn,
        unstepped,
    };
    Ok((computed, finer, agreement))
}

/// The faces whose last pass turned a triangle against them beside a loose
/// vertex, drawn again with their vertices [`Unstepped`], and with them
/// every face holding one of those vertices, so the edges at each are
/// drawn alike in every face along them. A face that still turns one is
/// refused.
#[allow(
    clippy::too_many_arguments,
    reason = "the pass's settings, each passed through once"
)]
fn unstep(
    read_model: &Model,
    faces: &[Shape],
    (turned, short): (&[usize], &[bool]),
    deflection: Deflection,
    drawn: &EdgeChords,
    kept: Option<&FaceMeshCache>,
    computed: &mut [OgeomResult<Triangulation>],
    tol: Tolerances,
) -> OgeomResult<Unstepped> {
    let vertices_of = |face: &Shape| -> OgeomResult<Vec<u32>> {
        Ok(ogeom_topo::explore(
            read_model,
            face,
            ogeom_topo::Filter::OfType(ShapeType::Vertex),
        )?
        .iter()
        .map(|v| v.node().index())
        .collect())
    };
    let mut unstepped = Unstepped::default();
    for &index in turned {
        unstepped.extend(vertices_of(&faces[index])?);
    }
    let mut again: Vec<usize> = Vec::new();
    for (index, face) in faces.iter().enumerate() {
        if vertices_of(face)?.iter().any(|v| unstepped.contains(v)) {
            again.push(index);
        }
    }
    let redone: Vec<OgeomResult<(Triangulation, Verdict)>> =
        ogeom_core::parallel::map_ordered(&again, |_, &index| {
            ogeom_core::progress::checkpoint()?;
            reporting_kept(
                read_model,
                &faces[index],
                deflection,
                Some(drawn),
                &unstepped,
                None,
                kept,
                Pass::Last,
                tol,
            )
        });
    // Every face here takes this pass's mesh: its edges at those vertices
    // are drawn without their steps now, and its earlier mesh would no
    // longer meet its neighbours. A face short before is still taken where
    // it drew anything, as its earlier pass was. A face whole before that
    // comes out short has had its outline crossed by dropping the steps,
    // and is refused rather than kept in pieces.
    for (index, one) in again.into_iter().zip(redone) {
        computed[index] = match one {
            Ok((mesh, Verdict::Short)) if mesh.triangles.is_empty() => Err(ogeom_core::ogeom_err!(
                NotDone,
                "the face's boundary enclosed no triangulable region"
            )),
            Ok((_, Verdict::Short)) if !short[index] => Err(ogeom_core::ogeom_err!(
                NotDone,
                "the face's boundary crosses itself once drawn without its edges' steps \
                 beside a loose vertex"
            )),
            Ok((mesh, Verdict::Whole | Verdict::Short)) => Ok(mesh),
            Ok((_, Verdict::Turned(at))) => Err(face::turned_against(at)),
            Err(e) => Err(e),
        };
    }
    Ok(unstepped)
}

/// The chords the faces below `shape` agree to draw their shared edges to.
///
/// A face narrower than a few chords draws its edges finer than the
/// caller asked, and so does a face whose boundary crosses itself at that
/// chord; the face across each of those edges must draw it the same or
/// the two meshes disagree along it: a crack in every mesh assembled
/// face by face. [`triangulate`] agrees this for itself; a caller meshing
/// face by face (a viewer keeping one mesh per face) asks here once per
/// shape and hands the answer to [`triangulate_face_with`] for every face.
///
/// The answer costs a draw of every face at the caller's chord, since a
/// boundary is only known to cross itself once it is triangulated; a
/// caller meshing face by face pays that draw twice over, and one that
/// wants only the welded whole should ask [`triangulate`] instead.
///
/// The chords alone do not say which loose vertices the faces round them
/// must draw without their edges' steps, so a face can be refused here
/// that [`triangulate`] draws. [`edge_agreement_for`] answers that too,
/// for [`triangulate_face_agreed`].
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if the
/// deflection is unusable; a face that will not draw asks for nothing
/// rather than failing the shape.
pub fn edge_chords_for(
    model: &Model,
    shape: &Shape,
    deflection: Deflection,
    tol: Tolerances,
) -> OgeomResult<EdgeChords> {
    deflection.validate()?;
    let faces: Vec<Shape> =
        ogeom_topo::explore(model, shape, ogeom_topo::Filter::OfType(ShapeType::Face))?;
    Ok(first_pass(model, &faces, deflection, None, tol)?.finer)
}

/// As [`triangulate_face`], with the edge chords the shape agreed on (the
/// answer of [`edge_chords_for`]), so the face's boundary matches its
/// neighbours' point for point along every edge the map names.
///
/// The agreement already holds every refinement the face's own boundary
/// asked for, so the face is drawn to it and left there, as the
/// whole-shape triangulation leaves it: refining alone past the agreed
/// chord, as [`triangulate_face`] would, is what the neighbours cannot
/// follow.
///
/// A face whose triangles turn against it beside a loose vertex is refused
/// here, where [`triangulate`] draws the faces round that vertex without
/// their edges' steps; [`triangulate_face_agreed`] draws it as
/// [`triangulate`] does.
///
/// # Errors
///
/// As [`triangulate_face`].
pub fn triangulate_face_with(
    model: &Model,
    face: &Shape,
    deflection: Deflection,
    chords: &EdgeChords,
    tol: Tolerances,
) -> OgeomResult<Triangulation> {
    triangulate_with(
        model,
        face,
        deflection,
        Some(chords),
        &Unstepped::default(),
        None,
        tol,
    )
}

/// What the faces below a shape agree on to be meshed one at a time and
/// still meet: the chord each shared edge is drawn to, and the loose
/// vertices whose edges take no step in beside them.
///
/// What [`edge_agreement_for`] answers, for [`triangulate_face_agreed`].
#[derive(Debug, Clone, Default)]
#[non_exhaustive]
pub struct EdgeAgreement {
    /// The chord each edge is drawn to: the chords the faces settled on in
    /// drawing the welded mesh, which can be finer than [`edge_chords_for`]'s
    /// first answer.
    pub chords: EdgeChords,
    unstepped: Unstepped,
}

/// The agreement the faces below `shape` draw to, as [`triangulate`] draws
/// them: the chords the faces were drawn to in the welded mesh, and the
/// loose vertices the faces round them draw without
/// their edges' steps where a step turns a triangle against a face.
///
/// It costs a draw of the whole shape, as [`triangulate`] does.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if the
/// deflection is unusable; a face that will not draw asks for nothing
/// rather than failing the shape.
pub fn edge_agreement_for(
    model: &Model,
    shape: &Shape,
    deflection: Deflection,
    tol: Tolerances,
) -> OgeomResult<EdgeAgreement> {
    deflection.validate()?;
    let faces: Vec<Shape> =
        ogeom_topo::explore(model, shape, ogeom_topo::Filter::OfType(ShapeType::Face))?;
    Ok(face_meshes(model, &faces, deflection, None, tol)?.2)
}

/// As [`triangulate_face_with`], to the agreement [`edge_agreement_for`]
/// answers, so the face is drawn as [`triangulate`] draws it, beside a
/// loose vertex too.
///
/// # Errors
///
/// As [`triangulate_face`].
pub fn triangulate_face_agreed(
    model: &Model,
    face: &Shape,
    deflection: Deflection,
    agreement: &EdgeAgreement,
    tol: Tolerances,
) -> OgeomResult<Triangulation> {
    triangulate_with(
        model,
        face,
        deflection,
        Some(&agreement.chords),
        &agreement.unstepped,
        None,
        tol,
    )
}

/// A face's trimming boundary, in its surface's parameter space.
///
/// The outer wire first, then any holes, each as a closed ring of `(u, v)`
/// points with no repeated closing point. A face with no wires covers its
/// surface's whole domain, and gets that rectangle as its boundary.
///
/// Public because parameter-space trimming is not only the triangulator's
/// concern: classifying a point against a face, splitting a face in a boolean,
/// and hidden-line removal all ask the same question of the same rings, and
/// each deriving them separately would be three chances to disagree.
///
/// Unsized, the rings keep to `deflection` in the face's own frame, before
/// its placement: callers measure a ring's sag against the chord on the
/// unplaced surface. With [`Deflection::min_edge`] or
/// [`Deflection::max_edge`] set, the chord and lengths are read where the
/// face stands, as [`triangulate_face`] draws a sized border.
///
/// # Errors
///
/// As [`triangulate_face`].
pub fn face_boundary(
    model: &Model,
    face: &Shape,
    deflection: Deflection,
    tol: Tolerances,
) -> OgeomResult<Vec<Vec<Point2>>> {
    drawn_boundary(model, face, deflection, false, tol)
}

/// The period each chart direction of `surface` comes back on itself by:
/// the domain's span where the surface repeats or closes on itself that
/// way, as evaluation wraps a parameter past the domain.
///
/// The rings [`face_boundary`] draws may stand a period over wherever this
/// is `Some`: the walk keeps a ring continuous across the join. A reader
/// placing a chart point against them carries it by the same periods.
/// Closure on a spline is a walk down its control net, so a reader asking
/// about many points reads this once.
#[doc(hidden)]
#[must_use]
pub fn chart_periods(surface: &SurfaceGeometry, tol: Tolerances) -> (Option<f64>, Option<f64>) {
    let ((ua, ub), (va, vb)) = surface.domain();
    let wraps = |periodic: bool, closed: &dyn Fn() -> bool, lo: f64, hi: f64| {
        (hi > lo && (periodic || closed())).then_some(hi - lo)
    };
    (
        wraps(
            surface.is_periodic_u(),
            &|| surface.is_closed_u(tol),
            ua,
            ub,
        ),
        wraps(
            surface.is_periodic_v(),
            &|| surface.is_closed_v(tol),
            va,
            vb,
        ),
    )
}

/// [`face_boundary`], each ring keeping within the chord of its edges in
/// the chart too, read in space through the surface's tangent scales: a
/// point on an edge then lies within the chord of its ring however much
/// more the edge bends in the chart than in space.
///
/// The rings to place points against. [`face_boundary`]'s are drawn at the
/// points a mesh welds its faces along, and keep to their edges in space
/// only: a parabola where a cone meets a plane drafted as the cone is bends
/// little in space and much in the cone's chart, and its ring stands off it
/// there by more than the chord.
///
/// # Errors
///
/// As [`face_boundary`].
pub fn face_boundary_in_chart(
    model: &Model,
    face: &Shape,
    deflection: Deflection,
    tol: Tolerances,
) -> OgeomResult<Vec<Vec<Point2>>> {
    drawn_boundary(model, face, deflection, true, tol)
}

/// [`face_boundary_in_chart`] where every edge's polyline honours the
/// deflection, and `None` where a segment ceiling or length floor stopped
/// refinement, or a span of an edge's pcurve has no bound to hold it:
/// rings that keep within the chord are what a point can be placed
/// against at that chord. Each chart chord is held by its pcurve's hull,
/// its distances read through the largest tangent lengths the surface has
/// over the hull's box, so a lobe the pcurve makes between two samples is
/// drawn. A span with no such bound is drawn as a reading at its points
/// finds it, and the rings are then reported `None`.
///
/// # Errors
///
/// As [`face_boundary`].
pub fn face_boundary_in_chart_met(
    model: &Model,
    face: &Shape,
    deflection: Deflection,
    tol: Tolerances,
) -> OgeomResult<Option<Vec<Vec<Point2>>>> {
    Ok(face_boundary_in_chart_held(model, face, deflection, tol)?.ok())
}

/// [`face_boundary_in_chart_met`], naming what stopped the rings short of
/// the deflection where they are not met.
///
/// # Errors
///
/// As [`face_boundary`].
#[doc(hidden)]
pub fn face_boundary_in_chart_held(
    model: &Model,
    face: &Shape,
    deflection: Deflection,
    tol: Tolerances,
) -> OgeomResult<Result<Vec<Vec<Point2>>, RingShortfall>> {
    let drawn = drawn_trimming(model, face, deflection, true, tol)?;
    Ok(match (drawn.met, drawn.shortfall) {
        (true, _) => Ok(drawn.rings),
        (false, shortfall) => Err(shortfall.unwrap_or(RingShortfall::Ceiling)),
    })
}

/// [`face_boundary`], or with `in_chart` [`face_boundary_in_chart`].
fn drawn_boundary(
    model: &Model,
    face: &Shape,
    deflection: Deflection,
    in_chart: bool,
    tol: Tolerances,
) -> OgeomResult<Vec<Vec<Point2>>> {
    Ok(drawn_trimming(model, face, deflection, in_chart, tol)?.rings)
}

fn drawn_trimming(
    model: &Model,
    face: &Shape,
    deflection: Deflection,
    in_chart: bool,
    tol: Tolerances,
) -> OgeomResult<Trimming> {
    deflection.validate()?;
    if model.kind_of(face)? != ShapeType::Face {
        ogeom_bail!(Construction, "expected a face");
    }
    let Some(node) = model.node(face) else {
        ogeom_bail!(Dangling, "face is not in this model");
    };
    let NodeData::Face(data) = node.data() else {
        ogeom_bail!(Construction, "face node holds no face data");
    };
    let Some(surface) = model.geometry().surface(data.surface) else {
        ogeom_bail!(Dangling, "face refers to a surface not in this model");
    };

    trimming_rings(
        model,
        face,
        data.surface,
        surface,
        deflection,
        &EdgeChords::new(),
        &Unstepped::default(),
        in_chart,
        tol,
    )
}

/// The chord each edge is to be drawn to, by edge node index, where a face
/// wants its edges finer than the caller's chord: what every face sharing
/// an edge has to agree on, or their meshes disagree along it.
///
/// Keyed by the edge's node, so both faces bounding it look the same value
/// up and sample it identically. Absent means the caller's own chord.
#[allow(
    clippy::disallowed_types,
    reason = "public type; a std map keeps the API"
)]
pub type EdgeChords = std::collections::HashMap<u32, f64>;

/// The vertices, by node index, whose edges take no step in beside them.
///
/// An edge steps in from a loose vertex so the faces round it stay on
/// their surfaces. Where the step still folds a face's outline, so that a
/// triangle beside the vertex turns against the face on its last pass,
/// every face holding the vertex is drawn again without it: each edge's
/// end then runs straight to the vertex, the same in every face along it,
/// and the faces tilt toward the vertex within its tolerance instead.
pub(crate) type Unstepped = ogeom_core::FastSet<u32>;

/// One wire's trimming ring on a face whose chart neither repeats nor
/// closes on itself, as [`face_boundary_in_chart`] draws it among the
/// face's other rings; `None` where the wire leaves no ring there.
///
/// On such a chart each ring is drawn from its own wire alone, so a caller
/// asking about a few holes of a face with hundreds draws only those. The
/// one ring drawn differently is a slit (a wire walking out and back along
/// the same vertices, thinner than a micron), which [`face_boundary`] drops
/// unless it is the face's largest ring:
/// `largest` says whether this wire's ring is that one.
///
/// # Errors
///
/// As [`face_boundary`],
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) where
/// the face's surface repeats or closes in either chart direction, and
/// [`OgeomError::NotDone`](ogeom_core::OgeomError::NotDone) where the ring
/// does not keep within the chord of its edges in the chart, as
/// [`face_boundary_in_chart_met`] would report.
pub fn open_chart_ring(
    model: &Model,
    face: &Shape,
    wire: &Shape,
    largest: bool,
    deflection: Deflection,
    tol: Tolerances,
) -> OgeomResult<Option<Vec<Point2>>> {
    match open_chart_ring_held(model, face, wire, largest, deflection, tol)? {
        Ok(ring) => Ok(ring),
        Err(shortfall) => ogeom_bail!(
            NotDone,
            "a trim's ring could not be held within the chord: {}",
            shortfall_reason(shortfall)
        ),
    }
}

/// What a [`RingShortfall`] says stopped a ring, for a refusal.
#[doc(hidden)]
#[must_use]
pub fn shortfall_reason(shortfall: RingShortfall) -> &'static str {
    match shortfall {
        RingShortfall::Ceiling => "the segment ceiling stopped its refinement",
        RingShortfall::Floor => "the length floor stopped a split",
        RingShortfall::Unbounded => {
            "a span of an edge's pcurve has no hull, or its surface no bound on its \
             tangent lengths there, to hold it"
        }
    }
}

/// [`open_chart_ring`], naming what stopped the ring short of the
/// deflection instead of refusing.
///
/// # Errors
///
/// As [`open_chart_ring`], but for the ring's shortfall.
#[doc(hidden)]
pub fn open_chart_ring_held(
    model: &Model,
    face: &Shape,
    wire: &Shape,
    largest: bool,
    deflection: Deflection,
    tol: Tolerances,
) -> OgeomResult<Result<Option<Vec<Point2>>, RingShortfall>> {
    use ogeom_geom::Surface as _;
    deflection.validate()?;
    let Some(NodeData::Face(data)) = model.node(face).map(|n| n.data()) else {
        ogeom_bail!(Construction, "expected a face");
    };
    let Some(surface) = model.geometry().surface(data.surface) else {
        ogeom_bail!(Dangling, "face refers to a surface not in this model");
    };
    if surface.is_periodic_u()
        || surface.is_periodic_v()
        || surface.is_closed_u(tol)
        || surface.is_closed_v(tol)
    {
        ogeom_bail!(
            Construction,
            "a chart that repeats or closes draws its rings together"
        );
    }
    let placement = face.transform(model.datums())?;
    let (mut ring, mut anchors, met, ..) = boundary_ring(
        model,
        wire,
        data.surface,
        (&placement, &placement.inverse()?),
        deflection,
        &EdgeChords::new(),
        &Unstepped::default(),
        true,
        tol,
    )?;
    if let Some(shortfall) = met.named() {
        return Ok(Err(shortfall));
    }
    if ring.len() < 3 {
        return Ok(Ok(None));
    }
    collapse_close_points(&mut ring, &mut anchors, tol.confusion());
    let reach = chart_reach(&ring);
    merge_near_duplicates(&mut ring, &mut anchors, reach, tol.confusion())?;
    remove_spikes(&mut ring, &mut anchors, reach, tol.confusion())?;
    if ring.len() < 3 || anchors.len() < 3 || (!largest && is_slit(model, wire, &anchors, tol)?) {
        return Ok(Ok(None));
    }
    Ok(Ok(Some(ring)))
}

/// Whether a point in parameter space lies inside the region `rings` bound.
///
/// Even-odd winding: inside the outer ring and outside every hole. The rings
/// come from wires whose direction already encodes outer from inner, but
/// counting crossings does not depend on that being right, which makes it
/// robust to a wire that was built the wrong way round.
///
/// Says nothing about a point *on* a ring: the crossing count of a boundary
/// point is whichever side rounding puts it. A caller that cares has to measure
/// its distance to the boundary and decide, which is what classification does.
///
/// Decided with exact predicates. See [`inside_boundary_with`].
#[must_use]
pub fn inside_boundary(rings: &[Vec<Point2>], p: Point2) -> bool {
    inside_boundary_with::<Exact>(rings, p)
}

/// As [`inside_boundary`], with the predicate implementation named.
///
/// This is the seam `docs/DATA_MODEL.md` §9 describes, and it is here rather
/// than anywhere else because this is where the *combinatorial* decision is.
/// Whether a point is inside a ring is not a measurement that can be a little
/// wrong: it decides whether a triangle is kept or dropped, so an error near a
/// boundary is a hole in the mesh rather than a slightly misplaced one.
///
/// The naive form divides to find where an edge crosses the sampling ray, and
/// that division cancels catastrophically for a point nearly on the edge.
/// `orient2d` answers the same question with no division at all, and
/// [`Exact`] answers it correctly however close the point is.
#[must_use]
pub fn inside_boundary_with<P: Predicates>(rings: &[Vec<Point2>], p: Point2) -> bool {
    let mut inside = false;
    for ring in rings {
        if crosses_odd_times::<P>(ring, p) {
            inside = !inside;
        }
    }
    inside
}

/// The unit normal of a triangle, or `None` if it is degenerate.
#[must_use]
pub fn triangle_normal(a: Point, b: Point, c: Point, tol: Tolerances) -> Option<Direction> {
    Direction::from_cross(b - a, c - a, tol).ok()
}

/// Discretize an edge into a polyline in space, for display or coarse queries.
///
/// # Errors
///
/// As [`discretize`](crate::discretize()).
pub fn polyline_of_edge(
    model: &Model,
    edge: &Shape,
    deflection: Deflection,
    tol: Tolerances,
) -> OgeomResult<Vec<Point>> {
    deflection.validate()?;
    if model.kind_of(edge)? != ShapeType::Edge {
        ogeom_bail!(Construction, "expected an edge");
    }
    let Some(node) = model.node(edge) else {
        ogeom_bail!(Dangling, "edge is not in this model");
    };
    let NodeData::Edge(data) = node.data() else {
        ogeom_bail!(Construction, "edge node holds no edge data");
    };
    let Some((line, _)) = edge_polyline(model, edge, data, deflection, tol)? else {
        return Ok(Vec::new());
    };
    let placement = edge.transform(model.datums())?;
    let mut points: Vec<Point> = line.points.iter().map(|p| placement.apply(*p)).collect();
    deflection.check_lengths(&points)?;
    if edge.orientation() == Orientation::Reversed {
        points.reverse();
    }
    Ok(points)
}

pub(crate) fn edge_settings(model: &Model, edge: &Shape, deflection: Deflection) -> Deflection {
    if deflection.sized() {
        in_own_frame(model, edge, deflection)
    } else {
        deflection
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests;

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod predicate_tests;
