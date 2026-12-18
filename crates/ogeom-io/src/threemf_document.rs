//! 3MF from and to a document: its parts' solids as the package's objects,
//! with the colours the document gives them and their faces.
//!
//! The writer meshes each placed solid once and writes it through
//! [`write_3mf`](crate::threemf::write_3mf), one build item per
//! occurrence in its colour: the solid's colour as the
//! object's base material, and, where a face shows a colour of its own,
//! every triangle's face colour in a colour group. The reader (feature
//! `threemf-document`) reads the package as
//! [`read_3mf`](crate::threemf::read_3mf) does, rebuilds each part object
//! as solids from its mesh by the format's fill rule, and gives each
//! rebuilt face the colour its triangles show.

use ogeom_core::{FastMap, FastSet, OgeomResult, Tolerances};
use ogeom_doc::{Colour, Document, ProductId};
use ogeom_math::GeneralTransform;
use ogeom_mesh::Deflection;
use ogeom_topo::{Filter, Shape, ShapeType, Triangulation};

use crate::threemf::{Extra, Object, ObjectType, write_3mf_with};

/// The colour a triangle is written with where neither its face nor its
/// solid has one, in an object some of whose faces do: the format gives
/// every triangle of such an object a colour. Where the solid has none, it
/// is also the object's default, written as a base material the reader
/// knows stands for no colour.
const UNCOLOURED: [f64; 4] = [0.8, 0.8, 0.8, 1.0];

const fn rgba(colour: Colour) -> [f64; 4] {
    [colour.r, colour.g, colour.b, colour.a]
}

/// One object to write: its mesh, its name, its colour and its triangles',
/// and what [`write_3mf_with`] writes of it past those.
struct Body {
    mesh: Triangulation,
    name: String,
    colour: Option<[f64; 4]>,
    colours: Option<Vec<[f64; 4]>>,
    extra: Extra,
    /// Where each further occurrence of the same part, in the same colour,
    /// places the mesh: the motion from the first occurrence to it.
    placements: Vec<GeneralTransform>,
}

/// Occurrences can share a mesh only within a part, colour and handedness.
type Placed = (ProductId, Option<[u64; 4]>, bool);

/// How far the determinant of a motion between two placements may stray
/// from one and the motion still be taken for a rotation and a
/// translation: a rotation written to six decimals is off by about this
/// much.
const RIGID: f64 = 1e-6;

/// Write a document's parts as a 3MF package: one object per solid of each
/// placed part, meshed to `deflection` where its first occurrence places
/// it, and one surface object of each placed part's faces that bound no
/// solid, per occurrence.
///
/// Occurrences of the same part in the same colour and handedness share
/// the first occurrence's mesh when a rotation and translation carry it
/// to the new placement. Scaled copies are meshed at their own size.
/// Mirrored copies share a separate mesh so no item reverses the winding.
/// Items are grouped by object, in occurrence order within each group.
///
/// An object's colour is its solid's as the document resolves it in that
/// occurrence (the instance's, else the solid's own, else the part's), and
/// is written as a base material. Where a face shows a colour other than
/// its solid's, every triangle takes its face's colour (the instance's,
/// else the face's own, else the solid's), written as a colour group; a
/// triangle with no colour at all then takes a light grey, since the
/// format colours every triangle of such an object. Where the solid has
/// no colour, the object's default is that grey as a base material named
/// `ogeom:uncoloured`, which [`read_3mf_document`] reads as no colour.
/// Objects are named after the solid's name in the document, else the
/// occurrence's path; the surface object after the path with `/faces`.
/// [`write_3mf_document_reported`] also says what is left out.
///
/// # Errors
///
/// What meshing a solid or a face raises, and what writing the package
/// raises.
pub fn write_3mf_document(
    document: &Document,
    deflection: Deflection,
    tol: Tolerances,
) -> OgeomResult<Vec<u8>> {
    write_3mf_document_reported(document, deflection, tol).map(|written| written.bytes)
}

/// A written 3MF package, and what the writer left out of it.
#[derive(Debug, Clone, Default)]
#[non_exhaustive]
pub struct ThreeMfDocumentExport {
    /// The package.
    pub bytes: Vec<u8>,
    /// One line per solid that meshes to no triangles, and per occurrence
    /// holding edges that bound no face or vertices on no edge: 3MF holds
    /// triangles only, so these are not in the package.
    pub warnings: Vec<String>,
}

/// Write a document as [`write_3mf_document`] does, saying what it left
/// out.
///
/// # Errors
///
/// As [`write_3mf_document`].
pub fn write_3mf_document_reported(
    document: &Document,
    deflection: Deflection,
    tol: Tolerances,
) -> OgeomResult<ThreeMfDocumentExport> {
    let model = document.model();
    let mut bodies: Vec<Body> = Vec::new();
    let mut warnings: Vec<String> = Vec::new();
    let mut placed: FastMap<Placed, (GeneralTransform, Vec<Option<usize>>)> = FastMap::default();
    for root in document.roots() {
        for occurrence in document.occurrences_of(root)? {
            let here = GeneralTransform::from(occurrence.shape.transform(model.datums())?);
            let key = (
                occurrence.part,
                occurrence.colour.map(|c| rgba(c).map(f64::to_bits)),
                here.linear.determinant() < 0.0,
            );
            let in_faces = |kind: ShapeType| -> OgeomResult<FastSet<ogeom_topo::TShapeId>> {
                let mut held = FastSet::default();
                for face in ogeom_topo::explore_unique(model, &occurrence.shape, ShapeType::Face)? {
                    for s in ogeom_topo::explore_unique(model, &face, kind)? {
                        held.insert(s.node());
                    }
                }
                Ok(held)
            };
            let bounding_edges = in_faces(ShapeType::Edge)?;
            let edges = ogeom_topo::explore_unique(model, &occurrence.shape, ShapeType::Edge)?;
            let loose_edges = edges
                .iter()
                .filter(|e| !bounding_edges.contains(&e.node()))
                .count();
            let mut on_edges: FastSet<ogeom_topo::TShapeId> = FastSet::default();
            for edge in &edges {
                for v in ogeom_topo::explore_unique(model, edge, ShapeType::Vertex)? {
                    on_edges.insert(v.node());
                }
            }
            let lone_vertices =
                ogeom_topo::explore_unique(model, &occurrence.shape, ShapeType::Vertex)?
                    .iter()
                    .filter(|v| !on_edges.contains(&v.node()))
                    .count();
            if loose_edges > 0 {
                warnings.push(format!(
                    "{}: {loose_edges} edge(s) bound no face and are left out; 3MF holds \
                     triangles only",
                    occurrence.path
                ));
            }
            if lone_vertices > 0 {
                warnings.push(format!(
                    "{}: {lone_vertices} vertex(es) lie on no edge and are left out; 3MF holds \
                     triangles only",
                    occurrence.path
                ));
            }
            let solids =
                ogeom_topo::explore(model, &occurrence.shape, Filter::OfType(ShapeType::Solid))?;
            let mut bounding: FastSet<ogeom_topo::TShapeId> = FastSet::default();
            for solid in &solids {
                for face in ogeom_topo::explore_unique(model, solid, ShapeType::Face)? {
                    bounding.insert(face.node());
                }
            }
            let several = solids.len() > 1;
            let name_of = |k: usize, solid: &Shape| {
                document.name_of(solid).map_or_else(
                    || {
                        if several {
                            format!("{}/{}", occurrence.path, k + 1)
                        } else {
                            occurrence.path.clone()
                        }
                    },
                    str::to_owned,
                )
            };
            let empty =
                |name: &str| format!("{name}: the solid meshes to no triangles and is left out");
            // Scaling a mesh would scale its deviation from the surface too.
            let shared = placed.get(&key).and_then(|(first, slots)| {
                let inverse = match first.inverse() {
                    Ok(inverse) => inverse,
                    Err(e) => {
                        warnings.push(format!(
                            "{}: cannot invert the first placement ({e}); meshed separately",
                            occurrence.path
                        ));
                        return None;
                    }
                };
                let carry = here * inverse;
                ((carry.linear.determinant() - 1.0).abs() <= RIGID).then_some((carry, slots))
            });
            let mut slots = Vec::new();
            for (k, solid) in solids.iter().enumerate() {
                if let Some((carry, previous)) = shared {
                    // The same part has the same solids, including any
                    // that produced no triangles at the first placement.
                    match previous[k] {
                        Some(slot) => bodies[slot].placements.push(carry),
                        None => warnings.push(empty(&name_of(k, solid))),
                    }
                    continue;
                }
                let welded =
                    ogeom_mesh::triangulate_with_faces(model, solid, deflection, None, tol)?;
                let name = name_of(k, solid);
                if welded.mesh.triangles.is_empty() {
                    warnings.push(empty(&name));
                    slots.push(None);
                    continue;
                }
                slots.push(Some(bodies.len()));
                let colour = document
                    .resolved_occurrence_colour(&occurrence, solid)
                    .map(rgba);
                let faces: Vec<Option<[f64; 4]>> = welded
                    .faces
                    .iter()
                    .map(|(face, _)| {
                        occurrence
                            .colour
                            .or_else(|| document.colour_of(face))
                            .map(rgba)
                            .or(colour)
                    })
                    .collect();
                bodies.push(body(
                    welded.mesh,
                    &welded.triangle_faces,
                    &faces,
                    colour,
                    name,
                    ObjectType::Model,
                ));
            }
            if !slots.is_empty() {
                placed.entry(key).or_insert((here, slots));
            }
            // Faces that bound no solid: a sheet beside the solids, or a
            // part that is only a shell. They are not material, so they go
            // to one object of the type for meshes that are not.
            let loose: Vec<Shape> =
                ogeom_topo::explore_unique(model, &occurrence.shape, ShapeType::Face)?
                    .into_iter()
                    .filter(|face| !bounding.contains(&face.node()))
                    .collect();
            if loose.is_empty() {
                continue;
            }
            let colour = document
                .resolved_occurrence_colour(&occurrence, &occurrence.shape)
                .map(rgba);
            let mut mesh = Triangulation::new();
            let mut triangle_faces: Vec<u32> = Vec::new();
            let mut faces: Vec<Option<[f64; 4]>> = Vec::new();
            for face in &loose {
                let drawn = ogeom_mesh::triangulate_with_faces(model, face, deflection, None, tol)?;
                let fits = |held: usize, more: usize| {
                    u32::try_from(held).ok().filter(|&h| {
                        u32::try_from(more)
                            .ok()
                            .and_then(|m| h.checked_add(m))
                            .is_some()
                    })
                };
                let (Some(base), Some(first)) = (
                    fits(mesh.positions.len(), drawn.mesh.positions.len()),
                    fits(faces.len(), drawn.faces.len()),
                ) else {
                    ogeom_core::ogeom_bail!(
                        Construction,
                        "the sheets of {} hold more points or faces than 32 bits number",
                        occurrence.path
                    );
                };
                mesh.positions.extend(drawn.mesh.positions);
                mesh.triangles
                    .extend(drawn.mesh.triangles.iter().map(|t| t.map(|v| base + v)));
                triangle_faces.extend(drawn.triangle_faces.iter().map(|f| first + f));
                faces.extend(drawn.faces.iter().map(|(face, _)| {
                    occurrence
                        .colour
                        .or_else(|| document.colour_of(face))
                        .map(rgba)
                        .or(colour)
                }));
            }
            if !mesh.triangles.is_empty() {
                bodies.push(body(
                    mesh,
                    &triangle_faces,
                    &faces,
                    colour,
                    format!("{}/faces", occurrence.path),
                    ObjectType::Surface,
                ));
            }
        }
    }
    let objects: Vec<Object<'_>> = bodies
        .iter()
        .map(|body| Object {
            name: Some(body.name.clone()),
            colour: body.colour,
            colours: body.colours.clone(),
            // Placed more than once: the first where the mesh lies.
            placements: if body.placements.is_empty() {
                Vec::new()
            } else {
                std::iter::once(GeneralTransform::IDENTITY)
                    .chain(body.placements.iter().copied())
                    .collect()
            },
            ..Object::new(&body.mesh)
        })
        .collect();
    let extras: Vec<Extra> = bodies.iter().map(|b| b.extra.clone()).collect();
    Ok(ThreeMfDocumentExport {
        bytes: write_3mf_with(&objects, &extras)?,
        warnings,
    })
}

/// An object of `mesh`, its triangles coloured by `faces` through
/// `triangle_faces` where any face shows a colour other than `colour`.
fn body(
    mesh: Triangulation,
    triangle_faces: &[u32],
    faces: &[Option<[f64; 4]>],
    colour: Option<[f64; 4]>,
    name: String,
    object_type: ObjectType,
) -> Body {
    let painted = faces.iter().any(|c| *c != colour);
    let colours = painted.then(|| {
        triangle_faces
            .iter()
            .map(|&f| {
                faces
                    .get(f as usize)
                    .copied()
                    .flatten()
                    .unwrap_or(UNCOLOURED)
            })
            .collect()
    });
    let unset = painted && colour.is_none();
    let bare = if unset {
        triangle_faces
            .iter()
            .map(|&f| faces.get(f as usize).copied().flatten().is_none())
            .collect()
    } else {
        Vec::new()
    };
    Body {
        mesh,
        name,
        colour: if unset { Some(UNCOLOURED) } else { colour },
        colours,
        placements: Vec::new(),
        extra: Extra {
            object_type,
            unset,
            bare,
        },
    }
}

#[cfg(feature = "threemf-document")]
pub use read::{ThreeMfDocumentImport, read_3mf_document, read_3mf_document_within};

#[cfg(feature = "threemf-document")]
mod read {
    use ogeom_core::{FastMap, OgeomResult, Tolerances};
    use ogeom_doc::{Colour, Document};
    use ogeom_math::{GeneralTransform, Point, Transform};
    use ogeom_mesh::{Bvh, Deflection};
    use ogeom_recon::{MeshRegions, MeshSolidOptions, RegionId};
    use ogeom_topo::{Filter, Model, Shape, ShapeType, Triangulation};

    use super::RIGID;
    use crate::mesh_read::MeshColours;
    use crate::threemf::{
        ObjectRole, ObjectType, Read, ThreeMfLimits, ThreeMfObject, read_3mf_with,
    };

    /// The share of a face's sampled points whose source triangles must
    /// show one colour for the face to take it. The rebuild keeps triangles
    /// of different colours in different faces, so a face disagrees with
    /// itself only near its border, where a point may find a neighbour's
    /// triangle nearest across a crease the rebuilt surface rounds.
    const AGREEING: f64 = 0.9;

    /// The most points a face is sampled at.
    const SAMPLES: usize = 64;

    /// What [`read_3mf_document`] built.
    #[derive(Debug)]
    #[non_exhaustive]
    pub struct ThreeMfDocumentImport {
        /// One part per object rebuilt, named after the object, coloured
        /// as the object is and its faces as their triangles are; a part
        /// several build items place rigidly is a root assembly of its
        /// occurrences.
        pub document: Document,
        /// The solids rebuilt, once per part however often it is placed,
        /// in the first placement: each closed piece of the objects' part
        /// volumes, those that overlap fused and the cavities and negative
        /// volumes in them cut away.
        pub solids: Vec<Shape>,
        /// The shells kept: the pieces of the objects' part volumes that
        /// do not close, and surface objects.
        pub shells: Vec<Shape>,
        /// The objects not rebuilt, each with why: objects that are not
        /// parts, empty meshes, coordinates that are not finite numbers,
        /// and meshes no solid or shell could be rebuilt from.
        pub dropped: Vec<String>,
        /// What reading the package and rebuilding its objects found.
        pub warnings: Vec<String>,
    }

    /// The motion carrying the mesh `first` places onto where `then`
    /// places it, `then` after the inverse of `first`, where it is a
    /// rotation and a translation to within [`RIGID`]: no mirror, scale
    /// or shear beyond the rounding of a six-decimal rotation.
    fn rigid_motion(first: &GeneralTransform, then: &GeneralTransform) -> Option<Transform> {
        let carry = *then * first.inverse().ok()?;
        let unit = (carry.linear.determinant() - 1.0).abs() <= RIGID;
        carry.to_similarity(RIGID).filter(|_| unit)
    }

    /// A colour as eight bits a channel, the precision the format writes.
    fn key(c: [f64; 4]) -> [u8; 4] {
        #[allow(
            clippy::cast_possible_truncation,
            clippy::cast_sign_loss,
            reason = "clamped to [0, 255] before the cast"
        )]
        c.map(|x| (x.clamp(0.0, 1.0) * 255.0).round() as u8)
    }

    /// A triangle's colour where its corners agree.
    fn triangle_colour(
        colours: &MeshColours,
        mesh: &Triangulation,
        triangle: usize,
    ) -> Option<[f64; 4]> {
        let first = colours.at(mesh, triangle, 0)?;
        (1..3)
            .all(|k| {
                colours
                    .at(mesh, triangle, k)
                    .is_some_and(|c| key(c) == key(first))
            })
            .then_some(first)
    }

    /// The source a rebuilt face's colour is read from: each triangle's
    /// colour, and a tree over the triangles.
    struct Source<'a> {
        colours: &'a [Option<[f64; 4]>],
        bvh: Bvh,
    }

    /// The colour most of `face`'s sampled points find on their nearest
    /// source triangle, where at least [`AGREEING`] of them do; `Err` with
    /// how many colours they found where they disagree.
    fn face_colour(
        model: &Model,
        face: &Shape,
        source: &Source<'_>,
        chord: f64,
        tol: Tolerances,
    ) -> OgeomResult<Result<Option<[f64; 4]>, usize>> {
        let Ok(deflection) = Deflection::with_chord(chord) else {
            return Ok(Ok(None));
        };
        let drawn = ogeom_mesh::triangulate_face(model, face, deflection, tol)?;
        let n = drawn.triangles.len();
        if n == 0 {
            return Ok(Ok(None));
        }
        let stride = n.div_ceil(SAMPLES);
        let mut votes: FastMap<[u8; 4], (usize, [f64; 4])> = FastMap::default();
        let mut cast = 0_usize;
        for t in drawn.triangles.iter().step_by(stride) {
            let [a, b, c] = t.map(|i| drawn.positions[i as usize]);
            let middle = Point::new(
                (a.x + b.x + c.x) / 3.0,
                (a.y + b.y + c.y) / 3.0,
                (a.z + b.z + c.z) / 3.0,
            );
            let Some(hit) = source.bvh.nearest(middle, f64::INFINITY) else {
                continue;
            };
            cast += 1;
            if let Some(colour) = source.colours.get(hit.triangle as usize).copied().flatten() {
                votes.entry(key(colour)).or_insert((0, colour)).0 += 1;
            }
        }
        let Some(&(count, colour)) = votes.values().max_by_key(|(count, _)| *count) else {
            return Ok(Ok(None));
        };
        #[allow(clippy::cast_precision_loss, reason = "counts of a few dozen")]
        if count as f64 >= AGREEING * cast as f64 {
            Ok(Ok(Some(colour)))
        } else {
            Ok(Err(votes.len()))
        }
    }

    /// The pieces of the triangles `of`: runs of them joined across shared
    /// sides, each with whether it closes (every side used twice) and the
    /// volume it bounds, positive where it is wound outward.
    fn pieces(mesh: &Triangulation, of: &[usize]) -> Vec<(Vec<usize>, bool, f64)> {
        let mut sides: FastMap<(u32, u32), Vec<usize>> = FastMap::default();
        for (k, &t) in of.iter().enumerate() {
            let [a, b, c] = mesh.triangles[t];
            for (p, q) in [(a, b), (b, c), (c, a)] {
                sides.entry((p.min(q), p.max(q))).or_default().push(k);
            }
        }
        let mut piece = vec![usize::MAX; of.len()];
        let mut out = Vec::new();
        for start in 0..of.len() {
            if piece[start] != usize::MAX {
                continue;
            }
            let id = out.len();
            piece[start] = id;
            let mut stack = vec![start];
            let mut members = Vec::new();
            while let Some(k) = stack.pop() {
                members.push(of[k]);
                let [a, b, c] = mesh.triangles[of[k]];
                for (p, q) in [(a, b), (b, c), (c, a)] {
                    for &o in &sides[&(p.min(q), p.max(q))] {
                        if piece[o] == usize::MAX {
                            piece[o] = id;
                            stack.push(o);
                        }
                    }
                }
            }
            members.sort_unstable();
            let closed = members.iter().all(|&t| {
                let [a, b, c] = mesh.triangles[t];
                [(a, b), (b, c), (c, a)]
                    .iter()
                    .all(|&(p, q)| sides[&(p.min(q), p.max(q))].len() == 2)
            });
            let o = mesh.positions[mesh.triangles[members[0]][0] as usize];
            let volume = members
                .iter()
                .map(|&t| {
                    let [a, b, c] = mesh.triangles[t].map(|v| mesh.positions[v as usize]);
                    (a - o).dot((b - o).cross(c - o)) / 6.0
                })
                .sum();
            out.push((members, closed, volume));
        }
        out
    }

    /// The triangles `of` as a mesh of their own, rewound where `flip`.
    fn sub_mesh(mesh: &Triangulation, of: &[usize], flip: bool) -> Triangulation {
        let mut out = Triangulation::new();
        out.positions.clone_from(&mesh.positions);
        out.triangles = of
            .iter()
            .map(|&t| {
                let [a, b, c] = mesh.triangles[t];
                if flip { [a, c, b] } else { [a, b, c] }
            })
            .collect();
        out
    }

    /// The bounding box of the triangles `of`.
    fn bounds(mesh: &Triangulation, of: &[usize]) -> (Point, Point) {
        let mut lo = Point::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
        let mut hi = Point::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
        for &t in of {
            for v in mesh.triangles[t] {
                let p = mesh.positions[v as usize];
                lo = Point::new(lo.x.min(p.x), lo.y.min(p.y), lo.z.min(p.z));
                hi = Point::new(hi.x.max(p.x), hi.y.max(p.y), hi.z.max(p.z));
            }
        }
        (lo, hi)
    }

    fn inside(inner: (Point, Point), outer: (Point, Point)) -> bool {
        inner.0.x >= outer.0.x
            && inner.0.y >= outer.0.y
            && inner.0.z >= outer.0.z
            && inner.1.x <= outer.1.x
            && inner.1.y <= outer.1.y
            && inner.1.z <= outer.1.z
    }

    fn overlap(a: (Point, Point), b: (Point, Point)) -> bool {
        a.0.x <= b.1.x
            && b.0.x <= a.1.x
            && a.0.y <= b.1.y
            && b.0.y <= a.1.y
            && a.0.z <= b.1.z
            && b.0.z <= a.1.z
    }

    /// Split each region holding triangles of different colours along the
    /// borders between them, so no face of the build joins two colours:
    /// a small face coloured apart on a large plane stays its own.
    /// Returns whether every region came out of one colour.
    fn split_by_colour(regions: &mut MeshRegions, colour_of: &[Option<[u8; 4]>]) -> bool {
        let triangles = regions.triangles().to_vec();
        let colour = |t: usize| colour_of.get(t).copied().flatten();
        // Each split takes one border; a region of n colours takes at
        // least n - 1, and none is tried twice in a pass that fails.
        for _ in 0..4 * triangles.len().max(1) {
            let mut split = false;
            let mut mixed = false;
            for id in regions.ids() {
                let Some(region) = regions.region(id) else {
                    continue;
                };
                let first = colour(region.triangles[0]);
                if region.triangles.iter().all(|&t| colour(t) == first) {
                    continue;
                }
                mixed = true;
                for path in borders(&triangles, &region.triangles, &colour) {
                    if cut(regions, id, &path) {
                        split = true;
                        break;
                    }
                }
                if split {
                    break;
                }
            }
            if !mixed {
                return true;
            }
            if !split {
                return false;
            }
        }
        false
    }

    fn cut(regions: &mut MeshRegions, id: RegionId, path: &[u32]) -> bool {
        regions.split(id, path).is_ok()
    }

    /// The borders between triangles of different colours inside one
    /// region, as paths of vertices: each run from an end (a vertex where
    /// the borders do not simply pass through) to the next, or a loop that
    /// comes back to where it started.
    fn borders(
        triangles: &[[u32; 3]],
        members: &[usize],
        colour: &dyn Fn(usize) -> Option<[u8; 4]>,
    ) -> Vec<Vec<u32>> {
        let mut sides: FastMap<(u32, u32), Vec<usize>> = FastMap::default();
        for &t in members {
            let [a, b, c] = triangles[t];
            for (p, q) in [(a, b), (b, c), (c, a)] {
                sides.entry((p.min(q), p.max(q))).or_default().push(t);
            }
        }
        let mut next: FastMap<u32, Vec<u32>> = FastMap::default();
        let mut border: Vec<(u32, u32)> = sides
            .iter()
            .filter(|(_, ts)| ts.len() == 2 && colour(ts[0]) != colour(ts[1]))
            .map(|(&e, _)| e)
            .collect();
        border.sort_unstable();
        for &(p, q) in &border {
            next.entry(p).or_default().push(q);
            next.entry(q).or_default().push(p);
        }
        let mut used: ogeom_core::FastSet<(u32, u32)> = ogeom_core::FastSet::default();
        let mut paths = Vec::new();
        let mut ends: Vec<u32> = next
            .iter()
            .filter(|(_, n)| n.len() != 2)
            .map(|(&v, _)| v)
            .collect();
        ends.sort_unstable();
        let mut starts = ends.clone();
        starts.extend(border.iter().map(|e| e.0));
        for start in starts {
            while let Some(&first) = next[&start]
                .iter()
                .find(|&&w| !used.contains(&(start.min(w), start.max(w))))
            {
                let mut path = vec![start];
                let (mut at, mut to) = (start, first);
                loop {
                    used.insert((at.min(to), at.max(to)));
                    path.push(to);
                    if to == start || ends.contains(&to) {
                        break;
                    }
                    let Some(&after) = next[&to]
                        .iter()
                        .find(|&&w| !used.contains(&(to.min(w), to.max(w))))
                    else {
                        break;
                    };
                    (at, to) = (to, after);
                }
                paths.push(path);
            }
        }
        paths
    }

    /// The triangles `of` rebuilt, closed or not, their regions split by
    /// colour first.
    fn coloured_build(
        model: &mut Model,
        mesh: &Triangulation,
        colours: &[Option<[f64; 4]>],
        of: &[usize],
        flip: bool,
        mixed: &mut usize,
        tol: Tolerances,
    ) -> OgeomResult<ogeom_recon::MeshSolid> {
        let piece = sub_mesh(mesh, of, flip);
        let options = MeshSolidOptions::default();
        let mut regions = MeshRegions::find(&piece, &options, tol)?;
        // The regions list the triangles in their own order, by their
        // welded corners: each found triangle takes the colour of the
        // input triangle with the same three corners.
        let mut by_corners: FastMap<[u32; 3], Option<[u8; 4]>> = FastMap::default();
        for (k, &t) in of.iter().enumerate() {
            let corners = piece.triangles[k].map(|v| regions.vertex_of(v as usize));
            if let [Some(a), Some(b), Some(c)] = corners {
                let mut sorted = [a, b, c];
                sorted.sort_unstable();
                by_corners.insert(sorted, colours[t].map(key));
            }
        }
        let colour_of: Vec<Option<[u8; 4]>> = regions
            .triangles()
            .iter()
            .map(|t| {
                let mut sorted = *t;
                sorted.sort_unstable();
                by_corners.get(&sorted).copied().flatten()
            })
            .collect();
        if !split_by_colour(&mut regions, &colour_of) {
            *mixed += 1;
        }
        regions.build(model)
    }

    /// One closed piece rebuilt as a solid, its regions split by colour.
    /// `None` where it does not come out one solid.
    fn piece_solid(
        model: &mut Model,
        mesh: &Triangulation,
        colours: &[Option<[f64; 4]>],
        of: &[usize],
        flip: bool,
        mixed: &mut usize,
        tol: Tolerances,
    ) -> OgeomResult<Option<Shape>> {
        let built = coloured_build(model, mesh, colours, of, flip, mixed, tol)?;
        if !built.closed {
            return Ok(None);
        }
        let solids = ogeom_topo::explore(model, &built.shape, Filter::OfType(ShapeType::Solid))?;
        Ok(match solids.as_slice() {
            [one] => Some(one.clone()),
            _ => None,
        })
    }

    /// One object rebuilt: its name, its shape, its solids and shells, its
    /// colour unless that stands for none, and its faces' colours.
    struct Rebuilt {
        name: String,
        shape: Shape,
        solids: Vec<Shape>,
        shells: Vec<Shape>,
        colour: Option<[f64; 4]>,
        faces: Vec<(Shape, [f64; 4])>,
    }

    /// Why an object is not rebuilt, or what of it.
    enum Outcome {
        Rebuilt(Box<Rebuilt>),
        Dropped(String),
    }

    /// Rebuild one object by the format's fill rule: a point is material
    /// where the part volumes wind round it a positive number of times.
    ///
    /// Each part volume is cut into its pieces. A closed piece wound
    /// outward is material; one wound inward is a cavity of the outward
    /// piece of the same volume whose box holds it, cut from it, and an
    /// object where no single piece holds it is dropped, as is one where a
    /// cavity's piece holds others. Pieces that overlap, of one volume or
    /// of several, are fused; negative volumes are cut from what they
    /// overlap. Pieces that do not close are kept as shells.
    #[allow(clippy::too_many_lines, reason = "one object's rebuild, step by step")]
    fn rebuild(
        model: &mut Model,
        object: &ThreeMfObject,
        name: &str,
        (unset, bare): (bool, &[bool]),
        warnings: &mut crate::threemf::Warnings,
        tol: Tolerances,
    ) -> OgeomResult<Outcome> {
        let label = crate::xml::clip(name);
        let mesh = &object.mesh;
        // A triangle whose colour is the base standing for none has none,
        // whatever colour that base is drawn in.
        let colours: Vec<Option<[f64; 4]>> = (0..mesh.triangles.len())
            .map(|t| {
                if bare.get(t).copied().unwrap_or(false) {
                    return None;
                }
                object
                    .colours
                    .as_ref()
                    .and_then(|c| triangle_colour(c, mesh, t))
            })
            .collect();
        let all = 0..mesh.triangles.len();
        let volumes: Vec<(Option<String>, ObjectRole, Vec<usize>)> = if object.volumes.is_empty() {
            vec![(None, ObjectRole::Model, all.collect())]
        } else {
            object
                .volumes
                .iter()
                .map(|v| {
                    (
                        v.name.clone(),
                        v.role.clone(),
                        v.triangles.clone().collect(),
                    )
                })
                .collect()
        };
        let surface = object.object_type == ObjectType::Surface;
        let mut parts: Vec<Vec<usize>> = Vec::new();
        let mut negatives: Vec<Vec<usize>> = Vec::new();
        for (volume, role, triangles) in volumes {
            let named = volume.map_or_else(String::new, |n| format!(" {}", crate::xml::clip(&n)));
            match role {
                ObjectRole::Model => parts.push(triangles),
                ObjectRole::NegativeVolume if !surface => negatives.push(triangles),
                other => warnings.push(format!(
                    "{label}: the volume{named}, {}, is left out of the rebuild",
                    other.describe()
                )),
            }
        }
        if parts.iter().all(Vec::is_empty) {
            return Ok(Outcome::Dropped(format!(
                "{label}: no triangles to rebuild"
            )));
        }
        let mut open: Vec<usize> = Vec::new();
        let mut mixed = 0_usize;
        let mut solids: Vec<(Shape, (Point, Point))> = Vec::new();
        for triangles in &parts {
            if surface {
                open.extend(triangles);
                continue;
            }
            let mut outward = Vec::new();
            let mut inward = Vec::new();
            for (members, closed, volume) in pieces(mesh, triangles) {
                if !closed {
                    open.extend(members);
                } else if volume >= 0.0 {
                    outward.push(members);
                } else {
                    inward.push(members);
                }
            }
            let boxes: Vec<_> = outward.iter().map(|m| bounds(mesh, m)).collect();
            let mut cavities: Vec<Vec<Shape>> = vec![Vec::new(); outward.len()];
            for members in &inward {
                let held = bounds(mesh, members);
                let holders: Vec<usize> = (0..outward.len())
                    .filter(|&k| inside(held, boxes[k]))
                    .collect();
                let [holder] = holders[..] else {
                    return Ok(Outcome::Dropped(format!(
                        "{label}: an inward shell lies in {} outward ones; which it is a cavity of \
                         cannot be told",
                        holders.len()
                    )));
                };
                if outward
                    .iter()
                    .enumerate()
                    .any(|(k, m)| k != holder && inside(bounds(mesh, m), held))
                {
                    return Ok(Outcome::Dropped(format!(
                        "{label}: an inward shell holds an outward one; the material between \
                         them cannot be told from the cavity"
                    )));
                }
                let Some(cavity) =
                    piece_solid(model, mesh, &colours, members, true, &mut mixed, tol)?
                else {
                    return Ok(Outcome::Dropped(format!(
                        "{label}: an inward shell does not rebuild as a solid"
                    )));
                };
                cavities[holder].push(cavity);
            }
            for (k, members) in outward.iter().enumerate() {
                let Some(mut solid) =
                    piece_solid(model, mesh, &colours, members, false, &mut mixed, tol)?
                else {
                    open.extend(members);
                    continue;
                };
                for cavity in &cavities[k] {
                    solid = match ogeom_bool::cut(model, &solid, cavity, tol) {
                        Ok(built) => built.shape,
                        Err(e) => {
                            return Ok(Outcome::Dropped(format!(
                                "{label}: a cavity could not be cut from its shell: {e}"
                            )));
                        }
                    };
                }
                solids.push((solid, boxes[k]));
            }
        }
        // Overlapping solids are one: fused, group by group.
        let mut group: Vec<usize> = (0..solids.len()).collect();
        for a in 0..solids.len() {
            for b in a + 1..solids.len() {
                if overlap(solids[a].1, solids[b].1) {
                    let (ga, gb) = (group[a], group[b]);
                    for g in &mut group {
                        if *g == gb {
                            *g = ga;
                        }
                    }
                }
            }
        }
        let mut merged: Vec<(Shape, (Point, Point))> = Vec::new();
        for g in 0..solids.len() {
            let members: Vec<usize> = (0..solids.len()).filter(|&k| group[k] == g).collect();
            match members.as_slice() {
                [] => {}
                [one] => merged.push(solids[*one].clone()),
                _ => {
                    let shapes: Vec<Shape> = members.iter().map(|&k| solids[k].0.clone()).collect();
                    let fused = match ogeom_bool::fuse_all(model, &shapes, tol) {
                        Ok(built) => built.shape,
                        Err(e) => {
                            return Ok(Outcome::Dropped(format!(
                                "{label}: overlapping pieces could not be fused: {e}"
                            )));
                        }
                    };
                    let (mut lo, mut hi) = solids[members[0]].1;
                    for &k in &members[1..] {
                        let (l, h) = solids[k].1;
                        lo = Point::new(lo.x.min(l.x), lo.y.min(l.y), lo.z.min(l.z));
                        hi = Point::new(hi.x.max(h.x), hi.y.max(h.y), hi.z.max(h.z));
                    }
                    merged.push((fused, (lo, hi)));
                }
            }
        }
        for triangles in &negatives {
            for (members, closed, volume) in pieces(mesh, triangles) {
                if !closed {
                    return Ok(Outcome::Dropped(format!(
                        "{label}: a negative volume does not close, so what it cuts away cannot \
                         be told"
                    )));
                }
                let held = bounds(mesh, &members);
                let Some(cutter) = piece_solid(
                    model,
                    mesh,
                    &colours,
                    &members,
                    volume < 0.0,
                    &mut mixed,
                    tol,
                )?
                else {
                    return Ok(Outcome::Dropped(format!(
                        "{label}: a negative volume does not rebuild as a solid"
                    )));
                };
                for (solid, bounds) in &mut merged {
                    if overlap(held, *bounds) {
                        *solid = match ogeom_bool::cut(model, solid, &cutter, tol) {
                            Ok(built) => built.shape,
                            Err(e) => {
                                return Ok(Outcome::Dropped(format!(
                                    "{label}: a negative volume could not be cut away: {e}"
                                )));
                            }
                        };
                    }
                }
            }
        }
        let mut found_solids = Vec::new();
        for (solid, _) in &merged {
            found_solids.extend(ogeom_topo::explore(
                model,
                solid,
                Filter::OfType(ShapeType::Solid),
            )?);
        }
        let mut shells = Vec::new();
        let mut kept: Vec<Shape> = merged.into_iter().map(|(s, _)| s).collect();
        if !open.is_empty() {
            open.sort_unstable();
            match coloured_build(model, mesh, &colours, &open, false, &mut mixed, tol) {
                Ok(built) => {
                    shells.extend(ogeom_topo::explore(
                        model,
                        &built.shape,
                        Filter::OfType(ShapeType::Shell),
                    )?);
                    kept.push(built.shape);
                }
                Err(e) => warnings.push(format!(
                    "{label}: {} triangles that close nothing could not be rebuilt: {e}",
                    open.len()
                )),
            }
        }
        let shape = match kept.as_slice() {
            [] => {
                return Ok(Outcome::Dropped(format!(
                    "{label}: nothing could be rebuilt"
                )));
            }
            [one] => one.clone(),
            _ => ogeom_algo::make_compound(model, &kept)?.shape,
        };
        if mixed > 0 {
            warnings.push(format!(
                "{label}: {mixed} piece(s) hold colours whose borders could not be followed; \
                 their faces may join colours"
            ));
        }
        let colour = object.colour.filter(|_| !unset);
        let mut faces = Vec::new();
        if colours.iter().any(Option::is_some) {
            let bvh = Bvh::build(mesh)?;
            let chord = bvh.bounds().diagonal() * 1e-2;
            let source = Source {
                colours: &colours,
                bvh,
            };
            let mut disagreeing = 0_usize;
            for face in ogeom_topo::explore_unique(model, &shape, ShapeType::Face)? {
                match face_colour(model, &face, &source, chord, tol)? {
                    Ok(Some(c)) if colour.is_none_or(|own| key(own) != key(c)) => {
                        faces.push((face, c));
                    }
                    Ok(_) => {}
                    Err(_) => disagreeing += 1,
                }
            }
            if disagreeing > 0 {
                warnings.push(format!(
                    "{label}: {disagreeing} rebuilt face(s) span triangles of different colours \
                     and are left uncoloured"
                ));
            }
        }
        Ok(Outcome::Rebuilt(Box::new(Rebuilt {
            name: name.to_owned(),
            shape,
            solids: found_solids,
            shells,
            colour,
            faces,
        })))
    }

    /// Read a 3MF package into a document: each part object rebuilt as
    /// solids by the format's fill rule, where its pieces close, and as
    /// shells where they do not, and made a part of its own.
    ///
    /// Build items placing the same object read as one part: the first
    /// item's object is rebuilt where it places it, and a later item whose
    /// placement differs from the first's by a rotation and a translation
    /// places that part again by that motion, the part then a root
    /// assembly of its occurrences. A later item placing it mirrored,
    /// scaled or sheared is rebuilt as a part of its own, with a warning.
    ///
    /// The object's colour goes on the part's shape, unless it is the
    /// default this crate's writer gives an object with no colour. Each
    /// object's triangles are kept apart by colour as its faces are found,
    /// so a face coloured apart stays a face of its own; each rebuilt face
    /// is then sampled at up to 64 points inside it, each point's nearest
    /// triangle of the object's mesh is looked up, and the face takes the
    /// colour nine in ten of those triangles show, unless that is the
    /// object's own colour. A face whose triangles still show different
    /// colours is left uncoloured, with a warning.
    ///
    /// Objects that are not parts (support structure, `other`) are dropped.
    /// Of an object's volumes, modifiers and support blockers and
    /// enforcers are left out with a warning, and negative volumes are cut
    /// from the solids they overlap. Surface objects are kept as shells.
    ///
    /// # Errors
    ///
    /// What [`read_3mf`](crate::threemf::read_3mf) raises on the package,
    /// and what a rebuild raises past what drops its object.
    pub fn read_3mf_document(bytes: &[u8], tol: Tolerances) -> OgeomResult<ThreeMfDocumentImport> {
        read_3mf_document_within(bytes, tol, ThreeMfLimits::DEFAULT)
    }

    /// [`read_3mf_document`] with the package and the build held to
    /// `limits` rather than [`ThreeMfLimits::DEFAULT`].
    ///
    /// # Errors
    ///
    /// As [`read_3mf_document`], under `limits`.
    pub fn read_3mf_document_within(
        bytes: &[u8],
        tol: Tolerances,
        limits: ThreeMfLimits,
    ) -> OgeomResult<ThreeMfDocumentImport> {
        let Read {
            import,
            mut warnings,
            mut dropped,
            items,
        } = read_3mf_with(bytes, tol, true, limits)?;
        let mut model = Model::new();
        let mut parts: Vec<(Rebuilt, Vec<Transform>)> = Vec::new();
        // The part each object was rebuilt as, by the object's index.
        let mut part_of: Vec<Option<usize>> = vec![None; import.objects.len()];
        for (i, (object, item)) in import.objects.iter().zip(&items).enumerate() {
            let name = object
                .name
                .clone()
                .unwrap_or_else(|| format!("object {}", i + 1));
            let label = crate::xml::clip(&name);
            // An object an earlier item placed already is that part placed
            // again, where the motion between the two placements is rigid.
            let first = object.instance_of.and_then(|j| {
                let part = part_of.get(j).copied().flatten()?;
                Some((j, part))
            });
            if let Some((j, part)) = first {
                match rigid_motion(&import.objects[j].placement, &object.placement) {
                    Some(motion) => {
                        parts[part].1.push(motion);
                        part_of[i] = Some(part);
                        continue;
                    }
                    None => warnings.push(format!(
                        "{label}: build item {} differs from item {} by a mirror, a scale or a \
                         shear; rebuilt as a part of its own",
                        item.number, items[j].number
                    )),
                }
            }
            if !matches!(object.object_type, ObjectType::Model | ObjectType::Surface)
                || object.role != ObjectRole::Model
            {
                dropped.push(format!(
                    "{label}: not a part ({:?}, {})",
                    object.object_type,
                    object.role.describe()
                ));
                continue;
            }
            match rebuild(
                &mut model,
                object,
                &name,
                (item.unset, &item.bare),
                &mut warnings,
                tol,
            )? {
                Outcome::Rebuilt(part) => {
                    part_of[i] = Some(parts.len());
                    parts.push((*part, Vec::new()));
                }
                Outcome::Dropped(why) => dropped.push(why),
            }
        }
        let mut solids = Vec::new();
        let mut shells = Vec::new();
        let mut document = Document::over(model);
        for (part, motions) in parts {
            solids.extend(part.solids);
            shells.extend(part.shells);
            let id = document.add_part(part.name.clone(), part.shape.clone());
            if !motions.is_empty() {
                // Placed by several items: an assembly of the part where
                // the first item placed it and at each motion from there.
                let assembly = document.add_assembly(part.name.clone());
                for motion in std::iter::once(Transform::IDENTITY).chain(motions) {
                    document.add_instance(assembly, id, motion, None)?;
                }
            }
            if let Some([r, g, b, a]) = part.colour {
                document.set_colour(&part.shape, Colour { r, g, b, a });
            }
            for (face, [r, g, b, a]) in part.faces {
                document.set_colour(&face, Colour { r, g, b, a });
            }
        }
        Ok(ThreeMfDocumentImport {
            document,
            solids,
            shells,
            dropped,
            warnings: warnings.finish(),
        })
    }
}

/// Packages written by hand, read through [`read_3mf_document`]: each
/// expectation is what the format's text says, by position, not what this
/// crate's writer would have written.
#[cfg(all(test, feature = "threemf-document"))]
#[allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]
mod fixtures {
    use super::read_3mf_document;
    use ogeom_core::Tolerances;
    use ogeom_doc::Colour;
    use ogeom_math::Point;
    use ogeom_mesh::Deflection;
    use ogeom_topo::{Model, Shape, ShapeType};

    const T: Tolerances = Tolerances::millimetres();
    const TYPES: &str = r#"<?xml version="1.0"?><Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types"><Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/><Default Extension="model" ContentType="application/vnd.ms-package.3dmanufacturing-3dmodel+xml"/></Types>"#;
    const RELS: &str = r#"<?xml version="1.0"?><Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships"><Relationship Target="/3D/3dmodel.model" Id="r0" Type="http://schemas.microsoft.com/3dmanufacturing/2013/01/3dmodel"/></Relationships>"#;

    fn model(attributes: &str, resources: &str, build: &str) -> String {
        format!(
            r#"<?xml version="1.0"?><model unit="millimeter" xmlns="http://schemas.microsoft.com/3dmanufacturing/core/2015/02" xmlns:m="http://schemas.microsoft.com/3dmanufacturing/material/2015/02" {attributes}><resources>{resources}</resources><build>{build}</build></model>"#
        )
    }

    fn package(model: &str, config: Option<&str>) -> Vec<u8> {
        let mut parts: Vec<(&str, &[u8])> = vec![
            ("[Content_Types].xml", TYPES.as_bytes()),
            ("_rels/.rels", RELS.as_bytes()),
            ("3D/3dmodel.model", model.as_bytes()),
        ];
        if let Some(config) = config {
            parts.push(("Metadata/model.config", config.as_bytes()));
        }
        crate::threemf::archive(&parts)
    }

    /// The corners and triangles of a box from `lo` to `hi`, wound
    /// outward, or inward where `inward`; each triangle's attributes from
    /// `property`, given the triangle's number and the box's side as the
    /// axis and the end (`"z+"` for the top).
    fn cube(
        lo: [f64; 3],
        hi: [f64; 3],
        inward: bool,
        property: &dyn Fn(usize, &str) -> String,
    ) -> (String, String) {
        let mut vertices = String::new();
        for k in 0..8 {
            let at = |axis: usize| {
                if k >> axis & 1 == 1 {
                    hi[axis]
                } else {
                    lo[axis]
                }
            };
            vertices.push_str(&format!(
                r#"<vertex x="{}" y="{}" z="{}"/>"#,
                at(0),
                at(1),
                at(2)
            ));
        }
        let mut triangles = String::new();
        let quads = [
            ([0, 2, 3, 1], "z-"),
            ([4, 5, 7, 6], "z+"),
            ([0, 1, 5, 4], "y-"),
            ([2, 6, 7, 3], "y+"),
            ([0, 4, 6, 2], "x-"),
            ([1, 3, 7, 5], "x+"),
        ];
        let mut n = 0;
        for ([a, b, c, d], side) in quads {
            for [p, q, r] in [[a, b, c], [a, c, d]] {
                let (q, r) = if inward { (r, q) } else { (q, r) };
                triangles.push_str(&format!(
                    r#"<triangle v1="{p}" v2="{q}" v3="{r}" {}/>"#,
                    property(n, side)
                ));
                n += 1;
            }
        }
        (vertices, triangles)
    }

    /// One object of the meshes given as `(vertices, triangles)`, their
    /// vertex numbers shifted to follow each other.
    fn object(id: u32, attributes: &str, meshes: &[(String, String)]) -> String {
        let (mut vertices, mut triangles) = (String::new(), String::new());
        let mut base = 0;
        for (v, t) in meshes {
            vertices.push_str(v);
            let mut shifted = t.clone();
            for k in (0..8).rev() {
                for name in ["v1", "v2", "v3"] {
                    shifted = shifted.replace(
                        &format!("{name}=\"{k}\""),
                        &format!("{name}=\"#{}\"", k + base),
                    );
                }
            }
            triangles.push_str(&shifted.replace("=\"#", "=\""));
            base += v.matches("<vertex ").count();
        }
        format!(
            r#"<object id="{id}" type="model" {attributes}><mesh><vertices>{vertices}</vertices><triangles>{triangles}</triangles></mesh></object>"#
        )
    }

    fn none(_: usize, _: &str) -> String {
        String::new()
    }

    /// The corners of a shape's bounding box, from the points its mesh
    /// lies on.
    fn extent(model: &Model, shape: &Shape) -> ([f64; 3], [f64; 3]) {
        let mesh = ogeom_mesh::triangulate(model, shape, Deflection::default(), T).unwrap();
        let mut lo = [f64::MAX; 3];
        let mut hi = [f64::MIN; 3];
        for p in &mesh.positions {
            for (k, c) in [p.x, p.y, p.z].into_iter().enumerate() {
                lo[k] = lo[k].min(c);
                hi[k] = hi[k].max(c);
            }
        }
        (lo, hi)
    }

    /// After a non-finite placement, three items place the same object
    /// where it lies, turned a quarter about z and moved, and
    /// mirrored in x. The first two are one part placed twice under an
    /// assembly, each where its item puts the box; the mirrored copy is
    /// rebuilt as a part of its own, named in a warning.
    #[test]
    fn items_sharing_an_object_read_as_one_part_placed_where_rigid() {
        let resources = object(
            1,
            r#"name="peg""#,
            &[cube([0.0; 3], [1.0, 2.0, 3.0], false, &none)],
        );
        let build = r#"<item objectid="1" transform="1 0 0 0 1 0 0 0 1 NaN 0 0"/>
            <item objectid="1"/>
            <item objectid="1" transform="0 1 0 -1 0 0 0 0 1 10 0 0"/>
            <item objectid="1" transform="-1 0 0 0 1 0 0 0 1 -5 0 0"/>"#;
        let bytes = package(&model("", &resources, build), None);
        let read = read_3mf_document(&bytes, T).unwrap();
        assert_eq!(read.dropped.len(), 1);
        assert!(read.dropped[0].contains("finite"));
        assert_eq!(read.solids.len(), 2, "{:?}", read.warnings);
        assert_eq!(
            read.warnings
                .iter()
                .filter(|w| w.starts_with("peg: build item 4") && w.contains("item 2 by a mirror"))
                .count(),
            1,
            "{:?}",
            read.warnings
        );
        let document = &read.document;
        let roots = document.roots();
        assert_eq!(roots.len(), 2);
        let mut placed: Vec<([f64; 3], [f64; 3])> = Vec::new();
        for root in roots {
            for occurrence in document.occurrences_of(root).unwrap() {
                let (lo, hi) = extent(document.model(), &occurrence.shape);
                placed.push((lo.map(|c| c.round()), hi.map(|c| c.round())));
            }
        }
        // The box from the origin to (1, 2, 3); turned, it spans x from
        // 10 - 2 to 10 and y from 0 to 1; mirrored, x from -6 to -5.
        let mut want: Vec<([f64; 3], [f64; 3])> = vec![
            ([0.0, 0.0, 0.0], [1.0, 2.0, 3.0]),
            ([8.0, 0.0, 0.0], [10.0, 1.0, 3.0]),
            ([-6.0, 0.0, 0.0], [-5.0, 2.0, 3.0]),
        ];
        placed.sort_by(|a, b| a.0[0].total_cmp(&b.0[0]));
        want.sort_by(|a, b| a.0[0].total_cmp(&b.0[0]));
        assert_eq!(placed, want);
        let parts = document
            .products()
            .filter(|(_, p)| matches!(p.kind, ogeom_doc::ProductKind::Part { .. }))
            .count();
        assert_eq!(parts, 2, "the turned copy shares its part");
    }

    /// A support placed ahead of two parts, the first placed twice: the
    /// support is dropped, and the second item of the first part places
    /// that part again, not the part read after it. Each occurrence is
    /// named by its part and found where its item puts its box.
    #[test]
    fn a_support_ahead_of_a_repeated_object_leaves_each_item_its_own_part() {
        let support = object(
            9,
            r#"name="prop""#,
            &[cube([0.0; 3], [1.0; 3], false, &none)],
        )
        .replace(r#"type="model""#, r#"type="support""#);
        let resources = [
            support,
            object(
                1,
                r#"name="a""#,
                &[cube([0.0; 3], [1.0, 2.0, 3.0], false, &none)],
            ),
            object(
                2,
                r#"name="b""#,
                &[cube([5.0, 0.0, 0.0], [6.0, 1.0, 1.0], false, &none)],
            ),
        ]
        .concat();
        let build = r#"<item objectid="9"/><item objectid="1"/><item objectid="2"/><item objectid="1" transform="1 0 0 0 1 0 0 0 1 20 0 0"/>"#;
        let bytes = package(&model("", &resources, build), None);
        let read = read_3mf_document(&bytes, T).unwrap();
        assert!(
            read.warnings.iter().all(|w| !w.contains("mirror")),
            "{:?}",
            read.warnings
        );
        assert_eq!(read.dropped.len(), 1, "{:?}", read.dropped);
        assert!(read.dropped[0].starts_with("prop: "), "{:?}", read.dropped);
        assert_eq!(read.solids.len(), 2, "A shares its solid");
        let document = &read.document;
        let names: ogeom_core::FastMap<_, _> = document
            .products()
            .map(|(id, p)| (id, p.name.clone()))
            .collect();
        let mut placed: Vec<(String, [f64; 3], [f64; 3])> = Vec::new();
        for root in document.roots() {
            for occurrence in document.occurrences_of(root).unwrap() {
                let (lo, hi) = extent(document.model(), &occurrence.shape);
                placed.push((
                    names[&occurrence.part].clone(),
                    lo.map(|c| c.round()),
                    hi.map(|c| c.round()),
                ));
            }
        }
        placed.sort_by(|a, b| a.1[0].total_cmp(&b.1[0]));
        assert_eq!(
            placed,
            [
                ("a".to_owned(), [0.0, 0.0, 0.0], [1.0, 2.0, 3.0]),
                ("b".to_owned(), [5.0, 0.0, 0.0], [6.0, 1.0, 1.0]),
                ("a".to_owned(), [20.0, 0.0, 0.0], [21.0, 2.0, 3.0]),
            ]
        );
    }

    /// The middle of `face`'s mesh, and its area.
    fn middle_and_area(model: &Model, face: &Shape) -> (Point, f64) {
        let mesh = ogeom_mesh::triangulate_face(model, face, Deflection::default(), T).unwrap();
        let (mut sum, mut area) = ([0.0; 3], 0.0);
        for t in &mesh.triangles {
            let [a, b, c] = t.map(|i| mesh.positions[i as usize]);
            let w = (b - a).cross(c - a).magnitude() / 2.0;
            sum[0] += (a.x + b.x + c.x) * w / 3.0;
            sum[1] += (a.y + b.y + c.y) * w / 3.0;
            sum[2] += (a.z + b.z + c.z) * w / 3.0;
            area += w;
        }
        (
            Point::new(sum[0] / area, sum[1] / area, sum[2] / area),
            area,
        )
    }

    /// The volume a solid encloses, from its mesh.
    fn volume(model: &Model, solid: &Shape) -> f64 {
        let mesh = ogeom_mesh::triangulate(model, solid, Deflection::default(), T).unwrap();
        mesh.triangles
            .iter()
            .map(|t| {
                let [a, b, c] = t.map(|i| mesh.positions[i as usize] - Point::ORIGIN);
                a.dot(b.cross(c)) / 6.0
            })
            .sum()
    }

    const RED: Colour = Colour::rgb(1.0, 0.0, 0.0);
    const BLUE: Colour = Colour::rgb(0.0, 0.0, 1.0);

    /// Another producer's layout: no object property, every triangle
    /// naming a colour group, the top blue and the rest red. The part has
    /// no colour of its own; each face reads its own.
    #[test]
    fn triangle_colours_with_no_object_default_read_per_face() {
        let property =
            |_: usize, side: &str| format!(r#"pid="5" p1="{}""#, usize::from(side == "z+"));
        let model = model(
            "",
            &format!(
                r##"<m:colorgroup id="5"><m:color color="#FF0000"/><m:color color="#0000FF"/></m:colorgroup>{}"##,
                object(
                    1,
                    r#"name="block""#,
                    &[cube([0.0; 3], [2.0, 3.0, 4.0], false, &property)]
                )
            ),
            r#"<item objectid="1"/>"#,
        );
        let import = read_3mf_document(&package(&model, None), T).unwrap();
        assert!(import.dropped.is_empty(), "{:?}", import.dropped);
        assert_eq!(import.solids.len(), 1);
        let document = &import.document;
        let part = document.roots()[0];
        let faces =
            ogeom_topo::explore_unique(document.model(), &import.solids[0], ShapeType::Face)
                .unwrap();
        assert_eq!(faces.len(), 6);
        for face in &faces {
            let (c, _) = middle_and_area(document.model(), face);
            let want = if (c.z - 4.0).abs() < 1e-6 { BLUE } else { RED };
            assert_eq!(
                document.resolved_colour(part, face),
                Some(want),
                "face at {c:?}"
            );
        }
    }

    /// A plate 10 by 10 by 1 whose top holds a blue square 1 across among
    /// red triangles on the same plane: the square stays a face of its
    /// own, blue, of area 1, and the rest of the top is red.
    #[test]
    fn a_small_face_coloured_apart_on_a_plane_stays_its_own() {
        let outer = [(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0)];
        let inner = [(4.0, 4.0), (5.0, 4.0), (5.0, 5.0), (4.0, 5.0)];
        let mut vertices = String::new();
        for (x, y) in outer.iter().chain(&inner) {
            vertices.push_str(&format!(r#"<vertex x="{x}" y="{y}" z="1"/>"#));
        }
        for (x, y) in &outer {
            vertices.push_str(&format!(r#"<vertex x="{x}" y="{y}" z="0"/>"#));
        }
        let mut triangles = String::new();
        let mut put = |[a, b, c]: [usize; 3], colour: usize| {
            triangles.push_str(&format!(
                r#"<triangle v1="{a}" v2="{b}" v3="{c}" pid="5" p1="{colour}"/>"#
            ));
        };
        for i in 0..4 {
            let (o, o1, n, n1) = (i, (i + 1) % 4, 4 + i, 4 + (i + 1) % 4);
            put([o, o1, n1], 0);
            put([o, n1, n], 0);
            let (b, b1) = (8 + i, 8 + (i + 1) % 4);
            put([o, b, b1], 0);
            put([o, b1, o1], 0);
        }
        put([4, 5, 6], 1);
        put([4, 6, 7], 1);
        put([8, 10, 9], 0);
        put([8, 11, 10], 0);
        let model = model(
            "",
            &format!(
                r##"<m:colorgroup id="5"><m:color color="#FF0000"/><m:color color="#0000FF"/></m:colorgroup><object id="1" type="model" pid="5" pindex="0"><mesh><vertices>{vertices}</vertices><triangles>{triangles}</triangles></mesh></object>"##
            ),
            r#"<item objectid="1"/>"#,
        );
        let import = read_3mf_document(&package(&model, None), T).unwrap();
        assert!(import.dropped.is_empty(), "{:?}", import.dropped);
        let document = &import.document;
        let part = document.roots()[0];
        let mut blue = 0.0;
        for face in ogeom_topo::explore_unique(document.model(), &import.solids[0], ShapeType::Face)
            .unwrap()
        {
            let (c, area) = middle_and_area(document.model(), &face);
            if document.resolved_colour(part, &face) == Some(BLUE) {
                assert!(
                    (c.x - 4.5).abs() < 1e-6
                        && (c.y - 4.5).abs() < 1e-6
                        && (c.z - 1.0).abs() < 1e-9,
                    "{c:?}"
                );
                blue += area;
            } else {
                assert_eq!(
                    document.resolved_colour(part, &face),
                    Some(RED),
                    "face at {c:?}"
                );
            }
        }
        assert!((blue - 1.0).abs() < 1e-9, "blue area {blue}");
    }

    /// The top of that plate alone, as a surface object: a sheet that
    /// closes nothing, its blue square a face of its own all the same.
    #[test]
    fn a_small_face_coloured_apart_on_a_sheet_stays_its_own() {
        let outer = [(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0)];
        let inner = [(4.0, 4.0), (5.0, 4.0), (5.0, 5.0), (4.0, 5.0)];
        let mut vertices = String::new();
        for (x, y) in outer.iter().chain(&inner) {
            vertices.push_str(&format!(r#"<vertex x="{x}" y="{y}" z="1"/>"#));
        }
        let mut triangles = String::new();
        let mut put = |[a, b, c]: [usize; 3], colour: usize| {
            triangles.push_str(&format!(
                r#"<triangle v1="{a}" v2="{b}" v3="{c}" pid="5" p1="{colour}"/>"#
            ));
        };
        for i in 0..4 {
            let (o, o1, n, n1) = (i, (i + 1) % 4, 4 + i, 4 + (i + 1) % 4);
            put([o, o1, n1], 0);
            put([o, n1, n], 0);
        }
        put([4, 5, 6], 1);
        put([4, 6, 7], 1);
        let model = model(
            "",
            &format!(
                r##"<m:colorgroup id="5"><m:color color="#FF0000"/><m:color color="#0000FF"/></m:colorgroup><object id="1" type="surface" pid="5" pindex="0"><mesh><vertices>{vertices}</vertices><triangles>{triangles}</triangles></mesh></object>"##
            ),
            r#"<item objectid="1"/>"#,
        );
        let import = read_3mf_document(&package(&model, None), T).unwrap();
        assert!(import.dropped.is_empty(), "{:?}", import.dropped);
        assert!(import.solids.is_empty());
        assert_eq!(import.shells.len(), 1);
        let document = &import.document;
        let part = document.roots()[0];
        let mut blue = 0.0;
        for face in ogeom_topo::explore_unique(document.model(), &import.shells[0], ShapeType::Face)
            .unwrap()
        {
            let (c, area) = middle_and_area(document.model(), &face);
            if document.resolved_colour(part, &face) == Some(BLUE) {
                assert!(
                    (c.x - 4.5).abs() < 1e-6 && (c.y - 4.5).abs() < 1e-6,
                    "{c:?}"
                );
                blue += area;
            } else {
                assert_eq!(
                    document.resolved_colour(part, &face),
                    Some(RED),
                    "face at {c:?}"
                );
            }
        }
        assert!((blue - 1.0).abs() < 1e-9, "blue area {blue}");
    }

    /// One mesh of two boxes, the second a modifier by the triangle range
    /// the configuration part gives it: the part is the first box alone,
    /// and the modifier is reported once, as left out.
    #[test]
    fn a_modifier_volume_is_left_out_and_said_so_once() {
        let model = model(
            "",
            &object(
                1,
                r#"name="bracket""#,
                &[
                    cube([0.0; 3], [1.0; 3], false, &none),
                    cube([5.0, 0.0, 0.0], [6.0, 1.0, 1.0], false, &none),
                ],
            ),
            r#"<item objectid="1"/>"#,
        );
        let config = r#"<?xml version="1.0"?><config><object id="1"><metadata type="object" key="name" value="bracket"/>
<volume firstid="0" lastid="11"><metadata type="volume" key="name" value="body"/><metadata type="volume" key="volume_type" value="ModelPart"/></volume>
<volume firstid="12" lastid="23"><metadata type="volume" key="name" value="denser"/><metadata type="volume" key="volume_type" value="ParameterModifier"/></volume>
</object></config>"#;
        let import = read_3mf_document(&package(&model, Some(config)), T).unwrap();
        assert_eq!(import.solids.len(), 1);
        assert!((volume(import.document.model(), &import.solids[0]) - 1.0).abs() < 1e-9);
        let about: Vec<&String> = import
            .warnings
            .iter()
            .filter(|w| w.contains("denser"))
            .collect();
        assert_eq!(about.len(), 1, "{:?}", import.warnings);
        assert!(about[0].contains("left out of the rebuild"), "{about:?}");
    }

    /// The model part held twice, its names differing only in case: which
    /// one a reader takes cannot be told, so the package is refused.
    #[test]
    fn a_part_held_twice_is_refused_by_name() {
        let model = model(
            "",
            &object(1, "", &[cube([0.0; 3], [1.0; 3], false, &none)]),
            r#"<item objectid="1"/>"#,
        );
        let bytes = crate::threemf::archive(&[
            ("[Content_Types].xml", TYPES.as_bytes()),
            ("_rels/.rels", RELS.as_bytes()),
            ("3D/3dmodel.model", model.as_bytes()),
            ("3D/3DModel.model", model.as_bytes()),
        ]);
        let error = read_3mf_document(&bytes, T).unwrap_err().to_string();
        assert!(
            error.contains("holds the part") && error.contains("twice"),
            "{error}"
        );
    }

    /// A box 10 across with a negative volume, a box 4 across standing a
    /// corner 2 deep into it: the corner is cut away, 992 left.
    #[test]
    fn a_negative_volume_is_cut_from_the_part() {
        let model = model(
            "",
            &object(
                1,
                r#"name="block""#,
                &[
                    cube([0.0; 3], [10.0; 3], false, &none),
                    cube([8.0; 3], [12.0; 3], false, &none),
                ],
            ),
            r#"<item objectid="1"/>"#,
        );
        let config = r#"<?xml version="1.0"?><config><object id="1"><metadata type="object" key="name" value="block"/>
<volume firstid="0" lastid="11"><metadata type="volume" key="name" value="body"/><metadata type="volume" key="volume_type" value="ModelPart"/></volume>
<volume firstid="12" lastid="23"><metadata type="volume" key="name" value="hole"/><metadata type="volume" key="volume_type" value="NegativeVolume"/></volume>
</object></config>"#;
        let import = read_3mf_document(&package(&model, Some(config)), T).unwrap();
        assert!(import.dropped.is_empty(), "{:?}", import.dropped);
        assert_eq!(import.solids.len(), 1);
        assert!((volume(import.document.model(), &import.solids[0]) - 992.0).abs() < 1e-6);
    }

    /// Two boxes 2 across in one mesh, overlapping by half: one solid of
    /// their union, 12, not two of 8 each.
    #[test]
    fn overlapping_pieces_are_fused() {
        let model = model(
            "",
            &object(
                1,
                "",
                &[
                    cube([0.0; 3], [2.0; 3], false, &none),
                    cube([1.0, 0.0, 0.0], [3.0, 2.0, 2.0], false, &none),
                ],
            ),
            r#"<item objectid="1"/>"#,
        );
        let import = read_3mf_document(&package(&model, None), T).unwrap();
        assert!(import.dropped.is_empty(), "{:?}", import.dropped);
        assert_eq!(import.solids.len(), 1);
        assert!((volume(import.document.model(), &import.solids[0]) - 12.0).abs() < 1e-6);
    }

    /// A box 10 across, a cavity 6 across in it, and a box 2 across inside
    /// the cavity: which shell bounds which material cannot be told from
    /// the boxes alone, so the object is dropped by name, not read wrong.
    #[test]
    fn a_shell_inside_a_cavity_is_refused_by_name() {
        let model = model(
            "",
            &object(
                1,
                r#"name="nest""#,
                &[
                    cube([0.0; 3], [10.0; 3], false, &none),
                    cube([2.0; 3], [8.0; 3], true, &none),
                    cube([4.0; 3], [6.0; 3], false, &none),
                ],
            ),
            r#"<item objectid="1"/>"#,
        );
        let import = read_3mf_document(&package(&model, None), T).unwrap();
        assert!(import.solids.is_empty(), "{} solids", import.solids.len());
        assert_eq!(import.dropped.len(), 1, "{:?}", import.dropped);
        assert!(
            import.dropped[0].contains("nest") && import.dropped[0].contains("holds an outward"),
            "{:?}",
            import.dropped
        );
    }

    /// An assembly of a box 10 across and a box 2 across inside it, both
    /// wound outward: the inner box is material twice over, not a cavity,
    /// and the part is one solid of volume 1000.
    #[test]
    fn a_box_inside_another_both_outward_is_material() {
        let model = model(
            "",
            &format!(
                r#"{}{}<object id="3" type="model" name="pair"><components><component objectid="1"/><component objectid="2" transform="1 0 0 0 1 0 0 0 1 4 4 4"/></components></object>"#,
                object(1, "", &[cube([0.0; 3], [10.0; 3], false, &none)]),
                object(2, "", &[cube([0.0; 3], [2.0; 3], false, &none)]),
            ),
            r#"<item objectid="3"/>"#,
        );
        let import = read_3mf_document(&package(&model, None), T).unwrap();
        assert!(import.dropped.is_empty(), "{:?}", import.dropped);
        assert_eq!(import.solids.len(), 1);
        assert!((volume(import.document.model(), &import.solids[0]) - 1000.0).abs() < 1e-6);
    }

    /// One mesh of a box 10 across and a box 2 across inside it wound
    /// inward: the inner box is a cavity, and the solid's volume is 992.
    #[test]
    fn a_box_inside_another_wound_inward_is_a_cavity() {
        let model = model(
            "",
            &object(
                1,
                "",
                &[
                    cube([0.0; 3], [10.0; 3], false, &none),
                    cube([4.0; 3], [6.0; 3], true, &none),
                ],
            ),
            r#"<item objectid="1"/>"#,
        );
        let import = read_3mf_document(&package(&model, None), T).unwrap();
        assert!(import.dropped.is_empty(), "{:?}", import.dropped);
        assert_eq!(import.solids.len(), 1);
        assert!((volume(import.document.model(), &import.solids[0]) - 992.0).abs() < 1e-6);
    }

    /// Forty objects each holding the one before twice, about two
    /// kilobytes naming 2^40 boxes.
    fn doubling_boxes() -> Vec<u8> {
        let mut resources = object(1, "", &[cube([0.0; 3], [1.0; 3], false, &none)]);
        for k in 2..=41 {
            resources.push_str(&format!(
                r#"<object id="{k}" type="model"><components><component objectid="{0}"/><component objectid="{0}"/></components></object>"#,
                k - 1
            ));
        }
        package(&model("", &resources, r#"<item objectid="41"/>"#), None)
    }

    /// The doubling boxes, refused by name at a budget of a megabyte,
    /// before about two hundred boxes are copied.
    #[test]
    fn components_fanning_out_past_the_bytes_are_refused() {
        let limits = crate::ThreeMfLimits::DEFAULT.with_bytes(1 << 20);
        let error = super::read_3mf_document_within(&doubling_boxes(), T, limits)
            .unwrap_err()
            .to_string();
        assert!(
            error.contains("the build of object 41 holds more than the 1048576 bytes"),
            "{error}"
        );
    }

    /// The doubling boxes, refused by name at a thousand meshes, however
    /// many bytes are allowed.
    #[test]
    fn components_fanning_out_past_the_meshes_are_refused() {
        let limits = crate::ThreeMfLimits::DEFAULT
            .with_bytes(u64::MAX)
            .with_meshes(1000);
        let error = super::read_3mf_document_within(&doubling_boxes(), T, limits)
            .unwrap_err()
            .to_string();
        assert!(
            error.contains("the build of object 41 places more than 1000 meshes"),
            "{error}"
        );
    }

    /// One mesh of a thousand points and one triangle, placed 1024 times
    /// through ten doubling components: a thousand triangles, but a
    /// million points copied, past a budget of a megabyte. Refused before
    /// they are.
    #[test]
    fn components_copying_points_past_the_budget_are_refused() {
        let mut vertices = String::new();
        for k in 0..1000 {
            vertices.push_str(&format!(r#"<vertex x="{k}" y="0" z="0"/>"#));
        }
        let mut resources = format!(
            r#"<object id="1" type="model"><mesh><vertices>{vertices}<vertex x="0" y="1" z="0"/></vertices><triangles><triangle v1="0" v2="1" v3="1000"/></triangles></mesh></object>"#
        );
        for k in 2..=11 {
            resources.push_str(&format!(
                r#"<object id="{k}" type="model"><components><component objectid="{0}"/><component objectid="{0}"/></components></object>"#,
                k - 1
            ));
        }
        let model = model("", &resources, r#"<item objectid="11"/>"#);
        let limits = crate::ThreeMfLimits::DEFAULT.with_bytes(1 << 20);
        let error = super::read_3mf_document_within(&package(&model, None), T, limits)
            .unwrap_err()
            .to_string();
        assert!(
            error.contains("the build of object 11 holds more than the 1048576 bytes"),
            "{error}"
        );
        // Placed once, the mesh is well within it.
        let once = model_once(&vertices);
        assert!(super::read_3mf_document_within(&package(&once, None), T, limits).is_ok());
    }

    fn model_once(vertices: &str) -> String {
        model(
            "",
            &format!(
                r#"<object id="1" type="model"><mesh><vertices>{vertices}<vertex x="0" y="1" z="0"/></vertices><triangles><triangle v1="0" v2="1" v3="1000"/></triangles></mesh></object>"#
            ),
            r#"<item objectid="1"/>"#,
        )
    }

    /// A mesh named by ten thousand letters, placed a hundred times: its
    /// triangles and points cost a hundred kilobytes, but every placement
    /// names a volume, and the import holds each volume's name. Refused at
    /// half a megabyte; unnamed, it reads.
    #[test]
    fn a_long_name_placed_many_times_is_charged_for() {
        let mesh = |name: &str| {
            let components: String = (0..100).map(|_| r#"<component objectid="1"/>"#).collect();
            model(
                "",
                &format!(
                    r#"<object id="1" type="model" name="{name}"><mesh><vertices><vertex x="0" y="0" z="0"/><vertex x="1" y="0" z="0"/><vertex x="0" y="1" z="0"/></vertices><triangles><triangle v1="0" v2="1" v3="2"/></triangles></mesh></object><object id="2" type="model"><components>{components}</components></object>"#
                ),
                r#"<item objectid="2"/>"#,
            )
        };
        let limits = crate::ThreeMfLimits::DEFAULT.with_bytes(500_000);
        let long = "A".repeat(10_000);
        let error = super::read_3mf_document_within(&package(&mesh(&long), None), T, limits)
            .unwrap_err()
            .to_string();
        assert!(
            error.contains("the build of object 2 holds more than the 500000 bytes"),
            "{error}"
        );
        assert!(super::read_3mf_document_within(&package(&mesh("A"), None), T, limits).is_ok());
    }

    /// Elements nested forty deep inside the model, refused by name at a
    /// limit of sixteen and read at the default.
    #[test]
    fn elements_nested_past_the_limit_are_refused() {
        let deep = format!("{}{}", "<a>".repeat(40), "</a>".repeat(40));
        let resources = format!(
            "{}{deep}",
            object(1, "", &[cube([0.0; 3], [1.0; 3], false, &none)])
        );
        let bytes = package(&model("", &resources, r#"<item objectid="1"/>"#), None);
        let limits = crate::ThreeMfLimits::DEFAULT.with_nesting(16);
        let error = super::read_3mf_document_within(&bytes, T, limits)
            .unwrap_err()
            .to_string();
        assert!(
            error.contains("the XML nests elements more than 16 deep"),
            "{error}"
        );
        assert!(read_3mf_document(&bytes, T).is_ok());
    }

    /// A configuration listing ten thousand volumes for one object:
    /// charged as it is parsed, and refused by name at a megabyte.
    #[test]
    fn a_configuration_of_many_volumes_is_charged_for() {
        let volumes: String = (0..10_000)
            .map(|k| format!(r#"<volume firstid="{k}" lastid="{k}"/>"#))
            .collect();
        let config =
            format!(r#"<?xml version="1.0"?><config><object id="1">{volumes}</object></config>"#);
        let resources = object(1, "", &[cube([0.0; 3], [1.0; 3], false, &none)]);
        let bytes = package(
            &model("", &resources, r#"<item objectid="1"/>"#),
            Some(&config),
        );
        let limits = crate::ThreeMfLimits::DEFAULT.with_bytes(1 << 20);
        let error = super::read_3mf_document_within(&bytes, T, limits)
            .unwrap_err()
            .to_string();
        assert!(
            error.contains(
                "reading the configuration part Metadata/model.config past the 1048576 bytes"
            ),
            "{error}"
        );
    }

    /// Twenty thousand triangles: their text fits in a megabyte, and what
    /// they parse to does not. Refused by name while the part is parsed;
    /// at a tenth of that, refused before the part is inflated.
    #[test]
    fn a_part_parsing_past_the_budget_is_refused() {
        let triangles: String = (0..20_000)
            .map(|_| r#"<triangle v1="0" v2="1" v3="2"/>"#)
            .collect();
        let resources = format!(
            r#"<object id="1" type="model"><mesh><vertices><vertex x="0" y="0" z="0"/><vertex x="1" y="0" z="0"/><vertex x="0" y="1" z="0"/></vertices><triangles>{triangles}</triangles></mesh></object>"#
        );
        let bytes = package(&model("", &resources, r#"<item objectid="1"/>"#), None);
        let limits = crate::ThreeMfLimits::DEFAULT.with_bytes(1 << 20);
        let error = super::read_3mf_document_within(&bytes, T, limits)
            .unwrap_err()
            .to_string();
        assert!(
            error.contains("reading the model part /3D/3dmodel.model past the 1048576 bytes"),
            "{error}"
        );
        let limits = crate::ThreeMfLimits::DEFAULT.with_bytes(100_000);
        let error = super::read_3mf_document_within(&bytes, T, limits)
            .unwrap_err()
            .to_string();
        assert!(
            error.contains("the part /3D/3dmodel.model inflates to"),
            "{error}"
        );
    }

    /// An assembly named by ten thousand letters, placed by a hundred
    /// build items: each item copies the name into the import, however
    /// little it places. Refused at a megabyte; named by one letter, it
    /// reads.
    #[test]
    fn a_long_name_placed_by_many_items_is_charged_for() {
        let assembly = |name: &str| {
            let items: String = (0..100).map(|_| r#"<item objectid="2"/>"#).collect();
            model(
                "",
                &format!(
                    r#"{}<object id="2" type="model" name="{name}"><components><component objectid="1"/></components></object>"#,
                    object(1, "", &[cube([0.0; 3], [1.0; 3], false, &none)])
                ),
                &items,
            )
        };
        let limits = crate::ThreeMfLimits::DEFAULT.with_bytes(1_000_000);
        let long = "A".repeat(10_000);
        let error = super::read_3mf_document_within(&package(&assembly(&long), None), T, limits)
            .unwrap_err()
            .to_string();
        assert!(
            error.contains("the build of object 2 holds more than the 1000000 bytes"),
            "{error}"
        );
        assert!(super::read_3mf_document_within(&package(&assembly("A"), None), T, limits).is_ok());
    }

    /// One element declaring a namespace of a megabyte: refused by name at
    /// the default limits before the namespace is copied, and an element
    /// carrying more attributes, or spanning more bytes, than the limits
    /// allow is refused the same way.
    #[test]
    fn an_element_past_the_xml_limits_is_refused() {
        let read = |extra: &str, limits| {
            let resources = format!(
                "{}<a {extra}/>",
                object(1, "", &[cube([0.0; 3], [1.0; 3], false, &none)])
            );
            let bytes = package(&model("", &resources, r#"<item objectid="1"/>"#), None);
            super::read_3mf_document_within(&bytes, T, limits)
        };
        let defaults = crate::ThreeMfLimits::DEFAULT;
        let uri = format!(r#"xmlns:x="{}""#, "u".repeat(1 << 20));
        let error = read(&uri, defaults).unwrap_err().to_string();
        assert!(
            error.contains("the attribute xmlns:x on a holds more than 65536 bytes"),
            "{error}"
        );
        let many: String = (0..40).map(|k| format!(r#" b{k}="0123456789""#)).collect();
        let error = read(&many, defaults.with_tags(16, 1 << 20))
            .unwrap_err()
            .to_string();
        assert!(
            error.contains("the XML tag a carries more than 16 attributes"),
            "{error}"
        );
        let error = read(&many, defaults.with_tags(4096, 500))
            .unwrap_err()
            .to_string();
        assert!(
            error.contains("the XML tag a spans more than 500 bytes"),
            "{error}"
        );
        assert!(read(&many, defaults).is_ok());
    }

    /// A relationships part of two hundred kilobytes, refused by name
    /// before it is inflated at a budget of a hundred.
    #[test]
    fn a_relationships_part_past_the_budget_is_refused() {
        let padding: String = (0..2000)
            .map(|k| {
                format!(
                    r#"<Relationship Target="/x{k}" Id="p{k}" Type="urn:pad:{:080}"/>"#,
                    k
                )
            })
            .collect();
        let rels = RELS.replace("</Relationships>", &format!("{padding}</Relationships>"));
        assert!(rels.len() > 200_000);
        let resources = object(1, "", &[cube([0.0; 3], [1.0; 3], false, &none)]);
        let model = model("", &resources, r#"<item objectid="1"/>"#);
        let bytes = crate::threemf::archive(&[
            ("[Content_Types].xml", TYPES.as_bytes()),
            ("_rels/.rels", rels.as_bytes()),
            ("3D/3dmodel.model", model.as_bytes()),
        ]);
        let limits = crate::ThreeMfLimits::DEFAULT.with_bytes(100_000);
        let error = super::read_3mf_document_within(&bytes, T, limits)
            .unwrap_err()
            .to_string();
        assert!(
            error.contains("the part _rels/.rels inflates to"),
            "{error}"
        );
        assert!(read_3mf_document(&bytes, T).is_ok());
    }

    /// A model requiring the boolean extension, or a prefix it never
    /// declares, is refused, the extension named.
    #[test]
    fn an_unknown_required_extension_is_refused_by_name() {
        let boolean = "http://schemas.3mf.io/3dmanufacturing/booleanoperations/2023/07";
        let resources = object(1, "", &[cube([0.0; 3], [1.0; 3], false, &none)]);
        let declared = model(
            &format!(r#"xmlns:b="{boolean}" requiredextensions="b""#),
            &resources,
            r#"<item objectid="1"/>"#,
        );
        let error = read_3mf_document(&package(&declared, None), T)
            .unwrap_err()
            .to_string();
        assert!(error.contains(boolean), "{error}");
        let undeclared = model(
            r#"requiredextensions="q""#,
            &resources,
            r#"<item objectid="1"/>"#,
        );
        let error = read_3mf_document(&package(&undeclared, None), T)
            .unwrap_err()
            .to_string();
        assert!(error.contains("the undeclared prefix q"), "{error}");
    }

    /// A thousand build items of a support object named by ten thousand
    /// bytes: each is warned of, but the import keeps sixteen warnings,
    /// each quoting the name cut to 128 bytes at a character's boundary,
    /// and counts the rest in one more.
    #[test]
    fn warnings_are_bounded_in_number_and_length() {
        let name = format!("a{}", "é".repeat(5_000));
        let items: String = (0..1000).map(|_| r#"<item objectid="1"/>"#).collect();
        let model = model(
            "",
            &object(
                1,
                &format!(r#"name="{name}""#),
                &[cube([0.0; 3], [1.0; 3], false, &none)],
            )
            .replace(r#"type="model""#, r#"type="support""#),
            &items,
        );
        let limits = crate::ThreeMfLimits::DEFAULT.with_warnings(16);
        let import = crate::threemf::read_3mf_within(&package(&model, None), T, limits).unwrap();
        assert_eq!(import.objects.len(), 1000);
        assert_eq!(import.warnings.len(), 17);
        assert_eq!(import.warnings[16], "and 984 more warnings");
        let quoted = format!("a{} is a support structure", "é".repeat(63));
        assert!(
            import.warnings[..16].iter().all(|w| *w == quoted),
            "{:?}",
            import.warnings[0]
        );
        // The document reader drops each, naming it as briefly.
        let document = super::read_3mf_document_within(&package(&model, None), T, limits).unwrap();
        assert_eq!(document.dropped.len(), 1000);
        assert!(
            document.dropped.iter().all(|d| d.len() < 200),
            "{}",
            document.dropped[0]
        );
    }

    /// Required prefixes are named once each, resolved where the model
    /// declares them: a declaration in a comment is not one, and past
    /// eight the rest are counted.
    #[test]
    fn required_extensions_are_named_once_each_from_the_model() {
        let resources = object(1, "", &[cube([0.0; 3], [1.0; 3], false, &none)]);
        let read = |attributes: &str| {
            let model = model(attributes, &resources, r#"<item objectid="1"/>"#);
            read_3mf_document(&package(&model, None), T)
                .unwrap_err()
                .to_string()
        };
        let error = read(r#"xmlns:b="urn:b" requiredextensions="b b b b""#);
        assert_eq!(error.matches("urn:b").count(), 1, "{error}");
        let hidden = model(
            r#"requiredextensions="q""#,
            &format!(r#"<!-- xmlns:q="urn:hidden" -->{resources}"#),
            r#"<item objectid="1"/>"#,
        );
        let error = read_3mf_document(&package(&hidden, None), T)
            .unwrap_err()
            .to_string();
        assert!(error.contains("the undeclared prefix q"), "{error}");
        assert!(!error.contains("hidden"), "{error}");
        let prefixes: Vec<String> = (0..20).map(|k| format!("p{k}")).collect();
        let declared: String = prefixes
            .iter()
            .map(|p| format!(r#" xmlns:{p}="urn:{p}""#))
            .collect();
        let error = read(&format!(
            r#"{declared} requiredextensions="{}""#,
            prefixes.join(" ")
        ));
        assert!(error.contains("and 12 more"), "{error}");
    }

    /// A configuration part with an attribute key of half a megabyte and
    /// no value is passed over with a warning that quotes the key short.
    #[test]
    fn a_malformed_configuration_is_warned_of_briefly() {
        let config = format!(
            r#"<config><object id="1" {}/></config>"#,
            "k".repeat(500_000)
        );
        let resources = object(1, "", &[cube([0.0; 3], [1.0; 3], false, &none)]);
        let bytes = package(
            &model("", &resources, r#"<item objectid="1"/>"#),
            Some(&config),
        );
        let import = read_3mf_document(&bytes, T).unwrap();
        let warning = import
            .warnings
            .iter()
            .find(|w| w.contains("could not be read"))
            .unwrap();
        assert!(warning.len() < 500, "{}", warning.len());
    }

    /// An object with a vertex at NaN is dropped, named; the object beside
    /// it is rebuilt.
    #[test]
    fn an_object_with_a_coordinate_not_a_number_is_dropped_alone() {
        let (vertices, triangles) = cube([0.0; 3], [1.0; 3], false, &none);
        let broken = (vertices.replacen(r#"x="0""#, r#"x="NaN""#, 1), triangles);
        let model = model(
            "",
            &format!(
                "{}{}",
                object(
                    1,
                    r#"name="sound""#,
                    &[cube([3.0; 3], [4.0; 3], false, &none)]
                ),
                object(2, r#"name="broken""#, &[broken]),
            ),
            r#"<item objectid="1"/><item objectid="2"/>"#,
        );
        let import = read_3mf_document(&package(&model, None), T).unwrap();
        assert_eq!(import.solids.len(), 1);
        assert_eq!(import.dropped.len(), 1, "{:?}", import.dropped);
        assert!(import.dropped[0].starts_with("broken:") && import.dropped[0].contains("finite"));
    }

    /// Two resources of one id are refused, the id named.
    #[test]
    fn a_resource_id_defined_twice_is_refused() {
        let model = model(
            "",
            &format!(
                "{}{}",
                object(1, "", &[cube([0.0; 3], [1.0; 3], false, &none)]),
                object(1, "", &[cube([3.0; 3], [4.0; 3], false, &none)]),
            ),
            r#"<item objectid="1"/>"#,
        );
        let error = read_3mf_document(&package(&model, None), T)
            .unwrap_err()
            .to_string();
        assert!(error.contains("defines the resource 1 twice"), "{error}");
    }

    /// A triangle naming a colour past the end of its group reads without
    /// one, with a warning, and the box still rebuilds, its faces red.
    #[test]
    fn a_colour_named_past_its_group_reads_as_none_with_a_warning() {
        let property = |n: usize, _: &str| {
            if n == 0 {
                r#"pid="5" p1="7""#.to_owned()
            } else {
                r#"pid="5" p1="0""#.to_owned()
            }
        };
        let model = model(
            "",
            &format!(
                r##"<basematerials id="5"><base name="red" displaycolor="#FF0000"/><base name="blue" displaycolor="#0000FF"/></basematerials>{}"##,
                object(
                    1,
                    r#"name="block" pid="5" pindex="0""#,
                    &[cube([0.0; 3], [1.0; 3], false, &property)]
                )
            ),
            r#"<item objectid="1"/>"#,
        );
        let import = read_3mf_document(&package(&model, None), T).unwrap();
        assert!(
            import
                .warnings
                .iter()
                .any(|w| w.contains("past the end of its group")),
            "{:?}",
            import.warnings
        );
        assert_eq!(import.solids.len(), 1);
    }
}
