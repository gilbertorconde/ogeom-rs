//! 3MF from and to a document: its parts' solids as the package's objects,
//! with the colours the document gives them and their faces.
//!
//! The writer meshes each placed solid and writes it through
//! [`write_3mf`]: the solid's colour as the object's base material, and,
//! where a face shows a colour of its own, every triangle's face colour in
//! a colour group. The reader (feature `threemf-document`) reads the
//! package through [`read_3mf`], rebuilds each part object as a solid from
//! its mesh, and gives each rebuilt face the colour its triangles show.

use ogeom_core::{OgeomResult, Tolerances};
use ogeom_doc::{Colour, Document};
use ogeom_mesh::Deflection;
use ogeom_topo::{Filter, ShapeType, Triangulation};

use crate::threemf::{Object, write_3mf};

/// The colour a triangle is written with where neither its face nor its
/// solid has one, in an object some of whose faces do: the format gives
/// every triangle of such an object a colour.
const UNCOLOURED: [f64; 4] = [0.8, 0.8, 0.8, 1.0];

const fn rgba(colour: Colour) -> [f64; 4] {
    [colour.r, colour.g, colour.b, colour.a]
}

/// One object to write: its mesh, its name, its colour and its triangles'.
struct Body {
    mesh: Triangulation,
    name: String,
    colour: Option<[f64; 4]>,
    colours: Option<Vec<[f64; 4]>>,
}

/// Write a document's parts as a 3MF package: one object per solid of each
/// placed part (a part with no solid as one object of its faces), meshed
/// to `deflection` where its occurrence places it.
///
/// An object's colour is its solid's as the document resolves it in that
/// occurrence (the instance's, else the solid's own, else the part's), and
/// is written as a base material. Where a face shows a colour other than
/// its solid's, every triangle takes its face's colour (the instance's,
/// else the face's own, else the solid's), written as a colour group; a
/// triangle with no colour at all then takes a light grey, since the
/// format colours every triangle of such an object. Objects are named
/// after the solid's name in the document, else the occurrence's path.
///
/// # Errors
///
/// What meshing a solid raises, and what [`write_3mf`] raises.
pub fn write_3mf_document(
    document: &Document,
    deflection: Deflection,
    tol: Tolerances,
) -> OgeomResult<Vec<u8>> {
    let model = document.model();
    let mut bodies: Vec<Body> = Vec::new();
    for root in document.roots() {
        for occurrence in document.occurrences_of(root)? {
            let solids =
                ogeom_topo::explore(model, &occurrence.shape, Filter::OfType(ShapeType::Solid))?;
            let shapes = if solids.is_empty() {
                vec![occurrence.shape.clone()]
            } else {
                solids
            };
            let several = shapes.len() > 1;
            for (k, shape) in shapes.iter().enumerate() {
                let welded =
                    ogeom_mesh::triangulate_with_faces(model, shape, deflection, None, tol)?;
                if welded.mesh.triangles.is_empty() {
                    continue;
                }
                let colour = document
                    .resolved_occurrence_colour(&occurrence, shape)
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
                let painted = faces.iter().any(|c| *c != colour);
                let colours = painted.then(|| {
                    welded
                        .triangle_faces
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
                let name = document.name_of(shape).map_or_else(
                    || {
                        if several {
                            format!("{}/{}", occurrence.path, k + 1)
                        } else {
                            occurrence.path.clone()
                        }
                    },
                    str::to_owned,
                );
                bodies.push(Body {
                    mesh: welded.mesh,
                    name,
                    colour,
                    colours,
                });
            }
        }
    }
    let objects: Vec<Object<'_>> = bodies
        .iter()
        .map(|body| Object {
            name: Some(body.name.clone()),
            colour: body.colour,
            colours: body.colours.clone(),
            ..Object::new(&body.mesh)
        })
        .collect();
    write_3mf(&objects)
}

#[cfg(feature = "threemf-document")]
pub use read::{ThreeMfDocumentImport, read_3mf_document};

#[cfg(feature = "threemf-document")]
mod read {
    use ogeom_core::{FastMap, OgeomResult, Tolerances};
    use ogeom_doc::{Colour, Document};
    use ogeom_mesh::{Bvh, Deflection};
    use ogeom_topo::{Filter, Model, Shape, ShapeType, Triangulation};

    use crate::mesh_read::MeshColours;
    use crate::threemf::{ObjectRole, ObjectType, read_3mf};

    /// The share of a face's sampled points whose source triangles must
    /// show one colour for the face to take it. Points next to the face's
    /// border may find a neighbour's triangle nearest, across a crease the
    /// rebuilt surface rounds by up to its chord.
    const AGREEING: f64 = 0.9;

    /// One object rebuilt: its name, its shape, whether it closed, its
    /// colour and its faces' colours.
    struct Rebuilt {
        name: String,
        shape: Shape,
        closed: bool,
        colour: Option<[f64; 4]>,
        faces: Vec<(Shape, [f64; 4])>,
    }

    /// The most points a face is sampled at.
    const SAMPLES: usize = 64;

    /// What [`read_3mf_document`] built.
    #[derive(Debug)]
    #[non_exhaustive]
    pub struct ThreeMfDocumentImport {
        /// One part per object rebuilt, named after the object, coloured
        /// as the object is and its faces as their triangles are.
        pub document: Document,
        /// The solids rebuilt, from objects whose meshes close.
        pub solids: Vec<Shape>,
        /// The shells kept, from objects whose meshes do not close.
        pub shells: Vec<Shape>,
        /// The objects not rebuilt, each with why: support structure and
        /// other objects that are not parts, empty meshes, and meshes no
        /// solid or shell could be rebuilt from.
        pub dropped: Vec<String>,
        /// What reading the package and rebuilding its objects found.
        pub warnings: Vec<String>,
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

    /// The colour most of `face`'s sampled points find on their nearest
    /// source triangle, where at least [`AGREEING`] of them do; `Err` with
    /// how many colours they found where they disagree.
    fn face_colour(
        model: &Model,
        face: &Shape,
        source: (&Triangulation, &MeshColours, &Bvh),
        chord: f64,
        tol: Tolerances,
    ) -> OgeomResult<Result<Option<[f64; 4]>, usize>> {
        let (mesh, colours, bvh) = source;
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
            let middle = ogeom_math::Point::new(
                (a.x + b.x + c.x) / 3.0,
                (a.y + b.y + c.y) / 3.0,
                (a.z + b.z + c.z) / 3.0,
            );
            let Some(hit) = bvh.nearest(middle, f64::INFINITY) else {
                continue;
            };
            cast += 1;
            if let Some(colour) = triangle_colour(colours, mesh, hit.triangle as usize) {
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

    /// The triangles of `mesh` in the volumes that are parts, as a mesh of
    /// their own with their colours; the whole mesh where every volume is.
    fn part_volumes(
        object: &crate::threemf::ThreeMfObject,
    ) -> (Triangulation, Option<Vec<[[f64; 4]; 3]>>, bool) {
        let mesh = &object.mesh;
        let kept: Vec<usize> = if object.volumes.iter().all(|v| v.role == ObjectRole::Model) {
            (0..mesh.triangles.len()).collect()
        } else {
            object
                .volumes
                .iter()
                .filter(|v| v.role == ObjectRole::Model)
                .flat_map(|v| v.triangles.clone())
                .collect()
        };
        let whole = kept.len() == mesh.triangles.len();
        let mut out = Triangulation::new();
        out.positions.clone_from(&mesh.positions);
        out.triangles = kept.iter().map(|&t| mesh.triangles[t]).collect();
        let colours = object.colours.as_ref().map(|colours| {
            kept.iter()
                .map(|&t| [0, 1, 2].map(|k| colours.at(mesh, t, k).unwrap_or([1.0, 1.0, 1.0, 1.0])))
                .collect()
        });
        (out, colours, whole)
    }

    /// Read a 3MF package into a document: each part object rebuilt as a
    /// solid where its mesh closes, else kept as a shell, and made a part
    /// of its own.
    ///
    /// The object's colour goes on the part's shape. Where the object's
    /// triangles carry colours, each rebuilt face is sampled at up to 64
    /// points inside it, each point's nearest triangle of the object's
    /// mesh is looked up, and the face takes the colour nine in ten of
    /// those triangles show, unless that is the object's own colour. A
    /// face whose triangles show different colours (coplanar triangles of
    /// two colours the rebuild joined into one face) is left uncoloured,
    /// with a warning.
    ///
    /// Objects that are not parts (support structure, `other`) and the
    /// volumes of an object that are not parts (modifiers, support
    /// blockers and enforcers, negative volumes) are not rebuilt.
    ///
    /// # Errors
    ///
    /// What [`read_3mf`] raises on the package.
    pub fn read_3mf_document(bytes: &[u8], tol: Tolerances) -> OgeomResult<ThreeMfDocumentImport> {
        let import = read_3mf(bytes, tol)?;
        let mut warnings = import.warnings;
        let mut dropped = Vec::new();
        let mut model = Model::new();
        let mut parts: Vec<Rebuilt> = Vec::new();
        for (i, object) in import.objects.iter().enumerate() {
            let name = object
                .name
                .clone()
                .unwrap_or_else(|| format!("object {}", i + 1));
            if object.object_type != ObjectType::Model || object.role != ObjectRole::Model {
                dropped.push(format!(
                    "{name}: not a part ({:?}, {:?})",
                    object.object_type, object.role
                ));
                continue;
            }
            let (mesh, corner_colours, whole) = part_volumes(object);
            if !whole {
                warnings.push(format!(
                    "{name}: volumes that are not parts are left out of the rebuild"
                ));
            }
            if mesh.triangles.is_empty() {
                dropped.push(format!("{name}: no triangles to rebuild"));
                continue;
            }
            let rebuilt = match ogeom_recon::solid_from_mesh(
                &mut model,
                &mesh,
                &ogeom_recon::MeshSolidOptions::default(),
                tol,
            ) {
                Ok(rebuilt) => rebuilt,
                Err(error) => {
                    dropped.push(format!("{name}: {error}"));
                    continue;
                }
            };
            let mut faces = Vec::new();
            if let Some(corners) = corner_colours {
                let colours = MeshColours::PerCorner(corners);
                let bvh = Bvh::build(&mesh)?;
                let chord = bvh.bounds().diagonal() * 1e-2;
                let mut mixed = 0_usize;
                for face in ogeom_topo::explore_unique(&model, &rebuilt.shape, ShapeType::Face)? {
                    match face_colour(&model, &face, (&mesh, &colours, &bvh), chord, tol)? {
                        Ok(Some(colour))
                            if object.colour.is_none_or(|own| key(own) != key(colour)) =>
                        {
                            faces.push((face, colour));
                        }
                        Ok(_) => {}
                        Err(_) => mixed += 1,
                    }
                }
                if mixed > 0 {
                    warnings.push(format!(
                        "{name}: {mixed} rebuilt face(s) span triangles of different colours and are left uncoloured"
                    ));
                }
            }
            parts.push(Rebuilt {
                name,
                shape: rebuilt.shape,
                closed: rebuilt.closed,
                colour: object.colour,
                faces,
            });
        }
        let mut solids = Vec::new();
        let mut shells = Vec::new();
        for part in &parts {
            let kind = if part.closed {
                ShapeType::Solid
            } else {
                ShapeType::Shell
            };
            let found = ogeom_topo::explore(&model, &part.shape, Filter::OfType(kind))?;
            if part.closed {
                solids.extend(found);
            } else {
                shells.extend(found);
            }
        }
        let mut document = Document::over(model);
        for part in parts {
            document.add_part(part.name, part.shape.clone());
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
            warnings,
        })
    }
}
