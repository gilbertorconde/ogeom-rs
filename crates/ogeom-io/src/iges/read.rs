//! From an IGES deck to a living model.
//!
//! Two kinds of file arrive under one extension. A *solid* file carries
//! manifold solid B-rep objects (entity 186 over shells, faces, loops, edge
//! lists and vertex lists) and reads bottom-up the way the STEP reader does,
//! sharing what the file shares. A *surface* file, the older and far more
//! common kind, is a loose collection of trimmed surfaces; those become
//! faces, the faces are sewn, and a shell that closes becomes a solid. Both
//! kinds re-derive edge ranges on this kernel's own parameterizations from
//! the endpoint geometry, because a 1980s file's parameterizations are its
//! own business.
//!
//! What the reader does not understand it *counts*: every entity never
//! visited lands in the report's skipped table under its type number, and
//! every compromise is a warning naming the directory entry. Refusals are by
//! name: a conic form this reader does not translate says which form and
//! where, and points at the capability ledger's `io.iges` row for the whole
//! picture.

use super::parse::{Entity, File, Value};
use ogeom_algo::{make_edge_between, make_solid, make_vertex, sew};
use ogeom_core::FastMap;
use ogeom_core::{OgeomResult, Tolerances, ogeom_bail};
use ogeom_doc::Colour;
use ogeom_geom::Curve3d as _;
use ogeom_geom::Transformable as _;
use ogeom_geom::{
    BSplineCurve, BSplineSurface, CircleCurve, ConeSurface, Curve, CylinderSurface, EllipseCurve,
    ExtrusionSurface, HyperbolaCurve, LineCurve, OffsetCurve, OffsetSurface, ParabolaCurve,
    PlaneSurface, RevolutionSurface, SphereSurface, SurfaceGeometry, TorusSurface, TrimmedCurve,
};
use ogeom_math::{
    Circle, Cone, ControlGrid, Cylinder, Direction, Ellipse, Frame, Hyperbola, KnotVector, Matrix3,
    Parabola, Plane, Point, Sphere, Torus, Transform, Vector, Weighted,
};
use ogeom_topo::{Model, Shape, TShapeId};
use std::collections::BTreeMap;

mod annotations;
mod brep;
mod csg;
mod document;
mod faces;
mod geometry;
mod instances;
mod segments;

/// How far an unbounded plane or quadric extends past anything the file uses
/// (the same convention the STEP reader states: a face's trim is its wires,
/// and the surface's domain is only a parameter window).
const SURFACE_EXTENT: f64 = 1e5;

/// Whether an entity is a bounded plane (108, form 1) that is geometry,
/// the plane within its bounding curve. A negative bounded plane (form -1)
/// is a hole only a parent entity could cut, and a view's clipping plane
/// is annotation (use flag 01); neither stands as a face.
fn is_bounded_plane(entity: &Entity) -> bool {
    entity.kind == 108 && entity.form == 1 && (entity.status / 100) % 100 == 0
}

/// The constructive solid entities: the primitives, the solids of revolution
/// and extrusion, the ellipsoid, the boolean tree, the solid assembly and
/// the solid instance.
/// The format's parameter at the start of a conic arc (104) that is an
/// ellipse with its axes along its definition plane's: the angle `t` of the
/// start `(cx + a cos t, cy + b sin t)`, in [0, 2 pi). `None` for a conic
/// whose axes turn, or that is not an ellipse, for which the format states
/// no parameter this reader carries.
fn ellipse_start_angle(conic: &Entity) -> Option<f64> {
    let [a, b, c, d, e, f] = [0, 1, 2, 3, 4, 5].map(|i| conic.at(i).real());
    if b != 0.0 || a == 0.0 || c == 0.0 || (a > 0.0) != (c > 0.0) {
        return None;
    }
    let (cx, cy) = (-d / (2.0 * a), -e / (2.0 * c));
    let rhs = a * cx * cx + c * cy * cy - f;
    let (ra2, rb2) = (rhs / a, rhs / c);
    if ra2 <= 0.0 || rb2 <= 0.0 {
        return None;
    }
    let (sx, sy) = (conic.at(7).real(), conic.at(8).real());
    Some(
        ((sy - cy) / rb2.sqrt())
            .atan2((sx - cx) / ra2.sqrt())
            .rem_euclid(core::f64::consts::TAU),
    )
}

/// The surfaces that bound themselves, and so stand as faces with no trim:
/// parametric spline, ruled, revolved, tabulated, B-spline and offset
/// surfaces (an offset only of one of the others).
const UNTRIMMED_KINDS: [i64; 6] = [114, 118, 120, 122, 128, 140];

const CSG_KINDS: [i64; 12] = [150, 152, 154, 156, 158, 160, 162, 164, 168, 180, 184, 430];

/// The curves that stand as wireframe: circular arc, composite curve, conic
/// arc, copious data, line, parametric spline, rational B-spline and offset
/// curve.
const WIRE_KINDS: [i64; 8] = [100, 102, 104, 106, 110, 112, 126, 130];

/// Whether an entity is a curve that stands as wireframe: one of
/// [`WIRE_KINDS`], copious data only where it draws a path (forms 11 to 13
/// and 63), not a point set or a drafting form.
fn is_wire(entity: &Entity) -> bool {
    WIRE_KINDS.contains(&entity.kind)
        && (entity.kind != 106 || matches!(entity.form, 11 | 12 | 13 | 63))
}

/// Curve segments moved by `motion`.
fn moved_segments(
    segments: Vec<(Curve, (f64, f64))>,
    motion: &Transform,
    tol: Tolerances,
) -> OgeomResult<Vec<(Curve, (f64, f64))>> {
    if *motion == Transform::IDENTITY {
        return Ok(segments);
    }
    segments
        .into_iter()
        .map(|(curve, range)| Ok((curve.transformed(motion, tol)?, range)))
        .collect()
}

/// Whether a parent's matrix carries a child it points at (IGES 5.3,
/// section 3.2.3): the child lies in the parent's definition space and
/// moves with it, unless its subordinate switch says it is only logically
/// dependent (02), which leaves it where its own matrix puts it.
fn carried(child: &Entity) -> bool {
    (child.status / 10_000) % 100 != 2
}

fn physically_owned(entity: &Entity) -> bool {
    matches!((entity.status / 10_000) % 100, 1 | 3)
}

/// The subfigure instances: singular (408), rectangular array (412),
/// circular array (414) and network (420).
const INSTANCE_KINDS: [i64; 4] = [408, 412, 414, 420];

/// How many shapes one instance may place, counting each position's copy
/// of every shape its base holds. An array is a pattern of holes or
/// fasteners; a million placed shapes is past any real file, and arrays
/// nested in arrays multiply, so a file past it is refused as hostile
/// before it exhausts memory.
const MOST_PLACED: usize = 1 << 20;

/// What an import brought in, and what it left behind.
#[derive(Debug, Default)]
pub struct IgesReport {
    /// Millimetres per file unit, as the global section states it.
    pub scale_mm: f64,
    /// Entity types the reader never visited, with counts, keyed as
    /// `"type NNN"` or `"type NNN form F"`. Annotation and drafting land
    /// here by design; geometry landing here is a gap worth reading about.
    pub skipped: BTreeMap<String, usize>,
    /// Everything that imported less than perfectly, one line each.
    pub warnings: Vec<String>,
}

/// A read IGES file: the document, the shapes found, and the report.
#[derive(Debug)]
pub struct IgesImport {
    /// The document everything was built into.
    pub document: ogeom_doc::Document,
    /// One shape per manifold solid, then one per surface group that sewed
    /// closed.
    pub solids: Vec<Shape>,
    /// Sewn shells and loose faces that do not enclose a volume.
    pub sheets: Vec<Shape>,
    /// Wireframe: one wire per independent curve, and one per curve in
    /// each subfigure placement. Wires live in the document's model but
    /// are no part of it, so a document read here writes wherever it did.
    pub wires: Vec<Shape>,
    /// Stand-alone points: one vertex per independent point (116) that is
    /// geometry, and one per point in each subfigure placement. They live
    /// in the document's model as the wires do.
    pub points: Vec<Shape>,
    /// What happened along the way.
    pub report: IgesReport,
}

/// What a subfigure definition, an array's base or any member of either
/// holds at its own coordinates.
#[derive(Clone, Default)]
struct Content {
    solids: Vec<Shape>,
    /// Faces, sewn once placed.
    faces: Vec<Shape>,
    wires: Vec<Shape>,
    points: Vec<Shape>,
}

impl Content {
    fn moved(&self, location: &ogeom_topo::Location) -> Self {
        let moved = |shapes: &[Shape]| shapes.iter().map(|x| x.moved(location)).collect();
        Self {
            solids: moved(&self.solids),
            faces: moved(&self.faces),
            wires: moved(&self.wires),
            points: moved(&self.points),
        }
    }

    fn len(&self) -> usize {
        self.solids.len() + self.faces.len() + self.wires.len() + self.points.len()
    }

    fn extend(&mut self, other: Self) {
        self.solids.extend(other.solids);
        self.faces.extend(other.faces);
        self.wires.extend(other.wires);
        self.points.extend(other.points);
    }
}

/// What each entity holds, by its directory entry and the colour forced on
/// it (its components' bits): one build serves every placement alike.
type Built = FastMap<(i64, Option<[u64; 4]>), Content>;

/// What the independent subfigure instances placed.
#[derive(Default)]
struct Placed {
    solids: Vec<Shape>,
    /// Each placement's faces, sewn, whose shells did not close.
    sheets: Vec<Shape>,
    wires: Vec<Shape>,
    points: Vec<Shape>,
    /// Which instance placed each solid and face, for levels and groups.
    from: Vec<(i64, Shape)>,
}

/// An array's number of positions, refused where it is not positive or
/// is past [`MOST_PLACED`].
fn array_count(de: i64, count: Option<i64>) -> OgeomResult<usize> {
    match count.and_then(|c| usize::try_from(c).ok()) {
        Some(c) if (1..=MOST_PLACED).contains(&c) => Ok(c),
        _ => ogeom_bail!(
            Construction,
            "D{de}: an array of {count:?} positions; it needs 1 to {MOST_PLACED}"
        ),
    }
}

/// The 1-based positions of `count` an array keeps: all of them when its
/// list count (at parameter `at`) is zero; otherwise those its list names
/// when the flag after the count says DO (0), and all but those when it
/// says DON'T (1). Numbers outside the array name no position.
fn kept_positions(array: &Entity, at: usize, count: usize) -> Vec<usize> {
    let listed = array.count(at);
    if listed == 0 {
        return (1..=count).collect();
    }
    let named: std::collections::BTreeSet<usize> = (0..listed)
        .filter_map(|i| usize::try_from(array.at(at + 2 + i).int()).ok())
        .filter(|k| (1..=count).contains(k))
        .collect();
    if array.at(at + 1).int() == 1 {
        (1..=count).filter(|k| !named.contains(k)).collect()
    } else {
        named.into_iter().collect()
    }
}

/// The pieces an edge-list entry resolves to.
type BuiltEdge = (Shape, Curve, (f64, f64));

/// The files a deck's external references (416) name, read from the
/// directory the deck was read from: each by the file name it is referred
/// to by, or why it could not be read.
struct Library {
    /// Where the files are looked for; `None` for a deck handed in as text.
    dir: Option<std::path::PathBuf>,
    files: BTreeMap<String, Result<File, String>>,
}

/// The library of a deck handed in as text, which looks for no files.
static NO_LIBRARY: Library = Library {
    dir: None,
    files: BTreeMap::new(),
};

impl Library {
    /// Every file `root`'s external references name, and every file those
    /// name in turn, each read once.
    fn gather(dir: &std::path::Path, root: &File) -> Self {
        let mut library = Self {
            dir: Some(dir.to_path_buf()),
            files: BTreeMap::new(),
        };
        let mut wanted = referenced_files(root);
        while let Some(name) = wanted.pop() {
            if library.files.contains_key(&name) {
                continue;
            }
            let read = library.read(&name);
            if let Ok(file) = &read {
                wanted.extend(referenced_files(file));
            }
            library.files.insert(name, read);
        }
        library
    }

    /// The file named `name` beside the deck, parsed, and refused where
    /// its global section names it otherwise: the format identifies a
    /// referenced file by the name it gives itself there (IGES 5.3,
    /// section 3.6.4).
    fn read(&self, name: &str) -> Result<File, String> {
        let Some(dir) = &self.dir else {
            return Err("the deck was read as text, with no directory to look in; \
                 read_iges_file looks beside the file"
                .to_owned());
        };
        let path = dir.join(name);
        if !path.is_file() {
            return Err(format!("{} is not there", path.display()));
        }
        let text = std::fs::read_to_string(&path)
            .map_err(|e| format!("{} could not be read: {e}", path.display()))?;
        let file = super::parse::parse(&text).map_err(|e| format!("{}: {e}", path.display()))?;
        let own = file
            .global
            .get(3)
            .and_then(Value::text)
            .map_or("", file_name);
        if own != name {
            return Err(format!(
                "{} names itself \"{own}\" in its global section, not \"{name}\"",
                path.display()
            ));
        }
        Ok(file)
    }

    /// The file an external reference names by `id`.
    fn file(&self, id: &str) -> Result<&File, String> {
        let name = file_name(id);
        match self.files.get(name) {
            Some(Ok(file)) => Ok(file),
            Some(Err(why)) => Err(why.clone()),
            None => Err(self
                .read(name)
                .err()
                .unwrap_or_else(|| format!("\"{name}\" was not gathered with the deck"))),
        }
    }
}

/// The last component of a file identifier, which may carry the sending
/// system's directories in its own spelling (`/`, `\`, a drive's `:` or
/// a bracketed directory's `]`): the name the file is looked for by,
/// beside the deck that refers to it.
fn file_name(id: &str) -> &str {
    id.rsplit(['/', '\\', ':', ']']).next().unwrap_or(id).trim()
}

/// The names of the files `file`'s external references (416) to a
/// definition or a whole file (forms 0 and 1) refer to.
fn referenced_files(file: &File) -> Vec<String> {
    file.entities
        .values()
        .filter(|e| e.kind == 416 && matches!(e.form, 0 | 1))
        .filter_map(|e| e.at(0).text())
        .map(|id| file_name(id).to_owned())
        .filter(|name| !name.is_empty())
        .collect()
}

/// Read an IGES file's geometry.
///
/// An external reference (416) needs the file it names, which a deck
/// handed in as text cannot reach; [`read_iges_file`] reads a deck from
/// disk and finds them beside it. Here every instance of one is refused
/// by name.
///
/// Surfaces the deck leaves outside any manifold solid are sewn, and each
/// closed shell sewing makes bounds a solid. A closed shell is a cavity
/// of another only where its faces face into what it encloses, the
/// other's face out of what that encloses, every face of the one is shown
/// clear of every face of the other by bounds that move with the shells
/// (see [`ogeom_algo::build::nested_solids`]), and the one lies inside the
/// other; a solid with cavities that does not check usable is read as its
/// shells' solids instead, with a warning. Every other closed shell is a
/// solid of its own, turned to face out: a part inside another or across
/// it, and all shells of a deck whose surfaces all face in. A shell facing
/// in that is read so, as a cavity touching its wall, is named in a
/// warning. Sewing turns a shell whose faces disagree to face out, so a
/// deck of mixed orientation reads as separate solids.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if the
/// deck does not parse, its units are unreadable, or it contains nothing this
/// reader translates into shapes. Individual entities that fail to translate
/// become warnings and skipped counts rather than errors; the report says
/// exactly what was compromised.
pub fn read_iges(text: &str, tol: Tolerances) -> OgeomResult<IgesImport> {
    let file = super::parse::parse(text)?;
    read_parsed(&file, &NO_LIBRARY, tol)
}

/// Read an IGES file's geometry from disk, as [`read_iges`] reads a deck,
/// with its external references (416) resolved against the files in the
/// same directory.
///
/// A reference names its file by the identifier the file gives itself as
/// its fourth global parameter (IGES 5.3, section 3.6.4); the file is
/// looked for under that identifier's last component, in the directory
/// `path` is in, and nowhere else. A reference to a definition (form 0)
/// takes the entity the referenced file's index (402, form 12) lists under
/// its symbolic name, and a reference to a whole file (form 1) takes every
/// shape that file reads as, both at that file's own coordinates and units,
/// for the instance that names the reference to place. Files refer on to
/// files the same way. A missing file, one that names itself otherwise,
/// a name its index does not list, a logical reference (form 2) and a
/// reference to a definition the receiving system keeps natively (forms 3
/// and 4) are each refused by name, and the instance placing it with
/// them.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if
/// `path` cannot be read as text, and as [`read_iges`].
pub fn read_iges_file(path: &std::path::Path, tol: Tolerances) -> OgeomResult<IgesImport> {
    let text = match std::fs::read_to_string(path) {
        Ok(text) => text,
        Err(e) => ogeom_bail!(Construction, "{} could not be read: {e}", path.display()),
    };
    let file = super::parse::parse(&text)?;
    let dir = path.parent().unwrap_or_else(|| std::path::Path::new(""));
    let library = Library::gather(dir, &file);
    read_parsed(&file, &library, tol)
}

/// [`read_iges`] of a parsed deck, its external references resolved in
/// `library`.
fn read_parsed(file: &File, library: &Library, tol: Tolerances) -> OgeomResult<IgesImport> {
    let Some(scale_mm) = file.scale_mm() else {
        ogeom_bail!(
            Construction,
            "IGES global section names units this reader cannot convert to millimetres"
        );
    };
    let mut reader = Reader::new(file, Model::new(), scale_mm, library, tol);
    let on_sheets = on_sheets(file);
    let construction_des = construction_entities(file, &on_sheets);

    // Logical membership alone leaves a solid at top level.
    let mut solids: Vec<(i64, Shape)> = Vec::new();
    let solid_des: Vec<i64> = file
        .entities
        .iter()
        .filter(|(_, e)| e.kind == 186 && !physically_owned(e))
        .map(|(de, _)| *de)
        .collect();
    let total = solid_des.len() as u64;
    for (done, de) in solid_des.into_iter().enumerate() {
        ogeom_core::progress::checkpoint()?;
        ogeom_core::progress::stage_at("iges: solid", done as u64 + 1, total);
        match reader.coloured_solid(de, None) {
            Ok(solid) => solids.push((de, solid)),
            Err(e) => reader
                .report
                .warnings
                .push(format!("D{de}: manifold solid failed to build: {e}")),
        }
    }

    // Then the surface file: every *independent* trimmed or bounded surface
    // becomes a face; the faces sew; closed shells become solids. Subordinate
    // entities belong to something else and are not top-level geometry; the
    // subordinate switch is the second two-digit field of the status word.
    let mut faces = Vec::new();
    // The directory entry each face was read from.
    let mut face_des = Vec::new();
    // Which directory entry built which shape, for levels and groups.
    let mut built_from: Vec<(i64, Shape)> = solids.clone();
    let trimmed_des: Vec<i64> = file
        .entities
        .iter()
        .filter(|(de, e)| {
            matches!(e.kind, 143 | 144)
                && (e.status / 10_000) % 100 == 0
                && !reader.visited.contains_key(de)
                && !construction_des.contains(de)
        })
        .map(|(de, _)| *de)
        .collect();
    let total = trimmed_des.len() as u64;
    reader.trim_poles = reader.poles_of_trims(&trimmed_des);
    for (done, de) in trimmed_des.into_iter().enumerate() {
        ogeom_core::progress::checkpoint()?;
        ogeom_core::progress::stage_at("iges: face", done as u64 + 1, total);
        match reader.face(de) {
            Ok(face) => {
                built_from.push((de, face.clone()));
                reader.record_face(de, &face, None, None);
                faces.push(face);
                face_des.push(de);
            }
            Err(e) => reader
                .report
                .warnings
                .push(format!("D{de}: trimmed surface failed to build: {e}")),
        }
    }
    // Untrimmed surfaces: every independent bounded surface no trimmed
    // surface or solid took is the face its own bounds enclose, and every
    // independent bounded plane the face its curve encloses, sewn with the
    // rest.
    let bare_des: Vec<i64> = file
        .entities
        .iter()
        .filter(|(de, e)| {
            (UNTRIMMED_KINDS.contains(&e.kind) || is_bounded_plane(e))
                && (e.status / 10_000) % 100 == 0
                && !reader.visited.contains_key(de)
                && !construction_des.contains(de)
        })
        .map(|(de, _)| *de)
        .collect();
    for de in bare_des {
        match reader.untrimmed_face(de) {
            Ok(face) => {
                built_from.push((de, face.clone()));
                reader.record_face(de, &face, None, None);
                faces.push(face);
                face_des.push(de);
            }
            Err(e) => reader
                .report
                .warnings
                .push(format!("D{de}: untrimmed surface failed to build: {e}")),
        }
    }
    let mut sheets = Vec::new();
    if !faces.is_empty() {
        let sewn = sew(&mut reader.model, &faces, tol)?;
        reader.trace_colours(&faces, &sewn.history, None, None);
        for (face, de) in faces.iter().zip(&face_des) {
            if sewn.history.is_deleted(face) {
                reader.report.warnings.push(format!(
                    "D{de}: surface left out: once sewn its boundary encloses nothing"
                ));
            }
        }
        let mut closed = Vec::new();
        for shell in &sewn.shells {
            // A face's seam sewn from two edges is one edge holding its
            // column as plain pcurves; it is made the seam it is.
            ogeom_algo::join_seam_columns(&mut reader.model, shell, tol)?;
            if ogeom_algo::is_shell_closed(&reader.model, shell)? {
                closed.push(shell.clone());
            } else {
                sheets.push(shell.clone());
            }
        }
        for solid in solids_of_closed_shells(
            &mut reader.model,
            &closed,
            "trimmed surfaces",
            &mut reader.report.warnings,
            tol,
        )? {
            solids.push((0, solid));
        }
    }

    // Constructive solids: every independent primitive, boolean tree,
    // assembly and instance.
    let csg_des: Vec<i64> = file
        .entities
        .iter()
        .filter(|(de, e)| {
            CSG_KINDS.contains(&e.kind)
                && (e.status / 10_000) % 100 == 0
                && !reader.visited.contains_key(de)
        })
        .map(|(de, _)| *de)
        .collect();
    for de in csg_des {
        match reader.csg_solids(de, None) {
            Ok(built) => {
                for solid in built {
                    built_from.push((de, solid.clone()));
                    solids.push((de, solid));
                }
            }
            Err(e) => reader
                .report
                .warnings
                .push(format!("D{de}: constructive solid failed to build: {e}")),
        }
    }

    // Subfigure instances: each independent 408 places its definition, and
    // each 412 and 414 its base at every position its pattern keeps, built
    // once and shared by every placement.
    let placed = reader.subfigure_instances(tol)?;
    solids.extend(placed.solids.into_iter().map(|s| (0, s)));
    sheets.extend(placed.sheets);
    built_from.extend(placed.from);
    let mut wires = placed.wires;
    let mut points = placed.points;

    // Wireframe: every independent curve that is geometry (use flag 00, so
    // not a parameter-space curve, construction or annotation), that no
    // drawing lists and that nothing above took, as a wire.
    let curve_des: Vec<i64> = file
        .entities
        .iter()
        .filter(|(de, e)| {
            is_wire(e)
                && (e.status / 10_000) % 100 == 0
                && (e.status / 100) % 100 == 0
                && !on_sheets.contains(de)
                && !reader.visited.contains_key(de)
        })
        .map(|(de, _)| *de)
        .collect();
    // Each free curve's and point's name: its Name property, else its
    // label, kept on its node once the document stands.
    let mut free_names = Vec::new();
    for de in curve_des {
        match reader.wireframe(de, None) {
            Ok(wire) => {
                free_names.push((de, wire.clone()));
                built_from.push((de, wire.clone()));
                wires.push(wire);
            }
            Err(e) => reader
                .report
                .warnings
                .push(format!("D{de}: curve failed to build: {e}")),
        }
    }

    // Stand-alone points: every independent point that is geometry, that
    // no drawing lists and that nothing above took, as a vertex.
    let point_des: Vec<i64> = file
        .entities
        .iter()
        .filter(|(de, e)| {
            e.kind == 116
                && (e.status / 10_000) % 100 == 0
                && (e.status / 100) % 100 == 0
                && !on_sheets.contains(de)
                && !reader.visited.contains_key(de)
        })
        .map(|(de, _)| *de)
        .collect();
    for de in point_des {
        match reader.point(de, None) {
            Ok(point) => {
                free_names.push((de, point.clone()));
                built_from.push((de, point.clone()));
                points.push(point);
            }
            Err(e) => reader
                .report
                .warnings
                .push(format!("D{de}: point failed to build: {e}")),
        }
    }

    // Construction geometry: every entity [`construction_entities`] names
    // that nothing above took, in directory order, by its name.
    let mut construction = Vec::new();
    for de in construction_des {
        if reader.visited.contains_key(&de) {
            continue;
        }
        match reader.construction_item(de) {
            Ok(Some(geometry)) => {
                if reader.colour_of(de).is_some() {
                    reader.report.warnings.push(format!(
                        "D{de}: its colour is not read: construction geometry carries no colour"
                    ));
                }
                let name = reader
                    .long_name(de)
                    .or_else(|| file.entity(de).map(|e| e.label.clone()))
                    .filter(|n| !n.is_empty())
                    .unwrap_or_else(|| format!("construction-{}", construction.len()));
                construction.push((name, geometry));
            }
            Ok(None) => {}
            Err(e) => reader
                .report
                .warnings
                .push(format!("D{de}: construction item failed to build: {e}")),
        }
    }

    if solids.is_empty()
        && sheets.is_empty()
        && wires.is_empty()
        && points.is_empty()
        && construction.is_empty()
    {
        // A deck that *had* candidates which all failed is a different
        // refusal from one with nothing to try, and the warnings say why.
        if reader.report.warnings.is_empty() {
            ogeom_bail!(
                Construction,
                "the IGES file contains no manifold solid, no independent \
                 trimmed or untrimmed surface, no independent curve or \
                 point and no construction geometry this reader translates"
            );
        }
        ogeom_bail!(
            Construction,
            "every shape in the IGES file failed to build: {}",
            reader.report.warnings.join("; ")
        );
    }

    if reader.vertex_misses.0 > 0 {
        let (count, worst) = reader.vertex_misses;
        reader.report.warnings.push(format!(
            "{count} vertices sat off the curve ends they bound, by up to {worst:.2e}; \
             their tolerances grew to say so"
        ));
    }
    if reader.range_holds.0 > 0 {
        let (count, worst) = reader.range_holds;
        reader.report.warnings.push(format!(
            "{count} B-spline curves had ranges past their knots, held to the knots, \
             moving their ends by up to {worst:.2e}"
        ));
    }
    crate::bodies::rechart_beside_poles(
        &mut reader.model,
        solids.iter().map(|(_, s)| s).chain(sheets.iter()),
        &mut reader.report.warnings,
        tol,
    )?;
    let (callouts, dimensions) = reader.annotations();
    // Groups and level lists become layers once the document stands.
    for (de, entity) in &file.entities {
        if (entity.kind == 402 && matches!(entity.form, 1 | 7 | 14 | 15))
            || (entity.kind == 406 && entity.form == 1)
        {
            reader.visited.insert(*de, ());
        }
    }
    // The solids' long names, read before the count below so their Name
    // properties count as read.
    let names: Vec<Option<String>> = solids.iter().map(|(de, _)| reader.long_name(*de)).collect();
    let free_names: Vec<(Shape, String)> = free_names
        .into_iter()
        .filter_map(|(de, shape)| {
            let name = reader
                .long_name(de)
                .or_else(|| file.entity(de).map(|e| e.label.trim().to_owned()))
                .filter(|n| !n.is_empty())?;
            Some((shape, name))
        })
        .collect();
    let mut document = reader.document(&solids, &names, &sheets, construction);
    for (shape, name) in free_names {
        document.set_name(&shape, name);
    }
    let mut edges = Vec::new();
    for wire in &wires {
        edges.extend(document.model().children_of(wire)?);
    }
    for shape in wires.iter().chain(&points).chain(&edges) {
        if let Some(&colour) = reader.colours.get(&shape.node()) {
            document.set_colour(shape, colour);
        }
    }
    // Everything never visited, the colour definitions the document
    // read included, counted by type and form.
    for (de, entity) in &file.entities {
        if !reader.visited.contains_key(de) {
            let key = if entity.form == 0 {
                format!("type {}", entity.kind)
            } else {
                format!("type {} form {}", entity.kind, entity.form)
            };
            *reader.report.skipped.entry(key).or_default() += 1;
        }
    }
    {
        let pmi = document.pmi_mut();
        let base = pmi.dimensions.len();
        for (i, dimension) in dimensions.into_iter().enumerate() {
            let (callout, dimension) = dimension;
            pmi.dimensions.push(dimension);
            let mut callout = callout;
            callout.annotates = Some(ogeom_doc::Annotated::Dimension(base + i));
            pmi.callouts.push(callout);
        }
        pmi.callouts.extend(callouts);
    }
    layers(file, &mut document, &built_from, &mut reader.report);
    let solids = solids.into_iter().map(|(_, s)| s).collect();
    Ok(IgesImport {
        document,
        solids,
        sheets,
        wires,
        points,
        report: reader.report,
    })
}

#[derive(Clone, Copy, PartialEq, Eq, Hash)]
enum ColourWarning {
    Invalid,
    Merge,
    Hierarchy,
}

struct Reader<'a> {
    file: &'a File,
    /// The files the deck's external references name.
    library: &'a Library,
    model: Model,
    report: IgesReport,
    /// Every directory entry the reader consumed, for the skipped table.
    visited: BTreeMap<i64, ()>,
    /// Vertices by (vertex-list DE, 1-based index), shared, which is what
    /// lets a closed shell close.
    vertices: FastMap<(i64, i64), Shape>,
    /// Edges by (edge-list DE, 1-based index), for the same reason.
    edges: FastMap<(i64, i64), BuiltEdge>,
    /// Edges cut where their curve runs through a pole of a face they
    /// bound: the pieces, in order along the curve.
    pieces: FastMap<(i64, i64), Vec<Shape>>,
    /// The vertices made at poles, shared by every piece that meets one.
    pole_vertices: Vec<Shape>,
    /// The chart poles of every surface among the trimmed surfaces being
    /// read to sew together: each boundary segment through one is cut
    /// there, whichever face it bounds.
    trim_poles: Vec<Point>,
    /// Vertices a curve end missed by more than the confusion tolerance
    /// and that widened to cover it: how many, and the widest miss.
    vertex_misses: (usize, f64),
    /// B-spline curves whose file range ran past their knots and was held
    /// to them: how many, each entity counted once however often it is
    /// read, and the largest bound on how far that moved an end.
    range_holds: (usize, f64),
    /// The entities [`Reader::range_holds`] has counted.
    range_held: ogeom_core::FastSet<i64>,
    /// Edge images derived ahead of the face walk, by the face (510) that
    /// wants them and the bits of the edge's range, each with the curve
    /// it was derived for: [`Reader::image_of`] takes one whose curve is
    /// the edge's, and derives any other itself.
    images: FastMap<(i64, u64, u64), Vec<(Curve, DerivedImage)>>,
    /// The face (510) being built, whose prepared images apply.
    face_de: Option<i64>,
    /// Resolved in the deck that owns the directory entry, before a
    /// placement, sewing or boolean can carry the colour to another face.
    colours: FastMap<TShapeId, Colour>,
    colour_warned: ogeom_core::FastSet<(i64, ColourWarning)>,
    /// How many curve, surface or shell builders are open on the stack.
    /// Entities refer to entities of their own kind (a composite curve to
    /// its pieces, an offset surface to its basis), so a file that refers
    /// in a circle would otherwise recurse until the stack runs out.
    depth: u32,
    tol: Tolerances,
}

/// How deep entities of one kind may refer to one another. Real files nest
/// a handful of levels; a chain this long is a cycle or a hostile file.
const MOST_NESTING: u32 = 64;

impl<'a> Reader<'a> {
    fn new(
        file: &'a File,
        model: Model,
        scale_mm: f64,
        library: &'a Library,
        tol: Tolerances,
    ) -> Self {
        Reader {
            file,
            library,
            model,
            report: IgesReport {
                scale_mm,
                ..IgesReport::default()
            },
            visited: BTreeMap::new(),
            vertices: FastMap::default(),
            edges: FastMap::default(),
            pieces: FastMap::default(),
            pole_vertices: Vec::new(),
            trim_poles: Vec::new(),
            vertex_misses: (0, 0.0),
            range_holds: (0, 0.0),
            range_held: ogeom_core::FastSet::default(),
            images: FastMap::default(),
            face_de: None,
            colours: FastMap::default(),
            colour_warned: ogeom_core::FastSet::default(),
            depth: 0,
            tol,
        }
    }

    /// Run a builder one level deeper, refusing past [`MOST_NESTING`].
    fn nested<T>(&mut self, build: impl FnOnce(&mut Self) -> OgeomResult<T>) -> OgeomResult<T> {
        if self.depth >= MOST_NESTING {
            ogeom_bail!(
                Construction,
                "entities refer to one another more than {MOST_NESTING} deep; \
                 the file refers in a circle"
            );
        }
        self.depth += 1;
        let built = build(self);
        self.depth -= 1;
        built
    }

    fn entity(&mut self, de: i64) -> OgeomResult<&'a Entity> {
        let Some(entity) = self.file.entity(de) else {
            ogeom_bail!(Construction, "IGES pointer D{de} names no entity");
        };
        // The parser reads `inf`, `NaN` and exponents past the range of a
        // double as reals, and no geometry is built on one: no test of it
        // settles anything. A colour definition is read off the file
        // itself, and keeps its own leniency.
        if let Some((i, x)) = entity.params.iter().enumerate().find_map(|(i, v)| match v {
            Value::Real(x) if !x.is_finite() => Some((i, *x)),
            _ => None,
        }) {
            ogeom_bail!(
                Construction,
                "IGES entity D{} (type {}) gives its parameter {} as {x}, which is not a finite number",
                de.abs(),
                entity.kind,
                i + 1
            );
        }
        if self.visited.insert(de.abs(), ()).is_none() && entity.status / 1_000_000 == 1 {
            self.report.warnings.push(format!(
                "D{}: blanked type {} imported without visibility control",
                de.abs(),
                entity.kind
            ));
        }
        Ok(entity)
    }

    /// The model-space transform an entity carries, identity when none. A
    /// transformation entity may itself be transformed; that composes.
    fn placement(&mut self, entity: &Entity) -> OgeomResult<Transform> {
        self.placement_within(entity, 0)
    }

    /// [`Self::placement`], `depth` transforms in. A chain of transforms
    /// longer than any real file writes is a cycle (a transform placed by
    /// itself), refused rather than followed until the stack runs out.
    fn placement_within(&mut self, entity: &Entity, depth: u32) -> OgeomResult<Transform> {
        const MOST_CHAINED: u32 = 32;
        if entity.transform == 0 {
            return Ok(Transform::IDENTITY);
        }
        if depth >= MOST_CHAINED {
            ogeom_bail!(
                Construction,
                "transforms chain more than {MOST_CHAINED} deep; the file places a \
                 transform by itself"
            );
        }
        let de = entity.transform;
        let t = self.entity(de)?;
        if t.kind != 124 {
            ogeom_bail!(
                Construction,
                "D{de}: a transformation pointer names a type {} entity",
                t.kind
            );
        }
        let v = |i: usize| t.at(i).real();
        let s = self.report.scale_mm;
        let linear = Matrix3::new([[v(0), v(1), v(2)], [v(4), v(5), v(6)], [v(8), v(9), v(10)]]);
        let translation = Vector::new(v(3) * s, v(7) * s, v(11) * s);
        let m = Transform::from_parts(linear, 1.0, translation, self.tol.angular())?;
        if t.transform != 0 {
            let outer = self.placement_within(t, depth + 1)?;
            return Ok(outer * m);
        }
        Ok(m)
    }

    /// The motion that takes a child `parent` points at on from where its
    /// own placement puts it into model space: the parent's placement
    /// where the child is [`carried`], none where not.
    fn parent_motion(&mut self, parent: &Entity, child: i64) -> OgeomResult<Transform> {
        if self.file.entity(child).is_none_or(carried) {
            self.placement(parent)
        } else {
            Ok(Transform::IDENTITY)
        }
    }

    /// The motion that takes a child `parent` points at, once its own
    /// placement has put it, into the parent's definition space: none for
    /// a child [`carried`] by the parent's matrix, and the inverse of that
    /// matrix for one that is not, so that the parent's placement of what
    /// it builds leaves that child where it stands.
    fn definition_motion(&mut self, parent: &Entity, child: i64) -> OgeomResult<Option<Transform>> {
        if parent.transform == 0 || self.file.entity(child).is_none_or(carried) {
            return Ok(None);
        }
        let placement = self.placement(parent)?;
        if placement == Transform::IDENTITY {
            return Ok(None);
        }
        Ok(Some(placement.inverse()?))
    }
}

/// The entities that are construction geometry (entity use flag 06, IGES
/// 5.3, section 2.2.4.4.9.3) standing independent and on no drawing, of the
/// kinds a document's construction holds: a point (116); a curve that
/// stands as wireframe; a transformation matrix (124) no entity is placed
/// by, as the axis it takes the world frame to; a surface that bounds
/// itself and that no trimmed or bounded surface bounds; and a trimmed
/// surface (144) over the whole of one. A trimmed surface with a boundary
/// of its own has no construction form, and reads as a face as any other.
fn construction_entities(file: &File, on_sheets: &std::collections::BTreeSet<i64>) -> Vec<i64> {
    let placements: std::collections::BTreeSet<i64> =
        file.entities.values().map(|e| e.transform.abs()).collect();
    let bases: std::collections::BTreeSet<i64> = file
        .entities
        .values()
        .filter_map(|e| match e.kind {
            143 => Some(e.at(1).int().abs()),
            144 => Some(e.at(0).int().abs()),
            _ => None,
        })
        .collect();
    let bounds_itself = |de: i64| {
        file.entity(de)
            .is_some_and(|b| UNTRIMMED_KINDS.contains(&b.kind))
    };
    file.entities
        .iter()
        .filter(|(de, e)| {
            (e.status / 10_000) % 100 == 0
                && (e.status / 100) % 100 == 6
                && !on_sheets.contains(de)
                && match e.kind {
                    116 => true,
                    124 => !placements.contains(de),
                    144 => e.at(1).int() == 0 && e.count(2) == 0 && bounds_itself(e.at(0).int()),
                    kind if UNTRIMMED_KINDS.contains(&kind) => !bases.contains(de),
                    _ => is_wire(e),
                }
        })
        .map(|(de, _)| *de)
        .collect()
}

/// The entities a drawing (404) lists as its own annotation: they live on
/// the sheet, not on the part.
fn on_sheets(file: &File) -> std::collections::BTreeSet<i64> {
    let mut on_sheets = std::collections::BTreeSet::new();
    for entity in file.entities.values().filter(|e| e.kind == 404) {
        let views = entity.count(0);
        let at = 1 + 3 * views;
        let count = entity.count(at);
        for i in 0..count {
            on_sheets.insert(entity.at(at + 1 + i).int().abs());
        }
    }
    on_sheets
}

/// The file's levels and groups as the document's layers: every shape on
/// the layer of the level its entity sits on (a negative level names a
/// definition-levels property listing several), and every group (402,
/// forms 1, 7, 14 and 15) a layer named by the group's label holding the
/// shapes its members built.
fn layers(
    file: &File,
    document: &mut ogeom_doc::Document,
    built_from: &[(i64, Shape)],
    report: &mut IgesReport,
) {
    let mut by_name: FastMap<String, ogeom_doc::LayerId> = FastMap::default();
    let mut layer = |document: &mut ogeom_doc::Document, name: String| {
        *by_name
            .entry(name.clone())
            .or_insert_with(|| document.add_layer(name))
    };
    for (de, shape) in built_from {
        let Some(entity) = file.entity(*de) else {
            continue;
        };
        let levels: Vec<i64> = if entity.level > 0 {
            vec![entity.level]
        } else if entity.level < 0 {
            match file.entity(-entity.level) {
                Some(p) if p.kind == 406 && p.form == 1 => {
                    let n = p.count(0);
                    (0..n).map(|i| p.at(1 + i).int()).collect()
                }
                _ => {
                    report
                        .warnings
                        .push(format!("D{de}: its level names no levels property"));
                    Vec::new()
                }
            }
        } else {
            Vec::new()
        };
        for level in levels {
            let id = layer(document, format!("level {level}"));
            document.place_on_layer(shape, id);
        }
    }
    for (de, group) in &file.entities {
        if group.kind != 402 || !matches!(group.form, 1 | 7 | 14 | 15) {
            continue;
        }
        let n = group.count(0);
        let members: Vec<i64> = (0..n).map(|i| group.at(1 + i).int().abs()).collect();
        let shapes: Vec<&Shape> = built_from
            .iter()
            .filter(|(from, _)| members.contains(from))
            .map(|(_, s)| s)
            .collect();
        if shapes.is_empty() {
            continue;
        }
        let name = if group.label.is_empty() {
            format!("group D{de}")
        } else {
            group.label.clone()
        };
        let id = layer(document, name);
        for shape in shapes {
            document.place_on_layer(shape, id);
        }
    }
}

/// A trimmed carrier where the range is a strict part of the domain: a
/// generatrix used by a sweep is exactly its stated span.
/// What deriving an edge's image asks of the reader besides the image: a
/// warning to add, or a gap the edge must state, in the order they arise.
enum Effect {
    Warn(String),
    Gap(f64),
}

/// An edge's image on a surface, `None` where none could be derived, and
/// what deriving it asks of the reader.
type DerivedImage = (Option<ogeom_geom::PlanarCurve>, Vec<Effect>);

/// A frame with the given axis direction, reference direction chosen stably.
fn frame_about(origin: Point, axis: Direction, tol: Tolerances) -> OgeomResult<Frame> {
    let seed = if axis.vector().dot(Vector::X).abs() < 0.9 {
        Vector::X
    } else {
        Vector::Y
    };
    let x = Direction::from_cross(axis.vector(), seed, tol)?;
    Frame::new(origin, axis, x, tol)
}

/// The solids sewn closed shells bound, a shell facing into what it
/// encloses, lying inside one facing out and shown apart from it, the void
/// it bounds there (see [`ogeom_algo::build::nested_solids`]); every other
/// shell is the solid it bounds. A solid with voids that checks broken is
/// read as its shells' solids instead, each on its own, and `warnings`
/// says so, after `whose`, as it names a shell facing in that is read as a
/// solid of its own.
fn solids_of_closed_shells(
    model: &mut Model,
    shells: &[Shape],
    whose: &str,
    warnings: &mut Vec<String>,
    tol: Tolerances,
) -> OgeomResult<Vec<Shape>> {
    let alone = |model: &mut Model, shell: &Shape| -> OgeomResult<Shape> {
        Ok(make_solid(model, std::slice::from_ref(shell))?.shape)
    };
    if shells.len() < 2 {
        return shells.iter().map(|shell| alone(model, shell)).collect();
    }
    let nested = match ogeom_algo::build::nested_solids(model, shells, tol) {
        Ok(nested) => nested,
        Err(e) => {
            warnings.push(format!(
                "{whose}: the closed shells could not be placed against each other ({e}), so \
                 each is read as a solid of its own"
            ));
            return shells.iter().map(|shell| alone(model, shell)).collect();
        }
    };
    let mut solids = Vec::new();
    let alone_facing_in = nested
        .iter()
        .filter(|n| n.faced_in && n.shells.len() == 1)
        .count();
    match alone_facing_in {
        0 => {}
        1 => warnings.push(format!(
            "{whose}: a closed shell facing in could not be shown to be a cavity of any \
             other and is read as a solid of its own"
        )),
        k => warnings.push(format!(
            "{whose}: {k} closed shells facing in could not be shown to be cavities of any \
             other and are each read as a solid of their own"
        )),
    }
    for ogeom_algo::build::NestedSolid {
        solid,
        shells: bounding,
        ..
    } in nested
    {
        if bounding.len() == 1 {
            solids.push(solid);
            continue;
        }
        let found = ogeom_algo::check(model, &solid, tol)?;
        if found.is_usable() {
            solids.push(solid);
            continue;
        }
        let what = found
            .problems
            .iter()
            .find(|p| p.severity == ogeom_algo::Severity::Broken)
            .map_or_else(String::new, |p| p.what.clone());
        warnings.push(format!(
            "{whose}: a shell with {} cavities in it reads as a broken solid \
             ({what}), so each of the {} shells is read as a solid of its own",
            bounding.len() - 1,
            bounding.len()
        ));
        for &k in &bounding {
            solids.push(alone(model, &shells[k])?);
        }
    }
    Ok(solids)
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests;
