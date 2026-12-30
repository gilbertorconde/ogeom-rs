//! From parsed exchange structure to a living model.
//!
//! The reader walks every `MANIFOLD_SOLID_BREP` (`BREP_WITH_VOIDS` is one,
//! by subtype) and every `SHELL_BASED_SURFACE_MODEL`, and rebuilds them
//! bottom-up:
//! points, placements, curves and surfaces into geometry; vertices, edges,
//! loops, faces and shells into topology, shared exactly as the file shares
//! them: a vertex referenced by eight edges is one vertex here too, which is
//! what lets a closed shell close. Edge ranges are re-derived on this
//! kernel's own parameterizations from the vertex geometry, because STEP's
//! parameterizations are its own business and carrying them over blind is
//! how off-by-a-period bugs are born. Geometric sets in geometrically
//! bounded representations are construction geometry: named items with no
//! topology, kept on the document under their product.
//!
//! What the reader does not understand it *counts*: every instance never
//! visited lands in the report's skipped table by keyword, and every
//! compromise (a face without a pcurve, a shell that does not close) is a
//! warning with the instance number in it. An import that succeeded with
//! three warnings is a different thing from one that succeeded, and the
//! report is what keeps the difference visible.

use super::parse::{Arg, Instance, Instances};
use ogeom_algo::{
    make_edge_between, make_face_on, make_shell, make_solid, make_vertex, make_wire,
    project_on_curve,
};
use ogeom_core::{FastMap, FastSet};
use ogeom_core::{OgeomResult, Tolerances, ogeom_bail};
use ogeom_doc::ConstructionGeometry;
use ogeom_geom::Curve2d as _;
use ogeom_geom::Curve3d as _;
use ogeom_geom::Surface as _;
use ogeom_geom::Transformable as _;
use ogeom_geom::{
    BSplineCurve, CircleCurve, ConeSurface, Curve, CylinderSurface, EllipseCurve, ExtrusionSurface,
    HyperbolaCurve, LineCurve, ParabolaCurve, PlanarCurve, PlaneSurface, SphereSurface,
    SurfaceGeometry, TorusSurface,
};
use ogeom_math::{
    Axis, Blend as _, Circle, Cone, Cylinder, Direction, Ellipse, Frame, Hyperbola, KnotVector,
    Matrix3, Parabola, Plane, Point, Sphere, Torus, Transform, Vector, Weighted,
};
use ogeom_topo::{Location, Model, Shape};
use std::collections::{BTreeMap, BTreeSet};

mod geometry;
mod pcurves;
mod pmi;
mod products;
mod splines;
mod topology;

use pcurves::{ChartMap, derive_pcurve, in_kernel_units, through_map, walked_back};
use splines::{Patch, expanded_knots, file_degree, implied_knots, join_patches, join_splines};

/// One use a bound makes of an edge: the edge as the loop walks it, the edge
/// as it was built, the file's id for it, and the curve and range it carries.
type BoundUse = (Shape, Shape, u64, Curve, (f64, f64));

/// How a point of space reads on a surface's unbounded directions, `None`
/// where the direction has none to read.
type ChartReading = dyn Fn(Point) -> (Option<f64>, Option<f64>);

/// How far a plane or a cylinder read from a file extends past what anything
/// in the file uses. A face's trim is its wires; the surface's domain is only
/// the parameter window, and this one is generous without being unbounded.
const SURFACE_EXTENT: f64 = 1e5;

/// What an import brought in, and what it left behind.
#[derive(Debug, Default)]
pub struct StepReport {
    /// Millimetres per file unit, as the file's own unit section states it:
    /// the length unit of the first context of a shape representation that
    /// holds geometry, or else of any other. Where the contexts of shapes
    /// disagree, each shape is read in its own and this is the first one's.
    pub scale_mm: f64,
    /// Instance keywords the reader never visited, with counts. Presentation,
    /// product structure and annotation live here by design; geometry landing
    /// here is a gap worth reading about.
    pub skipped: BTreeMap<String, usize>,
    /// Everything that imported less than perfectly, one line each.
    pub warnings: Vec<String>,
    /// The warning flood, counted: one entry per *kind* of imperfection,
    /// with how often it happened, the worst measured value where the kind
    /// measures one, and one exemplar entity id. A file with hundreds of
    /// warnings summarises to a handful of lines a consumer can show;
    /// `warnings` keeps the full prose. Sorted by count, largest first.
    pub summary: Vec<WarningSummary>,
    /// Faces that read without a complete trim: an edge's boundary sat too
    /// far from the surface for any honest pcurve (beyond the one-millimetre
    /// healing cap), so the face will refuse to triangulate. Deduplicated,
    /// in file order: the structured form of the warnings that name them,
    /// carrying the face itself so the instructed follow-up needs no search.
    /// `check` reports the same faces as broken from the model side. A
    /// refused id whose face never finished building has nothing to act on
    /// and stays in the warnings alone.
    pub untrimmed_faces: Vec<UntrimmedFace>,
    /// Edges on faces whose pcurve the file states and the reader kept: it
    /// follows the edge's curve, once lifted, as closely as a derived one.
    /// Each face's use of an edge counts once.
    pub pcurves_kept: usize,
    /// Edges on faces whose pcurve the file states but the reader derived
    /// instead, the file's standing farther from the edge's curve.
    pub pcurves_derived: usize,
}

/// One kind of imperfect import, counted rather than repeated.
#[derive(Debug, Clone)]
pub struct WarningSummary {
    /// The kind, stable across runs: `"vertex-miss"`, `"boundary-slop"`,
    /// `"fit-short"`, `"untrimmed"`, `"pole-crossed"`.
    pub kind: &'static str,
    /// How many times it happened.
    pub count: usize,
    /// The worst measured value among them: a distance, for every kind
    /// that measures one; zero where none applies.
    pub worst: f64,
    /// One entity id to look at first.
    pub exemplar: u64,
}

/// A face the reader could not trim, with the shape to act on.
#[derive(Debug, Clone)]
pub struct UntrimmedFace {
    /// The file's id for the face: the same id the warnings name.
    pub entity: u64,
    /// The face as built; hand it to `ogeom_heal::fix_face_pcurves` with
    /// the cap the situation deserves.
    pub face: Shape,
}

/// A read exchange file: the model, the bodies found, and the report.
#[derive(Debug)]
pub struct StepImport {
    /// The document everything was built into: the model, plus the file's
    /// product structure, names, colours and construction geometry.
    pub document: ogeom_doc::Document,
    /// One shape per `MANIFOLD_SOLID_BREP` (`BREP_WITH_VOIDS` included,
    /// its cavities among its shells), in file order.
    pub solids: Vec<Shape>,
    /// One shape per `SHELL_BASED_SURFACE_MODEL`, in file order: its shell,
    /// or a compound of its shells when it names several.
    ///
    /// A surface body is what a modeller exports for a part built from faces
    /// rather than from a solid. It stays a shell here even when it happens
    /// to close: the file did not call it a solid, and the document carries
    /// it under its product exactly as the file placed it.
    pub shells: Vec<Shape>,
    /// Every face read, with its `ADVANCED_FACE` or `FACE_SURFACE` id, in id
    /// order: the face as the solids and shells above hold it, so that
    /// [`Shape::is_partner`] finds it in them. The id names the face across
    /// reads of the same file, as no handle does.
    pub faces: Vec<(u64, Shape)>,
    /// What happened along the way.
    pub report: StepReport,
}

/// Read a STEP exchange file's B-rep content.
///
/// The geometric sets and axes of its geometrically bounded wireframe and
/// surface representations read as construction geometry, named, under the
/// product each representation belongs to.
///
/// PMI reads into a document the writer can write back: each annotation
/// the writer would refuse is left out with a warning naming why. Some of
/// these come from valid files. A location between features of two parts
/// is valid in AP214, but AP242 states it only through assembly paths the
/// document does not hold (`DIMENSIONAL_LOCATION.wr2`). So wherever the
/// document is written in AP242 (read from AP242, or holding content
/// AP214 has no form of, or the location's own values being such), the
/// location is left out on reading. Datums are settled the way the
/// document identifies them, by letter and part (see
/// [`ogeom_doc::Datum`]): datums of one letter on the same faces, or on
/// one part alone, read as one datum holding the faces of each; a datum
/// the rule places on no part is left out, naming why; and a tolerance or
/// a target whose letter does not resolve to the very datum the file names
/// is left out. Which of them are kept depends on the sets of faces and
/// the products' names only, not on the file's instance numbering or
/// order.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if the file does
/// not parse, contains no solid, sheet or geometric set, or a solid's
/// structure is broken in a way topology cannot represent. Faces the reader cannot complete become
/// warnings, not errors; the report says exactly what was compromised.
pub fn read_step(text: &str, tol: Tolerances) -> OgeomResult<StepImport> {
    let (header, instances) = super::parse::parse_instances(text)?;
    let mut reader = Reader {
        instances: &instances,
        model: Model::new(),
        report: StepReport {
            scale_mm: 1.0,
            ..StepReport::default()
        },
        angle_scale: Ok(1.0),
        angle_read: std::cell::Cell::new(false),
        visited: Visited::for_instances(&instances),
        refused: BTreeSet::new(),
        vertices: FastMap::default(),
        edges: FastMap::default(),
        faces: FastMap::default(),
        callout_index: FastMap::default(),
        named: pmi::Named::default(),
        datum_trail: Vec::new(),
        pcurves: FastMap::default(),
        moved_charts: FastMap::default(),
        pieces: FastMap::default(),
        band_faces: FastSet::default(),
        construction_elements: FastSet::default(),
        unnamed_colours: FastSet::default(),
        pole_vertices: Vec::new(),
        piece_key: u64::MAX,
        untrimmed_ids: Vec::new(),
        tallies: FastMap::default(),
        cdsr_of_nauo: None,
        unowned_cdsrs: Vec::new(),
        properties_of_definition: None,
        sdrs_of_property: None,
        representations: None,
        units_of_context: FastMap::default(),
        context_scales: None,
        file_units: Units {
            length: Ok(1.0),
            angle: Ok(1.0),
        },
        depth: 0,
        ap242: file_schema(&header).is_some_and(|schema| schema.starts_with("AP242_")),
        schema: file_schema(&header),
        tol,
    };
    let (length, angle) = reader.units()?;
    reader.file_units = Units {
        length: Ok(length),
        angle,
    };
    reader.put_units(length, reader.file_units.angle.clone());

    let mut solids = Vec::new();
    let mut shells = Vec::new();
    let mut by_item: FastMap<u64, Shape> = FastMap::default();
    // Solids and surface models, one walk in file order; a body is a body
    // to the progress bar whichever kind it is.
    let mut ids: Vec<(u64, bool)> = instances
        .iter()
        .filter_map(|(id, inst)| {
            if inst.part("MANIFOLD_SOLID_BREP").is_some() || inst.part("BREP_WITH_VOIDS").is_some()
            {
                Some((id, true))
            } else if inst.part("SHELL_BASED_SURFACE_MODEL").is_some() {
                Some((id, false))
            } else {
                None
            }
        })
        .collect();
    ids.sort_unstable();
    let total = ids.len() as u64;
    // Each body in the units of the representations listing it. Bodies in
    // units of their own are read apart, each group with its own entities,
    // so no vertex, edge or face is built once in one unit and taken up in
    // another; one the groups share is refused by name.
    let groups = reader.unit_groups(&ids)?;
    let mut archive = Built::default();
    let mut read: Vec<(u64, bool, Shape)> = Vec::with_capacity(ids.len());
    for ((length, angle), group) in groups {
        reader.put_units(length, angle);
        for (id, is_solid) in group {
            ogeom_core::progress::checkpoint()?;
            ogeom_core::progress::stage_at("step: solid", read.len() as u64 + 1, total);
            let body = if is_solid {
                reader.solid(id)?
            } else {
                reader.surface_model(id)?
            };
            if let Some(why) = reader.unresolved_angle_read() {
                ogeom_bail!(Construction, "#{id}: a body that states an angle: {why}");
            }
            read.push((id, is_solid, body));
        }
        archive.take_from(&mut reader)?;
    }
    archive.restore(&mut reader);
    let file_units = reader.file_units.clone();
    reader.put_units(file_units.length.clone().unwrap_or(1.0), file_units.angle);
    read.sort_unstable_by_key(|&(id, ..)| id);
    for (id, is_solid, body) in read {
        by_item.insert(id, body.clone());
        if is_solid {
            solids.push(body);
        } else {
            shells.push(body);
        }
    }
    // Every widening the reader made (an edge's tolerance recording how far
    // its pcurves sit from its curve) reaches the vertices that bound it,
    // and a face's reaches its edges: the containment rule the checker holds
    // a solid to, kept by the reader that built it.
    for body in solids.iter().chain(shells.iter()) {
        ogeom_algo::restore_containment(&mut reader.model, body)?;
    }
    // The tallies fold into the summary, largest first, ties by kind so the
    // order is the file's and not the map's.
    {
        let mut entries: Vec<WarningSummary> = reader
            .tallies
            .drain()
            .map(|(kind, (count, worst, exemplar))| WarningSummary {
                kind,
                count,
                worst,
                exemplar,
            })
            .collect();
        entries.sort_by(|a, b| b.count.cmp(&a.count).then(a.kind.cmp(b.kind)));
        reader.report.summary = entries;
    }
    // The noted refusals resolve to the faces themselves, once they
    // exist: the same cache the shells were assembled from answers by the
    // very id the warnings name.
    for id in std::mem::take(&mut reader.untrimmed_ids) {
        if let Some(face) = reader.faces.get(&id) {
            reader.report.untrimmed_faces.push(UntrimmedFace {
                entity: id,
                face: face.clone(),
            });
        }
    }
    crate::bodies::rechart_beside_poles(
        &mut reader.model,
        solids.iter().chain(shells.iter()),
        &mut reader.report.warnings,
        tol,
    )?;
    let construction = reader.construction_sets()?;
    if solids.is_empty() && shells.is_empty() && construction.is_empty() {
        ogeom_bail!(
            Construction,
            "the exchange file contains no MANIFOLD_SOLID_BREP, \
             BREP_WITH_VOIDS, SHELL_BASED_SURFACE_MODEL or geometric set to read"
        );
    }
    // Each face read, by the file's id for it, as the bodies hold it: a face
    // the reader turned or rebuilt after first building it is the one its
    // map holds last, and the body's own occurrence is handed out.
    let mut held: FastMap<ogeom_topo::TShapeId, Shape> = FastMap::default();
    for body in solids.iter().chain(shells.iter()) {
        for face in ogeom_topo::explore_unique(&reader.model, body, ogeom_topo::ShapeType::Face)? {
            held.entry(face.node()).or_insert(face);
        }
    }
    let mut faces: Vec<(u64, Shape)> = reader
        .faces
        .iter()
        .filter_map(|(&id, face)| Some((id, held.get(&face.node())?.clone())))
        .collect();
    faces.sort_unstable_by_key(|&(id, _)| id);
    let mut document = reader.document(&by_item, &solids, &shells, construction)?;
    document.set_step_schema(file_schema(&header));
    // Whatever was read outside a body, a construction set or a
    // representation of its own was read in the file's units.
    if let Some(why) = reader.unresolved_angle_read() {
        ogeom_bail!(Construction, "the file states an angle: {why}");
    }
    reader.warn_refused();

    // Everything never visited, counted by its leading keyword.
    for (id, instance) in instances.iter() {
        if !reader.visited.seen(id) {
            *reader
                .report
                .skipped
                .entry(instance.keyword().to_owned())
                .or_default() += 1;
        }
    }

    Ok(StepImport {
        document,
        solids,
        shells,
        faces,
        report: reader.report,
    })
}

/// Named construction geometry by the representation holding it, in file
/// order.
type ConstructionSets = Vec<(u64, Vec<(String, ConstructionGeometry)>)>;

/// An edge as built: the shape, its curve and range, and whether STEP's edge
/// direction runs against the curve.
type BuiltEdge = (Shape, Curve, (f64, f64), bool);

/// A pcurve derived ahead of the face that needs it.
///
/// Deriving one is a pure function of a curve, its range and a surface (no
/// model, no order), and it is most of the time spent building solids. So
/// it is done for a whole solid at once, off the walk that attaches it.
/// An `off` within the confusion distance is only known to be within it:
/// the edge is widened only past it.
enum PreparedPcurve {
    /// The file stated it, and it stands `off` from the curve once lifted,
    /// within what the edge's own tolerance allows.
    Stated { curve: PlanarCurve, off: f64 },
    /// The projection had a closed form, standing `off` from the curve
    /// once lifted.
    Exact { curve: PlanarCurve, off: f64 },
    /// It did not, and this is the fit, with what the fit cost and how far
    /// it stands from the curve once lifted.
    Fitted {
        curve: PlanarCurve,
        error: f64,
        met: bool,
        worst_off: f64,
        off: f64,
        warning: Option<String>,
    },
    /// Neither worked, for this reason; the face gets the warning.
    Refused(String),
}

struct Reader<'a> {
    instances: &'a Instances,
    /// Whether the file is written in AP242, whose rules some PMI is read
    /// against.
    ap242: bool,
    /// The schema the file names, which the document is written back in.
    schema: Option<String>,
    model: Model,
    report: StepReport,
    /// Radians per angle unit of the units in force, degrees being common,
    /// or why that unit does not resolve; read through [`Reader::angle`].
    angle_scale: Scale,
    /// Whether an angle was read while [`Reader::angle_scale`] did not
    /// resolve, since the units were last put in force.
    angle_read: std::cell::Cell<bool>,
    /// Which instances the reader has looked at.
    visited: Visited,
    /// The instances a lookup refused for listing an entity twice, each
    /// warned of once at the end where no warning already names it.
    refused: BTreeSet<u64>,
    vertices: FastMap<u64, Shape>,
    edges: FastMap<u64, BuiltEdge>,
    faces: FastMap<u64, Shape>,
    /// STEP id → index into the callouts just built, for the views pass.
    callout_index: FastMap<u64, usize>,
    /// The file's instances each datum, tolerance and target read is,
    /// and the datums they name, for settling datums once the parts are
    /// built.
    named: pmi::Named,
    /// The DATUM instances [`Reader::datum_letter`] took letters from, in
    /// the order of the letters.
    datum_trail: Vec<u64>,
    /// `(face, edge)` → the pcurve already derived for it, from the parallel
    /// pass at the head of each solid.
    /// The flag says whether the file stated a pcurve for it.
    pcurves: FastMap<(u64, u64), (PreparedPcurve, bool)>,
    /// Face → how far along its chart's `v` the surface it is read on
    /// stands from the file's: a face on an offset of a cone read as a
    /// cone whose reference is moved along its axis
    /// (`Reader::face_surface`). The file's pcurves on the face's surface
    /// are moved by it before they are weighed.
    moved_charts: FastMap<u64, f64>,
    /// Edge → the pieces it was cut into where its curve runs through a
    /// pole of a face it bounds, each under a key of its own that stands in
    /// for the edge's id wherever a face's bound names it.
    pieces: FastMap<u64, Vec<(u64, BuiltEdge)>>,
    /// Faces bounded by two whole circles of their surface whose rims share
    /// a vertex column only because one rim was split on the other's: each
    /// builds as a band of rings through its common column.
    band_faces: FastSet<u64>,
    /// The elements of geometric sets read as construction geometry, which
    /// carries no colour: a style over one is warned of.
    construction_elements: FastSet<u64>,
    /// The `DRAUGHTING_PRE_DEFINED_COLOUR`s whose name is none of the eight
    /// the standard defines, warned of once each.
    unnamed_colours: FastSet<u64>,
    /// The vertices made at poles, shared by every piece that meets one.
    pole_vertices: Vec<Shape>,
    /// The last key handed to a piece; keys count down from the top of the
    /// range, clear of every file id.
    piece_key: u64,
    /// Faces noted untrimmed, by file id; resolved to shapes once the read
    /// is far enough along for the shapes to exist.
    untrimmed_ids: Vec<u64>,
    /// kind → (count, worst, exemplar), folded into the report's summary.
    tallies: FastMap<&'static str, (usize, f64, u64)>,
    /// Usage → its `CONTEXT_DEPENDENT_SHAPE_REPRESENTATION`, built once,
    /// so an assembly edge is a lookup rather than a scan of the whole
    /// exchange, which is O(usages × entities).
    cdsr_of_nauo: Option<FastMap<u64, u64>>,
    /// The `CONTEXT_DEPENDENT_SHAPE_REPRESENTATION`s that do not say which
    /// usage they place, built with that index, each with the two
    /// representations it relates where they read.
    unowned_cdsrs: Vec<(u64, Option<(u64, u64)>)>,
    /// Definition → its `PROPERTY_DEFINITION`s, and property → its
    /// `SHAPE_DEFINITION_REPRESENTATION`s, built together once, so a datum
    /// target's lookup is not a scan of the whole exchange per property
    /// *per target*. Each list ascends by id, so the first entry that
    /// answers is the lowest id, the one a scan in file order reaches first.
    properties_of_definition: Option<FastMap<u64, Vec<u64>>>,
    sdrs_of_property: Option<FastMap<u64, Vec<u64>>>,
    /// Each representation's context, and the representations each item
    /// is listed in, built once.
    representations: Option<Representations>,
    /// Each context's millimetres and radians per unit, the file's own
    /// standing in for what it does not state.
    units_of_context: FastMap<u64, Units>,
    /// The length and the angle scales every context in use states, each
    /// or why there is none: they disagree, or one does not resolve. Built
    /// on first use.
    context_scales: Option<[Scale; 2]>,
    /// The file's own millimetres and radians per unit, for whatever no
    /// context of its own states units for. Its length always resolves.
    file_units: Units,
    /// How many geometry or shell builders are open on the stack. Entities
    /// refer to entities of their own kind (an offset surface to its basis,
    /// an oriented shell to its shell), so a file that refers in a circle
    /// would otherwise recurse until the stack runs out.
    depth: u32,
    tol: Tolerances,
}

/// How many units a unit's definition may run through: a foot stated in
/// inches, each stated in millimetres, runs through three; a chain this
/// long is a cycle or a hostile file.
const MOST_UNIT_DEPTH: usize = 16;

/// How deep entities of one kind may refer to one another. Real files nest
/// a handful of levels (a trimmed curve of an offset of a replica); a chain
/// this long is a cycle or a hostile file.
const MOST_NESTING: u32 = 64;

impl<'a> Reader<'a> {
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

    /// The instance behind an id. Borrowed from the exchange, not from the
    /// reader, so its arguments can be read while the reader builds.
    fn instance(&mut self, id: u64) -> OgeomResult<&'a Instance> {
        self.visited.mark(id);
        let Some(instance) = self.lookup(id)? else {
            ogeom_bail!(
                Construction,
                "the file references #{id}, which does not exist"
            );
        };
        Ok(instance)
    }

    /// The instance numbered `id`, `None` where the file has none. A
    /// refusal is remembered, so whichever caller skips the instance, the
    /// report names it.
    fn lookup(&mut self, id: u64) -> OgeomResult<Option<&'a Instance>> {
        let found = self.instances.get(id);
        if found.is_err() {
            self.refused.insert(id);
        }
        found
    }

    /// A face's arguments (name, bounds, surface, sense), whether the file
    /// wrote it as the `ADVANCED_FACE` every modern writer uses or as the
    /// plain `FACE_SURFACE` it specialises, which carries the same four.
    fn face_args(&mut self, id: u64) -> OgeomResult<&'a [Arg]> {
        let instance = self.instance(id)?;
        if let Some(args) = instance
            .part("ADVANCED_FACE")
            .or_else(|| instance.part("FACE_SURFACE"))
        {
            return Ok(args);
        }
        ogeom_bail!(
            Construction,
            "#{id} is {}, where a face (ADVANCED_FACE or FACE_SURFACE) was needed",
            instance.keyword()
        );
    }

    fn args(&mut self, id: u64, keyword: &str) -> OgeomResult<&'a [Arg]> {
        let instance = self.instance(id)?;
        let Some(args) = instance.part(keyword) else {
            ogeom_bail!(
                Construction,
                "#{id} is {}, where {keyword} was needed",
                instance.keyword()
            );
        };
        Ok(args)
    }

    // --- units ---------------------------------------------------------------

    /// The contexts that can state the file's units, in the order they
    /// are asked.
    ///
    /// A file may carry several unit contexts (inches for the model,
    /// millimetres for its annotation sheet), and the shapes' own
    /// representations name the one their coordinates mean. Those go
    /// first, by id; the contexts anything else cites follow, by id, so the
    /// answer never depends on how a map happens to iterate. An instance listing an entity twice
    /// cites no one context; it is refused where it is read, and orders
    /// nothing here.
    fn unit_contexts(&self, shapes_only: bool) -> Vec<u64> {
        let contexts: FastSet<u64> = self
            .instances
            .iter()
            .filter(|(_, inst)| inst.part("GLOBAL_UNIT_ASSIGNED_CONTEXT").is_some())
            .map(|(id, _)| id)
            .collect();
        if shapes_only {
            // The contexts of representations holding geometry go first,
            // then those of the rest: a representation of nothing but
            // placements says nothing of the units its shapes are in.
            let (mut holding, mut placing): (Vec<u64>, Vec<u64>) = (Vec::new(), Vec::new());
            for inst in self.instances.values().filter(|inst| !inst.repeats) {
                let shape = inst.parts().any(|(k, _)| {
                    k.ends_with("SHAPE_REPRESENTATION")
                        || k == "SHAPE_REPRESENTATION_WITH_PARAMETERS"
                });
                let Some((items, context)) = representation_parts(inst).filter(|_| shape) else {
                    continue;
                };
                if !contexts.contains(&context) {
                    continue;
                }
                if items
                    .iter()
                    .filter_map(Arg::reference)
                    .any(|item| self.is_geometry(item))
                {
                    holding.push(context);
                } else {
                    placing.push(context);
                }
            }
            holding.sort_unstable();
            holding.dedup();
            placing.sort_unstable();
            placing.retain(|c| holding.binary_search(c).is_err());
            placing.dedup();
            holding.extend(placing);
            return holding;
        }
        let mut cited: Vec<u64> = {
            let mut refs = Vec::new();
            for (_, inst) in self.instances.iter().filter(|(_, inst)| !inst.repeats) {
                for (_, args) in &inst.parts {
                    collect_refs(args, &mut refs);
                }
                refs.retain(|id| contexts.contains(id));
            }
            refs
        };
        cited.sort_unstable();
        cited.dedup();
        cited
    }

    /// Whether representation item `id` is geometry rather than a
    /// placement, a mapping of another representation's, or a measure.
    fn is_geometry(&self, id: u64) -> bool {
        self.instances.unchecked(id).is_some_and(|item| {
            measure_parts(item).is_none()
                && !item.parts.iter().any(|(k, _)| {
                    matches!(
                        k.as_str(),
                        "AXIS2_PLACEMENT_3D"
                            | "AXIS2_PLACEMENT_2D"
                            | "AXIS1_PLACEMENT"
                            | "MAPPED_ITEM"
                            | "CARTESIAN_TRANSFORMATION_OPERATOR_3D"
                            | "DESCRIPTIVE_REPRESENTATION_ITEM"
                    )
                })
        })
    }

    /// Each representation's context and the representations listing each
    /// item, built on first use.
    fn representations(&mut self) -> &Representations {
        self.representations.get_or_insert_with(|| {
            let mut found = Representations::default();
            for (id, inst) in self.instances.iter().filter(|(_, inst)| !inst.repeats) {
                let Some((items, context)) = representation_parts(inst) else {
                    continue;
                };
                found.context.insert(id, context);
                for item in items.iter().filter_map(Arg::reference) {
                    found.listing.entry(item).or_default().push(id);
                }
            }
            for reps in found.listing.values_mut() {
                reps.sort_unstable();
                reps.dedup();
            }
            found
        })
    }

    /// Millimetres and radians per unit of representation `rep`'s
    /// context, the file's own for what the context does not state, or
    /// where `rep` is no representation or names no context.
    ///
    /// # Errors
    ///
    /// Where the context does not read.
    fn units_of_representation(&mut self, rep: u64) -> OgeomResult<Units> {
        match self.representations().context.get(&rep).copied() {
            Some(context) => self.units_of(context),
            None => Ok(self.file_units.clone()),
        }
    }

    /// Millimetres and radians per unit of context `context`: its first
    /// assigned length and angle units that state a scale, the file's own
    /// for either it does not state. A unit of either kind that does not
    /// resolve leaves that kind without a scale, saying why, and the other
    /// as it is.
    ///
    /// # Errors
    ///
    /// Where the context or one of its units cannot be looked up.
    fn units_of(&mut self, context: u64) -> OgeomResult<Units> {
        if let Some(units) = self.units_of_context.get(&context) {
            return Ok(units.clone());
        }
        let assigned: Vec<u64> = match self.lookup(context)? {
            Some(instance) => instance
                .part("GLOBAL_UNIT_ASSIGNED_CONTEXT")
                .unwrap_or(&[])
                .iter()
                .filter_map(Arg::list)
                .flatten()
                .filter_map(Arg::reference)
                .collect(),
            None => Vec::new(),
        };
        let (mut length, mut angle) = (None, None);
        for id in assigned {
            if length.is_some() && angle.is_some() {
                break;
            }
            let Some(unit) = self.instances.unchecked(id) else {
                continue;
            };
            let for_length = length.is_none() && unit.part("LENGTH_UNIT").is_some();
            let for_angle = angle.is_none() && unit.part("PLANE_ANGLE_UNIT").is_some();
            if !for_length && !for_angle {
                continue;
            }
            if self.lookup(id)?.is_none() {
                continue;
            }
            for (wanted, kind, held) in [
                (for_length, UnitKind::Length, &mut length),
                (for_angle, UnitKind::Angle, &mut angle),
            ] {
                if !wanted {
                    continue;
                }
                *held = match self.unit_scale(id, kind) {
                    Ok(scale) => scale.map(Ok),
                    Err(why) => Some(Err(format!(
                        "#{context}: its {} unit #{id} does not resolve: {why}",
                        kind.name()
                    ))),
                };
            }
        }
        let units = Units {
            length: length.unwrap_or_else(|| self.file_units.length.clone()),
            angle: angle.unwrap_or_else(|| self.file_units.angle.clone()),
        };
        self.units_of_context.insert(context, units.clone());
        Ok(units)
    }

    /// The units of the representations listing body `id`, the file's own
    /// where none does.
    ///
    /// # Errors
    ///
    /// Where two representations listing it are in different units, or
    /// the length unit of one does not resolve. An angle unit that does not
    /// resolve refuses the body only where it states an angle.
    fn units_of_item(&mut self, id: u64) -> OgeomResult<(f64, Scale)> {
        let reps = self
            .representations()
            .listing
            .get(&id)
            .cloned()
            .unwrap_or_default();
        let mut found: Option<(u64, (f64, Scale))> = None;
        for rep in reps {
            let units = self.units_of_representation(rep)?;
            let length = match units.length {
                Ok(length) => length,
                Err(why) => ogeom_bail!(Construction, "#{id} is listed by #{rep}: {why}"),
            };
            let units = (length, units.angle);
            match &found {
                None => found = Some((rep, units)),
                Some((first, held)) if !same_units(held, &units) => ogeom_bail!(
                    Construction,
                    "#{id} is listed by #{first}, in {}, and by #{rep}, in {}: \
                     nothing says which units it is in",
                    format_units(held),
                    format_units(&units)
                ),
                Some(_) => {}
            }
        }
        Ok(match found {
            Some((_, units)) => units,
            None => (
                self.file_units.length.clone().unwrap_or(1.0),
                self.file_units.angle.clone(),
            ),
        })
    }

    /// The bodies `ids` in groups of one unit each, in the order each unit
    /// is first met and each group in the order given.
    ///
    /// # Errors
    ///
    /// As [`Self::units_of_item`].
    fn unit_groups(&mut self, ids: &[(u64, bool)]) -> OgeomResult<UnitGroups> {
        let mut groups: UnitGroups = Vec::new();
        for &(id, is_solid) in ids {
            let units = self.units_of_item(id)?;
            match groups.iter_mut().find(|(held, _)| same_units(held, &units)) {
                Some((_, group)) => group.push((id, is_solid)),
                None => groups.push((units, vec![(id, is_solid)])),
            }
        }
        Ok(groups)
    }

    /// `read` with the units of representation `rep` in force.
    ///
    /// # Errors
    ///
    /// Where `rep`'s context does not read or its length unit does not
    /// resolve, `read` reads an angle while its angle unit does not, or
    /// `read` fails.
    fn in_units_of<T>(
        &mut self,
        rep: u64,
        read: impl FnOnce(&mut Self) -> OgeomResult<T>,
    ) -> OgeomResult<T> {
        let units = self.units_of_representation(rep)?;
        let length = match units.length {
            Ok(length) => length,
            Err(why) => ogeom_bail!(Construction, "in the units of #{rep}: {why}"),
        };
        let held = self.held_units();
        self.put_units(length, units.angle);
        let out = read(self);
        let unresolved = self.unresolved_angle_read();
        self.restore_units(held);
        if let Some(why) = unresolved {
            ogeom_bail!(
                Construction,
                "it states an angle in the units of #{rep}: {why}"
            );
        }
        out
    }

    /// The units in force, to restore once a read in others is done.
    fn held_units(&self) -> HeldUnits {
        HeldUnits {
            length: self.report.scale_mm,
            angle: self.angle_scale.clone(),
            angle_read: self.angle_read.get(),
        }
    }

    /// Put `held` back in force, whether an angle was read in it included.
    fn restore_units(&mut self, held: HeldUnits) {
        self.report.scale_mm = held.length;
        self.angle_scale = held.angle;
        self.angle_read.set(held.angle_read);
    }

    /// Put `length` and `angle` in force, with no angle read in them yet.
    fn put_units(&mut self, length: f64, angle: Scale) {
        self.report.scale_mm = length;
        self.angle_scale = angle;
        self.angle_read.set(false);
    }

    /// Radians per angle unit of the units in force. Where that unit does
    /// not resolve, the read is noted and 1 stands in, so whoever put the
    /// units in force refuses what was read, as
    /// [`Self::unresolved_angle_read`] says.
    fn angle(&self) -> f64 {
        match self.angle_scale {
            Ok(scale) => scale,
            Err(_) => {
                self.angle_read.set(true);
                1.0
            }
        }
    }

    /// Why the angle unit in force does not resolve, where an angle was
    /// read in it since the units were put in force.
    fn unresolved_angle_read(&self) -> Option<String> {
        match &self.angle_scale {
            Err(why) if self.angle_read.get() => Some(why.clone()),
            _ => None,
        }
    }

    /// `read` with lengths in `scale` millimetres per unit.
    fn at_length_scale<T>(&mut self, scale: f64, read: impl FnOnce(&mut Self) -> T) -> T {
        let held = self.report.scale_mm;
        self.report.scale_mm = scale;
        let out = read(self);
        self.report.scale_mm = held;
        out
    }

    /// The representations listing item `id`, ascending.
    fn listing(&mut self, id: u64) -> Vec<u64> {
        self.representations()
            .listing
            .get(&id)
            .cloned()
            .unwrap_or_default()
    }

    /// The `kind` scale every context the file's representations name
    /// states.
    ///
    /// # Errors
    ///
    /// Why there is none: two contexts state different ones, a context
    /// does not read, or its unit of that kind does not resolve.
    fn context_scale(&mut self, kind: UnitKind) -> Scale {
        let scales = match &self.context_scales {
            Some(scales) => scales.clone(),
            None => {
                let mut contexts: Vec<u64> =
                    self.representations().context.values().copied().collect();
                contexts.sort_unstable();
                contexts.dedup();
                let mut scales = [
                    self.file_units.length.clone(),
                    self.file_units.angle.clone(),
                ];
                for context in contexts {
                    match self.units_of(context) {
                        Ok(units) => {
                            for (held, kind) in scales.iter_mut().zip(UnitKind::BOTH) {
                                let Ok(scale) = held else {
                                    continue;
                                };
                                match kind.of(&units) {
                                    Ok(other) if same_scale(*scale, *other) => {}
                                    Ok(_) => {
                                        *held = Err(format!(
                                            "the file's contexts state different {} units",
                                            kind.name()
                                        ));
                                    }
                                    Err(why) => *held = Err(why.clone()),
                                }
                            }
                        }
                        Err(e) => {
                            for held in &mut scales {
                                if held.is_ok() {
                                    *held = Err(format!("#{context} does not read: {e}"));
                                }
                            }
                        }
                    }
                }
                self.context_scales = Some(scales.clone());
                scales
            }
        };
        let [length, angle] = scales;
        match kind {
            UnitKind::Length => length,
            UnitKind::Angle => angle,
        }
    }

    /// The `kind` scale of an annotation, a camera or a datum target's
    /// placement that representations `reps` hold: theirs where they
    /// agree, the file's where none holds it and every context agrees.
    ///
    /// # Errors
    ///
    /// Why it has no scale: the representations holding it disagree, the
    /// units of one do not read, or none holds it and the file's contexts
    /// disagree. No scale is guessed.
    fn held_scale(&mut self, reps: &[u64], kind: UnitKind) -> Result<f64, String> {
        let mut found: Option<(u64, f64)> = None;
        for &rep in reps {
            let scale = match self.units_of_representation(rep) {
                Ok(units) => match kind.of(&units) {
                    Ok(scale) => *scale,
                    Err(why) => return Err(format!("it is held by #{rep}: {why}")),
                },
                Err(e) => {
                    return Err(format!(
                        "the units of #{rep}, which holds it, do not read: {e}"
                    ));
                }
            };
            match found {
                None => found = Some((rep, scale)),
                Some((first, held)) if !same_scale(held, scale) => {
                    return Err(format!(
                        "it is held by #{first}, in {held} {unit} per unit, and by #{rep}, in \
                         {scale} {unit} per unit",
                        unit = kind.unit()
                    ));
                }
                Some(_) => {}
            }
        }
        match found {
            Some((_, scale)) => Ok(scale),
            None => self
                .context_scale(kind)
                .map_err(|why| format!("no representation holds it, and {why}")),
        }
    }

    /// The `kind` scale of a measure whose unit is `unit`: the unit's own,
    /// or the file's where it names no unit or one that states no scale,
    /// and every context agrees.
    ///
    /// # Errors
    ///
    /// Where the unit does not exist, is one of another kind or does not
    /// resolve, or states no scale while the file's contexts state none.
    /// No scale is guessed.
    fn measure_scale(&mut self, unit: Option<&Arg>, kind: UnitKind) -> Result<f64, String> {
        let named = unit.and_then(Arg::reference);
        if let Some(id) = named {
            let Some(instance) = self.instances.unchecked(id) else {
                return Err(format!("names the unit #{id}, which does not exist"));
            };
            let measure = match kind {
                UnitKind::Length => "a length",
                UnitKind::Angle => "an angle",
            };
            match unit_class(instance) {
                Some(Ok(found)) if found == kind => match self.unit_scale(id, kind) {
                    Ok(Some(scale)) => return Ok(scale),
                    Ok(None) => {}
                    Err(why) => return Err(format!("names #{id}, which does not resolve: {why}")),
                },
                Some(Ok(_)) => {
                    return Err(format!(
                        "is {measure} stated in #{id}, which is no {} unit",
                        kind.name()
                    ));
                }
                Some(Err(other)) => {
                    return Err(format!(
                        "is {measure} stated in #{id}, which is a {other}, no {} unit",
                        kind.name()
                    ));
                }
                None => {}
            }
        }
        self.context_scale(kind).map_err(|why| {
            let unit =
                named.map_or_else(|| "names no unit".to_owned(), |id| format!("names #{id}"));
            format!(
                "{unit}, which states no {} scale this reads, and {why}",
                kind.name()
            )
        })
    }

    /// Millimetres and radians per file length and angle unit.
    ///
    /// `GLOBAL_UNIT_ASSIGNED_CONTEXT` lists the units in force: a file may
    /// carry both a radian and a degree (definition and conversion), and
    /// which applies is a matter of assignment, not existence. The cited
    /// contexts are asked in order, each unit in its list in order, until
    /// both are known; the first length unit and the first angle unit
    /// that state a scale decide. A context or a unit that decides,
    /// listing an entity twice, is refused: either part could state the
    /// scale. One not needed is passed by, a unit with a warning, and so is
    /// a context the shapes do not cite once the length is known. A length
    /// unit no cited context states is taken from one nothing cites, the
    /// lowest-numbered that states it, with a warning.
    fn units(&mut self) -> OgeomResult<(f64, Scale)> {
        let (mut length, mut angle): (Option<f64>, Option<Scale>) = (None, None);
        // The contexts asked and the units warned of, by id.
        let mut asked = FastSet::default();
        for shapes_only in [true, false] {
            for context in self.unit_contexts(shapes_only) {
                if length.is_some() && angle.is_some() {
                    break;
                }
                if !asked.insert(context) {
                    continue;
                }
                let instance = match self.lookup(context) {
                    Ok(Some(instance)) => instance,
                    // The shapes' own contexts were asked; the report names
                    // this one.
                    Err(_) if !shapes_only && length.is_some() => continue,
                    Ok(None) => continue,
                    Err(e) => return Err(e),
                };
                let assigned: Vec<u64> = instance
                    .part("GLOBAL_UNIT_ASSIGNED_CONTEXT")
                    .unwrap_or(&[])
                    .iter()
                    .filter_map(Arg::list)
                    .flatten()
                    .filter_map(Arg::reference)
                    .collect();
                for id in assigned {
                    if length.is_some() && angle.is_some() {
                        break;
                    }
                    let Some(unit) = self.instances.unchecked(id) else {
                        continue;
                    };
                    let for_length = length.is_none() && unit.part("LENGTH_UNIT").is_some();
                    let for_angle = angle.is_none() && unit.part("PLANE_ANGLE_UNIT").is_some();
                    if !for_length && !for_angle {
                        if unit.repeats && asked.insert(id) {
                            self.report.warnings.push(format!(
                                "#{id}: a complex instance with two {} parts, \
                                 a unit no length or angle is read in",
                                unit.repeated_part().unwrap_or_default()
                            ));
                        }
                        continue;
                    }
                    if self.lookup(id)?.is_none() {
                        continue;
                    }
                    // A shape's context whose length unit does not resolve
                    // refuses the file; an angle unit that does not refuses
                    // it only where a body states an angle. A unit of any other
                    // context leaves out only what is read in it.
                    if for_length {
                        match self.unit_scale(id, UnitKind::Length) {
                            Ok(scale) => length = scale,
                            Err(why) if shapes_only => ogeom_bail!(
                                Construction,
                                "#{context}: its length unit #{id} does not resolve: {why}"
                            ),
                            Err(_) => {}
                        }
                    }
                    if for_angle {
                        match self.unit_scale(id, UnitKind::Angle) {
                            Ok(scale) => angle = scale.map(Ok),
                            Err(why) if shapes_only => {
                                angle = Some(Err(format!(
                                    "#{context}: its angle unit #{id} does not resolve: {why}"
                                )));
                            }
                            Err(_) => {}
                        }
                    }
                }
            }
            if length.is_some() && angle.is_some() {
                break;
            }
        }
        if length.is_none() {
            let stated;
            (length, stated) = self.uncited_units(&asked, angle.is_some())?;
            angle = angle.or(stated.map(Ok));
        }
        let length = length.unwrap_or_else(|| {
            self.report
                .warnings
                .push("no length unit found; taking millimetres".to_owned());
            1.0
        });
        Ok((length, angle.unwrap_or(Ok(1.0))))
    }

    /// The length unit, and with it the angle unit where the angle is not
    /// `known`, of the lowest-numbered context not among `asked` that states
    /// a length, with a warning: nothing says the shapes are in it.
    /// Instances listing an entity twice are passed by.
    fn uncited_units(
        &mut self,
        asked: &FastSet<u64>,
        known: bool,
    ) -> OgeomResult<(Option<f64>, Option<f64>)> {
        let mut contexts: Vec<u64> = self
            .instances
            .iter()
            .filter(|(id, i)| {
                !i.repeats
                    && !asked.contains(id)
                    && i.part("GLOBAL_UNIT_ASSIGNED_CONTEXT").is_some()
            })
            .map(|(id, _)| id)
            .collect();
        contexts.sort_unstable();
        for context in contexts {
            let assigned: Vec<u64> = self
                .instances
                .unchecked(context)
                .and_then(|i| i.part("GLOBAL_UNIT_ASSIGNED_CONTEXT"))
                .unwrap_or(&[])
                .iter()
                .filter_map(Arg::list)
                .flatten()
                .filter_map(Arg::reference)
                .collect();
            let mut length = None;
            let mut stated = None;
            for id in assigned {
                let Some(unit) = self.instances.unchecked(id).filter(|u| !u.repeats) else {
                    continue;
                };
                if length.is_none() && unit.part("LENGTH_UNIT").is_some() {
                    length = self.unit_scale(id, UnitKind::Length).unwrap_or(None);
                }
                if stated.is_none() && unit.part("PLANE_ANGLE_UNIT").is_some() {
                    stated = self.unit_scale(id, UnitKind::Angle).unwrap_or(None);
                }
            }
            if length.is_some() {
                self.report.warnings.push(format!(
                    "#{context}: no context the file cites states a length unit; \
                     taking the units of this one, which nothing cites"
                ));
                return Ok((length, if known { None } else { stated }));
            }
        }
        Ok((None, None))
    }

    /// Millimetres per length unit or radians per angle unit `id`, as
    /// `kind` asks: an SI unit's by its prefix, and a conversion-based
    /// unit's by its factor times the scale of the unit the factor names,
    /// that one resolved the same way. `Ok(None)` where `id` is a unit of
    /// the kind that states no scale, as a context-dependent unit does.
    ///
    /// # Errors
    ///
    /// Why the unit does not resolve: it does not exist or is of another
    /// kind, an SI prefix is none the standard defines, a factor does not
    /// read or is not positive, or the chain of conversions runs through
    /// itself or deeper than [`MOST_UNIT_DEPTH`].
    fn unit_scale(&mut self, id: u64, kind: UnitKind) -> Result<Option<f64>, String> {
        self.unit_scale_in(id, kind, &mut Vec::new())
    }

    /// [`Self::unit_scale`], `chain` holding the units converted from so far.
    fn unit_scale_in(
        &mut self,
        id: u64,
        kind: UnitKind,
        chain: &mut Vec<u64>,
    ) -> Result<Option<f64>, String> {
        if chain.contains(&id) {
            return Err(format!("#{id} is converted from itself"));
        }
        if chain.len() >= MOST_UNIT_DEPTH {
            return Err(format!(
                "#{id} is converted through more than {MOST_UNIT_DEPTH} units"
            ));
        }
        chain.push(id);
        let unit = match self.lookup(id) {
            Ok(Some(unit)) => unit,
            Ok(None) => return Err(format!("#{id} does not exist")),
            Err(e) => return Err(e.to_string()),
        };
        match unit_class(unit) {
            Some(Ok(found)) if found == kind => {}
            Some(Ok(found)) => {
                return Err(format!(
                    "#{id} is a {} unit, where a {} unit was needed",
                    found.name(),
                    kind.name()
                ));
            }
            Some(Err(other)) => {
                return Err(format!(
                    "#{id} is a {other}, where a {} unit was needed",
                    kind.name()
                ));
            }
            None => {
                return Err(format!("#{id} is a {}, which is no unit", unit.keyword()));
            }
        }
        if let Some(args) = unit.part("SI_UNIT") {
            let prefix = match args.len().checked_sub(2).and_then(|at| args.get(at)) {
                Some(Arg::Enum(prefix)) => Some(prefix.as_str()),
                _ => None,
            };
            return match si_scale(prefix, kind) {
                Some(scale) => Ok(Some(scale)),
                None => Err(format!(
                    "#{id} is an SI unit with the prefix {}, which the standard does not define",
                    prefix.unwrap_or_default()
                )),
            };
        }
        let Some(args) = unit.part("CONVERSION_BASED_UNIT") else {
            return Ok(None);
        };
        let Some(factor) = args.last().and_then(Arg::reference) else {
            return Err(format!("#{id} names no conversion factor"));
        };
        let measure = match self.lookup(factor) {
            Ok(Some(measure)) => measure,
            Ok(None) => {
                return Err(format!(
                    "#{id} is converted by #{factor}, which does not exist"
                ));
            }
            Err(e) => {
                return Err(format!(
                    "#{id} is converted by #{factor}, which is not read: {e}"
                ));
            }
        };
        let Some(parts) = measure_parts(measure) else {
            return Err(format!(
                "#{id} is converted by #{factor}, a {}, which is no measure",
                measure.keyword()
            ));
        };
        let (value, typed) = measure_number(parts.value)
            .map_err(|why| format!("#{id} is converted by #{factor}, which {why}"))?;
        let wanted = kind.measure();
        for stated in [typed, parts.subtype.and_then(subtype_measure)]
            .into_iter()
            .flatten()
        {
            if measure_type_kind(stated) != Some(kind.measure_kind()) {
                return Err(format!(
                    "#{id} is converted by #{factor}, typed {stated}, where {wanted} was needed"
                ));
            }
        }
        if value <= 0.0 {
            return Err(format!(
                "#{id} is converted by #{factor}, a factor of {value}"
            ));
        }
        let Some(base) = parts.unit.and_then(Arg::reference) else {
            return Err(format!(
                "#{id} is converted by #{factor}, which names no unit"
            ));
        };
        match self.unit_scale_in(base, kind, chain) {
            Ok(Some(scale)) => {
                let product = value * scale;
                if product.is_finite() && product > 0.0 {
                    Ok(Some(product))
                } else {
                    Err(format!(
                        "#{id} is converted by #{factor} to {product} {} per unit, which is no \
                         positive finite scale",
                        kind.unit()
                    ))
                }
            }
            Ok(None) => Err(format!(
                "#{id} is converted from #{base}, which states no scale"
            )),
            Err(why) => Err(format!("#{id} is converted from #{base}: {why}")),
        }
    }

    /// Warn of each instance a lookup refused for listing an entity twice
    /// that no warning names yet: whichever caller skipped it, what cites
    /// it is incomplete.
    fn warn_refused(&mut self) {
        for id in std::mem::take(&mut self.refused) {
            let Err(error) = self.instances.get(id) else {
                continue;
            };
            let named = format!("#{id}: a complex instance with two ");
            if !self.report.warnings.iter().any(|w| w.contains(&named)) {
                self.report
                    .warnings
                    .push(format!("{error}; it is not read, nor what needs it"));
            }
        }
    }
}

/// The value and the unit a measure with unit states, and the subtype of
/// it the instance is written as, if any.
struct MeasureParts<'a> {
    value: Option<&'a Arg>,
    unit: Option<&'a Arg>,
    subtype: Option<&'a str>,
}

/// The parts of the measure `instance` states, however it is written: the
/// plain measure with unit or a subtype of it, simple or complex, or a
/// measure item, whose name comes before them; `None` where it is no
/// measure.
fn measure_parts(instance: &Instance) -> Option<MeasureParts<'_>> {
    let subtype = instance
        .parts()
        .map(|(keyword, _)| keyword)
        .find(|keyword| keyword.ends_with("_MEASURE_WITH_UNIT"));
    let args: &[Arg] = if let Some(args) = instance.part("MEASURE_WITH_UNIT") {
        args
    } else if instance.complex {
        if subtype.is_none() && instance.part("MEASURE_REPRESENTATION_ITEM").is_none() {
            return None;
        }
        &[]
    } else if let Some(args) = instance.part("MEASURE_REPRESENTATION_ITEM") {
        args.get(1..).unwrap_or(&[])
    } else if subtype.is_some() {
        instance.parts().next().map_or(&[], |(_, args)| args)
    } else {
        return None;
    };
    Some(MeasureParts {
        value: args.first(),
        unit: args.get(1),
        subtype,
    })
}

/// A measure's value and the measure type it is typed as, if it is.
///
/// # Errors
///
/// Where it states no value, or one that is no finite number.
fn measure_number(value: Option<&Arg>) -> Result<(f64, Option<&str>), String> {
    let (number, typed) = match value {
        Some(Arg::Typed(typed)) => {
            // A type defined on another is written by its own name alone,
            // or around the other's.
            let inner = match typed.1.as_slice() {
                [Arg::Typed(inner)] => inner.1.first(),
                [only] => Some(only),
                _ => None,
            };
            let Some(number) = inner.and_then(Arg::number) else {
                return Err(format!(
                    "states a value typed {} that is no number",
                    typed.0
                ));
            };
            (number, Some(typed.0.as_str()))
        }
        Some(Arg::Null) | None => return Err("states no value".to_owned()),
        Some(other) => match other.number() {
            Some(number) => (number, None),
            None => return Err("states a value that is no number".to_owned()),
        },
    };
    if !number.is_finite() {
        return Err(format!("states {number}, which is no finite number"));
    }
    Ok((number, typed))
}

/// What a measure type measures, of the kinds an annotation holds.
fn measure_type_kind(measure: &str) -> Option<ogeom_doc::MeasureKind> {
    match measure {
        "LENGTH_MEASURE" | "POSITIVE_LENGTH_MEASURE" | "NON_NEGATIVE_LENGTH_MEASURE" => {
            Some(ogeom_doc::MeasureKind::Length)
        }
        "PLANE_ANGLE_MEASURE" | "POSITIVE_PLANE_ANGLE_MEASURE" => {
            Some(ogeom_doc::MeasureKind::Angle)
        }
        "RATIO_MEASURE" | "POSITIVE_RATIO_MEASURE" => Some(ogeom_doc::MeasureKind::Ratio),
        "COUNT_MEASURE" => Some(ogeom_doc::MeasureKind::Count),
        _ => None,
    }
}

/// The measure type a measure-with-unit subtype states its value in,
/// `LENGTH_MEASURE` for `LENGTH_MEASURE_WITH_UNIT`; `None` for an
/// uncertainty, which may state any.
fn subtype_measure(subtype: &str) -> Option<&str> {
    (subtype != "UNCERTAINTY_MEASURE_WITH_UNIT")
        .then(|| subtype.strip_suffix("_WITH_UNIT"))
        .flatten()
}

/// Whether `instance` is a unit, and which: a length or an angle unit, or
/// the unit of another quantity, by the part or the SI name that says so.
/// `None` where it is no unit.
fn unit_class(instance: &Instance) -> Option<Result<UnitKind, String>> {
    let unit = instance
        .parts()
        .any(|(keyword, _)| keyword.ends_with("_UNIT") && !keyword.ends_with("_WITH_UNIT"));
    if !unit {
        return None;
    }
    let part = if instance.part("LENGTH_UNIT").is_some() {
        Some(UnitKind::Length)
    } else if instance.part("PLANE_ANGLE_UNIT").is_some() {
        Some(UnitKind::Angle)
    } else {
        None
    };
    if let Some(Arg::Enum(name)) = instance.part("SI_UNIT").and_then(<[Arg]>::last) {
        let named = match name.as_str() {
            "METRE" => Ok(UnitKind::Length),
            "RADIAN" => Ok(UnitKind::Angle),
            other => Err(format!("{} unit", other.to_lowercase())),
        };
        // The part and the name both say what the unit measures; where
        // they disagree, nothing says which is meant.
        return Some(match (part, named) {
            (Some(part), Ok(named)) if part != named => Err(format!(
                "unit whose part says {} and whose SI name says {}",
                part.name(),
                name.to_lowercase()
            )),
            (Some(part), Err(named)) => Err(format!(
                "unit whose part says {} and whose SI name says {named}",
                part.name()
            )),
            (_, named) => named,
        });
    }
    if let Some(part) = part {
        return Some(Ok(part));
    }
    let named = instance
        .parts()
        .map(|(keyword, _)| keyword)
        .find(|keyword| {
            keyword.ends_with("_UNIT")
                && !matches!(
                    *keyword,
                    "NAMED_UNIT" | "SI_UNIT" | "CONVERSION_BASED_UNIT" | "CONTEXT_DEPENDENT_UNIT"
                )
        })
        .unwrap_or("NAMED_UNIT");
    Some(Err(named.to_owned()))
}

/// Millimetres per SI length unit, or radians per SI angle unit, with
/// `prefix`; `None` for a prefix the standard does not define.
fn si_scale(prefix: Option<&str>, kind: UnitKind) -> Option<f64> {
    let Some(prefix) = prefix else {
        return Some(match kind {
            UnitKind::Length => 1000.0,
            UnitKind::Angle => 1.0,
        });
    };
    // Each scale written out, so none carries the rounding of a product.
    let (length, angle) = match prefix {
        "EXA" => (1e21, 1e18),
        "PETA" => (1e18, 1e15),
        "TERA" => (1e15, 1e12),
        "GIGA" => (1e12, 1e9),
        "MEGA" => (1e9, 1e6),
        "KILO" => (1e6, 1e3),
        "HECTO" => (1e5, 1e2),
        "DECA" => (1e4, 1e1),
        "DECI" => (1e2, 1e-1),
        "CENTI" => (1e1, 1e-2),
        "MILLI" => (1.0, 1e-3),
        "MICRO" => (1e-3, 1e-6),
        "NANO" => (1e-6, 1e-9),
        "PICO" => (1e-9, 1e-12),
        "FEMTO" => (1e-12, 1e-15),
        "ATTO" => (1e-15, 1e-18),
        _ => return None,
    };
    Some(match kind {
        UnitKind::Length => length,
        UnitKind::Angle => angle,
    })
}

/// Every reference in an argument tree, in order.
fn collect_refs(args: &[Arg], out: &mut Vec<u64>) {
    for arg in args {
        match arg {
            Arg::Ref(id) => out.push(*id),
            Arg::List(inner) => collect_refs(inner, out),
            Arg::Typed(typed) => collect_refs(&typed.1, out),
            _ => {}
        }
    }
}

/// Whether two points stand on one column about `circle`'s axis: the same
/// angle about it, to within the confusion distance along the circle
/// through `q`.
fn same_column(circle: &ogeom_math::Circle, p: Point, q: Point, tol: Tolerances) -> bool {
    let (lp, lq) = (circle.frame().to_local(p), circle.frame().to_local(q));
    let apart = (lp.y.atan2(lp.x) - lq.y.atan2(lq.x)).rem_euclid(core::f64::consts::TAU);
    let turn = apart.min(core::f64::consts::TAU - apart);
    turn * lq.x.hypot(lq.y) <= tol.confusion()
}

/// For a two-wire periodic face: each wire's single closed edge with its
/// vertex, empty when the shape is anything else.
/// The pole of `ball` a ring walked as `ring` turns toward: the side its
/// material lies on, left of the walk about the face's own normal, which is
/// the surface's (its chart's `du x dv`, inward on a ball framed
/// left-handed) where the face runs with its surface. `None` where the ring
/// has no curve to walk or stands square to neither pole.
fn pole_on_the_left(
    model: &Model,
    surface: &SurfaceGeometry,
    ball: ogeom_math::Sphere,
    ring: &Shape,
    at: &Shape,
    face_forward: bool,
    tol: Tolerances,
) -> OgeomResult<Option<Point>> {
    let Some(data) = model.node(ring).and_then(|n| n.data().as_edge()) else {
        return Ok(None);
    };
    let Some(ogeom_topo::EdgeRepr::Curve3d { curve, range, .. }) = data.curve3d() else {
        return Ok(None);
    };
    let Some(curve) = model.geometry().curve(*curve) else {
        return Ok(None);
    };
    let Some(start) = model
        .node(at)
        .and_then(|n| n.data().as_vertex())
        .map(|v| v.point)
    else {
        return Ok(None);
    };
    let reversed = ring.orientation() == ogeom_topo::Orientation::Reversed;
    let t = if reversed { range.1 } else { range.0 };
    let along = curve.d1_at(t, tol)? * if reversed { -1.0 } else { 1.0 };
    let local = ball.frame().to_local(start);
    let (u, v) = (
        local.y.atan2(local.x),
        (local.z / ball.radius()).clamp(-1.0, 1.0).asin(),
    );
    let (du, dv) = surface.d1_at(u, v, tol)?;
    let own = du.cross(dv);
    let normal = if face_forward { own } else { -own };
    let left = normal.cross(along);
    let axis = ball.frame().z().vector() * ball.radius();
    let lean = left.dot(axis);

    if lean.abs() <= tol.confusion() * left.magnitude() {
        return Ok(None);
    }
    Ok(Some(if lean > 0.0 {
        ball.centre() + axis
    } else {
        ball.centre() - axis
    }))
}

fn closed_ring_edges(model: &Model, wires: &[Shape]) -> OgeomResult<Vec<(Shape, Shape)>> {
    let mut out = Vec::new();
    for wire in wires {
        let edges = ogeom_topo::explore(
            model,
            wire,
            ogeom_topo::Filter::OfType(ogeom_topo::ShapeType::Edge),
        )?;
        if edges.len() != 1 {
            return Ok(Vec::new());
        }
        let edge = edges[0].clone();
        let Some((a, b)) = ogeom_algo::edge_vertices(model, &edge)? else {
            return Ok(Vec::new());
        };
        if !a.is_same(&b) {
            return Ok(Vec::new());
        }
        out.push((edge, a));
    }
    Ok(out)
}

/// The window of `curve` between the feet of two vertices that stand on it
/// short of its ends: both within a hair of the curve, in the curve's own
/// order, and not the whole curve. `None` where the vertices are off the
/// curve, reversed against it, or already at its ends.
fn window_between_feet(
    curve: &Curve,
    start: Point,
    end: Point,
    tol: Tolerances,
) -> Option<(f64, f64)> {
    let (lo, hi) = curve.domain();
    let samples = match curve {
        Curve::BSpline(spline) => (spline.control_points().len() * 8).max(64),
        _ => 64,
    };
    let foot = |p: Point| -> Option<f64> {
        let found = project_on_curve(curve, p, samples, tol).ok()?;
        (found.distance <= tol.confusion() * 1e4).then_some(found.parameter)
    };
    let (a, b) = (foot(start)?, foot(end)?);
    let slack = tol.parametric().max((hi - lo) * 1e-9);
    if b <= a + slack {
        return None;
    }
    if (a - lo).abs() <= slack && (b - hi).abs() <= slack {
        return None;
    }
    Some((a, b))
}

/// Which instances the reader has looked at.
///
/// One slot per possible id where the instance table has one, as it does
/// for the dense ids exporters write: the reader touches instances millions
/// of times, and a direct index beats hashing every touch. A file whose ids
/// are sparse (one instance numbered in the billions) gets a set instead of
/// a table that size.
enum Visited {
    Dense(Vec<bool>),
    Sparse(ogeom_core::FastSet<u64>),
}

impl Visited {
    fn for_instances(instances: &Instances) -> Self {
        match instances {
            Instances::Dense(slots) => Self::Dense(vec![false; slots.len()]),
            Instances::Sparse(_) => Self::Sparse(ogeom_core::FastSet::default()),
        }
    }

    fn mark(&mut self, id: u64) {
        match self {
            Self::Dense(slots) => {
                if let Some(slot) = usize::try_from(id).ok().and_then(|i| slots.get_mut(i)) {
                    *slot = true;
                }
            }
            Self::Sparse(seen) => {
                seen.insert(id);
            }
        }
    }

    fn seen(&self, id: u64) -> bool {
        match self {
            Self::Dense(slots) => usize::try_from(id)
                .ok()
                .and_then(|i| slots.get(i).copied())
                .unwrap_or(false),
            Self::Sparse(seen) => seen.contains(&id),
        }
    }
}

/// Bodies by the units they are read in: millimetres per length unit and
/// radians per angle unit or why that does not resolve, and the bodies,
/// each an id and whether it is a solid.
type UnitGroups = Vec<((f64, Scale), Vec<(u64, bool)>)>;

/// Millimetres per length unit or radians per angle unit, or why the unit
/// does not resolve.
type Scale = Result<f64, String>;

/// The units in force, as [`Reader::held_units`] keeps them.
struct HeldUnits {
    length: f64,
    angle: Scale,
    angle_read: bool,
}

/// A context's units, each kind apart: a unit of one kind that does not
/// resolve leaves the other kind as it is.
#[derive(Clone, Debug)]
struct Units {
    length: Scale,
    angle: Scale,
}

/// Each representation's context, and the representations each item is
/// listed in, each list ascending.
#[derive(Default)]
struct Representations {
    context: FastMap<u64, u64>,
    listing: FastMap<u64, Vec<u64>>,
}

/// The items and the context of a representation, whatever its subtype,
/// written simple or complex; `None` for anything else.
fn representation_parts(instance: &Instance) -> Option<(&[Arg], u64)> {
    let args = if instance.complex {
        instance.part("REPRESENTATION")?
    } else {
        let (keyword, args) = instance.parts.first()?;
        if !(keyword == "REPRESENTATION"
            || keyword.ends_with("_REPRESENTATION")
            || keyword.ends_with("_REPRESENTATION_WITH_PARAMETERS")
            || keyword.ends_with("_MODEL"))
        {
            return None;
        }
        args.as_slice()
    };
    let items = args.get(1)?.list()?;
    let context = args.get(2)?.reference()?;
    Some((items, context))
}

/// Whether two units agree, within what their own rounding allows; two
/// angle units that do not resolve agree where they fail alike.
fn same_units(a: &(f64, Scale), b: &(f64, Scale)) -> bool {
    same_scale(a.0, b.0)
        && match (&a.1, &b.1) {
            (Ok(p), Ok(q)) => same_scale(*p, *q),
            (Err(p), Err(q)) => p == q,
            _ => false,
        }
}

/// Whether two scales agree, within what their own rounding allows.
fn same_scale(p: f64, q: f64) -> bool {
    (p - q).abs() <= 1e-12 * p.abs().max(q.abs())
}

/// Which of a context's two units a value is read in.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum UnitKind {
    Length,
    Angle,
}

impl UnitKind {
    const BOTH: [Self; 2] = [Self::Length, Self::Angle];

    /// This kind's scale of `units`, millimetres or radians per unit.
    const fn of(self, units: &Units) -> &Scale {
        match self {
            Self::Length => &units.length,
            Self::Angle => &units.angle,
        }
    }

    const fn name(self) -> &'static str {
        match self {
            Self::Length => "length",
            Self::Angle => "angle",
        }
    }

    /// What this kind's scale counts.
    const fn unit(self) -> &'static str {
        match self {
            Self::Length => "mm",
            Self::Angle => "rad",
        }
    }

    /// The measure type this kind's values are stated in.
    const fn measure(self) -> &'static str {
        match self {
            Self::Length => "LENGTH_MEASURE",
            Self::Angle => "PLANE_ANGLE_MEASURE",
        }
    }

    /// The annotation's kind of measure this kind is.
    const fn measure_kind(self) -> ogeom_doc::MeasureKind {
        match self {
            Self::Length => ogeom_doc::MeasureKind::Length,
            Self::Angle => ogeom_doc::MeasureKind::Angle,
        }
    }
}

/// Units as a report names them.
fn format_units((length, angle): &(f64, Scale)) -> String {
    match angle {
        Ok(angle) => format!("{length} mm and {angle} rad per unit"),
        Err(_) => format!("{length} mm per unit and an angle unit that does not resolve"),
    }
}

/// The topology bodies in one unit built, kept apart from what bodies in
/// another build.
#[derive(Default)]
struct Built {
    vertices: FastMap<u64, Shape>,
    edges: FastMap<u64, BuiltEdge>,
    faces: FastMap<u64, Shape>,
    pieces: FastMap<u64, Vec<(u64, BuiltEdge)>>,
    band_faces: FastSet<u64>,
}

impl Built {
    /// Move what `reader` built into the archive.
    ///
    /// # Errors
    ///
    /// Where an entity was built for bodies in another unit as well.
    fn take_from(&mut self, reader: &mut Reader<'_>) -> OgeomResult<()> {
        fn merge<V>(
            kind: &str,
            into: &mut FastMap<u64, V>,
            from: FastMap<u64, V>,
        ) -> OgeomResult<()> {
            for (id, value) in from {
                if into.insert(id, value).is_some() {
                    ogeom_bail!(
                        Construction,
                        "#{id}: a {kind} of bodies whose representations are in \
                         different units; nothing says which units it is in"
                    );
                }
            }
            Ok(())
        }
        merge(
            "vertex",
            &mut self.vertices,
            std::mem::take(&mut reader.vertices),
        )?;
        merge("edge", &mut self.edges, std::mem::take(&mut reader.edges))?;
        merge("face", &mut self.faces, std::mem::take(&mut reader.faces))?;
        merge("edge", &mut self.pieces, std::mem::take(&mut reader.pieces))?;
        self.band_faces
            .extend(std::mem::take(&mut reader.band_faces));
        Ok(())
    }

    /// Hand everything archived back to `reader`.
    fn restore(self, reader: &mut Reader<'_>) {
        reader.vertices = self.vertices;
        reader.edges = self.edges;
        reader.faces = self.faces;
        reader.pieces = self.pieces;
        reader.band_faces = self.band_faces;
    }
}

/// A representation item's name: its `REPRESENTATION_ITEM` part's in a
/// complex instance, else its own first argument's.
fn item_name(instance: &Instance) -> String {
    instance
        .part("REPRESENTATION_ITEM")
        .or_else(|| instance.parts.first().map(|(_, args)| args.as_slice()))
        .and_then(<[Arg]>::first)
        .and_then(|arg| match arg {
            Arg::Str(name) => Some(name.clone()),
            _ => None,
        })
        .unwrap_or_default()
}

/// The first schema the header's `FILE_SCHEMA` names, without the object
/// identifier that may follow it, in capitals.
fn file_schema(header: &super::parse::Header) -> Option<String> {
    let (_, args) = header
        .iter()
        .find(|(keyword, _)| keyword == "FILE_SCHEMA")?;
    let Some(Arg::Str(first)) = args.first()?.list()?.first() else {
        return None;
    };
    let name = first.trim().split(['{', ' ']).next()?;
    (!name.is_empty()).then(|| name.to_ascii_uppercase())
}

/// The reference in argument `i`, or 0 (which names no entity, so the lookup
/// that follows refuses it) where the argument is missing or not a reference.
fn ref_at(args: &[Arg], i: usize) -> u64 {
    args.get(i).and_then(Arg::reference).unwrap_or(0)
}

/// Where an attribute sits in an instance of the entity that declares it,
/// or of any subtype. A simple instance lists every attribute, its
/// supertypes' first, so the attribute is at `flat`; a complex one keeps
/// each entity's own attributes in that entity's part, so it is at `own`
/// in the part of `entity`.
#[derive(Clone, Copy)]
struct Attribute {
    entity: &'static str,
    own: usize,
    flat: usize,
}

/// The attribute `at` of `instance`, written simple or complex.
fn attribute(instance: &Instance, at: Attribute) -> Option<&Arg> {
    if instance.complex {
        instance.part(at.entity)?.get(at.own)
    } else {
        instance.parts.first()?.1.get(at.flat)
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests;
