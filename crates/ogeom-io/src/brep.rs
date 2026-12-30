//! The `.brep` interchange text format, both directions.
//!
//! An interchange format for boundary representation, implemented from its
//! published specification. It carries exact geometry and full topology,
//! which is what makes it a bridge for an application moving onto this
//! kernel that a mesh cannot be.
//!
//! The file is a header followed by tables (placements, geometry, topology),
//! and the last of those is the interesting one. The header's first line,
//! the content type, is left out by a writer saving a shape on its own (as
//! a project archive holds its parts), so the version line alone is enough.
//! Topology records are written leaves first and *numbered backwards*: the
//! final record is number one, and a record refers to its children by how
//! far above it they sit. So a parent can only name children already
//! written, the file needs no forward references, and a reader can build
//! the model in a single pass with nothing left dangling.
//!
//! ## What crosses
//!
//! Everything this kernel's own geometry can say: lines, circles, ellipses,
//! parabolas, hyperbolas, B-splines, and the trimmed and offset forms over
//! them, in two dimensions and three; planes, cylinders, cones, spheres,
//! tori, extrusions, revolutions, B-spline surfaces, and trimmed and offset
//! forms over those. All of the topology, with every occurrence's
//! orientation and placement, and edges carrying their curve, their pcurves
//! and their seams.
//!
//! The reader also takes two spellings the writer never uses, each as the
//! exact geometry it names: a Bezier curve, as the one-span B-spline it
//! is, and a spline flagged periodic, unrolled and clamped over the period
//! it states, the same spline at every parameter of that period. The
//! writer writes every spline as non-periodic, so a periodic one is held
//! to its period: an edge running past it, on a curve or a chart curve
//! built on a periodic record, is refused by name, as is a trim, by its
//! basis's domain. A spline surface flagged periodic, and a sweep of a
//! curve built on a periodic record, are refused whole, by name: a face on
//! one may cross its seam, its chart curves running past the period.
//!
//! No record carries a reversal, so a curve run backwards crosses as a
//! forward curve through the same points in the same direction: a circle
//! or an ellipse with its frame turned, a hyperbola or a parabola with its
//! `y` turned round, a reversed trim as a trim of its basis reversed. Where
//! that curve reads the original at a shifted parameter (a conic run
//! backwards over a window not symmetric about zero), every curve of the
//! edge is written at the same shift, and the chart of a surface swept from
//! it moves with it, so the edge's curves still agree at each parameter.
//!
//! ## The two ends of an edge
//!
//! An edge in this kernel tells its start from its end by their order: the
//! start is its first vertex and the end its last, and either may be held
//! forward or reversed. A file tells the two by their sense instead, so of
//! an edge's two vertices, both held forward or reversed, [`write()`]
//! states the start forward (`+`) and the end reversed (`-`), whichever of
//! the two the model holds them in. A vertex held internal or external
//! keeps its sense, and so does the vertex beside it and a lone vertex,
//! which no order places.
//!
//! ## One parameter along an edge
//!
//! An edge here may carry a chart curve over a range of its own, matched
//! to the range of its curve in space end to end: a sphere's seam runs
//! from `-pi/2` to `pi/2` in space and from `0` to `pi` in its chart, a
//! cone's by its slant in space and by its height in its chart. The format
//! has every curve of an edge read at one parameter, so [`write()`] states
//! such a chart over the range of the curve in space: moved along its
//! parameter where the two ranges are as long, and otherwise stretched,
//! which a line (as a spline of degree one) and a spline take exactly.
//!
//! An edge record says whether its curves share their range, and whether
//! they agree at each parameter. A chart no record states over the curve's
//! range (an ellipse's, say), or whose stretch does not build, is written
//! over its own, and the edge says no to both. Otherwise the ranges are
//! shared. The second flag tells an application reading the file that it
//! need not measure the edge, so it is set only where agreement is known
//! at each parameter of the curve in space's range: the edge claims it,
//! has no length, or a closed form shows every chart curve, lifted and
//! placed where the file places it, within the edge's tolerance of its
//! curve in space, placed by its own record (see `agree`). The last needs
//! every chart written over the curve's range to the bit, and is never
//! read from samples. Anywhere else the flag is left unset, which asks
//! the reader to measure.
//!
//! ## Trimmed and offset cones
//!
//! The format states a cone's `v`, its window and its charts along the
//! generator, and so does [`write()`]. Under a trim or an offset, this
//! crate's writer from 0.11.3 to 0.27.0 stated them along the axis, and
//! nothing in a file says which writer wrote it. [`read`] follows the
//! format; [`read_with_cone_trims`] reads either way on the caller's word,
//! or with [`ConeTrims::Detect`] tells the two apart from the file's own
//! edges, refusing by name a file whose edges do not tell, and
//! [`read_reporting_cone_trims`] says which way it read.
//!
//! ## What does not
//!
//! One thing the reader does not take on faith alone: whether an edge's
//! representations agree on parameterization. Everything downstream
//! relies on that claim, so an edge is read as making it where a closed
//! form shows every chart, lifted and placed, within the edge's tolerance
//! of its curve in space over the whole range (see `agree`), whatever the
//! file says. Elsewhere the claim is the file's: an edge whose record makes
//! it is read so unless one of nine stations across the range shows a
//! chart off its curve, and an edge whose record does not is read so. A
//! station can show curves apart; it never shows them together.
//!
//! Cached triangulations and the polygons that go with them are parsed and
//! skipped rather than half-honoured: this kernel tessellates on demand and
//! keeps its own cache, and a mesh read from a file would be a mesh nobody
//! could say the deflection of. The bookkeeping flags each record carries
//! are read and dropped for the same reason: they describe the state of the
//! writer's own session, not the shape.

use ogeom_core::{FastMap, FastSet};
use std::borrow::Cow;
use std::fmt::Write as _;

use ogeom_core::{OgeomResult, Tolerance, Tolerances, ogeom_bail};
use ogeom_geom::{
    BSpline2d, BSplineCurve, BSplineSurface, Circle2d, CircleCurve, ConeSurface, Curve,
    Curve2d as _, Curve3d as _, CylinderSurface, Ellipse2d, EllipseCurve, ExtrusionSurface,
    Hyperbola2d, HyperbolaCurve, Line2d, LineCurve, Offset2d, OffsetCurve, ParabolaCurve,
    PlanarCurve, PlaneSurface, Reversible as _, RevolutionSurface, SphereSurface, Surface as _,
    SurfaceGeometry, TorusSurface, Transformable as _, Trimmed2d, TrimmedCurve, TrimmedSurface,
};
use ogeom_math::{
    Axis, Axis2, Blend, Circle, Circle2, Cone, ControlGrid, Cylinder, Direction, Direction2,
    Ellipse, Ellipse2, Frame, Frame2, Handedness, Hyperbola, Hyperbola2, KnotVector, Matrix3,
    Parabola, Plane, Point, Point2, Sphere, Torus, Transform, Transform2, TransformKind, Vector,
    Vector2, Weighted,
};
use ogeom_topo::{
    CurveId, EdgeData, EdgeRepr, FaceData, Location, Model, NodeData, Orientation, PCurveId, Shape,
    ShapeType, SurfaceId, TShape, TShapeId, VertexData,
};

/// What the format puts at the top of every file, and what a reader looks
/// for to know it is one. Data, not prose: these bytes are the format.
const CONTENT_TYPE: &str = "DBRep_DrawableShape";
const VERSION: &str = "CASCADE Topology V1, (c) Matra-Datavision";
/// What every version line opens with, whichever version it names.
const VERSION_FAMILY: &str = "CASCADE Topology V";

// --- writing -----------------------------------------------------------------

/// Write a shape as interchange text.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if the
/// shape carries geometry the format has no record for (a helical curve, a
/// curve living on a surface, the sinusoidal pcurve an oblique section
/// leaves on a cylinder), each refused by name rather than approximated into
/// something the file would claim was exact.
pub fn write(model: &Model, root: &Shape, tol: Tolerances) -> OgeomResult<String> {
    let mut tables = Tables::default();
    tables.gather(model, root, tol)?;

    let mut out = String::new();
    let _ = writeln!(out, "{CONTENT_TYPE}\n");
    let _ = writeln!(out, "{VERSION}");

    // Placements. Every location is written as its own matrix rather than as
    // a composition of others: the composition form exists to let a file
    // share a chain between many shapes, and nothing here is repeated often
    // enough for that to pay.
    let _ = writeln!(out, "Locations {}", tables.locations.len());
    for location in &tables.locations {
        let transform = location.composed(model.datums())?;
        let linear = transform.linear();
        let scale = transform.scale_factor();
        let translation = transform.translation_vector();
        // The record's kind on its own line, then the three rows.
        let _ = writeln!(out, "1");
        for row in 0..3 {
            let mut line = String::new();
            for column in 0..3 {
                let _ = write!(line, " {}", real(linear.get(row, column)? * scale));
            }
            let _ = write!(
                line,
                " {}",
                real(match row {
                    0 => translation.x,
                    1 => translation.y,
                    _ => translation.z,
                })
            );
            let _ = writeln!(out, "{}", line.trim_start());
        }
    }

    let _ = writeln!(out, "Curve2ds {}", tables.pcurves.len());
    for (id, surface, parameter) in &tables.pcurves {
        let Some(stated) = stated_chart(model, *id, *surface, *parameter, tol)? else {
            ogeom_bail!(Construction, "{UNSHIFTED}");
        };
        write_pcurve(&mut out, &stated, 0)?;
    }

    let _ = writeln!(out, "Curves {}", tables.curves.len());
    for (id, shift) in &tables.curves {
        let Some(geometry) = model.geometry().curve(*id) else {
            ogeom_bail!(Dangling, "a curve is not in this model");
        };
        let (form, own) = spelled(geometry, tol)?;
        let by = if own == *shift { 0.0 } else { own - shift };
        let Some(stated) = shifted(&form, by, tol)? else {
            ogeom_bail!(Construction, "{UNSHIFTED}");
        };
        write_curve(&mut out, &stated, 0)?;
    }

    // The two cached-mesh sections, empty. They are part of the file's
    // shape whether or not anything is in them.
    let _ = writeln!(out, "Polygon3D 0");
    let _ = writeln!(out, "PolygonOnTriangulations 0");

    let _ = writeln!(out, "Surfaces {}", tables.surfaces.len());
    for id in &tables.surfaces {
        let Some(geometry) = model.geometry().surface(*id) else {
            ogeom_bail!(Dangling, "a surface is not in this model");
        };
        write_surface(&mut out, geometry, tol, 0)?;
    }
    let _ = writeln!(out, "Triangulations 0");

    // Topology, leaves first. Record numbering counts backwards from the
    // last, so a child written earlier has the larger number.
    let total = tables.order.len();
    let _ = writeln!(out, "\nTShapes {total}");
    let number_of = |node: TShapeId| -> OgeomResult<usize> {
        let Some(position) = tables.index_of.get(&node) else {
            ogeom_bail!(Construction, "a subshape was never written");
        };
        Ok(total - position)
    };

    for node_id in &tables.order {
        let shape = Shape::of(*node_id);
        let Some(node) = model.node(&shape) else {
            ogeom_bail!(Dangling, "a shape is not in this model");
        };
        write_record(&mut out, model, &shape, &tables, tol)?;

        // Flags, then the children. Seven flags the format asks for and this
        // kernel does not keep: they record the writing session's own
        // bookkeeping (whether a shape was visited, modified, checked), and
        // reading them back as geometry would be reading somebody else's
        // scratch paper. Orientable is the one that is always true here.
        let _ = writeln!(out, "\n0001000");
        let mut line = String::new();
        // An edge has at most two vertices, its start first and its end
        // last, and either may be held forward or reversed. The file tells
        // the two by sense, so where an edge's two vertices are both held
        // forward or reversed, the start is stated forward and the end
        // reversed. Any other vertex keeps its sense: one held internal or
        // external, one beside such a vertex, which the order does not
        // place against it, and a lone one. So do every other shape's
        // children.
        let ends = matches!(node.data(), NodeData::Edge(_))
            && node.children().len() == 2
            && node.children().iter().all(|child| {
                matches!(
                    child.orientation(),
                    Orientation::Forward | Orientation::Reversed
                )
            });
        for (position, child) in node.children().iter().enumerate() {
            let sense = match position {
                0 if ends => Orientation::Forward,
                _ if ends => Orientation::Reversed,
                _ => child.orientation(),
            };
            let _ = write!(
                line,
                "{}{} {} ",
                match sense {
                    Orientation::Forward => "+",
                    Orientation::Reversed => "-",
                    Orientation::Internal => "i",
                    Orientation::External => "e",
                },
                number_of(child.node())?,
                tables.location_number(child.location()),
            );
        }
        let _ = writeln!(out, "{line}*");
    }

    // The final record says how the whole model is oriented and placed.
    let _ = writeln!(
        out,
        "\n{}{} {}",
        match root.orientation() {
            Orientation::Forward => "+",
            Orientation::Reversed => "-",
            Orientation::Internal => "i",
            Orientation::External => "e",
        },
        number_of(root.node())?,
        tables.location_number(root.location()),
    );
    Ok(out)
}

/// No record carries a reversal flag, so a curve reaching a record with one
/// would be written running the other way.
const BACKWARDS: &str = "a curve run backwards reached a record unspelled";

/// Why an edge is refused when its representations cannot be written over
/// one parameter.
const UNSHIFTED: &str = "an edge has a curve the format states only at a shifted \
                         parameter (a conic run backwards over a window not \
                         symmetric about zero), and another of its curves needs \
                         another shift, or has no record that shifts with it";

/// The tables a file's sections are: geometry by the order it is written,
/// topology leaves first, and every placement anything refers to.
///
/// A curve is written at a parameter shift (see [`spelled`]), and a chart
/// curve on its surface over a range ([`Parameter`]), so each is keyed by
/// what it is written as.
#[derive(Default)]
struct Tables {
    curves: Vec<(CurveId, f64)>,
    pcurves: Vec<(PCurveId, SurfaceId, Parameter)>,
    surfaces: Vec<SurfaceId>,
    locations: Vec<Location>,
    order: Vec<TShapeId>,
    index_of: FastMap<TShapeId, usize>,
    curve_at: FastMap<(CurveId, u64), usize>,
    pcurve_at: FastMap<(PCurveId, SurfaceId, [u64; 4]), usize>,
    surface_at: FastMap<SurfaceId, usize>,
    location_at: FastMap<Location, usize>,
    /// The shift each edge's parameter is written at: its curve in space is
    /// written at it, and its charts over the range that gives.
    edge_shift: FastMap<TShapeId, f64>,
    /// The parameter each of an edge's charts is written at, by the chart's
    /// index among the edge's representations, where it is not the edge's
    /// own shift.
    chart_parameter: FastMap<(TShapeId, usize), Parameter>,
    /// The edges with a chart left over a range that is not their curve's.
    ranges_differ: FastSet<TShapeId>,
    /// Where each of an edge's charts is written as used: the placement of
    /// the face's surface as seen from the edge, once per use the faces
    /// make of it, by the chart's index among the edge's representations.
    chart_uses: FastMap<TShapeId, Vec<(usize, Location)>>,
}

/// The parameter a chart curve is written at.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Parameter {
    /// The chart's own, this much further on.
    Shifted(f64),
    /// The chart's own range `from`, stretched onto `to`.
    Stretched { from: (f64, f64), to: (f64, f64) },
}

impl Parameter {
    /// The range a chart over `range` is written over.
    fn range(self, range: (f64, f64)) -> (f64, f64) {
        match self {
            Self::Shifted(shift) => (range.0 + shift, range.1 + shift),
            Self::Stretched { to, .. } => to,
        }
    }

    /// The parameter by its bits, for a table to be keyed by. A shift
    /// states no range to stretch onto, which no stretch does.
    const fn key(self) -> [u64; 4] {
        match self {
            Self::Shifted(shift) => [shift.to_bits(), 0, 0, 0],
            Self::Stretched { from, to } => [
                from.0.to_bits(),
                from.1.to_bits(),
                to.0.to_bits(),
                to.1.to_bits(),
            ],
        }
    }
}

impl Tables {
    /// Walk the shape leaves-first, numbering everything it refers to.
    fn gather(&mut self, model: &Model, root: &Shape, tol: Tolerances) -> OgeomResult<()> {
        self.visit(model, root, tol)?;
        // The file's own shape is placed by a record like any other.
        self.take_location(root.location());
        Ok(())
    }

    fn visit(&mut self, model: &Model, shape: &Shape, tol: Tolerances) -> OgeomResult<()> {
        if self.index_of.contains_key(&shape.node()) {
            return Ok(());
        }
        let Some(node) = model.node(shape) else {
            ogeom_bail!(Dangling, "shape is not in this model");
        };
        // Children first, so a parent's record can name them by how far
        // above it they were written.
        for child in node.children() {
            self.visit(model, child, tol)?;
            self.take_location(child.location());
        }
        match node.data() {
            NodeData::Edge(data) => {
                let shift = edge_shift(model, data, tol)?;
                if shift != 0.0 {
                    self.edge_shift.insert(shape.node(), shift);
                }
                // The range the edge's curve in space is written over, which
                // its charts are to share.
                let onto = data.curve3d().and_then(|r| match r {
                    EdgeRepr::Curve3d { range, .. } => Some((range.0 + shift, range.1 + shift)),
                    _ => None,
                });
                for (index, representation) in data.representations.iter().enumerate() {
                    let mut parameter = |charts: &[PCurveId], surface, range| {
                        let (parameter, shared) =
                            chart_parameter(model, charts, surface, range, onto, shift, tol)?;
                        if parameter != Parameter::Shifted(shift) {
                            self.chart_parameter
                                .insert((shape.node(), index), parameter);
                        }
                        if !shared {
                            self.ranges_differ.insert(shape.node());
                        }
                        OgeomResult::Ok(parameter)
                    };
                    match representation {
                        EdgeRepr::Curve3d {
                            curve, location, ..
                        } => {
                            self.take_curve(*curve, shift);
                            self.take_location(location);
                        }
                        EdgeRepr::PCurve {
                            curve,
                            range,
                            surface,
                            location,
                        } => {
                            let parameter = parameter(&[*curve], *surface, *range)?;
                            self.take_pcurve(*curve, *surface, parameter);
                            self.take_surface(*surface);
                            self.take_location(&location.inverted());
                        }
                        EdgeRepr::Seam {
                            forward,
                            reversed,
                            range,
                            surface,
                            location,
                        } => {
                            let parameter = parameter(&[*forward, *reversed], *surface, *range)?;
                            self.take_pcurve(*forward, *surface, parameter);
                            self.take_pcurve(*reversed, *surface, parameter);
                            self.take_surface(*surface);
                            self.take_location(&location.inverted());
                        }
                        _ => {}
                    }
                }
            }
            NodeData::Face(data) => {
                self.take_surface(data.surface);
                self.take_location(&data.location);
                // The format names an edge's chart on a face by where the
                // face's surface sits as seen from the edge: the face's own
                // placement taken back through the edge's inside the face.
                for wire in model.children_of(&Shape::of(shape.node()))? {
                    for edge in model.children_of(&wire)? {
                        let Some(edge_data) = model.node(&edge).and_then(|n| n.data().as_edge())
                        else {
                            continue;
                        };
                        let Some(index) = edge_data.representations.iter().position(|r| {
                            Some(r) == edge_data.pcurve_for(data.surface, edge.location())
                        }) else {
                            continue;
                        };
                        let seen = edge.location().inverted().then(&data.location);
                        self.take_location(&seen);
                        let uses = self.chart_uses.entry(edge.node()).or_default();
                        if !uses.contains(&(index, seen.clone())) {
                            uses.push((index, seen));
                        }
                    }
                }
            }
            NodeData::Vertex(_) | NodeData::Container => {}
        }
        self.index_of.insert(shape.node(), self.order.len());
        self.order.push(shape.node());
        Ok(())
    }

    fn take_curve(&mut self, id: CurveId, shift: f64) {
        let key = (id, shift.to_bits());
        if !self.curve_at.contains_key(&key) {
            self.curve_at.insert(key, self.curves.len());
            self.curves.push((id, shift));
        }
    }

    fn take_pcurve(&mut self, id: PCurveId, surface: SurfaceId, parameter: Parameter) {
        let key = (id, surface, parameter.key());
        if !self.pcurve_at.contains_key(&key) {
            self.pcurve_at.insert(key, self.pcurves.len());
            self.pcurves.push((id, surface, parameter));
        }
    }

    fn take_surface(&mut self, id: SurfaceId) {
        if !self.surface_at.contains_key(&id) {
            self.surface_at.insert(id, self.surfaces.len());
            self.surfaces.push(id);
        }
    }

    fn take_location(&mut self, location: &Location) {
        if location.is_identity() || self.location_at.contains_key(location) {
            return;
        }
        self.location_at
            .insert(location.clone(), self.locations.len());
        self.locations.push(location.clone());
    }

    /// The file's number for a placement: one-based, and zero for identity,
    /// which the format spells as "no placement at all".
    fn location_number(&self, location: &Location) -> usize {
        if location.is_identity() {
            return 0;
        }
        self.location_at.get(location).map_or(0, |at| at + 1)
    }

    fn curve_number(&self, id: CurveId, shift: f64) -> usize {
        self.curve_at
            .get(&(id, shift.to_bits()))
            .map_or(0, |at| at + 1)
    }

    fn pcurve_number(&self, id: PCurveId, surface: SurfaceId, parameter: Parameter) -> usize {
        self.pcurve_at
            .get(&(id, surface, parameter.key()))
            .map_or(0, |at| at + 1)
    }

    fn surface_number(&self, id: SurfaceId) -> usize {
        self.surface_at.get(&id).map_or(0, |at| at + 1)
    }
}

/// One topology record's own data: everything before the flag word.
fn write_record(
    out: &mut String,
    model: &Model,
    shape: &Shape,
    tables: &Tables,
    tol: Tolerances,
) -> OgeomResult<()> {
    let Some(node) = model.node(shape) else {
        ogeom_bail!(Dangling, "a shape is not in this model");
    };
    match node.data() {
        NodeData::Vertex(data) => {
            let _ = writeln!(out, "Ve");
            let _ = writeln!(out, "{}", real(data.tolerance.get()));
            let _ = writeln!(
                out,
                "{} {} {}",
                real(data.point.x),
                real(data.point.y),
                real(data.point.z)
            );
            // A vertex's parameters on the curves through it are recoverable
            // by projection and are not written, so the list is empty.
            let _ = writeln!(out, "0 0");
        }
        NodeData::Edge(data) => {
            let shift = tables.edge_shift.get(&shape.node()).copied().unwrap_or(0.0);
            let parameter = |index: usize| {
                tables
                    .chart_parameter
                    .get(&(shape.node(), index))
                    .copied()
                    .unwrap_or(Parameter::Shifted(shift))
            };
            // Each use the faces make of a chart is its own line, at the
            // placement that use names: where the face's surface sits as
            // seen from the edge. A chart no face uses is written as if its
            // face sat where the edge does.
            let placements = |index: usize| -> Vec<Location> {
                let uses: Vec<Location> = tables
                    .chart_uses
                    .get(&shape.node())
                    .map(|uses| {
                        uses.iter()
                            .filter(|(at, _)| *at == index)
                            .map(|(_, seen)| seen.clone())
                            .collect()
                    })
                    .unwrap_or_default();
                if uses.is_empty() {
                    data.representations[index]
                        .location()
                        .map(Location::inverted)
                        .into_iter()
                        .collect()
                } else {
                    uses
                }
            };
            // The flag tells a reader it need not measure the edge, so it
            // is set only where agreement is known at each parameter of
            // the curve's range as the file reads it: the model claims it,
            // the edge has no length and so no curve in space for a chart
            // to leave, or a closed form shows it ([`agree::proven`]).
            // Otherwise it is left for the reader to measure.
            //
            // The claim matches the curves range to range. The format reads
            // them at one parameter, so it does not hold in it for a chart
            // written over a range of its own. The proof reads each chart
            // over its own range too, so it holds only where every chart is
            // written over the curve's range to the bit: a chart a hair
            // longer is read short of its end.
            let shared = !tables.ranges_differ.contains(&shape.node());
            let onto = data.curve3d().and_then(|r| match r {
                EdgeRepr::Curve3d { range, .. } => Some((range.0 + shift, range.1 + shift)),
                _ => None,
            });
            let exact = data
                .representations
                .iter()
                .enumerate()
                .all(|(index, representation)| match representation {
                    EdgeRepr::PCurve { range, .. } | EdgeRepr::Seam { range, .. } => {
                        Some(parameter(index).range(*range)) == onto
                    }
                    _ => true,
                });
            let agrees = shared
                && (data.same_parameter()
                    || data.degenerate
                    || (exact && agree::proven(model, data, tol, &placements)));
            let _ = writeln!(out, "Ed");
            let _ = writeln!(
                out,
                " {} {} {} {}",
                real(data.tolerance.get()),
                usize::from(agrees),
                usize::from(shared),
                usize::from(data.degenerate)
            );
            for (index, representation) in data.representations.iter().enumerate() {
                let parameter = parameter(index);
                let seen = placements(index);
                match representation {
                    EdgeRepr::Curve3d {
                        curve,
                        range,
                        location,
                    } => {
                        let _ = writeln!(
                            out,
                            "1 {} {} {} {}",
                            tables.curve_number(*curve, shift),
                            tables.location_number(location),
                            real(range.0 + shift),
                            real(range.1 + shift)
                        );
                    }
                    EdgeRepr::PCurve {
                        curve,
                        range,
                        surface,
                        ..
                    } => {
                        let range = parameter.range(*range);
                        for seen in &seen {
                            let _ = writeln!(
                                out,
                                "2 {} {} {} {} {}",
                                tables.pcurve_number(*curve, *surface, parameter),
                                tables.surface_number(*surface),
                                tables.location_number(seen),
                                real(range.0),
                                real(range.1)
                            );
                        }
                    }
                    EdgeRepr::Seam {
                        forward,
                        reversed,
                        range,
                        surface,
                        ..
                    } => {
                        let range = parameter.range(*range);
                        for seen in &seen {
                            let _ = writeln!(
                                out,
                                "3 {} {} C0 {} {} {} {}",
                                tables.pcurve_number(*forward, *surface, parameter),
                                tables.pcurve_number(*reversed, *surface, parameter),
                                tables.surface_number(*surface),
                                tables.location_number(seen),
                                real(range.0),
                                real(range.1)
                            );
                        }
                    }
                    other => ogeom_bail!(
                        Construction,
                        "an edge carries a representation this format has no \
                         record for: {other:?}"
                    ),
                }
            }
            let _ = writeln!(out, "0");
        }
        NodeData::Face(data) => {
            let _ = writeln!(out, "Fa");
            let _ = writeln!(
                out,
                "0 {} {} {}",
                real(data.tolerance.get()),
                tables.surface_number(data.surface),
                tables.location_number(&data.location)
            );
        }
        NodeData::Container => {
            let kind = match model.kind_of(shape)? {
                ShapeType::Wire => "Wi",
                ShapeType::Shell => "Sh",
                ShapeType::Solid => "So",
                ShapeType::CompSolid => "CS",
                ShapeType::Compound => "Co",
                other => ogeom_bail!(Construction, "a {other:?} has no record in this format"),
            };
            let _ = writeln!(out, "{kind}\n");
        }
    }
    let _ = tol;
    Ok(())
}

/// Write a curve [`spelled`] in the format's terms.
fn write_curve(out: &mut String, curve: &Curve, depth: usize) -> OgeomResult<()> {
    let backwards = match curve {
        Curve::Circle(c) => c.is_reversed(),
        Curve::Ellipse(e) => e.is_reversed(),
        Curve::Hyperbola(h) => h.is_reversed(),
        Curve::Parabola(p) => p.is_reversed(),
        Curve::Trimmed(t) => t.is_reversed(),
        _ => false,
    };
    if backwards {
        ogeom_bail!(Construction, "{BACKWARDS}");
    }
    match curve {
        Curve::Line(l) => {
            let axis = l.axis();
            let _ = writeln!(
                out,
                "1 {} {}",
                point(axis.location),
                direction(axis.direction.vector())
            );
        }
        Curve::Circle(c) => {
            let circle = c.circle();
            let frame = circle.frame();
            let _ = writeln!(
                out,
                "2 {} {} {} {} {}",
                point(frame.origin()),
                direction(frame.z().vector()),
                direction(frame.x().vector()),
                direction(frame.y().vector()),
                real(circle.radius())
            );
        }
        Curve::Ellipse(e) => {
            let ellipse = e.ellipse();
            let frame = ellipse.frame();
            let _ = writeln!(
                out,
                "3 {} {} {} {} {} {}",
                point(frame.origin()),
                direction(frame.z().vector()),
                direction(frame.x().vector()),
                direction(frame.y().vector()),
                real(ellipse.major_radius()),
                real(ellipse.minor_radius())
            );
        }
        Curve::Parabola(p) => {
            let parabola = p.parabola();
            let frame = parabola.frame();
            let _ = writeln!(
                out,
                "4 {} {} {} {} {}",
                point(frame.origin()),
                direction(frame.z().vector()),
                direction(frame.x().vector()),
                direction(frame.y().vector()),
                real(parabola.focal())
            );
        }
        Curve::Hyperbola(h) => {
            let hyperbola = h.hyperbola();
            let frame = hyperbola.frame();
            let _ = writeln!(
                out,
                "5 {} {} {} {} {} {}",
                point(frame.origin()),
                direction(frame.z().vector()),
                direction(frame.x().vector()),
                direction(frame.y().vector()),
                real(hyperbola.major_radius()),
                real(hyperbola.minor_radius())
            );
        }
        Curve::BSpline(b) => {
            let rational = b
                .control_points()
                .iter()
                .any(|c| (c.weight - 1.0).abs() > 0.0);
            let distinct = b.knots().distinct();
            let mut line = format!(
                "7 {} 0  {} {} {}",
                usize::from(rational),
                b.knots().degree(),
                b.control_points().len(),
                distinct.len()
            );
            for control in b.control_points() {
                let at = control.point();
                let _ = write!(line, " {}", point(at));
                if rational {
                    let _ = write!(line, " {}", real(control.weight));
                }
            }
            let _ = writeln!(out, "{line}");
            let mut knot_line = String::new();
            for (value, multiplicity) in distinct {
                let _ = write!(knot_line, " {} {multiplicity}", real(value));
            }
            let _ = writeln!(out, "{knot_line}");
        }
        Curve::Trimmed(t) => {
            // An end at its basis's open end is the format's infinity, as
            // a surface's is ([`write_surface`]).
            let ((lo, hi), open) = (t.domain(), runs_on(curve));
            let lo = if open.0 { -INFINITE } else { lo };
            let hi = if open.1 { INFINITE } else { hi };
            let _ = writeln!(out, "8 {} {}", real(lo), real(hi));
            write_curve(out, t.basis(), deeper(depth)?)?;
        }
        Curve::Offset(o) => {
            let _ = writeln!(
                out,
                "9 {} {}",
                real(o.distance()),
                direction(o.reference().vector())
            );
            write_curve(out, o.basis(), deeper(depth)?)?;
        }
        Curve::Helix(_) | Curve::OnSurface(_) => ogeom_bail!(
            Construction,
            "the format has no record for a helix or a curve carried on a \
             surface, and writing one as anything else would be writing a \
             different curve"
        ),
    }
    Ok(())
}

/// Write a chart curve [`spelled2`] in the format's terms.
fn write_pcurve(out: &mut String, curve: &PlanarCurve, depth: usize) -> OgeomResult<()> {
    let backwards = match curve {
        PlanarCurve::Circle(c) => c.is_reversed(),
        PlanarCurve::Ellipse(e) => e.is_reversed(),
        PlanarCurve::Hyperbola(h) => h.is_reversed(),
        PlanarCurve::Trimmed(t) => t.is_reversed(),
        _ => false,
    };
    if backwards {
        ogeom_bail!(Construction, "{BACKWARDS}");
    }
    match curve {
        PlanarCurve::Line(l) => {
            let axis = l.axis();
            let _ = writeln!(
                out,
                "1 {} {}",
                point2(axis.location),
                direction2(axis.direction.vector())
            );
        }
        PlanarCurve::Circle(c) => {
            let circle = c.circle();
            let frame = circle.frame();
            let _ = writeln!(
                out,
                "2 {} {} {} {}",
                point2(frame.origin()),
                direction2(frame.x().vector()),
                direction2(frame.y().vector()),
                real(circle.radius())
            );
        }
        PlanarCurve::Ellipse(e) => {
            let ellipse = e.ellipse();
            let frame = ellipse.frame();
            let _ = writeln!(
                out,
                "3 {} {} {} {} {}",
                point2(frame.origin()),
                direction2(frame.x().vector()),
                direction2(frame.y().vector()),
                real(ellipse.major_radius()),
                real(ellipse.minor_radius())
            );
        }
        PlanarCurve::Hyperbola(h) => {
            let hyperbola = h.hyperbola();
            let frame = hyperbola.frame();
            let _ = writeln!(
                out,
                "5 {} {} {} {} {}",
                point2(frame.origin()),
                direction2(frame.x().vector()),
                direction2(frame.y().vector()),
                real(hyperbola.major_radius()),
                real(hyperbola.minor_radius())
            );
        }
        PlanarCurve::BSpline(b) => {
            let rational = b
                .control_points()
                .iter()
                .any(|c| (c.weight - 1.0).abs() > 0.0);
            let distinct = b.knots().distinct();
            let mut line = format!(
                "7 {} 0  {} {} {}",
                usize::from(rational),
                b.knots().degree(),
                b.control_points().len(),
                distinct.len()
            );
            for control in b.control_points() {
                let at = control.point();
                let _ = write!(line, " {}", point2(at));
                if rational {
                    let _ = write!(line, " {}", real(control.weight));
                }
            }
            let _ = writeln!(out, "{line}");
            let mut knot_line = String::new();
            for (value, multiplicity) in distinct {
                let _ = write!(knot_line, " {} {multiplicity}", real(value));
            }
            let _ = writeln!(out, "{knot_line}");
        }
        PlanarCurve::Trimmed(t) => {
            let ((lo, hi), open) = (t.domain(), chart_runs_on(curve));
            let lo = if open.0 { -INFINITE } else { lo };
            let hi = if open.1 { INFINITE } else { hi };
            let _ = writeln!(out, "8 {} {}", real(lo), real(hi));
            write_pcurve(out, t.basis(), deeper(depth)?)?;
        }
        PlanarCurve::Offset(o) => {
            let _ = writeln!(out, "9 {}", real(o.distance()));
            write_pcurve(out, o.basis(), deeper(depth)?)?;
        }
        PlanarCurve::Trig(_) => ogeom_bail!(
            Construction,
            "the format has no record for the sinusoidal chart curve an \
             oblique section leaves on a cylinder; writing it as a spline \
             would be writing a fit and calling it exact"
        ),
    }
    Ok(())
}

fn write_surface(
    out: &mut String,
    surface: &SurfaceGeometry,
    tol: Tolerances,
    depth: usize,
) -> OgeomResult<()> {
    // The elementary surfaces all begin the same way: an origin and the
    // frame's three directions, normal first.
    let seat = |frame: &Frame| {
        format!(
            "{} {} {} {}",
            point(frame.origin()),
            direction(frame.z().vector()),
            direction(frame.x().vector()),
            direction(frame.y().vector())
        )
    };
    match surface {
        SurfaceGeometry::Plane(p) => {
            let _ = writeln!(out, "1 {}", seat(&p.plane().frame()));
        }
        SurfaceGeometry::Cylinder(c) => {
            let _ = writeln!(
                out,
                "2 {} {}",
                seat(&c.cylinder().frame()),
                real(c.cylinder().radius())
            );
        }
        SurfaceGeometry::Cone(c) => {
            let cone = c.cone();
            let _ = writeln!(
                out,
                "3 {} {} {}",
                seat(&cone.frame()),
                real(cone.reference_radius()),
                real(cone.half_angle())
            );
        }
        SurfaceGeometry::Sphere(s) => {
            let _ = writeln!(
                out,
                "4 {} {}",
                seat(&s.sphere().frame()),
                real(s.sphere().radius())
            );
        }
        SurfaceGeometry::Torus(t) => {
            let torus = t.torus();
            let _ = writeln!(
                out,
                "5 {} {} {}",
                seat(&torus.frame()),
                real(torus.major_radius()),
                real(torus.minor_radius())
            );
        }
        SurfaceGeometry::Extrusion(e) => {
            let _ = writeln!(out, "6 {}", direction(e.direction().vector()));
            write_curve(out, &spelled(e.curve(), tol)?.0, depth)?;
        }
        SurfaceGeometry::Revolution(r) => {
            let axis = r.axis();
            let _ = writeln!(
                out,
                "7 {} {}",
                point(axis.location),
                direction(axis.direction.vector())
            );
            write_curve(out, &spelled(r.curve(), tol)?.0, depth)?;
        }
        SurfaceGeometry::BSpline(b) => {
            let grid = b.grid();
            let rational = grid.points().iter().any(|c| (c.weight - 1.0).abs() > 0.0);
            let u_distinct = b.u_knots().distinct();
            let v_distinct = b.v_knots().distinct();
            let _ = writeln!(
                out,
                "9 {} {} 0 0 {} {} {} {} {} {}",
                usize::from(rational),
                usize::from(rational),
                b.u_knots().degree(),
                b.v_knots().degree(),
                grid.u_count(),
                grid.v_count(),
                u_distinct.len(),
                v_distinct.len()
            );
            // Poles run u-major: all of one u row's v values, then the next.
            for i in 0..grid.u_count() {
                let mut line = String::new();
                for j in 0..grid.v_count() {
                    let control = grid.points()[i * grid.v_count() + j];
                    let at = control.point();
                    let _ = write!(line, " {}", point(at));
                    if rational {
                        let _ = write!(line, " {}", real(control.weight));
                    }
                }
                let _ = writeln!(out, "{line}");
            }
            let mut line = String::new();
            for (value, multiplicity) in u_distinct {
                let _ = write!(line, " {} {multiplicity}", real(value));
            }
            let _ = writeln!(out, "{line}");
            let mut line = String::new();
            for (value, multiplicity) in v_distinct {
                let _ = write!(line, " {} {multiplicity}", real(value));
            }
            let _ = writeln!(out, "{line}");
        }
        SurfaceGeometry::Trimmed(t) => {
            let ((u0, u1), (v0, v1)) = t.domain();
            // A cone's `v` runs along its axis here and along its ruling in
            // the format, its window as its charts. An end at the carrier's
            // open end is written as the format's infinity, which reads back
            // as that end ([`open_end`]): carried back and forth, it would
            // land a rounding past it.
            let along = ruling_scale(t.basis());
            let (u_open, v_open) = left_open(t);
            let (u0, u1) = (
                if u_open.0 { -INFINITE } else { u0 },
                if u_open.1 { INFINITE } else { u1 },
            );
            let (v0, v1) = (
                if v_open.0 {
                    -INFINITE
                } else {
                    along_ruling(v0, along)
                },
                if v_open.1 {
                    INFINITE
                } else {
                    along_ruling(v1, along)
                },
            );
            let moved = chart_shift(t.basis(), tol)?;
            let ((u0, u1), (v0, v1)) = ((u0 + moved.x, u1 + moved.x), (v0 + moved.y, v1 + moved.y));
            let _ = writeln!(
                out,
                "10 {} {} {} {}",
                real(u0),
                real(u1),
                real(v0),
                real(v1)
            );
            write_surface(out, t.basis(), tol, deeper(depth)?)?;
        }
        SurfaceGeometry::Offset(o) => {
            let _ = writeln!(out, "11 {}", real(o.distance()));
            write_surface(out, o.basis(), tol, deeper(depth)?)?;
        }
    }
    Ok(())
}

/// A number, written so it reads back as itself.
fn real(v: f64) -> String {
    let mut text = format!("{v:?}");
    if text.ends_with(".0") {
        text.truncate(text.len() - 2);
    }
    text
}

fn point(p: Point) -> String {
    format!("{} {} {}", real(p.x), real(p.y), real(p.z))
}

fn point2(p: Point2) -> String {
    format!("{} {}", real(p.x), real(p.y))
}

fn direction(v: Vector) -> String {
    format!("{} {} {}", real(v.x), real(v.y), real(v.z))
}

fn direction2(v: Vector2) -> String {
    format!("{} {}", real(v.x), real(v.y))
}

// --- reversal in the format's terms ------------------------------------------

/// A curve as the format can state it: the same points in the same
/// direction, with no reversal flag, since no record carries one. The
/// curve's point at `u` is the spelling's at `u + shift`.
///
/// A circle or an ellipse run backwards is its conic with the frame turned
/// half a turn about `x`, at the same parameter. A hyperbola or a parabola
/// run backwards over `[lo, hi]` reads its conic at `lo + hi - u`, which is
/// the conic with its `y` turned round read at `u - lo - hi`: the same
/// parameter when the domain is symmetric about zero, and otherwise that
/// conic trimmed to the mirrored domain `[-hi, -lo]`, shifted. A reversed
/// trim over `[s, e]` reads its basis at `s + e - u`, which is the reversed
/// basis read `lo + hi - s - e` further on. Where the reversed basis can
/// take that shift into its own geometry ([`shifted`]), the parameter is
/// kept.
fn spelled(curve: &Curve, tol: Tolerances) -> OgeomResult<(Cow<'_, Curve>, f64)> {
    let owned = |c: Curve| Cow::Owned(c);
    Ok(match curve {
        Curve::Circle(c) if c.is_reversed() => (owned(c.forward(tol)?.into()), 0.0),
        Curve::Ellipse(e) if e.is_reversed() => (owned(e.forward(tol)?.into()), 0.0),
        Curve::Hyperbola(h) if h.is_reversed() => {
            let (lo, hi) = h.domain();
            let conic = h.hyperbola();
            let turned = Hyperbola::new(
                turned_about_x(conic.frame(), tol)?,
                conic.major_radius(),
                conic.minor_radius(),
                tol,
            )?;
            let (form, shift) = mirrored(
                HyperbolaCurve::over(turned, -hi, -lo)?.into(),
                (lo, hi),
                tol,
            )?;
            (owned(form), shift)
        }
        Curve::Parabola(p) if p.is_reversed() => {
            let (lo, hi) = p.domain();
            let conic = p.parabola();
            let turned = Parabola::new(turned_about_x(conic.frame(), tol)?, conic.focal(), tol)?;
            let (form, shift) =
                mirrored(ParabolaCurve::over(turned, -hi, -lo)?.into(), (lo, hi), tol)?;
            (owned(form), shift)
        }
        Curve::Trimmed(t) => {
            let (s, e) = t.domain();
            let (basis, shift) = if t.is_reversed() {
                let (lo, hi) = t.basis().domain();
                let reversed = t.basis().reversed();
                let (basis, shift) = spelled(&reversed, tol)?;
                let basis = basis.into_owned();
                (Cow::Owned(basis), shift + ((lo + hi) - (s + e)))
            } else {
                spelled(t.basis(), tol)?
            };
            if let Cow::Borrowed(_) = basis {
                (Cow::Borrowed(curve), 0.0)
            } else if shift == 0.0 {
                (
                    owned(TrimmedCurve::new(basis.into_owned(), s, e, tol)?.into()),
                    0.0,
                )
            } else if let Some(moved) = shifted(&basis, shift, tol)? {
                (owned(TrimmedCurve::new(moved, s, e, tol)?.into()), 0.0)
            } else {
                let trimmed = TrimmedCurve::new(basis.into_owned(), s + shift, e + shift, tol)?;
                (owned(trimmed.into()), shift)
            }
        }
        Curve::Offset(o) => match spelled(o.basis(), tol)? {
            (Cow::Borrowed(_), _) => (Cow::Borrowed(curve), 0.0),
            (basis, shift) => {
                let offset = OffsetCurve::new(basis.into_owned(), o.distance(), o.reference())?;
                (owned(Curve::Offset(Box::new(offset))), shift)
            }
        },
        other => (Cow::Borrowed(other), 0.0),
    })
}

/// A conic run backwards over `domain`, given as its turned conic over the
/// mirrored domain: the parameter is kept where the domain is symmetric
/// about zero, and the turned conic is trimmed to the mirrored domain, the
/// parameter shifted, where it is not.
fn mirrored(turned: Curve, (lo, hi): (f64, f64), tol: Tolerances) -> OgeomResult<(Curve, f64)> {
    let shift = -(lo + hi);
    Ok(if shift == 0.0 {
        (turned, 0.0)
    } else {
        (TrimmedCurve::new(turned, -hi, -lo, tol)?.into(), shift)
    })
}

/// A frame turned half a turn about its own `x`: the same `x`, `y` and the
/// normal turned round, so a conic in it is the one in `frame` read at the
/// negated parameter.
fn turned_about_x(frame: Frame, tol: Tolerances) -> OgeomResult<Frame> {
    Frame::from_axes(
        frame.origin(),
        frame.x(),
        frame.y().reversed(),
        frame.z().reversed(),
        tol,
    )
}

/// A spelled curve read `by` further on: the curve whose point at `u` is
/// this one's at `u + by`, where a record states it in closed form. A
/// line's origin moves along it, a circle's frame turns about its normal,
/// a spline's knots move, and a trim or an offset follows its basis. An
/// ellipse's eccentric angle, a hyperbola's and a parabola's parameter do
/// not shift within their records, and give `None`.
fn shifted(curve: &Curve, by: f64, tol: Tolerances) -> OgeomResult<Option<Curve>> {
    if by == 0.0 {
        return Ok(Some(curve.clone()));
    }
    Ok(match curve {
        Curve::Line(l) => {
            let axis = l.axis();
            let (lo, hi) = l.domain();
            let moved = Axis::new(axis.point_at(by), axis.direction);
            Some(LineCurve::over(moved, lo - by, hi - by)?.into())
        }
        Curve::Circle(c) if !c.is_reversed() => {
            let circle = c.circle();
            let frame = turned_by(circle.frame(), by, tol)?;
            Some(CircleCurve::new(Circle::new(frame, circle.radius(), tol)?).into())
        }
        Curve::BSpline(b) => {
            let knots = b.knots().knots().iter().map(|k| k - by).collect();
            let knots = KnotVector::new(knots, b.knots().degree())?;
            Some(BSplineCurve::rational(knots, b.control_points().to_vec())?.into())
        }
        Curve::Trimmed(t) if !t.is_reversed() => match shifted(t.basis(), by, tol)? {
            Some(basis) => {
                let (s, e) = t.domain();
                Some(TrimmedCurve::new(basis, s - by, e - by, tol)?.into())
            }
            None => None,
        },
        Curve::Offset(o) => match shifted(o.basis(), by, tol)? {
            Some(basis) => Some(Curve::Offset(Box::new(OffsetCurve::new(
                basis,
                o.distance(),
                o.reference(),
            )?))),
            None => None,
        },
        _ => None,
    })
}

/// `frame` turned by `angle` about its normal: a circle in it is the one in
/// `frame` read `angle` further on.
fn turned_by(frame: Frame, angle: f64, tol: Tolerances) -> OgeomResult<Frame> {
    let (sin, cos) = angle.sin_cos();
    let (x, y) = (frame.x().vector(), frame.y().vector());
    Frame::from_axes(
        frame.origin(),
        Direction::new(x * cos + y * sin, tol)?,
        Direction::new(y * cos - x * sin, tol)?,
        frame.z(),
        tol,
    )
}

/// A chart curve as the format can state it, as [`spelled`] in space. A
/// circle or an ellipse run backwards is its conic with the frame's `y`
/// turned round, a mirror-image frame the record states as it is. A
/// hyperbola run backwards is the branch with its `y` turned round, read
/// at `u - lo - hi`.
fn spelled2(curve: &PlanarCurve, tol: Tolerances) -> OgeomResult<(Cow<'_, PlanarCurve>, f64)> {
    let owned = |c: PlanarCurve| Cow::Owned(c);
    Ok(match curve {
        PlanarCurve::Circle(c) if c.is_reversed() => {
            let circle = c.circle();
            let frame = mirrored_frame(circle.frame(), tol)?;
            let turned = Circle2d::new(Circle2::new(frame, circle.radius(), tol)?);
            (owned(turned.into()), 0.0)
        }
        PlanarCurve::Ellipse(e) if e.is_reversed() => {
            let ellipse = e.ellipse();
            let frame = mirrored_frame(ellipse.frame(), tol)?;
            let turned = Ellipse2::new(frame, ellipse.major_radius(), ellipse.minor_radius(), tol)?;
            (owned(Ellipse2d::new(turned).into()), 0.0)
        }
        PlanarCurve::Hyperbola(h) if h.is_reversed() => {
            let (lo, hi) = h.domain();
            let conic = h.hyperbola();
            let turned = Hyperbola2::new(
                mirrored_frame(conic.frame(), tol)?,
                conic.major_radius(),
                conic.minor_radius(),
                tol,
            )?;
            let turned: PlanarCurve = Hyperbola2d::over(turned, -hi, -lo)?.into();
            let shift = -(lo + hi);
            if shift == 0.0 {
                (owned(turned), 0.0)
            } else {
                (owned(Trimmed2d::new(turned, -hi, -lo, tol)?.into()), shift)
            }
        }
        PlanarCurve::Trimmed(t) => {
            let (s, e) = t.domain();
            let (basis, shift) = if t.is_reversed() {
                let (lo, hi) = t.basis().domain();
                let reversed = t.basis().reversed();
                let (basis, shift) = spelled2(&reversed, tol)?;
                let basis = basis.into_owned();
                (Cow::Owned(basis), shift + ((lo + hi) - (s + e)))
            } else {
                spelled2(t.basis(), tol)?
            };
            if let Cow::Borrowed(_) = basis {
                (Cow::Borrowed(curve), 0.0)
            } else if shift == 0.0 {
                (
                    owned(Trimmed2d::new(basis.into_owned(), s, e, tol)?.into()),
                    0.0,
                )
            } else if let Some(moved) = shifted2(&basis, shift, tol)? {
                (owned(Trimmed2d::new(moved, s, e, tol)?.into()), 0.0)
            } else {
                let trimmed = Trimmed2d::new(basis.into_owned(), s + shift, e + shift, tol)?;
                (owned(trimmed.into()), shift)
            }
        }
        PlanarCurve::Offset(o) => match spelled2(o.basis(), tol)? {
            (Cow::Borrowed(_), _) => (Cow::Borrowed(curve), 0.0),
            (basis, shift) => {
                let offset = Offset2d::new(basis.into_owned(), o.distance())?;
                (owned(PlanarCurve::Offset(Box::new(offset))), shift)
            }
        },
        other => (Cow::Borrowed(other), 0.0),
    })
}

/// `frame` with its `y` turned round.
fn mirrored_frame(frame: Frame2, tol: Tolerances) -> OgeomResult<Frame2> {
    Frame2::from_axes(frame.origin(), frame.x(), frame.y().reversed(), tol)
}

/// A spelled chart curve read `by` further on, as [`shifted`] in space.
fn shifted2(curve: &PlanarCurve, by: f64, tol: Tolerances) -> OgeomResult<Option<PlanarCurve>> {
    if by == 0.0 {
        return Ok(Some(curve.clone()));
    }
    Ok(match curve {
        PlanarCurve::Line(l) => {
            let axis = l.axis();
            let (lo, hi) = l.domain();
            let moved = Axis2::new(axis.point_at(by), axis.direction);
            Some(Line2d::over(moved, lo - by, hi - by)?.into())
        }
        PlanarCurve::Circle(c) if !c.is_reversed() => {
            let circle = c.circle();
            let frame = circle.frame();
            let (sin, cos) = by.sin_cos();
            let (x, y) = (frame.x().vector(), frame.y().vector());
            let frame = Frame2::from_axes(
                frame.origin(),
                Direction2::new(x * cos + y * sin, tol)?,
                Direction2::new(y * cos - x * sin, tol)?,
                tol,
            )?;
            Some(Circle2d::new(Circle2::new(frame, circle.radius(), tol)?).into())
        }
        PlanarCurve::BSpline(b) => {
            let knots = b.knots().knots().iter().map(|k| k - by).collect();
            let knots = KnotVector::new(knots, b.knots().degree())?;
            Some(BSpline2d::rational(knots, b.control_points().to_vec())?.into())
        }
        PlanarCurve::Trimmed(t) if !t.is_reversed() => match shifted2(t.basis(), by, tol)? {
            Some(basis) => {
                let (s, e) = t.domain();
                Some(Trimmed2d::new(basis, s - by, e - by, tol)?.into())
            }
            None => None,
        },
        PlanarCurve::Offset(o) => match shifted2(o.basis(), by, tol)? {
            Some(basis) => Some(PlanarCurve::Offset(Box::new(Offset2d::new(
                basis,
                o.distance(),
            )?))),
            None => None,
        },
        _ => None,
    })
}

/// What a step along a cone's ruling, the format's `v`, is along its axis,
/// this kernel's `v`: the cosine of its half angle, for a cone or a trim or
/// an offset of one, which keep its `v`; one for any other surface.
fn ruling_scale(surface: &SurfaceGeometry) -> f64 {
    match surface {
        SurfaceGeometry::Cone(c) => c.cone().half_angle().cos(),
        SurfaceGeometry::Trimmed(t) => ruling_scale(t.basis()),
        SurfaceGeometry::Offset(o) => ruling_scale(o.basis()),
        _ => 1.0,
    }
}

/// A cone's bound `v` along its axis as the format states it, along the
/// ruling: `v` over `along`, the cosine of the half angle.
///
/// Read back, the bound is carried by the same cosine, and the two
/// roundings may land it a float past `v`. A bound within the window an
/// unbounded surface is read over ([`REACH`]) must read back within it,
/// where a float past is a trim off its carrier, and refused: it is
/// written the float nearer zero that does.
fn along_ruling(v: f64, along: f64) -> f64 {
    let mut stated = read_back_by(v, along);
    if v.abs() <= REACH.1 {
        while (stated * along).abs() > REACH.1 {
            stated = if stated > 0.0 {
                stated.next_down()
            } else {
                stated.next_up()
            };
        }
    }
    stated
}

/// The number the reader carries by `along` (a cone's [`ruling_scale`])
/// onto `v` to the bit: of the floats `w` with `w * along == v`, the
/// nearest to `v / along`, or `v / along` where none is within four units
/// of it.
///
/// Divided out and multiplied back, `v` may land a unit off, and a file
/// written, read and written again would then move each pass. With `along`
/// at most one, a step of one unit in `w` moves `w * along` by at most a
/// unit of `v` where the two share a binade, so rounding to the nearest
/// skips no float there and some `w` lands on `v`, within a unit or two
/// of `v / along`. Across a binade there may be none: the number written
/// then reads back as some `v'`, and that same number lands on `v'`, so
/// the next writing finds one and is the last to move.
fn read_back_by(v: f64, along: f64) -> f64 {
    let first = v / along;
    if first * along == v {
        return first;
    }
    let (mut down, mut up) = (first, first);
    for _ in 0..4 {
        (down, up) = (down.next_down(), up.next_up());
        if down * along == v {
            return down;
        }
        if up * along == v {
            return up;
        }
    }
    first
}

/// A chart curve whose `v` runs along a cone's axis, as it reads along the
/// cone's ruling: each point's `v` is the number the reader carries back
/// onto it by `along` ([`read_back_by`]), at the same parameters. A line is
/// the spline of degree one between its ends; a trim follows its basis,
/// either way along it.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) for a
/// chart of another kind, which no curve here states stretched along `v`
/// at the same parameters.
fn along_ruling_chart(
    curve: &PlanarCurve,
    along: f64,
    tol: Tolerances,
) -> OgeomResult<PlanarCurve> {
    let map = |p: Point2| Point2::new(p.x, read_back_by(p.y, along));
    Ok(match curve {
        PlanarCurve::Line(l) => {
            let (a, b) = ogeom_geom::Curve2d::domain(l);
            let knots = KnotVector::new(vec![a, a, b, b], 1)?;
            let ends = vec![map(l.axis().point_at(a)), map(l.axis().point_at(b))];
            BSpline2d::new(knots, ends, tol)?.into()
        }
        PlanarCurve::BSpline(b) => {
            let control = b
                .control_points()
                .iter()
                .map(|w| Weighted::new(map(w.point()), w.weight, tol))
                .collect::<OgeomResult<Vec<_>>>()?;
            BSpline2d::rational(b.knots().clone(), control)?.into()
        }
        PlanarCurve::Trimmed(t) => {
            let (start, end) = ogeom_geom::Curve2d::domain(&**t);
            let basis = along_ruling_chart(t.basis(), along, tol)?;
            let trimmed: PlanarCurve = Trimmed2d::spanning(basis, start, end, tol)?.into();
            if t.is_reversed() {
                trimmed.reversed()
            } else {
                trimmed
            }
        }
        _ => ogeom_bail!(
            Construction,
            "a chart curve of this kind has no image under an uneven stretch"
        ),
    })
}

/// [`ruling_scale`] for a face's surface read from a file stating its cone
/// trims along `trims`: a bare cone's chart runs along its ruling either
/// way, and a trimmed or an offset cone's along the axis in a file that
/// states them so, which is this kernel's `v` already.
fn chart_scale_in(surface: &SurfaceGeometry, trims: Along) -> f64 {
    match (surface, trims) {
        (SurfaceGeometry::Cone(_), _) | (_, Along::Ruling) => ruling_scale(surface),
        _ => 1.0,
    }
}

/// How a surface's chart moves when its generating curve is spelled with a
/// shift: an extrusion's `u` and a revolution's `v` are that curve's
/// parameter, and move with it.
fn chart_shift(surface: &SurfaceGeometry, tol: Tolerances) -> OgeomResult<Vector2> {
    Ok(match surface {
        SurfaceGeometry::Extrusion(e) => Vector2::new(spelled(e.curve(), tol)?.1, 0.0),
        SurfaceGeometry::Revolution(r) => Vector2::new(0.0, spelled(r.curve(), tol)?.1),
        SurfaceGeometry::Trimmed(t) => chart_shift(t.basis(), tol)?,
        SurfaceGeometry::Offset(o) => chart_shift(o.basis(), tol)?,
        _ => Vector2::new(0.0, 0.0),
    })
}

/// Chart curve `id` as written on `surface`, before its spelling: a cone's
/// chart runs along its axis here and along its ruling in the format, and a
/// chart moves with its surface's generating curve ([`chart_shift`]).
fn chart(
    model: &Model,
    id: PCurveId,
    surface: SurfaceId,
    tol: Tolerances,
) -> OgeomResult<Cow<'_, PlanarCurve>> {
    let (Some(geometry), Some(on)) = (
        model.geometry().pcurve(id),
        model.geometry().surface(surface),
    ) else {
        ogeom_bail!(Dangling, "a pcurve or its surface is not in this model");
    };
    let along = ruling_scale(on);
    let mut chart = if along == 1.0 {
        Cow::Borrowed(geometry)
    } else {
        Cow::Owned(along_ruling_chart(geometry, along, tol)?)
    };
    let moved = chart_shift(on, tol)?;
    if moved != Vector2::ZERO {
        chart = Cow::Owned(chart.transformed(&Transform2::translation(moved), tol)?);
    }
    Ok(chart)
}

/// Chart curve `id` on `surface` as its record states it at `parameter`,
/// or `None` where no record does.
fn stated_chart(
    model: &Model,
    id: PCurveId,
    surface: SurfaceId,
    parameter: Parameter,
    tol: Tolerances,
) -> OgeomResult<Option<PlanarCurve>> {
    let chart = chart(model, id, surface, tol)?;
    let (form, own) = spelled2(&chart, tol)?;
    match parameter {
        Parameter::Shifted(shift) => {
            let by = if own == shift { 0.0 } else { own - shift };
            shifted2(&form, by, tol)
        }
        Parameter::Stretched { from, to } => {
            stretched_onto(&form, (from.0 + own, from.1 + own), to, tol)
        }
    }
}

/// The parameter an edge's `charts` on `surface` are written at, both sides
/// of a seam at one, and whether that is over the range `onto` the edge's
/// curve in space is written over.
///
/// A chart over `range` is read with that curve end to end, so it is moved
/// onto `onto` where the two are as long and stretched onto it where they
/// are not. Where no record states it so, it keeps its own range at the
/// edge's `shift`.
fn chart_parameter(
    model: &Model,
    charts: &[PCurveId],
    surface: SurfaceId,
    range: (f64, f64),
    onto: Option<(f64, f64)>,
    shift: f64,
    tol: Tolerances,
) -> OgeomResult<(Parameter, bool)> {
    let own = Parameter::Shifted(shift);
    // An edge with no curve in space has no range to share.
    let Some(onto) = onto else {
        return Ok((own, true));
    };
    // A parameter is an angle on some curves and a length on others, and a
    // length is told apart in the model's unit: the closer of the two
    // thresholds holds for either.
    let apart = tol.parametric().min(tol.parametric_length());
    let same = |a: f64, b: f64| (a - b).abs() <= apart;
    let as_it_stands = own.range(range);
    if same(as_it_stands.0, onto.0) && same(as_it_stands.1, onto.1) {
        return Ok((own, true));
    }
    let (length, wanted) = (range.1 - range.0, onto.1 - onto.0);
    let parameter = if same(length, wanted) {
        Parameter::Shifted(onto.0 - range.0)
    } else if length > 0.0 && wanted > 0.0 {
        Parameter::Stretched {
            from: range,
            to: onto,
        }
    } else {
        return Ok((own, false));
    };
    // A chart no record states so, or whose stretch does not build (knots
    // a hair apart that meet once moved far from zero), keeps its own
    // range. Building it there again reports anything else wrong with it.
    for id in charts {
        if !matches!(
            stated_chart(model, *id, surface, parameter, tol),
            Ok(Some(_))
        ) {
            return Ok((own, false));
        }
    }
    Ok((parameter, true))
}

/// A spelled chart curve with its range `from` stretched evenly onto `to`:
/// the same points in the same order, where a record states that exactly. A
/// spline's knots stretch. A line's parameter is its length, so the stretch
/// of it over `from` is the spline of degree one between its ends. A trim or
/// an offset follows its basis. A conic's parameter does not stretch, and
/// gives `None`.
fn stretched_onto(
    curve: &PlanarCurve,
    from: (f64, f64),
    to: (f64, f64),
    tol: Tolerances,
) -> OgeomResult<Option<PlanarCurve>> {
    // The ends land on the ends to the digit, whatever the rounding between.
    let onto = |u: f64| {
        if u == from.0 {
            to.0
        } else if u == from.1 {
            to.1
        } else {
            (u - from.0).mul_add((to.1 - to.0) / (from.1 - from.0), to.0)
        }
    };
    Ok(match curve {
        PlanarCurve::Line(l) => {
            let ends = vec![l.point_at(from.0, tol)?, l.point_at(from.1, tol)?];
            let knots = KnotVector::new(vec![to.0, to.0, to.1, to.1], 1)?;
            Some(BSpline2d::new(knots, ends, tol)?.into())
        }
        PlanarCurve::BSpline(b) => {
            let knots = b.knots().knots().iter().map(|k| onto(*k)).collect();
            let knots = KnotVector::new(knots, b.knots().degree())?;
            Some(BSpline2d::rational(knots, b.control_points().to_vec())?.into())
        }
        PlanarCurve::Trimmed(t) if !t.is_reversed() => {
            match stretched_onto(t.basis(), from, to, tol)? {
                // The stretch of a line covers `from` alone, all of the trim
                // the edge runs over, and needs no trimming.
                Some(basis) if is_line(t.basis()) => Some(basis),
                Some(basis) => {
                    let (s, e) = t.domain();
                    Some(Trimmed2d::new(basis, onto(s), onto(e), tol)?.into())
                }
                None => None,
            }
        }
        PlanarCurve::Offset(o) => match stretched_onto(o.basis(), from, to, tol)? {
            Some(basis) => Some(PlanarCurve::Offset(Box::new(Offset2d::new(
                basis,
                o.distance(),
            )?))),
            None => None,
        },
        _ => None,
    })
}

/// Whether a chart curve is a line under its trims and offsets.
fn is_line(curve: &PlanarCurve) -> bool {
    match curve {
        PlanarCurve::Line(_) => true,
        PlanarCurve::Trimmed(t) => is_line(t.basis()),
        PlanarCurve::Offset(o) => is_line(o.basis()),
        _ => false,
    }
}

/// The shift an edge's parameter is written at: zero, unless one of its
/// curves is spelled only at a shift, and then that one's. Every other
/// curve of the edge must then shift with it ([`shifted`]).
fn edge_shift(model: &Model, data: &EdgeData, tol: Tolerances) -> OgeomResult<f64> {
    for representation in &data.representations {
        let own = |id: PCurveId, surface: SurfaceId| -> OgeomResult<f64> {
            let chart = chart(model, id, surface, tol)?;
            Ok(spelled2(&chart, tol)?.1)
        };
        let shifts = match representation {
            EdgeRepr::Curve3d { curve, .. } => {
                let Some(geometry) = model.geometry().curve(*curve) else {
                    ogeom_bail!(Dangling, "a curve is not in this model");
                };
                [spelled(geometry, tol)?.1, 0.0]
            }
            EdgeRepr::PCurve { curve, surface, .. } => [own(*curve, *surface)?, 0.0],
            EdgeRepr::Seam {
                forward,
                reversed,
                surface,
                ..
            } => [own(*forward, *surface)?, own(*reversed, *surface)?],
            _ => continue,
        };
        if let Some(shift) = shifts.into_iter().find(|s| *s != 0.0) {
            return Ok(shift);
        }
    }
    Ok(0.0)
}

// --- reading -----------------------------------------------------------------

mod agree;
mod detect;
#[cfg(test)]
mod tests;

/// Read a shape from interchange text, into a model of its own.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if the
/// text is not this format, or carries a record this does not read, which
/// it says by number rather than by shrugging.
pub fn read(text: &str, tol: Tolerances) -> OgeomResult<(Model, Shape)> {
    let (model, shape, _) = read_numbered(text, tol)?;
    Ok((model, shape))
}

/// A shape's edges and faces in the order the file numbers them.
///
/// An application that names subshapes by number (the fifth edge, the
/// second face) counts them the way the file is written: depth first from
/// the file's own shape, each record's references in the order written,
/// every edge or face counted the first time it is met at a placement.
/// Faces come out in that order from exploring the shape read too, but
/// edges need not: the file keeps a wire's edges as a set, in whatever
/// order its writer met them, and the wire read is walked end to end.
#[derive(Debug, Clone, Default)]
pub struct Numbering {
    /// The edges, first numbered first.
    pub edges: Vec<Shape>,
    /// The faces, first numbered first.
    pub faces: Vec<Shape>,
}

/// What the window and the charts of a trimmed or an offset cone run along
/// in a file.
///
/// A file does not say which, and the two read as different surfaces: a
/// window stated along the axis and read along the ruling is shorter by the
/// cosine of the cone's half angle, its charts with it.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
#[non_exhaustive]
pub enum ConeTrims {
    /// The cone's ruling: what the format states, and what [`write()`] writes.
    #[default]
    Ruling,
    /// The cone's axis: what a file written by this crate from 0.11.3 to
    /// 0.27.0 states.
    Axis,
    /// Whichever of the two the file's own geometry fits, told from its
    /// edges ([`read_reporting_cone_trims`]), and refused by name where
    /// the geometry does not tell.
    Detect,
}

/// How a read took the window and the charts of the file's trimmed and
/// offset cones ([`read_reporting_cone_trims`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub struct ConeTrimsRead {
    /// What they were read along: [`ConeTrims::Ruling`] or
    /// [`ConeTrims::Axis`], never [`ConeTrims::Detect`]. Stored and passed
    /// to [`read_with_cone_trims`] again, it reads the same file the same
    /// way without deciding again.
    pub along: ConeTrims,
    /// Whether the shape read has a face on a trimmed or an offset cone.
    pub cones: bool,
    /// What settled [`along`](Self::along).
    pub by: ConeTrimsBy,
}

/// What settled the way a file's cone trims were read.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum ConeTrimsBy {
    /// The caller named it.
    Caller,
    /// Nothing in the file asked: it has no trimmed or offset cone, or the
    /// two ways read the same within the tolerance read at (a half angle so
    /// small, or charts so near the reference circle, that the cosine moves
    /// nothing). Read as the format states it, along the ruling.
    Format,
    /// The file's edges: on a trimmed or an offset cone, an edge's curve in
    /// space stays within its tolerance of its chart curve lifted one way
    /// over its whole range, and leaves it the other way, and no edge
    /// says otherwise.
    Edges,
}

/// Which of the two ways the reader carries a cone's trims.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
enum Along {
    #[default]
    Ruling,
    Axis,
}

impl Along {
    const fn named(self) -> ConeTrims {
        match self {
            Self::Ruling => ConeTrims::Ruling,
            Self::Axis => ConeTrims::Axis,
        }
    }
}

/// [`read`], with the edges and faces as the file numbers them.
///
/// # Errors
///
/// As [`read`].
pub fn read_numbered(text: &str, tol: Tolerances) -> OgeomResult<(Model, Shape, Numbering)> {
    read_along(text, tol, Along::Ruling)
}

/// [`read_numbered`], a trimmed or an offset cone's window and charts read
/// as running along `trims`: [`ConeTrims::Axis`] for a file written by this
/// crate from 0.11.3 to 0.27.0, which reads then as the shape that was
/// written; [`ConeTrims::Detect`] for a file that may be either.
///
/// # Errors
///
/// As [`read`], and for [`ConeTrims::Detect`] as
/// [`read_reporting_cone_trims`].
pub fn read_with_cone_trims(
    text: &str,
    tol: Tolerances,
    trims: ConeTrims,
) -> OgeomResult<(Model, Shape, Numbering)> {
    match trims {
        ConeTrims::Ruling => read_along(text, tol, Along::Ruling),
        ConeTrims::Axis => read_along(text, tol, Along::Axis),
        ConeTrims::Detect => {
            let (model, shape, numbering, _) = detect::read_detecting(text, tol)?;
            Ok((model, shape, numbering))
        }
    }
}

/// [`read_with_cone_trims`], saying how the file's cone trims were read.
///
/// With [`ConeTrims::Detect`] the file's geometry decides: an edge on a
/// trimmed or an offset cone states a curve in space and a chart curve,
/// and read the right way the chart curve, lifted through the surface,
/// stays on the curve within the edge's tolerance over its whole range,
/// shown by a bound over the range rather than at samples. The file is
/// read the way every such edge that tells fits; one writer wrote it, so
/// one way serves the whole file. Where the two ways read every point the
/// file states within the tolerance read at, or the file has no such cone, there is nothing to decide, and it is read as the format
/// states. The report says which way was read and why, for a caller to
/// store and read the file by again. What is told is how the file states
/// its cones: one written by the format, read by 0.27.0 or before and
/// saved unchanged still states them along the generator, and reads as it
/// was first written, not as that version showed it.
///
/// # Errors
///
/// As [`read`]. With [`ConeTrims::Detect`], also
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction),
/// by name, where the two ways read apart and the geometry does not tell:
/// an edge's curve is shown to leave its chart curve both ways, by more
/// than twice its tolerance, edges leave it one way each, or no edge that
/// leaves one way is shown to fit the other (a face whose edges state no
/// curve in space, a natural face on a trimmed cone, a tolerance wide
/// enough that both fit). [`ConeTrims::Ruling`] or [`ConeTrims::Axis`] still reads
/// such a file, as the caller says.
pub fn read_reporting_cone_trims(
    text: &str,
    tol: Tolerances,
    trims: ConeTrims,
) -> OgeomResult<(Model, Shape, Numbering, ConeTrimsRead)> {
    let along = match trims {
        ConeTrims::Ruling => Along::Ruling,
        ConeTrims::Axis => Along::Axis,
        ConeTrims::Detect => return detect::read_detecting(text, tol),
    };
    let (model, shape, numbering) = read_along(text, tol, along)?;
    let cones = detect::holds_cones(&model, &shape)?;
    Ok((
        model,
        shape,
        numbering,
        ConeTrimsRead {
            along: trims,
            cones,
            by: ConeTrimsBy::Caller,
        },
    ))
}

/// [`read_numbered`], a trimmed or an offset cone's trims read `along`.
fn read_along(text: &str, tol: Tolerances, trims: Along) -> OgeomResult<(Model, Shape, Numbering)> {
    // A file written for the drawing tool opens with the content-type line;
    // one written straight from a shape (what project archives hold) opens
    // with the version line, often after a blank one.
    let mut lines = text.lines().skip_while(|line| line.trim().is_empty());
    let Some(first) = lines.next() else {
        ogeom_bail!(Construction, "the file is empty");
    };
    let first = first.trim();
    if first != CONTENT_TYPE && !first.starts_with(VERSION_FAMILY) {
        ogeom_bail!(
            Construction,
            "this is not the interchange format: it opens with `{first}`"
        );
    }
    // The version line is whatever the writer put there; every version this
    // reads differs only in sections this skips.
    let rest: String = lines.collect::<Vec<_>>().join("\n");
    let Some(at) = rest.find("Locations") else {
        ogeom_bail!(Construction, "the file has no placement table");
    };
    let mut cursor = Cursor::new(&rest[at..]);
    cursor.cone_trims = trims;
    let mut model = Model::new();
    let mut built = Built {
        cone_trims: trims,
        ..Built::default()
    };

    cursor.expect("Locations")?;
    let count = cursor.count()?;
    let slack = placement_slack(tol);
    for _ in 0..count {
        let kind = cursor.count()?;
        match kind {
            1 => {
                let mut rows = [[0.0_f64; 3]; 3];
                let mut translation = [0.0_f64; 3];
                for (row, offset) in rows.iter_mut().zip(&mut translation) {
                    for cell in row.iter_mut() {
                        *cell = cursor.number()?;
                    }
                    *offset = cursor.number()?;
                }
                let stated = transform_of(rows, translation, tol)?;
                let transform = rounded(stated, slack)?;
                // One datum per placement that moves anything, so two
                // shapes placed by it are at the same place structurally;
                // one that moves nothing is left out of every chain.
                built
                    .chains
                    .push(if transform.kind() == TransformKind::Identity {
                        Location::identity()
                    } else {
                        Location::of(model.add_datum(transform))
                    });
                built.locations.push(transform);
                built.stated.push(stated);
            }
            2 => {
                // A composition of placements already read, each raised to a
                // power, ending at a zero. Each factor applies after the ones
                // listed before it: the first is the innermost. The chain
                // keeps the factors, as the file does, so placements built
                // from the same factors are the same placement.
                //
                // A placement named again beside itself is one factor at
                // the sum of the powers, which is the same placement and
                // is taken so: raised to a power and straight back, it is
                // multiplied out not at all, where the two products would
                // leave what rounding the power cost them.
                let mut factors: Vec<(usize, i64)> = Vec::new();
                loop {
                    let index = cursor.count()?;
                    if index == 0 {
                        break;
                    }
                    let power: i64 = cursor.integer()?;
                    if index > built.stated.len() {
                        ogeom_bail!(
                            Construction,
                            "a composed placement names placement {index}, which is not above it"
                        );
                    }
                    let joined = match factors.last() {
                        Some(&(last, held)) if last == index => held.checked_add(power),
                        _ => None,
                    };
                    match joined {
                        Some(0) => {
                            factors.pop();
                        }
                        Some(sum) => {
                            if let Some(last) = factors.last_mut() {
                                last.1 = sum;
                            }
                        }
                        None if power != 0 => factors.push((index, power)),
                        None => {}
                    }
                }
                let mut composed = Transform::IDENTITY;
                let mut chain = Some(Location::identity());
                for (index, power) in factors {
                    let (Some(base), Some(factor)) = (
                        built.stated.get(index - 1).copied(),
                        built.chains.get(index - 1).cloned(),
                    ) else {
                        ogeom_bail!(
                            Construction,
                            "a composed placement names placement {index}, which is not above it"
                        );
                    };
                    let (step, factor) = if power < 0 {
                        (base.inverse()?, factor.inverted())
                    } else {
                        (base, factor)
                    };
                    let times = power.unsigned_abs();
                    if times > MAX_POWER {
                        ogeom_bail!(
                            Construction,
                            "a composed placement raises placement {index} to the power \
                             {power}, past the {MAX_POWER} a placement is raised to"
                        );
                    }
                    composed = after(raised(step, times, slack)?, composed, slack)?;
                    chain = chain
                        .zip(chained(&factor, times))
                        .map(|(chain, run)| run.then(&chain))
                        .filter(|chain| chain.depth() <= CHAIN_DEPTH);
                }
                // The scale is that of the factors as the file writes
                // them, multiplied out, and judged once ([`rounded`]):
                // factors each a rounding from no scale may compose to a
                // scaling, and scalings to none. The chain is made of
                // the factors as read, each already judged alone; where
                // its scale is not the product's, the placement is a
                // datum of its own, at the product's. A chain that scales
                // stands for a product that does, the two a rounding
                // apart; one that does not is at no scale to the digit,
                // or it is not the product. So is a placement whose
                // chain runs past [`CHAIN_DEPTH`] a datum of its own, and
                // one whose chain does not make the same motion: a
                // factor too near the identity to have a datum is left
                // out of the chain, and raised to a power it can turn.
                let transform = rounded(composed, slack)?;
                let mut kept = None;
                if let Some(chain) = chain {
                    let held = chain.composed(model.datums())?;
                    let (is, held_at) = (transform.scale_factor(), held.scale_factor());
                    let same_scale = held_at == is
                        || (scales(&transform)
                            && scales(&held)
                            && (held_at - is).abs() <= ROUNDED_UNIT * is.abs());
                    if same_scale && same_motion(&held, &transform, tol) {
                        kept = Some((chain, held));
                    }
                }
                let (chain, placed) = match kept {
                    Some(kept) => kept,
                    None if transform.kind() == TransformKind::Identity => {
                        (Location::identity(), transform)
                    }
                    None => (Location::of(model.add_datum(transform)), transform),
                };
                built.locations.push(placed);
                built.stated.push(composed);
                built.chains.push(chain);
            }
            other => ogeom_bail!(
                Construction,
                "placement record {other} is not one this reads"
            ),
        }
    }

    cursor.expect("Curve2ds")?;
    let count = cursor.count()?;
    for _ in 0..count {
        let (curve, periodic) = cursor.pcurve(tol)?;
        if periodic {
            built
                .periodic_charts
                .insert(built.pcurves.len(), curve.domain());
        }
        built.pcurves.push(model.geometry_mut().add_pcurve(curve));
    }

    cursor.expect("Curves")?;
    let count = cursor.count()?;
    for _ in 0..count {
        let (curve, periodic) = cursor.curve(tol)?;
        if periodic {
            built
                .periodic_curves
                .insert(built.curves.len(), curve.domain());
        }
        built.curves.push(model.geometry_mut().add_curve(curve));
    }

    // The cached-mesh sections, counted so they can be stepped over.
    cursor.expect("Polygon3D")?;
    let count = cursor.count()?;
    for _ in 0..count {
        cursor.skip_polygon3d()?;
    }
    cursor.expect("PolygonOnTriangulations")?;
    let count = cursor.count()?;
    for _ in 0..count {
        cursor.skip_polygon_on_triangulation()?;
    }

    cursor.expect("Surfaces")?;
    let count = cursor.count()?;
    for _ in 0..count {
        let surface = cursor.surface(tol)?;
        built
            .surfaces
            .push(model.geometry_mut().add_surface(surface));
    }

    cursor.expect("Triangulations")?;
    let count = cursor.count()?;
    for _ in 0..count {
        cursor.skip_triangulation()?;
    }

    cursor.expect("TShapes")?;
    let total = cursor.count()?;
    // Records are read in file order and numbered backwards, so the record
    // just read is number `total - written`, and every child it names has
    // already been built.
    let mut shapes: Vec<Shape> = Vec::with_capacity(cursor.room(total));
    for _ in 0..total {
        let shape = cursor.record(&mut model, &mut built, &shapes, total, tol)?;
        shapes.push(shape);
    }
    // The faces have given every edge its charts: whether those agree with
    // the edge's curve can be measured here, and not before.
    for edge in &shapes {
        let Some(data) = model.node(edge).and_then(|n| n.data().as_edge()) else {
            continue;
        };
        let agrees = agree_on_parameter(&model, data, built.claimed.contains(&edge.node()), tol);
        if let Some(NodeData::Edge(data)) = model.node_mut(edge).map(TShape::data_mut) {
            data.assert_same_parameter(agrees);
        }
    }
    // The last reference is the file's own shape: how the whole model is
    // oriented and placed.
    let (orientation, number, location) = cursor.reference()?;
    let Some(root) = pick(&shapes, number, total) else {
        ogeom_bail!(
            Construction,
            "the file's own shape is numbered {number}, which is not there"
        );
    };
    let sense = built.sense(&root, orientation);
    let root = placed(root, &built, location)?.composed(sense);
    let numbering = numbered(&model, &built, &shapes, (number, location))?;
    Ok((model, root, numbering))
}

/// How far an unbounded conic runs when it is read.
///
/// The format's parabola and hyperbola records carry a focus and a frame and
/// no parameter window; the window is the *edge's* business, and every edge
/// states its own range. So the curve is built over a window wide enough for
/// any edge a file of ordinary size could hold, and the edge trims it.
/// A line's record is the same. Where a trimmed record states a window
/// around one, the window is the file's own word on how far the curve
/// runs, and the curve is built to reach at least that far ([`reaching`]).
const OPEN_EXTENT: f64 = 1e6;

/// The window an unbounded curve is built over beneath a trimmed record
/// that keeps `[lo, hi]` of it: the usual one, widened to the trim's.
///
/// The widening only ever answers the file: it reaches no further than
/// the trim the file states, nor past the window an unbounded surface is
/// read over ([`REACH`]), so a trim beyond that, like one that leaves a
/// spline's knots, is still refused.
fn reaching(lo: f64, hi: f64) -> (f64, f64) {
    (
        lo.max(REACH.0).min(-OPEN_EXTENT),
        hi.min(REACH.1).max(OPEN_EXTENT),
    )
}

/// The bounds trimmed records state over what they trim, one direction's
/// lower then upper; the format's infinity where none states one.
type Stated = (f64, f64);

/// No bound stated either way.
const UNSTATED: Stated = (-INFINITE, INFINITE);

/// The bounds stated over a trimmed record's basis: the record's `own`,
/// and where it states none, those stated `above` it.
fn stated_under(own: Stated, above: Stated) -> Stated {
    let or = |own: f64, above: f64| if own.abs() == INFINITE { above } else { own };
    (or(own.0, above.0), or(own.1, above.1))
}

/// The `window` an unbounded carrier is read over, an end one float
/// further out where a trim above it states a bound on that very number.
///
/// A trimmed record's end at its carrier's own end is how an end left open
/// is held, and it is written back as the format's infinity
/// ([`open_end`]). A bound the file states is a bound wherever it falls,
/// so the carrier is read clear of it and the two never meet.
fn clear_of(window: (f64, f64), stated: Stated) -> (f64, f64) {
    (
        if window.0 == stated.0 {
            window.0.next_down()
        } else {
            window.0
        },
        if window.1 == stated.1 {
            window.1.next_up()
        } else {
            window.1
        },
    )
}

/// Whether `end` is where an unbounded carrier is read to on `window`'s
/// side: `window` itself, or the float past it ([`clear_of`]).
fn read_to(end: f64, window: f64) -> bool {
    let past = if window < 0.0 {
        window.next_down()
    } else {
        window.next_up()
    };
    end == window || end == past
}

/// The window an unbounded surface is read over, in each open direction.
///
/// An unbounded carrier needs a window to live in; the format gives none,
/// so one wide enough for anything the file can hold is used, and the
/// face's own trim is what bounds it in practice.
const REACH: (f64, f64) = (-1e9, 1e9);

/// What the format writes for a bound that is none.
///
/// A surface trimmed in one direction only is still written with four
/// bounds, the untrimmed direction's being the writing kernel's own
/// infinity, `2e100`. That is no window at all, so it is read as the
/// carrier's own (see [`open_end`]).
const INFINITE: f64 = 2e100;

/// How deep trim and offset records may nest, curves and surfaces alike.
const MAX_NESTING: usize = 32;

/// The depth of the record a trim or an offset at `depth` is built on,
/// refused past [`MAX_NESTING`]: the count the reader keeps
/// ([`Cursor::nested`]) and the writer with it, a sweep's curve counted
/// from its surface's, so nothing is written that would not be read.
fn deeper(depth: usize) -> OgeomResult<usize> {
    if depth >= MAX_NESTING {
        ogeom_bail!(
            Construction,
            "trims and offsets nested more than {MAX_NESTING} deep"
        );
    }
    Ok(depth + 1)
}

/// A trimmed record's bound `bound` against its carrier's end `end` in
/// the same direction, `open` being that end's sign and size where the
/// carrier is read unbounded.
///
/// A bound at the format's infinity over a carrier read unbounded there
/// says the direction is not trimmed, and is read as the carrier's own end.
/// Every other bound is kept as written, so a finite trim past a carrier's
/// domain, or an infinite one over a bounded carrier, is still refused
/// where the carrier holds its trims to its domain (not in a periodic
/// direction, which holds none).
///
/// `runs_on` says the carrier is of a kind that has no end there
/// ([`open_ends`], [`runs_on`]): a spline whose knots happen to stop at the
/// window an unbounded carrier is read over is bounded all the same.
fn open_end(bound: f64, end: f64, open: f64, runs_on: bool) -> f64 {
    // A carrier read unbounded ends at the window it was read over, or a
    // float past it ([`clear_of`]).
    let unbounded = runs_on && read_to(end, open);
    if bound.abs() == INFINITE && bound.signum() == open.signum() && unbounded {
        end
    } else {
        bound
    }
}

/// How far out a surface's open ends are read, in `u` then in `v`: the
/// window of an unbounded surface ([`REACH`]), but along the curve a sweep
/// is built on, an extrusion's `u` and a revolution's `v`, that curve's
/// ([`curve_window`]), through any trim or offset of the sweep.
fn open_windows(surface: &SurfaceGeometry) -> (f64, f64) {
    match surface {
        SurfaceGeometry::Extrusion(e) => (curve_window(e.curve()), REACH.1),
        SurfaceGeometry::Revolution(r) => (REACH.1, curve_window(r.curve())),
        SurfaceGeometry::Trimmed(t) => open_windows(t.basis()),
        SurfaceGeometry::Offset(o) => open_windows(o.basis()),
        _ => (REACH.1, REACH.1),
    }
}

/// How far out the open ends of a sweep's curve are read: the window of a
/// bare curve record ([`OPEN_EXTENT`]), or beneath a trim left open the
/// one its basis is read to ([`reaching`]).
fn curve_window(curve: &Curve) -> f64 {
    match curve {
        Curve::Trimmed(_) => REACH.1,
        Curve::Offset(o) => curve_window(o.basis()),
        _ => OPEN_EXTENT,
    }
}

/// Which ends of a curve the format leaves open, the lower then the
/// upper: both of a line, a parabola, a hyperbola or an offset of one.
///
/// A trimmed curve is open where its bound is the end its basis was read
/// to beneath a bound at the format's infinity ([`reaching`]), which is
/// how it is written ([`write_curve`]) and so how it reads back. Any other
/// trim states an end: its basis is read to another, a float clear of the
/// bound where that falls on the window itself ([`clear_of`]).
fn runs_on(curve: &Curve) -> (bool, bool) {
    match curve {
        Curve::Line(_) | Curve::Parabola(_) | Curve::Hyperbola(_) => (true, true),
        Curve::Offset(o) => runs_on(o.basis()),
        Curve::Trimmed(t) if !t.is_reversed() => {
            let ((lo, hi), (a, b)) = (t.domain(), t.basis().domain());
            let open = runs_on(t.basis());
            (
                open.0 && lo == a && read_to(a, REACH.0),
                open.1 && hi == b && read_to(b, REACH.1),
            )
        }
        _ => (false, false),
    }
}

/// A chart line, or a trim of one, running past `window`, held to it;
/// `None` where it already is, or is no line.
fn held_to(
    curve: &PlanarCurve,
    window: (f64, f64),
    tol: Tolerances,
) -> OgeomResult<Option<PlanarCurve>> {
    let within = |(lo, hi): (f64, f64)| (lo.max(window.0), hi.min(window.1));
    Ok(match curve {
        PlanarCurve::Line(l) => {
            let domain = ogeom_geom::Curve2d::domain(l);
            let (lo, hi) = within(domain);
            // The window holds the one a bare line is read over, and so
            // some of any line read.
            if (lo, hi) == domain {
                None
            } else {
                Some(Line2d::over(l.axis(), lo, hi)?.into())
            }
        }
        PlanarCurve::Trimmed(t) if !t.is_reversed() => {
            let stated = ogeom_geom::Curve2d::domain(&**t);
            let (lo, hi) = within(stated);
            // Beneath a trim a line serves no further than the trim, or
            // than a bare one is read to: read a float clear of a bound
            // stated there ([`clear_of`]), it is held back to it.
            let window = (
                window.0.max(stated.0.min(-OPEN_EXTENT)),
                window.1.min(stated.1.max(OPEN_EXTENT)),
            );
            match held_to(t.basis(), window, tol)? {
                // A trim clear of the window, which its edge then leaves,
                // is left as stated. What is left of one within it is kept
                // however narrow: an edge's range may be, and the stretch
                // of the trim it runs is then as narrow.
                Some(basis) if lo < hi => Some(Trimmed2d::spanning(basis, lo, hi, tol)?.into()),
                _ => None,
            }
        }
        _ => None,
    })
}

/// A chart curve's [`runs_on`].
fn chart_runs_on(curve: &PlanarCurve) -> (bool, bool) {
    match curve {
        PlanarCurve::Line(_) | PlanarCurve::Hyperbola(_) => (true, true),
        PlanarCurve::Offset(o) => chart_runs_on(o.basis()),
        PlanarCurve::Trimmed(t) if !t.is_reversed() => {
            let (lo, hi) = ogeom_geom::Curve2d::domain(&**t);
            let (a, b) = ogeom_geom::Curve2d::domain(t.basis());
            let open = chart_runs_on(t.basis());
            (
                open.0 && lo == a && read_to(a, REACH.0),
                open.1 && hi == b && read_to(b, REACH.1),
            )
        }
        _ => (false, false),
    }
}

/// Which ends of a surface's domain the format leaves open, `u`'s lower and
/// upper then `v`'s: a plane's four, a cylinder's and a cone's along the
/// axis, a sweep's along its direction and where its curve [`runs_on`].
///
/// A trimmed surface is open where its bound is its basis's open end, which
/// is how it is written ([`write_surface`]) and so how it reads back.
fn open_ends(surface: &SurfaceGeometry) -> ((bool, bool), (bool, bool)) {
    const BOTH: (bool, bool) = (true, true);
    const NEITHER: (bool, bool) = (false, false);
    match surface {
        SurfaceGeometry::Plane(_) => (BOTH, BOTH),
        SurfaceGeometry::Cylinder(_) | SurfaceGeometry::Cone(_) => (NEITHER, BOTH),
        SurfaceGeometry::Extrusion(e) => (runs_on(e.curve()), BOTH),
        SurfaceGeometry::Revolution(r) => (NEITHER, runs_on(r.curve())),
        SurfaceGeometry::Trimmed(t) => {
            let ((u0, u1), (v0, v1)) = t.domain();
            let ((ua, ub), (va, vb)) = t.basis().domain();
            let (u, v) = open_ends(t.basis());
            (
                (u.0 && u0 == ua, u.1 && u1 == ub),
                (v.0 && v0 == va, v.1 && v1 == vb),
            )
        }
        SurfaceGeometry::Offset(o) => open_ends(o.basis()),
        SurfaceGeometry::Sphere(_) | SurfaceGeometry::Torus(_) | SurfaceGeometry::BSpline(_) => {
            (NEITHER, NEITHER)
        }
    }
}

/// Which bounds of a trimmed surface are written as the format's infinity,
/// `u`'s lower and upper then `v`'s: each one at an end its basis is read
/// open to ([`open_ends`], [`open_windows`]), which is what a bound at the
/// format's infinity reads back as ([`open_end`]).
fn left_open(trimmed: &TrimmedSurface) -> ((bool, bool), (bool, bool)) {
    let ((u0, u1), (v0, v1)) = trimmed.domain();
    let ((ua, ub), (va, vb)) = trimmed.basis().domain();
    let (u_open, v_open) = open_ends(trimmed.basis());
    let (u_far, v_far) = open_windows(trimmed.basis());
    (
        (
            u_open.0 && u0 == ua && read_to(ua, -u_far),
            u_open.1 && u1 == ub && read_to(ub, u_far),
        ),
        (
            v_open.0 && v0 == va && read_to(va, -v_far),
            v_open.1 && v1 == vb && read_to(vb, v_far),
        ),
    )
}

/// Every bound the trims of a surface, and of the curve a sweep is built
/// on, are written with, in the order written, as whether it is the
/// format's infinity ([`left_open`], [`runs_on`]).
///
/// A placement that scales carries a window read open to other numbers,
/// which are no open end: the bounds left open before and after it tell
/// whether the surface placed is still the one the file states.
fn open_bounds(surface: &SurfaceGeometry) -> Vec<bool> {
    fn of_curve(curve: &Curve, open: &mut Vec<bool>) {
        match curve {
            Curve::Trimmed(t) => {
                let (lo, hi) = runs_on(curve);
                open.extend([lo, hi]);
                of_curve(t.basis(), open);
            }
            Curve::Offset(o) => of_curve(o.basis(), open),
            _ => {}
        }
    }
    fn of_surface(surface: &SurfaceGeometry, open: &mut Vec<bool>) {
        match surface {
            SurfaceGeometry::Trimmed(t) => {
                let (u, v) = left_open(t);
                open.extend([u.0, u.1, v.0, v.1]);
                of_surface(t.basis(), open);
            }
            SurfaceGeometry::Offset(o) => of_surface(o.basis(), open),
            SurfaceGeometry::Extrusion(e) => of_curve(e.curve(), open),
            SurfaceGeometry::Revolution(r) => of_curve(r.curve(), open),
            _ => {}
        }
    }
    let mut open = Vec::new();
    of_surface(surface, &mut open);
    open
}

/// A spline record's knots as it writes them: each distinct value with its
/// multiplicity, and whether the record calls the spline periodic.
///
/// A periodic record states one period and no more: its poles are a ring,
/// its last knot closes the period at the multiplicity of its first, and
/// the multiplicities of all the knots but the last sum to the number of
/// poles. Its basis runs on past both ends, the knots repeating a period
/// further on and the poles round the ring, so it is a different spelling
/// from the clamped one the multiplicities would otherwise be read as.
#[derive(Debug)]
struct SplineKnots {
    degree: usize,
    distinct: Vec<(f64, usize)>,
    periodic: bool,
}

impl SplineKnots {
    /// The knots as one flat vector, each repeated its multiplicity.
    fn flat(&self) -> OgeomResult<KnotVector> {
        let mut flat = Vec::new();
        for &(value, multiplicity) in &self.distinct {
            flat.extend(std::iter::repeat_n(value, multiplicity));
        }
        KnotVector::new(flat, self.degree)
    }

    /// The period a periodic record states: its first and last knots, the
    /// first's multiplicity, and one period's knots, the closing one left
    /// out. Refused unless the record closes a period as the format
    /// requires.
    fn period(&self) -> OgeomResult<(f64, f64, usize, Vec<f64>)> {
        let degree = self.degree;
        let (Some(&(lo, first)), Some(&(hi, last))) = (self.distinct.first(), self.distinct.last())
        else {
            ogeom_bail!(Construction, "a periodic spline with no knots");
        };
        let period = hi - lo;
        if self.distinct.len() < 2
            || first != last
            || first == 0
            || first > degree
            || !lo.is_finite()
            || !hi.is_finite()
            || !period.is_finite()
            || period <= 0.0
        {
            ogeom_bail!(
                Construction,
                "a periodic spline's knots must close a period, its last \
                 knot at its first's multiplicity, no more than the degree"
            );
        }
        if self.distinct.windows(2).any(|pair| pair[0].0 >= pair[1].0) {
            ogeom_bail!(
                Construction,
                "a periodic spline's knots must increase from each to the next"
            );
        }
        let mut base = Vec::new();
        for &(value, multiplicity) in &self.distinct[..self.distinct.len() - 1] {
            base.extend(std::iter::repeat_n(value, multiplicity));
        }
        Ok((lo, hi, first, base))
    }

    /// The knot vector and the poles along it of the spline the record
    /// states, over the period it states.
    ///
    /// A record that is not periodic is read as written. A periodic one is
    /// unrolled by as many knots past each end as its basis reaches, its
    /// ring of poles continued round, which is the same spline exactly, and
    /// then clamped at the period's ends by knot insertion, which moves
    /// nothing: what comes back is a clamped spline over `[first, last]`
    /// that agrees with the record at every parameter of that period.
    ///
    /// The knots past an end are never laid as numbers beside the period's
    /// own: a step between two knots may be lost beside a period far wider,
    /// and a knot a period on would round onto the end or onto its
    /// neighbour. Each end is clamped from how far every knot stands from
    /// that end, which the record's own knots give without that loss, and
    /// by what the end lacks as the record counts it.
    fn unrolled<P: Blend>(&self, mut poles: Vec<P>) -> OgeomResult<(KnotVector, Vec<P>)> {
        if !self.periodic {
            return Ok((self.flat()?, poles));
        }
        let degree = self.degree;
        let (lo, hi, first, base) = self.period()?;
        let period = hi - lo;
        let ring = base.len();
        if poles.len() != ring {
            ogeom_bail!(
                Dimension,
                "a periodic spline's knots describe {ring} poles, got {}",
                poles.len()
            );
        }
        // How far the basis over the period reaches past each end: at least
        // one knot, the first's multiplicity being at most the degree.
        let reach = degree + 1 - first;
        // The knots run on without end, knot `j` being the period's own
        // knot `j mod ring` moved `j div ring` periods on; the period's
        // start is knot 0 and its end knot `ring`. How far knot `j` stands
        // from the start is a sum of two lengths of one sign, each read off
        // the record: no step is lost in it beside a period far wider.
        let turn = i64::try_from(ring).map_err(|_| {
            ogeom_core::OgeomError::Construction("a periodic spline of too many poles".into())
        })?;
        let from_start = |j: i64| {
            let own = base[usize::try_from(j.rem_euclid(turn)).unwrap_or(0)];
            let turns = j.div_euclid(turn);
            #[allow(clippy::cast_precision_loss)]
            if turns >= 0 {
                (own - lo) + turns as f64 * period
            } else {
                -((hi - own) + (-turns - 1) as f64 * period)
            }
        };
        let count = |n: usize| i64::try_from(n).unwrap_or(i64::MAX);
        let mut laid: Vec<i64> = (-count(reach)..turn + count(first + reach)).collect();
        // A period so wide that a few of them run past the largest number
        // leaves a knot nowhere to stand.
        if laid
            .iter()
            .any(|&j| !(from_start(j).is_finite() && from_start(j - turn).is_finite()))
        {
            ogeom_bail!(
                Construction,
                "a periodic spline's period of {period} lays its knots past every number"
            );
        }
        for i in 0..reach {
            poles.push(poles[i % ring]);
        }
        // Clamp each end: raise its knot to the degree, then drop the poles
        // whose basis falls short of the period, and lay the one knot left
        // outside on the end, where it enters no basis over the period.
        for (end, shift) in [(0, 0), (turn, turn)] {
            for _ in first..degree {
                let from_end: Vec<f64> = laid.iter().map(|&j| from_start(j - shift)).collect();
                let at = knot_laid_at_zero(&from_end, &mut poles, degree)?;
                laid.insert(at, end);
            }
        }
        let own = |j: i64| (0..count(first)).contains(&j);
        let (Some(start), Some(end)) = (
            laid.iter().rposition(|&j| own(j)),
            laid.iter().position(|&j| j >= turn),
        ) else {
            ogeom_bail!(
                Construction,
                "a periodic spline's period is not in its knots"
            );
        };
        let (from, to) = (start.checked_sub(degree), end + degree + 1);
        let kept = from.zip(poles.len().checked_sub(laid.len().saturating_sub(to)));
        let (Some(knots), Some(poles)) = (
            from.and_then(|from| laid.get(from..to)),
            kept.and_then(|(from, until)| poles.get(from..until)),
        ) else {
            ogeom_bail!(
                Construction,
                "a periodic spline's period is not in its knots"
            );
        };
        let knots: Vec<f64> = knots
            .iter()
            .map(|&j| match usize::try_from(j) {
                Ok(at) if at < ring => base[at],
                Ok(_) => hi,
                Err(_) => lo,
            })
            .collect();
        Ok((KnotVector::new(knots, degree)?, poles.to_vec()))
    }
}

/// Lays one more knot at zero in `knots`, a spline's knots as how far each
/// stands from the knot raised, and carries `poles` to the spline that is
/// the same over them (Boehm's insertion). Returns where the knot goes.
///
/// A pole is blended by how far zero stands along its basis: two lengths
/// of opposite signs divided by their span, which loses nothing where the
/// knots beside zero stand far closer than those further off.
fn knot_laid_at_zero<P: Blend>(
    knots: &[f64],
    poles: &mut Vec<P>,
    degree: usize,
) -> OgeomResult<usize> {
    let after = knots.partition_point(|&k| k <= 0.0);
    let raised = (0..=poles.len())
        .map(|i| {
            // Below the knot's reach a pole stands; within it, one whose
            // basis opens before zero is blended with the pole before it;
            // from there on each is the pole before it.
            if i + degree < after {
                return poles.get(i).copied();
            }
            let before = *poles.get(i.checked_sub(1)?)?;
            let opens = *knots.get(i)?;
            if opens < 0.0 {
                let closes = *knots.get(i + degree)?;
                Some(before.lerp(*poles.get(i)?, -opens / (closes - opens)))
            } else {
                Some(before)
            }
        })
        .collect::<Option<Vec<P>>>();
    let Some(raised) = raised else {
        ogeom_bail!(
            Construction,
            "a periodic spline's period is not in its knots"
        );
    };
    *poles = raised;
    Ok(after)
}

/// The degree past which a spline record's knots are not taken at their
/// full multiplicity, nor a periodic one unrolled.
///
/// The format's specification stops at 25. A record of a higher degree
/// reads while no knot of it repeats more than 65 times, and a periodic
/// one up to this degree, which keeps what a record sizes from its degree
/// and its multiplicities finite.
const SPLINE_MAX_DEGREE: usize = 64;

/// The highest degree the format's Bezier records may carry, as its
/// specification bounds them.
const BEZIER_MAX_DEGREE: usize = 25;

/// The knots that make a Bezier record the B-spline it is.
///
/// The format's Bezier curves (record 6, in two dimensions and three) carry
/// a rational flag, a degree and `degree + 1` poles, and run over `[0, 1]`:
/// a B-spline of one span whose ends each repeat `degree + 1` times reads
/// the same poles the same way at every parameter, so the curve is built as
/// that spline rather than approximated.
fn bezier_knots(degree: usize) -> OgeomResult<KnotVector> {
    if degree == 0 || degree > BEZIER_MAX_DEGREE {
        ogeom_bail!(
            Construction,
            "a Bezier curve of degree {degree}; the format allows 1 to {BEZIER_MAX_DEGREE}"
        );
    }
    let mut flat = vec![0.0; degree + 1];
    flat.extend(std::iter::repeat_n(1.0, degree + 1));
    KnotVector::new(flat, degree)
}

/// Refuses a sweep whose curve is built on a periodic spline record.
///
/// The kernel reads the curve over its period, but a face on the sweep may
/// cross the curve's seam, its chart curves running past the period, and
/// the writer writes the curve as a clamped spline that stops there: such a
/// face would not read back the same. As a periodic spline surface, the
/// sweep is refused whole, by name.
fn swept_over_once(periodic: bool) -> OgeomResult<()> {
    if periodic {
        ogeom_bail!(
            Construction,
            "a sweep of a curve built on a periodic spline record is not read: \
             the writer writes every spline as non-periodic, so a face crossing \
             its seam would not read back the same"
        );
    }
    Ok(())
}

/// Refused if an edge runs `range` past the period held by curve `number`,
/// built on a periodic spline record.
///
/// Such a curve is the record's spline over one period, clamped there, as
/// the writer writes every spline; an edge crossing the seam, as an edge
/// on a periodic curve may, is refused here by name rather than read as
/// one running off its curve.
fn held_to_period(
    held: &FastMap<usize, (f64, f64)>,
    what: &str,
    number: usize,
    (lo, hi): (f64, f64),
    tol: Tolerances,
) -> OgeomResult<()> {
    let period = number.checked_sub(1).and_then(|at| held.get(&at));
    if let Some(&(a, b)) = period {
        let slack = tol.parametric();
        // (A range that is no number is past every period: `min` and `max`
        // would pass over it.)
        if !(lo.is_finite() && hi.is_finite()) || lo.min(hi) < a - slack || lo.max(hi) > b + slack {
            ogeom_bail!(
                Construction,
                "an edge runs [{lo}, {hi}] on {what} {number}, past [{a}, {b}], the \
                 period of the periodic spline it is built on; an edge crossing a \
                 periodic spline's seam is not read"
            );
        }
    }
    Ok(())
}

/// Everything read so far that later records refer to by number.
#[derive(Default)]
struct Built {
    /// Each placement as it places what names it: at no scale where its
    /// own is a rounding from none ([`rounded`]).
    locations: Vec<Transform>,
    /// Each placement at the scale the file writes, which a placement
    /// composed of it multiplies out.
    stated: Vec<Transform>,
    /// Each placement as a chain of the file's elementary placements.
    chains: Vec<Location>,
    curves: Vec<CurveId>,
    pcurves: Vec<PCurveId>,
    /// The curves and chart curves built on a periodic spline record, by
    /// their place in `curves` or `pcurves`, with the domain each holds: the
    /// record's period, which an edge may not run past.
    periodic_curves: FastMap<usize, (f64, f64)>,
    periodic_charts: FastMap<usize, (f64, f64)>,
    surfaces: Vec<SurfaceId>,
    /// Curves and surfaces carried to where a record places them, by the
    /// file's curve or surface number and placement number.
    placed_curves: FastMap<(usize, usize), CurveId>,
    placed_surfaces: FastMap<(usize, usize), SurfaceId>,
    /// Each edge's charts as the file states them, held until the faces
    /// that use them are read: a chart is bound to a face occurrence, which
    /// the edge record alone cannot name.
    charts: FastMap<TShapeId, Vec<StatedChart>>,
    /// How the file's charts read on a surface whose chart is not the
    /// file's own, and the charts carried onto them.
    chart_maps: FastMap<SurfaceId, ChartMap>,
    mapped_charts: FastMap<(PCurveId, SurfaceId), PCurveId>,
    /// Faces on such a surface: each built with its wires walked the other
    /// way and used turned over, so it bounds what the file says it does.
    turned_faces: FastSet<TShapeId>,
    /// Each record's references as the file writes them, in its order: a
    /// wire here is a walk, and the file's own order is what numbers its
    /// edges.
    written: Vec<Vec<(usize, usize)>>,
    /// Faces rebuilt where a shell places them, by the face and that
    /// placement.
    settled: FastMap<(TShapeId, Location), TShapeId>,
    /// What the file's cone trims run along.
    cone_trims: Along,
    /// Surfaces a placement carries with a parameter of their chart
    /// rescaled ([`rescaled`]).
    scaled_surfaces: FastSet<SurfaceId>,
    /// Edges whose record says their curves agree at each parameter.
    claimed: FastSet<TShapeId>,
}

/// How a chart curve in the file reads on a surface as it is built here.
#[derive(Clone, Copy)]
struct ChartMap {
    /// The surface was rebuilt right-handed and its chart turned over.
    turned: bool,
    /// What `v` is multiplied by: a cone's chart runs along the ruling in
    /// the file and along the axis here.
    v_scale: f64,
}

/// One chart representation of an edge, in the file's own numbers.
struct StatedChart {
    /// One curve, or a seam's two (forward use first).
    curves: (PCurveId, Option<PCurveId>),
    surface: usize,
    location: usize,
    range: (f64, f64),
}

impl Built {
    /// How a reference uses a shape: as the file says, turned over for a
    /// face built turned over.
    fn sense(&self, shape: &Shape, stated: Orientation) -> Orientation {
        if self.turned_faces.contains(&shape.node()) {
            stated.compose(Orientation::Reversed)
        } else {
            stated
        }
    }

    /// The transform the file's placement number names; zero is none.
    fn transform(&self, number: usize) -> OgeomResult<Transform> {
        if number == 0 {
            return Ok(Transform::IDENTITY);
        }
        let Some(transform) = self.locations.get(number - 1) else {
            ogeom_bail!(
                Construction,
                "a record names placement {number}, which is not there"
            );
        };
        Ok(*transform)
    }

    /// The placement the file's number names, as a location.
    fn location(&self, number: usize) -> OgeomResult<Location> {
        if number == 0 {
            return Ok(Location::identity());
        }
        let Some(chain) = self.chains.get(number - 1) else {
            ogeom_bail!(
                Construction,
                "a record names placement {number}, which is not there"
            );
        };
        Ok(chain.clone())
    }

    /// Curve `number` where placement `location` puts it.
    fn curve(
        &mut self,
        model: &mut Model,
        number: usize,
        location: usize,
        tol: Tolerances,
    ) -> OgeomResult<CurveId> {
        let Some(id) = number
            .checked_sub(1)
            .and_then(|at| self.curves.get(at))
            .copied()
        else {
            ogeom_bail!(Construction, "an edge names curve {number}");
        };
        let transform = self.transform(location)?;
        if transform.kind() == TransformKind::Identity {
            return Ok(id);
        }
        if let Some(placed) = self.placed_curves.get(&(number, location)) {
            return Ok(*placed);
        }
        let Some(curve) = model.geometry().curve(id) else {
            ogeom_bail!(Dangling, "a curve read from the file is not in the model");
        };
        let moved = curve.transformed(&transform, tol)?;
        // An edge states its range in the curve's parameter, and where that
        // is a length a scaling carries it to other numbers: the range as
        // stated would name other points of the curve placed.
        if scales(&transform) && rescaled(curve.domain(), moved.domain()) {
            ogeom_bail!(
                Construction,
                "placement {location} scales curve {number}, whose parameter \
                 is a length; an edge's range on a curve placed so is not read"
            );
        }
        let placed = model.geometry_mut().add_curve(moved);
        self.placed_curves.insert((number, location), placed);
        Ok(placed)
    }

    /// Surface `number` where placement `location` puts it, on a
    /// right-handed seat.
    fn surface(
        &mut self,
        model: &mut Model,
        number: usize,
        location: usize,
        tol: Tolerances,
    ) -> OgeomResult<SurfaceId> {
        let Some(id) = number
            .checked_sub(1)
            .and_then(|at| self.surfaces.get(at))
            .copied()
        else {
            ogeom_bail!(Construction, "a face names surface {number}");
        };
        if let Some(placed) = self.placed_surfaces.get(&(number, location)) {
            return Ok(*placed);
        }
        let Some(surface) = model.geometry().surface(id) else {
            ogeom_bail!(Dangling, "a surface read from the file is not in the model");
        };
        let transform = self.transform(location)?;
        let moved = transform.kind() != TransformKind::Identity;
        // As a curve's ([`Built::curve`]): a chart curve is stated in the
        // surface's parameters, and one of them a length rescales. A face
        // whose edges state no chart there has none to rescale. A window a
        // trim leaves open is another matter: it is the carrier's own end,
        // which a scaling carries to a number that is no end, and the
        // surface placed would be written with a bound the file never
        // states ([`open_bounds`]).
        let mut scaled = false;
        let surface = if moved {
            let placed = surface.transformed(&transform, tol)?;
            if scales(&transform) {
                let (from, to) = (surface.domain(), placed.domain());
                scaled = rescaled(from.0, to.0) || rescaled(from.1, to.1);
                if open_bounds(surface) != open_bounds(&placed) {
                    ogeom_bail!(
                        Construction,
                        "placement {location} scales surface {number}, which \
                         a trim leaves open along a length; {OPEN_SCALED}"
                    );
                }
            }
            placed
        } else {
            surface.clone()
        };
        let (surface, rebuilt, turned) = match right_handed(&surface, tol)? {
            Some((upright, turned)) => (upright, true, turned),
            None => (surface, false, false),
        };
        let v_scale = chart_scale_in(&surface, self.cone_trims);
        let placed = if moved || rebuilt {
            model.geometry_mut().add_surface(surface)
        } else {
            id
        };
        if turned || v_scale != 1.0 {
            self.chart_maps.insert(placed, ChartMap { turned, v_scale });
        }
        if scaled {
            self.scaled_surfaces.insert(placed);
        }
        self.placed_surfaces.insert((number, location), placed);
        Ok(placed)
    }

    /// Whether faces on surface `on` are built turned over.
    fn turned(&self, on: SurfaceId) -> bool {
        self.chart_maps.get(&on).is_some_and(|map| map.turned)
    }

    /// A chart curve as it reads on surface `on`, carried by the surface's
    /// chart map where it has one.
    fn chart_on(
        &mut self,
        model: &mut Model,
        curve: PCurveId,
        on: SurfaceId,
        range: (f64, f64),
        tol: Tolerances,
    ) -> OgeomResult<PCurveId> {
        let Some(map) = self.chart_maps.get(&on).copied() else {
            return Ok(curve);
        };
        let Some(geometry) = model.geometry().pcurve(curve) else {
            ogeom_bail!(
                Dangling,
                "a chart curve read from the file is not in the model"
            );
        };
        // A line stretched along a cone's ruling is the segment between its
        // window's ends, and one read further out than a bare line, beneath
        // a trim wider than that, would lose the edge's own stretch of it to
        // rounding: it is held to the window a bare line is read over,
        // widened to the edge's range. What is held answers that range, so
        // it is the edge's own and no other's.
        let window = (
            range.0.min(range.1).min(-OPEN_EXTENT),
            range.0.max(range.1).max(OPEN_EXTENT),
        );
        let held = if map.v_scale == 1.0 {
            None
        } else {
            held_to(geometry, window, tol)?
        };
        if held.is_none()
            && let Some(mapped) = self.mapped_charts.get(&(curve, on))
        {
            return Ok(*mapped);
        }
        let mut mapped = held
            .as_ref()
            .unwrap_or(geometry)
            .stretched(1.0, map.v_scale, tol)?;
        if map.turned {
            mapped = mapped.transformed(&turned_chart(), tol)?;
        }
        let shared = held.is_none();
        let mapped = model.geometry_mut().add_pcurve(mapped);
        if shared {
            self.mapped_charts.insert((curve, on), mapped);
        }
        Ok(mapped)
    }

    /// Give each edge of a face the chart the file binds to its use there.
    ///
    /// The file keys a chart by where the face's surface sits as seen from
    /// the edge: the face's own placement, taken back through the edge's
    /// placement inside the face. Here a chart is keyed the other way round,
    /// by the edge's placement inside the face, on the face's surface
    /// already carried to where the face puts it.
    fn bind_charts(
        &mut self,
        model: &mut Model,
        (surface, location): (usize, usize),
        on: SurfaceId,
        wires: &[Shape],
        tol: Tolerances,
    ) -> OgeomResult<()> {
        let face_placement = self.transform(location)?;
        for wire in wires {
            for edge in model.children_of(wire)? {
                let within = edge.location().clone();
                let own = within.composed(model.datums())?;
                let seen = own.inverse()? * face_placement;
                let mut found = None;
                for chart in self.charts.get(&edge.node()).map_or(&[][..], Vec::as_slice) {
                    if chart.surface == surface
                        && self.transform(chart.location)?.is_equal(&seen, tol)
                    {
                        found = Some((chart.curves, chart.range));
                        break;
                    }
                }
                let Some((curves, range)) = found else {
                    plane_chart(model, &edge, on, tol)?;
                    continue;
                };
                if self.scaled_surfaces.contains(&on) {
                    ogeom_bail!(
                        Construction,
                        "placement {location} scales surface {surface}, whose \
                         chart runs along a length; a chart curve on a surface \
                         placed so is not read"
                    );
                }
                // An edge its wire, or its wire's place in the face, puts
                // at another scale than the face's surface is as far from
                // the chart it states there.
                let own = rounded(own, placement_slack(tol))?;
                if scales(&own) {
                    let Some(charted) = model.geometry().surface(on) else {
                        ogeom_bail!(Dangling, "a face's surface is not in the model");
                    };
                    let (from, to) = (charted.domain(), charted.transformed(&own, tol)?.domain());
                    if rescaled(from.0, to.0) || rescaled(from.1, to.1) {
                        ogeom_bail!(Construction, "{APART}");
                    }
                }
                let representation = match curves {
                    (curve, None) => EdgeRepr::PCurve {
                        curve: self.chart_on(model, curve, on, range, tol)?,
                        range,
                        surface: on,
                        location: within.clone(),
                    },
                    // A seam's sides are named by the edge's sense in the
                    // face, which a turned face walks the other way.
                    (first, Some(second)) => {
                        let (first, second) = (
                            self.chart_on(model, first, on, range, tol)?,
                            self.chart_on(model, second, on, range, tol)?,
                        );
                        let (forward, reversed) = if self.turned(on) {
                            (second, first)
                        } else {
                            (first, second)
                        };
                        EdgeRepr::Seam {
                            forward,
                            reversed,
                            range,
                            surface: on,
                            location: within.clone(),
                        }
                    }
                };
                let Some(NodeData::Edge(data)) = model.node_mut(&edge).map(TShape::data_mut) else {
                    ogeom_bail!(Construction, "a wire holds something that is not an edge");
                };
                let held = data
                    .representations
                    .iter()
                    .any(|r| r.surface() == Some(on) && r.location() == Some(&within));
                if !held {
                    data.add(representation);
                }
            }
        }
        Ok(())
    }
}

/// The shape a backward record number names.
fn pick(shapes: &[Shape], number: usize, total: usize) -> Option<Shape> {
    // Record number `n` counts back from the last: it is the one at position
    // `total - n` in file order.
    total
        .checked_sub(number)
        .and_then(|at| shapes.get(at))
        .cloned()
}

/// A transform from the format's three rows and translation column.
fn transform_of(
    rows: [[f64; 3]; 3],
    translation: [f64; 3],
    tol: Tolerances,
) -> OgeomResult<Transform> {
    // The three-by-three carries the scale inside it: its determinant is the
    // cube of the uniform factor, and dividing it out leaves the rotation.
    let m = Matrix3::new(rows);
    let determinant = m.determinant();
    if determinant.abs() <= f64::MIN_POSITIVE {
        ogeom_bail!(
            Construction,
            "a placement with a singular matrix places nothing"
        );
    }
    let scale = determinant.cbrt();
    let mut unit = [[0.0_f64; 3]; 3];
    for row in 0..3 {
        for column in 0..3 {
            unit[row][column] = rows[row][column] / scale;
        }
    }
    Transform::from_parts(
        Matrix3::new(unit),
        scale,
        Vector::new(translation[0], translation[1], translation[2]),
        placement_slack(tol),
    )
}

/// How far from one the scale of a rotation or a mirror written at
/// thirteen digits or more comes out, its rows being rounded.
///
/// The one boundary between a placement that scales and one that does
/// not ([`scales`]): a placement as near one, elementary or composed, is
/// read at no scale at all ([`rounded`]) and keeps every length it
/// carries to the digit; one any further is the scaling it states, and a
/// parameter that is a length under it is refused by name.
const ROUNDED_UNIT: f64 = 1e-12;

/// How far off orthonormal a placement's rows may be written.
fn placement_slack(tol: Tolerances) -> f64 {
    tol.angular().max(1e-9)
}

/// Whether a placement scales: its scale is further from one, or from
/// minus one, than a rotation's or a mirror's rounded rows leave it
/// ([`ROUNDED_UNIT`]).
fn scales(placement: &Transform) -> bool {
    (placement.scale_factor().abs() - 1.0).abs() > ROUNDED_UNIT
}

/// A placement at the scale it is read at: exactly one, or minus one,
/// unless it [`scales`].
///
/// Refused where it moves a point past every number, or where its rows,
/// a product of the file's, are further from orthonormal than `slack`
/// ([`placement_slack`]): the inverse of a placement is taken as that of
/// rows that are.
fn rounded(placement: Transform, slack: f64) -> OgeomResult<Transform> {
    let scale = placement.scale_factor();
    let moved = placement.translation_vector();
    if !(moved.x.is_finite() && moved.y.is_finite() && moved.z.is_finite()) {
        ogeom_bail!(
            Construction,
            "a placement moves what it places past every number"
        );
    }
    let scale = if scales(&placement) {
        scale
    } else {
        scale.signum()
    };
    Transform::from_parts(placement.linear(), scale, moved, slack)
}

/// Whether two placements, their scales apart, turn and move alike: their
/// rows within [`ROUNDED_UNIT`], what a rotation may stand from the identity
/// and be read as it, and their translations within confusion.
fn same_motion(a: &Transform, b: &Transform, tol: Tolerances) -> bool {
    let (rows, others) = (a.linear().rows, b.linear().rows);
    let turned = rows
        .iter()
        .flatten()
        .zip(others.iter().flatten())
        .all(|(x, y)| (x - y).abs() <= ROUNDED_UNIT);
    let apart = (a.translation_vector() - b.translation_vector()).magnitude();
    turned && apart <= tol.confusion()
}

/// `outer` applied after `inner`, at the product of their scales.
///
/// [`Transform`]'s own product takes a factor a rounding from the identity
/// for the identity, its scale with it; a placement composed of the file's
/// multiplies every factor's scale out as written. The product's rows are
/// held as near orthonormal as a placement's own (`slack`,
/// [`placement_slack`]): rows written a little off drift further with
/// each product, and a placement they have sheared is refused.
fn after(outer: Transform, inner: Transform, slack: f64) -> OgeomResult<Transform> {
    Transform::from_parts(
        outer.linear() * inner.linear(),
        outer.scale_factor() * inner.scale_factor(),
        outer.linear() * (inner.translation_vector() * outer.scale_factor())
            + outer.translation_vector(),
        slack,
    )
}

/// `step` applied `times` times ([`after`]), by repeated squaring: a
/// power costs its bit length in products.
fn raised(step: Transform, times: u64, slack: f64) -> OgeomResult<Transform> {
    let mut result = Transform::IDENTITY;
    let mut base = step;
    let mut left = times;
    while left > 0 {
        if left & 1 == 1 {
            result = after(base, result, slack)?;
        }
        left >>= 1;
        if left > 0 {
            base = after(base, base, slack)?;
        }
    }
    Ok(result)
}

/// The highest power, either way, a composed placement raises a factor to:
/// what one entry of a chain of datums holds.
///
/// The format bounds a power by nothing but the integer it is written as.
/// A factor carried that many times over and, further along, as many times
/// back leaves of the product only what rounding the way out cost; past
/// this bound the placement is refused by name rather than read somewhere
/// near its place.
const MAX_POWER: u64 = i32::MAX.unsigned_abs() as u64;

/// The longest chain of factors a composed placement is kept as.
///
/// A placement composed of others keeps their datums, so shapes placed
/// through the same factors stand at the same place structurally. Factors
/// that are themselves compositions, each raised to a power, lengthen the
/// chain without bound; past this many entries, in the chain or in a run
/// of it on the way, the placement is one datum of its own, at the product
/// of its factors. Assemblies nest a handful deep.
const CHAIN_DEPTH: usize = 64;

/// `factor` applied `times` times as a chain, by repeated doubling: a
/// power costs its bit length in chains joined. `None` where the chain
/// runs past [`CHAIN_DEPTH`].
fn chained(factor: &Location, times: u64) -> Option<Location> {
    let mut result = Location::identity();
    let mut base = factor.clone();
    let mut left = times;
    while left > 0 {
        if left & 1 == 1 {
            result = base.then(&result);
        }
        left >>= 1;
        if left > 0 {
            base = base.then(&base);
        }
        if result.depth() > CHAIN_DEPTH || base.depth() > CHAIN_DEPTH {
            return None;
        }
    }
    Some(result)
}

/// Whether a placement that [`scales`], carrying the parameter domain
/// `from` to `to`, rescales the parameter: a length does, an angle or a
/// spline's parameter does not.
fn rescaled(from: (f64, f64), to: (f64, f64)) -> bool {
    to != from
}

/// What is not read of a surface placed at a scale with a window left
/// open on it.
const OPEN_SCALED: &str = "a window left open on a surface placed so is not read";

/// Why a face is refused when a placement scales its surface and not its
/// edges, or its edges and not its surface, and an edge states a chart.
const APART: &str = "a placement scales a face's surface, whose chart runs \
                     along a length, apart from its edges; a chart curve on \
                     a surface placed so is not read";

/// A surface on a left-handed seat, rebuilt on a right-handed one; `None`
/// for one already right-handed, or of a kind with no seat.
///
/// A plane keeps its chart, its normal taken as `x` crossed with `y`, which
/// is the side the file's faces read as theirs; so does a trimmed one. A surface of revolution
/// keeps its axis, its turn running the other way: the chart is turned
/// over (`u` read as a full turn less `u`), and with it the side its faces
/// call outward, which the second value says.
fn right_handed(
    surface: &SurfaceGeometry,
    tol: Tolerances,
) -> OgeomResult<Option<(SurfaceGeometry, bool)>> {
    use ogeom_geom::Surface as _;
    let upright = |frame: Frame| Frame::new(frame.origin(), frame.z(), frame.x(), tol);
    let left = |frame: Frame| frame.handedness() == Handedness::Left;
    let (_, v) = surface.domain();
    Ok(Some(match surface {
        SurfaceGeometry::Plane(s) if left(s.plane().frame()) => {
            let frame = s.plane().frame();
            let (u, v) = s.domain();
            let normal = Direction::new(-frame.z().vector(), tol)?;
            let frame = Frame::new(frame.origin(), normal, frame.x(), tol)?;
            (PlaneSurface::over(Plane::new(frame), u, v)?.into(), false)
        }
        SurfaceGeometry::Cylinder(s) if left(s.cylinder().frame()) => {
            let c = s.cylinder();
            let c = Cylinder::new(upright(c.frame())?, c.radius(), tol)?;
            (CylinderSurface::new(c, v)?.into(), true)
        }
        SurfaceGeometry::Cone(s) if left(s.cone().frame()) => {
            let c = s.cone();
            let c = Cone::new(
                upright(c.frame())?,
                c.reference_radius(),
                c.half_angle(),
                tol,
            )?;
            (ConeSurface::new(c, v)?.into(), true)
        }
        SurfaceGeometry::Sphere(s) if left(s.sphere().frame()) => {
            let b = s.sphere();
            (
                SphereSurface::new(Sphere::new(upright(b.frame())?, b.radius(), tol)?).into(),
                true,
            )
        }
        SurfaceGeometry::Torus(s) if left(s.torus().frame()) => {
            let t = s.torus();
            let t = Torus::new(upright(t.frame())?, t.major_radius(), t.minor_radius(), tol)?;
            (TorusSurface::new(t).into(), true)
        }
        // A trimmed plane keeps its window, which the rebuilt plane's chart
        // shares.
        SurfaceGeometry::Trimmed(t) => match right_handed(t.basis(), tol)? {
            Some((basis, false)) => {
                let (u, v) = surface.domain();
                (
                    SurfaceGeometry::Trimmed(Box::new(TrimmedSurface::new(basis, u, v, tol)?)),
                    false,
                )
            }
            _ => return Ok(None),
        },
        _ => return Ok(None),
    }))
}

/// The chart of a surface of revolution turned over: `u` read as a full
/// turn less `u`, `v` as it was.
fn turned_chart() -> Transform2 {
    Transform2::line_mirror(Point2::new(core::f64::consts::PI, 0.0), Direction2::X)
}

/// Give an edge its chart on a plane the file states none for.
///
/// The format leaves an edge on a plane without one where its writer can
/// project the curve whenever it is asked, so a reader has to do the same:
/// the image of a curve in a plane's chart is exact for every curve the
/// format carries. Anything but a plane, trimmed or not, the file must
/// chart itself.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if the
/// edge's placement in the face scales its curve and the curve's parameter
/// is a length: the edge's range is stated on the curve as written, and
/// names another stretch of the curve placed.
fn plane_chart(model: &mut Model, edge: &Shape, on: SurfaceId, tol: Tolerances) -> OgeomResult<()> {
    let Some(surface) = model.geometry().surface(on).cloned() else {
        return Ok(());
    };
    let flat = match &surface {
        SurfaceGeometry::Plane(_) => true,
        SurfaceGeometry::Trimmed(t) => matches!(t.basis(), SurfaceGeometry::Plane(_)),
        _ => false,
    };
    if !flat {
        return Ok(());
    }
    let Some(data) = model.node(edge).and_then(|n| n.data().as_edge()) else {
        return Ok(());
    };
    let within = edge.location().clone();
    if data.degenerate
        || data
            .pcurve_for(on, &within)
            .is_some_and(|r| r.location() == Some(&within))
    {
        return Ok(());
    }
    let Some(EdgeRepr::Curve3d { curve, range, .. }) = data.curve3d().cloned() else {
        return Ok(());
    };
    let Some(geometry) = model.geometry().curve(curve) else {
        ogeom_bail!(Dangling, "an edge's curve is not in the model");
    };
    // The edge's curve where the face uses it. Its range is stated in the
    // curve's own parameter, and where that is a length a placement that
    // scales carries it to other numbers, as a curve's own placement does
    // ([`Built::curve`]): the range would chart another stretch of the
    // curve placed.
    let placement = rounded(within.composed(model.datums())?, placement_slack(tol))?;
    let placed = geometry.transformed(&placement, tol)?;
    if scales(&placement) && rescaled(geometry.domain(), placed.domain()) {
        ogeom_bail!(
            Construction,
            "an edge's placement in its face scales its curve, whose \
             parameter is a length; with no chart stated for it on the \
             face's plane, an edge placed so is not read"
        );
    }
    let geometry = placed;
    let image = match ogeom_intersect::exact_pcurve_over(&geometry, range, &surface, tol) {
        Some(exact) => crate::pcurves::over_range(&exact, range),
        None => crate::pcurves::fit_projected_pcurve(&geometry, range, &surface, tol)?.0,
    };
    let image = model.geometry_mut().add_pcurve(image);
    let Some(NodeData::Edge(data)) = model.node_mut(edge).map(TShape::data_mut) else {
        return Ok(());
    };
    data.add(EdgeRepr::PCurve {
        curve: image,
        range,
        surface: on,
        location: within,
    });
    Ok(())
}

/// The file's numbering of the edges and faces below its own shape.
fn numbered(
    model: &Model,
    built: &Built,
    shapes: &[Shape],
    root: (usize, usize),
) -> OgeomResult<Numbering> {
    let total = shapes.len();
    let mut numbering = Numbering::default();
    let mut met: FastSet<(TShapeId, Location)> = FastSet::default();
    // Each entry: a record, where its parent stands, and its own placement
    // there.
    let mut stack = vec![(root.0, Location::identity(), built.location(root.1)?)];
    while let Some((number, outer, own)) = stack.pop() {
        let (Some(index), Some(shape)) = (total.checked_sub(number), pick(shapes, number, total))
        else {
            ogeom_bail!(
                Construction,
                "a record names subshape {number}, which is not above it"
            );
        };
        let at = outer.then(&own);
        let kind = model.kind_of(&shape)?;
        if matches!(kind, ShapeType::Edge | ShapeType::Face) {
            if !met.insert((shape.node(), at.clone())) {
                continue;
            }
            if kind == ShapeType::Edge {
                numbering.edges.push(shape.moved(&at));
                continue;
            }
            // A face rebuilt where its shell placed it is the face there.
            numbering
                .faces
                .push(match built.settled.get(&(shape.node(), own)) {
                    Some(rebuilt) => Shape::of(*rebuilt).moved(&outer),
                    None => shape.moved(&at),
                });
        }
        if kind == ShapeType::Vertex {
            continue;
        }
        let Some(written) = built.written.get(index) else {
            continue;
        };
        for &(child, location) in written.iter().rev() {
            stack.push((child, at.clone(), built.location(location)?));
        }
    }
    Ok(numbering)
}

/// A face used at a placement, rebuilt where that puts it when the
/// placement undoes part of its edges' placements inside it.
///
/// An edge's chart on a face is found from the edge's placement in the
/// whole shape, whose tail is its placement inside the face. Where the
/// face's placement cancels against that (a face turned one way, its wire
/// turned back) the tail is gone from the chain; the face is then built
/// anew in place, its surface carried there and its edges' charts bound to
/// the placements they have there.
fn settled(
    model: &mut Model,
    built: &mut Built,
    face: Shape,
    tol: Tolerances,
) -> OgeomResult<Shape> {
    if face.location().is_identity() || model.kind_of(&face)? != ShapeType::Face {
        return Ok(face);
    }
    let Some(data) = model.node(&face).and_then(|n| n.data().as_face()).cloned() else {
        return Ok(face);
    };
    let bare = Shape::of(face.node());
    let wires = model.children_of(&bare)?;
    let mut inside = Vec::new();
    for wire in &wires {
        inside.push(model.children_of(&wire.oriented(Orientation::Forward))?);
    }
    let outer = face.location().clone();
    if inside
        .iter()
        .flatten()
        .all(|edge| outer.then(edge.location()).ends_with(edge.location()))
    {
        return Ok(face);
    }
    let Some(surface) = model.geometry().surface(data.surface) else {
        ogeom_bail!(Dangling, "a face's surface is not in the model");
    };
    let placement = rounded(outer.composed(model.datums())?, placement_slack(tol))?;
    let placed = surface.transformed(&placement, tol)?;
    // A chart carried with the face onto a surface placed at another scale
    // names other points of it, as one stated there, and a window left
    // open is carried to an end ([`Built::surface`]).
    let (from, to) = (surface.domain(), placed.domain());
    let scaled = scales(&placement) && (rescaled(from.0, to.0) || rescaled(from.1, to.1));
    if scales(&placement) && open_bounds(surface) != open_bounds(&placed) {
        ogeom_bail!(
            Construction,
            "a placement scales a face's surface, which a trim leaves open \
             along a length, apart from its edges; {OPEN_SCALED}"
        );
    }
    let surface = model.geometry_mut().add_surface(placed);
    let mut placed_wires = Vec::with_capacity(wires.len());
    for (wire, edges) in wires.iter().zip(&inside) {
        let mut placed_edges = Vec::with_capacity(edges.len());
        for edge in edges {
            let at = outer.then(edge.location());
            let chart = model
                .node(edge)
                .and_then(|n| n.data().as_edge())
                .and_then(|d| d.pcurve_for(data.surface, edge.location()))
                .cloned();
            let bound = match chart {
                Some(EdgeRepr::PCurve { curve, range, .. }) => Some(EdgeRepr::PCurve {
                    curve,
                    range,
                    surface,
                    location: at.clone(),
                }),
                Some(EdgeRepr::Seam {
                    forward,
                    reversed,
                    range,
                    ..
                }) => Some(EdgeRepr::Seam {
                    forward,
                    reversed,
                    range,
                    surface,
                    location: at.clone(),
                }),
                _ => None,
            };
            if bound.is_some() && scaled {
                ogeom_bail!(Construction, "{APART}");
            }
            if let Some(bound) = bound
                && let Some(NodeData::Edge(edge_data)) = model.node_mut(edge).map(TShape::data_mut)
            {
                edge_data.add(bound);
            }
            placed_edges.push(
                Shape::of(edge.node())
                    .moved(&at)
                    .oriented(edge.orientation()),
            );
        }
        placed_wires.push(model.add_wire(&placed_edges)?.oriented(wire.orientation()));
    }
    let rebuilt = model.add_face(
        FaceData {
            surface,
            location: Location::identity(),
            ..data
        },
        &placed_wires,
    )?;
    built.settled.insert((face.node(), outer), rebuilt.node());
    Ok(rebuilt.oriented(face.orientation()))
}

/// A wire's edges in the order they run, each starting where the one
/// before it ends; `None` where they do not make one walk.
///
/// The format keeps a wire's edges as a set, in whatever order its writer
/// met them (a prism's side lists its two rims before the ruling between
/// them), while a wire here is a walk.
fn walked(model: &Model, edges: &[Shape]) -> OgeomResult<Option<Vec<Shape>>> {
    // Where each use of an edge starts and ends: its vertices as the use
    // meets them.
    let mut ends = Vec::with_capacity(edges.len());
    for edge in edges {
        let mut start = None;
        let mut end = None;
        for vertex in model.children_of(edge)? {
            let at = Some((vertex.node(), vertex.location().clone()));
            match vertex.orientation() {
                Orientation::Forward => start = at,
                Orientation::Reversed => end = at,
                Orientation::Internal | Orientation::External => {}
            }
        }
        let (Some(start), Some(end)) = (start, end) else {
            return Ok(None);
        };
        ends.push((start, end));
    }
    // A walk through every edge once, closed loops included wherever they
    // sit: each step leaves by an edge not yet taken from the vertex it is
    // at, and a step that finds none settles its edge into the walk
    // (Hierholzer's way), so a loop met mid-walk is spliced in rather
    // than left over.
    let mut leaving: FastMap<&(TShapeId, Location), Vec<usize>> = FastMap::default();
    for (i, (start, _)) in ends.iter().enumerate().rev() {
        leaving.entry(start).or_default().push(i);
    }
    let Some((first, _)) = ends.first() else {
        return Ok(None);
    };
    let mut stack: Vec<(&(TShapeId, Location), Option<usize>)> = vec![(first, None)];
    let mut order = Vec::with_capacity(edges.len());
    while let Some(&(at, by)) = stack.last() {
        if let Some(next) = leaving.get_mut(at).and_then(Vec::pop) {
            stack.push((&ends[next].1, Some(next)));
        } else {
            stack.pop();
            order.extend(by);
        }
    }
    order.reverse();
    if order.len() != edges.len() {
        return Ok(None);
    }
    if order.iter().enumerate().all(|(at, &i)| at == i) {
        return Ok(None);
    }
    Ok(Some(order.into_iter().map(|i| edges[i].clone()).collect()))
}

/// Place a shape by the file's placement number.
fn placed(shape: Shape, built: &Built, number: usize) -> OgeomResult<Shape> {
    let location = built.location(number)?;
    if location.is_identity() {
        return Ok(shape);
    }
    Ok(shape.moved(&location))
}

/// A word, or a number and the continuity written straight after it.
///
/// A seam's record runs its second chart number into its continuity with no
/// space between (`72CN` for chart 72, continuity `CN`), so the two are
/// told apart by the continuity names, the only words that can follow.
fn split_continuity(word: &str) -> impl Iterator<Item = &str> {
    let split = ["C0", "C1", "C2", "C3", "CN", "G1", "G2"]
        .iter()
        .find_map(|name| {
            let number = word.strip_suffix(name)?;
            (!number.is_empty() && number.bytes().all(|b| b.is_ascii_digit()))
                .then(|| word.split_at(number.len()))
        });
    let (first, second) = split.map_or((word, None), |(a, b)| (a, Some(b)));
    std::iter::once(first).chain(second)
}

/// A whitespace-delimited walk over the file's body.
struct Cursor<'a> {
    tokens: Vec<&'a str>,
    at: usize,
    /// How many trim and offset records the one being read sits under.
    depth: usize,
    /// What the file's cone trims run along.
    cone_trims: Along,
}

impl<'a> Cursor<'a> {
    fn new(text: &'a str) -> Self {
        Self {
            tokens: text.split_whitespace().flat_map(split_continuity).collect(),
            at: 0,
            depth: 0,
            cone_trims: Along::Ruling,
        }
    }

    /// Reads the record a trim or an offset is built on, one level deeper.
    ///
    /// Each level is a call on the stack, so a file nesting trims and
    /// offsets thousands deep would overflow it; no real file nests more
    /// than a handful, and past [`MAX_NESTING`] the file is refused.
    fn nested<T>(&mut self, read: impl FnOnce(&mut Self) -> OgeomResult<T>) -> OgeomResult<T> {
        let above = self.depth;
        self.depth = deeper(above)?;
        let read = read(self);
        self.depth = above;
        read
    }

    fn word(&mut self) -> OgeomResult<&'a str> {
        let Some(token) = self.tokens.get(self.at) else {
            ogeom_bail!(Construction, "the file ends in the middle of a record");
        };
        self.at += 1;
        Ok(token)
    }

    fn peek(&self) -> Option<&'a str> {
        self.tokens.get(self.at).copied()
    }

    fn expect(&mut self, what: &str) -> OgeomResult<()> {
        let token = self.word()?;
        if token != what {
            ogeom_bail!(Construction, "expected the {what} table, found `{token}`");
        }
        Ok(())
    }

    fn number(&mut self) -> OgeomResult<f64> {
        let token = self.word()?;
        let Ok(value) = token.parse::<f64>() else {
            ogeom_bail!(Construction, "`{token}` is not a number");
        };
        Ok(value)
    }

    fn integer(&mut self) -> OgeomResult<i64> {
        let token = self.word()?;
        let Ok(value) = token.parse::<i64>() else {
            ogeom_bail!(Construction, "`{token}` is not a whole number");
        };
        Ok(value)
    }

    /// Room to reserve for `n` items read from here on: never more than the
    /// words left, since every item takes at least one, so a count in the
    /// file cannot size an allocation past what the file holds.
    fn room(&self, n: usize) -> usize {
        n.min(self.tokens.len().saturating_sub(self.at))
    }

    fn count(&mut self) -> OgeomResult<usize> {
        let value = self.integer()?;
        let Ok(count) = usize::try_from(value) else {
            ogeom_bail!(Construction, "{value} is not a count");
        };
        Ok(count)
    }

    fn flag(&mut self) -> OgeomResult<bool> {
        Ok(self.count()? != 0)
    }

    fn point(&mut self) -> OgeomResult<Point> {
        Ok(Point::new(self.number()?, self.number()?, self.number()?))
    }

    fn point2(&mut self) -> OgeomResult<Point2> {
        Ok(Point2::new(self.number()?, self.number()?))
    }

    fn direction(&mut self, tol: Tolerances) -> OgeomResult<Direction> {
        let v = Vector::new(self.number()?, self.number()?, self.number()?);
        Direction::new(v, tol)
    }

    fn direction2(&mut self, tol: Tolerances) -> OgeomResult<Direction2> {
        let v = Vector2::new(self.number()?, self.number()?);
        Direction2::new(v, tol)
    }

    /// The origin-normal-x-y seat every elementary record opens with.
    ///
    /// A surface's seat may be left-handed, its `y` against the normal
    /// crossed with `x`: the chart then runs the other way across the
    /// surface, and the side its faces call outward turns with it, so the
    /// `y` the file states is kept rather than derived.
    fn seat(&mut self, tol: Tolerances) -> OgeomResult<Frame> {
        let origin = self.point()?;
        let normal = self.direction(tol)?;
        let x = self.direction(tol)?;
        let y = self.direction(tol)?;
        Frame::from_axes(origin, x, y, normal, tol)
    }

    fn seat2(&mut self, tol: Tolerances) -> OgeomResult<Frame2> {
        let origin = self.point2()?;
        let x = self.direction2(tol)?;
        let y = self.direction2(tol)?;
        Frame2::from_axes(origin, x, y, tol)
    }

    /// Knots and their multiplicities, as every spline record spells them,
    /// for a spline of `poles` poles already read.
    fn spline_knots(
        &mut self,
        degree: usize,
        poles: usize,
        count: usize,
        periodic: bool,
    ) -> OgeomResult<SplineKnots> {
        // The degree sizes what is built from the record, so it is bounded
        // before anything is sized by it. A spline has more poles than its
        // degree, and a record's poles are read, or none are and the count
        // is nought one way of a grid; a periodic record's ring may hold
        // fewer, so its degree is held to the highest one unrolled.
        if periodic && degree > SPLINE_MAX_DEGREE {
            ogeom_bail!(
                Construction,
                "a periodic spline of degree {degree}; this reads up to {SPLINE_MAX_DEGREE}"
            );
        }
        if !periodic && degree >= poles {
            ogeom_bail!(
                Construction,
                "a spline of degree {degree} needs more poles than the {poles} read"
            );
        }
        let mut distinct: Vec<(f64, usize)> = Vec::with_capacity(self.room(count));
        for _ in 0..count {
            let value = self.number()?;
            let multiplicity = self.count()?;
            // A knot stands at least once: one written at no multiplicity
            // would enter no knot vector, and so pass unread whatever its
            // value, out of order or no number at all.
            if multiplicity == 0 || !value.is_finite() {
                ogeom_bail!(
                    Construction,
                    "a knot {value} of multiplicity {multiplicity} on a degree {degree} spline"
                );
            }
            // A knot written again is the knot before it, that many more
            // times: a period's first knot is counted whole.
            let repeated = match distinct.last_mut() {
                Some((last, repeated)) if *last == value => {
                    *repeated = repeated.saturating_add(multiplicity);
                    *repeated
                }
                _ => {
                    distinct.push((value, multiplicity));
                    multiplicity
                }
            };
            // No valid spline repeats a knot more often than its order, and
            // none is read that repeats one past [`SPLINE_MAX_DEGREE`]'s, so
            // the knots a record's multiplicities make stay bounded.
            if repeated > degree.min(SPLINE_MAX_DEGREE) + 1 {
                ogeom_bail!(
                    Construction,
                    "a knot of multiplicity {repeated} on a degree {degree} spline"
                );
            }
        }
        Ok(SplineKnots {
            degree,
            distinct,
            periodic,
        })
    }

    /// A curve record, and whether it is built on a periodic spline record,
    /// which holds it to the record's period.
    fn curve(&mut self, tol: Tolerances) -> OgeomResult<(Curve, bool)> {
        self.curve_over((-OPEN_EXTENT, OPEN_EXTENT), UNSTATED, tol)
    }

    /// A curve record, an unbounded line or conic in it built over `reach`,
    /// clear of the bounds `stated` above it ([`clear_of`]), as
    /// [`Cursor::curve`].
    fn curve_over(
        &mut self,
        reach: (f64, f64),
        stated: Stated,
        tol: Tolerances,
    ) -> OgeomResult<(Curve, bool)> {
        let reach = clear_of(reach, stated);
        let kind = self.count()?;
        let mut periodic_record = false;
        let curve = match kind {
            1 => {
                let origin = self.point()?;
                let direction = self.direction(tol)?;
                // The record carries no window; the edge's own range is what
                // bounds it, so the curve is built wide and trimmed there.
                LineCurve::over(Axis::new(origin, direction), reach.0, reach.1)?.into()
            }
            2 => {
                let frame = self.seat(tol)?;
                CircleCurve::new(Circle::new(frame, self.number()?, tol)?).into()
            }
            3 => {
                let frame = self.seat(tol)?;
                let ellipse = Ellipse::new(frame, self.number()?, self.number()?, tol)?;
                EllipseCurve::new(ellipse).into()
            }
            4 => {
                let frame = self.seat(tol)?;
                let parabola = Parabola::new(frame, self.number()?, tol)?;
                ParabolaCurve::over(parabola, reach.0, reach.1)?.into()
            }
            5 => {
                let frame = self.seat(tol)?;
                let hyperbola = Hyperbola::new(frame, self.number()?, self.number()?, tol)?;
                HyperbolaCurve::over(hyperbola, reach.0, reach.1)?.into()
            }
            6 => {
                let rational = self.flag()?;
                let knots = bezier_knots(self.count()?)?;
                let poles = knots.control_point_count();
                let mut control = Vec::with_capacity(self.room(poles));
                for _ in 0..poles {
                    let at = self.point()?;
                    let weight = if rational { self.number()? } else { 1.0 };
                    control.push(Weighted::new(at, weight, tol)?);
                }
                BSplineCurve::rational(knots, control)?.into()
            }
            7 => {
                let rational = self.flag()?;
                let periodic = self.flag()?;
                let degree = self.count()?;
                let poles = self.count()?;
                let knot_count = self.count()?;
                let mut control = Vec::with_capacity(self.room(poles));
                for _ in 0..poles {
                    let at = self.point()?;
                    let weight = if rational { self.number()? } else { 1.0 };
                    control.push(Weighted::new(at, weight, tol)?);
                }
                let knots = self.spline_knots(degree, poles, knot_count, periodic)?;
                let (knots, control) = knots.unrolled(control)?;
                periodic_record = periodic;
                BSplineCurve::rational(knots, control)?.into()
            }
            8 => {
                let lo = self.number()?;
                let hi = self.number()?;
                let under = stated_under((lo, hi), stated);
                let (basis, periodic) =
                    self.nested(|c| c.curve_over(reaching(lo, hi), under, tol))?;
                periodic_record = periodic;
                // A bound at the format's infinity over a curve read open
                // there is no bound: the curve's own end.
                let (a, b) = ogeom_geom::Curve3d::domain(&basis);
                let open = runs_on(&basis);
                let (lo, hi) = (
                    open_end(lo, a, REACH.0, open.0),
                    open_end(hi, b, REACH.1, open.1),
                );
                Curve::Trimmed(Box::new(TrimmedCurve::new(basis, lo, hi, tol)?))
            }
            9 => {
                let distance = self.number()?;
                let reference = self.direction(tol)?;
                let (basis, periodic) = self.nested(|c| c.curve_over(reach, stated, tol))?;
                periodic_record = periodic;
                Curve::Offset(Box::new(ogeom_geom::OffsetCurve::new(
                    basis, distance, reference,
                )?))
            }
            other => ogeom_bail!(
                Construction,
                "curve record {other} is one this does not read"
            ),
        };
        Ok((curve, periodic_record))
    }

    /// A chart curve record, as [`Cursor::curve`].
    fn pcurve(&mut self, tol: Tolerances) -> OgeomResult<(PlanarCurve, bool)> {
        self.pcurve_over((-OPEN_EXTENT, OPEN_EXTENT), UNSTATED, tol)
    }

    /// A chart curve record, as [`Cursor::curve_over`].
    fn pcurve_over(
        &mut self,
        reach: (f64, f64),
        stated: Stated,
        tol: Tolerances,
    ) -> OgeomResult<(PlanarCurve, bool)> {
        let reach = clear_of(reach, stated);
        let kind = self.count()?;
        let mut periodic_record = false;
        let curve = match kind {
            1 => {
                let origin = self.point2()?;
                let direction = self.direction2(tol)?;
                Line2d::over(Axis2::new(origin, direction), reach.0, reach.1)?.into()
            }
            2 => {
                let frame = self.seat2(tol)?;
                Circle2d::new(Circle2::new(frame, self.number()?, tol)?).into()
            }
            3 => {
                let frame = self.seat2(tol)?;
                let ellipse = Ellipse2::new(frame, self.number()?, self.number()?, tol)?;
                Ellipse2d::new(ellipse).into()
            }
            5 => {
                let frame = self.seat2(tol)?;
                let hyperbola = Hyperbola2::new(frame, self.number()?, self.number()?, tol)?;
                ogeom_geom::Hyperbola2d::over(hyperbola, reach.0, reach.1)?.into()
            }
            6 => {
                let rational = self.flag()?;
                let knots = bezier_knots(self.count()?)?;
                let poles = knots.control_point_count();
                let mut control = Vec::with_capacity(self.room(poles));
                for _ in 0..poles {
                    let at = self.point2()?;
                    let weight = if rational { self.number()? } else { 1.0 };
                    control.push(Weighted::new(at, weight, tol)?);
                }
                ogeom_geom::BSpline2d::rational(knots, control)?.into()
            }
            7 => {
                let rational = self.flag()?;
                let periodic = self.flag()?;
                let degree = self.count()?;
                let poles = self.count()?;
                let knot_count = self.count()?;
                let mut control = Vec::with_capacity(self.room(poles));
                for _ in 0..poles {
                    let at = self.point2()?;
                    let weight = if rational { self.number()? } else { 1.0 };
                    control.push(Weighted::new(at, weight, tol)?);
                }
                let knots = self.spline_knots(degree, poles, knot_count, periodic)?;
                let (knots, control) = knots.unrolled(control)?;
                periodic_record = periodic;
                ogeom_geom::BSpline2d::rational(knots, control)?.into()
            }
            8 => {
                let lo = self.number()?;
                let hi = self.number()?;
                let under = stated_under((lo, hi), stated);
                let (basis, periodic) =
                    self.nested(|c| c.pcurve_over(reaching(lo, hi), under, tol))?;
                periodic_record = periodic;
                let (a, b) = ogeom_geom::Curve2d::domain(&basis);
                let open = chart_runs_on(&basis);
                let (lo, hi) = (
                    open_end(lo, a, REACH.0, open.0),
                    open_end(hi, b, REACH.1, open.1),
                );
                PlanarCurve::Trimmed(Box::new(ogeom_geom::Trimmed2d::new(basis, lo, hi, tol)?))
            }
            9 => {
                let distance = self.number()?;
                let (basis, periodic) = self.nested(|c| c.pcurve_over(reach, stated, tol))?;
                periodic_record = periodic;
                PlanarCurve::Offset(Box::new(ogeom_geom::Offset2d::new(basis, distance)?))
            }
            other => ogeom_bail!(
                Construction,
                "chart curve record {other} is one this does not read"
            ),
        };
        Ok((curve, periodic_record))
    }

    fn surface(&mut self, tol: Tolerances) -> OgeomResult<SurfaceGeometry> {
        self.surface_under((UNSTATED, UNSTATED), tol)
    }

    /// A surface record, an unbounded carrier in it read clear of the
    /// bounds `stated` above it, `u`'s then `v`'s ([`clear_of`]).
    fn surface_under(
        &mut self,
        stated: (Stated, Stated),
        tol: Tolerances,
    ) -> OgeomResult<SurfaceGeometry> {
        let (u_stated, v_stated) = stated;
        let kind = self.count()?;
        Ok(match kind {
            1 => {
                let frame = self.seat(tol)?;
                let (u, v) = (clear_of(REACH, u_stated), clear_of(REACH, v_stated));
                PlaneSurface::over(Plane::new(frame), u, v)?.into()
            }
            2 => {
                let frame = self.seat(tol)?;
                let cylinder = Cylinder::new(frame, self.number()?, tol)?;
                CylinderSurface::new(cylinder, clear_of(REACH, v_stated))?.into()
            }
            3 => {
                let frame = self.seat(tol)?;
                let cone = Cone::new(frame, self.number()?, self.number()?, tol)?;
                // Its bounds are held along the axis, and stated there or
                // along the ruling as the trims above it are read
                // ([`ConeTrims`], [`ruling_scale`]).
                let along = match self.cone_trims {
                    Along::Ruling => cone.half_angle().cos(),
                    Along::Axis => 1.0,
                };
                let held = (v_stated.0 * along, v_stated.1 * along);
                ConeSurface::new(cone, clear_of(REACH, held))?.into()
            }
            4 => {
                let frame = self.seat(tol)?;
                SphereSurface::new(Sphere::new(frame, self.number()?, tol)?).into()
            }
            5 => {
                let frame = self.seat(tol)?;
                let torus = Torus::new(frame, self.number()?, self.number()?, tol)?;
                TorusSurface::new(torus).into()
            }
            6 => {
                let direction = self.direction(tol)?;
                let (basis, periodic) =
                    self.curve_over((-OPEN_EXTENT, OPEN_EXTENT), u_stated, tol)?;
                swept_over_once(periodic)?;
                ExtrusionSurface::over(basis, direction, clear_of(REACH, v_stated))?.into()
            }
            7 => {
                let origin = self.point()?;
                let direction = self.direction(tol)?;
                let (basis, periodic) =
                    self.curve_over((-OPEN_EXTENT, OPEN_EXTENT), v_stated, tol)?;
                swept_over_once(periodic)?;
                RevolutionSurface::new(basis, Axis::new(origin, direction), core::f64::consts::TAU)?
                    .into()
            }
            9 => {
                let u_rational = self.flag()?;
                let v_rational = self.flag()?;
                let u_periodic = self.flag()?;
                let v_periodic = self.flag()?;
                if u_periodic || v_periodic {
                    ogeom_bail!(
                        Construction,
                        "a spline surface flagged periodic is not read: the writer \
                         writes every spline as non-periodic, so a face crossing its \
                         seam would not read back the same"
                    );
                }
                let u_degree = self.count()?;
                let v_degree = self.count()?;
                let u_poles = self.count()?;
                let v_poles = self.count()?;
                let u_knot_count = self.count()?;
                let v_knot_count = self.count()?;
                let rational = u_rational || v_rational;
                let Some(cells) = u_poles.checked_mul(v_poles) else {
                    ogeom_bail!(Construction, "a {u_poles} by {v_poles} pole grid");
                };
                let mut points = Vec::with_capacity(self.room(cells));
                for _ in 0..cells {
                    let at = self.point()?;
                    let weight = if rational { self.number()? } else { 1.0 };
                    points.push(Weighted::new(at, weight, tol)?);
                }
                let u_knots = self.spline_knots(u_degree, u_poles, u_knot_count, false)?;
                let v_knots = self.spline_knots(v_degree, v_poles, v_knot_count, false)?;
                let (u_knots, v_knots) = (u_knots.flat()?, v_knots.flat()?);
                let grid = ControlGrid::new(points, u_poles, v_poles)?;
                BSplineSurface::rational(u_knots, v_knots, grid)?.into()
            }
            10 => {
                let u = (self.number()?, self.number()?);
                let v = (self.number()?, self.number()?);
                let under = (stated_under(u, u_stated), stated_under(v, v_stated));
                let basis = self.nested(|c| c.surface_under(under, tol))?;
                let ((ua, ub), (va, vb)) = basis.domain();
                let ((u_open, v_open), (u_far, v_far)) = (open_ends(&basis), open_windows(&basis));
                let u = (
                    open_end(u.0, ua, -u_far, u_open.0),
                    open_end(u.1, ub, u_far, u_open.1),
                );
                // A cone's window is in the format's `v`, along its ruling,
                // as its charts are: carried to this kernel's `v`, along its
                // axis, wherever the trim sits; a file stating its cone
                // trims along the axis states this kernel's `v` already.
                let along = match self.cone_trims {
                    Along::Ruling => ruling_scale(&basis),
                    Along::Axis => 1.0,
                };
                let carried = |bound: f64, end: f64, open: f64, runs_on: bool| {
                    let read = open_end(bound, end, open, runs_on);
                    if read == bound { bound * along } else { read }
                };
                let v = (
                    carried(v.0, va, -v_far, v_open.0),
                    carried(v.1, vb, v_far, v_open.1),
                );
                SurfaceGeometry::Trimmed(Box::new(TrimmedSurface::new(basis, u, v, tol)?))
            }
            11 => {
                let distance = self.number()?;
                let basis = self.nested(|c| c.surface_under(stated, tol))?;
                SurfaceGeometry::Offset(Box::new(ogeom_geom::OffsetSurface::new(basis, distance)?))
            }
            other => ogeom_bail!(
                Construction,
                "surface record {other} is one this does not read; a Bezier \
                 surface is record 8, and nothing here builds one"
            ),
        })
    }

    /// A subshape reference: its orientation, its backward record number and
    /// its placement.
    fn reference(&mut self) -> OgeomResult<(Orientation, usize, usize)> {
        let token = self.word()?;
        let (orientation, digits) = match token.split_at(1) {
            ("+", rest) => (Orientation::Forward, rest),
            ("-", rest) => (Orientation::Reversed, rest),
            ("i", rest) => (Orientation::Internal, rest),
            ("e", rest) => (Orientation::External, rest),
            _ => ogeom_bail!(Construction, "`{token}` does not name a subshape"),
        };
        let Ok(number) = digits.parse::<usize>() else {
            ogeom_bail!(Construction, "`{token}` does not name a subshape number");
        };
        Ok((orientation, number, self.count()?))
    }

    fn skip_polygon3d(&mut self) -> OgeomResult<()> {
        let nodes = self.count()?;
        let has_parameters = self.flag()?;
        let _deflection = self.number()?;
        for _ in 0..nodes * 3 {
            let _ = self.number()?;
        }
        if has_parameters {
            for _ in 0..nodes {
                let _ = self.number()?;
            }
        }
        Ok(())
    }

    fn skip_polygon_on_triangulation(&mut self) -> OgeomResult<()> {
        let nodes = self.count()?;
        for _ in 0..nodes {
            let _ = self.integer()?;
        }
        // An optional parameter list follows, introduced by `p`.
        if self.peek() == Some("p") {
            let _ = self.word()?;
            let _deflection = self.number()?;
            let _flag = self.count()?;
            let count = self.count()?;
            for _ in 0..count {
                let _ = self.number()?;
            }
        }
        Ok(())
    }

    fn skip_triangulation(&mut self) -> OgeomResult<()> {
        let nodes = self.count()?;
        let triangles = self.count()?;
        let has_parameters = self.flag()?;
        let _deflection = self.number()?;
        for _ in 0..nodes * 3 {
            let _ = self.number()?;
        }
        if has_parameters {
            for _ in 0..nodes * 2 {
                let _ = self.number()?;
            }
        }
        for _ in 0..triangles * 3 {
            let _ = self.integer()?;
        }
        Ok(())
    }

    /// One topology record, built into the model against what came before.
    fn record(
        &mut self,
        model: &mut Model,
        built: &mut Built,
        shapes: &[Shape],
        total: usize,
        tol: Tolerances,
    ) -> OgeomResult<Shape> {
        let model_tol = model.tolerances();
        let kind = self.word()?;
        let data = match kind {
            "Ve" => {
                let tolerance = self.number()?;
                let at = self.point()?;
                // The parameter list, which this recovers by projection where
                // it needs it rather than trusting a file's copy.
                loop {
                    let first = self.word()?;
                    let second = self.word()?;
                    if first == "0" && second == "0" {
                        break;
                    }
                    // A representation: its data depends on the kind in
                    // `second`, and every one ends with a placement number.
                    match second {
                        "1" => {
                            let _ = self.count()?;
                        }
                        "2" | "3" => {
                            let _ = self.count()?;
                            let _ = self.count()?;
                        }
                        other => ogeom_bail!(
                            Construction,
                            "a vertex representation of kind {other} is not one this reads"
                        ),
                    }
                    let _ = self.count()?;
                }
                Record::Vertex(VertexData {
                    point: at,
                    tolerance: Tolerance::new_in(tolerance.max(tol.confusion()), model_tol)?,
                })
            }
            "Ed" => {
                let tolerance = self.number()?;
                let same_parameter = self.flag()?;
                let _same_range = self.flag()?;
                let degenerate = self.flag()?;
                let mut data = EdgeData::new_in(model_tol);
                data.tolerance = Tolerance::new_in(tolerance.max(tol.confusion()), model_tol)?;
                data.degenerate = degenerate;
                let mut charts = Vec::new();
                loop {
                    let kind = self.count()?;
                    match kind {
                        0 => break,
                        1 => {
                            let curve = self.count()?;
                            let location = self.count()?;
                            let lo = self.number()?;
                            let hi = self.number()?;
                            held_to_period(&built.periodic_curves, "curve", curve, (lo, hi), tol)?;
                            let id = built.curve(model, curve, location, tol)?;
                            data.add(EdgeRepr::Curve3d {
                                curve: id,
                                range: (lo, hi),
                                location: Location::identity(),
                            });
                        }
                        2 | 3 => {
                            let first = self.count()?;
                            let second = if kind == 3 {
                                let reversed = self.count()?;
                                let _continuity = self.word()?;
                                Some(reversed)
                            } else {
                                None
                            };
                            let surface = self.count()?;
                            let location = self.count()?;
                            let lo = self.number()?;
                            let hi = self.number()?;
                            let chart = |number: usize| {
                                number
                                    .checked_sub(1)
                                    .and_then(|at| built.pcurves.get(at))
                                    .copied()
                            };
                            for number in [Some(first), second].into_iter().flatten() {
                                held_to_period(
                                    &built.periodic_charts,
                                    "chart curve",
                                    number,
                                    (lo, hi),
                                    tol,
                                )?;
                            }
                            let (Some(curve), true, true) = (
                                chart(first),
                                second.is_none_or(|n| chart(n).is_some()),
                                (1..=built.surfaces.len()).contains(&surface),
                            ) else {
                                ogeom_bail!(
                                    Construction,
                                    "an edge names chart curve {first} on surface {surface}"
                                );
                            };
                            charts.push(StatedChart {
                                curves: (curve, second.and_then(chart)),
                                surface,
                                location,
                                range: (lo, hi),
                            });
                        }
                        4 => {
                            let _continuity = self.word()?;
                            for _ in 0..4 {
                                let _ = self.count()?;
                            }
                        }
                        5 => {
                            let _ = self.count()?;
                            let _ = self.count()?;
                        }
                        6 => {
                            for _ in 0..3 {
                                let _ = self.count()?;
                            }
                        }
                        7 => {
                            for _ in 0..4 {
                                let _ = self.count()?;
                            }
                        }
                        other => ogeom_bail!(
                            Construction,
                            "an edge representation of kind {other} is not one this reads"
                        ),
                    }
                }
                // Whether the curves agree is settled once the faces have
                // bound the edge's charts ([`agree_on_parameter`]).
                Record::Edge(Box::new(data), charts, same_parameter)
            }
            "Fa" => {
                let _natural = self.flag()?;
                let tolerance = self.number()?;
                let surface = self.count()?;
                let location = self.count()?;
                if self.peek() == Some("2") {
                    let _ = self.word()?;
                    let _triangulation = self.count()?;
                }
                let on = built.surface(model, surface.max(1), location, tol)?;
                Record::Face(
                    Box::new(FaceData {
                        surface: on,
                        location: Location::identity(),
                        tolerance: Tolerance::new_in(tolerance.max(tol.confusion()), model_tol)?,
                        natural_restriction: false,
                        triangulation: None,
                    }),
                    (surface.max(1), location),
                )
            }
            "Wi" => Record::Container(ShapeType::Wire),
            "Sh" => Record::Container(ShapeType::Shell),
            "So" => Record::Container(ShapeType::Solid),
            "CS" => Record::Container(ShapeType::CompSolid),
            "Co" => Record::Container(ShapeType::Compound),
            other => ogeom_bail!(Construction, "`{other}` is not a shape record this reads"),
        };

        // The flag word, which says nothing about the shape, then the
        // children.
        let _flags = self.word()?;
        let mut children = Vec::new();
        let mut written = Vec::new();
        while self.peek() != Some("*") {
            let (orientation, number, location) = self.reference()?;
            written.push((number, location));
            let Some(child) = pick(shapes, number, total) else {
                ogeom_bail!(
                    Construction,
                    "a record names subshape {number}, which is not above it"
                );
            };
            let sense = built.sense(&child, orientation);
            children.push(placed(child, built, location)?.composed(sense));
        }
        let _ = self.word()?;
        built.written.push(written);

        Ok(match data {
            Record::Vertex(data) => model.add_vertex(data),
            Record::Edge(data, charts, same_parameter) => {
                // The file may list an edge's end before its start; an edge
                // here holds its start first.
                children.sort_by_key(|v| v.orientation() != Orientation::Forward);
                let edge = model.add_edge(*data, &children)?;
                if !charts.is_empty() {
                    built.charts.insert(edge.node(), charts);
                }
                if same_parameter {
                    built.claimed.insert(edge.node());
                }
                edge
            }
            Record::Face(data, stated) => {
                // A wire the file places inside its face is rebuilt in the
                // face's own frame, its edges carrying the placement: what
                // reads a face's boundary takes the wire's frame for the
                // face's.
                let mut wires = Vec::with_capacity(children.len());
                for wire in children {
                    if wire.location().is_identity() {
                        wires.push(wire);
                        continue;
                    }
                    let edges = model.children_of(&wire.oriented(Orientation::Forward))?;
                    wires.push(model.add_wire(&edges)?.oriented(wire.orientation()));
                }
                built.bind_charts(model, stated, data.surface, &wires, tol)?;
                if built.turned(data.surface) {
                    let wires: Vec<Shape> = wires.iter().map(Shape::reversed).collect();
                    let face = model.add_face(*data, &wires)?;
                    built.turned_faces.insert(face.node());
                    face
                } else {
                    model.add_face(*data, &wires)?
                }
            }
            Record::Container(ShapeType::Wire) => {
                let walk = walked(model, &children)?;
                model.add_wire(walk.as_deref().unwrap_or(&children))?
            }
            Record::Container(ShapeType::Shell) => {
                let faces = children
                    .into_iter()
                    .map(|face| settled(model, built, face, tol))
                    .collect::<OgeomResult<Vec<_>>>()?;
                model.add_shell(&faces)?
            }
            Record::Container(ShapeType::Solid) => model.add_solid(&children)?,
            Record::Container(ShapeType::CompSolid) => model.add_compsolid(&children)?,
            Record::Container(_) => model.add_compound(&children)?,
        })
    }
}

/// What a record turned out to be, before its children are known.
enum Record {
    Vertex(VertexData),
    /// The edge, with the charts it states for the faces to bind and
    /// whether the file says its curves agree at each parameter.
    Edge(Box<EdgeData>, Vec<StatedChart>, bool),
    /// The face, with its surface and placement as the file numbers them.
    Face(Box<FaceData>, (usize, usize)),
    Container(ShapeType),
}

/// Whether an edge's curves are taken to agree at each parameter of its
/// range, which is what the same-parameter claim means: each chart, lifted
/// through its surface and carried where its use places it, within the
/// edge's tolerance of the curve in space, the two matched end to end.
///
/// Where a closed form shows it over the whole range ([`agree::proven`]),
/// they agree, whatever the file says. Where it does not, the claim is the
/// file's to make: an edge whose record says no is taken at its word, and
/// one whose record says yes is held to it at nine stations across the
/// range, any of which standing off refutes it. A station can show the
/// curves apart, never together. An edge left with no chart, its charts
/// bound by no face, has nothing here to show, and is as its record says.
fn agree_on_parameter(model: &Model, data: &EdgeData, claimed: bool, tol: Tolerances) -> bool {
    let charted = data
        .representations
        .iter()
        .any(|r| matches!(r, EdgeRepr::PCurve { .. } | EdgeRepr::Seam { .. }));
    if !charted {
        return claimed && data.curve3d().is_some();
    }
    // The record of a chart bound at a placement states it where the
    // edge's use there carries the curve; carried back, it is compared
    // with the curve where the edge holds it.
    let placements = |index: usize| -> Vec<Location> {
        vec![
            data.representations[index]
                .location()
                .map_or_else(Location::identity, Location::inverted),
        ]
    };
    // The proof, the dearer of the two, is asked only where the record and
    // the stations do not settle it.
    (claimed && !apart_at_stations(model, data, tol))
        || agree::proven(model, data, tol, &placements)
}

/// Whether one of nine stations across the edge's range, each read through
/// every chart the edge carries (both sides of a seam), stands a chart off
/// its curve in space by more than the edge's tolerance; or the edge has no
/// curve in space, or a station cannot be read.
fn apart_at_stations(model: &Model, data: &EdgeData, tol: Tolerances) -> bool {
    use ogeom_geom::Surface as _;
    let Some(EdgeRepr::Curve3d { curve, range, .. }) = data.curve3d() else {
        return true;
    };
    let Some(geometry) = model.geometry().curve(*curve) else {
        return true;
    };
    let allowed = data.tolerance.get().max(tol.confusion());
    for representation in &data.representations {
        let (charts, prange, surface) = match representation {
            EdgeRepr::PCurve {
                curve,
                range,
                surface,
                ..
            } => ([Some(*curve), None], *range, *surface),
            EdgeRepr::Seam {
                forward,
                reversed,
                range,
                surface,
                ..
            } => ([Some(*forward), Some(*reversed)], *range, *surface),
            _ => continue,
        };
        // A chart bound to the edge's use at a placement follows the curve
        // carried there.
        let Ok(moved) = representation
            .location()
            .map_or(Ok(Transform::IDENTITY), |l| l.composed(model.datums()))
        else {
            return true;
        };
        let Some(on) = model.geometry().surface(surface) else {
            return true;
        };
        for chart in charts.into_iter().flatten() {
            let Some(chart) = model.geometry().pcurve(chart) else {
                return true;
            };
            let off = |k: u32| {
                let f = f64::from(k) / 8.0;
                let t = (range.1 - range.0).mul_add(f, range.0);
                let pt = (prange.1 - prange.0).mul_add(f, prange.0);
                let (Ok(at), Ok(uv)) = (geometry.point_at(t, tol), chart.point_at(pt, tol)) else {
                    return true;
                };
                // A distance that is no number is no agreement.
                let within = |lifted: Point| {
                    let apart = lifted.distance(moved.apply(at));
                    apart.is_finite() && apart <= allowed
                };
                !on.point_at(uv.x, uv.y, tol).is_ok_and(within)
            };
            if (0..=8).any(off) {
                return true;
            }
        }
    }
    false
}
