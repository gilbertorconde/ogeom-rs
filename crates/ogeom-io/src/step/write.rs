//! Writing STEP: the document's products, assemblies, colours, B-rep and
//! construction geometry.
//!
//! The mirror of the reader, and deliberately written against the same
//! vocabulary: every entity this writer emits is one the reader parses, so
//! writing what was read and reading it back is the honest round-trip test.
//! AP214 edition 3 for the common vocabulary; AP242 edition 1 for datum
//! systems, tolerance modifiers and linked draughting models, and for a
//! document read from an AP242 file.
//!
//! Geometry is written in world coordinates: every face, edge and vertex is
//! transformed through its occurrence's own placement chain before it is
//! serialized, and shared nodes are deduplicated *per placement*: a prism's
//! bottom and top edge are one node at two locations, and the file needs
//! both. Surfaces the format has no analytic name for (extrusions,
//! revolutions) go out as their exact rational B-spline patches, so nothing
//! is fitted on the way out.
//!
//! An edge's pcurves go out with it, as the `PCURVE`s of a `SURFACE_CURVE`
//! (a `SEAM_CURVE` where one face's surface meets itself along it), wherever
//! the file's parameterizations are this kernel's own: the curve and the
//! surface written analytically or as the same spline, in right-handed
//! frames, under a placement that neither scales nor mirrors, and the pcurve
//! a line, a forward conic or a spline, restated over the curve's parameter
//! where the edge keeps it over a range of its own. Elsewhere the edge
//! carries its curve alone and a reader derives the pcurves.

use ogeom_core::FastMap;

use super::datums::{Parts, datum_keys};
use ogeom_core::{OgeomResult, Tolerances, ogeom_bail};
use ogeom_doc::{Document, ProductId, ProductKind};
use ogeom_geom::Curve2d as _;
use ogeom_geom::Curve3d as _;
use ogeom_geom::Surface as _;
use ogeom_geom::Transformable as _;
use ogeom_geom::{Curve, PlanarCurve, SurfaceGeometry};
use ogeom_math::{Frame, Handedness, Point, Point2, Transform, Vector};
use ogeom_topo::{EdgeRepr, Filter, Model, NodeData, Shape, ShapeType, SurfaceId, explore};
use std::collections::BTreeMap;
use std::fmt::Write as _;

/// Why `document` is written in AP242, if it is: it was read in AP242,
/// which it is written back in whatever it holds, or it holds what AP214
/// has no valid form of.
fn ap242_because(document: &Document) -> Option<String> {
    let views: Vec<&str> = document.views().iter().map(|v| v.name.as_str()).collect();
    ap242_reason(document.step_schema(), &views, document.pmi())
}

/// Why a document read in `schema`, holding the saved views `views` and
/// `pmi`, is written in AP242, if it is. Of several causes the one named
/// is the first by kind (the schema read, a view, a callout, a
/// tolerance's modifiers, its datum system, its kind or count of datums,
/// a dimension's values) and then by name, whatever order the document
/// holds them in.
pub(super) fn ap242_reason(
    schema: Option<&str>,
    views: &[&str],
    pmi: &ogeom_doc::Pmi,
) -> Option<String> {
    if let Some(schema) = schema.filter(|schema| {
        schema
            .get(..6)
            .is_some_and(|p| p.eq_ignore_ascii_case("AP242_"))
    }) {
        return Some(format!("the document was read in {schema}"));
    }
    let mut causes: Vec<(u8, &str, String)> = Vec::new();
    for view in views {
        causes.push((1, view, format!("it holds the saved view '{view}'")));
    }
    for callout in &pmi.callouts {
        let text = format!("it holds the callout '{}'", callout.name);
        causes.push((2, &callout.name, text));
    }
    for t in &pmi.tolerances {
        let (rank, why) = if !t.modifiers.is_empty() {
            (3, "states modifiers")
        } else if uses_datum_system(t) {
            (4, "references a datum system")
        } else if beyond_ap214_tolerance(t) {
            (5, "is one AP214 cannot state")
        } else {
            continue;
        };
        causes.push((rank, &t.name, format!("the tolerance '{}' {why}", t.name)));
    }
    for d in pmi.dimensions.iter().filter(|d| beyond_ap214_dimension(d)) {
        let text = format!("the dimension '{}' has values AP214 cannot state", d.name);
        causes.push((6, &d.name, text));
    }
    causes.into_iter().min().map(|(_, _, text)| text)
}

fn uses_datum_system(t: &ogeom_doc::GeometricTolerance) -> bool {
    !t.datums.is_empty()
        && (t.datum_system
            || t.datums
                .iter()
                .any(|d| !d.modifiers.is_empty() || d.label.contains('-')))
}

/// Write a document as a STEP exchange file.
///
/// Products become `PRODUCT` trees; parts carry their solids as
/// `MANIFOLD_SOLID_BREP`s in an `ADVANCED_BREP_SHAPE_REPRESENTATION`, and
/// their sheets (shells no solid owns, faces no shell owns) as
/// `SHELL_BASED_SURFACE_MODEL`s in a `MANIFOLD_SURFACE_SHAPE_REPRESENTATION`;
/// a part holding both carries both representations, related to each other.
/// A product's construction geometry goes in a geometrically bounded
/// wireframe representation (a surface among it: a geometrically bounded
/// surface one) related to the product's, each item named; a part holding
/// construction geometry and no body is that representation alone.
/// Assemblies become usage occurrences with their placements, a rigid one
/// as an item-defined transformation between axis placements and one that
/// scales or mirrors as a Cartesian transformation operator; colours
/// become styled items over the written solids, sheets and faces (a fill
/// style) and edges (a curve style). PMI anchors to the written faces and
/// edges through shape aspects.
/// A saved view retains its projection and window, or fits a parallel
/// window around the placed bodies and visible strokes if none was stated.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if a
/// shape's structure cannot be expressed: an instance placement whose scale
/// is not finite and positive, a solid with no shell, a part holding
/// wireframe (a wire, edge or vertex outside every face) or nothing at all,
/// a left-handed construction axis.
pub fn write_step(document: &Document, tol: Tolerances) -> OgeomResult<String> {
    NON_FINITE.with(|seen| seen.set(false));
    let mut writer = Writer {
        model: document.model(),
        entities: Vec::new(),
        points: FastMap::default(),
        directions: FastMap::default(),
        vertices: FastMap::default(),
        edges: FastMap::default(),
        written_nodes: Vec::new(),
        written_edges: Vec::new(),
        part_faces: Vec::new(),
        earlier_faces: FastMap::default(),
        faces_again: Vec::new(),
        curve_font: None,
        surface_curves: BTreeMap::new(),
        parametric_context: None,
        ratio_unit: None,
        ap242: false,
        ap242_because: String::new(),
        tol,
    };

    let pmi = document.pmi();
    let because = ap242_because(document);
    let ap242 = because.is_some();
    writer.ap242 = ap242;
    writer.ap242_because = because.unwrap_or_default();
    let (context, schema, year, oid) = if ap242 {
        (
            "managed model based 3d engineering",
            "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF",
            2014,
            "1 0 10303 442 1 1 4",
        )
    } else {
        (
            "automotive design",
            "AUTOMOTIVE_DESIGN",
            2010,
            "1 0 10303 214 3 1 1",
        )
    };
    let app = writer.entity(format!("APPLICATION_CONTEXT('{context}')"));
    writer.entity(format!(
        "APPLICATION_PROTOCOL_DEFINITION('international standard','{}',{year},#{app})",
        schema.to_ascii_lowercase()
    ));
    let lu = writer.entity("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))".into());
    let au = writer.entity("(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.))".into());
    let su = writer.entity("(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT())".into());
    let unc = writer.entity(format!(
        "UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.0E-06),#{lu},'distance_accuracy_value','')"
    ));
    let gctx = writer.entity(format!(
        "(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#{unc}))GLOBAL_UNIT_ASSIGNED_CONTEXT((#{lu},#{au},#{su}))REPRESENTATION_CONTEXT('Context','3D'))"
    ));
    let pctx = writer.entity(format!("PRODUCT_CONTEXT('',#{app},'mechanical')"));
    let pdctx = writer.entity(format!(
        "PRODUCT_DEFINITION_CONTEXT('part definition',#{app},'design')"
    ));

    // Products, in document order; every product gets its definition and its
    // shape representation before the assembly edges tie them together.
    let mut pd_of: FastMap<ProductId, u64> = FastMap::default();
    let mut sr_of: FastMap<ProductId, u64> = FastMap::default();
    // Each part's top-level representation items: what an instance's
    // colour overrides.
    let mut items_of: FastMap<ProductId, Vec<u64>> = FastMap::default();
    // Each part's bodies, in the order of its items.
    let mut bodies_of: FastMap<ProductId, Vec<ogeom_topo::Shape>> = FastMap::default();
    let mut anchor_pds: Option<(u64, u64)> = None;
    // Each written face and edge: the product definition shape of each
    // part holding it, in the order written, the representation holding it
    // there, and the entity it was written as, which that representation's
    // items reach.
    let mut owner: FastMap<ogeom_topo::TShapeId, Vec<(u64, u64, u64)>> = FastMap::default();
    // Each product's definition shape, by its place among the products.
    let mut pds_of: Vec<u64> = Vec::new();
    for (id, product) in document.products() {
        let name = escape(&product.name);
        let p = writer.entity(format!("PRODUCT('{name}','{name}','',(#{pctx}))"));
        let formation = writer.entity(format!("PRODUCT_DEFINITION_FORMATION('','',#{p})"));
        let pd = writer.entity(format!(
            "PRODUCT_DEFINITION('design','',#{formation},#{pdctx})"
        ));
        pd_of.insert(id, pd);

        let world = writer.frame(&Frame::WORLD);
        let construction: Vec<&ogeom_doc::Construction> = document.construction_of(id).collect();
        // Each piece of topology this part writes, as written, with the
        // representation whose items reach it.
        let mut held: Vec<(ogeom_topo::TShapeId, u64, u64)> = Vec::new();
        let sr = match &product.kind {
            ProductKind::Part { shape } => {
                // A part carrying construction geometry may hold no body.
                let bodies = if construction.is_empty() {
                    crate::bodies::bodies_of(writer.model, shape, "STEP", false)?
                } else {
                    crate::bodies::bodies_within(writer.model, shape, "STEP", false)?
                };
                let mark = |w: &Writer| {
                    (
                        w.written_nodes.len(),
                        w.written_edges.len(),
                        w.faces_again.len(),
                    )
                };
                let before_solids = mark(&writer);
                let mut solids = vec![world];
                for solid in &bodies.solids {
                    solids.push(writer.solid(solid)?);
                }
                let before_sheets = mark(&writer);
                let mut sheets = vec![world];
                for shell in &bodies.shells {
                    sheets.push(writer.surface_model(shell, false)?);
                }
                for face in &bodies.faces {
                    sheets.push(writer.surface_model(face, true)?);
                }
                // Solids go in a B-rep representation and sheets in a
                // surface one; a part with both names the B-rep and ties
                // the surface representation to it.
                let brep = (solids.len() > 1).then(|| {
                    let list = reference_list(&solids);
                    writer.entity(format!(
                        "ADVANCED_BREP_SHAPE_REPRESENTATION('{name}',({list}),#{gctx})"
                    ))
                });
                let surface = (sheets.len() > 1).then(|| {
                    let list = reference_list(&sheets);
                    writer.entity(format!(
                        "MANIFOLD_SURFACE_SHAPE_REPRESENTATION('{name}',({list}),#{gctx})"
                    ))
                });
                let after_sheets = mark(&writer);
                for (from, to, rep) in [
                    (before_solids, before_sheets, brep),
                    (before_sheets, after_sheets, surface),
                ] {
                    let Some(rep) = rep else { continue };
                    for &(node, written) in writer.written_nodes[from.0..to.0]
                        .iter()
                        .chain(&writer.written_edges[from.1..to.1])
                        .chain(&writer.faces_again[from.2..to.2])
                    {
                        held.push((node, written, rep));
                    }
                }
                let geometric = writer.construction(&construction, &name, gctx)?;
                items_of.insert(
                    id,
                    solids[1..].iter().chain(&sheets[1..]).copied().collect(),
                );
                bodies_of.insert(
                    id,
                    bodies
                        .solids
                        .iter()
                        .chain(&bodies.shells)
                        .chain(&bodies.faces)
                        .cloned()
                        .collect(),
                );
                let sr = match (brep, surface) {
                    (Some(brep), Some(surface)) => {
                        writer.entity(format!(
                            "SHAPE_REPRESENTATION_RELATIONSHIP('','',#{brep},#{surface})"
                        ));
                        brep
                    }
                    (Some(only), None) | (None, Some(only)) => only,
                    (None, None) => match geometric {
                        Some(only) => only,
                        None => ogeom_bail!(
                            Construction,
                            "a part's shape holds no solid, shell or face to write as STEP"
                        ),
                    },
                };
                if let Some(geometric) = geometric.filter(|&g| g != sr) {
                    writer.entity(format!(
                        "SHAPE_REPRESENTATION_RELATIONSHIP('','',#{sr},#{geometric})"
                    ));
                }
                sr
            }
            ProductKind::Assembly { .. } => {
                let sr =
                    writer.entity(format!("SHAPE_REPRESENTATION('{name}',(#{world}),#{gctx})"));
                if let Some(geometric) = writer.construction(&construction, &name, gctx)? {
                    writer.entity(format!(
                        "SHAPE_REPRESENTATION_RELATIONSHIP('','',#{sr},#{geometric})"
                    ));
                }
                sr
            }
        };
        sr_of.insert(id, sr);
        let pds = writer.entity(format!("PRODUCT_DEFINITION_SHAPE('','',#{pd})"));
        writer.entity(format!("SHAPE_DEFINITION_REPRESENTATION(#{pds},#{sr})"));
        pds_of.push(pds);
        if matches!(product.kind, ProductKind::Part { .. }) {
            if anchor_pds.is_none() {
                anchor_pds = Some((pds, sr));
            }
            // Each piece of this part's topology is the part's to anchor
            // PMI on.
            for (node, written, rep) in held {
                let holders = owner.entry(node).or_default();
                if !holders.iter().any(|h| h.0 == pds) {
                    holders.push((pds, rep, written));
                }
            }
        }
        writer.faces_again.clear();
        for (key, placement, id) in std::mem::take(&mut writer.part_faces) {
            writer
                .earlier_faces
                .entry(key)
                .or_default()
                .push((placement, id));
        }
    }

    writer.surface_curves()?;

    // Assembly edges: one usage occurrence per instance, its placement said
    // through the transformation between the parent's world frame and the
    // child's placement frame.
    let mut usage = 0_usize;
    let mut coloured_instances: Vec<(ProductId, u64, ogeom_doc::Colour)> = Vec::new();
    for (id, product) in document.products() {
        let ProductKind::Assembly { children } = &product.kind else {
            continue;
        };
        for instance in children {
            usage += 1;
            let designator = instance
                .name
                .clone()
                .unwrap_or_else(|| format!("occurrence-{usage}"));
            let designator = escape(&designator);
            let (parent_pd, child_pd) = (pd_of[&id], pd_of[&instance.product]);
            let (parent_sr, child_sr) = (sr_of[&id], sr_of[&instance.product]);
            let nauo = writer.entity(format!(
                "NEXT_ASSEMBLY_USAGE_OCCURRENCE('{designator}','{designator}','',#{parent_pd},#{child_pd},$)"
            ));
            // The location resolved through the model's own datum store: a
            // placed dummy shape shares the resolution path every traversal
            // uses.
            let at = location_transform(&instance.location, document.model())?;
            let idt = if rigid(&at) {
                let placed = writer.placement_frame(&at)?;
                let world = writer.frame(&Frame::WORLD);
                writer.entity(format!(
                    "ITEM_DEFINED_TRANSFORMATION('','',#{world},#{placed})"
                ))
            } else {
                writer.transformation_operator(&at)?
            };
            let rr = writer.entity(format!(
                "(REPRESENTATION_RELATIONSHIP('','',#{child_sr},#{parent_sr})REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#{idt})SHAPE_REPRESENTATION_RELATIONSHIP())"
            ));
            let pds = writer.entity(format!("PRODUCT_DEFINITION_SHAPE('','',#{nauo})"));
            writer.entity(format!(
                "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#{rr},#{pds})"
            ));
            if let Some(colour) = instance.colour {
                coloured_instances.push((instance.product, rr, colour));
            }
        }
    }

    // Colours: a styled item over every written entity whose node the
    // document colours, plus product colours carried by their solids. An
    // edge's colour is a curve style on each of its EDGE_CURVEs.
    let mut styled = Vec::new();
    let node_colours: FastMap<_, _> = document.colours().collect();
    // The written entities by node, each list in the order they were
    // written: a coloured product finds its own without walking them all.
    let written = std::mem::take(&mut writer.written_nodes);
    let mut by_node: FastMap<ogeom_topo::TShapeId, Vec<u64>> = FastMap::default();
    for &(node, step_id) in &written {
        by_node.entry(node).or_default().push(step_id);
    }
    // The styled item over each written entity, for an instance colour to
    // override.
    let mut style_of: FastMap<u64, u64> = FastMap::default();
    for &(node, step_id) in &written {
        if let Some(colour) = node_colours.get(&node) {
            let item = writer.styled_item(step_id, *colour);
            style_of.insert(step_id, item);
            styled.push(item);
        }
    }
    for (id, product) in document.products() {
        let Some(colour) = product.colour else {
            continue;
        };
        let ProductKind::Part { shape } = &product.kind else {
            continue;
        };
        if node_colours.contains_key(&shape.node()) {
            continue;
        }
        // The part's shape where it was written itself, else each body
        // written for it that has no colour of its own and a face without
        // one, which the colour shows on.
        let own = by_node.get(&shape.node()).map_or(&[][..], Vec::as_slice);
        let items = items_of.get(&id).map_or(&[][..], Vec::as_slice);
        let bodies = bodies_of.get(&id).map_or(&[][..], Vec::as_slice);
        let painted: Vec<u64> = if own.is_empty() {
            let mut painted = Vec::new();
            for (&item, body) in items.iter().zip(bodies) {
                if style_of.contains_key(&item) || node_colours.contains_key(&body.node()) {
                    continue;
                }
                let faces = explore(writer.model, body, Filter::OfType(ShapeType::Face))?;
                if faces.iter().any(|f| !node_colours.contains_key(&f.node())) {
                    painted.push(item);
                }
            }
            painted
        } else {
            own.to_vec()
        };
        for step_id in painted {
            let item = writer.styled_item(step_id, colour);
            style_of.entry(step_id).or_insert(item);
            styled.push(item);
        }
    }
    writer.written_nodes = written;
    let edges = std::mem::take(&mut writer.written_edges);
    for &(node, step_id) in &edges {
        if let Some(colour) = node_colours.get(&node) {
            styled.push(writer.curve_styled_item(step_id, *colour));
        }
    }
    writer.written_edges = edges;
    // An instance's colour: a context-dependent overriding style over each
    // representation item of every part under it, in the context of the
    // instance's representation relationship. An item without a style of
    // its own is first given a null one to override.
    for (product, rr, colour) in coloured_instances {
        for part in parts_under(document, product) {
            for &item in items_of.get(&part).map_or(&[][..], Vec::as_slice) {
                let over = match style_of.get(&item) {
                    Some(&style) => style,
                    None => {
                        let style = writer.null_styled_item(item);
                        style_of.insert(item, style);
                        styled.push(style);
                        style
                    }
                };
                styled.push(writer.overriding_styled_item(item, colour, over, rr));
            }
        }
    }
    if !styled.is_empty() {
        let list = styled
            .iter()
            .map(|i| format!("#{i}"))
            .collect::<Vec<_>>()
            .join(",");
        writer.entity(format!(
            "MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION('',({list}),#{gctx})"
        ));
    }

    // Semantic PMI: datums first, so tolerances can reference their letters.
    if !pmi.is_empty() || !document.views().is_empty() {
        let Some((pds, absr)) = anchor_pds else {
            ogeom_bail!(
                Construction,
                "PMI needs at least one part to anchor its aspects to"
            );
        };
        writer.pmi(document, (pds, absr), &owner, &pds_of, (lu, au, gctx))?;
    }

    let mut out = String::new();
    out.push_str("ISO-10303-21;\nHEADER;\n");
    out.push_str("FILE_DESCRIPTION(('written by ogeom'),'2;1');\n");
    out.push_str("FILE_NAME('','',('ogeom'),('ogeom'),'ogeom','ogeom','');\n");
    let _ = writeln!(out, "FILE_SCHEMA(('{schema} {{ {oid} }}'));");
    out.push_str("ENDSEC;\nDATA;\n");
    for (i, entity) in writer.entities.iter().enumerate() {
        let _ = writeln!(out, "#{}={entity};", i + 1);
    }
    out.push_str("ENDSEC;\nEND-ISO-10303-21;\n");
    if NON_FINITE.with(std::cell::Cell::get) {
        ogeom_bail!(
            Construction,
            "the model holds a number that is not finite, which a STEP file cannot state"
        );
    }
    Ok(out)
}

std::thread_local! {
    /// Set when [`real`] meets a value Part 21 has no spelling for, so the
    /// write refuses rather than emit a file no reader accepts.
    static NON_FINITE: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// The state of one write: the entity buffer and the per-placement caches.
struct Writer<'a> {
    model: &'a Model,
    entities: Vec<String>,
    points: FastMap<[u64; 3], u64>,
    directions: FastMap<[u64; 3], u64>,
    /// Vertex occurrences by node and world position bits.
    vertices: FastMap<(ogeom_topo::TShapeId, [u64; 3]), u64>,
    /// Edge occurrences by node and placement bits.
    edges: FastMap<(ogeom_topo::TShapeId, [u64; 3]), u64>,
    /// Every solid and face written, with its entity id: the hooks colours
    /// attach to.
    written_nodes: Vec<(ogeom_topo::TShapeId, u64)>,
    /// Every `EDGE_CURVE` written, with its edge node: one per placement
    /// of the edge.
    written_edges: Vec<(ogeom_topo::TShapeId, u64)>,
    /// The faces the part being written has written, by node and sense,
    /// with their placement and entity id.
    part_faces: Vec<((ogeom_topo::TShapeId, bool), Transform, u64)>,
    /// The faces earlier parts wrote: a face another part holds too is
    /// written once, and both parts' shells name it, so reading the file
    /// finds it on both.
    earlier_faces: FastMap<(ogeom_topo::TShapeId, bool), Vec<(Transform, u64)>>,
    /// The faces the part being written names that an earlier part wrote.
    faces_again: Vec<(ogeom_topo::TShapeId, u64)>,
    /// The one curve font every edge style shares, once written.
    curve_font: Option<u64>,
    /// Every `EDGE_CURVE` written, by its entity id, with the pcurves its
    /// faces gave it; rewritten over a surface curve once all are known.
    surface_curves: BTreeMap<u64, EdgeCurve>,
    /// The parameter-space context every pcurve's representation shares.
    parametric_context: Option<u64>,
    /// The dimensionless unit every ratio and count measure names, once
    /// written.
    ratio_unit: Option<u64>,
    /// Whether the file is written as AP242 rather than AP214.
    ap242: bool,
    /// What made the file AP242, for a refusal AP242 alone makes.
    ap242_because: String,
    tol: Tolerances,
}

/// An `EDGE_CURVE` as written, and the pcurves its faces hold on it.
struct EdgeCurve {
    from: u64,
    to: u64,
    curve: u64,
    /// The edge's range on its curve.
    range: (f64, f64),
    /// Whether the curve went out in this kernel's own parameterization,
    /// so a pcurve over the same range means the same points to a reader.
    exact: bool,
    /// Per face surface entity, its pcurves (one, or a seam's two) and
    /// how their parameter follows the curve's.
    pcurves: Vec<(u64, Vec<PlanarCurve>, Pace)>,
}

/// How a pcurve's parameter follows its edge's curve's: `shift + scale * t`
/// at the curve's `t`. An edge may state its pcurve over a range of its
/// own, the two related this way.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Pace {
    scale: f64,
    shift: f64,
}

impl Pace {
    const SAME: Self = Self {
        scale: 1.0,
        shift: 0.0,
    };

    /// The pace taking the curve's range onto the pcurve's, the same one
    /// where the two agree.
    fn between(curve: (f64, f64), pcurve: (f64, f64), slack: f64) -> Option<Self> {
        if (curve.0 - pcurve.0).abs() <= slack && (curve.1 - pcurve.1).abs() <= slack {
            return Some(Self::SAME);
        }
        let scale = (pcurve.1 - pcurve.0) / (curve.1 - curve.0);
        let shift = scale.mul_add(-curve.0, pcurve.0);
        (scale.is_finite() && shift.is_finite() && scale > 0.0).then_some(Self { scale, shift })
    }
}

impl Writer<'_> {
    fn entity(&mut self, text: String) -> u64 {
        self.entities.push(text);
        self.entities.len() as u64
    }

    fn point(&mut self, p: Point) -> u64 {
        let key = [p.x.to_bits(), p.y.to_bits(), p.z.to_bits()];
        if let Some(&id) = self.points.get(&key) {
            return id;
        }
        let id = self.entity(format!(
            "CARTESIAN_POINT('',({},{},{}))",
            real(p.x),
            real(p.y),
            real(p.z)
        ));
        self.points.insert(key, id);
        id
    }

    fn direction(&mut self, v: Vector) -> u64 {
        let key = [v.x.to_bits(), v.y.to_bits(), v.z.to_bits()];
        if let Some(&id) = self.directions.get(&key) {
            return id;
        }
        let id = self.entity(format!(
            "DIRECTION('',({},{},{}))",
            real(v.x),
            real(v.y),
            real(v.z)
        ));
        self.directions.insert(key, id);
        id
    }

    fn frame(&mut self, frame: &Frame) -> u64 {
        self.named_frame(frame, "")
    }

    fn named_frame(&mut self, frame: &Frame, name: &str) -> u64 {
        let origin = self.point(frame.origin());
        let z = self.direction(frame.z().vector());
        let x = self.direction(frame.x().vector());
        self.entity(format!("AXIS2_PLACEMENT_3D('{name}',#{origin},#{z},#{x})"))
    }

    /// A conic's frame: its centre, its `x`, and the axis `x × y`. A conic
    /// is its centre and its `x` and `y` axes, and a reader takes `y` as
    /// `z × x`; a frame a mirror left-handed would hand it `-y` and run the
    /// curve the other way round.
    fn conic_frame(&mut self, frame: &Frame) -> u64 {
        let origin = self.point(frame.origin());
        let z = self.direction(frame.x().vector().cross(frame.y().vector()));
        let x = self.direction(frame.x().vector());
        self.entity(format!("AXIS2_PLACEMENT_3D('',#{origin},#{z},#{x})"))
    }

    /// A placement that scales or mirrors as the transformation operator
    /// stating it, `p -> origin + scale (p.x u1 + p.y u2 + p.z u3)`: the
    /// axes are the images of the world's, `u2` against `u3 x u1` where the
    /// placement mirrors, and an axis placement between frames, which is
    /// rigid, cannot say it.
    fn transformation_operator(&mut self, at: &Transform) -> OgeomResult<u64> {
        let scale = at.scale_factor().abs();
        if !scale.is_finite() || scale <= 0.0 {
            ogeom_bail!(
                Construction,
                "an instance placement of scale {scale} places nothing STEP can state"
            );
        }
        let axis = |v: Vector| at.apply_vector(v) * (1.0 / scale);
        let u1 = self.direction(axis(Vector::new(1.0, 0.0, 0.0)));
        let u2 = self.direction(axis(Vector::new(0.0, 1.0, 0.0)));
        let u3 = self.direction(axis(Vector::new(0.0, 0.0, 1.0)));
        let origin = self.point(at.apply(Point::ORIGIN));
        Ok(self.entity(format!(
            "CARTESIAN_TRANSFORMATION_OPERATOR_3D('','','',#{u1},#{u2},#{origin},{},#{u3})",
            real(scale)
        )))
    }

    /// A rigid transform as the frame it carries the world onto.
    fn placement_frame(&mut self, at: &Transform) -> OgeomResult<u64> {
        let origin = at.apply(Point::ORIGIN);
        let z = at.apply_vector(Vector::new(0.0, 0.0, 1.0));
        let x = at.apply_vector(Vector::new(1.0, 0.0, 0.0));
        let frame = Frame::new(
            origin,
            ogeom_math::Direction::new(z, self.tol)?,
            ogeom_math::Direction::new(x, self.tol)?,
            self.tol,
        )
        .map_err(|_| {
            ogeom_core::ogeom_err!(
                Construction,
                "an instance placement is not rigid; STEP cannot state it"
            )
        })?;
        Ok(self.frame(&frame))
    }

    /// A sheet as a `SHELL_BASED_SURFACE_MODEL` of one shell: a free shell
    /// as an `OPEN_SHELL`, or a `CLOSED_SHELL` when it closes, and a lone
    /// face (`lone`) as an `OPEN_SHELL` of that face alone.
    fn surface_model(&mut self, sheet: &Shape, lone: bool) -> OgeomResult<u64> {
        let faces = if lone {
            vec![sheet.clone()]
        } else {
            self.model.ordered_children_of(sheet)?
        };
        if faces.is_empty() {
            ogeom_bail!(Construction, "a shell with no face cannot be written");
        }
        let keyword = if !lone && ogeom_algo::is_shell_closed(self.model, sheet)? {
            "CLOSED_SHELL"
        } else {
            "OPEN_SHELL"
        };
        let mut ids = Vec::with_capacity(faces.len());
        for face in &faces {
            ids.push(self.face(face)?);
        }
        let list = reference_list(&ids);
        let shell = self.entity(format!("{keyword}('',({list}))"));
        let model = self.entity(format!("SHELL_BASED_SURFACE_MODEL('',(#{shell}))"));
        if !lone {
            self.written_nodes.push((sheet.node(), model));
        }
        Ok(model)
    }

    /// A solid, with its voids when it has any: the first shell is the
    /// outer boundary, and each further shell bounds a cavity. A void is
    /// written as the standard names it, a closed shell facing out of the
    /// cavity used the other way round, which leaves every face of the
    /// solid facing away from the material.
    fn solid(&mut self, solid: &Shape) -> OgeomResult<u64> {
        let shells = explore(self.model, solid, Filter::OfType(ShapeType::Shell))?;
        let Some((outer, voids)) = shells.split_first() else {
            ogeom_bail!(Construction, "a solid with no shell cannot be written");
        };
        let shell_id = self.closed_shell(outer, false)?;
        let msb = if voids.is_empty() {
            self.entity(format!("MANIFOLD_SOLID_BREP('',#{shell_id})"))
        } else {
            let mut uses = Vec::with_capacity(voids.len());
            for void in voids {
                let own = self.closed_shell(void, true)?;
                uses.push(self.entity(format!("ORIENTED_CLOSED_SHELL('',*,#{own},.F.)")));
            }
            let list = uses
                .iter()
                .map(|i| format!("#{i}"))
                .collect::<Vec<_>>()
                .join(",");
            self.entity(format!("BREP_WITH_VOIDS('',#{shell_id},({list}))"))
        };
        self.written_nodes.push((solid.node(), msb));
        Ok(msb)
    }

    /// A shell's faces as a `CLOSED_SHELL`, each turned when `turned`.
    fn closed_shell(&mut self, shell: &Shape, turned: bool) -> OgeomResult<u64> {
        let mut faces = Vec::new();
        for face in self.model.ordered_children_of(shell)? {
            let face = if turned { face.reversed() } else { face };
            faces.push(self.face(&face)?);
        }
        let list = faces
            .iter()
            .map(|i| format!("#{i}"))
            .collect::<Vec<_>>()
            .join(",");
        Ok(self.entity(format!("CLOSED_SHELL('',({list}))")))
    }

    fn face(&mut self, face: &Shape) -> OgeomResult<u64> {
        let placement = face.transform(self.model.datums())?;
        let key = (
            face.node(),
            face.orientation() == ogeom_topo::Orientation::Reversed,
        );
        if let Some(&(_, id)) = self
            .earlier_faces
            .get(&key)
            .and_then(|written| written.iter().find(|(at, _)| *at == placement))
        {
            self.faces_again.push((face.node(), id));
            return Ok(id);
        }
        let (surface, held) = {
            let Some(node) = self.model.node(face) else {
                ogeom_bail!(Dangling, "face is not in this model");
            };
            let NodeData::Face(data) = node.data() else {
                ogeom_bail!(Construction, "face node holds no face data");
            };
            let Some(surface) = self.model.geometry().surface(data.surface) else {
                ogeom_bail!(Dangling, "face refers to a surface not in this model");
            };
            (
                surface.clone().transformed(&placement, self.tol)?,
                data.surface,
            )
        };
        let surface_id = self.surface(&surface)?;
        // The face's pcurves mean the same points in the file only where
        // the surface's parameters do.
        let chart = (rigid(&placement) && surface_states_parameters(&surface))
            .then_some((held, surface_id));

        // Each loop walked under the face's sense, in the order the face
        // stores them: the outer one first, which the walk of a reversed
        // face lists last. A loop keeps the face's interior on its left
        // about the side the face faces, and a mirroring placement walks it
        // the other way round: its bound then says so.
        let along = if placement.preserves_handedness() {
            ".T."
        } else {
            ".F."
        };
        let wires = self.model.children_of(face)?;
        // How many times the face walks each edge: a seam edge walked once
        // bounds the face on one side of its surface's seam only.
        let mut uses: FastMap<ogeom_topo::TShapeId, usize> = FastMap::default();
        for wire in &wires {
            for edge in self.model.ordered_children_of(wire)? {
                *uses.entry(edge.node()).or_default() += 1;
            }
        }
        let mut bounds = Vec::new();
        for (index, wire) in wires.iter().enumerate() {
            let keyword = if index == 0 {
                "FACE_OUTER_BOUND"
            } else {
                "FACE_BOUND"
            };
            let loop_id = self.wire(wire, chart, &uses)?;
            bounds.push(self.entity(format!("{keyword}('',#{loop_id},{along})")));
        }
        let list = bounds
            .iter()
            .map(|i| format!("#{i}"))
            .collect::<Vec<_>>()
            .join(",");
        // The face faces its surface's normal as the file states it, unless
        // the placement or the file turned that normal against the face's
        // own (see `turned_in_file`).
        let forward = face.orientation() != ogeom_topo::Orientation::Reversed;
        let turned =
            crate::bodies::turned_in_file(&placement, crate::bodies::restates(&surface, true));
        let sense = if forward == turned { ".F." } else { ".T." };
        let id = self.entity(format!("ADVANCED_FACE('',({list}),#{surface_id},{sense})"));
        self.written_nodes.push((face.node(), id));
        self.part_faces.push((key, placement, id));
        Ok(id)
    }

    /// A wire as an `EDGE_LOOP`, or a `VERTEX_LOOP` when every edge in it is
    /// degenerate: a pole or an apex has no curve to serialize, and STEP's
    /// own spelling for it is the loop of one vertex. Each edge's pcurve on
    /// `chart`, the face's surface and its entity, is noted for its edge.
    fn wire(
        &mut self,
        wire: &Shape,
        chart: Option<(SurfaceId, u64)>,
        uses: &FastMap<ogeom_topo::TShapeId, usize>,
    ) -> OgeomResult<u64> {
        let children = self.model.ordered_children_of(wire)?;
        let degenerate = |edge: &Shape| {
            self.model
                .node(edge)
                .and_then(|n| n.data().as_edge())
                .is_some_and(|d| d.degenerate)
        };
        if !children.is_empty() && children.iter().all(degenerate) {
            let edge = &children[0];
            let Some(vertex) = self.model.children_of(edge)?.first().cloned() else {
                ogeom_bail!(Construction, "a degenerate edge has no vertex");
            };
            let vertex_id = self.vertex(&vertex, &edge.transform(self.model.datums())?)?;
            return Ok(self.entity(format!("VERTEX_LOOP('',#{vertex_id})")));
        }
        let mut oriented = Vec::new();
        for (k, edge) in children.iter().enumerate() {
            if degenerate(edge) {
                continue;
            }
            let edge_id = self.edge(edge)?;
            if let Some(chart) = chart {
                let side = if uses.get(&edge.node()).copied().unwrap_or(0) == 1 {
                    let n = children.len();
                    let neighbours = (&children[(k + n - 1) % n], &children[(k + 1) % n]);
                    self.seam_side_walked(edge, neighbours, chart.0)
                } else {
                    None
                };
                self.note_pcurves(edge, edge_id, chart, side);
            }
            let sense = if edge.orientation() == ogeom_topo::Orientation::Reversed {
                ".F."
            } else {
                ".T."
            };
            oriented.push(self.entity(format!("ORIENTED_EDGE('',*,*,#{edge_id},{sense})")));
        }
        let list = oriented
            .iter()
            .map(|i| format!("#{i}"))
            .collect::<Vec<_>>()
            .join(",");
        Ok(self.entity(format!("EDGE_LOOP('',({list}))")))
    }

    fn edge(&mut self, edge: &Shape) -> OgeomResult<u64> {
        let placement = edge.transform(self.model.datums())?;
        let key = (edge.node(), transform_bits(&placement));
        if let Some(&id) = self.edges.get(&key) {
            return Ok(id);
        }
        let (curve, range) = {
            let Some(node) = self.model.node(edge) else {
                ogeom_bail!(Dangling, "edge is not in this model");
            };
            let Some(data) = node.data().as_edge() else {
                ogeom_bail!(Construction, "edge node holds no edge data");
            };
            let Some(EdgeRepr::Curve3d { curve, range, .. }) = data.curve3d() else {
                ogeom_bail!(Construction, "an edge with no curve cannot be written");
            };
            let Some(geometry) = self.model.geometry().curve(*curve) else {
                ogeom_bail!(Dangling, "curve is not in this model");
            };
            (geometry.clone().transformed(&placement, self.tol)?, *range)
        };
        let exact = curve_states_parameter(&curve);
        let curve_id = self.curve(&curve, range)?;
        let vertices = self.model.children_of(edge)?;
        let (from, to) = match vertices.len() {
            0 => ogeom_bail!(Construction, "an edge with no vertices cannot be written"),
            1 => (vertices[0].clone(), vertices[0].clone()),
            _ => (vertices[0].clone(), vertices[vertices.len() - 1].clone()),
        };
        // Each vertex's own composed placement, not the edge's: children_of
        // already folds the edge's chain in, and an instanced vertex adds a
        // hop of its own that the edge's placement alone would drop.
        let from_placement = from.transform(self.model.datums())?;
        let to_placement = to.transform(self.model.datums())?;
        let from_id = self.vertex(&from, &from_placement)?;
        let to_id = self.vertex(&to, &to_placement)?;
        let id = self.entity(format!(
            "EDGE_CURVE('',#{from_id},#{to_id},#{curve_id},.T.)"
        ));
        self.edges.insert(key, id);
        self.written_edges.push((edge.node(), id));
        self.surface_curves.insert(
            id,
            EdgeCurve {
                from: from_id,
                to: to_id,
                curve: curve_id,
                range,
                exact,
                pcurves: Vec::new(),
            },
        );
        Ok(id)
    }

    /// Which of a seam edge's two pcurves on surface `held` a face walking
    /// it once uses: the one whose ends, walked as the face walks the edge,
    /// meet the ends of the edges before and after it in the ring (`true`
    /// for its forward pcurve). `None` where `edge` holds no seam there or
    /// neither neighbour states a single pcurve to read the joints off.
    fn seam_side_walked(
        &self,
        edge: &Shape,
        (before, after): (&Shape, &Shape),
        held: SurfaceId,
    ) -> Option<bool> {
        let walked = |shape: &Shape, id: ogeom_topo::PCurveId, range: (f64, f64)| {
            let pcurve = self.model.geometry().pcurve(id)?;
            let (a, b) = (
                pcurve.point_at(range.0, self.tol).ok()?,
                pcurve.point_at(range.1, self.tol).ok()?,
            );
            Some(
                if shape.orientation() == ogeom_topo::Orientation::Reversed {
                    (b, a)
                } else {
                    (a, b)
                },
            )
        };
        let single = |shape: &Shape| -> Option<(Point2, Point2)> {
            let data = self.model.node(shape)?.data().as_edge()?;
            match data.pcurve_for(held, shape.location()) {
                Some(EdgeRepr::PCurve { curve, range, .. }) => walked(shape, *curve, *range),
                _ => None,
            }
        };
        let data = self.model.node(edge)?.data().as_edge()?;
        let Some(EdgeRepr::Seam {
            forward,
            reversed,
            range,
            ..
        }) = data.pcurve_for(held, edge.location())
        else {
            return None;
        };
        let (prior, next) = (single(before), single(after));
        if prior.is_none() && next.is_none() {
            return None;
        }
        let miss = |id: ogeom_topo::PCurveId| -> Option<f64> {
            let (start, end) = walked(edge, id, *range)?;
            Some(
                prior.map_or(0.0, |(_, e)| e.distance(start))
                    + next.map_or(0.0, |(s, _)| end.distance(s)),
            )
        };
        let (on_forward, on_reversed) = (miss(*forward)?, miss(*reversed)?);
        (on_forward != on_reversed).then_some(on_forward < on_reversed)
    }

    /// Note the pcurves `edge` holds on a face's surface, the surface and
    /// the entity written for it, where they state the edge over its own
    /// range in a form the file carries exactly. Of a seam the face walks
    /// once, only the side `side` names (see [`Self::seam_side_walked`]):
    /// a `SEAM_CURVE` states an edge a face walks twice, and a reader
    /// handed both sides for one walk may take the wrong one.
    fn note_pcurves(
        &mut self,
        edge: &Shape,
        edge_id: u64,
        (held, surface_id): (SurfaceId, u64),
        side: Option<bool>,
    ) {
        let Some(record) = self.surface_curves.get_mut(&edge_id) else {
            return;
        };
        if !record.exact || record.pcurves.iter().any(|(s, ..)| *s == surface_id) {
            return;
        }
        let Some(data) = self.model.node(edge).and_then(|n| n.data().as_edge()) else {
            return;
        };
        let (ids, range) = match data.pcurve_for(held, edge.location()) {
            Some(EdgeRepr::PCurve { curve, range, .. }) => (vec![*curve], *range),
            Some(EdgeRepr::Seam {
                forward,
                reversed,
                range,
                ..
            }) => match side {
                Some(true) => (vec![*forward], *range),
                Some(false) => (vec![*reversed], *range),
                None => (vec![*forward, *reversed], *range),
            },
            _ => return,
        };
        let Some(pace) = Pace::between(record.range, range, self.tol.parametric()) else {
            return;
        };
        let mut curves = Vec::with_capacity(ids.len());
        for id in ids {
            match self.model.geometry().pcurve(id) {
                Some(pcurve) if planar_stated(pcurve, pace) => curves.push(pcurve.clone()),
                _ => return,
            }
        }
        record.pcurves.push((surface_id, curves, pace));
    }

    /// Every written edge that gathered pcurves, rewritten over a
    /// `SURFACE_CURVE` carrying them, or a `SEAM_CURVE` where its two lie
    /// on one face's surface. The `EDGE_CURVE` keeps its entity id, so
    /// whatever already refers to it still does.
    fn surface_curves(&mut self) -> OgeomResult<()> {
        let records = std::mem::take(&mut self.surface_curves);
        for (edge_id, record) in &records {
            let count: usize = record.pcurves.iter().map(|(_, c, _)| c.len()).sum();
            let keyword = match (record.pcurves.len(), count) {
                (1, 2) => "SEAM_CURVE",
                (1, 1) | (2, 2) => "SURFACE_CURVE",
                _ => continue,
            };
            let mut uses = Vec::with_capacity(count);
            for (surface_id, curves, pace) in &record.pcurves {
                for curve in curves {
                    let planar = self.planar_curve(curve, *pace)?;
                    let context = self.parametric_context();
                    let definition = self.entity(format!(
                        "DEFINITIONAL_REPRESENTATION('',(#{planar}),#{context})"
                    ));
                    uses.push(self.entity(format!("PCURVE('',#{surface_id},#{definition})")));
                }
            }
            let list = reference_list(&uses);
            let curve = self.entity(format!(
                "{keyword}('',#{},({list}),.PCURVE_S1.)",
                record.curve
            ));
            let (from, to) = (record.from, record.to);
            let Some(text) = usize::try_from(*edge_id)
                .ok()
                .and_then(|i| i.checked_sub(1))
                .and_then(|i| self.entities.get_mut(i))
            else {
                ogeom_bail!(Construction, "an edge entity was lost before its pcurves");
            };
            *text = format!("EDGE_CURVE('',#{from},#{to},#{curve},.T.)");
        }
        self.surface_curves = records;
        Ok(())
    }

    /// The context a pcurve's representation lives in: two dimensions of
    /// a surface's parameters.
    fn parametric_context(&mut self) -> u64 {
        if let Some(id) = self.parametric_context {
            return id;
        }
        let id = self.entity(
            "(GEOMETRIC_REPRESENTATION_CONTEXT(2)PARAMETRIC_REPRESENTATION_CONTEXT()REPRESENTATION_CONTEXT('2D SPACE',''))".into(),
        );
        self.parametric_context = Some(id);
        id
    }

    fn point2(&mut self, p: Point2) -> u64 {
        self.entity(format!("CARTESIAN_POINT('',({},{}))", real(p.x), real(p.y)))
    }

    fn direction2(&mut self, v: ogeom_math::Vector2) -> u64 {
        self.entity(format!("DIRECTION('',({},{}))", real(v.x), real(v.y)))
    }

    fn placement2(&mut self, frame: &ogeom_math::Frame2) -> u64 {
        let origin = self.point2(frame.origin());
        let x = self.direction2(frame.x().vector());
        self.entity(format!("AXIS2_PLACEMENT_2D('',#{origin},#{x})"))
    }

    /// A pcurve [`planar_stated`] admits, over its edge's curve's
    /// parameter: at the curve's `t`, the pcurve's point at `pace`'s image
    /// of `t`.
    fn planar_curve(&mut self, curve: &PlanarCurve, pace: Pace) -> OgeomResult<u64> {
        match curve {
            PlanarCurve::Line(line) => {
                let axis = line.axis();
                let direction = axis.direction.vector();
                let origin = self.point2(axis.location + direction * pace.shift);
                let d = self.direction2(direction);
                let vector = self.entity(format!("VECTOR('',#{d},{})", real(pace.scale)));
                Ok(self.entity(format!("LINE('',#{origin},#{vector})")))
            }
            PlanarCurve::Circle(c) => {
                let circle = c.circle();
                let frame = self.placement2(&circle.frame());
                Ok(self.entity(format!("CIRCLE('',#{frame},{})", real(circle.radius()))))
            }
            PlanarCurve::Ellipse(e) => {
                let ellipse = e.ellipse();
                let frame = self.placement2(&ellipse.frame());
                Ok(self.entity(format!(
                    "ELLIPSE('',#{frame},{},{})",
                    real(ellipse.major_radius()),
                    real(ellipse.minor_radius())
                )))
            }
            PlanarCurve::BSpline(b) => {
                let control: Vec<String> = b
                    .control_points()
                    .iter()
                    .map(|c| {
                        let p = Point2::from_vector(c.scaled.to_vector() / c.weight);
                        format!("#{}", self.point2(p))
                    })
                    .collect();
                let (mults, knots) = compress_knots(b.knots().knots());
                let knots: Vec<f64> = if pace == Pace::SAME {
                    knots
                } else {
                    knots
                        .iter()
                        .map(|k| (k - pace.shift) / pace.scale)
                        .collect()
                };
                let degree = b.knots().degree();
                let control = control.join(",");
                let mults = mults
                    .iter()
                    .map(ToString::to_string)
                    .collect::<Vec<_>>()
                    .join(",");
                let knots = knots.iter().map(|k| real(*k)).collect::<Vec<_>>().join(",");
                if b.is_rational() {
                    let weights = b
                        .control_points()
                        .iter()
                        .map(|c| real(c.weight))
                        .collect::<Vec<_>>()
                        .join(",");
                    Ok(self.entity(format!(
                        "(BOUNDED_CURVE()B_SPLINE_CURVE({degree},({control}),.UNSPECIFIED.,.F.,.F.)B_SPLINE_CURVE_WITH_KNOTS(({mults}),({knots}),.UNSPECIFIED.)CURVE()GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_CURVE(({weights}))REPRESENTATION_ITEM(''))"
                    )))
                } else {
                    Ok(self.entity(format!(
                        "B_SPLINE_CURVE_WITH_KNOTS('',{degree},({control}),.UNSPECIFIED.,.F.,.F.,({mults}),({knots}),.UNSPECIFIED.)"
                    )))
                }
            }
            PlanarCurve::Trimmed(t) => self.planar_curve(t.basis(), pace),
            PlanarCurve::Hyperbola(_) | PlanarCurve::Offset(_) | PlanarCurve::Trig(_) => {
                ogeom_bail!(
                    Construction,
                    "a pcurve with no exact spelling in the file was admitted"
                )
            }
        }
    }

    fn vertex(&mut self, vertex: &Shape, placement: &Transform) -> OgeomResult<u64> {
        let Some(data) = self.model.node(vertex).and_then(|n| n.data().as_vertex()) else {
            ogeom_bail!(Construction, "vertex node holds no vertex data");
        };
        let at = placement.apply(data.point);
        let key = (
            vertex.node(),
            [at.x.to_bits(), at.y.to_bits(), at.z.to_bits()],
        );
        if let Some(&id) = self.vertices.get(&key) {
            return Ok(id);
        }
        let point = self.point(at);
        let id = self.entity(format!("VERTEX_POINT('',#{point})"));
        self.vertices.insert(key, id);
        Ok(id)
    }

    /// A curve for an `EDGE_CURVE`: the analytic spelling where STEP has
    /// one, the exact B-spline conversion where it does not.
    fn curve(&mut self, curve: &Curve, range: (f64, f64)) -> OgeomResult<u64> {
        match curve {
            Curve::Line(line) => {
                let axis = line.axis();
                let origin = self.point(axis.location);
                let d = self.direction(axis.direction.vector());
                let vector = self.entity(format!("VECTOR('',#{d},1.0)"));
                Ok(self.entity(format!("LINE('',#{origin},#{vector})")))
            }
            // A circle or ellipse running backwards goes out as its forward
            // spelling: STEP's runs counter-clockwise about its axis.
            Curve::Circle(c) => {
                let circle = c.forward(self.tol)?.circle();
                let frame = self.conic_frame(&circle.frame());
                Ok(self.entity(format!("CIRCLE('',#{frame},{})", real(circle.radius()))))
            }
            Curve::Ellipse(el) => {
                let ellipse = el.forward(self.tol)?.ellipse();
                let frame = self.conic_frame(&ellipse.frame());
                Ok(self.entity(format!(
                    "ELLIPSE('',#{frame},{},{})",
                    real(ellipse.major_radius()),
                    real(ellipse.minor_radius())
                )))
            }
            Curve::BSpline(b) => self.bspline_curve(b),
            // The open conics in STEP's own spelling, where their parameter
            // runs STEP's way; a reversed one is written as its spline.
            Curve::Hyperbola(h) if !h.is_reversed() => {
                let hyperbola = h.hyperbola();
                let frame = self.conic_frame(&hyperbola.frame());
                Ok(self.entity(format!(
                    "HYPERBOLA('',#{frame},{},{})",
                    real(hyperbola.major_radius()),
                    real(hyperbola.minor_radius())
                )))
            }
            Curve::Parabola(p) if !p.is_reversed() => {
                let parabola = p.parabola();
                let frame = self.conic_frame(&parabola.frame());
                Ok(self.entity(format!("PARABOLA('',#{frame},{})", real(parabola.focal()))))
            }
            Curve::Offset(o) => {
                let basis = self.curve(o.basis(), range)?;
                let reference = self.direction(o.reference().vector());
                Ok(self.entity(format!(
                    "OFFSET_CURVE_3D('',#{basis},{},.F.,#{reference})",
                    real(o.distance())
                )))
            }
            other => {
                // Exact for the conics and trims: the conversion is exact,
                // not a fit. A helix refuses inside the
                // conversion: it has no exact spline form, and writing a
                // fit without saying so is the lie this crate does not tell.
                let spline = other.to_bspline_over(range, self.tol)?;
                self.bspline_curve(&spline)
            }
        }
    }

    fn bspline_curve(&mut self, spline: &ogeom_geom::BSplineCurve) -> OgeomResult<u64> {
        let control: Vec<String> = spline
            .control_points()
            .iter()
            .map(|c| {
                let p = Point::from_vector(c.scaled.to_vector() / c.weight);
                format!("#{}", self.point(p))
            })
            .collect();
        let (mults, knots) = compress_knots(spline.knots().knots());
        let degree = spline.knots().degree();
        let rational = spline
            .control_points()
            .iter()
            .any(|c| (c.weight - 1.0).abs() > 1e-12);
        let control = control.join(",");
        let mults = mults
            .iter()
            .map(ToString::to_string)
            .collect::<Vec<_>>()
            .join(",");
        let knots = knots.iter().map(|k| real(*k)).collect::<Vec<_>>().join(",");
        if rational {
            let weights = spline
                .control_points()
                .iter()
                .map(|c| real(c.weight))
                .collect::<Vec<_>>()
                .join(",");
            Ok(self.entity(format!(
                "(BOUNDED_CURVE()B_SPLINE_CURVE({degree},({control}),.UNSPECIFIED.,.F.,.F.)B_SPLINE_CURVE_WITH_KNOTS(({mults}),({knots}),.UNSPECIFIED.)CURVE()GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_CURVE(({weights}))REPRESENTATION_ITEM(''))"
            )))
        } else {
            Ok(self.entity(format!(
                "B_SPLINE_CURVE_WITH_KNOTS('',{degree},({control}),.UNSPECIFIED.,.F.,.F.,({mults}),({knots}),.UNSPECIFIED.)"
            )))
        }
    }

    /// A surface: analytic where STEP has the word, the exact B-spline patch
    /// where it does not. Trimmed surfaces write their basis; the trim is
    /// the face's own topology.
    fn surface(&mut self, surface: &SurfaceGeometry) -> OgeomResult<u64> {
        match surface {
            SurfaceGeometry::Plane(s) => {
                let frame = self.frame(&s.plane().frame());
                Ok(self.entity(format!("PLANE('',#{frame})")))
            }
            SurfaceGeometry::Cylinder(s) => {
                let cylinder = s.cylinder();
                let frame = self.frame(&cylinder.frame());
                Ok(self.entity(format!(
                    "CYLINDRICAL_SURFACE('',#{frame},{})",
                    real(cylinder.radius())
                )))
            }
            SurfaceGeometry::Cone(s) => {
                let cone = s.cone();
                let frame = self.frame(&cone.frame());
                Ok(self.entity(format!(
                    "CONICAL_SURFACE('',#{frame},{},{})",
                    real(cone.radius_at(0.0)),
                    real(cone.half_angle())
                )))
            }
            SurfaceGeometry::Sphere(s) => {
                let sphere = s.sphere();
                let frame = self.frame(&sphere.frame());
                Ok(self.entity(format!(
                    "SPHERICAL_SURFACE('',#{frame},{})",
                    real(sphere.radius())
                )))
            }
            SurfaceGeometry::Torus(s) => {
                let torus = s.torus();
                let frame = self.frame(&torus.frame());
                Ok(self.entity(format!(
                    "TOROIDAL_SURFACE('',#{frame},{},{})",
                    real(torus.major_radius()),
                    real(torus.minor_radius())
                )))
            }
            SurfaceGeometry::BSpline(b) => self.bspline_surface(b),
            SurfaceGeometry::Trimmed(t) => self.surface(t.basis()),
            // Swept and offset surfaces in STEP's own spelling: exact, and
            // read back as themselves.
            SurfaceGeometry::Revolution(r) => {
                let curve = r.curve();
                let range = ogeom_geom::Curve3d::domain(curve);
                let swept = self.curve(curve, range)?;
                let axis = r.axis();
                let location = self.point(axis.location);
                let direction = self.direction(axis.direction.vector());
                let placement =
                    self.entity(format!("AXIS1_PLACEMENT('',#{location},#{direction})"));
                Ok(self.entity(format!("SURFACE_OF_REVOLUTION('',#{swept},#{placement})")))
            }
            SurfaceGeometry::Extrusion(e) => {
                let curve = e.curve();
                let range = ogeom_geom::Curve3d::domain(curve);
                let swept = self.curve(curve, range)?;
                let direction = self.direction(e.direction().vector());
                let vector = self.entity(format!("VECTOR('',#{direction},1.0)"));
                Ok(self.entity(format!(
                    "SURFACE_OF_LINEAR_EXTRUSION('',#{swept},#{vector})"
                )))
            }
            // The offset runs along the basis's normal, which the file
            // states turned back where it restates the basis.
            SurfaceGeometry::Offset(o) => {
                let basis = self.surface(o.basis())?;
                let distance = if crate::bodies::restates(o.basis(), true) {
                    -o.distance()
                } else {
                    o.distance()
                };
                Ok(self.entity(format!(
                    "OFFSET_SURFACE('',#{basis},{},.F.)",
                    real(distance)
                )))
            }
        }
    }

    fn bspline_surface(&mut self, patch: &ogeom_geom::BSplineSurface) -> OgeomResult<u64> {
        let grid = patch.grid();
        let (nu, nv) = (grid.u_count(), grid.v_count());
        let mut rows = Vec::with_capacity(nu);
        let mut weights_rows = Vec::with_capacity(nu);
        let mut rational = false;
        for u in 0..nu {
            let mut row = Vec::with_capacity(nv);
            let mut wrow = Vec::with_capacity(nv);
            for v in 0..nv {
                let Some(c) = grid.get(u, v) else {
                    ogeom_bail!(Construction, "a control grid cell is missing");
                };
                let p = Point::from_vector(c.scaled.to_vector() / c.weight);
                row.push(format!("#{}", self.point(p)));
                wrow.push(real(c.weight));
                rational |= (c.weight - 1.0).abs() > 1e-12;
            }
            rows.push(format!("({})", row.join(",")));
            weights_rows.push(format!("({})", wrow.join(",")));
        }
        let grid_text = rows.join(",");
        let (u_deg, v_deg) = (patch.u_knots().degree(), patch.v_knots().degree());
        let (um, uk) = compress_knots(patch.u_knots().knots());
        let (vm, vk) = compress_knots(patch.v_knots().knots());
        let fmt_m = |m: &[usize]| {
            m.iter()
                .map(ToString::to_string)
                .collect::<Vec<_>>()
                .join(",")
        };
        let fmt_k = |k: &[f64]| k.iter().map(|v| real(*v)).collect::<Vec<_>>().join(",");
        let (um, uk, vm, vk) = (fmt_m(&um), fmt_k(&uk), fmt_m(&vm), fmt_k(&vk));
        if rational {
            let weights = weights_rows.join(",");
            Ok(self.entity(format!(
                "(BOUNDED_SURFACE()B_SPLINE_SURFACE({u_deg},{v_deg},({grid_text}),.UNSPECIFIED.,.F.,.F.,.F.)B_SPLINE_SURFACE_WITH_KNOTS(({um}),({vm}),({uk}),({vk}),.UNSPECIFIED.)GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_SURFACE(({weights}))REPRESENTATION_ITEM('')SURFACE())"
            )))
        } else {
            Ok(self.entity(format!(
                "B_SPLINE_SURFACE_WITH_KNOTS('',{u_deg},{v_deg},({grid_text}),.UNSPECIFIED.,.F.,.F.,.F.,({um}),({vm}),({uk}),({vk}),.UNSPECIFIED.)"
            )))
        }
    }

    /// A product's construction geometry as one representation, `None` when
    /// it has none: its points and curves in a `GEOMETRIC_CURVE_SET` of a
    /// `GEOMETRICALLY_BOUNDED_WIREFRAME_SHAPE_REPRESENTATION`, or, where it
    /// carries a surface, everything in a `GEOMETRIC_SET` of a
    /// `GEOMETRICALLY_BOUNDED_SURFACE_SHAPE_REPRESENTATION`; its axes as
    /// items of the representation itself. Every item carries its name.
    fn construction(
        &mut self,
        items: &[&ogeom_doc::Construction],
        name: &str,
        gctx: u64,
    ) -> OgeomResult<Option<u64>> {
        use ogeom_doc::ConstructionGeometry as G;
        if items.is_empty() {
            return Ok(None);
        }
        let mut elements = Vec::new();
        let mut axes = Vec::new();
        let mut surfaces = false;
        for item in items {
            let label = escape(&item.name);
            match &item.geometry {
                G::Point(p) => elements.push(self.entity(format!(
                    "CARTESIAN_POINT('{label}',({},{},{}))",
                    real(p.x),
                    real(p.y),
                    real(p.z)
                ))),
                G::Axis(frame) => {
                    if frame.handedness() == Handedness::Left {
                        ogeom_bail!(
                            Construction,
                            "construction axis '{}' is left-handed; an axis placement \
                             states a right-handed frame",
                            item.name
                        );
                    }
                    let origin = self.point(frame.origin());
                    let z = self.direction(frame.z().vector());
                    let x = self.direction(frame.x().vector());
                    axes.push(
                        self.entity(format!("AXIS2_PLACEMENT_3D('{label}',#{origin},#{z},#{x})")),
                    );
                }
                G::Curve { curve, range } => elements.push(
                    self.construction_curve(curve, *range, &label)
                        .map_err(|e| naming(e, &item.name))?,
                ),
                G::Surface { surface, u, v } => {
                    surfaces = true;
                    elements.push(
                        self.construction_surface(surface, *u, *v, &label)
                            .map_err(|e| naming(e, &item.name))?,
                    );
                }
            }
        }
        let (set, representation) = if surfaces {
            (
                "GEOMETRIC_SET",
                "GEOMETRICALLY_BOUNDED_SURFACE_SHAPE_REPRESENTATION",
            )
        } else {
            (
                "GEOMETRIC_CURVE_SET",
                "GEOMETRICALLY_BOUNDED_WIREFRAME_SHAPE_REPRESENTATION",
            )
        };
        let mut members = Vec::with_capacity(axes.len() + 1);
        if !elements.is_empty() {
            let list = reference_list(&elements);
            members.push(self.entity(format!("{set}('',({list}))")));
        }
        members.extend(axes);
        let list = reference_list(&members);
        Ok(Some(self.entity(format!(
            "{representation}('{name}',({list}),#{gctx})"
        ))))
    }

    /// A construction curve as a `TRIMMED_CURVE` over its range of the
    /// curve written as an edge's would be, trimmed at its end points, and
    /// at its parameters too where the file states the curve's own: then
    /// over the stretch [`crate::windows::stated_stretch`] holds inside
    /// the domain of the curve the file writes.
    fn construction_curve(
        &mut self,
        curve: &Curve,
        range: (f64, f64),
        label: &str,
    ) -> OgeomResult<u64> {
        let stated = curve_states_parameter(curve);
        let (curve, (t0, t1)) = if stated {
            crate::windows::stated_stretch(curve, range, self.tol)?
        } else {
            (curve.clone(), range)
        };
        let curve = &curve;
        let basis = self.curve(curve, (t0, t1))?;
        let (p0, p1) = (curve.point_at(t0, self.tol)?, curve.point_at(t1, self.tol)?);
        let (p0, p1) = (self.point(p0), self.point(p1));
        let text = if stated {
            format!(
                "TRIMMED_CURVE('{label}',#{basis},(#{p0},PARAMETER_VALUE({})),(#{p1},PARAMETER_VALUE({})),.T.,.PARAMETER.)",
                real(t0),
                real(t1)
            )
        } else {
            format!("TRIMMED_CURVE('{label}',#{basis},(#{p0}),(#{p1}),.T.,.CARTESIAN.)")
        };
        Ok(self.entity(text))
    }

    /// A construction surface as a `RECTANGULAR_TRIMMED_SURFACE`: over its
    /// window of the surface as a face's would be written, where the file
    /// states the surface's own parameters: the surface and its window as
    /// [`crate::windows::stated_window`] holds them inside the domain of
    /// what the file writes. Else over the whole of the exact spline patch
    /// of that window.
    fn construction_surface(
        &mut self,
        surface: &SurfaceGeometry,
        u: (f64, f64),
        v: (f64, f64),
        label: &str,
    ) -> OgeomResult<u64> {
        let (basis, u, v) = if surface_states_parameters(surface) {
            let (surface, (u, v)) = crate::windows::stated_window(surface, u, v, self.tol)?;
            (self.surface(&surface)?, u, v)
        } else {
            let window = ogeom_geom::TrimmedSurface::new(surface.clone(), u, v, self.tol)?;
            let patch = SurfaceGeometry::Trimmed(Box::new(window)).to_bspline(self.tol)?;
            let (u, v) = patch.domain();
            (self.bspline_surface(&patch)?, u, v)
        };
        Ok(self.entity(format!(
            "RECTANGULAR_TRIMMED_SURFACE('{label}',#{basis},{},{},{},{},.T.,.T.)",
            real(u.0),
            real(u.1),
            real(v.0),
            real(v.1)
        )))
    }

    /// The document's PMI, written over the aspects of the anchor part.
    #[allow(clippy::many_single_char_names)]
    fn pmi(
        &mut self,
        document: &Document,
        anchor: (u64, u64),
        owner: &FastMap<ogeom_topo::TShapeId, Vec<(u64, u64, u64)>>,
        pds_of: &[u64],
        (lu, au, gctx): (u64, u64, u64),
    ) -> OgeomResult<()> {
        let pmi = document.pmi();
        let parts = Parts::of(document);
        // The product definition shape of the first part by name holding
        // any of the items: what an aspect of them hangs from. Items no
        // part holds constrain nothing.
        let owned = |items: &[ogeom_topo::TShapeId]| -> Option<u64> {
            parts
                .first_of(&parts.of_items(items))
                .map(|part| pds_of[part])
        };
        let part_of = |items: &[ogeom_topo::TShapeId]| owned(items).unwrap_or(anchor.0);
        // Each usage has a unique definition in AP242: for a group, one
        // identifying aspect per item, related to the parent feature. AP214
        // allows a datum feature or target one relationship only, the one
        // to its datum, so there the usages share the feature. Each usage
        // names a representation holding its own item, the aspect's part's
        // where that holds it, else the first part's written. The usages go
        // in the order their items were written, which the order the
        // document lists them in does not change.
        let identify = |w: &mut Self, aspect: u64, on: u64, items: &[ogeom_topo::TShapeId]| {
            let mut usages: Vec<(u64, u64, u64)> = items
                .iter()
                .filter_map(|item| {
                    let holders = owner.get(item).map_or(&[][..], Vec::as_slice);
                    holders.iter().find(|h| h.0 == on).or(holders.first())
                })
                .map(|&(pds, absr, step_id)| (step_id, pds, absr))
                .collect();
            usages.sort_unstable();
            usages.dedup();
            for (step_id, pds, absr) in usages {
                let aspect = if w.ap242 && items.len() > 1 {
                    let child = w.entity(format!("SHAPE_ASPECT('','',#{pds},.T.)"));
                    w.entity(format!(
                        "SHAPE_ASPECT_RELATIONSHIP('','',#{aspect},#{child})"
                    ));
                    child
                } else {
                    aspect
                };
                w.entity(format!(
                    "GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#{aspect},#{absr},#{step_id})"
                ));
            }
        };
        let aspect_on = |w: &mut Self, pds: u64, items: &[ogeom_topo::TShapeId]| -> u64 {
            let aspect = w.entity(format!("SHAPE_ASPECT('','',#{pds},.T.)"));
            identify(w, aspect, pds, items);
            aspect
        };
        let aspect_for = |w: &mut Self, items: &[ogeom_topo::TShapeId]| -> u64 {
            aspect_on(w, part_of(items), items)
        };
        let keys = datum_keys(pmi, &parts);

        // Which STEP id each annotation was written as, so the presentation
        // below can point a callout at the annotation it draws.
        let mut annotation_ids: FastMap<ogeom_doc::Annotated, u64> = FastMap::default();
        // A datum is identified by its letter and its product
        // (`DATUM.ur1`), and a reference to a letter resolves through both.
        if let Some(again) = (0..pmi.datums.len()).find(|&at| keys.one_with[at] != at) {
            let label = &pmi.datums[again].label;
            let first = &pmi.datums[keys.one_with[again]];
            let faces = |items: &[ogeom_topo::TShapeId]| {
                let mut items = items.to_vec();
                items.sort_unstable();
                items.dedup();
                items
            };
            if faces(&first.items) == faces(&pmi.datums[again].items) {
                ogeom_bail!(
                    Construction,
                    "two datums '{label}' lie on the same faces, so a reference to the letter \
                     could mean either"
                );
            }
            ogeom_bail!(
                Construction,
                "two datums '{label}' are on one product, '{}', so a reference to the letter \
                 could mean either; AP242's DATUM.ur1 forbids them",
                keys.products[again].map_or("", |p| parts.name(p))
            );
        }
        if let Some((at, why)) = keys.unplaced.first() {
            ogeom_bail!(
                Construction,
                "the datum '{}' is on no product: {why}",
                pmi.datums[*at].label
            );
        }
        // Each datum, by its index, with the product definition shape it
        // is an aspect of.
        let mut datum_ids: Vec<(u64, u64)> = Vec::with_capacity(pmi.datums.len());
        for (at, datum) in pmi.datums.iter().enumerate() {
            let label = escape(&datum.label);
            if label.is_empty() {
                ogeom_bail!(Construction, "a DATUM states no letter");
            }
            let pds = keys.products[at].map_or(anchor.0, |p| pds_of[p]);
            let id = self.entity(format!("DATUM('','',#{pds},.F.,'{label}')"));
            let feature = self.entity(format!("DATUM_FEATURE('','',#{pds},.T.)"));
            identify(self, feature, pds, &datum.items);
            self.entity(format!("SHAPE_ASPECT_RELATIONSHIP('','',#{feature},#{id})"));
            datum_ids.push((id, pds));
            annotation_ids.insert(ogeom_doc::Annotated::Datum(at), id);
        }

        for (at, dimension) in pmi.dimensions.iter().enumerate() {
            if let Some(why) = dimension_fault(dimension) {
                ogeom_bail!(Construction, "{why}");
            }
            let name = escape(&dimension.name);
            let angular = dimension.kind == ogeom_doc::MeasureKind::Angle;
            let dim = if dimension.location {
                // A location runs between two features; each keeps its own
                // aspect, so what was read as two ends writes as two ends.
                let empty = Vec::new();
                let first = dimension.features.first().unwrap_or(&empty);
                let second = dimension.features.get(1).unwrap_or(first);
                // AP242 relates the two ends' aspects of one product only
                // (DIMENSIONAL_LOCATION.wr2); between products it asks for
                // the assembly path to each, which the document does not
                // hold. An end with nothing written constrains nothing and
                // goes on the other's product.
                let (end_a, end_b) = (parts.of_items(first), parts.of_items(second));
                let common: Vec<usize> = end_a
                    .iter()
                    .copied()
                    .filter(|p| end_b.contains(p))
                    .collect();
                let crosses = !end_a.is_empty() && !end_b.is_empty() && common.is_empty();
                if self.ap242 && crosses {
                    ogeom_bail!(
                        Construction,
                        "DIMENSIONAL_LOCATION '{}' runs between features of two products, which \
                         DIMENSIONAL_LOCATION.wr2 forbids in AP242, the schema written because {}",
                        dimension.name,
                        self.ap242_because
                    );
                }
                let (on_a, on_b) = if crosses {
                    (owned(first), owned(second))
                } else {
                    let on = parts
                        .first_of(&common)
                        .or_else(|| parts.first_of(&end_a))
                        .or_else(|| parts.first_of(&end_b))
                        .map(|p| pds_of[p]);
                    (on, on)
                };
                let on_a = on_a.unwrap_or(anchor.0);
                let on_b = on_b.unwrap_or(anchor.0);
                let a = aspect_on(self, on_a, first);
                let b = aspect_on(self, on_b, second);
                if angular {
                    self.entity(format!("ANGULAR_LOCATION('{name}','',#{a},#{b},.EQUAL.)"))
                } else {
                    self.entity(format!("DIMENSIONAL_LOCATION('{name}','',#{a},#{b})"))
                }
            } else {
                let empty = Vec::new();
                let items = dimension.features.first().unwrap_or(&empty);
                let aspect = aspect_for(self, items);
                if angular {
                    self.entity(format!("ANGULAR_SIZE(#{aspect},'{name}',.EQUAL.)"))
                } else {
                    self.entity(format!("DIMENSIONAL_SIZE(#{aspect},'{name}')"))
                }
            };
            let measures: Vec<String> = dimension
                .values
                .iter()
                .map(|&v| format!("#{}", self.measure(v, dimension.kind, lu, au)))
                .collect();
            let list = measures.join(",");
            annotation_ids.insert(ogeom_doc::Annotated::Dimension(at), dim);
            let sdr = self.entity(format!(
                "SHAPE_DIMENSION_REPRESENTATION('',({list}),#{gctx})"
            ));
            self.entity(format!(
                "DIMENSIONAL_CHARACTERISTIC_REPRESENTATION(#{dim},#{sdr})"
            ));
            if dimension.plus.is_some() || dimension.minus.is_some() {
                let lower = self.measure(dimension.minus.unwrap_or(0.0), dimension.kind, lu, au);
                let upper = self.measure(dimension.plus.unwrap_or(0.0), dimension.kind, lu, au);
                let tv = self.entity(format!("TOLERANCE_VALUE(#{lower},#{upper})"));
                self.entity(format!("PLUS_MINUS_TOLERANCE(#{tv},#{dim})"));
            }
        }

        // Each datum system written, by its reference list: AP242's
        // unique_datum_system forbids two with equal constituents.
        let mut systems: FastMap<String, u64> = FastMap::default();
        for (at, tolerance) in pmi.tolerances.iter().enumerate() {
            if let Some(why) = tolerance_fault(tolerance) {
                ogeom_bail!(Construction, "{why}");
            }
            let aspect = aspect_for(self, &tolerance.items);
            let name = escape(&tolerance.name);
            let magnitude =
                self.measure(tolerance.magnitude, ogeom_doc::MeasureKind::Length, lu, au);
            let keyword = format!("{}_TOLERANCE", tolerance.kind.to_uppercase());
            let requires_datums = REFERENCES_DATUMS.contains(&keyword.as_str());
            // Each reference's datums, its letter resolved on the
            // tolerance's own parts.
            let on = parts.of_items(&tolerance.items);
            let mut resolved = Vec::with_capacity(tolerance.datums.len());
            for reference in &tolerance.datums {
                let Some(members) = keys.members(&reference.label, &on) else {
                    ogeom_bail!(
                        Construction,
                        "the tolerance '{}' references datum '{}', which resolves to none: {}",
                        tolerance.name,
                        reference.label,
                        keys.why_not(&reference.label, &on)
                    );
                };
                resolved.push((members, reference));
            }
            let refs = if uses_datum_system(tolerance) {
                let id = self.datum_system(&resolved, &datum_ids, &mut systems, lu, au)?;
                format!("#{id}")
            } else {
                let mut refs = Vec::with_capacity(resolved.len());
                for (index, (members, _)) in resolved.iter().enumerate() {
                    let (id, _) = datum_ids[members[0]];
                    refs.push(self.entity(format!("DATUM_REFERENCE({},#{id})", index + 1)));
                }
                reference_list(&refs)
            };
            // A datum system on a kind the schema does not derive from the
            // datum-referencing tolerance (position, the profiles) needs
            // the complex form, which states the datum list on its own
            // part.
            let simple = tolerance.modifiers.is_empty() && (refs.is_empty() || requires_datums);
            let written = if simple {
                if refs.is_empty() {
                    self.entity(format!("{keyword}('{name}','',#{magnitude},#{aspect})"))
                } else {
                    self.entity(format!(
                        "{keyword}('{name}','',#{magnitude},#{aspect},({refs}))"
                    ))
                }
            } else {
                // The complex form: the shared attributes sit on the
                // GEOMETRIC_TOLERANCE part, the datum list and the modifier
                // words on their own parts, the subtype empty.
                let mut parts = vec![
                    format!("GEOMETRIC_TOLERANCE('{name}','',#{magnitude},#{aspect})"),
                    format!("{keyword}()"),
                ];
                if !tolerance.modifiers.is_empty() {
                    let mut words = Vec::with_capacity(tolerance.modifiers.len());
                    // A SET: each written once, in a fixed order.
                    for word in tolerance_modifier_set(&tolerance.modifiers) {
                        if !matches!(
                            word.as_str(),
                            "any_cross_section"
                                | "common_zone"
                                | "each_radial_element"
                                | "free_state"
                                | "least_material_requirement"
                                | "line_element"
                                | "major_diameter"
                                | "maximum_material_requirement"
                                | "minor_diameter"
                                | "not_convex"
                                | "pitch_diameter"
                                | "reciprocity_requirement"
                                | "separate_requirement"
                                | "statistical_tolerance"
                                | "tangent_plane"
                        ) {
                            ogeom_bail!(
                                Construction,
                                "unknown GEOMETRIC_TOLERANCE_MODIFIER '{word}'"
                            );
                        }
                        words.push(format!(".{}.", word.to_ascii_uppercase()));
                    }
                    let words = words.join(",");
                    parts.push(format!("GEOMETRIC_TOLERANCE_WITH_MODIFIERS(({words}))"));
                }
                if !refs.is_empty() {
                    parts.push(format!(
                        "GEOMETRIC_TOLERANCE_WITH_DATUM_REFERENCE(({refs}))"
                    ));
                }
                parts.sort();
                self.entity(format!("({})", parts.concat()))
            };
            annotation_ids.insert(ogeom_doc::Annotated::Tolerance(at), written);
        }

        // Datum targets: the pads a datum is established at. AP242's
        // recommended practice identifies a target by its number alone, the
        // letter being its datum's; AP214 by the letter and the number the
        // drawing shows (`A1`). The placement and sizes go in a shape
        // representation the target's own property definition names, which
        // is where the reader looks for them.
        for target in &pmi.targets {
            if let Some(why) = target_fault(target) {
                ogeom_bail!(Construction, "{why}");
            }
            let identifier = escape(&target.identifier());
            let target_id = if self.ap242 {
                target.index.to_string()
            } else {
                identifier.clone()
            };
            let description = match target.kind {
                ogeom_doc::DatumTargetKind::Point => "point",
                ogeom_doc::DatumTargetKind::Line { .. } => "line",
                ogeom_doc::DatumTargetKind::Rectangle { .. } => "rectangle",
                ogeom_doc::DatumTargetKind::Circle { .. } => "circle",
            };
            // A target's letter resolves on its own parts; one with
            // nothing written goes on its datum's product.
            let on = parts.of_items(&target.items);
            let Some(datum) = keys.resolve(&target.datum, &on) else {
                ogeom_bail!(
                    Construction,
                    "DATUM_TARGET '{identifier}' is of datum '{}', which resolves to none: {}",
                    target.datum,
                    keys.why_not(&target.datum, &on)
                );
            };
            let (datum_id, datum_pds) = datum_ids[datum];
            let pds = parts.first_of(&on).map_or(datum_pds, |p| pds_of[p]);
            let id = self.entity(format!(
                "PLACED_DATUM_TARGET_FEATURE('','{description}',#{pds},.T.,'{target_id}')"
            ));
            identify(self, id, pds, &target.items);
            self.entity(format!(
                "SHAPE_ASPECT_RELATIONSHIP('','',#{id},#{datum_id})"
            ));
            let frame = target
                .frame
                .unwrap_or_else(|| Frame::about(target.at, ogeom_math::Direction::Z));
            let placement = self.named_frame(&frame, "orientation");
            let mut items = format!("#{placement}");
            let mut size = |name, value| {
                let id = self.length_measure(value, lu, name);
                let _ = write!(items, ",#{id}");
            };
            match target.kind {
                ogeom_doc::DatumTargetKind::Point => {}
                ogeom_doc::DatumTargetKind::Line { length } => size("target length", length),
                ogeom_doc::DatumTargetKind::Rectangle { length, width } => {
                    size("target length", length);
                    size("target width", width);
                }
                ogeom_doc::DatumTargetKind::Circle { diameter } => {
                    size("target diameter", diameter)
                }
            }
            let rep = self.entity(format!(
                "SHAPE_REPRESENTATION_WITH_PARAMETERS('{identifier}',({items}),#{gctx})"
            ));
            let property = self.entity(format!("PROPERTY_DEFINITION('','',#{id})"));
            self.entity(format!(
                "SHAPE_DEFINITION_REPRESENTATION(#{property},#{rep})"
            ));
        }

        // Presentation: the drawn annotations. One curve set per callout over
        // one coordinates list, held by an occurrence, held by the callout;
        // the plane it is drawn in; and the association that says which
        // semantic annotation it is a picture of.
        let mut callout_ids: Vec<u64> = Vec::new();
        if !pmi.callouts.is_empty() {
            let mut drawn: Vec<(u64, ogeom_doc::Annotated)> = Vec::new();
            let mut noted: Vec<(u64, u64)> = Vec::new();
            let mut model_items = Vec::new();
            let style = self.entity("PRESENTATION_STYLE_ASSIGNMENT((NULL_STYLE(.NULL.)))".into());
            let mut plane_style = None;
            for callout in &pmi.callouts {
                let name = escape(&callout.name);
                let mut coordinates: Vec<String> = Vec::new();
                let mut lines: Vec<String> = Vec::new();
                let mut next = 1_usize;
                for polyline in &callout.polylines {
                    if polyline.len() < 2 {
                        ogeom_bail!(
                            Construction,
                            "TESSELLATED_CURVE_SET '{name}' has a strip with fewer than two points"
                        );
                    }
                    let mut indices: Vec<String> = Vec::with_capacity(polyline.len());
                    for p in polyline {
                        coordinates.push(format!("({},{},{})", real(p.x), real(p.y), real(p.z)));
                        indices.push(next.to_string());
                        next += 1;
                    }
                    lines.push(format!("({})", indices.join(",")));
                }
                let mut held = Vec::new();
                if !lines.is_empty() {
                    let count = coordinates.len();
                    let coordinates = coordinates.join(",");
                    let list = self.entity(format!(
                        "COORDINATES_LIST('{name}',{count},({coordinates}))"
                    ));
                    let lines = lines.join(",");
                    let set =
                        self.entity(format!("TESSELLATED_CURVE_SET('{name}',#{list},({lines}))"));
                    let group =
                        self.entity(format!("TESSELLATED_GEOMETRIC_SET('{name}',(#{set}))"));
                    let occurrence = self.entity(format!(
                        "TESSELLATED_ANNOTATION_OCCURRENCE('{name}',(#{style}),#{group})"
                    ));
                    held.push(format!("#{occurrence}"));
                }
                // The words as text: a literal on the callout's own plane,
                // or the world's, in a text occurrence beside the strokes.
                if let Some(words) = &callout.text {
                    let words = escape(words);
                    let placement = self.frame(&callout.plane.unwrap_or(Frame::WORLD));
                    let font =
                        self.entity("DRAUGHTING_PRE_DEFINED_TEXT_FONT('ISO 3098')".to_string());
                    let literal = self.entity(format!(
                        "TEXT_LITERAL('{name}','{words}',#{placement},'baseline left',.RIGHT.,#{font})"
                    ));
                    let text = self.entity(format!(
                        "ANNOTATION_TEXT_OCCURRENCE('{name}',(#{style}),#{literal})"
                    ));
                    held.push(format!("#{text}"));
                }
                if held.is_empty() {
                    ogeom_bail!(
                        Construction,
                        "DRAUGHTING_CALLOUT '{name}' has no strokes or text"
                    );
                }
                let held = held.join(",");
                let id = self.entity(format!("DRAUGHTING_CALLOUT('{name}',({held}))"));
                callout_ids.push(id);
                model_items.push(id);
                if let Some(frame) = callout.plane {
                    let placement = self.frame(&frame);
                    let plane = self.entity(format!("PLANE('{name}',#{placement})"));
                    // ANNOTATION_PLANE WR3 requires a fill style for a PLANE.
                    let fill = *plane_style.get_or_insert_with(|| {
                        let rgb = self.entity("COLOUR_RGB('',0.,0.,0.)".into());
                        let colour = self.entity(format!("FILL_AREA_STYLE_COLOUR('',#{rgb})"));
                        let fill = self.entity(format!("FILL_AREA_STYLE('',(#{colour}))"));
                        self.entity(format!("PRESENTATION_STYLE_ASSIGNMENT((#{fill}))"))
                    });
                    model_items.push(self.entity(format!(
                        "ANNOTATION_PLANE('{name}',(#{fill}),#{plane},(#{id}))"
                    )));
                }
                if let Some(annotates) = callout.annotates {
                    drawn.push((id, annotates));
                } else if !callout.items.is_empty() {
                    // A note about topology: an aspect of it, on its own part,
                    // that the callout is the picture of.
                    noted.push((id, aspect_for(self, &callout.items)));
                }
            }
            let list = reference_list(&model_items);
            let model = self.draughting_model("", &list, anchor.1, gctx);
            for (callout, aspect) in noted {
                self.entity(format!(
                    "DRAUGHTING_MODEL_ITEM_ASSOCIATION('PMI representation to presentation \
                     link','',#{aspect},#{model},#{callout})"
                ));
            }
            for (callout, annotates) in drawn {
                let Some(&annotation) = annotation_ids.get(&annotates) else {
                    ogeom_bail!(
                        Construction,
                        "DRAUGHTING_CALLOUT #{callout} names a missing annotation"
                    );
                };
                self.entity(format!(
                    "DRAUGHTING_MODEL_ITEM_ASSOCIATION('PMI representation to presentation \
                     link','',#{annotation},#{model},#{callout})"
                ));
            }
        }

        // Only frame-only views need a model fit. Bound the placed bodies
        // and construction geometry once, not once per camera, and include
        // each view's own strokes.
        let mut corners = Vec::new();
        if (0..document.views().len()).any(|i| document.view_volume(i).is_none()) {
            let mut bounds = ogeom_math::Aabb::EMPTY;
            for root in document.roots() {
                for part in document.occurrences_of(root)? {
                    bounds = bounds.union(&ogeom_algo::shape_bounds(
                        self.model,
                        &part.shape,
                        self.tol,
                    )?);
                }
                bounds = bounds.union(&self.placed_construction(
                    document,
                    root,
                    &ogeom_topo::Location::identity(),
                )?);
            }
            corners = bounds.corners();
        }
        let mut names = std::collections::BTreeSet::new();
        for (i, view) in document.views().iter().enumerate() {
            let name = escape(&view.name);
            if name.is_empty() || !names.insert(&view.name) {
                ogeom_bail!(
                    Construction,
                    "empty or duplicate DRAUGHTING_MODEL name '{name}'"
                );
            }
            let mut items = Vec::with_capacity(view.callouts.len() + 2);
            for &index in &view.callouts {
                let Some(&id) = callout_ids.get(index) else {
                    ogeom_bail!(Construction, "view '{name}' names missing callout {index}");
                };
                items.push(id);
            }
            let fitted;
            let volume = match document.view_volume(i) {
                Some(volume) => volume,
                None => {
                    let strokes = view
                        .callouts
                        .iter()
                        .flat_map(|&k| pmi.callouts[k].polylines.iter().flatten());
                    let local: Vec<Point> = corners
                        .iter()
                        .chain(strokes)
                        .map(|&p| view.frame.to_local(p))
                        .collect();
                    let mut radius = local
                        .iter()
                        .fold(0.0_f64, |r, p| r.max(p.x.abs()).max(p.y.abs()));
                    // A maximum of absolute values from zero: never NaN,
                    // never negative.
                    if radius <= 0.0 {
                        // Everything projects onto the camera's axis. Any
                        // window centred there shows it; its distance from
                        // the camera's origin gives the window the scale of
                        // what it shows.
                        radius = local.iter().fold(0.0_f64, |r, p| r.max(p.z.abs()));
                    }
                    if !(radius > 0.0 && radius.is_finite()) {
                        ogeom_bail!(
                            Construction,
                            "view '{name}' has no volume, and nothing it shows lies off \
                             its camera's origin to fit a window to"
                        );
                    }
                    // A centred square in the target plane, no invented clipping.
                    fitted = ogeom_doc::ViewVolume {
                        central: false,
                        projection_point: Point::ORIGIN,
                        window: Frame::WORLD.with_origin(Point::new(-radius, -radius, 0.0)),
                        width: 2.0 * radius,
                        height: 2.0 * radius,
                        front: 0.0,
                        back: 0.0,
                        clip_front: false,
                        clip_back: false,
                        clip_sides: false,
                    };
                    &fitted
                }
            };
            let camera = self.camera(&name, view, volume)?;
            // CAMERA_MODEL WR1: a camera is the origin of a representation
            // map. Its usage maps it into the shape it views, and a mapped
            // item in the view places that usage.
            let usage = self.entity(format!("CAMERA_USAGE(#{camera},#{})", anchor.1));
            let target = self.frame(&Frame::WORLD);
            let mapped = self.entity(format!("MAPPED_ITEM('{name}',#{usage},#{target})"));
            items.push(camera);
            items.push(mapped);
            self.draughting_model(&name, &reference_list(&items), anchor.1, gctx);
        }
        Ok(())
    }

    /// A guaranteed bound for the construction geometry of `product` and
    /// everything below it, each item at its placement under `above`.
    fn placed_construction(
        &self,
        document: &Document,
        product: ProductId,
        above: &ogeom_topo::Location,
    ) -> OgeomResult<ogeom_math::Aabb> {
        use ogeom_doc::ConstructionGeometry as G;
        let at = location_transform(above, document.model())?;
        let mut out = ogeom_math::Aabb::EMPTY;
        for item in document.construction_of(product) {
            let bound = match &item.geometry {
                G::Point(p) => ogeom_math::Aabb::of_point(*p),
                G::Axis(frame) => ogeom_math::Aabb::of_point(frame.origin()),
                G::Curve { curve, range } => curve_window_bounds(curve, *range, self.tol)?,
                G::Surface { surface, u, v } => window_bounds(surface, *u, *v, self.tol)?,
            };
            out = out.union(&bound.transformed(&at));
        }
        if let Some(ProductKind::Assembly { children }) = document.get(product).map(|p| &p.kind) {
            for instance in children {
                let below = above.then(&instance.location);
                out = out.union(&self.placed_construction(document, instance.product, &below)?);
            }
        }
        Ok(out)
    }

    fn draughting_model(&mut self, name: &str, items: &str, shape: u64, gctx: u64) -> u64 {
        let model = self.entity(format!("DRAUGHTING_MODEL('{name}',({items}),#{gctx})"));
        self.entity(format!(
            "MECHANICAL_DESIGN_AND_DRAUGHTING_RELATIONSHIP('','',#{shape},#{model})"
        ));
        model
    }

    fn camera(
        &mut self,
        name: &str,
        view: &ogeom_doc::View,
        v: &ogeom_doc::ViewVolume,
    ) -> OgeomResult<u64> {
        crate::view_volume::validate_view_volume(v, &view.name, self.tol)?;
        if view.frame.handedness() == Handedness::Left {
            ogeom_bail!(
                Construction,
                "CAMERA_MODEL_D3 '{name}' has a left-handed frame"
            );
        }
        if view
            .clipping
            .is_some_and(|section| section.frame().handedness() == Handedness::Left)
        {
            ogeom_bail!(
                Construction,
                "the section plane of view '{name}' has a left-handed frame"
            );
        }
        let placement = self.frame(&view.frame);
        let origin = self.point(v.projection_point);
        // VIEW_VOLUME WR1 asks for a window axis of exactly (0,0,1); the
        // check above accepts it within the angular tolerance.
        let window = {
            let at = self.point(v.window.origin());
            let z = self.direction(Vector::new(0.0, 0.0, 1.0));
            let x = self.direction(v.window.x().vector());
            self.entity(format!("AXIS2_PLACEMENT_3D('',#{at},#{z},#{x})"))
        };
        let extent = self.entity(format!(
            "PLANAR_BOX('{name}',{},{},#{window})",
            real(v.width),
            real(v.height)
        ));
        let projection = if v.central { "CENTRAL" } else { "PARALLEL" };
        let flag = |b| if b { ".T." } else { ".F." };
        let volume = self.entity(format!(
            "VIEW_VOLUME(.{projection}.,#{origin},{},{},{},{},{},{},#{extent})",
            real(v.window.origin().z),
            real(v.front),
            flag(v.clip_front),
            real(v.back),
            flag(v.clip_back),
            flag(v.clip_sides)
        ));
        if let Some(section) = view.clipping {
            let frame = self.frame(&section.frame());
            let plane = self.entity(format!("PLANE('',#{frame})"));
            Ok(self.entity(format!(
                "CAMERA_MODEL_D3_MULTI_CLIPPING('{name}',#{placement},#{volume},(#{plane}))"
            )))
        } else {
            Ok(self.entity(format!("CAMERA_MODEL_D3('{name}',#{placement},#{volume})")))
        }
    }

    /// An AP242 datum system: one compartment per reference, in precedence
    /// order, each naming its datum (a common datum through one element per
    /// constituent) and carrying its modifiers. A compartment and its
    /// elements are aspects of their datum's product
    /// (`GENERAL_DATUM_REFERENCE.wr5`, `DATUM_REFERENCE_ELEMENT.wr3`), so a
    /// common datum joins datums of one product only; the system is an
    /// aspect of its primary datum's. Each reference comes with the datums
    /// its letters resolve to. Tolerances stating one frame (the same
    /// datums, in order, each with the same modifier set) share one system,
    /// `written` holding each by that: `unique_datum_system` forbids two
    /// with equal constituents, and a compartment or an element belongs to
    /// one owner only. A reference's modifiers are a SET, written once each
    /// in a fixed order.
    fn datum_system(
        &mut self,
        references: &[(Vec<usize>, &ogeom_doc::DatumReference)],
        datum_ids: &[(u64, u64)],
        written: &mut FastMap<String, u64>,
        lu: u64,
        au: u64,
    ) -> OgeomResult<u64> {
        if references.len() > 3 {
            ogeom_bail!(
                Construction,
                "a datum system holds at most three references, this one {}",
                references.len()
            );
        }
        let key = system_key(references);
        if let Some(&system) = written.get(&key) {
            return Ok(system);
        }
        let mut primary = None;
        let mut compartments: Vec<String> = Vec::with_capacity(references.len());
        for (members, reference) in references {
            let (base, of) = if let [only] = members.as_slice() {
                let (id, of) = datum_ids[*only];
                (format!("#{id}"), of)
            } else {
                let constituents: Vec<(u64, u64)> = members.iter().map(|&i| datum_ids[i]).collect();
                let Some(&(_, of)) = constituents.first() else {
                    ogeom_bail!(
                        Construction,
                        "the datum system references `{}`, which no datum is",
                        reference.label
                    );
                };
                if constituents.iter().any(|&(_, other)| other != of) {
                    ogeom_bail!(
                        Construction,
                        "the common datum `{}` joins datums of two products, which \
                         DATUM_REFERENCE_ELEMENT.wr3 and GENERAL_DATUM_REFERENCE.wr5 forbid",
                        reference.label
                    );
                }
                let mut elements: Vec<String> = Vec::new();
                for (id, _) in constituents {
                    let element =
                        self.entity(format!("DATUM_REFERENCE_ELEMENT('',$,#{of},.F.,#{id},$)"));
                    elements.push(format!("#{element}"));
                }
                (format!("COMMON_DATUM_LIST(({}))", elements.join(",")), of)
            };
            let mut modifiers: Vec<String> = Vec::with_capacity(reference.modifiers.len());
            // The modifiers are a SET: each written once, in a fixed order.
            for modifier in &datum_modifier_set(&reference.modifiers) {
                modifiers.push(match modifier {
                    ogeom_doc::DatumModifier::Simple(word) => {
                        if !SIMPLE_DATUM_REFERENCE_MODIFIERS
                            .contains(&word.to_ascii_lowercase().as_str())
                        {
                            ogeom_bail!(
                                Construction,
                                "unknown SIMPLE_DATUM_REFERENCE_MODIFIER '{word}'"
                            );
                        }
                        format!(
                            "SIMPLE_DATUM_REFERENCE_MODIFIER(.{}.)",
                            word.to_ascii_uppercase()
                        )
                    }
                    ogeom_doc::DatumModifier::WithValue { kind, value } => {
                        if *value <= 0.0 {
                            ogeom_bail!(
                                Construction,
                                "DATUM_REFERENCE_MODIFIER_WITH_VALUE needs a positive length"
                            );
                        }
                        let measure = self.measure(*value, ogeom_doc::MeasureKind::Length, lu, au);
                        let id = self.entity(format!(
                            "DATUM_REFERENCE_MODIFIER_WITH_VALUE(.{}.,#{measure})",
                            kind.word().to_uppercase()
                        ));
                        format!("#{id}")
                    }
                });
            }
            let modifiers = if modifiers.is_empty() {
                "$".to_owned()
            } else {
                format!("({})", modifiers.join(","))
            };
            let compartment = self.entity(format!(
                "DATUM_REFERENCE_COMPARTMENT('',$,#{of},.F.,{base},{modifiers})"
            ));
            compartments.push(format!("#{compartment}"));
            primary.get_or_insert(of);
        }
        let list = compartments.join(",");
        let number = self.entities.len() + 1;
        let Some(pds) = primary else {
            ogeom_bail!(Construction, "a datum system holds no reference");
        };
        let system = self.entity(format!(
            "DATUM_SYSTEM('System {number}',$,#{pds},.F.,({list}))"
        ));
        written.insert(key, system);
        Ok(system)
    }

    /// A measure representation item, in the document's own units.
    fn measure(&mut self, value: f64, kind: ogeom_doc::MeasureKind, lu: u64, au: u64) -> u64 {
        match kind {
            ogeom_doc::MeasureKind::Length => self.length_measure(value, lu, ""),
            ogeom_doc::MeasureKind::Angle => {
                let v = real(value);
                self.entity(format!(
                "(MEASURE_REPRESENTATION_ITEM()MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE({v}),#{au})PLANE_ANGLE_MEASURE_WITH_UNIT()REPRESENTATION_ITEM(''))"
                ))
            }
            ogeom_doc::MeasureKind::Ratio => {
                let (v, unit) = (real(value), self.ratio_unit());
                self.entity(format!(
                "(MEASURE_REPRESENTATION_ITEM()MEASURE_WITH_UNIT(RATIO_MEASURE({v}),#{unit})RATIO_MEASURE_WITH_UNIT()REPRESENTATION_ITEM(''))"
                ))
            }
            ogeom_doc::MeasureKind::Count => {
                let (v, unit) = (real(value), self.ratio_unit());
                self.entity(format!(
                "(MEASURE_REPRESENTATION_ITEM()MEASURE_WITH_UNIT(COUNT_MEASURE({v}),#{unit})REPRESENTATION_ITEM(''))"
                ))
            }
        }
    }

    /// The dimensionless unit ratios and counts are stated in, written on
    /// first use.
    fn ratio_unit(&mut self) -> u64 {
        if let Some(unit) = self.ratio_unit {
            return unit;
        }
        let exponents = self.entity("DIMENSIONAL_EXPONENTS(0.,0.,0.,0.,0.,0.,0.)".into());
        let unit = self.entity(format!("(NAMED_UNIT(#{exponents})RATIO_UNIT())"));
        self.ratio_unit = Some(unit);
        unit
    }

    fn length_measure(&mut self, value: f64, lu: u64, name: &str) -> u64 {
        let v = real(value);
        self.entity(format!(
            "(LENGTH_MEASURE_WITH_UNIT()MEASURE_REPRESENTATION_ITEM()MEASURE_WITH_UNIT(LENGTH_MEASURE({v}),#{lu})REPRESENTATION_ITEM('{name}'))"
        ))
    }

    /// A styled item colouring one written entity.
    fn styled_item(&mut self, item: u64, colour: ogeom_doc::Colour) -> u64 {
        let psa = self.surface_style(colour);
        self.entity(format!("STYLED_ITEM('',(#{psa}),#{item})"))
    }

    /// A presentation style assignment painting both sides of a surface.
    fn surface_style(&mut self, colour: ogeom_doc::Colour) -> u64 {
        let rgb = self.entity(format!(
            "COLOUR_RGB('',{},{},{})",
            real(colour.r),
            real(colour.g),
            real(colour.b)
        ));
        let fasc = self.entity(format!("FILL_AREA_STYLE_COLOUR('',#{rgb})"));
        let fas = self.entity(format!("FILL_AREA_STYLE('',(#{fasc}))"));
        let ssfa = self.entity(format!("SURFACE_STYLE_FILL_AREA(#{fas})"));
        let sss = self.entity(format!("SURFACE_SIDE_STYLE('',(#{ssfa}))"));
        let ssu = self.entity(format!("SURFACE_STYLE_USAGE(.BOTH.,#{sss})"));
        self.entity(format!("PRESENTATION_STYLE_ASSIGNMENT((#{ssu}))"))
    }

    /// A styled item that gives an entity no style: what an instance's
    /// colour overrides on an entity with no colour of its own.
    fn null_styled_item(&mut self, item: u64) -> u64 {
        let psa = self.entity("PRESENTATION_STYLE_ASSIGNMENT((NULL_STYLE(.NULL.)))".to_owned());
        self.entity(format!("STYLED_ITEM('',(#{psa}),#{item})"))
    }

    /// A surface colour over one written entity in the context of one
    /// instance's representation relationship, overriding `over`.
    fn overriding_styled_item(
        &mut self,
        item: u64,
        colour: ogeom_doc::Colour,
        over: u64,
        context: u64,
    ) -> u64 {
        let psa = self.surface_style(colour);
        self.entity(format!(
            "CONTEXT_DEPENDENT_OVER_RIDING_STYLED_ITEM('',(#{psa}),#{item},#{over},(#{context}))"
        ))
    }

    /// A styled item colouring one written edge: a continuous curve style
    /// of the conventional display width.
    fn curve_styled_item(&mut self, item: u64, colour: ogeom_doc::Colour) -> u64 {
        let font = match self.curve_font {
            Some(font) => font,
            None => {
                let font = self.entity("DRAUGHTING_PRE_DEFINED_CURVE_FONT('continuous')".into());
                self.curve_font = Some(font);
                font
            }
        };
        let rgb = self.entity(format!(
            "COLOUR_RGB('',{},{},{})",
            real(colour.r),
            real(colour.g),
            real(colour.b)
        ));
        let style = self.entity(format!(
            "CURVE_STYLE('',#{font},POSITIVE_LENGTH_MEASURE(0.1),#{rgb})"
        ));
        let psa = self.entity(format!("PRESENTATION_STYLE_ASSIGNMENT((#{style}))"));
        self.entity(format!("STYLED_ITEM('',(#{psa}),#{item})"))
    }
}

/// Every part under `product`, itself if it is one, each once.
fn parts_under(document: &Document, product: ProductId) -> Vec<ProductId> {
    let mut out = Vec::new();
    let mut seen = ogeom_core::FastSet::default();
    let mut stack = vec![product];
    while let Some(id) = stack.pop() {
        if !seen.insert(id) {
            continue;
        }
        match document.get(id).map(|p| &p.kind) {
            Some(ProductKind::Part { .. }) => out.push(id),
            Some(ProductKind::Assembly { children }) => {
                stack.extend(children.iter().rev().map(|i| i.product));
            }
            None => {}
        }
    }
    out
}

/// The words of AP242's `simple_datum_reference_modifier`, lower-case:
/// the modifiers a datum reference may state by word, read and written.
pub(super) const SIMPLE_DATUM_REFERENCE_MODIFIERS: [&str; 22] = [
    "any_cross_section",
    "any_longitudinal_section",
    "basic",
    "contacting_feature",
    "degree_of_freedom_constraint_u",
    "degree_of_freedom_constraint_v",
    "degree_of_freedom_constraint_w",
    "degree_of_freedom_constraint_x",
    "degree_of_freedom_constraint_y",
    "degree_of_freedom_constraint_z",
    "distance_variable",
    "free_state",
    "least_material_requirement",
    "line",
    "major_diameter",
    "maximum_material_requirement",
    "minor_diameter",
    "orientation",
    "pitch_diameter",
    "plane",
    "point",
    "translation",
];

/// The tolerance kinds AP242 derives from
/// `geometric_tolerance_with_datum_reference`: their simple form states the
/// datum list itself. The others take one only in the complex form.
const REFERENCES_DATUMS: [&str; 8] = [
    "ANGULARITY_TOLERANCE",
    "CIRCULAR_RUNOUT_TOLERANCE",
    "COAXIALITY_TOLERANCE",
    "CONCENTRICITY_TOLERANCE",
    "PARALLELISM_TOLERANCE",
    "PERPENDICULARITY_TOLERANCE",
    "SYMMETRY_TOLERANCE",
    "TOTAL_RUNOUT_TOLERANCE",
];

/// The form tolerance kinds, which control a feature's shape alone: in
/// both schemas each kind's `wr1` forbids it a datum reference.
const FORM_TOLERANCES: [&str; 4] = [
    "CYLINDRICITY_TOLERANCE",
    "FLATNESS_TOLERANCE",
    "ROUNDNESS_TOLERANCE",
    "STRAIGHTNESS_TOLERANCE",
];

/// Why neither schema can state `tolerance`, if so: a kind neither has, a
/// negative magnitude, a kind that references datums without one, or a
/// form tolerance with one. The reader leaves such a tolerance out.
pub(super) fn tolerance_fault(tolerance: &ogeom_doc::GeometricTolerance) -> Option<String> {
    let keyword = format!("{}_TOLERANCE", tolerance.kind.to_uppercase());
    let requires_datums = REFERENCES_DATUMS.contains(&keyword.as_str());
    let form = FORM_TOLERANCES.contains(&keyword.as_str());
    if !requires_datums
        && !form
        && !matches!(
            keyword.as_str(),
            "LINE_PROFILE_TOLERANCE" | "POSITION_TOLERANCE" | "SURFACE_PROFILE_TOLERANCE"
        )
    {
        return Some(format!("unknown geometric tolerance '{keyword}'"));
    }
    if tolerance.magnitude < 0.0 || (requires_datums && tolerance.datums.is_empty()) {
        return Some(format!(
            "{keyword} needs a nonnegative magnitude and its required datums"
        ));
    }
    if form && !tolerance.datums.is_empty() {
        return Some(format!(
            "{keyword} '{}' references datums, which {keyword}.wr1 forbids a form tolerance",
            tolerance.name
        ));
    }
    None
}

/// Why neither schema can state `dimension`, if so: it has no value, or
/// its plus-minus tolerance's upper bound is not above its lower, which
/// `TOLERANCE_VALUE.wr1` forbids. The reader leaves such a dimension out.
pub(super) fn dimension_fault(dimension: &ogeom_doc::Dimension) -> Option<String> {
    let name = &dimension.name;
    if dimension.values.is_empty() {
        return Some(format!(
            "SHAPE_DIMENSION_REPRESENTATION '{name}' has no values"
        ));
    }
    if dimension.plus.is_some() || dimension.minus.is_some() {
        let (lower, upper) = (
            dimension.minus.unwrap_or(0.0),
            dimension.plus.unwrap_or(0.0),
        );
        if upper.partial_cmp(&lower) != Some(std::cmp::Ordering::Greater) {
            return Some(format!(
                "the TOLERANCE_VALUE of dimension '{name}' has the upper bound {upper}, not \
                 above its lower bound {lower}, which TOLERANCE_VALUE.wr1 forbids"
            ));
        }
    }
    None
}

/// Why `target` cannot be written, if so: a size that is not a positive
/// length. Neither schema bounds a target's sizes, but a pad of no extent,
/// or of a negative one, is no pad. The reader leaves such a target out.
pub(super) fn target_fault(target: &ogeom_doc::DatumTarget) -> Option<String> {
    let sizes = match target.kind {
        ogeom_doc::DatumTargetKind::Point => vec![],
        ogeom_doc::DatumTargetKind::Line { length } => vec![("length", length)],
        ogeom_doc::DatumTargetKind::Rectangle { length, width } => {
            vec![("length", length), ("width", width)]
        }
        ogeom_doc::DatumTargetKind::Circle { diameter } => vec![("diameter", diameter)],
    };
    let (size, value) = sizes
        .into_iter()
        .find(|&(_, value)| !(value.is_finite() && value > 0.0))?;
    Some(format!(
        "PLACED_DATUM_TARGET_FEATURE '{}' has the {size} {value}, where a target's size is a \
         positive length",
        target.identifier()
    ))
}

/// Whether AP214 has no valid form for `tolerance` where AP242 has one:
/// more datum references than the kind's AP214 `wr1` allows, or a line
/// profile, whose AP214 `wr2` asks for an affected plane the document
/// holds no form of.
fn beyond_ap214_tolerance(tolerance: &ogeom_doc::GeometricTolerance) -> bool {
    let references = tolerance.datums.len();
    match tolerance.kind.to_ascii_lowercase().as_str() {
        "concentricity" => references > 1,
        "angularity" | "circular_runout" | "coaxiality" | "parallelism" | "total_runout" => {
            references > 2
        }
        "perpendicularity" | "position" | "surface_profile" | "symmetry" => references > 3,
        "line_profile" => true,
        _ => false,
    }
}

/// Whether AP214 has no valid form for `dimension` where AP242 has one:
/// AP214's `SHAPE_DIMENSION_REPRESENTATION` holds at most three values
/// (`wr2`), each real one positive (`wr3`). A count is no real.
fn beyond_ap214_dimension(dimension: &ogeom_doc::Dimension) -> bool {
    dimension.values.len() > 3
        || (dimension.kind != ogeom_doc::MeasureKind::Count
            && dimension
                .values
                .iter()
                .any(|v| v.partial_cmp(&0.0) != Some(std::cmp::Ordering::Greater)))
}

/// A datum reference modifier's place in [`datum_modifier_set`]: its
/// word, or its kind and the bits of its value.
fn modifier_key(modifier: &ogeom_doc::DatumModifier) -> String {
    match modifier {
        ogeom_doc::DatumModifier::Simple(word) => word.to_ascii_lowercase(),
        ogeom_doc::DatumModifier::WithValue { kind, value } => {
            format!("{}={:x}", kind.word(), value.to_bits())
        }
    }
}

/// The modifiers of a datum reference as the SET the schema makes them:
/// each once, simple words lower-case, ordered by word and then by kind
/// and value, so references stating one set in any order compare equal.
pub(super) fn datum_modifier_set(
    modifiers: &[ogeom_doc::DatumModifier],
) -> Vec<ogeom_doc::DatumModifier> {
    let mut set: Vec<(String, ogeom_doc::DatumModifier)> = modifiers
        .iter()
        .map(|modifier| {
            let modifier = match modifier {
                ogeom_doc::DatumModifier::Simple(word) => {
                    ogeom_doc::DatumModifier::Simple(word.to_ascii_lowercase())
                }
                other => other.clone(),
            };
            (modifier_key(&modifier), modifier)
        })
        .collect();
    set.sort_by(|a, b| a.0.cmp(&b.0));
    set.dedup_by(|a, b| a.0 == b.0);
    set.into_iter().map(|(_, modifier)| modifier).collect()
}

/// A tolerance's modifier words as the SET the schema makes them: each
/// once, lower-case, in word order.
pub(super) fn tolerance_modifier_set(words: &[String]) -> Vec<String> {
    let mut set: Vec<String> = words.iter().map(|w| w.to_ascii_lowercase()).collect();
    set.sort_unstable();
    set.dedup();
    set
}

/// A datum system's identity by value: each reference's datums, by
/// their index, and its modifier set, in precedence order.
fn system_key(references: &[(Vec<usize>, &ogeom_doc::DatumReference)]) -> String {
    let mut key = String::new();
    for (datums, reference) in references {
        let set: Vec<String> = datum_modifier_set(&reference.modifiers)
            .iter()
            .map(modifier_key)
            .collect();
        let _ = write!(key, "{datums:?}{set:?};");
    }
    key
}

/// Whether a placement keeps every surface's parameters: no scale, no
/// mirror.
fn rigid(placement: &Transform) -> bool {
    (placement.scale_factor() - 1.0).abs() <= 1e-12 && placement.preserves_handedness()
}

/// Whether a curve goes out in this kernel's own parameterization: the
/// analytic spellings STEP parameterizes the same way, in right-handed
/// frames and running forward, a spline as itself, an offset of one of
/// these. Everything else goes out as a conversion with a parameter of its
/// own.
fn curve_states_parameter(curve: &Curve) -> bool {
    match curve {
        Curve::Line(_) | Curve::BSpline(_) => true,
        Curve::Circle(c) => {
            !c.is_reversed() && c.circle().frame().handedness() == Handedness::Right
        }
        Curve::Ellipse(e) => {
            !e.is_reversed() && e.ellipse().frame().handedness() == Handedness::Right
        }
        Curve::Hyperbola(h) => {
            !h.is_reversed() && h.hyperbola().frame().handedness() == Handedness::Right
        }
        Curve::Offset(o) => curve_states_parameter(o.basis()),
        _ => false,
    }
}

/// `e`, a refusal to write construction item `name`, naming it.
fn naming(e: ogeom_core::OgeomError, name: &str) -> ogeom_core::OgeomError {
    use ogeom_core::{Cause, OgeomError as E};
    let named = |cause: Cause| Cause::from(format!("construction item '{name}': {cause}"));
    match e {
        E::Domain(cause) => E::Domain(named(cause)),
        E::Construction(cause) => E::Construction(named(cause)),
        other => other,
    }
}

/// A guaranteed bound for `curve` over `range`, which may run past the
/// curve's own domain where the file's spelling of the curve goes on
/// there: a line, an open conic or an offset of one, running on as its
/// own formula, and a periodic curve. A curve whose formula ends at its
/// domain is refused for a range past it.
fn curve_window_bounds(
    curve: &Curve,
    range: (f64, f64),
    tol: Tolerances,
) -> OgeomResult<ogeom_math::Aabb> {
    let (lo, hi) = curve.domain();
    let eps = tol.parametric();
    if (range.0 >= lo - eps && range.1 <= hi + eps) || curve.is_periodic() {
        return ogeom_algo::measure::curve_bounds_over(curve, range, tol);
    }
    let Some(running) = running_on(curve, range) else {
        ogeom_bail!(
            Domain,
            "the range [{}, {}] leaves the curve's domain [{lo}, {hi}], and no bound \
             of the curve holds there",
            range.0,
            range.1
        );
    };
    ogeom_algo::measure::curve_bounds_over(&running, range, tol)
}

/// `curve` over a domain holding `range`, tracing the same points at the
/// same parameters: a line or a forward open conic widened, an offset
/// over its basis so widened, and a forward trim as its basis, whose
/// parameter it shares. `None` for a curve whose formula does not go on.
fn running_on(curve: &Curve, range: (f64, f64)) -> Option<Curve> {
    let (lo, hi) = curve.domain();
    if (range.0 >= lo && range.1 <= hi) || curve.is_periodic() {
        return Some(curve.clone());
    }
    match curve {
        Curve::Offset(o) => {
            let basis = running_on(o.basis(), range)?;
            ogeom_geom::OffsetCurve::new(basis, o.distance(), o.reference())
                .ok()
                .map(|offset| Curve::Offset(Box::new(offset)))
        }
        Curve::Trimmed(t) if !t.is_reversed() => running_on(t.basis(), range),
        other => other.widened((range.0.min(lo), range.1.max(hi))),
    }
}

/// A guaranteed bound for `surface` over the window `u` by `v`, which may
/// run past the surface's own domain where the surface goes on there.
///
/// A plane is affine in its parameters, so the window's corners span it.
/// A cylinder or a cone is bounded between its circles at the window's
/// heights, a sphere or a torus as a whole, an offset within its distance
/// of its basis's bound, and a sweep by its curve's bound over the window
/// swept or revolved. A spline is bounded as a whole, which encloses a
/// window inside its domain; a window outside it is refused. A trim shares
/// its basis's parameters and is written as its basis, so its window is
/// its basis's.
fn window_bounds(
    surface: &SurfaceGeometry,
    u: (f64, f64),
    v: (f64, f64),
    tol: Tolerances,
) -> OgeomResult<ogeom_math::Aabb> {
    use ogeom_algo::surface_bounds;
    use ogeom_math::Aabb;
    Ok(match surface {
        SurfaceGeometry::Plane(p) => {
            let mut out = Aabb::EMPTY;
            for (a, b) in [(u.0, v.0), (u.0, v.1), (u.1, v.0), (u.1, v.1)] {
                out = out.with_point(p.point_at(a, b, tol)?);
            }
            out
        }
        SurfaceGeometry::Cylinder(c) => surface_bounds(
            &SurfaceGeometry::Cylinder(ogeom_geom::CylinderSurface::new(c.cylinder(), v)?),
            tol,
        )?,
        SurfaceGeometry::Cone(c) => surface_bounds(
            &SurfaceGeometry::Cone(ogeom_geom::ConeSurface::new(c.cone(), v)?),
            tol,
        )?,
        SurfaceGeometry::Sphere(_) | SurfaceGeometry::Torus(_) => surface_bounds(surface, tol)?,
        // A point is its basis's moved the distance along a unit normal,
        // which rounds to within a few ulps of each.
        SurfaceGeometry::Offset(o) => {
            let basis = window_bounds(o.basis(), u, v, tol)?;
            let d = o.distance().abs();
            basis.expanded(TURN_ROUNDING.mul_add(d + largest(&basis), d))
        }
        SurfaceGeometry::Extrusion(e) => {
            let base = curve_window_bounds(e.curve(), u, tol)?;
            let at = |s: f64| base.transformed(&Transform::translation(e.direction() * s));
            at(v.0).union(&at(v.1))
        }
        // Every point of the window lies on a circle about the axis through
        // a point of the curve's window, no farther from the axis than the
        // farthest corner of that window's box. The turn rounds by under
        // eighteen ulps of the largest coordinate of the curve's point and
        // of the axis point together, the distance and the projection by
        // under ten more: twice [`TURN_ROUNDING`] of that sum holds both.
        SurfaceGeometry::Revolution(r) => {
            let curve = curve_window_bounds(r.curve(), v, tol)?;
            let axis = r.axis();
            let mut reach: f64 = 0.0;
            let mut along = Aabb::EMPTY;
            for corner in curve.corners() {
                reach = reach.max(axis.distance_to(corner));
                along = along.with_point(axis.project(corner));
            }
            let radial = Vector::splat(reach);
            let pivot = largest(&Aabb::of_point(axis.location));
            match (along.low(), along.high()) {
                (Some(low), Some(high)) => Aabb::of_corners(low - radial, high + radial)
                    .expanded(2.0 * TURN_ROUNDING * (largest(&curve) + pivot)),
                _ => Aabb::EMPTY,
            }
        }
        SurfaceGeometry::BSpline(_) => {
            ogeom_geom::TrimmedSurface::new(surface.clone(), u, v, tol)?;
            surface_bounds(surface, tol)?
        }
        SurfaceGeometry::Trimmed(t) => window_bounds(t.basis(), u, v, tol)?,
    })
}

/// Sixteen ulps, relative: twice the eight roundings a coordinate summed
/// from at most four terms, each of at most three rounded factors, carries.
const TURN_ROUNDING: f64 = 16.0 * f64::EPSILON;

/// The largest magnitude of any coordinate of `bound`.
fn largest(bound: &ogeom_math::Aabb) -> f64 {
    bound.low().zip(bound.high()).map_or(0.0, |(low, high)| {
        low.to_array()
            .into_iter()
            .chain(high.to_array())
            .fold(0.0, |m, x| m.max(x.abs()))
    })
}

/// Whether a surface goes out in this kernel's own parameterization: the
/// elementary surfaces in right-handed frames, splines as themselves, and
/// sweeps and offsets of curves and surfaces that do.
fn surface_states_parameters(surface: &SurfaceGeometry) -> bool {
    let right = |frame: Frame| frame.handedness() == Handedness::Right;
    match surface {
        SurfaceGeometry::Plane(s) => right(s.plane().frame()),
        SurfaceGeometry::Cylinder(s) => right(s.cylinder().frame()),
        SurfaceGeometry::Cone(s) => right(s.cone().frame()),
        SurfaceGeometry::Sphere(s) => right(s.sphere().frame()),
        SurfaceGeometry::Torus(s) => right(s.torus().frame()),
        SurfaceGeometry::BSpline(_) => true,
        SurfaceGeometry::Revolution(r) => curve_states_parameter(r.curve()),
        SurfaceGeometry::Extrusion(e) => curve_states_parameter(e.curve()),
        SurfaceGeometry::Trimmed(t) => surface_states_parameters(t.basis()),
        SurfaceGeometry::Offset(o) => surface_states_parameters(o.basis()),
    }
}

/// Whether a pcurve has an exact spelling in the file over its edge's
/// curve's parameter, `pace` relating the two: a line or a spline at any
/// pace, a circle or ellipse running forward in a right-handed frame at
/// the curve's own, or a forward trim of one of these, which states its
/// basis.
fn planar_stated(curve: &PlanarCurve, pace: Pace) -> bool {
    match curve {
        PlanarCurve::Line(_) | PlanarCurve::BSpline(_) => true,
        PlanarCurve::Circle(c) => {
            pace == Pace::SAME
                && !c.is_reversed()
                && c.circle().frame().handedness() == Handedness::Right
        }
        PlanarCurve::Ellipse(e) => {
            pace == Pace::SAME
                && !e.is_reversed()
                && e.ellipse().frame().handedness() == Handedness::Right
        }
        PlanarCurve::Trimmed(t) => !t.is_reversed() && planar_stated(t.basis(), pace),
        PlanarCurve::Hyperbola(_) | PlanarCurve::Offset(_) | PlanarCurve::Trig(_) => false,
    }
}

/// A Part 21 real: shortest round-trip form, decimal point guaranteed,
/// exponent uppercased.
fn real(v: f64) -> String {
    if !v.is_finite() {
        NON_FINITE.with(|seen| seen.set(true));
        return "0.0".into();
    }
    let mut s = format!("{v:?}");
    if let Some(e) = s.find(['e', 'E']) {
        let (mantissa, exponent) = s.split_at(e);
        let mut m = mantissa.to_string();
        if !m.contains('.') {
            m.push_str(".0");
        }
        s = format!("{m}E{}", &exponent[1..]);
    } else if !s.contains('.') {
        s.push_str(".0");
    }
    s
}

/// Entity ids as a Part 21 list's contents: `#1,#2,#3`.
fn reference_list(ids: &[u64]) -> String {
    ids.iter()
        .map(|i| format!("#{i}"))
        .collect::<Vec<_>>()
        .join(",")
}

/// A string literal's body, quotes doubled per Part 21.
fn escape(s: &str) -> String {
    // Part 21 strings are ASCII: a quote is doubled, a backslash doubled,
    // and every run of characters past ASCII written as UTF-16 in hex
    // between `\X2\` and `\X0\`.
    let mut out = String::with_capacity(s.len());
    let mut wide: Vec<u16> = Vec::new();
    let flush = |wide: &mut Vec<u16>, out: &mut String| {
        if wide.is_empty() {
            return;
        }
        out.push_str("\\X2\\");
        for unit in wide.drain(..) {
            out.push_str(&format!("{unit:04X}"));
        }
        out.push_str("\\X0\\");
    };
    for c in s.chars() {
        if c.is_ascii() {
            flush(&mut wide, &mut out);
            match c {
                '\'' => out.push_str("''"),
                '\\' => out.push_str("\\\\"),
                _ => out.push(c),
            }
        } else {
            let mut units = [0_u16; 2];
            wide.extend_from_slice(c.encode_utf16(&mut units));
        }
    }
    flush(&mut wide, &mut out);
    out
}

/// Knots as STEP states them: distinct values with multiplicities.
fn compress_knots(knots: &[f64]) -> (Vec<usize>, Vec<f64>) {
    let mut mults = Vec::new();
    let mut values = Vec::new();
    for &k in knots {
        match values.last() {
            Some(&last) if k == last => {
                if let Some(m) = mults.last_mut() {
                    *m += 1;
                }
            }
            _ => {
                values.push(k);
                mults.push(1);
            }
        }
    }
    (mults, values)
}

/// A rigid transform quantized to bits, for per-placement deduplication.
fn transform_bits(t: &Transform) -> [u64; 3] {
    let p = t.apply(Point::new(0.123_456_789, 9.87, -3.21));
    [p.x.to_bits(), p.y.to_bits(), p.z.to_bits()]
}

/// A location resolved to the rigid transform it composes to.
fn location_transform(location: &ogeom_topo::Location, model: &Model) -> OgeomResult<Transform> {
    let mut out = Transform::IDENTITY;
    for &(datum, power) in location.chain() {
        let Some(t) = model.datums().get(datum) else {
            ogeom_bail!(Dangling, "an instance placement names a missing datum");
        };
        let step = if power >= 0 { t } else { t.inverse()? };
        for _ in 0..power.unsigned_abs() {
            out = out * step;
        }
    }
    Ok(out)
}

#[cfg(test)]
mod escape_tests {
    /// Names past ASCII, quotes and backslashes survive a write and a read.
    #[test]
    fn strings_round_trip_through_part_21_escapes() {
        for name in [
            "Welle \u{f8}10",
            "\u{65e5}\u{672c}",
            "it's",
            "back\\slash",
            "emoji \u{1f600} end",
        ] {
            let written = super::escape(name);
            assert!(written.is_ascii(), "{written}");
            let read = super::super::parse::decode_escapes(&written.replace("''", "'"));
            assert_eq!(read, name, "{written}");
        }
        // Escapes as other exporters write them.
        assert_eq!(super::super::parse::decode_escapes("\\X\\F8"), "\u{f8}");
        assert_eq!(super::super::parse::decode_escapes("a\\S\\xb"), "a\u{f8}b");
        assert_eq!(super::super::parse::decode_escapes("\\PA\\ok"), "ok");
    }
}
