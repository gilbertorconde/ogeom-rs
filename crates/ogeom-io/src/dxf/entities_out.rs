//! The R2000 writer: a drawing's entities as written, with its unit and
//! layers.
//!
//! An R2000 (AC1015) file is read by its handles: every table, table entry,
//! block, entity and object carries one, and each names its owner. The
//! file holds what a strict reader asks for and nothing besides:
//!
//! - HEADER: `$ACADVER`, `$DWGCODEPAGE`, `$INSUNITS`, `$MEASUREMENT`,
//!   `$TILEMODE` (open on model space) and `$HANDSEED`, the next free
//!   handle.
//! - CLASSES: layout and plot style object classes.
//! - TABLES: all nine, in the reference's order. VPORT, VIEW and UCS are
//!   empty; LTYPE holds `ByBlock`, `ByLayer`, `CONTINUOUS` and `DASHED`;
//!   LAYER holds layer `0` and the drawing's layers; STYLE holds
//!   `Standard`; APPID holds `ACAD`; DIMSTYLE lists and holds `Standard`,
//!   whose text style is STYLE `Standard`; BLOCK_RECORD holds
//!   `*Model_Space` and `*Paper_Space`.
//! - BLOCKS: the two spaces' BLOCK and ENDBLK.
//! - ENTITIES: each owned by `*Model_Space`.
//! - OBJECTS: the root dictionary, groups, the Normal plot style and
//!   the two layouts linked to their space records.

use super::{DxfCurve, DxfEntities, DxfText, unit_mm};
use core::f64::consts::TAU;
use core::fmt::Display;
use ogeom_core::{FastSet, OgeomResult, ogeom_bail};
use ogeom_math::Point2;
use std::fmt::Write as _;

/// The largest ARC angle magnitude, in radians, written without losing the
/// sweep to the conversion to degrees.
const ARC_ANGLE_LIMIT: f64 = 1e3;

/// The unit a drawing's lengths are in, written as `$INSUNITS`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DxfUnit {
    /// No unit declared (`$INSUNITS` 0).
    Unitless,
    /// Millimetres (`$INSUNITS` 4).
    Millimetre,
    /// Inches (`$INSUNITS` 1).
    Inch,
}

impl DxfUnit {
    /// The `$INSUNITS` code.
    #[must_use]
    pub fn insunits(self) -> i32 {
        match self {
            Self::Unitless => 0,
            Self::Millimetre => 4,
            Self::Inch => 1,
        }
    }
}

/// A layer: its name, and whether it draws dashed.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DxfLayer {
    /// The name: printable ASCII, none of `` < > / \ " : ; ? * | = ` , ``, no
    /// space at either end, at most 255 characters. `0` names the layer
    /// every file has.
    pub name: String,
    /// Dashed (`DASHED` linetype) rather than continuous.
    pub dashed: bool,
}

/// What an item draws.
#[derive(Debug, Clone, PartialEq)]
pub enum DxfShape {
    /// A curve, as [`read_dxf_entities`](super::read_dxf_entities) reads it.
    Curve(DxfCurve),
    /// A line of text.
    Text(DxfText),
}

/// One entity to write, and the layer it goes on.
#[derive(Debug, Clone, PartialEq)]
pub struct DxfItem {
    /// Index into [`DxfOut::layers`].
    pub layer: usize,
    /// What it draws.
    pub shape: DxfShape,
}

/// A drawing to write with [`write_dxf_entities`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DxfOut<'a> {
    /// The unit of every length.
    pub unit: DxfUnit,
    /// The layers, each declared in the LAYER table whether drawn on or not.
    pub layers: &'a [DxfLayer],
    /// The entities, written in order.
    pub items: &'a [DxfItem],
}

// Both drawing types lend the writer their geometry, including spline arrays.
#[derive(Clone, Copy)]
enum Shape<'a> {
    Curve(&'a DxfCurve),
    Text(&'a DxfText),
}

impl DxfEntities {
    /// Write this drawing as an R2000 (AC1015) ASCII DXF without sampling its curves.
    ///
    /// Curves precede labels, in each list's order. Layers are declared at first
    /// use, ignoring case, with the original spelling on each entity. Hidden
    /// curves carry their own `DASHED` linetype, so a layer can hold both kinds.
    /// An absent `$INSUNITS` stays absent. `unit_mm` must equal the scale
    /// implied by that code, not a scale factor to apply to coordinates.
    /// ARC and TEXT angles can round by a few ulps through degrees; ARC
    /// angles are written within [0, 360), and an ARC angle beyond 1e3
    /// radians in magnitude is refused.
    ///
    /// # Errors
    ///
    /// As [`write_dxf_entities`], or [`OgeomError::Construction`](ogeom_core::OgeomError::Construction)
    /// if the unit code is unknown, the supplied scale disagrees with it, or a
    /// visible curve names `HIDDEN` (always hidden to the reader).
    pub fn to_dxf(&self) -> OgeomResult<String> {
        let scale = self.insunits.and_then(unit_mm);
        if let Some(code) = self.insunits
            && code != 0
            && scale.is_none()
        {
            ogeom_bail!(Construction, "unknown DXF $INSUNITS code {code}");
        }
        if self.unit_mm != scale {
            ogeom_bail!(Construction, "unit_mm disagrees with DXF $INSUNITS");
        }
        if self
            .entities
            .iter()
            .any(|e| !e.hidden && e.layer.eq_ignore_ascii_case("HIDDEN"))
        {
            ogeom_bail!(Construction, "a visible curve cannot be on layer HIDDEN");
        }
        let curves = self
            .entities
            .iter()
            .map(|e| (e.layer.as_str(), e.hidden, Shape::Curve(&e.curve)));
        let labels = self
            .texts
            .iter()
            .map(|t| (t.layer.as_str(), false, Shape::Text(&t.text)));
        let items = curves.chain(labels);
        let layers = layer_table(items.clone().map(|(name, _, _)| (name, None)))?;
        document(self.insunits, &layers, items)
    }
}

/// Write a drawing as an R2000 (AC1015) ASCII DXF, each entity as itself.
///
/// Lines, arcs, circles, ellipses, `LWPOLYLINE`s with their bulges,
/// splines and `TEXT`, on named layers, with the unit as `$INSUNITS`.
/// Coordinates are written in their shortest exact form, so
/// [`read_dxf_entities`](super::read_dxf_entities) reads back the same
/// numbers except for ARC and TEXT angles, which round through degrees.
/// ARC angles are written within [0, 360). A spline without knots is a
/// cubic through fit points, no two consecutive ones coincident. Closed
/// splines must have coincident endpoints and, for fit points, three
/// distinct points, or, for control points, clamped knots. Closure does
/// not imply periodicity. The knot tolerance (group 42) is 1e-7, or half
/// the smallest nonzero knot span when that is smaller, so no two distinct
/// knots merge. Non-ASCII text, backslashes, carets, the first `%` of `%%`
/// and outer spaces become `\U+XXXX` escapes.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if a
/// layer's name is not one DXF allows, two names match ignoring case or a
/// layer named `HIDDEN` is not dashed, an item names no layer, a number is
/// not finite, a radius, a text height or a spline weight is not positive,
/// an ellipse's major axis is zero, its ratio outside (0, 1] or its start
/// and end parameters equal, a polyline has fewer than two vertices, a
/// spline has invalid knots, degree, fit points, closure or weights, an
/// arc's sweep is within 1e-12 radians of none or a full turn or an arc
/// angle exceeds 1e3 radians in magnitude,
/// a count exceeds its group code's range, or text exceeds 2049 encoded
/// characters or contains controls or characters outside the BMP.
pub fn write_dxf_entities(drawing: &DxfOut<'_>) -> OgeomResult<String> {
    // The reader takes every curve on layer HIDDEN for a hidden one.
    if let Some(hidden) = drawing
        .layers
        .iter()
        .find(|l| !l.dashed && l.name.eq_ignore_ascii_case("HIDDEN"))
    {
        ogeom_bail!(
            Construction,
            "layer {:?} reads back as HIDDEN, so it must be dashed",
            hidden.name
        );
    }
    let layers = layer_table(
        drawing
            .layers
            .iter()
            .map(|l| (l.name.as_str(), Some(l.dashed))),
    )?;
    for item in drawing.items {
        if item.layer >= drawing.layers.len() {
            ogeom_bail!(
                Construction,
                "an item names layer {}, of {} layers",
                item.layer,
                drawing.layers.len()
            );
        }
    }
    let items = drawing.items.iter().map(|item| {
        let shape = match &item.shape {
            DxfShape::Curve(curve) => Shape::Curve(curve),
            DxfShape::Text(text) => Shape::Text(text),
        };
        (drawing.layers[item.layer].name.as_str(), false, shape)
    });
    document(Some(drawing.unit.insunits()), &layers, items)
}

fn document<'a>(
    insunits: Option<i32>,
    layers: &[(&str, bool)],
    items: impl Iterator<Item = (&'a str, bool, Shape<'a>)>,
) -> OgeomResult<String> {
    if i16::try_from(layers.len()).is_err() {
        ogeom_bail!(Construction, "DXF layer count exceeds group 70's range");
    }

    let mut w = Writer::default();
    // Tables point forward into OBJECTS, and layouts point back into TABLES.
    let links = ObjectLinks {
        normal: w.handle(),
        model: w.handle(),
        paper: w.handle(),
    };
    let tables = w.tables(layers, &links);
    let blocks = w.blocks(&tables);
    let entities = w.entities(items, tables.model_space)?;
    let objects = w.objects(&tables, &links);

    let mut out = String::new();
    section(&mut out, "HEADER", &{
        let mut s = String::new();
        variable(&mut s, "$ACADVER", &[(1, "AC1015".into())]);
        variable(&mut s, "$DWGCODEPAGE", &[(3, "ANSI_1252".into())]);
        if let Some(code) = insunits {
            variable(&mut s, "$INSUNITS", &[(70, code.to_string())]);
        }
        // Imperial: inches, feet, miles, microinches, mils and yards.
        let metric = u8::from(!matches!(insunits, Some(1..=3 | 8..=10)));
        variable(&mut s, "$MEASUREMENT", &[(70, metric.to_string())]);
        // Without it a reader opens the empty paper space layout.
        variable(&mut s, "$TILEMODE", &[(70, "1".into())]);
        variable(&mut s, "$HANDSEED", &[(5, format!("{:X}", w.next))]);
        s
    });
    section(&mut out, "CLASSES", &classes());
    section(&mut out, "TABLES", &tables.text);
    section(&mut out, "BLOCKS", &blocks);
    section(&mut out, "ENTITIES", &entities);
    section(&mut out, "OBJECTS", &objects);
    out.push_str("0\nEOF\n");
    Ok(out)
}

fn finite(values: &[f64], what: &str) -> OgeomResult<()> {
    if values.iter().any(|v| !v.is_finite()) {
        ogeom_bail!(Construction, "a {what} has a coordinate that is not finite");
    }
    Ok(())
}

fn positive(value: f64, what: &str) -> OgeomResult<()> {
    if !(value.is_finite() && value > 0.0) {
        ogeom_bail!(Construction, "a {what} must be positive; found {value}");
    }
    Ok(())
}

// An explicit layer declaration must be unique. An entity reference (None)
// may repeat a name, including with different case.
fn layer_table<'a>(
    layers: impl Iterator<Item = (&'a str, Option<bool>)>,
) -> OgeomResult<Vec<(&'a str, bool)>> {
    let mut table = Vec::new();
    let mut seen = FastSet::default();
    let mut key = String::new();
    for (name, dashed) in layers {
        let allowed = |c: char| c.is_ascii_graphic() || c == ' ';
        if name.is_empty()
            || name.len() > 255
            || name.starts_with(' ')
            || name.ends_with(' ')
            || !name.chars().all(allowed)
            || name.contains([
                '<', '>', '/', '\\', '"', ':', ';', '?', '*', '|', '=', '`', ',',
            ])
        {
            ogeom_bail!(Construction, "{name:?} is not a DXF layer name");
        }
        key.clear();
        key.push_str(name);
        key.make_ascii_uppercase();
        if seen.contains(&key) {
            if dashed.is_some() {
                ogeom_bail!(Construction, "layer {name:?} is declared twice");
            }
            continue;
        }
        seen.insert(core::mem::take(&mut key));
        table.push((name, dashed.unwrap_or(false)));
    }
    if !seen.contains("0") {
        table.insert(0, ("0", false));
    }
    Ok(table)
}

fn check_shape(shape: Shape<'_>) -> OgeomResult<()> {
    match shape {
        Shape::Curve(DxfCurve::Line { start, end }) => {
            finite(&[start.x, start.y, end.x, end.y], "line")
        }
        Shape::Curve(DxfCurve::Circle { centre, radius }) => {
            finite(&[centre.x, centre.y], "circle")?;
            positive(*radius, "circle's radius")
        }
        Shape::Curve(DxfCurve::Arc {
            centre,
            radius,
            start_angle,
            end_angle,
        }) => {
            let (start, end) = (turn_degrees(*start_angle), turn_degrees(*end_angle));
            finite(&[centre.x, centre.y, start, end], "arc")?;
            // Up to 1e3 radians an angle is below 5.8e4 degrees, where one
            // ulp is at most 7.3e-12 degrees (1.3e-13 radians), so the
            // conversion's roundoff stays far below the sweep guard. Beyond
            // it the written sweep can drift by degrees.
            if start_angle.abs() > ARC_ANGLE_LIMIT || end_angle.abs() > ARC_ANGLE_LIMIT {
                ogeom_bail!(
                    Construction,
                    "a DXF arc angle beyond {ARC_ANGLE_LIMIT} radians cannot be written \
                     precisely; reduce it to a few turns"
                );
            }
            // Through degrees and the reduction to one turn each angle
            // rounds by a few ulps of 360 degrees, about 1e-13 degrees. A
            // sweep within 1e-12 radians (5.7e-11 degrees) of none or a
            // full turn cannot be told from that roundoff.
            let sweeps = [
                (end_angle - start_angle).rem_euclid(TAU),
                (end - start).rem_euclid(360.0).to_radians(),
            ];
            if sweeps.iter().any(|s| *s <= 1e-12 || *s >= TAU - 1e-12) {
                ogeom_bail!(
                    Construction,
                    "a DXF arc has zero sweep; use a circle for a full turn"
                );
            }
            positive(*radius, "arc's radius")
        }
        Shape::Curve(DxfCurve::Ellipse {
            centre,
            major,
            ratio,
            start_param,
            end_param,
        }) => {
            finite(
                &[
                    centre.x,
                    centre.y,
                    major.x,
                    major.y,
                    *start_param,
                    *end_param,
                ],
                "ellipse",
            )?;
            if major.x == 0.0 && major.y == 0.0 {
                ogeom_bail!(Construction, "an ellipse's major axis is zero");
            }
            if !(*ratio > 0.0 && *ratio <= 1.0) {
                ogeom_bail!(
                    Construction,
                    "an ellipse's minor-to-major ratio is in (0, 1]; found {ratio}"
                );
            }
            // Readers disagree whether equal parameters draw nothing or the
            // whole ellipse. A full ellipse runs from 0 to 2 pi.
            if start_param == end_param {
                ogeom_bail!(
                    Construction,
                    "an ellipse's start and end parameters are equal ({start_param})"
                );
            }
            Ok(())
        }
        Shape::Curve(DxfCurve::Polyline { vertices, .. }) => {
            if i32::try_from(vertices.len()).is_err() {
                ogeom_bail!(
                    Construction,
                    "polyline vertex count exceeds group 90's range"
                );
            }
            if vertices.len() < 2 {
                ogeom_bail!(
                    Construction,
                    "a polyline needs two vertices; found {}",
                    vertices.len()
                );
            }
            for (p, bulge) in vertices {
                finite(&[p.x, p.y, *bulge], "polyline")?;
            }
            Ok(())
        }
        Shape::Curve(DxfCurve::Spline {
            degree,
            knots,
            control_points,
            weights,
            closed,
        }) => check_spline(*degree, knots, control_points, weights.as_deref(), *closed),
        Shape::Text(text) => {
            finite(&[text.at.x, text.at.y, text.angle.to_degrees()], "text")?;
            positive(text.height, "text's height")
        }
    }
}

fn check_spline(
    degree: usize,
    knots: &[f64],
    points: &[Point2],
    weights: Option<&[f64]>,
    closed: bool,
) -> OgeomResult<()> {
    if !(1..=11).contains(&degree) {
        ogeom_bail!(
            Construction,
            "DXF spline degree must be 1 through 11; found {degree}"
        );
    }
    // Groups 72 through 74 are signed 16-bit integers.
    if i16::try_from(knots.len()).is_err() || i16::try_from(points.len()).is_err() {
        ogeom_bail!(
            Construction,
            "spline knot or point count exceeds the DXF range"
        );
    }
    for p in points {
        finite(&[p.x, p.y], "spline")?;
    }
    if closed && points.first() != points.last() {
        ogeom_bail!(Construction, "a closed spline needs coincident endpoints");
    }
    if knots.is_empty() {
        if degree != 3 {
            ogeom_bail!(Construction, "a DXF spline by fit points must be cubic");
        }
        if points.len() < 2 {
            ogeom_bail!(Construction, "a spline needs two fit points");
        }
        if weights.is_some() {
            ogeom_bail!(Construction, "a spline by fit points has no weights");
        }
        // A closed cubic through fewer than three distinct points has no
        // interior to interpolate; the last point repeats the first.
        if closed {
            let mut distinct: Vec<Point2> = Vec::with_capacity(3);
            for p in &points[..points.len() - 1] {
                if !distinct.contains(p) {
                    distinct.push(*p);
                    if distinct.len() == 3 {
                        break;
                    }
                }
            }
            if distinct.len() < 3 {
                ogeom_bail!(
                    Construction,
                    "a closed spline by fit points needs three distinct points; found {}",
                    distinct.len()
                );
            }
        }
        // Chord-length parametrisation gives coincident points a zero span.
        if points.windows(2).any(|w| w[0] == w[1]) {
            ogeom_bail!(Construction, "consecutive spline fit points coincide");
        }
        return Ok(());
    }
    if points.len() <= degree {
        ogeom_bail!(
            Construction,
            "a degree-{degree} spline needs {} control points; found {}",
            degree + 1,
            points.len()
        );
    }
    if knots.len() != points.len() + degree + 1 {
        ogeom_bail!(
            Construction,
            "a degree-{degree} spline with {} control points has {} knots; found {}",
            points.len(),
            points.len() + degree + 1,
            knots.len()
        );
    }
    finite(knots, "spline's knot vector")?;
    if knots.windows(2).any(|w| w[1] < w[0]) {
        ogeom_bail!(Construction, "a spline's knots decrease");
    }
    if knot_tolerance(knots) < f64::MIN_POSITIVE {
        ogeom_bail!(
            Construction,
            "spline knots are too close for a positive knot tolerance"
        );
    }
    // The active interval is [U_degree, U_point_count]. Each basis
    // function also needs nonempty support [U_i, U_(i + degree + 1)].
    if knots[degree] == knots[points.len()]
        || knots.windows(degree + 2).any(|w| w[0] == w[degree + 1])
    {
        ogeom_bail!(
            Construction,
            "spline knots give an empty domain or basis support"
        );
    }
    // Only end knots can repeat degree + 1 times. An interior run that
    // long disconnects the curve into two independent pieces.
    if knots[1..knots.len() - 1]
        .windows(degree + 1)
        .any(|w| w[0] == w[degree])
    {
        ogeom_bail!(
            Construction,
            "interior spline knot multiplicity exceeds degree"
        );
    }
    // Only clamping guarantees interpolation of the end controls. The
    // typed curve has no periodic flag or wrapped-knot convention.
    if closed && (knots[0] != knots[degree] || knots[points.len()] != knots[knots.len() - 1]) {
        ogeom_bail!(Construction, "a closed control spline needs clamped knots");
    }
    if let Some(weights) = weights {
        if weights.len() != points.len() {
            ogeom_bail!(
                Construction,
                "a spline with {} control points has {} weights",
                points.len(),
                weights.len()
            );
        }
        for w in weights {
            positive(*w, "spline's weight")?;
        }
    }
    Ok(())
}

/// Group 42: below the smallest nonzero knot span, so a reader merges no
/// two distinct knots, and at most the DXF default of 1e-7.
fn knot_tolerance(knots: &[f64]) -> f64 {
    let span = knots
        .windows(2)
        .map(|w| w[1] - w[0])
        .filter(|d| *d > 0.0)
        .fold(f64::INFINITY, f64::min);
    (span / 2.0).min(1e-7)
}

/// An angle in degrees within [0, 360). A tiny negative angle reduces to
/// 360 in floating point; it is 0.
fn turn_degrees(radians: f64) -> f64 {
    let degrees = radians.to_degrees().rem_euclid(360.0);
    if degrees >= 360.0 { 0.0 } else { degrees }
}

fn text_group(out: &mut String, text: &str) -> OgeomResult<()> {
    out.push_str("1\n");
    let start = out.len();
    let mut chars = text.chars().peekable();
    out.reserve(text.len().min(2049));
    while let Some(c) = chars.next() {
        if c.is_control() || u32::from(c) > 0xFFFF {
            ogeom_bail!(
                Construction,
                "DXF TEXT cannot hold control or non-BMP character {c:?}"
            );
        }
        let plain = c.is_ascii_graphic()
            && !matches!(c, '\\' | '^')
            && !(c == '%' && chars.peek() == Some(&'%'))
            || c == ' ' && out.len() != start && chars.peek().is_some();
        if plain {
            out.push(c);
        } else {
            let _ = write!(out, "\\U+{:04X}", u32::from(c));
        }
        if out.len() - start > 2049 {
            ogeom_bail!(Construction, "DXF TEXT exceeds 2049 encoded characters");
        }
    }
    out.push('\n');
    Ok(())
}

struct ObjectLinks {
    normal: u64,
    model: u64,
    paper: u64,
}

fn classes() -> String {
    let mut out = String::new();
    for (kind, class) in [
        ("ACDBDICTIONARYWDFLT", "AcDbDictionaryWithDefault"),
        ("ACDBPLACEHOLDER", "AcDbPlaceHolder"),
        ("LAYOUT", "AcDbLayout"),
    ] {
        pair(&mut out, 0, "CLASS");
        pair(&mut out, 1, kind);
        pair(&mut out, 2, class);
        pair(&mut out, 3, "ObjectDBX Classes");
        pair(&mut out, 90, 0);
        pair(&mut out, 280, 0);
        pair(&mut out, 281, 0);
    }
    out
}

fn real(value: f64) -> String {
    super::real(if value == 0.0 { 0.0 } else { value })
}

/// The TABLES section, and the block records other records name as owner.
struct Tables {
    text: String,
    model_space: u64,
    paper_space: u64,
}

/// Group-coded text with a running handle count; handles start at 1.
struct Writer {
    next: u64,
}

impl Default for Writer {
    fn default() -> Self {
        Self { next: 1 }
    }
}

fn pair(out: &mut String, code: i32, value: impl Display) {
    let _ = writeln!(out, "{code}\n{value}");
}

fn point(out: &mut String, code: i32, p: Point2) {
    pair(out, code, real(p.x));
    pair(out, code + 10, real(p.y));
    pair(out, code + 20, "0.0");
}

fn section(out: &mut String, name: &str, body: &str) {
    pair(out, 0, "SECTION");
    pair(out, 2, name);
    out.push_str(body);
    pair(out, 0, "ENDSEC");
}

fn variable(out: &mut String, name: &str, values: &[(i32, String)]) {
    pair(out, 9, name);
    for (code, value) in values {
        pair(out, *code, value);
    }
}

impl Writer {
    fn handle(&mut self) -> u64 {
        let h = self.next;
        self.next += 1;
        h
    }

    /// Open a record with its handle and owner, returning the handle.
    fn record(&mut self, out: &mut String, kind: &str, owner: u64) -> u64 {
        let h = self.handle();
        open(out, kind, 5, h, owner);
        h
    }

    /// A symbol table with its entries, each written by `entry` given the
    /// table's handle.
    fn table(
        &mut self,
        out: &mut String,
        name: &str,
        count: usize,
        entries: impl FnOnce(&mut Self, &mut String, u64),
    ) {
        let h = self.open_table(out, name, count);
        entries(self, out, h);
        pair(out, 0, "ENDTAB");
    }

    /// A symbol table's header, up to its common subclass, returning its
    /// handle.
    fn open_table(&mut self, out: &mut String, name: &str, count: usize) -> u64 {
        let h = self.handle();
        pair(out, 0, "TABLE");
        pair(out, 2, name);
        pair(out, 5, format_args!("{h:X}"));
        pair(out, 330, 0);
        pair(out, 100, "AcDbSymbolTable");
        pair(out, 70, count);
        h
    }

    /// Open a table entry under a fresh handle, returning it.
    fn entry(
        &mut self,
        out: &mut String,
        kind: &str,
        owner: u64,
        subclass: &str,
        name: &str,
    ) -> u64 {
        let h = self.handle();
        entry_at(out, kind, h, owner, subclass, name);
        h
    }

    fn tables(&mut self, layers: &[(&str, bool)], links: &ObjectLinks) -> Tables {
        let mut out = String::new();
        self.table(&mut out, "VPORT", 0, |_, _, _| {});

        self.table(&mut out, "LTYPE", 4, |w, out, table| {
            let linetypes: [(&str, &str, &[f64]); 4] = [
                ("ByBlock", "", &[]),
                ("ByLayer", "", &[]),
                ("CONTINUOUS", "Solid line", &[]),
                ("DASHED", "Dashed line", &[0.5, -0.25]),
            ];
            for (name, description, pattern) in linetypes {
                w.entry(out, "LTYPE", table, "AcDbLinetypeTableRecord", name);
                pair(out, 3, description);
                pair(out, 72, 65);
                pair(out, 73, pattern.len());
                pair(
                    out,
                    40,
                    real(pattern.iter().fold(0.0, |sum, d| sum + d.abs())),
                );
                for dash in pattern {
                    pair(out, 49, real(*dash));
                    pair(out, 74, 0);
                }
            }
        });

        self.table(&mut out, "LAYER", layers.len(), |w, out, table| {
            for (name, dashed) in layers {
                w.entry(out, "LAYER", table, "AcDbLayerTableRecord", name);
                pair(out, 62, 7);
                pair(out, 6, if *dashed { "DASHED" } else { "CONTINUOUS" });
                pair(out, 370, -3); // Default lineweight.
                pair(out, 390, format_args!("{:X}", links.normal));
            }
        });

        let mut text_style = 0;
        self.table(&mut out, "STYLE", 1, |w, out, table| {
            text_style = w.entry(out, "STYLE", table, "AcDbTextStyleTableRecord", "Standard");
            pair(out, 40, "0.0");
            pair(out, 41, "1.0");
            pair(out, 50, "0.0");
            pair(out, 71, 0);
            pair(out, 42, "2.5");
            pair(out, 3, "txt");
            pair(out, 4, "");
        });
        self.table(&mut out, "VIEW", 0, |_, _, _| {});
        self.table(&mut out, "UCS", 0, |_, _, _| {});
        self.table(&mut out, "APPID", 1, |w, out, table| {
            w.entry(out, "APPID", table, "AcDbRegAppTableRecord", "ACAD");
        });
        // The DIMSTYLE table lists its entries' handles before them.
        let standard = self.handle();
        let table = self.open_table(&mut out, "DIMSTYLE", 1);
        pair(&mut out, 100, "AcDbDimStyleTable");
        pair(&mut out, 71, 1);
        pair(&mut out, 340, format_args!("{standard:X}"));
        entry_at(
            &mut out,
            "DIMSTYLE",
            standard,
            table,
            "AcDbDimStyleTableRecord",
            "Standard",
        );
        pair(&mut out, 340, format_args!("{text_style:X}")); // DIMTXSTY
        pair(&mut out, 0, "ENDTAB");

        let mut spaces = (0, 0);
        self.table(&mut out, "BLOCK_RECORD", 2, |w, out, table| {
            spaces.0 = w.entry(
                out,
                "BLOCK_RECORD",
                table,
                "AcDbBlockTableRecord",
                "*Model_Space",
            );
            pair(out, 340, format_args!("{:X}", links.model));
            spaces.1 = w.entry(
                out,
                "BLOCK_RECORD",
                table,
                "AcDbBlockTableRecord",
                "*Paper_Space",
            );
            pair(out, 340, format_args!("{:X}", links.paper));
        });
        Tables {
            text: out,
            model_space: spaces.0,
            paper_space: spaces.1,
        }
    }

    fn blocks(&mut self, tables: &Tables) -> String {
        let mut out = String::new();
        for (name, owner, paper) in [
            ("*Model_Space", tables.model_space, false),
            ("*Paper_Space", tables.paper_space, true),
        ] {
            self.record(&mut out, "BLOCK", owner);
            pair(&mut out, 100, "AcDbEntity");
            if paper {
                pair(&mut out, 67, 1);
            }
            pair(&mut out, 8, "0");
            pair(&mut out, 100, "AcDbBlockBegin");
            pair(&mut out, 2, name);
            pair(&mut out, 70, 0);
            point(&mut out, 10, Point2::new(0.0, 0.0));
            pair(&mut out, 3, name);
            pair(&mut out, 1, "");
            self.record(&mut out, "ENDBLK", owner);
            pair(&mut out, 100, "AcDbEntity");
            if paper {
                pair(&mut out, 67, 1);
            }
            pair(&mut out, 8, "0");
            pair(&mut out, 100, "AcDbBlockEnd");
        }
        out
    }

    fn entities<'a>(
        &mut self,
        items: impl Iterator<Item = (&'a str, bool, Shape<'a>)>,
        owner: u64,
    ) -> OgeomResult<String> {
        let mut out = String::new();
        for (layer, dashed, item) in items {
            check_shape(item)?;
            let kind = match item {
                Shape::Curve(DxfCurve::Line { .. }) => "LINE",
                Shape::Curve(DxfCurve::Circle { .. }) => "CIRCLE",
                Shape::Curve(DxfCurve::Arc { .. }) => "ARC",
                Shape::Curve(DxfCurve::Ellipse { .. }) => "ELLIPSE",
                Shape::Curve(DxfCurve::Polyline { .. }) => "LWPOLYLINE",
                Shape::Curve(DxfCurve::Spline { .. }) => "SPLINE",
                Shape::Text(_) => "TEXT",
            };
            self.record(&mut out, kind, owner);
            pair(&mut out, 100, "AcDbEntity");
            pair(&mut out, 8, layer);
            if dashed {
                pair(&mut out, 6, "DASHED");
            }
            shape(&mut out, item)?;
        }
        Ok(out)
    }

    fn objects(&mut self, tables: &Tables, links: &ObjectLinks) -> String {
        let mut out = String::new();
        let root = self.record(&mut out, "DICTIONARY", 0);
        pair(&mut out, 100, "AcDbDictionary");
        pair(&mut out, 281, 1);
        let group = self.handle();
        let styles = self.handle();
        let layouts = self.handle();
        for (name, handle) in [
            ("ACAD_GROUP", group),
            ("ACAD_PLOTSTYLENAME", styles),
            ("ACAD_LAYOUT", layouts),
        ] {
            pair(&mut out, 3, name);
            pair(&mut out, 350, format_args!("{handle:X}"));
        }
        object(&mut out, "DICTIONARY", group, root);
        pair(&mut out, 100, "AcDbDictionary");
        pair(&mut out, 281, 1);

        object(&mut out, "ACDBDICTIONARYWDFLT", styles, root);
        pair(&mut out, 100, "AcDbDictionary");
        pair(&mut out, 281, 1);
        pair(&mut out, 3, "Normal");
        pair(&mut out, 350, format_args!("{:X}", links.normal));
        pair(&mut out, 100, "AcDbDictionaryWithDefault");
        pair(&mut out, 340, format_args!("{:X}", links.normal));
        object(&mut out, "ACDBPLACEHOLDER", links.normal, styles);

        object(&mut out, "DICTIONARY", layouts, root);
        pair(&mut out, 100, "AcDbDictionary");
        pair(&mut out, 281, 1);
        let spaces = [
            ("Model", links.model, tables.model_space),
            ("Layout1", links.paper, tables.paper_space),
        ];
        for (name, handle, _) in spaces {
            pair(&mut out, 3, name);
            pair(&mut out, 350, format_args!("{handle:X}"));
        }
        for (tab, (name, handle, block)) in spaces.into_iter().enumerate() {
            object(&mut out, "LAYOUT", handle, layouts);
            layout(&mut out, name, tab, block);
        }
        out
    }
}

fn open(out: &mut String, kind: &str, code: i32, handle: u64, owner: u64) {
    pair(out, 0, kind);
    pair(out, code, format_args!("{handle:X}"));
    pair(out, 330, format_args!("{owner:X}"));
}

/// A table entry's opening: handle, owner, the two subclass markers, name
/// and flags.
fn entry_at(out: &mut String, kind: &str, handle: u64, owner: u64, subclass: &str, name: &str) {
    let code = if kind == "DIMSTYLE" { 105 } else { 5 };
    open(out, kind, code, handle, owner);
    pair(out, 100, "AcDbSymbolTableRecord");
    pair(out, 100, subclass);
    pair(out, 2, name);
    // BLOCK_RECORD group 70 is insertion units, introduced in R2007.
    if kind != "BLOCK_RECORD" {
        pair(out, 70, 0);
    }
}

// Dictionary entries register the dictionary as a persistent reactor as
// well as naming it as their owner outside the group 102 braces.
fn object(out: &mut String, kind: &str, handle: u64, owner: u64) {
    pair(out, 0, kind);
    pair(out, 5, format_args!("{handle:X}"));
    pair(out, 102, "{ACAD_REACTORS");
    pair(out, 330, format_args!("{owner:X}"));
    pair(out, 102, "}");
    pair(out, 330, format_args!("{owner:X}"));
}

fn layout(out: &mut String, name: &str, tab: usize, block: u64) {
    // Device-independent A4 sheet, millimetres, 1:1, no rotation.
    pair(out, 100, "AcDbPlotSettings");
    for code in [1, 2, 4, 6] {
        pair(out, code, "");
    }
    for code in 40..=43 {
        pair(out, code, "0.0");
    }
    pair(out, 44, "297.0");
    pair(out, 45, "210.0");
    for code in [46, 47, 48, 49, 140, 141] {
        pair(out, code, "0.0");
    }
    pair(out, 142, "1.0");
    pair(out, 143, "1.0");
    pair(out, 70, if tab == 0 { 1024 | 16 } else { 16 });
    pair(out, 72, 1);
    pair(out, 73, 0);
    pair(out, 74, if tab == 0 { 1 } else { 5 });
    pair(out, 7, "");
    pair(out, 75, 16);
    pair(out, 147, "1.0");
    pair(out, 148, "0.0");
    pair(out, 149, "0.0");

    pair(out, 100, "AcDbLayout");
    pair(out, 1, name);
    pair(out, 70, 1);
    pair(out, 71, tab);
    pair(out, 10, "0.0");
    pair(out, 20, "0.0");
    pair(out, 11, "297.0");
    pair(out, 21, "210.0");
    let origin = Point2::new(0.0, 0.0);
    point(out, 12, origin);
    // Inverted extents mean not yet computed, not a drawing at the origin.
    for (code, value) in [(14, "1e20"), (15, "-1e20")] {
        for offset in [0, 10, 20] {
            pair(out, code + offset, value);
        }
    }
    pair(out, 146, "0.0");
    point(out, 13, origin);
    point(out, 16, Point2::new(1.0, 0.0));
    point(out, 17, Point2::new(0.0, 1.0));
    pair(out, 76, 0);
    pair(out, 330, format_args!("{block:X}"));
}

/// An entity's own groups, after its common ones.
fn shape(out: &mut String, shape: Shape<'_>) -> OgeomResult<()> {
    match shape {
        Shape::Curve(DxfCurve::Line { start, end }) => {
            pair(out, 100, "AcDbLine");
            point(out, 10, *start);
            point(out, 11, *end);
        }
        Shape::Curve(DxfCurve::Circle { centre, radius }) => {
            pair(out, 100, "AcDbCircle");
            point(out, 10, *centre);
            pair(out, 40, real(*radius));
        }
        Shape::Curve(DxfCurve::Arc {
            centre,
            radius,
            start_angle,
            end_angle,
        }) => {
            pair(out, 100, "AcDbCircle");
            point(out, 10, *centre);
            pair(out, 40, real(*radius));
            pair(out, 100, "AcDbArc");
            pair(out, 50, real(turn_degrees(*start_angle)));
            pair(out, 51, real(turn_degrees(*end_angle)));
        }
        Shape::Curve(DxfCurve::Ellipse {
            centre,
            major,
            ratio,
            start_param,
            end_param,
        }) => {
            pair(out, 100, "AcDbEllipse");
            point(out, 10, *centre);
            point(out, 11, Point2::new(major.x, major.y));
            normal(out);
            pair(out, 40, real(*ratio));
            pair(out, 41, real(*start_param));
            pair(out, 42, real(*end_param));
        }
        Shape::Curve(DxfCurve::Polyline { vertices, closed }) => {
            pair(out, 100, "AcDbPolyline");
            pair(out, 90, vertices.len());
            pair(out, 70, u8::from(*closed));
            pair(out, 43, "0.0");
            for (p, bulge) in vertices {
                pair(out, 10, real(p.x));
                pair(out, 20, real(p.y));
                if *bulge != 0.0 {
                    pair(out, 42, real(*bulge));
                }
            }
        }
        Shape::Curve(DxfCurve::Spline {
            degree,
            knots,
            control_points,
            weights,
            closed,
        }) => {
            pair(out, 100, "AcDbSpline");
            normal(out);
            // Planar, plus rational and closed as given.
            let flags = 8 | if weights.is_some() { 4 } else { 0 } | u8::from(*closed);
            pair(out, 70, flags);
            pair(out, 71, degree);
            let fit = knots.is_empty();
            pair(out, 72, knots.len());
            pair(out, 73, if fit { 0 } else { control_points.len() });
            pair(out, 74, if fit { control_points.len() } else { 0 });
            // DXF defaults for knots and controls, the knot one lowered
            // below the smallest span. A fit must interpolate the supplied
            // points, so it has no fitting allowance.
            let tolerance = knot_tolerance(knots);
            if tolerance < 1e-7 {
                pair(out, 42, real(tolerance));
            } else {
                pair(out, 42, "0.0000001");
            }
            pair(out, 43, "0.0000001");
            if fit {
                pair(out, 44, "0.0");
                for p in control_points {
                    point(out, 11, *p);
                }
            } else {
                for k in knots {
                    pair(out, 40, real(*k));
                }
                for w in weights.iter().flatten() {
                    pair(out, 41, real(*w));
                }
                for p in control_points {
                    point(out, 10, *p);
                }
            }
        }
        Shape::Text(text) => {
            pair(out, 100, "AcDbText");
            point(out, 10, text.at);
            pair(out, 40, real(text.height));
            text_group(out, &text.text)?;
            pair(out, 50, real(text.angle.to_degrees()));
            pair(out, 7, "Standard");
            pair(out, 100, "AcDbText");
        }
    }
    Ok(())
}

/// The extrusion of a drawing in the XY plane, seen from above.
fn normal(out: &mut String) {
    pair(out, 210, "0.0");
    pair(out, 220, "0.0");
    pair(out, 230, "1.0");
}
