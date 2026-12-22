//! DXF: 2D drawings, the interchange the field expects.
//!
//! Reading takes a drawing's curves as written ([`read_dxf_entities`]: lines,
//! arcs, circles, ellipses, splines, bulged polylines and text, with the
//! units and which layers are dashed), or as polylines ([`read_dxf`]).
//!
//! [`DxfEntities::to_dxf`] writes a typed drawing directly. For explicit
//! layer declarations and interleaved labels use [`write_dxf_entities`].
//! Both write R2000. [`write_dxf`] takes bare polylines. The polyline
//! writer is R12 ASCII, the most widely readable dialect: a TABLES section
//! declaring the two linetypes and two layers a technical drawing needs,
//! then one `POLYLINE` per curve. Visible curves go on the `VISIBLE` layer
//! with continuous lines; hidden curves on `HIDDEN`, dashed. It takes bare
//! polylines rather than a drawing type, so anything that produces 2D
//! curves (the hidden-line projector, a section outline, a sketch) writes
//! without this crate knowing where they came from.

mod entities_out;

pub use entities_out::{DxfItem, DxfLayer, DxfOut, DxfShape, DxfUnit, write_dxf_entities};

use ogeom_math::{Point2, Vector2};
use std::fmt::Write as _;

/// Write polylines as an R12 DXF document.
///
/// `visible` draws continuous on layer `VISIBLE`; `hidden` draws dashed on
/// layer `HIDDEN`. Polylines with fewer than two points are skipped; a
/// point is not a line in a drawing, here as everywhere.
#[must_use]
pub fn write_dxf(visible: &[Vec<Point2>], hidden: &[Vec<Point2>]) -> String {
    let mut out = String::new();
    // Header: R12 says almost nothing and needs almost nothing.
    push(
        &mut out,
        &[("0", "SECTION"), ("2", "HEADER"), ("0", "ENDSEC")],
    );

    // Tables: the linetypes first, because the layers name them.
    push(&mut out, &[("0", "SECTION"), ("2", "TABLES")]);
    push(&mut out, &[("0", "TABLE"), ("2", "LTYPE"), ("70", "2")]);
    push(
        &mut out,
        &[
            ("0", "LTYPE"),
            ("2", "CONTINUOUS"),
            ("70", "0"),
            ("3", "Solid line"),
            ("72", "65"),
            ("73", "0"),
            ("40", "0.0"),
        ],
    );
    push(
        &mut out,
        &[
            ("0", "LTYPE"),
            ("2", "DASHED"),
            ("70", "0"),
            ("3", "Dashed line"),
            ("72", "65"),
            ("73", "2"),
            ("40", "0.75"),
            ("49", "0.5"),
            ("49", "-0.25"),
        ],
    );
    push(&mut out, &[("0", "ENDTAB")]);
    push(&mut out, &[("0", "TABLE"), ("2", "LAYER"), ("70", "2")]);
    push(
        &mut out,
        &[
            ("0", "LAYER"),
            ("2", "VISIBLE"),
            ("70", "0"),
            ("62", "7"),
            ("6", "CONTINUOUS"),
        ],
    );
    push(
        &mut out,
        &[
            ("0", "LAYER"),
            ("2", "HIDDEN"),
            ("70", "0"),
            ("62", "8"),
            ("6", "DASHED"),
        ],
    );
    push(&mut out, &[("0", "ENDTAB"), ("0", "ENDSEC")]);

    push(&mut out, &[("0", "SECTION"), ("2", "ENTITIES")]);
    for (layer, curves) in [("VISIBLE", visible), ("HIDDEN", hidden)] {
        for curve in curves {
            if curve.len() < 2 {
                continue;
            }
            push(
                &mut out,
                &[("0", "POLYLINE"), ("8", layer), ("66", "1"), ("70", "0")],
            );
            for p in curve {
                push(&mut out, &[("0", "VERTEX"), ("8", layer)]);
                let _ = writeln!(out, "10\n{}\n20\n{}\n30\n0.0", real(p.x), real(p.y));
            }
            push(&mut out, &[("0", "SEQEND")]);
        }
    }
    push(&mut out, &[("0", "ENDSEC"), ("0", "EOF")]);
    out
}

/// A DXF real: shortest exact form, decimal point guaranteed.
fn real(v: f64) -> String {
    let s = format!("{v:?}");
    if s.contains('.') || s.contains('e') {
        s
    } else {
        format!("{s}.0")
    }
}

/// Append group-code/value pairs, one per line each.
fn push(out: &mut String, pairs: &[(&str, &str)]) {
    for (code, value) in pairs {
        let _ = writeln!(out, "{code}\n{value}");
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    #[test]
    fn a_drawing_writes_layers_polylines_and_exact_coordinates() {
        let visible = vec![vec![
            Point2::new(0.0, 0.0),
            Point2::new(10.0, 0.0),
            Point2::new(10.0, 5.0),
        ]];
        let hidden = vec![vec![Point2::new(1.5, 2.25), Point2::new(3.0, 2.25)]];
        let text = write_dxf(&visible, &hidden);

        assert!(text.starts_with("0\nSECTION"));
        assert!(text.trim_end().ends_with("EOF"));
        assert_eq!(text.matches("POLYLINE").count(), 2);
        assert_eq!(text.matches("VERTEX").count(), 5);
        assert_eq!(text.matches("SEQEND").count(), 2);
        // Both layers declared and used, hidden dashed.
        assert!(text.contains("VISIBLE"));
        assert!(text.contains("HIDDEN"));
        assert!(text.contains("DASHED"));
        // Coordinates exact and point-carrying.
        assert!(text.contains("10\n10.0\n20\n5.0"));
        assert!(text.contains("10\n1.5\n20\n2.25"));
    }

    #[test]
    fn degenerate_polylines_are_dropped() {
        let text = write_dxf(&[vec![Point2::new(1.0, 1.0)]], &[vec![]]);
        assert_eq!(text.matches("POLYLINE").count(), 0);
    }
}

/// The polylines a DXF carries, by the layer they were drawn on.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct DxfDrawing {
    /// Curves on the `VISIBLE` layer, or on no named layer at all.
    pub visible: Vec<Vec<Point2>>,
    /// Curves on the `HIDDEN` layer.
    pub hidden: Vec<Vec<Point2>>,
}

/// Read the polylines out of an ASCII DXF.
///
/// `POLYLINE` and `LWPOLYLINE` become polylines, a closed one ending on
/// its first point again; `LINE` becomes a polyline of two points. A
/// polyline's bulges are read as straight chords here: the typed reader,
/// [`read_dxf_entities`], keeps them and every curve besides. Hidden
/// curves are those on the `HIDDEN` layer or drawn in a dashed or hidden
/// linetype.
///
/// # Errors
///
/// As [`read_dxf_entities`].
pub fn read_dxf(text: &str) -> ogeom_core::OgeomResult<DxfDrawing> {
    let mut out = DxfDrawing::default();
    for entity in read_dxf_entities(text)?.entities {
        let points = match entity.curve {
            DxfCurve::Line { start, end } => vec![start, end],
            DxfCurve::Polyline { vertices, closed } => {
                let mut points: Vec<Point2> = vertices.iter().map(|v| v.0).collect();
                if closed
                    && points.len() > 2
                    && let (Some(first), Some(last)) = (points.first(), points.last())
                    && first.distance(*last) > 0.0
                {
                    points.push(*first);
                }
                points
            }
            _ => continue,
        };
        if points.len() < 2 {
            continue;
        }
        if entity.hidden {
            out.hidden.push(points);
        } else {
            out.visible.push(points);
        }
    }
    Ok(out)
}

/// A DXF's drawing entities, typed, with the drawing's units.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct DxfEntities {
    /// `$INSUNITS` from the HEADER, when present (0 is unitless).
    pub insunits: Option<i32>,
    /// Millimetres per drawing unit, when `insunits` names a length unit.
    pub unit_mm: Option<f64>,
    /// The ENTITIES section's curves, in file order.
    pub entities: Vec<DxfEntity>,
    /// The ENTITIES section's `TEXT`s, in file order.
    pub texts: Vec<DxfLabel>,
}

/// A line of text: where it sits, how tall, at what angle, and what it says.
#[derive(Debug, Clone, PartialEq)]
pub struct DxfText {
    /// The start of its baseline (the first alignment point).
    pub at: Point2,
    /// The height of its capitals.
    pub height: f64,
    /// The baseline's direction, radians counter-clockwise from x.
    pub angle: f64,
    /// The string, with `\U+XXXX` escapes read as the characters they name.
    pub text: String,
}

/// A text, and the layer it was drawn on.
#[derive(Debug, Clone, PartialEq)]
pub struct DxfLabel {
    /// Group 8, as written (`"0"` when absent).
    pub layer: String,
    /// The text.
    pub text: DxfText,
}

/// One entity: the curve, and where it was drawn.
#[derive(Debug, Clone, PartialEq)]
pub struct DxfEntity {
    /// Group 8, as written (`"0"` when absent).
    pub layer: String,
    /// Whether the layer is `HIDDEN`, or the entity's or its layer's
    /// linetype is dashed or hidden.
    pub hidden: bool,
    /// The curve.
    pub curve: DxfCurve,
}

/// A DXF curve in the drawing's plane.
#[derive(Debug, Clone, PartialEq)]
pub enum DxfCurve {
    /// A segment.
    Line {
        /// Where it starts.
        start: Point2,
        /// Where it ends.
        end: Point2,
    },
    /// Counter-clockwise from `start_angle` to `end_angle`, in radians.
    Arc {
        /// The centre.
        centre: Point2,
        /// The radius.
        radius: f64,
        /// Where it starts, radians.
        start_angle: f64,
        /// Where it ends, radians.
        end_angle: f64,
    },
    /// A full circle.
    Circle {
        /// The centre.
        centre: Point2,
        /// The radius.
        radius: f64,
    },
    /// An ellipse or elliptic arc, parameters as DXF gives them: a full
    /// ellipse when they span two pi.
    Ellipse {
        /// The centre.
        centre: Point2,
        /// The major axis's end, relative to the centre.
        major: Vector2,
        /// Minor over major.
        ratio: f64,
        /// Start parameter.
        start_param: f64,
        /// End parameter.
        end_param: f64,
    },
    /// A B-spline as written: degree, knots, control points and weights.
    /// A spline given only by fit points carries them as its control
    /// points and no knots.
    Spline {
        /// The degree.
        degree: usize,
        /// The knot vector.
        knots: Vec<f64>,
        /// The control points, or the fit points where there are none.
        control_points: Vec<Point2>,
        /// The weights, for a rational spline.
        weights: Option<Vec<f64>>,
        /// Whether the spline is closed.
        closed: bool,
    },
    /// A `POLYLINE` or `LWPOLYLINE`: each vertex with the bulge of the
    /// segment that starts at it (the tangent of a quarter of the included
    /// angle, positive counter-clockwise).
    Polyline {
        /// The vertices and their bulges.
        vertices: Vec<(Point2, f64)>,
        /// Whether the last vertex joins the first.
        closed: bool,
    },
}

/// Millimetres per unit for a `$INSUNITS` code that names a length.
fn unit_mm(code: i32) -> Option<f64> {
    Some(match code {
        1 => 25.4,
        2 => 304.8,
        3 => 1_609_344.0,
        4 => 1.0,
        5 => 10.0,
        6 => 1000.0,
        7 => 1.0e6,
        8 => 2.54e-5,
        9 => 0.0254,
        10 => 914.4,
        11 => 1.0e-7,
        12 => 1.0e-6,
        13 => 1.0e-3,
        14 => 100.0,
        15 => 1.0e4,
        16 => 1.0e5,
        17 => 1.0e12,
        18 => 1.495_978_707e14,
        19 => 9.460_730_472_580_8e18,
        20 => 3.085_677_581_491_367e19,
        _ => return None,
    })
}

/// One group-coded record: the entity or table entry a `0` code opens, and
/// the pairs up to the next.
struct Record<'a> {
    kind: &'a str,
    pairs: Vec<(i32, &'a str)>,
}

impl Record<'_> {
    fn text(&self, code: i32) -> Option<&str> {
        self.pairs.iter().find(|p| p.0 == code).map(|p| p.1)
    }

    fn real(&self, code: i32) -> Option<f64> {
        self.text(code).and_then(|v| v.parse().ok())
    }

    fn int(&self, code: i32) -> Option<i64> {
        self.text(code).and_then(|v| v.parse().ok())
    }

    fn point(&self, x: i32, y: i32) -> Option<Point2> {
        Some(Point2::new(self.real(x)?, self.real(y)?))
    }

    fn reals(&self, code: i32) -> Vec<f64> {
        self.pairs
            .iter()
            .filter(|p| p.0 == code)
            .filter_map(|p| p.1.parse().ok())
            .collect()
    }

    // A spline may carry both sets. Only the defining points constrain
    // its elevation, and only fit interpolation uses the tangent vectors.
    fn spline_points(&self, x: i32) -> ogeom_core::OgeomResult<Vec<Point2>> {
        let mut points = Vec::new();
        // Each point's own height, zero when it has none.
        let mut heights: Vec<Option<f64>> = Vec::new();
        for &(code, value) in &self.pairs {
            if code == x {
                points.push(Point2::new(plane_number(self.kind, code, value)?, 0.0));
                heights.push(None);
            } else if code == x + 10
                && let Some(last) = points.last_mut()
            {
                last.y = plane_number(self.kind, code, value)?;
            } else if matches!(code, 30 | 31) {
                let z = plane_number(self.kind, code, value)?;
                if code == x + 20 {
                    let Some(height @ None) = heights.last_mut() else {
                        ogeom_core::ogeom_bail!(
                            Construction,
                            "SPLINE group {code} is not the height of one point"
                        );
                    };
                    *height = Some(z);
                }
            } else if x == 11
                && matches!(code, 32 | 33)
                && plane_number(self.kind, code, value)? != 0.0
            {
                ogeom_core::ogeom_bail!(Construction, "SPLINE fit tangent is not parallel to XY");
            }
        }
        let mut heights = heights.into_iter().map(|h| h.unwrap_or(0.0));
        if let Some(first) = heights.next()
            && heights.any(|h| h != first)
        {
            ogeom_core::ogeom_bail!(Construction, "SPLINE points are not parallel to XY");
        }
        Ok(points)
    }
}

fn plane_number(kind: &str, code: i32, value: &str) -> ogeom_core::OgeomResult<f64> {
    if let Ok(number) = value.parse::<f64>()
        && number.is_finite()
    {
        return Ok(number);
    }
    ogeom_core::ogeom_bail!(Construction, "invalid {kind} group {code}: {value:?}")
}

// Missing Z coordinates are zero. Only a common elevation can be discarded
// without changing lengths and angles in the drawing's plane.
fn seen_from_below(record: &Record<'_>) -> ogeom_core::OgeomResult<bool> {
    let kind = record.kind;
    let mut normal = [0.0, 0.0, 1.0];
    let mut z = [0.0, 0.0];
    for &(code, value) in &record.pairs {
        match code {
            210 => normal[0] = plane_number(kind, code, value)?,
            220 => normal[1] = plane_number(kind, code, value)?,
            230 => normal[2] = plane_number(kind, code, value)?,
            30 if kind != "SPLINE" => z[0] = plane_number(kind, code, value)?,
            31 if kind != "SPLINE" => z[1] = plane_number(kind, code, value)?,
            _ => {}
        }
    }
    // LINE endpoints are in WCS. Extrusion only directs the thickness.
    let planar = if kind == "LINE" {
        z[0] == z[1]
    } else {
        // For a unit normal the transverse L1 norm bounds sin(tilt).
        // A trillionth admits decimal roundoff at the poles while limiting
        // out-of-plane displacement to one part per trillion of the span.
        normal[2] != 0.0
            && normal[0].abs() + normal[1].abs() <= 1e-12 * normal[2].abs()
            // The major axis is relative to the centre, not a second point.
            && (kind != "ELLIPSE" || z[1] == 0.0)
    };
    if !planar {
        ogeom_core::ogeom_bail!(
            Construction,
            "a {kind} entity needs a finite plane parallel to XY"
        );
    }
    Ok(kind != "LINE" && normal[2] < 0.0)
}

/// An angle in radians within [0, 2 pi). A tiny negative angle reduces to
/// 2 pi in floating point; it is 0.
fn turn(radians: f64) -> f64 {
    let angle = radians.rem_euclid(core::f64::consts::TAU);
    if angle >= core::f64::consts::TAU {
        0.0
    } else {
        angle
    }
}

/// Whether a linetype name draws hidden lines.
fn dashed(linetype: &str) -> bool {
    let name = linetype.to_ascii_uppercase();
    name.contains("HIDDEN") || name.contains("DASH")
}

/// Read the typed entities, the units and the layers' linetypes out of an
/// ASCII DXF.
///
/// Lines, arcs, circles, ellipses, splines, `POLYLINE` and `LWPOLYLINE`
/// are read from the ENTITIES section, with a polyline's closed flag and
/// bulges; a `POLYLINE` header's own point is its elevation, not a
/// vertex. A `LINE` has world coordinates regardless of extrusion.
/// Planar object coordinates with extrusion `(0, 0, -1)` are mirrored in x,
/// a mirrored arc's angles within [0, 2 pi).
/// `TEXT` is read into [`DxfEntities::texts`]; seen from below, its point
/// and baseline are mirrored like a curve's. Blocks, inserts, multiline
/// text, dimensions and hatches are skipped.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if the
/// file is not group-coded in pairs, a plane group is invalid, a curve
/// is not parallel to XY, a polyline is a 3D or mesh type or a vertex has a
/// nonzero elevation other than the polyline's, a spline by fit points has end tangents, or an
/// ellipse or spline is seen from below. Periodic splines cannot be
/// represented by the closed flag alone.
pub fn read_dxf_entities(text: &str) -> ogeom_core::OgeomResult<DxfEntities> {
    // A DXF is a stream of (code, value) pairs, one per line each.
    let lines: Vec<&str> = text.lines().map(str::trim).collect();
    if !lines.len().is_multiple_of(2) && !lines.last().is_some_and(|l| l.is_empty()) {
        ogeom_core::ogeom_bail!(
            Construction,
            "a DXF is group codes and values in pairs; this has an odd number of lines"
        );
    }
    let mut pairs: Vec<(i32, &str)> = Vec::with_capacity(lines.len() / 2);
    for [code, value] in lines.as_chunks::<2>().0 {
        let Ok(code) = code.parse::<i32>() else {
            ogeom_core::ogeom_bail!(
                Construction,
                "a DXF group code is an integer; found {code:?}"
            );
        };
        pairs.push((code, *value));
    }

    // Records within each section, by name.
    let mut sections: Vec<(&str, Vec<Record<'_>>)> = Vec::new();
    let mut k = 0;
    while k < pairs.len() {
        if pairs[k] == (0, "SECTION") && k + 1 < pairs.len() && pairs[k + 1].0 == 2 {
            let name = pairs[k + 1].1;
            k += 2;
            let mut records: Vec<Record<'_>> = Vec::new();
            // The pairs before the section's first 0 code (the HEADER's
            // variables) make a record of their own.
            let mut current = Record {
                kind: "",
                pairs: Vec::new(),
            };
            while k < pairs.len() && pairs[k] != (0, "ENDSEC") {
                if pairs[k].0 == 0 {
                    records.push(core::mem::replace(
                        &mut current,
                        Record {
                            kind: pairs[k].1,
                            pairs: Vec::new(),
                        },
                    ));
                } else {
                    current.pairs.push(pairs[k]);
                }
                k += 1;
            }
            records.push(current);
            sections.push((name, records));
        }
        k += 1;
    }

    let mut out = DxfEntities::default();
    let mut layer_linetype: ogeom_core::FastMap<String, String> = ogeom_core::FastMap::default();
    for (name, records) in &sections {
        match *name {
            "HEADER" => {
                for record in records {
                    let mut it = record.pairs.iter();
                    while let Some((code, value)) = it.next() {
                        if *code == 9
                            && *value == "$INSUNITS"
                            && let Some((70, units)) = it.next()
                            && let Ok(units) = units.parse::<i32>()
                        {
                            out.insunits = Some(units);
                            out.unit_mm = unit_mm(units);
                        }
                    }
                }
            }
            "TABLES" => {
                for record in records.iter().filter(|r| r.kind == "LAYER") {
                    if let Some(layer) = record.text(2) {
                        layer_linetype.insert(
                            layer.to_ascii_uppercase(),
                            record.text(6).unwrap_or("").to_string(),
                        );
                    }
                }
            }
            _ => {}
        }
    }

    let Some((_, records)) = sections.iter().find(|(name, _)| *name == "ENTITIES") else {
        return Ok(out);
    };
    let mut k = 0;
    while k < records.len() {
        let record = &records[k];
        k += 1;
        if !matches!(
            record.kind,
            "LINE" | "CIRCLE" | "ARC" | "TEXT" | "ELLIPSE" | "SPLINE" | "LWPOLYLINE" | "POLYLINE"
        ) {
            continue;
        }
        let from_below = seen_from_below(record)?;
        let layer = record.text(8).unwrap_or("0").to_string();
        let hidden = layer.eq_ignore_ascii_case("HIDDEN")
            || record.text(6).is_some_and(dashed)
            || layer_linetype
                .get(&layer.to_ascii_uppercase())
                .is_some_and(|l| dashed(l));

        let flip = |p: Point2| {
            if from_below {
                Point2::new(-p.x, p.y)
            } else {
                p
            }
        };
        let curve = match record.kind {
            "LINE" => {
                let (Some(a), Some(b)) = (record.point(10, 20), record.point(11, 21)) else {
                    continue;
                };
                DxfCurve::Line { start: a, end: b }
            }
            "CIRCLE" => {
                let (Some(centre), Some(radius)) = (record.point(10, 20), record.real(40)) else {
                    continue;
                };
                DxfCurve::Circle {
                    centre: flip(centre),
                    radius,
                }
            }
            "ARC" => {
                let (Some(centre), Some(radius)) = (record.point(10, 20), record.real(40)) else {
                    continue;
                };
                let start = record.real(50).unwrap_or(0.0).to_radians();
                let end = record.real(51).unwrap_or(360.0).to_radians();
                // Mirrored, the counter-clockwise run from start to end
                // becomes the one from the mirror of end to that of start.
                let (start_angle, end_angle) = if from_below {
                    (
                        turn(core::f64::consts::PI - end),
                        turn(core::f64::consts::PI - start),
                    )
                } else {
                    (start, end)
                };
                DxfCurve::Arc {
                    centre: flip(centre),
                    radius,
                    start_angle,
                    end_angle,
                }
            }
            "TEXT" => {
                let (Some(at), Some(height)) = (record.point(10, 20), record.real(40)) else {
                    continue;
                };
                let angle = record.real(50).unwrap_or(0.0).to_radians();
                out.texts.push(DxfLabel {
                    layer,
                    text: DxfText {
                        at: flip(at),
                        height,
                        // The mirror of direction (cos a, sin a) is (-cos a, sin a).
                        angle: if from_below {
                            core::f64::consts::PI - angle
                        } else {
                            angle
                        },
                        text: unescape(record.text(1).unwrap_or("")),
                    },
                });
                continue;
            }
            "ELLIPSE" | "SPLINE" if from_below => ogeom_core::ogeom_bail!(
                Construction,
                "a {} seen from below (extrusion 0, 0, -1) is not read yet",
                record.kind
            ),
            "ELLIPSE" => {
                let (Some(centre), Some(major)) = (record.point(10, 20), record.point(11, 21))
                else {
                    continue;
                };
                DxfCurve::Ellipse {
                    centre,
                    major: Vector2::new(major.x, major.y),
                    ratio: record.real(40).unwrap_or(1.0),
                    start_param: record.real(41).unwrap_or(0.0),
                    end_param: record.real(42).unwrap_or(core::f64::consts::TAU),
                }
            }
            "SPLINE" => {
                let flags = record.int(70).unwrap_or(0);
                if flags & 2 != 0 {
                    ogeom_core::ogeom_bail!(
                        Construction,
                        "periodic SPLINE cannot be represented by closure alone"
                    );
                }
                let weights = record.reals(41);
                let (control_points, knots) = if record.text(10).is_none() {
                    let points = record.spline_points(11)?;
                    // End tangents change the interpolant, and the typed
                    // curve has nowhere to keep them. A zero vector names no
                    // direction.
                    for &(code, value) in &record.pairs {
                        if matches!(code, 12 | 22 | 13 | 23)
                            && plane_number(record.kind, code, value)? != 0.0
                        {
                            ogeom_core::ogeom_bail!(
                                Construction,
                                "SPLINE fit end tangents (groups 12 and 13) are not read"
                            );
                        }
                    }
                    (points, Vec::new())
                } else {
                    (record.spline_points(10)?, record.reals(40))
                };
                DxfCurve::Spline {
                    degree: usize::try_from(record.int(71).unwrap_or(3)).unwrap_or(3),
                    knots,
                    weights: (!weights.is_empty() && weights.len() == control_points.len())
                        .then_some(weights),
                    control_points,
                    closed: flags & 1 != 0,
                }
            }
            "LWPOLYLINE" => {
                let mut vertices: Vec<(Point2, f64)> = Vec::new();
                for (code, value) in &record.pairs {
                    let Ok(v) = value.parse::<f64>() else {
                        continue;
                    };
                    match code {
                        10 => vertices.push((Point2::new(v, 0.0), 0.0)),
                        20 => {
                            if let Some(last) = vertices.last_mut() {
                                last.0.y = v;
                            }
                        }
                        42 => {
                            if let Some(last) = vertices.last_mut() {
                                last.1 = v;
                            }
                        }
                        _ => {}
                    }
                }
                polyline(vertices, record.int(70).unwrap_or(0), from_below)
            }
            "POLYLINE" => {
                let flags = record.int(70).unwrap_or(0);
                if flags & (8 | 16 | 64) != 0 {
                    ogeom_core::ogeom_bail!(
                        Construction,
                        "3D or mesh POLYLINE (flags {flags}) is not a planar polyline"
                    );
                }
                // The header's own 30 is the elevation; the vertices
                // follow as records of their own up to SEQEND. A 2D
                // polyline's VERTEX 30 carries no meaning and is often 0, so
                // only a nonzero one that differs is refused.
                let elevation = match record.text(30) {
                    Some(value) => plane_number("POLYLINE", 30, value)?,
                    None => 0.0,
                };
                let mut vertices: Vec<(Point2, f64)> = Vec::new();
                while k < records.len() && records[k].kind == "VERTEX" {
                    let v = &records[k];
                    k += 1;
                    if let Some(value) = v.text(30)
                        && let z = plane_number("VERTEX", 30, value)?
                        && z != 0.0
                        && z != elevation
                    {
                        ogeom_core::ogeom_bail!(
                            Construction,
                            "POLYLINE VERTEX elevation differs from the POLYLINE's \
                             {elevation}, not parallel to XY"
                        );
                    }
                    // A spline frame's control point is not on the curve.
                    if v.int(70).unwrap_or(0) & 16 != 0 {
                        continue;
                    }
                    if let Some(p) = v.point(10, 20) {
                        vertices.push((p, v.real(42).unwrap_or(0.0)));
                    }
                }
                if k < records.len() && records[k].kind == "SEQEND" {
                    k += 1;
                }
                polyline(vertices, flags, from_below)
            }
            _ => continue,
        };
        out.entities.push(DxfEntity {
            layer,
            hidden,
            curve,
        });
    }
    Ok(out)
}

/// A DXF string with each `\U+XXXX` read as the character it names; any
/// other backslash stays as written.
fn unescape(text: &str) -> String {
    let mut out = String::with_capacity(text.len());
    let mut rest = text;
    while let Some(at) = rest.find("\\U+") {
        out.push_str(&rest[..at]);
        let code = rest
            .get(at + 3..at + 7)
            .filter(|h| h.bytes().all(|b| b.is_ascii_hexdigit()))
            .and_then(|h| u32::from_str_radix(h, 16).ok())
            .and_then(char::from_u32);
        if let Some(c) = code {
            out.push(c);
            rest = &rest[at + 7..];
        } else {
            out.push('\\');
            rest = &rest[at + 1..];
        }
    }
    out.push_str(rest);
    out
}

/// A polyline from its vertices and flags, mirrored in x when seen from
/// below (a mirror turns every bulge the other way).
fn polyline(vertices: Vec<(Point2, f64)>, flags: i64, from_below: bool) -> DxfCurve {
    let vertices = if from_below {
        vertices
            .into_iter()
            .map(|(p, b)| (Point2::new(-p.x, p.y), -b))
            .collect()
    } else {
        vertices
    };
    DxfCurve::Polyline {
        vertices,
        closed: flags & 1 != 0,
    }
}
