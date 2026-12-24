//! Drafting annotation and construction geometry.

use super::*;

impl<'a> Reader<'a> {
    /// The model-space annotation: every independent drafting entity a
    /// drawing does not own, as a callout of the lines the file draws (its
    /// leaders, witness lines and symbol geometry, carried by their own
    /// placements into the part's coordinates) named by its note's text.
    /// A dimension whose text reads as a number is also the semantic
    /// dimension of that value, which the callout draws; which geometry
    /// it measures the file does not say. A drawing's own annotation lives
    /// on the sheet, not on the part, and stays in the skipped table.
    pub(super) fn annotations(
        &mut self,
    ) -> (
        Vec<ogeom_doc::Callout>,
        Vec<(ogeom_doc::Callout, ogeom_doc::Dimension)>,
    ) {
        let on_sheets = on_sheets(self.file);
        let drafting: Vec<i64> = self
            .file
            .entities
            .iter()
            .filter(|(de, e)| {
                matches!(
                    e.kind,
                    202 | 206 | 208 | 210 | 212 | 214 | 216 | 218 | 220 | 222 | 228
                ) && (e.status / 10_000) % 100 == 0
                    && !on_sheets.contains(de)
            })
            .map(|(de, _)| *de)
            .collect();
        let mut callouts = Vec::new();
        let mut dimensions = Vec::new();
        for de in drafting {
            match self.drafting(de) {
                Ok((callout, Some(dimension))) => dimensions.push((callout, dimension)),
                Ok((callout, None)) => callouts.push(callout),
                Err(e) => self
                    .report
                    .warnings
                    .push(format!("D{de}: annotation not drawn: {e}")),
            }
        }
        (callouts, dimensions)
    }

    /// One drafting entity as a callout, and the dimension it states where
    /// it is one.
    fn drafting(
        &mut self,
        de: i64,
    ) -> OgeomResult<(ogeom_doc::Callout, Option<ogeom_doc::Dimension>)> {
        let entity = self.entity(de)?;
        let pointer = |i: usize| entity.at(i).int();
        // Each line drawn, with the subordinate entity that draws it, or 0
        // where the entity draws it itself.
        let mut polylines: Vec<(i64, Vec<Point>)> = Vec::new();
        let mut text = String::new();
        let mut measure: Option<(&str, ogeom_doc::MeasureKind)> = None;
        let draw =
            |reader: &mut Self, lines: &mut Vec<(i64, Vec<Point>)>, de: i64| -> OgeomResult<()> {
                if de != 0 {
                    lines.push((de, reader.drafted_line(de)?));
                }
                Ok(())
            };
        match entity.kind {
            212 => text = self.note_text(de)?,
            214 => polylines.push((0, self.drafted_line(de)?)),
            216 => {
                text = self.note_text(pointer(0))?;
                for i in 1..=4 {
                    draw(self, &mut polylines, pointer(i))?;
                }
                measure = Some(("linear distance", ogeom_doc::MeasureKind::Length));
            }
            206 => {
                text = self.note_text(pointer(0))?;
                for i in 1..=2 {
                    draw(self, &mut polylines, pointer(i))?;
                }
                measure = Some(("diameter", ogeom_doc::MeasureKind::Length));
            }
            222 => {
                text = self.note_text(pointer(0))?;
                draw(self, &mut polylines, pointer(1))?;
                if entity.params.len() > 4 {
                    draw(self, &mut polylines, pointer(4))?;
                }
                measure = Some(("radius", ogeom_doc::MeasureKind::Length));
            }
            202 => {
                text = self.note_text(pointer(0))?;
                for i in [1, 2, 6, 7] {
                    draw(self, &mut polylines, pointer(i))?;
                }
                measure = Some(("angle", ogeom_doc::MeasureKind::Angle));
            }
            218 | 220 => {
                text = self.note_text(pointer(0))?;
                draw(self, &mut polylines, pointer(1))?;
                measure = Some(("ordinate", ogeom_doc::MeasureKind::Length));
                if entity.kind == 220 {
                    measure = None;
                }
            }
            208 | 210 => {
                // A flag note: its place and angle, then its note and
                // leaders; a label: its note, then its leaders.
                let at = if entity.kind == 208 { 4 } else { 0 };
                text = self.note_text(pointer(at))?;
                let n = entity.count(at + 1);
                for i in 0..n {
                    draw(self, &mut polylines, pointer(at + 2 + i))?;
                }
            }
            228 => {
                // Note, the symbol's geometry, then its leaders.
                text = self.note_text(pointer(0))?;
                let ng = entity.count(1);
                for i in 0..ng {
                    polylines.push((pointer(2 + i), self.sampled_curve(pointer(2 + i))?));
                }
                let nl = entity.count(2 + ng);
                for i in 0..nl {
                    draw(self, &mut polylines, pointer(3 + ng + i))?;
                }
            }
            kind => ogeom_bail!(Construction, "type {kind} is not drafting"),
        }
        // The entity's matrix carries the lines its subordinate entities
        // draw on into the part's coordinates, after their own.
        let polylines = polylines
            .into_iter()
            .map(|(child, line)| {
                let motion = if child == 0 {
                    Transform::IDENTITY
                } else {
                    self.parent_motion(entity, child)?
                };
                Ok(line.into_iter().map(|p| motion.apply(p)).collect())
            })
            .collect::<OgeomResult<Vec<Vec<Point>>>>()?;
        let placement = self.placement(entity)?;
        let plane = Frame::new(
            placement.apply(Point::ORIGIN),
            Direction::new(placement.apply_vector(Vector::Z), self.tol)?,
            Direction::new(placement.apply_vector(Vector::X), self.tol)?,
            self.tol,
        )
        .ok();
        let callout = ogeom_doc::Callout {
            name: text.clone(),
            plane,
            polylines,
            annotates: None,
            items: Vec::new(),
            text: Some(text.clone()),
        };
        let dimension = measure.and_then(|(name, kind)| {
            let value = first_number(&text)?;
            let value = match kind {
                ogeom_doc::MeasureKind::Angle => value.to_radians(),
                ogeom_doc::MeasureKind::Length => value * self.report.scale_mm,
                ogeom_doc::MeasureKind::Ratio | ogeom_doc::MeasureKind::Count => value,
            };
            Some(ogeom_doc::Dimension {
                name: name.to_owned(),
                values: vec![value],
                kind,
                plus: None,
                minus: None,
                features: Vec::new(),
                location: entity.kind == 216 || entity.kind == 218,
            })
        });
        Ok((callout, dimension))
    }

    /// A general note's (212) text, its strings one line each.
    fn note_text(&mut self, de: i64) -> OgeomResult<String> {
        if de == 0 {
            return Ok(String::new());
        }
        let entity = self.entity(de)?;
        if entity.kind != 212 {
            ogeom_bail!(Construction, "D{de}: type {} is not a note", entity.kind);
        }
        let count = entity.count(0);
        let mut lines = Vec::with_capacity(count);
        for i in 0..count {
            if let super::super::parse::Value::Text(t) = entity.at(1 + 12 * i + 11) {
                lines.push(t.clone());
            }
        }
        Ok(lines.join("\n"))
    }

    /// A leader (214) or witness line (106) as the polyline it draws, in
    /// the part's coordinates.
    fn drafted_line(&mut self, de: i64) -> OgeomResult<Vec<Point>> {
        let entity = self.entity(de)?;
        let s = self.report.scale_mm;
        let mut points = Vec::new();
        match entity.kind {
            214 => {
                let n = entity.count(0);
                let z = entity.at(3).real();
                points.push(Point::new(
                    entity.at(4).real() * s,
                    entity.at(5).real() * s,
                    z * s,
                ));
                for i in 0..n {
                    points.push(Point::new(
                        entity.at(6 + 2 * i).real() * s,
                        entity.at(7 + 2 * i).real() * s,
                        z * s,
                    ));
                }
            }
            106 => {
                let n = entity.count(1);
                let z = entity.at(2).real();
                for i in 0..n {
                    points.push(Point::new(
                        entity.at(3 + 2 * i).real() * s,
                        entity.at(4 + 2 * i).real() * s,
                        z * s,
                    ));
                }
            }
            _ => return self.sampled_curve(de),
        }
        let placement = self.placement(entity)?;
        Ok(points.into_iter().map(|p| placement.apply(p)).collect())
    }

    /// Any curve the reader translates, as a polyline for drawing.
    fn sampled_curve(&mut self, de: i64) -> OgeomResult<Vec<Point>> {
        let (curve, range) = self.curve(de)?;
        (0..=32)
            .map(|i| {
                curve.point_at(
                    range.0 + (range.1 - range.0) * f64::from(i) / 32.0,
                    self.tol,
                )
            })
            .collect()
    }

    /// A construction entity's geometry, `None` with a warning where it has
    /// no construction form here: a point (116), an axis (124), one curve,
    /// or a surface over the window of its own bounds.
    pub(super) fn construction_item(
        &mut self,
        de: i64,
    ) -> OgeomResult<Option<ogeom_doc::ConstructionGeometry>> {
        use ogeom_doc::ConstructionGeometry as G;
        let entity = self.entity(de)?;
        Ok(Some(match entity.kind {
            116 => G::Point(self.placement(entity)?.apply(self.point3(entity, 0))),
            124 => G::Axis(self.axis(entity)?),
            100 => {
                let (curve, range) = self.construction_arc(entity)?;
                G::Curve { curve, range }
            }
            144 => {
                let surface = self.trimmed_basis(entity, entity.at(0).int())?;
                let (u, v) = ogeom_geom::Surface::domain(&surface);
                G::Surface { surface, u, v }
            }
            kind if UNTRIMMED_KINDS.contains(&kind) => {
                let surface = self.surface(de)?;
                let (u, v) = ogeom_geom::Surface::domain(&surface);
                G::Surface { surface, u, v }
            }
            _ => {
                let mut segments = self.curve_segments(de)?;
                if segments.len() != 1 {
                    self.report.warnings.push(format!(
                        "D{de}: a construction curve of {} pieces is no one curve; \
                         it is left out",
                        segments.len()
                    ));
                    return Ok(None);
                }
                let (curve, range) = segments.remove(0);
                G::Curve { curve, range }
            }
        }))
    }

    /// A circular arc (100) as a construction curve: as [`Self::curve`]
    /// reads it, save that its angle runs from the definition space's `x`
    /// axis rather than from its start, the parameter a writer's matrix
    /// states.
    fn construction_arc(&mut self, entity: &Entity) -> OgeomResult<(Curve, (f64, f64))> {
        let scale = self.report.scale_mm;
        let zt = entity.at(0).real() * scale;
        let at = |i: usize| {
            Point::new(
                entity.at(i).real() * scale,
                entity.at(i + 1).real() * scale,
                zt,
            )
        };
        let (c, s, e) = (at(1), at(3), at(5));
        let angle = |p: Point| (p.y - c.y).atan2(p.x - c.x);
        let start = angle(s);
        let ang = (angle(e) - start).rem_euclid(core::f64::consts::TAU);
        let sweep = if ang <= self.tol.parametric() {
            core::f64::consts::TAU
        } else {
            ang
        };
        let frame = Frame::new(c, Direction::Z, Direction::X, self.tol)?;
        let circle = Circle::new(frame, c.distance(s), self.tol)?;
        let curve = Curve::from(CircleCurve::new(circle));
        let placement = self.placement(entity)?;
        Ok((
            curve.transformed(&placement, self.tol)?,
            (start, start + sweep),
        ))
    }

    /// The frame a transformation matrix (124) takes the world frame to:
    /// its translation the origin and its columns the axes, carried on by
    /// the matrix's own placement. Form 1's frame is left-handed.
    fn axis(&mut self, matrix: &Entity) -> OgeomResult<Frame> {
        let v = |i: usize| matrix.at(i).real();
        let s = self.report.scale_mm;
        let placement = self.placement(matrix)?;
        let column = |k: usize| -> OgeomResult<Direction> {
            Direction::new(
                placement.apply_vector(Vector::new(v(k), v(4 + k), v(8 + k))),
                self.tol,
            )
        };
        let origin = placement.apply(Point::new(v(3) * s, v(7) * s, v(11) * s));
        Frame::from_axes(origin, column(0)?, column(1)?, column(2)?, self.tol)
    }
}

/// The value a dimension's text states: `R5.5`, `Ø10`, `45°` read as 5.5,
/// 10 and 45, and a patterned callout's leading count (`2X Ø5`, `4 x 12.7`)
/// passed over for the value after it.
fn first_number(text: &str) -> Option<f64> {
    let trimmed = text.trim_start();
    let count = trimmed
        .find(|c: char| !c.is_ascii_digit())
        .filter(|&n| n > 0)
        .and_then(|n| {
            let rest = trimmed[n..].trim_start();
            rest.strip_prefix(['X', 'x']).map(|after| after.len())
        });
    let text = match count {
        Some(len) => &trimmed[trimmed.len() - len..],
        None => text,
    };
    let start = text.find(|c: char| c.is_ascii_digit() || c == '.')?;
    let tail = &text[start..];
    let end = tail
        .find(|c: char| !(c.is_ascii_digit() || c == '.'))
        .unwrap_or(tail.len());
    tail[..end].parse().ok()
}
