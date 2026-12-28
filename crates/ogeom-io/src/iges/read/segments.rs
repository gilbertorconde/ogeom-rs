//! Boundary and composite curve segments, wireframes and points.

use super::*;

/// A curve over a range, with the colour its entity shows where that was
/// read.
type Segment = (Curve, (f64, f64), Option<Colour>);

impl<'a> Reader<'a> {
    /// The boundary of a trimmed face as model-space curve segments: from a
    /// curve-on-surface (142), a boundary entity (141), or a bare curve,
    /// walking composite curves flat.
    pub(super) fn boundary_segments(&mut self, de: i64) -> OgeomResult<Vec<(Curve, (f64, f64))>> {
        let entity = self.entity(de)?;
        match entity.kind {
            // Curve on surface: creation, surface, parameter-space curve,
            // model-space curve, preference. The model-space curve is the
            // trim's truth unless the sending system preferred the
            // parameter-space one (preference 1), whose lift through the
            // surface then stands, the model-space curve taking over where
            // the lift fails or falls short of its target. Faces recompute
            // exact pcurves either way and say when they cannot.
            142 => {
                let (surface_de, b, c) =
                    (entity.at(1).int(), entity.at(2).int(), entity.at(3).int());
                if c == 0 {
                    return self.lifted_segments(de, surface_de, b);
                }
                // Both are the trim's, whichever one builds it.
                for representation in [b, c] {
                    if representation != 0 {
                        self.visited.insert(representation.abs(), ());
                    }
                }
                if entity.at(4).int() != 1 || b == 0 {
                    return self.curve_segments(c);
                }
                let before = self.report.warnings.len();
                let why = match self.lifted_segments(de, surface_de, b) {
                    Ok(lifted) if self.report.warnings.len() == before => return Ok(lifted),
                    Ok(_) => "lifted short of its target".to_owned(),
                    Err(e) => format!("did not lift: {e}"),
                };
                self.report.warnings.truncate(before);
                self.report.warnings.push(format!(
                    "D{de}: the preferred parameter-space trim {why}; the model-space \
                     curve stands in"
                ));
                self.curve_segments(c)
            }
            141 => {
                let n = entity.count(3);
                let mut out = Vec::new();
                let mut i = 4;
                for _ in 0..n {
                    let cptr = entity.at(i).int();
                    let k = entity.count(i + 2);
                    i += 3 + k;
                    // The sense flag is advisory here too: the wire builder
                    // chains segments by their geometry.
                    out.extend(self.curve_segments(cptr)?);
                }
                Ok(out)
            }
            _ => self.curve_segments(de),
        }
    }

    /// A trim given only in the surface's parameters: each parameter-space
    /// segment lifted through the surface into a model-space curve, fitted
    /// same-parameter with the composition to a hundredth of a micron. On a
    /// B-spline surface the file's parameters are the surface's own; an
    /// analytic surface's IGES parameterization is the file's convention,
    /// not this kernel's, and its lift is refused by name.
    fn lifted_segments(
        &mut self,
        de: i64,
        surface_de: i64,
        b: i64,
    ) -> OgeomResult<Vec<(Curve, (f64, f64))>> {
        let kind = self.entity(surface_de)?.kind;
        let surface = self.surface(surface_de)?;
        let scale = self.report.scale_mm;
        // The file's parameters into this kernel's chart. A B-spline's are
        // its own; the analytic surfaces' are the format's: lengths along
        // a plane's axes, a cylinder's and cone's angle in degrees with a
        // length along the axis (a cone's along its slant), a sphere's
        // two angles in degrees, and a torus's pair turned: its first
        // round the tube, its second (measured back from a full turn)
        // round the axis.
        let half_angle = match &surface {
            SurfaceGeometry::Cone(c) => c.cone().half_angle(),
            _ => 0.0,
        };
        // A tabulated cylinder's parameters are both fractions: of its
        // directrix's run and of the generator. A surface of revolution's
        // are its generatrix's own parameter and the angle turned from the
        // start angle; a line's own runs over [0, 1], a spline's is its own,
        // an arc's and an axis-aligned ellipse's is its angle.
        let swept = match (kind, &surface) {
            (122, SurfaceGeometry::Extrusion(e)) => {
                let (lo, hi) = ogeom_geom::Curve3d::domain(e.curve());
                let extent = ogeom_geom::Surface::domain(&surface).1;
                Some(((lo, hi - lo), (extent.0, extent.1 - extent.0), false))
            }
            (120, SurfaceGeometry::Revolution(r)) => {
                let generatrix = self.entity(surface_de)?.at(1).int();
                let (lo, hi) = ogeom_geom::Curve3d::domain(r.curve());
                let generatrix = self.entity(generatrix)?;
                match generatrix.kind {
                    110 => Some(((lo, hi - lo), (0.0, 1.0), true)),
                    126 => Some(((0.0, 1.0), (0.0, 1.0), true)),
                    // An arc's parameter is the angle in its definition
                    // plane, from the start angle the format puts in
                    // [0, 2 pi); this reader's runs from naught at the
                    // start, in the same sense.
                    100 => {
                        let start = (generatrix.at(4).real() - generatrix.at(2).real())
                            .atan2(generatrix.at(3).real() - generatrix.at(1).real())
                            .rem_euclid(core::f64::consts::TAU);
                        Some(((lo - start, 1.0), (0.0, 1.0), true))
                    }
                    // An ellipse with its axes along the definition
                    // plane's: the format's parameter is the angle `t` of
                    // `(cx + a cos t, cy + b sin t)`, `a` along x and `b`
                    // along y whichever is longer, from the start's in
                    // [0, 2 pi). This reader's runs the same way from its
                    // start (its frame a quarter turn on where `b` is the
                    // longer), so the two differ by a constant.
                    104 => ellipse_start_angle(generatrix)
                        .map(|start| ((lo - start, 1.0), (0.0, 1.0), true)),
                    _ => None,
                }
            }
            _ => None,
        };
        let start_angle = if kind == 120 {
            self.entity(surface_de)?.at(2).real()
        } else {
            0.0
        };
        let map = |p: ogeom_math::Point2| -> Option<ogeom_math::Point2> {
            use ogeom_math::Point2 as P;
            // The parameter-space curve was read as a model-space one and
            // carries the unit scale on both coordinates.
            let (u, v) = (p.x / scale, p.y / scale);
            match kind {
                128 => Some(P::new(u, v)),
                190 => Some(P::new(u * scale, v * scale)),
                192 => Some(P::new(u.to_radians(), v * scale)),
                194 => Some(P::new(u.to_radians(), v * scale * half_angle.cos())),
                196 => Some(P::new(u.to_radians(), v.to_radians())),
                198 => Some(P::new((360.0 - v).to_radians(), u.to_radians())),
                122 => swept.map(|((u0, du), (v0, dv), _)| P::new(u0 + du * u, v0 + dv * v)),
                // The generatrix's parameter in `u`, the angle in `v`; the
                // surface was built with the start angle turned in.
                120 => swept.map(|((u0, du), _, _)| P::new(v - start_angle, u0 + du * u)),
                _ => None,
            }
        };
        if map(ogeom_math::Point2::new(0.0, 0.0)).is_none() {
            ogeom_bail!(
                Construction,
                "D{de}: a curve-on-surface carries no model-space curve, and \
                 its surface's parameters are the file's convention for a \
                 kind this reader does not translate; see docs/CAPABILITIES.md, io.iges"
            );
        }
        let mut out = Vec::new();
        for (curve, range) in self.curve_segments(b)? {
            // The parameter-space curve read as a model-space one carries
            // the unit scale; the surface's parameters do not. Every map
            // above is affine, so a spline's chart is the spline on its
            // mapped control points, weights kept: exact, corners and all.
            // Any other curve is fitted at its own parameters, at every
            // span and between the samples, and a miss is said out loud.
            let chart = match &curve {
                Curve::BSpline(spline) => {
                    let mut control = Vec::with_capacity(spline.control_points().len());
                    for c in spline.control_points() {
                        let p = c.point();
                        let Some(q) = map(ogeom_math::Point2::new(p.x, p.y)) else {
                            ogeom_bail!(
                                Construction,
                                "D{de}: a trim's parameters did not translate"
                            );
                        };
                        control.push(Weighted::new(q, c.weight, self.tol)?);
                    }
                    ogeom_geom::BSpline2d::rational(spline.knots().clone(), control)?
                }
                _ => {
                    const SAMPLES: usize = 200;
                    let target = 1e-10;
                    let stations = ogeom_algo::traced::stations(&curve, range, SAMPLES);
                    let fitted = ogeom_algo::traced::fit_traced_2d(
                        |t| {
                            let p = curve.point_at(t, self.tol)?;
                            map(ogeom_math::Point2::new(p.x, p.y)).ok_or_else(|| {
                                ogeom_core::ogeom_err!(
                                    Construction,
                                    "D{de}: a trim's parameters did not translate"
                                )
                            })
                        },
                        &stations,
                        3,
                        target,
                        self.tol,
                    )?;
                    if !fitted.met {
                        self.report.warnings.push(format!(
                            "D{de}: a parameter-space trim fitted to within {:.2e} of \
                             the file's, in the surface's parameters",
                            fitted.error
                        ));
                    }
                    fitted.curve
                }
            };
            // Lifted piece by piece between the chart's corners, so the
            // space curve turns each corner where the chart does, and the
            // pieces joined back into one curve.
            let corners = ogeom_algo::traced::corners_2d(&chart, range);
            let lifted = Curve::OnSurface(Box::new(ogeom_geom::CurveOnSurface::new(
                chart.into(),
                surface.clone(),
            )));
            let target = self.tol.confusion() * 100.0;
            let mut cuts = vec![range.0.min(range.1)];
            cuts.extend(corners);
            cuts.push(range.0.max(range.1));
            let mut pieces = Vec::with_capacity(cuts.len() - 1);
            let mut error = 0.0_f64;
            for pair in cuts.windows(2) {
                let piece = lifted.fitted_bspline_over((pair[0], pair[1]), target, self.tol)?;
                error = error.max(piece.error);
                pieces.push(piece.curve);
            }
            let fitted = if pieces.len() == 1 {
                ogeom_geom::fit::Fitted {
                    curve: pieces.remove(0),
                    error,
                    met: error <= target,
                }
            } else {
                let (curve, moved) = ogeom_algo::traced::joined(&pieces, self.tol)?;
                let error = error + moved;
                ogeom_geom::fit::Fitted {
                    curve,
                    error,
                    met: error <= target,
                }
            };
            if !fitted.met {
                self.report.warnings.push(format!(
                    "D{de}: a parameter-space trim lifted to within {:.2e}",
                    fitted.error
                ));
            }
            let domain = ogeom_geom::Curve3d::domain(&fitted.curve);
            out.push((Curve::from(fitted.curve), domain));
        }
        Ok(out)
    }

    pub(super) fn curve_segments(&mut self, de: i64) -> OgeomResult<Vec<(Curve, (f64, f64))>> {
        let segments = self.painted_segments(de, None)?;
        Ok(segments.into_iter().map(|(c, r, _)| (c, r)).collect())
    }

    /// [`Self::curve_segments`], each with the colour its entity shows
    /// where `paint` holds the colour forced on `de` from above, and with
    /// none, no colour read, where `paint` is `None`. A composite curve's
    /// colour reaches its pieces as [`Self::colours_at`] says.
    fn painted_segments(
        &mut self,
        de: i64,
        paint: Option<Option<Colour>>,
    ) -> OgeomResult<Vec<Segment>> {
        self.nested(|reader| reader.curve_segments_at(de, paint))
    }

    /// The colour a composite curve shows and the colour it forces on its
    /// pieces, as [`Self::colours_at`] reads them. A hierarchy flag the
    /// specification does not define is warned about, and its pieces keep
    /// their own colours.
    fn composite_colours(
        &mut self,
        de: i64,
        forced: Option<Colour>,
    ) -> (Option<Colour>, Option<Colour>) {
        match self.colours_at(de, forced) {
            Ok(split) => split,
            Err(e) => {
                self.colour_warning(
                    de,
                    ColourWarning::Hierarchy,
                    format!("{e}; its pieces keep their own colours"),
                );
                (self.shown_colour(de, forced), None)
            }
        }
    }

    fn curve_segments_at(
        &mut self,
        de: i64,
        paint: Option<Option<Colour>>,
    ) -> OgeomResult<Vec<Segment>> {
        let entity = self.entity(de)?;
        if entity.kind == 102 {
            let below = paint.map(|forced| self.composite_colours(de, forced).1);
            // The composite's matrix carries its constituents on into
            // model space after their own, those it [`carried`]; a point or
            // connect point among them marks where two pieces meet and adds
            // no segment.
            let placement = self.placement(entity)?;
            let n = entity.count(0);
            let mut out = Vec::new();
            for i in 0..n {
                let member = entity.at(1 + i).int();
                let child = self.entity(member)?;
                if matches!(child.kind, 116 | 132) {
                    continue;
                }
                let moves = carried(child);
                let segments = self.painted_segments(member, below)?;
                if moves && placement != Transform::IDENTITY {
                    for (curve, range, colour) in segments {
                        out.push((curve.transformed(&placement, self.tol)?, range, colour));
                    }
                } else {
                    out.extend(segments);
                }
            }
            return Ok(out);
        }
        let path = entity.kind == 106;
        let (curve, range) = self.curve(de)?;
        let colour = paint.and_then(|forced| self.shown_colour(de, forced));
        // A copious-data path is its segments, each its own straight piece:
        // a trim's corners are where its edges meet, not kinks inside one.
        if path && let Curve::BSpline(polyline) = &curve {
            let mut out = Vec::new();
            for pair in polyline.control_points().windows(2) {
                let piece = BSplineCurve::new(
                    KnotVector::new(vec![0.0, 0.0, 1.0, 1.0], 1)?,
                    vec![pair[0].point(), pair[1].point()],
                    self.tol,
                )?;
                out.push((Curve::from(piece), (0.0, 1.0), colour));
            }
            return Ok(out);
        }
        Ok(vec![(curve, range, colour)])
    }

    /// An independent curve as a wire: its segments in the file's order,
    /// each run the way the chain goes, consecutive segments sharing the
    /// vertex where they meet, and a chain that comes back to its start
    /// closing on its first vertex. The wire takes the colour the curve
    /// shows under `forced`, the colour forced on it from above, and each
    /// edge the colour its piece shows where that differs.
    pub(super) fn wireframe(&mut self, de: i64, forced: Option<Colour>) -> OgeomResult<Shape> {
        let segments = self.painted_segments(de, Some(forced))?;
        // Only a composite passes a colour down, so only its hierarchy
        // flag is read.
        let shown = if self.entity(de)?.kind == 102 {
            self.composite_colours(de, forced).0
        } else {
            self.shown_colour(de, forced)
        };
        if segments.is_empty() {
            ogeom_bail!(Construction, "D{de}: a composite curve with no curves");
        }
        let ends: Vec<(Point, Point)> = segments
            .iter()
            .map(|(c, r, _)| Ok((c.point_at(r.0, self.tol)?, c.point_at(r.1, self.tol)?)))
            .collect::<OgeomResult<_>>()?;
        let weld = self.tol.confusion() * 100.0;
        // Each segment's sense along the chain from `start`, or how many
        // segments the chain reaches before a gap.
        let walk = |start: Point| -> Result<Vec<bool>, usize> {
            let mut at = start;
            let mut senses = Vec::with_capacity(ends.len());
            for (i, &(s, e)) in ends.iter().enumerate() {
                let forward = at.distance(s) <= at.distance(e);
                if at.distance(if forward { s } else { e }) > weld {
                    return Err(i);
                }
                senses.push(forward);
                at = if forward { e } else { s };
            }
            Ok(senses)
        };
        let (start, senses) = match (walk(ends[0].0), walk(ends[0].1)) {
            (Ok(senses), _) => (ends[0].0, senses),
            (_, Ok(senses)) => (ends[0].1, senses),
            (Err(a), Err(b)) => ogeom_bail!(
                Construction,
                "D{de}: curve segment {} starts away from where the previous one ended",
                a.max(b)
            ),
        };
        let finish = match senses.last() {
            Some(true) => ends[ends.len() - 1].1,
            _ => ends[ends.len() - 1].0,
        };
        let closed = finish.distance(start) <= weld;
        let head = make_vertex(&mut self.model, start).shape;
        let mut at_vertex = head.clone();
        let mut edges = Vec::with_capacity(segments.len());
        let n = segments.len();
        for (i, (((curve, range, colour), (s, e)), forward)) in
            segments.into_iter().zip(ends).zip(senses).enumerate()
        {
            let next_vertex = if i + 1 == n && closed {
                head.clone()
            } else {
                make_vertex(&mut self.model, if forward { e } else { s }).shape
            };
            let edge = if forward {
                make_edge_between(
                    &mut self.model,
                    curve,
                    range,
                    &at_vertex,
                    &next_vertex,
                    self.tol,
                )?
                .shape
            } else {
                make_edge_between(
                    &mut self.model,
                    curve,
                    range,
                    &next_vertex,
                    &at_vertex,
                    self.tol,
                )?
                .shape
                .reversed()
            };
            if let Some(colour) = colour.filter(|c| Some(*c) != shown) {
                self.colours.insert(edge.node(), colour);
            }
            edges.push(edge);
            at_vertex = next_vertex;
        }
        let wire = ogeom_algo::make_wire(&mut self.model, &edges, self.tol)?.shape;
        if let Some(colour) = shown {
            self.colours.insert(wire.node(), colour);
        }
        Ok(wire)
    }

    /// A point (116) as a vertex where its placement puts it. The display
    /// symbol it may name is no part of the geometry.
    pub(super) fn point(&mut self, de: i64, forced: Option<Colour>) -> OgeomResult<Shape> {
        let entity = self.entity(de)?;
        let at = self.placement(entity)?.apply(self.point3(entity, 0));
        let point = make_vertex(&mut self.model, at).shape;
        if let Some(colour) = self.shown_colour(de, forced) {
            self.colours.insert(point.node(), colour);
        }
        Ok(point)
    }
}
