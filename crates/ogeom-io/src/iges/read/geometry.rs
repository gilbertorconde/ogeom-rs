//! Curves, surfaces, points and directions.

use super::*;

impl<'a> Reader<'a> {
    /// A curve `parent` points at, in the parent's definition space.
    fn child_curve(&mut self, parent: &Entity, de: i64) -> OgeomResult<(Curve, (f64, f64))> {
        let (curve, range) = self.curve(de)?;
        match self.definition_motion(parent, de)? {
            Some(motion) => Ok((curve.transformed(&motion, self.tol)?, range)),
            None => Ok((curve, range)),
        }
    }

    /// A surface `parent` points at, in the parent's definition space.
    fn child_surface(&mut self, parent: &Entity, de: i64) -> OgeomResult<SurfaceGeometry> {
        let surface = self.surface(de)?;
        match self.definition_motion(parent, de)? {
            Some(motion) => Ok(surface.transformed(&motion, self.tol)?),
            None => Ok(surface),
        }
    }

    pub(super) fn point3(&self, e: &Entity, i: usize) -> Point {
        let s = self.report.scale_mm;
        Point::new(
            e.at(i).real() * s,
            e.at(i + 1).real() * s,
            e.at(i + 2).real() * s,
        )
    }

    /// A model-space curve with the range its own definition covers.
    pub(super) fn curve(&mut self, de: i64) -> OgeomResult<(Curve, (f64, f64))> {
        self.nested(|reader| reader.curve_at(de))
    }

    fn curve_at(&mut self, de: i64) -> OgeomResult<(Curve, (f64, f64))> {
        let entity = self.entity(de)?;
        let scale = self.report.scale_mm;
        let (curve, range) = match entity.kind {
            110 => {
                let a = self.point3(entity, 0);
                let b = self.point3(entity, 3);
                let line = LineCurve::segment(a, b, self.tol)?;
                (Curve::from(line), (0.0, a.distance(b)))
            }
            100 => {
                // Centre, start and end in the definition plane at z = zt;
                // the arc runs counter-clockwise from start to end.
                let zt = entity.at(0).real() * scale;
                let c = Point::new(entity.at(1).real() * scale, entity.at(2).real() * scale, zt);
                let s = Point::new(entity.at(3).real() * scale, entity.at(4).real() * scale, zt);
                let e = Point::new(entity.at(5).real() * scale, entity.at(6).real() * scale, zt);
                let radius = c.distance(s);
                let x = Direction::new(s - c, self.tol)?;
                let frame = Frame::new(c, Direction::Z, x, self.tol)?;
                let circle = Circle::new(frame, radius, self.tol)?;
                let to_end = e - c;
                let ang = to_end
                    .dot(frame.y().vector())
                    .atan2(to_end.dot(frame.x().vector()))
                    .rem_euclid(core::f64::consts::TAU);
                let sweep = if ang <= self.tol.parametric() {
                    core::f64::consts::TAU
                } else {
                    ang
                };
                (Curve::from(CircleCurve::new(circle)), (0.0, sweep))
            }
            104 => self.conic(de, entity)?,
            112 => self.spline_curve(de, entity)?,
            126 => self.nurbs_curve(de, entity)?,
            130 => self.offset_curve(de, entity)?,
            106 => self.copious_path(de, entity)?,
            102 => ogeom_bail!(
                Construction,
                "D{de}: a composite curve is a sequence, not a curve; the \
                 caller walks its segments"
            ),
            kind => ogeom_bail!(
                Construction,
                "D{de}: curve entity type {kind}{} is not translated; see \
                 docs/CAPABILITIES.md, io.iges",
                super::super::entity_name(kind).map_or_else(String::new, |n| format!(" ({n})"))
            ),
        };
        // The entity's placement moves the curve into model space.
        let placement = self.placement(entity)?;
        if placement == Transform::IDENTITY {
            Ok((curve, range))
        } else {
            Ok((curve.transformed(&placement, self.tol)?, range))
        }
    }

    /// Copious data drawn as a path (106, forms 11, 12, 13 and 63): its
    /// points joined by straight segments, as the degree-one B-spline
    /// through them, exact, one span per segment and the parameter the
    /// point's index. The interpretation flag says how the points are
    /// listed: pairs in a plane at a common height, triples, or triples
    /// each followed by a vector, which the path does not use. Form 63 is
    /// a closed planar path, its last point the first again. A point
    /// repeating the one before it adds no segment.
    fn copious_path(&mut self, de: i64, entity: &Entity) -> OgeomResult<(Curve, (f64, f64))> {
        if !matches!(entity.form, 11 | 12 | 13 | 63) {
            ogeom_bail!(
                Construction,
                "D{de}: copious data form {} is a set of points, not a curve",
                entity.form
            );
        }
        let scale = self.report.scale_mm;
        let flag = entity.at(0).int();
        let count = entity.count(1);
        let (first, stride) = match flag {
            1 => (3, 2),
            2 => (2, 3),
            3 => (2, 6),
            other => ogeom_bail!(
                Construction,
                "D{de}: copious data interpretation flag {other} is not 1, 2 or 3"
            ),
        };
        let height = if flag == 1 { entity.at(2).real() } else { 0.0 };
        let mut points: Vec<Point> = Vec::with_capacity(count + 1);
        for i in 0..count {
            let at = first + i * stride;
            let z = if flag == 1 {
                height
            } else {
                entity.at(at + 2).real()
            };
            let p = Point::new(
                entity.at(at).real() * scale,
                entity.at(at + 1).real() * scale,
                z * scale,
            );
            if points
                .last()
                .is_none_or(|q| q.distance(p) > self.tol.confusion())
            {
                points.push(p);
            }
        }
        if entity.form == 63
            && let (Some(&head), Some(&tail)) = (points.first(), points.last())
            && head.distance(tail) > self.tol.confusion()
        {
            points.push(head);
        }
        if points.len() < 2 {
            ogeom_bail!(Construction, "D{de}: copious data draws no segment");
        }
        let n = points.len();
        let mut knots = Vec::with_capacity(n + 2);
        knots.push(0.0);
        #[allow(clippy::cast_precision_loss, reason = "point counts")]
        knots.extend((0..n).map(|i| i as f64));
        #[allow(clippy::cast_precision_loss, reason = "point counts")]
        knots.push((n - 1) as f64);
        let curve = BSplineCurve::new(KnotVector::new(knots, 1)?, points, self.tol)?;
        #[allow(clippy::cast_precision_loss, reason = "point counts")]
        let range = (0.0, (n - 1) as f64);
        Ok((Curve::from(curve), range))
    }

    /// Conic arc: `A x² + B xy + C y² + D x + E y + F = 0` in the definition
    /// plane. The coefficients say which conic it is (both squares one sign
    /// an ellipse, opposite signs a hyperbola, one square missing a
    /// parabola), and each translates to its own curve, the arc's ends read
    /// off the start and terminate points. A conic whose axes turn (`B` not
    /// zero) is read in the frame turned by `θ`, `tan 2θ = B / (A − C)`,
    /// where its cross term vanishes, and turned back: the curve is exact
    /// either way.
    fn conic(&mut self, de: i64, entity: &Entity) -> OgeomResult<(Curve, (f64, f64))> {
        let scale = self.report.scale_mm;
        let (a, b, c, d, e, f) = (
            entity.at(0).real(),
            entity.at(1).real(),
            entity.at(2).real(),
            entity.at(3).real(),
            entity.at(4).real(),
            entity.at(5).real(),
        );
        let zt = entity.at(6).real() * scale;
        let start = Point::new(entity.at(7).real() * scale, entity.at(8).real() * scale, zt);
        let end = Point::new(
            entity.at(9).real() * scale,
            entity.at(10).real() * scale,
            zt,
        );
        if b.abs() > 1e-12 {
            let theta = 0.5 * b.atan2(a - c);
            let (sin, cos) = theta.sin_cos();
            // x = x' cos θ − y' sin θ, y = x' sin θ + y' cos θ.
            let turned = [
                a * cos * cos + b * cos * sin + c * sin * sin,
                a * sin * sin - b * cos * sin + c * cos * cos,
                d * cos + e * sin,
                -d * sin + e * cos,
                f,
            ];
            let about = ogeom_math::Axis::new(Point::ORIGIN, Direction::Z);
            let back = Transform::rotation(about, theta);
            let into = Transform::rotation(about, -theta);
            let (curve, range) =
                self.axis_aligned_conic(de, turned, zt, into.apply(start), into.apply(end))?;
            return Ok((curve.transformed(&back, self.tol)?, range));
        }
        self.axis_aligned_conic(de, [a, c, d, e, f], zt, start, end)
    }

    /// [`Reader::conic`] once its axes are the definition plane's own:
    /// `A x² + C y² + D x + E y + F = 0`.
    fn axis_aligned_conic(
        &mut self,
        de: i64,
        [a, c, d, e, f]: [f64; 5],
        zt: f64,
        start: Point,
        end: Point,
    ) -> OgeomResult<(Curve, (f64, f64))> {
        let scale = self.report.scale_mm;
        // Both squares present and of one sign: an ellipse, its coefficients
        // made positive.
        if a != 0.0 && c != 0.0 && (a > 0.0) == (c > 0.0) {
            let sign = if a > 0.0 { 1.0 } else { -1.0 };
            return self.ellipse_arc(de, [a, c, d, e, f].map(|k| k * sign), zt, start, end);
        }
        if a != 0.0 && c != 0.0 {
            return Self::hyperbola_arc(de, [a, c, d, e, f], zt, start, end, scale, self.tol);
        }
        if (a == 0.0) != (c == 0.0) {
            return Self::parabola_arc(de, [a, c, d, e, f], zt, start, end, scale, self.tol);
        }
        ogeom_bail!(Construction, "D{de}: conic arc coefficients close no conic")
    }

    /// The ellipse arm of [`Reader::conic`]: `A x² + C y² + D x + E y + F = 0`
    /// with `A` and `C` positive.
    fn ellipse_arc(
        &mut self,
        de: i64,
        [a, c, d, e, f]: [f64; 5],
        zt: f64,
        start: Point,
        end: Point,
    ) -> OgeomResult<(Curve, (f64, f64))> {
        let scale = self.report.scale_mm;
        let cx = -d / (2.0 * a);
        let cy = -e / (2.0 * c);
        let rhs = a * cx * cx + c * cy * cy - f;
        let (ra2, rb2) = (rhs / a, rhs / c);
        if ra2 <= 0.0 || rb2 <= 0.0 {
            ogeom_bail!(
                Construction,
                "D{de}: conic arc coefficients close no ellipse"
            );
        }
        let centre = Point::new(cx * scale, cy * scale, zt);
        let (rx, ry) = (ra2.sqrt() * scale, rb2.sqrt() * scale);
        // The ellipse type wants major ≥ minor; when the x semi-axis is the
        // smaller one, a quarter-turn of the frame swaps the roles.
        let (frame, major, minor) = if rx >= ry {
            (
                Frame::new(centre, Direction::Z, Direction::X, self.tol)?,
                rx,
                ry,
            )
        } else {
            (
                Frame::new(centre, Direction::Z, Direction::Y, self.tol)?,
                ry,
                rx,
            )
        };
        let ellipse = Ellipse::new(frame, major, minor, self.tol)?;
        let angle_of = |p: Point| -> f64 {
            let local = frame.to_local(p);
            (local.y / minor)
                .atan2(local.x / major)
                .rem_euclid(core::f64::consts::TAU)
        };
        let t0 = angle_of(start);
        let mut t1 = angle_of(end);
        if t1 <= t0 + self.tol.parametric() {
            t1 += core::f64::consts::TAU;
        }
        Ok((Curve::from(EllipseCurve::new(ellipse)), (t0, t1)))
    }

    /// The hyperbola arm of [`Reader::conic`]: squares of opposite sign.
    /// The branch is the one the arc's ends stand on, its parameter the
    /// natural one, `(a cosh t, b sinh t)`, and the arc runs in increasing
    /// parameter, the frame turned over where the file's ends run the other
    /// way.
    fn hyperbola_arc(
        de: i64,
        [a, c, d, e, f]: [f64; 5],
        zt: f64,
        start: Point,
        end: Point,
        scale: f64,
        tol: Tolerances,
    ) -> OgeomResult<(Curve, (f64, f64))> {
        let cx = -d / (2.0 * a);
        let cy = -e / (2.0 * c);
        let rhs = a * cx * cx + c * cy * cy - f;
        if rhs == 0.0 {
            ogeom_bail!(
                Construction,
                "D{de}: conic arc coefficients close no hyperbola; they cross"
            );
        }
        // Divided through by the right-hand side, the positive square names
        // the transverse axis.
        let (pa, pc) = (a / rhs, c / rhs);
        let (major, minor, along_x) = if pa > 0.0 {
            ((1.0 / pa).sqrt(), (-1.0 / pc).sqrt(), true)
        } else {
            ((1.0 / pc).sqrt(), (-1.0 / pa).sqrt(), false)
        };
        let centre = Point::new(cx * scale, cy * scale, zt);
        let axis = if along_x { Direction::X } else { Direction::Y };
        // The branch: where the ends stand along the transverse axis.
        let side = (start - centre).dot(axis.vector());
        let x = if side >= 0.0 {
            axis
        } else {
            Direction::new(-axis.vector(), tol)?
        };
        let build = |z: Direction| -> OgeomResult<(Curve, (f64, f64))> {
            let frame = Frame::new(centre, z, x, tol)?;
            let (major, minor) = (major * scale, minor * scale);
            let hyperbola = Hyperbola::new(frame, major, minor, tol)?;
            let t_of = |p: Point| (frame.to_local(p).y / minor).asinh();
            let (t0, t1) = (t_of(start), t_of(end));
            let extent = t0.abs().max(t1.abs()).max(1e-3) * 1.5;
            Ok((
                Curve::from(HyperbolaCurve::new(hyperbola, extent)?),
                (t0, t1),
            ))
        };
        let (curve, (t0, t1)) = build(Direction::Z)?;
        if t1 > t0 {
            return Ok((curve, (t0, t1)));
        }
        // Turned over: the same branch, the parameter running the other way.
        let (curve, (t0, t1)) = build(Direction::new(-Direction::Z.vector(), tol)?)?;
        Ok((curve, (t0, t1)))
    }

    /// The parabola arm of [`Reader::conic`]: one square missing. The axis
    /// is the missing square's direction; the parameter runs along the
    /// other, as this vocabulary's parabola does.
    fn parabola_arc(
        de: i64,
        [a, c, d, e, f]: [f64; 5],
        zt: f64,
        start: Point,
        end: Point,
        scale: f64,
        tol: Tolerances,
    ) -> OgeomResult<(Curve, (f64, f64))> {
        // `A x² + D x + E y + F = 0` opens along y; `C y² + D x + E y + F = 0`
        // along x. Either is `axis = apex + k (across - apex)²`.
        let (apex_across, apex_along, k, along) = if c == 0.0 {
            if e == 0.0 {
                ogeom_bail!(
                    Construction,
                    "D{de}: conic arc coefficients close no parabola"
                );
            }
            let x0 = -d / (2.0 * a);
            let y0 = -(a * x0 * x0 + d * x0 + f) / e;
            (x0, y0, -a / e, Direction::Y)
        } else {
            if d == 0.0 {
                ogeom_bail!(
                    Construction,
                    "D{de}: conic arc coefficients close no parabola"
                );
            }
            let y0 = -e / (2.0 * c);
            let x0 = -(c * y0 * y0 + e * y0 + f) / d;
            (y0, x0, -c / d, Direction::X)
        };
        let apex = if c == 0.0 {
            Point::new(apex_across * scale, apex_along * scale, zt)
        } else {
            Point::new(apex_along * scale, apex_across * scale, zt)
        };
        // The axis points the way the parabola opens.
        let x = if k >= 0.0 {
            along
        } else {
            Direction::new(-along.vector(), tol)?
        };
        // `axis = k across²` against `axis = across² / (4 f)`.
        let focal = scale / (4.0 * k.abs());
        let build = |z: Direction| -> OgeomResult<(Curve, (f64, f64))> {
            let frame = Frame::new(apex, z, x, tol)?;
            let parabola = Parabola::new(frame, focal, tol)?;
            let t_of = |p: Point| frame.to_local(p).y;
            let (t0, t1) = (t_of(start), t_of(end));
            let extent = t0.abs().max(t1.abs()).max(1e-3) * 1.5;
            Ok((Curve::from(ParabolaCurve::new(parabola, extent)?), (t0, t1)))
        };
        let (curve, (t0, t1)) = build(Direction::Z)?;
        if t1 > t0 {
            return Ok((curve, (t0, t1)));
        }
        let (curve, (t0, t1)) = build(Direction::new(-Direction::Z.vector(), tol)?)?;
        Ok((curve, (t0, t1)))
    }

    /// Offset curve (130): a base curve displaced perpendicular to a
    /// reference direction. The file displaces along the reference crossed
    /// with the tangent; this vocabulary's offset runs along the tangent
    /// crossed with the reference, so the distance flips sign. A constant
    /// distance is the exact offset curve. A distance that varies (type 2,
    /// linearly with arc length from `D1` at `TD1` to `D2` at `TD2`; type 3,
    /// as a coordinate of another curve at the same parameter) has no
    /// closed form, and the displaced curve is fitted, same-parameter with
    /// the base curve, to a hundredth of a micron between its samples as
    /// well as at them, or the reach is warned of.
    fn offset_curve(&mut self, de: i64, entity: &Entity) -> OgeomResult<(Curve, (f64, f64))> {
        let scale = self.report.scale_mm;
        let kind = entity.at(1).int();
        let (d1, d2) = (entity.at(5).real(), entity.at(7).real());
        if kind != 1 || (d1 - d2).abs() > 1e-12 {
            return self.varying_offset(de, entity, kind);
        }
        let (basis, range) = self.child_curve(entity, entity.at(0).int())?;
        let reference = Direction::from_coords(
            entity.at(9).real(),
            entity.at(10).real(),
            entity.at(11).real(),
            self.tol,
        )?;
        let (tt1, tt2) = (entity.at(12).real(), entity.at(13).real());
        let range = if tt2 > tt1 { (tt1, tt2) } else { range };
        let offset = OffsetCurve::new(basis, -d1 * scale, reference)?;
        Ok((Curve::Offset(Box::new(offset)), range))
    }

    /// The varying arm of [`Reader::offset_curve`].
    fn varying_offset(
        &mut self,
        de: i64,
        entity: &Entity,
        kind: i64,
    ) -> OgeomResult<(Curve, (f64, f64))> {
        let scale = self.report.scale_mm;
        let (basis, range) = self.child_curve(entity, entity.at(0).int())?;
        let reference = Direction::from_coords(
            entity.at(9).real(),
            entity.at(10).real(),
            entity.at(11).real(),
            self.tol,
        )?
        .vector();
        let (tt1, tt2) = (entity.at(12).real(), entity.at(13).real());
        let range = if tt2 > tt1 { (tt1, tt2) } else { range };
        // Sampled at every span of the base, and the fit held to its
        // target between the samples as well as at them, against the law
        // evaluated wherever the fit is measured.
        const SAMPLES: usize = 400;
        let stations = ogeom_algo::traced::stations(&basis, range, SAMPLES);
        let distance: Box<dyn Fn(f64) -> OgeomResult<f64>> = match kind {
            2 => {
                // Linear in arc length along the base, from TD1 to TD2: the
                // length to each station integrated once, and from the
                // station below to any parameter on demand.
                let (d1, td1, d2, td2) = (
                    entity.at(5).real(),
                    entity.at(6).real(),
                    entity.at(7).real(),
                    entity.at(8).real(),
                );
                let mut lengths = vec![0.0_f64];
                for pair in stations.windows(2) {
                    let held = lengths[lengths.len() - 1];
                    lengths.push(
                        held + ogeom_algo::curve_length(&basis, (pair[0], pair[1]), self.tol)?
                            / scale,
                    );
                }
                let span = td2 - td1;
                let (basis, stations, tol) = (basis.clone(), stations.clone(), self.tol);
                Box::new(move |t| {
                    let i = stations.partition_point(|&s| s <= t).saturating_sub(1);
                    let along = lengths[i]
                        + ogeom_algo::curve_length(&basis, (stations[i], t), tol)? / scale;
                    let f = if span.abs() > 0.0 {
                        (along - td1) / span
                    } else {
                        0.0
                    };
                    Ok(d1 + (d2 - d1) * f)
                })
            }
            3 => {
                // A coordinate (TT: 1 x, 2 y, 3 z) of another curve at the
                // same parameter.
                let (function, _) = self.curve(entity.at(2).int())?;
                let which = entity.at(3).int();
                let tol = self.tol;
                Box::new(move |t| {
                    let p = function.point_at(t, tol)?;
                    let value = match which {
                        1 => p.x,
                        2 => p.y,
                        _ => p.z,
                    };
                    Ok(value / scale)
                })
            }
            _ => ogeom_bail!(
                Construction,
                "D{de}: offset curve type {kind} names no distance law"
            ),
        };
        let tol = self.tol;
        let displaced = |t: f64| -> OgeomResult<Point> {
            let p = basis.point_at(t, tol)?;
            let tangent = basis.d1_at(t, tol)?;
            let side = reference.cross(tangent);
            let m = side.magnitude();
            if m <= tol.angular() {
                ogeom_bail!(
                    Construction,
                    "D{de}: the offset's reference runs along its base curve"
                );
            }
            Ok(p + side * (distance(t)? * scale / m))
        };
        let fitted = ogeom_algo::traced::fit_traced(
            displaced,
            &stations,
            3,
            self.tol.confusion() * 100.0,
            self.tol,
        )?;
        if !fitted.met {
            self.report.warnings.push(format!(
                "D{de}: a varying offset curve fitted to {:.2e}",
                fitted.error
            ));
        }
        Ok((Curve::from(fitted.curve), range))
    }

    fn spline_curve(&mut self, de: i64, entity: &Entity) -> OgeomResult<(Curve, (f64, f64))> {
        let n = entity.count(3);
        if n == 0 {
            ogeom_bail!(Construction, "D{de}: a spline curve with no segments");
        }
        let scale = self.report.scale_mm;
        // Break points T(1..=N+1), then 12 coefficients per segment; the
        // polynomial argument runs over [0, h] within each span.
        let t = |i: usize| entity.at(4 + i).real();
        let base = 4 + n + 1;
        let mut control: Vec<Point> = Vec::with_capacity(3 * n + 1);
        let mut knots: Vec<f64> = vec![t(0); 4];
        for seg in 0..n {
            let h = t(seg + 1) - t(seg);
            if h <= 0.0 {
                ogeom_bail!(Construction, "D{de}: spline segment {seg} has no span");
            }
            let co = |k: usize| entity.at(base + 12 * seg + k).real();
            let (ax, bx, cx, dx) = (co(0), co(1), co(2), co(3));
            let (ay, by, cy, dy) = (co(4), co(5), co(6), co(7));
            let (az, bz, cz, dz) = (co(8), co(9), co(10), co(11));
            let at = |s: f64| {
                Point::new(
                    (ax + s * (bx + s * (cx + s * dx))) * scale,
                    (ay + s * (by + s * (cy + s * dy))) * scale,
                    (az + s * (bz + s * (cz + s * dz))) * scale,
                )
            };
            // Bernstein form of a cubic on [0, h]: the endpoints, and one
            // third of the end derivatives standing off them.
            let p0 = at(0.0);
            let p3 = at(h);
            let d0 = Vector::new(bx, by, bz) * (h * scale / 3.0);
            let d1 = Vector::new(
                bx + 2.0 * cx * h + 3.0 * dx * h * h,
                by + 2.0 * cy * h + 3.0 * dy * h * h,
                bz + 2.0 * cz * h + 3.0 * dz * h * h,
            ) * (h * scale / 3.0);
            if seg == 0 {
                control.push(p0);
            }
            control.push(p0 + d0);
            control.push(p3 - d1);
            control.push(p3);
            if seg + 1 < n {
                knots.extend([t(seg + 1); 3]);
            }
        }
        knots.extend([t(n); 4]);
        let curve = BSplineCurve::new(KnotVector::new(knots, 3)?, control, self.tol)?;
        let range = ogeom_geom::Curve3d::domain(&curve);
        Ok((Curve::from(curve), range))
    }

    /// Rational B-spline curve, the direct translation.
    fn nurbs_curve(&mut self, de: i64, entity: &Entity) -> OgeomResult<(Curve, (f64, f64))> {
        let k = entity.count(0);
        let degree = entity.count(1);
        if degree == 0 {
            ogeom_bail!(Construction, "D{de}: a B-spline curve of degree zero");
        }
        let n_ctrl = k + 1;
        let n_knots = n_ctrl + degree + 1;
        let knots: Vec<f64> = (0..n_knots).map(|i| entity.at(6 + i).real()).collect();
        let w_base = 6 + n_knots;
        let p_base = w_base + n_ctrl;
        let scale = self.report.scale_mm;
        let mut control = Vec::with_capacity(n_ctrl);
        for i in 0..n_ctrl {
            let w = entity.at(w_base + i).real();
            let p = Point::new(
                entity.at(p_base + 3 * i).real() * scale,
                entity.at(p_base + 3 * i + 1).real() * scale,
                entity.at(p_base + 3 * i + 2).real() * scale,
            );
            control.push(Weighted::new(p, w, self.tol)?);
        }
        let curve = BSplineCurve::rational(KnotVector::new(knots, degree)?, control)?;
        let v0 = entity.at(p_base + 3 * n_ctrl).real();
        let v1 = entity.at(p_base + 3 * n_ctrl + 1).real();
        let range = if v1 > v0 {
            let (held, reach) = range_on_knots(de, &curve, (v0, v1), self.tol)?;
            if held != (v0, v1) {
                if self.range_held.insert(de) {
                    self.range_holds.0 += 1;
                }
                self.range_holds.1 = self.range_holds.1.max(reach);
            }
            held
        } else {
            ogeom_geom::Curve3d::domain(&curve)
        };
        Ok((Curve::from(curve), range))
    }

    /// A model-space surface.
    pub(super) fn surface(&mut self, de: i64) -> OgeomResult<SurfaceGeometry> {
        self.nested(|reader| reader.surface_at(de))
    }

    fn surface_at(&mut self, de: i64) -> OgeomResult<SurfaceGeometry> {
        let entity = self.entity(de)?;
        let scale = self.report.scale_mm;
        let surface: SurfaceGeometry = match entity.kind {
            108 => {
                // A x + B y + C z = D, unbounded; any face's trim bounds it.
                let normal = Vector::new(
                    entity.at(0).real(),
                    entity.at(1).real(),
                    entity.at(2).real(),
                );
                let d = entity.at(3).real();
                let origin = Point::ORIGIN + normal * (d / normal.dot(normal)) * scale;
                let plane = Plane::through(origin, Direction::new(normal, self.tol)?);
                PlaneSurface::over(
                    plane,
                    (-SURFACE_EXTENT, SURFACE_EXTENT),
                    (-SURFACE_EXTENT, SURFACE_EXTENT),
                )?
                .into()
            }
            190 => {
                let point = self.location_entity(entity.at(0).int())?;
                let normal = self.direction_entity(entity.at(1).int())?;
                // A parameterized plane names the direction its `u` runs.
                let plane = match self.reference_direction(entity, 2)? {
                    Some(x) => Plane::new(Frame::new(point, normal, x, self.tol)?),
                    None => Plane::through(point, normal),
                };
                PlaneSurface::over(
                    plane,
                    (-SURFACE_EXTENT, SURFACE_EXTENT),
                    (-SURFACE_EXTENT, SURFACE_EXTENT),
                )?
                .into()
            }
            120 => {
                // Axis line, generatrix, start and terminate angles.
                let axis = {
                    let (line, _) = self.child_curve(entity, entity.at(0).int())?;
                    let Curve::Line(l) = line else {
                        ogeom_bail!(
                            Construction,
                            "D{de}: a surface of revolution's axis is not a line"
                        );
                    };
                    l.axis()
                };
                let (curve, range) = self.child_curve(entity, entity.at(1).int())?;
                let mut curve = trimmed_to(curve, range, self.tol)?;
                let sa = entity.at(2).real();
                let ta = entity.at(3).real();
                let sweep = if ta > sa {
                    ta - sa
                } else {
                    core::f64::consts::TAU
                };
                if sa.abs() > self.tol.parametric() {
                    curve = curve.transformed(&Transform::rotation(axis, sa), self.tol)?;
                }
                RevolutionSurface::new(curve, axis, sweep)?.into()
            }
            122 => {
                // Directrix, plus the far end of a generator drawn through
                // the directrix's start point.
                let (curve, range) = self.child_curve(entity, entity.at(0).int())?;
                let start = curve.point_at(range.0, self.tol)?;
                let far = self.point3(entity, 1);
                let vec = far - start;
                let curve = trimmed_to(curve, range, self.tol)?;
                ExtrusionSurface::new(curve, Direction::new(vec, self.tol)?, vec.magnitude())?
                    .into()
            }
            128 => self.nurbs_surface(de, entity)?,
            114 => self.spline_surface(de, entity)?,
            118 => self.ruled_surface(de, entity)?,
            140 => {
                // Normal, distance, base surface: displaced along the
                // file's direction, which is the base's own normal or its
                // opposite; the sign carries the difference.
                let given = Direction::from_coords(
                    entity.at(0).real(),
                    entity.at(1).real(),
                    entity.at(2).real(),
                    self.tol,
                )?;
                let distance = entity.at(3).real() * scale;
                let basis = self.child_surface(entity, entity.at(4).int())?;
                let ((ua, ub), (va, vb)) = ogeom_geom::Surface::domain(&basis);
                let own = ogeom_geom::Surface::normal_at(
                    &basis,
                    f64::midpoint(ua, ub),
                    f64::midpoint(va, vb),
                    self.tol,
                )?;
                let signed = if own.vector().dot(given.vector()) < 0.0 {
                    -distance
                } else {
                    distance
                };
                SurfaceGeometry::Offset(Box::new(OffsetSurface::new(basis, signed)?))
            }
            192 => {
                let point = self.location_entity(entity.at(0).int())?;
                let dir = self.direction_entity(entity.at(1).int())?;
                let radius = entity.at(2).real() * scale;
                let frame = self.framed(point, dir, entity, 3)?;
                CylinderSurface::new(
                    Cylinder::new(frame, radius, self.tol)?,
                    (-SURFACE_EXTENT, SURFACE_EXTENT),
                )?
                .into()
            }
            194 => {
                let point = self.location_entity(entity.at(0).int())?;
                let dir = self.direction_entity(entity.at(1).int())?;
                let radius = entity.at(2).real() * scale;
                let half_angle = entity.at(3).real().to_radians();
                let frame = self.framed(point, dir, entity, 4)?;
                ConeSurface::new(
                    Cone::new(frame, radius, half_angle, self.tol)?,
                    (-SURFACE_EXTENT, SURFACE_EXTENT),
                )?
                .into()
            }
            196 => {
                let centre = self.location_entity(entity.at(0).int())?;
                let radius = entity.at(1).real() * scale;
                // A parameterized sphere names its axis and where `u` starts.
                if entity.at(2).int() != 0 {
                    let axis = self.direction_entity(entity.at(2).int())?;
                    let frame = self.framed(centre, axis, entity, 3)?;
                    SphereSurface::new(Sphere::new(frame, radius, self.tol)?).into()
                } else {
                    SphereSurface::new(Sphere::centred(centre, radius, self.tol)?).into()
                }
            }
            198 => {
                let centre = self.location_entity(entity.at(0).int())?;
                let dir = self.direction_entity(entity.at(1).int())?;
                let major = entity.at(2).real() * scale;
                let minor = entity.at(3).real() * scale;
                let frame = self.framed(centre, dir, entity, 4)?;
                TorusSurface::new(Torus::new(frame, major, minor, self.tol)?).into()
            }
            kind => ogeom_bail!(
                Construction,
                "D{de}: surface entity type {kind}{} is not translated; see \
                 docs/CAPABILITIES.md, io.iges",
                super::super::entity_name(kind).map_or_else(String::new, |n| format!(" ({n})"))
            ),
        };
        let placement = self.placement(entity)?;
        if placement == Transform::IDENTITY {
            Ok(surface)
        } else {
            Ok(surface.transformed(&placement, self.tol)?)
        }
    }

    /// Ruled surface (118): the straight lines between points of equal
    /// parameter on two curves, as a patch of degree one across. Both
    /// curves in their exact spline form over `[0, 1]`, raised to one
    /// degree and refined to one knot vector, the second walked backward
    /// where the file's direction flag says so. The file's form 0 joins
    /// points of equal *arc length* fraction; that is read as equal
    /// parameter, exact for the uniform-speed curves and a hair off for the
    /// rest.
    fn ruled_surface(&mut self, de: i64, entity: &Entity) -> OgeomResult<SurfaceGeometry> {
        let (first, first_range) = self.child_curve(entity, entity.at(0).int())?;
        let (second, second_range) = self.child_curve(entity, entity.at(1).int())?;
        let mut a = first.to_bspline_over(first_range, self.tol)?;
        let mut b = second.to_bspline_over(second_range, self.tol)?;
        if entity.at(2).int() == 1 {
            let Curve::BSpline(turned) =
                ogeom_geom::Reversible::reversed(&Curve::BSpline(b.clone()))
            else {
                ogeom_bail!(Construction, "D{de}: a reversed spline is not a spline");
            };
            b = turned;
        }
        while a.degree() < b.degree() {
            a = a.elevated(self.tol)?;
        }
        while b.degree() < a.degree() {
            b = b.elevated(self.tol)?;
        }
        let tol = self.tol;
        let unify = |target: &mut BSplineCurve, source: &BSplineCurve| -> OgeomResult<()> {
            let (lo, hi) = source.knots().domain();
            for (value, multiplicity) in source.knots().distinct() {
                if value <= lo + 1e-12 || value >= hi - 1e-12 {
                    continue;
                }
                let held = target.knots().multiplicity_of(value);
                if multiplicity > held {
                    *target = target.with_knot_inserted(value, multiplicity - held, tol)?;
                }
            }
            Ok(())
        };
        unify(&mut a, &b)?;
        unify(&mut b, &a)?;
        let nu = a.control_points().len();
        if b.control_points().len() != nu {
            ogeom_bail!(
                Construction,
                "D{de}: the ruled surface's curves refine to different nets"
            );
        }
        let mut points: Vec<Weighted<Point>> = Vec::with_capacity(nu * 2);
        for i in 0..nu {
            points.push(a.control_points()[i]);
            points.push(b.control_points()[i]);
        }
        let grid = ControlGrid::new(points, nu, 2)?;
        let across = KnotVector::new(vec![0.0, 0.0, 1.0, 1.0], 1)?;
        Ok(BSplineSurface::rational(a.knots().clone(), across, grid)?.into())
    }

    /// Parametric spline surface (114): a grid of bicubic polynomial
    /// patches, each over its own span of break points, its sixteen
    /// coefficients per coordinate multiplying `s^m t^l` at index `m + 4l`
    /// with `s` and `t` measured from the patch's first break points. Each
    /// patch is converted to Bézier form exactly (its monomials scaled to
    /// the unit square, then to the Bernstein basis both ways) and the
    /// patches joined on shared rows, every break point a knot of
    /// multiplicity three: the spline curve's (112) construction, both ways.
    /// After each row of patches the file carries one arbitrary patch, and
    /// after the last row one arbitrary row; both are skipped.
    fn spline_surface(&mut self, de: i64, entity: &Entity) -> OgeomResult<SurfaceGeometry> {
        let m = entity.count(2);
        let n = entity.count(3);
        if m == 0 || n == 0 {
            ogeom_bail!(Construction, "D{de}: a spline surface with no patches");
        }
        let scale = self.report.scale_mm;
        let tu = |i: usize| entity.at(4 + i).real();
        let tv = |j: usize| entity.at(4 + m + 1 + j).real();
        let base = 4 + (m + 1) + (n + 1);
        let (rows, columns) = (3 * m + 1, 3 * n + 1);
        let mut net = vec![Point::ORIGIN; rows * columns];
        // Monomial coefficients on [0, 1] to Bernstein control values:
        // `p_r = Σ_{k ≤ r} C(r, k) / C(3, k) · b_k`.
        const TO_BERNSTEIN: [[f64; 4]; 4] = [
            [1.0, 0.0, 0.0, 0.0],
            [1.0, 1.0 / 3.0, 0.0, 0.0],
            [1.0, 2.0 / 3.0, 1.0 / 3.0, 0.0],
            [1.0, 1.0, 1.0, 1.0],
        ];
        for i in 0..m {
            let h = tu(i + 1) - tu(i);
            for j in 0..n {
                let k = tv(j + 1) - tv(j);
                if h <= 0.0 || k <= 0.0 {
                    ogeom_bail!(
                        Construction,
                        "D{de}: spline surface patch ({i}, {j}) has no span"
                    );
                }
                let at = base + (i * (n + 1) + j) * 48;
                let mut coords = [[[0.0_f64; 4]; 4]; 3];
                for (axis, block) in coords.iter_mut().enumerate() {
                    // b[mu][lv]: the coefficient of σ^mu τ^lv on the unit square.
                    let mut b = [[0.0_f64; 4]; 4];
                    for (mu, row) in b.iter_mut().enumerate() {
                        for (lv, value) in row.iter_mut().enumerate() {
                            let raw = entity.at(at + 16 * axis + mu + 4 * lv).real();
                            #[allow(clippy::cast_possible_wrap, clippy::cast_possible_truncation)]
                            let scaled = raw * h.powi(mu as i32) * k.powi(lv as i32);
                            *value = scaled;
                        }
                    }
                    // Bernstein in s, then in t.
                    let mut q = [[0.0_f64; 4]; 4];
                    for r in 0..4 {
                        for lv in 0..4 {
                            q[r][lv] = (0..4).map(|mu| TO_BERNSTEIN[r][mu] * b[mu][lv]).sum();
                        }
                    }
                    for r in 0..4 {
                        for c in 0..4 {
                            block[r][c] = (0..4).map(|lv| TO_BERNSTEIN[c][lv] * q[r][lv]).sum();
                        }
                    }
                }
                for r in 0..4 {
                    for c in 0..4 {
                        net[(3 * i + r) * columns + 3 * j + c] = Point::new(
                            coords[0][r][c] * scale,
                            coords[1][r][c] * scale,
                            coords[2][r][c] * scale,
                        );
                    }
                }
            }
        }
        let knots = |count: usize, at: &dyn Fn(usize) -> f64| -> Vec<f64> {
            let mut out = vec![at(0); 4];
            for i in 1..count {
                out.extend([at(i); 3]);
            }
            out.extend([at(count); 4]);
            out
        };
        let grid = ControlGrid::new(
            net.into_iter()
                .map(|p| Weighted::new(p, 1.0, self.tol))
                .collect::<OgeomResult<Vec<_>>>()?,
            rows,
            columns,
        )?;
        Ok(ogeom_geom::BSplineSurface::rational(
            KnotVector::new(knots(m, &tu), 3)?,
            KnotVector::new(knots(n, &tv), 3)?,
            grid,
        )?
        .into())
    }

    fn nurbs_surface(&mut self, de: i64, entity: &Entity) -> OgeomResult<SurfaceGeometry> {
        let k1 = entity.count(0);
        let k2 = entity.count(1);
        let m1 = entity.count(2);
        let m2 = entity.count(3);
        if m1 == 0 || m2 == 0 {
            ogeom_bail!(Construction, "D{de}: a B-spline surface of degree zero");
        }
        let (nu, nv) = (k1 + 1, k2 + 1);
        if nu
            .checked_mul(nv)
            .is_none_or(|cells| cells > entity.params.len())
        {
            ogeom_bail!(
                Construction,
                "D{de}: a {nu} by {nv} control grid in {} parameters",
                entity.params.len()
            );
        }
        let (nku, nkv) = (nu + m1 + 1, nv + m2 + 1);
        let base = 9;
        let u_knots: Vec<f64> = (0..nku).map(|i| entity.at(base + i).real()).collect();
        let v_knots: Vec<f64> = (0..nkv).map(|i| entity.at(base + nku + i).real()).collect();
        let w_base = base + nku + nkv;
        let p_base = w_base + nu * nv;
        let scale = self.report.scale_mm;
        // The file lists control points with the first (u) index varying
        // fastest; the grid stores row-major with u as the slow index, so
        // the read reorders.
        let raw = |u: usize, v: usize| -> OgeomResult<Weighted<Point>> {
            let i = v * nu + u;
            let w = entity.at(w_base + i).real();
            let p = Point::new(
                entity.at(p_base + 3 * i).real() * scale,
                entity.at(p_base + 3 * i + 1).real() * scale,
                entity.at(p_base + 3 * i + 2).real() * scale,
            );
            Weighted::new(p, w, self.tol)
        };
        let mut weighted = Vec::with_capacity(nu * nv);
        for u in 0..nu {
            for v in 0..nv {
                weighted.push(raw(u, v)?);
            }
        }
        let grid = ControlGrid::new(weighted, nu, nv)?;
        Ok(ogeom_geom::BSplineSurface::rational(
            KnotVector::new(u_knots, m1)?,
            KnotVector::new(v_knots, m2)?,
            grid,
        )?
        .into())
    }

    /// A point entity (116) or bare coordinate triple carrier.
    fn location_entity(&mut self, de: i64) -> OgeomResult<Point> {
        let e = self.entity(de)?;
        if e.kind != 116 {
            ogeom_bail!(
                Construction,
                "D{de}: expected a point entity, found type {}",
                e.kind
            );
        }
        Ok(self.point3(e, 0))
    }

    /// A direction entity (123) as a unit vector.
    /// The reference direction a parameterized analytic surface names at
    /// `field`, where it names one: where its angle or `u` starts.
    fn reference_direction(
        &mut self,
        entity: &Entity,
        field: usize,
    ) -> OgeomResult<Option<Direction>> {
        let de = entity.at(field).int();
        if de == 0 || !self.file.entities.contains_key(&de) {
            return Ok(None);
        }
        Ok(Some(self.direction_entity(de)?))
    }

    /// A frame about `axis` at `origin`, its `x` the surface's reference
    /// direction where it names one (squared off the axis), else any.
    fn framed(
        &mut self,
        origin: Point,
        axis: Direction,
        entity: &Entity,
        field: usize,
    ) -> OgeomResult<Frame> {
        if let Some(reference) = self.reference_direction(entity, field)? {
            let r = reference.vector();
            let square = r - axis.vector() * r.dot(axis.vector());
            if let Ok(x) = Direction::new(square, self.tol) {
                return Frame::new(origin, axis, x, self.tol);
            }
        }
        frame_about(origin, axis, self.tol)
    }

    fn direction_entity(&mut self, de: i64) -> OgeomResult<Direction> {
        let e = self.entity(de)?;
        if e.kind != 123 {
            ogeom_bail!(
                Construction,
                "D{de}: expected a direction entity, found type {}",
                e.kind
            );
        }
        Direction::from_coords(e.at(0).real(), e.at(1).real(), e.at(2).real(), self.tol)
    }
}

/// How far a range end of a B-spline curve may stand past its knots and
/// still be read as their end, in units of the confusion distance: how far
/// the curve's end moves for it, at most 1e-4 mm (a tenth of a micron) in
/// millimetres. A writer
/// that rescales its knots, or writes the range at fewer digits than the
/// knots, leaves its range ends a few units in the last place past the
/// knots, or one unit in its own last digit; read at the knots' end, the
/// curve's end moves by that overrun times the curve's speed there.
const RANGE_OVERRUN_REACH: f64 = 1e3;

/// A spline's file range `(V0, V1)` held to its knots: an end past them is
/// taken to their end where the curve, continued past it as its end span's
/// polynomial, moves by no more than [`RANGE_OVERRUN_REACH`] times the
/// confusion over the overrun. Returns the range held and that bound on
/// the move, zero where neither end overruns.
///
/// The move is bounded, not sampled. With the end span in Bézier form,
/// weighted points `A_i = w_i P_i`, end point `E` and width `h`, an overrun
/// `d` is `e = d / h` of the span. `D = A - w E` vanishes at the end, its
/// derivative's controls are `p (w_(i+1) (P_(i+1) - E) - w_i (P_i - E))`,
/// and a degree `q` Bernstein sum continued `e` past its span is at most
/// its largest control times `(1 + 2 e)^q`. So `|D| <= e p max|dD|
/// (1 + 2 e)^(p - 1)`, the weight is at least the end's less the same bound
/// on its own differences, and the curve moves by at most their quotient.
fn range_on_knots(
    de: i64,
    curve: &BSplineCurve,
    (lo, hi): (f64, f64),
    tol: Tolerances,
) -> OgeomResult<((f64, f64), f64)> {
    let (a, b) = ogeom_geom::Curve3d::domain(curve);
    let mut reach = 0.0_f64;
    if lo < a {
        reach = reach.max(overrun_move(curve, false, a - lo, tol)?);
    }
    if hi > b {
        reach = reach.max(overrun_move(curve, true, hi - b, tol)?);
    }
    let held = (lo.max(a), hi.min(b));
    let allowed = RANGE_OVERRUN_REACH * tol.confusion();
    if reach.is_nan() || reach > allowed || held.0 >= held.1 {
        ogeom_bail!(
            Construction,
            "D{de}: the curve's range [{lo}, {hi}] runs past its knots' [{a}, {b}], \
             which would move its end by up to {reach:.3e}, past the {allowed:.3e} a \
             range end may round by"
        );
    }
    Ok((held, reach))
}

/// How far `curve`'s end span, continued `by` past the end of the knots
/// (`at_end`) or before their start, moves from the curve's end: the bound
/// [`range_on_knots`] states.
fn overrun_move(curve: &BSplineCurve, at_end: bool, by: f64, tol: Tolerances) -> OgeomResult<f64> {
    let knots = curve.knots();
    let (a, b) = knots.domain();
    let mut inner = knots
        .distinct()
        .into_iter()
        .map(|(k, _)| k)
        .filter(|k| *k > a && *k < b);
    let span = if at_end {
        (inner.next_back().unwrap_or(a), b)
    } else {
        (a, inner.next().unwrap_or(b))
    };
    let (_, mut bezier) = ogeom_math::bspline::restrict(knots, curve.control_points(), span, tol)?;
    if !at_end {
        bezier.reverse();
    }
    let p = bezier.len() - 1;
    let end = bezier[p];
    let e = by / (span.1 - span.0);
    let off = |q: &Weighted<Point>| (q.point() - end.point()) * q.weight;
    let (mut moved, mut weighed) = (0.0_f64, 0.0_f64);
    for pair in bezier.windows(2) {
        moved = moved.max((off(&pair[1]) - off(&pair[0])).magnitude());
        weighed = weighed.max((pair[1].weight - pair[0].weight).abs());
    }
    #[allow(clippy::cast_precision_loss, reason = "degrees")]
    let growth = e * p as f64 * (1.0 + 2.0 * e).powf(p as f64 - 1.0);
    let weight = end.weight - growth * weighed;
    Ok(if weight > 0.0 {
        growth * moved / weight
    } else {
        f64::INFINITY
    })
}

fn trimmed_to(curve: Curve, range: (f64, f64), tol: Tolerances) -> OgeomResult<Curve> {
    let (lo, hi) = curve.domain();
    if (range.0 - lo).abs() < tol.parametric() && (range.1 - hi).abs() < tol.parametric() {
        return Ok(curve);
    }
    Ok(Curve::from(TrimmedCurve::new(
        curve, range.0, range.1, tol,
    )?))
}
