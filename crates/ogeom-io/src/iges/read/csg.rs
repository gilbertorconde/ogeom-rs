//! Constructive solid geometry: primitives, boolean trees and assemblies.

use super::*;

impl<'a> Reader<'a> {
    /// A constructive solid entity's solids: one for a primitive, a boolean
    /// tree or an instance, one per item for an assembly.
    pub(super) fn csg_solids(
        &mut self,
        de: i64,
        forced: Option<Colour>,
    ) -> OgeomResult<Vec<Shape>> {
        let entity = self.entity(de)?;
        if entity.kind != 184 {
            return Ok(vec![self.csg(de, forced)?]);
        }
        // Solid assembly: items, then a placement matrix for each.
        let n = entity.count(0);
        let (_, below) = self.colours_at(de, forced)?;
        let mut out = Vec::with_capacity(n);
        for i in 0..n {
            let item = entity.at(1 + i).int();
            let matrix = entity.at(1 + n + i).int();
            let mut solid = self.csg(item, below)?;
            if matrix != 0 {
                let placement = {
                    let holder = Entity {
                        kind: 0,
                        form: 0,
                        transform: matrix,
                        colour: 0,
                        level: 0,
                        status: 0,
                        label: String::new(),
                        params: Vec::new(),
                    };
                    self.placement(&holder)?
                };
                let location = ogeom_topo::Location::of(self.model.add_datum(placement));
                solid = solid.moved(&location);
            }
            out.push(solid);
        }
        Ok(out)
    }

    /// One constructive solid: a primitive (150 to 168), a boolean tree (180),
    /// a solid instance (430) or a manifold solid (186), under the entity's
    /// own placement. A primitive shows its colour, whatever its hierarchy
    /// flag, which only governs what lies below; a tree or an instance only
    /// forces it on its operands (see [`Reader::colours_at`]).
    #[allow(clippy::too_many_lines, reason = "one case per primitive")]
    fn csg(&mut self, de: i64, forced: Option<Colour>) -> OgeomResult<Shape> {
        let entity = self.entity(de)?;
        let (colour, below) = match entity.kind {
            186 => (None, None),
            180 | 430 => self.colours_at(de, forced)?,
            _ => (self.shown_colour(de, forced), None),
        };
        let s = self.report.scale_mm;
        let tol = self.tol;
        let r = |i: usize| entity.at(i).real();
        let length = |i: usize| entity.at(i).real() * s;
        let point = |i: usize| Point::new(r(i) * s, r(i + 1) * s, r(i + 2) * s);
        // An axis the file leaves at its default is the default axis.
        let direction = |i: usize, default: Vector| -> OgeomResult<Direction> {
            let v = Vector::new(r(i), r(i + 1), r(i + 2));
            Direction::new(if v.magnitude() > 0.0 { v } else { default }, tol)
        };
        let shape = match entity.kind {
            150 => {
                let frame = Frame::new(
                    point(3),
                    direction(9, Vector::Z)?,
                    direction(6, Vector::X)?,
                    tol,
                )?;
                ogeom_algo::make_box(
                    &mut self.model,
                    frame,
                    (length(0), length(1), length(2)),
                    tol,
                )?
                .shape
            }
            152 => {
                // The file's wedge narrows along its local y, to `LTX` along
                // x at y = LY; this vocabulary's narrows along its z. Its
                // frame is the file's turned: z along the file's y, x along
                // the file's z, so its y runs along the file's x.
                let x_file = direction(7, Vector::X)?;
                let z_file = direction(10, Vector::Z)?;
                let y_file = Direction::new(z_file.vector().cross(x_file.vector()), tol)?;
                let frame = Frame::new(point(4), y_file, z_file, tol)?;
                ogeom_algo::make_wedge(
                    &mut self.model,
                    frame,
                    (length(2), length(0), length(1)),
                    (length(2), length(3)),
                    tol,
                )?
                .shape
            }
            154 => {
                let frame = frame_about(point(2), direction(5, Vector::Z)?, tol)?;
                ogeom_algo::make_cylinder(&mut self.model, frame, length(1), length(0), tol)?.shape
            }
            156 => {
                let frame = frame_about(point(3), direction(6, Vector::Z)?, tol)?;
                ogeom_algo::make_cone(&mut self.model, frame, length(1), length(2), length(0), tol)?
                    .shape
            }
            158 => {
                let frame = frame_about(point(1), Direction::Z, tol)?;
                ogeom_algo::make_sphere(&mut self.model, frame, length(0), tol)?.shape
            }
            160 => {
                let frame = frame_about(point(2), direction(5, Vector::Z)?, tol)?;
                ogeom_algo::make_torus(&mut self.model, frame, length(0), length(1), tol)?.shape
            }
            162 => {
                // A planar profile turned about an axis by a fraction of a
                // full turn; an open profile (form 1) closed to the axis.
                let axis = ogeom_math::Axis::new(point(2), direction(5, Vector::Z)?);
                let fraction = match r(1) {
                    f if f > 0.0 => f.min(1.0),
                    _ => 1.0,
                };
                let face = self.profile_face(de, entity.at(0).int(), Some(axis))?;
                ogeom_algo::make_revolution(
                    &mut self.model,
                    &face,
                    axis,
                    core::f64::consts::TAU * fraction,
                    tol,
                )?
                .shape
            }
            164 => {
                let face = self.profile_face(de, entity.at(0).int(), None)?;
                let along = direction(2, Vector::Z)?.vector() * length(1);
                ogeom_algo::make_prism(&mut self.model, &face, along, tol)?.shape
            }
            168 => {
                // A ball of unit radius, stretched along the local axes.
                let x = direction(6, Vector::X)?.vector();
                let z = direction(9, Vector::Z)?.vector();
                let y = z.cross(x);
                let (a, b, c) = (length(0), length(1), length(2));
                let linear = Matrix3::new([
                    [x.x * a, y.x * b, z.x * c],
                    [x.y * a, y.y * b, z.y * c],
                    [x.z * a, y.z * b, z.z * c],
                ]);
                let ball = ogeom_algo::make_sphere(&mut self.model, Frame::WORLD, 1.0, tol)?.shape;
                let stretch = ogeom_math::GeneralTransform::new(linear, point(3).to_vector());
                ogeom_algo::general_transformed_shape(&mut self.model, &ball, &stretch, tol)?.shape
            }
            180 => {
                // Post-order: operands pushed, each operation code (1 union,
                // 2 intersection, 3 difference) combining the last two.
                let n = entity.count(0);
                let mut stack: Vec<Shape> = Vec::new();
                for i in 0..n {
                    let item = entity.at(1 + i).int();
                    if item < 0 {
                        stack.push(self.nested(|reader| reader.csg(-item, below))?);
                        continue;
                    }
                    let (Some(b), Some(a)) = (stack.pop(), stack.pop()) else {
                        ogeom_bail!(
                            Construction,
                            "D{de}: a boolean tree's operation has too few operands"
                        );
                    };
                    let result = match item {
                        1..=3 => tree_boolean(&mut self.model, de, item, &a, &b, tol)?,
                        code => ogeom_bail!(
                            Construction,
                            "D{de}: boolean operation code {code} names no operation"
                        ),
                    };
                    if !self.colours.is_empty() {
                        for operand in [&a, &b] {
                            let faces = ogeom_topo::explore(
                                &self.model,
                                operand,
                                ogeom_topo::Filter::OfType(ogeom_topo::ShapeType::Face),
                            )?;
                            let body = self.colours.get(&operand.node()).copied();
                            self.trace_colours(&faces, &result.history, body, Some(de));
                        }
                    }
                    stack.push(result.shape);
                }
                let [solid] = stack.as_slice() else {
                    ogeom_bail!(
                        Construction,
                        "D{de}: a boolean tree leaves {} results",
                        stack.len()
                    );
                };
                solid.clone()
            }
            430 => self.nested(|reader| reader.csg(entity.at(0).int(), below))?,
            186 => self.manifold_solid(de, forced)?,
            kind => ogeom_bail!(
                Construction,
                "D{de}: type {kind} is not a constructive solid"
            ),
        };
        if !matches!(entity.kind, 180 | 186 | 430)
            && let Some(colour) = colour
        {
            self.colours.insert(shape.node(), colour);
        }
        let placement = self.placement(entity)?;
        if placement == Transform::IDENTITY {
            return Ok(shape);
        }
        let location = ogeom_topo::Location::of(self.model.add_datum(placement));
        Ok(shape.moved(&location))
    }

    /// A planar face bounded by a closed curve entity, or, where the curve
    /// is open and an axis is given, by the curve closed to the axis.
    fn profile_face(
        &mut self,
        de: i64,
        curve: i64,
        axis: Option<ogeom_math::Axis>,
    ) -> OgeomResult<Shape> {
        let mut segments = self.curve_segments(curve)?;
        let start = segments[0].0.point_at(segments[0].1.0, self.tol)?;
        let last = &segments[segments.len() - 1];
        let end = last.0.point_at(last.1.1, self.tol)?;
        if start.distance(end) > self.tol.confusion() * 100.0 {
            let Some(axis) = axis else {
                ogeom_bail!(Construction, "D{de}: an extruded profile does not close");
            };
            let foot = |p: Point| {
                let o = axis.location;
                let d = axis.direction.vector();
                o + d * (p - o).dot(d)
            };
            let (end_foot, start_foot) = (foot(end), foot(start));
            for (a, b) in [(end, end_foot), (end_foot, start_foot), (start_foot, start)] {
                if a.distance(b) > self.tol.confusion() * 100.0 {
                    let line: Curve = LineCurve::segment(a, b, self.tol)?.into();
                    let domain = line.domain();
                    segments.push((line, domain));
                }
            }
        }
        let edges = self.wire_edges(de, segments)?;
        let wire = ogeom_algo::make_wire(&mut self.model, &edges, self.tol)?.shape;
        let Some(plane) = ogeom_algo::find_plane(&self.model, &wire, self.tol)? else {
            ogeom_bail!(Construction, "D{de}: a solid's profile is not planar");
        };
        let surface: SurfaceGeometry = PlaneSurface::over(
            plane,
            (-SURFACE_EXTENT, SURFACE_EXTENT),
            (-SURFACE_EXTENT, SURFACE_EXTENT),
        )?
        .into();
        Ok(ogeom_algo::make_face_with_pcurves(&mut self.model, surface, &[edges], self.tol)?.shape)
    }
}

/// An IGES boolean tree's operation applied to its two operands: code 1 is
/// the union, 2 the intersection, 3 the difference.
#[cfg(feature = "iges-csg")]
fn tree_boolean(
    model: &mut Model,
    de: i64,
    code: i64,
    a: &Shape,
    b: &Shape,
    tol: Tolerances,
) -> OgeomResult<ogeom_algo::Built> {
    match code {
        1 => ogeom_bool::fuse(model, a, b, tol),
        2 => ogeom_bool::common(model, a, b, tol),
        3 => ogeom_bool::cut(model, a, b, tol),
        code => ogeom_bail!(
            Construction,
            "D{de}: boolean operation code {code} names no operation"
        ),
    }
}

/// Without the booleans a tree cannot be evaluated, so its operations are
/// refused; the import reports the tree as a solid that failed to build.
#[cfg(not(feature = "iges-csg"))]
fn tree_boolean(
    _model: &mut Model,
    de: i64,
    code: i64,
    _a: &Shape,
    _b: &Shape,
    _tol: Tolerances,
) -> OgeomResult<ogeom_algo::Built> {
    ogeom_bail!(
        Construction,
        "D{de}: boolean operation {code} needs the `iges-csg` feature of ogeom-io"
    )
}
