//! Manifold solid B-rep objects: shells, faces, loops, edges and vertices.

use super::*;

use crate::inversion::parameter_on;

impl<'a> Reader<'a> {
    /// A [manifold solid](Self::manifold_solid) standing as a body of its
    /// own. Its faces already have the colours they show; the body keeps
    /// its own colour beside them, which a boolean's operand does not.
    pub(super) fn coloured_solid(&mut self, de: i64, forced: Option<Colour>) -> OgeomResult<Shape> {
        let solid = self.manifold_solid(de, forced)?;
        if let Some(colour) = self.shown_colour(de, forced) {
            self.colours.insert(solid.node(), colour);
        }
        Ok(solid)
    }

    /// A manifold solid B-rep object: shell of faces of loops of edges.
    pub(super) fn manifold_solid(&mut self, de: i64, forced: Option<Colour>) -> OgeomResult<Shape> {
        let entity = self.entity(de)?;
        // Each shell comes with a flag saying whether it faces as its faces
        // do; a void's shell faces out of the cavity and is used the other
        // way round, so every face of the solid faces away from the material.
        // An absent flag agrees.
        let agrees = |flag: &crate::iges::parse::Value| {
            matches!(flag, crate::iges::parse::Value::Default) || flag.int() != 0
        };
        let used = |shell: Shape, agrees: bool| if agrees { shell } else { shell.reversed() };
        // The solid's colour reaches its faces as its hierarchy says;
        // where it does not, it still shows on the faces that have no
        // colour of their own.
        let (shown, below) = self.colours_at(de, forced)?;
        let shell = used(
            self.shell(entity.at(0).int(), below, shown)?,
            agrees(entity.at(1)),
        );
        let n_voids = entity.count(2);
        let mut shells = vec![shell];
        for i in 0..n_voids {
            let void = self.shell(entity.at(3 + 2 * i).int(), below, shown)?;
            shells.push(used(void, agrees(entity.at(4 + 2 * i))));
        }
        let solid = make_solid(&mut self.model, &shells)?.shape;
        // A fitted trim widens its edge to the offset it measured; the
        // edge's vertices come along, and the solid keeps the containment
        // rule the checker holds it to.
        ogeom_algo::restore_containment(&mut self.model, &solid)?;
        Ok(solid)
    }

    fn shell(
        &mut self,
        de: i64,
        forced: Option<Colour>,
        fallback: Option<Colour>,
    ) -> OgeomResult<Shape> {
        self.nested(|reader| reader.shell_at(de, forced, fallback))
    }

    fn shell_at(
        &mut self,
        de: i64,
        forced: Option<Colour>,
        fallback: Option<Colour>,
    ) -> OgeomResult<Shape> {
        let entity = self.entity(de)?;
        if entity.kind != 514 {
            ogeom_bail!(
                Construction,
                "D{de}: expected a shell, found type {}",
                entity.kind
            );
        }
        let (shown, below) = self.colours_at(de, forced)?;
        let fallback = shown.or(fallback);
        let n = entity.count(0);
        let face_des: Vec<i64> = (0..n).map(|i| entity.at(1 + 2 * i).int()).collect();
        self.cut_at_poles(&face_des);
        self.prepare_images(&face_des);
        let mut faces = Vec::with_capacity(n);
        for i in 0..n {
            let face_de = entity.at(1 + 2 * i).int();
            let same_sense = entity.at(2 + 2 * i).int() != 0;
            let face = self.brep_face(face_de)?;
            self.record_face(face_de, &face, below, fallback);
            faces.push(if same_sense { face } else { face.reversed() });
        }
        self.images.clear();
        Ok(ogeom_algo::make_shell(&mut self.model, &faces)?.shape)
    }

    fn brep_face(&mut self, de: i64) -> OgeomResult<Shape> {
        let entity = self.entity(de)?;
        if entity.kind != 510 {
            ogeom_bail!(
                Construction,
                "D{de}: expected a face, found type {}",
                entity.kind
            );
        }
        let surface = self.surface(entity.at(0).int())?;
        let n_loops = entity.count(1);
        // Parameter 2 is the outer-loop flag; the loop pointers follow.
        let mut wires = Vec::with_capacity(n_loops);
        for i in 0..n_loops {
            wires.push(self.loop_edges(entity.at(3 + i).int())?);
        }
        let outer = self.face_de.replace(de);
        let face = self.assemble_face(surface, wires);
        self.face_de = outer;
        face
    }

    /// A loop's (508) entries in order: for an edge, its list, its index
    /// and whether the loop walks it along its curve; `None` for a vertex.
    pub(super) fn loop_entries(&mut self, de: i64) -> OgeomResult<Vec<Option<(i64, i64, bool)>>> {
        let entity = self.entity(de)?;
        if entity.kind != 508 {
            ogeom_bail!(
                Construction,
                "D{de}: expected a loop, found type {}",
                entity.kind
            );
        }
        let n = entity.count(0);
        let mut entries = Vec::with_capacity(n);
        let mut i = 1;
        for _ in 0..n {
            let is_vertex = entity.at(i).int() == 1;
            let list_de = entity.at(i + 1).int();
            let index = entity.at(i + 2).int();
            let orientation = entity.at(i + 3).int();
            let k = entity.count(i + 4);
            i += 5 + 2 * k;
            entries.push((!is_vertex).then_some((list_de, index, orientation != 0)));
        }
        Ok(entries)
    }

    fn loop_edges(&mut self, de: i64) -> OgeomResult<Vec<Shape>> {
        let mut edges = Vec::new();
        for entry in self.loop_entries(de)? {
            let Some((list_de, index, along)) = entry else {
                // A vertex entry marks a degenerate use; the face builder
                // rebuilds chart degeneracies from the surface itself.
                self.report.warnings.push(format!(
                    "D{de}: a loop lists a vertex entry, which this reader skips"
                ));
                continue;
            };
            let pieces = match self.pieces.get(&(list_de, index)) {
                Some(pieces) => pieces.clone(),
                None => vec![self.list_edge(list_de, index)?.0],
            };
            if along {
                edges.extend(pieces);
            } else {
                edges.extend(pieces.into_iter().rev().map(|p| p.reversed()));
            }
        }
        Ok(edges)
    }

    /// Cut every edge of these faces (510) whose curve runs through a pole
    /// of a face it bounds (a sphere's pole, a cone's apex, a patch's
    /// collapsed side) at that pole, before any face is built: no single
    /// image of such a curve follows it through the chart, and each piece
    /// has one. The cut is made on the shared edge, so every face it bounds
    /// walks the same pieces. Best-effort: anything unreadable here is left
    /// whole for the face to report.
    fn cut_at_poles(&mut self, face_des: &[i64]) {
        let mut crossings: BTreeMap<(i64, i64), Vec<crate::pcurves::Crossing>> = BTreeMap::new();
        for &face_de in face_des {
            let Ok(entity) = self.entity(face_de) else {
                continue;
            };
            if entity.kind != 510 {
                continue;
            }
            let loops: Vec<i64> = (0..entity.count(1))
                .map(|i| entity.at(3 + i).int())
                .collect();
            let Ok(surface) = self.surface(entity.at(0).int()) else {
                continue;
            };
            let poles = crate::pcurves::chart_poles(&surface, self.tol);
            if poles.is_empty() {
                continue;
            }
            for loop_de in loops {
                let Ok(entries) = self.loop_entries(loop_de) else {
                    continue;
                };
                for (list_de, index, _) in entries.into_iter().flatten() {
                    let key = (list_de, index);
                    let Ok((_, curve, range)) = self.list_edge(list_de, index) else {
                        continue;
                    };
                    let found = crate::pcurves::pole_crossings(&curve, range, &poles, self.tol);
                    let entry = crossings.entry(key).or_default();
                    for crossing in found {
                        if entry.iter().all(|(t, ..)| (t - crossing.0).abs() > 1e-9) {
                            entry.push(crossing);
                        }
                    }
                }
            }
        }
        for (key, mut at) in crossings {
            if at.is_empty() || self.pieces.contains_key(&key) {
                continue;
            }
            at.sort_by(|x, y| x.0.total_cmp(&y.0));
            let Some((edge, curve, range)) = self.edges.get(&key).cloned() else {
                continue;
            };
            if let Ok(cut) = crate::pcurves::split_at_poles(
                &mut self.model,
                &edge,
                &curve,
                range,
                &at,
                &mut self.pole_vertices,
                self.tol,
            ) {
                self.pieces
                    .insert(key, cut.into_iter().map(|(piece, _)| piece).collect());
            }
        }
    }

    /// Edge `index` (1-based) of an edge list (504), built once and shared.
    fn list_edge(&mut self, list_de: i64, index: i64) -> OgeomResult<BuiltEdge> {
        let key = (list_de, index);
        if let Some(found) = self.edges.get(&key) {
            return Ok(found.clone());
        }
        let (curve, range, start, end) = self.edge_on_file(list_de, index)?;
        let vs = self.list_vertex(start.0, start.1)?;
        let ve = self.list_vertex(end.0, end.1)?;
        // IGES states no tolerances, so a vertex is built at the confusion
        // tolerance and a curve end that misses it by rounding (a writer's
        // last digit, a few tenths of a nanometre) would refuse the whole
        // solid. As the STEP reader does, the vertex's tolerance grows to
        // state the miss, up to the millimetre past which a boundary is not
        // this curve's at all; beyond that the edge still refuses by name.
        let cap = self.tol.confusion() * 1e7;
        for (vertex, t) in [(&vs, range.0), (&ve, range.1)] {
            let (Ok(end), Some(stated)) = (
                curve.point_at(t, self.tol),
                self.model
                    .node(vertex)
                    .and_then(|n| n.data().as_vertex())
                    .map(|d| (d.point, d.tolerance)),
            ) else {
                continue;
            };
            let gap = end.distance(stated.0);
            if gap > stated.1.get() && gap <= cap {
                self.model.widen(
                    vertex,
                    ogeom_core::Tolerance::new_in(
                        gap + self.tol.confusion(),
                        self.model.tolerances(),
                    )?,
                )?;
                self.vertex_misses.0 += 1;
                self.vertex_misses.1 = self.vertex_misses.1.max(gap);
            }
        }
        let edge =
            make_edge_between(&mut self.model, curve.clone(), range, &vs, &ve, self.tol)?.shape;
        let built = (edge, curve, range);
        self.edges.insert(key, built.clone());
        Ok(built)
    }

    /// Edge `index` (1-based) of an edge list (504) as the file gives it,
    /// built into nothing: its curve, its range and the vertex list
    /// entries it starts and ends at.
    #[allow(clippy::type_complexity, reason = "one edge entry's parts")]
    pub(super) fn edge_on_file(
        &mut self,
        list_de: i64,
        index: i64,
    ) -> OgeomResult<(Curve, (f64, f64), (i64, i64), (i64, i64))> {
        let entity = self.entity(list_de)?;
        if entity.kind != 504 {
            ogeom_bail!(
                Construction,
                "D{list_de}: expected an edge list, found type {}",
                entity.kind
            );
        }
        let i = index
            .checked_sub(1)
            .and_then(|i| usize::try_from(i).ok())
            .ok_or_else(|| {
                ogeom_core::ogeom_err!(Construction, "D{list_de}: edge index {index} out of range")
            })?;
        let base = 1 + 5 * i;
        let curve_de = entity.at(base).int();
        let start = (entity.at(base + 1).int(), entity.at(base + 2).int());
        let end = (entity.at(base + 3).int(), entity.at(base + 4).int());
        let (curve, mut range) = self.curve(curve_de)?;
        let ps = self.vertex_point(start.0, start.1)?;
        let pe = self.vertex_point(end.0, end.1)?;
        // Re-derive the range from the vertices on this kernel's own
        // parameterization, exactly as the STEP reader does and for the same
        // reason: the file's parameterization is its own business.
        if let (Some(a), Some(b)) = (parameter_on(&curve, ps), parameter_on(&curve, pe)) {
            let period = if curve.is_periodic() {
                let (lo, hi) = curve.domain();
                hi - lo
            } else {
                0.0
            };
            range = if ps.distance(pe) < self.tol.confusion() && period > 0.0 {
                (a, a + period)
            } else if period > 0.0 && b <= a + self.tol.parametric() {
                (a, b + period)
            } else {
                (a, b)
            };
            // A vertex a few nanometres past a bounded curve's end projects
            // past it: the range is held to the curve's own domain, and the
            // vertex widens below to cover the rest of the miss.
            if period == 0.0 {
                let (lo, hi) = curve.domain();
                range = (range.0.clamp(lo, hi), range.1.clamp(lo, hi));
            }
        }
        Ok((curve, range, start, end))
    }

    /// Where vertex `index` (1-based) of a vertex list (502) stands.
    fn vertex_point(&mut self, list_de: i64, index: i64) -> OgeomResult<Point> {
        if let Some(found) = self.vertices.get(&(list_de, index)) {
            return Ok(self.point_of(found));
        }
        let entity = self.entity(list_de)?;
        if entity.kind != 502 {
            ogeom_bail!(
                Construction,
                "D{list_de}: expected a vertex list, found type {}",
                entity.kind
            );
        }
        let i = index
            .checked_sub(1)
            .and_then(|i| usize::try_from(i).ok())
            .ok_or_else(|| {
                ogeom_core::ogeom_err!(
                    Construction,
                    "D{list_de}: vertex index {index} out of range"
                )
            })?;
        Ok(self.point3(entity, 1 + 3 * i))
    }

    /// Vertex `index` (1-based) of a vertex list (502), built once and
    /// shared; sharing is what lets a closed shell close.
    fn list_vertex(&mut self, list_de: i64, index: i64) -> OgeomResult<Shape> {
        let key = (list_de, index);
        if let Some(found) = self.vertices.get(&key) {
            return Ok(found.clone());
        }
        let point = self.vertex_point(list_de, index)?;
        let vertex = make_vertex(&mut self.model, point).shape;
        self.vertices.insert(key, vertex.clone());
        Ok(vertex)
    }

    fn point_of(&self, vertex: &Shape) -> Point {
        self.model
            .node(vertex)
            .and_then(|n| n.data().as_vertex())
            .map_or(Point::ORIGIN, |d| d.point)
    }
}
