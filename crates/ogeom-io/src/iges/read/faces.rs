//! Trimmed and bounded surfaces as faces: wires, trims, poles and edge images.

use super::*;

impl<'a> Reader<'a> {
    /// A trimmed (144) or bounded (143) surface as a face.
    pub(super) fn face(&mut self, de: i64) -> OgeomResult<Shape> {
        let entity = self.entity(de)?;
        let (surface_de, boundaries): (i64, Vec<i64>) = match entity.kind {
            144 => {
                let s = entity.at(0).int();
                let outer_given = entity.at(1).int() == 1;
                let n_inner = entity.count(2);
                let mut bs = Vec::new();
                if outer_given && entity.at(3).int() != 0 {
                    bs.push(entity.at(3).int());
                }
                for i in 0..n_inner {
                    bs.push(entity.at(4 + i).int());
                }
                (s, bs)
            }
            143 => {
                let s = entity.at(1).int();
                let n = entity.count(2);
                (s, (0..n).map(|i| entity.at(3 + i).int()).collect())
            }
            kind => ogeom_bail!(Construction, "D{de}: type {kind} is not a trimmed surface"),
        };
        let surface = self.trimmed_basis(entity, surface_de)?;
        if boundaries.is_empty() {
            // The surface's own natural boundary: a closed or bounded
            // surface can stand alone as a face.
            return Ok(ogeom_algo::make_natural_face(&mut self.model, surface)?.shape);
        }
        let mut wires = Vec::new();
        for boundary in boundaries {
            let segments = self.boundary_segments(boundary)?;
            let motion = self.parent_motion(entity, boundary)?;
            let segments = moved_segments(segments, &motion, self.tol)?;
            let segments = self.cut_at_trim_poles(segments);
            let edges = self.wire_edges(de, segments)?;
            self.cover_trim_poles(&edges)?;
            wires.push(edges);
        }
        self.assemble_face(surface, wires)
    }

    /// A bounded plane (108, form 1) as a face: the plane within its closed
    /// bounding curve, which the plane's matrix carries as it does the
    /// plane.
    fn bounded_plane(&mut self, de: i64) -> OgeomResult<Shape> {
        let entity = self.entity(de)?;
        let surface = self.surface(de)?;
        let boundary = entity.at(4).int();
        let segments = self.curve_segments(boundary)?;
        let motion = self.parent_motion(entity, boundary)?;
        let segments = moved_segments(segments, &motion, self.tol)?;
        let edges = self.wire_edges(de, segments)?;
        self.assemble_face(surface, vec![edges])
    }

    /// The surface a trimmed (144) or bounded (143) surface bounds, carried
    /// by the trimmed surface's matrix as its boundaries are.
    pub(super) fn trimmed_basis(
        &mut self,
        trimmed: &Entity,
        de: i64,
    ) -> OgeomResult<SurfaceGeometry> {
        let surface = self.surface(de)?;
        let motion = self.parent_motion(trimmed, de)?;
        if motion == Transform::IDENTITY {
            Ok(surface)
        } else {
            Ok(surface.transformed(&motion, self.tol)?)
        }
    }

    /// An untrimmed surface as a face: the whole of the surface its own
    /// bounds enclose. An offset surface stands alone only over a base
    /// that does.
    pub(super) fn untrimmed_face(&mut self, de: i64) -> OgeomResult<Shape> {
        let mut entity = self.entity(de)?;
        if is_bounded_plane(entity) {
            return self.bounded_plane(de);
        }
        let mut depth = 0;
        while entity.kind == 140 {
            depth += 1;
            if depth > MOST_NESTING {
                ogeom_bail!(
                    Construction,
                    "D{de}: offset surfaces refer to one another more than {MOST_NESTING} deep"
                );
            }
            entity = self.entity(entity.at(4).int())?;
            if !UNTRIMMED_KINDS.contains(&entity.kind) {
                ogeom_bail!(
                    Construction,
                    "D{de}: an offset of a type {} surface has no bounds of its own",
                    entity.kind
                );
            }
        }
        let surface = self.surface(de)?;
        Ok(ogeom_algo::make_natural_face(&mut self.model, surface)?.shape)
    }

    /// The chart poles of the surfaces of these trimmed (144) and bounded
    /// (143) surfaces, one point per pole; anything unreadable is passed
    /// over for its face to report.
    pub(super) fn poles_of_trims(&mut self, face_des: &[i64]) -> Vec<Point> {
        let mut out: Vec<Point> = Vec::new();
        for &de in face_des {
            let (trimmed, surface_de) = match self.entity(de) {
                Ok(e) if e.kind == 144 => (e, e.at(0).int()),
                Ok(e) if e.kind == 143 => (e, e.at(1).int()),
                _ => continue,
            };
            let Ok(surface) = self.trimmed_basis(trimmed, surface_de) else {
                continue;
            };
            for pole in crate::pcurves::chart_poles(&surface, self.tol) {
                if out.iter().all(|p| p.distance(pole) > self.tol.confusion()) {
                    out.push(pole);
                }
            }
        }
        out
    }

    /// Boundary segments cut where they run through a pole in
    /// `trim_poles`, each piece over its own window of the curve.
    ///
    /// No single image of a curve through a pole follows it through the
    /// chart: at the pole it leaves along another column than the one it
    /// arrived on. Trimmed surfaces share no edges, so the cut is made on
    /// every face's segments alike, a face whose surface has no pole there
    /// included: the neighbour across a sphere's meridian rim then has the
    /// same pieces, and the faces sew piece to piece.
    fn cut_at_trim_poles(&self, segments: Vec<(Curve, (f64, f64))>) -> Vec<(Curve, (f64, f64))> {
        if self.trim_poles.is_empty() {
            return segments;
        }
        let mut out = Vec::with_capacity(segments.len());
        for (curve, range) in segments {
            let crossings =
                crate::pcurves::pole_crossings(&curve, range, &self.trim_poles, self.tol);
            let mut from = range.0;
            for (t, ..) in crossings {
                out.push((curve.clone(), (from, t)));
                from = t;
            }
            out.push((curve, (from, range.1)));
        }
        out
    }

    /// Widen each vertex of `edges` that stands near a pole in
    /// `trim_poles`, off it by more than the confusion distance, to reach
    /// the pole: the vertex a cut put on the curve is the pole's.
    fn cover_trim_poles(&mut self, edges: &[Shape]) -> OgeomResult<()> {
        let reach = self.tol.confusion() * 100.0;
        for edge in edges {
            let Some((first, last)) = ogeom_algo::edge_vertices(&self.model, edge)? else {
                continue;
            };
            for vertex in [first, last] {
                let Some(at) = self
                    .model
                    .node(&vertex)
                    .and_then(|n| n.data().as_vertex())
                    .map(|d| d.point)
                else {
                    continue;
                };
                let off = self
                    .trim_poles
                    .iter()
                    .map(|p| p.distance(at))
                    .fold(f64::INFINITY, f64::min);
                if off > self.tol.confusion() && off <= reach {
                    self.model.widen(
                        &vertex,
                        ogeom_core::Tolerance::new_in(
                            off + self.tol.confusion(),
                            self.model.tolerances(),
                        )?,
                    )?;
                }
            }
        }
        Ok(())
    }

    /// Boundary segments into a closed chain of edges, head to tail.
    ///
    /// Surface files are loose about sense (a boundary's segments arrive in
    /// order but each may run either way, the first included), so the chain
    /// is stitched by geometry: the walk starts from either end of the first
    /// segment, each later segment joins whichever of its ends sits at the
    /// chain's current head, and the last vertex is the first, which is what
    /// closes the wire. The start whose walk closes is taken. A segment
    /// whose ends are one point (a whole circle or ellipse among others)
    /// joins the head whichever way it runs, so it runs the way the file
    /// states it.
    ///
    /// A segment that walks back over the points an earlier one walked
    /// (see [`same_trace`]) is that segment's edge used the other way: the
    /// boundary crosses a closed surface's seam there, up one side and down
    /// the other, as a manifold solid's loop states it by using one edge
    /// twice. Built as one edge, it is the seam it is, and a seam reaching
    /// a pole gets its walk across the pole's row.
    pub(super) fn wire_edges(
        &mut self,
        face_de: i64,
        segments: Vec<(Curve, (f64, f64))>,
    ) -> OgeomResult<Vec<Shape>> {
        if segments.is_empty() {
            ogeom_bail!(Construction, "D{face_de}: a boundary with no curves");
        }
        let ends: Vec<(Point, Point)> = segments
            .iter()
            .map(|(c, r)| Ok((c.point_at(r.0, self.tol)?, c.point_at(r.1, self.tol)?)))
            .collect::<OgeomResult<_>>()?;
        let n = segments.len();
        let weld = self.tol.confusion() * 100.0;

        // One closed segment closes on a single vertex.
        if n == 1 {
            let (curve, range) = segments
                .into_iter()
                .next()
                .unwrap_or_else(|| unreachable!());
            let (s, e) = ends[0];
            if s.distance(e) > weld {
                ogeom_bail!(
                    Construction,
                    "D{face_de}: a one-curve boundary whose ends sit {:.2e} apart",
                    s.distance(e)
                );
            }
            let v = make_vertex(&mut self.model, s).shape;
            let edge = make_edge_between(&mut self.model, curve, range, &v, &v, self.tol)?.shape;
            return Ok(vec![edge]);
        }

        // Each segment's sense along the walk from `start` and how far the
        // walk ends from it, or the first segment that leaves a gap and how
        // wide it is.
        let walk = |start: Point| -> Result<(Vec<bool>, f64), (usize, f64)> {
            let mut at = start;
            let mut senses = Vec::with_capacity(n);
            for (i, &(s, e)) in ends.iter().enumerate() {
                let forward = s.distance(e) <= weld || at.distance(s) <= at.distance(e);
                let gap = at.distance(if forward { s } else { e });
                if gap > weld {
                    return Err((i, gap));
                }
                senses.push(forward);
                at = if forward { e } else { s };
            }
            Ok((senses, at.distance(start)))
        };
        // The walk that closes, the forward one first; failing that, a walk
        // with no gap inside it, whose last edge is welded to the head.
        let walks = [ends[0].0, ends[0].1].map(|start| (start, walk(start)));
        let chosen = walks
            .iter()
            .find(|(_, w)| matches!(w, Ok((_, gap)) if *gap <= weld))
            .or_else(|| walks.iter().find(|(_, w)| w.is_ok()));
        let (start, senses) = match chosen {
            Some((start, Ok((senses, _)))) => (*start, senses.clone()),
            _ => {
                // Report the walk that got further.
                let reached = |w: &Result<(Vec<bool>, f64), (usize, f64)>| match w {
                    Err(failure) => *failure,
                    Ok(_) => (n, 0.0),
                };
                let (a, b) = (reached(&walks[0].1), reached(&walks[1].1));
                let (i, gap) = if b.0 > a.0 { b } else { a };
                ogeom_bail!(
                    Construction,
                    "D{face_de}: boundary segment {i} starts {gap:.2e} from \
                     where the previous one ended"
                );
            }
        };

        // Where each segment starts and ends along the walk.
        let walked: Vec<(Point, Point)> = ends
            .iter()
            .zip(&senses)
            .map(|(&(s, e), &forward)| if forward { (s, e) } else { (e, s) })
            .collect();
        // The earlier segment each one walks back over, if any; each is
        // walked back over once at most. The earlier segments are found by
        // where they end, in cells two welds wide: a point within a weld of
        // another lies in its cell or in one of the 26 around it, however
        // the division rounds. Far enough out the cell numbers saturate, and
        // the points there share cells and are told apart by distance.
        let cell = |p: Point| -> [i64; 3] {
            #[allow(clippy::cast_possible_truncation)]
            [p.x, p.y, p.z].map(|c| (c / (2.0 * weld)).floor() as i64)
        };
        let mut ending: ogeom_core::FastMap<[i64; 3], Vec<usize>> = ogeom_core::FastMap::default();
        let mut back_over: Vec<Option<usize>> = vec![None; n];
        let mut retraced = vec![false; n];
        for j in 0..n {
            if walked[j].0.distance(walked[j].1) > weld {
                let [x, y, z] = cell(walked[j].0);
                let mut near: Vec<usize> = (-1..=1)
                    .flat_map(|a| {
                        (-1..=1).flat_map(move |b| {
                            (-1..=1).map(move |c| {
                                [
                                    x.saturating_add(a),
                                    y.saturating_add(b),
                                    z.saturating_add(c),
                                ]
                            })
                        })
                    })
                    .filter_map(|key| ending.get(&key))
                    .flatten()
                    .copied()
                    .collect();
                near.sort_unstable();
                back_over[j] = near.into_iter().find(|&i| {
                    !retraced[i]
                        && walked[j].0.distance(walked[i].1) <= weld
                        && walked[j].1.distance(walked[i].0) <= weld
                        && same_trace(&segments[i], &segments[j], self.tol)
                });
            }
            match back_over[j] {
                Some(i) => retraced[i] = true,
                None => ending.entry(cell(walked[j].1)).or_default().push(j),
            }
        }
        // The vertex each segment starts at, the walk's start the first's:
        // a segment walked back over starts where the one it retraces ends
        // and ends where that one starts.
        let mut class: Vec<usize> = (0..n).collect();
        fn root(class: &mut [usize], mut k: usize) -> usize {
            while class[k] != k {
                class[k] = class[class[k]];
                k = class[k];
            }
            k
        }
        for (j, i) in back_over.iter().enumerate() {
            if let Some(i) = *i {
                for (a, b) in [(j, (i + 1) % n), ((j + 1) % n, i)] {
                    let (a, b) = (root(&mut class, a), root(&mut class, b));
                    class[a.max(b)] = a.min(b);
                }
            }
        }
        let mut junctions: Vec<Option<Shape>> = vec![None; n];
        let mut junction = |model: &mut Model, class: &mut [usize], k: usize| -> Shape {
            let r = root(class, k % n);
            junctions[r]
                .get_or_insert_with(|| {
                    let at = if r == 0 { start } else { walked[r - 1].1 };
                    make_vertex(model, at).shape
                })
                .clone()
        };
        let mut edges: Vec<Shape> = Vec::with_capacity(n);
        for (i, ((curve, range), forward)) in segments.into_iter().zip(senses).enumerate() {
            if let Some(earlier) = back_over[i] {
                let edge = edges[earlier].reversed();
                edges.push(edge);
                continue;
            }
            let at_vertex = junction(&mut self.model, &mut class, i);
            let next_vertex = junction(&mut self.model, &mut class, i + 1);
            // The edge is built along its curve's own direction; a segment
            // running against the chain is used reversed, exactly as a
            // hand-built prism's rim edges are.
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
            edges.push(edge);
        }
        Ok(edges)
    }

    /// A face from a surface and wires of already-built edges: the exact
    /// pcurve where the pair has a closed form, the fitted one where it does
    /// not, and both sides of the chart for an edge the wire uses twice,
    /// which is what a seam is.
    pub(super) fn assemble_face(
        &mut self,
        surface: SurfaceGeometry,
        wires: Vec<Vec<Shape>>,
    ) -> OgeomResult<Shape> {
        let surface_id = self.model.geometry_mut().add_surface(surface.clone());
        let mut wire_shapes = Vec::with_capacity(wires.len());
        for edges in &wires {
            self.chart_wire(edges, &surface, surface_id)?;
            wire_shapes.push(ogeom_algo::make_wire(&mut self.model, edges, self.tol)?.shape);
        }
        // Every image on one branch, then a boundary meeting a pole from two
        // sides of the chart closed across the pole row.
        ogeom_algo::chain_wire_branches(&mut self.model, surface_id, &wire_shapes, self.tol)?;
        for wire in &mut wire_shapes {
            let edges = self.model.ordered_children_of(wire)?;
            let closed =
                ogeom_algo::closed_at_poles(&mut self.model, surface_id, &edges, self.tol)?;
            if closed.len() != edges.len() {
                *wire = ogeom_algo::make_wire(&mut self.model, &closed, self.tol)?.shape;
            }
        }
        Ok(ogeom_algo::make_face_on(&mut self.model, surface_id, &wire_shapes, self.tol)?.shape)
    }

    /// One wire's pcurves, chained around the face's chart.
    ///
    /// Each edge's image is computed on its own (the exact projection where
    /// the pair has a closed form, the fitted one where it does not), and a
    /// periodic chart then has a branch to choose. Read one edge at a time
    /// the choice is arbitrary, and the wire comes apart: a bore's wall
    /// arrives with one rim written over `[−π, π]` and the other over
    /// `[−π/2, 3π/2]`, both the right circle and neither meeting the seam
    /// the wire closes on. So each image after the first is shifted by whole
    /// periods until its start meets where the last one ended, which is the
    /// rule `make_face_with_pcurves` follows for shapes this kernel builds
    /// itself.
    ///
    /// A seam falls out of the same walk. The wire uses it twice, up one
    /// column of the chart and down the other, and those columns *are* one
    /// image a period apart, so the chaining produces both, and the use
    /// that runs forward is the forward side.
    fn chart_wire(
        &mut self,
        edges: &[Shape],
        surface: &SurfaceGeometry,
        surface_id: ogeom_topo::SurfaceId,
    ) -> OgeomResult<()> {
        use ogeom_geom::Curve2d as _;
        let mut counts: FastMap<ogeom_topo::TShapeId, usize> = FastMap::default();
        for edge in edges {
            *counts.entry(edge.node()).or_default() += 1;
        }
        // One image per edge, however many times the wire walks it.
        let mut images: FastMap<ogeom_topo::TShapeId, (ogeom_geom::PlanarCurve, (f64, f64))> =
            FastMap::default();
        // The sides each walk of it left, by the direction that walk ran.
        let mut sides: FastMap<
            ogeom_topo::TShapeId,
            (
                Option<ogeom_geom::PlanarCurve>,
                Option<ogeom_geom::PlanarCurve>,
            ),
        > = FastMap::default();
        let mut order: Vec<ogeom_topo::TShapeId> = Vec::new();
        let poles = ogeom_algo::build::pole_rows(surface, self.tol);
        // Where the last image walked started and ended.
        let mut previous_from: Option<ogeom_math::Point2> = None;
        let mut previous: Option<ogeom_math::Point2> = None;
        let mut opening: Option<(ogeom_topo::TShapeId, bool, f64)> = None;
        for edge in edges {
            let (curve, range) = {
                let Some(data) = self.model.node(edge).and_then(|n| n.data().as_edge()) else {
                    continue;
                };
                let Some(ogeom_topo::EdgeRepr::Curve3d { curve, range, .. }) = data.curve3d()
                else {
                    continue;
                };
                let Some(geometry) = self.model.geometry().curve(*curve) else {
                    continue;
                };
                (geometry.clone(), *range)
            };
            if let ogeom_core::collections::hash_map::Entry::Vacant(slot) =
                images.entry(edge.node())
            {
                let Some(image) = self.image_of(edge, &curve, range, surface)? else {
                    continue;
                };
                slot.insert((image, range));
                order.push(edge.node());
            }
            let Some((image, range)) = images.get(&edge.node()).cloned() else {
                continue;
            };
            let backwards = edge.orientation() == ogeom_topo::Orientation::Reversed;
            let (start, end) = if backwards {
                (range.1, range.0)
            } else {
                (range.0, range.1)
            };
            if previous.is_none() && counts.get(&edge.node()).copied().unwrap_or(0) == 1 {
                opening = Some((edge.node(), backwards, start));
            }
            // Off a pole any column meets the walk; the one leaving it is
            // the one the face's side turns the walk toward.
            let leaving_pole = match (previous_from, previous) {
                (Some(from), Some(at)) if counts.get(&edge.node()).copied().unwrap_or(0) == 1 => {
                    poles
                        .iter()
                        .find(|&&row| {
                            (at.y - row).abs() <= self.tol.parametric()
                                && (from.y - row).abs() > self.tol.parametric()
                        })
                        .map(|&row| (at, from.y > row))
                }
                _ => None,
            };
            let mut image = match (leaving_pole, previous) {
                (Some((at, above)), _) => {
                    crate::pcurves::off_pole(&image, start, at, above, surface, self.tol)?
                }
                // The walk starts on the column of a seam the face lies
                // against, so the images chained from it stand where the
                // columns the face lies against leave them.
                (None, None) => {
                    crate::pcurves::onto_inner_column(&image, range, backwards, surface, self.tol)?
                }
                (None, _) => {
                    crate::pcurves::shifted_to_meet(&image, start, previous, surface, self.tol)?
                }
            };
            let walked = sides.entry(edge.node()).or_default();
            let first = if backwards { &walked.0 } else { &walked.1 };
            if counts.get(&edge.node()).copied().unwrap_or(0) > 1
                && let Some(first) = first
            {
                image = crate::pcurves::across_from(image, first, range, surface, self.tol)?;
            }
            previous_from = Some(image.point_at(start, self.tol)?);
            previous = Some(image.point_at(end, self.tol)?);
            if backwards {
                walked.1 = Some(image);
            } else {
                walked.0 = Some(image);
            }
        }
        // The first image, which no edge before it placed, meets the last
        // across a closing line it lies on.
        if let (Some((node, backwards, start)), Some(end)) = (opening, previous)
            && let Some(walked) = sides.get_mut(&node)
        {
            let side = if backwards {
                &mut walked.1
            } else {
                &mut walked.0
            };
            if let Some(image) = side.as_ref() {
                *side = Some(crate::pcurves::onto_closing_side(
                    image, start, end, surface, self.tol,
                )?);
            }
        }
        for node in order {
            let Some((image, range)) = images.get(&node).cloned() else {
                continue;
            };
            let Some(edge) = edges.iter().find(|e| e.node() == node) else {
                continue;
            };
            let walked = sides.remove(&node).unwrap_or((None, None));
            let seam = counts.get(&node).copied().unwrap_or(0) > 1;
            let columns = match &walked {
                (Some(forward), Some(reversed)) => {
                    let at = forward.point_at(range.0, self.tol)?;
                    let other = reversed.point_at(range.0, self.tol)?;
                    (at.distance(other) > self.tol.confusion()).then_some((forward, reversed))
                }
                _ => None,
            };
            match (seam, columns) {
                (true, Some((forward, reversed))) => {
                    ogeom_algo::attach_seam(
                        &mut self.model,
                        edge,
                        forward.clone(),
                        reversed.clone(),
                        surface_id,
                        ogeom_topo::Location::identity(),
                        range,
                    )?;
                }
                // The walk left the seam's two uses in one place: the chart
                // closes without being periodic (a skinned wall's is such a
                // chart, clamped and closed), and there is no period to
                // shift by. The other column goes a chart's width over,
                // toward the middle.
                (true, None) => {
                    let other = crate::pcurves::seam_other_side(&image, range, surface, self.tol)?;
                    ogeom_algo::attach_seam(
                        &mut self.model,
                        edge,
                        image,
                        other,
                        surface_id,
                        ogeom_topo::Location::identity(),
                        range,
                    )?;
                }
                (false, _) => {
                    let (forward, reversed) = walked;
                    let backwards = edge.orientation() == ogeom_topo::Orientation::Reversed;
                    let placed = crate::pcurves::onto_inner_column(
                        &forward.or(reversed).unwrap_or(image),
                        range,
                        backwards,
                        surface,
                        self.tol,
                    )?;
                    ogeom_algo::attach_pcurve(
                        &mut self.model,
                        edge,
                        placed,
                        surface_id,
                        ogeom_topo::Location::identity(),
                        range,
                    )?;
                }
            }
        }
        Ok(())
    }

    /// One edge's image on one surface, exact where the pair has a closed
    /// form and fitted where it does not: the same policy the STEP reader
    /// applies, through the shared machinery. Where the wire puts it on a
    /// periodic chart is [`Self::chart_wire`]'s business.
    fn image_of(
        &mut self,
        edge: &Shape,
        curve: &Curve,
        range: (f64, f64),
        surface: &SurfaceGeometry,
    ) -> OgeomResult<Option<ogeom_geom::PlanarCurve>> {
        let prepared = self.face_de.and_then(|face| {
            let key = (face, range.0.to_bits(), range.1.to_bits());
            let slot = self.images.get_mut(&key)?;
            let at = slot.iter().position(|(c, _)| c == curve)?;
            Some(slot.swap_remove(at).1)
        });
        let (found, effects) =
            prepared.unwrap_or_else(|| derive_image(curve, range, surface, self.tol));
        for effect in effects {
            match effect {
                Effect::Warn(warning) => self.report.warnings.push(warning),
                Effect::Gap(off) => self.state_gap(edge, off)?,
            }
        }
        Ok(found)
    }

    /// Derive, in parallel, the image of every edge of these faces (510)
    /// on its face's surface, for [`Self::image_of`] to take as the walk
    /// reaches it.
    ///
    /// Deriving one is a pure function of a curve, its range and a
    /// surface, and it is most of the time spent building faces. What is
    /// read to find the jobs leaves no trace: an edge not yet built is
    /// resolved from the file without building it, and the warnings and
    /// visits that reading makes are dropped, to be made again by the walk
    /// in its own order. Best-effort: what this cannot resolve, or
    /// resolves to another curve than the walk finds, the walk derives.
    pub(super) fn prepare_images(&mut self, face_des: &[i64]) {
        let warned = self.report.warnings.len();
        let visited = self.visited.clone();
        let mut surfaces: Vec<SurfaceGeometry> = Vec::new();
        let mut jobs: Vec<(i64, usize, Curve, (f64, f64))> = Vec::new();
        let mut seen: ogeom_core::FastSet<(i64, i64, i64)> = ogeom_core::FastSet::default();
        for &face_de in face_des {
            let Ok(entity) = self.entity(face_de) else {
                continue;
            };
            if entity.kind != 510 {
                continue;
            }
            let Ok(surface) = self.surface(entity.at(0).int()) else {
                continue;
            };
            surfaces.push(surface);
            let at = surfaces.len() - 1;
            for i in 0..entity.count(1) {
                let Ok(entries) = self.loop_entries(entity.at(3 + i).int()) else {
                    continue;
                };
                for (list_de, index, _) in entries.into_iter().flatten() {
                    if !seen.insert((face_de, list_de, index)) {
                        continue;
                    }
                    for (curve, range) in self.edge_geometry(list_de, index) {
                        jobs.push((face_de, at, curve, range));
                    }
                }
            }
        }
        self.report.warnings.truncate(warned);
        self.visited = visited;
        // Below a handful of edges the threads cost more than the work.
        if jobs.len() < 16 {
            return;
        }
        let tol = self.tol;
        let derived = ogeom_core::parallel::map_ordered(&jobs, |_, (_, at, curve, range)| {
            derive_image(curve, *range, &surfaces[*at], tol)
        });
        for ((face, _, curve, range), image) in jobs.into_iter().zip(derived) {
            self.images
                .entry((face, range.0.to_bits(), range.1.to_bits()))
                .or_default()
                .push((curve, image));
        }
    }

    /// The curves and ranges edge `index` of an edge list (504) is built
    /// on: its pieces' where it was cut at poles, its own where it is
    /// built, and otherwise as [`Self::list_edge`] would build it. Empty
    /// where the file cannot say.
    fn edge_geometry(&mut self, list_de: i64, index: i64) -> Vec<(Curve, (f64, f64))> {
        let key = (list_de, index);
        let built: Vec<Shape> = match (self.pieces.get(&key), self.edges.get(&key)) {
            (Some(pieces), _) => pieces.clone(),
            (None, Some((edge, ..))) => vec![edge.clone()],
            (None, None) => {
                return self
                    .edge_on_file(list_de, index)
                    .map(|(curve, range, ..)| vec![(curve, range)])
                    .unwrap_or_default();
            }
        };
        built
            .iter()
            .filter_map(|edge| {
                let data = self.model.node(edge)?.data().as_edge()?;
                let Some(ogeom_topo::EdgeRepr::Curve3d { curve, range, .. }) = data.curve3d()
                else {
                    return None;
                };
                Some((self.model.geometry().curve(*curve)?.clone(), *range))
            })
            .collect()
    }

    /// Widen `edge` and its vertices to cover a gap it was measured to
    /// stand from a face it bounds. Past the millimetre a file's slop stays
    /// under, the pcurve is a fit gone astray (a curve through a pole left
    /// whole, whose image leaps across the chart there), and an edge that
    /// wide would swallow its neighbours; it is reported instead.
    fn state_gap(&mut self, edge: &Shape, off: f64) -> OgeomResult<()> {
        if off > self.tol.confusion() * 1e7 {
            self.report.warnings.push(format!(
                "a projected pcurve fit stopped at {off:.2e}; \
                 the face's mesh may sit that far off along this edge"
            ));
        } else if off > self.tol.confusion() {
            self.model.widen(
                edge,
                ogeom_core::Tolerance::new_in(off + self.tol.confusion(), self.model.tolerances())?,
            )?;
        }
        Ok(())
    }
}

/// Whether boundary segment `b` traces the points segment `a` traces, its
/// ends being known to be `a`'s: the same curve over the same range; two
/// straight segments; two arcs of one circle or one ellipse whose middles
/// meet, an arc being fixed by its conic, its ends and one point between;
/// or a B-spline over the range its reversal (or it) has, control point by
/// control point within the confusion distance, which bounds every point
/// of the curve within it. Any other pair is not known to, and stays two
/// edges.
fn same_trace(a: &(Curve, (f64, f64)), b: &(Curve, (f64, f64)), tol: Tolerances) -> bool {
    let near = |p: Point, q: Point| p.distance(q) <= tol.confusion();
    let parallel =
        |p: Direction, q: Direction| p.vector().cross(q.vector()).magnitude() <= tol.angular();
    let middle = |(curve, (t0, t1)): &(Curve, (f64, f64))| curve.point_at(0.5 * (t0 + t1), tol);
    if a == b {
        return true;
    }
    match (&a.0, &b.0) {
        (Curve::Line(_), Curve::Line(_)) => true,
        (Curve::Circle(p), Curve::Circle(q)) => {
            let (p, q) = (p.circle(), q.circle());
            near(p.centre(), q.centre())
                && (p.radius() - q.radius()).abs() <= tol.confusion()
                && parallel(p.frame().z(), q.frame().z())
                && matches!((middle(a), middle(b)), (Ok(m), Ok(k)) if near(m, k))
        }
        (Curve::Ellipse(p), Curve::Ellipse(q)) => {
            let (p, q) = (p.ellipse(), q.ellipse());
            near(p.centre(), q.centre())
                && (p.major_radius() - q.major_radius()).abs() <= tol.confusion()
                && (p.minor_radius() - q.minor_radius()).abs() <= tol.confusion()
                && parallel(p.frame().z(), q.frame().z())
                && parallel(p.frame().x(), q.frame().x())
                && matches!((middle(a), middle(b)), (Ok(m), Ok(k)) if near(m, k))
        }
        (Curve::BSpline(p), Curve::BSpline(q)) => {
            use ogeom_geom::Reversible as _;
            let (lo, hi) = p.knots().domain();
            let reversed = Curve::BSpline(p.clone()).reversed();
            let alike = |p: &BSplineCurve, (r0, r1): (f64, f64)| {
                let (pk, qk) = (p.knots().knots(), q.knots().knots());
                pk.len() == qk.len()
                    && pk
                        .iter()
                        .zip(qk)
                        .all(|(x, y)| (x - y).abs() <= tol.parametric())
                    && p.control_points().len() == q.control_points().len()
                    && p.control_points()
                        .iter()
                        .zip(q.control_points())
                        .all(|(x, y)| {
                            near(x.point(), y.point())
                                && (x.weight - y.weight).abs() <= 1e-12 * x.weight.abs().max(1.0)
                        })
                    && (r0 - b.1.0).abs() <= tol.parametric()
                    && (r1 - b.1.1).abs() <= tol.parametric()
            };
            let Curve::BSpline(back) = &reversed else {
                return false;
            };
            alike(p, a.1) || alike(back, (lo + hi - a.1.1, lo + hi - a.1.0))
        }
        _ => false,
    }
}

/// One edge's image on one surface, exact where the pair has a closed form
/// and fitted where it does not: the same policy the STEP reader applies,
/// through the shared machinery.
fn derive_image(
    curve: &Curve,
    range: (f64, f64),
    surface: &SurfaceGeometry,
    tol: Tolerances,
) -> DerivedImage {
    use ogeom_geom::PlanarCurve;
    let widen = |p: PlanarCurve| -> PlanarCurve {
        if let PlanarCurve::Line(l) = &p {
            use ogeom_geom::Curve2d as _;
            let (lo, hi) = (l.domain().0.min(range.0), l.domain().1.max(range.1));
            if let Ok(wider) = ogeom_geom::Line2d::over(l.axis(), lo, hi) {
                return wider.into();
            }
        }
        p
    };
    let mut effects = Vec::new();
    let found = match ogeom_intersect::exact_pcurve_over(curve, range, surface, tol).map(widen) {
        Some(exact) => exact,
        None => match crate::pcurves::fit_projected_pcurve(curve, range, surface, tol) {
            Ok((fitted, error, met, worst_off, slop)) => {
                if let Some(w) = slop {
                    effects.push(Effect::Warn(w));
                }
                if !met {
                    effects.push(Effect::Warn(format!(
                        "a projected pcurve fit stopped at {error:.2e}; \
                         the face's mesh may sit that far off along this edge"
                    )));
                }
                effects.push(Effect::Gap(worst_off));
                fitted
            }
            Err(e) => {
                effects.push(Effect::Warn(format!(
                    "no pcurve for an edge on this surface ({e}); the \
                     face may not triangulate"
                )));
                return (None, effects);
            }
        },
    };
    // The edge provably stands this far from the face it bounds, whether
    // the curve lies off the surface or a fit strays between its
    // samples. A pcurve that does not evaluate over the edge's range
    // states no gap here; the face that uses it fails on it there.
    let off =
        ogeom_algo::pcurve_fit::lifted_gap((curve, range), (&found, range), surface, false, tol)
            .unwrap_or(0.0);
    effects.push(Effect::Gap(off));
    (Some(found), effects)
}
