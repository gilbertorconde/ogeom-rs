//! Trim only the affected outer wires. The carrier splits into two
//! components at the wall, with a third, reversed triangle between them.
use super::build::Builder;
use super::*;

fn surface_id(m: &Model, f: &Shape) -> OgeomResult<SurfaceId> {
    let Some(face) = m.node(f).and_then(|n| n.data().as_face()) else {
        ogeom_bail!(Construction, "missing signed round support")
    };
    Ok(face.surface)
}

fn ends(m: &Model, e: &Shape) -> OgeomResult<(Shape, Shape)> {
    let Some(pair) = a::edge_vertices(m, e)? else {
        ogeom_bail!(Construction, "a signed round trim has no ends")
    };
    Ok(pair)
}

impl Builder<'_> {
    pub(super) fn shorten(&mut self, side: Side, start: &Shape) -> OgeomResult<()> {
        let part = self.line(start, &self.p.shapes[&side.to])?;
        self.history.modify(&self.p.shapes[&side.edge], part);
        Ok(())
    }

    fn trim(&mut self, e: &Shape, surface: SurfaceId) -> OgeomResult<()> {
        let Some(data) = self.m.node(e).and_then(|n| n.data().as_edge()) else {
            ogeom_bail!(Construction, "missing signed round trim")
        };
        if data.pcurve_on(surface).is_some() {
            return Ok(());
        }
        let Some(SurfaceGeometry::Plane(s)) = self.m.geometry().surface(surface) else {
            ogeom_bail!(Construction, "the signed round needs planar contacts")
        };
        let o = s.point_at(0., 0., self.tol)?;
        let (u, v) = s.d1_at(0., 0., self.tol)?;
        let Some(EdgeRepr::Curve3d { curve, range, .. }) = data.curve3d() else {
            ogeom_bail!(Construction, "a signed round trim has no curve")
        };
        let Some(Curve::BSpline(b)) = self.m.geometry().curve(*curve) else {
            ogeom_bail!(Construction, "the original support lacks a trim")
        };
        // Affine projection of every weighted pole preserves the original
        // parameter, even on the nonlinear straight sides of the charts.
        let poles = b
            .control_points()
            .iter()
            .map(|pole| {
                let r = pole.point() - o;
                if r.dot(u.cross(v)).abs() > self.tol.confusion() {
                    ogeom_bail!(Construction, "a signed round trim leaves its support");
                }
                Weighted::new(Point2::new(r.dot(u), r.dot(v)), pole.weight, self.tol)
            })
            .collect::<OgeomResult<Vec<_>>>()?;
        let pc = BSpline2d::rational(b.knots().clone(), poles)?;
        a::attach_pcurve(self.m, e, pc.into(), surface, Location::identity(), *range)?;
        Ok(())
    }

    /// Join by shared vertices alone, with positive winding in the plane's
    /// own frame. Only the square end caps have a non-straight side; its
    /// chord cuts off more than the arc, in the already cleared cut cell.
    fn wire(
        &mut self,
        surface: SurfaceId,
        edges: &mut Vec<Shape>,
    ) -> OgeomResult<(Shape, Vec<(f64, f64)>)> {
        let Some(first) = edges.pop() else {
            ogeom_bail!(Construction, "empty signed round wire")
        };
        let (start, mut tail) = ends(self.m, &first)?;
        let Some(s) = self.m.geometry().surface(surface) else {
            ogeom_bail!(Construction, "missing signed round plane")
        };
        let o = s.point_at(0., 0., self.tol)?;
        let (u, v) = s.d1_at(0., 0., self.tol)?;
        let flat = |p: Point| ((p - o).dot(u), (p - o).dot(v));
        let mut polygon = vec![flat(self.point(&start)?)];
        let mut ring = vec![first];
        while !tail.is_same(&start) {
            polygon.push(flat(self.point(&tail)?));
            let mut next = None;
            for (i, e) in edges.iter().enumerate() {
                let (a, b) = ends(self.m, e)?;
                let step = if a.is_same(&tail) {
                    (i, false, b)
                } else if b.is_same(&tail) {
                    (i, true, a)
                } else {
                    continue;
                };
                if next.replace(step).is_some() {
                    ogeom_bail!(Construction, "a signed round wire branches");
                }
            }
            let Some((i, back, q)) = next else {
                ogeom_bail!(Construction, "a signed round wire is open")
            };
            let e = edges.swap_remove(i);
            ring.push(if back { e.reversed() } else { e });
            tail = q;
        }
        let (x, y) = polygon[0];
        let area: f64 = polygon
            .windows(2)
            .map(|p| (p[0].0 - x) * (p[1].1 - y) - (p[0].1 - y) * (p[1].0 - x))
            .sum();
        if area.abs() <= self.tol.confusion().powi(2)
            || guards::crosses_itself(&polygon, self.tol.confusion())
        {
            ogeom_bail!(Construction, "the signed round folds a support wire");
        }
        if area < 0. {
            ring.reverse();
            for e in &mut ring {
                *e = e.reversed();
            }
        }
        for e in &ring {
            self.trim(e, surface)?;
        }
        Ok((a::make_wire(self.m, &ring, self.tol)?.shape, polygon))
    }

    pub(super) fn underside(&mut self, carrier: usize, edges: [Shape; 3]) -> OgeomResult<Shape> {
        let old = &self.p.faces[carrier].shape;
        let surface = surface_id(self.m, old)?;
        let (wire, _) = self.wire(surface, &mut Vec::from(edges))?;
        Ok(a::make_face_on(self.m, surface, &[wire], self.tol)?
            .shape
            .oriented(old.orientation())
            .reversed())
    }

    pub(super) fn rebuild(
        &mut self,
        index: usize,
        extra: Vec<&Shape>,
        wall: Option<&Shape>,
        faces: &mut Vec<Shape>,
    ) -> OgeomResult<()> {
        let old = &self.p.faces[index].shape;
        let surface = surface_id(self.m, old)?;
        let mut holes = Vec::new();
        let mut edges = Vec::new();
        for wire in self.m.children_of(&old.oriented(Orientation::Forward))? {
            let original = explore_unique(self.m, &wire, ShapeType::Edge)?;
            if original.iter().all(|e| !self.history.is_affected(e)) {
                holes.push(wire);
                continue;
            }
            if !edges.is_empty() {
                ogeom_bail!(Construction, "the signed round reaches an inner wire");
            }
            edges.extend(
                original
                    .iter()
                    .flat_map(|e| self.history.trace(e))
                    .filter(|e| !wall.is_some_and(|w| w.is_same(e)))
                    .cloned(),
            );
        }
        edges.extend(extra.into_iter().cloned());
        let mut pieces = Vec::new();
        while !edges.is_empty() {
            let (wire, polygon) = self.wire(surface, &mut edges)?;
            pieces.push((vec![wire], polygon));
        }
        if pieces.len() != 1 + usize::from(wall.is_some()) {
            ogeom_bail!(
                Construction,
                "the signed round splits its support unexpectedly"
            );
        }
        for hole in holes {
            let Some(s) = self.m.geometry().surface(surface) else {
                ogeom_bail!(Construction, "missing signed round plane")
            };
            let o = s.point_at(0., 0., self.tol)?;
            let (u, v) = s.d1_at(0., 0., self.tol)?;
            let vertices = explore_unique(self.m, &hole, ShapeType::Vertex)?;
            let Some(first) = vertices.first() else {
                ogeom_bail!(Construction, "empty support hole")
            };
            let r = self.point(first)? - o;
            // Cell clearance excludes a crossing anywhere on the wire.
            let mut owners = pieces.iter_mut().filter(|(_, polygon)| {
                guards::strictly_inside(polygon, (r.dot(u), r.dot(v)), self.tol.confusion())
            });
            let (Some((wires, _)), None) = (owners.next(), owners.next()) else {
                ogeom_bail!(Construction, "the signed round loses a support hole")
            };
            wires.push(hole);
        }
        for (wires, _) in pieces {
            let face = a::make_face_on(self.m, surface, &wires, self.tol)?
                .shape
                .oriented(old.orientation());
            self.history.modify(old, face.clone());
            faces.push(face);
        }
        Ok(())
    }

    pub(super) fn verify_edges(&mut self, faces: &[Shape]) -> OgeomResult<()> {
        let mut uses = FastMap::<Id, (Shape, usize, i32)>::default();
        for face in faces {
            let surface = surface_id(self.m, face)?;
            for edge in explore_unique(self.m, face, ShapeType::Edge)? {
                let Some(data) = self.m.node(&edge).and_then(|n| n.data().as_edge()) else {
                    ogeom_bail!(Construction, "missing signed round edge")
                };
                if data.pcurve_on(surface).is_none() {
                    ogeom_bail!(Construction, "a signed round edge has no trim on its face");
                }
                let sign = match edge.orientation() {
                    Orientation::Forward => 1,
                    Orientation::Reversed => -1,
                    _ => ogeom_bail!(Construction, "a signed round edge has no direction"),
                };
                let use_count = uses.entry(id(&edge)).or_insert((edge, 0, 0));
                use_count.1 += 1;
                use_count.2 += sign;
            }
        }
        for (key, (edge, count, balance)) in uses {
            let Some(NodeData::Edge(data)) = self.m.node_mut(&edge).map(|n| n.data_mut()) else {
                ogeom_bail!(Construction, "missing signed round edge")
            };
            let consistent = if data.degenerate {
                count == 1
            } else {
                count == 2 && balance == 0
            };
            if !consistent {
                ogeom_bail!(Construction, "the signed round has inconsistent coedges");
            }
            // Only new edges: exact isocurves and affine projections above.
            // P5 checks their lifts at the same t. Never change an input flag.
            if !self.p.shapes.contains_key(&key) {
                data.assert_same_parameter(true);
            }
        }
        Ok(())
    }
}
