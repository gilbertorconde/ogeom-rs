//! Offsets of planar solids in which faces vanish.
//!
//! The one-for-one rebuild keeps every face. Where the offset of a face
//! falls behind its moved neighbours (a wall thinner than twice the
//! offset, a step lower than it), the face has no place in the offset and
//! the rebuild turns the solid inside out there. This module builds the
//! same parallel body another way, which needs no face to survive.
//!
//! Each face moving by `d` along its outward normal sweeps a slab: the
//! prism between the face and its moved copy. Bounded at every edge by
//! the plane through the edge and the line where the two moved planes
//! meet, the slabs of the faces round a solid tile the region between the
//! solid and its offset with the intersection join, each slab the part
//! nearer its own face. Where the edge is one the slabs move apart across
//! (concave on the side they move to) that plane leans out over the
//! neighbour and the slab reaches past its face; where they move together
//! it would lean in, and the slab is cut square instead, overlapping its
//! neighbour's inside the region both take. Every slab point lies within
//! `|d|` of its own face, so a slab never reaches past the offset, and
//! where a narrow part's slabs meet across it the part is simply taken
//! whole.
//!
//! An inward offset is the solid less the union of its slabs, an outward
//! one the solid joined with it. A shell hollowed inward is the solid
//! common with the slabs of its kept faces, and one built outward is
//! their union less the solid.

use ogeom_algo::{
    Built, History, face_normal, make_edge_between, make_face_with_pcurves, make_solid,
    make_vertex, sew,
};
use ogeom_core::{FastMap, OgeomResult, Tolerances, ogeom_bail};
use ogeom_geom::{LineCurve, PlaneSurface, SurfaceGeometry};
use ogeom_math::{Direction, Frame, Plane, Point, Vector};
use ogeom_topo::{Filter, Model, Shape, ShapeType, TShapeId, explore, explore_unique};

/// One face's boundary loop: its corners in order, the interior to the
/// left looking against the face's normal, and the face across each side
/// from a corner to the next.
struct Ring {
    corners: Vec<Point>,
    across: Vec<usize>,
}

/// A planar face of the solid: its loops, its outward normal and the
/// plane's offset along that normal.
struct Flat {
    face: Shape,
    rings: Vec<Ring>,
    normal: Vector,
    level: f64,
}

/// The faces of `solid`, if every one is planar and every edge is shared
/// by exactly two of them; `None` otherwise.
fn flats(model: &Model, solid: &Shape, tol: Tolerances) -> OgeomResult<Option<Vec<Flat>>> {
    let faces = explore_unique(model, solid, ShapeType::Face)?;
    let mut uses: FastMap<TShapeId, Vec<usize>> = FastMap::default();
    for (i, face) in faces.iter().enumerate() {
        let Some(data) = model.node(face).and_then(|n| n.data().as_face()) else {
            ogeom_bail!(Construction, "face node holds no face data");
        };
        let mut surface = model.geometry().surface(data.surface);
        while let Some(SurfaceGeometry::Trimmed(t)) = surface {
            surface = Some(t.basis());
        }
        if !matches!(surface, Some(SurfaceGeometry::Plane(_))) {
            return Ok(None);
        }
        for edge in explore_unique(model, face, ShapeType::Edge)? {
            uses.entry(edge.node()).or_default().push(i);
        }
    }
    if uses.values().any(|u| u.len() != 2 || u[0] == u[1]) {
        return Ok(None);
    }
    let mut out = Vec::with_capacity(faces.len());
    for (i, face) in faces.iter().enumerate() {
        let (at, normal) = face_normal(model, face, tol)?;
        let normal = normal / normal.magnitude();
        let mut rings = Vec::new();
        for wire in explore(model, face, Filter::OfType(ShapeType::Wire))? {
            let edges = model.ordered_children_of(&wire)?;
            if edges.len() < 3 {
                return Ok(None);
            }
            let ends: Vec<(Shape, Shape)> = edges
                .iter()
                .map(|e| ogeom_algo::edge_vertices(model, e))
                .collect::<OgeomResult<Option<_>>>()?
                .unwrap_or_default();
            if ends.len() != edges.len() {
                return Ok(None);
            }
            let n = edges.len();
            let mut corners = Vec::with_capacity(n);
            let mut across = Vec::with_capacity(n);
            for k in 0..n {
                let (before, here) = (&ends[(k + n - 1) % n], &ends[k]);
                let shared = [&here.0, &here.1]
                    .into_iter()
                    .find(|v| v.is_same(&before.0) || v.is_same(&before.1));
                let Some(vertex) = shared else {
                    return Ok(None);
                };
                corners.push(point_of(model, vertex)?);
                let Some(&other) = uses[&edges[k].node()].iter().find(|&&f| f != i) else {
                    return Ok(None);
                };
                across.push(other);
            }
            rings.push(Ring { corners, across });
        }
        // The outer loop runs anticlockwise about the normal and the holes
        // clockwise, so the face lies to the left of every side.
        let areas: Vec<f64> = rings.iter().map(|r| area(&r.corners, normal)).collect();
        let outer = (0..rings.len())
            .max_by(|&a, &b| areas[a].abs().total_cmp(&areas[b].abs()))
            .unwrap_or(0);
        for (k, ring) in rings.iter_mut().enumerate() {
            if (k == outer) != (areas[k] > 0.0) {
                reverse(ring);
            }
        }
        rings.swap(0, outer);
        out.push(Flat {
            face: face.clone(),
            rings,
            normal,
            level: normal.dot(at.to_vector()),
        });
    }
    Ok(Some(out))
}

fn point_of(model: &Model, vertex: &Shape) -> OgeomResult<Point> {
    let Some(data) = model.node(vertex).and_then(|n| n.data().as_vertex()) else {
        ogeom_bail!(Construction, "vertex node holds no vertex data");
    };
    Ok(vertex.transform(model.datums())?.apply(data.point))
}

/// The area a loop encloses, signed by its turn about `normal`.
fn area(corners: &[Point], normal: Vector) -> f64 {
    let n = corners.len();
    let mut sum = Vector::ZERO;
    for k in 0..n {
        sum += corners[k]
            .to_vector()
            .cross(corners[(k + 1) % n].to_vector());
    }
    sum.dot(normal) / 2.0
}

/// The loop walked the other way: its corners reversed, each side keeping
/// the face across it.
fn reverse(ring: &mut Ring) {
    let n = ring.corners.len();
    ring.corners.reverse();
    let across = ring.across.clone();
    ring.across = (0..n).map(|k| across[(2 * n - 2 - k) % n]).collect();
}

/// Where the lines `a + t u` and `b + r v`, in one plane, cross.
fn crossing(a: Point, u: Vector, b: Point, v: Vector) -> Point {
    let w = u.cross(v);
    let t = (b - a).cross(v).dot(w) / w.dot(w);
    a + u * t
}

/// The slab one face sweeps moving `d` along its normal, from `back`
/// behind the face (against the move) to its moved copy, its sides laid
/// out by `reach`: how far the moved copy's side runs past each side of
/// the face, the side planes passing through the face's own sides.
fn slab(
    model: &mut Model,
    flat: &Flat,
    d: f64,
    back: f64,
    reach: &[Vec<f64>],
    tol: Tolerances,
) -> OgeomResult<Shape> {
    let n = flat.normal;
    // The loop at height `h` along the normal from the face: each side's
    // line pushed out by its reach in proportion to the height, and the
    // corners where neighbouring lines cross, or a step across where two
    // sides in line are pushed out by different amounts.
    // For each corner it also gives where its point on the side before and
    // its point on the side after stand in the loop: one point, or two.
    let at_height = |ring: &Ring, reach: &[f64], h: f64| -> (Vec<Point>, Vec<(usize, usize)>) {
        let m = ring.corners.len();
        let side = |k: usize| {
            let dir = ring.corners[(k + 1) % m] - ring.corners[k];
            let dir = dir / dir.magnitude();
            (dir, dir.cross(n))
        };
        let mut out = Vec::with_capacity(m);
        let mut at = Vec::with_capacity(m);
        for k in 0..m {
            let j = (k + m - 1) % m;
            let ((dj, uj), (dk, uk)) = (side(j), side(k));
            let lift = ring.corners[k] + n * h;
            let (pj, pk) = (reach[j] * h / d, reach[k] * h / d);
            let i = out.len();
            if dj.cross(dk).magnitude() > 1e-9 {
                out.push(crossing(lift + uj * pj, dj, lift + uk * pk, dk));
                at.push((i, i));
            } else if (reach[j] - reach[k]).abs() > tol.confusion() {
                out.push(lift + uj * pj);
                out.push(lift + uk * pk);
                at.push((i, i + 1));
            } else {
                out.push(lift + uj * pj);
                at.push((i, i));
            }
        }
        (out, at)
    };
    let mut mesh = Mesh::default();
    let mut faces = Vec::new();
    let mut bottoms = Vec::new();
    let mut tops = Vec::new();
    for (index, (ring, reach)) in flat.rings.iter().zip(reach).enumerate() {
        let (low, li) = at_height(ring, reach, -back * d.signum());
        let (high, hi) = at_height(ring, reach, d);
        // A hole whose sides reach past each other on the moved plane
        // closes there: what stood in it has vanished, and the slab covers
        // the hole as it covers the face. A side of the moved loop running
        // against its own side of the face shows the crossing.
        let m = ring.corners.len();
        let crossed = (0..m).any(|k| {
            let next = (k + 1) % m;
            let own = ring.corners[next] - ring.corners[k];
            let moved = high[hi[next].0] - high[hi[k].1];
            moved.dot(own) <= 0.0
        });
        if crossed {
            if index == 0 {
                ogeom_bail!(
                    Construction,
                    "a face's outline crosses itself where its slab reaches past \
                     its sides; the offset cannot take this face whole"
                );
            }
            continue;
        }
        let low: Vec<usize> = low.into_iter().map(|p| mesh.point(model, p)).collect();
        let high: Vec<usize> = high.into_iter().map(|p| mesh.point(model, p)).collect();
        // One side per side of the face, and a step's own side at a corner
        // where two sides in line reach out by different amounts.
        let m = ring.corners.len();
        for k in 0..m {
            let next = (k + 1) % m;
            let quad = vec![
                low[li[k].1],
                low[li[next].0],
                high[hi[next].0],
                high[hi[k].1],
            ];
            faces.push(mesh.face(model, &[quad], None, tol)?);
            if li[k].0 != li[k].1 {
                let step = vec![low[li[k].0], low[li[k].1], high[hi[k].1], high[hi[k].0]];
                faces.push(mesh.face(model, &[step], None, tol)?);
            }
        }
        bottoms.push(low);
        tops.push(high);
    }
    faces.push(mesh.face(model, &bottoms, Some(n), tol)?);
    faces.push(mesh.face(model, &tops, Some(n), tol)?);
    let sewn = sew(model, &faces, tol)?;
    if sewn.shells.len() != 1 || !sewn.free_edges.is_empty() {
        ogeom_bail!(
            Construction,
            "a face's slab did not close; the offset cannot take this face whole"
        );
    }
    Ok(make_solid(model, &sewn.shells)?.shape)
}

/// The corners and segments of a slab's faces, each built once and shared
/// by the faces that meet along it.
#[derive(Default)]
struct Mesh {
    points: Vec<(Point, Shape)>,
    edges: FastMap<(usize, usize), Shape>,
}

impl Mesh {
    /// The corner at `p`, the one already made if one stands there.
    fn point(&mut self, model: &mut Model, p: Point) -> usize {
        if let Some(i) = self.points.iter().position(|(q, _)| q.distance(p) <= 1e-12) {
            return i;
        }
        self.points.push((p, make_vertex(model, p).shape));
        self.points.len() - 1
    }

    /// The segment from corner `a` to corner `b`, walked that way.
    fn edge(
        &mut self,
        model: &mut Model,
        a: usize,
        b: usize,
        tol: Tolerances,
    ) -> OgeomResult<Shape> {
        let key = (a.min(b), a.max(b));
        if !self.edges.contains_key(&key) {
            let (from, to) = (&self.points[key.0], &self.points[key.1]);
            let line = LineCurve::segment(from.0, to.0, tol)?;
            let edge = make_edge_between(
                model,
                line.into(),
                (0.0, from.0.distance(to.0)),
                &from.1,
                &to.1,
                tol,
            )?;
            self.edges.insert(key, edge.shape);
        }
        let edge = self.edges[&key].clone();
        Ok(if a == key.0 { edge } else { edge.reversed() })
    }

    /// The planar face bounded by `rings` of corners, the first the outer,
    /// in the plane square to `normal`, or to the first ring's own turn.
    fn face(
        &mut self,
        model: &mut Model,
        rings: &[Vec<usize>],
        normal: Option<Vector>,
        tol: Tolerances,
    ) -> OgeomResult<Shape> {
        let outer: Vec<Point> = rings[0].iter().map(|&i| self.points[i].0).collect();
        let mut turn = Vector::ZERO;
        for k in 0..outer.len() {
            turn += outer[k]
                .to_vector()
                .cross(outer[(k + 1) % outer.len()].to_vector());
        }
        let normal = normal.unwrap_or(turn);
        let z = Direction::new(normal, tol)?;
        let along = outer[1] - outer[0];
        let x = Direction::new(along - z.vector() * along.dot(z.vector()), tol)?;
        let plane = Plane::new(Frame::new(outer[0], z, x, tol)?);
        let mut wires = Vec::with_capacity(rings.len());
        for ring in rings {
            let m = ring.len();
            let mut edges = Vec::with_capacity(m);
            for k in 0..m {
                edges.push(self.edge(model, ring[k], ring[(k + 1) % m], tol)?);
            }
            wires.push(edges);
        }
        Ok(make_face_with_pcurves(model, PlaneSurface::new(plane).into(), &wires, tol)?.shape)
    }
}

/// What the slabs of the planar faces of `solid` build: the faces moved
/// by `amount` each (zero leaves a face in place and sweeps nothing), and
/// for each moved face the slab's moved copy. `None` where a face is not
/// planar.
pub(crate) struct Slabs {
    /// One slab per moved face.
    pub solids: Vec<Shape>,
    /// The face each of `solids` sweeps.
    pub faces: Vec<Shape>,
    /// Each moved face with its slab's face on the moved plane.
    pub tops: Vec<(Shape, Shape)>,
}

pub(crate) fn slabs(
    model: &mut Model,
    solid: &Shape,
    amount: &dyn Fn(&Shape) -> f64,
    tol: Tolerances,
) -> OgeomResult<Option<Slabs>> {
    slabs_with(model, solid, amount, Neighbours::Moving, tol)
}

/// How a slab meets a neighbour that does not move.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum Neighbours {
    /// Every face moves, or a face left in place is an opening: a slab
    /// leaning in over a neighbour is cut square, the neighbour's own slab
    /// or the opening taking the rest.
    Moving,
    /// A face left in place stays where it is: a slab beside it is bounded
    /// by its plane, leaning in or out, and nothing else covers the rest.
    /// Two faces meeting along an edge must then move alike.
    Fixed,
}

/// [`slabs`], a face left in place read as `neighbours` says.
pub(crate) fn slabs_with(
    model: &mut Model,
    solid: &Shape,
    amount: &dyn Fn(&Shape) -> f64,
    neighbours: Neighbours,
    tol: Tolerances,
) -> OgeomResult<Option<Slabs>> {
    let Some(flats) = flats(model, solid, tol)? else {
        return Ok(None);
    };
    let moves: Vec<f64> = flats.iter().map(|f| amount(&f.face)).collect();
    let mut out = Slabs {
        solids: Vec::new(),
        faces: Vec::new(),
        tops: Vec::new(),
    };
    if neighbours == Neighbours::Fixed {
        for (i, flat) in flats.iter().enumerate() {
            let d = moves[i];
            let unlike = flat.rings.iter().flat_map(|r| &r.across).any(|&j| {
                let theirs = moves[j];
                theirs.abs() > tol.confusion() && (theirs - d).abs() > tol.confusion()
            });
            if d.abs() > tol.confusion() && unlike {
                ogeom_bail!(
                    Construction,
                    "two faces moved past their neighbours by different \
                     amounts meet along an edge; their slabs are not built"
                );
            }
        }
    }
    for (i, flat) in flats.iter().enumerate() {
        let d = moves[i];
        if d.abs() <= tol.confusion() {
            continue;
        }
        // How far the moved copy reaches past each side: to where the
        // neighbour's moved plane crosses the moved plane, where that lies
        // outside the face; square to the face otherwise.
        let reach: Vec<Vec<f64>> = flat
            .rings
            .iter()
            .map(|ring| {
                let m = ring.corners.len();
                (0..m)
                    .map(|k| {
                        let dir = ring.corners[(k + 1) % m] - ring.corners[k];
                        let out = (dir / dir.magnitude()).cross(flat.normal);
                        let other = &flats[ring.across[k]];
                        let along = other.normal.dot(out);
                        if along.abs() <= 1e-9 {
                            return 0.0;
                        }
                        let theirs = moves[ring.across[k]];
                        let s = (theirs - d * other.normal.dot(flat.normal)) / along;
                        if neighbours == Neighbours::Fixed && theirs.abs() <= tol.confusion() {
                            s
                        } else {
                            s.max(0.0)
                        }
                    })
                    .collect()
            })
            .collect();
        // The slab starts a little behind the face, so that it meets the
        // solid's face across a volume rather than in its plane.
        // A face moved past fixed neighbours sweeps from its own plane: a
        // slab started behind it could reach material the move never
        // passes.
        let back = match neighbours {
            Neighbours::Moving => d.abs() / 4.0,
            Neighbours::Fixed => 0.0,
        };
        let built = slab(model, flat, d, back, &reach, tol)?;
        let top = explore_unique(model, &built, ShapeType::Face)?
            .into_iter()
            .find(|f| {
                face_normal(model, f, tol).is_ok_and(|(p, nf)| {
                    nf.dot(flat.normal) * d.signum() > 0.99 * nf.magnitude()
                        && (flat.normal.dot(p.to_vector()) - flat.level - d).abs()
                            <= 10.0 * tol.confusion()
                })
            });
        if let Some(top) = top {
            out.tops.push((flat.face.clone(), top));
        }
        out.solids.push(built);
        out.faces.push(flat.face.clone());
    }
    Ok(Some(out))
}

/// `history` with each moved face of `slabs` taken to what is left of its
/// slab's moved copy in `result`, and deleted where nothing is.
pub(crate) fn traced(
    model: &Model,
    slabs: &Slabs,
    through: &History,
    result: &Shape,
    mut history: History,
) -> OgeomResult<History> {
    let kept: Vec<Shape> = explore_unique(model, result, ShapeType::Face)?;
    for (face, top) in &slabs.tops {
        let images: Vec<Shape> = through
            .trace(top)
            .iter()
            .filter(|f| kept.iter().any(|k| k.is_same(f)))
            .cloned()
            .collect();
        if images.is_empty() {
            history.delete(face);
        } else {
            for image in images {
                history.modify(face, image);
            }
        }
    }
    Ok(history)
}

/// `solid` offset by `offset`, each face moved alike, through its faces'
/// slabs; `None` where a face is not planar.
pub(crate) fn offset_by_slabs(
    model: &mut Model,
    solid: &Shape,
    offset: f64,
    tol: Tolerances,
) -> OgeomResult<Option<Built>> {
    let Some(slabs) = slabs(model, solid, &|_| offset, tol)? else {
        return Ok(None);
    };
    let union = ogeom_bool::fuse_all(model, &slabs.solids, tol)?;
    let result = if offset < 0.0 {
        ogeom_bool::cut(model, solid, &union.shape, tol)?
    } else {
        ogeom_bool::fuse(model, solid, &union.shape, tol)?
    };
    if explore_unique(model, &result.shape, ShapeType::Solid)?.is_empty() {
        ogeom_bail!(
            Construction,
            "the offset runs the solid's faces through each other and leaves \
             nothing of it"
        );
    }
    let through = union.history.then(&result.history);
    let mut history = History::new();
    for face in explore_unique(model, solid, ShapeType::Face)? {
        history.delete(&face);
    }
    let history = traced(model, &slabs, &through, &result.shape, history)?;
    Ok(Some(Built::new(result.shape, history)))
}

/// `solid` hollowed into a shell `thickness` thick behind its faces but
/// the `removed` ones (ahead of them when negative), through the kept
/// faces' slabs; `None` where a face is not planar.
pub(crate) fn thick_by_slabs(
    model: &mut Model,
    solid: &Shape,
    removed: &[Shape],
    thickness: f64,
    tol: Tolerances,
) -> OgeomResult<Option<Built>> {
    let skip: Vec<TShapeId> = removed.iter().map(Shape::node).collect();
    let moved = |face: &Shape| {
        if skip.contains(&face.node()) {
            0.0
        } else {
            -thickness
        }
    };
    let Some(slabs) = slabs(model, solid, &moved, tol)? else {
        return Ok(None);
    };
    let union = ogeom_bool::fuse_all(model, &slabs.solids, tol)?;
    let mut result = if thickness > 0.0 {
        ogeom_bool::common(model, solid, &union.shape, tol)?
    } else {
        ogeom_bool::cut(model, &union.shape, solid, tol)?
    };
    // Walls that meet across every part of the solid leave no cavity: the
    // shell would be the solid itself.
    let through = union.history.then(&result.history);
    let faces = explore_unique(model, &result.shape, ShapeType::Face)?;
    let hollow = slabs.tops.iter().any(|(_, top)| {
        through
            .trace(top)
            .iter()
            .any(|f| faces.iter().any(|k| k.is_same(f)))
    });
    if !hollow {
        ogeom_bail!(
            Construction,
            "the walls run through each other across the whole solid and \
             leave no cavity"
        );
    }
    for face in removed {
        result.history.delete(face);
    }
    Ok(Some(result))
}
