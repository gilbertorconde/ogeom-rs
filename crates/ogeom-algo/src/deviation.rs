//! The largest distance from one shape to another, and the Hausdorff
//! distance between them.
//!
//! The directed deviation from `a` to `b` is the largest distance from a
//! point of `a`'s boundary to `b`'s boundary. The distance to `b` is
//! measured exactly at each sampled point, as
//! [`to_shape`](crate::distance::to_shape) measures it (a foot near a
//! face's boundary placed against finer rings), and `a`'s boundary is searched by branch and bound over its faces'
//! meshes (its edges when it has no face, its vertices when it has
//! neither).
//!
//! # The bound
//!
//! A cell is a triangle of a face's parameter chart (a parameter interval
//! of an edge) whose corners have been measured, each corner `P_k` with its
//! nearest point `F_k` on `b`. Any point `q` of the cell's patch is no
//! farther from `b` than from any `F_j`, and is within the patch's
//! departure `e` from the flat triangle (segment) through the corners, on
//! which `|x - F_j|` is convex and so largest at a corner. So
//! `d(q, b) <= min_j max_k |P_k - F_j| + e`. The bound is quadratic in the
//! cell's size where the distance is positive and the nearest points move
//! smoothly, so the search closes quickly onto a strict maximum; where the
//! distance is zero it is only linear in the cell's size.
//!
//! The departure `e` is measured at the cell's centre: exact on a plane or
//! a line, and on a curved patch an estimate that shrinks four times with
//! each halving of the cell.
//!
//! That bound shrinks only with the cell's size, so a stretch of the source
//! at one distance from the target (parallel walls) would be split very
//! finely before it closed. Where every corner's nearest point lies inside
//! one face of the target, a second estimate maps each point of the cell
//! to the target face's point at the same barycentric mix of the corners'
//! feet's parameters: the distance between the two is the corners'
//! distances at the corners, and its bulge above the plane through them
//! is measured at the centre and taken as the most it rises, as for a
//! quadratic. The smaller of the two estimates is the cell's bound; on
//! parallel walls the second is the distance itself.
//!
//! The cell with the largest bound is split in four (in two) until no bound exceeds the largest distance found by more
//! than the precision asked, or the evaluation budget runs out; either way
//! the bound that is left is reported.

use core::cmp::Ordering;
use std::collections::BinaryHeap;

use ogeom_core::{OgeomResult, Tolerances, ogeom_bail};
use ogeom_geom::{Curve3d as _, Surface as _, SurfaceGeometry, Transformable as _};
use ogeom_math::Point;
use ogeom_topo::{EdgeRepr, Model, NodeData, Shape, ShapeType, explore_unique};

use crate::distance::{ShapeFeature, Target};
use crate::proximity::Element;

/// How many points of the source shape are measured against the target
/// in one direction before the search stops with the bound it has.
pub const DEVIATION_EVALUATIONS: usize = 200_000;

/// The largest distance from one shape's boundary to another's, where it
/// is attained, and how far the true largest distance may stand above it.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub struct DirectedDeviation {
    /// The largest distance found from a point of the first shape to the
    /// second.
    pub distance: f64,
    /// The point of the first shape where it is attained.
    pub point: Point,
    /// The nearest point of the second shape to `point`.
    pub foot: Point,
    /// How much farther the first shape's farthest point may stand: the
    /// true largest distance is within `[distance, distance + bound]`,
    /// under the measured departures of curved patches (module
    /// documentation).
    pub bound: f64,
}

/// The deviation between two shapes, both ways, and the Hausdorff
/// distance.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub struct ShapeDeviation {
    /// From the first shape to the second.
    pub a_to_b: DirectedDeviation,
    /// From the second shape to the first.
    pub b_to_a: DirectedDeviation,
    /// The larger of the two directed distances.
    pub hausdorff: f64,
}

/// The largest distance from each shape's boundary to the other's, and the
/// Hausdorff distance between them, searched until the largest distance in
/// each direction is known to within `precision` or
/// [`DEVIATION_EVALUATIONS`] points have been measured in that direction.
/// Each [`DirectedDeviation::bound`] states what is left.
///
/// Boundaries are measured, as by
/// [`distance_between_shapes`](crate::distance_between_shapes): a shape's
/// faces when it has any, else its edges, else its vertices; a shape inside
/// another is measured to the other's boundary.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if
/// `precision` is not a positive length or a shape has nothing to measure;
/// as [`to_shape`](crate::distance::to_shape) and the faces'
/// triangulation.
pub fn deviation_between_shapes(
    model: &Model,
    a: &Shape,
    b: &Shape,
    precision: f64,
    tol: Tolerances,
) -> OgeomResult<ShapeDeviation> {
    if !precision.is_finite() || precision <= 0.0 {
        ogeom_bail!(
            Construction,
            "a deviation's precision must be a positive length, not {precision}"
        );
    }
    let to_a = Target::of(model, a, false, tol)?;
    let to_b = Target::of(model, b, false, tol)?;
    let a_to_b = directed(model, a, &to_b, precision, tol)?;
    let b_to_a = directed(model, b, &to_a, precision, tol)?;
    Ok(ShapeDeviation {
        a_to_b,
        b_to_a,
        hausdorff: a_to_b.distance.max(b_to_a.distance),
    })
}

/// A measured point of the source shape.
#[derive(Debug, Clone, Copy)]
struct Sample {
    at: Point,
    foot: Point,
    distance: f64,
    /// The target face the foot lies inside, by its index among the
    /// target's elements, and the foot's parameters on it.
    on: Option<(usize, (f64, f64))>,
}

/// Where a cell lies: a face's placed surface, or an edge's placed curve.
enum Carrier {
    Surface(SurfaceGeometry),
    Curve(ogeom_geom::Curve),
}

/// A triangle of a chart (`corners` of three) or an interval of a curve
/// (two), its corners measured, ordered by its bound.
struct Cell {
    carrier: usize,
    params: [(f64, f64); 3],
    samples: [Sample; 3],
    corners: usize,
    upper: f64,
}

impl PartialEq for Cell {
    fn eq(&self, other: &Self) -> bool {
        self.upper.total_cmp(&other.upper) == Ordering::Equal
    }
}
impl Eq for Cell {}
impl PartialOrd for Cell {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for Cell {
    fn cmp(&self, other: &Self) -> Ordering {
        self.upper.total_cmp(&other.upper)
    }
}

/// The search from one shape to the measured other.
struct Search<'a> {
    model: &'a Model,
    to: &'a Target,
    /// The target's faces by node, with their index among its elements.
    faces: ogeom_core::FastMap<ogeom_topo::TShapeId, Vec<(Shape, usize)>>,
    carriers: Vec<Carrier>,
    best: Option<Sample>,
    evaluations: usize,
    tol: Tolerances,
}

impl Search<'_> {
    fn point(&self, carrier: usize, (u, v): (f64, f64)) -> OgeomResult<Point> {
        match &self.carriers[carrier] {
            Carrier::Surface(s) => s.point_at(u, v, self.tol),
            Carrier::Curve(c) => c.point_at(u, self.tol),
        }
    }

    fn measure(&mut self, at: Point) -> OgeomResult<Sample> {
        self.evaluations += 1;
        let Some(closest) = self.to.closest_unsigned(self.model, at, self.tol)? else {
            ogeom_bail!(Construction, "a shape with no elements has no deviation");
        };
        let (distance, foot) = (closest.distance, closest.point);
        let face = match &closest.feature {
            ShapeFeature::Face(face) => self
                .faces
                .get(&face.node())
                .and_then(|held| held.iter().find(|(f, _)| f.is_same(face)).map(|&(_, i)| i)),
            _ => None,
        };
        let on = match face.and_then(|i| Some((i, self.to.elements().face_surface(i)?))) {
            Some((i, surface)) => Some((
                i,
                crate::measure::project_on_surface(surface, foot, 16, self.tol)?.parameters,
            )),
            None => None,
        };
        let sample = Sample {
            at,
            foot,
            distance,
            on,
        };
        if self.best.is_none_or(|b| distance > b.distance) {
            self.best = Some(sample);
        }
        Ok(sample)
    }

    fn sample(&mut self, carrier: usize, param: (f64, f64)) -> OgeomResult<Sample> {
        let at = self.point(carrier, param)?;
        self.measure(at)
    }

    /// The cell over `params`, its bound computed from its corners.
    fn cell(
        &self,
        carrier: usize,
        params: [(f64, f64); 3],
        samples: [Sample; 3],
        corners: usize,
    ) -> OgeomResult<Cell> {
        let used = &samples[..corners];
        let n: f64 = used.iter().map(|_| 1.0).sum();
        let centre_param = params[..corners]
            .iter()
            .fold((0.0, 0.0), |(u, v), p| (u + p.0 / n, v + p.1 / n));
        let flat = used.iter().fold(Point::ORIGIN, |acc, s| {
            acc + (s.at - Point::ORIGIN) * (1.0 / n)
        });
        let centre = self.point(carrier, centre_param)?;
        let departure = centre.distance(flat);
        let reach = used
            .iter()
            .map(|f| {
                used.iter()
                    .map(|p| p.at.distance(f.foot))
                    .fold(0.0_f64, f64::max)
            })
            .fold(f64::INFINITY, f64::min);
        let upper = match self.interpolated(used, centre)? {
            Some(estimate) => estimate.min(reach + departure),
            None => reach + departure,
        };
        Ok(Cell {
            carrier,
            params,
            samples,
            corners,
            upper,
        })
    }

    /// The second estimate of the module documentation, where every
    /// corner's foot lies inside one target face and so does the point at
    /// the mean of their parameters.
    fn interpolated(&self, used: &[Sample], centre: Point) -> OgeomResult<Option<f64>> {
        let Some((face, _)) = used[0].on else {
            return Ok(None);
        };
        let mut uv = (0.0, 0.0);
        let n: f64 = used.iter().map(|_| 1.0).sum();
        for s in used {
            match s.on {
                Some((i, (u, v))) if i == face => uv = (uv.0 + u / n, uv.1 + v / n),
                _ => return Ok(None),
            }
        }
        let Some(surface) = self.to.elements().face_surface(face) else {
            return Ok(None);
        };
        let mapped = surface.point_at(uv.0, uv.1, self.tol)?;
        if !self.to.elements().inside_face(face, mapped, self.tol)? {
            return Ok(None);
        }
        let mean = used.iter().map(|s| s.distance).sum::<f64>() / n;
        let most = used.iter().map(|s| s.distance).fold(0.0_f64, f64::max);
        Ok(Some(most + (centre.distance(mapped) - mean).max(0.0)))
    }

    /// The cell split in four (a triangle) or two (an interval).
    fn split(&mut self, cell: &Cell) -> OgeomResult<Vec<Cell>> {
        let mid = |a: (f64, f64), b: (f64, f64)| (f64::midpoint(a.0, b.0), f64::midpoint(a.1, b.1));
        let [p0, p1, p2] = cell.params;
        let [s0, s1, s2] = cell.samples;
        let c = cell.carrier;
        if cell.corners == 2 {
            let m = mid(p0, p1);
            let sm = self.sample(c, m)?;
            return Ok(vec![
                self.cell(c, [p0, m, m], [s0, sm, sm], 2)?,
                self.cell(c, [m, p1, p1], [sm, s1, s1], 2)?,
            ]);
        }
        let (m01, m12, m20) = (mid(p0, p1), mid(p1, p2), mid(p2, p0));
        let (a, b, d) = (
            self.sample(c, m01)?,
            self.sample(c, m12)?,
            self.sample(c, m20)?,
        );
        Ok(vec![
            self.cell(c, [p0, m01, m20], [s0, a, d], 3)?,
            self.cell(c, [m01, p1, m12], [a, s1, b], 3)?,
            self.cell(c, [m20, m12, p2], [d, b, s2], 3)?,
            self.cell(c, [m01, m12, m20], [a, b, d], 3)?,
        ])
    }
}

fn directed(
    model: &Model,
    from: &Shape,
    to: &Target,
    precision: f64,
    tol: Tolerances,
) -> OgeomResult<DirectedDeviation> {
    let mut faces: ogeom_core::FastMap<ogeom_topo::TShapeId, Vec<(Shape, usize)>> =
        ogeom_core::FastMap::default();
    for (i, element) in to.elements().elements().iter().enumerate() {
        if let Element::Face(face, _) = element {
            faces
                .entry(face.node())
                .or_default()
                .push((face.clone(), i));
        }
    }
    let mut search = Search {
        model,
        to,
        faces,
        carriers: Vec::new(),
        best: None,
        evaluations: 0,
        tol,
    };
    let mut heap = BinaryHeap::new();
    let faces = explore_unique(model, from, ShapeType::Face)?;
    let edges = explore_unique(model, from, ShapeType::Edge)?;
    if !faces.is_empty() {
        for face in &faces {
            let Some(NodeData::Face(data)) = model.node(face).map(ogeom_topo::TShape::data) else {
                ogeom_bail!(Dangling, "face is not in this model");
            };
            let Some(surface) = model.geometry().surface(data.surface) else {
                ogeom_bail!(Dangling, "face refers to a surface not in this model");
            };
            let placed = surface
                .clone()
                .transformed(&face.transform(model.datums())?, tol)?;
            let mesh =
                ogeom_mesh::triangulate_face(model, face, ogeom_mesh::Deflection::default(), tol)?;
            let carrier = search.carriers.len();
            search.carriers.push(Carrier::Surface(placed));
            let mut measured: Vec<Option<Sample>> = vec![None; mesh.positions.len()];
            for (t, triangle) in mesh.triangles.iter().enumerate() {
                let Some(params) = mesh.corner_parameters.get(t).copied() else {
                    ogeom_bail!(Construction, "a face's mesh came without its parameters");
                };
                let mut samples = [None; 3];
                for (k, &index) in triangle.iter().enumerate() {
                    let index = index as usize;
                    let sample = match measured[index] {
                        Some(s) => s,
                        None => {
                            let s = search.sample(carrier, params[k])?;
                            measured[index] = Some(s);
                            s
                        }
                    };
                    samples[k] = Some(sample);
                }
                let [Some(a), Some(b), Some(c)] = samples else {
                    unreachable!("every corner is measured above");
                };
                heap.push(search.cell(carrier, params, [a, b, c], 3)?);
            }
        }
    } else if !edges.is_empty() {
        for edge in &edges {
            let Some(NodeData::Edge(data)) = model.node(edge).map(ogeom_topo::TShape::data) else {
                ogeom_bail!(Dangling, "edge is not in this model");
            };
            let Some(EdgeRepr::Curve3d { curve, range, .. }) = data.curve3d() else {
                continue;
            };
            let Some(geometry) = model.geometry().curve(*curve) else {
                ogeom_bail!(Dangling, "curve is not in this model");
            };
            let placed = geometry
                .clone()
                .transformed(&edge.transform(model.datums())?, tol)?;
            let carrier = search.carriers.len();
            search.carriers.push(Carrier::Curve(placed));
            const PIECES: u32 = 16;
            let at = |i: u32| {
                (
                    range.0 + (range.1 - range.0) * f64::from(i) / f64::from(PIECES),
                    0.0,
                )
            };
            let mut last = search.sample(carrier, at(0))?;
            for i in 1..=PIECES {
                let next = search.sample(carrier, at(i))?;
                heap.push(search.cell(
                    carrier,
                    [at(i - 1), at(i), at(i)],
                    [last, next, next],
                    2,
                )?);
                last = next;
            }
        }
    } else {
        for vertex in explore_unique(model, from, ShapeType::Vertex)? {
            let Some(data) = model.node(&vertex).and_then(|n| n.data().as_vertex()) else {
                ogeom_bail!(Dangling, "vertex is not in this model");
            };
            let at = vertex.transform(model.datums())?.apply(data.point);
            search.measure(at)?;
        }
    }
    while let Some(cell) = heap.peek() {
        let found = search.best.map_or(0.0, |b| b.distance);
        if cell.upper <= found + precision || search.evaluations >= DEVIATION_EVALUATIONS {
            break;
        }
        let Some(cell) = heap.pop() else { break };
        for child in search.split(&cell)? {
            heap.push(child);
        }
    }
    let Some(best) = search.best else {
        ogeom_bail!(Construction, "a shape with no elements has no deviation");
    };
    let bound = heap
        .peek()
        .map_or(0.0, |cell| (cell.upper - best.distance).max(0.0));
    Ok(DirectedDeviation {
        distance: best.distance,
        point: best.at,
        foot: best.foot,
        bound,
    })
}
