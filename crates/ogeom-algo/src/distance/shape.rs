//! Distances to a shape's own geometry.

use ogeom_core::{OgeomError, OgeomResult, Tolerances, parallel};
use ogeom_geom::Surface as _;
use ogeom_math::{Aabb, Point, Vector};
use ogeom_topo::{Model, Orientation, SameKey, Shape, ShapeType, explore_unique};

use super::{Closest, DistanceOptions, ShapeFeature, signed, unit, unit_or_zero};
use crate::classify::{Containment, SolidBoundary, segment_distance};
use crate::measure::{curve_bounds, project_on_curve, project_on_surface};
use crate::proximity::{Element, Placed, PointDistance, Trim, ring_chord, trim_side};

/// The signed distance from each point to `shape`'s faces, edges and
/// vertices, measured on their own surfaces, curves and points, with the
/// closest point, the feature it lies on and the normal there; in the
/// points' order, `None` where nothing is within [`DistanceOptions::max`].
///
/// The candidates are [`PointDistance`]'s: each vertex, the foot on each
/// edge, and the foot on each face's surface where it lands inside the
/// face. A foot within the trimming rings' polylining band of the face's
/// boundary is placed again against rings drawn a hundred times finer, and
/// again, down to the confusion distance, for as long as it is nearer than
/// every other candidate and the band cannot tell, as
/// [`PointDistance::nearest`] places it. One left on an edge, or in the
/// band where the rings can be drawn no finer, is left to the edges and
/// vertices round it where their answer is within that band's reach of it
/// (the truth is no nearer than the foot and no farther than their
/// answer), and refused where it is not. A foot where the surface has no
/// normal is a point of the edges and vertices there. One the trim places
/// inside the face and nearer than every other candidate by more than six
/// confusion distances in the face's frame is refused, as the surface's
/// normal would be read there; so is one left in the finest band and
/// nearer by more than its reach. Equally near candidates go to the vertex before the edge before the face, and among
/// those to the first the shape holds. A point that is not finite, or with
/// a facing limit a normal that has no direction, answers `None`. See the
/// [module](super) for how the sign is read.
///
/// A face's foot is its surface's nearest point to the query, as
/// [`project_on_surface`] finds it: on a surface with more than one local
/// nearest point, a nearer one inside the trim than the one found outside
/// it is not a candidate.
///
/// # Errors
///
/// As [`to_mesh`](super::to_mesh) for the options and normals; as
/// [`PointDistance::of`] for the shape, and as the projections and
/// [`SolidBoundary::holds`] report;
/// [`OgeomError::NotDone`](ogeom_core::OgeomError::NotDone) where a foot
/// is refused, as above.
pub fn to_shape(
    model: &Model,
    shape: &Shape,
    points: &[Point],
    normals: Option<&[Vector]>,
    options: &DistanceOptions,
    tol: Tolerances,
) -> OgeomResult<Vec<Option<Closest<ShapeFeature>>>> {
    options.checked(points.len(), normals)?;
    let target = Target::of(model, shape, options.signed, tol)?;
    target.closest_many(model, points, normals, options, tol)
}

/// A shape's elements gathered once, with what each point asks of them.
#[doc(hidden)]
pub struct Target {
    elements: PointDistance,
    /// Each element's box, widened by the confusion distance.
    bounds: Vec<Aabb>,
    /// For an edge or a vertex, the faces of the shape that hold it, by
    /// element index; empty for a face.
    faces_of: Vec<Vec<usize>>,
    /// The shape's boundary prepared for classifying, where it is closed
    /// and the distances are signed.
    solid: Option<SolidBoundary>,
}

/// What a nearest point passes over: the elements held by `faces` alone
/// (a face of them, or an edge or a vertex every face holding which is one
/// of them) whose nearest point lies within the confusion distance of the
/// segment from `from` to the point asked about.
pub(crate) struct Passed<'a> {
    pub(crate) faces: &'a [Shape],
    pub(crate) from: Point,
}

/// One candidate: its unsigned distance, its point, its element, and the
/// normal its side is read from.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Found {
    pub(crate) distance: f64,
    pub(crate) point: Point,
    element: usize,
    normal: Vector,
}

impl std::fmt::Debug for Target {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Target").finish_non_exhaustive()
    }
}

impl Target {
    /// The shape's elements gathered, with its boundary prepared for
    /// classifying where `sign` asks for signed distances.
    pub fn of(model: &Model, shape: &Shape, sign: bool, tol: Tolerances) -> OgeomResult<Self> {
        let elements = PointDistance::of(model, shape, tol)?;
        let list = elements.elements();
        let mut places: ogeom_core::FastMap<SameKey, usize> = ogeom_core::FastMap::default();
        let mut bounds = Vec::with_capacity(list.len());
        let reach = tol.confusion().max(model.tolerances().confusion());
        for (i, element) in list.iter().enumerate() {
            let (held, bound) = match element {
                Element::Vertex(v, p) => (v, Aabb::of_point(*p)),
                Element::Edge(e, curve) => (e, curve_bounds(curve, tol)?),
                Element::Face(f, _) => (f, crate::tight::face_bounds(model, f)?),
            };
            places.insert(SameKey(held.clone()), i);
            bounds.push(bound.expanded(reach));
        }
        let mut faces_of = vec![Vec::new(); list.len()];
        for (i, element) in list.iter().enumerate() {
            let Element::Face(face, _) = element else {
                continue;
            };
            for kind in [ShapeType::Edge, ShapeType::Vertex] {
                for held in explore_unique(model, face, kind)? {
                    if let Some(&at) = places.get(&SameKey(held)) {
                        faces_of[at].push(i);
                    }
                }
            }
        }
        let solid = if sign {
            match SolidBoundary::at_its_size(
                model,
                |chord| SolidBoundary::of(model, shape, chord, tol),
                tol,
            ) {
                Ok(solid) => Some(solid),
                // An open boundary has no inside to classify against.
                Err(OgeomError::Construction(_)) => None,
                Err(other) => return Err(other),
            }
        } else {
            None
        };
        Ok(Self {
            elements,
            bounds,
            faces_of,
            solid,
        })
    }

    /// [`to_shape`]'s answers over the shape these elements were gathered
    /// from, which signed distances need gathered with `sign`.
    pub fn closest_many(
        &self,
        model: &Model,
        points: &[Point],
        normals: Option<&[Vector]>,
        options: &DistanceOptions,
        tol: Tolerances,
    ) -> OgeomResult<Vec<Option<Closest<ShapeFeature>>>> {
        let facing = options.checked(points.len(), normals)?;
        let answers = parallel::map_ordered(points, |i, &p| {
            let wanted = match (facing, normals) {
                (Some(cos), Some(normals)) => match unit(normals[i]) {
                    Some(m) => Some((m, cos)),
                    None => return Ok(None),
                },
                _ => None,
            };
            let faces = wanted.map(|(m, cos)| move |n: Vector| n.dot(m) >= cos);
            let faces = faces.as_ref().map(|f| f as &dyn Fn(Vector) -> bool);
            self.closest(model, p, faces, options, tol)
        });
        answers.into_iter().collect()
    }

    /// The closest point of the shape to `p`, unsigned, at any distance.
    pub(crate) fn closest_unsigned(
        &self,
        model: &Model,
        p: Point,
        tol: Tolerances,
    ) -> OgeomResult<Option<Closest<ShapeFeature>>> {
        let options = DistanceOptions {
            signed: false,
            ..DistanceOptions::default()
        };
        self.closest(model, p, None, &options, tol)
    }

    /// The shape's vertices, edges and faces, placed.
    pub(crate) const fn elements(&self) -> &PointDistance {
        &self.elements
    }

    /// The box of every element, widened by the confusion distance; `None`
    /// for a shape with none.
    pub fn extent(&self) -> Option<Aabb> {
        self.bounds.iter().copied().reduce(|a, b| a.union(&b))
    }

    /// The oriented unit normal of face element `face` at `(u, v)` on its
    /// world surface, or `None` where the surface has none.
    fn normal(&self, face: usize, (u, v): (f64, f64), tol: Tolerances) -> Option<Vector> {
        let Element::Face(shape, prepared) = &self.elements.elements()[face] else {
            return None;
        };
        let n = Vector::from(prepared.world.normal_at(u, v, tol).ok()?);
        Some(if shape.orientation() == Orientation::Reversed {
            -n
        } else {
            n
        })
    }

    /// The unit normals at `q`, on the faces that hold edge or vertex
    /// element `element`, of those that have one there.
    fn normals_at(&self, element: usize, q: Point, tol: Tolerances) -> OgeomResult<Vec<Vector>> {
        let mut out = Vec::with_capacity(self.faces_of[element].len());
        for &face in &self.faces_of[element] {
            let Element::Face(_, prepared) = &self.elements.elements()[face] else {
                continue;
            };
            let foot = project_on_surface(&prepared.world, q, 32, tol)?;
            out.extend(self.normal(face, foot.parameters, tol));
        }
        Ok(out)
    }

    fn closest(
        &self,
        model: &Model,
        p: Point,
        faces: Option<&dyn Fn(Vector) -> bool>,
        options: &DistanceOptions,
        tol: Tolerances,
    ) -> OgeomResult<Option<Closest<ShapeFeature>>> {
        if !(p.x.is_finite() && p.y.is_finite() && p.z.is_finite()) {
            return Ok(None);
        }
        let Some(found) = self.nearest(model, p, faces, None, options.max, tol)? else {
            return Ok(None);
        };
        let element = &self.elements.elements()[found.element];
        let mut normal = found.normal;
        let feature = match element {
            Element::Vertex(v, _) => ShapeFeature::Vertex(v.clone()),
            Element::Edge(e, _) => ShapeFeature::Edge(e.clone()),
            Element::Face(f, _) => ShapeFeature::Face(f.clone()),
        };
        let mut distance = signed(found.distance, p, found.point, normal, options.signed);
        if options.signed
            && matches!(feature, ShapeFeature::Vertex(_))
            && let Some(solid) = &self.solid
        {
            match solid.holds(model, p, tol)? {
                Containment::In => distance = -found.distance,
                Containment::Out => distance = found.distance,
                Containment::On => {}
            }
        }
        normal = unit_or_zero(normal);
        Ok(Some(Closest {
            distance,
            point: found.point,
            feature,
            normal,
        }))
    }

    /// The nearest candidate within `max` whose face's unit normal there
    /// `faces` accepts, where there is a filter (for an edge or a vertex,
    /// the normal of any face holding it): elements taken nearest box first
    /// and passed over once their box is farther than the best so far,
    /// which changes only the time. The elements `passed` names are passed
    /// over.
    pub(crate) fn nearest(
        &self,
        model: &Model,
        p: Point,
        faces: Option<&dyn Fn(Vector) -> bool>,
        passed: Option<&Passed<'_>>,
        max: f64,
        tol: Tolerances,
    ) -> OgeomResult<Option<Found>> {
        let list = self.elements.elements();
        let mut order: Vec<(f64, usize)> = self
            .bounds
            .iter()
            .enumerate()
            .map(|(i, b)| (b.distance_to(p), i))
            .filter(|&(gap, _)| gap <= max)
            .collect();
        order.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
        let mut best: Option<Found> = None;
        let better = |best: &Option<Found>, distance: f64, element: usize| match best {
            None => distance <= max,
            Some(held) => {
                distance < held.distance || (distance == held.distance && element < held.element)
            }
        };
        let kept = |normals: &[Vector]| faces.is_none_or(|faces| normals.iter().any(|&n| faces(n)));
        let skipped = |element: usize, q: Point| {
            passed.is_some_and(|passed| {
                segment_distance(q, passed.from, p) <= tol.confusion()
                    && self.held_by(element, passed.faces)
            })
        };
        let sum = |normals: Vec<Vector>| normals.into_iter().fold(Vector::ZERO, |a, n| a + n);
        let mut banded: Vec<Found> = Vec::new();
        let mut collapsed: Vec<(f64, Point, usize)> = Vec::new();
        for (gap, i) in order {
            if best.is_some_and(|held| gap > held.distance) {
                break;
            }
            match &list[i] {
                Element::Vertex(_, q) => {
                    let distance = p.distance(*q);
                    if !better(&best, distance, i) || skipped(i, *q) {
                        continue;
                    }
                    let normals = self.normals_at(i, *q, tol)?;
                    if kept(&normals) {
                        best = Some(Found {
                            distance,
                            point: *q,
                            element: i,
                            normal: sum(normals),
                        });
                    }
                }
                Element::Edge(_, curve) => {
                    let foot = project_on_curve(curve, p, 64, tol)?;
                    if !better(&best, foot.distance, i) || skipped(i, foot.point) {
                        continue;
                    }
                    let normals = self.normals_at(i, foot.point, tol)?;
                    if kept(&normals) {
                        best = Some(Found {
                            distance: foot.distance,
                            point: foot.point,
                            element: i,
                            normal: sum(normals),
                        });
                    }
                }
                Element::Face(_, prepared) => {
                    let foot = project_on_surface(&prepared.world, p, 32, tol)?;
                    if !better(&best, foot.distance, i) || skipped(i, foot.point) {
                        continue;
                    }
                    // A foot where the surface has no normal (a pole, an
                    // apex) is a point of the edges and vertices there,
                    // which is checked once the rest are read.
                    let Some(normal) = self.normal(i, foot.parameters, tol) else {
                        if faces.is_none() {
                            collapsed.push((foot.distance, foot.point, i));
                        }
                        continue;
                    };
                    if !faces.is_none_or(|faces| faces(normal)) {
                        continue;
                    }
                    let found = Found {
                        distance: foot.distance,
                        point: foot.point,
                        element: i,
                        normal,
                    };
                    match trim_side(prepared, None, ring_chord(tol), foot.point, tol)? {
                        Trim::Inside => best = Some(found),
                        Trim::Outside => {}
                        Trim::Band => banded.push(found),
                    }
                }
            }
        }
        banded.sort_by(|a, b| {
            a.distance
                .total_cmp(&b.distance)
                .then(a.element.cmp(&b.element))
        });
        // Each foot left unplaced, with the reach in space of the band it
        // is left in.
        let mut left: Vec<(f64, f64)> = Vec::new();
        for found in banded {
            if !better(&best, found.distance, found.element) {
                break;
            }
            let Element::Face(shape, prepared) = &list[found.element] else {
                continue;
            };
            match prepared.place(model, shape, found.point, tol)? {
                Placed::Inside => {
                    best = Some(found);
                    break;
                }
                Placed::Outside => {}
                // Within the finest band's reach of an edge or a vertex,
                // whose own candidate is then no farther than that.
                Placed::OnEdge(..) => {
                    let reach = prepared.reach(model, shape, tol.confusion(), tol)?;
                    left.push((found.distance, reach));
                }
                Placed::Left(reach) => left.push((found.distance, reach)),
            }
        }
        for (d, q, i) in collapsed {
            let Element::Face(shape, prepared) = &list[i] else {
                continue;
            };
            let held = best.map_or(max, |b| b.distance);
            let fine = prepared.unplaced(tol);
            if held - d <= fine {
                continue;
            }
            let reach = match trim_side(prepared, None, ring_chord(tol), q, tol)? {
                Trim::Outside => continue,
                Trim::Inside => fine,
                Trim::Band => match prepared.place(model, shape, q, tol)? {
                    Placed::Outside => continue,
                    Placed::Inside => fine,
                    Placed::OnEdge(..) => prepared.reach(model, shape, tol.confusion(), tol)?,
                    Placed::Left(reach) => reach,
                },
            };
            left.push((d, reach));
        }
        // The truth is no nearer than a foot left unplaced and no farther
        // than the answer.
        let held = best.map_or(max, |b| b.distance);
        if let Some(&(d, reach)) = left.iter().find(|&&(d, reach)| held - d > reach) {
            return Err(ogeom_core::ogeom_err!(
                NotDone,
                "a face's nearest point at {d} cannot be placed against its trim or read \
                 a normal at, and the nearest otherwise is {held}, farther than the \
                 reach of {reach} it is left within"
            ));
        }
        Ok(best)
    }

    /// Whether element `element` is held by `faces` alone: is one of them,
    /// or is an edge or a vertex every face holding which is.
    fn held_by(&self, element: usize, faces: &[Shape]) -> bool {
        let list = self.elements.elements();
        let among = |face: usize| match &list[face] {
            Element::Face(shape, _) => faces.iter().any(|own| own.is_same(shape)),
            _ => false,
        };
        match &list[element] {
            Element::Face(..) => among(element),
            _ => {
                let holding = &self.faces_of[element];
                !holding.is_empty() && holding.iter().all(|&face| among(face))
            }
        }
    }
}
