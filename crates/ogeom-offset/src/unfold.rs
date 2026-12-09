//! Unfolding a bent sheet into its flat pattern.
//!
//! A sheet part is planar flanges joined by cylindrical bends, of one
//! thickness throughout: each bend is a pair of coaxial cylinders whose radii
//! differ by the thickness, each flange a pair of parallel planes that far
//! apart, and the sheet's edges are faces across the thickness. The flat
//! pattern lays one side of the sheet (the skin holding the fixed face) out
//! in the fixed face's plane, and stands the thickness on it.
//!
//! The skin is the region tangent-continuous with the fixed face: flanges
//! and the bends between them, never the faces across the thickness or the
//! walls of holes, which meet it at a corner. The fixed face stays where it
//! is. Each flange is carried rigidly, and each bend is straightened at its
//! neutral radius `r + k t` (`r` its inner radius, `t` the thickness, `k`
//! the K-factor): a point of the bend lands its axial distance along the
//! bend and its neutral arc length across it from the bend's first tangent
//! line, so the flange beyond lands the bend allowance `θ (r + k t)` past
//! that line.
//!
//! The outline is the skin's boundary edges carried into the plane: a
//! flange's edges move rigidly with their own curves, and a bend's edges,
//! which must be its square cuts (arcs about its axis) or lines along it,
//! straighten into segments.

use ogeom_algo::{Built, make_edge};
use ogeom_core::{FastMap, OgeomResult, Tolerances, ogeom_bail};
use ogeom_geom::{
    Curve, Curve3d as _, LineCurve, Surface as _, SurfaceGeometry, Transformable as _,
};
use ogeom_math::{Direction, Frame, Plane, Point, Transform, Vector};
use ogeom_topo::{
    EdgeRepr, Filter, Model, NodeData, Orientation, Shape, ShapeType, TShapeId, explore,
};

/// One bend of an unfolded sheet.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub struct UnfoldedBend {
    /// The angle the bend turns through, in radians.
    pub angle: f64,
    /// Its inner radius.
    pub inner_radius: f64,
    /// Its two tangent lines on the flat pattern, where the bend allowance
    /// begins and ends, each as its two ends.
    pub lines: [(Point, Point); 2],
}

/// A sheet laid flat.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub struct Unfolded {
    /// The flat solid: the pattern in the fixed face's plane, the
    /// thickness standing on it into the material.
    pub shape: Shape,
    /// The sheet's thickness.
    pub thickness: f64,
    /// Each bend, in the order the walk from the fixed face reached it.
    pub bends: Vec<UnfoldedBend>,
}

/// Lay a bent sheet `solid` flat about `fixed_face`, a planar face of it,
/// each bend straightened at its neutral radius `r + k_factor * t`.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction), by
/// name: `k_factor` outside `[0, 1]`; `fixed_face` not a planar face of
/// `solid`; no face across the thickness from it; a face of the skin that
/// is neither a plane nor a cylinder; a bend with no coaxial face at the
/// thickness, two bends meeting each other, or a bend turning half a turn
/// or more; an edge across a bend that is neither a square cut nor a line
/// along it; or an outline that does not close into one flat face (the
/// pattern overlaps itself).
pub fn unfold_sheet(
    model: &mut Model,
    solid: &Shape,
    fixed_face: &Shape,
    k_factor: f64,
    tol: Tolerances,
) -> OgeomResult<Unfolded> {
    if !(0.0..=1.0).contains(&k_factor) {
        ogeom_bail!(Construction, "a K-factor is in [0, 1], not {k_factor}");
    }
    let faces = explore(model, solid, Filter::OfType(ShapeType::Face))?;
    let Some(fixed) = faces.iter().position(|f| f.is_same(fixed_face)) else {
        ogeom_bail!(Construction, "the fixed face is not a face of the solid");
    };
    let mut kinds = Vec::with_capacity(faces.len());
    for face in &faces {
        kinds.push(Kind::of(model, face, tol)?);
    }
    let Kind::Plane {
        point: fixed_point,
        normal: fixed_normal,
    } = kinds[fixed]
    else {
        ogeom_bail!(Construction, "the fixed face of a sheet must be planar");
    };
    let thickness = kinds
        .iter()
        .filter_map(|kind| match *kind {
            Kind::Plane { point, normal } if normal.dot(fixed_normal) < -1.0 + 1e-9 => {
                let depth = (fixed_point - point).dot(fixed_normal);
                (depth > tol.confusion()).then_some(depth)
            }
            _ => None,
        })
        .fold(f64::INFINITY, f64::min);
    if !thickness.is_finite() {
        ogeom_bail!(
            Construction,
            "no planar face stands across the sheet from the fixed face"
        );
    }

    // Each edge's faces, by the edge's node, as the faces hold it.
    let mut holders: FastMap<TShapeId, Vec<(usize, Shape)>> = FastMap::default();
    for (i, face) in faces.iter().enumerate() {
        for edge in explore(model, face, Filter::OfType(ShapeType::Edge))? {
            holders.entry(edge.node()).or_default().push((i, edge));
        }
    }

    // The walk over the skin, each face given the map that lays it flat.
    let mut maps: Vec<Option<Map>> = vec![None; faces.len()];
    maps[fixed] = Some(Map::Rigid(Transform::IDENTITY));
    let mut bends = Vec::new();
    let mut queue = vec![fixed];
    while let Some(i) = queue.pop() {
        let Some(map) = maps[i].clone() else {
            continue;
        };
        for edge in explore(model, &faces[i], Filter::OfType(ShapeType::Edge))? {
            let Some(held) = holders.get(&edge.node()) else {
                continue;
            };
            let Some(&(j, _)) = held.iter().find(|(j, _)| *j != i) else {
                continue;
            };
            if maps[j].is_some() || !tangent(model, &faces[i], &faces[j], &edge, tol)? {
                continue;
            }
            let next = match (&map, &kinds[j]) {
                (Map::Rigid(_), Kind::Plane { .. }) => map.clone(),
                (Map::Rigid(placed), Kind::Cylinder { axis, radius }) => {
                    let partner = kinds.iter().find_map(|kind| match kind {
                        Kind::Cylinder {
                            axis: other,
                            radius: r,
                        } if coaxial(axis, other, tol)
                            && ((r - radius).abs() - thickness).abs() <= tol.confusion() =>
                        {
                            Some(*r)
                        }
                        _ => None,
                    });
                    let Some(partner) = partner else {
                        ogeom_bail!(
                            Construction,
                            "a bend of radius {radius} has no coaxial face {thickness} \
                             across it: the part is not a sheet of one thickness"
                        );
                    };
                    let neutral = radius.min(partner) + k_factor * thickness;
                    Map::Bend(Box::new(Bend::entering(
                        model, &faces[j], &edge, placed, *axis, neutral, tol,
                    )?))
                }
                (Map::Bend(bend), Kind::Plane { .. }) => {
                    let (rigid, line) = bend.leaving(model, &faces[j], &edge, tol)?;
                    let angle = bend.turn_to(model, &edge, tol)?;
                    if angle >= core::f64::consts::PI - tol.angular() {
                        ogeom_bail!(
                            Construction,
                            "a bend turns half a turn or more; it cannot be told which way it unrolls"
                        );
                    }
                    bends.push(UnfoldedBend {
                        angle,
                        inner_radius: bend.neutral - k_factor * thickness,
                        lines: [bend.first_line, line],
                    });
                    Map::Rigid(rigid)
                }
                (Map::Bend(_), Kind::Cylinder { .. }) => ogeom_bail!(
                    Construction,
                    "two bends meet each other with no flange between them"
                ),
                (_, Kind::Other) => ogeom_bail!(
                    Construction,
                    "a face of the sheet is neither a plane nor a cylinder"
                ),
            };
            maps[j] = Some(next);
            queue.push(j);
        }
    }

    // The skin's boundary: each edge of a skin face whose other face is off
    // the skin, laid flat by its face's map, gathered into loops by the
    // vertices they share.
    let mut flat_edges: Vec<(Shape, [TShapeId; 2])> = Vec::new();
    for (i, face) in faces.iter().enumerate() {
        let Some(map) = &maps[i] else {
            continue;
        };
        for edge in explore(model, face, Filter::OfType(ShapeType::Edge))? {
            let on_skin = holders.get(&edge.node()).is_some_and(|held| {
                held.iter()
                    .any(|(j, e)| *j != i && maps[*j].is_some() && e.node() == edge.node())
            });
            if on_skin {
                continue;
            }
            let Some((a, b)) = ogeom_algo::edge_vertices(model, &edge)? else {
                continue;
            };
            let flat = map.edge(model, &edge, tol)?;
            flat_edges.push((flat, [a.node(), b.node()]));
        }
    }
    let wires = loops(model, &flat_edges, tol)?;
    let fixed_frame = Frame::new(
        fixed_point,
        Direction::new(fixed_normal, tol)?,
        Direction::new(any_perpendicular(fixed_normal), tol)?,
        tol,
    )?;
    let plane = Plane::new(fixed_frame);
    let arranged = ogeom_algo::faces_from_planar_wires(model, plane, &wires, tol)?;
    let [face] = arranged.faces.as_slice() else {
        ogeom_bail!(
            Construction,
            "the unfolded outline bounds {} regions, not one: the pattern overlaps itself",
            arranged.faces.len()
        );
    };
    let Built { shape, .. } = ogeom_algo::make_prism(model, face, fixed_normal * -thickness, tol)?;
    Ok(Unfolded {
        shape,
        thickness,
        bends,
    })
}

/// A face's surface, as the unfolding reads it.
#[derive(Debug, Clone, Copy)]
enum Kind {
    /// A plane, by a point on it and its outward normal.
    Plane {
        point: Point,
        normal: Vector,
    },
    /// A cylinder, by its axis and radius.
    Cylinder {
        axis: ogeom_math::Axis,
        radius: f64,
    },
    Other,
}

impl Kind {
    fn of(model: &Model, face: &Shape, tol: Tolerances) -> OgeomResult<Self> {
        let surface = placed_surface(model, face, tol)?;
        Ok(match &surface {
            SurfaceGeometry::Plane(plane) => {
                let frame = plane.plane().frame();
                let mut normal = frame.z().vector();
                if face.orientation() == Orientation::Reversed {
                    normal = -normal;
                }
                Self::Plane {
                    point: frame.origin(),
                    normal,
                }
            }
            SurfaceGeometry::Cylinder(cylinder) => Self::Cylinder {
                axis: cylinder.cylinder().axis(),
                radius: cylinder.cylinder().radius(),
            },
            _ => Self::Other,
        })
    }
}

/// How a face of the skin is laid flat.
#[derive(Debug, Clone)]
enum Map {
    /// A flange, carried rigidly.
    Rigid(Transform),
    /// A bend, straightened.
    Bend(Box<Bend>),
}

impl Map {
    /// `edge`, on the face this maps, laid flat.
    fn edge(&self, model: &mut Model, edge: &Shape, tol: Tolerances) -> OgeomResult<Shape> {
        match self {
            Self::Rigid(placed) => {
                let (curve, range) = placed_curve(model, edge, tol)?;
                let flat = curve.transformed(placed, tol)?;
                Ok(make_edge(model, flat, range, tol)?.shape)
            }
            Self::Bend(bend) => {
                let (curve, range) = placed_curve(model, edge, tol)?;
                let along = bend.axis.direction.vector();
                let straight = match &curve {
                    Curve::Line(_) => {
                        let d = curve.point_at(range.1, tol)? - curve.point_at(range.0, tol)?;
                        d.cross(along).magnitude() <= tol.confusion()
                    }
                    Curve::Circle(c) => {
                        let circle = c.circle();
                        let frame = circle.frame();
                        frame.z().vector().cross(along).magnitude() <= tol.angular()
                            && distance_to_axis(&bend.axis, frame.origin()) <= tol.confusion()
                    }
                    _ => false,
                };
                if !straight {
                    ogeom_bail!(
                        Construction,
                        "an edge across a bend is neither a square cut nor a line along it"
                    );
                }
                let (from, to) = (
                    bend.flat(curve.point_at(range.0, tol)?, tol)?,
                    bend.flat(curve.point_at(range.1, tol)?, tol)?,
                );
                let line = LineCurve::segment(from, to, tol)?;
                let domain = line.domain();
                Ok(make_edge(model, Curve::Line(line), domain, tol)?.shape)
            }
        }
    }
}

/// A bend being straightened: where its first tangent line lies flat, and
/// how a point of it lands.
#[derive(Debug, Clone)]
struct Bend {
    axis: ogeom_math::Axis,
    neutral: f64,
    /// The radial direction from the axis to the first tangent line, and
    /// that line's axial coordinate at the point the bend is measured from.
    radial: Vector,
    height: f64,
    /// Where `origin` lands, and the flat directions along the axis and
    /// across the bend.
    flat_origin: Point,
    flat_along: Vector,
    flat_across: Vector,
    /// The first tangent line laid flat.
    first_line: (Point, Point),
}

impl Bend {
    /// The bend `face` entered across `edge` from a flange laid flat by
    /// `placed`.
    #[allow(clippy::too_many_arguments)]
    fn entering(
        model: &Model,
        face: &Shape,
        edge: &Shape,
        placed: &Transform,
        axis: ogeom_math::Axis,
        neutral: f64,
        tol: Tolerances,
    ) -> OgeomResult<Self> {
        let (curve, range) = placed_curve(model, edge, tol)?;
        let (a, b) = (curve.point_at(range.0, tol)?, curve.point_at(range.1, tol)?);
        let origin = Point::midpoint(a, b);
        let along = axis.direction.vector();
        let radial = radial_of(&axis, origin, tol)?;
        let mut across = along.cross(radial);
        if (farthest_from_line(model, face, origin, along)? - origin).dot(across) < 0.0 {
            across = -across;
        }
        let flat_along = placed.apply_vector(along);
        let flat_across = placed.apply_vector(across);
        Ok(Self {
            axis,
            neutral,
            radial,
            height: (origin - axis.location).dot(along),
            flat_origin: placed.apply(origin),
            flat_along,
            flat_across,
            first_line: (placed.apply(a), placed.apply(b)),
        })
    }

    /// Where a point of the bend lands.
    fn flat(&self, q: Point, tol: Tolerances) -> OgeomResult<Point> {
        let along = self.axis.direction.vector();
        let height = (q - self.axis.location).dot(along) - self.height;
        let turn = radial_of(&self.axis, q, tol)?.angle(self.radial, tol)?;
        Ok(self.flat_origin + self.flat_along * height + self.flat_across * (self.neutral * turn))
    }

    /// The angle from the first tangent line to `edge`, a line along the
    /// bend.
    fn turn_to(&self, model: &Model, edge: &Shape, tol: Tolerances) -> OgeomResult<f64> {
        let (curve, range) = placed_curve(model, edge, tol)?;
        let mid = Point::midpoint(curve.point_at(range.0, tol)?, curve.point_at(range.1, tol)?);
        radial_of(&self.axis, mid, tol)?.angle(self.radial, tol)
    }

    /// The flange `face` left across `edge`, the bend's second tangent
    /// line: the rigid map laying it flat, and the line laid flat.
    fn leaving(
        &self,
        model: &Model,
        face: &Shape,
        edge: &Shape,
        tol: Tolerances,
    ) -> OgeomResult<(Transform, (Point, Point))> {
        let (curve, range) = placed_curve(model, edge, tol)?;
        let (a, b) = (curve.point_at(range.0, tol)?, curve.point_at(range.1, tol)?);
        let origin = Point::midpoint(a, b);
        let along = self.axis.direction.vector();
        let mut into = along.cross(radial_of(&self.axis, origin, tol)?);
        if (farthest_from_line(model, face, origin, along)? - origin).dot(into) < 0.0 {
            into = -into;
        }
        let here = Frame::new(
            origin,
            Direction::new(along.cross(into), tol)?,
            Direction::new(along, tol)?,
            tol,
        )?;
        let flat = Frame::new(
            self.flat(origin, tol)?,
            Direction::new(self.flat_along.cross(self.flat_across), tol)?,
            Direction::new(self.flat_along, tol)?,
            tol,
        )?;
        let rigid = Transform::from_frame(&flat) * Transform::to_frame(&here);
        Ok((rigid, (rigid.apply(a), rigid.apply(b))))
    }
}

/// The face's surface carried into place.
fn placed_surface(model: &Model, face: &Shape, tol: Tolerances) -> OgeomResult<SurfaceGeometry> {
    let Some(NodeData::Face(data)) = model.node(face).map(ogeom_topo::TShape::data) else {
        ogeom_bail!(Dangling, "face is not in this model");
    };
    let Some(surface) = model.geometry().surface(data.surface) else {
        ogeom_bail!(Dangling, "face refers to a surface not in this model");
    };
    surface
        .clone()
        .transformed(&face.transform(model.datums())?, tol)
}

/// The edge's curve carried into place, with its range.
fn placed_curve(model: &Model, edge: &Shape, tol: Tolerances) -> OgeomResult<(Curve, (f64, f64))> {
    let Some(NodeData::Edge(data)) = model.node(edge).map(ogeom_topo::TShape::data) else {
        ogeom_bail!(Dangling, "edge is not in this model");
    };
    let Some(EdgeRepr::Curve3d { curve, range, .. }) = data.curve3d() else {
        ogeom_bail!(Construction, "a sheet's edge has no curve");
    };
    let Some(geometry) = model.geometry().curve(*curve) else {
        ogeom_bail!(Dangling, "curve is not in this model");
    };
    Ok((
        geometry
            .clone()
            .transformed(&edge.transform(model.datums())?, tol)?,
        *range,
    ))
}

/// Whether `f` and `g` meet tangentially along `edge`: their outward
/// normals agree at its middle.
fn tangent(
    model: &Model,
    f: &Shape,
    g: &Shape,
    edge: &Shape,
    tol: Tolerances,
) -> OgeomResult<bool> {
    let (curve, range) = placed_curve(model, edge, tol)?;
    let mid = curve.point_at(f64::midpoint(range.0, range.1), tol)?;
    let normal = |face: &Shape| -> OgeomResult<Vector> {
        let surface = placed_surface(model, face, tol)?;
        let (u, v) = ogeom_algo::project_on_surface(&surface, mid, 16, tol)?.parameters;
        let n = surface.normal_at(u, v, tol)?.vector();
        Ok(if face.orientation() == Orientation::Reversed {
            -n
        } else {
            n
        })
    };
    Ok(normal(f)?.angle(normal(g)?, tol)? <= tol.angular())
}

fn coaxial(a: &ogeom_math::Axis, b: &ogeom_math::Axis, tol: Tolerances) -> bool {
    a.direction.vector().cross(b.direction.vector()).magnitude() <= tol.angular()
        && distance_to_axis(a, b.location) <= tol.confusion()
}

fn distance_to_axis(axis: &ogeom_math::Axis, p: Point) -> f64 {
    let d = p - axis.location;
    let along = axis.direction.vector();
    (d - along * d.dot(along)).magnitude()
}

/// The unit direction from `axis` square to it through `p`.
fn radial_of(axis: &ogeom_math::Axis, p: Point, tol: Tolerances) -> OgeomResult<Vector> {
    let d = p - axis.location;
    let along = axis.direction.vector();
    (d - along * d.dot(along)).normalized(tol)
}

/// The vertex of `face` farthest from the line through `origin` along
/// `along`: a point on the face's side of that line.
fn farthest_from_line(
    model: &Model,
    face: &Shape,
    origin: Point,
    along: Vector,
) -> OgeomResult<Point> {
    let mut best = (f64::NEG_INFINITY, origin);
    for vertex in explore(model, face, Filter::OfType(ShapeType::Vertex))? {
        let Some(data) = model.node(&vertex).and_then(|n| n.data().as_vertex()) else {
            continue;
        };
        let p = vertex.transform(model.datums())?.apply(data.point);
        let d = p - origin;
        let off = (d - along * d.dot(along)).magnitude();
        if off > best.0 {
            best = (off, p);
        }
    }
    Ok(best.1)
}

fn any_perpendicular(n: Vector) -> Vector {
    let pick = if n.x.abs() < 0.9 {
        Vector::new(1.0, 0.0, 0.0)
    } else {
        Vector::new(0.0, 1.0, 0.0)
    };
    pick - n * pick.dot(n)
}

/// The flat edges gathered into closed wires: edges whose original
/// vertices connect are one loop.
fn loops(
    model: &mut Model,
    edges: &[(Shape, [TShapeId; 2])],
    tol: Tolerances,
) -> OgeomResult<Vec<Shape>> {
    let mut parent: Vec<usize> = (0..edges.len()).collect();
    fn find(parent: &mut [usize], i: usize) -> usize {
        let mut root = i;
        while parent[root] != root {
            root = parent[root];
        }
        let mut at = i;
        while parent[at] != root {
            let next = parent[at];
            parent[at] = root;
            at = next;
        }
        root
    }
    let mut first_at: FastMap<TShapeId, usize> = FastMap::default();
    for (i, (_, ends)) in edges.iter().enumerate() {
        for end in ends {
            match first_at.get(end) {
                Some(&j) => {
                    let (a, b) = (find(&mut parent, i), find(&mut parent, j));
                    parent[a] = b;
                }
                None => {
                    first_at.insert(*end, i);
                }
            }
        }
    }
    let mut groups: FastMap<usize, Vec<Shape>> = FastMap::default();
    let mut order = Vec::new();
    for (i, edge) in edges.iter().enumerate() {
        let root = find(&mut parent, i);
        let group = groups.entry(root).or_insert_with(|| {
            order.push(root);
            Vec::new()
        });
        group.push(edge.0.clone());
    }
    let weld = tol.confusion() * 10.0;
    let mut wires = Vec::with_capacity(order.len());
    for root in order {
        let group = &groups[&root];
        wires.push(ogeom_algo::make_wire_welded(model, group, weld, tol)?.shape);
    }
    Ok(wires)
}
