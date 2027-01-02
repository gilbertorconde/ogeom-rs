//! Shared scaffolding for the subtractive blends.
//!
//! A chamfer and a constant-radius fillet on a straight edge between planar
//! faces differ only in the face that replaces the edge: a bevel plane for
//! one, a tangent cylinder for the other. Everything around that face (the
//! seat on the solid, the legs running along the adjacent faces, faces
//! assembled from explicit curves with exact pcurves) is one piece of
//! scaffolding, kept here so the two operations cannot drift apart.

use ogeom_algo::{make_edge, make_edge_between, make_revolution_band, make_vertex};
use ogeom_core::{OgeomResult, Tolerances, ogeom_bail};
use ogeom_geom::Curve3d as _;
use ogeom_geom::{
    CircleCurve, ConeSurface, Curve, CylinderSurface, LineCurve, PlaneSurface, SurfaceGeometry,
};
use ogeom_math::{Circle, Cone, Cylinder, Direction, Frame, Plane, Point, Vector};
use ogeom_topo::{Filter, Model, NodeData, Orientation, Shape, ShapeType, explore};

/// Where a blend sits on a solid: a straight edge and the two planar faces
/// meeting there, reduced to the numbers the wedge construction runs on.
#[derive(Debug, Clone)]
pub(crate) struct Seat {
    /// The edge's start, at its lower parameter.
    pub start: Point,
    /// The edge's end.
    pub end: Point,
    /// Unit direction from start to end.
    pub along: Vector,
    /// Outward unit normals of the two faces, in discovery order.
    pub normals: [Vector; 2],
    /// The two faces themselves, in the same order, so a caller naming a
    /// face can find which leg it owns.
    pub faces: [Shape; 2],
    /// Whether the edge is convex: material inside the dihedral, so a blend
    /// subtracts. A concave edge's blend adds, with every sign mirrored.
    pub convex: bool,
}

impl Seat {
    /// On face `i`, the unit direction perpendicular to the edge that walks
    /// away from the *other* face, into the material the blend cuts back
    /// along.
    pub fn leg(&self, i: usize, tol: Tolerances) -> OgeomResult<Vector> {
        let own = self.normals[i];
        let other = self.normals[1 - i];
        let mut t = own.cross(self.along);
        if t.dot(other) > 0.0 {
            t = -t;
        }
        let m = t.magnitude();
        if m <= tol.confusion() {
            ogeom_bail!(Construction, "a face is tangent to its own edge");
        }
        Ok(t / m)
    }
}

/// Whether `candidate` is the same edge occurrence as `edge`: the same node,
/// placed the same way in the world. Two references through different
/// location paths that compose to one placement are the same occurrence; the
/// same node re-instanced elsewhere (a prism's profile edge at both caps)
/// is not.
pub(crate) fn same_occurrence(
    model: &Model,
    candidate: &Shape,
    edge: &Shape,
    tol: Tolerances,
) -> bool {
    if candidate.node() != edge.node() {
        return false;
    }
    if candidate.is_same(edge) {
        return true;
    }
    let (Ok(a), Ok(b)) = (
        candidate.transform(model.datums()),
        edge.transform(model.datums()),
    ) else {
        return false;
    };
    use ogeom_math::Point;
    [
        Point::new(0.0, 0.0, 0.0),
        Point::new(1.0, 0.0, 0.0),
        Point::new(0.0, 1.0, 0.0),
        Point::new(0.0, 0.0, 1.0),
    ]
    .into_iter()
    .all(|p| a.apply(p).distance(b.apply(p)) <= tol.confusion())
}

/// A face's wires in its own sense, its outer boundary before its holes. A
/// face built here stores them so ([`Model::outer_wire`]), and a file may
/// list them in any order: the holes are read from the chart, and where it
/// does not tell them apart the stored order stands.
pub(crate) fn wires_outer_first(
    model: &Model,
    face: &Shape,
    tol: Tolerances,
) -> OgeomResult<Vec<Shape>> {
    let mut wires = model.children_of(face)?;
    match ogeom_algo::hole_wires(model, face, tol) {
        Ok(Some(holes)) => wires.sort_by_key(|w| holes.iter().any(|h| h.is_same(w))),
        Err(e @ ogeom_core::OgeomError::Cancelled) => return Err(e),
        // An area the integration does not settle, or a pcurve it cannot
        // read, tells nothing apart.
        Ok(None) | Err(_) => {}
    }
    Ok(wires)
}

/// An edge's 3D curve and range, placed in the world: the curve moved by
/// its own location and the occurrence's, the range carried with it where
/// a placement with a scale rescales the curve's parameter
/// ([`ogeom_algo::placed_edge_curve`]).
pub(crate) fn edge_curve(
    model: &Model,
    edge: &Shape,
    tol: Tolerances,
) -> OgeomResult<(Curve, (f64, f64))> {
    if model.node(edge).and_then(|n| n.data().as_edge()).is_none() {
        if model.node(edge).is_none() {
            ogeom_bail!(Dangling, "edge is not in this model");
        }
        ogeom_bail!(Construction, "expected an edge");
    }
    let Some(placed) = ogeom_algo::placed_edge_curve(model, edge, tol)? else {
        ogeom_bail!(Construction, "the edge has no curve to blend along");
    };
    Ok(placed)
}

/// A straight edge's line, placed in the world, as a point on it and its
/// unit direction; `None` for an edge with no curve or a curved one.
fn edge_line(model: &Model, edge: &Shape, tol: Tolerances) -> OgeomResult<Option<(Point, Vector)>> {
    let Some(data) = model.node(edge).and_then(|n| n.data().as_edge()) else {
        ogeom_bail!(Dangling, "edge is not in this model");
    };
    if data.curve3d().is_none() {
        return Ok(None);
    }
    let (Curve::Line(line), _) = edge_curve(model, edge, tol)? else {
        return Ok(None);
    };
    let axis = line.axis();
    Ok(Some((axis.location, axis.direction.vector())))
}

/// Whether every face of `solid` bounding `edge` is planar: the straight
/// seat's own forms speak only planes, and a straight edge on a curved
/// face (a ruling of a drum where it meets a wall) is the march's.
pub(crate) fn hosts_planar(
    model: &Model,
    solid: &Shape,
    edge: &Shape,
    tol: Tolerances,
) -> OgeomResult<bool> {
    for face in explore(model, solid, Filter::OfType(ShapeType::Face))? {
        let touches = explore(model, &face, Filter::OfType(ShapeType::Edge))?
            .iter()
            .any(|e| same_occurrence(model, e, edge, tol));
        if !touches {
            continue;
        }
        let planar = model
            .node(&face)
            .and_then(|n| n.data().as_face())
            .and_then(|d| model.geometry().surface(d.surface))
            .is_some_and(|s| matches!(s, SurfaceGeometry::Plane(_)));
        if !planar {
            return Ok(false);
        }
    }
    Ok(true)
}

/// `end`, a straight edge's end, slid back along `inward` to where its
/// vertex `(at, reach)` stands: the vertex's foot on the line, or where the
/// line meets one of `meeting` (the lines, as `(point, unit direction)`, of
/// the other straight edges of its faces leaving the vertex), whichever
/// lies furthest back. A meeting counts where it stands within `reach` of
/// the vertex and of `end`; the end moves only where the vertex stands
/// within `reach` of it and the line runs past the place found. `end`
/// itself otherwise.
fn slid_back(
    end: Point,
    inward: Vector,
    (at, reach): (Point, f64),
    meeting: &[(Point, Vector)],
    tol: Tolerances,
) -> Point {
    if end.distance(at) > reach {
        return end;
    }
    let mut overrun = (at - end).dot(inward);
    for &(through, along) in meeting {
        // Where the line comes nearest the other: on the face both lie
        // in, where they cross.
        let normal = inward.cross(along);
        let across = normal.dot(normal);
        if across <= tol.angular() * tol.angular() {
            continue;
        }
        let back = (through - end).cross(along).dot(normal) / across;
        if back.abs() <= reach && (end + inward * back).distance(at) <= reach {
            overrun = overrun.max(back);
        }
    }
    if overrun > 0.0 {
        end + inward * overrun
    } else {
        end
    }
}

/// Find the seat of a blend: the straight edge's ends and direction, and the
/// outward normals of the exactly two planar faces of `solid` meeting there.
///
/// Refuses tangent edges, which have no corner. Convexity is read from the
/// solid and carried in the seat: a convex edge's wedge subtracts, a
/// concave edge's adds, with every sign mirrored.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if the edge is
/// not straight, is not shared by exactly two planar faces of `solid`, or the
/// edge is tangent.
pub(crate) fn planar_seat(
    model: &Model,
    solid: &Shape,
    edge: &Shape,
    tol: Tolerances,
) -> OgeomResult<Seat> {
    let (curve, range) = edge_curve(model, edge, tol)?;
    let Curve::Line(_) = &curve else {
        ogeom_bail!(
            Construction,
            "blending a curved edge needs the marching blend machinery; this \
             is the straight-edge form"
        );
    };
    let mut start = curve.point_at(range.0, tol)?;
    let mut end = curve.point_at(range.1, tol)?;
    let along = (end - start) / start.distance(end);
    let vertices = ogeom_algo::edge_vertices(model, edge)?;
    let mut normals: Vec<Vector> = Vec::new();
    let mut faces: Vec<Shape> = Vec::new();
    // The lines of the other straight edges of the two faces leaving each
    // of the edge's vertices: where each face's boundary turns there.
    let mut meeting: [Vec<(Point, Vector)>; 2] = [Vec::new(), Vec::new()];
    for face in explore(model, solid, Filter::OfType(ShapeType::Face))? {
        let bounds = explore(model, &face, Filter::OfType(ShapeType::Edge))?;
        if !bounds.iter().any(|e| same_occurrence(model, e, edge, tol)) {
            continue;
        }
        if let Some((a, b)) = &vertices {
            for other in &bounds {
                if same_occurrence(model, other, edge, tol) {
                    continue;
                }
                let Some((p, q)) = ogeom_algo::edge_vertices(model, other)? else {
                    continue;
                };
                let leaves = [a, b].map(|v| {
                    same_occurrence(model, &p, v, tol) || same_occurrence(model, &q, v, tol)
                });
                if leaves == [false, false] {
                    continue;
                }
                let Some(line) = edge_line(model, other, tol)? else {
                    continue;
                };
                for (lines, leaves) in meeting.iter_mut().zip(leaves) {
                    if leaves {
                        lines.push(line);
                    }
                }
            }
        }
        let Some(node) = model.node(&face) else {
            ogeom_bail!(Dangling, "face is not in this model");
        };
        let NodeData::Face(data) = node.data() else {
            ogeom_bail!(Construction, "face node holds no face data");
        };
        let Some(SurfaceGeometry::Plane(plane)) = model.geometry().surface(data.surface) else {
            ogeom_bail!(
                Construction,
                "blending an edge of a curved face needs the marching blend \
                 machinery; this is the planar form"
            );
        };
        let placement = face.transform(model.datums())?;
        let mut normal = placement.apply_vector(plane.plane().normal().vector());
        if face.orientation() == ogeom_topo::Orientation::Reversed {
            normal = -normal;
        }
        normals.push(normal);
        faces.push(face);
    }
    if normals.len() != 2 {
        ogeom_bail!(
            Construction,
            "a blend needs an edge shared by exactly two faces, found {}",
            normals.len()
        );
    }
    // The edge ends where its vertices stand, which its line may run past
    // by up to their tolerance, and a vertex stands only within its
    // tolerance of the corner where each of the edge's faces turns: where
    // the line meets the next edge of that face's boundary. A blend's or a
    // chamfer's cap stands square to the edge at its end, and a cap past
    // the vertex's foot or past such a corner cuts into a neighbour's that
    // ends there, where the two meet flush. So an end is slid back along
    // the line by exactly the line's overrun of the furthest back of those
    // places, each within the vertex's tolerance; it leaves at most that
    // tolerance of material, rather than cutting into a neighbour. Each end
    // is paired with its own vertex, and where the two vertices'
    // tolerances span the whole edge, which vertex an end belongs to is not
    // known and neither end moves; no end moves by more than its vertex's
    // tolerance, so the two slides never meet.
    if let Some((a, b)) = &vertices {
        let stand = |v: &Shape| -> OgeomResult<(Point, f64)> {
            let Some(data) = model.node(v).and_then(|n| n.data().as_vertex()) else {
                ogeom_bail!(Dangling, "an edge's vertex is not in this model");
            };
            let at = v.transform(model.datums())?.apply(data.point);
            Ok((at, data.tolerance.get().max(tol.confusion())))
        };
        let (first, second) = (stand(a)?, stand(b)?);
        if !a.is_same(b) && start.distance(end) > first.1 + second.1 {
            let [at_first, at_second] = &meeting;
            let ((start_at, start_meets), (end_at, end_meets)) = if start.distance(first.0)
                + end.distance(second.0)
                <= start.distance(second.0) + end.distance(first.0)
            {
                ((first, at_first), (second, at_second))
            } else {
                ((second, at_second), (first, at_first))
            };
            start = slid_back(start, along, start_at, start_meets, tol);
            end = slid_back(end, -along, end_at, end_meets, tol);
        }
    }

    let mut seat = Seat {
        start,
        end,
        along,
        normals: [normals[0], normals[1]],
        faces: [faces[0].clone(), faces[1].clone()],
        convex: true,
    };
    // Convexity is read from the face itself, not derived from the normals:
    // the leg construction cannot answer it, because it *chooses* its side.
    // Which way the first face actually extends from the edge (sampled
    // against its own trim) leans behind the other face's plane on a convex
    // edge and in front of it on a concave one.
    let raw = {
        let t = normals[0].cross(along);
        let m = t.magnitude();
        if m <= tol.angular() {
            ogeom_bail!(Construction, "a face is tangent to its own edge");
        }
        t / m
    };
    let mid = curve.point_at(f64::midpoint(range.0, range.1), tol)?;
    let mut face_side: Option<Vector> = None;
    'scales: for scale in [1e-3, 1e-2, 5e-2] {
        let eps = start.distance(end) * scale;
        let deflection = ogeom_mesh::Deflection {
            chord: eps * 0.1,
            ..ogeom_mesh::Deflection::for_tolerances(tol)
        };
        for dir in [raw, -raw] {
            if crate::support::on_face_side(
                model,
                &seat.faces[0],
                mid + dir * eps,
                deflection,
                tol,
            )? {
                face_side = Some(dir);
                break 'scales;
            }
        }
    }
    let Some(extends) = face_side else {
        ogeom_bail!(
            Construction,
            "cannot read which way the edge's face extends; the face is \
             thinner than the probe can resolve"
        );
    };
    let lean = extends.dot(seat.normals[1]);
    if lean.abs() <= tol.angular() {
        ogeom_bail!(
            Construction,
            "the edge's faces are tangent; there is no corner to blend"
        );
    }
    seat.convex = lean < 0.0;
    Ok(seat)
}

/// Where a revolved blend sits: a circular rim shared by one perpendicular
/// planar cap and one coaxial wall, a cylinder or a cone, reduced to the
/// numbers the revolved wedge runs on.
///
/// Four seats, one parameterization. With `sigma` the wall's outward radial
/// sign and `tau` telling whether the wall extends away from the cap's
/// outward side, `tau` alone decides whether the wedge subtracts (the
/// external rim and the hole's rim, both convex) or fuses (the boss base and
/// the blind hole's floor, both concave). A cone's wall meets the cap at
/// other than a right angle, but its material angle stays between the two
/// straight lines of the meridian, so the four seats are the same.
pub(crate) struct RevolvedSeat {
    /// The rim's centre.
    pub centre: Point,
    /// The rim's radius, also the wall's there.
    pub radius: f64,
    /// How fast the wall's radius grows along `up`: zero for a cylinder,
    /// the tangent of a cone's half angle, signed, for a cone.
    pub slope: f64,
    /// The cap's outward unit normal.
    pub up: Vector,
    /// The rim frame's `x`, so every ring built on the seat shares a
    /// parameter origin.
    pub x_ref: Direction,
    /// The wall's outward radial sign: `+1` material inside, `-1` a bore.
    pub sigma: f64,
    /// `+1` when the wall extends away from the cap's outward side (the rim
    /// configurations) and `-1` alongside it, the concave seats.
    pub tau: f64,
    /// The planar cap.
    pub cap_face: Shape,
    /// The wall.
    pub wall_face: Shape,
    /// Whether the rims on the rim's circle (edges bounding walls on its
    /// cylinder) run its whole turn, in one piece or in several.
    pub closes: bool,
}

impl RevolvedSeat {
    /// Whether the wedge fuses rather than subtracts.
    pub const fn additive(&self) -> bool {
        self.tau < 0.0
    }

    /// A frame at `origin` sharing the seat's axis and parameter origin.
    pub fn frame_at(&self, origin: Point, tol: Tolerances) -> OgeomResult<Frame> {
        Frame::new(origin, Direction::new(self.up, tol)?, self.x_ref, tol)
    }

    /// The wall's radius at `height` along `up` from the rim.
    pub fn radius_at(&self, height: f64) -> f64 {
        self.slope.mul_add(height, self.radius)
    }

    /// The wall's own surface, charted from `lo` to `hi` along `up` from the
    /// rim, both sides of the stretch `held` it must hold, its angles
    /// counted from `x`. A cone's chart is kept clear of its apex: past the
    /// apex its radius would run negative.
    pub fn wall_surface(
        &self,
        (lo, hi): (f64, f64),
        held: (f64, f64),
        x: Direction,
        tol: Tolerances,
    ) -> OgeomResult<SurfaceGeometry> {
        let frame_at = |origin: Point| Frame::new(origin, Direction::new(self.up, tol)?, x, tol);
        if self.slope == 0.0 {
            let origin = self.centre + self.up * lo;
            return Ok(CylinderSurface::new(
                Cylinder::new(frame_at(origin)?, self.radius, tol)?,
                (0.0, hi - lo),
            )?
            .into());
        }
        let apex = -self.radius / self.slope;
        let (lo, hi) = if apex < held.0 {
            (lo.max(f64::midpoint(apex, held.0)), hi)
        } else if apex > held.1 {
            (lo, hi.min(f64::midpoint(apex, held.1)))
        } else {
            ogeom_bail!(
                Construction,
                "a revolved seat's wall comes to its apex within the blend"
            );
        };
        let origin = self.centre + self.up * lo;
        Ok(ConeSurface::new(
            Cone::new(
                frame_at(origin)?,
                self.radius_at(lo),
                self.slope.atan(),
                tol,
            )?,
            (0.0, hi - lo),
        )?
        .into())
    }

    /// Where a ball of `radius` rolling round the seat sits, in the
    /// meridian: `(rho, h)`, the distance off the axis and the height along
    /// `up` from the rim.
    ///
    /// The cap is the line `h = 0` and the wall the line `rho = R + s h`,
    /// its unit normal off the axis `(1, -s) / w` with `w = sqrt(1 + s²)`.
    /// The ball's centre stands a radius off the cap on the wall's side,
    /// `h = -tau r`, and a radius off the wall on the side `-sigma tau`
    /// (a cylinder's `R - sigma tau r`): `rho = R + s h - sigma tau r w`. It
    /// touches the cap straight along `tau up` from there and the wall
    /// along `sigma tau (1, -s) / w`, and its arc between the two turns
    /// through the angle whose cosine is their dot, `-sigma s / w`. That is
    /// a right angle on a cylinder, and less than a half turn on any cone.
    pub fn ball(&self, radius: f64) -> RevolvedBall {
        let s = self.slope;
        let w = s.hypot(1.0);
        let height = -self.tau * radius;
        let lean = self.sigma * self.tau * radius;
        let wall_height = height - lean * s / w;
        RevolvedBall {
            rho: lean.mul_add(-w, s.mul_add(height, self.radius)),
            height,
            wall_rho: self.radius_at(wall_height),
            wall_height,
            sweep: 1.0_f64.atan2(-self.sigma * s),
        }
    }

    /// A full ring on the seat's axis: radius `r` in the plane through
    /// `origin`.
    pub fn ring(
        &self,
        model: &mut Model,
        origin: Point,
        r: f64,
        tol: Tolerances,
    ) -> OgeomResult<Shape> {
        let circle = Circle::new(self.frame_at(origin, tol)?, r, tol)?;
        let curve = Curve::Circle(CircleCurve::new(circle));
        let domain = ogeom_geom::Curve3d::domain(&curve);
        Ok(make_edge(model, curve, domain, tol)?.shape)
    }
}

/// A rolling ball's place in a [`RevolvedSeat`], in the meridian:
/// [`RevolvedSeat::ball`].
#[derive(Debug, Clone, Copy)]
pub(crate) struct RevolvedBall {
    /// The centre's distance off the axis: the tube's major radius, and the
    /// radius of the ring the ball touches the cap along.
    pub rho: f64,
    /// The centre's height along `up` from the rim.
    pub height: f64,
    /// The radius of the ring the ball touches the wall along.
    pub wall_rho: f64,
    /// That ring's height along `up` from the rim.
    pub wall_height: f64,
    /// The angle the ball's arc turns through from the wall to the cap.
    pub sweep: f64,
}

/// Find a revolved blend's seat: the exactly one perpendicular planar cap and
/// one coaxial wall, a cylinder or a cone, meeting at a circular rim.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if the
/// rim's faces are not that pair, the rim lies on a cone's far nappe, or the
/// wall has no far ring to read its side from.
pub(crate) fn revolved_seat(
    model: &Model,
    solid: &Shape,
    edge: &Shape,
    rim: &CircleCurve,
    tol: Tolerances,
) -> OgeomResult<RevolvedSeat> {
    let rim_circle = rim.circle();
    let rim_centre = rim_circle.centre();
    let rim_radius = rim_circle.radius();
    let rim_axis = rim_circle.frame().z().vector();

    // The two faces at the rim: exactly one plane and one coaxial cylinder
    // or cone, the cone by its axis and how fast its radius grows along it.
    let mut cap: Option<(Shape, Vector)> = None;
    let mut wall: Option<(Shape, f64, Vector, f64)> = None;
    for face in explore(model, solid, Filter::OfType(ShapeType::Face))? {
        let touches = explore(model, &face, Filter::OfType(ShapeType::Edge))?
            .iter()
            .any(|e| same_occurrence(model, e, edge, tol));
        if !touches {
            continue;
        }
        let Some(node) = model.node(&face) else {
            ogeom_bail!(Dangling, "face is not in this model");
        };
        let NodeData::Face(data) = node.data() else {
            ogeom_bail!(Construction, "face node holds no face data");
        };
        let placement = face.transform(model.datums())?;
        let reversed = face.orientation() == Orientation::Reversed;
        match model.geometry().surface(data.surface) {
            Some(SurfaceGeometry::Plane(p)) => {
                let mut normal = placement.apply_vector(p.plane().normal().vector());
                if reversed {
                    normal = -normal;
                }
                if normal.cross(rim_axis).magnitude() > tol.angular()
                    || p.plane()
                        .distance_to(placement.inverse()?.apply(rim_centre))
                        > tol.confusion()
                {
                    ogeom_bail!(
                        Construction,
                        "the rim's cap is not the perpendicular plane through \
                         it; that seat needs the marching blend machinery"
                    );
                }
                cap = Some((face.clone(), normal));
            }
            Some(SurfaceGeometry::Cylinder(c)) => {
                let cyl = c.cylinder();
                let axis_point = placement.apply(cyl.frame().origin());
                let axis_z = placement.apply_vector(cyl.frame().z().vector());
                let off_axis = {
                    let to_rim = rim_centre - axis_point;
                    (to_rim - axis_z * to_rim.dot(axis_z)).magnitude()
                };
                if axis_z.cross(rim_axis).magnitude() > tol.angular()
                    || off_axis > tol.confusion()
                    || (cyl.radius() - rim_radius).abs() > tol.confusion()
                {
                    ogeom_bail!(
                        Construction,
                        "the rim's wall is not the coaxial cylinder through \
                         it; that seat needs the marching blend machinery"
                    );
                }
                let sigma = if reversed { -1.0 } else { 1.0 };
                wall = Some((face.clone(), sigma, axis_z, 0.0));
            }
            Some(SurfaceGeometry::Cone(c)) => {
                // A cone's natural normal points off its axis on the nappe
                // its reference radius stands on, as a cylinder's does; the
                // rim is taken there only.
                let cone = c.cone();
                let axis_point = placement.apply(cone.frame().origin());
                let axis_z = placement.apply_vector(cone.frame().z().vector());
                let to_rim = rim_centre - axis_point;
                let height = to_rim.dot(axis_z);
                let off_axis = (to_rim - axis_z * height).magnitude();
                if axis_z.cross(rim_axis).magnitude() > tol.angular()
                    || off_axis > tol.confusion()
                    || (cone.radius_at(height) - rim_radius).abs() > tol.confusion()
                {
                    ogeom_bail!(
                        Construction,
                        "the rim's wall is not the coaxial cone through it on \
                         its own nappe; that seat needs the marching blend \
                         machinery"
                    );
                }
                let sigma = if reversed { -1.0 } else { 1.0 };
                wall = Some((face.clone(), sigma, axis_z, cone.half_angle().tan()));
            }
            Some(_) => ogeom_bail!(
                Construction,
                "the rim meets a face that is neither plane nor cylinder nor \
                 cone; that seat needs the marching blend machinery"
            ),
            None => ogeom_bail!(Dangling, "face refers to a surface not in this model"),
        }
    }
    let (Some((cap_face, up_raw)), Some((wall_face, sigma, wall_axis, growth))) = (cap, wall)
    else {
        ogeom_bail!(
            Construction,
            "a revolved blend needs the edge shared by one planar cap and one \
             cylindrical or conical wall"
        );
    };
    let up = up_raw / up_raw.magnitude();
    let slope = growth * wall_axis.dot(up).signum();

    // Which side of the cap the wall extends: read at the edge itself, just
    // above and just below the cap's plane, where the wall stands on one
    // side only; a wall that runs on past the cap elsewhere (a boss standing
    // over a block's edge, its wall going down beside the block) stands on
    // both sides of the plane somewhere, so its far rings alone do not say.
    // Where the probes do not decide, the wall band's other ring does.
    // `tau` positive means away from the cap's outward side (the rim
    // configurations) and negative means alongside it, the concave seats.
    let local_tau = {
        let (curve, range) = edge_curve(model, edge, tol)?;
        let at = curve.point_at(f64::midpoint(range.0, range.1), tol)?;
        let eps = rim_radius * 1e-2;
        // Off the rim along the wall, which leans off `up` by `slope`.
        let radial = {
            let off = at - rim_centre;
            let off = off - up * off.dot(up);
            off / off.magnitude()
        };
        let deflection = ogeom_mesh::Deflection {
            chord: eps * 0.1,
            ..ogeom_mesh::Deflection::for_tolerances(tol)
        };
        let stands = |p: Point| -> OgeomResult<bool> {
            Ok(
                ogeom_algo::classify_on_face(model, &wall_face, p, deflection, tol)?
                    == ogeom_algo::Containment::In,
            )
        };
        let along = |height: f64| at + up * height + radial * (slope * height);
        match (stands(along(eps))?, stands(along(-eps))?) {
            (true, false) => Some(-1.0),
            (false, true) => Some(1.0),
            _ => None,
        }
    };
    let tau = if let Some(tau) = local_tau {
        tau
    } else {
        let mut side = None;
        for e in explore(model, &wall_face, Filter::OfType(ShapeType::Edge))? {
            if same_occurrence(model, &e, edge, tol) {
                continue;
            }
            // Any circular edge of the wall at another height says which
            // side the wall extends: whether the ring survives as one
            // closed edge or as the arcs a boolean rebuilt it into.
            let Ok((curve, _)) = edge_curve(model, &e, tol) else {
                continue;
            };
            let Curve::Circle(c) = curve else {
                continue;
            };
            let lean = (c.circle().centre() - rim_centre).dot(up);
            if lean.abs() > tol.confusion() * 10.0 {
                side = Some(lean);
                break;
            }
        }
        let Some(lean) = side else {
            ogeom_bail!(
                Construction,
                "the rim's wall has no far ring to read its side from; the \
                 partial seat needs the marching blend machinery"
            );
        };
        if lean < 0.0 { 1.0 } else { -1.0 }
    };

    let frame = Frame::new(
        rim_centre,
        Direction::new(up, tol)?,
        rim_circle.frame().x(),
        tol,
    )?;
    let closes = circle_covered(model, solid, &rim_circle, &frame, tol)?;
    Ok(RevolvedSeat {
        centre: rim_centre,
        radius: rim_radius,
        slope,
        up,
        x_ref: rim_circle.frame().x(),
        sigma,
        tau,
        cap_face,
        wall_face,
        closes,
    })
}

/// Whether the rims on `circle` run its whole turn between them: the
/// edges of `solid` on the circle that bound a wall on a cylinder or cone
/// through the circle about its axis, each edge's arc taken as angles about
/// `frame`, whose origin is the circle's centre, and no gap left between
/// them round the turn.
/// An edge on the circle between two faces of the cap's plane (where a
/// drum's top meets a neck fused onto it) is no rim.
fn circle_covered(
    model: &Model,
    solid: &Shape,
    circle: &Circle,
    frame: &Frame,
    tol: Tolerances,
) -> OgeomResult<bool> {
    let reach = tol.confusion() * 100.0;
    let axis = circle.frame().z().vector();
    let mut on_walls: Vec<Shape> = Vec::new();
    for face in ogeom_topo::explore_unique(model, solid, ShapeType::Face)? {
        // The wall's frame, its radius in the frame's plane, and how fast
        // that grows along the frame's axis.
        let (wall_frame, radius, growth) = match model
            .node(&face)
            .and_then(|n| n.data().as_face())
            .and_then(|d| model.geometry().surface(d.surface))
        {
            Some(SurfaceGeometry::Cylinder(c)) => {
                (c.cylinder().frame(), c.cylinder().radius(), 0.0)
            }
            Some(SurfaceGeometry::Cone(c)) => {
                let cone = c.cone();
                (
                    cone.frame(),
                    cone.reference_radius(),
                    cone.half_angle().tan(),
                )
            }
            _ => continue,
        };
        let placement = face.transform(model.datums())?;
        let axis_point = placement.apply(wall_frame.origin());
        let axis_z = placement.apply_vector(wall_frame.z().vector());
        let to_centre = circle.centre() - axis_point;
        let height = to_centre.dot(axis_z);
        let off_axis = (to_centre - axis_z * height).magnitude();
        if axis_z.cross(axis).magnitude() <= tol.angular()
            && off_axis <= reach
            && (growth.mul_add(height, radius) - circle.radius()).abs() <= reach
        {
            on_walls.extend(ogeom_topo::explore_unique(model, &face, ShapeType::Edge)?);
        }
    }
    edges_cover(model, on_walls, circle, frame, tol)
}

/// Whether the arcs of `edges` on `circle` run its whole turn between
/// them, each edge's arc taken as angles about `frame`, whose origin is the
/// circle's centre; edges off the circle are passed over.
pub(crate) fn edges_cover(
    model: &Model,
    edges: Vec<Shape>,
    circle: &Circle,
    frame: &Frame,
    tol: Tolerances,
) -> OgeomResult<bool> {
    use core::f64::consts::TAU;
    let reach = tol.confusion() * 100.0;
    let angle_of = |p: Point| {
        let local = frame.to_local(p);
        local.y.atan2(local.x)
    };
    // Each arc as its start and its sweep, turning positively about the
    // frame's axis.
    let mut arcs: Vec<(f64, f64)> = Vec::new();
    for edge in edges {
        let Ok((Curve::Circle(c), range)) = edge_curve(model, &edge, tol) else {
            continue;
        };
        let c = c.circle();
        if c.centre().distance(circle.centre()) > reach
            || (c.radius() - circle.radius()).abs() > reach
            || c.frame()
                .z()
                .vector()
                .cross(circle.frame().z().vector())
                .magnitude()
                > tol.angular()
        {
            continue;
        }
        if ogeom_algo::edge_vertices(model, &edge)?.is_some_and(|(a, b)| a.is_same(&b)) {
            return Ok(true);
        }
        let curve = Curve::Circle(CircleCurve::new(c));
        let [a0, am, a1] = [range.0, f64::midpoint(range.0, range.1), range.1]
            .map(|t| curve.point_at(t, tol).map(angle_of));
        let (a0, am, a1) = (a0?, am?, a1?);
        let (to_mid, to_end) = ((am - a0).rem_euclid(TAU), (a1 - a0).rem_euclid(TAU));
        arcs.push(if to_mid <= to_end {
            (a0.rem_euclid(TAU), to_end)
        } else {
            (a1.rem_euclid(TAU), (a0 - a1).rem_euclid(TAU))
        });
    }
    if arcs.is_empty() {
        return Ok(false);
    }
    arcs.sort_by(|a, b| a.0.total_cmp(&b.0));
    let slack = tol.confusion() * 1e3 / circle.radius();
    let first = arcs[0].0;
    let mut covered = first;
    for (start, sweep) in arcs {
        if start > covered + slack {
            return Ok(false);
        }
        covered = covered.max(start + sweep);
    }
    Ok(covered >= first + TAU - slack)
}

/// Whether a blend along an open arc of a rim must run the whole turn.
///
/// An open arc is two different seats: a piece a boolean split off a full
/// rim, whose blend must run the whole turn, or a rim that genuinely stops,
/// a stadium's rounded end or a rounded corner. The solid's edges on the
/// rim's circle answer first: a rim that stops leaves a gap between them
/// somewhere round the turn. The two faces answer then: the rim goes on
/// round the arc's complement only where the wall stands just below it and
/// the cap lies just beside it, on the cap's own side of the rim. A wall
/// that carries on past where the cap ends (a boss standing over the edge
/// of a block) holds no rim there.
pub(crate) fn runs_whole_turn(
    model: &Model,
    seat: &RevolvedSeat,
    arc: &CircleCurve,
    range: (f64, f64),
    tol: Tolerances,
) -> OgeomResult<bool> {
    use ogeom_geom::Curve3d as _;
    if !seat.closes {
        return Ok(false);
    }
    let frame = seat.frame_at(seat.centre, tol)?;
    let angle_of = |t: f64| -> OgeomResult<f64> {
        let local = frame.to_local(arc.point_at(t, tol)?);
        Ok(local.y.atan2(local.x))
    };
    // The arc's own middle: which way round it runs about the seat's axis
    // depends on whether the cap faces along the circle's normal or against
    // it, and the parameter's middle is the arc's middle either way.
    let mid = angle_of(f64::midpoint(range.0, range.1))?;
    let complement = mid + core::f64::consts::PI;
    let dir = frame.x().vector() * complement.cos() + frame.y().vector() * complement.sin();
    let eps = seat.radius * 1e-2;
    let probe = seat.centre + dir * seat.radius_at(-seat.tau * eps) - seat.up * (seat.tau * eps);
    let deflection = ogeom_mesh::Deflection {
        chord: eps * 0.1,
        ..ogeom_mesh::Deflection::for_tolerances(tol)
    };
    if ogeom_algo::classify_on_face(model, &seat.wall_face, probe, deflection, tol)?
        != ogeom_algo::Containment::In
    {
        return Ok(false);
    }
    // The cap lies inside the rim where the material is inside the wall and
    // the wall runs away from the cap's outward side, or where both are
    // turned; outside it otherwise.
    let outward = -seat.sigma * seat.tau;
    let beside = seat.centre + dir * (seat.radius + outward * eps);
    Ok(
        ogeom_algo::classify_on_face(model, &seat.cap_face, beside, deflection, tol)?
            == ogeom_algo::Containment::In,
    )
}

/// The flanks every revolved wedge shares: the band of the wall down to the
/// tangency ring, the annulus of the cap out to its own, and the three rings
/// bounding them. Only the face between the two tangency rings differs:
/// a quarter-tube for the fillet, a cone for the chamfer.
pub(crate) struct RevolvedFlanks {
    /// The band of the wall between the rim and `wall_ring`.
    pub wall_band: Shape,
    /// The annulus of the cap between the rim and `cap_ring`.
    pub annulus: Shape,
    /// The tangency ring on the wall, `wall_depth` from the cap's plane.
    pub wall_ring: Shape,
    /// The tangency ring on the cap, at radius `cap_rho`.
    pub cap_ring: Shape,
}

/// Build the flanks: legs down the wall to `wall_depth` from the cap's
/// plane and in to `cap_rho` along the cap, each coincident with the solid's own face, aligned when
/// subtracting and opposed when fusing, which is what the melt needs.
pub(crate) fn revolved_flanks(
    model: &mut Model,
    seat: &RevolvedSeat,
    wall_depth: f64,
    cap_rho: f64,
    tol: Tolerances,
) -> OgeomResult<RevolvedFlanks> {
    let wall_height = -seat.tau * wall_depth;
    let wall_level = seat.centre + seat.up * wall_height;
    let apex_ring = seat.ring(model, seat.centre, seat.radius, tol)?;
    let wall_ring = seat.ring(model, wall_level, seat.radius_at(wall_height), tol)?;
    let cap_ring = seat.ring(model, seat.centre, cap_rho, tol)?;

    let wall_band = {
        let surface = seat.wall_surface(
            (-(wall_depth + 1.0), wall_depth + 1.0),
            (wall_height.min(0.0), wall_height.max(0.0)),
            seat.x_ref,
            tol,
        )?;
        let band = make_revolution_band(model, &surface, &wall_ring, &apex_ring, tol)?;
        if seat.sigma * seat.tau < 0.0 {
            band.reversed()
        } else {
            band
        }
    };

    let annulus = revolved_annulus(
        model,
        seat.centre,
        seat.up,
        seat.tau,
        (seat.radius, cap_rho),
        (seat.radius + wall_depth + cap_rho) * 2.0,
        (&apex_ring, &cap_ring),
        tol,
    )?;

    Ok(RevolvedFlanks {
        wall_band,
        annulus,
        wall_ring,
        cap_ring,
    })
}

/// The annulus of a revolved wedge's cap: the plane through `centre`
/// square to `up` between the rim of radius `radii.0` and the contact ring
/// of radius `radii.1`, both rings given, facing `up * tau`, its chart
/// reaching `reach` each way.
#[allow(
    clippy::too_many_arguments,
    reason = "the seat's parts, read by two seats"
)]
pub(crate) fn revolved_annulus(
    model: &mut Model,
    centre: Point,
    up: Vector,
    tau: f64,
    (radius, cap_rho): (f64, f64),
    reach: f64,
    (apex_ring, cap_ring): (&Shape, &Shape),
    tol: Tolerances,
) -> OgeomResult<Shape> {
    let plane = Plane::through(centre, Direction::new(up * tau, tol)?);
    let surface: SurfaceGeometry =
        PlaneSurface::over(plane, (-reach, reach), (-reach, reach))?.into();
    // Both rings turn about `up`. The wider is the outer boundary and
    // turns positively about the face's normal, the narrower the hole
    // and turns against it, so the face keeps itself on their left.
    let (wide, narrow) = if cap_rho > radius {
        (cap_ring, apex_ring)
    } else {
        (apex_ring, cap_ring)
    };
    let with_normal = tau > 0.0;
    let turned = |ring: &Shape, positive: bool| {
        if positive == with_normal {
            ring.clone()
        } else {
            ring.reversed()
        }
    };
    let outer = ogeom_algo::make_wire(model, &[turned(wide, true)], tol)?.shape;
    let inner = ogeom_algo::make_wire(model, &[turned(narrow, false)], tol)?.shape;
    let face = ogeom_algo::make_face(model, surface.clone(), &[outer, inner], tol)?.shape;
    let surface_id = {
        let Some(node) = model.node(&face) else {
            ogeom_bail!(Dangling, "the face just built is not in this model");
        };
        let NodeData::Face(data) = node.data() else {
            ogeom_bail!(Construction, "the face holds no face data");
        };
        data.surface
    };
    for pedge in explore(model, &face, Filter::OfType(ShapeType::Edge))? {
        let (curve, prange) = edge_curve(model, &pedge, tol)?;
        let Some(pcurve) = ogeom_intersect::exact_pcurve_of(&curve, &surface, tol) else {
            ogeom_bail!(
                Construction,
                "an annulus edge has no closed-form pcurve on its plane"
            );
        };
        ogeom_algo::attach_pcurve(
            model,
            &pedge,
            pcurve,
            surface_id,
            ogeom_topo::Location::identity(),
            prange,
        )?;
    }
    Ok(face)
}

/// Whether `probe` sits strictly inside the face's trim.
pub(crate) fn on_face_side(
    model: &Model,
    face: &Shape,
    probe: ogeom_math::Point,
    deflection: ogeom_mesh::Deflection,
    tol: Tolerances,
) -> OgeomResult<bool> {
    Ok(
        ogeom_algo::classify_on_face(model, face, probe, deflection, tol)?
            == ogeom_algo::Containment::In,
    )
}

/// An edge along the segment from `from` to `to`, parameterized by arc
/// length, joining two existing vertices.
///
/// A wire chains through shared vertex *objects*, not through coincident
/// coordinates, which is why this takes the vertices and not just the
/// points.
pub(crate) fn segment_between(
    model: &mut Model,
    from: (&Shape, Point),
    to: (&Shape, Point),
    tol: Tolerances,
) -> OgeomResult<Shape> {
    let line = LineCurve::segment(from.1, to.1, tol)?;
    let curve = Curve::Line(line);
    let domain = curve.domain();
    Ok(make_edge_between(model, curve, domain, from.0, to.0, tol)?.shape)
}

/// A face on `surface` bounded by `edges` in traversal order, with an exact
/// same-parameter pcurve attached to every edge.
///
/// [`ogeom_algo::make_face_with_pcurves`] with one wire: the blend keeps this
/// thin name because every wedge face is a single loop.
pub(crate) fn face_from_edges(
    model: &mut Model,
    surface: SurfaceGeometry,
    edges: &[Shape],
    tol: Tolerances,
) -> OgeomResult<Shape> {
    Ok(ogeom_algo::make_face_with_pcurves(model, surface, &[edges.to_vec()], tol)?.shape)
}

/// Record every face of `built`'s result that no face of `solid` reaches
/// through its history as generated from `edge`: a blend or bevel face
/// comes from the tool the boolean took it from, and the edge it replaces
/// is where a caller naming faces through the operation finds it.
pub(crate) fn credit_new_faces(
    model: &Model,
    solid: &Shape,
    edge: &Shape,
    built: &mut ogeom_algo::Built,
) -> OgeomResult<()> {
    // A wedge set aside for later leaves the solid as it was: nothing new.
    if built.shape.is_same(solid) {
        return Ok(());
    }
    let inputs = ogeom_topo::explore_unique(model, solid, ShapeType::Face)?;
    for face in ogeom_topo::explore_unique(model, &built.shape, ShapeType::Face)? {
        let reached = inputs.iter().any(|g| {
            built
                .history
                .modified(g)
                .iter()
                .chain(built.history.generated(g))
                .any(|x| x.is_same(&face))
        });
        if !reached {
            built.history.generate(edge, face);
        }
    }
    Ok(())
}

/// The solid's boundary, prepared to say whether a rolling ball's centre
/// still stands in the material, as a seat running out past its edge's end
/// asks at a few points near that end.
///
/// The boundary answers against the true surfaces, and a face's trimming
/// rings are drawn only when a probe or its ray comes near the face, so
/// the cost follows the faces near the probe rather than the whole solid.
pub(crate) fn material_probe(
    model: &Model,
    solid: &Shape,
    tol: Tolerances,
) -> OgeomResult<ogeom_algo::SolidBoundary> {
    ogeom_algo::SolidBoundary::of(model, solid, tol.confusion() * 1e4, tol)
}

/// [`material_probe`] built the first time a seat's run-out asks, and
/// kept for the rest of that seat. A shape that bounds no inside (an open
/// shell) has no probe, and a seat on it does not run out.
#[derive(Default)]
pub(crate) struct LazyProbe(Option<Option<ogeom_algo::SolidBoundary>>);

impl LazyProbe {
    /// The probe of `solid`, or `None` where it bounds no inside.
    pub(crate) fn get(
        &mut self,
        model: &Model,
        solid: &Shape,
        tol: Tolerances,
    ) -> OgeomResult<Option<&ogeom_algo::SolidBoundary>> {
        if self.0.is_none() {
            self.0 = Some(match material_probe(model, solid, tol) {
                Ok(probe) => Some(probe),
                Err(ogeom_core::OgeomError::Construction(_)) => None,
                Err(e) => return Err(e),
            });
        }
        Ok(self.0.as_ref().and_then(Option::as_ref))
    }
}

/// The faces of `solid` following the crease of `edge` at its end `at`:
/// the faces other than `hosts` meeting the edge's vertex there.
pub(crate) fn following_faces(
    model: &Model,
    solid: &Shape,
    edge: &Shape,
    hosts: [&Shape; 2],
    at: Point,
) -> OgeomResult<Option<Vec<Shape>>> {
    let Some((a, b)) = ogeom_algo::edge_vertices(model, edge)? else {
        return Ok(None);
    };
    let point_of = |v: &Shape| -> OgeomResult<Point> {
        let Some(data) = model.node(v).and_then(|n| n.data().as_vertex()) else {
            ogeom_bail!(Dangling, "an edge's vertex is not in this model");
        };
        Ok(v.transform(model.datums())?.apply(data.point))
    };
    let vertex = if point_of(&a)?.distance(at) <= point_of(&b)?.distance(at) {
        a
    } else {
        b
    };
    let mut following: Vec<Shape> = Vec::new();
    for face in explore(model, solid, Filter::OfType(ShapeType::Face))? {
        if hosts.iter().any(|h| h.is_same(&face)) {
            continue;
        }
        let meets = explore(model, &face, Filter::OfType(ShapeType::Vertex))?
            .iter()
            .any(|v| v.is_same(&vertex));
        if meets {
            following.push(face);
        }
    }
    Ok(Some(following))
}

/// The faces of `solid` following the crease of `edge` at its end `at`:
/// the faces other than `hosts` meeting the edge's vertex there, each a
/// plane as a point on it and its outward unit normal. `None` where one of
/// them is not a plane, or none follows.
pub(crate) fn following_planes(
    model: &Model,
    solid: &Shape,
    edge: &Shape,
    hosts: [&Shape; 2],
    at: Point,
) -> OgeomResult<Option<Vec<(Shape, Point, Vector)>>> {
    let Some(faces) = following_faces(model, solid, edge, hosts, at)? else {
        return Ok(None);
    };
    let mut following: Vec<(Shape, Point, Vector)> = Vec::new();
    for face in faces {
        let Some(SurfaceGeometry::Plane(plane)) = model
            .node(&face)
            .and_then(|n| n.data().as_face())
            .and_then(|d| model.geometry().surface(d.surface))
        else {
            return Ok(None);
        };
        let placement = face.transform(model.datums())?;
        let origin = placement.apply(plane.plane().origin());
        let mut normal = placement.apply_vector(plane.plane().normal().vector());
        if face.orientation() == Orientation::Reversed {
            normal = -normal;
        }
        following.push((face, origin, normal));
    }
    Ok((!following.is_empty()).then_some(following))
}

/// How a face following a crease at its end bounds the material there.
#[derive(Clone, Copy, Debug)]
pub(crate) enum EndFace {
    /// A plane, as a point on it and its outward unit normal.
    Plane(Point, Vector),
    /// A cylinder: its axis, its radius, and whether the material lies
    /// inside it.
    Drum(ogeom_math::Axis, f64, bool),
    /// A sphere: its centre, its radius, and whether the material lies
    /// inside it.
    Ball(Point, f64, bool),
}

impl EndFace {
    /// The face's outward unit normal at `p`, a point on it.
    pub(crate) fn normal_at(self, p: Point) -> Vector {
        match self {
            Self::Plane(_, normal) => normal,
            Self::Drum(axis, _, inside) => {
                let up = axis.direction.vector();
                let off = p - axis.location;
                let radial = off - up * off.dot(up);
                let unit = radial / radial.magnitude();
                if inside { unit } else { -unit }
            }
            Self::Ball(centre, _, inside) => {
                let off = p - centre;
                let unit = off / off.magnitude();
                if inside { unit } else { -unit }
            }
        }
    }

    /// How far from `p` along the unit `dir` the material this face bounds
    /// ends: where the line leaves the plane's, the cylinder's or the
    /// sphere's material side. `None` where the line never does, or the material does not
    /// lie ahead.
    pub(crate) fn exit(self, p: Point, dir: Vector) -> Option<f64> {
        match self {
            Self::Plane(origin, normal) => {
                let rate = normal.dot(dir);
                (rate > 0.0).then(|| (origin - p).dot(normal) / rate)
            }
            Self::Drum(axis, radius, inside) => {
                let up = axis.direction.vector();
                let off = p - axis.location;
                let q = off - up * off.dot(up);
                let d = dir - up * dir.dot(up);
                let a = d.dot(d);
                if a <= f64::EPSILON {
                    return None;
                }
                let b = q.dot(d);
                let c = radius.mul_add(-radius, q.dot(q));
                let disc = b.mul_add(b, -a * c);
                if disc < 0.0 {
                    return None;
                }
                let root = disc.sqrt();
                // Inside, the line leaves through the far crossing; outside,
                // the material ends where the line enters the cylinder.
                Some(if inside {
                    (root - b) / a
                } else {
                    (-b - root) / a
                })
            }
            Self::Ball(centre, radius, inside) => {
                let q = p - centre;
                let b = q.dot(dir);
                let c = radius.mul_add(-radius, q.dot(q));
                let disc = b.mul_add(b, -c);
                if disc < 0.0 {
                    return None;
                }
                let root = disc.sqrt();
                Some(if inside { root - b } else { -b - root })
            }
        }
    }
}

/// The faces of `solid` following the crease of `edge` at its end `at`,
/// as [`following_planes`], each a plane, a cylinder or a sphere. `None`
/// where one of them is none of these, or none follows.
pub(crate) fn following_ends(
    model: &Model,
    solid: &Shape,
    edge: &Shape,
    hosts: [&Shape; 2],
    at: Point,
    tol: Tolerances,
) -> OgeomResult<Option<Vec<(Shape, EndFace)>>> {
    use ogeom_geom::Transformable as _;
    let Some(faces) = following_faces(model, solid, edge, hosts, at)? else {
        return Ok(None);
    };
    let mut following = Vec::new();
    for face in faces {
        let Some(surface) = model
            .node(&face)
            .and_then(|n| n.data().as_face())
            .and_then(|d| model.geometry().surface(d.surface))
        else {
            return Ok(None);
        };
        let placed = surface
            .clone()
            .transformed(&face.transform(model.datums())?, tol)?;
        let reversed = face.orientation() == Orientation::Reversed;
        let end = match placed {
            SurfaceGeometry::Plane(p) => {
                let normal = p.plane().normal().vector();
                EndFace::Plane(p.plane().origin(), if reversed { -normal } else { normal })
            }
            SurfaceGeometry::Cylinder(c) => {
                EndFace::Drum(c.cylinder().axis(), c.cylinder().radius(), !reversed)
            }
            SurfaceGeometry::Sphere(s) => {
                EndFace::Ball(s.sphere().centre(), s.sphere().radius(), !reversed)
            }
            _ => return Ok(None),
        };
        following.push((face, end));
    }
    Ok((!following.is_empty()).then_some(following))
}

/// The plane of the face a straight crease runs into at its end `at`,
/// leaving it along `outward`: the one face following the crease there,
/// planar, and turned against `outward`, so its material overhangs the
/// crease's corner (a rib running up under a slanted roof). A band along
/// the crease is trimmed by that plane, or it cuts into what the face
/// bounds. The plane comes as a point on it and its outward unit normal.
pub(crate) fn overhang_at(
    model: &Model,
    solid: &Shape,
    edge: &Shape,
    hosts: [&Shape; 2],
    at: Point,
    outward: Vector,
    tol: Tolerances,
) -> OgeomResult<Option<(Point, Vector)>> {
    let Some(following) = following_planes(model, solid, edge, hosts, at)? else {
        return Ok(None);
    };
    let [(_, origin, normal)] = following.as_slice() else {
        return Ok(None);
    };
    Ok((outward.dot(*normal) < -tol.angular()).then_some((*origin, *normal)))
}

/// A blend's wedge set aside to be applied with others in one boolean.
pub(crate) struct Wedge {
    /// The wedge as a solid.
    pub(crate) solid: Shape,
    /// Fused on (a concave edge) rather than cut away.
    pub(crate) additive: bool,
    /// The edges it rounds: one, or two whose bands it joins.
    pub(crate) edges: Vec<Shape>,
    /// What the blend is refused as when the boolean cannot apply the
    /// wedge, where its builder knows a contact the melt does not resolve.
    pub(crate) melt_refusal: Option<&'static str>,
    /// Faces of the wedge credited to an edge other than the one it is set
    /// aside with: a wedge joining two bands credits each band's faces to
    /// its own edge.
    pub(crate) credit: Vec<(Shape, Shape)>,
}

/// Name the refusal the wedge last set aside is refused as, should the
/// boolean fail to apply it. Nothing when no caller is collecting.
pub(crate) fn note_melt_refusal(refusal: &'static str) {
    WEDGES.with(|held| {
        if let Some(last) = held.borrow_mut().as_mut().and_then(|w| w.last_mut()) {
            last.melt_refusal = Some(refusal);
        }
    });
}

thread_local! {
    /// Where [`apply_wedge`] sets its wedge aside, while a caller collects.
    static WEDGES: std::cell::RefCell<Option<Vec<Wedge>>> = const { std::cell::RefCell::new(None) };
}

/// Run `f` with every wedge [`apply_wedge`] builds set aside rather than
/// applied, and hand the wedges back with its result.
pub(crate) fn collecting_wedges<T>(f: impl FnOnce() -> T) -> (T, Vec<Wedge>) {
    struct Restore(Option<Vec<Wedge>>);
    impl Drop for Restore {
        fn drop(&mut self) {
            let outer = self.0.take();
            WEDGES.with(|held| *held.borrow_mut() = outer);
        }
    }
    let outer = WEDGES.with(|held| held.borrow_mut().replace(Vec::new()));
    let restore = Restore(outer);
    let out = f();
    let wedges = WEDGES
        .with(|held| held.borrow_mut().take())
        .unwrap_or_default();
    drop(restore);
    (out, wedges)
}

/// Where a strip builder hands its wedge, unapplied: the engine's list of
/// tools, which it applies in one boolean each. `None` applies the wedge.
pub(crate) type Aside<'a> = Option<&'a core::cell::RefCell<Vec<Wedge>>>;

/// Sew the wedge's faces, demand a closed shell, and set it `aside` as a
/// tool for `edge`, the solid unchanged but `edge` gone from its history;
/// with no sink, apply it as [`apply_wedge`] does.
pub(crate) fn finish_wedge(
    model: &mut Model,
    solid: &Shape,
    edge: Option<&Shape>,
    faces: &[Shape],
    additive: bool,
    aside: Aside<'_>,
    tol: Tolerances,
) -> OgeomResult<ogeom_algo::Built> {
    if aside.is_none() {
        return apply_wedge(model, solid, edge, faces, additive, tol);
    }
    let wedge = wedge_solid(model, faces, true, tol)?;
    finish_wedge_solid(model, solid, edge, &wedge, additive, aside, tol)
}

/// [`finish_wedge`] for a wedge already sewn into a solid.
pub(crate) fn finish_wedge_solid(
    model: &mut Model,
    solid: &Shape,
    edge: Option<&Shape>,
    wedge: &Shape,
    additive: bool,
    aside: Aside<'_>,
    tol: Tolerances,
) -> OgeomResult<ogeom_algo::Built> {
    let Some(aside) = aside else {
        return apply_wedge_solid(model, solid, edge, wedge, additive, tol);
    };
    aside.borrow_mut().push(Wedge {
        solid: wedge.clone(),
        additive,
        edges: edge.into_iter().cloned().collect(),
        melt_refusal: None,
        credit: Vec::new(),
    });
    let mut history = ogeom_algo::History::new();
    if let Some(edge) = edge {
        history.delete(edge);
    }
    Ok(ogeom_algo::Built::new(solid.clone(), history))
}

/// Name the refusal the wedge last set `aside` is refused as, should the
/// boolean fail to apply it; with no sink, as [`note_melt_refusal`].
pub(crate) fn note_melt_refusal_in(aside: Aside<'_>, refusal: &'static str) {
    match aside {
        Some(aside) => {
            if let Some(last) = aside.borrow_mut().last_mut() {
                last.melt_refusal = Some(refusal);
            }
        }
        None => note_melt_refusal(refusal),
    }
}

/// Sew the wedge's faces, demand a closed shell, and apply it to the solid:
/// subtracted on a convex edge, fused on a concave one. Either way the
/// history reads the same truth: the edge the blend replaces is gone.
pub(crate) fn apply_wedge(
    model: &mut Model,
    solid: &Shape,
    edge: Option<&Shape>,
    faces: &[Shape],
    additive: bool,
    tol: Tolerances,
) -> OgeomResult<ogeom_algo::Built> {
    let wedge = wedge_solid(model, faces, true, tol)?;
    apply_wedge_solid(model, solid, edge, &wedge, additive, tol)
}

/// Sew the wedge's faces into a solid, demanding a closed shell.
///
/// `fitted` says whether any of the faces' pcurves may be fitted, which
/// stands off its edge between its samples: every edge of such a wedge
/// states what its pcurves measure along it before the boolean reads it.
/// A wedge whose every pcurve is its edge's closed-form image stands
/// within rounding of its edges, under any tolerance an edge states, and
/// has nothing to measure.
pub(crate) fn wedge_solid(
    model: &mut Model,
    faces: &[Shape],
    fitted: bool,
    tol: Tolerances,
) -> OgeomResult<Shape> {
    let sewn = ogeom_algo::sew(model, faces, tol)?;
    if sewn.shells.len() != 1 || !ogeom_algo::is_shell_closed(model, &sewn.shells[0])? {
        ogeom_bail!(Construction, "the blend wedge did not close");
    }
    if fitted {
        ogeom_algo::state_pcurve_gaps(model, &sewn.shells[0], tol)?;
    }
    // Put together raw: a wedge is oriented by construction, and asks no
    // mesh to say which way it faces.
    model.add_solid(std::slice::from_ref(&sewn.shells[0]))
}

/// The wedge with what lies behind a plane cut away: the plane as a point
/// on it and its outward unit normal, the part of the wedge on the
/// normal's back side within `span` of `origin` gone.
pub(crate) fn trimmed_wedge(
    model: &mut Model,
    wedge: &Shape,
    (origin, normal): (Point, Vector),
    span: f64,
    tol: Tolerances,
) -> OgeomResult<Shape> {
    let inward = Direction::new(-normal, tol)?;
    let across = {
        let x = if normal.x.abs() < 0.9 {
            Vector::new(1.0, 0.0, 0.0)
        } else {
            Vector::new(0.0, 1.0, 0.0)
        };
        Direction::new(x - normal * x.dot(normal), tol)?
    };
    let frame = Frame::new(origin, inward, across, tol)?;
    let corner = origin - (frame.x().vector() + frame.y().vector()) * span;
    let behind = ogeom_algo::make_box(
        model,
        Frame::new(corner, inward, across, tol)?,
        (span * 2.0, span * 2.0, span * 2.0),
        tol,
    )?
    .shape;
    let cut = ogeom_bool::cut(model, wedge, &behind, tol)?.shape;
    let solids = explore(model, &cut, Filter::OfType(ShapeType::Solid))?;
    let [solid] = solids.as_slice() else {
        ogeom_bail!(Construction, "the blend wedge trimmed by a face fell apart");
    };
    Ok(solid.clone())
}

/// `wedge` less what lies off the material side of the cylinder `drum`:
/// kept within it where the material lies inside, outside it otherwise.
/// The cylinder is taken `span` long either way along its axis from the
/// foot of the wedge's bounds' centre.
pub(crate) fn trimmed_by_drum(
    model: &mut Model,
    wedge: &Shape,
    drum: EndFace,
    span: f64,
    tol: Tolerances,
) -> OgeomResult<Shape> {
    let EndFace::Drum(axis, radius, inside) = drum else {
        ogeom_bail!(
            Construction,
            "a wedge trimmed by a cylinder needs a cylinder"
        );
    };
    let up = axis.direction.vector();
    let Some(centre) = ogeom_algo::shape_bounds(model, wedge, tol)?.centre() else {
        ogeom_bail!(Construction, "a blend wedge has no extent");
    };
    let foot = axis.location + up * ((centre - axis.location).dot(up) - span);
    let across = {
        let x = if up.x.abs() < 0.9 {
            Vector::new(1.0, 0.0, 0.0)
        } else {
            Vector::new(0.0, 1.0, 0.0)
        };
        Direction::new(x - up * x.dot(up), tol)?
    };
    let frame = Frame::new(foot, axis.direction, across, tol)?;
    let cylinder = ogeom_algo::make_cylinder(model, frame, radius, span * 2.0, tol)?.shape;
    let trimmed = if inside {
        ogeom_bool::common(model, wedge, &cylinder, tol)?.shape
    } else {
        ogeom_bool::cut(model, wedge, &cylinder, tol)?.shape
    };
    let solids = explore(model, &trimmed, Filter::OfType(ShapeType::Solid))?;
    let [solid] = solids.as_slice() else {
        ogeom_bail!(
            Construction,
            "the blend wedge trimmed by a cylinder at its end fell apart"
        );
    };
    Ok(solid.clone())
}

/// `wedge` less what lies off the material side of the sphere `ball`:
/// kept within it where the material lies inside, outside it otherwise.
pub(crate) fn trimmed_by_ball(
    model: &mut Model,
    wedge: &Shape,
    ball: EndFace,
    tol: Tolerances,
) -> OgeomResult<Shape> {
    let EndFace::Ball(centre, radius, inside) = ball else {
        ogeom_bail!(Construction, "a wedge trimmed by a sphere needs a sphere");
    };
    let frame = Frame::new(centre, Direction::Z, Direction::X, tol)?;
    let sphere = ogeom_algo::make_sphere(model, frame, radius, tol)?.shape;
    let trimmed = if inside {
        ogeom_bool::common(model, wedge, &sphere, tol)?.shape
    } else {
        ogeom_bool::cut(model, wedge, &sphere, tol)?.shape
    };
    let solids = explore(model, &trimmed, Filter::OfType(ShapeType::Solid))?;
    let [solid] = solids.as_slice() else {
        ogeom_bail!(
            Construction,
            "the blend wedge trimmed by a sphere at its end fell apart"
        );
    };
    Ok(solid.clone())
}

/// Apply a wedge to the solid: subtracted on a convex edge, fused on a
/// concave one, or set aside where a caller collects wedges.
pub(crate) fn apply_wedge_solid(
    model: &mut Model,
    solid: &Shape,
    edge: Option<&Shape>,
    wedge: &Shape,
    additive: bool,
    tol: Tolerances,
) -> OgeomResult<ogeom_algo::Built> {
    let wedge = wedge.clone();
    let set_aside = WEDGES.with(|held| {
        held.borrow_mut().as_mut().map(|wedges| {
            wedges.push(Wedge {
                solid: wedge.clone(),
                additive,
                edges: edge.into_iter().cloned().collect(),
                melt_refusal: None,
                credit: Vec::new(),
            });
        })
    });
    if set_aside.is_some() {
        let mut history = ogeom_algo::History::new();
        if let Some(edge) = edge {
            history.delete(edge);
        }
        return Ok(ogeom_algo::Built::new(solid.clone(), history));
    }
    let apply = |model: &mut Model, solid: &Shape| {
        if additive {
            ogeom_bool::fuse(model, solid, &wedge, tol)
        } else {
            ogeom_bool::cut(model, solid, &wedge, tol)
        }
    };
    let mut result = match apply(model, solid) {
        Err(refused @ ogeom_core::OgeomError::NotDone(_)) => {
            // A face the wedge holds whole (an older, smaller round in the
            // corner a larger one fills or takes off) changes nothing the
            // wedge does not cover: the solid without it, its neighbours
            // closed over the wound inside the wedge too, meets the wedge
            // in the same solid. Its own edges along the wedge's faces lie
            // within the boolean's loose width of the wedge's, a band the
            // boolean cannot always resolve; without it there is none.
            let Some(bare) = without_held_faces(model, solid, &wedge, tol)? else {
                return Err(refused);
            };
            let next = apply(model, &bare.shape)?;
            let history = bare.history.then(&next.history);
            ogeom_algo::Built::new(next.shape, history)
        }
        made => made?,
    };
    if let Some(edge) = edge {
        result.history.delete(edge);
    }
    Ok(result)
}

/// `solid` without the faces `wedge` holds whole, where its neighbours close
/// over the wound within `wedge`. `None` where `wedge` holds no face whole,
/// the faces do not come off, or the closure reaches outside the wedge.
fn without_held_faces(
    model: &mut Model,
    solid: &Shape,
    wedge: &Shape,
    tol: Tolerances,
) -> OgeomResult<Option<ogeom_algo::Built>> {
    use ogeom_algo::Containment;
    let reach = ogeom_algo::shape_bounds(model, wedge, tol)?;
    let near = ogeom_algo::PointDistance::of(model, wedge, tol)?;
    let slack = tol.confusion() * 1e3;
    let mut held = Vec::new();
    for face in ogeom_topo::explore_unique(model, solid, ShapeType::Face)? {
        if !ogeom_algo::shape_bounds(model, &face, tol)?.intersects(&reach) {
            continue;
        }
        // Points across the face: its mesh's vertices, on its surface. A
        // face along one of the wedge's own faces reads On there; one the
        // wedge holds reads In inside its edges, On along them and nowhere
        // Out.
        let mesh =
            ogeom_mesh::triangulate_face(model, &face, ogeom_mesh::Deflection::default(), tol)?;
        let step = (mesh.positions.len() / 32).max(1);
        let mut inside = false;
        let mut whole = true;
        for &probe in mesh.positions.iter().step_by(step) {
            match ogeom_algo::classify_in_solid_exact(model, wedge, probe, tol)? {
                Containment::In => inside = true,
                Containment::On => {}
                // A fitted edge of the face stands off the wedge's face it
                // lies along by its fit, a few microns: on that face still.
                Containment::Out if near.nearest(probe, tol)?.0 <= slack => {}
                Containment::Out => {
                    whole = false;
                    break;
                }
            }
        }
        if inside && whole {
            held.push(face);
        }
    }
    if held.is_empty() {
        return Ok(None);
    }
    let Ok(bare) = ogeom_bool::remove_faces(model, solid, &held, tol) else {
        return Ok(None);
    };
    // The wound closes where the neighbours' surfaces meet again: each
    // point of the solid's new boundary that the solid's own did not hold
    // lies within the wedge, or the solid without the faces differs from it
    // outside the wedge too. The removal copies the solid, so its edges
    // are told from the solid's by where they lie, not by identity.
    let was = ogeom_algo::PointDistance::of(model, solid, tol)?;
    for e in ogeom_topo::explore_unique(model, &bare.shape, ShapeType::Edge)? {
        // A degenerate edge (a pole's) has no curve and adds no point.
        let Ok((curve, range)) = edge_curve(model, &e, tol) else {
            continue;
        };
        for k in 1..4 {
            let t = (range.1 - range.0).mul_add(f64::from(k) / 4.0, range.0);
            let at = curve.point_at(t, tol)?;
            if was.nearest(at, tol)?.0 <= slack {
                continue;
            }
            if ogeom_algo::classify_in_solid_exact(model, wedge, at, tol)? == Containment::Out
                && near.nearest(at, tol)?.0 > slack
            {
                return Ok(None);
            }
        }
    }
    Ok(Some(bare))
}

/// A planar face over explicit corners, with `outward` as its plane normal.
///
/// The corners must be coplanar and `outward` perpendicular to them: the
/// callers know both by construction, which is why this takes the normal
/// instead of rediscovering it.
pub(crate) fn planar_face(
    model: &mut Model,
    corners: &[Point],
    outward: Vector,
    tol: Tolerances,
) -> OgeomResult<Shape> {
    let normal = Direction::new(outward, tol)?;
    let plane = Plane::through(corners[0], normal);
    let mut reach = 1.0_f64;
    for p in corners {
        reach = reach.max(p.distance(corners[0]) * 2.0);
    }
    let surface = PlaneSurface::over(plane, (-reach, reach), (-reach, reach))?;
    // The ring keeps the face on its left about `outward`: corners given
    // turning the other way about it are walked in reverse. The turn is
    // summed about the first corner: the same sum as about any point, but
    // about a far one it is a difference of huge products.
    let turn = (0..corners.len()).fold(Vector::ZERO, |sum, i| {
        let (p, q) = (corners[i], corners[(i + 1) % corners.len()]);
        sum + (p - corners[0]).cross(q - corners[0])
    });
    let mut corners = corners.to_vec();
    if turn.dot(outward) < 0.0 {
        corners.reverse();
    }
    let vertices: Vec<Shape> = corners
        .iter()
        .map(|p| make_vertex(model, *p).shape)
        .collect();
    let mut edges = Vec::with_capacity(corners.len());
    for i in 0..corners.len() {
        let j = (i + 1) % corners.len();
        edges.push(segment_between(
            model,
            (&vertices[i], corners[i]),
            (&vertices[j], corners[j]),
            tol,
        )?);
    }
    face_from_edges(model, surface.into(), &edges, tol)
}

/// How far `face` reaches from the line through `from` along `leg`: the
/// greatest distance any of its edges stands back in that direction.
pub(crate) fn face_reach(
    model: &Model,
    face: &Shape,
    from: ogeom_math::Point,
    leg: ogeom_math::Vector,
    tol: Tolerances,
) -> OgeomResult<f64> {
    use ogeom_geom::Curve3d as _;
    let mut reach = 0.0_f64;
    for edge in ogeom_topo::explore_unique(model, face, ogeom_topo::ShapeType::Edge)? {
        let Some(data) = model.node(&edge).and_then(|n| n.data().as_edge()) else {
            continue;
        };
        let Some(ogeom_topo::EdgeRepr::Curve3d { curve, range, .. }) = data.curve3d() else {
            continue;
        };
        let Some(geometry) = model.geometry().curve(*curve) else {
            continue;
        };
        let placement = edge.transform(model.datums())?;
        for k in 0..=16 {
            let t = range.0 + (range.1 - range.0) * f64::from(k) / 16.0;
            let p = placement.apply(geometry.point_at(t, tol)?);
            reach = reach.max((p - from).dot(leg));
        }
    }
    Ok(reach)
}

/// Where along a curved edge, as fractions of its curve's range, a concave
/// band's contacts are also read, nearer its ends than the stations: a
/// face narrowing to a cusp at an end (a wall running tangent into a
/// curved one) stops holding the band there.
const REACH_PROBES: [f64; 6] = [0.02, 0.06, 0.12, 0.88, 0.94, 0.98];

/// Whether a rolling ball of `radius` sits on both faces along `edge`: at
/// stations along it, each face's contact is set back into the face by
/// `radius · tan(φ/2)` (φ the turn between the faces' outward normals,
/// taken on the surfaces where the edge runs), found on the face's surface
/// and classified against the face. A contact outside a face is a band
/// that runs past it; the refusal names the edge and the distance. Edges
/// that are not shared by exactly two faces, and faces meeting tangent,
/// are left to the blend itself. The contacts found come back, each with
/// its face and its setback, for a chain to check its bands against each
/// other.
///
/// A face narrowing along the edge (a triangle's side running down to its
/// tip, a pyramid's side toward its base) holds the ball along part of the
/// edge and lets the contact run off it elsewhere. Where the contact then
/// stands outside the solid, the face it ran off ended at the solid's
/// boundary, and the band is cut off there by the face that follows, as
/// a band running up under a roof is. Where it stands in the material,
/// the face ended against more material (a boss on the wall), and a band
/// there would cut under it, touching no face: that station refuses. A
/// ball that fits at no station is refused too.
///
/// `carry` asks for the contacts of a band that other bands of the request
/// are checked against. Where its contact runs off a face and is cut off,
/// the station stands for the band on the stretch the face holds, up to
/// the side the contact crosses, and on the face across that side
/// ([`carried_contacts`]). A station whose band cannot be read so is
/// refused.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction)
/// where a contact falls outside its face in the material, at every
/// station, or, for `carry`, where its band cannot be read past the
/// face's side.
pub(crate) fn ball_fits(
    model: &Model,
    solid: &Shape,
    edge: &Shape,
    radius: f64,
    carry: bool,
    tol: Tolerances,
) -> OgeomResult<Vec<Contact>> {
    if let Some(contacts) = crate::engine::ruled_seat::contacts(model, solid, edge, radius, tol)? {
        return Ok(contacts);
    }
    ball_fits_by(
        model,
        solid,
        edge,
        &|_| radius,
        &[0.25, 0.5, 0.75],
        carry,
        tol,
    )
}

/// [`ball_fits`] with the ball's radius at each station its own: read by
/// `radius_at` at the station's fraction of the edge's curve range, start
/// to end, at each of `fractions`. Each station is held, cut off or
/// refused as [`ball_fits`] holds, cuts off or refuses a ball of that
/// radius there.
#[allow(
    clippy::too_many_arguments,
    reason = "ball_fits' own, and the radius per station"
)]
pub(crate) fn ball_fits_by(
    model: &Model,
    solid: &Shape,
    edge: &Shape,
    radius_at: &dyn Fn(f64) -> f64,
    fractions: &[f64],
    carry: bool,
    tol: Tolerances,
) -> OgeomResult<Vec<Contact>> {
    ball_fits_within(
        model,
        solid,
        edge,
        radius_at,
        fractions,
        (0.0, 1.0),
        carry,
        tol,
    )
}

/// [`ball_fits_by`] over the window `within` of the edge's curve range
/// (its fractions, start to end): the reach probes near the ends are read
/// near the window's ends instead, the stretch past them a band the caller
/// trims off.
///
/// # Errors
///
/// As [`ball_fits_by`].
#[allow(
    clippy::too_many_arguments,
    reason = "ball_fits_by's own, and the window"
)]
pub(crate) fn ball_fits_within(
    model: &Model,
    solid: &Shape,
    edge: &Shape,
    radius_at: &dyn Fn(f64) -> f64,
    fractions: &[f64],
    within: (f64, f64),
    carry: bool,
    tol: Tolerances,
) -> OgeomResult<Vec<Contact>> {
    use ogeom_geom::Surface as _;
    let mut contacts = Vec::new();
    let Ok((curve, range)) = edge_curve(model, edge, tol) else {
        return Ok(contacts);
    };
    // Each face holding the edge, with the edge's sense in that face's walk.
    let mut sides: Vec<(Shape, bool)> = Vec::new();
    for face in explore(model, solid, Filter::OfType(ShapeType::Face))? {
        for e in explore(model, &face, Filter::OfType(ShapeType::Edge))? {
            if same_occurrence(model, &e, edge, tol) {
                // The walk as the face presents it: exploring under the
                // face composes its orientation into the edge's already.
                let reversed = e.orientation() == Orientation::Reversed;
                sides.push((face.clone(), reversed));
                break;
            }
        }
    }
    let [(face0, rev0), (face1, rev1)] = sides.as_slice() else {
        return Ok(contacts);
    };
    let normal_at = |face: &Shape, p: Point| -> OgeomResult<Option<(SurfaceGeometry, Vector)>> {
        let Some(NodeData::Face(data)) = model.node(face).map(|n| n.data()) else {
            return Ok(None);
        };
        let Some(surface) = model.geometry().surface(data.surface) else {
            return Ok(None);
        };
        use ogeom_geom::Transformable as _;
        let placed = surface
            .clone()
            .transformed(&face.transform(model.datums())?, tol)?;
        let found = ogeom_algo::project_on_surface(&placed, p, 16, tol)?;
        let (u, v) = found.parameters;
        let Ok(n) = placed.normal_at(u, v, tol) else {
            return Ok(None);
        };
        let n = if face.orientation() == Orientation::Reversed {
            -n.vector()
        } else {
            n.vector()
        };
        Ok(Some((placed, n)))
    };
    // The planes a straight crease between planes runs into at its ends,
    // which trim its band: a contact behind one is cut off with the band's
    // end, not a band running past its face.
    let mut overhangs: Vec<(Point, Vector)> = Vec::new();
    let planar = |face: &Shape| {
        model
            .node(face)
            .and_then(|n| n.data().as_face())
            .and_then(|d| model.geometry().surface(d.surface))
            .is_some_and(|s| matches!(s, SurfaceGeometry::Plane(_)))
    };
    if matches!(curve, Curve::Line(_)) && planar(face0) && planar(face1) {
        let tangent = {
            let d = curve.d1_at(range.0, tol)?;
            d / d.magnitude()
        };
        for (t, outward) in [(range.0, -tangent), (range.1, tangent)] {
            let at = curve.point_at(t, tol)?;
            if let Some(plane) = overhang_at(model, solid, edge, [face0, face1], at, outward, tol)?
            {
                overhangs.push(plane);
            }
        }
    }
    let mut corners = Vec::new();
    if matches!(curve, Curve::Line(_)) && planar(face0) && planar(face1) {
        let middle = curve.point_at(f64::midpoint(range.0, range.1), tol)?;
        if let (Some((_, n0)), Some((_, n1))) =
            (normal_at(face0, middle)?, normal_at(face1, middle)?)
        {
            let half_turn = 0.5 * n0.dot(n1).clamp(-1.0, 1.0).acos();
            corners = corners_in_band(
                model,
                [face0, face1],
                (curve.point_at(range.0, tol)?, curve.point_at(range.1, tol)?),
                &|f| radius_at(f) * half_turn.tan(),
                within,
                tol,
            )?;
        }
    }
    let trimmed_off = |p: Point| {
        overhangs
            .iter()
            .any(|(origin, normal)| (p - *origin).dot(*normal) < -tol.confusion())
    };
    // The edge's curve comes placed. Stations stay clear of its ends,
    // where a neighbouring face in a chain carries the band on.
    let mut missed: Option<String> = None;
    let mut held = false;
    let mut probe = LazyProbe::default();
    // Whether every station read the edge concave: near its ends, where its
    // faces change, a probe's own reading is not taken.
    let mut concave_seat: Option<bool> = None;
    // A straight seat's band is cut off at the side of a face its contact
    // runs past; a curved edge's band is not, so its contacts are held to
    // its faces.
    let curved = !matches!(curve, Curve::Line(_));
    // The stations; the corners of the faces inside a straight band, which
    // refuse a contact standing inside the solid and add none; then the
    // reach probes near each end, which hold a concave band's contacts to
    // its faces and add none.
    let stations = fractions
        .iter()
        .map(|f| (*f, false, false))
        .chain(corners.iter().map(|f| (*f, false, true)))
        .chain(
            REACH_PROBES
                .iter()
                .map(|f| (within.0 + (within.1 - within.0) * f, true, false)),
        );
    'stations: for (fraction, probing, corner) in stations {
        let radius = radius_at(fraction);
        let t = range.0 + (range.1 - range.0) * fraction;
        let p = curve.point_at(t, tol)?;
        let d = curve.d1_at(t, tol)?;
        let m = d.magnitude();
        if m <= tol.confusion() {
            continue;
        }
        let tangent = d / m;
        let (Some((s0, n0)), Some((s1, n1))) = (normal_at(face0, p)?, normal_at(face1, p)?) else {
            continue;
        };
        let turn = n0.dot(n1).clamp(-1.0, 1.0).acos();
        if turn <= tol.angular() * 1e3 {
            continue;
        }
        let setback = radius * (turn * 0.5).tan();
        // Into each face: across the edge, square to the normal, on the
        // side a hair's step from the edge lands inside the face. The walk
        // the orientation flags imply is the first guess; the face itself
        // settles it.
        let into = |face: &Shape,
                    surface: &SurfaceGeometry,
                    n: Vector,
                    reversed: bool|
         -> OgeomResult<Option<Vector>> {
            let walk = if reversed { -tangent } else { tangent };
            let d = n.cross(walk);
            let l = d.magnitude();
            if l <= 0.0 {
                return Ok(None);
            }
            let d = d / l;
            // A hair's step, and a hair whatever the radius: a step scaled
            // by a huge setback lands off the face on both sides.
            let hair = (setback * 1e-3).clamp(tol.confusion() * 10.0, tol.confusion() * 1e5);
            let lands = |step: Vector| -> OgeomResult<bool> {
                let (u, v) = ogeom_algo::project_on_surface(surface, p + step, 16, tol)?.parameters;
                chart_holds(model, face, ogeom_math::Point2::new(u, v), tol)
            };
            let near = [lands(d * hair)?, lands(-d * hair)?];
            // A hair's step lands in the face on both sides where the
            // face's trim turns back close to the edge, inside the chord
            // its chart is drawn with. The whole setback, landing in the
            // face on one side only, settles it there.
            if near == [true, true] {
                let far = [lands(d * setback)?, lands(-d * setback)?];
                if far == [false, true] {
                    return Ok(Some(-d));
                }
            }
            Ok(match near {
                [true, _] => Some(d),
                [false, true] => Some(-d),
                [false, false] => None,
            })
        };
        let (Some(d0), Some(d1)) = (into(face0, &s0, n0, *rev0)?, into(face1, &s1, n1, *rev1)?)
        else {
            continue;
        };
        // Walking into a face from a convex edge goes behind the other.
        let convex = d0.dot(n1) < 0.0;
        if probing {
            if !curved || concave_seat != Some(true) {
                continue;
            }
        } else {
            concave_seat = Some(concave_seat.unwrap_or(true) && !convex);
        }
        let mut station_missed = false;
        for (face, surface, step, normals) in
            [(face0, &s0, d0, [n0, n1]), (face1, &s1, d1, [n1, n0])]
        {
            let guess = p + step * setback;
            let found = ogeom_algo::project_on_surface(surface, guess, 16, tol)?;
            let (u, v) = found.parameters;
            // A surface whose window ends short of the setback (a fitted
            // face's own patch) hands back its border, which the face's
            // trim holds; the contact stands off it along the surface, not
            // across it. There the contact is the step's own end.
            let short = clamped_short(surface, (u, v), guess, found.point, tol)?;
            let (holds, at) = if short {
                (false, guess)
            } else {
                (
                    chart_holds(model, face, ogeom_math::Point2::new(u, v), tol)?,
                    found.point,
                )
            };
            // On its own face, or on any face of the solid it has run on
            // to (a coplanar piece the face was split from, the next face
            // of a chain): anywhere on the boundary the ball can sit.
            let off = !holds && !on_boundary(model, solid, at, tol)?;
            // A concave band adds what it rolls over: on a curved edge, a
            // contact off every face of the solid lays its fill over
            // nothing, past the side of a face that narrows to a cusp or
            // ends short of the band.
            if off && curved && (probing || !convex) {
                // Where a caller cuts the band off at the face's side after
                // building it, the plane of that side is handed over.
                if let Some((origin, normal)) = side_plane(model, solid, face, p, at, tol)?
                    && cut_off_at(origin, normal, [p, at], radius)
                {
                    continue;
                }
                ogeom_bail!(
                    Construction,
                    "a concave blend of radius {radius} on the edge through {p:?} sets \
                     back {setback:.6} across a face that does not reach so far (its contact \
                     falls past the face's side or in an opening of it), and would lay its \
                     fill past that face's side over nothing; see docs/CAPABILITIES.md, \
                     fillet.edge-blends"
                );
            }
            if probing {
                continue;
            }
            if off {
                // A convex seat's band is cut off where its contact stands
                // behind a face the crease runs into: walking into the
                // first face from a convex edge goes behind the second.
                if convex && trimmed_off(at) {
                    continue;
                }
                let refusal = format!(
                    "a blend of radius {radius} on the edge through {p:?} sets back \
                     {setback:.6} across a face that does not reach so far (its contact falls \
                     past the face's side or in an opening of it)"
                );
                // A solid that bounds no inside says nothing of where the
                // contact stands, and the station is let run off.
                let cut_off = match probe.get(model, solid, tol)? {
                    Some(probe) => probe.holds(model, at, tol)? == ogeom_algo::Containment::Out,
                    None => true,
                };
                if !cut_off {
                    ogeom_bail!(Construction, "{refusal}");
                }
                if corner {
                    continue;
                }
                missed = Some(refusal);
                if !carry {
                    continue 'stations;
                }
                // Walking into a face from a convex edge goes behind the
                // other.
                let station = Station {
                    at: p,
                    tangent,
                    step,
                    normals,
                    setback,
                    radius,
                    convex,
                };
                let Some(carried) = carried_contacts(model, solid, face, &station, tol)? else {
                    ogeom_bail!(
                        Construction,
                        "a blend of radius {radius} on the edge through {p:?} sets back \
                         {setback} across a face that does not reach so far, and its band \
                         cannot be carried past that face's side, where another blend of the \
                         request is checked against it"
                    );
                };
                contacts.extend(carried);
                station_missed = true;
                continue;
            }
            if probing || corner {
                continue;
            }
            contacts.push(Contact {
                face: face.clone(),
                at,
                setback,
            });
        }
        if probing || corner {
            continue;
        }
        held |= !station_missed;
    }
    if let Some(refusal) = missed
        && !held
    {
        ogeom_bail!(Construction, "{refusal}");
    }
    Ok(contacts)
}

/// A convex band must have some contact on both sides. A band that
/// replaces a strip instead rests on the two faces either side of it.
pub(crate) fn check_round_contact(
    model: &Model,
    solid: &Shape,
    edge: &Shape,
    radius: f64,
    built: Option<&ogeom_algo::Built>,
    tol: Tolerances,
) -> OgeomResult<()> {
    if !convex_contact_nowhere(model, solid, edge, radius, tol)? {
        return Ok(());
    }
    if let Some(built) = built
        && crate::engine::seated_across(model, solid, edge, radius, built, tol)?
    {
        return Ok(());
    }
    let (curve, (lo, hi)) = edge_curve(model, edge, tol)?;
    let mid = curve.point_at(0.5 * (lo + hi), tol)?;
    ogeom_bail!(
        Construction,
        "a convex blend of radius {radius} on the edge through {mid:?} would touch the plane \
         of a face beside it only along a line past that face, outside the solid; see \
         docs/CAPABILITIES.md, fillet.edge-blends"
    )
}

/// Whether a round of this radius on a convex straight edge between
/// planes would touch a face beside it nowhere: its line of contact on
/// that face's plane, read exactly, stands wholly past the face, and that
/// line does not lie in the solid's material (where the round runs into
/// other geometry, which trim through cuts it by). The band would hang
/// over nothing, held on no face of its own.
///
/// # Errors
///
/// As reading the edge and its faces and classifying against the solid.
fn convex_contact_nowhere(
    model: &Model,
    solid: &Shape,
    edge: &Shape,
    radius: f64,
    tol: Tolerances,
) -> OgeomResult<bool> {
    let Ok((curve, range)) = edge_curve(model, edge, tol) else {
        return Ok(false);
    };
    if !matches!(curve, Curve::Line(_)) {
        return Ok(false);
    }
    // Each face holding the edge, with the edge's walk as the face
    // presents it: the face lies on the left of its walk seen from its
    // outward normal.
    let mut sides: Vec<(Shape, bool)> = Vec::new();
    for face in explore(model, solid, Filter::OfType(ShapeType::Face))? {
        for e in explore(model, &face, Filter::OfType(ShapeType::Edge))? {
            if same_occurrence(model, &e, edge, tol) {
                sides.push((face.clone(), e.orientation() == Orientation::Reversed));
                break;
            }
        }
    }
    let [(face0, rev0), (face1, rev1)] = sides.as_slice() else {
        return Ok(false);
    };
    if !on_a_plane(model, face0) || !on_a_plane(model, face1) {
        return Ok(false);
    }
    let (start, end) = (curve.point_at(range.0, tol)?, curve.point_at(range.1, tol)?);
    let length = start.distance(end);
    if length <= tol.confusion() {
        return Ok(false);
    }
    let tangent = (end - start) / length;
    let (_, n0) = ogeom_algo::face_normal(model, face0, tol)?;
    let (_, n1) = ogeom_algo::face_normal(model, face1, tol)?;
    let into = |n: Vector, reversed: bool| n.cross(if reversed { -tangent } else { tangent });
    let (d0, d1) = (into(n0, *rev0), into(n1, *rev1));
    let turn = n0.dot(n1).clamp(-1.0, 1.0).acos();
    // Faces meeting tangent within the angular tolerance hold no crease.
    if d0.dot(n1) >= 0.0 || turn <= tol.angular() {
        return Ok(false);
    }
    let setback = radius * (turn * 0.5).tan();
    if setback <= tol.confusion() {
        return Ok(false);
    }
    let mut overhangs = Vec::new();
    for (at, outward) in [(start, -tangent), (end, tangent)] {
        if let Some(plane) = overhang_at(model, solid, edge, [face0, face1], at, outward, tol)? {
            overhangs.push(plane);
        }
    }
    contact_off_face(
        model,
        solid,
        [face0, face1],
        edge,
        [d0, d1],
        setback,
        (start, end),
        &overhangs,
        tol,
    )
}

/// Whether the round's line of contact on a face of a convex straight
/// crease between planes stands wholly off it, read exactly
/// ([`crate::contact_region`]), and not in the solid's material
/// ([`in_material`]): along the crease from `ends.0` to `ends.1`, each
/// face's setback along its step into it, as far as the end planes
/// trimming the band (`overhangs`, each a point and the normal a contact is
/// cut off behind) and the face's corners at the crease's ends leave it.
/// Not where a face's region is not read: there the stations alone hold
/// the band.
#[allow(
    clippy::too_many_arguments,
    reason = "the crease's faces, steps, setbacks and ends, and the planes trimming it"
)]
fn contact_off_face(
    model: &Model,
    solid: &Shape,
    faces: [&Shape; 2],
    edge: &Shape,
    steps: [Vector; 2],
    setback: f64,
    ends: (Point, Point),
    overhangs: &[(Point, Vector)],
    tol: Tolerances,
) -> OgeomResult<bool> {
    use crate::contact_region::Path;
    'faces: for (face, step) in faces.into_iter().zip(steps) {
        let (a, b) = (ends.0 + step * setback, ends.1 + step * setback);
        // The stretch in front of every end plane.
        let (mut lo, mut hi) = (0.0f64, 1.0f64);
        for (origin, normal) in overhangs {
            let (ha, hb) = ((a - *origin).dot(*normal), (b - *origin).dot(*normal));
            if ha < 0.0 && hb < 0.0 {
                continue 'faces;
            }
            if (ha - hb).abs() > 0.0 {
                let cross = ha / (ha - hb);
                if ha < 0.0 {
                    lo = lo.max(cross);
                } else if hb < 0.0 {
                    hi = hi.min(cross);
                }
            }
        }
        let (origin, normal) = ogeom_algo::face_normal(model, face, tol)?;
        // Past where the face's next edge at each end of the crease
        // crosses the contact line, that end's corner takes the band over:
        // a line leaving there leaves by the corner, not by the far side.
        let Some((from, to)) = before_the_corners(model, face, edge, ends, (a, b), normal, tol)?
        else {
            continue;
        };
        let (lo, hi) = (lo.max(from), hi.min(to));
        if (hi - lo) * a.distance(b) <= tol.confusion() {
            continue;
        }
        let (from, to) = (a + (b - a) * lo, a + (b - a) * hi);
        let path = Path::Segment(from, to);
        let on_plane = on_its_plane(model, solid, origin, normal, tol)?;
        if crate::contact_region::stands_outside(model, solid, &on_plane, path, tol)? == Some(true)
            && !in_material(model, solid, (from, to), tol)?
        {
            return Ok(true);
        }
    }
    Ok(false)
}

/// The faces of `solid` on the plane through `origin` facing `normal`.
fn on_its_plane(
    model: &Model,
    solid: &Shape,
    origin: Point,
    normal: Vector,
    tol: Tolerances,
) -> OgeomResult<Vec<Shape>> {
    let mut found = Vec::new();
    for other in explore(model, solid, Filter::OfType(ShapeType::Face))? {
        if on_a_plane(model, &other) {
            let (o, n) = ogeom_algo::face_normal(model, &other, tol)?;
            if n.dot(normal) > 0.0
                && n.cross(normal).magnitude() <= tol.angular()
                && (o - origin).dot(normal).abs() <= tol.confusion()
            {
                found.push(other);
            }
        }
    }
    Ok(found)
}

/// Whether the segment `line` lies inside `solid`'s material, its ends
/// perhaps on the boundary, shown so: no face of the solid meets it
/// between its ends (a face whose bounds miss it does not; a planar face
/// bounded by straight edges meets it where the segment crosses its plane
/// strictly between its ends at a point the face holds, or lies in that
/// plane), so all of it but its ends stands on one side of the boundary,
/// and its midpoint classifies inside. A curved face or a curved edge near it,
/// or a segment in a face's plane, is not read: `false`.
///
/// # Errors
///
/// As bounding and classifying against the solid.
fn in_material(
    model: &Model,
    solid: &Shape,
    (a, b): (Point, Point),
    tol: Tolerances,
) -> OgeomResult<bool> {
    let reach = ogeom_math::Aabb::of_corners(a, b).expanded(tol.confusion());
    for face in ogeom_topo::explore_unique(model, solid, ShapeType::Face)? {
        if !ogeom_algo::shape_bounds(model, &face, tol)?
            .expanded(tol.confusion())
            .intersects(&reach)
        {
            continue;
        }
        if !on_a_plane(model, &face) {
            return Ok(false);
        }
        for e in explore(model, &face, Filter::OfType(ShapeType::Edge))? {
            if !matches!(edge_curve(model, &e, tol), Ok((Curve::Line(_), _))) {
                return Ok(false);
            }
        }
        let (o, n) = ogeom_algo::face_normal(model, &face, tol)?;
        let (ha, hb) = ((a - o).dot(n), (b - o).dot(n));
        if ha.abs() <= tol.confusion() && hb.abs() <= tol.confusion() {
            return Ok(false);
        }
        // A face the segment reaches only at an end leaves its inside
        // on one side of the boundary.
        if ha * hb >= 0.0 {
            continue;
        }
        let fraction = ha / (ha - hb);
        if fraction.min(1.0 - fraction) * a.distance(b) <= tol.confusion() {
            continue;
        }
        let at = a + (b - a) * fraction;
        let held =
            ogeom_algo::classify_on_face(model, &face, at, ogeom_mesh::Deflection::default(), tol)?;
        if held != ogeom_algo::Containment::Out {
            return Ok(false);
        }
    }
    // The default ring chord can mark a point just inside the foot of a
    // step as On. Here only the modelling tolerance counts as contact.
    let middle = a.midpoint(b);
    Ok(
        ogeom_algo::classify_in_solid_exact_banded(model, solid, middle, tol.confusion(), tol)?
            == ogeom_algo::Containment::In,
    )
}

/// The stretch `(from, to)` of the contact line `a` to `b` (as fractions
/// of it) in front of the lines of `face`'s next edges at the crease's
/// ends: the crease meets each of them at the matching end of `ends`.
/// Nothing when such an edge is not straight: its corner is not read.
fn before_the_corners(
    model: &Model,
    face: &Shape,
    edge: &Shape,
    ends: (Point, Point),
    (a, b): (Point, Point),
    normal: Vector,
    tol: Tolerances,
) -> OgeomResult<Option<(f64, f64)>> {
    let (mut from, mut to) = (0.0f64, 1.0f64);
    for other in explore(model, face, Filter::OfType(ShapeType::Edge))? {
        if same_occurrence(model, &other, edge, tol) {
            continue;
        }
        let Ok((curve, range)) = edge_curve(model, &other, tol) else {
            return Ok(None);
        };
        let (p, q) = (curve.point_at(range.0, tol)?, curve.point_at(range.1, tol)?);
        let held = |e: &Shape| {
            model
                .node(e)
                .and_then(|n| n.data().as_edge())
                .map_or(0.0, |d| d.tolerance.get())
        };
        let reach = tol.confusion() + held(&other).max(held(edge));
        for (at, start) in [(ends.0, true), (ends.1, false)] {
            if p.distance(at) > reach && q.distance(at) > reach {
                continue;
            }
            let Curve::Line(_) = curve else {
                return Ok(None);
            };
            let run = q - p;
            let across = (b - a).cross(run).dot(normal);
            if across.abs() <= tol.angular() * (b - a).magnitude() * run.magnitude() {
                continue;
            }
            let t = -(a - at).cross(run).dot(normal) / across;
            if start {
                from = from.max(t);
            } else {
                to = to.min(t);
            }
        }
    }
    Ok(Some((from, to)))
}

/// Whether `face` lies on a plane.
fn on_a_plane(model: &Model, face: &Shape) -> bool {
    model
        .node(face)
        .and_then(|n| n.data().as_face())
        .and_then(|d| model.geometry().surface(d.surface))
        .is_some_and(|s| matches!(s, SurfaceGeometry::Plane(_)))
}

/// Where along a straight crease from `ends.0` to `ends.1`, as fractions
/// of it inside `within`, a vertex of one of its planar `faces` stands
/// nearer the crease than the band's setback there (`setback` at that
/// fraction). Along such a crease each face's line of contact is straight,
/// so an outline of straight sides reaching inside the band (a fused
/// block's corner standing on the face) reaches it at a vertex of the
/// face: reading the ball there as well as at evenly spread stations
/// misses no such corner, however narrow.
///
/// # Errors
///
/// As reading the vertices.
pub(crate) fn corners_in_band(
    model: &Model,
    faces: [&Shape; 2],
    ends: (Point, Point),
    setback: &dyn Fn(f64) -> f64,
    within: (f64, f64),
    tol: Tolerances,
) -> OgeomResult<Vec<f64>> {
    let along = ends.1 - ends.0;
    let length = along.magnitude();
    let mut found = Vec::new();
    if length <= tol.confusion() {
        return Ok(found);
    }
    let margin = tol.confusion() / length;
    let span = (within.0.max(0.0) + margin, within.1.min(1.0) - margin);
    for face in faces {
        for vertex in explore(model, face, Filter::OfType(ShapeType::Vertex))? {
            let v = crate::sheet_curved::vertex_point(model, &vertex)?;
            let f = (v - ends.0).dot(along) / (length * length);
            let off = (v - ends.0 - along * f).magnitude();
            if f > span.0 && f < span.1 && off > tol.confusion() && off < setback(f) {
                found.push(f);
            }
        }
    }
    Ok(found)
}

/// A station of a band whose contact on a face runs off it: the edge's
/// point and unit tangent there, the unit step into the face square to the
/// edge, the outward unit normals of that face and of the other, the
/// band's setback and radius, and whether the edge is convex.
struct Station {
    at: Point,
    tangent: Vector,
    step: Vector,
    normals: [Vector; 2],
    setback: f64,
    radius: f64,
    convex: bool,
}

/// The contacts a band stands for at `station`, where its contact on the
/// planar `face` lies past the face's far side, outside the solid.
///
/// The face holds the band from the edge to `q`, where the step toward the
/// contact first crosses a side of the face; `q` lies on the face across
/// that side too. Past `q` a concave band's fill stands in the open over
/// the face's plane, reaching no face. A convex band runs on over the face
/// across the side and is cut off by it, which must be planar: the round's
/// section there is that face's line from `q` down to where it meets the
/// ball's arc between its contacts, at `c`, the first point of the arc
/// from the run-off contact that the face's plane reaches. So the band
/// stands for `q` on both faces and, convex, for `c` on the face across,
/// each with the band's setback: its section stays within the setback of
/// the edge, the arc's farthest points being its contacts.
///
/// `None` where `face` is not planar and bounded by straight sides, where
/// the side crossed bounds no other face, or, convex, where the face across
/// is not so bounded either or its plane misses the arc or meets it outside
/// that face: the band is then cut off by more than the one face.
fn carried_contacts(
    model: &Model,
    solid: &Shape,
    face: &Shape,
    station: &Station,
    tol: Tolerances,
) -> OgeomResult<Option<Vec<Contact>>> {
    let conf = tol.confusion();
    let &Station {
        at: p,
        tangent,
        step,
        normals: [n_face, n_other],
        setback,
        radius,
        convex,
    } = station;
    if crate::engine::flat_faces::flat(model, face, tol)?.is_none() {
        return Ok(None);
    }
    // The first side of the face the step from the edge crosses.
    let (e1, e2) = crate::engine::flat_faces::basis(n_face);
    let flat2 = |v: Vector| (v.dot(e1), v.dot(e2));
    let (dx, dy) = flat2(step);
    let mut first: Option<(f64, Shape)> = None;
    for side in ogeom_topo::explore_unique(model, face, ShapeType::Edge)? {
        let Some([a, b]) = crate::engine::consumed_seat::segment(model, &side, tol)? else {
            return Ok(None);
        };
        let ((ax, ay), (bx, by)) = (flat2(a - p), flat2(b - p));
        let (sx, sy) = (bx - ax, by - ay);
        // The side's sweep across the step: under the confusion distance
        // over its length, it runs along the step and crosses it nowhere.
        let det = sx * dy - dx * sy;
        if det.abs() <= conf {
            continue;
        }
        // p + step t = a + (b - a) u, with u held to the side within the
        // confusion distance.
        let t = (sx * ay - ax * sy) / det;
        let u = (dx * ay - ax * dy) / det;
        let slack = conf / sx.hypot(sy);
        if t > conf
            && t <= setback
            && (-slack..=1.0 + slack).contains(&u)
            && first.as_ref().is_none_or(|(held, _)| t < *held)
        {
            first = Some((t, side));
        }
    }
    let Some((t, side)) = first else {
        return Ok(None);
    };
    let q = p + step * t;
    let mut others: Vec<Shape> = Vec::new();
    for f in ogeom_topo::ancestors_of(model, solid, &side, ShapeType::Face)? {
        if !f.is_same(face) && !others.iter().any(|o| o.is_same(&f)) {
            others.push(f);
        }
    }
    let [across] = others.as_slice() else {
        return Ok(None);
    };
    let contact = |on: &Shape, at: Point| Contact {
        face: on.clone(),
        at,
        setback,
    };
    let mut carried = vec![contact(face, q), contact(across, q)];
    if !convex {
        return Ok(Some(carried));
    }
    let Some(flat) = crate::engine::flat_faces::flat(model, across, tol)? else {
        return Ok(None);
    };
    // The ball's arc in the plane square to the edge, from the run-off
    // contact (angle 0) to the other face's (angle `turn`), about the
    // centre a radius under the run-off contact.
    let centre = p + step * setback - n_face * radius;
    let towards = n_other - n_face * n_face.dot(n_other);
    let l = towards.magnitude();
    if l <= conf || tangent.dot(n_face).abs() > tol.angular() {
        return Ok(None);
    }
    let towards = towards / l;
    let turn = n_face.dot(n_other).clamp(-1.0, 1.0).acos();
    // Height over the face across along the arc:
    // h(θ) = h0 + a cos θ + b sin θ, above it at the run-off contact.
    let h0 = (centre - flat.origin).dot(flat.normal);
    let (a, b) = (
        radius * n_face.dot(flat.normal),
        radius * towards.dot(flat.normal),
    );
    let m = a.hypot(b);
    if h0 + a <= conf || m <= conf || h0.abs() > m {
        return Ok(None);
    }
    let delta = b.atan2(a);
    let spread = (-h0 / m).acos();
    let Some(theta) = [delta - spread, delta + spread]
        .into_iter()
        .map(|th| th.rem_euclid(core::f64::consts::TAU))
        .filter(|th| *th <= turn)
        .reduce(f64::min)
    else {
        return Ok(None);
    };
    let c = centre + (n_face * theta.cos() + towards * theta.sin()) * radius;
    if crate::engine::flat_faces::face_distance(&flat, c) > conf {
        return Ok(None);
    }
    carried.push(contact(across, c));
    Ok(Some(carried))
}

/// Where a rolling ball touches one of an edge's faces.
#[derive(Debug, Clone)]
pub(crate) struct Contact {
    /// The face touched, in its place in the solid.
    pub face: Shape,
    /// The point of contact.
    pub at: Point,
    /// How far back from the edge it stands.
    pub setback: f64,
}

/// A refusal of a request of several edges, with the indices into the
/// request of the edges it concerns: the edge refused first, then any it
/// collides with. None where the refusal is no edge's.
#[derive(Debug)]
pub(crate) struct Blamed {
    pub edges: Vec<usize>,
    pub error: ogeom_core::OgeomError,
}

impl From<ogeom_core::OgeomError> for Blamed {
    fn from(error: ogeom_core::OgeomError) -> Self {
        Self {
            edges: Vec::new(),
            error,
        }
    }
}

/// Refuse a chain whose bands overlap across a face they share.
///
/// Each edge's band covers the strip of a face between the edge and its
/// contact line. Two edges of one face that do not meet at a vertex (the
/// two long edges of a narrow strip, a wall's two rims) each need their own
/// strip; where one's contact stands inside the other's strip, the two
/// balls overlap and no pair of blends is the rounding. Edges meeting at a
/// vertex are corner mates, whose bands meet there by design. Vertices
/// and faces are told apart by placement as well as node: a prism's top
/// is its bottom placed up the sweep, and a side's top and bottom edges
/// share no vertex though their vertices share nodes.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction)
/// where two bands overlap, naming the edge whose contact stands in the
/// other's band, then the other.
pub(crate) fn bands_clear(
    model: &Model,
    edges: &[Shape],
    contacts: &[Vec<Contact>],
    tol: Tolerances,
) -> Result<(), Blamed> {
    let vertices = |edge: &Shape| -> OgeomResult<Vec<Shape>> {
        Ok(ogeom_algo::edge_vertices(model, edge)?
            .map(|(a, b)| vec![a, b])
            .unwrap_or_default())
    };
    // Each edge's box: a contact further from it than a strip is further
    // from the edge too, and the scan along the edge is not needed.
    let mut boxes = Vec::with_capacity(edges.len());
    for edge in edges {
        boxes.push(ogeom_algo::shape_bounds(model, edge, tol)?);
    }
    for (i, first) in edges.iter().enumerate() {
        for (j, second) in edges.iter().enumerate() {
            if i == j {
                continue;
            }
            let (ends, others) = (vertices(first)?, vertices(second)?);
            if ends.iter().any(|v| others.iter().any(|o| o.is_same(v))) {
                continue;
            }
            let Ok((curve, range)) = edge_curve(model, second, tol) else {
                continue;
            };
            for contact in &contacts[i] {
                // The second edge's own setback on this face, if it has one.
                let Some(strip) = contacts[j]
                    .iter()
                    .filter(|c| c.face.is_same(&contact.face))
                    .map(|c| c.setback)
                    .reduce(f64::max)
                else {
                    continue;
                };
                if boxes[j].distance_to(contact.at) >= strip {
                    continue;
                }
                let away = distance_to_edge(&curve, range, contact.at, tol)?;
                if away < strip - tol.confusion() * 1e3 {
                    return Err(Blamed {
                        edges: vec![i, j],
                        error: ogeom_core::ogeom_err!(
                            Construction,
                            "two blends of the chain overlap across a face they share: a \
                             contact stands {away} from the other edge, inside its band of \
                             {strip}"
                        ),
                    });
                }
            }
        }
    }
    Ok(())
}

/// The distance from `p` to a curve over `range`: the nearest of a scan,
/// refined in the interval around it.
pub(crate) fn distance_to_edge(
    curve: &Curve,
    range: (f64, f64),
    p: Point,
    tol: Tolerances,
) -> OgeomResult<f64> {
    use ogeom_geom::Curve3d as _;
    const SCAN: u32 = 64;
    let at = |t: f64| -> OgeomResult<f64> { Ok(curve.point_at(t, tol)?.distance(p)) };
    let step = (range.1 - range.0) / f64::from(SCAN);
    let mut best = (range.0, at(range.0)?);
    for k in 1..=SCAN {
        let t = range.0 + step * f64::from(k);
        let d = at(t)?;
        if d < best.1 {
            best = (t, d);
        }
    }
    let (mut lo, mut hi) = ((best.0 - step).max(range.0), (best.0 + step).min(range.1));
    for _ in 0..60 {
        let (a, b) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
        if at(a)? < at(b)? {
            hi = b;
        } else {
            lo = a;
        }
    }
    Ok(at(f64::midpoint(lo, hi))?.min(best.1))
}

/// Where a concave band on a curved edge runs past the side of the face it
/// rolls on: that side's plane, by a point and its outward normal, the
/// points of the band's edge and contacts read there, and the band's
/// radius.
#[derive(Debug, Clone)]
pub(crate) struct CutOff {
    pub origin: Point,
    pub normal: Vector,
    pub points: Vec<Point>,
    pub radius: f64,
}

thread_local! {
    /// The cut-offs read while a caller that cuts bands off at a face's
    /// side builds them; none outside such a caller, where a band running
    /// past its face is refused.
    static CUT_OFFS: std::cell::RefCell<Option<Vec<CutOff>>> =
        const { std::cell::RefCell::new(None) };
}

/// Run `f` with the cut-offs it reads kept, and hand them back with its
/// result.
pub(crate) fn with_cut_offs<T>(f: impl FnOnce() -> T) -> (T, Vec<CutOff>) {
    struct Restore(Option<Vec<CutOff>>);
    impl Drop for Restore {
        fn drop(&mut self) {
            let outer = self.0.take();
            CUT_OFFS.with(|held| *held.borrow_mut() = outer);
        }
    }
    let outer = CUT_OFFS.with(|held| held.borrow_mut().replace(Vec::new()));
    let restore = Restore(outer);
    let out = f();
    let found = CUT_OFFS
        .with(|held| held.borrow_mut().take())
        .unwrap_or_default();
    drop(restore);
    (out, found)
}

/// Keep a cut-off at the plane through `origin` square to `normal`, with
/// `points` read there, where a caller keeps them: whether one does.
fn cut_off_at(origin: Point, normal: Vector, points: [Point; 2], radius: f64) -> bool {
    CUT_OFFS.with(|held| {
        let mut held = held.borrow_mut();
        let Some(list) = held.as_mut() else {
            return false;
        };
        let same = list.iter_mut().find(|c| {
            c.normal.dot(normal) > 1.0 - 1e-9 && c.normal.dot(origin - c.origin).abs() <= 1e-9
        });
        match same {
            Some(c) => {
                c.points.extend(points);
                c.radius = c.radius.max(radius);
            }
            None => list.push(CutOff {
                origin,
                normal,
                points: points.to_vec(),
                radius,
            }),
        }
        true
    })
}

/// The planar face of `solid` beside `face` that a step from `p`, on the
/// edge, to `at`, past `face`'s side, first crosses: its plane by a point
/// and its outward normal, `p` behind it and `at` in front.
fn side_plane(
    model: &Model,
    solid: &Shape,
    face: &Shape,
    p: Point,
    at: Point,
    tol: Tolerances,
) -> OgeomResult<Option<(Point, Vector)>> {
    let near = tol.confusion() * 100.0;
    let edges = ogeom_topo::explore_unique(model, face, ShapeType::Edge)?;
    let mut best: Option<(f64, Point, Vector)> = None;
    for other in ogeom_topo::explore_unique(model, solid, ShapeType::Face)? {
        if other.is_same(face) {
            continue;
        }
        let planar = model
            .node(&other)
            .and_then(|n| n.data().as_face())
            .and_then(|d| model.geometry().surface(d.surface))
            .is_some_and(|s| matches!(s, SurfaceGeometry::Plane(_)));
        if !planar
            || !ogeom_topo::explore_unique(model, &other, ShapeType::Edge)?
                .iter()
                .any(|e| edges.iter().any(|f| f.is_same(e)))
        {
            continue;
        }
        let (origin, normal) = ogeom_algo::face_normal(model, &other, tol)?;
        let (behind, ahead) = ((p - origin).dot(normal), (at - origin).dot(normal));
        if behind > near || ahead <= near {
            continue;
        }
        let t = -behind / (ahead - behind);
        if best.as_ref().is_none_or(|(b, _, _)| t < *b) {
            best = Some((t, origin, normal));
        }
    }
    Ok(best.map(|(_, origin, normal)| (origin, normal)))
}

thread_local! {
    /// Face meshes kept while a caller checks many edges against one
    /// unchanging solid: a face with a hundred holes is otherwise meshed
    /// once per edge on it.
    static FACE_MESHES: std::cell::RefCell<Option<ogeom_core::FastMap<ogeom_topo::SameKey, std::rc::Rc<ogeom_topo::Triangulation>>>> =
        const { std::cell::RefCell::new(None) };
}

/// Run `f` with face meshes kept from one call of [`chart_holds`] to the
/// next. The solid must not change while it runs.
pub(crate) fn keeping_face_meshes<T>(f: impl FnOnce() -> T) -> T {
    struct Restore(
        Option<ogeom_core::FastMap<ogeom_topo::SameKey, std::rc::Rc<ogeom_topo::Triangulation>>>,
    );
    impl Drop for Restore {
        fn drop(&mut self) {
            let outer = self.0.take();
            FACE_MESHES.with(|held| *held.borrow_mut() = outer);
        }
    }
    let outer = FACE_MESHES.with(|held| held.borrow_mut().replace(ogeom_core::FastMap::default()));
    let _restore = Restore(outer);
    f()
}

/// A face's mesh at the default deflection, kept where a caller asked.
pub(crate) fn face_mesh(
    model: &Model,
    face: &Shape,
    tol: Tolerances,
) -> OgeomResult<std::rc::Rc<ogeom_topo::Triangulation>> {
    let key = ogeom_topo::SameKey(face.clone());
    if let Some(mesh) =
        FACE_MESHES.with(|held| held.borrow().as_ref().and_then(|m| m.get(&key).cloned()))
    {
        return Ok(mesh);
    }
    let mesh = std::rc::Rc::new(ogeom_mesh::triangulate_face(
        model,
        face,
        ogeom_mesh::Deflection::for_tolerances(tol),
        tol,
    )?);
    FACE_MESHES.with(|held| {
        if let Some(meshes) = held.borrow_mut().as_mut() {
            meshes.insert(key, std::rc::Rc::clone(&mesh));
        }
    });
    Ok(mesh)
}

/// Whether a chart point lies in a face's region: inside one of the
/// triangles its own mesh lays over its chart, or on one's side.
pub(crate) fn chart_holds(
    model: &Model,
    face: &Shape,
    at: ogeom_math::Point2,
    tol: Tolerances,
) -> OgeomResult<bool> {
    let mesh = face_mesh(model, face, tol)?;
    let triangles: Vec<[ogeom_math::Point2; 3]> = (0..mesh.triangles.len())
        .filter_map(|i| mesh.triangle_parameters(i))
        .map(|t| t.map(|(u, v)| ogeom_math::Point2::new(u, v)))
        .collect();
    let span = triangles
        .iter()
        .flatten()
        .fold(0.0_f64, |m, p| m.max(p.x.abs()).max(p.y.abs()))
        .max(1.0);
    let eps = span * 1e-9;
    Ok(triangles.iter().any(|&[a, b, c]| {
        let cross = |p: ogeom_math::Point2, q: ogeom_math::Point2| {
            (q.x - p.x) * (at.y - p.y) - (q.y - p.y) * (at.x - p.x)
        };
        let (d1, d2, d3) = (cross(a, b), cross(b, c), cross(c, a));
        let neg = d1 < -eps || d2 < -eps || d3 < -eps;
        let pos = d1 > eps || d2 > eps || d3 > eps;
        !(neg && pos)
    }))
}

/// Whether a projection of `guess` onto `surface` was stopped at the edge
/// of the surface's window short of it: its foot `(u, v)` stands on a
/// bound of a direction the surface does not wrap in, and the guess
/// stands off the foot along the surface, by more than the reach a point
/// on the boundary is read within, rather than square to it.
fn clamped_short(
    surface: &SurfaceGeometry,
    (u, v): (f64, f64),
    guess: Point,
    foot: Point,
    tol: Tolerances,
) -> OgeomResult<bool> {
    use ogeom_geom::Surface as _;
    let ((ua, ub), (va, vb)) = surface.domain();
    let at_bound = |x: f64, (a, b): (f64, f64)| {
        let eps = (b - a).abs() * 1e-9;
        a.is_finite() && b.is_finite() && ((x - a).abs() <= eps || (b - x).abs() <= eps)
    };
    let on_edge = (!surface.is_periodic_u() && at_bound(u, (ua, ub)))
        || (!surface.is_periodic_v() && at_bound(v, (va, vb)));
    if !on_edge {
        return Ok(false);
    }
    let Ok(normal) = surface.normal_at(u, v, tol) else {
        return Ok(false);
    };
    let off = guess - foot;
    let along = off - normal.vector() * off.dot(normal.vector());
    Ok(along.magnitude() > tol.confusion() * 100.0)
}

/// Whether a point lies on `face`, read in its chart, or failing that on
/// some other face of `solid` ([`on_boundary`]).
pub(crate) fn on_face_or_boundary(
    model: &Model,
    solid: &Shape,
    face: &Shape,
    point: Point,
    tol: Tolerances,
) -> OgeomResult<bool> {
    use ogeom_geom::Transformable as _;
    if let Some(NodeData::Face(data)) = model.node(face).map(|n| n.data())
        && let Some(surface) = model.geometry().surface(data.surface)
    {
        let placed = surface
            .clone()
            .transformed(&face.transform(model.datums())?, tol)?;
        let found = ogeom_algo::project_on_surface(&placed, point, 16, tol)?;
        let (u, v) = found.parameters;
        if found.distance <= tol.confusion() * 100.0
            && chart_holds(model, face, ogeom_math::Point2::new(u, v), tol)?
        {
            return Ok(true);
        }
    }
    on_boundary(model, solid, point, tol)
}

/// Whether `point` lies on `face` itself: on its surface, within the
/// model's reach, and inside its chart region.
pub(crate) fn on_face_itself(
    model: &Model,
    face: &Shape,
    point: Point,
    tol: Tolerances,
) -> OgeomResult<bool> {
    use ogeom_geom::Transformable as _;
    let Some(NodeData::Face(data)) = model.node(face).map(|n| n.data()) else {
        return Ok(false);
    };
    let Some(surface) = model.geometry().surface(data.surface) else {
        return Ok(false);
    };
    let placed = surface
        .clone()
        .transformed(&face.transform(model.datums())?, tol)?;
    let found = ogeom_algo::project_on_surface(&placed, point, 16, tol)?;
    let (u, v) = found.parameters;
    Ok(found.distance <= tol.confusion() * 100.0
        && chart_holds(model, face, ogeom_math::Point2::new(u, v), tol)?)
}

/// Whether a point lies on some face of `solid`: on its surface, within
/// the model's reach, and inside its chart region.
fn on_boundary(model: &Model, solid: &Shape, point: Point, tol: Tolerances) -> OgeomResult<bool> {
    use ogeom_geom::Transformable as _;
    let reach = tol.confusion() * 100.0;
    for face in explore(model, solid, Filter::OfType(ShapeType::Face))? {
        let Some(NodeData::Face(data)) = model.node(&face).map(|n| n.data()) else {
            continue;
        };
        let Some(surface) = model.geometry().surface(data.surface) else {
            continue;
        };
        let placed = surface
            .clone()
            .transformed(&face.transform(model.datums())?, tol)?;
        let found = ogeom_algo::project_on_surface(&placed, point, 16, tol)?;
        if found.distance > reach {
            continue;
        }
        let (u, v) = found.parameters;
        if chart_holds(model, &face, ogeom_math::Point2::new(u, v), tol)? {
            return Ok(true);
        }
    }
    Ok(false)
}

/// A planar face of `solid` through `at` (a vertex of it there) standing
/// oblique to a crease leaving `at` along the unit `ahead`: its normal
/// neither square to `ahead` (a face continuing the crease, or holding it)
/// nor along it (a face square to the crease, which a section there caps
/// flush). The face's plane as a point on it and its unit normal facing
/// back over the crease, where one does.
pub(crate) fn oblique_end_face(
    model: &Model,
    solid: &Shape,
    at: Point,
    ahead: Vector,
    tol: Tolerances,
) -> OgeomResult<Option<(Point, Vector)>> {
    use ogeom_geom::Transformable as _;
    let near = tol.confusion() * 1e3;
    for face in explore(model, solid, Filter::OfType(ShapeType::Face))? {
        let Some(NodeData::Face(data)) = model.node(&face).map(|n| n.data()) else {
            continue;
        };
        let Some(SurfaceGeometry::Plane(plane)) = model.geometry().surface(data.surface) else {
            continue;
        };
        let SurfaceGeometry::Plane(placed) =
            SurfaceGeometry::Plane(*plane).transformed(&face.transform(model.datums())?, tol)?
        else {
            continue;
        };
        let plane = placed.plane();
        if plane.signed_distance_to(at).abs() > tol.confusion() * 10.0 {
            continue;
        }
        let mut meets = false;
        for v in explore(model, &face, Filter::OfType(ShapeType::Vertex))? {
            if let Some(NodeData::Vertex(d)) = model.node(&v).map(|n| n.data())
                && v.transform(model.datums())?.apply(d.point).distance(at) <= near
            {
                meets = true;
                break;
            }
        }
        let normal = plane.normal().vector();
        let lean = normal.dot(ahead).abs();
        if meets && lean > 1e-6 && lean < 1.0 - 1e-6 {
            let back = if normal.dot(ahead) > 0.0 {
                -normal
            } else {
                normal
            };
            return Ok(Some((plane.origin(), back)));
        }
    }
    Ok(None)
}

/// How far past an end a band runs out across the oblique face
/// `(on, back)` the crease ends on, as a straight band's run-out is read:
/// `section(t)` the band's section corners (the crease and its two
/// contacts, each on a host) `t` past the end, read a hundredth of the way
/// in towards the others, stepping `step` at a time while `t` stays within
/// `reach`. The first `t` at which all three stand clear of the material,
/// two steps further; `None` where a corner leaves the material other than
/// across that face (a ledge), or the section is not clear within `reach`
/// (a step), where the band stops at the end.
pub(crate) fn run_out_past(
    model: &Model,
    solid: &Shape,
    (on, back): (Point, Vector),
    step: f64,
    reach: f64,
    section: &dyn Fn(f64) -> OgeomResult<[Point; 3]>,
    tol: Tolerances,
) -> OgeomResult<Option<f64>> {
    let probe = material_probe(model, solid, tol)?;
    let mut k = 1.0_f64;
    while k * step <= reach {
        let [a, b, c] = section(k * step)?;
        let inside = [
            a + ((b - a) + (c - a)) * 0.01,
            b + ((a - b) + (c - b)) * 0.01,
            c + ((a - c) + (b - c)) * 0.01,
        ];
        let mut clear = true;
        for p in inside {
            if probe.holds(model, p, tol)? == ogeom_algo::Containment::In {
                clear = false;
            } else if (p - on).dot(back) > tol.confusion() {
                return Ok(None);
            }
        }
        if clear {
            return Ok(Some((k + 2.0) * step));
        }
        k += 1.0;
    }
    Ok(None)
}
