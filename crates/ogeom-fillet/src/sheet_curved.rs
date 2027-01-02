//! Rounds on sheets where a face beside the corner is curved.
//!
//! Two families of seat have closed forms. Where both supports are swept
//! along one direction (planes parallel to it, cylinders whose axes run
//! along it) every section square to that direction is the same, and the
//! round is a cylinder along it touching each support along a line. Where
//! both supports turn about one axis (planes square to it, cylinders and
//! cones about it, spheres and tori centred on it) every half-plane through
//! the axis holds the same section, and the round is a torus about it
//! touching each support along a circle. In both the ball's section is a
//! circle of the radius tangent to two lines or circles in a plane, solved
//! exactly.
//!
//! Every other seat is marched: the ball's centre and contact points are
//! solved station by station along the rounded edge, and the round is the
//! surface fitted through the ball's arcs, its borders the lines of
//! contact.
//!
//! Each face the ball touches is rebuilt on its own surface with its
//! boundary re-routed along its line of contact, and the round shares that
//! edge with it.

use core::f64::consts::{PI, TAU};

use ogeom_algo::{
    Built, History, attach_pcurve, attach_seam, edge_vertices, make_edge, make_edge_between,
    make_face_on, make_vertex, make_wire, project_on_curve, project_on_surface, shape_bounds,
};
use ogeom_core::{OgeomResult, Tolerance, Tolerances, ogeom_bail};
use ogeom_geom::{
    Curve, Curve2d as _, Curve3d as _, CylinderSurface, LineCurve, PlanarCurve, Surface as _,
    SurfaceGeometry, TorusSurface, TrimmedCurve,
};
use ogeom_intersect::Marching;
use ogeom_math::{
    Axis, Axis2, Circle, Cylinder, Direction, Direction2, Frame, Point, Point2, Torus, Transform2,
    Vector, Vector2,
};
use ogeom_topo::{
    EdgeRepr, FaceData, Location, Model, NodeData, Orientation, Shape, ShapeType, SurfaceId,
    explore_unique,
};

use crate::march::{MarchedBlend, Sides, march_blend_sided, seat_section};
use crate::marched::{band_fit_target, fit_open_band, touching_ball};
use crate::support::{edge_curve, face_from_edges, segment_between};

/// A pair of coordinates in a section plane.
type P2 = (f64, f64);

fn sub2(a: P2, b: P2) -> P2 {
    (a.0 - b.0, a.1 - b.1)
}

fn add2(a: P2, b: P2) -> P2 {
    (a.0 + b.0, a.1 + b.1)
}

fn scale2(a: P2, k: f64) -> P2 {
    (a.0 * k, a.1 * k)
}

fn dot2(a: P2, b: P2) -> f64 {
    a.0.mul_add(b.0, a.1 * b.1)
}

fn cross2(a: P2, b: P2) -> f64 {
    a.0.mul_add(b.1, -(a.1 * b.0))
}

fn norm2(a: P2) -> f64 {
    a.0.hypot(a.1)
}

/// A quarter turn counter-clockwise.
const fn perp2(a: P2) -> P2 {
    (-a.1, a.0)
}

/// How the round's sections are laid out in space.
#[derive(Debug, Clone, Copy)]
enum Layout {
    /// Each section is the plane square to `along` at a distance `s` along
    /// it from `origin`, with coordinates along `x` and `y`.
    Extruded {
        origin: Point,
        along: Vector,
        x: Vector,
        y: Vector,
    },
    /// Each section is the half-plane through the axis at the angle `s`
    /// from `x` toward `y`, with coordinates the distance from the axis and
    /// the height along it. `x`, `y` and `axis` are right-handed.
    Revolved {
        origin: Point,
        axis: Vector,
        x: Vector,
        y: Vector,
    },
}

impl Layout {
    /// Sections square to `along`, with `origin` at station zero.
    fn extruded(origin: Point, along: Vector, tol: Tolerances) -> OgeomResult<Self> {
        let along = along.normalized(tol)?;
        let frame = Frame::new(
            origin,
            Direction::new(along, tol)?,
            any_square_to(along, tol)?,
            tol,
        )?;
        Ok(Self::Extruded {
            origin,
            along,
            x: frame.x().vector(),
            y: frame.y().vector(),
        })
    }

    /// Sections through the axis at `origin` along `axis`, angles measured
    /// from `x` (which need not be square to the axis).
    fn revolved(origin: Point, axis: Vector, x: Vector, tol: Tolerances) -> OgeomResult<Self> {
        let frame = Frame::new(
            origin,
            Direction::new(axis, tol)?,
            Direction::new(x, tol)?,
            tol,
        )?;
        Ok(Self::Revolved {
            origin,
            axis: frame.z().vector(),
            x: frame.x().vector(),
            y: frame.y().vector(),
        })
    }

    /// Where along the round a point stands: its distance along the
    /// direction, or its angle about the axis.
    fn station(&self, p: Point) -> f64 {
        match *self {
            Self::Extruded { origin, along, .. } => (p - origin).dot(along),
            Self::Revolved { origin, x, y, .. } => {
                let d = p - origin;
                d.dot(y).atan2(d.dot(x))
            }
        }
    }

    /// The radial direction of the half-plane at angle `s`.
    fn radial(x: Vector, y: Vector, s: f64) -> Vector {
        let (sin, cos) = s.sin_cos();
        x * cos + y * sin
    }

    /// A point's coordinates in its own section.
    fn flat(&self, p: Point) -> P2 {
        match *self {
            Self::Extruded { origin, x, y, .. } => {
                let d = p - origin;
                (d.dot(x), d.dot(y))
            }
            Self::Revolved { origin, axis, .. } => {
                let d = p - origin;
                let h = d.dot(axis);
                ((d - axis * h).magnitude(), h)
            }
        }
    }

    /// A vector at station `s` in section coordinates (its part in the
    /// section).
    fn flat_vector(&self, v: Vector, s: f64) -> P2 {
        match *self {
            Self::Extruded { x, y, .. } => (v.dot(x), v.dot(y)),
            Self::Revolved { axis, x, y, .. } => (v.dot(Self::radial(x, y, s)), v.dot(axis)),
        }
    }

    /// The point at section coordinates `q` in the section at station `s`.
    fn lift(&self, q: P2, s: f64) -> Point {
        match *self {
            Self::Extruded {
                origin,
                along,
                x,
                y,
            } => origin + x * q.0 + y * q.1 + along * s,
            Self::Revolved { origin, axis, x, y } => {
                origin + Self::radial(x, y, s) * q.0 + axis * q.1
            }
        }
    }

    /// A section vector lifted into space at station `s`.
    fn lift_vector(&self, v: P2, s: f64) -> Vector {
        match *self {
            Self::Extruded { x, y, .. } => x * v.0 + y * v.1,
            Self::Revolved { axis, x, y, .. } => Self::radial(x, y, s) * v.0 + axis * v.1,
        }
    }

    /// Whether stations go round once and come back.
    const fn turns(&self) -> bool {
        matches!(self, Self::Revolved { .. })
    }
}

/// A unit direction square to `v`.
fn any_square_to(v: Vector, tol: Tolerances) -> OgeomResult<Direction> {
    let trial = if v.x.abs() < 0.9 {
        Vector::new(1.0, 0.0, 0.0)
    } else {
        Vector::new(0.0, 1.0, 0.0)
    };
    Direction::new(trial - v * trial.dot(v), tol)
}

/// A support's trace in every section: a line or a circle.
#[derive(Debug, Clone, Copy)]
enum Profile {
    Line { at: P2, normal: P2 },
    Circle { centre: P2, radius: f64 },
}

impl Profile {
    /// The profile's own normal at `q` on it: a line's stated normal, a
    /// circle's outward one.
    fn normal_at(&self, q: P2) -> P2 {
        match *self {
            Self::Line { normal, .. } => normal,
            Self::Circle { centre, .. } => {
                let d = sub2(q, centre);
                scale2(d, 1.0 / norm2(d))
            }
        }
    }

    /// The point of the profile nearest the ball's centre `c`, where the
    /// ball of radius `r` on the `side` of it touches.
    fn foot(&self, c: P2, side: f64, r: f64) -> P2 {
        match *self {
            Self::Line { normal, .. } => sub2(c, scale2(normal, side * r)),
            Self::Circle { centre, radius } => {
                let d = sub2(c, centre);
                add2(centre, scale2(d, radius / norm2(d)))
            }
        }
    }

    /// Where a ball of radius `r` on the `side` of the profile has its
    /// centre: the profile offset by `r`, or nothing where a circle's
    /// offset closes up.
    fn offset(&self, side: f64, r: f64, tol: Tolerances) -> Option<Self> {
        match *self {
            Self::Line { at, normal } => Some(Self::Line {
                at: add2(at, scale2(normal, side * r)),
                normal,
            }),
            Self::Circle { centre, radius } => {
                let reach = side.mul_add(r, radius);
                (reach > tol.confusion()).then_some(Self::Circle {
                    centre,
                    radius: reach,
                })
            }
        }
    }

    /// Length along the profile from `from` to `to`, both on it, the short
    /// way round.
    fn length_between(&self, from: P2, to: P2) -> f64 {
        match *self {
            Self::Line { .. } => norm2(sub2(to, from)),
            Self::Circle { centre, radius } => {
                let (a, b) = (sub2(from, centre), sub2(to, centre));
                radius * cross2(a, b).abs().atan2(dot2(a, b))
            }
        }
    }
}

/// Where two profiles cross.
fn crossings(a: Profile, b: Profile, tol: Tolerances) -> Vec<P2> {
    match (a, b) {
        (Profile::Line { at: p, normal: n }, Profile::Line { at: q, normal: m }) => {
            let (d, e) = (perp2(n), perp2(m));
            let det = cross2(d, e);
            if det.abs() <= tol.angular() {
                return Vec::new();
            }
            let t = cross2(sub2(q, p), e) / det;
            vec![add2(p, scale2(d, t))]
        }
        (Profile::Line { at, normal }, Profile::Circle { centre, radius })
        | (Profile::Circle { centre, radius }, Profile::Line { at, normal }) => {
            let d = perp2(normal);
            let foot = add2(at, scale2(d, dot2(sub2(centre, at), d)));
            let h = norm2(sub2(centre, foot));
            if h > radius + tol.confusion() {
                return Vec::new();
            }
            let w = (radius * radius - h * h).max(0.0).sqrt();
            if w <= tol.confusion() {
                return vec![foot];
            }
            vec![add2(foot, scale2(d, w)), sub2(foot, scale2(d, w))]
        }
        (
            Profile::Circle {
                centre: c0,
                radius: r0,
            },
            Profile::Circle {
                centre: c1,
                radius: r1,
            },
        ) => {
            let d = sub2(c1, c0);
            let gap = norm2(d);
            if gap <= tol.confusion() || gap > r0 + r1 + tol.confusion() || gap < (r0 - r1).abs() {
                return Vec::new();
            }
            let along = r0.mul_add(r0, -(r1 * r1)) / (2.0 * gap) + gap / 2.0;
            let u = scale2(d, 1.0 / gap);
            let base = add2(c0, scale2(u, along));
            let w = (r0 * r0 - along * along).max(0.0).sqrt();
            if w <= tol.confusion() {
                return vec![base];
            }
            let v = perp2(u);
            vec![add2(base, scale2(v, w)), sub2(base, scale2(v, w))]
        }
    }
}

/// A support's profile in the layout's sections, where its trace is the
/// same line or circle in every one.
fn profile_of(surface: &SurfaceGeometry, layout: &Layout, tol: Tolerances) -> Option<Profile> {
    let near_axis = |p: Point, origin: Point, axis: Vector| {
        let d = p - origin;
        (d - axis * d.dot(axis)).magnitude() <= tol.confusion() * 10.0
    };
    match (*layout, surface) {
        (Layout::Extruded { along, .. }, SurfaceGeometry::Plane(plane)) => {
            let frame = plane.plane().frame();
            let n = frame.z().vector();
            if n.dot(along).abs() > tol.angular() {
                return None;
            }
            let normal = layout.flat_vector(n, 0.0);
            Some(Profile::Line {
                at: layout.flat(frame.origin()),
                normal: scale2(normal, 1.0 / norm2(normal)),
            })
        }
        (Layout::Extruded { along, .. }, SurfaceGeometry::Cylinder(c)) => {
            let cylinder = c.cylinder();
            let axis = cylinder.axis();
            if axis.direction.vector().cross(along).magnitude() > tol.angular() {
                return None;
            }
            Some(Profile::Circle {
                centre: layout.flat(axis.location),
                radius: cylinder.radius(),
            })
        }
        (Layout::Revolved { origin, axis, .. }, SurfaceGeometry::Plane(plane)) => {
            let frame = plane.plane().frame();
            let n = frame.z().vector();
            if n.cross(axis).magnitude() > tol.angular() {
                return None;
            }
            Some(Profile::Line {
                at: (0.0, (frame.origin() - origin).dot(axis)),
                normal: (0.0, n.dot(axis).signum()),
            })
        }
        (Layout::Revolved { origin, axis, .. }, SurfaceGeometry::Cylinder(c)) => {
            let cylinder = c.cylinder();
            let own = cylinder.axis();
            if own.direction.vector().cross(axis).magnitude() > tol.angular()
                || !near_axis(own.location, origin, axis)
            {
                return None;
            }
            Some(Profile::Line {
                at: (cylinder.radius(), 0.0),
                normal: (1.0, 0.0),
            })
        }
        (Layout::Revolved { origin, axis, .. }, SurfaceGeometry::Cone(c)) => {
            let cone = c.cone();
            let frame = cone.frame();
            let z = frame.z().vector();
            if z.cross(axis).magnitude() > tol.angular() || !near_axis(frame.origin(), origin, axis)
            {
                return None;
            }
            let rise = z.dot(axis).signum();
            let slope = cone.half_angle().tan();
            let length = slope.hypot(1.0);
            Some(Profile::Line {
                at: (cone.reference_radius(), (frame.origin() - origin).dot(axis)),
                normal: (rise / length, -slope / length),
            })
        }
        (Layout::Revolved { origin, axis, .. }, SurfaceGeometry::Sphere(s)) => {
            let sphere = s.sphere();
            if !near_axis(sphere.centre(), origin, axis) {
                return None;
            }
            Some(Profile::Circle {
                centre: (0.0, (sphere.centre() - origin).dot(axis)),
                radius: sphere.radius(),
            })
        }
        (Layout::Revolved { origin, axis, .. }, SurfaceGeometry::Torus(t)) => {
            let torus = t.torus();
            let frame = torus.frame();
            if frame.z().vector().cross(axis).magnitude() > tol.angular()
                || !near_axis(frame.origin(), origin, axis)
            {
                return None;
            }
            Some(Profile::Circle {
                centre: (torus.major_radius(), (frame.origin() - origin).dot(axis)),
                radius: torus.minor_radius(),
            })
        }
        _ => None,
    }
}

/// A surface's unit normal at the point of it nearest `p`.
fn surface_normal_near(
    surface: &SurfaceGeometry,
    p: Point,
    tol: Tolerances,
) -> OgeomResult<Vector> {
    let found = project_on_surface(surface, p, 24, tol)?;
    let (u, v) = found.parameters;
    let (du, dv) = surface.d1_at(u, v, tol)?;
    du.cross(dv).normalized(tol)
}

/// The sign that turns a profile's own normal into the face's, read at a
/// point `p` of the face where the face's normal is `normal`.
fn profile_sign(profile: &Profile, layout: &Layout, p: Point, normal: Vector) -> OgeomResult<f64> {
    let q = layout.flat(p);
    let along = dot2(
        layout.flat_vector(normal, layout.station(p)),
        profile.normal_at(q),
    );
    if along.abs() < 0.9 {
        ogeom_bail!(
            Invariant,
            "a support's normal does not lie in the round's section ({along})"
        );
    }
    Ok(along.signum())
}

/// The ball's section: its centre and where it touches each support.
#[derive(Debug, Clone, Copy)]
struct Section {
    centre: P2,
    contacts: [P2; 2],
}

impl Section {
    /// Which way the short arc from the first contact to the second turns
    /// about the centre, and how far.
    fn turn(&self) -> (f64, f64) {
        let a = sub2(self.contacts[0], self.centre);
        let b = sub2(self.contacts[1], self.centre);
        let c = cross2(a, b);
        (c.signum(), c.abs().atan2(dot2(a, b)))
    }

    /// The least distance from the axis of the short arc between the
    /// contacts, of radius `radius` about the centre: an end's, or the
    /// centre's less the radius where the arc passes the direction
    /// straight at the axis.
    fn nearest_axis(&self, radius: f64) -> f64 {
        let (sign, _) = self.turn();
        let a = sub2(self.contacts[0], self.centre);
        let b = sub2(self.contacts[1], self.centre);
        let at_axis = (-1.0, 0.0);
        let ends = self.contacts[0].0.min(self.contacts[1].0);
        if cross2(a, at_axis) * sign >= 0.0 && cross2(at_axis, b) * sign >= 0.0 {
            ends.min(self.centre.0 - radius)
        } else {
            ends
        }
    }

    /// The direction along each support away from the round: against the
    /// arc's tangent where it leaves that support.
    fn away(&self) -> [P2; 2] {
        let (sign, _) = self.turn();
        let a = sub2(self.contacts[0], self.centre);
        let b = sub2(self.contacts[1], self.centre);
        let into_first = scale2(perp2(a), sign);
        let into_second = scale2(perp2(b), -sign);
        [
            scale2(into_first, -1.0 / norm2(into_first)),
            scale2(into_second, -1.0 / norm2(into_second)),
        ]
    }
}

/// Every ball of `radius` on the given sides of two profiles.
fn seatings(
    profiles: [Profile; 2],
    sides: [f64; 2],
    radius: f64,
    tol: Tolerances,
) -> OgeomResult<Vec<Section>> {
    let (Some(a), Some(b)) = (
        profiles[0].offset(sides[0], radius, tol),
        profiles[1].offset(sides[1], radius, tol),
    ) else {
        ogeom_bail!(
            Construction,
            "a ball of radius {radius} does not fit inside a curved face it would roll on"
        );
    };
    let mut found = Vec::new();
    for centre in crossings(a, b, tol) {
        let contacts = [
            profiles[0].foot(centre, sides[0], radius),
            profiles[1].foot(centre, sides[1], radius),
        ];
        if norm2(sub2(contacts[0], contacts[1])) <= tol.confusion() {
            continue;
        }
        found.push(Section { centre, contacts });
    }
    Ok(found)
}

/// A seat with a closed form: the layout and the section every station
/// shares.
#[derive(Debug, Clone, Copy)]
struct Exact {
    layout: Layout,
    section: Section,
    radius: f64,
}

impl Exact {
    /// Check the section makes a round: the arc neither collapses nor
    /// spans half the ball, and a torus's arc between the faces does not
    /// reach its axis: the ball's centre may run within its radius of the
    /// axis (a spindle torus) where the arc it rounds with stays off it.
    fn checked(self, tol: Tolerances) -> OgeomResult<Self> {
        let (_, sweep) = self.section.turn();
        if sweep <= tol.angular() {
            ogeom_bail!(
                Construction,
                "the ball touches the two faces at one point; there is no corner to round"
            );
        }
        if sweep >= PI - tol.angular() {
            ogeom_bail!(
                Construction,
                "the ball touches the two faces at the ends of one diameter; which half of it \
                 rounds the corner is undecided"
            );
        }
        if self.layout.turns() {
            if self.section.nearest_axis(self.radius) <= tol.confusion() {
                ogeom_bail!(
                    Construction,
                    "the ball's arc between the two faces reaches the axis; the round would be \
                     a torus crossing its own axis"
                );
            }
            for contact in self.section.contacts {
                if contact.0 <= tol.confusion() {
                    ogeom_bail!(
                        Construction,
                        "the ball touches a face on the axis; its line of contact has no length"
                    );
                }
            }
        }
        Ok(self)
    }

    fn contact(&self, f: usize, s: f64) -> Point {
        self.layout.lift(self.section.contacts[f], s)
    }

    fn centre(&self, s: f64) -> Point {
        self.layout.lift(self.section.centre, s)
    }

    /// The line of contact on the `f`th support, parameterized by station.
    fn contact_curve(&self, f: usize, tol: Tolerances) -> OgeomResult<Curve> {
        self.contact_curve_from(f, 0.0, tol)
    }

    /// The line of contact on the `f`th support, parameterized by station
    /// less `from`: a circle's parameter starts at the station `from`.
    fn contact_curve_from(&self, f: usize, from: f64, tol: Tolerances) -> OgeomResult<Curve> {
        let q = self.section.contacts[f];
        match self.layout {
            Layout::Extruded { along, .. } => Ok(Curve::Line(LineCurve::new(Axis {
                location: self.layout.lift(q, from),
                direction: Direction::new(along, tol)?,
            }))),
            Layout::Revolved {
                origin, axis, x, y, ..
            } => {
                let frame = Frame::new(
                    origin + axis * q.1,
                    Direction::new(axis, tol)?,
                    Direction::new(Layout::radial(x, y, from), tol)?,
                    tol,
                )?;
                Ok(Curve::Circle(ogeom_geom::CircleCurve::new(Circle::new(
                    frame, q.0, tol,
                )?)))
            }
        }
    }

    /// The line of contact on the `f`th support over the stations `run`,
    /// as a curve and its range.
    fn contact_run(
        &self,
        f: usize,
        run: (f64, f64),
        tol: Tolerances,
    ) -> OgeomResult<(Curve, (f64, f64))> {
        Ok((
            self.contact_curve_from(f, run.0, tol)?,
            (0.0, run.1 - run.0),
        ))
    }

    /// The ball's arc at station `s`, from the first contact to the second,
    /// over its range.
    fn arc(&self, s: f64, tol: Tolerances) -> OgeomResult<(Curve, (f64, f64))> {
        let centre = self.centre(s);
        let a = self.contact(0, s) - centre;
        let b = self.contact(1, s) - centre;
        let (_, sweep) = self.section.turn();
        let frame = Frame::new(
            centre,
            Direction::new(a.cross(b), tol)?,
            Direction::new(a, tol)?,
            tol,
        )?;
        let circle = Circle::new(frame, self.radius, tol)?;
        Ok((
            Curve::Circle(ogeom_geom::CircleCurve::new(circle)),
            (0.0, sweep),
        ))
    }

    /// The round's surface, its window over the stations `span` where it
    /// has one.
    fn surface(&self, span: (f64, f64), tol: Tolerances) -> OgeomResult<SurfaceGeometry> {
        let c = self.section.centre;
        match self.layout {
            Layout::Extruded { along, x, .. } => {
                let frame = Frame::new(
                    self.layout.lift(c, 0.0),
                    Direction::new(along, tol)?,
                    Direction::new(x, tol)?,
                    tol,
                )?;
                Ok(CylinderSurface::new(Cylinder::new(frame, self.radius, tol)?, span)?.into())
            }
            Layout::Revolved {
                origin, axis, x, ..
            } => {
                let frame = Frame::new(
                    origin + axis * c.1,
                    Direction::new(axis, tol)?,
                    Direction::new(x, tol)?,
                    tol,
                )?;
                Ok(TorusSurface::new(Torus::new(frame, c.0, self.radius, tol)?).into())
            }
        }
    }

    /// How far each face's strip reaches along it from the corner `crease`
    /// (in section coordinates) to its line of contact.
    fn strip_width(&self, profile: &Profile, f: usize, crease: P2) -> f64 {
        profile.length_between(crease, self.section.contacts[f])
    }
}

/// A seat that has to be marched, with the band fitted through it.
pub(crate) struct Marched {
    pub(crate) blend: MarchedBlend,
    pub(crate) band: ogeom_geom::BSplineSurface,
    pub(crate) fit_target: f64,
}

impl Marched {
    /// The band's corner on the `f`th border at the `k`th end: control
    /// points the clamped borders interpolate.
    pub(crate) fn corner(&self, f: usize, k: usize) -> Point {
        let grid = self.band.grid();
        let (nu, nv) = (grid.u_count(), grid.v_count());
        let i = if f == 0 { 0 } else { nu - 1 };
        let j = if k == 0 { 0 } else { nv - 1 };
        grid.points()[i * nv + j].point()
    }

    /// The band's border along the `f`th line of contact, or its row at the
    /// `k`th end, as curves off the control net.
    pub(crate) fn border(&self, f: usize, tol: Tolerances) -> OgeomResult<Curve> {
        let grid = self.band.grid();
        let (nu, nv) = (grid.u_count(), grid.v_count());
        let i = if f == 0 { 0 } else { nu - 1 };
        let control: Vec<Point> = (0..nv).map(|j| grid.points()[i * nv + j].point()).collect();
        Ok(Curve::BSpline(ogeom_geom::BSplineCurve::new(
            self.band.v_knots().clone(),
            control,
            tol,
        )?))
    }

    fn row(&self, k: usize, tol: Tolerances) -> OgeomResult<Curve> {
        let grid = self.band.grid();
        let (nu, nv) = (grid.u_count(), grid.v_count());
        let j = if k == 0 { 0 } else { nv - 1 };
        let control: Vec<Point> = (0..nu).map(|i| grid.points()[i * nv + j].point()).collect();
        Ok(Curve::BSpline(ogeom_geom::BSplineCurve::new(
            self.band.u_knots().clone(),
            control,
            tol,
        )?))
    }
}

/// The seat of one round.
enum Seat {
    Exact(Exact, [Profile; 2]),
    Marched(Marched),
}

impl Seat {
    /// Where the ball touches the `f`th face at the `k`th end of the run
    /// from station `span.0` to `span.1`.
    fn end_contact(&self, f: usize, k: usize, span: (f64, f64)) -> Point {
        match self {
            Self::Exact(exact, _) => exact.contact(f, if k == 0 { span.0 } else { span.1 }),
            Self::Marched(marched) => marched.corner(f, k),
        }
    }

    /// How far a point may sit from the boundary it is said to lie on.
    fn reach(&self, tol: Tolerances) -> f64 {
        match self {
            Self::Exact(..) => tol.confusion() * 10.0,
            Self::Marched(marched) => marched.fit_target,
        }
    }
}

/// One face beside the rounded edge, as the rebuild reads it.
struct Beside {
    face: Shape,
    surface_id: SurfaceId,
    surface: SurfaceGeometry,
    /// The face's normal at the probe point on the edge.
    normal: Vector,
    /// The direction, square to the edge in the face, the face lies in.
    inward: Vector,
    /// The face's wire holding the edge, and where in it.
    wire: usize,
    at: usize,
    loops: Vec<Vec<Shape>>,
    tolerance: Tolerance,
}

/// A face's surface id, surface and tolerance; refused where it is placed.
pub(crate) fn unplaced_face(
    model: &Model,
    face: &Shape,
) -> OgeomResult<(SurfaceId, SurfaceGeometry, Tolerance)> {
    let Some(NodeData::Face(data)) = model.node(face).map(|n| n.data()) else {
        ogeom_bail!(Dangling, "face is not in this model");
    };
    if !face.location().is_identity() || !data.location.is_identity() {
        ogeom_bail!(
            Construction,
            "a placed face is not rounded; bake its placement into its geometry first"
        );
    }
    let Some(surface) = model.geometry().surface(data.surface) else {
        ogeom_bail!(Dangling, "face refers to a surface not in this model");
    };
    Ok((data.surface, surface.clone(), data.tolerance))
}

/// The face's oriented normal at the point of its surface nearest `p`.
fn face_normal_at(
    surface: &SurfaceGeometry,
    face: &Shape,
    p: Point,
    tol: Tolerances,
) -> OgeomResult<Vector> {
    let n = surface_normal_near(surface, p, tol)?;
    Ok(if face.orientation() == Orientation::Reversed {
        -n
    } else {
        n
    })
}

/// Which way, square to the edge with tangent `tangent` at `p`, the face
/// lies: probed on the face itself at growing distances.
#[allow(clippy::too_many_arguments, reason = "one probe, all its data")]
fn probe_inward(
    model: &Model,
    face: &Shape,
    surface: &SurfaceGeometry,
    p: Point,
    tangent: Vector,
    normal: Vector,
    span: f64,
    tol: Tolerances,
) -> OgeomResult<Vector> {
    let raw = normal.cross(tangent).normalized(tol)?;
    for scale in [1e-3, 1e-2, 5e-2] {
        let eps = span * scale;
        let deflection = ogeom_mesh::Deflection {
            chord: eps * 0.1,
            ..ogeom_mesh::Deflection::default()
        };
        for dir in [raw, -raw] {
            let probe = project_on_surface(surface, p + dir * eps, 32, tol)?.point;
            if ogeom_algo::classify_on_face(model, face, probe, deflection, tol)?
                == ogeom_algo::Containment::In
            {
                return Ok(dir);
            }
        }
    }
    ogeom_bail!(
        Construction,
        "cannot read which way a face extends from the edge; the face is thinner than the \
         probe can resolve"
    );
}

/// The pcurve an edge occurrence carries on `surface`, as stored: one
/// image, or a seam's two.
enum Image {
    One(PlanarCurve),
    Seam(PlanarCurve, PlanarCurve),
}

/// An occurrence's image on `surface` and the range of the image it
/// covers, which runs with the curve's range from end to end but need not
/// equal it: a ruling of a cone runs along its length in space and along
/// the height in the cone's chart.
fn image_on(
    model: &Model,
    edge: &Shape,
    surface: SurfaceId,
) -> OgeomResult<Option<(Image, (f64, f64))>> {
    let Some(data) = model.node(edge).and_then(|n| n.data().as_edge()) else {
        ogeom_bail!(Dangling, "edge is not in this model");
    };
    let get = |id| model.geometry().pcurve(id).cloned();
    Ok(match data.pcurve_for(surface, edge.location()) {
        Some(EdgeRepr::PCurve { curve, range, .. }) => get(*curve).map(|c| (Image::One(c), *range)),
        Some(EdgeRepr::Seam {
            forward,
            reversed,
            range,
            ..
        }) => match (get(*forward), get(*reversed)) {
            (Some(f), Some(r)) => Some((Image::Seam(f, r), *range)),
            _ => None,
        },
        _ => None,
    })
}

/// The image an occurrence uses, a seam's forward image for a forward
/// occurrence and its reversed one otherwise, with the range it covers.
fn occurrence_image(
    model: &Model,
    edge: &Shape,
    surface: SurfaceId,
) -> OgeomResult<(PlanarCurve, (f64, f64))> {
    match image_on(model, edge, surface)? {
        Some((Image::One(c), range)) => Ok((c, range)),
        Some((Image::Seam(f, r), range)) => Ok((
            if edge.orientation() == Orientation::Reversed {
                r
            } else {
                f
            },
            range,
        )),
        None => ogeom_bail!(
            Construction,
            "a boundary edge of a face has no image in the face's chart"
        ),
    }
}

/// The chart point where a face walking the occurrence `edge` leaves it
/// (`at_end`) or comes onto it; `None` where it has no image on `surface`.
pub(crate) fn occurrence_end(
    model: &Model,
    edge: &Shape,
    surface: SurfaceId,
    at_end: bool,
) -> OgeomResult<Option<Point2>> {
    let Ok((image, range)) = occurrence_image(model, edge, surface) else {
        return Ok(None);
    };
    let reversed = edge.orientation() == Orientation::Reversed;
    let t = if at_end != reversed { range.1 } else { range.0 };
    Ok(Some(image.point_at(t, model.tolerances())?))
}

/// Mark an edge's descriptions as sharing one parameter.
pub(crate) fn same_parameter(model: &mut Model, edge: &Shape) {
    if let Some(NodeData::Edge(data)) = model.node_mut(edge).map(|n| n.data_mut()) {
        data.assert_same_parameter(true);
    }
}

/// An edge on the curve of `old` (an occurrence, placed as it stands) over
/// `range` of its parameter, between `from` and `to`, carrying the
/// occurrence's own image on `surface` over the same range.
pub(crate) fn piece_of(
    model: &mut Model,
    old: &Shape,
    surface: SurfaceId,
    range: (f64, f64),
    from: &Shape,
    to: &Shape,
    tol: Tolerances,
) -> OgeomResult<Shape> {
    let forward = old.oriented(Orientation::Forward);
    let (curve, (a, b)) = edge_curve(model, &forward, tol)?;
    let Some((image, (pa, pb))) = image_on(model, &forward, surface)? else {
        ogeom_bail!(
            Construction,
            "a boundary edge of a face has no image in the face's chart"
        );
    };
    // The image's parameter runs with the curve's from end to end, so the
    // piece's stretch of it is the curve's stretch carried across.
    let span = b - a;
    if span.abs() <= tol.parametric() {
        ogeom_bail!(
            Construction,
            "a boundary edge spans no stretch of its curve"
        );
    }
    let across = |t: f64| (pb - pa).mul_add((t - a) / span, pa);
    let image_range = (across(range.0), across(range.1));
    let tolerance = model
        .node(old)
        .and_then(|n| n.data().as_edge())
        .map_or(Tolerance::least(tol), |d| d.tolerance);
    let edge = make_edge_between(model, curve, range, from, to, tol)?.shape;
    match image {
        Image::One(c) => {
            attach_pcurve(model, &edge, c, surface, Location::identity(), image_range)?;
        }
        Image::Seam(f, r) => {
            attach_seam(
                model,
                &edge,
                f,
                r,
                surface,
                Location::identity(),
                image_range,
            )?;
        }
    }
    same_parameter(model, &edge);
    model.widen(&edge, tolerance)?;
    Ok(edge)
}

/// The image of `curve` over `range` on `surface`: exact where it has a
/// closed form, fitted otherwise with the edge and its vertices widened to
/// hold the fit, measured along the whole edge; put on the branch of a periodic chart nearest `near` at
/// the image's start.
fn attach_image(
    model: &mut Model,
    edge: &Shape,
    surface_id: SurfaceId,
    surface: &SurfaceGeometry,
    near: Option<Point2>,
    tol: Tolerances,
) -> OgeomResult<()> {
    let (_, range) = edge_curve(model, edge, tol)?;
    attach_image_at(
        model,
        edge,
        surface_id,
        surface,
        near.map(|p| (p, range.0)),
        tol,
    )
}

/// [`attach_image`], the image put on the branch of a periodic chart
/// nearest `near.0` at the curve's parameter `near.1`.
pub(crate) fn attach_image_at(
    model: &mut Model,
    edge: &Shape,
    surface_id: SurfaceId,
    surface: &SurfaceGeometry,
    near: Option<(Point2, f64)>,
    tol: Tolerances,
) -> OgeomResult<()> {
    let (curve, range) = edge_curve(model, edge, tol)?;
    let mut image =
        if let Some(exact) = ogeom_intersect::exact_pcurve_over(&curve, range, surface, tol) {
            exact
        } else {
            let (fitted, _, _, worst_off, _) =
                ogeom_algo::pcurve_fit::fit_projected_pcurve(&curve, range, surface, tol)?;
            // The offset the samples sat at, and how far the fitted image,
            // lifted, stands from the curve anywhere along it.
            let gap = ogeom_algo::pcurve_fit::lifted_gap(
                (&curve, range),
                (&fitted, range),
                surface,
                false,
                tol,
            )?;
            let worst = worst_off.max(gap);
            if worst > tol.confusion() {
                let widened = Tolerance::new_in(worst + tol.confusion(), tol)?;
                model.widen(edge, widened)?;
                if let Some((a, b)) = edge_vertices(model, edge)? {
                    model.widen(&a, widened)?;
                    model.widen(&b, widened)?;
                }
            }
            fitted
        };
    if let Some((target, at)) = near {
        let ((ua, ub), (va, vb)) = surface.domain();
        let start = image.point_at(at, tol)?;
        let shift = |periodic: bool, span: f64, d: f64| {
            if periodic && span > 0.0 {
                (d / span).round() * span
            } else {
                0.0
            }
        };
        let offset = Vector2::new(
            shift(surface.is_periodic_u(), ub - ua, target.x - start.x),
            shift(surface.is_periodic_v(), vb - va, target.y - start.y),
        );
        if offset.x != 0.0 || offset.y != 0.0 {
            image = image.transformed(&Transform2::translation(offset), tol)?;
        }
    }
    attach_pcurve(model, edge, image, surface_id, Location::identity(), range)?;
    same_parameter(model, edge);
    Ok(())
}

/// A face again on its own surface, every edge of `swap` replaced by its
/// pieces (forward edges, in the replaced edge's stored order), each
/// occurrence keeping its orientation. An edge of `swap` not on the face's
/// boundary is an [`OgeomError::Invariant`](ogeom_core::OgeomError::Invariant).
pub(crate) fn rebuilt_face(
    model: &mut Model,
    face: &Shape,
    surface_id: SurfaceId,
    tolerance: Tolerance,
    swap: &[(Shape, Vec<Shape>)],
    tol: Tolerances,
) -> OgeomResult<Shape> {
    let wires = model.children_of(&face.oriented(Orientation::Forward))?;
    let mut rebuilt = Vec::with_capacity(wires.len());
    let mut found = vec![false; swap.len()];
    for wire in &wires {
        let ring = model.children_of(&wire.oriented(Orientation::Forward))?;
        let mut edges = Vec::with_capacity(ring.len() + 2);
        let mut touched = false;
        for edge in ring {
            match swap.iter().position(|(old, _)| old.is_same(&edge)) {
                Some(k) => {
                    let pieces = &swap[k].1;
                    found[k] = true;
                    touched = true;
                    if edge.orientation() == Orientation::Reversed {
                        edges.extend(pieces.iter().rev().map(Shape::reversed));
                    } else {
                        edges.extend(pieces.iter().cloned());
                    }
                }
                None => edges.push(edge),
            }
        }
        if touched {
            rebuilt.push(
                make_wire(model, &edges, tol)?
                    .shape
                    .oriented(wire.orientation()),
            );
        } else {
            rebuilt.push(wire.clone());
        }
    }
    if found.contains(&false) {
        ogeom_bail!(
            Invariant,
            "an edge to be replaced by its pieces is not on the face's boundary"
        );
    }
    let mut data = FaceData::new_in(surface_id, Location::identity(), tol);
    data.tolerance = tolerance;
    Ok(model.add_face(data, &rebuilt)?.oriented(face.orientation()))
}

/// Orient a round so its normal agrees with the faces it meets: away from
/// the ball where `away` holds, toward it otherwise. `ball` finds the
/// centre of the ball touching the round at a point. The round's ring is
/// first made to run counter-clockwise in its chart, so that the face keeps
/// itself on the left of its ring whichever side it faces.
pub(crate) fn oriented_round(
    model: &mut Model,
    round: Shape,
    away: bool,
    ball: impl Fn(Point) -> Point,
    tol: Tolerances,
) -> OgeomResult<Shape> {
    let round = counter_clockwise(model, round, tol)?;
    let (p, n) = ogeom_algo::face_normal(model, &round, tol)?;
    let outward = n.dot(p - ball(p)) > 0.0;
    Ok(if outward == away {
        round
    } else {
        round.reversed()
    })
}

/// The face with its one ring walked back where, as stored, it runs
/// clockwise in the face's chart; the face itself where it runs
/// counter-clockwise, holds several rings, or walks an edge twice (a seam,
/// whose two sides a walk back would exchange).
fn counter_clockwise(model: &mut Model, face: Shape, tol: Tolerances) -> OgeomResult<Shape> {
    /// Points drawn along each edge's image.
    const DRAWN: u32 = 16;
    let Some(data) = model.node(&face).and_then(|n| n.data().as_face()).cloned() else {
        ogeom_bail!(Dangling, "face is not in this model");
    };
    let stored = face.oriented(Orientation::Forward);
    let [wire] = &model.ordered_children_of(&stored)?[..] else {
        return Ok(face);
    };
    let ring = model.ordered_children_of(wire)?;
    if ring
        .iter()
        .enumerate()
        .any(|(i, e)| ring[..i].iter().any(|f| f.node() == e.node()))
    {
        return Ok(face);
    }
    let mut points: Vec<P2> = Vec::new();
    for edge in &ring {
        let Some(range) = model
            .node(edge)
            .and_then(|n| n.data().as_edge())
            .and_then(|d| d.pcurve_for(data.surface, edge.location()))
            .and_then(|r| match r {
                EdgeRepr::PCurve { range, .. } => Some(*range),
                _ => None,
            })
        else {
            return Ok(face);
        };
        let (image, _) = occurrence_image(model, edge, data.surface)?;
        let forward = edge.orientation() != Orientation::Reversed;
        for k in 0..DRAWN {
            let f = f64::from(k) / f64::from(DRAWN);
            let f = if forward { f } else { 1.0 - f };
            let q = image.point_at((range.1 - range.0).mul_add(f, range.0), tol)?;
            points.push((q.x, q.y));
        }
    }
    let area: f64 = (0..points.len())
        .map(|i| cross2(points[i], points[(i + 1) % points.len()]))
        .sum();
    if area >= 0.0 {
        return Ok(face);
    }
    let back: Vec<Shape> = ring.iter().rev().map(Shape::reversed).collect();
    let wire = make_wire(model, &back, tol)?.shape;
    Ok(model.add_face(data, &[wire])?.oriented(face.orientation()))
}

/// Sampled distance from every point of an edge to a curve, held low by
/// half the longest step between samples: a lower bound on the true least
/// distance, the distance changing no faster than the walk along the edge.
fn least_distance(model: &Model, edge: &Shape, to: &Curve, tol: Tolerances) -> OgeomResult<f64> {
    const SAMPLES: usize = 64;
    let (curve, (lo, hi)) = edge_curve(model, edge, tol)?;
    let mut least = f64::INFINITY;
    let mut step = 0.0_f64;
    let mut previous: Option<Point> = None;
    for k in 0..=SAMPLES {
        #[allow(clippy::cast_precision_loss)]
        let t = lo + (hi - lo) * (k as f64) / (SAMPLES as f64);
        let p = curve.point_at(t, tol)?;
        least = least.min(project_on_curve(to, p, 32, tol)?.distance);
        if let Some(q) = previous {
            step = step.max(p.distance(q));
        }
        previous = Some(p);
    }
    // A chord is shorter than its arc; a tenth more covers the bend
    // between samples of any edge smooth enough to round against.
    Ok(least - step * 0.55)
}

/// Round one edge of a shell where a face beside it is curved, or the
/// edge is.
#[allow(clippy::too_many_lines, reason = "one rebuild, checked then assembled")]
pub(crate) fn round_sheet_edge(
    model: &mut Model,
    shell: &Shape,
    edge: &Shape,
    faces: [&Shape; 2],
    users_of: &dyn Fn(&Shape) -> usize,
    radius: f64,
    tol: Tolerances,
) -> OgeomResult<Built> {
    let (curve, range) = edge_curve(model, edge, tol)?;
    let Some((v0, v1)) = edge_vertices(model, &edge.oriented(Orientation::Forward))? else {
        ogeom_bail!(Construction, "the edge has no vertices");
    };
    let closed = v0.is_same(&v1);
    let end_vertices = [v0.clone(), v1.clone()];
    let mid = f64::midpoint(range.0, range.1);
    let p = curve.point_at(mid, tol)?;
    let tangent = curve.d1_at(mid, tol)?.normalized(tol)?;
    let span = {
        let a = curve.point_at(range.0, tol)?;
        let b = curve.point_at(range.1, tol)?;
        a.distance(p).max(b.distance(p)).max(radius)
    };

    let mut sides = Vec::with_capacity(2);
    for face in faces {
        let (surface_id, surface, tolerance) = unplaced_face(model, face)?;
        let normal = face_normal_at(&surface, face, p, tol)?;
        let inward = probe_inward(model, face, &surface, p, tangent, normal, span, tol)?;
        let wires = model.children_of(&face.oriented(Orientation::Forward))?;
        let mut loops = Vec::with_capacity(wires.len());
        for wire in &wires {
            loops.push(model.children_of(&wire.oriented(Orientation::Forward))?);
        }
        let mut hits = Vec::new();
        for (w, ring) in loops.iter().enumerate() {
            for (i, e) in ring.iter().enumerate() {
                if e.is_same(edge) {
                    hits.push((w, i));
                }
            }
        }
        let [(wire, at)] = hits.as_slice() else {
            ogeom_bail!(
                Construction,
                "a face's boundary runs along the edge twice (a seam); it has no one side to \
                 round"
            );
        };
        sides.push(Beside {
            face: face.clone(),
            surface_id,
            surface,
            normal,
            inward,
            wire: *wire,
            at: *at,
            loops,
            tolerance,
        });
    }

    // The corner is concave on the side each face's normal leans toward
    // the other face, or on the other side for both.
    let toward = [
        sides[0].normal.dot(sides[1].inward),
        sides[1].normal.dot(sides[0].inward),
    ];
    if toward[0].abs() <= tol.angular() && toward[1].abs() <= tol.angular() {
        ogeom_bail!(
            Construction,
            "the two faces continue each other across the edge; there is no corner to round"
        );
    }
    if (toward[0] > 0.0) != (toward[1] > 0.0) {
        ogeom_bail!(
            Construction,
            "the two faces are oriented inconsistently across the edge; the round has no \
             side to face"
        );
    }
    let concave = toward[0].signum();

    // The seat: a closed form where the layout fits both faces, marched
    // otherwise.
    let layout = match &curve {
        Curve::Line(line) => Some(Layout::extruded(
            line.axis().location,
            line.axis().direction.vector(),
            tol,
        )?),
        Curve::Circle(c) => {
            let frame = c.circle().frame();
            let (x, y) = (frame.x().vector(), frame.y().vector());
            Some(Layout::revolved(c.circle().centre(), x.cross(y), x, tol)?)
        }
        _ => None,
    };
    let exact = match layout {
        Some(layout) => match (
            profile_of(&sides[0].surface, &layout, tol),
            profile_of(&sides[1].surface, &layout, tol),
        ) {
            (Some(a), Some(b)) => Some((layout, [a, b])),
            _ => None,
        },
        None => None,
    };
    let seat = if let Some((layout, profiles)) = exact {
        let crease = layout.flat(p);
        let station = layout.station(p);
        let mut ball_sides = [0.0; 2];
        let mut inward = [(0.0, 0.0); 2];
        for f in 0..2 {
            ball_sides[f] = concave * profile_sign(&profiles[f], &layout, p, sides[f].normal)?;
            inward[f] = layout.flat_vector(sides[f].inward, station);
        }
        let chosen = seatings(profiles, ball_sides, radius, tol)?
            .into_iter()
            .filter(|s| {
                (0..2).all(|f| dot2(sub2(s.contacts[f], crease), inward[f]) > tol.confusion())
            })
            .min_by(|a, b| norm2(sub2(a.centre, crease)).total_cmp(&norm2(sub2(b.centre, crease))));
        let Some(section) = chosen else {
            ogeom_bail!(
                Construction,
                "no ball of radius {radius} seats in the corner between the two faces"
            );
        };
        let exact = Exact {
            layout,
            section,
            radius,
        }
        .checked(tol)?;
        for (f, side) in sides.iter().enumerate() {
            let q = exact.contact(f, station);
            if project_on_surface(&side.surface, q, 24, tol)?.distance > tol.confusion() * 10.0 {
                ogeom_bail!(Invariant, "a closed-form contact misses its face's surface");
            }
        }
        Seat::Exact(exact, profiles)
    } else {
        if closed {
            ogeom_bail!(
                Construction,
                "a closed edge is rounded where its round has a closed form only (faces turning \
                 about one axis); this one would have to be marched"
            );
        }
        Seat::Marched(marched_seat(&sides, &curve, range, concave, radius, tol)?)
    };
    // The stations of the edge's two ends, the second reached from the
    // first the way the edge runs: a whole turn on for a closed edge.
    let stations = match &seat {
        Seat::Exact(exact, _) => {
            let layout = exact.layout;
            let first = curve.point_at(range.0, tol)?;
            let s0 = layout.station(first);
            let s1 = layout.station(curve.point_at(range.1, tol)?);
            match layout {
                Layout::Revolved { axis, x, y, .. } => {
                    let around = axis.cross(Layout::radial(x, y, s0));
                    let rising = curve.d1_at(range.0, tol)?.dot(around) > 0.0;
                    let swept = match (closed, rising) {
                        (true, true) => TAU,
                        (true, false) => -TAU,
                        (false, true) => (s1 - s0).rem_euclid(TAU),
                        (false, false) => -(s0 - s1).rem_euclid(TAU),
                    };
                    (s0, s0 + swept)
                }
                Layout::Extruded { .. } => (s0, s1),
            }
        }
        Seat::Marched(_) => range,
    };

    // The faces' boundaries at the ends: the edge leading in and the edge
    // leading out of the rounded one in each face's loop, cut where the
    // ball touches them, with the sides whose loops hold it.
    struct Cut {
        old: Shape,
        surface: SurfaceId,
        sides: Vec<usize>,
        start: Option<(usize, usize)>,
        end: Option<(usize, usize)>,
    }
    let mut cuts: Vec<Cut> = Vec::new();
    let mut lead_outs: Vec<Shape> = Vec::new();
    for (f, side) in sides.iter().enumerate() {
        let ring = &side.loops[side.wire];
        let n = ring.len();
        if n == 1 {
            continue;
        }
        let occurrence = &ring[side.at];
        let k_in = usize::from(occurrence.orientation() == Orientation::Reversed);
        let k_out = if closed { k_in } else { 1 - k_in };
        for (lead, k) in [
            (&ring[(side.at + n - 1) % n], k_in),
            (&ring[(side.at + 1) % n], k_out),
        ] {
            if users_of(lead) != 1 {
                ogeom_bail!(
                    Construction,
                    "the round would run into another face of the sheet at an end of the edge; \
                     only an edge whose ends lie on the sheet's free boundary is rounded"
                );
            }
            let Some((s, e)) = edge_vertices(model, &lead.oriented(Orientation::Forward))? else {
                ogeom_bail!(Construction, "a boundary edge has no vertices");
            };
            let (at_start, at_end) = (s.is_same(&end_vertices[k]), e.is_same(&end_vertices[k]));
            if at_start == at_end {
                ogeom_bail!(
                    Construction,
                    "a face's boundary edge leaving an end of the edge closes on itself there"
                );
            }
            let forward = lead.oriented(Orientation::Forward);
            if !lead_outs.iter().any(|l| l.is_same(&forward)) {
                lead_outs.push(forward.clone());
            }
            let slot = match cuts.iter().position(|c| c.old.is_same(&forward)) {
                Some(slot) => slot,
                None => {
                    cuts.push(Cut {
                        old: forward.clone(),
                        surface: side.surface_id,
                        sides: Vec::new(),
                        start: None,
                        end: None,
                    });
                    cuts.len() - 1
                }
            };
            if !cuts[slot].sides.contains(&f) {
                cuts[slot].sides.push(f);
            }
            if at_start {
                cuts[slot].start = Some((f, k));
            } else {
                cuts[slot].end = Some((f, k));
            }
        }
    }
    // Nothing else meets the edge's ends.
    for (k, vertex) in end_vertices.iter().enumerate() {
        if closed && k == 1 {
            break;
        }
        let mut meeting: Vec<Shape> = Vec::new();
        for edge_of in explore_unique(model, shell, ShapeType::Edge)? {
            if let Some((a, b)) = edge_vertices(model, &edge_of)?
                && (a.is_same(vertex) || b.is_same(vertex))
                && !meeting.iter().any(|m| m.is_same(&edge_of))
            {
                meeting.push(edge_of);
            }
        }
        let expected = 1 + lead_outs
            .iter()
            .filter(|l| {
                edge_vertices(model, l)
                    .ok()
                    .flatten()
                    .is_some_and(|(a, b)| a.is_same(vertex) || b.is_same(vertex))
            })
            .count();
        if meeting.len() != expected {
            ogeom_bail!(
                Construction,
                "{} edges of the sheet meet at an end of the edge; only an edge whose ends lie \
                 on the sheet's free boundary, with one boundary edge of each face leaving it, \
                 is rounded",
                meeting.len()
            );
        }
    }
    // Each cut lands on its edge, inside it.
    let reach = seat.reach(tol);
    let mut cut_at: Vec<(Option<f64>, Option<f64>)> = Vec::with_capacity(cuts.len());
    for cut in &cuts {
        let (lead_curve, lead_range) = edge_curve(model, &cut.old, tol)?;
        let bounded = Curve::Trimmed(Box::new(TrimmedCurve::new(
            lead_curve,
            lead_range.0,
            lead_range.1,
            tol,
        )?));
        let mut found = (None, None);
        for (slot, which) in [(cut.start, 0), (cut.end, 1)] {
            let Some((f, k)) = slot else { continue };
            let point = seat.end_contact(f, k, stations);
            let hit = project_on_curve(&bounded, point, 64, tol)?;
            let far = if which == 0 {
                lead_range.1
            } else {
                lead_range.0
            };
            let near = if which == 0 {
                lead_range.0
            } else {
                lead_range.1
            };
            let length = (lead_range.1 - lead_range.0).abs();
            let reached = (hit.parameter - near).abs();
            if reached >= length - tol.parametric().max(length * 1e-9)
                || (hit.parameter - far).abs() <= tol.parametric()
            {
                ogeom_bail!(
                    Construction,
                    "the round sets back past the far end of a face's boundary edge leaving the \
                     edge"
                );
            }
            if hit.distance > reach {
                ogeom_bail!(
                    Construction,
                    "a face's boundary leaves an end of the edge outside the round's end \
                     section ({} from where the ball touches); the round ends in its section, \
                     so only a boundary running along it is rounded",
                    hit.distance
                );
            }
            if which == 0 {
                found.0 = Some(hit.parameter);
            } else {
                found.1 = Some(hit.parameter);
            }
        }
        if let (Some(a), Some(b)) = found
            && a >= b
        {
            ogeom_bail!(
                Construction,
                "the rounds at the two ends of the edge cross on a face's boundary edge"
            );
        }
        cut_at.push(found);
    }
    // Nothing else of either face comes within the strip the round takes.
    let bounded_edge = Curve::Trimmed(Box::new(TrimmedCurve::new(
        curve.clone(),
        range.0,
        range.1,
        tol,
    )?));
    for (f, side) in sides.iter().enumerate() {
        let width = match &seat {
            Seat::Exact(exact, profiles) => {
                exact.strip_width(&profiles[f], f, exact.layout.flat(p))
            }
            Seat::Marched(marched) => marched_strip_width(marched, side, f, &curve, tol)?,
        };
        for ring in &side.loops {
            for other in ring {
                let forward = other.oriented(Orientation::Forward);
                if other.is_same(edge) || lead_outs.iter().any(|l| l.is_same(&forward)) {
                    continue;
                }
                if least_distance(model, other, &bounded_edge, tol)?
                    <= width + reach + tol.confusion()
                {
                    ogeom_bail!(
                        Construction,
                        "another part of a face's boundary comes within the strip the round \
                         takes from it; the round could cross it"
                    );
                }
            }
        }
    }

    // Assembly: the contact vertices, the lines of contact with their
    // images on each face, the round, the cut boundary edges, the faces
    // rebuilt around them.
    let mut corners: Vec<[Shape; 2]> = Vec::with_capacity(2);
    for f in 0..2 {
        let a = make_vertex(model, seat.end_contact(f, 0, stations)).shape;
        let b = if closed {
            a.clone()
        } else {
            make_vertex(model, seat.end_contact(f, 1, stations)).shape
        };
        if let Seat::Marched(marched) = &seat {
            let widened = Tolerance::new_in(marched.fit_target, tol)?;
            model.widen(&a, widened)?;
            model.widen(&b, widened)?;
        }
        corners.push([a, b]);
    }
    let corners = [corners[0].clone(), corners[1].clone()];
    // Each rail is stored running up the stations; `along_edge` is it as
    // the rounded edge runs, which is how it takes the edge's place.
    let rising = stations.0 <= stations.1;
    let run = if rising {
        stations
    } else {
        (stations.1, stations.0)
    };
    let mut rails = Vec::with_capacity(2);
    let mut along_edge = Vec::with_capacity(2);
    for (f, side) in sides.iter().enumerate() {
        let (from, to) = if rising { (0, 1) } else { (1, 0) };
        let (rail_curve, rail_range) = match &seat {
            Seat::Exact(exact, _) => exact.contact_run(f, run, tol)?,
            Seat::Marched(marched) => {
                let border = marched.border(f, tol)?;
                let domain = border.domain();
                (border, domain)
            }
        };
        let rail = make_edge_between(
            model,
            rail_curve,
            rail_range,
            &corners[f][from],
            &corners[f][to],
            tol,
        )?
        .shape;
        if let Seat::Marched(marched) = &seat {
            model.widen(&rail, Tolerance::new_in(marched.fit_target, tol)?)?;
        }
        let (edge_image, image_range) =
            occurrence_image(model, &side.loops[side.wire][side.at], side.surface_id)?;
        let near = edge_image.point_at(if rising { image_range.0 } else { image_range.1 }, tol)?;
        attach_image(
            model,
            &rail,
            side.surface_id,
            &side.surface,
            Some(near),
            tol,
        )?;
        along_edge.push(if rising {
            rail.clone()
        } else {
            rail.reversed()
        });
        rails.push(rail);
    }
    let rails = [rails[0].clone(), rails[1].clone()];
    let ordered = if rising {
        corners.clone()
    } else {
        [
            [corners[0][1].clone(), corners[0][0].clone()],
            [corners[1][1].clone(), corners[1][0].clone()],
        ]
    };
    let away = concave < 0.0;
    let round = match &seat {
        Seat::Exact(exact, _) => {
            if closed {
                let surface = exact.surface(run, tol)?;
                let band =
                    ogeom_algo::make_revolution_band(model, &surface, &rails[0], &rails[1], tol)?;
                oriented_round(
                    model,
                    band,
                    away,
                    |q| exact.centre(exact.layout.station(q)),
                    tol,
                )?
            } else {
                exact_open_round(model, exact, run, &rails, &ordered, away, tol)?
            }
        }
        Seat::Marched(marched) => marched_round(
            model,
            marched,
            [
                core::slice::from_ref(&rails[0]),
                core::slice::from_ref(&rails[1]),
            ],
            &corners,
            true,
            away,
            tol,
        )?,
    };

    let mut history = History::new();
    let mut swaps: Vec<(Shape, Vec<Shape>)> = Vec::with_capacity(cuts.len() + 1);
    for (cut, found) in cuts.iter().zip(&cut_at) {
        let (_, lead_range) = edge_curve(model, &cut.old, tol)?;
        let Some((s, e)) = edge_vertices(model, &cut.old)? else {
            ogeom_bail!(Construction, "a boundary edge has no vertices");
        };
        let (from, lo) = match (cut.start, found.0) {
            (Some((f, k)), Some(t)) => (corners[f][k].clone(), t),
            _ => (s, lead_range.0),
        };
        let (to, hi) = match (cut.end, found.1) {
            (Some((f, k)), Some(t)) => (corners[f][k].clone(), t),
            _ => (e, lead_range.1),
        };
        let piece = piece_of(model, &cut.old, cut.surface, (lo, hi), &from, &to, tol)?;
        history.modify(&cut.old, piece.clone());
        swaps.push((cut.old.clone(), vec![piece]));
    }
    let mut replaced = Vec::with_capacity(2);
    for (f, side) in sides.iter().enumerate() {
        // Each face takes the cuts of its own loop only.
        let mut swap: Vec<(Shape, Vec<Shape>)> = cuts
            .iter()
            .zip(&swaps)
            .filter(|(cut, _)| cut.sides.contains(&f))
            .map(|(_, swap)| swap.clone())
            .collect();
        swap.push((
            edge.oriented(Orientation::Forward),
            vec![along_edge[f].clone()],
        ));
        let face = rebuilt_face(
            model,
            &side.face,
            side.surface_id,
            side.tolerance,
            &swap,
            tol,
        )?;
        if side.surface.is_periodic_u() || side.surface.is_periodic_v() {
            let wires = model.children_of(&face.oriented(Orientation::Forward))?;
            ogeom_algo::chain_wire_branches(model, side.surface_id, &wires, tol)?;
        }
        history.modify(&side.face, face.clone());
        replaced.push((side.face.clone(), face));
    }
    let faces_now = explore_unique(model, shell, ShapeType::Face)?;
    let mut shell_faces: Vec<Shape> = faces_now
        .iter()
        .map(|face| {
            replaced
                .iter()
                .find(|(old, _)| old.is_same(face))
                .map_or_else(|| face.clone(), |(_, new)| new.clone())
        })
        .collect();
    shell_faces.push(round.clone());
    let rounded = model.add_shell(&shell_faces)?;
    history.modify(shell, rounded.clone());
    history.delete(edge);
    history.delete(&v0);
    if !closed {
        history.delete(&v1);
    }
    history.generate(edge, round);
    Ok(Built::new(rounded, history))
}

/// The round over an open run of an exact seat from station `span.0` to
/// `span.1`: its two lines of contact (`rails`, each running from the
/// first station to the last) and the ball's arcs at the ends.
fn exact_open_round(
    model: &mut Model,
    exact: &Exact,
    span: (f64, f64),
    rails: &[Shape; 2],
    corners: &[[Shape; 2]; 2],
    away: bool,
    tol: Tolerances,
) -> OgeomResult<Shape> {
    let mut arcs = Vec::with_capacity(2);
    for (k, s) in [span.0, span.1].into_iter().enumerate() {
        let (arc, arc_range) = exact.arc(s, tol)?;
        arcs.push(
            make_edge_between(model, arc, arc_range, &corners[0][k], &corners[1][k], tol)?.shape,
        );
    }
    let surface = exact.surface(span, tol)?;
    let edges = vec![
        arcs[0].clone(),
        rails[1].clone(),
        arcs[1].reversed(),
        rails[0].reversed(),
    ];
    let face = face_from_edges(model, surface, &edges, tol)?;
    oriented_round(
        model,
        face,
        away,
        |q| exact.centre(exact.layout.station(q)),
        tol,
    )
}

/// The marched seat between the two faces along the edge's curve over
/// `range`, with exact sections at both ends.
fn marched_seat(
    sides: &[Beside],
    curve: &Curve,
    range: (f64, f64),
    concave: f64,
    radius: f64,
    tol: Tolerances,
) -> OgeomResult<Marched> {
    let guide = Curve::Trimmed(Box::new(TrimmedCurve::new(
        curve.clone(),
        range.0,
        range.1,
        tol,
    )?));
    let sign = |side: &Beside| -> i8 {
        let flipped = side.face.orientation() == Orientation::Reversed;
        if (concave > 0.0) != flipped { 1 } else { -1 }
    };
    let ball_sides = Sides {
        first: sign(&sides[0]),
        second: sign(&sides[1]),
    };
    let (first, second) = (&sides[0].surface, &sides[1].surface);
    let walked = march_blend_sided(
        first,
        second,
        radius,
        &guide,
        ball_sides,
        Marching::default(),
        tol,
    )?;
    if walked.len() < 2 {
        ogeom_bail!(
            NotDone,
            "the rolling ball's march along the edge gave too few stations to fit a round"
        );
    }
    let mut order: Vec<usize> = (0..walked.len()).collect();
    order.sort_by(|&a, &b| walked.along[a].total_cmp(&walked.along[b]));
    let margin = (range.1 - range.0) * 1e-6;
    let inner: Vec<usize> = order
        .into_iter()
        .filter(|&i| walked.along[i] > range.0 + margin && walked.along[i] < range.1 - margin)
        .collect();
    let (Some(&head), Some(&tail)) = (inner.first(), inner.last()) else {
        ogeom_bail!(
            NotDone,
            "the rolling ball's march stayed at the edge's ends; there is nothing to fit"
        );
    };
    let near = |i: usize| -> [f64; 4] {
        [
            walked.on_first[i].0,
            walked.on_first[i].1,
            walked.on_second[i].0,
            walked.on_second[i].1,
        ]
    };
    let mut blend = MarchedBlend {
        spine: Vec::with_capacity(inner.len() + 2),
        on_first: Vec::with_capacity(inner.len() + 2),
        on_second: Vec::with_capacity(inner.len() + 2),
        touch_first: Vec::with_capacity(inner.len() + 2),
        touch_second: Vec::with_capacity(inner.len() + 2),
        along: Vec::with_capacity(inner.len() + 2),
        sides: ball_sides,
        stopped: walked.stopped,
    };
    let push_exact = |blend: &mut MarchedBlend, at: f64, seed: [f64; 4]| -> OgeomResult<()> {
        let x = seat_section(first, second, radius, &guide, ball_sides, at, seed, tol).map_err(
            |_| {
                ogeom_core::ogeom_err!(
                    Construction,
                    "the ball does not seat between the faces at an end of the edge"
                )
            },
        )?;
        let p1 = first.point_at(x[0], x[1], tol)?;
        let p2 = second.point_at(x[2], x[3], tol)?;
        let (du, dv) = first.d1_at(x[0], x[1], tol)?;
        let n = du.cross(dv).normalized(tol)?;
        blend
            .spine
            .push(p1 + n * (f64::from(ball_sides.first) * radius));
        blend.on_first.push((x[0], x[1]));
        blend.on_second.push((x[2], x[3]));
        blend.touch_first.push(p1);
        blend.touch_second.push(p2);
        blend.along.push(x[4]);
        Ok(())
    };
    push_exact(&mut blend, range.0, near(head))?;
    for &i in &inner {
        blend.spine.push(walked.spine[i]);
        blend.on_first.push(walked.on_first[i]);
        blend.on_second.push(walked.on_second[i]);
        blend.touch_first.push(walked.touch_first[i]);
        blend.touch_second.push(walked.touch_second[i]);
        blend.along.push(walked.along[i]);
    }
    push_exact(&mut blend, range.1, near(tail))?;
    let band = fit_open_band(&blend, radius, [false, false], tol)?;
    Ok(Marched {
        blend,
        band,
        fit_target: band_fit_target(tol),
    })
}

/// How far a marched seat's strip reaches along a face from the edge: the
/// longest walk on the face's surface from the edge to the line of contact
/// at any station, along the straight line between them in the chart.
fn marched_strip_width(
    marched: &Marched,
    side: &Beside,
    f: usize,
    edge: &Curve,
    tol: Tolerances,
) -> OgeomResult<f64> {
    const STEPS: usize = 16;
    let surface = &side.surface;
    let ((ua, ub), (va, vb)) = surface.domain();
    let blend = &marched.blend;
    let mut widest = 0.0_f64;
    for i in 0..blend.len() {
        let touch = if f == 0 {
            blend.on_first[i]
        } else {
            blend.on_second[i]
        };
        let crease =
            project_on_surface(surface, edge.point_at(blend.along[i], tol)?, 24, tol)?.parameters;
        let unwrap = |periodic: bool, span: f64, from: f64, to: f64| {
            if periodic && span > 0.0 {
                to - ((to - from) / span).round() * span
            } else {
                to
            }
        };
        let target = (
            unwrap(surface.is_periodic_u(), ub - ua, crease.0, touch.0),
            unwrap(surface.is_periodic_v(), vb - va, crease.1, touch.1),
        );
        let mut length = 0.0;
        let mut previous = surface.point_at(crease.0, crease.1, tol)?;
        for k in 1..=STEPS {
            #[allow(clippy::cast_precision_loss)]
            let w = (k as f64) / (STEPS as f64);
            let q = surface.point_at(
                crease.0 + (target.0 - crease.0) * w,
                crease.1 + (target.1 - crease.1) * w,
                tol,
            )?;
            length += q.distance(previous);
            previous = q;
        }
        widest = widest.max(length);
    }
    Ok(widest * 1.05)
}

/// The marched round's face: the band bounded by its rows at the ends and
/// the `rails` along the lines of contact, each running from the first
/// station to the last. Rails `on_borders` are the band's own borders and
/// carry its border lines as their images; any other rail carries its
/// image fitted onto the band.
pub(crate) fn marched_round(
    model: &mut Model,
    marched: &Marched,
    rails: [&[Shape]; 2],
    corners: &[[Shape; 2]; 2],
    on_borders: bool,
    away: bool,
    tol: Tolerances,
) -> OgeomResult<Shape> {
    let band: SurfaceGeometry = marched.band.clone().into();
    let (u_dom, v_dom) = band.domain();
    let band_id = model.geometry_mut().add_surface(band.clone());
    let widened = Tolerance::new_in(marched.fit_target, tol)?;
    let mut arcs = Vec::with_capacity(2);
    for (k, (start, end)) in corners[0].iter().zip(&corners[1]).enumerate() {
        let row = marched.row(k, tol)?;
        let arc = make_edge_between(model, row, u_dom, start, end, tol)?.shape;
        model.widen(&arc, widened)?;
        arcs.push(arc);
    }
    let iso = |at: Point2, along: Direction2, lo: f64, hi: f64| -> OgeomResult<PlanarCurve> {
        Ok(ogeom_geom::Line2d::over(Axis2::new(at, along), lo - 1.0, hi + 1.0)?.into())
    };
    for (f, u) in [(0, u_dom.0), (1, u_dom.1)] {
        if on_borders {
            // A rail on the band's border runs its whole length.
            let [rail] = rails[f] else {
                ogeom_bail!(
                    Invariant,
                    "a rail on the band's border is one edge, not {}",
                    rails[f].len()
                );
            };
            attach_pcurve(
                model,
                rail,
                iso(Point2::new(u, 0.0), Direction2::Y, v_dom.0, v_dom.1)?,
                band_id,
                Location::identity(),
                v_dom,
            )?;
        } else {
            for rail in rails[f] {
                let rail = rail.oriented(Orientation::Forward);
                attach_image(model, &rail, band_id, &band, None, tol)?;
            }
        }
    }
    for (k, v) in [(0, v_dom.0), (1, v_dom.1)] {
        attach_pcurve(
            model,
            &arcs[k],
            iso(Point2::new(0.0, v), Direction2::X, u_dom.0, u_dom.1)?,
            band_id,
            Location::identity(),
            u_dom,
        )?;
    }
    let mut ring = vec![arcs[0].clone()];
    ring.extend(rails[1].iter().cloned());
    ring.push(arcs[1].reversed());
    ring.extend(rails[0].iter().rev().map(Shape::reversed));
    let wire = make_wire(model, &ring, tol)?.shape;
    let face = make_face_on(model, band_id, std::slice::from_ref(&wire), tol)?.shape;
    let spine = marched.blend.spine.clone();
    oriented_round(model, face, away, |q| touching_ball(&spine, q), tol)
}

/// A closed-form seat between two faces: the ball, where it touches each
/// face, and the run of stations both faces reach.
pub(crate) struct FaceSeat {
    exact: Exact,
    stretches: Vec<Stretch>,
    /// The stations the round spans, or `None` for the whole turn.
    span: Option<(f64, f64)>,
    profiles: [Profile; 2],
    surfaces: Vec<SurfaceGeometry>,
    reads: Vec<(SurfaceId, Tolerance, Point, Vector)>,
}

impl FaceSeat {
    /// Whether the round runs the whole turn.
    pub(crate) const fn closed(&self) -> bool {
        self.span.is_none()
    }
}

/// Every ball of `radius` touching both faces, on the side each face's
/// normal points to, or behind both with `behind`, where the two faces'
/// surfaces share a direction or an axis: one in each corner where the two
/// surfaces cross and the ball touches both faces (a drum's flat and its
/// wall meet in two creases).
///
/// Corners whose rounds could meet are refused: each corner between its
/// round and its crease lies, in the section, within the larger of its
/// crease's distances to the two contacts. Distance from the crease is
/// convex, so it is greatest on the corner's boundary; along a profile's
/// short arc from the crease, and along the ball's arc, which faces the
/// crease, it is greatest at an end. Where two such discs meet, the
/// corners are still taken where a line parts the convex polygons
/// [`corner_hull`] holds them in.
pub(crate) fn face_seats(
    model: &mut Model,
    faces: [&Shape; 2],
    radius: f64,
    behind: bool,
    tol: Tolerances,
) -> OgeomResult<Vec<FaceSeat>> {
    let mut surfaces = Vec::with_capacity(2);
    let mut reads = Vec::with_capacity(2);
    for face in faces {
        let (id, surface, tolerance) = unplaced_face(model, face)?;
        let (p, n) = ogeom_algo::face_normal(model, face, tol)?;
        surfaces.push(surface);
        reads.push((id, tolerance, p, n));
    }
    let Some((layout, profiles)) = shared_layout(&surfaces, tol)? else {
        ogeom_bail!(
            Construction,
            "a round between two faces that share no edge is built where it has a closed \
             form: planes and cylinders along one direction, or planes, cylinders, cones, \
             spheres and tori about one axis; these two faces share neither"
        );
    };
    let side = if behind { "back" } else { "front" };
    let mut ball_sides = [0.0; 2];
    for f in 0..2 {
        let (_, _, p, n) = reads[f];
        let flip = if behind { -1.0 } else { 1.0 };
        ball_sides[f] = profile_sign(&profiles[f], &layout, p, n)? * flip;
    }
    let candidates = seatings(profiles, ball_sides, radius, tol)?;
    if candidates.is_empty() {
        ogeom_bail!(
            Construction,
            "no ball of radius {radius} touches the {side} of both faces' surfaces"
        );
    }

    // The stations each face spans, a little widened: its line of contact
    // is cut where it leaves the face, and stays inside the window of the
    // face's surface, which reaches a little past the face.
    let extents = [
        station_extent(model, &layout, faces[0], tol)?,
        station_extent(model, &layout, faces[1], tol)?,
    ];

    let mut seated = Vec::new();
    let (mut unmade, mut made) = (None, false);
    for section in candidates {
        let exact = match (Exact {
            layout,
            section,
            radius,
        })
        .checked(tol)
        {
            Ok(exact) => exact,
            Err(why) => {
                unmade = Some(why);
                continue;
            }
        };
        made = true;
        let mut found = Vec::with_capacity(2);
        for (f, face) in faces.iter().enumerate() {
            if !layout.turns() {
                let ends = [
                    exact.contact(f, extents[f].0),
                    exact.contact(f, extents[f].1),
                ];
                hold_line(model, reads[f].0, &mut surfaces[f], ends)?;
            }
            match contact_stretch(model, face, &exact, f, extents[f], tol)? {
                Some(stretch) => found.push(stretch),
                None => break,
            }
        }
        if found.len() == 2 {
            seated.push((exact, found));
        }
    }
    // Every ball the surfaces seat fails to make a round: that is why.
    if let (Some(why), false) = (unmade, made) {
        return Err(why);
    }
    if seated.is_empty() {
        ogeom_bail!(
            Construction,
            "a ball of radius {radius} touching the {side} of both faces' surfaces does not \
             touch both faces; it misses at least one of them"
        );
    }
    if seated.len() > 1 {
        let mut reaches = Vec::with_capacity(seated.len());
        for (exact, _) in &seated {
            let section = exact.section;
            let Some(crease) =
                crossings(profiles[0], profiles[1], tol)
                    .into_iter()
                    .min_by(|p, q| {
                        norm2(sub2(*p, section.centre)).total_cmp(&norm2(sub2(*q, section.centre)))
                    })
            else {
                ogeom_bail!(
                    Construction,
                    "the two faces' surfaces do not meet, so there is no corner between them \
                     for the round to take off or fill"
                );
            };
            let reach = section
                .contacts
                .iter()
                .map(|c| norm2(sub2(*c, crease)))
                .fold(0.0, f64::max);
            let hull = corner_hull(section, crease, profiles);
            reaches.push((crease, reach, hull));
        }
        for (i, (p, a, one)) in reaches.iter().enumerate() {
            for (q, b, other) in &reaches[i + 1..] {
                let apart = norm2(sub2(*p, *q)) > a + b + tol.confusion()
                    || matches!((one, other), (Some(one), Some(other))
                        if parted(one, other, tol.confusion()));
                if !apart {
                    ogeom_bail!(
                        Construction,
                        "more than one ball of radius {radius} touches the {side} of both \
                         faces, in corners whose rounds could meet; which corner to round is \
                         ambiguous"
                    );
                }
            }
        }
    }

    let mut seats = Vec::with_capacity(seated.len());
    for (exact, stretches) in seated {
        // The run the round spans: where both lines of contact lie on their
        // faces.
        let closed = [stretches[0].closed, stretches[1].closed];
        let span = match closed {
            [true, true] => None,
            [false, false] => {
                let (a0, a1) = stretches[0].span;
                let (mut b0, mut b1) = stretches[1].span;
                if layout.turns() {
                    let best = [-TAU, 0.0, TAU]
                        .into_iter()
                        .max_by(|x, y| {
                            let o = |k: f64| a1.min(b1 + k) - a0.max(b0 + k);
                            o(*x).total_cmp(&o(*y))
                        })
                        .unwrap_or(0.0);
                    b0 += best;
                    b1 += best;
                }
                let (lo, hi) = (a0.max(b0), a1.min(b1));
                if hi - lo <= tol.parametric() {
                    ogeom_bail!(
                        Construction,
                        "the two faces reach the round over stretches of the corner that do \
                         not overlap"
                    );
                }
                Some((lo, hi))
            }
            // One line closes on its face and the other runs across its
            // own: the round spans the open one's run.
            [true, false] => Some(stretches[1].span),
            [false, true] => Some(stretches[0].span),
        };
        seats.push(FaceSeat {
            exact,
            stretches,
            span,
            profiles,
            surfaces: surfaces.clone(),
            reads: reads.clone(),
        });
    }
    Ok(seats)
}

/// A convex polygon, as its corners, holding the corner of a seat's
/// section between the ball's arc and the crease. The corner's boundary
/// runs along each profile from the crease to its contact (a segment, or
/// the circle's short arc) and back along the ball's arc, which faces the
/// crease. A circular arc short of a half turn lies in the triangle of its
/// ends and the meeting point of its end tangents, so the corner lies in
/// the hull of the crease, the contacts and those meeting points. `None`
/// where an arc reaches a half turn, its tangents parallel.
fn corner_hull(section: Section, crease: P2, profiles: [Profile; 2]) -> Option<Vec<P2>> {
    // Where the tangents at the ends of the short arc from `p` to `q`
    // about `centre` meet: along the bisector, the arc's radius over the
    // cosine of half its turn.
    let apex = |centre: P2, p: P2, q: P2| -> Option<P2> {
        let (u, v) = (sub2(p, centre), sub2(q, centre));
        let size = norm2(u);
        let sum = add2(scale2(u, 1.0 / size), scale2(v, 1.0 / norm2(v)));
        let length = norm2(sum);
        let apex = add2(centre, scale2(sum, 2.0 * size / (length * length)));
        (apex.0.is_finite() && apex.1.is_finite()).then_some(apex)
    };
    let mut corners = vec![crease, section.contacts[0], section.contacts[1]];
    corners.push(apex(
        section.centre,
        section.contacts[0],
        section.contacts[1],
    )?);
    for (profile, contact) in profiles.into_iter().zip(section.contacts) {
        if let Profile::Circle { centre, .. } = profile {
            corners.push(apex(centre, crease, contact)?);
        }
    }
    Some(corners)
}

/// Whether a line parts two convex polygons, given by their corners, by
/// more than `margin`. Two convex polygons apart have a parting line
/// square to an edge of one of them, and every edge joins two corners.
fn parted(one: &[P2], other: &[P2], margin: f64) -> bool {
    let reach = |corners: &[P2], n: P2| {
        corners
            .iter()
            .map(|c| dot2(*c, n))
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), x| {
                (lo.min(x), hi.max(x))
            })
    };
    [one, other].into_iter().any(|corners| {
        corners.iter().enumerate().any(|(i, p)| {
            corners[i + 1..].iter().any(|q| {
                let edge = sub2(*q, *p);
                let size = norm2(edge);
                if size <= margin {
                    return false;
                }
                let n = scale2(perp2(edge), 1.0 / size);
                let ((a0, a1), (b0, b1)) = (reach(one, n), reach(other, n));
                a1 + margin < b0 || b1 + margin < a0
            })
        })
    })
}

/// The stations a face spans, read off its bounding box and a little
/// widened.
fn station_extent(
    model: &Model,
    layout: &Layout,
    face: &Shape,
    tol: Tolerances,
) -> OgeomResult<(f64, f64)> {
    let mut lo = f64::INFINITY;
    let mut hi = f64::NEG_INFINITY;
    for corner in shape_bounds(model, face, tol)?.corners() {
        let s = layout.station(corner);
        lo = lo.min(s);
        hi = hi.max(s);
    }
    let pad = ((hi - lo).abs() * 1e-3).max(tol.confusion() * 1e3);
    Ok((lo - pad, hi + pad))
}

/// The two faces' surfaces as they stand, to put back where the faces'
/// windows were widened for a round that is not made.
pub(crate) fn surfaces_of(
    model: &Model,
    faces: [&Shape; 2],
) -> OgeomResult<Vec<(SurfaceId, SurfaceGeometry)>> {
    let mut held = Vec::with_capacity(2);
    for face in faces {
        let Some(NodeData::Face(data)) = model.node(face).map(|n| n.data()) else {
            ogeom_bail!(Dangling, "face is not in this model");
        };
        if let Some(surface) = model.geometry().surface(data.surface) {
            held.push((data.surface, surface.clone()));
        }
    }
    Ok(held)
}

/// Surfaces put back as [`surfaces_of`] held them.
pub(crate) fn put_back(model: &mut Model, held: Vec<(SurfaceId, SurfaceGeometry)>) {
    for (id, surface) in held {
        if let Some(slot) = model.geometry_mut().surface_mut(id) {
            *slot = surface;
        }
    }
}

/// A plane's or a cylinder's window grown, where it does not already, to
/// hold the line between `ends`, the same surface written back as the
/// face's own, so a line of contact cut over the face's extent along an
/// extruded layout stands on it.
///
/// The extent is read off the face's bounding box, which can reach past the
/// face, and so past a window that holds the face tightly (a drum's wall
/// over its height). The line lies on the surface, along a plane or along
/// a cylinder's axis, so it lies in the window where both its ends do.
fn hold_line(
    model: &mut Model,
    id: SurfaceId,
    surface: &mut SurfaceGeometry,
    ends: [Point; 2],
) -> OgeomResult<()> {
    let grown =
        |(lo, hi): (f64, f64), at: [f64; 2]| (lo.min(at[0]).min(at[1]), hi.max(at[0]).max(at[1]));
    let wider: SurfaceGeometry = match &*surface {
        SurfaceGeometry::Plane(plane) => {
            let frame = plane.plane().frame();
            let (x, y) = (frame.x().vector(), frame.y().vector());
            let chart = ends.map(|p| p - frame.origin());
            let (u, v) = plane.domain();
            let wider = (
                grown(u, chart.map(|d| d.dot(x))),
                grown(v, chart.map(|d| d.dot(y))),
            );
            if wider == (u, v) {
                return Ok(());
            }
            ogeom_geom::PlaneSurface::over(plane.plane(), wider.0, wider.1)?.into()
        }
        SurfaceGeometry::Cylinder(cylinder) => {
            let frame = cylinder.cylinder().frame();
            let (_, h) = cylinder.domain();
            let wider = grown(
                h,
                ends.map(|p| (p - frame.origin()).dot(frame.z().vector())),
            );
            if wider == h {
                return Ok(());
            }
            CylinderSurface::new(cylinder.cylinder(), wider)?.into()
        }
        _ => return Ok(()),
    };
    if let Some(held) = model.geometry_mut().surface_mut(id) {
        *held = wider.clone();
    }
    *surface = wider;
    Ok(())
}

/// The solid between a seat's round and the corner it rounds: the section
/// bounded by the two faces' surfaces, from where they cross to where the
/// ball touches each, and by the ball's arc, swept over the run. Where the
/// edges of `solid` along the crease end inside an open run, the run ends
/// there: past it the crease is no corner of the solid (a crease running
/// off a block's side while the ball still rolls over its top), and the
/// sweep stops in the ball's section through the edges' end. With it, two
/// points beside the middle of the round where the solid being blended
/// says which side of the faces the ball rolls on: one inside the wedge,
/// just off the arc, where it says whether the corner is material, and one
/// as far inside the ball, where it says whether the ball's lune is; and
/// the run swept, its first station and how far it goes.
pub(crate) fn corner_wedge(
    model: &mut Model,
    seat: &FaceSeat,
    solid: &Shape,
    tol: Tolerances,
) -> OgeomResult<(Shape, [Point; 2], (f64, f64))> {
    let exact = &seat.exact;
    let layout = exact.layout;
    let section = exact.section;
    let Some(crease) = crossings(seat.profiles[0], seat.profiles[1], tol)
        .into_iter()
        .min_by(|p, q| norm2(sub2(*p, section.centre)).total_cmp(&norm2(sub2(*q, section.centre))))
    else {
        ogeom_bail!(
            Construction,
            "the two faces' surfaces do not meet, so there is no corner between them for \
             the round to take off or fill"
        );
    };
    let mut stopped = [false, false];
    let (s0, turn) = match seat.span {
        Some((mut lo, mut hi)) => {
            let ends = crate::pair_marched::crease_edge_ends(
                model,
                solid,
                &crease_line(&layout, crease, tol)?,
                layout.turns(),
                (lo, hi),
                tol,
            )?;
            if let Some((s, _)) = ends[0] {
                lo = s;
                stopped[0] = true;
            }
            if let Some((s, _)) = ends[1] {
                hi = s;
                stopped[1] = true;
            }
            (lo, hi - lo)
        }
        None => (0.0, TAU),
    };
    // Where the crease's edges end on a planar face oblique to the crease,
    // the section there would stop short of the face and leave the corner
    // between them: the sweep runs on past that end until its section has
    // left the solid across that face, within four radii, as a straight
    // band's run-out is read, and the wedge is cut back to the face's
    // plane. The run the round is read over stays the crease's own.
    let run = (s0, turn);
    let (s0, turn, trims) = {
        let speed = {
            let h = 1e-6;
            layout
                .lift(crease, s0 + h)
                .distance(layout.lift(crease, s0))
                / h
        };
        let mut window = [s0, s0 + turn];
        let mut trims = Vec::new();
        for (slot, sign) in [(0_usize, -1.0), (1, 1.0)] {
            if !stopped[slot] || speed <= tol.confusion() {
                continue;
            }
            let end = window[slot];
            let at = layout.lift(crease, end);
            let ahead = (layout.lift(crease, end + sign * 1e-6) - at) / (1e-6 * speed);
            let Some(face) = crate::support::oblique_end_face(model, solid, at, ahead, tol)? else {
                continue;
            };
            let step = exact.radius / 8.0 / speed;
            let reach = 4.0 * exact.radius / speed;
            let section = |t: f64| {
                let s = end + sign * t;
                Ok([
                    layout.lift(crease, s),
                    exact.contact(0, s),
                    exact.contact(1, s),
                ])
            };
            if let Some(past) =
                crate::support::run_out_past(model, solid, face, step, reach, &section, tol)?
            {
                window[slot] = end + sign * past;
                trims.push(face);
            }
        }
        // A run that would close the turn running on keeps its ends.
        if layout.turns() && window[1] - window[0] >= TAU - tol.angular() {
            (s0, turn, Vec::new())
        } else {
            (window[0], window[1] - window[0], trims)
        }
    };
    for contact in section.contacts {
        if norm2(sub2(contact, crease)) <= tol.confusion() {
            ogeom_bail!(
                Construction,
                "the ball touches a face where the two surfaces cross; there is no corner \
                 between the round and the crease"
            );
        }
    }
    let apex = layout.lift(crease, s0);
    let ends = [exact.contact(0, s0), exact.contact(1, s0)];
    let apex_v = make_vertex(model, apex).shape;
    let end_v = [
        make_vertex(model, ends[0]).shape,
        make_vertex(model, ends[1]).shape,
    ];
    let normal = layout
        .lift_vector((1.0, 0.0), s0)
        .cross(layout.lift_vector((0.0, 1.0), s0));
    let normal = Direction::new(normal, tol)?;
    // Each leg runs along its face's profile between the crease and the
    // ball's touch: a segment, or the short arc of a circle.
    let mut legs = Vec::with_capacity(2);
    for f in 0..2 {
        let leg = match seat.profiles[f] {
            Profile::Line { .. } => {
                segment_between(model, (&apex_v, apex), (&end_v[f], ends[f]), tol)?
            }
            Profile::Circle { centre, radius } => {
                let centre = layout.lift(centre, s0);
                let (from, to) = (apex - centre, ends[f] - centre);
                let axis = from.cross(to);
                let sweep = axis.magnitude().atan2(from.dot(to));
                let frame = Frame::new(
                    centre,
                    Direction::new(axis, tol)?,
                    Direction::new(from, tol)?,
                    tol,
                )?;
                let circle = Curve::Circle(ogeom_geom::CircleCurve::new(Circle::new(
                    frame, radius, tol,
                )?));
                make_edge_between(model, circle, (0.0, sweep), &apex_v, &end_v[f], tol)?.shape
            }
        };
        legs.push(leg);
    }
    let (arc, range) = exact.arc(s0, tol)?;
    let arc = make_edge_between(model, arc, range, &end_v[0], &end_v[1], tol)?.shape;
    let reach = (apex.distance(ends[0]).max(apex.distance(ends[1])) + exact.radius) * 2.0;
    let plane = ogeom_geom::PlaneSurface::over(
        ogeom_math::Plane::through(apex, normal),
        (-reach, reach),
        (-reach, reach),
    )?;
    let face = face_from_edges(
        model,
        plane.into(),
        &[legs[0].clone(), arc, legs[1].reversed()],
        tol,
    )?;
    let mut wedge = match layout {
        Layout::Extruded { along, .. } => {
            ogeom_algo::make_prism(model, &face, along * turn, tol)?.shape
        }
        Layout::Revolved { origin, axis, .. } => {
            let axis = Axis {
                location: origin,
                direction: Direction::new(axis, tol)?,
            };
            ogeom_algo::make_revolution(model, &face, axis, turn, tol)?.shape
        }
    };
    for plane in trims {
        wedge = crate::support::trimmed_wedge(model, &wedge, plane, reach * 4.0, tol)?;
    }

    // Just off the middle of the ball's arc, toward the crease.
    let bisector = add2(
        sub2(section.contacts[0], section.centre),
        sub2(section.contacts[1], section.centre),
    );
    let on_arc = add2(
        section.centre,
        scale2(bisector, exact.radius / norm2(bisector)),
    );
    let gap = norm2(sub2(crease, on_arc));
    let toward = scale2(sub2(crease, on_arc), 1.0 / gap);
    let off = gap.min(exact.radius) * 0.1;
    let probe = add2(on_arc, scale2(toward, off));
    let within = add2(on_arc, scale2(bisector, -off / norm2(bisector)));
    let middle = run.0 + run.1 / 2.0;
    Ok((
        wedge,
        [layout.lift(probe, middle), layout.lift(within, middle)],
        run,
    ))
}

/// The crease at the section point `crease` swept along the layout, its
/// parameter the station.
fn crease_line(layout: &Layout, crease: P2, tol: Tolerances) -> OgeomResult<Curve> {
    match *layout {
        Layout::Extruded { along, .. } => Ok(Curve::Line(LineCurve::new(Axis {
            location: layout.lift(crease, 0.0),
            direction: Direction::new(along, tol)?,
        }))),
        Layout::Revolved {
            origin, axis, x, ..
        } => {
            let frame = Frame::new(
                origin + axis * crease.1,
                Direction::new(axis, tol)?,
                Direction::new(x, tol)?,
                tol,
            )?;
            Ok(Curve::Circle(ogeom_geom::CircleCurve::new(Circle::new(
                frame, crease.0, tol,
            )?)))
        }
    }
}

/// A point inside a seat's ball, somewhere along the run `(s0, turn)`, of a
/// face of `solid` other than the two `faces`; `None` where none is found.
pub(crate) fn face_inside_seat(
    model: &mut Model,
    solid: &Shape,
    faces: [&Shape; 2],
    seat: &FaceSeat,
    run: (f64, f64),
    tol: Tolerances,
) -> OgeomResult<Option<Point>> {
    let exact = &seat.exact;
    let section = exact.section;
    if let Some(at) = face_inside_ball(
        model,
        solid,
        faces,
        &exact.layout,
        Sector::new(section.centre, section.contacts, exact.radius),
        run,
        tol,
    )? {
        return Ok(Some(at));
    }
    let Some(crease) = crossings(seat.profiles[0], seat.profiles[1], tol)
        .into_iter()
        .min_by(|p, q| norm2(sub2(*p, section.centre)).total_cmp(&norm2(sub2(*q, section.centre))))
    else {
        return Ok(None);
    };
    face_inside_swept(
        model,
        solid,
        faces,
        &exact.layout,
        [
            section.centre,
            crease,
            section.contacts[0],
            section.contacts[1],
        ],
        exact.radius,
        run,
        tol,
    )
}

/// A point of a face of `solid` other than the two `faces` inside the ball
/// of `radius` centred on the line through `centre` along `along`, at a
/// station `(p - centre) . along` inside `run`; `None` where none is found.
/// `crease` and `contacts` are where the faces' planes meet and where the
/// ball touches them in the section through `centre`.
#[allow(clippy::too_many_arguments, reason = "one ball and its run")]
pub(crate) fn face_inside_rolling_ball(
    model: &mut Model,
    solid: &Shape,
    faces: [&Shape; 2],
    [centre, crease]: [Point; 2],
    contacts: [Point; 2],
    along: Vector,
    radius: f64,
    run: (f64, f64),
    tol: Tolerances,
) -> OgeomResult<Option<Point>> {
    let layout = Layout::extruded(centre, along, tol)?;
    let flat = [centre, crease, contacts[0], contacts[1]].map(|p| layout.flat(p));
    let sector = Sector::new(flat[0], [flat[2], flat[3]], radius);
    if let Some(at) = face_inside_ball(model, solid, faces, &layout, sector, run, tol)? {
        return Ok(Some(at));
    }
    face_inside_swept(model, solid, faces, &layout, flat, radius, run, tol)
}

/// A point of any face of `solid` other than the two `faces`, and other
/// than the faces the run ends on or the corner runs along, inside the
/// ball of `radius` swept along `layout` over the run `(s0, turn)`, as
/// [`face_inside_balls`](crate::between::face_inside_balls) finds it. `at`
/// holds the section's ball centre, crease and two contacts. A run once
/// round an axis has no ends.
#[allow(clippy::too_many_arguments, reason = "one ball and its run")]
fn face_inside_swept(
    model: &mut Model,
    solid: &Shape,
    faces: [&Shape; 2],
    layout: &Layout,
    at: [P2; 4],
    radius: f64,
    (s0, turn): (f64, f64),
    tol: Tolerances,
) -> OgeomResult<Option<Point>> {
    /// The intervals the run is first read over.
    const STATIONS: u32 = 16;
    let [centre, crease, first, second] = at;
    // A circle's parameter is its angle from the layout's `x`, read from
    // zero.
    let from = if layout.turns() {
        s0.rem_euclid(TAU)
    } else {
        s0
    };
    let run = (from, from + turn);
    let stations = (0..=STATIONS)
        .map(|k| turn.mul_add(f64::from(k) / f64::from(STATIONS), s0))
        .collect();
    let mut lines = Vec::with_capacity(3);
    for q in [crease, first, second] {
        lines.push((crease_line(layout, q, tol)?, run));
    }
    let round = layout.turns() && turn >= TAU - tol.angular();
    let ends = if round {
        Vec::new()
    } else {
        [crease, first, second]
            .into_iter()
            .flat_map(|q| [layout.lift(q, run.0), layout.lift(q, run.1)])
            .collect()
    };
    let centre_at = |s: f64| -> OgeomResult<Point> { Ok(layout.lift(centre, s)) };
    let lunes = SweptLunes {
        layout,
        sector: Sector::new(centre, [first, second], radius),
        run: (s0, turn),
    };
    let search =
        |model: &Model, face: &Shape, measure: &ogeom_algo::PointDistance, hint: Option<Point>| {
            if lunes.plane_clear(model, face, tol)? {
                return Ok(None);
            }
            lunes.face_inside(model, measure, hint, tol)
        };
    let rolling = crate::between::Rolling {
        radius,
        stations,
        centre: &centre_at,
        lines,
        ends,
        lunes: Some(&search),
    };
    crate::between::face_inside_balls(model, solid, faces, &rolling, tol)
}

/// The lune of a ball's section, the part of its disc between its centre
/// and its arc: the sector from the centre to the two contacts, the short
/// way round.
#[derive(Clone, Copy)]
struct Sector {
    centre: P2,
    radius: f64,
    /// The unit direction from the centre to the first contact.
    from: P2,
    /// The way the short arc turns from the first contact to the second,
    /// and how far.
    sense: f64,
    angle: f64,
}

impl Sector {
    fn new(centre: P2, contacts: [P2; 2], radius: f64) -> Self {
        let (sense, angle) = Section { centre, contacts }.turn();
        let a = sub2(contacts[0], centre);
        Self {
            centre,
            radius,
            from: scale2(a, 1.0 / norm2(a)),
            sense,
            angle,
        }
    }

    /// The least and the most of `n . u` over the unit directions `u` from
    /// the centre to the arc, `n` a unit vector: at the arc's ends, or one
    /// (minus one) where `n` (its opposite) turns within the arc.
    fn spread_along(&self, n: P2) -> (f64, f64) {
        let turned = |v: P2| {
            let t = (self.sense * cross2(self.from, v)).atan2(dot2(self.from, v));
            if t < 0.0 { t + TAU } else { t }
        };
        let beta = turned(n);
        let ends = [beta.cos(), (self.angle - beta).cos()];
        let lo = if turned(scale2(n, -1.0)) <= self.angle {
            -1.0
        } else {
            ends[0].min(ends[1])
        };
        let hi = if beta <= self.angle {
            1.0
        } else {
            ends[0].max(ends[1])
        };
        (lo, hi)
    }

    /// The point at distance `rho` from the centre, turned `alpha` from the
    /// first contact toward the second.
    fn at(&self, rho: f64, alpha: f64) -> P2 {
        let (sin, cos) = (self.sense * alpha).sin_cos();
        let (x, y) = self.from;
        add2(
            self.centre,
            scale2((x * cos - y * sin, x * sin + y * cos), rho),
        )
    }

    /// How deep `q` stands inside the sector: its distance from the
    /// sector's boundary, and -1 outside it. Inside, the boundary's
    /// nearest point is on the arc or on one of the two radii, and a radius
    /// is nearest along its line, the foot inside it, where the angle to it
    /// is under a right angle, and at the centre otherwise.
    fn depth(&self, q: P2) -> f64 {
        let w = sub2(q, self.centre);
        let m = norm2(w);
        let turned = (self.sense * cross2(self.from, w)).atan2(dot2(self.from, w));
        let beta = if turned < 0.0 { turned + TAU } else { turned };
        if m >= self.radius || beta > self.angle {
            return -1.0;
        }
        let to_radius = |b: f64| if b < PI / 2.0 { m * b.sin() } else { m };
        (self.radius - m)
            .min(to_radius(beta))
            .min(to_radius(self.angle - beta))
    }
}

/// The lunes of a ball rolled along a layout over a run: the sector of its
/// section at every station.
struct SweptLunes<'a> {
    layout: &'a Layout,
    sector: Sector,
    /// The run's first station and how far it goes.
    run: (f64, f64),
}

impl SweptLunes<'_> {
    /// Whether the station `s` lies on the run, to `slack` either way.
    fn on_run(&self, s: f64, slack: f64) -> bool {
        let (s0, turn) = self.run;
        if self.layout.turns() {
            turn + 2.0 * slack >= TAU || (s - s0 + slack).rem_euclid(TAU) <= turn + 2.0 * slack
        } else {
            (s0 - slack..=s0 + turn + slack).contains(&s)
        }
    }

    /// Whether `q` stands more than the confusion inside a lune at a station
    /// of the run, read to the confusion along it (about an axis, the
    /// confusion over `q`'s distance from it).
    fn holds(&self, q: Point, tol: Tolerances) -> bool {
        let flat = self.layout.flat(q);
        let slack = if self.layout.turns() {
            tol.confusion() / flat.0.abs().max(tol.confusion())
        } else {
            tol.confusion()
        };
        self.on_run(self.layout.station(q), slack) && self.sector.depth(flat) > tol.confusion()
    }

    /// Whether `face` is planar and its plane stands more than the
    /// confusion clear of every lune of a run swept along a direction. The
    /// signed distance from a plane is linear along such a run, so over the
    /// swept sectors it is least and most in the run's two end sections:
    /// at the centre there, or on the arc, where the sector's directions
    /// spread the plane's normal over [`Sector::spread_along`].
    fn plane_clear(&self, model: &Model, face: &Shape, tol: Tolerances) -> OgeomResult<bool> {
        use ogeom_geom::Transformable as _;
        if self.layout.turns() {
            return Ok(false);
        }
        let Some(NodeData::Face(data)) = model.node(face).map(|n| n.data()) else {
            return Ok(false);
        };
        let Some(surface @ SurfaceGeometry::Plane(_)) = model.geometry().surface(data.surface)
        else {
            return Ok(false);
        };
        let SurfaceGeometry::Plane(plane) = surface
            .clone()
            .transformed(&face.transform(model.datums())?, tol)?
        else {
            return Ok(false);
        };
        let frame = plane.plane().frame();
        let (at, normal) = (frame.origin(), frame.z().vector());
        let across = self.layout.flat_vector(normal, 0.0);
        let size = norm2(across);
        let (lo, hi) = if size > 0.0 {
            let (lo, hi) = self.sector.spread_along(scale2(across, 1.0 / size));
            (lo * size, hi * size)
        } else {
            (0.0, 0.0)
        };
        let radius = self.sector.radius;
        let (s0, turn) = self.run;
        let (mut least, mut most) = (f64::INFINITY, f64::NEG_INFINITY);
        for s in [s0, s0 + turn] {
            let g = normal.dot(self.layout.lift(self.sector.centre, s) - at);
            least = least.min(radius.mul_add(lo.min(0.0), g));
            most = most.max(radius.mul_add(hi.max(0.0), g));
        }
        Ok(least > tol.confusion() || most < -tol.confusion())
    }

    /// A point of the face `measure` reads lying more than the confusion
    /// inside a lune at a station of the run, `hint` tried first; `None`
    /// where the face is shown to reach into no lune by more than twice the
    /// confusion.
    ///
    /// The swept lunes are cut into cells, each a stretch of the sector's
    /// radius, of its angle and of the run. Every point of a cell lies
    /// within `e` of its middle point in the section, `e` half the radius's
    /// stretch and the outer radius times half the angle's, and a section
    /// point moves along the run at most its distance from the axis per
    /// radian about an axis and one per unit along a direction. A cell
    /// whose middle point stands farther from the face than those bounds
    /// add up to holds none of it, and a cell all within the confusion of
    /// the sector's boundary holds none deeper. Every other cell is halved
    /// across its widest stretch, until the face's nearest point to a
    /// middle point is found inside a lune at a station of the run.
    ///
    /// # Errors
    ///
    /// [`OgeomError::NotDone`](ogeom_core::OgeomError::NotDone) where the
    /// cells read reach [`LUNE_CELLS`] with neither found.
    fn face_inside(
        &self,
        model: &Model,
        measure: &ogeom_algo::PointDistance,
        hint: Option<Point>,
        tol: Tolerances,
    ) -> OgeomResult<Option<Point>> {
        if let Some(q) = hint.filter(|q| self.holds(*q, tol)) {
            return Ok(Some(q));
        }
        let sector = self.sector;
        let (s0, turn) = self.run;
        let about_axis = self.layout.turns();
        let mut cells: Vec<[f64; 6]> = Vec::new();
        let split = |lo: f64, hi: f64, n: u32| {
            (0..n).map(move |k| {
                let at = |k: u32| (hi - lo).mul_add(f64::from(k) / f64::from(n), lo);
                (at(k), at(k + 1))
            })
        };
        for (r0, r1) in split(0.0, sector.radius, 4) {
            for (a0, a1) in split(0.0, sector.angle, 4) {
                for (t0, t1) in split(s0, s0 + turn, 16) {
                    cells.push([r0, r1, a0, a1, t0, t1]);
                }
            }
        }
        let mut read = 0;
        while let Some([r0, r1, a0, a1, t0, t1]) = cells.pop() {
            read += 1;
            if read > LUNE_CELLS {
                ogeom_bail!(
                    NotDone,
                    "whether another face of the solid comes inside the part of the ball of \
                     radius {} between its centre and its arc cannot be told within {LUNE_CELLS} \
                     pieces of the run",
                    sector.radius
                );
            }
            let (rm, am, tm) = (
                f64::midpoint(r0, r1),
                f64::midpoint(a0, a1),
                f64::midpoint(t0, t1),
            );
            let middle = sector.at(rm, am);
            let across = (r1 - r0).mul_add(0.5, r1 * (a1 - a0) * 0.5);
            if sector.depth(middle) + across <= tol.confusion() {
                continue;
            }
            let speed = if about_axis {
                middle.0.abs() + across
            } else {
                1.0
            };
            let along = speed * (t1 - t0) * 0.5;
            let (d, q) = measure.nearest(model, self.layout.lift(middle, tm), tol)?;
            if d > across + along {
                continue;
            }
            if self.holds(q, tol) {
                return Ok(Some(q));
            }
            // A cell within the confusion is a point: a point of the face in
            // it more than twice the confusion inside a lune puts the face's
            // nearest point to the middle, within the confusion of it, more
            // than the confusion inside, and that is held. Not held, the
            // face reaches no deeper there: read as touching.
            if across + along <= tol.confusion() {
                continue;
            }
            let widest = [r1 - r0, r1 * (a1 - a0), along * 2.0];
            if widest[0] >= widest[1] && widest[0] >= widest[2] {
                cells.push([r0, rm, a0, a1, t0, t1]);
                cells.push([rm, r1, a0, a1, t0, t1]);
            } else if widest[1] >= widest[2] {
                cells.push([r0, r1, a0, am, t0, t1]);
                cells.push([r0, r1, am, a1, t0, t1]);
            } else {
                cells.push([r0, r1, a0, a1, t0, tm]);
                cells.push([r0, r1, a0, a1, tm, t1]);
            }
        }
        Ok(None)
    }
}

/// How many cells of a run's lunes are read, at most, to show a face clear
/// of them or find a point of it inside one.
const LUNE_CELLS: usize = 1 << 16;

/// A point inside the lune of the ball, the `sector` of its section between
/// its centre and its arc, at some station of the run `(s0, turn)`, of a
/// face of `solid` other than the two `faces` on a surface whose trace is
/// the same line or circle in every section of `layout`.
///
/// Such a face's nearest point to the ball's centre is the same in every
/// section. Where that point lies more than the confusion distance inside
/// the sector, a point the face holds there, at a station inside the run,
/// is a point of the solid's boundary inside the lune. Each of a few
/// stations spread along the run is asked, so a face that runs along part
/// of the run only is found where it stands at one of them; a face found
/// nowhere, or whose nearest point lies outside the sector, proves nothing.
#[allow(clippy::too_many_arguments, reason = "one ball and its run")]
fn face_inside_ball(
    model: &Model,
    solid: &Shape,
    faces: [&Shape; 2],
    layout: &Layout,
    sector: Sector,
    run: (f64, f64),
    tol: Tolerances,
) -> OgeomResult<Option<Point>> {
    let (centre, radius) = (sector.centre, sector.radius);
    use ogeom_geom::Transformable as _;
    const STATIONS: u32 = 8;
    let conf = tol.confusion();
    let deflection = ogeom_mesh::Deflection {
        chord: (radius * 1e-3).max(conf * 1e2),
        ..ogeom_mesh::Deflection::default()
    };
    for face in explore_unique(model, solid, ShapeType::Face)? {
        if faces.iter().any(|f| f.is_same(&face)) {
            continue;
        }
        let Some(NodeData::Face(data)) = model.node(&face).map(|n| n.data()) else {
            continue;
        };
        let Some(surface) = model.geometry().surface(data.surface) else {
            continue;
        };
        // Only these surfaces have a trace the same in every section.
        if !matches!(
            surface,
            SurfaceGeometry::Plane(_)
                | SurfaceGeometry::Cylinder(_)
                | SurfaceGeometry::Cone(_)
                | SurfaceGeometry::Sphere(_)
                | SurfaceGeometry::Torus(_)
        ) {
            continue;
        }
        let placed = surface
            .clone()
            .transformed(&face.transform(model.datums())?, tol)?;
        let Some(profile) = profile_of(&placed, layout, tol) else {
            continue;
        };
        let near = match profile {
            Profile::Line { at, normal } => {
                sub2(centre, scale2(normal, dot2(sub2(centre, at), normal)))
            }
            Profile::Circle {
                centre: middle,
                radius: own,
            } => {
                let d = sub2(centre, middle);
                let m = norm2(d);
                if m <= conf {
                    continue;
                }
                add2(middle, scale2(d, own / m))
            }
        };
        if sector.depth(near) <= conf {
            continue;
        }
        for k in 0..STATIONS {
            let s = run.0 + run.1 * (f64::from(k) + 0.5) / f64::from(STATIONS);
            let p = layout.lift(near, s);
            if ogeom_algo::classify_on_face(model, &face, p, deflection, tol)?
                == ogeom_algo::Containment::In
            {
                return Ok(Some(p));
            }
        }
    }
    Ok(None)
}

/// Whether the two faces' surfaces share a direction or an axis, so the
/// ball's seat between them has a closed form.
pub(crate) fn closed_form_between(
    model: &Model,
    faces: [&Shape; 2],
    tol: Tolerances,
) -> OgeomResult<bool> {
    let mut surfaces = Vec::with_capacity(2);
    for face in faces {
        surfaces.push(unplaced_face(model, face)?.1);
    }
    Ok(shared_layout(&surfaces, tol)?.is_some())
}

/// Round the corner between two faces of separate shapes where one is
/// curved: from the closed form where the seat has one, marched otherwise.
pub(crate) fn fillet_faces(
    model: &mut Model,
    a: &Shape,
    b: &Shape,
    radius: f64,
    trim: bool,
    tol: Tolerances,
) -> OgeomResult<Built> {
    if !closed_form_between(model, [a, b], tol)? {
        return crate::pair_marched::fillet_faces(model, a, b, radius, trim, tol);
    }
    // The faces' windows, widened to read the ball, are put back where no
    // round is made.
    let held = surfaces_of(model, [a, b])?;
    let made = face_seats(model, [a, b], radius, false, tol)
        .and_then(|seats| rounds_between(model, [a, b], &seats, trim, tol));
    if made.is_err() {
        put_back(model, held);
    }
    made
}

/// The round of every seat between two separate faces, one in each corner
/// where their surfaces cross and the ball touches both. Without `trim`,
/// the rounds alone, the one round itself or a compound of them. With it,
/// each face cut back along its line of contact in every corner, one
/// corner after the other, the piece away from all the rounds kept, and
/// the kept pieces and the rounds one shell.
fn rounds_between(
    model: &mut Model,
    [a, b]: [&Shape; 2],
    seats: &[FaceSeat],
    trim: bool,
    tol: Tolerances,
) -> OgeomResult<Built> {
    let mut history = History::new();
    let away = false;
    if !trim {
        let mut rounds = Vec::with_capacity(seats.len());
        for seat in seats {
            let round = round_alone(model, seat, away, tol)?;
            history.generate(a, round.clone());
            history.generate(b, round.clone());
            rounds.push(round);
        }
        let shape = match rounds.as_slice() {
            [one] => one.clone(),
            _ => model.add_compound(&rounds)?,
        };
        return Ok(Built::new(shape, history));
    }

    // Each kept piece with its line of contact in every corner cut to its
    // run, and the rails and their ends, corner by corner.
    let mut kept = [a.clone(), b.clone()];
    let mut rails: Vec<[Shape; 2]> = Vec::with_capacity(seats.len());
    let mut corners: Vec<[[Shape; 2]; 2]> = Vec::with_capacity(seats.len());
    for (k, seat) in seats.iter().enumerate() {
        let FaceSeat {
            exact,
            stretches,
            span,
            surfaces,
            reads,
            ..
        } = seat;
        let mut seat_rails = Vec::with_capacity(2);
        let mut seat_corners = Vec::with_capacity(2);
        for f in 0..2 {
            // The first corner's stretch is the one cut on the face itself.
            // A later corner's is cut on what the earlier corners left.
            let later;
            let stretch = if k == 0 {
                &stretches[f]
            } else {
                let extent = station_extent(model, &exact.layout, [a, b][f], tol)?;
                let Some(cut) = contact_stretch(model, &kept[f], exact, f, extent, tol)? else {
                    ogeom_bail!(
                        Construction,
                        "a line of contact misses what cutting the face back along another \
                         corner's line leaves of it"
                    );
                };
                later = cut;
                &later
            };
            let (surface_id, tolerance, _, _) = reads[f];
            let (piece, rail, ends) = match *span {
                None => {
                    let Some((v, _)) = edge_vertices(model, &stretch.edge)? else {
                        ogeom_bail!(Construction, "a line of contact has no vertices");
                    };
                    (stretch.piece.clone(), stretch.edge.clone(), [v.clone(), v])
                }
                Some((lo, hi)) if stretch.closed => closed_cut_to_run(
                    model,
                    stretch,
                    exact,
                    f,
                    (lo, hi),
                    (surface_id, &surfaces[f], tolerance),
                    tol,
                )?,
                Some((lo, hi)) => cut_to_run(
                    model,
                    &stretch.piece,
                    &stretch.edge,
                    surface_id,
                    tolerance,
                    [exact.contact(f, lo), exact.contact(f, hi)],
                    tol,
                )?,
            };
            kept[f] = piece;
            seat_rails.push(rail);
            seat_corners.push(ends);
        }
        rails.push([seat_rails[0].clone(), seat_rails[1].clone()]);
        corners.push([seat_corners[0].clone(), seat_corners[1].clone()]);
    }
    // A later cut must leave the earlier corners' rails as they were, for
    // their rounds to share them.
    for (f, piece) in kept.iter().enumerate() {
        let edges = explore_unique(model, piece, ShapeType::Edge)?;
        if rails
            .iter()
            .any(|rail| !edges.iter().any(|e| e.is_same(&rail[f])))
        {
            ogeom_bail!(
                Construction,
                "cutting a face back along a second line of contact rebuilds the edge an \
                 earlier cut left, so the rounds would not share the face's edges"
            );
        }
    }
    let mut faces = Vec::with_capacity(seats.len() + 2);
    faces.push(kept[0].clone());
    for ((seat, rails), corners) in seats.iter().zip(&rails).zip(&corners) {
        let exact = &seat.exact;
        let round = match seat.span {
            Some(run) => exact_open_round(model, exact, run, rails, corners, away, tol)?,
            None => {
                let surface = exact.surface((0.0, TAU), tol)?;
                let band =
                    ogeom_algo::make_revolution_band(model, &surface, &rails[0], &rails[1], tol)?;
                let layout = exact.layout;
                oriented_round(model, band, away, |q| exact.centre(layout.station(q)), tol)?
            }
        };
        history.generate(a, round.clone());
        history.generate(b, round.clone());
        faces.push(round);
    }
    faces.push(kept[1].clone());
    let shell = model.add_shell(&faces)?;
    history.modify(a, kept[0].clone());
    history.modify(b, kept[1].clone());
    Ok(Built::new(shell, history))
}

/// The round of one seat between two separate faces left as they are:
/// bounded by its own rails along the lines of contact over the run, or
/// closed round the whole turn.
fn round_alone(
    model: &mut Model,
    seat: &FaceSeat,
    away: bool,
    tol: Tolerances,
) -> OgeomResult<Shape> {
    let FaceSeat {
        exact,
        stretches,
        span,
        ..
    } = seat;
    let layout = exact.layout;
    match *span {
        Some((lo, hi)) => {
            let mut corners = Vec::with_capacity(2);
            let mut rails = Vec::with_capacity(2);
            for f in 0..2 {
                let v0 = make_vertex(model, exact.contact(f, lo)).shape;
                let v1 = make_vertex(model, exact.contact(f, hi)).shape;
                let (curve, range) = exact.contact_run(f, (lo, hi), tol)?;
                let rail = make_edge_between(model, curve, range, &v0, &v1, tol)?.shape;
                corners.push([v0, v1]);
                rails.push(rail);
            }
            exact_open_round(
                model,
                exact,
                (lo, hi),
                &[rails[0].clone(), rails[1].clone()],
                &[corners[0].clone(), corners[1].clone()],
                away,
                tol,
            )
        }
        None => {
            let start = layout.station(stretches[0].start);
            let mut rings = Vec::with_capacity(2);
            for f in 0..2 {
                let curve = exact.contact_curve(f, tol)?;
                let v = make_vertex(model, exact.contact(f, start)).shape;
                rings.push(
                    make_edge_between(model, curve, (start, start + TAU), &v, &v, tol)?.shape,
                );
            }
            let surface = exact.surface((0.0, TAU), tol)?;
            let band =
                ogeom_algo::make_revolution_band(model, &surface, &rings[0], &rings[1], tol)?;
            oriented_round(model, band, away, |q| exact.centre(layout.station(q)), tol)
        }
    }
}

/// A kept piece whose line of contact (`edge`, open) runs past the run the
/// round spans, the edge cut where the ball touches it at the run's ends
/// `ends` and the piece rebuilt around the pieces. Back come the piece, the
/// rail (the run's stretch of the edge, running from `ends[0]` to
/// `ends[1]`) and the vertices at the run's start and end.
pub(crate) fn cut_to_run(
    model: &mut Model,
    piece: &Shape,
    edge: &Shape,
    surface_id: SurfaceId,
    tolerance: Tolerance,
    ends: [Point; 2],
    tol: Tolerances,
) -> OgeomResult<(Shape, Shape, [Shape; 2])> {
    let (piece, mut runs) = cut_to_runs(model, piece, edge, surface_id, tolerance, &[ends], tol)?;
    let (rail, ends) = runs.remove(0);
    Ok((piece, rail, ends))
}

/// [`cut_to_run`] over several runs along one line of contact, each given
/// by the points where the ball touches the edge at its ends: the edge cut
/// at every run's ends and the piece rebuilt around the pieces. Back come
/// the piece and, for each run in the order given, its rail (running from
/// its first end to its second) and the vertices at its start and end. Runs
/// that overlap along the edge are refused.
#[allow(
    clippy::type_complexity,
    reason = "the piece and each run's rail and ends"
)]
pub(crate) fn cut_to_runs(
    model: &mut Model,
    piece: &Shape,
    edge: &Shape,
    surface_id: SurfaceId,
    tolerance: Tolerance,
    runs: &[[Point; 2]],
    tol: Tolerances,
) -> OgeomResult<(Shape, Vec<(Shape, [Shape; 2])>)> {
    let edge = edge.oriented(Orientation::Forward);
    let (edge_curve_of, edge_range) = edge_curve(model, &edge, tol)?;
    let Some((s, e)) = edge_vertices(model, &edge)? else {
        ogeom_bail!(Construction, "a line of contact has no vertices");
    };
    let bounded = Curve::Trimmed(Box::new(TrimmedCurve::new(
        edge_curve_of,
        edge_range.0,
        edge_range.1,
        tol,
    )?));
    // Each run's ends on this edge, in its own parameter, the runs in order
    // along it.
    let mut spans = Vec::with_capacity(runs.len());
    for (k, ends) in runs.iter().enumerate() {
        let mut at = [0.0; 2];
        for (j, point) in ends.iter().enumerate() {
            at[j] = project_on_curve(&bounded, *point, 64, tol)?.parameter;
        }
        let rising = at[1] > at[0];
        let (t_lo, t_hi) = if rising {
            (at[0], at[1])
        } else {
            (at[1], at[0])
        };
        spans.push((t_lo, t_hi, rising, k));
    }
    spans.sort_by(|x, y| x.0.total_cmp(&y.0));
    if spans
        .windows(2)
        .any(|w| w[1].0 <= w[0].1 + tol.parametric())
    {
        ogeom_bail!(
            Construction,
            "two runs of the round meet or overlap along one line of contact"
        );
    }
    let last = spans.len().saturating_sub(1);
    let mut cuts = vec![(edge_range.0, s.clone())];
    let mut made_ends = Vec::with_capacity(spans.len());
    for (i, &(t_lo, t_hi, rising, k)) in spans.iter().enumerate() {
        let ends = runs[k];
        let at_lo = if i == 0 && (t_lo - edge_range.0).abs() <= tol.parametric() {
            s.clone()
        } else {
            let v = make_vertex(model, ends[if rising { 0 } else { 1 }]).shape;
            cuts.push((t_lo, v.clone()));
            v
        };
        let at_hi = if i == last && (edge_range.1 - t_hi).abs() <= tol.parametric() {
            e.clone()
        } else {
            let v = make_vertex(model, ends[if rising { 1 } else { 0 }]).shape;
            cuts.push((t_hi, v.clone()));
            v
        };
        made_ends.push((t_lo, at_lo, at_hi, rising, k));
    }
    cuts.push((edge_range.1, e.clone()));
    let mut rails: Vec<Option<Shape>> = vec![None; runs.len()];
    let piece = if cuts.len() == 2 {
        rails[made_ends[0].4] = Some(edge.clone());
        piece.clone()
    } else {
        let mut pieces = Vec::with_capacity(cuts.len() - 1);
        for w in cuts.windows(2) {
            let made = piece_of(
                model,
                &edge,
                surface_id,
                (w[0].0, w[1].0),
                &w[0].1,
                &w[1].1,
                tol,
            )?;
            if let Some(found) = made_ends
                .iter()
                .find(|m| (w[0].0 - m.0).abs() <= tol.parametric())
            {
                rails[found.4] = Some(made.clone());
            }
            pieces.push(made);
        }
        rebuilt_face(
            model,
            piece,
            surface_id,
            tolerance,
            &[(edge.clone(), pieces)],
            tol,
        )?
    };
    // Each rail runs from its run's start to its end.
    let mut out: Vec<Option<(Shape, [Shape; 2])>> = vec![None; runs.len()];
    for (_, at_lo, at_hi, rising, k) in made_ends {
        let Some(rail) = rails[k].take() else {
            ogeom_bail!(Invariant, "the run's stretch of a line of contact was lost");
        };
        out[k] = Some(if rising {
            (rail, [at_lo, at_hi])
        } else {
            (rail.reversed(), [at_hi, at_lo])
        });
    }
    let out = out.into_iter().flatten().collect();
    Ok((piece, out))
}

/// [`cut_to_runs`] where the line of contact crosses the piece as several
/// edges end to end (it crosses the face's seam): `chain`, each an edge of
/// `piece` on `line`'s own curve over its stretch of it, each two that
/// meet following one another in a ring of `piece`, and each run given by `line`'s parameters at
/// its two ends, rising along it. A run's end within a vertex's tolerance
/// of one of the chain's vertices is taken at that vertex, so no sliver of
/// an edge is left beside it. Every edge a run ends inside is cut there and
/// the piece rebuilt around the pieces. Back come the piece and, for each
/// run in the order given, its rail as the edges from its first end to its
/// second, end to end, and the vertices at its start and end.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction), by
/// name, where an edge of the chain is not one of `piece`'s, two edges meet
/// at two vertices at one point or where `piece`'s rings do not run on from
/// one to the other, or two runs meet
/// or overlap. [`OgeomError::Invariant`](ogeom_core::OgeomError::Invariant)
/// where an edge is off `line`'s curve or a run falls or runs past the
/// chain's ends.
#[allow(
    clippy::type_complexity,
    clippy::too_many_arguments,
    reason = "the piece and each run's rail and ends; one cut, all its data"
)]
pub(crate) fn cut_chain_to_runs(
    model: &mut Model,
    piece: &Shape,
    chain: &[Shape],
    line: &Curve,
    surface_id: SurfaceId,
    tolerance: Tolerance,
    runs: &[(f64, f64)],
    tol: Tolerances,
) -> OgeomResult<(Shape, Vec<(Vec<Shape>, [Shape; 2])>)> {
    let close = |a: f64, b: f64| (a - b).abs() <= tol.parametric();
    let own = explore_unique(model, piece, ShapeType::Edge)?;
    // Each edge with its stretch of the line and its end vertices, in
    // order along the line.
    let mut links = Vec::with_capacity(chain.len());
    for edge in chain {
        if !own.iter().any(|e| e.is_same(edge)) {
            ogeom_bail!(
                Construction,
                "an edge the line the ball touches a face along was cut into is not an edge of \
                 the piece of the face kept beside it; the line runs along the face's boundary \
                 there"
            );
        }
        let edge = edge.oriented(Orientation::Forward);
        let (curve, range) = edge_curve(model, &edge, tol)?;
        if curve != *line {
            ogeom_bail!(
                Invariant,
                "an edge the line the ball touches a face along was cut into does not lie on \
                 that line's own curve"
            );
        }
        let Some((s, e)) = edge_vertices(model, &edge)? else {
            ogeom_bail!(Construction, "a line of contact has no vertices");
        };
        links.push((edge, range, s, e));
    }
    links.sort_by(|x, y| x.1.0.total_cmp(&y.1.0));
    // The piece's rings, to read which edges follow one another.
    let mut rings: Vec<Vec<Shape>> = Vec::new();
    for wire in model.children_of(&piece.oriented(Orientation::Forward))? {
        rings.push(model.children_of(&wire.oriented(Orientation::Forward))?);
    }
    for w in links.windows(2) {
        if !close(w[0].1.1, w[1].1.0) {
            ogeom_bail!(
                Construction,
                "the edges the line the ball touches a face along was cut into do not run end \
                 to end"
            );
        }
        if !w[0].3.is_same(&w[1].2) {
            // Two vertices where one edge ends and the next starts, at the
            // line's one point there: no rail runs on across it.
            ogeom_bail!(
                Construction,
                "the line the ball touches a face along crosses the face's seam, so the face \
                 would be cut along it in more than one edge, and the cut leaves two vertices \
                 where it crosses; trimming it there is owed"
            );
        }
        // The rail runs on through the vertex along the piece's own
        // boundary: in a ring of it, the two edges follow one another, or
        // between them the ring runs out along an edge it walks twice (the
        // face's seam, ending at the vertex) and back along that edge.
        let follows = rings.iter().any(|ring| {
            let n = ring.len();
            let twice = |e: &Shape| ring.iter().filter(|x| x.is_same(e)).count() == 2;
            let after = |x: &Shape, y: &Shape| {
                (0..n).any(|k| {
                    if !ring[k].is_same(x) {
                        return false;
                    }
                    let next = &ring[(k + 1) % n];
                    if next.is_same(y) {
                        return true;
                    }
                    twice(next)
                        && (0..n).any(|j| {
                            j != (k + 1) % n
                                && ring[j].is_same(next)
                                && ring[(j + 1) % n].is_same(y)
                        })
                })
            };
            after(&w[0].0, &w[1].0) || after(&w[1].0, &w[0].0)
        });
        if !follows {
            ogeom_bail!(
                Construction,
                "the edges the line the ball touches a face along was cut into meet where the \
                 piece of the face kept beside it does not run on from one to the other"
            );
        }
    }
    let (Some(first), Some(last)) = (links.first(), links.last()) else {
        ogeom_bail!(Construction, "a line of contact has no edges");
    };
    let whole = (first.1.0, last.1.1);
    // Each run's ends, taken at a vertex of the chain within that vertex's
    // tolerance of it.
    let mut ends: Vec<(f64, Shape)> = Vec::new();
    for (_, range, s, e) in &links {
        ends.push((range.0, s.clone()));
        ends.push((range.1, e.clone()));
    }
    let mut snapped = Vec::with_capacity(runs.len());
    for &(lo, hi) in runs {
        if hi <= lo {
            ogeom_bail!(
                Invariant,
                "a run of the round runs against its line of contact"
            );
        }
        if lo < whole.0 - tol.parametric() || hi > whole.1 + tol.parametric() {
            ogeom_bail!(
                Invariant,
                "a run of the round runs past the ends of its line of contact"
            );
        }
        let mut pair = [(lo, None), (hi, None)];
        for (t, vertex) in &mut pair {
            let p = line.point_at(*t, tol)?;
            for (at, v) in &ends {
                let Some(data) = model.node(v).and_then(|n| n.data().as_vertex()) else {
                    ogeom_bail!(Dangling, "vertex is not in this model");
                };
                let reach = model
                    .tolerance_of(v)?
                    .map_or(tol.confusion(), |r| r.get().max(tol.confusion()));
                if v.transform(model.datums())?.apply(data.point).distance(p) <= reach {
                    *t = *at;
                    *vertex = Some(v.clone());
                    break;
                }
            }
        }
        snapped.push(pair);
    }
    let mut order: Vec<usize> = (0..snapped.len()).collect();
    order.sort_by(|&x, &y| snapped[x][0].0.total_cmp(&snapped[y][0].0));
    if order
        .windows(2)
        .any(|w| snapped[w[1]][0].0 <= snapped[w[0]][1].0 + tol.parametric())
        || snapped.iter().any(|[a, b]| b.0 <= a.0 + tol.parametric())
    {
        ogeom_bail!(
            Construction,
            "two runs of the round meet or overlap along one line of contact"
        );
    }
    // A new vertex at every run's end that is no vertex of the chain.
    let mut at: Vec<(f64, Shape)> = Vec::with_capacity(2 * snapped.len());
    for pair in &mut snapped {
        for (t, vertex) in pair.iter_mut() {
            let v = match vertex {
                Some(v) => v.clone(),
                None => {
                    let v = make_vertex(model, line.point_at(*t, tol)?).shape;
                    *vertex = Some(v.clone());
                    v
                }
            };
            at.push((*t, v));
        }
    }
    // Each edge cut at the run ends inside it; the pieces along the line,
    // each with its stretch.
    let mut swap = Vec::new();
    let mut segments: Vec<(f64, f64, Shape)> = Vec::new();
    for (edge, range, s, e) in &links {
        let mut cuts = vec![(range.0, s.clone())];
        let mut inside: Vec<(f64, Shape)> = at
            .iter()
            .filter(|(t, _)| *t > range.0 + tol.parametric() && *t < range.1 - tol.parametric())
            .cloned()
            .collect();
        inside.sort_by(|x, y| x.0.total_cmp(&y.0));
        cuts.extend(inside);
        cuts.push((range.1, e.clone()));
        if cuts.len() == 2 {
            segments.push((range.0, range.1, edge.clone()));
            continue;
        }
        let mut pieces = Vec::with_capacity(cuts.len() - 1);
        for w in cuts.windows(2) {
            let made = piece_of(
                model,
                edge,
                surface_id,
                (w[0].0, w[1].0),
                &w[0].1,
                &w[1].1,
                tol,
            )?;
            segments.push((w[0].0, w[1].0, made.clone()));
            pieces.push(made);
        }
        swap.push((edge.clone(), pieces));
    }
    let piece = if swap.is_empty() {
        piece.clone()
    } else {
        rebuilt_face(model, piece, surface_id, tolerance, &swap, tol)?
    };
    let mut out = Vec::with_capacity(snapped.len());
    for [(lo, v_lo), (hi, v_hi)] in snapped {
        let rail: Vec<Shape> = segments
            .iter()
            .filter(|(a, b, _)| *a >= lo - tol.parametric() && *b <= hi + tol.parametric())
            .map(|(_, _, edge)| edge.clone())
            .collect();
        let (Some(v_lo), Some(v_hi)) = (v_lo, v_hi) else {
            ogeom_bail!(Invariant, "a run's end lost its vertex");
        };
        if rail.is_empty() {
            ogeom_bail!(Invariant, "the run's stretch of a line of contact was lost");
        }
        out.push((rail, [v_lo, v_hi]));
    }
    Ok((piece, out))
}

/// A kept piece whose line of contact closes on itself as a loop of its
/// own, cut to the run `lo..hi` the round spans: the loop restated as the
/// run (the rail, running from `lo` to `hi`) and the rest of the turn,
/// which stays free boundary. The rail and the run's end vertices come
/// back with the rebuilt piece.
fn closed_cut_to_run(
    model: &mut Model,
    stretch: &Stretch,
    exact: &Exact,
    f: usize,
    run: (f64, f64),
    host: (SurfaceId, &SurfaceGeometry, Tolerance),
    tol: Tolerances,
) -> OgeomResult<(Shape, Shape, [Shape; 2])> {
    let (surface_id, surface, tolerance) = host;
    let edge = stretch.edge.oriented(Orientation::Forward);
    let alone = model
        .children_of(&stretch.piece.oriented(Orientation::Forward))?
        .into_iter()
        .any(|wire| {
            model
                .children_of(&wire.oriented(Orientation::Forward))
                .is_ok_and(|ring| ring.len() == 1 && ring[0].is_same(&edge))
        });
    if !alone {
        ogeom_bail!(
            Construction,
            "a face's line of contact closes on itself across the face's own boundary; the \
             round spanning part of its turn has nowhere to end on it"
        );
    }
    let (lo, hi) = run;
    let v_lo = make_vertex(model, exact.contact(f, lo)).shape;
    let v_hi = make_vertex(model, exact.contact(f, hi)).shape;
    let curve = exact.contact_curve_from(f, lo, tol)?;
    let rail = make_edge_between(model, curve.clone(), (0.0, hi - lo), &v_lo, &v_hi, tol)?.shape;
    let rest = make_edge_between(model, curve.clone(), (hi - lo, TAU), &v_hi, &v_lo, tol)?.shape;
    for made in [&rail, &rest] {
        attach_image(model, made, surface_id, surface, None, tol)?;
    }
    // The pieces run as the contact curve does; the old loop may not.
    let (old_curve, old_range) = edge_curve(model, &edge, tol)?;
    let at = old_curve.point_at(old_range.0, tol)?;
    let alike = old_curve
        .d1_at(old_range.0, tol)?
        .dot(curve.d1_at(exact.layout.station(at) - lo, tol)?)
        > 0.0;
    let pieces = if alike {
        vec![rail.clone(), rest]
    } else {
        vec![rest.reversed(), rail.reversed()]
    };
    let face = rebuilt_face(
        model,
        &stretch.piece,
        surface_id,
        tolerance,
        &[(edge, pieces)],
        tol,
    )?;
    if surface.is_periodic_u() || surface.is_periodic_v() {
        let wires = model.children_of(&face.oriented(Orientation::Forward))?;
        ogeom_algo::chain_wire_branches(model, surface_id, &wires, tol)?;
    }
    Ok((face, rail, [v_lo, v_hi]))
}

/// The layout both supports' profiles fit, if any: along a cylinder's
/// axis, or about an axis a revolved support (or a sphere's centre and a
/// plane's normal, or two spheres' centres) states.
fn shared_layout(
    surfaces: &[SurfaceGeometry],
    tol: Tolerances,
) -> OgeomResult<Option<(Layout, [Profile; 2])>> {
    let mut layouts = Vec::new();
    for surface in surfaces {
        if let SurfaceGeometry::Cylinder(c) = surface {
            let axis = c.cylinder().axis();
            layouts.push(Layout::extruded(
                axis.location,
                axis.direction.vector(),
                tol,
            )?);
        }
    }
    for surface in surfaces {
        let frame = match surface {
            SurfaceGeometry::Cylinder(c) => Some(c.cylinder().frame()),
            SurfaceGeometry::Cone(c) => Some(c.cone().frame()),
            SurfaceGeometry::Torus(t) => Some(t.torus().frame()),
            _ => None,
        };
        if let Some(frame) = frame {
            layouts.push(Layout::revolved(
                frame.origin(),
                frame.z().vector(),
                frame.x().vector(),
                tol,
            )?);
        }
    }
    let centres: Vec<(Point, Vector)> = surfaces
        .iter()
        .filter_map(|s| match s {
            SurfaceGeometry::Sphere(s) => {
                Some((s.sphere().centre(), s.sphere().frame().x().vector()))
            }
            _ => None,
        })
        .collect();
    for (centre, x) in &centres {
        for surface in surfaces {
            match surface {
                SurfaceGeometry::Plane(p) => {
                    let n = p.plane().frame().z().vector();
                    layouts.push(Layout::revolved(
                        *centre,
                        n,
                        any_square_to(n, tol)?.vector(),
                        tol,
                    )?);
                }
                SurfaceGeometry::Sphere(s)
                    if (s.sphere().centre() - *centre).magnitude() > tol.confusion() =>
                {
                    let axis = s.sphere().centre() - *centre;
                    let reference = if axis.cross(*x).magnitude() > tol.angular() {
                        *x
                    } else {
                        any_square_to(axis, tol)?.vector()
                    };
                    layouts.push(Layout::revolved(*centre, axis, reference, tol)?);
                }
                _ => {}
            }
        }
    }
    for layout in layouts {
        if let (Some(a), Some(b)) = (
            profile_of(&surfaces[0], &layout, tol),
            profile_of(&surfaces[1], &layout, tol),
        ) {
            return Ok(Some((layout, [a, b])));
        }
    }
    Ok(None)
}

/// Where a face's line of contact runs on it.
struct Stretch {
    /// The piece of the face on the far side of the line from the round.
    piece: Shape,
    /// The edge the line of contact cut it along.
    edge: Shape,
    /// Whether it closes on itself.
    closed: bool,
    /// The stations it spans, rising.
    span: (f64, f64),
    /// Where it starts.
    start: Point,
}

/// The face itself where none of its edges is placed; otherwise the face
/// again with each placed edge restated where it stands, on its placed
/// curve between the same (placed) vertices, with its image on the face.
fn with_edges_unplaced(model: &mut Model, face: &Shape, tol: Tolerances) -> OgeomResult<Shape> {
    let placed: Vec<Shape> = explore_unique(model, face, ShapeType::Edge)?
        .into_iter()
        .filter(|e| !e.location().is_identity())
        .map(|e| e.oriented(Orientation::Forward))
        .collect();
    if placed.is_empty() {
        return Ok(face.clone());
    }
    let (surface_id, _, tolerance) = unplaced_face(model, face)?;
    let mut swap = Vec::with_capacity(placed.len());
    for edge in placed {
        let (_, range) = edge_curve(model, &edge, tol)?;
        let Some((from, to)) = edge_vertices(model, &edge)? else {
            ogeom_bail!(Construction, "a boundary edge has no vertices");
        };
        let restated = piece_of(model, &edge, surface_id, range, &from, &to, tol)?;
        swap.push((edge, vec![restated]));
    }
    rebuilt_face(model, face, surface_id, tolerance, &swap, tol)
}

/// Cut a face along its line of contact over `extent` (or the whole turn)
/// and keep the piece away from the round; `None` where the line misses
/// the face.
fn contact_stretch(
    model: &mut Model,
    face: &Shape,
    exact: &Exact,
    f: usize,
    extent: (f64, f64),
    tol: Tolerances,
) -> OgeomResult<Option<Stretch>> {
    contact_stretch_from(model, face, exact, f, extent, None, tol)
}

/// [`contact_stretch`] with a circle of contact started at the station
/// `from` (its own start where `None`). Where the circle starts on the face
/// and the face holds an arc of it, the cut comes back in two edges that
/// meet at the start: the cut is made again with the circle started half
/// way round the stretch off the face.
fn contact_stretch_from(
    model: &mut Model,
    face: &Shape,
    exact: &Exact,
    f: usize,
    extent: (f64, f64),
    from: Option<f64>,
    tol: Tolerances,
) -> OgeomResult<Option<Stretch>> {
    let layout = exact.layout;
    let curve = exact.contact_curve_from(f, from.unwrap_or(0.0), tol)?;
    let range = if layout.turns() { (0.0, TAU) } else { extent };
    let original = face;
    let line = make_edge(model, curve, range, tol)?.shape;
    let face = &with_edges_unplaced(model, face, tol)?;
    let Ok(split) = ogeom_heal::split_face(
        model,
        face,
        face,
        std::slice::from_ref(&line),
        ogeom_heal::Projection::OnFace,
        tol,
    ) else {
        return Ok(None);
    };
    let cut: Vec<Shape> = split
        .history
        .generated(&line)
        .iter()
        .filter(|s| model.kind_of(s).is_ok_and(|k| k == ShapeType::Edge))
        .cloned()
        .collect();
    let edge = match cut.as_slice() {
        [] => return Ok(None),
        [one] => one.clone(),
        [first, second] if layout.turns() && from.is_none() => {
            let Some(off) = gap_between(model, &layout, [first, second])? else {
                ogeom_bail!(
                    Construction,
                    "the line the ball touches a face along crosses it more than once; the \
                     stretch the round spans is ambiguous"
                );
            };
            return contact_stretch_from(model, original, exact, f, extent, Some(off), tol);
        }
        _ => ogeom_bail!(
            Construction,
            "the line the ball touches a face along crosses it more than once; the stretch the \
             round spans is ambiguous"
        ),
    };
    let (stretch_curve, stretch_range) = edge_curve(model, &edge, tol)?;
    let start = stretch_curve.point_at(stretch_range.0, tol)?;
    let end = stretch_curve.point_at(stretch_range.1, tol)?;
    let middle = stretch_curve.point_at(f64::midpoint(stretch_range.0, stretch_range.1), tol)?;
    let Some((first_vertex, last_vertex)) = edge_vertices(model, &edge)? else {
        ogeom_bail!(Construction, "a line of contact has no vertices");
    };
    // A full turn cut across a seam can come back as an open edge whose
    // ends meet: closed all the same.
    let closed = first_vertex.is_same(&last_vertex)
        || (layout.turns() && start.distance(end) <= tol.confusion() * 10.0);
    let (s0, sm, s1) = (
        layout.station(start),
        layout.station(middle),
        layout.station(end),
    );
    let span = if closed {
        (s0, s0 + TAU)
    } else if layout.turns() {
        let up = |from: f64, to: f64| from + (to - from).rem_euclid(TAU);
        let (m, e) = (up(s0, sm), up(s0, s1));
        if m < e { (s0, e) } else { (s1, up(s1, s0)) }
    } else {
        (s0.min(s1), s0.max(s1))
    };
    // Probed half way along, clear of any seam the stretch starts on.
    let probe_at = sm;

    // The piece away from the round: probed just off the line on the far
    // side from the round.
    let away = layout.lift_vector(exact.section.away()[f], probe_at);
    let on = exact.contact(f, probe_at);
    let (surface_id, surface, tolerance) = unplaced_face(model, face)?;
    let pieces = explore_unique(model, &split.shape, ShapeType::Face)?;
    let reach = if closed {
        exact.radius
    } else {
        (span.1 - span.0).abs().min(exact.radius)
    };
    for scale in [1e-3, 1e-2, 5e-2] {
        let eps = reach * scale;
        let deflection = ogeom_mesh::Deflection {
            chord: eps * 0.1,
            ..ogeom_mesh::Deflection::default()
        };
        let probe = project_on_surface(&surface, on + away * eps, 32, tol)?.point;
        let mut holding = Vec::new();
        for piece in &pieces {
            if ogeom_algo::classify_on_face(model, piece, probe, deflection, tol)?
                == ogeom_algo::Containment::In
            {
                holding.push(piece.clone());
            }
        }
        let [piece] = holding.as_slice() else {
            continue;
        };
        if !explore_unique(model, piece, ShapeType::Edge)?
            .iter()
            .any(|e| e.is_same(&edge))
        {
            return Ok(None);
        }
        if closed && !first_vertex.is_same(&last_vertex) {
            let (piece, edge) = closed_up(
                model,
                piece,
                &edge,
                [&first_vertex, &last_vertex],
                exact,
                f,
                (surface_id, &surface, tolerance),
                tol,
            )?;
            return Ok(Some(Stretch {
                piece,
                edge,
                closed,
                span,
                start,
            }));
        }
        return Ok(Some(Stretch {
            piece: piece.clone(),
            edge,
            closed,
            span,
            start,
        }));
    }
    Ok(None)
}

/// The station half way round the gap between the far ends of two cut
/// edges of a circle of contact started at station zero, which meet end to
/// end there; `None` where they do not meet.
fn gap_between(model: &Model, layout: &Layout, cut: [&Shape; 2]) -> OgeomResult<Option<f64>> {
    let mut ends = Vec::with_capacity(4);
    for edge in cut {
        let Some((a, b)) = edge_vertices(model, edge)? else {
            return Ok(None);
        };
        ends.extend([a, b]);
    }
    let meets = |i: usize| (0..4).any(|j| j / 2 != i / 2 && ends[j].is_same(&ends[i]));
    let far: Vec<usize> = (0..4).filter(|&i| !meets(i)).collect();
    let [a, b] = far.as_slice() else {
        return Ok(None);
    };
    // The arc on the face runs through station zero, so the gap lies
    // between the two ends' stations taken in [0, 2 pi).
    let station = |i: usize| -> OgeomResult<f64> {
        Ok(layout
            .station(vertex_point(model, &ends[i])?)
            .rem_euclid(TAU))
    };
    Ok(Some(f64::midpoint(station(*a)?, station(*b)?)))
}

/// A piece whose line of contact goes a full turn but ends on a second
/// vertex where it started, with whatever sliver of boundary the cut left
/// between the two: the line restated as one closed edge on one new vertex
/// where the ball touches, the sliver dropped, and every other edge at
/// either old vertex moved onto the new one.
#[allow(clippy::too_many_arguments, reason = "one repair, all its data")]
fn closed_up(
    model: &mut Model,
    piece: &Shape,
    edge: &Shape,
    ends: [&Shape; 2],
    exact: &Exact,
    f: usize,
    host: (SurfaceId, &SurfaceGeometry, Tolerance),
    tol: Tolerances,
) -> OgeomResult<(Shape, Shape)> {
    let (surface_id, surface, tolerance) = host;
    let at = vertex_point(model, ends[0])?;
    if at.distance(vertex_point(model, ends[1])?) > tol.confusion() * 10.0 {
        ogeom_bail!(Invariant, "a closed line of contact's ends do not meet");
    }
    // Started on the layout's own column where the cut stands on it within
    // the confusion distance, so a band between this ring and another
    // started there finds one column for its seam.
    let s0 = if exact.contact(f, 0.0).distance(at) <= tol.confusion() {
        0.0
    } else {
        exact.layout.station(at)
    };
    let fresh = make_vertex(model, exact.contact(f, s0)).shape;
    let ring = make_edge_between(
        model,
        exact.contact_curve(f, tol)?,
        (s0, s0 + TAU),
        &fresh,
        &fresh,
        tol,
    )?
    .shape;
    let (old_image, image_range) =
        occurrence_image(model, &edge.oriented(Orientation::Forward), surface_id)?;
    let (old_curve, old_range) = edge_curve(model, edge, tol)?;
    let near = old_image.point_at(image_range.0, tol)?;
    attach_image(model, &ring, surface_id, surface, Some(near), tol)?;
    // The ring runs as the contact curve does; the old edge may not.
    let runs_alike = old_curve
        .d1_at(old_range.0, tol)?
        .dot(exact.contact_curve(f, tol)?.d1_at(s0, tol)?)
        > 0.0;
    let mut swap = vec![(
        edge.oriented(Orientation::Forward),
        vec![if runs_alike {
            ring.clone()
        } else {
            ring.reversed()
        }],
    )];
    let old_end = |v: &Shape| ends.iter().any(|e| e.is_same(v));
    let mut moving = Vec::new();
    for other in explore_unique(model, piece, ShapeType::Edge)? {
        let forward = other.oriented(Orientation::Forward);
        if forward.is_same(edge) {
            continue;
        }
        let Some((a, b)) = edge_vertices(model, &forward)? else {
            continue;
        };
        let (a_moves, b_moves) = (old_end(&a), old_end(&b));
        if a_moves && b_moves {
            // The sliver between the two ends.
            swap.push((forward, Vec::new()));
            continue;
        }
        if !a_moves && !b_moves {
            continue;
        }
        moving.push((forward, a, b, a_moves));
    }
    // A moved edge keeps its curve, whose end lies within the old vertex's
    // reach but may miss the new vertex by as much as the two vertices are
    // apart; the new vertex is widened to take every such end in.
    let fresh_at = vertex_point(model, &fresh)?;
    let mut gap = 0.0_f64;
    for (forward, _, _, a_moves) in &moving {
        let (curve, range) = edge_curve(model, forward, tol)?;
        let t = if *a_moves { range.0 } else { range.1 };
        gap = gap.max(curve.point_at(t, tol)?.distance(fresh_at));
    }
    if gap > tol.confusion() {
        model.widen(&fresh, Tolerance::new_in(gap, tol)?)?;
    }
    for (forward, a, b, a_moves) in moving {
        let (_, range) = edge_curve(model, &forward, tol)?;
        let from = if a_moves { fresh.clone() } else { a };
        let to = if a_moves { b } else { fresh.clone() };
        let moved = piece_of(model, &forward, surface_id, range, &from, &to, tol)?;
        swap.push((forward, vec![moved]));
    }
    let face = rebuilt_face(model, piece, surface_id, tolerance, &swap, tol)?;
    Ok((face, ring))
}

/// A vertex's point, placed.
pub(crate) fn vertex_point(model: &Model, vertex: &Shape) -> OgeomResult<Point> {
    let Some(point) = model
        .node(vertex)
        .and_then(|n| n.data().as_vertex().map(|v| v.point))
    else {
        ogeom_bail!(Dangling, "vertex is not in this model");
    };
    Ok(vertex.transform(model.datums())?.apply(point))
}
