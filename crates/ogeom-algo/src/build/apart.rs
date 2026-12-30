//! Showing that two closed shells do not meet, face by face, by bounds that
//! move with the shells: rotating or mirroring both changes none of them.
//!
//! Each face is held in a [`Hull`] of points and circles drawn from its own
//! geometry: a planar face in the hull of its edges, a cylinder's or a
//! cone's between the circles at the ends of the run its edges span along
//! the axis, a sphere within its radius of its centre, a torus within its
//! tube's radius of its core circle, a B-spline patch in the hull of its
//! control points, cut in two where that does not do. A face on a plane,
//! cylinder, cone, sphere or torus is shown clear of another face's hull
//! by that surface's distance, worked in closed form over each point and
//! circle; two hulls are shown apart by a plane between them.

use ogeom_core::{OgeomResult, Tolerances, ogeom_bail};
use ogeom_geom::{BSplineSurface, Curve, SurfaceGeometry};
use ogeom_math::{Aabb, Cone, Cylinder, Direction, Plane, Point, Sphere, Torus, Transform, Vector};
use ogeom_topo::{Model, Shape, ShapeType};

/// How many times, at most, a patch is cut in two in showing it clear of
/// another face, each time across its longer side.
const CUTS: usize = 16;

/// How many hulls are read, at most, in showing one face clear of
/// another.
const PIECE_BUDGET: usize = 16384;

/// Points standing for each circle of a hull that lies on its circles,
/// where a distance with no closed form over a circle is read.
const RING_SAMPLES: u32 = 64;

/// A circle in space.
#[derive(Clone, Copy, Debug)]
struct Ring {
    centre: Point,
    /// Of unit length.
    normal: Vector,
    radius: f64,
}

impl Ring {
    /// The greatest distance from `c` to the circle.
    fn farthest_from(&self, c: Point) -> f64 {
        let to = self.centre - c;
        let h = to.dot(self.normal);
        let across = (to - self.normal * h).magnitude();
        h.hypot(across + self.radius)
    }

    /// The circle's extent along unit `n`, about `n · centre`.
    fn spread_along(&self, n: Vector) -> f64 {
        let along = n.dot(self.normal);
        self.radius * (1.0 - along * along).max(0.0).sqrt()
    }

    /// No less than the greatest distance from the line through `a` along
    /// unit `e` to a point of the circle, and equal to it where the circle
    /// stands square to the line.
    ///
    /// A point of the circle is `q + r w`, `w` a unit vector across the
    /// normal, and its square distance from the line is
    /// `|q'|² + 2 r q'·w' + r² |w'|²`, primes taken across the line: `q'·w`
    /// is at most the size of `q'` across the normal, and `|w'|` at most 1.
    fn farthest_from_line(&self, a: Point, e: Vector) -> f64 {
        let q = across(self.centre - a, e);
        let in_plane = (q - self.normal * q.dot(self.normal)).magnitude();
        (q.square_magnitude() + 2.0 * self.radius * in_plane + self.radius * self.radius).sqrt()
    }

    /// Points on the circle, every point of it within the returned distance
    /// of one of them.
    fn samples(&self) -> (Vec<Point>, f64) {
        let (u, v) = square_to(self.normal);
        let step = core::f64::consts::TAU / f64::from(RING_SAMPLES);
        let points = (0..RING_SAMPLES)
            .map(|k| {
                let (sin, cos) = (step * f64::from(k)).sin_cos();
                self.centre + (u * cos + v * sin) * self.radius
            })
            .collect();
        (points, 2.0 * self.radius * (step / 4.0).sin())
    }
}

/// `v` with its part along unit `e` taken out.
fn across(v: Vector, e: Vector) -> Vector {
    v - e * v.dot(e)
}

/// Two unit vectors square to unit `n` and to each other.
fn square_to(n: Vector) -> (Vector, Vector) {
    let pick = if n.x.abs() <= n.y.abs() && n.x.abs() <= n.z.abs() {
        Vector::new(1.0, 0.0, 0.0)
    } else if n.y.abs() <= n.z.abs() {
        Vector::new(0.0, 1.0, 0.0)
    } else {
        Vector::new(0.0, 0.0, 1.0)
    };
    let u = across(pick, n);
    let u = u * (1.0 / u.magnitude());
    (u, n.cross(u))
}

/// Points and circles a face lies near: within `pad` of their convex hull,
/// or, where `on_generators`, within `pad` of the points and circles
/// themselves.
#[derive(Clone, Debug, Default)]
struct Hull {
    points: Vec<Point>,
    rings: Vec<Ring>,
    pad: f64,
    on_generators: bool,
}

impl Hull {
    fn is_empty(&self) -> bool {
        self.points.is_empty() && self.rings.is_empty()
    }

    fn is_finite(&self) -> bool {
        self.pad.is_finite()
            && self.points.iter().all(|p| p.is_finite())
            && self
                .rings
                .iter()
                .all(|r| r.centre.is_finite() && r.normal.is_finite() && r.radius.is_finite())
    }

    /// The least and greatest of `n · (x - o)` over the hull, `n` of unit
    /// length: a linear function's extremes over a hull are at its points
    /// and on its circles.
    fn linear_range(&self, n: Vector, o: Point) -> (f64, f64) {
        let mut low = f64::INFINITY;
        let mut high = f64::NEG_INFINITY;
        for &p in &self.points {
            let s = n.dot(p - o);
            low = low.min(s);
            high = high.max(s);
        }
        for ring in &self.rings {
            let s = n.dot(ring.centre - o);
            let spread = ring.spread_along(n);
            low = low.min(s - spread);
            high = high.max(s + spread);
        }
        (low - self.pad, high + self.pad)
    }

    /// The greatest distance from `c` over the hull: a distance from a
    /// point is convex, so its greatest over a hull is at a point or on a
    /// circle of it.
    fn farthest_from(&self, c: Point) -> f64 {
        let points = self.points.iter().map(|&p| p.distance(c));
        let rings = self.rings.iter().map(|r| r.farthest_from(c));
        points.chain(rings).fold(f64::NEG_INFINITY, f64::max) + self.pad
    }

    /// No less than the greatest distance from the line through `a` along
    /// unit `e` over the hull, a convex function of the point.
    fn farthest_from_line(&self, a: Point, e: Vector) -> f64 {
        let points = self.points.iter().map(|&p| across(p - a, e).magnitude());
        let rings = self.rings.iter().map(|r| r.farthest_from_line(a, e));
        points.chain(rings).fold(f64::NEG_INFINITY, f64::max) + self.pad
    }

    /// The mean of its points and circles' centres.
    fn centroid(&self) -> Option<Point> {
        let all: Vec<Point> = self
            .points
            .iter()
            .copied()
            .chain(self.rings.iter().map(|r| r.centre))
            .collect();
        let first = *all.first()?;
        let sum = all
            .iter()
            .fold(Vector::new(0.0, 0.0, 0.0), |s, &p| s + (p - first));
        #[allow(clippy::cast_precision_loss, reason = "a count of points")]
        Some(first + sum * (1.0 / all.len() as f64))
    }

    /// Balls the face lies in: each point and samples of each circle,
    /// where the face lies on them, or one ball about the centroid.
    fn balls(&self) -> Vec<(Point, f64)> {
        if self.on_generators {
            let mut balls: Vec<(Point, f64)> = self.points.iter().map(|&p| (p, self.pad)).collect();
            for ring in &self.rings {
                let (points, reach) = ring.samples();
                balls.extend(points.into_iter().map(|p| (p, self.pad + reach)));
            }
            return balls;
        }
        self.centroid()
            .map(|c| vec![(c, self.farthest_from(c))])
            .unwrap_or_default()
    }
}

/// The surface a face lies on, where its distance is known in closed form.
#[derive(Clone, Copy, Debug)]
enum Carrier {
    Plane(Plane),
    Cylinder(Cylinder),
    Cone(Cone),
    Sphere(Sphere),
    Torus(Torus),
}

impl Carrier {
    /// Whether every number placing and sizing the carrier is finite.
    fn is_finite(&self) -> bool {
        let (frame, sizes) = match self {
            Self::Plane(s) => (s.frame(), [0.0, 0.0]),
            Self::Cylinder(s) => (s.frame(), [s.radius(), 0.0]),
            Self::Cone(s) => (s.frame(), [s.reference_radius(), s.half_angle()]),
            Self::Sphere(s) => (s.frame(), [s.radius(), 0.0]),
            Self::Torus(s) => (s.frame(), [s.major_radius(), s.minor_radius()]),
        };
        frame.origin().is_finite()
            && frame.z().vector().is_finite()
            && sizes.iter().all(|x| x.is_finite())
    }

    fn distance_to(&self, p: Point) -> f64 {
        match self {
            Self::Plane(s) => s.distance_to(p),
            Self::Cylinder(s) => s.distance_to(p),
            Self::Cone(s) => s.distance_to(p),
            Self::Sphere(s) => s.distance_to(p),
            Self::Torus(s) => s.distance_to(p),
        }
    }

    /// Whether every point within the hull stands farther than `clear`
    /// from the surface.
    fn clear_of(&self, hull: &Hull, clear: f64) -> bool {
        if hull.is_empty() {
            return false;
        }
        let shown = match self {
            Self::Plane(plane) => {
                let (low, high) = hull.linear_range(plane.normal().vector(), plane.origin());
                return low > clear || high < -clear;
            }
            Self::Sphere(sphere) => {
                let (c, r) = (sphere.centre(), sphere.radius());
                hull.farthest_from(c) < r - clear
                    || hull.centroid().is_some_and(|m| {
                        // A plane square to the centre's way to the hull,
                        // with the hull beyond it and the ball short of it.
                        let d = m - c;
                        let size = d.magnitude();
                        size > 0.0 && hull.linear_range(d * (1.0 / size), c).0 > r + clear
                    })
            }
            Self::Cylinder(cylinder) => {
                let axis = cylinder.axis();
                let (a, e) = (axis.location, axis.direction.vector());
                let r = cylinder.radius();
                hull.farthest_from_line(a, e) < r - clear
                    || hull.centroid().is_some_and(|m| {
                        let d = across(m - a, e);
                        let size = d.magnitude();
                        size > 0.0 && hull.linear_range(d * (1.0 / size), a).0 > r + clear
                    })
            }
            Self::Cone(cone) => inside_a_nappe(cone, hull, clear),
            Self::Torus(_) => false,
        };
        shown
            || hull
                .balls()
                .iter()
                .all(|&(z, reach)| self.distance_to(z) > reach + clear)
    }
}

/// Whether the hull lies inside one nappe of the cone, farther than
/// `clear` from its surface.
///
/// Measured from the apex along the axis by `z` and across it by `ρ`, a
/// point lies inside the nappe opening up the axis where
/// `ρ cos α - z sin α` is negative, and its size there is the point's
/// distance from that nappe; the other nappe lies beyond it. The function
/// is convex, so no more than `cos α` times the greatest `ρ` less `sin α`
/// times the least `z` over the hull.
fn inside_a_nappe(cone: &Cone, hull: &Hull, clear: f64) -> bool {
    let apex = cone.apex();
    let e = cone.axis().direction.vector();
    let (sin, cos) = cone.half_angle().abs().sin_cos();
    let reach = hull.farthest_from_line(apex, e);
    [e, -e].into_iter().any(|up| {
        let lowest = hull.linear_range(up, apex).0;
        reach.mul_add(cos, -(lowest * sin)) < -clear
    })
}

/// One face of a shell, as two shells are told apart by.
#[derive(Clone)]
pub(super) struct Wall {
    bounds: Aabb,
    /// The greatest of the face's tolerance and its edges' and vertices'.
    tolerance: f64,
    carrier: Option<Carrier>,
    /// How far the face may stand off its carrier past its tolerance: the
    /// spread of a flat patch's control points about its plane.
    slack: f64,
    hull: Hull,
    patch: Option<(BSplineSurface, Transform)>,
    /// Whether every number above is finite: a test on a number that is not
    /// proves nothing, and the wall is never shown clear.
    finite: bool,
}

/// The faces of `shell`, each as a [`Wall`].
pub(super) fn shell_walls(model: &Model, shell: &Shape, tol: Tolerances) -> OgeomResult<Vec<Wall>> {
    ogeom_topo::explore_unique(model, shell, ShapeType::Face)?
        .iter()
        .map(|face| face_wall(model, face, tol))
        .collect()
}

fn face_wall(model: &Model, face: &Shape, tol: Tolerances) -> OgeomResult<Wall> {
    use ogeom_geom::Transformable as _;
    let bounds = crate::measure::shape_bounds(model, face, tol)?;
    let Some(data) = model.node(face).and_then(|n| n.data().as_face()) else {
        ogeom_bail!(Dangling, "face is not in this model");
    };
    let mut tolerance = data.tolerance.get().max(tol.confusion());
    for edge in ogeom_topo::explore_unique(model, face, ShapeType::Edge)? {
        if let Some(e) = model.node(&edge).and_then(|n| n.data().as_edge()) {
            tolerance = tolerance.max(e.tolerance.get());
        }
    }
    for vertex in ogeom_topo::explore_unique(model, face, ShapeType::Vertex)? {
        if let Some(v) = model.node(&vertex).and_then(|n| n.data().as_vertex()) {
            tolerance = tolerance.max(v.tolerance.get());
        }
    }
    let placement = face.transform(model.datums())? * data.location.composed(model.datums())?;
    let surface = model.geometry().surface(data.surface);
    let placed = match surface {
        Some(SurfaceGeometry::BSpline(_)) | None => None,
        Some(s) => s.transformed(&placement, tol).ok(),
    };
    let mut carrier = None;
    let mut slack = 0.0;
    let mut patch = None;
    let mut hull = Hull::default();
    match (&placed, surface) {
        (Some(SurfaceGeometry::Plane(s)), _) => {
            carrier = Some(Carrier::Plane(s.plane()));
            hull = edge_hull(model, face, tol)?;
        }
        (Some(SurfaceGeometry::Cylinder(s)), _) => {
            let cylinder = s.cylinder();
            carrier = Some(Carrier::Cylinder(cylinder));
            let axis = cylinder.axis();
            let (a, e) = (axis.location, axis.direction.vector());
            let edges = edge_hull(model, face, tol)?;
            if !edges.is_empty() {
                // The face runs on past its edges as far as their band.
                let (low, high) = edges.linear_range(e, a);
                hull.rings = [low - tolerance, high + tolerance]
                    .map(|z| Ring {
                        centre: a + e * z,
                        normal: e,
                        radius: cylinder.radius(),
                    })
                    .to_vec();
            }
        }
        (Some(SurfaceGeometry::Cone(s)), _) => {
            let cone = s.cone();
            carrier = Some(Carrier::Cone(cone));
            let o = cone.frame().origin();
            let e = cone.axis().direction.vector();
            let edges = edge_hull(model, face, tol)?;
            if !edges.is_empty() {
                // The face's own rim lies within the edges' band of them,
                // so up to that far past them along the axis, and where the
                // rulings lie near square to the axis that takes it further
                // than the pad reaches off the rings at the edges' run. The
                // rings are taken there, and the pad holds the band about
                // the face.
                let (low, high) = edges.linear_range(e, o);
                let (low, high) = (low - tolerance, high + tolerance);
                hull.rings = [low, high]
                    .map(|z| Ring {
                        centre: o + e * z,
                        normal: e,
                        radius: cone.radius_at(z).abs(),
                    })
                    .to_vec();
                let apex = e.dot(cone.apex() - o);
                if low < apex && apex < high {
                    hull.points.push(cone.apex());
                }
            }
            // A cap over the apex reaches it from a rim that may lie
            // wholly to one side.
            if let Some(local) = surface.and_then(crate::measure::cone_of)
                && crate::measure::may_hold_apex(model, face, data.surface, &local, tol)?
            {
                hull.points.push(cone.apex());
            }
        }
        (Some(SurfaceGeometry::Sphere(s)), _) => {
            let sphere = s.sphere();
            carrier = Some(Carrier::Sphere(sphere));
            hull.points.push(sphere.centre());
            hull.pad = sphere.radius();
            hull.on_generators = true;
        }
        (Some(SurfaceGeometry::Torus(s)), _) => {
            let torus = s.torus();
            carrier = Some(Carrier::Torus(torus));
            hull.rings.push(Ring {
                centre: torus.centre(),
                normal: torus.axis().direction.vector(),
                radius: torus.major_radius(),
            });
            hull.pad = torus.minor_radius();
            hull.on_generators = true;
        }
        (_, Some(SurfaceGeometry::BSpline(spline))) => {
            if let Some(points) = placed_control_points(spline, &placement) {
                if let Some((plane, spread)) = flat(&points)
                    && spread <= tolerance
                {
                    carrier = Some(Carrier::Plane(plane));
                    slack = spread;
                }
                hull.points = points;
                patch = Some((spline.clone(), placement));
            }
        }
        _ => {}
    }
    if hull.is_empty() {
        // A surface with no hull of its own: the face's bound, which holds
        // it wherever it stands, if not as closely.
        hull = Hull {
            points: bounds.corners(),
            ..Hull::default()
        };
    }
    hull.pad += tolerance;
    let finite = bounds.low().is_some_and(Point::is_finite)
        && bounds.high().is_some_and(Point::is_finite)
        && (tolerance + slack).is_finite()
        && carrier.as_ref().is_none_or(Carrier::is_finite)
        && hull.is_finite();
    Ok(Wall {
        bounds,
        tolerance,
        carrier,
        slack,
        hull,
        patch,
        finite,
    })
}

/// The control points of `spline` where `placement` puts them, where its
/// weights are all positive, so the patch lies in their hull.
fn placed_control_points(spline: &BSplineSurface, placement: &Transform) -> Option<Vec<Point>> {
    let net = spline.grid().points();
    if net.iter().any(|w| w.weight.is_nan() || w.weight <= 0.0) {
        return None;
    }
    Some(net.iter().map(|w| placement.apply(w.point())).collect())
}

/// A plane through points, and how far the farthest of them stands off
/// it.
fn flat(points: &[Point]) -> Option<(Plane, f64)> {
    let first = *points.first()?;
    let far = points
        .iter()
        .copied()
        .max_by(|a, b| a.distance(first).total_cmp(&b.distance(first)))?;
    let side = far - first;
    let wide = points.iter().copied().max_by(|a, b| {
        side.cross(*a - first)
            .magnitude()
            .total_cmp(&side.cross(*b - first).magnitude())
    })?;
    let normal = Direction::from_ratios(side.cross(wide - first)).ok()?;
    let plane = Plane::through(first, normal);
    let spread = points
        .iter()
        .map(|&p| plane.distance_to(p))
        .fold(0.0, f64::max);
    Some((plane, spread))
}

/// The hull of `face`'s edges: each line by its ends, each circle as
/// itself, each ellipse by the corners of the square about it, each
/// B-spline by its control points, and anything else by its bound. A
/// planar face lies in the hull of its boundary, and a face on a cylinder
/// or a cone spans no more of the axis than its boundary does.
fn edge_hull(model: &Model, face: &Shape, tol: Tolerances) -> OgeomResult<Hull> {
    let mut hull = Hull::default();
    for edge in ogeom_topo::explore_unique(model, face, ShapeType::Edge)? {
        match super::placed_edge_curve(model, &edge, tol)? {
            Some((Curve::Circle(c), _)) => {
                let circle = c.circle();
                hull.rings.push(Ring {
                    centre: circle.centre(),
                    normal: circle.frame().z().vector(),
                    radius: circle.radius(),
                });
            }
            Some((Curve::Ellipse(c), _)) => {
                let ellipse = c.ellipse();
                let frame = ellipse.frame();
                let r = ellipse.major_radius().max(ellipse.minor_radius());
                let (x, y) = (frame.x().vector() * r, frame.y().vector() * r);
                let o = ellipse.centre();
                hull.points
                    .extend([o + x + y, o + x - y, o - x + y, o - x - y]);
            }
            Some((Curve::BSpline(c), _)) if c.control_points().iter().all(|w| w.weight > 0.0) => {
                hull.points
                    .extend(c.control_points().iter().map(|w| w.point()));
            }
            Some((Curve::Line(_), _)) => {
                for vertex in ogeom_topo::explore_unique(model, &edge, ShapeType::Vertex)? {
                    let Some(v) = model.node(&vertex).and_then(|n| n.data().as_vertex()) else {
                        ogeom_bail!(Dangling, "vertex is not in this model");
                    };
                    hull.points
                        .push(vertex.transform(model.datums())?.apply(v.point));
                }
            }
            _ => hull
                .points
                .extend(crate::measure::shape_bounds(model, &edge, tol)?.corners()),
        }
    }
    Ok(hull)
}

/// Whether no face of `a` meets a face of `b`, shown face by face.
pub(super) fn walls_apart(a: &[Wall], b: &[Wall], tol: Tolerances) -> bool {
    a.iter().all(|p| {
        b.iter().all(|q| {
            p.finite
                && q.finite
                && (!p.bounds.intersects(&q.bounds)
                    || clear_of(p, q, tol)
                    || clear_of(q, p, tol)
                    || pieces_apart(p, q, tol))
        })
    })
}

/// How far apart two faces must stand to be told apart.
fn clearance(a: &Wall, b: &Wall) -> f64 {
    a.tolerance + a.slack + b.tolerance + b.slack
}

/// Whether every point of `other` stands farther than both faces'
/// tolerances from the surface `wall` lies on, shown on `other`'s hull,
/// or on the hulls of its patch's pieces, cut up to [`CUTS`] times.
fn clear_of(wall: &Wall, other: &Wall, tol: Tolerances) -> bool {
    let Some(carrier) = &wall.carrier else {
        return false;
    };
    let clear = clearance(wall, other);
    if carrier.clear_of(&other.hull, clear) {
        return true;
    }
    let Some(piece) = Piece::whole(other) else {
        return false;
    };
    fn shown(
        carrier: &Carrier,
        piece: &Piece,
        clear: f64,
        budget: &mut usize,
        tol: Tolerances,
    ) -> bool {
        if *budget == 0 {
            return false;
        }
        *budget -= 1;
        if carrier.clear_of(&piece.hull, clear) {
            return true;
        }
        piece
            .halves(tol)
            .is_some_and(|parts| parts.iter().all(|p| shown(carrier, p, clear, budget, tol)))
    }
    let mut budget = PIECE_BUDGET;
    shown(carrier, &piece, clear, &mut budget, tol)
}

/// A face's hull, or one piece of its patch's with where it lies on the
/// patch.
#[derive(Clone)]
struct Piece<'w> {
    hull: Hull,
    patch: Option<Cut<'w>>,
}

/// Where a piece lies on a patch: the part of the patch's domain it
/// covers, the lengths of its control net along `u` and along `v`, and how
/// many more times it may be cut.
#[derive(Clone, Copy)]
struct Cut<'w> {
    spline: &'w BSplineSurface,
    placement: &'w Transform,
    u: (f64, f64),
    v: (f64, f64),
    sides: (f64, f64),
    left: usize,
}

impl<'w> Piece<'w> {
    /// The whole patch `wall` lies on, if it lies on one.
    fn whole(wall: &'w Wall) -> Option<Self> {
        let (spline, placement) = wall.patch.as_ref()?;
        let (u, v) = ogeom_geom::Surface::domain(spline);
        Some(Self {
            hull: wall.hull.clone(),
            patch: Some(Cut {
                spline,
                placement,
                u,
                v,
                sides: net_sides(spline, placement),
                left: CUTS,
            }),
        })
    }

    fn of_wall(wall: &'w Wall) -> Self {
        Self::whole(wall).unwrap_or_else(|| Self {
            hull: wall.hull.clone(),
            patch: None,
        })
    }

    /// The two halves across its longer side, while cuts are left and the
    /// patch cuts there.
    fn halves(&self, tol: Tolerances) -> Option<[Self; 2]> {
        let cut = self.patch?;
        if cut.left == 0 {
            return None;
        }
        let (u, v) = (cut.u, cut.v);
        let ranges = if cut.sides.0 >= cut.sides.1 {
            let m = f64::midpoint(u.0, u.1);
            [((u.0, m), v), ((m, u.1), v)]
        } else {
            let m = f64::midpoint(v.0, v.1);
            [(u, (v.0, m)), (u, (m, v.1))]
        };
        let half = |(u, v): ((f64, f64), (f64, f64))| -> Option<Self> {
            let piece = cut.spline.segment(u, v, tol).ok()?;
            let points = placed_control_points(&piece, cut.placement)?;
            Some(Self {
                hull: Hull {
                    points,
                    pad: self.hull.pad,
                    ..Hull::default()
                },
                patch: Some(Cut {
                    u,
                    v,
                    sides: net_sides(&piece, cut.placement),
                    left: cut.left - 1,
                    ..cut
                }),
            })
        };
        Some([half(ranges[0])?, half(ranges[1])?])
    }

    /// The greatest distance from the hull's centroid to a point of it.
    fn reach(&self) -> f64 {
        self.hull
            .centroid()
            .map_or(f64::INFINITY, |c| self.hull.farthest_from(c))
    }
}

/// The longest run of `spline`'s control net along `u`, and along `v`,
/// where `placement` puts it.
fn net_sides(spline: &BSplineSurface, placement: &Transform) -> (f64, f64) {
    let grid = spline.grid();
    let (nu, nv) = (grid.u_count(), grid.v_count());
    let at = |i: usize, j: usize| grid.get(i, j).map(|w| placement.apply(w.point()));
    let step = |a: Option<Point>, b: Option<Point>| a.zip(b).map_or(0.0, |(a, b)| a.distance(b));
    let along_u = (0..nv)
        .map(|j| (1..nu).map(|i| step(at(i - 1, j), at(i, j))).sum::<f64>())
        .fold(0.0, f64::max);
    let along_v = (0..nu)
        .map(|i| (1..nv).map(|j| step(at(i, j - 1), at(i, j))).sum::<f64>())
        .fold(0.0, f64::max);
    (along_u, along_v)
}

/// Whether a plane stands between the two hulls with both faces'
/// tolerances to spare, square to the way from one centroid to the other.
fn hulls_apart(a: &Hull, b: &Hull, clear: f64) -> bool {
    let (Some(ca), Some(cb)) = (a.centroid(), b.centroid()) else {
        return false;
    };
    let d = cb - ca;
    let size = d.magnitude();
    if size == 0.0 || !size.is_finite() {
        return false;
    }
    let n = d * (1.0 / size);
    a.linear_range(n, ca).1 + clear < b.linear_range(n, ca).0
}

/// Whether the two faces' hulls, or their patches' pieces, the wider of
/// a pair cut in two where it cuts, stand apart by planes.
fn pieces_apart(a: &Wall, b: &Wall, tol: Tolerances) -> bool {
    fn apart(a: &Piece, b: &Piece, clear: f64, budget: &mut usize, tol: Tolerances) -> bool {
        if *budget == 0 {
            return false;
        }
        *budget -= 1;
        if hulls_apart(&a.hull, &b.hull, clear) {
            return true;
        }
        let a_first = a.reach() >= b.reach();
        for split_a in [a_first, !a_first] {
            let (cut, kept) = if split_a { (a, b) } else { (b, a) };
            if let Some(parts) = cut.halves(tol) {
                return parts.iter().all(|p| {
                    if split_a {
                        apart(p, kept, clear, budget, tol)
                    } else {
                        apart(kept, p, clear, budget, tol)
                    }
                });
            }
        }
        false
    }
    let mut budget = PIECE_BUDGET;
    apart(
        &Piece::of_wall(a),
        &Piece::of_wall(b),
        clearance(a, b),
        &mut budget,
        tol,
    )
}

#[cfg(test)]
#[allow(clippy::unwrap_used, reason = "test code")]
mod tests {
    use super::*;
    use core::f64::consts::TAU;
    use ogeom_geom::{CircleCurve, ConeSurface, PlaneSurface};
    use ogeom_math::Frame;

    const T: Tolerances = Tolerances::millimetres();

    /// A square face of half-side `s` on the plane `x = x`, about `(0, z)`.
    fn square_at(m: &mut Model, x: f64, z: f64, s: f64) -> Shape {
        let corners = [(-s, -s), (s, -s), (s, s), (-s, s)].map(|(y, dz)| Point::new(x, y, z + dz));
        let wire = crate::make_polygon(m, &corners, true, T).unwrap().shape;
        let plane = Plane::new(Frame::about(corners[0], Direction::X));
        crate::make_face(m, PlaneSurface::new(plane).into(), &[wire], T)
            .unwrap()
            .shape
    }

    /// The cap of a wide cone, five times as wide as it is tall, whose edge
    /// runs on the circle of radius `r` at `z = 0` and whose rim on the cone
    /// stands `drop` below it: the edge holds the rim within its tolerance,
    /// and the face runs on past the edge's height along the axis.
    fn dropped_cap(m: &mut Model, r: f64, drop: f64) -> Shape {
        let k = 5.0_f64;
        let at = |z: f64| Frame::about(Point::new(0.0, 0.0, z), Direction::Z);
        let cone = |z: f64| -> SurfaceGeometry {
            ConeSurface::new(Cone::new(at(z), r, -k.atan(), T).unwrap(), (0.0, r / k))
                .unwrap()
                .into()
        };
        let circle = CircleCurve::new(ogeom_math::Circle::new(at(0.0), r, T).unwrap());
        let rim = crate::make_edge(m, circle.into(), (0.0, TAU), T)
            .unwrap()
            .shape;
        let face = crate::make_face_with_pcurves(m, cone(0.0), &[vec![rim]], T)
            .unwrap()
            .shape;
        let id = m.node(&face).unwrap().data().as_face().unwrap().surface;
        *m.geometry_mut().surface_mut(id).unwrap() = cone(-drop);
        crate::state_pcurve_gaps(m, &face, T).unwrap();
        face
    }

    #[test]
    fn a_wide_cone_face_is_held_out_to_its_rim_where_the_rim_runs_past_its_edge() {
        let drop = 1e-2;
        // Beside the rim, closer than the two faces' tolerances, and well
        // clear of it.
        for (gap, apart) in [(0.5 * drop, false), (0.2, true)] {
            let mut m = Model::new();
            let cap = dropped_cap(&mut m, 1.0, drop);
            let edge = ogeom_topo::explore_unique(&m, &cap, ShapeType::Edge).unwrap()[0].clone();
            let t = m
                .node(&edge)
                .unwrap()
                .data()
                .as_edge()
                .unwrap()
                .tolerance
                .get();
            assert!(t >= drop && t < 2.0 * drop, "the edge states {t}");
            let beside = square_at(&mut m, 1.0 + gap, -drop, 0.05);
            let (a, b) = (
                face_wall(&m, &cap, T).unwrap(),
                face_wall(&m, &beside, T).unwrap(),
            );
            assert_eq!(walls_apart(&[a], &[b], T), apart, "{gap} beside the rim");
        }
    }

    #[test]
    fn a_face_whose_numbers_are_not_all_finite_is_never_shown_apart() {
        for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            let mut m = Model::new();
            let near = square_at(&mut m, 0.0, 0.0, 1.0);
            // Far off, but with one corner that is not a point.
            let far = square_at(&mut m, 50.0, 0.0, 1.0);
            let corner =
                ogeom_topo::explore_unique(&m, &far, ShapeType::Vertex).unwrap()[0].clone();
            if let ogeom_topo::NodeData::Vertex(v) = m.node_mut(&corner).unwrap().data_mut() {
                v.point = Point::new(50.0, bad, 1.0);
            }
            let (a, b) = (
                face_wall(&m, &near, T).unwrap(),
                face_wall(&m, &far, T).unwrap(),
            );
            assert!(
                !walls_apart(std::slice::from_ref(&a), std::slice::from_ref(&b), T),
                "{bad}"
            );
            assert!(!walls_apart(&[b], &[a], T), "{bad}");
        }
    }
}
