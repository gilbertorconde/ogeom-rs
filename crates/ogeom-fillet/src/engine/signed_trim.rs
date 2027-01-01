//! Trim through at a re-entrant edge with a convex round on a different
//! support at each end. The wall across one rail is also the square cap of
//! the opposite round. The original carrier ends at that wall; the part
//! past it is a separate, reversed face, not an extension of the same wire.

mod build;
mod planes;

use super::classify::{self, Planar, Seat};
use super::{Id, flat_faces, guards, id};
use ogeom_algo::{self as a, Built, History};
use ogeom_core::{FastMap, OgeomResult, Tolerances, ogeom_bail};
use ogeom_geom::{BSpline2d, BSplineCurve, BSplineSurface, Curve, Surface, SurfaceGeometry};
use ogeom_math::{ControlGrid, KnotVector, Point, Point2, Vector, Weighted};
use ogeom_topo::{
    EdgeRepr, Location, Model, NodeData, Orientation, Shape, ShapeType, SurfaceId, explore_unique,
};

#[derive(Clone, Copy)]
struct Side {
    edge: Id,
    to: Id,
}

/// At V, S is the shared support, U the other convex support, H the
/// other concave support. Coordinates are signed distances (S, -U, H).
#[derive(Clone, Copy)]
struct End {
    start: Id,
    tip: Id,
    edge: Id,
    shared: usize,
    outer: usize,
    carrier: usize,
    cap: usize,
    sharp: Side,
    feet: [Side; 2],
    v: Point,
    s: Vector,
    u: Vector,
    h: Vector,
    axis: Vector,
    r: f64,
}

impl End {
    fn offset(self, s: f64, u: f64, g: f64) -> Vector {
        let det = self.s.dot(self.u.cross(self.h));
        (self.u.cross(self.h) * s - self.h.cross(self.s) * u + self.s.cross(self.u) * g) / det
    }

    fn world(self, s: f64, u: f64, g: f64) -> Point {
        self.v + self.offset(s, u, g)
    }
    fn width(self) -> f64 {
        self.r * (1. - self.s.dot(self.h))
    }
    fn x(self) -> Point {
        self.world(0., self.r, self.width())
    }
    fn y(self) -> Point {
        self.world(-self.r, 0., 0.)
    }
    fn z(self) -> Point {
        self.world(self.width(), 0., 0.)
    }
    fn inward(self, p: Point) -> f64 {
        -self.u.dot(p - self.v)
    }

    fn cut_planes(self, tip: Point) -> [(Point, Vector); 6] {
        let Self {
            v,
            s,
            u,
            h,
            r,
            axis,
            ..
        } = self;
        [
            (v, s),
            (v - s * r, -s),
            (v, u),
            (v - u * r, -u),
            (v, -h),
            (tip, axis),
        ]
    }

    fn fill_planes(self, far: End) -> [(Point, Vector); 6] {
        let Self { v, s, h, u, .. } = self;
        let width = self.width();
        [
            (v, -s),
            (v + s * width, s),
            (v, -h),
            (v + h * width, h),
            (v, u),
            (far.v, far.u),
        ]
    }
}

struct Plan {
    near: End,
    far: End,
    spine: Id,
    d: Point,
    k: Point,
}

type Seats = FastMap<(Id, Id), Seat>;

fn end(p: &Planar, seats: &Seats, spine: Seat, band: Seat, r: f64, tol: Tolerances) -> Option<End> {
    let (a, b) = band.ends;
    let on = |v| v == spine.ends.0 || v == spine.ends.1;
    let (start, tip) = match (on(a), on(b)) {
        (true, false) => (a, b),
        (false, true) => (b, a),
        _ => return None,
    };
    let shared = *band.faces.iter().find(|f| spine.faces.contains(f))?;
    let outer = *band.faces.iter().find(|&&f| f != shared)?;
    let carrier = *spine.faces.iter().find(|&&f| f != shared)?;
    let third = |v, f, g| {
        let around = classify::faces_round(&p.faces, v)?;
        if around.len() != 3 || !around.contains(&f) || !around.contains(&g) {
            return None;
        }
        around.into_iter().find(|&i| i != f && i != g)
    };
    if third(start, shared, outer)? != carrier {
        return None;
    }
    let cap = third(tip, shared, outer)?;
    let side = |v, f, g, convex| {
        let seat = seats.values().find(|e| {
            (e.ends.0 == v || e.ends.1 == v) && e.faces.contains(&f) && e.faces.contains(&g)
        })?;
        let to = if seat.ends.0 == v {
            seat.ends.1
        } else {
            seat.ends.0
        };
        (seat.convex == convex).then_some(Side {
            edge: seat.edge,
            to,
        })
    };
    let sharp = side(start, outer, carrier, false)?;
    let feet = [side(tip, shared, cap, true)?, side(tip, outer, cap, true)?];
    let v = p.points[&start];
    let [s, u, h, axis] = [shared, outer, carrier, cap].map(|i| p.faces[i].normal);
    let along = (p.points[&tip] - v).normalized(tol).ok()?;
    let eps = tol.confusion();
    // Acute support pairs keep both chart apexes on the material side.
    // Both longitudinal directions must cross their end plane strictly.
    if s.dot(u).abs() > tol.angular()
        || (along - axis).magnitude() > tol.angular()
        || u.dot(h) <= tol.angular()
        || s.dot(h) <= tol.angular()
        || axis.dot(h) * r <= eps
        || r * (1. - s.dot(h)) <= eps
    {
        return None;
    }
    let e = End {
        start,
        tip,
        edge: band.edge,
        shared,
        outer,
        carrier,
        cap,
        sharp,
        feet,
        v,
        s,
        u,
        h,
        axis,
        r,
    };
    for (origin, side, point) in [
        (v, sharp, e.y()),
        (p.points[&tip], feet[0], p.points[&tip] - u * r),
        (p.points[&tip], feet[1], p.points[&tip] - s * r),
    ] {
        if !between(origin, point, p.points[&side.to], eps) {
            return None;
        }
    }
    Some(e)
}

fn between(a: Point, p: Point, b: Point, eps: f64) -> bool {
    let d = b - a;
    let l = d.magnitude();
    (p - a).cross(d).magnitude() < eps * l && (p - a).dot(d) > eps * l && (b - p).dot(d) > eps * l
}

/// A cut or fill fits in a convex cell: a rectangle swept along its
/// guiding edge and clipped at the two end planes. Exclude whole finite
/// faces, including holes, not just their vertices or rail midpoints.
struct Cell {
    planes: [(Point, Vector); 6],
    corners: [Point; 8],
}

impl Cell {
    fn clear(&self, p: &Planar, local: &[usize], allowed: &[Id], eps: f64) -> bool {
        for (&(a, b), edge) in &p.edges {
            if allowed.contains(edge) {
                continue;
            }
            let (a, b) = (p.points[&a], p.points[&b]);
            let (mut lo, mut hi) = (0_f64, 1_f64);
            for &(o, n) in &self.planes {
                let d = n.dot(b - a);
                let t = eps - n.dot(a - o);
                if d > 0. {
                    hi = hi.min(t / d);
                } else if d < 0. {
                    lo = lo.max(t / d);
                } else if t < 0. {
                    hi = -1.;
                    break;
                }
            }
            if hi >= lo {
                return false;
            }
        }
        // With every boundary excluded, a plane section is connected and
        // is either wholly in its face or wholly out. Test one point on it.
        for (i, f) in p.faces.iter().enumerate() {
            if local.contains(&i) {
                continue;
            }
            let o = p.points[&f.corners[0]];
            let height = |q: Point| f.normal.dot(q - o);
            let mut a = self.corners[0];
            let mut b = a;
            for &q in &self.corners[1..] {
                if height(q) < height(a) {
                    a = q;
                }
                if height(q) > height(b) {
                    b = q;
                }
            }
            if height(a) > eps || height(b) < -eps {
                continue;
            }
            let at = if height(a) >= 0. {
                a
            } else if height(b) <= 0. {
                b
            } else {
                a + (b - a) * (height(a) / (height(a) - height(b)))
            };
            let basis = flat_faces::basis(f.normal);
            let mut inside = false;
            for ring in f.loops() {
                let sides: Vec<_> = ring
                    .iter()
                    .zip(ring.iter().cycle().skip(1))
                    .map(|(x, y)| [p.points[x], p.points[y]])
                    .collect();
                inside ^= flat_faces::inside(&sides, at, basis);
            }
            if inside {
                return false;
            }
        }
        true
    }
}

fn cut_clear(p: &Planar, e: End, spine: Id, eps: f64) -> bool {
    let End {
        v, s, u, r, axis, ..
    } = e;
    let tip = p.points[&e.tip];
    let mut corners = [v; 8];
    for (i, (x, y)) in [(0., 0.), (-r, 0.), (0., r), (-r, r)]
        .into_iter()
        .enumerate()
    {
        corners[i] = e.world(x, y, 0.);
        corners[i + 4] = tip + s * x - u * y;
        if axis.dot(corners[i + 4] - corners[i]) <= eps {
            return false;
        }
    }
    let cell = Cell {
        planes: e.cut_planes(tip),
        corners,
    };
    cell.clear(
        p,
        &[e.shared, e.outer, e.carrier, e.cap],
        &[e.edge, spine, e.sharp.edge, e.feet[0].edge, e.feet[1].edge],
        eps,
    )
}

fn plan(p: &Planar, spine: Id, near: End, far: End, tol: Tolerances) -> Option<Plan> {
    let eps = tol.confusion();
    let End { v, s, u, h, r, .. } = near;
    let w = far.axis;
    let tip = p.points[&far.tip];
    let width = near.width();
    // On H the cap W is alpha*(s-sD) - beta*u. Its intersections
    // with the extended sharp side and the rail give D and K.
    let alpha = w.dot(near.offset(1., 0., 0.));
    let beta = -w.dot(near.offset(0., 1., 0.));
    if alpha * r <= eps || beta * r <= eps {
        return None;
    }
    let sd = w.dot(tip - v) / alpha;
    let slope = alpha / beta;
    let uk = slope * (width - sd);
    if !(sd > eps && width - sd > eps && uk > eps) {
        return None;
    }
    let d = near.world(sd, 0., 0.);
    let k = near.world(width, uk, 0.);
    if !between(tip - far.u * r, k, d, eps)
        || !between(k, d, p.points[&far.feet[0].to], eps)
        || !between(near.z(), k, far.x(), eps)
    {
        return None;
    }
    // Across the whole convex normal cone of the finite edge, the other
    // foot is at slope*(r-sD) - b*cos(phi) - c*sin(phi). Its maximum
    // must fall short of the retained S face, which starts at u=r.
    let b = r * (slope * s.dot(h) + u.dot(h));
    let c = r * (slope * s.dot(w) + u.dot(w));
    if b <= eps || c <= eps || slope * (r - sd) - b.min(c) >= r - eps {
        return None;
    }
    let mut corners = [v; 8];
    for (i, (x, g)) in [(0., 0.), (width, 0.), (0., width), (width, width)]
        .into_iter()
        .enumerate()
    {
        corners[i] = near.world(x, 0., g);
        corners[i + 4] = far.world(g, 0., x);
        if near.inward(corners[i + 4]) <= uk + eps || far.inward(corners[i]) <= eps {
            return None;
        }
    }
    let fill = Cell {
        planes: near.fill_planes(far),
        corners,
    };
    if !fill.clear(
        p,
        &[near.shared, near.carrier, near.outer, far.outer, far.cap],
        &[
            spine,
            near.edge,
            far.edge,
            near.sharp.edge,
            far.sharp.edge,
            far.feet[0].edge,
        ],
        crate::marched::band_fit_target(tol),
    ) {
        return None;
    }
    Some(Plan {
        near,
        far,
        spine,
        d,
        k,
    })
}

fn read(p: &Planar, edges: &[Shape], r: f64, tol: Tolerances) -> Option<Plan> {
    let seats = p.seats()?;
    let selected = |e: &&Seat| edges.iter().any(|s| s.is_same(&p.shapes[&e.edge]));
    let mut bands = seats.values().filter(selected).filter(|e| e.convex);
    let spine = *seats.values().filter(selected).find(|e| !e.convex)?;
    let a = end(p, &seats, spine, *bands.next()?, r, tol)?;
    let b = end(p, &seats, spine, *bands.next()?, r, tol)?;
    // Repeated selections describe one round. No fourth occurrence,
    // including an edge outside this solid, may be silently dropped.
    if edges.iter().any(|edge| {
        ![spine.edge, a.edge, b.edge]
            .iter()
            .any(|id| edge.is_same(&p.shapes[id]))
    }) {
        return None;
    }
    if a.start == b.start || a.tip == b.tip || a.shared != b.carrier || b.shared != a.carrier {
        return None;
    }
    let roles = [a.shared, b.shared, a.outer, b.outer, a.cap, b.cap];
    for (i, &f) in roles.iter().enumerate() {
        let face = &p.faces[f];
        if roles[..i].contains(&f)
            || face.plane.is_none()
            || face
                .holes
                .iter()
                .flatten()
                .any(|v| [a.start, b.start, a.tip, b.tip].contains(v))
        {
            return None;
        }
    }
    // Keep unrelated boundaries clear by at least the full fit allowance
    // used to certify the Kato sectors, not just the edge tolerance.
    let fit = crate::marched::band_fit_target(tol);
    if !cut_clear(p, a, spine.edge, fit) || !cut_clear(p, b, spine.edge, fit) {
        return None;
    }
    match (
        plan(p, spine.edge, a, b, tol),
        plan(p, spine.edge, b, a, tol),
    ) {
        (Some(one), None) | (None, Some(one)) => Some(one),
        _ => None,
    }
}

impl Plan {
    fn wall(&self) -> crate::round::transfinite::Wall {
        crate::round::transfinite::Wall {
            origin: self.near.v,
            carrier: self.near.h,
            normal: self.far.axis,
            distance: self.far.axis.dot(self.d - self.near.v),
            dual: self.near.offset(0., 0., 1.),
            radius: self.near.r,
        }
    }
}

pub(crate) fn rounds(
    m: &mut Model,
    solid: &Shape,
    edges: &[Shape],
    r: f64,
    tol: Tolerances,
) -> OgeomResult<Option<Built>> {
    if edges.len() < 3 || !solid.location().is_identity() {
        return Ok(None);
    }
    let Some(p) = classify::read_planar(m, solid, tol)? else {
        return Ok(None);
    };
    let Some(plan) = read(&p, edges, r, tol) else {
        return Ok(None);
    };
    let mut history = History::new();
    let mut builder = build::Builder {
        m,
        p: &p,
        tol,
        history: &mut history,
    };
    let Some((faces, underside)) = builder.assemble(&plan)? else {
        return Ok(None);
    };
    let shell = a::make_shell(m, &faces)?.shape;
    if !a::is_shell_closed(m, &shell)? {
        ogeom_bail!(Construction, "the signed round leaves an open shell");
    }
    let shape = m.add_solid(&[shell])?;
    guards::solid_fits_over(m, &shape, None, Some((&underside, plan.wall())), tol)?;
    if guards::touches_itself(m, &shape, tol)?
        || !a::check_self_intersection(m, &shape, tol)?.is_empty()
        || !a::inside_out_faces(m, &shape, tol)?.is_empty()
    {
        ogeom_bail!(
            Construction,
            "the signed round crosses a face or closes on the void side"
        );
    }
    history.modify(solid, shape.clone());
    Ok(Some(Built::new(shape, history)))
}
