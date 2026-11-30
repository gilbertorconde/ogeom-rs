//! Hold edge on a round whose chain turns (ADR 0001, part "Hold edge, a
//! round whose chain turns"): a line, an arc and a line, joined
//! tangentially, the arc in the top's plane and the wall about it a
//! cylinder on the arc's axis. One line is held as a straight round, its
//! end at the arc left open. Past it the ball is the band's: turned about
//! the arc's axis it stays tangent to the top and to the wall, so the
//! round over the arc is the torus the band's section sweeps, exactly, and
//! over the other line the band's cylinder. The pieces share the band's
//! section at each join and meet G1 there.

use ogeom_core::{OgeomResult, Tolerances};
use ogeom_geom::{CylinderSurface, Surface as _, SurfaceGeometry, TorusSurface};
use ogeom_math::{Aabb, Cylinder, Direction, Frame, Point, Torus, Vector};
use ogeom_topo::{Model, Shape};

use super::{
    Curve, Curved, Hold, Id, Seat, SheetCurve, ToolFace, arc, faces_of, others_at, outward,
    segment, straight,
};

/// Stations round the arc and along the other line where the band's
/// room is read.
const ROUND: usize = 48;
const ALONG: usize = 16;

/// Where the held line's tool is left open: its point on the edge, its
/// contacts on `b` and on `a`, and the curves across `b`, round the
/// band's section and across `a` there.
#[derive(Debug, Clone, Copy)]
pub(super) struct Open {
    pub(super) edge: usize,
    pub(super) b: usize,
    pub(super) a: usize,
    pub(super) b_seg: usize,
    pub(super) section: usize,
    pub(super) a_seg: usize,
}

/// Two lines, each joined to one arc at a vertex, and each line's other
/// end.
struct Chain {
    lines: [Id; 2],
    arc: Id,
    joins: [Id; 2],
    outer: [Id; 2],
}

/// The band past the held line's open end: round the arc, about its axis
/// through `hub` along `up` (the outward normal of the top, `a`) through
/// `sweep` from the join, then along the other line, along `dir` for
/// `len`, to its end face.
#[derive(Debug, Clone)]
pub(super) struct Tail {
    hub: Point,
    up: Vector,
    sweep: f64,
    dir: Vector,
    len: f64,
    /// Over the arc and along the other line: the wall and the top.
    over_arc: [usize; 2],
    over_line: [usize; 2],
    end: usize,
    end_normal: Vector,
}

/// `p` turned by `angle` about the line through `hub` along the unit `up`.
fn turned(p: Point, hub: Point, up: Vector, angle: f64) -> Point {
    hub + turned_vector(p - hub, up, angle)
}

fn turned_vector(v: Vector, up: Vector, angle: f64) -> Vector {
    let (sin, cos) = angle.sin_cos();
    v * cos + up.cross(v) * sin + up * (up.dot(v) * (1.0 - cos))
}

/// `ids` read as a chain that turns: two lines and one open arc, each line
/// joined to the arc at one of its ends, tangentially; `None` for any
/// other.
fn chain(curved: &Curved, ids: &[Id], tol: Tolerances) -> Option<Chain> {
    if ids.len() != 3 {
        return None;
    }
    let mut lines = Vec::new();
    let mut arcs = Vec::new();
    for e in ids {
        match &curved.edges.get(e)?.curve {
            Curve::Line(_) => lines.push(*e),
            Curve::Circle(_) => arcs.push(*e),
            _ => return None,
        }
    }
    let (&[l0, l1], &[k]) = (&lines[..], &arcs[..]) else {
        return None;
    };
    let edge = &curved.edges[&k];
    let Curve::Circle(circle) = &edge.curve else {
        return None;
    };
    if edge.ends.0 == edge.ends.1 {
        return None;
    }
    let circle = circle.circle();
    let (centre, axis) = (circle.centre(), circle.frame().z().vector());
    let mut joins = [edge.ends.0; 2];
    let mut outer = [edge.ends.0; 2];
    for (i, line) in [l0, l1].into_iter().enumerate() {
        let e = &curved.edges[&line];
        let on_arc = |v: Id| v == edge.ends.0 || v == edge.ends.1;
        let (join, other) = if on_arc(e.ends.0) && !on_arc(e.ends.1) {
            (e.ends.0, e.ends.1)
        } else if on_arc(e.ends.1) && !on_arc(e.ends.0) {
            (e.ends.1, e.ends.0)
        } else {
            return None;
        };
        let (j, o) = (curved.points[&join], curved.points[&other]);
        let d = (j - o) / j.distance(o);
        let t = axis.cross(j - centre);
        if d.cross(t).magnitude() > tol.angular() * t.magnitude() {
            return None;
        }
        joins[i] = join;
        outer[i] = other;
    }
    (joins[0] != joins[1]).then_some(Chain {
        lines: [l0, l1],
        arc: k,
        joins,
        outer,
    })
}

/// A round of the chain that turns, `ids`, held on one of its lines as
/// [`straight`] holds it, the band running on past that line's join round
/// the arc and along the other line; `None` for any other request, where
/// the held stretch reaches a join, where both lines or neither would be
/// held, or where anything else of the solid stands within the band's
/// reach past the join.
///
/// # Errors
///
/// As reading the solid.
pub(super) fn reach(
    model: &Model,
    solid: &Shape,
    curved: &Curved,
    ids: &[Id],
    radius: f64,
    tol: Tolerances,
) -> OgeomResult<Option<Hold>> {
    let Some(chain) = chain(curved, ids, tol) else {
        return Ok(None);
    };
    let ours: Vec<usize> = ids.iter().flat_map(|e| faces_of(curved, *e)).collect();
    let mut found = Vec::new();
    for i in 0..2 {
        let line = chain.lines[i];
        let ends = curved.edges[&line].ends;
        let open = usize::from(ends.1 == chain.joins[i]);
        let other = chain.lines[1 - i];
        let mut past: Vec<usize> = [chain.arc, other]
            .iter()
            .flat_map(|e| faces_of(curved, *e))
            .collect();
        past.extend(others_at(curved, chain.outer[1 - i], &ours));
        let Some(mut hold) = straight(
            model,
            solid,
            curved,
            (&[line], ends),
            Some((open, ids, &past)),
            radius,
            tol,
        )?
        else {
            continue;
        };
        let Some(tail) = Tail::read(model, &hold, &chain, i, tol)? else {
            continue;
        };
        hold.tail = Some(tail);
        found.push(hold);
    }
    let [hold] = &found[..] else {
        return Ok(None);
    };
    Ok(Some(hold.clone()))
}

impl Tail {
    /// The band past the open end of `hold`, held on line `i` of `chain`;
    /// `None` where the held edges do not lie on the top (the face whose
    /// normal runs along the arc's axis), the wall about the arc is not a
    /// cylinder on its axis, the walls do not stand square to the top, the
    /// arc does not turn the short way from the held line to the other,
    /// the other line's end face does not stand square to it, the band's
    /// section would sweep a torus that is not a ring, or anything of the
    /// solid but the band's faces stands within its reach.
    #[allow(
        clippy::too_many_lines,
        reason = "the band past the join, read in turn"
    )]
    fn read(
        model: &Model,
        hold: &Hold,
        chain: &Chain,
        i: usize,
        tol: Tolerances,
    ) -> OgeomResult<Option<Self>> {
        let (eps, ang) = (tol.confusion(), tol.angular());
        let c = &hold.curved;
        let Curve::Circle(circle) = &c.edges[&chain.arc].curve else {
            return Ok(None);
        };
        let circle = circle.circle();
        let (hub, axis, rc) = (
            circle.centre(),
            circle.frame().z().vector(),
            circle.radius(),
        );
        // The held edges lie on the top, `a`, whose normal runs along the
        // arc's axis; the wall, `b`, stands square to it.
        let (up, wall_normal) = (hold.na, hold.nb);
        if up.cross(axis).magnitude() > ang || wall_normal.dot(up).abs() > ang {
            return Ok(None);
        }
        let (join, next) = (c.points[&chain.joins[i]], c.points[&chain.joins[1 - i]]);
        let far = c.points[&chain.outer[1 - i]];
        let on_top = |fi: usize, at: Point| {
            matches!(c.faces[fi].surface, SurfaceGeometry::Plane(_))
                && outward(c, fi, at).is_some_and(|n| n.dot(up) >= 1.0 - ang)
        };
        // Over the arc: the top, and a cylinder on the arc's axis.
        let [f, g] = faces_of(c, chain.arc)[..] else {
            return Ok(None);
        };
        let (top_arc, wall_arc) = if on_top(f, join) {
            (f, g)
        } else if on_top(g, join) {
            (g, f)
        } else {
            return Ok(None);
        };
        let SurfaceGeometry::Cylinder(cyl) = &c.faces[wall_arc].surface else {
            return Ok(None);
        };
        let cyl_axis = cyl.cylinder().axis();
        let w = hub - cyl_axis.location;
        let d = cyl_axis.direction.vector();
        if d.cross(up).magnitude() > ang
            || (w - d * w.dot(d)).magnitude() > eps
            || (cyl.cylinder().radius() - rc).abs() > eps
        {
            return Ok(None);
        }
        // Along the other line: the top and a wall square to it.
        let [f, g] = faces_of(c, chain.lines[1 - i])[..] else {
            return Ok(None);
        };
        let (top_line, wall_line) = if on_top(f, next) {
            (f, g)
        } else if on_top(g, next) {
            (g, f)
        } else {
            return Ok(None);
        };
        let SurfaceGeometry::Plane(_) = &c.faces[wall_line].surface else {
            return Ok(None);
        };
        if outward(c, wall_line, next).is_none_or(|n| n.dot(up).abs() > ang) {
            return Ok(None);
        }
        // The turn, the short way round, and the other line leaving the
        // arc where the held line, turned with it, would.
        let (u0, u1) = (join - hub, next - hub);
        let sweep = u0.cross(u1).dot(up).atan2(u0.dot(u1));
        let span = c.edges[&chain.arc].range;
        if ((span.1 - span.0).abs() - sweep.abs()).abs() > ang {
            return Ok(None);
        }
        let toward = if hold.open == Some(1) {
            hold.along
        } else {
            -hold.along
        };
        let len = next.distance(far);
        if len <= eps {
            return Ok(None);
        }
        let dir = (far - next) / len;
        if turned_vector(toward, up, sweep).cross(dir).magnitude() > ang
            || turned_vector(toward, up, sweep).dot(dir) <= 0.0
            || turned(join, hub, up, sweep).distance(next) > eps * 10.0
        {
            return Ok(None);
        }
        // The other line's end face, square to it.
        let ours: Vec<usize> = hold.chain.iter().flat_map(|e| faces_of(c, *e)).collect();
        let [end] = others_at(c, chain.outer[1 - i], &ours)[..] else {
            return Ok(None);
        };
        let SurfaceGeometry::Plane(_) = &c.faces[end].surface else {
            return Ok(None);
        };
        let Some(end_normal) = outward(c, end, far) else {
            return Ok(None);
        };
        if end_normal.dot(dir) < 1.0 - ang {
            return Ok(None);
        }
        let tail = Self {
            hub,
            up,
            sweep,
            dir,
            len,
            over_arc: [wall_arc, top_arc],
            over_line: [wall_line, top_line],
            end,
            end_normal,
        };
        // The band's section at the join, which sweeps a ring torus.
        let Some((ball, join_at)) = tail.join_ball(hold) else {
            return Ok(None);
        };
        if join_at.distance(join) > eps * 10.0 {
            return Ok(None);
        }
        let q = ball.centre - hub;
        let rho = (q - up * q.dot(up)).magnitude();
        if rho <= hold.radius * (1.0 + 1e-6) {
            return Ok(None);
        }
        // Nothing of the solid but the band's own faces within its reach,
        // and no edge of theirs but the chain's and those between them.
        let section = |at: Point, centre: Point, on_b: Point, on_a: Point| -> Vec<Point> {
            let (u, w) = (on_b - centre, on_a - centre);
            let mut points = vec![at, on_b, on_a];
            points.extend((1..8).map(|k| {
                let s = f64::from(k) / 8.0;
                let v = u * (1.0 - s) + w * s;
                centre + v * (hold.radius / v.magnitude())
            }));
            points
        };
        let mut rows: Vec<Vec<Point>> = Vec::new();
        for k in 0..=ROUND {
            #[expect(clippy::cast_precision_loss, reason = "a few dozen stations")]
            let t = sweep * k as f64 / ROUND as f64;
            let at = |p: Point| turned(p, hub, up, t);
            rows.push(section(
                at(join),
                at(ball.centre),
                at(ball.on_b),
                at(ball.on_a),
            ));
        }
        let end_of = |p: Point| turned(p, hub, up, sweep);
        for k in 1..=ALONG {
            #[expect(clippy::cast_precision_loss, reason = "a few stations")]
            let s = len * k as f64 / ALONG as f64;
            let at = |p: Point| end_of(p) + dir * s;
            rows.push(section(
                at(join),
                at(ball.centre),
                at(ball.on_b),
                at(ball.on_a),
            ));
        }
        // Each box spans two neighbouring stations, grown by how far a
        // chord round the arc falls short of it.
        #[expect(clippy::cast_precision_loss, reason = "a few dozen stations")]
        let step = sweep.abs() / ROUND as f64;
        let reach = rc + 2.0 * hold.radius;
        let margin = reach * (1.0 - (0.5 * step).cos()) + hold.radius * 1e-3 + eps * 10.0;
        let boxes: Vec<Aabb> = rows
            .windows(2)
            .map(|w| Aabb::of_points(&[w[0].clone(), w[1].clone()].concat()).expanded(margin))
            .collect();
        let mut allowed = [
            hold.a_faces.clone(),
            hold.b_faces.clone(),
            hold.ends.iter().flatten().copied().collect(),
            hold.also_faces.clone(),
            vec![end],
        ]
        .concat();
        allowed.sort_unstable();
        allowed.dedup();
        let near = |b: &Aabb| boxes.iter().any(|x| x.intersects(b));
        for (fi, face) in c.faces.iter().enumerate() {
            if allowed.contains(&fi) {
                continue;
            }
            if near(&ogeom_algo::shape_bounds(model, &face.shape, tol)?) {
                return Ok(None);
            }
        }
        for &fi in &allowed {
            for (e, _) in c.faces[fi].loops.iter().flatten() {
                let between = faces_of(c, *e);
                if hold.chain.contains(e)
                    || between == [fi]
                    || (between.len() == 2 && between.iter().all(|f| allowed.contains(f)))
                {
                    continue;
                }
                if near(&ogeom_algo::shape_bounds(model, &c.edges[e].shape, tol)?) {
                    return Ok(None);
                }
            }
        }
        Ok(Some(tail))
    }

    /// The band's ball at the held line's open end, and its point on the
    /// edge there.
    fn join_ball(&self, hold: &Hold) -> Option<(super::Ball, Point)> {
        let x = if hold.open == Some(0) {
            hold.real.0
        } else {
            hold.real.1
        };
        let (ball, _) = hold.ball(x, Some(Seat::Face))?;
        Some((ball, hold.on_edge(x)))
    }

    /// The tool past the held line's `open` end: the faces over the arc,
    /// along the other line and on its end face, added to `faces` over
    /// `points` and `curves`; the indices of the round's faces among them.
    /// `None` where a face's point does not lie on its surface.
    #[allow(clippy::too_many_lines, reason = "one closed tool, its faces in turn")]
    pub(super) fn extend(
        &self,
        hold: &Hold,
        open: Open,
        points: &mut Vec<Point>,
        curves: &mut Vec<SheetCurve>,
        faces: &mut Vec<ToolFace>,
        tol: Tolerances,
    ) -> OgeomResult<Option<Vec<usize>>> {
        let r = hold.radius;
        let c = &hold.curved;
        let (hub, up, sweep) = (self.hub, self.up, self.sweep);
        let Some((ball, _)) = self.join_ball(hold) else {
            return Ok(None);
        };
        let (e0, b0, a0) = (points[open.edge], points[open.b], points[open.a]);
        let turn = |p: Point| turned(p, hub, up, sweep);
        let shift = self.dir * self.len;
        let mut add = |p: Point| {
            points.push(p);
            points.len() - 1
        };
        let (e1, b1, a1) = (add(turn(e0)), add(turn(b0)), add(turn(a0)));
        let (e2, b2, a2) = (
            add(turn(e0) + shift),
            add(turn(b0) + shift),
            add(turn(a0) + shift),
        );
        let p = |k: usize, points: &[Point]| points[k];
        let mut push = |ends: (usize, usize), (curve, range): (Curve, (f64, f64))| {
            curves.push(SheetCurve { ends, curve, range });
            curves.len() - 1
        };
        // About the axis from a point at the join through the sweep.
        let about = |from: Point| -> OgeomResult<(Curve, (f64, f64))> {
            let centre = hub + up * (from - hub).dot(up);
            let v = from - centre;
            arc(
                centre,
                up * sweep.signum(),
                v,
                v.magnitude(),
                sweep.abs(),
                tol,
            )
        };
        let edge_arc = push((open.edge, e1), about(e0)?);
        let b_arc = push((open.b, b1), about(b0)?);
        let a_arc = push((open.a, a1), about(a0)?);
        let pts = points.clone();
        let b_seg1 = push((e1, b1), segment(p(e1, &pts), p(b1, &pts), tol)?);
        let a_seg1 = push((e1, a1), segment(p(e1, &pts), p(a1, &pts), tol)?);
        // The band's section turned to the far join, and moved on to the
        // end face.
        let section_at = |centre: Point, on_b: Point, on_a: Point| {
            let (u, w) = (on_b - centre, on_a - centre);
            let sweep = (u.dot(w) / (r * r)).clamp(-1.0, 1.0).acos();
            arc(centre, u.cross(w), u, r, sweep, tol)
        };
        let c1 = turn(ball.centre);
        let section1 = push((b1, a1), section_at(c1, p(b1, &pts), p(a1, &pts))?);
        let edge_line = push((e1, e2), segment(p(e1, &pts), p(e2, &pts), tol)?);
        let b_line = push((b1, b2), segment(p(b1, &pts), p(b2, &pts), tol)?);
        let a_line = push((a1, a2), segment(p(a1, &pts), p(a2, &pts), tol)?);
        let b_seg2 = push((e2, b2), segment(p(e2, &pts), p(b2, &pts), tol)?);
        let a_seg2 = push((e2, a2), segment(p(e2, &pts), p(a2, &pts), tol)?);
        let section2 = push((b2, a2), section_at(c1 + shift, p(b2, &pts), p(a2, &pts))?);
        let half = |q: Point| turned(q, hub, up, 0.5 * sweep);
        let flat = |fi: usize, at: Point| -> OgeomResult<Option<ToolFace>> {
            let Some(out) = outward(c, fi, at) else {
                return Ok(None);
            };
            Ok(Some(ToolFace {
                surface: c.faces[fi].surface.clone(),
                curves: Vec::new(),
                at,
                out,
            }))
        };
        let mut placed = Vec::new();
        // Over the arc, `b`'s side then `a`'s.
        for (k, (contact, contact_arc, seg0, seg1)) in [
            (b0, b_arc, open.b_seg, b_seg1),
            (a0, a_arc, open.a_seg, a_seg1),
        ]
        .into_iter()
        .enumerate()
        {
            let at = half(e0 + (contact - e0) * 0.5);
            let Some(mut face) = flat(self.over_arc[k], at)? else {
                return Ok(None);
            };
            face.curves = vec![edge_arc, seg1, contact_arc, seg0];
            placed.push(face);
        }
        // Along the other line.
        for (k, (contact, line, seg1, seg2)) in
            [(b0, b_line, b_seg1, b_seg2), (a0, a_line, a_seg1, a_seg2)]
                .into_iter()
                .enumerate()
        {
            let at = turn(e0 + (contact - e0) * 0.5) + shift * 0.5;
            let Some(mut face) = flat(self.over_line[k], at)? else {
                return Ok(None);
            };
            face.curves = vec![edge_line, seg2, line, seg1];
            placed.push(face);
        }
        // The end face.
        let pe = turn(e0) + shift;
        placed.push(ToolFace {
            surface: c.faces[self.end].surface.clone(),
            curves: vec![b_seg2, section2, a_seg2],
            at: pe + (turn(b0) + shift - pe) * 0.2 + (turn(a0) + shift - pe) * 0.2,
            out: self.end_normal,
        });
        // The torus over the arc, and the cylinder along the other line.
        let mid_of = |centre: Point, on_b: Point, on_a: Point| {
            let v = (on_b - centre) + (on_a - centre);
            centre + v * (r / v.magnitude())
        };
        let hub_c = hub + up * (ball.centre - hub).dot(up);
        let x = ball.centre - hub_c;
        let torus = Torus::new(
            Frame::new(
                hub_c,
                Direction::new(up, tol)?,
                Direction::new(x, tol)?,
                tol,
            )?,
            x.magnitude(),
            r,
            tol,
        )?;
        let on_torus = half(mid_of(ball.centre, ball.on_b, ball.on_a));
        let round_from = faces.len() + placed.len();
        placed.push(ToolFace {
            surface: TorusSurface::new(torus).into(),
            curves: vec![open.section, b_arc, section1, a_arc],
            at: on_torus,
            out: (half(ball.centre) - on_torus) / r,
        });
        let side = self.dir.cross(up);
        let band = CylinderSurface::new(
            Cylinder::new(
                Frame::new(
                    c1,
                    Direction::new(self.dir, tol)?,
                    Direction::new(side, tol)?,
                    tol,
                )?,
                r,
                tol,
            )?,
            (-4.0 * r, self.len + 4.0 * r),
        )?;
        let on_band = mid_of(c1, turn(ball.on_b), turn(ball.on_a)) + shift * 0.5;
        placed.push(ToolFace {
            surface: band.into(),
            curves: vec![section1, b_line, section2, a_line],
            at: on_band,
            out: (c1 + shift * 0.5 - on_band) / r,
        });
        // Each face's point lies on its surface.
        let reach = tol.confusion() * 10.0;
        for face in &placed {
            let foot = ogeom_geom::project::project_on_surface(&face.surface, face.at, 16, tol)?;
            let (u, v) = foot.parameters;
            if face.surface.point_at(u, v, tol)?.distance(face.at) > reach {
                return Ok(None);
            }
        }
        faces.extend(placed);
        Ok(Some(vec![round_from, round_from + 1]))
    }
}
