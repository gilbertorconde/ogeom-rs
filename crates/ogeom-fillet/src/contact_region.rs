//! Whether a ball's line of contact lies on the faces it rests on, read
//! exactly: a segment or an arc of a circle on a plane, or an arc of a
//! circle about a cylinder's axis on that cylinder, against the region
//! the faces cover together.
//!
//! The region's boundary is every edge of one of the faces not between
//! two of them. Each is carried onto the surface's own chart: a plane's
//! two coordinates, or a cylinder's arc length about its axis and height
//! along it. On a plane a line, a circle or an ellipse lying on it is a
//! segment or an ellipse there; on a cylinder a line along its axis is a
//! line of one arc length and a circle about its axis one of one height.
//! An edge standing off the surface within its tolerance is read where it
//! falls on the surface, and one further off is not read; every meeting is
//! read within the edges' and faces' tolerances.
//!
//! The path lies in the region, closed, when no stretch of it stands
//! outside. It is cut wherever an edge of the boundary crosses it or an
//! edge's end comes within those tolerances of it, and the middle of each
//! stretch between cuts is read by the parity of a ray's crossings of the
//! boundary. Inside, the stretch lies in the region; within the tolerances
//! of an edge, it lies on the outline only where it runs along that edge
//! end to end (a segment along a segment, an arc along a circle about its
//! centre), and is refused otherwise.
//! Every meeting is solved in closed form: a line against a line or an
//! ellipse, a circle against a circle. A ray through a vertex or grazing an
//! edge is cast again another way; a pair with no closed form (a circle
//! against an ellipse that is not one) is not read.

use core::f64::consts::{PI, TAU};
use ogeom_core::{OgeomResult, Tolerances};
use ogeom_geom::{Curve, Curve3d as _, SurfaceGeometry};
use ogeom_math::{Point, Vector};
use ogeom_topo::{Filter, Model, Shape, ShapeType};

/// A line of contact, on the faces' surface.
#[derive(Clone, Copy, Debug)]
pub(crate) enum Path {
    /// From the first point to the second.
    Segment(Point, Point),
    /// From `centre + from` turning `sweep` (under a whole turn) about the
    /// unit `axis`, right-handed, at the radius `from`'s length, `from`
    /// square to `axis`.
    Arc {
        centre: Point,
        from: Vector,
        axis: Vector,
        sweep: f64,
    },
}

/// What the region makes of a path.
#[derive(Debug, PartialEq, Eq)]
pub(crate) enum Reading {
    /// It lies in the region, its boundary included.
    Lies,
    /// A stretch of it stands outside the region.
    Leaves,
    /// The region is not read: why.
    Unread(String),
}

/// Whether `path` lies in the region `faces` of `solid` cover together.
/// The faces are planes on one plane facing one way, or one cylinder.
///
/// # Errors
///
/// As reading the faces and their edges.
pub(crate) fn lies_in(
    model: &Model,
    solid: &Shape,
    faces: &[Shape],
    path: Path,
    tol: Tolerances,
) -> OgeomResult<Reading> {
    if faces.is_empty() {
        return Ok(Reading::Leaves);
    }
    Ok(match charted(model, solid, faces, path, tol)? {
        Ok(read_as) => read_owned(
            &read_as.path,
            &read_as.boundary,
            &read_as.owns,
            read_as.slack,
            read_as.rays,
        ),
        Err(why) => Reading::Unread(why),
    })
}

/// Whether no stretch of `path` stands in the region `faces` (at least
/// one) of `solid` cover together, read as [`lies_in`] reads it: every
/// stretch between its meetings with the outline is out, read so.
/// `None` where the region is not read or the path holds no stretch.
///
/// # Errors
///
/// As reading the faces and their edges.
pub(crate) fn stands_outside(
    model: &Model,
    solid: &Shape,
    faces: &[Shape],
    path: Path,
    tol: Tolerances,
) -> OgeomResult<Option<bool>> {
    let Ok(read_as) = charted(model, solid, faces, path, tol)? else {
        return Ok(None);
    };
    Ok(stretches(
        &read_as.path,
        &read_as.boundary,
        &read_as.owns,
        read_as.slack,
        read_as.rays,
    )
    .ok()
    .filter(|found| !found.is_empty())
    .map(|found| found.iter().all(|s| *s == Some(false))))
}

/// A path and the outline of the region it is read against, on their
/// chart, with the slack meetings are read within, each piece's own (its
/// edge's tolerance and the faces'), within which a path runs along it,
/// and the rays cast.
struct Charted {
    path: Piece,
    boundary: Vec<Piece>,
    owns: Vec<f64>,
    slack: f64,
    rays: &'static [f64],
}

/// `path` and the outline of the region `faces` (at least one) cover, on
/// their surface's chart; `Err` where they are not read.
fn charted(
    model: &Model,
    solid: &Shape,
    faces: &[Shape],
    path: Path,
    tol: Tolerances,
) -> OgeomResult<Result<Charted, String>> {
    let Some(first) = faces.first() else {
        return Ok(Err("no face".into()));
    };
    let Some(mut chart) = Chart::of(model, first, tol)? else {
        return Ok(Err("a face neither a plane nor a cylinder".into()));
    };
    let mut slack = tol.confusion();
    for face in faces {
        let Some(other) = Chart::of(model, face, tol)? else {
            return Ok(Err("a face neither a plane nor a cylinder".into()));
        };
        if !chart.same_as(&other, tol)
            || (faces.len() > 1 && matches!(chart, Chart::Cylinder { .. }))
        {
            return Ok(Err(
                "faces on more than one surface, or facing two ways".into()
            ));
        }
        if let Some(data) = model.node(face).and_then(|n| n.data().as_face()) {
            slack = slack.max(tol.confusion() + data.tolerance.get());
        }
    }
    let path = match chart.path(path, tol) {
        Ok(path) => path,
        Err(why) => return Ok(Err(why)),
    };
    let (boundary, mut owns) = match boundary(model, solid, faces, &chart, slack, tol)? {
        Ok((boundary, owns, edge_slack)) => {
            slack = slack.max(edge_slack);
            (boundary, owns)
        }
        Err(why) => return Ok(Err(why)),
    };
    // On a cylinder the chart reads arc length: two points `slack` apart,
    // each within it of the surface, stand at most `2 r asin(slack /
    // (2 (r - slack)))` apart on the chart, so every slack is stretched by
    // that over `slack`.
    if let Chart::Cylinder { radius, .. } = chart {
        if slack >= 0.5 * radius {
            return Ok(Err("a cylinder too narrow for its tolerances".into()));
        }
        let stretch = 2.0 * radius * (slack / (2.0 * (radius - slack))).asin() / slack;
        slack *= stretch;
        owns.iter_mut().for_each(|own| *own *= stretch);
    }
    let rays: &'static [f64] = match chart {
        Chart::Plane { .. } => &[0.3, 1.2, 2.1, 2.9, 3.8, 4.6, 5.5],
        Chart::Cylinder { .. } => &[0.5 * PI, 1.5 * PI],
    };
    Ok(Ok(Charted {
        path,
        boundary,
        owns,
        slack,
        rays,
    }))
}

/// What the region bounded by `boundary` on a chart makes of `path`, rays
/// cast at the angles `rays`: it lies there where every stretch is in,
/// leaves where one is out, and is not read where one is neither.
#[cfg(test)]
fn read(path: &Piece, boundary: &[Piece], slack: f64, rays: &[f64]) -> Reading {
    read_owned(path, boundary, &vec![slack; boundary.len()], slack, rays)
}

/// [`read`], each piece of `boundary` run along within its own slack in
/// `owns`.
fn read_owned(path: &Piece, boundary: &[Piece], owns: &[f64], slack: f64, rays: &[f64]) -> Reading {
    match stretches(path, boundary, owns, slack, rays) {
        Ok(found) if found.contains(&Some(false)) => Reading::Leaves,
        Ok(found) if found.contains(&None) => Reading::Unread(
            "a stretch on the outline that does not run along one edge, or every ray from it \
             grazing"
                .into(),
        ),
        Ok(_) => Reading::Lies,
        Err(why) => Reading::Unread(why),
    }
}

/// Each stretch of `path` between its meetings with `boundary`: in the
/// region, out of it, or neither read (on the outline without running
/// along an edge within that edge's own slack in `owns`, or every ray
/// grazing).
fn stretches(
    path: &Piece,
    boundary: &[Piece],
    owns: &[f64],
    slack: f64,
    rays: &[f64],
) -> Result<Vec<Option<bool>>, String> {
    let mut cuts = vec![0.0, 1.0];
    for piece in boundary {
        cuts.extend(
            meetings(path, piece, slack)?
                .into_iter()
                .filter(|f| (0.0..=1.0).contains(f)),
        );
    }
    cuts.sort_by(f64::total_cmp);
    let mut found = Vec::new();
    for pair in cuts.windows(2) {
        let (lo, hi) = (pair[0], pair[1]);
        if hi <= lo {
            continue;
        }
        // The stretch's middle, or another point of it where every ray
        // from the middle passes through a vertex or grazes an edge.
        let mut inside = None;
        'points: for within in [0.5, 0.3, 0.7] {
            let at = path.at(lo + (hi - lo) * within);
            for &angle in rays {
                match parity(boundary, at, (angle.cos(), angle.sin()), slack) {
                    Ray::Odd => {
                        inside = Some(true);
                        break 'points;
                    }
                    Ray::Even => {
                        inside = Some(false);
                        break 'points;
                    }
                    // A point within the slack of an edge says nothing of
                    // the rest of its stretch: the stretch is on the
                    // outline only where it runs along that edge, end to
                    // end.
                    Ray::OnBoundary(i) => {
                        inside = runs_along(path, (lo, hi), &boundary[i], owns[i]).then_some(true);
                        break 'points;
                    }
                    Ray::Grazes => {}
                }
            }
        }
        found.push(inside);
    }
    Ok(found)
}

/// Whether the stretch `lo` to `hi` of `path` stands within `slack` of
/// `piece` all along: a segment against a segment, whose distance is
/// convex along it and so greatest at an end; an arc against a segment,
/// whose offsets across and along the segment's line are each a sinusoid
/// in the arc's angle, bounded at its ends and turning points; a segment
/// against a circle, whose distance from the centre is convex along the
/// segment; an arc against a circle about the same centre, whose distance
/// is the radii's difference. Against a circle the stretch's ends and
/// middle are also held in the circle's span. Any other pair is not
/// bounded here and does not run along.
fn runs_along(path: &Piece, (lo, hi): (f64, f64), piece: &Piece, slack: f64) -> bool {
    let ends = [path.at(lo), path.at(hi)];
    let in_circle_span = |c2: P2, a2: P2, b2: P2, t0: f64, span: f64| {
        [path.at(0.5 * (lo + hi)), ends[0], ends[1]]
            .iter()
            .all(|x| {
                let w = sub(*x, c2);
                let det = cross(a2, b2);
                let angle = (cross(a2, w) / det).atan2(cross(w, b2) / det);
                in_span(angle, t0, span, slack / norm(a2))
            })
    };
    match (*path, *piece) {
        (Piece::Segment(..), Piece::Segment(r, s)) => {
            ends.iter().all(|x| segment_distance(*x, r, s) <= slack)
        }
        (Piece::Conic { c, a, b, t0, span }, Piece::Segment(r, s)) => {
            let length = norm(sub(s, r));
            if length <= 0.0 {
                return false;
            }
            let u = scale(sub(s, r), 1.0 / length);
            let across = (-u.1, u.0);
            let (from, to) = (t0 + span * lo, t0 + span * hi);
            let (low, high) = sinusoid_range(
                dot(sub(c, r), across),
                (dot(a, across), dot(b, across)),
                (from, to),
            );
            let (first, last) =
                sinusoid_range(dot(sub(c, r), u), (dot(a, u), dot(b, u)), (from, to));
            low >= -slack && high <= slack && first >= 0.0 && last <= length
        }
        (
            Piece::Segment(..),
            Piece::Conic {
                c: c2,
                a: a2,
                b: b2,
                t0,
                span,
            },
        ) => {
            let radius = norm(a2);
            is_circle(a2, b2)
                && ends.iter().all(|x| norm(sub(*x, c2)) <= radius + slack)
                && segment_distance(c2, ends[0], ends[1]) >= radius - slack
                && in_circle_span(c2, a2, b2, t0, span)
        }
        (
            Piece::Conic { c, a, .. },
            Piece::Conic {
                c: c2,
                a: a2,
                b: b2,
                t0,
                span,
            },
        ) => {
            is_circle(a2, b2)
                && norm(sub(c2, c)) <= slack
                && (norm(a) - norm(a2)).abs() + norm(sub(c2, c)) <= slack
                && in_circle_span(c2, a2, b2, t0, span)
        }
    }
}

/// The least and greatest of `k + kc cos t + ks sin t` for `t` from
/// `from` to `to`: at an end, or where it turns, every half turn from
/// the angle of `(kc, ks)`.
fn sinusoid_range(k: f64, (kc, ks): P2, (from, to): P2) -> P2 {
    let value = |t: f64| k + kc * t.cos() + ks * t.sin();
    let (mut low, mut high) = (value(from).min(value(to)), value(from).max(value(to)));
    let turn = ks.atan2(kc);
    let mut t = turn + PI * ((from - turn) / PI).ceil();
    while t <= to {
        low = low.min(value(t));
        high = high.max(value(t));
        t += PI;
    }
    (low, high)
}

/// Whether the conic `c + cos t a + sin t b` is a circle.
fn is_circle(a: P2, b: P2) -> bool {
    (norm(a) - norm(b)).abs() <= 1e-12 * norm(a) && dot(a, b).abs() <= 1e-12 * dot(a, a)
}

/// A surface's chart: a plane's two coordinates, or a cylinder's arc
/// length about its axis (from `x` toward `y`) and height along it.
#[derive(Clone, Copy, Debug)]
enum Chart {
    Plane {
        origin: Point,
        e1: Vector,
        e2: Vector,
        normal: Vector,
    },
    Cylinder {
        origin: Point,
        axis: Vector,
        x: Vector,
        y: Vector,
        radius: f64,
        /// The angle the chart's window centres on, the path's middle;
        /// the window runs half a turn either side.
        middle: f64,
    },
}

/// A point of a chart.
type P2 = (f64, f64);

fn sub(a: P2, b: P2) -> P2 {
    (a.0 - b.0, a.1 - b.1)
}

fn add(a: P2, b: P2) -> P2 {
    (a.0 + b.0, a.1 + b.1)
}

fn scale(a: P2, k: f64) -> P2 {
    (a.0 * k, a.1 * k)
}

fn dot(a: P2, b: P2) -> f64 {
    a.0 * b.0 + a.1 * b.1
}

fn cross(a: P2, b: P2) -> f64 {
    a.0 * b.1 - a.1 * b.0
}

fn norm(a: P2) -> f64 {
    a.0.hypot(a.1)
}

/// A curve on a chart: a segment, or the arc `c + cos t a + sin t b` for
/// `t` from `t0` through `span` (positive) more.
#[derive(Clone, Copy, Debug)]
enum Piece {
    Segment(P2, P2),
    Conic {
        c: P2,
        a: P2,
        b: P2,
        t0: f64,
        span: f64,
    },
}

impl Piece {
    fn at(&self, fraction: f64) -> P2 {
        match *self {
            Self::Segment(p, q) => add(p, scale(sub(q, p), fraction)),
            Self::Conic { c, a, b, t0, span } => {
                let t = t0 + span * fraction;
                add(c, add(scale(a, t.cos()), scale(b, t.sin())))
            }
        }
    }
}

impl Chart {
    /// The chart of `face`'s surface, placed; `None` off a plane or a
    /// cylinder.
    fn of(model: &Model, face: &Shape, tol: Tolerances) -> OgeomResult<Option<Self>> {
        use ogeom_geom::Transformable as _;
        let Some(data) = model.node(face).and_then(|n| n.data().as_face()) else {
            return Ok(None);
        };
        let Some(surface) = model.geometry().surface(data.surface).cloned() else {
            return Ok(None);
        };
        match surface {
            SurfaceGeometry::Plane(_) => {
                let (origin, normal) = ogeom_algo::face_normal(model, face, tol)?;
                let along = ogeom_math::Direction::new(normal, tol)?;
                let e1 = along.any_perpendicular().vector();
                let e2 = normal.cross(e1);
                Ok(Some(Self::Plane {
                    origin,
                    e1,
                    e2,
                    normal,
                }))
            }
            SurfaceGeometry::Cylinder(_) => {
                let SurfaceGeometry::Cylinder(placed) =
                    surface.transformed(&face.transform(model.datums())?, tol)?
                else {
                    return Ok(None);
                };
                let cylinder = placed.cylinder();
                let axis = cylinder.axis();
                let x = axis.direction.any_perpendicular().vector();
                let along = axis.direction.vector();
                Ok(Some(Self::Cylinder {
                    origin: axis.location,
                    axis: along,
                    x,
                    y: along.cross(x),
                    radius: cylinder.radius(),
                    middle: 0.0,
                }))
            }
            _ => Ok(None),
        }
    }

    /// Whether `other` is this chart's surface, facing the same way.
    fn same_as(&self, other: &Self, tol: Tolerances) -> bool {
        match (*self, *other) {
            (
                Self::Plane { origin, normal, .. },
                Self::Plane {
                    origin: o2,
                    normal: n2,
                    ..
                },
            ) => {
                normal.dot(n2) > 0.0
                    && normal.cross(n2).magnitude() <= tol.angular()
                    && (o2 - origin).dot(normal).abs() <= tol.confusion()
            }
            (
                Self::Cylinder {
                    origin,
                    axis,
                    radius,
                    ..
                },
                Self::Cylinder {
                    origin: o2,
                    axis: a2,
                    radius: r2,
                    ..
                },
            ) => {
                axis.cross(a2).magnitude() <= tol.angular()
                    && (o2 - origin).cross(axis).magnitude() <= tol.confusion()
                    && (radius - r2).abs() <= tol.confusion()
            }
            _ => false,
        }
    }

    /// A point on the surface, on the chart.
    fn point(&self, p: Point) -> P2 {
        match *self {
            Self::Plane { origin, e1, e2, .. } => {
                let d = p - origin;
                (d.dot(e1), d.dot(e2))
            }
            Self::Cylinder {
                origin,
                axis,
                x,
                y,
                radius,
                middle,
            } => {
                let d = p - origin;
                (
                    radius * self.unwrap(d.dot(y).atan2(d.dot(x)), middle),
                    d.dot(axis),
                )
            }
        }
    }

    /// An angle into the window half a turn either side of `middle`.
    fn unwrap(&self, angle: f64, middle: f64) -> f64 {
        middle + (angle - middle + PI).rem_euclid(TAU) - PI
    }

    /// The path on the chart, which sets a cylinder's window about the
    /// path's middle; `Err` where the path does not lie on the surface as
    /// a segment or an arc the chart reads.
    fn path(&mut self, path: Path, tol: Tolerances) -> Result<Piece, String> {
        let off = |p: Point| match *self {
            Self::Plane { origin, normal, .. } => (p - origin).dot(normal).abs(),
            Self::Cylinder {
                origin,
                axis,
                radius,
                ..
            } => ((p - origin).cross(axis).magnitude() - radius).abs(),
        };
        let unread = || String::from("a line of contact off its faces' surface");
        match (path, *self) {
            (Path::Segment(a, b), Self::Plane { .. }) => {
                if off(a) > tol.confusion() || off(b) > tol.confusion() {
                    return Err(unread());
                }
                Ok(Piece::Segment(self.point(a), self.point(b)))
            }
            (
                Path::Arc {
                    centre,
                    from,
                    axis,
                    sweep,
                },
                Self::Plane { normal, .. },
            ) => {
                if axis.cross(normal).magnitude() > tol.angular()
                    || off(centre) > tol.confusion()
                    || from.dot(axis).abs() > tol.confusion()
                    || !(0.0..TAU).contains(&sweep.abs())
                {
                    return Err(unread());
                }
                let (axis, sweep) = if sweep < 0.0 {
                    (-axis, -sweep)
                } else {
                    (axis, sweep)
                };
                let c = self.point(centre);
                let a = sub(self.point(centre + from), c);
                let b = sub(self.point(centre + axis.cross(from)), c);
                Ok(Piece::Conic {
                    c,
                    a,
                    b,
                    t0: 0.0,
                    span: sweep,
                })
            }
            (
                Path::Arc {
                    centre,
                    from,
                    axis,
                    sweep,
                },
                Self::Cylinder {
                    origin,
                    axis: along,
                    x,
                    y,
                    radius,
                    ..
                },
            ) => {
                if axis.cross(along).magnitude() > tol.angular()
                    || from.dot(axis).abs() > tol.confusion()
                    || (centre - origin).cross(along).magnitude() > tol.confusion()
                    || (from.magnitude() - radius).abs() > tol.confusion()
                    || !(0.0..TAU).contains(&sweep.abs())
                {
                    return Err(unread());
                }
                let turn = if axis.dot(along) > 0.0 { sweep } else { -sweep };
                let start = from.dot(y).atan2(from.dot(x));
                let middle = start + 0.5 * turn;
                if let Self::Cylinder { middle: m, .. } = self {
                    *m = middle;
                }
                let h = (centre - origin).dot(along);
                Ok(Piece::Segment(
                    (radius * (middle - 0.5 * turn), h),
                    (radius * (middle + 0.5 * turn), h),
                ))
            }
            (Path::Segment(..), Self::Cylinder { .. }) => Err(unread()),
        }
    }
}

/// The region's boundary on the chart, and the slack its edges' own
/// tolerances ask; `Err` where an edge is not read.
fn boundary(
    model: &Model,
    solid: &Shape,
    faces: &[Shape],
    chart: &Chart,
    face_slack: f64,
    tol: Tolerances,
) -> OgeomResult<Result<Outline, String>> {
    let mut pieces = Vec::new();
    let mut owns = Vec::new();
    let mut slack = tol.confusion();
    let mut seen: Vec<Shape> = Vec::new();
    for face in faces {
        let edges = ogeom_topo::explore(model, face, Filter::OfType(ShapeType::Edge))?;
        for (i, edge) in edges.iter().enumerate() {
            if edges[..i].iter().any(|e| e.is_same(edge)) {
                return Ok(Err("a face closed on itself along a seam".into()));
            }
            if seen.iter().any(|e| e.is_same(edge)) {
                continue;
            }
            seen.push(edge.clone());
            let beside = ogeom_topo::ancestors_of(model, solid, edge, ShapeType::Face)?;
            if beside.len() == 2 && beside.iter().all(|f| faces.iter().any(|g| g.is_same(f))) {
                continue;
            }
            let reach = tol.confusion()
                + model
                    .node(edge)
                    .and_then(|n| n.data().as_edge())
                    .map_or(0.0, |data| data.tolerance.get());
            slack = slack.max(reach);
            // An edge's end need only stand within its vertex's tolerance
            // of the vertex, so two edges meeting there may leave a gap or
            // overrun each other by twice that: read within it, every
            // point of the gap is within the slack of an end, where a ray
            // is cast again and a path is cut.
            // A vertex far looser than its edge (a hundred times) widens
            // every reading past what the edge says; it is not read.
            for vertex in ogeom_topo::explore(model, edge, Filter::OfType(ShapeType::Vertex))? {
                if let Some(data) = model.node(&vertex).and_then(|n| n.data().as_vertex()) {
                    let loose = tol.confusion() + data.tolerance.get();
                    if loose > 100.0 * reach {
                        return Ok(Err("a vertex far looser than its edge".into()));
                    }
                    slack = slack.max(loose);
                }
            }
            let Some((placed, (lo, hi))) = ogeom_algo::placed_edge_curve(model, edge, tol)? else {
                return Ok(Err("an edge with no curve in space".into()));
            };
            let basis = match &placed {
                Curve::Trimmed(t) if !t.is_reversed() => t.basis().clone(),
                Curve::Trimmed(_) => return Ok(Err("an edge on a reversed trim".into())),
                other => other.clone(),
            };
            match on_chart(chart, &basis, (lo, hi), reach, tol)? {
                Ok(mut found) => {
                    owns.extend(core::iter::repeat_n(reach.max(face_slack), found.len()));
                    pieces.append(&mut found);
                }
                Err(why) => return Ok(Err(why)),
            }
        }
    }
    Ok(Ok((pieces, owns, slack)))
}

/// An outline on a chart: its pieces, each piece's own slack, and the
/// slack of the whole.
type Outline = (Vec<Piece>, Vec<f64>, f64);

/// An edge's curve, from `lo` to `hi`, on the chart; `Err` where it
/// stands further than `reach` (its tolerance) off the surface.
fn on_chart(
    chart: &Chart,
    curve: &Curve,
    (lo, hi): (f64, f64),
    reach: f64,
    tol: Tolerances,
) -> OgeomResult<Result<Vec<Piece>, String>> {
    let (p, q) = (curve.point_at(lo, tol)?, curve.point_at(hi, tol)?);
    let unread = |what: &str| Ok(Err(format!("an edge {what}")));
    let centre = match curve {
        Curve::Line(_) => None,
        Curve::Circle(c) => Some(c.circle().centre()),
        Curve::Ellipse(e) => Some(e.ellipse().centre()),
        _ => return unread("neither a line, a circle nor an ellipse"),
    };
    if let Chart::Plane { origin, normal, .. } = *chart {
        let off = |x: Point| (x - origin).dot(normal).abs() > reach;
        if off(p) || off(q) || centre.is_some_and(off) {
            return unread("off the plane of its face");
        }
    }
    match (*chart, centre) {
        (Chart::Plane { .. }, None) => Ok(Ok(vec![Piece::Segment(chart.point(p), chart.point(q))])),
        (Chart::Plane { normal, .. }, Some(centre)) => {
            // The conic as `centre + cos t a + sin t b`, read off the curve
            // a quarter turn apart and held to a third point.
            let (a3, b3) = (
                curve.point_at(0.0, tol)? - centre,
                curve.point_at(0.5 * PI, tol)? - centre,
            );
            let at1 = centre + a3 * 1.0f64.cos() + b3 * 1.0f64.sin();
            if at1.distance(curve.point_at(1.0, tol)?) > tol.confusion()
                || a3.cross(b3).cross(normal).magnitude()
                    > tol.angular() * a3.magnitude() * b3.magnitude()
            {
                return unread("off the plane of its face");
            }
            let c = chart.point(centre);
            Ok(Ok(vec![Piece::Conic {
                c,
                a: sub(chart.point(centre + a3), c),
                b: sub(chart.point(centre + b3), c),
                t0: lo,
                span: hi - lo,
            }]))
        }
        (
            Chart::Cylinder {
                origin,
                axis,
                radius,
                ..
            },
            None,
        ) => {
            let d = q - p;
            let off = |x: Point| ((x - origin).cross(axis).magnitude() - radius).abs();
            if d.cross(axis).magnitude() > reach || off(p) > reach || off(q) > reach {
                return unread("a line not along the cylinder's axis");
            }
            let (pp, qq) = (chart.point(p), chart.point(q));
            Ok(Ok(vec![Piece::Segment(pp, (pp.0, qq.1))]))
        }
        (
            Chart::Cylinder {
                origin,
                axis,
                x,
                y,
                radius,
                middle,
            },
            Some(centre),
        ) => {
            let Curve::Circle(circle) = curve else {
                return unread("an ellipse on a cylinder");
            };
            let circle = circle.circle();
            let normal = circle.frame().z().vector();
            if normal.cross(axis).magnitude() > tol.angular()
                || (centre - origin).cross(axis).magnitude() > reach
                || (circle.radius() - radius).abs() > reach
            {
                return unread("a circle not about the cylinder's axis");
            }
            let h = (centre - origin).dot(axis);
            let angle = |at: Point| {
                let d = at - origin;
                d.dot(y).atan2(d.dot(x))
            };
            // The arc's sense about the chart's axis, and its run.
            let span = hi - lo;
            let (start, span) = if normal.dot(axis) > 0.0 {
                (angle(p), span)
            } else {
                (angle(q), span)
            };
            let start = chart.unwrap(start, middle);
            let end = middle + PI;
            let mut found = vec![Piece::Segment(
                (radius * start, h),
                (radius * (start + span).min(end), h),
            )];
            if start + span > end {
                let rest = start + span - end;
                found.push(Piece::Segment(
                    (radius * (middle - PI), h),
                    (radius * (middle - PI + rest.min(TAU)), h),
                ));
            }
            Ok(Ok(found))
        }
    }
}

/// What a ray from a point makes of the boundary.
enum Ray {
    Odd,
    Even,
    /// The point lies within the slack of the boundary's piece of this
    /// index.
    OnBoundary(usize),
    /// The ray passes through a vertex or grazes an edge.
    Grazes,
}

/// The parity of the crossings of `boundary` by the ray from `at` along
/// the unit `dir`.
fn parity(boundary: &[Piece], at: P2, dir: P2, slack: f64) -> Ray {
    let mut crossings = 0usize;
    for (i, piece) in boundary.iter().enumerate() {
        match *piece {
            Piece::Segment(p, q) => {
                if segment_distance(at, p, q) <= slack {
                    return Ray::OnBoundary(i);
                }
                // Each end's side of the ray's line and how far along it:
                // an end within the slack of the line ahead is a vertex on
                // the ray or an edge along it, read again another way;
                // ends on one side are no crossing, however nearly the
                // edge runs along the ray.
                let (wp, wq) = (sub(p, at), sub(q, at));
                let (hp, hq) = (cross(dir, wp), cross(dir, wq));
                let ahead = |w: P2| dot(dir, w) > 0.0;
                if (hp.abs() <= slack && ahead(wp)) || (hq.abs() <= slack && ahead(wq)) {
                    return Ray::Grazes;
                }
                if (hp > 0.0) == (hq > 0.0) {
                    continue;
                }
                let x = add(wp, scale(sub(wq, wp), hp / (hp - hq)));
                if dot(dir, x) > 0.0 {
                    crossings += 1;
                }
            }
            Piece::Conic { c, a, b, t0, span } => {
                let Some(line) = Normal::of(c, a, b, at, dir, slack) else {
                    return Ray::Grazes;
                };
                if line.distance_from_conic(0.0) <= line.within
                    && line.in_span(0.0, t0, span, line.within)
                {
                    return Ray::OnBoundary(i);
                }
                // A point within the slack of an end of the arc is on the
                // outline there; an end within the slack of the ray's line
                // ahead is a vertex on the ray, read again another way, as
                // a segment's end is.
                if span < TAU {
                    for t in [t0, t0 + span] {
                        let w = sub(add(c, add(scale(a, t.cos()), scale(b, t.sin()))), at);
                        if norm(w) <= slack {
                            return Ray::OnBoundary(i);
                        }
                        if cross(dir, w).abs() <= slack && dot(dir, w) > 0.0 {
                            return Ray::Grazes;
                        }
                    }
                }
                match line.roots() {
                    Roots::None => {}
                    // The line runs within the slack of the conic from
                    // `t - half` to `t + half`, crossing it anywhere there
                    // or nowhere: where any of that stretch ahead is in the
                    // span, the ray is read again another way.
                    Roots::Grazing(t, half) => {
                        if t + half > 0.0 {
                            let middle = line.angle(t);
                            let spread = [t - half, t + half]
                                .iter()
                                .map(|u| turned(line.angle(*u), middle).abs())
                                .fold(0.0, f64::max);
                            if in_span(middle, t0, span, spread + line.sigma) {
                                return Ray::Grazes;
                            }
                        }
                    }
                    Roots::Two(r1, r2) => {
                        for t in [r1, r2] {
                            if t <= 0.0 {
                                continue;
                            }
                            let angle = line.angle(t);
                            if near_span_end(angle, t0, span, line.sigma) {
                                return Ray::Grazes;
                            }
                            if in_span(angle, t0, span, 0.0) {
                                crossings += 1;
                            }
                        }
                    }
                }
            }
        }
    }
    if crossings % 2 == 1 {
        Ray::Odd
    } else {
        Ray::Even
    }
}

/// The distance from `x` to the segment from `p` to `q`.
fn segment_distance(x: P2, p: P2, q: P2) -> f64 {
    let e = sub(q, p);
    let ll = dot(e, e);
    let s = if ll > 0.0 {
        (dot(sub(x, p), e) / ll).clamp(0.0, 1.0)
    } else {
        0.0
    };
    norm(sub(x, add(p, scale(e, s))))
}

/// Whether the angle `t` falls in the span from `t0` through `span`, a
/// margin `eps` wider at each end.
fn in_span(t: f64, t0: f64, span: f64, eps: f64) -> bool {
    // An arc short of a whole turn by under `eps` is read as the whole
    // turn: the outline closes within the slack, so the gap is within it.
    if span >= TAU - eps {
        return true;
    }
    let s = (t - t0).rem_euclid(TAU);
    s <= span + eps || s >= TAU - eps
}

/// The angle from `from` to `to`, in `[-pi, pi)`.
fn turned(to: f64, from: f64) -> f64 {
    (to - from + PI).rem_euclid(TAU) - PI
}

/// Whether the angle `t` stands within `eps` of either end of the span.
fn near_span_end(t: f64, t0: f64, span: f64, eps: f64) -> bool {
    if span >= TAU - eps {
        return false;
    }
    let s = (t - t0).rem_euclid(TAU);
    s.min(TAU - s) <= eps || (s - span).abs() <= eps
}

/// The line `at + t dir` read in the conic's own frame, where the conic is
/// the unit circle: there `alpha + t alpha'`, `beta + t beta'`.
struct Normal {
    alpha: f64,
    beta: f64,
    alpha1: f64,
    beta1: f64,
    /// The slack in the conic's frame over its shorter axis: a margin
    /// that, read as near, only casts a ray again or cuts the path once
    /// more, so its width along the longer axis refuses nothing.
    sigma: f64,
    /// The slack in the conic's frame over its longer axis: a point this
    /// near the unit circle stands within the slack of the conic.
    within: f64,
}

enum Roots {
    None,
    /// The line passes within the slack of the conic only near `t`, from
    /// `t - half` to `t + half` (the crossings, where it crosses).
    Grazing(f64, f64),
    Two(f64, f64),
}

impl Normal {
    fn of(c: P2, a: P2, b: P2, at: P2, dir: P2, slack: f64) -> Option<Self> {
        let det = cross(a, b);
        let shorter = norm(a).min(norm(b));
        if det.abs() <= 1e-12 * norm(a) * norm(b) || shorter <= slack {
            return None;
        }
        let w = sub(at, c);
        Some(Self {
            alpha: cross(w, b) / det,
            beta: cross(a, w) / det,
            alpha1: cross(dir, b) / det,
            beta1: cross(a, dir) / det,
            sigma: slack / shorter,
            within: slack / norm(a).max(norm(b)),
        })
    }

    fn angle(&self, t: f64) -> f64 {
        (self.beta + t * self.beta1).atan2(self.alpha + t * self.alpha1)
    }

    /// How far the line's point at `t` stands off the unit circle, in the
    /// conic's frame.
    fn distance_from_conic(&self, t: f64) -> f64 {
        ((self.alpha + t * self.alpha1).hypot(self.beta + t * self.beta1) - 1.0).abs()
    }

    fn in_span(&self, t: f64, t0: f64, span: f64, eps: f64) -> bool {
        in_span(self.angle(t), t0, span, eps)
    }

    /// Where the line comes within the slack of the unit circle, to cut
    /// the path at: where it is nearest the centre, and where it crosses
    /// the circle, its two crossings however near they run together.
    fn cuts(&self) -> Vec<f64> {
        let a2 = self.alpha1 * self.alpha1 + self.beta1 * self.beta1;
        if a2 <= 0.0 {
            return Vec::new();
        }
        let b2 = self.alpha * self.alpha1 + self.beta * self.beta1;
        let c2 = self.alpha * self.alpha + self.beta * self.beta - 1.0;
        let nearest = -b2 / a2;
        let reach = (c2 + 1.0 - b2 * b2 / a2).max(0.0).sqrt();
        if reach > 1.0 + self.sigma {
            return Vec::new();
        }
        let half = (b2 * b2 - a2 * c2).max(0.0).sqrt() / a2;
        vec![nearest - half, nearest, nearest + half]
    }

    /// Where the line meets the unit circle: none where it passes further
    /// than the slack outside, grazing where it passes within the slack of
    /// it, else at two points.
    fn roots(&self) -> Roots {
        let a2 = self.alpha1 * self.alpha1 + self.beta1 * self.beta1;
        let b2 = self.alpha * self.alpha1 + self.beta * self.beta1;
        let c2 = self.alpha * self.alpha + self.beta * self.beta - 1.0;
        if a2 <= 0.0 {
            return Roots::None;
        }
        let nearest = -b2 / a2;
        let reach = (c2 + 1.0 - b2 * b2 / a2).max(0.0).sqrt();
        if reach > 1.0 + self.sigma {
            return Roots::None;
        }
        let half = (b2 * b2 - a2 * c2).max(0.0).sqrt() / a2;
        if (reach - 1.0).abs() <= self.sigma {
            return Roots::Grazing(nearest, half);
        }
        Roots::Two(nearest - half, nearest + half)
    }
}

/// Where along the path, as fractions of it, the boundary `piece` comes
/// within `slack` of it: where they cross, and the ends of a stretch where
/// they run together. Any point past these is a cut too many, harmless:
/// the stretches either side are each read. `Err` where the pair has no
/// closed form.
fn meetings(path: &Piece, piece: &Piece, slack: f64) -> Result<Vec<f64>, String> {
    let mut found = Vec::new();
    match (*path, *piece) {
        (Piece::Segment(p, q), Piece::Segment(r, s)) => {
            let along = sub(q, p);
            let ll = dot(along, along);
            if ll <= 0.0 {
                return Ok(found);
            }
            // The edge's ends, and the path's ends, where each stands
            // within the slack of the other: the ends of a stretch they
            // run together.
            for x in [r, s] {
                if segment_distance(x, p, q) <= slack {
                    found.push(dot(sub(x, p), along) / ll);
                }
            }
            for (x, f) in [(p, 0.0), (q, 1.0)] {
                if segment_distance(x, r, s) <= slack {
                    found.push(f);
                }
            }
            let e = sub(s, r);
            let det = cross(along, e);
            if det != 0.0 {
                let w = sub(r, p);
                let t = cross(w, e) / det;
                let u = cross(w, along) / det;
                let ends = slack / norm(e).max(slack);
                if (-ends..=1.0 + ends).contains(&u) {
                    found.push(t);
                }
            }
        }
        (Piece::Segment(p, q), Piece::Conic { c, a, b, t0, span }) => {
            let along = sub(q, p);
            let length = norm(along);
            if length <= 0.0 {
                return Ok(found);
            }
            let Some(line) = Normal::of(c, a, b, p, scale(along, 1.0 / length), slack) else {
                return Err("an edge on a conic too narrow to read".into());
            };
            let roots = line.cuts();
            for t in roots {
                if line.in_span(t, t0, span, line.sigma) {
                    found.push(t / length);
                }
            }
            for end in [t0, t0 + span] {
                let x = add(c, add(scale(a, end.cos()), scale(b, end.sin())));
                if segment_distance(x, p, q) <= slack {
                    found.push(dot(sub(x, p), along) / (length * length));
                }
            }
        }
        (Piece::Conic { c, a, b, t0, span }, Piece::Segment(r, s)) => {
            let e = sub(s, r);
            let length = norm(e);
            let on_path = |x: P2| fraction_on_arc(c, a, b, t0, span, x);
            for x in [r, s] {
                if (norm(sub(x, c)) - norm(a)).abs() <= slack {
                    found.push(on_path(x));
                }
            }
            if length > slack {
                let Some(line) = Normal::of(c, a, b, r, scale(e, 1.0 / length), slack) else {
                    return Err("a line of contact on too small a circle".into());
                };
                let roots = line.cuts();
                for t in roots {
                    if t >= -slack && t <= length + slack {
                        found.push(on_path(add(r, scale(e, t / length))));
                    }
                }
            }
        }
        (
            Piece::Conic { c, a, b, t0, span },
            Piece::Conic {
                c: c2,
                a: a2,
                b: b2,
                t0: s0,
                span: span2,
            },
        ) => {
            if !is_circle(a2, b2) {
                return Err("a circle of contact against an elliptic edge".into());
            }
            let (radius, r2) = (norm(a), norm(a2));
            let on_path = |x: P2| fraction_on_arc(c, a, b, t0, span, x);
            let edge_at = |t: f64| add(c2, add(scale(a2, t.cos()), scale(b2, t.sin())));
            let d = norm(sub(c2, c));
            if d <= slack {
                if (radius - r2).abs() <= slack {
                    // One circle: the edge's ends cut the path, and the
                    // path's ends on the edge read as their own cuts.
                    found.push(on_path(edge_at(s0)));
                    found.push(on_path(edge_at(s0 + span2)));
                }
                return Ok(found);
            }
            // The edge's ends within the slack of the path's circle cut
            // it, as against a segment.
            for end in [s0, s0 + span2] {
                let x = edge_at(end);
                if (norm(sub(x, c)) - radius).abs() <= slack {
                    found.push(on_path(x));
                }
            }
            if d > radius + r2 + slack || d < (radius - r2).abs() - slack {
                return Ok(found);
            }
            let u = scale(sub(c2, c), 1.0 / d);
            let x = (d * d + radius * radius - r2 * r2) / (2.0 * d);
            let h = (radius * radius - x * x).max(0.0).sqrt();
            for h in [h, -h] {
                let at = add(c, add(scale(u, x), scale((-u.1, u.0), h)));
                let w = sub(at, c2);
                let det = cross(a2, b2);
                let angle = (cross(a2, w) / det).atan2(cross(w, b2) / det);
                if in_span(angle, s0, span2, slack / r2) {
                    found.push(on_path(at));
                }
            }
        }
    }
    Ok(found)
}

/// The fraction of the arc `c + cos t a + sin t b`, `t` from `t0` through
/// `span`, at `x`'s angle about `c`, past either end the nearer end's.
fn fraction_on_arc(c: P2, a: P2, b: P2, t0: f64, span: f64, x: P2) -> f64 {
    let w = sub(x, c);
    let det = cross(a, b);
    let angle = (cross(a, w) / det).atan2(cross(w, b) / det);
    let s = (angle - t0).rem_euclid(TAU);
    if s <= span {
        s / span
    } else if s - span < TAU - s {
        1.0
    } else {
        0.0
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, reason = "test code")]
mod tests {
    use super::*;

    const SLACK: f64 = 1e-7;
    const RAYS: [f64; 7] = [0.3, 1.2, 2.1, 2.9, 3.8, 4.6, 5.5];

    /// The closed outline through `points`, as segments.
    fn polygon(points: &[P2]) -> Vec<Piece> {
        (0..points.len())
            .map(|i| Piece::Segment(points[i], points[(i + 1) % points.len()]))
            .collect()
    }

    /// The whole circle of `radius` about `c`, run `sense` (1 counter-
    /// clockwise, -1 clockwise).
    fn circle(c: P2, radius: f64, sense: f64) -> Piece {
        Piece::Conic {
            c,
            a: (radius, 0.0),
            b: (0.0, sense * radius),
            t0: 0.0,
            span: TAU,
        }
    }

    fn arc(c: P2, radius: f64, t0: f64, span: f64) -> Piece {
        Piece::Conic {
            c,
            a: (radius, 0.0),
            b: (0.0, radius),
            t0,
            span,
        }
    }

    fn reads(path: Piece, boundary: &[Piece]) -> Reading {
        read(&path, boundary, SLACK, &RAYS)
    }

    /// A 10 by 10 square with a hole of radius 1 at (5, 5).
    fn holed() -> Vec<Piece> {
        let mut outline = polygon(&[(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0)]);
        outline.push(circle((5.0, 5.0), 1.0, -1.0));
        outline
    }

    #[test]
    fn a_segment_inside_lies_and_one_across_the_hole_or_out_leaves() {
        let square = holed();
        let inside = Piece::Segment((1.0, 1.0), (9.0, 2.0));
        assert_eq!(reads(inside, &square), Reading::Lies);
        let across = Piece::Segment((1.0, 5.0), (9.0, 5.0));
        assert_eq!(reads(across, &square), Reading::Leaves);
        let out = Piece::Segment((5.0, 1.0), (5.0, 12.0));
        assert_eq!(reads(out, &square), Reading::Leaves);
    }

    /// Along an edge end to end the path is on the outline; ending short
    /// of a corner, or touching from inside, it is too.
    #[test]
    fn a_segment_along_the_outline_lies() {
        let square = holed();
        let along = Piece::Segment((2.0, 0.0), (8.0, 0.0));
        assert_eq!(reads(along, &square), Reading::Lies);
        let corner_to_corner = Piece::Segment((0.0, 0.0), (10.0, 0.0));
        assert_eq!(reads(corner_to_corner, &square), Reading::Lies);
        let tangent_to_hole = Piece::Segment((1.0, 4.0), (9.0, 4.0));
        assert_eq!(reads(tangent_to_hole, &square), Reading::Lies);
    }

    /// The lower edge rises `slack / 7` a unit from (-1, 0) to x = 7, under
    /// the slack of the path at its middle (5, 0) but not at its corner,
    /// where a notch 3 deep runs on past the path's end: the path's last 3
    /// units stand 3 outside. Its one stretch, on the outline at its middle
    /// without running along the edge, is refused as not read.
    #[test]
    fn a_path_within_the_slack_of_a_tilted_edge_at_its_middle_is_refused_past_a_notch() {
        let k = SLACK / 7.0;
        let outline = polygon(&[
            (-1.0, 0.0),
            (7.0, 8.0 * k),
            (7.0, 3.0),
            (12.0, 3.0),
            (12.0, 5.0),
            (-1.0, 5.0),
        ]);
        let path = Piece::Segment((0.0, 0.0), (10.0, 0.0));
        assert!(matches!(reads(path, &outline), Reading::Unread(_)));
        // Without the notch, and tilted so the path stands within the
        // slack of the edge all along, it runs along the edge.
        let k = SLACK / 20.0;
        let flat = polygon(&[(-1.0, 0.0), (12.0, 13.0 * k), (12.0, 5.0), (-1.0, 5.0)]);
        assert_eq!(reads(path, &flat), Reading::Lies);
    }

    /// A segment passing `slack / 2` outside a hole of radius 1 and one
    /// crossing a chord `2 sqrt(0.5 slack)` off its top: the first lies,
    /// the second leaves, cut either side of where it is nearest.
    #[test]
    fn a_segment_grazing_a_circle_is_cut_where_it_is_nearest() {
        let square = holed();
        let outside = Piece::Segment((1.0, 6.0 + 0.5 * SLACK), (9.0, 6.0 + 0.5 * SLACK));
        assert_eq!(reads(outside, &square), Reading::Lies);
        let cuts = meetings(&outside, &square[4], SLACK).unwrap();
        assert!(cuts.iter().any(|f| (f - 0.5).abs() < 1e-12), "{cuts:?}");
        let into = Piece::Segment((1.0, 5.9), (9.0, 5.9));
        assert_eq!(reads(into, &square), Reading::Leaves);
    }

    /// Arcs about the hole's centre: in the square at radius 2 they lie, on
    /// the hole at radius 1 they run along it, and an arc of radius 6
    /// crosses the square's side.
    #[test]
    fn arcs_about_a_hole_lie_along_it_or_leave_by_the_side() {
        let square = holed();
        assert_eq!(
            reads(arc((5.0, 5.0), 2.0, 0.0, 3.0), &square),
            Reading::Lies
        );
        assert_eq!(
            reads(arc((5.0, 5.0), 1.0, 0.5, 2.0), &square),
            Reading::Lies
        );
        assert_eq!(
            reads(arc((5.0, 5.0), 6.0, -0.2, 0.4), &square),
            Reading::Leaves
        );
        // A half disc: along its arc, then past the arc's end under its
        // diameter, outside.
        let half = vec![
            arc((5.0, 5.0), 1.0, 0.0, PI),
            Piece::Segment((4.0, 5.0), (6.0, 5.0)),
        ];
        assert_eq!(
            reads(arc((5.0, 5.0), 1.0, 0.5, 4.0), &half),
            Reading::Leaves
        );
    }

    /// An arc from one side of a corner to the other, ending a little
    /// past each side within the slack, lies; one ending further past
    /// leaves. A segment ending a little inside a hole's circle lies.
    #[test]
    fn an_arc_ending_on_a_side_and_a_segment_ending_on_a_circle_lie() {
        let square = holed();
        let past = SLACK / 8.0;
        assert_eq!(
            reads(arc((0.0, 0.0), 4.0, -past, 0.5 * PI + 2.0 * past), &square),
            Reading::Lies
        );
        assert_eq!(
            reads(arc((0.0, 0.0), 4.0, -0.1, 0.5 * PI), &square),
            Reading::Leaves
        );
        let to_the_hole = Piece::Segment((1.0, 5.0), (4.0 + 0.5 * SLACK, 5.0));
        assert_eq!(reads(to_the_hole, &square), Reading::Lies);
        let into_the_hole = Piece::Segment((1.0, 5.0), (4.1, 5.0));
        assert_eq!(reads(into_the_hole, &square), Reading::Leaves);
    }

    /// Two arcs of radius 10 meeting tangent at the origin, curving
    /// apart (an S), and a ray along `y = 5e-6 + 1e-4 x` toward +x at slack
    /// 1e-5: its line grazes both circles, nearest each past the arc's
    /// span, yet crosses the first arc just short of the origin. The ray
    /// passes within the slack of the arcs' meeting ahead and is cast
    /// again, not counted.
    #[test]
    fn a_ray_grazing_two_arcs_where_they_meet_is_cast_again() {
        let slack = 1e-5;
        let first = arc((0.0, 10.0), 10.0, -0.5 * PI - 0.5, 0.5);
        let second = Piece::Conic {
            c: (0.0, -10.0),
            a: (10.0, 0.0),
            b: (0.0, 10.0),
            t0: 0.5 * PI - 0.5,
            span: 0.5,
        };
        let x = -50.0;
        let at = (x, 5e-6 + 1e-4 * x);
        let dir = scale((1.0, 1e-4), 1.0 / 1.0f64.hypot(1e-4));
        assert!(matches!(
            parity(&[first, second], at, dir, slack),
            Ray::Grazes
        ));
    }

    /// A ray through a corner of the outline is cast again.
    #[test]
    fn a_ray_through_a_vertex_is_cast_again() {
        let square = polygon(&[(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0)]);
        let dir = scale((1.0, 1.0), 1.0 / 2.0f64.sqrt());
        assert!(matches!(
            parity(&square, (5.0, 5.0), dir, SLACK),
            Ray::Grazes
        ));
    }

    /// An arc within the slack of a side (radius 1e4 over 4 units, a
    /// sagitta of 2e-4 at slack 1e-3) runs along it where the side spans
    /// it, and not past the side's end, nor bowing off a side by more than
    /// the slack; read so, it lies along a square's side and leaves past
    /// its corner. An arc about a hole's circle, within the slack of it,
    /// leaves where it runs past the end of a half disc's arc.
    #[test]
    fn arcs_run_along_a_side_or_a_circle_only_within_their_ends() {
        let slack = 1e-3;
        let flat = Piece::Conic {
            c: (5.0, 1e4),
            a: (1e4, 0.0),
            b: (0.0, 1e4),
            t0: -0.5 * PI - 2e-4,
            span: 4e-4,
        };
        let side = Piece::Segment((0.0, 0.0), (10.0, 0.0));
        let short = Piece::Segment((4.0, 0.0), (10.0, 0.0));
        assert!(runs_along(&flat, (0.0, 1.0), &side, slack));
        assert!(!runs_along(&flat, (0.0, 1.0), &short, slack));
        let bowed = Piece::Conic {
            c: (5.0, 1e3),
            a: (1e3, 0.0),
            b: (0.0, 1e3),
            t0: -0.5 * PI - 2e-3,
            span: 4e-3,
        };
        assert!(!runs_along(&bowed, (0.0, 1.0), &side, slack));
        let square = polygon(&[(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0)]);
        assert_eq!(read(&flat, &square, slack, &RAYS), Reading::Lies);
        let corner = polygon(&[(4.0, 0.0), (10.0, 0.0), (10.0, 10.0), (4.0, 10.0)]);
        assert_eq!(read(&flat, &corner, slack, &RAYS), Reading::Leaves);
        let half = vec![
            arc((5.0, 5.0), 1.0, 0.0, PI),
            Piece::Segment((4.0, 5.0), (6.0, 5.0)),
        ];
        assert_eq!(
            reads(arc((5.0, 5.0), 1.0 + 0.5 * SLACK, 0.5, 4.0), &half),
            Reading::Leaves
        );
    }

    /// A line standing off the plane it is read on is not read.
    #[test]
    fn an_edge_off_its_face_s_plane_is_not_read() {
        let tol = Tolerances::millimetres();
        let chart = Chart::Plane {
            origin: Point::ORIGIN,
            e1: Vector::new(1.0, 0.0, 0.0),
            e2: Vector::new(0.0, 1.0, 0.0),
            normal: Vector::new(0.0, 0.0, 1.0),
        };
        let line = Curve::Line(
            ogeom_geom::LineCurve::segment(
                Point::new(0.0, 0.0, 1.0),
                Point::new(1.0, 0.0, 1.0),
                tol,
            )
            .unwrap(),
        );
        let read = on_chart(&chart, &line, (0.0, 1.0), tol.confusion(), tol).unwrap();
        assert_eq!(read.unwrap_err(), "an edge off the plane of its face");
    }

    /// A cylinder's side, closed on itself along its seam, is not read; a
    /// cube's top cut in two along a diagonal is read as one region, the
    /// diagonal they share no part of its outline.
    #[test]
    fn a_seam_is_not_read_and_an_edge_two_faces_share_is_no_outline() {
        let tol = Tolerances::millimetres();
        let frame = ogeom_math::Frame::new(
            Point::ORIGIN,
            ogeom_math::Direction::Z,
            ogeom_math::Direction::X,
            tol,
        )
        .unwrap();
        let mut m = Model::new();
        let drum = ogeom_algo::make_cylinder(&mut m, frame, 2.0, 5.0, tol)
            .unwrap()
            .shape;
        let side = ogeom_topo::explore_unique(&m, &drum, ShapeType::Face)
            .unwrap()
            .into_iter()
            .find(|f| matches!(Chart::of(&m, f, tol).unwrap(), Some(Chart::Cylinder { .. })))
            .unwrap();
        let Some(Chart::Cylinder {
            origin, axis, x, ..
        }) = Chart::of(&m, &side, tol).unwrap()
        else {
            panic!("the drum's side");
        };
        let along = Path::Arc {
            centre: origin + axis * 2.0,
            from: x * 2.0,
            axis,
            sweep: 1.0,
        };
        let Reading::Unread(why) = lies_in(&m, &drum, &[side], along, tol).unwrap() else {
            panic!("a seam read");
        };
        assert!(why.contains("seam"), "{why}");

        let corners: Vec<Point> = [
            (0.0, 0.0, 0.0),
            (10.0, 0.0, 0.0),
            (10.0, 10.0, 0.0),
            (0.0, 10.0, 0.0),
            (0.0, 0.0, 10.0),
            (10.0, 0.0, 10.0),
            (10.0, 10.0, 10.0),
            (0.0, 10.0, 10.0),
        ]
        .iter()
        .map(|&(x, y, z)| Point::new(x, y, z))
        .collect();
        let rings = [
            vec![0, 3, 2, 1],
            vec![4, 5, 6],
            vec![4, 6, 7],
            vec![0, 1, 5, 4],
            vec![1, 2, 6, 5],
            vec![2, 3, 7, 6],
            vec![3, 0, 4, 7],
        ];
        let mut cube = None;
        for flip in [false, true] {
            let mut rings = rings.to_vec();
            if flip {
                rings.iter_mut().for_each(|r| r.reverse());
            }
            if let Ok((built, _)) =
                ogeom_algo::make_faceted_solid(&mut m, &corners, &rings, &[], tol)
            {
                cube = Some(built.shape);
                break;
            }
        }
        let cube = cube.unwrap();
        let top: Vec<Shape> = ogeom_topo::explore_unique(&m, &cube, ShapeType::Face)
            .unwrap()
            .into_iter()
            .filter(|f| {
                let (o, n) = ogeom_algo::face_normal(&m, f, tol).unwrap();
                n.z > 0.5 && (o.z - 10.0).abs() < 1e-9
            })
            .collect();
        assert_eq!(top.len(), 2);
        let across = Path::Segment(Point::new(1.0, 9.0, 10.0), Point::new(9.0, 1.0, 10.0));
        assert_eq!(
            lies_in(&m, &cube, &top, across, tol).unwrap(),
            Reading::Lies
        );
        assert_eq!(
            lies_in(&m, &cube, &top[..1], across, tol).unwrap(),
            Reading::Leaves
        );
    }

    /// An L's top, its edge along y = 10 running 1e-3 past the inside
    /// corner (10, 10) under a vertex tolerance of 2e-3, not read under
    /// edges of 1e-7 and read under edges of 1e-4. A ray from a
    /// point in the notch, a unit or more outside the face, through the
    /// overrun's middle does not read that point inside.
    #[test]
    fn an_edge_running_past_its_corner_within_the_vertex_s_tolerance_counts_no_crossing() {
        let tol = Tolerances::millimetres();
        let mut m = Model::new();
        let frame = ogeom_math::Frame::new(
            Point::ORIGIN,
            ogeom_math::Direction::Z,
            ogeom_math::Direction::X,
            tol,
        )
        .unwrap();
        let block = ogeom_algo::make_box(&mut m, frame, (20.0, 20.0, 5.0), tol)
            .unwrap()
            .shape;
        let notch_at = ogeom_math::Frame::new(
            Point::new(10.0, 10.0, -1.0),
            ogeom_math::Direction::Z,
            ogeom_math::Direction::X,
            tol,
        )
        .unwrap();
        let notch = ogeom_algo::make_box(&mut m, notch_at, (20.0, 20.0, 7.0), tol)
            .unwrap()
            .shape;
        let l = ogeom_bool::cut(&mut m, &block, &notch, tol).unwrap().shape;
        let corner = Point::new(10.0, 10.0, 5.0);
        let along = ogeom_topo::explore_unique(&m, &l, ShapeType::Edge)
            .unwrap()
            .into_iter()
            .find(|e| {
                let (c, (lo, hi)) = ogeom_algo::placed_edge_curve(&m, e, tol).unwrap().unwrap();
                c.point_at(0.5 * (lo + hi), tol)
                    .unwrap()
                    .distance(Point::new(15.0, 10.0, 5.0))
                    < 1e-9
            })
            .unwrap();
        let (curve, (lo, hi)) = ogeom_algo::placed_edge_curve(&m, &along, tol)
            .unwrap()
            .unwrap();
        let at = |t: f64| curve.point_at(t, tol).unwrap();
        let speed = at(lo).distance(at(hi)) / (hi - lo);
        let (end, past) = if at(lo).distance(corner) < at(hi).distance(corner) {
            (lo, lo - 1e-3 / speed)
        } else {
            (hi, hi + 1e-3 / speed)
        };
        let ogeom_topo::NodeData::Edge(data) = m.node_mut(&along).unwrap().data_mut() else {
            panic!("an edge");
        };
        for repr in &mut data.representations {
            if let ogeom_topo::EdgeRepr::Curve3d { range, .. }
            | ogeom_topo::EdgeRepr::PCurve { range, .. }
            | ogeom_topo::EdgeRepr::Seam { range, .. } = repr
            {
                for bound in [&mut range.0, &mut range.1] {
                    if (*bound - end).abs() < 1e-12 {
                        *bound = past;
                    }
                }
            }
        }
        let vertex = ogeom_topo::explore_unique(&m, &l, ShapeType::Vertex)
            .unwrap()
            .into_iter()
            .find(|v| {
                m.node(v)
                    .unwrap()
                    .data()
                    .as_vertex()
                    .unwrap()
                    .point
                    .distance(corner)
                    < 1e-9
            })
            .unwrap();
        m.widen(&vertex, ogeom_core::Tolerance::new(2e-3).unwrap())
            .unwrap();
        let top_at = |m: &Model| -> Vec<Shape> {
            ogeom_topo::explore_unique(m, &l, ShapeType::Face)
                .unwrap()
                .into_iter()
                .filter(|f| {
                    let (o, n) = ogeom_algo::face_normal(m, f, tol).unwrap();
                    n.z > 0.5 && (o.z - 5.0).abs() < 1e-9
                })
                .collect()
        };
        let inside = Path::Segment(Point::new(2.0, 2.0, 5.0), Point::new(4.0, 3.0, 5.0));
        assert_eq!(
            lies_in(&m, &l, &top_at(&m), inside, tol).unwrap(),
            Reading::Unread("a vertex far looser than its edge".into())
        );
        for edge in ogeom_topo::explore_unique(&m, &l, ShapeType::Edge).unwrap() {
            let ogeom_topo::NodeData::Edge(data) = m.node_mut(&edge).unwrap().data_mut() else {
                panic!("an edge");
            };
            data.tolerance = ogeom_core::Tolerance::new(1e-4).unwrap();
        }
        assert_eq!(
            lies_in(&m, &l, &top_at(&m), inside, tol).unwrap(),
            Reading::Lies
        );
        let top: Vec<Shape> = ogeom_topo::explore_unique(&m, &l, ShapeType::Face)
            .unwrap()
            .into_iter()
            .filter(|f| {
                let (o, n) = ogeom_algo::face_normal(&m, f, tol).unwrap();
                n.z > 0.5 && (o.z - 5.0).abs() < 1e-9
            })
            .collect();
        let chart = Chart::of(&m, &top[0], tol).unwrap().unwrap();
        let stub = chart.point(Point::new(10.0 - 5e-4, 10.0, 5.0));
        for (x, y) in [(15.0, 12.0), (12.0, 15.0), (11.0, 11.0)] {
            let near = Path::Segment(Point::new(x, y, 5.0), Point::new(x + 0.1, y + 0.1, 5.0));
            let read_as = charted(&m, &l, &top, near, tol).unwrap().unwrap();
            let from = read_as.path.at(0.0);
            let to = sub(stub, from);
            let dir = scale(to, 1.0 / norm(to));
            assert!(
                !matches!(
                    parity(&read_as.boundary, from, dir, read_as.slack),
                    Ray::Odd
                ),
                "({x}, {y}) read inside"
            );
        }
    }

    /// A ray grazing an ellipse within the slack is cast again; a stretch
    /// every ray from which passes through a vertex is not read.
    #[test]
    fn a_ray_grazing_an_ellipse_is_cast_again_and_a_stretch_no_ray_reads_is_not_read() {
        let ellipse = Piece::Conic {
            c: (0.0, 0.0),
            a: (3.0, 0.0),
            b: (0.0, 1.0),
            t0: 0.0,
            span: TAU,
        };
        assert!(matches!(
            parity(&[ellipse], (-10.0, 1.0 + 0.5 * SLACK), (1.0, 0.0), SLACK),
            Ray::Grazes
        ));
        let square = polygon(&[
            (0.0, 0.0),
            (10.0, 0.0),
            (10.0, 5.0),
            (10.0, 10.0),
            (0.0, 10.0),
        ]);
        let path = Piece::Segment((1.0, 5.0), (3.0, 5.0));
        assert!(matches!(
            read(&path, &square, SLACK, &[0.0]),
            Reading::Unread(_)
        ));
    }

    /// An ellipse on a cylinder is not read, nor an edge with no curve in
    /// space, nor one on a reversed trim.
    #[test]
    fn an_ellipse_on_a_cylinder_a_curveless_edge_and_a_reversed_trim_are_not_read() {
        use ogeom_geom::Reversible as _;
        let tol = Tolerances::millimetres();
        let frame = ogeom_math::Frame::new(
            Point::ORIGIN,
            ogeom_math::Direction::Z,
            ogeom_math::Direction::X,
            tol,
        )
        .unwrap();
        let chart = Chart::Cylinder {
            origin: Point::ORIGIN,
            axis: Vector::new(0.0, 0.0, 1.0),
            x: Vector::new(1.0, 0.0, 0.0),
            y: Vector::new(0.0, 1.0, 0.0),
            radius: 2.0,
            middle: 0.0,
        };
        let ellipse = Curve::Ellipse(ogeom_geom::EllipseCurve::new(
            ogeom_math::Ellipse::new(frame, 3.0, 2.0, tol).unwrap(),
        ));
        let read = on_chart(&chart, &ellipse, (0.0, 1.0), tol.confusion(), tol).unwrap();
        assert_eq!(read.unwrap_err(), "an edge an ellipse on a cylinder");

        let across = Path::Segment(Point::new(1.0, 1.0, 10.0), Point::new(9.0, 9.0, 10.0));
        for (spoil, why) in [
            (false, "an edge with no curve in space"),
            (true, "an edge on a reversed trim"),
        ] {
            let mut m = Model::new();
            let cube = ogeom_algo::make_box(&mut m, frame, (10.0, 10.0, 10.0), tol)
                .unwrap()
                .shape;
            let top = ogeom_topo::explore_unique(&m, &cube, ShapeType::Face)
                .unwrap()
                .into_iter()
                .find(|f| {
                    let (o, n) = ogeom_algo::face_normal(&m, f, tol).unwrap();
                    n.z > 0.5 && (o.z - 10.0).abs() < 1e-9
                })
                .unwrap();
            let edge = ogeom_topo::explore_unique(&m, &top, ShapeType::Edge)
                .unwrap()
                .remove(0);
            let reversed = if spoil {
                let (curve, (lo, hi)) = ogeom_algo::placed_edge_curve(&m, &edge, tol)
                    .unwrap()
                    .unwrap();
                let trimmed = Curve::Trimmed(Box::new(
                    ogeom_geom::TrimmedCurve::new(curve, lo, hi, tol).unwrap(),
                ));
                Some(m.geometry_mut().add_curve(trimmed.reversed()))
            } else {
                None
            };
            let ogeom_topo::NodeData::Edge(data) = m.node_mut(&edge).unwrap().data_mut() else {
                panic!("an edge");
            };
            match reversed {
                None => data.representations.clear(),
                Some(id) => {
                    for repr in &mut data.representations {
                        if let ogeom_topo::EdgeRepr::Curve3d { curve, .. } = repr {
                            *curve = id;
                        }
                    }
                }
            }
            assert_eq!(
                lies_in(&m, &cube, &[top], across, tol).unwrap(),
                Reading::Unread(why.into())
            );
        }
    }

    /// Two arcs about one centre, of radius 100 left of the top and
    /// 99.998 right of it, stepped 2e-3 down at the top under a slack of
    /// 1e-3, closed below; a contact of radius 20 through the step at
    /// slope 0.1, curving down, inside left of the top and outside over
    /// about 5 units right of it, crossing neither arc there. It is cut at
    /// the arcs' ends and leaves.
    #[test]
    fn an_arc_through_a_step_between_two_arcs_is_cut_at_their_ends_and_leaves() {
        let slack = 1e-3 + 1e-7;
        let (c, half) = ((0.0, -100.0), 0.5 * PI);
        let left = arc(c, 100.0, half, 0.1);
        let right = arc(c, 99.998, half - 0.1, 0.1);
        let at = |r: f64, t: f64| add(c, (r * t.cos(), r * t.sin()));
        let (l_end, r_end) = (at(100.0, half + 0.1), at(99.998, half - 0.1));
        let mut outline = vec![left, right];
        outline.extend(
            polygon(&[r_end, (r_end.0, -20.0), (l_end.0, -20.0), l_end])
                .into_iter()
                .take(3),
        );
        let slope = scale((1.0, 0.1), 1.0 / 1.0f64.hypot(0.1));
        let down = (slope.1, -slope.0);
        let through = (0.0, -0.001);
        let centre = add(through, scale(down, 20.0));
        let toward = sub(through, centre);
        let angle = toward.1.atan2(toward.0);
        let contact = arc(centre, 20.0, angle - 0.3, 0.75);
        assert_eq!(read(&contact, &outline, slack, &RAYS), Reading::Leaves);
    }

    /// Along a side 9e-3 off it, a path runs along the side under a slack
    /// of 1e-2 of its own, and not under its own of 1e-7, however wide
    /// the slack of the rest of the outline.
    #[test]
    fn a_path_runs_along_an_edge_only_within_that_edge_s_own_slack() {
        let square = polygon(&[(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0)]);
        let path = Piece::Segment((2.0, -9e-3), (8.0, -9e-3));
        let wide = 1e-2;
        assert_eq!(
            read_owned(&path, &square, &[wide; 4], wide, &RAYS),
            Reading::Lies
        );
        assert_ne!(
            read_owned(&path, &square, &[1e-7, wide, wide, wide], wide, &RAYS),
            Reading::Lies
        );
    }

    /// An elliptic arc of semi-axes 3 and 1 from just above its side
    /// vertex, and a ray up the line 2 slack inside that vertex: the line
    /// runs within the slack of the ellipse in its frame, nearest at the
    /// vertex, just short of the arc's start, and crosses the arc just
    /// past it, further than the slack from the arc's start. The ray is
    /// cast again.
    #[test]
    fn a_ray_grazing_an_elliptic_arc_past_its_end_is_cast_again() {
        let start = 2e-4f64.asin();
        let ellipse = Piece::Conic {
            c: (0.0, 0.0),
            a: (3.0, 0.0),
            b: (0.0, 1.0),
            t0: start,
            span: 0.5 * PI - start,
        };
        assert!(matches!(
            parity(&[ellipse], (3.0 - 2.0 * SLACK, -10.0), (0.0, 1.0), SLACK),
            Ray::Grazes
        ));
    }

    /// An elliptic hole against a segment, and against a circle of
    /// contact, which has no closed form here.
    #[test]
    fn an_ellipse_is_read_against_a_segment_and_not_against_a_circle() {
        let mut square = polygon(&[(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0)]);
        square.push(Piece::Conic {
            c: (5.0, 5.0),
            a: (3.0, 0.0),
            b: (0.0, -1.0),
            t0: 0.0,
            span: TAU,
        });
        assert_eq!(
            reads(Piece::Segment((1.0, 6.5), (9.0, 6.5)), &square),
            Reading::Lies
        );
        assert_eq!(
            reads(Piece::Segment((1.0, 5.5), (9.0, 5.5)), &square),
            Reading::Leaves
        );
        assert!(matches!(
            reads(arc((5.0, 5.0), 4.0, 0.0, 1.0), &square),
            Reading::Unread(_)
        ));
    }

    /// A circle of the cylinder's radius about its axis, its arc running
    /// across the chart's window opposite the path's middle, comes back as
    /// two pieces each inside the window.
    #[test]
    fn a_circle_across_a_cylinder_s_window_is_split_at_its_edge() {
        use ogeom_math::{Circle, Direction, Frame};
        let tol = Tolerances::millimetres();
        let chart = Chart::Cylinder {
            origin: Point::ORIGIN,
            axis: Vector::Z,
            x: Vector::X,
            y: Vector::Y,
            radius: 2.0,
            middle: 0.0,
        };
        let frame = Frame::new(Point::new(0.0, 0.0, 3.0), Direction::Z, Direction::X, tol).unwrap();
        let curve = Curve::Circle(ogeom_geom::CircleCurve::new(
            Circle::new(frame, 2.0, tol).unwrap(),
        ));
        // From 3 pi / 4 to 5 pi / 4, through the window's edge at pi.
        let found = on_chart(&chart, &curve, (0.75 * PI, 1.25 * PI), 1e-7, tol)
            .unwrap()
            .unwrap();
        let near = |a: f64, b: f64| (a - b).abs() < 1e-9;
        let [Piece::Segment(p0, q0), Piece::Segment(p1, q1)] = found[..] else {
            panic!("{found:?}");
        };
        assert!(near(p0.0, 1.5 * PI) && near(q0.0, 2.0 * PI) && near(p0.1, 3.0));
        assert!(near(p1.0, -2.0 * PI) && near(q1.0, -1.5 * PI) && near(q1.1, 3.0));
    }
}
