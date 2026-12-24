//! Exact rational rows on a common cubic spine basis. Neighbours share a
//! rail with the same parameter, so all four trims are chart lines.

use super::bounds::{Fit, Pose};
use super::*;
use ogeom_algo::{attach_pcurve, attach_seam, make_face_on, make_wire};
use ogeom_geom::BSplineSurface;
use ogeom_math::{Axis2, ControlGrid, Direction2, KnotVector, Weighted};
use ogeom_topo::Location;

struct Ring {
    curves: Vec<BSplineCurve>,
    closed: bool,
}

pub(super) struct Section {
    rings: Vec<Ring>,
    pub radius: f64,
    pub axial: bool,
    pub projection: f64,
    /// The largest distance an end pole was moved to close a gap within
    /// confusion. With positive weights the basis functions times weights
    /// over their sum are a partition of unity, so moving one pole by `d`
    /// moves every point of the curve by at most `d`.
    pub snap: f64,
    /// The largest distance from an edge's curve end to its vertex. The
    /// exact builders sweep vertices with the curves, so their rails stand
    /// that far off a neighbouring wall; the fitted walls ignore vertices.
    pub loose: f64,
}

fn reversed(c: &BSplineCurve) -> OgeomResult<BSplineCurve> {
    BSplineCurve::rational(
        c.knots().reversed(),
        c.control_points().iter().rev().copied().collect(),
    )
}

/// `c` with control point `i` moved to `p`, its weight kept, and how far
/// the pole moved. The end poles of these clamped forms are the curve's
/// ends.
fn with_pole(
    c: &BSplineCurve,
    i: usize,
    p: Point,
    tol: Tolerances,
) -> OgeomResult<(BSplineCurve, f64)> {
    let mut control = c.control_points().to_vec();
    let shift = control[i].point().distance(p);
    control[i] = Weighted::new(p, control[i].weight, tol)?;
    Ok((BSplineCurve::rational(c.knots().clone(), control)?, shift))
}

/// For polygon sides the separating axes are their two in-plane normals
/// and (for collinear sides) their own directions. Adjacent sides may meet
/// but may not double back.
pub(super) fn simple(points: &[Point], t: Vector, closed: bool, tol: Tolerances) -> bool {
    for (i, a) in points.windows(2).enumerate() {
        let x = a[1] - a[0];
        if x.magnitude() <= tol.confusion() {
            return false;
        }
        for (j, b) in points.windows(2).enumerate().skip(i + 1) {
            let y = b[1] - b[0];
            if j == i + 1 || (closed && i == 0 && j + 2 == points.len()) {
                if x.dot(y) < 0.0
                    && x.cross(y).magnitude() <= tol.angular() * x.magnitude() * y.magnitude()
                {
                    return false;
                }
                continue;
            }
            if ![x, y, t.cross(x), t.cross(y)].iter().any(|&axis| {
                let p = x.dot(axis);
                let q = (b[0] - a[0]).dot(axis);
                let r = (b[1] - a[0]).dot(axis);
                let slack = tol.confusion() * axis.magnitude();
                q.min(r) > p.max(0.0) + slack || q.max(r) < p.min(0.0) - slack
            }) {
                return false;
            }
        }
    }
    true
}

/// A closed ring in coordinates on the start plane.
enum Outline {
    Polygon(Vec<Point2>),
    Circle(Point2, f64),
}

fn to_segment(p: Point2, a: Point2, b: Point2) -> f64 {
    let ab = b - a;
    let s = ((p - a).dot(ab) / ab.dot(ab)).clamp(0.0, 1.0);
    (a + ab * s - p).magnitude()
}

/// Zero for a proper crossing, else the least endpoint-to-segment distance.
/// The signs can only be misjudged within roundoff of a touching pair, far
/// inside the margin the callers demand.
fn segments_apart(a: Point2, b: Point2, c: Point2, d: Point2) -> f64 {
    let side = |o: Point2, p: Point2, q: Point2| (p - o).cross(q - o);
    let (d1, d2, d3, d4) = (side(a, b, c), side(a, b, d), side(c, d, a), side(c, d, b));
    if d1 * d2 < 0.0 && d3 * d4 < 0.0 {
        return 0.0;
    }
    to_segment(a, c, d)
        .min(to_segment(b, c, d))
        .min(to_segment(c, a, b))
        .min(to_segment(d, a, b))
}

impl Outline {
    /// The boundaries are more than `eps` apart. A segment misses a circle
    /// when its nearest point is outside it or both ends (its farthest
    /// points from the centre) are inside it.
    fn apart(&self, other: &Self, eps: f64) -> bool {
        let sides = |p: &[Point2]| p.windows(2).map(|w| (w[0], w[1])).collect::<Vec<_>>();
        match (self, other) {
            (Self::Polygon(p), Self::Polygon(q)) => sides(p).iter().all(|&(a, b)| {
                sides(q)
                    .iter()
                    .all(|&(c, d)| segments_apart(a, b, c, d) > eps)
            }),
            (Self::Polygon(p), &Self::Circle(c, r)) | (&Self::Circle(c, r), Self::Polygon(p)) => {
                sides(p).iter().all(|&(a, b)| {
                    to_segment(c, a, b) > r + eps
                        || (a - c).magnitude().max((b - c).magnitude()) < r - eps
                })
            }
            (&Self::Circle(c, r), &Self::Circle(d, q)) => {
                let gap = (c - d).magnitude();
                gap > r + q + eps || gap + r.min(q) < r.max(q) - eps
            }
        }
    }

    fn anchor(&self) -> Point2 {
        match self {
            Self::Polygon(p) => p[0],
            &Self::Circle(c, r) => Point2::new(c.x + r, c.y),
        }
    }

    /// Even-odd parity of a ray to +x, decided only for points clear of the
    /// boundary, where the parity cannot flip under roundoff.
    fn holds(&self, q: Point2) -> bool {
        match self {
            Self::Polygon(p) => {
                let mut inside = false;
                for w in p.windows(2) {
                    let (a, b) = (w[0], w[1]);
                    if (a.y > q.y) != (b.y > q.y)
                        && q.x < a.x + (q.y - a.y) * (b.x - a.x) / (b.y - a.y)
                    {
                        inside = !inside;
                    }
                }
                inside
            }
            &Self::Circle(c, r) => (q - c).magnitude() < r,
        }
    }
}

/// Disjoint Jordan curves bound regions that are nested or disjoint, and
/// one point of either curve tells which. Holes must nest in ring 0 and
/// not in each other.
fn nested(outlines: &[Outline], eps: f64) -> OgeomResult<()> {
    for (i, a) in outlines.iter().enumerate() {
        for b in &outlines[i + 1..] {
            if !a.apart(b, eps) {
                ogeom_bail!(Construction, "rings of the sweep profile touch or cross");
            }
            if i == 0 && !a.holds(b.anchor()) {
                ogeom_bail!(
                    Construction,
                    "a hole of the sweep profile lies outside its outer ring"
                );
            }
            if i > 0 && (a.holds(b.anchor()) || b.holds(a.anchor())) {
                ogeom_bail!(Construction, "holes of the sweep profile overlap");
            }
        }
    }
    Ok(())
}

impl Section {
    pub fn read(
        model: &Model,
        profile: &Shape,
        at: Point,
        t: Vector,
        tol: Tolerances,
    ) -> OgeomResult<Self> {
        let wires = match model.kind_of(profile)? {
            ShapeType::Wire => vec![profile.clone()],
            ShapeType::Face => {
                let surface = model
                    .node(profile)
                    .and_then(|n| n.data().as_face())
                    .and_then(|face| model.geometry().surface(face.surface));
                if !matches!(surface, Some(SurfaceGeometry::Plane(_))) {
                    ogeom_bail!(
                        Construction,
                        "a certified sweep needs a planar profile face"
                    );
                }
                // Outer wire first under either face orientation; the
                // winding is normalized below.
                model.children_of(profile)?
            }
            _ => ogeom_bail!(
                Construction,
                "a certified sweep needs a planar face or wire"
            ),
        };
        if wires.is_empty() {
            ogeom_bail!(Construction, "empty sweep profile");
        }
        let mut section = Self {
            rings: Vec::with_capacity(wires.len()),
            radius: 0.0,
            axial: true,
            projection: 0.0,
            snap: 0.0,
            loose: 0.0,
        };
        let x = frames::default_start_normal(t);
        let y = t.cross(x);
        let flat = |p: Point| Point2::new((p - at).dot(x), (p - at).dot(y));
        let mut outlines = Vec::with_capacity(wires.len());
        for (index, wire) in wires.iter().enumerate() {
            let closed = ogeom_algo::is_wire_closed(model, wire, tol)?;
            if !closed && model.kind_of(profile)? != ShapeType::Wire {
                ogeom_bail!(Construction, "open ring in a sweep face");
            }
            let edges = model.ordered_children_of(wire)?;
            let mut curves = Vec::with_capacity(edges.len());
            let mut points: Vec<Point> = Vec::with_capacity(edges.len() + 1);
            let mut area = 0.0;
            let mut round = None;
            for edge in &edges {
                let (curve, range) = profile_curve(model, edge, tol)?;
                let reverse = edge.orientation() == Orientation::Reversed;
                let mut form = curve.to_bspline_over(range, tol)?;
                if reverse {
                    form = reversed(&form)?;
                }
                // Measured before any snap, so the bound holds for the
                // section as given and as snapped: a pole snaps to an end
                // of a neighbour, inside the hull of its measured poles.
                for w in form.control_points() {
                    section.projection = section.projection.max((w.point() - at).dot(t).abs());
                }
                let mut a = form.point_at(form.domain().0, tol)?;
                let b = form.point_at(form.domain().1, tol)?;
                if let Some((first, last)) = edge_vertices(model, edge)? {
                    for (vertex, end) in [(first, a), (last, b)] {
                        let Some(data) = model.node(&vertex).and_then(|n| n.data().as_vertex())
                        else {
                            ogeom_bail!(Construction, "a profile vertex holds no point");
                        };
                        let at = vertex.transform(model.datums())?.apply(data.point);
                        section.loose = section.loose.max(at.distance(end));
                    }
                }
                if let Some(&last) = points.last() {
                    if a.distance(last) > tol.confusion() {
                        ogeom_bail!(Construction, "disconnected sweep profile");
                    }
                    // Neighbouring walls then share their rail exactly.
                    let (snapped, shift) = with_pole(&form, 0, last, tol)?;
                    section.snap = section.snap.max(shift);
                    form = snapped;
                    a = last;
                } else {
                    points.push(a);
                }
                points.push(b);
                let basis = trim_basis(&curve);
                match basis {
                    Curve::Line(_) => {
                        section.axial = false;
                        section.radius = section.radius.max(at.distance(a)).max(at.distance(b));
                    }
                    Curve::Circle(c)
                        if closed
                            && edges.len() == 1
                            && (range.1 - range.0 - TAU).abs() <= tol.angular() =>
                    {
                        let centre = c.circle().centre();
                        round = Some(Outline::Circle(flat(centre), c.circle().radius()));
                        let offset = at.distance(centre);
                        section.axial &= offset == 0.0;
                        section.radius = section.radius.max(offset + c.circle().radius());
                        let turn = (a - centre).cross(form.d1_at(form.domain().0, tol)?);
                        area = turn.dot(t);
                    }
                    _ => ogeom_bail!(
                        Construction,
                        "a certified profile ring needs straight sides or one complete circle"
                    ),
                }
                curves.push(form);
            }
            if curves.is_empty() || section.projection > tol.confusion() {
                ogeom_bail!(
                    Construction,
                    "a certified profile must stand square to the spine at its start"
                );
            }
            if closed {
                // Close the ring exactly, down to the last wall's end pole,
                // which `Ring::walls` joins to the first rail.
                let last = points.len() - 1;
                if points[0].distance(points[last]) > tol.confusion() {
                    ogeom_bail!(Construction, "a ring of the sweep profile does not close");
                }
                points[last] = points[0];
                let end = curves.len() - 1;
                let pole = curves[end].control_points().len() - 1;
                let (snapped, shift) = with_pole(&curves[end], pole, points[0], tol)?;
                section.snap = section.snap.max(shift);
                curves[end] = snapped;
                if round.is_none() {
                    // About a vertex, so a lever arm of the ring's distance
                    // from the spine cannot magnify roundoff past its area.
                    area = points
                        .windows(2)
                        .map(|w| (w[0] - points[0]).cross(w[1] - points[0]).dot(t))
                        .sum();
                }
            }
            // The walls carry the ring's trace on the start plane, so that
            // is what must not touch itself.
            let flat_points: Vec<Point> = points.iter().map(|&p| p - t * (p - at).dot(t)).collect();
            if round.is_none() && !simple(&flat_points, t, closed, tol) {
                ogeom_bail!(Construction, "self-intersection of the sweep profile");
            }
            if closed {
                if area.abs() <= tol.confusion().powi(2) {
                    ogeom_bail!(Construction, "degenerate sweep profile area");
                }
                if (area > 0.0) != (index == 0) {
                    curves.reverse();
                    for c in &mut curves {
                        *c = reversed(c)?;
                    }
                }
            }
            if closed {
                outlines.push(round.unwrap_or_else(|| {
                    Outline::Polygon(points.iter().map(|&p| flat(p)).collect())
                }));
            }
            section.rings.push(Ring { curves, closed });
        }
        nested(&outlines, tol.confusion())?;
        Ok(section)
    }

    pub fn build(&self, model: &mut Model, fit: &Fit, tol: Tolerances) -> OgeomResult<Shape> {
        let mut knots = Vec::with_capacity(fit.poses.len() + 4);
        knots.push(0.0);
        for &b in &fit.breaks {
            knots.extend([b; 3]);
        }
        knots.push(1.0);
        let knots = KnotVector::new(knots, 3)?;
        let mut faces = Vec::new();
        let mut bottom = Vec::new();
        let mut top = Vec::new();
        for ring in &self.rings {
            let (lo, hi) = ring.walls(model, fit, &knots, &mut faces, tol)?;
            bottom.push(lo);
            top.push(hi);
        }
        if !self.rings[0].closed {
            return model.add_shell(&faces);
        }
        let cap = |model: &mut Model, pose: Pose, rings: &[Vec<Shape>]| -> OgeomResult<Shape> {
            let frame = Frame::new(
                pose.p,
                Direction::new(pose.x.cross(pose.y), tol)?,
                Direction::new(pose.x, tol)?,
                tol,
            )?;
            let plane = PlaneSurface::new(Plane::new(frame));
            Ok(make_face_with_pcurves(model, plane.into(), rings, tol)?.shape)
        };
        faces.push(cap(model, fit.poses[0], &bottom)?.reversed());
        faces.push(cap(model, fit.poses[fit.poses.len() - 1], &top)?);
        // Ring winding and positive advance fix the orientation, including
        // the tunnel walls. No volume estimate is needed to pick a side.
        let shell = model.add_shell(&faces)?;
        model.add_solid(&[shell])
    }
}

impl Ring {
    fn walls(
        &self,
        model: &mut Model,
        fit: &Fit,
        knots: &KnotVector,
        faces: &mut Vec<Shape>,
        tol: Tolerances,
    ) -> OgeomResult<(Vec<Shape>, Vec<Shape>)> {
        let start = fit.poses[0];
        let xy = |p: Point| ((p - start.p).dot(start.x), (p - start.p).dot(start.y));
        let rail = |model: &mut Model, p: Point| -> OgeomResult<(Shape, Shape, Shape)> {
            let uv = xy(p);
            let control = fit.poses.iter().map(|pose| pose.apply(uv)).collect();
            let path = BSplineCurve::new(knots.clone(), control, tol)?;
            let edge = make_edge(model, path.into(), (0.0, 1.0), tol)?.shape;
            let Some((a, b)) = edge_vertices(model, &edge)? else {
                ogeom_bail!(Construction, "sweep rail has no ends");
            };
            Ok((edge, a, b))
        };
        let first = rail(model, self.curves[0].control_points()[0].point())?;
        let mut left = first.clone();
        let mut bottom = Vec::with_capacity(self.curves.len());
        let mut top = Vec::with_capacity(self.curves.len());
        for (i, c) in self.curves.iter().enumerate() {
            let control = c.control_points();
            let right = if self.closed && i + 1 == self.curves.len() {
                first.clone()
            } else {
                rail(model, control[control.len() - 1].point())?
            };
            let mut net = Vec::with_capacity(control.len() * fit.poses.len());
            for w in control {
                let uv = xy(w.point());
                for pose in &fit.poses {
                    net.push(Weighted::new(pose.apply(uv), w.weight, tol)?);
                }
            }
            // Weights are constant down each column: at every spine
            // parameter this is exactly the affine image of the section.
            let grid = ControlGrid::new(net, control.len(), fit.poses.len())?;
            let s = BSplineSurface::rational(c.knots().clone(), knots.clone(), grid)?;
            let u = c.domain();
            let v = (0.0, 1.0);
            let lo = make_edge_between(
                model,
                s.iso_v_curve(v.0, tol)?.into(),
                u,
                &left.1,
                &right.1,
                tol,
            )?
            .shape;
            let hi = make_edge_between(
                model,
                s.iso_v_curve(v.1, tol)?.into(),
                u,
                &left.2,
                &right.2,
                tol,
            )?
            .shape;
            let id = model.geometry_mut().add_surface(s.into());
            let row = |y| {
                Line2d::over(Axis2::new(Point2::new(0.0, y), Direction2::X), u.0, u.1)
                    .map(Into::into)
            };
            let column = |x| {
                Line2d::over(Axis2::new(Point2::new(x, 0.0), Direction2::Y), v.0, v.1)
                    .map(Into::into)
            };
            attach_pcurve(model, &lo, row(v.0)?, id, Location::identity(), u)?;
            attach_pcurve(model, &hi, row(v.1)?, id, Location::identity(), u)?;
            if left.0.is_same(&right.0) {
                // The wire walks the rail forward at u1 and back at u0.
                attach_seam(
                    model,
                    &left.0,
                    column(u.1)?,
                    column(u.0)?,
                    id,
                    Location::identity(),
                    v,
                )?;
            } else {
                attach_pcurve(model, &left.0, column(u.0)?, id, Location::identity(), v)?;
                attach_pcurve(model, &right.0, column(u.1)?, id, Location::identity(), v)?;
            }
            let wire = make_wire(
                model,
                &[
                    lo.clone(),
                    right.0.clone(),
                    hi.reversed(),
                    left.0.reversed(),
                ],
                tol,
            )?
            .shape;
            faces.push(make_face_on(model, id, &[wire], tol)?.shape);
            bottom.push(lo);
            top.push(hi);
            left = right;
        }
        Ok((bottom, top))
    }
}
