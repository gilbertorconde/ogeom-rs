//! Which way a file's trimmed and offset cones state their trims, told from
//! the file's own geometry ([`ConeTrims::Detect`](super::ConeTrims::Detect)).
//!
//! The two ways differ only in a cone's chart `v` under trims and offsets:
//! read along the generator it is the stated `v` times the cosine of the
//! half angle, along the axis the stated `v` itself. An edge's curve in
//! space reads the same either way. So an edge on such a cone that states
//! a space curve and a chart curve tells the two apart: read the right way,
//! the chart curve lifted through the surface stays within the edge's
//! tolerance of the space curve over the whole range, the two matched at
//! the same fraction of their ranges, as the reader matches them elsewhere.
//! An edge at an apex states no space curve, and is held to its vertex.
//!
//! # The bound over a range
//!
//! `D(s)` is the space curve less the lifted chart at chart parameter `s`.
//! Any evaluation of `D` shows that it reaches at least that far: a chart
//! is taken to leave its curve where one is past [`PAST`] times the
//! tolerance. That it stays within the tolerance is shown over the whole
//! range from the forms themselves, never from samples. The range is cut
//! where the chart is a line (a line chart, or each span of a spline of
//! degree one) and at the knots where a spline loses its first derivative,
//! and each stretch is bounded by the first of these that applies:
//!
//! - A line along `v` lifts to a ruling, affine in its parameter on a cone,
//!   and on an offset of one within a nappe. Against a straight space curve
//!   `D` is affine, so its greatest is at an end of the stretch.
//! - A line along `u` lifts to a circle at a height, `m + cos u P0 + sin u
//!   P90`, read off the surface at three angles. Against a space circle,
//!   whose angle is affine in the chart's parameter, or a point, `D` is
//!   `A + cos t B + sin t C` plus what the two angular rates part by, at
//!   most `|A|`, plus the largest singular value of `[B C]`, plus that part.
//! - Otherwise `D` on a cut `[a, b]` is the line between its values at the
//!   ends, no longer than the longer end, plus at most `(b - a)^2 / 8` times
//!   a bound on `|D''|`. The chain rule bounds `|D''|` term by term: the
//!   space curve's second derivative (nought for a line, the radius of a
//!   circle, the major radius of an ellipse, a polynomial spline's second
//!   hodograph), the chart's first two (a line's direction, a polynomial
//!   spline's hodographs), and the cone's second partials, `rho` along `u`
//!   and the tangent of the half angle across, `rho` affine in `v` and so
//!   largest at an end of the chart's `v` range (each hodograph bounds its
//!   derivative by its control points' hull). The cuts are made finer, to
//!   [`BUDGET`]; a stretch no cut clears, or a form not named here, tells
//!   nothing.
//!
//! The kernel's evaluations are trusted to a rounding: each bound adds a
//! thousand units of rounding on the size of the points it compares.
//!
//! # Deciding
//!
//! One writer wrote a file, so one way serves it whole. Where the two ways
//! read every stated point (each chart over its edge's range, and the
//! window of a face on a trimmed cone that has no wire) within the
//! tolerance read at, or the file has no trimmed or offset cone, there is
//! nothing to decide, and the file is read as the format states it. A
//! cone's window under a face with wires does not decide: the wires bound
//! the face, and a bound `2e100` leaves open is the carrier's own end,
//! which neither way moves. Otherwise the way the edges fit is read
//! ([`decide`]), and the file is refused by name where an edge fits neither
//! way, edges rule out one each, or no edge rules either out and is shown
//! to fit the other: edges that state no space curve, chart curves that
//! are neither lines nor polynomial splines, and tolerances wide enough
//! that both ways fit all tell nothing. Placements need no telling apart:
//! each edge is weighed in its face's frame, and a placement that scales a
//! charted cone is refused by the reader before this.

use std::borrow::Cow;

use ogeom_core::{FastMap, FastSet, OgeomResult, Tolerances, ogeom_bail};
use ogeom_geom::{
    Curve, Curve2d as _, Curve3d as _, OffsetSurface, PlanarCurve, Surface as _, SurfaceGeometry,
};
use ogeom_math::{Cone, Point, Transform, Vector};
use ogeom_topo::{
    EdgeData, EdgeRepr, Model, NodeData, Shape, ShapeType, SurfaceId, explore_unique,
};

use super::{Along, ConeTrimsBy, ConeTrimsRead, Numbering, read_along};

/// The most evaluations a stretch of an edge is bounded with, each way.
const BUDGET: u32 = 1 << 16;

/// How many times its tolerance an edge's curves must be shown apart for
/// its chart to leave its curve. A writer measures an edge's tolerance at
/// samples and may state a hair less than the curves part by between
/// them; a cone read the wrong way misses by its trims' stretch, far more.
const PAST: f64 = 2.0;

/// Read a file the way its trimmed and offset cones' geometry fits.
pub(super) fn read_detecting(
    text: &str,
    tol: Tolerances,
) -> OgeomResult<(Model, Shape, Numbering, ConeTrimsRead)> {
    // Read as the format states it first. A file that reads only the other
    // way may still be that way's, which its edges must then show.
    let (read, along, refused) = match read_along(text, tol, Along::Ruling) {
        Ok(read) => (read, Along::Ruling, None),
        Err(error) => match read_along(text, tol, Along::Axis) {
            Ok(read) => (read, Along::Axis, Some(error)),
            Err(_) => return Err(error),
        },
    };
    let (model, shape, numbering) = read;
    let (wanted, cones, by) = match judge(&model, &shape, &numbering, along, tol)? {
        Verdict::Format { cones } => (Along::Ruling, cones, ConeTrimsBy::Format),
        Verdict::Fits(way) => (way, true, ConeTrimsBy::Edges),
    };
    let report = ConeTrimsRead {
        along: wanted.named(),
        cones,
        by,
    };
    if wanted == along {
        return Ok((model, shape, numbering, report));
    }
    if let Some(error) = refused {
        return Err(error);
    }
    let (model, shape, numbering) = read_along(text, tol, wanted)?;
    Ok((model, shape, numbering, report))
}

/// Whether `root` has a face on a trimmed or an offset cone.
pub(super) fn holds_cones(model: &Model, root: &Shape) -> OgeomResult<bool> {
    for face in explore_unique(model, root, ShapeType::Face)? {
        if let Some(NodeData::Face(data)) = model.node(&face).map(|n| n.data())
            && model
                .geometry()
                .surface(data.surface)
                .and_then(wrapped_cone)
                .is_some()
        {
            return Ok(true);
        }
    }
    Ok(false)
}

/// What a file's geometry says about its cone trims.
enum Verdict {
    /// Nothing to decide: read as the format states it.
    Format { cones: bool },
    /// Its edges fit this way and leave the other.
    Fits(Along),
}

/// A chart curve on a trimmed or an offset cone, with what it is held to.
struct Item<'a> {
    /// Its edge's place in the file's numbering, counted from one.
    edge: usize,
    /// The edge's curve in space, or its vertex for an edge at an apex.
    space: Option<Space<'a>>,
    chart: &'a PlanarCurve,
    range: (f64, f64),
    on: SurfaceId,
    cone: ConeInfo,
    /// Where the edge's curve sits in the face's frame.
    moved: Transform,
    allowed: f64,
}

/// An edge's curve in space over its range, in the edge's frame, or the
/// point it stands for: in the edge's frame as read from it, in the
/// face's as an [`Item`] holds it.
#[derive(Clone, Copy)]
enum Space<'a> {
    Curve(&'a Curve, (f64, f64)),
    Point(Point),
}

/// Weigh the file read `along` against the other way of reading it.
fn judge(
    model: &Model,
    root: &Shape,
    numbering: &Numbering,
    along: Along,
    tol: Tolerances,
) -> OgeomResult<Verdict> {
    let mut cones = false;
    // How far apart the two readings put the same stated point.
    let mut gap = 0.0_f64;
    for face in explore_unique(model, root, ShapeType::Face)? {
        let Some(NodeData::Face(data)) = model.node(&face).map(|n| n.data()) else {
            continue;
        };
        let Some(surface) = model.geometry().surface(data.surface) else {
            continue;
        };
        let Some(cone) = wrapped_cone(surface) else {
            continue;
        };
        cones = true;
        // A face with no wire is its surface's window, read further or
        // nearer as the trims are; a face with wires is bounded by them.
        if model.children_of(&face)?.is_empty() {
            let (lo, hi) = stated_heights(surface);
            for v in [lo, hi].into_iter().flatten() {
                gap = gap.max(cone.apart(v.abs(), along));
            }
        }
    }

    let mut numbers = FastMap::default();
    for (at, edge) in numbering.edges.iter().enumerate() {
        numbers.entry(edge.node()).or_insert(at + 1);
    }
    let mut seen = FastSet::default();
    let mut items = Vec::new();
    for edge in explore_unique(model, root, ShapeType::Edge)? {
        if !seen.insert(edge.node()) {
            continue;
        }
        let Some(data) = model.node(&edge).and_then(|n| n.data().as_edge()) else {
            continue;
        };
        let on_cone = |surface: SurfaceId| model.geometry().surface(surface).and_then(wrapped_cone);
        if !data.representations.iter().any(|r| match r {
            EdgeRepr::PCurve { surface, .. } | EdgeRepr::Seam { surface, .. } => {
                on_cone(*surface).is_some()
            }
            _ => false,
        }) {
            continue;
        }
        let number = numbers.get(&edge.node()).copied().unwrap_or(0);
        let space = space_of(model, &edge, data)?;
        let allowed = data.tolerance.get().max(tol.confusion());
        for representation in &data.representations {
            let (charts, range, surface) = match representation {
                EdgeRepr::PCurve {
                    curve,
                    range,
                    surface,
                    ..
                } => ([Some(*curve), None], *range, *surface),
                EdgeRepr::Seam {
                    forward,
                    reversed,
                    range,
                    surface,
                    ..
                } => ([Some(*forward), Some(*reversed)], *range, *surface),
                _ => continue,
            };
            let Some(cone) = on_cone(surface) else {
                continue;
            };
            cones = true;
            let moved = representation
                .location()
                .map_or(Ok(Transform::IDENTITY), |l| l.composed(model.datums()))?;
            for chart in charts.into_iter().flatten() {
                let Some(geometry) = model.geometry().pcurve(chart) else {
                    ogeom_bail!(Dangling, "a chart curve is not in the model");
                };
                let reach = pieces(geometry, range).map_or(f64::INFINITY, |pieces| {
                    pieces
                        .iter()
                        .map(|p| p.bounds.v_lo.abs().max(p.bounds.v_hi.abs()))
                        .fold(0.0, f64::max)
                });
                gap = gap.max(cone.apart(reach, along));
                items.push(Item {
                    edge: number,
                    space: match space {
                        Some(Space::Point(p)) => Some(Space::Point(moved.apply(p))),
                        other => other,
                    },
                    chart: geometry,
                    range,
                    on: surface,
                    cone,
                    moved,
                    allowed,
                });
            }
        }
    }
    if !cones {
        return Ok(Verdict::Format { cones: false });
    }
    if gap <= tol.confusion() {
        return Ok(Verdict::Format { cones: true });
    }

    // Each chart weighed both ways: as read, and stretched along `v` to
    // the other reading, on the surface with its trims taken off, which
    // the other reading's window would hold.
    let mut bare = FastMap::default();
    for item in &items {
        if item.space.is_some() && !bare.contains_key(&item.on) {
            let Some(surface) = model.geometry().surface(item.on) else {
                ogeom_bail!(Dangling, "a face's surface is not in the model");
            };
            bare.insert(item.on, untrimmed(surface)?);
        }
    }
    let mut weighed = Vec::with_capacity(items.len());
    for item in &items {
        let (Some(space), Some(surface)) = (item.space, bare.get(&item.on)) else {
            continue;
        };
        let other = item
            .chart
            .stretched(1.0, item.cone.other_scale(along), tol)
            .ok();
        let (own, other) = (Some(Cow::Borrowed(item.chart)), other.map(Cow::Owned));
        let charts = match along {
            Along::Ruling => [own, other],
            Along::Axis => [other, own],
        };
        weighed.push(Weighed {
            item,
            space,
            surface,
            charts,
        });
    }
    decide(&weighed, gap, tol)
}

/// A chart curve on a cone with what it is weighed against: its edge's
/// curve in space, the surface without its trims, and the chart read each
/// way, along the ruling then along the axis (`None` where it has no
/// image the other way).
struct Weighed<'a> {
    item: &'a Item<'a>,
    space: Space<'a>,
    surface: &'a SurfaceGeometry,
    charts: [Option<Cow<'a, PlanarCurve>>; 2],
}

impl Weighed<'_> {
    /// Whether the chart read `way` is shown to leave its edge's curve:
    /// `|D|` evaluated at the ends of each stretch past [`PAST`] times the
    /// tolerance.
    fn leaves(&self, way: Along, tol: Tolerances) -> bool {
        self.chart(way).is_some_and(|chart| {
            reach(self.item, self.space, chart, self.surface, false, tol)
                .is_some_and(|(_, lower)| lower > PAST * self.item.allowed)
        })
    }

    /// Whether the chart read `way` is shown to stay within the edge's
    /// tolerance of its curve over the whole range, and whether it is shown
    /// to leave it, at the ends of its stretches or between.
    fn weighed(&self, way: Along, tol: Tolerances) -> (bool, bool) {
        self.chart(way)
            .and_then(|chart| reach(self.item, self.space, chart, self.surface, true, tol))
            .map_or((false, false), |(upper, lower)| {
                (upper <= self.item.allowed, lower > PAST * self.item.allowed)
            })
    }

    fn chart(&self, way: Along) -> Option<&PlanarCurve> {
        let at = match way {
            Along::Ruling => 0,
            Along::Axis => 1,
        };
        self.charts[at].as_deref()
    }
}

/// The way the file's edges tell, or the refusal that says why they do
/// not.
///
/// An edge that leaves its chart curve one way rules that way out. Each
/// is first weighed at the ends of its stretches alone, which shows most
/// that leave; the way left standing is then weighed over every edge's
/// whole range. It is the file's once one edge that rules the other out
/// is shown to fit it, and no edge is shown to leave it. Neither way is
/// where an edge leaves both, or edges rule out one each, and none where
/// no edge rules either out or none that does fits the other.
fn decide(weighed: &[Weighed<'_>], gap: f64, tol: Tolerances) -> OgeomResult<Verdict> {
    const ASK: &str = "read it with `ConeTrims::Ruling` or `ConeTrims::Axis`";
    let neither = |edge: usize| -> OgeomResult<Verdict> {
        ogeom_bail!(
            Construction,
            "edge {edge} lies on a trimmed or an offset cone, and its curve \
             in space leaves its chart curve whether the cone's trims are \
             read along the generator or along the axis; {ASK}"
        )
    };
    let disagree = |along_axis: usize, along_ruling: usize| -> OgeomResult<Verdict> {
        ogeom_bail!(
            Construction,
            "edges on trimmed or offset cones disagree on which way the \
             cones' trims run: edge {along_axis} leaves its chart curve read \
             along the generator, edge {along_ruling} read along the axis; {ASK}"
        )
    };
    let mut left = Vec::with_capacity(weighed.len());
    for w in weighed {
        let (ruling, axis) = (w.leaves(Along::Ruling, tol), w.leaves(Along::Axis, tol));
        if ruling && axis {
            return neither(w.item.edge);
        }
        left.push((ruling, axis));
    }
    let first = |way: Along| {
        weighed
            .iter()
            .zip(&left)
            .find(|(_, (ruling, axis))| match way {
                Along::Ruling => *ruling,
                Along::Axis => *axis,
            })
            .map(|(w, _)| w.item.edge)
    };
    let (standing, ruled_out, first_out) = match (first(Along::Ruling), first(Along::Axis)) {
        (Some(along_axis), Some(along_ruling)) => return disagree(along_axis, along_ruling),
        (None, Some(edge)) => (Along::Ruling, Along::Axis, edge),
        (Some(edge), None) => (Along::Axis, Along::Ruling, edge),
        (None, None) => ogeom_bail!(
            Construction,
            "the file's trimmed or offset cones read up to {gap:.3e} apart \
                 with their trims along the generator and along the axis, and \
                 no edge on one is shown to leave its chart curve either way, so \
                 the file does not tell which way they run; {ASK}"
        ),
    };
    let mut told = false;
    for (w, (ruling, axis)) in weighed.iter().zip(&left) {
        let out = match ruled_out {
            Along::Ruling => *ruling,
            Along::Axis => *axis,
        };
        let (fits, leaves) = w.weighed(standing, tol);
        match (leaves, out) {
            (true, true) => return neither(w.item.edge),
            (true, false) => {
                return match standing {
                    Along::Ruling => disagree(first_out, w.item.edge),
                    Along::Axis => disagree(w.item.edge, first_out),
                };
            }
            _ => told |= fits && out,
        }
    }
    if told {
        return Ok(Verdict::Fits(standing));
    }
    let (named, other) = match standing {
        Along::Ruling => ("generator", "axis"),
        Along::Axis => ("axis", "generator"),
    };
    ogeom_bail!(
        Construction,
        "edges on trimmed or offset cones leave their chart curves read along \
         the {other}, and none of them is shown to fit its chart curve read \
         along the {named} over its whole range, so the file does not tell \
         which way the cones' trims run; {ASK}"
    )
}

/// An edge's curve in space over its range; for an edge at an apex,
/// which states none, the point its vertex stands at in the edge's frame.
fn space_of<'a>(
    model: &'a Model,
    edge: &Shape,
    data: &'a EdgeData,
) -> OgeomResult<Option<Space<'a>>> {
    if let Some(EdgeRepr::Curve3d { curve, range, .. }) = data.curve3d() {
        let Some(geometry) = model.geometry().curve(*curve) else {
            ogeom_bail!(Dangling, "an edge's curve is not in the model");
        };
        return Ok(Some(Space::Curve(geometry, *range)));
    }
    if !data.degenerate {
        return Ok(None);
    }
    for vertex in model.children_of(&Shape::of(edge.node()))? {
        if let Some(NodeData::Vertex(at)) = model.node(&vertex).map(|n| n.data()) {
            let placed = vertex.location().composed(model.datums())?;
            return Ok(Some(Space::Point(placed.apply(at.point))));
        }
    }
    Ok(None)
}

/// What a bound needs of a trimmed or an offset cone.
#[derive(Clone, Copy)]
struct ConeInfo {
    cone: Cone,
    /// The offsets' distances, summed by size.
    reach: f64,
    offset: bool,
    cos: f64,
    tan: f64,
}

impl ConeInfo {
    /// What `v` read `along` is multiplied by, read the other way.
    fn other_scale(&self, along: Along) -> f64 {
        match along {
            Along::Ruling => 1.0 / self.cos,
            Along::Axis => self.cos,
        }
    }

    /// How far apart the two readings put a point stated at `v`, read
    /// `along`, as large as `v` is: both on one ruling, `v` apart by its
    /// difference from the other reading's, and a step in `v` the secant
    /// of the half angle along the ruling.
    fn apart(&self, v: f64, along: Along) -> f64 {
        if v == 0.0 {
            return 0.0;
        }
        v * (1.0 - self.other_scale(along)).abs() / self.cos
    }

    /// The largest size of the radius `rho` over `v` in `[lo, hi]`, plus
    /// what the offsets reach: affine in `v`, so largest at an end. `None`
    /// for an offset whose range meets the apex, where it is not smooth.
    fn radius_over(&self, lo: f64, hi: f64) -> Option<f64> {
        let (a, b) = (self.cone.radius_at(lo), self.cone.radius_at(hi));
        if self.offset && (a * b <= 0.0 || !a.is_finite() || !b.is_finite()) {
            return None;
        }
        Some(a.abs().max(b.abs()) + self.reach)
    }
}

/// The cone under a trim or an offset, `None` for a bare cone, whose
/// chart runs along its ruling in every file, or for anything else.
fn wrapped_cone(surface: &SurfaceGeometry) -> Option<ConeInfo> {
    fn within(surface: &SurfaceGeometry, reach: f64, offset: bool) -> Option<ConeInfo> {
        match surface {
            SurfaceGeometry::Cone(c) => {
                let cone = c.cone();
                let (sin, cos) = cone.half_angle().sin_cos();
                Some(ConeInfo {
                    cone,
                    reach,
                    offset,
                    cos,
                    tan: (sin / cos).abs(),
                })
            }
            SurfaceGeometry::Trimmed(t) => within(t.basis(), reach, offset),
            SurfaceGeometry::Offset(o) => within(o.basis(), reach + o.distance().abs(), true),
            _ => None,
        }
    }
    match surface {
        SurfaceGeometry::Trimmed(t) => within(t.basis(), 0.0, false),
        SurfaceGeometry::Offset(o) => within(o.basis(), o.distance().abs(), true),
        _ => None,
    }
}

/// The surface with its trims taken off: the same point at every
/// parameter, over the cone's own window.
fn untrimmed(surface: &SurfaceGeometry) -> OgeomResult<SurfaceGeometry> {
    Ok(match surface {
        SurfaceGeometry::Trimmed(t) => untrimmed(t.basis())?,
        SurfaceGeometry::Offset(o) => SurfaceGeometry::Offset(Box::new(OffsetSurface::new(
            untrimmed(o.basis())?,
            o.distance(),
        )?)),
        other => other.clone(),
    })
}

/// The `v` bounds a trim states over its surface, low then high; `None`
/// where none does, the window there the carrier's own end, which both
/// readings share. A trim's bound is stated where it is not its basis's:
/// the reader holds a carrier a float clear of a bound stated over it.
fn stated_heights(surface: &SurfaceGeometry) -> (Option<f64>, Option<f64>) {
    match surface {
        SurfaceGeometry::Trimmed(t) => {
            let ((_, (lo, hi)), (_, (a, b))) = (t.domain(), t.basis().domain());
            let below = stated_heights(t.basis());
            (
                if lo == a { below.0 } else { Some(lo) },
                if hi == b { below.1 } else { Some(hi) },
            )
        }
        SurfaceGeometry::Offset(o) => stated_heights(o.basis()),
        _ => (None, None),
    }
}

// --- the bound over an edge --------------------------------------------------

/// What a chart is over a stretch of its parameter.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Kind {
    /// A line along `v`: a ruling lifted.
    Ruling,
    /// A line along `u`: a circle at a height lifted.
    Level,
    /// Any other line.
    Slanted,
    /// A curve with a first derivative throughout.
    Smooth,
}

/// Bounds on a chart over a stretch: the sizes of its first and second
/// derivatives, `u`'s and `v`'s apart, and the range of its `v`.
#[derive(Debug, Clone, Copy)]
struct Bounds {
    u1: f64,
    v1: f64,
    u2: f64,
    v2: f64,
    v_lo: f64,
    v_hi: f64,
}

/// A stretch of a chart's parameter and what the chart is over it.
#[derive(Debug, Clone, Copy)]
struct Piece {
    lo: f64,
    hi: f64,
    kind: Kind,
    bounds: Bounds,
}

/// The chart over `(lo, hi)` cut into stretches it is a line on, or has a
/// first derivative throughout; `None` for a chart this does not bound
/// (anything but a line or a polynomial spline, or a trim of one).
fn pieces(chart: &PlanarCurve, (lo, hi): (f64, f64)) -> Option<Vec<Piece>> {
    if lo.is_nan() || hi.is_nan() || lo >= hi {
        return None;
    }
    match chart {
        PlanarCurve::Line(l) => {
            let d = l.axis().direction;
            let (a, b) = (l.axis().point_at(lo), l.axis().point_at(hi));
            let kind = if d.x() == 0.0 {
                Kind::Ruling
            } else if d.y() == 0.0 {
                Kind::Level
            } else {
                Kind::Slanted
            };
            Some(vec![Piece {
                lo,
                hi,
                kind,
                bounds: Bounds {
                    u1: d.x().abs(),
                    v1: d.y().abs(),
                    u2: 0.0,
                    v2: 0.0,
                    v_lo: a.y.min(b.y),
                    v_hi: a.y.max(b.y),
                },
            }])
        }
        PlanarCurve::Trimmed(t) if !t.is_reversed() => pieces(t.basis(), (lo, hi)),
        PlanarCurve::Trimmed(t) => {
            // Run backwards, a stretch is the basis's mirrored stretch: one
            // piece stays one piece, its derivatives' sizes unchanged.
            let (a, b) = t.domain();
            let below = pieces(t.basis(), (a + b - hi, a + b - lo))?;
            let [piece] = below.as_slice() else {
                return None;
            };
            Some(vec![Piece { lo, hi, ..*piece }])
        }
        PlanarCurve::BSpline(s) if !s.is_rational() => {
            let points: Vec<[f64; 2]> = s
                .control_points()
                .iter()
                .map(|w| [w.scaled.x / w.weight, w.scaled.y / w.weight])
                .collect();
            spline_pieces(s.knots().knots(), s.knots().degree(), &points, (lo, hi))
        }
        _ => None,
    }
}

/// A polynomial spline's chart pieces over `(lo, hi)`: cut at every knot
/// for degree one, where it is a line on each span; for higher degrees at
/// the knots it loses its first derivative at, multiplicity the degree.
fn spline_pieces(
    knots: &[f64],
    degree: usize,
    points: &[[f64; 2]],
    (lo, hi): (f64, f64),
) -> Option<Vec<Piece>> {
    if degree == 0 || points.len() <= degree {
        return None;
    }
    let mut cuts = vec![lo];
    for (at, &knot) in knots.iter().enumerate() {
        if knot > lo && knot < hi && knots.get(at + 1) != Some(&knot) {
            let multiplicity = knots[..=at]
                .iter()
                .rev()
                .take_while(|k| **k == knot)
                .count();
            if degree == 1 || multiplicity >= degree {
                cuts.push(knot);
            }
        }
    }
    cuts.push(hi);
    let mut out = Vec::with_capacity(cuts.len() - 1);
    for pair in cuts.windows(2) {
        let (a, b) = (pair[0], pair[1]);
        if degree == 1 {
            // The span holding the stretch, and its two control points.
            let span = knots.partition_point(|k| *k <= a).checked_sub(1)?;
            if knots.get(span + 1).is_none_or(|k| b > *k) {
                return None;
            }
            let (Some(p), Some(q)) = (points.get(span.checked_sub(1)?), points.get(span)) else {
                return None;
            };
            let width = knots[span + 1] - knots[span];
            // On the span the chart is the segment from `p` to `q`, so its
            // `v` over the stretch runs between its values at the ends.
            let along = |s: f64| ((s - knots[span]) / width).mul_add(q[1] - p[1], p[1]);
            let (va, vb) = (along(a), along(b));
            let kind = if p[0] == q[0] {
                Kind::Ruling
            } else if p[1] == q[1] {
                Kind::Level
            } else {
                Kind::Slanted
            };
            out.push(Piece {
                lo: a,
                hi: b,
                kind,
                bounds: Bounds {
                    u1: (q[0] - p[0]).abs() / width,
                    v1: (q[1] - p[1]).abs() / width,
                    u2: 0.0,
                    v2: 0.0,
                    v_lo: va.min(vb),
                    v_hi: va.max(vb),
                },
            });
        } else {
            let (knots, points) = near(knots, degree, points, (a, b));
            let first = hodograph(knots, degree, points, (a, b))?;
            let (v_lo, v_hi) = hull(knots, degree, points, (a, b), 1);
            out.push(Piece {
                lo: a,
                hi: b,
                kind: Kind::Smooth,
                bounds: Bounds {
                    u1: first.first[0],
                    v1: first.first[1],
                    u2: first.second[0],
                    v2: first.second[1],
                    v_lo,
                    v_hi,
                },
            });
        }
    }
    Some(out)
}

/// The control points of a spline whose basis functions can be nonzero in
/// `(a, b)`, with the knots those functions span: what bounds the spline
/// there, found without walking the rest. A basis function of a derivative
/// nonzero there lies within those of the points it is the difference of.
fn near<'a, const N: usize>(
    knots: &'a [f64],
    degree: usize,
    points: &'a [[f64; N]],
    (a, b): (f64, f64),
) -> (&'a [f64], &'a [[f64; N]]) {
    let from = knots
        .partition_point(|k| *k <= a)
        .saturating_sub(degree + 1)
        .min(points.len());
    let to = knots.partition_point(|k| *k < b).clamp(from, points.len());
    let end = (to + degree + 1).min(knots.len());
    (&knots[from.min(end)..end], &points[from..to])
}

/// Bounds on a polynomial spline's derivatives over `(a, b)`.
struct Hodograph<const N: usize> {
    /// The largest size of each coordinate of the first derivative.
    first: [f64; N],
    /// Of the second.
    second: [f64; N],
    /// The largest length of the second.
    second_length: f64,
}

/// A spline's first and second derivatives are splines whose control
/// points are the scaled differences of its own ([`ogeom_math`]'s
/// hodograph), each value within their convex hull: so bounded, at every
/// parameter of `(a, b)`, by the control points whose basis functions are
/// nonzero there. A control point whose basis function spans no knot
/// interval is nought everywhere, and passed over.
fn hodograph<const N: usize>(
    knots: &[f64],
    degree: usize,
    points: &[[f64; N]],
    (a, b): (f64, f64),
) -> Option<Hodograph<N>> {
    let p = degree;
    let order = f64::from(u32::try_from(p).ok()?);
    let meets = |from: f64, to: f64| from < to && from < b && to > a;
    let mut first = [0.0_f64; N];
    let mut q = Vec::with_capacity(points.len());
    for i in 0..points.len().saturating_sub(1) {
        let (from, to) = (*knots.get(i + 1)?, *knots.get(i + p + 1)?);
        let mut d = [0.0; N];
        if to > from {
            for k in 0..N {
                d[k] = order * (points[i + 1][k] - points[i][k]) / (to - from);
            }
            if meets(from, to) {
                for k in 0..N {
                    first[k] = first[k].max(d[k].abs());
                }
            }
        }
        q.push(d);
    }
    let mut second = [0.0_f64; N];
    let mut second_length = 0.0_f64;
    if p >= 2 {
        for i in 0..q.len().saturating_sub(1) {
            let (from, to) = (*knots.get(i + 2)?, *knots.get(i + p + 1)?);
            if !meets(from, to) {
                continue;
            }
            let mut length = 0.0;
            for k in 0..N {
                let d = (order - 1.0) * (q[i + 1][k] - q[i][k]) / (to - from);
                second[k] = second[k].max(d.abs());
                length += d * d;
            }
            second_length = second_length.max(length.sqrt());
        }
    }
    let finite = first.iter().chain(&second).all(|x| x.is_finite());
    finite.then_some(Hodograph {
        first,
        second,
        second_length,
    })
}

/// The least and greatest of coordinate `k` over the control points whose
/// basis functions are nonzero somewhere in `(a, b)`.
fn hull<const N: usize>(
    knots: &[f64],
    degree: usize,
    points: &[[f64; N]],
    (a, b): (f64, f64),
    k: usize,
) -> (f64, f64) {
    let mut range = (f64::INFINITY, f64::NEG_INFINITY);
    for (i, point) in points.iter().enumerate() {
        let (Some(&from), Some(&to)) = (knots.get(i), knots.get(i + degree + 1)) else {
            continue;
        };
        if from < to && from < b && to > a {
            range = (range.0.min(point[k]), range.1.max(point[k]));
        }
    }
    range
}

/// A space curve's form over `(a, b)`: a bound on the size of its second
/// derivative, and the parameters inside where it loses its first; `None`
/// for a curve this does not bound.
fn curve_form(curve: &Curve, (a, b): (f64, f64)) -> Option<(f64, Vec<f64>)> {
    match curve {
        Curve::Line(_) => Some((0.0, Vec::new())),
        Curve::Circle(c) => Some((c.circle().radius(), Vec::new())),
        Curve::Ellipse(e) => Some((e.ellipse().major_radius(), Vec::new())),
        Curve::BSpline(s) if !s.is_rational() => {
            let points: Vec<[f64; 3]> = s
                .control_points()
                .iter()
                .map(|w| {
                    let p = w.scaled.to_vector() * (1.0 / w.weight);
                    [p.x, p.y, p.z]
                })
                .collect();
            let (knots, degree) = (s.knots().knots(), s.degree());
            let mut breaks = Vec::new();
            for (at, &knot) in knots.iter().enumerate() {
                if knot > a && knot < b && knots.get(at + 1) != Some(&knot) {
                    let multiplicity = knots[..=at]
                        .iter()
                        .rev()
                        .take_while(|k| **k == knot)
                        .count();
                    if multiplicity >= degree {
                        breaks.push(knot);
                    }
                }
            }
            let bound = if degree >= 2 {
                hodograph(knots, degree, &points, (a, b))?.second_length
            } else {
                0.0
            };
            Some((bound, breaks))
        }
        Curve::Trimmed(t) if !t.is_reversed() => curve_form(t.basis(), (a, b)),
        Curve::Trimmed(t) => {
            let (lo, hi) = t.domain();
            let (bound, breaks) = curve_form(t.basis(), (lo + hi - b, lo + hi - a))?;
            breaks.is_empty().then_some((bound, Vec::new()))
        }
        _ => None,
    }
}

/// A curve affine in its parameter: a line, or a trim of one.
fn affine(curve: &Curve) -> bool {
    match curve {
        Curve::Line(_) => true,
        Curve::Trimmed(t) => affine(t.basis()),
        _ => false,
    }
}

/// A circle as `c + cos(alpha t + beta) q0 + sin(alpha t + beta) q90`
/// in its parameter `t`, `alpha` one or minus one.
fn circular(curve: &Curve) -> Option<(Point, Vector, Vector, f64, f64)> {
    match curve {
        Curve::Circle(c) => {
            let circle = c.circle();
            let (frame, r) = (circle.frame(), circle.radius());
            let alpha = if c.is_reversed() { -1.0 } else { 1.0 };
            Some((
                circle.centre(),
                frame.x().vector() * r,
                frame.y().vector() * r,
                alpha,
                0.0,
            ))
        }
        Curve::Trimmed(t) => {
            let (c, q0, q90, alpha, beta) = circular(t.basis())?;
            if t.is_reversed() {
                let (lo, hi) = t.domain();
                Some((c, q0, q90, -alpha, alpha.mul_add(lo + hi, beta)))
            } else {
                Some((c, q0, q90, alpha, beta))
            }
        }
        _ => None,
    }
}

/// An upper bound on `|D|` over the edge's range, infinite where none is
/// shown or `whole` does not ask for one, and a lower one, the most an
/// evaluation of it reached.
fn reach(
    item: &Item<'_>,
    space: Space<'_>,
    chart: &PlanarCurve,
    surface: &SurfaceGeometry,
    whole: bool,
    tol: Tolerances,
) -> Option<(f64, f64)> {
    let (p0, p1) = item.range;
    // The space curve's parameter at the chart's: the same fraction of
    // each range.
    type Map = Box<dyn Fn(f64) -> f64>;
    let (curve, rate, same, map): (Option<&Curve>, f64, bool, Map) = match space {
        Space::Curve(curve, (r0, r1)) if (r0, r1) == (p0, p1) => {
            (Some(curve), 1.0, true, Box::new(|s| s))
        }
        Space::Curve(curve, (r0, r1)) => {
            let rate = (r1 - r0) / (p1 - p0);
            (
                Some(curve),
                rate,
                false,
                Box::new(move |s| (s - p0).mul_add(rate, r0)),
            )
        }
        Space::Point(_) => (None, 0.0, true, Box::new(|s| s)),
    };
    if !rate.is_finite() {
        return None;
    }
    let at = |s: f64| -> Option<(Point, Point)> {
        let here = match (space, curve) {
            (Space::Point(p), _) => p,
            (_, Some(c)) => item.moved.apply(c.point_at(map(s), tol).ok()?),
            _ => return None,
        };
        let uv = chart.point_at(s, tol).ok()?;
        Some((here, surface.point_at(uv.x, uv.y, tol).ok()?))
    };
    let pieces = pieces(chart, item.range)?;
    // A space curve's own breaks cut the stretches too, where its parameter
    // is the chart's to the digit; elsewhere a break would fall between.
    let (second, breaks) = match curve {
        Some(c) => {
            let (r0, r1) = (map(p0), map(p1));
            let form = curve_form(c, (r0.min(r1), r0.max(r1)));
            match form {
                Some((bound, breaks)) if breaks.is_empty() || same => (Some(bound), breaks),
                Some(_) | None => (None, Vec::new()),
            }
        }
        None => (Some(0.0), Vec::new()),
    };
    let mut cut = Vec::with_capacity(pieces.len() + breaks.len());
    for piece in pieces {
        let mut lo = piece.lo;
        for &b in breaks.iter().filter(|b| **b > piece.lo && **b < piece.hi) {
            cut.push(Piece { lo, hi: b, ..piece });
            lo = b;
        }
        cut.push(Piece { lo, ..piece });
    }

    let scale = item.moved.scale_factor().abs();
    let (mut upper, mut lower) = (0.0_f64, 0.0_f64);
    for piece in &cut {
        let (a, b) = (at(piece.lo)?, at(piece.hi)?);
        let size = [a.0, a.1, b.0, b.1]
            .iter()
            .map(|p| p.to_vector().magnitude())
            .fold(1.0, f64::max);
        let slack = 1e3 * f64::EPSILON * size;
        let (start, end) = ((a.0 - a.1).magnitude(), (b.0 - b.1).magnitude());
        let ends = start.max(end);
        lower = lower.max(ends - slack);
        // A gap that is no number shows nothing, and `max` passes it over.
        if !whole || !start.is_finite() || !end.is_finite() {
            upper = f64::INFINITY;
            continue;
        }
        let bound = match piece.kind {
            Kind::Ruling
                if curve.is_none_or(affine)
                    && (!item.cone.offset
                        || item
                            .cone
                            .radius_over(piece.bounds.v_lo, piece.bounds.v_hi)
                            .is_some()) =>
            {
                // Affine against affine: greatest at an end.
                Some(ends + slack)
            }
            Kind::Level => {
                level(item, space, chart, surface, piece, rate, &map, tol).map(|b| b + slack)
            }
            _ => None,
        };
        let bound = match bound {
            Some(bound) => bound,
            None => {
                let Some(second) = second else {
                    upper = f64::INFINITY;
                    continue;
                };
                let (bound, most) = taylor(item, piece, second * scale * rate * rate, &at, slack);
                lower = lower.max(most);
                bound
            }
        };
        upper = if bound.is_nan() {
            f64::INFINITY
        } else {
            upper.max(bound)
        };
    }
    Some((upper, lower))
}

/// The bound on `|D|` over a stretch where the chart is a line along `u`,
/// a circle at a height lifted, against a space circle or a point.
#[allow(clippy::too_many_arguments)]
fn level(
    item: &Item<'_>,
    space: Space<'_>,
    chart: &PlanarCurve,
    surface: &SurfaceGeometry,
    piece: &Piece,
    rate: f64,
    map: &dyn Fn(f64) -> f64,
    tol: Tolerances,
) -> Option<f64> {
    use core::f64::consts::{FRAC_PI_2, PI};
    let (start, end) = (
        chart.point_at(piece.lo, tol).ok()?,
        chart.point_at(piece.hi, tol).ok()?,
    );
    let h = start.y;
    let lifted = |u: f64| surface.point_at(u, h, tol).ok();
    // At a height a cone, or an offset of one, is the circle `m + cos u
    // p0 + sin u p90`: read off at three angles, and held to a fourth.
    let (s0, s180, s90) = (lifted(0.0)?, lifted(PI)?, lifted(FRAC_PI_2)?);
    let m = s0 + (s180 - s0) * 0.5;
    let (p0, p90) = (s0 - m, s90 - m);
    let ring = |u: f64| p0 * u.cos() + p90 * u.sin();
    let width = p0.magnitude().hypot(p90.magnitude());
    let check = 1e-10 * (1.0 + m.to_vector().magnitude() + width);
    if (lifted(start.x)? - (m + ring(start.x))).magnitude() > check {
        return None;
    }
    let u_rate = (end.x - start.x) / (piece.hi - piece.lo);
    let (c, q0, q90, theta_a, theta_rate) = match space {
        Space::Point(p) => return Some((p - m).magnitude() + width),
        Space::Curve(curve, _) => {
            let (c, q0, q90, alpha, beta) = circular(curve)?;
            let (c, q0, q90) = (
                item.moved.apply(c),
                item.moved.apply_vector(q0),
                item.moved.apply_vector(q90),
            );
            let theta_a = alpha.mul_add(map(piece.lo), beta);
            let here = c + q0 * theta_a.cos() + q90 * theta_a.sin();
            let stated = item.moved.apply(curve.point_at(map(piece.lo), tol).ok()?);
            let size = c.to_vector().magnitude() + q0.magnitude() + q90.magnitude();
            if (here - stated).magnitude() > 1e-10 * (1.0 + size) {
                return None;
            }
            (c, q0, q90, theta_a, alpha * rate)
        }
    };
    // `u = sign theta + phi + e`, `e` what the two rates part by over the
    // stretch, which moves the lifted point by at most `|e|` times the
    // ring's speed, at most `width`.
    let sign = if (u_rate - theta_rate).abs() <= (u_rate + theta_rate).abs() {
        1.0
    } else {
        -1.0
    };
    let parted = (u_rate - sign * theta_rate).abs() * (piece.hi - piece.lo);
    let phi = start.x - sign * theta_a;
    let (sin, cos) = phi.sin_cos();
    let a = c - m;
    let b = q0 - (p0 * cos + p90 * sin);
    let cc = q90 - (p90 * cos - p0 * sin) * sign;
    let (bb, bc, ccc) = (b.dot(b), b.dot(cc), cc.dot(cc));
    let half = 0.5 * (bb - ccc);
    let largest = (0.5 * (bb + ccc) + half.hypot(bc)).max(0.0).sqrt();
    Some(a.magnitude() + largest + parted * width)
}

/// The bound on `|D|` over a stretch from `|D''|`: on each cut `[a, b]`,
/// `D` is the line between its ends plus at most `(b - a)^2 / 8` times the
/// bound, and the line is no longer than its longer end. The cuts are made
/// even, as many as the bound asks to clear the tolerance at half of it,
/// then twice and four times as many, to [`BUDGET`]. Returns the bound,
/// infinite where none clears, and the most `|D|` reached at a cut.
fn taylor(
    item: &Item<'_>,
    piece: &Piece,
    space_second: f64,
    at: &dyn Fn(f64) -> Option<(Point, Point)>,
    slack: f64,
) -> (f64, f64) {
    let bounds = piece.bounds;
    let Some(rho) = item.cone.radius_over(bounds.v_lo, bounds.v_hi) else {
        return (f64::INFINITY, 0.0);
    };
    let lifted_second = rho.mul_add(
        bounds.u1 * bounds.u1 + bounds.u2,
        2.0 * item.cone.tan * bounds.u1 * bounds.v1,
    ) + bounds.v2 / item.cone.cos;
    let second = space_second + lifted_second;
    let width = piece.hi - piece.lo;
    if !second.is_finite() {
        return (f64::INFINITY, 0.0);
    }
    let wanted = width * (second / (4.0 * item.allowed)).sqrt();
    let mut cuts: u32 = 1;
    while f64::from(cuts) < wanted && cuts < BUDGET {
        cuts *= 2;
    }
    let mut most = 0.0_f64;
    while cuts <= BUDGET {
        let step = width / f64::from(cuts);
        let error = step * step * second / 8.0;
        let mut bound = 0.0_f64;
        let mut before: Option<f64> = None;
        for k in 0..=cuts {
            let s = if k == cuts {
                piece.hi
            } else {
                f64::from(k).mul_add(step, piece.lo)
            };
            let Some((here, lifted)) = at(s) else {
                return (f64::INFINITY, most);
            };
            let d = (here - lifted).magnitude();
            if !d.is_finite() {
                return (f64::INFINITY, most);
            }
            most = most.max(d - slack);
            if let Some(last) = before {
                bound = bound.max(last.max(d) + error + slack);
            }
            before = Some(d);
        }
        if bound <= item.allowed || most > item.allowed {
            return (bound, most);
        }
        cuts *= 2;
    }
    (f64::INFINITY, most)
}
