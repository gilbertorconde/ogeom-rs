//! Splitting a face along curves: edges lying on it, or dropped onto it
//! along its normals or along a direction.
//!
//! Each curve is first given its trace in the face's chart: its own pcurve
//! where it carries one on the surface, the exact or fitted one where it
//! lies on the surface, or, for a projection, the curve through its landed
//! points fitted together with their chart positions, so curve and trace
//! share a parameter. A trace leaving the face's window of a chart that
//! wraps round (it repeats, or its two sides are one line of points) is cut
//! there and brought back by a period, and the pieces of all the curves are
//! chained end to end into paths.
//!
//! Each path is then cut where it meets the face's boundary, and each
//! stretch of it inside the face divides the face it runs through: a
//! stretch from one point of a boundary loop to another point of the same
//! loop cuts that loop in two, and a path closing on itself inside the face
//! cuts out the region it encloses, leaving a hole in the rest. A closed
//! path that meets the boundary is walked from a meeting, so it is a
//! stretch from the boundary to the boundary. Stretches are cut one at a
//! time, so a later path meets the pieces of the earlier ones as boundary
//! and may end on them.
//!
//! The boundary edges a stretch ends on are cut there in every face that
//! holds them, so the rest of the shape stays joined to the pieces. Pieces
//! a piece of the face's own seam parts are joined again into one face,
//! whose boundary jumps a period where it crosses the seam.

use std::rc::Rc;

use ogeom_core::{FastMap, FastSet};

use ogeom_algo::{Built, edge_vertices, project_on_surface, project_on_surface_from};
use ogeom_core::{OgeomResult, Tolerance, Tolerances, ogeom_bail, ogeom_err};
use ogeom_geom::{
    Curve, Curve2d as _, Curve3d as _, PlanarCurve, Surface as _, SurfaceGeometry,
    Transformable as _,
};
use ogeom_math::{Direction, Point, Point2, Transform2, Vector2};
use ogeom_topo::{
    EdgeData, EdgeRepr, Location, Model, NodeData, PCurveId, Shape, ShapeType, SurfaceId, TShapeId,
    VertexData, explore_unique,
};

use crate::Reshape;
use crate::divide::{
    Bounds, Occurrence, bounded_natural, chart_bounds, edge_data, face_data, forward, inside,
    placed_baked, rings, signed_area, split_edge, vertex_point,
};

/// How the curves to split along reach the face.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Projection {
    /// The curves lie on the face's surface already.
    OnFace,
    /// Each point of a curve is taken to its nearest point on the surface.
    AlongNormals,
    /// Each point of a curve is carried along the direction, either way,
    /// to where it meets the surface.
    Along(Direction),
}

/// Cut `face` of `shape` along `edges` and rebuild `shape` around the
/// pieces.
///
/// `edges` are edges, or wires and compounds of them, taken onto the face
/// as `projection` says; curves meeting end to end are followed as one.
/// Every stretch of a curve inside the face must run from the face's
/// boundary to its boundary, the boundary including the stretches cut
/// before it, or close on itself inside the face; a curve that runs past
/// the face is cut where it leaves it. A stretch running along the face's
/// boundary, or along a stretch cut before it, divides nothing and is
/// passed over, as a stretch outside the face is; an entry of `edges` all
/// of whose stretches are passed over misses the face. Of two curves
/// running along each other, the one cut first divides the face. The
/// pieces share the new edges, and the boundary edges a cut ends on are
/// cut there in every face that holds them. A region a seam of the face
/// runs through is one piece, its boundary crossing the seam; a closed
/// curve round the face cuts the seam once, where it crosses it. A face
/// given on its own comes back as a shell of its pieces.
///
/// The history records `face` modified into its pieces and each edge in
/// `edges` generating the edges cut along it.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction), by
/// reason, where `face` is not a face of `shape`, no edge is given, an edge
/// asked to lie on the face does not, a curve or its projection misses the
/// face (it lies outside the face or along its boundary), a curve ends
/// inside the face, or runs from one boundary loop of it to another.
pub fn split_face(
    model: &mut Model,
    shape: &Shape,
    face: &Shape,
    edges: &[Shape],
    projection: Projection,
    tol: Tolerances,
) -> OgeomResult<Built> {
    Ok(split(
        model,
        shape,
        face,
        edges,
        projection,
        SplitOptions::default(),
        false,
        tol,
    )?
    .built)
}

/// What [`split_face_with`] does beyond [`split_face`].
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct SplitOptions {
    /// Leave out a curve that misses the face, instead of refusing the
    /// split, and list it in [`Split::missed`]. Off by default.
    ///
    /// A curve misses where, after the projection, none of it lands on the
    /// face's surface, or its trace there neither crosses the face nor
    /// closes inside it: it lies outside the face's boundary, only touches
    /// it at a point, or runs along it (a boundary edge already divides
    /// the face there). A curve asked to lie on the face that does not
    /// still refuses the split.
    ///
    /// Projected along a direction, a curve whose bound, swept along the
    /// direction both ways, misses the surface's bound is known to land
    /// nowhere and is left out without being projected. Laid on the face,
    /// a curve carrying its own trace on the face's surface whose bound in
    /// the chart stands clear of the face's, every period's copy of it,
    /// is known to miss and is left out without being traced. A trace on
    /// another cylinder, cone, sphere, torus or extrusion that is the
    /// face's surface with its chart turned, run backwards or shifted (the
    /// other half of a drum extruded from two arcs) is carried into the
    /// face's chart first.
    pub skip_misses: bool,
}

/// A split by [`split_face_with`]: the rebuilt shape, the curves left out,
/// and which closed curves each piece lies inside.
#[derive(Clone, Debug)]
pub struct Split {
    /// The rebuilt shape and its history, as [`split_face`] returns them.
    pub built: Built,
    /// The indices into `edges` of the entries that cut nothing, in
    /// increasing order. Empty unless [`SplitOptions::skip_misses`] is set.
    pub missed: Vec<usize>,
    /// Each piece of the face, once, with the closed curves it lies inside.
    pub pieces: Vec<PieceOrigin>,
}

/// A piece of a split face and the closed curves it lies inside.
#[derive(Clone, Debug)]
pub struct PieceOrigin {
    /// The piece, as it stands in [`Split::built`].
    pub piece: Shape,
    /// The indices into `edges` of the closed curves whose region on the
    /// face's surface holds the piece, in increasing order.
    ///
    /// An entry of `edges` is a closed curve where its own curves chain
    /// into one path that lands on the surface whole and closes there in
    /// the face's chart. Its region is the part of the chart it encloses.
    /// A path that runs past the surface's parameter window (over a
    /// cylinder's rim) and lands whole on the surface carried on past it
    /// counts as landing whole: a cylinder's, a cone's (up to its apex) or
    /// an extrusion's height is carried on along its generators, a plane's
    /// window on across the plane. What lands past the window bounds
    /// nothing on the face, as a curve run past the edge of a plane face
    /// bounds nothing on it.
    /// A path closing only round a period of the surface (a circle round a
    /// drum, or round a sphere's pole) or through a pole encloses nothing
    /// in the chart, and is listed for no piece. Curves from several
    /// entries that only close together are not a closed curve. A closed
    /// curve that misses the face but encloses it is listed for every
    /// piece.
    pub inside_of: Vec<usize>,
}

/// [`split_face`] with [`SplitOptions`], reporting the curves that missed
/// and which closed curves each piece lies inside.
///
/// With `options.skip_misses`, a curve that misses the face is left out
/// and listed in [`Split::missed`]; where every curve misses, the face is
/// returned whole, held in a shell where given alone, as the one piece.
///
/// # Errors
///
/// As [`split_face`], except that a curve that misses the face is no error
/// where `options.skip_misses` is set.
pub fn split_face_with(
    model: &mut Model,
    shape: &Shape,
    face: &Shape,
    edges: &[Shape],
    projection: Projection,
    options: SplitOptions,
    tol: Tolerances,
) -> OgeomResult<Split> {
    split(model, shape, face, edges, projection, options, true, tol)
}

#[expect(
    clippy::too_many_arguments,
    reason = "split_face_with's inputs, and whether to place the pieces"
)]
#[expect(clippy::too_many_lines, reason = "one cut loop")]
fn split(
    model: &mut Model,
    shape: &Shape,
    face: &Shape,
    edges: &[Shape],
    projection: Projection,
    options: SplitOptions,
    origins: bool,
    tol: Tolerances,
) -> OgeomResult<Split> {
    if model.kind_of(face)? != ShapeType::Face {
        ogeom_bail!(Construction, "only a face can be split along curves");
    }
    if !explore_unique(model, shape, ShapeType::Face)?
        .iter()
        .any(|f| f.node() == face.node())
    {
        ogeom_bail!(Construction, "the face to split is not a face of the shape");
    }
    // The surface the caller's face stands on: an edge laid on the face
    // before the shape is baked carries its trace on this one.
    let given_surface = face_data(model, face)?.surface;
    // Each edge to cut along, with the entry of `edges` it came from.
    let mut sources: Vec<(Shape, usize)> = Vec::new();
    for (i, given) in edges.iter().enumerate() {
        for edge in explore_unique(model, given, ShapeType::Edge)? {
            if !edge_data(model, &edge)?.degenerate {
                sources.push((edge, i));
            }
        }
    }
    if sources.is_empty() {
        ogeom_bail!(Construction, "a face is split along at least one edge");
    }

    // A face given alone is held in a shell, so its pieces have a home.
    let root = if model.kind_of(shape)? == ShapeType::Face {
        model.add_shell(std::slice::from_ref(shape))?
    } else {
        shape.clone()
    };
    let start = placed_baked(model, &root, tol)?;
    let mut current = Built::new(start.shape.clone(), start.history);
    let Some(mut target) = current.history.trace(face).first().cloned() else {
        ogeom_bail!(Construction, "the face to split is lost in its placement");
    };
    if face_data(model, &target)?.natural_restriction {
        let Some(bounded) = bounded_natural(model, &target, tol)? else {
            ogeom_bail!(
                Construction,
                "a face covering an unbounded surface has no boundary to cut to"
            );
        };
        let mut reshape = Reshape::new();
        reshape.replace(&forward(&target), bounded.clone());
        let next = reshape.apply(model, &current.shape)?;
        current = Built::new(next.shape, current.history.then(&next.history));
        target = bounded;
    }
    let data = face_data(model, &target)?;
    let Some(surface) = model.geometry().surface(data.surface).cloned() else {
        ogeom_bail!(Dangling, "surface is not in this model");
    };
    ogeom_algo::build::trimmed_where_bare(model, &target, tol)?;
    let window = chart_bounds(&rings(model, &forward(&target), data.surface, tol)?, tol);
    // The caller's face's surface, where baking and trimming made the face
    // a copy of it: its chart may be the face's.
    let given = (given_surface != data.surface && face.location().is_identity())
        .then(|| model.geometry().surface(given_surface).cloned())
        .flatten()
        .map(|g| (given_surface, g));

    let mut segments: Vec<Segment> = Vec::new();
    // Each entry's traces before they are brought into the face's window,
    // and whether every edge of it landed whole.
    let mut traces: Vec<Vec<Segment>> = vec![Vec::new(); edges.len()];
    let mut whole_entry: Vec<bool> = vec![true; edges.len()];
    for (source, i) in &sources {
        // A curve no line along the projection carries onto the surface's
        // bound lands nowhere: it is the miss projecting it would find.
        if options.skip_misses && !may_land(model, source, &surface, projection, tol)? {
            whole_entry[*i] = false;
            continue;
        }
        // A curve laid on the surface whose own trace there stands clear
        // of the face in the chart cuts nothing, and encloses nothing of it.
        if options.skip_misses
            && projection == Projection::OnFace
            && chart_clear(
                model,
                source,
                (data.surface, &surface),
                given.as_ref().map(|(id, g)| (*id, g)),
                window,
                tol,
            )?
        {
            whole_entry[*i] = false;
            continue;
        }
        let (found, whole) = segments_of(model, source, &surface, data.surface, projection, tol)?;
        whole_entry[*i] &= whole;
        if found.is_empty() {
            if options.skip_misses {
                continue;
            }
            ogeom_bail!(Construction, "the projection of an edge misses the face");
        }
        if origins {
            traces[*i].extend(found.iter().cloned());
        }
        for segment in found {
            segments.extend(unfold(segment, &surface, window, tol)?);
        }
    }
    let mut cutters = chain(segments, &surface, tol)?;
    if origins {
        // An entry that lands only in part is traced again whole on the
        // surface carried on past its window, where it has a continuation.
        for (i, trace) in traces.iter_mut().enumerate() {
            if whole_entry[i] || trace.is_empty() {
                continue;
            }
            let mut again = Vec::new();
            for (source, _) in sources.iter().filter(|(_, j)| *j == i) {
                match continued_trace(model, source, &surface, data.surface, projection, tol)? {
                    Some(found) => again.extend(found),
                    None => {
                        again.clear();
                        break;
                    }
                }
            }
            if !again.is_empty() {
                *trace = again;
            }
        }
    }

    let mut targets: Vec<Shape> = vec![target];
    // Each face's chart, read once: the cuts below only add nodes and
    // geometry and widen tolerances, never editing a node's children, an
    // edge's traces or a curve, so a face node has one chart.
    let mut charts: FastMap<(TShapeId, Location), Chart> = FastMap::default();
    let mut traversals = Traversals::default();
    let mut cut_from: FastSet<TShapeId> = FastSet::default();
    let mut pending: Vec<usize> = (0..cutters.len()).collect();
    loop {
        let mut progressed = false;
        let mut held: Vec<usize> = Vec::new();
        for &k in &pending {
            let dangling = loop {
                let mut found = None;
                let mut dangling = false;
                for face in &targets {
                    let key = (face.node(), face.location().clone());
                    if !charts.contains_key(&key) {
                        let chart = chart_of(model, face, &mut traversals, tol)?;
                        charts.insert(key.clone(), chart);
                    }
                    match next_stretch(model, &charts[&key], &cutters[k], &surface, tol)? {
                        Found::Nothing => {}
                        Found::Dangling => dangling = true,
                        Found::Rebase(t) => {
                            found = Some(Next::Rebase(t));
                            break;
                        }
                        Found::Cut(stretch) => {
                            found = Some(Next::Cut(face.clone(), Box::new(stretch)));
                            break;
                        }
                    }
                }
                let (face, stretch) = match found {
                    None => break dangling,
                    Some(Next::Rebase(t)) => {
                        cutters[k] = cutters[k].rebased(t, tol)?;
                        continue;
                    }
                    Some(Next::Cut(face, stretch)) => (face, *stretch),
                };
                let chart = &charts[&(face.node(), face.location().clone())];
                let made = cut(model, &face, chart, &cutters[k], &stretch, tol)?;
                let mut step = made.reshape.apply(model, &current.shape)?;
                for (source, edge) in &made.edges {
                    step.history.generate(source, edge.clone());
                    cut_from.insert(source.node());
                }
                let mut next_targets = Vec::new();
                for t in &targets {
                    next_targets.extend(step.history.trace(t).iter().cloned());
                }
                targets = next_targets;
                for cutter in &mut cutters {
                    for (old, pieces) in &made.splits {
                        if cutter.own.remove(old) {
                            cutter.own.extend(pieces.iter().map(Shape::node));
                        }
                    }
                }
                cutters[k]
                    .own
                    .extend(made.edges.iter().map(|(_, e)| e.node()));
                cutters[k].consumed.push(stretch.span);
                current = Built::new(step.shape, current.history.then(&step.history));
                progressed = true;
            };
            if dangling {
                held.push(k);
            }
        }
        if held.is_empty() {
            break;
        }
        if !progressed {
            ogeom_bail!(
                Construction,
                "a curve to split along ends inside the face; it must run from \
                 boundary to boundary"
            );
        }
        pending = held;
    }
    // A miss is judged by entry of `edges`, not by path: a trace the
    // window's period lines cut into two paths (one crossing the face, one
    // a period off beside it) crosses the face if either does.
    let missed: Vec<usize> = (0..edges.len())
        .filter(|&i| {
            !sources
                .iter()
                .any(|(e, j)| *j == i && cut_from.contains(&e.node()))
        })
        .collect();
    if !missed.is_empty() && !options.skip_misses {
        ogeom_bail!(
            Construction,
            "a curve to split along does not cross the face"
        );
    }
    let (current, joined) = join_across_seams(model, current, &targets, data.surface, tol)?;
    // A cut lands on the face's surface through a fitted pcurve where no
    // closed form projects it (a circle dropped onto a drum along the
    // normals), and the fit stands off its edge between its samples: every
    // edge the split made states what its pcurves measure along it. The
    // shape's own edges are the caller's, and are left as they were.
    let held: ogeom_core::FastSet<_> = explore_unique(model, shape, ShapeType::Edge)?
        .iter()
        .map(Shape::node)
        .collect();
    let made: Vec<Shape> = explore_unique(model, &current.shape, ShapeType::Edge)?
        .into_iter()
        .filter(|e| !held.contains(&e.node()))
        .collect();
    ogeom_algo::state_pcurve_gaps_of(model, &made, tol)?;

    let pieces = if origins {
        origins_of(model, &targets, &joined, traces, &surface, tol)?
    } else {
        Vec::new()
    };
    Ok(Split {
        built: current,
        missed,
        pieces,
    })
}

/// Each piece with the closed curves it lies inside: `pieces` the faces
/// cut, `joined` the face each of them stands in after the join across
/// seams, and `traces` each entry's traces on the surface.
fn origins_of(
    model: &Model,
    pieces: &[Shape],
    joined: &[Shape],
    traces: Vec<Vec<Segment>>,
    surface: &SurfaceGeometry,
    tol: Tolerances,
) -> OgeomResult<Vec<PieceOrigin>> {
    const SAMPLES: usize = 64;
    let (pu, pv) = periods(surface, tol);
    let mut loops: Vec<(usize, Vec<Point2>)> = Vec::new();
    for (i, segments) in traces.into_iter().enumerate() {
        if segments.is_empty() {
            continue;
        }
        // Joined in space, then each trace moved by whole periods to start
        // where the one before it ends.
        let paths = chain_across(segments, (0.0, 0.0), tol)?;
        let [path] = paths.as_slice() else {
            continue;
        };
        if !path.closed {
            continue;
        }
        let turns = |gap: f64, period: f64| {
            if period > 0.0 {
                (gap / period).round() * period
            } else {
                0.0
            }
        };
        // The jumps left once whole periods are taken out: a trace through a
        // pole jumps along the pole's row, and encloses nothing.
        let mut jumps: Vec<f64> = Vec::with_capacity(path.path.len());
        let mut walk: Vec<Segment> = Vec::with_capacity(path.path.len());
        for segment in &path.path {
            let segment = match walk.last() {
                Some(last) => {
                    let gap = last.chart(1.0, tol)? - segment.chart(0.0, tol)?;
                    let by = Vector2::new(turns(gap.x, pu), turns(gap.y, pv));
                    jumps.push((gap - by).magnitude());
                    segment.clone().shifted(by, tol)?
                }
                None => segment.clone(),
            };
            walk.push(segment);
        }
        let (Some(first), Some(last)) = (walk.first(), walk.last()) else {
            continue;
        };
        let gap = last.chart(1.0, tol)? - first.chart(0.0, tol)?;
        if turns(gap.x, pu) != 0.0 || turns(gap.y, pv) != 0.0 {
            continue;
        }
        jumps.push(gap.magnitude());
        let mut ring = Vec::with_capacity(walk.len() * SAMPLES);
        for segment in &walk {
            for s in 0..SAMPLES {
                #[expect(clippy::cast_precision_loss, reason = "a sample index")]
                ring.push(segment.chart(s as f64 / SAMPLES as f64, tol)?);
            }
        }
        let (mut lo, mut hi) = (ring[0], ring[0]);
        for p in &ring {
            lo = Point2::new(lo.x.min(p.x), lo.y.min(p.y));
            hi = Point2::new(hi.x.max(p.x), hi.y.max(p.y));
        }
        let size = (hi - lo).magnitude();
        if jumps.iter().any(|&j| j > 1e-3 * size) {
            continue;
        }
        loops.push((i, ring));
    }
    // The copies of a chart point a period or two over, where the surface
    // repeats: a loop's trace may stand in another copy of the window.
    let shifts = |period: f64| -> Vec<f64> {
        if period > 0.0 {
            (-2..=2).map(|k| f64::from(k) * period).collect()
        } else {
            vec![0.0]
        }
    };
    let (su, sv) = (shifts(pu), shifts(pv));
    let mut out: Vec<PieceOrigin> = Vec::new();
    for (piece, standing) in pieces.iter().zip(joined) {
        let chart = chart_of(model, piece, &mut Traversals::default(), tol)?;
        let Some(at) = interior_point(&chart.outlines) else {
            ogeom_bail!(Construction, "a piece of the split face encloses no area");
        };
        let inside_of: Vec<usize> = loops
            .iter()
            .filter(|(_, ring)| {
                su.iter().any(|&du| {
                    sv.iter().any(|&dv| {
                        inside(
                            std::slice::from_ref(ring),
                            Point2::new(at.x + du, at.y + dv),
                        )
                    })
                })
            })
            .map(|(i, _)| *i)
            .collect();
        match out.iter_mut().find(|o| o.piece.node() == standing.node()) {
            Some(o) => {
                for i in inside_of {
                    if !o.inside_of.contains(&i) {
                        o.inside_of.push(i);
                    }
                }
                o.inside_of.sort_unstable();
            }
            None => out.push(PieceOrigin {
                piece: standing.clone(),
                inside_of,
            }),
        }
    }
    Ok(out)
}

/// A chart point well inside the region `rings` bound by even-odd: the
/// middle of the widest span inside along a few lines across it.
fn interior_point(rings: &[Vec<Point2>]) -> Option<Point2> {
    const LINES: usize = 16;
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for p in rings.iter().flatten() {
        lo = lo.min(p.y);
        hi = hi.max(p.y);
    }
    if hi.partial_cmp(&lo) != Some(core::cmp::Ordering::Greater) {
        return None;
    }
    let mut best: Option<(f64, Point2)> = None;
    for k in 0..LINES {
        // Off the even fractions, so a line seldom runs through a sample.
        #[expect(clippy::cast_precision_loss, reason = "a line index")]
        let y = (hi - lo).mul_add((k as f64 + 0.5 + 0.0731) / (LINES as f64 + 0.2), lo);
        let mut xs: Vec<f64> = Vec::new();
        for ring in rings {
            let n = ring.len();
            for i in 0..n {
                let (a, b) = (ring[i], ring[(i + 1) % n]);
                if (a.y > y) != (b.y > y) {
                    xs.push(a.x + (y - a.y) / (b.y - a.y) * (b.x - a.x));
                }
            }
        }
        xs.sort_by(f64::total_cmp);
        for &[a, b] in xs.as_chunks::<2>().0 {
            if best.is_none_or(|(w, _)| b - a > w) {
                best = Some((b - a, Point2::new(f64::midpoint(a, b), y)));
            }
        }
    }
    best.map(|(_, p)| p)
}

/// What the search for a path's next stretch turned up.
enum Next {
    Rebase(f64),
    Cut(Shape, Box<Planned>),
}

// --- paths ---------------------------------------------------------------------

/// A piece of a path: a curve over a range of its parameter, with its trace
/// on the surface at the same parameter.
#[derive(Debug, Clone)]
struct Segment {
    /// The edge it came from.
    source: Shape,
    curve: Curve,
    pcurve: PlanarCurve,
    /// The range it spans, increasing.
    range: (f64, f64),
    /// Whether the path walks it from `range.1` to `range.0`.
    backwards: bool,
    /// How far the curve and the surface along its trace part.
    tolerance: f64,
}

impl Segment {
    /// The curve's parameter a fraction `f` along the walk.
    fn local(&self, f: f64) -> f64 {
        let (a, b) = if self.backwards {
            (self.range.1, self.range.0)
        } else {
            self.range
        };
        (b - a).mul_add(f, a)
    }

    fn chart(&self, f: f64, tol: Tolerances) -> OgeomResult<Point2> {
        self.pcurve.point_at(self.local(f), tol)
    }

    fn point(&self, f: f64, tol: Tolerances) -> OgeomResult<Point> {
        self.curve.point_at(self.local(f), tol)
    }

    /// The part between fractions `f0 < f1` of the walk.
    fn part(&self, f0: f64, f1: f64) -> Self {
        let (a, b) = (self.local(f0), self.local(f1));
        Self {
            range: (a.min(b), a.max(b)),
            ..self.clone()
        }
    }

    fn reversed(mut self) -> Self {
        self.backwards = !self.backwards;
        self
    }

    /// The segment with its trace moved across the chart by `by`.
    fn shifted(mut self, by: Vector2, tol: Tolerances) -> OgeomResult<Self> {
        if by.x != 0.0 || by.y != 0.0 {
            self.pcurve = self.pcurve.transformed(&Transform2::translation(by), tol)?;
        }
        Ok(self)
    }
}

/// A path to cut along: segments end to end, walked by a parameter that
/// runs from `k` to `k + 1` along segment `k`.
struct Cutter {
    path: Vec<Segment>,
    closed: bool,
    /// The edges already cut along it: its own stretches, never a boundary
    /// it crosses.
    own: FastSet<TShapeId>,
    /// The parameter spans already cut.
    consumed: Vec<(f64, f64)>,
    /// The path's samples, read once: they depend on the path alone.
    track: std::cell::OnceCell<Track>,
}

/// A path sampled for its meetings with a boundary.
struct Track {
    /// The parameter and chart point of each sample.
    points: Vec<(f64, Point2)>,
    /// Each span between samples as [`ChartBox::of_segment`] draws it.
    spans: Vec<ChartBox>,
    /// The union of each run of [`TRACK_RUN`] spans.
    runs: Vec<ChartBox>,
    /// The union of them all.
    whole: ChartBox,
}

/// Samples a path takes along each of its segments, and spans to a run.
const TRACK_RUN: usize = 128;

impl Cutter {
    #[expect(clippy::cast_precision_loss, reason = "a segment count")]
    fn range(&self) -> (f64, f64) {
        (0.0, self.path.len() as f64)
    }

    /// The segment the parameter `t` falls in, and how far along it.
    fn locate(&self, t: f64) -> (&Segment, f64) {
        #[expect(
            clippy::cast_possible_truncation,
            clippy::cast_sign_loss,
            reason = "a parameter clamped to the segment count"
        )]
        let k = (t.floor().max(0.0) as usize).min(self.path.len() - 1);
        #[expect(clippy::cast_precision_loss, reason = "a segment index")]
        let f = t - k as f64;
        (&self.path[k], f)
    }

    fn chart(&self, t: f64, tol: Tolerances) -> OgeomResult<Point2> {
        let (s, f) = self.locate(t);
        s.chart(f, tol)
    }

    fn point(&self, t: f64, tol: Tolerances) -> OgeomResult<Point> {
        let (s, f) = self.locate(t);
        s.point(f, tol)
    }

    /// The trace's derivative by the path's parameter.
    fn chart_d1(&self, t: f64, tol: Tolerances) -> OgeomResult<Vector2> {
        let (s, f) = self.locate(t);
        let rate = if s.backwards {
            s.range.0 - s.range.1
        } else {
            s.range.1 - s.range.0
        };
        Ok(s.pcurve.d1_at(s.local(f), tol)? * rate)
    }

    /// The path's samples for [`meetings`]. A pair of spans whose boxes
    /// are apart does not cross (see [`segments_cross`]), nor does any
    /// pair under two unions apart, so the unions let those pairs be
    /// passed over without changing what is found or its order.
    fn track(&self, tol: Tolerances) -> OgeomResult<&Track> {
        if let Some(track) = self.track.get() {
            return Ok(track);
        }
        let (lo, hi) = self.range();
        let samples = TRACK_RUN * self.path.len();
        let points: Vec<(f64, Point2)> = (0..=samples)
            .map(|i| {
                #[expect(clippy::cast_precision_loss, reason = "a sample index")]
                let t = (hi - lo).mul_add(i as f64 / samples as f64, lo);
                Ok((t, self.chart(t, tol)?))
            })
            .collect::<OgeomResult<_>>()?;
        let spans: Vec<ChartBox> = points
            .windows(2)
            .map(|w| ChartBox::of_segment(w[0].1, w[1].1))
            .collect();
        let runs: Vec<ChartBox> = spans
            .chunks(TRACK_RUN)
            .map(|run| run.iter().copied().fold(ChartBox::EMPTY, ChartBox::union))
            .collect();
        let whole = runs.iter().copied().fold(ChartBox::EMPTY, ChartBox::union);
        Ok(self.track.get_or_init(|| Track {
            points,
            spans,
            runs,
            whole,
        }))
    }

    fn tolerance(&self) -> f64 {
        self.path.iter().map(|s| s.tolerance).fold(0.0, f64::max)
    }

    fn resolution(&self, tol: Tolerances) -> f64 {
        (self.range().1 - self.range().0) * 1e-9 + tol.parametric()
    }

    fn is_consumed(&self, a: f64, b: f64) -> bool {
        let mid = 0.5 * (a + b);
        self.consumed.iter().any(|(lo, hi)| mid > *lo && mid < *hi)
    }

    /// The closed path walked from `t` round to `t`, open.
    fn rebased(&self, t: f64, tol: Tolerances) -> OgeomResult<Self> {
        #[expect(
            clippy::cast_possible_truncation,
            clippy::cast_sign_loss,
            reason = "a parameter clamped to the segment count"
        )]
        let k = (t.floor().max(0.0) as usize).min(self.path.len() - 1);
        #[expect(clippy::cast_precision_loss, reason = "a segment index")]
        let f = t - k as f64;
        let eps = self.resolution(tol);
        let mut path = Vec::with_capacity(self.path.len() + 1);
        if f < 1.0 - eps {
            path.push(self.path[k].part(f, 1.0));
        }
        path.extend(self.path[k + 1..].iter().cloned());
        path.extend(self.path[..k].iter().cloned());
        if f > eps {
            path.push(self.path[k].part(0.0, f));
        }
        Ok(Self {
            path,
            closed: false,
            own: FastSet::default(),
            consumed: Vec::new(),
            track: std::cell::OnceCell::new(),
        })
    }
}

/// Whether any point of `edge` may land on `surface` along `projection`:
/// `false` only where the edge's bound, swept along the projection's
/// direction both ways, misses the surface's bound, so no line through a
/// point of the edge meets the surface. Projected along the normals, or
/// where either bound cannot be drawn, it may.
fn may_land(
    model: &Model,
    edge: &Shape,
    surface: &SurfaceGeometry,
    projection: Projection,
    tol: Tolerances,
) -> OgeomResult<bool> {
    let Projection::Along(direction) = projection else {
        return Ok(true);
    };
    let Ok(target) = ogeom_algo::surface_bounds(surface, tol) else {
        return Ok(true);
    };
    let curve = ogeom_algo::shape_bounds(model, edge, tol)?;
    let margin = tol.confusion();
    let (Some(lo), Some(hi), Some(clo), Some(chi)) = (
        target.expanded(margin).low(),
        target.expanded(margin).high(),
        curve.expanded(margin).low(),
        curve.expanded(margin).high(),
    ) else {
        return Ok(true);
    };
    // The offsets `t d` carrying some point of the edge's box into the
    // surface's are those in the box of differences, `[lo - chi, hi - clo]`
    // on each axis: some `t` must fall in all three slabs.
    let d = direction.vector();
    let (mut first, mut last) = (f64::NEG_INFINITY, f64::INFINITY);
    for (low, high, along) in [
        (lo.x - chi.x, hi.x - clo.x, d.x),
        (lo.y - chi.y, hi.y - clo.y, d.y),
        (lo.z - chi.z, hi.z - clo.z, d.z),
    ] {
        if along == 0.0 {
            if low > 0.0 || high < 0.0 {
                return Ok(false);
            }
            continue;
        }
        let (a, b) = (low / along, high / along);
        first = first.max(a.min(b));
        last = last.min(a.max(b));
    }
    Ok(first <= last)
}

/// Whether `edge`'s own trace in the face's chart stands clear of the
/// face's chart bound `window` and of every copy of it a period away: the
/// pcurve it carries, over its whole range, on the face's surface `own`;
/// or on `also` (the surface the face was copied from) where that surface
/// places the trace's and the window's corners where the face's does; or
/// on another surface that is one cylinder, cone, sphere, torus or
/// extrusion with `own`, its chart turned, run backwards or shifted
/// ([`ogeom_algo::carrier_chart_map`]), carried into `own`'s chart by that
/// map where every sample lifts there onto the edge's curve. `false` where
/// the edge carries no such trace.
///
/// The trace's bound is its samples' grown by the longest step between
/// them, which a trace not doubling back within a step stays inside; the
/// window, drawn from samples too, is grown by a hundredth of its size.
fn chart_clear(
    model: &Model,
    edge: &Shape,
    own: (SurfaceId, &SurfaceGeometry),
    also: Option<(SurfaceId, &SurfaceGeometry)>,
    window: Bounds,
    tol: Tolerances,
) -> OgeomResult<bool> {
    const STEPS: u32 = 64;
    let data = edge_data(model, edge)?;
    if !(edge.location().is_identity() && data.same_parameter()) {
        return Ok(false);
    }
    let Some(EdgeRepr::Curve3d {
        curve: curve3d,
        range,
        ..
    }) = data.curve3d()
    else {
        return Ok(false);
    };
    // Where the trace was found: on `own`, on `also`, or on another
    // surface that may be a twin of `own` with its chart turned.
    enum Laid {
        Own,
        Also,
        Twin(SurfaceId),
    }
    let found = data
        .pcurve_for(own.0, edge.location())
        .map(|f| (Laid::Own, f))
        .or_else(|| {
            also.and_then(|(id, _)| data.pcurve_for(id, edge.location()))
                .map(|f| (Laid::Also, f))
        })
        .or_else(|| {
            data.parametric_surfaces().into_iter().find_map(|id| {
                if id == own.0 || also.is_some_and(|(a, _)| a == id) {
                    return None;
                }
                data.pcurve_for(id, edge.location())
                    .map(|f| (Laid::Twin(id), f))
            })
        });
    let Some((laid, found)) = found else {
        return Ok(false);
    };
    let EdgeRepr::PCurve {
        curve, range: r, ..
    } = found
    else {
        return Ok(false);
    };
    if r != range {
        return Ok(false);
    }
    let Some(trace) = model.geometry().pcurve(*curve) else {
        return Ok(false);
    };
    let at = |k: u32| (range.1 - range.0).mul_add(f64::from(k) / f64::from(STEPS), range.0);
    let mut points = Vec::with_capacity(STEPS as usize + 1);
    for k in 0..=STEPS {
        points.push(trace.point_at(at(k), tol)?);
    }
    let step = points
        .windows(2)
        .map(|w| w[0].distance(w[1]))
        .fold(0.0, f64::max);
    let bound = |points: &[Point2]| {
        let (mut lo, mut hi) = (points[0], points[0]);
        for p in points {
            lo = Point2::new(lo.x.min(p.x), lo.y.min(p.y));
            hi = Point2::new(hi.x.max(p.x), hi.y.max(p.y));
        }
        (lo, hi)
    };
    let (mut lo, mut hi) = bound(&points);
    let surface = own.1;
    if let Laid::Twin(id) = laid {
        // The map runs each parameter one way or the other and shifts it,
        // so the trace's steps keep their lengths in `own`'s chart. Each
        // sample carried over must lift onto the edge's curve: the twin
        // may be stored where its face is placed, not where the edge is.
        let (Some(twin), Some(curve)) = (
            model.geometry().surface(id),
            model.geometry().curve(*curve3d),
        ) else {
            return Ok(false);
        };
        let Some(((flip_u, flip_v), shift)) =
            ogeom_algo::carrier_chart_map((id, twin), own, (lo, hi), tol)
        else {
            return Ok(false);
        };
        for (k, p) in (0..=STEPS).zip(points.iter_mut()) {
            *p = Point2::new(
                if flip_u { -p.x } else { p.x } + shift.x,
                if flip_v { -p.y } else { p.y } + shift.y,
            );
            let (Ok(on_curve), Ok(lifted)) =
                (curve.point_at(at(k), tol), surface.point_at(p.x, p.y, tol))
            else {
                return Ok(false);
            };
            if on_curve.distance(lifted) > tol.confusion() {
                return Ok(false);
            }
        }
        (lo, hi) = bound(&points);
    }
    if let Laid::Also = laid {
        let Some((_, other)) = also else {
            return Ok(false);
        };
        let corners = [
            (lo.x, lo.y),
            (lo.x, hi.y),
            (hi.x, lo.y),
            (hi.x, hi.y),
            (window.0.0, window.1.0),
            (window.0.0, window.1.1),
            (window.0.1, window.1.0),
            (window.0.1, window.1.1),
        ];
        for (u, v) in corners {
            let (Ok(a), Ok(b)) = (surface.point_at(u, v, tol), other.point_at(u, v, tol)) else {
                return Ok(false);
            };
            if a.distance(b) > tol.confusion() {
                return Ok(false);
            }
        }
    }
    let (pu, pv) = periods(surface, tol);
    let clear = |(a, b): (f64, f64), (w0, w1): (f64, f64), period: f64| -> bool {
        if !(w0.is_finite() && w1.is_finite() && a.is_finite() && b.is_finite()) {
            return false;
        }
        let grow = 0.01 * (w1 - w0) + tol.confusion();
        let (a, b, w0, w1) = (a - step, b + step, w0 - grow, w1 + grow);
        if period <= 0.0 {
            return b < w0 || a > w1;
        }
        if (b - a) + (w1 - w0) >= period {
            return false;
        }
        // The trace's range moved by whole periods to start in the
        // window's copy from `w0`: clear of that copy and the next.
        let k = ((a - w0) / period).floor();
        let (a, b) = (a - k * period, b - k * period);
        a > w1 && b < w0 + period
    };
    Ok(clear((lo.x, hi.x), window.0, pu) || clear((lo.y, hi.y), window.1, pv))
}

/// The surface carried on past its parameter window, where it continues in
/// closed form along a straight generator: a cylinder's or an extrusion's
/// height, a cone's up to its apex, a plane's window, each grown by
/// `reach` either way. `None` for any other surface.
fn continued(surface: &SurfaceGeometry, reach: f64) -> Option<SurfaceGeometry> {
    let ((u0, u1), (v0, v1)) = surface.domain();
    let grown = (v0 - reach, v1 + reach);
    match surface {
        SurfaceGeometry::Plane(p) => {
            ogeom_geom::PlaneSurface::over(p.plane(), (u0 - reach, u1 + reach), grown)
                .ok()
                .map(Into::into)
        }
        SurfaceGeometry::Cylinder(c) => ogeom_geom::CylinderSurface::new(c.cylinder(), grown)
            .ok()
            .map(Into::into),
        SurfaceGeometry::Cone(c) => {
            // Past the apex the cone is its other nappe, no continuation of
            // the face's sheet.
            let apex = c.apex_height();
            let (lo, hi) = if apex <= v0 {
                (grown.0.max(apex), grown.1)
            } else if apex >= v1 {
                (grown.0, grown.1.min(apex))
            } else {
                return None;
            };
            ogeom_geom::ConeSurface::new(c.cone(), (lo, hi))
                .ok()
                .map(Into::into)
        }
        SurfaceGeometry::Extrusion(e) => {
            ogeom_geom::ExtrusionSurface::over(e.curve().clone(), e.direction(), grown)
                .ok()
                .map(Into::into)
        }
        _ => None,
    }
}

/// The trace of `edge`, projected whole onto the surface carried on past
/// its window, where part of it lands beyond the window and the rest lands
/// within it: the part beyond bounds nothing on the face, as a curve run
/// past a plane face's edge bounds nothing on it, so the trace closes as
/// it would on a surface without the window. `None` where the surface has
/// no such continuation, or the edge does not land on it whole.
///
/// The continuation reaches ten times the size of the edge and the surface
/// together past the window either way.
fn continued_trace(
    model: &Model,
    edge: &Shape,
    surface: &SurfaceGeometry,
    surface_id: SurfaceId,
    projection: Projection,
    tol: Tolerances,
) -> OgeomResult<Option<Vec<Segment>>> {
    let Ok(target) = ogeom_algo::surface_bounds(surface, tol) else {
        return Ok(None);
    };
    let size = target
        .union(&ogeom_algo::shape_bounds(model, edge, tol)?)
        .diagonal();
    let Some(wider) = continued(surface, 10.0 * size) else {
        return Ok(None);
    };
    // A curve that will not land on the continuation either is no closed
    // curve on it: the trace drawn on the surface stands.
    let Ok((found, whole)) = segments_of(model, edge, &wider, surface_id, projection, tol) else {
        return Ok(None);
    };
    Ok(whole.then_some(found))
}

/// The segments `edge` gives on the surface, and whether all of it lands.
fn segments_of(
    model: &Model,
    edge: &Shape,
    surface: &SurfaceGeometry,
    surface_id: SurfaceId,
    projection: Projection,
    tol: Tolerances,
) -> OgeomResult<(Vec<Segment>, bool)> {
    let data = edge_data(model, edge)?;
    let Some(EdgeRepr::Curve3d { curve, range, .. }) = data.curve3d().cloned() else {
        ogeom_bail!(Construction, "an edge to split along has no curve in space");
    };
    let Some(geometry) = model.geometry().curve(curve).cloned() else {
        ogeom_bail!(Dangling, "curve is not in this model");
    };
    let unplaced = edge.location().is_identity();
    let geometry = if unplaced {
        geometry
    } else {
        geometry.transformed(&edge.transform(model.datums())?, tol)?
    };
    let mut out = Vec::new();
    match projection {
        Projection::OnFace => {
            let cap = data.tolerance.get().max(tol.confusion());
            let mut worst: f64 = 0.0;
            for k in 0..=32 {
                let t = (range.1 - range.0).mul_add(f64::from(k) / 32.0, range.0);
                let p = geometry.point_at(t, tol)?;
                worst = worst.max(project_on_surface(surface, p, 24, tol)?.distance);
            }
            if worst > cap {
                ogeom_bail!(
                    Construction,
                    "an edge to split along does not lie on the face: it stands \
                     {worst:.3e} off the surface; project it instead"
                );
            }
            let own = if unplaced && data.same_parameter() {
                match data.pcurve_for(surface_id, edge.location()) {
                    Some(EdgeRepr::PCurve {
                        curve, range: r, ..
                    }) if *r == range => model.geometry().pcurve(*curve).cloned(),
                    _ => None,
                }
            } else {
                None
            };
            let exact =
                own.or_else(|| ogeom_intersect::exact_pcurve_over(&geometry, range, surface, tol));
            if exact.is_none()
                && let Some(pieces) = through_poles(&geometry, range, surface, cap, tol)?
            {
                for (span, pcurve, fit) in pieces {
                    out.push(segment(
                        edge,
                        geometry.clone(),
                        pcurve,
                        span,
                        fit,
                        surface,
                        tol,
                    )?);
                }
                return Ok((out, true));
            }
            let (pcurve, fit) = match exact {
                Some(p) => (p, 0.0),
                None => {
                    let (p, error, _, off, _) =
                        ogeom_algo::pcurve_fit::fit_projected_pcurve_capped(
                            &geometry, range, surface, cap, tol,
                        )?;
                    (p, error.max(off))
                }
            };
            out.push(segment(edge, geometry, pcurve, range, fit, surface, tol)?);
        }
        Projection::AlongNormals | Projection::Along(_) => {
            let runs = landed_runs(&geometry, range, surface, projection, tol)?;
            // A run reaching both ends of the range is the whole edge.
            let whole = matches!(runs.as_slice(), [(span, _)] if *span == range);
            for (span, seed) in runs {
                out.push(projected(
                    edge, &geometry, span, seed, surface, projection, tol,
                )?);
            }
            return Ok((out, whole));
        }
    }
    Ok((out, true))
}

/// A piece of a curve: the range of its parameter, its trace, and how far
/// the trace's fit misses it.
type Piece = ((f64, f64), PlanarCurve, f64);

/// A curve on a sphere that runs through a pole, cut there into pieces,
/// each with its trace: `None` where the surface is no sphere or the curve
/// meets no pole.
///
/// A trace in the sphere's chart jumps at a pole, from the longitude the
/// curve arrives along to the one it leaves along, so no one trace follows
/// it; each piece's trace ends on the pole's row at the longitude of the
/// curve's own tangent there, and is fitted in space through the curve's
/// chart positions, continued across the chart's period, to `cap`. The
/// curve meets a pole where its nearest approach, found among samples and
/// refined by golden sections to the parameter's resolution, comes within
/// `cap` of it.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) where
/// a piece's trace cannot be fitted within `cap`; whatever the curve
/// refuses.
fn through_poles(
    curve: &Curve,
    range: (f64, f64),
    surface: &SurfaceGeometry,
    cap: f64,
    tol: Tolerances,
) -> OgeomResult<Option<Vec<Piece>>> {
    const SAMPLES: u32 = 256;
    let SurfaceGeometry::Sphere(sphere) = surface else {
        return Ok(None);
    };
    let sphere = sphere.sphere();
    let frame = sphere.frame();
    let (x, y, z) = (frame.x().vector(), frame.y().vector(), frame.z().vector());
    let half = core::f64::consts::FRAC_PI_2;
    let poles = [
        (sphere.centre() + z * sphere.radius(), half),
        (sphere.centre() - z * sphere.radius(), -half),
    ];
    let off = |t: f64| -> OgeomResult<(f64, usize)> {
        let p = curve.point_at(t, tol)?;
        let (n, s) = (p.distance(poles[0].0), p.distance(poles[1].0));
        Ok(if n <= s { (n, 0) } else { (s, 1) })
    };
    let at = |k: u32| (range.1 - range.0).mul_add(f64::from(k) / f64::from(SAMPLES), range.0);
    let distances = (0..=SAMPLES)
        .map(|k| off(at(k)).map(|d| d.0))
        .collect::<OgeomResult<Vec<_>>>()?;
    let resolution = f64::EPSILON * range.0.abs().max(range.1.abs()).max(range.1 - range.0);
    let ratio = (5.0_f64.sqrt() - 1.0) / 2.0;
    let mut hits: Vec<(f64, usize)> = Vec::new();
    for k in 0..=SAMPLES {
        let i = usize::try_from(k).unwrap_or(0);
        let left = if k == 0 {
            f64::INFINITY
        } else {
            distances[i - 1]
        };
        let right = if k == SAMPLES {
            f64::INFINITY
        } else {
            distances[i + 1]
        };
        if distances[i] > left || distances[i] > right {
            continue;
        }
        let (mut a, mut b) = (at(k.saturating_sub(1)), at((k + 1).min(SAMPLES)));
        while b - a > resolution {
            let (c, d) = ((b - a).mul_add(-ratio, b), (b - a).mul_add(ratio, a));
            if off(c)?.0 <= off(d)?.0 {
                b = d;
            } else {
                a = c;
            }
        }
        let mut t = f64::midpoint(a, b);
        let (d, pole) = off(t)?;
        // A hit closer to an end of the range than its samples can stand
        // apart is at that end.
        let apart = resolution * f64::from(SAMPLES);
        if t - range.0 <= apart {
            t = range.0;
        } else if range.1 - t <= apart {
            t = range.1;
        }
        if d <= cap && hits.last().is_none_or(|h| t - h.0 > apart) {
            hits.push((t, pole));
        }
    }
    if hits.is_empty() {
        return Ok(None);
    }
    let period = core::f64::consts::TAU;
    let longitude = |v: ogeom_math::Vector| v.dot(y).atan2(v.dot(x));
    let chart = |p: Point| {
        let l = p - sphere.centre();
        let (a, b, c) = (l.dot(x), l.dot(y), l.dot(z));
        Point2::new(b.atan2(a), c.atan2(a.hypot(b)))
    };
    let mut cuts: Vec<f64> = vec![range.0];
    cuts.extend(hits.iter().map(|h| h.0));
    cuts.push(range.1);
    let mut pieces = Vec::new();
    for pair in cuts.windows(2) {
        let (lo, hi) = (pair[0], pair[1]);
        if hi <= lo {
            continue;
        }
        // The pole ends, at the longitude the curve leaves or arrives
        // along: its tangent, read in the sphere's frame.
        let mut ends: Vec<(f64, Point2)> = Vec::new();
        for &(t, pole) in &hits {
            if t == lo {
                ends.push((
                    t,
                    Point2::new(longitude(curve.d1_at(t, tol)?), poles[pole].1),
                ));
            } else if t == hi {
                ends.push((
                    t,
                    Point2::new(longitude(-curve.d1_at(t, tol)?), poles[pole].1),
                ));
            }
        }
        let raw = |t: f64| -> OgeomResult<Point2> {
            match ends.iter().find(|e| e.0 == t) {
                Some(e) => Ok(e.1),
                None => Ok(chart(curve.point_at(t, tol)?)),
            }
        };
        let near = |uv: Point2, guide: Point2| {
            Point2::new(
                ((guide.x - uv.x) / period).round().mul_add(period, uv.x),
                uv.y,
            )
        };
        // The chart positions continued along the piece, at samples close
        // enough that the longitude never turns a quarter period between
        // two of them where the curve stays off the pole.
        let ts: Vec<f64> = (0..=SAMPLES)
            .map(|k| (hi - lo).mul_add(f64::from(k) / f64::from(SAMPLES), lo))
            .collect();
        let mut table: Vec<Point2> = Vec::with_capacity(ts.len());
        for &t in &ts {
            let uv = raw(t)?;
            table.push(match table.last() {
                Some(previous) => near(uv, *previous),
                None => uv,
            });
        }
        let continued = |t: f64| -> OgeomResult<Point2> {
            let k = ts.partition_point(|s| *s <= t).clamp(1, ts.len() - 1);
            let f = ((t - ts[k - 1]) / (ts[k] - ts[k - 1])).clamp(0.0, 1.0);
            let guide = table[k - 1] + (table[k] - table[k - 1]) * f;
            Ok(near(raw(t)?, guide))
        };
        let (fitted, image) = ogeom_geom::fit::fit_trace_sampled(
            |t| Ok((curve.point_at(t, tol)?, continued(t)?)),
            |uv| surface.point_at(uv.x, uv.y, tol),
            &ts,
            3,
            cap,
            tol,
        )?;
        if !fitted.met {
            ogeom_bail!(
                Construction,
                "a curve to split along runs through the sphere's pole, and its trace \
                 there misses it by {:.3e}, over the {cap:.3e} it may",
                fitted.error
            );
        }
        pieces.push(((lo, hi), image.into(), fitted.error));
    }
    Ok(Some(pieces))
}

/// A segment, its tolerance measured: how far the curve and the surface
/// along its trace part, and no less than the fit's own error.
fn segment(
    edge: &Shape,
    curve: Curve,
    pcurve: PlanarCurve,
    range: (f64, f64),
    fit: f64,
    surface: &SurfaceGeometry,
    tol: Tolerances,
) -> OgeomResult<Segment> {
    let mut gap = fit;
    for k in 0..=64 {
        let t = (range.1 - range.0).mul_add(f64::from(k) / 64.0, range.0);
        let uv = pcurve.point_at(t, tol)?;
        let on = surface.point_at(uv.x, uv.y, tol)?;
        gap = gap.max(on.distance(curve.point_at(t, tol)?));
    }
    Ok(Segment {
        source: edge.clone(),
        curve,
        pcurve,
        range,
        backwards: false,
        tolerance: gap,
    })
}

/// The periods of the surface's chart, zero where a direction does not
/// wrap round. A direction wraps where the chart repeats or where its two
/// sides are one line of points (a tube swept from a closed B-spline ring):
/// the surface reads a parameter past either side as one a domain's length
/// back, so a trace crossing the seam runs on there.
fn periods(surface: &SurfaceGeometry, tol: Tolerances) -> (f64, f64) {
    let ((u0, u1), (v0, v1)) = surface.domain();
    let (wraps_u, wraps_v) = wraps(surface, tol);
    (
        if wraps_u { u1 - u0 } else { 0.0 },
        if wraps_v { v1 - v0 } else { 0.0 },
    )
}

/// Whether each direction of the surface's chart wraps round: it repeats,
/// or it closes on itself.
fn wraps(surface: &SurfaceGeometry, tol: Tolerances) -> (bool, bool) {
    (
        surface.is_periodic_u() || surface.is_closed_u(tol),
        surface.is_periodic_v() || surface.is_closed_v(tol),
    )
}

/// The segment cut where its trace crosses a line a whole number of periods
/// from the face's window, each part moved by the periods that bring it
/// into the window. The lines stand half a period from the window's middle,
/// off a face narrower than a period: one at the window's own edge would cut
/// a curve entering the face across that edge into a piece on the face and
/// a piece a period away that never meets it.
fn unfold(
    segment: Segment,
    surface: &SurfaceGeometry,
    window: Bounds,
    tol: Tolerances,
) -> OgeomResult<Vec<Segment>> {
    let (pu, pv) = periods(surface, tol);
    let mut parts = vec![segment];
    for (axis, period, (lo, hi)) in [(0, pu, window.0), (1, pv, window.1)] {
        if period <= 0.0 || !lo.is_finite() || !hi.is_finite() {
            continue;
        }
        let low = lo - 0.5 * (period - (hi - lo)).max(0.0);
        // Which copy of the window a chart point is in.
        let copy = |p: Point2| -> f64 {
            let x = if axis == 0 { p.x } else { p.y };
            ((x - low) / period + 1e-9).floor()
        };
        // Whether a chart point stands on the line between copies `n - 1`
        // and `n`, within the slack `copy` gives: a point that close below
        // the line counts as past it.
        let on_line = |p: Point2, n: f64| -> bool {
            let x = if axis == 0 { p.x } else { p.y };
            (x - (low + n * period)).abs() <= 2e-9 * period
        };
        let mut next = Vec::new();
        for part in parts {
            const N: usize = 128;
            let mut cuts = vec![0.0];
            let mut lines = vec![0.0];
            let mut last = copy(part.chart(0.0, tol)?);
            for i in 1..=N {
                #[expect(clippy::cast_precision_loss, reason = "a sample index")]
                let f = i as f64 / N as f64;
                let here = copy(part.chart(f, tol)?);
                if here != last {
                    #[expect(clippy::cast_precision_loss, reason = "a sample index")]
                    let (mut a, mut b) = ((i - 1) as f64 / N as f64, f);
                    for _ in 0..60 {
                        let mid = 0.5 * (a + b);
                        if copy(part.chart(mid, tol)?) == last {
                            a = mid;
                        } else {
                            b = mid;
                        }
                    }
                    cuts.push(0.5 * (a + b));
                    lines.push(last.max(here));
                    last = here;
                }
            }
            cuts.push(1.0);
            lines.push(0.0);
            // A crossing within the confusion distance of a neighbouring
            // one, or of an end (a closed curve starting on a seam the
            // window's edge stands a hair off), cuts no piece: the part
            // beside it takes the sliver. So does a crossing next to an end
            // that stands on the crossed line: the end is the crossing, and
            // the slack `copy` gives would otherwise leave a sliver running
            // along the line.
            let along_line = |a: f64, b: f64, n: f64| -> OgeomResult<bool> {
                for k in 0..=8 {
                    let f = a + (b - a) * f64::from(k) / 8.0;
                    if !on_line(part.chart(f, tol)?, n) {
                        return Ok(false);
                    }
                }
                Ok(true)
            };
            let mut kept = vec![0.0];
            for (i, &c) in cuts.iter().enumerate().skip(1) {
                let from = kept[kept.len() - 1];
                let at_end = if c >= 1.0 {
                    i >= 2 && from == cuts[i - 1] && along_line(from, 1.0, lines[i - 1])?
                } else {
                    i == 1 && along_line(0.0, c, lines[i])?
                };
                let sliver = at_end
                    || (c - from <= 1e-6
                        && part.point(from, tol)?.distance(part.point(c, tol)?) <= tol.confusion());
                if !sliver {
                    kept.push(c);
                } else if c >= 1.0 {
                    if kept.len() > 1 {
                        let last = kept.len() - 1;
                        kept[last] = 1.0;
                    } else {
                        kept.push(1.0);
                    }
                }
            }
            for w in kept.windows(2) {
                if w[1] - w[0] <= 1e-9 {
                    continue;
                }
                let piece = part.part(w[0], w[1]);
                let turns = copy(piece.chart(0.5, tol)?);
                let by = if axis == 0 {
                    Vector2::new(-turns * period, 0.0)
                } else {
                    Vector2::new(0.0, -turns * period)
                };
                next.push(piece.shifted(by, tol)?);
            }
        }
        parts = next;
    }
    Ok(parts)
}

/// The segments chained end to end into paths: two ends join where they
/// meet in space and their traces meet in the chart, not a period apart.
fn chain(
    segments: Vec<Segment>,
    surface: &SurfaceGeometry,
    tol: Tolerances,
) -> OgeomResult<Vec<Cutter>> {
    chain_across(segments, periods(surface, tol), tol)
}

/// [`chain`] with the chart's periods given: `(0, 0)` joins ends that meet
/// in space wherever their traces stand.
fn chain_across(
    mut segments: Vec<Segment>,
    (pu, pv): (f64, f64),
    tol: Tolerances,
) -> OgeomResult<Vec<Cutter>> {
    let meet = |a: &Segment, fa: f64, b: &Segment, fb: f64| -> OgeomResult<bool> {
        let reach = a.tolerance + b.tolerance + tol.confusion();
        if a.point(fa, tol)?.distance(b.point(fb, tol)?) > reach {
            return Ok(false);
        }
        let (p, q) = (a.chart(fa, tol)?, b.chart(fb, tol)?);
        Ok((pu <= 0.0 || (p.x - q.x).abs() < 0.25 * pu)
            && (pv <= 0.0 || (p.y - q.y).abs() < 0.25 * pv))
    };
    let mut out = Vec::new();
    while let Some(first) = segments.pop() {
        let mut path = std::collections::VecDeque::from([first]);
        loop {
            let mut grown = false;
            let mut k = 0;
            while k < segments.len() {
                let (head, tail) = (&path[0], &path[path.len() - 1]);
                let s = &segments[k];
                if meet(tail, 1.0, s, 0.0)? {
                    path.push_back(segments.swap_remove(k));
                } else if meet(tail, 1.0, s, 1.0)? {
                    path.push_back(segments.swap_remove(k).reversed());
                } else if meet(head, 0.0, s, 1.0)? {
                    path.push_front(segments.swap_remove(k));
                } else if meet(head, 0.0, s, 0.0)? {
                    path.push_front(segments.swap_remove(k).reversed());
                } else {
                    k += 1;
                    continue;
                }
                grown = true;
            }
            if !grown {
                break;
            }
        }
        let path: Vec<Segment> = path.into_iter().collect();
        let closed = meet(&path[path.len() - 1], 1.0, &path[0], 0.0)?;
        out.push(Cutter {
            path,
            closed,
            own: FastSet::default(),
            consumed: Vec::new(),
            track: std::cell::OnceCell::new(),
        });
    }
    Ok(out)
}

// --- projection --------------------------------------------------------------

/// Where `p` lands on the surface, by `projection`, from a nearby landing
/// where one is known: the point and its chart position. `None` where it
/// does not land: no hit along the direction, or a nearest point held at the
/// edge of the surface's window, which is not where the normal through `p`
/// meets the surface.
fn land(
    surface: &SurfaceGeometry,
    p: Point,
    seed: Option<Point2>,
    projection: Projection,
    tol: Tolerances,
) -> OgeomResult<Option<(Point, Point2)>> {
    match projection {
        Projection::OnFace | Projection::AlongNormals => {
            let found = match seed
                .and_then(|s| project_on_surface_from(surface, p, (s.x, s.y), tol).ok())
            {
                Some(found) => found,
                None => project_on_surface(surface, p, 24, tol)?,
            };
            let (u, v) = found.parameters;
            let gap = p - found.point;
            let d = gap.magnitude();
            if d > tol.confusion() {
                let (su, sv) = surface.d1_at(u, v, tol)?;
                for t in [su, sv] {
                    let m = t.magnitude();
                    if m > 0.0 && gap.dot(t).abs() > 1e-7 * m * d {
                        return Ok(None);
                    }
                }
            }
            Ok(Some((found.point, Point2::new(u, v))))
        }
        Projection::Along(direction) => {
            let start = match seed {
                Some(s) => (s.x, s.y),
                None => project_on_surface(surface, p, 24, tol)?.parameters,
            };
            Ok(ray_hit(surface, p, direction.vector(), start, tol)?
                .map(|(at, u, v)| (at, Point2::new(u, v))))
        }
    }
}

/// Newton on `S(u, v) = p + s d` from `start`, the parameters held to the
/// surface's window. `None` where it does not converge to a hit inside it.
fn ray_hit(
    surface: &SurfaceGeometry,
    p: Point,
    d: ogeom_math::Vector,
    start: (f64, f64),
    tol: Tolerances,
) -> OgeomResult<Option<(Point, f64, f64)>> {
    let ((u0, u1), (v0, v1)) = surface.domain();
    let (wraps_u, wraps_v) = wraps(surface, tol);
    let hold = |x: f64, lo: f64, hi: f64, periodic: bool| {
        if periodic && hi > lo {
            lo + (x - lo).rem_euclid(hi - lo)
        } else {
            x.clamp(lo, hi)
        }
    };
    let (mut u, mut v) = start;
    let mut s = (surface.point_at(u, v, tol)? - p).dot(d);
    for _ in 0..64 {
        let (at, su, sv) = surface.point_d1_at(u, v, tol)?;
        let f = at - (p + d * s);
        if f.magnitude() <= tol.confusion() * 1e-3 {
            return Ok(Some((at, u, v)));
        }
        let j = nalgebra::Matrix3::new(su.x, sv.x, -d.x, su.y, sv.y, -d.y, su.z, sv.z, -d.z);
        let Some(step) = j.lu().solve(&nalgebra::Vector3::new(-f.x, -f.y, -f.z)) else {
            return Ok(None);
        };
        u = hold(u + step[0], u0, u1, wraps_u);
        v = hold(v + step[1], v0, v1, wraps_v);
        s += step[2];
    }
    let at = surface.point_at(u, v, tol)?;
    if at.distance(p + d * s) <= tol.confusion() {
        return Ok(Some((at, u, v)));
    }
    Ok(None)
}

/// The parameter spans of the curve that land on the surface, each run's
/// ends pressed to where the landing stops, with the chart point its start
/// landed on.
fn landed_runs(
    curve: &Curve,
    range: (f64, f64),
    surface: &SurfaceGeometry,
    projection: Projection,
    tol: Tolerances,
) -> OgeomResult<Vec<((f64, f64), Point2)>> {
    const STATIONS: usize = 128;
    let mut stations: Vec<(f64, Option<Point2>)> = Vec::with_capacity(STATIONS + 1);
    let mut seed = None;
    for k in 0..=STATIONS {
        #[expect(
            clippy::cast_precision_loss,
            reason = "a station index, far below the mantissa"
        )]
        let t = (range.1 - range.0).mul_add(k as f64 / STATIONS as f64, range.0);
        let landed = land(surface, curve.point_at(t, tol)?, seed, projection, tol)?;
        seed = landed.map(|(_, uv)| uv);
        stations.push((t, seed));
    }
    // Between a station that lands and one that does not, bisected to
    // where the landing stops.
    let edge_of = |inside: (f64, Point2), outside: f64| -> OgeomResult<(f64, Point2)> {
        let (mut good, mut seed) = inside;
        let mut bad = outside;
        for _ in 0..60 {
            let mid = 0.5 * (good + bad);
            match land(
                surface,
                curve.point_at(mid, tol)?,
                Some(seed),
                projection,
                tol,
            )? {
                Some((_, uv)) => (good, seed) = (mid, uv),
                None => bad = mid,
            }
        }
        Ok((good, seed))
    };
    let mut runs = Vec::new();
    let mut k = 0;
    while k < stations.len() {
        let Some(uv) = stations[k].1 else {
            k += 1;
            continue;
        };
        let first = k;
        while k + 1 < stations.len() && stations[k + 1].1.is_some() {
            k += 1;
        }
        let (lo, seed) = if first == 0 {
            (range.0, uv)
        } else {
            edge_of((stations[first].0, uv), stations[first - 1].0)?
        };
        let hi = match (stations[k].1, stations.get(k + 1)) {
            (Some(last), Some(next)) => edge_of((stations[k].0, last), next.0)?.0,
            _ => range.1,
        };
        if hi - lo > (range.1 - range.0) * 1e-9 {
            runs.push(((lo, hi), seed));
        }
        k += 1;
    }
    Ok(runs)
}

/// The curve through the landings of `span` of the edge, fitted together
/// with its chart trace, the first landing sought from `start`.
fn projected(
    edge: &Shape,
    curve: &Curve,
    span: (f64, f64),
    start: Point2,
    surface: &SurfaceGeometry,
    projection: Projection,
    tol: Tolerances,
) -> OgeomResult<Segment> {
    const SAMPLES: usize = 96;
    let mut points = Vec::with_capacity(SAMPLES + 1);
    let mut chart: Vec<Point2> = Vec::with_capacity(SAMPLES + 1);
    let mut seed = Some(start);
    for k in 0..=SAMPLES {
        #[expect(
            clippy::cast_precision_loss,
            reason = "a sample index, far below the mantissa"
        )]
        let t = (span.1 - span.0).mul_add(k as f64 / SAMPLES as f64, span.0);
        // A run's end is where the landing stops, found to rounding; it is
        // read a hair inside where it falls on the wrong side of that line.
        let inward = (span.1 - span.0) * if k == 0 { 1e-12 } else { -1e-12 };
        let tries = if k == 0 || k == SAMPLES { 16 } else { 0 };
        let mut landed = None;
        for step in 0..=tries {
            let at = curve.point_at(f64::from(step).mul_add(inward, t), tol)?;
            landed = land(surface, at, seed, projection, tol)?;
            if landed.is_some() {
                break;
            }
        }
        let Some((at, uv)) = landed else {
            ogeom_bail!(
                Construction,
                "the projection of an edge breaks off between two landings"
            );
        };
        points.push(at);
        chart.push(uv);
        seed = Some(uv);
    }
    unwrap(&mut chart, surface, tol);
    // The fit holds space and the chart to one distance, so the chart
    // enters it in lengths and its trace is read back in its parameters.
    let weights = ogeom_geom::fit::chart_weights(surface, tol);
    let chart = ogeom_geom::fit::weighed_chart(&chart, weights);
    let (fitted, trace, _) =
        ogeom_geom::fit::fit_points_joint(&points, &chart, &chart, 3, tol.confusion(), tol)?;
    let trace = ogeom_geom::fit::unweighed_chart(&trace, weights, tol)?;
    let error = fitted.error;
    let fitted: Curve = Curve::BSpline(fitted.curve);
    let range = fitted.domain();
    segment(
        edge,
        fitted,
        PlanarCurve::BSpline(trace),
        range,
        error,
        surface,
        tol,
    )
}

/// Undo the folding a chart that wraps round applies: every step longer
/// than half a period is that period the other way.
fn unwrap(chart: &mut [Point2], surface: &SurfaceGeometry, tol: Tolerances) {
    let (pu, pv) = periods(surface, tol);
    for k in 1..chart.len() {
        let previous = chart[k - 1];
        let here = &mut chart[k];
        if pu > 0.0 {
            here.x -= ((here.x - previous.x) / pu).round() * pu;
        }
        if pv > 0.0 {
            here.y -= ((here.y - previous.y) / pv).round() * pv;
        }
    }
}

/// A stretch's end inside a boundary edge: its fraction along the edge,
/// the path's point there, and how far the edge's point at the fraction
/// stands off it.
type EndAt = (f64, Point, f64);

// --- where a path meets a face -----------------------------------------------

/// Where a path meets a face's boundary.
#[derive(Debug, Clone)]
struct Meeting {
    /// The path's parameter.
    t: f64,
    /// The path's chart point there.
    at: Point2,
    on: On,
}

#[derive(Debug, Clone)]
enum On {
    /// At a vertex of the boundary.
    Vertex(Shape),
    /// Inside a boundary edge (forward), a fraction of the way along it.
    Inside(Shape, f64),
}

/// One cut to make.
#[derive(Debug, Clone)]
enum Stretch {
    /// From one boundary meeting to the next along the path.
    Open(Meeting, Meeting),
    /// The whole closed path, inside the face.
    Loop,
}

/// A stretch with its path's parameter span.
struct Planned {
    stretch: Stretch,
    span: (f64, f64),
}

enum Found {
    Nothing,
    /// The path ends inside the face.
    Dangling,
    /// The closed path meets the boundary at this parameter: walk it from
    /// there.
    Rebase(f64),
    Cut(Planned),
}

/// The face's boundary in its chart.
struct Chart {
    rings: Vec<Vec<Occurrence>>,
    outlines: Vec<Vec<Point2>>,
    /// Each traversal as read, in the order of `rings` flattened.
    traversals: Vec<Rc<Traversal>>,
    /// Chart resolution.
    eps: f64,
}

/// A boundary traversal as a chart reads it.
struct Traversal {
    /// Its polyline of [`LINE_SPANS`] spans.
    line: Vec<Point2>,
    /// The union of its spans' [`ChartBox::of_segment`] boxes.
    bounds: ChartBox,
    /// Its [`Occurrence::hull`].
    hull: Option<(Point2, Point2)>,
}

/// Traversals read so far, by [`Occurrence::key`]. While a split runs the
/// model only gains curves and never edits one, so a key names one curve.
type Traversals = FastMap<(PCurveId, u64, u64, bool), Rc<Traversal>>;

/// Spans of the polyline a boundary traversal is read through. Even, so
/// its every other point is one `chart_bounds` reads.
const LINE_SPANS: usize = 64;
const _: () = assert!(LINE_SPANS == 64, "`chart_bounds` and `cut` read its points");

fn chart_of(
    model: &Model,
    face: &Shape,
    memo: &mut Traversals,
    tol: Tolerances,
) -> OgeomResult<Chart> {
    let face_fwd = forward(face);
    let data = face_data(model, &face_fwd)?;
    let rings = rings(model, &face_fwd, data.surface, tol)?;
    // `chart_bounds` of the rings: the points it reads, a 32nd of the way
    // apart, are every other point of the polylines.
    let mut bounds = (
        (f64::INFINITY, f64::NEG_INFINITY),
        (f64::INFINITY, f64::NEG_INFINITY),
    );
    let mut traversals = Vec::new();
    let mut outlines = Vec::with_capacity(rings.len());
    for ring in &rings {
        let mut out = Vec::new();
        for o in ring {
            let traversal = match memo.get(&o.key()) {
                Some(held) => held.clone(),
                None => {
                    let line = o.polyline(LINE_SPANS, tol)?;
                    let read = Rc::new(Traversal {
                        bounds: line
                            .windows(2)
                            .map(|w| ChartBox::of_segment(w[0], w[1]))
                            .fold(ChartBox::EMPTY, ChartBox::union),
                        hull: o.hull(tol),
                        line,
                    });
                    memo.insert(o.key(), read.clone());
                    read
                }
            };
            for p in traversal.line.iter().step_by(2) {
                bounds.0 = (bounds.0.0.min(p.x), bounds.0.1.max(p.x));
                bounds.1 = (bounds.1.0.min(p.y), bounds.1.1.max(p.y));
            }
            out.extend_from_slice(&traversal.line[..traversal.line.len() - 1]);
            traversals.push(traversal);
        }
        outlines.push(out);
    }
    let span = (bounds.0.1 - bounds.0.0).max(bounds.1.1 - bounds.1.0);
    Ok(Chart {
        rings,
        outlines,
        traversals,
        eps: span * 1e-9 + tol.parametric(),
    })
}

/// An axis-aligned box in the chart.
#[derive(Debug, Clone, Copy)]
struct ChartBox {
    lo: Point2,
    hi: Point2,
}

impl ChartBox {
    const EMPTY: Self = Self {
        lo: Point2::new(f64::INFINITY, f64::INFINITY),
        hi: Point2::new(f64::NEG_INFINITY, f64::NEG_INFINITY),
    };

    /// A box holding every point [`segments_cross`] can report on the
    /// segment from `a` to `b`: the segment's own box widened by twice the
    /// slack it allows past each end, and by a few roundings of the
    /// coordinates.
    fn of_segment(a: Point2, b: Point2) -> Self {
        let widen = |p: f64, q: f64| {
            (q - p)
                .abs()
                .mul_add(2.0 * CROSS_SLACK, 4.0 * f64::EPSILON * p.abs().max(q.abs()))
        };
        let (wx, wy) = (widen(a.x, b.x), widen(a.y, b.y));
        Self {
            lo: Point2::new(a.x.min(b.x) - wx, a.y.min(b.y) - wy),
            hi: Point2::new(a.x.max(b.x) + wx, a.y.max(b.y) + wy),
        }
    }

    fn union(self, other: Self) -> Self {
        Self {
            lo: Point2::new(self.lo.x.min(other.lo.x), self.lo.y.min(other.lo.y)),
            hi: Point2::new(self.hi.x.max(other.hi.x), self.hi.y.max(other.hi.y)),
        }
    }

    /// Whether the two boxes share a point. A box inside a union meets
    /// another only where the union meets it too: the comparisons hold
    /// through `min` and `max`, which round nothing.
    fn meets(self, other: Self) -> bool {
        self.lo.x <= other.hi.x
            && other.lo.x <= self.hi.x
            && self.lo.y <= other.hi.y
            && other.lo.y <= self.hi.y
    }
}

/// The next stretch of `cutter` to cut in the face whose chart is
/// `chart`, if any.
fn next_stretch(
    model: &Model,
    chart: &Chart,
    cutter: &Cutter,
    surface: &SurfaceGeometry,
    tol: Tolerances,
) -> OgeomResult<Found> {
    let meetings = meetings(model, chart, cutter, surface, tol)?;
    let t_eps = cutter.resolution(tol);
    let (lo, hi) = cutter.range();

    // Whether the stretch `(a, b)` lies inside the face. One that runs
    // along its boundary, the cuts before it included, divides nothing and
    // is passed over, as a stretch outside the face is.
    let within = |a: f64, b: f64| -> OgeomResult<bool> {
        let mid = 0.5 * (a + b);
        let at = cutter.chart(mid, tol)?;
        let p = cutter.point(mid, tol)?;
        for (k, o) in chart.rings.iter().flatten().enumerate() {
            if cutter.own.contains(&o.edge.node()) {
                continue;
            }
            let reach = boundary_reach(model, o, cutter, tol)?;
            if clear_by_chart(surface, chart.traversals[k].hull, at, p, reach, tol) {
                continue;
            }
            let (_, near) = nearest_on(o, at, tol)?;
            if surface.point_at(near.x, near.y, tol)?.distance(p) <= reach {
                return Ok(false);
            }
        }
        Ok(inside(&chart.outlines, at))
    };

    if meetings.is_empty() {
        if cutter.is_consumed(lo, hi) || !within(lo, hi)? {
            return Ok(Found::Nothing);
        }
        if cutter.closed {
            return Ok(Found::Cut(Planned {
                stretch: Stretch::Loop,
                span: (lo, hi),
            }));
        }
        return Ok(Found::Dangling);
    }
    if cutter.closed {
        return Ok(Found::Rebase(meetings[0].t));
    }
    // A span whose ends and middle stand within the path's own reach of
    // each other is no stretch: a closed path walked from where it crosses
    // a seam meets the seam's two sides a hair apart, at its start and
    // again just after. A path closing on itself has its ends together
    // too, and its middle far off.
    let negligible = |a: f64, b: f64| -> OgeomResult<bool> {
        if b - a <= t_eps {
            return Ok(true);
        }
        let reach = cutter.tolerance() + tol.confusion() * 10.0;
        let start = cutter.point(a, tol)?;
        Ok(start.distance(cutter.point(b, tol)?) <= reach
            && start.distance(cutter.point(f64::midpoint(a, b), tol)?) <= reach)
    };
    let (first, last) = (&meetings[0], &meetings[meetings.len() - 1]);
    for (a, b) in [(lo, first.t), (last.t, hi)] {
        if !negligible(a, b)? && !cutter.is_consumed(a, b) && within(a, b)? {
            return Ok(Found::Dangling);
        }
    }
    for pair in meetings.windows(2) {
        let (a, b) = (&pair[0], &pair[1]);
        if negligible(a.t, b.t)? || cutter.is_consumed(a.t, b.t) {
            continue;
        }
        if within(a.t, b.t)? {
            return Ok(Found::Cut(Planned {
                stretch: Stretch::Open(a.clone(), b.clone()),
                span: (a.t, b.t),
            }));
        }
    }
    Ok(Found::Nothing)
}

/// Whether every point of a boundary traversal whose chart points lie in
/// `hull` stands farther than `reach` from `p`, read from the chart alone,
/// `at` being the chart point of `p`'s path there.
///
/// Only on a plane: its chart is an isometry, so a chart point `q` stands
/// at least `|q - at| - |S(at) - p|` from `p`, and at least the box's
/// distance from `at` less that. The margin covers the rounding of those
/// sums many times over. `false` where there is no hull or no plane, so
/// the caller measures the traversal itself.
fn clear_by_chart(
    surface: &SurfaceGeometry,
    hull: Option<(Point2, Point2)>,
    at: Point2,
    p: Point,
    reach: f64,
    tol: Tolerances,
) -> bool {
    let (SurfaceGeometry::Plane(_), Some((lo, hi))) = (surface, hull) else {
        return false;
    };
    let Ok(on) = surface.point_at(at.x, at.y, tol) else {
        return false;
    };
    let dx = (lo.x - at.x).max(at.x - hi.x).max(0.0);
    let dy = (lo.y - at.y).max(at.y - hi.y).max(0.0);
    let scale = [
        at.x, at.y, lo.x, lo.y, hi.x, hi.y, p.x, p.y, p.z, on.x, on.y, on.z,
    ]
    .iter()
    .fold(1.0, |m: f64, v| m.max(v.abs()));
    dx.hypot(dy) > reach + on.distance(p) + 1e-9 * scale
}

/// How near a path must come to a boundary edge to be on it.
fn boundary_reach(
    model: &Model,
    o: &Occurrence,
    cutter: &Cutter,
    tol: Tolerances,
) -> OgeomResult<f64> {
    // Read in place: `edge_data` clones the whole record.
    let held = match model.node(&o.edge).map(|n| n.data().as_edge()) {
        Some(Some(edge)) => edge.tolerance.get(),
        Some(None) => ogeom_bail!(Construction, "expected an edge"),
        None => ogeom_bail!(Dangling, "edge is not in this model"),
    };
    Ok(held + cutter.tolerance() + tol.confusion())
}

/// The fraction along `o` nearest the chart point `p`, and its point.
fn nearest_on(o: &Occurrence, p: Point2, tol: Tolerances) -> OgeomResult<(f64, Point2)> {
    const N: usize = 64;
    let line = o.polyline(N, tol)?;
    let mut best = (0, f64::INFINITY);
    for (i, q) in line.iter().enumerate() {
        let d = q.distance(p);
        if d < best.1 {
            best = (i, d);
        }
    }
    #[expect(clippy::cast_precision_loss, reason = "a sample index")]
    let step = 1.0 / N as f64;
    #[expect(clippy::cast_precision_loss, reason = "a sample index")]
    let centre = best.0 as f64 * step;
    let (mut a, mut b) = ((centre - step).max(0.0), (centre + step).min(1.0));
    let g = 0.5 * (5.0_f64.sqrt() - 1.0);
    let far = |s: f64| -> OgeomResult<f64> { Ok(o.at(s, tol)?.distance(p)) };
    for _ in 0..80 {
        let (x, y) = (b - g * (b - a), a + g * (b - a));
        if far(x)? <= far(y)? {
            b = y;
        } else {
            a = x;
        }
    }
    let s = 0.5 * (a + b);
    Ok((s, o.at(s, tol)?))
}

/// Every meeting of the path with the face's boundary, in order along the
/// path, one per point.
fn meetings(
    model: &Model,
    chart: &Chart,
    cutter: &Cutter,
    surface: &SurfaceGeometry,
    tol: Tolerances,
) -> OgeomResult<Vec<Meeting>> {
    let (lo, hi) = cutter.range();
    let track = cutter.track(tol)?;
    let (points, spans, runs, whole) = (&track.points, &track.spans, &track.runs, track.whole);
    let mut found: Vec<Meeting> = Vec::new();
    for (k, o) in chart.rings.iter().flatten().enumerate() {
        if cutter.own.contains(&o.edge.node()) {
            continue;
        }
        let line: &[Point2] = if chart.traversals[k].bounds.meets(whole) {
            &chart.traversals[k].line
        } else {
            &[]
        };
        for j in 1..line.len() {
            let span = ChartBox::of_segment(line[j - 1], line[j]);
            if !span.meets(whole) {
                continue;
            }
            for (r, run) in runs.iter().enumerate() {
                if !run.meets(span) {
                    continue;
                }
                for i in r * TRACK_RUN + 1..=((r + 1) * TRACK_RUN).min(spans.len()) {
                    if !spans[i - 1].meets(span) {
                        continue;
                    }
                    let Some((x, y)) =
                        segments_cross((points[i - 1].1, points[i].1), (line[j - 1], line[j]))
                    else {
                        continue;
                    };
                    let t = (points[i].0 - points[i - 1].0).mul_add(x, points[i - 1].0);
                    #[expect(clippy::cast_precision_loss, reason = "a sample index")]
                    let s = ((j - 1) as f64 + y) / LINE_SPANS as f64;
                    if let Some((t, s)) = polish(cutter, o, t, s, chart.eps, tol)? {
                        found.push(meeting(model, o, cutter, t, s, tol)?);
                    }
                }
            }
        }
        // An open path's ends, where they stand on this edge.
        if !cutter.closed {
            let reach = boundary_reach(model, o, cutter, tol)?;
            for t in [lo, hi] {
                let at = cutter.chart(t, tol)?;
                let p = cutter.point(t, tol)?;
                if clear_by_chart(surface, chart.traversals[k].hull, at, p, reach, tol) {
                    continue;
                }
                let (s, near) = nearest_on(o, at, tol)?;
                if surface.point_at(near.x, near.y, tol)?.distance(p) <= reach {
                    found.push(meeting(model, o, cutter, t, s, tol)?);
                }
            }
        }
    }
    found.sort_by(|a, b| a.t.total_cmp(&b.t));
    // One meeting per point: a crossing found on two edges at their shared
    // vertex is that vertex.
    let t_eps = cutter.resolution(tol);
    let mut out: Vec<Meeting> = Vec::new();
    for m in found {
        match out.last_mut() {
            Some(held) if (m.t - held.t).abs() <= t_eps * 1e3 => {
                if matches!(m.on, On::Vertex(_)) {
                    *held = m;
                }
            }
            _ => out.push(m),
        }
    }
    on_pole_rows(model, chart, &mut out, tol)?;
    Ok(out)
}

/// Meetings the path makes with one pole at two places of the pole's row,
/// read as inside the pole's degenerate edge.
///
/// A pole is one point in space, so every meeting with it stands on its
/// vertex there; in the chart the path reaches the pole's row at the
/// longitude it arrives along, and a path through a pole and back to it
/// (a circle through it) reaches the row at two longitudes. The region
/// it closes runs along the row between them, so the row is cut at each,
/// as any other boundary edge is. A path meeting a pole once is left at
/// its vertex.
fn on_pole_rows(
    model: &Model,
    chart: &Chart,
    out: &mut [Meeting],
    tol: Tolerances,
) -> OgeomResult<()> {
    for i in 0..out.len() {
        for j in i + 1..out.len() {
            let (On::Vertex(a), On::Vertex(b)) = (&out[i].on, &out[j].on) else {
                continue;
            };
            if a.node() != b.node() || out[i].at.distance(out[j].at) <= chart.eps {
                continue;
            }
            let v = a.node();
            for o in chart.rings.iter().flatten() {
                let edge = forward(&o.edge);
                if !edge_data(model, &edge)?.degenerate {
                    continue;
                }
                let at_pole = edge_vertices(model, &edge)?
                    .is_some_and(|(first, last)| first.node() == v || last.node() == v);
                if !at_pole {
                    continue;
                }
                let mut reread = Vec::with_capacity(2);
                for k in [i, j] {
                    let (s, near) = nearest_on(o, out[k].at, tol)?;
                    if near.distance(out[k].at) > chart.eps {
                        break;
                    }
                    let forward_s = if o.reversed() { 1.0 - s } else { s };
                    reread.push((k, (forward_s * 1e12).round() / 1e12));
                }
                if reread.len() == 2 {
                    for (k, s) in reread {
                        out[k].on = On::Inside(edge.clone(), s);
                    }
                    break;
                }
            }
        }
    }
    Ok(())
}

/// Newton on `path(t) = o(s)` from a seed, in the chart.
fn polish(
    cutter: &Cutter,
    o: &Occurrence,
    mut t: f64,
    mut s: f64,
    eps: f64,
    tol: Tolerances,
) -> OgeomResult<Option<(f64, f64)>> {
    let (lo, hi) = cutter.range();
    let h = 1e-7;
    for _ in 0..40 {
        let f = cutter.chart(t, tol)? - o.at(s, tol)?;
        if f.magnitude() <= eps * 1e-3 {
            break;
        }
        let dc = cutter.chart_d1(t, tol)?;
        let (s0, s1) = ((s - h).max(0.0), (s + h).min(1.0));
        let dq = (o.at(s1, tol)? - o.at(s0, tol)?) / (s1 - s0);
        // Solve [dc, -dq] (dt, ds) = -f.
        let det = dc.x.mul_add(-dq.y, dq.x * dc.y);
        if det.abs() <= f64::MIN_POSITIVE {
            return Ok(None);
        }
        let dt = (-f.x).mul_add(-dq.y, dq.x * (-f.y)) / det;
        let ds = dc.x.mul_add(-f.y, f.x * dc.y) / det;
        t = (t + dt).clamp(lo, hi);
        s = (s + ds).clamp(0.0, 1.0);
    }
    let f = cutter.chart(t, tol)? - o.at(s, tol)?;
    Ok((f.magnitude() <= eps).then_some((t, s)))
}

/// The meeting a fraction `s` along `o`, at the path's `t`: a vertex where
/// it stands on one.
fn meeting(
    model: &Model,
    o: &Occurrence,
    cutter: &Cutter,
    t: f64,
    s: f64,
    tol: Tolerances,
) -> OgeomResult<Meeting> {
    let at = cutter.chart(t, tol)?;
    let edge = forward(&o.edge);
    let forward_s = if o.reversed() { 1.0 - s } else { s };
    // Rounded so two traversals of one seam name the same point.
    let forward_s = (forward_s * 1e12).round() / 1e12;
    let p = cutter.point(t, tol)?;
    if let Some((first, last)) = edge_vertices(model, &edge)? {
        for v in [first, last] {
            let held = model
                .node(&v)
                .and_then(|n| n.data().as_vertex())
                .map_or(0.0, |d| d.tolerance.get());
            if vertex_point(model, &v)?.distance(p) <= held + cutter.tolerance() + tol.confusion() {
                return Ok(Meeting {
                    t,
                    at,
                    on: On::Vertex(v),
                });
            }
        }
    }
    Ok(Meeting {
        t,
        at,
        on: On::Inside(edge, forward_s),
    })
}

/// How far past its ends, as a fraction of its length, a segment is taken
/// to reach by [`segments_cross`].
const CROSS_SLACK: f64 = 1e-9;

/// Where two chart segments cross, as fractions along each, their ends
/// included.
///
/// A crossing lies on both segments, so segments whose
/// [`ChartBox::of_segment`] boxes are apart have none. That is tested
/// first: near parallel segments far apart along one line have a cross
/// product of rounding noise, and the fractions read from it are noise too.
fn segments_cross(a: (Point2, Point2), b: (Point2, Point2)) -> Option<(f64, f64)> {
    if !ChartBox::of_segment(a.0, a.1).meets(ChartBox::of_segment(b.0, b.1)) {
        return None;
    }
    let da = a.1 - a.0;
    let db = b.1 - b.0;
    let cross = da.x.mul_add(db.y, -(da.y * db.x));
    if cross.abs() <= f64::MIN_POSITIVE {
        return None;
    }
    let w = b.0 - a.0;
    let x = w.x.mul_add(db.y, -(w.y * db.x)) / cross;
    let y = w.x.mul_add(da.y, -(w.y * da.x)) / cross;
    let slack = CROSS_SLACK;
    ((-slack..=1.0 + slack).contains(&x) && (-slack..=1.0 + slack).contains(&y))
        .then_some((x.clamp(0.0, 1.0), y.clamp(0.0, 1.0)))
}

// --- seams -------------------------------------------------------------------

/// The pieces of the face that a piece of its own seam parts, joined into
/// one face each: a seam's two sides bound one face, and a region the seam
/// runs through is one face whose boundary jumps a whole period where it
/// crosses the seam, as a boundary read through the chart may.
///
/// Pieces are joined along a tree of the seam pieces between them, each
/// dropped from the joined ring; a seam piece the ring then walks both ways
/// in a row (one running into a corner where two seams meet, inside the
/// region) is dropped too. Pieces are left as they are where a seam piece
/// between them lies on a hole, is bounded by a face outside them, or stays
/// in the joined ring, or where the ring would walk any edge twice other
/// than down a seam's two sides (a cut running the length of a drum, whose
/// two sides would bound one face).
fn join_across_seams(
    model: &mut Model,
    current: Built,
    pieces: &[Shape],
    surface: SurfaceId,
    tol: Tolerances,
) -> OgeomResult<(Built, Vec<Shape>)> {
    // A seam whose two sides stand a period apart along a direction the
    // surface repeats in: a ring crossing it reads on, a period over. On a
    // chart that only closes, a ring crossing its join has nowhere to go.
    let repeats = model
        .geometry()
        .surface(surface)
        .map_or([false; 2], |s| [s.is_periodic_u(), s.is_periodic_v()]);
    let seam = |model: &Model, edge: &Shape| -> OgeomResult<bool> {
        let data = edge_data(model, edge)?;
        let Some(EdgeRepr::Seam {
            forward,
            reversed,
            range,
            ..
        }) = data.pcurve_for(surface, edge.location())
        else {
            return Ok(false);
        };
        let (Some(a), Some(b)) = (
            model.geometry().pcurve(*forward),
            model.geometry().pcurve(*reversed),
        ) else {
            return Ok(false);
        };
        let middle = f64::midpoint(range.0, range.1);
        let apart = b.point_at(middle, tol)? - a.point_at(middle, tol)?;
        Ok(if apart.x.abs() >= apart.y.abs() {
            repeats[0]
        } else {
            repeats[1]
        })
    };
    // Each piece's rings as its node walks them, the outer one first.
    let mut rings: Vec<Vec<Vec<Shape>>> = Vec::with_capacity(pieces.len());
    for piece in pieces {
        let mut own = Vec::new();
        for wire in model.children_of(&forward(piece))? {
            own.push(model.ordered_children_of(&wire)?);
        }
        rings.push(own);
    }
    let mut bounding: FastMap<TShapeId, usize> = FastMap::default();
    for face in explore_unique(model, &current.shape, ShapeType::Face)? {
        for edge in explore_unique(model, &face, ShapeType::Edge)? {
            *bounding.entry(edge.node()).or_default() += 1;
        }
    }
    let mut uses: FastMap<TShapeId, Vec<(usize, usize, &Shape)>> = FastMap::default();
    let mut order: Vec<TShapeId> = Vec::new();
    for (i, own) in rings.iter().enumerate() {
        for (r, ring) in own.iter().enumerate() {
            for edge in ring {
                let at = uses.entry(edge.node()).or_default();
                if at.is_empty() {
                    order.push(edge.node());
                }
                at.push((i, r, edge));
            }
        }
    }
    // The seam pieces two pieces of one sense each walk once, opposite ways,
    // on their outer rings, and no other face bounds.
    let mut parting: FastMap<TShapeId, (usize, usize)> = FastMap::default();
    for node in &order {
        let [(i, 0, a), (j, 0, b)] = uses[node].as_slice() else {
            continue;
        };
        if i != j
            && pieces[*i].orientation() == pieces[*j].orientation()
            && a.orientation() != b.orientation()
            && bounding.get(node) == Some(&2)
            && seam(model, a)?
        {
            parting.insert(*node, (*i, *j));
        }
    }
    if parting.is_empty() {
        return Ok((current, pieces.to_vec()));
    }

    let mut group: Vec<usize> = (0..pieces.len()).collect();
    fn root(group: &mut [usize], mut i: usize) -> usize {
        while group[i] != i {
            group[i] = group[group[i]];
            i = group[i];
        }
        i
    }
    for node in &order {
        if let Some(&(i, j)) = parting.get(node) {
            let (ri, rj) = (root(&mut group, i), root(&mut group, j));
            group[ri] = rj;
        }
    }
    let mut reshape = crate::Reshape::new();
    // The piece each piece's region stands in after the join.
    let mut into: Vec<usize> = (0..pieces.len()).collect();
    for keeper in 0..pieces.len() {
        let members: Vec<usize> = (0..pieces.len())
            .filter(|&k| root(&mut group, k) == root(&mut group, keeper))
            .collect();
        if members.len() < 2 || members[0] != keeper {
            continue;
        }
        // Splice each member's outer ring into the ring at the seam piece
        // it shares with a member already joined.
        let mut ring = rings[keeper][0].clone();
        let mut joined: FastSet<usize> = FastSet::default();
        joined.insert(keeper);
        let mut k = 0;
        while k < ring.len() {
            let other = parting
                .get(&ring[k].node())
                .and_then(|&(i, j)| [i, j].into_iter().find(|m| !joined.contains(m)));
            let Some(other) = other else {
                k += 1;
                continue;
            };
            let theirs = &rings[other][0];
            let Some(at) = theirs.iter().position(|e| e.node() == ring[k].node()) else {
                break;
            };
            let spliced: Vec<Shape> = (1..theirs.len())
                .map(|s| theirs[(at + s) % theirs.len()].clone())
                .collect();
            ring.splice(k..=k, spliced);
            joined.insert(other);
        }
        // A seam piece walked out and straight back runs into a corner of
        // seams inside the region, and goes with it.
        let mut kept: Vec<Shape> = Vec::with_capacity(ring.len());
        for edge in ring {
            match kept.last() {
                Some(last)
                    if last.node() == edge.node()
                        && last.orientation() != edge.orientation()
                        && parting.contains_key(&edge.node()) =>
                {
                    kept.pop();
                }
                _ => kept.push(edge),
            }
        }
        while kept.len() > 1 {
            let (first, last) = (&kept[0], &kept[kept.len() - 1]);
            if first.node() == last.node()
                && first.orientation() != last.orientation()
                && parting.contains_key(&first.node())
            {
                kept.pop();
                kept.remove(0);
            } else {
                break;
            }
        }
        let mut walked: FastMap<TShapeId, usize> = FastMap::default();
        for edge in &kept {
            *walked.entry(edge.node()).or_default() += 1;
        }
        let mut sound = joined.len() == members.len() && !kept.is_empty();
        for edge in &kept {
            if !sound {
                break;
            }
            let times = walked[&edge.node()];
            sound = !parting.contains_key(&edge.node())
                && (times == 1 || (times == 2 && seam(model, edge)?));
        }
        if !sound {
            continue;
        }
        let mut wires = vec![model.add_wire(&kept)?];
        for &m in &members {
            wires.extend(model.children_of(&forward(&pieces[m]))?.into_iter().skip(1));
        }
        let Some(NodeData::Face(data)) = model.node(&pieces[keeper]).map(|n| n.data().clone())
        else {
            ogeom_bail!(Dangling, "a piece of the face is not in this model");
        };
        let mut data = *data;
        data.triangulation = None;
        let face = model.add_face(data, &wires)?;
        reshape.replace(&forward(&pieces[keeper]), face);
        for &m in &members[1..] {
            reshape.remove(&forward(&pieces[m]));
            into[m] = keeper;
        }
    }
    if reshape.is_empty() {
        return Ok((current, pieces.to_vec()));
    }
    let step = reshape.apply(model, &current.shape)?;
    let mut standing = Vec::with_capacity(pieces.len());
    for &k in &into {
        let Some(face) = step.history.trace(&pieces[k]).first().cloned() else {
            ogeom_bail!(
                Construction,
                "a piece of the split face is lost in the join"
            );
        };
        standing.push(face);
    }
    Ok((
        Built::new(step.shape, current.history.then(&step.history)),
        standing,
    ))
}

// --- one cut -----------------------------------------------------------------

/// What one cut made.
struct Made {
    reshape: Reshape,
    /// The edges cut along, each with the edge it came from.
    edges: Vec<(Shape, Shape)>,
    /// The boundary edges cut, and their pieces.
    splits: Vec<(TShapeId, Vec<Shape>)>,
}

/// A boundary edge's pieces, each with the fractions of the edge it spans.
type Parts = Vec<(Shape, f64, f64)>;

/// One directed piece of a ring.
#[derive(Debug, Clone)]
struct Item {
    edge: Shape,
    from: TShapeId,
    polyline: Vec<Point2>,
}

/// Cut `face` along one stretch of `cutter`.
#[allow(clippy::too_many_lines)]
fn cut(
    model: &mut Model,
    face: &Shape,
    chart: &Chart,
    cutter: &Cutter,
    planned: &Planned,
    tol: Tolerances,
) -> OgeomResult<Made> {
    let face_fwd = forward(face);
    let data = face_data(model, &face_fwd)?;
    let mut reshape = Reshape::new();
    let mut splits: Vec<(TShapeId, Vec<Shape>)> = Vec::new();

    // The boundary edges the stretch ends inside, cut there.
    let ends: Vec<Meeting> = match &planned.stretch {
        Stretch::Open(a, b) => vec![a.clone(), b.clone()],
        Stretch::Loop => Vec::new(),
    };
    let mut fractions: Vec<(Shape, Vec<EndAt>)> = Vec::new();
    for m in &ends {
        if let On::Inside(edge, s) = &m.on {
            let at = cutter.point(m.t, tol)?;
            let Some(surface) = model.geometry().surface(data.surface) else {
                ogeom_bail!(Dangling, "a face names a surface not in this model");
            };
            let Some(o) = chart
                .rings
                .iter()
                .flatten()
                .find(|o| o.edge.node() == edge.node())
            else {
                ogeom_bail!(Construction, "a cut edge is not on the face's boundary");
            };
            let uv = o.at(if o.reversed() { 1.0 - *s } else { *s }, tol)?;
            let off = surface.point_at(uv.x, uv.y, tol)?.distance(at);
            match fractions.iter_mut().find(|(e, _)| e.node() == edge.node()) {
                Some((_, list)) => list.push((*s, at, off)),
                None => fractions.push((edge.clone(), vec![(*s, at, off)])),
            }
        }
    }
    let reach = cutter.tolerance() + tol.confusion();
    let mut pieces_of: Vec<(TShapeId, Parts)> = Vec::new();
    let mut vertex_at: Vec<((TShapeId, u64), Shape)> = Vec::new();
    for (edge, mut given) in fractions {
        given.sort_by(|a, b| a.0.total_cmp(&b.0));
        // A degenerate edge (a pole's row) is one point all along, so its
        // fractions alone tell its cuts apart.
        let point_apart = !edge_data(model, &edge)?.degenerate;
        // Fractions a whisker apart, or off a pole whose points stand
        // within the path's reach of each other, are one cut, made once, where the
        // chart meeting stands nearest the path; each fraction given keeps
        // the vertex of the cut it joined. A closed path's two ends on a
        // seam it crosses stand that close, its trace reaching the seam's
        // two sides a hair apart.
        let mut list: Vec<f64> = Vec::with_capacity(given.len());
        let mut held: Vec<(Point, f64)> = Vec::with_capacity(given.len());
        let mut joined: Vec<(f64, usize)> = Vec::with_capacity(given.len());
        for &(s, at, off) in &given {
            let last = list.len().checked_sub(1);
            let together = last.is_some_and(|k| {
                (s - list[k]).abs() <= 1e-12 || (point_apart && held[k].0.distance(at) <= reach)
            });
            match last {
                Some(k) if together => {
                    if off < held[k].1 {
                        list[k] = s;
                        held[k].1 = off;
                    }
                }
                _ => {
                    list.push(s);
                    held.push((at, off));
                }
            }
            joined.push((s, list.len() - 1));
        }
        let (pieces, vertices) = split_edge(model, &edge, &list, Some(data.surface), tol)?;
        for (s, k) in joined {
            vertex_at.push(((edge.node(), s.to_bits()), vertices[k].clone()));
        }
        let mut bounds = vec![0.0];
        bounds.extend(&list);
        bounds.push(1.0);
        pieces_of.push((
            edge.node(),
            pieces
                .iter()
                .zip(bounds.windows(2))
                .map(|(p, w)| (p.clone(), w[0], w[1]))
                .collect(),
        ));
        reshape.split(&edge, pieces.clone());
        splits.push((edge.node(), pieces));
    }
    let vertex_of = |m: &Meeting| -> OgeomResult<Shape> {
        match &m.on {
            On::Vertex(v) => Ok(v.clone()),
            On::Inside(edge, s) => vertex_at
                .iter()
                .find(|(key, _)| *key == (edge.node(), s.to_bits()))
                .map(|(_, v)| v.clone())
                .ok_or_else(|| ogeom_err!(Construction, "a cut vertex is lost")),
        }
    };

    // The rings as directed pieces.
    let mut items: Vec<Vec<Item>> = Vec::new();
    let mut read = chart.traversals.iter();
    for ring in &chart.rings {
        let mut out = Vec::new();
        for o in ring {
            let traversal = read.next();
            let edge = forward(&o.edge);
            let parts = pieces_of
                .iter()
                .find(|(node, _)| *node == edge.node())
                .map_or_else(|| vec![(edge.clone(), 0.0, 1.0)], |(_, p)| p.clone());
            let ordered: Parts = if o.reversed() {
                parts
                    .into_iter()
                    .rev()
                    .map(|(p, a, b)| (p.reversed(), 1.0 - b, 1.0 - a))
                    .collect()
            } else {
                parts
            };
            for (piece, a, b) in ordered {
                // A whole traversal's points, a 16th apart, are every
                // fourth point of its line: `1.0.mul_add(f, 0.0)` is `f`.
                let polyline: Vec<Point2> = match traversal {
                    Some(t) if a == 0.0 && b == 1.0 => t.line.iter().step_by(4).copied().collect(),
                    _ => (0..=16)
                        .map(|i| o.at((b - a).mul_add(f64::from(i) / 16.0, a), tol))
                        .collect::<OgeomResult<_>>()?,
                };
                let Some((from, _)) = edge_vertices(model, &piece)? else {
                    ogeom_bail!(Construction, "a boundary piece has no vertices");
                };
                out.push(Item {
                    edge: piece,
                    from: from.node(),
                    polyline,
                });
            }
        }
        items.push(out);
    }
    let areas: Vec<f64> = items
        .iter()
        .map(|ring| signed_area(&outline(ring)))
        .collect();
    let outer = (0..areas.len())
        .max_by(|a, b| areas[*a].abs().total_cmp(&areas[*b].abs()))
        .unwrap_or(0);
    let outer_sign = areas.get(outer).copied().unwrap_or(1.0).signum();

    // The new edges, one per segment the stretch runs through.
    let (va, vb) = match &planned.stretch {
        Stretch::Open(a, b) => (vertex_of(a)?, vertex_of(b)?),
        Stretch::Loop => {
            let p = cutter.point(planned.span.0, tol)?;
            let v = model.add_vertex(VertexData::new_in(p, tol));
            (v.clone(), v)
        }
    };
    let (along, edges) = cut_edges(model, cutter, planned.span, &va, &vb, data.surface, tol)?;
    let back: Vec<Item> = along
        .iter()
        .rev()
        .map(|item| -> OgeomResult<Item> {
            let Some((from, _)) = edge_vertices(model, &item.edge.reversed())? else {
                ogeom_bail!(Construction, "a cut edge has no vertices");
            };
            Ok(Item {
                edge: item.edge.reversed(),
                from: from.node(),
                polyline: item.polyline.iter().rev().copied().collect(),
            })
        })
        .collect::<OgeomResult<_>>()?;

    // The pieces' rings: (outer, holes).
    let mut pieces: Vec<(Vec<Item>, Vec<Vec<Item>>)> = Vec::new();
    let probe = |ring: &[Item]| ring[0].polyline[ring[0].polyline.len() / 2];
    match &planned.stretch {
        Stretch::Open(a, b) => {
            let (ra, ia) = junction(&items, va.node(), a.at)?;
            let (rb, ib) = junction(&items, vb.node(), b.at)?;
            if ra != rb {
                ogeom_bail!(
                    Construction,
                    "a curve running from one boundary loop of the face to \
                     another does not divide it"
                );
            }
            let ring = &items[ra];
            let n = ring.len();
            // The ring from one junction up to the other; where both ends
            // are one junction, nothing one way and the whole ring the other.
            let arc = |from: usize, to: usize, whole: bool| -> Vec<Item> {
                let mut out = Vec::new();
                let mut k = from;
                while out.len() < n && (k != to || (whole && out.is_empty())) {
                    out.push(ring[k].clone());
                    k = (k + 1) % n;
                }
                out
            };
            let mut first = arc(ia, ib, false);
            first.extend(back.iter().cloned());
            let mut second = arc(ib, ia, true);
            second.extend(along.iter().cloned());
            let (s1, s2) = (
                signed_area(&outline(&first)) * outer_sign,
                signed_area(&outline(&second)) * outer_sign,
            );
            if ra == outer {
                if s1 <= 0.0 || s2 <= 0.0 {
                    ogeom_bail!(Construction, "the cut does not divide the face in two");
                }
                let (mut h1, mut h2) = (Vec::new(), Vec::new());
                let line1 = outline(&first);
                for (k, hole) in items.iter().enumerate() {
                    if k == ra {
                        continue;
                    }
                    if inside(std::slice::from_ref(&line1), probe(hole)) {
                        h1.push(hole.clone());
                    } else {
                        h2.push(hole.clone());
                    }
                }
                pieces.push((first, h1));
                pieces.push((second, h2));
            } else {
                // A cut from a hole back to it: one loop is a new piece,
                // the other the hole the rest keeps.
                let (fresh, hole) = match (s1 > 0.0, s2 > 0.0) {
                    (true, false) => (first, second),
                    (false, true) => (second, first),
                    _ => ogeom_bail!(Construction, "the cut does not divide the face in two"),
                };
                let line = outline(&fresh);
                let (mut held, mut rest) = (Vec::new(), vec![hole]);
                for (k, ring) in items.iter().enumerate() {
                    if k == ra || k == outer {
                        continue;
                    }
                    if inside(std::slice::from_ref(&line), probe(ring)) {
                        held.push(ring.clone());
                    } else {
                        rest.push(ring.clone());
                    }
                }
                pieces.push((items[outer].clone(), rest));
                pieces.push((fresh, held));
            }
        }
        Stretch::Loop => {
            let (disk, hole) = if signed_area(&outline(&along)) * outer_sign > 0.0 {
                (along, back)
            } else {
                (back, along)
            };
            let line = outline(&disk);
            let (mut held, mut rest) = (Vec::new(), vec![hole]);
            for (k, ring) in items.iter().enumerate() {
                if k == outer {
                    continue;
                }
                if inside(std::slice::from_ref(&line), probe(ring)) {
                    held.push(ring.clone());
                } else {
                    rest.push(ring.clone());
                }
            }
            pieces.push((items[outer].clone(), rest));
            pieces.push((disk, held));
        }
    }

    let mut faces = Vec::with_capacity(pieces.len());
    for (outer_ring, holes) in pieces {
        let mut wires = vec![model.add_wire(&edges_of(&outer_ring))?];
        for hole in holes {
            wires.push(model.add_wire(&edges_of(&hole))?);
        }
        let mut fresh = data.clone();
        fresh.triangulation = None;
        fresh.natural_restriction = false;
        faces.push(model.add_face(fresh, &wires)?);
    }
    reshape.split(&face_fwd, faces);
    Ok(Made {
        reshape,
        edges,
        splits,
    })
}

fn edges_of(ring: &[Item]) -> Vec<Shape> {
    ring.iter().map(|i| i.edge.clone()).collect()
}

fn outline(ring: &[Item]) -> Vec<Point2> {
    ring.iter()
        .flat_map(|i| i.polyline.iter().copied())
        .collect()
}

/// The ring and the index of the piece leaving the vertex `v` nearest the
/// chart point `at`.
fn junction(items: &[Vec<Item>], v: TShapeId, at: Point2) -> OgeomResult<(usize, usize)> {
    let mut best: Option<(usize, usize, f64)> = None;
    for (r, ring) in items.iter().enumerate() {
        for (k, item) in ring.iter().enumerate() {
            if item.from != v {
                continue;
            }
            let d = item.polyline[0].distance(at);
            if best.is_none_or(|(.., held)| d < held) {
                best = Some((r, k, d));
            }
        }
    }
    best.map(|(r, k, _)| (r, k)).ok_or_else(|| {
        ogeom_err!(
            Construction,
            "a cut ends at a vertex the face does not have"
        )
    })
}

/// A stretch's new edges as directed pieces, and each edge with the edge
/// it came from.
type Walked = (Vec<Item>, Vec<(Shape, Shape)>);

/// The edges along `cutter` over `span`, from `from` to `to`, one per
/// segment the span runs through, each with its trace on the surface.
fn cut_edges(
    model: &mut Model,
    cutter: &Cutter,
    span: (f64, f64),
    from: &Shape,
    to: &Shape,
    surface: SurfaceId,
    tol: Tolerances,
) -> OgeomResult<Walked> {
    let eps = cutter.resolution(tol);
    let mut stops = vec![span.0];
    let mut joint = span.0.floor() + 1.0;
    while joint < span.1 - eps {
        if joint > span.0 + eps {
            stops.push(joint);
        }
        joint += 1.0;
    }
    stops.push(span.1);
    // A vertex at each joint, where the two segments meeting there end.
    let mut vertices = vec![from.clone()];
    for &t in &stops[1..stops.len() - 1] {
        let before = cutter.locate(t - 0.5).0.point(1.0, tol)?;
        let after = cutter.point(t, tol)?;
        let at = Point::from_vector((before.to_vector() + after.to_vector()) * 0.5);
        vertices.push(model.add_vertex(VertexData::new_in(at, tol)));
    }
    vertices.push(to.clone());

    let mut items = Vec::with_capacity(stops.len() - 1);
    let mut edges = Vec::with_capacity(stops.len() - 1);
    for (k, w) in stops.windows(2).enumerate() {
        let (segment, f0) = cutter.locate(0.5 * (w[0] + w[1]));
        let base = 0.5f64.mul_add(-(w[1] - w[0]), f0);
        let (f0, f1) = (base, base + (w[1] - w[0]));
        let (t0, t1) = (segment.local(f0), segment.local(f1));
        let range = (t0.min(t1), t0.max(t1));
        let (start, end) = if t0 <= t1 {
            (&vertices[k], &vertices[k + 1])
        } else {
            (&vertices[k + 1], &vertices[k])
        };
        let curve_id = model.geometry_mut().add_curve(segment.curve.clone());
        let mut data = EdgeData::on_curve_in(curve_id, Location::identity(), range, tol);
        let trace = model.geometry_mut().add_pcurve(segment.pcurve.clone());
        data.add(EdgeRepr::PCurve {
            curve: trace,
            surface,
            location: Location::identity(),
            range,
        });
        data.assert_same_parameter(true);
        // The vertices were placed by the edges they cut or as the joints'
        // middles; the new edge's ends reach them within the gap.
        let reach = vertex_point(model, start)?
            .distance(segment.curve.point_at(range.0, tol)?)
            .max(vertex_point(model, end)?.distance(segment.curve.point_at(range.1, tol)?));
        let edge = model.add_edge(data, &[start.clone(), end.clone()])?;
        model.widen(
            &edge,
            Tolerance::new_in(reach.max(segment.tolerance) + tol.confusion(), tol)?,
        )?;
        let walked = if t0 <= t1 {
            edge.clone()
        } else {
            edge.reversed()
        };
        let polyline: Vec<Point2> = (0..=32)
            .map(|i| segment.chart((f1 - f0).mul_add(f64::from(i) / 32.0, f0), tol))
            .collect::<OgeomResult<_>>()?;
        items.push(Item {
            edge: walked,
            from: vertices[k].node(),
            polyline,
        });
        edges.push((segment.source.clone(), edge));
    }
    Ok((items, edges))
}
