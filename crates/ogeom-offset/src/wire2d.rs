//! Offsetting a closed planar wire: the sketch-plane operation everything in
//! this crate stands on.
//!
//! Each edge is offset on its own (a segment to the parallel segment, an arc
//! to the concentric arc) and the corners decide the rest. Where the corner
//! turns *away* from the offset side the pieces separate, and the gap is
//! closed by the chosen join: an arc about the old corner, or the extension
//! of both pieces to their meeting. Where it turns *toward* the offset side
//! the pieces overlap, and both are trimmed to their intersection. The result
//! is a new wire with history: every input edge modified into its offset,
//! every join generated from the corner it rounds.
//!
//! The limits, refused by name: edges that are neither straight nor
//! circular, a corner trim that consumes an offset edge whole, an arc whose
//! concentric offset has no radius left, and an offset that consumes the
//! wire whole. Where the raw offset crosses itself it is split there, and
//! each sub-piece stands or falls by the offset's own definition (a point of
//! the true offset boundary is a full offset from the source, a collapsed
//! sliver is closer), so an offset the collapse severs into islands comes
//! back as a compound of loops.

use ogeom_algo::{
    Built, History, edge_vertices, find_plane, make_edge_between, make_vertex, make_wire,
};
use ogeom_core::{OgeomResult, Tolerances, ogeom_bail};
use ogeom_geom::Curve3d as _;
use ogeom_geom::{CircleCurve, Curve, LineCurve, PlanarCurve};
use ogeom_math::{Circle, Frame, Point, Point2, Vector2};
use ogeom_topo::{Filter, Model, Shape, ShapeType, explore};

/// How a gap at a corner is closed: by a planar wire's offset, or where a
/// thick solid's walls meet across an edge.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Join {
    /// An arc about the old corner, radius the offset: the rounded corner.
    Arc,
    /// Both pieces extended to their meeting: the sharp corner. In a
    /// wire's offset each piece runs on along its own line or circle to
    /// the meeting nearest the corner; curved sides that never meet ahead
    /// of it are refused.
    #[default]
    Intersection,
}

/// A piece of the offset wire, in the plane's own coordinates.
#[derive(Debug, Clone)]
pub(crate) enum Piece {
    Seg {
        from: Point2,
        to: Point2,
    },
    /// Angles are unwrapped along traversal: increasing for a
    /// counter-clockwise piece, decreasing for a clockwise one.
    Arc {
        centre: Point2,
        radius: f64,
        start: f64,
        end: f64,
    },
}

impl Piece {
    pub(crate) fn start_point(&self) -> Point2 {
        match self {
            Self::Seg { from, .. } => *from,
            Self::Arc {
                centre,
                radius,
                start,
                ..
            } => at_angle(*centre, *radius, *start),
        }
    }

    pub(crate) fn end_point(&self) -> Point2 {
        match self {
            Self::Seg { to, .. } => *to,
            Self::Arc {
                centre,
                radius,
                end,
                ..
            } => at_angle(*centre, *radius, *end),
        }
    }

    pub(crate) fn mid_point(&self) -> Point2 {
        match self {
            Self::Seg { from, to } => from.midpoint(*to),
            Self::Arc {
                centre,
                radius,
                start,
                end,
            } => at_angle(*centre, *radius, f64::midpoint(*start, *end)),
        }
    }

    /// Unit tangent along traversal at the start or end.
    pub(crate) fn tangent(&self, at_end: bool) -> Vector2 {
        match self {
            Self::Seg { from, to } => {
                let d = *to - *from;
                d / d.magnitude()
            }
            Self::Arc {
                centre,
                radius,
                start,
                end,
            } => {
                let a = if at_end { *end } else { *start };
                let radial = (at_angle(*centre, *radius, a) - *centre) / *radius;
                let ccw = end > start;
                if ccw {
                    Vector2::new(-radial.y, radial.x)
                } else {
                    Vector2::new(radial.y, -radial.x)
                }
            }
        }
    }
}

pub(crate) fn at_angle(centre: Point2, radius: f64, angle: f64) -> Point2 {
    Point2::new(
        radius.mul_add(angle.cos(), centre.x),
        radius.mul_add(angle.sin(), centre.y),
    )
}

/// Twice the signed area of a circular segment of unit radius. For a
/// shallow arc the sector and triangle agree to first order. Below one
/// radian the series through θ¹⁷ leaves at most |θ|¹⁹/19!, less than a
/// rounding unit of the difference.
fn circular_segment(sweep: f64) -> f64 {
    if sweep.abs() >= 1.0 {
        return sweep - sweep.sin();
    }
    let square = sweep * sweep;
    let mut term = sweep * square / 6.0;
    let mut sum = term;
    for n in (5..=17).step_by(2) {
        term *= -square / f64::from(n * (n - 1));
        sum += term;
    }
    sum
}

/// The chords form a polygon about the first vertex. Each arc contributes
/// its signed circular segment as well, even for a sweep past half a turn.
fn twice_signed_area(pieces: &[Piece]) -> f64 {
    // A thin loop can leave only the low bits of two opposing walks.
    let (mut sum, mut correction) = (0.0_f64, 0.0);
    let mut add = |term: f64| {
        let next = sum + term;
        correction += if sum.abs() >= term.abs() {
            (sum - next) + term
        } else {
            (term - next) + sum
        };
        sum = next;
    };
    let mut anchor = None;
    let mut previous = Vector2::new(0.0, 0.0);
    for piece in pieces {
        let p = piece.start_point();
        let current = p - *anchor.get_or_insert(p);
        add(previous.cross(current));
        previous = current;
        if let Piece::Arc {
            radius, start, end, ..
        } = piece
        {
            add(radius * radius * circular_segment(end - start));
        }
    }
    sum + correction
}

/// Offset a closed planar wire by `offset`: positive moves outward, away from
/// the enclosed region, negative moves inward.
///
/// The wire's edges must be straight or circular. Gaps at corners are closed
/// per `join`; overlaps are trimmed to the pieces' intersection. The history
/// reports every input edge modified into its offset piece, every join
/// generated from the corner vertex it replaces, and the wire modified into
/// the result. Where the offset collapses, the result bounds the region at
/// the offset or more from the wire: a stretch two pieces share running the
/// same way is kept once, and one they share running opposite ways is
/// dropped. An offset the collapse severs into islands is a compound of
/// wires.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if the wire is
/// open or not planar, an edge is neither straight nor circular, the offset
/// consumes an edge or an arc's radius, an `Intersection` join's curved
/// sides never meet, or the collapse consumes the wire whole.
pub fn offset_wire(
    model: &mut Model,
    wire: &Shape,
    offset: f64,
    join: Join,
    tol: Tolerances,
) -> OgeomResult<Built> {
    if !offset.is_finite() || offset.abs() <= tol.confusion() {
        ogeom_bail!(Construction, "an offset of {offset} moves nothing");
    }
    if model.kind_of(wire)? != ShapeType::Wire {
        ogeom_bail!(Construction, "offsetting starts from a wire");
    }
    let open = !ogeom_algo::is_wire_closed(model, wire, tol)?;
    let plane = match find_plane(model, wire, tol)? {
        Some(plane) => plane,
        None if open => {
            // A straight open path spans no plane of its own; its outline
            // is symmetric about it, so any plane holding the line serves.
            let ends = explore(model, wire, Filter::OfType(ShapeType::Vertex))?;
            let mut points = Vec::new();
            for v in &ends {
                if let Some(data) = model.node(v).and_then(|n| n.data().as_vertex()) {
                    points.push(v.transform(model.datums())?.apply(data.point));
                }
            }
            if points.len() < 2 {
                ogeom_bail!(Construction, "the wire is not planar");
            }
            let along = ogeom_math::Direction::new(points[1] - points[0], tol)?;
            let reference = if along.vector().cross(ogeom_math::Vector::Z).magnitude() > 0.5 {
                ogeom_math::Direction::Z
            } else {
                ogeom_math::Direction::X
            };
            let normal = ogeom_math::Direction::new(along.vector().cross(reference.vector()), tol)?;
            ogeom_math::Plane::through(points[0], normal)
        }
        None => ogeom_bail!(Construction, "the wire is not planar"),
    };
    let frame = plane.frame();
    let flat = |p: Point| {
        let local = frame.to_local(p);
        Point2::new(local.x, local.y)
    };

    // Reversing the wire reverses both the edges and their order.
    let edges = model.ordered_children_of(wire)?;
    let mut pieces = read_pieces(model, &edges, &flat, tol)?;

    // An open wire offsets on both sides and closes over its ends: the
    // outline of the thick path. The return pass is the same pieces walked
    // backwards, and every corner rule below then applies unchanged: the
    // ends become 180-degree corners, which is what the caps close.
    let source_count = pieces.len();
    if open {
        for piece in pieces.clone().iter().rev() {
            pieces.push(match piece {
                Piece::Seg { from, to } => Piece::Seg {
                    from: *to,
                    to: *from,
                },
                Piece::Arc {
                    centre,
                    radius,
                    start,
                    end,
                } => Piece::Arc {
                    centre: *centre,
                    radius: *radius,
                    start: *end,
                    end: *start,
                },
            });
        }
    }

    // A closed wire's winding decides which side is out. An open path's
    // outline encloses nothing yet, so its side is fixed.
    let offset = if open { offset.abs() } else { offset };
    let winding = if open {
        1.0
    } else {
        let area = twice_signed_area(&pieces);
        // `area` is twice the area enclosed, held to a strip half a
        // confusion distance wide along the diagonal of the box about the
        // wire's pieces, the diagonal taken no longer than a millimetre: a
        // wire a millimetre across or more is read by a fixed area, a
        // smaller one by its width, so a wire a few micrometres across
        // still encloses one.
        let (mut low, mut high) = (
            Point2::new(f64::MAX, f64::MAX),
            Point2::new(f64::MIN, f64::MIN),
        );
        let mut take = |p: Point2, reach: f64| {
            low = Point2::new(low.x.min(p.x - reach), low.y.min(p.y - reach));
            high = Point2::new(high.x.max(p.x + reach), high.y.max(p.y + reach));
        };
        for piece in &pieces {
            match piece {
                Piece::Seg { from, to } => {
                    take(*from, 0.0);
                    take(*to, 0.0);
                }
                Piece::Arc { centre, radius, .. } => take(*centre, *radius),
            }
        }
        let span = if pieces.is_empty() {
            0.0
        } else {
            low.distance(high)
        };
        let millimetre = 1.0 / tol.unit();
        if area.abs() <= tol.confusion() * (span.min(millimetre) / millimetre) {
            ogeom_bail!(Construction, "the wire encloses no area to offset");
        }
        area.signum()
    };
    // Rotating the traversal tangent by -90° (times the winding) points out
    // of the enclosed region; `offset` moves along it.
    let outward = |tangent: Vector2| Vector2::new(tangent.y, -tangent.x) * winding;

    // Each piece offset on its own support.
    let mut moved: Vec<Piece> = Vec::with_capacity(pieces.len());
    for piece in &pieces {
        match piece {
            Piece::Seg { from, to } => {
                let shift = outward(piece.tangent(false)) * offset;
                moved.push(Piece::Seg {
                    from: *from + shift,
                    to: *to + shift,
                });
            }
            Piece::Arc {
                centre,
                radius,
                start,
                end,
            } => {
                // Whether "outward" is radially out here depends on the arc's
                // own sweep against the wire's winding; the midpoint says.
                let mid = f64::midpoint(*start, *end);
                let radial = (at_angle(*centre, *radius, mid) - *centre) / *radius;
                let tangent_mid = if end > start {
                    Vector2::new(-radial.y, radial.x)
                } else {
                    Vector2::new(radial.y, -radial.x)
                };
                let sign = outward(tangent_mid).dot(radial).signum();
                let grown = radius + offset * sign;
                if grown <= tol.confusion() {
                    ogeom_bail!(
                        Construction,
                        "the offset consumes the arc's radius entirely"
                    );
                }
                moved.push(Piece::Arc {
                    centre: *centre,
                    radius: grown,
                    start: *start,
                    end: *end,
                });
            }
        }
    }

    let n = moved.len();
    let mut chain: Vec<(Piece, Provenance)> = Vec::with_capacity(n * 2);
    for (i, piece) in moved.iter().enumerate() {
        chain.push((piece.clone(), Provenance::Offset(i)));
    }
    // Corners, walked over the original geometry: the turn between the
    // incoming and outgoing tangents against the offset side says gap or
    // overlap.
    for i in 0..n {
        let j = (i + 1) % n;
        let turn = pieces[i].tangent(true).cross(pieces[j].tangent(false));
        let at_i = chain
            .iter()
            .position(|(_, p)| *p == Provenance::Offset(i))
            .unwrap_or(0);
        let at_j = chain
            .iter()
            .position(|(_, p)| *p == Provenance::Offset(j))
            .unwrap_or(0);
        let e = chain[at_i].0.end_point();
        let s = chain[at_j].0.start_point();
        if e.distance(s) <= tol.confusion() * 10.0 {
            continue; // Tangent-continuous: nothing to do.
        }
        let corner = pieces[i].end_point();
        // A 180-degree corner (an open path's end) is a gap whatever the
        // turn's vanishing cross product says.
        let is_cap =
            turn.abs() <= 1e-9 && pieces[i].tangent(true).dot(pieces[j].tangent(false)) < 0.0;
        if is_cap && join == Join::Intersection {
            // The square cap: both offsets extended one width past the end,
            // joined across.
            let d = pieces[i].tangent(true);
            let e_ext = e + d * offset.abs();
            let s_ext = s + d * offset.abs();
            chain.insert(
                at_i + 1,
                (Piece::Seg { from: e, to: e_ext }, Provenance::Join(i)),
            );
            chain.insert(
                at_i + 2,
                (
                    Piece::Seg {
                        from: e_ext,
                        to: s_ext,
                    },
                    Provenance::Join(i),
                ),
            );
            chain.insert(
                at_i + 3,
                (Piece::Seg { from: s_ext, to: s }, Provenance::Join(i)),
            );
            continue;
        }
        if is_cap || turn * offset * winding > 0.0 {
            // Gap.
            match join {
                Join::Arc => {
                    let a0 = (e - corner).y.atan2((e - corner).x);
                    let mut a1 = (s - corner).y.atan2((s - corner).x);
                    // The short way round is the way the gap opens, and a
                    // cap's exact semicircle has no short way, so the end
                    // tangent breaks the tie: the cap bulges past the end,
                    // not back through the path.
                    let tau = core::f64::consts::TAU;
                    while a1 - a0 > core::f64::consts::PI {
                        a1 -= tau;
                    }
                    while a0 - a1 > core::f64::consts::PI {
                        a1 += tau;
                    }
                    if ((a1 - a0).abs() - core::f64::consts::PI).abs() < 1e-9 {
                        let mid = at_angle(corner, offset.abs(), f64::midpoint(a0, a1));
                        let ahead = pieces[i].tangent(true);
                        if (mid - corner).dot(ahead) < 0.0 {
                            a1 -= tau * (a1 - a0).signum();
                        }
                    }
                    chain.insert(
                        at_i + 1,
                        (
                            Piece::Arc {
                                centre: corner,
                                radius: offset.abs(),
                                start: a0,
                                end: a1,
                            },
                            Provenance::Join(i),
                        ),
                    );
                }
                Join::Intersection => {
                    let (a, b) = extended_to_meeting(&chain[at_i].0, &chain[at_j].0, corner, tol)?;
                    chain[at_i].0 = a;
                    chain[at_j].0 = b;
                }
            }
        } else {
            // Overlap: trim both to the crossing nearest the corner.
            let met = nearest_crossing(&chain[at_i].0, &chain[at_j].0, corner, tol)?;
            trim_end(&mut chain[at_i].0, met, tol)?;
            trim_start(&mut chain[at_j].0, met, tol)?;
        }
    }
    // Consumed pieces are the collapse announcing itself; drop them and let
    // the distance filter and the reconnection below say what survives.
    chain.retain(|(piece, _)| match piece {
        Piece::Seg { from, to } => from.distance(*to) > tol.confusion(),
        Piece::Arc { start, end, .. } => (end - start).abs() > tol.parametric(),
    });
    if chain.is_empty() {
        ogeom_bail!(Construction, "the offset consumes the wire whole");
    }

    // Where the raw offset crosses itself, split; every sub-piece then
    // stands or falls by the offset's own definition: a point of the true
    // offset boundary is a full offset from the source, and a collapsed
    // sliver is closer.
    let m = chain.len();
    let mut cuts: Vec<Vec<Point2>> = vec![Vec::new(); m];
    for i in 0..m {
        for j in i + 1..m {
            if j == i + 1 || (i == 0 && j == m - 1) {
                continue;
            }
            let (a, b) = (&chain[i].0, &chain[j].0);
            if same_support(a, b, tol) {
                // Pieces on one line or circle meet in a stretch, not a
                // crossing: each is cut where the other ends inside it.
                for p in [b.start_point(), b.end_point()] {
                    if lies_inside(a, p, tol) {
                        cuts[i].push(p);
                    }
                }
                for p in [a.start_point(), a.end_point()] {
                    if lies_inside(b, p, tol) {
                        cuts[j].push(p);
                    }
                }
                continue;
            }
            for p in crossings(a, b, tol)? {
                if within(a, p, tol) && within(b, p, tol) {
                    cuts[i].push(p);
                    cuts[j].push(p);
                }
            }
        }
    }
    let mut resolved: Vec<(Piece, Provenance)> = Vec::new();
    for (k, (piece, provenance)) in chain.iter().enumerate() {
        for sub in split_at(piece, &cuts[k]) {
            resolved.push((sub, *provenance));
        }
    }

    // Measured to the source pieces themselves: a sampled arc lies inside
    // its circle by its chords' sag, which can exceed the margin below.
    let source_distance = |p: Point2| -> f64 {
        pieces
            .iter()
            .take(source_count)
            .map(|piece| distance_to_piece(piece, p))
            .fold(f64::INFINITY, f64::min)
    };
    let keep_beyond = offset.abs() - (tol.confusion() * 1e3).max(offset.abs() * 1e-3);
    let had_cuts = cuts.iter().any(|c| !c.is_empty());
    let survivors: Vec<(Piece, Provenance)> = resolved
        .into_iter()
        .filter(|(piece, _)| source_distance(piece.mid_point()) >= keep_beyond)
        .collect();
    // The result bounds the region at the offset or more from the source.
    // Two survivors on the same span running the same way are one stretch
    // of that boundary, kept once; running opposite ways they bound a
    // sliver with no inside, and both go.
    let eps = tol.confusion() * 100.0;
    let near = |p: Point2, q: Point2| p.distance(q) <= eps;
    let mut dropped = vec![false; survivors.len()];
    for i in 0..survivors.len() {
        for j in i + 1..survivors.len() {
            if dropped[i] || dropped[j] {
                continue;
            }
            let (a, b) = (&survivors[i].0, &survivors[j].0);
            if !near(a.mid_point(), b.mid_point()) || !same_support(a, b, tol) {
                continue;
            }
            if near(a.start_point(), b.start_point()) && near(a.end_point(), b.end_point()) {
                dropped[j] = true;
            } else if near(a.start_point(), b.end_point()) && near(a.end_point(), b.start_point()) {
                dropped[i] = true;
                dropped[j] = true;
            }
        }
    }
    let survivors: Vec<(Piece, Provenance)> = survivors
        .into_iter()
        .zip(dropped)
        .filter_map(|(piece, gone)| (!gone).then_some(piece))
        .collect();
    if survivors.is_empty() {
        ogeom_bail!(Construction, "the offset consumes the wire whole");
    }

    // Reconnect the survivors into loops by endpoint adjacency.
    let loops: Vec<Vec<(Piece, Provenance)>> = if !had_cuts && survivors.len() == chain.len() {
        vec![survivors]
    } else {
        let mut pool = survivors;
        let mut out: Vec<Vec<(Piece, Provenance)>> = Vec::new();
        while let Some(first) = pool.pop() {
            let mut current = vec![first];
            loop {
                let tail = current.last().map(|(p, _)| p.end_point());
                let Some(tail) = tail else { break };
                let head = current.first().map(|(p, _)| p.start_point());
                if head.is_some_and(|h| h.distance(tail) <= eps) && current.len() > 1 {
                    out.push(current);
                    break;
                }
                let Some(next) = pool
                    .iter()
                    .position(|(p, _)| p.start_point().distance(tail) <= eps)
                else {
                    // An open fragment closes nothing; the collapse ate its
                    // continuation.
                    break;
                };
                current.push(pool.remove(next));
            }
        }
        if out.is_empty() {
            ogeom_bail!(
                Construction,
                "the offset's survivors close no loop; the collapse consumed \
                 the wire"
            );
        }
        out
    };

    // Lift each loop back to space and rebuild, vertices shared along the
    // way. One loop is a wire; a collapse that split the offset into islands
    // is a compound of them.
    let mut history = History::new();
    let mut wires: Vec<Shape> = Vec::new();
    for ring in &loops {
        let (built, new_edges) = build_ring(model, &frame, ring, tol)?;
        for ((_, provenance), edge) in ring.iter().zip(new_edges) {
            match provenance {
                Provenance::Offset(i) => history.modify(&edges[i % edges.len()], edge),
                Provenance::Join(i) => {
                    // The join stands where the corner vertex stood; for an
                    // open path's cap, the end vertex itself.
                    if let Some((_, corner_vertex)) = edge_vertices(model, &edges[i % edges.len()])?
                    {
                        history.generate(&corner_vertex, edge);
                    }
                }
            }
        }
        wires.push(built);
    }
    let shape = if wires.len() == 1 {
        wires.remove(0)
    } else {
        ogeom_algo::build::make_compound(model, &wires)?.shape
    };
    history.modify(wire, shape.clone());
    Ok(Built::new(shape, history))
}

/// Every edge of `edges` as a piece in plane coordinates, in the order given.
pub(crate) fn read_pieces(
    model: &Model,
    edges: &[Shape],
    flat: &dyn Fn(Point) -> Point2,
    tol: Tolerances,
) -> OgeomResult<Vec<Piece>> {
    let mut pieces: Vec<Piece> = Vec::with_capacity(edges.len());
    for edge in edges {
        let Some((curve, range)) = ogeom_algo::placed_edge_curve(model, edge, tol)? else {
            ogeom_bail!(Construction, "an edge has no curve to offset");
        };
        let Some((sv, ev)) = edge_vertices(model, edge)? else {
            ogeom_bail!(Construction, "an edge has no bounding vertices");
        };
        let position = |v: &Shape| -> OgeomResult<Point> {
            let Some(node) = model.node(v) else {
                ogeom_bail!(Dangling, "vertex is not in this model");
            };
            let Some(data) = node.data().as_vertex() else {
                ogeom_bail!(Construction, "vertex node holds no point");
            };
            Ok(v.transform(model.datums())?.apply(data.point))
        };
        let from = flat(position(&sv)?);
        let to = flat(position(&ev)?);
        match &curve {
            Curve::Line(_) => pieces.push(Piece::Seg { from, to }),
            Curve::Circle(c) => {
                let centre = flat(c.circle().centre());
                let radius = c.circle().radius();
                let mid = flat(curve.point_at(f64::midpoint(range.0, range.1), tol)?);
                // The traversal's sweep direction, read from three points of
                // the arc rather than from flags that compose.
                let ccw = (mid - from).cross(to - mid) > 0.0;
                let a0 = (from - centre).y.atan2((from - centre).x);
                let mut a1 = (to - centre).y.atan2((to - centre).x);
                let tau = core::f64::consts::TAU;
                if ccw {
                    while a1 <= a0 + tol.parametric() {
                        a1 += tau;
                    }
                } else {
                    while a1 >= a0 - tol.parametric() {
                        a1 -= tau;
                    }
                }
                pieces.push(Piece::Arc {
                    centre,
                    radius,
                    start: a0,
                    end: a1,
                });
            }
            _ => ogeom_bail!(
                Construction,
                "offsetting an edge that is neither straight nor circular \
                 needs the offset-curve machinery; see docs/CAPABILITIES.md, offset.wire-offset"
            ),
        }
    }
    Ok(pieces)
}

/// Lift a closed ring of pieces back to space as a wire, vertices shared
/// along the way. Returns the wire and its edges, one per piece in order.
pub(crate) fn build_ring<P>(
    model: &mut Model,
    frame: &Frame,
    ring: &[(Piece, P)],
    tol: Tolerances,
) -> OgeomResult<(Shape, Vec<Shape>)> {
    let lift = |p: Point2| frame.origin() + frame.x().vector() * p.x + frame.y().vector() * p.y;
    let normal = frame.z();
    let x_ref = frame.x();
    let count = ring.len();
    let mut new_edges: Vec<Shape> = Vec::with_capacity(count);
    let vertices: Vec<Shape> = (0..count)
        .map(|k| make_vertex(model, lift(ring[k].0.start_point())).shape)
        .collect();
    for (k, (piece, _)) in ring.iter().enumerate() {
        let from = &vertices[k];
        let to = &vertices[(k + 1) % count];
        let built = match piece {
            Piece::Seg { from: a, to: b } => {
                let line = LineCurve::segment(lift(*a), lift(*b), tol)?;
                let curve = Curve::Line(line);
                let domain = curve.domain();
                make_edge_between(model, curve, domain, from, to, tol)?.shape
            }
            Piece::Arc {
                centre,
                radius,
                start,
                end,
            } => {
                // Always built counter-clockwise about the plane normal;
                // a clockwise piece enters the wire reversed.
                let ccw = end > start;
                let circle =
                    Circle::new(Frame::new(lift(*centre), normal, x_ref, tol)?, *radius, tol)?;
                let curve = Curve::Circle(CircleCurve::new(circle));
                let (lo, hi) = if ccw { (*start, *end) } else { (*end, *start) };
                let (va, vb) = if ccw { (from, to) } else { (to, from) };
                let edge = make_edge_between(model, curve, (lo, hi), va, vb, tol)?.shape;
                if ccw { edge } else { edge.reversed() }
            }
        };
        new_edges.push(built);
    }
    let wire = make_wire(model, &new_edges, tol)?.shape;
    Ok((wire, new_edges))
}

/// Extend `a`'s end and `b`'s start along their own line or circle to where
/// the two meet, the meeting nearest `corner`: the sharp corner across a
/// gap. Two lines meet where they cross; a line and a circle, or two
/// circles, may not meet at all, and then the join is refused by name.
pub(crate) fn extended_to_meeting(
    a: &Piece,
    b: &Piece,
    corner: Point2,
    tol: Tolerances,
) -> OgeomResult<(Piece, Piece)> {
    if let (Piece::Seg { from: f1, to: t1 }, Piece::Seg { from: f2, to: t2 }) = (a, b) {
        let met = intersect_lines(*f1, *t1, *f2, *t2, tol)?;
        return Ok((
            Piece::Seg { from: *f1, to: met },
            Piece::Seg { from: met, to: *t2 },
        ));
    }
    support_meetings(a, b, tol)
        .into_iter()
        .filter_map(|p| Some((p, extended_end(a, p, tol)?, extended_start(b, p, tol)?)))
        .min_by(|x, y| {
            x.0.distance(corner)
                .partial_cmp(&y.0.distance(corner))
                .unwrap_or(core::cmp::Ordering::Equal)
        })
        .map(|(_, a, b)| (a, b))
        .ok_or_else(|| {
            ogeom_core::ogeom_err!(
                Construction,
                "an intersection join finds no meeting: the curved sides, \
                 extended along their circles, never cross ahead of the corner; \
                 use the arc join"
            )
        })
}

/// Where the unbounded supports of two pieces (a line, a full circle)
/// meet. A tangency within tolerance counts once.
fn support_meetings(a: &Piece, b: &Piece, tol: Tolerances) -> Vec<Point2> {
    let eps = tol.confusion();
    let line_circle = |from: Point2, to: Point2, centre: Point2, radius: f64| -> Vec<Point2> {
        let d = (to - from) / (to - from).magnitude();
        let w = from - centre;
        let along = -w.dot(d);
        let foot = from + d * along;
        let off = foot.distance(centre);
        if off > radius + eps {
            return Vec::new();
        }
        let half = (radius * radius - off * off).max(0.0).sqrt();
        if half <= eps {
            return vec![foot];
        }
        vec![foot - d * half, foot + d * half]
    };
    match (a, b) {
        (Piece::Seg { from, to }, Piece::Arc { centre, radius, .. })
        | (Piece::Arc { centre, radius, .. }, Piece::Seg { from, to }) => {
            line_circle(*from, *to, *centre, *radius)
        }
        (
            Piece::Arc {
                centre: c1,
                radius: r1,
                ..
            },
            Piece::Arc {
                centre: c2,
                radius: r2,
                ..
            },
        ) => {
            let span = c2.distance(*c1);
            if span <= eps || span > r1 + r2 + eps || span < (r1 - r2).abs() - eps {
                return Vec::new();
            }
            let u = (*c2 - *c1) / span;
            let along = (r1 * r1 - r2 * r2 + span * span) / (2.0 * span);
            let foot = *c1 + u * along;
            let half = (r1 * r1 - along * along).max(0.0).sqrt();
            let normal = Vector2::new(-u.y, u.x);
            if half <= eps {
                return vec![foot];
            }
            vec![foot - normal * half, foot + normal * half]
        }
        (Piece::Seg { .. }, Piece::Seg { .. }) => Vec::new(),
    }
}

/// `piece` with its end carried forward along its support to `p`, if `p`
/// lies on the support ahead of the end (less than half a turn ahead on a
/// circle).
fn extended_end(piece: &Piece, p: Point2, tol: Tolerances) -> Option<Piece> {
    match piece {
        Piece::Seg { from, to } => {
            let d = (*to - *from) / (*to - *from).magnitude();
            ((p - *to).dot(d) >= -tol.confusion()).then_some(Piece::Seg { from: *from, to: p })
        }
        Piece::Arc {
            centre,
            radius,
            start,
            end,
        } => {
            let sense = (end - start).signum();
            let ahead = arc_advance(*centre, p, *end, sense, *radius, tol)?;
            let end = end + sense * ahead;
            ((end - start).abs() < core::f64::consts::TAU).then_some(Piece::Arc {
                centre: *centre,
                radius: *radius,
                start: *start,
                end,
            })
        }
    }
}

/// `piece` with its start carried back along its support to `p`, if `p`
/// lies on the support behind the start.
fn extended_start(piece: &Piece, p: Point2, tol: Tolerances) -> Option<Piece> {
    match piece {
        Piece::Seg { from, to } => {
            let d = (*to - *from) / (*to - *from).magnitude();
            ((*from - p).dot(d) >= -tol.confusion()).then_some(Piece::Seg { from: p, to: *to })
        }
        Piece::Arc {
            centre,
            radius,
            start,
            end,
        } => {
            let sense = (end - start).signum();
            let behind = arc_advance(*centre, p, *start, -sense, *radius, tol)?;
            let start = start - sense * behind;
            ((end - start).abs() < core::f64::consts::TAU).then_some(Piece::Arc {
                centre: *centre,
                radius: *radius,
                start,
                end: *end,
            })
        }
    }
}

/// How far, in angle, `p` stands from the angle `from` on a circle about
/// `centre`, turning in `sense`; `None` past half a turn.
fn arc_advance(
    centre: Point2,
    p: Point2,
    from: f64,
    sense: f64,
    radius: f64,
    tol: Tolerances,
) -> Option<f64> {
    let tau = core::f64::consts::TAU;
    let a = (p - centre).y.atan2((p - centre).x);
    let mut ahead = ((a - from) * sense).rem_euclid(tau);
    if (tau - ahead) * radius <= tol.confusion() {
        ahead = 0.0;
    }
    (ahead < core::f64::consts::PI).then_some(ahead)
}

/// Split a piece at the given points on it, in traversal order.
pub(crate) fn split_at(piece: &Piece, points: &[Point2]) -> Vec<Piece> {
    if points.is_empty() {
        return vec![piece.clone()];
    }
    match piece {
        Piece::Seg { from, to } => {
            let d = *to - *from;
            let len = d.magnitude();
            let mut ts: Vec<f64> = points
                .iter()
                .map(|p| (*p - *from).dot(d / len))
                .filter(|t| *t > 1e-12 && *t < len - 1e-12)
                .collect();
            ts.sort_by(|a, b| a.partial_cmp(b).unwrap_or(core::cmp::Ordering::Equal));
            ts.dedup_by(|a, b| (*a - *b).abs() < 1e-12);
            let mut out = Vec::with_capacity(ts.len() + 1);
            let mut last = *from;
            for t in ts {
                let p = *from + (d / len) * t;
                out.push(Piece::Seg { from: last, to: p });
                last = p;
            }
            out.push(Piece::Seg {
                from: last,
                to: *to,
            });
            out
        }
        Piece::Arc {
            centre,
            radius,
            start,
            end,
        } => {
            let toward = (end - start).signum();
            let mut ts: Vec<f64> = points
                .iter()
                .filter_map(|p| {
                    let v = *p - *centre;
                    let mut a = v.y.atan2(v.x);
                    let tau = core::f64::consts::TAU;
                    while (a - start) * toward < 0.0 {
                        a += tau * toward;
                    }
                    while (a - end) * toward > 0.0 {
                        a -= tau * toward;
                    }
                    ((a - start) * toward > 1e-12 && (end - a) * toward > 1e-12).then_some(a)
                })
                .collect();
            ts.sort_by(|a, b| {
                ((a - start) * toward)
                    .partial_cmp(&((b - start) * toward))
                    .unwrap_or(core::cmp::Ordering::Equal)
            });
            ts.dedup_by(|a, b| (*a - *b).abs() < 1e-12);
            let mut out = Vec::with_capacity(ts.len() + 1);
            let mut last = *start;
            for t in ts {
                out.push(Piece::Arc {
                    centre: *centre,
                    radius: *radius,
                    start: last,
                    end: t,
                });
                last = t;
            }
            out.push(Piece::Arc {
                centre: *centre,
                radius: *radius,
                start: last,
                end: *end,
            });
            out
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Provenance {
    Offset(usize),
    Join(usize),
}

/// Where two infinite lines through the segments meet.
pub(crate) fn intersect_lines(
    f1: Point2,
    t1: Point2,
    f2: Point2,
    t2: Point2,
    tol: Tolerances,
) -> OgeomResult<Point2> {
    let d1 = t1 - f1;
    let d2 = t2 - f2;
    let cross = d1.cross(d2);
    if cross.abs() <= tol.angular() * d1.magnitude() * d2.magnitude() {
        ogeom_bail!(Construction, "parallel sides never meet at a corner");
    }
    let t = (f2 - f1).cross(d2) / cross;
    Ok(f1 + d1 * t)
}

/// The crossing of two pieces nearest `corner`.
pub(crate) fn nearest_crossing(
    a: &Piece,
    b: &Piece,
    corner: Point2,
    tol: Tolerances,
) -> OgeomResult<Point2> {
    let candidates = crossings(a, b, tol)?;
    candidates
        .into_iter()
        .min_by(|p, q| {
            p.distance(corner)
                .partial_cmp(&q.distance(corner))
                .unwrap_or(core::cmp::Ordering::Equal)
        })
        .ok_or_else(|| {
            ogeom_core::ogeom_err!(
                Construction,
                "overlapping offset pieces never cross; the offset collapses \
                 here"
            )
        })
}

/// All crossings of the two pieces' supports.
pub(crate) fn crossings(a: &Piece, b: &Piece, tol: Tolerances) -> OgeomResult<Vec<Point2>> {
    let support = |p: &Piece| -> OgeomResult<PlanarCurve> {
        Ok(match p {
            Piece::Seg { from, to } => ogeom_geom::Line2d::segment(*from, *to, tol)?.into(),
            Piece::Arc { centre, radius, .. } => {
                ogeom_geom::Circle2d::new(ogeom_math::Circle2::new(
                    ogeom_math::Frame2::new(*centre, ogeom_math::Direction2::X),
                    *radius,
                    tol,
                )?)
                .into()
            }
        })
    };
    let found = ogeom_intersect::intersect_curves_2d(
        &support(a)?,
        &support(b)?,
        ogeom_intersect::CurveCurveOptions::for_tolerances(tol),
        tol,
    )?;
    Ok(found.crossings.into_iter().map(|c| c.point).collect())
}

/// How far `p` stands from a piece: from a segment, to its nearest point;
/// from an arc, radially when `p`'s angle falls within the arc's span, else
/// to the nearer end.
pub(crate) fn distance_to_piece(piece: &Piece, p: Point2) -> f64 {
    match piece {
        Piece::Seg { from, to } => {
            let d = *to - *from;
            let len2 = d.dot(d);
            let t = if len2 > 0.0 {
                ((p - *from).dot(d) / len2).clamp(0.0, 1.0)
            } else {
                0.0
            };
            p.distance(*from + d * t)
        }
        Piece::Arc {
            centre,
            radius,
            start,
            end,
        } => {
            let (lo, hi) = if end > start {
                (*start, *end)
            } else {
                (*end, *start)
            };
            let r = p - *centre;
            let folded = lo + (r.y.atan2(r.x) - lo).rem_euclid(core::f64::consts::TAU);
            if folded <= hi {
                (r.magnitude() - radius).abs()
            } else {
                p.distance(at_angle(*centre, *radius, lo))
                    .min(p.distance(at_angle(*centre, *radius, hi)))
            }
        }
    }
}

/// Whether two pieces lie on one line, or on one circle.
pub(crate) fn same_support(a: &Piece, b: &Piece, tol: Tolerances) -> bool {
    let eps = tol.confusion() * 100.0;
    match (a, b) {
        (Piece::Seg { from, to }, Piece::Seg { .. }) => {
            let d = (*to - *from) / (*to - *from).magnitude();
            [b.start_point(), b.end_point()]
                .iter()
                .all(|p| d.cross(*p - *from).abs() <= eps)
        }
        (
            Piece::Arc {
                centre: c1,
                radius: r1,
                ..
            },
            Piece::Arc {
                centre: c2,
                radius: r2,
                ..
            },
        ) => c1.distance(*c2) <= eps && (r1 - r2).abs() <= eps,
        _ => false,
    }
}

/// Whether `p` lies on the piece, strictly between its ends.
pub(crate) fn lies_inside(piece: &Piece, p: Point2, tol: Tolerances) -> bool {
    distance_to_piece(piece, p) <= tol.confusion() * 100.0 && within(piece, p, tol)
}

/// Whether a support crossing lands within the piece's own span, endpoints
/// excluded.
pub(crate) fn within(piece: &Piece, p: Point2, tol: Tolerances) -> bool {
    let margin = tol.confusion() * 100.0;
    match piece {
        Piece::Seg { from, to } => {
            let d = *to - *from;
            let len = d.magnitude();
            let t = (p - *from).dot(d / len);
            t > margin && t < len - margin
        }
        Piece::Arc {
            centre,
            radius,
            start,
            end,
        } => {
            let a = (p - *centre).y.atan2((p - *centre).x);
            let (lo, hi) = if end > start {
                (*start, *end)
            } else {
                (*end, *start)
            };
            let tau = core::f64::consts::TAU;
            let mut folded = a;
            while folded < lo {
                folded += tau;
            }
            folded > lo + margin / radius && folded < hi - margin / radius
        }
    }
}

/// Trim a piece's end back to `at`.
pub(crate) fn trim_end(piece: &mut Piece, at: Point2, tol: Tolerances) -> OgeomResult<()> {
    match piece {
        Piece::Seg { from, to } => {
            let d = (*to - *from).magnitude();
            let kept = (at - *from).dot((*to - *from) / d);
            if kept <= tol.confusion() {
                ogeom_bail!(Construction, "the trim consumes the offset edge whole");
            }
            *to = at;
        }
        Piece::Arc {
            centre,
            radius,
            start,
            end,
        } => {
            let a = (at - *centre).y.atan2((at - *centre).x);
            *end = align_angle(a, *start, *end, *radius, tol)?;
        }
    }
    Ok(())
}

/// Trim a piece's start forward to `at`.
pub(crate) fn trim_start(piece: &mut Piece, at: Point2, tol: Tolerances) -> OgeomResult<()> {
    match piece {
        Piece::Seg { from, to } => {
            let d = (*to - *from).magnitude();
            let kept = (*to - at).dot((*to - *from) / d);
            if kept <= tol.confusion() {
                ogeom_bail!(Construction, "the trim consumes the offset edge whole");
            }
            *from = at;
        }
        Piece::Arc {
            centre,
            radius,
            start,
            end,
        } => {
            let a = (at - *centre).y.atan2((at - *centre).x);
            *start = align_angle(a, *end, *start, *radius, tol)?;
        }
    }
    Ok(())
}

/// Fold `angle` next to the span so the sweep from `anchor` keeps its sense
/// and stays non-empty.
pub(crate) fn align_angle(
    angle: f64,
    anchor: f64,
    replaced: f64,
    radius: f64,
    tol: Tolerances,
) -> OgeomResult<f64> {
    let tau = core::f64::consts::TAU;
    let mut a = angle;
    // Choose the representative nearest the value being replaced.
    while a - replaced > core::f64::consts::PI {
        a -= tau;
    }
    while replaced - a > core::f64::consts::PI {
        a += tau;
    }
    if ((a - anchor).abs() * radius) <= tol.confusion() {
        ogeom_bail!(Construction, "the trim consumes the offset arc whole");
    }
    if (a - anchor).signum() != (replaced - anchor).signum() {
        ogeom_bail!(Construction, "the trim runs past the offset arc's start");
    }
    Ok(a)
}
