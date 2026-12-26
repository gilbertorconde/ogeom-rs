//! Faces from closed planar wires: which wire bounds which face, and which
//! way each one runs.
//!
//! Every edge is read as its exact image in the plane (a line, a conic, a
//! B-spline's projected control net), so nesting, crossing and orientation
//! are decided on the curves themselves and never on a sampled polygon:
//!
//! - Two wires meet where their curves' closed-form or Newton-polished
//!   intersections say they do. Between those points each stretch of the
//!   smaller wire lies wholly on one side of the larger, and one point of it
//!   decides which, by the signed crossings of a ray with the larger
//!   wire's curves. A ray through a vertex of that wire, or grazing one of
//!   its curves, is replaced by another.
//! - Orientation is the sign of the enclosed area, Green's theorem over each
//!   edge: in closed form for lines, circles and ellipses, and by a
//!   Gauss rule per knot span that is exact for polynomial B-splines up to
//!   degree ten. Other curves integrate adaptively to rounding.
//! - Only wires whose bounding boxes overlap are compared, found by one
//!   sweep along the plane's `x`: disjoint wires cost nothing.

use ogeom_core::{OgeomResult, Tolerances, ogeom_bail};
use ogeom_geom::{
    Curve, Curve2d as _, Curve3d as _, Line2d, PlanarCurve, PlaneSurface, SurfaceGeometry,
    Trimmed2d,
};
use ogeom_intersect::{CurveCurveOptions, exact_pcurve_over, intersect_curves_2d};
use ogeom_math::{Axis2, Direction2, Frame, Handedness, Plane, Point, Point2, Vector2};
use ogeom_topo::{Model, Orientation, Shape, ShapeType};

use crate::build::{
    is_wire_closed, make_face_on, placed_edge_curve, trimmed_where_bare, walked_back,
};
use crate::measure::curve_bounds_over;

/// The faces [`faces_from_planar_wires`] built, and the wires bounding each.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PlanarFaces {
    /// One face per region, in the order of their outer wires' indices.
    pub faces: Vec<Shape>,
    /// Per face, its outer wire's index into the given wires, then its
    /// holes' in increasing order.
    pub wire_of: Vec<Vec<usize>>,
}

/// The faces closed planar `wires` bound under the even-odd rule.
///
/// A wire inside an odd number of the others is a hole in the innermost
/// one around it; a wire inside an even number, none included, is the outer
/// boundary of a new face. So an island drawn inside a hole is a face of
/// its own, and so is anything inside that island's holes. Each face lies
/// on `plane`, faces its normal, and walks its outer wire counterclockwise
/// about that normal and its holes clockwise, whichever way the wires were
/// given and in whatever order. A wire walked the wrong way is replaced in
/// the face by a fresh wire walking the same edges back; `wire_of` still
/// names the given one.
///
/// Wires of two different faces may touch at isolated points, a wire
/// tangent to another included: two discs meeting at a point, or an island
/// tangent to the hole it sits in. Each wire is still wholly inside or
/// outside the other, and nesting follows from that; the faces are built as
/// they stand, without merging or splitting at the touching point. Two
/// wires of one face may not touch (a hole tangent to its outer wire, two
/// holes meeting): that face's boundary would meet itself.
///
/// Containment, crossing and orientation are decided on the exact curves,
/// never on samples of them: see the module documentation. Each edge's
/// image covers the edge's own parameter range however narrow it is: a
/// short arc of a very large circle spans less than the parametric
/// confusion of its angle and is still read whole.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction),
/// naming the wire (or the two wires) at fault, if a given shape is not a
/// wire, a wire is open, encloses no area, has an edge off `plane` or with
/// no exact image in it, crosses itself, or if two wires cross, run along
/// each other for a stretch, or touch while bounding one face.
/// [`OgeomError::NotDone`](ogeom_core::OgeomError::NotDone) if no ray from
/// a point of one wire crossed another cleanly.
pub fn faces_from_planar_wires(
    model: &mut Model,
    plane: Plane,
    wires: &[Shape],
    tol: Tolerances,
) -> OgeomResult<PlanarFaces> {
    Ok(arranged(model, plane, wires, tol)?.0)
}

/// [`faces_from_planar_wires`], with how many points it classified.
fn arranged(
    model: &mut Model,
    plane: Plane,
    wires: &[Shape],
    tol: Tolerances,
) -> OgeomResult<(PlanarFaces, usize)> {
    let plane = right_handed(plane, tol)?;
    let surface = SurfaceGeometry::Plane(PlaneSurface::new(plane));
    let rings = wires
        .iter()
        .enumerate()
        .map(|(i, wire)| ring_of(model, i, wire, plane, &surface, tol))
        .collect::<OgeomResult<Vec<_>>>()?;
    let mut probe = Probe {
        margin: tol.confusion(),
        tests: 0,
        tol,
    };
    for (i, ring) in rings.iter().enumerate() {
        probe.simple(i, ring)?;
        // A wire closing on itself within the confusion distance encloses
        // no more than this.
        if ring.area.abs() <= tol.confusion() * tol.confusion().max(ring.bound.diagonal()) {
            ogeom_bail!(Construction, "wire {i} encloses no area");
        }
    }

    // Which wires each lies inside.
    let mut around: Vec<Vec<usize>> = vec![Vec::new(); rings.len()];
    let mut touching = Vec::new();
    for (a, b) in overlapping_pairs(&rings, probe.margin) {
        let (inner, outer) = if rings[a].area.abs() <= rings[b].area.abs() {
            (a, b)
        } else {
            (b, a)
        };
        let met = probe.meet((inner, &rings[inner]), (outer, &rings[outer]))?;
        if met.inside {
            around[inner].push(outer);
        }
        if met.touching {
            touching.push((a, b));
        }
    }

    // Non-crossing wires nest as a forest: the containers of a wire are a
    // chain, and the innermost of them is the one inside all the others.
    let depth: Vec<usize> = around.iter().map(Vec::len).collect();
    // Each wire's face: its own where it is an outer wire, its parent's
    // where it is a hole.
    let mut face_of: Vec<usize> = (0..rings.len()).collect();
    let mut holes: Vec<Vec<usize>> = vec![Vec::new(); rings.len()];
    for (i, containers) in around.iter().enumerate() {
        if depth[i].is_multiple_of(2) {
            continue;
        }
        let Some(&parent) = containers.iter().max_by_key(|&&c| depth[c]) else {
            continue;
        };
        if depth[parent] + 1 != depth[i] {
            ogeom_bail!(
                Construction,
                "wire {i} sits inside wires {containers:?}, which do not nest; \
                 two of them cross"
            );
        }
        holes[parent].push(i);
        face_of[i] = parent;
    }

    // A face whose own wires touch has a boundary meeting itself, which no
    // valid face has; wires of two faces may touch.
    for (a, b) in touching {
        if face_of[a] == face_of[b] {
            ogeom_bail!(
                Construction,
                "wires {a} and {b} touch, and both would bound one face; a face's \
                 boundary may not meet itself"
            );
        }
    }

    let mut faces = Vec::new();
    let mut wire_of = Vec::new();
    for outer in (0..rings.len()).filter(|&i| depth[i].is_multiple_of(2)) {
        let mut bounding = vec![outer];
        bounding.extend(holes[outer].iter().copied());
        let mut wound = Vec::with_capacity(bounding.len());
        for (k, &i) in bounding.iter().enumerate() {
            let counterclockwise = rings[i].area > 0.0;
            wound.push(if counterclockwise == (k == 0) {
                wires[i].clone()
            } else {
                walked_back(model, &wires[i], tol)?
            });
        }
        let id = model.geometry_mut().add_surface(surface.clone());
        let face = make_face_on(model, id, &wound, tol)?.shape;
        // Every edge has an exact image in the plane, read above.
        trimmed_where_bare(model, &face, tol)?;
        faces.push(face);
        wire_of.push(bounding);
    }
    Ok((PlanarFaces { faces, wire_of }, probe.tests))
}

/// What is wrong with how the wires of a planar face nest.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) enum Nesting {
    /// The wire, by its index among the face's wires as stored, lies
    /// outside the outer wire: it cuts nothing away from the face.
    Outside(usize),
    /// The two largest wires enclose the same area to within the
    /// confusion distance squared: neither holds the other, so the face
    /// has no one outer wire.
    NoOuter(usize, usize),
    /// Two wires cross or run along each other, in the reading's words.
    Crossing(String),
    /// No ray from a point of a wire crossed another cleanly: the nesting
    /// is not proved.
    Unproved(String),
    /// The first hole lies inside the second: what the first cuts away is
    /// already gone.
    Nested(usize, usize),
    /// The hole is walked the way the outer wire is, so it bounds the face
    /// on its outside rather than its inside.
    Wound(usize),
    /// The slits shared by the two wires close a loop: the face on its
    /// inside and on its outside are apart.
    SlitLoop(usize, usize),
    /// Where the wires touch one another (at a shared vertex or along a
    /// slit), the touches close a loop through the two wires: the face falls
    /// apart into pieces there.
    Apart(usize, usize),
}

/// How the wires of the planar `face` fail to nest, each fault once: the
/// outer is the wire that encloses the most, every other is a hole in it,
/// and no two wires cross or run along each other. Nesting and crossing
/// are decided on the exact curves, as [`faces_from_planar_wires`] decides
/// them, so a crossing under any angle is found, however shallow. An edge
/// the face walks once each way in two wires is a slit between them and is
/// not read against the other ([`mark_slits`]). A placed face is read where
/// it stands.
///
/// Nothing is read on a face not on a plane (its wires bound regions of
/// its own chart, which [`crate::chart_crossings`] reads), on one of a
/// single wire, or on one whose wires do not read exactly in its plane (an
/// edge farther off the plane than the confusion distance, or a curve with
/// no exact image there): the checks of each edge on its face, with the
/// edge's own tolerance, are those wires'.
///
/// # Errors
///
/// [`OgeomError::Cancelled`](ogeom_core::OgeomError::Cancelled) where the
/// reading is cancelled, and as placing the face's surface.
pub(crate) fn nesting_faults(
    model: &Model,
    face: &Shape,
    tol: Tolerances,
) -> OgeomResult<Vec<Nesting>> {
    use ogeom_core::OgeomError;
    let Some(data) = model.node(face).and_then(|n| n.data().as_face()) else {
        return Ok(Vec::new());
    };
    let Some(SurfaceGeometry::Plane(on)) = model.geometry().surface(data.surface) else {
        return Ok(Vec::new());
    };
    let wires = model.children_of(face)?;
    if wires.len() < 2 {
        return Ok(Vec::new());
    }
    // The wires' edges come back placed in the world; the plane is placed
    // with them.
    let plane = if face.location().is_identity() && data.location.is_identity() {
        on.plane()
    } else {
        let placement = face.transform(model.datums())? * data.location.composed(model.datums())?;
        Plane::new(placement.apply_frame(&on.plane().frame(), tol)?)
    };
    let plane = right_handed(plane, tol)?;
    let surface = SurfaceGeometry::Plane(PlaneSurface::new(plane));
    let mut rings = Vec::with_capacity(wires.len());
    for (i, wire) in wires.iter().enumerate() {
        match ring_of(model, i, wire, plane, &surface, tol) {
            Ok(ring) => rings.push(ring),
            Err(e @ OgeomError::Cancelled) => return Err(e),
            Err(_) => return Ok(Vec::new()),
        }
    }
    mark_slits(&mut rings);
    let mut order: Vec<usize> = (0..rings.len()).collect();
    order.sort_by(|a, b| rings[*b].area.abs().total_cmp(&rings[*a].area.abs()));
    let (outer, next) = (order[0], order[1]);
    let slack = tol.confusion() * tol.confusion().max(rings[outer].bound.diagonal());
    if rings[outer].area.abs() - rings[next].area.abs() <= slack {
        return Ok(vec![Nesting::NoOuter(outer.min(next), outer.max(next))]);
    }
    let mut found = touch_faults(model, &wires, &rings)?;
    // A hole turns against the outer wire. A hole of no area (a slit
    // wire walked out and back) turns neither way and is read by the
    // rest.
    for &i in &order[1..] {
        if rings[i].area.abs() > slack && rings[i].area.signum() == rings[outer].area.signum() {
            found.push(Nesting::Wound(i));
        }
    }
    let mut probe = Probe {
        margin: tol.confusion(),
        tests: 0,
        tol,
    };
    // Every pair whose boxes meet, the smaller read against the larger: a
    // hole against the outer wire says inside or out, two holes only
    // whether they cross.
    for (a, b) in overlapping_pairs(&rings, probe.margin) {
        let (inner, larger) = if rings[a].area.abs() <= rings[b].area.abs() {
            (a, b)
        } else {
            (b, a)
        };
        match probe.meet((inner, &rings[inner]), (larger, &rings[larger])) {
            Ok(met) => {
                if larger == outer && !met.inside {
                    found.push(Nesting::Outside(inner));
                } else if larger != outer && met.inside {
                    found.push(Nesting::Nested(inner, larger));
                }
            }
            Err(e @ OgeomError::Cancelled) => return Err(e),
            Err(OgeomError::NotDone(why)) => found.push(Nesting::Unproved(why.to_string())),
            Err(e) => found.push(Nesting::Crossing(e.to_string())),
        }
    }
    // A hole whose box misses the outer wire's lies outside it.
    for &i in &order[1..] {
        if !rings[i].bound.overlaps(&rings[outer].bound, probe.margin) {
            found.push(Nesting::Outside(i));
        }
    }
    Ok(found)
}

/// How the wires' touches split the face: each touch (a vertex two wires
/// or more share, joined to the slits running from it, [`mark_slits`]) ties
/// the wires through it together, and the face stays one piece only while
/// those ties close no loop. A loop of ties (a hole touching the outer wire
/// at two places, two slits between one pair of wires, a chain of holes
/// touching each other and the outer wire round to where it started)
/// fences off the face between them; so does a loop of slits inside one
/// touch. Touches are read from the topology: wires meeting at a point with
/// no vertex there cross or run along each other, which the probe reads.
///
/// # Errors
///
/// As exploring the wires and edges.
fn touch_faults(model: &Model, wires: &[Shape], rings: &[Ring]) -> OgeomResult<Vec<Nesting>> {
    use ogeom_core::{FastMap, FastSet};
    use ogeom_topo::{SameKey, explore_unique};
    fn root(parent: &mut [usize], mut i: usize) -> usize {
        while parent[i] != i {
            parent[i] = parent[parent[i]];
            i = parent[i];
        }
        i
    }
    // The wires through each vertex.
    let mut through: FastMap<SameKey, Vec<usize>> = FastMap::default();
    for (i, wire) in wires.iter().enumerate() {
        for v in explore_unique(model, wire, ShapeType::Vertex)? {
            through.entry(SameKey(v)).or_default().push(i);
        }
    }
    let shared: Vec<SameKey> = through
        .iter()
        .filter(|(_, ws)| ws.len() > 1)
        .map(|(v, _)| v.clone())
        .collect();
    let index: FastMap<SameKey, usize> = shared
        .iter()
        .enumerate()
        .map(|(k, v)| (v.clone(), k))
        .collect();
    // Touches: the shared vertices, joined along the slits between them.
    let mut touch: Vec<usize> = (0..shared.len()).collect();
    let mut slits: FastSet<SameKey> = FastSet::default();
    let mut found = Vec::new();
    let mut looped: FastSet<(usize, usize)> = FastSet::default();
    for (i, ring) in rings.iter().enumerate() {
        for piece in &ring.pieces {
            let Some(j) = piece.slit_with else {
                continue;
            };
            if !slits.insert(SameKey(piece.edge.clone())) {
                continue;
            }
            let ends = explore_unique(model, &piece.edge, ShapeType::Vertex)?;
            let ends: Vec<usize> = ends
                .into_iter()
                .filter_map(|v| index.get(&SameKey(v)).copied())
                .collect();
            let &[a, b] = ends.as_slice() else {
                continue;
            };
            let (ra, rb) = (root(&mut touch, a), root(&mut touch, b));
            if ra == rb {
                if looped.insert((i.min(j), i.max(j))) {
                    found.push(Nesting::SlitLoop(i.min(j), i.max(j)));
                }
            } else {
                touch[ra] = rb;
            }
        }
    }
    let mut wires_of: FastMap<usize, FastSet<usize>> = FastMap::default();
    for (k, v) in shared.iter().enumerate() {
        let t = root(&mut touch, k);
        wires_of
            .entry(t)
            .or_default()
            .extend(through[v].iter().copied());
    }
    let mut parts: Vec<usize> = (0..wires.len()).collect();
    let mut touches: Vec<(usize, Vec<usize>)> = wires_of
        .into_iter()
        .map(|(t, ws)| {
            let mut ws: Vec<usize> = ws.into_iter().collect();
            ws.sort_unstable();
            (t, ws)
        })
        .collect();
    touches.sort();
    for (_, ws) in touches {
        let Some((&first, rest)) = ws.split_first() else {
            continue;
        };
        for &w in rest {
            let (a, b) = (root(&mut parts, first), root(&mut parts, w));
            if a == b {
                found.push(Nesting::Apart(first, w));
            } else {
                parts[a] = b;
            }
        }
    }
    Ok(found)
}

/// Marks each edge the face walks exactly twice, once in each of two
/// wires and the two walks opposite, as a slit between those wires. The
/// region on either side of it belongs to neither wire's reading, so it
/// says nothing about how they nest; the rest of both wires still does.
/// An edge two wires walk the same way bounds two regions side by side,
/// and stays for the reading to refuse.
fn mark_slits(rings: &mut [Ring]) {
    let mut walks: ogeom_core::FastMap<ogeom_topo::SameKey, Vec<(usize, usize)>> =
        ogeom_core::FastMap::default();
    for (i, ring) in rings.iter().enumerate() {
        for (k, piece) in ring.pieces.iter().enumerate() {
            walks
                .entry(ogeom_topo::SameKey(piece.edge.clone()))
                .or_default()
                .push((i, k));
        }
    }
    for walked in walks.values() {
        let &[(i, k), (j, l)] = walked.as_slice() else {
            continue;
        };
        if i != j && rings[i].pieces[k].reversed != rings[j].pieces[l].reversed {
            rings[i].pieces[k].slit_with = Some(j);
            rings[j].pieces[l].slit_with = Some(i);
        }
    }
}

/// `plane` with a right-handed frame and the same normal, so that the
/// plane's chart runs counterclockwise about the normal and a face on it
/// faces that normal.
fn right_handed(plane: Plane, tol: Tolerances) -> OgeomResult<Plane> {
    let frame = plane.frame();
    if frame.handedness() == Handedness::Right {
        return Ok(plane);
    }
    Ok(Plane::new(Frame::from_axes(
        frame.origin(),
        frame.x(),
        -frame.y(),
        frame.z(),
        tol,
    )?))
}

/// An axis-aligned box in the plane's chart.
#[derive(Debug, Clone, Copy)]
struct Bound {
    lo: Point2,
    hi: Point2,
}

impl Bound {
    fn of(points: impl IntoIterator<Item = Point2>) -> Self {
        let mut bound = Self {
            lo: Point2::new(f64::INFINITY, f64::INFINITY),
            hi: Point2::new(f64::NEG_INFINITY, f64::NEG_INFINITY),
        };
        for p in points {
            bound.lo = Point2::new(bound.lo.x.min(p.x), bound.lo.y.min(p.y));
            bound.hi = Point2::new(bound.hi.x.max(p.x), bound.hi.y.max(p.y));
        }
        bound
    }

    fn joined(self, other: Self) -> Self {
        Self::of([self.lo, self.hi, other.lo, other.hi])
    }

    fn overlaps(&self, other: &Self, margin: f64) -> bool {
        self.lo.x <= other.hi.x + margin
            && other.lo.x <= self.hi.x + margin
            && self.lo.y <= other.hi.y + margin
            && other.lo.y <= self.hi.y + margin
    }

    fn diagonal(&self) -> f64 {
        (self.hi - self.lo).magnitude()
    }
}

/// One edge of a wire, in the plane's chart.
#[derive(Debug, Clone)]
struct Piece {
    /// The edge's exact image, restricted to the stretch the edge uses.
    curve: PlanarCurve,
    /// That stretch, in the image's parameter (the edge's own).
    range: (f64, f64),
    /// Whether the wire walks the edge from `range.1` to `range.0`.
    reversed: bool,
    /// The edge, as the wire walks it.
    edge: Shape,
    /// The other wire, by its index, that walks this edge once the other
    /// way: a slit, which bounds no region of the face. Its stretch is not
    /// read against that wire.
    slit_with: Option<usize>,
    /// Where the stretch starts and ends, in the image's parameter order.
    ends: [Point2; 2],
    bound: Bound,
}

/// A closed wire in the plane's chart.
#[derive(Debug, Clone)]
struct Ring {
    pieces: Vec<Piece>,
    /// The signed area it encloses: positive walked counterclockwise.
    area: f64,
    bound: Bound,
}

/// Wire `i` read into `plane`'s chart.
fn ring_of(
    model: &Model,
    i: usize,
    wire: &Shape,
    plane: Plane,
    surface: &SurfaceGeometry,
    tol: Tolerances,
) -> OgeomResult<Ring> {
    if model.kind_of(wire)? != ShapeType::Wire {
        ogeom_bail!(Construction, "shape {i} is not a wire");
    }
    if !is_wire_closed(model, wire, tol)? {
        ogeom_bail!(
            Construction,
            "wire {i} is open; an open wire bounds no region"
        );
    }
    let frame = plane.frame();
    let flat = |p: Point| {
        let local = frame.to_local(p);
        Point2::new(local.x, local.y)
    };
    let mut pieces = Vec::new();
    for (k, edge) in model.ordered_children_of(wire)?.iter().enumerate() {
        let Some((curve, range)) = placed_edge_curve(model, edge, tol)? else {
            ogeom_bail!(Construction, "wire {i}: edge {k} has no curve in space");
        };
        if !lies_in(&curve, range, plane, tol)? {
            ogeom_bail!(
                Construction,
                "wire {i} does not lie in the plane: its edge {k} stands off it"
            );
        }
        let Some(image) = exact_pcurve_over(&curve, range, surface, tol) else {
            ogeom_bail!(
                Construction,
                "wire {i}: edge {k}'s curve has no exact image in the plane"
            );
        };
        let curve2 = match windowed(image, range, tol) {
            Ok(curve2) => curve2,
            Err(e) => ogeom_bail!(
                Construction,
                "wire {i}: edge {k}'s image in the plane cannot be trimmed to its \
                 range [{}, {}]: {e}",
                range.0,
                range.1
            ),
        };
        let ends = [
            curve2.point_at(range.0, tol)?,
            curve2.point_at(range.1, tol)?,
        ];
        let bound = {
            let space = curve_bounds_over(&curve, range, tol)?;
            let (Some(lo), Some(hi)) = (space.low(), space.high()) else {
                ogeom_bail!(Construction, "wire {i}: edge {k} has no extent");
            };
            Bound::of(
                [
                    Point::new(lo.x, lo.y, lo.z),
                    Point::new(hi.x, lo.y, lo.z),
                    Point::new(lo.x, hi.y, lo.z),
                    Point::new(hi.x, hi.y, lo.z),
                    Point::new(lo.x, lo.y, hi.z),
                    Point::new(hi.x, lo.y, hi.z),
                    Point::new(lo.x, hi.y, hi.z),
                    Point::new(hi.x, hi.y, hi.z),
                ]
                .map(flat),
            )
            .joined(Bound::of(ends))
        };
        pieces.push(Piece {
            curve: curve2,
            range,
            reversed: edge.orientation() == Orientation::Reversed,
            edge: edge.clone(),
            slit_with: None,
            ends,
            bound,
        });
    }
    let Some(first) = pieces.first() else {
        ogeom_bail!(Construction, "wire {i} has no edges");
    };
    // About a point of the wire itself: the sum is the same about any point,
    // and about one far off it is a difference of large products.
    let anchor = first.ends[0];
    let bound = pieces
        .iter()
        .map(|p| p.bound)
        .reduce(Bound::joined)
        .unwrap_or(first.bound);
    let mut area = 0.0;
    for piece in &pieces {
        let swept = swept_area(
            &piece.curve,
            piece.range,
            piece.ends,
            anchor,
            bound.diagonal(),
            tol,
        )?;
        area += if piece.reversed { -swept } else { swept };
    }
    Ok(Ring {
        pieces,
        area,
        bound,
    })
}

/// Whether `curve` over `range` lies in `plane`: decided from what fixes
/// the curve (a segment's ends, a conic's frame, a B-spline's control net,
/// which holds the curve in its hull). A curve drawn on a surface is
/// left to its exact image, which exists only where that surface is this
/// plane.
fn lies_in(curve: &Curve, range: (f64, f64), plane: Plane, tol: Tolerances) -> OgeomResult<bool> {
    let normal = plane.frame().z();
    let near = |p: Point| plane.distance_to(p) <= tol.confusion();
    let conic = |frame: Frame| frame.z().is_parallel(normal, tol) && near(frame.origin());
    Ok(match curve {
        Curve::Line(_) => {
            near(curve.point_at(range.0, tol)?) && near(curve.point_at(range.1, tol)?)
        }
        Curve::Circle(c) => conic(c.circle().frame()),
        Curve::Ellipse(e) => conic(e.ellipse().frame()),
        Curve::Hyperbola(h) => conic(h.hyperbola().frame()),
        Curve::Parabola(p) => conic(p.parabola().frame()),
        Curve::BSpline(b) => b.control_points().iter().all(|w| near(w.point())),
        Curve::Trimmed(t) => {
            let window = t.domain();
            let range = if t.is_reversed() {
                let sum = window.0 + window.1;
                (sum - range.1, sum - range.0)
            } else {
                range
            };
            return lies_in(t.basis(), range, plane, tol);
        }
        Curve::Offset(o) => {
            o.reference().is_parallel(normal, tol) && lies_in(o.basis(), range, plane, tol)?
        }
        Curve::OnSurface(_) => true,
        Curve::Helix(_) => false,
    })
}

/// `image` restricted to `range`, through any trim it came with: a trim
/// shares its basis's parameter, so one window serves both.
fn windowed(image: PlanarCurve, range: (f64, f64), tol: Tolerances) -> OgeomResult<PlanarCurve> {
    let basis = match image {
        PlanarCurve::Trimmed(t) if !t.is_reversed() => t.basis().clone(),
        other => other,
    };
    let (lo, hi) = basis.domain();
    if range.0 <= lo + tol.parametric() && range.1 >= hi - tol.parametric() {
        return Ok(basis);
    }
    Ok(Trimmed2d::spanning(basis, range.0, range.1, tol)?.into())
}

/// Half the integral of `(P - anchor) x P'` along `curve` from `range.0` to
/// `range.1`: the area the stretch sweeps about `anchor`, by Green's
/// theorem.
pub(crate) fn swept_area(
    curve: &PlanarCurve,
    (t0, t1): (f64, f64),
    [p0, p1]: [Point2; 2],
    anchor: Point2,
    scale: f64,
    tol: Tolerances,
) -> OgeomResult<f64> {
    let basis = match curve {
        PlanarCurve::Trimmed(t) if !t.is_reversed() => t.basis(),
        other => other,
    };
    // A circle or an ellipse about its centre sweeps at a constant rate:
    // `(P - c) x P'` is the product of its radii, signed by the way it runs.
    let conic = |centre: Point2| -> OgeomResult<f64> {
        let rate = (p0 - centre).cross(curve.d1_at(t0, tol)?);
        Ok(0.5 * ((centre - anchor).cross(p1 - p0) + rate * (t1 - t0)))
    };
    match basis {
        PlanarCurve::Line(_) => {
            return Ok(0.5 * (p0 - anchor).cross(p1 - anchor));
        }
        PlanarCurve::Circle(c) => return conic(c.circle().centre()),
        PlanarCurve::Ellipse(e) => return conic(e.ellipse().centre()),
        _ => {}
    }
    let integrand = |t: f64| -> OgeomResult<f64> {
        Ok((curve.point_at(t, tol)? - anchor).cross(curve.d1_at(t, tol)?))
    };
    let spline = match basis {
        PlanarCurve::BSpline(b) => Some((b.knots(), b.is_rational())),
        _ => None,
    };
    Ok(0.5 * integrate_turn((t0, t1), spline, || Ok(scale * scale), integrand)?)
}

/// Green's integral in a chart or projected from space. On a polynomial
/// spline span the integrand has degree at most `2p - 1`, within the
/// ten-point rule's nineteen for degrees up to ten.
pub(crate) fn integrate_turn(
    (start, end): (f64, f64),
    spline: Option<(&ogeom_math::KnotVector, bool)>,
    area_scale: impl FnOnce() -> OgeomResult<f64>,
    integrand: impl Fn(f64) -> OgeomResult<f64>,
) -> OgeomResult<f64> {
    let polynomial = spline.is_some_and(|(knots, rational)| !rational && knots.degree() <= 10);
    let knots = spline.map_or(&[][..], |(knots, _)| knots.knots());
    let (mut a, limit) = (start.min(end), start.max(end));
    let scale = if polynomial { 0.0 } else { area_scale()? };
    let mut total = 0.0;
    let interior = &knots[knots.partition_point(|&k| k <= a)..];
    for b in interior
        .iter()
        .copied()
        .take_while(|&k| k < limit)
        .chain([limit])
    {
        if b <= a {
            continue;
        }
        if polynomial {
            for (t, w) in ogeom_math::integrate::gauss_legendre_rule(a, b) {
                total += w * integrand(t)?;
            }
        } else {
            let mut failed = None;
            let value = ogeom_math::integrate::integrate(
                |t| {
                    integrand(t).unwrap_or_else(|e| {
                        failed.get_or_insert(e);
                        0.0
                    })
                },
                a,
                b,
                // Rounding on an area of the wire's own size.
                (1e-14 * scale).max(f64::MIN_POSITIVE),
            )?;
            if let Some(e) = failed {
                return Err(e);
            }
            total += value;
        }
        a = b;
    }
    Ok(if start > end { -total } else { total })
}

/// Every pair of rings whose bounds overlap, by one sweep along `x`.
fn overlapping_pairs(rings: &[Ring], margin: f64) -> Vec<(usize, usize)> {
    let mut order: Vec<usize> = (0..rings.len()).collect();
    order.sort_by(|&a, &b| rings[a].bound.lo.x.total_cmp(&rings[b].bound.lo.x));
    let mut active: Vec<usize> = Vec::new();
    let mut pairs = Vec::new();
    for &i in &order {
        let here = rings[i].bound;
        active.retain(|&j| rings[j].bound.hi.x + margin >= here.lo.x);
        pairs.extend(
            active
                .iter()
                .filter(|&&j| rings[j].bound.overlaps(&here, margin))
                .map(|&j| (j.min(i), j.max(i))),
        );
        active.push(i);
    }
    pairs
}

/// Where a point stands against a ring.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Side {
    In,
    Out,
    On,
}

/// How two rings that do not cross stand.
#[derive(Debug, Clone, Copy)]
struct Met {
    /// The smaller lies inside the larger.
    inside: bool,
    /// They meet at isolated points.
    touching: bool,
}

/// How far round each ray turns from the last: the golden angle, so no
/// two of the few tried line up with each other or with a drawing's axes.
const RAY_TURN: f64 = 2.399_963_229_728_653;

/// How many rays to try before giving up.
const RAYS: u32 = 12;

/// The sine of the angle under which a ray must cross a curve to be
/// counted, rather than replaced by another ray.
const GRAZING: f64 = 1e-6;

/// The predicates, and a count of the points classified.
struct Probe {
    margin: f64,
    tests: usize,
    tol: Tolerances,
}

impl Probe {
    fn options(&self) -> CurveCurveOptions {
        CurveCurveOptions::for_tolerances(self.tol)
    }

    /// Refuses a ring whose edges cross or run over each other anywhere
    /// but where two of them share an end.
    fn simple(&self, i: usize, ring: &Ring) -> OgeomResult<()> {
        let tol = self.tol;
        for (k, a) in ring.pieces.iter().enumerate() {
            for b in &ring.pieces[k + 1..] {
                if !a.bound.overlaps(&b.bound, self.margin) {
                    continue;
                }
                // Whether a shared end lies within `within` of `p`.
                let near_shared_end = |p: Point2, within: f64| {
                    a.ends.iter().any(|e| {
                        (p - *e).magnitude() <= within
                            && b.ends.iter().any(|f| (*f - *e).magnitude() <= self.margin)
                    })
                };
                let met = intersect_curves_2d(&a.curve, &b.curve, self.options(), tol)?;
                for overlap in &met.overlaps {
                    if !self.is_point(&a.curve, overlap.on_a)? {
                        ogeom_bail!(Construction, "wire {i} runs back over itself");
                    }
                }
                for c in &met.crossings {
                    if near_shared_end(c.point, self.margin) {
                        continue;
                    }
                    if c.reach == 0.0 {
                        ogeom_bail!(Construction, "wire {i} crosses itself");
                    }
                    // A touch whose stretch runs into the end the two edges
                    // share is that end, drawn out where they leave it
                    // nearly together. Anywhere else a touch may hide a
                    // crossing, so it cannot be passed over.
                    if !near_shared_end(c.point, c.reach + self.margin) {
                        ogeom_bail!(
                            Construction,
                            "wire {i} touches itself where no crossing can be told apart"
                        );
                    }
                }
            }
        }
        Ok(())
    }

    /// Whether the stretch `on` of `curve` is no longer than the margin.
    fn is_point(&self, curve: &PlanarCurve, on: (f64, f64)) -> OgeomResult<bool> {
        let tol = self.tol;
        let start = curve.point_at(on.0, tol)?;
        let middle = curve.point_at(f64::midpoint(on.0, on.1), tol)?;
        let end = curve.point_at(on.1, tol)?;
        Ok((end - start).magnitude() <= self.margin && (middle - start).magnitude() <= self.margin)
    }

    /// Whether ring `inner` lies inside ring `outer`, and whether the two
    /// touch, refusing the pair where they cross or run along each other.
    ///
    /// The inner ring is cut where the two meet; between the cuts each
    /// stretch lies on one side of the outer ring, and the middle of each
    /// says which.
    fn meet(&mut self, inner: (usize, &Ring), outer: (usize, &Ring)) -> OgeomResult<Met> {
        let tol = self.tol;
        let ((i, small), (j, large)) = (inner, outer);
        let mut stretches: Vec<(&Piece, (f64, f64))> = Vec::new();
        let mut met_any = false;
        for piece in &small.pieces {
            if piece.slit_with == Some(j) {
                continue;
            }
            let mut cuts = vec![piece.range.0, piece.range.1];
            if piece.bound.overlaps(&large.bound, self.margin) {
                for other in &large.pieces {
                    if !piece.bound.overlaps(&other.bound, self.margin) {
                        continue;
                    }
                    let met = intersect_curves_2d(&piece.curve, &other.curve, self.options(), tol)?;
                    for overlap in &met.overlaps {
                        if !self.is_point(&piece.curve, overlap.on_a)? {
                            ogeom_bail!(
                                Construction,
                                "wires {} and {} run along each other",
                                i.min(j),
                                i.max(j)
                            );
                        }
                        cuts.extend([overlap.on_a.0, overlap.on_a.1]);
                    }
                    cuts.extend(met.crossings.iter().map(|c| c.on_a));
                    met_any |= !met.is_empty();
                }
            }
            cuts.sort_by(f64::total_cmp);
            stretches.extend(
                cuts.windows(2)
                    .filter(|w| w[1] - w[0] > tol.parametric())
                    .map(|w| (piece, (w[0], w[1]))),
            );
        }
        if !met_any {
            // Clear of each other: any one point of the inner ring decides.
            stretches.truncate(1);
        }
        let mut sides: Vec<(Point2, Side)> = Vec::new();
        for (piece, (a, b)) in stretches {
            let p = piece.curve.point_at(f64::midpoint(a, b), tol)?;
            match self.side_of(p, large)? {
                Side::On => {}
                side => sides.push((p, side)),
            }
        }
        // Two stretches on either side: a crossing, unless one of them
        // stands within the margin of the other wire (a touch read past
        // the rounding of the curves' images, the ray's parity reading
        // the hair's breadth between). Only a point of the wire found that
        // near clears it.
        if sides.iter().any(|(_, s)| *s != sides[0].1) {
            let mut kept = Vec::with_capacity(sides.len());
            for (p, side) in sides {
                if !self.within_margin(p, large)? {
                    kept.push((p, side));
                }
            }
            sides = kept;
            if sides.iter().any(|(_, s)| *s != sides[0].1) {
                ogeom_bail!(Construction, "wires {} and {} cross", i.min(j), i.max(j))
            }
        }
        let found = sides.first().map(|(_, s)| *s);
        match found {
            Some(side) => Ok(Met {
                inside: side == Side::In,
                touching: met_any,
            }),
            None => ogeom_bail!(
                Construction,
                "wires {} and {} run along each other",
                i.min(j),
                i.max(j)
            ),
        }
    }

    /// Whether a point of one of `ring`'s stretches lies within the margin
    /// of `p`: found by projection, so a `true` is witnessed by that point
    /// and a `false` only says none was found.
    fn within_margin(&self, p: Point2, ring: &Ring) -> OgeomResult<bool> {
        let tol = self.tol;
        for piece in &ring.pieces {
            if !piece.bound.overlaps(&Bound::of([p]), self.margin) {
                continue;
            }
            let (t, _, distance) =
                crate::measure::project_on_planar_curve(&piece.curve, p, 16, tol)?;
            let (lo, hi) = piece.range;
            if distance <= self.margin
                && t >= lo.min(hi) - tol.parametric()
                && t <= lo.max(hi) + tol.parametric()
            {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// Where `p` stands against `ring`, by the signed crossings of a ray
    /// from it with the ring's curves.
    fn side_of(&mut self, p: Point2, ring: &Ring) -> OgeomResult<Side> {
        let tol = self.tol;
        self.tests += 1;
        if !ring.bound.overlaps(&Bound::of([p]), self.margin) {
            return Ok(Side::Out);
        }
        let reach = (p - ring.bound.lo)
            .magnitude()
            .max((p - ring.bound.hi).magnitude())
            + ring.bound.diagonal()
            + 1.0;
        // A ray this near a vertex may meet both edges there or neither.
        let clearance = (100.0 * self.margin).max(1e-9 * ring.bound.diagonal());
        'ray: for k in 0..RAYS {
            let angle = 0.3 + f64::from(k) * RAY_TURN;
            let d = Vector2::new(angle.cos(), angle.sin());
            for piece in &ring.pieces {
                for v in piece.ends {
                    let along = (v - p).dot(d).clamp(0.0, reach);
                    let off = (v - (p + d * along)).magnitude();
                    if along == 0.0 && off <= self.margin {
                        return Ok(Side::On);
                    }
                    if off <= clearance {
                        continue 'ray;
                    }
                }
            }
            let ray: PlanarCurve =
                Line2d::over(Axis2::new(p, Direction2::new(d, tol)?), 0.0, reach)?.into();
            let ray_bound = Bound::of([p, p + d * reach]);
            let mut winding = 0_i64;
            for piece in &ring.pieces {
                if !piece.bound.overlaps(&ray_bound, self.margin) {
                    continue;
                }
                let met = intersect_curves_2d(&ray, &piece.curve, self.options(), tol)?;
                if let Some(overlap) = met.overlaps.first() {
                    if overlap.on_a.0.min(overlap.on_a.1) <= self.margin {
                        return Ok(Side::On);
                    }
                    continue 'ray;
                }
                for crossing in &met.crossings {
                    if crossing.on_a <= self.margin {
                        return Ok(Side::On);
                    }
                    // A touch, or crossings too near together to tell
                    // apart, has no parity of its own.
                    if crossing.reach > 0.0 {
                        continue 'ray;
                    }
                    let mut tangent = piece.curve.d1_at(crossing.on_b, tol)?;
                    if piece.reversed {
                        tangent = -tangent;
                    }
                    let speed = tangent.magnitude();
                    let sine = if speed > 0.0 {
                        d.cross(tangent) / speed
                    } else {
                        0.0
                    };
                    if sine.abs() < GRAZING {
                        continue 'ray;
                    }
                    winding += if sine > 0.0 { 1 } else { -1 };
                }
            }
            return Ok(if winding == 0 { Side::Out } else { Side::In });
        }
        ogeom_bail!(
            NotDone,
            "every ray from a point of a wire met another wire at a vertex or a tangent"
        )
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::float_cmp)]
mod tests;
