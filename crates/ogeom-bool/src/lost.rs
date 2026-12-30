//! The guard against a run that welds a kept face away: a run welding
//! past what features state (the fixed welds, a wider confusion) that
//! leaves no image of a face it, or a run at the confusion as given, kept
//! a piece of closes a layer thicker than what its faces state.
//!
//! A face lost so is let through where what it bounds is stated away:
//! - every edge of it states the weld the run welds at, or more: it is
//!   welded only within what its own outline states;
//! - it is a plane face whose every edge stays within one of the other
//!   solid's planes by `reach`, or by the loosest tolerance the two faces,
//!   their edges and their vertices state, summed, where that is more: the
//!   distance from a plane is affine over a plane face, so its outline
//!   bounds it over the whole face;
//! - each piece kept of it lies, whole, within what one straight edge of
//!   the result and the piece's own outline state, summed, the piece
//!   bounded by points whose hull holds it, between two pieces beside it
//!   on two of its strands, one either side of that edge, each along a
//!   stretch longer than that tube is wide, whose faces the result keeps
//!   apart (see [`outline`] and [`welded_into_edges`]).
//!
//! The faces each run at the confusion as given keeps are noted with each
//! kept piece's neighbours, found through an index of the pieces' strands,
//! so the noting costs in proportion to the strands, not to their square.

use crate::*;

/// Points in space whose hull, widened by the most of what each states,
/// holds a piece (see [`outline`]).
type Outline = Vec<(Point, f64)>;

/// A box in a face's chart: its `u` range and its `v` range.
type ChartBox = ((f64, f64), (f64, f64));

/// A face, named so that another run on the same operands finds it: by
/// its node, or, on a solid baked anew, by its place among as many faces
/// with none set aside.
#[derive(Clone, Copy)]
struct FaceRef {
    from_a: bool,
    face: usize,
    faces: usize,
    aside: bool,
    node: ogeom_topo::TShapeId,
}

impl FaceRef {
    fn of(fused: &GeneralFused, from_a: bool, face: usize) -> Self {
        let (own, _) = sides(fused, from_a);
        Self {
            from_a,
            face,
            faces: own.faces.len(),
            aside: !own.aside.is_empty(),
            node: own.faces[face].face.node(),
        }
    }

    /// The face this names among `fused`'s, if any, by `places`, the
    /// place of each of `fused`'s faces by its solid and node.
    fn find<'f>(&self, fused: &'f GeneralFused, places: &FacePlaces) -> Option<&'f GFace> {
        let (own, _) = sides(fused, self.from_a);
        places
            .get(&(self.from_a, self.node))
            .copied()
            .or_else(|| {
                (!self.aside && own.aside.is_empty() && own.faces.len() == self.faces)
                    .then_some(self.face)
            })
            .map(|at| &own.faces[at])
    }
}

/// The place of each face of a general fuse among its solid's, by whether
/// it is the first solid's and by its node.
type FacePlaces = ogeom_core::FastMap<(bool, ogeom_topo::TShapeId), usize>;

/// The places of `fused`'s faces (see [`FacePlaces`]).
fn face_places(fused: &GeneralFused) -> FacePlaces {
    let mut places = FacePlaces::default();
    for (from_a, solid) in [(true, &fused.a), (false, &fused.b)] {
        for (at, face) in solid.faces.iter().enumerate() {
            places.entry((from_a, face.face.node())).or_insert(at);
        }
    }
    places
}

/// A kept piece as the sliver exception reads it: its outline, and the
/// other kept pieces beside it.
struct Sliver {
    outline: Outline,
    beside: Vec<Beside>,
}

/// A kept piece beside a sliver along one of the sliver's strands: its
/// face, which of the sliver's strands the two share, how long the longest
/// stretch of it they share is, as a chord, and that stretch's middle.
struct Beside {
    face: FaceRef,
    strand: usize,
    along: f64,
    middle: Point,
}

/// A face a run at the confusion as given kept a piece of.
pub(crate) struct KeptFace {
    at: FaceRef,
    /// Every piece of it kept, where each has an outline (see
    /// [`outline`]).
    slivers: Option<Vec<Sliver>>,
}

/// The faces kept at the confusion as given, each by whether it is the
/// first solid's and by its node.
pub(crate) type KeptFaces = ogeom_core::FastMap<(bool, ogeom_topo::TShapeId), KeptFace>;

thread_local! {
    /// The faces the runs at the confusion as given kept a piece of, in
    /// this run of [`settled`]. Read by the runs at a wider confusion.
    static KEPT_FACES: std::cell::RefCell<KeptFaces> = std::cell::RefCell::new(KeptFaces::default());
}

/// The faces noted as kept at the confusion as given, replaced by `with`.
pub(crate) fn swap_kept_faces(with: KeptFaces) -> KeptFaces {
    KEPT_FACES.replace(with)
}

/// The solid `piece` belongs to and the other one.
fn sides(fused: &GeneralFused, from_a: bool) -> (&GSolid, &GSolid) {
    if from_a {
        (&fused.a, &fused.b)
    } else {
        (&fused.b, &fused.a)
    }
}

/// Note the faces `kept` holds a piece of, for the runs at a wider
/// confusion to account for.
pub(crate) fn note_kept_faces(
    fused: &GeneralFused,
    kept: &[(usize, bool)],
    tol: Tolerances,
) -> OgeomResult<()> {
    let along = strand_index(fused, kept);
    let mut noted = KeptFaces::default();
    for &(i, _) in kept {
        let piece = &fused.pieces[i];
        let at = FaceRef::of(fused, piece.from_a, piece.face);
        let sliver = sliver(fused, &along, i, tol)?;
        let k = noted
            .entry((at.from_a, at.node))
            .or_insert_with(|| KeptFace {
                at,
                slivers: Some(Vec::new()),
            });
        match (&mut k.slivers, sliver) {
            (Some(slivers), Some(sliver)) => slivers.push(sliver),
            (slivers, _) => *slivers = None,
        }
    }
    KEPT_FACES.with_borrow_mut(|all| {
        for (key, k) in noted {
            let o = all.entry(key).or_insert_with(|| KeptFace {
                at: k.at,
                slivers: Some(Vec::new()),
            });
            match (&mut o.slivers, k.slivers) {
                (Some(slivers), Some(more)) => slivers.extend(more),
                (slivers, _) => *slivers = None,
            }
        }
    });
    Ok(())
}

/// A strand as the pieces either side of it share it: an edge, by its
/// node, which a contact along it names too, or a section.
#[derive(Clone, Copy, PartialEq, Eq, Hash)]
enum Strand {
    Edge(crate::gather::EdgeKey),
    Section(usize),
}

/// The strands of `piece`, each with its curve and stretch.
fn strands<'f>(fused: &'f GeneralFused, piece: &FacePiece) -> Vec<(Strand, &'f Curve, (f64, f64))> {
    let (own, _) = sides(fused, piece.from_a);
    let face = &own.faces[piece.face];
    let mut out = Vec::new();
    for traversal in piece.rings.iter().flatten() {
        match &traversal.tag {
            Tag::Boundary { edge, range } => {
                let e = &face.edges[*edge];
                out.push((Strand::Edge(e.node), &*e.curve, *range));
            }
            Tag::Section { section, range } => {
                let s = &fused.sections[*section];
                out.push((Strand::Section(*section), &s.curve, *range));
            }
            Tag::Contact { contact, range } => {
                let c = &fused.contacts[*contact];
                out.push((Strand::Edge(c.node), &c.curve, *range));
            }
            Tag::Pole { .. } => {}
        }
    }
    out
}

/// Each strand of the pieces of `kept`, with the pieces along it and the
/// stretch of it each runs along: built once, so a piece finds its
/// neighbours through its own strands rather than by asking every other
/// piece.
type StrandIndex = ogeom_core::FastMap<Strand, Vec<(usize, (f64, f64))>>;

/// The [`StrandIndex`] of `kept`.
fn strand_index(fused: &GeneralFused, kept: &[(usize, bool)]) -> StrandIndex {
    let mut index = StrandIndex::default();
    for &(j, _) in kept {
        for (strand, _, range) in strands(fused, &fused.pieces[j]) {
            index.entry(strand).or_default().push((j, range));
        }
    }
    index
}

/// Piece `i` of the kept pieces `along` indexes, as the sliver exception
/// reads it (see [`Sliver`]), where it has an outline.
fn sliver(
    fused: &GeneralFused,
    along: &StrandIndex,
    i: usize,
    tol: Tolerances,
) -> OgeomResult<Option<Sliver>> {
    let piece = &fused.pieces[i];
    let Some(outline) = outline(fused, piece, tol)? else {
        return Ok(None);
    };
    // The longest stretch each other piece shares with each strand of
    // this one, and that stretch's middle.
    let mut longest: ogeom_core::FastMap<(usize, usize), (f64, Point)> =
        ogeom_core::FastMap::default();
    for (k, (mine, curve, at)) in strands(fused, piece).into_iter().enumerate() {
        let Some(others) = along.get(&mine) else {
            continue;
        };
        #[cfg(feature = "test-hooks")]
        work::add(|w| w.strand_pairs += others.len());
        for &(j, range) in others {
            if j == i {
                continue;
            }
            let lo = at.0.min(at.1).max(range.0.min(range.1));
            let hi = at.0.max(at.1).min(range.0.max(range.1));
            if hi <= lo {
                continue;
            }
            let chord = curve.point_at(lo, tol)?.distance(curve.point_at(hi, tol)?);
            let held = longest.entry((j, k)).or_insert((0.0, Point::ORIGIN));
            if chord > held.0 {
                *held = (chord, curve.point_at(0.5 * (lo + hi), tol)?);
            }
        }
    }
    let mut beside: Vec<Beside> = longest
        .into_iter()
        .filter(|(_, (chord, _))| *chord > 0.0)
        .map(|((j, strand), (along, middle))| {
            let other = &fused.pieces[j];
            Beside {
                face: FaceRef::of(fused, other.from_a, other.face),
                strand,
                along,
                middle,
            }
        })
        .collect();
    beside.sort_by(|p, q| {
        (p.face.from_a, p.face.face, p.strand).cmp(&(q.face.from_a, q.face.face, q.strand))
    });
    Ok(Some(Sliver { outline, beside }))
}

/// The outline of `piece`: for a plane piece every strand of which is
/// straight in space, its strands' ends and its nodes; for a piece of a
/// spline patch with positive weights, the control points of the patch
/// over the piece's box in the chart (see [`chart_box`]), whose hull holds
/// the patch there and so the piece. `None` otherwise.
fn outline(
    fused: &GeneralFused,
    piece: &FacePiece,
    tol: Tolerances,
) -> OgeomResult<Option<Outline>> {
    let (own, _) = sides(fused, piece.from_a);
    let face = &own.faces[piece.face];
    let stated = face.tolerance.max(tol.confusion());
    match &face.surface {
        SurfaceGeometry::Plane(_) => {}
        SurfaceGeometry::BSpline(patch) if patch.grid().points().iter().all(|w| w.weight > 0.0) => {
            let Some((u, v)) = chart_box(fused, piece, face, tol)? else {
                return Ok(None);
            };
            // A box reaching past the patch's domain, as the pcurves of a
            // piece across a closed patch's join do, holds part of the
            // piece the patch over the box leaves out: no outline then.
            // Only rounding past the domain's ends is taken back in.
            let (u0, u1) = patch.u_knots().domain();
            let (v0, v1) = patch.v_knots().domain();
            let slack = |lo: f64, hi: f64| 1e-9 * (hi - lo).abs().max(1.0);
            if u.0 < u0 - slack(u0, u1)
                || u.1 > u1 + slack(u0, u1)
                || v.0 < v0 - slack(v0, v1)
                || v.1 > v1 + slack(v0, v1)
            {
                return Ok(None);
            }
            let (u, v) = ((u.0.max(u0), u.1.min(u1)), (v.0.max(v0), v.1.min(v1)));
            if u.0 >= u.1 || v.0 >= v.1 {
                return Ok(None);
            }
            let Ok(over) = patch.segment(u, v, tol) else {
                return Ok(None);
            };
            return Ok(Some(
                over.grid()
                    .points()
                    .iter()
                    .map(|w| (w.point(), stated))
                    .collect(),
            ));
        }
        _ => return Ok(None),
    }
    let mut points = Vec::new();
    for ring in &piece.rings {
        for traversal in ring {
            let (curve, range, own) = match &traversal.tag {
                Tag::Boundary { edge, range } => {
                    let e = &face.edges[*edge];
                    (&*e.curve, *range, e.tolerance)
                }
                Tag::Section { section, range } => {
                    let s = &fused.sections[*section];
                    (&s.curve, *range, s.tolerance)
                }
                Tag::Contact { contact, range } => {
                    let c = &fused.contacts[*contact];
                    (&c.curve, *range, c.tolerance)
                }
                Tag::Pole { .. } => return Ok(None),
            };
            if !matches!(curve, Curve::Line(_)) {
                return Ok(None);
            }
            let own = own.max(stated);
            for at in [range.0, range.1] {
                points.push((curve.point_at(at, tol)?, own));
            }
            for node in traversal.nodes.iter().flatten() {
                points.push((face.surface.point_at(node.x, node.y, tol)?, stated));
            }
        }
    }
    Ok((!points.is_empty()).then_some(points))
}

/// The box in `face`'s chart holding `piece`: the hull of each strand's
/// pcurve over its stretch, a line's ends or a spline's control points
/// over that stretch with positive weights, and of the nodes its rings
/// close on. The rings bound the piece in the chart, so the piece lies in
/// their hull. `None` where a strand is a pole, runs on a seam, or has
/// some other pcurve.
fn chart_box(
    fused: &GeneralFused,
    piece: &FacePiece,
    face: &GFace,
    tol: Tolerances,
) -> OgeomResult<Option<ChartBox>> {
    let proportional = |r: f64, (c0, c1): (f64, f64), (p0, p1): (f64, f64)| {
        (c1 != c0).then_some(p0 + (r - c0) / (c1 - c0) * (p1 - p0))
    };
    let mut u = (f64::INFINITY, f64::NEG_INFINITY);
    let mut v = (f64::INFINITY, f64::NEG_INFINITY);
    let mut take = |p: ogeom_math::Point2| {
        u = (u.0.min(p.x), u.1.max(p.x));
        v = (v.0.min(p.y), v.1.max(p.y));
    };
    for ring in &piece.rings {
        for traversal in ring {
            let (pcurve, (lo, hi)) = match &traversal.tag {
                Tag::Boundary { edge, range } => {
                    let e = &face.edges[*edge];
                    if e.other_side.is_some() || e.seam.is_some() {
                        return Ok(None);
                    }
                    let (Some(lo), Some(hi)) = (
                        proportional(range.0, e.crange, e.prange),
                        proportional(range.1, e.crange, e.prange),
                    ) else {
                        return Ok(None);
                    };
                    (&e.pcurve, (lo, hi))
                }
                Tag::Section { section, range } => {
                    let s = &fused.sections[*section];
                    (if piece.from_a { &s.pc_a } else { &s.pc_b }, *range)
                }
                Tag::Contact { contact, range } => {
                    let c = &fused.contacts[*contact];
                    if c.target_from_a != piece.from_a || c.target_face != piece.face {
                        return Ok(None);
                    }
                    let (Some(lo), Some(hi)) = (
                        proportional(range.0, c.crange, c.prange),
                        proportional(range.1, c.crange, c.prange),
                    ) else {
                        return Ok(None);
                    };
                    (&c.pcurve, (lo, hi))
                }
                Tag::Pole { .. } => return Ok(None),
            };
            let (lo, hi) = (lo.min(hi), lo.max(hi));
            match pcurve {
                PlanarCurve::Line(_) => {
                    take(pcurve.point_at(lo, tol)?);
                    take(pcurve.point_at(hi, tol)?);
                }
                PlanarCurve::BSpline(b) if b.control_points().iter().all(|w| w.weight > 0.0) => {
                    if hi <= lo {
                        take(pcurve.point_at(lo, tol)?);
                        continue;
                    }
                    let Ok((_, over)) =
                        ogeom_math::bspline::restrict(b.knots(), b.control_points(), (lo, hi), tol)
                    else {
                        return Ok(None);
                    };
                    for w in over {
                        take(w.point());
                    }
                }
                _ => return Ok(None),
            }
            for node in traversal.nodes.iter().flatten() {
                take(*node);
            }
        }
    }
    Ok((u.0 <= u.1 && v.0 <= v.1).then_some((u, v)))
}

/// The straight edges of `shape`, each as its ends and its tolerance: a
/// line, or a spline of degree one with positive weights that is one span
/// over the edge's range, which runs straight between its two control
/// points there.
fn straight_edges(
    model: &Model,
    shape: &Shape,
    tol: Tolerances,
) -> OgeomResult<Vec<(Point, Point, f64)>> {
    let mut out = Vec::new();
    for edge in explore_unique(model, shape, ShapeType::Edge)? {
        let Some(data) = model.node(&edge).and_then(|n| n.data().as_edge()) else {
            continue;
        };
        let Some(ogeom_topo::EdgeRepr::Curve3d {
            curve,
            location,
            range,
        }) = data.curve3d()
        else {
            continue;
        };
        if !location.is_identity() || !edge.location().is_identity() {
            continue;
        }
        let ends = match model.geometry().curve(*curve) {
            Some(line @ Curve::Line(_)) => {
                (line.point_at(range.0, tol)?, line.point_at(range.1, tol)?)
            }
            Some(Curve::BSpline(b))
                if b.degree() == 1 && b.control_points().iter().all(|w| w.weight > 0.0) =>
            {
                let (lo, hi) = (range.0.min(range.1), range.0.max(range.1));
                match ogeom_math::bspline::restrict(b.knots(), b.control_points(), (lo, hi), tol) {
                    Ok((_, over)) if over.len() == 2 => (over[0].point(), over[1].point()),
                    _ => continue,
                }
            }
            _ => continue,
        };
        out.push((ends.0, ends.1, data.tolerance.get()));
    }
    Ok(out)
}

/// How far `p` stands from the segment from `a` to `b`.
fn from_segment(p: Point, (a, b): (Point, Point)) -> f64 {
    let run = b - a;
    let length = run.dot(run);
    if length <= 0.0 {
        return p.distance(a);
    }
    let t = ((p - a).dot(run) / length).clamp(0.0, 1.0);
    p.distance(a + run * t)
}

/// Whether every one of `slivers` lies, whole, within what one straight
/// edge of `edges` and its own outline state, summed, between two pieces
/// beside it on two of its strands, one either side of that edge, each
/// along a stretch longer than that tube is wide, whose faces' images in
/// the result, as `images_of` gives them, are not empty and share no face.
///
/// Each outline point must lie within the edge's tolerance and what the
/// outline states there of the edge's segment. The distance from a
/// segment is convex, and the piece lies in the hull of its outline, so
/// the piece lies there over its whole extent, not at its corners only.
/// The piece itself spans no more than the tube, so a layer it bounds is
/// thicker than that only where pieces beside it carry the layer on. Such
/// a piece meets this one along a stretch longer than the tube is wide.
/// Two of them are asked for, on different strands whose shared stretches'
/// middles stand on opposite sides of the edge, or one within the edge's
/// tolerance of it: the segment between those middles, across the edge,
/// passes within that tolerance of its line. Their faces must keep images
/// in the result that share no face: a run that welded shut the layer
/// they carry would leave one of them no image, which this module refuses
/// for a face kept as given, or make the two one face. What the run
/// dropped is then the piece alone, within the tube the result states
/// around one of its own edges.
fn welded_into_edges(
    edges: &[(Point, Point, f64)],
    slivers: &[&Sliver],
    images_of: impl Fn(&FaceRef) -> Vec<ogeom_topo::TShapeId>,
) -> bool {
    slivers.iter().all(|sliver| {
        edges.iter().any(|&(a, b, stated)| {
            let mut most = 0.0_f64;
            for &(p, own) in &sliver.outline {
                if from_segment(p, (a, b)) > stated + own {
                    return false;
                }
                most = most.max(own);
            }
            let width = 2.0 * (stated + most);
            let run = b - a;
            let length = run.dot(run);
            if length <= 0.0 {
                return false;
            }
            // Each side's offset from the edge's line, square to it.
            let across = |p: Point| {
                let d = p - a;
                d - run * (d.dot(run) / length)
            };
            let sides: Vec<(usize, Vector, Vec<ogeom_topo::TShapeId>)> = sliver
                .beside
                .iter()
                .filter(|side| side.along > width)
                .map(|side| (side.strand, across(side.middle), images_of(&side.face)))
                .filter(|(_, _, images)| !images.is_empty())
                .collect();
            sides.iter().enumerate().any(|(k, (strand, at, one))| {
                sides[k + 1..]
                    .iter()
                    .any(|(other_strand, other_at, other)| {
                        other_strand != strand
                            && from_segment(
                                Point::ORIGIN,
                                (Point::ORIGIN + *at, Point::ORIGIN + *other_at),
                            ) <= stated
                            && one.iter().all(|f| !other.contains(f))
                    })
            })
        })
    })
}

/// The loosest tolerance `face`, its edges and its vertices state.
fn stated(model: &Model, face: &GFace) -> OgeomResult<f64> {
    let mut most = face.tolerance;
    for edge in &face.edges {
        most = most.max(edge.tolerance);
    }
    for vertex in explore_unique(model, &face.face, ShapeType::Vertex)? {
        if let Some(t) = model.tolerance_of(&vertex)? {
            most = most.max(t.get());
        }
    }
    Ok(most)
}

/// Whether `face`, lost whole, is stated away by its outline alone: every
/// edge stating `weld` or more, or a plane face within `reach`, or what it
/// and a plane face of `other` state together, of that face's plane along
/// its whole outline.
fn stated_away(
    model: &Model,
    face: &GFace,
    other: &[GFace],
    reach: f64,
    weld: f64,
    tol: Tolerances,
) -> OgeomResult<bool> {
    if !face.edges.is_empty() && face.edges.iter().all(|e| e.tolerance >= weld) {
        return Ok(true);
    }
    if !matches!(face.surface, SurfaceGeometry::Plane(_)) {
        return Ok(false);
    }
    let own = stated(model, face)?;
    for o in other {
        let SurfaceGeometry::Plane(plane) = &o.surface else {
            continue;
        };
        let reach = reach.max(own + stated(model, o)?);
        let mut near = true;
        for edge in &face.edges {
            if farthest_from(plane.plane(), edge, tol)?.is_none_or(|d| d > reach) {
                near = false;
                break;
            }
        }
        if near {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether some face of which `kept` holds a piece has no image among the
/// faces of `built` and is not stated away (see the module's text).
pub(crate) fn lost_a_kept_face(
    model: &Model,
    fused: &GeneralFused,
    kept: &[(usize, bool)],
    built: &Built,
    reach: f64,
    tol: Tolerances,
) -> OgeomResult<bool> {
    let images = images(model, built)?;
    let weld = pieces::weld_limit(tol);
    // Each face with no image, with the pieces of it kept, in the order
    // the pieces come.
    let mut lost: Vec<(bool, usize, Vec<usize>)> = Vec::new();
    let mut place: ogeom_core::FastMap<(bool, usize), Option<usize>> =
        ogeom_core::FastMap::default();
    for &(i, _) in kept {
        let piece = &fused.pieces[i];
        let (own, _) = sides(fused, piece.from_a);
        let at = *place.entry((piece.from_a, piece.face)).or_insert_with(|| {
            (!has_image(&own.faces[piece.face], built, &images)).then(|| {
                lost.push((piece.from_a, piece.face, Vec::new()));
                lost.len() - 1
            })
        });
        if let Some(at) = at {
            lost[at].2.push(i);
        }
    }
    let mut edges = None;
    let mut along = None;
    let mut places = None;
    for (from_a, at, kept_of) in lost {
        let (own, other) = sides(fused, from_a);
        if stated_away(model, &own.faces[at], &other.faces, reach, weld, tol)? {
            continue;
        }
        let along = along.get_or_insert_with(|| strand_index(fused, kept));
        let mut slivers = Vec::with_capacity(kept_of.len());
        for i in kept_of {
            match sliver(fused, along, i, tol)? {
                Some(s) => slivers.push(s),
                None => return Ok(true),
            }
        }
        let edges = match &edges {
            Some(edges) => edges,
            None => edges.insert(straight_edges(model, &built.shape, tol)?),
        };
        let places = places.get_or_insert_with(|| face_places(fused));
        let images_of = |face: &FaceRef| {
            face.find(fused, places)
                .map_or_else(Vec::new, |f| images_in(f, built, &images))
        };
        if !welded_into_edges(edges, &slivers.iter().collect::<Vec<_>>(), images_of) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether some face a run at the confusion as given kept a piece of has
/// no image among the faces of `built`, a run at a wider confusion, and is
/// not stated away: that run took a layer the confusion as given kept for
/// one surface. A face is known in this run by its node, or on a solid
/// baked anew, by its place among as many faces with none set aside.
pub(crate) fn lost_a_face_kept_as_given(
    model: &Model,
    fused: &GeneralFused,
    built: &Built,
    reach: f64,
    tol: Tolerances,
) -> OgeomResult<bool> {
    let kept = swap_kept_faces(KeptFaces::default());
    let lost = lost_of(model, fused, &kept, built, reach, tol);
    swap_kept_faces(kept);
    lost
}

fn lost_of(
    model: &Model,
    fused: &GeneralFused,
    kept: &KeptFaces,
    built: &Built,
    reach: f64,
    tol: Tolerances,
) -> OgeomResult<bool> {
    if kept.is_empty() {
        return Ok(false);
    }
    let images = images(model, built)?;
    let weld = pieces::weld_limit(tol);
    let places = face_places(fused);
    let mut edges = None;
    for k in kept.values() {
        let (_, other) = sides(fused, k.at.from_a);
        let Some(face) = k.at.find(fused, &places) else {
            continue;
        };
        if has_image(face, built, &images)
            || stated_away(model, face, &other.faces, reach, weld, tol)?
        {
            continue;
        }
        let Some(slivers) = &k.slivers else {
            return Ok(true);
        };
        let edges = match &edges {
            Some(edges) => edges,
            None => edges.insert(straight_edges(model, &built.shape, tol)?),
        };
        let images_of = |face: &FaceRef| {
            face.find(fused, &places)
                .map_or_else(Vec::new, |f| images_in(f, built, &images))
        };
        if !welded_into_edges(edges, &slivers.iter().collect::<Vec<_>>(), images_of) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// The faces of `built`.
fn images(model: &Model, built: &Built) -> OgeomResult<ogeom_core::FastSet<ogeom_topo::TShapeId>> {
    Ok(explore_unique(model, &built.shape, ShapeType::Face)?
        .iter()
        .map(Shape::node)
        .collect())
}

/// The images of `face` among `images`, the faces of `built`.
fn images_in(
    face: &GFace,
    built: &Built,
    images: &ogeom_core::FastSet<ogeom_topo::TShapeId>,
) -> Vec<ogeom_topo::TShapeId> {
    built
        .history
        .trace(&face.face)
        .iter()
        .map(Shape::node)
        .filter(|f| images.contains(f))
        .collect()
}

/// Whether `face` has an image among `images`, the faces of `built`.
fn has_image(
    face: &GFace,
    built: &Built,
    images: &ogeom_core::FastSet<ogeom_topo::TShapeId>,
) -> bool {
    built
        .history
        .trace(&face.face)
        .iter()
        .any(|f| images.contains(&f.node()))
}

/// How far from `plane` the face `edge` bounds stands at most along it,
/// where that is known in closed form: the curve's farthest, and the
/// edge's tolerance, within which the face's own image of it lies. The
/// curve's farthest is at a line's ends; for a circle or an ellipse, over
/// the whole curve, its centre's distance and the reach of its axes along
/// the plane's normal; for a spline with positive weights, at its control
/// points, whose hull holds the curve. `None` for any other curve.
fn farthest_from(
    plane: ogeom_math::Plane,
    edge: &BoundaryEdge,
    tol: Tolerances,
) -> OgeomResult<Option<f64>> {
    let n = plane.normal().vector();
    let along = |frame: ogeom_math::Frame, (rx, ry): (f64, f64)| {
        (rx * n.dot(frame.x().vector())).hypot(ry * n.dot(frame.y().vector()))
    };
    let curve = match &*edge.curve {
        Curve::Line(_) => {
            let ends = [edge.crange.0, edge.crange.1].map(|t| edge.curve.point_at(t, tol));
            let mut most = 0.0_f64;
            for end in ends {
                most = most.max(plane.distance_to(end?));
            }
            most
        }
        Curve::Circle(c) => {
            let c = c.circle();
            plane.distance_to(c.centre()) + along(c.frame(), (c.radius(), c.radius()))
        }
        Curve::Ellipse(e) => {
            let e = e.ellipse();
            plane.distance_to(e.centre()) + along(e.frame(), (e.major_radius(), e.minor_radius()))
        }
        Curve::BSpline(b) if b.control_points().iter().all(|w| w.weight > 0.0) => b
            .control_points()
            .iter()
            .map(|w| plane.distance_to(w.point()))
            .fold(0.0, f64::max),
        _ => return Ok(None),
    };
    Ok(Some(curve + edge.tolerance))
}
