//! Tangent propagation: the edges a blend picked on one edge runs on to.

use ogeom_core::{FastMap, OgeomResult, Tolerances, ogeom_bail};
use ogeom_geom::Curve3d as _;
use ogeom_math::{Point, Vector};
use ogeom_topo::{Filter, Model, NodeData, SameKey, Shape, ShapeType, explore, explore_unique};

/// The widest turn, in radians, at which two edges meeting at a vertex
/// still run on as one tangent chain by default: one degree (ADR 0001,
/// amendment "tangent chains stop at a kink").
pub const TANGENT_CHAIN_ANGLE: f64 = core::f64::consts::PI / 180.0;

/// Which vertices a tangent chain runs on through. [`tangent_chain`] is
/// [`tangent_chain_with`] under [`ChainRules::new`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ChainRules {
    /// The widest turn, in radians, still taken as tangent: between the
    /// way one edge leaves a vertex and the way the next arrives, and
    /// between two faces' normals for [`through_fading`](Self::through_fading).
    pub angle: f64,
    /// Also run on where both edges' creases fade at the shared vertex:
    /// each edge's two faces have normals agreeing within `angle` there,
    /// whatever the angle between the edges. Edges with no crease anywhere
    /// (a seam, a smooth edge) are never taken this way.
    pub through_fading: bool,
    /// Also run on where two edges meet in a cusp: both leave the vertex
    /// the same way, within `angle`.
    pub through_cusps: bool,
}

impl ChainRules {
    /// Edges running on into each other within `angle` only: no fading
    /// creases, no cusps.
    #[must_use]
    pub const fn new(angle: f64) -> Self {
        Self {
            angle,
            through_fading: false,
            through_cusps: false,
        }
    }
}

impl Default for ChainRules {
    fn default() -> Self {
        Self::new(TANGENT_CHAIN_ANGLE)
    }
}

/// `edges` and every edge of `solid` reached from them through vertices
/// where two edges run on into each other, turning by at most `angle`
/// radians there ([`TANGENT_CHAIN_ANGLE`] by default).
///
/// This is the tangent propagation of a fillet or chamfer request: a
/// picked side of a rounded outline brings the arcs and the sides past
/// them, and the chain stops where the outline turns a corner. A kink
/// wider than `angle` stops it, however slight it looks. The edges come
/// back with `edges` first, in their order, then each edge reached, in the
/// order the walk reaches it, so the same request gives the same list.
///
/// Two edges run on into each other at a vertex they share when the way
/// one leaves the vertex is the way the other arrives, within `angle`.
/// Edges meeting back to back (a cusp) do not, nor do two edges meeting at
/// an angle where their creases fade; [`tangent_chain_with`] takes those
/// on request. The angle chooses edges only: the blend engine runs bands
/// on into each other with no corner only where the edges are tangent, and
/// closes any other vertex of the chain as a corner.
///
/// The vertex decides where two edges meet, not the distance between
/// their curves: each end of an edge belongs to the nearer of its two
/// vertices, and two ends at one vertex meet however far apart their
/// curves' end points stand (an imported edge often leaves its vertex by
/// more than the vertex's tolerance). Ends at two different vertices never
/// meet, however close. A vertex is a node at one location: a swept
/// solid's top loop reuses its bottom loop's nodes moved up, and the two
/// loops share no vertex.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if
/// `angle` is not in `[0, π/2)`, or an edge of `edges` is not one of
/// `solid`'s.
pub fn tangent_chain(
    model: &Model,
    solid: &Shape,
    edges: &[Shape],
    angle: f64,
    tol: Tolerances,
) -> OgeomResult<Vec<Shape>> {
    tangent_chain_with(model, solid, edges, ChainRules::new(angle), tol)
}

/// [`tangent_chain`] under `rules`: also through vertices where both
/// edges' creases fade ([`ChainRules::through_fading`]), or where two
/// edges meet in a cusp ([`ChainRules::through_cusps`]).
///
/// A crease fades at a vertex where its two faces turn tangent to each
/// other: two equal drums crossing at right angles meet along two
/// ellipses, and the four arcs meeting at each point where the drums
/// touch all fade there. Picking one arc takes its ellipse alone by
/// default, and the whole seam through fading creases (ADR 0001,
/// amendment "tangent chains through fading creases").
///
/// # Errors
///
/// As [`tangent_chain`], for `rules.angle`.
pub fn tangent_chain_with(
    model: &Model,
    solid: &Shape,
    edges: &[Shape],
    rules: ChainRules,
    tol: Tolerances,
) -> OgeomResult<Vec<Shape>> {
    let angle = rules.angle;
    if !(0.0..core::f64::consts::FRAC_PI_2).contains(&angle) {
        ogeom_bail!(
            Construction,
            "a tangent chain's angle of {angle} rad is not in [0, π/2)"
        );
    }
    let all = explore_unique(model, solid, ShapeType::Edge)?;
    let mut vertices: FastMap<SameKey, u32> = FastMap::default();
    let ends: Vec<Vec<End>> = all
        .iter()
        .map(|e| edge_ends(model, e, &mut vertices, tol))
        .collect::<OgeomResult<_>>()?;
    // The edges with an end at each vertex, in edge order.
    let mut at_vertex: FastMap<u32, Vec<usize>> = FastMap::default();
    for (j, mine) in ends.iter().enumerate() {
        for end in mine {
            let list = at_vertex.entry(end.vertex).or_default();
            if list.last() != Some(&j) {
                list.push(j);
            }
        }
    }
    let cos = angle.cos();
    let mut fading = Fading::new(all.len());
    let mut taken = vec![false; all.len()];
    let mut chain: Vec<Shape> = Vec::with_capacity(edges.len());
    let mut queue: Vec<usize> = Vec::new();
    for edge in edges {
        let Some(i) = all.iter().position(|e| e.is_same(edge)) else {
            ogeom_bail!(
                Construction,
                "an edge of the tangent chain is not one of the solid's edges"
            );
        };
        if !taken[i] {
            taken[i] = true;
            chain.push(edge.clone());
            queue.push(i);
        }
    }
    let mut candidates: Vec<usize> = Vec::new();
    let mut next = 0;
    while next < queue.len() {
        let i = queue[next];
        next += 1;
        candidates.clear();
        for a in &ends[i] {
            candidates.extend(at_vertex.get(&a.vertex).into_iter().flatten());
        }
        candidates.sort_unstable();
        candidates.dedup();
        for &j in &candidates {
            if taken[j] {
                continue;
            }
            let mut meets = false;
            'pairs: for (ka, a) in ends[i].iter().enumerate() {
                for (kb, b) in ends[j].iter().enumerate() {
                    if a.vertex != b.vertex {
                        continue;
                    }
                    let turn = a.leaving.dot(b.leaving);
                    if -turn >= cos || (rules.through_cusps && turn >= cos) {
                        meets = true;
                        break 'pairs;
                    }
                    if rules.through_fading
                        && fading.fades(model, solid, &all, &ends, i, ka, cos, tol)?
                        && fading.fades(model, solid, &all, &ends, j, kb, cos, tol)?
                    {
                        meets = true;
                        break 'pairs;
                    }
                }
            }
            if meets {
                taken[j] = true;
                chain.push(all[j].clone());
                queue.push(j);
            }
        }
    }
    Ok(chain)
}

/// Which ends of a solid's edges have a fading crease, each part worked
/// out the first time the walk needs it.
struct Fading {
    /// Each edge's faces, by index into the solid's edges, gathered in one
    /// pass over the solid the first time any end is asked about.
    faces: Option<Vec<Vec<Shape>>>,
    /// Per edge, whether its two faces' normals agree at each of its ends.
    agree: Vec<[Option<bool>; 2]>,
    /// Per edge, whether its two faces' normals disagree somewhere inside.
    creased: Vec<Option<bool>>,
}

impl Fading {
    fn new(edges: usize) -> Self {
        Self {
            faces: None,
            agree: vec![[None; 2]; edges],
            creased: vec![None; edges],
        }
    }

    /// Whether the crease of edge `i` of `all` fades at its end `k`: its
    /// two faces' outward normals agree within the angle of cosine `cos`
    /// there, and disagree somewhere inside the edge. An edge with other
    /// than two faces, or with one face on both sides (a seam), has no
    /// crease to fade. The end is tested first, the inside only where the
    /// end agrees.
    #[allow(
        clippy::too_many_arguments,
        reason = "the walk's own state, passed down rather than captured"
    )]
    fn fades(
        &mut self,
        model: &Model,
        solid: &Shape,
        all: &[Shape],
        ends: &[Vec<End>],
        i: usize,
        k: usize,
        cos: f64,
        tol: Tolerances,
    ) -> OgeomResult<bool> {
        if self.agree[i][k] == Some(false) || self.creased[i] == Some(false) {
            return Ok(false);
        }
        if self.faces.is_none() {
            self.faces = Some(faces_of_edges(model, solid, all)?);
        }
        let faces = self.faces.as_ref().map_or(&[][..], |f| f[i].as_slice());
        let [f, g] = faces else {
            self.creased[i] = Some(false);
            return Ok(false);
        };
        if f.is_same(g) {
            self.creased[i] = Some(false);
            return Ok(false);
        }
        let agree = |p: Point| -> OgeomResult<Option<bool>> {
            let (Some(n), Some(m)) = (outward(model, f, p, tol)?, outward(model, g, p, tol)?)
            else {
                return Ok(None);
            };
            Ok(Some(n.dot(m) >= cos))
        };
        if self.agree[i][k].is_none() {
            self.agree[i][k] = Some(agree(ends[i][k].at)? == Some(true));
        }
        if self.agree[i][k] == Some(false) {
            return Ok(false);
        }
        if self.creased[i].is_none() {
            let mut creased = false;
            if let Ok((curve, (s, t))) = crate::support::edge_curve(model, &all[i], tol) {
                for step in 1..8 {
                    let p = curve.point_at(s + (t - s) * f64::from(step) / 8.0, tol)?;
                    if agree(p)? == Some(false) {
                        creased = true;
                        break;
                    }
                }
            }
            self.creased[i] = Some(creased);
        }
        Ok(self.creased[i] == Some(true))
    }
}

/// `faces` and every face of `solid` reached from them across edges along
/// which the two faces meet tangent, within `angle`: the faces a selection
/// carries along when it propagates over smooth edges, as a draft or a face
/// offset does.
///
/// Two faces meet tangent along an edge when their outward normals agree
/// within `angle` at every sample along it (seven inside the edge; its
/// ends, where a face may have no normal, are not read). Faces meeting
/// only at a vertex are not reached, nor across an edge held by one face
/// twice (a seam) or by more than two. The seeds come first, in their
/// order, then the faces reached, nearest first; each face once, as the
/// solid's own occurrence.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if
/// `angle` is not in `[0, π/2)`, or a face of `faces` is not one of
/// `solid`'s.
pub fn tangent_faces(
    model: &Model,
    solid: &Shape,
    faces: &[Shape],
    angle: f64,
    tol: Tolerances,
) -> OgeomResult<Vec<Shape>> {
    tangent_faces_with(model, solid, faces, angle, &|_| true, tol)
}

/// [`tangent_faces`] crossing only into faces `reach` accepts: a face it
/// refuses is neither reached nor walked through. The seeds are kept
/// whatever `reach` says of them.
///
/// # Errors
///
/// As [`tangent_faces`].
pub fn tangent_faces_with(
    model: &Model,
    solid: &Shape,
    faces: &[Shape],
    angle: f64,
    reach: &dyn Fn(&Shape) -> bool,
    tol: Tolerances,
) -> OgeomResult<Vec<Shape>> {
    if !(0.0..core::f64::consts::FRAC_PI_2).contains(&angle) {
        ogeom_bail!(
            Construction,
            "a tangent chain's angle of {angle} rad is not in [0, π/2)"
        );
    }
    let cos = angle.cos();
    let own = explore_unique(model, solid, ShapeType::Face)?;
    let mut occurrence: FastMap<SameKey, Shape> = FastMap::default();
    for face in explore(model, solid, Filter::OfType(ShapeType::Face))? {
        occurrence.entry(SameKey(face.clone())).or_insert(face);
    }
    // The faces holding each edge, each face once per edge.
    let mut holders: FastMap<SameKey, Vec<usize>> = FastMap::default();
    let mut edges_of: Vec<Vec<Shape>> = Vec::with_capacity(own.len());
    for (k, face) in own.iter().enumerate() {
        let edges = explore_unique(model, face, ShapeType::Edge)?;
        for edge in &edges {
            let held = holders.entry(SameKey(edge.clone())).or_default();
            if !held.contains(&k) {
                held.push(k);
            }
        }
        edges_of.push(edges);
    }
    let index = |face: &Shape| own.iter().position(|f| f.is_same(face));
    let mut chosen: Vec<usize> = Vec::new();
    for face in faces {
        let Some(k) = index(face) else {
            ogeom_bail!(
                Construction,
                "a face of the tangent chain's seeds is not one of the solid's"
            );
        };
        if !chosen.contains(&k) {
            chosen.push(k);
        }
    }
    let outward_of = |k: usize, p: Point| -> OgeomResult<Option<Vector>> {
        let face = occurrence.get(&SameKey(own[k].clone())).unwrap_or(&own[k]);
        outward(model, face, p, tol)
    };
    let tangent_along = |edge: &Shape, a: usize, b: usize| -> OgeomResult<bool> {
        let Ok((curve, (s, t))) = crate::support::edge_curve(model, edge, tol) else {
            return Ok(false);
        };
        let mut read = false;
        for step in 1..8 {
            let p = curve.point_at(s + (t - s) * f64::from(step) / 8.0, tol)?;
            let (Some(n), Some(m)) = (outward_of(a, p)?, outward_of(b, p)?) else {
                continue;
            };
            if n.dot(m) < cos {
                return Ok(false);
            }
            read = true;
        }
        Ok(read)
    };
    let mut next = 0;
    while next < chosen.len() {
        let a = chosen[next];
        next += 1;
        for edge in &edges_of[a] {
            let held = holders
                .get(&SameKey(edge.clone()))
                .map_or(&[][..], Vec::as_slice);
            let [x, y] = held else { continue };
            let b = if *x == a { *y } else { *x };
            if chosen.contains(&b) || !reach(&own[b]) || !tangent_along(edge, a, b)? {
                continue;
            }
            chosen.push(b);
        }
    }
    Ok(chosen
        .into_iter()
        .map(|k| {
            occurrence
                .get(&SameKey(own[k].clone()))
                .cloned()
                .unwrap_or_else(|| own[k].clone())
        })
        .collect())
}

/// The faces of `solid` holding each edge of `all`, a face listed once per
/// time it appears in the solid.
fn faces_of_edges(model: &Model, solid: &Shape, all: &[Shape]) -> OgeomResult<Vec<Vec<Shape>>> {
    let index: FastMap<SameKey, usize> = all
        .iter()
        .enumerate()
        .map(|(i, e)| (SameKey(e.clone()), i))
        .collect();
    let mut out = vec![Vec::new(); all.len()];
    let mut seen = Vec::new();
    for face in explore(model, solid, Filter::OfType(ShapeType::Face))? {
        seen.clear();
        for edge in explore(model, &face, Filter::OfType(ShapeType::Edge))? {
            if let Some(&i) = index.get(&SameKey(edge))
                && !seen.contains(&i)
            {
                seen.push(i);
                out[i].push(face.clone());
            }
        }
    }
    Ok(out)
}

/// `face`'s outward normal at the point of it nearest `p`.
fn outward(model: &Model, face: &Shape, p: Point, tol: Tolerances) -> OgeomResult<Option<Vector>> {
    let n = crate::marched::face_normal_near(model, face, p, tol)?;
    Ok(n.map(|n| {
        if face.orientation() == ogeom_topo::Orientation::Reversed {
            -n
        } else {
            n
        }
    }))
}

/// An end of an edge: the vertex there, its point, the unit direction the
/// edge leaves the vertex in.
struct End {
    /// The vertex, numbered by node and location together: one node placed
    /// twice (a swept solid's top and bottom) is two vertices.
    vertex: u32,
    at: Point,
    leaving: Vector,
}

/// `edge`'s ends, placed in the world; none for an edge with no curve, a
/// degenerate one, or one that leaves a vertex with no direction. Each
/// vertex is numbered in `vertices` the first time any edge reaches it.
fn edge_ends(
    model: &Model,
    edge: &Shape,
    vertices: &mut FastMap<SameKey, u32>,
    tol: Tolerances,
) -> OgeomResult<Vec<End>> {
    let Some((first, last)) = ogeom_algo::edge_vertices(model, edge)? else {
        return Ok(Vec::new());
    };
    let Ok((curve, (s, t))) = crate::support::edge_curve(model, edge, tol) else {
        return Ok(Vec::new());
    };
    let mut vertex = |v: &Shape| -> Option<(u32, Point)> {
        let NodeData::Vertex(data) = model.node(v)?.data() else {
            return None;
        };
        let at = v.transform(model.datums()).ok()?.apply(data.point);
        let next = u32::try_from(vertices.len()).ok()?;
        Some((*vertices.entry(SameKey(v.clone())).or_insert(next), at))
    };
    let (Some(a), Some(b)) = (vertex(&first), vertex(&last)) else {
        return Ok(Vec::new());
    };
    let mut out = Vec::with_capacity(2);
    for (u, sign) in [(s, 1.0), (t, -1.0)] {
        let at = curve.point_at(u, tol)?;
        let d = curve.d1_at(u, tol)? * sign;
        let length = d.magnitude();
        if length <= tol.confusion() {
            continue;
        }
        // The vertex this end stands at: the nearer of the two.
        let (vertex, _) = if at.distance(a.1) <= at.distance(b.1) {
            a
        } else {
            b
        };
        out.push(End {
            vertex,
            at,
            leaving: d / length,
        });
    }
    Ok(out)
}
