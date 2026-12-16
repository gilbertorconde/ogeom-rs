//! Lofts that follow guide curves.
//!
//! A guided loft is a Gordon surface. The skin across the sections (each
//! section's control points interpolated across, as an unguided loft
//! does) is corrected, for each guide, by the guide's departure from that
//! skin's interpolation of the guide's own crossing points, the
//! corrections blended along the sections by the functions that
//! interpolate across the guides. For that, every section is paced so each
//! guide crosses it at one common parameter and every guide so it crosses
//! each section at one common parameter, both by a piecewise linear change
//! of parameter, which leaves every curve where it is.
//!
//! The sum is taken in homogeneous coordinates. Each guide is first given
//! the weight the sections carry where it crosses them, by multiplying it
//! through with the scalar spline that interpolates the ratio of the
//! weights (which leaves the guide where it is). At a crossing the guide's
//! term and the section's are then one homogeneous point, the corrections
//! vanish on every section, and the skin passes through every section
//! exactly and along every guide to within the distance by which the guide
//! misses the sections. Both are proved on the skin's net to within ten
//! confusions ([`follow`]).
//!
//! An end condition makes the sum's interpolation across the sections a
//! Hermite one: a derivative row at that end, so each section's function
//! leaves the end level and one more function carries the slope, the
//! condition's slope along the section. Each guide's departure is then
//! taken from the skin's interpolation of its crossings and of its own
//! slope at that end, so the departures leave the end level too, and the
//! skin's slope across the end section is the condition's at every point
//! of it. On a guide the skin is the guide wherever the condition's slope
//! at its crossing is the guide's own: each guide must leave along the
//! condition, and the condition's speed along the section is the spline
//! that takes each guide's speed at its crossing, blended between them by
//! the functions that interpolate across the guides.
//!
//! An end that holds a face's curvature adds a second derivative row: the
//! section's functions and the departures leave the end level to second
//! order, and one more function carries the row, each guide's homogeneous
//! second derivative with its part along the face's normal taken out,
//! blended between the guides by the same functions. On a plane the
//! plane's equation is linear in homogeneous points and reads naught on
//! every vector blended, so it reads naught on the skin and on its first
//! two derivatives across the end. On a cylinder or a cone met along a
//! circle about its axis the row is the section's homogeneous point and two
//! fields in the face's tangent plane, linear in it, each times a blended
//! scalar ([`end_bend`]). Either way the skin's second derivative across
//! the end has no part along the face's normal at every point of the
//! section.

use ogeom_algo::{Built, History};
use ogeom_core::{OgeomResult, Tolerances, ogeom_bail};
use ogeom_geom::Curve3d as _;
use ogeom_geom::{BSplineCurve, BSplineSurface};
use ogeom_math::bspline::{self, Spline};
use ogeom_math::{Axis, Blend, KnotVector, Plane, Point, Vector, Weighted};
use ogeom_topo::{Model, Shape};

use super::bounded::transposed;
use super::follow::{self, Verdict};
use super::{
    KNOT_SAME, Section, SectionEdge, inverted, read_section, record_edges, sheet, standard,
    surface_of,
};

/// Parameters closer than this to each other, or to an end of the unit
/// domain, are one parameter.
const ONE_PARAMETER: f64 = 1e-8;

/// The least a conditioned end's blended speed may fall to, as a share of
/// its largest coefficient: below it the skin all but stands still across
/// the section, its tangent plane there barely set, and is refused.
const SPEED_FLOOR: f64 = 1e-6;

/// A homogeneous spline: a rational curve's control points multiplied
/// through by their weights.
type Homogeneous = Spline<Weighted<Point>>;

/// A face a guided loft's curvature end continues, placed: one that does
/// not curve across the section, so the skin's second derivative across
/// it has no part along the face's normal.
#[derive(Clone, Copy)]
pub(super) enum Curving {
    /// A plane.
    Flat(Plane),
    /// A cylinder (no apex) or a cone, its axis and apex, met along one
    /// circle about the axis and left along the axis or the rulings.
    Axial { axis: Axis, apex: Option<Point> },
}

/// One Gordon patch: its surface, with the knots and homogeneous net it
/// was built from, rows across the sections.
pub(super) struct Patch {
    pub(super) surface: BSplineSurface,
    pub(super) u: KnotVector,
    pub(super) v: KnotVector,
    pub(super) net: Vec<Vec<Weighted<Point>>>,
}

/// The end conditions a guided loft holds at its first and last sections.
pub(super) trait EndConditions {
    /// Read the conditions against `sections`, as the skin will pass
    /// through them, refusing by name what they cannot hold.
    ///
    /// # Errors
    ///
    /// As the conditions refuse.
    fn read(&mut self, model: &Model, sections: &[Section], tol: Tolerances) -> OgeomResult<()>;

    /// Settle the slopes the conditions set at the corners of `sections`,
    /// the sections as the skin will run along them: a closed section cut
    /// open at a guide has its one corner there.
    ///
    /// # Errors
    ///
    /// As the conditions refuse.
    fn corners(&mut self, model: &Model, sections: &[Section], tol: Tolerances) -> OgeomResult<()>;

    /// The slope across the first (`first`) or last section the condition
    /// sets at each control point of `curve`, the section's edge `e` as
    /// the skin is paced along it: each column's vector, so their rational
    /// blend with the curve's weights is the slope at every point of it.
    /// Returns `curve` refined as the condition needed, unchanged in
    /// place and pace, with its vectors; `None` where that end is free.
    ///
    /// # Errors
    ///
    /// As the conditions refuse.
    fn columns(
        &self,
        model: &Model,
        first: bool,
        e: usize,
        curve: &BSplineCurve,
        tol: Tolerances,
    ) -> OgeomResult<Option<(BSplineCurve, Vec<Vector>)>>;

    /// How far, in radians, a guide may leave the first (`first`) or last
    /// section off the condition's direction there and still be taken as
    /// leaving along it: no more than the direction is known to.
    fn lean(&self, first: bool, tol: Tolerances) -> f64;

    /// Whether the skin must be shown not to fold or meet itself, as a
    /// tangent end's is.
    fn guarded(&self) -> bool;

    /// The face whose curvature the first (`first`) or last section's
    /// condition holds across that section, placed; `None` where the end
    /// holds no curvature.
    fn curving(&self, first: bool) -> Option<Curving>;

    /// Refuse by name the patch on the sections' edge `e` where it runs
    /// backwards along the sections against `free`, the same patch built
    /// without the conditions.
    ///
    /// # Errors
    ///
    /// As the check refuses.
    fn runs_forward(
        &self,
        e: usize,
        skin: &Patch,
        free: &Patch,
        tol: Tolerances,
    ) -> OgeomResult<()>;

    /// Refuse by name a skin, its patches per section edge, whose walls
    /// meet or cannot be shown apart.
    ///
    /// # Errors
    ///
    /// As the check refuses.
    fn clear(
        &self,
        surfaces: &[Vec<BSplineSurface>],
        closed: bool,
        tol: Tolerances,
    ) -> OgeomResult<()>;
}

/// The guided loft through `sections` following `guides`; see
/// [`make_loft_surface`](super::make_loft_surface).
pub(super) fn guided_loft(
    model: &mut Model,
    sections: &[Shape],
    closed: bool,
    guides: &[Shape],
    ruled: bool,
    tol: Tolerances,
) -> OgeomResult<Built> {
    guided_loft_with_ends(model, sections, closed, guides, ruled, None, tol)
}

/// [`guided_loft`] holding `ends` at its first and last sections.
pub(super) fn guided_loft_with_ends(
    model: &mut Model,
    sections: &[Shape],
    closed: bool,
    guides: &[Shape],
    ruled: bool,
    ends: Option<&mut dyn EndConditions>,
    tol: Tolerances,
) -> OgeomResult<Built> {
    if ruled {
        ogeom_bail!(
            Construction,
            "a ruled loft surface is straight between its sections and follows no guide curves"
        );
    }
    if closed {
        ogeom_bail!(
            Construction,
            "a closed loft surface does not follow guide curves"
        );
    }
    if sections.len() < 2 {
        ogeom_bail!(
            Construction,
            "a loft surface needs at least 2 sections, given {}",
            sections.len()
        );
    }
    let mut read: Vec<Section> = Vec::with_capacity(sections.len());
    for shape in sections {
        read.push(read_section(model, shape, "loft section", tol)?);
    }
    let closed_u = read[0].closed;
    for (k, s) in read.iter().enumerate() {
        if s.closed != closed_u {
            ogeom_bail!(
                Construction,
                "loft sections are all closed or all open; section {k} is {} and section 0 \
                 is not",
                if s.closed { "closed" } else { "open" }
            );
        }
    }
    let mut rails: Vec<BSplineCurve> = Vec::with_capacity(guides.len());
    for shape in guides {
        rails.push(joined(
            &read_section(model, shape, "loft guide", tol)?,
            tol,
        )?);
    }
    let n = read.len();
    let (shape, faces, read) = if read.iter().all(|s| s.edges.len() == 1) {
        one_face(model, read, rails, ends, tol)?
    } else {
        walls(model, read, rails, ends, tol)?
    };
    let mut history = History::new();
    for input in sections.iter().chain(guides) {
        history.generate(input, shape.clone());
    }
    record_edges(&mut history, &read, &[(0, n - 1)], &faces);
    Ok(Built { shape, history })
}

/// The guided sheet through sections of one edge each: one Gordon face.
/// Returns the sheet, its faces and the sections as the faces were built
/// through them.
fn one_face(
    model: &mut Model,
    mut read: Vec<Section>,
    mut rails: Vec<BSplineCurve>,
    ends: Option<&mut dyn EndConditions>,
    tol: Tolerances,
) -> OgeomResult<(Shape, Vec<Shape>, Vec<Section>)> {
    let closed_u = read[0].closed;
    let near = tol.confusion() * 10.0;
    let (m, n) = (rails.len(), read.len());
    // The end conditions read the caller's own sections against their
    // faces, and their corners where the skin runs along them.
    let mut ends = ends;
    if let Some(ends) = ends.as_deref_mut() {
        ends.read(model, &read, tol)?;
    }

    // Closed sections are cut open where the first guide crosses them.
    if closed_u {
        for s in &mut read {
            let (u, _, off) = crossing(&s.edges[0].curve, &rails[0], tol)?;
            if off <= near && u > ONE_PARAMETER && u < 1.0 - ONE_PARAMETER {
                s.edges[0].curve = standard(&s.edges[0].curve.reseamed_at(u, tol)?)?;
                s.edges[0].edge = None;
            }
        }
    }
    let ends: Option<&dyn EndConditions> = match ends {
        Some(ends) => {
            ends.corners(model, &read, tol)?;
            Some(ends)
        }
        None => None,
    };

    // Where each guide crosses each section: `(u, t)`, the section's
    // parameter and the guide's.
    let mut cross = vec![vec![(0.0, 0.0); n]; m];
    for (j, rail) in rails.iter().enumerate() {
        for (k, s) in read.iter().enumerate() {
            let (u, t, off) = crossing(&s.edges[0].curve, rail, tol)?;
            if off > near {
                ogeom_bail!(
                    Construction,
                    "guide {j} misses section {k} by {off:.3e}; a guide must cross every \
                     section within {near:.1e}"
                );
            }
            let u = if closed_u && u >= 1.0 - ONE_PARAMETER {
                0.0
            } else {
                at_ends(u)
            };
            cross[j][k] = (u, at_ends(t));
        }
    }
    for j in 0..m {
        along_sections(j, &mut rails[j], &mut cross[j])?;
        let at_start = cross[j].iter().filter(|c| c.0 == 0.0).count();
        let at_end = cross[j].iter().filter(|c| c.0 == 1.0).count();
        if (at_start != 0 && at_start != n) || (at_end != 0 && at_end != n) {
            ogeom_bail!(
                Construction,
                "guide {j} crosses some sections at an end and others inside them"
            );
        }
    }
    let names: Vec<usize> = (0..m).collect();
    let order = ordered(&names, &cross)?;
    let v_at = common_v(&cross);
    let crossed: Vec<Crossed> = order
        .iter()
        .map(|&j| {
            Ok(Crossed {
                u: cross[j].iter().map(|c| c.0).collect(),
                rail: paced_guide(&rails[j], &cross[j], &v_at, tol)?,
                name: j,
            })
        })
        .collect::<OgeomResult<_>>()?;
    let mut edges: Vec<SectionEdge> = read.iter().map(|s| s.edges[0].clone()).collect();
    let free = match ends {
        Some(ends) if ends.guarded() => Some(gordon(
            model,
            &mut edges.clone(),
            &crossed,
            &v_at,
            closed_u,
            None,
            tol,
        )?),
        _ => None,
    };
    let patch = gordon(
        model,
        &mut edges,
        &crossed,
        &v_at,
        closed_u,
        ends.map(|ends| (ends, 0)),
        tol,
    )?;
    if let (Some(ends), Some(free)) = (ends, &free) {
        ends.runs_forward(0, &patch, free, tol)?;
        ends.clear(&[vec![patch.surface.clone()]], closed_u, tol)?;
    }
    let surface = patch.surface;
    for (s, e) in read.iter_mut().zip(edges) {
        s.edges[0] = e;
    }
    let (shape, faces) = sheet(
        model,
        &read,
        &[vec![surface]],
        &[(0, n - 1)],
        false,
        false,
        tol,
    )?;
    Ok((shape, faces, read))
}

/// Where a guide crosses a section of several edges.
#[derive(Clone, Copy, PartialEq)]
enum Place {
    /// Through the corner where edge `.0` starts (on an open section, the
    /// section's end when it is the edge count).
    Corner(usize),
    /// Inside edge `.0`, at its parameter `.1`.
    Inside(usize, f64),
}

/// The guided sheet through sections of several edges: one Gordon face
/// per edge, each following the guides through its two corners and those
/// that cross it inside. A guide runs through every corner where two
/// edges meet, so each face's sides along the guides are those guides,
/// shared with its neighbours.
/// Returns the sheet, its faces and the sections as the faces were built
/// through them.
#[allow(clippy::too_many_lines, reason = "one construction, spelled out")]
fn walls(
    model: &mut Model,
    mut read: Vec<Section>,
    mut rails: Vec<BSplineCurve>,
    ends: Option<&mut dyn EndConditions>,
    tol: Tolerances,
) -> OgeomResult<(Shape, Vec<Shape>, Vec<Section>)> {
    let closed_u = read[0].closed;
    let count = read[0].edges.len();
    if let Some(k) = read.iter().position(|s| s.edges.len() != count) {
        ogeom_bail!(
            Construction,
            "a guided loft surface takes sections of one edge count; section {k} has {} and \
             section 0 has {count}",
            read[k].edges.len()
        );
    }
    let ends: Option<&dyn EndConditions> = match ends {
        Some(ends) => {
            ends.read(model, &read, tol)?;
            ends.corners(model, &read, tol)?;
            Some(ends)
        }
        None => None,
    };
    let near = tol.confusion() * 10.0;
    let (m, n) = (rails.len(), read.len());
    let corner = |e: usize| if closed_u { e % count } else { e };

    // Where each guide crosses each section: the edge it crosses, or the
    // corner it runs through, and the guide's parameter.
    let mut places = vec![vec![Place::Corner(0); n]; m];
    let mut cross = vec![vec![(0.0, 0.0); n]; m];
    for (j, rail) in rails.iter().enumerate() {
        for (k, s) in read.iter().enumerate() {
            let mut best = (0, 0.0, 0.0, f64::INFINITY);
            for (e, edge) in s.edges.iter().enumerate() {
                let (u, t, off) = crossing(&edge.curve, rail, tol)?;
                if off < best.3 {
                    best = (e, u, t, off);
                }
            }
            let (e, u, t, off) = best;
            if off > near {
                ogeom_bail!(
                    Construction,
                    "guide {j} misses section {k} by {off:.3e}; a guide must cross every \
                     section within {near:.1e}"
                );
            }
            let u = at_ends(u);
            places[j][k] = if u == 0.0 {
                Place::Corner(e)
            } else if u == 1.0 {
                Place::Corner(corner(e + 1))
            } else {
                Place::Inside(e, u)
            };
            cross[j][k] = (u, at_ends(t));
        }
    }
    let mut through: Vec<Option<usize>> = vec![None; if closed_u { count } else { count + 1 }];
    for j in 0..m {
        along_sections(j, &mut rails[j], &mut cross[j])?;
        let first = places[j][0];
        for (k, &place) in places[j].iter().enumerate().skip(1) {
            let same = match (first, place) {
                (Place::Corner(a), Place::Corner(b)) => a == b,
                (Place::Inside(a, _), Place::Inside(b, _)) => a == b,
                _ => false,
            };
            if !same {
                ogeom_bail!(
                    Construction,
                    "guide {j} crosses section {k} at another corner or edge than section 0"
                );
            }
        }
        if let Place::Corner(c) = first {
            if let Some(other) = through[c] {
                ogeom_bail!(
                    Construction,
                    "guides {other} and {j} both run through corner {c} of the sections"
                );
            }
            through[c] = Some(j);
        }
    }
    let inner = if closed_u { 0..count } else { 1..count };
    for c in inner {
        if through[c].is_none() {
            ogeom_bail!(
                Construction,
                "a guided loft through sections of {count} edges needs a guide through every \
                 corner where two edges meet; corner {c} has none"
            );
        }
    }

    let v_at = common_v(&cross);
    let paced: Vec<BSplineCurve> = rails
        .iter()
        .zip(&cross)
        .map(|(rail, c)| paced_guide(rail, c, &v_at, tol))
        .collect::<OgeomResult<_>>()?;
    let mut surfaces = Vec::with_capacity(count);
    for e in 0..count {
        // The guides this edge's face follows, with where they cross it.
        let mut names = Vec::new();
        let mut on_edge = Vec::new();
        for (j, place) in places.iter().enumerate() {
            let u: Vec<f64> = match place[0] {
                Place::Corner(c) if c == e => vec![0.0; n],
                Place::Corner(c) if c == corner(e + 1) => vec![1.0; n],
                Place::Inside(f, _) if f == e => place
                    .iter()
                    .map(|p| match p {
                        Place::Inside(_, u) => *u,
                        Place::Corner(_) => 0.0,
                    })
                    .collect(),
                _ => continue,
            };
            names.push(j);
            on_edge.push(u.into_iter().map(|u| (u, 0.0)).collect::<Vec<_>>());
        }
        let order = ordered(&names, &on_edge)?;
        let crossed: Vec<Crossed> = order
            .iter()
            .map(|&i| Crossed {
                u: on_edge[i].iter().map(|c| c.0).collect(),
                rail: paced[names[i]].clone(),
                name: names[i],
            })
            .collect();
        let mut edges: Vec<SectionEdge> = read.iter().map(|s| s.edges[e].clone()).collect();
        let free = match ends {
            Some(ends) if ends.guarded() => Some(gordon(
                model,
                &mut edges.clone(),
                &crossed,
                &v_at,
                false,
                None,
                tol,
            )?),
            _ => None,
        };
        let patch = gordon(
            model,
            &mut edges,
            &crossed,
            &v_at,
            false,
            ends.map(|ends| (ends, e)),
            tol,
        )?;
        if let (Some(ends), Some(free)) = (ends, &free) {
            ends.runs_forward(e, &patch, free, tol)?;
        }
        let surface = patch.surface;
        for (s, edge) in read.iter_mut().zip(edges) {
            s.edges[e] = edge;
        }
        surfaces.push(vec![surface]);
    }
    if let Some(ends) = ends
        && ends.guarded()
    {
        ends.clear(&surfaces, closed_u, tol)?;
    }
    let (shape, faces) = sheet(model, &read, &surfaces, &[(0, n - 1)], false, false, tol)?;
    Ok((shape, faces, read))
}

/// A guide turned to run from the first section to the last, refused
/// unless it then crosses the sections in their order. `cross` holds its
/// crossings, `(section parameter, guide parameter)` per section.
fn along_sections(j: usize, rail: &mut BSplineCurve, cross: &mut [(f64, f64)]) -> OgeomResult<()> {
    let n = cross.len();
    if cross[n - 1].1 < cross[0].1 {
        *rail = reversed(rail)?;
        for c in cross.iter_mut() {
            c.1 = 1.0 - c.1;
        }
    }
    if cross.windows(2).any(|w| w[1].1 <= w[0].1 + ONE_PARAMETER) {
        ogeom_bail!(
            Construction,
            "guide {j} does not cross the sections in their order"
        );
    }
    Ok(())
}

/// The guides, by index into `cross`, in their order along section 0,
/// refused unless every section has them in that order, apart. `names`
/// are the caller's indices of the guides.
fn ordered(names: &[usize], cross: &[Vec<(f64, f64)>]) -> OgeomResult<Vec<usize>> {
    let mut order: Vec<usize> = (0..cross.len()).collect();
    order.sort_by(|&a, &b| cross[a][0].0.total_cmp(&cross[b][0].0));
    for w in order.windows(2) {
        let (before, after) = (&cross[w[0]], &cross[w[1]]);
        if let Some(k) = (0..before.len()).find(|&k| after[k].0 <= before[k].0 + ONE_PARAMETER) {
            ogeom_bail!(
                Construction,
                "guides {} and {} cross section {k} in another order than section 0, or at one \
                 point",
                names[w[0]],
                names[w[1]]
            );
        }
    }
    Ok(order)
}

/// Each section's common parameter across the sections: its mean along
/// the guides, each guide's run between the first section and the last
/// taken as the unit.
fn common_v(cross: &[Vec<(f64, f64)>]) -> Vec<f64> {
    let n = cross[0].len();
    #[allow(clippy::cast_precision_loss)]
    let guides_count = cross.len() as f64;
    let mut v_at: Vec<f64> = (0..n)
        .map(|k| {
            cross
                .iter()
                .map(|c| (c[k].1 - c[0].1) / (c[n - 1].1 - c[0].1))
                .sum::<f64>()
                / guides_count
        })
        .collect();
    v_at[0] = 0.0;
    v_at[n - 1] = 1.0;
    v_at
}

/// A guide paced so it crosses section `k` at `v_at[k]`, trimmed to the
/// run between the first section and the last.
fn paced_guide(
    rail: &BSplineCurve,
    cross: &[(f64, f64)],
    v_at: &[f64],
    tol: Tolerances,
) -> OgeomResult<BSplineCurve> {
    let pairs: Vec<(f64, f64)> = cross.iter().zip(v_at).map(|(c, v)| (c.1, *v)).collect();
    repaced(rail, &pairs, tol)
}

/// A guide as a Gordon patch reads it: the section parameter where it
/// crosses each section, its curve paced to cross section `k` at the
/// common `v_at[k]`, and its index among the caller's guides.
struct Crossed {
    u: Vec<f64>,
    rail: BSplineCurve,
    name: usize,
}

/// The Gordon patch through `edges`, one per section, following `guides`
/// in their order along the edges, the sections at `v_at` across. Each
/// edge is paced in place so every guide crosses it at one common
/// parameter. With `closed_u` the edges close on themselves and the first
/// guide stands at both ends. `ends`, with the edges' index in their
/// sections, are the conditions held at the first and last edges. The
/// patch is proved within ten confusions of every edge and every guide.
#[allow(clippy::too_many_lines, reason = "one construction, spelled out")]
fn gordon(
    model: &Model,
    edges: &mut [SectionEdge],
    guides: &[Crossed],
    v_at: &[f64],
    closed_u: bool,
    ends: Option<(&dyn EndConditions, usize)>,
    tol: Tolerances,
) -> OgeomResult<Patch> {
    let n = edges.len();
    // The common parameters along the sections: each guide's mean.
    #[allow(clippy::cast_precision_loss)]
    let sections_count = n as f64;
    let mut u_at: Vec<f64> = guides
        .iter()
        .map(|g| {
            let c0 = g.u[0];
            if c0 == 0.0 || c0 == 1.0 {
                c0
            } else {
                g.u.iter().sum::<f64>() / sections_count
            }
        })
        .collect();

    // Sections paced so guide `i` crosses each at `u_at[i]`.
    for (k, edge) in edges.iter_mut().enumerate() {
        let mut pairs = vec![(0.0, 0.0)];
        for (g, &at) in guides.iter().zip(&u_at) {
            let u = g.u[k];
            if u > 0.0 && u < 1.0 {
                pairs.push((u, at));
            }
        }
        pairs.push((1.0, 1.0));
        if pairs.iter().any(|(a, b)| (a - b).abs() > KNOT_SAME) {
            edge.curve = repaced(&edge.curve, &pairs, tol)?;
            edge.paced = false;
        }
    }
    // Each end's slope, column by column along its paced edge.
    let mut slopes: [Option<Vec<Vector>>; 2] = [None, None];
    if let Some((conditions, e)) = ends {
        for (slot, first) in slopes.iter_mut().zip([true, false]) {
            let k = if first { 0 } else { n - 1 };
            if let Some((curve, vectors)) =
                conditions.columns(model, first, e, &edges[k].curve, tol)?
            {
                edges[k].curve = curve;
                *slot = Some(vectors);
            }
        }
    }
    // The face whose curvature each conditioned end holds, where it holds
    // one.
    let mut curvings: [Option<Curving>; 2] = [None, None];
    if let Some((conditions, _)) = ends {
        for ((slot, slope), first) in curvings.iter_mut().zip(&slopes).zip([true, false]) {
            if slope.is_some() {
                *slot = conditions.curving(first);
            }
        }
    }
    let mut paced_rails: Vec<BSplineCurve> = guides.iter().map(|g| g.rail.clone()).collect();
    let mut names: Vec<usize> = guides.iter().map(|g| g.name).collect();
    // Through closed sections the seam's guide stands at both ends.
    if closed_u {
        u_at.push(1.0);
        paced_rails.push(paced_rails[0].clone());
        names.push(names[0]);
    }

    let (u_knots, u_cardinals) = cardinals(&u_at, tol)?;
    let (v_knots, v_cardinals, v_slopes, v_seconds) = cardinals_with_ends(
        v_at,
        slopes[0].is_some(),
        slopes[1].is_some(),
        [curvings[0].is_some(), curvings[1].is_some()],
        tol,
    )?;
    let curves: Vec<Homogeneous> = edges
        .iter()
        .map(|e| (e.curve.knots().clone(), e.curve.control_points().to_vec()))
        .collect();

    // Each guide weighted as the sections are where it crosses them, and
    // its homogeneous points at the crossings.
    let mut weighted: Vec<Homogeneous> = Vec::with_capacity(paced_rails.len());
    let mut corners: Vec<Vec<Weighted<Point>>> = Vec::with_capacity(paced_rails.len());
    for (rail, &u) in paced_rails.iter().zip(&u_at) {
        let own: Homogeneous = (rail.knots().clone(), rail.control_points().to_vec());
        let mut ratios = Vec::with_capacity(n);
        let mut at = Vec::with_capacity(n);
        for (curve, &v) in curves.iter().zip(v_at) {
            let on_section = bspline::evaluate(&curve.0, &curve.1, u, tol)?;
            let on_guide = bspline::evaluate(&own.0, &own.1, v, tol)?;
            let ratio = on_section.weight / on_guide.weight;
            ratios.push(ratio);
            at.push(on_guide.scale(ratio));
        }
        let first = ratios[0];
        let guide = if ratios
            .iter()
            .all(|r| (r - first).abs() <= 1e-12 * first.abs())
        {
            (own.0, own.1.iter().map(|p| p.scale(first)).collect())
        } else {
            let width = v_cardinals[0].len();
            let scale: Vec<f64> = (0..width)
                .map(|l| v_cardinals.iter().zip(&ratios).map(|(c, r)| c[l] * r).sum())
                .collect();
            product(&(v_knots.clone(), scale), &own, tol)?
        };
        weighted.push(guide);
        corners.push(at);
    }

    // Each guide's own homogeneous slope at each conditioned end, and the
    // condition's slope along that end's edge, homogeneous.
    let names_at: Vec<(usize, f64)> = names.iter().copied().zip(u_at.iter().copied()).collect();
    let mut guide_slopes: Vec<[Weighted<Point>; 2]> =
        vec![[Weighted::<Point>::zero(); 2]; weighted.len()];
    let mut end_slopes: [Option<Homogeneous>; 2] = [None, None];
    let mut reaches: [Option<Vec<f64>>; 2] = [None, None];
    for (i, first) in [(0usize, true), (1, false)] {
        let Some(vectors) = &slopes[i] else {
            continue;
        };
        for (slope, guide) in guide_slopes.iter_mut().zip(&weighted) {
            slope[i] = end_derivative(guide, first);
        }
        let k = if first { 0 } else { n - 1 };
        let (slope, reach) = end_slope(
            conditions_lean(ends, first, tol),
            &curves[k],
            vectors,
            &names_at,
            &corners.iter().map(|c| c[k]).collect::<Vec<_>>(),
            &guide_slopes.iter().map(|g| g[i]).collect::<Vec<_>>(),
            (&u_knots, &u_cardinals),
            first,
            tol,
        )?;
        end_slopes[i] = Some(slope);
        reaches[i] = Some(reach);
    }

    // Each guide's own homogeneous second derivative at each curvature
    // end, and the row that end's second derivative carries along its
    // edge: the guides' own with their parts along the face's normal taken
    // out, blended between them.
    let mut guide_seconds: Vec<[Weighted<Point>; 2]> =
        vec![[Weighted::<Point>::zero(); 2]; weighted.len()];
    let mut end_seconds: [Option<Homogeneous>; 2] = [None, None];
    let mut bows: [Option<Vec<f64>>; 2] = [None, None];
    for (i, first) in [(0usize, true), (1, false)] {
        let (Some(curving), Some(carrier)) = (curvings[i], &v_seconds[i]) else {
            continue;
        };
        let k = if first { 0 } else { n - 1 };
        let (row, bow) = end_bend(
            curving,
            &curves[k],
            &weighted,
            &names_at,
            (&u_knots, &u_cardinals),
            carrier,
            &mut guide_seconds,
            (i, first),
            tol,
        )?;
        end_seconds[i] = Some(row);
        bows[i] = Some(bow);
    }

    // Everything in one space along the sections and one across them.
    let along: Vec<&KnotVector> = curves
        .iter()
        .map(|c| &c.0)
        .chain(end_slopes.iter().flatten().map(|t| &t.0))
        .chain(end_seconds.iter().flatten().map(|r| &r.0))
        .chain(core::iter::once(&u_knots))
        .collect();
    let (u_degree, u_inner) = common_space(&along);
    let across: Vec<&KnotVector> = weighted
        .iter()
        .map(|g| &g.0)
        .chain(core::iter::once(&v_knots))
        .collect();
    let (v_degree, v_inner) = common_space(&across);
    let mut c = Vec::with_capacity(n);
    for curve in &curves {
        c.push(into_space(curve, u_degree, &u_inner, tol)?);
    }
    let mut t: [Option<Vec<Weighted<Point>>>; 2] = [None, None];
    for (slot, slope) in t.iter_mut().zip(&end_slopes) {
        if let Some(slope) = slope {
            *slot = Some(into_space(slope, u_degree, &u_inner, tol)?.1);
        }
    }
    let mut r: [Option<Vec<Weighted<Point>>>; 2] = [None, None];
    for (slot, row) in r.iter_mut().zip(&end_seconds) {
        if let Some(row) = row {
            *slot = Some(into_space(row, u_degree, &u_inner, tol)?.1);
        }
    }
    let mut hv: [Option<Vec<f64>>; 2] = [None, None];
    for (slot, f) in hv.iter_mut().zip(&v_slopes) {
        if let Some(f) = f {
            *slot = Some(into_space(&(v_knots.clone(), f.clone()), v_degree, &v_inner, tol)?.1);
        }
    }
    let mut kv: [Option<Vec<f64>>; 2] = [None, None];
    for (slot, f) in kv.iter_mut().zip(&v_seconds) {
        if let Some(f) = f {
            *slot = Some(into_space(&(v_knots.clone(), f.clone()), v_degree, &v_inner, tol)?.1);
        }
    }
    let mut mu = Vec::with_capacity(u_cardinals.len());
    for f in &u_cardinals {
        mu.push(into_space(&(u_knots.clone(), f.clone()), u_degree, &u_inner, tol)?.1);
    }
    let mut lv = Vec::with_capacity(n);
    for f in &v_cardinals {
        lv.push(into_space(&(v_knots.clone(), f.clone()), v_degree, &v_inner, tol)?.1);
    }
    let mut g = Vec::with_capacity(weighted.len());
    for guide in &weighted {
        g.push(into_space(guide, v_degree, &v_inner, tol)?.1);
    }
    // How far each guide's lean off its conditions moves the skin from
    // it: on the guide's column the skin is the guide plus, per
    // conditioned end, the reach off the condition times that end's
    // slope-carrying function `h`, within its largest coefficient, over
    // the column's weight, at least its smallest.
    let leans: Vec<f64> = g
        .iter()
        .enumerate()
        .map(|(j, guide)| {
            let low = guide.iter().fold(f64::INFINITY, |m, p| m.min(p.weight));
            let reach: f64 = reaches
                .iter()
                .zip(&hv)
                .chain(bows.iter().zip(&kv))
                .filter_map(|(r, h)| {
                    let h = h.as_ref()?.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
                    Some(r.as_ref()?[j] * h)
                })
                .sum();
            if reach == 0.0 {
                0.0
            } else if low > 0.0 {
                reach / low
            } else {
                f64::INFINITY
            }
        })
        .collect();
    let (net_u, net_v) = (c[0].1.len(), lv[0].len());
    // Each guide's departure from the skin's interpolation of its corners
    // and of its own slopes and second derivatives at the conditioned ends.
    let departures: Vec<Vec<Weighted<Point>>> = g
        .iter()
        .zip(&corners)
        .zip(&guide_slopes)
        .zip(&guide_seconds)
        .map(|(((guide, at), own), bend)| {
            (0..net_v)
                .map(|l| {
                    let across = at
                        .iter()
                        .zip(&lv)
                        .fold(Weighted::<Point>::zero(), |acc, (p, f)| {
                            acc.add(p.scale(f[l]))
                        });
                    let across = own
                        .iter()
                        .zip(&hv)
                        .chain(bend.iter().zip(&kv))
                        .filter_map(|(d, f)| f.as_ref().map(|f| d.scale(f[l])))
                        .fold(across, Weighted::add);
                    guide[l].sub(across)
                })
                .collect()
        })
        .collect();
    let rows: Vec<Vec<Weighted<Point>>> = (0..net_v)
        .map(|l| {
            (0..net_u)
                .map(|i| {
                    let skin = c
                        .iter()
                        .zip(&lv)
                        .fold(Weighted::<Point>::zero(), |acc, (s, f)| {
                            acc.add(s.1[i].scale(f[l]))
                        });
                    let skin = t
                        .iter()
                        .zip(&hv)
                        .chain(r.iter().zip(&kv))
                        .filter_map(|(t, f)| Some(t.as_ref()?[i].scale(f.as_ref()?[l])))
                        .fold(skin, Weighted::add);
                    departures
                        .iter()
                        .zip(&mu)
                        .fold(skin, |acc, (d, f)| acc.add(d[l].scale(f[i])))
                })
                .collect()
        })
        .collect();
    let v_space = KnotVector::new(space_knots(v_degree, &v_inner), v_degree)?;
    let surface = surface_of(&c[0].0, v_space.clone(), &rows, tol)?;

    // Every section on its row and every guide on its column, proved
    // within ten confusions.
    let target = tol.confusion() * 10.0;
    let net = follow::exact(&rows);
    for (k, (e, &v)) in edges.iter().zip(v_at).enumerate() {
        let row = follow::row_at(&v_space, net.clone(), v);
        let edge = follow::points(e.curve.control_points());
        let what = format!("section {k}");
        match follow::within((&c[0].0, row), (e.curve.knots(), edge), target, &what)? {
            Verdict::Within => {}
            Verdict::Apart(f, d) => ogeom_bail!(
                NotDone,
                "the guided skin strays at least {} from section {k} at {:?}, farther than \
                 {target:.1e}",
                down(d),
                e.curve.point_at(f, tol)?
            ),
            Verdict::Unproven(f) => ogeom_bail!(
                NotDone,
                "the guided skin cannot be shown to follow section {k} within {target:.1e} \
                 near {:?}",
                e.curve.point_at(f, tol)?
            ),
        }
    }
    let columns = transposed(&net);
    for (((rail, &u), &j), &lean) in paced_rails.iter().zip(&u_at).zip(&names).zip(&leans) {
        let leaning = if lean == 0.0 {
            String::new()
        } else if lean.is_finite() {
            format!(
                "; its lean off the end conditions accounts for up to {}",
                up(lean)
            )
        } else {
            "; its lean off the end conditions has no closed form, the guide's weights not \
             all positive"
                .to_owned()
        };
        let column = follow::row_at(&c[0].0, columns.clone(), u);
        let guide = follow::points(rail.control_points());
        let what = format!("guide {j}");
        match follow::within((&v_space, column), (rail.knots(), guide), target, &what)? {
            Verdict::Within => {}
            Verdict::Apart(f, d) => ogeom_bail!(
                NotDone,
                "the guided skin strays at least {} from guide {j} at {:?}, farther than \
                 {target:.1e}{leaning}",
                down(d),
                rail.point_at(f, tol)?
            ),
            Verdict::Unproven(f) => ogeom_bail!(
                NotDone,
                "the guided skin cannot be shown to follow guide {j} within {target:.1e} \
                 near {:?}{leaning}",
                rail.point_at(f, tol)?
            ),
        }
    }
    Ok(Patch {
        surface,
        u: c[0].0.clone(),
        v: v_space,
        net: rows,
    })
}

/// `x` to two significant figures, rounded up: an upper bound as printed.
fn up(x: f64) -> String {
    rounded(x, f64::ceil)
}

/// `x` to two significant figures, rounded down: a lower bound as printed.
fn down(x: f64) -> String {
    rounded(x, f64::floor)
}

/// `x`, positive, to two significant figures by `round` on the second,
/// past the rounding of the scaling itself, in exponent form.
fn rounded(x: f64, round: fn(f64) -> f64) -> String {
    let step = 10_f64.powf(x.log10().floor() - 1.0);
    let nudge = if round(0.5) > 0.5 {
        1.0 + 1e-12
    } else {
        1.0 - 1e-12
    };
    format!("{:.1e}", round(x / step * nudge) * step)
}

/// How far a guide may leave off the condition at the given end, the
/// angular tolerance where no conditions are given.
fn conditions_lean(ends: Option<(&dyn EndConditions, usize)>, first: bool, tol: Tolerances) -> f64 {
    ends.map_or(tol.angular(), |(ends, _)| ends.lean(first, tol))
}

/// A clamped homogeneous spline's derivative at its first (`first`) or
/// last end: its degree over the end span's length times its end leg.
fn end_derivative(spline: &Homogeneous, first: bool) -> Weighted<Point> {
    let (knots, control) = spline;
    let p = knots.degree();
    let k = knots.knots();
    let m = control.len();
    #[allow(clippy::cast_precision_loss)]
    let degree = p as f64;
    if first {
        control[1].sub(control[0]).scale(degree / (k[p + 1] - k[0]))
    } else {
        control[m - 1]
            .sub(control[m - 2])
            .scale(degree / (k[m + p] - k[m - 1]))
    }
}

/// The row a curvature end on the face `curving` sets along `edge`, its
/// section's edge, homogeneous: the skin's second derivative across the
/// section at every point of it. Each guide's own second derivative at its
/// crossing (`crossings`, each guide's name and parameter along the edge)
/// is written to `own[j][slot]`, and the row is the guides' own with their
/// parts along the face's normal taken out, blended between them by
/// `along`, the functions that interpolate across the guides. With it,
/// each guide's bow: the size of the part taken out, which on the guide's
/// column moves the skin off the guide by it times `carrier`, the function
/// that carries the row, over the column's weight.
///
/// On a plane the part taken out is the plane's equation `n . A - c w`
/// read on the guide's second derivative (`n` the unit normal, `c` the
/// plane's offset), taken off along `n`; the equation, linear in
/// homogeneous points, reads naught on every blend of what is left.
///
/// On a cylinder or a cone met along a circle about its axis the face's
/// tangent plane turns along the section, so the row is built from fields
/// linear in the edge's homogeneous points `(A, W)`: `e1 = a x (A - W o)`
/// along the circle (`a` the axis's unit direction, `o` a point on it),
/// and `e2` across it, `a` on a cylinder and `A - W k` on a cone (`k` its
/// apex), both with no weight. The row is `alpha (A, W) + s e1 + tau e2`,
/// `alpha`, `s` and `tau` scalar splines blended between the guides. At a
/// point `x = A / W` of the section `A'' - x W''` is then `s e1 + tau e2`,
/// in the face's tangent plane, and with the slope across in it already,
/// the skin's second derivative across, `(A'' - 2 x' W' - x W'') / W`, has
/// no part along the face's normal: the skin's normal curvature across is
/// the face's, naught, at every point of the section, between the guides
/// as on them. At guide `j`, its homogeneous second derivative `(q, m)` and
/// the edge's point there `(A, W)`, `alpha = m / W` matches the weight's,
/// and `s`, `tau` are `r = q - alpha A` read along `e1` and `e2`, which
/// are square to each other; the part taken out is the rest of `r`, along
/// the normal.
///
/// Refused by name where the part taken out would move the skin off the
/// guide by more than a confusion. With `n` the face's unit normal at the
/// crossing, the guide's height `h = n . (x - x0)` off the face's tangent
/// plane there, and `w` its weight, the part is `(w h)'' = w h'' + 2 w' h'`
/// (and on a plane the guide's distance off it times `m`, on a cylinder or
/// cone the distance between the guide's crossing and the edge times
/// `alpha`, both within rounding of naught): the guide's own second
/// derivative off the tangent plane (as a point's, not homogeneous) times
/// its weight, and its slope's lean off it, which [`end_slope`] lets
/// through, times twice the weight's rate. It moves the skin by at most its
/// size times `carrier`'s largest coefficient over the guide's least
/// weight. The check is scaled to the confusion, the distance below which
/// the kernel takes two points as one, so it is free of the guide's pace
/// across the sections; it reads the guide at its crossing only and proves
/// nothing of the guide past it, which [`follow`] reads on the finished
/// net.
#[allow(clippy::too_many_arguments, reason = "one end of one patch")]
#[allow(clippy::too_many_lines, reason = "one row, both kinds of face")]
fn end_bend(
    curving: Curving,
    edge: &Homogeneous,
    guides: &[Homogeneous],
    crossings: &[(usize, f64)],
    along: (&KnotVector, &[Vec<f64>]),
    carrier: &[f64],
    own: &mut [[Weighted<Point>; 2]],
    (slot, first): (usize, bool),
    tol: Tolerances,
) -> OgeomResult<(Homogeneous, Vec<f64>)> {
    let which = if first { "first" } else { "last" };
    let largest = carrier.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
    let vector = |v: Vector| Weighted {
        scaled: Point::ORIGIN + v,
        weight: 0.0,
    };
    // The face's tangent plane along the edge: a plane's own, or on a
    // cylinder or a cone the fields along the circle and across it.
    let fields: Result<Plane, (Homogeneous, Homogeneous, bool)> = match curving {
        Curving::Flat(plane) => Ok(plane),
        Curving::Axial { axis, apex } => {
            let a = axis.direction.vector();
            let o = axis.location - Point::ORIGIN;
            let round: Vec<Weighted<Point>> = edge
                .1
                .iter()
                .map(|p| vector(a.cross((p.scaled - Point::ORIGIN) - o * p.weight)))
                .collect();
            let out: Vec<Weighted<Point>> = edge
                .1
                .iter()
                .map(|p| {
                    vector(apex.map_or(a, |k| {
                        (p.scaled - Point::ORIGIN) - (k - Point::ORIGIN) * p.weight
                    }))
                })
                .collect();
            Err((
                (edge.0.clone(), round),
                (edge.0.clone(), out),
                apex.is_some(),
            ))
        }
    };
    let mut kept = Vec::with_capacity(guides.len());
    let mut shares: [Vec<f64>; 3] = [Vec::new(), Vec::new(), Vec::new()];
    let mut bows = Vec::with_capacity(guides.len());
    for ((guide, &(name, u)), own) in guides.iter().zip(crossings).zip(own.iter_mut()) {
        let control = &guide.1;
        let point = if first {
            control[0]
        } else {
            control[control.len() - 1]
        };
        let slope = end_derivative(guide, first);
        let second = end_second(guide, first);
        own[slot] = second;
        let q = second.scaled - Point::ORIGIN;
        // The face's unit normal at the crossing and the part of the
        // guide's second derivative taken out along it.
        let (n, taken) = match &fields {
            Ok(plane) => {
                let n = plane.normal().vector();
                let c = n.dot(plane.origin() - Point::ORIGIN);
                let part = n.dot(q) - c * second.weight;
                kept.push(Weighted {
                    scaled: second.scaled - n * part,
                    weight: second.weight,
                });
                (n, n * part)
            }
            Err((round, out, cone)) => {
                let on = bspline::evaluate(&edge.0, &edge.1, u, tol)?;
                let e1 = bspline::evaluate(&round.0, &round.1, u, tol)?.scaled - Point::ORIGIN;
                let e2 = bspline::evaluate(&out.0, &out.1, u, tol)?.scaled - Point::ORIGIN;
                // `e1` is `W` times the point's distance from the axis
                // long, and on a cone `e2` is `W` times its distance from
                // the apex; the two are square to each other, so where
                // both distances are a confusion or more their cross
                // product is the product of their lengths, to rounding,
                // and gives the face's normal. Nearer, the kernel cannot
                // tell the point from the axis or the apex, where the face
                // has no tangent plane.
                let w = on.weight;
                let apart = |v: Vector| w > 0.0 && v.magnitude() / w >= tol.confusion();
                if !apart(e1) || (*cone && !apart(e2)) {
                    ogeom_bail!(
                        Construction,
                        "the {which} section meets its face's axis or apex where guide {name} \
                         crosses it, where the face has no tangent plane to hold the skin's \
                         curvature in"
                    );
                }
                let alpha = second.weight / on.weight;
                let r = q - (on.scaled - Point::ORIGIN) * alpha;
                let s = r.dot(e1) / e1.dot(e1);
                let tau = r.dot(e2) / e2.dot(e2);
                shares[0].push(alpha);
                shares[1].push(s);
                shares[2].push(tau);
                let normal = e1.cross(e2);
                (normal / normal.magnitude(), r - e1 * s - e2 * tau)
            }
        };
        // The guide as a point's curve: its place, slope and second
        // derivative out of the homogeneous ones.
        let w = point.weight;
        let x = (point.scaled - Point::ORIGIN) / w;
        let x1 = ((slope.scaled - Point::ORIGIN) - x * slope.weight) / w;
        let x2 = (q - x1 * (2.0 * slope.weight) - x * second.weight) / w;
        let lift = n.dot(x2);
        let lean = n.dot(x1);
        let part = taken.magnitude();
        let low = control.iter().fold(f64::INFINITY, |m, p| m.min(p.weight));
        let stray = if part == 0.0 {
            0.0
        } else if low > 0.0 {
            part * largest / low
        } else {
            f64::INFINITY
        };
        if stray > tol.confusion() {
            let held = if stray.is_finite() {
                up(stray)
            } else {
                "a distance with no closed form, the guide's weights not all positive".to_owned()
            };
            ogeom_bail!(
                Construction,
                "guide {name} does not leave the {which} section curving within the face's \
                 tangent plane: its second derivative there, {x2:?}, has {lift:.3e} along the \
                 face's normal and its slope {lean:.3e}, at weight {w:.3e} changing at \
                 {rate:.3e}, which would hold the skin up to {held} off the guide, more than a \
                 confusion; through guides a curvature end needs each guide to leave the \
                 section curving within the face's tangent plane",
                rate = slope.weight
            );
        }
        bows.push(part);
    }
    let Err((round, out, _)) = fields else {
        return Ok((blended(along, &kept), bows));
    };
    let [alpha, s, tau] = shares;
    let terms = [
        product(&blended(along, &alpha), edge, tol)?,
        product(&blended(along, &s), &round, tol)?,
        product(&blended(along, &tau), &out, tol)?,
    ];
    let spaces: Vec<&KnotVector> = terms.iter().map(|t| &t.0).collect();
    let (degree, inner) = common_space(&spaces);
    let (knots, mut row) = into_space(&terms[0], degree, &inner, tol)?;
    for term in &terms[1..] {
        let (_, control) = into_space(term, degree, &inner, tol)?;
        for (total, c) in row.iter_mut().zip(&control) {
            *total = total.add(*c);
        }
    }
    Ok(((knots, row), bows))
}

/// The spline that takes `values` at the guides' crossings, blended
/// between them by `along`, the functions that interpolate across them.
fn blended<P: Blend>((knots, functions): (&KnotVector, &[Vec<f64>]), values: &[P]) -> Spline<P> {
    let width = functions[0].len();
    (
        knots.clone(),
        (0..width)
            .map(|l| {
                functions
                    .iter()
                    .zip(values)
                    .fold(P::zero(), |acc, (f, v)| acc.add(v.scale(f[l])))
            })
            .collect(),
    )
}

/// The homogeneous slope a conditioned end sets along `curve`, its edge:
/// the condition's direction, `vectors` per column, at the speed each
/// guide leaves the edge with, blended between the guides by `along`
/// (the functions interpolating across them at their parameters
/// `crossings`), and with the weight's own slope the guides' blended the
/// same way. At each guide it is that guide's slope `own`, but for the
/// distance between the guide's crossing `at` and the edge; between them
/// it leans as the condition does. Refused by name where a guide leaves
/// backwards or more than `lean` radians off the condition, or where the
/// blended speed is not shown to stay above [`SPEED_FLOOR`] of its
/// largest. With the slope, each guide's reach off the condition: its
/// homogeneous slope's part across the condition's direction,
/// `W |s x d| / |d|`, at most `lean W |s|`, `W` the weight at the
/// crossing.
#[allow(clippy::too_many_arguments, reason = "one end of one patch")]
fn end_slope(
    lean: f64,
    curve: &Homogeneous,
    vectors: &[Vector],
    crossings: &[(usize, f64)],
    at: &[Weighted<Point>],
    own: &[Weighted<Point>],
    along: (&KnotVector, &[Vec<f64>]),
    first: bool,
    tol: Tolerances,
) -> OgeomResult<(Homogeneous, Vec<f64>)> {
    let which = if first { "first" } else { "last" };
    // The condition's slope, homogeneous with no weight: each column's
    // vector scaled by its weight, so blended and divided by the curve's
    // weight it is the slope itself.
    let direction: Homogeneous = (
        curve.0.clone(),
        curve
            .1
            .iter()
            .zip(vectors)
            .map(|(w, v)| Weighted {
                scaled: Point::ORIGIN + *v * w.weight,
                weight: 0.0,
            })
            .collect(),
    );
    let mut speeds = Vec::with_capacity(crossings.len());
    let mut weights = Vec::with_capacity(crossings.len());
    let mut reach = Vec::with_capacity(crossings.len());
    for ((&(name, u), point), slope) in crossings.iter().zip(at).zip(own) {
        let on = bspline::evaluate(&curve.0, &curve.1, u, tol)?;
        let d = (bspline::evaluate(&direction.0, &direction.1, u, tol)?.scaled - Point::ORIGIN)
            / on.weight;
        // The guide's own slope, out of its homogeneous form.
        let place = point.scaled - Point::ORIGIN;
        let s =
            ((slope.scaled - Point::ORIGIN) - place * (slope.weight / point.weight)) / point.weight;
        let (sd, dd) = (s.dot(d), d.dot(d));
        let off = s.cross(d).magnitude();
        if sd <= 0.0 {
            ogeom_bail!(
                Construction,
                "guide {name} leaves the {which} section backwards, along {s:?} against the end \
                 condition's {d:?} there; through guides each guide must leave a conditioned \
                 end along the condition"
            );
        }
        if off > lean * s.magnitude() * dd.sqrt() {
            ogeom_bail!(
                Construction,
                "guide {name} leaves the {which} section along {s:?}, not along the end \
                 condition's {d:?} there; through guides each guide must leave a conditioned \
                 end along the condition"
            );
        }
        speeds.push(sd / dd);
        weights.push(slope.weight / on.weight);
        reach.push(point.weight * off / dd.sqrt());
    }
    let speed = blended(along, &speeds);
    if !forward(&speed, tol)? {
        ogeom_bail!(
            Construction,
            "the skin's speed across the {which} section, blended between the speeds its \
             guides leave it with, cannot be shown to stay forward all along it, above \
             {SPEED_FLOOR:e} of its largest; guides leaving at speeds this far apart are refused"
        );
    }
    let leaning = product(&speed, &direction, tol)?;
    let weighing = product(&blended(along, &weights), curve, tol)?;
    let (degree, inner) = common_space(&[&leaning.0, &weighing.0]);
    let a = into_space(&leaning, degree, &inner, tol)?;
    let b = into_space(&weighing, degree, &inner, tol)?;
    Ok((
        (a.0, a.1.iter().zip(&b.1).map(|(x, y)| x.add(*y)).collect()),
        reach,
    ))
}

/// Whether a blended speed is shown to stay above [`SPEED_FLOOR`] of its
/// largest coefficient over its whole domain: every coefficient above
/// that, after halving its spans up to eight times. A spline lies within
/// its coefficients' hull, so that bounds it everywhere. The floor is far
/// above what rounding can move a coefficient (the blend's few products
/// and sums of numbers of that size, near 1e-15 of it), so a speed shown
/// above it is not rounding's.
fn forward(spline: &Spline<f64>, tol: Tolerances) -> OgeomResult<bool> {
    let (mut knots, mut control) = spline.clone();
    let largest = control.iter().fold(0.0_f64, |m, c| m.max(c.abs()));
    let floor = SPEED_FLOOR * largest;
    if floor.is_nan() || floor <= 0.0 {
        return Ok(false);
    }
    for _ in 0..8 {
        if control.iter().all(|c| *c > floor) {
            return Ok(true);
        }
        let middles: Vec<f64> = knots
            .knots()
            .windows(2)
            .filter(|w| w[1] > w[0])
            .map(|w| f64::midpoint(w[0], w[1]))
            .collect();
        for x in middles {
            (knots, control) = bspline::insert_knot(&knots, &control, x, 1, tol)?;
        }
    }
    Ok(control.iter().all(|c| *c > floor))
}

/// A space over `[0, 1]`, the coefficients in it of the functions that
/// interpolate at given parameters, of those that carry a slope at the
/// start and the end where one is set, and of those that carry a second
/// derivative there where one is set.
type HermiteCardinals = (
    KnotVector,
    Vec<Vec<f64>>,
    [Option<Vec<f64>>; 2],
    [Option<Vec<f64>>; 2],
);

/// [`cardinals`] with a first-derivative condition at the start and the
/// end where asked, and a second-derivative one where `second` asks too
/// (`[start, end]`, each only with its first): the functions
/// interpolating at `params` level at each such end, to second order
/// where asked, and for each end one more function, naught at every
/// parameter, level at the other end and with slope one and second
/// derivative naught at its own; for each second-order end one more
/// again, naught at every parameter, level at the other end, and with
/// slope naught and second derivative one at its own. Their space is
/// cubic from four conditions up, its knots averaged from the parameters
/// with each conditioned end's repeated once per derivative.
fn cardinals_with_ends(
    params: &[f64],
    start: bool,
    end: bool,
    second: [bool; 2],
    tol: Tolerances,
) -> OgeomResult<HermiteCardinals> {
    if !start && !end {
        let (knots, functions) = cardinals(params, tol)?;
        return Ok((knots, functions, [None, None], [None, None]));
    }
    let start_two = start && second[0];
    let end_two = end && second[1];
    let n = params.len();
    let count =
        n + usize::from(start) + usize::from(end) + usize::from(start_two) + usize::from(end_two);
    let degree = (count - 1).min(3);
    let mut repeated = Vec::with_capacity(count);
    repeated.push(params[0]);
    if start {
        repeated.push(params[0]);
    }
    if start_two {
        repeated.push(params[0]);
    }
    repeated.extend_from_slice(&params[1..n - 1]);
    if end_two {
        repeated.push(params[n - 1]);
    }
    if end {
        repeated.push(params[n - 1]);
    }
    repeated.push(params[n - 1]);
    let mut values = vec![params[0]; degree + 1];
    #[allow(clippy::cast_precision_loss)]
    for j in 1..count - degree {
        values.push(repeated[j..j + degree].iter().sum::<f64>() / degree as f64);
    }
    values.extend(core::iter::repeat_n(params[n - 1], degree + 1));
    let knots = KnotVector::new(values.clone(), degree)?;
    #[allow(clippy::cast_precision_loss)]
    let p = degree as f64;
    let mut matrix = Vec::with_capacity(count);
    for &x in params {
        let mut line = vec![0.0; count];
        let span = knots.span(x, tol)?;
        for (b, j) in knots.basis(span, x).iter().zip(span - degree..=span) {
            line[j] = *b;
        }
        matrix.push(line);
    }
    if start {
        let f = p / (values[degree + 1] - values[0]);
        let mut line = vec![0.0; count];
        line[0] = -f;
        line[1] = f;
        matrix.push(line);
    }
    if end {
        let f = p / (values[count + degree] - values[count - 1]);
        let mut line = vec![0.0; count];
        line[count - 2] = -f;
        line[count - 1] = f;
        matrix.push(line);
    }
    for (asked, first) in [(start_two, true), (end_two, false)] {
        if asked {
            let mut line = vec![0.0; count];
            for (j, c) in second_row(&values, degree, count, first) {
                line[j] = c;
            }
            matrix.push(line);
        }
    }
    let inverse = inverted(matrix)?;
    let column = |j: usize| -> Vec<f64> { inverse.iter().map(|row| row[j]).collect() };
    let functions = (0..n).map(column).collect();
    let after_slopes = n + usize::from(start) + usize::from(end);
    let slopes = [
        start.then(|| column(n)),
        end.then(|| column(n + usize::from(start))),
    ];
    let seconds = [
        start_two.then(|| column(after_slopes)),
        end_two.then(|| column(after_slopes + usize::from(start_two))),
    ];
    Ok((knots, functions, slopes, seconds))
}

/// The second derivative of a clamped spline of `degree` over `knots`,
/// with `count` coefficients, at its first (`first`) or last end, as a
/// combination of its three end coefficients: the second difference of
/// its derivative's legs. Degree two at least.
fn second_row(knots: &[f64], degree: usize, count: usize, first: bool) -> [(usize, f64); 3] {
    let (k, p, m) = (knots, degree, count);
    #[allow(clippy::cast_precision_loss)]
    let (d, e) = (p as f64, (p - 1) as f64);
    if first {
        let (q0, q1) = (d / (k[p + 1] - k[1]), d / (k[p + 2] - k[2]));
        let r = e / (k[p + 1] - k[2]);
        [(0, r * q0), (1, -r * (q0 + q1)), (2, r * q1)]
    } else {
        let (qa, qb) = (d / (k[m + p - 1] - k[m - 1]), d / (k[m + p - 2] - k[m - 2]));
        let r = e / (k[m + p - 2] - k[m - 1]);
        [(m - 1, r * qa), (m - 2, -r * (qa + qb)), (m - 3, r * qb)]
    }
}

/// A clamped homogeneous spline's second derivative at its first
/// (`first`) or last end; naught below degree two.
fn end_second(spline: &Homogeneous, first: bool) -> Weighted<Point> {
    let (knots, control) = spline;
    let p = knots.degree();
    if p < 2 {
        return Weighted::<Point>::zero();
    }
    second_row(knots.knots(), p, control.len(), first)
        .iter()
        .fold(Weighted::<Point>::zero(), |acc, &(j, c)| {
            acc.add(control[j].scale(c))
        })
}

/// A parameter on the unit domain, an end where it is within
/// [`ONE_PARAMETER`] of one.
fn at_ends(t: f64) -> f64 {
    if t <= ONE_PARAMETER {
        0.0
    } else if t >= 1.0 - ONE_PARAMETER {
        1.0
    } else {
        t
    }
}

/// A section's edges as one curve over `[0, 1]`, each edge raised to the
/// highest degree among them and its weights scaled to meet the one
/// before, joined end to end.
fn joined(section: &Section, tol: Tolerances) -> OgeomResult<BSplineCurve> {
    if section.edges.len() == 1 {
        return Ok(section.edges[0].curve.clone());
    }
    let degree = section
        .edges
        .iter()
        .map(|e| e.curve.degree())
        .max()
        .unwrap_or(1);
    let mut out: Option<Homogeneous> = None;
    for (i, e) in section.edges.iter().enumerate() {
        let mut c = e.curve.clone();
        while c.degree() < degree {
            c = c.elevated(tol)?;
        }
        #[allow(clippy::cast_precision_loss)]
        let knots = c.knots().reparameterized(i as f64, (i + 1) as f64)?;
        let mut control = c.control_points().to_vec();
        if let Some((_, before)) = &out {
            let k = before[before.len() - 1].weight / control[0].weight;
            control = control.iter().map(|p| p.scale(k)).collect();
        }
        let piece = (knots, control);
        out = Some(match out {
            None => piece,
            Some(before) => bspline::join(&before, &piece)?,
        });
    }
    let Some((knots, control)) = out else {
        ogeom_bail!(Construction, "a loft guide has no edges");
    };
    standard(&BSplineCurve::rational(knots, control)?)
}

/// The same curve run the other way over `[0, 1]`.
fn reversed(curve: &BSplineCurve) -> OgeomResult<BSplineCurve> {
    let (knots, control) = bspline::reverse(curve.knots(), curve.control_points());
    BSplineCurve::rational(knots, control)
}

/// Where a guide crosses a section, or comes nearest to it: the section's
/// parameter, the guide's, and the distance between the two points. Seeded
/// from the nearest pair of samples and polished by Gauss-Newton on the
/// difference of the two points, each parameter held to its domain.
fn crossing(
    section: &BSplineCurve,
    guide: &BSplineCurve,
    tol: Tolerances,
) -> OgeomResult<(f64, f64, f64)> {
    const ALONG_SECTION: u32 = 64;
    const ALONG_GUIDE: u32 = 256;
    let sample = |c: &BSplineCurve, count: u32| -> OgeomResult<Vec<(f64, Point)>> {
        (0..=count)
            .map(|i| {
                let f = f64::from(i) / f64::from(count);
                Ok((f, c.point_at(f, tol)?))
            })
            .collect()
    };
    let on_section = sample(section, ALONG_SECTION)?;
    let on_guide = sample(guide, ALONG_GUIDE)?;
    let mut seed = (0.0, 0.0, f64::INFINITY);
    for &(a, p) in &on_section {
        for &(b, q) in &on_guide {
            let d = p.distance(q);
            if d < seed.2 {
                seed = (a, b, d);
            }
        }
    }
    let (mut u, mut t) = (seed.0, seed.1);
    for _ in 0..64 {
        let r = section.point_at(u, tol)? - guide.point_at(t, tol)?;
        let (da, db) = (section.d1_at(u, tol)?, guide.d1_at(t, tol)?);
        let (aa, ab, bb) = (da.dot(da), da.dot(db), db.dot(db));
        let (ra, rb) = (r.dot(da), r.dot(db));
        let det = aa * bb - ab * ab;
        if det.is_nan() || det <= 1e-24 * aa * bb {
            break;
        }
        let du = (ab * rb - ra * bb) / det;
        let dt = (aa * rb - ab * ra) / det;
        let (nu, nt) = ((u + du).clamp(0.0, 1.0), (t + dt).clamp(0.0, 1.0));
        let moved = (nu - u).abs() + (nt - t).abs();
        (u, t) = (nu, nt);
        if moved <= 1e-16 {
            break;
        }
    }
    let off = section.point_at(u, tol)?.distance(guide.point_at(t, tol)?);
    Ok(if off <= seed.2 { (u, t, off) } else { seed })
}

/// The same curve with its parameter changed piecewise linearly: each
/// `pairs[i].0` (increasing over the curve's domain) carried onto
/// `pairs[i].1` (increasing), the curve outside the first and last
/// dropped. Each piece is the curve's own with its knots rescaled: the
/// same point set, run at another pace.
fn repaced(
    curve: &BSplineCurve,
    pairs: &[(f64, f64)],
    tol: Tolerances,
) -> OgeomResult<BSplineCurve> {
    let mut out: Option<Homogeneous> = None;
    for w in pairs.windows(2) {
        let ((a, c), (b, d)) = (w[0], w[1]);
        let piece = curve.segment((a, b), tol)?;
        let piece = (
            piece.knots().reparameterized(c, d)?,
            piece.control_points().to_vec(),
        );
        out = Some(match out {
            None => piece,
            Some(before) => bspline::join(&before, &piece)?,
        });
    }
    let Some((knots, control)) = out else {
        ogeom_bail!(Construction, "a curve paced over no pieces");
    };
    BSplineCurve::rational(knots, control)
}

/// The functions over `[0, 1]` that interpolate at `params`: function `i`
/// is one at `params[i]` and zero at every other. They share one clamped
/// space, of degree `params.len() - 1` up to three, its interior knots the
/// averages of the parameters; one parameter gives the constant one.
/// Returns the space's knots and each function's coefficients in it.
fn cardinals(params: &[f64], tol: Tolerances) -> OgeomResult<(KnotVector, Vec<Vec<f64>>)> {
    let n = params.len();
    if n == 1 {
        return Ok((
            KnotVector::new(vec![0.0, 0.0, 1.0, 1.0], 1)?,
            vec![vec![1.0, 1.0]],
        ));
    }
    let degree = (n - 1).min(3);
    let mut knots = vec![0.0; degree + 1];
    #[allow(clippy::cast_precision_loss)]
    for j in 1..n - degree {
        knots.push(params[j..j + degree].iter().sum::<f64>() / degree as f64);
    }
    knots.extend(core::iter::repeat_n(1.0, degree + 1));
    let knots = KnotVector::new(knots, degree)?;
    let mut matrix = vec![vec![0.0; n]; n];
    for (row, &x) in matrix.iter_mut().zip(params) {
        let span = knots.span(x, tol)?;
        for (b, j) in knots.basis(span, x).iter().zip(span - degree..=span) {
            row[j] = *b;
        }
    }
    let inverse = inverted(matrix)?;
    let functions = (0..n)
        .map(|j| inverse.iter().map(|row| row[j]).collect())
        .collect();
    Ok((knots, functions))
}

/// Interior knots of a vector over `[0, 1]`, with their multiplicities.
fn interior(knots: &KnotVector) -> Vec<(f64, usize)> {
    knots
        .distinct()
        .into_iter()
        .filter(|(v, _)| *v > KNOT_SAME && *v < 1.0 - KNOT_SAME)
        .collect()
}

/// The least space over `[0, 1]` holding splines of every one of `spaces`:
/// the highest degree, and each interior knot at the highest multiplicity
/// it reaches once each space is raised to that degree.
fn common_space(spaces: &[&KnotVector]) -> (usize, Vec<(f64, usize)>) {
    let degree = spaces.iter().map(|k| k.degree()).max().unwrap_or(1);
    let mut union: Vec<(f64, usize)> = Vec::new();
    for space in spaces {
        let raise = degree - space.degree();
        for (value, mult) in interior(space) {
            match union
                .iter_mut()
                .find(|(v, _)| (*v - value).abs() <= KNOT_SAME)
            {
                Some(entry) => entry.1 = entry.1.max(mult + raise),
                None => union.push((value, mult + raise)),
            }
        }
    }
    union.sort_by(|a, b| a.0.total_cmp(&b.0));
    (degree, union)
}

/// The clamped knots over `[0, 1]` of a space of `degree` with `inner`
/// knots.
fn space_knots(degree: usize, inner: &[(f64, usize)]) -> Vec<f64> {
    let mut knots = vec![0.0; degree + 1];
    for &(value, mult) in inner {
        knots.extend(core::iter::repeat_n(value, mult));
    }
    knots.extend(core::iter::repeat_n(1.0, degree + 1));
    knots
}

/// A spline over `[0, 1]` restated in a larger space, unchanged: raised to
/// its degree and refined to its knots.
fn into_space<P: Blend>(
    spline: &Spline<P>,
    degree: usize,
    inner: &[(f64, usize)],
    tol: Tolerances,
) -> OgeomResult<Spline<P>> {
    let (mut knots, mut control) = spline.clone();
    while knots.degree() < degree {
        (knots, control) = bspline::elevate_degree(&knots, &control, tol)?;
    }
    for &(value, mult) in inner {
        let (at, have) = interior(&knots)
            .into_iter()
            .find(|(v, _)| (*v - value).abs() <= KNOT_SAME)
            .unwrap_or((value, 0));
        if have < mult {
            (knots, control) = bspline::insert_knot(&knots, &control, at, mult - have, tol)?;
        }
    }
    let target = space_knots(degree, inner);
    let same = target.len() == knots.knots().len()
        && target
            .iter()
            .zip(knots.knots())
            .all(|(a, b)| (a - b).abs() <= KNOT_SAME * 10.0);
    if !same {
        ogeom_bail!(
            Construction,
            "the guided loft's curves could not be brought to one knot vector"
        );
    }
    Ok((KnotVector::new(target, degree)?, control))
}

/// The product of a scalar spline and a homogeneous one over `[0, 1]`: of
/// the summed degree, each knot as smooth as the rougher factor is there,
/// found by interpolating the product at the space's Greville abscissae,
/// where it is exact.
fn product(scale: &Spline<f64>, curve: &Homogeneous, tol: Tolerances) -> OgeomResult<Homogeneous> {
    let (ds, dc) = (scale.0.degree(), curve.0.degree());
    let degree = ds + dc;
    let mut inner: Vec<(f64, usize)> = Vec::new();
    for (space, own) in [(&scale.0, ds), (&curve.0, dc)] {
        for (value, mult) in interior(space) {
            let smooth = own - mult;
            match inner
                .iter_mut()
                .find(|(v, _)| (*v - value).abs() <= KNOT_SAME)
            {
                Some(entry) => entry.1 = entry.1.max(degree - smooth),
                None => inner.push((value, degree - smooth)),
            }
        }
    }
    inner.sort_by(|a, b| a.0.total_cmp(&b.0));
    let knots = KnotVector::new(space_knots(degree, &inner), degree)?;
    let flat = knots.knots();
    let count = flat.len() - degree - 1;
    let mut matrix = vec![vec![0.0; count]; count];
    let mut values = Vec::with_capacity(count);
    for (i, row) in matrix.iter_mut().enumerate() {
        #[allow(clippy::cast_precision_loss)]
        let x = flat[i + 1..=i + degree].iter().sum::<f64>() / degree as f64;
        let span = knots.span(x, tol)?;
        for (b, j) in knots.basis(span, x).iter().zip(span - degree..=span) {
            row[j] = *b;
        }
        let s = bspline::evaluate(&scale.0, &scale.1, x, tol)?;
        values.push(bspline::evaluate(&curve.0, &curve.1, x, tol)?.scale(s));
    }
    let inverse = inverted(matrix)?;
    let control = inverse
        .iter()
        .map(|line| {
            line.iter()
                .zip(&values)
                .fold(Weighted::<Point>::zero(), |acc, (a, p)| {
                    acc.add(p.scale(*a))
                })
        })
        .collect();
    Ok((knots, control))
}
