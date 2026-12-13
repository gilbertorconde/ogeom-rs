//! End conditions on the smooth loft: the skin leaving its first section,
//! or arriving at its last, along a chosen direction.
//!
//! The skin is interpolated column by column across the sections (the
//! sections made compatible, so each column of control points runs through
//! one point of each section). An end condition adds the column's first
//! derivative at that end to its interpolation (Piegl and Tiller, *The
//! NURBS Book*, section 9.2.2): every column takes the same derivative, so
//! the surface's derivative across the sections is that vector at every
//! point of the end section, its weight standing still there.

use ogeom_algo::{Built, Containment, History, classify_on_face};
use ogeom_core::{OgeomResult, Tolerances, ogeom_bail};
use ogeom_geom::{
    BSplineCurve, BSplineSurface, Curve, Curve3d as _, Surface as _, Transformable as _,
    TrimmedCurve, project_on_surface,
};
use ogeom_intersect::{CurveCurveOptions, intersect_curves};
use ogeom_math::{KnotVector, Point, Vector, Weighted};
use ogeom_mesh::Deflection;
use ogeom_topo::{Model, NodeData, Shape, ShapeType, explore_unique};

use crate::sweep::spine_curve_of;

use super::clear::{self, Meeting};
use super::{
    Section, combined, interpolated, inverted, make_loft_surface, matched_sections, section_chord,
    sheet, surface_of, unit_params,
};

/// How a smooth loft meets one of its end sections.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub enum LoftEnd {
    /// No condition: the skin's interpolation chooses its own slope.
    #[default]
    Free,
    /// Square to the section's plane, pointing on into the loft at the
    /// first section and on out of it at the last, with this magnitude: one
    /// is a derivative as long as the loft's length through its sections.
    Normal(f64),
    /// Along this vector, its length the magnitude as for
    /// [`LoftEnd::Normal`]: the way the skin leaves the first section, or
    /// arrives at the last.
    Direction(Vector),
}

/// The conditions at a smooth loft's two ends.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
#[non_exhaustive]
pub struct LoftEnds {
    /// How the skin leaves its first section.
    pub start: LoftEnd,
    /// How the skin arrives at its last section.
    pub end: LoftEnd,
}

/// How a smooth loft meets one of its end sections: one of the
/// conditions of [`LoftEnd`], or one read from a face of the model.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum LoftContact {
    /// One of [`LoftEnd`]'s conditions.
    End(LoftEnd),
    /// Tangent to `face`, which the section lies on the boundary of: the
    /// skin continues the face across the section, leaving it at the
    /// first section and running into it at the last, square to the
    /// section in the face's tangent plane, with `magnitude` as for
    /// [`LoftEnd::Normal`].
    Tangent {
        /// The face the skin continues.
        face: Shape,
        /// The derivative's length, one being the loft's length through
        /// its sections.
        magnitude: f64,
    },
}

impl From<LoftEnd> for LoftContact {
    fn from(end: LoftEnd) -> Self {
        Self::End(end)
    }
}

impl LoftEnds {
    /// `start` at the first section and `end` at the last.
    #[must_use]
    pub const fn new(start: LoftEnd, end: LoftEnd) -> Self {
        Self { start, end }
    }
}

/// [`make_loft_surface`] through open-ended `sections`, smooth and
/// unguided, meeting its end sections as `ends` asks.
///
/// The skin still passes through every section exactly. At an end with a
/// condition, the skin's derivative across the sections (its `v`, running
/// over `[0, 1]` from the first section to the last) is the condition's
/// vector at every point of the section: the unit direction times the
/// magnitude times the loft's length, the sum of the mean distances
/// between neighbouring sections' control points. With both ends free this
/// is [`make_loft_surface`].
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) as
/// [`make_loft_surface`]; if a magnitude is not finite and positive; if a
/// [`LoftEnd::Normal`] section is not planar; if a condition's direction
/// lies in its section's plane.
/// [`OgeomError::Numeric`](ogeom_core::OgeomError::Numeric) if the
/// interpolation is singular.
pub fn make_loft_surface_with_ends(
    model: &mut Model,
    sections: &[Shape],
    ends: LoftEnds,
    tol: Tolerances,
) -> OgeomResult<Built> {
    make_loft_surface_with_contacts(model, sections, &ends.start.into(), &ends.end.into(), tol)
}

/// [`make_loft_surface_with_ends`] with the conditions that read a face:
/// the skin meets its first section as `start` asks and its last as `end`
/// asks.
///
/// A [`LoftContact::Tangent`] end holds the skin tangent to its face along
/// the section. The derivative across the sections at each control column
/// is solved so that, at the section's Greville points, it is the face's
/// direction square to the section in its tangent plane, pointing away
/// from the face's material at the first section and into it at the last,
/// times the magnitude and the loft's length. Where that direction is an
/// affine image of the section's points (a plane, cylinder, cone, sphere
/// or torus met along one of its circles or lines) the skin holds it
/// exactly; elsewhere the sections are refined, knots inserted at their
/// spans' middles, until the skin's derivative lies in the face's tangent
/// plane within a microradian at the Greville points and at each span's
/// quarter points. Between those points the angle is sampled, not bounded.
///
/// The skin is certified not to fold back over a section: across each
/// patch the dot of its along-section derivative with the free skin's is
/// a polynomial whose Bernstein coefficients are all made positive by
/// subdivision, or the loft is refused. The skin is then proved not to
/// pass through itself, on its control nets, by subdivision: its walls
/// laid side by side are one map from a rectangle, and each box of it is
/// shown either apart from another by a plane, or, with the boxes it
/// touches (a wall against itself, against its neighbour across their
/// shared edge or corner), one to one by a monotone linear image. A skin
/// that crosses itself, at any angle and depth and within one wall too,
/// is refused, and so is one that comes within a hundred confusions of
/// itself without the subdivision settling which.
///
/// # Errors
///
/// As [`make_loft_surface_with_ends`];
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction), by
/// name, if a tangent end's face is not a face, if the section strays
/// from the face, if the face does not border the section, if the
/// skin cannot be held to the face's tangent plane within a microradian
/// at its checked points, if a wall runs backwards across itself (an edge
/// collapsing as the walls beside it lean in over it), if a patch cannot
/// be shown not to fold after eight subdivisions, if the skin passes
/// through itself (walls colliding across a slot or notch narrower than
/// they lean in) or if it cannot be shown not to.
pub fn make_loft_surface_with_contacts(
    model: &mut Model,
    sections: &[Shape],
    start: &LoftContact,
    end: &LoftContact,
    tol: Tolerances,
) -> OgeomResult<Built> {
    let free = LoftContact::End(LoftEnd::Free);
    if *start == free && *end == free {
        return make_loft_surface(model, sections, false, &[], false, tol);
    }
    if sections.len() < 2 {
        ogeom_bail!(
            Construction,
            "a loft surface needs at least 2 sections, given {}",
            sections.len()
        );
    }
    let mut read = matched_sections(model, sections, false, tol)?;
    let n = read.len();
    let mut chords = Vec::with_capacity(n - 1);
    for k in 0..n - 1 {
        chords.push(section_chord(&read[k], &read[k + 1], k, tol)?);
    }
    let length: f64 = chords.iter().sum();
    let start_face = Contact::of(model, start, &read[0], &read[1], length, true, tol)?;
    let end_face = Contact::of(model, end, &read[n - 1], &read[n - 2], length, false, tol)?;
    let params = unit_params(&chords);
    let count = read[0].edges.len();
    let tangent =
        matches!(start, LoftContact::Tangent { .. }) || matches!(end, LoftContact::Tangent { .. });
    start_face.borders(model, &read[0], &exact_curves(model, &read[0], tol)?, tol)?;
    end_face.borders(
        model,
        &read[n - 1],
        &exact_curves(model, &read[n - 1], tol)?,
        tol,
    )?;
    if tangent {
        stands_still(&read, tol)?;
    }
    let start_corners = start_face.corners(model, &read[0], tol)?;
    let end_corners = end_face.corners(model, &read[n - 1], tol)?;
    let mut surfaces = Vec::with_capacity(count);
    for e in 0..count {
        let mut refined = 0;
        let (start_columns, end_columns) = loop {
            let at_start =
                start_face.columns(model, &read[0].edges[e].curve, start_corners[e], tol)?;
            let at_end =
                end_face.columns(model, &read[n - 1].edges[e].curve, end_corners[e], tol)?;
            let held = |c: &Option<Columns>| c.as_ref().is_none_or(|c| c.held);
            if held(&at_start) && held(&at_end) {
                break (at_start.map(|c| c.vectors), at_end.map(|c| c.vectors));
            }
            if refined == REFINEMENTS {
                ogeom_bail!(
                    Construction,
                    "the loft cannot be held tangent to its end face along section edge {e}: \
                     refined {REFINEMENTS} times, its slope still leaves the face's tangent \
                     plane by more than a microradian"
                );
            }
            refined += 1;
            for section in &mut read {
                section.edges[e].curve = halved(&section.edges[e].curve, tol)?;
            }
        };
        let rows: Vec<Vec<Weighted<Point>>> = read
            .iter()
            .map(|s| s.edges[e].curve.control_points().to_vec())
            .collect();
        let (v_knots, net) = interpolated_with_ends(
            &rows,
            &params,
            start_columns.as_deref(),
            end_columns.as_deref(),
            tol,
        )?;
        let u_knots = read[0].edges[e].curve.knots();
        let skin = surface_of(u_knots, v_knots.clone(), &net, tol)?;
        if tangent {
            let (free_knots, free_net) = interpolated(&rows, &params, tol)?;
            let free = surface_of(u_knots, free_knots.clone(), &free_net, tol)?;
            runs_forward(
                Skin {
                    surface: &skin,
                    u: u_knots,
                    v: &v_knots,
                    net: &net,
                },
                Skin {
                    surface: &free,
                    u: u_knots,
                    v: &free_knots,
                    net: &free_net,
                },
                e,
                tol,
            )?;
        }
        surfaces.push(vec![skin]);
    }
    let shape = sheet(model, &read, &surfaces, &[(0, n - 1)], false, false, tol)?;
    // Walls that collide without folding (two walls leaning towards each
    // other across a gap, or one wall's two sides across a waist) are
    // found on the walls' own surfaces.
    if tangent {
        refuse_meeting(&surfaces, read[0].closed, "loft", tol)?;
    }
    let mut history = History::new();
    for section in sections {
        history.generate(section, shape.clone());
    }
    Ok(Built { shape, history })
}

/// Refuse by name a skin whose walls meet, or come so near each other
/// that [`clear::meeting`] cannot show them apart.
fn refuse_meeting(
    surfaces: &[Vec<BSplineSurface>],
    closed: bool,
    op: &'static str,
    tol: Tolerances,
) -> OgeomResult<()> {
    match clear::meeting(surfaces, closed, tol)? {
        None => Ok(()),
        Some(Meeting::Crossing(at)) => ogeom_bail!(
            Construction,
            "the {op}'s skin, held to its end conditions, passes through itself at {at:?}: \
             walls the conditions lean collide (a slot or notch narrower than the walls lean \
             in over); lower the magnitude or widen the opening"
        ),
        Some(Meeting::Unsure(at, apart)) => ogeom_bail!(
            Construction,
            "the {op}'s skin, held to its end conditions, cannot be shown not to pass through \
             itself near {at:?}: two walls come within {apart:e} of each other there; lower \
             the magnitude or widen the opening"
        ),
        Some(Meeting::Unjoined(at)) => ogeom_bail!(
            Construction,
            "the {op}'s skin, held to its end conditions, cannot be shown not to pass through \
             itself: two of its faces do not share their edge near {at:?} as one curve, so \
             they cannot be read as one surface"
        ),
    }
}

/// Refuse by name a section edge that stands still at an end, its
/// derivative there within a confusion of zero: the slices of a skin
/// through it have no direction there, so whether they run forward cannot
/// be read.
fn stands_still(sections: &[Section], tol: Tolerances) -> OgeomResult<()> {
    for (k, section) in sections.iter().enumerate() {
        for (e, piece) in section.edges.iter().enumerate() {
            for (t, end) in [(0.0, "start"), (1.0, "end")] {
                if piece.curve.d1_at(t, tol)?.magnitude() <= tol.confusion() {
                    ogeom_bail!(
                        Construction,
                        "section {k}'s edge {e} stands still at its {end} (its curve's speed \
                         there is zero), so a skin held tangent through it has no direction \
                         there to read; give the edge a curve that moves at its ends"
                    );
                }
            }
        }
    }
    Ok(())
}

/// A skin as [`runs_forward`] reads it: the surface and the net it was
/// built from, rows across the sections.
#[derive(Clone, Copy)]
struct Skin<'a> {
    surface: &'a BSplineSurface,
    u: &'a KnotVector,
    v: &'a KnotVector,
    net: &'a [Vec<Weighted<Point>>],
}

impl Skin<'_> {
    /// The skin's weight at `(u, v)`.
    fn weight(&self, u: f64, v: f64, tol: Tolerances) -> OgeomResult<f64> {
        let (su, sv) = (self.u.span(u, tol)?, self.v.span(v, tol)?);
        let (p, q) = (self.u.degree(), self.v.degree());
        let mut w = 0.0;
        for (bv, j) in self.v.basis(sv, v).iter().zip(sv - q..=sv) {
            for (bu, i) in self.u.basis(su, u).iter().zip(su - p..=su) {
                w += bu * bv * self.net[j][i].weight;
            }
        }
        Ok(w)
    }
}

/// How many times [`runs_forward`] quarters a patch it cannot certify
/// before it refuses the loft as uncertified.
const FOLD_DEPTH: usize = 8;

/// Refuse a tangent end's wall where a slice of it, a curve across the
/// wall at one height, runs backwards: against the way the same slice of
/// the skin without end conditions runs. That is the wall folding over
/// itself, an edge between two inward corners collapsing as its
/// neighbours lean in over it.
///
/// The check is a proof, not a sampling. With `S` the skin, `F` the free
/// skin and `w`, `f` their weights, `w^2 f^2 (S_u . F_u)` is a polynomial
/// on each patch between the two skins' knots, of degree at most
/// `4p - 2` along and `2(q_S + q_F)` across. It is read at that many
/// points each way and restated in Bernstein form; every coefficient
/// positive beyond what rounding can move it ([`ROUNDING`]) proves the
/// slices run forward over the patch, a value at a
/// read point not positive is a fold, refused by name, and a patch with
/// neither is quartered and read again, [`FOLD_DEPTH`] times at most
/// before the loft is refused as one whose walls cannot be shown not to
/// fold.
fn runs_forward(skin: Skin<'_>, free: Skin<'_>, edge: usize, tol: Tolerances) -> OgeomResult<()> {
    let distinct = |values: &[f64]| {
        let mut out: Vec<f64> = values.to_vec();
        out.dedup_by(|a, b| (*a - *b).abs() <= 0.0);
        out
    };
    let us = distinct(skin.u.knots());
    let mut vs = distinct(skin.v.knots());
    vs.extend(distinct(free.v.knots()));
    vs.sort_by(f64::total_cmp);
    vs.dedup_by(|a, b| (*a - *b).abs() <= 1e-15);
    let p = skin.u.degree();
    let along = 4 * p.max(1) - 2;
    let across = 2 * (skin.v.degree() + free.v.degree());
    let nodes = |d: usize| -> Vec<f64> {
        #[allow(clippy::cast_precision_loss)]
        (0..=d)
            .map(|k| 0.5 * (1.0 - (core::f64::consts::PI * k as f64 / d as f64).cos()))
            .collect()
    };
    let (nu, nv) = (nodes(along), nodes(across));
    let to_bernstein = |at: &[f64]| -> OgeomResult<Vec<Vec<f64>>> {
        let d = at.len() - 1;
        let matrix = at
            .iter()
            .map(|&x| (0..=d).map(|j| bernstein(d, j, x)).collect())
            .collect();
        inverted(matrix)
    };
    let (mu, mv) = (to_bernstein(&nu)?, to_bernstein(&nv)?);
    let reach = |m: &[Vec<f64>]| {
        m.iter()
            .map(|row| row.iter().map(|x| x.abs()).sum::<f64>())
            .fold(0.0, f64::max)
    };
    let margin = ROUNDING * reach(&mu) * reach(&mv);
    // The product and its size.
    let value = |u: f64, v: f64| -> OgeomResult<(f64, f64)> {
        let a = skin.surface.d1_at(u, v, tol)?.0;
        let b = free.surface.d1_at(u, v, tol)?.0;
        let (ws, wf) = (skin.weight(u, v, tol)?, free.weight(u, v, tol)?);
        let k = ws * ws * wf * wf;
        Ok((k * a.dot(b), k * a.magnitude() * b.magnitude()))
    };
    let mut patches: Vec<Patch> = Vec::new();
    for pu in us.windows(2) {
        for pv in vs.windows(2) {
            if pu[1] > pu[0] && pv[1] > pv[0] {
                patches.push(((pu[0], pu[1]), (pv[0], pv[1]), 0));
            }
        }
    }
    while let Some(((u0, u1), (v0, v1), depth)) = patches.pop() {
        let mut read = vec![vec![0.0; nv.len()]; nu.len()];
        let mut size: f64 = 0.0;
        for (k, x) in nu.iter().enumerate() {
            for (l, y) in nv.iter().enumerate() {
                let (u, v) = (u0 + (u1 - u0) * x, v0 + (v1 - v0) * y);
                let (g, scale) = value(u, v)?;
                size = size.max(scale);
                if g <= 0.0 {
                    ogeom_bail!(
                        Construction,
                        "the loft's wall on section edge {edge}, held tangent to its end \
                         face, runs backwards across itself at {:?}: its edge collapses as \
                         the walls beside it lean in over it; lower the magnitude or \
                         lengthen the edge",
                        skin.surface.point_at(u, v, tol)?
                    );
                }
                read[k][l] = g;
            }
        }
        // The Bernstein coefficients: the inverse collocation each way.
        let mut certified = true;
        'rows: for along in &mu {
            for across in &mv {
                let mut c = 0.0;
                for (k, row) in read.iter().enumerate() {
                    for (l, g) in row.iter().enumerate() {
                        c += along[k] * across[l] * g;
                    }
                }
                if c <= margin * size {
                    certified = false;
                    break 'rows;
                }
            }
        }
        if certified {
            continue;
        }
        if depth == FOLD_DEPTH {
            ogeom_bail!(
                Construction,
                "the loft's wall on section edge {edge}, held tangent to its end face, cannot \
                 be shown not to fold near {:?}: its slices come within rounding of running \
                 backwards",
                skin.surface
                    .point_at(0.5 * (u0 + u1), 0.5 * (v0 + v1), tol)?
            );
        }
        let (um, vm) = (0.5 * (u0 + u1), 0.5 * (v0 + v1));
        for su in [(u0, um), (um, u1)] {
            for sv in [(v0, vm), (vm, v1)] {
                patches.push((su, sv, depth + 1));
            }
        }
    }
    Ok(())
}

/// The relative error allowed each value [`runs_forward`] reads, against
/// the size of the product it is (`w^2 f^2 |S_u| |F_u|`): some fifty
/// roundings. A Bernstein coefficient must clear it times the inverse
/// collocation's largest row sums each way, the most that error can move
/// a coefficient.
const ROUNDING: f64 = 1e-14;

/// A patch [`runs_forward`] reads: its `u` and `v` ranges and how many
/// times it has been quartered.
type Patch = ((f64, f64), (f64, f64), usize);

/// A section edge's exact curve, placed, with its range.
type Exact = (Curve, (f64, f64));

/// The Bernstein polynomial `B_j^d` at `x`.
fn bernstein(d: usize, j: usize, x: f64) -> f64 {
    let mut choose = 1.0;
    for i in 0..j {
        #[allow(clippy::cast_precision_loss)]
        {
            choose = choose * (d - i) as f64 / (i + 1) as f64;
        }
    }
    #[allow(clippy::cast_possible_truncation, clippy::cast_possible_wrap)]
    {
        choose * x.powi(j as i32) * (1.0 - x).powi((d - j) as i32)
    }
}

/// How far, in radians, a tangent end's skin may lean off its face's
/// tangent plane between the points it is set at: a microradian, the
/// tangency the blends hold.
const TANGENT_HOLD: f64 = 1e-6;

/// The longest mitre a tangent end takes at a corner of its section, in
/// lengths of the slope: `1 / cos(half the turn)`, so a corner sharper
/// than about 11.5 degrees is refused.
const MITRE_LIMIT: f64 = 10.0;

/// How many times a tangent end's sections are refined before the loft
/// is refused: each halves every span, so the last reads the face at 64
/// times the sections' own spans.
const REFINEMENTS: usize = 6;

/// One end's condition, read against its section.
enum Contact {
    /// No condition.
    Free,
    /// One derivative for every column.
    Uniform(Vector),
    /// Tangent to a face, the derivative's length `scale`, `away` whether
    /// it points away from the face's material (the first section) or into
    /// it (the last).
    Tangent {
        face: Shape,
        scale: f64,
        away: bool,
        which: &'static str,
    },
}

/// The directions (unit lengths of slope, a mitre longer than one) a
/// tangent end sets at a section edge's first and last points where it
/// shares them with a neighbouring edge.
type Ends = (Option<Vector>, Option<Vector>);

/// The derivatives a tangent end sets at one section edge's control
/// columns, and whether they hold the face's tangent plane between its
/// Greville points.
struct Columns {
    vectors: Vec<Vector>,
    held: bool,
}

impl Contact {
    fn of(
        model: &Model,
        contact: &LoftContact,
        section: &Section,
        neighbour: &Section,
        length: f64,
        first: bool,
        tol: Tolerances,
    ) -> OgeomResult<Self> {
        let which = if first { "first" } else { "last" };
        Ok(match contact {
            LoftContact::End(end) => {
                match end_vector(*end, section, neighbour, length, first, tol)? {
                    Some(v) => Self::Uniform(v),
                    None => Self::Free,
                }
            }
            LoftContact::Tangent { face, magnitude } => {
                if model.kind_of(face)? != ShapeType::Face {
                    ogeom_bail!(
                        Construction,
                        "the {which} section's loft is to be tangent to a shape that is not a \
                         face"
                    );
                }
                if !magnitude.is_finite() || *magnitude <= 0.0 {
                    ogeom_bail!(
                        Construction,
                        "the {which} section's loft condition has magnitude {magnitude}; it \
                         must be finite and positive"
                    );
                }
                Self::Tangent {
                    face: face.clone(),
                    scale: magnitude * length,
                    away: first,
                    which,
                }
            }
        })
    }

    /// Refuse by name a tangent end whose face does not border every
    /// edge of `section` along its whole length, on one side. An edge that
    /// is one of the face's own edges borders it. Any other is matched,
    /// stretch by stretch, against the face's boundary edges by the
    /// curve-overlap finder, on its exact curve where `exact` gives one
    /// (the finder matches lines and conics on one support exactly) and on
    /// its B-spline otherwise, and the stretches must cover it end to end.
    /// The face's material is then read on each stretch, and all must find
    /// it on the side the edge's middle does. No condition for other ends.
    fn borders(
        &self,
        model: &Model,
        section: &Section,
        exact: &[Option<Exact>],
        tol: Tolerances,
    ) -> OgeomResult<()> {
        let Self::Tangent { face, which, .. } = self else {
            return Ok(());
        };
        let reader = FaceReader::of(model, face, which)?;
        let bounding = explore_unique(model, face, ShapeType::Edge)?;
        let mut placed = Vec::with_capacity(bounding.len());
        for edge in &bounding {
            let (curve, range) = spine_curve_of(model, edge)?;
            let curve = curve.transformed(&edge.transform(model.datums())?, tol)?;
            if range.1 - range.0 > tol.parametric() {
                placed.push(trimmed(curve, range, tol)?);
            }
        }
        let reach = tol.confusion().max(reader.reach);
        let options = CurveCurveOptions {
            gap: reach,
            ..CurveCurveOptions::for_tolerances(tol)
        };
        for (e, piece) in section.edges.iter().enumerate() {
            let spline = &piece.curve;
            if let Some(own) = &piece.edge
                && bounding.iter().any(|b| b.node() == own.node())
            {
                continue;
            }
            // A section off the face altogether strays from it, before it
            // fails to border it.
            for t in [0.0, 0.5, 1.0] {
                reader.foot(spline.point_at(t, tol)?, tol)?;
            }
            let (curve, range) = match exact.get(e) {
                Some(Some((curve, range))) => (trimmed(curve.clone(), *range, tol)?, *range),
                _ => (Curve::BSpline(spline.clone()), (0.0, 1.0)),
            };
            let length = ogeom_algo::curve_length(&curve, range, tol)?;
            // A gap the overlaps may leave between them: ten confusions
            // along the edge.
            let slack = if length > 0.0 {
                10.0 * reach / length * (range.1 - range.0)
            } else {
                range.1 - range.0
            };
            let mut stretches = Vec::new();
            for other in &placed {
                for overlap in intersect_curves(&curve, other, options, tol)?.overlaps {
                    let (a, b) = overlap.on_a;
                    stretches.push((a.min(b), a.max(b)));
                }
            }
            stretches.sort_by(|x, y| x.0.total_cmp(&y.0));
            let mut reached = range.0;
            for &(a, b) in &stretches {
                if a > reached + slack {
                    break;
                }
                reached = reached.max(b);
            }
            if reached < range.1 - slack {
                ogeom_bail!(
                    Construction,
                    "the face the loft is to be tangent to does not border all of the {which} \
                     section's edge {e}: {:.6} of the way along it, the edge leaves the face's \
                     boundary",
                    (reached - range.0) / (range.1 - range.0)
                );
            }
            // The material's side on each stretch, read at the point of
            // the section's own curve under the stretch's middle.
            let side_at = |p: Point| -> OgeomResult<bool> {
                let mut guess = (f64::INFINITY, 0.0);
                for i in 0..=64 {
                    let t = f64::from(i) / 64.0;
                    let d = spline.point_at(t, tol)?.distance(p);
                    if d < guess.0 {
                        guess = (d, t);
                    }
                }
                let t = super::foot_on(spline, p, guess.1, tol)?;
                let (_, across) = reader.across(spline, t, tol)?;
                reader.material_side(model, spline, t, across, tol)
            };
            let side = side_at(spline.point_at(0.5, tol)?)?;
            for &(a, b) in &stretches {
                if b - a > slack && side_at(curve.point_at(f64::midpoint(a, b), tol)?)? != side {
                    ogeom_bail!(
                        Construction,
                        "the face the loft is to be tangent to lies on both sides of the \
                         {which} section's edge {e}"
                    );
                }
            }
        }
        Ok(())
    }

    /// For each edge of `section`, the directions a tangent end takes at
    /// the corners it shares with its neighbours: the mitre of the two
    /// edges' own directions `a` and `b` there, the vector `m` with
    /// `m . a = m . b = 1`, `(a + b) / (1 + a . b)`. Both skins leave the
    /// corner along it, in the face's tangent plane as both directions
    /// are, and each edge, offset along its own direction by one, meets
    /// the other at its tip: the walls leave the rim as the rim's mitred
    /// offset. Refused by name where the mitre would run more than
    /// [`MITRE_LIMIT`] times the slope (a corner sharper than about 11.5
    /// degrees, or the section turning back on itself). No condition for
    /// other ends.
    fn corners(&self, model: &Model, section: &Section, tol: Tolerances) -> OgeomResult<Vec<Ends>> {
        let count = section.edges.len();
        let mut out: Vec<Ends> = vec![(None, None); count];
        let Self::Tangent {
            face, away, which, ..
        } = self
        else {
            return Ok(out);
        };
        let reader = FaceReader::of(model, face, which)?;
        let mut ends = Vec::with_capacity(count);
        for edge in &section.edges {
            let curve = &edge.curve;
            let sign = reader.sign(model, curve, *away, tol)?;
            let (_, at_start) = reader.across(curve, 0.0, tol)?;
            let (_, at_end) = reader.across(curve, 1.0, tol)?;
            ends.push((at_start * sign, at_end * sign));
        }
        let joints = if section.closed { count } else { count - 1 };
        for j in 0..joints {
            let (before, after) = (j, (j + 1) % count);
            let (a, b) = (ends[before].1, ends[after].0);
            // |m|^2 = 2 / (1 + a . b).
            let meet = 1.0 + a.dot(b);
            if meet * MITRE_LIMIT * MITRE_LIMIT < 2.0 {
                ogeom_bail!(
                    Construction,
                    "the {which} section's corner after its edge {before} is too sharp for a \
                     tangent end: its mitre would run more than {MITRE_LIMIT} times the slope"
                );
            }
            let mitre = (a + b) / meet;
            out[before].1 = Some(mitre);
            out[after].0 = Some(mitre);
        }
        Ok(out)
    }

    /// The column derivatives this end sets on `curve`, a section edge;
    /// `None` for a free end.
    fn columns(
        &self,
        model: &Model,
        curve: &BSplineCurve,
        (first, last): Ends,
        tol: Tolerances,
    ) -> OgeomResult<Option<Columns>> {
        let count = curve.control_points().len();
        let (face, scale, away, which) = match self {
            Self::Free => return Ok(None),
            Self::Uniform(v) => {
                return Ok(Some(Columns {
                    vectors: vec![*v; count],
                    held: true,
                }));
            }
            Self::Tangent {
                face,
                scale,
                away,
                which,
            } => (face, *scale, *away, *which),
        };
        let reader = FaceReader::of(model, face, which)?;
        let knots = curve.knots();
        let sites = greville(knots);
        // Which side of the section the face's material lies on, probed
        // once per edge at its middle site.
        let sign = reader.sign(model, curve, away, tol)?;
        // At a corner shared with a neighbouring edge both edges take the
        // corner's mitre. The difference from the edge's own direction is
        // carried from each corner across the whole edge, falling off
        // linearly in its parameter, and laid into the face's tangent
        // plane at each point: on a straight edge of a plane, the slope
        // runs linearly from mitre to mitre, the rim's mitred offset.
        let zero = Vector::new(0.0, 0.0, 0.0);
        let (_, own_first) = reader.across(curve, 0.0, tol)?;
        let (_, own_last) = reader.across(curve, 1.0, tol)?;
        let lean_first = first.map_or(zero, |m| m - own_first * sign);
        let lean_last = last.map_or(zero, |m| m - own_last * sign);
        // Blended by the share of the edge's length, not its parameter: an
        // edge that runs slowly near a corner would otherwise carry the
        // corner's lean on past its own corner column and fold back.
        let whole = Curve::BSpline(curve.clone());
        let length = ogeom_algo::curve_length(&whole, (0.0, 1.0), tol)?;
        let mut targets = Vec::with_capacity(count);
        for &t in &sites {
            let (p, across) = reader.across(curve, t, tol)?;
            let f = if length > 0.0 {
                (ogeom_algo::curve_length(&whole, (0.0, t), tol)? / length).clamp(0.0, 1.0)
            } else {
                t
            };
            let lean = lean_first * (1.0 - f) + lean_last * f;
            let normal = reader.normal(p, tol)?;
            let lean = lean - normal * normal.dot(lean);
            targets.push((across * sign + lean) * scale);
        }
        // The rational blend of the columns at each site is its target.
        let weights: Vec<f64> = curve.control_points().iter().map(|w| w.weight).collect();
        let blend = |t: f64| -> OgeomResult<Vec<f64>> {
            let span = knots.span(t, tol)?;
            let p = knots.degree();
            let mut line = vec![0.0; count];
            let mut total = 0.0;
            for (b, j) in knots.basis(span, t).iter().zip(span - p..=span) {
                line[j] = b * weights[j];
                total += line[j];
            }
            for x in &mut line {
                *x /= total;
            }
            Ok(line)
        };
        let mut matrix = Vec::with_capacity(count);
        for &t in &sites {
            matrix.push(blend(t)?);
        }
        let inverse = inverted(matrix)?;
        let vectors: Vec<Vector> = inverse
            .iter()
            .map(|row| {
                row.iter()
                    .zip(&targets)
                    .fold(Vector::new(0.0, 0.0, 0.0), |sum, (a, v)| sum + *v * *a)
            })
            .collect();
        // Between the sites: the blended slope against the face's plane.
        let mut held = true;
        let ends = knots.knots();
        'spans: for pair in ends.windows(2) {
            if pair[1] - pair[0] <= 0.0 {
                continue;
            }
            for f in [0.25, 0.5, 0.75] {
                let t = pair[0] + (pair[1] - pair[0]) * f;
                let line = blend(t)?;
                let slope = line
                    .iter()
                    .zip(&vectors)
                    .fold(Vector::new(0.0, 0.0, 0.0), |sum, (a, v)| sum + *v * *a);
                let normal = reader.normal(curve.point_at(t, tol)?, tol)?;
                let size = slope.magnitude();
                if size <= 0.0 || normal.dot(slope).abs() > TANGENT_HOLD * size {
                    held = false;
                    break 'spans;
                }
            }
        }
        Ok(Some(Columns { vectors, held }))
    }
}

/// A face read for its tangent planes at points of a section on it.
struct FaceReader<'m> {
    face: &'m Shape,
    surface: &'m ogeom_geom::SurfaceGeometry,
    placement: ogeom_math::Transform,
    local: ogeom_math::Transform,
    reach: f64,
    which: &'static str,
}

impl<'m> FaceReader<'m> {
    fn of(model: &'m Model, face: &'m Shape, which: &'static str) -> OgeomResult<Self> {
        let Some(node) = model.node(face) else {
            ogeom_bail!(
                Dangling,
                "the {which} section's tangent face is not in this model"
            );
        };
        let NodeData::Face(data) = node.data() else {
            ogeom_bail!(
                Construction,
                "the {which} section's tangent face holds no face data"
            );
        };
        let Some(surface) = model.geometry().surface(data.surface) else {
            ogeom_bail!(
                Dangling,
                "the {which} section's tangent face has no surface"
            );
        };
        let placement = face.transform(model.datums())?;
        Ok(Self {
            face,
            surface,
            local: placement.inverse()?,
            placement,
            reach: data.tolerance.get(),
            which,
        })
    }

    /// The face's foot under `p`, in the face's own frame, refused by name
    /// where it stands off the face.
    fn foot(&self, p: Point, tol: Tolerances) -> OgeomResult<(f64, f64)> {
        let found = project_on_surface(self.surface, self.local.apply(p), 32, tol)?;
        let reach = tol.confusion().max(self.reach);
        if found.distance > reach {
            ogeom_bail!(
                Construction,
                "the {} section strays {} from the face the loft is to be tangent to",
                self.which,
                found.distance
            );
        }
        Ok(found.parameters)
    }

    /// The face's unit normal at `p`, placed.
    fn normal(&self, p: Point, tol: Tolerances) -> OgeomResult<Vector> {
        let (u, v) = self.foot(p, tol)?;
        let n = self.surface.normal_at(u, v, tol)?.vector();
        Ok(self.placement.apply_vector(n))
    }

    /// The point of `curve` at `t` and the unit direction square to it in
    /// the face's tangent plane there (the normal crossed with the
    /// curve's tangent).
    fn across(
        &self,
        curve: &BSplineCurve,
        t: f64,
        tol: Tolerances,
    ) -> OgeomResult<(Point, Vector)> {
        let p = curve.point_at(t, tol)?;
        let tangent = curve.d1_at(t, tol)?;
        let side = self.normal(p, tol)?.cross(tangent);
        let size = side.magnitude();
        if size <= tol.angular() * tangent.magnitude() || size <= 0.0 {
            ogeom_bail!(
                Construction,
                "the {} section runs square to the face the loft is to be tangent to",
                self.which
            );
        }
        Ok((p, side / size))
    }

    /// The sign that turns the face's direction across `curve` (its normal
    /// crossed with the curve's tangent) away from the face's material
    /// where `away`, into it otherwise, probed at the curve's middle.
    fn sign(
        &self,
        model: &Model,
        curve: &BSplineCurve,
        away: bool,
        tol: Tolerances,
    ) -> OgeomResult<f64> {
        let middle = 0.5;
        let (_, across) = self.across(curve, middle, tol)?;
        let material = self.material_side(model, curve, middle, across, tol)?;
        Ok(if away == material { -1.0 } else { 1.0 })
    }

    /// Whether the face's material lies on the side of the section that
    /// `across` points to, probed a small step off the section each way;
    /// refused by name where neither side is the face.
    fn material_side(
        &self,
        model: &Model,
        curve: &BSplineCurve,
        t: f64,
        across: Vector,
        tol: Tolerances,
    ) -> OgeomResult<bool> {
        let p = curve.point_at(t, tol)?;
        // The trim is read at a chord of ten confusions, and the probe
        // steps a hundredth of the edge's parameter speed off the section,
        // well clear of the band the trim's chords leave uncertain.
        let deflection = Deflection {
            chord: 10.0 * tol.confusion(),
            ..Deflection::for_tolerances(tol)
        };
        let step = (curve.d1_at(t, tol)?.magnitude() * 1e-2)
            .max(1000.0 * tol.confusion())
            .max(10.0 * (self.reach + deflection.chord));
        let mut sides = [false; 2];
        for (k, sign) in [1.0, -1.0].into_iter().enumerate() {
            let off = p + across * (sign * step);
            let found = project_on_surface(self.surface, self.local.apply(off), 32, tol)?;
            let on = self.placement.apply(found.point);
            sides[k] = classify_on_face(model, self.face, on, deflection, tol)? == Containment::In;
        }
        match sides {
            [true, false] => Ok(true),
            [false, true] => Ok(false),
            _ => ogeom_bail!(
                Construction,
                "the face the loft is to be tangent to does not border the {} section",
                self.which
            ),
        }
    }
}

/// `curve` over `range`, the whole of it where `range` is its domain.
fn trimmed(curve: Curve, range: (f64, f64), tol: Tolerances) -> OgeomResult<Curve> {
    Ok(Curve::Trimmed(Box::new(TrimmedCurve::new(
        curve, range.0, range.1, tol,
    )?)))
}

/// The exact curves of a section's edges where they are the caller's own
/// edges, placed, each with its range: what [`Contact::borders`] matches
/// against the face's edges.
fn exact_curves(
    model: &Model,
    section: &Section,
    tol: Tolerances,
) -> OgeomResult<Vec<Option<Exact>>> {
    let mut out = Vec::with_capacity(section.edges.len());
    for piece in &section.edges {
        out.push(match &piece.edge {
            Some(edge) => {
                let (curve, range) = spine_curve_of(model, edge)?;
                Some((
                    curve.transformed(&edge.transform(model.datums())?, tol)?,
                    range,
                ))
            }
            None => None,
        });
    }
    Ok(out)
}

/// The Greville points of a knot vector: the means of each control
/// point's `degree` interior knots.
fn greville(knots: &KnotVector) -> Vec<f64> {
    let p = knots.degree();
    let k = knots.knots();
    let count = k.len() - p - 1;
    #[allow(clippy::cast_precision_loss)]
    let mean = |j: usize| k[j + 1..=j + p].iter().sum::<f64>() / p as f64;
    (0..count).map(mean).collect()
}

/// `curve` with a knot inserted at the middle of each of its spans: the
/// same curve over twice the spans.
fn halved(curve: &BSplineCurve, tol: Tolerances) -> OgeomResult<BSplineCurve> {
    let middles: Vec<f64> = curve
        .knots()
        .knots()
        .windows(2)
        .filter(|w| w[1] > w[0])
        .map(|w| 0.5 * (w[0] + w[1]))
        .collect();
    let mut knots = curve.knots().clone();
    let mut control = curve.control_points().to_vec();
    for m in middles {
        (knots, control) = ogeom_math::bspline::insert_knot(&knots, &control, m, 1, tol)?;
    }
    BSplineCurve::rational(knots, control)
}

/// The derivative across the sections that `condition` sets at `section`,
/// `neighbour` the section next to it; `None` for a free end.
fn end_vector(
    condition: LoftEnd,
    section: &Section,
    neighbour: &Section,
    length: f64,
    first: bool,
    tol: Tolerances,
) -> OgeomResult<Option<Vector>> {
    let which = if first { "first" } else { "last" };
    let (direction, magnitude) = match condition {
        LoftEnd::Free => return Ok(None),
        LoftEnd::Normal(magnitude) => {
            let Some(normal) = plane_normal(section, tol) else {
                ogeom_bail!(
                    Construction,
                    "a loft square to its {which} section needs that section planar"
                );
            };
            // The way the loft runs at this end: from the first section on
            // to its neighbour, from the last section's neighbour on to it.
            let forward = if first {
                centroid(neighbour) - centroid(section)
            } else {
                centroid(section) - centroid(neighbour)
            };
            (
                if normal.dot(forward) < 0.0 {
                    -normal
                } else {
                    normal
                },
                magnitude,
            )
        }
        LoftEnd::Direction(v) => {
            let magnitude = v.magnitude();
            if !magnitude.is_finite() || magnitude <= tol.confusion() {
                ogeom_bail!(
                    Construction,
                    "the {which} section's loft direction has no length"
                );
            }
            let unit = v / magnitude;
            if let Some(normal) = plane_normal(section, tol)
                && unit.dot(normal).abs() <= tol.angular()
            {
                ogeom_bail!(
                    Construction,
                    "the {which} section's loft direction lies in the section's plane; the skin \
                     would not leave it"
                );
            }
            (unit, magnitude)
        }
    };
    if !magnitude.is_finite() || magnitude <= 0.0 {
        ogeom_bail!(
            Construction,
            "the {which} section's loft condition has magnitude {magnitude}; it must be finite \
             and positive"
        );
    }
    Ok(Some(direction * (magnitude * length)))
}

/// The unit normal of the plane a section's control points lie in, or
/// `None` where they span no plane or leave it by more than the confusion.
fn plane_normal(section: &Section, tol: Tolerances) -> Option<Vector> {
    let points: Vec<Point> = section
        .edges
        .iter()
        .flat_map(|e| e.curve.control_points().iter().map(|w| w.point()))
        .collect();
    let c = centroid(section);
    // Newell's normal of the polygon through the control points, which
    // run round the section in order.
    let mut sum = Vector::new(0.0, 0.0, 0.0);
    for (i, p) in points.iter().enumerate() {
        let q = points[(i + 1) % points.len()];
        sum += (*p - c).cross(q - c);
    }
    let size = sum.magnitude();
    if size <= tol.confusion() * tol.confusion() {
        return None;
    }
    let normal = sum / size;
    points
        .iter()
        .all(|p| (*p - c).dot(normal).abs() <= tol.confusion())
        .then_some(normal)
}

/// The mean of a section's control points.
fn centroid(section: &Section) -> Point {
    let mut sum = Vector::new(0.0, 0.0, 0.0);
    let mut count = 0.0;
    for e in &section.edges {
        for w in e.curve.control_points() {
            sum += w.point() - Point::ORIGIN;
            count += 1.0;
        }
    }
    Point::ORIGIN + sum / count
}

/// The rows interpolated across at `params` as [`super::interpolated`]
/// does, with the first derivative across set at each column to `start`'s
/// vector for it at the first row and `end`'s at the last where given: cubic from four conditions up, over
/// knots averaged from the parameters with each end's repeated once for
/// its derivative. Each derivative row is homogeneous, the vector scaled
/// by its column's weight at that end and the weight's own derivative
/// naught, so the rational skin's derivative there is the vector itself.
fn interpolated_with_ends(
    rows: &[Vec<Weighted<Point>>],
    params: &[f64],
    start: Option<&[Vector]>,
    end: Option<&[Vector]>,
    tol: Tolerances,
) -> OgeomResult<(KnotVector, Vec<Vec<Weighted<Point>>>)> {
    let n = rows.len();
    let count = n + usize::from(start.is_some()) + usize::from(end.is_some());
    let degree = (count - 1).min(3);
    let mut repeated = Vec::with_capacity(count);
    repeated.push(params[0]);
    if start.is_some() {
        repeated.push(params[0]);
    }
    repeated.extend_from_slice(&params[1..n - 1]);
    if end.is_some() {
        repeated.push(params[n - 1]);
    }
    repeated.push(params[n - 1]);
    let mut values = Vec::with_capacity(count + degree + 1);
    values.extend(core::iter::repeat_n(params[0], degree + 1));
    #[allow(clippy::cast_precision_loss)]
    for j in 1..count - degree {
        values.push(repeated[j..j + degree].iter().sum::<f64>() / degree as f64);
    }
    values.extend(core::iter::repeat_n(params[n - 1], degree + 1));
    let knots = KnotVector::new(values.clone(), degree)?;

    #[allow(clippy::cast_precision_loss)]
    let p = degree as f64;
    let mut matrix: Vec<Vec<f64>> = Vec::with_capacity(count);
    let mut right: Vec<Vec<Weighted<Point>>> = Vec::with_capacity(count);
    let derivative_row = |d: &[Vector], at: &[Weighted<Point>]| -> Vec<Weighted<Point>> {
        at.iter()
            .zip(d)
            .map(|(w, d)| Weighted {
                scaled: Point::new(d.x * w.weight, d.y * w.weight, d.z * w.weight),
                weight: 0.0,
            })
            .collect()
    };
    for (k, v) in params.iter().enumerate() {
        let mut line = vec![0.0; count];
        let span = knots.span(*v, tol)?;
        for (b, j) in knots.basis(span, *v).iter().zip(span - degree..=span) {
            line[j] = *b;
        }
        matrix.push(line);
        right.push(rows[k].clone());
    }
    if let Some(d) = start {
        // A clamped spline leaves its first control point along
        // p / u[p + 1] times the first leg of its polygon.
        let mut line = vec![0.0; count];
        let f = p / (values[degree + 1] - values[0]);
        line[0] = -f;
        line[1] = f;
        matrix.push(line);
        right.push(derivative_row(d, &rows[0]));
    }
    if let Some(d) = end {
        let mut line = vec![0.0; count];
        let f = p / (values[count + degree] - values[count - 1]);
        line[count - 2] = -f;
        line[count - 1] = f;
        matrix.push(line);
        right.push(derivative_row(d, &rows[n - 1]));
    }
    let inverse = inverted(matrix)?;
    Ok((knots, combined(&inverse, &right)))
}
