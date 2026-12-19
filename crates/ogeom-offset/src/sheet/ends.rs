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
use ogeom_math::bspline::{Blend, elevate_degree, insert_knot};
use ogeom_math::{KnotVector, Point, Transform, Vector, Weighted};
use ogeom_mesh::Deflection;
use ogeom_topo::{Model, NodeData, Orientation, Shape, ShapeType, explore_unique};

use super::bounded::{
    Bounded, Grid, Point4, Scaled, breaks, crossed, dot, dotted, leaning, numerator, pieces,
    segment, standard,
};
use super::clear::{self, Meeting};
use super::fold::{self, Verdict};
use super::guided::{Curving, Rail, Tangency};
use super::hold::{self, Field, Hold};
use super::{
    Net, Placements, Section, combined, interpolated, inverted, make_loft_surface,
    make_sweep_surface, matched_sections, placed_section, read_section, record_edges,
    section_chord, sheet, surface_of, sweep_built, sweep_motions, swept_skin, unit_params,
};
use crate::sweep::{PipeLaw, spine_curve_of};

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
    /// Tangent to `face` as [`LoftContact::Tangent`] is, and curving as
    /// it does across the section: the skin's normal curvature in the
    /// direction it leaves the section along is the face's in that
    /// direction (G2).
    ///
    /// Built only where that holds by construction: on a plane; on a
    /// cylinder or a cone met along one circle about its axis, leaving
    /// along the axis or the rulings, where the face does not curve; on a
    /// sphere met along one circle; and on a torus met along one circle
    /// about its axis, leaving along the tube. Refused by name elsewhere,
    /// as is a section edge cut or placed apart from the caller's edge,
    /// which keeps no exact curve to show it on such a circle. Through
    /// guides the caller's circle is read with its placement, and only a
    /// plane, a cylinder or a cone is supported, as
    /// [`make_guided_loft_surface_with_contacts`] describes.
    ///
    /// The skin's second derivative across the section is set at each
    /// column of control points, as the first is for a tangent end, by
    /// interpolating at the section's Greville sites. In each of those
    /// cases the derivative wanted is zero or a constant times an affine
    /// image of the section's point: toward a sphere's centre over its
    /// radius squared, or toward a torus's tube centre over the tube's
    /// radius squared, which on a circle about the axis is the point
    /// scaled about the axis and moved along it by a constant; times the
    /// slope's length squared. That length is the magnitude's scale all
    /// round the one circle: the slope is the face's own direction across
    /// the section, square to it in the face's tangent plane, and where
    /// two edges of the circle meet their directions agree, so the mitre
    /// a corner takes is that same direction and leans nothing. The
    /// section is the rational blend of its control
    /// points, so columns that are the same image of the control points
    /// blend to the wanted derivative at every point of it, and being
    /// right at the sites they are those columns. The skin therefore holds
    /// the face's normal curvature across the whole section, not only at
    /// the sites, and with the face's tangent plane along it, its second
    /// fundamental form there is the face's.
    Curvature {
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
/// spans' middles, until the skin's derivative is proved to lie in the
/// face's tangent plane within a microradian all along each section edge.
/// The proof bounds the angle over every knot span in Bernstein form,
/// splitting a span until the bound settles it: against the gradient of
/// the face's implicit equation on a plane, cylinder, cone, sphere or
/// torus, and on any other face against its exact spline form's normal
/// at points of it within a confusion of the section.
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
/// face has no exact spline form (an offset of a free-form surface), if
/// the skin cannot be held to the face's tangent plane within a
/// microradian or cannot be shown to be, if a wall runs backwards across itself (an edge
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
    let start_face = Contact::of(
        model,
        start,
        &read[0],
        &read[1],
        length,
        At {
            first: true,
            op: "loft",
        },
        tol,
    )?;
    let end_face = Contact::of(
        model,
        end,
        &read[n - 1],
        &read[n - 2],
        length,
        At {
            first: false,
            op: "loft",
        },
        tol,
    )?;
    let params = unit_params(&chords);
    let count = read[0].edges.len();
    let reads_face = |c: &LoftContact| {
        matches!(
            c,
            LoftContact::Tangent { .. } | LoftContact::Curvature { .. }
        )
    };
    let tangent = reads_face(start) || reads_face(end);
    let start_exact = exact_curves(model, &read[0], tol)?;
    let end_exact = exact_curves(model, &read[n - 1], tol)?;
    start_face.borders(model, &read[0], &start_exact, tol)?;
    end_face.borders(model, &read[n - 1], &end_exact, tol)?;
    start_face.curves_exactly(&start_exact, tol)?;
    end_face.curves_exactly(&end_exact, tol)?;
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
            if held(&at_start, &at_end, ("loft", "section", e), refined)? {
                let derivatives = |c: Columns| (c.vectors, c.second);
                break (at_start.map(derivatives), at_end.map(derivatives));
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
        fn given(c: &Option<(Vec<Vector>, Option<Vec<Vector>>)>) -> Option<EndDerivatives<'_>> {
            c.as_ref()
                .map(|(first, second)| (first.as_slice(), second.as_deref()))
        }
        let (v_knots, net) = interpolated_with_ends(
            &rows,
            &params,
            given(&start_columns),
            given(&end_columns),
            tol,
        )?;
        let u_knots = read[0].edges[e].curve.knots();
        let skin = surface_of(u_knots, v_knots.clone(), &net, tol)?;
        if tangent {
            let (free_knots, free_net) = interpolated(&rows, &params, tol)?;
            let free = surface_of(u_knots, free_knots.clone(), &free_net, tol)?;
            let skins = (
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
            );
            runs_forward(skins.0, skins.1, Fold::Along, e, "loft", tol)?;
        }
        surfaces.push(vec![skin]);
    }
    let (shape, faces) = sheet(model, &read, &surfaces, &[(0, n - 1)], false, false, tol)?;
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
    record_edges(&mut history, &read, &[(0, n - 1)], &faces);
    Ok(Built { shape, history })
}

/// [`make_loft_surface_with_contacts`] through `guides`: the guided loft
/// of [`make_loft_surface`], its skin leaving its first section, or
/// arriving at its last, along the end conditions.
///
/// The skin contains its guides, so at a conditioned end its slope at
/// each guide's crossing is the guide's own: each guide must leave the
/// section along the condition there (square to the section's plane,
/// along the given direction, or along the face's direction across the
/// section, the corner's mitre where the guide runs through a corner),
/// and the skin's speed across the section is the guides' own, blended
/// between them. A magnitude other than one, which would set that speed
/// too, is refused by name.
///
/// Built as the guided loft's Gordon sum with a Hermite interpolation
/// across the sections: each section's function leaves the end level, one
/// more function carries the slope, and each guide's departure is taken
/// from its crossings and its own slope at the end, so it leaves the end
/// level too. The skin's slope across the end section is then, at every
/// point of it, the condition's direction there times the blended speed,
/// so it is along the condition exactly where the condition's direction
/// is exact: always square to the plane or along the direction, and for
/// a tangent end wherever [`make_loft_surface_with_contacts`] holds it
/// exactly, with the same refinement and proof elsewhere (a positive
/// speed does not turn the slope). The sections stay exact and the guides
/// are followed as [`make_loft_surface`] follows them.
///
/// A [`LoftContact::Curvature`] end is built on a plane, and on a
/// cylinder or a cone met along one circle about its axis and left along
/// the axis or the rulings: faces that do not curve across the section.
/// Its condition is that the skin's second derivative across the section
/// has no part along the face's normal, its tangent end's slope lying in
/// the face's tangent plane already. The skin's second derivative across
/// the end at each guide is the guide's own at its crossing less its part
/// along the normal, so each guide must leave the section curving within
/// the face's tangent plane, that part too small to move the skin a
/// confusion off the guide. The Hermite interpolation takes a second
/// derivative row too: each section's function and each guide's departure
/// leave the end level to second order, and one more function carries the
/// row. On a plane the row is the guides' second derivatives
/// (homogeneous, their part off the plane taken out) blended between them
/// by the functions that interpolate across the guides; a blend of vectors
/// in the plane is in it. On a cylinder or a cone the tangent plane turns
/// along the section, so the row is the section's homogeneous point, the
/// circle's tangent and the axis or the ruling through the point, each a
/// field linear in the section's homogeneous points, times scalars blended
/// between the guides; the section's own point leaves the second derivative
/// across in the plane its other two span. Either way the skin's normal
/// curvature across the section is zero at every point of it, between the
/// guides as on them. A sphere or a torus, which curves across the
/// section, is refused by name.
///
/// # Errors
///
/// As [`make_loft_surface`] with guides and
/// [`make_loft_surface_with_contacts`];
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction), by
/// name, if a condition's magnitude is not one, if an end is to hold the
/// curvature of a sphere or a torus, if a guide does not leave a
/// conditioned end along the condition, if a guide leaves a curvature end
/// curving off the face's tangent plane, or if the blended speed cannot be
/// shown to stay positive along the section.
pub fn make_guided_loft_surface_with_contacts(
    model: &mut Model,
    sections: &[Shape],
    guides: &[Shape],
    start: &LoftContact,
    end: &LoftContact,
    tol: Tolerances,
) -> OgeomResult<Built> {
    if guides.is_empty() {
        return make_loft_surface_with_contacts(model, sections, start, end, tol);
    }
    for (contact, which) in [(start, "first"), (end, "last")] {
        let magnitude = match contact {
            LoftContact::End(LoftEnd::Free) => continue,
            LoftContact::End(LoftEnd::Normal(m))
            | LoftContact::Tangent { magnitude: m, .. }
            | LoftContact::Curvature { magnitude: m, .. } => *m,
            LoftContact::End(LoftEnd::Direction(v)) => v.magnitude(),
        };
        // One as the caller states it: a unit vector's length or a typed
        // one, within a few thousand roundings of it. Not a tolerance on
        // the geometry; any other magnitude is asking for a speed the
        // guides already set.
        if (magnitude - 1.0).abs() > 1e-12 {
            ogeom_bail!(
                Construction,
                "the {which} section's loft end has magnitude {magnitude}; through guides the \
                 skin's speed at its end is the guides' own, so the magnitude must be one"
            );
        }
    }
    let mut conditions = GuidedEnds {
        start,
        end,
        read: Vec::new(),
        corners: Vec::new(),
    };
    super::guided::guided_loft_with_ends(
        model,
        sections,
        false,
        guides,
        false,
        Some(&mut conditions),
        None,
        tol,
    )
}

/// A guided loft's end conditions, read against its end sections: each
/// end's condition, and the slopes it sets at its section's corners.
struct GuidedEnds<'c> {
    start: &'c LoftContact,
    end: &'c LoftContact,
    read: Vec<Contact>,
    corners: Vec<Vec<Ends>>,
}

impl super::guided::EndConditions for GuidedEnds<'_> {
    fn read(&mut self, model: &Model, sections: &[Section], tol: Tolerances) -> OgeomResult<()> {
        let n = sections.len();
        let mut length = 0.0;
        for k in 0..n - 1 {
            length += section_chord(&sections[k], &sections[k + 1], k, tol)?;
        }
        self.read.clear();
        for (contact, first) in [(self.start, true), (self.end, false)] {
            let (k, neighbour) = if first { (0, 1) } else { (n - 1, n - 2) };
            let section = &sections[k];
            let condition = Contact::of(
                model,
                contact,
                section,
                &sections[neighbour],
                length,
                At { first, op: "loft" },
                tol,
            )?;
            if let Contact::Tangent {
                bend: Some(Bend::Sphere { .. } | Bend::Torus { .. }),
                which,
                ..
            } = &condition
            {
                ogeom_bail!(
                    Construction,
                    "the {which} section's loft end is to hold the curvature of a sphere or a \
                     torus, which curves across the section; through guides a curvature end is \
                     built only on a plane, a cylinder or a cone, where the face does not curve \
                     across the section"
                );
            }
            // Guided sections still span their source edges here, before
            // re-seaming or pacing. A placed edge cannot bound the sheet
            // itself, but its placed circle proves the axial contact.
            let exact = if matches!(
                condition,
                Contact::Tangent {
                    bend: Some(Bend::Axial { .. }),
                    ..
                }
            ) {
                placed_curves(model, section.edges.iter().map(|e| &e.source), tol)?
            } else {
                exact_curves(model, section, tol)?
            };
            condition.borders(model, section, &exact, tol)?;
            condition.curves_exactly(&exact, tol)?;
            if matches!(condition, Contact::Tangent { .. }) {
                stands_still(core::slice::from_ref(section), tol)?;
            }
            self.read.push(condition);
        }
        Ok(())
    }

    fn corners(&mut self, model: &Model, sections: &[Section], tol: Tolerances) -> OgeomResult<()> {
        let n = sections.len();
        self.corners.clear();
        for (condition, k) in self.read.iter().zip([0, n - 1]) {
            self.corners
                .push(condition.corners(model, &sections[k], tol)?);
        }
        Ok(())
    }

    fn columns(
        &self,
        model: &Model,
        first: bool,
        e: usize,
        curve: &BSplineCurve,
        tol: Tolerances,
    ) -> OgeomResult<Option<(BSplineCurve, Vec<Vector>)>> {
        let end = usize::from(!first);
        let (Some(condition), Some(corners)) = (self.read.get(end), self.corners.get(end)) else {
            return Ok(None);
        };
        let mut curve = curve.clone();
        let mut refined = 0;
        loop {
            let Some(columns) = condition.columns(model, &curve, corners[e], tol)? else {
                return Ok(None);
            };
            let columns = Some(columns);
            if held(&columns, &None, ("loft", "section", e), refined)? {
                return Ok(columns.map(|c| (curve, c.vectors)));
            }
            refined += 1;
            curve = halved(&curve, tol)?;
        }
    }

    /// A tangent end's direction is proved within [`TANGENT_HOLD`] of the
    /// face's tangent plane where it is not exact, so a guide is read
    /// against it to that; a direction or a section's normal is exact, read
    /// to the angular tolerance.
    fn lean(&self, first: bool, tol: Tolerances) -> f64 {
        match self.read.get(usize::from(!first)) {
            Some(Contact::Tangent { .. }) => TANGENT_HOLD,
            _ => tol.angular(),
        }
    }

    fn guarded(&self) -> bool {
        self.read
            .iter()
            .any(|c| matches!(c, Contact::Tangent { .. }))
    }

    fn curving(&self, first: bool) -> Option<Curving> {
        match self.read.get(usize::from(!first)) {
            Some(Contact::Tangent {
                bend: Some(bend), ..
            }) => match *bend {
                Bend::Flat(plane) => Some(Curving::Flat(plane)),
                Bend::Axial { axis, apex } => Some(Curving::Axial { axis, apex }),
                Bend::Sphere { .. } | Bend::Torus { .. } => None,
            },
            _ => None,
        }
    }

    fn runs_forward(
        &self,
        e: usize,
        skin: &super::guided::Patch,
        free: &super::guided::Patch,
        tol: Tolerances,
    ) -> OgeomResult<()> {
        fn view(p: &super::guided::Patch) -> Skin<'_> {
            Skin {
                surface: &p.surface,
                u: &p.u,
                v: &p.v,
                net: &p.net,
            }
        }
        runs_forward(view(skin), view(free), Fold::Along, e, "loft", tol)
    }

    fn clear(
        &self,
        surfaces: &[Vec<BSplineSurface>],
        closed: bool,
        tol: Tolerances,
    ) -> OgeomResult<()> {
        refuse_meeting(surfaces, closed, "loft", tol)
    }
}

/// How a guided loft meets a face along one of its side rails.
#[derive(Debug, Clone, PartialEq, Default)]
#[non_exhaustive]
pub enum RailContact {
    /// No condition: the skin's interpolation chooses its own slope.
    #[default]
    Free,
    /// Tangent to this face, whose boundary holds the guide: the skin's
    /// slope across the rail lies in the face's tangent plane at every
    /// point of the rail, the sections setting its speed.
    Tangent(Shape),
    /// Tangent to this face as [`RailContact::Tangent`] is, and curving
    /// as it does across the rail (G2).
    Curvature(Shape),
}

/// [`make_guided_loft_surface_with_contacts`] holding conditions along
/// its side rails too: `rails[0]` along the first guide, the one through
/// every section's first point, and `rails[1]` along the last, through
/// every section's last point. Sections must be open. Where a rail holds
/// a condition, `start` and `end` must both be [`LoftEnd::Free`]: an end
/// section meets each side rail at a corner of the skin, where the two
/// conditions would need a matching twist, which is not built.
///
/// A [`RailContact::Tangent`] rail holds the skin tangent to its face
/// along the guide, which the face's boundary must hold: the skin's slope
/// across the rail (along the sections) lies in the face's tangent plane
/// at every point of the rail, between the sections as on them, pointing
/// away from the face's material at the first guide and into it at the
/// last. Built on a plane, a cylinder, a cone and a sphere. The fields
/// that hold it are read at the guide's own points, which the face's
/// boundary holds to within the face's tolerance: on a plane, a cylinder
/// or a sphere the tangent plane there is the one at the foot on the
/// face, on a cone it may tilt by that tolerance over the distance to the
/// apex. A [`RailContact::Curvature`] rail holds the face's normal
/// curvature across the rail too, built where the face does not curve
/// across: on a plane, and on a cylinder or a cone with the sections
/// crossing the rail along the axis or the rulings. A rail's speed
/// across is the sections', so it takes no magnitude.
///
/// Built as the Gordon sum with a Hermite interpolation across the
/// guides: each guide's function leaves a conditioned rail level, and one
/// more function carries a slope row along the rail, `alpha (A, W) +
/// sum s_m e_m`, `(A, W)` the guide's homogeneous point and `e_m` fields
/// linear in it that span the face's tangent plane at every point of it
/// (a plane's two axes; round a cylinder's or a cone's axis and along it
/// or the ruling; a sphere's three rotations). The scalars are blended
/// across the sections from each section's own slope where it crosses
/// the rail. The row's departure from the sections' own slopes is carried
/// by that function, so the skin's slope across the rail is the row at
/// every point, in the tangent plane. A curvature rail adds a second
/// derivative row of the same form. Each section must cross the rail
/// within the face's tangent plane (and, for curvature, curving within
/// it, along the axis or the rulings on a cylinder or a cone): the parts
/// off it are taken out, and together, over both rails and both rows,
/// must move the skin no more than a confusion off the section. The
/// sections are held within that bound and the guides followed as
/// [`make_loft_surface`] follows them, both proved on the finished net
/// within ten confusions.
///
/// The skin is shown not to turn over the rail: the determinant of the
/// face's normal, the rail's tangent and the slope across, a polynomial
/// on the skin's net along the rail, is proved of one sign by its
/// Bernstein coefficients with their rounding bounded, refined. Each
/// section is read leaving the face's material at the first guide, or
/// reaching into it at the last, where it crosses the rail.
///
/// With both rails free this is
/// [`make_guided_loft_surface_with_contacts`]. Sections are open, so no
/// solid is closed from such a loft.
///
/// # Errors
///
/// As [`make_guided_loft_surface_with_contacts`];
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction), by
/// name, if a rail condition is given with no guides, with closed
/// sections, with an end condition other than [`LoftEnd::Free`], or where
/// no guide runs through the sections' first or last points; if its face
/// is a torus or has no fields linear in the point (a free-form or offset
/// face), or a sphere for curvature; if the face does not border the
/// guide along its whole length; if a section crosses the rail square to
/// the face, along the rail, into the face's material at the first guide
/// (out of it at the last), or off the face's tangent plane by more than
/// the bound above; if a curvature rail on a cylinder or a cone is
/// crossed off the axis or the rulings by more; if a crossing is within a
/// confusion of a cylinder's or a cone's axis or apex; if the skin's slope
/// across the rail cannot be shown to stay on one side of it.
pub fn make_guided_loft_surface_with_rails(
    model: &mut Model,
    sections: &[Shape],
    guides: &[Shape],
    start: &LoftContact,
    end: &LoftContact,
    rails: [&RailContact; 2],
    tol: Tolerances,
) -> OgeomResult<Built> {
    let free = LoftContact::End(LoftEnd::Free);
    if rails.iter().all(|r| **r == RailContact::Free) {
        return make_guided_loft_surface_with_contacts(model, sections, guides, start, end, tol);
    }
    if guides.is_empty() {
        ogeom_bail!(
            Construction,
            "a loft with a rail condition needs guides, the rails the conditions hold along"
        );
    }
    if *start != free || *end != free {
        ogeom_bail!(
            Construction,
            "a guided loft holding both an end condition and a rail condition meets them at a \
             corner of its skin, where an end section meets a side rail and the two need a \
             matching twist; that is not built, so give one or the other"
        );
    }
    let conditions = GuidedRails { rails };
    super::guided::guided_loft_with_ends(
        model,
        sections,
        false,
        guides,
        false,
        None,
        Some(&conditions),
        tol,
    )
}

/// A guided loft's rail conditions, the first guide's and the last's.
struct GuidedRails<'c> {
    rails: [&'c RailContact; 2],
}

impl super::guided::RailConditions for GuidedRails<'_> {
    fn asked(&self, start: bool) -> bool {
        *self.rails[usize::from(!start)] != RailContact::Free
    }

    fn read(
        &self,
        model: &Model,
        start: bool,
        name: usize,
        guide: &Section,
        sections: &[Section],
        tol: Tolerances,
    ) -> OgeomResult<Rail> {
        use ogeom_geom::SurfaceGeometry as S;
        let which = if start { "first" } else { "last" };
        let (face, curving) = match self.rails[usize::from(!start)] {
            RailContact::Tangent(face) => (face, false),
            RailContact::Curvature(face) => (face, true),
            RailContact::Free => ogeom_bail!(
                Construction,
                "the {which} guide's rail condition reads no face"
            ),
        };
        if model.kind_of(face)? != ShapeType::Face {
            ogeom_bail!(
                Construction,
                "the {which} guide's rail condition is to be tangent to a shape that is not a \
                 face"
            );
        }
        let reader = FaceReader::of(model, face, which, "loft")?.meeting("guide");
        let placement = &reader.placement;
        let tangency = match reader.surface {
            S::Plane(p) => Tangency::Flat(p.plane().transformed(placement, tol)?),
            S::Cylinder(c) => Tangency::Axial {
                axis: c.cylinder().transformed(placement, tol)?.axis(),
                apex: None,
            },
            S::Cone(c) => {
                let cone = c.cone().transformed(placement, tol)?;
                Tangency::Axial {
                    axis: cone.axis(),
                    apex: Some(cone.apex()),
                }
            }
            S::Sphere(s) => Tangency::Round {
                centre: s.sphere().transformed(placement, tol)?.centre(),
            },
            S::Torus(_) => ogeom_bail!(
                Construction,
                "the {which} guide's rail condition is on a torus, whose tangent plane no field \
                 linear in the point spans; a rail condition is built on a plane, a cylinder, a \
                 cone or a sphere"
            ),
            _ => ogeom_bail!(
                Construction,
                "the {which} guide's rail condition is on a face that is not a plane, cylinder, \
                 cone or sphere, whose tangent plane has no exact fields to hold the skin's \
                 slope in; a rail condition is built on those only"
            ),
        };
        if curving && matches!(tangency, Tangency::Round { .. }) {
            ogeom_bail!(
                Construction,
                "the {which} guide's rail condition is to hold the curvature of a sphere, which \
                 curves across the rail; a curvature rail is built only on a plane, a cylinder \
                 or a cone, where the face does not curve across"
            );
        }
        let exact = exact_curves(model, guide, tol)?;
        let sides = borders(model, &reader, guide, &exact, tol)?;
        // Each section leaves the face's material at the first guide and
        // reaches into it at the last, read where it crosses the rail
        // along its own direction there, in the face's tangent plane.
        for (k, section) in sections.iter().enumerate() {
            let (curve, t) = if start {
                (&section.edges[0].curve, 0.0)
            } else {
                (&section.edges[section.edges.len() - 1].curve, 1.0)
            };
            let p = curve.point_at(t, tol)?;
            let d = curve.d1_at(t, tol)?;
            // A crossing the kernel cannot tell from a cylinder's axis or a
            // cone's apex meets the face where it has no tangent plane.
            if let Tangency::Axial { axis, apex } = tangency {
                let off_axis = axis.direction.vector().cross(p - axis.location).magnitude();
                let off_apex = apex.map_or(f64::INFINITY, |k| p.distance(k));
                if off_axis < tol.confusion() || off_apex < tol.confusion() {
                    ogeom_bail!(
                        Construction,
                        "guide {name} meets its face's axis or apex where section {k} crosses \
                         it, at {p:?}, where the face has no tangent plane to hold the skin's \
                         slope in"
                    );
                }
            }
            let n = reader.normal(p, tol)?;
            let flat = d - n * n.dot(d);
            let size = flat.magnitude();
            if size <= tol.angular() * d.magnitude() || size <= 0.0 {
                ogeom_bail!(
                    Construction,
                    "section {k} crosses the {which} guide (guide {name}) square to the face its \
                     rail condition is tangent to"
                );
            }
            let into = crosses_into(&reader, guide, &sides, p, flat / size, tol)?;
            if into == start {
                let (way, wanted) = if start {
                    ("leaves the first guide into", "away from")
                } else {
                    ("reaches the last guide from inside", "into")
                };
                ogeom_bail!(
                    Construction,
                    "section {k} {way} the face's material at {p:?}; along a rail condition the \
                     skin continues the face, leaving it {wanted} its material at the first \
                     guide and running into it at the last"
                );
            }
        }
        Ok(Rail {
            face: tangency,
            curving,
        })
    }
}

/// Whether `direction`, a unit vector in the face's tangent plane at `p`
/// where a section crosses `guide`, points to the side of the guide the
/// face's material lies on; `sides` is what [`borders`] read on each of
/// the guide's edges.
///
/// The side is read against the guide's own direction across at `p`, not
/// by probing the face there: [`borders`] has shown the face borders the
/// guide along its whole length with its material on the one side, so the
/// side holds at every point of the guide, its ends included, where a
/// probe stepping off a corner of the face would land on another edge of
/// its boundary. Refused by name where `direction` runs along the guide,
/// within an angular tolerance, so that neither side can be told.
fn crosses_into(
    reader: &FaceReader<'_>,
    guide: &Section,
    sides: &[bool],
    p: Point,
    direction: Vector,
    tol: Tolerances,
) -> OgeomResult<bool> {
    let mut near = (f64::INFINITY, 0, 0.0);
    for (e, piece) in guide.edges.iter().enumerate() {
        for i in 0..=64 {
            let t = f64::from(i) / 64.0;
            let d = piece.curve.point_at(t, tol)?.distance(p);
            if d < near.0 {
                near = (d, e, t);
            }
        }
    }
    let (_, e, guess) = near;
    let curve = &guide.edges[e].curve;
    let t = super::foot_on(curve, p, guess, tol)?;
    let (_, across) = reader.across(curve, t, tol)?;
    let lean = direction.dot(across);
    if lean.abs() <= tol.angular() {
        ogeom_bail!(
            Construction,
            "a section runs along the {} guide where it crosses it, at {p:?}, so which side \
             of the guide it leaves to cannot be read",
            reader.which
        );
    }
    Ok((lean > 0.0) == sides[e])
}

/// Refuse by name a skin whose walls meet, or come so near each other
/// that [`clear::meeting`] cannot show them apart.
fn refuse_meeting(
    surfaces: &[Vec<BSplineSurface>],
    closed: bool,
    op: &'static str,
    tol: Tolerances,
) -> OgeomResult<()> {
    // A sweep's rigid part may pass through itself on its own; the
    // message does not blame the end conditions for it.
    let whose = if op == "sweep" {
        "the sweep's skin (its run-ins or the rigid sweep they join)"
    } else {
        "the loft's skin, held to its end conditions,"
    };
    match clear::meeting(surfaces, closed, tol)? {
        None => Ok(()),
        Some(Meeting::Crossing(at)) => ogeom_bail!(
            Construction,
            "{whose} passes through itself at {at:?}: two of its walls collide (a slot or \
             notch narrower than the walls lean in over, or a spine turning back on itself); \
             lower the magnitude or widen the opening"
        ),
        Some(Meeting::Unsure(at, apart)) => ogeom_bail!(
            Construction,
            "{whose} cannot be shown not to pass through itself near {at:?}: two walls come \
             within {apart:e} of each other there; lower the magnitude or widen the opening"
        ),
        Some(Meeting::Unjoined(at)) => ogeom_bail!(
            Construction,
            "{whose} cannot be shown not to pass through itself: two of its faces do not \
             share their edge near {at:?} as one curve, so they cannot be read as one surface"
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

/// Which way [`runs_forward`] reads a skin: along its sections, where a
/// fold is an edge running backwards, or across them, where it is the
/// skin running back against the way it is lofted or swept. Across, the
/// row a run-in leaves its condition on, if the skin reaches it, may read
/// a hair below zero ([`fold::read`]).
#[derive(Clone, Copy)]
enum Fold {
    Along,
    Across(Option<fold::Row>),
}

/// How many times [`runs_forward`] quarters a patch it cannot certify
/// before it refuses the loft as uncertified.
const FOLD_DEPTH: usize = 8;

/// [`make_sweep_surface`] meeting its first section as `start` asks and
/// its far section as `end` asks: the skin leaves the profile, or arrives
/// at the far copy, along the condition's slope, and runs in to the rigid
/// sweep over a stretch of the spine, the run-in.
///
/// The magnitude sets the run-in's length as a fraction of the spine's,
/// taken to a spine vertex within ten confusions of one:
/// [`LoftEnd::Normal`]'s and [`LoftContact::Tangent`]'s magnitude, and
/// [`LoftEnd::Direction`]'s vector's length. The slope at the end section
/// is the condition's unit direction times the run-in's length: square to
/// the profile in the sense the spine runs there, along the vector, or
/// (tangent) the face's direction square
/// to the section in its tangent plane, away from the face's material at
/// the profile and into it at the far copy, solved at the section's
/// Greville points and refined as [`make_loft_surface_with_contacts`]
/// does, mitred at the profile's corners.
///
/// A run-in is a face of its own on each spine edge it covers: the rigid
/// sweep over its stretch plus a cubic Hermite correction across, in the
/// run-in's fraction `s` of its length along the spine, `h10(s) (d0 -
/// R_s(u, 0)) + h11(s) (d1 - R_s(u, 1))`. It vanishes on both end
/// copies and sets the derivative across to the condition's slope at the
/// end section and, at the joining copy, to the rigid sweep's derivative
/// across there times one ratio for all columns, so the run-in meets the
/// sweep C1 after a linear change of its parameter and they share their
/// tangent plane along it. The run-in follows the spine, turns included,
/// and departs from the rigid sweep only by the difference between the
/// condition's slope and the sweep's. Where it crosses a spine vertex at
/// which the rigid sweep's speed across jumps (a change of curvature), a
/// correction leaving the tangent plane there would crease the skin: the
/// angle between the tangent planes either side is bounded on every span
/// of the vertex's copy from Bernstein coefficients, halving spans as
/// needed, and a crease that cannot be kept within twice the rigid
/// sweep's own crease there (read at points of each piece) plus a
/// microradian is refused. With both ends free this is [`make_sweep_surface`].
///
/// # Errors
///
/// As [`make_sweep_surface`];
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction), by
/// name, if a magnitude is not finite and positive, a run-in is shorter
/// than ten confusions, the run-ins together leave under ten confusions
/// of the spine or no copy of the profile between them, a run-in creases
/// at a spine vertex it crosses, and for each
/// condition as [`make_loft_surface_with_contacts`] reads it: a
/// [`LoftEnd::Normal`] end on a profile that is not planar, a
/// [`LoftEnd::Direction`] in the profile's plane, a tangent face that is
/// not a face, that the end section strays from or does not border along
/// its whole length on one side, that cannot be held within a
/// microradian at the checked points, or with a corner sharper than about
/// 11.5 degrees. A run-in whose slices run backwards (the profile pinched
/// through itself), that runs back against the spine, or whose walls pass
/// through themselves or the rigid sweep is refused, as for the loft.
pub fn make_sweep_surface_with_contacts(
    model: &mut Model,
    profile: &Shape,
    spine: &Shape,
    law: &PipeLaw<'_>,
    start: &LoftContact,
    end: &LoftContact,
    tol: Tolerances,
) -> OgeomResult<Built> {
    let reach = |contact: &LoftContact, which: &str| -> OgeomResult<Option<f64>> {
        let magnitude = match contact {
            LoftContact::End(LoftEnd::Free) => return Ok(None),
            LoftContact::End(LoftEnd::Normal(m)) | LoftContact::Tangent { magnitude: m, .. } => *m,
            LoftContact::End(LoftEnd::Direction(v)) => v.magnitude(),
            LoftContact::Curvature { .. } => ogeom_bail!(
                Construction,
                "the sweep's {which} end is to hold a face's curvature; a sweep's end takes \
                 tangency to a face, not curvature"
            ),
        };
        if !magnitude.is_finite() || magnitude <= 0.0 {
            ogeom_bail!(
                Construction,
                "the sweep's {which} condition has magnitude {magnitude}; it must be finite and \
                 positive"
            );
        }
        Ok(Some(magnitude))
    };
    let (at_start, at_end) = (reach(start, "start")?, reach(end, "end")?);
    if at_start.is_none() && at_end.is_none() {
        return make_sweep_surface(model, profile, spine, law, tol);
    }
    let (edge_lengths, heading) = spine_lengths(model, spine, tol)?;
    let length: f64 = edge_lengths.iter().sum();
    // A cut within ten confusions of a spine vertex is taken at the
    // vertex: nearer, it would leave a sliver of an edge to a piece.
    let vertices: Vec<f64> = edge_lengths
        .iter()
        .scan(0.0, |walked, l| {
            *walked += l;
            Some(*walked)
        })
        .collect();
    let snapped = |arc: f64| {
        vertices
            .iter()
            .copied()
            .find(|v| (v - arc).abs() <= 10.0 * tol.confusion())
            .unwrap_or(arc)
    };
    let (first_run, last_run) = (
        at_start.map_or(0.0, |m| snapped(m * length)),
        at_end.map_or(0.0, |m| length - snapped(length - m * length)),
    );
    if first_run + last_run >= length - 10.0 * tol.confusion() {
        ogeom_bail!(
            Construction,
            "the sweep's run-ins, {first_run} and {last_run} long, leave under ten confusions of \
             its {length} long spine to the rigid sweep"
        );
    }
    // A run-in under ten confusions would put its join within reach of
    // the spine's end, where the stations cannot tell the two apart.
    for (run, which) in [(at_start, first_run, "start"), (at_end, last_run, "end")]
        .into_iter()
        .filter_map(|(m, run, which)| m.map(|_| (run, which)))
    {
        if run < 10.0 * tol.confusion() {
            ogeom_bail!(
                Construction,
                "the sweep's {which} run-in is {run} long, under ten confusions ({}); raise \
                 its magnitude",
                10.0 * tol.confusion()
            );
        }
    }
    let run_ins = (
        at_start.map(|_| first_run),
        at_end.map(|_| length - last_run),
    );
    let target = tol.confusion() * 10.0;
    let mut section = read_section(model, profile, "sweep profile", tol)?;
    let placed = sweep_motions(model, spine, law, 1, run_ins, target, tol)?;
    apart(&placed, run_ins)?;
    let far_motion = placed.motions[placed.motions.len() - 1];
    let far = placed_section(&section, &far_motion, tol)?;
    // The way the sweep runs at each end is the spine's tangent there: a
    // copy of the end section moved along it stands in for the neighbour
    // a loft reads [`LoftEnd::Normal`]'s sense from.
    let ahead = Transform::translation(heading.0);
    let behind = Transform::translation(-heading.1);
    let start_face = match placed.joins.0 {
        Some(_) => Contact::of(
            model,
            start,
            &section,
            &placed_section(&section, &ahead, tol)?,
            length,
            At {
                first: true,
                op: "sweep",
            },
            tol,
        )?,
        None => Contact::Free,
    };
    let end_face = match placed.joins.1 {
        Some(_) => Contact::of(
            model,
            end,
            &far,
            &placed_section(&far, &behind, tol)?,
            length,
            At {
                first: false,
                op: "sweep",
            },
            tol,
        )?,
        None => Contact::Free,
    };
    start_face.borders(model, &section, &exact_curves(model, &section, tol)?, tol)?;
    let mut far_exact = exact_curves(model, &section, tol)?;
    for piece in far_exact.iter_mut().flatten() {
        piece.0 = piece.0.transformed(&far_motion, tol)?;
    }
    end_face.borders(model, &far, &far_exact, tol)?;
    let start_corners = start_face.corners(model, &section, tol)?;
    let end_corners = end_face.corners(model, &far, tol)?;
    let count = section.edges.len();
    let mut columns = Vec::with_capacity(count);
    for e in 0..count {
        let mut refined = 0;
        loop {
            let curve = &section.edges[e].curve;
            let at_start = start_face.columns(model, curve, start_corners[e], tol)?;
            let at_far = super::moved(curve, &far_motion, tol)?;
            let at_end = end_face.columns(model, &at_far, end_corners[e], tol)?;
            if held(&at_start, &at_end, ("sweep", "profile", e), refined)? {
                columns.push((at_start.map(|c| c.vectors), at_end.map(|c| c.vectors)));
                break;
            }
            refined += 1;
            section.edges[e].curve = halved(curve, tol)?;
        }
    }
    let motions = |model: &Model, density: usize| {
        let placed = sweep_motions(model, spine, law, density, run_ins, target, tol)?;
        apart(&placed, run_ins)?;
        Ok(placed)
    };
    let skin = swept_skin(model, &section, motions, target, tol)?;
    // The pieces each run-in covers: those before the start's joining copy
    // and those after the end's, pieces of the spine's own edges.
    let starting: Vec<usize> = match skin.joins.0 {
        Some(j) => (0..skin.spans.len())
            .filter(|&k| skin.spans[k].1 <= j)
            .collect(),
        None => Vec::new(),
    };
    let ending: Vec<usize> = match skin.joins.1 {
        Some(j) => (0..skin.spans.len())
            .filter(|&k| skin.spans[k].0 >= j)
            .collect(),
        None => Vec::new(),
    };
    if starting.len() + ending.len() >= skin.spans.len()
        || (at_start.is_some() && starting.is_empty())
        || (at_end.is_some() && ending.is_empty())
    {
        ogeom_bail!(
            Construction,
            "the sweep's run-ins leave no copy of the profile to the rigid sweep between them"
        );
    }
    let mut surfaces = skin.surfaces.clone();
    let mut sections = skin.sections.clone();
    for (e, (from_start, from_end)) in columns.iter().enumerate() {
        let u_knots = section.edges[e].curve.knots();
        let nets = &skin.nets[e];
        let mut runs = Vec::with_capacity(2);
        if let Some(slopes) = from_start {
            let after = starting[starting.len() - 1] + 1;
            runs.push((&starting, slopes.clone(), Some(after), None));
        }
        if let Some(slopes) = from_end {
            runs.push((&ending, slopes.clone(), None, Some(ending[0] - 1)));
        }
        for (pieces, slopes, after, before) in runs {
            // The run-in's fraction `s` runs over its pieces by the spine's
            // arc, a piece to a spine edge, the run-in's own length cut
            // from the edge it ends on; derivatives below are per unit of
            // `s`.
            let n = pieces.len();
            let (run, arcs): (f64, Vec<f64>) = if after.is_some() {
                let whole = &edge_lengths[..n - 1];
                let mut arcs = whole.to_vec();
                arcs.push(first_run - whole.iter().sum::<f64>());
                (first_run, arcs)
            } else {
                let whole = &edge_lengths[edge_lengths.len() + 1 - n..];
                let mut arcs = vec![last_run - whole.iter().sum::<f64>()];
                arcs.extend_from_slice(whole);
                (last_run, arcs)
            };
            if arcs.iter().any(|a| *a <= tol.confusion()) {
                ogeom_bail!(
                    Construction,
                    "the sweep's run-in does not fall into pieces along its spine's edges"
                );
            }
            let (first, last) = (pieces[0], pieces[n - 1]);
            let at_ends = (
                leaving(&nets[first].0, &nets[first].1, true, run / arcs[0]),
                leaving(&nets[last].0, &nets[last].1, false, run / arcs[n - 1]),
            );
            // Where the run-in joins the rigid sweep it takes the rigid
            // skin's derivative across there, scaled by one ratio for all
            // columns, the mean of the run-in's own pace to the sweep's:
            // the run-in then meets the sweep C1 after a linear change of
            // its parameter, so G1 along the whole joining copy.
            let paced = |rigid: Vec<Vector>, own: &[Vector]| -> Vec<Vector> {
                #[allow(clippy::cast_precision_loss)]
                let ratio = rigid
                    .iter()
                    .zip(own)
                    .map(|(r, o)| o.magnitude() / r.magnitude())
                    .sum::<f64>()
                    / rigid.len() as f64;
                rigid.iter().map(|r| *r * ratio).collect()
            };
            let (d0, d1) = match (after, before) {
                (Some(next), _) => {
                    let (v_knots, net) = &nets[next];
                    (slopes, paced(leaving(v_knots, net, true, 1.0), &at_ends.1))
                }
                (_, Some(previous)) => {
                    let (v_knots, net) = &nets[previous];
                    (paced(leaving(v_knots, net, false, 1.0), &at_ends.0), slopes)
                }
                _ => unreachable!("a run-in joins the rigid sweep at one end"),
            };
            let corrections: Vec<(Vector, Vector)> = (0..d0.len())
                .map(|i| (d0[i] - at_ends.0[i], d1[i] - at_ends.1[i]))
                .collect();
            let mut from = 0.0;
            // The previous piece's corrected and rigid surfaces, met at
            // the spine vertex between them.
            let mut before_vertex: Option<(Net, Net)> = None;
            for (piece, &k) in pieces.iter().enumerate() {
                let to = from + arcs[piece] / run;
                let (rigid, bent) = run_in_net(&nets[k], (from, to), &corrections, tol)?;
                from = to;
                let surface = surface_of(u_knots, bent.0.clone(), &bent.1, tol)?;
                let free = surface_of(u_knots, rigid.0.clone(), &rigid.1, tol)?;
                let skins = (
                    Skin {
                        surface: &surface,
                        u: u_knots,
                        v: &bent.0,
                        net: &bent.1,
                    },
                    Skin {
                        surface: &free,
                        u: u_knots,
                        v: &rigid.0,
                        net: &rigid.1,
                    },
                );
                runs_forward(skins.0, skins.1, Fold::Along, e, "sweep", tol)?;
                // The run-in leaves its condition on the first row of the
                // first piece or the last row of the last.
                let flush = match (after, before) {
                    (Some(_), _) if piece == 0 => Some(fold::Row::First),
                    (None, Some(_)) if piece + 1 == pieces.len() => Some(fold::Row::Last),
                    _ => None,
                };
                runs_forward(skins.0, skins.1, Fold::Across(flush), e, "sweep", tol)?;
                // At a spine vertex inside the run-in the rigid sweep is
                // G1 within its fit but its speed across can jump, as at a
                // change of curvature; the correction then creases the
                // skin wherever its derivative leaves the tangent plane.
                // A crease within twice the rigid sweep's own there, plus
                // a microradian, passes; [`crease`] proves it.
                if let Some((bent_before, rigid_before)) = before_vertex.take() {
                    let which = if after.is_some() { "start" } else { "end" };
                    match crease(u_knots, (&bent_before, &bent), (&rigid_before, &rigid)) {
                        None => {}
                        Some((at, angle, true)) => ogeom_bail!(
                            Construction,
                            "the sweep's {which} run-in creases where it crosses the spine's \
                             vertex near {at:?}: its wall on profile edge {e} turns by {angle} \
                             rad there, past twice the rigid sweep's own crease and a microradian; \
                             end the run-in before the vertex, or meet the face along the \
                             spine's own direction"
                        ),
                        Some((at, angle, false)) => ogeom_bail!(
                            Construction,
                            "the sweep's {which} run-in cannot be shown not to crease where it \
                             crosses the spine's vertex near {at:?}: its wall on profile edge \
                             {e} turns by {angle} rad there, too near twice the rigid sweep's \
                             own crease and a microradian to tell after {CREASE_DEPTH} halvings"
                        ),
                    }
                }
                if piece + 1 < pieces.len() {
                    before_vertex = Some((bent.clone(), rigid.clone()));
                }
                surfaces[e][k] = surface;
                // A copy between two pieces moves with the correction,
                // the pieces' shared edge.
                if piece + 1 < pieces.len() {
                    let row = bent.1[bent.1.len() - 1].clone();
                    sections[skin.spans[k].1].edges[e].curve =
                        BSplineCurve::rational(u_knots.clone(), row)?;
                }
            }
        }
    }
    let (shape, _) = sheet(model, &sections, &surfaces, &skin.spans, false, false, tol)?;
    refuse_meeting(&surfaces, section.closed, "sweep", tol)?;
    sweep_built(model, shape, profile, spine, law, target, tol)
}

/// How many times [`crease`] halves a span of the copy it cannot certify
/// before it refuses the run-in.
const CREASE_DEPTH: usize = 16;

/// Where a run-in's two pieces meet on the copy at a spine vertex,
/// whether they meet G1: the sine of the angle between their tangent
/// planes, bounded on every span of the copy and every piece the span is
/// halved into, against the rigid sweep's own crease there. A piece
/// passes where the run-in's bound is within twice the largest sine of
/// the rigid sweep's crease at the piece's ends, quarters and middle,
/// plus a microradian. The rigid sweep's crease there is read at points in
/// floating point: it sets the allowance, and what is proved is that the
/// run-in's sine stays under the allowance so read. Returns `None` where every piece
/// passes, and otherwise the point the first piece that cannot be made
/// to pass in [`CREASE_DEPTH`] halvings is centred on, the sine there, and
/// whether that sine itself is past the allowance (a crease) or only its
/// bound (one that cannot be ruled out).
///
/// The bound is a proof. With `T` the copy's derivative along itself and
/// `X`, `Y` the two pieces' derivatives across it,
/// `sin = |T| |det(T, X, Y)| / (|T x X| |T x Y|)`, unchanged by scaling
/// any of the three by a positive factor, so each is taken as its
/// homogeneous numerator, a polynomial on each span: `a_u w - a w_u` and
/// `a_v w - a w_v`. The determinant and `T` are bounded above by their
/// largest Bernstein coefficients, and `|T x X|`, `|T x Y|` below by the
/// smallest coefficient of their dot with `T x X` at the piece's middle,
/// unit, which must be positive for both: the pieces then also leave the
/// copy on one side, not folded back over each other. The coefficients
/// are formed from the nets, cut to the piece, with every rounding
/// bounded, and each is widened by its bound. The rigid sweep's crease
/// is read in floating point at points of the piece: it sets the
/// allowance, and is not part of the proof.
fn crease(
    u_knots: &KnotVector,
    (before, after): (&Net, &Net),
    (rigid_before, rigid_after): (&Net, &Net),
) -> Option<(Point, f64, bool)> {
    let bent = Seam::of(u_knots, before, after);
    let rigid = Seam::of(u_knots, rigid_before, rigid_after);
    let mut pieces: Vec<(usize, f64, f64, usize)> =
        (0..bent.spans.len()).map(|k| (k, 0.0, 1.0, 0)).collect();
    while let Some((k, s0, s1, depth)) = pieces.pop() {
        // The rigid sweep's own crease, read at points of the piece: never
        // more than its largest there, so the run-in's bound held under
        // it proves the run-in no worse than the rigid sweep.
        let allowed = [0.0, 0.25, 0.5, 0.75, 1.0]
            .iter()
            .map(|&x| rigid.sine(k, s0 + (s1 - s0) * x).1)
            .fold(0.0, f64::max);
        let allowance = 2.0 * allowed + 1e-6;
        if bent.bound(k, (s0, s1)).is_some_and(|b| b <= allowance) {
            continue;
        }
        if depth < CREASE_DEPTH {
            let mid = f64::midpoint(s0, s1);
            pieces.push((k, s0, mid, depth + 1));
            pieces.push((k, mid, s1, depth + 1));
            continue;
        }
        let mid = f64::midpoint(s0, s1);
        let (at, sine) = bent.sine(k, mid);
        return Some((at, sine.min(1.0).asin(), sine > allowance));
    }
    None
}

/// A copy shared by two pieces of a skin, cut into the Bezier spans of
/// its `u` knots: per span, the copy's homogeneous points, and the
/// differences across to the next copy inward on each side, in the sense
/// of `v`, carried with their rounding; and the same as floats, to read.
struct Seam {
    spans: Vec<SeamSpan>,
}

struct SeamSpan {
    copy: Vec<Point4>,
    before: Vec<Point4>,
    after: Vec<Point4>,
    a: Vec<Vector>,
    w: Vec<f64>,
    da: (Vec<Vector>, Vec<f64>),
    ea: (Vec<Vector>, Vec<f64>),
}

impl Seam {
    fn of(u_knots: &KnotVector, before: &Net, after: &Net) -> Self {
        let n = before.1.len();
        let exact = |h: &Weighted<Point>| -> Point4 {
            [h.scaled.x, h.scaled.y, h.scaled.z, h.weight].map(Bounded::exact)
        };
        let line =
            |row: &[Weighted<Point>]| -> Grid { row.iter().map(|h| vec![exact(h)]).collect() };
        let across = |from: &[Weighted<Point>], to: &[Weighted<Point>]| -> Grid {
            from.iter()
                .zip(to)
                .map(|(a, b)| {
                    let (a, b) = (exact(a), exact(b));
                    vec![core::array::from_fn(|c| b[c].sub(a[c]))]
                })
                .collect()
        };
        let cuts = breaks(u_knots, u_knots);
        let cut = |grid: Grid| -> Vec<Vec<Point4>> {
            pieces(u_knots, grid, &cuts)
                .into_iter()
                .map(|piece| piece.into_iter().map(|row| row[0]).collect())
                .collect()
        };
        let copies = cut(line(&before.1[n - 1]));
        let befores = cut(across(&before.1[n - 2], &before.1[n - 1]));
        let afters = cut(across(&after.1[0], &after.1[1]));
        let floats = |line: &[Point4]| -> (Vec<Vector>, Vec<f64>) {
            (
                line.iter()
                    .map(|p| Vector::new(p[0].v, p[1].v, p[2].v))
                    .collect(),
                line.iter().map(|p| p[3].v).collect(),
            )
        };
        let spans = copies
            .into_iter()
            .zip(befores)
            .zip(afters)
            .map(|((copy, before), after)| {
                let (a, w) = floats(&copy);
                SeamSpan {
                    da: floats(&before),
                    ea: floats(&after),
                    copy,
                    before,
                    after,
                    a,
                    w,
                }
            })
            .collect();
        Self { spans }
    }

    /// `T`, `X`, `Y` at `s` of span `k`, and the copy's point there, read
    /// in floating point.
    fn derivatives(&self, k: usize, s: f64) -> (Vector, Vector, Vector, Point) {
        let span = &self.spans[k];
        let (a, a_s) = bezier(&span.a, s);
        let (w, w_s) = bezier(&span.w, s);
        let (da, _) = bezier(&span.da.0, s);
        let (dw, _) = bezier(&span.da.1, s);
        let (ea, _) = bezier(&span.ea.0, s);
        let (ew, _) = bezier(&span.ea.1, s);
        (
            a_s * w - a * w_s,
            da * w - a * dw,
            ea * w - a * ew,
            Point::ORIGIN + a / w,
        )
    }

    /// The sine of the angle between the two tangent planes at `s` of span
    /// `k`, and the point.
    fn sine(&self, k: usize, s: f64) -> (Point, f64) {
        let (t, x, y, at) = self.derivatives(k, s);
        let sine = t.magnitude() * t.dot(x.cross(y)).abs()
            / (t.cross(x).magnitude() * t.cross(y).magnitude());
        (at, if sine.is_nan() { 1.0 } else { sine })
    }

    /// The bound on the sine over `(s0, s1)` of span `k`, `None` where the
    /// pieces' normals cannot be shown apart from zero and on one side.
    /// The span's lines are cut to the piece, and `T`, `X`, `Y`, the
    /// determinant and the two dots formed from them in scaled Bernstein
    /// form, every rounding bounded; their standard coefficients, widened
    /// by their bounds, bound them.
    fn bound(&self, k: usize, (s0, s1): (f64, f64)) -> Option<f64> {
        let (tm, xm, _, _) = self.derivatives(k, f64::midpoint(s0, s1));
        let normal = tm.cross(xm);
        let size = normal.magnitude();
        if !size.is_finite() || size <= 0.0 {
            return None;
        }
        let e = normal / size;
        let span = &self.spans[k];
        let piece = |line: &[Point4]| -> Vec<Point4> {
            let grid: Grid = line.iter().map(|p| vec![*p]).collect();
            segment(&grid, Bounded::exact(s0), Bounded::exact(s1))
                .into_iter()
                .map(|row| row[0])
                .collect()
        };
        let copy = piece(&span.copy);
        let grid: Grid = copy.iter().map(|p| vec![*p]).collect();
        let t = numerator(&grid);
        let x = leaning(&copy, &piece(&span.before));
        let y = leaning(&copy, &piece(&span.after));
        // Each last product, sum or root rounds by at most `u` of itself:
        // `EPSILON` per step covers it with room.
        let up = 1.0 + 4.0 * f64::EPSILON;
        let standard_t = t.clone().map(|c| standard(&c));
        let t_most = (0..standard_t[0].len())
            .map(|i| {
                (0..3)
                    .map(|c| {
                        let x = standard_t[c][i][0];
                        let r = x.v.abs() + x.bound();
                        r * r
                    })
                    .sum::<f64>()
                    .sqrt()
                    * up
            })
            .fold(0.0, f64::max);
        let det_most = standard(&dot(&t, &crossed(&x, &y)))
            .iter()
            .flatten()
            .fold(0.0_f64, |m, c| m.max(c.v.abs() + c.bound()));
        let e_size = e.magnitude() * up;
        let least = |side: &[Scaled; 3]| {
            standard(&dotted([e.x, e.y, e.z], &crossed(&t, side)))
                .iter()
                .flatten()
                .fold(f64::INFINITY, |m, c| m.min(c.v - c.bound()))
                / e_size
        };
        let (lx, ly) = (least(&x), least(&y));
        if !(lx > 0.0 && ly > 0.0) {
            return None;
        }
        let bound = t_most * det_most / (lx * ly) * up * up;
        bound.is_finite().then_some(bound)
    }
}

/// A Bezier piece and its derivative at `s`.
fn bezier<P: Blend>(control: &[P], s: f64) -> (P, P) {
    let d = control.len() - 1;
    let mut value = P::zero();
    let mut slope = P::zero();
    for (j, c) in control.iter().enumerate() {
        value = value.add(c.scale(bernstein(d, j, s)));
        if d > 0 {
            let before = if j > 0 {
                bernstein(d - 1, j - 1, s)
            } else {
                0.0
            };
            let after = if j < d { bernstein(d - 1, j, s) } else { 0.0 };
            #[allow(clippy::cast_precision_loss)]
            let k = d as f64 * (before - after);
            slope = slope.add(c.scale(k));
        }
    }
    (value, slope)
}

/// Refuse by name placements whose run-ins do not stand clear of the
/// sweep's ends: a join must fall strictly inside the run of motions, so
/// each run-in is a piece of its own and leaves the rigid sweep a piece.
fn apart(placed: &Placements, run_ins: (Option<f64>, Option<f64>)) -> OgeomResult<()> {
    let last = placed.motions.len() - 1;
    let inside = |j: Option<usize>, asked: Option<f64>| {
        asked.is_none() || j.is_some_and(|j| 0 < j && j < last)
    };
    let joins = placed.joins;
    if !inside(joins.0, run_ins.0)
        || !inside(joins.1, run_ins.1)
        || joins.0.zip(joins.1).is_some_and(|(a, b)| a >= b)
    {
        ogeom_bail!(
            Construction,
            "the sweep's run-ins do not each leave a placement of the profile between them and \
             the spine's ends; lengthen them or the spine"
        );
    }
    Ok(())
}

/// The lengths of a sweep's spine's edges, in order, and the spine's
/// tangent at its start and at its end, in the sense it runs.
fn spine_lengths(
    model: &Model,
    spine: &Shape,
    tol: Tolerances,
) -> OgeomResult<(Vec<f64>, (Vector, Vector))> {
    let edges = match model.kind_of(spine)? {
        ShapeType::Edge => vec![spine.clone()],
        ShapeType::Wire => model.ordered_children_of(spine)?,
        other => ogeom_bail!(
            Construction,
            "a sweep runs along an edge or a wire, not a {other:?}"
        ),
    };
    let mut out = Vec::with_capacity(edges.len());
    let mut heading = (Vector::ZERO, Vector::ZERO);
    let last = edges.len() - 1;
    for (k, edge) in edges.iter().enumerate() {
        let (curve, range) = spine_curve_of(model, edge)?;
        let curve = curve.transformed(&edge.transform(model.datums())?, tol)?;
        out.push(ogeom_algo::curve_length(&curve, range, tol)?);
        let (first, end, sense) = if edge.orientation() == Orientation::Reversed {
            (range.1, range.0, -1.0)
        } else {
            (range.0, range.1, 1.0)
        };
        if k == 0 {
            heading.0 = curve.d1_at(first, tol)? * sense;
        }
        if k == last {
            heading.1 = curve.d1_at(end, tol)? * sense;
        }
    }
    Ok((out, heading))
}

/// A clamped skin's derivative across, column by column, times `scale`,
/// at its first row (`first`) or its last, in the sense of its parameter:
/// from the end leg of its polygon. Weights stand still across a swept
/// skin, every copy carrying the profile's own.
fn leaving(
    knots: &KnotVector,
    net: &[Vec<Weighted<Point>>],
    first: bool,
    scale: f64,
) -> Vec<Vector> {
    let values = knots.knots();
    let p = knots.degree();
    let n = net.len();
    let (span, from, to) = if first {
        (values[p + 1] - values[0], &net[0], &net[1])
    } else {
        (values[n + p] - values[n - 1], &net[n - 2], &net[n - 1])
    };
    #[allow(clippy::cast_precision_loss)]
    let leg = p as f64 / span * scale;
    from.iter()
        .zip(to)
        .map(|(a, b)| (unweighted(*b) - unweighted(*a)) * leg)
        .collect()
}

/// The Cartesian point a homogeneous one stands for.
fn unweighted(w: Weighted<Point>) -> Point {
    Point::new(
        w.scaled.x / w.weight,
        w.scaled.y / w.weight,
        w.scaled.z / w.weight,
    )
}

/// One piece of a run-in: the rigid skin `rigid` over the piece, raised
/// to cubic across, plus the run-in's Hermite correction
/// `h10(s) a + h11(s) b` over the piece's stretch `(from, to)` of the
/// run-in's fraction `s`, with `h10 = s (1 - s)^2`, `h11 = -s^2 (1 - s)`
/// and `(a, b)` per column from `corrections`. The correction is zero at
/// both ends of the run-in, where its derivative in `s` is `a` and `b`:
/// the difference between the slope asked for there and the rigid
/// sweep's own. Across the piece it is a cubic in the piece's parameter,
/// written on the rigid skin's knots by knot insertion, so the sum is
/// exact. The rigid skin's weights stand still across, so the correction
/// is added to the Cartesian points under each column's weight. Returns
/// the rigid net, raised, and the corrected one.
fn run_in_net(
    rigid: &Net,
    (from, to): (f64, f64),
    corrections: &[(Vector, Vector)],
    tol: Tolerances,
) -> OgeomResult<(Net, Net)> {
    let (mut knots, mut net) = rigid.clone();
    let count = net[0].len();
    while knots.degree() < 3 {
        let mut raised: Vec<Vec<Weighted<Point>>> = Vec::new();
        let mut raised_knots = knots.clone();
        for i in 0..count {
            let column: Vec<Weighted<Point>> = net.iter().map(|row| row[i]).collect();
            let (k, c) = elevate_degree(&knots, &column, tol)?;
            raised.resize(c.len(), Vec::with_capacity(count));
            for (row, w) in raised.iter_mut().zip(c) {
                row.push(w);
            }
            raised_knots = k;
        }
        knots = raised_knots;
        net = raised;
    }
    let (lo, hi) = knots.domain();
    // Each blend as a cubic over the piece: read at four points and
    // restated in Bernstein form, then on the rigid skin's knots.
    let h10 = |s: f64| s * (1.0 - s) * (1.0 - s);
    let h11 = |s: f64| -s * s * (1.0 - s);
    let nodes = [0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0];
    let matrix = nodes
        .iter()
        .map(|&t| (0..4).map(|j| bernstein(3, j, t)).collect())
        .collect();
    let inverse = inverted(matrix)?;
    let bezier = KnotVector::new(vec![lo, lo, lo, lo, hi, hi, hi, hi], 3)?;
    let mut blends = Vec::with_capacity(2);
    for h in [&h10 as &dyn Fn(f64) -> f64, &h11] {
        let values: Vec<f64> = nodes.iter().map(|&t| h(from + (to - from) * t)).collect();
        let coefficients: Vec<f64> = inverse
            .iter()
            .map(|row| row.iter().zip(&values).map(|(m, y)| m * y).sum())
            .collect();
        let mut spline = (bezier.clone(), coefficients);
        let values = knots.knots();
        for &k in &values[4..values.len() - 4] {
            spline = insert_knot(&spline.0, &spline.1, k, 1, tol)?;
        }
        if spline.1.len() != net.len() {
            ogeom_bail!(
                Construction,
                "the sweep's run-in correction did not land on the rigid skin's knots"
            );
        }
        blends.push(spline.1);
    }
    let bent: Vec<Vec<Weighted<Point>>> = net
        .iter()
        .enumerate()
        .map(|(j, row)| {
            row.iter()
                .zip(corrections)
                .map(|(w, (a, b))| {
                    let p = unweighted(*w) + *a * blends[0][j] + *b * blends[1][j];
                    Weighted {
                        scaled: Point::new(p.x * w.weight, p.y * w.weight, p.z * w.weight),
                        weight: w.weight,
                    }
                })
                .collect()
        })
        .collect();
    Ok(((knots.clone(), net), (knots, bent)))
}

/// Refuse an end's wall where a slice of it, a curve across the wall at
/// one height, runs backwards ([`Fold::Along`]): against the way the same
/// slice of the skin without end conditions (the free loft, the rigid
/// sweep) runs. That is the wall folding over itself, an edge between two
/// inward corners collapsing as its neighbours lean in over it, or a
/// profile pinched through itself. [`Fold::Across`] reads the derivative
/// across instead: a run-in running back against the way the rigid sweep
/// runs.
///
/// The check is a proof, not a sampling ([`fold::read`]): `S_x . F_x`,
/// with `S` the skin and `F` the free skin, has the sign of a polynomial
/// on each Bezier patch between the two skins' knots, whose Bernstein
/// coefficients are taken from the nets by knot insertion with every
/// rounding bounded. Every coefficient positive beyond its bound proves
/// the skin runs forward over the patch, a corner shown not positive is
/// a fold, refused by name, and a patch with neither is quartered and
/// read again, [`FOLD_DEPTH`] times at most before the skin is refused as
/// one that cannot be shown not to fold. On the row a run-in leaves its
/// condition from, the check is a tolerance, not a proof: a product a
/// hair below zero passes there, for a run-in leaving square to the
/// spine, so a run-in leaning back past square by at most the closed form
/// at [`fold::read`]'s tolerance passes too.
fn runs_forward(
    skin: Skin<'_>,
    free: Skin<'_>,
    fold: Fold,
    edge: usize,
    op: &'static str,
    tol: Tolerances,
) -> OgeomResult<()> {
    fn sheet(s: Skin<'_>) -> fold::Sheet<'_> {
        fold::Sheet {
            u: s.u,
            v: s.v,
            net: s.net,
        }
    }
    let (across, flush) = match fold {
        Fold::Along => (false, None),
        Fold::Across(flush) => (true, flush),
    };
    match fold::read(sheet(skin), sheet(free), across, flush, FOLD_DEPTH)? {
        Verdict::Forward => Ok(()),
        Verdict::Fold(u, v) => {
            let at = skin.surface.point_at(u, v, tol)?;
            match fold {
                Fold::Along => ogeom_bail!(
                    Construction,
                    "the {op}'s wall on section edge {edge}, leaning in to its end \
                     condition, runs backwards across itself at {at:?}: its edge \
                     collapses as the walls beside it lean in over it; lower the \
                     magnitude or lengthen the edge"
                ),
                Fold::Across(_) => ogeom_bail!(
                    Construction,
                    "the {op}'s wall on profile edge {edge} runs back against its spine \
                     at {at:?}: its end condition points against the way the {op} runs, \
                     so the run-in folds back over itself; turn the condition or lower \
                     its magnitude"
                ),
            }
        }
        Verdict::Unproven(u, v) => ogeom_bail!(
            Construction,
            "the {op}'s wall on section edge {edge}, leaning in to its end condition, \
             cannot be shown not to fold near {:?}: its slices come within rounding of \
             running backwards",
            skin.surface.point_at(u, v, tol)?
        ),
    }
}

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

/// The end a condition is read at, the first section's or the last's, and
/// the operation it belongs to, as messages name it.
#[derive(Clone, Copy)]
struct At {
    first: bool,
    op: &'static str,
}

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
        /// The operation the end belongs to, as messages name it.
        op: &'static str,
        field: Box<Field>,
        /// For a curvature end, how the face curves across the section.
        bend: Option<Bend>,
    },
}

/// How a curvature end's face curves across the section, read in the
/// face's placed frame: the skin's second derivative across the section
/// at a point `p` of it is [`Bend::at`] times the slope's length squared.
/// Each holds along the sections [`Bend::admits`] lets through and no
/// others.
#[derive(Clone, Copy)]
enum Bend {
    /// A plane, placed: no curvature.
    Flat(ogeom_math::Plane),
    /// A cylinder (no apex) or a cone, its axis and apex; left along the
    /// axis or the rulings from a circle about it, where the face does not
    /// curve.
    Axial {
        axis: ogeom_math::Axis,
        apex: Option<Point>,
    },
    /// A sphere: normal curvature one over the radius every way, toward
    /// the centre.
    Sphere { centre: Point, radius: f64 },
    /// A torus, its axis and radii; left along the tube from a circle
    /// about the axis, where it curves by one over the minor radius toward
    /// the tube's centre circle.
    Torus {
        axis: ogeom_math::Axis,
        major: f64,
        minor: f64,
    },
}

impl Bend {
    /// The face's bend for a curvature end, its surface placed by
    /// `placement`; refused by name on any other kind of surface.
    fn of(
        surface: &ogeom_geom::SurfaceGeometry,
        placement: &Transform,
        which: &str,
        op: &str,
        tol: Tolerances,
    ) -> OgeomResult<Self> {
        use ogeom_geom::SurfaceGeometry as S;
        Ok(match surface {
            S::Plane(p) => Self::Flat(p.plane().transformed(placement, tol)?),
            S::Cylinder(c) => Self::Axial {
                axis: c.cylinder().transformed(placement, tol)?.axis(),
                apex: None,
            },
            S::Cone(c) => {
                let cone = c.cone().transformed(placement, tol)?;
                Self::Axial {
                    axis: cone.axis(),
                    apex: Some(cone.apex()),
                }
            }
            S::Sphere(s) => {
                let sphere = s.sphere().transformed(placement, tol)?;
                Self::Sphere {
                    centre: sphere.centre(),
                    radius: sphere.radius(),
                }
            }
            S::Torus(t) => {
                let torus = t.torus().transformed(placement, tol)?;
                Self::Torus {
                    axis: torus.axis(),
                    major: torus.major_radius(),
                    minor: torus.minor_radius(),
                }
            }
            _ => ogeom_bail!(
                Construction,
                "the {which} section's {op} is to hold the curvature of a face that is not a \
                 plane, cylinder, cone, sphere or torus; a curvature end is built only on those"
            ),
        })
    }

    /// The second derivative across the section at `p`, per unit of the
    /// slope's length squared.
    fn at(self, p: Point) -> Vector {
        match self {
            Self::Flat(_) | Self::Axial { .. } => Vector::new(0.0, 0.0, 0.0),
            Self::Sphere { centre, radius } => (centre - p) / (radius * radius),
            Self::Torus { axis, major, minor } => {
                let from = p - axis.location;
                let up = axis.direction.vector();
                let out = from - up * from.dot(up);
                let size = out.magnitude();
                if size <= 0.0 {
                    return Vector::new(0.0, 0.0, 0.0);
                }
                let core = axis.location + out * (major / size);
                (core - p) / (minor * minor)
            }
        }
    }

    /// Refuse by name a section this bend does not hold along: any on a
    /// plane is held; elsewhere every edge must lie on one circle, given
    /// as each edge's exact curve, about the axis on a cylinder, cone or
    /// torus and anywhere on a sphere.
    ///
    /// Centres and radii are compared to the confusion and normals to the
    /// angular tolerance: within those the kernel takes two circles for
    /// one everywhere else, and the bend is read from the section's own
    /// points, so a circle a confusion off moves the derivative set by no
    /// more than a confusion over the radius squared, times the slope's
    /// length squared.
    fn admits(self, exact: &[Option<Exact>], which: &str, tol: Tolerances) -> OgeomResult<()> {
        let (kind, wanted) = match self {
            Self::Flat(_) => return Ok(()),
            Self::Axial { .. } => (
                "a cylinder or cone",
                "one circle about the face's axis, square to it",
            ),
            Self::Sphere { .. } => ("a sphere", "one circle"),
            Self::Torus { .. } => ("a torus", "one circle about the torus's axis"),
        };
        let refuse = |e: usize| {
            ogeom_core::ogeom_err!(
                Construction,
                "the {which} section's edge {e} is not on {wanted}: a curvature end on {kind} \
                 is built only along {wanted}, where the face's curvature across the section \
                 is held exactly"
            )
        };
        let mut first: Option<ogeom_math::Circle> = None;
        for (e, piece) in exact.iter().enumerate() {
            let Some((curve, _)) = piece else {
                ogeom_bail!(
                    Construction,
                    "the {which} section's edge {e} was cut from the caller's edge to match \
                     the other sections, or placed apart from it, and keeps no exact curve: a \
                     curvature end on {kind} is built only along {wanted}, shown by the \
                     caller's own edges; give the sections matching edges"
                );
            };
            let Some(circle) = circle_of(curve) else {
                return Err(refuse(e));
            };
            let same = |a: &ogeom_math::Circle| {
                a.centre().distance(circle.centre()) <= tol.confusion()
                    && (a.radius() - circle.radius()).abs() <= tol.confusion()
                    && a.frame()
                        .z()
                        .vector()
                        .cross(circle.frame().z().vector())
                        .magnitude()
                        <= tol.angular()
            };
            match &first {
                Some(f) if !same(f) => return Err(refuse(e)),
                Some(_) => {}
                None => first = Some(circle),
            }
            let normal = circle.frame().z().vector();
            let about = |axis: ogeom_math::Axis| {
                let up = axis.direction.vector();
                let off = circle.centre() - axis.location;
                normal.cross(up).magnitude() <= tol.angular()
                    && (off - up * off.dot(up)).magnitude() <= tol.confusion()
            };
            // A circle on a cylinder or cone, which the section's
            // bordering the face has shown, is about its axis already; the
            // check stands for the bend's own condition. On a torus a
            // meridian or a Villarceau circle is not.
            let fits = match self {
                Self::Flat(_) | Self::Sphere { .. } => true,
                Self::Axial { axis, .. } | Self::Torus { axis, .. } => about(axis),
            };
            if !fits {
                return Err(refuse(e));
            }
        }
        Ok(())
    }
}

/// The circle `curve` runs along, through any trims.
fn circle_of(curve: &Curve) -> Option<ogeom_math::Circle> {
    match curve {
        Curve::Circle(c) => Some(c.circle()),
        Curve::Trimmed(t) => circle_of(t.basis()),
        _ => None,
    }
}

/// The directions (unit lengths of slope, a mitre longer than one) a
/// tangent end sets at a section edge's first and last points where it
/// shares them with a neighbouring edge.
type Ends = (Option<Vector>, Option<Vector>);

/// The derivatives a tangent end sets at one section edge's control
/// columns, and whether they hold the face's tangent plane along it.
struct Columns {
    vectors: Vec<Vector>,
    /// For a curvature end, the second derivatives across at the columns.
    second: Option<Vec<Vector>>,
    slope: Slope,
}

/// Whether both ends' slopes along edge `e` of the `op`'s `what` (a
/// section or a profile) are held, the edge refined `refined` times;
/// refused by name, as leaving the face's tangent plane or as not shown
/// to hold it, once it has been refined [`REFINEMENTS`] times and is not.
fn held(
    start: &Option<Columns>,
    end: &Option<Columns>,
    (op, what, e): (&str, &str, usize),
    refined: usize,
) -> OgeomResult<bool> {
    let slope = |c: &Option<Columns>| c.as_ref().map_or(Slope::Held, |c| c.slope);
    let (at, leaves) = match (slope(start), slope(end)) {
        (Slope::Held, Slope::Held) => return Ok(true),
        (Slope::Leaves(at), _) | (_, Slope::Leaves(at)) => (at, true),
        (Slope::Unsure(at), _) | (_, Slope::Unsure(at)) => (at, false),
    };
    if refined < REFINEMENTS {
        return Ok(false);
    }
    if leaves {
        ogeom_bail!(
            Construction,
            "the {op} cannot be held tangent to its end face along {what} edge {e}: refined \
             {REFINEMENTS} times, its slope still leaves the face's tangent plane by more than \
             a microradian near {at:?}"
        );
    }
    ogeom_bail!(
        Construction,
        "the {op} cannot be shown to be held tangent to its end face along {what} edge {e}: \
         refined {REFINEMENTS} times, its slope near {at:?} cannot be bounded within a \
         microradian of the face's tangent plane"
    )
}

/// How a tangent end's slope along a section edge was found to sit
/// against the face's tangent plane.
#[derive(Clone, Copy)]
enum Slope {
    /// Proved within [`TANGENT_HOLD`] all along the edge.
    Held,
    /// Off it by more at this point of the edge.
    Leaves(Point),
    /// Not proved within it near this point.
    Unsure(Point),
}

impl Contact {
    fn of(
        model: &Model,
        contact: &LoftContact,
        section: &Section,
        neighbour: &Section,
        length: f64,
        At { first, op }: At,
        tol: Tolerances,
    ) -> OgeomResult<Self> {
        let which = if first { "first" } else { "last" };
        Ok(match contact {
            LoftContact::End(end) => {
                match end_vector(*end, section, neighbour, length, first, op, tol)? {
                    Some(v) => Self::Uniform(v),
                    None => Self::Free,
                }
            }
            LoftContact::Tangent { face, magnitude }
            | LoftContact::Curvature { face, magnitude } => {
                if model.kind_of(face)? != ShapeType::Face {
                    ogeom_bail!(
                        Construction,
                        "the {which} section's {op} is to be tangent to a shape that is not a \
                         face"
                    );
                }
                if !magnitude.is_finite() || *magnitude <= 0.0 {
                    ogeom_bail!(
                        Construction,
                        "the {which} section's {op} condition has magnitude {magnitude}; it \
                         must be finite and positive"
                    );
                }
                let reader = FaceReader::of(model, face, which, op)?;
                let field = Field::of(reader.surface, reader.local, which, tol)?;
                let bend = if matches!(contact, LoftContact::Curvature { .. }) {
                    Some(Bend::of(reader.surface, &reader.placement, which, op, tol)?)
                } else {
                    None
                };
                Self::Tangent {
                    face: face.clone(),
                    scale: magnitude * length,
                    away: first,
                    which,
                    op,
                    field: Box::new(field),
                    bend,
                }
            }
        })
    }

    /// Refuse by name a curvature end whose section its face's bend does
    /// not hold along ([`Bend::admits`]); `exact` is the section's edges'
    /// exact curves. No condition for other ends.
    fn curves_exactly(&self, exact: &[Option<Exact>], tol: Tolerances) -> OgeomResult<()> {
        match self {
            Self::Tangent {
                bend: Some(bend),
                which,
                ..
            } => bend.admits(exact, which, tol),
            _ => Ok(()),
        }
    }

    /// Refuse by name a tangent end whose face does not border every
    /// edge of `section` along its whole length, on one side
    /// ([`borders`]). No condition for other ends.
    fn borders(
        &self,
        model: &Model,
        section: &Section,
        exact: &[Option<Exact>],
        tol: Tolerances,
    ) -> OgeomResult<()> {
        let Self::Tangent {
            face, which, op, ..
        } = self
        else {
            return Ok(());
        };
        borders(
            model,
            &FaceReader::of(model, face, which, op)?,
            section,
            exact,
            tol,
        )
        .map(drop)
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
            face,
            away,
            which,
            op,
            ..
        } = self
        else {
            return Ok(out);
        };
        let reader = FaceReader::of(model, face, which, op)?;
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
        let (face, scale, away, which, op, field, bend) = match self {
            Self::Free => return Ok(None),
            Self::Uniform(v) => {
                return Ok(Some(Columns {
                    vectors: vec![*v; count],
                    second: None,
                    slope: Slope::Held,
                }));
            }
            Self::Tangent {
                face,
                scale,
                away,
                which,
                op,
                field,
                bend,
            } => (face, *scale, *away, *which, *op, field, *bend),
        };
        let reader = FaceReader::of(model, face, which, op)?;
        let knots = curve.knots();
        let sites = greville(knots);
        // Which side of the section the face's material lies on, probed
        // once per edge at its middle site.
        let sign = reader.sign(model, curve, away, tol)?;
        // At a corner shared with a neighbouring edge both edges take the
        // corner's mitre. The difference from the edge's own direction is
        // read in the edge's own frame there (across it in the face's
        // tangent plane, and along it) and carried across the whole edge
        // in that frame, falling off linearly: on a straight edge of a
        // plane the frame stands still and the slope runs linearly from
        // mitre to mitre, the rim's mitred offset; on a curved edge the
        // lean turns with the edge, so it never cancels the edge's own
        // direction across. The mitre's part across is the edge's own
        // (`m . a = 1`), so the lean runs along the edge alone.
        let frame = |t: f64| -> OgeomResult<(Point, Vector, Vector)> {
            let (p, across) = reader.across(curve, t, tol)?;
            let along = curve.d1_at(t, tol)?;
            let size = along.magnitude();
            if size <= 0.0 {
                ogeom_bail!(
                    Construction,
                    "the {which} section's edge stands still at {p:?}, with no direction \
                     along it"
                );
            }
            Ok((p, across * sign, along / size))
        };
        let in_frame = |corner: Option<Vector>, t: f64| -> OgeomResult<(f64, f64)> {
            let Some(m) = corner else {
                return Ok((0.0, 0.0));
            };
            let (_, own, along) = frame(t)?;
            let lean = m - own;
            Ok((lean.dot(own), lean.dot(along)))
        };
        let lean_first = in_frame(first, 0.0)?;
        let lean_last = in_frame(last, 1.0)?;
        // Blended by the share of the edge's length, not its parameter: an
        // edge that runs slowly near a corner would otherwise carry the
        // corner's lean on past its own corner column and fold back.
        let whole = Curve::BSpline(curve.clone());
        let length = ogeom_algo::curve_length(&whole, (0.0, 1.0), tol)?;
        let mut targets = Vec::with_capacity(count);
        for &t in &sites {
            let (_, own, along) = frame(t)?;
            let f = if length > 0.0 {
                (ogeom_algo::curve_length(&whole, (0.0, t), tol)? / length).clamp(0.0, 1.0)
            } else {
                t
            };
            let across = lean_first.0 * (1.0 - f) + lean_last.0 * f;
            let forward = lean_first.1 * (1.0 - f) + lean_last.1 * f;
            targets.push((own * (1.0 + across) + along * forward) * scale);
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
        let solve = |targets: &[Vector]| -> Vec<Vector> {
            inverse
                .iter()
                .map(|row| {
                    row.iter()
                        .zip(targets)
                        .fold(Vector::new(0.0, 0.0, 0.0), |sum, (a, v)| sum + *v * *a)
                })
                .collect()
        };
        let vectors = solve(&targets);
        // A curvature end's second derivative across: the face's bend at
        // each site times the slope's length squared, `scale` squared on
        // the one circle the bend admits. Held along the whole section,
        // not only at the sites, as [`LoftContact::Curvature`] shows.
        let second = match bend {
            Some(bend) => {
                let mut wanted = Vec::with_capacity(count);
                for &t in &sites {
                    wanted.push(bend.at(curve.point_at(t, tol)?) * (scale * scale));
                }
                Some(solve(&wanted))
            }
            None => None,
        };
        // Between the sites: the blended slope against the face's plane,
        // first at each span's quarter points, where a slope that leaves
        // it is found cheaply, then bounded over every span.
        let ends = knots.knots();
        for pair in ends.windows(2) {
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
                let p = curve.point_at(t, tol)?;
                let normal = reader.normal(p, tol)?;
                let size = slope.magnitude();
                if size <= 0.0 || normal.dot(slope).abs() > TANGENT_HOLD * size {
                    return Ok(Some(Columns {
                        vectors,
                        second,
                        slope: Slope::Leaves(p),
                    }));
                }
            }
        }
        let slope = match hold::hold(field, curve, &vectors, TANGENT_HOLD, tol)? {
            Hold::Held => Slope::Held,
            Hold::Unsure(at) => Slope::Unsure(at),
            Hold::Off(at, distance) => ogeom_bail!(
                Construction,
                "the {which} section lies {distance} off the face the {op} is to be tangent \
                 to near {at:?}, more than a confusion: the face's tangent plane under it \
                 cannot be read to bound the loft's slope against"
            ),
        };
        Ok(Some(Columns {
            vectors,
            second,
            slope,
        }))
    }
}

/// Refuse by name a face, read by `reader`, that does not border every
/// edge of `section` along its whole length, on one side. An edge that
/// is one of the face's own edges borders it. Any other is matched,
/// stretch by stretch, against the face's boundary edges by the
/// curve-overlap finder, on its exact curve where `exact` gives one (the
/// finder matches lines and conics on one support exactly) and on its
/// B-spline otherwise, and the stretches must cover it end to end. The
/// face's material is then read on each stretch, and all must find it on
/// the side the edge's middle does.
///
/// Returns, for each edge, whether the face's material lies on the side
/// [`FaceReader::across`] points to along the edge's B-spline, read at
/// the edge's middle.
fn borders(
    model: &Model,
    reader: &FaceReader<'_>,
    section: &Section,
    exact: &[Option<Exact>],
    tol: Tolerances,
) -> OgeomResult<Vec<bool>> {
    let (face, which, what, op) = (reader.face, reader.which, reader.what, reader.op);
    let bounding = explore_unique(model, face, ShapeType::Edge)?;
    let mut placed = Vec::with_capacity(bounding.len());
    for edge in &bounding {
        // A sphere's or a cone's pole bounds the face over no length,
        // so no section edge runs along it.
        if model
            .node(edge)
            .is_some_and(|n| n.data().as_edge().is_some_and(|d| d.degenerate))
        {
            continue;
        }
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
    let mut sides = Vec::with_capacity(section.edges.len());
    for (e, piece) in section.edges.iter().enumerate() {
        let spline = &piece.curve;
        // The material's side at a point of the section's own curve, read
        // at the curve's point nearest `p`.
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
        if let Some(own) = &piece.edge
            && bounding.iter().any(|b| b.node() == own.node())
        {
            sides.push(side_at(spline.point_at(0.5, tol)?)?);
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
                "the face the {op} is to be tangent to does not border all of the {which} \
                 {what}'s edge {e}: {:.6} of the way along it, the edge leaves the face's \
                 boundary",
                (reached - range.0) / (range.1 - range.0)
            );
        }
        // The material's side on each stretch, read at the point of
        // the section's own curve under the stretch's middle.
        let side = side_at(spline.point_at(0.5, tol)?)?;
        for &(a, b) in &stretches {
            if b - a > slack && side_at(curve.point_at(f64::midpoint(a, b), tol)?)? != side {
                ogeom_bail!(
                    Construction,
                    "the face the {op} is to be tangent to lies on both sides of the \
                     {which} {what}'s edge {e}"
                );
            }
        }
        sides.push(side);
    }
    Ok(sides)
}

/// A face read for its tangent planes at points of a section on it.
struct FaceReader<'m> {
    face: &'m Shape,
    surface: &'m ogeom_geom::SurfaceGeometry,
    placement: ogeom_math::Transform,
    local: ogeom_math::Transform,
    reach: f64,
    which: &'static str,
    /// What the face meets, as messages name it: a section or a guide.
    what: &'static str,
    op: &'static str,
}

impl<'m> FaceReader<'m> {
    fn of(
        model: &'m Model,
        face: &'m Shape,
        which: &'static str,
        op: &'static str,
    ) -> OgeomResult<Self> {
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
            what: "section",
            op,
        })
    }

    /// The same reader naming what the face meets `what`.
    const fn meeting(self, what: &'static str) -> Self {
        Self { what, ..self }
    }

    /// The face's foot under `p`, in the face's own frame, refused by name
    /// where it stands off the face.
    fn foot(&self, p: Point, tol: Tolerances) -> OgeomResult<(f64, f64)> {
        let found = project_on_surface(self.surface, self.local.apply(p), 32, tol)?;
        let reach = tol.confusion().max(self.reach);
        if found.distance > reach {
            ogeom_bail!(
                Construction,
                "the {} {} strays {} from the face the {} is to be tangent to",
                self.which,
                self.what,
                found.distance,
                self.op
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
                "the {} {} runs square to the face the {} is to be tangent to",
                self.which,
                self.what,
                self.op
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
                "the face the {} is to be tangent to does not border the {} {}",
                self.op,
                self.which,
                self.what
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
    placed_curves(model, section.edges.iter().map(|e| &e.edge), tol)
}

fn placed_curves<'a>(
    model: &Model,
    edges: impl ExactSizeIterator<Item = &'a Option<Shape>>,
    tol: Tolerances,
) -> OgeomResult<Vec<Option<Exact>>> {
    let mut out = Vec::with_capacity(edges.len());
    for edge in edges {
        out.push(match edge {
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
    op: &'static str,
    tol: Tolerances,
) -> OgeomResult<Option<Vector>> {
    let which = if first { "first" } else { "last" };
    let (direction, magnitude) = match condition {
        LoftEnd::Free => return Ok(None),
        LoftEnd::Normal(magnitude) => {
            let Some(normal) = plane_normal(section, tol) else {
                ogeom_bail!(
                    Construction,
                    "a {op} square to its {which} section needs that section planar"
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
                    "the {which} section's {op} direction has no length"
                );
            }
            let unit = v / magnitude;
            if let Some(normal) = plane_normal(section, tol)
                && unit.dot(normal).abs() <= tol.angular()
            {
                ogeom_bail!(
                    Construction,
                    "the {which} section's {op} direction lies in the section's plane; the skin \
                     would not leave it"
                );
            }
            (unit, magnitude)
        }
    };
    if !magnitude.is_finite() || magnitude <= 0.0 {
        ogeom_bail!(
            Construction,
            "the {which} section's {op} condition has magnitude {magnitude}; it must be finite \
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

/// The derivatives across set at one end's columns: the first, and the
/// second where given.
type EndDerivatives<'a> = (&'a [Vector], Option<&'a [Vector]>);

/// The rows interpolated across at `params` as [`super::interpolated`]
/// does, with the first derivative across set at each column to `start`'s
/// vector for it at the first row and `end`'s at the last where given,
/// and the second derivative too where that end gives it: cubic from four
/// conditions up, over knots averaged from the parameters with each end's
/// repeated once for each derivative it sets. Each derivative row is
/// homogeneous, the vector scaled by its column's weight at that end and
/// the weight's own derivatives naught, so the rational skin's
/// derivatives there are the vectors themselves.
fn interpolated_with_ends(
    rows: &[Vec<Weighted<Point>>],
    params: &[f64],
    start: Option<EndDerivatives<'_>>,
    end: Option<EndDerivatives<'_>>,
    tol: Tolerances,
) -> OgeomResult<(KnotVector, Vec<Vec<Weighted<Point>>>)> {
    let n = rows.len();
    let sets = |e: &Option<EndDerivatives<'_>>| match e {
        None => 0,
        Some((_, None)) => 1,
        Some((_, Some(_))) => 2,
    };
    let (at_start, at_end) = (sets(&start), sets(&end));
    let count = n + at_start + at_end;
    let degree = (count - 1).min(3);
    let mut repeated = Vec::with_capacity(count);
    repeated.push(params[0]);
    repeated.extend(core::iter::repeat_n(params[0], at_start));
    repeated.extend_from_slice(&params[1..n - 1]);
    repeated.extend(core::iter::repeat_n(params[n - 1], at_end));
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
    if let Some((d, second)) = start {
        // A clamped spline leaves its first control point along
        // p / u[p + 1] times the first leg of its polygon.
        let a = values[degree + 1] - values[0];
        let mut line = vec![0.0; count];
        let f = p / a;
        line[0] = -f;
        line[1] = f;
        matrix.push(line);
        right.push(derivative_row(d, &rows[0]));
        if let Some(dd) = second {
            // And bends there by (p - 1) / a times the difference of its
            // first two legs' derivatives, p / b and p / a times the legs,
            // with b = u[p + 2] - u[0].
            let b = values[degree + 2] - values[0];
            let g = p * (p - 1.0) / a;
            let mut line = vec![0.0; count];
            line[0] = g / a;
            line[1] = -g * (1.0 / a + 1.0 / b);
            line[2] = g / b;
            matrix.push(line);
            right.push(derivative_row(dd, &rows[0]));
        }
    }
    if let Some((d, second)) = end {
        let last = values[count + degree];
        let a = last - values[count - 1];
        let mut line = vec![0.0; count];
        let f = p / a;
        line[count - 2] = -f;
        line[count - 1] = f;
        matrix.push(line);
        right.push(derivative_row(d, &rows[n - 1]));
        if let Some(dd) = second {
            let b = last - values[count - 2];
            let g = p * (p - 1.0) / a;
            let mut line = vec![0.0; count];
            line[count - 1] = g / a;
            line[count - 2] = -g * (1.0 / a + 1.0 / b);
            line[count - 3] = g / b;
            matrix.push(line);
            right.push(derivative_row(dd, &rows[n - 1]));
        }
    }
    let inverse = inverted(matrix)?;
    Ok((knots, combined(&inverse, &right)))
}

#[cfg(test)]
mod tests {
    use super::*;

    const T: Tolerances = Tolerances::millimetres();
    /// The two sides of a copy along the x axis, one cubic span: before
    /// it the plane z = 0, after it the plane through the axis turned up
    /// by `angle` radians, so the two meet in a crease of exactly that.
    fn sides(angle: f64) -> OgeomResult<(Net, Net)> {
        sides_of(angle, 3, 1.0)
    }

    /// [`sides`] with the copy of degree `degree` along, every point
    /// weighted `weight`.
    fn sides_of(angle: f64, degree: u32, weight: f64) -> OgeomResult<(Net, Net)> {
        let copy: Vec<Point> = (0..=degree)
            .map(|i| Point::new(f64::from(i) / f64::from(degree), 0.0, 0.0))
            .collect();
        let row = |shift: Vector| -> OgeomResult<Vec<Weighted<Point>>> {
            copy.iter()
                .map(|p| Weighted::new(*p + shift, weight, T))
                .collect()
        };
        let v = KnotVector::new(vec![0.0, 0.0, 1.0, 1.0], 1)?;
        let (s, c) = angle.sin_cos();
        let before = (
            v.clone(),
            vec![row(Vector::new(0.0, -0.1, 0.0))?, row(Vector::ZERO)?],
        );
        let after = (
            v,
            vec![row(Vector::ZERO)?, row(Vector::new(0.0, c, s) * 0.1)?],
        );
        Ok((before, after))
    }

    #[test]
    fn a_run_in_crease_is_held_to_twice_the_rigid_sweeps_own() -> OgeomResult<()> {
        // The rigid sweep creased by a ten-thousandth of a radian: a run-in
        // creased by half as much again passes, one creased five times as
        // much is refused as a crease.
        let u = KnotVector::new(vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0], 3)?;
        let rigid = sides(1e-4)?;
        let rigid = (&rigid.0, &rigid.1);
        let near = sides(1.5e-4)?;
        assert!(crease(&u, (&near.0, &near.1), rigid).is_none());
        let far = sides(5e-4)?;
        let found = crease(&u, (&far.0, &far.1), rigid);
        assert!(
            found.is_some_and(|(_, angle, past)| past && (angle - 5e-4).abs() < 1e-9),
            "{found:?}"
        );
        Ok(())
    }

    #[test]
    fn a_run_in_crease_is_held_the_same_at_degree_nine_with_weights() -> OgeomResult<()> {
        // The same sides at degree nine along, every point weighted three:
        // T is of degree 17 and the determinant of degree 53, read with
        // every rounding bounded.
        let mut knots = vec![0.0; 10];
        knots.extend([1.0; 10]);
        let u = KnotVector::new(knots, 9)?;
        let rigid = sides_of(1e-4, 9, 3.0)?;
        let rigid = (&rigid.0, &rigid.1);
        let near = sides_of(1.5e-4, 9, 3.0)?;
        assert!(crease(&u, (&near.0, &near.1), rigid).is_none());
        let far = sides_of(5e-4, 9, 3.0)?;
        let found = crease(&u, (&far.0, &far.1), rigid);
        assert!(
            found.is_some_and(|(_, angle, past)| past && (angle - 5e-4).abs() < 1e-9),
            "{found:?}"
        );
        Ok(())
    }
}
