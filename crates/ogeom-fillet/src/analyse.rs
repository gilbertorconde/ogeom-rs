//! What a blend actually achieved, measured rather than asserted.
//!
//! A blend claims two things: that it meets each of its supports along a
//! curve, and that it meets them *smoothly*: the two surfaces sharing a
//! normal there. Both are claims about geometry that construction can get
//! subtly wrong: a fitted section drifts, a marched spine carries its
//! chord budget, a rebuilt face lands on a neighbour a hair off. This
//! module reports the two numbers instead of trusting them, with a third
//! for surface work that asks more: whether the two faces also bend alike
//! across the edge. Per-point curvature over a face, for curvature maps and
//! zebra stripes, is [`face_curvature_samples`].
//!
//! The report is per shared edge, because that is where the claim lives.

use ogeom_core::{OgeomResult, Tolerances, ogeom_bail};
use ogeom_geom::{Curve3d as _, Surface as _, SurfaceCurvature};
use ogeom_math::{Direction, Point, Point2, Vector};
use ogeom_topo::{EdgeRepr, Model, NodeData, Orientation, Shape, ShapeType, explore_unique};

/// How well a blend face meets one neighbour along one edge.
#[derive(Debug, Clone, PartialEq)]
pub struct BlendContact {
    /// The shared edge.
    pub edge: Shape,
    /// The face on the other side of it.
    pub neighbour: Shape,
    /// The largest angle, in radians, between the two surfaces' normals at
    /// the sampled stations: zero for a tangent join.
    pub tangency_error: f64,
    /// The largest difference, in inverse model units, between the two
    /// surfaces' normal curvatures in the direction square to the edge at
    /// the sampled stations, signed against one shared sense of the
    /// normal: zero for a curvature-continuous join. It speaks of a join
    /// whose `tangency_error` is small; across a crease the two directions
    /// it compares are not one direction.
    pub curvature_error: f64,
    /// The largest distance, in model units, between the edge's curve and
    /// the two surfaces it is supposed to lie on.
    pub gap: f64,
    /// How many stations were sampled along the edge.
    pub stations: usize,
}

/// Measure a blend face against every face it shares an edge with.
///
/// Faces and edges are matched by occurrence. Distances and curvatures
/// are measured in model coordinates, including the placement's scale.
///
/// Every number is sampled: `stations` points spread over each shared
/// edge's range, the surfaces read at the parameters the edge's own pcurves
/// give, so nothing is inverted and nothing is guessed. A blend that is
/// tangent everywhere except between two stations reports zero, which is
/// the honest limit of sampling and the reason the count is in the report.
///
/// An edge whose pcurve on either face is missing cannot be measured this
/// way at all: it is reported with its `gap` and `tangency_error` set to
/// infinity rather than quietly skipped, because a blend nobody can measure
/// is not a blend anybody should trust. Its `curvature_error` is infinite
/// on the same grounds, and so is that of an edge where no station gave a
/// curvature on both sides.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if
/// `blend` is not a face of `shape`, or `stations` is less than two.
pub fn analyse_blend(
    model: &Model,
    shape: &Shape,
    blend: &Shape,
    stations: usize,
    tol: Tolerances,
) -> OgeomResult<Vec<BlendContact>> {
    if stations < 2 {
        ogeom_bail!(
            Construction,
            "a blend measured at {stations} stations is not measured"
        );
    }
    let faces = explore_unique(model, shape, ShapeType::Face)?;
    if !faces.iter().any(|f| f.is_same(blend)) {
        ogeom_bail!(Construction, "that face is not part of this shape");
    }
    let surface_of = |face: &Shape| {
        let data = model.node(face)?.data().as_face()?;
        Some((data, model.geometry().surface(data.surface)?))
    };
    let Some((blend_data, blend_surface)) = surface_of(blend) else {
        ogeom_bail!(Construction, "the blend face carries no surface");
    };
    let blend_edges = explore_unique(model, blend, ShapeType::Edge)?;
    let blend_place =
        blend.transform(model.datums())? * blend_data.location.composed(model.datums())?;

    let mut out = Vec::new();
    for neighbour in &faces {
        if neighbour.is_same(blend) {
            continue;
        }
        let Some((other_data, other_surface)) = surface_of(neighbour) else {
            continue;
        };
        for edge in explore_unique(model, neighbour, ShapeType::Edge)? {
            if !blend_edges.iter().any(|e| e.is_same(&edge)) {
                continue;
            }
            let Some(data) = model.node(&edge).and_then(|n| n.data().as_edge()) else {
                continue;
            };
            let Some(EdgeRepr::Curve3d {
                curve,
                range,
                location,
            }) = data.curve3d()
            else {
                continue;
            };
            let Some(geometry) = model.geometry().curve(*curve) else {
                continue;
            };
            // The wall of a prism has two occurrences of its profile edge.
            // Each face's chart keys them before the face itself is placed.
            let chart = |face: &Shape, id| {
                let local = face.location().inverted().then(edge.location());
                let (curve, range) = match data.pcurve_for(id, &local)? {
                    EdgeRepr::PCurve { curve, range, .. } => (curve, range),
                    EdgeRepr::Seam { forward, range, .. } => (forward, range),
                    _ => return None,
                };
                Some((model.geometry().pcurve(*curve)?, *range))
            };
            let (Some(pc_blend), Some(pc_other)) = (
                chart(blend, blend_data.surface),
                chart(neighbour, other_data.surface),
            ) else {
                out.push(BlendContact {
                    edge,
                    neighbour: neighbour.clone(),
                    tangency_error: f64::INFINITY,
                    curvature_error: f64::INFINITY,
                    gap: f64::INFINITY,
                    stations: 0,
                });
                continue;
            };
            let edge_place = edge.transform(model.datums())? * location.composed(model.datums())?;
            let other_place = neighbour.transform(model.datums())?
                * other_data.location.composed(model.datums())?;
            let (mut worst_angle, mut worst_gap, mut worst_curvature) = (0.0f64, 0.0f64, 0.0f64);
            let mut curvature_read = false;
            for k in 0..stations {
                #[expect(
                    clippy::cast_precision_loss,
                    reason = "a station index, far below the mantissa"
                )]
                let f = k as f64 / (stations - 1) as f64;
                let t = (range.1 - range.0).mul_add(f, range.0);
                let on_curve = edge_place.apply(geometry.point_at(t, tol)?);
                let tangent = edge_place.apply_vector(geometry.d1_at(t, tol)?);
                let mut normals = [Vector::ZERO; 2];
                let mut across = [None; 2];
                for (i, ((pcurve, prange), surface, place)) in [
                    (pc_blend, blend_surface, &blend_place),
                    (pc_other, other_surface, &other_place),
                ]
                .into_iter()
                .enumerate()
                {
                    let pt = (prange.1 - prange.0).mul_add(f, prange.0);
                    let uv = ogeom_geom::Curve2d::point_at(pcurve, pt, tol)?;
                    // A pcurve ending on a chart's pole may stand a rounding
                    // past the chart's window there; the station is read at
                    // the window's edge, and the gap says what that costs.
                    let uv = {
                        use ogeom_geom::Surface as _;
                        let ((u0, u1), (v0, v1)) = surface.domain();
                        ogeom_math::Point2::new(
                            if surface.is_periodic_u() {
                                uv.x
                            } else {
                                uv.x.clamp(u0, u1)
                            },
                            if surface.is_periodic_v() {
                                uv.y
                            } else {
                                uv.y.clamp(v0, v1)
                            },
                        )
                    };
                    let on_face = place.apply(surface.point_at(uv.x, uv.y, tol)?);
                    worst_gap = worst_gap.max(on_face.distance(on_curve));
                    // A station on a chart's pole (a corner patch's own
                    // corner sits on the ball's pole by construction) has
                    // no normal from the chart; the stations beside it say
                    // what the join does there.
                    if let Ok(normal) = surface.normal_at(uv.x, uv.y, tol) {
                        normals[i] = place.apply_direction(normal, tol)?.vector();
                        // Euler's formula needs only the tangent's direction
                        // in the chart. Its curvature scales as inverse length.
                        let local = place.linear().transposed() * tangent;
                        across[i] = surface
                            .curvature_at(uv.x, uv.y, tol)
                            .ok()
                            .and_then(|c| c.normal_curvature(normal.vector().cross(local)))
                            .map(|k| k / place.scale_factor().abs());
                    }
                }
                if normals.contains(&Vector::ZERO) {
                    continue;
                }
                // Orientation is the topology's business, not the join's:
                // two faces meeting smoothly may still be wound opposite
                // ways, so the angle is taken to the nearer sense, and the
                // curvatures are compared against one normal.
                let along = normals[0].dot(normals[1]);
                worst_angle =
                    worst_angle.max(normals[0].cross(normals[1]).magnitude().atan2(along.abs()));
                if let (Some(a), Some(b)) = (across[0], across[1]) {
                    let b = if along < 0.0 { -b } else { b };
                    worst_curvature = worst_curvature.max((a - b).abs());
                    curvature_read = true;
                }
            }
            out.push(BlendContact {
                edge,
                neighbour: neighbour.clone(),
                tangency_error: worst_angle,
                curvature_error: if curvature_read {
                    worst_curvature
                } else {
                    f64::INFINITY
                },
                gap: worst_gap,
                stations,
            });
        }
    }
    Ok(out)
}

/// The surface's curvature over a face, on a grid: what a curvature map or
/// a zebra display draws from.
///
/// The box the face's trim spans in its surface's parameters is cut into
/// `density` by `density` cells, and each cell's centre that lies inside
/// the trim gives one sample: the point in space and the principal
/// curvatures there. The trim is read as the mesher reads it, at the
/// default deflection. A centre where the surface has no normal (a pole,
/// an apex) has no curvature and gives no sample.
///
/// Each sample is placed where the face stands and signed against the
/// normal the face's mesh carries: the placement moves the point and the
/// directions, its scale divides the curvatures, and a reversed face turns
/// the normal round. A convex face reads negative, a cavity positive.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if
/// `face` is not a face or `density` is zero;
/// [`OgeomError::Dangling`](ogeom_core::OgeomError::Dangling) if it is not
/// in this model.
pub fn face_curvature_samples(
    model: &Model,
    face: &Shape,
    density: usize,
    tol: Tolerances,
) -> OgeomResult<Vec<(Point, SurfaceCurvature)>> {
    if density == 0 {
        ogeom_bail!(Construction, "a face sampled on no grid is not sampled");
    }
    let rings = ogeom_mesh::face_boundary(
        model,
        face,
        ogeom_mesh::Deflection::for_tolerances(tol),
        tol,
    )?;
    let Some(NodeData::Face(data)) = model.node(face).map(|n| n.data()) else {
        ogeom_bail!(Construction, "expected a face");
    };
    let Some(surface) = model.geometry().surface(data.surface) else {
        ogeom_bail!(Dangling, "face refers to a surface not in this model");
    };
    let placement = face.transform(model.datums())?;
    let flip = face.orientation() == Orientation::Reversed;

    let (mut lo, mut hi) = (
        Point2::new(f64::INFINITY, f64::INFINITY),
        Point2::new(f64::NEG_INFINITY, f64::NEG_INFINITY),
    );
    for p in rings.iter().flatten() {
        lo = Point2::new(lo.x.min(p.x), lo.y.min(p.y));
        hi = Point2::new(hi.x.max(p.x), hi.y.max(p.y));
    }

    let mut out = Vec::new();
    for i in 0..density {
        for j in 0..density {
            #[expect(
                clippy::cast_precision_loss,
                reason = "a grid index, far below the mantissa"
            )]
            let (fu, fv) = (
                (i as f64 + 0.5) / density as f64,
                (j as f64 + 0.5) / density as f64,
            );
            let uv = Point2::new(
                (hi.x - lo.x).mul_add(fu, lo.x),
                (hi.y - lo.y).mul_add(fv, lo.y),
            );
            if !uv.x.is_finite() || !uv.y.is_finite() || !ogeom_mesh::inside_boundary(&rings, uv) {
                continue;
            }
            let Ok(curvature) = surface.curvature_at(uv.x, uv.y, tol) else {
                continue;
            };
            let point = placement.apply(surface.point_at(uv.x, uv.y, tol)?);
            out.push((point, placed(&curvature, &placement, flip, tol)?));
        }
    }
    Ok(out)
}

/// The curvature of a face at one point of it, as [`face_curvature_at`]
/// reads it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FaceCurvature {
    /// The principal curvatures and directions, placed where the face
    /// stands and signed against its outward normal there.
    pub curvature: SurfaceCurvature,
    /// The point of the face they are read at, where the face stands.
    pub point: Point,
    /// That point's parameters on the face's surface: a hint for the next
    /// query nearby.
    pub uv: Point2,
    /// How far the queried point is from it.
    pub distance: f64,
}

/// The principal curvatures of `face`, as placed and as oriented, at the
/// point of its surface nearest `p`.
///
/// `p` is taken where the face stands. It is carried into the surface's own
/// frame and projected onto the surface: in closed form where the surface
/// has one, over its spans for a B-spline patch, from a seed grid for
/// anything else. A `hint` (surface parameters, such as the
/// [`FaceCurvature::uv`] of a query nearby) is refined from as well, and
/// its foot is kept wherever it is no farther than the global one by more
/// than the confusion distance, so a probe dragged across a surface with
/// several equally near feet (a point on a cylinder's axis) stays on the
/// one it had.
///
/// The foot must lie on the face: inside its trim, or on its boundary
/// within the face's tolerance and the trim's default deflection. One
/// outside it is refused rather than moved to the nearest point of the
/// boundary: what is asked about is the surface's nearest point. Where the
/// surface passes through the foot at two chart places (a whole circle
/// revolved), the one the face covers is read, whichever the projection
/// found: a face reads one side everywhere.
///
/// The curvatures are signed as [`face_curvature_samples`] signs them:
/// against the face's outward normal, so a convex face reads negative and
/// a cavity positive. The placement's scale divides them, a reversed face
/// turns their sign round (the largest and smallest trading places), and a
/// mirror changes nothing: it carries the outward normal to the image's.
/// A plane reads `0` twice; a cylinder of radius `r` reads `0` along its
/// axis ([`SurfaceCurvature::max_direction`]) and `-1/r` round it.
///
/// Where every direction bends alike (an umbilic: every point of a sphere
/// or a plane, and the pole of a surface of revolution) the two principal
/// curvatures are equal and the directions are any perpendicular pair of
/// tangents; [`SurfaceCurvature::is_umbilic`] says so.
///
/// Where the surface's parameterization degenerates (the pole of a sphere,
/// a B-spline patch with a collapsed row of control points) its own
/// derivatives give no normal. The curvature there is the limit of the
/// curvatures read approaching it along the parameter that does not
/// collapse, which is the curvature of the geometry whenever the geometry
/// is smooth there. Where it has no limit (a cone's apex, where one
/// principal curvature grows without bound) the point is refused.
///
/// # Errors
///
/// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if
/// `face` is not a face;
/// [`OgeomError::Dangling`](ogeom_core::OgeomError::Dangling) if it is not
/// in this model;
/// [`OgeomError::Domain`](ogeom_core::OgeomError::Domain) if `p` is not
/// finite, if the surface's nearest point lies outside the face, or if the
/// surface has no curvature there (an apex).
pub fn face_curvature_at(
    model: &Model,
    face: &Shape,
    p: Point,
    hint: Option<Point2>,
    tol: Tolerances,
) -> OgeomResult<FaceCurvature> {
    if !(p.x.is_finite() && p.y.is_finite() && p.z.is_finite()) {
        ogeom_bail!(Domain, "curvature asked at a point that is not finite");
    }
    FaceCurvatureProbe::new(model, face, tol)?.at(p, hint)
}

/// A face prepared once for reading its curvature at many points, as
/// [`face_curvature_at`] reads it at one: a curvature map over a mesh's
/// vertices, a probe dragged across the face.
///
/// The face's trim, its surface and its placement are drawn when the probe
/// is made, so each [`at`](Self::at) pays for one projection and one
/// curvature reading.
#[derive(Debug)]
pub struct FaceCurvatureProbe<'m> {
    model: &'m Model,
    surface: &'m ogeom_geom::SurfaceGeometry,
    placement: ogeom_math::Transform,
    inverse: ogeom_math::Transform,
    flip: bool,
    reach: f64,
    /// How near `p`, in the surface's own frame, a foot refined from the
    /// hint is kept with no global projection.
    kept_within: f64,
    trim: ogeom_algo::classify::FaceTrim<'m>,
    /// Whether the caller vouches every point asked lies on the face, so
    /// no foot is refused by the trim.
    on_face: bool,
    tol: Tolerances,
    /// What the readings so far have cost: see [`ProbeCounts`].
    readings: core::sync::atomic::AtomicUsize,
    global_projections: core::sync::atomic::AtomicUsize,
    trim_tests: core::sync::atomic::AtomicUsize,
}

/// What a [`FaceCurvatureProbe`]'s readings have cost so far, counted by
/// the work each needed past one projection from its hint and one
/// curvature reading.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
#[non_exhaustive]
pub struct ProbeCounts {
    /// Readings made, refused ones included.
    pub readings: usize,
    /// Readings that projected the point onto the whole surface: no hint
    /// was given, or the hint's foot was farther from the point than the
    /// probe's reach.
    pub global_projections: usize,
    /// Readings that tested the foot against the face's trim in full,
    /// rather than placing it from the trim's box alone.
    pub trim_tests: usize,
}

impl<'m> FaceCurvatureProbe<'m> {
    /// The probe of `face`, its trim drawn at the tolerances' default
    /// deflection.
    ///
    /// # Errors
    ///
    /// [`OgeomError::Construction`](ogeom_core::OgeomError::Construction) if
    /// `face` is not a face;
    /// [`OgeomError::Dangling`](ogeom_core::OgeomError::Dangling) if it is
    /// not in this model, or its trim does not resolve.
    pub fn new(model: &'m Model, face: &'m Shape, tol: Tolerances) -> OgeomResult<Self> {
        if model.kind_of(face)? != ShapeType::Face {
            ogeom_bail!(Construction, "expected a face");
        }
        let Some(NodeData::Face(data)) = model.node(face).map(|n| n.data()) else {
            ogeom_bail!(Construction, "expected a face");
        };
        let Some(surface) = model.geometry().surface(data.surface) else {
            ogeom_bail!(Dangling, "face refers to a surface not in this model");
        };
        let placement = face.transform(model.datums())?;
        let trim = ogeom_algo::classify::FaceTrim::of(
            model,
            face,
            ogeom_mesh::Deflection::for_tolerances(tol),
            tol,
        )?;
        Ok(Self {
            model,
            surface,
            placement,
            inverse: placement.inverse()?,
            flip: face.orientation() == Orientation::Reversed,
            reach: tol.confusion().max(data.tolerance.get()),
            kept_within: tol.confusion(),
            trim,
            on_face: false,
            tol,
            readings: core::sync::atomic::AtomicUsize::new(0),
            global_projections: core::sync::atomic::AtomicUsize::new(0),
            trim_tests: core::sync::atomic::AtomicUsize::new(0),
        })
    }

    /// What this probe's readings have cost so far: how many it made, and
    /// how many needed a global projection or a full test of the trim.
    #[must_use]
    pub fn counts(&self) -> ProbeCounts {
        use core::sync::atomic::Ordering::Relaxed;
        ProbeCounts {
            readings: self.readings.load(Relaxed),
            global_projections: self.global_projections.load(Relaxed),
            trim_tests: self.trim_tests.load(Relaxed),
        }
    }

    /// The probe, told that every point asked lies on the face within
    /// `reach` (a mesh's vertices rounded to `f32`, say): a foot refined
    /// from the hint within `reach` of the point is kept, no global
    /// projection made. A `reach` below the confusion distance, or not a
    /// number, is the confusion distance.
    ///
    /// A reading then differs from [`face_curvature_at`]'s only where the
    /// surface comes back within `reach` of the point somewhere other than
    /// near the hint's foot: a fold of the surface thinner than `reach`.
    #[must_use]
    pub fn with_reach(mut self, reach: f64) -> Self {
        let scale = self.placement.scale_factor().abs();
        self.kept_within = reach.max(self.tol.confusion() * scale) / scale;
        self
    }

    /// The probe, told that every point asked lies on the face (a vertex
    /// of the face's own mesh, say): [`at`](Self::at) never refuses a foot
    /// as outside the face.
    ///
    /// A reading is then [`face_curvature_at`]'s wherever that one is not
    /// refused. A point whose foot lies off the face is read there instead
    /// of refused: the surface's curvature past the face's boundary. Where
    /// the surface covers the foot at two chart places, the trim still
    /// picks the one the face covers.
    #[must_use]
    pub fn on_face(mut self) -> Self {
        self.on_face = true;
        self
    }

    /// The curvature of the face at the point of its surface nearest `p`,
    /// as [`face_curvature_at`]`(model, face, p, hint, tol)` reads it.
    ///
    /// Where the foot refined from `hint` is within the confusion distance
    /// of `p` (a point on the surface, such as a vertex of the face's own
    /// mesh), no global projection is made: none could be nearer by more
    /// than the confusion distance, so the hint's foot is the one
    /// [`face_curvature_at`] keeps. [`with_reach`](Self::with_reach)
    /// widens that distance for points known to lie off the surface by
    /// more.
    ///
    /// # Errors
    ///
    /// As [`face_curvature_at`].
    pub fn at(&self, p: Point, hint: Option<Point2>) -> OgeomResult<FaceCurvature> {
        use core::sync::atomic::Ordering::Relaxed;
        let tol = self.tol;
        self.readings.fetch_add(1, Relaxed);
        if !(p.x.is_finite() && p.y.is_finite() && p.z.is_finite()) {
            ogeom_bail!(Domain, "curvature asked at a point that is not finite");
        }
        let local = self.inverse.apply(p);

        let near = hint.and_then(|hint| {
            ogeom_algo::project_on_surface_from(self.surface, local, (hint.x, hint.y), tol).ok()
        });
        let foot = match near {
            Some(near) if near.distance <= self.kept_within => near,
            near => {
                // The grid only seeds a surface with neither a closed form
                // nor spans; 32 a side tells the near and far sides of a
                // folded surface apart, as the face classifier finds.
                self.global_projections.fetch_add(1, Relaxed);
                let global = ogeom_algo::project_on_surface(self.surface, local, 32, tol)?;
                match near {
                    Some(near) if near.distance <= global.distance + tol.confusion() => near,
                    _ => global,
                }
            }
        };

        // A surface covering the foot twice (a whole circle revolved) has
        // it at a second chart place with the opposite normal: the one the
        // face covers is read, so a face reads one side everywhere. A probe
        // told its points lie on the face still takes that place, and only
        // skips the refusal.
        // Told the point lies on the face, the probe refuses nothing, and
        // where the trim's box alone gives the place the trim would answer
        // with, In or On, the surface is not read for which.
        let boxed = if self.on_face {
            self.trim.place_in_box(foot.parameters)
        } else {
            None
        };
        let (held, (u, v)) = match boxed {
            Some(place) => (ogeom_algo::Containment::In, place),
            None => {
                self.trim_tests.fetch_add(1, Relaxed);
                self.trim
                    .holds_in_space(self.model, foot.parameters, self.reach, tol)?
            }
        };
        if !self.on_face && held == ogeom_algo::Containment::Out {
            ogeom_bail!(
                Domain,
                "the nearest point of the surface, at ({}, {}), lies outside the face",
                foot.parameters.0,
                foot.parameters.1
            );
        }

        let covers = |s: f64, w: f64| {
            self.trim
                .holds(self.model, (s, w), self.reach, tol)
                .unwrap_or(ogeom_algo::Containment::Out)
        };
        let curvature = surface_curvature_or_limit(self.surface, u, v, &covers, tol)?;
        Ok(FaceCurvature {
            curvature: placed(&curvature, &self.placement, self.flip, tol)?,
            point: self.placement.apply(foot.point),
            uv: Point2::new(u, v),
            distance: foot.distance * self.placement.scale_factor(),
        })
    }
}

/// The surface's curvature at `(u, v)`, or where its parameterization
/// degenerates there, the limit of it approaching along the parameter
/// that does not collapse.
///
/// The surface is read twice, a ten-thousandth and a hundred-thousandth of
/// that parameter's range in from the point, from the side the face lies
/// on by `covers`: a surface whose chart runs on past the face (a whole
/// circle revolved, its far half the other side of the same points) is
/// read on the face, not on the far side. Where the two readings agree
/// to a hundredth (a smooth surface's curvature changes by the step's
/// order between them, an apex's by the steps' ratio) the curvatures and
/// the normal are carried on to the point along the line through them,
/// and the directions are laid in the tangent plane of that normal.
fn surface_curvature_or_limit(
    surface: &ogeom_geom::SurfaceGeometry,
    u: f64,
    v: f64,
    covers: &dyn Fn(f64, f64) -> ogeom_algo::Containment,
    tol: Tolerances,
) -> OgeomResult<SurfaceCurvature> {
    // The curvature reads the surface's normal, which is refused exactly
    // where `is_degenerate_at` would say the surface degenerates: the same
    // tangents held to the same bound. A reading is therefore one at a
    // point that does not degenerate, with no separate test.
    if let Ok(c) = surface.curvature_at(u, v, tol) {
        return Ok(c);
    }
    let ((ua, ub), (va, vb)) = surface.domain();
    let (du, dv) = surface.d1_at(u, v, tol)?;
    // The parameter whose derivative survives is the one to approach along,
    // inward from whichever end of its range is nearer, unless the face
    // lies the other way. A periodic parameter has no end to keep within.
    let along_v = du.magnitude() <= dv.magnitude();
    let (at, (lo, hi), periodic) = if along_v {
        (v, (va, vb), surface.is_periodic_v())
    } else {
        (u, (ua, ub), surface.is_periodic_u())
    };
    let span = if (hi - lo).is_finite() { hi - lo } else { 1.0 };
    let toward = |inward: f64, fraction: f64| -> (f64, f64) {
        let t = (inward * fraction).mul_add(span, at);
        let t = if periodic { t } else { t.clamp(lo, hi) };
        if along_v { (u, t) } else { (t, v) }
    };
    // Which side the face is on, from the nearest step at which the two
    // sides read differently: a step inside the trim's band of the point
    // reads On both ways.
    let nearer = if at - lo <= hi - at { 1.0 } else { -1.0 };
    let rank = |inward: f64, fraction: f64| {
        let (s, w) = toward(inward, fraction);
        match covers(s, w) {
            ogeom_algo::Containment::In => 0,
            ogeom_algo::Containment::On => 1,
            ogeom_algo::Containment::Out => 2,
        }
    };
    let inward = [1e-5, 1e-4, 1e-3, 1e-2]
        .into_iter()
        .find_map(|fraction| {
            let (ahead, behind) = (rank(nearer, fraction), rank(-nearer, fraction));
            (ahead != behind).then_some(if ahead < behind { nearer } else { -nearer })
        })
        .unwrap_or(nearer);
    let read = |fraction: f64| -> Option<SurfaceCurvature> {
        let (s, w) = toward(inward, fraction);
        surface.curvature_at(s, w, tol).ok()
    };
    let (Some(far), Some(near)) = (read(1e-4), read(1e-5)) else {
        ogeom_bail!(
            Domain,
            "the surface has no normal near ({u}, {v}), so no curvature there"
        );
    };
    let agree = |a: f64, b: f64| (a - b).abs() <= 1e-2 * a.abs().max(b.abs()) + tol.angular();
    if !(agree(far.max, near.max) && agree(far.min, near.min)) {
        ogeom_bail!(
            Domain,
            "the surface's curvature grows without bound towards ({u}, {v}), an apex"
        );
    }
    // Each reading is the limit plus a term of the step's order: on the
    // line through them, the step's ninth past the nearer.
    let on = |far: f64, near: f64| (near - far).mul_add(1.0 / 9.0, near);
    let (max, min) = (on(far.max, near.max), on(far.min, near.min));
    let towards = |far: Direction, near: Direction| -> Vector {
        (near.vector() - far.vector()) * (1.0 / 9.0) + near.vector()
    };
    let normal = Direction::new(towards(far.normal, near.normal), tol)?;
    let n = normal.vector();
    let d = near.max_direction.vector();
    let max_direction = Direction::new(d - n * d.dot(n), tol)?;
    let min_direction = Direction::new(n.cross(max_direction.vector()), tol)?;
    Ok(if max >= min {
        SurfaceCurvature {
            max,
            min,
            max_direction,
            min_direction,
            normal,
        }
    } else {
        SurfaceCurvature {
            max: min,
            min: max,
            max_direction: min_direction,
            min_direction: max_direction,
            normal,
        }
    })
}

/// A curvature read in a surface's own frame, carried to where its face
/// stands and signed against the face's normal there.
///
/// A similarity `s R` maps the normal `n` to the direction of `s R n`, and
/// every normal curvature `k` to `k / s` against it. A mirror among them
/// changes neither: it carries the outward normal to the image's outward
/// normal, as the mesher carries it. Turning the normal round for a
/// reversed face negates the curvatures, and the largest and smallest
/// trade places.
fn placed(
    c: &SurfaceCurvature,
    placement: &ogeom_math::Transform,
    flip: bool,
    tol: Tolerances,
) -> OgeomResult<SurfaceCurvature> {
    let carry = |d: Direction| Direction::new(placement.apply_vector(d.vector()), tol);
    let sign = if flip { -1.0 } else { 1.0 };
    let scale = placement.scale_factor();
    let (a, b) = (sign * c.max / scale, sign * c.min / scale);
    let normal = carry(c.normal)?;
    let normal = if flip { -normal } else { normal };
    let (max_direction, min_direction) = (carry(c.max_direction)?, carry(c.min_direction)?);
    Ok(if a >= b {
        SurfaceCurvature {
            max: a,
            min: b,
            max_direction,
            min_direction,
            normal,
        }
    } else {
        SurfaceCurvature {
            max: b,
            min: a,
            max_direction: min_direction,
            min_direction: max_direction,
            normal,
        }
    })
}
