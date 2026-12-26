//! Trims carried exactly from a placed face's chart to its rebuilt
//! surface's.
//!
//! A similarity `T` (a move, a turn, a uniform scale, a mirror) carries
//! each kind of surface to one of the same kind, and the two charts are
//! related by an affine map `φ` with `S'(φ(u, v)) = T(S(u, v))`: a plane's
//! by the change of frame, scaled; a turned kind's angle by a phase and a
//! sense, its height or latitude by a sense and the scale; a spline
//! patch's by the identity. `φ` is read off the two surfaces' frames and
//! radii, which settle it for every point at once, so nothing rests on
//! where the surfaces were sampled. Each edge's curve moves by `T` with
//! its parameter scaled where it is a length, and a pcurve `p` becomes
//! `q(α·t) = φ(p(t))` in its own form: the same points of the same edge
//! at the same parameters, however narrow a lobe of the trim is.

use super::Restate;
use ogeom_core::{OgeomResult, Tolerances};
use ogeom_geom::{Curve, Curve3d as _, PlanarCurve, Surface as _, SurfaceGeometry, Transformable};
use ogeom_math::{Direction, Frame, Matrix2, Transform, Vector, Vector2};
use ogeom_topo::{EdgeRepr, Model, NodeData, Shape};

/// How far from exact two frames, radii or parameter maps may stand and
/// still be read as related by the map: rounding, relative to the
/// magnitudes in play. Every frame compared here was built by the same
/// few operations from the other, so they agree to a few units in the
/// last place, which no test of the geometry can tell from equality.
const ROUNDING: f64 = 64.0 * f64::EPSILON;

/// The affine map `φ(p) = linear·p + offset` from an old chart onto the
/// chart of its surface's image.
#[derive(Debug, Clone, Copy)]
pub(super) struct ChartMap {
    linear: Matrix2,
    offset: Vector2,
}

impl ChartMap {
    /// The map from `old`'s chart onto `new`'s, where `new` is `old`
    /// carried by `placement`: a surface of the same kind whose frame,
    /// radii and structure are `old`'s moved by it, whichever way `new`'s
    /// frame turns. `None` where `new` is not that, or the kind's chart
    /// does not move by an affine map.
    pub(super) fn between(
        old: &SurfaceGeometry,
        placement: &Transform,
        new: &SurfaceGeometry,
        tol: Tolerances,
    ) -> Option<Self> {
        let s = placement.scale_factor().abs();
        if !(s.is_finite() && s > 0.0) {
            return None;
        }
        let image = |d: Direction| placement.apply_vector(d.vector()) / s;
        let map = match (old, new) {
            (SurfaceGeometry::Trimmed(a), SurfaceGeometry::Trimmed(b)) => {
                return Self::between(a.basis(), placement, b.basis(), tol);
            }
            // A trim restricts its basis's chart and keeps its parameters.
            (_, SurfaceGeometry::Trimmed(b)) => {
                return Self::between(old, placement, b.basis(), tol);
            }
            (SurfaceGeometry::Trimmed(a), _) => {
                return Self::between(a.basis(), placement, new, tol);
            }
            (SurfaceGeometry::Plane(a), SurfaceGeometry::Plane(b)) => {
                plane_map(a.plane().frame(), b.plane().frame(), placement, s)?
            }
            (SurfaceGeometry::Cylinder(a), SurfaceGeometry::Cylinder(b)) => {
                let (fa, fb) = (a.cylinder().frame(), b.cylinder().frame());
                let ra = a.cylinder().radius();
                let turn = turned(fa, fb, &image)?;
                let along = along_axis(fa, fb, placement, s, ra)?;
                same(b.cylinder().radius(), s * ra)?;
                Self::diagonal((turn.sense, turn.phase), (along.sense * s, along.offset))
            }
            (SurfaceGeometry::Cone(a), SurfaceGeometry::Cone(b)) => {
                let (ca, cb) = (a.cone(), b.cone());
                let (fa, fb) = (ca.frame(), cb.frame());
                let turn = turned(fa, fb, &image)?;
                let along = along_axis(fa, fb, placement, s, ca.reference_radius())?;
                // The radius at height `h` is `r0 + h·tan(a)`; at the image
                // height `σ·s·h + δ` the new cone's must be `s` times it for
                // every `h`: `σ·tan(a') = tan(a)` and `r0' + δ·tan(a') = s·r0`.
                let (ta, tb) = (ca.half_angle().tan(), cb.half_angle().tan());
                same(along.sense * tb, ta)?;
                same(
                    along.offset.mul_add(tb, cb.reference_radius()),
                    s * ca.reference_radius(),
                )?;
                Self::diagonal((turn.sense, turn.phase), (along.sense * s, along.offset))
            }
            (SurfaceGeometry::Sphere(a), SurfaceGeometry::Sphere(b)) => {
                let (fa, fb) = (a.sphere().frame(), b.sphere().frame());
                let turn = turned(fa, fb, &image)?;
                let radius = a.sphere().radius();
                centred(fa, fb, placement, s * radius)?;
                same(b.sphere().radius(), s * radius)?;
                // The latitude's sine runs along the axis, its cosine out
                // from it: a reversed axis negates the latitude.
                Self::diagonal((turn.sense, turn.phase), (turn.axis, 0.0))
            }
            (SurfaceGeometry::Torus(a), SurfaceGeometry::Torus(b)) => {
                let (ta, tb) = (a.torus(), b.torus());
                let (fa, fb) = (ta.frame(), tb.frame());
                let turn = turned(fa, fb, &image)?;
                centred(
                    fa,
                    fb,
                    placement,
                    s * (ta.major_radius() + ta.minor_radius()),
                )?;
                same(tb.major_radius(), s * ta.major_radius())?;
                same(tb.minor_radius(), s * ta.minor_radius())?;
                // As on the sphere, the tube's angle has its sine along the
                // axis.
                Self::diagonal((turn.sense, turn.phase), (turn.axis, 0.0))
            }
            (SurfaceGeometry::BSpline(_), SurfaceGeometry::BSpline(_)) => {
                // Moving every control point by `T` moves every point of
                // the patch by it at the same parameters, weights and knots
                // unchanged.
                image_of(old, placement, new, tol)?;
                Self::diagonal((1.0, 0.0), (1.0, 0.0))
            }
            (SurfaceGeometry::Revolution(a), SurfaceGeometry::Revolution(_)) => {
                // Turning about the image axis by the same angle reaches
                // the image of every turned point (under a reflection the
                // axis is carried reversed, which turns the rotation back
                // the right way); the profile's parameter moves as its own.
                image_of(old, placement, new, tol)?;
                Self::diagonal((1.0, 0.0), (parameter_scale(a.curve(), s), 0.0))
            }
            (SurfaceGeometry::Extrusion(a), SurfaceGeometry::Extrusion(_)) => {
                // `C(u) + v·d` moves to `T(C)(α·u) + (s·v)·R(d)`.
                image_of(old, placement, new, tol)?;
                Self::diagonal((parameter_scale(a.curve(), s), 0.0), (s, 0.0))
            }
            (SurfaceGeometry::Offset(a), SurfaceGeometry::Offset(b)) => {
                // `B + d·N` with `N` the unit `Bu × Bv`. Where the basis's
                // chart moves by `φ`, the image basis's normal at `φ(u, v)`
                // is `R(N)` times the sign of `det φ · det R`, so the image
                // is the offset by `s·d` times that sign, read the same.
                let basis = Self::between(a.basis(), placement, b.basis(), tol)?;
                let reflects = !placement.preserves_handedness();
                let sign = if basis.turns_over() != reflects {
                    -1.0
                } else {
                    1.0
                };
                same(b.distance(), sign * s * a.distance())?;
                basis
            }
            _ => return None,
        };
        map.into_period(old, new)
    }

    /// The map `(u, v) -> (a·u + b, c·v + d)`.
    fn diagonal((a, b): (f64, f64), (c, d): (f64, f64)) -> Self {
        Self {
            linear: Matrix2::new([[a, 0.0], [0.0, c]]),
            offset: Vector2::new(b, d),
        }
    }

    /// This map shifted by whole periods of `new`'s chart so that it
    /// takes `old`'s domain onto `new`'s, in each direction that closes
    /// on itself: the same points, read in the period the new chart
    /// states.
    fn into_period(mut self, old: &SurfaceGeometry, new: &SurfaceGeometry) -> Option<Self> {
        let (old_u, old_v) = old.domain();
        let (new_u, new_v) = new.domain();
        for (k, (from, to, periodic)) in [
            (old_u, new_u, new.is_periodic_u()),
            (old_v, new_v, new.is_periodic_v()),
        ]
        .into_iter()
        .enumerate()
        {
            if !periodic {
                continue;
            }
            let period = to.1 - to.0;
            if !(period.is_finite() && period > 0.0 && from.0.is_finite() && from.1.is_finite()) {
                return None;
            }
            let (rate, shift) = (self.linear.rows[k][k], self.offset_at(k));
            let low = rate.mul_add(from.0, shift).min(rate.mul_add(from.1, shift));
            let turns = ((to.0 - low) / period).round();
            self.set_offset(k, turns.mul_add(period, shift));
        }
        Some(self)
    }

    fn offset_at(&self, k: usize) -> f64 {
        if k == 0 { self.offset.x } else { self.offset.y }
    }

    fn set_offset(&mut self, k: usize, value: f64) {
        if k == 0 {
            self.offset.x = value;
        } else {
            self.offset.y = value;
        }
    }

    /// Whether the map turns the chart over: a ring that keeps the face
    /// on its left in the old chart keeps it on its right in the new one.
    pub(super) fn turns_over(&self) -> bool {
        self.linear.determinant() < 0.0
    }

    /// The pcurve `q` with `q(α·t) = φ(p(t))` over `range`, in `p`'s own
    /// form wherever that form states it; `None` where none does, or the
    /// image is degenerate.
    pub(super) fn carry(
        &self,
        pcurve: &PlanarCurve,
        alpha: f64,
        range: (f64, f64),
        tol: Tolerances,
    ) -> Option<PlanarCurve> {
        pcurve
            .affine_image((self.linear, self.offset), (alpha, 0.0), range, tol)
            .ok()
            .flatten()
    }
}

/// The plane map: the image point `T(o) + s·u·R(x) + s·v·R(y)` read in the
/// new frame, where both frames' `x` and `y` span the same plane and `T(o)`
/// lies on it.
fn plane_map(old: Frame, new: Frame, placement: &Transform, s: f64) -> Option<ChartMap> {
    let image = |d: Direction| placement.apply_vector(d.vector()) / s;
    let (rx, ry) = (image(old.x()), image(old.y()));
    let (x, y, z) = (new.x().vector(), new.y().vector(), new.z().vector());
    let off = placement.apply(old.origin()) - new.origin();
    let reach = off.magnitude() + placement.apply(old.origin()).to_vector().magnitude();
    if rx.dot(z).abs() > ROUNDING
        || ry.dot(z).abs() > ROUNDING
        || off.dot(z).abs() > ROUNDING * reach.max(1.0)
    {
        return None;
    }
    Some(ChartMap {
        linear: Matrix2::new([
            [s * rx.dot(x), s * ry.dot(x)],
            [s * rx.dot(y), s * ry.dot(y)],
        ]),
        offset: Vector2::new(off.dot(x), off.dot(y)),
    })
}

/// How a turned kind's angle moves: `u' = sense·u + phase`, and whether
/// the axis turned over (`axis` is `-1`).
struct Turn {
    sense: f64,
    phase: f64,
    axis: f64,
}

/// The turn between two frames about a shared axis: the old `x` and `y`
/// carried by the placement lie in the new frame's `xy` plane, the old `x`
/// at angle `phase` from the new `x`, and the old `y` a quarter turn on
/// from it one way (`sense` 1) or the other (`sense` -1). Then
/// `cos u·R(x) + sin u·R(y) = cos u'·x' + sin u'·y'` at `u' = sense·u +
/// phase`, for every `u`.
fn turned(old: Frame, new: Frame, image: &dyn Fn(Direction) -> Vector) -> Option<Turn> {
    let (rx, ry, rz) = (image(old.x()), image(old.y()), image(old.z()));
    let (x, y, z) = (new.x().vector(), new.y().vector(), new.z().vector());
    if rx.dot(z).abs() > ROUNDING || ry.dot(z).abs() > ROUNDING {
        return None;
    }
    let (c, s) = (rx.dot(x), rx.dot(y));
    let quarter = x * -s + y * c;
    let sense = if ry.dot(quarter) < 0.0 { -1.0 } else { 1.0 };
    if (rx - (x * c + y * s)).magnitude() > ROUNDING
        || (ry - quarter * sense).magnitude() > ROUNDING
    {
        return None;
    }
    let axis = if rz.dot(z) < 0.0 { -1.0 } else { 1.0 };
    if (rz - z * axis).magnitude() > ROUNDING {
        return None;
    }
    Some(Turn {
        sense,
        phase: s.atan2(c),
        axis,
    })
}

/// How a height along the axis moves: `h' = sense·s·h + offset`, where
/// the old origin carried by the placement lies on the new axis, `offset`
/// along it.
struct Along {
    sense: f64,
    offset: f64,
}

fn along_axis(old: Frame, new: Frame, placement: &Transform, s: f64, radius: f64) -> Option<Along> {
    let z = new.z().vector();
    let rz = placement.apply_vector(old.z().vector()) / s;
    let sense = if rz.dot(z) < 0.0 { -1.0 } else { 1.0 };
    let at = placement.apply(old.origin());
    let off = at - new.origin();
    let offset = off.dot(z);
    let reach = (at.to_vector().magnitude() + off.magnitude() + s * radius).max(1.0);
    if (off - z * offset).magnitude() > ROUNDING * reach {
        return None;
    }
    Some(Along { sense, offset })
}

/// Whether the old centre carried by the placement is the new one.
fn centred(old: Frame, new: Frame, placement: &Transform, size: f64) -> Option<()> {
    let at = placement.apply(old.origin());
    let reach = (at.to_vector().magnitude() + size).max(1.0);
    (at.distance(new.origin()) <= ROUNDING * reach).then_some(())
}

/// Whether two lengths, or two slopes, agree to rounding.
fn same(a: f64, b: f64) -> Option<()> {
    ((a - b).abs() <= ROUNDING * a.abs().max(b.abs()).max(1.0)).then_some(())
}

/// Whether `new` is `old` carried by the placement, as the placement
/// carries it, structure for structure: what settles the chart map of a
/// kind built from curves or control points.
fn image_of(
    old: &SurfaceGeometry,
    placement: &Transform,
    new: &SurfaceGeometry,
    tol: Tolerances,
) -> Option<()> {
    (old.transformed(placement, tol).ok()? == *new).then_some(())
}

/// The factor `α` with `T(c)(α·t) = T(c(t))` for every `t`, where `T` has
/// scale `s`: `s` for a curve whose parameter is a length (a line, a
/// parabola), one for an angle or a spline's parameter, the basis's for a
/// trim or an offset.
fn parameter_scale(curve: &Curve, s: f64) -> f64 {
    match curve {
        Curve::Line(_) | Curve::Parabola(_) => s,
        Curve::Circle(_)
        | Curve::Ellipse(_)
        | Curve::Hyperbola(_)
        | Curve::BSpline(_)
        | Curve::Helix(_)
        | Curve::OnSurface(_) => 1.0,
        Curve::Offset(c) => parameter_scale(c.basis(), s),
        Curve::Trimmed(c) => parameter_scale(c.basis(), s),
    }
}

/// The factor `α` carrying the edge's old parameter onto its rebuilt
/// curve's: the old curve's `old_range`, placed by `placement`, is the
/// rebuilt `curve` over `range` with `curve(α·t) = placement(old(t))`.
/// `None` where the rebuilt curve is not the old one carried by the
/// placement, or its range is not the old one moved by `α`.
pub(super) fn edge_scale(
    old: &Curve,
    old_range: (f64, f64),
    placement: &Transform,
    curve: &Curve,
    range: (f64, f64),
    tol: Tolerances,
) -> Option<f64> {
    if old.transformed(placement, tol).ok()? != *curve {
        return None;
    }
    let s = placement.scale_factor().abs();
    let alpha = parameter_scale(old, s);
    // A trim's range is carried with its basis's domain, which states
    // the factor only where that domain is finite; the rebuilt range and
    // domain are held to it here.
    let (from, to) = (old.domain(), curve.domain());
    for (a, b) in [
        (old_range.0, range.0),
        (old_range.1, range.1),
        (from.0, to.0),
        (from.1, to.1),
    ] {
        if a.is_finite() || b.is_finite() {
            same(alpha * a, b)?;
        }
    }
    Some(alpha)
}

/// The rebuilt surface a face's trims are carried onto, with the map
/// carrying them, where the rebuild keeps the face's surface as the
/// placement carries it: `whole` is the old surface placed, `bounded` it
/// held to the face's window, `patch` what the rebuild made of it.
///
/// A kept surface is the placed one (on its right-handed twin where the
/// placement reflects an analytic one), bounded as [`super::bounded_over`]
/// bounds it to the window of the hulls of the face's trims carried by
/// the map: every point of every trim lies in it, where a window read off
/// the trims at samples can leave a lobe of one outside. Where a trim has
/// no hull, it is the placed surface over its whole domain. `None` under
/// an affine map, for a restatement that converts, and wherever the map is
/// not proved.
#[allow(clippy::too_many_arguments)]
pub(super) fn face_chart(
    model: &Model,
    face: &Shape,
    restate: Restate<'_>,
    affine: bool,
    old: &SurfaceGeometry,
    placement: &Transform,
    (whole, bounded, patch): (&SurfaceGeometry, &SurfaceGeometry, &SurfaceGeometry),
    tol: Tolerances,
) -> OgeomResult<Option<(SurfaceGeometry, ChartMap)>> {
    if affine {
        return Ok(None);
    }
    // The placement read here is the face occurrence's; a surface placed
    // within the face as well is not the surface that placement moves.
    let Some(NodeData::Face(data)) = model.node(face).map(|n| n.data()) else {
        return Ok(None);
    };
    if !data.location.is_identity() {
        return Ok(None);
    }
    let candidate = match restate {
        Restate::Keep => super::on_right_handed_frame(whole, tol)?.unwrap_or_else(|| whole.clone()),
        Restate::With(..) if patch == bounded => whole.clone(),
        Restate::With(..) => return Ok(prove(old, placement, patch.clone(), tol)),
        _ => return Ok(None),
    };
    let Some(map) = ChartMap::between(old, placement, &candidate, tol) else {
        return Ok(None);
    };
    let Some(((u0, u1), (v0, v1))) = trims_window(model, face, data.surface, &map, tol)? else {
        return Ok(Some((candidate, map)));
    };
    if u1 - u0 <= tol.confusion() || v1 - v0 <= tol.confusion() {
        return Ok(Some((candidate, map)));
    }
    let Ok((held, _)) = super::bounded_over(&candidate, (u0, u1), (v0, v1), tol) else {
        return Ok(Some((candidate, map)));
    };
    Ok(prove(old, placement, held, tol).or(Some((candidate, map))))
}

/// `new` with the map from `old`'s chart onto it, where it is proved.
fn prove(
    old: &SurfaceGeometry,
    placement: &Transform,
    new: SurfaceGeometry,
    tol: Tolerances,
) -> Option<(SurfaceGeometry, ChartMap)> {
    ChartMap::between(old, placement, &new, tol).map(|map| (new, map))
}

/// The box in the new chart of the face's trims on `surface`, carried by
/// `map`: the box of the images of their hulls' points, which holds every
/// point of every trim, an affine map carrying a hull onto the hull of the
/// image. `None` where a trim has no hull, or the face has none.
///
/// # Errors
///
/// If the face's edges cannot be read.
fn trims_window(
    model: &Model,
    face: &Shape,
    surface: ogeom_topo::SurfaceId,
    map: &ChartMap,
    tol: Tolerances,
) -> OgeomResult<Option<super::ChartWindow>> {
    use ogeom_topo::{Filter, ShapeType, explore};
    let (mut u, mut v) = (
        (f64::INFINITY, f64::NEG_INFINITY),
        (f64::INFINITY, f64::NEG_INFINITY),
    );
    for edge in explore(model, face, Filter::OfType(ShapeType::Edge))? {
        let Some(data) = model.node(&edge).and_then(|n| n.data().as_edge()) else {
            return Ok(None);
        };
        let (ids, range) = match data.pcurve_for(surface, edge.location()) {
            Some(EdgeRepr::PCurve { curve, range, .. }) => ([Some(*curve), None], *range),
            Some(EdgeRepr::Seam {
                forward,
                reversed,
                range,
                ..
            }) => ([Some(*forward), Some(*reversed)], *range),
            _ => return Ok(None),
        };
        for id in ids.into_iter().flatten() {
            let Some(pcurve) = model.geometry().pcurve(id) else {
                return Ok(None);
            };
            let Some(hull) = ogeom_mesh::chart_curve_hull(pcurve, range, tol) else {
                return Ok(None);
            };
            for p in hull {
                let q = map.linear * p.to_vector() + map.offset;
                u = (u.0.min(q.x), u.1.max(q.x));
                v = (v.0.min(q.y), v.1.max(q.y));
            }
        }
    }
    Ok(
        (u.0.is_finite() && u.1.is_finite() && v.0.is_finite() && v.1.is_finite())
            .then_some((u, v)),
    )
}

/// An edge's old pcurve carried onto the new chart.
pub(super) enum Carried {
    /// One pcurve, and the range it is attached over.
    One(PlanarCurve, (f64, f64)),
    /// A seam's two, as the new face's forward and reversed occurrences
    /// read them, and their range.
    Seam(PlanarCurve, PlanarCurve, (f64, f64)),
}

/// The old representation `repr` of an edge on the old face carried by
/// `map`, at the edge's parameter scaled by `alpha`: over `range`, the
/// rebuilt edge's, where the representation runs over `old_range`, the old
/// edge's; over its own range scaled where `old_range` is `None` (a pole,
/// which has no curve). A seam's sides trade places where the map turns
/// the chart over, the face's rings being walked back there. `None` where
/// the representation is not a pcurve or a seam, runs over another range,
/// or has a pcurve no form here carries.
///
/// # Errors
///
/// If the representation's pcurve is not in the model.
pub(super) fn carried(
    model: &Model,
    repr: Option<&EdgeRepr>,
    map: &ChartMap,
    alpha: f64,
    ranges: Option<((f64, f64), (f64, f64))>,
    tol: Tolerances,
) -> OgeomResult<Option<Carried>> {
    let pcurve = |id: ogeom_topo::PCurveId| -> OgeomResult<&PlanarCurve> {
        match model.geometry().pcurve(id) {
            Some(c) => Ok(c),
            None => ogeom_core::ogeom_bail!(Dangling, "pcurve is not in this model"),
        }
    };
    let (own, ids) = match repr {
        Some(EdgeRepr::PCurve { curve, range, .. }) => (*range, [Some(*curve), None]),
        Some(EdgeRepr::Seam {
            forward,
            reversed,
            range,
            ..
        }) => (*range, [Some(*forward), Some(*reversed)]),
        _ => return Ok(None),
    };
    let range = match ranges {
        Some((old_range, range)) => {
            let near = |a: f64, b: f64| (a - b).abs() <= tol.parametric() * a.abs().max(1.0);
            if !(near(own.0, old_range.0) && near(own.1, old_range.1)) {
                return Ok(None);
            }
            range
        }
        None => (alpha * own.0, alpha * own.1),
    };
    let mut sides = Vec::with_capacity(2);
    for id in ids.into_iter().flatten() {
        match map.carry(pcurve(id)?, alpha, own, tol) {
            Some(side) => sides.push(side),
            None => return Ok(None),
        }
    }
    Ok(Some(match (sides.pop(), sides.pop()) {
        (Some(one), None) => Carried::One(one, range),
        (Some(reversed), Some(forward)) if map.turns_over() => {
            Carried::Seam(reversed, forward, range)
        }
        (Some(reversed), Some(forward)) => Carried::Seam(forward, reversed, range),
        _ => return Ok(None),
    }))
}

/// How an edge occurrence's parameter moves onto its rebuilt curve.
pub(super) struct Occurrence {
    /// The factor on the parameter, as [`edge_scale`] proves it.
    pub(super) alpha: f64,
    /// The old edge's range on its curve.
    pub(super) old_range: (f64, f64),
    /// The occurrence's placement's scale.
    pub(super) scale: f64,
}

/// How an edge occurrence's parameter moves onto its rebuilt curve, for
/// the occurrence's own curve and placement; `None` where [`edge_scale`]
/// does not prove it, and for an edge [`check`](crate::check()) reports
/// suspect, its pcurve describing another stretch of the surface than its
/// curve: carried, that pcurve would bound the new face as wrongly as the
/// old, where one derived from the curve does not.
///
/// # Errors
///
/// If the occurrence's placement cannot be composed, or the edge's
/// curves cannot be evaluated.
pub(super) fn occurrence_scale(
    model: &Model,
    edge: &Shape,
    data: &ogeom_topo::EdgeData,
    (curve, range): (&Curve, (f64, f64)),
    tol: Tolerances,
) -> OgeomResult<Option<Occurrence>> {
    let Some(EdgeRepr::Curve3d {
        curve: old,
        range: old_range,
        location,
    }) = data.curve3d()
    else {
        return Ok(None);
    };
    let Some(geometry) = model.geometry().curve(*old) else {
        return Ok(None);
    };
    // Asked of the edge where it was built, its length and its tolerance
    // read at one scale.
    let unplaced = edge.located(ogeom_topo::Location::identity());
    if crate::check::edge_spanned_past(model, &unplaced, tol)?.is_some() {
        return Ok(None);
    }
    let placement = edge.transform(model.datums())? * location.composed(model.datums())?;
    let scale = placement.scale_factor().abs();
    Ok(
        edge_scale(geometry, *old_range, &placement, curve, range, tol).map(|alpha| Occurrence {
            alpha,
            old_range: *old_range,
            scale,
        }),
    )
}

/// An edge whose pcurves were carried by a placement of scale `scale`
/// held to its old tolerance scaled with it, and its vertices with it:
/// every gap between its descriptions is its old one scaled, which the
/// old tolerance covered. A tolerance at the model's least is the
/// arithmetic's own and is not scaled.
///
/// # Errors
///
/// If the edge or a vertex of it is not in the model.
pub(super) fn widen_by_scale(
    model: &mut Model,
    edge: &Shape,
    old: ogeom_core::Tolerance,
    scale: f64,
    tol: Tolerances,
) -> OgeomResult<()> {
    if scale <= 1.0 || old.get() <= tol.least_tolerance() {
        return Ok(());
    }
    let Ok(wider) = ogeom_core::Tolerance::new(old.get() * scale) else {
        return Ok(());
    };
    model.widen(edge, wider)?;
    for vertex in model.ordered_children_of(edge)? {
        model.widen(&vertex, wider)?;
    }
    Ok(())
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use ogeom_geom::{
        ConeSurface, CylinderSurface, ExtrusionSurface, LineCurve, OffsetSurface, PlaneSurface,
        RevolutionSurface, SphereSurface, TorusSurface,
    };
    use ogeom_math::{Axis, Cone, Cylinder, Plane, Point, Point2, Sphere, Torus};

    const T: Tolerances = Tolerances::millimetres();

    fn frame() -> Frame {
        let z = Direction::new(Vector::new(0.2, -0.3, 1.0), T).unwrap();
        Frame::about(Point::new(1.0, 2.0, -0.5), z)
    }

    fn surfaces() -> Vec<SurfaceGeometry> {
        let f = frame();
        let drum: SurfaceGeometry =
            CylinderSurface::new(Cylinder::new(f, 5.0, T).unwrap(), (-2.0, 3.0))
                .unwrap()
                .into();
        let line = Curve::Line(
            LineCurve::over(
                Axis::new(
                    Point::new(6.0, 0.0, 0.0),
                    Direction::new(Vector::new(0.4, 0.0, 1.0), T).unwrap(),
                ),
                -1.0,
                1.0,
            )
            .unwrap(),
        );
        vec![
            PlaneSurface::new(Plane::new(f)).into(),
            drum.clone(),
            ConeSurface::new(Cone::new(f, 4.0, 0.3, T).unwrap(), (-1.0, 1.0))
                .unwrap()
                .into(),
            SphereSurface::new(Sphere::new(f, 10.0, T).unwrap()).into(),
            TorusSurface::new(Torus::new(f, 8.0, 2.0, T).unwrap()).into(),
            RevolutionSurface::new(line.clone(), Axis::new(Point::ORIGIN, Direction::Z), 6.0)
                .unwrap()
                .into(),
            ExtrusionSurface::new(line, Direction::X, 2.0)
                .unwrap()
                .into(),
            SurfaceGeometry::Offset(Box::new(OffsetSurface::new(drum, 1.0).unwrap())),
        ]
    }

    fn placements() -> Vec<Transform> {
        let c = Point::new(0.3, -0.2, 0.1);
        let mirror =
            Transform::plane_mirror(c, Direction::new(Vector::new(1.0, 1.0, 0.5), T).unwrap());
        let turn = Transform::translation(Vector::new(1.0, -2.0, 0.5))
            * Transform::rotation(
                Axis::new(c, Direction::new(Vector::new(1.0, 2.0, 2.0), T).unwrap()),
                0.7,
            );
        let scaled = |k: f64| Transform::scaling(c, k, T).unwrap();
        vec![
            Transform::translation(Vector::new(1.0, 2.0, 3.0)),
            scaled(3.0),
            scaled(-0.5),
            mirror,
            turn * mirror * scaled(0.5),
            turn * scaled(3.0),
        ]
    }

    /// For each kind of surface and each similarity, onto the surface's
    /// image as carried and on a right-handed frame, the chart map names
    /// at every parameter the image of the point the old chart named, and
    /// takes the old domain into the new one where the new one closes.
    #[test]
    fn the_chart_map_names_the_image_of_each_point() {
        for old in surfaces() {
            let ((u0, u1), (v0, v1)) = old.domain();
            let clip = |a: f64, b: f64| (a.max(-2.0), b.min(2.0));
            let ((u0, u1), (v0, v1)) = (clip(u0, u1), clip(v0, v1));
            for t in placements() {
                let carried = old.transformed(&t, T).unwrap();
                let flipped = super::super::on_right_handed_frame(&carried, T).unwrap();
                for new in [Some(carried), flipped].into_iter().flatten() {
                    let map = ChartMap::between(&old, &t, &new, T)
                        .unwrap_or_else(|| panic!("{old:?} under {t:?} onto {new:?}"));
                    let ((a0, a1), (b0, b1)) = new.domain();
                    for i in 0..=6 {
                        for j in 0..=6 {
                            let u = u0 + (u1 - u0) * f64::from(i) / 6.0;
                            let v = v0 + (v1 - v0) * f64::from(j) / 6.0;
                            let want = t.apply(old.point_at(u, v, T).unwrap());
                            let at =
                                Point2::from_vector(map.linear * Vector2::new(u, v) + map.offset);
                            let got = new.point_at(at.x, at.y, T).unwrap();
                            assert!(
                                got.distance(want) <= 1e-9 * want.to_vector().magnitude().max(1.0),
                                "{old:?} under {t:?} at ({u}, {v}): {got:?} against {want:?}"
                            );
                            let slack = 1e-9;
                            if new.is_periodic_u() {
                                assert!(at.x >= a0 - slack && at.x <= a1 + slack, "{at:?}");
                            }
                            if new.is_periodic_v() {
                                assert!(at.y >= b0 - slack && at.y <= b1 + slack, "{at:?}");
                            }
                        }
                    }
                }
            }
        }
    }

    /// A surface that is not the image under the placement, though of the
    /// same kind, has no chart map.
    #[test]
    fn a_surface_that_is_not_the_image_has_no_chart_map() {
        let old: SurfaceGeometry =
            SphereSurface::new(Sphere::new(frame(), 10.0, T).unwrap()).into();
        let t = Transform::scaling(Point::ORIGIN, 3.0, T).unwrap();
        let wrong: SurfaceGeometry =
            SphereSurface::new(Sphere::new(frame(), 10.0, T).unwrap()).into();
        assert!(ChartMap::between(&old, &t, &wrong, T).is_none());
    }
}
