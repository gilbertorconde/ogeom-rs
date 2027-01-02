//! How far an edge's pcurves stand off its curve, and edges' tolerances
//! raised to cover it.
//!
//! An edge's tolerance is the radius about its curve within which every
//! description of the edge lies, each pcurve lifted through its surface
//! included. A producer that fits or projects a pcurve knows its error
//! only where it sampled; these measure it densely, after the fact.

use ogeom_core::{OgeomResult, Tolerance, Tolerances};
use ogeom_geom::{Curve, Curve2d as _, Curve3d as _, PlanarCurve, Surface as _, SurfaceGeometry};
use ogeom_math::{Point, Transform, Vector};
use ogeom_topo::{EdgeRepr, Model, Shape, ShapeType};

mod closed;
pub(crate) use closed::closed_gap;

/// How much wider than the gap it was measured from an edge's tolerance is
/// recorded: a millionth.
const MARGIN: f64 = 1e-6;

/// How far a pcurve, lifted through its surface, stands off an edge's
/// curve: at each of many samples along both ranges alike, the distance
/// between the two points, or where that exceeds `stated`, the distance
/// from the lifted point to the nearest point of the curve's stretch, and
/// the widest peaks between samples searched for their tops, so a stretch
/// of the edge sampled anywhere stays within the answer. Within `stated`,
/// the answer is only known to be within it.
///
/// Unlike [`lifted_gap`](crate::pcurve_fit::lifted_gap), which charges a
/// pcurve for a pace differing from the curve's by more than a sample's
/// step, this measures where the pcurve lies, as `check` does: an iso line
/// run the other way round a closed rim stands on the rim.
///
/// A line, a circle or an ellipse against a line, a circle or an ellipse
/// on a plane, or an iso line of a cylinder, a cone, a sphere or a torus,
/// is answered in closed form where that stands within `stated`: within
/// rounding of what the sampling measures.
///
/// # Errors
///
/// If the curve or the pcurve cannot be evaluated over its range.
pub fn pcurve_gap(
    curve: (&Curve, (f64, f64)),
    pcurve: (&PlanarCurve, (f64, f64)),
    surface: &SurfaceGeometry,
    stated: f64,
    tol: Tolerances,
) -> OgeomResult<f64> {
    let Some((gap, margin)) = closed::closed_gap(curve, pcurve, surface, stated, tol) else {
        return sampled_gap(curve, pcurve, surface, stated, tol);
    };
    if cfg!(debug_assertions) {
        let sampled = sampled_gap(curve, pcurve, surface, stated, tol);
        assert!(
            sampled
                .as_ref()
                .is_ok_and(|s| (gap - s).abs() <= margin && *s <= stated),
            "closed-form pcurve gap {gap:e} (within {margin:e}) against sampled {sampled:?}, \
             stated {stated:e}"
        );
    }
    Ok(gap)
}

/// [`pcurve_gap`] by sampling alone.
pub(crate) fn sampled_gap(
    (curve, range): (&Curve, (f64, f64)),
    (pcurve, pcurve_range): (&PlanarCurve, (f64, f64)),
    surface: &SurfaceGeometry,
    stated: f64,
    tol: Tolerances,
) -> OgeomResult<f64> {
    // The checker's sample counts divide this one, so every point it
    // samples is one of these.
    const SAMPLES: u32 = 256;
    // A sample this close to the widest may stand beside a peak wider
    // than every sample: the stretch either side of it is searched, for
    // at most this many of the widest.
    const NEAR_PEAK: f64 = 0.9;
    const PEAKS: usize = 4;
    // The gap at `f` of the way along, the nearest point of the curve
    // standing in where the same parameter's is past `within`.
    let gap_beyond = |f: f64, within: f64| -> OgeomResult<Option<f64>> {
        let uv = pcurve.point_at(pcurve_range.0 + (pcurve_range.1 - pcurve_range.0) * f, tol)?;
        let Ok(lifted) = surface.point_at(uv.x, uv.y, tol) else {
            return Ok(None);
        };
        let gap = curve
            .point_at(range.0 + (range.1 - range.0) * f, tol)?
            .distance(lifted);
        Ok(Some(if gap > within {
            gap.min(nearest_on_stretch(curve, range, lifted, tol)?)
        } else {
            gap
        }))
    };
    let step = 1.0 / f64::from(SAMPLES);
    let mut widest: f64 = 0.0;
    let mut gaps = Vec::with_capacity(SAMPLES as usize + 1);
    for i in 0..=SAMPLES {
        // A gap no wider than the widest so far changes nothing, and is
        // kept as found.
        let gap = gap_beyond(f64::from(i) * step, widest.max(stated))?;
        if let Some(gap) = gap {
            widest = widest.max(gap);
        }
        gaps.push(gap);
    }
    // A piece of the edge is sampled between these points, so the peaks
    // between them count: the widest local peaks near the widest sample are
    // searched for their tops.
    let sampled = widest;
    let gap_of = |j: Option<usize>| j.and_then(|j| gaps.get(j).copied().flatten());
    let mut peaks: Vec<(f64, usize)> = gaps
        .iter()
        .enumerate()
        .filter_map(|(i, gap)| {
            let gap = (*gap)?;
            let peak = gap >= sampled * NEAR_PEAK
                && gap_of(i.checked_sub(1)).is_none_or(|g| g <= gap)
                && gap_of(Some(i + 1)).is_none_or(|g| g <= gap);
            peak.then_some((gap, i))
        })
        .collect();
    peaks.sort_by(|a, b| b.0.total_cmp(&a.0));
    let gap_at = |f: f64| gap_beyond(f, stated);
    for &(_, i) in peaks.iter().take(PEAKS) {
        #[allow(clippy::cast_precision_loss, reason = "a sample index")]
        let at = i as f64 * step;
        widest = widest.max(peak_about(&gap_at, at, step)?);
    }
    Ok(widest)
}

/// The widest of `gap_at` within a step either side of `at`, by a
/// golden-section search, never less than at `at`.
fn peak_about(
    gap_at: &impl Fn(f64) -> OgeomResult<Option<f64>>,
    at: f64,
    step: f64,
) -> OgeomResult<f64> {
    const ROUNDS: u32 = 40;
    let ratio = (5.0_f64.sqrt() - 1.0) / 2.0;
    let mut widest = gap_at(at)?.unwrap_or(0.0);
    let (mut a, mut b) = ((at - step).max(0.0), (at + step).min(1.0));
    for _ in 0..ROUNDS {
        let (c, d) = (b - (b - a) * ratio, a + (b - a) * ratio);
        let (gc, gd) = (gap_at(c)?.unwrap_or(0.0), gap_at(d)?.unwrap_or(0.0));
        widest = widest.max(gc).max(gd);
        if gc > gd {
            b = d;
        } else {
            a = c;
        }
    }
    Ok(widest)
}

/// The widest `|gap(f)|` for `f` over `[0, 1]`, bounded between samples
/// rather than read only at them.
///
/// The stretch is cut into equal spans and at `breaks` (fractions where a
/// piecewise curve's smoothness drops), and each span is halved until the
/// gap at its middle stands within `settle` of the chord between its ends.
/// Where the gap bends as a parabola across a span, its offset from that
/// chord peaks at the middle and the chord's length peaks at an end, so the
/// span is bounded by its widest sample plus the middle's offset. A span
/// bounded within `floor` is left whole, nothing in it being wanted; one
/// narrower than `finest` is a point at the parameter's resolution, bounded
/// by its samples. A sample that cannot be had (a lift off its surface's
/// domain) leaves its span bounded by the samples it has.
///
/// # Errors
///
/// [`OgeomError::Cancelled`](ogeom_core::OgeomError::Cancelled) if the
/// active watch is cancelled; otherwise as `gap`.
pub(crate) fn widest_refined(
    gap: &impl Fn(f64) -> OgeomResult<Option<Vector>>,
    breaks: &[f64],
    floor: f64,
    settle: f64,
    finest: f64,
) -> OgeomResult<f64> {
    widest_refined_by_two(gap, gap, f64::INFINITY, breaks, floor, settle, finest)
}

/// [`widest_refined`] over two readings of one gap: each span is read by
/// `first`, unless one of its samples that way stands past `past`, when
/// the span and every span halved from it are read by `second` alone. Both
/// must bound the gap from above: a span `first` settles at no more than
/// the widest already found is closed there, `second` having nothing to
/// add to it. A span is never bounded by samples of both, so no sample's choice
/// between them, rounding's included, enters a bound: each is settled as
/// either reading alone would settle it.
///
/// # Errors
///
/// As [`widest_refined`].
pub(crate) fn widest_refined_by_two(
    first: &impl Fn(f64) -> OgeomResult<Option<Vector>>,
    second: &impl Fn(f64) -> OgeomResult<Option<Vector>>,
    past: f64,
    breaks: &[f64],
    floor: f64,
    settle: f64,
    finest: f64,
) -> OgeomResult<f64> {
    const SPANS: u32 = 32;
    let mut cuts: Vec<f64> = (0..=SPANS)
        .map(|i| f64::from(i) / f64::from(SPANS))
        .chain(breaks.iter().copied().filter(|f| *f > 0.0 && *f < 1.0))
        .collect();
    cuts.sort_by(f64::total_cmp);
    cuts.dedup();
    let at = cuts
        .iter()
        .map(|f| first(*f))
        .collect::<OgeomResult<Vec<Option<Vector>>>>()?;
    // A span's ends, the gap at each, and whether it is read by `second`.
    type Span = (f64, f64, Option<Vector>, Option<Vector>, bool);
    let mut spans: Vec<Span> = cuts
        .windows(2)
        .zip(at.windows(2))
        .map(|(f, g)| (f[0], f[1], g[0], g[1], false))
        .collect();
    let beyond = |g: &Option<Vector>| g.is_some_and(|g| g.magnitude() > past);
    // Spans side by side share their ends: each point is read by
    // `second` once.
    let mut read: ogeom_core::FastMap<u64, Option<Vector>> = ogeom_core::FastMap::default();
    let mut once_by_second = |f: f64| -> OgeomResult<Option<Vector>> {
        if let Some(g) = read.get(&f.to_bits()) {
            return Ok(*g);
        }
        let g = second(f)?;
        read.insert(f.to_bits(), g);
        Ok(g)
    };
    let mut widest: f64 = 0.0;
    while let Some((a, b, mut ga, mut gb, mut by_second)) = spans.pop() {
        ogeom_core::progress::checkpoint()?;
        #[cfg(feature = "test-hooks")]
        SPANS_READ.with(|read| read.set(read.get().map(|n| n + 1)));
        let middle = f64::midpoint(a, b);
        let mut gm = if by_second {
            once_by_second(middle)?
        } else {
            first(middle)?
        };
        let adds_nothing = || {
            let (Some(va), Some(vm), Some(vb)) = (ga, gm, gb) else {
                return false;
            };
            let sampled = va.magnitude().max(vm.magnitude()).max(vb.magnitude());
            let bent = (vm - (va + vb) * 0.5).magnitude();
            bent <= settle && sampled + bent <= widest
        };
        if !by_second && (beyond(&ga) || beyond(&gm) || beyond(&gb)) {
            if adds_nothing() {
                continue;
            }
            (ga, gm, gb) = (
                once_by_second(a)?,
                once_by_second(middle)?,
                once_by_second(b)?,
            );
            by_second = true;
        }
        let sampled = [ga, gm, gb]
            .iter()
            .flatten()
            .map(|g| g.magnitude())
            .fold(0.0_f64, f64::max);
        let (Some(va), Some(vm), Some(vb)) = (ga, gm, gb) else {
            widest = widest.max(sampled);
            continue;
        };
        let bent = (vm - (va + vb) * 0.5).magnitude();
        let bound = sampled + bent;
        if bound <= floor || bent <= settle {
            widest = widest.max(bound);
        } else if b - a <= finest {
            widest = widest.max(sampled);
        } else {
            spans.push((a, middle, ga, gm, by_second));
            spans.push((middle, b, gm, gb, by_second));
        }
    }
    Ok(widest)
}

#[cfg(feature = "test-hooks")]
std::thread_local! {
    static SPANS_READ: core::cell::Cell<Option<usize>> = const { core::cell::Cell::new(None) };
}

/// Run `f` and count the spans [`widest_refined`] reads on this thread,
/// each bounded or halved once: a measure of the work bounding a pcurve's
/// gap between samples does that, unlike its time, does not move with the
/// machine. Present only with the `test-hooks` feature.
#[cfg(feature = "test-hooks")]
pub fn refined_spans_counted<R>(f: impl FnOnce() -> R) -> (R, usize) {
    struct Restore(Option<usize>);
    impl Drop for Restore {
        fn drop(&mut self) {
            SPANS_READ.set(self.0);
        }
    }
    let restore = Restore(SPANS_READ.replace(Some(0)));
    let out = f();
    let read = SPANS_READ.get().unwrap_or_default();
    drop(restore);
    (out, read)
}

/// Where `curve`'s smoothness may drop inside `range`, as fractions of the
/// way along it: a B-spline's interior knots.
pub(crate) fn curve_breaks(curve: &Curve, range: (f64, f64)) -> Vec<f64> {
    match curve {
        Curve::BSpline(spline) => fractions(spline.knots(), range),
        _ => Vec::new(),
    }
}

/// [`curve_breaks`] for a pcurve over `range`.
pub(crate) fn pcurve_breaks(pcurve: &PlanarCurve, range: (f64, f64)) -> Vec<f64> {
    match pcurve {
        PlanarCurve::BSpline(spline) => fractions(spline.knots(), range),
        _ => Vec::new(),
    }
}

/// The distinct knots strictly inside `range`, as fractions of the way along
/// it from its first end.
fn fractions(knots: &ogeom_math::KnotVector, range: (f64, f64)) -> Vec<f64> {
    let width = range.1 - range.0;
    if width == 0.0 {
        return Vec::new();
    }
    knots
        .distinct()
        .into_iter()
        .map(|(at, _)| (at - range.0) / width)
        .filter(|f| *f > 0.0 && *f < 1.0)
        .collect()
}

/// The distance from `target` to the nearest point of `curve` over `range`:
/// a scan, then a golden-section search about each sample nearer than the
/// samples beside it, its answer polished by [`polished_foot`] and the
/// nearest of these taken; a sample beside its foot stands for it only
/// where nearer past rounding. A closed
/// curve's two ends are one point, and a target just short of one end is
/// nearest a point beside that end, though the other end's sample ties with
/// it.
pub(crate) fn nearest_on_stretch(
    curve: &Curve,
    range: (f64, f64),
    target: Point,
    tol: Tolerances,
) -> OgeomResult<f64> {
    Ok(nearest_point_on_stretch(curve, range, target, tol)?.1)
}

/// [`nearest_on_stretch`], with the parameter of the nearest point found.
pub(crate) fn nearest_point_on_stretch(
    curve: &Curve,
    range: (f64, f64),
    target: Point,
    tol: Tolerances,
) -> OgeomResult<(f64, f64)> {
    const SCAN: u32 = 64;
    #[cfg(test)]
    SEARCHES.with(|n| n.set(n.get() + 1));
    let at = |t: f64| -> OgeomResult<f64> { Ok(curve.point_at(t, tol)?.distance(target)) };
    let step = (range.1 - range.0) / f64::from(SCAN);
    let scan = (0..=SCAN)
        .map(|k| {
            let t = range.0 + step * f64::from(k);
            Ok((t, at(t)?))
        })
        .collect::<OgeomResult<Vec<(f64, f64)>>>()?;
    let (lo, hi) = (range.0.min(range.1), range.0.max(range.1));
    let ratio = (5.0_f64.sqrt() - 1.0) / 2.0;
    let rounding = rounding_about(target);
    let mut nearest = (range.0, f64::INFINITY);
    for (k, &(t, d)) in scan.iter().enumerate() {
        let low = k == 0 || scan[k - 1].1 >= d;
        let high = k + 1 == scan.len() || scan[k + 1].1 >= d;
        if !(low && high) {
            continue;
        }
        let (mut a, mut b) = ((t - step.abs()).max(lo), (t + step.abs()).min(hi));
        for _ in 0..80 {
            let (c, d) = (b - (b - a) * ratio, a + (b - a) * ratio);
            if at(c)? < at(d)? {
                b = d;
            } else {
                a = c;
            }
        }
        let middle = f64::midpoint(a, b);
        let mut found = (middle, at(middle)?);
        let bracket = ((t - step.abs()).max(lo), (t + step.abs()).min(hi));
        if let Some(foot) = polished_foot(curve, middle, bracket, target, tol) {
            // The two stand within rounding of one distance; the foot is
            // the polished one, and the distance never the wider.
            let d = at(foot)?;
            if d <= found.1 + rounding {
                found = (foot, d.min(found.1));
            }
        }
        // The sample itself, where it is nearer past rounding: beside the
        // foot it ties with it, and would stand for it only by rounding.
        if d < found.1 - rounding {
            found = (t, d);
        }
        if found.1 < nearest.1 {
            nearest = found;
        }
    }
    Ok(nearest)
}

#[cfg(test)]
std::thread_local! {
    /// The searches [`nearest_point_on_stretch`] has run on this thread.
    pub(crate) static SEARCHES: core::cell::Cell<usize> = const { core::cell::Cell::new(0) };
}

/// How far apart two distances from `p` may read and be one distance: a
/// few units in the last place of its coordinates.
pub(crate) fn rounding_about(p: Point) -> f64 {
    16.0 * f64::EPSILON * p.to_vector().magnitude().max(1.0)
}

/// The foot of `target` on `curve` from `t`, by Newton's method on the
/// offset from the curve to the target standing square to the curve, each
/// step kept within `within`: a foot past one of its ends is read at that
/// end, where the distance falls toward it. `Some` only once a step moves
/// the point along the curve by no more than the rounding of `target`'s
/// coordinates, the distance bending up there: a least of the distance
/// within `within`, though not always the least, which is for the caller
/// to compare with others. `None` where a few steps do not settle,
/// where the curve bends so that the point is no nearest point, or where
/// the curve's second derivative cannot be had.
///
/// The distance is flat about its least, so a search comparing distances
/// settles only where they differ by more than their rounding: within
/// `sqrt(2 d e)` along the curve, for a distance `d` read to `e`. Far from
/// the origin that is wider than the confusion distance, and an offset
/// measured to such a foot leans along the curve by as much. The offset's
/// component along the curve is read to its rounding, so a foot this
/// settles on stands within rounding of its place.
pub(crate) fn polished_foot(
    curve: &Curve,
    t: f64,
    within: (f64, f64),
    target: Point,
    tol: Tolerances,
) -> Option<f64> {
    const STEPS: usize = 4;
    let rounding = rounding_about(target);
    let mut t = t;
    for _ in 0..STEPS {
        let jet = curve.derivatives_at(t, 2, tol).ok()?;
        let (point, d1, d2) = (*jet.first()?, *jet.get(1)?, *jet.get(2)?);
        let off = point - target.to_vector();
        let slope = d1.dot(d1) + off.dot(d2);
        if slope.is_nan() || slope <= 0.0 {
            return None;
        }
        let next = (t - off.dot(d1) / slope).clamp(within.0, within.1);
        let last = (next - t).abs() * d1.magnitude();
        t = next;
        if last <= rounding {
            return Some(t);
        }
    }
    None
}

/// The widest gap between `edge`'s curve and any of its pcurves at the
/// edge's own placement, measured by [`pcurve_gap`] against the edge's
/// stated tolerance; `None` for an edge with no curve.
///
/// # Errors
///
/// [`OgeomError::Dangling`](ogeom_core::OgeomError::Dangling) if the edge
/// or its geometry is not in `model`; as [`pcurve_gap`].
pub fn edge_pcurve_gap(model: &Model, edge: &Shape, tol: Tolerances) -> OgeomResult<Option<f64>> {
    edge_gap_by(model, edge, tol, pcurve_gap)
}

/// [`edge_pcurve_gap`] by sampling alone, for a reader of the gap below the
/// stated tolerance, where the closed form is only known to be within
/// rounding of it.
pub(crate) fn edge_pcurve_gap_sampled(
    model: &Model,
    edge: &Shape,
    tol: Tolerances,
) -> OgeomResult<Option<f64>> {
    edge_gap_by(model, edge, tol, sampled_gap)
}

/// [`edge_pcurve_gap`], each pcurve's gap measured by `gap`.
pub(crate) fn edge_gap_by(
    model: &Model,
    edge: &Shape,
    tol: Tolerances,
    mut gap: impl FnMut(
        (&Curve, (f64, f64)),
        (&PlanarCurve, (f64, f64)),
        &SurfaceGeometry,
        f64,
        Tolerances,
    ) -> OgeomResult<f64>,
) -> OgeomResult<Option<f64>> {
    let Some(data) = model.node(edge).and_then(|n| n.data().as_edge()) else {
        ogeom_core::ogeom_bail!(Dangling, "an edge is not in this model");
    };
    let Some(EdgeRepr::Curve3d {
        curve,
        location,
        range,
    }) = data.curve3d()
    else {
        return Ok(None);
    };
    let Some(curve) = model.geometry().curve(*curve) else {
        ogeom_core::ogeom_bail!(Dangling, "an edge names a curve not in this model");
    };
    let stated = data.tolerance.get();
    let mut widest: f64 = 0.0;
    for repr in &data.representations {
        let (sides, pcurve_range, surface, at) = match repr {
            EdgeRepr::PCurve {
                curve,
                range,
                surface,
                location,
            } => ([Some(*curve), None], *range, *surface, location),
            EdgeRepr::Seam {
                forward,
                reversed,
                range,
                surface,
                location,
            } => (
                [Some(*forward), Some(*reversed)],
                *range,
                *surface,
                location,
            ),
            _ => continue,
        };
        // A pcurve at another placement describes the edge where that
        // occurrence stands, not where the curve does.
        if at != location {
            continue;
        }
        let Some(surface) = model.geometry().surface(surface) else {
            ogeom_core::ogeom_bail!(Dangling, "an edge names a surface not in this model");
        };
        for id in sides.into_iter().flatten() {
            let Some(pcurve) = model.geometry().pcurve(id) else {
                ogeom_core::ogeom_bail!(Dangling, "an edge names a pcurve not in this model");
            };
            widest = widest.max(gap(
                (curve, *range),
                (pcurve, pcurve_range),
                surface,
                stated,
                tol,
            )?);
        }
    }
    Ok(Some(widest))
}

/// How far apart two edges' curves stand: the farthest that any of many
/// samples along either curve's stretch lies from the nearest point of the
/// other's, each curve placed as its occurrence is. `None` where either
/// edge has no curve.
///
/// # Errors
///
/// [`OgeomError::Dangling`](ogeom_core::OgeomError::Dangling) if an edge or
/// its curve is not in `model`; [`OgeomError::Domain`](ogeom_core::OgeomError::Domain)
/// if a curve cannot be evaluated over its stretch.
pub fn edges_apart(
    model: &Model,
    a: &Shape,
    b: &Shape,
    tol: Tolerances,
) -> OgeomResult<Option<f64>> {
    let mut placed = Vec::with_capacity(2);
    for edge in [a, b] {
        let Some(data) = model.node(edge).and_then(|n| n.data().as_edge()) else {
            ogeom_core::ogeom_bail!(Dangling, "an edge is not in this model");
        };
        let Some(EdgeRepr::Curve3d { curve, range, .. }) = data.curve3d() else {
            return Ok(None);
        };
        let Some(curve) = model.geometry().curve(*curve) else {
            ogeom_core::ogeom_bail!(Dangling, "an edge names a curve not in this model");
        };
        placed.push((curve, *range, edge.transform(model.datums())?));
    }
    Ok(Some(stretches_apart(placed[0], placed[1], tol)?))
}

/// How far apart two placed stretches of curves stand: the farthest that
/// any of many samples along either lies from the nearest point of the
/// other, as [`edges_apart`] measures two edges.
pub(crate) fn stretches_apart(
    a: (&Curve, (f64, f64), Transform),
    b: (&Curve, (f64, f64), Transform),
    tol: Tolerances,
) -> OgeomResult<f64> {
    const SAMPLES: u32 = 64;
    let placed = [a, b];
    let mut widest: f64 = 0.0;
    for (from, to) in [(0, 1), (1, 0)] {
        let (curve, range, placement) = placed[from];
        let (other, other_range, other_placement) = placed[to];
        // The sample brought into the other curve's own frame, and the
        // distance found there scaled back as that placement scales.
        let back = other_placement.inverse()?;
        let scale = other_placement.scale_factor().abs();
        for i in 0..=SAMPLES {
            let t = range.0 + (range.1 - range.0) * f64::from(i) / f64::from(SAMPLES);
            let at = back.apply(placement.apply(curve.point_at(t, tol)?));
            widest = widest.max(nearest_on_stretch(other, other_range, at, tol)? * scale);
        }
    }
    Ok(widest)
}

/// Raise each of `edges`' tolerance, and its vertices', to how far its
/// pcurves stand off its curve, where that is wider than it states.
///
/// # Errors
///
/// As [`edge_pcurve_gap`].
pub fn state_pcurve_gaps_of(
    model: &mut Model,
    edges: &[Shape],
    tol: Tolerances,
) -> OgeomResult<()> {
    // Each edge is measured on its own from the model as it stands, and
    // only widened once all are measured, so the measures run side by side
    // and the widenings follow in the edges' order.
    let measured = {
        let model = &*model;
        ogeom_core::parallel::map_ordered(edges, |_, edge| -> OgeomResult<Option<f64>> {
            let Some(data) = model.node(edge).and_then(|n| n.data().as_edge()) else {
                return Ok(None);
            };
            let stated = data.tolerance.get();
            Ok(edge_pcurve_gap(model, edge, tol)?.filter(|gap| *gap > stated))
        })
    };
    let mut wider = Vec::new();
    for (edge, gap) in edges.iter().zip(measured) {
        if let Some(gap) = gap? {
            wider.push((edge, gap));
        }
    }
    for (edge, gap) in wider {
        model.widen(edge, Tolerance::new_in(gap * (1.0 + MARGIN), tol)?)?;
    }
    Ok(())
}

/// [`state_pcurve_gaps_of`] over every edge of `shape`.
///
/// # Errors
///
/// As [`edge_pcurve_gap`].
pub fn state_pcurve_gaps(model: &mut Model, shape: &Shape, tol: Tolerances) -> OgeomResult<()> {
    let edges = ogeom_topo::explore_unique(model, shape, ShapeType::Edge)?;
    state_pcurve_gaps_of(model, &edges, tol)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used)]
mod tests {
    use super::*;
    use ogeom_geom::{BSpline2d, LineCurve, PlaneSurface};
    use ogeom_math::{KnotVector, Plane, Point2};

    const T: Tolerances = Tolerances::millimetres();

    /// A point of a whole circle just short of where it closes is on the
    /// circle, though its start, the same point as its end, ties with
    /// the end as the nearest sample.
    #[test]
    fn a_point_short_of_a_closed_curve_s_end_is_on_it() {
        use ogeom_geom::CircleCurve;
        use ogeom_math::{Circle, Frame};
        let circle: Curve = CircleCurve::new(Circle::new(Frame::WORLD, 0.5, T).unwrap()).into();
        let range = (0.0, core::f64::consts::TAU);
        let target = circle.point_at(range.1 - 0.01, T).unwrap();
        let nearest = nearest_on_stretch(&circle, range, target, T).unwrap();
        assert!(nearest < 1e-9, "{nearest}");
    }

    /// A point standing a hundredth above a circle a million from the
    /// origin, square to its plane, has its foot where it stands above:
    /// found to the rounding of the points, where comparing distances
    /// alone settles only within a few confusion distances along the rim.
    #[test]
    fn the_foot_of_a_point_above_a_far_circle_is_found_to_rounding() {
        use ogeom_geom::CircleCurve;
        use ogeom_math::{Circle, Direction, Frame};
        let frame = Frame::new(
            Point::new(1e6, 2e5, -1e6),
            Direction::new(Vector::new(1.0, 2.0, 3.0), T).unwrap(),
            Direction::new(Vector::new(2.0, -1.0, 0.0), T).unwrap(),
            T,
        )
        .unwrap();
        let radius = 0.03;
        let circle: Curve = CircleCurve::new(Circle::new(frame, radius, T).unwrap()).into();
        let range = (0.0, core::f64::consts::TAU);
        for k in 0..8 {
            let angle = 0.3 + 0.7 * f64::from(k);
            let target = circle.point_at(angle, T).unwrap() + frame.z().vector() * 0.01;
            let (foot, distance) = nearest_point_on_stretch(&circle, range, target, T).unwrap();
            let along = (foot - angle).abs() * radius;
            assert!(
                along <= 5e-9,
                "at {angle}: the foot is {along:e} along the rim"
            );
            assert!((distance - 0.01).abs() <= 1e-9, "at {angle}: {distance}");
        }
    }

    /// A pcurve rising to a corner half way between two samples, along a
    /// straight edge on the plane: the samples either side stand short of
    /// the corner by a quarter of a percent, and the gap is the corner's
    /// height, where a piece of the edge sampled at its corner finds it.
    #[test]
    fn a_peak_between_samples_is_measured_at_its_top() {
        let curve: Curve = LineCurve::segment(Point::ORIGIN, Point::new(1.0, 0.0, 0.0), T)
            .unwrap()
            .into();
        let surface: SurfaceGeometry =
            PlaneSurface::new(Plane::new(ogeom_math::Frame::WORLD)).into();
        let (corner, height) = (128.5 / 256.0, 1e-3);
        let knots = KnotVector::new(vec![0.0, 0.0, corner, 1.0, 1.0], 1).unwrap();
        let control = vec![
            Point2::new(0.0, 0.0),
            Point2::new(corner, height),
            Point2::new(1.0, 0.0),
        ];
        let pcurve: PlanarCurve = BSpline2d::new(knots, control, T).unwrap().into();
        let gap = pcurve_gap(
            (&curve, (0.0, 1.0)),
            (&pcurve, (0.0, 1.0)),
            &surface,
            1e-7,
            T,
        )
        .unwrap();
        assert!(
            (gap - height).abs() < height * 1e-6,
            "{gap} against {height}"
        );
    }
}
