//! A face's trimming rings: walked, folded and cleaned in the chart.

use super::*;

/// A face's trimming rings, walked, folded and cleaned.
pub(super) struct Trimming {
    /// The outer ring first, then the holes, each closed without a repeated
    /// closing point.
    pub(super) rings: Vec<Vec<Point2>>,
    /// Each ring point's position in space where its edge's own curve put
    /// it, `None` where it was made up.
    pub(super) anchors: Vec<Vec<Option<Point>>>,
    /// Whether every edge's polyline honoured the deflection.
    pub(super) met: bool,
    /// What stopped the rings short of the deflection, where `met` is false.
    pub(super) shortfall: Option<RingShortfall>,
    /// Each ring as its edges first walked it, chart and space together:
    /// what a face whose rings all collapse is drawn from.
    pub(super) walked: Vec<Vec<(Point2, Point)>>,
}

/// Why a ring drawn in the chart does not keep within the chord.
///
/// Where several stopped it, the one a raised segment ceiling cannot help
/// is named: [`Unbounded`](Self::Unbounded) before [`Floor`](Self::Floor)
/// before [`Ceiling`](Self::Ceiling).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum RingShortfall {
    /// The segment ceiling stopped a refinement: a higher ceiling may draw
    /// the ring within the chord.
    Ceiling,
    /// The length floor (`min_edge`), or the parameter's own precision,
    /// stopped a split.
    Floor,
    /// A span of an edge's pcurve has no bound to hold it: the pcurve has
    /// no hull there, or the surface no bound on its tangent lengths over
    /// the hull's box. The span was split where readings at its points
    /// stood off the chord, which a lobe between them can pass.
    Unbounded,
}

/// The shortfalls met while drawing a ring, by kind.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(super) struct Shortfalls {
    pub(super) ceiling: bool,
    pub(super) floor: bool,
    pub(super) unbounded: bool,
}

impl Shortfalls {
    pub(super) const CEILING: Self = Self {
        ceiling: true,
        floor: false,
        unbounded: false,
    };

    pub(super) fn met(self) -> bool {
        !(self.ceiling || self.floor || self.unbounded)
    }

    pub(super) fn join(&mut self, other: Self) {
        self.ceiling |= other.ceiling;
        self.floor |= other.floor;
        self.unbounded |= other.unbounded;
    }

    /// What stopped a polyline drawn by discretizing.
    pub(super) fn stopped(&mut self, stops: crate::discretize::Stops) {
        self.ceiling |= stops.ceiling;
        self.floor |= stops.floor;
    }

    /// The shortfall named for the ring, as [`RingShortfall`] orders them.
    pub(super) fn named(self) -> Option<RingShortfall> {
        if self.unbounded {
            Some(RingShortfall::Unbounded)
        } else if self.floor {
            Some(RingShortfall::Floor)
        } else if self.ceiling {
            Some(RingShortfall::Ceiling)
        } else {
            None
        }
    }
}

/// One walked ring: chart points, anchors, what stopped it short of the
/// deflection, the ambiguous whole-period folds taken, and the half-period
/// ties left undecided.
pub(super) type WalkedRing = (
    Vec<Point2>,
    Vec<Option<Point>>,
    Shortfalls,
    Vec<(usize, f64)>,
    Vec<usize>,
);

/// The whole periods a ring spanning `extent` along a closed direction is
/// slid by to stand in `domain`: up where it starts below, down where it
/// ends above, and none where it is already inside.
///
/// A hair past an end is fit noise, not a period: the knots take it, and
/// rounding it up to a whole turn would carry the ring a period the wrong
/// way. The same hair is taken off before counting, so a ring a whole
/// period out by rounding comes back one period, not two.
pub(super) fn turns_into_domain(extent: (f64, f64), domain: (f64, f64)) -> f64 {
    let ((least, most), (lo, hi)) = (extent, domain);
    let span = hi - lo;
    let slack = span * 1e-6;
    if least < lo - slack {
        ((lo - least - slack) / span).ceil()
    } else if most > hi + slack {
        -((most - hi - slack) / span).ceil()
    } else {
        0.0
    }
}

/// A face's rings walked from its wires, each drawn by [`boundary_ring`]
/// with `in_chart`.
#[allow(
    clippy::too_many_arguments,
    reason = "the walk's settings, each read once"
)]
pub(super) fn trimming_rings(
    model: &Model,
    face: &Shape,
    id: ogeom_topo::SurfaceId,
    surface: &SurfaceGeometry,
    deflection: Deflection,
    finer: &EdgeChords,
    unstepped: &Unstepped,
    in_chart: bool,
    tol: Tolerances,
) -> OgeomResult<Trimming> {
    let mut rings = Vec::new();
    let mut ring_anchors = Vec::new();
    let mut ring_folds: Vec<Vec<(usize, f64)>> = Vec::new();
    let mut ring_ties: Vec<Vec<usize>> = Vec::new();
    let mut ring_wires: Vec<Shape> = Vec::new();
    let mut met = true;
    let mut shortfalls = Shortfalls::default();
    let wires = model.ordered_children_of(face)?;
    let bounded = !wires.is_empty();
    let mut walked = Vec::new();
    let placement = face.transform(model.datums())?;
    let to_chart = placement.inverse()?;
    // Whether each chart direction comes back on itself, as every reader
    // of the rings folds by: asked once, since closure on a spline is a
    // walk down its control net.
    let (wraps_u, wraps_v) = super::chart_periods(surface, tol);
    for wire in wires {
        let (ring, anchors, ring_met, folds, ties) = boundary_ring(
            model,
            &wire,
            id,
            (&placement, &to_chart),
            deflection,
            finer,
            unstepped,
            in_chart,
            tol,
        )?;
        met &= ring_met.met();
        shortfalls.join(ring_met);
        if ring.len() >= 3 {
            let mut here = Vec::with_capacity(ring.len());
            for (uv, anchor) in ring.iter().zip(&anchors) {
                let at = match anchor {
                    Some(p) => *p,
                    None => surface.point_at(uv.x, uv.y, tol)?,
                };
                here.push((*uv, at));
            }
            walked.push(here);
            rings.push(ring);
            ring_anchors.push(anchors);
            ring_folds.push(folds);
            ring_ties.push(ties);
            ring_wires.push(wire);
        }
    }
    // A synthetic seam has no 3D curve. Its chart samples must be
    // placed before comparing them with the caller's world-space bound.
    let seam_placement = if deflection.sized() {
        &placement
    } else {
        &ogeom_math::Transform::IDENTITY
    };

    // A band between two *wound* rings: each boundary winds a direction
    // of the chart that comes back on itself once (a bore wall whose ends
    // are a full rim and a staircase of arcs, a torus band between two
    // parallels, a ball's belt between two latitudes, a drum's wall on a
    // spline patch closing round its axis), and neither ring closes on its
    // own. In the unrolled chart the face is the strip between the two
    // chains, so the pair is merged into one ring by two joining runs
    // standing exactly one period apart: their lifted points are the same
    // 3D points, and the weld closes them the way it closes a seam. Paired
    // before either is closed on its own: a rim closed alone spans the
    // whole surface, and two of those cancel where they overlap. Which
    // rims pair, and which strip between two the face is, the rings'
    // senses and the face's orientation say ([`read_bands`]); where they
    // say nothing, two rims winding a repeating direction the opposite
    // ways are paired as they stand.
    {
        use ogeom_geom::Surface as _;
        let flip = if face.orientation() == Orientation::Reversed {
            -1.0
        } else {
            1.0
        };
        let mut paired = None;
        if let Some(bands) = read_bands(&rings, (wraps_u, wraps_v), flip) {
            if let Some((j, by)) = bands.carry {
                let axis = bands.axis;
                for p in &mut rings[j] {
                    if axis == 0 {
                        p.y += by;
                    } else {
                        p.x += by;
                    }
                }
            }
            paired = Some((bands.axis, bands.period, bands.pairs));
        }
        let ((ua, ub), (va, vb)) = surface.domain();
        let axes = [
            (surface.is_periodic_u(), ub - ua),
            (surface.is_periodic_v(), vb - va),
        ];
        let mut joined = Joined {
            rings: &mut rings,
            anchors: &mut ring_anchors,
            folds: &mut ring_folds,
            ties: &mut ring_ties,
            wires: &mut ring_wires,
        };
        let drawn = (seam_placement, deflection);
        if let Some((axis, period, pairs)) = paired {
            met &= join_bands(&mut joined, surface, (axis, period), &pairs, drawn, tol);
        } else {
            for (axis, (periodic, period)) in axes.into_iter().enumerate() {
                if !periodic || period <= 0.0 {
                    continue;
                }
                let along = |p: Point2| if axis == 0 { p.x } else { p.y };
                let d_of = |ring: &[Point2]| -> f64 {
                    ring.last().map_or(0.0, |l| along(*l) - along(ring[0]))
                };
                let open_wound: Vec<usize> = joined
                    .rings
                    .iter()
                    .enumerate()
                    .filter(|(_, ring)| winds_once(ring, axis, period))
                    .map(|(i, _)| i)
                    .collect();
                let [i, j] = open_wound[..] else {
                    continue;
                };
                if d_of(&joined.rings[i]).signum() == d_of(&joined.rings[j]).signum() {
                    continue;
                }
                met &= join_bands(&mut joined, surface, (axis, period), &[(i, j)], drawn, tol);
            }
        }
    }

    // A single ring still winding after the pairing had no partner, and if
    // it cannot close it was mis-folded: a jump of exactly one period is the
    // same 3D point, and the greedy fold that zeroed it may have wound the
    // ring instead. Undoing one such ambiguous fold (translating the walk
    // from there on by a period) closes the ring; the join it reopens
    // still lifts to a single point. So on a chart that comes back on
    // itself along `u` and does not repeat along `v`, where a wound ring
    // cannot close against a translate of itself and needs a partner.
    if let Some(period) = wraps_u
        && !surface.is_periodic_v()
    {
        for ((ring, folds), ties) in rings.iter_mut().zip(&ring_folds).zip(&ring_ties) {
            let Some(last) = ring.last().copied() else {
                continue;
            };
            let du = last.x - ring[0].x;
            let k = (du / period).round();
            if k == 0.0
                || (du - k * period).abs() > period * 1e-3
                || ring[0].distance(last) <= period * 1e-3
            {
                continue;
            }
            // The last ambiguous fold whose applied shift matches the
            // winding is the one to undo. Where none does, the walk wound at
            // a half-period tie it left in place (a ruling into a cone's
            // apex, whose other half the ring needed): the last one is
            // where to translate from.
            let fold = folds
                .iter()
                .rev()
                .find(|(_, shift)| (shift - k * period).abs() <= period * 1e-6)
                .map(|&(fold_start, _)| fold_start)
                .filter(|&fold_start| fold_start < ring.len());
            if fold.is_none()
                && let Some(&tie) = ties.last()
                && tie < ring.len()
            {
                for p in &mut ring[tie..] {
                    p.x -= k * period;
                }
                continue;
            }
            if let Some(fold_start) = fold {
                // Translating from the last undecided tie before the fold
                // (where the walk first guessed) keeps the period jump on
                // the degenerate row, where it lifts to nothing.
                let start = ties
                    .iter()
                    .rev()
                    .find(|&&t| t < fold_start)
                    .copied()
                    .unwrap_or(fold_start);
                for p in &mut ring[start..] {
                    p.x -= k * period;
                }
            }
        }
    }

    // A ring still winding after all that closes on its own: against a
    // pole row, or its own translate a period over the other way.
    for (ring, anchors) in rings.iter_mut().zip(ring_anchors.iter_mut()) {
        let closure_met = std::cell::Cell::new(true);
        close_wound_ring(
            ring,
            anchors,
            surface,
            (wraps_u, wraps_v),
            (seam_placement, deflection),
            &closure_met,
            tol,
        );
        met &= closure_met.get();
        snap_chart_junctions(ring, anchors, surface, tol)?;
    }

    // Points closer than the triangulator's own resolution make it refuse
    // the constraint; a real file's chart can carry them. The consecutive
    // near-duplicates collapse, anchors staying aligned.
    for (ring, anchors) in rings.iter_mut().zip(ring_anchors.iter_mut()) {
        collapse_close_points(ring, anchors, tol.confusion());
    }
    // A hole's ring is walked on its own and can come to rest a whole
    // period from the ring that bounds the face, its pcurves named in
    // another turn of the chart: a cross bore's loop at u = 2pi beside a
    // wall drawn from -pi to pi. Left there it lies outside the face's
    // region, which is then drawn whole and the hole drawn again as a disc
    // of its own. So each ring is slid by whole periods, the same lifted
    // points, to stand where the roomiest ring (the face's own bound) does:
    // along a direction that repeats, or that closes on itself as a
    // spline patch's can without repeating.
    let bound = {
        let axes = [
            (wraps_u.is_some(), wraps_u.unwrap_or(0.0)),
            (wraps_v.is_some(), wraps_v.unwrap_or(0.0)),
        ];
        let area = |ring: &[Point2]| -> f64 {
            let Some(&o) = ring.first() else {
                return 0.0;
            };
            ring.iter()
                .zip(ring.iter().cycle().skip(1))
                .map(|(a, b)| (*a - o).cross(*b - o))
                .sum::<f64>()
                .abs()
        };
        let bound = (0..rings.len()).max_by(|&a, &b| area(&rings[a]).total_cmp(&area(&rings[b])));
        for (axis, (periodic, period)) in axes.into_iter().enumerate() {
            let Some(bound) = bound else {
                break;
            };
            if !periodic || period <= 0.0 {
                continue;
            }
            let along = |p: &Point2| if axis == 0 { p.x } else { p.y };
            let (lo, hi) = rings[bound]
                .iter()
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), p| {
                    (lo.min(along(p)), hi.max(along(p)))
                });
            if !(lo.is_finite() && hi.is_finite()) {
                continue;
            }
            for (k, ring) in rings.iter_mut().enumerate() {
                if k == bound || ring.is_empty() {
                    continue;
                }
                #[allow(clippy::cast_precision_loss)]
                let mean = ring.iter().map(along).sum::<f64>() / ring.len() as f64;
                if mean >= lo && mean <= hi {
                    continue;
                }
                let turns = ((mean - f64::midpoint(lo, hi)) / period).round();
                let moved = mean - turns * period;
                if turns == 0.0 || moved < lo || moved > hi {
                    continue;
                }
                for p in ring.iter_mut() {
                    if axis == 0 {
                        p.x -= turns * period;
                    } else {
                        p.y -= turns * period;
                    }
                }
            }
        }
        bound
    };
    // Folded across a join, the rings on a *closed* surface can come to
    // rest a whole period outside the domain. The fold keeps each ring
    // continuous, which is the part that matters, and a rigid slide by
    // whole periods keeps it so: the same points on the surface, named
    // inside the chart. The rings slide together, by the whole periods
    // that carry the face's bound into the domain, so that a hole stays
    // where the slide above set it, inside the ring that bounds it; where
    // the bound spans more than the domain, none slides.
    {
        use ogeom_geom::Surface as _;
        let ((ua, ub), (va, vb)) = surface.domain();
        let slides = [
            (!surface.is_periodic_u() && wraps_u.is_some(), ua, ub),
            (!surface.is_periodic_v() && wraps_v.is_some(), va, vb),
        ];
        for (across, (closed, lo, hi)) in [true, false].into_iter().zip(slides) {
            if !closed || hi <= lo {
                continue;
            }
            let span = hi - lo;
            let read = |p: &Point2| if across { p.x } else { p.y };
            let Some(held) = bound.and_then(|k| rings.get(k)) else {
                continue;
            };
            let (least, most) = held
                .iter()
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), p| {
                    (a.min(read(p)), b.max(read(p)))
                });
            if !(least.is_finite() && most.is_finite()) || most - least > span * (1.0 + 1e-9) {
                continue;
            }
            let turns = turns_into_domain((least, most), (lo, hi));
            if turns == 0.0 {
                continue;
            }
            for ring in &mut rings {
                for p in ring.iter_mut() {
                    if across {
                        p.x += turns * span;
                    } else {
                        p.y += turns * span;
                    }
                }
            }
        }
    }
    // A run out along an edge and straight back along it (a ring that
    // reads `p, q, p`) is a spike into the region that bounds nothing:
    // the file's way of drawing a slit of no width at all on the face's
    // own boundary. It triangulates to two hairs and one vertex too many,
    // which is one triangle more than a boundary that encloses a region
    // has, and it is not a crossing. Off it comes, out to in, until the
    // ring reverses nowhere.
    // And two consecutive points a millionth of the ring's size apart are
    // one point: the end of the last edge and the start of the first, each
    // where its own curve put the shared vertex, a file's slop apart. Kept
    // both, the second sits on the first's next segment to the last bit,
    // and a constraint through a vertex is one the triangulation refuses.
    for (ring, anchors) in rings.iter_mut().zip(ring_anchors.iter_mut()) {
        let reach = chart_reach(ring);
        merge_near_duplicates(ring, anchors, reach, tol.confusion())?;
        remove_spikes(ring, anchors, reach, tol.confusion())?;
    }
    let long_enough: Vec<bool> = rings.iter().map(|r| r.len() >= 3).collect();
    let mut it = long_enough.iter();
    ring_wires.retain(|_| *it.next().unwrap_or(&true));
    rings.retain(|r| r.len() >= 3);
    ring_anchors.retain(|a| a.len() >= 3);

    // An inner ring that walks out and back again along edges through the
    // same vertices, thinner than a micron, is a slit, not a hole: a loop
    // run out along two arcs and back along two splines fitted to the same
    // arcs encloses nothing, and the triangulator can only read it as a
    // tangle, drawing holes the face does not have (see [`is_slit`]). The
    // outer ring is left alone, whatever it is, since a face that is
    // itself a slit is a different question.
    if rings.len() > 1 {
        // About each ring's first point: the chart's origin may stand far
        // off, where the sum is a difference of huge products.
        let chart_area = |ring: &[Point2]| -> f64 {
            let Some(&anchor) = ring.first() else {
                return 0.0;
            };
            let mut a = 0.0;
            for i in 0..ring.len() {
                a += (ring[i] - anchor).cross(ring[(i + 1) % ring.len()] - anchor);
            }
            a.abs()
        };
        let outer = (0..rings.len())
            .max_by(|&i, &j| chart_area(&rings[i]).total_cmp(&chart_area(&rings[j])))
            .unwrap_or(0);
        let mut keep = Vec::with_capacity(rings.len());
        for i in 0..rings.len() {
            keep.push(i == outer || !is_slit(model, &ring_wires[i], &ring_anchors[i], tol)?);
        }
        let mut it = keep.iter();
        rings.retain(|_| *it.next().unwrap_or(&true));
        let mut it = keep.iter();
        ring_anchors.retain(|_| *it.next().unwrap_or(&true));
    }

    // A face with no wires covers its surface's whole domain, so the domain
    // rectangle is the boundary. A face whose wires all collapse (a sliver
    // narrower than a millionth of its own length, its two long sides one
    // line in the chart) encloses nothing, and keeps no ring at all: taken
    // for a face without wires, it would be drawn as the whole plane.
    if rings.is_empty() && !bounded {
        let domain_met = std::cell::Cell::new(true);
        let ring = domain_ring(surface, seam_placement, deflection, &domain_met, tol);
        met &= domain_met.get();
        ring_anchors.push(vec![None; ring.len()]);
        rings.push(ring);
    }
    // A joining run or a domain ring stopped short is stopped by the
    // segment ceiling.
    if !met && shortfalls.met() {
        shortfalls = Shortfalls::CEILING;
    }
    Ok(Trimming {
        rings,
        anchors: ring_anchors,
        met,
        shortfall: shortfalls.named(),
        walked,
    })
}

/// Whether `ring` winds once along chart direction `axis`, whose period
/// is `period`: its ends stand a whole period apart along it, to a
/// thousandth, and more than half a period apart in the chart.
fn winds_once(ring: &[Point2], axis: usize, period: f64) -> bool {
    let along = |p: Point2| if axis == 0 { p.x } else { p.y };
    ring.len() >= 3
        && ring.last().is_some_and(|l| {
            ((along(*l) - along(ring[0])).abs() - period).abs() <= period * 1e-3
                && ring[0].distance(*l) > period * 0.5
        })
}

/// The bands a face's wound rings bound, as [`chart_regions`] reads them.
struct Bands {
    /// The chart direction the rims wind along: 0 for `u`, 1 for `v`.
    axis: usize,
    /// Its period.
    period: f64,
    /// The rims in pairs, each pair bounding one strip of the face.
    pairs: Vec<(usize, usize)>,
    /// A rim to carry across the band, and by how much, so that the strip
    /// between the two as they stand is the face's: on a chart that closes
    /// across the band, where the rims as stated bound the other strip.
    carry: Option<(usize, f64)>,
}

/// The bands `rings` bound on a chart closing over `periods`, the face
/// using its surface reversed where `flip` is `-1`, as [`chart_regions`]
/// reads them from each ring's walked area and the whole periods it is
/// closed across; `None` where no ring winds, or the rings bound no
/// region that reading can say.
///
/// A ring winds along a direction that comes back on itself where its
/// ends stand a whole period apart along it, as [`winds_once`] reads
/// them, and close as they stand across it, to a thousandth of the ring's
/// extent. A ring whose ends stand two or more periods apart, or that
/// winds without closing across, is left to the rings' other readings.
///
/// The walked areas are the polylines' own, each closing junction less
/// the periods it is closed across, about the rings' common lower corner:
/// the same `∮ x dy` the reading takes, on the points the rings are drawn
/// through.
fn read_bands(
    rings: &[Vec<Point2>],
    (wraps_u, wraps_v): (Option<f64>, Option<f64>),
    flip: f64,
) -> Option<Bands> {
    let periods = [wraps_u.unwrap_or(0.0), wraps_v.unwrap_or(0.0)];
    if periods == [0.0, 0.0] {
        return None;
    }
    let read = |p: Point2, axis: usize| if axis == 0 { p.x } else { p.y };
    let mut windings = Vec::with_capacity(rings.len());
    let mut lo = Point2::new(f64::INFINITY, f64::INFINITY);
    for ring in rings {
        let (Some(&first), Some(&last)) = (ring.first(), ring.last()) else {
            windings.push(ogeom_math::Vector2::new(0.0, 0.0));
            continue;
        };
        let (mut low, mut high) = (first, first);
        for p in ring {
            low = Point2::new(low.x.min(p.x), low.y.min(p.y));
            high = Point2::new(high.x.max(p.x), high.y.max(p.y));
        }
        lo = Point2::new(lo.x.min(low.x), lo.y.min(low.y));
        let extent = (high.x - low.x).max(high.y - low.y);
        let mut whole = [0.0; 2];
        for (axis, &period) in periods.iter().enumerate() {
            if period <= 0.0 {
                continue;
            }
            let gap = read(last, axis) - read(first, axis);
            if winds_once(ring, axis, period) {
                whole[axis] = -gap.signum() * period;
            } else {
                let turns = (gap / period).round();
                if turns.abs() >= 2.0 && (gap - turns * period).abs() <= period * 1e-3 {
                    return None;
                }
            }
        }
        for axis in 0..2 {
            let other = 1 - axis;
            if whole[axis] != 0.0
                && whole[other] == 0.0
                && (read(last, other) - read(first, other)).abs() > extent * 1e-3
            {
                return None;
            }
        }
        windings.push(ogeom_math::Vector2::new(whole[0], whole[1]));
    }
    if windings.iter().all(|w| w.x == 0.0 && w.y == 0.0) {
        return None;
    }
    let areas: Vec<f64> = rings
        .iter()
        .zip(&windings)
        .map(|(ring, whole)| walked_area(ring, *whole, lo))
        .collect();
    let periods = ogeom_math::Vector2::new(periods[0], periods[1]);
    let regions = crate::chart_regions::chart_regions(&areas, &windings, periods, flip)?;
    let (a, b) = *regions.bands.first()?;
    let axis = usize::from(windings[a].x == 0.0);
    let period = if axis == 0 { periods.x } else { periods.y };
    let mut carry = None;
    if regions.cells != 0.0 {
        // Carried `by` across, a rim winding along `u` moves its closing
        // junction's term `w (y - y_0)` by `w by`, and one winding along
        // `v` its chain's `∮ x dy` by `by` times its rise, `-w`: whole
        // cells of `p_u p_v` each, which `by` is chosen to make `cells`.
        let cell = periods.x * periods.y;
        let (w, sign) = if axis == 0 {
            (windings[b].x, 1.0)
        } else {
            (windings[b].y, -1.0)
        };
        let by = sign * regions.cells * cell / (flip * w);
        let mut moved = areas.clone();
        moved[b] += sign * w * by;
        let again = crate::chart_regions::chart_regions(&moved, &windings, periods, flip)?;
        if again.cells != 0.0 || again.bands != regions.bands {
            return None;
        }
        carry = Some((b, by));
    }
    Some(Bands {
        axis,
        period,
        pairs: regions.bands,
        carry,
    })
}

/// `∮ x dy` round `ring`, its closing junction from its last point to its
/// first less `whole`, the periods it is closed across, and a junction
/// closed `w` along `u` adding `w (y - lo.y)`; read about `lo`, the lower
/// corner every ring of the face shares, so that far from the chart's
/// origin the sum is not a difference of huge products.
fn walked_area(ring: &[Point2], whole: ogeom_math::Vector2, lo: Point2) -> f64 {
    let (Some(&first), Some(&last)) = (ring.first(), ring.last()) else {
        return 0.0;
    };
    let x = |p: Point2| p.x - lo.x;
    let mut area = 0.0;
    for pair in ring.windows(2) {
        area += f64::midpoint(x(pair[0]), x(pair[1])) * (pair[1].y - pair[0].y);
    }
    let step = (first - last) - whole;
    area += step.x.mul_add(0.5, x(last)) * step.y;
    area + whole.x * (first.y - lo.y)
}

/// A face's rings and what is kept beside each, in step.
struct Joined<'a> {
    rings: &'a mut Vec<Vec<Point2>>,
    anchors: &'a mut Vec<Vec<Option<Point>>>,
    folds: &'a mut Vec<Vec<(usize, f64)>>,
    ties: &'a mut Vec<Vec<usize>>,
    wires: &'a mut Vec<Shape>,
}

/// Merge each pair of rims in `pairs`, winding along chart direction
/// `axis` of period `period`, into one ring round the strip between them;
/// every other ring (a hole through the band) is slid by whole periods
/// into the stretch the bands stand on. The joining runs are drawn to the
/// chord as `drawn` places and sizes it. Whether every run kept within
/// the chord.
fn join_bands(
    joined: &mut Joined<'_>,
    surface: &SurfaceGeometry,
    (axis, period): (usize, f64),
    pairs: &[(usize, usize)],
    (seam_placement, deflection): (&ogeom_math::Transform, Deflection),
    tol: Tolerances,
) -> bool {
    let mut met = true;
    let along = |p: Point2| if axis == 0 { p.x } else { p.y };
    let across = |p: Point2| if axis == 0 { p.y } else { p.x };
    let make = |a: f64, c: f64| {
        if axis == 0 {
            Point2::new(a, c)
        } else {
            Point2::new(c, a)
        }
    };
    let d_of = |ring: &[Point2]| -> f64 { ring.last().map_or(0.0, |l| along(*l) - along(ring[0])) };
    let rims: Vec<usize> = pairs.iter().flat_map(|&(i, j)| [i, j]).collect();
    let Some(&(first_rim, _)) = pairs.first() else {
        return met;
    };
    let rings = &mut *joined.rings;
    let ring_anchors = &mut *joined.anchors;
    // The column the joining runs stand on. Wherever the first rim's
    // chain happens to end is as good as anywhere for the rims
    // themselves, and no good at all when a third ring lies there: a
    // cross hole through a bore wall, whose loop the runs would then cut
    // through, two constraints refused and the face never drawn whole. So
    // the column is chosen where no other ring is, in the widest gap the
    // others leave round the period, and every rim is re-cut to begin
    // there: the same chains, the same lifted points, begun a turn's
    // fraction round.
    let column = {
        let mut spans: Vec<(f64, f64)> = Vec::new();
        for (k, ring) in rings.iter().enumerate() {
            if rims.contains(&k) {
                continue;
            }
            let (lo, hi) = ring
                .iter()
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), p| {
                    (lo.min(along(*p)), hi.max(along(*p)))
                });
            if lo.is_finite() && hi - lo < period {
                spans.push((lo.rem_euclid(period), hi - lo));
            }
        }
        let fallback = rings[first_rim].last().map_or(0.0, |l| along(*l));
        if spans.is_empty() {
            fallback
        } else {
            // The widest gap between the spans' images on one turn.
            let mut edges: Vec<(f64, f64)> =
                spans.iter().map(|(lo, len)| (*lo, lo + len)).collect();
            edges.sort_by(|a, b| a.0.total_cmp(&b.0));
            let mut best = (f64::NEG_INFINITY, fallback);
            for k in 0..edges.len() {
                let end = edges[k].1;
                let next = if k + 1 < edges.len() {
                    edges[k + 1].0
                } else {
                    edges[0].0 + period
                };
                if next - end > best.0 {
                    best = (next - end, f64::midpoint(end, next));
                }
            }
            best.1
        }
    };
    let recut = |chain: &mut Vec<Point2>, anchors: &mut Vec<Option<Point>>| {
        // The chain runs one period from its first point, either way
        // round; it is cut where it first reaches the column in its own
        // direction, and its head carried a period on to the tail, closing
        // on the same lifted point.
        let n = chain.len();
        if n < 3 {
            return;
        }
        let forward = d_of(chain) > 0.0;
        let start = along(chain[0]);
        let target = if forward {
            start + (column - start).rem_euclid(period)
        } else {
            start - (start - column).rem_euclid(period)
        };
        let reached = |k: usize| {
            if forward {
                along(chain[k]) >= target
            } else {
                along(chain[k]) <= target
            }
        };
        let Some(k) = (1..n - 1).find(|&k| reached(k)) else {
            return;
        };
        if k <= 1 {
            return;
        }
        let carry = if forward { period } else { -period };
        let mut turned: Vec<Point2> = chain[k..].to_vec();
        let mut turned_anchors: Vec<Option<Point>> = anchors[k..].to_vec();
        for (p, a) in chain[1..=k].iter().zip(&anchors[1..=k]) {
            turned.push(make(along(*p) + carry, across(*p)));
            turned_anchors.push(*a);
        }
        *chain = turned;
        *anchors = turned_anchors;
    };
    let mut gone = Vec::with_capacity(pairs.len());
    let mut band = None;
    for &(i, j) in pairs {
        recut(&mut rings[i], &mut ring_anchors[i]);
        recut(&mut rings[j], &mut ring_anchors[j]);
        let sign = d_of(&rings[i]).signum();
        let b = std::mem::take(&mut rings[j]);
        let b_anchors = std::mem::take(&mut ring_anchors[j]);
        gone.push(j);
        let a = &mut rings[i];
        let a_anchors = &mut ring_anchors[i];
        let a_last = a.last().copied().unwrap_or(a[0]);
        // Whole periods only: the second chain slides along the unrolled
        // chart until its start stands nearest the first chain's end.
        let shift = ((along(a_last) - along(b[0])) / period).round() * period;
        let b_first = make(along(b[0]) + shift, across(b[0]));
        // The run is no edge of the file's, so nothing else draws it to
        // the chord: it is drawn here, as the grid's lines are.
        let run_met = std::cell::Cell::new(true);
        let fractions = joining_run(
            surface,
            a_last,
            b_first,
            seam_placement,
            deflection,
            &run_met,
            tol,
        );
        met &= run_met.get();
        let inner = &fractions[1..fractions.len() - 1];
        for &f in inner {
            a.push(make(
                along(a_last) + (along(b_first) - along(a_last)) * f,
                across(a_last) + (across(b_first) - across(a_last)) * f,
            ));
            a_anchors.push(None);
        }
        for (p, anchor) in b.iter().zip(&b_anchors) {
            a.push(make(along(*p) + shift, across(*p)));
            a_anchors.push(*anchor);
        }
        // The way back: the same run, one period over, walked the other
        // way; the two runs lift to identical points.
        for &f in inner.iter().rev() {
            a.push(make(
                along(a_last) + (along(b_first) - along(a_last)) * f - sign * period,
                across(a_last) + (across(b_first) - across(a_last)) * f,
            ));
            a_anchors.push(None);
        }
        band.get_or_insert(i);
    }
    // The bands now stand on one stretch of the chart, a period wide from
    // where the rims were cut; every other ring (a hole through the wall)
    // is slid by whole periods into that stretch, the same lifted points,
    // or it stands outside the band it belongs in.
    let (band_lo, band_hi) = band.map_or((f64::INFINITY, f64::NEG_INFINITY), |i| {
        rings[i]
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), p| {
                (lo.min(along(*p)), hi.max(along(*p)))
            })
    });
    for (k, ring) in rings.iter_mut().enumerate() {
        if rims.contains(&k) || ring.is_empty() {
            continue;
        }
        #[allow(clippy::cast_precision_loss)]
        let mean = ring.iter().map(|p| along(*p)).sum::<f64>() / ring.len() as f64;
        if mean >= band_lo && mean <= band_hi {
            continue;
        }
        let turns = ((mean - band_lo) / period).floor();
        if turns == 0.0 {
            continue;
        }
        for p in ring.iter_mut() {
            *p = make(along(*p) - turns * period, across(*p));
        }
    }
    gone.sort_unstable_by(|a, b| b.cmp(a));
    for j in gone {
        rings.remove(j);
        ring_anchors.remove(j);
        joined.folds.remove(j);
        joined.ties.remove(j);
        joined.wires.remove(j);
    }
    met
}

/// Collapse a ring's consecutive near-duplicate points, its closing one
/// with them, anchors staying aligned. A ring of fewer than three points is
/// left as it is. Two points whose anchors are more than `apart` from each
/// other stay two, as [`merge_near_duplicates`] keeps them: a chart that
/// measures one way in radians and the other in millimetres can draw a
/// vertex and the step beside it closer than a billionth of its longest
/// side.
pub(super) fn collapse_close_points(
    ring: &mut Vec<Point2>,
    anchors: &mut Vec<Option<Point>>,
    apart: f64,
) {
    if ring.len() < 3 {
        return;
    }
    let mut extent = 0.0_f64;
    for pair in ring.windows(2) {
        extent = extent.max(pair[0].distance(pair[1]));
    }
    let eps = extent.mul_add(1e-9, 1e-12);
    let distinct = |a: &Option<Point>, b: &Option<Point>| matches!((a, b), (Some(a), Some(b)) if a.distance(*b) > apart);
    let mut kept_ring: Vec<Point2> = Vec::with_capacity(ring.len());
    let mut kept_anchors: Vec<Option<Point>> = Vec::with_capacity(anchors.len());
    for (p, a) in ring.iter().zip(anchors.iter()) {
        if let (Some(held), Some(tied)) = (kept_ring.last(), kept_anchors.last())
            && held.distance(*p) <= eps
            && !distinct(tied, a)
        {
            continue;
        }
        kept_ring.push(*p);
        kept_anchors.push(*a);
    }
    if kept_ring.len() > 2
        && let (Some(first), Some(last)) = (kept_ring.first(), kept_ring.last())
        && first.distance(*last) <= eps
        && !distinct(&kept_anchors[0], &kept_anchors[kept_anchors.len() - 1])
    {
        kept_ring.pop();
        kept_anchors.pop();
    }
    *ring = kept_ring;
    *anchors = kept_anchors;
}

/// Whether an inner ring is a slit rather than a hole: its wire walks back
/// the way it came, and it is thinner than a micron.
///
/// A slit's wire runs out along a chain of edges and home along a second
/// chain through the same vertices in the opposite order, every edge from
/// one vertex to the next answered by another from the next back to it,
/// so the two chains bound nothing between them but the rounding of two
/// fits to one curve. A hole's wire goes round: a ring of facets, or a
/// rim of edges, meets each vertex once, and is a hole however thin. A
/// wire of two edges between the same two vertices walks back by its
/// vertices whether it is a slit or a round hole cut in two halves; it is
/// a slit only where its two sides lie along each other, the ring's width
/// under a thousandth of its perimeter. Two halves of a hole bound a round
/// region, as wide as a sixth of its perimeter for a circle. Width is
/// twice the enclosed area over the perimeter, measured in space through
/// the anchors, so a chart's units do not enter into it. A ring with a
/// point not anchored is not called a slit.
///
/// # Errors
///
/// [`OgeomError::Dangling`](ogeom_core::OgeomError::Dangling) where an edge
/// of the wire is not in the model.
pub(super) fn is_slit(
    model: &Model,
    wire: &Shape,
    anchors: &[Option<Point>],
    tol: Tolerances,
) -> OgeomResult<bool> {
    let measure = || -> Option<(f64, f64)> {
        let pts: Option<Vec<Point>> = anchors.iter().copied().collect();
        let pts = pts?;
        // About the ring's first point: the sum is the same about any
        // point, and about a far one it is a difference of huge products.
        let anchor = *pts.first()?;
        let mut normal = Vector::ZERO;
        let mut perimeter = 0.0;
        for i in 0..pts.len() {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            normal += (a - anchor).cross(b - anchor);
            perimeter += a.distance(b);
        }
        (perimeter > 0.0).then(|| (normal.magnitude() / perimeter, perimeter))
    };
    let Some((width, perimeter)) = measure() else {
        return Ok(false);
    };
    if width >= tol.confusion() * 1e4 || !walks_back(model, wire)? {
        return Ok(false);
    }
    Ok(model.ordered_children_of(wire)?.len() > 2 || width < perimeter * 1e-3)
}

/// Whether a wire's edges pair off, each running from one vertex to
/// another answered by a second running from that one back: the walk out
/// and the walk home of a ring that goes nowhere. An edge without
/// vertices, or one starting where it ends, has no answer.
fn walks_back(model: &Model, wire: &Shape) -> OgeomResult<bool> {
    let mut ends: Vec<(Shape, Shape)> = Vec::new();
    for edge in model.ordered_children_of(wire)? {
        let bounds = model.children_of(&edge)?;
        let (Some(first), Some(last)) = (bounds.first(), bounds.last()) else {
            return Ok(false);
        };
        if first.is_same(last) {
            return Ok(false);
        }
        ends.push(if edge.orientation() == Orientation::Reversed {
            (last.clone(), first.clone())
        } else {
            (first.clone(), last.clone())
        });
    }
    if ends.len() < 2 || !ends.len().is_multiple_of(2) {
        return Ok(false);
    }
    let mut answered = vec![false; ends.len()];
    for i in 0..ends.len() {
        if answered[i] {
            continue;
        }
        let (from, to) = &ends[i];
        let Some(j) = (i + 1..ends.len())
            .find(|&j| !answered[j] && ends[j].0.is_same(to) && ends[j].1.is_same(from))
        else {
            return Ok(false);
        };
        answered[i] = true;
        answered[j] = true;
    }
    Ok(true)
}

/// A face with no area as a fan of triangles across each of its walked
/// rings, every point where its edges put it. Its normals are the
/// surface's carried through the face's placement, turned where the face
/// is reversed.
pub(super) fn sliver_fan(
    walked: &[Vec<(Point2, Point)>],
    surface: &SurfaceGeometry,
    placement: &ogeom_math::Transform,
    reversed: bool,
    tol: Tolerances,
) -> Triangulation {
    let mut mesh = Triangulation::new();
    let mut parameters = Vec::new();
    for ring in walked {
        let base = u32::try_from(mesh.positions.len()).unwrap_or(u32::MAX);
        for (uv, at) in ring {
            mesh.positions.push(*at);
            parameters.push((uv.x, uv.y));
            let normal = surface
                .normal_at(uv.x, uv.y, tol)
                .map_or(ogeom_math::Vector::Z, |n| {
                    placement.apply_vector(n.vector())
                });
            mesh.normals.push(if reversed { -normal } else { normal });
        }
        let count = u32::try_from(ring.len()).unwrap_or(0);
        for k in 1..count.saturating_sub(1) {
            mesh.triangles.push([base, base + k, base + k + 1]);
        }
    }
    mesh.set_vertex_parameters(parameters);
    mesh.set_corner_normals_from_vertices();
    mesh
}

/// How near two chart points of a ring stand to be one point: within a
/// millionth of the ring's extent along each chart direction, well under
/// any feature and well over the slop two edges leave at the vertex they
/// share. Each direction is held to its own extent: a chart's two
/// directions need not share a unit (a drum's u is an angle and its v a
/// length), and a ring a few microns wide round a drum and hundreds of
/// millimetres along it keeps its width, where a millionth of its length
/// read in radians is wider than the whole ring.
#[derive(Debug, Clone, Copy)]
pub(super) struct ChartReach {
    u: f64,
    v: f64,
}

impl ChartReach {
    /// Whether `p` and `q` are one point.
    fn joins(self, p: Point2, q: Point2) -> bool {
        (p.x - q.x).abs() <= self.u && (p.y - q.y).abs() <= self.v
    }
}

/// The [`ChartReach`] of `ring`, or `None` for a ring with no extent.
pub(super) fn chart_reach(ring: &[Point2]) -> Option<ChartReach> {
    let (mut lo, mut hi) = (
        Point2::new(f64::INFINITY, f64::INFINITY),
        Point2::new(f64::NEG_INFINITY, f64::NEG_INFINITY),
    );
    for p in ring {
        lo = Point2::new(lo.x.min(p.x), lo.y.min(p.y));
        hi = Point2::new(hi.x.max(p.x), hi.y.max(p.y));
    }
    let (du, dv) = (hi.x - lo.x, hi.y - lo.y);
    (du.is_finite() && dv.is_finite() && du.max(dv) > 0.0).then_some(ChartReach {
        u: du * 1e-6,
        v: dv * 1e-6,
    })
}

/// Merge consecutive ring points within `reach` of each other,
/// cyclically; the earlier point and its anchor stay. Two points whose
/// anchors are more than `apart` from each other stay two: they are
/// different points of the edges, which each face sharing those edges
/// draws, however small this face's chart makes the step between them.
///
/// # Errors
///
/// [`Cancelled`](ogeom_core::OgeomError::Cancelled) if the active watch is.
pub(super) fn merge_near_duplicates(
    ring: &mut Vec<Point2>,
    anchors: &mut Vec<Option<Point>>,
    reach: Option<ChartReach>,
    apart: f64,
) -> OgeomResult<()> {
    let Some(reach) = reach else {
        return Ok(());
    };
    if ring.len() < 2 || anchors.len() != ring.len() {
        return Ok(());
    }
    let mut i = 0;
    while i < ring.len() && ring.len() >= 2 {
        ogeom_core::progress::checkpoint()?;
        let next = (i + 1) % ring.len();
        let distinct = matches!(
            (anchors[i], anchors[next]),
            (Some(a), Some(b)) if a.distance(b) > apart
        );
        if reach.joins(ring[i], ring[next]) && !distinct {
            // The later point goes (the last one when the ring's end
            // repeats its start), and the earlier is looked at again, in
            // case it sits next to another near-duplicate.
            if next == 0 {
                ring.remove(i);
                anchors.remove(i);
                break;
            }
            ring.remove(next);
            anchors.remove(next);
        } else {
            i += 1;
        }
    }
    Ok(())
}

/// Strip every `p, q, p` from a ring (a point stepped out to and straight
/// back from, the two `p` within `reach` of each other), with its anchors,
/// until none is left. Cyclic: the ring's last point is its first's
/// neighbour. Two `p` whose anchors are more than `apart` from each other
/// are not one point come back to: a vertex between two steps along its
/// edges, which a large chart draws a hair apart, is no spike.
///
/// # Errors
///
/// [`Cancelled`](ogeom_core::OgeomError::Cancelled) if the active watch is.
pub(super) fn remove_spikes(
    ring: &mut Vec<Point2>,
    anchors: &mut Vec<Option<Point>>,
    reach: Option<ChartReach>,
    apart: f64,
) -> OgeomResult<()> {
    let Some(reach) = reach else {
        return Ok(());
    };
    loop {
        ogeom_core::progress::checkpoint()?;
        let n = ring.len();
        if n < 3 || anchors.len() != n {
            return Ok(());
        }
        let Some(tip) = (0..n).find(|&i| {
            let (before, after) = ((i + n - 1) % n, (i + 1) % n);
            reach.joins(ring[before], ring[after])
                && !matches!(
                    (anchors[before], anchors[after]),
                    (Some(a), Some(b)) if a.distance(b) > apart
                )
        }) else {
            return Ok(());
        };
        // The tip and one of its two identical neighbours go.
        let neighbour = (tip + 1) % n;
        let (first, second) = if tip < neighbour {
            (neighbour, tip)
        } else {
            (tip, neighbour)
        };
        ring.remove(first);
        anchors.remove(first);
        ring.remove(second);
        anchors.remove(second);
    }
}

/// Split a nonincident side at a boundary vertex within chart and surface
/// precision. Both occurrences carry the same coordinates and spatial anchor,
/// making the junction explicit even under exact orientation predicates.
///
/// # Errors
///
/// [`Cancelled`](ogeom_core::OgeomError::Cancelled) if the active watch is.
pub(super) fn snap_chart_junctions(
    ring: &mut Vec<Point2>,
    anchors: &mut Vec<Option<Point>>,
    surface: &SurfaceGeometry,
    tol: Tolerances,
) -> OgeomResult<()> {
    let original = ring.to_vec();
    if original.len() < 3 {
        return Ok(());
    }
    // Index both axes: a seam can have thousands of samples at one u, even
    // when u is the chart's longer axis. Query the sparser band at each point.
    let indexed: Vec<_> = original.iter().map(|p| Point2::new(p.y, p.x)).collect();
    let x_bands = RingBands::over(std::slice::from_ref(&indexed));
    let y_bands = RingBands::over(std::slice::from_ref(&original));
    if x_bands.bands.is_empty() || y_bands.bands.is_empty() {
        return Ok(());
    }
    let mut junctions = Vec::new();
    for (i, p) in original.iter().copied().enumerate() {
        ogeom_core::progress::checkpoint()?;
        let nearest = junction_candidates(&x_bands, &y_bands, p, tol.parametric())
            .iter()
            .flatten()
            .map(|&k| k as usize)
            .filter(|&k| k != i && (k + 1) % original.len() != i)
            .filter_map(|k| {
                let (a, b) = (original[k], original[(k + 1) % original.len()]);
                let (dx, dy) = (b.x - a.x, b.y - a.y);
                let l2 = dx * dx + dy * dy;
                if l2 == 0.0 {
                    return None;
                }
                let along = ((p.x - a.x) * dx + (p.y - a.y) * dy) / l2;
                if !(0.0 < along && along < 1.0) {
                    return None;
                }
                let q = Point2::new(a.x + dx * along, a.y + dy * along);
                let distance = p.distance(q);
                (distance <= tol.parametric()).then_some((k, along, q, distance))
            })
            .min_by(|a, b| a.3.total_cmp(&b.3));
        if let Some((side, along, q, _)) = nearest
            && let (Ok(at), Ok(on)) = (
                surface.point_at(p.x, p.y, tol),
                surface.point_at(q.x, q.y, tol),
            )
            && at.distance(on) <= tol.confusion()
        {
            junctions.push((side, along, i));
        }
    }
    if junctions.is_empty() {
        return Ok(());
    }
    // Rebuild in side order so many junctions require one linear copy.
    // Each shared vertex bends its constraint by at most the accepted reach.
    junctions.sort_by(|a, b| a.0.cmp(&b.0).then(a.1.total_cmp(&b.1)));
    let held = std::mem::take(anchors);
    ring.clear();
    let mut junctions = junctions.into_iter().peekable();
    for (side, (&p, &anchor)) in original.iter().zip(&held).enumerate() {
        ring.push(p);
        anchors.push(anchor);
        while let Some(&(at, _, vertex)) = junctions.peek() {
            if at != side {
                break;
            }
            ring.push(original[vertex]);
            anchors.push(held[vertex]);
            junctions.next();
        }
    }
    Ok(())
}

/// Any side within `reach` of a point overlaps its band on both axes. Either
/// axis is complete; choose the one with fewer entries to keep dense seams
/// from turning the junction search into an all-pairs walk.
pub(super) fn junction_candidates<'a>(
    x: &'a RingBands,
    y: &'a RingBands,
    p: Point2,
    reach: f64,
) -> &'a [Vec<u32>] {
    let range = |bands: &RingBands, height: f64| {
        let first = RingBands::band_of(height - reach, bands.low, bands.step, bands.bands.len());
        let last = RingBands::band_of(height + reach, bands.low, bands.step, bands.bands.len());
        first..=last
    };
    let (xs, ys) = (&x.bands[range(x, p.x)], &y.bands[range(y, p.y)]);
    if xs.iter().map(Vec::len).sum::<usize>() <= ys.iter().map(Vec::len).sum::<usize>() {
        xs
    } else {
        ys
    }
}
