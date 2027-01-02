//! Whether a face of the solid stands inside the ball rolling between two
//! faces it blends: a strip between them (a chamfer, a smaller round, a
//! wedge fused into the corner over part of its run) that a round of the
//! two faces alone would leave standing through the round.
//!
//! The ball's centre is known exactly at any station of its run, so the
//! question is asked over the whole run, not at samples of it. A face's
//! distance from the centre falls between two stations by at most the
//! centre's travel from the nearer of them, half the path's length there.
//! A convex arc is at most its chord and twice its height long, so that
//! is half the chord and the path's sagitta, read at the exactly seated
//! middle station. An interval is halved until that travel fits under the
//! face's clearance at its ends and what is read as touching, or a point
//! of the face is found inside a ball. A face's distance is the kernel's
//! point-to-face distance. A refusal rests on the point it names.

use ogeom_algo::PointDistance;
use ogeom_core::{OgeomResult, Tolerances, ogeom_bail};
use ogeom_geom::Curve;
use ogeom_math::{Point, Vector};
use ogeom_topo::{Model, Shape, ShapeType, explore_unique};

/// How many times an interval of the run is halved, at most, to show that
/// the ball stays clear of a face between two stations.
const HALVINGS: u32 = 24;

/// How many cells of a run's turning lunes are read, at most, to show a
/// face clear of them or find a point of it inside one.
const LUNE_CELLS: usize = 1 << 16;

/// How many cells a lune search reads before it asks whether the face
/// hugs the arcs so closely that the whole budget cannot settle it.
const HUG_CHECK_AT: usize = LUNE_CELLS / 16;

/// How many cells a hugging face must be shown to need for the search to
/// stop early: [`LUNE_CELLS`] four times over, the margin for the face's
/// gap between the arc samples it is read at.
#[allow(
    clippy::cast_precision_loss,
    reason = "the budget is a small power of two, exact in a float"
)]
pub(crate) const HUG_STOP: f64 = 4.0 * LUNE_CELLS as f64;

/// How many points of each station's arc a hugging face is read at.
const ARC_SAMPLES: u32 = 4;

/// A search of a face of the model, read by its distances, for a point
/// inside the lune of a ball of a run, tried first at a point it may
/// already hold.
pub(crate) type LuneSearch<'a> =
    dyn Fn(&Model, &Shape, &PointDistance, Option<Point>) -> OgeomResult<Option<Point>> + 'a;

/// The balls a round between two faces rolls along its run.
pub(crate) struct Rolling<'a> {
    pub(crate) radius: f64,
    /// Stations along the run, in order, from its start to its end: rising
    /// or falling in the parameter, as the run goes along its guide.
    pub(crate) stations: Vec<f64>,
    /// The ball's centre at a station, seated exactly.
    pub(crate) centre: &'a dyn Fn(f64) -> OgeomResult<Point>,
    /// The crease and the lines of contact, each a curve over the run. A
    /// face one of them meets is where the run ends (a crease running off
    /// a block's side, a face a line of contact leaves by) or a face along
    /// the corner itself (a wedge's end standing over the crease), and is
    /// not asked: the round runs off it there, and a ball reaching through
    /// it says nothing of a face between the two.
    pub(crate) lines: Vec<(Curve, (f64, f64))>,
    /// Where the run ends: the contacts and the crease in its end
    /// sections. A face holding one ends the run and is not asked.
    pub(crate) ends: Vec<Point>,
    /// Where every ball's section is the same (a run swept along a
    /// direction or turned about an axis), the search of a face that comes
    /// inside a ball for a point of it inside the ball's lune, the part of
    /// the ball between its centre and its arc, at a station of the run.
    /// Only the lunes bound the round: the round's arc bounds each, the
    /// corner it takes off or fills lies outside the ball, and a face
    /// reaching into the back of a ball, away from the corner, stands
    /// clear of both. `None` asks the whole ball.
    /// The search is handed the point the ball was found to hold, if any,
    /// to try first.
    pub(crate) lunes: Option<&'a LuneSearch<'a>>,
}

/// A point of a face of `solid` other than the two `faces`, and other than
/// the faces the run ends on or the corner runs along, lying more than the
/// confusion inside the ball at some station of the run; `None` where every
/// such face is shown clear of every ball, or within what is read as the
/// ball touching it.
///
/// The ball touching both faces at a station is the one the round's arc
/// there lies on, so such a point is a point of the solid's boundary inside
/// it: no ball of the radius rolls there touching the two faces alone, and
/// a round of the two would leave that face standing through it.
///
/// # Errors
///
/// [`OgeomError::NotDone`](ogeom_core::OgeomError::NotDone) where a face
/// comes within the centre's travel of a ball and halving the interval
/// as far as [`HALVINGS`] neither clears it nor finds it inside, or where
/// the ball cannot be seated between two stations.
pub(crate) fn face_inside_balls(
    model: &mut Model,
    solid: &Shape,
    faces: [&Shape; 2],
    rolling: &Rolling<'_>,
    tol: Tolerances,
) -> OgeomResult<Option<Point>> {
    let conf = tol.confusion();
    let radius = rolling.radius;
    // A face reaching into the ball by less than the faces are read at for
    // whether the ball touches them is read as touching it, as a contact
    // on a face is. One reaching in by more than the confusion at a station
    // is inside it.
    let touching = crate::pair_marched::reading(radius, tol).chord;
    let stations = &rolling.stations;
    if stations.len() < 2 {
        ogeom_bail!(Invariant, "a run has a start and an end");
    }
    let centres = stations
        .iter()
        .map(|&s| (rolling.centre)(s))
        .collect::<OgeomResult<Vec<Point>>>()?;
    let mut lines = Vec::with_capacity(rolling.lines.len());
    for (curve, range) in &rolling.lines {
        lines.push(ogeom_algo::make_edge(model, curve.clone(), *range, tol)?.shape);
    }
    // Each interval's middle centre, and the centre's travel over it.
    let mut middles = Vec::with_capacity(stations.len() - 1);
    for i in 0..stations.len() - 1 {
        let pm = (rolling.centre)(f64::midpoint(stations[i], stations[i + 1]))?;
        middles.push(pm);
    }
    let travel = |pa: Point, pm: Point, pb: Point| {
        pa.distance(pb)
            .mul_add(0.5, pm.distance(Point::midpoint(pa, pb)))
    };
    // No interval's travel reaches past this, so a face whose bound stands
    // farther off than a radius and this is clear of every ball.
    let reach_past = (0..middles.len())
        .map(|i| travel(centres[i], middles[i], centres[i + 1]))
        .fold(0.0_f64, f64::max)
        + conf;

    for face in explore_unique(model, solid, ShapeType::Face)? {
        if faces.iter().any(|f| f.is_same(&face)) {
            continue;
        }
        let bounds = ogeom_algo::shape_bounds(model, &face, tol)?;
        if centres
            .iter()
            .all(|c| bounds.distance_to(*c) - radius > reach_past)
        {
            continue;
        }
        let measure = PointDistance::of(model, &face, tol)?;
        // A point the face holds, within its own tolerance.
        let slack = face_slack(model, &face, tol)?;
        let mut ends_here = false;
        for &p in &rolling.ends {
            if bounds.distance_to(p) <= slack && measure.nearest(model, p, tol)?.0 <= slack {
                ends_here = true;
                break;
            }
        }
        if !ends_here {
            for line in &lines {
                let gap = ogeom_algo::distance_between_shapes(
                    model,
                    line,
                    &face,
                    ogeom_intersect::ExtremaOptions::default(),
                    tol,
                )?;
                if gap.distance <= slack {
                    ends_here = true;
                    break;
                }
            }
        }
        if ends_here {
            continue;
        }

        // The clearance from the ball: a bound below it where that clears
        // any interval, else the face's own distance and its nearest point.
        // A face's distance changes by no more than the point it is read
        // from moves, so the last centre measured, less its distance from
        // this one, bounds it as the face's box does. A bound past
        // `reach_past` clears every interval it ends, as the distance it
        // stands below does, and is never the smaller end of an interval
        // that is halved, so every interval is decided as the distances
        // would decide it.
        let measured: core::cell::Cell<Option<(Point, f64)>> = core::cell::Cell::new(None);
        let clearance = |c: Point| -> OgeomResult<(f64, Option<Point>)> {
            let far = bounds.distance_to(c) - radius;
            if far > reach_past {
                return Ok((far, None));
            }
            if let Some((at, d)) = measured.get() {
                let far = d - at.distance(c) - radius;
                if far > reach_past {
                    return Ok((far, None));
                }
            }
            let (d, q) = measure.nearest(model, c, tol)?;
            measured.set(Some((c, d)));
            Ok((d - radius, Some(q)))
        };
        let inside = |(gap, at): (f64, Option<Point>)| (gap < -conf).then_some(at).flatten();
        let at_stations: Vec<(f64, Option<Point>)> = centres
            .iter()
            .map(|c| clearance(*c))
            .collect::<OgeomResult<_>>()?;
        if let Some(at) = at_stations.iter().find_map(|e| inside(*e)) {
            match rolling.lunes {
                None => return Ok(Some(at)),
                Some(search) => match search(model, &face, &measure, Some(at))? {
                    Some(at) => return Ok(Some(at)),
                    None => continue,
                },
            }
        }
        let mut intervals: Vec<Interval> = (0..middles.len())
            .map(|i| Interval {
                at: (stations[i], stations[i + 1]),
                ends: (centres[i], centres[i + 1]),
                middle: Some(middles[i]),
                gaps: (at_stations[i].0, at_stations[i + 1].0),
                depth: 0,
            })
            .collect();
        let mut found = None;
        while let Some(Interval {
            at: (a, b),
            ends: (pa, pb),
            middle,
            gaps: (ga, gb),
            depth,
        }) = intervals.pop()
        {
            let m = f64::midpoint(a, b);
            let pm = match middle {
                Some(pm) => pm,
                None => (rolling.centre)(m)?,
            };
            if ga.min(gb) + touching >= travel(pa, pm, pb) {
                continue;
            }
            let gm = clearance(pm)?;
            if let Some(at) = inside(gm) {
                found = Some(Ok(at));
                break;
            }
            // A run marched against its guide's parameter has its stations
            // falling: the interval is spent when its middle meets an end.
            if depth >= HALVINGS || m <= a.min(b) || m >= a.max(b) {
                found = Some(Err(format!(
                    "whether another face of the solid comes inside the ball of radius \
                     {radius} rolling between the two faces cannot be told: it stands within \
                     {} of the ball between two stations {} apart",
                    ga.min(gb).max(0.0),
                    pa.distance(pb)
                )));
                break;
            }
            for (at, ends, gaps) in [
                ((a, m), (pa, pm), (ga, gm.0)),
                ((m, b), (pm, pb), (gm.0, gb)),
            ] {
                intervals.push(Interval {
                    at,
                    ends,
                    middle: None,
                    gaps,
                    depth: depth + 1,
                });
            }
        }
        match (found, rolling.lunes) {
            (None, _) => {}
            (Some(found), Some(search)) => {
                if let Some(at) = search(model, &face, &measure, found.ok())? {
                    return Ok(Some(at));
                }
            }
            (Some(Ok(at)), None) => return Ok(Some(at)),
            (Some(Err(why)), None) => ogeom_bail!(NotDone, "{why}"),
        }
    }
    Ok(None)
}

/// The lunes of a ball whose section turns along its run (a marched run):
/// at each station the sector of the section through the centre and the
/// two contacts, from the centre out to the radius, the short way round
/// from the first contact to the second.
pub(crate) struct TurningLunes<'a> {
    pub(crate) radius: f64,
    /// The run's stations, in order.
    pub(crate) stations: &'a [f64],
    /// The centre and the two contacts at a station, seated exactly.
    pub(crate) section: &'a dyn Fn(f64) -> OgeomResult<[Point; 3]>,
}

/// What samples of a run's arcs tell a lune search of a face.
enum Hug {
    /// At least this many cells are read before the face is told.
    Needs(f64),
    /// A point of the face inside a lune, found at a sample.
    Holds(Point),
    /// A section the samples need cannot be read.
    Unread,
}

/// One station's section, as the lunes read it.
#[derive(Clone, Copy)]
struct Section {
    centre: Point,
    /// The unit directions from the centre to the two contacts.
    to: [Vector; 2],
    /// The contacts themselves.
    contacts: [Point; 2],
}

impl Section {
    /// The unit direction at `alpha` of the way from the first contact's
    /// direction to the second's, normalised from the chord between them;
    /// `None` where the two directions stand opposite.
    fn direction(&self, alpha: f64) -> Option<Vector> {
        let w = self.to[0] * (1.0 - alpha) + self.to[1] * alpha;
        let size = w.magnitude();
        (size > 1e-9).then(|| w * (1.0 / size))
    }

    /// The least length of that chord's point over `[a0, a1]`: at the
    /// fraction nearest a half.
    fn least_chord(&self, a0: f64, a1: f64) -> f64 {
        let alpha = 0.5_f64.clamp(a0, a1);
        (self.to[0] * (1.0 - alpha) + self.to[1] * alpha).magnitude()
    }

    /// How far `p`, in the section's plane, stands inside the sector of
    /// `radius`: the least of its distances to the arc and to the two
    /// sides; negative outside it, read only for a point at a direction
    /// between the two.
    fn depth(&self, radius: f64, rho: f64, direction: Vector) -> f64 {
        let side = |to: Vector| {
            let angle = to.dot(direction).clamp(-1.0, 1.0).acos();
            if angle >= core::f64::consts::FRAC_PI_2 {
                rho
            } else {
                rho * angle.sin()
            }
        };
        (radius - rho).min(side(self.to[0])).min(side(self.to[1]))
    }
}

/// The length of a convex arc through `a`, `m` and `b` at most: its chord
/// and twice its height, the bound [`face_inside_balls`] reads the centre's
/// travel by.
fn arc_reach(a: Point, m: Point, b: Point) -> f64 {
    a.distance(b) + 2.0 * m.distance(Point::midpoint(a, b))
}

impl TurningLunes<'_> {
    /// A point of the face `measure` reads lying more than the confusion
    /// inside a lune at a station of the run; `None` where the face is
    /// shown to reach into no lune by more than twice the confusion.
    ///
    /// The lunes are cut into cells, each a stretch of the radius, of the
    /// way from the first contact's direction to the second's, and of the
    /// run between two stations. In its middle section every point of a
    /// cell lies within `e` of its middle point: half the radius's stretch
    /// and the outer radius times the larger angle to the middle direction.
    /// Over the cell's stretch of the run a point moves at most the
    /// centre's travel and the outer radius times its direction's turn.
    /// The centre and each contact travel at most their arc's chord and
    /// twice its height over the stretch, as [`face_inside_balls`] reads
    /// the centre's; a contact's direction from the centre turns at most
    /// their travels over the radius, and the direction between them at
    /// most twice the larger of those over the least length of the chord
    /// point it is normalised from. A cell whose middle point stands
    /// farther from the face than those bounds add up to holds none of it,
    /// and a cell all within the confusion of the sector's boundary holds
    /// none deeper. Every other cell is halved across its widest stretch,
    /// until the face's nearest point to a middle point is found inside a
    /// lune: on the plane of some station's section between the cell's
    /// two, found by regula falsi, more than the confusion inside its
    /// sector.
    ///
    /// A face hugging the arcs, an older round of nearly the radius, needs
    /// cells as small as its gap from them. Once [`HUG_CHECK_AT`] cells are
    /// read, samples of the arcs are asked: a point of the face inside a
    /// lune found there is returned, and where the cells still needed
    /// exceed [`HUG_STOP`] the search stops as it would at the budget.
    ///
    /// # Errors
    ///
    /// [`OgeomError::NotDone`](ogeom_core::OgeomError::NotDone) where the
    /// cells read reach [`LUNE_CELLS`] with neither found, or are shown to
    /// as above, and whatever seating a section reports.
    pub(crate) fn face_inside(
        &self,
        model: &Model,
        measure: &PointDistance,
        tol: Tolerances,
    ) -> OgeomResult<Option<Point>> {
        let conf = tol.confusion();
        let radius = self.radius;
        let mut memo: ogeom_core::FastMap<u64, Option<Section>> = ogeom_core::FastMap::default();
        let mut section = |t: f64| -> OgeomResult<Option<Section>> {
            if let Some(s) = memo.get(&t.to_bits()) {
                return Ok(*s);
            }
            let [centre, first, second] = (self.section)(t)?;
            let to = [first - centre, second - centre];
            let sizes = [to[0].magnitude(), to[1].magnitude()];
            let s = (sizes[0] > 0.0 && sizes[1] > 0.0).then(|| Section {
                centre,
                to: [to[0] * (1.0 / sizes[0]), to[1] * (1.0 / sizes[1])],
                contacts: [first, second],
            });
            memo.insert(t.to_bits(), s);
            Ok(s)
        };
        // One cell of the whole sector between each two stations: a march
        // holds many, and most stand far from any one face.
        let mut cells: Vec<[f64; 6]> = self
            .stations
            .windows(2)
            .map(|pair| [0.0, radius, 0.0, 1.0, pair[0], pair[1]])
            .collect();
        let cannot = || {
            ogeom_core::ogeom_err!(
                NotDone,
                "whether another face of the solid comes inside the part of the ball of radius \
                 {radius} between its centre and its arc cannot be told within {LUNE_CELLS} \
                 pieces of the run"
            )
        };
        let mut read = 0;
        while let Some([r0, r1, a0, a1, t0, t1]) = cells.pop() {
            read += 1;
            if read > LUNE_CELLS {
                return Err(cannot());
            }
            if read == HUG_CHECK_AT {
                match self.cells_to_clear(model, &mut section, measure, tol)? {
                    Hug::Holds(q) => return Ok(Some(q)),
                    Hug::Needs(need) if need > HUG_STOP => {
                        ogeom_core::diag!(
                            ogeom_core::diag::Channel::Fillet,
                            "a face hugs the ball's arcs: telling it needs some {need:.3e} \
                             cells of the lunes"
                        );
                        return Err(cannot());
                    }
                    Hug::Needs(_) | Hug::Unread => {}
                }
            }
            let tm = f64::midpoint(t0, t1);
            let (Some(s0), Some(sm), Some(s1)) = (section(t0)?, section(tm)?, section(t1)?) else {
                return Err(cannot());
            };
            let (rm, am) = (f64::midpoint(r0, r1), f64::midpoint(a0, a1));
            let (Some(dm), Some(d0), Some(d1)) =
                (sm.direction(am), sm.direction(a0), sm.direction(a1))
            else {
                return Err(cannot());
            };
            let angle = |p: Vector, q: Vector| p.dot(q).clamp(-1.0, 1.0).acos();
            let middle = sm.centre + dm * rm;
            let across = (r1 - r0).mul_add(0.5, r1 * angle(d0, dm).max(angle(dm, d1)));
            if sm.depth(radius, rm, dm) + across <= conf {
                continue;
            }
            let centre_travel = arc_reach(s0.centre, sm.centre, s1.centre);
            let turn = (0..2)
                .map(|k| arc_reach(s0.contacts[k], sm.contacts[k], s1.contacts[k]) + centre_travel)
                .fold(0.0_f64, f64::max)
                / radius;
            let chord = sm.least_chord(a0, a1) - turn;
            let along = if chord > 0.0 {
                r1.mul_add(2.0 * turn / chord, centre_travel)
            } else {
                f64::INFINITY
            };
            let (d, q) = measure.nearest(model, middle, tol)?;
            if d > across + along {
                continue;
            }
            if let Some(q) = self.held(&mut section, q, (t0, t1), tol)? {
                return Ok(Some(q));
            }
            if across + along <= conf {
                continue;
            }
            let widest = [r1 - r0, r1 * angle(d0, d1), along.min(f64::MAX)];
            if widest[0] >= widest[1] && widest[0] >= widest[2] {
                cells.push([r0, rm, a0, a1, t0, t1]);
                cells.push([rm, r1, a0, a1, t0, t1]);
            } else if widest[1] >= widest[2] {
                cells.push([r0, r1, a0, am, t0, t1]);
                cells.push([r0, r1, am, a1, t0, t1]);
            } else {
                cells.push([r0, r1, a0, a1, t0, tm]);
                cells.push([r0, r1, a0, a1, tm, t1]);
            }
        }
        Ok(None)
    }

    /// What [`ARC_SAMPLES`] points of each interval's middle arc tell
    /// [`TurningLunes::face_inside`] of the face `measure` reads: a point
    /// of the face inside a lune where the face's nearest point to a
    /// sample is one, else how many cells the search reads at least.
    ///
    /// A cell reaching the arc is dropped only where its middle point
    /// stands farther from the face than its bounds. The arc point in the
    /// cell's middle direction stands half the radius's stretch from the
    /// middle point, so the face's distance `g` from that arc point, on
    /// either side of the arc, must exceed the outer radius times the
    /// cell's half turn and the centre's travel over it. A cell dropped as
    /// lying within the confusion of the sector's boundary, or as within
    /// the confusion itself, is smaller still. Such cells cover the arc in
    /// pieces at most `2 g` across it and `g` along the centre's path, so
    /// a search that finds no point inside reads at least the arc's extent
    /// over `2 g²` of them, `g` at least the confusion.
    fn cells_to_clear(
        &self,
        model: &Model,
        section: &mut impl FnMut(f64) -> OgeomResult<Option<Section>>,
        measure: &PointDistance,
        tol: Tolerances,
    ) -> OgeomResult<Hug> {
        let conf = tol.confusion();
        let radius = self.radius;
        let mut need = 0.0;
        for pair in self.stations.windows(2) {
            let (Some(s0), Some(sm), Some(s1)) = (
                section(pair[0])?,
                section(f64::midpoint(pair[0], pair[1]))?,
                section(pair[1])?,
            ) else {
                return Ok(Hug::Unread);
            };
            let path = s0.centre.distance(s1.centre);
            let turn = sm.to[0].dot(sm.to[1]).clamp(-1.0, 1.0).acos();
            let across = radius * turn / f64::from(ARC_SAMPLES);
            for k in 0..ARC_SAMPLES {
                let alpha = (f64::from(k) + 0.5) / f64::from(ARC_SAMPLES);
                let Some(direction) = sm.direction(alpha) else {
                    return Ok(Hug::Unread);
                };
                let (g, q) = measure.nearest(model, sm.centre + direction * radius, tol)?;
                if q.distance(sm.centre) < radius - conf
                    && let Some(q) = self.held(section, q, (pair[0], pair[1]), tol)?
                {
                    return Ok(Hug::Holds(q));
                }
                need += across * path / (2.0 * g.max(conf).powi(2));
            }
        }
        Ok(Hug::Needs(need))
    }

    /// `q` where it lies on the plane of some station's section between
    /// `t0` and `t1`, found by regula falsi on its height over the plane
    /// bracketed there, and more than the confusion inside that section's
    /// sector; else `None`.
    fn held(
        &self,
        section: &mut impl FnMut(f64) -> OgeomResult<Option<Section>>,
        q: Point,
        (t0, t1): (f64, f64),
        tol: Tolerances,
    ) -> OgeomResult<Option<Point>> {
        let conf = tol.confusion();
        let height = |s: &Section| -> Option<f64> {
            let n = s.to[0].cross(s.to[1]);
            let size = n.magnitude();
            (size > 1e-9).then(|| (q - s.centre).dot(n) / size)
        };
        let (lo, hi) = (t0.min(t1), t0.max(t1));
        let (Some(a), Some(b)) = (section(t0)?, section(t1)?) else {
            return Ok(None);
        };
        let (Some(mut ha), Some(mut hb)) = (height(&a), height(&b)) else {
            return Ok(None);
        };
        if ha * hb > 0.0 {
            return Ok(None);
        }
        // Regula falsi, the Illinois way, keeping the root bracketed.
        let (mut ta, mut tb) = (t0, t1);
        let mut kept = 0_i8;
        for _ in 0..60 {
            let t = if hb == ha {
                f64::midpoint(ta, tb)
            } else {
                (tb - hb * (tb - ta) / (hb - ha)).clamp(lo, hi)
            };
            let Some(s) = section(t)? else {
                return Ok(None);
            };
            let Some(h) = height(&s) else {
                return Ok(None);
            };
            if h.abs() <= conf * 0.1 {
                let w = q - s.centre;
                let rho = w.magnitude();
                if rho <= 0.0 {
                    return Ok(None);
                }
                let direction = w * (1.0 / rho);
                // Between the two contacts' directions, the short way.
                let n = s.to[0].cross(s.to[1]);
                let between = s.to[0].cross(direction).dot(n) >= 0.0
                    && direction.cross(s.to[1]).dot(n) >= 0.0;
                return Ok(
                    (between && s.depth(self.radius, rho, direction) > conf + h.abs()).then_some(q),
                );
            }
            if (h > 0.0) == (hb > 0.0) {
                (tb, hb) = (t, h);
                if kept == -1 {
                    ha *= 0.5;
                }
                kept = -1;
            } else {
                (ta, ha) = (t, h);
                if kept == 1 {
                    hb *= 0.5;
                }
                kept = 1;
            }
            if (tb - ta).abs() <= f64::EPSILON * tb.abs().max(1.0) {
                return Ok(None);
            }
        }
        Ok(None)
    }
}

/// A stretch of the run still to be shown clear of a face.
struct Interval {
    /// Its stations.
    at: (f64, f64),
    /// The ball's centre at each.
    ends: (Point, Point),
    /// The centre at its middle station, where already seated.
    middle: Option<Point>,
    /// The face's clearance from the ball at each end, or a lower bound.
    gaps: (f64, f64),
    /// How many times the run was halved to reach it.
    depth: u32,
}

/// How far a point may stand from a face and still be held by it: twice
/// the largest tolerance of its edges and vertices, and a hundred times the
/// confusion.
fn face_slack(model: &Model, face: &Shape, tol: Tolerances) -> OgeomResult<f64> {
    let mut most = 0.0_f64;
    for edge in explore_unique(model, face, ShapeType::Edge)? {
        if let Some(data) = model.node(&edge).and_then(|n| n.data().as_edge()) {
            most = most.max(data.tolerance.get());
        }
    }
    for vertex in explore_unique(model, face, ShapeType::Vertex)? {
        if let Some(data) = model.node(&vertex).and_then(|n| n.data().as_vertex()) {
            most = most.max(data.tolerance.get());
        }
    }
    Ok(most.mul_add(2.0, tol.confusion() * 100.0))
}

#[cfg(test)]
#[path = "../tests/support/cpu_time.rs"]
#[allow(clippy::unwrap_used, clippy::expect_used, reason = "test code")]
mod cpu_time;

#[cfg(test)]
#[allow(clippy::unwrap_used, reason = "test code")]
mod tests {
    use super::*;
    use ogeom_math::{Direction, Frame};

    const T: Tolerances = Tolerances::millimetres();

    /// The side face of a cylinder about the z axis of `radius`, from
    /// z = -1 to z = 5.
    fn cylinder_side(model: &mut Model, radius: f64) -> Shape {
        let frame = Frame::new(Point::new(0.0, 0.0, -1.0), Direction::Z, Direction::X, T).unwrap();
        let solid = ogeom_algo::make_cylinder(model, frame, radius, 6.0, T)
            .unwrap()
            .shape;
        explore_unique(model, &solid, ShapeType::Face)
            .unwrap()
            .into_iter()
            .find(|f| {
                PointDistance::of(model, f, T)
                    .unwrap()
                    .nearest(model, Point::new(radius, 0.0, 2.0), T)
                    .unwrap()
                    .0
                    < 1e-9
            })
            .unwrap()
    }

    /// A unit ball rolled up the z axis from z = 0 to z = 4, its lune the
    /// quarter between +x and +y, asked of the side of a cylinder about
    /// the axis of `radius`.
    fn lune_search(radius: f64) -> OgeomResult<Option<Point>> {
        let mut model = Model::new();
        let face = cylinder_side(&mut model, radius);
        let measure = PointDistance::of(&model, &face, T)?;
        let stations: Vec<f64> = (0..=8).map(|k| f64::from(k) * 0.5).collect();
        let section = |t: f64| -> OgeomResult<[Point; 3]> {
            Ok([
                Point::new(0.0, 0.0, t),
                Point::new(1.0, 0.0, t),
                Point::new(0.0, 1.0, t),
            ])
        };
        let lunes = TurningLunes {
            radius: 1.0,
            stations: &stations,
            section: &section,
        };
        lunes.face_inside(&model, &measure, T)
    }

    /// A cylinder 1e-4 outside the arcs comes into no lune, and telling so
    /// needs cells 1e-4 across over arcs a quarter turn long and 4 high:
    /// some 3e8 of them, far past the budget, so the search cannot tell.
    /// It says so in a fraction of the time the budget's own distance
    /// queries take, measured on the same face in the same run.
    #[test]
    fn a_face_hugging_the_arcs_is_given_up_on_early() {
        let (found, took) = super::cpu_time::cpu_time(|| lune_search(1.0 + 1e-4));
        assert!(
            matches!(found, Err(ogeom_core::OgeomError::NotDone(_))),
            "{found:?}"
        );
        let mut model = Model::new();
        let face = cylinder_side(&mut model, 1.0 + 1e-4);
        let measure = PointDistance::of(&model, &face, T).unwrap();
        let (_, budget) = super::cpu_time::cpu_time(|| {
            // 256 by 256 points over the arcs: the budget's count.
            for i in 0..256_u32 {
                for j in 0..256_u32 {
                    let angle = core::f64::consts::FRAC_PI_2 * f64::from(i) / 256.0;
                    let z = 4.0 * f64::from(j) / 256.0;
                    let at = Point::new(angle.cos(), angle.sin(), z);
                    std::hint::black_box(measure.nearest(&model, at, T).unwrap());
                }
            }
        });
        assert!(
            took * 3 < budget,
            "the search took {took:?}, the budget's queries {budget:?}"
        );
    }

    /// Cylinders 0.1 outside the arcs and 1e-4 inside them, inside the
    /// lunes, are told as they stand: the first, whose search runs past the
    /// sampling of the arcs, clear of every lune, the second found inside
    /// one.
    #[test]
    fn a_face_near_the_arcs_is_still_told() {
        let clear = lune_search(1.1);
        assert!(matches!(clear, Ok(None)), "{clear:?}");
        let found = lune_search(1.0 - 1e-4).unwrap().unwrap();
        let rho = found.x.hypot(found.y);
        assert!((rho - (1.0 - 1e-4)).abs() < 1e-6, "{found:?}");
        assert!(found.x > 0.0 && found.y > 0.0 && (0.0..=4.0).contains(&found.z));
    }

    /// A unit ball rolled up the corner of a box of side 10 between its
    /// faces x = 0 and y = 0, from z = 2 to z = 8, stands a unit from the
    /// top and the bottom at the run's ends and clear of every other face:
    /// no face comes inside it, whichever way the stations run. A run
    /// marched against its guide's parameter has them falling, and the
    /// intervals near the ends are halved before they clear.
    #[test]
    fn a_run_clears_the_faces_beside_it_whichever_way_its_stations_run() {
        let mut model = Model::new();
        let frame = Frame::new(Point::ORIGIN, Direction::Z, Direction::X, T).unwrap();
        let solid = ogeom_algo::make_box(&mut model, frame, (10.0, 10.0, 10.0), T)
            .unwrap()
            .shape;
        let on = |model: &Model, p: Point| {
            explore_unique(model, &solid, ShapeType::Face)
                .unwrap()
                .into_iter()
                .find(|f| {
                    PointDistance::of(model, f, T)
                        .unwrap()
                        .nearest(model, p, T)
                        .unwrap()
                        .0
                        < 1e-9
                })
                .unwrap()
        };
        let faces = [
            on(&model, Point::new(0.0, 5.0, 5.0)),
            on(&model, Point::new(5.0, 0.0, 5.0)),
        ];
        let centre = |t: f64| Ok(Point::new(1.0, 1.0, t));
        for stations in [vec![2.0, 8.0], vec![8.0, 2.0]] {
            let rolling = Rolling {
                radius: 1.0,
                stations: stations.clone(),
                centre: &centre,
                lines: Vec::new(),
                ends: Vec::new(),
                lunes: None,
            };
            let found = face_inside_balls(&mut model, &solid, [&faces[0], &faces[1]], &rolling, T);
            assert!(
                matches!(found, Ok(None)),
                "stations {stations:?}: {found:?}"
            );
        }
    }

    /// A solid cylinder of radius 3 about the z axis from z = -1 to z = 5,
    /// its two flat ends, and its side.
    fn drum(model: &mut Model) -> (Shape, [Shape; 2], Shape) {
        let frame = Frame::new(Point::new(0.0, 0.0, -1.0), Direction::Z, Direction::X, T).unwrap();
        let solid = ogeom_algo::make_cylinder(model, frame, 3.0, 6.0, T)
            .unwrap()
            .shape;
        let (side, ends): (Vec<Shape>, Vec<Shape>) = explore_unique(model, &solid, ShapeType::Face)
            .unwrap()
            .into_iter()
            .partition(|f| {
                PointDistance::of(model, f, T)
                    .unwrap()
                    .nearest(model, Point::new(3.0, 0.0, 2.0), T)
                    .unwrap()
                    .0
                    < 1e-9
            });
        (solid, [ends[0].clone(), ends[1].clone()], side[0].clone())
    }

    /// A unit ball rolled across a drum of radius 3 at mid height, its
    /// centre from the axis to 2.5 off it, comes inside the side once the
    /// centre passes 2 off the axis. The first station inside, in the run's
    /// order, is the one named, at its own nearest point of the side, as
    /// a measurement at every station names it: stations far from the side
    /// are passed over, never one the side comes inside.
    #[test]
    fn a_face_closing_in_is_named_at_the_first_station_inside() {
        let mut model = Model::new();
        let (solid, ends, side) = drum(&mut model);
        let measure = PointDistance::of(&model, &side, T).unwrap();
        let centre = |t: f64| Ok(Point::new(2.5 * t, 0.0, 2.0));
        let forward: Vec<f64> = (0..=400).map(|k| f64::from(k) / 400.0).collect();
        let backward: Vec<f64> = forward.iter().rev().copied().collect();
        for stations in [forward, backward] {
            let named = stations
                .iter()
                .find_map(|&t| {
                    let (d, q) = measure.nearest(&model, centre(t).unwrap(), T).unwrap();
                    (d - 1.0 < -T.confusion()).then_some(q)
                })
                .unwrap();
            let rolling = Rolling {
                radius: 1.0,
                stations,
                centre: &centre,
                lines: Vec::new(),
                ends: Vec::new(),
                lunes: None,
            };
            let found = face_inside_balls(&mut model, &solid, [&ends[0], &ends[1]], &rolling, T);
            assert_eq!(found.unwrap(), Some(named));
        }
    }

    /// A unit ball rolled up the drum's axis over 2000 stations stands 2
    /// clear of its side all the way. Telling so takes less than a tenth
    /// of the time the side's distance from each station takes, measured
    /// on the same face in the same run: a station farther from the side
    /// than the last one measured has moved is not measured again.
    #[test]
    fn a_run_far_from_a_face_measures_it_seldom() {
        let mut model = Model::new();
        let (solid, ends, side) = drum(&mut model);
        let centre = |t: f64| Ok(Point::new(0.0, 0.0, t));
        let stations: Vec<f64> = (0..=2000).map(|k| 1.0 + f64::from(k) / 1000.0).collect();
        let rolling = Rolling {
            radius: 1.0,
            stations: stations.clone(),
            centre: &centre,
            lines: Vec::new(),
            ends: Vec::new(),
            lunes: None,
        };
        let (found, took) = super::cpu_time::cpu_time(|| {
            face_inside_balls(&mut model, &solid, [&ends[0], &ends[1]], &rolling, T)
        });
        assert!(matches!(found, Ok(None)), "{found:?}");
        let measure = PointDistance::of(&model, &side, T).unwrap();
        let (_, every) = super::cpu_time::cpu_time(|| {
            for &t in &stations {
                std::hint::black_box(measure.nearest(&model, centre(t).unwrap(), T).unwrap());
            }
        });
        assert!(
            took * 10 < every,
            "the run took {took:?}, a distance at every station {every:?}"
        );
    }
}
